"""Auditable offline source-selection policy for direct IAEA stopping curves.

The only learned choice is direct-table versus the existing BV/LS analytic
baseline. Unknown evidence preserves the original source chain. Nested
publication holdout evaluates selection without reusing inner scores as tests.
"""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
DEFAULT_POLICY_PATH=ROOT/'data/stopping/stopping_policy.json'
SCHEMA=1
# Frozen before the new reserve benchmark is scored. These are the existing
# 0.3 diagnostic bins, not boundaries fitted to the exposed 2026 development set.
REGIONS=(('below-1-keV-u',0.,1e3),('1-to-25-keV-u',1e3,25e3),
         ('25-to-1000-keV-u',25e3,1e6),('at-least-1000-keV-u',1e6,None))
PARAMETERS={'min_calibration_publications':3,'transition_decades':.05,
            'loss':'mean-publication-median-absolute-log-error',
            'unknown_prior':'legacy-auto','tie_prior':'direct-table',
            'candidates':['direct-table','biersack-varelas']}
SOURCE_FILES=('gsrim/stopping_policy.py','gsrim/stopping_validation.py',
              'gsrim/se_tables.py','gsrim/iaea_stopping.py',
              'gsrim/electronic_stopping.py','gsrim/stopping_materials.py','gsrim/element_defaults.py')


def source_hashes():
    return {name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCE_FILES}


def key_for(projectile,target,phase):
    return '/'.join((projectile,target,phase))


def validate_policy(document,index):
    if document.get('schema')!=SCHEMA or document.get('parameters')!=PARAMETERS:
        raise ValueError('incompatible policy schema or frozen parameters')
    training_hash=document.get('training_csv_sha256')
    if (not isinstance(training_hash,str) or len(training_hash)!=64
        or training_hash!=getattr(index,'source_sha256',None)):
        raise ValueError('policy training-data hash does not match the loaded CSV')
    if document.get('source_files_sha256')!=source_hashes():
        raise ValueError('policy physics-source hash does not match the loaded implementation')
    if not isinstance(document.get('materials'),dict):
        raise ValueError('policy lacks a material decision table')
    if document.get('nested_evaluation_performed') is not True:
        raise ValueError('policy lacks the nested evaluation record')
    for material in document['materials'].values():
        if not isinstance(material,dict) or not isinstance(material.get('decisions'),list):
            raise ValueError('invalid material policy record')
        for entry in material.get('decisions',[]):
            if not isinstance(entry,dict):
                raise ValueError('invalid policy decision record')
            if entry.get('choice') not in (None,'direct-table','biersack-varelas'):
                raise ValueError('invalid policy candidate')
            bounds=entry.get('calibration_energy_per_u_ev')
            if bounds is not None and (len(bounds)!=2 or not all(np.isfinite(bounds))
                                       or not 0<bounds[0]<=bounds[1]):
                raise ValueError('invalid policy support bounds')
    return document


def load_policy(index,path=None):
    """Load and bind a precomputed policy; never fit during simulation."""
    path=Path(path or os.environ.get('GSRIM_STOPPING_POLICY',str(DEFAULT_POLICY_PATH)))
    try:
        raw=path.read_bytes();document=json.loads(raw.decode('utf-8'))
        validate_policy(document,index)
    except (OSError,ValueError,TypeError,KeyError) as error:
        return None,{'quality':'unassessed','policy_status':'unavailable-or-incompatible',
                     'policy_reason':str(error),'policy_path':str(path),
                     'unknown_prior':'legacy-auto'}
    return document,{'policy_status':'loaded','policy_path':str(path),
                     'policy_sha256':hashlib.sha256(raw).hexdigest(),
                     'policy_training_sha256':document['training_csv_sha256']}


def smooth_window(energies,lo,hi,width_decades):
    """C1 finite-support switch, identically zero outside calibration bounds."""
    e=np.asarray(energies,dtype=float)
    result=np.zeros_like(e)
    if not lo<hi:
        return result
    x=np.log10(e);a,b=np.log10(lo),np.log10(hi)
    width=min(width_decades,(b-a)/2)
    if width<=0:
        return result
    t=np.clip(np.minimum((x-a)/width,(b-x)/width),0,1)
    result=t*t*(3-2*t)
    return result


def apply_decisions(energies_per_u,table,analytic,covered,decisions):
    """Apply the exact same frozen switch in outer tests and production.

    Unknown regions keep the legacy table/BV support mask. Only calibrated
    BV overrides are blended, in log Se. Original data-support discontinuities
    are diagnosed separately; this function does not claim to remove them.
    """
    e=np.asarray(energies_per_u,dtype=float)
    table=np.asarray(table,dtype=float);analytic=np.asarray(analytic,dtype=float)
    covered=np.asarray(covered,dtype=bool)
    if (e.shape!=table.shape or e.shape!=analytic.shape or e.shape!=covered.shape
        or np.any(~np.isfinite(e)) or np.any(e<=0) or np.any(~np.isfinite(table))
        or np.any(table<=0) or np.any(~np.isfinite(analytic)) or np.any(analytic<=0)):
        raise ValueError('Invalid policy interpolation arrays')
    base=np.where(covered,table,analytic)
    weight=np.zeros_like(e);assessed=np.zeros(e.shape,dtype=bool);regions=[]
    for entry in decisions:
        bounds=entry.get('calibration_energy_per_u_ev')
        if entry.get('choice') is None or bounds is None:
            continue
        lo,hi=bounds
        support=covered & (e>=lo) & (e<=hi)
        assessed |= support
        gate=smooth_window(e,lo,hi,PARAMETERS['transition_decades'])*covered
        if entry['choice']=='biersack-varelas':
            weight=np.maximum(weight,gate)
        if np.any(support):
            regions.append({k:v for k,v in entry.items() if k!='calibration_records'})
    result=np.exp((1-weight)*np.log(base)+weight*np.log(analytic))
    # Exactly preserve legacy values wherever no override is active.
    result=np.where(weight>0,result,base)
    return result,{'quality':'publication-cv-assessed' if np.any(assessed) else 'unassessed',
        'assessed_nodes':int(assessed.sum()),'bv_override_nodes':int((weight>0).sum()),
        'blended_nodes':int(((weight>0)&(weight<1)).sum()),
        'unknown_prior':'legacy-auto','decisions_used':regions,
        'transition_rule':'C1 smoothstep in log10(E/u); geometric Se blend; fixed 0.05 decade interior ramps',
        'uncertainty_label':'publication residual diagnostics; not a confidence or prediction interval',
        'support_boundary_status':'baseline table/analytic support switches retained; not certified continuous'}


def _metrics(prediction,observation):
    from .stopping_validation import error_metrics
    values=error_metrics(prediction,observation)
    if values is not None:
        values['median_absolute_log_error']=float(np.median(np.abs(np.log(prediction/observation))))
    return values


def calibrate_material(series,groups,mapping,*,excluded=frozenset(),cache=None):
    """Inner publication CV only; outer publication IDs never enter donors."""
    from .iaea_stopping import ATOMIC_MASS
    from .stopping_validation import training_curve,analytic_curve
    cache={} if cache is None else cache
    available={p:experiments for p,experiments in groups.items() if p not in excluded}
    per_region=defaultdict(list);expected=defaultdict(int)
    for held,experiments in sorted(available.items()):
        omitted=frozenset((*excluded,held))
        if omitted not in cache:
            train=[e for pub,exs in groups.items() if pub not in omitted for e in exs]
            cache[omitted]=training_curve(series,train,mapping)
        curve=cache[omitted]
        energies=np.concatenate([e.energy_ev for e in experiments])
        observed=np.concatenate([e.stopping_ev_a for e in experiments])
        per_u=energies/ATOMIC_MASS[series.projectile]
        analytic=analytic_curve(series,energies,'biersack-varelas')
        for label,lo,hi in REGIONS:
            mask=(per_u>=lo)&((per_u<hi) if hi is not None else True)
            expected[label]+=int(mask.sum())
            if curve is None or analytic is None:
                continue
            mask &= curve.covers(energies)
            if not np.any(mask):
                continue
            prediction=np.exp(np.interp(np.log(energies[mask]),np.log(curve.energy_ev),np.log(curve.se_ev_a)))
            per_region[label].append({'publication':held,'points':int(mask.sum()),
                'energy_per_u_ev':[float(per_u[mask].min()),float(per_u[mask].max())],
                'direct-table':_metrics(prediction,observed[mask]),
                'biersack-varelas':_metrics(analytic[mask],observed[mask])})
    decisions=[]
    for label,lo,hi in REGIONS:
        records=per_region[label]
        losses={model:float(np.mean([r[model]['median_absolute_log_error'] for r in records])) if records else None
                for model in PARAMETERS['candidates']}
        enough=len(records)>=PARAMETERS['min_calibration_publications']
        choice=(min(losses,key=lambda m:(losses[m],m!='direct-table')) if enough else None)
        span=([min(r['energy_per_u_ev'][0] for r in records),max(r['energy_per_u_ev'][1] for r in records)]
              if records else None)
        if span is not None and span[0]==span[1]:
            choice=None
        residuals={model:[r[model]['median_absolute_relative_error'] for r in records] for model in losses}
        decisions.append({'region':label,'region_bounds_per_u_ev':[lo,hi],
            'choice':choice,'quality':'publication-cv-assessed' if choice else 'unassessed',
            'reason':('inner-CV frozen loss selection' if choice else 'insufficient paired publications or energy span'),
            'calibration_publications':len(records),'available_publications':len(available),
            'calibration_points':sum(r['points'] for r in records),'candidate_points':expected[label],
            'support_fraction':sum(r['points'] for r in records)/expected[label] if expected[label] else 0.,
            'calibration_energy_per_u_ev':span,'inner_mean_median_absolute_log_error':losses,
            'publication_residual_quantiles':{model:[float(x) for x in np.quantile(v,[.1,.5,.9])] if v else None
                                             for model,v in residuals.items()},
            'uncertainty_label':'empirical cross-publication MedAPE quantiles; not a confidence interval',
            'calibration_records':records})
    return decisions


def build_policy(index,*,projectiles=None,targets=None,max_materials=None,nested=True):
    from .iaea_stopping import ATOMIC_MASS
    from .stopping_validation import publication_map,publication_id,training_curve,analytic_curve,macro_metrics
    mapping=publication_map(index);materials={};outer=[];score=defaultdict(list)
    strata=defaultdict(lambda:defaultdict(list))
    eligible=0
    for (ion,target,phase),series in sorted(index.phase_series.items()):
        if (projectiles and ion not in projectiles) or (targets and target not in targets):
            continue
        groups=defaultdict(list)
        for experiment in series.experiments:
            identity=publication_id(experiment,mapping)
            if identity is not None:
                groups[identity].append(experiment)
        # No formula inference means BV cannot be a paired candidate. Keep an
        # explicit unassessed material entry instead of inventing composition.
        analytic_ok=analytic_curve(series,np.array([series.energy_ev[0]]),'biersack-varelas') is not None
        if max_materials is not None and eligible>=max_materials:
            break
        cache={}
        if not analytic_ok or len(groups)<2:
            decisions=[]
        else:
            eligible+=1
            decisions=calibrate_material(series,groups,mapping,cache=cache)
        materials[key_for(ion,target,phase)]={'projectile':ion,'target':target,'phase':phase,
            'publications':len(groups),'source_kinds':sorted({m.source_kind for ex in series.experiments for m in ex.measurements}),
            'support_intervals_per_u_ev':[[a/ATOMIC_MASS[ion],b/ATOMIC_MASS[ion]] for a,b in series.support_intervals],
            'quality':'publication-cv-assessed' if any(d['choice'] for d in decisions) else 'unassessed',
            'decisions':decisions,'unknown_prior':'legacy-auto',
            'reason':None if decisions else 'no paired analytic composition or fewer than two identified publications'}
        if not nested or not analytic_ok or len(groups)<2:
            continue
        for held,experiments in sorted(groups.items()):
            excluded=frozenset([held])
            if excluded not in cache:
                train=[e for pub,exs in groups.items() if pub!=held for e in exs]
                cache[excluded]=training_curve(series,train,mapping)
            curve=cache[excluded]
            energy=np.concatenate([e.energy_ev for e in experiments]);obs=np.concatenate([e.stopping_ev_a for e in experiments])
            analytic=analytic_curve(series,energy,'biersack-varelas')
            covered=curve.covers(energy) if curve is not None else np.zeros(len(energy),dtype=bool)
            table=(np.exp(np.interp(np.log(energy),np.log(curve.energy_ev),np.log(curve.se_ev_a)))
                   if curve is not None else analytic.copy())
            inner=calibrate_material(series,groups,mapping,excluded=excluded,cache=cache)
            prediction,selection=apply_decisions(energy/ATOMIC_MASS[ion],table,analytic,covered,inner)
            baseline=np.where(covered,table,analytic)
            metrics={name:{'shared_training_support':_metrics(pred[covered],obs[covered]) if np.any(covered) else None,
                           'all_observations':_metrics(pred,obs)}
                     for name,pred in [('legacy-direct-or-BV',baseline),('nested-quality-aware',prediction),('BV',analytic)]}
            for name,values in metrics.items():
                if values['shared_training_support']:
                    score[name].append((held,values['shared_training_support']))
            for label,lo,hi in REGIONS:
                per_u=energy/ATOMIC_MASS[ion]
                mask=covered&(per_u>=lo)&((per_u<hi) if hi is not None else True)
                if np.any(mask):
                    for name,pred in [('legacy-direct-or-BV',baseline),('nested-quality-aware',prediction),('BV',analytic)]:
                        strata[label][name].append((held,_metrics(pred[mask],obs[mask])))
            outer.append({'projectile':ion,'target':target,'phase':phase,'held_publication':held,
                'outer_training_publications':len(groups)-1,'final_calibration_publications':len(groups),
                'held_references':sorted({e.reference for e in experiments}),
                'held_points':int(len(energy)),'training_supported_points':int(covered.sum()),
                'inner_decisions':[{k:v for k,v in d.items() if k!='calibration_records'} for d in inner],
                'inner_publication_ids':sorted(set(r['publication'] for d in inner for r in d['calibration_records'])),
                'selection':selection,'models':metrics,
                'calibration_size_warning':len(groups)-1<PARAMETERS['min_calibration_publications']})
    policy={'schema':SCHEMA,'parameters':PARAMETERS,'training_csv_sha256':index.source_sha256,
        'training_csv_path':index.source_path,'source_files_sha256':source_hashes(),'materials':materials,
        'nested_evaluation_performed':nested,
        'limitations':['Policy calibration is not independent experimental certification.',
                      'Unknown or stale policy preserves legacy auto, including direct measurements when compatible.',
                      'Nested report evaluates only the direct-material component, not unchanged NIST preference or Bragg fallback.',
                      'Outer training folds can have fewer publications than the final fitted policy; calibration_size_warning is explicit.',
                      'No 0.3 exposed development-set point or new reserve-set outcome is used for thresholds or candidate fitting.']}
    report={'schema':SCHEMA,'parameters':PARAMETERS,'training_csv_sha256':index.source_sha256,
        'materials':len(materials),'calibratable_materials':eligible,'outer_folds':outer,
        'summary':{name:macro_metrics(values) for name,values in score.items()},
        'stratified_summary':{label:{name:macro_metrics(values) for name,values in group.items()}
                              for label,group in strata.items()},
        'outer_folds_with_bv_override':sum(f['selection']['bv_override_nodes']>0 for f in outer),
        'outer_folds_below_final_calibration_size':sum(f['calibration_size_warning'] for f in outer),
        'policy_decision_counts':{name:sum(d.get('choice')==name for m in materials.values() for d in m['decisions'])
                                  for name in ['direct-table','biersack-varelas',None]},
        'limitations':policy['limitations']}
    return policy,report
