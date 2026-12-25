"""Publication-group holdout diagnostics for provider-compiled stopping data.

No production fit is trained by this module. DOI/reference connected groups
are held out together, across isotope datasets and targets. Scores are only
calculated inside training-supported energy domains. Legacy provenance and
cross-paper reuse cannot be certified from this CSV alone.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import unquote

import numpy as np

from .element_defaults import ELEMENT_RECORDS
from .iaea_stopping import ATOMIC_MASS, StoppingSeries, load_index
from .se_tables import se_for_pair, build_tau
from .stopping_materials import formula_fractions

MODELS=('current','publication-balanced','lindhard-scharff','biersack-varelas')


def normalized_doi(value):
    value=unquote(str(value or '')).strip().casefold()
    value=re.sub(r'^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)','',value)
    return value if re.fullmatch(r'10\.\d{4,9}/\S+',value) else None


def reference_token(value):
    value=' '.join(str(value or '').strip().casefold().split())
    if value in {'','unidentified experiment','unknown','n/a','none','-'}:
        return None
    return 'ref:'+value


def experiment_tokens(experiment):
    tokens={reference_token(experiment.reference)}
    for measurement in experiment.measurements:
        tokens.add(reference_token(measurement.reference))
        doi=normalized_doi(measurement.doi)
        if doi:
            tokens.add('doi:'+doi)
    tokens.discard(None)
    return tokens


def publication_map(index):
    """Conservative connected components: a shared DOI OR ref joins groups.

    DOI aliases and references shared across isotopes/targets cannot leak into
    the training curve. A conflicting metadata chain merges conservatively;
    it never claims that all publications/underlying experiments are unique.
    """
    parent={}
    def find(x):
        parent.setdefault(x,x)
        if parent[x]!=x:
            parent[x]=find(parent[x])
        return parent[x]
    def join(a,b):
        a,b=find(a),find(b)
        if a!=b:
            parent[max(a,b)]=min(a,b)
    for series in index.phase_series.values():
        for experiment in series.experiments:
            tokens=sorted(experiment_tokens(experiment))
            for token in tokens:
                find(token)
                join(tokens[0],token)
    components=defaultdict(list)
    for token in parent:
        components[find(token)].append(token)
    canonical={root:min(tokens,key=lambda s:(not s.startswith('doi:'),s))
               for root,tokens in components.items()}
    return {token:canonical[find(token)] for token in parent}


def publication_id(experiment, mapping):
    tokens=experiment_tokens(experiment)
    return mapping[next(iter(tokens))] if tokens else None


def training_curve(template, experiments, mapping, *, weighting='current'):
    """Rebuild exclusively from training nodes; never use held-out energies."""
    if not experiments:
        return None
    grid=np.unique(np.concatenate([x.energy_ev for x in experiments]))
    if len(grid)<4:
        return None
    samples=np.full((len(experiments),len(grid)),np.nan)
    intervals=[]
    for i,experiment in enumerate(experiments):
        supported=(grid>=experiment.energy_ev[0]) & (grid<=experiment.energy_ev[-1])
        samples[i,supported]=np.interp(np.log(grid[supported]),np.log(experiment.energy_ev),
                                       np.log(experiment.stopping_ev_a))
        intervals.append((float(experiment.energy_ev[0]),float(experiment.energy_ev[-1])))
    # Empty slices arise for disjoint publication supports. They stay unknown.
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',category=RuntimeWarning)
        if weighting=='publication-balanced':
            grouped=defaultdict(list)
            for i,experiment in enumerate(experiments):
                grouped[publication_id(experiment,mapping)].append(i)
            samples=np.array([np.nanmedian(samples[ids],axis=0) for ids in grouped.values()])
        center=np.nanmedian(samples,axis=0)
    merged=[]
    for lo,hi in sorted(intervals):
        if merged and lo<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(merged[-1][1],hi))
        else:
            merged.append((lo,hi))
    return StoppingSeries(template.projectile,template.target,grid,np.exp(center),len(grid),
        tuple(sorted({x.reference for x in experiments})),phase=template.phase,
        reference_density_g_cm3=template.reference_density_g_cm3,
        experiments=tuple(experiments),support_intervals=tuple(merged),
        source_sha256=template.source_sha256,evaluation=weighting+' training-only holdout curve')


def analytic_curve(series, energies, model):
    composition=formula_fractions(series.target)
    if composition is None or not all(s in ELEMENT_RECORDS for s in composition):
        return None
    species=[(s,ELEMENT_RECORDS[s]['z'],ELEMENT_RECORDS[s]['mass_u'],f)
             for s,f in composition.items()]
    rho=series.reference_density_g_cm3 or 1.
    average_mass=sum(m*f for _,_,m,f in species)
    number_density=rho*6.02214076e23/average_mass/1e24
    return se_for_pair(series.projectile,ELEMENT_RECORDS[series.projectile]['z'],
        ATOMIC_MASS[series.projectile],species,number_density,rho,energies,model=model)[0]


def error_metrics(prediction,observation):
    p=np.asarray(prediction,dtype=float);o=np.asarray(observation,dtype=float)
    if (p.shape!=o.shape or not len(p) or np.any(~np.isfinite(p)) or np.any(~np.isfinite(o))
        or np.any(p<=0) or np.any(o<=0)):
        return None
    relative=p/o-1.
    return {'observations':int(len(p)),
            'median_absolute_relative_error':float(np.median(np.abs(relative))),
            'median_signed_relative_error':float(np.median(relative)),
            'log_rmse':float(np.sqrt(np.mean(np.log(p/o)**2)))}


def macro_metrics(rows):
    """One publication is one aggregate vote, including across target pairs."""
    grouped=defaultdict(list)
    for publication,metrics in rows:
        if metrics is not None:
            grouped[publication].append(metrics)
    keys=('median_absolute_relative_error','median_signed_relative_error','log_rmse')
    publication_means={publication:{key:float(np.mean([m[key] for m in values])) for key in keys}
                       for publication,values in grouped.items()}
    result={'publications':len(grouped),'pair_publication_folds':sum(map(len,grouped.values())),
            'observations':sum(m['observations'] for values in grouped.values() for m in values)}
    for key in keys:
        values=[m[key] for m in publication_means.values()]
        result['mean_publication_'+key]=float(np.mean(values)) if values else None
        result['median_publication_'+key]=float(np.median(values)) if values else None
    return result


def energy_region(energy_per_u):
    return np.where(energy_per_u<1e3,'below-1-keV-u',
           np.where(energy_per_u<25e3,'1-to-25-keV-u',
           np.where(energy_per_u<1e6,'25-to-1000-keV-u','above-1000-keV-u')))


def evaluate_index(index, *, models=MODELS, projectiles=None, targets=None, phases=None, max_folds=None):
    if not models or any(m not in MODELS for m in models):
        raise ValueError('Unknown or empty holdout model selection')
    if max_folds is not None and max_folds<1:
        raise ValueError('max_folds must be positive')
    mapping=publication_map(index)
    folds=[];coverage=[];scores=defaultdict(list);strata=defaultdict(lambda:defaultdict(list))
    for key,series in sorted(index.phase_series.items()):
        ion,target,phase=key
        if ((projectiles and ion not in projectiles) or (targets and target not in targets)
            or (phases and phase not in phases)):
            continue
        groups=defaultdict(list);unknown=[]
        for experiment in series.experiments:
            identity=publication_id(experiment,mapping)
            (groups[identity] if identity else unknown).append(experiment)
        coverage.append({'projectile':ion,'target':target,'phase':phase,
            'publications':len(groups),'experiment_isotope_groups':len(series.experiments),
            'unknown_identity_groups':len(unknown),'retained_raw_observations':sum(len(e.measurements) for e in series.experiments),
            'energy_per_u_ev':[float(series.energy_ev[0]/ATOMIC_MASS[ion]),float(series.energy_ev[-1]/ATOMIC_MASS[ion])],
            'can_holdout':len(groups)>=2,'support_intervals_ev':[list(x) for x in
                (series.support_intervals or ((series.energy_ev[0],series.energy_ev[-1]),))]})
        if len(groups)<2:
            continue
        for identity,held in sorted(groups.items()):
            if max_folds is not None and len(folds)>=max_folds:
                break
            # Unknown-source identities are never training donors for strict holdout.
            train=[e for other,exs in groups.items() if other!=identity for e in exs]
            curves={m:training_curve(series,train,mapping,weighting=m)
                    for m in ('current','publication-balanced')}
            energies=np.concatenate([e.energy_ev for e in held])
            observations=np.concatenate([e.stopping_ev_a for e in held])
            support=curves['current'].covers(energies) if curves['current'] is not None else np.zeros(len(energies),dtype=bool)
            fold={'projectile':ion,'target':target,'phase':phase,'held_publication':identity,
                'held_references':sorted({e.reference for e in held}),
                'held_dois':sorted({normalized_doi(m.doi) for e in held for m in e.measurements if normalized_doi(m.doi)}),
                'training_publications':sorted(other for other in groups if other!=identity),
                'held_isotope_groups':len(held),'held_unique_experiment_energy_points':int(len(energies)),
                'training_supported_points':int(support.sum()),
                'training_coverage_fraction':float(support.mean()),'models':{}}
            for model in models:
                curve=curves.get(model)
                if model in ('current','publication-balanced'):
                    pred=(np.exp(np.interp(np.log(energies),np.log(curve.energy_ev),np.log(curve.se_ev_a)))
                          if curve is not None else None)
                else:
                    pred=analytic_curve(series,energies,model)
                metric=error_metrics(pred[support],observations[support]) if pred is not None and np.any(support) else None
                fold['models'][model]={'common_support_metrics':metric,
                    'all_observation_metrics':error_metrics(pred,observations) if pred is not None and model in ('lindhard-scharff','biersack-varelas') else None,
                    'unavailable_reason':('unparsed material composition' if pred is None and model in ('lindhard-scharff','biersack-varelas') else
                                          'no training-supported points' if metric is None else None)}
                if metric is not None:
                    scores[model].append((identity,metric))
                    labels=energy_region(energies/ATOMIC_MASS[ion])
                    for label in np.unique(labels[support]):
                        mask=support & (labels==label)
                        strata[str(label)][model].append((identity,error_metrics(pred[mask],observations[mask])))
                    family='light-H-He' if ELEMENT_RECORDS[ion]['z']<=2 else 'ions-Z-greater-than-2'
                    strata[family][model].append((identity,metric))
            folds.append(fold)
    matched=defaultdict(list)
    for fold in folds:
        if all(fold['models'][m]['common_support_metrics'] is not None for m in models):
            for model in models:
                matched[model].append((fold['held_publication'],fold['models'][model]['common_support_metrics']))
    return {'schema':1,'quantity':'electronic stopping at fixed reference mass/density; not implantation range',
        'source_path':index.source_path,'source_sha256':index.source_sha256,
        'source_classification':index.source_classification,
        'excluded_model_references':index.excluded_model_references,
        'import_accepted_rows':index.accepted_rows,'import_rejected_rows':index.rejected_rows,
        'accepted_observations_not_in_transport_curves':index.accepted_rows-sum(
            len(e.measurements) for s in index.phase_series.values() for e in s.experiments),
        'models':list(models),'summary':{m:macro_metrics(scores[m]) for m in models},
        'matched_model_summary':{m:macro_metrics(matched[m]) for m in models},
        'matched_model_summary_rule':'Identical publication/pair folds and training-supported energy points where every selected model can be evaluated.',
        'coverage_totals':{'selected_series':len(coverage),'can_holdout_series':sum(c['can_holdout'] for c in coverage),
            'publication_pair_folds':len(folds),'training_supported_folds':sum(f['training_supported_points']>0 for f in folds),
            'held_unique_experiment_energy_points':sum(f['held_unique_experiment_energy_points'] for f in folds),
            'training_supported_points':sum(f['training_supported_points'] for f in folds)},
        'stratified_summary':{label:{m:macro_metrics(values[m]) for m in models} for label,values in strata.items()},
        'coverage':coverage,'folds':folds,
        'fold_limit':max_folds,'limitations':[
            'DOI/ref connected-publication holdout, not a guarantee of independent underlying experimental data.',
            'Legacy provider-unspecified records are not reclassified as verified measurements by absence of a known-model label.',
            'No held-out point defines training interpolation nodes; unknown publication identities are excluded as donors.',
            'Comparison summaries score shared training support only; unsupported energy gaps are counted, never extrapolated into a score.',
            'Models unable to parse a material have smaller individual summaries; use matched_model_summary for fair cross-model comparisons.',
            'Metrics first summarize points per publication/pair, then average across pairs within each publication, then give each publication one vote.',
            'Reported percent errors are retained metadata, not independent inverse-variance weights or confidence intervals.',
            'Publication-balanced is an offline candidate, not enabled in production by this evaluation.',
            'Direct-material holdout does not independently validate NIST automatic selection or Bragg compound fallback.',
            'Single-point/short datasets absent from transport curves are not reconstructed by this transport-curve holdout audit.'
        ]}


def integration_diagnostics(node_counts=(64,160,320,640,1280)):
    """Closed-form tests plus grid sensitivity on representative actual Se(E).

    Dense reference is a numerical comparison of the same source-selection
    rule, not physical truth. GPU's piecewise-linear E/tau mapping is diagnosed
    separately from the now-exact node integrals.
    """
    from .compounds import layer_from_compound,get_element
    from .materials import Species,Layer
    closed=[];actual=[]
    for n in node_counts:
        e=np.geomspace(3.,5e6,n);se=.07*np.sqrt(e)
        exact=2*(np.sqrt(e)-np.sqrt(e[0]))/.07
        legacy=np.concatenate(([0.],np.cumsum(np.diff(e)*.5*(1/se[1:]+1/se[:-1]))))
        tau=build_tau(e,se)
        closed.append({'nodes':n,'analytic_LS_end_a':float(exact[-1]),
            'legacy_node_relative_error':float(legacy[-1]/exact[-1]-1),
            'power_law_node_relative_error':float(tau[-1]/exact[-1]-1),
            'midpoint_E_tau_linear_max_relative_error':float(np.max(np.abs(
                np.interp(np.sqrt(e[:-1]*e[1:]),e,tau)/(2*(np.sqrt(np.sqrt(e[:-1]*e[1:]))-np.sqrt(e[0]))/.07)-1)))})
    for ion,material,kev in [('H','Si',10),('He','SiC',100),('Ar','Si',100),('Au','W',100)]:
        layer=layer_from_compound(material);rho=layer['density_g_cm3']
        total=sum(s['amount'] for s in layer['species'])
        species=[(s['symbol'],s['z'],s['mass_u'],s['amount']/total) for s in layer['species']]
        density=rho*6.02214076e23/sum(m*f for _,_,m,f in species)/1e24
        projectile=get_element(ion);start=kev*1000.
        dense=np.geomspace(3.,start,32768)
        se,source=se_for_pair(ion,projectile['z'],projectile['mass_u'],species,density,rho,dense)
        reference=build_tau(dense,se)[-1]
        rows=[]
        for n in node_counts:
            # Use the same wide production energy span, then interpolate E/tau
            # as the GPU does at the initial ion energy.
            e=np.geomspace(3.,max(1e6,start*5),n)
            se,_=se_for_pair(ion,projectile['z'],projectile['mass_u'],species,density,rho,e)
            legacy=np.concatenate(([0.],np.cumsum(np.diff(e)*.5*(1/se[1:]+1/se[:-1]))))
            rows.append({'nodes':n,'legacy_relative_to_dense':float(np.interp(start,e,legacy)/reference-1),
                         'power_law_relative_to_dense':float(np.interp(start,e,build_tau(e,se))/reference-1)})
        actual.append({'projectile':ion,'target':material,'energy_kev':kev,
                       'dense_reference_nodes':32768,'source':source,
                       'electronic_only_path_a':float(reference),'grids':rows})
    return {'closed_form_LS':closed,'actual_source_grid_sensitivity':actual,
            'limitations':['Electronic-only path excludes nuclear scattering; not an implantation range.',
                           'Analytic segment quadrature does not remove GPU E/tau linear interpolation error or data/analytic boundary discretization.']}


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',type=Path)
    parser.add_argument('--output',type=Path,default=Path('results/release-0.3-20261101/physics/holdout.json'))
    parser.add_argument('--projectile',action='append')
    parser.add_argument('--target',action='append')
    parser.add_argument('--phase',choices=['solid','gas','liquid','unspecified'],action='append')
    parser.add_argument('--max-folds',type=int)
    parser.add_argument('--with-integration',action='store_true')
    args=parser.parse_args(argv)
    source_paths=[Path(__file__).with_name(name) for name in
                  ['stopping_validation.py','iaea_stopping.py','se_tables.py',
                   'electronic_stopping.py','stopping_materials.py','element_defaults.py']]
    source_hashes={str(path.relative_to(Path(__file__).parents[1])).replace('\\','/'):
                   hashlib.sha256(path.read_bytes()).hexdigest() for path in source_paths}
    report=evaluate_index(load_index(args.csv),projectiles=args.projectile,targets=args.target,
                          phases=args.phase,max_folds=args.max_folds)
    if args.with_integration:
        report['integration']=integration_diagnostics()
    report['source_files_sha256']=source_hashes
    if any(hashlib.sha256(path.read_bytes()).hexdigest()!=source_hashes[
            str(path.relative_to(Path(__file__).parents[1])).replace('\\','/')] for path in source_paths):
        raise RuntimeError('Source changed during evaluation; rerun against a stable revision')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({'report':str(args.output),'series':len(report['coverage']),
                      'folds':len(report['folds']),'summary':report['summary']},ensure_ascii=False,indent=2))
    return 0


if __name__=='__main__':
    raise SystemExit(main())
