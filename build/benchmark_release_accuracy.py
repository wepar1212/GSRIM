"""Frozen-model stopping benchmark against a curated, out-of-library paper set.

The newer IAEA download mixes experiments with SRIM and other model curves.
Only the reviewed reference whitelist below is eligible. Entire publication
identities and duplicate normalized observations are checked against training.
This evaluates electronic stopping, not whole-transport range accuracy.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

# Primary publisher/author-institution records and IAEA's attributed numerical
# observations were checked on 2026-11-01. Paper access depth is explicit.
PAPERS = {
    "Cam2023": {"doi":"10.1016/j.nimb.2023.07.001", "title":"Energy loss profile measurements using the ACTAR TPC demonstrator active target",
        "primary_url":"https://flore.unifi.it/retrieve/0ea2e01c-da7d-4213-abdc-663c5c019c9b/1-s2.0-S0168583X23003087-main.pdf", "verified":"author-institution PDF record/snippet and IAEA attribution; local PDF retrieval failed (TLS/403)"},
    "Tor2026": {"doi":"10.1016/j.nimb.2026.166276", "title":"Measurement of the stopping power for 12C in 4He gas",
        "primary_url":"https://www-nds.iaea.org/stopping/", "verified":"IAEA attributed data, method and DOI; original publisher full text not retrieved"},
    "Pon2025": {"doi":"10.1103/vq33-8h15", "title":"Role of alloying and defects in light ion energy dissipation in iron",
        "primary_url":"https://journals.aps.org/prb/abstract/10.1103/vq33-8h15", "verified":"publisher record and author-institution published PDF"},
    "Cat2026": {"doi":"10.1016/j.nimb.2026.166005", "title":"Stopping power determination of 4He and 1H in Sc, Gd and Yb using a bulk sample method",
        "primary_url":"https://www.sciencedirect.com/science/article/pii/S0168583X26000066", "verified":"publisher abstract and IAEA attributed observations"},
    "Val2026": {"doi":"10.1007/s00339-026-09807-5", "title":"Electronic stopping cross sections of rhodium for protons and determination of the mean excitation energy",
        "primary_url":"https://researchportal.ulisboa.pt/en/publications/electronic-stopping-cross-sections-of-rhodium-for-protons-and-det/", "verified":"author-institution publication record and IAEA attributed observations"},
    "Mts2026": {"doi":"10.1016/j.radphyschem.2026.113975", "title":"Stopping force of He+ in W, Pt, Mo, and Cr targets at energies between 550 keV and 3000 keV using the forward scattering and backscattering methods",
        "primary_url":"https://www.sciencedirect.com/science/article/abs/pii/S0969806X26003853", "verified":"publisher abstract and IAEA attributed observations"},
    "Pir2026": {"doi":"10.1016/j.nimb.2026.166114", "title":"Uncertainty minimization in electronic stopping cross-section measurements using the backscattering method",
        "primary_url":"https://www.sciencedirect.com/science/article/pii/S0168583X26001151", "verified":"publisher abstract and IAEA attributed observations"},
}
for _ref,_record in PAPERS.items():
    _record['primary_metadata_checked'] = _ref!='Tor2026'

# A formula-shaped label is not sufficient evidence of composition: P10 is a
# named detector gas, not elemental phosphorus. Unspecified alloys and named
# gas mixtures are excluded until their actual composition is represented.
PAPER_TARGETS = {
    'Cam2023':{'CF4'}, 'Tor2026':{'He'}, 'Pon2025':{'Fe'},
    'Cat2026':{'Sc','Gd','Yb'}, 'Val2026':{'Rh'},
    'Mts2026':{'W','Cr','Mo','Pt'}, 'Pir2026':{'Au'},
}


def normalized_doi(value):
    value=str(value or '').strip().lower()
    value=re.sub(r'^(?:https?://)?(?:dx\.)?doi\.org/', '', value)
    return re.sub(r'^doi:\s*', '', value).strip().rstrip('.')


def normalized_observation(row):
    """Return E/m (eV/u), mass stopping (MeV cm2/mg), paired value/unit only."""
    from gsrim.iaea_stopping import ATOMIC_MASS, energy_to_ev, canonical_phase
    ion=row['projectile_name'].strip();target=row['target_name'].strip()
    e_ref=energy_to_ev(row['energy'],row['energy_unit'],ion,row.get('ion_isotope',''))
    e_per_u=e_ref/ATOMIC_MASS[ion]
    converted=(row.get('stopping_power_converted') or '').strip()
    converted_unit=(row.get('stopping_unit_converted') or '').strip()
    value=float(converted if converted and converted_unit else row['stopping_power'])
    unit=(converted_unit if converted and converted_unit else row['stopping_unit']).lower().replace(' ','')
    if unit in ('mev/(mg/cm2)','mev/(mg/cm^2)'):
        mass=value
    elif unit in ('mev/(g/cm2)','mev/(g/cm^2)','mevcm2/g','mevcm^2/g'):
        mass=value/1000.
    else:
        raise ValueError('unsupported mass-stopping representation')
    if not all(math.isfinite(x) and x>0 for x in (e_per_u,mass)):
        raise ValueError('nonpositive or nonfinite observation')
    return ion,target,canonical_phase(row.get('phase')),e_per_u,mass,e_ref


def metric(observed,predicted):
    a=np.asarray(observed);b=np.asarray(predicted)
    if not len(a):
        return None
    error=b/a-1
    return {'n':len(a),'median_absolute_relative_error':float(np.median(abs(error))),
            'p90_absolute_relative_error':float(np.quantile(abs(error),.9)),
            'median_relative_bias':float(np.median(error)),
            'rms_log_error':float(np.sqrt(np.mean(np.log(b/a)**2)))}


@contextmanager
def frozen_stopping_tables(index,nist):
    """Freeze this evaluation without changing the caller's data caches."""
    from gsrim import se_tables
    previous=(se_tables._INDEX_CACHE,se_tables._NIST_CACHE)
    se_tables._INDEX_CACHE,se_tables._NIST_CACHE=index,nist
    try:
        yield
    finally:
        se_tables._INDEX_CACHE,se_tables._NIST_CACHE=previous


def benchmark(training_path, reference_path, output):
    from gsrim import __version__
    from gsrim.simulation import ENGINE_REVISION
    from gsrim.iaea_stopping import ATOMIC_MASS, build_series, classify_source, load_index
    from gsrim.element_defaults import ELEMENT_RECORDS
    from gsrim.stopping_materials import formula_fractions
    from gsrim import se_tables
    from gsrim.nist_stopping import load_nist_index

    output.mkdir(parents=True,exist_ok=True)
    with training_path.open(encoding='utf-8-sig',newline='') as stream:
        training=list(csv.DictReader(stream))
    training_refs={r.get('ref_id','').strip() for r in training}
    training_dois={normalized_doi(r.get('doi')) for r in training if normalized_doi(r.get('doi'))}
    duplicates=defaultdict(list)
    for row in training:
        try:
            ion,target,phase,e,y,_=normalized_observation(row)
        except (ValueError,KeyError,TypeError):
            continue
        duplicates[ion,target,phase].append((e,y,row.get('ref_id','')))
    duplicate_arrays={key:np.asarray([(e,y) for e,y,_ in values]) for key,values in duplicates.items()}
    excluded=Counter();overlap=[];candidates=defaultdict(list);source_counts=Counter();source_ref_counts=Counter()
    total=0
    with reference_path.open(encoding='utf-8-sig',newline='') as stream:
        for line,row in enumerate(csv.DictReader(stream),2):
            total+=1;kind,_classification_reason=classify_source(row);source_counts[kind]+=1
            if kind=='known-model':source_ref_counts[row.get('ref_id','')]+=1
            ref=row.get('ref_id','').strip()
            if ref not in PAPERS:
                excluded['not_in_reviewed_experimental_whitelist']+=1;continue
            if ref in training_refs or normalized_doi(row.get('doi')) in training_dois:
                excluded['publication_identity_in_training']+=1;continue
            if normalized_doi(row.get('doi'))!=PAPERS[ref]['doi']:
                raise ValueError('Unexpected DOI for reviewed reference '+ref)
            if kind=='known-model':
                raise ValueError('A reviewed experimental reference was classified as model: '+ref)
            try:
                ion,target,phase,e,y,e_ref=normalized_observation(row)
            except (ValueError,KeyError,TypeError):
                excluded['unsupported_observation']+=1;continue
            if target not in PAPER_TARGETS[ref]:
                excluded['unverified_material_composition:'+target]+=1;continue
            old=duplicate_arrays.get((ion,target,phase))
            if old is not None:
                same=np.isclose(old[:,0],e,rtol=1e-8,atol=0)&np.isclose(old[:,1],y,rtol=1e-8,atol=0)
                if np.any(same):
                    excluded['duplicate_normalized_observation']+=1
                    overlap.append({'ref_id':ref,'line':line,'ion':ion,'target':target,'phase':phase,
                                    'energy_ev_per_u':e,'mass_stopping_mev_cm2_mg':y,
                                    'matched_training_refs':sorted({duplicates[ion,target,phase][i][2] for i in np.where(same)[0]})})
                    continue
            composition=formula_fractions(target)
            if composition is None or any(s not in ELEMENT_RECORDS for s in composition):
                excluded['unsupported_material_identity:'+target]+=1;continue
            if phase=='unspecified':
                excluded['unspecified_phase']+=1;continue
            candidates[ref,ion,target,phase].append({'raw':row,'line':line,'e':e_ref,'mass':y,'e_per_u':e,'composition':composition})

    index=load_index(training_path)
    nist_tables=load_nist_index()
    cases=[];predictions=[];reference_observations=[];per_reference=defaultdict(lambda:defaultdict(lambda:[[],[]]))
    for (ref,ion,target,phase),rows in sorted(candidates.items()):
        composition=rows[0]['composition']
        species=[(s,ELEMENT_RECORDS[s]['z'],ELEMENT_RECORDS[s]['mass_u'],f) for s,f in composition.items()]
        mean_mass=sum(m*f for _,_,m,f in species)
        # Unit reference density 1 g/cm3 cancels in mass-stopping ratios; it
        # does not claim the gas/solid actually has this density.
        density=1.;number_density=6.02214076e23/mean_mass/1e24
        energies=np.asarray([r['e'] for r in rows]);observed=np.asarray([r['mass'] for r in rows])
        models={};provenance={}
        with frozen_stopping_tables(index,nist_tables):
            for name,model in [('production-auto','auto'),('LS','lindhard-scharff'),('BV','biersack-varelas')]:
                curve,source,meta=se_tables.se_for_pair(ion,ELEMENT_RECORDS[ion]['z'],ATOMIC_MASS[ion],species,
                    number_density,density,energies,model,target_name=target,target_phase=phase,return_metadata=True)
                models[name]=curve/10.;provenance[name]={'actual_source':source,**meta}
        direct=build_series(index,ion,target,density_g_cm3=1.,phase=phase,projectile_mass_u=ATOMIC_MASS[ion])
        if direct is not None:
            supported=direct.covers(energies)
            values=np.full(len(rows),np.nan)
            values[supported]=np.exp(np.interp(np.log(energies[supported]),np.log(direct.energy_ev),np.log(direct.se_ev_a)))/10.
            models['frozen-direct-IAEA']=values
            provenance['frozen-direct-IAEA']=direct.provenance()
        results={}
        for name,values in models.items():
            valid=np.isfinite(values)&(values>0)
            results[name]={'coverage_fraction':float(valid.mean()),'scored':metric(observed[valid],values[valid]),'provenance':provenance[name]}
            per_reference[ref][name][0].extend(observed[valid].tolist())
            per_reference[ref][name][1].extend(values[valid].tolist())
            for i,r in enumerate(rows):
                predictions.append({'ref_id':ref,'doi':PAPERS[ref]['doi'],'ion':ion,'target':target,'phase':phase,
                    'source_csv_line':r['line'],'energy_ev_per_u':r['e_per_u'],
                    'observed_mass_mev_cm2_mg':r['mass'],'model':name,
                    'predicted_mass_mev_cm2_mg':float(values[i]) if valid[i] else '',
                    'relative_error':float(values[i]/r['mass']-1) if valid[i] else '',
                    'reported_error_pct_text':r['raw'].get('percentage_error','')})
        cases.append({'ref_id':ref,'doi':PAPERS[ref]['doi'],'ion':ion,'target':target,'phase':phase,
            'observations':len(rows),'energy_ev_per_u':[float(min(r['e_per_u'] for r in rows)),float(max(r['e_per_u'] for r in rows))],
            'raw_energy_units':sorted({r['raw']['energy_unit'] for r in rows}),
            'raw_stopping_units':sorted({r['raw']['stopping_unit'] for r in rows}),
            'reported_uncertainty_pct_text':sorted({r['raw'].get('percentage_error','') for r in rows}),
            'techniques':sorted({r['raw'].get('technique','') for r in rows}),
            'facilities':sorted({r['raw'].get('facility','') for r in rows}),
            'comments':sorted({r['raw'].get('comments','') for r in rows}),
            'models':results})
        reference_observations.extend(r['raw'] for r in rows)
    reference_metrics={ref:{name:metric(*values) for name,values in models.items() if values[0]} for ref,models in per_reference.items()}
    macro={name:{'papers':sum(name in x for x in reference_metrics.values()),
                 'mean_of_paper_median_absolute_relative_errors':float(np.mean([x[name]['median_absolute_relative_error'] for x in reference_metrics.values() if name in x]))}
           for name in ['production-auto','LS','BV','frozen-direct-IAEA'] if any(name in x for x in reference_metrics.values())}
    primary_macro={name:{'papers':sum(PAPERS[ref]['primary_metadata_checked'] and name in x for ref,x in reference_metrics.items()),
                         'mean_of_paper_median_absolute_relative_errors':float(np.mean([
                             x[name]['median_absolute_relative_error'] for ref,x in reference_metrics.items()
                             if PAPERS[ref]['primary_metadata_checked'] and name in x]))}
                   for name in ['production-auto','LS','BV']
                   if any(PAPERS[ref]['primary_metadata_checked'] and name in x for ref,x in reference_metrics.items())}
    bands=[]
    for label,lo,hi in [('<1 keV/u',0.,1e3),('1-25 keV/u',1e3,25e3),
                        ('25-250 keV/u',25e3,250e3),('>=250 keV/u',250e3,float('inf'))]:
        band_models={}
        for name in ['production-auto','LS','BV']:
            selected=[p for p in predictions if p['model']==name and lo<=p['energy_ev_per_u']<hi
                      and p['predicted_mass_mev_cm2_mg']!='']
            grouped=defaultdict(list)
            for p in selected:grouped[p['ref_id']].append(p)
            paper_scores=[metric([p['observed_mass_mev_cm2_mg'] for p in group],
                                 [p['predicted_mass_mev_cm2_mg'] for p in group]) for group in grouped.values()]
            band_models[name]={'observations':len(selected),'papers':len(grouped),
                'mean_of_paper_median_absolute_relative_errors':float(np.mean([s['median_absolute_relative_error'] for s in paper_scores])) if paper_scores else None}
        bands.append({'energy_reporting_bin':label,'models':band_models})
    report={'benchmark_kind':'curated experimental papers absent from frozen IAEA training library; stopping-submodel benchmark',
        'software_version':__version__,'engine_revision':ENGINE_REVISION,
        'generated_utc':datetime.now(timezone.utc).isoformat(),'data_source':'https://www-nds.iaea.org/stopping/',
        'training_csv':str(training_path.resolve()),'training_sha256':hashlib.sha256(training_path.read_bytes()).hexdigest(),
        'reference_csv':str(reference_path.resolve()),'reference_sha256':hashlib.sha256(reference_path.read_bytes()).hexdigest(),
        'source_code_sha256':{rel:hashlib.sha256((ROOT/rel).read_bytes()).hexdigest() for rel in ['gsrim/iaea_stopping.py','gsrim/se_tables.py','gsrim/electronic_stopping.py','gsrim/stopping_materials.py','gsrim/nist_stopping.py','gsrim/simulation.py','build/benchmark_release_accuracy.py']},
        'reference_file_rows':total,'reference_source_classes':dict(source_counts),'known_model_rows_by_ref':dict(source_ref_counts),
        'reviewed_papers':PAPERS,'eligible_papers':len(reference_metrics),'eligible_cases':len(cases),
        'eligible_observations':len(reference_observations),'excluded':dict(excluded),'duplicate_matches':overlap,
        'duplicate_tolerance':{'relative_E_per_u':1e-8,'relative_mass_stopping':1e-8,'identity':'ion, exact target name, canonical phase'},
        'per_reference':reference_metrics,'paper_equal_macro':macro,
        'primary_metadata_checked_paper_macro':primary_macro,
        'energy_reporting_bins':bands,'cases':cases,
        'limits':[
            'Whitelist paper/DOI absence is checked against frozen production IAEA rows; no new paper is used to fit the predicted curves.',
            'Exact normalized observation duplicates within the same ion/target/phase are removed; unrecorded shared experiments and renamed targets cannot be excluded exhaustively.',
            'Numerical measurements are IAEA transcriptions/compilations, not independently re-digitized raw detector data.',
            'Reported percentage-error strings are retained; uncertainty meaning, correlation and ranges are not converted into pointwise chi-square weights.',
            'NIST tables share historical experimental foundations; provenance independence from every benchmark source is not globally proven.',
            'Some measured stopping values are inferred using backscattering/transport models or reference targets. Publication holdout does not remove this experimental inversion dependence.',
            'Energy bins are descriptive reporting bins, not universal physical validity boundaries. Pure LS at high energy is an out-of-regime diagnostic comparator.',
            'Se curves are evaluated directly at observation energies; GPU integration/interpolation error, range, damage, sputtering and crystalline channeling are not scored here.',
            'Source classification known-model is a rejection gate, not proof all remaining provider-unspecified rows are experimental.',
            'Target-specific validation coverage is limited to the selected papers; no universal accuracy statement follows from the macro score.',
        ]}
    (output/'accuracy.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    for filename,rows in [('predictions.csv',predictions),('selected-observations.csv',reference_observations)]:
        if rows:
            with (output/filename).open('w',newline='',encoding='utf-8-sig') as stream:
                writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--training-csv',type=Path,default=ROOT/'data/stopping/extracted/StoppingPower.csv')
    parser.add_argument('--reference-csv',type=Path,default=ROOT/'results/release-0.3-20261101/benchmark/raw/StoppingPower-2026-09.csv')
    parser.add_argument('--output',type=Path,default=ROOT/'results/release-0.3-20261101/benchmark')
    args=parser.parse_args()
    result=benchmark(args.training_csv,args.reference_csv,args.output)
    print(json.dumps({k:result[k] for k in ['eligible_papers','eligible_cases','eligible_observations','reference_source_classes','paper_equal_macro','excluded']},ensure_ascii=False,indent=2))


if __name__=='__main__':
    main()
