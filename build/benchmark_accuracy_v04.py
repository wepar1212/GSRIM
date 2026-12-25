"""Prepare an unseen-paper reserve without predictions; score only after policy lock.

The 0.3 seven-paper set is development data. New standard acceptance is the
three UO2 references below; graphenic-carbon data are a distinct challenge.
Preparing and scoring are deliberately separate commands. Existing freezes
and score files are never overwritten by this harness.
"""
from __future__ import annotations

import argparse
from collections import Counter,defaultdict
import csv
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.benchmark_release_accuracy import PAPERS as DEVELOPMENT_PAPERS
from build.benchmark_release_accuracy import normalized_doi,normalized_observation,metric,frozen_stopping_tables

RESERVE_PAPERS={
    'Bob2026':{'doi':'10.1016/j.apradiso.2026.112636','cohort':'standard',
        'title':'Measurement of stopping power of UO2 for alpha particles',
        'source_url':'https://www.sciencedirect.com/science/article/abs/pii/S0969804326002204',
        'targets':{'UO2':{'U':1/3,'O':2/3}},'source_depth':'publisher abstract and IAEA attributed values',
        'method_dependency':'resonant oxygen elastic-backscattering inversion; IAEA points generated from Table 1 fitting parameters, not independent detector counts'},
    'Hos1984':{'doi':'10.1016/0167-5087(84)90678-1','cohort':'standard',
        'title':'Stopping power measurement using thick alpha sources',
        'source_url':'https://api.crossref.org/works/10.1016%2F0167-5087%2884%2990678-1',
        'targets':{'UO2':{'U':1/3,'O':2/3}},'source_depth':'publisher-deposited Crossref metadata and IAEA attribution; original full text not obtained',
        'method_dependency':'thick alpha-source spectral inference; original error correlations and calibration not independently reconstructed'},
    'Nit1973':{'doi':'10.1103/physrevb.8.1894','cohort':'standard',
        'title':'Stopping Power of 1-9-MeV He++ Ions in UO2, (U, Pu)O2, and ThO2',
        'source_url':'https://journals.aps.org/prb/abstract/10.1103/PhysRevB.8.1894',
        'targets':{'UO2':{'U':1/3,'O':2/3}},'source_depth':'original publisher abstract and IAEA attributed values',
        'method_dependency':'oxide-layer evaporation onto multi-energy alpha sources and alpha spectroscopy; homogeneous thick-sample spectra cross-check'},
    'Bot2026':{'doi':'10.1038/s41598-026-57488-0','cohort':'material-challenge',
        'title':'Accurate alpha-particle stopping power measurements in graphenic carbon foils and their application to high-precision, non-destructive areal density determination',
        'source_url':'https://www.nature.com/articles/s41598-026-57488-0',
        'targets':{'Graphite':{'C':1.}},'source_depth':'publisher full-text record and IAEA attributed values',
        'method_dependency':'three-isotope alpha-source energy loss through two graphenic foil products; areal-density/stopping calibration dependencies require care',
        'material_limit':'provider label Graphite refers here to graphenic carbon foils; generic C mass-stopping transfer is a challenge, not verified amorphous-material equivalence'},
}
PREDICTION_LOCK_FILES={
    'gsrim/__init__.py','gsrim/iaea_stopping.py','gsrim/se_tables.py',
    'gsrim/electronic_stopping.py','gsrim/nist_stopping.py',
    'gsrim/stopping_materials.py','gsrim/stopping_policy.py',
    'build/benchmark_release_accuracy.py','build/benchmark_accuracy_v04.py',
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_rows(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))


def write_json(path,value):
    Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n',encoding='utf-8')


def prepare(training_path,reference_path,output):
    """Read identities/observations only. No stopping predictions are evaluated."""
    from gsrim.iaea_stopping import classify_source
    output=Path(output)
    if (output/'manifest.json').exists() or (output/'selected-observations.csv').exists():
        raise FileExistsError('Reserve already frozen; choose a new versioned directory instead of overwriting')
    output.mkdir(parents=True,exist_ok=True)
    training=read_rows(training_path)
    refs={r.get('ref_id','').strip() for r in training}
    dois={normalized_doi(r.get('doi')) for r in training if normalized_doi(r.get('doi'))}
    development_dois={normalized_doi(p['doi']) for p in DEVELOPMENT_PAPERS.values()}
    observed=defaultdict(list)
    for row in training:
        try:
            ion,target,phase,e,y,_=normalized_observation(row)
            observed[ion,target,phase].append((e,y))
        except (ValueError,KeyError,TypeError):
            continue
    arrays={k:np.asarray(v) for k,v in observed.items()}
    selected=[];excluded=Counter();duplicates=[];groups=defaultdict(list)
    with Path(reference_path).open(encoding='utf-8-sig',newline='') as stream:
        for line,row in enumerate(csv.DictReader(stream),2):
            ref=row.get('ref_id','').strip()
            if ref not in RESERVE_PAPERS:
                continue
            record=RESERVE_PAPERS[ref];doi=normalized_doi(row.get('doi'))
            if ref in DEVELOPMENT_PAPERS or doi in development_dois:
                raise ValueError('Development publication entered the blind reserve')
            if doi!=record['doi']:
                raise ValueError('Reserve DOI mismatch: '+ref)
            if ref in refs or doi in dois:
                raise ValueError('Whole reserve publication already belongs to frozen training: '+ref)
            if classify_source(row)[0]=='known-model':
                raise ValueError('Known model curve entered reserve: '+ref)
            ion,target,phase,e,y,_=normalized_observation(row)
            if ion!='He' or phase!='solid' or target not in record['targets']:
                excluded['unreviewed ion/target/phase']+=1;continue
            old=arrays.get((ion,target,phase))
            if old is not None and np.any(np.isclose(old[:,0],e,rtol=1e-8,atol=0)&np.isclose(old[:,1],y,rtol=1e-8,atol=0)):
                excluded['duplicate normalized training observation']+=1
                duplicates.append({'ref_id':ref,'source_csv_line':line});continue
            item={**row,'source_csv_line':str(line),'benchmark_cohort':record['cohort'],
                  'resolved_composition_json':json.dumps(record['targets'][target],sort_keys=True)}
            selected.append(item);groups[ref].append(item)
    if set(groups)!=set(RESERVE_PAPERS):
        raise ValueError('A reviewed reserve paper has no eligible observations')
    observations=output/'selected-observations.csv'
    with observations.open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(selected[0]));writer.writeheader();writer.writerows(selected)
    summaries={}
    for ref,rows in groups.items():
        normalized=[normalized_observation(r) for r in rows]
        summaries[ref]={**RESERVE_PAPERS[ref],'observations':len(rows),
            'energy_ev_per_u':[min(x[3] for x in normalized),max(x[3] for x in normalized)],
            'raw_energy_units':sorted({r['energy_unit'] for r in rows}),
            'raw_stopping_units':sorted({r['stopping_unit'] for r in rows}),
            'reported_error_pct_text':sorted({r.get('percentage_error','') for r in rows}),
            'comments':sorted({r.get('comments','') for r in rows}),
            'techniques':sorted({r.get('technique','') for r in rows}),
            'facilities':sorted({r.get('facility','') for r in rows})}
    manifest={'purpose':'new whole-publication reserve; identities and observed data frozen before model predictions',
        'created_utc':datetime.now(timezone.utc).isoformat(),'predictions_computed_during_preparation':False,
        'training_csv':str(Path(training_path).resolve()),'training_sha256':sha(training_path),
        'reference_csv':str(Path(reference_path).resolve()),'reference_sha256':sha(reference_path),
        'selected_csv':'selected-observations.csv','selected_sha256':sha(observations),
        'prepare_script_sha256':sha(__file__),'paper_summaries':summaries,
        'standard_observations':sum(r['benchmark_cohort']=='standard' for r in selected),
        'challenge_observations':sum(r['benchmark_cohort']=='material-challenge' for r in selected),
        'excluded':dict(excluded),'duplicate_matches':duplicates,
        'limits':['All reserved projectiles are He; no new below-25-keV/u or heavy-projectile blind points were obtained.',
                  'Numerical values are attributed IAEA transcriptions/fit samples, not newly independent detector counts.',
                  'Exact duplicate audit uses ion, exact target label, canonical phase, E/m and mass stopping at relative tolerance 1e-8.',
                  'Renamed materials, shared experimental calibrations and undocumented republication cannot be ruled out globally.',
                  'After scoring, these papers are consumed acceptance data and cannot be used to retune this same release.']}
    write_json(output/'manifest.json',manifest)
    digest=sha(output/'manifest.json')
    (output/'manifest.sha256').write_text(digest+'  manifest.json\n',encoding='ascii')
    return {'manifest':str(output/'manifest.json'),'sha256':digest,
            'standard_observations':manifest['standard_observations'],'challenge_observations':manifest['challenge_observations']}


def evaluate(manifest_path,expected_digest,policy_path,policy_lock_path,output):
    """One-shot score after an externally pinned policy/code lock is supplied."""
    from gsrim import __version__,se_tables
    from gsrim.iaea_stopping import load_index,ATOMIC_MASS
    from gsrim.nist_stopping import load_nist_index
    from gsrim.element_defaults import ELEMENT_RECORDS
    from gsrim.simulation import ENGINE_REVISION
    manifest_path=Path(manifest_path);output=Path(output)
    if (output/'accuracy.json').exists():
        raise FileExistsError('Reserve already scored at this destination; do not overwrite blind results')
    if sha(manifest_path)!=expected_digest:
        raise ValueError('Reserve manifest no longer matches its pre-prediction frozen digest')
    manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
    lock=json.loads(Path(policy_lock_path).read_text(encoding='utf-8'))
    if sha(policy_path)!=lock['policy_sha256']:
        raise ValueError('Policy changed after policy lock')
    if not PREDICTION_LOCK_FILES.issubset(lock.get('code_sha256',{})):
        raise ValueError('Policy lock must pin all prediction and evaluation code files: '+
                         ', '.join(sorted(PREDICTION_LOCK_FILES-set(lock.get('code_sha256',{})))))
    for rel,digest in lock['code_sha256'].items():
        if sha(ROOT/rel)!=digest:
            raise ValueError('Prediction code changed after policy lock: '+rel)
    training=Path(manifest['training_csv']);selected=manifest_path.parent/manifest['selected_csv']
    if sha(training)!=manifest['training_sha256'] or sha(selected)!=manifest['selected_sha256']:
        raise ValueError('Frozen training or reserved observations changed')
    rows=read_rows(selected);index=load_index(training);nist=load_nist_index();cases=[];predictions=[]
    groups=defaultdict(list)
    for row in rows:groups[row['ref_id'],row['target_name'],row['benchmark_cohort']].append(row)
    for (ref,target,cohort),items in sorted(groups.items()):
        composition=json.loads(items[0]['resolved_composition_json'])
        species=[(s,ELEMENT_RECORDS[s]['z'],ELEMENT_RECORDS[s]['mass_u'],f) for s,f in composition.items()]
        mean_mass=sum(m*f for _,_,m,f in species);number_density=6.02214076e23/mean_mass/1e24
        normalized=[normalized_observation(r) for r in items]
        energies=np.asarray([r[5] for r in normalized]);observed=np.asarray([r[4] for r in normalized]);models={}
        with frozen_stopping_tables(index,nist):
            for label,model in [('auto-baseline','auto'),('quality-aware','quality-aware'),('BV','biersack-varelas')]:
                kwargs={'target_name':target,'target_phase':'solid','return_metadata':True}
                if model=='quality-aware':kwargs['policy_path']=str(policy_path)
                curve,source,meta=se_tables.se_for_pair('He',2,ATOMIC_MASS['He'],species,number_density,1.,energies,model,**kwargs)
                values=curve/10.;models[label]={'score':metric(observed,values),'source':source,'provenance':meta}
                for row,n,p in zip(items,normalized,values):
                    predictions.append({'cohort':cohort,'ref_id':ref,'doi':RESERVE_PAPERS[ref]['doi'],
                        'target':target,'energy_ev_per_u':n[3],'observed_mass_mev_cm2_mg':n[4],
                        'predicted_mass_mev_cm2_mg':float(p),'relative_error':float(p/n[4]-1),'model':label,
                        'source_csv_line':row['source_csv_line']})
        cases.append({'ref_id':ref,'target':target,'cohort':cohort,'observations':len(items),'models':models})
    cohorts={}
    for cohort in ['standard','material-challenge']:
        subset=[c for c in cases if c['cohort']==cohort]
        cohorts[cohort]={'papers':len(subset),'observations':sum(c['observations'] for c in subset),
            'paper_equal_mean_medape':{model:float(np.mean([c['models'][model]['score']['median_absolute_relative_error'] for c in subset]))
                                       for model in ['auto-baseline','quality-aware','BV']}}
    output.mkdir(parents=True,exist_ok=True)
    result={'software_version':__version__,'engine_revision':ENGINE_REVISION,'scored_utc':datetime.now(timezone.utc).isoformat(),
            'reserve_manifest_sha256':expected_digest,'policy_sha256':sha(policy_path),
            'policy_lock_sha256':sha(policy_lock_path),'policy_lock':lock,'cases':cases,'cohorts':cohorts,
            'not_for_further_same_release_tuning':True,'limits':manifest['limits']}
    write_json(output/'accuracy.json',result)
    with (output/'predictions.csv').open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(predictions[0]));writer.writeheader();writer.writerows(predictions)
    return {'result':str(output/'accuracy.json'),'cohorts':cohorts}


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('prepare');p.add_argument('--training-csv',type=Path,default=ROOT/'data/stopping/extracted/StoppingPower.csv')
    p.add_argument('--reference-csv',type=Path,default=ROOT/'results/release-0.3-20261101/benchmark/raw/StoppingPower-2026-09.csv')
    p.add_argument('--output',type=Path,default=ROOT/'results/release-0.4-20261101/benchmark/frozen')
    e=sub.add_parser('evaluate');e.add_argument('--manifest',type=Path,required=True)
    e.add_argument('--expected-freeze-sha256',required=True);e.add_argument('--policy',type=Path,required=True)
    e.add_argument('--policy-lock',type=Path,required=True);e.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.command=='prepare':result=prepare(args.training_csv,args.reference_csv,args.output)
    else:result=evaluate(args.manifest,args.expected_freeze_sha256,args.policy,args.policy_lock,args.output)
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=='__main__':main()
