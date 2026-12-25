"""Regenerate the offline R10 comparison, refusing partial or mismatched runs."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.pair_physics import coefficients, dpass_cross_section
from gsrim.compounds import ELEMENTS
from gsrim.project import validate

BASE=ROOT/'results/precision-r9-20261221'
ARMS={'r9':('solid-fit','table'), 'merge':('solid-merge','table'),
      'raw':('solid-dpass','table'),'cal':('solid-calibrated','table'),
      'nlh':('solid-merge','nlh')}


def read(p):
    return json.loads(p.read_text('utf-8-sig'))


def save(p,obj):
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),'utf8')


def require(test, message):
    if not test:
        raise ValueError(message)


def csv_in(p):
    with p.open('r',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def csv_out(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def stats(values):
    a=np.abs(np.asarray(values))
    return dict(n=len(a),median=float(np.median(a)),p90=float(np.percentile(a,90)),maximum=float(max(a)))


def verify_inputs(manifest):
    for key,digest in manifest.items():
        path=ROOT/key.replace('\\','/')
        require(hashlib.sha256(path.read_bytes()).hexdigest()==digest,path)


def check_project(p,arm,n,seed=41421):
    ph,r=p['physics'],p['run']
    require((ph['stopping'],ph['scattering'])==ARMS[arm] and
        (ph['transport'],ph['flight'],ph['stopping_grid_nodes'])==('condensed-bohr','stratified',320)
        and (r['ions'],r['seed'])==(n,seed),p['name'])


def interop(source):
    # Match the same theoretical DPASS variant in the later IAEA bulk file.
    # This comparison does not load any measured or holdout values.
    groups={}
    with source.open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            if row['ref_id']!='DPASS21.06':
                continue
            a,b=row['projectile_name'],row['target_name']
            if a not in ELEMENTS or b not in ELEMENTS:
                continue
            unit=row['energy_unit']
            e=float(row['energy'])*{'MeV/u':1e6,'keV/u':1e3,'keV':1e3/float(row['ion_isotope'])}[unit]
            require(row['stopping_unit_converted']=='MeV/(mg/cm2)',row)
            ref=float(row['stopping_power_converted'])*float(row['target_mass_atom_ratio'])/.602214076
            pred=dpass_cross_section(ELEMENTS[a]['z'],ELEMENTS[b]['z'],e)
            groups.setdefault(a+'/'+b,[]).append(100*(pred/ref-1.))
    return dict(all=stats(sum(groups.values(),[])),pairs={key:stats(x) for key,x in groups.items()})


def cross_validation(out):
    report=read(out/'fit/summary.json')
    # Paired group bootstrap on frozen predictions. Does not include retraining.
    rng=np.random.default_rng(76231)
    for by in ('publication','pair'):
        with np.load(out/f'fit/{by}_bv.npz') as b,np.load(out/f'fit/{by}_dpass.npz') as d:
            for key in ('publication','fold','pair','obs','energy','direct'):
                np.testing.assert_array_equal(b[key],d[key])
            groups={}
            for i,t in enumerate(d['publication']):
                groups.setdefault(t,[]).append(i)
            err=np.array([100*np.abs(x['hybrid']/x['obs']-1.) for x in (b,d)])
            values=np.array([np.median(err[:,ids],axis=1) for ids in groups.values()])
            boot=values[rng.integers(0,len(values),size=(3000,len(values)))]
            delta=np.diff(np.percentile(boot,[50,90],axis=1),axis=-1)[...,0]
            report[by+'_difference_ci95']=np.percentile(delta,[2.5,97.5],axis=1).T.tolist()
    return report


def matrix(out):
    s=read(out/'cal-pairs/summary.json')
    require(s['completed_pairs']==118**2 and not s['errors'] and s['max_relative_error']<=1e-8,s['completed_pairs'])
    grid=csv_in(out/'cal-pairs/matrix.csv')
    prior=csv_in(BASE/'elements/matrix.csv')
    diff=Counter()
    for x,y in zip(grid,prior,strict=True):
        require((x['ion'],x['target'])==(y['ion'],y['target']),x)
        for k in ('low_data_nodes','data_nodes'):
            delta=int(x[k])-int(y[k])
            diff[k+('_gained' if delta>=0 else '_lost')]+=abs(delta)
        for k in ('data_nodes','low_data_nodes','low_added','dpass_nodes'):
            diff[k+'_pairs']+=int(int(x[k])>0)
            diff[k+'_nodes']+=int(x[k])
    labels=[v['target'] for v in grid[:118]]
    require(labels==sorted(ELEMENTS,key=lambda v:ELEMENTS[v]['z']),'element order')
    require(len(grid)==118**2 and len(s['grid'])==257 and s['model']=='solid-calibrated'
            and s['scattering']=='nlh' and len(s['cross_checks'])==8,'matrix inputs')
    points=[]
    for i,x in enumerate(grid):
        require(int(x['z1'])==i//118+1 and int(x['z2'])==i%118+1,'grid order')
        direct,low,dp=[int(x[k]) for k in ('data_nodes','low_data_nodes','dpass_nodes')]
        require(low<=direct and direct+dp<=257,'table support')
        kind=3 if x['grid_source'].startswith('NIST:') else 2 if direct else 1 if dp else 0
        points.append([kind,direct,low,dp,float('%.4g'%float(x['max_rel_error'])),int(x['low_added'])])
    for ion in labels:
        with np.load(out/'cal-pairs'/(ion+'.npz')) as archive:
            a=archive['records']
        require(a.shape==(118,32,24) and np.isfinite(a).all() and not a[:,:,[9,16,23]].any()
                and np.max(np.abs(a[:,:,4:10].sum(2)/1e4-1.))<=1e-8,ion)
    # The first sweep used the March supplement, with Na-O sent to ZBL.
    cross=[]
    for name in ('H','He','Li'):
        with np.load(out/f'matrix/{name}.npz') as ref,np.load(out/f'pairs/{name}.npz') as alt:
            np.testing.assert_array_equal(ref['records'],alt['records'])
        cross.append(name)
    c=coefficients()
    return dict(**dict(diff),symbols=labels,points=points,completed=s['completed_pairs'],history_count=s['completed_pairs']*32,
                max_relative_error=s['max_relative_error'],cross_checks=s['cross_checks'],
                preliminary_equal=cross,nlh_pairs=int(np.count_nonzero(c[:,:,6])),
                nlh_sha256=hashlib.sha256(c.tobytes()).hexdigest())


def experimental(out):
    n15={}
    rows=[]
    for tag,name in [('r9','r9'),('merge','merge'),('raw','dpass'),('cal','cal'),('nlh','nlh')]:
        p=out/('n15-'+name)
        s=read(p/'summary.json')
        obs=csv_in(p/'ranges.csv')
        check_project(s['project_example'],tag,10000)
        require(s['revision']==(9 if tag=='r9' else 10) and s['sample_count']==len(obs)==50 and s['max_balance']<=1e-8,tag)
        for i,t in enumerate(obs):
            if tag=='r9':
                rows.append(dict(target=t['target'],kev=int(t['kev']),measured_a=int(t['measured_a'])))
            require((t['target'],int(t['kev']),int(t['measured_a']))==tuple(list(rows[i].values())[:3]),t)
            require(sum(int(t[x]) for x in ('stopped','back','transmitted'))==10000,t)
            rows[i][tag]=float(t['error_pct'])
            np.testing.assert_allclose(rows[i][tag],100*(float(t['simulated_a'])/int(t['measured_a'])-1.),atol=1.e-10)
        n15[tag]={k:s[k] for k in ('all','by_target','by_kev','max_balance')}
    # Second seed is a replication of the one-factor nuclear-potential comparison.
    # Block resampling retains all five energies within a material.
    np.testing.assert_array_equal([x['r9'] for x in rows],[x['merge'] for x in rows])
    for tag in ('merge','nlh'):
        folder=out/('n15-'+tag+'-second')
        s=read(folder/'summary.json')
        check_project(s['project_example'],tag,10000,76231)
        require(s['revision']==10 and s['sample_count']==50 and s['max_balance']<=1.e-8,tag)
        for r,t in zip(rows,csv_in(folder/'ranges.csv'),strict=True):
            require((r['target'],r['kev'],r['measured_a'])==(t['target'],int(t['kev']),int(t['measured_a'])),t)
            require(sum(int(t[x]) for x in ('stopped','back','transmitted'))==10000,t)
            r[tag+'_76231']=float(t['error_pct'])
            np.testing.assert_allclose(r[tag+'_76231'],100*(float(t['simulated_a'])/r['measured_a']-1.),atol=1.e-10)
        n15[tag+'_76231']={k:s[k] for k in ('all','by_target','by_kev','max_balance')}
    targets=sorted({r['target'] for r in rows})
    samples=np.random.default_rng(76231).integers(0,len(targets),size=(5000,len(targets)))
    sensitivity={}
    for seed,ext in [(41421,''),(76231,'_76231')]:
        err=np.abs(np.asarray([[[r[tag+ext] for r in rows if r['target']==t] for t in targets]
                               for tag in ('merge','nlh')]))
        require(err.shape==(2,10,5),'15N metal grouping')
        d=np.percentile(err[:,samples,:],[50,90],axis=(2,3))
        delta=d[:,1]-d[:,0]
        sensitivity[seed]=dict(improved_targets=int(sum(np.diff(np.median(err,axis=2),axis=0)[0]<0)),
                             paired_95_pct_points=np.percentile(delta,[2.5,97.5],axis=1).T.tolist())
    csv_out(out/'nitrogen.csv',rows)
    implants={}
    for tag,path in [('r9',BASE/'experiment9'),('cal',out/'impl-cal'),('nlh',out/'impl-nlh')]:
        ex=read(path/'summary.json')
        require(len(ex['simulations'])==7 and len(ex['rows'])==14,tag)
        for x in ex['simulations'].values():
            check_project(x['project'],tag,30000)
            require(x['max_relative_error']<=1.e-8 and x['stopped']+x['back']+x['transmitted']==30000,tag)
        implants[tag]=dict(depth=stats([x['mean_pct'] for x in ex['rows']]),
                           sigma=stats([x['sigma_pct'] for x in ex['rows']]))
    he=read(out/'helium/summary.json')
    profile=csv_in(out/'helium/profile.csv')
    require(len(profile)==10 and len(he['arms'])==4,'helium profile')
    for tag in ('r9','raw','cal','nlh'):
        key='/'.join(ARMS[tag])
        a=he['arms'][key]
        check_project(a['project'],tag,30000)
        require(a['max_relative_error']<=1.e-8 and a['stopped']==a['outside_window']+
                sum(int(row[key+'_counts']) for row in profile),key)
    return dict(n15=n15,n15_sensitivity=sensitivity,nrows=rows,implants=implants,helium=he,he_rows=profile)


def trimbatch(out):
    controls={'r9':(BASE/'final',BASE/'second'),'merge':(out/'merge-zbl',),'raw':(out/'dp-zbl',),
              'cal':(out/'cal-zbl',out/'cal-second'),'nlh':(out/'nlh-main',out/'nlh-second')}
    report={}
    native=read(BASE/'final/native.json')
    reference={k:v for k,v in read(BASE/'final/sha256.json').items() if 'srim-trim-34' in k}
    require(len(reference)==1167,len(reference))
    verify_inputs(reference)
    csvrows=[]
    for arm,folders in controls.items():
        results=[]
        for seed,folder in zip((41421,76231),folders):
            current=read(folder/'comparison.json')
            require(len(current)==34 and set(current)==set(native),folder)
            sha=read(folder/'sha256.json')
            require({k:v for k,v in sha.items() if 'srim-trim-34' in k}==reference,folder)
            cases={}
            if arm in ('nlh','cal') and seed==41421:
                (out/'projects'/arm).mkdir(parents=True,exist_ok=True)
            for k,x in sorted(current.items()):
                p=x['project']
                check_project(p,arm,10000,seed)
                require(x['revision']==(9 if arm=='r9' else 10) and p['ion']==native[k]['project']['ion'] and
                        p['layers']==native[k]['project']['layers'],(k,folder))
                require(x['status']=='completed' and x['completed']==10000 and not x['failed'] and
                        not x['unresolved_ev'] and not x['overflows'] and x['max_relative_error']<=1e-8,(k,folder))
                m=x.get('transmission_ev',x['depth_a'])
                rates=x['rates']
                a=dict(case=k,primary='transmission' if 'transmission_ev' in x else 'depth',
                       mean=m['mean_pct'],width=m['sigma_pct'],ks=m['ks_distance'],n=m['n'],nref=m['ref_n'],
                       rate=max(abs(v['delta_pp']) for v in rates.values()),back=rates['back']['delta_pp'],
                       pass_all=x['within_limits'],source=x['sources'][0])
                gate=(abs(a['mean'])<=3 and abs(a['width'])<=5 and a['ks']<=.05 and
                      min(a['n'],a['nref'])>=1000 and a['rate']<=.5)
                require(gate==a['pass_all'],(arm,k,seed))
                csvrows.append(dict(arm=arm,seed=seed,**a))
                cases[k]=a
                if arm in ('nlh','cal') and seed==41421:
                    project_path=out/'projects'/arm/(k+'.json')
                    save(project_path,p)
                    check_project(validate(read(project_path))[0],arm,10000,seed)
            depth=[a for k,a in cases.items() if k[0]!='C' and a['primary']=='depth']
            results.append(dict(seed=seed,passed=[k for k,a in cases.items() if a['pass_all']],
                                depth=stats([a['mean'] for a in depth]),ks=stats([a['ks'] for a in depth]),
                                max_balance=max(v['max_relative_error'] for v in current.values()),cases=cases))
        report[arm]=dict(runs=results,common=sorted(set(results[0]['passed']) & set(results[-1]['passed']))
                         if len(results)==2 else None)
    csv_out(out/'comparisons.csv',csvrows)
    return report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--bulk',type=Path,default=ROOT/'results/release-0.3-20261101/benchmark/raw/StoppingPower-2026-09.csv')
    args=ap.parse_args()
    out=args.out
    verify_inputs(read(out/'baseline.json')['inputs'])
    angles=[read(out/f'angles-final-{i}.json') for i in ('a','b')]
    worst=max(max(row['max_quad'],row['max_table']) for a in angles for row in a['pairs'].values())
    require(worst<1e-7 and [a['seed'] for a in angles]==[41421,76231] and
            all(len(a['pairs'])==10 and a['samples_per_pair']==8192 for a in angles),worst)
    result=dict(matrix=matrix(out),experiments=experimental(out),interop=interop(args.bulk),
                cross_validation=cross_validation(out),angle_max_rad=worst,trim=trimbatch(out))
    save(out/'summary.json',result)
    template=Path(__file__).with_name('precision_r10.html').read_text('utf8')
    payload=json.dumps(result,ensure_ascii=False,allow_nan=False).replace('<',r'\u003c')
    (out/'index.html').write_text(template.replace('__DATA__',payload),'utf8')
    files=[p for d in ('gsrim','build','tests') for p in (ROOT/d).rglob('*')
           if p.suffix in ('.py','.cu','.npz','.html') and p.stat().st_size<2_000_000]
    files.extend([ROOT/'GSRIM.spec',ROOT/'run_tests.py'])
    with zipfile.ZipFile(out/'source-r10.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(files):
            z.write(p,p.relative_to(ROOT))
    save(out/'sha256-source.json',{p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                                   for p in files})
    for arm,m in result['trim'].items():
        print(arm,[len(x['passed']) for x in m['runs']],m['common'])


if __name__=='__main__':
    main()
