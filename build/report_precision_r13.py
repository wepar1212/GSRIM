"""Recompute R13 gates from raw records, held-out predictions and remote TRIM output."""
import argparse
from functools import lru_cache
import json
from unittest.mock import patch
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.report_precision_r12 import (check,matrix,project,verify_inputs,read,save,csv_in,
            csv_out,sha,stats,require,SEEDS,NAMES,OBS,same_project)
from build.benchmark_remote34 import audit,compare
from build.validate_local_stopping import score,COLUMNS
from gsrim import ENGINE_REVISION,simulation

BASE=ROOT/'results/precision-r12-20261221'
PHYSICS=dict(engine=13,model='solid-local',transport='optical')


def checkpoint(path,seed,n,model='solid-local'):
    return check(path,seed,n,engine=13,model=model,transport='optical')


def check_chemistry(folder):
    rows=csv_in(folder/'compounds.csv')
    with np.load(folder/'compounds.npz',allow_pickle=False) as z:
        a=z['records']
    with np.load(BASE/'priors/publication.npz',allow_pickle=False) as z:
        systems=sorted(set(z['pair'][z['z2']==0]))
    require(len(rows)==762 and len(systems)==254 and a.shape==(762,32,24)
          and np.isfinite(a).all() and not a[:,:,[9,16,23]].any() and
          np.isin(a[:,:,0],[0,1,2]).all() and (a[:,:,18]==np.arange(32)).all(),'chemical ledger')
    summary=read(folder/'compounds.json')
    require(summary['model']=='solid-local' and summary['transport']=='optical','compound model')
    peak=0.
    for i,(row,rec) in enumerate(zip(rows,a,strict=True)):
        key=row['ion']+'/'+row['target']
        require(key==systems[i//3] and float(row['kev_u'])==(.5,5.,50.)[i%3],key)
        err=max(abs(rec[:,4:10].sum(1)/(1000.*float(row['energy_kev']))-1.))
        require(abs(err-float(row['max_relative']))<1.e-15 and float(row['max_order'])<1.e-10,key)
        peak=max(peak,float(err))
    require(peak<1.e-8 and abs(peak-summary['max_relative'])<1.e-15,'chemical balance')
    return summary


def trim(out,previous,include_friction):
    # audit() reads previously returned native results. Never launch local SRIM.
    references=audit()
    model_names={'selected':'solid-local'}
    if include_friction:
        model_names['friction']='solid-friction'
    lines=[]
    result={}
    for branch,model in model_names.items():
        both=[]
        runs=[]
        for j,(name,seed) in enumerate(zip(NAMES,SEEDS,strict=True)):
            folder=out/branch/('trim-'+name)
            cases=read(folder/'comparison.json')
            wanted={k for k,(desc,_,_) in references.items() if branch=='selected'
                    or desc['project']['ion']['z']<=2}
            require(set(cases)==wanted and len(cases)==(34 if branch=='selected' else 16),folder)
            orig=read(BASE/'selected'/('trim-'+name)/'sha256.json')
            manifest=read(folder/'sha256.json')
            inputs={k:v for k,v in manifest.items() if 'srim-trim-34' in k}
            require(len(inputs)==1167 and inputs=={k:v for k,v in orig.items() if 'srim-trim-34' in k},
                    'native files')
            require(manifest['gsrim\\kernels\\transport.cu']==sha(ROOT/'gsrim/kernels/transport.cu'),'kernel')
            verify_inputs(inputs)
            rows=[]
            for k,x in sorted(cases.items()):
                p,r=checkpoint(folder/(k+'.npz'),seed,10000,model)
                desc,depths,trans=references[k]
                require(same_project(p,x['project']) and all(p[a]==desc['project'][a] for a in ('ion','layers'))
                        and x['revision']==13 and x['status']=='completed' and x['completed']==10000
                        and not x['overflows'] and not x['unresolved_ev'] and not x['failed'],k)
                if j==0:
                    project(out,'trim' if branch=='selected' else 'friction',k,x['project'])
                label='transmission_ev' if len(trans)>=1000 else 'depth_a'
                sample,ref=(r[r[:,0]==2,8],trans) if label=='transmission_ev' else (r[r[:,0]==0,3],depths)
                m=compare(sample,ref)
                for key in ('n','ref_n','mean_pct','sigma_pct','ks_distance'):
                    require(np.isclose(m[key],x[label][key],rtol=0.,atol=1.e-9),(k,key))
                rates=[100.*(np.mean(r[:,0]==i)-desc[f]/10000.)
                       for i,f in enumerate(('stopped','back','transmitted'))]
                rate=float(max(abs(v) for v in rates))
                ok=bool(min(m['n'],m['ref_n'])>=1000 and abs(m['mean_pct'])<=3. and
                    abs(m['sigma_pct'])<=5. and m['ks_distance']<=.05 and rate<=.5)
                require(ok==x['within_limits'],k)
                old=previous['trim']['runs'][j]['cases'][k]
                row=dict(model=model,seed=seed,case=k,ion=p['ion']['symbol'],z=p['ion']['z'],
                       kev=p['ion']['energy_kev'],target=p['layers'][0]['name'],metric=label,
                       mean=m['mean_pct'],width=m['sigma_pct'],ks=m['ks_distance'],rate=rate,
                       back=rates[1],passed=ok,old_passed=old['passed'],old_mean=old['mean'],
                       old_width=old['width'],old_back=old['back'],old_ks=old['ks'],source=x['sources'][0])
                rows.append(row)
                lines.append(row)
            accepted=sorted(r['case'] for r in rows if r['passed'])
            both.append(set(accepted))
            heavy=[r for r in rows if r['z']>2 and not r['case'].startswith('C') and r['metric']=='depth_a']
            runs.append(dict(seed=seed,total=len(rows),passed=accepted,
                old_passed=sorted(r['case'] for r in rows if r['old_passed']),
                heavy={k:stats([r[k] for r in heavy]) for k in
                    ('mean','width','back','old_mean','old_width','old_back')} if heavy else {}))
        result[model]=dict(runs=runs,common=sorted(set.intersection(*both)))
    csv_out(out/'comparisons.csv',lines)
    return result


def experiments(out):
    folder=out/'selected'
    nitrogen={}
    for name,seed in zip(NAMES,SEEDS,strict=True):
        d=folder/('n15-'+name)
        rows=csv_in(d/'ranges.csv')
        before=csv_in(BASE/'selected'/('n15-'+name)/'ranges.csv')
        require(len(rows)==len(before)==50,d)
        for x,y in zip(rows,before,strict=True):
            require(all(x[k]==y[k] for k in ('target','kev','measured_a')),x)
            tag=x['target']+'-'+x['kev']
            p,a=checkpoint(d/(tag+'.npz'),seed,10000)
            mu=a[a[:,0]==0,3].mean()
            require(abs(100.*(mu/float(x['measured_a'])-1.)-float(x['error_pct']))<1.e-9,x)
            if name=='first':
                project(out,'nitrogen',tag,p)
        nitrogen[seed]=dict(r12=stats([float(x['error_pct']) for x in before]),
                            r13=stats([float(x['error_pct']) for x in rows]))
    impl=read(folder/'impl/summary.json')
    require(len(impl['rows'])==14 and len(impl['simulations'])==7,'implants')
    for k,v in impl['simulations'].items():
        p,r=checkpoint(folder/'impl'/(k+'.npz'),41421,30000)
        d=r[r[:,0]==0,3]*.1
        require(abs(d.mean()-v['mean_nm'])<1.e-8 and abs(d.std()-v['sigma_nm'])<1.e-8,k)
        project(out,'implant',k,p)
    implants={k:stats([row[k] for row in impl['rows']]) for k in ('mean_pct','sigma_pct')}
    hel=read(folder/'helium/summary.json')
    h=hel['arms']['solid-local/table']
    p,r=checkpoint(folder/'helium/solid-local-table.npz',41421,30000)
    require(hel['sha256']==sha(ROOT/'results/precision-r10-20261221/raw/orleans.pdf')
            and sum(r[:,0]==0)==h['stopped'] and same_project(p,h['project']),'helium')
    project(out,'implant','He-UO2',p)
    rows=read(folder/'profiles/summary.json')['rows']
    before=read(BASE/'selected/profiles/summary.json')['rows']
    require(len(rows)==len(before)==12,'extra profiles')
    profiles=[]
    for i,(x,y) in enumerate(zip(rows,before,strict=True)):
        symbol,energy,mu,err,sigma,url=OBS[i//2]
        p,r=checkpoint(folder/'profiles'/(x['label']+'.npz'),SEEDS[i%2],10000)
        d=r[r[:,0]==0,3]*.1
        require(x['arm']=='local' and p['ion']['symbol']==symbol and p['ion']['energy_kev']==energy
                and same_project(p,x['project']) and x['reference']==y['reference']==url and
                abs(100.*(d.mean()/mu-1.)-x['mean_pct'])<1.e-8 and
                abs(100.*(d.std(ddof=1)/sigma-1.)-x['sigma_pct'])<1.e-8,x['label'])
        if i%2==0:
            project(out,'profiles',x['label'],p)
        profiles.append(dict(label=x['label'],mean=x['mean_pct'],width=x['sigma_pct'],
                             old_mean=y['mean_pct'],old_width=y['sigma_pct'],reference=url))
    csv_out(out/'profiles.csv',profiles)
    return dict(nitrogen=nitrogen,implants=implants,helium={k:h[k] for k in ('RT','cold','peak_bin_nm')},
                profiles=profiles)


def validation(out):
    grouped={}
    for label in ('publication','pair','composition'):
        versions={}
        for name in ('runtime-strict','runtime-final','runtime-v7','runtime-v8'):
            folder=out/name
            if name!='runtime-v8' and not folder.exists():
                continue
            data=read(folder/(label+'.json'))
            with np.load(folder/(label+'.npz'),allow_pickle=False) as f:
                table=dict(f)
            with np.load(BASE/'priors/publication.npz',allow_pickle=False) as f:
                for k in ('pair','obs','energy','publication','z1','z2'):
                    np.testing.assert_array_equal(f[k],table[k])
            require(len(table['obs'])==46139 and set(table['fold'])==set(range(5)),label)
            if label=='pair':
                require(data['r12_replay_discrepancies']==0,'pair replay')
            if label!='publication':
                require(not any(x['source'].startswith('IAEA:') for x in csv_in(folder/(label+'.csv'))),
                        'direct lookup leakage')
            if name=='runtime-v8':
                recalculated=score(table,{k:table[k] for k in COLUMNS})
                for k,row in recalculated.items():
                    require(row==data[k],(name,k))
            versions[name]=data
        grouped[label]=versions
    return grouped


def evidence(out):
    """Count distinct direct lookups and rows by energy. Keep exact conflicts visible."""
    rows=csv_in(out/'selected/matrix/matrix.csv')
    direct=sum(int(row['data_nodes'])>0 for row in rows)
    slow=sum(int(row['low_data_nodes'])>0 for row in rows)
    require(all(int(r['data_nodes'])==sum(int(r[k+'_data_nodes']) for k in
                      ('low','slow','mid','high')) for r in rows),'energy partition')
    with np.load(out/'runtime-v8/pair.npz',allow_pickle=False) as f:
        a=dict(f)
    tags=a['pair']
    data=[]
    conflicts=[]
    same={}
    for i,key in enumerate(zip(tags,a['energy'],strict=True)):
        same.setdefault(key,[]).append(i)
    for (tag,e),ix in sorted(same.items()):
        vals=a['obs'][ix]
        lo,hi=ix[np.argmin(vals)],ix[np.argmax(vals)]
        if a['publication'][lo]==a['publication'][hi]:
            continue
        ratio=float(max(vals)/min(vals))
        if ratio>1.15/.85:
            conflicts.append(dict(pair=tag,eV_u=e,low_ev_a=min(vals),high_ev_a=max(vals),
                low_publication=a['publication'][lo],high_publication=a['publication'][hi],
                ratio=ratio,minimax_point_error_pct=100.*(ratio-1.)/(ratio+1.)))
    for tag in np.unique(tags):
        ix=tags==tag
        low=ix & (a['energy']<1000.)
        r=dict(pair=tag,points=int(sum(ix)),low=int(sum(low)),publications=len(set(a['publication'][ix])),
               low_papers=len(set(a['publication'][low])),compound=bool(a['z2'][ix][0]==0),
               first_ev_u=float(min(a['energy'][ix])),last_ev_u=float(max(a['energy'][ix])))
        for k in ('r12_runtime','local_runtime','friction_runtime'):
            r[k+'_low_median_pct']=float(np.median(np.abs(a[k][low]/a['obs'][low]-1.))*100.) if low.any() else ''
        data.append(r)
    mask=(a['z1']>2)&(a['z2']==0)&(a['energy']<1000.)
    csv_out(out/'pair-coverage.csv',data)
    csv_out(out/'conflicts.csv',conflicts)
    return dict(direct_pairs=direct,low_pairs=slow,conflicts=len(conflicts),
                heavy_compound_low=dict(points=int(mask.sum()),papers=len(set(a['publication'][mask])),
                                        systems=sorted(set(tags[mask]))))


def verify_tables(out,include_friction):
    count=0
    with patch.object(simulation,'load_cached_or_build',lru_cache(maxsize=1)(simulation.load_cached_or_build)):
        for group,sub in [('selected','trim-*'),('selected','n15-*'),('selected','impl'),
                          ('selected','profiles'),('selected','helium'),('friction','trim-*')]:
            if group=='friction' and not include_friction:
                continue
            for f in sorted((out/group).glob(sub+'/*.npz')):
                with np.load(f,allow_pickle=False) as a:
                    p=json.loads(str(a['project']))
                    signature=str(a['stopping_signature'])
                s=simulation.Simulation(p,checkpoint_path=out/'unused-verification.npz')
                s._prepare_arrays(np)
                require(s.stopping_signature==signature,f)
                count+=1
    return count


def dashboard(out,report):
    data={k:report[k] for k in ('full_pass','numeric','chemical','trim','moments','layers',
                                'nitrogen','profiles')}
    data['cv']={k:v['runtime-v8'] for k,v in report['cv'].items()}
    data['rows']=[r for r in csv_in(out/'comparisons.csv') if r['model']=='solid-local']
    template=Path(__file__).with_name('precision_r13.html').read_text('utf8')
    payload=json.dumps(data,ensure_ascii=False,allow_nan=False).replace('</','<\\/')
    (out/'index.html').write_text(template.replace('__PAYLOAD__',payload),'utf8')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--local-only',action='store_true')
    args=ap.parse_args()
    out=args.out
    require(ENGINE_REVISION==13,'engine')
    baseline=read(out/'baseline.json')
    verify_inputs(baseline['frozen'])
    numeric=matrix(out/'selected/matrix',**PHYSICS)
    chemical=check_chemistry(out/'selected')
    print('Numerical coverage',numeric['completed_pairs'],chemical['histories'],flush=True)
    layers=read(out/'round6/layers.json')
    require(layers['tracked']['0.04']['reversed']==13 and layers['helium']['nonzero_soft']==256
            and sum(v['count'] for v in layers.values() if isinstance(v,dict)
                    and v.get('different_records')==0)==6144,'interface audit')
    grouped=validation(out)
    print('Cross-validation checked',flush=True)
    lab=experiments(out)
    print('Implant profiles checked',flush=True)
    comparisons=trim(out,read(BASE/'summary.json'),not args.local_only)
    passed={'numeric':numeric['completed_pairs']==13924 and numeric['max_relative_error']<=1.e-8,
            'chemical_coverage':chemical['histories']==254*3*32 and chemical['max_relative']<=1.e-8}
    diagnostics={}
    for label,sets in grouped.items():
        for model in ('local_runtime','friction_runtime'):
            for var in ('slow','mid','compound'):
                row=sets['runtime-v8'][var][model]
                destination=passed if label in baseline['groups'] and model=='local_runtime' else diagnostics
                destination['/'.join((label,model,var))]=row['median']<=5. and row['p90']<=15.
    for seed,row in lab['nitrogen'].items():
        passed['range/'+str(seed)]=row['r13']['median']<=5. and row['r13']['p90']<=15.
    passed['trim']=len(comparisons['solid-local']['common'])==34
    report=dict(revision=13,criteria=baseline,gates=passed,diagnostics=diagnostics,
                variant=PHYSICS,full_pass=all(passed.values()),
                numeric=numeric,chemical=chemical,layers=layers,trim=comparisons,cv=grouped,
                moments=read(out/'moments.json'),**lab)
    report['evidence']=evidence(out)
    report['verified_checkpoints']=verify_tables(out,not args.local_only)
    require(report['verified_checkpoints']==(188 if args.local_only else 220),'checkpoint count')
    save(out/'summary.json',report)
    dashboard(out,report)
    print('Strict TRIM',comparisons['solid-local']['common'],'all criteria',report['full_pass'])


if __name__=='__main__':
    main()
