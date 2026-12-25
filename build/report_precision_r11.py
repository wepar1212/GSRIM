"""Assemble the R11 interactive report from checked runs. Refuse incomplete inputs."""
import argparse
import csv
from pathlib import Path
import hashlib
import json
import sys
import zipfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.report_precision_r10 import (read,save,csv_in,csv_out,verify_inputs,stats,require,BASE)
from build.train_adaptive import evaluate,grouped_errors
from gsrim import ENGINE_REVISION
from gsrim.adaptive_stopping import load_selector, fractions, MODEL_SHA
from gsrim.project import validate
from gsrim.pair_physics import PAIR_GRID_ID, QUALITY_SHA
from build.check_adaptive_resolution import summary as grid_summary

PREV=ROOT/'results/precision-r10-20261221'
SEEDS=(41421,76231)
ARMS={'electronic':('','table'),'joint':('joint-','adaptive')}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_project(p,scattering,seed,count):
    run,ph=p['run'],p['physics']
    require((run['seed'],run['ions'],run['cutoff_ev'],run['max_events'])==(seed,count,1.,500000),p)
    require((ph['stopping'],ph['scattering'],ph['transport'],ph['flight'],ph['stopping_grid_nodes'])==
            ('solid-adaptive',scattering,'condensed-bohr','stratified',320),p)


def assess_cv(out):
    result={}
    for part in ['publication','pair']:
        fp=out/'fit'/(part+'.npz')
        require(sha(fp)==sha(out/'fit-replay'/fp.name),'fold predictions changed')
        with np.load(fp) as x, np.load(PREV/'fit'/(part+'_bv.npz')) as b:
            for key in ('publication','energy','pair','obs','direct','fold'):
                np.testing.assert_array_equal(x[key],b[key])
            require(len(x['obs'])==46139 and len(np.unique(x['publication']))==522,part)
            require(len(np.unique(x['pair']))==876 and len(np.unique(x['fold']))==5,part)
            if part=='pair':
                require(not x['direct'].any(),'cold starts cannot look up direct measurements')
        summary=evaluate(fp)
        require(read(out/'fit'/(part+'.json'))==summary,'CV summary mismatch')
        result[part]=summary
    return result


def projectile_cv(out):
    names=read(out/'selector.json')['symbols']
    results={}
    for split in ('publication','pair'):
        with np.load(out/'fit'/(split+'.npz'),allow_pickle=False) as archive:
            a=dict(archive)
        groups={}
        for z in np.unique(a['z1']):
            test=a['z1']==z
            groups[names[z-1]]=grouped_errors({k:v[test] for k,v in a.items()},bootstraps=False)
        require(len(groups)==52 and sum(v['all']['points'] for v in groups.values())==46139,split)
        results[split]=groups
    return results


def audit_sweep(out):
    expected_grid=np.geomspace(1.,25e6,257)
    info=read(out/'selector.json')
    require(info['summary']['artifact']==MODEL_SHA and info['summary']['quality_sha']==QUALITY_SHA,'model drift')
    require(sha(out/'fit/adaptive_solid.npz')==sha(out/'fit-replay/adaptive_solid.npz')==MODEL_SHA,'installed artifact mismatch')
    weights=load_selector().weight
    require(len(info['symbols'])==118 and len(info['support'])==624 and
            sum(v['n']>0 for v in info['support'].values())==623,'coverage count')
    results={}
    export=[]
    for arm,(prefix,scat) in ARMS.items():
        folder=out/(prefix+'matrix-final')
        earlier=out/(prefix+'matrix')
        m=read(folder/'summary.json')
        require(m['kernel_sha256']==hashlib.sha256((ROOT/'gsrim/kernels/transport.cu').read_text('utf8').encode()).hexdigest(),
                'kernel mismatch')
        require(sha(folder/'matrix.csv')==sha(earlier/'matrix.csv'),'matrix replay changed')
        require(m['completed_pairs']==118**2 and m['histories']==32 and m['engine']==11 and
                m['model']=='solid-adaptive' and m['scattering']==scat and len(m['cross_checks'])==8 and
                m['max_relative_error']<=1.e-8 and not m['errors'],folder)
        np.testing.assert_allclose(m['grid'],expected_grid,rtol=1e-14)
        rows=csv_in(folder/'matrix.csv')
        require(len(rows)==118**2,folder)
        peak=0.
        for i,ion in enumerate(info['symbols']):
            with np.load(folder/(ion+'.npz'),allow_pickle=False) as z:
                a=z['records']
            with np.load(earlier/(ion+'.npz'),allow_pickle=False) as first:
                np.testing.assert_array_equal(a,first['records'])
            require(a.shape==(118,32,24) and np.isfinite(a).all() and
                    not a[:,:,[9,16,23]].any() and np.isin(a[:,:,0],[0,1,2]).all() and
                    np.all(a[:,:,18]==np.arange(32)),ion)
            gap=np.max(abs(a[:,:,4:10].sum(2)/1.e4-1.),axis=1)
            peak=max(peak,float(gap.max()))
            for j,target in enumerate(info['symbols']):
                r=rows[i*118+j]
                require((r['ion'],r['target'])==(ion,target) and
                        abs(float(r['max_rel_error'])-gap[j])<1.e-15,(ion,target))
                if arm=='electronic':
                    source=info['support'].get(ion+'/'+target,{})
                    # Count only prior use outside direct support and above the DPASS floor.
                    # The legacy dpass_nodes field is specific to the unblended R10 mode.
                    added=dict(ion=ion,target=target,supported_nodes=int(r['data_nodes']),
                               direct_source=source.get('kind','none'),dp_contributing_outside=0,
                               dp_weight_min='',dp_weight_max='',nlh_inner_ev=0,
                               energy_error_electronic=float(gap[j]),energy_error_joint=0.)
                    if max(i,j)<92:
                        w=fractions(weights,i+1,j+1,expected_grid)
                        mask=expected_grid>=1.e3
                        for l,h in source.get('intervals',[]):
                            mask&=~((expected_grid>=l)&(expected_grid<=h))
                        added.update(dp_contributing_outside=int(np.sum(mask & (w>0.))),
                                     dp_weight_min=float(w.min()),dp_weight_max=float(w.max()),
                                     nlh_inner_ev=info['threshold'][i][j])
                    export.append(added)
                else:
                    item=export[i*118+j]
                    require(int(r['data_nodes'])==item['supported_nodes'],r)
                    item['energy_error_joint']=float(gap[j])
        require(abs(peak-m['max_relative_error'])<1.e-15 and peak<=1e-8,'matrix balance')
        results[arm]={key:m[key] for key in ('max_relative_error','completed_pairs','direct_counts',
                          'direct_nodes','cross_checks','histories','kernel_sha256')}
    csv_out(out/'elements.csv',export)
    return results


def angles(out):
    stats=[]
    for seed in SEEDS:
        d=read(out/f'angles-final-{seed}.json')
        require(d['grid']==PAIR_GRID_ID and d['seed']==seed and d['adaptive'] and
                d['samples_per_pair']==8192 and len(d['pairs'])==16,'angular validation')
        all_rows=list(d['pairs'].values())+list(d['stress'].values())
        require(all(not v['above'] and max(v['max_quad'],v['max_table'])<1.e-7 for v in all_rows),'angle tolerance')
        stats.append(dict(seed=seed,random=max(max(v['max_quad'],v['max_table']) for v in d['pairs'].values()),
                          stress=max(max(v['max_quad'],v['max_table']) for v in d['stress'].values())))
    return stats


def trim(out):
    references=read(BASE/'final/native.json')
    origin={k:v for k,v in read(BASE/'final/sha256.json').items() if 'srim-trim-34' in k}
    require(len(origin)==1167,'native evidence')
    verify_inputs(origin)
    baseline=read(PREV/'summary.json')['trim']
    result={k:baseline[k] for k in ('r9','cal','nlh')}
    for arm,(prefix,scat) in ARMS.items():
        runs=[]
        for name,seed in zip(('first','second'),SEEDS):
            folder=out/(prefix+'trim-'+name)
            raw=read(folder/'comparison.json')
            require(set(raw)==set(references) and len(raw)==34,folder)
            h=read(folder/'sha256.json')
            require({k:v for k,v in h.items() if 'srim-trim-34' in k}==origin,'changed native inputs')
            checked={}
            for k,x in sorted(raw.items()):
                p=x['project']
                check_project(p,scat,seed,10000)
                reference=references[k]['project']
                require(p['ion']==reference['ion'] and p['layers']==reference['layers'] and
                        p['run']['mode']==reference['run']['mode'],k)
                require(x['revision']==11 and x['completed']==10000 and x['status']=='completed' and
                        not x['failed'] and not x['unresolved_ev'] and not x['overflows'] and
                        x['max_relative_error']<=1.e-8,(arm,seed,k))
                transmission=k in ('G01','G02')
                m=x['transmission_ev' if transmission else 'depth_a']
                r=x['rates']
                rate=max(abs(v['delta_pp']) for v in r.values())
                test=(abs(m['mean_pct'])<=3 and abs(m['sigma_pct'])<=5 and m['ks_distance']<=.05 and
                      min(m['n'],m['ref_n'])>=1000 and rate<=.5)
                require(test==x['within_limits'],k)
                checked[k]=dict(case=k,primary='transmission' if transmission else 'depth',
                    mean=m['mean_pct'],width=m['sigma_pct'],ks=m['ks_distance'],n=m['n'],nref=m['ref_n'],
                    rate=rate,back=r['back']['delta_pp'],pass_all=test,source=x['sources'][0])
                if seed==SEEDS[0]:
                    path=out/'projects'/arm/(k+'.json')
                    path.parent.mkdir(exist_ok=True,parents=True)
                    save(path,p)
                    check_project(validate(read(path))[0],scat,seed,10000)
            depth=[x for k,x in checked.items() if k[0]!='C' and x['primary']=='depth']
            require(len(depth)==28,'depth count')
            runs.append(dict(seed=seed,passed=[k for k,x in checked.items() if x['pass_all']],
                   depth=stats([x['mean'] for x in depth]),ks=stats([x['ks'] for x in depth]),
                   max_balance=max(x['max_relative_error'] for x in raw.values()),cases=checked))
        result[arm]=dict(runs=runs,common=sorted(set(runs[0]['passed'])&set(runs[1]['passed'])))
    rows=[dict(arm=arm,seed=run['seed'],**x) for arm,model in result.items()
          for run in model['runs'] for x in run['cases'].values()]
    csv_out(out/'comparisons.csv',rows)
    return result


def implants(out):
    old=read(PREV/'summary.json')['experiments']
    ims=old['implants']
    he={k:old['helium']['arms'][v] for k,v in [('r9','solid-fit/table'),('nlh','solid-merge/nlh'),
             ('raw','solid-dpass/table'),('cal','solid-calibrated/table')]}
    for tag,(prefix,scat) in ARMS.items():
        imp=read(out/(prefix+'impl')/'summary.json')
        require(imp['engine']==11 and len(imp['rows'])==14 and len(imp['simulations'])==7,'moments')
        for v in imp['simulations'].values():
            check_project(v['project'],scat,41421,30000)
            require(v['max_relative_error']<=1e-8 and v['back']+v['transmitted']+v['stopped']==30000,tag)
        ims[tag]=dict(depth=stats([v['mean_pct'] for v in imp['rows']]),sigma=stats([v['sigma_pct'] for v in imp['rows']]))
        h=read(out/(prefix+'helium')/'summary.json')
        require(h['revision']==11 and h['sha256']==old['helium']['sha256'],'helium source')
        x=he[tag]=h['arms']['solid-adaptive/'+scat]
        check_project(x['project'],scat,41421,30000)
        require(x['max_relative_error']<=1.e-8,'helium balance')
    return dict(implants=ims,helium={k:{t:x[t] for t in ('RT','cold','peak_bin_nm')} for k,x in he.items()})


def nitrogen(out):
    old=read(PREV/'summary.json')['experiments']
    rows=old['nrows']
    result={}
    for name,seed in zip(('first','second'),SEEDS):
        base='r9' if seed==41421 else 'merge_76231'
        tags={'control':base,'nlh':'nlh' if seed==41421 else 'nlh_76231'}
        for arm,(prefix,scat) in ARMS.items():
            directory=out/(prefix+'n15-'+('replay' if prefix and name=='first' else name))
            s=read(directory/'summary.json')
            require(s['sample_count']==50 and s['max_balance']<=1.e-8 and s['revision']==11,'15N inputs')
            check_project(s['project_example'],scat,seed,10000)
            key=tags[arm]=arm+'_'+str(seed)
            for r,x in zip(rows,csv_in(directory/'ranges.csv'),strict=True):
                require((r['target'],r['kev'],r['measured_a'])==(x['target'],int(x['kev']),int(x['measured_a'])),r)
                require(sum(int(x[k]) for k in ('stopped','back','transmitted'))==10000 and
                        int(x['stopped'])>=1000 and float(x['max_balance'])<=1.e-8,x)
                r[key]=float(x['error_pct'])
                np.testing.assert_allclose(r[key],100*(float(x['simulated_a'])/r['measured_a']-1.),atol=1.e-10)
        targets=sorted({x['target'] for x in rows})
        require(len(rows)==50 and len(targets)==10,'nitrogen sample')
        draws=np.random.default_rng(41421).integers(0,10,(5000,10))
        metric={}
        for tag,key in tags.items():
            err=np.abs([[r[key] for r in rows if r['target']==t] for t in targets])
            require(err.shape==(10,5),'metal sample')
            boot=np.percentile(err[draws],[50,90],axis=(1,2))
            if tag=='control':
                start=boot
            metric[tag]=dict(all=stats(err.ravel()),targets=dict(zip(targets,np.median(err,axis=1))),
                ci95=np.percentile(boot-start,[2.5,97.5],axis=1).T.tolist(),
                by_kev={e:stats([r[key] for r in rows if r['kev']==e]) for e in range(20,101,20)})
        result[seed]=metric
    csv_out(out/'nitrogen.csv',rows)
    return result


def refinement(out):
    rows=csv_in(out/'resolution.csv')
    scores=grid_summary(rows)
    require(scores==read(out/'resolution.json'),'invalid interpolation audit')
    require(all(float(x['base_nodes'])==320 and 320<=int(x['effective_nodes'])<=8192 for x in rows),
            'grid resolution')
    sample=read(out/'cli-smoke.json')
    require(not sample['diagnostic_only'] and sample['status']=='completed' and sample['completed']==1024 and
            sample['project']['physics']['refine_stopping'] and not sample['stats']['failed_histories'] and
            sample['stats']['max_energy_error_ev']<=5.e-5,'CLI example')
    stats_n15=[]
    differences=[]
    examples=[]
    target=out/'projects/nitrogen'
    target.mkdir(exist_ok=True,parents=True)
    for tag,count,label in [('helium',30000,'solid-adaptive/adaptive'),('impl',30000,None),('n15',10000,None)]:
        folder=out/('refined-'+tag)
        baseline=out/('joint-'+tag+('-replay' if tag=='n15' else ''))
        cur,prev=[read(x/'summary.json') for x in (folder,baseline)]
        if tag=='n15':
            a,b=[csv_in(x/'ranges.csv') for x in (folder,baseline)]
            require(len(a)==50 and cur['max_balance']<=1.e-8 and cur['revision']==11,'refined N')
            for x,y in zip(a,b,strict=True):
                require(all(x[k]==y[k] for k in ('target','kev','measured_a')),'N match')
                stats_n15.append(float(x['error_pct']))
                stem=x['target']+'-'+x['kev']
                with np.load(folder/(stem+'.npz'),allow_pickle=False) as archive:
                    p=json.loads(str(archive['project']))
                    # Export the submitted batch size, before timing-based adjustments.
                    p['run']['batch_size']=10000
                    info=json.loads(str(archive['stopping_provenance']))[0]['grid_refinement']
                    r=archive['records']
                    depth=float(np.mean(r[r[:,0]==0,3]))
                    require(abs(depth-float(x['simulated_a']))<1.e-8 and
                            p['layers'][0]['name']==x['target'] and p['ion']['energy_kev']==int(x['kev']) and
                            str(archive['stopping_signature'])==x['signature'],stem)
                save(target/(stem+'.json'),p)
                check_project(validate(read(target/(stem+'.json')))[0],'adaptive',41421,10000)
                examples.append(dict(target=x['target'],energy=int(x['kev']),error=float(x['error_pct']),
                                     measured_nm=float(x['measured_a'])/10,simulated_nm=depth/10,
                                     nodes=info['effective_nodes']))
                differences.append(abs(100*(float(x['simulated_a'])/float(y['simulated_a'])-1.)))
            projects=[(cur['project_example'],prev['project_example'])]
        elif tag=='impl':
            comb=cur['simulations']
            require(len(comb)==7 and len(cur['rows'])==14 and cur['engine']==11,'refined implants')
            projects=[(v['project'],prev['simulations'][k]['project']) for k,v in comb.items()]
            require(all(v['max_relative_error']<=1.e-8 for v in comb.values()),'implant balance')
            mu,sd=(stats([x[k] for x in cur['rows']]) for k in ('mean_pct','sigma_pct'))
        else:
            he=cur['arms'][label]
            require(cur['sha256']==prev['sha256'] and he['max_relative_error']<=1.e-8 and cur['revision']==11,'refined He')
            projects=[(he['project'],prev['arms'][label]['project'])]
        for new,old in projects:
            check_project(new,'adaptive',41421,count)
            require(new['physics'].pop('refine_stopping') and new==old,tag+' mismatch')
        for file in folder.glob('*.npz'):
            with np.load(file,allow_pickle=False) as f:
                rec=f['records']
                p=json.loads(str(f['project']))
                check_project(p,'adaptive',41421,count)
                require(p['physics']['refine_stopping'] and rec.shape==(count,24) and
                        np.isfinite(rec).all() and not rec[:,[9,16,23]].any() and
                        max(abs(rec[:,4:10].sum(1)/(1000.*p['ion']['energy_kev'])-1.))<=1.e-8,file)
        require(len(list(folder.glob('*.npz')))==dict(n15=50,impl=7,helium=1)[tag],folder)
    return dict(resolution=scores,nitrogen=stats(stats_n15),n15_shift=stats(differences),examples=examples,
                helium={k:he[k]['binned_w1_nm'] for k in ('RT','cold')},depth=mu,sigma=sd)


def package(out):
    files=[p for d in ('gsrim','build','tests') for p in (ROOT/d).rglob('*')
        if p.suffix in ('.py','.npz','.cu','.html') and p.stat().st_size<2_000_000]
    files.extend([ROOT/'run_tests.py',ROOT/'GSRIM.spec'])
    with zipfile.ZipFile(out/'source-r11.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(files):
            z.write(p,p.relative_to(ROOT))
    save(out/'sha256-source.json',{p.relative_to(ROOT).as_posix():sha(p) for p in files})


def write_html(out,data=None):
    html=Path(__file__).with_name('precision_r11.html').read_text('utf8')
    payload=json.dumps(data,allow_nan=False,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c')
    html=html.replace('__SUMMARY__',payload).replace('__SELECTOR__',(out/'selector.json').read_text('utf8'))
    (out/('selector.html' if data is None else 'index.html')).write_text(html,'utf8')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    out=args.out
    require(ENGINE_REVISION==11,'This summary is for the R11 archive')
    verify_inputs(read(out/'baseline.json')['inputs'])
    verified=read(out/'verified-inputs.json')
    require(len(verified['runs'])==411 and verified['histories']==4581024 and
            all(k==1764 for k in verified['matrix_inputs'].values()),'input fingerprint count')
    data=dict(cv=assess_cv(out),projectiles=projectile_cv(out),angles=angles(out),sweep=audit_sweep(out),nitrogen=nitrogen(out),
              **implants(out),trim=trim(out),coverage=read(out/'selector.json')['summary'],
              refinement=refinement(out))
    save(out/'summary.json',data)
    write_html(out)
    write_html(out,data)
    package(out)
    for arm,r in data['trim'].items():
        print(arm,[len(x['passed']) for x in r['runs']],r['common'])
    for seed,r in data['nitrogen'].items():
        print(seed,[(k,round(v['all']['median'],3),round(v['all']['p90'],3)) for k,v in r.items()])


if __name__=='__main__':
    main()
