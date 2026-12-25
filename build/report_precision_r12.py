"""R12 reproducible comparison. Verify checkpoints and keep experimental evidence separate."""
import argparse
import csv
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.report_precision_r11 import (read,save,require,csv_in,csv_out,verify_inputs,
                                        stats,sha,validate,SEEDS)
from build.check_element_matrix import SYMBOLS
from build.check_r12_profiles import OBS
from gsrim.response_stopping import SHA,PATH,GAN_FACTOR

OLD=ROOT/'results/precision-r11-20261221'
NAMES=('first','second')


def grouped(out):
    result={}
    for split in ('publication','pair'):
        a=dict(np.load(out/'priors'/(split+'.npz'),allow_pickle=False))
        old=dict(np.load(OLD/'fit'/(split+'.npz'),allow_pickle=False))
        for k in old:
            np.testing.assert_array_equal(a[k],old[k])
        e=a['energy']
        changed=a['obs']!=a['corrected']
        require(len(e)==46139 and changed.sum()==21 and set(a['pair'][changed])=={'H/GaN'},split)
        np.testing.assert_allclose(a['corrected'][changed],a['obs'][changed]*GAN_FACTOR)
        np.testing.assert_array_equal(a['selected'],np.where((a['z1']>2)&(a['z2']>0),
                                                          a['adaptive'],a['response']))
        err={}
        for name,y,ref in [('r11','adaptive','obs'),('r12','selected','obs'),
            ('r11_fixed','adaptive','corrected'),('unit_only','fixed','corrected'),
            ('guard','guarded','corrected'),('pooled','response','corrected'),
            ('r12_fixed','selected','corrected')]:
            require(np.all(np.isfinite(a[y]) & (a[y]>0)),name)
            err[name]=np.abs(100.*(a[y]/a[ref]-1.))
        report=result[split]={}
        rng=np.random.default_rng(41421)
        for label,mask in [('all',e>0),('slow',e<1.e3),('mid',(e>=1.e3)&(e<25.e3)),
            ('fast',e>=25.e3),('compound',a['z2']==0),('compound_low',(a['z2']==0)&(e<25e3)),
            ('heavy_low',(a['z1']>2)&(e<1e3)),('heavy',a['z1']>2),('GaN',changed)]:
            groups=defaultdict(list)
            for j in np.flatnonzero(mask):
                groups[a['publication'][j]].append(j)
            row=report[label]=dict(points=int(mask.sum()),publications=len(groups),
                                   systems=len(set(a['pair'][mask])))
            by_pub=np.array([[np.median(y[j]) for y in err.values()] for j in groups.values()])
            for key,v in zip(err,by_pub.T,strict=True):
                row[key]=stats(v)
            draws=by_pub[:,:2][rng.integers(0,len(groups),(3000,len(groups)))]
            change=np.percentile(draws,[50,90],axis=1)
            row['paired_change_ci95']=np.percentile(change[:,:,1]-change[:,:,0],[2.5,97.5],axis=1).T.tolist()
            row['improved']=int(np.sum(by_pub[:,1]<by_pub[:,0]-1e-9))
            row['worse']=int(np.sum(by_pub[:,1]>by_pub[:,0]+1e-9))
    return result


def unit_audit(out):
    path=ROOT/'data/stopping/extracted/StoppingPower.csv'
    with path.open(encoding='utf-8-sig',newline='') as f:
        data=[r for r in csv.DictReader(f) if r['target_name']=='GaN' and
              r['projectile_name']=='H' and r['ref_id']=='Ag2001']
    require(len(data)==21,'unit records')
    rows=[]
    for r in data:
        require((r['stopping_unit'],r['energy_unit'],r['doi'])==
                ('E-15eV cm2/atom','MeV/u','10.1063/1.1337076'),r)
        x=float(r['energy'])*1000.
        ref=1./(.23083-.73477*x**(-.4)-.031790*x**.25+.00041968*x**.8)
        raw=float(r['stopping_power'])
        rows.append(dict(kev=x,reported=raw,inferred=raw*GAN_FACTOR,paper=ref,
               raw_pct=100*(raw/ref-1.),inferred_pct=100*(raw*GAN_FACTOR/ref-1.),
               converted_scale=float(r['stopping_power_converted'])*GAN_FACTOR/raw))
    csv_out(out/'GaN.csv',rows)
    return {k:stats([r[k] for r in rows]) for k in ('raw_pct','inferred_pct')}


def check(path,seed,count,*,engine=12,model='solid-response',transport='screened'):
    with np.load(path,allow_pickle=False) as d:
        r=d['records']
        p=json.loads(str(d['project']))
        require(int(d['engine_revision'])==engine and int(d['completed'])==count,path)
    ph=p['physics']
    require((ph['stopping'],ph['transport'],ph['scattering'],ph['flight'],ph['stopping_grid_nodes'])==
            (model,transport,'table','stratified',320) and
            (p['run']['seed'],p['run']['ions'],p['run']['cutoff_ev'])==(seed,count,1.),path)
    require(r.shape==(count,24) and np.isfinite(r).all() and not r[:,[9,16,23]].any()
            and np.isin(r[:,0],[0,1,2]).all() and np.array_equal(np.sort(r[:,18]),np.arange(count)),path)
    delta=np.abs(r[:,4:10].sum(1)/(1000.*p['ion']['energy_kev'])-1.)
    require(delta.max()<=1.e-8,path)
    return p,r


def same_project(actual,initial):
    # _next_batch adjusts the next launch after the previous batch finishes.
    # Compare every other property. Export the initial setup for replay.
    return actual==dict(initial,run=dict(initial['run'],batch_size=actual['run']['batch_size']))


def project(out,group,name,p):
    f=out/'projects'/group/(name+'.json')
    f.parent.mkdir(exist_ok=True,parents=True)
    save(f,p)
    validate(read(f))


def matrix(folder,*,engine=12,model='solid-response',transport='screened'):
    m=read(folder/'summary.json')
    require((m['completed_pairs'],m['histories'],m['engine'],m['model'],m['transport'],
             m['scattering'],len(m['cross_checks']))==(13924,32,engine,model,transport,'table',8)
            and not m['errors'],folder)
    require(m['kernel_sha256']==hashlib.sha256((ROOT/'gsrim/kernels/transport.cu').read_text('utf8').encode()).hexdigest(),'kernel')
    rows=csv_in(folder/'matrix.csv')
    require(len(rows)==13924,folder)
    peak=0.
    for i,ion in enumerate(SYMBOLS):
        with np.load(folder/(ion+'.npz'),allow_pickle=False) as d:
            a=d['records']
        require(a.shape==(118,32,24) and np.isfinite(a).all() and not a[:,:,[9,16,23]].any()
          and np.isin(a[:,:,0],[0,1,2]).all() and (a[:,:,18]==np.arange(32)).all(),ion)
        gaps=abs(a[:,:,4:10].sum(2)/10000.-1.).max(axis=1)
        for j,t in enumerate(SYMBOLS):
            r=rows[i*118+j]
            require((r['ion'],r['target'])==(ion,t) and
                    abs(gaps[j]-float(r['max_rel_error']))<1e-15,(ion,t))
        peak=max(peak,float(gaps.max()))
    require(peak<=1e-8 and abs(peak-m['max_relative_error'])<1e-15,folder)
    return m


def trim(out,prev):
    result=[]
    lines=[]
    for j,(name,seed) in enumerate(zip(NAMES,SEEDS,strict=True)):
        folder=out/'selected'/('trim-'+name)
        raw=read(folder/'comparison.json')
        older=OLD/('trim-'+name)
        ref=read(older/'native.json')
        def inputs(d):
            return {k:v for k,v in read(d/'sha256.json').items() if 'srim-trim-34' in k}
        require(len(raw)==34 and set(raw)==set(ref) and inputs(folder)==inputs(older)
                and len(inputs(folder))==1167,folder)
        verify_inputs(inputs(folder))
        baseline=prev['trim']['electronic']['runs'][j]
        run={}
        for case,x in sorted(raw.items()):
            path=folder/(case+'.npz')
            p,r=check(path,seed,10000)
            require(same_project(p,x['project']) and x['completed']==10000 and x['revision']==12 and
                   x['status']=='completed' and not x['failed'] and not x['overflows'] and
                   not x['unresolved_ev'] and all(p[k]==ref[case]['project'][k] for k in ('ion','layers')),case)
            if j==0:
                project(out,'trim',case,x['project'])
            trans=case in ('G01','G02')
            metric=x['transmission_ev' if trans else 'depth_a']
            sample=r[r[:,0]==(2 if trans else 0),8 if trans else 3]
            require(len(sample)==metric['n'] and np.isclose(sample.mean(),metric['mean']),case)
            rates=x['rates']
            rate=max(abs(v['delta_pp']) for v in rates.values())
            ok=(min(metric['n'],metric['ref_n'])>=1000 and abs(metric['mean_pct'])<=3.
                and abs(metric['sigma_pct'])<=5. and metric['ks_distance']<=.05 and rate<=.5)
            require(ok==x['within_limits'],case)
            before=baseline['cases'][case]
            rec=run[case]=dict(case=case,seed=seed,metric='transmission' if trans else 'depth',
                ion=p['ion']['symbol'],kev=p['ion']['energy_kev'],target=p['layers'][0]['name'],
                mean=metric['mean_pct'],width=metric['sigma_pct'],ks=metric['ks_distance'],
                rate=rate,back=rates['back']['delta_pp'],passed=ok,old_passed=before['pass_all'],
                old_mean=before['mean'],old_width=before['width'],old_back=before['back'],
                old_ks=before['ks'],source=x['sources'][0])
            lines.append(rec)
        heavy=[r for k,r in run.items() if raw[k]['project']['ion']['z']>2 and k[0]!='C' and r['metric']=='depth']
        depth=[r for k,r in run.items() if k[0]!='C' and r['metric']=='depth']
        require(len(depth)==28,name)
        result.append(dict(seed=seed,passed=[k for k,v in run.items() if v['passed']],
            old_passed=baseline['passed'],depth=stats([r['mean'] for r in depth]),
            heavy={k:stats([r[k] for r in heavy]) for k in ('mean','width','back','old_mean','old_width','old_back')},
            cases=run))
    csv_out(out/'comparisons.csv',lines)
    return dict(runs=result,common=sorted(set(result[0]['passed'])&set(result[1]['passed'])),
                old_common=prev['trim']['electronic']['common'])

def experiments(out,prev):
    cand=out/'selected'
    nitrogen={}
    for name,seed in zip(NAMES,SEEDS,strict=True):
        folder=cand/('n15-'+name)
        rows=csv_in(folder/'ranges.csv')
        originals=csv_in(OLD/('n15-'+name)/'ranges.csv')
        require(len(rows)==len(originals)==50,'15N')
        for x,y in zip(rows,originals,strict=True):
            require(all(x[k]==y[k] for k in ('target','kev','measured_a')),x)
            label=x['target']+'-'+x['kev']
            p,a=check(folder/(label+'.npz'),seed,10000)
            mu=a[a[:,0]==0,3].mean()
            require(abs(100*(mu/float(x['measured_a'])-1.)-float(x['error_pct']))<1e-9,x)
            if name=='first':
                project(out,'nitrogen',label,p)
        nitrogen[seed]=dict(r11=stats([float(x['error_pct']) for x in originals]),
            r12=stats([float(x['error_pct']) for x in rows]),
            pooled=read(out/('n15-'+name)/'summary.json')['all'])
    hayes=read(cand/'impl/summary.json')
    require(len(hayes['rows'])==14 and len(hayes['simulations'])==7,'Hayes')
    for k,z in hayes['simulations'].items():
        p,a=check(cand/'impl'/(k+'.npz'),41421,30000)
        x=a[a[:,0]==0,3]*.1
        require(abs(z['mean_nm']-x.mean())<1e-8 and abs(z['sigma_nm']-x.std(ddof=0))<1e-8,k)
        project(out,'implant',k,p)
    implants=dict(r11=prev['implants']['electronic'],r12=dict(
            depth=stats([x['mean_pct'] for x in hayes['rows']]),
            sigma=stats([x['sigma_pct'] for x in hayes['rows']])))
    h=read(cand/'helium/summary.json')
    p,a=check(cand/'helium/solid-response-table.npz',41421,30000)
    hel=h['arms']['solid-response/table']
    require(h['sha256']==sha(ROOT/'results/precision-r10-20261221/raw/orleans.pdf')
        and np.sum(a[:,0]==0)==hel['stopped'] and same_project(p,hel['project']),'helium')
    project(out,'implant','He-UO2',p)
    helium=dict(r11=prev['helium']['electronic'],r12={k:hel[k] for k in ('RT','cold','peak_bin_nm')})
    a=read(out/'profiles/summary.json')['rows']
    b=read(cand/'profiles/summary.json')['rows']
    require(len(a)==48 and len(b)==12,'profiles')
    profiles=[]
    for i,(symbol,energy,mu,err,sigma,source) in enumerate(OBS):
        for j,seed in enumerate(SEEDS):
            x=a[8*i+j]
            y=b[2*i+j]
            p,r=check(cand/'profiles'/(y['label']+'.npz'),seed,10000)
            require(x['arm']=='r11' and y['arm']=='both' and x['seed']==y['seed']==seed and
                same_project(p,y['project']) and p['ion']['energy_kev']==energy and p['ion']['symbol']==symbol and
                x['reference']==y['reference']==source and x['measured_nm']==y['measured_nm']==mu
                and x['measured_sigma_nm']==y['measured_sigma_nm']==sigma,y['label'])
            d=r[r[:,0]==0,3]*.1
            require(abs(d.mean()-y['mean_nm'])<1.e-8 and
                    abs(d.std(ddof=1)-y['sigma_nm'])<1.e-8,y['label'])
            if j==0:
                project(out,'profile',symbol+'-'+str(int(energy)),y['project'])
            profiles.append(dict(ion=symbol,kev=energy,seed=seed,measured_nm=mu,width_nm=sigma,
                reference=source,r11_nm=x['mean_nm'],r12_nm=y['mean_nm'],r11_width_nm=x['sigma_nm'],
                r12_width_nm=y['sigma_nm'],mean_pct=y['mean_pct'],width_pct=y['sigma_pct'],
                old_mean_pct=x['mean_pct'],old_width_pct=x['sigma_pct'],se_nm=y['se_nm']))
    csv_out(out/'profiles.csv',profiles)
    return dict(nitrogen=nitrogen,implants=implants,helium=helium,profiles=profiles)


def compounds(out):
    data=read(out/'compounds.json')
    curves=read(out/'compound-curves.json')
    rows=csv_in(out/'compounds.csv')
    detail=csv_in(out/'compound-grid.csv')
    energies=(.5,5.,50.)
    with np.load(out/'compounds.npz',allow_pickle=False) as z:
        a=z['records']
    with np.load(out/'priors/publication.npz',allow_pickle=False) as d:
        systems=set(d['pair'][d['z2']==0])
    require(len(rows)==762 and len(systems)==len(detail)==254 and a.shape==(762,32,24)
            and data['systems']==254 and data['targets']==57 and data['histories']==a.shape[0]*a.shape[1]
            and set(curves['data'])==systems and curves['summary']['model']==SHA,'compound coverage')
    require(np.isfinite(a).all() and not a[:,:,[9,16,23]].any() and np.isin(a[:,:,0],[0,1,2]).all()
            and (a[:,:,18]==np.arange(32)).all(),'compound histories')
    require(len(curves['grid_ev_u'])==257 and np.all(np.diff(curves['grid_ev_u'])>0.),'compound grid')
    peak=0.
    for i,r in enumerate(rows):
        key=r['ion']+'/'+r['target']
        k=detail[i//3]
        info=curves['data'][key]
        require(key==k['ion']+'/'+k['target'] and float(r['kev_u'])==energies[i%3] and
                float(r['max_order'])<=1.e-10 and int(r['data_nodes'])==int(k['supported'])
                and info['covered'].count('1')==int(k['supported']),key)
        for model in ('before','after'):
            y=np.asarray(info[model])
            require(y.shape==(257,) and np.isfinite(y).all() and (y>0.).all(),key)
        err=float(max(abs(a[i,:,4:10].sum(1)/(float(r['energy_kev'])*1000.)-1.)))
        require(abs(err-float(r['max_relative']))<1.e-15 and err<=1.e-8,key)
        peak=max(peak,err)
    require(abs(peak-data['max_relative'])<1e-15,'compound balance')
    files=['compounds.csv','compounds.npz','compounds.json','compound-grid.csv','compound-curves.json',
           'gpu-refined.log','cpu-refined.log']
    # Isolate grid effects on the eight measured profile/implant projects.
    changes={}
    for group,control in [('refined-uo2','helium'),('refined-implant','impl')]:
        files.append(group+'/summary.json')
        for path in sorted((out/group).glob('*.npz')):
            p,a=check(path,41421,30000)
            original,b=check(out/'selected'/control/path.name,41421,30000)
            require(p['physics'].get('refine_stopping') and
                    same_project(p,dict(original,physics=dict(original['physics'],refine_stopping=True))),path)
            with np.load(path,allow_pickle=False) as z:
                meta=json.loads(str(z['stopping_provenance']))[0]['grid_refinement']
            require(not meta['capped'],path)
            def moments(r):
                x=r[r[:,0]==0,3]*.1
                return np.array([x.mean(),x.std()])
            key='He-UO2' if control=='helium' else path.stem
            changes[key]=dict(nodes=meta['effective_nodes'],mean_width_delta_nm=(moments(a)-moments(b)).tolist())
            files.append(group+'/'+path.name)
            project(out,'refined',key,p)
    require(len(changes)==8,'Refined experiments')
    data['refinement']=changes
    manifest={str((out/k).relative_to(ROOT).as_posix()):sha(out/k) for k in files}
    f=out/'verified-compounds.json'
    if f.exists():
        require(read(f)==manifest,'Changed compound records')
    else:
        save(f,manifest)
    return dict(runs=data,curves=curves)


def inputs(out):
    files=[p for p in (out/'selected').rglob('*') if p.is_file() and p.suffix in ('.json','.csv','.npz')]
    files.extend([out/x for x in ['baseline.json','candidate.zip','moments.csv','moments.json',
            'n15-first/summary.json','n15-second/summary.json','profiles/summary.json',
            'priors/publication.npz','priors/pair.npz','tests-gpu-final.log','tests-cpu-final.log']])
    return {p.relative_to(ROOT).as_posix():sha(p) for p in files}


def archive(out):
    present=[p for p in (ROOT/'gsrim').rglob('*') if p.suffix in ('.py','.npz','.cu')]
    for name in ['build','tests']:
        present.extend((ROOT/name).glob('*.py'))
    present.extend([ROOT/name for name in ('GSRIM.spec','run_tests.py','build/precision_r12.html')])
    save(out/'sha256-source.json',{p.relative_to(ROOT).as_posix():sha(p) for p in present})
    with ZipFile(out/'source-r12.zip','w',ZIP_DEFLATED) as f:
        for p in present:
            f.write(p,p.relative_to(ROOT))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    out=ap.parse_args().out.resolve()
    frozen=read(out/'baseline.json')
    verify_inputs(frozen['inputs'])
    require(sha(PATH)==sha(out/'priors/solid_response.npz')==SHA,'frozen response bank')
    fp=out/'verified-inputs.json'
    manifest=inputs(out)
    if fp.exists():
        require(read(fp)==manifest,'A checked result has changed')
    prev=read(OLD/'summary.json')
    cv=grouped(out)
    units=unit_audit(out)
    exp=experiments(out,prev)
    result=trim(out,prev)
    m=matrix(out/'selected/matrix')
    moments=read(out/'moments.json')
    mr=csv_in(out/'moments.csv')
    require(len(mr)==600 and len({(r['ion'],r['target']) for r in mr})==12,'moment audit')
    for unit,t in moments.items():
        for k,a in t.items():
            np.testing.assert_allclose(a,np.percentile(np.abs(
                [float(r[k]) for r in mr if r['unit']==unit]),[50,90,100]))
    report=dict(cv=cv,units=units,moments=moments,sweep=m,trim=result,**exp)
    chemical=compounds(out)
    report['chemistry']=dict(runs=chemical['runs'],resolution=chemical['curves']['summary'])
    save(out/'summary.json',report)
    report['chemistry']=chemical
    if not fp.exists():
        save(fp,manifest)
    template=ROOT/'build/precision_r12.html'
    if template.exists():
        page=template.read_text('utf8').replace('__REPORT__',json.dumps(report,ensure_ascii=False,
                          allow_nan=False).replace('</','<\\/'))
        (out/'index.html').write_text(page,'utf8')
        archive(out)
    print('Verified',len(manifest),'files,',m['completed_pairs'],'systems, TRIM common',result['common'])


if __name__=='__main__':
    main()
