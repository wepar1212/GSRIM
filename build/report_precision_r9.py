"""Rebuild the offline R9 evidence report from the isolated run directories."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from benchmark_remote34 import audit, check, N, ROOT
from gsrim.project import validate
from gsrim.residual_stopping import MODEL_PATH


def read(path):
    return json.loads(path.read_text('utf8'))


def save(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False), 'utf8')


def summary(values):
    v=np.abs(values)
    return [round(float(x),6) for x in np.percentile(v,[50,90])]


def distribution(x):
    return x.get('transmission_ev', x.get('depth_a'))


def quantiles(x):
    return np.quantile(x,np.linspace(.01,.99,99)).round(6).tolist()


def compare(out):
    refs=audit()
    folders=['rev8','final','second','physics-control']
    runs={f:read(out/f/'comparison.json') for f in folders}
    projects=out/'projects'
    projects.mkdir(exist_ok=True)
    table, cases={},[]
    totals={}
    for f,arm in runs.items():
        check(set(arm)==set(refs), f)
        totals[f]=dict(passed=sorted(k for k,v in arm.items() if v.get('within_limits')),
                       failures=sum(v['failed'] for v in arm.values()),
                       max_relative_error=max(v['max_relative_error'] for v in arm.values()))
    totals['repeat_pass']=sorted(set(totals['final']['passed']) & set(totals['second']['passed']))
    for k in sorted(refs,key=lambda t:('QEHGC'.index(t[0]),t)):
        raw,depth,trans=refs[k]
        energy=len(trans)>=1000
        factor=.001 if energy else .1
        ref=(trans if energy else depth)*factor
        p=runs['final'][k]['project']
        validate(p)
        save(projects/(k+'.json'),p)
        ion=p['ion']
        label=ion['symbol']+' → '+' / '.join(l['name'] for l in p['layers'])
        row=dict(case=k,system=label,kev=ion['energy_kev'],angle=ion['angle_deg'],
                 unit='keV' if energy else 'nm',special_cascade=raw['native_mode']==3,
                 ref_mean=float(ref.mean()),ref_sd=float(ref.std()),ref_n=len(ref))
        series=dict(reference=quantiles(ref))
        for folder,arm in runs.items():
            x=arm[k]
            check(x['project']['ion']==ion and x['project']['layers']==p['layers'], k+' setup')
            with np.load(out/folder/(k+'.npz'),allow_pickle=False) as f:
                r=f['records']
                check(len(r)==N and np.array_equal(np.sort(r[:,18]),np.arange(N)),k+' histories')
                check(int(sum(r[:,16]>0))==x['failed'],k+' failures')
                check(str(f['stopping_signature'])==x['signature'],k+' fingerprint')
            m=distribution(x)
            row[folder+'_failed']=x['failed']
            if m is None:
                check(folder=='rev8' and x['failed']>0,k+' missing distribution')
                continue
            check(x['completed']==N and x['status']=='completed' and not x['failed']
                  and not r[:,9].any() and x['max_relative_error']<=1.e-8,k+' ledger')
            value=r[r[:,0]==2,8]*factor if energy else r[r[:,0]==0,3]*factor
            check(np.allclose([value.mean(),value.std(),ref.mean(),ref.std()],
                  [m[key]*factor for key in ('mean','sigma','ref_mean','ref_sigma')],rtol=1e-10),k+' values')
            rate=max(abs(a['delta_pp']) for a in x['rates'].values())
            inside=(min(len(value),len(ref))>=1000 and abs(m['mean_pct'])<=3 and
                    abs(m['sigma_pct'])<=5 and m['ks_distance']<=.05 and rate<=.5)
            check(inside==x['within_limits'], k+' gate')
            for name in ['mean_pct','sigma_pct','ks_distance','n']:
                row[folder+'_'+name]=m[name]
            for name in ['mean','sigma','se','wasserstein1']:
                row[folder+'_'+name]=m[name]*factor
            for name,v in x['rates'].items():
                row[folder+'_'+name+'_pp']=v['delta_pp']
            row[folder+'_max_pp']=rate
            row[folder+'_pass']=inside
            if folder!='physics-control':
                series[folder]=quantiles(value)
        table[k]=row
        cases.append(dict(row=row,series=series,rates=runs['final'][k]['rates'],
                          notes=raw['conditions'],source=runs['final'][k]['sources'][0]))
    for group,keys in [
        ('paired_standard_depth',[k for k,v in table.items() if v['unit']=='nm' and
                                   not v['special_cascade'] and not v['rev8_failed']]),
        ('paired_all_depth',[k for k,v in table.items() if v['unit']=='nm' and not v['rev8_failed']]),
        ('all_depth',[k for k,v in table.items() if v['unit']=='nm'])]:
        stats=totals[group]={'keys':keys}
        for f in folders:
            if any(table[k][f+'_failed'] for k in keys):
                continue
            stats[f]={v:summary([table[k][f+'_'+v] for k in keys])
                      for v in ['mean_pct','sigma_pct','ks_distance','max_pp']}
    controls_n={'mesh':12,'impact':10,'flight-control':21,'condensed-only':8,'fluctuations-only':4}
    for group,count in controls_n.items():
        controls=read(out/group/'comparison.json')
        check(len(controls)==count and set(controls)<=set(refs),group+' incomplete')
        totals[group]={k:{v:distribution(x)[v]-table[k]['final_'+v] for v in
                           ['mean_pct','sigma_pct','ks_distance']} if distribution(x)
                          else dict(failed=x['failed']) for k,x in controls.items()}
    with (out/'comparisons.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(key for r in table.values() for key in r)))
        writer.writeheader()
        writer.writerows(table.values())
    return cases,totals


def matrix(out):
    root=out/'elements'
    result=read(root/'summary.json')
    symbols=result['ordered_symbols']
    check(result['completed_pairs']==118**2 and result['gpu'] and not result['errors'],'matrix')
    check(hashlib.sha256(MODEL_PATH.read_bytes()).hexdigest()==result['model_sha256']==
          hashlib.sha256((out/'fit2/solid_residual.npz').read_bytes()).hexdigest(),'model')
    with (root/'matrix.csv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    check(len(rows)==118**2 and sum(int(r['data_nodes']) for r in rows)==result['direct_nodes'],'coverage')
    cells=[]
    for i,s in enumerate(symbols):
        with np.load(root/(s+'.npz'),allow_pickle=False) as f:
            r=f['records']
        check(r.shape[:2]==(118,32) and np.isfinite(r).all() and not r[:,:,[9,16,23]].any(),'history flags')
        check(np.abs(r[:,:,4:10].sum(axis=-1)/10000.-1.).max()<=1e-8,'matrix ledger')
        for j,t in enumerate(symbols):
            row=rows[i*118+j]
            check(row['ion']==s and row['target']==t and
                  int(row['stopped'])==int(sum(r[j,:,0]==0)),'matrix ordering')
            n=int(row['data_nodes'])
            kind=3 if n and row['grid_source'].startswith('NIST:') else 2 if n else int(max(i,j)<92)
            cells.append([kind,n,*[int(row[b+'_data_nodes']) for b in ['low','slow','mid','high']]])
    e=np.array(result['energy_ev_u'])
    hist=np.histogram(e,[1,1e3,25e3,1e6,26e6])[0]
    nodes=np.array(cells)[:,1:]
    check(np.array_equal(nodes[:,0],nodes[:,1:].sum(1)),'matrix energy bands')
    return dict(symbols=symbols,cells=cells,denoms=[len(e),*hist.tolist()]),dict(
        direct_counts=result['direct_counts'],total_nodes=int(len(rows)*len(e)),
        nodes=nodes.sum(0).tolist(),pairs=(nodes>0).sum(0).tolist(),
        max_relative_error=result['max_relative_error'],gpu_histories=118**2*32)


def experiments(out):
    old,new=[read(out/('experiment'+str(v))/'summary.json') for v in [8,9]]
    check(len(old['rows'])==len(new['rows'])==14 and len(new['simulations'])==7,'experiments')
    rows=[]
    for a,b in zip(old['rows'],new['rows'],strict=True):
        sample=b['key']
        for field in ('key','specimen','temp_k','mean_nm','sigma_nm'):
            check(a[field]==b[field],field)
        x,y=old['simulations'][sample],new['simulations'][sample]
        rows.append(dict(**b,old_mean=x['mean_nm'],new_mean=y['mean_nm'],
                         old_sd=x['sigma_nm'],new_sd=y['sigma_nm']))
    return rows,{v['engine']:{field:summary([item[field] for item in v['rows']])
                            for field in ('mean_pct','sigma_pct')} for v in [old,new]}


def star(out):
    rows=read(out/'star-range/summary.json')['rows']
    check(len(rows)==len({(x['reference']['ion_symbol'],x['reference']['target_symbol'],
                          x['reference']['energy_kev']) for x in rows})==102,'STAR 34 x 3')
    groups={}
    for kev in (0,10,100,1000):
        chosen=[x for x in rows if not kev or x['reference']['energy_kev']==kev]
        groups[kev]={f:summary([x[f]['mean_difference_pct'] for x in chosen]) for f in ['default','candidate']}
    return groups


def paired_resampling(out):
    """Resample whole publication scores together. Do not imply refitting."""
    with np.load(out/'fit2/publication.npz',allow_pickle=False) as values:
        pubs=values['publication']
        outside=~values['direct']
        error=np.abs(np.stack([values['base'],values['hybrid']])/values['obs']-1)*100.
    rng=np.random.default_rng(90317)
    stats={}
    for key,mask in [('all',np.ones(len(pubs),bool)),('outside',outside)]:
        groups=np.unique(pubs[mask])
        scores=np.array([np.median(error[:,mask & (pubs==g)],axis=1) for g in groups])
        trials=[]
        for j in range(20):
            idx=rng.integers(0,len(groups),(250,len(groups)))
            values=np.percentile(scores[idx],[50,90],axis=1)
            trials.append(values[:,:,1]-values[:,:,0])
        shift=np.percentile(np.concatenate(trials,axis=1),[2.5,97.5],axis=1)
        stats[key]=dict(publications=len(groups),draws=5000,
                        new_minus_old_median_pp_95=shift[:,0].tolist(),
                        new_minus_old_p90_pp_95=shift[:,1].tolist())
    return stats


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    out=ap.parse_args().output
    cases,totals=compare(out)
    grid,totals['elements']=matrix(out)
    measurements,totals['experimental']=experiments(out)
    totals['star']=star(out)
    cv=read(out/'fit2/summary.json')
    pubs=cv['publication']
    totals['publication']={k:v for k,v in pubs.items() if k not in ('z1','z2')}
    totals['pair']=cv['pair']['all']
    totals['paired_publication_resampling']=paired_resampling(out)
    save(out/'summary.json',totals)
    payload=json.dumps(dict(cases=cases,grid=grid,experiments=measurements,totals=totals),
                       ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<','\\u003c')
    template=Path(__file__).with_name('precision_report.html').read_text('utf8')
    (out/'index.html').write_text(template.replace('/*PAYLOAD*/',payload),'utf8')
    print(totals['elements'],totals['final'],totals['repeat_pass'],totals['star'])


if __name__=='__main__':
    main()
