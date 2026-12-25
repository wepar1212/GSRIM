"""Exercise production lookup, including NIST, inside all three publication-purged splits."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.fit_adaptive_folds import masks,unpack,training_signature
from build.fit_chemistry_groups import canonical_pairs
from build.train_response import bank_for
from build.train_residual import load_index,dataset,ELEMENTS,ATOMIC_MASS,publication_id,training_curve
from build.report_precision_r12 import stats,require,save,csv_out
from gsrim import adaptive_stopping as ada,response_stopping as rs,se_tables
from gsrim.iaea_stopping import StoppingIndex
from gsrim.merged_stopping import reviewed
from gsrim.stopping_materials import formula_fractions

COLUMNS=('r12_without_nist','local_without_nist','friction_without_nist',
         'local_runtime','r12_runtime','friction_runtime')


def table(curves,allowed,mapping,sha):
    idx=StoppingIndex()
    idx.source_sha256=sha
    for key,pubs in allowed.items():
        s=curves[key]
        keep=[ex for ex in s.experiments if publication_id(ex,mapping) in pubs]
        sub=training_curve(s,keep,mapping)
        if sub is not None:
            idx.phase_series[sub.projectile,sub.target,'solid']=idx[sub.projectile,sub.target]=sub
    return idx


def args_for(ser):
    ion=ser.projectile
    parts=[(q,ELEMENTS[q]['z'],ATOMIC_MASS[q],f)
           for q,f in formula_fractions(ser.target).items()]
    rho=ser.reference_density_g_cm3
    n=rho*.602214076/sum(m*f for q,z,m,f in parts)
    return ion,ELEMENTS[ion]['z'],ATOMIC_MASS[ion],parts,n,rho


def score(data,values):
    e=data['energy']
    result={}
    errors={key:np.abs(100.*(y/data['obs']-1.)) for key,y in values.items()}
    for label,mask in [('all',e>0),('slow',e<1.e3),('mid',(e>=1.e3)&(e<25.e3)),
         ('fast',e>=25.e3),('compound',data['z2']==0),('compound_low',(data['z2']==0)&(e<25e3)),
         ('heavy_low',(data['z1']>2)&(e<1e3)),('heavy',data['z1']>2)]:
        groups=defaultdict(list)
        for i in np.flatnonzero(mask):
            groups[data['publication'][i]].append(i)
        by_pub=np.array([[np.median(err[ids]) for err in errors.values()] for ids in groups.values()])
        row=result[label]=dict(points=int(mask.sum()),systems=len(set(data['pair'][mask])),
                               publications=len(groups))
        for key,v in zip(values,by_pub.T,strict=True):
            row[key]=stats(v)
        change=by_pub[:,-1]-by_pub[:,-2]
        row.update(better=int(sum(change< -1.e-9)),worse=int(sum(change>1.e-9)))
        rng=np.random.default_rng(41421)
        draw=by_pub[:,-2:][rng.integers(0,len(groups),(3000,len(groups)))]
        diff=np.diff(np.percentile(draw,[50,90],axis=1),axis=-1)[:,:,0]
        row['delta_ci95']=np.percentile(diff,[2.5,97.5],axis=1).T.tolist()
    return result


def evaluate(folder,base,label,data,corrected,curves,mapping,sha):
    tags,ids=np.unique(data['pair'],return_inverse=True)
    options=[args_for(curves[t]) for t in tags]
    descriptors=np.stack([rs.descriptor(z,[(q,f) for _,q,_,f in species])
                          for _,z,_,species,n,rho in options])
    group=data
    if label=='composition':
        canonical=canonical_pairs(curves)
        group=dict(data,pair=np.array([canonical[x] for x in data['pair']]))
    values={k:np.full(len(ids),np.nan) for k in COLUMNS}
    flags=np.zeros((len(ids),4),bool)
    records=[]
    fold=np.full(len(ids),-1)
    for i in range(5):
        train,lab=masks(group,'publication' if label=='publication' else 'pair',(i,))
        test=lab==i
        np.testing.assert_array_equal(fold[test],-1)
        fold[test]=i
        path=folder/'chemistry' if label=='composition' else base/'priors'
        with np.load(path/f'{label}-{i}.npz',allow_pickle=False) as f:
            a={k:f[k] for k in ('train','test','prior')}
        with np.load(folder/'selectors'/f'{label}-{i}.npz',allow_pickle=False) as f:
            b=dict(f)
        for f in (a,b):
            np.testing.assert_array_equal(f['train'],train)
            np.testing.assert_array_equal(f['test'],test)
        require(str(b['signature'])==training_signature(group,train),'selector mismatch')
        selector=ada.Selector(unpack(b,'bv'),unpack(b,'dp'),b['weight'],str(b['signature']))
        train_pubs=set(data['publication'][train])
        require(not train_pubs.intersection(data['publication'][test]),'publication leakage')
        if label!='publication':
            require(not set(group['pair'][train]).intersection(group['pair'][test]),'pair leakage')
        allowed=defaultdict(set)
        for tag,pub in zip(data['pair'][train],data['publication'][train],strict=True):
            allowed[tag].add(pub)
        idx=table(curves,allowed,mapping,sha)
        if label!='publication':
            used={ion+'/'+material for ion,material in idx}
            require(not used.intersection(data['pair'][test]),'held-out direct table')
            if label=='composition':
                require(not {canonical[key] for key in used}.intersection(group['pair'][test]),
                        'held-out composition table')
        bank=bank_for(corrected,a,descriptors,ids)
        rs.coefficients.cache_clear()
        with patch.object(ada,'load_selector',lambda:selector),patch.object(rs,'load_response',lambda:bank), \
                patch.object(se_tables,'iaea_index',lambda:idx):
            for j in np.unique(ids[test]):
                tag=tags[j]
                args=options[j]
                mask=test & (ids==j)
                grid=data['energy'][mask]*args[2]
                for k,model in enumerate(('solid-response','solid-local','solid-friction')):
                    def run(skip):
                        return se_tables.se_for_pair(*args,grid,model,target_name=curves[tag].target,
                                              return_metadata=True,_skip_nist=skip)
                    raw=run(True)
                    actual=run(False) if args[1]<=2 else raw
                    values[COLUMNS[k]][mask]=raw[0]
                    values[COLUMNS[(4,3,5)[k]]][mask]=actual[0]
                    meta=actual[2]
                    flags[mask,k]=actual[1].startswith('NIST:')
                    if k==2:
                        flags[mask,3]='friction' in meta
                    records.append(dict(fold=i,pair=tag,model=model,points=int(mask.sum()),
                        source=actual[1],low_join=meta.get('iaea_low',{}).get('nist_join_ratio'),
                        blend_nodes=meta.get('blend_nodes',0),direct=meta['data_nodes']))
        rs.coefficients.cache_clear()
        print(label,i,int(test.sum()),flush=True)
    require(np.min(fold)>=0 and all(np.all(np.isfinite(x)&(x>0)) for x in values.values()),label)
    dest=folder/'runtime-v8'
    dest.mkdir(exist_ok=True,parents=True)
    report=score(data,values)
    if label!='composition':
        with np.load(base/'priors'/(label+'.npz'),allow_pickle=False) as old:
            for k in ('energy','obs','pair','publication'):
                np.testing.assert_array_equal(data[k],old[k])
            np.testing.assert_array_equal(fold,old['fold'])
            mismatch=np.abs(values[COLUMNS[0]]/old['selected']-1.)>1e-7
            report['r12_replay_discrepancies']=int(sum(mismatch))
            report['r12_affected_pairs']=sorted(set(data['pair'][mismatch]))
    for j,name in enumerate(('r12_nist_route','local_nist_route','friction_nist_route','friction_active')):
        report[name]=int(np.sum(flags[:,j] & (data['energy']<1.e3)))
    csv_out(dest/(label+'.csv'),records)
    np.savez_compressed(dest/(label+'.npz'),**values,fold=fold,routes=flags,
                        **{k:data[k] for k in ('obs','energy','publication','pair','z1','z2')})
    save(dest/(label+'.json'),report)
    print(label,report['slow'],flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('base',type=Path)
    ap.add_argument('--splits',nargs='+',default=['publication','pair','composition'])
    args=ap.parse_args()
    idx=reviewed(load_index())
    data,curves,mapping=dataset(idx)
    corrected=dataset(rs.corrected_index(idx))[0]
    for k in ('energy','publication','pair','z1','z2'):
        np.testing.assert_array_equal(data[k],corrected[k])
    require(len(data['obs'])==46139,'unfrozen input')
    for label in args.splits:
        evaluate(args.out,args.base,label,data,corrected,curves,mapping,idx.source_sha256)


if __name__=='__main__':
    main()
