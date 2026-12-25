"""Grouped development validation of the direct-table and prior components, without NIST."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build.train_residual import (dataset, fit, fold_id, components, stats, ELEMENTS, E_MIN,
                                  load_index, ATOMIC_MASS, publication_id, training_curve)
from gsrim.merged_stopping import reviewed, QUARANTINE
from gsrim.residual_stopping import DATA_SHA, predict_log, features, regularized_ratio, anchor_residual
from gsrim.stopping_materials import formula_fractions
from gsrim.pair_physics import dpass_cross_section, DPASS_SHA


def contributions(s, ev_u, dp):
    """Elemental contributions per Å, already weighted by atomic fractions."""
    if not dp:
        yield from components(s,ev_u*ATOMIC_MASS[s.projectile])
        return
    f = formula_fractions(s.target)
    rho = s.reference_density_g_cm3
    n = rho*.602214076/sum(ATOMIC_MASS[t]*x for t,x in f.items())
    z = ELEMENTS[s.projectile]['z']
    for t,x in f.items():
        z2 = ELEMENTS[t]['z']
        y = dpass_cross_section(z,z2,np.maximum(ev_u,1.e3))
        yield z2, 10.*n*x*y*np.sqrt(np.minimum(1.,ev_u/1.e3))


def dpass_data(data,curves):
    base=np.zeros_like(data['bv'])
    shares=np.zeros_like(data['shares'])
    for tag,s in curves.items():
        mask=data['pair']==tag
        for i,(_,v) in enumerate(contributions(s,data['energy'][mask],True)):
            base[mask]+=v
            shares[mask,i]=v
    if not np.all(np.isfinite(base)) or (base<=0.).any():
        raise ValueError('DPASS training support')
    # Share the exact NN, objective, sampling and feature code with the BV model.
    return dict(data,bv=base,shares=shares/base[:,None])


def factor(z,v,x,weights,dp):
    h=predict_log(x.reshape(-1,x.shape[-1]),weights).reshape(x.shape[:-1])
    if dp:
        return np.exp(np.clip(h,-np.log(4.),np.log(4.)))
    return regularized_ratio(z,v,h)


def score(data,curves,mapping,by,dp):
    lab=np.array([fold_id(x) for x in data[by]])
    bare=data['bv'].copy()
    learned=np.zeros_like(bare)
    result=np.zeros_like(bare)
    direct=np.zeros(len(bare),bool)
    for k in range(5):
        test=lab==k
        train=(~test) & ~np.isin(data['publication'], np.unique(data['publication'][test]))
        if set(data[by][test]) & set(data[by][train]):
            raise ValueError('leakage')
        w=fit(data,train)
        corr=factor(data['z1'][test,None],data['energy'][test,None],data['x'][test],w,dp)
        learned[test]=bare[test]*(data['shares'][test]*corr).sum(1)
        result[test]=learned[test]
        print(by,dp,k,int(sum(train)),int(sum(test)),flush=True)
        if by=='pair':
            continue
        for tag in np.unique(data['pair'][test]):
            s=curves[tag]
            ts=[x for x in s.experiments if publication_id(x,mapping)
                and fold_id(publication_id(x,mapping))!=k]
            sub=training_curve(s,ts,mapping)
            if sub is None:
                continue
            mask=test & (data['pair']==tag)
            m=ATOMIC_MASS[s.projectile]
            e=data['energy'][mask]*m
            edges=np.ravel(sub.support_intervals)
            def on_table(x):
                return np.exp(np.interp(np.log(x),np.log(sub.energy_ev),np.log(sub.se_ev_a)))
            z=ELEMENTS[s.projectile]['z']
            parts=list(contributions(s,edges/m,dp))
            pri=sum(v for _,v in parts)
            adj=sum(v*factor(z,edges/m,features(z,t,edges/m),w,dp) for t,v in parts)
            direct[mask]=sub.covers(e)
            for a,edge in ((bare,pri),(result,adj)):
                y=anchor_residual(e,a[mask],sub.support_intervals,on_table(edges),edge)
                if edges[0]<=m*1e3:
                    y=np.where(e<edges[0],on_table(edges)[0]*np.sqrt(e/edges[0]),y)
                a[mask]=np.where(direct[mask],on_table(e),y)
    return dict(fold=lab,base=bare,hybrid=result,fit_only=learned,direct=direct)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    out=args.out
    out.mkdir(exist_ok=False,parents=True)
    raw=load_index()
    clean=reviewed(raw)
    data,curves,mapping=dataset(clean)
    other=dpass_data(data,curves)
    allrows=np.ones(len(data['energy']),bool)
    w=fit(other,allrows)
    np.savez_compressed(out/'dpass_residual.npz',schema=1,training_sha=DATA_SHA,
        dpass_sha=DPASS_SHA,excluded=sorted(QUARANTINE),
        **{tag+str(i):v for i,layer in enumerate(w) for tag,v in zip(('w','b'),layer)})
    summary={'training_count':int(sum(data['energy']>=E_MIN)),
             'quarantine':sorted(QUARANTINE),'no_nist':True}
    for by in ['publication','pair']:
        for dp,ds in [(True,other),(False,data)]:
            r=score(ds,curves,mapping,by,dp)
            key=by+('_dpass' if dp else '_bv')
            np.savez_compressed(out/(key+'.npz'),**r,**{k:v for k,v in ds.items() if k!='x'})
            masks={'all':allrows,'direct':r['direct'],'outside':~r['direct'],
                   'heavy':ds['z1']>2,'slow':ds['energy']<E_MIN,'compounds':ds['z2']==0,
                   'heavy_slow':(ds['z1']>2)&(ds['energy']<E_MIN)}
            summary[key]={name:stats(ds,r,mask) for name,mask in masks.items()}
            print(key,summary[key]['all'],flush=True)
            (out/'summary.json').write_text(json.dumps(summary,indent=2),'utf8')


if __name__=='__main__':
    main()
