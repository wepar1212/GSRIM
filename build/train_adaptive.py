"""Learn a continuous table of blend coefficients from cross-fitted expert errors."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.fit_adaptive_folds import (data_for_fit, name, masks, training_signature, unpack, pack)
from build.train_dpass import factor, contributions
from build.train_residual import ELEMENTS, ATOMIC_MASS, training_curve, publication_id, fold_id
from gsrim.adaptive_stopping import (Selector, KNOTS, fractions, mix, constrain_curve, DATA_SHA,
                                     DPASS_SHA, QUARANTINE)
from gsrim.residual_stopping import anchor_residual, features
from gsrim.stopping_materials import formula_fractions


def learn_weights(z1,z2,energy,pub,pair,observed,bv,dp):
    """Local robust regression in log stopping.

    For each element and speed, project the residual from the geometric
    midpoint onto log(DPASS/BV). A ridge penalty pulls unsupported bins
    towards a conservative low-speed BV or the equal geometric blend.
    """
    if np.any(z2<1) or np.any(z1<1) or np.any(z2>92) or np.any(z1>92):
        raise ValueError('elemental calibration only')
    if any(not np.all(np.isfinite(v)&(v>0)) for v in (energy,observed,bv,dp)):
        raise ValueError('Incomplete expert predictions')
    x=np.log10(energy)
    # Each reference/system gets one vote per half-decade, not per row.
    tags=[(a,b,int(k)) for a,b,k in zip(pub,pair,np.floor(2*x),strict=True)]
    from collections import Counter
    counts=Counter(tags)
    vote=np.array([1./counts[t] for t in tags])
    delta=np.log(dp/bv)
    err=np.log(observed/bv)-.5*delta
    robust=vote/np.sqrt(.06**2+err**2+.25*delta**2)
    grid=np.arange(1,93)
    def kernel(bandwidth,local):
        dist=np.subtract.outer(np.log(grid),np.log(grid))
        return (1.-local)*np.exp(-.5*(dist/bandwidth)**2)+local*np.eye(92)
    ion=kernel(.38,.60)
    # H and He are separate regimes. Never infer a heavy-ion decision from them.
    ion[:2]=np.eye(92)[:2]
    ion[2:,:2]=0.
    target=kernel(.45,.55)
    ids=(z1-1)*92+(z2-1)
    weights=[]
    for k in KNOTS:
        g=robust*np.exp(-.5*((x-k)/.32)**2)
        def smooth(q):
            table=np.bincount(ids,weights=q*g,minlength=92**2).reshape(92,92)
            return ion@table@target.T
        # In the sparsely sampled slow heavy-ion region, fade towards LS.
        t=np.clip((k-3.)/np.log10(25.),0.,1.)
        prior=np.where(grid[:,None]<=2,.5,.5*t*t*(3.-2.*t))
        ridge=.12
        w=.5+(smooth(err*delta)+ridge*(prior-.5))/(smooth(delta**2)+ridge)
        weights.append(np.clip(w,0.,1.))
    return np.stack(weights,axis=-1)


def load_fit(folder,by,excluded,data):
    train,_=masks(data,by,excluded)
    with np.load(folder/name(by,excluded),allow_pickle=False) as a:
        if str(a['training_signature'])!=training_signature(data,train):
            raise ValueError('Fold is not bound to the expected training rows')
        return unpack(a,'bv'),unpack(a,'dp')


def fitted(ds,mask,network,dp):
    # Always retain individual elemental contributions for compounds.
    f=factor(ds['z1'][mask,None],ds['energy'][mask,None],ds['x'][mask],network,dp)
    return ds['bv'][mask,None]*ds['shares'][mask]*f


def train_gate(data,other,folder,by,outer):
    train,labels=masks(data,by,outer)
    if by=='pair':
        _,labels=masks(data,'publication',())
    element=train & (data['z2']>0)
    b,d=np.full((2,len(train)),np.nan)
    for j in sorted(set(labels[element])):
        inner=element & (labels==j)
        excluded=(*outer,j)
        w,v=load_fit(folder,'cold' if by=='pair' else by,excluded,data)
        b[inner]=fitted(data,inner,w,False).sum(1)
        d[inner]=fitted(other,inner,v,True).sum(1)
    gate=learn_weights(*(data[k][element] for k in ('z1','z2','energy','publication','pair','obs')),
                       b[element],d[element])
    w,v=load_fit(folder,by,outer,data)
    return Selector(w,v,gate)


def at_nodes(s,energy,sel):
    """BV, DPASS and selected contributions at a curve's own nodes."""
    z1=ELEMENTS[s.projectile]['z']
    v=energy/ATOMIC_MASS[s.projectile]
    combined=np.zeros((4,len(v)))
    for (t,a),(q,b) in zip(contributions(s,v,False),contributions(s,v,True),strict=True):
        if q!=t:
            raise ValueError('Bragg order')
        x=features(z1,t,v)
        a=a*factor(z1,v,x,sel.bv,False)
        b=b*factor(z1,v,x,sel.dp,True)
        combined+=np.stack((a,b,np.sqrt(a*b),mix(a,b,fractions(sel.weight,z1,t,v))))
    return combined


def constrain(s,energy,base,full,shrink):
    lo,hi=s.support_intervals[0][0],s.support_intervals[-1][-1]
    edges=np.ravel(s.support_intervals)
    tab=constrain_curve(s,full)[0] if shrink else s.se_ev_a
    def interp(t,y):
        return np.exp(np.interp(np.log(t),np.log(s.energy_ev),np.log(y)))
    obs=interp(edges,tab)
    y=anchor_residual(energy,base,s.support_intervals,obs,interp(edges,full))
    if lo<=1.e3*ATOMIC_MASS[s.projectile]:
        y=np.where(energy<lo,obs[0]*np.sqrt(energy/lo),y)
    return np.where(s.covers(energy),interp(energy,tab),y)


KEYS=('bv','dpass','equal','routed','equal_constrained','adaptive')
def predict(data,other,curves,mapping,by,folder,save):
    lab=np.array([fold_id(x) for x in data[by]])
    direct=np.zeros(len(lab),bool)
    pred={k:np.zeros(len(lab)) for k in KEYS}
    species={k:[ELEMENTS[q]['z'] for q in formula_fractions(s.target)]
             for k,s in curves.items()}
    charges=np.array([species[k]+[1]*(4-len(species[k])) for k in data['pair']])
    for i in range(5):
        sel=train_gate(data,other,folder,by,(i,))
        test=lab==i
        b=fitted(data,test,sel.bv,False)
        d=fitted(other,test,sel.dp,True)
        active=(b>0)&(d>0)
        w=fractions(sel.weight,data['z1'][test,None],charges[test],data['energy'][test,None])
        routed=mix(np.where(active,b,1.),np.where(active,d,1.),w)
        for k,x in zip(KEYS[:4],(b,d,np.sqrt(b*d),np.where(active,routed,0.)),strict=True):
            pred[k][test]=x.sum(1)
        pred['equal_constrained'][test]=pred['equal'][test]
        pred['adaptive'][test]=pred['routed'][test]
        if by=='publication':
            for tag in np.unique(data['pair'][test]):
                s=curves[tag]
                exs=[ex for ex in s.experiments if publication_id(ex,mapping)
                     and fold_id(publication_id(ex,mapping))!=i]
                sub=training_curve(s,exs,mapping)
                if sub is None:
                    continue
                mask=test & (data['pair']==tag)
                energy=data['energy'][mask]*ATOMIC_MASS[s.projectile]
                direct[mask]=sub.covers(energy)
                table=at_nodes(sub,sub.energy_ev,sel)
                for k,idx in zip(KEYS,(0,1,2,3,2,3),strict=True):
                    pred[k][mask]=constrain(sub,energy,pred[k][mask],table[idx],k in KEYS[4:])
        print(by,i,'test',int(test.sum()),flush=True)
    if any(np.any(~np.isfinite(a)|(a<=0)) for a in pred.values()):
        raise ValueError('Incomplete evaluation')
    np.savez_compressed(save,**pred,fold=lab,direct=direct,
                        **{k:data[k] for k in ('publication','pair','obs','energy','z1','z2')})


def evaluate(path):
    with np.load(path,allow_pickle=False) as archive:
        a=dict(archive)
    return grouped_errors(a)


def grouped_errors(a,bootstraps=True):
    rng=np.random.default_rng(76231)
    masks_by_group={'all':np.ones(len(a['obs']),bool),'slow':a['energy']<1e3,
                    'middle':(a['energy']>=1e3)&(a['energy']<25e3),'fast':a['energy']>=25e3,
                    'direct':a['direct'],'outside':~a['direct'],'light':a['z1']<=2,
                    'heavy':a['z1']>2,'compound':a['z2']==0}
    result={}
    errors=np.stack([100*np.abs(a[t]/a['obs']-1.) for t in KEYS])
    for label,mask in masks_by_group.items():
        groups=defaultdict(list)
        for j in np.flatnonzero(mask):
            groups[a['publication'][j]].append(j)
        if not groups:
            continue
        macro=np.array([np.median(errors[:,idx],axis=1) for idx in groups.values()])
        row=dict(publications=len(groups),points=int(mask.sum()),pairs=len(set(a['pair'][mask])))
        for k,col in zip(KEYS,macro.T,strict=True):
            row[k]=dict(median=float(np.median(col)),p90=float(np.percentile(col,90)),
                        mean=float(np.mean(col)))
        if label=='all' and bootstraps:
            boot=macro[rng.integers(0,len(groups),size=(3000,len(groups)))]
            pct=np.percentile(boot,[50,90],axis=1)
            row['paired_ci95']={k:np.percentile(pct[:,:,-1]-pct[:,:,i],[2.5,97.5],axis=1).T.tolist()
                                 for i,k in enumerate(KEYS[:-1])}
        result[label]=row
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--folds',type=Path,required=True)
    ap.add_argument('--task',choices=['installable','publication','pair'],required=True)
    args=ap.parse_args()
    data,other,curves,mapping=data_for_fit()
    args.out.mkdir(exist_ok=True,parents=True)
    if args.task=='installable':
        # Never include validation results or simulation reference data in the artifact.
        sel=train_gate(data,other,args.folds,'publication',())
        file=args.out/'adaptive_solid.npz'
        np.savez_compressed(file,schema=1,knots=KNOTS,training_sha=DATA_SHA,
                            dpass_sha=DPASS_SHA,excluded=sorted(QUARANTINE),weight=sel.weight,
                            **pack(sel.bv,'bv'),**pack(sel.dp,'dp'))
        print(file,hashlib.sha256(file.read_bytes()).hexdigest(),flush=True)
        return
    save=args.out/(args.task+'.npz')
    predict(data,other,curves,mapping,args.task,args.folds,save)
    summary=evaluate(save)
    (args.out/(args.task+'.json')).write_text(json.dumps(summary,indent=2,allow_nan=False),'utf8')
    for k in KEYS:
        print(k,summary['all'][k])


if __name__=='__main__':
    main()
