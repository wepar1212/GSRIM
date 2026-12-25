"""Train composition and velocity corrections on the frozen development folds."""
import argparse
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.train_adaptive import (data_for_fit, train_gate, masks, ELEMENTS, formula_fractions,
    fitted, fractions, mix, ATOMIC_MASS, publication_id, training_curve, fold_id, at_nodes)
from gsrim.adaptive_stopping import load_selector, MODEL_SHA
from gsrim.residual_stopping import DATA_SHA, anchor_residual


def prepare(folder,out):
    """Rebuild R11 priors without ever looking up a held-out experimental curve."""
    data,other,curves,mapping=data_for_fit()
    species={k:[ELEMENTS[q]['z'] for q in formula_fractions(s.target)] for k,s in curves.items()}
    charges=np.array([species[k]+[1]*(4-len(species[k])) for k in data['pair']])
    for by in ('publication','pair','full'):
        for i in (range(5) if by!='full' else [-1]):
            if i<0:
                sel=load_selector()
                train=np.ones(len(charges),bool)
                test=~train
            else:
                train,lab=masks(data,by,(i,))
                test=lab==i
                sel=train_gate(data,other,folder,by,(i,))
            all_rows=np.ones(len(train),bool)
            b=fitted(data,all_rows,sel.bv,False)
            d=fitted(other,all_rows,sel.dp,True)
            active=(b>0)&(d>0)
            w=fractions(sel.weight,data['z1'][:,None],charges,data['energy'][:,None])
            routed=mix(np.where(active,b,1.),np.where(active,d,1.),w)
            prior=np.where(active,routed,0.).sum(axis=1)
            nodes={}
            if by=='publication':
                for tag in np.unique(data['pair'][test]):
                    s=curves[tag]
                    sub=training_curve(s,[ex for ex in s.experiments if publication_id(ex,mapping)
                       and fold_id(publication_id(ex,mapping))!=i],mapping)
                    if sub is not None:
                        nodes[tag]=at_nodes(sub,sub.energy_ev,sel)[-1]
            np.savez_compressed(out/f'{by}-{i}.npz',prior=prior,train=train,test=test,**nodes)
            print('Priors',by,i,flush=True)


def bank_for(data,sel,targets,ids):
    """One vote per publication, pair and quarter-decade, smoothed in speed."""
    from gsrim.response_stopping import KNOTS
    train=sel['train'] & (data['energy']<1e6)
    rows=np.flatnonzero(train)
    x=np.log10(data['energy'])
    err=np.log(data['obs']/sel['prior'])
    votes={}
    for j in rows:
        key=(ids[j],data['publication'][j],int(np.floor(4*x[j])))
        votes.setdefault(key,[]).append(j)
    y=np.array([np.median(err[idx]) for idx in votes.values()])
    xx=np.array([np.mean(x[idx]) for idx in votes.values()])
    key=np.array([k[0] for k in votes])
    # Robust loss. Keep the larger coherent suppressions in the slow regime.
    limit=np.where(xx<3.,1.25,.45)
    r=np.minimum(1.,(limit/np.maximum(1e-6,np.abs(y)))**3)
    g=r[:,None]*np.exp(-.5*((xx[:,None]-KNOTS)/.23)**2)
    weight=np.zeros((len(targets),len(KNOTS)))
    sums=np.zeros_like(weight)
    np.add.at(weight,key,g)
    np.add.at(sums,key,g*np.clip(y,-1.6,1.)[:,None])
    has=weight.max(axis=1)>1e-9
    return targets[has],weight[has],sums[has]


def fit(out,baseline):
    from gsrim.response_stopping import (KNOTS, corrected_index, descriptor, estimate, interpolate,
                                         robust_curve)
    from gsrim.merged_stopping import reviewed
    from build.train_residual import dataset, load_index
    from build.train_adaptive import constrain
    data,curves,mapping=dataset(corrected_index(reviewed(load_index())))
    tags,ids=np.unique(data['pair'],return_inverse=True)
    targets=np.stack([descriptor(ELEMENTS[curves[t].projectile]['z'],
             [(ELEMENTS[q]['z'],f) for q,f in formula_fractions(curves[t].target).items()])
             for t in tags])
    for by in ('full','publication','pair'):
        if by!='full':
            old=dict(np.load(baseline/(by+'.npz'),allow_pickle=False))
            for k in ('publication','pair','energy','z1','z2'):
                np.testing.assert_array_equal(old[k],data[k])
            changed=data['obs']!=old['obs']
            assert changed.sum()==21 and set(old['pair'][changed])=={'H/GaN'}
            y=np.full((3,len(ids)),np.nan)
        for i in (range(5) if by!='full' else [-1]):
            with np.load(out/f'{by}-{i}.npz',allow_pickle=False) as f:
                a=dict(f)
            bank=bank_for(data,a,targets,ids)
            if i<0:
                np.savez_compressed(out/'solid_response.npz',src=bank[0],weight=bank[1],sums=bank[2],
                                    data_sha=DATA_SHA,parent=MODEL_SHA,knots=KNOTS)
                continue
            test=a['test']
            train,lab=masks(data,by,(i,))
            np.testing.assert_array_equal(train,a['train'])
            np.testing.assert_array_equal(test,lab==i)
            np.testing.assert_array_equal(test,old['fold']==i)
            coef=estimate(targets,bank)
            for j in np.unique(ids[test]):
                mask=test & (ids==j)
                v=data['energy'][mask]
                tag=tags[j]
                prior=a['prior'][mask]
                base=prior*interpolate(v,coef[j])
                y[:,mask]=[prior,prior,base]
                if tag not in a:
                    continue
                s=curves[tag]
                sub=training_curve(s,[ex for ex in s.experiments if publication_id(ex,mapping)
                       and fold_id(publication_id(ex,mapping))!=i],mapping)
                m=ATOMIC_MASS[s.projectile]
                nodes=a[tag]
                y[0,mask]=constrain(sub,v*m,prior,nodes,True)
                full=nodes*interpolate(sub.energy_ev/m,coef[j])
                from dataclasses import replace
                robust=replace(sub,se_ev_a=robust_curve(sub,full)[0])
                guarded=replace(sub,se_ev_a=robust_curve(sub,nodes)[0])
                y[1,mask]=constrain(guarded,v*m,prior,nodes,False)
                pred=constrain(robust,v*m,base,full,False)
                lo=sub.energy_ev[0]/m
                if lo<=1000.:
                    below=v<lo
                    pred[below]*=interpolate(v[below],coef[j])/interpolate(lo,coef[j])
                y[2,mask]=pred
            print(by,i,'test',test.sum(),flush=True)
        if by!='full':
            if not np.all(np.isfinite(y)&(y>0)):
                raise ValueError('Incomplete predictions')
            clean=data['pair']!='H/GaN'
            np.testing.assert_allclose(y[0,clean],old['adaptive'][clean],rtol=2e-10)
            np.savez_compressed(out/(by+'.npz'),**old,corrected=data['obs'],fixed=y[0],
                                guarded=y[1],response=y[2],
                                selected=np.where((data['z1']>2)&(data['z2']>0),old['adaptive'],y[2]))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--folds',type=Path)
    ap.add_argument('--baseline',type=Path)
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    if args.folds:
        prepare(args.folds,args.out)
    if args.baseline:
        fit(args.out,args.baseline)
