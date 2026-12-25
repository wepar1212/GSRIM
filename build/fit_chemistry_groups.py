"""Stress-test cold start with stoichiometric equivalents in the same fold."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.fit_adaptive_folds import data_for_fit,training_signature,pack,masks,name,fit
from build.train_adaptive import train_gate,fitted,fractions,mix,ELEMENTS,formula_fractions
from build.report_precision_r10 import save,require


def canonical_pairs(curves):
    members=defaultdict(list)
    for key,series in curves.items():
        fractions=formula_fractions(series.target)
        formula=tuple(sorted((s,round(f,12)) for s,f in fractions.items() if f>0.))
        members[series.projectile,formula].append(key)
    return {k:min(group) for group in members.values() for k in group}


def fit_weights(folder,ds,other,by,held):
    path=folder/name(by,held)
    train,_=masks(ds,by,held)
    digest=training_signature(ds,train)
    if path.exists():
        with np.load(path,allow_pickle=False) as d:
            require(str(d['training_signature'])==digest,path)
        return
    w=fit(ds,train,threads=3,cuda_graph=True)
    v=fit(other,train,threads=3,cuda_graph=True)
    tmp=path.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,training_signature=digest,cuda_graph=1,**pack(w,'bv'),**pack(v,'dp'))
    tmp.replace(path)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    folder=ap.parse_args().out
    folder.mkdir(parents=True,exist_ok=True)
    ds,other,curves,_=data_for_fit()
    canonical=canonical_pairs(curves)
    raw=ds['pair']
    pair=np.array([canonical[k] for k in raw])
    species={k:[ELEMENTS[q]['z'] for q in formula_fractions(s.target)] for k,s in curves.items()}
    charges=np.array([species[k]+[1]*(4-len(species[k])) for k in raw])
    group=dict(ds,pair=pair)
    other=dict(other,pair=pair)
    rows=[]
    for i in range(5):
        legacy,y=masks(ds,'pair',(i,))
        duplicates=(y==i)&np.isin(pair,np.unique(pair[legacy]))
        train,label=masks(group,'pair',(i,))
        test=label==i
        require(not np.any(np.isin(pair[test],pair[train])) and
                not np.any(np.isin(ds['publication'][test],ds['publication'][train])),'group leakage')
        rows.append(dict(fold=i,test=int(test.sum()),training=int(train.sum()),
                     old_alias_overlap=int(duplicates.sum()),new_alias_overlap=0,
                     alias_pairs=sorted(set(raw[duplicates]))))
        fit_weights(folder,group,other,'pair',(i,))
        for j in range(5):
            fit_weights(folder,group,other,'cold',(i,j))
        sel=train_gate(group,other,folder,'pair',(i,))
        all_rows=np.ones(len(raw),bool)
        b=fitted(group,all_rows,sel.bv,False)
        d=fitted(other,all_rows,sel.dp,True)
        active=(b>0)&(d>0)
        w=fractions(sel.weight,ds['z1'][:,None],charges,ds['energy'][:,None])
        y=mix(np.where(active,b,1.),np.where(active,d,1.),w)
        prior=np.where(active,y,0.).sum(1)
        np.savez_compressed(folder/f'composition-{i}.npz',train=train,test=test,prior=prior,
                            pair=pair,original=raw)
        print(rows[-1],flush=True)
    save(folder/'folds.json',dict(folds=rows,aliases={k:v for k,v in canonical.items() if k!=v}))


if __name__=='__main__':
    main()
