"""Nested group splits for the adaptive stopping gate. Training only, no SRIM or NIST."""
import argparse
import hashlib
from itertools import combinations
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build.train_residual import dataset, fit, fold_id, load_index, E_MIN
from build.train_dpass import dpass_data
from gsrim.merged_stopping import reviewed
from gsrim.residual_stopping import DATA_SHA
from gsrim.pair_physics import DPASS_SHA


def data_for_fit():
    data,curves,mapping=dataset(reviewed(load_index()))
    other=dpass_data(data,curves)
    return data,other,curves,mapping


def masks(data,by,excluded):
    if by=='cold':
        outer,inner=excluded
        train,_=masks(data,'pair',(outer,))
        remain,labels=masks(data,'publication',(inner,))
        return train & remain,labels
    group=data[by]
    folds=np.fromiter((fold_id(t) for t in group),int)
    excluded_rows=np.isin(folds,excluded)
    pub=data['publication']
    # For cold-start folds also exclude *all* rows from a publication that
    # measured a held-out pair. This includes both inner and outer holdouts.
    train=~np.isin(pub,np.unique(pub[excluded_rows]))
    if np.any(train & excluded_rows) or set(group[train]) & set(group[excluded_rows]):
        raise ValueError('Overlapping group split')
    return train,folds


def name(by,excluded):
    ids=excluded if by=='cold' else sorted(excluded)
    return by+'-'+(''.join(str(t) for t in ids) or 'full')+'.npz'


def training_signature(data,train):
    h=hashlib.sha256()
    h.update(DATA_SHA.encode())
    h.update(DPASS_SHA.encode())
    for key in ['publication','pair','obs','energy']:
        h.update(np.ascontiguousarray(data[key][train]).tobytes())
    return h.hexdigest()


def unpack(weights,prefix):
    return [(weights[prefix+'w'+str(i)].astype(float),weights[prefix+'b'+str(i)].astype(float))
            for i in range(4)]


def pack(weights,prefix):
    return {prefix+tag+str(i):v for i,layer in enumerate(weights)
            for tag,v in zip(('w','b'),layer)}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--by',choices=['pair','publication','cold'],required=True)
    ap.add_argument('--threads',type=int,default=1)
    ap.add_argument('--cuda-graph',action='store_true')
    args=ap.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    data,other,_,_=data_for_fit()
    tasks=[(i,) for i in range(5)]+list(combinations(range(5),2))
    if args.by=='publication':
        tasks.insert(0,())
    if args.by=='cold':
        tasks=[(i,j) for i in range(5) for j in range(5)]
    if args.by=='pair':
        tasks=[(j,) for j in range(5)]
    for held in tasks:
        path=args.out/name(args.by,held)
        train,_=masks(data,args.by,held)
        digest=training_signature(data,train)
        if path.exists():
            with np.load(path,allow_pickle=False) as cached:
                if str(cached['training_signature'])!=digest:
                    raise ValueError('Stale fold '+str(path))
            continue
        wb=fit(data,train,threads=args.threads,cuda_graph=args.cuda_graph)
        wd=fit(other,train,threads=args.threads,cuda_graph=args.cuda_graph)
        tmp=path.with_suffix('.tmp.npz')
        np.savez_compressed(tmp,training_signature=digest,cuda_graph=int(args.cuda_graph),**pack(wb,'bv'),**pack(wd,'dp'))
        tmp.replace(path)
        print(args.by,held,'train',int((train & (data['energy']>=E_MIN)).sum()),flush=True)


if __name__=='__main__':
    main()
