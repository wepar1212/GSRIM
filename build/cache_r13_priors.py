"""Cache strictly held-out selectors to run the real table lookup in each fold."""
import argparse
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.train_adaptive import train_gate, data_for_fit, masks, pack, training_signature
from build.fit_chemistry_groups import canonical_pairs


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--folds',type=Path,required=True)
    args=ap.parse_args()
    folder=args.out/'selectors'
    folder.mkdir(exist_ok=True,parents=True)
    ds,other,curves,_=data_for_fit()
    canonical=canonical_pairs(curves)
    for label in ('publication','pair','composition'):
        by='publication' if label=='publication' else 'pair'
        orig=args.folds if label!='composition' else args.out/'chemistry'
        if label=='composition':
            new=np.array([canonical[k] for k in ds['pair']])
            ds,other=dict(ds,pair=new),dict(other,pair=new)
        for i in range(5):
            path=folder/f'{label}-{i}.npz'
            train,groups=masks(ds,by,(i,))
            signature=training_signature(ds,train)
            if path.exists():
                with np.load(path,allow_pickle=False) as f:
                    if str(f['signature'])!=signature:
                        raise ValueError(path)
                continue
            model=train_gate(ds,other,orig,by,(i,))
            tmp=path.with_suffix('.tmp.npz')
            np.savez_compressed(tmp,train=train,test=groups==i,signature=signature,weight=model.weight,
                                **pack(model.bv,'bv'),**pack(model.dp,'dp'))
            tmp.replace(path)
            print(label,i,int(train.sum()),flush=True)


if __name__=='__main__':
    main()
