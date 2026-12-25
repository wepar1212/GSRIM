"""Re-create the R11 physics fingerprint and validate each archived history."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.simulation import Simulation
from build.report_precision_r10 import csv_in,save,require
from build.check_element_matrix import fixture

FOLDERS={**{a+'trim-'+name:34 for a in ('','joint-') for name in ('first','second')},
         **{a+'n15-'+name:50 for a in ('','joint-') for name in ('first','second')
            if a+name!='joint-first'},
         **{a+'impl':7 for a in ('','joint-','refined-')},
         **{a+'helium':1 for a in ('','joint-','refined-')},
         'joint-n15-replay':50,'refined-n15':50}


class Ready(Exception):
    pass


class Fingerprint(Simulation):
    def _accept_stopping_data(self, signature, provenance):
        # The fingerprint includes the full stopping, integrated range and
        # moment arrays. Stop before device allocation and any transport.
        self.checked=signature
        raise Ready()


def fingerprint(p,folder):
    s=Fingerprint(p,checkpoint_path=folder/'unused.npz')
    try:
        s._prepare_arrays(np)
    except Ready:
        return s.checked
    raise RuntimeError('Cannot check input signature')


def check(path):
    with np.load(path,allow_pickle=False) as f:
        p=json.loads(str(f['project']))
        digest=str(f['stopping_signature'])
        require(fingerprint(p,path.parent)==digest,('stopping mismatch',path))
        n=p['run']['ions']
        a=f['records']
        require(a.shape==(n,24) and np.isfinite(a).all() and not a[:,[9,16,23]].any() and
            np.isin(a[:,0],[0,1,2]).all() and np.array_equal(a[:,18],np.arange(n)) and
            np.max(abs(a[:,4:10].sum(1)/(p['ion']['energy_kev']*1000.)-1.))<=1.e-8,path)
    return dict(signature=digest,histories=n,records_sha256=hashlib.sha256(a.tobytes()).hexdigest())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--partial',action='store_true')
    args=ap.parse_args()
    out=args.out
    # The boundary fix only affects tables with support. Rebuild every
    # relevant matrix input, including recoil species and tables above 25 MeV/u.
    support=json.loads((out/'selector.json').read_text('utf8'))['support']
    samples={}
    for name,scat in [('matrix-final','table'),('joint-matrix-final','adaptive')]:
        count=0
        for r in csv_in(out/name/'matrix.csv'):
            ion,t=r['ion'],r['target']
            if ion+'/'+t not in support and t+'/'+t not in support:
                continue
            p=fixture(ion,t)
            p['physics'].update(stopping='solid-adaptive',scattering=scat)
            require(fingerprint(p,out)==r['signature'],(name,ion,t))
            count+=1
        samples[name]=count
        print(name,count,flush=True)
    result={}
    for name,count in sorted(FOLDERS.items(),key=lambda item:item[0].startswith('joint-trim')):
        files=sorted((out/name).glob('*.npz'))
        if args.partial and len(files)!=count:
            continue
        require(len(files)==count,name)
        for path in files:
            result[path.relative_to(out).as_posix()]=check(path)
        print(name,len(files),flush=True)
    # Check the first-run pilots after the cache guard correction.
    for key,r in result.items():
        if key.startswith('joint-n15-replay/'):
            with np.load(out/key.replace('replay','first'),allow_pickle=False) as pilot:
                require(hashlib.sha256(pilot['records'].tobytes()).hexdigest()==r['records_sha256'],key)
    result['cli-smoke.npz']=check(out/'cli-smoke.npz')
    key='verified-inputs'+('-partial' if args.partial else '')+'.json'
    save(out/key,dict(histories=sum(r['histories'] for r in result.values()),
                      runs=result,matrix_inputs=samples))
    print(len(result),'inputs OK',flush=True)


if __name__=='__main__':
    main()
