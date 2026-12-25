"""New-seed sensitivity checks on three light-ion cases in the returned comparison set."""
import argparse
import copy
from pathlib import Path
import json
import sys
import numpy as np
from scipy.stats import t

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.analyze_r14 import load, save
from build.replay_r14 import require, run_one
from gsrim.simulation import Simulation


def main(base):
    out=base/'repeat-light'
    out.mkdir()
    seeds=list(range(142001,142009))
    variants={'E05':[dict(stopping='solid-local'),dict(stopping='auto')],
              'G01':[dict(transport='condensed-bohr'),dict(transport='condensed')],
              'G02':[dict(transport='condensed-bohr'),dict(transport='condensed')]}
    (out/'plan.json').write_text(json.dumps(dict(seeds=seeds,variants=variants,
        metrics=['reflected percent and reflected >=250 eV per incident for E05',
                 'transmitted energy width for G01 and G02']),indent=2),encoding='utf8')
    rows=[]
    res={}
    for key,options in variants.items():
        back=key=='E05'
        ref=Simulation.load_checkpoint(base/f'replay/on/trim-first/{key}.npz')
        def metrics(r,g):
            m=r[:,0]==(1 if back else 2)
            e=g[m,1]
            if back:
                return dict(reflected_pct=100*m.mean(),above250_pct=100*(e>=250.).sum()/len(g),
                            implant_mean_nm=r[r[:,0]==0,3].mean()*.1)
            return dict(exit_sd_keV=e.std(ddof=1)*.001,exit_mean_keV=e.mean()*.001)
        res[key]={}
        for choice in options:
            label=next(iter(choice.values()))
            files=[]
            for seed in seeds:
                p=copy.deepcopy(ref.project)
                p['physics'].update(choice)
                p['run']['seed']=seed
                path=out/f'{key}-{seed}-{label}.npz'
                files.append(path)
                run_one(p,path)
                sim,r,g=load([path])
                require(sim.project==p,'input changed')
                rows.append(dict(case=key,option=label,seed=seed,**metrics(r,g)))
            sim,r,g=load(files)
            res[key][label]=metrics(r,g)
            print(key,label,res[key][label],flush=True)
        for metric in metrics(r,g):
            d=np.array([row[metric] for row in rows if row['case']==key]).reshape(2,-1)
            delta=d[0]-d[1]
            h=t.ppf(.975,len(seeds)-1)*delta.std(ddof=1)/np.sqrt(len(seeds))
            res[key][metric+'_paired_first_minus_second']=dict(mean=delta.mean(),lower=delta.mean()-h,
                                                               upper=delta.mean()+h)
    e=np.array([10.,50.,100.,200.,300.,500.,750.,1000.])
    curves=[]
    for label in ('solid-local','auto'):
        s=Simulation.load_checkpoint(out/f'E05-{seeds[0]}-{label}.npz')
        s._prepare_arrays(np)
        grid=s.device_se_E
        stop=s.device_se_G[0,0]
        for x in e:
            i=np.searchsorted(grid,x)-1
            curves.append(dict(stopping=label,energy_eV=x,
                               electronic_eV_per_a=np.exp(np.interp(np.log(x),np.log(grid),np.log(stop))),
                               left_eV=grid[i],right_eV=grid[i+1],source=s.se_sources[0]))
    save(out/'curves.csv',curves)
    keys=list(dict.fromkeys(k for row in rows for k in row))
    save(out/'seeds.csv',[{k:row.get(k) for k in keys} for row in rows])
    (out/'summary.json').write_text(json.dumps(res,allow_nan=False,indent=2),encoding='utf8')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path)
    main(ap.parse_args().base)
