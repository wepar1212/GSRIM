"""Evaluate existing R13 switches only. No refitting, rankings or changes to the defaults."""
import argparse
import copy
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.replay_r14 import require, run_one
from build.analyze_r14 import load, save
from gsrim.diagnostics import beam_coordinates
from gsrim.simulation import Simulation


def main(base):
    out=base/'controls'
    out.mkdir()
    rows=[]
    for key in ('E05','G02','G01'):
        back=key=='E05'
        maskcode=1 if back else 2
        for series in ('trim-first','trim-second'):
            src=base/f'replay/on/{series}/{key}.npz'
            ref=Simulation.load_checkpoint(src)
            # The light optical branch uses condensed-bohr with updated boundary handling.
            # First check whether that boundary handling changes the measured observables.
            modes={'baseline':{},'old_boundary':dict(transport='condensed-bohr'),
                   'mean_loss_old_boundary':dict(transport='condensed'),
                   'poisson':dict(flight='poisson')}
            if back:
                modes['auto_stopping']=dict(stopping='auto')
            for label,changes in modes.items():
                dest=src
                p=copy.deepcopy(ref.project)
                seed=p['run']['seed']
                if changes:
                    p['physics'].update(changes)
                    dest=out/f'{key}-{seed}-{label}.npz'
                    run_one(p,dest)
                sim,r,g=load([dest])
                require(sim.project==p,'changed project')
                ab=ref.records[0]
                changed=int(np.sum(np.any(r!=ab,axis=1)))
                m=r[:,0]==maskcode
                a=beam_coordinates(g[m],p['ion']['angle_deg'],reverse=back)[0]
                e=g[m,1]
                same_ids=np.array_equal(ab[:,0],r[:,0])
                delta=float(np.max(np.abs(ref.primary_records()[m,1:5]-g[m,1:5]))) if same_ids else None
                rows.append(dict(case=key,seed=seed,control=label,ions=len(r),exits=len(e),
                                 same_outcomes=same_ids,max_exit_change_if_same=delta,
                                 changed_records=changed,mean_eV=e.mean(),sd_eV=e.std(ddof=1),
                                 inside10deg_n=int(sum(a<=10)),inside10deg_sd_eV=e[a<=10].std(ddof=1),
                                 above250eV_n=int(sum(e>=250.)) if back else None,
                                 implanted_mean_nm=r[r[:,0]==0,3].mean()*.1 if back else None,
                                 source=sim.se_sources[0]))
                print(key,seed,label,len(e),round(e.std(ddof=1),2),changed,flush=True)
    save(out/'results.csv',rows)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('base',type=Path)
    main(ap.parse_args().base)
