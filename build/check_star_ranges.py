"""Compare stopped depths with STAR projected ranges. Neither CSDA nor independent data."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.validation import project_for_target, RangeTarget
from gsrim.simulation import Simulation, ENGINE_REVISION
from gsrim.nist_stopping import load_projected_range_tables, material_phase
from gsrim.compounds import ELEMENTS
from gsrim.iaea_stopping import ELEMENT_DENSITY


def targets():
    density={**ELEMENT_DENSITY,'Be':1.848,'Gd':7.9,'C':2.}
    for (ion,target),table in sorted(load_projected_range_tables().items()):
        if target not in ELEMENTS or material_phase(target)!='solid':
            continue
        rho=density[target]
        for kev in (10,100,1000):
            indices=np.flatnonzero(table['energy_ev']==kev*1000.)
            if len(indices)!=1:
                raise ValueError((ion,target,kev))
            rp=table['projected_g_cm2'][indices[0]]*1e7/rho
            mass={'H':1.007276466621,'He':4.001506179127}[ion]
            yield RangeTarget(ion,ELEMENTS[ion]['z'],mass,target,ELEMENTS[target]['z'],
                ELEMENTS[target]['mass_u'],rho,kev,rp,table['source_file'],source_sha256=table['source_sha256'])


def run(t,arm,out,n):
    p=project_for_target(t,ions=n)
    p['run'].update(cutoff_ev=1.,max_events=500000,seed=41421)
    if arm=='candidate':
        p['physics'].update(stopping='solid-fit',transport='condensed-bohr',flight='stratified')
    name=f'{arm}-{t.ion_symbol}-{t.target_symbol}-{t.energy_kev}'
    sim=Simulation(p,checkpoint_path=out/(name+'.npz'))
    sim.start()
    sim.thread.join()
    if sim.status!='completed' or sim.completed!=n:
        raise RuntimeError((name,sim.status,sim.error))
    r=np.concatenate(sim.records)
    err=np.abs(r[:,4:10].sum(axis=1)/(1000*t.energy_kev)-1.)
    if (not np.isfinite(r).all() or max(err)>1.e-8 or r[:,[9,16]].any() or
            not sim.se_sources[0].startswith(t.ion_symbol+'/L1:NIST:')):
        raise ValueError(name)
    kept=r[r[:,0]==0,3]/10.
    if len(kept)<1000:
        raise ValueError('Too few retained histories')
    return dict(source=sim.se_sources[0],signature=sim.stopping_signature,project=p,
                stopped=len(kept),back=int(sum(r[:,0]==1)),transmitted=int(sum(r[:,0]==2)),
                mean_nm=float(kept.mean()),se_nm=float(kept.std(ddof=1)/np.sqrt(len(kept))),
                mean_difference_pct=float(100*(kept.mean()/t.projected_range_nm-1.)),
                max_relative_error=float(max(err)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    ap.add_argument('--ions',type=int,default=4096)
    args=ap.parse_args()
    out=args.output
    out.mkdir(parents=True,exist_ok=False)
    results=[]
    for t in targets():
        item=dict(reference=vars(t))
        for arm in ('default','candidate'):
            item[arm]=run(t,arm,out,args.ions)
        results.append(item)
        (out/'summary.json').write_text(json.dumps(dict(engine=ENGINE_REVISION,rows=results),
                                        indent=2,allow_nan=False),'utf8')
        if len(results)%12==0:
            print(len(results),flush=True)
    print('Paired STAR model cases',len(results),flush=True)


if __name__=='__main__':
    main()
