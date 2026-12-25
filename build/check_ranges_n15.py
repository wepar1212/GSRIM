"""15N ranges. No fitting, no TRIM column. Run in a new directory."""
import argparse
import copy
import csv
import json
from pathlib import Path
import sys

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gsrim.project import DEFAULT
from gsrim.compounds import species_from_element
from gsrim.simulation import Simulation, ENGINE_REVISION
from gsrim.iaea_stopping import ELEMENT_DENSITY

# Luomajärvi et al., Phys Rev B 18, 4657 (1978). Experimental Rp in angstroms
# via Hayes Table 5.11, printed p.64. Column order 20,40,60,80,100 keV.
# Polycrystals. Normal incidence and bulk density are modelling assumptions.
N15 = {
    'Al': (537,1037,1481,1963,2333), 'Mo': (333,520,725,922,1127),
    'Ti': (390,733,1044,1378,1667), 'Ag': (371,600,800,1000,1171),
    'Ni': (281,506,685,921,1101), 'Ta': (289,482,675,837,1000),
    'Cu': (324,569,792,982,1161), 'W': (290,472,663,803,938),
    'Zn': (322,644,938,1246,1541), 'Au': (306,497,674,865,1052)
}


def project(target, kev, args):
    p = copy.deepcopy(DEFAULT)
    p.update(name=f'15N on {target} at {kev} keV')
    p['ion'].update(symbol='N', z=7, mass_u=15.0001089, energy_kev=kev, angle_deg=0.)
    p['layers'] = [dict(name=target, thickness_a=50000., density_g_cm3=ELEMENT_DENSITY[target],
                        phase='solid', species=[species_from_element(target)])]
    p['run'].update(ions=args.ions, seed=args.seed, mode='ions', cutoff_ev=1.,
                    impact_scale=1., batch_size=min(args.ions,10000), max_events=500000)
    p['physics'].update(stopping=args.model, scattering=args.scattering,
                        flight='stratified', transport=args.transport, stopping_grid_nodes=320)
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out', type=Path)
    ap.add_argument('--ions', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=41421)
    ap.add_argument('--model', default='solid-fit')
    ap.add_argument('--scattering', default='table')
    ap.add_argument('--refine-stopping',action='store_true')
    ap.add_argument('--transport', default='condensed-bohr')
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False,parents=True)
    rows = []
    with (args.out/'ranges.csv').open('w', newline='', encoding='utf8') as f:
        for t, group in N15.items():
            for e, exp in zip(range(20,101,20),group):
                p = project(t,e,args)
                if args.refine_stopping:
                    p['physics']['refine_stopping']=True
                sim = Simulation(p,checkpoint_path=args.out/f'{t}-{e}.npz')
                sim._run()
                if sim.status!='completed' or sim.completed!=args.ions:
                    raise RuntimeError((t,e,sim.error))
                r = np.concatenate(sim.records)
                balance = np.max(np.abs(r[:,4:10].sum(1)/(1000.*e)-1.))
                x = r[r[:,0]==0,3]
                if not np.isfinite(r).all() or r[:,[9,16]].any() or balance>1e-8 or len(x)<1000:
                    raise ArithmeticError((t,e,balance,len(x)))
                row = dict(target=t, kev=e, measured_a=exp, simulated_a=x.mean(),
                           error_pct=100*(x.mean()/exp-1.), se_a=x.std(ddof=1)/np.sqrt(len(x)),
                           stopped=len(x),back=int(sum(r[:,0]==1)),transmitted=int(sum(r[:,0]==2)),
                           max_balance=balance,source=sim.se_sources[0],signature=sim.stopping_signature)
                if not rows:
                    writer = csv.DictWriter(f,fieldnames=list(row))
                    writer.writeheader()
                rows.append(row)
                writer.writerow(row)
            f.flush()
            print(t,round(np.median([abs(r['error_pct']) for r in rows[-5:]]),3),flush=True)
    def stats(rs):
        a = np.abs([r['error_pct'] for r in rs])
        return dict(median=float(np.median(a)),p90=float(np.percentile(a,90)),maximum=float(max(a)))
    summary = dict(revision=ENGINE_REVISION,doi='10.1103/PhysRevB.18.4657', sample_count=len(rows),
                   project_example=p,conditions='polycrystal measured, amorphous model; assumed normal incidence',
                   all=stats(rows),by_target={t:stats([r for r in rows if r['target']==t]) for t in N15},
                   by_kev={str(e):stats([r for r in rows if r['kev']==e]) for e in range(20,101,20)},
                   max_balance=max(r['max_balance'] for r in rows))
    print(summary['all'])
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2),'utf8')


if __name__=='__main__':
    main()
