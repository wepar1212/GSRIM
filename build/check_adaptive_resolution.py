"""Evaluate interpolation of the deployed stopping law on independent energy probes."""
import argparse
import csv
import json
from multiprocessing import get_context
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.check_element_matrix import SYMBOLS, fixture, validate, se_for_pair, build_tau
from gsrim.grid_refinement import refine
from gsrim.se_tables import default_energy_grid
from gsrim.adaptive_stopping import MODEL_SHA

PROBES=4096


def check_pair(ion,t):
    p=fixture(ion,t)
    mass=p['ion']['mass_u']
    layer=validate(p)[1].layers[0]
    sp=layer.species[0]
    def f(grid,knots=None):
        return se_for_pair(ion,p['ion']['z'],mass,[(t,sp.z,sp.mass_u,1.)],
            layer.number_density_a3,layer.density_g_cm3,grid,'solid-adaptive',
            target_name=t,refinement_knots=knots)[0]
    top=25.e6*mass
    base=default_energy_grid(1.,top*5.,320)
    grid,meta=refine(base,[f],top)
    if (len(grid)>8192 or not np.isin(base,grid).all() or not np.all(np.diff(grid)>0)):
        raise ArithmeticError((ion,t,'lost base nodes'))
    # Use a shifted log grid chosen independently of every midpoint and knot.
    probe=np.exp((np.arange(PROBES)+.3819660112501051)/PROBES*np.log(top))
    truth=f(probe)
    # Also exercise the closest representable energies on either side of
    # every supported edge, including those falling between shifted probes.
    raw=[]
    _,_,prov=se_for_pair(ion,p['ion']['z'],mass,[(t,sp.z,sp.mass_u,1.)],
            layer.number_density_a3,layer.density_g_cm3,base,'solid-adaptive',
            target_name=t,return_metadata=True,refinement_knots=raw)
    edges=np.ravel(prov.get('support_intervals_ev',[]))
    edges=edges[(edges>1.)&(edges<=top)]
    jump=0.
    if len(edges):
        v=f(np.r_[np.nextafter(edges,0.),edges,np.nextafter(edges,np.inf)]).reshape(3,-1)
        jump=float(np.max(np.abs(v/v[1]-1.)))
        if jump>1.e-8:
            raise ArithmeticError((ion,t,'discontinuous support',jump))
    knots=np.unique(np.concatenate(raw))
    knots=knots[(knots>1.)&(knots<=top)]
    # Probe the original knots and any very short segment they define.
    close=np.diff(knots)<1.e-4*knots[1:]
    knots=np.r_[knots,np.sqrt(knots[1:][close]*knots[:-1][close])]
    node_truth=f(knots) if len(knots) else np.ones(0)
    row=dict(ion=ion,target=t,edges=len(edges),edge_jump=jump,knot_probes=len(knots),**meta)
    for key,x in [('base',base),('refined',grid)]:
        y=f(x)
        tau=build_tau(x,y)
        if not np.all(np.diff(tau)>0):
            raise ArithmeticError((ion,t,'invalid integrated path'))
        tab=np.exp(np.interp(np.log(probe),np.log(x),np.log(y)))
        err=100*np.abs(tab/truth-1.)
        if not np.isfinite(err).all():
            raise ArithmeticError((ion,t,key))
        node_tab=np.exp(np.interp(np.log(knots),np.log(x),np.log(y)))
        row[key+'_knot_peak_pct']=float(np.max(100*np.abs(node_tab/node_truth-1.),initial=0.))
        row[key+'_peak_pct']=float(err.max())
        row[key+'_peak_ev_u']=float(probe[np.argmax(err)]/mass)
        row[key+'_mean_pct']=float(np.mean(err))
    return row


def row_for_ion(ion):
    return [check_pair(ion,t) for t in SYMBOLS]


def summary(rows):
    if [(r['ion'],r['target']) for r in rows]!=[(i,t) for i in SYMBOLS for t in SYMBOLS]:
        raise ValueError('Missing or duplicated interpolation cases')
    def stats(key):
        v=np.array([float(x[key]) for x in rows])
        return dict(zip(['median','p90','p99','maximum'],np.percentile(v,[50,90,99,100]).tolist()))
    return dict(model=MODEL_SHA,pairs=len(rows),points_per_pair=PROBES,
                knot_probes=sum(int(x['knot_probes']) for x in rows),
                worst_knot=max(float(x['refined_knot_peak_pct']) for x in rows),
                edges=sum(int(x['edges']) for x in rows),max_jump=max(float(x['edge_jump']) for x in rows),
                base=stats('base_peak_pct'),refined=stats('refined_peak_pct'),
                effective=stats('effective_nodes'),capped=sum(str(x['capped'])=='True' for x in rows),
                improved=sum(float(x['refined_peak_pct'])<float(x['base_peak_pct']) for x in rows),
                above_01_pct=sum(float(x['refined_peak_pct'])>.1 for x in rows))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--workers',default=3,type=int)
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    rows=[]
    with get_context('spawn').Pool(args.workers) as pool, (args.out/'resolution.csv').open(
            'w',encoding='utf-8-sig',newline='') as f:
        for group in pool.imap(row_for_ion,SYMBOLS):
            if not rows:
                writer=csv.DictWriter(f,fieldnames=list(group[0]))
                writer.writeheader()
            rows.extend(group)
            writer.writerows(group)
            f.flush()
            print(group[0]['ion'],len(rows),max(x['refined_peak_pct'] for x in group),flush=True)
    s=summary(rows)
    (args.out/'resolution.json').write_text(json.dumps(s,indent=2,allow_nan=False),'utf8')
    print(s,flush=True)


if __name__=='__main__':
    main()
