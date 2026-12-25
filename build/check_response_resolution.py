"""Compound stopping over speed and off-grid interpolation errors, R12."""
import argparse
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.sweep_response_compounds import fixture,validate,PER_U,DENSITY_A3
from build.report_precision_r10 import save,csv_out,require
from gsrim.se_tables import se_for_pair,build_tau,default_energy_grid
from gsrim.grid_refinement import refine
from gsrim.response_stopping import SHA

PROBES=2048


def evaluate(key):
    symbol,name=key.split('/')
    p=fixture(symbol,name)
    ion=p['ion']
    m=ion['mass_u']
    layer=validate(p)[1].layers[0]
    sp=[(s.symbol,s.z,s.mass_u,float(f)) for s,f in zip(layer.species,layer.fractions,strict=True)]
    def curve(e,knots=None,model='solid-response',meta=False):
        y=se_for_pair(symbol,ion['z'],m,sp,layer.number_density_a3,layer.density_g_cm3,e,model,
                      target_name=name,return_metadata=True,refinement_knots=knots)
        return y if meta else y[0]
    original=curve(PER_U*m,model='solid-adaptive')
    new,source,info=curve(PER_U*m,meta=True)
    top=25e6*m
    grid=default_energy_grid(1.,top*5.,320)
    fine,config=refine(grid,[curve],top)
    require(np.isin(grid,fine).all() and len(fine)<=8192,key)
    q=np.exp((np.arange(PROBES)+.3819660112501051)/PROBES*np.log(top))
    truth=curve(q)
    def err(x):
        y=curve(x)
        build_tau(x,y)
        prediction=np.exp(np.interp(np.log(q),np.log(x),np.log(y)))
        return 100.*np.abs(prediction/truth-1.)
    base,adaptive=err(grid),err(fine)
    def compact(a):
        return [float(f'{x:.8g}') for x in a]
    supported=np.zeros(len(PER_U),bool)
    for a,b in info.get('support_intervals_ev',[]):
        supported|=(PER_U*m>=a)&(PER_U*m<=b)
    require(int(supported.sum())==info['data_nodes'],key)
    return (dict(ion=symbol,target=name,base_max_pct=float(base.max()),refined_max_pct=float(adaptive.max()),
                 refined_nodes=len(fine),capped=config['capped'],supported=int(supported.sum())),
            dict(before=compact(original),after=compact(new),source=source.split(' [')[0],
                 covered=''.join(str(int(t)) for t in supported)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    out=ap.parse_args().out
    with np.load(out/'priors/publication.npz',allow_pickle=False) as a:
        keys=sorted(set(str(k) for k in a['pair'][a['z2']==0]))
    require(len(keys)==254,'Incomplete compound list')
    rows=[]
    data={}
    for i,key in enumerate(keys):
        r,data[key]=evaluate(key)
        rows.append(r)
        if i%50==0:
            print(i+1,key,flush=True)
    csv_out(out/'compound-grid.csv',rows)
    summary=dict(model=SHA,systems=len(rows),offgrid_probes=len(rows)*PROBES,
        base_max_pct=max(x['base_max_pct'] for x in rows),
        refined_max_pct=max(x['refined_max_pct'] for x in rows),capped=sum(x['capped'] for x in rows))
    save(out/'compound-curves.json',dict(summary=summary,density_a3=DENSITY_A3,
                                       grid_ev_u=PER_U.tolist(),data=data))
    print(summary)


if __name__=='__main__':
    main()
