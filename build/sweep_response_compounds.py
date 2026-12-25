"""Exercise all binary to quaternary solid systems in the R11 development set."""
import argparse
from collections import Counter
import copy
from functools import lru_cache
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.check_element_matrix import SweepSimulation, DENSITY_A3, PER_U
from build.report_precision_r10 import csv_out, save, require
from gsrim.compounds import ELEMENTS, species_from_element
from gsrim.project import DEFAULT,validate
from gsrim.stopping_materials import formula_fractions
from gsrim.se_tables import se_for_pair,build_tau
from gsrim import simulation as sim

ENERGIES=(.5,5.,50.)   # keV/u
N=32


def fixture(ion,target):
    p=copy.deepcopy(DEFAULT)
    p['name']=ion+' on '+target
    p['ion'].update(symbol=ion,**ELEMENTS[ion],energy_kev=ELEMENTS[ion]['mass_u']*ENERGIES[0])
    frac=formula_fractions(target)
    mean=sum(ELEMENTS[t]['mass_u']*f for t,f in frac.items())
    p['layers']=[dict(name=target,stopping_target=target,phase='solid',thickness_a=1.e6,
            density_g_cm3=DENSITY_A3*mean/.602214076,
            species=[species_from_element(t,f) for t,f in frac.items()])]
    p['run'].update(ions=N,mode='ions',seed=41421,batch_size=N,bins=32,
                    cutoff_ev=1.,max_events=500000,impact_scale=1.)
    p['physics'].update(stopping='solid-response',transport='screened',scattering='table',
                        flight='stratified',stopping_grid_nodes=320)
    return p


def grid_check(p):
    _,tar=validate(p)
    layer=tar.layers[0]
    ion=p['ion']
    e=PER_U*ion['mass_u']
    sp=[(s.symbol,s.z,s.mass_u,float(f)) for s,f in zip(layer.species,layer.fractions,strict=True)]
    def curve(v):
        return se_for_pair(ion['symbol'],ion['z'],ion['mass_u'],v,
                layer.number_density_a3,layer.density_g_cm3,e,p['physics']['stopping'],
                target_name=p['layers'][0]['name'],return_metadata=True)
    y,source,meta=curve(sp)
    y2,_,alt=curve(sp[::-1])
    require(meta['response_route']==alt['response_route']=='compound',p['name'])
    build_tau(e,y)
    order=float(max(abs(y2/y-1.)))
    require(order<1.e-10 and meta.get('data_nodes',0)==alt.get('data_nodes',0),p['name'])
    return dict(grid_source=source,data_nodes=int(meta.get('data_nodes',0)),
                max_order=order,min_se=float(min(y)),max_se=float(max(y)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--priors',type=Path)
    ap.add_argument('--model',default='solid-response')
    ap.add_argument('--transport',default='screened')
    args=ap.parse_args()
    out=args.out
    out.mkdir(exist_ok=True,parents=True)
    with np.load(args.priors or out/'priors/publication.npz',allow_pickle=False) as a:
        systems=sorted(set(str(k) for k in a['pair'][a['z2']==0]))
    require(len(systems)==254,'Unexpected compound test set')
    rows,records=[],[]
    with patch.object(sim,'load_cached_or_build',lru_cache(maxsize=1)(sim.load_cached_or_build)):
        for i,k in enumerate(systems):
            ion,t=k.split('/')
            p=fixture(ion,t)
            p['physics'].update(stopping=args.model,transport=args.transport)
            info=grid_check(p)
            for v in ENERGIES:
                p['ion']['energy_kev']=p['ion']['mass_u']*v
                run=SweepSimulation(p,checkpoint_path=out/'unused-compound.npz')
                run._run()
                require(run.status=='completed' and run.completed==N and run.saved and not run.error,
                        (k,v,run.error))
                a=np.concatenate(run.records)
                gap=float(max(abs(a[:,4:10].sum(1)/(1000.*p['ion']['energy_kev'])-1.)))
                require(a.shape==(N,24) and np.isfinite(a).all() and not a[:,[9,16,23]].any()
                        and gap<1.e-8 and np.isin(a[:,0],[0,1,2]).all()
                        and np.array_equal(a[:,18],np.arange(N)),(k,v))
                rows.append(dict(ion=ion,target=t,kev_u=v,energy_kev=p['ion']['energy_kev'],
                      max_relative=gap,signature=run.stopping_signature,source=run.se_sources[0],
                      stopped=int(sum(a[:,0]==0)),back=int(sum(a[:,0]==1)),transmitted=int(sum(a[:,0]==2)),
                      **info))
                records.append(a)
            if i%25==0:
                print(i+1,k,flush=True)
    csv_out(out/'compounds.csv',rows)
    np.savez_compressed(out/'compounds.npz',records=np.stack(records))
    summary=dict(model=args.model,transport=args.transport,systems=len(systems),targets=len({x['target'] for x in rows}),
             ions=len({x['ion'] for x in rows}),energy_kev_u=ENERGIES,histories=len(rows)*N,
             synthetic_number_density_a3=DENSITY_A3,max_relative=max(x['max_relative'] for x in rows),
             worst_order=max(x['max_order'] for x in rows),
             grid_sources=dict(Counter(r['grid_source'].split(':')[0] if r['data_nodes']
                                      else 'prior' for r in rows[::len(ENERGIES)])))
    save(out/'compounds.json',summary)
    print(summary)


if __name__=='__main__':
    main()
