"""External depth moments from two experimental Table 1s in Hayes (1995).

Source https://repository.up.ac.za/bitstreams/a56cd6f3-1624-4315-93bc-c52941cd817a/download
Printed pp. 123, 128. Compare all experimental mean/width rows, never TRIM.
Simulations are static, orientation-, temperature- and fluence-independent.
"""
import argparse
import copy
import json
import hashlib
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gsrim.compounds import ELEMENTS, species_from_element
from gsrim.project import DEFAULT
from gsrim.simulation import Simulation, ENGINE_REVISION

# Projectile, initial specimen, K, mean (nm), uncertainty, SD (nm), uncertainty.
# The C article labels errors 1 sigma. Thesis chapter 6 calls them 2 sigma.
# Do not turn the reported +/- values into significance claims.
MEASUREMENTS = [
    ('C','a-Si',300,357,21,71,14), ('C','c-Si',300,364,21,63,17),
    ('C','a-Si',77,382,18,67,14), ('C','c-Si',77,378,22,67,20),
    ('C','GaAs',300,297,13,112,28), ('C','steel',300,186,7,57,13),
    ('Al','c-Si',300,241,12,62,14), ('Al','c-Si',77,247,12,72,13),
    ('Al','GaAs',300,183,9,70,12), ('Al','GaAs',77,195,9,68,12),
    ('Al','Mg',300,371,16,120,21), ('Al','Mg',77,404,17,123,23),
    ('Al','steel',300,103,7,39,10), ('Al','steel',77,104,5,40,7),
]
MATERIALS = {'Si':(2.329, {'Si': 1}), 'Mg':(1.738, {'Mg':1}),
             'GaAs':(5.32, {'Ga':1, 'As':1}),
             # Approximate common steel, percentages treated as mass fractions.
             'steel':(8., {s:w/ELEMENTS[s]['mass_u'] for s,w in
                             [('Fe',69.),('Ni',10.),('Cr',18.),('Mo',3.)]})}


def simulate(ion, material, out, n, model='solid-fit', scattering='table',refine=False,transport='condensed-bohr'):
    p=copy.deepcopy(DEFAULT)
    p['name']=f'{ion}-{material} 150 keV, 7 deg'
    p['ion']=dict(symbol=ion, z=ELEMENTS[ion]['z'], mass_u={'C':13.003354835,'Al':26.9815385}[ion],
                  energy_kev=150.,angle_deg=7.)
    density, amounts=MATERIALS[material]
    p['layers']=[dict(name=material, thickness_a=5e4,density_g_cm3=density,phase='solid',
                      species=[species_from_element(s,amt) for s,amt in amounts.items()])]
    p['run'].update(ions=n,seed=41421,mode='ions',cutoff_ev=1.,batch_size=min(n,65536),max_events=500000)
    if ENGINE_REVISION >= 9:
        p['physics'].update(stopping=model,scattering=scattering,flight='stratified',transport=transport)
    if refine:
        p['physics']['refine_stopping']=True
    sim=Simulation(p,checkpoint_path=out/f'{ion}-{material}.npz')
    sim.start()
    sim.thread.join()
    if sim.status!='completed' or sim.completed!=n:
        raise RuntimeError((p['name'],sim.status,sim.error))
    records=np.concatenate(sim.records)
    error=np.abs(records[:,4:10].sum(axis=1)/150000.-1.)
    if not np.isfinite(records).all() or max(error)>1e-8 or records[:,[9,16]].any():
        raise ValueError(p['name'])
    kept=records[records[:,0]==0,3]/10.
    if len(kept)<1000:
        raise ValueError('Too few stopped ions')
    return dict(project=p, sources=sim.se_sources,signature=sim.stopping_signature,
                max_relative_error=float(max(error)),stopped=len(kept),
                back=int(sum(records[:,0]==1)), transmitted=int(sum(records[:,0]==2)),
                mean_nm=float(np.mean(kept)),sigma_nm=float(np.std(kept)),
                se_nm=float(np.std(kept,ddof=1)/np.sqrt(len(kept))))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    ap.add_argument('--ions',type=int,default=30000)
    ap.add_argument('--model',default='solid-fit')
    ap.add_argument('--scattering',default='table')
    ap.add_argument('--refine-stopping',action='store_true')
    ap.add_argument('--transport',default='condensed-bohr')
    args=ap.parse_args()
    out=args.output
    out.mkdir(parents=True,exist_ok=False)
    draws,rows={},[]
    for ion,specimen,temp,mu,dmu,sd,dsd in MEASUREMENTS:
        material=specimen.split('-')[-1]
        key=ion+'-'+material
        if key not in draws:
            draws[key]=simulate(ion,material,out,args.ions,args.model,args.scattering,args.refine_stopping,args.transport)
            print(key,draws[key]['mean_nm'],draws[key]['sigma_nm'],flush=True)
        x=draws[key]
        rows.append(dict(key=key,specimen=specimen,temp_k=temp,mean_nm=mu,plus_minus_nm=dmu,
                         sigma_nm=sd,sigma_plus_minus_nm=dsd,article_error_sigma=1 if ion=='C' else 2,
                         mean_pct=100*(x['mean_nm']/mu-1.),sigma_pct=100*(x['sigma_nm']/sd-1.)))
    report=dict(engine=ENGINE_REVISION, simulations=draws, rows=rows,
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (out/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False),'utf8')


if __name__=='__main__':
    main()
