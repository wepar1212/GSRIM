"""Compare the actual host interpolants against independent 96a scattering integrals."""
import argparse
import copy
from pathlib import Path
import sys
import tempfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from build.audit_screened import CASES,DEFAULT,ELEMENTS,species_from_element,integrate,screening_length
from build.report_precision_r12 import save,csv_out,require
from gsrim.simulation import Simulation


def evaluate():
    for ion,material,rho in CASES:
        atoms=material.split()
        p=copy.deepcopy(DEFAULT)
        p['ion'].update(symbol=ion,**ELEMENTS[ion],energy_kev=1.e4)
        p['layers']=[dict(name=material,density_g_cm3=rho,phase='solid',thickness_a=1.e6,
                        species=[species_from_element(s,atoms.count(s)) for s in sorted(set(atoms))])]
        p['physics'].update(stopping='solid-local',transport='optical',flight='stratified',
                            scattering='table',stopping_grid_nodes=320)
        p['run'].update(mode='ions',impact_scale=1.,cutoff_ev=1.)
        z,m=p['ion']['z'],p['ion']['mass_u']
        e=np.geomspace(10.,1e7,25)
        for refine in (False,True):
            p['physics']['refine_stopping']=refine
            with tempfile.TemporaryDirectory() as d:
                s=Simulation(p,checkpoint_path=Path(d)/'unused.npz')
                s._prepare_arrays(np)
            layer=s.target.layers[0]
            n=layer.number_density_a3
            if not refine:
                limit=np.full_like(e,96.*max(screening_length(z,a.z) for a in layer.species))
                exact=integrate(e,m,z,layer,limit,256)
                convergence=integrate(e,m,z,layer,limit,192)
            grid=s.device_se_E
            t=s.device_moments[0]
            def power(v):
                return np.exp(np.interp(np.log(e),np.log(grid),np.log(v)))
            total=power(t[0])
            rate=total/power(t[2])
            hard=integrate(e,m,z,layer,np.sqrt(rate/(np.pi*n)),192)
            weak=np.stack([np.interp(e,grid,v)*total for v in t[4:]],axis=1)
            info=s.stopping_provenance[0].get('grid_refinement',{})
            for j,ev in enumerate(e):
                for k,unit in enumerate(('eV/A','rad2/A')):
                    yield dict(ion=ion,material=material,energy_ev=ev,nodes=len(grid),
                            refine=refine,capped=info.get('capped',False),unit=unit,
                            direct=exact[j,k],large=hard[j,k],small=weak[j,k],
                            error=100.*((hard[j,k]+weak[j,k])/exact[j,k]-1.),
                            quadrature=100.*(convergence[j,k]/exact[j,k]-1.))
        print(ion,material,len(grid),flush=True)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    out=ap.parse_args().out
    rows=list(evaluate())
    require(len(rows)==1200 and all(np.isfinite(r['error']) for r in rows),'moment count')
    csv_out(out/'moments.csv',rows)
    report={}
    for unit in ('eV/A','rad2/A'):
        for refine in (False,True):
            batch=[r for r in rows if r['unit']==unit and r['refine']==refine]
            err=np.abs([r['error'] for r in batch])
            report[unit+(' refined' if refine else ' base')]=dict(n=len(batch),
                capped=sorted({r['ion']+'/'+r['material'] for r in batch if r['capped']}),
                abs_pct=np.percentile(err,[50,90,100]).tolist(),
                quadrature_max=max(abs(r['quadrature']) for r in batch))
    print(report)
    save(out/'moments.json',report)


if __name__=='__main__':
    main()
