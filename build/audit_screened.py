"""Compare energy and angular moments to independently integrated ZBL disks."""
import argparse
import csv
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gsrim.compounds import ELEMENTS, species_from_element
from gsrim.project import DEFAULT, validate
from gsrim.screened_tail import screened_moments
from gsrim.scattering import screening_length, COULOMB_EV_ANGSTROM
from gsrim.scatter_table import lab_transfer, _theta_quadrature

CASES=[('Ar','Si',2.329),('Xe','W',19.25),('W','W',19.25),('Fe','Fe',7.874),
       ('Se','Si C',3.21),('N','Ag',10.49),('C','Ga As',5.32),('Al','Mg',1.738),
       ('Au','C',2.26),('U','H',.086),('Li','U',19.05),('Si','Si O O',2.20)]


@lru_cache(maxsize=3)
def rule(order):
    return np.polynomial.legendre.leggauss(order)


def integrate(energy,m,z,layer,limit,order):
    # x^3 resolves the core even when a small fraction of large deflections
    # dominates stopping. Use direct scattering quadrature, never the LUT.
    q,w=rule(order)
    x=(q+1.)/2.
    b=limit[:,None]*x**3
    e=energy[:,None]
    cross=np.pi*layer.number_density_a3*limit[:,None]**2*3.*x**5*w
    y=np.zeros((len(e),2))
    for s,f in zip(layer.species,layer.fractions,strict=True):
        a=screening_length(z,s.z)
        eps=e*s.mass_u/(m+s.mass_u)*a/(COULOMB_EV_ANGSTROM*z*s.z)
        theta=_theta_quadrature(eps,b/a,order=128)
        phi=np.arctan2(s.mass_u*np.sin(theta),m+s.mass_u*np.cos(theta))
        y[:,0]+=np.sum(f*cross*lab_transfer(e,theta,m,s.mass_u),axis=1)
        y[:,1]+=np.sum(f*cross*phi**2,axis=1)
    return y


def audit():
    rows=[]
    for sym,target,rho in CASES:
        atoms=target.split()
        ion=ELEMENTS[sym]
        layer=dict(name=target,density_g_cm3=rho,phase='solid',thickness_a=1e5,
                   species=[species_from_element(s,atoms.count(s)) for s in sorted(set(atoms))])
        obj=validate(dict(DEFAULT,layers=[layer]))[1].layers[0]
        z,m=ion['z'],ion['mass_u']
        r=(3./(4.*np.pi*obj.number_density_a3))**(1./3.)
        grid=np.geomspace(1.,1e8,320)
        e=np.geomspace(10.,1e7,25)
        table=screened_moments(grid,m,z,obj,r)
        share,sn,ang=[np.interp(e,grid,a) for a in table.T]
        hard=r*np.sqrt(share)
        upper=np.full_like(e,96.*max(screening_length(z,s.z) for s in obj.species))
        ref=integrate(e,m,z,obj,upper,192)
        fine=integrate(e,m,z,obj,upper,256)
        short=integrate(e,m,z,obj,np.full_like(e,r),192)
        mixed=integrate(e,m,z,obj,hard,192)+np.stack([sn,ang],axis=1)
        for j,ev in enumerate(e):
            for k,name in enumerate(['eV/A','rad2/A']):
                rows.append(dict(ion=sym,target=''.join(atoms),energy_ev=ev,unit=name,
                           hard_a=hard[j],radius_a=r,reference=fine[j,k],
                           truncated_pct=100*(short[j,k]/fine[j,k]-1.),
                           screened_pct=100*(mixed[j,k]/fine[j,k]-1.),
                           quadrature_pct=100*(ref[j,k]/fine[j,k]-1.)))
    return rows


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    out=ap.parse_args().out
    rows=audit()
    result={}
    for unit in ['eV/A','rad2/A']:
        result[unit]={}
        for key in ['truncated_pct','screened_pct','quadrature_pct']:
            err=np.abs([r[key] for r in rows if r['unit']==unit])
            if not np.isfinite(err).all():
                raise ArithmeticError(unit)
            result[unit][key]=np.percentile(err,[50,90,100]).tolist()
    print(result)
    with (out/'moments.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    (out/'moments.json').write_text(json.dumps(result,indent=2,allow_nan=False),'utf8')


if __name__=='__main__':
    main()
