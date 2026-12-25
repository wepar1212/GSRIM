"""Continuous electronic stopping selection for solids, frozen offline.

The gate is per projectile/element *at the instantaneous energy per u*.
Each constituent has its own two predictions before Bragg addition.
"""
from dataclasses import dataclass
from functools import lru_cache
import hashlib
from pathlib import Path

import numpy as np

from .electronic_stopping import biersack_varelas_stopping
from .merged_stopping import QUARANTINE
from .pair_physics import DPASS_SHA, dpass_cross_section
from .residual_stopping import DATA_SHA, DIMS, features, predict_log, regularized_ratio

MODEL_PATH = Path(__file__).with_name('adaptive_solid.npz')
MODEL_SHA = 'fb9298935858602357b1e082f2ca97259958dedbdc6ef731a735144303d5fd34'
# Log10 eV/u. Freeze below 1 keV/u and above the fitted energy range.
KNOTS = np.r_[3.+.4*np.arange(11),np.log10(25.e6)]


@dataclass(frozen=True)
class Selector:
    bv: tuple
    dp: tuple
    weight: np.ndarray
    sha: str = ''


def _network(data, prefix):
    weights=[]
    for i,(a,b) in enumerate(zip(DIMS,DIMS[1:])):
        w,c=(data[prefix+k+str(i)].astype(float) for k in ('w','b'))
        if (w.shape!=(3,a,b) or c.shape!=(3,1,b) or
                not np.isfinite(w).all() or not np.isfinite(c).all()):
            raise ValueError('Invalid stopping expert')
        w.setflags(write=False)
        c.setflags(write=False)
        weights.append((w,c))
    return tuple(weights)


@lru_cache(maxsize=1)
def load_selector():
    sha=hashlib.sha256(MODEL_PATH.read_bytes()).hexdigest()
    if sha!=MODEL_SHA:
        raise ValueError('Invalid adaptive stopping artifact')
    with np.load(MODEL_PATH,allow_pickle=False) as d:
        if (int(d['schema'])!=1 or str(d['training_sha'])!=DATA_SHA or
                str(d['dpass_sha'])!=DPASS_SHA or set(d['excluded'])!=QUARANTINE or
                not np.array_equal(d['knots'],KNOTS)):
            raise ValueError('Adaptive data version mismatch')
        weight=d['weight'].astype(float)
        if (weight.shape!=(92,92,len(KNOTS)) or not np.isfinite(weight).all()
                or (weight<0.).any() or (weight>1.).any()):
            raise ValueError('Invalid adaptive weights')
        weight.setflags(write=False)
        return Selector(_network(d,'bv'),_network(d,'dp'),weight,sha)


def fractions(weight,z1,z2,ev_u):
    """C1 interpolation. Works for unordered queries and one-element grids."""
    v=np.asarray(ev_u,float)
    if (not np.isfinite(v).all() or np.any(v<=0.) or
            np.any(np.asarray(z1)<1) or np.any(np.asarray(z2)<1) or
            np.any(np.asarray(z1)>92) or np.any(np.asarray(z2)>92)):
        raise ValueError('Expected Z=1..92 and finite positive energy per u')
    u=np.clip(np.log10(v),KNOTS[0],KNOTS[-1])
    j=np.clip(np.searchsorted(KNOTS,u)-1,0,len(KNOTS)-2)
    t=(u-KNOTS[j])/(KNOTS[j+1]-KNOTS[j])
    q=t*t*(3.-2.*t)
    return (1.-q)*weight[z1-1,z2-1,j]+q*weight[z1-1,z2-1,j+1]


def mix(bv,dp,w):
    # Exactly recover expert endpoints. Inputs are positive cross sections.
    return np.where(w<=0.,bv,np.where(w>=1.,dp,bv*np.exp(w*np.log(dp/bv))))


def prior(grid,z1,mass,density,components,selector,details=None):
    """Return eV/Å. Fractions are atomic, LS coefficients already include them."""
    v=grid/mass
    high=np.minimum(v/25000.,1.)**2
    result=np.zeros_like(grid,dtype=float)
    for z2,amount,k in components:
        base=biersack_varelas_stopping(grid,k,z1,mass,density*amount,z2)
        bv=high*base+(1.-high)*k*np.sqrt(grid)
        if max(z1,z2)>92:
            result+=bv
            continue
        x=features(z1,z2,v)
        bv*=regularized_ratio(z1,v,predict_log(x,selector.bv))
        dp=dpass_cross_section(z1,z2,np.clip(v,1.e3,1.e9))
        dp*=np.sqrt(np.minimum(1.,v/1.e3))
        if np.any(v>1.e9):
            tail=dpass_cross_section(z1,z2,np.array([10.**8.95,1.e9]))
            dp*=np.maximum(v/1.e9,1.)**(np.log(tail[1]/tail[0])/(.05*np.log(10.)))
        dp*=10.*density*amount*np.exp(np.clip(predict_log(x,selector.dp),-np.log(4.),np.log(4.)))
        w=fractions(selector.weight,z1,z2,v)
        result+=mix(bv,dp,w)
        if details is not None:
            details.append(dict(target_z=int(z2),atomic_fraction=float(amount),
                                dpass_fraction_at_knots=selector.weight[z1-1,z2-1].tolist(),
                                dpass_dominant_nodes=int(np.count_nonzero(w>.5)),
                                bv_dominant_nodes=int(np.count_nonzero(w<.5)),
                                tied_nodes=int(np.count_nonzero(w==.5))))
    return result


def constrain_curve(series,prior_at_nodes,mass_ratio=1.):
    """One prior vote, one vote per supporting reference, in log stopping space.

    The template grid may be isotope-scaled. Original observations remain on
    the reference energy axis. Only tabulated nodes are adjusted here.
    """
    groups={}
    for ex in series.experiments:
        lo,hi=ex.energy_ev[[0,-1]]*mass_ratio
        valid=(series.energy_ev>=lo)&(series.energy_ev<=hi)
        groups[ex.reference]=valid | groups.get(ex.reference,False)
    if not groups:
        return series.se_ev_a,None
    count=np.sum(list(groups.values()),axis=0)
    if not np.all(count>0):
        raise ValueError('Adaptive table has nodes without supporting references')
    f=count/(1.+count)
    return mix(prior_at_nodes,series.se_ev_a,f),dict(min_references=int(count.min()),
                max_references=int(count.max()),rule='n/(1+n) per node in log stopping')
