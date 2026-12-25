"""Experimental solid stopping response as a function of composition and speed.

Corrections are applied to the sum of the R11 constituent priors, in eV/A.
The energy axis is log10(eV/u). Direct tables remain on their own isotope grid.
"""
from dataclasses import replace
from functools import lru_cache
import hashlib
from pathlib import Path

import numpy as np

from .adaptive_stopping import MODEL_SHA, constrain_curve
from .iaea_stopping import StoppingIndex, _combine_experiments
from .residual_stopping import DATA_SHA

PATH = Path(__file__).with_name('solid_response.npz')
SHA = '4630e9f9084a9fb5477c8e339ac25ba06262058804696940c45e1f92694f8b5b'
KNOTS = np.arange(1., 5.51, .25)
GAN_FACTOR = 41.865/.602214076


def corrected_index(index):
    """Reinterpret Ag2001 in the pinned CSV only. Never modify other models' data."""
    if (not isinstance(index,StoppingIndex) or index.source_sha256!=DATA_SHA
            or ('H','GaN','solid') not in index.phase_series):
        return index
    if hasattr(index,'_response_index'):
        return index._response_index
    key=('H','GaN','solid')
    ser=index.phase_series[key]
    groups={}
    for ex in ser.experiments:
        obs=ex.measurements
        if ex.reference=='Ag2001':
            if len(obs)!=21 or any(m.doi!='10.1063/1.1337076' for m in obs):
                raise ValueError('Unexpected Ag2001 GaN provenance')
            obs=tuple(replace(m,stopping_ev_a=m.stopping_ev_a*GAN_FACTOR) for m in obs)
        groups[ex.reference,ex.isotope]=obs
    fixed=StoppingIndex()
    fixed.update(index)
    fixed.source_sha256=index.source_sha256
    fixed.phase_series=index.phase_series.copy()
    fixed.phase_series[key]=fixed[key[:2]]=_combine_experiments(*key,groups,index.source_sha256)
    fixed._response_index=fixed
    index._response_index=fixed
    return fixed


def family(composition):
    """Broad chemical classes for partial pooling. Composition is (Z, atom fraction)."""
    zs={z for z,f in composition if f>0.}
    if len(zs)>1:
        if zs & {9,17,35,53}: return 11
        if {1,6}<=zs: return 12
        if 8 in zs: return 13
        if 7 in zs: return 14
        if 6 in zs: return 15
        if zs & {16,34,52}: return 16
        return 17
    z=next(iter(zs))
    if z in (29,47,79): return 1  # filled d, group 11
    if z in (30,48,80,31,49,81): return 2
    if z in (6,14,32,50,82): return 3
    if 21<=z<=28 or 39<=z<=46 or 72<=z<=78: return 4
    if 57<=z<=71 or z>=89: return 5
    return 6


def descriptor(z,composition):
    vec=np.zeros(92)
    for t,f in composition:
        vec[t-1]+=f
    return np.r_[z,family(composition),np.sqrt(vec)]


def interpolate(v,coef):
    return np.exp(np.interp(np.log10(v),KNOTS,coef))


def estimate(query,bank):
    """Smooth, sample-count regularized log response; sparse regimes tend to zero."""
    src,weight,sums=bank
    # Average log-residual votes over nearby compositions. Exact chemical
    # identities are independent of formula order, aliases or the layer name.
    z=query[:,0,None]
    other=src[:,0]
    same=z==other
    hh=(z<=2)&(other<=2)
    heavy=(z>2)&(other>2)
    near=np.exp(-.5*(np.log(z/other)/.32)**2)
    affinity=np.where(same,1.,np.where(hh,.25,np.where(heavy,.26*near,0.)))
    cat=query[:,1,None]
    common=cat==src[:,1]
    overlap=np.clip(query[:,2:]@src[:,2:].T,0.,1.)
    exact=overlap>1.-1.e-10
    # Share thresholds across halides and d-band onsets across group 11.
    strength=np.where(np.isin(cat,[1,2,11]),.50,np.where(cat>10,.14,.09))
    kin=affinity*common*np.where(exact,1.,strength+(.55-strength)*overlap**4)
    # Light-ion friction can drop sharply when valence excitation channels
    # close. Fit one saturating low-speed correction per family from the
    # *training* votes below one keV/u. Avoid extrapolating an exact zero.
    # Fixed velocity scale 0.1 Bohr; the depth and sign are data-derived.
    low=KNOTS<=3.
    shape=1./(1.+10.**KNOTS/248.)
    family_kernel=common*hh*np.where(same,1.,.65)
    design=shape*low
    slope=(family_kernel@(sums@design))/(.16+family_kernel@(weight@(design**2)))
    slope=np.clip(slope,-2.4,.6)
    pool=np.where(np.isin(cat.ravel(),[1,2,11]),1.,
                  np.where((cat.ravel()==13)&(z.ravel()==1),.55,0.))
    onset=(slope*pool)[:,None]*shape
    local=kin*np.where(exact,1.,np.where(pool[:,None]>0.,.25,1.))
    n=local@weight
    raw=(local@sums+.65*onset)/(.65+n)
    # Fade to R11 above the low-speed regime, retaining a broader transition
    # for chemical corrections where no direct compound data are available.
    t=np.clip((KNOTS-np.where(cat>10,3.9,2.95))/np.where(cat>10,1.3,.8),0.,1.)
    curve=raw*(1.-t*t*(3.-2.*t))
    # Intermediate speeds in compounds: the low-speed channel closes.
    # Retain the composition response, smoothly removing it by 0.32 MeV/u.
    u=np.clip((KNOTS-4.4)/1.1,0.,1.)
    blend=np.clip((KNOTS-2.75)/.5,0.,1.)
    mid=(kin@sums)/(.45+kin@weight)*(1.-u*u*(3.-2.*u))
    ratio=(cat>10)*blend*blend*(3.-2.*blend)
    curve=curve+ratio*(mid-curve)
    # Bound changes in log friction as speed goes to zero.
    for i in reversed(np.flatnonzero(KNOTS<3.)):
        step=np.log(10.)*(KNOTS[i+1]-KNOTS[i])
        curve[:,i]=np.clip(curve[:,i],curve[:,i+1]-.95*step,curve[:,i+1]+.35*step)
    return curve


@lru_cache(maxsize=1)
def load_response():
    if hashlib.sha256(PATH.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Invalid solid response artifact')
    with np.load(PATH,allow_pickle=False) as d:
        if (str(d['data_sha'])!=DATA_SHA or str(d['parent'])!=MODEL_SHA
                or not np.array_equal(d['knots'],KNOTS)):
            raise ValueError('Response model version mismatch')
        bank=tuple(d[k].astype(float) for k in ('src','weight','sums'))
    src,w,s=bank
    if (src.shape!=(len(w),94) or w.shape!=s.shape or w.shape[1]!=len(KNOTS)
            or (w<0.).any() or any(not np.isfinite(a).all() for a in bank)):
        raise ValueError('Invalid response coefficients')
    for a in bank:
        a.setflags(write=False)
    return bank


@lru_cache(maxsize=16384)
def coefficients(z,composition):
    if max(z,*(q for q,_ in composition))>92:
        return np.zeros(len(KNOTS))
    x=descriptor(z,composition)
    result=estimate(x[None,:],load_response())[0]
    result.setflags(write=False)
    return result


def robust_curve(series,prior_at_nodes,mass_ratio=1.):
    """Bound influence of isolated order-of-magnitude discrepancies in log space."""
    v,info=constrain_curve(series,prior_at_nodes,mass_ratio)
    if info is None:
        return v,info
    # Keep ordinary deviations unchanged. Redescending influence for extreme
    # disagreements prevents a single suspect unit from distorting a whole gap.
    d=np.abs(np.log(series.se_ev_a/prior_at_nodes))
    t=np.clip((d-np.log(3.))/np.log(3.),0.,1.)
    info.update(guarded_nodes=int((t>0.).sum()),rule='n/(1+n) with smooth log guard from 3x to 9x')
    return prior_at_nodes*np.exp(np.log(v/prior_at_nodes)*(1.-t*t*(3.-2.*t))),info
