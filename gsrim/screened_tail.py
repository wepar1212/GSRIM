"""Impact-parameter convergence for heavy primary ions, eV and angstroms."""
from functools import lru_cache
import numpy as np
from .scattering import COULOMB_EV_ANGSTROM, screening_length
from .scatter_table import _theta_quadrature, load_cached_or_build, lab_transfer, interpolate


@lru_cache(maxsize=1)
def _angles():
    t=load_cached_or_build()
    return np.log(np.maximum(t['theta'],1.e-17)),t['log_eps'],t['log_rho']


def angle(ec,b,z,t,scattering):
    if scattering in ('adaptive','nlh'):
        from .pair_physics import pair_angles
        return pair_angles(ec,b,z,t,adaptive=scattering=='adaptive')
    a=screening_length(z,t)
    eps,rho=np.broadcast_arrays(ec*a/(COULOMB_EV_ANGSTROM*z*t),b/a)
    if scattering=='table':
        tab,le,lr=_angles()
        if (eps.min()>=np.exp(le[0]) and eps.max()<=np.exp(le[-1])
                and rho.min()>=np.exp(lr[0]) and rho.max()<=64.*(1.+1.e-14)):
            return np.exp(interpolate(tab,le,lr,eps,rho))
    return _theta_quadrature(eps,rho,order=96)


@lru_cache(maxsize=4)
def rule(order):
    return np.polynomial.legendre.leggauss(order)


def screened_moments(energy,m,z,layer,radius,scattering='table',order=20,*,iterations=12):
    """Integrate unresolved distant collisions beyond a common hard disk.

    Increase, never shrink, the original disk. Bound the deflection in
    the CM frame (also an upper bound on lab angle), and require that the
    remaining individual transfers are well below displacement energy.
    The ZBL upper radius is 64 screening lengths for each constituent.
    """
    e=np.asarray(energy,dtype=float)
    if (radius<=0 or order<4 or e.ndim!=1 or not e.size or
            not np.isfinite(e).all() or np.any(e<=0.)):
        raise ValueError('Invalid screened collision grid')
    hard=np.full_like(e,radius)
    species=[]
    for s,f in zip(layer.species,layer.fractions,strict=True):
        if f<=0.:
            continue
        end=64.*screening_length(z,s.z)
        if end<=radius:
            continue
        ec=e*(s.mass_u/(m+s.mass_u))
        species.append((s,f,ec,end))
        def strong(b):
            theta=angle(ec,b,z,s.z,scattering)
            return ((theta>.04) | (lab_transfer(e,theta,m,s.mass_u)>.1*s.displacement_ev))
        # Use the outer bracket, so numerical rounding never decreases b_hard.
        lo=np.full_like(e,radius)
        active=strong(lo)
        if active.any():
            hi=np.full_like(e,end)
            if strong(hi).any():
                raise ArithmeticError('Scattering tail does not fit within 64 screening lengths')
            for _ in range(iterations):
                mid=(lo+hi)*.5
                hit=strong(mid)
                lo=np.where(hit,mid,lo)
                hi=np.where(hit,hi,mid)
            hard=np.maximum(hard,np.where(active,hi,radius))
    result=np.zeros((len(e),3))
    result[:,0]=(hard/radius)**2
    nodes,weights=rule(order)
    for s,f,ec,end in species:
        start=np.minimum(hard[:,None],end)
        h=.5*np.log(end/start)
        b=start*np.exp(h*(nodes+1.))
        theta=angle(ec[:,None],b,z,s.z,scattering)
        loss=lab_transfer(e[:,None],theta,m,s.mass_u)
        if np.any(loss>=s.displacement_ev) or np.any(theta>.041):
            raise ArithmeticError('Large angle or displacement in diffusion band')
        phi=np.arctan2(s.mass_u*np.sin(theta),m+s.mass_u*np.cos(theta))
        area=2.*np.pi*f*layer.number_density_a3*h*b*b*weights
        result[:,1]+=np.sum(area*loss,axis=1)
        result[:,2]+=np.sum(area*phi**2,axis=1)
    if not np.isfinite(result).all():
        raise ArithmeticError('Nonfinite screened moments')
    return result
