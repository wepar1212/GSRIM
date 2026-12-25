"""Optional external ion data. All distances are Å and energies are eV.

Nordlund, Lehtola & Hobler, PRA 111, 032818 (2025), Appendix A.
For the weak interaction tail we join to the existing universal ZBL.
The join is a GSRIM assumption, not an extension of the published fit.
"""
from functools import lru_cache
import hashlib
from pathlib import Path

import numpy as np

from .scattering import COULOMB_EV_ANGSTROM, screening_length, phi

DATA = Path(__file__).resolve().parents[1] / 'data' / 'physics-r10'
NLH_SHA = '8057a28d5d8aa061726af11ff49e9e9cf2ab51a2e8a0526d49dfdb4c3649b4a4'
DPASS_SHA = 'd63e304da54503a00e46551ebcde9a448b86fdbf496e0adf3f0afef22c788ed5'
QUALITY_SHA = '4f402856139cfc50e345df1aee53f43f18023ba848e09bb11e7380242e750b29'
PAIR_SIZE = 13
DPASS_GRID = np.linspace(np.log(1e3), np.log(1e9), 121)


def checked_array(name, shape, expected):
    path = DATA / (name + '.npy')
    if not path.is_file():
        raise FileNotFoundError(f'Missing {path}. Run build/import_physics_tables.py for the selected model.')
    a = np.load(path, allow_pickle=False)
    if (a.shape != shape or a.dtype != np.dtype('<f8') or not np.isfinite(a).all()
            or hashlib.sha256(a.tobytes()).hexdigest() != expected):
        raise ValueError(f'Invalid {name} table or incompatible version')
    a.setflags(write=False)
    return a


@lru_cache(maxsize=1)
def dpass():
    """S_e/(10^-15 eV cm²/atom), first axis projectile, second target."""
    return checked_array('dpass', (92, 92, 121), DPASS_SHA)


def dpass_cross_section(z1, z2, ev_u):
    """No extrapolation. The caller handles interpolation to the low-energy prior."""
    v = np.asarray(ev_u, float)
    if (not 1 <= z1 <= 92 or not 1 <= z2 <= 92 or
            not np.isfinite(v).all() or np.any((v < 1e3) | (v > 1e9))):
        raise ValueError('DPASS domain is Z=1..92 and 1 keV/u..1 GeV/u')
    return np.exp(np.interp(np.log(v), DPASS_GRID, np.log(dpass()[z1-1, z2-1])))


@lru_cache(maxsize=1)
def fit_limits():
    """Project rule using Table I RMS screening errors, not range errors."""
    errors=checked_array('nlh-quality',(4278,2),QUALITY_SHA).copy()
    i,j=np.triu_indices(92)
    errors[(i==7)&(j==10)] = (1.55,10.45)  # Table I of the Na-O correction
    selected=np.where(errors[:,1]<=5.,10.,np.where(errors[:,0]<=5.,30.,0.))
    limits=np.zeros((93,93))
    limits[i+1,j+1]=limits[j+1,i+1]=selected
    limits.setflags(write=False)
    return limits


@lru_cache(maxsize=2)
def coefficients(adaptive=False):
    """Build C¹ joins for all unique pairs. Compute once, on explicit request."""
    raw = checked_array('nlh', (4278, 6), NLH_SHA).copy()
    i, j = np.triu_indices(92)
    # Supersede the March supplement for Na-O only, Table I of the authors'
    # erratum https://www.mv.helsinki.fi/home/knordlun/pub/Nor25andErratum.pdf#page=27
    raw[(i==7) & (j==10)] = (.16691,.69924,.13385,27.14183,4.94580,2.70748)
    z, t = i+1., j+1.
    k = COULOMB_EV_ANGSTROM*z*t
    scale = .88534*.529177210903/(z**.23+t**.23)
    an, bn = raw[:, :3], raw[:, 3:]
    az = np.array([.1818, .5099, .2802, .02817])
    bz = np.array([3.2, .9423, .4029, .2016])/scale[:, None]

    def radius_and_slope(a, b, energy):
        lo, hi = np.zeros_like(k), np.full_like(k, 16.)
        for _ in range(60):
            r = (lo+hi)*.5
            above = k*np.sum(a*np.exp(-b*r[:, None]), axis=1) > r*energy
            lo, hi = np.where(above, r, lo), np.where(above, hi, r)
        terms = a*np.exp(-b*r[:, None])
        # slope of log(V) vs log(r)
        return r, -1.-r*np.sum(b*terms, axis=1)/np.sum(terms, axis=1)

    threshold=fit_limits()[i+1,j+1] if adaptive else np.full_like(k,10.)
    energy=np.where(threshold>0.,threshold,10.)
    inner, m0 = radius_and_slope(an, bn, energy)
    outer, m1 = radius_and_slope(az, bz, 1.)
    width = np.log(outer/inner)
    # Monotone cubic Hermite interpolation on log axes. Verify the sufficient
    # slope bound for every pair, rather than silently clipping either force.
    h = np.log(energy)
    if np.any((width <= 0) | (m0 >= 0) | (m1 >= 0) |
              ((m0**2+m1**2)*width**2 > 9*h*h)):
        raise ArithmeticError('Nonmonotone nuclear potential join')
    c1 = m0*width
    c2 = -3*h-2*c1-m1*width
    c3 = 2*h+c1+m1*width
    params = np.column_stack((raw, inner, outer, 1./width, c1, c2, c3, energy))
    params[threshold==0.] = 0.
    result = np.zeros((93, 93, PAIR_SIZE))
    result[i+1, j+1] = result[j+1, i+1] = params
    result.setflags(write=False)
    return result


def pair(z1, z2, adaptive=False):
    if not (1 <= z1 <= 118 and 1 <= z2 <= 118):
        raise ValueError('Invalid atomic numbers')
    if max(z1, z2) > 92:
        return None
    c=coefficients(adaptive)[z1, z2]
    return c if c[6]>0 else None


def potential(r, z1, z2, adaptive=False):
    """Aligned with the device, including the long-distance fallback."""
    r = np.asarray(r, float)
    if np.any(r <= 0.) or not np.isfinite(r).all():
        raise ValueError('Expected finite, positive radii')
    c = pair(z1, z2, adaptive)
    k = COULOMB_EV_ANGSTROM*z1*z2
    zbl = k*phi(r/screening_length(z1, z2))/r
    if c is None:
        return zbl
    nlh = k*np.sum(c[:3]*np.exp(-r[..., None]*c[3:6]), axis=-1)/r
    x = np.clip(np.log(r/c[6])*c[8], 0., 1.)
    join = c[12]*np.exp(x*(c[9]+x*(c[10]+x*c[11])))
    return np.where(r <= c[6], nlh, np.where(r >= c[7], zbl, join))


def pair_angles(ec, b, z1, z2, order=48, *, adaptive=False):
    """CPU quadrature for moment integration, split at both potential joins."""
    ec, b = np.broadcast_arrays(np.asarray(ec, float), np.asarray(b, float))
    if not np.isfinite(ec+b).all() or np.any(ec <= 0) or np.any(b < 0):
        raise ValueError('Invalid collision inputs')
    lo, hi = b, np.maximum(2.*b, 1.)
    for _ in range(20):
        grow = 1.-(b/hi)**2 <= potential(hi, z1, z2, adaptive)/ec
        if not grow.any():
            break
        hi = np.where(grow, hi*2., hi)
    else:
        raise ArithmeticError('Cannot bracket pair turning point')
    for _ in range(60):
        r = (lo+hi)*.5
        ok = 1.-(b/r)**2 > potential(r, z1, z2, adaptive)/ec
        lo, hi = np.where(ok, lo, r), np.where(ok, r, hi)
    c = pair(z1, z2, adaptive)
    edges = [] if c is None else [np.sqrt(np.maximum(0., 1.-r/R)) for R in c[6:8]]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    total = np.zeros_like(b)
    v0 = potential(r, z1, z2, adaptive)
    left = np.zeros_like(r)
    for right in [*edges, np.ones_like(r)]:
        if np.any(right > left):
            for t, w in zip((nodes+1.)*.5, weights*.5):
                x = left+(right-left)*t
                u = 1.-x*x
                f = (b/r)**2*x*x*(2.-x*x)+(v0-potential(r/u, z1, z2, adaptive))/ec
                total += w*(right-left)*2.*x/np.sqrt(np.maximum(f, 1e-30))
        left = right
    return np.clip(np.pi-2.*(b/r)*total, 0., np.pi)


PAIR_GRID_ID = 'nlh-1-1e10-896x2048-v4'


def device_table(cp, source, parameters, species, nodes, weights):
    """Contiguous CUDA buffer: coefficients followed by primary-pair tables."""
    if parameters.shape!=(len(species),len(species),PAIR_SIZE):
        raise ValueError('Invalid pair table layout')
    ne, nr = 896, 2048
    le = cp.asarray(np.linspace(0.,np.log(1e10),ne))
    lb = cp.asarray(np.linspace(np.log(1e-6),np.log(10.),nr))
    build = cp.RawKernel(source, 'build_pair_grid', options=('--std=c++11',))
    head = parameters.size
    table = cp.empty(head+(len(species)-1)*ne*nr, dtype=cp.float64)
    table[:head] = cp.asarray(parameters.ravel())
    z1 = species[0][1]
    for j, (_, z2, _) in enumerate(species[1:],1):
        build(((ne*nr+127)//128,), (128,),
              (le,lb,np.int32(ne),np.int32(nr),table[PAIR_SIZE*j:],
               np.float64(screening_length(z1,z2)),np.float64(COULOMB_EV_ANGSTROM*z1*z2),
               nodes,weights,table[head+(j-1)*ne*nr:]))
    if not bool(cp.isfinite(table).all()):
        raise ArithmeticError('Invalid angle in NLH cache')
    return table, le, lb
