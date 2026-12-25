"""Optional primary transport moments for the amorphous BCA.

Soft transfers use the same selected potential, upper impact radius and density
as discrete collisions. Energies are eV, distances angstroms, angles radians.
"""
import math
import numpy as np

from .electronic_stopping import COULOMB_EV_ANGSTROM, M_ELECTRON_C2_EV
from .scatter_table import _theta_quadrature, lab_transfer
from .scattering import screening_length

TRANSPORT = {'detailed': 0, 'condensed': 1, 'bohr': 2, 'condensed-bohr': 3, 'screened': 5, 'optical': 13}


def bohr_variance_rate(energy, mass, charge, electron_density):
    """Unrestricted fast-ion variance per A with the finite-mass Tmax factor.

    Geant4 Physics Reference Manual, Low energy extensions, eq. (188),
    Tc=Tmax, f=1. The device applies a free-electron moment bound at low
    velocities. This is not the Chu/Yang correction or delta-ray transport.
    """
    mc2 = mass*931.49410242e6
    ratio = M_ELECTRON_C2_EV/mc2
    gamma = 1.+energy/mc2
    relativistic = .5*(gamma**2+1.)/(1.+2.*ratio*gamma+ratio**2)
    return 4.*np.pi*COULOMB_EV_ANGSTROM**2*electron_density*charge**2*relativistic


def soft_moments(energy, m1, z1, layer, radius, split_ev_u=75000., order=32, *, nlh=False, adaptive=False):
    """Integrate 2 pi n b db times T and squared laboratory deflection.

    A common, energy-dependent hard disk allows unbiased elemental sampling
    in mixtures. Limit the outer band's largest unscreened Rutherford transfer
    to a quarter of each species' Ed, leaving margin for slowing in the step.
    Returns [hard area / total area, mean soft eV/A, soft rad²/A].
    """
    energy = np.asarray(energy, float)
    if order < 2 or radius <= 0 or split_ev_u <= 0 or np.any(energy <= 0):
        raise ValueError('Invalid soft scattering parameters')
    share = (split_ev_u*m1/energy)**1.5
    for s in layer.species:
        k = COULOMB_EV_ANGSTROM*z1*s.z
        bound = 4.*k*k*m1/(s.mass_u*s.displacement_ev*energy*radius**2)
        share = np.maximum(share, bound)
    share = np.minimum(share, 1.)
    out = np.zeros((len(energy), 3))
    out[:, 0] = share
    mask = share < 1.
    if not mask.any():
        return out
    e = energy[mask, None]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    width = -.25*np.log(share[mask, None])
    b = radius*np.exp(width*(nodes-1.))
    cross = 2*np.pi*layer.number_density_a3*width*b*b*weights
    for s, f in zip(layer.species, layer.fractions):
        a = screening_length(z1, s.z)
        eps = (e*s.mass_u/(m1+s.mass_u))*a/(COULOMB_EV_ANGSTROM*z1*s.z)
        if nlh or adaptive:
            from .pair_physics import pair_angles
            theta = pair_angles(e*s.mass_u/(m1+s.mass_u), b, z1, s.z, adaptive=adaptive)
        else:
            theta = _theta_quadrature(np.broadcast_to(eps, b.shape), b/a, order=48)
        phi = np.arctan2(s.mass_u*np.sin(theta), m1+s.mass_u*np.cos(theta))
        transfer = lab_transfer(e, theta, m1, s.mass_u)
        if np.any(transfer >= s.displacement_ev):
            raise ValueError('Soft band contains a displacing collision')
        out[mask, 1] += f*np.sum(cross*transfer, axis=1)
        out[mask, 2] += f*np.sum(cross*phi**2, axis=1)
    if not np.all(np.isfinite(out)):
        raise ValueError('Nonfinite soft moments')
    return out


def transport_table(project, target, grid):
    """Moment table is for the primary only. Always track recoils discretely."""
    ion = project['ion']
    z, m = ion['z'], ion['mass_u']
    mode=project['physics'].get('transport','detailed')
    flags=TRANSPORT[mode] if z<=2 or mode in ('screened','optical') else 0
    if z<=2 and mode in ('screened','optical'):
        flags=TRANSPORT['condensed-bohr'] | (16 if mode=='optical' else 0)
    if not flags:
        return 0, np.zeros(1)
    table = np.zeros((len(target.layers), len(grid), 4))
    table[:, :, 0] = 1.
    for l, layer in enumerate(target.layers):
        if flags & 1:
            radius = (3./(4.*math.pi*layer.number_density_a3))**(1./3)*project['run']['impact_scale']
            if flags & 4:
                from .screened_tail import screened_moments
                table[l,:,:3]=screened_moments(grid,m,z,layer,radius,
                                               project['physics'].get('scattering','table'),
                                               iterations=26 if flags & 8 else 12)
                continue
            table[l, :, :3] = soft_moments(grid, m, z, layer, radius,
                                             nlh=project['physics'].get('scattering')=='nlh',
                                             adaptive=project['physics'].get('scattering')=='adaptive')
        if flags & 2:
            electron_density = layer.number_density_a3*sum(
                s.z*f for s, f in zip(layer.species, layer.fractions))
            table[l, :, 3] = bohr_variance_rate(grid, m, z, electron_density)
    if not np.all(np.isfinite(table)) or np.any(table < 0):
        raise ValueError('Invalid primary transport moments')
    return flags, table
