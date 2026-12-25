"""Revision 10 solid data selection. No changes to legacy lookup indices."""
from functools import lru_cache
import hashlib
import numpy as np

from .iaea_stopping import ATOMIC_MASS, StoppingIndex, _combine_experiments, build_series
from .stopping_materials import matching_materials

# Poor attribution for Ar1969, range-inferred extrapolation for Sp1998.
# These are exclusions for direct interpolation, not claims about the papers.
QUARANTINE = frozenset(('Ar1969', 'Sp1998'))


def reviewed(index):
    """Cache on the originating index. Rebuild affected curves from observations."""
    if not isinstance(index, StoppingIndex):
        return index
    if hasattr(index, '_reviewed_solid'):
        return index._reviewed_solid
    clean = StoppingIndex()
    clean.source_sha256 = index.source_sha256
    for (ion, material, phase), ser in index.phase_series.items():
        if phase != 'solid':
            continue
        if QUARANTINE.intersection(ser.sources):
            groups = {(ex.reference, ex.isotope): ex.measurements for ex in ser.experiments
                      if ex.reference not in QUARANTINE}
            ser = _combine_experiments(ion, material, phase, groups, index.source_sha256)
            if ser is None:
                continue
        clean.phase_series[ion,material,phase] = clean[ion,material] = ser
    index._reviewed_solid = clean
    return clean


def extend_low(index, projectile, species, preferred, density, mass, en, sn):
    """Attach supported observations below the NIST lower bound only.

    At a shared boundary, fade the log mismatch to zero over the lower
    curve. Independent of the requested grid. Do not interpolate across gaps.
    """
    names = [m for i,m in index if i == projectile]
    candidates = matching_materials(species, names, preferred=preferred)
    if not candidates and len(species)==1 and species[0][0]=='C' and 'Carbon' in names:
        candidates = ['Carbon']
    for material in candidates:
        s = build_series(index,projectile,material,density,projectile_mass_u=mass,phase='solid')
        if s is None or s.phase!='solid':
            continue
        low = [(float(a), min(float(b),float(en[0]))) for a,b in
               (s.support_intervals or ((s.energy_ev[0],s.energy_ev[-1]),)) if a < en[0]]
        if not low:
            continue
        lo = low[-1][0]
        joined = low[-1][1] == en[0]
        mask = (s.energy_ev < en[0]) & s.covers(s.energy_ev)
        ex = s.energy_ev[mask]
        sx = s.se_ev_a[mask].copy()
        scale = 1.
        if joined:
            edge = np.exp(np.interp(np.log(en[0]),np.log(s.energy_ev),np.log(s.se_ev_a)))
            scale = float(sn[0]/edge)
            t = np.clip(np.log(ex/lo)/np.log(en[0]/lo),0.,1.)
            sx *= np.exp(np.log(scale)*t*t*(3.-2.*t))
            intervals = low[:-1]+[(lo,float(en[-1]))]
        else:
            intervals = low+[(float(en[0]),float(en[-1]))]
        meta = dict(target=material,source_sha256=s.source_sha256,
                    intervals_ev=[list(iv) for iv in low],nist_join_ratio=scale,
                    join='log smoothstep at shared edge' if joined else 'disjoint',
                    references=sorted({x.reference for x in s.experiments
                                       if x.energy_ev[0]*mass < en[0]*ATOMIC_MASS[projectile]}))
        return np.r_[ex,en], np.r_[sx,sn], [list(iv) for iv in intervals], meta
    return None


@lru_cache(maxsize=1)
def calibrated_model():
    from .pair_physics import DPASS_SHA
    from .residual_stopping import DATA_SHA, DIMS
    from pathlib import Path
    path = Path(__file__).with_name('dpass_residual.npz')
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    if sha != '3c9d7319d806cd00ca959c008fb7e39dced7e36de02d58bc5311ed3a371061a9':
        raise ValueError('Incorrect DPASS residual weights')
    with np.load(path, allow_pickle=False) as data:
        if (str(data['training_sha']) != DATA_SHA or str(data['dpass_sha']) != DPASS_SHA
                or set(data['excluded']) != QUARANTINE or int(data['schema']) != 1):
            raise ValueError('Incompatible DPASS residual artifact')
        layers = []
        for i,(a,b) in enumerate(zip(DIMS,DIMS[1:])):
            w,c = data[f'w{i}'].astype(float),data[f'b{i}'].astype(float)
            if w.shape != (3,a,b) or c.shape != (3,1,b):
                raise ValueError('DPASS residual dimensions')
            layers.append((w,c))
    return layers,sha


def binary_prior(grid, z1, mass, density, components, bv, calibrated=False):
    """DPASS cross section times number density. 10^-15 cm² = 10 Å².

    Below 1 keV/u use a continuous velocity-law extension. The top tail
    beyond 1 GeV/u can only occur on padded grids or atypical recoil grids.
    """
    from .pair_physics import dpass_cross_section
    v = grid/mass
    answer = np.zeros_like(v)
    for z2, fraction, k in components:
        if max(z1,z2)>92:
            w = np.minimum(v/25000.,1.)**2
            answer += w*bv(grid,k,z1,mass,density*fraction,z2)+(1.-w)*k*np.sqrt(grid)
            continue
        s = dpass_cross_section(z1,z2,np.clip(v,1e3,1e9))
        s *= np.sqrt(np.minimum(v/1e3,1.))
        # Last log slope for the padded tail, not additional tabulated points.
        if np.any(v>1e9):
            end = dpass_cross_section(z1,z2,np.array([10.**8.95,1e9]))
            s *= np.maximum(v/1e9,1.)**(np.log(end[1]/end[0])/np.log(10.**.05))
        if calibrated:
            from .residual_stopping import features, predict_log
            h = predict_log(features(z1,z2,v),calibrated_model()[0])
            s *= np.exp(np.clip(h,-np.log(4.),np.log(4.)))
        answer += 10.*density*fraction*s
    return answer
