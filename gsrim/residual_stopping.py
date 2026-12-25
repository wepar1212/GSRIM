"""Solid-element BV residual model. Inference only. Training: build/train_residual.py.

The predictor estimates log(Se/BV) at fixed velocity, not range. No target
density enters the dimensionless correction. Outside the fitted charge domain
use the analytic model. Continue the low-speed coefficient, not a free slope.
"""
from functools import lru_cache
import hashlib
from pathlib import Path

import numpy as np

MODEL_PATH = Path(__file__).with_name('solid_residual.npz')
DATA_SHA = '9a4dbcb9374d68b4045ff28ed569e754dbe258c7fcb5c23a041aabe27fb2feed'
DIMS = (12, 48, 48, 24, 1)
E_MIN, E_MAX = 1e3, 25e6


def features(z1, z2, ev_u):
    a, b, e = np.broadcast_arrays(np.asarray(z1, float), np.asarray(z2, float),
                                   np.clip(ev_u, E_MIN, E_MAX))
    l1, l2 = np.log(a), np.log(b)
    # Velocity relative to the Bohr speed and a Thomas-Fermi scaled speed.
    v = .5*np.log(e/24800.)
    u = v - (2./3.)*l1
    # Compact periodic descriptors inside the conventional periods.
    def shell(z):
        edges = np.array([0., 2., 10., 18., 36., 54., 86., 118.])
        i = np.searchsorted(edges, z)
        x = 2*np.pi*(z-edges[i-1])/(edges[i]-edges[i-1])
        return np.sin(x), np.cos(x)
    return np.stack(((l1-2.)/1.5, (l2-3.)/1.3, v/2, u/2,
                     np.tanh(u), np.tanh(v), a/50.-1, b/50.-1,
                     *shell(a), *shell(b)), axis=-1)


def predict_log(x, ensemble):
    y = x
    for i, (weight, bias) in enumerate(ensemble):
        y = np.matmul(y, weight) + bias
        if i < len(ensemble)-1:
            y = np.tanh(y)
    return np.mean(y[..., 0], axis=0)


@lru_cache(maxsize=1)
def load_fit():
    with np.load(MODEL_PATH, allow_pickle=False) as data:
        if str(data['training_sha']) != DATA_SHA or int(data['schema']) != 1:
            raise ValueError('Incompatible solid stopping model')
        ensemble = []
        for i, (a, b) in enumerate(zip(DIMS, DIMS[1:])):
            w, c = data[f'w{i}'].astype(float), data[f'b{i}'].astype(float)
            if (w.shape != (3, a, b) or c.shape != (3, 1, b) or
                    not np.isfinite(w).all() or not np.isfinite(c).all()):
                raise ValueError('Invalid solid stopping model parameters')
            ensemble.append((w, c))
    return ensemble, hashlib.sha256(MODEL_PATH.read_bytes()).hexdigest()


def regularized_ratio(z1, ev_u, log_ratio):
    # The heavy-ion observations are sparse at slow velocities. Approach
    # the existing LS coefficient below 1 keV/u, join by the BV crossover.
    x = np.clip(np.log(ev_u/E_MIN)/np.log(25.), 0., 1.)
    weight = np.where(np.asarray(z1) <= 2, 1., x*x*(3.-2.*x))
    return np.exp(weight*np.clip(log_ratio, -np.log(4.), np.log(4.)))


def solid_factor(z1, z2, ev_u, ensemble=None):
    if max(z1, z2) > 92:
        return np.ones_like(ev_u, dtype=float)
    if ensemble is None:
        ensemble, _ = load_fit()
    log_ratio = predict_log(features(z1, z2, ev_u), ensemble)
    # Physical extrapolations are unvalidated. Bound the correction in log
    # space and freeze it below 1 keV/u to recover the LS velocity law.
    return regularized_ratio(z1, ev_u, log_ratio)


def anchor_residual(e, prior, intervals, edge_values, edge_prior):
    """Conditional interpolation of the log residual outside data support.

    Use an exponential covariance in ln E (e-folding length 1), so an edge's
    influence falls as E_low/E_high. A gap is conditioned on BOTH ends. No
    extrapolated node is counted as a measurement. Inputs may be unsorted.
    """
    e = np.asarray(e, float)
    x = np.log(e)
    edge_ev = np.asarray(intervals, float).reshape(-1)
    edges = np.log(edge_ev)
    residual = np.log(np.asarray(edge_values).ravel()/np.asarray(edge_prior).ravel())
    bias = np.zeros_like(x)
    # Membership uses the same energy axis as StoppingSeries.covers().
    # Adjacent floats in eV can have identical rounded logarithms.
    left, right = e < edge_ev[0], e > edge_ev[-1]
    bias[left] = np.exp(x[left]-edges[0])*residual[0]
    bias[right] = np.exp(edges[-1]-x[right])*residual[-1]
    for i in range(1, len(edges)-1, 2):
        a, b = edges[i:i+2]
        lo,hi = edge_ev[i:i+2]
        if hi <= lo:
            continue
        mask = (e > lo) & (e < hi)
        if b-a < 1.e-8:
            # On a vanishing interval the two sinh weights have a linear
            # limit. Evaluate that limit on unrounded energy differences.
            t = (e[mask]-lo)/(hi-lo)
            bias[mask] = (1.-t)*residual[i]+t*residual[i+1]
            continue
        # sinh(t)/sinh(L), stable at very small and very large L.
        def weight(t):
            return np.exp(t-(b-a))*np.expm1(-2*t)/np.expm1(-2*(b-a))
        bias[mask] = weight(b-x[mask])*residual[i] + weight(x[mask]-a)*residual[i+1]
    return prior*np.exp(bias)
