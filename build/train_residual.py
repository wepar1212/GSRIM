"""Offline training and grouped development checks for the solid BV correction.

Requires torch only here. Uses the original frozen IAEA compilation. No TRIM,
NIST, later IAEA release, or previously scored reserve is a fit target.
"""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gsrim.element_defaults import ELEMENT_RECORDS as ELEMENTS
from gsrim.iaea_stopping import load_index, ATOMIC_MASS
from gsrim.stopping_materials import formula_fractions
from gsrim.se_tables import se_for_pair
from gsrim.residual_stopping import (regularized_ratio, features, predict_log, anchor_residual, DIMS,
                                     DATA_SHA, E_MIN, E_MAX, solid_factor)
from gsrim.stopping_validation import (analytic_curve, energy_region, publication_id,
                                        publication_map, training_curve)


def components(s, energy):
    # Elemental contributions already include number density and atomic fraction.
    fractions = formula_fractions(s.target)
    mean = sum(f*ATOMIC_MASS[a] for a, f in fractions.items())
    rho = s.reference_density_g_cm3
    n = rho*.602214076/mean
    z, mass = ELEMENTS[s.projectile]['z'], ATOMIC_MASS[s.projectile]
    for a, f in fractions.items():
        target_z = ELEMENTS[a]['z']
        pure = [(a, target_z, ATOMIC_MASS[a], 1.)]
        base = se_for_pair(s.projectile, z, mass, pure, n*f, rho, energy, 'biersack-varelas')[0]
        yield target_z, base


def dataset(index):
    if index.source_sha256 != DATA_SHA:
        raise ValueError('Use the frozen development CSV only')
    mapping = publication_map(index)
    rows = []
    curves = {}
    for (ion, target, phase), s in sorted(index.phase_series.items()):
        comp = formula_fractions(target)
        if (phase != 'solid' or not comp or ion not in ELEMENTS or len(comp) > 4
                or set(comp)-set(ELEMENTS) or
                (len(comp)==1 and target not in ELEMENTS and target!='Carbon')):
            continue
        pair = ion+'/'+target
        curves[pair] = s
        contributions = list(components(s, s.energy_ev))
        grid_total = sum(v for _,v in contributions)
        np.testing.assert_allclose(grid_total, analytic_curve(s,s.energy_ev,'biersack-varelas'),rtol=1e-10)
        charges = [z for z, _ in contributions] + [1]*(4-len(comp))
        shares = np.zeros((len(s.energy_ev), 4))
        for i, (_, v) in enumerate(contributions):
            shares[:,i] = v/grid_total
        for ex in s.experiments:
            pid = publication_id(ex, mapping)
            if not pid:
                continue
            for e,val,j in zip(ex.energy_ev, ex.stopping_ev_a, np.searchsorted(s.energy_ev,ex.energy_ev)):
                if e/ATOMIC_MASS[ion] <= E_MAX:
                    rows.append((pid, pair, ELEMENTS[ion]['z'], (charges[0] if len(comp)==1 else 0),
                                 e/ATOMIC_MASS[ion], val, grid_total[j], charges, shares[j]))
    pubs, pairs, z1, z2, energy, obs, bv, charges, shares = map(np.array, zip(*rows))
    return dict(publication=pubs, pair=pairs, z1=z1, z2=z2, energy=energy, shares=shares,
                obs=obs, bv=bv, x=features(z1[:,None], charges, energy[:,None])), curves, mapping


def fit(data, train, *, threads=3, cuda_graph=False):
    import torch
    torch.set_num_threads(threads)
    torch.manual_seed(20261221)
    ids = np.flatnonzero(train & (data['energy'] >= E_MIN))
    x = torch.tensor(data['x'][ids], dtype=torch.float32)
    y = torch.tensor(np.log(data['obs'][ids]/data['bv'][ids]), dtype=torch.float32)
    # Equalise long energy scans without giving singletons the weight of
    # an entire multi-material experiment.
    tags = np.char.add(data['pair'][ids], data['publication'][ids])
    _, inverse, count = np.unique(tags, return_inverse=True, return_counts=True)
    prob = count[inverse]**(-.5)*np.where(data['z2'][ids]==0,.5,1.)
    shares = torch.tensor(data['shares'][ids], dtype=torch.float32)
    params = []
    for a, b in zip(DIMS, DIMS[1:]):
        w = torch.randn(3, a, b)*(1./np.sqrt(a))
        params.extend([w.requires_grad_(), torch.zeros(3, 1, b, requires_grad=True)])
    opt = torch.optim.AdamW(params, lr=.004, weight_decay=.02)
    steps = 2400
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps, eta_min=.00015)
    batches = np.random.default_rng(319).choice(len(x), (steps, 3, 384), p=prob/prob.sum())
    if cuda_graph:
        from build.adaptive_cuda_fit import fit_cuda
        return fit_cuda(x,y,shares,params,batches)
    for batch in batches:
        opt.zero_grad(set_to_none=True)
        yy = x[batch].reshape(3, -1, DIMS[0])
        for i in range(0, len(params), 2):
            yy = torch.bmm(yy, params[i]) + params[i+1]
            if i < len(params)-2:
                yy = torch.tanh(yy)
        yhat = (yy.reshape(3, -1, 4).exp()*shares[batch]).sum(-1).log()
        loss = torch.nn.functional.smooth_l1_loss(yhat, y[batch], beta=.075)
        loss.backward()
        opt.step()
        scheduler.step()
    return [(w.detach().numpy(), b.detach().numpy()) for w,b in zip(params[::2], params[1::2])]


def fold_id(tag):
    return int(hashlib.sha256(tag.encode()).hexdigest()[:8], 16) % 5


def score(data, by, curves, mapping):
    labels = np.array([fold_id(x) for x in data[by]])
    prediction = np.zeros_like(data['bv'])
    hybrid, old = prediction.copy(), data['bv'].copy()
    support = np.zeros(len(old), bool)
    for k in range(5):
        test = labels == k
        if set(data[by][test]).intersection(data[by][~test]):
            raise ValueError('Group leakage')
        train = ~test
        if by == 'pair':
            # Strict cold start. Even shared papers measuring other targets
            # must not train the predictor on the same publication.
            train &= ~np.isin(data['publication'], np.unique(data['publication'][test]))
        weights = fit(data, train)
        log_f = predict_log(data['x'][test].reshape(-1,DIMS[0]), weights).reshape(-1,4)
        factors = regularized_ratio(data['z1'][test,None], data['energy'][test,None], log_f)
        prediction[test] = data['bv'][test]*(data['shares'][test]*factors).sum(1)
        hybrid[test] = prediction[test]
        if by == 'publication':
            for pair in np.unique(data['pair'][test]):
                s = curves[pair]
                mask = test & (data['pair'] == pair)
                exs = [ex for ex in s.experiments if publication_id(ex, mapping)
                       and fold_id(publication_id(ex, mapping)) != k]
                series = training_curve(s, exs, mapping)
                if series is None:
                    continue
                mass = ATOMIC_MASS[s.projectile]
                e = data['energy'][mask]*mass
                tab = np.exp(np.interp(np.log(e), np.log(series.energy_ev), np.log(series.se_ev_a)))
                edges = np.ravel(series.support_intervals)
                obs = np.exp(np.interp(np.log(edges), np.log(series.energy_ev), np.log(series.se_ev_a)))
                prior = sum(v*solid_factor(ELEMENTS[s.projectile]['z'], z, edges/mass, weights)
                            for z,v in components(s,edges))
                anchored = anchor_residual(e, prediction[mask], series.support_intervals, obs, prior)
                direct = series.covers(e)
                support[mask] = direct
                hybrid[mask] = np.where(direct, tab, anchored)
                old[mask] = np.where(direct, tab, old[mask])
        print(by, k, 'training rows', sum(train & (data['energy'] >= E_MIN)), 'test', sum(test), flush=True)
    return dict(fold=labels, base=old, hybrid=hybrid, fit_only=prediction, direct=support)


def stats(data, result, mask):
    groups = defaultdict(list)
    for i in np.flatnonzero(mask):
        groups[data['publication'][i]].append(i)
    out = dict(publications=len(groups), points=int(mask.sum()), pairs=len(np.unique(data['pair'][mask])))
    if not groups:
        return out
    for key in ['base', 'hybrid', 'fit_only', 'bv']:
        pred = result[key] if key in result else data[key]
        err = 100*np.abs(pred/data['obs']-1)
        macro = np.array([np.median(err[idx]) for idx in groups.values()])
        out[key] = dict(median_pct=float(np.median(macro)), p90_pct=float(np.percentile(macro,90)),
                        mean_pct=float(np.mean(macro)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output', type=Path)
    args = ap.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    data, curves, mapping = dataset(load_index())
    all_rows = np.ones(len(data['energy']), bool)
    weights = fit(data, all_rows)
    arrays = {prefix+str(i): value for i, layer in enumerate(weights)
              for prefix, value in zip(('w', 'b'), layer)}
    np.savez_compressed(out/'solid_residual.npz', schema=1, training_sha=DATA_SHA, **arrays)
    print('Fitted', sum(data['energy'] >= E_MIN), 'rows', flush=True)
    reports = {}
    for by in ['publication', 'pair']:
        res = score(data, by, curves, mapping)
        np.savez_compressed(out/(by+'.npz'), **res, **{k:v for k,v in data.items() if k != 'x'})
        region = energy_region(data['energy'])
        masks = {'all': all_rows, 'outside': ~res['direct'], 'inside': res['direct'],
                 'elements': data['z2'] > 0, 'compounds': data['z2'] == 0,
                 'elements_outside': (data['z2'] > 0) & ~res['direct'],
                 'compounds_outside': (data['z2'] == 0) & ~res['direct'],
                 'heavy': data['z1'] > 2, **{r: region == r for r in np.unique(region)}}
        for r in np.unique(region):
            masks['heavy '+r] = (region == r) & (data['z1'] > 2)
        reports[by] = {name: stats(data, res, mask) for name, mask in masks.items()}
        for tag in ('z1', 'z2'):
            reports[by][tag] = {int(z): stats(data, res, data[tag] == z) for z in np.unique(data[tag])}
        print(by, reports[by]['all'], flush=True)
        (out/'summary.json').write_text(json.dumps(reports, indent=2, allow_nan=False), 'utf8')


if __name__ == '__main__':
    main()
