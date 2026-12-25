"""Cartesian H..Og numerical smoke test, not a database of real target properties."""
import argparse
from collections import Counter
import copy
import csv
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gsrim.compounds import ELEMENTS, species_from_element
from gsrim.project import DEFAULT, validate
from gsrim.se_tables import se_for_pair, build_tau, iaea_index, nist_index
from gsrim.residual_stopping import load_fit
from gsrim import simulation

SYMBOLS = sorted(ELEMENTS, key=lambda s: ELEMENTS[s]['z'])
PER_U = np.geomspace(1., 25.e6, 257)
DENSITY_A3 = .05
HISTORIES = 32


def fixture(ion, target):
    p = copy.deepcopy(DEFAULT)
    p['name'] = ion+'-'+target+' synthetic atomic density'
    p['ion'].update(symbol=ion, energy_kev=10., **ELEMENTS[ion])
    rho = DENSITY_A3*ELEMENTS[target]['mass_u']/.602214076
    p['layers'] = [dict(name=target, phase='solid', thickness_a=1e5,
                        density_g_cm3=rho, species=[species_from_element(target)])]
    p['run'].update(ions=HISTORIES, mode='ions', seed=41421, batch_size=HISTORIES,
                    cutoff_ev=1., bins=32, max_events=500000)
    p['physics'].update(stopping='solid-fit', transport='condensed-bohr', flight='stratified')
    return p


def grid_record(p):
    _, target = validate(p)
    layer = target.layers[0]
    s = layer.species[0]
    ion = p['ion']
    e = PER_U*ion['mass_u']
    se, src, meta = se_for_pair(ion['symbol'], ion['z'], ion['mass_u'],
        [(s.symbol,s.z,s.mass_u,1.)], layer.number_density_a3, layer.density_g_cm3,
        e, p['physics']['stopping'], target_name=s.symbol, return_metadata=True)
    tau = build_tau(e, se)
    if not (np.isfinite(se).all() and (se>0).all() and (np.diff(tau)>0).all()):
        raise ArithmeticError('Invalid stopping/path integral')
    row = dict(ion=ion['symbol'], target=s.symbol, z1=ion['z'], z2=s.z, grid_source=src,
               data_nodes=meta['data_nodes'], fallback_nodes=meta['fallback_nodes'],
               low_added=meta.get('iaea_low_nodes',0), dpass_nodes=meta.get('dpass_model_nodes',0),
               min_ev_a=se.min(), max_ev_a=se.max(), electron_path_a=tau[-1])
    for lower, upper, label in [(1.,1e3,'low'), (1e3,25e3,'slow'), (25e3,1e6,'mid'), (1e6,26e6,'high')]:
        covered = np.zeros(len(e), bool)
        for lo,hi in meta.get('support_intervals_ev', []):
            covered |= (e>=lo) & (e<=hi)
        row[label+'_data_nodes'] = int(np.sum(covered & (PER_U>=lower) & (PER_U<upper)))
    return row


class SweepSimulation(simulation.Simulation):
    def save_checkpoint(self, path):
        # Persist this short single-batch result in the projectile archive.
        # There is no desktop checkpoint and no per-run restart in this sweep.
        self.saved = True


def run_one(p, out):
    sim = SweepSimulation(p, checkpoint_path=out/'isolated.npz')
    sim._run()
    if sim.status != 'completed' or sim.completed != HISTORIES or sim.error or not sim.saved:
        raise RuntimeError(f"{p['name']} failed at {sim.completed}: {sim.error}")
    r = np.concatenate(sim.records)
    err = np.abs(r[:,4:10].sum(axis=1)/10000.-1.)
    if (r[:,16].any() or r[:,9].any() or not np.isin(r[:,0],[0,1,2]).all() or
            not np.isfinite(r).all() or max(err)>1.e-8):
        raise ArithmeticError(f"History error: {p['name']}")
    return dict(actual_source=sim.se_sources[0], signature=sim.stopping_signature,
                max_rel_error=max(err), max_steps=int(max(r[:,10])),
                stopped=int(sum(r[:,0]==0)), back=int(sum(r[:,0]==1)), transmitted=int(sum(r[:,0]==2))), r


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output', type=Path)
    ap.add_argument('--gpu', action='store_true')
    ap.add_argument('--model', default='solid-fit')
    ap.add_argument('--scattering', default='table')
    args = ap.parse_args()
    out = args.output
    out.mkdir(parents=True,exist_ok=False)
    if [ELEMENTS[s]['z'] for s in SYMBOLS] != list(range(1,119)):
        raise ValueError('Missing or duplicated element identity')
    summary = dict(scope='Synthetic common atomic density, not experimental accuracy',
                   density_a3=DENSITY_A3, ordered_symbols=SYMBOLS, energy_ev_u=PER_U.tolist(),
                   engine=simulation.ENGINE_REVISION, template=fixture('H','Si'), gpu=args.gpu,
                   csv_sha256=iaea_index().source_sha256, model_sha256=load_fit()[1],
                   nist_sha256={'/'.join(k):v['source_sha256'] for k,v in nist_index().sources.items()},
                   sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in (ROOT/'gsrim').rglob('*') if p.suffix in ('.py','.cu')})
    summary['template']['physics'].update(stopping=args.model,scattering=args.scattering)
    started=time.monotonic()
    errors, counts, nodes, largest = [], Counter(), 0, 0.
    # The table is read-only across runs. Cache the same host table as prepare().
    with patch.object(simulation, 'load_cached_or_build', lru_cache(maxsize=1)(simulation.load_cached_or_build)), \
         (out/'matrix.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=None
        for i,ion in enumerate(SYMBOLS):
            records = np.full((118,HISTORIES,simulation.NREC), np.nan)
            for j,target in enumerate(SYMBOLS):
                p=fixture(ion,target)
                p['physics'].update(stopping=args.model,scattering=args.scattering)
                try:
                    row=grid_record(p)
                    if args.gpu:
                        result,records[j]=run_one(p,out)
                        row.update(result)
                        largest=max(largest,row['max_rel_error'])
                    if writer is None:
                        writer=csv.DictWriter(f,fieldnames=list(row))
                        writer.writeheader()
                    writer.writerow(row)
                    kind=row['grid_source'].split(':')[0] if row['data_nodes'] else 'no_direct'
                    counts[kind]+=1
                    nodes+=row['data_nodes']
                except Exception as exc:
                    errors.append([ion,target,str(exc)])
                    if len(errors)>20:
                        raise
            f.flush()
            if args.gpu:
                np.savez_compressed(out/(ion+'.npz'), records=records)
            summary.update(completed_pairs=sum(counts.values()), direct_counts=dict(counts),
                           direct_nodes=nodes, errors=errors, elapsed=time.monotonic()-started,
                           max_relative_error=largest if args.gpu else None)
            (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False),'utf8')
            if i % 10 == 0 or i==117:
                print(ion,summary['completed_pairs'],round(summary['elapsed'],2),len(errors),flush=True)
    if errors:
        raise SystemExit('Some pairs failed, inspect summary.json')


if __name__ == '__main__':
    main()
