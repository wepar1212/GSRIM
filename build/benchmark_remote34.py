"""Read-only audit and GSRIM comparison of the returned 2013.00 batch. Never runs TRIM."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import re
import shlex
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gsrim.compounds import ELEMENTS
from gsrim.project import DEFAULT, validate
from gsrim.distribution_metrics import distribution_distance
from gsrim.simulation import Simulation, ENGINE_REVISION

DATA = ROOT / 'data/srim-trim-34'
RUNS = DATA / 'srim-trim-34-delivery/srim-trim-34/runs'
FIELDS = ('displacement_ev', 'lattice_ev', 'surface_ev')
N = 10000


def check(ok, field):
    if not ok:
        raise ValueError(f'Native record mismatch: {field}')


def specification():
    md = (ROOT/'docs/SRIM_REMOTE_BATCH_2026-11-01.md').read_text('utf8')
    masses = {s: float(m) for s, m in re.findall(r'([A-Z][a-z]?)=([\d.]+)', md.split('入射质量u：')[1].split('。')[0])}
    targets, cases = {}, {}
    for line in md.splitlines():
        if not line.startswith('| '):
            continue
        key, *v = [x.strip() for x in line.strip('|').split('|')]
        if re.fullmatch('[A-Z][a-z]?', key):
            targets[key] = list(map(float, v))
        if not re.fullmatch('[QEHGC][0-9]{2}', key):
            continue
        symbol, formula = v[0].replace('₂', '2').replace('自由膜', '').split('→')
        angle = float(v[2].rstrip('°')) if key.startswith('G') else 0.
        if key == 'G04':
            layers = [('SiO2', 1000., 2.2), ('Si', 100000., 2.329)]
        elif key.startswith('G'):
            layers = [(formula, 1000. if v[3] == '100nm' else 100000., float(v[4]))]
        else:
            layers = [(formula, float(v[2])*1e4, float(v[3]))]
        cases[key] = ([ELEMENTS[symbol]['z'], masses[symbol], float(v[1]), angle, int(v[-1])], layers)
    check(len(cases) == 34 and len(targets) == 11, 'MD specification')
    return cases, targets


def numbers(line):
    return list(map(float, line.split()))


def parse_run(folder, spec, targets):
    key = folder.name[:3]
    beam, layers = spec
    mode = 3 if key.startswith('C') else 1
    restore = folder/'SRIM Restore'
    outputs = folder/'SRIM Outputs'
    for name in ('TRIMAUTO', 'E2RECOIL.txt', 'IONIZ.txt', 'PHONON.txt', 'VACANCY.txt', 'NOVAC.txt'):
        check((folder/name).stat().st_size > 0, name)
    raw = (folder/'TRIM.IN').read_bytes()
    check(raw == (restore/'TRIMIN.sav').read_bytes(), 'restore input')
    inp = raw.decode('latin1').splitlines()
    sav = (restore/'TDATA.sav').read_text('latin1').splitlines()
    data = (folder/'TDATA.txt').read_text('latin1')
    status = (folder/'STATUS.txt').read_text('latin1')
    check('state=completed' in status and 'ions=10000/10000' in status, 'status')
    check(all('SRIM-2013.00' in s for s in (inp[0], sav[5], data)), 'version')
    check(('Kinchin-Pease' in data) == (mode == 1), 'damage label')
    check(numbers(inp[2]) == beam+[0, 1000] and numbers(inp[4]) == [mode, 41421, 0], 'beam/seed')
    check(numbers(inp[6]) == [1, 1, 1, int(mode == 3), 0, 0], 'disk flags')
    check(numbers(sav[20])[:6] == [mode, int(mode == 3), 1, 1, 1, 0], 'cascade flags')
    check(np.allclose(numbers(sav[7]), beam[:4], rtol=0, atol=5e-5), 'restored beam')
    ne, nl = map(int, inp[8].split()[-2:])
    check(numbers(sav[22]) == [ne, nl] and nl == len(layers), 'layer counts')
    first = 14+ne
    tail = inp[first+nl:]
    check(numbers(tail[1]) == [0]*nl and numbers(tail[3]) == [1]*nl and numbers(tail[11]) == [0], 'phase/Bragg/version')
    atoms = []
    for i in range(ne):
        s = inp[12+i].split('=')[1].strip()
        values = numbers(inp[12+i].split('=')[-1])+[numbers(tail[j])[i] for j in (5, 7, 9)]
        check(values == targets[s] == numbers(sav[24+i]), f'{s} Z/mass/Ed/El/Es')
        atoms.append(dict(symbol=s, z=int(values[0]), mass_u=values[1], **dict(zip(FIELDS, values[2:]))))
    cutoff = numbers(sav[26+ne+nl])[0]
    check(cutoff == 1, 'cutoff')
    p = copy.deepcopy(DEFAULT)
    p['name'] = folder.name
    z, mass, energy, angle = numbers(inp[2])[:4]
    ion = next(s for s, v in ELEMENTS.items() if v['z'] == z)
    p['ion'] = dict(symbol=ion, z=int(z), mass_u=mass, energy_kev=energy, angle_deg=angle)
    p['layers'] = []
    depth = 0.
    for i, (formula, width, density) in enumerate(layers):
        _, name, *fields = shlex.split(inp[first+i])
        w, rho, *amount = map(float, fields)
        depth += w
        composition = {s: int(n or 1) for s, n in re.findall(r'([A-Z][a-z]?)(\d*)', formula)}
        check((w, rho) == (width, density) and len(amount) == ne and
              {a['symbol']: n for a, n in zip(atoms, amount) if n} == composition, 'layer input')
        rs = shlex.split(sav[25+ne+i])
        check(rs[0] == name and np.allclose(list(map(float, rs[1:])),
              [w, depth, rho, *(np.array(amount)/sum(amount))], rtol=2e-6, atol=0), 'restored layer')
        species = [dict(a, amount=n) for a, n in zip(atoms, amount) if n]
        p['layers'].append(dict(name=formula, thickness_a=w, density_g_cm3=rho, species=species, phase='solid'))
    p['physics'].update(stopping='auto')
    p['run'].update(seed=41421, ions=N, batch_size=N, bins=200, max_events=500000,
                    cutoff_ev=cutoff, mode='cascades' if mode == 3 else 'ions')
    validate(p)
    pos = [s.split() for s in (outputs/'RANGE_3D.txt').read_text('latin1').splitlines() if re.match(r'^\d', s)]
    xyz = np.array(pos, dtype=float).reshape(-1, 4)
    check(np.isfinite(xyz).all() and np.all((xyz[:, 1] >= 0) & (xyz[:, 1] <= depth)), 'positions')
    ids = [int(s[0]) for s in pos]
    escape = {}
    for filename, tag in [('BACKSCAT', 'B'), ('TRANSMIT', 'T')]:
        lines = (outputs/(filename+'.txt')).read_text('latin1').splitlines()
        rows = [s for s in lines if re.match('^'+tag+r' *\d', s)]
        ids.extend(int(s[1:6]) for s in rows)
        check(all(int(s[6:9]) == z for s in rows), filename+' Z')
        escape[tag] = np.array([float(s[9:].split()[0]) for s in rows])
        check(np.all((escape[tag] >= 0) & (escape[tag] <= energy*1000)), filename+' energy')
    check(sorted(ids) == list(range(1, N+1)), 'non-overlapping primary IDs')
    b, t = len(escape['B']), len(escape['T'])
    check(numbers(sav[9]) == [N, N, 1000, t, b], 'final counts')
    check(int(re.search(r'Total Backscattered Ions\s*=\s*(\d+)', data)[1]) == b and
          int(re.search(r'Total Transmitted Ions\s*=\s*(\d+)', data)[1]) == t, 'escape totals')
    sputter = None
    if mode == 3:
        sputter = len(re.findall(r'^S *\d', (outputs/'SPUTTER.txt').read_text('latin1'), re.M))
        check(sputter > 0, 'sputter events')
    def count(s):
        return float(re.search(r'Total Ions calculated\s*=\s*([\d.]+)', s)[1])
    report = dict(project=p, native_mode=mode, id_partition_verified=True, restored=N, stopped=len(pos),
                  back=b, transmitted=t, sputter=sputter, tdata=count(data),
                  range_count=count((folder/'RANGE.txt').read_text('latin1')))
    notes = []
    if report['range_count'] != N or report['tdata'] != N:
        notes.append('Use records only. Printed aggregate count differs.')
    if mode == 3:
        notes.append('Special sputtering, cascade proxy only.')
    if len(pos) < 1000:
        notes.append('Insufficient stopped sample. Compare transmission spectrum.')
    report['conditions'] = notes
    return report, xyz[:, 1], escape['T']


def audit():
    specs, targets = specification()
    folders = sorted(d for d in RUNS.iterdir() if d.is_dir() and re.match(r'^[QEHGC]\d\d_', d.name))
    check(sorted(specs) == [d.name[:3] for d in folders], 'unique run folders')
    cases = {}
    for d in folders:
        try:
            cases[d.name[:3]] = parse_run(d, specs[d.name[:3]], targets)
        except Exception as exc:
            raise ValueError(d.name) from exc
    return cases


def compare(sample, ref):
    result = {'n': len(sample), 'ref_n': len(ref)}
    if not len(sample) or not len(ref):
        return result
    result.update(distribution_distance(sample, ref))
    for prefix, a in [('', sample), ('ref_', ref)]:
        result[prefix+'mean'] = float(a.mean())
        result[prefix+'sigma'] = float(a.std())
        result[prefix+'se'] = float(a.std(ddof=1)/np.sqrt(len(a))) if len(a) > 1 else None
    for field in ('mean', 'sigma'):
        if result['ref_'+field]:
            result[field+'_pct'] = 100*(result[field]/result['ref_'+field]-1)
    return result


def run_case(entry, dest, args):
    report, depths, transmitted = entry
    p = copy.deepcopy(report['project'])
    p['run'].update(ions=args.ions, seed=args.seed, impact_scale=args.impact, cutoff_ev=args.cutoff)
    p['physics'].update(stopping=args.model, stopping_grid_nodes=args.nodes, scattering=args.scattering)
    if args.transport:
        p['physics']['transport'] = args.transport
    if args.flight:
        p['physics']['flight'] = args.flight
    p['physics'].update(json.loads(args.physics))
    sim = Simulation(p, checkpoint_path=dest.with_suffix('.npz'))
    sim.start()
    sim.thread.join()
    result = dict(project=p, revision=ENGINE_REVISION, status=sim.status, error=sim.error,
                  completed=sim.completed, signature=sim.stopping_signature, sources=sim.se_sources,
                  elapsed=sim.elapsed)
    if sim.records:
        r = np.concatenate(sim.records)
        n = len(r)
        ledger = np.abs(r[:, 4:10].sum(axis=1)/(p['ion']['energy_kev']*1000)-1)
        failed = int(np.sum(r[:, 16] > 0))
        result.update(failed=failed, unresolved_ev=float(r[:, 9].sum()), max_relative_error=float(max(ledger)),
                      steps=float(r[:, 10].mean()), max_steps=int(max(r[:, 10])))
        if ENGINE_REVISION >= 9:
            result.update(soft_ev=float(r[:, 20].mean()), condensed_steps=float(r[:, 21].mean()),
                          max_stack=int(r[:, 22].max()), overflows=int(r[:, 23].sum()))
        if not failed and sim.status == 'completed' and n == args.ions:
            rates = {}
            for i, field in enumerate(['stopped', 'back', 'transmitted']):
                a, b = np.mean(r[:, 0] == i), report[field]/N
                rates[field] = dict(fraction=a, reference=b, delta_pp=100*(a-b),
                                    se_pp=100*np.sqrt(a*(1-a)/n + b*(1-b)/N))
            result.update(rates=rates, depth_a=compare(r[r[:, 0] == 0, 3], depths))
            metric = result['depth_a']
            if len(transmitted) >= 1000:
                metric = result['transmission_ev'] = compare(r[r[:, 0] == 2, 8], transmitted)
            result['within_limits'] = bool(min(metric['n'], metric['ref_n']) >= 1000 and
                abs(metric.get('mean_pct', np.inf)) <= 3 and abs(metric.get('sigma_pct', np.inf)) <= 5 and
                metric['ks_distance'] <= .05 and max(abs(a['delta_pp']) for a in rates.values()) <= .5 and
                max(ledger) <= 1e-8 and not np.any(r[:, 9]))
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output', type=Path)
    ap.add_argument('--run', action='store_true')
    ap.add_argument('--cases', nargs='+')
    ap.add_argument('--ions', type=int, default=N)
    ap.add_argument('--seed', type=int, default=41421)
    ap.add_argument('--model', default='auto')
    ap.add_argument('--nodes', type=int, default=320)
    ap.add_argument('--impact', type=float, default=1.)
    ap.add_argument('--cutoff', type=float, default=1.)
    ap.add_argument('--scattering', default='table')
    ap.add_argument('--transport')
    ap.add_argument('--flight')
    ap.add_argument('--physics', default='{}')
    args = ap.parse_args()
    cases = audit()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    def save(name, obj):
        (out/name).write_text(json.dumps(obj, indent=2, allow_nan=False), 'utf8')
    save('native.json', {k: v[0] for k, v in cases.items()})
    save('sha256.json', {str(f.relative_to(ROOT)): hashlib.sha256(f.read_bytes()).hexdigest()
                         for d in [ROOT/'gsrim', DATA] for f in d.rglob('*') if f.is_file() and f.suffix != '.pyc'})
    print('Verified 34 x 10000 unique IDs, input, restore and output counts.')
    if args.run:
        results = {}
        for k in args.cases or sorted(cases, key=lambda k: (k in ('H01', 'H02', 'E01'), k.startswith('C'), k)):
            x = results[k] = run_case(cases[k], out/k, args)
            m = x.get('transmission_ev', x.get('depth_a', {}))
            print(k, x['status'], x.get('failed'), *(round(m.get(j, 0), 4) for j in
                  ('mean_pct', 'sigma_pct', 'ks_distance')), round(x['elapsed'], 2), x['sources'][:1], flush=True)
            save('comparison.json', results)


if __name__ == '__main__':
    main()
