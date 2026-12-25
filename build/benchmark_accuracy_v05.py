"""Partitioned stopping evidence for 0.5; experiments and model checks stay distinct.

prepare freezes an exposed-development inventory and any separately audited new
papers without calling predictions. development runs publication-held-out table
diagnostics and public external regression. evaluate-reserve is one-shot and
requires an external source/policy lock; an empty new cohort is not a blind test.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build.benchmark_release_accuracy import (
    PAPERS, PAPER_TARGETS, normalized_doi, normalized_observation, metric,
    frozen_stopping_tables,
)
from build.benchmark_accuracy_v04 import RESERVE_PAPERS

ENERGY_BANDS = ('below-1', '1-to-25', '25-to-1000', '1000-and-above')
LOCK_FILES = {
    'build/benchmark_accuracy_v05.py', 'build/benchmark_release_accuracy.py',
    'build/benchmark_accuracy_v04.py', 'gsrim/__init__.py',
    'gsrim/iaea_stopping.py', 'gsrim/se_tables.py', 'gsrim/stopping_policy.py',
    'gsrim/electronic_stopping.py', 'gsrim/nist_stopping.py',
    'gsrim/stopping_materials.py', 'gsrim/element_defaults.py',
    'gsrim/stopping_validation.py',
}
EXPOSED = {**PAPERS, **RESERVE_PAPERS}
LIMITS = [
    'Electronic stopping submodel only; no experimental range/profile accuracy is implied.',
    'Training-provider observations have legacy provenance limits; not all are independently source-verified.',
    'Publication components use DOI/ref aliases; undocumented republication or common calibration can remain.',
    'Joint energy/projectile/phase partitions never imply coverage between measured nodes.',
    '0.3 seven-paper and 0.4 four-paper sets are exposed development; never a new blind cohort.',
    'LOPO reconstructed-direct scores require training support; unsupported points are counted separately.',
    'Reported observational error text is not an independent confidence interval or inverse-variance weight.',
]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')


def read_rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def write_rows(path, rows):
    with Path(path).open('w', encoding='utf-8-sig', newline='') as stream:
        if rows:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def energy_band(ev_per_u):
    value = float(ev_per_u)
    if not np.isfinite(value) or value <= 0:
        raise ValueError('Energy per u must be finite and positive')
    return ENERGY_BANDS[0 if value < 1e3 else 1 if value < 25e3 else 2 if value < 1e6 else 3]


def projectile_family(symbol):
    from gsrim.element_defaults import ELEMENT_RECORDS
    z = ELEMENT_RECORDS[symbol]['z']
    return 'light-Z1-2' if z <= 2 else 'intermediate-Z3-10' if z <= 10 else 'heavy-Z11-plus'


def partition_key(ion, phase, ev_per_u):
    return '|'.join((projectile_family(ion), phase, energy_band(ev_per_u)))


def coverage(rows):
    groups = defaultdict(lambda: {'points': 0, 'refs': set(), 'pairs': set(), 'ions': set()})
    rejected = Counter()
    for row in rows:
        try:
            ion, target, phase, e, _, _ = normalized_observation(row)
            key = partition_key(ion, phase, e)
        except (KeyError, ValueError, TypeError):
            rejected['invalid/unsupported observation'] += 1
            continue
        item = groups[key]
        item['points'] += 1
        item['refs'].add(row.get('ref_id', ''))
        item['pairs'].add((ion, target))
        item['ions'].add(ion)
    return {'partitions': {key: {'points': g['points'], 'reference_labels': len(g['refs']),
                                'ion_target_pairs': len(g['pairs']), 'ions': sorted(g['ions'])}
                           for key, g in sorted(groups.items())}, 'rejected': dict(rejected)}


def _new_rows(training, candidates, papers):
    """Audit whole-paper exposure, positive paired units, and exact normalized reuse."""
    from gsrim.iaea_stopping import classify_source
    refs = {r.get('ref_id', '').strip() for r in training} | set(EXPOSED)
    dois = {normalized_doi(r.get('doi')) for r in training if normalized_doi(r.get('doi'))}
    dois |= {normalized_doi(p['doi']) for p in EXPOSED.values()}
    old = defaultdict(list)
    for r in training:
        try:
            ion, target, phase, e, y, _ = normalized_observation(r)
            old[ion, target, phase].append((e, y))
        except (ValueError, KeyError, TypeError):
            pass
    selected = []
    for row in candidates:
        ref = row.get('ref_id', '').strip()
        if ref not in papers:
            continue
        paper = papers[ref]
        if not all(paper.get(k) for k in ('doi', 'primary_url', 'method_dependency', 'source_depth')):
            raise ValueError('New paper requires primary source and measurement-method audit')
        doi = normalized_doi(row.get('doi'))
        if doi != normalized_doi(paper['doi']):
            raise ValueError('New paper DOI mismatch')
        if ref in refs or doi in dois:
            raise ValueError('New paper is already in training or exposed development')
        if classify_source(row)[0] == 'known-model':
            raise ValueError('Known-model row cannot become independent experiment')
        ion, target, phase, e, y, _ = normalized_observation(row)
        if phase == 'unspecified' or not paper.get('targets', {}).get(target):
            raise ValueError('New observation lacks phase or reviewed composition')
        previous = np.asarray(old.get((ion, target, phase), []))
        if len(previous) and np.any(np.isclose(previous[:, 0], e, rtol=1e-8, atol=0) &
                                    np.isclose(previous[:, 1], y, rtol=1e-8, atol=0)):
            raise ValueError('New observation duplicates a normalized training point')
        selected.append({**row, 'resolved_composition_json': json.dumps(paper['targets'][target], sort_keys=True)})
    if set(papers) != {r['ref_id'] for r in selected}:
        raise ValueError('Audited new paper has no selected numerical observations')
    return selected


def prepare(training_path, reference_path, output, candidate_spec=None):
    from gsrim.iaea_stopping import classify_source
    from gsrim.stopping_materials import formula_fractions
    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError('Freeze directory is nonempty; do not overwrite evidence')
    training = read_rows(training_path)
    reference = read_rows(reference_path)
    development = []
    for row in reference:
        ref = row.get('ref_id', '')
        if ref not in EXPOSED or classify_source(row)[0] == 'known-model':
            continue
        if normalized_doi(row.get('doi')) != normalized_doi(EXPOSED[ref]['doi']):
            raise ValueError('Exposed development DOI changed')
        targets = (PAPER_TARGETS[ref] if ref in PAPER_TARGETS else RESERVE_PAPERS[ref]['targets'])
        if row['target_name'] not in targets:
            continue
        composition = (RESERVE_PAPERS[ref]['targets'][row['target_name']] if ref in RESERVE_PAPERS
                       else formula_fractions(row['target_name']))
        normalized_observation(row)
        development.append({**row, 'resolved_composition_json': json.dumps(composition, sort_keys=True)})
    papers, selected = {}, []
    if candidate_spec is not None:
        spec_path = Path(candidate_spec)
        spec = json.loads(spec_path.read_text(encoding='utf-8'))
        papers = spec['papers']
        selected = _new_rows(training, read_rows(spec_path.parent / spec['csv']), papers)
    accepted = [r for r in training if classify_source(r)[0] != 'known-model']
    output.mkdir(parents=True, exist_ok=True)
    write_rows(output / 'development.csv', development)
    write_rows(output / 'new-reserve.csv', selected)
    report = {'training_provider_nonmodel_inventory': coverage(accepted),
              'exposed_external_development': coverage(development), 'new_reserve': coverage(selected)}
    dump(output / 'coverage.json', report)
    manifest = {'schema': 1, 'created_utc': datetime.now(timezone.utc).isoformat(),
                'purpose': 'partitioned exposed development and separately audited new external stopping observations',
                'predictions_computed_during_prepare': False,
                'training_csv': str(Path(training_path).resolve()), 'training_sha256': sha(training_path),
                'reference_csv': str(Path(reference_path).resolve()), 'reference_sha256': sha(reference_path),
                'development_csv': 'development.csv', 'development_sha256': sha(output / 'development.csv'),
                'reserve_csv': 'new-reserve.csv', 'reserve_sha256': sha(output / 'new-reserve.csv'),
                'reserve_points': len(selected), 'reserve_papers': papers,
                'exposed_papers': EXPOSED, 'development_points': len(development),
                'protocol': {'energy_bands_kev_per_u': ['(0,1)', '[1,25)', '[25,1000)', '[1000,infinity)'],
                             'projectile_classes': ['Z1-2', 'Z3-10', 'Z11-plus'],
                             'phase_separate': True, 'publication_equal_metrics': True,
                             'lopo_coverage': 'same-pair held-DOI/ref component removed entirely; no held energy nodes in training',
                             'no_fixed_accuracy_pass_claim': True},
                'prepare_script_sha256': sha(__file__), 'limits': LIMITS}
    dump(output / 'manifest.json', manifest)
    digest = sha(output / 'manifest.json')
    (output / 'manifest.sha256').write_text(digest + '\n', encoding='ascii')
    return {'manifest_sha256': digest, 'development_points': len(development),
            'new_reserve_points': len(selected), 'coverage': report}


def _verify_manifest(path, expected=None):
    path = Path(path)
    if expected is not None and sha(path) != expected:
        raise ValueError('Pre-prediction manifest digest mismatch')
    manifest = json.loads(path.read_text(encoding='utf-8'))
    for filename, hashkey in [(manifest['training_csv'], 'training_sha256'),
                              (path.parent / manifest['development_csv'], 'development_sha256'),
                              (path.parent / manifest['reserve_csv'], 'reserve_sha256')]:
        if sha(filename) != manifest[hashkey]:
            raise ValueError('Frozen observations or training changed')
    return manifest


def _aggregate(records):
    grouped = defaultdict(list)
    for r in records:
        grouped[r['partition'], r['model'], r['publication']].append(r['medape'])
    publications = defaultdict(list)
    for (partition, model, _), values in grouped.items():
        publications[partition, model].append(float(np.mean(values)))
    summary = defaultdict(dict)
    for (partition, model), values in publications.items():
        summary[partition][model] = {'publications': len(values), 'mean_publication_medape': float(np.mean(values))}
    return dict(summary)


def development(manifest_path, output, *, lopo=True):
    """Known data only; no unseen-reserve file is scored by this command."""
    from gsrim import __version__, se_tables
    from gsrim.iaea_stopping import load_index, ATOMIC_MASS
    from gsrim.nist_stopping import load_nist_index
    from gsrim.element_defaults import ELEMENT_RECORDS
    from gsrim.stopping_validation import publication_map, publication_id, training_curve, analytic_curve
    manifest_path, output = Path(manifest_path), Path(output)
    manifest = _verify_manifest(manifest_path)
    if output.exists():
        raise FileExistsError('Do not overwrite an earlier development result')
    source_hashes = {p: sha(ROOT / p) for p in sorted(LOCK_FILES)}
    index = load_index(Path(manifest['training_csv']))
    nist = load_nist_index()
    mapping = publication_map(index)
    partitions, folds, records = [], [], []
    if lopo:
        for (ion, target, phase), series in sorted(index.phase_series.items()):
            groups = defaultdict(list)
            for exp in series.experiments:
                identity = publication_id(exp, mapping)
                if identity is not None:
                    groups[identity].append(exp)
            for identity, held in groups.items():
                train = [e for name, group in groups.items() if name != identity for e in group]
                curve = training_curve(series, train, mapping)
                e = np.concatenate([ex.energy_ev for ex in held])
                obs = np.concatenate([ex.stopping_ev_a for ex in held])
                support = curve.covers(e) if curve is not None else np.zeros(len(e), dtype=bool)
                labels = np.asarray([partition_key(ion, phase, x / ATOMIC_MASS[ion]) for x in e])
                predictions = {'direct-reconstructed': (np.exp(np.interp(np.log(e), np.log(curve.energy_ev),
                                                                           np.log(curve.se_ev_a))) if curve else None),
                               'BV': analytic_curve(series, e, 'biersack-varelas'),
                               'LS': analytic_curve(series, e, 'lindhard-scharff')}
                matched = support.copy()
                if any(v is None for v in predictions.values()):
                    matched[:] = False
                fold = {'ion': ion, 'target': target, 'phase': phase, 'held_publication': identity,
                        'training_publications': sorted(name for name in groups if name != identity),
                        'held_points': len(e), 'training_supported_points': int(support.sum()), 'partitions': {}}
                for label in np.unique(labels):
                    mask = labels == label
                    row = {'points': int(mask.sum()), 'training_supported_points': int((mask & support).sum()),
                           'common_scored_points': int((mask & matched).sum()), 'models': {}}
                    for model, pred in predictions.items():
                        m = metric(obs[mask & matched], pred[mask & matched]) if pred is not None else None
                        row['models'][model] = m
                        if m is not None:
                            records.append({'partition': 'training-lopo|' + str(label), 'model': model,
                                            'publication': identity, 'medape': m['median_absolute_relative_error']})
                    fold['partitions'][str(label)] = row
                folds.append(fold)
    groups = defaultdict(list)
    for row in read_rows(manifest_path.parent / manifest['development_csv']):
        ion, target, phase, e, _, _ = normalized_observation(row)
        groups[row['ref_id'], ion, target, phase, partition_key(ion, phase, e)].append(row)
    external = []
    with frozen_stopping_tables(index, nist):
        for (ref, ion, target, phase, label), rows in sorted(groups.items()):
            composition = json.loads(rows[0]['resolved_composition_json'])
            species = [(s, ELEMENT_RECORDS[s]['z'], ELEMENT_RECORDS[s]['mass_u'], f) for s, f in composition.items()]
            number_density = 6.02214076e23 / sum(m*f for _, _, m, f in species) / 1e24
            ns = [normalized_observation(r) for r in rows]
            e = np.asarray([n[5] for n in ns]); obs = np.asarray([n[4] for n in ns])
            row = {'ref_id': ref, 'ion': ion, 'target': target, 'phase': phase, 'partition': label,
                   'points': len(rows), 'models': {}}
            for name, model in [('auto', 'auto'), ('BV', 'biersack-varelas'), ('LS', 'lindhard-scharff')]:
                pred, source = se_tables.se_for_pair(ion, ELEMENT_RECORDS[ion]['z'], ATOMIC_MASS[ion],
                        species, number_density, 1., e, model, target_name=target, target_phase=phase)
                m = metric(obs, pred / 10.)
                row['models'][name] = {'metrics': m, 'actual_source': source}
                records.append({'partition': 'exposed-external|' + label, 'model': name,
                                'publication': normalized_doi(rows[0].get('doi')) or ref,
                                'medape': m['median_absolute_relative_error']})
            external.append(row)
    changed = [p for p, digest in source_hashes.items() if sha(ROOT / p) != digest]
    if changed:
        raise RuntimeError('Source changed during development benchmark: ' + ', '.join(changed))
    result = {'schema': 1, 'software_version': __version__, 'manifest_sha256': sha(manifest_path),
              'source_sha256': source_hashes, 'exposure': 'public development; not blind acceptance',
              'lopo_folds': folds, 'external_cases': external, 'partition_metrics': _aggregate(records),
              'limits': LIMITS}
    dump(output, result)
    return {'lopo_folds': len(folds), 'external_cases': len(external), 'partitions': result['partition_metrics']}


def evaluate_reserve(manifest_path, expected, lock_path, output):
    """Gate a new cohort. Empty cohorts refuse scoring rather than claim success."""
    manifest_path, output = Path(manifest_path), Path(output)
    manifest = _verify_manifest(manifest_path, expected)
    if not manifest['reserve_points']:
        raise ValueError('No independently audited new observations; no blind score is available')
    if output.exists():
        raise FileExistsError('Reserve already scored; never overwrite blind results')
    lock = json.loads(Path(lock_path).read_text(encoding='utf-8'))
    if not LOCK_FILES.issubset(lock.get('code_sha256', {})):
        raise ValueError('External lock must include all prediction/evaluation source files')
    for rel, digest in lock['code_sha256'].items():
        if sha(ROOT / rel) != digest:
            raise ValueError('Locked source changed: ' + rel)
    if sha(lock['policy_path']) != lock['policy_sha256']:
        raise ValueError('Locked policy changed')
    from gsrim import __version__, se_tables
    from gsrim.iaea_stopping import load_index, ATOMIC_MASS
    from gsrim.nist_stopping import load_nist_index
    from gsrim.element_defaults import ELEMENT_RECORDS
    rows = read_rows(manifest_path.parent / manifest['reserve_csv'])
    groups = defaultdict(list)
    for row in rows:
        ion, target, phase, e, _, _ = normalized_observation(row)
        groups[row['ref_id'], ion, target, phase, partition_key(ion, phase, e)].append(row)
    cases, predictions, records = [], [], []
    with frozen_stopping_tables(load_index(Path(manifest['training_csv'])), load_nist_index()):
        for (ref, ion, target, phase, label), items in sorted(groups.items()):
            composition = json.loads(items[0]['resolved_composition_json'])
            species = [(s, ELEMENT_RECORDS[s]['z'], ELEMENT_RECORDS[s]['mass_u'], f) for s, f in composition.items()]
            number_density = 6.02214076e23 / sum(m*f for _, _, m, f in species) / 1e24
            ns = [normalized_observation(row) for row in items]
            energies = np.asarray([n[5] for n in ns]); observations = np.asarray([n[4] for n in ns])
            case = {'ref_id': ref, 'ion': ion, 'target': target, 'phase': phase, 'partition': label,
                    'points': len(items), 'models': {}}
            for model in ['auto', 'quality-aware', 'biersack-varelas']:
                kwargs = {'target_name': target, 'target_phase': phase, 'return_metadata': True}
                if model == 'quality-aware':
                    kwargs['policy_path'] = lock['policy_path']
                pred, source, meta = se_tables.se_for_pair(ion, ELEMENT_RECORDS[ion]['z'], ATOMIC_MASS[ion],
                                      species, number_density, 1., energies, model, **kwargs)
                values = pred / 10.; score = metric(observations, values)
                case['models'][model] = {'metrics': score, 'actual_source': source, 'provenance': meta}
                records.append({'partition': label, 'model': model,
                                'publication': normalized_doi(items[0]['doi']),
                                'medape': score['median_absolute_relative_error']})
                for normalized, value in zip(ns, values):
                    predictions.append({'ref_id': ref, 'ion': ion, 'target': target, 'phase': phase,
                                        'partition': label, 'model': model, 'energy_ev_per_u': normalized[3],
                                        'observed_mass_mev_cm2_mg': normalized[4],
                                        'predicted_mass_mev_cm2_mg': float(value)})
            cases.append(case)
    for rel, digest in lock['code_sha256'].items():
        if sha(ROOT / rel) != digest:
            raise RuntimeError('Source changed during reserved evaluation: ' + rel)
    if sha(lock['policy_path']) != lock['policy_sha256']:
        raise RuntimeError('Policy changed during reserved evaluation')
    result = {'schema': 1, 'software_version': __version__, 'manifest_sha256': expected,
              'scored_utc': datetime.now(timezone.utc).isoformat(), 'lock_sha256': sha(lock_path),
              'source_lock': lock, 'cases': cases, 'predictions': predictions,
              'partition_metrics': _aggregate(records), 'reserve_consumed': True,
              'same_release_retuning_forbidden': True, 'limits': LIMITS}
    # Exclusive creation also prevents simultaneous scorers from overwriting.
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
    return {'new_reserve_points': len(rows), 'partitions': result['partition_metrics']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('prepare')
    p.add_argument('--training-csv', type=Path, default=ROOT/'data/stopping/extracted/StoppingPower.csv')
    p.add_argument('--reference-csv', type=Path, default=ROOT/'results/release-0.3-20261101/benchmark/raw/StoppingPower-2026-09.csv')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--candidate-spec', type=Path)
    d = sub.add_parser('development'); d.add_argument('--manifest', type=Path, required=True)
    d.add_argument('--output', type=Path, required=True); d.add_argument('--no-lopo', action='store_true')
    r = sub.add_parser('evaluate-reserve'); r.add_argument('--manifest', type=Path, required=True)
    r.add_argument('--expected-freeze-sha256', required=True); r.add_argument('--lock', type=Path, required=True)
    r.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'prepare':
        value = prepare(args.training_csv, args.reference_csv, args.output, args.candidate_spec)
    elif args.command == 'development':
        value = development(args.manifest, args.output, lopo=not args.no_lopo)
    else:
        value = evaluate_reserve(args.manifest, args.expected_freeze_sha256, args.lock, args.output)
    print(json.dumps(value, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
