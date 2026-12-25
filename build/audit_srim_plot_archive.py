"""Inventory an SRIMPICS plot bundle without extracting or importing data.

Filename coverage is not experimental coverage. No point digitization,
policy fitting, prediction, or production-data mutation is performed.
"""
from pathlib import Path, PurePosixPath
from collections import Counter
import argparse
import csv
import hashlib
import json
import re
import struct
import tarfile

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def references(path):
    groups = {}
    if not path.is_file():
        return {'available': False}
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle):
            if (row['projectile_name'], row['target_name']) not in [('H', 'Yb'), ('He', 'Sc')]:
                continue
            key = (row['projectile_name'], row['target_name'], row['ref_id'], row['energy_unit'])
            if key not in groups:
                groups[key] = {'ion': key[0], 'target': key[1], 'reference': key[2],
                               'energy_unit': key[3], 'rows': 0, 'energy_min': float('inf'),
                               'energy_max': 0., 'doi': row['doi'],
                               'citation': row['citation_reference'], 'year': row['publication_year']}
            item = groups[key]
            item['rows'] += 1
            item['energy_min'] = min(item['energy_min'], float(row['energy']))
            item['energy_max'] = max(item['energy_max'], float(row['energy']))
    return {'available': True, 'path': str(path), 'sha256': digest(path),
            'selected_references': list(groups.values())}


def audit(source, output, native):
    source = source.resolve()
    training = ROOT/'data/stopping/extracted/StoppingPower.csv'
    before = digest(training)
    files = sorted(p for p in source.rglob('*') if p.is_file())
    inventory = []
    for path in files:
        rel = path.relative_to(source)
        item = {'path': rel.as_posix(), 'bytes': path.stat().st_size, 'sha256': digest(path)}
        if path.suffix.lower() == '.gif':
            raw = path.read_bytes()
            if raw[:6] not in (b'GIF87a', b'GIF89a'):
                raise ValueError('Invalid GIF header: '+str(path))
            item['pixel_size'] = list(struct.unpack('<HH', raw[6:10]))
            original = native/rel
            item['matches_local_srim_copy'] = original.is_file() and digest(original) == item['sha256']
            m = re.fullmatch(r'STOP(\d\d)(\d\d)\.gif', path.name, re.I)
            if m:
                item.update(kind='direct-pair-plot', projectile_z=int(m[1]), target_z=int(m[2]))
            elif m := re.fullmatch(r'STOP(\d\d)xx\.gif', path.name, re.I):
                item.update(kind='normalized-all-targets-plot', projectile_z=int(m[1]))
            elif m := re.fullmatch(r'STOPxx(\d\d)\.gif', path.name, re.I):
                item.update(kind='normalized-all-projectiles-plot', target_z=int(m[1]))
            else:
                raise ValueError('Unrecognized plot name: '+str(path))
        inventory.append(item)
    archive = source/'srim-experimental-stopping-powers.tar.gz'
    archive_checks = []
    with tarfile.open(archive, 'r:gz') as handle:
        for member in handle.getmembers():
            if not member.isfile():
                if not member.isdir():
                    raise ValueError('Unexpected non-file archive entry: '+member.name)
                continue
            rel = PurePosixPath(member.name)
            if rel.is_absolute() or '..' in rel.parts:
                raise ValueError('Unsafe archive name: '+member.name)
            extracted = source.joinpath(*rel.parts)
            archived_sha = hashlib.sha256(handle.extractfile(member).read()).hexdigest()
            archive_checks.append({'path': rel.as_posix(), 'sha256': archived_sha,
                                   'matches_extracted_file': extracted.is_file() and digest(extracted) == archived_sha})
    gifs = [x for x in inventory if x['path'].lower().endswith('.gif')]
    assert len(gifs) == 460 and len(archive_checks) == 463
    assert all(x['matches_extracted_file'] for x in archive_checks)
    report = {'scope': 'Read-only inventory; sampled visual review separately; not a numeric dataset import',
              'source': str(source), 'files': len(files), 'gif_plots': len(gifs),
              'plot_groups': dict(Counter(Path(x['path']).parent.name for x in gifs)),
              'plot_kinds': dict(Counter(x['kind'] for x in gifs)),
              'pixel_sizes': dict(Counter('x'.join(map(str, x['pixel_size'])) for x in gifs)),
              'unique_gif_sha256': len({x['sha256'] for x in gifs}),
              'matches_local_srim_copy': sum(x['matches_local_srim_copy'] for x in gifs),
              'native_directory': str(native), 'archive_sha256': digest(archive),
              'archive_regular_files': len(archive_checks), 'archive_all_files_match': True,
              'training': references(training),
              'newer_reference': references(ROOT/'results/release-0.3-20261101/benchmark/raw/StoppingPower-2026-09.csv'),
              'training_unchanged': digest(training) == before,
              'numeric_observations_imported': 0, 'blind_predictions_or_scoring_run': False,
              'inventory': inventory, 'archive_inventory': archive_checks}
    assert report['training_unchanged']
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({k: v for k, v in report.items() if k not in
                      {'inventory', 'archive_inventory', 'training', 'newer_reference'}}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=ROOT/'data/stopping/extracted/SRIM_Experimental_Stopping_Powers')
    parser.add_argument('--native', type=Path, default=Path('D:/SRIM/SRIMPICS'))
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    audit(args.source, args.output, args.native)
