"""Protocol/partition tests use synthetic fixtures; they prove no physical accuracy."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from build.benchmark_accuracy_v05 import (
    prepare, evaluate_reserve, sha, energy_band, projectile_family,
    coverage, _aggregate, _new_rows, LOCK_FILES, ROOT,
)


class AccuracyV05Tests(unittest.TestCase):
    def row(self, **kw):
        return {'projectile_name': 'H', 'ion_isotope': '1', 'target_name': 'Si', 'phase': 's',
                'energy': '1', 'energy_unit': 'keV/u', 'stopping_power': '1',
                'stopping_unit': 'MeV/(mg/cm2)', 'doi': '10.1234/training',
                'ref_id': 'old', **kw}

    def write(self, path, rows):
        with path.open('w', encoding='utf-8', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)

    def test_partition_boundaries_and_projectile_families(self):
        self.assertEqual([energy_band(x) for x in [999, 1000, 24999, 25000, 999999, 1000000]],
                         ['below-1', '1-to-25', '1-to-25', '25-to-1000', '25-to-1000', '1000-and-above'])
        self.assertEqual([projectile_family(s) for s in ['H', 'He', 'C', 'Fe', 'Xe']],
                         ['light-Z1-2', 'light-Z1-2', 'intermediate-Z3-10', 'heavy-Z11-plus', 'heavy-Z11-plus'])
        for invalid in [0, -1, float('nan')]:
            with self.assertRaises(ValueError): energy_band(invalid)

    def test_isotope_per_u_and_phase_coverage_remain_separate(self):
        rows = [self.row(projectile_name='He', ion_isotope='4', energy='4', energy_unit='keV'),
                self.row(projectile_name='He', ion_isotope='4', energy='1', phase='g')]
        result = coverage(rows)['partitions']
        self.assertEqual(result['light-Z1-2|solid|1-to-25']['points'], 1)
        self.assertEqual(result['light-Z1-2|gas|1-to-25']['points'], 1)

    def test_macro_metrics_give_each_publication_one_vote(self):
        rows = [{'partition': 'p', 'model': 'm', 'publication': 'a', 'medape': .1}] * 100
        rows += [{'partition': 'p', 'model': 'm', 'publication': 'b', 'medape': .3}]
        result = _aggregate(rows)['p']['m']
        self.assertEqual(result['publications'], 2)
        self.assertAlmostEqual(result['mean_publication_medape'], .2)

    def test_prepare_never_calls_prediction_and_cannot_overwrite(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder); self.write(root/'training.csv', [self.row()])
            self.write(root/'reference.csv', [self.row()])
            with patch('gsrim.se_tables.se_for_pair', side_effect=AssertionError('premature prediction')):
                result = prepare(root/'training.csv', root/'reference.csv', root/'freeze')
            self.assertEqual(result['new_reserve_points'], 0)
            self.assertFalse(json.loads((root/'freeze/manifest.json').read_text())['predictions_computed_during_prepare'])
            with self.assertRaises(FileExistsError): prepare(root/'training.csv', root/'reference.csv', root/'freeze')

    def test_empty_reserve_and_tampered_manifest_never_score(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder); self.write(root/'training.csv', [self.row()]); self.write(root/'reference.csv', [self.row()])
            frozen = prepare(root/'training.csv', root/'reference.csv', root/'freeze')
            path = root/'freeze/manifest.json'
            with patch('gsrim.se_tables.se_for_pair', side_effect=AssertionError('empty reserve predicted')):
                with self.assertRaisesRegex(ValueError, 'digest mismatch'):
                    evaluate_reserve(path, 'wrong', root/'missing-lock.json', root/'score.json')
                with self.assertRaisesRegex(ValueError, 'No independently audited'):
                    evaluate_reserve(path, frozen['manifest_sha256'], root/'missing-lock.json', root/'score.json')
            self.assertFalse((root/'score.json').exists())

    def test_new_reserve_rejects_training_alias_and_consumed_papers(self):
        paper = {'doi': '10.1234/training', 'primary_url': 'https://example.org/paper',
                 'method_dependency': 'synthetic fixture', 'source_depth': 'fixture', 'targets': {'Si': {'Si': 1.}}}
        with self.assertRaisesRegex(ValueError, 'already in training'):
            _new_rows([self.row()], [self.row(ref_id='alias', doi='https://doi.org/10.1234/TRAINING')], {'alias': paper})
        paper = {**paper, 'doi': '10.1038/s41598-026-57488-0'}
        with self.assertRaisesRegex(ValueError, 'already in training'):
            _new_rows([], [self.row(ref_id='alias', doi=paper['doi'])], {'alias': paper})

    def test_new_reserve_rejects_normalized_duplicate(self):
        paper = {'doi': '10.1234/new', 'primary_url': 'https://example.org/paper',
                 'method_dependency': 'fixture', 'source_depth': 'fixture', 'targets': {'Si': {'Si': 1.}}}
        with self.assertRaisesRegex(ValueError, 'duplicates'):
            _new_rows([self.row()], [self.row(ref_id='new', doi=paper['doi'], energy='1000', energy_unit='eV/u')], {'new': paper})

    def test_new_model_row_is_never_certified_as_experiment(self):
        paper = {'doi': '10.1234/new', 'primary_url': 'https://example.org/paper',
                 'method_dependency': 'fixture', 'source_depth': 'fixture', 'targets': {'Si': {'Si': 1.}}}
        with self.assertRaisesRegex(ValueError, 'Known-model'):
            _new_rows([], [self.row(ref_id='SRIM2013', doi=paper['doi'])], {'SRIM2013': paper})

    def test_one_shot_reserved_result_and_changed_policy_gate(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            self.write(root/'training.csv', [self.row()])
            self.write(root/'reference.csv', [self.row()])
            self.write(root/'new.csv', [self.row(ref_id='new', doi='10.1234/new', energy='10')])
            spec = {'csv': 'new.csv', 'papers': {'new': {'doi': '10.1234/new',
                    'primary_url': 'https://example.org/fixture', 'method_dependency': 'synthetic test',
                    'source_depth': 'fixture', 'targets': {'Si': {'Si': 1.}}}}}
            (root/'spec.json').write_text(json.dumps(spec))
            prepared = prepare(root/'training.csv', root/'reference.csv', root/'freeze', root/'spec.json')
            policy = root/'policy.json'; policy.write_text('{}')
            lock = {'code_sha256': {p: sha(ROOT/p) for p in LOCK_FILES},
                    'policy_path': str(policy), 'policy_sha256': sha(policy)}
            lockpath = root/'lock.json'; lockpath.write_text(json.dumps(lock))
            pred = (np.asarray([10.2]), 'synthetic', {'quality': 'unassessed'})
            with patch('gsrim.se_tables.se_for_pair', return_value=pred):
                evaluate_reserve(root/'freeze/manifest.json', prepared['manifest_sha256'], lockpath, root/'score.json')
            self.assertTrue(json.loads((root/'score.json').read_text())['reserve_consumed'])
            with self.assertRaises(FileExistsError):
                evaluate_reserve(root/'freeze/manifest.json', prepared['manifest_sha256'], lockpath, root/'score.json')
            policy.write_text('{"changed":true}')
            with patch('gsrim.se_tables.se_for_pair', side_effect=AssertionError('changed policy predicted')):
                with self.assertRaisesRegex(ValueError, 'policy changed'):
                    evaluate_reserve(root/'freeze/manifest.json', prepared['manifest_sha256'], lockpath, root/'score2.json')


if __name__ == '__main__':
    unittest.main()
