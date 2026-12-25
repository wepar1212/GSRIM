"""Blind reserve integrity gates; fixtures are synthetic, not accuracy evidence."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from build.benchmark_accuracy_v04 import RESERVE_PAPERS,prepare,evaluate,sha


class BlindReserveTests(unittest.TestCase):
    def write(self,path,rows):
        with path.open('w',encoding='utf-8',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

    def setup_files(self,folder,training_doi='10.fixture/training'):
        root=Path(folder)
        template={'projectile_name':'He','ion_isotope':'4','target_name':'Fe','phase':'s',
                  'energy':'100','energy_unit':'keV','stopping_power':'1','stopping_unit':'MeV/(mg/cm2)',
                  'ref_id':'training','doi':training_doi,'percentage_error':'3'}
        self.write(root/'training.csv',[{**template,'energy':str(e)} for e in [10,20,40,80]])
        rows=[{**template,'ref_id':ref,'doi':record['doi'],'target_name':next(iter(record['targets']))}
              for ref,record in RESERVE_PAPERS.items()]
        self.write(root/'reference.csv',rows)
        return root

    def test_preparation_never_predicts_and_cannot_overwrite(self):
        with tempfile.TemporaryDirectory() as folder:
            root=self.setup_files(folder)
            with patch('gsrim.se_tables.se_for_pair',side_effect=AssertionError('blind data predicted prematurely')):
                result=prepare(root/'training.csv',root/'reference.csv',root/'reserve')
            digest=sha(root/'reserve/manifest.json')
            self.assertEqual(result['sha256'],digest)
            manifest=json.loads((root/'reserve/manifest.json').read_text(encoding='utf-8'))
            self.assertFalse(manifest['predictions_computed_during_preparation'])
            self.assertEqual(manifest['standard_observations'],3)
            self.assertEqual(manifest['challenge_observations'],1)
            with self.assertRaises(FileExistsError):prepare(root/'training.csv',root/'reference.csv',root/'reserve')
            self.assertEqual(sha(root/'reserve/manifest.json'),digest)

    def test_whole_publication_alias_in_training_blocks_freeze(self):
        with tempfile.TemporaryDirectory() as folder:
            root=self.setup_files(folder,'https://doi.org/10.1016/J.APRADISO.2026.112636')
            with self.assertRaisesRegex(ValueError,'publication already belongs'):
                prepare(root/'training.csv',root/'reference.csv',root/'reserve')

    def test_tampered_manifest_and_incomplete_policy_lock_block_scoring(self):
        with tempfile.TemporaryDirectory() as folder:
            root=self.setup_files(folder)
            prepared=prepare(root/'training.csv',root/'reference.csv',root/'reserve')
            policy=root/'policy.json';policy.write_text('{}',encoding='utf-8')
            lock=root/'lock.json';lock.write_text(json.dumps({'policy_sha256':sha(policy),'code_sha256':{}}),encoding='utf-8')
            with patch('gsrim.se_tables.se_for_pair',side_effect=AssertionError('lock gate bypassed')):
                with self.assertRaisesRegex(ValueError,'pre-prediction frozen digest'):
                    evaluate(root/'reserve/manifest.json','wrong',policy,lock,root/'score')
                with self.assertRaisesRegex(ValueError,'all prediction and evaluation code'):
                    evaluate(root/'reserve/manifest.json',prepared['sha256'],policy,lock,root/'score')
            self.assertFalse((root/'score/accuracy.json').exists())


if __name__=='__main__':unittest.main()
