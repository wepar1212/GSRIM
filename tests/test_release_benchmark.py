"""Benchmark independence gates; fixtures are synthetic, not accuracy evidence."""
import csv
from pathlib import Path
import tempfile
import unittest

from build.benchmark_release_accuracy import benchmark, normalized_doi, normalized_observation


class ReleaseBenchmarkTests(unittest.TestCase):
    def row(self,ref='old-experiment',energy=1.,value=2.,doi='10.fixture/old',target='CF4'):
        return {'projectile_name':'Al','ion_isotope':'26.982','target_name':target,'phase':'g',
                'energy':str(energy),'energy_unit':'keV/u','stopping_power':str(value),
                'stopping_unit':'MeV/(mg/cm2)','stopping_power_converted':str(value),
                'stopping_unit_converted':'MeV/(mg/cm2)','ref_id':ref,'doi':doi,'percentage_error':'7'}

    def write(self,path,rows):
        with path.open('w',newline='',encoding='utf-8') as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

    def test_normalized_identity_and_paired_units(self):
        self.assertEqual(normalized_doi(' https://doi.org/10.FIXTURE/One. '),'10.fixture/one')
        row=self.row();row.update(stopping_power_converted='',stopping_power='2000',stopping_unit='MeV/(g/cm2)')
        result=normalized_observation(row)
        self.assertAlmostEqual(result[3],1000.)
        self.assertAlmostEqual(result[4],2.)

    def test_duplicate_and_unverified_mixture_are_excluded(self):
        training=[self.row(energy=e) for e in [1.,2.,4.,8.]]
        refs=[self.row(ref='Cam2023',doi='10.1016/j.nimb.2023.07.001',energy=e)
              for e in [1.,3.]]
        refs.append(self.row(ref='Cam2023',doi='10.1016/j.nimb.2023.07.001',target='P10',energy=3.))
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);self.write(root/'train.csv',training);self.write(root/'new.csv',refs)
            from gsrim import se_tables
            caches=(se_tables._INDEX_CACHE,se_tables._NIST_CACHE)
            result=benchmark(root/'train.csv',root/'new.csv',root/'out')
            self.assertIs(se_tables._INDEX_CACHE,caches[0])
            self.assertIs(se_tables._NIST_CACHE,caches[1])
        self.assertEqual(result['eligible_observations'],1)
        self.assertEqual(result['excluded']['duplicate_normalized_observation'],1)
        self.assertEqual(result['excluded']['unverified_material_composition:P10'],1)
        self.assertEqual(result['duplicate_matches'][0]['matched_training_refs'],['old-experiment'])

    def test_doi_alias_blocks_entire_publication(self):
        training=[self.row(energy=e,doi='https://doi.org/10.1016/J.NIMB.2023.07.001') for e in [1.,2.,4.,8.]]
        refs=[self.row(ref='Cam2023',doi='10.1016/j.nimb.2023.07.001',energy=3.)]
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);self.write(root/'train.csv',training);self.write(root/'new.csv',refs)
            result=benchmark(root/'train.csv',root/'new.csv',root/'out')
        self.assertEqual(result['eligible_observations'],0)
        self.assertEqual(result['excluded']['publication_identity_in_training'],1)


if __name__=='__main__':
    unittest.main()
