"""Numerical consistency and publication-leakage regression tests."""
import csv
from pathlib import Path
import tempfile
import unittest

import numpy as np

from gsrim.iaea_stopping import load_index, classify_source
from gsrim.se_tables import build_tau
from gsrim.stopping_validation import (normalized_doi, publication_map, publication_id,
    training_curve, evaluate_index, macro_metrics, error_metrics)


class StoppingValidationTests(unittest.TestCase):
    def index(self, rows):
        directory=tempfile.TemporaryDirectory();self.addCleanup(directory.cleanup)
        path=Path(directory.name)/'data.csv'
        fields=sorted({key for row in rows for key in row})
        with path.open('w',encoding='utf-8',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows(rows)
        return load_index(path)

    def rows(self, ref, *, doi='', isotope='', energies=(100,200,400,800), value=1.):
        return [{'projectile_name':'Ar','ion_isotope':isotope,'target_name':'Si','phase':'s',
                 'energy':e,'energy_unit':'eV','stopping_power_converted':value,
                 'stopping_unit_converted':'MeV/(mg/cm2)','ref_id':ref,'doi':doi}
                for e in energies]

    def test_power_law_integral_matches_LS_at_every_node(self):
        e=np.geomspace(3.,5e6,320);k=.07
        actual=build_tau(e,k*np.sqrt(e))
        expected=2*(np.sqrt(e)-np.sqrt(e[0]))/k
        np.testing.assert_allclose(actual,expected,rtol=2e-14,atol=1e-11)
        legacy=np.sum(np.diff(e)*.5*(1/(k*np.sqrt(e[1:]))+1/(k*np.sqrt(e[:-1]))))
        self.assertGreater(legacy/expected[-1]-1,1e-5)

    def test_power_law_slope_one_and_near_one_are_stable(self):
        e=np.geomspace(1.,1e8,53)
        for p in [1.,1.+1e-10,1.-1e-10]:
            actual=build_tau(e,2.*e**p)
            expected=np.log(e)/2 if p==1 else np.expm1((1-p)*np.log(e))/(2*(1-p))
            np.testing.assert_allclose(actual,expected,rtol=2e-14,atol=2e-14)

    def test_constant_stopping_narrow_and_huge_dynamic_ranges(self):
        e=np.array([1e8,np.nextafter(1e8,np.inf)])
        np.testing.assert_allclose(build_tau(e,[2.,2.]),[0.,(e[1]-e[0])/2],rtol=1e-13)
        e=np.array([1e-300,1e300])
        np.testing.assert_allclose(build_tau(e,e),[0.,np.log(1e300)-np.log(1e-300)],rtol=1e-13)
        e=np.array([1.,1e5,1e9])
        np.testing.assert_allclose(build_tau(e,np.full(3,.17)),(e-1.)/.17,rtol=1e-13)
        e=np.array([1e-20,1e20])
        np.testing.assert_allclose(build_tau(e,1/e),[0.,5e39],rtol=1e-13)
        with self.assertRaisesRegex(ValueError,'representable'):
            build_tau([1.,1e308],[1e-308,1e-308])

    def test_known_model_rows_are_quarantined_without_claiming_all_rest_experimental(self):
        rows=self.rows('SRIM2013')+self.rows('MeasuredA')
        index=self.index(rows)
        self.assertEqual(index.accepted_rows,4)
        self.assertEqual(index.excluded_model_references,{'SRIM2013':4})
        self.assertEqual(index.rejected_rows['known calculated/evaluated source'],4)
        self.assertEqual(index['Ar','Si'].sources,('MeasuredA',))
        self.assertEqual(index['Ar','Si'].experiments[0].measurements[0].source_kind,'provider-unspecified')
        self.assertEqual(classify_source({'source_type':'theoretical'})[0],'known-model')
        self.assertEqual(classify_source({'ref_id':'Mao2024','technique':'backscattering',
                                          'citation_reference':'experiment compared against SRIM'})[0],
                         'provider-unspecified')
        self.assertEqual(classify_source({'ref_id':'rtTDDFT-Zhao2024'})[0],'known-model')

    def test_normalized_doi_and_reference_aliases_form_one_global_group(self):
        a=self.rows('A',doi='https://doi.org/10.1234/ABC',isotope='39.948')
        b=self.rows('AliasA',doi='doi:10.1234/abc',isotope='40')
        c=self.rows('B',doi='10.1234/other')
        index=self.index(a+b+c);mapping=publication_map(index)
        experiments=index['Ar','Si'].experiments
        self.assertEqual(normalized_doi('https://doi.org/10.1234/ABC'),'10.1234/abc')
        ids={e.reference:publication_id(e,mapping) for e in experiments}
        self.assertEqual(ids['A'],ids['AliasA']);self.assertNotEqual(ids['A'],ids['B'])
        report=evaluate_index(index,models=('current',))
        self.assertEqual(len(report['folds']),2)
        fold=next(f for f in report['folds'] if 'A' in f['held_references'])
        self.assertEqual(fold['held_references'],['A','AliasA'])
        self.assertEqual(fold['held_isotope_groups'],2)
        self.assertNotIn(fold['held_publication'],fold['training_publications'])

    def test_holdout_never_uses_held_points_for_training_grid_or_gap_extrapolation(self):
        rows=(self.rows('A',energies=(100,150,300,500,800),value=2.)
             +self.rows('B',energies=(100,200),value=1.)
             +self.rows('C',energies=(600,800),value=1.))
        index=self.index(rows);report=evaluate_index(index,models=('current',))
        fold=next(f for f in report['folds'] if f['held_references']==['A'])
        self.assertEqual(fold['held_unique_experiment_energy_points'],5)
        self.assertEqual(fold['training_supported_points'],3)
        self.assertAlmostEqual(fold['training_coverage_fraction'],.6)
        self.assertAlmostEqual(fold['models']['current']['common_support_metrics']['median_absolute_relative_error'],.5)
        series=index['Ar','Si'];mapping=publication_map(index)
        donors=[e for e in series.experiments if e.reference!='A']
        rebuilt=training_curve(series,donors,mapping)
        np.testing.assert_array_equal(rebuilt.energy_ev,[100,200,600,800])

    def test_unknown_id_donors_and_single_publication_do_not_create_validation_evidence(self):
        index=self.index(self.rows('A')+self.rows('unidentified experiment'))
        report=evaluate_index(index)
        self.assertEqual(report['coverage'][0]['publications'],1)
        self.assertEqual(report['coverage'][0]['unknown_identity_groups'],1)
        self.assertFalse(report['folds'])

    def test_publication_candidate_changes_vote_unit_without_changing_production(self):
        rows=(self.rows('A',isotope='39.948',value=9.)
             +self.rows('A',isotope='40',value=9.)
             +self.rows('B',value=1.))
        index=self.index(rows);series=index['Ar','Si'];mapping=publication_map(index)
        original=series.se_ev_a.copy()
        candidate=training_curve(series,list(series.experiments),mapping,weighting='publication-balanced')
        # The isotope-normalized lowest node belongs to A only; compare overlap.
        np.testing.assert_allclose(candidate.se_ev_a[candidate.energy_ev>=100.],3.*2.329*10.)
        np.testing.assert_array_equal(series.se_ev_a,original)

    def test_macro_score_gives_one_vote_per_publication_across_pairs(self):
        def metric(value,n):
            return dict(observations=n,median_absolute_relative_error=value,
                        median_signed_relative_error=value,log_rmse=value)
        result=macro_metrics([('A',metric(.1,1000)),('A',metric(.3,1000)),('B',metric(.8,2))])
        self.assertEqual(result['publications'],2)
        self.assertAlmostEqual(result['mean_publication_median_absolute_relative_error'],.5)

    def test_common_model_summary_uses_identical_folds_and_nonfinite_data_are_not_scores(self):
        rows=self.rows('A')+self.rows('B',value=2.)
        # A transport curve can exist for a non-formula material but analytic
        # composition inference must not invent its Z or mass.
        rows += [{**r,'target_name':'unknown mixture'} for r in self.rows('C')+self.rows('D',value=3.)]
        report=evaluate_index(self.index(rows))
        self.assertGreater(report['summary']['current']['observations'],
                           report['matched_model_summary']['current']['observations'])
        counts={m['observations'] for m in report['matched_model_summary'].values()}
        self.assertEqual(len(counts),1)
        self.assertIsNone(error_metrics([1.],[np.nan]))


if __name__=='__main__':
    unittest.main()
