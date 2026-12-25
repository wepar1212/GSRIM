"""Nested selection, policy provenance and continuous override regressions."""
import copy
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gsrim.iaea_stopping import load_index
from gsrim.se_tables import se_for_pair
from gsrim.stopping_policy import (PARAMETERS,build_policy,calibrate_material,
    apply_decisions,smooth_window,validate_policy,load_policy,source_hashes)
from gsrim.stopping_validation import publication_map,publication_id


class StoppingPolicyTests(unittest.TestCase):
    def index(self,values,aliases=False):
        directory=tempfile.TemporaryDirectory();self.addCleanup(directory.cleanup)
        path=Path(directory.name)/'data.csv'
        rows=[]
        for ref,value in values.items():
            for energy in [100.,200.,400.,800.]:
                rows.append({'projectile_name':'Ar','target_name':'Si','phase':'s',
                    'energy':energy,'energy_unit':'eV','stopping_power_converted':value,
                    'stopping_unit_converted':'MeV/(mg/cm2)','ref_id':ref,
                    'doi':'10.1234/'+('a' if aliases and ref=='AliasA' else ref.casefold())})
        with path.open('w',newline='',encoding='utf-8') as stream:
            w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
        return load_index(path)

    def groups(self,index):
        from collections import defaultdict
        mapping=publication_map(index);series=index['Ar','Si'];groups=defaultdict(list)
        for ex in series.experiments:
            groups[publication_id(ex,mapping)].append(ex)
        return series,groups,mapping

    def test_insufficient_inner_publications_preserve_the_baseline(self):
        index=self.index({'A':1.,'B':2.})
        policy,report=build_policy(index)
        self.assertTrue(all(d['choice'] is None for m in policy['materials'].values() for d in m['decisions']))
        for fold in report['outer_folds']:
            self.assertEqual(fold['selection']['bv_override_nodes'],0)
            self.assertEqual(fold['models']['legacy-direct-or-BV'],fold['models']['nested-quality-aware'])

    def test_outer_held_values_never_enter_inner_selection(self):
        def selection(a):
            index=self.index({'A':a,'B':1.,'C':1.1,'D':.9,'E':1.05})
            series,groups,mapping=self.groups(index)
            excluded=frozenset(['doi:10.1234/a'])
            return calibrate_material(series,groups,mapping,excluded=excluded)
        self.assertEqual(selection(1.),selection(1e8))

    def test_nested_records_remove_outer_id_and_aliases_together(self):
        index=self.index({'A':1.,'AliasA':1.,'B':1.1,'C':.9,'D':1.05},aliases=True)
        policy,report=build_policy(index)
        self.assertEqual(policy['materials']['Ar/Si/solid']['publications'],4)
        fold=next(f for f in report['outer_folds'] if f['held_publication']=='doi:10.1234/a')
        self.assertEqual(fold['held_references'],['A','AliasA'])
        self.assertNotIn(fold['held_publication'],fold['inner_publication_ids'])
        self.assertEqual(fold['outer_training_publications'],3)

    def test_three_publications_warn_outer_has_not_evaluated_final_decision_size(self):
        policy,report=build_policy(self.index({'A':1.,'B':1.1,'C':.9}))
        self.assertEqual(report['outer_folds_below_final_calibration_size'],3)
        self.assertTrue(any(d['choice'] for m in policy['materials'].values() for d in m['decisions']))
        self.assertTrue(all(f['selection']['assessed_nodes']==0 for f in report['outer_folds']))

    def test_finite_support_override_is_positive_continuous_and_leaves_gaps_unchanged(self):
        e=np.array([99.,100.,100.000001,110.,300.,700.,799.99999,800.,801.])
        table=np.full(len(e),10.);analytic=np.ones(len(e));covered=np.ones(len(e),dtype=bool)
        covered[4]=False
        decision={'choice':'biersack-varelas','calibration_energy_per_u_ev':[100.,800.]}
        values,metadata=apply_decisions(e,table,analytic,covered,[decision])
        np.testing.assert_allclose(values[[0,1,7,8]],10.)
        self.assertLess(abs(values[2]-10.),1e-10)
        self.assertEqual(values[4],1.)
        self.assertTrue(np.all(values>0))
        self.assertGreater(metadata['blended_nodes'],0)
        self.assertIn('not certified continuous',metadata['support_boundary_status'])
        window=smooth_window(np.array([100.,100.000001]),100.,800.,.05)
        self.assertLess(abs(window[1]-window[0]),1e-12)

    def test_invalid_or_missing_policy_preserves_legacy_auto_exactly(self):
        index=self.index({'A':1.,'B':1.1,'C':.9})
        energy=np.array([100.,200.,400.,800.])
        args=('Ar',18,39.948,[('Si',14,28.085,1.)],.05,2.329,energy)
        with tempfile.TemporaryDirectory() as folder,patch('gsrim.se_tables.iaea_index',return_value=index):
            expected,source=se_for_pair(*args,model='auto')
            actual,actual_source,metadata=se_for_pair(*args,model='quality-aware',policy_path=Path(folder)/'missing.json',return_metadata=True)
        np.testing.assert_array_equal(actual,expected)
        self.assertEqual(actual_source,source)
        self.assertEqual(metadata['quality'],'unassessed')

    def test_policy_data_code_parameters_and_nested_record_are_bound(self):
        index=self.index({'A':1.,'B':1.1,'C':.9});policy,_=build_policy(index)
        validate_policy(policy,index)
        for field,value in [('training_csv_sha256','0'*64),('source_files_sha256',{}),
                            ('parameters',{}),('nested_evaluation_performed',False)]:
            bad=copy.deepcopy(policy);bad[field]=value
            with self.assertRaises(ValueError):validate_policy(bad,index)
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'bad.json';path.write_text('{bad}',encoding='utf-8')
            document,metadata=load_policy(index,path)
            self.assertIsNone(document);self.assertEqual(metadata['unknown_prior'],'legacy-auto')

    def test_valid_policy_is_applied_only_to_the_declared_direct_material_domain(self):
        index=self.index({'A':1.,'B':1.1,'C':.9});policy,_=build_policy(index)
        policy['materials']['Ar/Si/solid']['decisions']=[{
            'choice':'biersack-varelas','calibration_energy_per_u_ev':[100./39.948,800./39.948]}]
        energy=np.array([100.,200.,400.,800.]);args=('Ar',18,39.948,[('Si',14,28.085,1.)],.05,2.329,energy)
        with tempfile.TemporaryDirectory() as folder,patch('gsrim.se_tables.iaea_index',return_value=index):
            path=Path(folder)/'policy.json';path.write_text(json.dumps(policy),encoding='utf-8')
            baseline,_=se_for_pair(*args,model='auto')
            analytic,_=se_for_pair(*args,model='biersack-varelas')
            actual,source,metadata=se_for_pair(*args,model='quality-aware',policy_path=path,return_metadata=True)
        np.testing.assert_allclose(actual[[0,3]],baseline[[0,3]])
        np.testing.assert_allclose(actual[1:3],analytic[1:3])
        self.assertEqual(metadata['quality'],'publication-cv-assessed')
        self.assertIn('quality-aware-bv-nodes=2/4',source)


if __name__=='__main__':
    unittest.main()
