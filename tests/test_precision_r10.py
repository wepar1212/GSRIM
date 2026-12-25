"""Revision 10 selection, domain, provenance and CUDA transport checks."""
import copy
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gsrim import pair_physics as pp
from gsrim.iaea_stopping import StoppingSeries, StoppingIndex
from gsrim.merged_stopping import reviewed
from gsrim.project import DEFAULT, validate
from gsrim.se_tables import se_for_pair, iaea_index, build_tau
from gsrim.simulation import Simulation, ENGINE_REVISION

HAS_TABLES = all((pp.DATA/(t+'.npy')).exists() for t in ('nlh','dpass'))
H = ('H',1,1.008,[('Si',14,28.085,1.)],.05,2.329)


class MergedSeries(unittest.TestCase):
    def call(self, e, model='solid-merge', intervals=((200.,400.),(800.,2000.))):
        a=np.array([200.,400.,800.,2000.])
        curve=StoppingSeries('H','Si',a,np.array([1.,1.2,1.5,2.]),4,('test',),
                             phase='solid',reference_density_g_cm3=2.329,support_intervals=intervals)
        with patch('gsrim.se_tables.iaea_index',return_value={('H','Si'):curve}), \
             patch('gsrim.se_tables.nist_index',return_value={('H','Si'):object()}), \
             patch('gsrim.se_tables.get_se_series',return_value=(np.array([1000.,2000.]),np.array([2.,4.]))), \
             patch('gsrim.se_tables.material_phase',return_value='solid'):
            return se_for_pair(*H,np.array(e),model,return_metadata=True)

    def test_merge_selection_gap_and_velocity_tail(self):
        e=[2000.,1000.,999.9999999,800.,600.,400.,200.,50.,3000.]
        a,src,m=self.call(e)
        self.assertTrue(src.startswith('NIST:H/Si+IAEA-low'))
        self.assertEqual(m['data_nodes'],6)
        self.assertEqual(m['nist_nodes'],2)
        self.assertEqual(m['iaea_low_nodes'],4)
        self.assertEqual(m['support_intervals_ev'],[[200.,400.],[800.,2000.]])
        np.testing.assert_allclose(a[[0,1,2,3,5,6,7]],[4.,2.,2.,1.5,1.2,1.,.5])
        self.assertAlmostEqual(a[4],self.call([600.])[0][0],places=12)
        self.assertEqual(self.call(e,'solid-fit')[2]['data_nodes'],2)
        self.assertEqual(self.call(e,'auto')[2]['data_nodes'],2)

    def test_disjoint_bands_never_fill_a_gap_as_data(self):
        _,_,m=self.call([200.,399.,450.,950.,1100.],intervals=((200.,400.),))
        self.assertEqual(m['iaea_low']['join'],'disjoint')
        self.assertEqual(m['data_nodes'],3)
        self.assertEqual(m['support_intervals_ev'],[[200.,400.],[1000.,2000.]])

    def test_quarantine_does_not_mutate_legacy(self):
        raw=StoppingIndex()
        a=np.array([200.,400.,800.,2000.])
        ser=StoppingSeries('H','Si',a,a,4,('Sp1998','Ar1969'),phase='solid')
        raw.phase_series['H','Si','solid']=raw['H','Si']=ser
        self.assertFalse(reviewed(raw))
        self.assertEqual(raw['H','Si'].sources,('Sp1998','Ar1969'))
        self.assertIs(raw.phase_series['H','Si','solid'],ser)

    def test_real_selection(self):
        index=iaea_index()
        if not index or ('H','Si') not in index:
            self.skipTest('No local IAEA H/Si')
        new=reviewed(index)
        self.assertTrue(not any({'Sp1998','Ar1969'} & set(s.sources) for s in new.values()))
        from gsrim.residual_stopping import DATA_SHA
        if index.source_sha256==DATA_SHA:
            self.assertIn('Ar1969',index['H','Si'].sources)

    def test_frozen_app_respects_explicit_checkpoint_directory(self):
        from gsrim import portable
        with tempfile.TemporaryDirectory() as temp, patch.dict(os.environ,{}), \
             patch.object(portable.sys,'executable',str(Path(temp)/'GSRIM.exe')):
            os.environ['GSRIM_RESULTS_DIR']=str(Path(temp)/'explicit')
            portable.configure_storage()
            self.assertEqual(Path(os.environ['GSRIM_RESULTS_DIR']),Path(temp)/'explicit')

    def test_nlh_throttling_respects_small_batches(self):
        from gsrim.simulation import _next_batch
        n=10000
        for _ in range(12):
            n=_next_batch(n,4.,'nlh')
        self.assertEqual(n,4096)
        self.assertEqual(_next_batch(256,4.,'nlh'),256)
        self.assertEqual(_next_batch(256,4.,'table'),128)
        self.assertEqual(_next_batch(10000,2.,'nlh'),10000)

    def test_project_and_mcp_preserve_modes(self):
        from gsrim.mcp_server import _tool_build_project
        for model in ('solid-merge','solid-dpass','solid-calibrated'):
            opts=dict(stopping=model,scattering='nlh',transport='condensed-bohr')
            p=_tool_build_project(dict(layers=[dict(compound='Si')],physics=opts))['project']
            self.assertTrue(opts.items()<=validate(p)[0]['physics'].items())
        self.assertGreater(ENGINE_REVISION,9)
        s=Simulation(DEFAULT)
        s.engine_revision=9
        with self.assertRaisesRegex(ValueError,'Legacy'):
            s.start()

    def test_nonsolids_use_auto_and_do_not_require_optional_data(self):
        for model in ('solid-merge','solid-dpass','solid-calibrated'):
            args=(*H,np.geomspace(1.,1e6,20))
            with patch('gsrim.pair_physics.dpass',side_effect=AssertionError):
                v,src=se_for_pair(*args,model,target_phase='gas')
                a,b=se_for_pair(*args,'auto',target_phase='gas')
                np.testing.assert_array_equal(v,a)
                self.assertEqual(src,b)

    def test_optional_files_reject_corruption(self):
        with tempfile.TemporaryDirectory() as d,patch.object(pp,'DATA',Path(d)):
            with self.assertRaises(FileNotFoundError):
                pp.checked_array('example',(2,),'wrong')
            np.save(Path(d)/'example.npy',np.ones(2))
            with self.assertRaises(ValueError):
                pp.checked_array('example',(2,),'wrong')


@unittest.skipUnless(HAS_TABLES,'Optional R10 numerical tables not installed')
class PairTables(unittest.TestCase):
    def test_symmetry_tail_and_matching_force(self):
        p=pp.coefficients()
        np.testing.assert_array_equal(p,p.transpose(1,0,2))
        self.assertEqual(np.count_nonzero(p[:,:,6]),92**2)
        np.testing.assert_array_equal(pp.pair(11,8)[:6],[.16691,.69924,.13385,27.14183,4.94580,2.70748])
        self.assertIsNone(pp.pair(118,1))
        for z,t in [(1,1),(1,2),(1,14),(8,11),(7,79),(92,92)]:
            c=pp.pair(z,t)
            for r,v in zip(c[6:8],(10.,1.)):
                y=pp.potential(r*np.array([.9999999,1.,1.0000001]),z,t)
                self.assertAlmostEqual(y[1],v,places=9)
                slopes=np.diff(y)
                self.assertTrue((slopes<0).all())
                self.assertAlmostEqual(slopes[0]/slopes[1],1.,delta=2e-5)
            self.assertTrue(np.all(np.diff(pp.potential(np.geomspace(1e-5,10.,512),z,t))<0))

    def test_axes_log_interpolation_density_and_mass(self):
        xs=pp.dpass_cross_section(1,14,np.array([1e3,1e5]))
        np.testing.assert_allclose(xs,[4.6052351,23.12682915])
        self.assertAlmostEqual(pp.dpass_cross_section(14,1,1000.),8.65361118,places=6)
        for bad in (0.,999.,1.1e9,np.nan):
            with self.assertRaises(ValueError):
                pp.dpass_cross_section(1,14,bad)
        with patch('gsrim.se_tables.iaea_index',return_value={}), \
             patch('gsrim.se_tables.nist_index',return_value={}):
            e=np.array([250.,1000.,1.e5])*H[2]
            a,_,m=se_for_pair(*H,e,'solid-dpass',return_metadata=True)
            np.testing.assert_allclose(a[1:],xs*.5)
            self.assertAlmostEqual(a[0]/a[1],.5)
            self.assertEqual(m['data_nodes'],0)
            self.assertEqual(m['dpass_model_nodes'],2)
            for model in ('solid-dpass','solid-calibrated'):
                a,_,m=se_for_pair(*H,e,model,return_metadata=True)
                b=se_for_pair('H',1,2*H[2],H[3],.1,4.658,2*e,model)[0]
                np.testing.assert_allclose(b,2*a,rtol=1e-12)
                self.assertTrue(np.all(np.diff(build_tau(e,a))>0))

    def test_mixture_adds_per_element_cross_sections_and_excludes_unsupported_pairs(self):
        e=np.array([1000.,1e4,1e5])
        with patch('gsrim.se_tables.iaea_index',return_value={}), \
             patch('gsrim.se_tables.nist_index',return_value={}):
            mix=[('Si',14,28.085,1./3),('O',8,15.999,2./3)]
            a,_,m=se_for_pair('H',1,1.,mix,.06,2.2,e,'solid-dpass',return_metadata=True)
            expected=.2*pp.dpass_cross_section(1,14,e)+.4*pp.dpass_cross_section(1,8,e)
            np.testing.assert_allclose(a,expected)
            y,src=se_for_pair('Og',118,294.,mix,.06,2.2,e,'solid-calibrated')
            self.assertEqual(src,'BV')
            self.assertTrue((y>0).all())

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_gpu_cache_guard_and_direct_solver(self):
        from build.check_pair_angles import evaluate
        e=np.array([.002,1.,10.,100.,1e4,1.181e5,5.e7])
        b=np.array([.7,.8,1.1,.007,2.,1.771,1.e-5])
        x,y=evaluate(92,92,e,b)
        ref=pp.pair_angles(e,b,92,92,128)
        for a in [x,y]:
            np.testing.assert_allclose(a,ref,rtol=0,atol=1e-7)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_nlh_mixed_target_checkpoint_and_ledger(self):
        from gsrim.compounds import species_from_element
        p=copy.deepcopy(DEFAULT)
        p['layers'][0].update(name='SiO2',density_g_cm3=2.2,
            species=[species_from_element('Si'),species_from_element('O',2.)])
        p['physics'].update(stopping='solid-calibrated',scattering='nlh',transport='condensed-bohr')
        p['run'].update(ions=512,batch_size=256,mode='cascades',max_events=500000)
        with tempfile.TemporaryDirectory() as td:
            s=Simulation(p,checkpoint_path=Path(td)/'sim.npz')
            s._run()
            self.assertEqual(s.status,'completed',s.error)
            r=np.concatenate(s.records)
            self.assertFalse(r[:,[9,16,23]].any())
            self.assertLess(np.max(np.abs(r[:,4:10].sum(1)/5000.-1.)),1.e-8)
            self.assertIn('NLH',s.stopping_provenance[0]['nuclear_potentials']['Si'])
            self.assertEqual(len(s.stopping_provenance[0]['dpass_residual_sha256']),64)
            self.assertTrue(s.autosave_path.is_file())
