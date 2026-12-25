"""Physics and regression checks for Revision 9. No proprietary input required."""
import copy
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gsrim.compounds import species_from_element
from gsrim.iaea_stopping import StoppingSeries
from gsrim.light_ion import soft_moments, bohr_variance_rate, transport_table
from gsrim.project import DEFAULT, validate
from gsrim.residual_stopping import anchor_residual, solid_factor
from gsrim.se_tables import se_for_pair, build_tau
from gsrim.simulation import Simulation, ENGINE_REVISION


class PrecisionTests(unittest.TestCase):
    def test_energy_defaults_csv_matches_all_runtime_records(self):
        import csv
        from gsrim.element_defaults import ELEMENT_RECORDS, BINDING_FIELDS
        path=Path(__file__).parents[1]/'docs/element-defaults.csv'
        with path.open(encoding='utf-8-sig',newline='') as f:
            entries=list(csv.reader(f))[1:]
        self.assertEqual(len(entries),118)
        self.assertEqual({r[0] for r in entries},set(ELEMENT_RECORDS))
        for sym,z,ed,el,es,*sources in entries:
            x=ELEMENT_RECORDS[sym]
            self.assertEqual(int(z),x['z'])
            self.assertEqual(list(map(float,(ed,el,es))),[x[k] for k in BINDING_FIELDS])
            self.assertEqual(sources,[x['sources'][k] for k in BINDING_FIELDS])

    def test_star_import_rejects_inconsistent_columns_and_preserves_valid_file(self):
        from build.fetch_nist_stopping import fetch_one
        header='<pre>PROTON STOPPING POWER AND RANGE\nSILICON\nSTOP(e)\n'
        body=''.join(f'{t}.00E+00 2.00E+00 1.00E+00 3.00E+00 1.00E-01 8.00E-02\n'
                     for t in range(1,7))
        with tempfile.TemporaryDirectory() as directory:
            job=('PSTAR','Si','014',Path(directory))
            good=header+body+'</pre>'
            with patch('build.fetch_nist_stopping.retrieve',return_value=good):
                record=fetch_one(job)
                self.assertEqual(record['n'],6)
            for bad in (good.replace('SILICON','BERYLLIUM'),good.replace('3.00E+00','4.00E+00'),
                        good.replace('8.00E-02','5.00E-01'),header+'</pre>'):
                with patch('build.fetch_nist_stopping.retrieve',return_value=bad):
                    with self.assertRaises(ValueError):
                        fetch_one(job)
                self.assertEqual(Path(record['file']).read_text('utf8'),good)

    def test_bounded_slow_collision_root_and_reference_integral(self):
        from gsrim.scatter_table import _theta_quadrature
        from build.check_scatter_r9 import reference
        e=np.geomspace(1.e-9,1.e8,96)
        r=np.geomspace(64.,1.e-6,96)
        np.testing.assert_allclose(_theta_quadrature(e,r,128),reference(e,r,160),rtol=0.,atol=1.e-8)
        with self.assertRaises(ValueError):
            _theta_quadrature(np.array([0.]),r[:1])

    def test_no_change_to_default_model_or_transport(self):
        p, target = validate(DEFAULT)
        self.assertEqual(p['physics']['stopping'], 'iaea')
        self.assertEqual(transport_table(p, target, np.geomspace(1.,1e6,32))[0], 0)
        for field in ['transport','flight','stopping']:
            bad = copy.deepcopy(p)
            bad['physics'][field] = 'not-a-model'
            with self.assertRaises(ValueError):
                validate(bad)

    def test_transuranium_requires_consistent_identity_and_no_learned_extrapolation(self):
        p = copy.deepcopy(DEFAULT)
        p['ion'].update(symbol='Og', z=118, mass_u=294.21392)
        p['layers'][0]['species'] = [species_from_element('Np')]
        p['physics'].update(stopping='solid-fit', transport='condensed-bohr')
        p,target=validate(p)
        e = np.geomspace(.1,25e6,33)
        self.assertEqual(transport_table(p, target, e)[0], 0)
        args=('Og',118,294.21392,[('Np',93,237.0481736,1.)],.05,10.,e)
        with patch('gsrim.se_tables.iaea_index',return_value={}):
            v,src,meta = se_for_pair(*args,'solid-fit',return_metadata=True)
            self.assertEqual(src,'BV')
            self.assertNotIn('solid_fit_sha256',meta)
            np.testing.assert_array_equal(v,se_for_pair(*args,'biersack-varelas')[0])
            self.assertTrue(np.all(np.diff(build_tau(e,v))>0))
        p['ion']['z']=117
        with self.assertRaises(ValueError):
            validate(p)

    def test_learned_velocity_and_density_scaling_and_slow_heavy_limit(self):
        e=np.geomspace(10.,1e7,90)
        target=[('Si',14,28.085,1.)]
        with patch('gsrim.se_tables.iaea_index',return_value={}):
            a,_,meta=se_for_pair('Ar',18,40.,target,.05,2.,e,'solid-fit',return_metadata=True)
            b,_=se_for_pair('Ar',18,36.,target,.1,4.,e*.9,'solid-fit')
            np.testing.assert_allclose(b,2.*a,rtol=1e-12)
            self.assertEqual(len(meta['solid_fit_sha256']),64)
            np.testing.assert_array_equal(solid_factor(18,14,e[e<=1000]),1.)
            self.assertGreater(abs(solid_factor(18,14,np.array([1.e5]))[0]-1.),.01)

    def test_gas_falls_back_to_unmodified_auto(self):
        args=('Ar',18,39.948,[('Si',14,28.085,1.)],.05,2.329,np.array([5.e6]))
        with patch('gsrim.se_tables.iaea_index',return_value={}):
            a=se_for_pair(*args,'solid-fit',target_phase='gas')
            b=se_for_pair(*args,'auto',target_phase='gas')
            self.assertEqual(a[1],b[1])
            np.testing.assert_array_equal(a[0],b[0])

    def test_two_sided_gap_and_unsorted_queries(self):
        e=np.array([1.e2,1.e-1,1.e3,1.e6])
        ans=anchor_residual(e,np.ones_like(e),[(1.,10.),(1.e3,1.e4)],
                            [2.,2.,.5,.5],[1.]*4)
        np.testing.assert_allclose(ans,[1.,2**.1,1.,.5**.01],rtol=1.e-12)

    def test_table_nodes_unchanged_and_edges_independent_of_probe_grid(self):
        grid=np.array([1.e5,2.e5,1.e6,2.e6])
        tab=np.array([20.,40.,25.,50.])
        ser=StoppingSeries('Ar','Si',grid,tab,4,('fixture',),phase='solid',
                           reference_density_g_cm3=2., support_intervals=((1.e5,2.e5),(1.e6,2.e6)))
        args=('Ar',18,39.948,[('Si',14,28.085,1.)],.05,2.)
        with patch('gsrim.se_tables.iaea_index',return_value={('Ar','Si'):ser}):
            # Use the project mass exactly, independent of its rounded display.
            from gsrim.iaea_stopping import ATOMIC_MASS
            args=('Ar',18,ATOMIC_MASS['Ar'],*args[3:])
            probe=np.r_[grid,5.e5,2.e5*(1+1e-9),1.e5*(1-1e-9)]
            a,_,meta=se_for_pair(*args,probe,'solid-fit',return_metadata=True)
            self.assertEqual(meta['data_nodes'],4)
            self.assertEqual(meta['fallback_nodes'],3)
            np.testing.assert_allclose(a[:4],tab)
            np.testing.assert_allclose(a[-2:],[40.,20.],rtol=1.e-7)
            np.testing.assert_allclose(a[4:],se_for_pair(*args,probe[4:],'solid-fit')[0])

    def test_soft_band_quadrature_and_zero_limit(self):
        layer=validate(DEFAULT)[1].layers[0]
        e=np.array([1.e4,1.e5,1.e6,2.5e7])
        low=soft_moments(e,1.00782,1,layer,1.68,order=32)
        high=soft_moments(e,1.00782,1,layer,1.68,order=80)
        np.testing.assert_allclose(low,high,rtol=1.e-5,atol=1.e-13)
        np.testing.assert_array_equal(low[0],[1.,0.,0.])
        self.assertTrue((low[1:,1:]>0).all())
        self.assertTrue((np.diff(low[:,0])<0).all())

    def test_free_electron_variance_units(self):
        e=np.array([2.e6,5.e6])
        a=bohr_variance_rate(e,1.,1,.7)
        b=bohr_variance_rate(e,1.,2,1.4)
        np.testing.assert_allclose(b,8*a)
        self.assertTrue(1800<a[0]<1850)

    def test_mcp_controls(self):
        from gsrim.mcp_server import _tool_build_project
        physics=dict(transport='condensed-bohr',flight='stratified',stopping='solid-fit')
        p=_tool_build_project(dict(layers=[dict(compound='Si')],physics=physics))['project']
        for k,v in physics.items():
            self.assertEqual(p['physics'][k],v)

    def test_legacy_revision_read_only(self):
        self.assertGreater(ENGINE_REVISION,8)
        sim=Simulation(DEFAULT)
        sim.engine_revision=8
        with self.assertRaisesRegex(ValueError,'Legacy'):
            sim.start()


@unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
class PrecisionGPU(unittest.TestCase):
    def test_production_scattering_grid_interior_and_edges(self):
        from build.check_scatter_r9 import evaluate,reference
        from gsrim.scatter_table import load_cached_or_build
        rng=np.random.default_rng(505)
        eps=np.r_[2.953952719e-9,490999.244574,6.807511137e-8,10**rng.uniform(-9.,8.,2048)]
        rho=np.r_[63.490772028,1.013914696e-6,59.168828046,10**rng.uniform(-6.,np.log10(64.),2048)]
        v=evaluate(eps,rho,load_cached_or_build())
        np.testing.assert_allclose(v,reference(eps,rho,160),rtol=0.,atol=2.e-8)

    def run_sample(self, p):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'test.npz'
            sim=Simulation(p, checkpoint_path=path)
            sim.start()
            sim.thread.join(100)
            self.assertEqual(sim.status,'completed',sim.error)
            r=np.concatenate(sim.records)
            np.testing.assert_array_equal(r,Simulation.load_checkpoint(path).records[0])
            self.assertFalse(np.any(r[:,[9,16,23]]))
            np.testing.assert_allclose(r[:,4:10].sum(axis=1),p['ion']['energy_kev']*1e3,rtol=1.e-9)
            self.assertAlmostEqual(float(sim.hist[1].sum()),float(r[:,[4,6]].sum()),delta=1.e-6*r[:,4].sum())
            self.assertAlmostEqual(float(sim.hist[2].sum()),float(r[:,[5,7]].sum()),delta=1.e-6*r[:,5].sum())
            return r

    def test_cascade_bounded_depth_preserves_primary(self):
        p=copy.deepcopy(DEFAULT)
        p['ion'].update(symbol='Xe',z=54,mass_u=131.29,energy_kev=100.)
        p['run'].update(ions=64,batch_size=64,cutoff_ev=1.,seed=41421)
        p['physics'].update(flight='stratified',stopping='solid-fit')
        cascade=self.run_sample(p)
        self.assertGreater(cascade[:,22].max(),1)
        self.assertLessEqual(cascade[:,22].max(),18)
        p['run']['mode']='ions'
        ions=self.run_sample(p)
        np.testing.assert_array_equal(cascade[:,:4],ions[:,:4])

    def test_high_energy_hydrogen_and_repeatable_loss_stream(self):
        p=copy.deepcopy(DEFAULT)
        p['ion'].update(symbol='H',z=1,mass_u=1.00782,energy_kev=25000.)
        p['layers'][0]['thickness_a']=1.e8
        p['run'].update(ions=64,batch_size=64,mode='ions')
        p['physics'].update(transport='condensed-bohr',flight='stratified',stopping='solid-fit')
        a=self.run_sample(p)
        self.assertGreater(a[:,20].mean(),0)
        self.assertGreater(a[:,21].mean(),0)
        self.assertLess(a[:,10].max(),100000.)
        p['run']['batch_size']=32
        np.testing.assert_array_equal(a,self.run_sample(p))

    def test_gamma_moments_on_both_sides_of_unit_shape(self):
        from gsrim.scattering import backend
        cp=backend('gpu')
        source=(Path(__file__).parents[1]/'gsrim/kernels/transport.cu').read_text('utf8')
        kernel=cp.RawKernel(source+'''
        extern "C" __global__ void draw(double* out) {
            int i=blockIdx.x*blockDim.x+threadIdx.x;
            unsigned long long state=init_seed(i);
            out[i]=gamma_loss(i%2==0 ? 5. : 400., 20., state);
        }''','draw',options=('--std=c++11',))
        arr=cp.empty(512*1024,dtype=cp.float64)
        kernel((1024,),(512,),(arr,))
        samples=arr.get().reshape(-1,2)
        self.assertTrue((samples>=0).all())
        np.testing.assert_allclose(samples.mean(0),[5.,400.],rtol=.02)
        np.testing.assert_allclose(samples.var(0),[100.,8000.],rtol=.04)
