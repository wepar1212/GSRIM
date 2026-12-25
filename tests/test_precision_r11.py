"""Regression checks for ion-, target- and energy-dependent stopping and scattering."""
import copy
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gsrim import adaptive_stopping as model, pair_physics as pp
from gsrim.compounds import species_from_element
from gsrim.iaea_stopping import StoppingExperiment, StoppingSeries
from gsrim.project import DEFAULT, validate
from gsrim.se_tables import se_for_pair, build_tau
from gsrim.simulation import Simulation, ENGINE_REVISION

HAS_DATA=all((pp.DATA/(k+'.npy')).is_file() for k in ('nlh','nlh-quality','dpass'))
ADAPT=dict(stopping='solid-adaptive',scattering='adaptive',flight='stratified',transport='condensed-bohr')


class Selection(unittest.TestCase):
    def test_three_way_branch_and_preservation_of_defaults(self):
        from gsrim.mcp_server import _tool_build_project
        p=_tool_build_project(dict(layers=[dict(compound='Si')],physics=ADAPT))['project']
        self.assertTrue(ADAPT.items()<=validate(p)[0]['physics'].items())
        self.assertEqual(DEFAULT['physics']['scattering'],'table')
        self.assertEqual(DEFAULT['physics']['stopping'],'iaea')
        self.assertGreaterEqual(ENGINE_REVISION,11)
        s=Simulation(p)
        s.engine_revision=10
        with self.assertRaisesRegex(ValueError,'Legacy'):
            s.start()

    def test_continuous_gate_knots_scalar_order_and_extrapolation(self):
        m=model.load_selector()
        self.assertTrue(np.all(np.diff(model.KNOTS)>0))
        self.assertFalse(m.weight.flags.writeable)
        e=10.**model.KNOTS
        g=lambda v:model.fractions(m.weight,7,14,v)
        np.testing.assert_allclose(g(e[::-1]),m.weight[6,13,::-1],atol=1e-12)
        self.assertLess(g(1e5),.1)
        # log10(E/u)=6 sits halfway between knots 5.8 and 6.2.
        self.assertAlmostEqual(g(1e6),np.mean(m.weight[6,13,7:9]),places=12)
        self.assertGreater(g(10.**6.6),.5)
        self.assertNotEqual(g(1e5),model.fractions(m.weight,2,14,1e5))
        self.assertNotEqual(g(1e5),model.fractions(m.weight,7,79,1e5))
        self.assertEqual(g(1.),g(1.e3))
        self.assertEqual(g(1.e9),g(25.e6))
        for v in e:
            self.assertLess(np.ptp(g(v*np.array([1.-1e-6,1.,1.+1e-6]))),1e-10)
        for v in [0.,np.inf,-1.,np.nan]:
            with self.assertRaises(ValueError):
                g(v)
        for z in [0,93]:
            with self.assertRaises(ValueError):
                model.fractions(m.weight,z,2,1.)

    def test_grid_preserves_base_and_multiple_curves(self):
        from gsrim.grid_refinement import refine
        base=np.geomspace(1.,1.e4,64)
        def first(e,k):
            if k is not None:
                k.append(np.array([5.,5.+1.e-10,212.,2.e4]))
            return np.minimum(e/5.,1.)
        def second(e,k):
            return 2.+np.sin(2.*np.log(e))
        grid,info=refine(base,[first,second],1.e3)
        self.assertTrue(np.isin(base,grid).all())
        self.assertTrue(np.all(np.diff(grid)>0))
        self.assertEqual(info['inserted_knots'],3)
        self.assertFalse(info['capped'])
        self.assertGreater(len(grid),len(base)+3)
        self.assertLessEqual(info['max_midpoint_log_error'],info['log_tolerance'])
        self.assertTrue(np.all(np.diff(build_tau(grid,second(grid,None)))>0))

    def test_neighbours_at_rounded_log_boundaries(self):
        from gsrim.residual_stopping import anchor_residual
        a,b,c,d=np.array([92906000.,1.e8,2.e8,1579402000.])
        x=np.nextafter([a,b,c,d],[0.,np.inf,0.,np.inf])
        values=np.array([.7,1.3,.85,2.1])
        got=anchor_residual(x,np.ones(4),[[a,b],[c,d]],values,np.ones(4))
        np.testing.assert_allclose(got,values,rtol=1.e-13)
        right=np.nextafter(np.nextafter(b,np.inf),np.inf)
        got=anchor_residual(x[1:2],np.ones(1),[[a,b],[right,c]],[1.,1.,4.,1.],np.ones(4))
        self.assertAlmostEqual(got[0],2.,places=12)

    def test_refinement_budget_and_boolean(self):
        from gsrim.grid_refinement import refine
        base=np.geomspace(1.,1.e4,8192)
        a,info=refine(base,[lambda e,k:np.sqrt(e)],1.e3)
        np.testing.assert_array_equal(a,base)
        self.assertTrue(info['capped'])
        from gsrim.mcp_server import _tool_build_project
        p=_tool_build_project(dict(layers=[dict(compound='Si')],physics={'refine_stopping':True}))['project']
        self.assertIs(p['physics']['refine_stopping'],True)
        for invalid in [None,'true',1]:
            p['physics']['refine_stopping']=invalid
            with self.assertRaisesRegex(ValueError,'boolean'):
                validate(p)

    def test_artifact_integrity(self):
        with tempfile.TemporaryDirectory() as root:
            file=Path(root)/'invalid.npz'
            file.write_bytes(b'not a model')
            with patch.object(model,'MODEL_PATH',file):
                with self.assertRaisesRegex(ValueError,'Invalid adaptive'):
                    model.load_selector.__wrapped__()

    def test_unique_reference_weight_on_isotope_grid(self):
        e=np.array([1.,2.,3.,4.])
        def ex(key,energies):
            return StoppingExperiment(key,'solid','',(),energies,np.full_like(energies,8.))
        s=StoppingSeries('N','Si',e*2.,np.full(4,8.),4,('A','B'),phase='solid',
                         experiments=(ex('A',e),ex('A',e),ex('B',e[1:3])))
        a,meta=model.constrain_curve(s,np.ones_like(e),2.)
        self.assertEqual(meta['max_references'],2)
        np.testing.assert_allclose(a,[np.sqrt(8.),4.,4.,np.sqrt(8.)])

    def test_mixture_endpoints(self):
        a=np.array([2.,4.,8.])
        b=np.array([8.,9.,11.])
        np.testing.assert_allclose(model.mix(a,b,np.array([0.,.5,1.])),[2.,6.,11.])

    def test_cold_inner_fit_excludes_each_held_publication(self):
        from build.fit_adaptive_folds import masks, fold_id
        data=dict(publication=np.array(['p1','p1','p2','p3','p4','p5']),
                  pair=np.array(['A','B','B','C','D','E']))
        i,j=fold_id('A'),fold_id('p3')
        train,_=masks(data,'cold',(i,j))
        self.assertFalse(train[[0,1,3]].any())
        self.assertTrue(train.any())
        self.assertFalse(set(data['publication'][train])&{'p1','p3'})

    def test_unsupported_and_gas_paths_do_not_request_tables(self):
        with patch('gsrim.se_tables.iaea_index',return_value={}), \
             patch('gsrim.se_tables.nist_index',return_value={}), \
             patch('gsrim.adaptive_stopping.load_selector',side_effect=AssertionError):
            for sym,z,m,phase in [('Og',118,294.,'solid'),('N',7,14.,'gas')]:
                args=(sym,z,m,[('Si',14,28.,1.)],.05,2.33,np.geomspace(1.,1e6,10))
                v,src=se_for_pair(*args,'solid-adaptive',target_phase=phase)
                base,_=se_for_pair(*args,'auto',target_phase=phase)
                np.testing.assert_array_equal(v,base)
                self.assertEqual(src,'BV')


@unittest.skipUnless(HAS_DATA,'Optional numerical tables not installed')
class AdaptivePhysics(unittest.TestCase):
    def test_grid_resolution_and_metadata(self):
        from build.check_adaptive_resolution import check_pair
        for ion,t in [('N','W'),('Xe','Si'),('Og','Og'),('Kr','Ti')]:
            a=check_pair(ion,t)
            self.assertFalse(a['capped'])
            self.assertLess(a['refined_peak_pct'],.03)
            self.assertLess(a['refined_peak_pct'],a['base_peak_pct'])
        from build.check_element_matrix import fixture
        p=fixture('N','Si')
        p['physics'].update(ADAPT,refine_stopping=True)
        p['ion']['energy_kev']=1000.
        with tempfile.TemporaryDirectory() as d:
            s=Simulation(p,checkpoint_path=Path(d)/'first.npz')
            s._prepare_arrays(np)
            self.assertGreater(s.nse,320)
            self.assertEqual(s.stopping_provenance[0]['grid_refinement']['effective_nodes'],s.nse)
            p['physics']['refine_stopping']=False
            t=Simulation(p,checkpoint_path=Path(d)/'second.npz')
            t._prepare_arrays(np)
            self.assertEqual(t.nse,320)
            self.assertNotEqual(s.stopping_signature,t.stopping_signature)
            np.testing.assert_allclose(s.device_se_G[:,0,np.searchsorted(s.device_se_E,t.device_se_E)],
                                       t.device_se_G[:,0,:],rtol=2.e-13)


    def test_density_isotope_and_per_element_additivity(self):
        with patch('gsrim.se_tables.iaea_index',return_value={}), \
             patch('gsrim.se_tables.nist_index',return_value={}):
            e=np.geomspace(20.,3.e8,125)
            si=('Si',14,28.085,1.)
            o=('O',8,15.999,1.)
            def se(y,sp,m=14.,rho=.05):
                return se_for_pair('N',7,m,sp,rho,2.33,y,'solid-adaptive',return_metadata=True)
            mixture=[(*si[:3],1./3),(*o[:3],2./3)]
            a,_,m=se(e,mixture)
            self.assertEqual([t['target_z'] for t in m['adaptive_routes']],[14,8])
            np.testing.assert_allclose(a,(se(e,[si])[0]+2*se(e,[o])[0])/3.,rtol=1e-12)
            np.testing.assert_allclose(2*a,se(2*e,mixture,28.,.10)[0],rtol=1e-12)
            self.assertTrue(np.all(np.diff(build_tau(e,a))>0.))
            self.assertAlmostEqual(se([1.e4],[si])[0][0],se([1.e5,1.e4,100.],[si])[0][1])

    def test_direct_boundaries_and_intervals(self):
        e=np.array([100.,200.,1000.,2000.])
        y=np.array([1.,1.6,3.,4.])
        exs=tuple(StoppingExperiment(str(i),'solid','',(),e[q],y[q])
                  for i,q in enumerate([slice(0,2),slice(2,4)]))
        tab=StoppingSeries('N','Si',e,y,4,('0','1'),phase='solid',reference_density_g_cm3=2.33,
                           experiments=exs,support_intervals=((100.,200.),(1000.,2000.)))
        from gsrim.iaea_stopping import ATOMIC_MASS
        def call(grid):
            return se_for_pair('N',7,ATOMIC_MASS['N'],[('Si',14,28.085,1.)],.05,2.33,grid,
                               'solid-adaptive',return_metadata=True)
        with patch('gsrim.se_tables.iaea_index',return_value={('N','Si'):tab}):
            y,_,m=call([100.,200.,500.,1000.,2000.])
            self.assertEqual(m['data_nodes'],4)
            self.assertEqual(m['adaptive_outside_nodes'],1)
            self.assertAlmostEqual(call([500.])[0][0],y[2],places=12)
            for x in e:
                v=call(x*np.array([1.-1e-8,1.,1.+1e-8]))[0]
                self.assertLess(np.ptp(v)/v[1],2.e-7)

    def test_nist_preserved_and_mcp_query(self):
        from gsrim.mcp_server import _tool_stopping
        args=dict(ion=dict(symbol='H'),material='Si',energies_kev=[10.,100.,1000.])
        a=_tool_stopping(dict(args,model='solid-adaptive'))
        self.assertIn('adaptive_routes',a['stopping_provenance'])
        if a['source'].startswith('NIST:'):
            np.testing.assert_array_equal(a['se_ev_per_a'],_tool_stopping(args)['se_ev_per_a'])

    def test_pair_quality_and_force_at_both_joins(self):
        lim=pp.fit_limits()
        np.testing.assert_array_equal(lim,lim.T)
        self.assertEqual([int(np.sum(lim==k)) for k in (10,30)],[5476,2669])
        self.assertIsNone(pp.pair(7,22,True))
        self.assertIsNone(pp.pair(7,118,True))
        self.assertEqual(pp.pair(8,11,True)[12],30.)
        self.assertEqual(pp.pair(8,11)[12],10.)
        for z,t in [(7,13),(7,79),(8,11),(92,92)]:
            c=pp.pair(z,t,True)
            for x,k in zip(c[6:8],[c[12],1.]):
                v=pp.potential(x*np.array([1.-1.e-7,1.,1.+1.e-7]),z,t,True)
                self.assertAlmostEqual(v[1],k,places=8)
                self.assertAlmostEqual((v[0]-v[1])/(v[1]-v[2]),1.,delta=1.e-5)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_xe_high_energy_knot_uses_direct_quadrature(self):
        from build.check_pair_angles import evaluate
        c=pp.pair(54,54,True)
        e=np.full(255,600010.)
        b=c[6]*np.sqrt(1.-c[12]/e)*np.exp(np.linspace(-.01,.01,len(e)))
        a,y=evaluate(54,54,e,b,True)
        np.testing.assert_array_equal(a,y)
        np.testing.assert_allclose(y,pp.pair_angles(e,b,54,54,128,adaptive=True),atol=1.e-7,rtol=0.)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_multilayer_and_recoils(self):
        self._layered(False)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_refinement_multilayer_and_recoils(self):
        self._layered(True)

    def _layered(self,refinement):
        p=copy.deepcopy(DEFAULT)
        p['physics']['refine_stopping']=refinement
        p['ion'].update(symbol='N',z=7,mass_u=15.0001089,energy_kev=10.)
        p['layers']=[dict(name=t,phase='solid',density_g_cm3=2.7,thickness_a=h,
                          species=[species_from_element(t)]) for t,h in [('Al',40.),('Ti',1.e4)]]
        p['physics'].update(ADAPT)
        p['run'].update(ions=64,batch_size=64,mode='cascades',max_events=500000)
        with tempfile.TemporaryDirectory() as d:
            s=Simulation(p,checkpoint_path=Path(d)/'test.npz')
            s._run()
            self.assertEqual(s.status,'completed',s.error)
            self.assertEqual(len(s.stopping_provenance),6)
            for item in s.stopping_provenance:
                self.assertEqual(item['adaptive_sha256'],model.MODEL_SHA)
            self.assertEqual(s.stopping_provenance[0]['nuclear_potentials'],
                             {'Al':'NLH-30eV/ZBL-1eV','Ti':'ZBL'})
            a=np.concatenate(s.records)
            self.assertFalse(a[:,[9,16,23]].any())
            self.assertLess(max(abs(a[:,4:10].sum(1)/1.e4-1.)),1.e-8)


if __name__=='__main__':
    unittest.main()
