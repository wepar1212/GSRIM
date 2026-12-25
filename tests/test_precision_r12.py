"""R12 controls for units, ablation, mixtures, screened tails and GPU energy closure."""
import copy
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gsrim import response_stopping as rs
from gsrim.compounds import ELEMENTS, species_from_element
from gsrim.iaea_stopping import StoppingIndex, StoppingSeries, StoppingExperiment, find_iaea_csv
from gsrim.light_ion import transport_table
from gsrim.merged_stopping import reviewed
from gsrim.pair_physics import DATA
from gsrim.project import DEFAULT, validate
from gsrim.screened_tail import screened_moments
from gsrim.se_tables import iaea_index, se_for_pair, build_tau
from gsrim.simulation import Simulation, ENGINE_REVISION


def problem(ion='W',targets=('W',)):
    p=copy.deepcopy(DEFAULT)
    p['ion'].update(symbol=ion,**ELEMENTS[ion],energy_kev=10.)
    p['physics'].update(transport='screened',flight='stratified',stopping='solid-response')
    p['layers']=[dict(name='film',thickness_a=1.e5,phase='solid',density_g_cm3=19.25,
                    species=[species_from_element(t) for t in targets])]
    return p


def curve(ion,targets,grid,model='solid-response',rho=3.21,phase='solid'):
    m=ELEMENTS[ion]['mass_u']
    sp=[(t,ELEMENTS[t]['z'],ELEMENTS[t]['mass_u'],1./len(targets)) for t in targets]
    n=.602214076*rho/sum(s[2]*s[3] for s in sp)
    return se_for_pair(ion,ELEMENTS[ion]['z'],m,sp,n,rho,np.asarray(grid)*m,model,
                       return_metadata=True,target_phase=phase)


class Response(unittest.TestCase):
    def test_apis_preserve_defaults(self):
        from gsrim.mcp_server import _tool_build_project
        p=_tool_build_project(dict(layers=[dict(compound='Si')],physics={
            'transport':'screened','stopping':'solid-response'}))['project']
        self.assertEqual(validate(p)[0]['physics']['transport'],'screened')
        self.assertEqual(DEFAULT['physics']['stopping'],'iaea')
        self.assertGreaterEqual(ENGINE_REVISION,12)

    def test_composition_and_untrained_limits(self):
        bank=rs.load_response()
        self.assertTrue(all(not a.flags.writeable for a in bank))
        x=rs.coefficients(1,((3,.5),(9,.5)))
        self.assertEqual(x[-1],0.)
        self.assertNotEqual(x[6],0.)
        self.assertGreaterEqual(np.min(np.diff(x[:9])),-.35*np.log(10)*.25-1.e-12)
        np.testing.assert_array_equal(rs.coefficients(94,((2,1.),)),np.zeros(len(x)))
        for a in 10.**rs.KNOTS:
            self.assertLess(np.ptp(rs.interpolate(a*np.array([.99999999,1.00000001]),x)),1.e-6)
        with patch.object(rs,'SHA','invalid'):
            with self.assertRaisesRegex(ValueError,'artifact'):
                rs.load_response.__wrapped__()

    def test_robust_guard_uses_all_support(self):
        e=np.arange(1.,6.)
        y=np.array([.01,1.,2.,4.,99.])
        ex=StoppingExperiment('abc','solid','',(),e,y)
        s=StoppingSeries('H','LiF',e*2.,y,5,('abc',),phase='solid',experiments=(ex,))
        result,info=rs.robust_curve(s,np.ones(5),2.)
        self.assertEqual(info['guarded_nodes'],3)
        np.testing.assert_allclose(result[[0,1,2,4]],[1.,1.,np.sqrt(2.),1.])
        self.assertTrue(1.<result[3]<2.)

    @unittest.skipUnless(find_iaea_csv() is not None,'IAEA data not installed')
    def test_gan_correction_pinned_non_mutating(self):
        original=reviewed(iaea_index())
        if original.source_sha256!=rs.DATA_SHA:
            self.skipTest('different IAEA release')
        old=original['H','GaN']
        raw=old.se_ev_a.copy()
        fixed=rs.corrected_index(original)
        self.assertIsNot(fixed,original)
        self.assertIs(fixed,rs.corrected_index(fixed))
        self.assertIs(fixed['H','InP'],original['H','InP'])
        self.assertIs(fixed['H','GaN'],fixed.phase_series['H','GaN','solid'])
        np.testing.assert_array_equal(raw,old.se_ev_a)
        np.testing.assert_allclose(raw*rs.GAN_FACTOR,fixed['H','GaN'].se_ev_a)
        idx=StoppingIndex()
        idx.phase_series.update(original.phase_series)
        self.assertIs(rs.corrected_index(idx),idx)

    @unittest.skipUnless((DATA/'dpass.npy').is_file(),'DPASS not installed')
    def test_selective_chemistry_is_grid_and_order_independent(self):
        v=np.geomspace(10.,2.e7,79)
        y,_,meta=curve('Se',['Si','C'],v)
        b,_,_=curve('Se',['C','Si'],v[::-1])
        np.testing.assert_allclose(y,b[::-1],rtol=1.e-12)
        self.assertTrue(np.all(np.diff(build_tau(v,y))>0))
        self.assertEqual(meta['response_route'],'compound')
        for ion,ts in [('H',['Li','F']),('Se',['Si','C']),('He',['Si'])]:
            y=curve(ion,ts,v)[0]
            np.testing.assert_allclose(y[12],curve(ion,ts,v[12:13])[0][0],rtol=5.e-12)
        a=curve('N',['Ag'],v)
        self.assertEqual(a[2]['response_route'],'adaptive')
        np.testing.assert_array_equal(a[0],curve('N',['Ag'],v,'solid-adaptive')[0])
        np.testing.assert_array_equal(curve('N',['Ag'],v,phase='gas')[0],
                                      curve('N',['Ag'],v,'auto',phase='gas')[0])

    @unittest.skipUnless((DATA/'dpass.npy').is_file(),'DPASS not installed')
    def test_response_refinement_includes_isotope_scaled_knots(self):
        knots=[]
        m=3.01602932
        _,_,meta=se_for_pair('He',2,m,[('U',92,238.,1./3.),('O',8,16.,2./3.)],
                    .05,10.,np.geomspace(1.,1.e7,320),'solid-response',
                    return_metadata=True,refinement_knots=knots)
        self.assertTrue(np.isin(m*10.**rs.KNOTS,np.concatenate(knots)).all())
        self.assertEqual(meta['response_route'],'compound')

    def test_screened_outer_disk_and_weak_transfer(self):
        p,t=validate(problem())
        e=np.geomspace(10.,1.e6,28)
        flags,m=transport_table(p,t,e)
        self.assertEqual(flags,5)
        self.assertTrue((m[0,:,0]>=1.).all() and (m[0,:,0]>1.).any())
        self.assertTrue((m[0,:,1:3]>0.).all())
        self.assertFalse(m[0,:,3].any())
        layer=t.layers[0]
        r=(3./(4.*np.pi*layer.number_density_a3))**(1./3.)
        direct=screened_moments(e,p['ion']['mass_u'],74,layer,r,'quadrature',32)
        np.testing.assert_allclose(m[0],np.column_stack((direct,np.zeros(len(e)))),rtol=.02,atol=1.e-10)
        with self.assertRaises(ValueError):
            screened_moments(np.array([0.]),184.,74,layer,r)
        p['physics']['transport']='condensed-bohr'
        self.assertEqual(transport_table(p,t,e)[0],0)

    def test_light_retains_condensed_and_mixture_uses_common_radius(self):
        e=np.geomspace(1.,1.e6,21)
        p,t=validate(problem('He',('Si','C')))
        flags,m=transport_table(p,t,e)
        p['physics']['transport']='condensed-bohr'
        self.assertEqual(flags,3)
        np.testing.assert_array_equal(m,transport_table(p,t,e)[1])
        p,t=validate(problem('Se',('Si','C')))
        m=transport_table(p,t,e)[1]
        p,t=validate(problem('Se',('C','Si')))
        np.testing.assert_allclose(m,transport_table(p,t,e)[1],rtol=2.e-12)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_compound_cascade_and_multilayer(self):
        p=problem('Se',('Si','C'))
        p['physics']['refine_stopping']=True
        p['layers'][0].update(thickness_a=80.,density_g_cm3=3.21)
        p['layers']+=problem()['layers']
        p['run'].update(ions=96,batch_size=48,mode='cascades',max_events=500000)
        with tempfile.TemporaryDirectory() as d:
            s=Simulation(p,checkpoint_path=Path(d)/'screen.npz')
            s._run()
            self.assertEqual(s.status,'completed',s.error)
            a=np.concatenate(s.records)
            self.assertTrue((a[:,20]>0.).any())
            self.assertFalse(a[:,[9,16,23]].any())
            self.assertLess(max(abs(a[:,4:10].sum(1)/10000.-1.)),1.e-8)
            self.assertEqual(len(s.stopping_provenance),8)
            for meta in s.stopping_provenance:
                self.assertEqual(meta['response_route'],('compound','adaptive')[meta['layer_index']])
