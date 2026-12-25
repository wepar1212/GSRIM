"""Unit and integration controls for optical flights and conditional slow stopping."""
import os
import unittest
from unittest.mock import patch

import numpy as np

from build.check_optical_flight import analytic,compare,interfaces,split_project,tracked_interface,check_grid
from gsrim.compounds import ELEMENTS
from gsrim.friction import apply,channel
from gsrim.iaea_stopping import find_iaea_csv,StoppingIndex,ATOMIC_MASS
from gsrim.local_stopping import local_index,GLASS,OXYNITRIDE
from gsrim.merged_stopping import reviewed
from gsrim.optical_transport import ordered_layers,paths,virtual_boundaries
from gsrim.pair_physics import DATA
from gsrim.project import validate,DEFAULT
from gsrim.residual_stopping import DATA_SHA
from gsrim.response_stopping import corrected_index
from gsrim.se_tables import iaea_index,se_for_pair,nist_index
from gsrim.stopping_materials import formula_fractions


def sample(ion,target,v,model,phase='solid',knots=None):
    f=formula_fractions(target)
    parts=[(t,ELEMENTS[t]['z'],ATOMIC_MASS[t],x) for t,x in f.items()]
    rho=2.3
    n=.602214076*rho/sum(m*x for _,_,m,x in parts)
    mass=ATOMIC_MASS[ion]
    return se_for_pair(ion,ELEMENTS[ion]['z'],mass,parts,n,rho,np.asarray(v)*mass,
                       model,target_name=target,target_phase=phase,return_metadata=True,
                       refinement_knots=knots)


class Optical(unittest.TestCase):
    def test_modes(self):
        from gsrim.mcp_server import _tool_build_project
        for k in ('solid-local','solid-friction'):
            p=_tool_build_project(dict(layers=[dict(compound='Si')],physics={
                'transport':'optical','stopping':k}))['project']
            self.assertEqual(validate(p)[0]['physics']['stopping'],k)
        self.assertEqual(DEFAULT['physics']['stopping'],'iaea')

    def test_equivalent_stoichiometries(self):
        p=split_project('ions',2,16,compound=True)
        layers=ordered_layers(validate(p)[1]).layers
        self.assertEqual(layers[0].stoichiometry,layers[1].stoichiometry)
        p['layers'][1]['species'][0]['amount']*=1.000001
        layers=ordered_layers(validate(p)[1]).layers
        self.assertNotEqual(layers[0].stoichiometry,layers[1].stoichiometry)

    def test_only_merge_identical_media(self):
        def flags(f=13,n=(.1,.1),s=None):
            return virtual_boundaries(f,n,np.ones((2,1)),s if s is not None else
                    np.ones((2,2,4)),np.ones((2,6,4)))
        self.assertEqual(flags(),13|65536)
        self.assertFalse(flags(13|256)&65536)
        self.assertFalse(flags(n=(.1,.11))&65536)
        table=np.ones((2,2,4))
        table[1,1,3]=1.1
        self.assertFalse(flags(s=table)&65536)

    def test_primitives(self):
        _,medium=validate(split_project('ions',1,16))
        e=np.geomspace(8.,1.e6,81)
        m=np.zeros((1,len(e),4))
        m[0,:,0]=1.
        m[0,:,1]=np.sqrt(e)
        t=paths(e,2.*np.sqrt(e[None,:]),m,medium,1.)
        np.testing.assert_allclose(t[0,1],2.*(np.sqrt(e)-np.sqrt(e[0]))/3.)
        np.testing.assert_allclose(t[0,4],1./3.)
        m[0,0,0]=.99
        with self.assertRaises(ValueError):
            paths(e,np.sqrt(e[None,:]),m,medium,1.)

    def test_interpolation(self):
        report=check_grid('Ar',2.,True)
        self.assertFalse(report['grid']['capped'])
        self.assertLess(max(report['peak']),5.e-4)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU checks not requested')
    def test_closed_form_and_interfaces(self):
        self.assertLess(max(analytic(512)['scaled_error']),1.e-9)
        self.assertEqual(interfaces()['tie'][0],0)
        self.assertGreater(tracked_interface()['0.04']['reversed'],0)

    @unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1' and (DATA/'dpass.npy').is_file(),'GPU with DPASS required')
    def test_grazing_multilayer(self):
        for ion,kev,mode in [('He',500.,'ions'),('Xe',10.,'cascades')]:
            report=compare(mode,64,'stratified',ion=ion,energy=kev,compound=True,angle=80.)
            self.assertEqual(report['different_records'],0)
            self.assertGreater(report['nonzero_soft'],0)


class Corrections(unittest.TestCase):
    def test_transfer_bounds(self):
        from gsrim.friction import KNOTS
        self.assertIsNone(channel('H',dict(O=.5,F=.5))[0])
        self.assertIsNone(channel('He',dict(O=.5,Si=.5))[0])
        idx=StoppingIndex()
        idx.source_sha256=DATA_SHA
        base=np.ones(3)
        group={('anion','O'):[('SiO2','paper',np.ones_like(KNOTS),np.zeros_like(KNOTS))]}
        with patch('gsrim.friction.observations',return_value=group):
            y,src,meta=apply(idx,'H',[('Og',118,294.,.5),('O',8,16.,.5)],.06,
                            np.array([100.,1000.,5000.]),1.,base,'test',{},None)
            np.testing.assert_array_equal(y,base)
            self.assertNotIn('friction',meta)
            for f in [1.e-12,1.e-6,.9999999]:
                y,_,_=apply(idx,'H',[('Cu',29,63.,1.-f),('O',8,16.,f)],.06,
                          np.array([100.,1000.,5000.]),1.,base,'test',{},None)
                np.testing.assert_array_equal(y,base)

    @unittest.skipUnless(find_iaea_csv() is not None,'IAEA data not installed')
    def test_material_and_unit_audit(self):
        old=corrected_index(reviewed(iaea_index()))
        if old.source_sha256!=DATA_SHA:
            self.skipTest('different source release')
        new=local_index(old)
        self.assertEqual(len(new.local_changes),7)
        silver=local_index(old,electronic_only=True)
        self.assertEqual(len(silver.local_changes),9)
        for ion in ('H','He'):
            self.assertNotIn('Te1957',silver[ion,'Ag'].sources)
            self.assertIn('Te1957',new[ion,'Ag'].sources)
            self.assertIn('Te1957',old[ion,'Ag'].sources)
        self.assertIs(local_index(new),new)
        self.assertIs(local_index(old),new)
        self.assertIn(('Ar','ZnP'),old)
        self.assertNotIn(('Ar','ZnP'),new)
        self.assertEqual(new['Ar',GLASS].sources,('Gew2018',))
        self.assertEqual(new['He',OXYNITRIDE].sources,('CF2000',))
        self.assertEqual(new['He','TiN'].sources,('Sor2017',))
        for target in ('Sm','ZnSe','Sc2O3'):
            self.assertIn(('H',target),old)
            self.assertNotIn(('H',target),new)
        for target,scale in [('HoF3',.2668400),('NdF3',.2903548)]:
            np.testing.assert_allclose(new['H',target].se_ev_a/old['H',target].se_ev_a,
                                       scale,rtol=2.e-6)

    @unittest.skipUnless((DATA/'dpass.npy').is_file() and find_iaea_csv() is not None,'data required')
    def test_local_transition_and_domain(self):
        if not nist_index() or iaea_index().source_sha256!=DATA_SHA:
            self.skipTest('NIST and pinned IAEA tables required')
        grid=np.array([500.,999.99999,1000.00001,24999.9999,25000.0001,1.e6])
        knots=[]
        y,src,meta=sample('He','LiF',grid,'solid-local',knots=knots)
        self.assertIn('local_curve',meta)
        self.assertNotIn('iaea_low',meta)
        self.assertTrue(np.isin(meta['transition_ev'],np.concatenate(knots)).all())
        self.assertLess(max(abs(np.log(y[[1,3]]/y[[2,4]]))),1.e-6)
        old=sample('He','LiF',grid,'solid-response')[0]
        np.testing.assert_array_equal(old[-2:],y[-2:])
        for k in ('solid-local','solid-friction'):
            gas=sample('H','Si',grid,k,'gas')[0]
            np.testing.assert_array_equal(gas,sample('H','Si',grid,'auto','gas')[0])

    @unittest.skipUnless((DATA/'dpass.npy').is_file() and find_iaea_csv() is not None,'data required')
    def test_friction_energy_and_support(self):
        if iaea_index().source_sha256!=DATA_SHA:
            self.skipTest('different source release')
        e=np.array([100.,500.,1000.,3999.99999,4000.,10000.])
        knots=[]
        y,src,meta=sample('H','SiO2',e,'solid-friction',knots=knots)
        self.assertIn('friction',meta)
        self.assertTrue(np.isfinite(y).all() and np.all(y>0.))
        self.assertLess(abs(y[3]/y[4]-1.),1.e-6)
        ref=sample('H','SiO2',e,'solid-response')[0]
        np.testing.assert_array_equal(y[-2:],ref[-2:])
        np.testing.assert_allclose(y[1],sample('H','SiO2',[500.],'solid-friction')[0][0],rtol=1.e-12)
        heavy=sample('Xe','Si',e,'solid-friction')[0]
        np.testing.assert_array_equal(heavy,sample('Xe','Si',e,'solid-response')[0])
