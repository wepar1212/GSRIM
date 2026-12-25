"""Physical limits, published-reference scale and restricted Bethe extension."""
import unittest
import numpy as np

from gsrim.electronic_stopping import (
    bethe_stopping, light_ion_bethe_extension, mean_excitation_energy,
)
from gsrim.se_tables import se_for_pair


class ElectronicPhysicsV05Tests(unittest.TestCase):
    proton_mass = 1.007276466621
    si = [('Si',14,28.085,1.)]
    n_si = 2.329 / (1.66053906660 * 28.085)

    def test_bethe_high_energy_scale_against_pstar_silicon(self):
        # NIST PSTAR electronic mass stopping, silicon, at 10 and 25 MeV.
        # Agency-model consistency, not independent experimental validation.
        energy = np.array([10.e6,25.e6])
        reference_mass = np.array([34.58,16.95])  # MeV cm^2/g
        stopping = bethe_stopping(1,self.proton_mass,energy,self.n_si,14,173.,
                                 finite_projectile_mass=True)
        np.testing.assert_allclose(stopping/(2.329*.01),reference_mass,rtol=.025)

    def test_finite_projectile_mass_reduces_tmax_and_stopping(self):
        args=(1,self.proton_mass,np.array([1.e6,10.e6,25.e6]),self.n_si,14,173.)
        infinite=bethe_stopping(*args)
        finite=bethe_stopping(*args,finite_projectile_mass=True)
        self.assertTrue(np.all(finite < infinite))
        self.assertTrue(np.all(finite/infinite > .999))

    def test_density_and_explicit_stopping_charge_scaling(self):
        args=(2,4.001506179127,np.array([4.e6,40.e6,100.e6]))
        a=bethe_stopping(*args,self.n_si,14,173.)
        b=bethe_stopping(*args,2*self.n_si,14,173.,effective_charge=1.)
        np.testing.assert_allclose(b,.5*a,rtol=2e-15)
        np.testing.assert_array_equal(bethe_stopping(*args,0.,14,173.),0.)

    def test_input_and_domain_guards(self):
        for energy in [0.,-1.,np.nan,np.inf]:
            with self.subTest(energy=energy),self.assertRaises(ValueError):
                bethe_stopping(1,1.,energy,.05,14,173.)
        for kwargs in [{'effective_charge':2.},{'density_effect':-1.},
                       {'shell_correction':float('nan')},{'finite_projectile_mass':1}]:
            with self.subTest(kwargs=kwargs),self.assertRaises(ValueError):
                bethe_stopping(1,1.,1e6,.05,14,173.,**kwargs)
        with self.assertRaises(ValueError):
            bethe_stopping(1,1.,1e6,-.05,14,173.)

    def test_bethe_low_energy_bracket_is_not_a_complete_transport_model(self):
        self.assertEqual(float(bethe_stopping(1,1.,10.,.05,14,173.)),0.)
        stopping,_=se_for_pair('H',1,self.proton_mass,self.si,self.n_si,2.329,
                               np.array([10.,100.,1000.]),model='bethe')
        self.assertTrue(np.all(stopping > 0))

    def test_extension_preserves_baseline_below_two_mev_per_u_exactly(self):
        for symbol,z,mass in [('H',1,self.proton_mass),('He',2,4.001506179127)]:
            e=np.geomspace(1.,2.e6*mass,501)
            args=(symbol,z,mass,self.si,self.n_si,2.329,e)
            old,_=se_for_pair(*args,model='biersack-varelas')
            new,_=se_for_pair(*args,model='bethe')
            np.testing.assert_array_equal(old,new)

    def test_heavy_ions_keep_bv_without_guessing_an_effective_charge(self):
        for symbol,z,mass in [('B',5,10.81),('Ar',18,39.948),('Xe',54,131.293),('W',74,183.84)]:
            e=np.geomspace(1.,25.e6*mass,201)
            args=(symbol,z,mass,self.si,self.n_si,2.329,e)
            old,_=se_for_pair(*args,model='biersack-varelas')
            new,_,metadata=se_for_pair(*args,model='bethe',return_metadata=True)
            np.testing.assert_array_equal(old,new)
            self.assertIn('heavy-ion-charge-model-unavailable',metadata['bethe_extension_status'])

    def test_missing_published_excitation_energy_keeps_bv(self):
        args=('H',1,self.proton_mass,[('Yb',70,173.04,1.)],.0240133907,6.90,
              np.geomspace(1.,25.e6*self.proton_mass,201))
        old,_=se_for_pair(*args,model='biersack-varelas')
        new,_,metadata=se_for_pair(*args,model='bethe',return_metadata=True)
        np.testing.assert_array_equal(old,new)
        self.assertIn('missing-published-excitation-energy',metadata['bethe_extension_status'])

    def test_full_bethe_compound_matches_elemental_bragg_sum(self):
        species=[('Si',14,28.085,1./3),('O',8,15.999,2./3)]
        e=np.array([5.e6,10.e6,25.e6])*self.proton_mass
        mixture,_=se_for_pair('H',1,self.proton_mass,species,.07,2.2,e,model='bethe')
        separate=sum(f*se_for_pair('H',1,self.proton_mass,[(s,z,m,1.)],.07,2.2,e,
                                   model='bethe')[0] for s,z,m,f in species)
        np.testing.assert_allclose(mixture,separate,rtol=3e-15)

    def test_transition_is_c1_at_both_boundaries(self):
        # Constant baseline isolates the transition. At lower boundary the
        # log slope must be zero; at upper boundary it must match Bethe.
        h=1e-5
        for energy in [2.e6,5.e6]:
            e=energy*np.exp(np.array([-h,0.,h]))
            value,w=light_ion_bethe_extension(e,np.ones(3),1,1.,.05,14,173.)
            slopes=np.diff(np.log(value))/h
            self.assertLess(abs(slopes[1]-slopes[0]),2e-4)
            self.assertTrue(np.all((w>=0)&(w<=1)))


if __name__=='__main__':
    unittest.main()
