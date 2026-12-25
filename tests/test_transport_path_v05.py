"""CUDA dE/dx segment accuracy against independent analytic power laws."""
import os
import unittest
import numpy as np


@unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU tests not requested')
class PowerLawDeviceTests(unittest.TestCase):
    def check_power(self,power):
        from build.benchmark_transport_path_v05 import evaluate_segments
        e0=np.array([.1,1.,100.,1e6]);e1=e0*10.;s0=np.array([1.,2.,.1,100.])
        f=np.array([.1,.3,.6,.9]);e=e0*np.array([2.,3.,5.,9.]);s1=s0*10.**power
        result=evaluate_segments(e0,e1,s0,s1,e,f)
        np.testing.assert_allclose(result['tau'],result['reference_tau'],rtol=2e-12,atol=1e-12)
        np.testing.assert_allclose(result['back'],e,rtol=2e-13)
        q=1.-power
        if q==0:expected=e0*np.exp(f*np.log(e1/e0))
        else:expected=(e0**q+f*(e1**q-e0**q))**(1/q)
        np.testing.assert_allclose(result['sampled'],expected,rtol=3e-13)

    def test_constant_stopping(self):self.check_power(0.)
    def test_lindhard_velocity_stopping(self):self.check_power(.5)
    def test_linear_energy_stopping_log_limit(self):self.check_power(1.)
    def test_decreasing_and_quadratic_stopping(self):
        self.check_power(-2.);self.check_power(2.)

    def test_near_log_limit_and_zero_path(self):
        from build.benchmark_transport_path_v05 import evaluate_segments
        for power in [1.-1e-10,1.+1e-10]:
            e0=np.array([.1,1000.]);e1=e0*1.05;s0=np.ones(2);s1=(e1/e0)**power
            e=e0*np.array([1.,1.05])
            r=evaluate_segments(e0,e1,s0,s1,e,np.array([0.,1.]))
            np.testing.assert_allclose(r['back'],e,rtol=1e-13)
            np.testing.assert_allclose(r['sampled'],e,rtol=1e-13)
