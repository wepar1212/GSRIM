import unittest
import numpy as np
from gsrim.distribution_metrics import distribution_distance


class DistributionMetricTests(unittest.TestCase):
    def test_identical_tied_endpoints_have_zero_distance(self):
        a=[1,2,2,4];r=distribution_distance(a,list(reversed(a)))
        self.assertEqual(r['ks_distance'],0.)
        self.assertEqual(r['wasserstein1'],0.)

    def test_shift_has_distance_in_physical_units(self):
        r=distribution_distance([1,2],[3,4])
        self.assertEqual(r['ks_distance'],1.)
        self.assertEqual(r['wasserstein1'],2.)
        self.assertEqual(r['sample_quantiles'][2],1.5)
        self.assertFalse(r['is_p_value'])

    def test_unequal_counts_preserve_normalized_empirical_weights(self):
        r=distribution_distance([0,0,1,1],[0,2])
        self.assertEqual(r['ks_distance'],.5)
        self.assertEqual(r['wasserstein1'],.5)

    def test_empty_nonfinite_and_nonvector_samples_are_rejected(self):
        for a in [[],[np.nan],[np.inf],[[1,2]]]:
            with self.assertRaises(ValueError):distribution_distance(a,[1,2])


if __name__=='__main__':unittest.main()
