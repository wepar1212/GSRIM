"""Prevent chemical-looking database labels from silently selecting wrong matter."""
import unittest
from unittest.mock import patch
import numpy as np
from gsrim.iaea_stopping import StoppingSeries
from gsrim.se_tables import se_for_pair
from gsrim.stopping_materials import composition_matches,formula_fractions,matching_materials


class MaterialIdentityTests(unittest.TestCase):
    def test_p10_detector_gas_never_matches_phosphorus(self):
        phosphorus=[('P',15,30.974,1.)]
        for name in ['P10','p10']:
            self.assertIsNone(formula_fractions(name))
            self.assertFalse(composition_matches(name,phosphorus))
        self.assertEqual(matching_materials(phosphorus,['P10'],preferred='P10'),[])
        e=np.array([100.,1000.,10000.,100000.])
        mistaken={('He','P10'):StoppingSeries('He','P10',e,np.full(4,100.),4,('gas reference',))}
        with patch('gsrim.se_tables.iaea_index',return_value=mistaken),patch('gsrim.se_tables.nist_index',return_value={}):
            _,source=se_for_pair('He',2,4.0026,phosphorus,.01,1.,e,target_phase='gas')
        self.assertEqual(source,'BV')

    def test_cluster_structure_requires_an_explicit_material_choice(self):
        carbon=[('C',6,12.011,1.)]
        self.assertEqual(matching_materials(carbon,['C','C60']),['C'])
        self.assertEqual(matching_materials(carbon,['C60']),[])
        self.assertEqual(matching_materials(carbon,['C60'],preferred='C60'),['C60'])


if __name__=='__main__':
    unittest.main()
