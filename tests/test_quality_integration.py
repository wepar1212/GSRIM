"""Ensure public routes really select the explicit quality-aware model."""
import copy
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

from gsrim.project import DEFAULT,validate
from gsrim.iaea_stopping import StoppingIndex,StoppingSeries
from gsrim.simulation import Simulation


class QualityIntegrationTests(unittest.TestCase):
    def test_explicit_policy_project_and_path_validation(self):
        p=copy.deepcopy(DEFAULT);p['physics'].update(stopping='quality-aware',stopping_policy='policies/local.json')
        normalized,_=validate(p)
        self.assertEqual(normalized['physics']['stopping'],'quality-aware')
        for bad in ['',42,False,{},'x'*4097]:
            p['physics']['stopping_policy']=bad
            with self.assertRaisesRegex(ValueError,'stopping_policy'):validate(p)

    def test_previous_engine_cannot_resume_under_new_source_selection(self):
        sim=Simulation(copy.deepcopy(DEFAULT));sim.engine_revision=6
        with self.assertRaisesRegex(ValueError,'Legacy'):sim.start()

    def test_mcp_builder_preserves_phase_and_quality_controls(self):
        from gsrim.mcp_server import _tool_build_project
        result=_tool_build_project({'layers':[{'compound':'Si','phase':'gas','stopping_target':'Si'}],
            'physics':{'stopping':'quality-aware','stopping_policy':'local.json','stopping_grid_nodes':640}})
        p=result['project']
        self.assertEqual(p['physics']['stopping'],'quality-aware')
        self.assertEqual(p['physics']['stopping_policy'],'local.json')
        self.assertEqual(p['layers'][0]['phase'],'gas')
        self.assertEqual(p['layers'][0]['stopping_target'],'Si')

    def test_mcp_lookup_uses_actual_phase_and_returns_provenance(self):
        from gsrim.mcp_server import _tool_stopping
        index=StoppingIndex();e=np.array([100.,200.,400.,800.])
        for phase,value in [('solid',1.),('gas',9.)]:
            s=StoppingSeries('H','Si',e,np.full(4,value),4,('fixture',),phase=phase,reference_density_g_cm3=2.329)
            index.phase_series['H','Si',phase]=s
        index['H','Si']=index.phase_series['H','Si','solid']
        args={'ion':{'symbol':'H','mass_u':1.008},'material':{'compound':'Si','phase':'gas'},'energies_ev':e.tolist()}
        with patch('gsrim.se_tables.iaea_index',return_value=index),patch('gsrim.se_tables.nist_index',return_value={}):
            result=_tool_stopping(args)
        np.testing.assert_allclose(result['se_ev_per_a'],9.)
        self.assertEqual(result['stopping_provenance']['phase'],'gas')


@unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU tests not requested')
class QualityGPUIntegrationTests(unittest.TestCase):
    def test_quality_request_reaches_gpu_prepare_and_is_not_silently_mapped(self):
        from gsrim.se_tables import se_for_pair
        p=copy.deepcopy(DEFAULT);p['physics']['stopping']='quality-aware'
        p['run'].update(ions=4,batch_size=4,mode='ions')
        with tempfile.TemporaryDirectory(prefix='gsrim-quality-integration-') as folder:
            p['physics']['stopping_policy']=str(Path(folder)/'not-generated.json')
            sim=Simulation(p,checkpoint_path=Path(folder)/'checkpoint.npz')
            with patch('gsrim.se_tables.se_for_pair',wraps=se_for_pair) as called:
                sim.start();sim.thread.join(60)
            self.assertFalse(sim.thread.is_alive())
            self.assertEqual(sim.status,'completed',sim.error)
            self.assertTrue(called.call_args_list)
            self.assertTrue(all(c.kwargs['model']=='quality-aware' for c in called.call_args_list))
            self.assertTrue(all(x['requested_model']=='quality-aware' for x in sim.stopping_provenance))
            self.assertTrue(all(x.get('quality')=='unassessed' for x in sim.stopping_provenance))


if __name__=='__main__':unittest.main()
