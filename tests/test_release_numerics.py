"""Convergence controls and revision isolation for the 0.3 research release."""
import copy
import os
from pathlib import Path
import tempfile
import unittest

from gsrim.project import DEFAULT,validate
from gsrim.simulation import Simulation
from gsrim.validation import convergence_stopping_grid


class ResolutionContractTests(unittest.TestCase):
    def test_old_project_without_resolution_retains_320_default(self):
        p=copy.deepcopy(DEFAULT)
        p['physics'].pop('stopping_grid_nodes',None)
        normalized,_=validate(p)
        self.assertEqual(normalized['physics']['stopping_grid_nodes'],320)
        self.assertNotIn('stopping_grid_nodes',p['physics'])

    def test_resolution_rejects_nonintegral_and_unbounded_allocations(self):
        for value in [True,False,63,8193,320.,float('nan'),'320',None]:
            with self.subTest(value=value):
                p=copy.deepcopy(DEFAULT);p['physics']['stopping_grid_nodes']=value
                with self.assertRaisesRegex(ValueError,'stopping_grid_nodes'):validate(p)
        for value in [64,320,1280,8192]:
            p=copy.deepcopy(DEFAULT);p['physics']['stopping_grid_nodes']=value
            self.assertEqual(validate(p)[0]['physics']['stopping_grid_nodes'],value)

    def test_revision_five_cannot_resume_under_new_path_integral(self):
        sim=Simulation(copy.deepcopy(DEFAULT));sim.engine_revision=5
        with self.assertRaisesRegex(ValueError,'Legacy'):sim.start()

    def test_single_or_duplicate_grid_sweep_is_rejected(self):
        for nodes in [[],[320],[320,320]]:
            with self.assertRaisesRegex(ValueError,'two distinct'):
                convergence_stopping_grid(copy.deepcopy(DEFAULT),nodes=nodes,ions=4)
        for nodes in [[64,8193],[64,128.],[64,True]]:
            with self.assertRaisesRegex(ValueError,'stopping_grid_nodes'):
                convergence_stopping_grid(copy.deepcopy(DEFAULT),nodes=nodes,ions=4)

    def test_agent_convergence_rejects_invalid_grid_before_running(self):
        from gsrim.mcp_server import _tool_convergence,ToolError
        for args in [{'parameter':'invalid'},{'parameter':'stopping-grid','nodes':[320]},
                     {'parameter':'stopping-grid','nodes':[320,16384]}]:
            with self.assertRaises(ToolError):_tool_convergence(args)


@unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','GPU tests not requested')
class ResolutionGPUContractTests(unittest.TestCase):
    def test_project_resolution_controls_device_tables_and_data_signature(self):
        signatures=[]
        with tempfile.TemporaryDirectory(prefix='gsrim-resolution-test-') as folder:
            for nodes in [64,128]:
                p=copy.deepcopy(DEFAULT)
                p['physics'].update(stopping_grid_nodes=nodes,stopping='auto')
                p['run'].update(ions=4,batch_size=4,mode='ions')
                sim=Simulation(p,checkpoint_path=Path(folder)/f'{nodes}.npz')
                sim.start();sim.thread.join(60)
                self.assertFalse(sim.thread.is_alive())
                self.assertEqual(sim.status,'completed',sim.error)
                self.assertEqual(sim.nse,nodes)
                self.assertEqual(sim.device_tau_G.shape[-1],nodes)
                self.assertLess(sim.snapshot()['stats']['max_energy_error_ev'],1e-5)
                signatures.append(sim.stopping_signature)
        self.assertNotEqual(*signatures)


if __name__=='__main__':
    unittest.main()
