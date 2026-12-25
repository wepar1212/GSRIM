"""Diagnostic observers must not feed back into transport or change recorded histories."""
import copy
import csv
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

from gsrim.cli import main
from gsrim.diagnostics import (PRIMARY_COLUMNS, beam_coordinates, check_primary,
                               observe, projected_terms, response_bins)
from gsrim.mcp_server import _tool_build_project
from gsrim.output import export_bundle
from gsrim.project import DEFAULT, validate
from gsrim.simulation import Simulation, NREC


def synthetic():
    p=copy.deepcopy(DEFAULT)
    p['run'].update(ions=4,primary_diagnostics=True)
    p['ion']['angle_deg']=60.
    s=Simulation(p)
    r=np.zeros((4,NREC))
    r[:,18]=np.arange(4)
    r[:,0]=[0,1,2,2]
    r[:,3]=[40,0,2000,2000]
    # Energy escaping via recoils must not contribute to a primary spectrum.
    r[:,8]=[1,2500,2700,3500]
    r[:,4]=5000.-r[:,8]
    a=np.zeros((4,len(PRIMARY_COLUMNS)))
    a[:,0]=r[:,18]
    a[:,1]=[0,2000,2200,3000]
    a[:,5]=r[:,19]=[100.,300.,4000.,2200.]
    a[1,2:5]=[-np.sqrt(.75),0.,-.5]
    a[2,2:5]=[np.sqrt(.75),0.,.5]
    a[3,4]=1.
    s.records=[r]
    s._primary=[a]
    s.completed=4
    s.status='completed'
    return s


class Observers(unittest.TestCase):
    def test_optional_flag_and_mcp(self):
        self.assertIsNone(Simulation(DEFAULT).primary_records())
        self.assertNotIn('primary_diagnostics',DEFAULT['run'])
        p=_tool_build_project(dict(run=dict(primary_diagnostics=True)))['project']
        self.assertTrue(p['run']['primary_diagnostics'])
        p['run']['primary_diagnostics']=1
        with self.assertRaises(ValueError):
            validate(p)

    def test_unequal_bin_resolution_and_conservation(self):
        y=response_bins([1.],[-1.,1.,3.],2.)
        self.assertAlmostEqual(y['counts'][0],y['counts'][1])
        self.assertGreater(y['overflow'],0.)
        self.assertAlmostEqual(sum(y['counts'])+y['underflow']+y['overflow'],1.)
        self.assertEqual(response_bins([0.,2.,3.,4.],[0.,2.,3.])['counts'],[1,2])
        for edges,fwhm in [([0,1,1],0),([0,1],-1),([0,np.inf],1),([1],1)]:
            with self.assertRaises(ValueError):
                response_bins([],edges,fwhm)

    def test_cone_relative_to_beam_and_not_recoils(self):
        s=synthetic()
        x=observe(s,'transmission',cone_deg=.4)
        self.assertEqual((x['available'],x['selected'],x['selected_mean']),(2,1,2.2))
        self.assertEqual(observe(s,'reflection',cone_deg=.4)['selected_mean'],2.)
        self.assertAlmostEqual(beam_coordinates(s.primary_records(),60.)[0][3],60.)
        self.assertEqual(observe(s,'transmission')['selected'],2)
        with self.assertRaises(ValueError):
            observe(s,'transmission',cone_deg=181.)

    def test_selection_keeps_original_depth_and_empty_view(self):
        s=synthetic()
        a=s.records[0].copy()
        self.assertEqual(observe(s,'depth',floor_nm=4.)['selected_mean'],4.)
        result=observe(s,'depth',floor_nm=5.,fwhm=1.)
        self.assertIsNone(result['selected_mean'])
        self.assertEqual(sum(result['response']['counts']),0.)
        np.testing.assert_array_equal(s.records[0],a)
        with self.assertRaises(ValueError):
            observe(s,'depth',cone_deg=0.)

    def test_observation_requires_complete_success(self):
        s=synthetic()
        s.completed=3
        with self.assertRaises(ValueError):
            observe(s,'depth')
        s.completed=4
        s.records[0][1,16]=1.
        with self.assertRaises(ValueError):
            observe(s,'depth')

    def test_projection_identity(self):
        s=synthetic()
        r,a=s.records[0],s.primary_records()
        a[0,5]=100.
        a[0,10]=50.
        a[0,15:17]=[.5,.25]
        a[0,17]=10.
        t=projected_terms(a,r,60.)
        self.assertAlmostEqual(t['peak_turn_nm'][0],-1.25)
        self.assertAlmostEqual(t['other_hard_turns_nm'][0],.25)
        self.assertAlmostEqual(t['remaining_nm'][0],0.)
        np.testing.assert_allclose(sum(t.values()),r[:,3]*.1)

    def test_truncated_and_inconsistent_data(self):
        s=synthetic()
        a=s.primary_records()
        for i,k,value in [(0,0,4),(0,1,1),(1,3,.1),(2,1,4800),(2,4,-.5),
                          (3,8,np.nan),(3,13,14),(3,5,-1),(3,5,500),(1,17,1.),(1,7,5.)]:
            d=a.copy()
            d[i,k]=value
            with self.assertRaises(ValueError):
                check_primary(d,s.records[0],s.project)
        with self.assertRaises(ValueError):
            check_primary(a[:-1],s.records[0],s.project)

    def test_reflection_is_not_a_shallow_implant(self):
        s=synthetic()
        q=observe(s,'depth')
        self.assertEqual((q['total'],q['available'],q['selected'],q['selected_mean']),(4,1,1,4.))
        s.records[0]=s.records[0][:-1]
        s._primary[0]=s._primary[0][:-1]
        with self.assertRaises(ValueError):
            observe(s,'depth')

    def test_unlogged_legacy_checkpoint_is_read_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'old.npz'
            s=Simulation(DEFAULT)
            s.engine_revision=13
            s.save_checkpoint(p)
            old=Simulation.load_checkpoint(p)
            self.assertIsNone(old.primary_records())
            with self.assertRaisesRegex(ValueError,'read-only'):
                old.start()
            with self.assertRaises(ValueError):
                observe(old,'depth')

    def test_checkpoint_cli_and_csv(self):
        s=synthetic()
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'check.npz'
            s.save_checkpoint(path)
            out=Path(tmp)/'result.json'
            csv_file=Path(tmp)/'history.csv'
            self.assertEqual(main(['observe','--checkpoint',str(path),'--kind','transmission',
                                   '--cone-deg','.4','--output',str(out),'--history-csv',str(csv_file)]),0)
            self.assertEqual(json.loads(out.read_text())['selected'],1)
            with csv_file.open(encoding='utf-8-sig') as f:
                rows=list(csv.DictReader(f))
            self.assertEqual(len(rows),4)
            self.assertEqual(rows[0]['exit_ev'],'')
            self.assertEqual(rows[3]['peak_z_a'],'')
            self.assertEqual(rows[2]['exit_ev'],'2200.0')
            with np.load(path,allow_pickle=False) as d:
                state=dict(d)
            del state['primary_log']
            np.savez(path,**state)
            with self.assertRaises(ValueError):
                Simulation.load_checkpoint(path)


@unittest.skipUnless(os.environ.get('GSRIM_TEST_GPU')=='1','requires CUDA')
class PairedGPU(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)

    def simulate(self,p,name):
        s=Simulation(p,checkpoint_path=self.folder/(name+'.npz'))
        s._run()
        self.assertEqual(s.status,'completed',s.error)
        return s

    def test_seeded_recoil_and_export(self):
        p=copy.deepcopy(DEFAULT)
        p['run'].update(ions=129,batch_size=34)
        off=self.simulate(p,'plain')
        p['run']['primary_diagnostics']=True
        s=self.simulate(p,'observed')
        r=np.concatenate(s.records)
        a=s.primary_records()
        np.testing.assert_array_equal(r,np.concatenate(off.records))
        np.testing.assert_array_equal(s.tracks,off.tracks)
        self.assertTrue(np.any(r[:,15]>0))
        self.assertTrue(np.any(a[:,5]<r[:,19]))
        self.assertAlmostEqual(a[:,7].sum(),s.detail_hist[4].sum(),places=5)
        path=export_bundle(s.snapshot(),self.folder,r,primary=a)
        self.assertTrue((path/'primary.csv').is_file())

    def test_resume_and_rebatch(self):
        p=copy.deepcopy(DEFAULT)
        p['run'].update(ions=193,batch_size=32,primary_diagnostics=True,mode='ions')
        p['physics']['transport']='optical'
        expected=self.simulate(p,'one')
        partial=Simulation(p,checkpoint_path=self.folder/'partial.npz')
        def after_first(size, *_):
            partial.pause()
            return size
        with patch('gsrim.simulation._next_batch',side_effect=after_first):
            partial._run()
        self.assertEqual(partial.completed,32)
        self.assertEqual(partial.status,'paused')
        resumed=Simulation.load_checkpoint(partial.autosave_path)
        resumed.autosave_path=self.folder/'resumed.npz'
        resumed.project['run']['batch_size']=47
        resumed._run()
        self.assertEqual(resumed.status,'completed',resumed.error)
        np.testing.assert_array_equal(resumed.primary_records(),expected.primary_records())
        np.testing.assert_array_equal(np.concatenate(resumed.records),np.concatenate(expected.records))
