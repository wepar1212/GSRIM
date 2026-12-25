"""Data-selection failures that can bias physics without breaking a GPU run."""
import copy
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from gsrim.iaea_stopping import load_index, build_series, StoppingSeries
from gsrim.nist_stopping import load_projected_range_tables, load_nist_index
from gsrim.project import DEFAULT, validate
from gsrim.se_tables import se_for_pair, build_layer_tables
from gsrim.simulation import Simulation, NREC
from gsrim.stopping_materials import matching_materials
from gsrim.validation import tabulated_range_targets, project_for_target, VALIDATION_TARGETS
from build.compare_native_precision import verify_native_setup, native_statistics


class StoppingPipelineTests(unittest.TestCase):
    def load_rows(self, rows):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name)/'observations.csv'
        fields = sorted({k for row in rows for k in row})
        with path.open('w',newline='',encoding='utf-8') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields)
            writer.writeheader();writer.writerows(rows)
        return load_index(path)

    def observations(self, *, reference='A', value=1., phase='s', target='Si', energies=(100,200,400,800)):
        return [dict(projectile_name='Ar',target_name=target,phase=phase,energy=e,
                     energy_unit='eV',stopping_power_converted=value,
                     stopping_unit_converted='MeV/(mg/cm2)',ref_id=reference,
                     percentage_error='5',doi='10.example/'+reference,
                     publication_year='2020',citation_reference='Synthetic '+reference)
                for e in energies]

    def test_experiment_repetition_cannot_select_largest_measurement(self):
        a=self.observations(reference='A',value=1.)
        b=self.observations(reference='B',value=9.)
        original=self.load_rows(a+b)
        duplicated=self.load_rows(a*20+b)
        np.testing.assert_allclose(original['Ar','Si'].se_ev_a,3.*2.329*10.)
        np.testing.assert_allclose(original['Ar','Si'].se_ev_a,duplicated['Ar','Si'].se_ev_a)
        provenance=duplicated['Ar','Si'].provenance()
        self.assertEqual(provenance['experiment_count'],2)
        self.assertEqual(provenance['measurement_count'],84)
        self.assertEqual(provenance['reported_error_observations'],84)
        self.assertFalse(provenance['scatter_is_confidence_interval'])
        self.assertEqual(duplicated['Ar','Si'].experiments[0].measurements[0].doi,'10.example/A')
        json.dumps(provenance,allow_nan=False)

    def test_references_are_not_truncated(self):
        index=self.load_rows([row for i in range(12) for row in self.observations(reference=str(i))])
        self.assertEqual(len(index['Ar','Si'].sources),12)

    def test_phase_separation_and_gas_never_substituted_for_solid(self):
        solid=self.observations(value=1.)
        gas=self.observations(value=100.,phase='g')
        index=self.load_rows(solid+gas)
        s=build_series(index,'Ar','Si',phase='solid')
        g=build_series(index,'Ar','Si',phase='gas')
        np.testing.assert_allclose(g.se_ev_a,s.se_ev_a*100)
        self.assertIsNone(build_series(self.load_rows(gas),'Ar','Si',phase='solid'))

    def test_value_and_unit_must_belong_to_same_representation(self):
        rows=self.observations()
        for row in rows:
            row.update(stopping_power_converted='',stopping_power=2.,stopping_unit='MeV/(g/cm2)')
        index=self.load_rows(rows)
        np.testing.assert_allclose(index['Ar','Si'].se_ev_a,2.*2.329*.01)
        for row in rows:
            row['stopping_unit']='unsupported'
        rejected=self.load_rows(rows)
        self.assertFalse(rejected)
        self.assertEqual(rejected.rejected_rows['unsupported stopping unit'],4)

    def test_unknown_reference_density_mass_stopping_scales_to_actual_density(self):
        index=self.load_rows(self.observations(target='B4C'))
        series=build_series(index,'Ar','B4C',density_g_cm3=2.5)
        np.testing.assert_allclose(series.se_ev_a,25.)
        self.assertEqual(series.reference_density_g_cm3,1.)

    def test_internal_unsupported_gap_uses_analytic_fallback(self):
        rows=self.observations(energies=(100,200),value=100.)
        rows+=self.observations(reference='B',energies=(800,1600),value=100.)
        index=self.load_rows(rows)
        e=np.array([100.,200.,400.,800.,1600.])
        args=('Ar',18,39.948,[('Si',14,28.085,1.)],.05,2.329,e)
        with patch('gsrim.se_tables.iaea_index',return_value=index):
            actual,source,metadata=se_for_pair(*args,return_metadata=True)
            fallback,_=se_for_pair(*args,model='biersack-varelas')
        self.assertIn('IAEA:Ar/Si',source)
        self.assertEqual(metadata['fallback_nodes'],1)
        self.assertAlmostEqual(actual[2],fallback[2])
        np.testing.assert_allclose(actual[[0,1,3,4]],2329.)

    def test_compound_direct_curve_precedes_bragg_and_density_scales(self):
        e=np.array([100.,200.,400.,800.])
        index={('Ar',name):StoppingSeries('Ar',name,e,np.full(4,value),4,('synthetic',))
               for name,value in [('SiO2',10.),('Si',100.),('O',100.)]}
        species=[('Si',14,28.085,1/3),('O',8,15.999,2/3)]
        with patch('gsrim.se_tables.iaea_index',return_value=index):
            a,source=se_for_pair('Ar',18,39.948,species,.06,2.2,e)
            b,_=se_for_pair('Ar',18,39.948,species,.12,4.4,e)
        self.assertIn('IAEA:Ar/SiO2',source)
        np.testing.assert_allclose(a,10.)
        np.testing.assert_allclose(b,a*2.)

    def test_label_cannot_override_composition_or_substitute_polymer(self):
        si=[('Si',14,28.085,1.)]
        self.assertEqual(matching_materials(si,['Si','SiO2'],preferred='SiO2'),['Si'])
        ch=[('C',6,12.011,1/3),('H',1,1.008,2/3)]
        self.assertEqual(matching_materials(ch,['Polyethylene','Polypropylene']),[])
        self.assertEqual(matching_materials(ch,['Polyethylene','Polypropylene'],preferred='Polyethylene'),['Polyethylene'])
        layer={'name':'Layer1','stopping_target':'Polyethylene','density_g_cm3':.94,
               'species':[{'symbol':s,'z':z,'mass_u':m,'amount':f} for s,z,m,f in ch]}
        energies=np.array([1.,1e4,1e5,1e6])
        with patch('gsrim.se_tables.iaea_index',return_value={}),patch('gsrim.se_tables.nist_index',
                return_value={('H','Polyethylene'):(energies,np.ones(4))}):
            tables=build_layer_tables({'symbol':'H','z':1,'mass_u':1.007276466621,'energy_kev':100},[layer])
            self.assertIn('NIST:H/Polyethylene',tables[0]['source'])
        p=copy.deepcopy(DEFAULT);p['layers'][0]['stopping_target']='SiO2'
        with self.assertRaisesRegex(ValueError,'composition'):validate(p)
        p['layers'][0]['species'][0]['amount']=0
        with self.assertRaises(ValueError):validate(p)

    def test_nist_liquid_water_is_not_selected_for_solid_or_gas(self):
        e=np.array([100.,200.,400.,800.])
        index={('H','Water'):(e,np.ones(4)*100.)}
        species=[('H',1,1.008,2/3),('O',8,15.999,1/3)]
        with patch('gsrim.se_tables.iaea_index',return_value={}),patch('gsrim.se_tables.nist_index',return_value=index):
            sources={phase:se_for_pair('H',1,1.007276466621,species,.05,1.,e,
                        target_phase=phase)[1] for phase in ['solid','gas','liquid']}
        self.assertIn('NIST:H/Water',sources['liquid'])
        self.assertEqual(sources['solid'],'BV')
        self.assertEqual(sources['gas'],'BV')

    def test_nist_compound_uses_actual_composition_not_layer_label(self):
        e=np.array([100.,200.,400.,800.])
        index={('H','SiO2'):(e,np.ones(4)*100.)}
        species=[('Si',14,28.085,1/3),('O',8,15.999,2/3)]
        with patch('gsrim.se_tables.iaea_index',return_value={}),patch('gsrim.se_tables.nist_index',return_value=index):
            curve,source=se_for_pair('H',1,1.007276466621,species,.05,2.2,e,target_name='Layer1')
        np.testing.assert_allclose(curve,2.2)
        self.assertIn('NIST:H/SiO2',source)

    def test_checkpoint_preserves_provenance_and_rejects_changed_data(self):
        sim=Simulation(copy.deepcopy(DEFAULT))
        provenance=[{'references':['A','B'],'phase':'solid','data_nodes':4}]
        sim._accept_stopping_data('original',provenance)
        sim.completed=1;sim.records=[np.zeros((1,NREC))]
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'checkpoint.npz';sim.save_checkpoint(path)
            restored=Simulation.load_checkpoint(path)
        self.assertEqual(restored.snapshot()['stopping_provenance'],provenance)
        restored._accept_stopping_data('original',provenance)
        with self.assertRaisesRegex(ValueError,'Stopping data changed'):
            restored._accept_stopping_data('changed',provenance)
        self.assertEqual(restored.stopping_signature,'original')
        restored.stopping_signature=None
        with self.assertRaisesRegex(ValueError,'fingerprint'):
            restored._accept_stopping_data('original',provenance)

    def test_range_parser_and_target_use_projected_not_csda(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'PSTAR_014_Si.html'
            rows='\n'.join(f'{e:.3E} 1.000E+00 1.000E+00 2.000E+00 9.000E-04 2.000E-04'
                           for e in [.001,.01,.1,1.,10.])
            path.write_text('<pre>PROTON STOPPING POWER AND RANGE<br>SILICON<br>'+rows+'</pre>',encoding='utf-8')
            with patch('gsrim.nist_stopping.NIST_DIR',Path(folder)):
                tables=load_projected_range_tables()
        np.testing.assert_allclose(tables['H','Si']['csda_g_cm2'],9e-4)
        targets=tabulated_range_targets(tables)
        self.assertEqual(len(targets),4)
        for target in targets:
            self.assertAlmostEqual(target.projected_range_nm,2e-4/2.329*1e7)
            self.assertEqual(len(target.source_sha256),64)
        narrow={('H','Si'):{**tables['H','Si'],'energy_ev':np.array([1e4,2e4]),
                            'projected_g_cm2':np.array([1e-4,2e-4])}}
        self.assertEqual([t.energy_kev for t in tabulated_range_targets(narrow)],[10.])

    def test_validation_stopping_model_is_explicit(self):
        target=VALIDATION_TARGETS[0]
        self.assertEqual(project_for_target(target)['physics']['stopping'],'auto')
        self.assertEqual(project_for_target(target,stopping='lindhard-scharff')['physics']['stopping'],
                         'lindhard-scharff')

    def test_plausible_but_mislabeled_nist_compound_file_is_rejected(self):
        rows='\n'.join(f'{e:.3E} 1.000E+00 1.000E+00 2.000E+00 9.000E-04 2.000E-04'
                       for e in [.001,.01,.1,1.,10.])
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'PSTAR_209_SiO2.html'
            path.write_text('<pre>PROTON STOPPING POWER AND RANGE<br>NYLON, TYPE 6 AND TYPE 6/6<br>'+rows+'</pre>',encoding='utf-8')
            with patch('gsrim.nist_stopping.NIST_DIR',Path(folder)):
                index=load_nist_index()
                self.assertFalse(index)
                self.assertIn('material mismatch',index.rejected_files[path.name])
                self.assertFalse(load_projected_range_tables())
            path.write_text('<pre>ALPHA PARTICLE STOPPING POWER AND RANGE<br>SILICON DIOXIDE<br>'+rows+'</pre>',encoding='utf-8')
            with patch('gsrim.nist_stopping.NIST_DIR',Path(folder)):
                self.assertFalse(load_nist_index())

    def test_native_reference_checks_actual_target_and_density(self):
        p=copy.deepcopy(DEFAULT)
        p['ion'].update(symbol='He',z=2,mass_u=4.0026,energy_kev=5.,angle_deg=0.)
        p['layers'][0].update(thickness_a=2000.,density_g_cm3=2.329)
        actual=('Ion = He (2) Ion Mass= 4.0026\nEnergy = 5.000E+00 keV\n'
                'Ion Angle to Surface = 0 degrees\nBottom Depth= 2.000E+03 A\n'
                'Density = 5.000E22 atoms/cm3 = 2.329 g/cm3\nSi = 100 Atomic Percent\n')
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'TDATA.txt'
            path.write_text(actual,encoding='cp1252')
            verify_native_setup(Path(folder),p)
            path.write_text(actual.replace('Si = 100','Be = 100'),encoding='cp1252')
            with self.assertRaisesRegex(ValueError,'composition'):
                verify_native_setup(Path(folder),p)
            path.write_text(actual.replace('2.329 g/cm3','2.32 g/cm3'),encoding='cp1252')
            with self.assertRaisesRegex(ValueError,'density'):
                verify_native_setup(Path(folder),p)

    def test_native_reference_requires_completed_population_and_unique_endpoints(self):
        text='Total Ions calculated = 4\nTotal Backscattered Ions= 1\nTotal Transmitted Ions= 1\n'
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);(root/'SRIM Outputs').mkdir()
            (root/'TDATA.txt').write_text(text,encoding='cp1252')
            path=root/'SRIM Outputs'/'RANGE_3D.txt'
            path.write_text('0000001 100 0 0\n0000002 200 0 0\n',encoding='cp1252')
            self.assertAlmostEqual(native_statistics(root)['mean_range_nm'],15.)
            path.write_text('0000001 100 0 0\n',encoding='cp1252')
            with self.assertRaisesRegex(ValueError,'completion'):native_statistics(root)
            path.write_text('0000001 100 0 0\n0000001 200 0 0\n',encoding='cp1252')
            with self.assertRaisesRegex(ValueError,'completion'):native_statistics(root)


if __name__=='__main__':
    unittest.main()
