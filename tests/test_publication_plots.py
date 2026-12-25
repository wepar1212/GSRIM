"""Publication export contracts; fixtures test display, not model accuracy."""
import copy
import json
import os
from pathlib import Path
import re
import tempfile
import unittest
import xml.etree.ElementTree as ET
from unittest.mock import patch

import numpy as np

os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
try:
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication
    from gsrim.desktop import MainWindow
    from gsrim.native_plot import ScientificPlot
    from gsrim.output import PLOT_NAMES, plot_from_snapshot
    from gsrim.plot_export import _load_offscreen_fonts, render
    from gsrim.plot_style import PALETTE
    HAS_QT=True
except ImportError:
    HAS_QT=False


def display_fixture(material='Si'):
    from gsrim.project import DEFAULT
    from gsrim.compounds import layer_from_compound
    from gsrim.simulation import Simulation,NREC
    p=copy.deepcopy(DEFAULT);p['name']='Display fixture (not a physical benchmark)'
    p['layers']=[layer_from_compound(material,2000.)]
    p['run'].update(ions=4,bins=20)
    sim=Simulation(p);sim.completed=4;sim.status='completed'
    r=np.zeros((4,NREC));r[:,3]=[100,200,300,500];sim.records=[r]
    sim.hist[0,:4]=1;sim.hist[1,:4]=[20,40,30,10]
    sim.hist[2,:4]=[2,4,3,1];sim.hist[3,:4]=[1,2,4,1]
    sim.hist[4,:4]=[1,1,2,1];sim.hist[5,:4]=[4,8,6,2]
    sim.detail_hist[0,:4]=[20,40,30,10]
    sim.trackcounts[0]=3;sim.tracks[0,:3]=[[0,0,0],[20,0,50],[-10,0,100]]
    return sim.snapshot()


@unittest.skipUnless(HAS_QT,'Native Qt dependencies not installed')
class PublicationPlotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QApplication.instance() or QApplication([])
        _load_offscreen_fonts()

    def test_every_mode_exports_real_vector_text_and_paths_without_changing_data(self):
        state=display_fixture();original=copy.deepcopy(state)
        with tempfile.TemporaryDirectory() as folder:
            folder=Path(folder)
            for language in ['zh','en']:
                for mode in PLOT_NAMES:
                    data=plot_from_snapshot(state,mode,language)
                    plot=ScientificPlot();plot.set_data(data,state['tracks'] if mode=='tracks' else None,language)
                    file=plot.save(folder/f'{mode}-{language}.svg',1200,850)
                    root=ET.parse(file).getroot();ns={'s':'http://www.w3.org/2000/svg'}
                    self.assertGreater(len(root.findall('.//s:text',ns)),5)
                    self.assertFalse(root.findall('.//s:image',ns),'Vector export became a screenshot')
                    self.assertIn(data.title,file.read_text(encoding='utf-8'))
                    self.assertFalse(plot.image(800,600).isNull())
        self.assertEqual(state,original)

    def test_raster_dpi_and_pdf_page_are_preserved(self):
        plot=ScientificPlot();plot.set_data(plot_from_snapshot(display_fixture(),'range','en'),language='en')
        image=plot.image(2400,1700,300)
        self.assertEqual((image.width(),image.height()),(2400,1700))
        self.assertAlmostEqual(image.dotsPerMeterX()*.0254,300,delta=.1)
        with tempfile.TemporaryDirectory() as folder:
            pdf=plot.save(Path(folder)/'range.pdf')
            payload=pdf.read_bytes()
            self.assertTrue(payload.startswith(b'%PDF-'))
            self.assertIn(b'%%EOF',payload)
            self.assertEqual(len(re.findall(rb'/Type /Page\b',payload)),1)

    def test_target_elements_keep_their_colors_across_chart_modes(self):
        state=display_fixture('SiO2')
        ranges={name:color for name,values,color,fill in plot_from_snapshot(state,'range','en').series}
        displaced={name:color for name,values,color,fill in plot_from_snapshot(state,'displacements','en').series}
        self.assertEqual(ranges['Ions'],PALETTE[0])
        self.assertEqual(ranges['Si'],displaced['Si'])
        self.assertEqual(ranges['O'],displaced['O'])
        self.assertNotEqual(ranges['Si'],ranges['O'])

    def test_cli_keeps_diagnostic_and_partial_notes_in_ions_only_and_tracks(self):
        with tempfile.TemporaryDirectory() as folder:
            folder=Path(folder)
            state=display_fixture();state['diagnostic_only']=True;state['status']='error'
            snapshot=folder/'state.json';snapshot.write_text(json.dumps(state),encoding='utf-8')
            for mode,ions_only in [('range',True),('tracks',False)]:
                svg=render(snapshot,folder/(mode+'.svg'),mode,'en',1200,850,ions_only=ions_only)
                self.assertIn('DIAGNOSTIC',svg.read_text(encoding='utf-8'))
            state['diagnostic_only']=False;state['status']='paused'
            snapshot.write_text(json.dumps(state),encoding='utf-8')
            self.assertIn('Partial result',render(snapshot,folder/'partial.svg','range','en',1200,850,ions_only=True).read_text(encoding='utf-8'))

    def test_export_validation_and_zero_counts_empty_chart(self):
        plot=ScientificPlot()
        self.assertFalse(plot.image(800,600).isNull())
        for args in [(1,600,300),(800,100,300),(800,600,5),(800.5,600,300),(9000,9000,300)]:
            with self.assertRaises(ValueError):plot.image(*args)
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(ValueError):plot.save(Path(folder)/'wrong.jpg')
            plot.set_data(plot_from_snapshot(display_fixture(),'sputtered','en'),language='en')
            svg=plot.save(Path(folder)/'zero.svg',1200,850)
            self.assertIn('No counts recorded',svg.read_text(encoding='utf-8'))

    def test_desktop_saves_vectors_copies_high_resolution_and_keeps_optional_fields(self):
        from gsrim.project import DEFAULT
        with tempfile.TemporaryDirectory() as folder:
            folder=Path(folder)
            settings=QSettings(str(folder/'settings.ini'),QSettings.Format.IniFormat)
            window=MainWindow(settings=settings);window.timer.stop()
            try:
                p=copy.deepcopy(DEFAULT);p['physics']['stopping_grid_nodes']=1280
                p['layers'][0].update(phase='solid',stopping_target='Si')
                window.fill_project(p);actual=window.collect(check=True)
                self.assertEqual(actual['physics']['stopping_grid_nodes'],1280)
                self.assertEqual(actual['layers'][0]['phase'],'solid')
                self.assertEqual(actual['layers'][0]['stopping_target'],'Si')
                window.state=display_fixture();window.refresh_result();window.copy_plot()
                self.assertEqual(self.app.clipboard().image().width(),2400)
                with patch.object(window,'dialog',return_value=str(folder/'saved.pdf')):
                    window.save_plot()
                self.assertTrue((folder/'saved.pdf').read_bytes().startswith(b'%PDF-'))
            finally:
                window.close();window.deleteLater();self.app.processEvents()
