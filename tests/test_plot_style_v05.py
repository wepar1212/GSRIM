"""Readability regressions at actual small sizes, without a GPU simulation."""
import copy
import os
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from PySide6.QtWidgets import QApplication
    from gsrim.native_plot import ScientificPlot
    from gsrim.output import PLOT_NAMES, PlotData, plot_from_snapshot
    from gsrim.plot_export import _load_offscreen_fonts
    from gsrim.plot_style import PALETTE, format_tick, series_dash_pattern
    from test_publication_plots import display_fixture
    HAS_QT = True
except ImportError:
    HAS_QT = False


def many_series():
    labels = [f"Target element {i + 1}: complete unsmoothed depth distribution" for i in range(10)]
    return PlotData("Multi-element depth distributions with long labels", [5., 15., 25., 35.],
                    [(label, [0., i + 1., .25 * (i + 1), 0.], PALETTE[i % 6], i < 3)
                     for i, label in enumerate(labels)],
                    "Displacement creation events / Å / incident ion", xmax=40.,
                    statistics=[("Ion Range", "4268 Å"), ("Straggle", "1029 Å"),
                                ("Skewness", "−0.3964"), ("Kurtosis", "2.8455")],
                    notes=["DIAGNOSTIC: synthetic display fixture; no new physical calculation."])


@unittest.skipUnless(HAS_QT, "Native Qt dependencies not installed")
class PlotStyleV05Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])
        _load_offscreen_fonts()

    def assert_geometry_fits(self, layout):
        width, height = layout["canvas"]
        rects = [layout["title"], layout["plot"], layout["xlabel"], layout["ylabel_bounds"], *layout["statistics"],
                 *[item[0] for item in layout["legend"]], *layout["notes"]]
        for rect in rects:
            self.assertGreaterEqual(rect.left(), 0)
            self.assertGreaterEqual(rect.top(), 0)
            self.assertLessEqual(rect.right(), width + .1)
            self.assertLessEqual(rect.bottom(), height + .1)
        self.assertGreaterEqual(layout["plot"].top(), layout["title"].bottom())
        for rect, *_ in layout["legend"]:
            self.assertLess(rect.bottom(), layout["plot"].top())
        self.assertGreaterEqual(min(layout["font_sizes"].values()), 10)

    def test_all_modes_and_statuses_fit_actual_480_by_360_in_both_languages(self):
        original = display_fixture("SiO2")
        preserved = copy.deepcopy(original)
        for language in ["en", "zh"]:
            for status in ["completed", "paused", "error"]:
                state = copy.deepcopy(original)
                state["status"] = status
                state["diagnostic_only"] = status == "error"
                for mode in PLOT_NAMES:
                    with self.subTest(language=language, status=status, mode=mode):
                        plot = ScientificPlot()
                        plot.set_data(plot_from_snapshot(state, mode, language),
                                      state["tracks"] if mode == "tracks" else None, language)
                        plot.image(480, 360)
                        self.assert_geometry_fits(plot._last_layout)
                        self.assertGreater(plot._last_layout["plot"].height(), 100)
        self.assertEqual(original, preserved)

    def test_long_labels_wrap_in_exports_and_explicitly_elide_in_small_windows(self):
        data = many_series()
        preserved = copy.deepcopy(data)
        plot = ScientificPlot()
        plot.set_data(data, language="en")
        plot.image(2400, 1700)
        self.assert_geometry_fits(plot._last_layout)
        self.assertTrue(all(shown == raw for rect, shown, raw, color, index in plot._last_layout["legend"]))
        plot.image(480, 360)
        self.assert_geometry_fits(plot._last_layout)
        self.assertGreaterEqual(plot._last_layout["plot"].height(), 90)
        self.assertTrue(any("…" in shown for rect, shown, raw, color, index in plot._last_layout["legend"]))
        for label, *_ in data.series:
            self.assertIn(label, plot.toolTip())
        self.assertEqual(data, preserved)

    def test_repeated_colors_have_the_same_dash_in_svg_curve_and_legend(self):
        plot = ScientificPlot()
        plot.set_data(many_series(), language="en")
        with tempfile.TemporaryDirectory() as directory:
            root = ET.parse(plot.save(Path(directory) / "many.svg")).getroot()
        for color in PALETTE[:4]:
            kinds = set()
            for group in root.iter("{http://www.w3.org/2000/svg}g"):
                if group.get("stroke", "").lower() == color.lower() and group.get("stroke-dasharray") == "9,4.5":
                    kinds.update(child.tag.rsplit("}", 1)[-1] for child in group)
            self.assertIn("path", kinds, color)
            self.assertIn("polyline", kinds, color)

    def test_decimal_tick_text_is_stable_and_palette_cycles_are_distinct(self):
        self.assertEqual(format_tick(-1e-14, .05), "0")
        self.assertEqual(format_tick(-.25, .05), "−0.25")
        self.assertEqual(format_tick(1.5, .5), "1.5")
        self.assertEqual(format_tick(1000., 200.), "1000")
        self.assertFalse(series_dash_pattern(5))
        self.assertNotEqual(series_dash_pattern(6), series_dash_pattern(12))


if __name__ == "__main__":
    unittest.main()
