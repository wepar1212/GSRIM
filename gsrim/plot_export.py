"""Render one GSRIM snapshot with the native scientific chart renderer.

This is the same drawing code the desktop application uses for its chart tab,
"保存图表" and the ``plot.png`` it writes into an exported result folder. It
runs with an offscreen Qt platform so no window appears.

Usage::

    python -m gsrim.plot_export --snapshot state.json --out plot.png --mode range
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


def _load_offscreen_fonts() -> None:
    """Windows' offscreen Qt platform does not enumerate installed fonts."""
    import os
    from pathlib import Path

    from PySide6.QtGui import QFont, QFontDatabase

    families = QFontDatabase.families()
    if "Microsoft YaHei UI" in families or "Microsoft YaHei" in families:
        return
    if os.name != "nt":
        return
    fonts = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    for name in ("msyh.ttc", "msyhbd.ttc", "simsun.ttc", "times.ttf", "timesbd.ttf",
                 "georgia.ttf", "georgiab.ttf", "arial.ttf"):
        path = fonts / name
        if path.is_file():
            QFontDatabase.addApplicationFont(str(path))
    if QFontDatabase.families():
        families = QFontDatabase.families()
        preferred = next((family for family in ("Microsoft YaHei UI", "Microsoft YaHei", "SimSun")
                          if family in families), None)
        if preferred:
            from PySide6.QtWidgets import QApplication

            application = QApplication.instance()
            if application is not None:
                application.setFont(QFont(preferred, 10))


def render(snapshot_path: Path, output_path: Path, mode: str = "range",
           language: str = "zh", width: int = 2400, height: int = 1700,
           ions_only: bool = False, dpi: int = 300) -> Path:
    """Export a snapshot as PNG/BMP or native SVG/PDF using the shared style."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

    from PySide6.QtWidgets import QApplication

    from .native_plot import ScientificPlot
    from .output import PLOT_NAMES, PlotData, plot_from_snapshot

    if mode not in PLOT_NAMES:
        raise ValueError(f"unknown plot mode {mode!r}; choose from {sorted(PLOT_NAMES)}")
    if language not in ("zh", "en"):
        raise ValueError("language must be zh or en")
    if ions_only and mode != "range":
        raise ValueError("ions_only is only available for mode 'range'")
    state = json.loads(Path(snapshot_path).read_text(encoding="utf-8"))
    application = QApplication.instance() or QApplication([])
    _load_offscreen_fonts()
    widget = ScientificPlot()
    data = plot_from_snapshot(state, mode, language)
    if ions_only:
        # Same renderer and axes, but only the incident-ion series, so a small
        # implant profile is not flattened by the much larger recoil inventory.
        data = PlotData(
            title="入射离子分布" if language == "zh" else "Implanted ion distribution",
            x=data.x,
            series=[data.series[0]],
            ylabel=data.ylabel,
            xlabel=data.xlabel,
            notes=list(data.notes)+["仅显示入射离子；反冲/靶原子分布见“离子与反冲分布”。" if language == "zh"
                   else "Incident ions only; recoil/target distributions are shown in the combined range chart."],
            xmax=data.xmax,
            boundaries=data.boundaries,
            statistics=data.statistics,
        )
    tracks = state.get("tracks") if mode == "tracks" else None
    widget.set_data(data, tracks, language)
    output_path = Path(output_path)
    widget.save(output_path,width,height,dpi)
    application.processEvents()
    return output_path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mode", default="range")
    parser.add_argument("--language", default="zh", choices=["zh", "en"])
    parser.add_argument("--width", type=int, default=2400)
    parser.add_argument("--height", type=int, default=1700)
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--ions-only", action="store_true")
    args = parser.parse_args(argv)
    path = render(args.snapshot, args.out, args.mode, args.language,
                  args.width, args.height, ions_only=args.ions_only, dpi=args.dpi)
    print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
