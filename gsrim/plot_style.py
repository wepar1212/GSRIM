"""Shared visual tokens for screen, reference, raster and vector charts.

Color identities deliberately remain stable across chart types and releases.
These tokens affect presentation only, never the values or histogram bins.
"""

PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
INK = "#23303F"
MUTED = "#5E6B79"
GRID = "#E5EAF0"
FRAME = "#CBD5DF"
RULE = "#DEE5EC"
BOUNDARY = "#9AA9B8"
FONT_EN = ("Arial", "Noto Sans", "DejaVu Sans")
FONT_ZH = ("Microsoft YaHei UI", "Microsoft YaHei", "Noto Sans CJK SC", "SimSun")


def series_dash_pattern(index):
    """Keep line samples and data paths identical after the palette repeats."""
    patterns = ((), (5., 2.5), (1.2, 2.), (5., 2., 1.2, 2.))
    return patterns[(index // len(PALETTE)) % len(patterns)]


def format_tick(value, step=1.):
    """Stable decimal ticks, with a real minus sign and no negative zero."""
    import math
    decimals = max(0, min(8, -math.floor(math.log10(abs(step))) + 1)) if step else 4
    if abs(value) < abs(step) * 1e-9:
        value = 0.
    result = f"{value:.{decimals}f}"
    if "." in result:
        result = result.rstrip("0").rstrip(".")
    return result.replace("-", "−")
