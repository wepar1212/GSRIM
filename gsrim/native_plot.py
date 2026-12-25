"""Shared publication-style Qt renderer for every GSRIM scientific chart.

Series values remain untouched: histograms are drawn as steps, with no visual
smoothing. The same painter produces screen, raster, SVG and PDF output.
"""
import math
from pathlib import Path

from PySide6.QtCore import QMarginsF, QPointF, QRectF, QSize, QSizeF, Qt
from PySide6.QtGui import (QColor, QFont, QFontMetricsF, QImage, QPageLayout, QPageSize,
                          QPainter, QPainterPath, QPdfWriter, QPen)
from PySide6.QtWidgets import QWidget

from .plot_style import (PALETTE, INK, MUTED, GRID, FRAME, RULE, BOUNDARY,
                         FONT_EN, FONT_ZH, format_tick, series_dash_pattern)


def _exponent(value):
    return str(value).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


def _ticks(low, high, count=5):
    span = max(high-low, 1e-300)
    raw = span/count
    power = 10**math.floor(math.log10(raw))
    step = next((v*power for v in (1, 2, 2.5, 5, 10) if v*power >= raw), 10*power)
    first = math.ceil(low/step-1e-10)*step
    return [first+i*step for i in range(int((high-first)/step+1e-9)+1)]


def _axis_scale(values):
    maximum = max((abs(v) for v in values), default=0.)
    exponent = math.floor(math.log10(maximum)) if maximum else 0
    exponent = exponent if exponent >= 4 or exponent <= -3 else 0
    return 10.**exponent, exponent


class ScientificPlot(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.data = None
        self.tracks = None
        self.language = "zh"
        self.empty_text = None
        self.setMinimumSize(480, 380)
        self.setAutoFillBackground(True)

    def set_data(self, data, tracks=None, language="zh", empty_text=None):
        self.data, self.tracks, self.language = data, tracks, language
        self.empty_text = empty_text
        self.setToolTip("\n".join([data.title, *[str(s[0]) for s in data.series], data.ylabel]) if data else "")
        self.update()

    def paintEvent(self, event):
        painter = QPainter(self)
        self.draw(painter, self.width(), self.height())
        painter.end()

    @staticmethod
    def _export_size(width, height, dpi):
        if (any(isinstance(v, bool) or not isinstance(v, int) for v in (width,height,dpi))
            or width < 480 or height < 360 or width*height > 60000000 or not 72 <= dpi <= 1200):
            raise ValueError("Chart export requires integer dimensions >=480x360, <=60 megapixels and DPI 72..1200")

    def image(self, width=1500, height=1050, dpi=300):
        self._export_size(width,height,dpi)
        image = QImage(width, height, QImage.Format.Format_ARGB32)
        image.setDotsPerMeterX(round(dpi/.0254))
        image.setDotsPerMeterY(round(dpi/.0254))
        image.fill(Qt.GlobalColor.white)
        painter = QPainter(image)
        self.draw(painter, width, height)
        painter.end()
        return image

    def save(self, path, width=2400, height=1700, dpi=300):
        """Write a high-DPI raster or native vector figure; return its path."""
        self._export_size(width,height,dpi)
        path=Path(path)
        suffix=path.suffix.lower()
        if suffix not in {'.png','.bmp','.svg','.pdf'}:
            raise ValueError("Chart format must be PNG, BMP, SVG or PDF")
        path.parent.mkdir(parents=True,exist_ok=True)
        if suffix in {'.png','.bmp'}:
            if not self.image(width,height,dpi).save(str(path)):
                raise OSError("Cannot save chart: "+str(path))
        else:
            if suffix=='.svg':
                from PySide6.QtSvg import QSvgGenerator
                device=QSvgGenerator()
                device.setFileName(str(path))
                device.setSize(QSize(width,height))
                device.setViewBox(QRectF(0,0,width,height))
                device.setResolution(dpi)
                device.setTitle(self.data.title if self.data else "GSRIM scientific chart")
                device.setDescription("GSRIM scientific figure; original bins and units, no smoothing")
            else:
                device=QPdfWriter(str(path))
                device.setResolution(dpi)
                device.setPageSize(QPageSize(QSizeF(width/dpi*25.4,height/dpi*25.4),QPageSize.Unit.Millimeter))
                device.setPageMargins(QMarginsF(0,0,0,0),QPageLayout.Unit.Millimeter)
                device.setTitle(self.data.title if self.data else "GSRIM scientific chart")
                device.setCreator("GSRIM")
            painter=QPainter(device)
            if not painter.isActive():
                raise OSError("Cannot initialize vector export: "+str(path))
            self.draw(painter,width,height)
            painter.end()
        if not path.is_file() or path.stat().st_size==0:
            raise OSError("Empty chart export: "+str(path))
        return path

    def draw(self, painter, width, height):
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        painter.fillRect(0, 0, width, height, Qt.GlobalColor.white)
        # Keep small windows readable; large exports retain the same proportions.
        scale = max(1., min(width / 900., height / 640.))
        painter.scale(scale, scale)
        w, h = width / scale, height / scale
        compact = w < 650 or h < 460
        families = FONT_ZH if self.language == "zh" else FONT_EN

        def font(size=12, bold=False):
            value = QFont()
            value.setFamilies(list(families))
            value.setPixelSize(round(size))
            value.setWeight(QFont.Weight.DemiBold if bold else QFont.Weight.Normal)
            return value

        def metrics(size=12, bold=False):
            return QFontMetricsF(font(size, bold))

        def text(rect, value, size=12, bold=False, color=INK,
                 align=Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter):
            painter.setFont(font(size, bold))
            painter.setPen(QColor(color))
            painter.drawText(rect, align, str(value))

        wrap = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop | Qt.TextFlag.TextWordWrap
        center = Qt.AlignmentFlag.AlignCenter
        if self.data is None:
            text(QRectF(36, h / 2 - 45, w - 72, 90), self.empty_text or (
                "开始计算或载入结果后显示图表" if self.language == "zh"
                else "Run a simulation or load results to display a chart"),
                15 if compact else 17, False, MUTED, center | Qt.TextFlag.TextWordWrap)
            self._last_layout = {"canvas": (w, h), "empty": True}
            painter.restore()
            return

        d = self.data
        tick_size = 10 if compact else 12
        label_size = 11 if compact else 13
        legend_size = 10 if compact else 12
        note_size = 10 if compact else 11
        # Leave enough room for tick text independently of the vertical title.
        all_values = [float(v) for _, values, _, _ in d.series for v in values if math.isfinite(float(v))]
        xmin, xmax = 0., max(float(d.xmax or max(d.x, default=1)), 1e-30)
        points = []
        if self.tracks is not None:
            points = [p for track in self.tracks for p in track
                      if len(p) >= 3 and all(math.isfinite(float(v)) for v in p[:3])]
            lateral = [p[0] for p in points]
            depths = [p[2] for p in points]
            ymin, ymax = min(lateral, default=-1.), max(lateral, default=1.)
            pad = max((ymax - ymin) * .08, 1.)
            ymin, ymax = ymin - pad, ymax + pad
            if depths:
                xmax = max(max(depths) * 1.06, 1.)
        else:
            ymin, ymax = min(0., min(all_values, default=0.)), max(all_values, default=0.)
            if ymax <= ymin:
                ymax = ymin + 1.
            ymax += (ymax - ymin) * .08

        initial_ticks = _ticks(ymin, ymax, 4)
        initial_scale, initial_yexponent = _axis_scale(initial_ticks)
        tick_step = ((initial_ticks[1] - initial_ticks[0]) / initial_scale
                     if len(initial_ticks) > 1 else 1.)
        tick_width = max((metrics(tick_size).horizontalAdvance(format_tick(v / initial_scale, tick_step))
                          for v in initial_ticks), default=25.)
        left = max(82. if compact else 94., tick_width + (54. if compact else 55.))
        right = 24. if compact else 34.
        available = w - left - right
        title_size = 16 if compact else 21
        title_height = max(metrics(title_size, True).height(),
                           metrics(title_size, True).boundingRect(
                               QRectF(0, 0, available, 200), int(wrap), d.title).height())
        title_rect = QRectF(left, 15 if compact else 21, available, title_height + 3)
        text(title_rect, d.title, title_size, True, align=wrap)
        cursor = title_rect.bottom() + (9 if compact else 15)

        statistics = getattr(d, "statistics", [])
        statistic_rects = []
        if statistics:
            label_width = max(metrics(9 if compact else 10).horizontalAdvance(str(label))
                              for label, value in statistics[:4])
            value_width = max(metrics(12 if compact else 16, True).horizontalAdvance(str(value))
                              for label, value in statistics[:4])
            columns = 4 if available / 4 >= max(label_width, value_width) + 18 else 2
            cell_width = available / columns
            row_height = 30. if compact else 43.
            for i, (label, value) in enumerate(statistics[:4]):
                row, column = divmod(i, columns)
                cell = QRectF(left + column * cell_width, cursor + row * row_height, cell_width, row_height)
                statistic_rects.append(cell)
                label_text = metrics(9 if compact else 10).elidedText(
                    str(label), Qt.TextElideMode.ElideRight, cell_width - 12)
                text(QRectF(cell.left(), cell.top(), cell_width - 10, 14), label_text,
                     9 if compact else 10, color=MUTED)
                text(QRectF(cell.left(), cell.top() + 13, cell_width - 10, row_height - 13),
                     value, 12 if compact else 16, True)
                if column:
                    painter.setPen(QPen(QColor(RULE), .7))
                    painter.drawLine(QPointF(cell.left() - 8, cell.top() + 3),
                                     QPointF(cell.left() - 8, cell.bottom() - 3))
            cursor += math.ceil(min(4, len(statistics)) / columns) * row_height + (9 if compact else 14)

        # Long labels wrap in publication figures. Compact views use explicit
        # ellipses and keep full labels in the widget tooltip, without tiny type.
        legend = []
        fm = metrics(legend_size)
        sample_width, sample_gap = 23., 8.
        dense = len(d.series) > 4
        if dense:
            longest_item = max((fm.horizontalAdvance(str(s[0])) + 45 for s in d.series), default=100)
            columns = max(1, min(3, int(available / min(longest_item, available / 2))))
            cell_width = available / columns
            row_top, row_height = cursor, 0.
            for index, (label, values, color, fill) in enumerate(d.series):
                column = index % columns
                if index and not column:
                    row_top += row_height + (3 if compact else 5)
                    row_height = 0.
                label_width = cell_width - sample_width - sample_gap - 13
                shown = (fm.elidedText(str(label), Qt.TextElideMode.ElideRight, label_width)
                         if compact else str(label))
                bounds = fm.boundingRect(QRectF(0, 0, label_width, 500), int(wrap), shown)
                item_height = max(fm.height(), bounds.height())
                row_height = max(row_height, item_height)
                legend.append((QRectF(left + column * cell_width, row_top, cell_width - 13, item_height),
                               shown, str(label), color, index))
            if legend:
                cursor = row_top + row_height + (6 if compact else 8)
        else:
            legend_x, row_top, row_height = left, cursor, 0.
            for index, (label, values, color, fill) in enumerate(d.series):
                item_width = min(available, fm.horizontalAdvance(str(label)) + sample_width + sample_gap + 14)
                if legend_x > left and legend_x + item_width > left + available:
                    legend_x, row_top = left, row_top + row_height + (3 if compact else 5)
                    row_height = 0.
                label_width = item_width - sample_width - sample_gap
                bounds = fm.boundingRect(QRectF(0, 0, label_width, 500), int(wrap), str(label))
                item_height = max(fm.height(), bounds.height())
                legend.append((QRectF(legend_x, row_top, item_width, item_height),
                               str(label), str(label), color, index))
                row_height = max(row_height, item_height)
                legend_x += item_width + 14
            if legend:
                cursor = row_top + row_height + (7 if compact else 9)

        notes = []
        notes_height = 0.
        for note in d.notes:
            bounds = metrics(note_size).boundingRect(QRectF(0, 0, available, 2000), int(wrap), str(note))
            note_h = max(metrics(note_size).height(), bounds.height()) + 3
            notes.append((str(note), note_h))
            notes_height += note_h
        top = cursor + ((17 if initial_yexponent else 9) if compact else 22)
        bottom = 66 + notes_height if compact else 74 + notes_height
        box = QRectF(left, top, available, max(40., h - top - bottom))
        # Tick density follows the usable plot area, not the export pixel count.
        yticks = _ticks(ymin, ymax, max(2, min(6, int(box.height() / 65))))
        if len(yticks) > 1 and self.tracks is None and yticks[-1] < ymax:
            ymax = yticks[-1] + yticks[1] - yticks[0]
            yticks = _ticks(ymin, ymax, max(2, min(6, int(box.height() / 65))))
        xticks = _ticks(xmin, xmax, max(2, min(6, int(box.width() / 115))))
        yscale, yexponent = _axis_scale(yticks)
        xscale, xexponent = _axis_scale(xticks)
        ystep = (yticks[1] - yticks[0]) / yscale if len(yticks) > 1 else 1.
        xstep = (xticks[1] - xticks[0]) / xscale if len(xticks) > 1 else 1.
        X = lambda v: box.left() + (v - xmin) / (xmax - xmin) * box.width()
        Y = lambda v: box.bottom() - (v - ymin) / (ymax - ymin) * box.height()
        for v in yticks:
            painter.setPen(QPen(QColor(RULE if abs(v) < 1e-20 else GRID), .7))
            painter.drawLine(QPointF(box.left(), Y(v)), QPointF(box.right(), Y(v)))
        painter.setPen(QPen(QColor(BOUNDARY), .85, Qt.PenStyle.DashLine))
        for boundary in d.boundaries:
            if xmin < float(boundary) < xmax:
                painter.drawLine(QPointF(X(boundary), box.top()), QPointF(X(boundary), box.bottom()))

        def series_pen(color, index):
            pen = QPen(QColor(color), 2. if index == 0 else 1.8)
            pattern = series_dash_pattern(index)
            if pattern:
                pen.setDashPattern(list(pattern))
            pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
            return pen

        painter.save()
        painter.setClipRect(box)
        if self.tracks is not None:
            for i, track in enumerate(self.tracks):
                curve, active = QPainterPath(), False
                for point in track:
                    if len(point) < 3 or not all(math.isfinite(float(v)) for v in point[:3]):
                        active = False
                        continue
                    point = QPointF(X(point[2]), Y(point[0]))
                    if not active:
                        curve.moveTo(point)
                        active = True
                    else:
                        curve.lineTo(point)
                color = QColor(PALETTE[i % len(PALETTE)])
                color.setAlpha(175)
                painter.setPen(QPen(color, 1.15))
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawPath(curve)
        else:
            curves, fills = [], []
            for index, (label, values, color, fill) in enumerate(d.series):
                count, curve, active = min(len(d.x), len(values)), QPainterPath(), False
                for i in range(count):
                    x, y = float(d.x[i]), float(values[i])
                    if not math.isfinite(x) or not math.isfinite(y):
                        active = False
                        continue
                    prev = float(d.x[i - 1]) if i else x - (float(d.x[1]) - x if count > 1 else xmax)
                    nxt = float(d.x[i + 1]) if i + 1 < count else x + (x - prev)
                    if not math.isfinite(prev):
                        prev = x - (nxt - x) if math.isfinite(nxt) else x - 1
                    if not math.isfinite(nxt):
                        nxt = x + (x - prev)
                    a, b = (prev + x) / 2, (x + nxt) / 2
                    if not active:
                        curve.moveTo(X(a), Y(y))
                        active = True
                    else:
                        curve.lineTo(X(a), Y(y))
                    curve.lineTo(X(b), Y(y))
                    if fill:
                        wash = QColor(color)
                        wash.setAlpha(23 if len(d.series) <= 3 else 14)
                        fills.append((QRectF(QPointF(X(a), Y(max(y, 0))),
                                             QPointF(X(b), Y(min(y, 0)))), wash))
                curves.append((curve, color, index))
            # All washes go behind all strokes, preserving weak overlapping lines.
            for rect, wash in fills:
                painter.fillRect(rect, wash)
            for curve, color, index in curves:
                painter.setPen(series_pen(color, index))
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawPath(curve)
        painter.restore()
        if self.tracks is not None and not points:
            text(box, "无已记录轨迹" if self.language == "zh" else "No stored tracks",
                 12, color=MUTED, align=center)
        elif self.tracks is None and not any(v != 0 for v in all_values):
            text(box, "未记录到计数" if self.language == "zh" else "No counts recorded",
                 12, color=MUTED, align=center)

        # The quiet top/right border recedes; the measuring axes remain crisp.
        painter.setPen(QPen(QColor(FRAME), .75))
        painter.drawLine(box.topLeft(), box.topRight())
        painter.drawLine(box.topRight(), box.bottomRight())
        painter.setPen(QPen(QColor(INK), 1.))
        painter.drawLine(box.topLeft(), box.bottomLeft())
        painter.drawLine(box.bottomLeft(), box.bottomRight())
        for v in yticks:
            y = Y(v)
            painter.setPen(QPen(QColor(INK), .9))
            painter.drawLine(QPointF(box.left() - 4, y), QPointF(box.left(), y))
            text(QRectF(35, y - 10, left - 45, 20), format_tick(v / yscale, ystep),
                 tick_size, align=Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        for v in xticks:
            x = X(v)
            painter.setPen(QPen(QColor(INK), .9))
            painter.drawLine(QPointF(x, box.bottom()), QPointF(x, box.bottom() + 4))
            text(QRectF(x - 38, box.bottom() + 7, 76, 21), format_tick(v / xscale, xstep),
                 tick_size, align=center)
        if yexponent:
            text(QRectF(left, box.top() - 23, 100, 20), "×10" + _exponent(yexponent), tick_size)
        xfactor_width = 64 if xexponent else 0
        xlabel_rect = QRectF(left, box.bottom() + 30, available - xfactor_width, 24)
        text(xlabel_rect, d.xlabel, label_size, align=center)
        if xexponent:
            text(QRectF(box.right() - 64, box.bottom() + 31, 64, 22),
                 "×10" + _exponent(xexponent), tick_size,
                 align=Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        painter.save()
        painter.translate(23 if compact else 25, box.center().y())
        painter.rotate(-90)
        ylabel_height = max(30., metrics(label_size).boundingRect(
            QRectF(0, 0, box.height(), 500), int(center | Qt.TextFlag.TextWordWrap), d.ylabel).height() + 2)
        ylabel_rect = QRectF(-box.height() / 2, -ylabel_height / 2, box.height(), ylabel_height)
        # Wrap long unit labels instead of shrinking them to unreadable sizes.
        text(ylabel_rect, d.ylabel, label_size, align=center | Qt.TextFlag.TextWordWrap)
        painter.restore()

        for rect, shown, label, color, index in legend:
            line_y = rect.top() + fm.height() / 2
            painter.setPen(series_pen(color, index))
            painter.drawLine(QPointF(rect.left(), line_y), QPointF(rect.left() + sample_width, line_y))
            text(QRectF(rect.left() + sample_width + sample_gap, rect.top(),
                        rect.width() - sample_width - sample_gap, rect.height()), shown, legend_size, align=wrap)
        note_y = box.bottom() + (60 if compact else 69)
        note_rects = []
        for note, note_h in notes:
            severity = ("#A3382B" if "DIAGNOSTIC" in note or "仅诊断" in note
                        else "#966300" if "Partial" in note or "部分" in note else MUTED)
            rect = QRectF(left, note_y, available, note_h)
            text(rect, note, note_size, color=severity, align=wrap)
            note_rects.append(rect)
            note_y += note_h

        # Geometries support regression checks for clipping at real window sizes.
        self._last_layout = {
            "canvas": (w, h), "plot": box, "title": title_rect,
            "statistics": statistic_rects, "legend": legend, "notes": note_rects,
            "xlabel": xlabel_rect, "font_sizes": {"tick": tick_size, "label": label_size,
                                                "legend": legend_size, "note": note_size},
            "ylabel_bounds": QRectF((23 if compact else 25) - ylabel_height / 2,
                                   box.top(), ylabel_height, box.height()),
        }
        painter.restore()
