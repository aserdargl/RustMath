"""Native Block-Based Paper Sheet & Reactive Calculations Canvas for PyQt6/PySide6.

Provides a clean, modern native replacement for legacy Sheet, Calculations, and
Equation Plotter pages:
- **Text blocks** (headings / engineering notes)
- **Reactive Math blocks** (2D `RustMathCanvas` + cascading unit-aware `rustmath_py.MathWorksheet` results)
- **Plot blocks** (pluggable `plot_widget_factory` for Rust **CarbonPlot** + built-in crisp
  `NativeRustPlotWidget` fed by `rustmath_py.PlotSampler` with jump/asymptote/root markers!)
- **Table blocks** (`QTableWidget` powered by `RustMathTableDelegate`)
"""

from __future__ import annotations

import json
import math
from typing import Any, Callable, Iterable

try:
    from PyQt6.QtCore import QPointF, QRectF, Qt, pyqtSignal
    from PyQt6.QtGui import QColor, QFont, QPainter, QPainterPath, QPen
    from PyQt6.QtWidgets import (
        QDoubleSpinBox,
        QFrame,
        QHBoxLayout,
        QLabel,
        QMenu,
        QPushButton,
        QScrollArea,
        QSizePolicy,
        QTableWidget,
        QTableWidgetItem,
        QTextEdit,
        QToolButton,
        QVBoxLayout,
        QWidget,
        QWidgetAction,
    )
except ImportError:
    from PySide6.QtCore import QPointF, QRectF, Qt, Signal as pyqtSignal
    from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath, QPen
    from PySide6.QtWidgets import (
        QDoubleSpinBox,
        QFrame,
        QHBoxLayout,
        QLabel,
        QMenu,
        QPushButton,
        QScrollArea,
        QSizePolicy,
        QTableWidget,
        QTableWidgetItem,
        QTextEdit,
        QToolButton,
        QVBoxLayout,
        QWidget,
        QWidgetAction,
    )

import rustmath_py

from .plot3d_widget import NativeRustPlot3DWidget
from .table_delegate import RustMathTableDelegate
from .widget import RustMathCanvas, _MatrixGridMenu, _PiecewiseGalleryMenu


_PAPER_SHEET_QSS = """
QWidget#rustmathSheetRoot {
    background: #ece9e2;
}
QFrame#rustmathSheetToolbar {
    background: #f5f3ee;
    border-bottom: 1px solid #c7c1b7;
}
QFrame#rustmathSheetToolbar QPushButton, QFrame#rustmathSheetToolbar QToolButton {
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #ffffff, stop:1 #e7e5e4);
    color: #292524;
    border: 1px solid #a8a29e;
    border-radius: 3px;
    padding: 3px 9px;
    font-size: 11.5px;
    font-weight: 600;
}
QFrame#rustmathSheetToolbar QPushButton:hover, QFrame#rustmathSheetToolbar QToolButton:hover {
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #fffbeb, stop:1 #fde68a);
    border-color: #b45309;
}
QFrame#rustmathSheetToolbar QToolButton::menu-indicator {
    image: none;
}
QScrollArea#rustmathPaperScroll, QWidget#rustmathPaperViewport {
    background: #ece9e2;
    border: none;
}
QFrame#rustmathPaperPage {
    background: #ffffff;
    border: 1px solid #c7c1b7;
    border-radius: 5px;
}
QFrame#rustmathBlockCard {
    background: #ffffff;
    border: 1px solid #e7e5e4;
    border-radius: 5px;
}
QFrame#rustmathBlockCard:hover {
    border-color: #d6d3d1;
}
QPushButton#rustmathBlockTinyBtn {
    background: transparent;
    color: #78716c;
    border: none;
    border-radius: 3px;
    padding: 1px 5px;
    font-size: 11px;
}
QPushButton#rustmathBlockTinyBtn:hover {
    background: #fef3c7;
    color: #92400e;
}
"""


class NativeRustPlotWidget(QWidget):
    """Crisp Native QPainter fallback plot powered by `rustmath_py.PlotSampler`.

    Renders anti-aliased curve segments, exact discontinuity jump markers (`○`/`●`),
    dashed crimson vertical asymptotes (`1/x`), and emerald root markers (`f(x) = 0`).
    Datenburg can swap this with Rust **CarbonPlot** via `set_plot_widget_factory(...)`.
    """

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._data: dict[str, Any] = {}
        self._error: str = ""
        self._x_min: float = -6.0
        self._x_max: float = 6.0
        self.setMinimumHeight(210)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)

    def set_curve_data(
        self, data: dict[str, Any] | None, *, x_min: float, x_max: float, error: str = ""
    ) -> None:
        self._data = data or {}
        self._x_min = float(x_min)
        self._x_max = float(x_max)
        self._error = str(error or "")
        self.update()

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        outer = QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0)
        p.setBrush(QColor(252, 252, 251))
        p.setPen(QPen(QColor(214, 211, 209), 1.0))
        p.drawRoundedRect(outer, 4.0, 4.0)

        if self._error:
            p.setPen(QColor(185, 28, 28))
            p.setFont(QFont("Segoe UI", 10))
            p.drawText(outer.adjusted(12, 12, -12, -12), Qt.AlignmentFlag.AlignCenter, self._error)
            return

        segments = self._data.get("segments") or []
        if not segments:
            p.setPen(QColor(120, 113, 108))
            p.setFont(QFont("Segoe UI", 10))
            p.drawText(outer, Qt.AlignmentFlag.AlignCenter, "Grafik için ifade girin")
            return

        plot = outer.adjusted(44.0, 14.0, -16.0, -26.0)
        if plot.width() <= 10.0 or plot.height() <= 10.0:
            return

        x_min, x_max = self._x_min, self._x_max
        if x_max <= x_min:
            x_max = x_min + 1.0
        y_min = float(self._data.get("y_min", -5.0))
        y_max = float(self._data.get("y_max", 5.0))
        pad_y = max(0.2, (y_max - y_min) * 0.12)
        y_min -= pad_y
        y_max += pad_y

        def to_px(x: float, y: float) -> QPointF:
            tx = (x - x_min) / (x_max - x_min)
            ty = (y - y_min) / (y_max - y_min)
            return QPointF(plot.left() + tx * plot.width(), plot.bottom() - ty * plot.height())

        # Subtle gridlines + axis ticks
        p.setPen(QPen(QColor(231, 229, 228), 0.8))
        tick_font = QFont("Segoe UI", 8)
        p.setFont(tick_font)
        for i in range(5):
            frac = i / 4.0
            gx = plot.left() + frac * plot.width()
            gy = plot.bottom() - frac * plot.height()
            p.setPen(QPen(QColor(231, 229, 228), 0.8))
            p.drawLine(QPointF(gx, plot.top()), QPointF(gx, plot.bottom()))
            p.drawLine(QPointF(plot.left(), gy), QPointF(plot.right(), gy))
            xv = x_min + frac * (x_max - x_min)
            yv = y_min + frac * (y_max - y_min)
            p.setPen(QColor(120, 113, 108))
            p.drawText(QRectF(gx - 24, plot.bottom() + 3, 48, 16), Qt.AlignmentFlag.AlignCenter, f"{xv:.2g}")
            p.drawText(QRectF(2, gy - 8, 38, 16), Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, f"{yv:.2g}")

        # Zero axes
        p.setPen(QPen(QColor(168, 162, 158), 1.1))
        if x_min <= 0.0 <= x_max:
            p0 = to_px(0.0, y_min)
            p1 = to_px(0.0, y_max)
            p.drawLine(p0, p1)
        if y_min <= 0.0 <= y_max:
            p0 = to_px(x_min, 0.0)
            p1 = to_px(x_max, 0.0)
            p.drawLine(p0, p1)

        p.save()
        p.setClipRect(plot)

        # Asymptote guides & Jump markers
        for disc in self._data.get("discontinuities") or []:
            dx = float(disc.get("x", 0.0))
            kind = str(disc.get("kind") or "")
            if kind == "asymptote":
                px = to_px(dx, 0.0).x()
                pen = QPen(QColor(220, 38, 38, 140), 1.0, Qt.PenStyle.DashLine)
                p.setPen(pen)
                p.drawLine(QPointF(px, plot.top()), QPointF(px, plot.bottom()))

        # Continuous curve polylines
        curve_pen = QPen(QColor(37, 99, 235), 2.1)
        curve_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        curve_pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(curve_pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        for seg in segments:
            if len(seg) < 2:
                continue
            path = QPainterPath(to_px(seg[0][0], seg[0][1]))
            for x, y in seg[1:]:
                if math.isfinite(x) and math.isfinite(y):
                    path.lineTo(to_px(x, y))
            p.drawPath(path)

        # Step jump endpoints (open hollow circle on left, filled dot on right)
        for disc in self._data.get("discontinuities") or []:
            if disc.get("kind") == "jump":
                dx = float(disc["x"])
                yl = disc.get("y_left")
                yr = disc.get("y_right")
                if yl is not None and math.isfinite(float(yl)):
                    pt = to_px(dx, float(yl))
                    p.setPen(QPen(QColor(37, 99, 235), 1.6))
                    p.setBrush(QColor(255, 255, 255))
                    p.drawEllipse(pt, 3.6, 3.6)
                if yr is not None and math.isfinite(float(yr)):
                    pt = to_px(dx, float(yr))
                    p.setPen(QPen(QColor(37, 99, 235), 1.4))
                    p.setBrush(QColor(37, 99, 235))
                    p.drawEllipse(pt, 3.6, 3.6)

        # Root dots (`f(x) = 0`)
        p.setPen(QPen(QColor(22, 101, 52), 1.2))
        p.setBrush(QColor(34, 197, 94))
        for rx in (self._data.get("roots") or [])[:16]:
            if math.isfinite(float(rx)):
                p.drawEllipse(to_px(float(rx), 0.0), 3.2, 3.2)

        p.restore()


class _PaperBlockBase(QFrame):
    removeRequested = pyqtSignal(object)
    moveUpRequested = pyqtSignal(object)
    moveDownRequested = pyqtSignal(object)

    def __init__(self, kind: str, title: str, parent: QWidget | None = None):
        super().__init__(parent)
        self.block_kind = kind
        self.setObjectName("rustmathBlockCard")
        self._root = QVBoxLayout(self)
        self._root.setContentsMargins(10, 7, 10, 8)
        self._root.setSpacing(5)

        hdr = QHBoxLayout()
        hdr.setSpacing(4)
        self._kind_label = QLabel(title, self)
        self._kind_label.setTextFormat(Qt.TextFormat.PlainText)
        self._kind_label.setStyleSheet("color:#57534e; font-size:10px; font-weight:400;")
        hdr.addWidget(self._kind_label)
        hdr.addStretch(1)

        for sym, tip, sig in (
            ("↑", "Yukarı taşı", self.moveUpRequested),
            ("↓", "Aşağı taşı", self.moveDownRequested),
            ("✕", "Bloğu sil", self.removeRequested),
        ):
            b = QPushButton(sym, self)
            b.setObjectName("rustmathBlockTinyBtn")
            b.setToolTip(tip)
            b.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            b.clicked.connect(lambda _c=False, s=sig: s.emit(self))
            hdr.addWidget(b)
        self._root.addLayout(hdr)
        self._header = hdr

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.block_kind}


class _PaperTextBlock(_PaperBlockBase):
    changed = pyqtSignal()

    def __init__(self, text: str = "", parent: QWidget | None = None):
        super().__init__("text", "Metin / Not", parent)
        self.edit = QTextEdit(self)
        self.edit.setPlainText(str(text or ""))
        self.edit.setPlaceholderText("Başlık veya mühendislik notu yazın...")
        self.edit.setFrameShape(QFrame.Shape.NoFrame)
        self.edit.setMinimumHeight(44)
        self.edit.setMaximumHeight(160)
        self.edit.setStyleSheet("background:transparent; color:#292524; font-size:12.5px;")
        self.edit.textChanged.connect(self.changed.emit)
        self._root.addWidget(self.edit)

    def to_dict(self) -> dict[str, Any]:
        return {"kind": "text", "text": self.edit.toPlainText()}


class _PaperMathBlock(_PaperBlockBase):
    changed = pyqtSignal()
    canvasFocused = pyqtSignal(object)

    def __init__(
        self,
        expr: str = "",
        title: str = "Denklem",
        target_unit: str | None = None,
        known_aliases: Iterable[str] | None = None,
        input_factory=None,
        parent: QWidget | None = None,
    ):
        super().__init__("math", title or "Denklem", parent)
        self.title = title or "Denklem"
        self.target_unit = target_unit

        if input_factory is not None:
            self.title_input = input_factory(self, "Row title", self.title)
            self.unit_input = input_factory(self, "Target unit", target_unit or "")
            self.unit_input.setPlaceholderText("Target unit")
            self.title_input.editingFinished.connect(self._commit_fields)
            self.unit_input.editingFinished.connect(self._commit_fields)
            self._header.replaceWidget(self._kind_label, self.title_input)
            self._kind_label.hide()
            self._header.setStretch(0, 1)
            self._header.insertWidget(1, self.unit_input)
            self._header.setStretch(2, 0)

        row = QHBoxLayout()
        row.setSpacing(10)
        self.canvas = RustMathCanvas(expr, self)
        self.canvas.set_min_canvas_height(58)
        self.canvas.set_font_size(22.0)
        if known_aliases:
            self.canvas.engine.set_known_aliases(list(known_aliases))
        self.canvas.changed.connect(self.changed.emit)
        self.canvas.focused.connect(lambda: self.canvasFocused.emit(self.canvas))
        row.addWidget(self.canvas, 1)

        self.result_badge = QLabel("", self)
        self.result_badge.setTextFormat(Qt.TextFormat.PlainText)
        self.result_badge.setMinimumWidth(90)
        self.result_badge.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.result_badge.setStyleSheet(
            "color:#1d4ed8; font-family:'Cambria Math', 'Segoe UI', serif; font-size:13px; font-weight:400;"
        )
        row.addWidget(self.result_badge)
        self._root.addLayout(row)

    def set_result(self, text: str, *, is_error: bool = False) -> None:
        self.result_badge.setText(text)
        if is_error:
            self.result_badge.setStyleSheet(
                "color:#b91c1c; background:#fee2e2; border:1px solid #fca5a5; "
                "border-radius:2px; padding:0px 5px; font-size:11px; font-weight:400;"
            )
        elif text:
            self.result_badge.setStyleSheet(
                "color:#1d4ed8; background:#f0f7ff; border:1px solid #bfdbfe; "
                "border-radius:2px; padding:0px 5px; font-family:'Cambria Math', 'Segoe UI', serif; "
                "font-size:13px; font-weight:400;"
            )
        else:
            self.result_badge.setStyleSheet("color:#78716c;")

    def expression(self) -> str:
        return self.canvas.engine.to_datenburg()

    def _commit_fields(self) -> None:
        self.title = self.title_input.text().strip()
        self.target_unit = self.unit_input.text().strip() or None
        self.changed.emit()

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": "math",
            "title": self.title,
            "expr": self.expression(),
            "latex": self.canvas.engine.to_latex(),
            "target_unit": self.target_unit,
        }


class _RangeSpinBox(QDoubleSpinBox):
    """Plot limit that keeps small values instead of rounding them to two decimals."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.setDecimals(15)

    def textFromValue(self, value: float) -> str:
        text = f"{value:.12f}".rstrip("0").rstrip(".")
        return self.locale().toString(value, "g", 12) if text in ("0", "-0") and value else text.replace(
            ".", self.locale().decimalPoint()
        )


class _PaperPlotBlock(_PaperBlockBase):
    changed = pyqtSignal()
    canvasFocused = pyqtSignal(object)

    def __init__(
        self,
        expr: str = "sin(x)",
        x_min: float = -6.28,
        x_max: float = 6.28,
        *,
        plot_widget_factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None = None,
        known_aliases: Iterable[str] | None = None,
        stepper_factory=None,
        parent: QWidget | None = None,
    ):
        super().__init__("plot", "Grafik (Rust PlotSampler / CarbonPlot)", parent)
        self._plot_factory = plot_widget_factory
        self._known_aliases = list(known_aliases or [])
        self._vars: dict[str, float] = {}
        self._custom_plot_widget: QWidget | None = None

        ctrl = QHBoxLayout()
        ctrl.setSpacing(6)
        self.canvas = RustMathCanvas(expr, self)
        self.canvas.set_min_canvas_height(46)
        self.canvas.set_font_size(19.0)
        if self._known_aliases:
            self.canvas.engine.set_known_aliases(self._known_aliases)
        self.canvas.changed.connect(self._on_changed)
        self.canvas.focused.connect(lambda: self.canvasFocused.emit(self.canvas))
        ctrl.addWidget(self.canvas, 1)

        self.x_min_spin = self._domain_control(stepper_factory, "Minimum x", x_min)
        ctrl.addWidget(QLabel("x min", self))
        self.x_min_spin.valueChanged.connect(self._on_changed)
        ctrl.addWidget(self.x_min_spin)

        self.x_max_spin = self._domain_control(stepper_factory, "Maximum x", x_max)
        ctrl.addWidget(QLabel("x max", self))
        self.x_max_spin.valueChanged.connect(self._on_changed)
        ctrl.addWidget(self.x_max_spin)
        self._root.addLayout(ctrl)

        self._plot_slot_layout = QVBoxLayout()
        self._plot_slot_layout.setContentsMargins(0, 2, 0, 0)
        self._fallback_plot = NativeRustPlotWidget(self)
        self._plot_slot_layout.addWidget(self._fallback_plot)
        self._root.addLayout(self._plot_slot_layout)

        self.refresh_plot()

    def _domain_control(self, factory, name, value):
        if factory is not None:
            return factory(self, name, value)
        control = _RangeSpinBox(self)
        control.setRange(-1e12, 1e12)
        control.setValue(float(value))
        control.setAccessibleName(name)
        return control

    def set_context_vars(self, vars_map: dict[str, float], aliases: Iterable[str]) -> None:
        self._vars = dict(vars_map)
        self._known_aliases = list(aliases)
        self.canvas.engine.set_known_aliases(self._known_aliases)
        self.refresh_plot()

    def set_plot_widget_factory(
        self, factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None
    ) -> None:
        self._plot_factory = factory
        self.refresh_plot()

    def _on_changed(self) -> None:
        self.refresh_plot()
        self.changed.emit()

    def refresh_plot(self) -> dict[str, Any] | None:
        expr = self.canvas.engine.to_latex() or self.canvas.engine.to_datenburg()
        x_min = float(self.x_min_spin.value())
        x_max = float(self.x_max_spin.value())
        try:
            raw = rustmath_py.sample_curve_json(
                expr,
                "x",
                x_min,
                x_max,
                500,
                self._vars or None,
                self._known_aliases or None,
            )
            data = json.loads(raw)
            err = ""
        except Exception as exc:
            data = {}
            err = str(exc)

        if self._plot_factory is not None and not err:
            if self._custom_plot_widget is not None:
                self._plot_slot_layout.removeWidget(self._custom_plot_widget)
                self._custom_plot_widget.deleteLater()
                self._custom_plot_widget = None
            self._fallback_plot.hide()
            custom = self._plot_factory(data, expr, self)
            self._custom_plot_widget = custom
            self._plot_slot_layout.addWidget(custom)
        else:
            if self._custom_plot_widget is not None:
                self._custom_plot_widget.hide()
            self._fallback_plot.show()
            self._fallback_plot.set_curve_data(data, x_min=x_min, x_max=x_max, error=err)
        return data

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": "plot",
            "expr": self.canvas.engine.to_datenburg(),
            "latex": self.canvas.engine.to_latex(),
            "x_min": float(self.x_min_spin.value()),
            "x_max": float(self.x_max_spin.value()),
        }


class _PaperPlot3DBlock(_PaperBlockBase):
    """Interactive 3D Surface / Implicit block (`z = f(x, y)` or `F(x, y, z) = 0`) with CarbonPlot hook."""

    changed = pyqtSignal()
    canvasFocused = pyqtSignal(object)

    def __init__(
        self,
        expr: str = "sin(x) * cos(y)",
        x_min: float = -3.14,
        x_max: float = 3.14,
        y_min: float = -3.14,
        y_max: float = 3.14,
        *,
        plot3d_widget_factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None = None,
        known_aliases: Iterable[str] | None = None,
        parent: QWidget | None = None,
    ):
        super().__init__("plot3d", "3B Yüzey Grafiği (Rust SurfaceSampler / CarbonPlot 3D)", parent)
        self._plot3d_factory = plot3d_widget_factory
        self._known_aliases = list(known_aliases or [])
        self._vars: dict[str, float] = {}
        self._custom_widget: QWidget | None = None

        ctrl = QHBoxLayout()
        ctrl.setSpacing(6)
        self.canvas = RustMathCanvas(expr, self)
        self.canvas.set_min_canvas_height(46)
        self.canvas.set_font_size(18.5)
        if self._known_aliases:
            self.canvas.engine.set_known_aliases(self._known_aliases)
        self.canvas.changed.connect(self._on_changed)
        self.canvas.focused.connect(lambda: self.canvasFocused.emit(self.canvas))
        ctrl.addWidget(self.canvas, 1)

        # The control edits one symmetric range; a loaded document keeps its own until then.
        self._ranges = (float(x_min), float(x_max), float(y_min), float(y_max))
        self.range_spin = _RangeSpinBox(self)
        self.range_spin.setRange(1e-9, 1e9)
        self.range_spin.setValue(max(map(abs, self._ranges)))
        self.range_spin.setPrefix("±")
        self.range_spin.setFixedWidth(74)
        self.range_spin.valueChanged.connect(self._on_range_edited)
        ctrl.addWidget(self.range_spin)

        wire_btn = QPushButton("Tel Kafes", self)
        wire_btn.setCheckable(True)
        wire_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        wire_btn.toggled.connect(lambda checked: self._fallback_plot3d.set_wireframe(checked))
        ctrl.addWidget(wire_btn)
        self._root.addLayout(ctrl)

        self._slot_layout = QVBoxLayout()
        self._slot_layout.setContentsMargins(0, 2, 0, 0)
        self._fallback_plot3d = NativeRustPlot3DWidget(self)
        self._slot_layout.addWidget(self._fallback_plot3d)
        self._root.addLayout(self._slot_layout)

        self.refresh_plot()

    def set_context_vars(self, vars_map: dict[str, float], aliases: Iterable[str]) -> None:
        self._vars = dict(vars_map)
        self._known_aliases = list(aliases)
        self.canvas.engine.set_known_aliases(self._known_aliases)
        self.refresh_plot()

    def set_plot3d_widget_factory(
        self, factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None
    ) -> None:
        self._plot3d_factory = factory
        self.refresh_plot()

    def _on_range_edited(self, r: float) -> None:
        self._ranges = (-r, r, -r, r)
        self._on_changed()

    def _on_changed(self) -> None:
        self.refresh_plot()
        self.changed.emit()

    def refresh_plot(self) -> dict[str, Any] | None:
        expr = self.canvas.engine.to_latex() or self.canvas.engine.to_datenburg()
        try:
            raw = rustmath_py.sample_surface_json(
                expr,
                *self._ranges,
                32,
                32,
                self._vars or None,
                self._known_aliases or None,
            )
            data = json.loads(raw)
            err = ""
        except Exception as exc:
            data = {}
            err = str(exc)

        if self._plot3d_factory is not None and not err:
            if self._custom_widget is not None:
                self._slot_layout.removeWidget(self._custom_widget)
                self._custom_widget.deleteLater()
                self._custom_widget = None
            self._fallback_plot3d.hide()
            custom = self._plot3d_factory(data, expr, self)
            self._custom_widget = custom
            self._slot_layout.addWidget(custom)
        else:
            if self._custom_widget is not None:
                self._custom_widget.hide()
            self._fallback_plot3d.show()
            self._fallback_plot3d.set_mesh_data(data if not err else None, error=err)
        return data

    def to_dict(self) -> dict[str, Any]:
        x_min, x_max, y_min, y_max = self._ranges
        return {
            "kind": "plot3d",
            "expr": self.canvas.engine.to_datenburg(),
            "latex": self.canvas.engine.to_latex(),
            "x_min": x_min,
            "x_max": x_max,
            "y_min": y_min,
            "y_max": y_max,
        }


class _PaperTableBlock(_PaperBlockBase):
    changed = pyqtSignal()

    def __init__(
        self,
        rows: int = 2,
        cols: int = 3,
        cells: list[list[str]] | None = None,
        known_aliases: Iterable[str] | None = None,
        parent: QWidget | None = None,
    ):
        super().__init__("table", "Matematik Tablosu", parent)
        self.table = QTableWidget(max(1, rows), max(1, cols), self)
        self.delegate = RustMathTableDelegate(
            self.table, font_size=15.5, known_aliases=known_aliases
        )
        self.table.setItemDelegate(self.delegate)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setDefaultSectionSize(38)
        self.table.setMinimumHeight(max(96, rows * 40 + 30))

        if cells:
            for r, row_vals in enumerate(cells[:rows]):
                for c, val in enumerate(row_vals[:cols]):
                    self.table.setItem(r, c, QTableWidgetItem(str(val)))
        self.table.itemChanged.connect(lambda _it: self.changed.emit())
        self._root.addWidget(self.table)

    def to_dict(self) -> dict[str, Any]:
        rows = self.table.rowCount()
        cols = self.table.columnCount()
        grid = [
            [
                (self.table.item(r, c).text() if self.table.item(r, c) is not None else "")
                for c in range(cols)
            ]
            for r in range(rows)
        ]
        return {"kind": "table", "rows": rows, "cols": cols, "cells": grid}


class RustMathPaperSheet(QWidget):
    """Native Block-Based Engineering Paper Sheet & Calculations Widget.

    Combines native `RustMathCanvas` blocks, cascading unit-aware `rustmath_py.MathWorksheet`
    recalculation, `RustMathTableDelegate` formula tables, and pluggable Rust **CarbonPlot**
    (or built-in `NativeRustPlotWidget`) blocks inside one cohesive warm paper surface.
    """

    documentChanged = pyqtSignal()

    def __init__(
        self,
        parent: QWidget | None = None,
        *,
        plot_widget_factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None = None,
        plot3d_widget_factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None = None,
        external_evaluator: Callable[[list[dict[str, Any]]], list[tuple[str, bool]]] | None = None,
        known_aliases: Iterable[str] | None = None,
        input_factory=None,
        stepper_factory=None,
        compact_toolbar=False,
    ):
        super().__init__(parent)
        self.setObjectName("rustmathSheetRoot")
        self.setStyleSheet(_PAPER_SHEET_QSS)
        self._plot_widget_factory = plot_widget_factory
        self._plot3d_widget_factory = plot3d_widget_factory
        self._external_evaluator = external_evaluator
        self._known_aliases: list[str] = [str(a).strip() for a in (known_aliases or ()) if str(a).strip()]
        self._input_factory = input_factory
        self._stepper_factory = stepper_factory
        self._loading = False
        self._blocks: list[_PaperBlockBase] = []
        self._active_canvas: RustMathCanvas | None = None

        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        # Compact Definitions-style Sheet Toolbar
        tb = QFrame(self)
        tb.setObjectName("rustmathSheetToolbar")
        tb_l = QHBoxLayout(tb)
        tb_l.setContentsMargins(10, 6, 10, 6)
        tb_l.setSpacing(5)

        add_actions = (
            ("+ Metin", lambda: self.add_text_block("")),
            ("+ Denklem", lambda: self.add_math_block("")),
            ("+ 2B Grafik", lambda: self.add_plot_block("sin(x)")),
            ("+ 3B Grafik", lambda: self.add_plot3d_block("sin(x) * cos(y)")),
            ("+ Tablo", lambda: self.add_table_block(2, 3)),
        )
        if compact_toolbar:
            add_button = QToolButton(tb)
            add_button.setText("Add block")
            add_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
            add_menu = QMenu(add_button)
            for label, (_, handler) in zip(("Text", "Formula", "Graph", "3D Graph", "Table"), add_actions):
                add_menu.addAction(label, handler)
            add_button.setMenu(add_menu)
            tb_l.addWidget(add_button)
        else:
            for lbl, handler in add_actions:
                btn = QPushButton(lbl, tb)
                btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
                btn.clicked.connect(handler)
                tb_l.addWidget(btn)

        tb_l.addSpacing(8)
        script_actions = (
            ("x₂", "Alt indis (_)", lambda: self._active_script(False)),
            ("x²", "Üs (^)", lambda: self._active_script(True)),
            ("a/b", "Kesir (/)", lambda: self._active_template(r"\frac{\square}{\square}")),
            ("√", "Karekök", lambda: self._active_template(r"\sqrt{\square}")),
        )
        if not compact_toolbar:
            for lbl, tip, fn in script_actions:
                b = QPushButton(lbl, tb)
                b.setToolTip(tip)
                b.setFocusPolicy(Qt.FocusPolicy.NoFocus)
                b.clicked.connect(fn)
                tb_l.addWidget(b)

        # Shared Structures Menu (Matrix 5x5 + Piecewise / Heaviside)
        struct_btn = QToolButton(tb)
        struct_btn.setText("Structures" if compact_toolbar else "☰ Yapılar ▾")
        struct_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        struct_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        menu = QMenu(struct_btn)
        if compact_toolbar:
            for label, (_, _, handler) in zip(("Subscript", "Superscript", "Fraction", "Square root"), script_actions):
                menu.addAction(label, handler)
            menu.addSeparator()
        mat_sub = menu.addMenu("⊞ Matris (5×5)")
        mat_grid = _MatrixGridMenu(mat_sub)
        mat_grid.matrixChosen.connect(
            lambda k, r, c: (menu.close(), self._active_matrix(k, r, c))
        )
        mat_act = QWidgetAction(mat_sub)
        mat_act.setDefaultWidget(mat_grid)
        mat_sub.addAction(mat_act)

        pw_sub = menu.addMenu("{ Parçalı / Heaviside")
        pw_gallery = _PiecewiseGalleryMenu(pw_sub)
        pw_gallery.templateChosen.connect(lambda tpl: (menu.close(), self._active_template(tpl)))
        pw_act = QWidgetAction(pw_sub)
        pw_act.setDefaultWidget(pw_gallery)
        pw_sub.addAction(pw_act)
        struct_btn.setMenu(menu)
        tb_l.addWidget(struct_btn)

        tb_l.addStretch(1)
        recalc_btn = QPushButton("Calculate" if compact_toolbar else "🔄 Hesapla", tb)
        recalc_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        recalc_btn.clicked.connect(self.recalculate)
        tb_l.addWidget(recalc_btn)
        root.addWidget(tb)

        # Scrollable warm parchment canvas hosting the white Paper Page
        scroll = QScrollArea(self)
        scroll.setObjectName("rustmathPaperScroll")
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)

        viewport = QWidget(scroll)
        viewport.setObjectName("rustmathPaperViewport")
        vp_layout = QVBoxLayout(viewport)
        vp_layout.setContentsMargins(16, 14, 16, 20)
        vp_layout.setAlignment(Qt.AlignmentFlag.AlignTop | Qt.AlignmentFlag.AlignHCenter)

        self._page = QFrame(viewport)
        self._page.setObjectName("rustmathPaperPage")
        self._page.setMinimumWidth(540)
        self._page.setMaximumWidth(960)
        self._page.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self._page_layout = QVBoxLayout(self._page)
        self._page_layout.setContentsMargins(18, 16, 18, 22)
        self._page_layout.setSpacing(10)
        vp_layout.addWidget(self._page)
        vp_layout.addStretch(1)

        scroll.setWidget(viewport)
        root.addWidget(scroll, 1)

    def set_plot_widget_factory(
        self, factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None
    ) -> None:
        self._plot_widget_factory = factory
        for blk in self._blocks:
            if isinstance(blk, _PaperPlotBlock):
                blk.set_plot_widget_factory(factory)

    def set_plot3d_widget_factory(
        self, factory: Callable[[dict[str, Any], str, QWidget], QWidget] | None
    ) -> None:
        self._plot3d_widget_factory = factory
        for blk in self._blocks:
            if isinstance(blk, _PaperPlot3DBlock):
                blk.set_plot3d_widget_factory(factory)

    def set_known_aliases(self, aliases: Iterable[str]) -> None:
        self._known_aliases = [str(a).strip() for a in (aliases or ()) if str(a).strip()]
        for blk in self._blocks:
            if isinstance(blk, _PaperMathBlock):
                blk.canvas.engine.set_known_aliases(self._known_aliases)
            elif isinstance(blk, _PaperTableBlock):
                blk.delegate.set_known_aliases(self._known_aliases)
        self.recalculate()

    @property
    def blocks(self) -> list[_PaperBlockBase]:
        return list(self._blocks)

    def _register_block(self, blk: _PaperBlockBase) -> _PaperBlockBase:
        blk.removeRequested.connect(self._remove_block)
        blk.moveUpRequested.connect(lambda b: self._move_block(b, -1))
        blk.moveDownRequested.connect(lambda b: self._move_block(b, 1))
        self._blocks.append(blk)
        self._page_layout.addWidget(blk)
        self.documentChanged.emit()
        return blk

    def add_text_block(self, text: str = "") -> _PaperTextBlock:
        blk = _PaperTextBlock(text, self._page)
        blk.changed.connect(self.documentChanged.emit)
        self._register_block(blk)
        return blk

    def add_math_block(
        self, expr: str = "", title: str = "Denklem", target_unit: str | None = None
    ) -> _PaperMathBlock:
        blk = _PaperMathBlock(
            expr, title=title, target_unit=target_unit, known_aliases=self._known_aliases,
            input_factory=self._input_factory, parent=self._page
        )
        blk.changed.connect(self._on_math_changed)
        blk.canvasFocused.connect(self._set_active_canvas)
        self._register_block(blk)
        self._active_canvas = blk.canvas
        self.recalculate()
        return blk

    def add_plot_block(
        self, expr: str = "sin(x)", x_min: float = -6.28, x_max: float = 6.28
    ) -> _PaperPlotBlock:
        blk = _PaperPlotBlock(
            expr,
            x_min,
            x_max,
            plot_widget_factory=self._plot_widget_factory,
            known_aliases=self._known_aliases,
            stepper_factory=self._stepper_factory,
            parent=self._page,
        )
        blk.changed.connect(self.documentChanged.emit)
        blk.canvasFocused.connect(self._set_active_canvas)
        self._register_block(blk)
        self._active_canvas = blk.canvas
        return blk

    def add_plot3d_block(
        self,
        expr: str = "sin(x) * cos(y)",
        x_min: float = -3.14,
        x_max: float = 3.14,
        y_min: float = -3.14,
        y_max: float = 3.14,
    ) -> _PaperPlot3DBlock:
        blk = _PaperPlot3DBlock(
            expr,
            x_min,
            x_max,
            y_min,
            y_max,
            plot3d_widget_factory=self._plot3d_widget_factory,
            known_aliases=self._known_aliases,
            parent=self._page,
        )
        blk.changed.connect(self.documentChanged.emit)
        blk.canvasFocused.connect(self._set_active_canvas)
        self._register_block(blk)
        self._active_canvas = blk.canvas
        return blk

    def add_table_block(
        self, rows: int = 2, cols: int = 3, cells: list[list[str]] | None = None
    ) -> _PaperTableBlock:
        blk = _PaperTableBlock(
            rows, cols, cells=cells, known_aliases=self._known_aliases, parent=self._page
        )
        blk.changed.connect(self.documentChanged.emit)
        self._register_block(blk)
        return blk

    def _remove_block(self, blk: _PaperBlockBase) -> None:
        if blk in self._blocks:
            self._blocks.remove(blk)
            if self._active_canvas is getattr(blk, "canvas", None):
                self._active_canvas = None
            self._page_layout.removeWidget(blk)
            blk.hide()
            blk.setParent(None)
            blk.deleteLater()
            self.recalculate()
            self.documentChanged.emit()

    def _move_block(self, blk: _PaperBlockBase, delta: int) -> None:
        if blk not in self._blocks:
            return
        idx = self._blocks.index(blk)
        new_idx = max(0, min(len(self._blocks) - 1, idx + delta))
        if new_idx == idx:
            return
        self._blocks.pop(idx)
        self._blocks.insert(new_idx, blk)
        self._page_layout.removeWidget(blk)
        self._page_layout.insertWidget(new_idx, blk)
        self.recalculate()
        self.documentChanged.emit()

    def _set_active_canvas(self, canvas: RustMathCanvas) -> None:
        self._active_canvas = canvas

    def _active_script(self, is_sup: bool) -> None:
        if self._active_canvas is not None:
            self._active_canvas.engine.insert_script(is_sup)
            self._active_canvas._after_edit()

    def _active_template(self, tpl: str) -> None:
        if self._active_canvas is not None:
            self._active_canvas.engine.insert_template(tpl)
            self._active_canvas._after_edit()

    def _active_matrix(self, kind: str, rows: int, cols: int) -> None:
        if self._active_canvas is not None:
            self._active_canvas.engine.insert_matrix(kind, rows, cols)
            self._active_canvas._after_edit()

    def _on_math_changed(self) -> None:
        self.recalculate()
        self.documentChanged.emit()

    def recalculate(self) -> dict[str, float]:
        """Cascade variable definitions through all math blocks (unit-aware) and refresh plot blocks."""
        if self._loading:
            return {}
        math_blocks = [b for b in self._blocks if isinstance(b, _PaperMathBlock)]
        numeric_vars: dict[str, float] = {}

        if self._external_evaluator is not None:
            results = self._external_evaluator([b.to_dict() for b in math_blocks])
            for blk, (label, is_err) in zip(math_blocks, results):
                blk.set_result(label, is_error=is_err)
        elif math_blocks:
            ws = rustmath_py.MathWorksheet("PaperSheet")
            ws.replace_rows([(blk.title, blk.expression(), blk.target_unit) for blk in math_blocks])
            for blk, (display_res, is_error, binding) in zip(math_blocks, ws.results()):
                if is_error:
                    blk.set_result(f"⚠ {display_res}", is_error=True)
                elif display_res:
                    blk.set_result(f"= {display_res}", is_error=False)
                else:
                    blk.set_result("", is_error=False)
                if binding is not None:
                    name, value = binding
                    numeric_vars[name] = value

        merged_aliases = list(dict.fromkeys([*self._known_aliases, *numeric_vars.keys()]))
        for blk in self._blocks:
            if isinstance(blk, (_PaperPlotBlock, _PaperPlot3DBlock)):
                blk.set_context_vars(numeric_vars, merged_aliases)

        return numeric_vars

    def to_dict(self) -> dict[str, Any]:
        return {"blocks": [b.to_dict() for b in self._blocks]}

    def load_dict(self, data: dict[str, Any]) -> None:
        was_blocked = self.blockSignals(True)
        self._loading = True
        try:
            self._replace_blocks(data)
        finally:
            self._loading = False
            self.blockSignals(was_blocked)
        self.recalculate()
        self.documentChanged.emit()

    def _replace_blocks(self, data: dict[str, Any]) -> None:
        """Build the new blocks first, so a broken document leaves the current one in place."""
        previous = list(self._blocks)
        try:
            self._append_blocks(data)
        except Exception:
            for blk in [b for b in self._blocks if b not in previous]:
                self._remove_block(blk)
            raise
        for blk in previous:
            self._remove_block(blk)

    def _append_blocks(self, data: dict[str, Any]) -> None:
        for entry in data.get("blocks") or []:
            kind = str(entry.get("kind") or "")
            if kind == "text":
                self.add_text_block(entry.get("text", ""))
            elif kind == "math":
                self.add_math_block(
                    entry.get("latex") or entry.get("expr", ""),
                    title=entry.get("title", "Denklem"),
                    target_unit=entry.get("target_unit"),
                )
            elif kind == "plot":
                self.add_plot_block(
                    entry.get("latex") or entry.get("expr", "sin(x)"),
                    float(entry.get("x_min", -6.28)),
                    float(entry.get("x_max", 6.28)),
                )
            elif kind == "plot3d":
                self.add_plot3d_block(
                    entry.get("latex") or entry.get("expr", "sin(x) * cos(y)"),
                    float(entry.get("x_min", -3.14)),
                    float(entry.get("x_max", 3.14)),
                    float(entry.get("y_min", -3.14)),
                    float(entry.get("y_max", 3.14)),
                )
            elif kind == "table":
                self.add_table_block(
                    int(entry.get("rows", 2)),
                    int(entry.get("cols", 3)),
                    cells=entry.get("cells"),
                )
