"""WebView-free `QStyledItemDelegate` for rendering & editing 2D RustMath equations in Qt tables.

Designed for Datenburg's Equation Plotter tables, Sheet spreadsheets, and Definitions grids:
- Zero WebView / MathLive overhead — renders crisp 2D fractions, roots, integrals, matrices,
  and multi-branch `cases` directly via `QPainter` using cached Rust OpenType `MATH` layouts.
- Double-clicking (or pressing Enter/F2) opens an inline native `RustMathCanvas` editor right
  inside the cell with instant commit (`Enter`) and cancel (`Esc`).
"""

from __future__ import annotations

import json
from typing import Iterable

try:
    from PyQt6.QtCore import QModelIndex, QPointF, QRectF, QSize, Qt
    from PyQt6.QtGui import QColor, QFont, QPainter, QPainterPath, QPen, QPalette, QPolygonF
    from PyQt6.QtWidgets import QApplication, QStyle, QStyledItemDelegate, QStyleOptionViewItem
except ImportError:
    from PySide6.QtCore import QModelIndex, QPointF, QRectF, QSize, Qt
    from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath, QPen, QPalette, QPolygonF
    from PySide6.QtWidgets import QApplication, QStyle, QStyledItemDelegate, QStyleOptionViewItem

import rustmath_py

from .theme import CLASSIC_TOOL_THEME, CONTROL_HEIGHT, PANEL_MARGIN
from .widget import RustMathCanvas, _COLOR_MAP, _FONT_PROFILES


class RustMathTableDelegate(QStyledItemDelegate):
    """High-FPS native 2D mathematical cell renderer and inline editor for `QTableView`/`QTableWidget`."""

    def __init__(
        self,
        parent=None,
        *,
        font_size: float = 15.0,
        math_font_profile: str = "cambria",
        known_aliases: Iterable[str] | None = None,
        latex_output: bool = False,
        validate_cells: bool = True,
        min_row_height: int = CONTROL_HEIGHT,
        horizontal_padding: int = PANEL_MARGIN,
        center_align: bool = False,
        read_only: bool = False,
    ):
        super().__init__(parent)
        self._font_size = float(font_size)
        self._math_font_family = _FONT_PROFILES.get(
            str(math_font_profile or "cambria").lower(), "Cambria Math"
        )
        self._known_aliases: tuple[str, ...] = tuple(
            a.strip() for a in (known_aliases or ()) if str(a).strip()
        )
        self._latex_output = bool(latex_output)
        self._validate_cells = bool(validate_cells)
        self._min_row_height = max(CONTROL_HEIGHT, int(min_row_height))
        self._h_pad = max(3, int(horizontal_padding))
        self._center_align = bool(center_align)
        self._read_only = bool(read_only)
        self._layout_cache: dict[tuple[str, int, tuple[str, ...]], tuple[dict, bool]] = {}

    def set_known_aliases(self, aliases: Iterable[str]) -> None:
        cleaned = tuple(str(a).strip() for a in (aliases or ()) if str(a).strip())
        if cleaned != self._known_aliases:
            self._known_aliases = cleaned
            self._layout_cache.clear()

    def set_font_size(self, px: float) -> None:
        self._font_size = max(10.0, min(42.0, float(px)))
        self._layout_cache.clear()

    def set_math_font_profile(self, profile: str) -> None:
        self._math_font_family = _FONT_PROFILES.get(
            str(profile or "cambria").lower(), "Cambria Math"
        )

    def clear_cache(self) -> None:
        self._layout_cache.clear()

    def _get_cell_layout(self, text: str, font_px: float) -> tuple[dict, bool]:
        key = (text, int(round(font_px * 2)), self._known_aliases)
        cached = self._layout_cache.get(key)
        if cached is not None:
            return cached

        valid = True
        if self._validate_cells and text.strip() and "\\" not in text:
            try:
                rustmath_py.check_formula(text.strip())
            except ValueError:
                valid = False

        ed = rustmath_py.MathEditor(text)
        if self._known_aliases:
            ed.set_known_aliases(list(self._known_aliases))
        data = json.loads(ed.layout_json(float(font_px), False))

        if len(self._layout_cache) > 1024:
            self._layout_cache.clear()
        self._layout_cache[key] = (data, valid)
        return data, valid

    def _extract_text(self, index: QModelIndex) -> str:
        val = index.data(Qt.ItemDataRole.EditRole)
        if val is None:
            val = index.data(Qt.ItemDataRole.DisplayRole)
        return str(val or "")

    def sizeHint(self, option: QStyleOptionViewItem, index: QModelIndex) -> QSize:  # noqa: N802
        text = self._extract_text(index).strip()
        if not text:
            return QSize(80, self._min_row_height)
        data, _ = self._get_cell_layout(text, self._font_size)
        w = int(round(float(data.get("width", 40.0)))) + self._h_pad * 2 + 8
        h = int(
            round(float(data.get("ascent", 14.0)) + float(data.get("descent", 5.0)))
        ) + 12
        return QSize(max(64, w), max(self._min_row_height, h))

    def paint(self, painter: QPainter, option: QStyleOptionViewItem, index: QModelIndex) -> None:
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = self._extract_text(index)
        opt.text = ""

        style = opt.widget.style() if opt.widget is not None else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, opt.widget)

        if not text.strip():
            return

        rect = QRectF(opt.rect).adjusted(self._h_pad, 3.0, -self._h_pad, -3.0)
        if rect.width() <= 4.0 or rect.height() <= 4.0:
            return

        data, valid = self._get_cell_layout(text, self._font_size)
        w = max(1.0, float(data.get("width", 20.0)))
        h = max(1.0, float(data.get("ascent", 14.0)) + float(data.get("descent", 4.0)))

        # Auto-fit smoothly if cell is smaller than the equation
        scale = min(rect.width() / w, rect.height() / h, 1.0)
        if scale < 0.94:
            fitted_px = max(9.0, self._font_size * scale * 0.95)
            data, _ = self._get_cell_layout(text, fitted_px)
            w = max(1.0, float(data.get("width", 20.0)))
            h = max(1.0, float(data.get("ascent", 14.0)) + float(data.get("descent", 4.0)))

        selected = bool(opt.state & QStyle.StateFlag.State_Selected)
        if selected:
            hl_bg = opt.palette.color(QPalette.ColorRole.Highlight)
            # Datenburg tables use pale blue selection (#DCEEFF) with dark #0F172A text
            is_light_sel = (0.299 * hl_bg.red() + 0.587 * hl_bg.green() + 0.114 * hl_bg.blue()) > 155
            fg = QColor("#0F172A") if is_light_sel else opt.palette.color(QPalette.ColorRole.HighlightedText)
        else:
            fg = opt.palette.color(QPalette.ColorRole.Text)
        placeholder_col = QColor("#64748B") if not selected else fg

        ox = rect.center().x() - w * 0.5 if self._center_align else rect.left()
        oy = rect.center().y() - h * 0.5

        painter.save()
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)
        painter.setClipRect(QRectF(opt.rect).adjusted(2.0, 1.0, -2.0, -1.0))

        for item in data.get("items", []):
            kind = item.get("kind")
            if kind == "PlaceholderBox":
                pen = QPen(placeholder_col, 1.0, Qt.PenStyle.DashLine)
                painter.setPen(pen)
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.drawRoundedRect(
                    QRectF(ox + item["x"], oy + item["y"], item["w"], item["h"]), 2.0, 2.0
                )
            elif kind == "Rule":
                col = fg if selected else _COLOR_MAP.get(str(item.get("color") or "").lower(), fg)
                painter.fillRect(
                    QRectF(ox + item["x"], oy + item["y"], item["w"], max(1.0, item["h"])), col
                )
            elif kind == "Polyline":
                pts = item.get("points", [])
                if len(pts) >= 2:
                    col = (
                        fg
                        if selected
                        else _COLOR_MAP.get(str(item.get("color") or "").lower(), fg)
                    )
                    pen = QPen(col, max(1.05, float(item.get("stroke_width", 1.15))))
                    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
                    painter.setPen(pen)
                    painter.setBrush(Qt.BrushStyle.NoBrush)
                    path = QPainterPath(QPointF(ox + pts[0][0], oy + pts[0][1]))
                    for px, py in pts[1:]:
                        path.lineTo(ox + px, oy + py)
                    painter.drawPath(path)
            elif kind == "Glyph":
                col = fg if selected else _COLOR_MAP.get(str(item.get("color") or "").lower(), fg)
                face = item.get("face", "MathRoman")
                font = QFont("Segoe UI" if face == "Text" else self._math_font_family)
                font.setPixelSize(max(8, int(round(float(item["size"])))))
                font.setItalic(face in ("MathItalic", "Calligraphic"))
                font.setBold(face in ("MathBold", "Blackboard"))
                painter.setFont(font)
                painter.setPen(col)
                painter.drawText(
                    QPointF(ox + item["x"], oy + item["baseline_y"]),
                    str(item["text"]),
                )

        # Subtle crimson error corner triangle if formula validation failed
        if not valid:
            r = QRectF(opt.rect)
            tri = QPolygonF(
                [
                    QPointF(r.right() - 8.0, r.top() + 1.0),
                    QPointF(r.right() - 1.0, r.top() + 1.0),
                    QPointF(r.right() - 1.0, r.top() + 8.0),
                ]
            )
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(220, 38, 38))
            painter.drawPolygon(tri)

        painter.restore()

    def createEditor(self, parent, option: QStyleOptionViewItem, index: QModelIndex):  # noqa: N802
        _ = (option, index)
        if self._read_only:
            return None
        canvas = RustMathCanvas("", parent, theme=CLASSIC_TOOL_THEME, border_radius=0.0)
        canvas.set_min_canvas_height(CONTROL_HEIGHT)
        canvas.set_font_size(max(15.0, self._font_size * 1.05))
        canvas.set_math_font_family(self._math_font_family)
        if self._known_aliases:
            canvas.engine.set_known_aliases(list(self._known_aliases))

        def _commit_and_close():
            self.commitData.emit(canvas)
            self.closeEditor.emit(canvas, QStyledItemDelegate.EndEditHint.SubmitModelCache)

        canvas.applyRequested.connect(_commit_and_close)
        return canvas

    def setEditorData(self, editor: RustMathCanvas, index: QModelIndex) -> None:  # noqa: N802
        text = self._extract_text(index)
        editor.engine.set_value(text)
        editor.reset_local_undo()
        editor._rebuild_layout()
        editor.update()

    def setModelData(self, editor: RustMathCanvas, model, index: QModelIndex) -> None:  # noqa: N802
        value = editor.engine.to_latex() if self._latex_output else editor.engine.to_datenburg()
        model.setData(index, value, Qt.ItemDataRole.EditRole)

    def updateEditorGeometry(self, editor, option: QStyleOptionViewItem, index: QModelIndex) -> None:  # noqa: N802
        _ = index
        rect = option.rect
        h = max(rect.height(), CONTROL_HEIGHT)
        editor.setGeometry(rect.x(), rect.y(), max(rect.width(), 120), h)
