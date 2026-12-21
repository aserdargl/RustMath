"""Native Qt formula input powered by RustMath (PyO3).

Preserves
the exact Qt signal & method surface expected across Datenburg's Definitions,
MathSheet, Equations, and GraphCalc workflows.
"""

from __future__ import annotations

import json
from functools import lru_cache
from string import ascii_letters
from typing import Iterable

from .input_actions import choose_formula_command, edit_formula

try:
    from PyQt6.QtCore import QEvent, QPoint, QPointF, QRect, QRectF, QSize, Qt, QTimer, pyqtSignal
    from PyQt6.QtGui import (
        QColor,
        QFont,
        QFontDatabase,
        QFontMetricsF,
        QGuiApplication,
        QKeyEvent,
        QLinearGradient,
        QMouseEvent,
        QPainter,
        QPainterPath,
        QPen,
    )
    from PyQt6.QtWidgets import (
        QFrame,
        QGridLayout,
        QHBoxLayout,
        QLabel,
        QLayout,
        QListWidget,
        QListWidgetItem,
        QMenu,
        QPushButton,
        QScrollArea,
        QSizePolicy,
        QToolButton,
        QVBoxLayout,
        QWidget,
        QWidgetAction,
    )
except ImportError:
    from PySide6.QtCore import (
        QEvent,
        QPoint,
        QPointF,
        QRect,
        QRectF,
        QSize,
        Qt,
        QTimer,
        Signal as pyqtSignal,
    )
    from PySide6.QtGui import (
        QColor,
        QFont,
        QFontDatabase,
        QFontMetricsF,
        QGuiApplication,
        QKeyEvent,
        QLinearGradient,
        QMouseEvent,
        QPainter,
        QPainterPath,
        QPen,
    )
    from PySide6.QtWidgets import (
        QFrame,
        QGridLayout,
        QHBoxLayout,
        QLabel,
        QLayout,
        QListWidget,
        QListWidgetItem,
        QMenu,
        QPushButton,
        QScrollArea,
        QSizePolicy,
        QToolButton,
        QVBoxLayout,
        QWidget,
        QWidgetAction,
    )

import rustmath_py

from .theme import (
    ADD_PARAM_HEIGHT,
    ADD_PARAM_WIDTH,
    CLASSIC_TOOL_THEME,
    CONTROL_HEIGHT,
    PANEL_MARGIN,
    ROW_GAP,
    TIGHT_GAP,
    TILE_HEIGHT,
    TILE_WIDTH,
    WARM_PAPER_THEME,
    RustMathTheme,
    build_editor_qss,
    get_theme_profile,
    qcolor,
    tr_text,
)


_COLOR_MAP: dict[str, QColor] = {
    "red": QColor(239, 68, 68),
    "blue": QColor(59, 130, 246),
    "green": QColor(34, 197, 94),
    "orange": QColor(249, 115, 22),
    "purple": QColor(168, 85, 247),
    "teal": QColor(13, 148, 136),
    "cyan": QColor(20, 184, 166),
    "gold": QColor(217, 119, 6),
    "gray": QColor(120, 130, 145),
}

@lru_cache(maxsize=1)
def _register_stix() -> bool:
    load = getattr(rustmath_py.MathEditor, "bundled_math_font", None)
    data = load() if load else None
    return bool(data) and QFontDatabase.addApplicationFontFromData(bytes(data)) >= 0


_FONT_PROFILES: dict[str, str] = {
    "default": "Cambria Math",
    "cambria": "Cambria Math",
    "stix": "STIX Two Math",
    "latin_modern": "Latin Modern Math",
    "serif": "Georgia",
    "sans": "Segoe UI",
}

FORMULA_CANVAS_COLORS = {
    "foreground": "#292524",
    "focusBorder": "#b45309",
    "selection": "#bfdbfe",
    "caret": "#2563eb",
    "placeholder": "#64748b",
}


_MINI_LAYOUT_CACHE: dict[tuple[str, int], dict] = {}


def _italic_letter_family(family: str) -> str:
    return "Cambria" if family == "Cambria Math" else family


@lru_cache(maxsize=16)
def _italic_letter_ink_bounds(family: str) -> dict[str, tuple[float, float]]:
    font = QFont(_italic_letter_family(family))
    sample_size = 128
    font.setPixelSize(sample_size)
    font.setItalic(True)
    metrics = QFontMetricsF(font)
    bounds = {}
    for letter in ascii_letters:
        rect = metrics.tightBoundingRect(letter)
        if rect.width() > 0:
            bounds[letter] = (rect.left() / sample_size, rect.right() / sample_size)
    return bounds


def _get_mini_layout(latex: str, font_px: float) -> dict:
    key = (latex, int(round(font_px * 2)))
    cached = _MINI_LAYOUT_CACHE.get(key)
    if cached is not None:
        return cached
    ed = rustmath_py.MathEditor(latex)
    data = json.loads(ed.layout_json(float(font_px), False))
    if len(_MINI_LAYOUT_CACHE) > 256:
        _MINI_LAYOUT_CACHE.clear()
    _MINI_LAYOUT_CACHE[key] = data
    return data


def _paint_math_outline(painter, commands, ox, oy, color):
    if not commands:
        return False
    path = QPainterPath()
    path.setFillRule(Qt.FillRule.WindingFill)
    for operation, x1, y1, x2, y2, x3, y3 in commands:
        if operation == 0:
            path.moveTo(ox + x1, oy + y1)
        elif operation == 1:
            path.lineTo(ox + x1, oy + y1)
        elif operation == 2:
            path.quadTo(ox + x1, oy + y1, ox + x2, oy + y2)
        elif operation == 3:
            path.cubicTo(ox + x1, oy + y1, ox + x2, oy + y2, ox + x3, oy + y3)
        elif operation == 4:
            path.closeSubpath()
    painter.fillPath(path, color)
    return True


def _paint_mini_latex(
    painter: QPainter,
    bounds: QRectF,
    latex: str,
    base_size: float,
    fg: QColor,
    placeholder_col: QColor,
    font_family: str = "Cambria Math",
) -> None:
    """Paint a crisp, auto-fitted 2D miniature equation inside `bounds`."""
    data = _get_mini_layout(latex, base_size)
    w = max(1.0, float(data.get("width", 16.0)))
    h = max(1.0, float(data.get("ascent", 12.0)) + float(data.get("descent", 4.0)))
    scale = min(bounds.width() / w, bounds.height() / h, 1.0)
    if scale < 0.96:
        data = _get_mini_layout(latex, max(8.0, base_size * scale * 0.94))
        w = max(1.0, float(data.get("width", 16.0)))
        h = max(1.0, float(data.get("ascent", 12.0)) + float(data.get("descent", 4.0)))

    ox = bounds.center().x() - w * 0.5
    oy = bounds.center().y() - h * 0.5

    painter.save()
    painter.setClipRect(bounds)
    for item in data.get("items", []):
        kind = item.get("kind")
        if kind == "PlaceholderBox":
            pen = QPen(placeholder_col, 1.0)
            painter.setPen(pen)
            fill = QColor(placeholder_col)
            fill.setAlpha(32)
            painter.setBrush(fill)
            painter.drawRoundedRect(
                QRectF(ox + item["x"], oy + item["y"], item["w"], item["h"]), 2.0, 2.0
            )
        elif kind == "Rule":
            painter.fillRect(
                QRectF(ox + item["x"], oy + item["y"], item["w"], max(1.0, item["h"])), fg
            )
        elif kind == "Polyline":
            if item.get("outline"):
                _paint_math_outline(painter, item["outline"], ox, oy, fg)
                continue
            pts = item.get("points", [])
            if len(pts) >= 2:
                pen = QPen(fg, max(1.1, float(item.get("stroke_width", 1.2))))
                pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
                painter.setPen(pen)
                painter.setBrush(Qt.BrushStyle.NoBrush)
                path = QPainterPath(QPointF(ox + pts[0][0], oy + pts[0][1]))
                for px, py in pts[1:]:
                    path.lineTo(ox + px, oy + py)
                painter.drawPath(path)
        elif kind == "Glyph":
            face = item.get("face", "MathRoman")
            font = QFont("Segoe UI" if face == "Text" else font_family)
            font.setPixelSize(max(8, int(round(float(item["size"])))))
            font.setItalic(face in ("MathItalic", "Calligraphic"))
            font.setBold(face in ("MathBold", "Blackboard"))
            painter.setFont(font)
            painter.setPen(fg)
            painter.drawText(
                QPointF(ox + item["x"], oy + item["baseline_y"]),
                str(item["text"]),
            )
    painter.restore()


def _prepare_preview_latex(raw_cmd: str, fallback_label: str = "") -> tuple[str, bool]:
    """Convert Datenburg `#@` & `#?` template placeholders into clean 2D preview math.

    Returns `(text, is_latex)`. Non-LaTeX helper expressions (e.g. `math_solve(...)`) return
    `(fallback_label, False)` so they render cleanly as crisp text instead of garbled math.
    """
    cmd = str(raw_cmd or "").strip()
    lbl = str(fallback_label or "").strip()
    if not cmd:
        return (lbl, False)
    if "math_" in cmd or ("(" in cmd and "\\" not in cmd and len(cmd) > 10 and "_" in cmd):
        return (lbl or cmd, False)
    preview = (
        cmd.replace("#@", "x")
        .replace("#?", "n")
        .replace("\\placeholder{}", "\\square")
        .replace("\\frac{", "\\dfrac{")
    )
    return (preview, True)


def _prepare_insert_latex(raw_cmd: str) -> str:
    """Convert Datenburg `#@` & `#?` placeholders into editable RustMath `\\square` slots."""
    cmd = str(raw_cmd or "").strip()
    return cmd.replace("#@", "\\square").replace("#?", "\\square").replace("\\placeholder{}", "\\square")


def _paint_tactile_button_bg(
    painter: QPainter,
    rect: QRectF,
    *,
    hovered: bool,
    down: bool,
    radius: float = 2.0,
    theme: RustMathTheme = WARM_PAPER_THEME,
) -> QColor:
    """Paint Datenburg tactile vertical gradient keycap (`sheet_input.css` / `styles.css`)."""
    grad = QLinearGradient(rect.topLeft(), rect.bottomLeft())
    if down:
        grad.setColorAt(0.0, qcolor(theme.button_active_bg))
        grad.setColorAt(1.0, qcolor(theme.button_active_bg))
        border = qcolor(theme.button_hover_border)
        fg = qcolor(theme.button_text)
    elif hovered:
        grad.setColorAt(0.0, qcolor(theme.button_hover_top))
        grad.setColorAt(1.0, qcolor(theme.button_hover_bottom))
        border = qcolor(theme.button_hover_border)
        fg = qcolor(theme.button_text)
    else:
        grad.setColorAt(0.0, qcolor(theme.button_top))
        grad.setColorAt(1.0, qcolor(theme.button_bottom))
        border = qcolor(theme.button_border)
        fg = qcolor(theme.button_text)

    painter.setBrush(grad)
    painter.setPen(QPen(border, 1.0))
    painter.drawRoundedRect(rect, radius, radius)
    return fg


class _FlowLayout(QLayout):
    """Responsive flow layout for 60x40px Definitions Math Tools tile grids."""

    def __init__(self, parent=None, spacing: int = 5):
        super().__init__(parent)
        self._items: list = []
        self._spacing = spacing
        self.setContentsMargins(0, 2, 0, 2)

    def addItem(self, item) -> None:  # noqa: N802
        self._items.append(item)

    def count(self) -> int:
        return len(self._items)

    def itemAt(self, index: int):  # noqa: N802
        if 0 <= index < len(self._items):
            return self._items[index]
        return None

    def takeAt(self, index: int):  # noqa: N802
        if 0 <= index < len(self._items):
            return self._items.pop(index)
        return None

    def expandingDirections(self):  # noqa: N802
        return Qt.Orientation(0)

    def hasHeightForWidth(self) -> bool:  # noqa: N802
        return True

    def heightForWidth(self, width: int) -> int:  # noqa: N802
        return self._do_layout(QRect(0, 0, max(width, 64), 0), test_only=True)

    def setGeometry(self, rect: QRect) -> None:  # noqa: N802
        super().setGeometry(rect)
        self._do_layout(rect, test_only=False)

    def sizeHint(self) -> QSize:  # noqa: N802
        return self.minimumSize()

    def minimumSize(self) -> QSize:  # noqa: N802
        size = QSize()
        for item in self._items:
            size = size.expandedTo(item.minimumSize())
        m = self.contentsMargins()
        size += QSize(m.left() + m.right(), m.top() + m.bottom())
        return size

    def _do_layout(self, rect: QRect, test_only: bool) -> int:
        m = self.contentsMargins()
        eff = rect.adjusted(m.left(), m.top(), -m.right(), -m.bottom())
        x = eff.x()
        y = eff.y()
        line_h = 0
        sp = self._spacing
        for item in self._items:
            sz = item.sizeHint()
            next_x = x + sz.width() + sp
            if next_x - sp > eff.right() + 1 and line_h > 0:
                x = eff.x()
                y = y + line_h + sp
                next_x = x + sz.width() + sp
                line_h = 0
            if not test_only:
                item.setGeometry(QRect(QPoint(x, y), sz))
            x = next_x
            line_h = max(line_h, sz.height())
        return y + line_h - rect.y() + m.bottom()


class _CollapsibleMathHeader(QPushButton):
    """Datenburg category divider header: `[Category] ───────────── [v/>]` (16 px outline chevron, weight 400)."""

    def __init__(self, title: str, expanded: bool = True, theme: RustMathTheme = WARM_PAPER_THEME, parent=None):
        super().__init__("", parent)
        self._title = title
        self._expanded = expanded
        self._theme = theme
        self._hovered = False
        self.setFixedHeight(20)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def set_expanded(self, expanded: bool) -> None:
        self._expanded = bool(expanded)
        self.update()

    def set_theme(self, theme: RustMathTheme) -> None:
        self._theme = theme
        self.update()

    def enterEvent(self, event) -> None:  # noqa: N802
        self._hovered = True
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self._hovered = False
        self.update()
        super().leaveEvent(event)

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        font = QFont("Segoe UI")
        font.setPixelSize(11)
        font.setWeight(QFont.Weight.Normal)
        p.setFont(font)
        fm = QFontMetricsF(font)
        title_w = fm.horizontalAdvance(self._title)
        mid_y = self.height() * 0.5

        text_col = qcolor(self._theme.category_hover_text if self._hovered else self._theme.category_text)
        p.setPen(text_col)
        p.drawText(
            QRectF(0.0, 0.0, title_w + 4.0, self.height()),
            Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
            self._title,
        )

        line_x0 = title_w + 5.0
        line_x1 = self.width() - 20.0
        if line_x1 > line_x0 + 5.0:
            p.setPen(QPen(qcolor(self._theme.divider_color), 1.0))
            p.drawLine(QPointF(line_x0, mid_y), QPointF(line_x1, mid_y))

        # 16 px outline chevron matching Datenburg `shell/disclosure_chevron.py`
        cx = self.width() - 8.0
        cy = mid_y
        chev_pen = QPen(qcolor(self._theme.chevron_color), 1.4)
        chev_pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        chev_pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(chev_pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        path = QPainterPath()
        if self._expanded:
            path.moveTo(cx - 4.0, cy - 2.0)
            path.lineTo(cx, cy + 2.5)
            path.lineTo(cx + 4.0, cy - 2.0)
        else:
            path.moveTo(cx - 2.0, cy - 4.0)
            path.lineTo(cx + 2.5, cy)
            path.lineTo(cx - 2.0, cy + 4.0)
        p.drawPath(path)


class _MathTileButton(QPushButton):
    """Datenburg tactile 60x40px gradient button painting a real 2D miniature equation."""

    def __init__(
        self,
        preview_latex: str,
        tooltip: str = "",
        size: tuple[int, int] = (TILE_WIDTH, TILE_HEIGHT),
        math_px: float = 13.5,
        is_latex: bool = True,
        theme: RustMathTheme = WARM_PAPER_THEME,
        parent=None,
    ):
        super().__init__("", parent)
        self._preview_latex = preview_latex
        self._math_px = math_px
        self._is_latex = is_latex
        self._theme = theme
        self._hovered = False
        self.setToolTip(tooltip)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setFixedSize(size[0], size[1])
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def enterEvent(self, event) -> None:  # noqa: N802
        self._hovered = True
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self._hovered = False
        self.update()
        super().leaveEvent(event)

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        rect = QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0)
        fg = _paint_tactile_button_bg(
            p,
            rect,
            hovered=self._hovered,
            down=self.isDown(),
            radius=float(self._theme.button_radius),
            theme=self._theme,
        )

        inner = rect.adjusted(4.0, 2.0, -4.0, -2.0)
        if self._is_latex:
            _paint_mini_latex(
                p,
                inner,
                self._preview_latex,
                self._math_px,
                fg,
                qcolor(self._theme.canvas_focus_border),
            )
        else:
            font = QFont("Segoe UI")
            font.setPixelSize(11)
            font.setWeight(QFont.Weight.Normal)
            p.setFont(font)
            p.setPen(fg)
            p.drawText(inner, Qt.AlignmentFlag.AlignCenter, self._preview_latex)


class _CollapsibleMathSection(QWidget):
    """Collapsible accordion section inside the Datenburg Math Tools panel."""

    def __init__(self, title: str, expanded: bool = True, theme: RustMathTheme = WARM_PAPER_THEME, parent=None):
        super().__init__(parent)
        self._expanded = expanded
        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, ROW_GAP)
        root.setSpacing(ROW_GAP)

        self._header = _CollapsibleMathHeader(title, expanded, theme=theme, parent=self)
        self._header.clicked.connect(self._toggle)
        root.addWidget(self._header)

        self._body = QWidget(self)
        self._flow = _FlowLayout(self._body, spacing=ROW_GAP)
        self._body.setVisible(expanded)
        root.addWidget(self._body)

    def add_tile(self, widget: QWidget) -> None:
        self._flow.addWidget(widget)

    def _toggle(self) -> None:
        self._expanded = not self._expanded
        self._header.set_expanded(self._expanded)
        self._body.setVisible(self._expanded)


class _PiecewiseGalleryCard(QPushButton):
    """Visual 2D gallery card for a piecewise / Heaviside template."""

    def __init__(self, title: str, subtitle: str, preview_latex: str, theme: RustMathTheme = CLASSIC_TOOL_THEME, parent=None):
        super().__init__("", parent)
        self._title = title
        self._subtitle = subtitle
        self._preview_latex = preview_latex
        self._theme = theme
        self._hovered = False
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setFixedSize(165, 85)
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def enterEvent(self, event) -> None:  # noqa: N802
        self._hovered = True
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self._hovered = False
        self.update()
        super().leaveEvent(event)

    def paintEvent(self, _event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        rect = QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0)
        fg = _paint_tactile_button_bg(
            p, rect, hovered=self._hovered, down=self.isDown(), radius=2.0, theme=self._theme
        )

        footer_h = 20.0
        preview_rect = QRectF(rect.left() + 5.0, rect.top() + 3.0, rect.width() - 10.0, rect.height() - footer_h - 5.0)
        _paint_mini_latex(p, preview_rect, self._preview_latex, 13.0, fg, qcolor(self._theme.canvas_focus_border))

        div_y = rect.bottom() - footer_h
        p.setPen(QPen(qcolor(self._theme.divider_color), 1.0))
        p.drawLine(QPointF(rect.left() + 5.0, div_y), QPointF(rect.right() - 5.0, div_y))

        title_font = QFont("Segoe UI")
        title_font.setPixelSize(11)
        title_font.setWeight(QFont.Weight.Normal)
        p.setFont(title_font)
        p.setPen(qcolor(self._theme.canvas_focus_border) if self._hovered else fg)
        p.drawText(
            QRectF(rect.left() + 5.0, div_y, rect.width() - 50.0, footer_h),
            Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
            self._title,
        )

        sub_font = QFont("Segoe UI")
        sub_font.setPixelSize(10)
        sub_font.setWeight(QFont.Weight.Normal)
        p.setFont(sub_font)
        p.setPen(qcolor(self._theme.canvas_secondary))
        p.drawText(
            QRectF(rect.right() - 45.0, div_y, 40.0, footer_h),
            Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight,
            self._subtitle,
        )


class _PiecewiseGalleryMenu(QWidget):
    """2-column visual gallery popup for Piecewise / Heaviside equations (pure math notation)."""

    templateChosen = pyqtSignal(str)
    addBranchRequested = pyqtSignal()
    removeBranchRequested = pyqtSignal()

    def __init__(self, theme: RustMathTheme = CLASSIC_TOOL_THEME, lang: str = "en", parent=None):
        super().__init__(parent)
        root = QVBoxLayout(self)
        root.setContentsMargins(PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN)
        root.setSpacing(ROW_GAP)

        hdr = QLabel(tr_text("piecewise", lang), self)
        hdr.setStyleSheet("font-weight: 400; font-size: 11px; color: #111827;")
        root.addWidget(hdr)

        grid = QGridLayout()
        grid.setSpacing(ROW_GAP)
        cards = [
            ("Heaviside H(x)", "2", r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}"),
            ("Piecewise f(x)", "2", r"f(x) = \begin{cases} \square, & x < 0 \\ \square, & x \geq 0 \end{cases}"),
            ("Piecewise f(x)", "3", r"f(x) = \begin{cases} 0, & x < 0 \\ x, & 0 \leq x < 2 \\ 2, & x \geq 2 \end{cases}"),
            ("Piecewise f(x)", "4", r"f(x) = \begin{cases} \square, & x < 0 \\ \square, & 0 \leq x < 1 \\ \square, & 1 \leq x < 2 \\ \square, & x \geq 2 \end{cases}"),
            ("Piecewise f(x)", "5", r"f(x) = \begin{cases} \square, & \square \\ \square, & \square \\ \square, & \square \\ \square, & \square \\ \square, & \square \end{cases}"),
            ("Sign sgn(x)", "3", r"\operatorname{sgn}(x) = \begin{cases} -1, & x < 0 \\ 0, & x = 0 \\ 1, & x > 0 \end{cases}"),
        ]
        for idx, (title, badge, tpl) in enumerate(cards):
            card = _PiecewiseGalleryCard(title, badge, tpl, theme=theme, parent=self)
            card.clicked.connect(lambda _c=False, t=tpl: self.templateChosen.emit(t))
            grid.addWidget(card, idx // 2, idx % 2)
        root.addLayout(grid)

        actions = QHBoxLayout()
        actions.setSpacing(ROW_GAP)
        add_btn = QPushButton(tr_text("add_row", lang), self)
        add_btn.setFixedHeight(CONTROL_HEIGHT)
        add_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        add_btn.clicked.connect(self.addBranchRequested.emit)
        rem_btn = QPushButton(tr_text("remove_row", lang), self)
        rem_btn.setFixedHeight(CONTROL_HEIGHT)
        rem_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        rem_btn.clicked.connect(self.removeBranchRequested.emit)
        actions.addWidget(add_btn)
        actions.addWidget(rem_btn)
        root.addLayout(actions)


_EDITOR_TOOLBAR_QSS = build_editor_qss(WARM_PAPER_THEME)


_DEFAULT_DEFINITIONS_CATALOG: list = [
    [
        "Calculus",
        [
            ["∫", r"\int #@\,\mathrm{d}x", "Indefinite integral"],
            ["∫ₐᵇ", r"\int_{#?}^{#?} #@\,\mathrm{d}x", "Definite integral"],
            ["d/dx", r"\frac{\mathrm{d}}{\mathrm{d}x}\left(#@\right)", "Derivative"],
            ["∂/∂x", r"\frac{\partial}{\partial x}\left(#@\right)", "Partial derivative"],
            ["lim", r"\lim_{x \to 0} #@", "Limit"],
            ["Σ", r"\sum_{i=1}^{n} #@", "Summation"],
            ["Π", r"\prod_{i=1}^{n} #@", "Product"],
            ["∞", r"\infty", "Infinity"],
        ],
    ],
    [
        "Algebra",
        [
            ["a/b", r"\frac{#@}{#?}", "Fraction"],
            ["√", r"\sqrt{#@}", "Square root"],
            ["ⁿ√", r"\sqrt[#?]{#@}", "n-th root"],
            ["xⁿ", r"#@^{#?}", "Exponent"],
            ["xₙ", r"#@_{#?}", "Subscript"],
            ["|x|", r"\left|#@\right|", "Absolute value"],
            ["±", r"\pm", "Plus-minus"],
        ],
    ],
    [
        "Functions",
        [
            ["sin", r"\sin\left(#@\right)", "Sine"],
            ["cos", r"\cos\left(#@\right)", "Cosine"],
            ["tan", r"\tan\left(#@\right)", "Tangent"],
            ["ln", r"\ln\left(#@\right)", "Natural logarithm"],
            ["log", r"\log_{#?}\left(#@\right)", "Logarithm"],
            ["exp", r"\exp\left(#@\right)", "Exponential"],
            ["eˣ", r"e^{#@}", "e to the x"],
        ],
    ],
    [
        "Brackets, Matrices & Piecewise",
        [
            ["(x)", r"\left(#@\right)", "Parentheses"],
            ["[x]", r"\left[#@\right]", "Brackets"],
            ["2×2", r"\begin{pmatrix}#@ & #? \\ #? & #?\end{pmatrix}", "2×2 Matrix"],
            ["H(x)", r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}", "Heaviside H(x)"],
            ["f(x)", r"f(x) = \begin{cases} 0, & x < 0 \\ x, & 0 \leq x < 2 \\ 2, & x \geq 2 \end{cases}", "3-branch piecewise"],
        ],
    ],
    [
        "Symbols",
        [
            ["π", r"\pi", "Pi"],
            ["α", r"\alpha", "Alpha"],
            ["β", r"\beta", "Beta"],
            ["θ", r"\theta", "Theta"],
            ["λ", r"\lambda", "Lambda"],
            ["σ", r"\sigma", "Sigma"],
            ["≤", r"\leq", "Less than or equal"],
            ["≥", r"\geq", "Greater than or equal"],
            ["≠", r"\neq", "Not equal"],
        ],
    ],
]


class _MatrixGridMenu(QWidget):
    """Word-style interactive 5x5 matrix dimension selector."""

    matrixChosen = pyqtSignal(str, int, int)

    def __init__(self, lang: str = "en", parent=None):
        super().__init__(parent)
        self._lang = lang
        self._kind = "pmatrix"
        self._hover = (0, 0)
        root = QVBoxLayout(self)
        root.setContentsMargins(PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN)
        root.setSpacing(ROW_GAP)

        kind_row = QHBoxLayout()
        kind_row.setSpacing(TIGHT_GAP)
        self._kind_buttons: list[tuple[str, QPushButton]] = []
        for kind, label in (
            ("pmatrix", "( )"),
            ("bmatrix", "[ ]"),
            ("vmatrix", "| |"),
            ("Bmatrix", "{ }"),
            ("matrix", "Plain"),
        ):
            btn = QPushButton(label, self)
            btn.setCheckable(True)
            btn.setChecked(kind == self._kind)
            btn.setFixedHeight(CONTROL_HEIGHT)
            btn.clicked.connect(lambda _c, k=kind: self._select_kind(k))
            kind_row.addWidget(btn)
            self._kind_buttons.append((kind, btn))
        root.addLayout(kind_row)

        self._status = QLabel(tr_text("select_matrix_size", lang), self)
        self._status.setStyleSheet("color:#334155; font-size:11px; font-weight:400;")
        root.addWidget(self._status)

        grid = QGridLayout()
        grid.setSpacing(TIGHT_GAP)
        self._cells: list[list[QPushButton]] = []
        for r in range(5):
            row_btns: list[QPushButton] = []
            for c in range(5):
                b = QPushButton("", self)
                b.setFixedSize(20, 20)
                b.setMouseTracking(True)
                b.installEventFilter(self)
                b.setProperty("rc", (r + 1, c + 1))
                b.clicked.connect(
                    lambda _c, rr=r + 1, cc=c + 1: self.matrixChosen.emit(self._kind, rr, cc)
                )
                grid.addWidget(b, r, c)
                row_btns.append(b)
            self._cells.append(row_btns)
        root.addLayout(grid)

    def _select_kind(self, kind: str) -> None:
        self._kind = kind
        for k, btn in self._kind_buttons:
            btn.setChecked(k == kind)

    def eventFilter(self, obj, event):  # noqa: N802
        if event.type() == event.Type.Enter:
            rc = obj.property("rc")
            if rc:
                self._highlight(rc[0], rc[1])
        return super().eventFilter(obj, event)

    def _highlight(self, rows: int, cols: int) -> None:
        self._hover = (rows, cols)
        self._status.setText(f"{rows} × {cols}")
        for r in range(5):
            for c in range(5):
                active = r < rows and c < cols
                self._cells[r][c].setStyleSheet(
                    "background:#2563EB; border:1px solid #1D4ED8; border-radius:2px;"
                    if active
                    else "background:#F1F5F9; border:1px solid #CBD5E1; border-radius:2px;"
                )


_CANVAS_MOVEMENT = {
    Qt.Key.Key_Left: "left", Qt.Key.Key_Right: "right", Qt.Key.Key_Up: "up", Qt.Key.Key_Down: "down",
    Qt.Key.Key_Home: "home", Qt.Key.Key_End: "end", Qt.Key.Key_Tab: "tab", Qt.Key.Key_Backtab: "tab",
}
_CANVAS_EDITS = {
    Qt.Key.Key_Backspace: "backspace", Qt.Key.Key_Delete: "delete", Qt.Key.Key_Escape: "escape",
    Qt.Key.Key_Return: "enter", Qt.Key.Key_Enter: "enter",
}


class RustMathCanvas(QWidget):
    """High-DPI native QPainter mathematical editing canvas backed by `rustmath_py.MathEditor`."""

    changed = pyqtSignal()
    committed = pyqtSignal()
    applyRequested = pyqtSignal()
    undoRequested = pyqtSignal()
    focused = pyqtSignal()
    blurred = pyqtSignal()

    def __init__(
        self,
        initial: str = "",
        parent=None,
        *,
        theme: RustMathTheme = CLASSIC_TOOL_THEME,
        border_radius: float = 0.0,
        lang: str = "en",
    ):
        super().__init__(parent)
        self.engine = rustmath_py.MathEditor(initial)
        self._theme = theme
        self._border_radius = float(border_radius)
        self._lang = str(lang or "en")
        self._font_size = 24.0
        self._math_font_family = "Cambria Math"
        if hasattr(self.engine, "select_math_family"):
            if not self.engine.select_math_family("Cambria Math") and _register_stix():
                self.engine.select_math_family("STIX Two Math")
                self._math_font_family = "STIX Two Math"
        self.smart_superscript = False
        self._manual_script = False
        self._placeholder = tr_text("enter_equation", self._lang)
        self._inline_label = ""
        self._read_only = False
        self._dark_mode = False
        self._frame_visible = True
        self._doc_undo_available = False
        self._local_undo_depth = 0
        self._min_canvas_height = 45
        self._caret_on = True
        self._origin = QPointF(10.0, 10.0)
        self._layout_cache: dict = {}
        self._native_surface = None
        self._native_frame = None

        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setCursor(Qt.CursorShape.IBeamCursor)
        self.setMinimumHeight(self._min_canvas_height)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.MinimumExpanding)

        self._blink = QTimer(self)
        self._blink.setInterval(520)
        self._blink.timeout.connect(self._toggle_caret)

        # Floating command autocomplete popup (scoped objectName)
        self._popup = QListWidget(self)
        self._popup.setObjectName("RustMathCompletionPopup")
        self._popup.setWindowFlags(Qt.WindowType.ToolTip | Qt.WindowType.FramelessWindowHint)
        self._popup.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._popup.setFixedWidth(280)
        self._popup.setMaximumHeight(200)
        self._popup.itemClicked.connect(self._on_popup_clicked)
        self._popup.hide()

        self._rebuild_layout()

    def use_native_renderer(self, create_surface) -> None:
        """Give the host the viewport while retaining focus and RustMath edit state."""
        if self._native_surface is not None:
            return
        surface = self._native_surface = create_surface(self)
        surface.setObjectName("RustMathNativeCanvasSurface")
        surface.setProperty("rustmathCanvasTheme", FORMULA_CANVAS_COLORS)
        surface.setProperty("rustmathCanvasNamedColors", {key: ink.name() for key, ink in _COLOR_MAP.items()})
        surface.setProperty("rustmathCanvasLayout", self._layout_cache)
        surface.setGeometry(self.rect())
        self._publish_native_frame()
        surface.show()

    def _publish_native_frame(self) -> None:
        left = 14.0
        if self._inline_label:
            font = QFont("Segoe UI")
            font.setPixelSize(12)
            font.setWeight(QFont.Weight.Normal)
            left += QFontMetricsF(font).horizontalAdvance(self._inline_label) + 10.0
        total = float(self._layout_cache.get("ascent", 22.0)) + float(self._layout_cache.get("descent", 8.0))
        self._origin = QPointF(left, max(8.0, (self.height() - total) * 0.5))
        focused = self.hasFocus()
        in_command = self.engine.is_in_command_mode()
        frame = {
            "origin": self._origin, "dark": self._dark_mode, "focused": focused, "frame": self._frame_visible,
            "family": self._math_font_family, "italicFamily": _italic_letter_family(self._math_font_family),
            "label": self._inline_label,
            "placeholder": self._placeholder if self.engine.is_empty() and not in_command else "",
            "caret": focused and not self._read_only and self._caret_on and not in_command,
        }
        if focused and in_command:
            frame["command"] = self.engine.command_buffer() or ""
        if frame != self._native_frame:
            self._native_frame = frame
            self._native_surface.setProperty("rustmathCanvasState", frame)

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        if self._native_surface is not None:
            self._native_surface.setGeometry(self.rect())

    def set_theme(self, theme: RustMathTheme) -> None:
        self._theme = theme
        self.update()

    def set_border_radius(self, radius: float) -> None:
        self._border_radius = max(0.0, float(radius))
        self.update()

    def set_language(self, lang: str) -> None:
        self._lang = str(lang or "en")

    def set_font_size(self, px: float) -> None:
        self._font_size = max(13.0, min(56.0, float(px)))
        self._rebuild_layout()
        self.update()

    def set_math_font_family(self, family: str) -> None:
        family = family or "Cambria Math"
        if family != self._math_font_family:
            if family == "STIX Two Math":
                _register_stix()
            if hasattr(self.engine, "select_math_family"):
                self.engine.select_math_family(family)
            self._math_font_family = family
            self._rebuild_layout()
            self.update()

    def set_placeholder(self, text: str) -> None:
        self._placeholder = str(text or "")
        self.update()

    def set_inline_label(self, text: str) -> None:
        self._inline_label = str(text or "")
        self.update()

    def set_read_only(self, read_only: bool) -> None:
        self._read_only = bool(read_only)
        self.setCursor(
            Qt.CursorShape.ArrowCursor if self._read_only else Qt.CursorShape.IBeamCursor
        )
        self.update()

    def set_dark_mode(self, dark: bool) -> None:
        self._dark_mode = bool(dark)
        self.update()

    def set_frame_visible(self, visible: bool) -> None:
        """Let an embedded worksheet row supply the canvas background."""
        self._frame_visible = bool(visible)
        self.update()

    def set_document_undo_available(self, available: bool) -> None:
        self._doc_undo_available = bool(available)

    @property
    def has_local_undo(self) -> bool:
        return self._local_undo_depth > 0

    def reset_local_undo(self) -> None:
        self._local_undo_depth = 0
        if hasattr(self.engine, "clear_history"):
            self.engine.clear_history()

    def trigger_undo(self) -> bool:
        """Undo inside the active formula first; fall back to document-level `undoRequested`."""
        if self._read_only:
            return False
        if edit_formula(self.engine, "undo"):
            self._local_undo_depth = max(0, self._local_undo_depth - 1)
            self._after_edit(count_undo=False)
            return True
        self._local_undo_depth = 0
        if self._doc_undo_available:
            self.undoRequested.emit()
            return True
        return False

    def _toggle_caret(self) -> None:
        self._caret_on = not self._caret_on
        self.update()

    def _reset_caret_blink(self) -> None:
        self._caret_on = True
        if self.hasFocus() and not self._read_only:
            self._blink.start()

    def set_min_canvas_height(self, px: int) -> None:
        self._min_canvas_height = max(44, int(px))
        self._rebuild_layout()
        self.update()

    def _rebuild_layout(self) -> None:
        raw = self.engine.layout_json(
            self._font_size,
            self.hasFocus() and not self._read_only,
            _italic_letter_ink_bounds(self._math_font_family),
        )
        self._layout_cache = json.loads(raw)
        if self._native_surface is not None:
            self._native_surface.setProperty("rustmathCanvasLayout", self._layout_cache)
        h = float(self._layout_cache.get("ascent", 22.0)) + float(
            self._layout_cache.get("descent", 8.0)
        )
        desired_h = max(self._min_canvas_height, int(h + 24))
        if desired_h != self.minimumHeight():
            self.setMinimumHeight(desired_h)
            self.updateGeometry()
        self._update_autocomplete_popup()

    def sizeHint(self) -> QSize:  # noqa: N802
        w = max(240, int(float(self._layout_cache.get("width", 200.0)) + 48))
        h = max(
            48,
            int(
                float(self._layout_cache.get("ascent", 22.0))
                + float(self._layout_cache.get("descent", 8.0))
                + 26
            ),
        )
        return QSize(w, h)

    def _update_autocomplete_popup(self) -> None:
        if not self.hasFocus() or self._read_only or not self.engine.is_in_command_mode():
            self._popup.hide()
            return
        suggestions = json.loads(self.engine.command_suggestions_json(8))
        self._popup.clear()
        if not suggestions:
            self._popup.hide()
            return
        sel_idx = self.engine.command_selected_index()
        for idx, item in enumerate(suggestions):
            label = f"{item['display']}   \\{item['name']}   — {item['description']}"
            li = QListWidgetItem(label)
            li.setData(Qt.ItemDataRole.UserRole, item)
            self._popup.addItem(li)
            if idx == sel_idx:
                self._popup.setCurrentRow(idx)
        caret = self._layout_cache.get("caret_pos")
        if caret:
            local_pt = QPointF(self._origin.x() + caret[0], self._origin.y() + caret[2] + 6.0)
        else:
            local_pt = QPointF(self._origin.x(), self.height())
        self._popup.move(self.mapToGlobal(local_pt.toPoint()))
        self._popup.show()

    def _on_popup_clicked(self, item: QListWidgetItem) -> None:
        data = item.data(Qt.ItemDataRole.UserRole)
        if not isinstance(data, dict):
            return
        choose_formula_command(self.engine, data)
        self._after_edit()

    def _after_edit(self, emit_change: bool = True, count_undo: bool = True) -> None:
        if emit_change and count_undo:
            self._local_undo_depth += 1
        self._reset_caret_blink()
        self._rebuild_layout()
        self.update()
        if emit_change:
            self.changed.emit()

    def setLatex(self, source: str, *, notify: bool = False) -> None:  # noqa: N802
        self.engine.set_latex(source)
        self._after_edit(emit_change=notify)

    def focusInEvent(self, event) -> None:  # noqa: N802
        super().focusInEvent(event)
        self._caret_on = True
        if not self._read_only:
            self._blink.start()
        self._rebuild_layout()
        self.update()
        self.focused.emit()

    def focusOutEvent(self, event) -> None:  # noqa: N802
        super().focusOutEvent(event)
        self._blink.stop()
        self._popup.hide()
        self._rebuild_layout()
        self.update()
        self.blurred.emit()
        self.committed.emit()

    def mousePressEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            self.setFocus(Qt.FocusReason.MouseFocusReason)
            pos = event.position()
            lx = float(pos.x() - self._origin.x())
            ly = float(pos.y() - self._origin.y())
            extend = bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
            self.engine.hit_test(lx, ly, extend)
            self._after_edit(emit_change=False)
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:  # noqa: N802
        if event.buttons() & Qt.MouseButton.LeftButton:
            pos = event.position()
            lx = float(pos.x() - self._origin.x())
            ly = float(pos.y() - self._origin.y())
            self.engine.hit_test(lx, ly, True)
            self._after_edit(emit_change=False)
        super().mouseMoveEvent(event)

    def event(self, event):
        if (event.type() == QEvent.Type.KeyPress and self.isEnabled() and not self._read_only
                and event.key() in (Qt.Key.Key_Tab, Qt.Key.Key_Backtab)
                and not event.modifiers() & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.AltModifier)):
            self.keyPressEvent(event)
            return True
        return super().event(event)

    def insertPlainText(self, text: str) -> None:  # noqa: N802
        if not self._read_only and text:
            self._after_edit(emit_change=edit_formula(self.engine, "paste", text=text))

    def keyPressEvent(self, event: QKeyEvent) -> None:  # noqa: N802
        key = event.key()
        mods = event.modifiers()
        ctrl = bool(mods & Qt.KeyboardModifier.ControlModifier)
        shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)

        if ctrl:
            if key == Qt.Key.Key_C:
                QGuiApplication.clipboard().setText(self.engine.copy_latex())
                return
            if key == Qt.Key.Key_A:
                edit_formula(self.engine, "select_all")
                self._after_edit(emit_change=False)
                return
            if self._read_only:
                return
            if key == Qt.Key.Key_X:
                QGuiApplication.clipboard().setText(self.engine.cut_latex())
                self._after_edit()
                return
            if key == Qt.Key.Key_V:
                self.insertPlainText(QGuiApplication.clipboard().text() or "")
                return
            if key == Qt.Key.Key_Z and shift:
                if edit_formula(self.engine, "redo"):
                    self._after_edit()
                return
            if key == Qt.Key.Key_Z:
                self.trigger_undo()
                return
            if key == Qt.Key.Key_Y:
                if edit_formula(self.engine, "redo"):
                    self._after_edit()
                return
            if key in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self.applyRequested.emit()
                return

        if key in _CANVAS_MOVEMENT:
            edit_formula(self.engine, _CANVAS_MOVEMENT[key], extend=shift or key == Qt.Key.Key_Backtab)
            self._after_edit(emit_change=False)
            return

        if self._read_only:
            return

        if key in _CANVAS_EDITS:
            changed = edit_formula(self.engine, _CANVAS_EDITS[key])
            self._after_edit(emit_change=changed)
            return

        text = event.text()
        if text and text.isprintable():
            if text == "^":
                self._manual_script = False
            changed = edit_formula(self.engine, "type", text=text,
                                   smart_superscript=self.smart_superscript and not self._manual_script)
            self._after_edit(emit_change=changed)
            return

        super().keyPressEvent(event)

    def contextMenuEvent(self, event) -> None:  # noqa: N802
        menu = QMenu(self)
        menu.setObjectName("RustMathPopupMenu")
        lang = self._lang

        if not self._read_only:
            cut_act = menu.addAction(tr_text("cut", lang))
            cut_act.triggered.connect(
                lambda: (QGuiApplication.clipboard().setText(self.engine.cut_latex()), self._after_edit())
            )
        copy_ltx = menu.addAction(tr_text("copy_latex", lang))
        copy_ltx.triggered.connect(lambda: QGuiApplication.clipboard().setText(self.engine.to_latex()))

        copy_db = menu.addAction(tr_text("copy_datenburg", lang))
        copy_db.triggered.connect(lambda: QGuiApplication.clipboard().setText(self.engine.to_datenburg()))

        copy_word = menu.addAction(tr_text("copy_word", lang))
        copy_word.triggered.connect(
            lambda: QGuiApplication.clipboard().setText(self.engine.to_mathml())
        )

        code_sub = menu.addMenu(tr_text("copy_code", lang))
        code_sub.setObjectName("RustMathPopupMenu")
        for label, target in (
            ("Python (NumPy)", "python"),
            ("Python (SymPy)", "sympy"),
            ("Rust (f64)", "rust"),
            ("MATLAB", "matlab"),
            ("C / C++", "cpp"),
            ("Excel", "excel"),
            ("Typst", "typst"),
        ):
            act = code_sub.addAction(label)
            act.triggered.connect(
                lambda _c=False, t=target: self._copy_code_safe(t)
            )

        copy_svg = menu.addAction(tr_text("copy_svg", lang))
        copy_svg.triggered.connect(lambda: QGuiApplication.clipboard().setText(self.engine.to_svg()))

        if not self._read_only:
            menu.addSeparator()
            paste_act = menu.addAction(tr_text("paste", lang))
            paste_act.triggered.connect(
                lambda: (
                    self.engine.paste_text(QGuiApplication.clipboard().text() or ""),
                    self._after_edit(),
                )
            )
        menu.addSeparator()
        sel_all = menu.addAction(tr_text("select_all", lang))
        sel_all.triggered.connect(lambda: (self.engine.select_all(), self._after_edit(emit_change=False)))
        menu.exec(event.globalPos())

    def _copy_code_safe(self, target: str) -> None:
        try:
            QGuiApplication.clipboard().setText(self.engine.to_code(target))
        except Exception:
            QGuiApplication.clipboard().setText(self.engine.to_datenburg())

    def paintEvent(self, _event) -> None:  # noqa: N802
        if self._native_surface is not None:
            self._publish_native_frame()
            return
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        bg = QColor(26, 28, 34) if self._dark_mode else qcolor(self._theme.canvas_bg)
        fg = QColor(245, 245, 244) if self._dark_mode else qcolor(self._theme.canvas_text)
        border = (
            qcolor(self._theme.canvas_focus_border)
            if self.hasFocus()
            else (QColor(68, 64, 60) if self._dark_mode else qcolor(self._theme.canvas_border))
        )
        sr, sg, sb, sa = self._theme.canvas_selection_rgba
        sel_col = QColor(sr, sg, sb, sa)
        placeholder_col = qcolor(self._theme.canvas_secondary)
        caret_col = qcolor(self._theme.canvas_caret)

        if self._frame_visible:
            frame_rect = QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0)
            p.setBrush(bg)
            p.setPen(QPen(border, 1.0))
            if self._border_radius > 0.0:
                p.drawRoundedRect(frame_rect, self._border_radius, self._border_radius)
            else:
                p.drawRect(frame_rect)

        left_x = 10.0
        if self._inline_label:
            lbl_font = QFont("Segoe UI")
            lbl_font.setPixelSize(12)
            lbl_font.setWeight(QFont.Weight.Normal)
            p.setFont(lbl_font)
            p.setPen(placeholder_col)
            fm = QFontMetricsF(lbl_font)
            p.drawText(
                QPointF(left_x, self.height() * 0.5 + fm.ascent() * 0.35),
                self._inline_label,
            )
            left_x += fm.horizontalAdvance(self._inline_label) + 5.0

        total_h = float(self._layout_cache.get("ascent", 22.0)) + float(
            self._layout_cache.get("descent", 8.0)
        )
        self._origin = QPointF(left_x, max(5.0, (self.height() - total_h) * 0.5))

        if self.engine.is_empty() and not self.engine.is_in_command_mode():
            ph_font = QFont("Segoe UI")
            ph_font.setPixelSize(11)
            ph_font.setWeight(QFont.Weight.Normal)
            p.setFont(ph_font)
            p.setPen(placeholder_col)
            p.drawText(
                QPointF(self._origin.x() + 4.0, self.height() * 0.5 + 4.0),
                self._placeholder,
            )

        ox, oy = self._origin.x(), self._origin.y()
        for item in self._layout_cache.get("items", []):
            kind = item.get("kind")
            if kind == "SelectionRect":
                p.fillRect(
                    QRectF(ox + item["x"], oy + item["y"], item["w"], item["h"]),
                    sel_col,
                )
            elif kind == "PlaceholderBox":
                pen = QPen(placeholder_col, 1.0, Qt.PenStyle.DashLine)
                p.setPen(pen)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRoundedRect(
                    QRectF(ox + item["x"], oy + item["y"], item["w"], item["h"]), 2.0, 2.0
                )
            elif kind == "Rule":
                col = _COLOR_MAP.get(str(item.get("color") or "").lower(), fg)
                p.fillRect(QRectF(ox + item["x"], oy + item["y"], item["w"], item["h"]), col)
            elif kind == "Polyline":
                if item.get("outline"):
                    _paint_math_outline(p, item["outline"], ox, oy, _COLOR_MAP.get(str(item.get("color") or "").lower(), fg))
                    continue
                pts = item.get("points", [])
                if len(pts) >= 2:
                    col = _COLOR_MAP.get(str(item.get("color") or "").lower(), fg)
                    pen = QPen(col, float(item.get("stroke_width", 1.3)))
                    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
                    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
                    p.setPen(pen)
                    path = QPainterPath(QPointF(ox + pts[0][0], oy + pts[0][1]))
                    for px, py in pts[1:]:
                        path.lineTo(ox + px, oy + py)
                    p.drawPath(path)
            elif kind == "Glyph":
                col = _COLOR_MAP.get(str(item.get("color") or "").lower(), fg)
                face = item.get("face", "MathRoman")
                family = self._math_font_family
                if face == "Text":
                    family = "Segoe UI"
                elif face == "MathItalic" and item["text"].isascii():
                    family = _italic_letter_family(family)
                font = QFont(family)
                font.setPixelSize(max(9, int(round(float(item["size"])))))
                font.setItalic(face in ("MathItalic", "Calligraphic"))
                font.setBold(face in ("MathBold", "Blackboard"))
                p.setFont(font)
                p.setPen(col)
                p.drawText(
                    QPointF(ox + item["x"], oy + item["baseline_y"]),
                    str(item["text"]),
                )
            elif kind == "Caret":
                if (
                    self.hasFocus()
                    and not self._read_only
                    and self._caret_on
                    and not self.engine.is_in_command_mode()
                ):
                    p.setPen(QPen(caret_col, 1.8))
                    p.drawLine(
                        QPointF(ox + item["x"], oy + item["y_top"]),
                        QPointF(ox + item["x"], oy + item["y_bottom"]),
                    )

        # Inline `\command` pill next to caret
        if self.hasFocus() and self.engine.is_in_command_mode():
            buf = self.engine.command_buffer() or ""
            caret = self._layout_cache.get("caret_pos") or [0.0, 0.0, self._font_size]
            pill_font = QFont("Consolas", 11)
            p.setFont(pill_font)
            fm = QFontMetricsF(pill_font)
            txt = f"\\{buf}"
            pw = fm.horizontalAdvance(txt) + 12.0
            ph = fm.height() + 6.0
            rx = ox + caret[0] + 2.0
            ry = oy + caret[1]
            p.setBrush(QColor(219, 234, 254) if not self._dark_mode else QColor(30, 58, 138))
            p.setPen(QPen(QColor(37, 99, 235), 1.2))
            p.drawRoundedRect(QRectF(rx, ry, pw, ph), 4.0, 4.0)
            p.setPen(QColor(30, 64, 175) if not self._dark_mode else QColor(191, 219, 254))
            p.drawText(QPointF(rx + 6.0, ry + fm.ascent() + 3.0), txt)


class RustMathFormulaEditor(QWidget):
    """Drop-in PyQt6 widget matching Datenburg's Definitions Equation Input & `MathFormulaEditor` API."""

    textChanged = pyqtSignal(str)
    editingFinished = pyqtSignal()
    applyRequested = pyqtSignal(str)
    commandsRequested = pyqtSignal()
    worksheetTemplateRequested = pyqtSignal(str)
    tableToolRequested = pyqtSignal(str, str)
    undoRequested = pyqtSignal()
    settingsRequested = pyqtSignal()
    focused = pyqtSignal()
    fontScaleChanged = pyqtSignal(int)
    ready = pyqtSignal()
    supports_canvas_factory = True

    def __init__(
        self,
        value: str = "",
        parent=None,
        *,
        title: str = "Equation",
        compact: bool = False,
        show_apply_button: bool = False,
        retain_runtime_on_close: bool = False,
        auto_fit: bool = False,
        show_settings_button: bool = False,
        hide_native_toggles: bool = False,
        inline_label: str = "",
        theme_profile: str | RustMathTheme | None = None,
        lang: str = "en",
        canvas_factory=None,
    ):
        super().__init__(parent)
        self._title = str(title or "Equation")
        self._context = ""
        self._compact = bool(compact)
        self._auto_fit = bool(auto_fit)
        self._lang = str(lang or "en")
        self._theme: RustMathTheme = get_theme_profile(
            theme_profile if theme_profile is not None else ("classic_tool" if compact else "warm_paper")
        )
        self._latex_output = False
        self._font_scale = 100
        self._inline_binding = None
        self._value = str(value or "")
        self._read_only = False
        self._worksheet_tools_only = False
        self._table_formula_tools = False
        self._worksheet_column_layout = False
        self._field_actions_in_footer = False
        self._undo_available = False
        self._clear_beside_fit_visible = False
        self._variable_menu_visible = False
        self._math_tools_visible = not compact
        self._known_aliases: list[str] = []
        self._formula_completions: list[dict] = []
        self._sheet_catalog: list = []
        self._ready = True
        _ = (retain_runtime_on_close, hide_native_toggles)

        self.setStyleSheet(build_editor_qss(self._theme))

        outer_layout = QVBoxLayout(self)
        outer_layout.setContentsMargins(0, 0, 0, 0)
        outer_layout.setSpacing(0)

        # Scoped Datenburg shell (`warm_paper` or `classic_tool`)
        self._shell = QFrame(self)
        self._shell.setObjectName("rustmathCompactShell" if compact else "rustmathPaperShell")
        shell_layout = QVBoxLayout(self._shell)
        margin = 0 if compact else PANEL_MARGIN
        shell_layout.setContentsMargins(margin, margin, margin, margin)
        shell_layout.setSpacing(TIGHT_GAP if compact else ROW_GAP)
        self._root_layout = shell_layout
        outer_layout.addWidget(self._shell)

        # --- ZONE 1: Compact Context Header (Green `Add Parameter ▾` 125x20 + Context / Hint) ---
        self._header_bar = QFrame(self._shell)
        self._header_bar.setObjectName("rustmathHeaderBar")
        hdr_layout = QHBoxLayout(self._header_bar)
        hdr_layout.setContentsMargins(0, 0, 0, 0)
        hdr_layout.setSpacing(ROW_GAP)

        self._var_btn = QToolButton(self._header_bar)
        self._var_btn.setObjectName("rustmathAddParamBtn")
        self._var_btn.setText(tr_text("add_parameter", self._lang))
        self._var_btn.setToolTip(tr_text("add_parameter", self._lang))
        self._var_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self._var_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._var_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self._var_btn.setFixedSize(ADD_PARAM_WIDTH, ADD_PARAM_HEIGHT)
        self._var_menu = QMenu(self._var_btn)
        self._var_menu.setObjectName("RustMathPopupMenu")
        self._var_btn.setMenu(self._var_menu)
        self._var_btn.hide()
        hdr_layout.addWidget(self._var_btn)

        self._context_label = QLabel("", self._header_bar)
        self._context_label.setObjectName("rustmathContextLabel")
        self._context_label.hide()
        hdr_layout.addWidget(self._context_label)

        self._hint_label = QLabel("", self._header_bar)
        self._hint_label.setObjectName("rustmathHintLabel")
        self._hint_label.hide()
        hdr_layout.addWidget(self._hint_label, 1)

        hdr_layout.addStretch(1)
        self._header_bar.hide()
        shell_layout.addWidget(self._header_bar)

        # --- ZONE 2: Clean White Paper Equation Box ---
        row = QHBoxLayout()
        row.setSpacing(ROW_GAP)
        self._canvas_row = row
        self.canvas = canvas_factory(self._value, self._shell) if canvas_factory else RustMathCanvas(
            self._value, self._shell, theme=self._theme, border_radius=0.0, lang=self._lang
        )
        self.canvas.set_inline_label(inline_label)
        if not compact:
            self.canvas.set_min_canvas_height(95)
        self.canvas.changed.connect(self._on_canvas_changed)
        self.canvas.committed.connect(self.editingFinished.emit)
        self.canvas.applyRequested.connect(lambda: self.applyRequested.emit(self.text()))
        self.canvas.undoRequested.connect(self.undoRequested.emit)
        self.canvas.focused.connect(self.focused.emit)
        row.addWidget(self.canvas, 1)
        shell_layout.addLayout(row)

        # --- ZONE 3: Compact Datenburg Control Strip (all 25 px height, 5-px multiples, 0 px padding) ---
        self._control_bar = QFrame(self._shell)
        self._control_bar.setObjectName("rustmathControlBar")
        self._toolbar = self._control_bar  # backward-compatible attribute alias
        ctrl_layout = QHBoxLayout(self._control_bar)
        ctrl_layout.setContentsMargins(0, 0, 0, 0)
        ctrl_layout.setSpacing(TIGHT_GAP)
        self._tb_layout = ctrl_layout

        # Font scale cluster: [A− 25x25] [100% 35x25] [A+ 25x25]
        self._scale_dec_btn = QPushButton("A−", self._control_bar)
        self._scale_dec_btn.setToolTip("Decrease equation font size")
        self._scale_dec_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._scale_dec_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        self._scale_dec_btn.clicked.connect(lambda: self.adjustFontScale(-1))
        ctrl_layout.addWidget(self._scale_dec_btn)

        self._scale_pct_btn = QPushButton("100%", self._control_bar)
        self._scale_pct_btn.setToolTip("Reset equation font size to 100%")
        self._scale_pct_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._scale_pct_btn.setFixedSize(35, CONTROL_HEIGHT)
        self._scale_pct_btn.clicked.connect(lambda: self.setFontScale(100))
        ctrl_layout.addWidget(self._scale_pct_btn)

        self._scale_inc_btn = QPushButton("A+", self._control_bar)
        self._scale_inc_btn.setToolTip("Increase equation font size")
        self._scale_inc_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._scale_inc_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        self._scale_inc_btn.clicked.connect(lambda: self.adjustFontScale(1))
        ctrl_layout.addWidget(self._scale_inc_btn)

        ctrl_layout.addSpacing(2)

        # Quick script & structures cluster matching Definitions: [x₂] [x²] [xᵢⁿ] [☰]
        self._script_buttons: list[QPushButton] = []
        sub_btn = QPushButton("x₂", self._control_bar)
        sub_btn.setToolTip("Subscript (_)")
        sub_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        sub_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        sub_btn.clicked.connect(lambda: self._run_script(False))
        self._script_buttons.append(sub_btn)
        ctrl_layout.addWidget(sub_btn)

        sup_btn = QPushButton("x²", self._control_bar)
        sup_btn.setToolTip("Superscript (^)")
        sup_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        sup_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        sup_btn.clicked.connect(lambda: self._run_script(True))
        self._script_buttons.append(sup_btn)
        ctrl_layout.addWidget(sup_btn)

        subsup_btn = QPushButton("xᵢⁿ", self._control_bar)
        subsup_btn.setToolTip("Subscript and superscript")
        subsup_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        subsup_btn.setFixedSize(30, CONTROL_HEIGHT)
        subsup_btn.clicked.connect(lambda: self.insertTemplate(r"\square_{\square}^{\square}"))
        self._script_buttons.append(subsup_btn)
        ctrl_layout.addWidget(subsup_btn)

        # Structured `☰` menu (Matrix 5x5 + Piecewise/Heaviside gallery + Multi-line + Accents)
        self._struct_btn = QToolButton(self._control_bar)
        self._struct_btn.setText("☰")
        self._struct_btn.setToolTip("Matrices, Piecewise, Multi-line and Styles")
        self._struct_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self._struct_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._struct_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        self._struct_menu = QMenu(self._struct_btn)
        self._struct_menu.setObjectName("RustMathPopupMenu")
        self._struct_menu.aboutToShow.connect(self._populate_structures_menu)
        self._struct_btn.setMenu(self._struct_menu)
        ctrl_layout.addWidget(self._struct_btn)

        ctrl_layout.addStretch(1)

        # Right-side controls: [⤢ Fit] [Clear] [Apply] [Undo] [⚙]
        self._fit_btn = QPushButton("⤢", self._control_bar)
        self._fit_btn.setToolTip(tr_text("fit", self._lang))
        self._fit_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
        self._fit_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._fit_btn.setVisible(self._auto_fit or not compact)
        self._fit_btn.clicked.connect(lambda: self.setFontScale(100))
        ctrl_layout.addWidget(self._fit_btn)

        self._clear_btn = QPushButton(tr_text("clear", self._lang), self._control_bar)
        self._clear_btn.setToolTip(tr_text("clear", self._lang))
        self._clear_btn.setFixedSize(45, CONTROL_HEIGHT)
        self._clear_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._clear_btn.setVisible(not compact)
        self._clear_btn.clicked.connect(self._on_clear_clicked)
        ctrl_layout.addWidget(self._clear_btn)

        self._apply_btn: QPushButton | None = None
        if show_apply_button:
            apply_btn = QPushButton(tr_text("apply", self._lang), self._control_bar)
            apply_btn.setObjectName("PrimaryButton")
            apply_btn.setCursor(Qt.CursorShape.PointingHandCursor)
            apply_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            apply_btn.setFixedSize(50, CONTROL_HEIGHT)
            apply_btn.clicked.connect(lambda: self.applyRequested.emit(self.text()))
            if compact:
                row.addWidget(apply_btn)
            else:
                ctrl_layout.addWidget(apply_btn)
            self._apply_btn = apply_btn

        self._undo_btn = QPushButton(tr_text("undo", self._lang), self._control_bar)
        self._undo_btn.setToolTip(f"{tr_text('undo', self._lang)} (Ctrl+Z)")
        self._undo_btn.setFixedSize(45, CONTROL_HEIGHT)
        self._undo_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._undo_btn.setEnabled(False)
        self._undo_btn.setVisible(not compact)
        self._undo_btn.clicked.connect(self._on_undo_clicked)
        ctrl_layout.addWidget(self._undo_btn)

        self._settings_btn: QPushButton | None = None
        if show_settings_button:
            s_btn = QPushButton("⚙", self._control_bar)
            s_btn.setToolTip("Settings")
            s_btn.setFixedSize(CONTROL_HEIGHT, CONTROL_HEIGHT)
            s_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            s_btn.clicked.connect(self.settingsRequested.emit)
            ctrl_layout.addWidget(s_btn)
            self._settings_btn = s_btn

        self._control_bar.setVisible(not compact)
        shell_layout.addWidget(self._control_bar)

        # Optional Footer Action Bar (`setFieldActionsInFooter`)
        self._footer_bar = QFrame(self._shell)
        self._footer_bar.setObjectName("rustmathFooterBar")
        self._footer_layout = QHBoxLayout(self._footer_bar)
        self._footer_layout.setContentsMargins(0, 0, 0, 0)
        self._footer_layout.setSpacing(TIGHT_GAP)
        self._footer_layout.addStretch(1)
        self._footer_bar.hide()
        shell_layout.addWidget(self._footer_bar)

        # --- ZONE 4: Framed Collapsible "Math Tools" Paper Panel ---
        self._tools_frame = QFrame(self._shell)
        self._tools_frame.setObjectName("rustmathToolsFrame")
        self._catalog_bar = self._tools_frame  # backward-compatible attribute alias
        tools_frame_layout = QVBoxLayout(self._tools_frame)
        tools_frame_layout.setContentsMargins(PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN)
        tools_frame_layout.setSpacing(ROW_GAP)

        self._tools_title = QLabel(tr_text("math_tools", self._lang), self._tools_frame)
        self._tools_title.setObjectName("rustmathToolsTitle")
        self._tools_title.setFixedHeight(CONTROL_HEIGHT)
        tools_frame_layout.addWidget(self._tools_title)

        self._tools_scroll = QScrollArea(self._tools_frame)
        self._tools_scroll.setObjectName("rustmathToolsScroll")
        self._tools_scroll.setWidgetResizable(True)
        self._tools_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self._tools_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self._tools_scroll.setMinimumHeight(140)

        self._tools_container = QWidget(self._tools_scroll)
        self._tools_container.setObjectName("rustmathToolsViewport")
        self._catalog_layout = QVBoxLayout(self._tools_container)
        self._catalog_layout.setContentsMargins(0, 0, 0, 0)
        self._catalog_layout.setSpacing(ROW_GAP)
        self._tools_scroll.setWidget(self._tools_container)
        tools_frame_layout.addWidget(self._tools_scroll, 1)

        self._tools_frame.hide()
        shell_layout.addWidget(self._tools_frame, 1)

        if not compact:
            self._rebuild_catalog_bar()

        # Emit ready on next event-loop tick to mirror MathFormulaEditor lifecycle
        ready_timer = QTimer(self)
        ready_timer.setSingleShot(True)
        ready_timer.timeout.connect(self.ready)
        ready_timer.start(0)

    def setThemeProfile(self, profile: str | RustMathTheme) -> None:  # noqa: N802
        """Switch between Datenburg's `warm_paper` and `classic_tool` profiles."""
        self._theme = get_theme_profile(profile)
        self.canvas.set_theme(self._theme)
        self.setStyleSheet(build_editor_qss(self._theme))
        if self._math_tools_visible:
            self._rebuild_catalog_bar()

    def _populate_structures_menu(self) -> None:
        menu = self._struct_menu
        menu.aboutToShow.disconnect(self._populate_structures_menu)

        # Submenu 1: Interactive 5x5 Matrix picker
        mat_sub = menu.addMenu(tr_text("insert_matrix", self._lang))
        mat_sub.setObjectName("RustMathPopupMenu")
        mat_grid = _MatrixGridMenu(lang=self._lang, parent=mat_sub)
        mat_grid.matrixChosen.connect(
            lambda k, r, c: (menu.close(), self._insert_matrix(k, r, c))
        )
        mat_action = QWidgetAction(mat_sub)
        mat_action.setDefaultWidget(mat_grid)
        mat_sub.addAction(mat_action)

        # Submenu 2: 2-column Piecewise / Heaviside visual gallery
        pw_sub = menu.addMenu(tr_text("piecewise", self._lang))
        pw_sub.setObjectName("RustMathPopupMenu")
        pw_gallery = _PiecewiseGalleryMenu(theme=self._theme, lang=self._lang, parent=pw_sub)
        pw_gallery.templateChosen.connect(
            lambda tpl: (menu.close(), self.insertTemplate(tpl))
        )
        pw_gallery.addBranchRequested.connect(
            lambda: (menu.close(), self.canvas.engine.matrix_add_row(), self.canvas._after_edit())
        )
        pw_gallery.removeBranchRequested.connect(
            lambda: (menu.close(), self.canvas.engine.matrix_remove_row(), self.canvas._after_edit())
        )
        pw_action = QWidgetAction(pw_sub)
        pw_action.setDefaultWidget(pw_gallery)
        pw_sub.addAction(pw_action)

        # Submenu 3: Multi-line equations (align / gather)
        ml_sub = menu.addMenu(tr_text("multiline", self._lang))
        ml_sub.setObjectName("RustMathPopupMenu")
        for lbl, tpl in (
            ("Aligned (numbered)", r"\begin{align} f(x) &= x^{2} + 1 \\ f'(x) &= 2x \end{align}"),
            ("Aligned (unnumbered)", r"\begin{align*} \square &= \square \\ \square &= \square \end{align*}"),
            ("Gathered", r"\begin{gather} \square \\ \square \end{gather}"),
        ):
            act = ml_sub.addAction(lbl)
            act.triggered.connect(lambda _c=False, t=tpl: self.insertTemplate(t))

        # Submenu 4: Accents & Font Style
        st_sub = menu.addMenu(tr_text("accents", self._lang))
        st_sub.setObjectName("RustMathPopupMenu")
        for lbl, tpl in (
            ("x̂  Hat", r"\hat{\square}"),
            ("x⃗  Vector", r"\vec{\square}"),
            ("x̄  Overbar", r"\bar{\square}"),
            ("ẋ  Dot", r"\dot{\square}"),
            ("ẍ  Double Dot", r"\ddot{\square}"),
            ("Bold (\\mathbf)", r"\mathbf{\square}"),
            ("Blackboard (\\mathbb)", r"\mathbb{\square}"),
            ("Text (\\text)", r"\text{\square}"),
        ):
            act = st_sub.addAction(lbl)
            act.triggered.connect(lambda _c=False, t=tpl: self.insertTemplate(t))

        menu.addSeparator()
        add_row = menu.addAction(tr_text("add_row", self._lang))
        add_row.triggered.connect(
            lambda: (self.canvas.engine.matrix_add_row(), self.canvas._after_edit())
        )
        rem_row = menu.addAction(tr_text("remove_row", self._lang))
        rem_row.triggered.connect(
            lambda: (self.canvas.engine.matrix_remove_row(), self.canvas._after_edit())
        )

    def _sync_header_visibility(self) -> None:
        show_hdr = (
            self._variable_menu_visible
            or bool(self._hint_label.text().strip())
            or bool(self._context_label.text().strip())
        )
        self._header_bar.setVisible(show_hdr)

    def _run_script(self, is_sup: bool) -> None:
        self.canvas._manual_script = True
        self.canvas.engine.insert_script(is_sup)
        self.canvas._after_edit()

    def _insert_matrix(self, kind: str, rows: int, cols: int) -> None:
        self.canvas.engine.insert_matrix(kind, rows, cols)
        self.canvas._after_edit()

    def _on_undo_clicked(self) -> None:
        self.canvas.trigger_undo()
        self._sync_undo_button()

    def _on_clear_clicked(self) -> None:
        if not self._read_only:
            self.canvas._after_edit(emit_change=edit_formula(self.canvas.engine, "clear"))

    def _sync_undo_button(self) -> None:
        can_undo = self._undo_available or self.canvas.has_local_undo
        self._undo_btn.setEnabled(can_undo and not self._read_only)
        if self._undo_available:
            self._undo_btn.show()

    def _rebuild_variable_menu(self) -> None:
        self._var_menu.clear()
        seen: set[str] = set()
        for alias in self._known_aliases:
            if alias not in seen:
                seen.add(alias)
                act = self._var_menu.addAction(alias)
                act.triggered.connect(lambda _c=False, a=alias: self.insert(a))
        for entry in self._formula_completions:
            lbl = str(entry.get("label") or entry.get("name") or "").strip()
            ins = str(entry.get("insert") or lbl).strip()
            if lbl and ins not in seen:
                seen.add(ins)
                detail = str(entry.get("detail") or "").strip()
                text = f"{lbl}  —  {detail}" if detail else lbl
                act = self._var_menu.addAction(text)
                act.triggered.connect(lambda _c=False, v=ins: self.insert(v))
        if not seen:
            empty_act = self._var_menu.addAction("(No parameters available)")
            empty_act.setEnabled(False)

    def _normalize_catalog_entry(self, item) -> dict | None:
        if isinstance(item, str):
            val = item.strip()
            return {"label": val, "command": val, "tooltip": val, "kind": "template"} if val else None
        if isinstance(item, (tuple, list)) and len(item) >= 2:
            # Datenburg `math_tools_catalog.json` grouped format:
            # `["Calculus", [["∫", "\\int #@\\,\\mathrm{d}x", "Indefinite integral"], ...]]`
            if isinstance(item[0], str) and isinstance(item[1], (list, tuple)):
                parsed_children = [
                    c for c in (self._normalize_catalog_entry(ch) for ch in item[1]) if c
                ]
                if not parsed_children:
                    return None
                return {
                    "category": item[0].strip() or "Math Tools",
                    "items": parsed_children,
                }
            label = str(item[0]).strip()
            cmd = str(item[1]).strip()
            tip = str(item[2]).strip() if len(item) >= 3 else label
            return {"label": label or cmd, "command": cmd, "tooltip": tip, "kind": "template"}
        if isinstance(item, dict):
            # Grouped category entry
            children = item.get("items") or item.get("entries") or item.get("tools")
            if isinstance(children, (list, tuple)):
                parsed_children = [
                    c for c in (self._normalize_catalog_entry(ch) for ch in children) if c
                ]
                if not parsed_children:
                    return None
                return {
                    "category": str(
                        item.get("category")
                        or item.get("group")
                        or item.get("title")
                        or item.get("label")
                        or "Math Tools"
                    ),
                    "items": parsed_children,
                }
            cmd = str(
                item.get("command")
                or item.get("template")
                or item.get("insert")
                or item.get("latex")
                or item.get("value")
                or item.get("id")
                or ""
            ).strip()
            label = str(
                item.get("label") or item.get("title") or item.get("name") or cmd
            ).strip()
            if not cmd and not label:
                return None
            tip = str(
                item.get("tooltip") or item.get("detail") or item.get("description") or label
            ).strip()
            kind = str(item.get("kind") or item.get("action") or "template").strip().lower()
            return {"label": label or cmd, "command": cmd or label, "tooltip": tip, "kind": kind}
        return None

    def _activate_catalog_item(self, entry: dict) -> None:
        cmd = str(entry.get("command") or "")
        kind = str(entry.get("kind") or "template").lower()
        if self._worksheet_tools_only or kind in ("worksheet", "worksheet_template", "block"):
            self.worksheetTemplateRequested.emit(cmd)
            return
        if self._table_formula_tools or kind in ("table", "table_tool"):
            self.tableToolRequested.emit(kind or "insert", cmd)
            return
        if "\\" in cmd or "#@" in cmd or "#?" in cmd or kind == "template":
            self.insertTemplate(cmd)
        else:
            self.insert(cmd)

    def _make_catalog_tile(self, entry: dict, parent) -> _MathTileButton:
        preview, is_latex = _prepare_preview_latex(entry["command"], entry["label"])
        tip = entry["tooltip"] or entry["label"]
        is_integral = any(tok in preview for tok in ("\\int", "\\iint", "\\iiint", "\\oint"))
        math_px = 14.0 if is_integral else 16.5
        tile = _MathTileButton(
            preview,
            tip,
            size=(TILE_WIDTH, TILE_HEIGHT),
            math_px=math_px,
            is_latex=is_latex,
            theme=self._theme,
            parent=parent,
        )
        tile.clicked.connect(lambda _c=False, e=entry: self._activate_catalog_item(e))
        return tile

    def _rebuild_catalog_bar(self) -> None:
        # Clear existing accordion sections immediately (avoid ghost widgets at 0,0)
        while self._catalog_layout.count():
            item = self._catalog_layout.takeAt(0)
            w = item.widget()
            if w is not None:
                w.hide()
                w.setParent(None)
                w.deleteLater()

        source_catalog = self._sheet_catalog if self._sheet_catalog else (
            _DEFAULT_DEFINITIONS_CATALOG if self._math_tools_visible else []
        )
        normalized = [
            e for e in (self._normalize_catalog_entry(raw) for raw in source_catalog) if e
        ]
        if not normalized or not self._math_tools_visible:
            self._tools_frame.hide()
            return

        merged_completions = list(self._formula_completions)
        flat_items: list[dict] = []

        for entry in normalized:
            if "items" in entry:
                section = _CollapsibleMathSection(
                    entry["category"], expanded=True, theme=self._theme, parent=self._tools_container
                )
                for sub in entry["items"]:
                    tile = self._make_catalog_tile(sub, section)
                    section.add_tile(tile)
                    merged_completions.append(
                        {
                            "label": sub["label"],
                            "insert": _prepare_insert_latex(sub["command"]),
                            "detail": sub["tooltip"],
                            "category": entry["category"],
                        }
                    )
                self._catalog_layout.addWidget(section)
            else:
                flat_items.append(entry)
                merged_completions.append(
                    {
                        "label": entry["label"],
                        "insert": _prepare_insert_latex(entry["command"]),
                        "detail": entry["tooltip"],
                        "category": "Math Tools",
                    }
                )

        if flat_items:
            section = _CollapsibleMathSection(
                "Quick Tools", expanded=True, theme=self._theme, parent=self._tools_container
            )
            for entry in flat_items:
                section.add_tile(self._make_catalog_tile(entry, section))
            self._catalog_layout.addWidget(section)

        self._catalog_layout.addStretch(1)
        self._tools_frame.show()
        self.canvas.engine.set_formula_completions_json(json.dumps(merged_completions))

    def _on_canvas_changed(self) -> None:
        new_val = (
            self.canvas.engine.to_latex()
            if self._latex_output
            else self.canvas.engine.to_datenburg()
        )
        self._sync_undo_button()
        if new_val != self._value:
            self._value = new_val
            self.textChanged.emit(new_val)

    # --- Datenburg MathFormulaEditor Compatible Public API ---

    @property
    def is_ready(self) -> bool:
        return self._ready

    def text(self) -> str:
        return self._value

    def setText(self, value: str) -> None:  # noqa: N802
        cleaned = str(value or "")
        if cleaned == self._value:
            return
        self._value = cleaned
        self.canvas.engine.set_value(cleaned)
        self.canvas.reset_local_undo()
        self.canvas._rebuild_layout()
        self.canvas.update()
        self._sync_undo_button()
        self.textChanged.emit(cleaned)

    def toPlainText(self) -> str:  # noqa: N802
        return self.text()

    def setPlainText(self, value: str) -> None:  # noqa: N802
        self.setText(value)

    def appendText(self, value: str) -> None:  # noqa: N802
        self.setText(f"{self._value}{str(value or '')}")

    def setPlaceholderText(self, value: str) -> None:  # noqa: N802
        self.canvas.set_placeholder(value)

    def setEditorContext(self, title: str, context: str = "") -> None:  # noqa: N802
        self._title = str(title or "Equation")
        self._context = str(context or "").strip()
        if self._context:
            self._context_label.setText(self._context)
            self._context_label.show()
        else:
            self._context_label.clear()
            self._context_label.hide()
        self._sync_header_visibility()

    def setKnownAliases(self, aliases: Iterable[str]) -> None:  # noqa: N802
        cleaned = [str(a).strip() for a in aliases if str(a).strip()]
        self._known_aliases = cleaned
        self.canvas.engine.set_known_aliases(cleaned)
        self._rebuild_variable_menu()
        self.canvas._rebuild_layout()
        self.canvas.update()

    def setFormulaCompletions(self, entries: Iterable[dict]) -> None:  # noqa: N802
        items = [dict(e) for e in entries if isinstance(e, dict)]
        self._formula_completions = items
        self.canvas.engine.set_formula_completions_json(json.dumps(items))
        self._rebuild_variable_menu()
        if self._sheet_catalog:
            self._rebuild_catalog_bar()

    def setMathFontProfile(self, profile: str) -> None:  # noqa: N802
        family = _FONT_PROFILES.get(str(profile or "default").lower(), "Cambria Math")
        self.canvas.set_math_font_family(family)

    def setFontScale(self, scale: int) -> None:  # noqa: N802
        clamped = max(70, min(200, int(scale)))
        if clamped == self._font_scale:
            return
        self._font_scale = clamped
        self._scale_pct_btn.setText(f"{clamped}%")
        self.canvas.set_font_size(24.0 * (clamped / 100.0))
        self.fontScaleChanged.emit(clamped)

    def adjustFontScale(self, direction: int) -> None:  # noqa: N802
        self.setFontScale(self._font_scale + (10 * int(direction)))

    def setInlineLabel(self, label: str) -> None:  # noqa: N802
        self.canvas.set_inline_label(label)

    def setInlineCellBinding(self, binding: int) -> None:  # noqa: N802
        self._inline_binding = binding

    def setLatexOutput(self, enabled: bool) -> None:  # noqa: N802
        self._latex_output = bool(enabled)
        self._on_canvas_changed()

    def insertTemplate(self, command: str) -> None:  # noqa: N802
        raw = str(command or "")
        if self._worksheet_tools_only:
            self.worksheetTemplateRequested.emit(raw)
            return
        prepared = _prepare_insert_latex(raw)
        if "^" in prepared:
            self.canvas._manual_script = True
        self.canvas.engine.insert_template(prepared)
        self.canvas._after_edit()

    def insert(self, value: str) -> None:
        if self._table_formula_tools:
            self.tableToolRequested.emit("insert", str(value or ""))
            return
        self.canvas.engine.insert_symbol(str(value or ""))
        self.canvas._after_edit()

    def hasEditorFocus(self) -> bool:  # noqa: N802
        return self.canvas.hasFocus()

    def setScriptControlsVisible(self, visible: bool) -> None:  # noqa: N802
        show = bool(visible)
        for btn in self._script_buttons:
            btn.setVisible(show)
        self._struct_btn.setVisible(show)
        if show:
            self._control_bar.show()

    def setMathToolsVisible(self, visible: bool) -> None:  # noqa: N802
        self._math_tools_visible = bool(visible)
        self._control_bar.setVisible(self._math_tools_visible or not self._compact)
        if self._math_tools_visible:
            self._rebuild_catalog_bar()
        else:
            self._tools_frame.hide()

    def setFieldActionsInFooter(self, enabled: bool) -> None:  # noqa: N802
        flag = bool(enabled)
        if flag == self._field_actions_in_footer:
            return
        self._field_actions_in_footer = flag
        target_layout = self._footer_layout if flag else self._tb_layout
        action_widgets = [self._fit_btn, self._clear_btn, self._undo_btn]
        if self._settings_btn is not None:
            action_widgets.append(self._settings_btn)
        for w in action_widgets:
            self._tb_layout.removeWidget(w)
            self._footer_layout.removeWidget(w)
            target_layout.addWidget(w)
        if self._apply_btn is not None:
            self._canvas_row.removeWidget(self._apply_btn)
            self._tb_layout.removeWidget(self._apply_btn)
            self._footer_layout.removeWidget(self._apply_btn)
            if flag:
                self._footer_layout.addWidget(self._apply_btn)
            else:
                (self._canvas_row if self._compact else self._tb_layout).addWidget(self._apply_btn)
        self._footer_bar.setVisible(flag)

    def setWorksheetToolsOnly(self) -> None:  # noqa: N802
        self._worksheet_tools_only = True
        self._math_tools_visible = True
        self._control_bar.show()
        self._rebuild_catalog_bar()

    def setTableFormulaTools(self, enabled: bool) -> None:  # noqa: N802
        self._table_formula_tools = bool(enabled)

    def setWorksheetColumnLayout(self) -> None:  # noqa: N802
        self._worksheet_column_layout = True
        self._root_layout.setSpacing(4)
        self._control_bar.show()
        self._rebuild_catalog_bar()

    def setSheetInputCatalog(self, catalog: list) -> None:  # noqa: N802
        self._sheet_catalog = list(catalog or [])
        if self._sheet_catalog:
            self._math_tools_visible = True
            self._theme = WARM_PAPER_THEME
            self.canvas.set_theme(self._theme)
            self._shell.setObjectName("rustmathPaperShell")
            self._root_layout.setContentsMargins(PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN, PANEL_MARGIN)
            self._root_layout.setSpacing(ROW_GAP)
            self.canvas.set_min_canvas_height(100)
            self._control_bar.show()
            self._clear_btn.show()
            self._undo_btn.show()
            self._fit_btn.show()
            self.setStyleSheet(build_editor_qss(self._theme))
        self._rebuild_catalog_bar()

    def setClearBesideFitVisible(self, visible: bool) -> None:  # noqa: N802
        self._clear_beside_fit_visible = bool(visible)
        self._clear_btn.setVisible(self._clear_beside_fit_visible)
        if self._clear_beside_fit_visible:
            self._control_bar.show()
            if self._auto_fit:
                self._fit_btn.show()

    def setVariableMenuVisible(self, visible: bool) -> None:  # noqa: N802
        self._variable_menu_visible = bool(visible)
        self._rebuild_variable_menu()
        self._var_btn.setVisible(self._variable_menu_visible)
        self._sync_header_visibility()

    def setInputHint(self, text: str) -> None:  # noqa: N802
        cleaned = str(text or "").strip()
        self._hint_label.setText(cleaned)
        self._hint_label.setVisible(bool(cleaned))
        self._sync_header_visibility()

    def focusEquationInput(self) -> None:  # noqa: N802
        self.canvas.setFocus(Qt.FocusReason.OtherFocusReason)

    def setReadOnly(self, read_only: bool) -> None:  # noqa: N802
        self._read_only = bool(read_only)
        self.canvas.set_read_only(self._read_only)
        self._clear_btn.setEnabled(not self._read_only)
        self._sync_undo_button()

    def setUndoAvailable(self, available: bool) -> None:  # noqa: N802
        self._undo_available = bool(available)
        self.canvas.set_document_undo_available(self._undo_available)
        self._sync_undo_button()

    def focusEditor(self) -> None:  # noqa: N802
        self.canvas.setFocus(Qt.FocusReason.OtherFocusReason)

    def showMathMenu(self) -> None:  # noqa: N802
        self._control_bar.show()
        self.commandsRequested.emit()

    def showVirtualKeyboard(self) -> None:  # noqa: N802
        self.setMathToolsVisible(True)

    def setEnabled(self, enabled: bool) -> None:  # noqa: N802
        super().setEnabled(enabled)
        self.setReadOnly(not enabled)

    # --- Bonus Helpers for Codegen, Publication Exports & CAS ---

    def toCode(self, lang: str = "datenburg") -> str:  # noqa: N802
        return self.canvas.engine.to_code(lang)

    def toSvg(self) -> str:  # noqa: N802
        return self.canvas.engine.to_svg()

    def toOmml(self) -> str:  # noqa: N802
        return self.canvas.engine.to_omml()

    def toPngBytes(
        self, font_size: float = 40.0, fg: str = "#111827", bg: str | None = None, dpi: float = 300.0
    ) -> bytes:  # noqa: N802
        return bytes(self.canvas.engine.to_png_bytes(font_size, fg, bg, dpi))

    def toPdfBytes(
        self, font_size: float = 40.0, fg: str = "#111827", bg: str | None = None
    ) -> bytes:  # noqa: N802
        return bytes(self.canvas.engine.to_pdf_bytes(font_size, fg, bg))

    def differentiateSteps(self, var: str = "x") -> dict:  # noqa: N802
        return json.loads(self.canvas.engine.differentiate_steps_json(var))

    def solveSteps(self, var: str = "x") -> dict:  # noqa: N802
        return json.loads(self.canvas.engine.solve_steps_json(var))
