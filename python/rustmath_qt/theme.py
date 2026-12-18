"""Official Datenburg visual themes, 5 px layout rhythm, scoped QSS, icons, and i18n for RustMath Qt.

Follows Datenburg's `STYLE_GUIDE.md`, `UI_RULES.md`, `sheet_input.css`, `styles.css`,
`ui/table_visual_tokens.py`, and `ui/sheet_tool_controls.py`:
- Regular font weight (`400`) everywhere (no bold/semibold chrome).
- Dimensions divisible by `5`: `25 px` standard control height, `5 px` margins, `3-5 px` gaps,
  `0 px` button padding in compact tool surfaces.
- Two scoped surface profiles:
  * `warm_paper` — Definitions / Sheet Input / Math Tools (`#F5F3EE`, `#B8B2A8`, `#B45309` focus).
  * `classic_tool` — Equation Plotter / GraphCalc / Plot Edit / compact tool fields (`#F4FBFF` /
    `#FFFFFF`, `#B7D4E8`, `#DCEAFB` `25 px` headers, `#2563EB` accent focus, `#DCEEFF` selection).
- Zero bare widget selectors (every QSS rule is scoped by `objectName`).
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

try:
    from PyQt6.QtGui import QColor, QIcon
except ImportError:
    from PySide6.QtGui import QColor, QIcon


# Shared Datenburg measurement constants (all multiples of 5 where applicable)
CONTROL_HEIGHT = 25
COMPACT_ICON_SIZE = 20
PANEL_HEADER_HEIGHT = 25
PANEL_MARGIN = 5
ROW_GAP = 5
TIGHT_GAP = 3
TILE_WIDTH = 60
TILE_HEIGHT = 40
ADD_PARAM_WIDTH = 125
ADD_PARAM_HEIGHT = 20


@dataclass(frozen=True)
class RustMathTheme:
    """Color and geometry tokens for one Datenburg surface profile."""

    name: str
    shell_bg: str
    shell_border: str
    shell_radius: int
    header_bg: str
    header_text: str
    canvas_bg: str
    canvas_border: str
    canvas_focus_border: str
    canvas_text: str
    canvas_secondary: str
    canvas_caret: str
    canvas_selection_rgba: tuple[int, int, int, int]
    button_top: str
    button_bottom: str
    button_border: str
    button_text: str
    button_radius: int
    button_hover_top: str
    button_hover_bottom: str
    button_hover_border: str
    button_active_bg: str
    button_disabled_bg: str
    button_disabled_text: str
    button_disabled_border: str
    divider_color: str
    category_text: str
    category_hover_text: str
    chevron_color: str
    primary_bg: str
    primary_hover_bg: str
    primary_border: str
    add_param_top: str
    add_param_bottom: str
    add_param_border: str
    add_param_hover: str


WARM_PAPER_THEME = RustMathTheme(
    name="warm_paper",
    shell_bg="#F5F3EE",
    shell_border="#B8B2A8",
    shell_radius=0,
    header_bg="#F5F3EE",
    header_text="#292524",
    canvas_bg="#FFFFFF",
    canvas_border="#B8B2A8",
    canvas_focus_border="#B45309",
    canvas_text="#292524",
    canvas_secondary="#57534E",
    canvas_caret="#B45309",
    canvas_selection_rgba=(217, 119, 6, 48),
    button_top="#FFFFFF",
    button_bottom="#E7E5E4",
    button_border="#A8A29E",
    button_text="#292524",
    button_radius=2,
    button_hover_top="#FFFBEB",
    button_hover_bottom="#FDE68A",
    button_hover_border="#B45309",
    button_active_bg="#FDE68A",
    button_disabled_bg="#E7E5E4",
    button_disabled_text="#A8A29E",
    button_disabled_border="#D6D3D1",
    divider_color="#CBD5E1",
    category_text="#475569",
    category_hover_text="#334155",
    chevron_color="#94A3B8",
    primary_bg="#2563EB",
    primary_hover_bg="#1D4ED8",
    primary_border="#1D4ED8",
    add_param_top="#218849",
    add_param_bottom="#166534",
    add_param_border="#166534",
    add_param_hover="#166534",
)


CLASSIC_TOOL_THEME = RustMathTheme(
    name="classic_tool",
    shell_bg="#F4FBFF",
    shell_border="#B7D4E8",
    shell_radius=0,
    header_bg="#DCEAFB",
    header_text="#0F172A",
    canvas_bg="#FFFFFF",
    canvas_border="#B7D4E8",
    canvas_focus_border="#2563EB",
    canvas_text="#111827",
    canvas_secondary="#334155",
    canvas_caret="#2563EB",
    canvas_selection_rgba=(37, 99, 235, 48),
    button_top="#FFFFFF",
    button_bottom="#E8F0F7",
    button_border="#9FB7C7",
    button_text="#111827",
    button_radius=2,
    button_hover_top="#F8FCFF",
    button_hover_bottom="#DCECF8",
    button_hover_border="#6F99B8",
    button_active_bg="#DBEAFE",
    button_disabled_bg="#F1F5F9",
    button_disabled_text="#94A3B8",
    button_disabled_border="#CBD5E1",
    divider_color="#CBD5E1",
    category_text="#475569",
    category_hover_text="#1E293B",
    chevron_color="#64748B",
    primary_bg="#2563EB",
    primary_hover_bg="#1D4ED8",
    primary_border="#1D4ED8",
    add_param_top="#218849",
    add_param_bottom="#166534",
    add_param_border="#166534",
    add_param_hover="#166534",
)


def get_theme_profile(name: str | RustMathTheme | None) -> RustMathTheme:
    """Resolve a profile name (`warm_paper` or `classic_tool`) into a `RustMathTheme`."""
    if isinstance(name, RustMathTheme):
        return name
    key = str(name or "classic_tool").strip().lower()
    if key in ("warm", "warm_paper", "definitions", "sheet_input", "paper"):
        return WARM_PAPER_THEME
    return CLASSIC_TOOL_THEME


def build_editor_qss(theme: RustMathTheme) -> str:
    """Return strictly scoped QSS matching Datenburg `STYLE_GUIDE.md` & `UI_RULES.md`."""
    return f"""
QFrame#rustmathPaperShell {{
    background: {theme.shell_bg};
    border: 1px solid {theme.shell_border};
    border-radius: {theme.shell_radius}px;
}}
QFrame#rustmathCompactShell {{
    background: transparent;
    border: none;
}}
QFrame#rustmathHeaderBar, QFrame#rustmathControlBar, QFrame#rustmathFooterBar {{
    background: transparent;
    border: none;
}}
QLabel#rustmathContextLabel, QLabel#rustmathHintLabel {{
    color: {theme.canvas_secondary};
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
}}
QFrame#rustmathToolsFrame {{
    background: {theme.shell_bg};
    border: 1px solid {theme.shell_border};
    border-radius: {theme.shell_radius}px;
}}
QLabel#rustmathToolsTitle {{
    color: {theme.header_text};
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
}}
QScrollArea#rustmathToolsScroll, QWidget#rustmathToolsViewport {{
    background: {theme.shell_bg};
    border: none;
}}
QFrame#rustmathControlBar QPushButton,
QFrame#rustmathFooterBar QPushButton,
QFrame#rustmathControlBar QToolButton,
QFrame#rustmathFooterBar QToolButton {{
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 {theme.button_top}, stop:1 {theme.button_bottom});
    color: {theme.button_text};
    border: 1px solid {theme.button_border};
    border-radius: {theme.button_radius}px;
    padding: 0px;
    font-family: "Segoe UI", "Cambria Math", sans-serif;
    font-size: 11px;
    font-weight: 400;
    min-height: 23px;
}}
QFrame#rustmathControlBar QPushButton:hover,
QFrame#rustmathFooterBar QPushButton:hover,
QFrame#rustmathControlBar QToolButton:hover,
QFrame#rustmathFooterBar QToolButton:hover {{
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 {theme.button_hover_top}, stop:1 {theme.button_hover_bottom});
    border-color: {theme.button_hover_border};
    color: {theme.button_text};
}}
QFrame#rustmathControlBar QPushButton:pressed,
QFrame#rustmathFooterBar QPushButton:pressed,
QFrame#rustmathControlBar QToolButton:pressed,
QFrame#rustmathFooterBar QToolButton:pressed {{
    background: {theme.button_active_bg};
    border-color: {theme.button_hover_border};
}}
QFrame#rustmathControlBar QPushButton:disabled,
QFrame#rustmathFooterBar QPushButton:disabled,
QFrame#rustmathControlBar QToolButton:disabled,
QFrame#rustmathFooterBar QToolButton:disabled {{
    background: {theme.button_disabled_bg};
    color: {theme.button_disabled_text};
    border-color: {theme.button_disabled_border};
}}
QFrame#rustmathControlBar QToolButton::menu-indicator,
QToolButton#rustmathAddParamBtn::menu-indicator {{
    image: none;
}}
QToolButton#rustmathAddParamBtn {{
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 {theme.add_param_top}, stop:1 {theme.add_param_bottom});
    color: #FFFFFF;
    border: 1px solid {theme.add_param_border};
    border-radius: 4px;
    padding: 0px 5px;
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
}}
QToolButton#rustmathAddParamBtn:hover {{
    background: {theme.add_param_hover};
}}
QToolButton#rustmathAddParamBtn:disabled {{
    background: {theme.button_disabled_bg};
    color: {theme.button_disabled_text};
    border-color: {theme.button_disabled_border};
}}
QPushButton#PrimaryButton,
QFrame#rustmathControlBar QPushButton#PrimaryButton,
QFrame#rustmathFooterBar QPushButton#PrimaryButton {{
    background: {theme.primary_bg};
    color: #FFFFFF;
    border: 1px solid {theme.primary_border};
    border-radius: {theme.button_radius}px;
    padding: 0px 5px;
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
}}
QPushButton#PrimaryButton:hover,
QFrame#rustmathControlBar QPushButton#PrimaryButton:hover,
QFrame#rustmathFooterBar QPushButton#PrimaryButton:hover {{
    background: {theme.primary_hover_bg};
    border-color: {theme.primary_border};
    color: #FFFFFF;
}}
QPushButton#PrimaryButton:disabled {{
    background: #F1F5F9;
    color: #64748B;
    border-color: #CBD5E1;
}}
QMenu#RustMathPopupMenu {{
    background: #FFFFFF; color: #202C3D; border: 1px solid #A5B3C4;
    border-radius: 0; padding: 4px; font-family: "Segoe UI"; font-size: 9pt;
}}
QMenu#RustMathPopupMenu::item {{
    background: transparent; color: #202C3D; min-height: 20px; padding: 5px 24px 5px 10px;
    border: none; border-left: 3px solid transparent; border-radius: 0;
}}
QMenu#RustMathPopupMenu::item:selected {{ background: #E5F1FF; color: #123F76; border-left-color: #2563EB; }}
QMenu#RustMathPopupMenu::item:disabled {{ color: #838D9A; }}
QMenu#RustMathPopupMenu::separator {{ height: 1px; background: #DCE3EC; margin: 3px 9px; }}
QListWidget#RustMathCompletionPopup {{
    background: #FFFFFF;
    border: 1px solid #94A3B8;
    border-radius: 2px;
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
    color: #111827;
    outline: none;
}}
QListWidget#RustMathCompletionPopup::item {{
    height: 25px;
    padding: 0px 5px;
}}
QListWidget#RustMathCompletionPopup::item:selected,
QListWidget#RustMathCompletionPopup::item:hover {{
    background: #EDE9FE;
    color: #4C1D95;
}}
"""


def build_panel_qss(theme: RustMathTheme) -> str:
    """Scoped QSS for Datenburg-compliant docked/floating panels (flat framed panel, 25 px header)."""
    return f"""
QFrame#RustMathFramedPanel {{
    background: {theme.shell_bg};
    border: 1px solid #A9C6E8;
    border-radius: 3px;
}}
QFrame#RustMathPanelHeader {{
    background: #DCEAFB;
    border-bottom: 1px solid #A9C6E8;
    min-height: 25px;
    max-height: 25px;
}}
QLabel#RustMathPanelTitle {{
    color: #0F172A;
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
}}
QLabel#RustMathStatusLabel {{
    color: #334155;
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
    padding: 0px 5px;
}}
QLabel#RustMathStatusLabel[statusKind="error"] {{
    color: #B91C1C;
}}
QLabel#RustMathStatusLabel[statusKind="ok"] {{
    color: #166534;
}}
QPushButton#RustMathPanelBtn {{
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #FFFFFF, stop:1 #E8F0F7);
    color: #111827;
    border: 1px solid #9FB7C7;
    border-radius: 2px;
    padding: 0px 5px;
    font-family: "Segoe UI", sans-serif;
    font-size: 11px;
    font-weight: 400;
}}
QPushButton#RustMathPanelBtn:hover {{
    background: qlineargradient(x1:0, y1:0, x2:0, y2:1, stop:0 #F8FCFF, stop:1 #DCECF8);
    border-color: #6F99B8;
}}
"""


def qcolor(hex_str: str) -> QColor:
    return QColor(hex_str)


@lru_cache(maxsize=4)
def _find_datenburg_icons_dir() -> Path | None:
    """Locate Datenburg's bundled `assets/sheet/icons` directory if available."""
    try:
        import ui.sheet_tool_controls as stc  # type: ignore

        icon_dir = Path(stc.ICON_DIRECTORY)
        if icon_dir.is_dir():
            return icon_dir
    except Exception:
        pass
    here = Path(__file__).resolve()
    for base in (here.parents[2], here.parents[3] if len(here.parents) > 3 else here.parents[2]):
        candidate = base / "Datenburg" / "assets" / "sheet" / "icons"
        if candidate.is_dir():
            return candidate
    return None


@lru_cache(maxsize=64)
def load_datenburg_icon(name: str) -> QIcon:
    """Load a bundled Tabler SVG icon from Datenburg if available, else an empty `QIcon`."""
    icon_dir = _find_datenburg_icons_dir()
    if icon_dir is not None:
        svg = icon_dir / f"{name}.svg"
        if svg.is_file():
            return QIcon(str(svg))
    return QIcon()


_STRINGS: dict[str, dict[str, str]] = {
    "en": {
        "ready": "Ready",
        "valid": "Valid",
        "math_tools": "Math Tools",
        "add_parameter": "Add Parameter ▾",
        "apply": "Apply",
        "clear": "Clear",
        "undo": "Undo",
        "fit": "Fit",
        "enter_equation": "Enter an equation",
        "insert_matrix": "Insert Matrix (5×5)",
        "piecewise": "Piecewise / Heaviside",
        "multiline": "Multi-line Equations",
        "accents": "Accents & Styles",
        "add_row": "Add Row / Branch",
        "remove_row": "Remove Row / Branch",
        "select_matrix_size": "Select matrix size (Rows × Cols)",
        "cut": "Cut",
        "copy_latex": "Copy LaTeX",
        "copy_datenburg": "Copy Formula",
        "copy_word": "Copy for Word (MathML)",
        "copy_code": "Copy as Code",
        "copy_svg": "Copy SVG",
        "paste": "Paste",
        "select_all": "Select All",
        "cancel": "Cancel",
        "close": "Close",
    },
    "tr": {
        "ready": "Hazır",
        "valid": "Geçerli",
        "math_tools": "Matematik Araçları",
        "add_parameter": "Parametre Ekle ▾",
        "apply": "Uygula",
        "clear": "Temizle",
        "undo": "Geri Al",
        "fit": "Sığdır",
        "enter_equation": "Denklem girin",
        "insert_matrix": "Matris Ekle (5×5)",
        "piecewise": "Parçalı Fonksiyon / Heaviside",
        "multiline": "Çok Satırlı Denklemler",
        "accents": "Aksan ve Stiller",
        "add_row": "Satır / Dal Ekle",
        "remove_row": "Satır / Dal Sil",
        "select_matrix_size": "Matris boyutu seçin (Satır × Sütun)",
        "cut": "Kes",
        "copy_latex": "LaTeX Kopyala",
        "copy_datenburg": "Formül Kopyala",
        "copy_word": "Word için Kopyala (MathML)",
        "copy_code": "Kod Olarak Kopyala",
        "copy_svg": "SVG Kopyala",
        "paste": "Yapıştır",
        "select_all": "Tümünü Seç",
        "cancel": "İptal",
        "close": "Kapat",
    },
}


def tr_text(key: str, lang: str = "en") -> str:
    bucket = _STRINGS.get(str(lang or "en").lower()[:2], _STRINGS["en"])
    return bucket.get(key, _STRINGS["en"].get(key, key))
