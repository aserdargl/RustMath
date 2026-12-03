"""Native Rust-backed PyQt6 mathematical formula editor, table delegate, paper sheet & WebView bridge."""

from .datenburg_adapter import DatenburgRustMathFormulaEditor
from .paper_sheet import NativeRustPlotWidget, RustMathPaperSheet
from .plot3d_widget import NativeRustPlot3DWidget
from .table_delegate import RustMathTableDelegate
from .theme import (
    CLASSIC_TOOL_THEME,
    WARM_PAPER_THEME,
    RustMathTheme,
    get_theme_profile,
)
from .webview_bridge import (
    RUSTMATH_WEBVIEW_CLIENT_JS,
    RustMathFloatingOverlay,
    RustMathSideDrawer,
    WebViewRustMathBridge,
)
from .widget import RustMathCanvas, RustMathFormulaEditor

__all__ = [
    "CLASSIC_TOOL_THEME",
    "DatenburgRustMathFormulaEditor",
    "NativeRustPlot3DWidget",
    "NativeRustPlotWidget",
    "RUSTMATH_WEBVIEW_CLIENT_JS",
    "RustMathCanvas",
    "RustMathFloatingOverlay",
    "RustMathFormulaEditor",
    "RustMathPaperSheet",
    "RustMathSideDrawer",
    "RustMathTableDelegate",
    "RustMathTheme",
    "WARM_PAPER_THEME",
    "WebViewRustMathBridge",
    "get_theme_profile",
]
