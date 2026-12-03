"""Modern native Qt Floating Overlay, Side Drawer, and WebView SVG/Edit Bridge for RustMath.

Enables Datenburg's WebView-hosted screens (Sheet, Calculations, Equation Plotter) to:
1. Render read-only equations using Rust's cached OpenType `MATH` inline SVG engine
   (`rustmath_py.SvgRenderer`) instead of heavyweight JavaScript MathLive instances.
2. Open a sleek native Definitions-style `RustMathFloatingOverlay` (or dockable
   `RustMathSideDrawer`) whenever the user clicks an equation in the WebView, edit with
   live Rust validation & collapsible Math Tools, and commit both the canonical formula
   and fresh baseline-aligned SVG straight back to the page.
"""

from __future__ import annotations

import json
from typing import Any, Callable, Iterable

try:
    from PyQt6.QtCore import QObject, QPoint, QRect, Qt, pyqtSignal
    from PyQt6.QtGui import QColor, QGuiApplication, QKeySequence, QShortcut
    from PyQt6.QtWidgets import (
        QDialog,
        QFrame,
        QGraphicsDropShadowEffect,
        QHBoxLayout,
        QLabel,
        QPushButton,
        QVBoxLayout,
        QWidget,
    )
except ImportError:
    from PySide6.QtCore import QObject, QPoint, QRect, Qt, Signal as pyqtSignal
    from PySide6.QtGui import QColor, QGuiApplication, QKeySequence, QShortcut
    from PySide6.QtWidgets import (
        QDialog,
        QFrame,
        QGraphicsDropShadowEffect,
        QHBoxLayout,
        QLabel,
        QPushButton,
        QVBoxLayout,
        QWidget,
    )

import rustmath_py

from .datenburg_adapter import DatenburgRustMathFormulaEditor
from .theme import (
    CLASSIC_TOOL_THEME,
    CONTROL_HEIGHT,
    PANEL_HEADER_HEIGHT,
    PANEL_MARGIN,
    ROW_GAP,
    TIGHT_GAP,
    build_panel_qss,
    tr_text,
)


def _validate_formula_status(text: str, lang: str = "en") -> tuple[bool, str]:
    cleaned = str(text or "").strip()
    if not cleaned:
        return (True, tr_text("ready", lang))
    if "\\" in cleaned:
        return (True, tr_text("valid", lang))
    try:
        rustmath_py.check_formula(cleaned)
        return (True, tr_text("valid", lang))
    except ValueError as exc:
        return (False, str(exc))


def _update_status_label(label: QLabel, valid: bool, message: str) -> None:
    short = message if len(message) <= 42 else f"{message[:41]}…"
    label.setText(short)
    label.setToolTip(message)
    label.setProperty("statusKind", "ok" if valid else "error")
    style = label.style()
    if style is not None:
        style.unpolish(label)
        style.polish(label)


def _format_surface_title(surface: str, target_label: str) -> str:
    prefix = (surface or "Equation").strip().capitalize()
    return f"{prefix} · {target_label}" if target_label else prefix


class RustMathFloatingOverlay(QDialog):
    """Datenburg-compliant framed floating equation dialog (25 px header, flat border, weight 400)."""

    formulaCommitted = pyqtSignal(str, str)  # (target_id, canonical_value)
    formulaLiveChanged = pyqtSignal(str, str)  # (target_id, canonical_value)
    editorCancelled = pyqtSignal(str)  # (target_id)

    def __init__(self, parent: QWidget | None = None, *, catalog: list | None = None, lang: str = "en"):
        super().__init__(parent)
        self.setObjectName("RustMathFloatingDialog")
        self.setWindowFlags(Qt.WindowType.Tool | Qt.WindowType.FramelessWindowHint)
        self.setModal(False)
        self._lang = str(lang or "en")
        self.setStyleSheet(build_panel_qss(CLASSIC_TOOL_THEME))

        self._target_id = ""
        self._surface = "sheet"
        self._live_sync = False
        self._drag_offset: QPoint | None = None
        self._tools_expanded = False
        self._default_catalog = list(catalog or [])

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        self._card = QFrame(self)
        self._card.setObjectName("RustMathFramedPanel")
        outer.addWidget(self._card)

        card_layout = QVBoxLayout(self._card)
        card_layout.setContentsMargins(1, 1, 1, PANEL_MARGIN)
        card_layout.setSpacing(ROW_GAP)

        # Datenburg 25 px pale-blue panel header (#DCEAFB, weight 400)
        self._header = QFrame(self._card)
        self._header.setObjectName("RustMathPanelHeader")
        self._header.setFixedHeight(PANEL_HEADER_HEIGHT)
        hdr = QHBoxLayout(self._header)
        hdr.setContentsMargins(PANEL_MARGIN, 0, TIGHT_GAP, 0)
        hdr.setSpacing(ROW_GAP)

        self._badge = QLabel("Equation", self._header)
        self._badge.setObjectName("RustMathPanelTitle")
        hdr.addWidget(self._badge)

        self._status_pill = QLabel(tr_text("ready", self._lang), self._header)
        self._status_pill.setObjectName("RustMathStatusLabel")
        _update_status_label(self._status_pill, True, tr_text("ready", self._lang))
        hdr.addWidget(self._status_pill)

        hdr.addStretch(1)

        self._tools_btn = QPushButton(tr_text("math_tools", self._lang), self._header)
        self._tools_btn.setObjectName("RustMathPanelBtn")
        self._tools_btn.setFixedSize(75, 20)
        self._tools_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._tools_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self._tools_btn.clicked.connect(self._toggle_math_tools)
        hdr.addWidget(self._tools_btn)

        self._close_btn = QPushButton("×", self._header)
        self._close_btn.setObjectName("RustMathPanelBtn")
        self._close_btn.setToolTip(f"{tr_text('cancel', self._lang)} (Esc)")
        self._close_btn.setFixedSize(20, 20)
        self._close_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self._close_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self._close_btn.clicked.connect(self.cancel_edit)
        hdr.addWidget(self._close_btn)

        card_layout.addWidget(self._header)

        # Embedded WebView-free Editor
        body = QVBoxLayout()
        body.setContentsMargins(PANEL_MARGIN, 0, PANEL_MARGIN, 0)
        body.setSpacing(0)

        self.editor = DatenburgRustMathFormulaEditor(
            "",
            self._card,
            title="Equation",
            compact=False,
            show_apply_button=True,
            auto_fit=True,
            show_settings_button=False,
        )
        self.editor.setClearBesideFitVisible(True)
        self.editor.setVariableMenuVisible(True)
        if self._default_catalog:
            self.editor.setSheetInputCatalog(self._default_catalog)
        self.editor.setMathToolsVisible(False)
        self.editor.textChanged.connect(self._on_text_changed)
        self.editor.applyRequested.connect(self._on_apply_requested)
        body.addWidget(self.editor)
        card_layout.addLayout(body)

        # Keyboard shortcuts: Esc = Cancel, Ctrl+Return = Commit
        QShortcut(QKeySequence(Qt.Key.Key_Escape), self, activated=self.cancel_edit)
        self.resize(520, 210)

    def mousePressEvent(self, event) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position().toPoint()
            if self._header.geometry().contains(self._card.mapFrom(self, pos)):
                self._drag_offset = event.globalPosition().toPoint() - self.frameGeometry().topLeft()
                event.accept()
                return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        if self._drag_offset is not None and (event.buttons() & Qt.MouseButton.LeftButton):
            self.move(event.globalPosition().toPoint() - self._drag_offset)
            event.accept()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:  # noqa: N802
        self._drag_offset = None
        super().mouseReleaseEvent(event)

    def _toggle_math_tools(self) -> None:
        self._tools_expanded = not self._tools_expanded
        self.editor.setMathToolsVisible(self._tools_expanded)
        target_h = 500 if self._tools_expanded else 210
        self.resize(max(self.width(), 520), target_h)

    def _on_text_changed(self, value: str) -> None:
        valid, msg = _validate_formula_status(value, self._lang)
        _update_status_label(self._status_pill, valid, msg)
        if self._live_sync and self._target_id:
            self.formulaLiveChanged.emit(self._target_id, value)

    def _on_apply_requested(self, value: str) -> None:
        valid, msg = _validate_formula_status(value, self._lang)
        _update_status_label(self._status_pill, valid, msg)
        if not valid:
            return
        tid = self._target_id
        self.hide()
        self.formulaCommitted.emit(tid, value)

    def cancel_edit(self) -> None:
        tid = self._target_id
        self.hide()
        if tid:
            self.editorCancelled.emit(tid)

    def open_for_target(
        self,
        *,
        target_id: str,
        value: str,
        surface: str = "sheet",
        label: str = "",
        anchor_widget: QWidget | None = None,
        anchor_rect_css: dict[str, float] | None = None,
        aliases: Iterable[str] | None = None,
        completions: Iterable[dict] | None = None,
        catalog: list | None = None,
        live_sync: bool = False,
        expand_tools: bool | None = None,
    ) -> None:
        """Open and anchor the framed RustMath editor next to a clicked cell/equation."""
        self._target_id = str(target_id or "")
        self._surface = str(surface or "sheet")
        self._live_sync = bool(live_sync)
        self._badge.setText(_format_surface_title(self._surface, label or self._target_id))

        if catalog:
            self.editor.setSheetInputCatalog(catalog)
        if aliases is not None:
            self.editor.setKnownAliases(list(aliases))
        if completions is not None:
            self.editor.setFormulaCompletions(list(completions))
        if expand_tools is not None and bool(expand_tools) != self._tools_expanded:
            self._toggle_math_tools()

        self.editor.setText(str(value or ""))
        valid, msg = _validate_formula_status(self.editor.text(), self._lang)
        _update_status_label(self._status_pill, valid, msg)

        if anchor_widget is not None:
            self._position_near(anchor_widget, anchor_rect_css)

        self.show()
        self.raise_()
        self.activateWindow()
        self.editor.focusEquationInput()

    def _position_near(self, anchor_widget: QWidget, rect_css: dict[str, float] | None) -> None:
        if rect_css:
            rx = int(round(float(rect_css.get("x", 0.0))))
            ry = int(round(float(rect_css.get("y", 0.0))))
            rw = int(round(float(rect_css.get("width", 120.0))))
            rh = int(round(float(rect_css.get("height", 32.0))))
            top_left = anchor_widget.mapToGlobal(QPoint(rx, ry))
            target_rect = QRect(top_left.x(), top_left.y(), max(rw, 24), max(rh, 20))
        else:
            top_left = anchor_widget.mapToGlobal(QPoint(24, 24))
            target_rect = QRect(top_left.x(), top_left.y(), 160, 32)

        screen = QGuiApplication.screenAt(target_rect.center()) or QGuiApplication.primaryScreen()
        avail = screen.availableGeometry() if screen is not None else QRect(0, 0, 1440, 900)

        w, h = self.width(), self.height()
        x = max(avail.left() + 8, min(target_rect.left() - 10, avail.right() - w - 8))
        y_below = target_rect.bottom() + 4
        y_above = target_rect.top() - h - 4
        if y_below + h <= avail.bottom() - 8:
            y = y_below
        elif y_above >= avail.top() + 8:
            y = y_above
        else:
            y = max(avail.top() + 8, avail.bottom() - h - 8)
        self.move(x, y)


class RustMathSideDrawer(QFrame):
    """Dockable Datenburg-compliant side/bottom editor panel (25 px #DCEAFB header, flat border)."""

    formulaCommitted = pyqtSignal(str, str)
    formulaLiveChanged = pyqtSignal(str, str)
    closed = pyqtSignal()

    def __init__(self, parent: QWidget | None = None, *, catalog: list | None = None, lang: str = "en"):
        super().__init__(parent)
        self.setObjectName("RustMathFramedPanel")
        self._lang = str(lang or "en")
        self.setStyleSheet(build_panel_qss(CLASSIC_TOOL_THEME))
        self._target_id = ""
        self._live_sync = False

        root = QVBoxLayout(self)
        root.setContentsMargins(1, 1, 1, PANEL_MARGIN)
        root.setSpacing(ROW_GAP)

        hdr_frame = QFrame(self)
        hdr_frame.setObjectName("RustMathPanelHeader")
        hdr_frame.setFixedHeight(PANEL_HEADER_HEIGHT)
        hdr = QHBoxLayout(hdr_frame)
        hdr.setContentsMargins(PANEL_MARGIN, 0, TIGHT_GAP, 0)
        hdr.setSpacing(ROW_GAP)

        self._badge = QLabel("Equation", hdr_frame)
        self._badge.setObjectName("RustMathPanelTitle")
        hdr.addWidget(self._badge)

        self._status_pill = QLabel(tr_text("ready", self._lang), hdr_frame)
        self._status_pill.setObjectName("RustMathStatusLabel")
        _update_status_label(self._status_pill, True, tr_text("ready", self._lang))
        hdr.addWidget(self._status_pill)
        hdr.addStretch(1)

        close_btn = QPushButton("×", hdr_frame)
        close_btn.setObjectName("RustMathPanelBtn")
        close_btn.setFixedSize(20, 20)
        close_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        close_btn.clicked.connect(self._on_close)
        hdr.addWidget(close_btn)
        root.addWidget(hdr_frame)

        body = QVBoxLayout()
        body.setContentsMargins(PANEL_MARGIN, 0, PANEL_MARGIN, 0)
        self.editor = DatenburgRustMathFormulaEditor(
            "",
            self,
            title="Equation",
            compact=False,
            show_apply_button=True,
            auto_fit=True,
        )
        self.editor.setClearBesideFitVisible(True)
        self.editor.setVariableMenuVisible(True)
        if catalog:
            self.editor.setSheetInputCatalog(catalog)
        self.editor.textChanged.connect(self._on_text_changed)
        self.editor.applyRequested.connect(self._on_apply)
        body.addWidget(self.editor, 1)
        root.addLayout(body, 1)

    def _on_close(self) -> None:
        self.hide()
        self.closed.emit()

    def _on_text_changed(self, value: str) -> None:
        valid, msg = _validate_formula_status(value, self._lang)
        _update_status_label(self._status_pill, valid, msg)
        if self._live_sync and self._target_id:
            self.formulaLiveChanged.emit(self._target_id, value)

    def _on_apply(self, value: str) -> None:
        valid, msg = _validate_formula_status(value, self._lang)
        _update_status_label(self._status_pill, valid, msg)
        if valid:
            self.formulaCommitted.emit(self._target_id, value)

    def open_for_target(
        self,
        *,
        target_id: str,
        value: str,
        surface: str = "calculations",
        label: str = "",
        aliases: Iterable[str] | None = None,
        completions: Iterable[dict] | None = None,
        catalog: list | None = None,
        live_sync: bool = False,
    ) -> None:
        self._target_id = str(target_id or "")
        self._live_sync = bool(live_sync)
        self._badge.setText(_format_surface_title(surface, label or self._target_id))
        if catalog:
            self.editor.setSheetInputCatalog(catalog)
        if aliases is not None:
            self.editor.setKnownAliases(list(aliases))
        if completions is not None:
            self.editor.setFormulaCompletions(list(completions))
        self.editor.setText(str(value or ""))
        valid, msg = _validate_formula_status(self.editor.text(), self._lang)
        _update_status_label(self._status_pill, valid, msg)
        self.show()
        self.editor.focusEquationInput()


class WebViewRustMathBridge(QObject):
    """Bidirectional Rust SVG + Native Editor coordinator for Datenburg WebView screens.

    Attach to Sheet, Calculations, or Equation Plotter `LocalWebView` instances to get:
    - Cached OpenType `MATH` inline SVG rendering (`rustmathRenderBatch` / `rustmathRenderOne`)
    - Native Definitions-style `RustMathFloatingOverlay` or `RustMathSideDrawer` editing
      (`rustmathOpenEditor` -> `rustmathFormulaCommitted`)
    """

    formulaCommitted = pyqtSignal(str, str, dict)  # (target_id, canonical_value, svg_payload)

    def __init__(
        self,
        parent: QWidget | None = None,
        *,
        surface: str = "sheet",
        catalog: list | None = None,
        drawer: RustMathSideDrawer | None = None,
        cache_capacity: int = 4096,
    ):
        super().__init__(parent)
        self._surface = surface
        self._renderer = rustmath_py.SvgRenderer(int(cache_capacity))
        self._drawer = drawer
        self._overlay = (
            None if drawer is not None else RustMathFloatingOverlay(parent, catalog=catalog)
        )
        self._webview: QWidget | None = None
        self._send_fn: Callable[[dict[str, Any]], None] | None = None
        self._active_aliases: list[str] = []
        self._active_font_size: float = 18.0
        self._active_fg: str = "currentColor"

        if self._overlay is not None:
            self._overlay.formulaCommitted.connect(self._handle_commit)
            self._overlay.formulaLiveChanged.connect(self._handle_live_change)
        if self._drawer is not None:
            self._drawer.formulaCommitted.connect(self._handle_commit)
            self._drawer.formulaLiveChanged.connect(self._handle_live_change)

    @property
    def overlay(self) -> RustMathFloatingOverlay | None:
        return self._overlay

    @property
    def drawer(self) -> RustMathSideDrawer | None:
        return self._drawer

    def attach_webview(
        self,
        webview: QWidget,
        *,
        send_fn: Callable[[dict[str, Any]], None] | None = None,
        message_signal: Any = None,
    ) -> None:
        """Bind this bridge to a Datenburg `LocalWebView` (or any custom WebView transport)."""
        self._webview = webview
        self._send_fn = send_fn or getattr(webview, "send", None)
        sig = message_signal or getattr(webview, "message_received", None)
        if sig is not None and hasattr(sig, "connect"):
            sig.connect(self.handle_webview_message)

    # --- Direct Python API for pre-rendering Sheet / Calculations / Plotter SVGs ---

    def render_svg(
        self,
        text: str,
        *,
        font_size: float = 18.0,
        fg: str = "currentColor",
        padding: float = 2.0,
        inline: bool = True,
        aliases: Iterable[str] | None = None,
        font_family: str | None = None,
        item_id: str | None = None,
    ) -> dict[str, Any]:
        raw = self._renderer.render_json(
            str(text or ""),
            float(font_size),
            str(fg or "currentColor"),
            float(padding),
            bool(inline),
            list(aliases) if aliases is not None else None,
            font_family,
            item_id,
        )
        return json.loads(raw)

    def render_batch(self, items: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
        normalized = []
        for item in items:
            if not isinstance(item, dict):
                continue
            normalized.append(
                {
                    "id": item.get("id"),
                    "text": str(item.get("text") or ""),
                    "font_size": float(item.get("fontSize", item.get("font_size", 18.0))),
                    "fg": str(item.get("fg") or "currentColor"),
                    "padding": float(item.get("padding", 2.0)),
                    "inline": bool(item.get("inline", True)),
                    "aliases": [str(a) for a in (item.get("aliases") or []) if str(a).strip()],
                    "font_family": item.get("fontFamily") or item.get("font_family"),
                }
            )
        return json.loads(self._renderer.render_batch_json(json.dumps(normalized)))

    def cache_stats(self) -> dict[str, Any]:
        return json.loads(self._renderer.stats_json())

    def clear_cache(self) -> None:
        self._renderer.clear()

    # --- WebView Message Dispatcher ---

    def handle_webview_message(self, raw_message: str | dict[str, Any]) -> bool:
        """Process incoming WebView IPC JSON. Returns True if handled by RustMath."""
        if isinstance(raw_message, dict):
            payload = raw_message
        else:
            try:
                payload = json.loads(raw_message)
            except (TypeError, json.JSONDecodeError):
                return False
        if not isinstance(payload, dict):
            return False

        msg_type = str(payload.get("type") or "")
        if msg_type == "rustmathRenderBatch":
            items = self.render_batch(payload.get("items") or [])
            self._send(
                {
                    "type": "rustmathSvgBatchResult",
                    "requestId": payload.get("requestId"),
                    "items": items,
                    "stats": self.cache_stats(),
                }
            )
            return True

        if msg_type == "rustmathRenderOne":
            res = self.render_svg(
                str(payload.get("text") or ""),
                font_size=float(payload.get("fontSize", 18.0)),
                fg=str(payload.get("fg") or "currentColor"),
                padding=float(payload.get("padding", 2.0)),
                inline=bool(payload.get("inline", True)),
                aliases=payload.get("aliases"),
                font_family=payload.get("fontFamily"),
                item_id=payload.get("id"),
            )
            self._send(
                {
                    "type": "rustmathSvgResult",
                    "requestId": payload.get("requestId"),
                    "item": res,
                }
            )
            return True

        if msg_type == "rustmathOpenEditor":
            target_id = str(payload.get("targetId") or "")
            value = str(payload.get("value") or "")
            label = str(payload.get("label") or target_id)
            surface = str(payload.get("surface") or self._surface)
            aliases = [str(a) for a in (payload.get("aliases") or []) if str(a).strip()]
            completions = payload.get("completions")
            catalog = payload.get("catalog")
            live_sync = bool(payload.get("liveSync", False))
            self._active_aliases = aliases
            self._active_font_size = float(payload.get("fontSize", 18.0))
            self._active_fg = str(payload.get("fg") or "currentColor")

            if self._drawer is not None:
                self._drawer.open_for_target(
                    target_id=target_id,
                    value=value,
                    surface=surface,
                    label=label,
                    aliases=aliases,
                    completions=completions,
                    catalog=catalog,
                    live_sync=live_sync,
                )
            elif self._overlay is not None:
                self._overlay.open_for_target(
                    target_id=target_id,
                    value=value,
                    surface=surface,
                    label=label,
                    anchor_widget=self._webview,
                    anchor_rect_css=payload.get("rect"),
                    aliases=aliases,
                    completions=completions,
                    catalog=catalog,
                    live_sync=live_sync,
                    expand_tools=payload.get("expandTools"),
                )
            return True

        if msg_type == "rustmathCloseEditor":
            if self._overlay is not None:
                self._overlay.hide()
            if self._drawer is not None:
                self._drawer.hide()
            return True

        return False

    def _send(self, message: dict[str, Any]) -> None:
        if self._send_fn is not None:
            self._send_fn(message)

    def _build_commit_payload(self, target_id: str, value: str, msg_type: str) -> tuple[dict, dict]:
        rendered = self.render_svg(
            value,
            font_size=self._active_font_size,
            fg=self._active_fg,
            aliases=self._active_aliases,
            item_id=target_id,
        )
        msg = {
            "type": msg_type,
            "targetId": target_id,
            "value": value,
            "latex": rendered["latex"],
            "datenburg": rendered["datenburg"],
            "svg": rendered["svg"],
            "width": rendered["width"],
            "height": rendered["height"],
            "baselineShift": rendered["baseline_shift"],
            "valid": rendered["valid"],
            "error": rendered.get("error"),
        }
        return msg, rendered

    def _handle_commit(self, target_id: str, value: str) -> None:
        msg, rendered = self._build_commit_payload(target_id, value, "rustmathFormulaCommitted")
        self._send(msg)
        self.formulaCommitted.emit(target_id, value, rendered)

    def _handle_live_change(self, target_id: str, value: str) -> None:
        msg, _ = self._build_commit_payload(target_id, value, "rustmathFormulaLiveUpdated")
        self._send(msg)


# Zero-dependency ES6 drop-in client script for Datenburg Sheet / Calculations / Equation Plotter WebViews.
RUSTMATH_WEBVIEW_CLIENT_JS = r"""
(function () {
  if (window.RustMathBridge) return;
  const svgCache = new Map();
  const pending = new Map();
  const targets = new Map();
  let seq = 1;

  function postToHost(payload) {
    if (window.chrome && window.chrome.webview && window.chrome.webview.postMessage) {
      window.chrome.webview.postMessage(JSON.stringify(payload));
    } else if (typeof window.sendToHost === "function") {
      window.sendToHost(payload);
    }
  }

  function cacheKey(item) {
    return [
      item.text || "",
      item.fontSize || 18,
      item.fg || "currentColor",
      (item.aliases || []).join(","),
    ].join("\u001f");
  }

  function handleHostMessage(raw) {
    const msg = typeof raw === "string" ? JSON.parse(raw) : raw;
    if (!msg || typeof msg !== "object") return false;

    if (msg.type === "rustmathSvgBatchResult" && pending.has(msg.requestId)) {
      const resolve = pending.get(msg.requestId);
      pending.delete(msg.requestId);
      for (const item of msg.items || []) {
        if (item && item._key) svgCache.set(item._key, item);
      }
      resolve(msg.items || []);
      return true;
    }

    if (msg.type === "rustmathFormulaCommitted" || msg.type === "rustmathFormulaLiveUpdated") {
      const el = targets.get(msg.targetId);
      if (el) {
        el.dataset.rustmathExpr = msg.value || "";
        if (msg.svg) el.innerHTML = msg.svg;
        el.dispatchEvent(
          new CustomEvent(
            msg.type === "rustmathFormulaCommitted" ? "rustmath:committed" : "rustmath:updated",
            { detail: msg, bubbles: true }
          )
        );
      }
      return true;
    }
    return false;
  }

  async function renderBatch(items) {
    const out = new Array(items.length);
    const missing = [];
    items.forEach((it, idx) => {
      const key = cacheKey(it);
      if (svgCache.has(key)) {
        out[idx] = svgCache.get(key);
      } else {
        missing.push({ idx, key, req: { id: String(idx), ...it } });
      }
    });
    if (!missing.length) return out;

    const requestId = "rm_" + seq++;
    const rendered = await new Promise((resolve) => {
      pending.set(requestId, resolve);
      postToHost({
        type: "rustmathRenderBatch",
        requestId,
        items: missing.map((m) => m.req),
      });
    });
    missing.forEach((m, i) => {
      const res = rendered[i];
      if (res) {
        svgCache.set(m.key, res);
        out[m.idx] = res;
      }
    });
    return out;
  }

  async function renderAll(root = document, opts = {}) {
    const nodes = Array.from(root.querySelectorAll("[data-rustmath-expr]"));
    if (!nodes.length) return [];
    const items = nodes.map((el) => ({
      text: el.dataset.rustmathExpr || "",
      fontSize: Number(el.dataset.rustmathSize || opts.fontSize || 18),
      fg: el.dataset.rustmathFg || opts.fg || "currentColor",
      aliases: opts.aliases || [],
    }));
    const results = await renderBatch(items);
    nodes.forEach((el, i) => {
      if (results[i] && results[i].svg) {
        el.innerHTML = results[i].svg;
      }
    });
    return results;
  }

  function openEditor(el, opts = {}) {
    const targetId = opts.targetId || el.dataset.rustmathId || "rm_target_" + seq++;
    el.dataset.rustmathId = targetId;
    targets.set(targetId, el);
    const r = el.getBoundingClientRect();
    postToHost({
      type: "rustmathOpenEditor",
      targetId,
      value: opts.value != null ? opts.value : el.dataset.rustmathExpr || "",
      label: opts.label || el.dataset.rustmathLabel || targetId,
      surface: opts.surface || el.dataset.rustmathSurface || "sheet",
      fontSize: Number(opts.fontSize || el.dataset.rustmathSize || 18),
      fg: opts.fg || el.dataset.rustmathFg || "currentColor",
      aliases: opts.aliases || [],
      completions: opts.completions || [],
      liveSync: Boolean(opts.liveSync),
      rect: { x: r.left, y: r.top, width: r.width, height: r.height },
    });
  }

  window.RustMathBridge = {
    handleHostMessage,
    renderBatch,
    renderAll,
    openEditor,
    clearCache: () => svgCache.clear(),
  };
})();
"""
