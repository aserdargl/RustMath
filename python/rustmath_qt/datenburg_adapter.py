"""WebView-free Datenburg bridge for `RustMathFormulaEditor`.

Wraps `RustMathFormulaEditor` with Datenburg's `DefinitionTextPresentation` /
`public_definition_text` canonical reference layer and `datenburg_accel` scale/font
normalizers so it can replace `MathFormulaWebEditor` directly with zero WebView2 /
Chromium / MathLive dependency.
"""

from __future__ import annotations

from typing import Iterable

from .widget import RustMathFormulaEditor


class _IdentityPresentation:
    """Fallback presentation when running outside a Datenburg checkout."""

    def __init__(self, value: str = ""):
        self.text = str(value or "")
        self.aliases: list[str] = []

    def restore(self, visible: str, *, mathematical: bool = True) -> str:
        _ = mathematical
        return str(visible or "")


def _load_datenburg_helpers():
    try:
        from definitions.definition_reference_presentation import (  # type: ignore
            DefinitionTextPresentation,
            public_definition_text,
        )
    except Exception:
        DefinitionTextPresentation = _IdentityPresentation  # type: ignore[assignment]

        def public_definition_text(value: str) -> str:
            return str(value or "")

    try:
        from datenburg_accel import (  # type: ignore
            MATH_FORMULA_SCALE_DEFAULT,
            MATH_FORMULA_SCALE_STEP,
            normalize_math_font_profile,
            normalize_math_formula_scale,
        )
    except Exception:
        MATH_FORMULA_SCALE_DEFAULT = 100
        MATH_FORMULA_SCALE_STEP = 10

        def normalize_math_font_profile(profile: str) -> str:
            return str(profile or "default").strip().lower() or "default"

        def normalize_math_formula_scale(scale) -> int:
            try:
                val = int(round(float(scale)))
            except (TypeError, ValueError):
                val = 100
            return max(70, min(200, val))

    return (
        DefinitionTextPresentation,
        public_definition_text,
        MATH_FORMULA_SCALE_DEFAULT,
        MATH_FORMULA_SCALE_STEP,
        normalize_math_font_profile,
        normalize_math_formula_scale,
    )


class DatenburgRustMathFormulaEditor(RustMathFormulaEditor):
    """Drop-in WebView-free replacement for `ui.math_formula_web_editor.MathFormulaWebEditor`.

    Preserves Datenburg's internal definition-reference round-tripping
    (`DefinitionTextPresentation.restore(..., mathematical=True)`) while rendering
    everything natively with PyQt6 + Rust (`rustmath_py`).
    """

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
    ):
        (
            self._presentation_cls,
            self._public_definition_text,
            self._scale_default,
            self._scale_step,
            self._normalize_font_profile,
            self._normalize_font_scale,
        ) = _load_datenburg_helpers()

        canonical = str(value or "")
        self._canonical_value = canonical
        self._presentation = self._presentation_cls(canonical)
        self._requested_aliases: list[str] = []

        super().__init__(
            self._presentation.text,
            parent,
            title=title,
            compact=compact,
            show_apply_button=show_apply_button,
            retain_runtime_on_close=retain_runtime_on_close,
            auto_fit=auto_fit,
            show_settings_button=show_settings_button,
            hide_native_toggles=hide_native_toggles,
            inline_label=inline_label,
        )

        # Ensure canvas applyRequested emits restored canonical text
        try:
            self.canvas.applyRequested.disconnect()
        except TypeError:
            pass
        self.canvas.applyRequested.connect(lambda: self.applyRequested.emit(self.text()))
        if self._apply_btn is not None:
            try:
                self._apply_btn.clicked.disconnect()
            except TypeError:
                pass
            self._apply_btn.clicked.connect(lambda: self.applyRequested.emit(self.text()))

        if self._presentation.aliases:
            self.setKnownAliases(self._presentation.aliases)
        if self._scale_default != 100:
            self.setFontScale(self._scale_default)

    def _on_canvas_changed(self) -> None:
        visible = (
            self.canvas.engine.to_latex()
            if self._latex_output
            else self.canvas.engine.to_datenburg()
        )
        restored = self._presentation.restore(visible, mathematical=True)
        self._sync_undo_button()
        self._value = visible
        if restored != self._canonical_value:
            self._canonical_value = restored
            self.textChanged.emit(restored)

    def text(self) -> str:
        return self._canonical_value

    def setText(self, value: str) -> None:  # noqa: N802
        cleaned = str(value or "")
        if cleaned == self._canonical_value:
            return
        self._canonical_value = cleaned
        self._presentation = self._presentation_cls(cleaned)
        visible = self._presentation.text
        self._value = visible
        self.setKnownAliases(self._requested_aliases)
        self.canvas.engine.set_value(visible)
        self.canvas.reset_local_undo()
        self.canvas._rebuild_layout()
        self.canvas.update()
        self._sync_undo_button()
        self.textChanged.emit(cleaned)

    def appendText(self, value: str) -> None:  # noqa: N802
        self.setText(f"{self._canonical_value}{str(value or '')}")

    def setKnownAliases(self, aliases: Iterable[str]) -> None:  # noqa: N802
        cleaned = list(
            dict.fromkeys(
                self._public_definition_text(str(alias)).strip() for alias in (aliases or ())
            )
        )
        self._requested_aliases = [alias for alias in cleaned if alias]
        merged = list(
            dict.fromkeys([*self._requested_aliases, *list(self._presentation.aliases)])
        )
        super().setKnownAliases(merged)

    def setMathFontProfile(self, profile: str) -> None:  # noqa: N802
        super().setMathFontProfile(self._normalize_font_profile(profile))

    def setFontScale(self, scale: int) -> None:  # noqa: N802
        super().setFontScale(self._normalize_font_scale(scale))

    def adjustFontScale(self, direction: int) -> None:  # noqa: N802
        self.setFontScale(self._font_scale + (int(direction) * int(self._scale_step)))
