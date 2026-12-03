"""Standalone PyQt6 demo verifying RustMathFormulaEditor as a drop-in Datenburg widget."""

from __future__ import annotations

import sys

from PyQt6.QtWidgets import (
    QApplication,
    QLabel,
    QMainWindow,
    QPlainTextEdit,
    QVBoxLayout,
    QWidget,
)

from rustmath_qt import RustMathFormulaEditor


def main() -> int:
    app = QApplication(sys.argv)
    win = QMainWindow()
    win.setWindowTitle("RustMath × Datenburg PyQt6 Widget Demo")
    win.resize(900, 540)

    central = QWidget(win)
    layout = QVBoxLayout(central)

    editor = RustMathFormulaEditor(
        "sigma = (F_max * L) / (E * I) + integral(x**2, x, 0, 3)",
        central,
        title="Datenburg Equation",
        show_apply_button=True,
    )
    editor.setKnownAliases(["E", "I", "L", "F_max", "sigma", "nu"])
    editor.setFormulaCompletions(
        [
            {"label": "F_max", "insert": "F_max", "detail": "Max Tensile Force [N]", "category": "Definition"},
            {"label": "E", "insert": "E", "detail": "Young's Modulus [MPa]", "category": "Definition"},
            {"label": "nu", "insert": "\\nu", "detail": "Poisson's Ratio [-]", "category": "Definition"},
        ]
    )
    layout.addWidget(editor)

    out = QPlainTextEdit(central)
    out.setReadOnly(True)
    layout.addWidget(QLabel("Canlı Çıktılar (Datenburg / LaTeX / Rust / Python / MATLAB):", central))
    layout.addWidget(out)

    def refresh(_val: str = "") -> None:
        lines = [
            f"Datenburg : {editor.toCode('datenburg')}",
            f"LaTeX     : {editor.toCode('latex')}",
            f"Rust      : {editor.toCode('rust')}",
            f"Python    : {editor.toCode('python')}",
            f"SymPy     : {editor.toCode('sympy')}",
            f"MATLAB    : {editor.toCode('matlab')}",
            f"Excel     : {editor.toCode('excel')}",
        ]
        out.setPlainText("\n".join(lines))

    editor.textChanged.connect(refresh)
    refresh()

    win.setCentralWidget(central)
    win.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
