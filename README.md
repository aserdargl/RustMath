# RustMath

[Türkçe](README.tr.md)

**RustMath** is a pure **Rust** mathematical engine for parsing, editing, typesetting, symbolically solving, numerically analyzing, plotting, and formally verifying mathematics with **Lean 4 / Mathlib**.

It is designed as a modular library suite (`crates/`) with zero UI or I/O in its core, accompanied by Python (PyO3) and WebAssembly bindings, a CLI tool, and a native C++/Qt 6 desktop studio.

---

## What RustMath Does

* **Structural Math AST & Parsing (`rustmath-core`)**
  * Fault-tolerant LaTeX parser (`parse_latex`) with macro expansion (`\newcommand`, `\def`, `\DeclareMathOperator`), chemistry (`\ce`), SI units (`\SI`, `\qty`), matrices, piecewise (`cases`), and multiline `align`/`gather` environments.
  * ASCII / formula parser (`parse_auto`, `try_parse_datenburg_formula`) supporting scientific notation, indexing (`A[i, j]`), `array(...)`, `piecewise(...)`, `integral(...)`, `sum(...)`.
  * Span-accurate live diagnostics (`diagnose_latex`) with brace/delimiter matching, unit-consistency checks, and Levenshtein "did you mean" command suggestions.
* **Multi-Format Export & Code Generation**
  * **Publishing:** LaTeX, MathML, Microsoft Word OMML (`to_omml`, `to_clipboard_html_mathml`), Typst, AsciiMath, and natural-language accessible speech (`to_speech_en`, `to_speech_tr`).
  * **Codegen (`generate_code`):** Translates expressions, integrals, sums/products, matrices, and piecewise functions to **Rust**, **Python (NumPy/SciPy)**, **SymPy**, **C/C++**, **MATLAB/Octave**, **JavaScript/TypeScript**, **Excel**, **Wolfram**, and **Datenburg**.
* **Exact vs. Approximate Evaluation**
  * `evaluate_latex` returns a `Number` distinguishing `Number::Exact(Rational)` from `Number::Approx(f64)`.
  * Arbitrary-precision integers (`BigInt`), exact rationals (`BigRational`), arbitrary-precision decimals (`BigFloat`), and exact symbolic radical values (`SymbolicValue`) avoid hidden floating-point rounding and overflow.
* **Symbolic CAS, Algebra & Calculus**
  * Expression simplification (with `AssumptionContext` rules like `Positive`, `Integer`, `Even`/`Odd`), differentiation, step-by-step solutions (`simplify_steps`, `differentiate_steps`, `solve_equation_steps`, `solve_inequality_steps`).
  * Symbolic integration (substitution, partial fractions, Hermite reduction, special integrals `erf`, `Si`, `Ei`), limits (L'Hôpital), Taylor & Laurent series, gradient, Jacobian, Hessian, divergence, curl, Laplacian.
  * Univariate & multivariate polynomial algebra (`UniPoly`, `MultiPoly`, factoring, GCD, partial fractions) and arbitrary-precision **Gröbner bases** (`groebner_basis`, `groebner_basis_with_order` with `Lex` / `Grevlex`, `solve_poly_system`).
* **Numerical Analysis, Linear Algebra & Engineering**
  * Dense `Matrix` (determinant, inverse, RREF, rank, LU, Cholesky, QR, SVD, pseudoinverse, eigenvalues) and exact `RationalMatrix` / `BigRationalMatrix` + integer **Hermite** & **Smith** Normal Forms.
  * Adaptive **RK45** ODE solver (with event detection), stiff **TR-BDF2** ODE solver, nonlinear system solver, Levenberg-Marquardt curve fitting, interval arithmetic (`Interval`, root isolation).
  * Complex arithmetic (`eval_complex`), number theory (`gcd`, `is_prime`, `euler_totient`, `mod_inverse`, `binomial`), statistics (`linear_regression`, `normal_cdf`, `normal_quantile`, etc.), dimensional analysis & SI unit conversion (`eval_quantity`), and reactive cascading worksheets (`MathWorksheet`).
* **2D TeX Typesetting & Rendering (`rustmath-layout`)**
  * TeX-inspired 2D box layout, line breaking, pixel-accurate `hit_test(x, y) -> Cursor`, and OpenType `MATH` table support (`OpenTypeMathFont`).
  * Exports vector **SVG** (text or font-independent `<path>` outlines), **PNG** (`tiny-skia`), **PDF 1.4** (`FlateDecode` + `ActualText`), and **Markdown+Math HTML** documents.
* **Word-Style WYSIWYG Editor (`rustmath-editor`)**
  * Cursor-based structural editing (`MathEditor`): placeholder auto-replacement, `/` smart fraction creation, `^`/`_` scripts, `\` command search, matrix cell navigation, undo/redo.
* **2D & 3D Plot Sampling (`rustmath-plot`)**
  * Discontinuity/asymptote/hole detection, root & extremum detection for 2D curves, plus 3D surfaces, marching-squares contours, parametric 3D curves/surfaces, vector fields, RK4 streamlines, and implicit surface nets.
* **Lean 4 / Mathlib Bridge (`rustmath-core` + `rustmath-lean`)**
  * Bidirectional translation (`to_lean4`, `parse_lean4`), exact value/identity/derivative/number-theory theorem generation, `calc` proof export (`steps_to_lean4_calc`), and live verification via a persistent `lake env lean --server` LSP session (`verify_lean4_code`).
  * Approximate (`f64`) results are rejected by `lean4_value_theorem` (`LeanExportError::Approximate`) so rounded floats are never presented as exact theorems.

---

## Repository Structure

### Libraries (`crates/`)

| Crate | Purpose | Key Dependencies |
|---|---|---|
| **`rustmath-core`** | Headless math AST, parsers, exporters, codegen, CAS, exact/big arithmetic, algebra, numerics, Lean 4 translator | `serde` |
| **`rustmath-layout`** | TeX-inspired 2D layout, `hit_test`, OpenType `MATH`, SVG / PNG / PDF / HTML renderers | `rustmath-core`, `ttf-parser`, `tiny-skia`, `flate2` |
| **`rustmath-editor`** | Word-style structural WYSIWYG formula editor (`MathEditor`) | `rustmath-core` |
| **`rustmath-plot`** | Numeric sampling for 2D curves and 3D surfaces/fields (optional `carbonplot` feature) | `rustmath-core`, `serde_json` |
| **`rustmath-lean`** | Runs local Lean 4 / Mathlib (`elan`/`lean`/`lake`) on generated Lean code | `rustmath-core`, `serde_json` |
| `rustmath-py` | Python (PyO3) native extension (`rustmath_py`) | all workspace crates, `pyo3` |
| `rustmath-wasm` | WebAssembly (`wasm-bindgen`) bindings & browser playground | `rustmath-core`, `rustmath-editor`, `rustmath-layout`, `rustmath-plot` |

### Applications (`apps/`)

| App | Purpose |
|---|---|
| **`rustmath-cli`** | Command-line formula translator, evaluator, CAS solver, and SVG/PNG/PDF renderer |
| **`rustmath-qt`** | RustMath Studio desktop app (C++ Qt 6 Widgets + Rust FFI) |

---

## Quick Start

### Using in a Rust Project

```toml
[dependencies]
rustmath-core = { git = "https://github.com/aserdargl/RustMath" }
rustmath-layout = { git = "https://github.com/aserdargl/RustMath" } # for SVG/PNG/PDF rendering
rustmath-editor = { git = "https://github.com/aserdargl/RustMath" } # for interactive editing
rustmath-plot = { git = "https://github.com/aserdargl/RustMath" }   # for 2D/3D sampling
rustmath-lean = { git = "https://github.com/aserdargl/RustMath" }   # for live Lean 4 verification
```

Example: exact evaluation and Lean 4 theorem generation:

```rust
use std::collections::HashMap;
use rustmath_core::{evaluate_latex, lean4_value_theorem};
use rustmath_lean::verify_lean4_code;

let src = r"\frac{1}{3}+\frac{1}{6}";
let value = evaluate_latex(src, &HashMap::new()).unwrap(); // Number::Exact(1/2)
let lean = lean4_value_theorem(src, &value, "halves").unwrap();
let result = verify_lean4_code(&lean); // `available: false` if Lean is not installed
```

### Building & Running Tests

```powershell
# Run all pure-Rust library and CLI tests
cargo test

# Run live Lean 4 + Mathlib integration tests (requires local elan/lean + Mathlib project)
cargo test -p rustmath-lean -- --ignored

# Run clippy lints
cargo clippy --workspace --exclude rustmath-qt --all-targets -- -D warnings

# Generate API documentation
cargo doc --workspace --exclude rustmath-qt --no-deps --open
```

### CLI Examples

```powershell
cargo run -p rustmath-cli -- --to rust "\frac{\sin(x) + x^2}{2}"
cargo run -p rustmath-cli -- --to python "\int_{0}^{3} x^2 dx"
cargo run -p rustmath-cli -- --to matlab "\begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}"
cargo run -p rustmath-cli -- --to word "\frac{-b \pm \sqrt{b^2 - 4ac}}{2a}"
cargo run -p rustmath-cli -- --to eval --var x=3 "x^2 + 2x + 1"
cargo run -p rustmath-cli -- --to exact "\frac{1}{3} + \frac{1}{6}"
cargo run -p rustmath-cli -- --to svg "\sqrt{x^2 + 1}"
```

### Qt Studio, Python & WebAssembly

```powershell
# RustMath Studio (requires Qt 6 SDK; set RUSTMATH_QT_SDK or QT_DIR if not auto-detected)
cargo run -p rustmath-qt

# Python extension (PyO3)
cargo build --release --manifest-path crates/rustmath-py/Cargo.toml

# WebAssembly target
cargo build --release --manifest-path crates/rustmath-wasm/Cargo.toml --target wasm32-unknown-unknown
```

**Notes on optional features:**
* `rustmath-layout` supports `--features embedded-font` if you place an OFL-licensed `STIXTwoMath-Regular.otf` in `crates/rustmath-layout/assets/`. By default, `OpenTypeMathFont::from_embedded_or_system()` auto-discovers installed system math fonts (STIX Two Math, Latin Modern Math, Cambria Math, DejaVu Math).
* `rustmath-lean` does not bundle Lean 4; install `elan`/`lean` and point `RUSTMATH_LEAN_PROJECT` to a Lake/Mathlib project directory for live verification.

---

## License

Licensed under the [MIT License](LICENSE).
