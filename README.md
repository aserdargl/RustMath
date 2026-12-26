# RustMath

Version 0.3.0 adds affine sinc and log1p primitives, repeated integration for pure derivatives of orders 3–8, exact global certificates for separable polynomials and certified real atan2 across all quadrants. Ctrl+Shift+Z now redoes an edit. Only the cursor region repaints on blink.


[Türkçe](README.tr.md)

Use RustMath to evaluate LaTeX, differentiate expressions and render equations in a Rust application. In a teaching app, for example, you can keep a student’s fraction exact and typeset the same expression for a worksheet.

## Automatic solver

Run `cargo run -p rustmath-cli -- --to universal "x^5-x-1=0"` or select **Otomatik** in the Qt CAS tools. The [solver](crates/rustmath-universal/README.md) reports the selected method, status, evidence and conditions. Check the status before using a result. A local minimum or a bounded root search can yield a partial answer. Python and WASM expose `solve_universal_json(input)`.

The [second solver package](crates/rustmath-universal/README.md#ikinci-geliştirme-paketi) adds parameter cases for real linear and quadratic equations, bounded root searches, intersecting inequalities, rectangular linear systems, directional limits, improper integrals, ODE initial conditions and bounded extrema. Try `solve(sin(x)=0,x,314,315)`, `ode(y'=y,y(0)=2)` or `global_minimize(2*x^2-3*x,x,-2,2)`.

The [solver guide](crates/rustmath-universal/README.md) includes polynomial-phase quadrature, nonlinear initial value systems, time-dependent polynomial boundary data and exact global minimum certificates for convex quadratic programs.

The [third solver package](crates/rustmath-universal/README.md#üçüncü-geliştirme-paketi) adds matrix programs, multivariable derivatives and limits, series and transforms. Try `jacobian(x+y;x*y,x,y)`. For supported polynomials the solver independently counts real roots and returns rational isolating intervals in `root_intervals`.

The [fourth solver package](crates/rustmath-universal/README.md#dördüncü-geliştirme-paketi) checks candidate results independently, isolates roots of supported polynomials up to degree 32 and reports value bounds in `enclosure` for selected integrals and extrema.

The [fifth solver package](crates/rustmath-universal/README.md#beşinci-geliştirme-paketi) adds factoring, expansion, partial fractions, sets, units, vector calculus, probability and statistics to the shared API. Try `units(12 [kN] / 300 [mm^2] -> [MPa])` or `sample_variance([1,2,3])`.

[Solver packages 6–8](crates/rustmath-universal/README.md#altıncı-geliştirme-paketi) cover differential systems, selected inhomogeneous PDEs, constrained optimization, certified decimals, and cancellable browser jobs. Try `certified(1/8,2,half_even)`.

## Your first calculation

In a project with Rust 2024 support, run this command and put the example in `src/main.rs`. This example runs without Qt, Python or Lean.

```sh
cargo add rustmath-core --git https://github.com/aserdargl/RustMath --tag v0.3.0
```

```rust
use rustmath_core::{evaluate_latex, Number, Rational};

fn main() -> Result<(), String> {
    let value = evaluate_latex(r"\frac{1}{3}+\frac{1}{6}", &Default::default())?;
    assert_eq!(value, Number::Exact(Rational::new(1, 2).unwrap()));
    println!("{value:?}");
    Ok(())
}
```

Run `cargo run` to check that the result is exactly **1/2**. Handle `Number::Approx` separately when your application accepts approximate results.

---

## Engineering in Qt

Open **Mühendislik** in the left panel. Pick one of 17 operations across six areas, edit the example and select **Hesapla**. Separate values with spaces and rows with semicolons. The UI uses one-based indexing and the Rust API uses zero-based indexing. Copy the selected result or insert up to 256 elements as a new independent equation using **Yeni satıra ekle**.

## Result precision in Studio

Choose **Basamak** in the Paper section to set the number of significant digits shown in results (automatic, 3–50). Only the display is rounded: later rows continue with the full value, and exact results such as `1/3` stay exact. More than 15 digits appear only where the certified evaluator can prove them. Integrals, units, complex numbers and matrices stop at 15. In Rust, set `evaluation_scope::Scope::digits`. On the command line, use `--to decimal --digits N`, where `N` counts decimal places.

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
* **Differential Equations, Transforms & Special Functions**
  * `dsolve` for first- and higher-order equations and linear systems (Airy, Bessel, Legendre and Jacobi solutions included), `ode::series` for Frobenius and Taylor series, `pde::pdsolve` for transport, heat, wave, Laplace and Poisson problems, with sources and time-dependent, flux or Robin boundary data on an interval.
  * Laplace, Fourier, Z, Mellin and Hankel transforms with inverses where tabulated, plus FFT and convolution.
  * One-variable and multivariable limits, multiple and contour integrals, dilogarithm and elliptic antiderivatives, closed forms of definite integrals and series (`calculus::closed_form`).
  * Matrices as values (`A := …; A^{-1}B`, exact eigenvalues, Jordan form, matrix functions), sets and intervals.
  * `evaluate_decimal_certified` returns proven digits for elementary functions, `Γ`, `erf`, `Si`, `Ci`, `Ei`, `ζ`, Bessel and Airy functions.
  * Known limits of the engine are listed in [docs/ROADMAP.md](docs/ROADMAP.md).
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
| **`rustmath-units`** | Units, SI dimensions, conversion and quantities; independent of the math engine | `serde` |
| **`rustmath-core`** | Headless math AST, parsers, exporters, codegen, CAS, exact/big arithmetic, algebra, numerics, Lean 4 translator | `rustmath-units`, `serde` |
| **`rustmath-layout`** | TeX-inspired 2D layout, `hit_test`, OpenType `MATH`, SVG / PNG / PDF / HTML renderers | `rustmath-core`, `ttf-parser`, `tiny-skia`, `flate2` |
| [`rustmath-engineering`](crates/rustmath-engineering/README.md) | Sparse linear systems, tensors, LP/MILP, computational geometry, graph algorithms and local differential geometry | `rustmath-core`, sprs, ndarray, microlp, spade, parry3d-f64, petgraph |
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
rustmath-core = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" }
rustmath-layout = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" } # for SVG/PNG/PDF rendering
rustmath-editor = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" } # for interactive editing
rustmath-plot = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" }   # for 2D/3D sampling
rustmath-lean = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" }   # for live Lean 4 verification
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
cargo run -p rustmath-cli -- --to region "x^2+y^2<1; y>x"
cargo run -p rustmath-cli -- --to random "X~Normal(mu,sigma); E(X^2); Var(X)"
cargo run -p rustmath-cli -- --to units "12 [kN] / 300 [mm^2] -> [MPa]"
cargo run -p rustmath-cli -- --to units --unit km/h "12 [m/s]"
cargo run -p rustmath-cli -- --to uncertainty "F/(w*h); F=100±2 [N]; w=5.0±0.1 [mm]; h=2.0±0.05 [mm]; birim=MPa"
cargo run -p rustmath-cli -- --to codegen "sin(x*y)*exp(x*y); dil=cpp"
cargo run -p rustmath-cli -- --to integrate --check --time-limit 10 "x^2 e^x"
```

### Textbook algebra and calculus

| CLI input | Result |
| --- | --- |
| `--to simplify "(a+b)^2-a^2-2ab-b^2"` | `0` |
| `--to factor "x^4-y^4"` | `(x-y)(x+y)(x²+y²)` |
| `--to closed "\sum_{n=1}^\infty\frac{\cos n}{n}"` | `-ln(2 sin(1/2))` |
| `--to eval "\int_0^3\frac{1}{(x-1)^{2/3}}dx"` | `3(1+∛2)` |
| `--to limit --point inf "sqrt(4x^2+x)-2x"` | `1/4` |
| `--to factor "ab+ac+db+dc"` | `(a+d)(b+c)` |
| `--to limit --point inf "sqrt(x^2+3x)-x"` | `3/2` |
| `--to sets "\{x \mid x^2<4\}"` | `(-2,2)` |
| `--to steps-solve "sqrt(x+3)=x-3"` | `x=6` after checking the sign of the right side |
| `--to dsolve "y''+4y=delta(x-1)"` | The homogeneous solution plus `heaviside(x-1) sin(2(x-1))/2` |

The plain-text algebra commands `simplify`, `expand` and `factor` use `parser::parse_algebra`. They read adjacent letters from `a`–`d` and `x`–`z` as factors. Worksheets retain their identifier rules. Use explicit multiplication for portable input.

Limits use one-sided branches, growth comparisons and a work budget. For positive `a,b`, `(a^x-b^x)/x → ln(a)-ln(b)` at zero. The oscillation test uses two sequences for a continuous phase tending to infinity with a nonvanishing amplitude. Unresolved cases can return `karar verilemedi`.

Definite integrals check denominator zeros before endpoint subtraction, including on infinite intervals. Local powers account for numerator zeros. A nonintegrable pole gives `ıraksak` even when a symmetric principal value exists. Integrable singularities can be split for tanh-sinh quadrature. A restriction printed after `+ C` preserves excluded points. Oscillating tails with an algebraic amplitude, such as `sin(x)^2/x^2`, are summed by half periods; tails that do not decay are reported as divergent.

`eval` and `closed` give finite sums of `k^p` from 1 to a symbolic nonnegative integer `n` for `0 ≤ p ≤ 8`. Geometric sums from 0 or 1 include `r=1`. Local series division handles removable quotients such as `sin(x)/x`. For real `s>0` and positive numeric `c`, the Laplace transform of `ln(ct)` is `(ln(c)-γ-ln(s))/s`.

**Input conventions.** `\sin^{-1}(x)`, `\cos^{-1}(x)` and `\tan^{-1}(x)` now mean inverse functions. Write `1/\sin(x)` or `(\sin(x))^{-1}` for a reciprocal in older documents. `\sin^2(x)` remains a square. Units are written only in a unit box (see below).

### Units

Write a unit in a box right after its number. Every letter outside a box is a variable, so `m = 3 [kg]` never changes `5 [m]`.

| Where | How |
|---|---|
| Studio | press `[` after a number, or use the `5 kN` button under Algebra; `]` or Space leaves the box |
| Text and command line | `300 [mm^2]` |
| LaTeX | `300\,\unit{mm^2}`, `\qty{300}{mm^2}` or `\SI{300}{mm^2}` |
| Unit of the result | `F/A -> [MPa]`, or the `→ MPa` button in Studio |

```text
F = 12 [kN]
A = 300 [mm^2]
F/A -> [MPa]        40 MPa
5 [m] + 1 [s]       error: incompatible dimensions
```

- The box belongs to its number: `F / 300 [mm^2]` divides by 300 mm². Powers go inside the box.
- After a variable or a closing parenthesis, `[ ]` is still an index or a matrix. Write `x * 1 [kN]` to give a plain number a unit and `F / 1 [kN]` to remove one, for example in an empirical formula.
- `20 [°C]` is a temperature reading and `20 [Δ°C]` a difference. `[C]` is coulomb and `[F]` is farad.
- Without `->` a computed result is shown in SI units, for example `40000000 Pa`.
- Equations and integrals accept units: `F/(300 [mm^2]) = 40 [MPa]` gives `F = 12000 N`. If the unit of the unknown cannot be determined, the title of the solution says so.
- Generated code computes in SI units. Lean does not prove expressions with units; the export marks each unit with `sorry`.
- Unit boxes are newer than the `v0.2.0` tag. `300 mm^2` without a box is no longer read as a quantity.

`rustmath-units` holds the units and dimensions and does not depend on the math engine. The engine computes with plain SI numbers, and dimensions are checked separately.

### Directed ODE events

`solvers::solve_ode_rk45_with_directed_events` filters rising and falling crossings in integration order. It uses quartic dense output and locates at most one bracketed crossing per accepted step. Multiple crossings inside a step can be missed.

### CarbonPlot and downloadable bundles

In this source tree, the optional `carbonplot` feature of `rustmath-plot` uses [CarbonPlot v0.3.0](https://github.com/aserdargl/CarbonPlot/releases/tag/v0.3.0) to prepare 2D charts and 3D scenes. Run `cargo test --locked -p rustmath-plot --features carbonplot` to exercise both paths.

For releases packaged with this workflow, extract the Windows ZIP or Linux tar.gz archive. The extracted directory contains the CLI and a browser demo. Start a local HTTP server from that directory and open the address below. Python only serves the files.

```sh
python -m http.server 8000 --bind 127.0.0.1 --directory playground
```

[http://127.0.0.1:8000/](http://127.0.0.1:8000/)

To assemble a bundle from source, use Python 3.11+, Node.js 24 and the wasm-bindgen CLI matching the WASM lockfile.

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version "=0.2.130" --locked --bin wasm-bindgen
cargo build --locked --release -p rustmath-cli
cargo build --locked --release --manifest-path crates/rustmath-wasm/Cargo.toml --target wasm32-unknown-unknown
python tools/package_release.py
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
* `rustmath-layout` embeds [STIX Two Math](crates/rustmath-layout/assets/OFL.txt) by default. Set `default-features = false` to use system discovery instead.
* `rustmath-lean` does not bundle Lean 4; install `elan`/`lean` and point `RUSTMATH_LEAN_PROJECT` to a Lake/Mathlib project directory for live verification.
* A Lean check that runs longer than 600 seconds is stopped and reported as unverified. Set `RUSTMATH_LEAN_TIMEOUT_SECS` to change the limit.
* Studio saves the open sheets every 15 seconds and on close, and restores them at the next start. On Windows the file is `%APPDATA%\RustMath\Studio\session.json`; set `RUSTMATH_SESSION_FILE` to use another file. A second open window gets its own file.

---

## Evaluation and verification

- `simplify` retains fractions with potentially zero denominators. Pass a `NonZero` assumption to `simplify_with_assumptions` when justified. If you use `simplify_algebraic` for formal cancellation, track the original domain separately.
- `Rational::from_decimal("1e-13")` reads source digits directly and can return `None` outside the fixed-width range. Real `eval` returns an error for non-finite results.
- `eval_batch` reuses a parsed expression across samples. Python's `rustmath_py.evaluate_batch("a/x", "x", [-1, 0, 1], {"a": 2})` returns `[-2.0, None, 2.0]`. The WebAssembly export `evaluate_batch_json` accepts JSON text for the last argument and returns a JSON array with `null` at undefined points.
- RK45 and TR-BDF2 report an error when the step budget expires before reaching the endpoint. Numerical limit and root searches remain approximate.
- `rustmath-cli --to lean4-verify-value "1/3+1/6"` checks an exact result using Mathlib. Exit codes are 0 for success, 2 for invalid or approximate inputs and 3 for unverified claims. With a preconfigured `LEAN_PATH`, set `RUSTMATH_LEAN_MODE=stdin` to invoke the compiler directly.
- A result counts as verified only when the code proves a finished theorem from Lean's standard axioms. Code with `sorry`, its own `axiom` or no theorem is reported as unverified.
- Expressions deeper than 400 levels, such as a sum of more than 400 terms, return an error instead of exhausting the stack. Split them into parts.
- Celsius and Fahrenheit values are temperature points: `20 degC` is 293.15 K. Write a temperature difference in kelvin, as in `20 degC + 5 K`.
- Units are read only from unit boxes: after `m = 15 [kg]`, `12 [m/s]` is metres per second and `2*m` is 30 kg.
- `MathWorksheet` passes rows with matrix algebra, sums, calculus or functions of several variables to the scope engine that Studio uses. An undefined name stays an error in `MathWorksheet`, while Studio keeps it symbolic.
- Evaluating a selected part of a formula in the editor replaces that part by its value. The selection stays unchanged if this would alter the formula, as for `1+2` in `1+2*4`.
- `--time-limit 10` stops a command after ten seconds with exit code 4 and no partial result. In a program, use `limits::run` with a `Cancel` flag.
- [`tools/oracle`](tools/oracle) compares random questions with SymPy, mpmath, python-flint and SciPy, and measures the Rubi integration set. Install those packages in a separate Python environment, build `cargo build --release -p rustmath-core --example oracle`, then run `python tools/oracle/check.py target/release/examples/oracle.exe --count 6000`.

Run the [reliability tests](crates/rustmath-core/tests/reliability.rs) with `cargo test -p rustmath-core --test reliability`.

## Precision, symbolic proofs and local optimization

```sh
rustmath-cli --to decimal --digits 500 "sqrt(2)"
rustmath-cli --to decimal --digits 2 --rounding half-even "1.005"
rustmath-cli --to lean4-simplify --conditional "x/x"
rustmath-cli --to lbfgs --var x=2 --var y=2 --constraint "x^2+y^2<=1" "(x-3)^2+(y-4)^2"
rustmath-cli --to lean4-diff --wrt x "x^3+sin(x)"
rustmath-cli --to lbfgs --var x=-1.2 --var y=1 "(1-x)^2+100*(y-x^2)^2"
rustmath-cli --to bfgs --var x=0 --bounds x=-2,2 "(x-4)^2"
cargo bench --locked -p rustmath-core --bench performance
```

- `evaluate_decimal` reads strings and returns a string with 0–10,000 fractional places (default 50 in the CLI). It combines rational arithmetic with extra working digits for transcendental functions. Use `--rounding half-even` for ties to even or the default `half-away`. Exact rational results and direct square roots of rationals use integer midpoint comparisons. Other expressions require stable rounding at increasing precision. This is a heuristic for transcendental functions. Python accepts `rounding="half-even"` and WASM provides `evaluate_decimal_rounded(input, digits, vars_json, rounding)`. Python accepts a dictionary of string values and WASM accepts the equivalent JSON text.
- `lean4-simplify`, `lean4-expand`, `lean4-factor`, `lean4-diff` and `lean4-integrate` check equalities or derivatives in Mathlib. Integration checks the derivative of the computed primitive. Inspect `result.verified`. The translator accepts a subset of total real expressions with multi-letter and Greek variables, natural powers, nonzero constant denominators, sin, cos, arctan and exp (also written `e^x`). Denominators that are visibly positive, such as `1+x^2`, need no hypothesis. With `--conditional`, division, ln, sqrt and tan can introduce explicit hypotheses. Check the returned `hypotheses` against your domain before using the result. Run `cargo test -p rustmath-lean --test symbolic -- --include-ignored` with Mathlib installed.
- `minimize` takes a cost and gradient callback. `minimize_formula` differentiates once per variable. Both methods use projected Armijo search with optional box bounds. Check `minimum.reason` for `ProjectedGradient`. Stationarity does not establish global optimality. Python exposes `minimize_json(source, names, initial, bounds=None, method="lbfgs", constraints=None)`.
- Repeat `--constraint` to combine smooth equalities and inequalities using `=`, `<=` and `>=`. The augmented Lagrangian solver reports `Stationary` only when the maximum violation, complementarity and projected Lagrangian gradient meet tolerance. Multipliers and residuals follow input order with inequalities normalized to nonpositive residuals. Nonconvergence does not prove infeasibility.
- [Benchmarks](crates/rustmath-core/benches/performance.rs) report per-operation nanoseconds over 21 warmed batches. Lean measures theorem construction only. Rosenbrock uses an analytic gradient callback.

## Fonts, optimization and verification

```sh
rustmath-cli --to svg --math-font "STIX Two Math" "x^2+1"
rustmath-cli --to lbfgs --var x=0 --bounds x=-5,5 --starts 12 --scale "(x^2-4)^2"
rustmath-cli --to de --bounds x=-5,5 --starts 48 "(x^2-4)^2"
rustmath-cli --to decimal --certified --digits 2 --rounding half-even "1.005+sin(1)/10^70"
rustmath-cli --to lean4-limit --wrt speed --point 2 "speed^2+1"
rustmath-cli --to lean4-definite --wrt x --point 0,2 "x^2"
rustmath-cli --to lean4-dsolve --ic "y(0)=1" "y' = y^2"
```

- `--math-font` accepts known family names or an OpenType MATH file for SVG, PNG and PDF. Use `OpenTypeMathFont::from_family` or `from_file` with a per-document `SvgRenderCache::set_math_font`. Python editors expose `set_math_font(path)` and `select_math_family(name)`. Qt preserves the existing Cambria preference.
- BFGS and L-BFGS keep the initial point and require finite bounds for extra starts. `--scale` uses bound widths or initial magnitudes and initial constraint gradients. Python accepts extra starts via `minimize_json(..., starts=[[1.0], [2.0]], scale=True, workers=2)`. Residuals and multipliers retain original units. Stopping norms use scaled units. Inspect `report.trials` and `converged_range` for sensitivity to initialization. Differential evolution (`de`) uses finite box bounds only, at least four candidates (default 48), 150 generations and seed 42. Neither method guarantees global optimality.
- Standard mode remains the default. Use `evaluate_decimal_certified` in Rust or WASM and `evaluate_decimal(..., certified=True)` in Python. Beyond exact cases, closed intervals use outward rounding and bounded series remainders for exponential, logarithmic and trigonometric functions. Both endpoints must round identically. Unsupported inputs, resource limits and unresolved ties after 256 guard digits return errors.
- `lean4-dsolve` solves a scalar ODE and proves that the explicit solution, its derivatives and every `--ic` value satisfy the problem. Domain conditions are returned in `hypotheses`. The proof does not cover uniqueness or completeness of the solution family. Implicit solutions, linear systems and special functions such as Airy and Bessel are refused with exit code 2.
- Lean also translates sinh, cosh and simple piecewise comparisons with an unconditional final branch. Limit and definite integral proofs require a single variable and integer points, using continuity and a primitive respectively. Check `result.verified`. The [Mathlib workflow](.github/workflows/mathlib.yml) runs manually or on relevant pull requests.

## License

Licensed under the [MIT License](LICENSE).

[STIX Two Math](https://github.com/google/fonts/tree/main/ofl/stixtwomath) · [SIL Open Font License 1.1](crates/rustmath-layout/assets/OFL.txt)
