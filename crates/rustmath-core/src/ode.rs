//! Symbolic Ordinary Differential Equation (ODE) solver.
//!
//! Supports:
//! 1. First-order ODEs: separable, linear (integrating factor), exact (and integrating factors
//!    `μ(x)` / `μ(y)`), Bernoulli, homogeneous `y' = F(y/x)`, Riccati (guessable particular
//!    solution), and Clairaut.
//! 2. Linear constant-coefficient ODEs of arbitrary order: exact/square-free characteristic
//!    polynomial root finding (real, repeated, and complex conjugate roots), non-homogeneous
//!    particular solutions via undetermined coefficients (with resonance multiplication `x^s`)
//!    and variation of parameters (fallback for 2nd order).
//! 3. Cauchy–Euler equations `c_n x^n y^{(n)} + ... + c_1 x y' + c_0 y = f(x)` (homogeneous
//!    and non-homogeneous).
//! 4. Initial value problems (IVPs): linear system solve for `C_1, ..., C_n` as well as
//!    1st-order nonlinear constant determination.
//! 5. Constant-coefficient linear systems `X'(t) = A X(t)` via eigen-decomposition (real,
//!    repeated/defective, and complex conjugate eigenvalues in real form).
//! 6. Mandatory verification by symbolic differentiation + multi-point numerical substitution.
#![allow(
    // Dense numeric kernels index several arrays in lock-step; recursive symbolic helpers
    // thread context through many parameters.
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::only_used_in_recursion,
    clippy::question_mark
)]

use std::collections::{BTreeSet, HashMap};

use crate::ast::{MathList, Node};
use crate::calculus::{substitute, symbolic_integrate};
use crate::cas::{
    canonical_deriv_var, collect_vars, differentiate, eval, expr_to_latex, mathlist_to_expr,
    simplify, simplify_algebraic, split_deriv_var, Expr,
};
use crate::complex::{polynomial_roots_complex, Complex};
use crate::linalg::Matrix;
use crate::parser::parse_auto;
use crate::poly::{rational_to_expr, UniPoly};
use crate::rational::Rational;

pub mod delay;
mod liouville;
mod oscillator;
mod reductions;
pub mod series;
mod alternatives;
mod special;
pub mod systems;
pub use alternatives::AlternativeSolution;

const CLAIRAUT: &str = "Clairaut denklemi";

/// Result of a symbolic scalar ODE solve.
#[derive(Debug, Clone, PartialEq)]
pub struct OdeSolution {
    /// Solution equation (`y = ...` for explicit solutions, or `F(x, y) = C_1` for implicit).
    pub solution: Expr,
    /// Name of the method that produced the verified solution.
    pub method: String,
    /// Remaining free integration constants (`C_1`, `C_2`, ...), empty for a fully determined IVP.
    pub constants: Vec<String>,
    /// True if `solution` is an implicit relation `F(x, y) = const` rather than `y = f(x)`.
    pub is_implicit: bool,
    /// Solutions that `solution` does not contain: constant solutions lost by separating the
    /// variables, the envelope of a Clairaut family, or a second solution of the same initial
    /// value problem. The list covers first-order equations and need not be complete.
    pub alternatives: Vec<AlternativeSolution>,
}

impl OdeSolution {
    /// Returns the explicit RHS expression `f(x)` when `solution` is `y = f(x)`.
    pub fn rhs(&self) -> Option<&Expr> {
        if self.is_implicit {
            return None;
        }
        match &self.solution {
            Expr::Equation(_, rhs) => Some(rhs.as_ref()),
            other => Some(other),
        }
    }

    /// Formats the solution equation as LaTeX (`y = ...`).
    pub fn to_latex(&self) -> String {
        let mut out = expr_to_latex(&self.solution);
        for other in &self.alternatives {
            out.push_str(&format!(",\\quad\\text{{ayrıca}}\\quad {}", expr_to_latex(&other.solution)));
            if let Some(condition) = &other.condition {
                out.push_str(&format!("\\;\\left({}\\right)", expr_to_latex(condition)));
            }
        }
        out
    }
}

/// Result of a symbolic constant-coefficient linear ODE system `X'(t) = A X(t)`.
#[derive(Debug, Clone, PartialEq)]
pub struct OdeSystemSolution {
    /// Component solutions `[x_1(t), x_2(t), ...]`.
    pub solutions: Vec<Expr>,
    /// Name of the method that produced the verified solution.
    pub method: String,
    /// Remaining free integration constants (`C_1`, ..., `C_n`).
    pub constants: Vec<String>,
}

impl OdeSystemSolution {
    /// Formats the system solution as a LaTeX column vector equation.
    pub fn to_latex(&self) -> String {
        let rows: Vec<String> = self.solutions.iter().map(expr_to_latex).collect();
        format!(
            "\\mathbf{{x}} = \\begin{{pmatrix}} {} \\end{{pmatrix}}",
            rows.join(" \\\\ ")
        )
    }
}

/// Main public entry point for symbolic ODE solving.
///
/// - `equation`: an `Expr::Equation(lhs, rhs)` (or plain `Expr` treated as `expr = 0`)
///   containing `func` and its derivatives (`y'`, `y''`, `y'''`, `y^{(4)}`, etc.).
/// - `func`: dependent function name (e.g. `"y"`).
/// - `var`: independent variable name (e.g. `"x"` or `"t"`).
/// - `ics`: initial/boundary conditions `(x0, derivative_order, value)` such as
///   `(0.0, 0, 1.0)` for `y(0) = 1` and `(0.0, 1, 0.0)` for `y'(0) = 0`.
pub fn dsolve(
    equation: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
) -> Result<OdeSolution, String> {
    crate::calculus::big_stack(move || {
        alternatives::reject_shifted_argument(equation, func, var)?;
        let mut solved = dsolve_main(equation, func, var, ics)?;
        let residual = normalize_residual(&crate::calculus::products(equation, &[var]), func);
        let residual = reductions::differentials(residual, func, var)?;
        if max_deriv_order(&residual, func) == 1 {
            let general = || dsolve_main(equation, func, var, &[]).ok();
            solved.alternatives = alternatives::find(&solved, &residual, func, var, ics, general);
        }
        Ok(solved)
    })
}

fn dsolve_main(
    equation: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
) -> Result<OdeSolution, String> {
        if func.is_empty() || var.is_empty() {
            return Err("Fonksiyon ve bağımsız değişken adları boş olamaz.".into());
        }
        if func == var {
            return Err("Bağımlı fonksiyon ve bağımsız değişken aynı adda olamaz.".into());
        }
        for &(x0, _, val) in ics {
            if !x0.is_finite() || !val.is_finite() {
                return Err("Başlangıç koşulları sonlu gerçel sayılar olmalıdır.".into());
            }
        }

        let residual = normalize_residual(&crate::calculus::products(equation, &[var]), func);
        let residual = reductions::differentials(residual, func, var)?;
        let order = max_deriv_order(&residual, func);
        if order == 0 {
            return Err(format!(
                "Denklemde '{func}' fonksiyonuna ait türev terimi bulunamadı; diferansiyel denklem bekleniyordu."
            ));
        }

        // Track the most informative domain/IC error in case a method finds the general solution
        // but the requested initial condition is invalid (e.g. singular point x0 = 0).
        let mut ic_error: Option<String> = None;

        if let Some(result) = reductions::delayed(&residual, func, var, order, ics) {
            return result;
        }
        if order == 1
            && let Some(solution) =
                reductions::affine_argument(&residual, func, var, ics, &mut ic_error)
        {
            return Ok(solution);
        }

        // 1. First-order methods (try in textbook order)
        if order == 1
            && let Some(res) = try_first_order(&residual, func, var, ics, &mut ic_error) {
                return Ok(res);
            }

        // 2. Linear constant-coefficient ODE of any order
        if let Some(res) = try_linear_constant_coeff(&residual, func, var, order, ics, &mut ic_error) {
            return Ok(res);
        }

        // 3. Cauchy–Euler equations (order >= 2)
        if order >= 2
            && let Some(res) = try_cauchy_euler(&residual, func, var, order, ics, &mut ic_error) {
                return Ok(res);
            }

        // Jacobi elliptic functions: y'' = a y³ + b y and the pendulum
        if order == 2
            && let Some(res) = oscillator::try_oscillator(&residual, func, var, ics) {
                return Ok(res);
            }

        // 4. Special functions (Airy, Bessel, Legendre) and reduction of order
        if order == 2
            && let Some(res) = special::try_special_second_order(&residual, func, var, ics, &mut ic_error) {
                return Ok(res);
            }
        if order == 2
            && let Some(res) = liouville::solve(&residual, func, var, ics, &mut ic_error) {
                return Ok(res);
            }

        if let Some(err) = ic_error {
            return Err(err);
        }

        Err(
            "Bu diferansiyel denklem için kapalı form sembolik çözüm bulunamadı. \
             Kuvvet serisi çözümü için `ode::series` (CLI: `--to ode-series`), sayısal çözüm için `solve_ode_rk45`, `solve_ode_stiff_bdf` veya `solve_higher_order_ode` \
             (CLI: `--to rk45`) sayısal çözücüsünü kullanın."
                .into(),
        )
}

/// Convenience wrapper that parses a LaTeX / plain-math ODE string, optionally infers `func`
/// and `var`, and calls [`dsolve`].
pub fn dsolve_latex(
    input: &str,
    func: Option<&str>,
    var: Option<&str>,
    ics: &[(f64, usize, f64)],
) -> Result<OdeSolution, String> {
    let ast = parse_auto(input);
    let expr = mathlist_to_expr(&ast)?;
    let (inferred_func, inferred_var) = infer_ode_func_and_var(&ast, &expr);
    let f = func.unwrap_or(&inferred_func);
    let v = var.unwrap_or(&inferred_var);
    dsolve(&expr, f, v, ics)
}

/// Verify a first integral F(x,y)=c on regular branches by substituting
/// y'=-F_x/F_y into the original equation. A singular initial point is inconclusive.
pub fn check_implicit_identity(equation: &Expr, func: &str, var: &str, solution: &OdeSolution,
                               ics: &[(f64,usize,f64)]) -> Option<bool> {
    let Expr::Equation(f,c) = &solution.solution else { return None };
    if !solution.is_implicit || func == var {return None;}
    let residual = normalize_residual(equation,func);
    if max_deriv_order(&residual,func)!=1 { return None; }
    let relation = Expr::Sub(f.clone(),c.clone());
    let fx = differentiate(&relation,var).ok()?;
    let fy = differentiate(&relation,func).ok()?;
    if crate::algebra::rational_identity(&fy,&Expr::Num(0.)) != Some(false) { return None; }
    for &(x,k,y) in ics {
        if k!=0 { return None; }
        let at = |e:&Expr| substitute(&substitute(e,var,&Expr::Num(x)),func,&Expr::Num(y));
        if crate::algebra::rational_identity(&at(&fy),&Expr::Num(0.)) != Some(false) {return None;}
        if !crate::algebra::rational_identity(&at(&relation),&Expr::Num(0.))? {return Some(false);}
    }
    let slope = Expr::Div(Box::new(Expr::Neg(Box::new(fx))),Box::new(fy));
    crate::algebra::rational_identity(&substitute(&residual,&canonical_deriv_var(func,1),&slope),&Expr::Num(0.))
}

/// Test an explicit polynomial ODE solution by exact substitution.
/// None means the polynomial or rational representation was insufficient.
pub fn check_polynomial_solution(
    equation: &Expr,
    func: &str,
    var: &str,
    solution: &OdeSolution,
    ics: &[(f64, usize, f64)],
) -> Option<bool> {
    use crate::poly::{MultiPoly, UniPoly};
    let Expr::Equation(lhs, _) = &solution.solution else { return None };
    if !matches!(lhs.as_ref(), Expr::Var(v) if v == func) || func == var { return None; }
    let mut residual = normalize_residual(equation, func);
    let order = max_deriv_order(&residual, func);
    if !(1..=8).contains(&order) || ics.iter().any(|&(_, n, _)| n > order) { return None; }
    let mut p = UniPoly::from_expr(solution.rhs()?, var)?;
    if p.degree() > 32 { return None; }
    for i in 0..=order {
        for &(x, n, y) in ics {
            if i == n && p.eval_rational(crate::Rational::from_f64_exact(x)?)? != crate::Rational::from_f64_exact(y)? {
                return Some(false);
            }
        }
        residual = substitute(&residual, &canonical_deriv_var(func, i), &p.to_expr(var));
        p = p.derivative()?;
    }
    Some(MultiPoly::from_expr(&residual)?.terms.is_empty())
}

/// Recheck the main branch by substitution and sampling. This does not
/// establish uniqueness, completeness or validity of any additional branches.
pub fn check_solution_samples(
    equation: &Expr,
    func: &str,
    var: &str,
    solution: &OdeSolution,
    ics: &[(f64, usize, f64)],
) -> bool {
    let residual = normalize_residual(&crate::calculus::products(equation, &[var]), func);
    let Ok(residual) = reductions::differentials(residual, func, var) else { return false };
    let order = max_deriv_order(&residual, func);
    if !(1..=16).contains(&order) || ics.iter().any(|&(x, n, y)| n > 16 || !x.is_finite() || !y.is_finite()) {
        return false;
    }
    let Expr::Equation(lhs, rhs) = &solution.solution else { return false };
    if solution.is_implicit {
        order == 1 && verify_implicit_solution(&residual, lhs, rhs, func, var, ics)
    } else {
        matches!(lhs.as_ref(), Expr::Var(name) if name == func)
            && verify_explicit_solution(&residual, rhs, func, var, order, &solution.constants, ics)
    }
}

/// Infers `(func, var)` from a parsed ODE `MathList` and `Expr`.
pub fn infer_ode_func_and_var(ast: &MathList, expr: &Expr) -> (String, String) {
    let mut found_leibniz: Option<(String, String)> = None;
    scan_leibniz_in_mathlist(ast, &mut found_leibniz);

    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);

    let mut func = found_leibniz.as_ref().map(|(f, _)| f.clone());
    if func.is_none() {
        for v in &vars {
            let (base, ord) = split_deriv_var(v);
            if ord >= 1 && !base.is_empty() {
                func = Some(base.to_string());
                break;
            }
        }
    }
    let func = func.unwrap_or_else(|| "y".to_string());

    let var = if vars.contains("dx") && vars.contains("dy") {
        "x".to_string()
    } else if let Some((_, v)) = found_leibniz {
        v
    } else {
        let mut free: Vec<String> = vars
            .into_iter()
            .filter(|v| {
                let (base, _) = split_deriv_var(v);
                base != func && v != "e" && v != "pi" && v != "π"
            })
            .collect();
        free.sort();
        if free.iter().any(|v| v == "x") {
            "x".to_string()
        } else if free.iter().any(|v| v == "t") {
            "t".to_string()
        } else if let Some(first) = free.into_iter().next() {
            first
        } else {
            "x".to_string()
        }
    };

    (func, var)
}

fn scan_leibniz_in_mathlist(list: &MathList, out: &mut Option<(String, String)>) {
    if out.is_some() {
        return;
    }
    for node in &list.nodes {
        match node {
            Node::Fraction { num, den, .. } => {
                if let Some((f, v, _)) = crate::cas::ode_derivative_info(num, den) {
                    *out = Some((f, v));
                    return;
                }
                scan_leibniz_in_mathlist(num, out);
                scan_leibniz_in_mathlist(den, out);
            }
            Node::Delimiter { body, .. }
            | Node::Accent { body, .. }
            | Node::Styled { body, .. } => scan_leibniz_in_mathlist(body, out),
            Node::Script { base, sup, sub } => {
                scan_leibniz_in_mathlist(base, out);
                if let Some(s) = sup {
                    scan_leibniz_in_mathlist(s, out);
                }
                if let Some(s) = sub {
                    scan_leibniz_in_mathlist(s, out);
                }
            }
            Node::Radical { radicand, index } => {
                scan_leibniz_in_mathlist(radicand, out);
                if let Some(idx) = index {
                    scan_leibniz_in_mathlist(idx, out);
                }
            }
            _ => {}
        }
    }
}

/// Parses an initial condition specification such as `"y(0)=1"`, `"y'(0)=0"`, `"y''(0) = -2"`,
/// `"y^{(3)}(1) = 4"`, or `"y(\\pi/2)=1"` into `(func, x0, order, value)`.
pub fn parse_ic(
    spec: &str,
    expected_func: Option<&str>,
) -> Result<(String, f64, usize, f64), String> {
    let trimmed = spec.trim();
    let (lhs_raw, rhs_raw) = trimmed
        .split_once('=')
        .ok_or_else(|| format!("Geçersiz başlangıç koşulu (örnek: y(0)=1): '{spec}'"))?;
    let lhs = lhs_raw.trim();
    let rhs = rhs_raw.trim();
    if lhs.is_empty() || rhs.is_empty() {
        return Err(format!("Eksik başlangıç koşulu: '{spec}'"));
    }

    let open_paren = lhs
        .rfind('(')
        .ok_or_else(|| format!("Başlangıç koşulunda parantez bekleniyordu (örnek: y(0)=1): '{spec}'"))?;
    if !lhs.ends_with(')') || open_paren == 0 {
        return Err(format!("Başlangıç koşulu biçimi geçersiz: '{spec}'"));
    }
    let head = lhs[..open_paren].trim();
    let x0_str = lhs[open_paren + 1..lhs.len() - 1].trim();
    if x0_str.is_empty() {
        return Err(format!("Başlangıç noktası boş: '{spec}'"));
    }

    // Parse head: e.g. `y`, `y'`, `y''`, `y'''`, `y^{(4)}`, `y^(4)`
    let (func_name, order) = if let Some(idx) = head.find("^{(") {
        let f = head[..idx].trim();
        let rest = head[idx + 3..]
            .strip_suffix(")}")
            .ok_or_else(|| format!("Geçersiz türev mertebesi: '{spec}'"))?;
        let ord = rest
            .trim()
            .parse::<usize>()
            .map_err(|_| format!("Geçersiz türev mertebesi: '{spec}'"))?;
        (f.to_string(), ord)
    } else if let Some(idx) = head.find("^(") {
        let f = head[..idx].trim();
        let rest = head[idx + 2..]
            .strip_suffix(')')
            .ok_or_else(|| format!("Geçersiz türev mertebesi: '{spec}'"))?;
        let ord = rest
            .trim()
            .parse::<usize>()
            .map_err(|_| format!("Geçersiz türev mertebesi: '{spec}'"))?;
        (f.to_string(), ord)
    } else {
        let mut ord = 0usize;
        let mut end = head.len();
        for (idx, ch) in head.char_indices().rev() {
            if ch == '\'' || ch == '′' {
                ord += 1;
                end = idx;
            } else {
                break;
            }
        }
        (head[..end].trim().to_string(), ord)
    };

    if func_name.is_empty() || !func_name.chars().all(|c| c.is_alphanumeric() || c == '_') {
        return Err(format!("Başlangıç koşulunda geçersiz fonksiyon adı: '{spec}'"));
    }
    if let Some(exp) = expected_func
        && func_name != exp {
            return Err(format!(
                "Başlangıç koşulu fonksiyonu ('{func_name}') denklem fonksiyonuyla ('{exp}') uyuşmuyor."
            ));
        }

    let x0_expr = mathlist_to_expr(&parse_auto(x0_str))
        .map_err(|e| format!("Başlangıç noktası ayrıştırılamadı ('{x0_str}'): {e}"))?;
    let x0 = eval(&x0_expr, &HashMap::new())
        .map_err(|e| format!("Başlangıç noktası sayısal olarak hesaplanamadı ('{x0_str}'): {e}"))?;

    let val_expr = mathlist_to_expr(&parse_auto(rhs))
        .map_err(|e| format!("Başlangıç değeri ayrıştırılamadı ('{rhs}'): {e}"))?;
    let val = eval(&val_expr, &HashMap::new())
        .map_err(|e| format!("Başlangıç değeri sayısal olarak hesaplanamadı ('{rhs}'): {e}"))?;

    Ok((func_name, x0, order, val))
}

// ============================================================================
// Expression / Normalization Helpers
// ============================================================================

fn normalize_residual(equation: &Expr, func: &str) -> Expr {
    let raw = match equation {
        Expr::Equation(lhs, rhs) => Expr::Sub(lhs.clone(), rhs.clone()),
        other => other.clone(),
    };
    canonicalize_derivs(&raw, func)
}

pub(crate) fn canonicalize_derivs(expr: &Expr, func: &str) -> Expr {
    match expr {
        Expr::Var(name) => {
            let (base, ord) = split_deriv_var(name);
            if base == func && ord > 0 {
                Expr::Var(canonical_deriv_var(func, ord))
            } else {
                expr.clone()
            }
        }
        Expr::Neg(a) => Expr::Neg(Box::new(canonicalize_derivs(a, func))),
        Expr::Abs(a) => Expr::Abs(Box::new(canonicalize_derivs(a, func))),
        Expr::Factorial(a) => Expr::Factorial(Box::new(canonicalize_derivs(a, func))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(canonicalize_derivs(a, func)),
            Box::new(canonicalize_derivs(b, func)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(canonicalize_derivs(a, func)),
            Box::new(canonicalize_derivs(b, func)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(canonicalize_derivs(a, func)),
            Box::new(canonicalize_derivs(b, func)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(canonicalize_derivs(a, func)),
            Box::new(canonicalize_derivs(b, func)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(canonicalize_derivs(a, func)),
            Box::new(canonicalize_derivs(b, func)),
        ),
        Expr::Call(n, a) => {
            let ca = canonicalize_derivs(a, func);
            let (base, ord) = split_deriv_var(n);
            if base == func {
                let dvar = Expr::Var(canonical_deriv_var(func, ord));
                // In plain ASCII `y(1 - y)` parses as `Call("y", 1 - y)` rather than `y * (1 - y)`;
                // treat `y(x)` (single independent variable) as `y`, and other arguments as multiplication.
                if matches!(&ca, Expr::Var(v) if v != func && split_deriv_var(v).0 != func) {
                    return dvar;
                }
                return Expr::Mul(Box::new(dvar), Box::new(ca));
            }
            Expr::Call(n.clone(), Box::new(ca))
        }
        Expr::CallMulti(n, args) => Expr::CallMulti(
            n.clone(),
            args.iter().map(|a| canonicalize_derivs(a, func)).collect(),
        ),
        other => other.clone(),
    }
}

pub(crate) fn max_deriv_order(expr: &Expr, func: &str) -> usize {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    vars.iter()
        .filter_map(|v| {
            let (base, ord) = split_deriv_var(v);
            (base == func).then_some(ord)
        })
        .max()
        .unwrap_or(0)
}

fn has_var(expr: &Expr, var: &str) -> bool {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    vars.contains(var)
}

fn has_any_func_or_deriv(expr: &Expr, func: &str) -> bool {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    vars.iter().any(|v| split_deriv_var(v).0 == func)
}

fn eval_finite(expr: &Expr, env: &HashMap<String, f64>) -> Option<f64> {
    eval(expr, env).ok().filter(|v| v.is_finite())
}

fn const_name(idx: usize) -> String {
    format!("C{}", idx + 1)
}

fn e_pow(exp: Expr) -> Expr {
    match exp {
        Expr::Num(v) if v.abs() < 1e-13 => Expr::Num(1.0),
        other => Expr::Pow(Box::new(Expr::Var("e".into())), Box::new(other)),
    }
}

fn mul_clean(a: Expr, b: Expr) -> Expr {
    match (&a, &b) {
        (Expr::Num(x), _) if x.abs() < 1e-13 => Expr::Num(0.0),
        (_, Expr::Num(y)) if y.abs() < 1e-13 => Expr::Num(0.0),
        (Expr::Num(x), _) if (*x - 1.0).abs() < 1e-13 => b,
        (_, Expr::Num(y)) if (*y - 1.0).abs() < 1e-13 => a,
        (Expr::Num(x), _) if (*x + 1.0).abs() < 1e-13 => neg_clean(b),
        (_, Expr::Num(y)) if (*y + 1.0).abs() < 1e-13 => neg_clean(a),
        _ => Expr::Mul(Box::new(a), Box::new(b)),
    }
}

fn add_clean(a: Expr, b: Expr) -> Expr {
    match (&a, &b) {
        (Expr::Num(x), _) if x.abs() < 1e-13 => b,
        (_, Expr::Num(y)) if y.abs() < 1e-13 => a,
        (_, Expr::Neg(inner)) => Expr::Sub(Box::new(a), inner.clone()),
        _ => Expr::Add(Box::new(a), Box::new(b)),
    }
}

fn neg_clean(a: Expr) -> Expr {
    match a {
        Expr::Num(x) if x.abs() < 1e-13 => Expr::Num(0.0),
        Expr::Neg(inner) => *inner,
        other => Expr::Neg(Box::new(other)),
    }
}

fn pow_var(var: &str, k: usize) -> Expr {
    match k {
        0 => Expr::Num(1.0),
        1 => Expr::Var(var.to_string()),
        n => Expr::Pow(Box::new(Expr::Var(var.to_string())), Box::new(Expr::Num(n as f64))),
    }
}

/// Converts a floating-point number to a clean exact `Expr`, recognizing integers,
/// small rationals (via continued fractions), and simple rational multiples of `pi`.
fn nice_f64_to_expr(v: f64) -> Expr {
    if !v.is_finite() {
        return Expr::Num(v);
    }
    if v.abs() < 1e-11 {
        return Expr::Num(0.0);
    }
    if (v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
        let n = v.round() as i128;
        return rational_to_expr(Rational::from_int(n));
    }
    if let Some(r) = approx_rational(v, 1000, 1e-9) {
        return rational_to_expr(r);
    }
    // Recognize exact square roots of small rationals: e.g. 0.70710678... = sqrt(1/2) = sqrt(2)/2
    let v2 = v * v;
    if let Some(r2) = approx_rational(v2, 144, 1e-9)
        && r2.num > 0 && r2.num <= 10_000 {
            let rad = exact_sqrt_rational(r2);
            return if v < 0.0 { neg_clean(rad) } else { rad };
        }
    let ratio_pi = v / std::f64::consts::PI;
    if let Some(r) = approx_rational(ratio_pi, 24, 1e-9) {
        let pi = Expr::Var("pi".into());
        if r == Rational::from_int(1) {
            return pi;
        }
        if r == Rational::from_int(-1) {
            return Expr::Neg(Box::new(pi));
        }
        if r.den == 1 {
            return mul_clean(rational_to_expr(r), pi);
        }
        if r.num == 1 {
            return Expr::Div(Box::new(pi), Box::new(Expr::Num(r.den as f64)));
        }
        if r.num == -1 {
            return Expr::Neg(Box::new(Expr::Div(
                Box::new(pi),
                Box::new(Expr::Num(r.den as f64)),
            )));
        }
        return mul_clean(rational_to_expr(r), pi);
    }
    if v < 0.0 {
        Expr::Neg(Box::new(Expr::Num(-v)))
    } else {
        Expr::Num(v)
    }
}

/// Continued-fraction best rational approximation with denominator `<= max_den`.
fn approx_rational(x: f64, max_den: i128, tol: f64) -> Option<Rational> {
    if !x.is_finite() || x.abs() > 1e12 {
        return None;
    }
    let sign = if x < 0.0 { -1 } else { 1 };
    let mut rem = x.abs();
    let mut h_prev: i128 = 0;
    let mut h_cur: i128 = 1;
    let mut k_prev: i128 = 1;
    let mut k_cur: i128 = 0;

    for _ in 0..32 {
        let a = rem.floor() as i128;
        let h_next = a.checked_mul(h_cur)?.checked_add(h_prev)?;
        let k_next = a.checked_mul(k_cur)?.checked_add(k_prev)?;
        if k_next > max_den {
            break;
        }
        h_prev = h_cur;
        h_cur = h_next;
        k_prev = k_cur;
        k_cur = k_next;

        if k_cur > 0 && ((h_cur as f64 / k_cur as f64) - x.abs()).abs() <= tol * (1.0 + x.abs()) {
            return Rational::new(sign * h_cur, k_cur);
        }
        let frac = rem - (a as f64);
        if frac.abs() < 1e-13 {
            break;
        }
        rem = 1.0 / frac;
    }
    if k_cur > 0 && ((h_cur as f64 / k_cur as f64) - x.abs()).abs() <= tol * (1.0 + x.abs()) {
        Rational::new(sign * h_cur, k_cur)
    } else {
        None
    }
}

/// Simplifies expressions produced during ODE solving, combining exponentials `e^a * e^b`,
/// cancelling `e^a / e^b`, collapsing `e^{k ln|u|}`, and distributing division by `e^c`.
/// Flattens nested rational expressions into a single `num / den` fraction so `simplify_algebraic`
/// and `symbolic_integrate` can cancel common factors and integrate rational functions cleanly.
fn flatten_rational_expr(expr: &Expr) -> Expr {
    let (num, den) = split_num_den(expr);
    let sn = simplify_algebraic(&num);
    let sd = simplify_algebraic(&den);
    if matches!(&sd, Expr::Num(v) if (*v - 1.0).abs() < 1e-13) {
        sn
    } else {
        simplify_algebraic(&Expr::Div(Box::new(sn), Box::new(sd)))
    }
}

fn split_num_den(expr: &Expr) -> (Expr, Expr) {
    match expr {
        Expr::Neg(a) => {
            let (n, d) = split_num_den(a);
            (neg_clean(n), d)
        }
        Expr::Add(a, b) => {
            let (n1, d1) = split_num_den(a);
            let (n2, d2) = split_num_den(b);
            if d1 == d2 {
                (add_clean(n1, n2), d1)
            } else {
                (
                    add_clean(mul_clean(n1, d2.clone()), mul_clean(n2, d1.clone())),
                    mul_clean(d1, d2),
                )
            }
        }
        Expr::Sub(a, b) => {
            let (n1, d1) = split_num_den(a);
            let (n2, d2) = split_num_den(b);
            if d1 == d2 {
                (Expr::Sub(Box::new(n1), Box::new(n2)), d1)
            } else {
                (
                    Expr::Sub(
                        Box::new(mul_clean(n1, d2.clone())),
                        Box::new(mul_clean(n2, d1.clone())),
                    ),
                    mul_clean(d1, d2),
                )
            }
        }
        Expr::Mul(a, b) => {
            let (n1, d1) = split_num_den(a);
            let (n2, d2) = split_num_den(b);
            (mul_clean(n1, n2), mul_clean(d1, d2))
        }
        Expr::Div(a, b) => {
            let (n1, d1) = split_num_den(a);
            let (n2, d2) = split_num_den(b);
            (mul_clean(n1, d2), mul_clean(d1, n2))
        }
        other => (other.clone(), Expr::Num(1.0)),
    }
}

fn simplify_ode_expr(expr: &Expr) -> Expr {
    let normalized = rewrite_exp_forms(expr);
    let s = simplify(&normalized);
    let normalized2 = rewrite_exp_forms(&s);
    restore_e_pow(&simplify(&normalized2))
}

fn restore_e_pow(expr: &Expr) -> Expr {
    match expr {
        Expr::Call(name, arg) if name == "exp" => e_pow(restore_e_pow(arg)),
        Expr::Call(name, arg) => Expr::Call(name.clone(), Box::new(restore_e_pow(arg))),
        Expr::CallMulti(name, args) => {
            Expr::CallMulti(name.clone(), args.iter().map(restore_e_pow).collect())
        }
        Expr::Neg(a) => neg_clean(restore_e_pow(a)),
        Expr::Abs(a) => Expr::Abs(Box::new(restore_e_pow(a))),
        Expr::Add(a, b) => add_clean(restore_e_pow(a), restore_e_pow(b)),
        Expr::Sub(a, b) => Expr::Sub(Box::new(restore_e_pow(a)), Box::new(restore_e_pow(b))),
        Expr::Mul(a, b) => mul_clean(restore_e_pow(a), restore_e_pow(b)),
        Expr::Div(a, b) => Expr::Div(Box::new(restore_e_pow(a)), Box::new(restore_e_pow(b))),
        Expr::Pow(a, b) => Expr::Pow(Box::new(restore_e_pow(a)), Box::new(restore_e_pow(b))),
        other => other.clone(),
    }
}

fn as_e_exp(expr: &Expr) -> Option<Expr> {
    match expr {
        Expr::Pow(base, exp) if matches!(base.as_ref(), Expr::Var(v) if v == "e") => {
            Some((**exp).clone())
        }
        Expr::Call(name, arg) if name == "exp" => Some((**arg).clone()),
        _ => None,
    }
}

fn contains_exp(expr: &Expr) -> bool {
    if as_e_exp(expr).is_some() {
        return true;
    }
    match expr {
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => contains_exp(a),
        Expr::CallMulti(_, args) => args.iter().any(contains_exp),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b) => contains_exp(a) || contains_exp(b),
        _ => false,
    }
}

/// Rewrites exponential / logarithm / fraction combinations into clean canonical forms.
fn rewrite_exp_forms(expr: &Expr) -> Expr {
    match expr {
        Expr::Call(name, arg) if name == "exp" => simplify_e_of(&rewrite_exp_forms(arg)),
        Expr::Pow(base, exp) => {
            let b = rewrite_exp_forms(base);
            let e = rewrite_exp_forms(exp);
            if matches!(&b, Expr::Var(v) if v == "e") {
                return simplify_e_of(&e);
            }
            if let Some(inner) = as_e_exp(&b) {
                return simplify_e_of(&simplify(&Expr::Mul(Box::new(inner), Box::new(e))));
            }
            Expr::Pow(Box::new(b), Box::new(e))
        }
        Expr::Mul(a, b) => {
            let ra = rewrite_exp_forms(a);
            let rb = rewrite_exp_forms(b);
            // Cancel (1/d) * d -> 1 and d * (1/d) -> 1
            if let Expr::Div(num, den) = &ra
                && matches!(num.as_ref(), Expr::Num(v) if (*v - 1.0).abs() < 1e-13)
                    && den.as_ref() == &rb
                {
                    return Expr::Num(1.0);
                }
            if let Expr::Div(num, den) = &rb
                && matches!(num.as_ref(), Expr::Num(v) if (*v - 1.0).abs() < 1e-13)
                    && den.as_ref() == &ra
                {
                    return Expr::Num(1.0);
                }
            // Distribute (l ± r) * e^eb when l or r contains an exponential so e^x * e^{-x} cancels!
            if as_e_exp(&rb).is_some() && contains_exp(&ra) {
                match ra {
                    Expr::Add(l, r) => {
                        return add_clean(
                            rewrite_exp_forms(&Expr::Mul(l, Box::new(rb.clone()))),
                            rewrite_exp_forms(&Expr::Mul(r, Box::new(rb))),
                        );
                    }
                    Expr::Sub(l, r) => {
                        return Expr::Sub(
                            Box::new(rewrite_exp_forms(&Expr::Mul(l, Box::new(rb.clone())))),
                            Box::new(rewrite_exp_forms(&Expr::Mul(r, Box::new(rb)))),
                        );
                    }
                    other => {
                        let ra = other;
                        return mul_exp_pair(ra, rb);
                    }
                }
            }
            if as_e_exp(&ra).is_some() && contains_exp(&rb) {
                match rb {
                    Expr::Add(l, r) => {
                        return add_clean(
                            rewrite_exp_forms(&Expr::Mul(Box::new(ra.clone()), l)),
                            rewrite_exp_forms(&Expr::Mul(Box::new(ra), r)),
                        );
                    }
                    Expr::Sub(l, r) => {
                        return Expr::Sub(
                            Box::new(rewrite_exp_forms(&Expr::Mul(Box::new(ra.clone()), l))),
                            Box::new(rewrite_exp_forms(&Expr::Mul(Box::new(ra), r))),
                        );
                    }
                    other => {
                        return mul_exp_pair(ra, other);
                    }
                }
            }
            mul_exp_pair(ra, rb)
        }
        Expr::Div(a, b) => {
            let ra = rewrite_exp_forms(a);
            let rb = rewrite_exp_forms(b);
            if ra == rb {
                return Expr::Num(1.0);
            }
            if matches!(&rb, Expr::Num(v) if (*v - 1.0).abs() < 1e-13) {
                return ra;
            }
            // A / (n / d) -> (A * d) / n  (in particular A / (1 / B) -> A * B)
            if let Expr::Div(nb, db) = &rb {
                let prod = rewrite_exp_forms(&mul_clean(ra, (**db).clone()));
                if matches!(nb.as_ref(), Expr::Num(v) if (*v - 1.0).abs() < 1e-13) {
                    return prod;
                }
                return rewrite_exp_forms(&Expr::Div(Box::new(prod), nb.clone()));
            }
            if let Some(eb) = as_e_exp(&rb) {
                let inv = simplify_e_of(&simplify(&Expr::Neg(Box::new(eb))));
                return match ra {
                    Expr::Add(l, r) => add_clean(
                        rewrite_exp_forms(&Expr::Mul(l, Box::new(inv.clone()))),
                        rewrite_exp_forms(&Expr::Mul(r, Box::new(inv))),
                    ),
                    Expr::Sub(l, r) => Expr::Sub(
                        Box::new(rewrite_exp_forms(&Expr::Mul(l, Box::new(inv.clone())))),
                        Box::new(rewrite_exp_forms(&Expr::Mul(r, Box::new(inv)))),
                    ),
                    other => rewrite_exp_forms(&Expr::Mul(Box::new(other), Box::new(inv))),
                };
            }
            Expr::Div(Box::new(ra), Box::new(rb))
        }
        Expr::Add(a, b) => add_clean(rewrite_exp_forms(a), rewrite_exp_forms(b)),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(rewrite_exp_forms(a)),
            Box::new(rewrite_exp_forms(b)),
        ),
        Expr::Neg(a) => neg_clean(rewrite_exp_forms(a)),
        Expr::Abs(a) => {
            let ra = rewrite_exp_forms(a);
            if let Some(v) = eval_finite(&ra, &HashMap::new())
                && !has_any_non_const_var(&ra) {
                    return nice_f64_to_expr(v.abs());
                }
            Expr::Abs(Box::new(ra))
        }
        Expr::Call(n, a) => {
            let ra = rewrite_exp_forms(a);
            // ln(e^u) -> u, ln(|e^u|) -> u, ln(1) -> 0
            if n == "ln" {
                if matches!(&ra, Expr::Num(v) if (*v - 1.0).abs() < 1e-13) {
                    return Expr::Num(0.0);
                }
                if let Some(u) = as_e_exp(&ra) {
                    return u;
                }
                if let Expr::Abs(inner) = &ra
                    && let Some(u) = as_e_exp(inner) {
                        return u;
                    }
            }
            Expr::Call(n.clone(), Box::new(ra))
        }
        Expr::CallMulti(n, args) => {
            Expr::CallMulti(n.clone(), args.iter().map(rewrite_exp_forms).collect())
        }
        other => other.clone(),
    }
}

fn has_any_non_const_var(expr: &Expr) -> bool {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    vars.iter().any(|v| v != "e" && v != "pi" && v != "π")
}

fn mul_exp_pair(ra: Expr, rb: Expr) -> Expr {
    if let (Some(ea), Some(eb)) = (as_e_exp(&ra), as_e_exp(&rb)) {
        return simplify_e_of(&simplify(&Expr::Add(Box::new(ea), Box::new(eb))));
    }
    // Pull e^ea out of (c * e^ea) * e^eb
    if let (Expr::Mul(c, f), Some(eb)) = (&ra, as_e_exp(&rb)) {
        if let Some(ea) = as_e_exp(f) {
            let comb = simplify_e_of(&simplify(&Expr::Add(Box::new(ea), Box::new(eb))));
            return mul_clean((**c).clone(), comb);
        }
        if let Some(ea) = as_e_exp(c) {
            let comb = simplify_e_of(&simplify(&Expr::Add(Box::new(ea), Box::new(eb))));
            return mul_clean((**f).clone(), comb);
        }
    }
    if let (Some(ea), Expr::Mul(c, f)) = (as_e_exp(&ra), &rb) {
        if let Some(eb) = as_e_exp(f) {
            let comb = simplify_e_of(&simplify(&Expr::Add(Box::new(ea), Box::new(eb))));
            return mul_clean((**c).clone(), comb);
        }
        if let Some(eb) = as_e_exp(c) {
            let comb = simplify_e_of(&simplify(&Expr::Add(Box::new(ea), Box::new(eb))));
            return mul_clean((**f).clone(), comb);
        }
    }
    if let (Expr::Div(num, den), Some(eb)) = (&ra, as_e_exp(&rb))
        && (as_e_exp(num).is_some()
            || matches!(num.as_ref(), Expr::Mul(x, y) if as_e_exp(x).is_some() || as_e_exp(y).is_some()))
        {
            let combined_num = rewrite_exp_forms(&Expr::Mul(num.clone(), Box::new(e_pow(eb))));
            return Expr::Div(Box::new(combined_num), den.clone());
        }
    if let (Some(ea), Expr::Div(num, den)) = (as_e_exp(&ra), &rb)
        && (as_e_exp(num).is_some()
            || matches!(num.as_ref(), Expr::Mul(x, y) if as_e_exp(x).is_some() || as_e_exp(y).is_some()))
        {
            let combined_num = rewrite_exp_forms(&Expr::Mul(Box::new(e_pow(ea)), num.clone()));
            return Expr::Div(Box::new(combined_num), den.clone());
        }
    mul_clean(ra, rb)
}

/// Simplifies `e^{arg}` where `arg` may contain `k * ln(|u|)` or `a + b`.
fn simplify_e_of(arg: &Expr) -> Expr {
    let s = simplify(arg);
    match &s {
        Expr::Num(v) if v.abs() < 1e-13 => Expr::Num(1.0),
        Expr::Add(a, b) => {
            let ea = simplify_e_of(a);
            let eb = simplify_e_of(b);
            if as_e_exp(&ea).is_none() || as_e_exp(&eb).is_none() {
                return mul_clean(ea, eb);
            }
            e_pow(s)
        }
        Expr::Sub(a, b) => {
            let ea = simplify_e_of(a);
            let eb = simplify_e_of(&Expr::Neg(b.clone()));
            if as_e_exp(&ea).is_none() || as_e_exp(&eb).is_none() {
                return mul_clean(ea, eb);
            }
            e_pow(s)
        }
        _ => {
            if let Some((k, u)) = extract_const_mul_ln(&s) {
                return power_from_exp_ln(k, u);
            }
            e_pow(s)
        }
    }
}

fn extract_const_mul_ln(expr: &Expr) -> Option<(f64, Expr)> {
    match expr {
        Expr::Call(name, arg) if name == "ln" => Some((1.0, (**arg).clone())),
        Expr::Neg(a) => {
            let (k, u) = extract_const_mul_ln(a)?;
            Some((-k, u))
        }
        Expr::Mul(a, b) => {
            if let Some(c) = eval_finite(a, &HashMap::new())
                && let Some((k, u)) = extract_const_mul_ln(b) {
                    return Some((c * k, u));
                }
            if let Some(c) = eval_finite(b, &HashMap::new())
                && let Some((k, u)) = extract_const_mul_ln(a) {
                    return Some((c * k, u));
                }
            None
        }
        Expr::Div(a, b) => {
            let d = eval_finite(b, &HashMap::new())?;
            if d.abs() < 1e-13 {
                return None;
            }
            let (k, u) = extract_const_mul_ln(a)?;
            Some((k / d, u))
        }
        _ => None,
    }
}

fn power_from_exp_ln(k: f64, arg: Expr) -> Expr {
    // `e^{k * ln(|u|)} = |u|^k`; for integer `k` in integrating factors / solutions,
    // `|u|^k` has the same logarithmic derivative as `u^k`.
    let base = match arg {
        Expr::Abs(inner) => {
            if (k - k.round()).abs() < 1e-9 {
                (*inner).clone()
            } else {
                Expr::Abs(inner)
            }
        }
        other => other,
    };
    if (k - 1.0).abs() < 1e-11 {
        base
    } else if (k + 1.0).abs() < 1e-11 {
        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(base))
    } else if (k - k.round()).abs() < 1e-9 {
        let ki = k.round() as i64;
        if ki > 0 {
            Expr::Pow(Box::new(base), Box::new(Expr::Num(ki as f64)))
        } else {
            Expr::Div(
                Box::new(Expr::Num(1.0)),
                Box::new(Expr::Pow(Box::new(base), Box::new(Expr::Num((-ki) as f64)))),
            )
        }
    } else {
        Expr::Pow(Box::new(base), Box::new(nice_f64_to_expr(k)))
    }
}

/// Simplifies an integrating factor `μ(x) = e^{∫ P(x) dx}`, dropping unnecessary `|·|`
/// on integer powers (valid on every connected domain interval).
fn simplify_integrating_factor(int_p: &Expr) -> Expr {
    simplify_ode_expr(&e_pow(int_p.clone()))
}

// ============================================================================
// Verification Engine (Mandatory for Every Candidate Solution)
// ============================================================================

fn diff_n(expr: &Expr, var: &str, n: usize) -> Result<Expr, String> {
    let mut cur = expr.clone();
    for _ in 0..n {
        cur = simplify(&differentiate(&cur, var)?);
    }
    Ok(cur)
}

fn candidate_test_points(ics: &[(f64, usize, f64)]) -> Vec<f64> {
    let mut pts = Vec::new();
    // Always include wide-range positive and negative points (including |x| > 4)
    // to catch branch-cut / periodicity bugs such as arctan(tan(x/2)) for |x| > pi.
    pts.extend([
        4.17, -4.31, 0.37, -1.27, 1.63, -2.51, 5.23, -3.73, 0.73, 2.57, -0.43, 0.19,
    ]);
    for &(x0, _, _) in ics {
        pts.push(x0 + 0.17);
        pts.push(x0 + 0.43);
        pts.push(x0 + 0.89);
        if (x0 - 0.23).abs() > 1e-3 {
            pts.push(x0 - 0.23);
        }
    }
    pts
}

fn contains_arctan_of_tan_ode(e: &Expr) -> bool {
    match e {
        Expr::Call(name, arg) if name == "arctan" || name == "atan" => {
            matches!(arg.as_ref(), Expr::Call(inner, _) if inner == "tan")
                || contains_arctan_of_tan_ode(arg)
        }
        Expr::Call(_, a) | Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) => {
            contains_arctan_of_tan_ode(a)
        }
        Expr::CallMulti(_, args) => args.iter().any(contains_arctan_of_tan_ode),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b) => contains_arctan_of_tan_ode(a) || contains_arctan_of_tan_ode(b),
        _ => false,
    }
}

fn verify_explicit_solution(
    residual: &Expr,
    sol_rhs: &Expr,
    func: &str,
    var: &str,
    order: usize,
    constants: &[String],
    ics: &[(f64, usize, f64)],
) -> bool {
    // Guard 1: solution must NEVER contain the dependent variable, its derivatives,
    // or any symbol outside {var, e, pi} U constants.
    let mut sol_vars = BTreeSet::new();
    collect_vars(sol_rhs, &mut sol_vars);
    for v in &sol_vars {
        if v == var || v == "e" || v == "pi" || v == "π" || constants.iter().any(|c| c == v) {
            continue;
        }
        return false;
    }

    // Guard 2: never accept discontinuous arctan(tan(...)) branch-cut artifacts.
    if contains_arctan_of_tan_ode(sol_rhs) {
        return false;
    }

    let mut derivs = Vec::with_capacity(order + 1);
    derivs.push(sol_rhs.clone());
    for _ in 0..order {
        let Ok(d) = differentiate(derivs.last().unwrap(), var) else {
            return false;
        };
        derivs.push(simplify(&d));
    }

    // 1. Check all initial conditions first (if any)
    for &(x0, ord, expected) in ics {
        let d_expr = if ord < derivs.len() {
            derivs[ord].clone()
        } else {
            match diff_n(sol_rhs, var, ord) {
                Ok(e) => e,
                Err(_) => return false,
            }
        };
        let mut env = HashMap::new();
        env.insert(var.to_string(), x0);
        for (idx, c) in constants.iter().enumerate() {
            env.insert(c.clone(), 0.7 + 0.31 * (idx as f64));
        }
        let Some(got) = eval_finite(&d_expr, &env) else {
            return false;
        };
        let scale = 1.0 + expected.abs() + got.abs();
        if (got - expected).abs() > 1e-5 * scale {
            return false;
        }
    }

    // 2. Check ODE residual across wide-range sample points and constant sets
    let const_sets: Vec<Vec<f64>> = if constants.is_empty() {
        vec![vec![]]
    } else {
        vec![
            (0..constants.len()).map(|k| 0.5 + 0.37 * (k as f64)).collect(),
            (0..constants.len()).map(|k| 1.3 - 0.41 * (k as f64)).collect(),
            (0..constants.len()).map(|k| 5.0 + 0.73 * (k as f64)).collect(),
            (0..constants.len()).map(|k| 12.0 + 1.13 * (k as f64)).collect(),
        ]
    };

    let test_xs = candidate_test_points(ics);
    let mut total_ok = 0usize;
    let mut sets_ok = 0usize;

    for cvals in &const_sets {
        let mut ok_in_set = 0usize;
        for &x in &test_xs {
            let mut eval_env = HashMap::new();
            eval_env.insert(var.to_string(), x);
            for (c, &v) in constants.iter().zip(cvals.iter()) {
                eval_env.insert(c.clone(), v);
            }

            let mut ode_env = HashMap::new();
            ode_env.insert(var.to_string(), x);
            let mut scale = 1.0_f64;
            let mut all_valid = true;
            for (k, d) in derivs.iter().enumerate() {
                let Some(yk) = eval_finite(d, &eval_env) else {
                    all_valid = false;
                    break;
                };
                if yk.abs() > 1e9 {
                    all_valid = false;
                    break;
                }
                scale = scale.max(yk.abs());
                ode_env.insert(canonical_deriv_var(func, k), yk);
            }
            if !all_valid {
                continue;
            }
            let Some(res) = eval_finite(residual, &ode_env) else {
                continue;
            };
            if res.abs() > 1e-5 * scale {
                return false;
            }
            ok_in_set += 1;
            total_ok += 1;
        }
        if ok_in_set >= 2 {
            sets_ok += 1;
        }
    }

    if constants.is_empty() {
        total_ok >= 3
    } else {
        total_ok >= 4 && sets_ok >= 1
    }
}

fn verify_implicit_solution(
    residual: &Expr,
    potential: &Expr,
    rhs_const: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
) -> bool {
    // Guard: implicit solution must only contain {var, func, e, pi} U {C1..}
    let mut sol_vars = BTreeSet::new();
    collect_vars(potential, &mut sol_vars);
    collect_vars(rhs_const, &mut sol_vars);
    for v in &sol_vars {
        if v == var
            || v == func
            || v == "e"
            || v == "pi"
            || v == "π"
            || (v.starts_with('C') && v[1..].bytes().all(|b| b.is_ascii_digit()) && v.len() >= 2)
        {
            continue;
        }
        return false;
    }
    if contains_arctan_of_tan_ode(potential) || contains_arctan_of_tan_ode(rhs_const) {
        return false;
    }
    let Ok(fx) = differentiate(potential, var) else {
        return false;
    };
    let Ok(fy) = differentiate(potential, func) else {
        return false;
    };

    // Check IC if provided: F(x0, y0) == rhs_const
    for &(x0, ord, y0) in ics {
        if ord != 0 {
            return false;
        }
        let mut env = HashMap::new();
        env.insert(var.to_string(), x0);
        env.insert(func.to_string(), y0);
        let (Some(lv), Some(rv)) = (eval_finite(potential, &env), eval_finite(rhs_const, &env))
        else {
            return false;
        };
        if (lv - rv).abs() > 1e-5 * (1.0 + lv.abs() + rv.abs()) {
            return false;
        }
    }

    let pts = [
        (0.7, 1.3),
        (1.4, 0.8),
        (2.1, -0.9),
        (-0.8, 1.6),
        (1.1, 2.3),
        (0.4, -1.5),
    ];
    let mut ok = 0usize;
    for &(x, y) in &pts {
        let mut env = HashMap::new();
        env.insert(var.to_string(), x);
        env.insert(func.to_string(), y);
        let (Some(vx), Some(vy)) = (eval_finite(&fx, &env), eval_finite(&fy, &env)) else {
            continue;
        };
        if vy.abs() < 1e-8 {
            continue;
        }
        let y_prime = -vx / vy;
        if y_prime.abs() > 1e8 {
            continue;
        }
        env.insert(canonical_deriv_var(func, 1), y_prime);
        let Some(res) = eval_finite(residual, &env) else {
            continue;
        };
        let scale = 1.0 + x.abs() + y.abs() + y_prime.abs();
        if res.abs() > 1e-5 * scale {
            return false;
        }
        ok += 1;
    }
    ok >= 3
}

// ============================================================================
// IVP Solver (Linear System for C_1..C_n + Nonlinear 1st-Order Constant Solve)
// ============================================================================

fn apply_ics_linear_or_general(
    gen_rhs: &Expr,
    func: &str,
    var: &str,
    constants: &[String],
    ics: &[(f64, usize, f64)],
) -> Result<(Expr, Vec<String>), String> {
    if ics.is_empty() {
        return Ok((simplify_ode_expr(gen_rhs), constants.to_vec()));
    }
    let m = constants.len();
    if m == 0 {
        return Ok((simplify_ode_expr(gen_rhs), Vec::new()));
    }

    // Check if gen_rhs is affine in C_1..C_m by differentiating w.r.t. each C_j
    let max_ic_ord = ics.iter().map(|&(_, o, _)| o).max().unwrap_or(0);
    let mut derivs = Vec::with_capacity(max_ic_ord + 1);
    derivs.push(gen_rhs.clone());
    for _ in 0..max_ic_ord {
        let d = simplify(&differentiate(derivs.last().unwrap(), var)?);
        derivs.push(d);
    }

    let mut is_linear_in_c = true;
    let mut rows: Vec<Vec<f64>> = Vec::with_capacity(ics.len());
    let mut rhs_vals: Vec<f64> = Vec::with_capacity(ics.len());

    let mut zero_c_env = HashMap::new();
    for c in constants {
        zero_c_env.insert(c.clone(), 0.0);
    }

    for &(x0, ord, target) in ics {
        let d_expr = &derivs[ord];
        let mut row = Vec::with_capacity(m);
        let mut env_x0 = zero_c_env.clone();
        env_x0.insert(var.to_string(), x0);

        for c in constants {
            let dc = differentiate(d_expr, c)?;
            if constants.iter().any(|ck| has_var(&dc, ck)) {
                is_linear_in_c = false;
                break;
            }
            let Some(v) = eval_finite(&dc, &env_x0) else {
                return Err(format!(
                    "Başlangıç koşulu noktası ({var} = {x0}) çözümün tanım kümesi dışında."
                ));
            };
            // `sin(π)` is 1.2e-16 in floating point. A value no larger than its change under
            // rounding of the point itself is zero, and the boundary conditions may be singular.
            let nearby = |x: f64| {
                let mut env = env_x0.clone();
                env.insert(var.to_string(), x);
                eval_finite(&dc, &env)
            };
            let step = 2.0 * f64::EPSILON * x0.abs();
            let rounding = match (nearby(x0 - step), nearby(x0 + step)) {
                (Some(low), Some(high)) => (high - low).abs(),
                _ => 0.0,
            };
            row.push(if v.abs() <= rounding { 0.0 } else { v });
        }
        if !is_linear_in_c {
            break;
        }
        let Some(base_val) = eval_finite(d_expr, &env_x0) else {
            return Err(format!(
                "Başlangıç koşulu noktası ({var} = {x0}) çözümün tanım kümesi dışında."
            ));
        };
        rows.push(row);
        rhs_vals.push(target - base_val);
    }

    if is_linear_in_c {
        let head_rank = if ics.len() >= m { Matrix::new(rows[..m].to_vec())?.rref().1 } else { 0 };
        if ics.len() == m && head_rank == m {
            let mat = Matrix::new(rows)?;
            let sol_c = mat.solve_linear_system(&rhs_vals).map_err(|_| {
                "Başlangıç koşulları tekil bir doğrusal sistem oluşturuyor; sabitler belirlenemedi."
                    .to_string()
            })?;
            let snapped = snap_vector_against_system(&mat, &rhs_vals, &sol_c);
            let mut cur = gen_rhs.clone();
            for (c, expr_c) in constants.iter().zip(snapped) {
                cur = substitute(&cur, c, &expr_c);
            }
            return Ok((simplify_ode_expr(&cur), Vec::new()));
        } else if head_rank == m {
            // Solve using first m linearly independent rows, verify remaining rows
            let mat = Matrix::new(rows[..m].to_vec())?;
            let sol_c = mat.solve_linear_system(&rhs_vals[..m]).map_err(|_| {
                "Başlangıç koşulları tekil bir doğrusal sistem oluşturuyor; sabitler belirlenemedi."
                    .to_string()
            })?;
            for r in m..rows.len() {
                let lhs_val: f64 = rows[r].iter().zip(sol_c.iter()).map(|(a, b)| a * b).sum();
                if (lhs_val - rhs_vals[r]).abs() > 1e-5 * (1.0 + rhs_vals[r].abs()) {
                    return Err("Başlangıç koşulları tutarsız (aşırı belirlenmiş sistem).".into());
                }
            }
            let snapped = snap_vector_against_system(&mat, &rhs_vals[..m], &sol_c);
            let mut cur = gen_rhs.clone();
            for (c, expr_c) in constants.iter().zip(snapped) {
                cur = substitute(&cur, c, &expr_c);
            }
            return Ok((simplify_ode_expr(&cur), Vec::new()));
        } else {
            // Fewer independent conditions than constants (too few, or a singular boundary value
            // problem such as y'' + y = 0, y(0) = y(π) = 0): RREF to eliminate pivot constants
            let k = ics.len();
            let mut aug = vec![vec![0.0; m + 1]; k];
            for r in 0..k {
                for c in 0..m {
                    aug[r][c] = rows[r][c];
                }
                aug[r][m] = rhs_vals[r];
            }
            let (rref_mat, _) = Matrix::new(aug)?.rref();
            let mut pivot_cols = Vec::new();
            for r in 0..k {
                if let Some(pc) = (0..m).find(|&c| rref_mat.data[r][c].abs() > 1e-9) {
                    pivot_cols.push((r, pc));
                } else if rref_mat.data[r][m].abs() > 1e-7 {
                    return Err("Verilen koşulları sağlayan çözüm yok (koşullar tutarsız).".into());
                }
            }
            let mut cur = gen_rhs.clone();
            let mut remaining = Vec::new();
            for c_idx in 0..m {
                if !pivot_cols.iter().any(|&(_, pc)| pc == c_idx) {
                    remaining.push(constants[c_idx].clone());
                }
            }
            for &(r, pc) in &pivot_cols {
                let mut expr_val = nice_f64_to_expr(rref_mat.data[r][m]);
                for c_idx in (pc + 1)..m {
                    let coeff = rref_mat.data[r][c_idx];
                    if coeff.abs() > 1e-10 {
                        expr_val = Expr::Sub(
                            Box::new(expr_val),
                            Box::new(mul_clean(
                                nice_f64_to_expr(coeff),
                                Expr::Var(constants[c_idx].clone()),
                            )),
                        );
                    }
                }
                cur = substitute(&cur, &constants[pc], &simplify(&expr_val));
            }
            return Ok((simplify_ode_expr(&cur), remaining));
        }
    }

    // Nonlinear dependence on single constant C_1
    if m == 1 && ics.len() == 1 {
        let (x0, ord, target) = ics[0];
        let d_expr = &derivs[ord];
        let c1_name = &constants[0];
        if let Some(c_val) = solve_scalar_constant(d_expr, var, x0, c1_name, target) {
            let c_expr = nice_f64_to_expr(c_val);
            let sub = simplify_ode_expr(&substitute(gen_rhs, c1_name, &c_expr));
            return Ok((sub, Vec::new()));
        }
        return Err(format!(
            "Başlangıç koşulu {func}({x0}) = {target} için sabit {c1_name} çözülemedi."
        ));
    }

    Err("Doğrusal olmayan sabit bağımlılığı için başlangıç koşulları çözülemedi.".into())
}

fn snap_vector_against_system(mat: &Matrix, rhs: &[f64], raw: &[f64]) -> Vec<Expr> {
    let cand_exprs: Vec<Expr> = raw.iter().map(|&v| nice_f64_to_expr(v)).collect();
    let cand_vals: Vec<f64> = cand_exprs
        .iter()
        .map(|e| eval(e, &HashMap::new()).unwrap_or(f64::NAN))
        .collect();
    let mut ok = cand_vals.iter().all(|v| v.is_finite());
    if ok {
        for r in 0..mat.rows {
            let lhs: f64 = mat.data[r]
                .iter()
                .zip(cand_vals.iter())
                .map(|(a, b)| a * b)
                .sum();
            if (lhs - rhs[r]).abs() > 1e-8 * (1.0 + rhs[r].abs()) {
                ok = false;
                break;
            }
        }
    }
    if ok {
        cand_exprs
    } else {
        raw.iter().map(|&v| Expr::Num(v)).collect()
    }
}

/// Numerically solves `f(x0, C_1) = target` for `C_1` using Newton's method + bracketed bisection.
fn solve_scalar_constant(
    expr: &Expr,
    var: &str,
    x0: f64,
    c_name: &str,
    target: f64,
) -> Option<f64> {
    let dc_expr = differentiate(expr, c_name).ok();
    let eval_f = |c: f64| -> Option<f64> {
        let mut env = HashMap::new();
        env.insert(var.to_string(), x0);
        env.insert(c_name.to_string(), c);
        eval_finite(expr, &env).map(|v| v - target)
    };
    let eval_df = |c: f64| -> Option<f64> {
        let dc = dc_expr.as_ref()?;
        let mut env = HashMap::new();
        env.insert(var.to_string(), x0);
        env.insert(c_name.to_string(), c);
        eval_finite(dc, &env)
    };

    // Try Newton from several seeds
    for &seed in &[0.0, 1.0, -1.0, 0.5, -0.5, 2.0, -2.0, 0.25, 4.0, -4.0] {
        let mut c = seed;
        for _ in 0..40 {
            let Some(fc) = eval_f(c) else {
                break;
            };
            if fc.abs() < 1e-11 * (1.0 + target.abs()) {
                return Some(c);
            }
            let Some(dfc) = eval_df(c) else {
                break;
            };
            if dfc.abs() < 1e-14 {
                break;
            }
            let step = (fc / dfc).clamp(-10.0, 10.0);
            c -= step;
            if !c.is_finite() || c.abs() > 1e8 {
                break;
            }
        }
        if let Some(fc) = eval_f(c)
            && fc.abs() < 1e-9 * (1.0 + target.abs()) {
                return Some(c);
            }
    }

    // Fallback: grid scan for sign change + bisection
    let mut prev: Option<(f64, f64)> = None;
    for i in -100..=100 {
        let c = (i as f64) * 0.25;
        let Some(fc) = eval_f(c) else {
            prev = None;
            continue;
        };
        if fc.abs() < 1e-10 {
            return Some(c);
        }
        if let Some((c_lo, f_lo)) = prev
            && f_lo * fc < 0.0 {
                let mut a = c_lo;
                let mut b = c;
                let mut fa = f_lo;
                for _ in 0..64 {
                    let mid = 0.5 * (a + b);
                    let Some(fm) = eval_f(mid) else {
                        break;
                    };
                    if fm.abs() < 1e-12 {
                        return Some(mid);
                    }
                    if fa * fm <= 0.0 {
                        b = mid;
                    } else {
                        a = mid;
                        fa = fm;
                    }
                }
                let mid = 0.5 * (a + b);
                if eval_f(mid).is_some_and(|v| v.abs() < 1e-8 * (1.0 + target.abs())) {
                    return Some(mid);
                }
            }
        prev = Some((c, fc));
    }
    None
}

// ============================================================================
// Method 1: First-Order ODE Solvers
// ============================================================================

fn try_first_order(
    residual: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let y1 = canonical_deriv_var(func, 1);

    // Check if residual is affine in y': A(x, y) * y' + B(x, y) = 0
    if let Some((a_xy, b_xy)) = extract_affine_in_y1(residual, func, var, &y1) {
        let m_xy = b_xy;
        let n_xy = a_xy;
        let f_xy = simplify_ode_expr(&Expr::Neg(Box::new(Expr::Div(
            Box::new(m_xy.clone()),
            Box::new(n_xy.clone()),
        ))));

        // 1a. Separable: y' = g(x) * h(y)
        if let Some(sol) =
            try_separable(residual, &f_xy, func, var, ics, ic_error)
        {
            return Some(sol);
        }

        // 1b. First-order linear: y' + P(x) y = Q(x)
        if let Some(sol) =
            try_first_order_linear(residual, func, var, &y1, ics, ic_error)
        {
            return Some(sol);
        }

        // 1c. Exact ODE & integrating factors μ(x) or μ(y)
        if let Some(sol) =
            try_exact_or_if(residual, &m_xy, &n_xy, func, var, ics, ic_error)
        {
            return Some(sol);
        }

        // 1d. Bernoulli: y' + P(x) y = Q(x) y^n
        if let Some(sol) =
            try_bernoulli(residual, &f_xy, func, var, ics, ic_error)
        {
            return Some(sol);
        }

        // 1e. Homogeneous: y' = F(y / x)
        if let Some(sol) =
            try_homogeneous_1st(residual, &f_xy, func, var, ics, ic_error)
        {
            return Some(sol);
        }

        // 1f. Riccati: y' = P(x) + Q(x) y + R(x) y^2 (with guessable particular solution)
        if let Some(sol) =
            try_riccati(residual, &f_xy, func, var, ics, ic_error)
        {
            return Some(sol);
        }

        // 1f'. Riccati through the linear second-order equation (Airy / Bessel solutions)
        if let Some(sol) = special::try_riccati_linearize(residual, &f_xy, func, var, ics, ic_error) {
            return Some(sol);
        }
    } else {
        // 1g. Clairaut: y = x * y' + g(y')
        if let Some(sol) = try_clairaut(residual, func, var, &y1, ics, ic_error) {
            return Some(sol);
        }
    }

    None
}

fn extract_affine_in_y1(
    residual: &Expr,
    func: &str,
    var: &str,
    y1: &str,
) -> Option<(Expr, Expr)> {
    let a = simplify(&differentiate(residual, y1).ok()?);
    if has_var(&a, y1) {
        return None;
    }
    let b = simplify(&substitute(residual, y1, &Expr::Num(0.0)));
    if has_var(&b, y1) {
        return None;
    }
    // Verify R == A * y' + B numerically at several points
    let pts = [
        (0.7, 1.3, 2.1),
        (1.5, -0.8, -1.4),
        (-0.6, 2.2, 0.9),
        (2.3, 0.5, 3.7),
    ];
    let mut ok = 0usize;
    let mut a_nonzero = false;
    for &(x, y, yp) in &pts {
        let mut env = HashMap::new();
        env.insert(var.to_string(), x);
        env.insert(func.to_string(), y);
        env.insert(y1.to_string(), yp);
        let (Some(rv), Some(av), Some(bv)) = (
            eval_finite(residual, &env),
            eval_finite(&a, &env),
            eval_finite(&b, &env),
        ) else {
            continue;
        };
        if av.abs() > 1e-10 {
            a_nonzero = true;
        }
        let scale = 1.0 + rv.abs() + (av * yp).abs() + bv.abs();
        if (rv - (av * yp + bv)).abs() > 1e-6 * scale {
            return None;
        }
        ok += 1;
    }
    if ok >= 2 && a_nonzero {
        Some((a, b))
    } else {
        None
    }
}

// ----------------------------------------------------------------------------
// 1a. Separable: y' = g(x) * h(y)
// ----------------------------------------------------------------------------

fn try_separable(
    residual: &Expr,
    f_xy: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let (gx, hy) = split_separable(f_xy, var, func)?;
    let gx = simplify_ode_expr(&gx);
    let hy = simplify_ode_expr(&hy);

    // Pure quadrature: y' = g(x) * c
    if !has_var(&hy, func) {
        let integrand = simplify_ode_expr(&mul_clean(gx, hy));
        let anti = symbolic_integrate(&integrand, var).ok()?;
        let c1 = const_name(0);
        let y_gen = simplify_ode_expr(&add_clean(anti, Expr::Var(c1.clone())));
        return finalize_explicit_candidate(
            residual,
            &y_gen,
            func,
            var,
            1,
            &[c1],
            ics,
            "Değişkenlerine ayrılabilir denklem",
            ic_error,
        );
    }

    // Check equilibrium solution for IVP: h(y0) == 0 -> y = y0
    if ics.len() == 1 && ics[0].1 == 0 {
        let y0 = ics[0].2;
        let mut env_y = HashMap::new();
        env_y.insert(func.to_string(), y0);
        if eval_finite(&hy, &env_y).is_some_and(|v| v.abs() < 1e-11) {
            let eq_sol = nice_f64_to_expr(y0);
            if verify_explicit_solution(residual, &eq_sol, func, var, 1, &[], ics) {
                return Some(OdeSolution {
                    solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(eq_sol)),
                    method: "Değişkenlerine ayrılabilir denklem (denge çözümü)".into(),
                    constants: Vec::new(),
                    is_implicit: false,
                    alternatives: Vec::new(),
                });
            }
        }
    }

    let inv_h = simplify_ode_expr(&Expr::Div(Box::new(Expr::Num(1.0)), Box::new(hy)));
    let lhs_y = symbolic_integrate(&inv_h, func)
        .or_else(|_| symbolic_integrate(&flatten_rational_expr(&inv_h), func))
        .ok()?;
    let rhs_x = symbolic_integrate(&gx, var)
        .or_else(|_| symbolic_integrate(&flatten_rational_expr(&gx), var))
        .ok()?;

    // First try inverting the general solution LHS(y) = RHS(x) + C1 with C1 absorbed
    // (e.g. ln|(y-1)/y| = -x + C -> y = 1/(1 - C1 e^x)), so IVPs like y(0)=2 solve for
    // exact rational C1 = 1/2 instead of introducing decimal ln(2).
    let c1 = const_name(0);
    let rhs_with_c = add_clean(rhs_x.clone(), Expr::Var(c1.clone()));
    if let Some(y_gen) = invert_for_var(&lhs_y, func, &rhs_with_c, Some(&c1), None) {
        let y_gen = simplify_ode_expr(&y_gen);
        if let Some(sol) = finalize_explicit_candidate(
            residual,
            &y_gen,
            func,
            var,
            1,
            std::slice::from_ref(&c1),
            ics,
            "Değişkenlerine ayrılabilir denklem",
            ic_error,
        ) {
            return Some(sol);
        }
    }

    // Fallback for IVPs that need branch selection before inversion (e.g. negative sqrt branch
    // y' = x/y, y(0) = -2): compute symbolic C1 = LHS(y0) - RHS(x0) first!
    if ics.len() == 1 && ics[0].1 == 0 {
        let (x0, _, y0) = ics[0];
        let mut env_y0 = HashMap::new();
        env_y0.insert(func.to_string(), y0);
        let mut env_x0 = HashMap::new();
        env_x0.insert(var.to_string(), x0);
        if let (Some(ly0), Some(rx0)) = (eval_finite(&lhs_y, &env_y0), eval_finite(&rhs_x, &env_x0))
        {
            let c1_val = ly0 - rx0;
            let ly0_sym = simplify_ode_expr(&substitute(&lhs_y, func, &nice_f64_to_expr(y0)));
            let rx0_sym = simplify_ode_expr(&substitute(&rhs_x, var, &nice_f64_to_expr(x0)));
            let c1_sym = simplify_ode_expr(&Expr::Sub(Box::new(ly0_sym), Box::new(rx0_sym)));
            let c1_expr = if approx_rational(c1_val, 1000, 1e-9).is_some()
                || approx_rational(c1_val / std::f64::consts::PI, 24, 1e-9).is_some()
            {
                nice_f64_to_expr(c1_val)
            } else {
                c1_sym
            };
            let rhs_num = simplify_ode_expr(&add_clean(rhs_x.clone(), c1_expr.clone()));
            if let Some(y_sol) = invert_for_var(&lhs_y, func, &rhs_num, None, Some((var, x0, y0))) {
                let y_sol = simplify_ode_expr(&y_sol);
                if verify_explicit_solution(residual, &y_sol, func, var, 1, &[], ics) {
                    return Some(OdeSolution {
                        solution: Expr::Equation(
                            Box::new(Expr::Var(func.into())),
                            Box::new(y_sol),
                        ),
                        method: "Değişkenlerine ayrılabilir denklem".into(),
                        constants: Vec::new(),
                        is_implicit: false,
                        alternatives: Vec::new(),
                    });
                }
            }
            // Fallback: implicit IVP solution
            let pot = simplify_ode_expr(&Expr::Sub(Box::new(lhs_y.clone()), Box::new(rhs_x.clone())));
            if verify_implicit_solution(residual, &pot, &c1_expr, func, var, ics) {
                return Some(OdeSolution {
                    solution: Expr::Equation(Box::new(pot), Box::new(c1_expr)),
                    method: "Değişkenlerine ayrılabilir denklem (kapalı çözüm)".into(),
                    constants: Vec::new(),
                    is_implicit: true,
                    alternatives: Vec::new(),
                });
            }
        }
    }

    // Fallback: implicit general solution LHS(y) - RHS(x) = C_1
    if ics.is_empty() {
        let pot = simplify_ode_expr(&Expr::Sub(Box::new(lhs_y), Box::new(rhs_x)));
        let c_expr = Expr::Var(c1.clone());
        if verify_implicit_solution(residual, &pot, &c_expr, func, var, &[]) {
            return Some(OdeSolution {
                solution: Expr::Equation(Box::new(pot), Box::new(c_expr)),
                method: "Değişkenlerine ayrılabilir denklem (kapalı çözüm)".into(),
                constants: vec![c1],
                is_implicit: true,
                alternatives: Vec::new(),
            });
        }
    }

    None
}

fn split_separable(expr: &Expr, x: &str, y: &str) -> Option<(Expr, Expr)> {
    if let Some(pair) = split_separable_structural(expr, x, y) {
        return Some(pair);
    }
    split_separable_rank1(expr, x, y)
}

fn split_separable_structural(expr: &Expr, x: &str, y: &str) -> Option<(Expr, Expr)> {
    if !has_var(expr, y) {
        return Some((expr.clone(), Expr::Num(1.0)));
    }
    if !has_var(expr, x) {
        return Some((Expr::Num(1.0), expr.clone()));
    }
    match expr {
        Expr::Neg(a) => {
            let (gx, hy) = split_separable_structural(a, x, y)?;
            Some((neg_clean(gx), hy))
        }
        Expr::Mul(a, b) => {
            let (gx1, hy1) = split_separable_structural(a, x, y)?;
            let (gx2, hy2) = split_separable_structural(b, x, y)?;
            Some((mul_clean(gx1, gx2), mul_clean(hy1, hy2)))
        }
        Expr::Div(a, b) => {
            let (gx1, hy1) = split_separable_structural(a, x, y)?;
            let (gx2, hy2) = split_separable_structural(b, x, y)?;
            Some((
                Expr::Div(Box::new(gx1), Box::new(gx2)),
                Expr::Div(Box::new(hy1), Box::new(hy2)),
            ))
        }
        Expr::Pow(base, exp) => {
            if matches!(base.as_ref(), Expr::Var(v) if v == "e")
                && let Some((ux, vy)) = split_additive(exp, x, y) {
                    return Some((e_pow(ux), e_pow(vy)));
                }
            if !has_var(exp, x) && !has_var(exp, y) {
                let (gx, hy) = split_separable_structural(base, x, y)?;
                return Some((
                    Expr::Pow(Box::new(gx), exp.clone()),
                    Expr::Pow(Box::new(hy), exp.clone()),
                ));
            }
            None
        }
        Expr::Call(name, arg) if name == "exp" => {
            let (ux, vy) = split_additive(arg, x, y)?;
            Some((e_pow(ux), e_pow(vy)))
        }
        _ => None,
    }
}

fn split_additive(expr: &Expr, x: &str, y: &str) -> Option<(Expr, Expr)> {
    if !has_var(expr, y) {
        return Some((expr.clone(), Expr::Num(0.0)));
    }
    if !has_var(expr, x) {
        return Some((Expr::Num(0.0), expr.clone()));
    }
    match expr {
        Expr::Add(a, b) => {
            let (ux1, vy1) = split_additive(a, x, y)?;
            let (ux2, vy2) = split_additive(b, x, y)?;
            Some((add_clean(ux1, ux2), add_clean(vy1, vy2)))
        }
        Expr::Sub(a, b) => {
            let (ux1, vy1) = split_additive(a, x, y)?;
            let (ux2, vy2) = split_additive(b, x, y)?;
            Some((
                Expr::Sub(Box::new(ux1), Box::new(ux2)),
                Expr::Sub(Box::new(vy1), Box::new(vy2)),
            ))
        }
        Expr::Neg(a) => {
            let (ux, vy) = split_additive(a, x, y)?;
            Some((neg_clean(ux), neg_clean(vy)))
        }
        _ => None,
    }
}

/// Rank-1 separability detector: checks `f(x, y) * f(x0, y0) == f(x, y0) * f(x0, y)`
/// to factor sums like `x*y + x = x*(y + 1)` or `x^2*y + x^2 + y + 1 = (x^2 + 1)(y + 1)`.
fn split_separable_rank1(f: &Expr, x: &str, y: &str) -> Option<(Expr, Expr)> {
    let anchors = [
        (1.0, 1.0),
        (1.0, 0.0),
        (0.0, 1.0),
        (2.0, 1.0),
        (1.0, 2.0),
        (-1.0, 1.0),
        (1.0, -1.0),
        (2.0, 2.0),
    ];
    let checks = [
        (0.37, 1.29),
        (1.41, -0.73),
        (-0.83, 1.67),
        (2.19, 0.61),
        (0.53, 2.31),
        (-1.21, -0.57),
    ];
    for &(x0, y0) in &anchors {
        let mut env0 = HashMap::new();
        env0.insert(x.to_string(), x0);
        env0.insert(y.to_string(), y0);
        let Some(f00) = eval_finite(f, &env0) else {
            continue;
        };
        if f00.abs() < 1e-8 {
            continue;
        }
        let gx = simplify(&substitute(f, y, &Expr::Num(y0)));
        let hy = simplify(&Expr::Div(
            Box::new(substitute(f, x, &Expr::Num(x0))),
            Box::new(nice_f64_to_expr(f00)),
        ));
        if has_var(&gx, y) || has_var(&hy, x) {
            continue;
        }
        let mut valid = 0usize;
        let mut mismatch = false;
        for &(cx, cy) in &checks {
            let mut env = HashMap::new();
            env.insert(x.to_string(), cx);
            env.insert(y.to_string(), cy);
            let (Some(fv), Some(gv), Some(hv)) = (
                eval_finite(f, &env),
                eval_finite(&gx, &env),
                eval_finite(&hy, &env),
            ) else {
                continue;
            };
            let prod = gv * hv;
            if (fv - prod).abs() > 1e-7 * (1.0 + fv.abs() + prod.abs()) {
                mismatch = true;
                break;
            }
            valid += 1;
        }
        if !mismatch && valid >= 4 {
            return Some((gx, hy));
        }
    }
    None
}

/// Attempts to invert `lhs(var) = rhs` explicitly for `var`.
/// If `absorb_const` is `Some("C_1")` and `rhs` contains `+ C_1`, absorbs `±e^{C_1}` into `C_1`.
/// If `ic_hint` is `Some((indep_var, x0, y0))`, selects the matching sign branch for even roots/quadratics.
fn invert_for_var(
    lhs: &Expr,
    var: &str,
    rhs: &Expr,
    absorb_const: Option<&str>,
    ic_hint: Option<(&str, f64, f64)>,
) -> Option<Expr> {
    let s = simplify(lhs);
    if !has_var(&s, var) {
        return None;
    }

    // 1. Direct variable: var = rhs
    if matches!(&s, Expr::Var(v) if v == var) {
        return Some(rhs.clone());
    }

    // 2. Affine in var: a * var + b = rhs
    if let Some((a, b)) = as_affine_in(&s, var) {
        return Some(simplify_ode_expr(&Expr::Div(
            Box::new(Expr::Sub(Box::new(rhs.clone()), Box::new(b))),
            Box::new(a),
        )));
    }

    // 3. Difference of two logs with equal opposite weights:
    //    k * ln|a1*y + b1| - k * ln|a2*y + b2| = rhs  (covers logistic & partial fractions!)
    if let Some(y_sol) = try_invert_log_difference(&s, var, rhs, absorb_const, ic_hint) {
        return Some(y_sol);
    }

    // 4. Outer unary/binary wrappers that do not involve `var` on one side
    match &s {
        Expr::Neg(a) => {
            return invert_for_var(a, var, &neg_clean(rhs.clone()), absorb_const, ic_hint);
        }
        Expr::Add(a, b) => {
            if !has_var(a, var) {
                return invert_for_var(
                    b,
                    var,
                    &Expr::Sub(Box::new(rhs.clone()), a.clone()),
                    absorb_const,
                    ic_hint,
                );
            }
            if !has_var(b, var) {
                return invert_for_var(
                    a,
                    var,
                    &Expr::Sub(Box::new(rhs.clone()), b.clone()),
                    absorb_const,
                    ic_hint,
                );
            }
        }
        Expr::Sub(a, b) => {
            if !has_var(a, var) {
                return invert_for_var(
                    b,
                    var,
                    &Expr::Sub(a.clone(), Box::new(rhs.clone())),
                    absorb_const,
                    ic_hint,
                );
            }
            if !has_var(b, var) {
                return invert_for_var(
                    a,
                    var,
                    &Expr::Add(Box::new(rhs.clone()), b.clone()),
                    absorb_const,
                    ic_hint,
                );
            }
        }
        Expr::Mul(a, b) => {
            if !has_var(a, var) {
                return invert_for_var(
                    b,
                    var,
                    &Expr::Div(Box::new(rhs.clone()), a.clone()),
                    absorb_const,
                    ic_hint,
                );
            }
            if !has_var(b, var) {
                return invert_for_var(
                    a,
                    var,
                    &Expr::Div(Box::new(rhs.clone()), b.clone()),
                    absorb_const,
                    ic_hint,
                );
            }
        }
        Expr::Div(a, b) => {
            if !has_var(b, var) {
                return invert_for_var(
                    a,
                    var,
                    &Expr::Mul(Box::new(rhs.clone()), b.clone()),
                    absorb_const,
                    ic_hint,
                );
            }
            if !has_var(a, var) {
                return invert_for_var(
                    b,
                    var,
                    &Expr::Div(a.clone(), Box::new(rhs.clone())),
                    absorb_const,
                    ic_hint,
                );
            }
            // Linear-fractional (Möbius) form: (a1*y + b1) / (a2*y + b2) = rhs
            if let (Some((a1, b1)), Some((a2, b2))) = (as_affine_in(a, var), as_affine_in(b, var)) {
                let num = simplify_ode_expr(&Expr::Sub(
                    Box::new(mul_clean(rhs.clone(), b2)),
                    Box::new(b1),
                ));
                let den = simplify_ode_expr(&Expr::Sub(
                    Box::new(a1),
                    Box::new(mul_clean(rhs.clone(), a2)),
                ));
                return Some(simplify_ode_expr(&Expr::Div(Box::new(num), Box::new(den))));
            }
        }
        Expr::Pow(base, exp) => {
            if !has_var(exp, var)
                && let Some(p) = eval_finite(exp, &HashMap::new())
                    && p.abs() > 1e-12 {
                        let inv_p = 1.0 / p;
                        let is_even = (p - p.round()).abs() < 1e-9 && (p.round() as i64) % 2 == 0;
                        let pos_rhs = if (inv_p - 0.5).abs() < 1e-9 {
                            Expr::Call("sqrt".into(), Box::new(rhs.clone()))
                        } else {
                            Expr::Pow(Box::new(rhs.clone()), Box::new(nice_f64_to_expr(inv_p)))
                        };
                        if is_even {
                            // Try both + and - branches if IC hint is provided
                            if let Some((ivar, x0, y0)) = ic_hint {
                                let pos_sol = invert_for_var(base, var, &pos_rhs, None, ic_hint);
                                let neg_sol = invert_for_var(
                                    base,
                                    var,
                                    &neg_clean(pos_rhs.clone()),
                                    None,
                                    ic_hint,
                                );
                                return pick_branch_for_ic(pos_sol, neg_sol, ivar, x0, y0);
                            }
                        }
                        return invert_for_var(base, var, &pos_rhs, None, ic_hint);
                    }
            if matches!(base.as_ref(), Expr::Var(v) if v == "e") {
                let ln_rhs = Expr::Call("ln".into(), Box::new(rhs.clone()));
                return invert_for_var(exp, var, &ln_rhs, None, ic_hint);
            }
        }
        Expr::Call(name, arg) => match name.as_str() {
            "ln" => {
                let inner = match arg.as_ref() {
                    Expr::Abs(u) => u.as_ref(),
                    u => u,
                };
                let exp_rhs = exponentiate_absorbing_const(rhs, absorb_const);
                // If `inner` is negative at IC point (e.g. ln|y| with y0 < 0 and no free C_1),
                // use `-e^{rhs}` when `absorb_const` is None!
                if absorb_const.is_none()
                    && matches!(arg.as_ref(), Expr::Abs(_))
                    && let Some((ivar, x0, y0)) = ic_hint
                {
                    let pos_sol = invert_for_var(inner, var, &exp_rhs, None, ic_hint);
                    let neg_sol =
                        invert_for_var(inner, var, &neg_clean(exp_rhs.clone()), None, ic_hint);
                    return pick_branch_for_ic(pos_sol, neg_sol, ivar, x0, y0);
                }
                return invert_for_var(inner, var, &exp_rhs, None, ic_hint);
            }
            "exp" => {
                let ln_rhs = Expr::Call("ln".into(), Box::new(rhs.clone()));
                return invert_for_var(arg, var, &ln_rhs, None, ic_hint);
            }
            "sqrt" => {
                let sq_rhs = Expr::Pow(Box::new(rhs.clone()), Box::new(Expr::Num(2.0)));
                return invert_for_var(arg, var, &sq_rhs, None, ic_hint);
            }
            "arctan" | "atan" => {
                let tan_rhs = Expr::Call("tan".into(), Box::new(rhs.clone()));
                return invert_for_var(arg, var, &tan_rhs, None, ic_hint);
            }
            "arcsin" | "asin" => {
                let sin_rhs = Expr::Call("sin".into(), Box::new(rhs.clone()));
                return invert_for_var(arg, var, &sin_rhs, None, ic_hint);
            }
            "arccos" | "acos" => {
                let cos_rhs = Expr::Call("cos".into(), Box::new(rhs.clone()));
                return invert_for_var(arg, var, &cos_rhs, None, ic_hint);
            }
            "asinh" => {
                let sinh_rhs = Expr::Call("sinh".into(), Box::new(rhs.clone()));
                return invert_for_var(arg, var, &sinh_rhs, None, ic_hint);
            }
            "atanh" => {
                let tanh_rhs = Expr::Call("tanh".into(), Box::new(rhs.clone()));
                return invert_for_var(arg, var, &tanh_rhs, None, ic_hint);
            }
            _ => {}
        },
        _ => {}
    }

    // 5. Quadratic in var: A*y^2 + B*y + D = rhs  (covers e.g. y^2 + 2y = F(x))
    if let Some((qa, qb, qd)) = as_quadratic_in(&s, var) {
        let c_term = Expr::Sub(Box::new(qd), Box::new(rhs.clone()));
        let disc = simplify_ode_expr(&Expr::Sub(
            Box::new(Expr::Pow(Box::new(qb.clone()), Box::new(Expr::Num(2.0)))),
            Box::new(Expr::Mul(
                Box::new(Expr::Num(4.0)),
                Box::new(Expr::Mul(Box::new(qa.clone()), Box::new(c_term))),
            )),
        ));
        let sqrt_disc = Expr::Call("sqrt".into(), Box::new(disc));
        let denom = mul_clean(Expr::Num(2.0), qa);
        let pos = simplify_ode_expr(&Expr::Div(
            Box::new(add_clean(neg_clean(qb.clone()), sqrt_disc.clone())),
            Box::new(denom.clone()),
        ));
        let neg = simplify_ode_expr(&Expr::Div(
            Box::new(Expr::Sub(Box::new(neg_clean(qb)), Box::new(sqrt_disc))),
            Box::new(denom),
        ));
        if let Some((ivar, x0, y0)) = ic_hint {
            return pick_branch_for_ic(Some(pos), Some(neg), ivar, x0, y0);
        }
        return Some(pos);
    }

    None
}

fn pick_branch_for_ic(
    pos: Option<Expr>,
    neg: Option<Expr>,
    ivar: &str,
    x0: f64,
    y0: f64,
) -> Option<Expr> {
    let mut env = HashMap::new();
    env.insert(ivar.to_string(), x0);
    let err_pos = pos
        .as_ref()
        .and_then(|e| eval_finite(e, &env))
        .map(|v| (v - y0).abs());
    let err_neg = neg
        .as_ref()
        .and_then(|e| eval_finite(e, &env))
        .map(|v| (v - y0).abs());
    match (err_pos, err_neg) {
        (Some(ep), Some(en)) => {
            if ep <= en {
                pos
            } else {
                neg
            }
        }
        (Some(_), None) => pos,
        (None, Some(_)) => neg,
        (None, None) => pos.or(neg),
    }
}

/// Computes `e^{rhs}` while absorbing an additive `k * C_1` term into a multiplicative `C_1`.
fn exponentiate_absorbing_const(rhs: &Expr, absorb_const: Option<&str>) -> Expr {
    if let Some(c_name) = absorb_const
        && let Some((k, rest)) = extract_linear_term(rhs, c_name)
            && k.abs() > 1e-12 && !has_var(&rest, c_name) {
                return simplify_ode_expr(&mul_clean(
                    Expr::Var(c_name.to_string()),
                    simplify_e_of(&rest),
                ));
            }
    simplify_e_of(rhs)
}

/// Extracts `(k, rest)` such that `expr = k * Var(target) + rest` where `rest` has no `target`.
fn extract_linear_term(expr: &Expr, target: &str) -> Option<(f64, Expr)> {
    let dk = simplify(&differentiate(expr, target).ok()?);
    let k = eval_finite(&dk, &HashMap::new())?;
    let rest = simplify(&substitute(expr, target, &Expr::Num(0.0)));
    if has_var(&rest, target) {
        return None;
    }
    Some((k, rest))
}

fn try_invert_log_difference(
    lhs: &Expr,
    var: &str,
    rhs: &Expr,
    absorb_const: Option<&str>,
    ic_hint: Option<(&str, f64, f64)>,
) -> Option<Expr> {
    let mut terms = Vec::new();
    collect_signed_sum_terms(lhs, 1.0, &mut terms);
    if terms.len() != 2 {
        return None;
    }
    let (k1, u1) = extract_const_mul_ln(&terms[0].1)?;
    let (k2, u2) = extract_const_mul_ln(&terms[1].1)?;
    let w1 = terms[0].0 * k1;
    let w2 = terms[1].0 * k2;
    if (w1 + w2).abs() > 1e-9 || w1.abs() < 1e-12 {
        return None;
    }
    let u1_inner = match u1 {
        Expr::Abs(u) => *u,
        u => u,
    };
    let u2_inner = match u2 {
        Expr::Abs(u) => *u,
        u => u,
    };
    let (a1, b1) = as_affine_in(&u1_inner, var)?;
    let (a2, b2) = as_affine_in(&u2_inner, var)?;
    // w1 * ln|u1 / u2| = rhs  =>  u1 / u2 = ±K where K = exp(rhs / w1) (absorbing C1 if free)
    let scaled_rhs = simplify_ode_expr(&Expr::Div(
        Box::new(rhs.clone()),
        Box::new(nice_f64_to_expr(w1)),
    ));
    let k_expr = exponentiate_absorbing_const(&scaled_rhs, absorb_const);
    let solve_for_k = |k: Expr| -> Expr {
        let num = simplify_ode_expr(&Expr::Sub(
            Box::new(mul_clean(k.clone(), b2.clone())),
            Box::new(b1.clone()),
        ));
        let den = simplify_ode_expr(&Expr::Sub(
            Box::new(a1.clone()),
            Box::new(mul_clean(k, a2.clone())),
        ));
        simplify_ode_expr(&Expr::Div(Box::new(num), Box::new(den)))
    };
    let pos = solve_for_k(k_expr.clone());
    if absorb_const.is_none()
        && let Some((ivar, x0, y0)) = ic_hint
    {
        let neg = solve_for_k(neg_clean(k_expr));
        return pick_branch_for_ic(Some(pos), Some(neg), ivar, x0, y0);
    }
    Some(pos)
}

fn collect_signed_sum_terms(expr: &Expr, sign: f64, out: &mut Vec<(f64, Expr)>) {
    match expr {
        Expr::Add(a, b) => {
            collect_signed_sum_terms(a, sign, out);
            collect_signed_sum_terms(b, sign, out);
        }
        Expr::Sub(a, b) => {
            collect_signed_sum_terms(a, sign, out);
            collect_signed_sum_terms(b, -sign, out);
        }
        Expr::Neg(a) => collect_signed_sum_terms(a, -sign, out),
        other => out.push((sign, other.clone())),
    }
}

fn as_affine_in(expr: &Expr, var: &str) -> Option<(Expr, Expr)> {
    let a = simplify(&differentiate(expr, var).ok()?);
    if has_var(&a, var) {
        return None;
    }
    if matches!(&a, Expr::Num(v) if v.abs() < 1e-13) {
        return None;
    }
    let b = simplify(&substitute(expr, var, &Expr::Num(0.0)));
    if has_var(&b, var) {
        return None;
    }
    Some((a, b))
}

fn as_quadratic_in(expr: &Expr, var: &str) -> Option<(Expr, Expr, Expr)> {
    let d1 = simplify(&differentiate(expr, var).ok()?);
    let d2 = simplify(&differentiate(&d1, var).ok()?);
    if has_var(&d2, var) {
        return None;
    }
    if matches!(&d2, Expr::Num(v) if v.abs() < 1e-13) {
        return None;
    }
    let qa = simplify(&Expr::Div(Box::new(d2), Box::new(Expr::Num(2.0))));
    let qb = simplify(&substitute(&d1, var, &Expr::Num(0.0)));
    let qd = simplify(&substitute(expr, var, &Expr::Num(0.0)));
    if has_var(&qa, var) || has_var(&qb, var) || has_var(&qd, var) {
        return None;
    }
    Some((qa, qb, qd))
}

// ----------------------------------------------------------------------------
// 1b. First-Order Linear: y' + P(x) y = Q(x)
// ----------------------------------------------------------------------------

fn try_first_order_linear(
    residual: &Expr,
    func: &str,
    var: &str,
    y1: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let a1 = simplify(&differentiate(residual, y1).ok()?);
    if has_any_func_or_deriv(&a1, func) {
        return None;
    }
    let r0 = simplify(&substitute(residual, y1, &Expr::Num(0.0)));
    if has_var(&r0, y1) {
        return None;
    }
    let a0 = simplify(&differentiate(&r0, func).ok()?);
    if has_any_func_or_deriv(&a0, func) {
        return None;
    }
    let neg_q = simplify(&substitute(&r0, func, &Expr::Num(0.0)));
    if has_any_func_or_deriv(&neg_q, func) {
        return None;
    }

    // Verify linearity: R == a1 * y' + a0 * y + neg_q
    let pts = [(0.7, 1.3, 2.1), (1.4, -0.9, 0.6), (-0.5, 2.0, -1.2)];
    let mut ok = 0usize;
    for &(x, y, yp) in &pts {
        let mut env = HashMap::new();
        env.insert(var.to_string(), x);
        env.insert(func.to_string(), y);
        env.insert(y1.to_string(), yp);
        let (Some(rv), Some(v1), Some(v0), Some(vq)) = (
            eval_finite(residual, &env),
            eval_finite(&a1, &env),
            eval_finite(&a0, &env),
            eval_finite(&neg_q, &env),
        ) else {
            continue;
        };
        let pred = v1 * yp + v0 * y + vq;
        if (rv - pred).abs() > 1e-6 * (1.0 + rv.abs() + pred.abs()) {
            return None;
        }
        ok += 1;
    }
    if ok < 2 {
        return None;
    }

    if let Some(y) = reductions::quadratic_factor(&a1, &a0, &neg_q, var) {
        return finalize_explicit_candidate(
            residual,
            &y,
            func,
            var,
            1,
            &[const_name(0)],
            ics,
            "Doğrusal denklem (karekök integrasyon çarpanı)",
            ic_error,
        );
    }
    let p_x = simplify_ode_expr(&Expr::Div(Box::new(a0), Box::new(a1.clone())));
    let q_x = simplify_ode_expr(&Expr::Div(
        Box::new(neg_clean(neg_q)),
        Box::new(a1),
    ));

    let y_gen = solve_first_order_linear_pq(&p_x, &q_x, var, &const_name(0))?;
    finalize_explicit_candidate(
        residual,
        &y_gen,
        func,
        var,
        1,
        &[const_name(0)],
        ics,
        "Birinci mertebe doğrusal denklem (integrasyon çarpanı)",
        ic_error,
    )
}

fn solve_first_order_linear_pq(p_x: &Expr, q_x: &Expr, var: &str, c_name: &str) -> Option<Expr> {
    let p_clean = simplify_ode_expr(&flatten_rational_expr(p_x));
    let q_clean = simplify_ode_expr(&flatten_rational_expr(q_x));
    let int_p = symbolic_integrate(&p_clean, var)
        .or_else(|_| symbolic_integrate(p_x, var))
        .ok()?;
    let mu = simplify_integrating_factor(&int_p);
    let is_q_zero = is_identically_zero_1d(&q_clean, var);
    let int_mu_q = if is_q_zero {
        Expr::Num(0.0)
    } else {
        let raw_prod = mul_clean(mu.clone(), q_clean);
        let integrand_flat = simplify_ode_expr(&flatten_rational_expr(&raw_prod));
        let integrand_ode = simplify_ode_expr(&raw_prod);
        symbolic_integrate(&integrand_flat, var)
            .or_else(|_| symbolic_integrate(&integrand_ode, var))
            .ok()?
    };
    let num = add_clean(int_mu_q, Expr::Var(c_name.to_string()));
    let sol = simplify_ode_expr(&Expr::Div(Box::new(num), Box::new(mu)));
    Some(sol)
}

fn is_identically_zero_1d(expr: &Expr, var: &str) -> bool {
    if matches!(expr, Expr::Num(v) if v.abs() < 1e-13) {
        return true;
    }
    let pts = [0.37, 0.91, 1.57, -0.63, 2.23];
    let mut ok = 0usize;
    for &x in &pts {
        let mut env = HashMap::new();
        env.insert(var.to_string(), x);
        if let Some(v) = eval_finite(expr, &env) {
            if v.abs() > 1e-11 {
                return false;
            }
            ok += 1;
        }
    }
    ok >= 3
}

// ----------------------------------------------------------------------------
// 1c. Exact ODEs and Integrating Factors μ(x) or μ(y)
// ----------------------------------------------------------------------------

fn try_exact_or_if(
    residual: &Expr,
    m_xy: &Expr,
    n_xy: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let my = simplify(&differentiate(m_xy, func).ok()?);
    let nx = simplify(&differentiate(n_xy, var).ok()?);
    let diff = simplify(&Expr::Sub(Box::new(my), Box::new(nx)));

    if is_identically_zero_2d(&diff, var, func) {
        return solve_exact_mn(
            residual,
            m_xy,
            n_xy,
            func,
            var,
            ics,
            "Tam diferansiyel denklem",
            ic_error,
        );
    }

    // Try integrating factor μ(x): (M_y - N_x) / N depends only on x
    let rx_raw = simplify_algebraic(&Expr::Div(Box::new(diff.clone()), Box::new(n_xy.clone())));
    if let Some(rx_clean) = extract_independent_of(&rx_raw, var, func)
        && let Ok(int_rx) = symbolic_integrate(&rx_clean, var) {
            let mu_x = simplify_integrating_factor(&int_rx);
            let m2 = simplify_ode_expr(&mul_clean(mu_x.clone(), m_xy.clone()));
            let n2 = simplify_ode_expr(&mul_clean(mu_x, n_xy.clone()));
            if let Some(sol) = solve_exact_mn(
                residual,
                &m2,
                &n2,
                func,
                var,
                ics,
                "Tam diferansiyel denklem (integrasyon çarpanı μ(x))",
                ic_error,
            ) {
                return Some(sol);
            }
        }

    // Try integrating factor μ(y): (N_x - M_y) / M depends only on y
    let ry_raw = simplify_algebraic(&Expr::Div(
        Box::new(neg_clean(diff)),
        Box::new(m_xy.clone()),
    ));
    if let Some(ry_clean) = extract_independent_of(&ry_raw, func, var)
        && let Ok(int_ry) = symbolic_integrate(&ry_clean, func) {
            let mu_y = simplify_integrating_factor(&int_ry);
            let m2 = simplify_ode_expr(&mul_clean(mu_y.clone(), m_xy.clone()));
            let n2 = simplify_ode_expr(&mul_clean(mu_y, n_xy.clone()));
            if let Some(sol) = solve_exact_mn(
                residual,
                &m2,
                &n2,
                func,
                var,
                ics,
                "Tam diferansiyel denklem (integrasyon çarpanı μ(y))",
                ic_error,
            ) {
                return Some(sol);
            }
        }

    None
}

fn solve_exact_mn(
    residual: &Expr,
    m_xy: &Expr,
    n_xy: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    method: &str,
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    // F(x, y) = ∫ M(x, y) dx + h(y), where h'(y) = N(x, y) - ∂/∂y (∫ M dx)
    let psi1 = symbolic_integrate(m_xy, var).ok()?;
    let dpsi1_dy = simplify(&differentiate(&psi1, func).ok()?);
    let h_prime_raw = simplify(&Expr::Sub(Box::new(n_xy.clone()), Box::new(dpsi1_dy)));
    let h_prime_y = extract_independent_of(&h_prime_raw, func, var)?;
    let h_y = if is_identically_zero_1d(&h_prime_y, func) {
        Expr::Num(0.0)
    } else {
        symbolic_integrate(&h_prime_y, func).ok()?
    };
    let potential = simplify_ode_expr(&add_clean(psi1, h_y));
    let c1 = const_name(0);

    // If IVP with y(x0) = y0, determine C_1 = F(x0, y0)
    if ics.len() == 1 && ics[0].1 == 0 {
        let (x0, _, y0) = ics[0];
        let mut env = HashMap::new();
        env.insert(var.to_string(), x0);
        env.insert(func.to_string(), y0);
        let Some(c_val) = eval_finite(&potential, &env) else {
            *ic_error = Some(format!(
                "Başlangıç koşulu noktası ({var} = {x0}, {func} = {y0}) çözümün tanım kümesi dışında."
            ));
            return None;
        };
        let c_expr = nice_f64_to_expr(c_val);
        if let Some(y_sol) = invert_for_var(&potential, func, &c_expr, None, Some((var, x0, y0))) {
            let y_sol = simplify_ode_expr(&y_sol);
            if verify_explicit_solution(residual, &y_sol, func, var, 1, &[], ics) {
                return Some(OdeSolution {
                    solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(y_sol)),
                    method: method.into(),
                    constants: Vec::new(),
                    is_implicit: false,
                    alternatives: Vec::new(),
                });
            }
        }
        if verify_implicit_solution(residual, &potential, &c_expr, func, var, ics) {
            return Some(OdeSolution {
                solution: Expr::Equation(Box::new(potential), Box::new(c_expr)),
                method: format!("{method} (kapalı çözüm)"),
                constants: Vec::new(),
                is_implicit: true,
                alternatives: Vec::new(),
            });
        }
        return None;
    }

    // General solution: try isolating y from F(x, y) = C_1
    let c_var = Expr::Var(c1.clone());
    if let Some(y_gen) = invert_for_var(&potential, func, &c_var, Some(&c1), None) {
        let y_gen = simplify_ode_expr(&y_gen);
        if let Some(sol) = finalize_explicit_candidate(
            residual,
            &y_gen,
            func,
            var,
            1,
            std::slice::from_ref(&c1),
            ics,
            method,
            ic_error,
        ) {
            return Some(sol);
        }
    }

    // Fallback: implicit general solution F(x, y) = C_1
    if ics.is_empty() && verify_implicit_solution(residual, &potential, &c_var, func, var, &[]) {
        return Some(OdeSolution {
            solution: Expr::Equation(Box::new(potential), Box::new(c_var)),
            method: format!("{method} (kapalı çözüm)"),
            constants: vec![c1],
            is_implicit: true,
            alternatives: Vec::new(),
        });
    }

    None
}

fn is_identically_zero_2d(expr: &Expr, x: &str, y: &str) -> bool {
    if matches!(expr, Expr::Num(v) if v.abs() < 1e-13) {
        return true;
    }
    let pts = [
        (0.5, 1.3),
        (1.7, 0.6),
        (-0.8, 1.9),
        (2.1, -1.1),
        (0.4, -0.7),
    ];
    let mut ok = 0usize;
    for &(xv, yv) in &pts {
        let mut env = HashMap::new();
        env.insert(x.to_string(), xv);
        env.insert(y.to_string(), yv);
        if let Some(v) = eval_finite(expr, &env) {
            if v.abs() > 1e-7 {
                return false;
            }
            ok += 1;
        }
    }
    ok >= 3
}

/// Checks if `expr` is independent of `dropped_var` (depending at most on `kept_var`),
/// and returns a cleaned expression free of `dropped_var`.
fn extract_independent_of(expr: &Expr, kept_var: &str, dropped_var: &str) -> Option<Expr> {
    let s = simplify_ode_expr(expr);
    if !has_var(&s, dropped_var) {
        return Some(s);
    }
    // Check numerically if varying `dropped_var` leaves value unchanged
    let kept_pts = [0.6, 1.3, 2.1, -0.7];
    let drop_pts = [0.5, 1.4, -0.9, 2.3];
    let mut verified_kept = 0usize;
    for &kv in &kept_pts {
        let mut base: Option<f64> = None;
        let mut same = 0usize;
        for &dv in &drop_pts {
            let mut env = HashMap::new();
            env.insert(kept_var.to_string(), kv);
            env.insert(dropped_var.to_string(), dv);
            let Some(v) = eval_finite(&s, &env) else {
                continue;
            };
            if let Some(b) = base {
                if (v - b).abs() > 1e-7 * (1.0 + b.abs() + v.abs()) {
                    return None;
                }
                same += 1;
            } else {
                base = Some(v);
            }
        }
        if same >= 2 {
            verified_kept += 1;
        }
    }
    if verified_kept < 2 {
        return None;
    }
    for &anchor in &[1.0, 0.0, 2.0, -1.0] {
        let sub = simplify_ode_expr(&substitute(&s, dropped_var, &Expr::Num(anchor)));
        if !has_var(&sub, dropped_var) {
            let mut env = HashMap::new();
            env.insert(kept_var.to_string(), 1.3);
            if eval_finite(&sub, &env).is_some() {
                return Some(sub);
            }
        }
    }
    None
}

// ----------------------------------------------------------------------------
// 1d. Bernoulli: y' + P(x) y = Q(x) y^n  (n != 0, 1)
// ----------------------------------------------------------------------------

fn try_bernoulli(
    residual: &Expr,
    f_xy: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    // g(x, y) = f(x, y) / y = -P(x) + Q(x) y^{n-1}
    // n = y * g_yy / g_y + 2
    let g = simplify(&Expr::Div(
        Box::new(f_xy.clone()),
        Box::new(Expr::Var(func.into())),
    ));
    let g_y = simplify(&differentiate(&g, func).ok()?);
    let g_yy = simplify(&differentiate(&g_y, func).ok()?);

    let pts = [(0.7, 1.3), (1.5, 2.1), (0.4, 0.8), (2.2, 1.7)];
    let mut n_est: Option<f64> = None;
    let mut ok = 0usize;
    for &(xv, yv) in &pts {
        let mut env = HashMap::new();
        env.insert(var.to_string(), xv);
        env.insert(func.to_string(), yv);
        let (Some(gy_v), Some(gyy_v)) = (eval_finite(&g_y, &env), eval_finite(&g_yy, &env)) else {
            continue;
        };
        if gy_v.abs() < 1e-10 {
            continue;
        }
        let cand_n = yv * gyy_v / gy_v + 2.0;
        if let Some(prev) = n_est {
            if (cand_n - prev).abs() > 1e-5 * (1.0 + prev.abs()) {
                return None;
            }
        } else {
            n_est = Some(cand_n);
        }
        ok += 1;
    }
    let n = n_est?;
    if ok < 2 || n.abs() < 1e-6 || (n - 1.0).abs() < 1e-6 {
        return None;
    }
    let n_clean = if (n - n.round()).abs() < 1e-6 {
        n.round()
    } else if let Some(r) = approx_rational(n, 24, 1e-6) {
        r.to_f64()
    } else {
        n
    };
    let n_expr = nice_f64_to_expr(n_clean);
    let one_minus_n = 1.0 - n_clean;

    // Extract Q(x) = g_y(x, y0) / ((n - 1) * y0^{n - 2}) and P(x) = Q(x) * y0^{n - 1} - g(x, y0)
    let mut pq: Option<(Expr, Expr)> = None;
    for &y0 in &[1.0, 2.0, 0.5] {
        let gy_y0 = simplify_ode_expr(&substitute(&g_y, func, &Expr::Num(y0)));
        let g_y0 = simplify_ode_expr(&substitute(&g, func, &Expr::Num(y0)));
        let denom = (n_clean - 1.0) * y0.powf(n_clean - 2.0);
        if !denom.is_finite() || denom.abs() < 1e-12 {
            continue;
        }
        let q_x = simplify_ode_expr(&flatten_rational_expr(&Expr::Div(
            Box::new(gy_y0),
            Box::new(nice_f64_to_expr(denom)),
        )));
        let scale_p = y0.powf(n_clean - 1.0);
        let p_x = simplify_ode_expr(&flatten_rational_expr(&Expr::Sub(
            Box::new(mul_clean(nice_f64_to_expr(scale_p), q_x.clone())),
            Box::new(g_y0),
        )));
        if has_var(&p_x, func) || has_var(&q_x, func) {
            continue;
        }
        // Verify f(x, y) == -P(x) y + Q(x) y^n
        let mut verified = 0usize;
        let mut bad = false;
        for &(xv, yv) in &pts {
            let mut env = HashMap::new();
            env.insert(var.to_string(), xv);
            env.insert(func.to_string(), yv);
            let (Some(fv), Some(pv), Some(qv)) = (
                eval_finite(f_xy, &env),
                eval_finite(&p_x, &env),
                eval_finite(&q_x, &env),
            ) else {
                continue;
            };
            let pred = -pv * yv + qv * yv.powf(n_clean);
            if (fv - pred).abs() > 1e-6 * (1.0 + fv.abs() + pred.abs()) {
                bad = true;
                break;
            }
            verified += 1;
        }
        if !bad && verified >= 3 {
            pq = Some((p_x, q_x));
            break;
        }
    }
    let (p_x, q_x) = pq?;

    // Check trivial equilibrium y(x) = 0 when n > 0 and IC has y(x0) = 0
    if n_clean > 0.0 && ics.len() == 1 && ics[0].1 == 0 && ics[0].2.abs() < 1e-12 {
        let zero = Expr::Num(0.0);
        if verify_explicit_solution(residual, &zero, func, var, 1, &[], ics) {
            return Some(OdeSolution {
                solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(zero)),
                method: "Bernoulli denklemi (sıfır çözümü)".into(),
                constants: Vec::new(),
                is_implicit: false,
                alternatives: Vec::new(),
            });
        }
    }

    // Substitute u = y^{1 - n} => u' + (1 - n) P(x) u = (1 - n) Q(x)
    let c1 = const_name(0);
    let factor = nice_f64_to_expr(one_minus_n);
    let p_u = simplify_ode_expr(&mul_clean(factor.clone(), p_x));
    let q_u = simplify_ode_expr(&mul_clean(factor, q_x));
    let u_gen = solve_first_order_linear_pq(&p_u, &q_u, var, &c1)?;

    // Apply IC on u if ics = [(x0, 0, y0)] for exact linear constant solve!
    let (u_expr, rem_consts, sign_neg) = if ics.len() == 1 && ics[0].1 == 0 {
        let (x0, _, y0) = ics[0];
        let u0 = if (one_minus_n - one_minus_n.round()).abs() < 1e-9 {
            y0.powi(one_minus_n.round() as i32)
        } else {
            y0.abs().powf(one_minus_n)
        };
        if !u0.is_finite() {
            *ic_error = Some("Bernoulli başlangıç koşulu tekil noktada tanımlı değil.".into());
            return None;
        }
        let (u_part, rc) = apply_ics_linear_or_general(&u_gen, "__u", var, std::slice::from_ref(&c1), &[(x0, 0, u0)])
            .map_err(|e| {
                *ic_error = Some(e);
            })
            .ok()?;
        let is_even = (one_minus_n - one_minus_n.round()).abs() < 1e-9
            && (one_minus_n.round() as i64) % 2 == 0;
        (u_part, rc, is_even && y0 < 0.0)
    } else {
        (u_gen, vec![c1], false)
    };

    // Invert y = ± u^{1 / (1 - n)}
    let inv_exp = 1.0 / one_minus_n;
    let y_mag = if (inv_exp + 1.0).abs() < 1e-9 {
        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(u_expr))
    } else if (inv_exp - 0.5).abs() < 1e-9 {
        // Pull out obvious x^2 factor from sqrt(x^2 * inner) -> x * sqrt(inner) when valid
        if let Some(pulled) = try_pull_var_square_from_sqrt(&u_expr, var) {
            let cand = simplify_ode_expr(&if sign_neg { neg_clean(pulled) } else { pulled });
            if verify_explicit_solution(residual, &cand, func, var, 1, &rem_consts, ics) {
                return Some(OdeSolution {
                    solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(cand)),
                    method: "Bernoulli denklemi".into(),
                    constants: rem_consts,
                    is_implicit: false,
                    alternatives: Vec::new(),
                });
            }
        }
        Expr::Call("sqrt".into(), Box::new(u_expr))
    } else if (inv_exp + 0.5).abs() < 1e-9 {
        Expr::Div(
            Box::new(Expr::Num(1.0)),
            Box::new(Expr::Call("sqrt".into(), Box::new(u_expr))),
        )
    } else {
        Expr::Pow(Box::new(u_expr), Box::new(nice_f64_to_expr(inv_exp)))
    };
    let y_expr = simplify_ode_expr(&if sign_neg { neg_clean(y_mag) } else { y_mag });
    let _ = n_expr;

    if verify_explicit_solution(residual, &y_expr, func, var, 1, &rem_consts, ics) {
        return Some(OdeSolution {
            solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(y_expr)),
            method: "Bernoulli denklemi".into(),
            constants: rem_consts,
            is_implicit: false,
            alternatives: Vec::new(),
        });
    }
    None
}

fn is_var_sq(expr: &Expr, var: &str) -> bool {
    matches!(
        expr,
        Expr::Pow(base, exp)
            if matches!(base.as_ref(), Expr::Var(v) if v == var)
                && matches!(exp.as_ref(), Expr::Num(p) if (*p - 2.0).abs() < 1e-12)
    )
}

fn divide_by_var_sq(expr: &Expr, var: &str) -> Option<Expr> {
    if is_var_sq(expr, var) {
        return Some(Expr::Num(1.0));
    }
    match expr {
        Expr::Neg(a) => Some(neg_clean(divide_by_var_sq(a, var)?)),
        Expr::Mul(a, b) => {
            if is_var_sq(a, var) {
                return Some((**b).clone());
            }
            if is_var_sq(b, var) {
                return Some((**a).clone());
            }
            if let Some(da) = divide_by_var_sq(a, var) {
                return Some(mul_clean(da, (**b).clone()));
            }
            if let Some(db) = divide_by_var_sq(b, var) {
                return Some(mul_clean((**a).clone(), db));
            }
            None
        }
        Expr::Add(a, b) => Some(add_clean(
            divide_by_var_sq(a, var)?,
            divide_by_var_sq(b, var)?,
        )),
        Expr::Sub(a, b) => Some(Expr::Sub(
            Box::new(divide_by_var_sq(a, var)?),
            Box::new(divide_by_var_sq(b, var)?),
        )),
        _ => None,
    }
}

fn try_pull_var_square_from_sqrt(u_expr: &Expr, var: &str) -> Option<Expr> {
    let inner = simplify_ode_expr(&divide_by_var_sq(u_expr, var)?);
    Some(mul_clean(
        Expr::Var(var.to_string()),
        Expr::Call("sqrt".into(), Box::new(inner)),
    ))
}

// ----------------------------------------------------------------------------
// 1e. Homogeneous First-Order ODE: y' = F(y / x)
// ----------------------------------------------------------------------------

fn try_homogeneous_1st(
    residual: &Expr,
    f_xy: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    // Check scaling invariance f(t*x, t*y) == f(x, y) for t > 0
    let pts = [(0.7, 1.3), (1.4, -0.9), (2.1, 0.5), (0.6, 2.2)];
    let scales = [2.0, 3.0, 0.5];
    let mut ok = 0usize;
    for &(xv, yv) in &pts {
        let mut env0 = HashMap::new();
        env0.insert(var.to_string(), xv);
        env0.insert(func.to_string(), yv);
        let Some(f0) = eval_finite(f_xy, &env0) else {
            continue;
        };
        for &t in &scales {
            let mut envt = HashMap::new();
            envt.insert(var.to_string(), t * xv);
            envt.insert(func.to_string(), t * yv);
            let Some(ft) = eval_finite(f_xy, &envt) else {
                return None;
            };
            if (ft - f0).abs() > 1e-6 * (1.0 + f0.abs() + ft.abs()) {
                return None;
            }
        }
        ok += 1;
    }
    if ok < 3 {
        return None;
    }

    // F(v) = f(1, v)
    let v_name = "__ode_v";
    let f_v = simplify_ode_expr(&substitute(
        &substitute(f_xy, func, &Expr::Var(v_name.into())),
        var,
        &Expr::Num(1.0),
    ));
    if has_var(&f_v, var) || has_var(&f_v, func) {
        return None;
    }

    // Verify F(y/x) == f(x, y)
    let v_minus_f = simplify_ode_expr(&Expr::Sub(
        Box::new(f_v.clone()),
        Box::new(Expr::Var(v_name.into())),
    ));
    let c1 = const_name(0);

    // Special case F(v) == v => v' = 0 => y = C_1 * x
    if is_identically_zero_1d(&v_minus_f, v_name) {
        let y_gen = mul_clean(Expr::Var(c1.clone()), Expr::Var(var.into()));
        return finalize_explicit_candidate(
            residual,
            &y_gen,
            func,
            var,
            1,
            &[c1],
            ics,
            "Homojen birinci mertebe denklem",
            ic_error,
        );
    }

    // Separable in v: ∫ 1 / (F(v) - v) dv = ln|x| + C1
    let inv = simplify_ode_expr(&Expr::Div(Box::new(Expr::Num(1.0)), Box::new(v_minus_f)));
    let inv_flat = flatten_rational_expr(&inv);
    let g_v = symbolic_integrate(&inv_flat, v_name)
        .or_else(|_| symbolic_integrate(&inv, v_name))
        .ok()?;
    let ln_x = Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(Expr::Var(var.into())))));

    // If IVP (x0, 0, y0) with x0 != 0, solve for C_1 directly
    if ics.len() == 1 && ics[0].1 == 0 {
        let (x0, _, y0) = ics[0];
        if x0.abs() < 1e-12 {
            *ic_error = Some("Homojen denklem için x = 0 tekil noktadır.".into());
            return None;
        }
        let v0 = y0 / x0;
        let mut env_v0 = HashMap::new();
        env_v0.insert(v_name.to_string(), v0);
        if let Some(gv0) = eval_finite(&g_v, &env_v0) {
            let c1_val = gv0 - x0.abs().ln();
            let rhs_v = simplify_ode_expr(&add_clean(ln_x.clone(), nice_f64_to_expr(c1_val)));
            if let Some(v_sol) = invert_for_var(&g_v, v_name, &rhs_v, None, Some((var, x0, v0))) {
                let y_sol = simplify_ode_expr(&mul_clean(Expr::Var(var.into()), v_sol));
                if verify_explicit_solution(residual, &y_sol, func, var, 1, &[], ics) {
                    return Some(OdeSolution {
                        solution: Expr::Equation(
                            Box::new(Expr::Var(func.into())),
                            Box::new(y_sol),
                        ),
                        method: "Homojen birinci mertebe denklem".into(),
                        constants: Vec::new(),
                        is_implicit: false,
                        alternatives: Vec::new(),
                    });
                }
            }
            let pot = simplify_ode_expr(&Expr::Sub(
                Box::new(substitute(
                    &g_v,
                    v_name,
                    &Expr::Div(
                        Box::new(Expr::Var(func.into())),
                        Box::new(Expr::Var(var.into())),
                    ),
                )),
                Box::new(ln_x.clone()),
            ));
            let c_expr = nice_f64_to_expr(c1_val);
            if verify_implicit_solution(residual, &pot, &c_expr, func, var, ics) {
                return Some(OdeSolution {
                    solution: Expr::Equation(Box::new(pot), Box::new(c_expr)),
                    method: "Homojen birinci mertebe denklem (kapalı çözüm)".into(),
                    constants: Vec::new(),
                    is_implicit: true,
                    alternatives: Vec::new(),
                });
            }
        }
    }

    // General solution
    let rhs_v = add_clean(ln_x.clone(), Expr::Var(c1.clone()));
    if let Some(v_sol) = invert_for_var(&g_v, v_name, &rhs_v, Some(&c1), None) {
        let y_gen = simplify_ode_expr(&mul_clean(Expr::Var(var.into()), v_sol));
        if let Some(sol) = finalize_explicit_candidate(
            residual,
            &y_gen,
            func,
            var,
            1,
            std::slice::from_ref(&c1),
            ics,
            "Homojen birinci mertebe denklem",
            ic_error,
        ) {
            return Some(sol);
        }
    }

    if ics.is_empty() {
        let pot = simplify_ode_expr(&Expr::Sub(
            Box::new(substitute(
                &g_v,
                v_name,
                &Expr::Div(
                    Box::new(Expr::Var(func.into())),
                    Box::new(Expr::Var(var.into())),
                ),
            )),
            Box::new(ln_x),
        ));
        let c_expr = Expr::Var(c1.clone());
        if verify_implicit_solution(residual, &pot, &c_expr, func, var, &[]) {
            return Some(OdeSolution {
                solution: Expr::Equation(Box::new(pot), Box::new(c_expr)),
                method: "Homojen birinci mertebe denklem (kapalı çözüm)".into(),
                constants: vec![c1],
                is_implicit: true,
                alternatives: Vec::new(),
            });
        }
    }
    None
}

// ----------------------------------------------------------------------------
// 1f. Riccati ODE: y' = P(x) + Q(x) y + R(x) y^2  (with guessable y_p)
// ----------------------------------------------------------------------------

fn try_riccati(
    residual: &Expr,
    f_xy: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let (r_x, q_x, p_x) = as_quadratic_in(f_xy, func)?;
    if is_identically_zero_1d(&p_x, var) || is_identically_zero_1d(&r_x, var) {
        return None;
    }

    let x_var = Expr::Var(var.into());
    let mut guesses: Vec<Expr> = vec![
        Expr::Num(1.0),
        Expr::Num(-1.0),
        Expr::Num(2.0),
        Expr::Num(-2.0),
        x_var.clone(),
        neg_clean(x_var.clone()),
        Expr::Pow(Box::new(x_var.clone()), Box::new(Expr::Num(2.0))),
        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(x_var.clone())),
        Expr::Div(Box::new(Expr::Num(-1.0)), Box::new(x_var.clone())),
        Expr::Div(Box::new(Expr::Num(2.0)), Box::new(x_var.clone())),
        Expr::Div(Box::new(Expr::Num(-2.0)), Box::new(x_var.clone())),
        e_pow(x_var.clone()),
        e_pow(neg_clean(x_var.clone())),
        Expr::Call("sin".into(), Box::new(x_var.clone())),
        Expr::Call("cos".into(), Box::new(x_var)),
    ];

    // If P, Q, R are constants, also add real roots of R*c^2 + Q*c + P = 0
    if let (Some(pv), Some(qv), Some(rv)) = (
        eval_finite(&p_x, &HashMap::new()),
        eval_finite(&q_x, &HashMap::new()),
        eval_finite(&r_x, &HashMap::new()),
    ) {
        let disc = qv * qv - 4.0 * rv * pv;
        if disc >= 0.0 && rv.abs() > 1e-12 {
            guesses.push(nice_f64_to_expr((-qv + disc.sqrt()) / (2.0 * rv)));
            guesses.push(nice_f64_to_expr((-qv - disc.sqrt()) / (2.0 * rv)));
        }
    }

    let y_p = guesses
        .into_iter()
        .find(|cand| verify_explicit_solution(residual, cand, func, var, 1, &[], &[]))?;

    // Check if y_p itself satisfies the IC!
    if !ics.is_empty() && verify_explicit_solution(residual, &y_p, func, var, 1, &[], ics) {
        return Some(OdeSolution {
            solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(y_p)),
            method: "Riccati denklemi".into(),
            constants: Vec::new(),
            is_implicit: false,
            alternatives: Vec::new(),
        });
    }

    // Substitute y = y_p + 1/u => u' + (Q + 2 R y_p) u = -R
    let c1 = const_name(0);
    let p_u = simplify_ode_expr(&add_clean(
        q_x,
        mul_clean(Expr::Num(2.0), mul_clean(r_x.clone(), y_p.clone())),
    ));
    let q_u = simplify_ode_expr(&neg_clean(r_x));
    let u_gen = solve_first_order_linear_pq(&p_u, &q_u, var, &c1)?;
    let y_gen = simplify_ode_expr(&add_clean(
        y_p,
        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(u_gen)),
    ));

    finalize_explicit_candidate(
        residual,
        &y_gen,
        func,
        var,
        1,
        &[c1],
        ics,
        "Riccati denklemi",
        ic_error,
    )
}

// ----------------------------------------------------------------------------
// 1g. Clairaut ODE: y = x * y' + g(y')
// ----------------------------------------------------------------------------

fn try_clairaut(
    residual: &Expr,
    func: &str,
    var: &str,
    y1: &str,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    let (a, b) = as_affine_in(residual, func)?;
    let y_iso = simplify_ode_expr(&Expr::Neg(Box::new(Expr::Div(Box::new(b), Box::new(a)))));
    let g_cand = simplify_ode_expr(&Expr::Sub(
        Box::new(y_iso),
        Box::new(Expr::Mul(
            Box::new(Expr::Var(var.into())),
            Box::new(Expr::Var(y1.into())),
        )),
    ));
    let g_p = extract_independent_of(&g_cand, y1, var)?;
    if has_var(&g_p, func) || has_var(&g_p, var) {
        return None;
    }

    let c1 = const_name(0);
    let g_c1 = substitute(&g_p, y1, &Expr::Var(c1.clone()));
    let y_gen = simplify_ode_expr(&add_clean(
        mul_clean(Expr::Var(c1.clone()), Expr::Var(var.into())),
        g_c1,
    ));

    finalize_explicit_candidate(
        residual,
        &y_gen,
        func,
        var,
        1,
        &[c1],
        ics,
        CLAIRAUT,
        ic_error,
    )
}

fn finalize_explicit_candidate(
    residual: &Expr,
    y_gen: &Expr,
    func: &str,
    var: &str,
    order: usize,
    constants: &[String],
    ics: &[(f64, usize, f64)],
    method: &str,
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    if !verify_explicit_solution(residual, y_gen, func, var, order, constants, &[]) {
        return None;
    }
    let (final_rhs, rem_consts) = match apply_ics_linear_or_general(y_gen, func, var, constants, ics) {
        Ok(pair) => pair,
        Err(e) => {
            *ic_error = Some(e);
            return None;
        }
    };
    if !verify_explicit_solution(residual, &final_rhs, func, var, order, &rem_consts, ics) {
        return None;
    }
    Some(OdeSolution {
        solution: Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(final_rhs)),
        method: method.into(),
        constants: rem_consts,
        is_implicit: false,
        alternatives: Vec::new(),
    })
}

// ============================================================================
// Method 2: Linear Constant-Coefficient ODE of Any Order
// ============================================================================

#[derive(Debug, Clone)]
enum CharRoot {
    Real {
        val: f64,
        expr: Expr,
        mult: usize,
    },
    ComplexPair {
        re: f64,
        im: f64,
        re_expr: Expr,
        im_expr: Expr,
        mult: usize,
    },
}

fn try_linear_constant_coeff(
    residual: &Expr,
    func: &str,
    var: &str,
    order: usize,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    if let Some((coeffs, g_x)) = extract_linear_const_coeff(residual, func, var, order) {
        if let Some((y_gen, method, constants)) = solve_const_coeff_ode(&coeffs, &g_x, var) {
            return finalize_explicit_candidate(
                residual,
                &y_gen,
                func,
                var,
                order,
                &constants,
                ics,
                &method,
                ic_error,
            );
        }
        // Fallback: Laplace transform method for IVPs (e.g. Heaviside step / piecewise forcing)
        if ics.len() == order
            && let Ok(sol) = solve_const_coeff_ivp_laplace(&coeffs, &g_x, func, var, ics) {
                return Some(sol);
            }
        return None;
    }

    // Fallback for linear constant-coefficient IVPs with distributional forcing (e.g. Dirac delta)
    if ics.len() == order
        && let Some((coeffs, g_x)) = extract_linear_const_coeff_symbolic(residual, func, var, order)
        && let Ok(sol) = solve_const_coeff_ivp_laplace(&coeffs, &g_x, func, var, ics)
    {
        return Some(sol);
    }
    None
}

/// Solves a linear constant-coefficient initial value problem (IVP) via the Laplace transform.
///
/// Requires a complete set of initial conditions `y(t0), y'(t0), ..., y^{(n-1)}(t0)` at a single
/// initial point `t0` (nonzero `t0` is handled by shifting `tau = t - t0`).
pub fn dsolve_laplace(
    equation: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
) -> Result<OdeSolution, String> {
    if func.is_empty() || var.is_empty() {
        return Err("Fonksiyon ve bağımsız değişken adları boş olamaz.".into());
    }
    if func == var {
        return Err("Bağımlı fonksiyon ve bağımsız değişken aynı adda olamaz.".into());
    }
    for &(x0, _, val) in ics {
        if !x0.is_finite() || !val.is_finite() {
            return Err("Başlangıç koşulları sonlu gerçel sayılar olmalıdır.".into());
        }
    }

    let residual = normalize_residual(equation, func);
    let order = max_deriv_order(&residual, func);
    if order == 0 {
        return Err(format!(
            "Denklemde '{func}' fonksiyonuna ait türev terimi bulunamadı; diferansiyel denklem bekleniyordu."
        ));
    }

    let (coeffs, g_x) = extract_linear_const_coeff(&residual, func, var, order)
        .or_else(|| extract_linear_const_coeff_symbolic(&residual, func, var, order))
        .ok_or_else(|| {
            "Laplace yöntemi yalnızca sabit katsayılı doğrusal diferansiyel denklemler için geçerlidir."
                .to_string()
        })?;

    solve_const_coeff_ivp_laplace(&coeffs, &g_x, func, var, ics)
}

fn extract_linear_const_coeff_symbolic(
    residual: &Expr,
    func: &str,
    var: &str,
    order: usize,
) -> Option<(Vec<f64>, Expr)> {
    let mut coeffs = Vec::with_capacity(order + 1);
    let empty = HashMap::new();
    for k in 0..=order {
        let yk = canonical_deriv_var(func, k);
        let ak_expr = simplify(&differentiate(residual, &yk).ok()?);
        if has_var(&ak_expr, var) || has_any_func_or_deriv(&ak_expr, func) {
            return None;
        }
        let ak = eval_finite(&ak_expr, &empty)?;
        coeffs.push(ak);
    }
    if coeffs[order].abs() < 1e-12 {
        return None;
    }
    let mut neg_g = residual.clone();
    for k in 0..=order {
        neg_g = substitute(&neg_g, &canonical_deriv_var(func, k), &Expr::Num(0.0));
    }
    let g_x = simplify_ode_expr(&neg_clean(neg_g));
    if has_any_func_or_deriv(&g_x, func) {
        return None;
    }
    // Check symbolically that residual - (sum a_k y_k - g_x) has zero derivative w.r.t. every y_k
    let mut lin_expr = neg_clean(g_x.clone());
    for (k, &ak) in coeffs.iter().enumerate() {
        if ak.abs() > 1e-15 {
            lin_expr = add_clean(
                lin_expr,
                mul_clean(num_to_clean_expr(ak), Expr::Var(canonical_deriv_var(func, k))),
            );
        }
    }
    let diff = simplify(&add_clean(residual.clone(), neg_clean(lin_expr)));
    for k in 0..=order {
        let yk = canonical_deriv_var(func, k);
        let d = simplify(&differentiate(&diff, &yk).ok()?);
        if !matches!(d, Expr::Num(v) if v.abs() < 1e-12) {
            return None;
        }
    }
    Some((coeffs, g_x))
}

fn num_to_clean_expr(v: f64) -> Expr {
    if let Some(r) = approx_rational(v, 10_000, 1e-11) {
        rational_to_expr(r)
    } else {
        Expr::Num(v)
    }
}

fn solve_const_coeff_ivp_laplace(
    coeffs: &[f64],
    g_x: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
) -> Result<OdeSolution, String> {
    let order = coeffs.len() - 1;
    if ics.len() != order {
        return Err(format!(
            "Laplace yöntemi için {order}. mertebeden denklemde {order} adet başlangıç koşulu gereklidir (verilen: {}).",
            ics.len()
        ));
    }
    let t0 = ics[0].0;
    if ics.iter().any(|&(x0, _, _)| (x0 - t0).abs() > 1e-10) {
        return Err(
            "Laplace yöntemi tüm başlangıç koşullarının aynı noktada (örn. t = 0) verilmesini gerektirir."
                .into(),
        );
    }
    let mut y0 = vec![None; order];
    for &(_, ord, val) in ics {
        if ord >= order {
            return Err(format!(
                "Geçersiz başlangıç koşulu mertebesi {ord} (denklem mertebesi: {order})."
            ));
        }
        if y0[ord].is_some() {
            return Err(format!("{ord}. türev için birden fazla başlangıç koşulu verildi."));
        }
        y0[ord] = Some(val);
    }
    let y0: Vec<f64> = y0
        .into_iter()
        .enumerate()
        .map(|(k, opt)| {
            opt.ok_or_else(|| format!("{k}. türev için başlangıç koşulu eksik."))
        })
        .collect::<Result<Vec<_>, _>>()?;

    // Shift forcing to tau = var - t0 if t0 != 0
    let g_shifted = if t0.abs() > 1e-12 {
        substitute(
            g_x,
            var,
            &add_clean(Expr::Var(var.to_string()), num_to_clean_expr(t0)),
        )
    } else {
        g_x.clone()
    };

    let s_name = if var == "s" { "__laplace_s" } else { "s" };
    let s_var = Expr::Var(s_name.to_string());

    // Build characteristic polynomial P(s) = sum_{k=0}^order a_k s^k
    let mut p_s = Expr::Num(0.0);
    for (k, &ak) in coeffs.iter().enumerate() {
        if ak.abs() < 1e-15 {
            continue;
        }
        let s_pow = match k {
            0 => Expr::Num(1.0),
            1 => s_var.clone(),
            _ => Expr::Pow(Box::new(s_var.clone()), Box::new(Expr::Num(k as f64))),
        };
        p_s = add_clean(p_s, mul_clean(num_to_clean_expr(ak), s_pow));
    }
    let p_s = simplify(&p_s);

    // Build initial-condition polynomial I(s) = sum_{k=1}^order a_k * sum_{j=0}^{k-1} s^{k-1-j} y0[j]
    let mut ic_poly = Expr::Num(0.0);
    for (k, &ak) in coeffs.iter().enumerate().skip(1) {
        if ak.abs() < 1e-15 {
            continue;
        }
        for (j, &yj) in y0.iter().enumerate().take(k) {
            let c = ak * yj;
            if c.abs() < 1e-15 {
                continue;
            }
            let sp = k - 1 - j;
            let s_pow = match sp {
                0 => Expr::Num(1.0),
                1 => s_var.clone(),
                _ => Expr::Pow(Box::new(s_var.clone()), Box::new(Expr::Num(sp as f64))),
            };
            ic_poly = add_clean(ic_poly, mul_clean(num_to_clean_expr(c), s_pow));
        }
    }
    let ic_poly = simplify(&ic_poly);

    // Compute Laplace transform of forcing term G(s)
    let g_s = if matches!(simplify(&g_shifted), Expr::Num(v) if v.abs() < 1e-15) {
        Expr::Num(0.0)
    } else {
        crate::transforms::laplace(&g_shifted, var, s_name)?
    };

    // Invert Y(s) = I(s)/P(s) + G(s)/P(s)
    let mut y_tau = Expr::Num(0.0);
    if !matches!(ic_poly, Expr::Num(v) if v.abs() < 1e-15) {
        let ic_part = Expr::Div(Box::new(ic_poly), Box::new(p_s.clone()));
        let y_ic = crate::transforms::inverse_laplace(&ic_part, s_name, var)?;
        y_tau = add_clean(y_tau, y_ic);
    }
    if !matches!(g_s, Expr::Num(v) if v.abs() < 1e-15) {
        let g_part = Expr::Div(Box::new(g_s), Box::new(p_s));
        let y_g = crate::transforms::inverse_laplace(&g_part, s_name, var)?;
        y_tau = add_clean(y_tau, y_g);
    }

    let y_final = if t0.abs() > 1e-12 {
        simplify_ode_expr(&substitute(
            &y_tau,
            var,
            &add_clean(Expr::Var(var.to_string()), neg_clean(num_to_clean_expr(t0))),
        ))
    } else {
        simplify_ode_expr(&y_tau)
    };

    Ok(OdeSolution {
        solution: Expr::Equation(Box::new(Expr::Var(func.to_string())), Box::new(y_final)),
        method: "Sabit katsayılı doğrusal denklem (Laplace dönüşümü)".into(),
        constants: Vec::new(),
        is_implicit: false,
        alternatives: Vec::new(),
    })
}

fn extract_linear_const_coeff(
    residual: &Expr,
    func: &str,
    var: &str,
    order: usize,
) -> Option<(Vec<f64>, Expr)> {
    let mut coeffs = Vec::with_capacity(order + 1);
    let empty = HashMap::new();
    for k in 0..=order {
        let yk = canonical_deriv_var(func, k);
        let ak_expr = simplify(&differentiate(residual, &yk).ok()?);
        if has_var(&ak_expr, var) || has_any_func_or_deriv(&ak_expr, func) {
            return None;
        }
        let ak = eval_finite(&ak_expr, &empty)?;
        coeffs.push(ak);
    }
    if coeffs[order].abs() < 1e-12 {
        return None;
    }

    let mut neg_g = residual.clone();
    for k in 0..=order {
        neg_g = substitute(&neg_g, &canonical_deriv_var(func, k), &Expr::Num(0.0));
    }
    let g_x = simplify_ode_expr(&neg_clean(neg_g));
    if has_any_func_or_deriv(&g_x, func) {
        return None;
    }

    // Verify linearity at 4 test points
    let xs = [0.41, 1.13, -0.77, 2.09];
    let mut ok = 0usize;
    for (idx, &x) in xs.iter().enumerate() {
        let mut env = HashMap::new();
        env.insert(var.to_string(), x);
        let mut linear_sum = 0.0;
        for (k, &ak) in coeffs.iter().enumerate() {
            let yk_val = 0.7 + 0.53 * ((k + idx) as f64);
            env.insert(canonical_deriv_var(func, k), yk_val);
            linear_sum += ak * yk_val;
        }
        let (Some(rv), Some(gv)) = (eval_finite(residual, &env), eval_finite(&g_x, &env)) else {
            continue;
        };
        let pred = linear_sum - gv;
        if (rv - pred).abs() > 1e-6 * (1.0 + rv.abs() + pred.abs()) {
            return None;
        }
        ok += 1;
    }
    if ok < 2 {
        return None;
    }

    Some((coeffs, g_x))
}

fn solve_const_coeff_ode(
    coeffs: &[f64],
    g_x: &Expr,
    var: &str,
) -> Option<(Expr, String, Vec<String>)> {
    let order = coeffs.len() - 1;
    let char_roots = find_characteristic_roots(coeffs);
    let basis = build_homogeneous_basis(&char_roots, var);
    if basis.len() != order {
        return None;
    }

    let constants: Vec<String> = (0..order).map(const_name).collect();
    let mut y_h = Expr::Num(0.0);
    for (c, phi) in constants.iter().zip(basis.iter()) {
        y_h = add_clean(y_h, mul_clean(Expr::Var(c.clone()), phi.clone()));
    }
    let y_h = simplify_ode_expr(&y_h);

    if is_identically_zero_1d(g_x, var) {
        return Some((
            y_h,
            "Sabit katsayılı homojen doğrusal denklem (karakteristik polinom)".into(),
            constants,
        ));
    }

    // 2a. Undetermined coefficients (any order, with resonance multiplication)
    if let Some(y_p) = try_undetermined_coefficients(coeffs, &char_roots, g_x, var) {
        let y_gen = simplify_ode_expr(&add_clean(y_h, y_p));
        return Some((
            y_gen,
            "Sabit katsayılı doğrusal denklem (belirsiz katsayılar)".into(),
            constants,
        ));
    }

    // 2b. Variation of parameters fallback (2nd order)
    if order == 2
        && let Some(y_p) = try_variation_of_parameters_2nd(coeffs, &basis, g_x, var) {
            let y_gen = simplify_ode_expr(&add_clean(y_h, y_p));
            return Some((
                y_gen,
                "Sabit katsayılı doğrusal denklem (parametrelerin değişimi)".into(),
                constants,
            ));
        }

    None
}

/// Computes all roots (real and complex conjugate pairs) with exact multiplicities using
/// exact `UniPoly` square-free factorization over ℚ whenever coefficients are rational,
/// falling back to `polynomial_roots_complex` with clustering otherwise.
fn find_characteristic_roots(coeffs: &[f64]) -> Vec<CharRoot> {
    if let Some(rat_coeffs) = coeffs
        .iter()
        .map(|&c| approx_rational(c, 10_000, 1e-10))
        .collect::<Option<Vec<Rational>>>()
    {
        let poly = UniPoly::from_coeffs(rat_coeffs);
        if poly.degree() == coeffs.len() - 1
            && let Some(roots) = exact_square_free_roots(&poly) {
                return roots;
            }
    }

    let raw = polynomial_roots_complex(coeffs);
    cluster_complex_roots(&raw)
}

/// Yun/standard square-free decomposition over ℚ[r] so repeated roots have exact multiplicities
/// and each square-free factor has ONLY simple roots!
fn exact_square_free_roots(poly: &UniPoly) -> Option<Vec<CharRoot>> {
    let mut p = poly.monic()?;
    if p.degree() == 0 {
        return Some(Vec::new());
    }

    // Compute square-free factors via repeated GCD(p, p')
    // Let g_0 = p, g_{k} = gcd(g_{k-1}, g'_{k-1}), w_k = g_{k-1} / g_k
    // Then factor with exact multiplicity k is w_k / w_{k+1}.
    let mut ws: Vec<UniPoly> = Vec::new();
    while p.degree() > 0 {
        let dp = p.derivative()?;
        let g = p.gcd(&dp)?;
        let (w, rem) = p.div_rem(&g)?;
        if !rem.is_zero() {
            return None;
        }
        ws.push(w.monic()?);
        p = g.monic()?;
    }

    let mut out = Vec::new();
    for k in 0..ws.len() {
        let mult = k + 1;
        let factor = if k + 1 < ws.len() {
            let (q, rem) = ws[k].div_rem(&ws[k + 1])?;
            if !rem.is_zero() {
                return None;
            }
            q.monic()?
        } else {
            ws[k].clone()
        };
        if factor.degree() == 0 {
            continue;
        }
        extract_simple_roots_from_sqfree(&factor, mult, &mut out)?;
    }
    Some(out)
}

fn extract_simple_roots_from_sqfree(
    sqfree: &UniPoly,
    mult: usize,
    out: &mut Vec<CharRoot>,
) -> Option<()> {
    let mut rem = sqfree.monic()?;

    // Extract all exact rational roots first!
    for r in rem.rational_roots() {
        let lin = UniPoly::from_coeffs(vec![-r, Rational::from_int(1)]);
        if let Some((q, rmd)) = rem.div_rem(&lin)
            && rmd.is_zero() {
                out.push(CharRoot::Real {
                    val: r.to_f64(),
                    expr: rational_to_expr(r),
                    mult,
                });
                rem = q.monic()?;
            }
    }

    if rem.degree() == 0 {
        return Some(());
    }
    if rem.degree() == 1 {
        let r = (-rem.coeffs[0] / rem.coeffs[1])?;
        out.push(CharRoot::Real {
            val: r.to_f64(),
            expr: rational_to_expr(r),
            mult,
        });
        return Some(());
    }
    if rem.degree() == 2 {
        // Monic r^2 + b r + c = 0
        let c = rem.coeffs[0];
        let b = rem.coeffs[1];
        let four = Rational::from_int(4);
        let two = Rational::from_int(2);
        let disc = ((b * b)? - (four * c)?)?;
        let half_b = (-b / two)?;
        if disc.num > 0 {
            let disc_f = disc.to_f64();
            let sqrt_d_over_2 = disc_f.sqrt() / 2.0;
            let rad = exact_sqrt_rational_div2(disc);
            let r1_expr = if half_b.is_zero() {
                rad.clone()
            } else {
                add_clean(rational_to_expr(half_b), rad.clone())
            };
            let r2_expr = if half_b.is_zero() {
                neg_clean(rad)
            } else {
                Expr::Sub(Box::new(rational_to_expr(half_b)), Box::new(rad))
            };
            out.push(CharRoot::Real {
                val: half_b.to_f64() + sqrt_d_over_2,
                expr: simplify(&r1_expr),
                mult,
            });
            out.push(CharRoot::Real {
                val: half_b.to_f64() - sqrt_d_over_2,
                expr: simplify(&r2_expr),
                mult,
            });
        } else {
            let neg_disc = -disc;
            let im_val = neg_disc.to_f64().sqrt() / 2.0;
            let im_expr = exact_sqrt_rational_div2(neg_disc);
            out.push(CharRoot::ComplexPair {
                re: half_b.to_f64(),
                im: im_val,
                re_expr: rational_to_expr(half_b),
                im_expr,
                mult,
            });
        }
        return Some(());
    }

    if rem.degree() == 4 && rem.coeffs[1].is_zero() && rem.coeffs[3].is_zero() {
        // Monic biquadratic: r^4 + b r^2 + c = 0
        let c = rem.coeffs[0];
        let b = rem.coeffs[2];
        let four = Rational::from_int(4);
        let two = Rational::from_int(2);
        let disc = ((b * b)? - (four * c)?)?;
        if disc.num < 0 && c.num > 0 {
            if let (Some(cn), Some(cd)) = (integer_sqrt(c.num), integer_sqrt(c.den))
                && let Some(sc) = Rational::new(cn, cd)
                && let Some(two_sc) = two * sc
                && let Some(alpha_sq) = (two_sc - b).and_then(|v| v / four)
                && let Some(beta_sq) = (two_sc + b).and_then(|v| v / four)
                && alpha_sq.num > 0
                && beta_sq.num > 0
            {
                let a_val = alpha_sq.to_f64().sqrt();
                let b_val = beta_sq.to_f64().sqrt();
                let a_expr = exact_sqrt_rational(alpha_sq);
                let b_expr = exact_sqrt_rational(beta_sq);
                out.push(CharRoot::ComplexPair {
                    re: -a_val,
                    im: b_val,
                    re_expr: neg_clean(a_expr.clone()),
                    im_expr: b_expr.clone(),
                    mult,
                });
                out.push(CharRoot::ComplexPair {
                    re: a_val,
                    im: b_val,
                    re_expr: a_expr,
                    im_expr: b_expr,
                    mult,
                });
                return Some(());
            }
        } else if disc.num > 0
            && let (Some(dn), Some(dd)) = (integer_sqrt(disc.num), integer_sqrt(disc.den))
                && let Some(sd) = Rational::new(dn, dd)
                && let Some(u1) = (-b + sd).and_then(|v| v / two)
                && let Some(u2) = (-b - sd).and_then(|v| v / two)
            {
                for u in [u1, u2] {
                    if u.num > 0 {
                        let rv = u.to_f64().sqrt();
                        let re = exact_sqrt_rational(u);
                        out.push(CharRoot::Real { val: -rv, expr: neg_clean(re.clone()), mult });
                        out.push(CharRoot::Real { val: rv, expr: re, mult });
                    } else if u.num < 0 {
                        let neg_u = -u;
                        let iv = neg_u.to_f64().sqrt();
                        let ie = exact_sqrt_rational(neg_u);
                        out.push(CharRoot::ComplexPair {
                            re: 0.0,
                            im: iv,
                            re_expr: Expr::Num(0.0),
                            im_expr: ie,
                            mult,
                        });
                    }
                }
                return Some(());
            }
    }

    // Degree >= 3 remaining square-free factor: all roots are simple -> full precision!
    let f_coeffs: Vec<f64> = rem.coeffs.iter().map(|c| c.to_f64()).collect();
    let c_roots = polynomial_roots_complex(&f_coeffs);
    let mut used = vec![false; c_roots.len()];
    for i in 0..c_roots.len() {
        if used[i] {
            continue;
        }
        let z = c_roots[i];
        if z.im.abs() < 1e-7 {
            used[i] = true;
            out.push(CharRoot::Real {
                val: z.re,
                expr: nice_f64_to_expr(z.re),
                mult,
            });
        } else {
            used[i] = true;
            // Mark conjugate partner
            for j in (i + 1)..c_roots.len() {
                if !used[j]
                    && (c_roots[j].re - z.re).abs() < 1e-5
                    && (c_roots[j].im + z.im).abs() < 1e-5
                {
                    used[j] = true;
                    break;
                }
            }
            let im = z.im.abs();
            out.push(CharRoot::ComplexPair {
                re: z.re,
                im,
                re_expr: nice_f64_to_expr(z.re),
                im_expr: nice_f64_to_expr(im),
                mult,
            });
        }
    }
    Some(())
}

/// Exact simplified radical for `sqrt(q)` where `q > 0` is a `Rational`,
/// pulling out square factors and rationalizing denominators (e.g. `sqrt(1/2) -> \frac{\sqrt{2}}{2}`).
fn exact_sqrt_rational(q: Rational) -> Expr {
    if q.num <= 0 || q.den <= 0 {
        return nice_f64_to_expr(q.to_f64().sqrt());
    }
    let Some(prod) = q.num.checked_mul(q.den) else {
        return Expr::Call("sqrt".into(), Box::new(rational_to_expr(q)));
    };
    let (sq_factor, sqfree) = extract_square_factor(prod);
    let Some(coeff) = Rational::new(sq_factor, q.den) else {
        return Expr::Call("sqrt".into(), Box::new(rational_to_expr(q)));
    };
    if sqfree == 1 {
        return rational_to_expr(coeff);
    }
    let rad = Expr::Call("sqrt".into(), Box::new(Expr::Num(sqfree as f64)));
    if coeff.num == 1 && coeff.den == 1 {
        rad
    } else if coeff.num == 1 {
        Expr::Div(Box::new(rad), Box::new(Expr::Num(coeff.den as f64)))
    } else if coeff.den == 1 {
        mul_clean(Expr::Num(coeff.num as f64), rad)
    } else {
        Expr::Div(
            Box::new(mul_clean(Expr::Num(coeff.num as f64), rad)),
            Box::new(Expr::Num(coeff.den as f64)),
        )
    }
}

/// Factors `n = s^2 * m` with `m` square-free (for moderate integers `n`).
fn extract_square_factor(n: i128) -> (i128, i128) {
    let mut rem = n;
    let mut sq = 1i128;
    let mut d = 2i128;
    while d * d <= rem && d <= 10_000 {
        while rem % (d * d) == 0 {
            sq *= d;
            rem /= d * d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    (sq, rem)
}

/// Exact expression for `sqrt(q) / 2` where `q > 0` is a `Rational`.
fn exact_sqrt_rational_div2(q: Rational) -> Expr {
    if let Some(q4) = q / Rational::from_int(4) {
        return exact_sqrt_rational(q4);
    }
    nice_f64_to_expr(q.to_f64().sqrt() / 2.0)
}

fn integer_sqrt(n: i128) -> Option<i128> {
    if n < 0 {
        return None;
    }
    let s = (n as f64).sqrt().round() as i128;
    if s * s == n {
        Some(s)
    } else {
        None
    }
}

fn cluster_complex_roots(roots: &[Complex]) -> Vec<CharRoot> {
    let mut used = vec![false; roots.len()];
    let mut out = Vec::new();
    let tol = 1e-4;

    for i in 0..roots.len() {
        if used[i] {
            continue;
        }
        let z = roots[i];
        if z.im.abs() < 1e-5 {
            let mut sum = z.re;
            let mut count = 1usize;
            used[i] = true;
            for j in (i + 1)..roots.len() {
                if !used[j] && roots[j].im.abs() < 1e-5 && (roots[j].re - z.re).abs() < tol {
                    sum += roots[j].re;
                    count += 1;
                    used[j] = true;
                }
            }
            let mean = sum / (count as f64);
            out.push(CharRoot::Real {
                val: mean,
                expr: nice_f64_to_expr(mean),
                mult: count,
            });
        } else if z.im > 0.0 {
            let mut sum_re = z.re;
            let mut sum_im = z.im;
            let mut count = 1usize;
            used[i] = true;
            // Find conjugate partner
            for j in 0..roots.len() {
                if !used[j]
                    && (roots[j].re - z.re).abs() < tol
                    && (roots[j].im + z.im).abs() < tol
                {
                    used[j] = true;
                    break;
                }
            }
            // Find any repeated copies of this pair
            for j in (i + 1)..roots.len() {
                if !used[j]
                    && roots[j].im > 0.0
                    && (roots[j].re - z.re).abs() < tol
                    && (roots[j].im - z.im).abs() < tol
                {
                    sum_re += roots[j].re;
                    sum_im += roots[j].im;
                    count += 1;
                    used[j] = true;
                    for k in 0..roots.len() {
                        if !used[k]
                            && (roots[k].re - roots[j].re).abs() < tol
                            && (roots[k].im + roots[j].im).abs() < tol
                        {
                            used[k] = true;
                            break;
                        }
                    }
                }
            }
            let re = sum_re / (count as f64);
            let im = sum_im / (count as f64);
            out.push(CharRoot::ComplexPair {
                re,
                im,
                re_expr: nice_f64_to_expr(re),
                im_expr: nice_f64_to_expr(im),
                mult: count,
            });
        }
    }
    // Catch any unpaired negative-imaginary roots just in case
    for i in 0..roots.len() {
        if !used[i] {
            let z = roots[i];
            if z.im.abs() < 1e-4 {
                out.push(CharRoot::Real {
                    val: z.re,
                    expr: nice_f64_to_expr(z.re),
                    mult: 1,
                });
            }
        }
    }
    out
}

fn build_homogeneous_basis(roots: &[CharRoot], var: &str) -> Vec<Expr> {
    let mut basis = Vec::new();
    let x = Expr::Var(var.to_string());

    for root in roots {
        match root {
            CharRoot::Real { val, expr, mult } => {
                let exp_part = if val.abs() < 1e-12 {
                    Expr::Num(1.0)
                } else {
                    e_pow(mul_clean(expr.clone(), x.clone()))
                };
                for k in 0..*mult {
                    let term = mul_clean(pow_var(var, k), exp_part.clone());
                    basis.push(simplify_ode_expr(&term));
                }
            }
            CharRoot::ComplexPair {
                re,
                re_expr,
                im_expr,
                mult,
                ..
            } => {
                let exp_part = if re.abs() < 1e-12 {
                    Expr::Num(1.0)
                } else {
                    e_pow(mul_clean(re_expr.clone(), x.clone()))
                };
                let arg = mul_clean(im_expr.clone(), x.clone());
                let cos_part = Expr::Call("cos".into(), Box::new(arg.clone()));
                let sin_part = Expr::Call("sin".into(), Box::new(arg));
                for k in 0..*mult {
                    let prefix = mul_clean(pow_var(var, k), exp_part.clone());
                    basis.push(simplify_ode_expr(&mul_clean(
                        prefix.clone(),
                        cos_part.clone(),
                    )));
                    basis.push(simplify_ode_expr(&mul_clean(prefix, sin_part.clone())));
                }
            }
        }
    }
    basis
}

// ----------------------------------------------------------------------------
// 2a. Undetermined Coefficients (with Resonance Multiplication x^s)
// ----------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct ForcingFamily {
    alpha: f64,
    beta: f64, // >= 0
    max_deg: usize,
    expr: Expr,
}

fn try_undetermined_coefficients(
    coeffs: &[f64],
    char_roots: &[CharRoot],
    g_x: &Expr,
    var: &str,
) -> Option<Expr> {
    let expanded = expand_forcing_expr(g_x, var)?;
    let mut raw_terms = Vec::new();
    collect_signed_sum_terms(&expanded, 1.0, &mut raw_terms);

    let mut families: Vec<ForcingFamily> = Vec::new();
    for (sign, term) in raw_terms {
        let signed_term = if sign < 0.0 { neg_clean(term) } else { term };
        if is_identically_zero_1d(&signed_term, var) {
            continue;
        }
        let (alpha, beta, deg) = classify_forcing_term(&signed_term, var)?;
        if let Some(fam) = families
            .iter_mut()
            .find(|f| (f.alpha - alpha).abs() < 1e-7 && (f.beta - beta).abs() < 1e-7)
        {
            fam.max_deg = fam.max_deg.max(deg);
            fam.expr = add_clean(fam.expr.clone(), signed_term);
        } else {
            families.push(ForcingFamily {
                alpha,
                beta,
                max_deg: deg,
                expr: signed_term,
            });
        }
    }

    if families.is_empty() {
        return Some(Expr::Num(0.0));
    }

    let mut total_yp = Expr::Num(0.0);
    for fam in &families {
        let yp_fam = solve_uc_family(coeffs, char_roots, fam, var)?;
        total_yp = add_clean(total_yp, yp_fam);
    }
    Some(simplify_ode_expr(&total_yp))
}

/// Expands `g(x)` into a sum of products of polynomials, exponentials, and single `sin`/`cos`
/// (converting `sinh`/`cosh` to exponentials and `sin*cos`, `sin^2`, `cos^2` via trig identities).
fn expand_forcing_expr(expr: &Expr, var: &str) -> Option<Expr> {
    match expr {
        Expr::Num(_) | Expr::Var(_) | Expr::ExactInt(_) => Some(expr.clone()),
        Expr::Neg(a) => Some(neg_clean(expand_forcing_expr(a, var)?)),
        Expr::Add(a, b) => Some(add_clean(
            expand_forcing_expr(a, var)?,
            expand_forcing_expr(b, var)?,
        )),
        Expr::Sub(a, b) => Some(Expr::Sub(
            Box::new(expand_forcing_expr(a, var)?),
            Box::new(expand_forcing_expr(b, var)?),
        )),
        Expr::Div(a, b) => {
            if !has_var(b, var) {
                let d = eval_finite(b, &HashMap::new())?;
                if d.abs() < 1e-13 {
                    return None;
                }
                let ea = expand_forcing_expr(a, var)?;
                return Some(distribute_mul(&ea, &nice_f64_to_expr(1.0 / d)));
            }
            // Allow `u / e^{ax}` -> `u * e^{-ax}`
            if let Some(eb) = as_e_exp(b) {
                let ea = expand_forcing_expr(a, var)?;
                let inv = e_pow(neg_clean(eb));
                return Some(distribute_mul(&ea, &inv));
            }
            None
        }
        Expr::Mul(a, b) => {
            let ea = expand_forcing_expr(a, var)?;
            let eb = expand_forcing_expr(b, var)?;
            Some(multiply_forcing_sums(&ea, &eb, var))
        }
        Expr::Pow(base, exp) => {
            if matches!(base.as_ref(), Expr::Var(v) if v == "e") {
                return Some(e_pow((**exp).clone()));
            }
            if !has_var(exp, var)
                && let Some(p) = eval_finite(exp, &HashMap::new())
                    && (p - p.round()).abs() < 1e-9 && (0.0..=8.0).contains(&p) {
                        let n = p.round() as usize;
                        let eb = expand_forcing_expr(base, var)?;
                        let mut acc = Expr::Num(1.0);
                        for _ in 0..n {
                            acc = multiply_forcing_sums(&acc, &eb, var);
                        }
                        return Some(acc);
                    }
            None
        }
        Expr::Call(name, arg) => match name.as_str() {
            "exp" => Some(e_pow((**arg).clone())),
            "sin" | "cos" => Some(expr.clone()),
            "sinh" => {
                // (e^u - e^{-u}) / 2
                let half = rational_to_expr(Rational::new(1, 2).unwrap());
                Some(Expr::Sub(
                    Box::new(mul_clean(half.clone(), e_pow((**arg).clone()))),
                    Box::new(mul_clean(half, e_pow(neg_clean((**arg).clone())))),
                ))
            }
            "cosh" => {
                // (e^u + e^{-u}) / 2
                let half = rational_to_expr(Rational::new(1, 2).unwrap());
                Some(add_clean(
                    mul_clean(half.clone(), e_pow((**arg).clone())),
                    mul_clean(half, e_pow(neg_clean((**arg).clone()))),
                ))
            }
            _ => {
                if !has_var(expr, var) {
                    Some(expr.clone())
                } else {
                    None
                }
            }
        },
        _ => {
            if !has_var(expr, var) {
                Some(expr.clone())
            } else {
                None
            }
        }
    }
}

fn distribute_mul(sum_expr: &Expr, factor: &Expr) -> Expr {
    let mut terms = Vec::new();
    collect_signed_sum_terms(sum_expr, 1.0, &mut terms);
    let mut acc = Expr::Num(0.0);
    for (s, t) in terms {
        let term = mul_clean(t, factor.clone());
        let signed = if s < 0.0 { neg_clean(term) } else { term };
        acc = add_clean(acc, signed);
    }
    acc
}

fn multiply_forcing_sums(a: &Expr, b: &Expr, var: &str) -> Expr {
    let mut ta = Vec::new();
    let mut tb = Vec::new();
    collect_signed_sum_terms(a, 1.0, &mut ta);
    collect_signed_sum_terms(b, 1.0, &mut tb);
    let mut acc = Expr::Num(0.0);
    for (sa, xa) in &ta {
        for (sb, xb) in &tb {
            let prod = multiply_forcing_monomials(xa, xb, var);
            let signed = if sa * sb < 0.0 { neg_clean(prod) } else { prod };
            acc = add_clean(acc, signed);
        }
    }
    acc
}

/// Multiplies two forcing monomials, reducing `sin(u)*cos(v)`, `sin(u)*sin(v)`, `cos(u)*cos(v)`
/// via product-to-sum identities so each resulting term has at most ONE trig factor!
fn multiply_forcing_monomials(a: &Expr, b: &Expr, var: &str) -> Expr {
    let mut trigs: Vec<(bool, Expr)> = Vec::new(); // (is_sin, arg)
    let mut others: Vec<Expr> = Vec::new();
    collect_factors_split_trig(a, &mut trigs, &mut others);
    collect_factors_split_trig(b, &mut trigs, &mut others);

    let prefix = others
        .into_iter()
        .fold(Expr::Num(1.0), mul_clean);

    if trigs.is_empty() {
        return prefix;
    }
    if trigs.len() == 1 {
        let (is_sin, arg) = trigs.pop().unwrap();
        let fn_name = if is_sin { "sin" } else { "cos" };
        return mul_clean(prefix, Expr::Call(fn_name.into(), Box::new(arg)));
    }
    // Iteratively reduce pairs of trig factors using product-to-sum
    let mut trig_sum: Vec<(f64, Option<(bool, Expr)>)> = vec![(1.0, None)];
    for (is_sin, arg) in trigs {
        let mut next = Vec::new();
        for (c, cur) in trig_sum {
            match cur {
                None => next.push((c, Some((is_sin, arg.clone())))),
                Some((s1, a1)) => {
                    let sum_arg = simplify(&add_clean(a1.clone(), arg.clone()));
                    let diff_arg = simplify(&Expr::Sub(Box::new(a1), Box::new(arg.clone())));
                    match (s1, is_sin) {
                        // sin(A)*cos(B) = 1/2 [sin(A+B) + sin(A-B)]
                        (true, false) => {
                            next.push((0.5 * c, Some((true, sum_arg))));
                            next.push((0.5 * c, Some((true, diff_arg))));
                        }
                        // cos(A)*sin(B) = 1/2 [sin(A+B) - sin(A-B)]
                        (false, true) => {
                            next.push((0.5 * c, Some((true, sum_arg))));
                            next.push((-0.5 * c, Some((true, diff_arg))));
                        }
                        // cos(A)*cos(B) = 1/2 [cos(A-B) + cos(A+B)]
                        (false, false) => {
                            next.push((0.5 * c, Some((false, diff_arg))));
                            next.push((0.5 * c, Some((false, sum_arg))));
                        }
                        // sin(A)*sin(B) = 1/2 [cos(A-B) - cos(A+B)]
                        (true, true) => {
                            next.push((0.5 * c, Some((false, diff_arg))));
                            next.push((-0.5 * c, Some((false, sum_arg))));
                        }
                    }
                }
            }
        }
        trig_sum = next;
    }

    let _ = var;
    let mut acc = Expr::Num(0.0);
    for (c, trig) in trig_sum {
        let term = match trig {
            None => mul_clean(nice_f64_to_expr(c), prefix.clone()),
            Some((is_sin, arg)) => {
                let fn_name = if is_sin { "sin" } else { "cos" };
                mul_clean(
                    mul_clean(nice_f64_to_expr(c), prefix.clone()),
                    Expr::Call(fn_name.into(), Box::new(arg)),
                )
            }
        };
        acc = add_clean(acc, term);
    }
    acc
}

fn collect_factors_split_trig(
    expr: &Expr,
    trigs: &mut Vec<(bool, Expr)>,
    others: &mut Vec<Expr>,
) {
    match expr {
        Expr::Mul(a, b) => {
            collect_factors_split_trig(a, trigs, others);
            collect_factors_split_trig(b, trigs, others);
        }
        Expr::Call(name, arg) if name == "sin" => trigs.push((true, (**arg).clone())),
        Expr::Call(name, arg) if name == "cos" => trigs.push((false, (**arg).clone())),
        other => others.push(other.clone()),
    }
}

/// Classifies a single forcing monomial `c * x^d * e^{alpha*x} * (sin|cos)(beta*x + phi)`
/// into `(alpha, beta >= 0, deg)`.
fn classify_forcing_term(term: &Expr, var: &str) -> Option<(f64, f64, usize)> {
    let mut alpha = 0.0_f64;
    let mut beta: Option<f64> = None;
    let mut deg = 0usize;

    let mut factors = Vec::new();
    collect_mul_factors(term, &mut factors);

    for f in factors {
        if !has_var(&f, var) {
            eval_finite(&f, &HashMap::new())?;
            continue;
        }
        match &f {
            Expr::Var(v) if v == var => {
                deg += 1;
            }
            Expr::Pow(base, exp) => {
                if matches!(base.as_ref(), Expr::Var(v) if v == "e") {
                    let (a, _b) = linear_coeffs_in(exp, var)?;
                    alpha += a;
                } else if matches!(base.as_ref(), Expr::Var(v) if v == var) {
                    let p = eval_finite(exp, &HashMap::new())?;
                    if (p - p.round()).abs() > 1e-9 || p < 0.0 || p > 12.0 {
                        return None;
                    }
                    deg += p.round() as usize;
                } else {
                    return None;
                }
            }
            Expr::Call(name, arg) if name == "exp" => {
                let (a, _b) = linear_coeffs_in(arg, var)?;
                alpha += a;
            }
            Expr::Call(name, arg) if name == "sin" || name == "cos" => {
                if beta.is_some() {
                    return None;
                }
                let (b, _phi) = linear_coeffs_in(arg, var)?;
                beta = Some(b.abs());
            }
            Expr::Div(num, den) => {
                if has_var(den, var) {
                    return None;
                }
                eval_finite(den, &HashMap::new())?;
                let (a2, b2, d2) = classify_forcing_term(num, var)?;
                alpha += a2;
                if b2 > 0.0 {
                    if beta.is_some() {
                        return None;
                    }
                    beta = Some(b2);
                }
                deg += d2;
            }
            Expr::Neg(inner) => {
                let (a2, b2, d2) = classify_forcing_term(inner, var)?;
                alpha += a2;
                if b2 > 0.0 {
                    if beta.is_some() {
                        return None;
                    }
                    beta = Some(b2);
                }
                deg += d2;
            }
            _ => return None,
        }
    }

    let b = beta.unwrap_or(0.0);
    let b = if b.abs() < 1e-12 { 0.0 } else { b };
    let a = if alpha.abs() < 1e-12 { 0.0 } else { alpha };
    Some((a, b, deg))
}

fn collect_mul_factors(expr: &Expr, out: &mut Vec<Expr>) {
    match expr {
        Expr::Mul(a, b) => {
            collect_mul_factors(a, out);
            collect_mul_factors(b, out);
        }
        other => out.push(other.clone()),
    }
}

/// Extracts `(a, b)` such that `expr = a * var + b` with constant `a, b`.
fn linear_coeffs_in(expr: &Expr, var: &str) -> Option<(f64, f64)> {
    let d = simplify(&differentiate(expr, var).ok()?);
    if has_var(&d, var) {
        return None;
    }
    let empty = HashMap::new();
    let a = eval_finite(&d, &empty)?;
    let b_expr = simplify(&substitute(expr, var, &Expr::Num(0.0)));
    let b = eval_finite(&b_expr, &empty)?;
    Some((a, b))
}

fn root_multiplicity(char_roots: &[CharRoot], alpha: f64, beta: f64) -> usize {
    let mut mult = 0usize;
    for r in char_roots {
        match r {
            CharRoot::Real { val, mult: m, .. } => {
                if beta.abs() < 1e-7 && (*val - alpha).abs() < 1e-6 {
                    mult += m;
                }
            }
            CharRoot::ComplexPair {
                re,
                im,
                mult: m,
                ..
            } => {
                if beta > 1e-7 && (*re - alpha).abs() < 1e-6 && (*im - beta).abs() < 1e-6 {
                    mult += m;
                }
            }
        }
    }
    mult
}

fn solve_uc_family(
    coeffs: &[f64],
    char_roots: &[CharRoot],
    fam: &ForcingFamily,
    var: &str,
) -> Option<Expr> {
    let s = root_multiplicity(char_roots, fam.alpha, fam.beta);
    let x = Expr::Var(var.to_string());
    let exp_part = if fam.alpha.abs() < 1e-12 {
        Expr::Num(1.0)
    } else {
        e_pow(mul_clean(nice_f64_to_expr(fam.alpha), x.clone()))
    };

    let mut trial_basis: Vec<Expr> = Vec::new();
    if fam.beta.abs() < 1e-12 {
        for k in 0..=fam.max_deg {
            trial_basis.push(simplify_ode_expr(&mul_clean(
                pow_var(var, s + k),
                exp_part.clone(),
            )));
        }
    } else {
        let arg = mul_clean(nice_f64_to_expr(fam.beta), x);
        let cos_p = Expr::Call("cos".into(), Box::new(arg.clone()));
        let sin_p = Expr::Call("sin".into(), Box::new(arg));
        for k in 0..=fam.max_deg {
            let pref = mul_clean(pow_var(var, s + k), exp_part.clone());
            trial_basis.push(simplify_ode_expr(&mul_clean(pref.clone(), cos_p.clone())));
            trial_basis.push(simplify_ode_expr(&mul_clean(pref, sin_p.clone())));
        }
    }

    let m = trial_basis.len();
    let order = coeffs.len() - 1;
    // Apply differential operator L[ψ_j] symbolically
    let mut l_psi: Vec<Expr> = Vec::with_capacity(m);
    for psi in &trial_basis {
        let mut d_cur = psi.clone();
        let mut acc = mul_clean(nice_f64_to_expr(coeffs[0]), d_cur.clone());
        for &ak in &coeffs[1..=order] {
            d_cur = simplify(&differentiate(&d_cur, var).ok()?);
            if ak.abs() > 1e-13 {
                acc = add_clean(acc, mul_clean(nice_f64_to_expr(ak), d_cur.clone()));
            }
        }
        l_psi.push(simplify_ode_expr(&acc));
    }

    // Solve collocation linear system at m distinct well-spaced sample points
    let mut sol_c: Option<(Matrix, Vec<f64>, Vec<f64>)> = None;
    for shift in [0.19_f64, 0.43, -0.31, 0.87] {
        let xs: Vec<f64> = (0..m).map(|i| shift + 0.37 * (i as f64)).collect();
        let mut mat_data = vec![vec![0.0; m]; m];
        let mut rhs_vec = vec![0.0; m];
        let mut ok = true;
        for (r, &xv) in xs.iter().enumerate() {
            let mut env = HashMap::new();
            env.insert(var.to_string(), xv);
            let Some(gv) = eval_finite(&fam.expr, &env) else {
                ok = false;
                break;
            };
            rhs_vec[r] = gv;
            for c in 0..m {
                let Some(lv) = eval_finite(&l_psi[c], &env) else {
                    ok = false;
                    break;
                };
                mat_data[r][c] = lv;
            }
            if !ok {
                break;
            }
        }
        if !ok {
            continue;
        }
        if let Ok(mat) = Matrix::new(mat_data)
            && let Ok(c_vec) = mat.solve_linear_system(&rhs_vec) {
                sol_c = Some((mat, rhs_vec, c_vec));
                break;
            }
    }
    let (mat, rhs_vec, raw_c) = sol_c?;
    let snapped = snap_vector_against_system(&mat, &rhs_vec, &raw_c);

    // Build particular solution for this family
    let mut yp = Expr::Num(0.0);
    for (c_expr, psi) in snapped.iter().zip(trial_basis.iter()) {
        if matches!(c_expr, Expr::Num(v) if v.abs() < 1e-12) {
            continue;
        }
        yp = add_clean(yp, mul_clean(c_expr.clone(), psi.clone()));
    }
    let yp = simplify_ode_expr(&yp);

    // Independently verify L[yp](x) == fam.expr(x) at 5 fresh points!
    let check_xs = [0.27, 0.83, 1.49, -0.53, 2.17];
    let mut l_yp_derivs = Vec::with_capacity(order + 1);
    l_yp_derivs.push(yp.clone());
    for _ in 0..order {
        l_yp_derivs.push(simplify(&differentiate(l_yp_derivs.last().unwrap(), var).ok()?));
    }
    for &xv in &check_xs {
        let mut env = HashMap::new();
        env.insert(var.to_string(), xv);
        let gv = eval_finite(&fam.expr, &env)?;
        let mut lv = 0.0;
        for (k, &ak) in coeffs.iter().enumerate() {
            lv += ak * eval_finite(&l_yp_derivs[k], &env)?;
        }
        if (lv - gv).abs() > 1e-6 * (1.0 + gv.abs() + lv.abs()) {
            return None;
        }
    }
    Some(yp)
}

// ----------------------------------------------------------------------------
// 2b. Variation of Parameters (Fallback for 2nd Order)
// ----------------------------------------------------------------------------

fn try_variation_of_parameters_2nd(
    coeffs: &[f64],
    basis: &[Expr],
    g_x: &Expr,
    var: &str,
) -> Option<Expr> {
    if coeffs.len() != 3 || basis.len() != 2 {
        return None;
    }
    let a2 = coeffs[2];
    if a2.abs() < 1e-12 {
        return None;
    }
    let y1 = &basis[0];
    let y2 = &basis[1];
    let dy1 = simplify_ode_expr(&differentiate(y1, var).ok()?);
    let dy2 = simplify_ode_expr(&differentiate(y2, var).ok()?);

    // Wronskian W = y1 * y2' - y2 * y1'
    let w_raw = Expr::Sub(
        Box::new(mul_clean(y1.clone(), dy2)),
        Box::new(mul_clean(y2.clone(), dy1)),
    );
    let w = simplify_wronskian(&w_raw, coeffs, var);

    let f_x = simplify_ode_expr(&Expr::Div(
        Box::new(g_x.clone()),
        Box::new(nice_f64_to_expr(a2)),
    ));
    let u1_prime = simplify_ode_expr(&Expr::Div(
        Box::new(neg_clean(mul_clean(y2.clone(), f_x.clone()))),
        Box::new(w.clone()),
    ));
    let u2_prime = simplify_ode_expr(&Expr::Div(
        Box::new(mul_clean(y1.clone(), f_x)),
        Box::new(w),
    ));

    let u1 = symbolic_integrate(&u1_prime, var)
        .or_else(|_| symbolic_integrate(&simplify_algebraic(&u1_prime), var))
        .ok()?;
    let u2 = symbolic_integrate(&u2_prime, var)
        .or_else(|_| symbolic_integrate(&simplify_algebraic(&u2_prime), var))
        .ok()?;

    let yp = simplify_ode_expr(&add_clean(
        mul_clean(u1, y1.clone()),
        mul_clean(u2, y2.clone()),
    ));
    Some(yp)
}

/// Uses Abel's identity `W(x) = W(0) * e^{-(a_1 / a_2) x}` to obtain a maximally clean
/// Wronskian expression (avoiding messy uncancelled `cos^2 + sin^2` expressions).
fn simplify_wronskian(w_raw: &Expr, coeffs: &[f64], var: &str) -> Expr {
    let mut env0 = HashMap::new();
    env0.insert(var.to_string(), 0.0);
    if let Some(w0) = eval_finite(w_raw, &env0)
        && w0.abs() > 1e-10 {
            let decay = -coeffs[1] / coeffs[2];
            let abel = if decay.abs() < 1e-12 {
                nice_f64_to_expr(w0)
            } else {
                mul_clean(
                    nice_f64_to_expr(w0),
                    e_pow(mul_clean(nice_f64_to_expr(decay), Expr::Var(var.into()))),
                )
            };
            // Verify Abel formula matches W(x) at 3 points
            let mut ok = true;
            for &xv in &[0.41, 1.17, -0.63] {
                let mut env = HashMap::new();
                env.insert(var.to_string(), xv);
                match (eval_finite(w_raw, &env), eval_finite(&abel, &env)) {
                    (Some(a), Some(b)) if (a - b).abs() <= 1e-7 * (1.0 + a.abs() + b.abs()) => {}
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                return simplify_ode_expr(&abel);
            }
        }
    simplify_ode_expr(&simplify_algebraic(w_raw))
}

// ============================================================================
// Method 3: Cauchy–Euler Equations  c_n x^n y^{(n)} + ... + c_0 y = f(x)
// ============================================================================

fn try_cauchy_euler(
    residual: &Expr,
    func: &str,
    var: &str,
    order: usize,
    ics: &[(f64, usize, f64)],
    ic_error: &mut Option<String>,
) -> Option<OdeSolution> {
    // Extract coeff_k(x) = ∂R/∂y^{(k)} and check coeff_k(x) / x^k is constant c_k
    let xs = [0.5, 1.0, 1.5, 2.0, 3.0];
    let mut c_coeffs = Vec::with_capacity(order + 1);
    let mut coeff_exprs = Vec::with_capacity(order + 1);

    for k in 0..=order {
        let yk = canonical_deriv_var(func, k);
        let ak_expr = simplify(&differentiate(residual, &yk).ok()?);
        if has_any_func_or_deriv(&ak_expr, func) {
            return None;
        }
        let mut ck_val: Option<f64> = None;
        for &xv in &xs {
            let mut env = HashMap::new();
            env.insert(var.to_string(), xv);
            let ak_v = eval_finite(&ak_expr, &env)?;
            let ratio = ak_v / xv.powi(k as i32);
            if let Some(prev) = ck_val {
                if (ratio - prev).abs() > 1e-6 * (1.0 + prev.abs()) {
                    return None;
                }
            } else {
                ck_val = Some(ratio);
            }
        }
        c_coeffs.push(ck_val?);
        coeff_exprs.push(ak_expr);
    }
    if c_coeffs[order].abs() < 1e-12 {
        return None;
    }

    let mut neg_f = residual.clone();
    for k in 0..=order {
        neg_f = substitute(&neg_f, &canonical_deriv_var(func, k), &Expr::Num(0.0));
    }
    let f_x = simplify_ode_expr(&neg_clean(neg_f));
    if has_any_func_or_deriv(&f_x, func) {
        return None;
    }

    // Verify full linearity at test points
    for &(xv, idx) in &[(0.7, 0usize), (1.3, 1), (2.2, 2)] {
        let mut env = HashMap::new();
        env.insert(var.to_string(), xv);
        let mut sum = 0.0;
        for (k, &ck) in c_coeffs.iter().enumerate() {
            let yk_v = 0.6 + 0.41 * ((k + idx) as f64);
            env.insert(canonical_deriv_var(func, k), yk_v);
            sum += ck * xv.powi(k as i32) * yk_v;
        }
        let rv = eval_finite(residual, &env)?;
        let fv = eval_finite(&f_x, &env)?;
        if (rv - (sum - fv)).abs() > 1e-6 * (1.0 + rv.abs() + sum.abs() + fv.abs()) {
            return None;
        }
    }

    // Transform via x = e^t (t = ln|x|):
    // x^k y^{(k)} = D(D - 1)...(D - k + 1) y
    let mut b_coeffs = vec![0.0_f64; order + 1];
    for (k, &ck) in c_coeffs.iter().enumerate() {
        let falling = falling_factorial_poly(k);
        for (j, &fj) in falling.iter().enumerate() {
            b_coeffs[j] += ck * fj;
        }
    }

    let t_var = "__euler_t";
    let f_t = if is_identically_zero_1d(&f_x, var) {
        Expr::Num(0.0)
    } else {
        simplify_ode_expr(&substitute(&f_x, var, &e_pow(Expr::Var(t_var.into()))))
    };

    let (y_t, _, constants) = solve_const_coeff_ode(&b_coeffs, &f_t, t_var)?;
    let ln_abs_x = Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(Expr::Var(var.into())))));
    let y_x = simplify_ode_expr(&substitute(&y_t, t_var, &ln_abs_x));

    // Guard singular point x0 = 0 explicitly for clearer Turkish error message
    if ics.iter().any(|&(x0, _, _)| x0.abs() < 1e-12)
        && has_singular_at_zero(&y_x, var)
    {
        *ic_error = Some(format!(
            "Cauchy-Euler denkleminin çözümü {var} = 0 noktasında tekildir (tanım kümesi dışında)."
        ));
        return None;
    }

    let method = if is_identically_zero_1d(&f_x, var) {
        "Cauchy-Euler denklemi"
    } else {
        "Cauchy-Euler denklemi (homojen olmayan)"
    };
    finalize_explicit_candidate(residual, &y_x, func, var, order, &constants, ics, method, ic_error)
}

/// Coefficients of `D(D - 1)...(D - k + 1)` in ascending powers of `D`.
fn falling_factorial_poly(k: usize) -> Vec<f64> {
    let mut poly = vec![1.0_f64];
    for j in 0..k {
        let shift = -(j as f64);
        let mut next = vec![0.0_f64; poly.len() + 1];
        for (i, &c) in poly.iter().enumerate() {
            next[i] += c * shift;
            next[i + 1] += c;
        }
        poly = next;
    }
    poly
}

fn has_singular_at_zero(expr: &Expr, var: &str) -> bool {
    let mut env = HashMap::new();
    env.insert(var.to_string(), 0.0);
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    for v in vars {
        if v != var && v != "e" && v != "pi" && v != "π" {
            env.insert(v, 1.0);
        }
    }
    eval_finite(expr, &env).is_none()
}

// ============================================================================
// Method 5: Constant-Coefficient Linear Systems  X'(t) = A X(t)
// ============================================================================

/// Solves the first-order constant-coefficient linear ODE system `X'(var) = A X(var)`
/// using eigen-decomposition (with real form `e^{at}(u cos(bt) - w sin(bt))` for complex
/// eigenvalues and generalized eigenvectors for defective repeated eigenvalues).
pub fn dsolve_linear_system(
    a: &Matrix,
    var: &str,
    ic: Option<(f64, &[f64])>,
) -> Result<OdeSystemSolution, String> {
    crate::calculus::big_stack(move || {
        if !a.is_square() {
            return Err("Doğrusal ODE sistemi için katsayı matrisi kare olmalıdır.".into());
        }
        let n = a.rows;
        if let Some((t0, x0)) = ic
            && (!t0.is_finite() || x0.len() != n || x0.iter().any(|v| !v.is_finite())) {
                return Err(format!(
                    "Başlangıç koşulu vektörü {n} elemanlı ve sonlu gerçel sayılardan oluşmalıdır."
                ));
            }

        // Repeated eigenvalues are ill-conditioned numerically: use the exact characteristic
        // polynomial when the matrix is rational.
        let grouped = exact_char_roots(a).map_or_else(|| a.eigenvalues().map(|e| cluster_complex_roots(&e)), Ok)?;
        let t_expr = Expr::Var(var.to_string());

        // Build n linearly independent vector modes: each mode is Vec<Expr> of length n
        let mut modes: Vec<Vec<Expr>> = Vec::with_capacity(n);

        for root in &grouped {
            match root {
                CharRoot::Real { val, expr, mult } => {
                    let lam = *val;
                    let exp_t = if lam.abs() < 1e-12 {
                        Expr::Num(1.0)
                    } else {
                        e_pow(mul_clean(expr.clone(), t_expr.clone()))
                    };
                    let mut shifted = a.clone();
                    for i in 0..n {
                        shifted.data[i][i] -= lam;
                    }
                    let null_vecs = real_nullspace(&shifted);
                    let g = null_vecs.len();
                    if g == 0 {
                        return Err("Özvektör hesaplanamadı; sistem çözülemedi.".into());
                    }
                    if g < *mult {
                        // Defective: the generalised eigenspace ker (A − λI)^mult covers every Jordan structure.
                        let shifted: Vec<Vec<Complex>> =
                            shifted.data.iter().map(|r| r.iter().map(|v| Complex::from_real(*v)).collect()).collect();
                        for (re, _) in generalized_modes(&shifted, *mult, var)? {
                            modes.push(re.into_iter().map(|e| simplify_ode_expr(&mul_clean(e, exp_t.clone()))).collect());
                        }
                        continue;
                    }
                    for v in null_vecs.iter().take(*mult) {
                        let mode: Vec<Expr> = v
                            .iter()
                            .map(|&vi| simplify_ode_expr(&mul_clean(nice_f64_to_expr(vi), exp_t.clone())))
                            .collect();
                        modes.push(mode);
                    }
                }
                CharRoot::ComplexPair {
                    re,
                    im,
                    re_expr,
                    im_expr,
                    mult,
                } => {
                    let lam = Complex::new(*re, *im);
                    let exp_t = if re.abs() < 1e-12 {
                        Expr::Num(1.0)
                    } else {
                        e_pow(mul_clean(re_expr.clone(), t_expr.clone()))
                    };
                    let arg = mul_clean(im_expr.clone(), t_expr.clone());
                    let cos_bt = Expr::Call("cos".into(), Box::new(arg.clone()));
                    let sin_bt = Expr::Call("sin".into(), Box::new(arg));
                    if *mult > 1 {
                        let shifted: Vec<Vec<Complex>> = (0..n)
                            .map(|r| {
                                (0..n)
                                    .map(|c| Complex::from_real(a.data[r][c]) - if r == c { lam } else { Complex::ZERO })
                                    .collect()
                            })
                            .collect();
                        for (u, w) in generalized_modes(&shifted, *mult, var)? {
                            // e^{at}(cos bt + i sin bt)(u + i w), real and imaginary parts
                            let part = |x: &Expr, y: &Expr, minus: bool| {
                                let (p, q) = (mul_clean(x.clone(), cos_bt.clone()), mul_clean(y.clone(), sin_bt.clone()));
                                let sum = if minus { Expr::Sub(Box::new(p), Box::new(q)) } else { add_clean(p, q) };
                                simplify_ode_expr(&mul_clean(exp_t.clone(), sum))
                            };
                            modes.push(u.iter().zip(&w).map(|(u, w)| part(u, w, true)).collect());
                            modes.push(u.iter().zip(&w).map(|(u, w)| part(w, u, false)).collect());
                        }
                        continue;
                    }
                    let z_vec = complex_nullspace_vector(a, lam)
                        .ok_or_else(|| "Karmaşık özvektör hesaplanamadı.".to_string())?;

                    // Re(e^{(a+ib)t}(u+iw)) = e^{at}(u cos(bt) - w sin(bt))
                    // Im(e^{(a+ib)t}(u+iw)) = e^{at}(u sin(bt) + w cos(bt))
                    let mut mode_re = Vec::with_capacity(n);
                    let mut mode_im = Vec::with_capacity(n);
                    for z in &z_vec {
                        let u = nice_f64_to_expr(z.re);
                        let w = nice_f64_to_expr(z.im);
                        let r_comp = mul_clean(
                            exp_t.clone(),
                            Expr::Sub(
                                Box::new(mul_clean(u.clone(), cos_bt.clone())),
                                Box::new(mul_clean(w.clone(), sin_bt.clone())),
                            ),
                        );
                        let i_comp = mul_clean(
                            exp_t.clone(),
                            add_clean(
                                mul_clean(u, sin_bt.clone()),
                                mul_clean(w, cos_bt.clone()),
                            ),
                        );
                        mode_re.push(simplify_ode_expr(&r_comp));
                        mode_im.push(simplify_ode_expr(&i_comp));
                    }
                    modes.push(mode_re);
                    modes.push(mode_im);
                }
            }
        }

        if modes.len() != n {
            return Err(
                "Doğrusal ODE sistemi için tam özvektör tabanı oluşturulamadı; sayısal çözücü (`solve_ode_rk45`) kullanın."
                    .into(),
            );
        }

        // Independence is required even when an IVP removes the constants.
        let zero = HashMap::from([(var.to_string(), 0.0)]);
        let basis = modes.iter().map(|column| column.iter().map(|e| eval(e, &zero)).collect())
            .collect::<Result<Vec<Vec<_>>, String>>()?;
        Matrix::new(basis)?.inverse().map_err(|_| "Temel matrisin Wronskiyeni sıfır veya sayısal olarak belirsiz.")?;
        let constants: Vec<String> = (0..n).map(const_name).collect();
        let mut sol_vec = vec![Expr::Num(0.0); n];
        for (j, mode) in modes.iter().enumerate() {
            let cj = Expr::Var(constants[j].clone());
            for i in 0..n {
                sol_vec[i] = simplify_ode_expr(&add_clean(
                    sol_vec[i].clone(),
                    mul_clean(cj.clone(), mode[i].clone()),
                ));
            }
        }

        let (final_sols, rem_consts) = if let Some((t0, x0)) = ic {
            let mut phi_t0 = vec![vec![0.0; n]; n];
            let mut env = HashMap::new();
            env.insert(var.to_string(), t0);
            for j in 0..n {
                for i in 0..n {
                    phi_t0[i][j] = eval_finite(&modes[j][i], &env).ok_or_else(|| {
                        format!("Başlangıç noktası ({var} = {t0}) değerlendirilemedi.")
                    })?;
                }
            }
            let phi_mat = Matrix::new(phi_t0)?;
            let c_vals = phi_mat.solve_linear_system(x0).map_err(|_| {
                "Başlangıç koşulu için temel matris tekil; sabitler belirlenemedi.".to_string()
            })?;
            let snapped = snap_vector_against_system(&phi_mat, x0, &c_vals);
            let mut part = sol_vec.clone();
            for comp in &mut part {
                for (c_name, c_expr) in constants.iter().zip(snapped.iter()) {
                    *comp = substitute(comp, c_name, c_expr);
                }
                *comp = simplify_ode_expr(comp);
            }
            (part, Vec::new())
        } else {
            (sol_vec, constants)
        };

        // Mandatory verification: X'(t) == A * X(t) at several t values!
        verify_linear_system_solution(a, &final_sols, var, &rem_consts, ic)?;

        Ok(OdeSystemSolution {
            solutions: final_sols,
            method: "Sabit katsayılı doğrusal ODE sistemi (özdeğer ayrışımı)".into(),
            constants: rem_consts,
        })
    })
}

fn verify_linear_system_solution(
    a: &Matrix,
    sols: &[Expr],
    var: &str,
    constants: &[String],
    ic: Option<(f64, &[f64])>,
) -> Result<(), String> {
    let n = a.rows;
    let mut derivs = Vec::with_capacity(n);
    for s in sols {
        derivs.push(simplify(&differentiate(s, var)?));
    }

    if let Some((t0, x0)) = ic {
        let mut env = HashMap::new();
        env.insert(var.to_string(), t0);
        for i in 0..n {
            let v = eval_finite(&sols[i], &env)
                .ok_or_else(|| "Sistem çözümü başlangıç noktasında değerlendirilemedi.".to_string())?;
            if (v - x0[i]).abs() > 1e-5 * (1.0 + x0[i].abs()) {
                return Err("Sistem çözümü başlangıç koşulunu doğrulamadı.".into());
            }
        }
    }

    for &t in &[0.31, 0.89, 1.47, -0.43] {
        let mut env = HashMap::new();
        env.insert(var.to_string(), t);
        for (k, c) in constants.iter().enumerate() {
            env.insert(c.clone(), 0.7 + 0.37 * (k as f64));
        }
        let mut xv = vec![0.0; n];
        let mut dxv = vec![0.0; n];
        for i in 0..n {
            xv[i] = eval_finite(&sols[i], &env)
                .ok_or_else(|| "Sistem çözümü doğrulama noktasında tanımlı değil.".to_string())?;
            dxv[i] = eval_finite(&derivs[i], &env)
                .ok_or_else(|| "Sistem türevi doğrulama noktasında tanımlı değil.".to_string())?;
        }
        for i in 0..n {
            let ax_i: f64 = (0..n).map(|j| a.data[i][j] * xv[j]).sum();
            let scale = 1.0 + dxv[i].abs() + ax_i.abs();
            if (dxv[i] - ax_i).abs() > 1e-5 * scale {
                return Err(
                    "Sistem çözümü doğrulama testinden geçemedi; sayısal çözücü (`solve_ode_rk45`) kullanın."
                        .into(),
                );
            }
        }
    }
    Ok(())
}

fn real_nullspace(m: &Matrix) -> Vec<Vec<f64>> {
    let n = m.cols;
    let (rref_m, _) = m.rref();
    let mut pivot_cols = Vec::new();
    for r in 0..m.rows {
        if let Some(c) = (0..n).find(|&c| rref_m.data[r][c].abs() > 1e-6) {
            pivot_cols.push((r, c));
        }
    }
    let mut basis = Vec::new();
    for free_c in 0..n {
        if pivot_cols.iter().any(|&(_, pc)| pc == free_c) {
            continue;
        }
        let mut v = vec![0.0; n];
        v[free_c] = 1.0;
        for &(r, pc) in &pivot_cols {
            v[pc] = -rref_m.data[r][free_c];
        }
        // Clean scale: keep free component = 1.0 so nice integer eigenvectors stay clean!
        for x in &mut v {
            if x.abs() < 1e-10 {
                *x = 0.0;
            }
        }
        basis.push(v);
    }
    basis
}

fn exact_char_roots(a: &Matrix) -> Option<Vec<CharRoot>> {
    let rows = a
        .data
        .iter()
        .map(|r| r.iter().map(|v| approx_rational(*v, 1000, 1e-13)).collect::<Option<Vec<_>>>())
        .collect::<Option<Vec<_>>>()?;
    let p = crate::linalg::RationalMatrix::new(rows).ok()?.characteristic_polynomial().ok()?;
    let roots = exact_square_free_roots(&p)?;
    let count: usize = roots
        .iter()
        .map(|r| match r {
            CharRoot::Real { mult, .. } => *mult,
            CharRoot::ComplexPair { mult, .. } => 2 * mult,
        })
        .sum();
    (count == a.rows).then_some(roots)
}

/// For `N = A − λI` and `v` in a basis of `ker N^mult`: `Σ_k t^k/k! · N^k v`, split into real
/// and imaginary parts. Together with `e^{λt}` these are all solutions belonging to `λ`.
fn generalized_modes(n: &[Vec<Complex>], mult: usize, var: &str) -> Result<Vec<(Vec<Expr>, Vec<Expr>)>, String> {
    let size = n.len();
    let times = |a: &[Vec<Complex>], v: &[Complex]| -> Vec<Complex> {
        a.iter().map(|r| r.iter().zip(v).fold(Complex::ZERO, |s, (x, y)| s + *x * *y)).collect()
    };
    let mut power = n.to_vec();
    for _ in 1..mult {
        // N^{k+1}: rows of N^k times N
        power = power
            .iter()
            .map(|r| (0..size).map(|c| (0..size).fold(Complex::ZERO, |s, k| s + r[k] * n[k][c])).collect())
            .collect();
    }
    let basis = complex_nullspace(power);
    if basis.len() != mult {
        return Err("Genelleştirilmiş özuzay hesaplanamadı; sayısal çözücü (`solve_ode_rk45`) kullanın.".into());
    }
    Ok(basis
        .into_iter()
        .map(|v| {
            let (mut re, mut im) = (vec![Expr::Num(0.0); size], vec![Expr::Num(0.0); size]);
            let (mut w, mut fact) = (v, 1.0);
            for k in 0..mult {
                fact *= k.max(1) as f64;
                for i in 0..size {
                    let term = |c: f64| if c.abs() < 1e-10 { Expr::Num(0.0) } else { mul_clean(nice_f64_to_expr(c / fact), pow_var(var, k)) };
                    re[i] = add_clean(re[i].clone(), term(w[i].re));
                    im[i] = add_clean(im[i].clone(), term(w[i].im));
                }
                w = times(n, &w);
            }
            (re, im)
        })
        .collect())
}

/// Computes a non-trivial complex eigenvector in `null(A - lam * I)` via complex RREF.
fn complex_nullspace_vector(a: &Matrix, lam: Complex) -> Option<Vec<Complex>> {
    let n = a.rows;
    let m: Vec<Vec<Complex>> = (0..n)
        .map(|r| {
            (0..n)
                .map(|c| {
                    let mut z = Complex::from_real(a.data[r][c]);
                    if r == c {
                        z = z - lam;
                    }
                    z
                })
                .collect()
        })
        .collect();
    complex_nullspace(m).into_iter().next()
}

/// Basis of the null space of a square complex matrix.
fn complex_nullspace(mut m: Vec<Vec<Complex>>) -> Vec<Vec<Complex>> {
    let n = m.len();
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..n {
        if row >= n {
            break;
        }
        let mut best_r = row;
        let mut best_abs = m[row][col].abs();
        for r in (row + 1)..n {
            let a_abs = m[r][col].abs();
            if a_abs > best_abs {
                best_abs = a_abs;
                best_r = r;
            }
        }
        if best_abs < 1e-7 {
            continue;
        }
        m.swap(row, best_r);
        let piv = m[row][col];
        for c in col..n {
            m[row][c] = m[row][c] / piv;
        }
        for r in 0..n {
            if r != row {
                let factor = m[r][col];
                if factor.abs() > 1e-14 {
                    for c in col..n {
                        m[r][c] = m[r][c] - factor * m[row][c];
                    }
                }
            }
        }
        pivot_cols.push((row, col));
        row += 1;
    }

    (0..n)
        .filter(|c| !pivot_cols.iter().any(|&(_, pc)| pc == *c))
        .map(|free_c| {
            let mut v = vec![Complex::ZERO; n];
            v[free_c] = Complex::ONE;
            for &(r, pc) in &pivot_cols {
                v[pc] = -m[r][free_c];
            }
            for z in &mut v {
                *z = z.cleaned();
            }
            v
        })
        .collect()
}
