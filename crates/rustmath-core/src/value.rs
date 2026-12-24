//! Exact and approximate results.
//!
//! Some answers are exact (`1/3 + 1/6 = 1/2`), others are only approximate
//! (`√2 ≈ 1.41421…`, a numerical integral, an ODE step). The two must not be
//! mixed up: a proof assistant such as Lean can only prove exact statements,
//! and a rounded float like `8.999999999` is not the same claim as `9`.
//!
//! [`Number`] carries that distinction with the value. [`evaluate`] tries exact
//! rational arithmetic first and falls back to `f64` only when it has to, so a
//! result is marked exact only when every step was exact.

use std::collections::HashMap;
use std::fmt;

use serde::{Deserialize, Serialize};

use crate::bigint::{eval_exact_big_rational, BigRational};
use crate::cas::{mathlist_to_expr, Expr};
use crate::parser::parse_auto;
use crate::rational::{eval_exact_rational, Rational};

/// Whether a value is exact or the result of floating-point approximation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Exactness {
    /// Computed with exact rational arithmetic; safe to state as a theorem.
    Exact,
    /// Computed with `f64`; may carry rounding error.
    Approximate,
}

/// A numeric result that remembers whether it is exact.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "snake_case")]
pub enum Number {
    /// An exact rational number `num / den`.
    Exact(Rational),
    /// A floating-point approximation.
    Approx(f64),
}

impl Number {
    /// Exact integer value.
    pub fn integer(n: i128) -> Self {
        Number::Exact(Rational::from_int(n))
    }

    /// Exact fraction `num / den`; `None` when `den == 0`.
    pub fn fraction(num: i128, den: i128) -> Option<Self> {
        Rational::new(num, den).map(Number::Exact)
    }

    /// Whether the value is exact or approximate.
    pub fn exactness(&self) -> Exactness {
        match self {
            Number::Exact(_) => Exactness::Exact,
            Number::Approx(_) => Exactness::Approximate,
        }
    }

    /// `true` for [`Number::Exact`].
    pub fn is_exact(&self) -> bool {
        matches!(self, Number::Exact(_))
    }

    /// The exact rational value, if there is one.
    pub fn as_rational(&self) -> Option<Rational> {
        match self {
            Number::Exact(r) => Some(*r),
            Number::Approx(_) => None,
        }
    }

    /// The value as `f64` (exact values are rounded here, not before).
    pub fn to_f64(&self) -> f64 {
        match self {
            Number::Exact(r) => r.to_f64(),
            Number::Approx(v) => *v,
        }
    }

    /// LaTeX for the value. Approximate values are prefixed with `\approx`.
    pub fn to_latex(&self) -> String {
        match self {
            Number::Exact(r) => r.to_latex(),
            Number::Approx(v) => format!("\\approx {}", format_f64(*v)),
        }
    }

    /// Lean 4 real-number literal for an exact value, e.g. `(1 / 2 : ℝ)`.
    ///
    /// Returns `None` for approximate values: Lean cannot prove a rounded float.
    pub fn to_lean4(&self) -> Option<String> {
        let r = self.as_rational()?;
        Some(if r.den == 1 {
            format!("({} : ℝ)", r.num)
        } else {
            format!("({} / {} : ℝ)", r.num, r.den)
        })
    }
}

impl From<Rational> for Number {
    fn from(r: Rational) -> Self {
        Number::Exact(r)
    }
}

impl From<i64> for Number {
    fn from(n: i64) -> Self {
        Number::integer(n as i128)
    }
}

impl fmt::Display for Number {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Number::Exact(r) => write!(f, "{}", r),
            Number::Approx(v) => write!(f, "≈ {}", format_f64(*v)),
        }
    }
}

fn format_f64(v: f64) -> String {
    let s = format!("{}", v);
    if s.len() > 18 {
        format!("{:.12e}", v)
    } else {
        s
    }
}

/// Evaluate an expression, exactly when possible.
///
/// Exact rational arithmetic is tried first, using only the exact variables.
/// If the expression needs anything irrational (`π`, `sin`, a non-square root)
/// or an approximate variable, the whole result falls back to `f64` and is
/// returned as [`Number::Approx`].
///
/// ```
/// use std::collections::HashMap;
/// use rustmath_core::{evaluate_latex, Number};
///
/// let half = evaluate_latex(r"\frac{1}{3}+\frac{1}{6}", &HashMap::new()).unwrap();
/// assert_eq!(half, Number::fraction(1, 2).unwrap());
///
/// let root = evaluate_latex(r"\sqrt{2}", &HashMap::new()).unwrap();
/// assert!(!root.is_exact());
/// ```
pub fn evaluate(expr: &Expr, vars: &HashMap<String, Number>) -> Result<Number, String> {
    let exact_vars: HashMap<String, Rational> = vars
        .iter()
        .filter_map(|(k, v)| v.as_rational().map(|r| (k.clone(), r)))
        .collect();
    if let Some(r) = eval_exact_rational(expr, &exact_vars) {
        return Ok(Number::Exact(r));
    }
    // Rescue intermediate i128 overflows (e.g. 50! / 48!) via arbitrary-precision BigRational
    let big_vars: HashMap<String, BigRational> = exact_vars
        .iter()
        .map(|(k, &r)| (k.clone(), BigRational::from_rational(r)))
        .collect();
    if let Some(br) = eval_exact_big_rational(expr, &big_vars)
        && let Some(r) = br.to_rational() {
            return Ok(Number::Exact(r));
        }
    let float_vars: HashMap<String, f64> =
        vars.iter().map(|(k, v)| (k.clone(), v.to_f64())).collect();
    crate::precision::eval_accurate(expr, &float_vars).map(Number::Approx)
}

/// Arbitrary-precision numeric result (`BigRational` when exact, `f64` when approximate).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "snake_case")]
pub enum BigNumber {
    Exact(BigRational),
    Approx(f64),
}

impl BigNumber {
    pub fn is_exact(&self) -> bool {
        matches!(self, BigNumber::Exact(_))
    }

    pub fn to_f64(&self) -> f64 {
        match self {
            BigNumber::Exact(r) => r.to_f64(),
            BigNumber::Approx(v) => *v,
        }
    }

    pub fn to_lean4(&self) -> Option<String> {
        match self {
            BigNumber::Exact(r) => {
                if r.is_integer() {
                    Some(format!("({} : ℝ)", r.num))
                } else {
                    Some(format!("({} / {} : ℝ)", r.num, r.den))
                }
            }
            BigNumber::Approx(_) => None,
        }
    }
}

/// Evaluate an `Expr` with arbitrary-precision exact `BigRational` arithmetic, falling back to `f64`.
pub fn evaluate_big(expr: &Expr, vars: &HashMap<String, BigNumber>) -> Result<BigNumber, String> {
    let exact_vars: HashMap<String, BigRational> = vars
        .iter()
        .filter_map(|(k, v)| match v {
            BigNumber::Exact(r) => Some((k.clone(), r.clone())),
            BigNumber::Approx(_) => None,
        })
        .collect();
    if exact_vars.len() == vars.len()
        && let Some(br) = eval_exact_big_rational(expr, &exact_vars) {
            return Ok(BigNumber::Exact(br));
        }
    let float_vars: HashMap<String, f64> =
        vars.iter().map(|(k, v)| (k.clone(), v.to_f64())).collect();
    crate::precision::eval_accurate(expr, &float_vars).map(BigNumber::Approx)
}

/// Parse a formula (LaTeX or plain text) and [`evaluate_big`] it.
pub fn evaluate_latex_big(
    source: &str,
    vars: &HashMap<String, BigNumber>,
) -> Result<BigNumber, String> {
    let expr = mathlist_to_expr(&parse_auto(source))?;
    evaluate_big(&expr, vars)
}

/// Symbolic-exact or approximate value preserving radicals and exact constants (e.g. `2*sqrt(3)`, `sqrt(2)/2`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", content = "value", rename_all = "snake_case")]
pub enum SymbolicValue {
    Rational(BigRational),
    Symbolic { latex: String, approx: f64 },
    Approx(f64),
}

impl SymbolicValue {
    pub fn is_exact(&self) -> bool {
        !matches!(self, SymbolicValue::Approx(_))
    }

    pub fn to_f64(&self) -> f64 {
        match self {
            SymbolicValue::Rational(r) => r.to_f64(),
            SymbolicValue::Symbolic { approx, .. } => *approx,
            SymbolicValue::Approx(v) => *v,
        }
    }
}

/// Evaluate an `Expr` preserving exact rationals, simplified radicals (`sqrt(12) -> 2*sqrt(3)`),
/// and exact trigonometric constants (`sin(pi/6) -> 1/2`, `cos(pi/4) -> sqrt(2)/2`).
pub fn evaluate_symbolic(expr: &Expr) -> Result<SymbolicValue, String> {
    if let Some(br) = eval_exact_big_rational(expr, &HashMap::new()) {
        return Ok(SymbolicValue::Rational(br));
    }
    let ctx = crate::assumptions::AssumptionContext::new();
    let simp = crate::assumptions::simplify_with_assumptions(expr, &ctx);
    if let Some(br) = eval_exact_big_rational(&simp, &HashMap::new()) {
        return Ok(SymbolicValue::Rational(br));
    }
    let val = crate::precision::eval_accurate(&simp, &HashMap::new())?;
    let latex = crate::cas::expr_to_latex(&simp);
    if contains_exact_symbolic_structure(&simp) {
        Ok(SymbolicValue::Symbolic { latex, approx: val })
    } else {
        Ok(SymbolicValue::Approx(val))
    }
}

/// Parse a formula (LaTeX or plain text) and [`evaluate_symbolic`] it.
pub fn evaluate_latex_symbolic(source: &str) -> Result<SymbolicValue, String> {
    let expr = mathlist_to_expr(&parse_auto(source))?;
    evaluate_symbolic(&expr)
}

fn contains_exact_symbolic_structure(expr: &Expr) -> bool {
    match expr {
        Expr::Var(v) => matches!(v.as_str(), "pi" | "e"),
        Expr::Call(name, _) => matches!(name.as_str(), "sqrt"),
        Expr::Neg(a) | Expr::Abs(a) => contains_exact_symbolic_structure(a),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
            contains_exact_symbolic_structure(a) || contains_exact_symbolic_structure(b)
        }
        _ => false,
    }
}

/// Parse a formula (LaTeX or plain text) and [`evaluate`] it.
pub fn evaluate_latex(source: &str, vars: &HashMap<String, Number>) -> Result<Number, String> {
    let expr = mathlist_to_expr(&parse_auto(source))?;
    evaluate(&expr, vars)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn no_vars() -> HashMap<String, Number> {
        HashMap::new()
    }

    #[test]
    fn rational_arithmetic_stays_exact() {
        let v = evaluate_latex(r"\frac{1}{3}+\frac{1}{6}", &no_vars()).unwrap();
        assert_eq!(v, Number::fraction(1, 2).unwrap());
        assert_eq!(v.exactness(), Exactness::Exact);
        assert_eq!(v.to_lean4().as_deref(), Some("(1 / 2 : ℝ)"));
    }

    #[test]
    fn irrational_values_are_marked_approximate() {
        for src in [r"\sqrt{2}", r"\pi", r"\sin(1)"] {
            let v = evaluate_latex(src, &no_vars()).unwrap();
            assert!(!v.is_exact(), "{src} should be approximate");
            assert!(v.to_lean4().is_none());
        }
    }

    #[test]
    fn perfect_square_root_is_exact() {
        let v = evaluate_latex(r"\sqrt{\frac{9}{4}}", &no_vars()).unwrap();
        assert_eq!(v, Number::fraction(3, 2).unwrap());
    }

    #[test]
    fn approximate_variable_makes_result_approximate() {
        let mut vars = HashMap::new();
        vars.insert("x".to_string(), Number::Approx(0.1));
        let v = evaluate_latex("x + 1", &vars).unwrap();
        assert!(!v.is_exact());

        vars.insert("x".to_string(), Number::fraction(1, 10).unwrap());
        let v = evaluate_latex("x + 1", &vars).unwrap();
        assert_eq!(v, Number::fraction(11, 10).unwrap());
    }

    #[test]
    fn large_exact_integer_literal_stays_exact() {
        let v = evaluate_latex("9007199254740993 + 1", &no_vars()).unwrap();
        assert_eq!(v, Number::integer(9007199254740994));
    }
}
