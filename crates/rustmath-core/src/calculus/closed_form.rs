//! Closed forms of definite integrals and numeric constants.
//!
//! 1. `∫_a^b f`: antiderivative `F` and exact endpoint limits (`F(b⁻) − F(a⁺)`, also at ±∞),
//!    accepted only when the result matches the numeric quadrature.
//! 2. Otherwise the high-accuracy numeric value is matched against `q·c` and `a + q·c`
//!    (small rationals `q`, `a`; `c` from a table of classical constants: π, √π, ln 2, ζ(3),
//!    Catalan's G, γ, …) at 1e-12 relative accuracy; the match is reported as recognised.

use std::collections::HashMap;

use crate::cas::{Expr, eval, expr_to_latex, simplify};
use crate::rational::Rational;

use super::{LimitPoint, LimitResult, substitute, symbolic_integrate, symbolic_limit_exact};

/// A closed form and how it was obtained.
#[derive(Debug, Clone, PartialEq)]
pub struct ClosedForm {
    pub latex: String,
    pub value: f64,
    /// `true` when obtained by numeric constant recognition rather than symbolic evaluation.
    pub recognised: bool,
}

fn constants() -> Vec<(&'static str, f64)> {
    use std::f64::consts::{E, LN_2, PI, SQRT_2};
    let ln3 = 3f64.ln();
    vec![
        ("\\pi", PI),
        ("\\pi^{2}", PI * PI),
        ("\\pi^{3}", PI.powi(3)),
        ("\\pi^{4}", PI.powi(4)),
        ("\\sqrt{\\pi}", PI.sqrt()),
        ("\\sqrt{2\\pi}", (2.0 * PI).sqrt()),
        ("\\sqrt{2}", SQRT_2),
        ("\\sqrt{3}", 3f64.sqrt()),
        ("\\sqrt{5}", 5f64.sqrt()),
        ("\\pi\\sqrt{2}", PI * SQRT_2),
        ("\\pi\\sqrt{3}", PI * 3f64.sqrt()),
        ("\\ln 2", LN_2),
        ("\\ln 3", ln3),
        ("\\ln^{2} 2", LN_2 * LN_2),
        ("\\pi \\ln 2", PI * LN_2),
        ("\\ln\\left(1 + \\sqrt{2}\\right)", (1.0 + SQRT_2).ln()),
        ("e", E),
        ("e^{2}", E * E),
        ("e^{-1}", 1.0 / E),
        ("\\gamma", std::f64::consts::EULER_GAMMA),
        ("\\zeta(3)", 1.202_056_903_159_594_3),
        ("G", 0.915_965_594_177_219),
        ("\\pi^{2}\\ln 2", PI * PI * LN_2),
        ("\\sqrt{\\pi}\\,\\ln 2", PI.sqrt() * LN_2),
        ("\\pi^{6}", PI.powi(6)),
        ("\\zeta(5)", 1.036_927_755_143_37),
        ("/\\pi", 1.0 / PI),
        ("/\\pi^{2}", 1.0 / (PI * PI)),
        ("/\\sqrt{\\pi}", 1.0 / PI.sqrt()),
        ("/\\ln 2", 1.0 / LN_2),
        ("\\pi\\coth\\pi", PI / PI.tanh()),
    ]
}

fn rational_near(v: f64, max_den: i128, max_num: i128) -> Option<Rational> {
    for d in 1..=max_den {
        let n = (v * d as f64).round();
        if n.abs() <= max_num as f64 && (v * d as f64 - n).abs() < 1e-9 {
            return Rational::new(n as i128, d);
        }
    }
    None
}

/// `q·c` in LaTeX (`\frac{\pi^{2}}{6}`, `-\frac{\pi \ln 2}{2}`, `2\sqrt{\pi}`).
fn times(q: Rational, c: &str) -> String {
    let sign = if q.num < 0 { "-" } else { "" };
    let n = q.num.abs();
    // A constant written `/c` is a reciprocal: `\frac{2}{\pi}`.
    if let Some(den) = c.strip_prefix('/') {
        let bottom = if q.den == 1 { den.to_string() } else { format!("{}{den}", q.den) };
        return format!("{sign}\\frac{{{n}}}{{{bottom}}}");
    }
    let top = if n == 1 { c.to_string() } else { format!("{n}{c}") };
    if q.den == 1 { format!("{sign}{top}") } else { format!("{sign}\\frac{{{top}}}{{{}}}", q.den) }
}

/// Identify `v` as `q`, `q·c` or `a + q·c`. Requires agreement to `tol` (relative).
pub fn identify_constant(v: f64, tol: f64) -> Option<String> {
    if !v.is_finite() {
        return None;
    }
    let close = |x: f64| (x - v).abs() <= tol * (1.0 + v.abs());
    if let Some(q) = rational_near(v, 1000, 1_000_000)
        && close(q.to_f64())
    {
        return Some(q.to_latex());
    }
    for (latex, c) in constants() {
        if let Some(q) = rational_near(v / c, 1000, 5000)
            && q.num != 0
            && close(q.to_f64() * c)
        {
            return Some(times(q, latex));
        }
    }
    // a + q·c with tighter tolerance.
    let strict = |x: f64| (x - v).abs() <= tol * 0.1 * (1.0 + v.abs());
    for (latex, c) in constants() {
        for qd in 1..=12i128 {
            for qn in -24..=24i128 {
                if qn == 0 {
                    continue;
                }
                let Some(q) = Rational::new(qn, qd) else { continue };
                if q.den != qd {
                    continue;
                }
                let rest = v - q.to_f64() * c;
                if let Some(a) = rational_near(rest, 12, 1000)
                    && a.num != 0
                    && strict(a.to_f64() + q.to_f64() * c)
                {
                    let term = times(q, latex);
                    return Some(match term.strip_prefix('-') {
                        Some(t) => format!("{} - {t}", a.to_latex()),
                        None => format!("{} + {term}", a.to_latex()),
                    });
                }
            }
        }
    }
    None
}

fn endpoint(f: &Expr, var: &str, bound: &Expr, upper: bool) -> Option<Expr> {
    let b = eval(bound, &HashMap::new()).ok()?;
    if b.is_finite() {
        let direct = simplify(&substitute(f, var, bound));
        if eval(&direct, &HashMap::new()).is_ok_and(|v| v.is_finite()) {
            return Some(direct);
        }
    }
    let point = if b == f64::INFINITY {
        LimitPoint::PosInfinity
    } else if b == f64::NEG_INFINITY {
        LimitPoint::NegInfinity
    } else if upper {
        LimitPoint::Left(b)
    } else {
        LimitPoint::Right(b)
    };
    match symbolic_limit_exact(f, var, point) {
        LimitResult::Symbolic(e) => Some(e),
        // A numeric limit carries rounding noise; only a clean value may enter a closed form.
        LimitResult::Finite(v) if v.abs() < 1e-7 => Some(Expr::Num(0.0)),
        LimitResult::Finite(v) => identify_constant(v, 1e-9)
            .and_then(|s| crate::cas::mathlist_to_expr(&crate::parse_auto(&s)).ok())
            .or(Some(Expr::Num(v))),
        _ => None,
    }
}

/// `∫_lo^hi body d var` in closed form via the antiderivative, checked against `numeric`.
fn by_antiderivative(body: &Expr, var: &str, lo: &Expr, hi: &Expr, numeric: f64) -> Option<ClosedForm> {
    let f = symbolic_integrate(body, var).ok()?;
    let fb = endpoint(&f, var, hi, true)?;
    let fa = endpoint(&f, var, lo, false)?;
    let diff = crate::tidy::tidy(&simplify(&Expr::Sub(Box::new(fb), Box::new(fa))));
    let value = eval(&diff, &HashMap::new()).ok()?;
    if !value.is_finite() || (value - numeric).abs() > 1e-7 * (1.0 + numeric.abs()) {
        return None;
    }
    // Prefer a recognised short constant when the symbolic difference is long.
    let latex = expr_to_latex(&diff);
    let latex = match identify_constant(value, 1e-13) {
        Some(short) if short.len() < latex.len() || latex.contains("Li}") => short,
        _ => latex,
    };
    Some(ClosedForm { latex, value, recognised: false })
}

/// Closed form of an expression: definite integrals symbolically when possible, any other
/// numeric expression (sums, products, improper integrals) by constant recognition.
pub fn closed_form(expr: &Expr) -> Option<ClosedForm> {
    let numeric = eval(expr, &HashMap::new()).ok().filter(|v| v.is_finite())?;
    if let Some(latex) = crate::series::fourier_latex(expr) {
        return Some(ClosedForm {
            latex: latex.into(),
            value: numeric,
            recognised: false,
        });
    }
    if let Expr::Integral { var, lower, upper, body } = expr
        && let Some(cf) = by_antiderivative(body, var, lower, upper, numeric)
    {
        return Some(cf);
    }
    identify_constant(numeric, 1e-12).map(|latex| ClosedForm { latex, value: numeric, recognised: true })
}
