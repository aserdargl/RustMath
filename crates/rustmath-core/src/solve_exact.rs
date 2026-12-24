//! Exact equation, system and inequality solving that the step solver delegates to:
//!
//! * equations polynomial in one kernel `T = g(x)`: trigonometric (`sin`, `cos`, `tan` of a
//!   linear argument, with `sin²+cos²=1` to mix them), exponential (`e^{ax}`, `b^{ax}`) and
//!   logarithmic (`ln x`), with general solutions in exact multiples of π;
//! * Lambert-W forms `x e^{x} = c`;
//! * binomial equations `x^n = c` with all complex roots in closed form;
//! * linear systems (exact, unique / parametric / inconsistent) and polynomial systems;
//! * rational and absolute-value inequalities by sign charts.
//!
//! Every reported real root is checked by substitution.

#![allow(clippy::needless_range_loop)]

use std::collections::{BTreeSet, HashMap};
use std::f64::consts::PI;

use crate::bigint::{BigInt, BigRational};
use crate::cas::{CmpOp, Expr, eval, simplify};
use crate::poly::UniPoly;
use crate::rational::Rational;

const T: &str = "__solve_T";

fn contains(e: &Expr, var: &str) -> bool {
    let mut vars = BTreeSet::new();
    crate::cas::collect_vars(e, &mut vars);
    vars.contains(var)
}

fn at(e: &Expr, var: &str, x: f64) -> Option<f64> {
    eval(e, &HashMap::from([(var.to_string(), x)])).ok().filter(|v| v.is_finite())
}

/// Snap `v` to a fraction with denominator ≤ `max_den`.
fn snap(v: f64, max_den: i128) -> Option<Rational> {
    if !v.is_finite() {
        return None;
    }
    for den in 1..=max_den {
        let n = (v * den as f64).round();
        if (v * den as f64 - n).abs() < 1e-9 * (1.0 + v.abs()) && n.abs() < 1e15 {
            return Rational::new(n as i128, den);
        }
    }
    None
}

fn rat_latex(r: &Rational) -> String {
    r.to_latex()
}

/// `r·π` in LaTeX (`\frac{\pi}{4}`, `-\frac{3\pi}{4}`, `2\pi`, `0`).
fn pi_latex(r: &Rational) -> String {
    if r.num == 0 {
        return "0".into();
    }
    let sign = if r.num < 0 { "-" } else { "" };
    let n = r.num.abs();
    let top = if n == 1 { "\\pi".to_string() } else { format!("{n}\\pi") };
    if r.den == 1 { format!("{sign}{top}") } else { format!("{sign}\\frac{{{top}}}{{{}}}", r.den) }
}

/// `r·kπ` in LaTeX (`2k\pi`, `\frac{k\pi}{2}`).
fn kpi_latex(r: &Rational, k: &str) -> String {
    let n = r.num.abs();
    let top = if n == 1 { format!("{k}\\pi") } else { format!("{n}{k}\\pi") };
    if r.den == 1 { top } else { format!("\\frac{{{top}}}{{{}}}", r.den) }
}

pub(crate) mod general;

/// A real number with its exact LaTeX form when known.
#[derive(Clone, Debug)]
pub(crate) struct Value {
    pub(crate) v: f64,
    pub(crate) latex: String,
}

impl Value {
    fn rational(r: Rational) -> Self {
        Value { v: r.to_f64(), latex: rat_latex(&r) }
    }
    fn exact(&self) -> Option<Rational> {
        snap(self.v, 1000).filter(|r| rat_latex(r) == self.latex)
    }
}

/// `k√m` reduced, for an integer `d > 0`.
fn sqrt_latex(d: i128) -> (i128, i128) {
    let (mut k, mut m, mut f) = (1i128, d, 2i128);
    while f * f <= m {
        while m % (f * f) == 0 {
            m /= f * f;
            k *= f;
        }
        f += 1;
    }
    (k, m)
}

/// Real roots of a rational polynomial, exact where rational or quadratic.
pub(crate) fn real_roots(p: &UniPoly) -> Vec<Value> {
    let mut out = Vec::new();
    let mut cur = p.clone();
    for r in p.rational_roots() {
        let factor = UniPoly::from_coeffs(vec![-r, Rational::from_int(1)]);
        while let Some((q, rem)) = cur.div_rem(&factor) {
            if !rem.is_zero() {
                break;
            }
            cur = q;
        }
        out.push(Value::rational(r));
    }
    match cur.degree() {
        0 => {}
        1 => {
            let (b, a) = (cur.coeffs[0], cur.coeffs[1]);
            if let Some(r) = (-b) / a {
                out.push(Value::rational(r));
            }
        }
        2 => {
            let (c, b, a) = (cur.coeffs[0], cur.coeffs[1], cur.coeffs[2]);
            let disc = (b * b).and_then(|bb| (Rational::from_int(4) * a).and_then(|fa| fa * c).and_then(|fac| bb - fac));
            if disc.is_none() {
                // The exact discriminant does not fit; the roots exist all the same.
                let (a, b, c) = (a.to_f64(), b.to_f64(), c.to_f64());
                let q = -0.5 * (b + b.signum() * (b * b - 4.0 * a * c).sqrt());
                for v in [q / a, c / q] {
                    if v.is_finite() {
                        out.push(Value { v, latex: crate::complex::format_real_precise(v) });
                    }
                }
            }
            if let Some(disc) = disc
                && disc.num > 0
            {
                // (−b ± √D)/(2a) with D = n/d → √(n d)/d.
                let (k, m) = sqrt_latex(disc.num * disc.den);
                let two_a = (Rational::from_int(2) * a).unwrap_or(Rational::from_int(1));
                let center = ((-b) / two_a).unwrap_or(Rational::from_int(0));
                let coef = (Rational::new(k, disc.den).unwrap_or(Rational::from_int(1)) / two_a)
                    .unwrap_or(Rational::from_int(1));
                let rad = |sign: f64| -> Value {
                    let c_abs = Rational::new(coef.num.abs(), coef.den).unwrap_or(coef);
                    let coef_text = if c_abs.num == 1 && c_abs.den == 1 {
                        format!("\\sqrt{{{m}}}")
                    } else if c_abs.den == 1 {
                        format!("{}\\sqrt{{{m}}}", c_abs.num)
                    } else if c_abs.num == 1 {
                        format!("\\frac{{\\sqrt{{{m}}}}}{{{}}}", c_abs.den)
                    } else {
                        format!("\\frac{{{}\\sqrt{{{m}}}}}{{{}}}", c_abs.num, c_abs.den)
                    };
                    let s = if sign * coef.to_f64() < 0.0 { "-" } else { "+" };
                    let latex = if center.num == 0 {
                        if s == "-" { format!("-{coef_text}") } else { coef_text }
                    } else {
                        format!("{} {s} {coef_text}", rat_latex(&center))
                    };
                    Value { v: center.to_f64() + sign * coef.to_f64() * (m as f64).sqrt(), latex }
                };
                let mut pair = [rad(-1.0), rad(1.0)];
                // The smaller root loses its digits to cancellation; the product c/a keeps them.
                if let Some(product) = c / a
                    && product.num != 0
                {
                    let small = usize::from(pair[0].v.abs() > pair[1].v.abs());
                    pair[small].v = product.to_f64() / pair[1 - small].v;
                }
                out.extend(pair);
            }
        }
        _ => {
            // Repeated roots are only found reliably factor by factor.
            if let Some(f) = crate::algebra::factor_poly(&cur)
                && (f.factors.len() > 1 || f.factors.iter().any(|(_, m)| *m > 1))
            {
                out.extend(f.factors.iter().flat_map(|(q, _)| real_roots(q)));
                out.sort_by(|a, b| a.v.total_cmp(&b.v));
                return out;
            }
            let coeffs: Vec<f64> = cur.coeffs.iter().map(|c| c.to_f64()).collect();
            for z in crate::complex::polynomial_roots_complex(&coeffs) {
                if z.im.abs() < 1e-9 {
                    out.push(Value { v: z.re, latex: crate::complex::format_real_precise(z.re) });
                }
            }
        }
    }
    out.sort_by(|a, b| a.v.total_cmp(&b.v));
    out.dedup_by(|a, b| (a.v - b.v).abs() < 1e-12);
    out
}

// ---------------------------------------------------------------------------------------
// Kernel substitution

#[derive(Clone, Copy, PartialEq, Debug)]
enum Trig {
    Sin,
    Cos,
    Tan,
}

#[derive(Clone, Debug)]
enum Kernel {
    /// `trig(a x + b)`.
    Trig(Trig, Expr),
    /// `base^{g x}` (`base = e` for exp) with `g` the smallest rational exponent step.
    Exp { base: f64, base_latex: String, g: Rational },
    /// `ln(x)`.
    Ln,
}

fn trig_of(name: &str) -> Option<Trig> {
    match name {
        "sin" => Some(Trig::Sin),
        "cos" => Some(Trig::Cos),
        "tan" => Some(Trig::Tan),
        _ => None,
    }
}

/// Exponent `a` when `e` is `a·x` with rational `a`.
fn linear_coeff(e: &Expr, var: &str) -> Option<Rational> {
    let p = UniPoly::from_expr(e, var)?;
    (p.degree() == 1 && p.coeffs[0].num == 0).then_some(p.coeffs[1])
}

/// Exponential base of `e` when it is `e^{u}`, `exp(u)` or `b^{u}` with constant `b > 0`.
fn exp_parts(e: &Expr, var: &str) -> Option<(f64, String, Expr)> {
    match e {
        Expr::Call(f, u) if f == "exp" && contains(u, var) => Some((std::f64::consts::E, "e".into(), (**u).clone())),
        Expr::Pow(b, u) if contains(u, var) && !contains(b, var) => {
            if matches!(b.as_ref(), Expr::Var(n) if n == "e") {
                return Some((std::f64::consts::E, "e".into(), (**u).clone()));
            }
            let bv = eval(b, &HashMap::new()).ok()?;
            let r = snap(bv, 100)?;
            (bv > 0.0 && bv != 1.0).then(|| (bv, rat_latex(&r), (**u).clone()))
        }
        _ => None,
    }
}

fn collect_kernels(e: &Expr, var: &str, out: &mut Vec<Expr>) -> bool {
    if !contains(e, var) {
        return true;
    }
    match e {
        Expr::Var(_) => false,
        Expr::Call(f, u) if trig_of(f).is_some() || f == "ln" || f == "exp" => {
            if f == "exp" || trig_of(f).is_some() || matches!(u.as_ref(), Expr::Var(v) if v == var) {
                out.push(e.clone());
                true
            } else {
                false
            }
        }
        Expr::Pow(b, k) if !contains(k, var) => collect_kernels(b, var, out),
        Expr::Pow(..) if exp_parts(e, var).is_some() => {
            out.push(e.clone());
            true
        }
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
            collect_kernels(a, var, out) && collect_kernels(b, var, out)
        }
        Expr::Neg(a) => collect_kernels(a, var, out),
        _ => false,
    }
}

/// Replace every kernel occurrence by a power of `T`.
fn replace_kernels(e: &Expr, var: &str, kernel: &Kernel) -> Option<Expr> {
    if !contains(e, var) {
        return Some(e.clone());
    }
    let t = Expr::Var(T.into());
    let rec = |x: &Expr| replace_kernels(x, var, kernel);
    Some(match e {
        Expr::Call(f, u) => match (kernel, trig_of(f)) {
            (Kernel::Trig(kind, arg), Some(this)) if **u == *arg => match (kind, this) {
                (a, b) if a == &b => t,
                // cos² = 1 − sin² etc. is handled at the Pow level; odd mixed powers fail.
                _ => return None,
            },
            (Kernel::Exp { .. }, _) if f == "exp" => exp_to_t(e, var, kernel)?,
            (Kernel::Ln, _) if f == "ln" && matches!(u.as_ref(), Expr::Var(v) if v == var) => t,
            _ => return None,
        },
        Expr::Pow(b, k) if !contains(k, var) => {
            // sin^{2n}(u) ↔ (1 − cos²(u))^n when the kernel is the other function.
            if let (Kernel::Trig(kind, arg), Expr::Call(f, u)) = (kernel, b.as_ref())
                && let Some(this) = trig_of(f)
                && **u == *arg
                && this != *kind
                && matches!((kind, this), (Trig::Sin, Trig::Cos) | (Trig::Cos, Trig::Sin))
            {
                let n = eval(k, &HashMap::new()).ok()?;
                if n.fract() != 0.0 || n < 0.0 || (n as i64) % 2 != 0 {
                    return None;
                }
                let one_minus = Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(Expr::Pow(Box::new(t), Box::new(Expr::Num(2.0)))));
                return Some(Expr::Pow(Box::new(one_minus), Box::new(Expr::Num(n / 2.0))));
            }
            Expr::Pow(Box::new(rec(b)?), k.clone())
        }
        Expr::Pow(..) => exp_to_t(e, var, kernel)?,
        Expr::Add(a, b) => Expr::Add(Box::new(rec(a)?), Box::new(rec(b)?)),
        Expr::Sub(a, b) => Expr::Sub(Box::new(rec(a)?), Box::new(rec(b)?)),
        Expr::Mul(a, b) => Expr::Mul(Box::new(rec(a)?), Box::new(rec(b)?)),
        Expr::Div(a, b) => Expr::Div(Box::new(rec(a)?), Box::new(rec(b)?)),
        Expr::Neg(a) => Expr::Neg(Box::new(rec(a)?)),
        _ => return None,
    })
}

/// `base^{a x + c}` = base^{c} · T^{a/g}.
fn exp_to_t(e: &Expr, var: &str, kernel: &Kernel) -> Option<Expr> {
    let Kernel::Exp { base, g, .. } = kernel else { return None };
    let (b, _, u) = exp_parts(e, var)?;
    if (b - base).abs() > 1e-12 {
        return None;
    }
    let p = UniPoly::from_expr(&u, var)?;
    if p.degree() != 1 {
        return None;
    }
    let ratio = (p.coeffs[1] / *g)?;
    if ratio.den != 1 {
        return None;
    }
    let t_pow = Expr::Pow(Box::new(Expr::Var(T.into())), Box::new(Expr::Num(ratio.num as f64)));
    let c = p.coeffs[0].to_f64();
    Some(if c == 0.0 { t_pow } else { Expr::Mul(Box::new(Expr::Num(base.powf(c))), Box::new(t_pow)) })
}

fn choose_kernel(kernels: &[Expr], var: &str) -> Option<Kernel> {
    let first = kernels.first()?;
    if let Expr::Call(f, u) = first
        && let Some(kind) = trig_of(f)
    {
        // All trig kernels must share the argument; prefer sin when sin and cos mix.
        let mut kinds = BTreeSet::new();
        for k in kernels {
            match k {
                Expr::Call(g, w) if trig_of(g).is_some() && w == u => {
                    kinds.insert(g.clone());
                }
                _ => return None,
            }
        }
        let kind = if kinds.len() == 1 { kind } else if kinds.contains("tan") { return None } else { Trig::Sin };
        return Some(Kernel::Trig(kind, (**u).clone()));
    }
    if matches!(first, Expr::Call(f, _) if f == "ln") {
        return kernels.iter().all(|k| matches!(k, Expr::Call(f, _) if f == "ln")).then_some(Kernel::Ln);
    }
    let (base, base_latex, _) = exp_parts(first, var)?;
    let mut g: Option<Rational> = None;
    for k in kernels {
        let (b, _, u) = exp_parts(k, var)?;
        if (b - base).abs() > 1e-12 {
            return None;
        }
        let p = UniPoly::from_expr(&u, var)?;
        if p.degree() != 1 {
            return None;
        }
        let a = p.coeffs[1];
        g = Some(match g {
            None => a,
            Some(prev) => rational_gcd(prev, a),
        });
    }
    Some(Kernel::Exp { base, base_latex, g: g? })
}

pub(crate) fn rational_gcd(a: Rational, b: Rational) -> Rational {
    fn gcd(a: i128, b: i128) -> i128 {
        if b == 0 { a.abs() } else { gcd(b, a % b) }
    }
    let num = gcd(a.num * b.den, b.num * a.den);
    Rational::new(num, a.den * b.den).unwrap_or(a)
}

/// One family `x = offset + period·k` (period `None` for isolated roots).
#[derive(Clone, Debug)]
struct Family {
    offset: f64,
    offset_latex: String,
    /// Exact `offset/π` when it is a rational multiple of π.
    offset_pi: Option<Rational>,
    period_pi: Option<Rational>,
}

fn principal(kind: Trig, c: f64) -> Option<f64> {
    match kind {
        Trig::Sin if c.abs() <= 1.0 => Some(c.asin()),
        Trig::Cos if c.abs() <= 1.0 => Some(c.acos()),
        Trig::Tan => Some(c.atan()),
        _ => None,
    }
}

fn trig_name(kind: Trig) -> &'static str {
    match kind {
        Trig::Sin => "\\arcsin",
        Trig::Cos => "\\arccos",
        Trig::Tan => "\\arctan",
    }
}

/// Families of `u` with `trig(u) = c`.
fn trig_families(kind: Trig, c: &Value) -> Vec<(f64, String, Option<Rational>, Rational)> {
    let Some(theta) = principal(kind, c.v) else { return Vec::new() };
    let exact = snap(theta / PI, 12);
    let two = Rational::from_int(2);
    let one = Rational::from_int(1);
    let theta_latex = |t: f64, sign: f64| -> (f64, String, Option<Rational>) {
        match exact {
            Some(r) => {
                let r = if sign < 0.0 { -r } else { r };
                (t, pi_latex(&r), Some(r))
            }
            None => {
                let base = format!("{}\\left({}\\right)", trig_name(kind), c.latex);
                (t, if sign < 0.0 { format!("-{base}") } else { base }, None)
            }
        }
    };
    match kind {
        Trig::Tan => {
            let (t, l, r) = theta_latex(theta, 1.0);
            vec![(t, l, r, one)]
        }
        Trig::Sin => {
            if (c.v.abs() - 1.0).abs() < 1e-15 {
                let (t, l, r) = theta_latex(theta, 1.0);
                return vec![(t, l, r, two)];
            }
            if c.v == 0.0 {
                return vec![(0.0, "0".into(), Some(Rational::from_int(0)), one)];
            }
            let (t1, l1, r1) = theta_latex(theta, 1.0);
            let other = PI - theta;
            let (l2, r2) = match r1 {
                Some(r) => {
                    let o = (one - r).unwrap_or(one);
                    (pi_latex(&o), Some(o))
                }
                None => (format!("\\pi - {l1}"), None),
            };
            vec![(t1, l1, r1, two), (other, l2, r2, two)]
        }
        Trig::Cos => {
            if (c.v.abs() - 1.0).abs() < 1e-15 {
                let (t, l, r) = theta_latex(theta, 1.0);
                return vec![(t, l, r, two)];
            }
            if c.v == 0.0 {
                let half = Rational::new(1, 2).unwrap_or(one);
                return vec![(PI / 2.0, pi_latex(&half), Some(half), one)];
            }
            let (t1, l1, r1) = theta_latex(theta, 1.0);
            let (t2, l2, r2) = theta_latex(-theta, -1.0);
            vec![(t1, l1, r1, two), (t2, l2, r2, two)]
        }
    }
}

/// Solve `standard(x) = 0` when it is a polynomial in one kernel. Returns the result LaTeX.
pub fn solve_by_kernel(standard: &Expr, var: &str) -> Option<String> {
    let mut kernels = Vec::new();
    if !collect_kernels(standard, var, &mut kernels) || kernels.is_empty() {
        return None;
    }
    let kernel = choose_kernel(&kernels, var)?;
    let param = if var == "k" { "m" } else { "k" };
    let substituted = replace_kernels(standard, var, &kernel).map(|e| simplify(&e)).filter(|e| !contains(e, var));
    let (roots, trig_pairs): (Vec<Value>, Vec<(Trig, Value)>) = match (&substituted, &kernel) {
        (Some(in_t), _) => {
            let roots = poly_roots_in_t(in_t)?;
            let pairs = match &kernel {
                Kernel::Trig(kind, _) => roots.iter().map(|c| (*kind, c.clone())).collect(),
                _ => Vec::new(),
            };
            (roots, pairs)
        }
        // sin and cos mixed with odd powers: homogeneous in (sin, cos) → tan.
        (None, Kernel::Trig(_, arg)) => (Vec::new(), homogeneous_trig(standard, var, arg)?),
        (None, _) => return None,
    };
    match &kernel {
        Kernel::Trig(_, arg) => {
            // u = a x + b
            let b = at(arg, var, 0.0)?;
            let a = at(arg, var, 1.0)? - b;
            let a_r = snap(a, 12)?;
            if a == 0.0 || (at(arg, var, 2.0)? - (2.0 * a + b)).abs() > 1e-9 {
                return None;
            }
            let b_pi = snap(b / PI, 12);
            let b_rat = snap(b, 12);
            let mut families: Vec<Family> = Vec::new();
            for (kind, c) in &trig_pairs {
                for (theta, theta_latex, theta_pi, period) in trig_families(*kind, c) {
                    let offset = (theta - b) / a;
                    let period_pi = (period / a_r).map(|p| Rational::new(p.num.abs(), p.den).unwrap_or(p));
                    let offset_pi = match (theta_pi, b_pi) {
                        (Some(t), Some(bp)) => (t - bp).and_then(|d| d / a_r),
                        (Some(t), None) if b == 0.0 => t / a_r,
                        _ => None,
                    };
                    let offset_latex = match offset_pi {
                        Some(r) => pi_latex(&r),
                        None => {
                            let shifted = if b == 0.0 {
                                theta_latex.clone()
                            } else if let Some(bp) = b_pi {
                                format!("{theta_latex} - {}", pi_latex(&bp))
                            } else {
                                format!("{theta_latex} - {}", rat_latex(&b_rat?))
                            };
                            if a_r == Rational::from_int(1) {
                                shifted
                            } else {
                                format!("\\frac{{{shifted}}}{{{}}}", rat_latex(&a_r))
                            }
                        }
                    };
                    families.push(Family { offset, offset_latex, offset_pi, period_pi });
                }
            }
            if families.is_empty() {
                return Some("\\emptyset".into());
            }
            // Verify each family at k = 0 and k = 1.
            for f in &families {
                let p = f.period_pi.map_or(0.0, |r| r.to_f64() * PI);
                for x in [f.offset, f.offset + p] {
                    let residual = at(standard, var, x)?;
                    if residual.abs() > 1e-7 {
                        return None;
                    }
                }
            }
            merge_half_periods(&mut families);
            let parts: Vec<String> = families
                .iter()
                .map(|f| {
                    let period = f.period_pi.map(|p| kpi_latex(&p, param)).unwrap_or_default();
                    if f.offset_latex == "0" {
                        format!("{var} = {period}")
                    } else {
                        format!("{var} = {} + {period}", f.offset_latex)
                    }
                })
                .collect();
            Some(format!("{},\\quad {param}\\in\\mathbb{{Z}}", parts.join(",\\quad ")))
        }
        Kernel::Exp { base, base_latex, g } => {
            let mut sols: Vec<(f64, String)> = Vec::new();
            for c in roots.iter().filter(|c| c.v > 0.0) {
                // T = base^{g x} = c  ⇒  x = log_base(c) / g
                let x = c.v.ln() / base.ln() / g.to_f64();
                let exact_log = |c: &Value| -> Option<Rational> {
                    let lr = snap(c.v.ln() / base.ln(), 12)?;
                    ((base.powf(lr.to_f64()) - c.v).abs() < 1e-13 * c.v).then_some(lr)
                };
                let latex = if let Some(lr) = exact_log(c) {
                    rat_latex(&(lr / *g)?)
                } else {
                    let ln_c = if base_latex == "e" {
                        format!("\\ln\\left({}\\right)", c.latex)
                    } else {
                        format!("\\frac{{\\ln\\left({}\\right)}}{{\\ln {}}}", c.latex, base_latex)
                    };
                    if *g == Rational::from_int(1) { ln_c } else if *g == Rational::from_int(-1) { format!("-{ln_c}") } else { format!("{}{}", rat_latex(&(Rational::from_int(1) / *g)?), ln_c) }
                };
                if solves(standard, var, x) {
                    sols.push((x, latex));
                } else {
                    return None;
                }
            }
            Some(format_roots(var, sols))
        }
        Kernel::Ln => {
            let mut sols = Vec::new();
            for c in &roots {
                let x = c.v.exp();
                let latex = match c.exact() {
                    Some(r) if r.num == 0 => "1".into(),
                    Some(r) if r.num == 1 && r.den == 1 => "e".into(),
                    _ => format!("e^{{{}}}", c.latex),
                };
                if solves(standard, var, x) {
                    sols.push((x, latex));
                } else {
                    return None;
                }
            }
            Some(format_roots(var, sols))
        }
    }
}

/// `x` satisfies the equation: a small residual, or a sign change within rounding of `x` when the
/// terms are too large for an absolute test.
fn solves(standard: &Expr, var: &str, x: f64) -> bool {
    let h = 1e-9 * (1.0 + x.abs());
    at(standard, var, x).is_some_and(|r| r.abs() < 1e-7 * (1.0 + x.abs()))
        || matches!((at(standard, var, x - h), at(standard, var, x + h)), (Some(a), Some(b)) if a * b <= 0.0)
}

/// Root of `α T + β` whose size is far from one. Interpolation below would round it away.
fn extreme_linear_root(in_t: &Expr) -> Option<Value> {
    let slope = simplify(&crate::cas::differentiate(in_t, T).ok()?);
    if contains(&slope, T) {
        return None;
    }
    let constant = simplify(&crate::calculus::substitute(in_t, T, &Expr::Num(0.0)));
    let none = HashMap::new();
    let v = -eval(&constant, &none).ok()? / eval(&slope, &none).ok()?;
    if !v.is_finite() || v == 0.0 || (1e-6..=1e6).contains(&v.abs()) {
        return None;
    }
    let exact = simplify(&Expr::Div(Box::new(Expr::Neg(Box::new(constant))), Box::new(slope)));
    Some(Value { v, latex: crate::cas::expr_to_latex(&exact) })
}

/// Real roots of `in_t` as a polynomial in `T`: exact over ℚ, otherwise (irrational
/// coefficients such as `√3/2`) by fitting a degree ≤ 4 polynomial numerically.
fn poly_roots_in_t(in_t: &Expr) -> Option<Vec<Value>> {
    if let Some(poly) = UniPoly::from_expr(in_t, T) {
        if poly.degree() == 0 || poly.degree() > 6 {
            return None;
        }
        return Some(real_roots(&poly));
    }
    if let Some(root) = extreme_linear_root(in_t) {
        return Some(vec![root]);
    }
    let f = |t: f64| at(in_t, T, t);
    // Newton divided differences on 0..=5, then check the fit elsewhere.
    let xs: Vec<f64> = (0..6).map(|i| i as f64 - 2.0).collect();
    let ys: Vec<f64> = xs.iter().map(|&x| f(x)).collect::<Option<_>>()?;
    for degree in 1..=4usize {
        // Least-squares-free exact interpolation through degree+1 points (monomial basis).
        let n = degree + 1;
        let rows: Vec<Vec<f64>> = xs[..n].iter().map(|&x| (0..n).map(|k| x.powi(k as i32)).collect()).collect();
        let m = crate::linalg::Matrix::new(rows).ok()?;
        let Ok(coeffs) = m.solve_linear_system(&ys[..n]) else { continue };
        let fits = [0.37_f64, 1.91, -3.3, 2.7].iter().all(|&t| {
            let p: f64 = coeffs.iter().enumerate().map(|(k, c)| c * t.powi(k as i32)).sum();
            f(t).is_some_and(|v| (v - p).abs() < 1e-9 * (1.0 + v.abs()))
        });
        if !fits {
            continue;
        }
        if coeffs[degree].abs() < 1e-12 {
            return None;
        }
        let mut roots: Vec<Value> = crate::complex::polynomial_roots_complex(&coeffs)
            .into_iter()
            .filter(|z| z.im.abs() < 1e-9)
            .map(|z| Value { v: z.re, latex: crate::complex::format_real_precise(z.re) })
            .collect();
        roots.sort_by(|a, b| a.v.total_cmp(&b.v));
        roots.dedup_by(|a, b| (a.v - b.v).abs() < 1e-10);
        // Fitted coefficients cannot tell a tiny root from zero.
        if degree > 1 && roots.iter().any(|r| r.v.abs() < 1e-9) && f(0.0) != Some(0.0) {
            return None;
        }
        return Some(roots);
    }
    None
}

/// `P(sin u, cos u) = 0` homogeneous of degree `n`: divide by `cos^n u` to get a polynomial in
/// `tan u`; `cos u = 0` is added when it satisfies the equation.
fn homogeneous_trig(standard: &Expr, var: &str, arg: &Expr) -> Option<Vec<(Trig, Value)>> {
    const C: &str = "__solve_C";
    fn swap(e: &Expr, arg: &Expr) -> Expr {
        let t = Expr::Var(T.into());
        let c = Expr::Var(C.into());
        match e {
            Expr::Call(f, u) if **u == *arg && f == "sin" => Expr::Mul(Box::new(t), Box::new(c)),
            Expr::Call(f, u) if **u == *arg && f == "cos" => c,
            Expr::Call(f, u) if **u == *arg && f == "tan" => t,
            Expr::Add(a, b) => Expr::Add(Box::new(swap(a, arg)), Box::new(swap(b, arg))),
            Expr::Sub(a, b) => Expr::Sub(Box::new(swap(a, arg)), Box::new(swap(b, arg))),
            Expr::Mul(a, b) => Expr::Mul(Box::new(swap(a, arg)), Box::new(swap(b, arg))),
            Expr::Div(a, b) => Expr::Div(Box::new(swap(a, arg)), Box::new(swap(b, arg))),
            Expr::Pow(a, k) => Expr::Pow(Box::new(swap(a, arg)), k.clone()),
            Expr::Neg(a) => Expr::Neg(Box::new(swap(a, arg))),
            other => other.clone(),
        }
    }
    let tc = swap(standard, arg);
    if contains(&tc, var) {
        return None;
    }
    let eval_tc = |t: f64, c: f64| eval(&tc, &HashMap::from([(T.to_string(), t), (C.to_string(), c)])).ok();
    // Degree of homogeneity from scaling C.
    let base = eval_tc(0.7, 1.0)?;
    let scaled = eval_tc(0.7, 2.0)?;
    if base == 0.0 {
        return None;
    }
    let n = (scaled / base).abs().log2().round();
    for t in [-1.3, 0.2, 2.4] {
        let (b, s) = (eval_tc(t, 1.0)?, eval_tc(t, 2.0)?);
        if (s - b * 2f64.powf(n)).abs() > 1e-9 * (1.0 + s.abs()) {
            return None;
        }
        // One ratio can agree by accident: T²C² + 3C − 2 takes the values T² + 1 and 4(T² + 1).
        let third = eval_tc(t, 3.0)?;
        if (third - b * 3f64.powf(n)).abs() > 1e-9 * (1.0 + third.abs()) {
            return None;
        }
    }
    let in_t = simplify(&crate::calculus::substitute(&tc, C, &Expr::Num(1.0)));
    let mut pairs: Vec<(Trig, Value)> = poly_roots_in_t(&in_t)?.into_iter().map(|v| (Trig::Tan, v)).collect();
    let b = at(arg, var, 0.0)?;
    let a = at(arg, var, 1.0)? - b;
    let cos_zero_ok = [PI / 2.0, -PI / 2.0]
        .iter()
        .all(|u| at(standard, var, (u - b) / a).is_some_and(|r| r.abs() < 1e-9));
    if cos_zero_ok {
        pairs.push((Trig::Cos, Value { v: 0.0, latex: "0".into() }));
    }
    Some(pairs)
}

/// Families with the same period whose offsets differ by half a period merge into one with
/// half the period (`π/4 + 2kπ` and `5π/4 + 2kπ` → `π/4 + kπ`).
fn merge_half_periods(families: &mut Vec<Family>) {
    'again: loop {
        for i in 0..families.len() {
            for j in i + 1..families.len() {
                let (a, b) = (&families[i], &families[j]);
                if let (Some(pa), Some(pb), Some(oa), Some(ob)) = (a.period_pi, b.period_pi, a.offset_pi, b.offset_pi)
                    && pa == pb
                    && let Some(half) = pa / Rational::from_int(2)
                    && let Some(diff) = ob - oa
                    && let Some(steps) = diff / half
                    && steps.den == 1
                    && steps.num % 2 != 0
                {
                    // Normalise the offset into [0, half).
                    let mut off = oa;
                    while off.to_f64() >= half.to_f64() {
                        off = (off - half).unwrap_or(off);
                    }
                    while off.to_f64() < 0.0 {
                        off = (off + half).unwrap_or(off);
                    }
                    families[i] = Family {
                        offset: off.to_f64() * PI,
                        offset_latex: pi_latex(&off),
                        offset_pi: Some(off),
                        period_pi: Some(half),
                    };
                    families.remove(j);
                    continue 'again;
                }
            }
        }
        break;
    }
    families.sort_by(|a, b| a.offset.total_cmp(&b.offset));
}

fn format_roots(var: &str, mut sols: Vec<(f64, String)>) -> String {
    sols.sort_by(|a, b| a.0.total_cmp(&b.0));
    sols.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-12);
    match sols.len() {
        0 => "\\emptyset".into(),
        1 => format!("{var} = {}", sols[0].1),
        _ => sols.iter().enumerate().map(|(i, (_, l))| format!("{var}_{{{}}} = {l}", i + 1)).collect::<Vec<_>>().join(",\\quad "),
    }
}

/// `x e^{x} = c` (also `x e^{ax} = c`) ⇒ `x = W(a c)/a`.
pub fn solve_lambert(lhs: &Expr, rhs: &Expr, var: &str) -> Option<String> {
    let c = eval(rhs, &HashMap::new()).ok()?;
    let (x_part, e_part) = match lhs {
        Expr::Mul(a, b) if matches!(a.as_ref(), Expr::Var(v) if v == var) => (a, b),
        Expr::Mul(a, b) if matches!(b.as_ref(), Expr::Var(v) if v == var) => (b, a),
        _ => return None,
    };
    let _ = x_part;
    let (base, _, u) = exp_parts(e_part, var)?;
    if (base - std::f64::consts::E).abs() > 1e-12 {
        return None;
    }
    let a = linear_coeff(&u, var)?;
    let arg = a.to_f64() * c;
    if arg < -1.0 / std::f64::consts::E {
        return Some("\\emptyset".into());
    }
    let c_r = snap(c, 100).filter(|r| r.num != 0 || c == 0.0)?;
    let w_arg = (a * c_r).map(|r| rat_latex(&r))?;
    let main = if a == Rational::from_int(1) {
        format!("W\\left({w_arg}\\right)")
    } else {
        format!("\\frac{{W\\left({w_arg}\\right)}}{{{}}}", rat_latex(&a))
    };
    let w0 = crate::special::lambertw(arg).ok()?;
    let x0 = w0 / a.to_f64();
    let mut text = format!("{var} = {main} \\approx {}", crate::complex::format_real_precise(x0));
    if arg < 0.0 && arg > -1.0 / std::f64::consts::E {
        // Second real branch W_{-1}.
        if let Ok(wm) = crate::special::lambertw_branch(-1, arg) {
            text.push_str(&format!(
                ",\\quad {var} = W_{{-1}}\\left({w_arg}\\right) \\approx {}",
                crate::complex::format_real_precise(wm / a.to_f64())
            ));
        }
    }
    Some(text)
}

/// All roots of a polynomial equation whose coefficients contain the imaginary unit `i`.
pub fn solve_complex_polynomial(equation: &Expr, var: &str) -> Option<String> {
    use crate::complex::Complex;
    if var == "i" || !contains(equation, "i") {
        return None;
    }
    let poly = crate::poly::MultiPoly::from_expr(&sides(equation))?;
    let mut coeffs: Vec<Complex> = Vec::new();
    for (mono, c) in &poly.terms {
        if mono.iter().any(|(v, &k)| k > 0 && v != var && v != "i") {
            return None;
        }
        let degree = mono.get(var).copied().unwrap_or(0) as usize;
        let c = c.to_f64();
        let term = match mono.get("i").copied().unwrap_or(0) % 4 {
            0 => Complex::new(c, 0.0),
            1 => Complex::new(0.0, c),
            2 => Complex::new(-c, 0.0),
            _ => Complex::new(0.0, -c),
        };
        if coeffs.len() <= degree {
            coeffs.resize(degree + 1, Complex::ZERO);
        }
        coeffs[degree] = coeffs[degree] + term;
    }
    if coeffs.len() < 2 || coeffs.len() > 40 {
        return None;
    }
    let at = |z: Complex| coeffs.iter().rev().fold(Complex::ZERO, |acc, c| acc * z + *c);
    let size: f64 = coeffs.iter().map(|c| c.abs()).sum();
    let roots = crate::complex::polynomial_roots_complex(&coeffs);
    let mut items = Vec::new();
    let mut exact = true;
    for z in &roots {
        let part = |v: f64| snap(v, 100);
        let (re, im) = match (part(z.re), part(z.im)) {
            (Some(re), Some(im)) if at(Complex::new(re.to_f64(), im.to_f64())).abs() <= 1e-13 * size => {
                (rat_latex(&re), rat_latex(&im))
            }
            _ => {
                exact = false;
                (crate::complex::format_real_precise(z.re), crate::complex::format_real_precise(z.im))
            }
        };
        let imaginary = match im.as_str() {
            "1" => "i".to_string(),
            "-1" => "-i".to_string(),
            _ => format!("{im}i"),
        };
        items.push(match (re.as_str(), im.as_str()) {
            (_, "0") => re,
            ("0", _) => imaginary,
            _ if imaginary.starts_with('-') => format!("{re} - {}", &imaginary[1..]),
            _ => format!("{re} + {imaginary}"),
        });
    }
    let relation = if exact { "=" } else { "\\approx" };
    if let [only] = items.as_slice() {
        return Some(format!("{var} {relation} {only}"));
    }
    let list: Vec<String> =
        items.iter().enumerate().map(|(k, z)| format!("{var}_{{{}}} {relation} {z}", k + 1)).collect();
    (!list.is_empty()).then(|| list.join(",\\quad "))
}

/// `x^n = c` with all `n` complex roots in closed form.
pub fn solve_binomial(poly: &UniPoly, var: &str) -> Option<String> {
    let n = poly.degree();
    if !(2..=12).contains(&n) || poly.coeffs[1..n].iter().any(|c| c.num != 0) || poly.coeffs[0].num == 0 {
        return None;
    }
    let c = ((-poly.coeffs[0]) / poly.coeffs[n])?;
    let mag = c.to_f64().abs();
    let r = mag.powf(1.0 / n as f64);
    let r_text = match snap(r, 100) {
        Some(q) if (q.to_f64().powi(n as i32) - mag).abs() < 1e-9 * mag => rat_latex(&q),
        _ => {
            let abs_c = Rational::new(c.num.abs(), c.den)?;
            if n == 2 { format!("\\sqrt{{{}}}", rat_latex(&abs_c)) } else { format!("\\sqrt[{n}]{{{}}}", rat_latex(&abs_c)) }
        }
    };
    let neg = c.num < 0;
    let mut items = Vec::new();
    for k in 0..n {
        // angle = (2k + [c<0]) π / n
        let num = 2 * k as i128 + i128::from(neg);
        let ang = Rational::new(num, n as i128)?;
        let theta = ang.to_f64() * PI;
        let (cs, sn) = (theta.cos(), theta.sin());
        // cos/sin of the angle as q·√m (m ∈ {1, 2, 3}).
        let exact_trig = |v: f64| -> Option<(Rational, i128)> {
            for (m, base) in [(1i128, 1.0f64), (2, std::f64::consts::SQRT_2), (3, 3f64.sqrt())] {
                for (n, d) in [(0i128, 1i128), (1, 1), (-1, 1), (1, 2), (-1, 2)] {
                    if m > 1 && n == 0 {
                        continue;
                    }
                    if (v - base * n as f64 / d as f64).abs() < 1e-12 {
                        return Some((Rational::new(n, d)?, m));
                    }
                }
            }
            None
        };
        let r_rat = snap(r, 100).filter(|q| (q.to_f64().powi(n as i32) - mag).abs() < 1e-9 * mag);
        // q·√m·r as LaTeX with a leading sign.
        let term = |q: Rational, m: i128| -> (bool, String) {
            let (coef, radical) = match r_rat {
                Some(rr) => ((q * rr).unwrap_or(q), String::new()),
                None => (q, r_text.clone()),
            };
            let neg = coef.num < 0;
            let abs = Rational::new(coef.num.abs(), coef.den).unwrap_or(coef);
            let sqrt = if m == 1 { String::new() } else { format!("\\sqrt{{{m}}}") };
            let body = match (abs.num == 1 && abs.den == 1, sqrt.is_empty(), radical.is_empty()) {
                (true, true, true) => "1".to_string(),
                (true, _, _) => format!("{sqrt}{}{radical}", if !sqrt.is_empty() && !radical.is_empty() { "\\," } else { "" }),
                (false, _, _) if abs.den == 1 => format!("{}{sqrt}{}{radical}", abs.num, if !radical.is_empty() { "\\," } else { "" }),
                (false, _, _) => {
                    let top = if abs.num == 1 && !sqrt.is_empty() { sqrt.clone() } else { format!("{}{sqrt}", abs.num) };
                    format!("\\frac{{{top}}}{{{}}}{}{radical}", abs.den, if !radical.is_empty() { "\\," } else { "" })
                }
            };
            (neg, body)
        };
        let value = match (exact_trig(cs), exact_trig(sn)) {
            (Some((qr, mr)), Some((qi, mi))) => {
                let re = (qr.num != 0).then(|| term(qr, mr));
                let im = (qi.num != 0).then(|| term(qi, mi));
                let im_text = |(neg, body): (bool, String)| -> (bool, String) {
                    if body == "1" { (neg, "i".into()) } else { (neg, format!("{body}\\,i")) }
                };
                match (re, im.map(im_text)) {
                    (None, None) => "0".into(),
                    (Some((n, b)), None) => format!("{}{b}", if n { "-" } else { "" }),
                    (None, Some((n, b))) => format!("{}{b}", if n { "-" } else { "" }),
                    (Some((nr, br)), Some((ni, bi))) => {
                        format!("{}{br} {} {bi}", if nr { "-" } else { "" }, if ni { "-" } else { "+" })
                    }
                }
            }
            _ => {
                if ang.num == 0 {
                    r_text.clone()
                } else {
                    format!("{r_text}\\,e^{{i {}}}", pi_latex(&ang))
                }
            }
        };
        items.push(format!("{var}_{{{}}} = {value}", k + 1));
    }
    Some(items.join(",\\quad "))
}

// ---------------------------------------------------------------------------------------
// Systems

fn sides(e: &Expr) -> Expr {
    match e {
        Expr::Equation(l, r) => simplify(&Expr::Sub(l.clone(), r.clone())),
        other => simplify(other),
    }
}

fn system_vars(eqs: &[Expr]) -> Vec<String> {
    let mut vars = BTreeSet::new();
    for e in eqs {
        crate::cas::collect_vars(e, &mut vars);
    }
    for c in ["pi", "π", "e", "i"] {
        vars.remove(c);
    }
    vars.into_iter().collect()
}

fn big_latex(r: &BigRational) -> String {
    if r.den == BigInt::one() {
        r.num.to_string()
    } else if r.num.is_negative() {
        format!("-\\frac{{{}}}{{{}}}", -r.num.clone(), r.den)
    } else {
        format!("\\frac{{{}}}{{{}}}", r.num, r.den)
    }
}

/// Solve a system of equations. Returns the result LaTeX.
pub fn solve_system(equations: &[Expr]) -> Result<String, String> {
    let vars = system_vars(equations);
    if vars.is_empty() {
        return Err("Sistemde bilinmeyen yok".into());
    }
    let zeroed: Vec<Expr> = equations.iter().map(sides).collect();
    // Linear: exact Gaussian elimination.
    let polys: Option<Vec<crate::poly::MultiPoly>> = zeroed.iter().map(crate::poly::MultiPoly::from_expr).collect();
    if let Some(polys) = &polys
        && polys.iter().all(|p| p.terms.keys().all(|m| m.values().sum::<u32>() <= 1))
    {
        return solve_linear(polys, &vars);
    }
    if let Some(text) = polys.as_deref().and_then(|p| solve_polynomial_system(p, &vars)) {
        return Ok(text);
    }
    if polys.is_some() {
        let names: Vec<&str> = vars.iter().map(String::as_str).collect();
        if let Ok(sols) = crate::groebner::solve_poly_system(&zeroed, &names)
            && !sols.is_empty()
        {
            let mut rows: Vec<String> = Vec::new();
            for sol in sols {
                let ok = zeroed.iter().all(|z| {
                    let env: HashMap<String, f64> = sol.iter().cloned().collect();
                    eval(z, &env).is_ok_and(|r| r.abs() < 1e-7)
                });
                if !ok {
                    continue;
                }
                let vals: Vec<String> = vars
                    .iter()
                    .map(|v| {
                        let x = sol.iter().find(|(n, _)| n == v).map_or(f64::NAN, |p| p.1);
                        snap(x, 1000).map_or_else(|| crate::complex::format_real_precise(x), |r| rat_latex(&r))
                    })
                    .collect();
                let row = format!("\\left({}\\right) = \\left({}\\right)", vars.join(", "), vals.join(", "));
                if !rows.contains(&row) {
                    rows.push(row);
                }
            }
            if !rows.is_empty() {
                return Ok(rows.join(",\\quad "));
            }
        }
    }
    solve_newton(&zeroed, &vars)
}

/// Every solution over ℂ of a polynomial system with finitely many solutions: each unknown has
/// an elimination polynomial over ℚ (lexicographic Gröbner basis with that unknown last), its
/// roots are written in closed form where possible, and the combinations that satisfy all
/// equations are kept. Real solutions come first. `None` when there are infinitely many
/// solutions or the search would be too large.
fn solve_polynomial_system(polys: &[crate::poly::MultiPoly], vars: &[String]) -> Option<String> {
    let found = polynomial_candidates(polys, vars)?;
    if found.is_empty() {
        return Some("\\emptyset\\;\\text{(tutarsız sistem)}".into());
    }
    let rows: Vec<String> = found.iter().map(|s| {
        let vals: Vec<&str> = s.iter().map(|r| r.0.as_str()).collect();
        format!("\\left({}\\right) = \\left({}\\right)", vars.join(", "), vals.join(", "))
    }).collect();
    Some(rows.join(",\\quad "))
}

/// Candidate tuples in variable order, prior to display formatting.
/// The caller must check each tuple against the original equations.
pub fn polynomial_candidates(polys: &[crate::poly::MultiPoly], vars: &[String])
    -> Option<Vec<Vec<(String, crate::complex::Complex)>>> {
    use crate::complex::Complex;
    type Root = (String, Complex);
    let mut choices: Vec<Vec<Root>> = Vec::new();
    for v in vars {
        let mut order: Vec<String> = vars.iter().filter(|w| *w != v).cloned().collect();
        order.push(v.clone());
        let basis = crate::groebner::groebner_basis(polys, &order)?;
        if basis.iter().any(|g| g.terms.len() == 1 && g.terms.keys().all(|m| m.values().all(|&e| e == 0))) {
            return Some(vec![]);
        }
        let eliminated = basis.iter().find(|g| g.terms.keys().all(|m| m.iter().all(|(w, &e)| w == v || e == 0)))?;
        let mut coeffs = Vec::new();
        for (m, c) in &eliminated.terms {
            let d = m.get(v).copied().unwrap_or(0) as usize;
            if coeffs.len() <= d {
                coeffs.resize(d + 1, Rational::from_int(0));
            }
            coeffs[d] = *c;
        }
        let poly = UniPoly::from_coeffs(coeffs);
        let mut roots: Vec<Root> = Vec::new();
        for (f, _) in &crate::algebra::factor_poly(&poly)?.factors {
            match crate::algebra::polynomial_roots_exact(f) {
                Some(rs) => roots.extend(rs.into_iter().map(|(l, (re, im))| (l, Complex::new(re, im)))),
                None => {
                    let c: Vec<f64> = f.coeffs.iter().map(|c| c.to_f64()).collect();
                    roots.extend(crate::complex::polynomial_roots_complex(&c).into_iter().map(|z| (z.to_string(), z)));
                }
            }
        }
        choices.push(roots);
    }
    if choices.iter().map(Vec::len).try_fold(1usize, |a, n| a.checked_mul(n)).is_none_or(|n| n > 20_000) {
        return None;
    }
    let mut partial: Vec<Vec<&Root>> = vec![Vec::new()];
    for roots in &choices {
        partial = partial.into_iter().flat_map(|p| roots.iter().map(move |r| [p.clone(), vec![r]].concat())).collect();
    }
    let satisfies = |sol: &[&Root]| {
        polys.iter().all(|p| {
            let (mut sum, mut size) = (Complex::from_real(0.0), 1.0);
            for (m, c) in &p.terms {
                let mut t = Complex::from_real(c.to_f64());
                for (w, &e) in m {
                    let Some(j) = vars.iter().position(|x| x == w) else { return false };
                    for _ in 0..e {
                        t = t * sol[j].1;
                    }
                }
                size += t.abs();
                sum = sum + t;
            }
            sum.abs() <= 1e-9 * size
        })
    };
    let mut found: Vec<Vec<&Root>> = partial.into_iter().filter(|s| satisfies(s)).collect();
    if found.is_empty() {
        return None;
    }
    let real = |s: &[&Root]| s.iter().all(|r| r.1.im == 0.0);
    found.sort_by(|a, b| {
        real(b).cmp(&real(a)).then_with(|| {
            a.iter().zip(b).map(|(p, q)| p.1.re.total_cmp(&q.1.re).then(q.1.im.total_cmp(&p.1.im))).find(|o| o.is_ne()).unwrap_or(std::cmp::Ordering::Equal)
        })
    });
    Some(found.into_iter().map(|row| row.into_iter().cloned().collect()).collect())
}

fn solve_linear(polys: &[crate::poly::MultiPoly], vars: &[String]) -> Result<String, String> {
    use crate::linalg::BigRationalMatrix;
    let n = vars.len();
    let mut rows = Vec::new();
    for p in polys {
        let mut row = vec![BigRational::from_int(BigInt::zero()); n + 1];
        for (mono, c) in &p.terms {
            let c = BigRational::from_rational(*c);
            match mono.iter().next() {
                None => row[n] = -c,
                Some((v, _)) => {
                    let j = vars.iter().position(|x| x == v).ok_or("Bilinmeyen değişken")?;
                    row[j] = c;
                }
            }
        }
        rows.push(row);
    }
    let aug = BigRationalMatrix::new(rows)?;
    let (r, rank_aug) = aug.rref()?;
    let coef = BigRationalMatrix::new(aug.data.iter().map(|row| row[..n].to_vec()).collect())?;
    let (_, rank) = coef.rref()?;
    if rank_aug > rank {
        return Ok("\\emptyset\\;\\text{(tutarsız sistem)}".into());
    }
    let mut pivots = Vec::new();
    let mut row = 0;
    for c in 0..n {
        if row < rank && !r.data[row][c].is_zero() {
            pivots.push((row, c));
            row += 1;
        }
    }
    let free: Vec<usize> = (0..n).filter(|c| !pivots.iter().any(|p| p.1 == *c)).collect();
    let mut parts = Vec::new();
    for (pr, pc) in &pivots {
        let mut text = big_latex(&r.data[*pr][n]);
        for &f in &free {
            let coef = -r.data[*pr][f].clone();
            if coef.is_zero() {
                continue;
            }
            let mag = if coef.num.is_negative() { -coef.clone() } else { coef.clone() };
            let mag_text = if mag == BigRational::from_int(BigInt::one()) { String::new() } else { big_latex(&mag) };
            let sign = if coef.num.is_negative() { "-" } else { "+" };
            text = if text == "0" {
                format!("{}{mag_text}{}", if sign == "-" { "-" } else { "" }, vars[f])
            } else {
                format!("{text} {sign} {mag_text}{}", vars[f])
            };
        }
        parts.push(format!("{} = {text}", vars[*pc]));
    }
    if !free.is_empty() {
        let names: Vec<&str> = free.iter().map(|f| vars[*f].as_str()).collect();
        parts.push(format!("{} \\in \\mathbb{{R}}\\;\\text{{(serbest)}}", names.join(", ")));
    }
    Ok(parts.join(",\\quad "))
}

/// Multi-start Newton for square nonlinear systems.
fn solve_newton(zeroed: &[Expr], vars: &[String]) -> Result<String, String> {
    let n = vars.len();
    if zeroed.len() != n {
        return Err(format!("Doğrusal olmayan sistem için denklem sayısı ({}) bilinmeyen sayısına ({n}) eşit olmalı", zeroed.len()));
    }
    let jac: Vec<Vec<Expr>> = zeroed
        .iter()
        .map(|f| vars.iter().map(|v| crate::differentiate(f, v).map(|d| simplify(&d))).collect::<Result<Vec<_>, _>>())
        .collect::<Result<_, _>>()?;
    let mut found: Vec<Vec<f64>> = Vec::new();
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut rand = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64 * 20.0 - 10.0
    };
    for _ in 0..200 {
        let mut x: Vec<f64> = (0..n).map(|_| rand()).collect();
        let mut ok = false;
        for _ in 0..60 {
            let env: HashMap<String, f64> = vars.iter().cloned().zip(x.iter().copied()).collect();
            let Ok(fx) = zeroed.iter().map(|f| eval(f, &env)).collect::<Result<Vec<_>, _>>() else { break };
            if fx.iter().all(|v| v.abs() < 1e-12) {
                ok = true;
                break;
            }
            let Ok(j) = jac
                .iter()
                .map(|row| row.iter().map(|d| eval(d, &env)).collect::<Result<Vec<_>, _>>())
                .collect::<Result<Vec<_>, _>>()
            else {
                break;
            };
            let Ok(m) = crate::linalg::Matrix::new(j) else { break };
            let neg: Vec<f64> = fx.iter().map(|v| -v).collect();
            let Ok(dx) = m.solve_linear_system(&neg) else { break };
            for (xi, d) in x.iter_mut().zip(&dx) {
                *xi += d;
            }
        }
        if ok && x.iter().all(|v| v.is_finite()) && !found.iter().any(|s| s.iter().zip(&x).all(|(a, b)| (a - b).abs() < 1e-7)) {
            found.push(x);
        }
    }
    if found.is_empty() {
        return Err("Sistemin çözümü bulunamadı".into());
    }
    found.sort_by(|a, b| a.iter().zip(b).map(|(p, q)| p.total_cmp(q)).find(|o| o.is_ne()).unwrap_or(std::cmp::Ordering::Equal));
    Ok(found
        .iter()
        .map(|s| {
            let vals: Vec<String> = s
                .iter()
                .map(|x| snap(*x, 1000).map_or_else(|| crate::complex::format_real_precise(*x), |r| rat_latex(&r)))
                .collect();
            format!("\\left({}\\right) \\approx \\left({}\\right)", vars.join(", "), vals.join(", "))
        })
        .collect::<Vec<_>>()
        .join(",\\quad "))
}

// ---------------------------------------------------------------------------------------
// Inequalities

fn poly_parts(e: &Expr, var: &str) -> Option<(UniPoly, UniPoly)> {
    let one = || UniPoly::from_coeffs(vec![Rational::from_int(1)]);
    if let Some(p) = UniPoly::from_expr(e, var) {
        return Some((p, one()));
    }
    match e {
        Expr::Div(a, b) => {
            let (pa, qa) = poly_parts(a, var)?;
            let (pb, qb) = poly_parts(b, var)?;
            Some((pa.mul(&qb)?, qa.mul(&pb)?))
        }
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let (pa, qa) = poly_parts(a, var)?;
            let (pb, qb) = poly_parts(b, var)?;
            let l = pa.mul(&qb)?;
            let r = pb.mul(&qa)?;
            let num = if matches!(e, Expr::Add(..)) { l.add(&r)? } else { l.sub(&r)? };
            Some((num, qa.mul(&qb)?))
        }
        Expr::Mul(a, b) => {
            let (pa, qa) = poly_parts(a, var)?;
            let (pb, qb) = poly_parts(b, var)?;
            Some((pa.mul(&pb)?, qa.mul(&qb)?))
        }
        Expr::Neg(a) => {
            let (p, q) = poly_parts(a, var)?;
            Some((UniPoly::from_coeffs(p.coeffs.iter().map(|c| -*c).collect()), q))
        }
        _ => None,
    }
}

fn abs_breakpoints(e: &Expr, var: &str, out: &mut Vec<Value>) {
    match e {
        Expr::Abs(inner) => {
            if let Some(p) = UniPoly::from_expr(inner, var) {
                out.extend(real_roots(&p));
            }
            abs_breakpoints(inner, var, out);
        }
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
            abs_breakpoints(a, var, out);
            abs_breakpoints(b, var, out);
        }
        Expr::Neg(a) | Expr::Call(_, a) => abs_breakpoints(a, var, out),
        _ => {}
    }
}

/// Solve `lhs op rhs` for rational functions and absolute values by a sign chart.
pub fn solve_inequality_chart(
    lhs: &Expr,
    op: CmpOp,
    rhs: &Expr,
    var: &str,
) -> Result<String, String> {
    inequality_chart(lhs, op, rhs, var, None)
}

/// Return the sign chart, optionally retaining its finite list of intervals for validation.
pub fn inequality_chart(
    lhs: &Expr,
    op: CmpOp,
    rhs: &Expr,
    var: &str,
    mut intervals: Option<&mut Vec<crate::sets::Interval>>,
) -> Result<String, String> {
    use crate::sets::Interval;
    let f = simplify(&Expr::Sub(Box::new(lhs.clone()), Box::new(rhs.clone())));
    let mut critical: Vec<Value> = Vec::new();
    let mut poles: Vec<f64> = Vec::new();
    // A square root changes domain at zeros of its radicand. The squared
    // equation supplies possible crossings only. Test the original inequality.
    if let (Expr::Call(name, u), v) = (lhs, rhs)
        && name == "sqrt"
        && let Some(a) = UniPoly::from_expr(u, var)
        && let Some(b) = UniPoly::from_expr(v, var)
        && let Some(diff) = b.mul(&b).and_then(|s| s.sub(&a))
        && a.degree() <= 2
        && diff.degree() <= 2
    {
        critical.extend(real_roots(&a));
        critical.extend(real_roots(&b));
        critical.extend(real_roots(&diff));
    } else if let Some((p, q)) = poly_parts(&f, var) {
        critical.extend(real_roots(&p));
        for r in real_roots(&q) {
            poles.push(r.v);
            critical.push(r);
        }
    } else {
        // Piecewise-polynomial (absolute values): breakpoints + roots on each piece.
        let mut bps = Vec::new();
        abs_breakpoints(&f, var, &mut bps);
        if bps.is_empty() {
            if intervals.is_some() {
                return Err("Küme koşulu için karar verilemedi".into());
            }
            return general_chart(&f, op, var);
        }
        critical.extend(bps.iter().cloned());
        for x in crate::cas::find_roots(&f, var, &HashMap::new()) {
            let v = snap(x, 1000).map_or(Value { v: x, latex: crate::complex::format_real_precise(x) }, Value::rational);
            critical.push(v);
        }
    }
    critical.sort_by(|a, b| a.v.total_cmp(&b.v));
    critical.dedup_by(|a, b| (a.v - b.v).abs() < 1e-10);
    let holds = |x: f64| -> bool {
        at(&f, var, x).is_some_and(|v| {
            if v.abs() < 1e-10 {
                return matches!(op, CmpOp::Le | CmpOp::Ge | CmpOp::Eq);
            }
            match op {
                CmpOp::Lt => v < 0.0,
                CmpOp::Le => v <= 0.0,
                CmpOp::Gt => v > 0.0,
                CmpOp::Ge => v >= 0.0,
                CmpOp::Eq => false,
                CmpOp::Ne => true,
            }
        })
    };
    // Sample each open interval and each critical point.
    let mut pieces: Vec<(f64, String, bool, f64, String, bool)> = Vec::new();
    let mut points: Vec<String> = Vec::new();
    let bounds: Vec<(f64, String)> = std::iter::once((f64::NEG_INFINITY, "-\\infty".to_string()))
        .chain(critical.iter().map(|c| (c.v, c.latex.clone())))
        .chain(std::iter::once((f64::INFINITY, "\\infty".to_string())))
        .collect();
    for w in bounds.windows(2) {
        let (lo, hi) = (w[0].0, w[1].0);
        let mid = match (lo.is_finite(), hi.is_finite()) {
            (true, true) => (lo + hi) / 2.0,
            (false, true) => hi - 1.0 - hi.abs(),
            (true, false) => lo + 1.0 + lo.abs(),
            (false, false) => 0.0,
        };
        if holds(mid) {
            pieces.push((lo, w[0].1.clone(), false, hi, w[1].1.clone(), false));
        }
    }
    for c in &critical {
        let is_pole = poles.iter().any(|p| (p - c.v).abs() < 1e-10);
        if is_pole || !holds(c.v) {
            continue;
        }
        // Close an adjacent interval end, or record an isolated point.
        let mut attached = false;
        for piece in pieces.iter_mut() {
            if (piece.3 - c.v).abs() < 1e-12 {
                piece.5 = true;
                attached = true;
            }
            if (piece.0 - c.v).abs() < 1e-12 {
                piece.2 = true;
                attached = true;
            }
        }
        if !attached {
            if let Some(out) = intervals.as_deref_mut() {
                out.push(Interval {
                    lo: c.v,
                    hi: c.v,
                    lo_closed: true,
                    hi_closed: true,
                });
            }
            points.push(c.latex.clone());
        }
    }
    // Merge intervals joined at a closed point.
    let mut merged: Vec<(f64, String, bool, f64, String, bool)> = Vec::new();
    for p in pieces {
        if let Some(last) = merged.last_mut()
            && (last.3 - p.0).abs() < 1e-12
            && (last.5 || p.2)
        {
            last.3 = p.3;
            last.4 = p.4;
            last.5 = p.5;
            continue;
        }
        merged.push(p);
    }
    if let Some(out) = intervals {
        out.extend(
            merged
                .iter()
                .map(|&(lo, _, lo_closed, hi, _, hi_closed)| Interval {
                    lo,
                    lo_closed,
                    hi,
                    hi_closed,
                }),
        );
    }
    let mut parts: Vec<String> = merged
        .iter()
        .map(|(lo, lo_t, lc, hi, hi_t, hc)| {
            if lo.is_infinite() && hi.is_infinite() {
                return "\\mathbb{R}".into();
            }
            format!(
                "{}{lo_t}, {hi_t}{}",
                if *lc && lo.is_finite() { "\\left[" } else { "\\left(" },
                if *hc && hi.is_finite() { "\\right]" } else { "\\right)" }
            )
        })
        .collect();
    if !points.is_empty() {
        parts.push(format!("\\left\\{{ {} \\right\\}}", points.join(",\\; ")));
    }
    Ok(if parts.is_empty() { format!("{var} \\in \\emptyset") } else { format!("{var} \\in {}", parts.join(" \\cup ")) })
}

// ============================================================================
// General inequalities: numeric sign scan + exact endpoints
// ============================================================================

const TRIG: [&str; 6] = ["sin", "cos", "tan", "cot", "sec", "csc"];

/// Slope of a linear argument `a·x + b` (rational `a`), checked numerically.
fn linear_slope(u: &Expr, var: &str) -> Option<Rational> {
    let (u0, u1) = (at(u, var, 0.0)?, at(u, var, 1.0)?);
    let a = u1 - u0;
    for x in [-2.3, 0.7, 3.9] {
        if (at(u, var, x)? - (u0 + a * x)).abs() > 1e-9 * (1.0 + u0.abs() + a.abs() * 4.0) {
            return None;
        }
    }
    snap(a, 24).filter(|r| r.num != 0)
}

/// Angular frequencies of every occurrence of `var`, when it appears only inside trig functions of
/// linear arguments (period `2π/f`; `tan`/`cot` count twice).
fn periodic_freqs(e: &Expr, var: &str, out: &mut Vec<Rational>) -> bool {
    match e {
        Expr::Var(v) => v != var,
        Expr::Num(_) | Expr::ExactInt(_) => true,
        Expr::Call(f, u) if TRIG.contains(&f.as_str()) => {
            if !contains(u, var) {
                return true;
            }
            let Some(a) = linear_slope(u, var) else { return false };
            let a = Rational { num: a.num.abs(), den: a.den };
            out.push(if matches!(f.as_str(), "tan" | "cot") { (Rational::from_int(2) * a).unwrap_or(a) } else { a });
            true
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Call(_, a) => periodic_freqs(a, var, out),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
            periodic_freqs(a, var, out) && periodic_freqs(b, var, out)
        }
        other => !contains(other, var),
    }
}

/// Exact roots listed in a solver result (`x_1 = …, x_2 = …`, `x \in \{…\}`).
fn parse_root_list(latex: &str) -> Vec<(f64, String)> {
    let mut out = Vec::new();
    let cleaned = latex.replace("\\left\\{", "").replace("\\right\\}", "");
    for piece in cleaned.split(",\\quad ").flat_map(|p| p.split(",\\; ")) {
        // Approximate-only roots (`x \approx …`) are not exact endpoints.
        let Some((_, rhs)) = piece.rsplit_once("= ") else { continue };
        let rhs = rhs.split("\\approx").next().unwrap_or(rhs).trim();
        if rhs.is_empty() || rhs.contains("\\mathbb") || rhs.contains("\\in ") || rhs.contains("\\emptyset") {
            continue;
        }
        if let Ok(e) = crate::mathlist_to_expr(&crate::parse_auto(rhs))
            && let Ok(v) = eval(&e, &HashMap::new())
            && v.is_finite()
        {
            out.push((v, rhs.to_string()));
        }
    }
    out
}

/// Zero-sets that bound the domain: arguments of logs and roots, denominators.
fn domain_args(e: &Expr, var: &str, out: &mut Vec<Expr>) {
    match e {
        Expr::Call(f, u) => {
            if matches!(f.as_str(), "ln" | "log" | "sqrt" | "log2" | "log10") && contains(u, var) {
                out.push((**u).clone());
            }
            domain_args(u, var, out);
        }
        Expr::Div(a, b) => {
            if contains(b, var) {
                out.push((**b).clone());
            }
            domain_args(a, var, out);
            domain_args(b, var, out);
        }
        Expr::Pow(a, b) => {
            if let Some(k) = at(b, var, 0.0)
                && !contains(b, var)
                && k.fract() != 0.0
                && contains(a, var)
            {
                out.push((**a).clone());
            }
            domain_args(a, var, out);
            domain_args(b, var, out);
        }
        Expr::Neg(a) | Expr::Abs(a) => domain_args(a, var, out),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => {
            domain_args(a, var, out);
            domain_args(b, var, out);
        }
        _ => {}
    }
}

fn exact_roots_of(g: &Expr, var: &str) -> Vec<(f64, String)> {
    let eq = Expr::Equation(Box::new(g.clone()), Box::new(Expr::Num(0.0)));
    crate::steps::solve_equation_families(&eq, var).map(|s| parse_root_list(&s.result_latex)).unwrap_or_default()
}

/// Sign-change and domain boundaries of `f` sampled on `xs`.
fn scan_boundaries(f: &Expr, var: &str, xs: &[f64]) -> Vec<f64> {
    let state = |x: f64| -> i8 {
        match eval(f, &HashMap::from([(var.to_string(), x)])).ok().filter(|v| !v.is_nan()) {
            None => 2,
            Some(v) if v.abs() < 1e-13 => 0,
            Some(v) if v > 0.0 => 1,
            Some(_) => -1,
        }
    };
    let mut out = Vec::new();
    let mut prev = (xs[0], state(xs[0]));
    if prev.1 == 0 {
        out.push(prev.0);
    }
    for &x in &xs[1..] {
        let s = state(x);
        if s == 0 {
            out.push(x);
        } else if s != prev.1 && prev.1 != 0 {
            let (mut lo, mut hi) = (prev.0, x);
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if state(mid) == prev.1 { lo = mid } else { hi = mid }
            }
            out.push(0.5 * (lo + hi));
        }
        prev = (x, s);
    }
    out
}

fn latex_of_point(v: f64, exact: &[(f64, String)], periodic: bool) -> String {
    if let Some((_, l)) = exact.iter().find(|(e, _)| (e - v).abs() < 1e-7 * (1.0 + v.abs())) {
        return l.clone();
    }
    if periodic && let Some(r) = snap(v / PI, 24) {
        return pi_latex(&r);
    }
    if let Some(r) = snap(v, 1000) {
        return rat_latex(&r);
    }
    crate::complex::format_real_precise((v * 1e10).round() / 1e10)
}

type Piece = (f64, String, bool, f64, String, bool);

/// Intervals of `[lo, hi]` (infinite ends allowed) where `holds`, split at `critical`.
fn assemble(critical: &[Value], lo: (f64, String), hi: (f64, String), holds: &dyn Fn(f64) -> bool, inside: &dyn Fn(f64) -> bool) -> (Vec<Piece>, Vec<Value>) {
    let bounds: Vec<(f64, String)> = std::iter::once(lo).chain(critical.iter().map(|c| (c.v, c.latex.clone()))).chain(std::iter::once(hi)).collect();
    let mut pieces: Vec<Piece> = Vec::new();
    for w in bounds.windows(2) {
        let (a, b) = (w[0].0, w[1].0);
        if b - a < 1e-12 {
            continue;
        }
        let mid = match (a.is_finite(), b.is_finite()) {
            (true, true) => 0.5 * (a + b),
            (false, true) => b - 1.0 - b.abs(),
            (true, false) => a + 1.0 + a.abs(),
            (false, false) => 0.0,
        };
        if inside(mid) {
            pieces.push((a, w[0].1.clone(), false, b, w[1].1.clone(), false));
        }
    }
    let mut points = Vec::new();
    for c in critical {
        if !holds(c.v) {
            continue;
        }
        let mut attached = false;
        for p in pieces.iter_mut() {
            if (p.3 - c.v).abs() < 1e-12 {
                p.5 = true;
                attached = true;
            }
            if (p.0 - c.v).abs() < 1e-12 {
                p.2 = true;
                attached = true;
            }
        }
        if !attached {
            points.push(c.clone());
        }
    }
    let mut merged: Vec<Piece> = Vec::new();
    for p in pieces {
        if let Some(last) = merged.last_mut()
            && (last.3 - p.0).abs() < 1e-12
            && (last.5 || p.2)
        {
            last.3 = p.3;
            last.4 = p.4;
            last.5 = p.5;
            continue;
        }
        merged.push(p);
    }
    (merged, points)
}

fn interval_latex(p: &Piece, shift: &dyn Fn(&str) -> String) -> String {
    let (lo, lo_t, lc, hi, hi_t, hc) = p;
    format!(
        "{}{}, {}{}",
        if *lc && lo.is_finite() { "\\left[" } else { "\\left(" },
        if lo.is_finite() { shift(lo_t) } else { lo_t.clone() },
        if hi.is_finite() { shift(hi_t) } else { hi_t.clone() },
        if *hc && hi.is_finite() { "\\right]" } else { "\\right)" }
    )
}

/// Any one-variable inequality: periodic ones as interval families, others by a sign scan whose
/// endpoints are matched with exact roots from the equation solver.
fn general_chart(f: &Expr, op: CmpOp, var: &str) -> Result<String, String> {
    // Infinite values keep their sign (2^x for large x); NaN/errors are outside the domain.
    let value = |x: f64| -> Option<f64> { eval(f, &HashMap::from([(var.to_string(), x)])).ok().filter(|v| !v.is_nan()) };
    let satisfies = |v: f64| match op {
        CmpOp::Lt => v < 0.0,
        CmpOp::Le => v <= 0.0,
        CmpOp::Gt => v > 0.0,
        CmpOp::Ge => v >= 0.0,
        CmpOp::Eq => v == 0.0,
        CmpOp::Ne => v != 0.0,
    };
    // At a critical point: a zero is included iff the inequality is non-strict, a pole never.
    let holds = |x: f64| -> bool {
        match value(x) {
            None => false,
            Some(v) if v.is_infinite() || v.abs() > 1e12 => false,
            Some(v) if v.abs() < 1e-9 => matches!(op, CmpOp::Le | CmpOp::Ge | CmpOp::Eq),
            Some(v) => satisfies(v),
        }
    };
    let holds = |x: f64| -> bool { if x.is_finite() { holds(x) } else { false } };
    let inside = |x: f64| -> bool { value(x).is_some_and(satisfies) };
    let mut freqs = Vec::new();
    let periodic = periodic_freqs(f, var, &mut freqs) && !freqs.is_empty();
    if periodic {
        let g = freqs.iter().skip(1).fold(freqs[0], |a, b| rational_gcd(a, *b));
        let t_pi = (Rational::from_int(2) / g).ok_or("Periyot hesaplanamadı")?;
        let t = t_pi.to_f64() * PI;
        let n = 20000;
        let xs: Vec<f64> = (0..=n).map(|i| t * i as f64 / n as f64).collect();
        let mut exact: Vec<(f64, String)> = Vec::new();
        if let Some(sol) = solve_by_kernel(f, var) {
            // Family offsets: drop the `k`-terms.
            for (v, l) in parse_root_list(&strip_k_terms(&sol)) {
                for j in -2..=2 {
                    let shifted = v + j as f64 * t;
                    let latex = if j == 0 { l.clone() } else { format!("{l} + {}", pi_latex(&(t_pi * Rational::from_int(j)).unwrap_or(t_pi))) };
                    exact.push((shifted, latex));
                }
            }
        }
        let mut crit: Vec<f64> = scan_boundaries(f, var, &xs);
        crit.extend(exact.iter().map(|(v, _)| *v).filter(|v| *v > 1e-12 && *v < t - 1e-12));
        crit.retain(|v| *v > 1e-12 && *v < t - 1e-12);
        crit.sort_by(f64::total_cmp);
        crit.dedup_by(|a, b| (*a - *b).abs() < 1e-8);
        let critical: Vec<Value> = crit.iter().map(|&v| Value { v, latex: latex_of_point(v, &exact, true) }).collect();
        let (mut pieces, points) = assemble(&critical, (0.0, "0".into()), (t, pi_latex(&t_pi)), &holds, &inside);
        if pieces.len() >= 2
            && pieces[0].0 == 0.0
            && pieces.last().is_some_and(|p| (p.3 - t).abs() < 1e-12)
            && (holds(0.0) || inside(0.0))
        {
            let last = pieces.pop().unwrap_or_default_piece();
            let lo = last.0 - t;
            pieces[0].0 = lo;
            pieces[0].1 = latex_of_point(lo, &[], true);
            pieces[0].2 = last.2;
        } else if pieces.len() == 1 && pieces[0].0 == 0.0 && (pieces[0].3 - t).abs() < 1e-12 && (holds(0.0) || inside(0.0)) && points.is_empty() {
            return Ok(format!("{var} \\in \\mathbb{{R}}"));
        }
        let period = kpi_latex(&t_pi, "k");
        let shift = |l: &str| if l == "0" { period.clone() } else { format!("{l} + {period}") };
        let mut parts: Vec<String> = pieces.iter().map(|p| interval_latex(p, &shift)).collect();
        if !points.is_empty() {
            parts.push(format!("\\left\\{{ {} \\right\\}}", points.iter().map(|p| shift(&p.latex)).collect::<Vec<_>>().join(",\\; ")));
        }
        if parts.is_empty() {
            return Ok(format!("{var} \\in \\emptyset"));
        }
        return Ok(format!("{var} \\in {},\\quad k \\in \\mathbb{{Z}}", parts.join(" \\cup ")));
    }
    // Non-periodic: sinh-spaced grid over ±700 (below exp overflow), fine near 0; exact roots
    // from the solver cover boundaries beyond it.
    let n = 24000;
    let span = 700f64.asinh();
    let xs: Vec<f64> = (0..=n).map(|i| (-span + 2.0 * span * i as f64 / n as f64).sinh()).collect();
    let mut exact = exact_roots_of(f, var);
    let mut args = Vec::new();
    domain_args(f, var, &mut args);
    for a in &args {
        exact.extend(exact_roots_of(a, var));
    }
    let mut crit = scan_boundaries(f, var, &xs);
    crit.extend(exact.iter().map(|(v, _)| *v));
    crit.sort_by(f64::total_cmp);
    crit.dedup_by(|a, b| (*a - *b).abs() < 1e-8 * (1.0 + a.abs()));
    if crit.is_empty() && !inside(0.0) && !inside(1.0) && !inside(-1.0) {
        return Ok(format!("{var} \\in \\emptyset"));
    }
    let critical: Vec<Value> = crit.iter().map(|&v| Value { v, latex: latex_of_point(v, &exact, false) }).collect();
    let (pieces, points) = assemble(&critical, (f64::NEG_INFINITY, "-\\infty".into()), (f64::INFINITY, "\\infty".into()), &holds, &inside);
    let mut parts: Vec<String> = pieces
        .iter()
        .map(|p| if p.0.is_infinite() && p.3.is_infinite() { "\\mathbb{R}".to_string() } else { interval_latex(p, &|l: &str| l.to_string()) })
        .collect();
    if !points.is_empty() {
        parts.push(format!("\\left\\{{ {} \\right\\}}", points.iter().map(|p| p.latex.clone()).collect::<Vec<_>>().join(",\\; ")));
    }
    Ok(if parts.is_empty() { format!("{var} \\in \\emptyset") } else { format!("{var} \\in {}", parts.join(" \\cup ")) })
}

trait PieceDefault {
    fn unwrap_or_default_piece(self) -> Piece;
}
impl PieceDefault for Option<Piece> {
    fn unwrap_or_default_piece(self) -> Piece {
        self.unwrap_or((0.0, String::new(), false, 0.0, String::new(), false))
    }
}

/// Remove `+ 2k\pi`, `+ \frac{k\pi}{2}` … terms of a general-solution string.
fn strip_k_terms(s: &str) -> String {
    let s = s.replace(",\\quad k\\in\\mathbb{Z}", "").replace(",\\quad k \\in \\mathbb{Z}", "");
    let mut out = Vec::new();
    for piece in s.split(",\\quad ") {
        let mut p = piece.to_string();
        for sign in [" + ", " - "] {
            while let Some(i) = p.find(sign) {
                let rest = &p[i + 3..];
                let end = rest.find([' ', ',']).unwrap_or(rest.len());
                if rest[..end].contains('k') {
                    p = format!("{}{}", &p[..i], &rest[end..]);
                } else {
                    break;
                }
            }
        }
        // A family that is only `x = k\pi`-type has offset 0.
        if let Some((lhs, rhs)) = p.split_once("= ")
            && rhs.contains('k')
        {
            p = format!("{lhs}= 0");
        }
        out.push(p);
    }
    out.join(",\\quad ")
}
