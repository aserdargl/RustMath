//! Antiderivatives of integrands with `|p|`, `sgn p`, `max`, `min` and `√(p²)`.
//!
//! The real zeros where a polynomial `p` changes sign split the line. Each piece is integrated
//! on its own and the constants are chosen so that the result is continuous.
use std::collections::HashMap;

use super::{contains_var_calc, substitute, symbolic_integrate_plain};
use crate::cas::{CmpOp, Condition, Expr, eval, simplify};
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::Rational;

const MAX_BREAKS: usize = 8;

fn b(e: Expr) -> Box<Expr> {
    Box::new(e)
}

/// Write `max`, `min` and `√(square)` with absolute values.
fn with_abs(e: &Expr, var: &str) -> Expr {
    let e = e.map_children(&mut |c| with_abs(c, var));
    match &e {
        Expr::CallMulti(f, args) if (f == "max" || f == "min") && args.len() >= 2 && contains_var_calc(&e, var) => {
            let join = |p: Expr, q: Expr| {
                let gap = Expr::Abs(b(Expr::Sub(b(p.clone()), b(q.clone()))));
                let sum = Expr::Add(b(p), b(q));
                let both = if f == "max" { Expr::Add(b(sum), b(gap)) } else { Expr::Sub(b(sum), b(gap)) };
                Expr::Div(b(both), b(Expr::Num(2.0)))
            };
            args.iter().cloned().reduce(join).unwrap_or(e)
        }
        Expr::Call(f, a) if f == "abs" => Expr::Abs(a.clone()),
        Expr::Call(f, p) if f == "sqrt" => square_root(p, var).unwrap_or(e),
        _ => e,
    }
}

fn square_root(p: &Expr, var: &str) -> Option<Expr> {
    let f = crate::algebra::factor_poly(&UniPoly::from_expr(p, var).filter(|p| p.degree() > 0)?)?;
    if f.content.num <= 0 || f.factors.iter().any(|(_, m)| m % 2 == 1) {
        return None;
    }
    let mut root = UniPoly::constant(Rational::from_int(1));
    for (g, m) in &f.factors {
        root = root.mul(&g.pow(m / 2)?)?;
    }
    let scale = simplify(&Expr::Call("sqrt".into(), b(rational_to_expr(f.content))));
    Some(Expr::Mul(b(scale), b(Expr::Abs(b(root.to_expr(var))))))
}

fn arguments(e: &Expr, var: &str, out: &mut Vec<Expr>) {
    let inner = match e {
        Expr::Abs(p) => Some(p),
        Expr::Call(f, p) if matches!(f.as_str(), "sign" | "sgn") => Some(p),
        _ => None,
    };
    if let Some(p) = inner
        && contains_var_calc(p, var)
        && !out.contains(p)
    {
        out.push((**p).clone());
    }
    e.map_children(&mut |c| {
        arguments(c, var, out);
        Expr::Num(0.0)
    });
}

/// Real zeros of odd multiplicity, exactly. `None` if one of them has no simple closed form.
fn sign_changes(p: &Expr, var: &str) -> Option<Vec<(Expr, f64)>> {
    let mut out = Vec::new();
    for (f, m) in crate::algebra::factor_poly(&UniPoly::from_expr(p, var)?)?.factors {
        if m % 2 == 0 {
            continue;
        }
        let real = crate::cas::find_roots(&f.to_expr(var), var, &HashMap::new());
        match f.degree() {
            1 => {
                let r = ((-f.coeffs[0]) / f.coeffs[1])?;
                out.push((rational_to_expr(r), r.to_f64()));
            }
            2 if !real.is_empty() => {
                let [c, h, a] = [0, 1, 2].map(|i| f.coeffs[i]);
                let disc = ((h * h)? - (Rational::from_int(4) * (a * c)?)?)?;
                if disc.num <= 0 {
                    continue;
                }
                let two_a = (Rational::from_int(2) * a)?;
                let middle = rational_to_expr(((-h) / two_a)?);
                let half = simplify(&Expr::Div(
                    b(Expr::Call("sqrt".into(), b(rational_to_expr(disc)))),
                    b(rational_to_expr(two_a.abs()?)),
                ));
                for r in [Expr::Sub(b(middle.clone()), b(half.clone())), Expr::Add(b(middle), b(half))] {
                    let r = simplify(&r);
                    let v = eval(&r, &HashMap::new()).ok()?;
                    out.push((r, v));
                }
            }
            _ if real.is_empty() => {}
            _ => return None,
        }
    }
    Some(out)
}

/// A constant built from rationals and one square root, as `p + q√d`.
fn surd_value(e: &Expr) -> Option<Expr> {
    type S = (Rational, Rational);
    fn walk(e: &Expr, d: &mut i128) -> Option<S> {
        let zero = Rational::from_int(0);
        if let Some(v) = crate::rational::eval_exact_rational(e, &HashMap::new()) {
            return Some((v, zero));
        }
        let times = |a: S, c: S, d: i128| Some((((a.0 * c.0)? + ((a.1 * c.1)? * Rational::from_int(d))?)?, ((a.0 * c.1)? + (a.1 * c.0)?)?));
        match e {
            Expr::Neg(a) => walk(a, d).map(|a| (-a.0, -a.1)),
            Expr::Add(a, c) => {
                let (a, c) = (walk(a, d)?, walk(c, d)?);
                Some(((a.0 + c.0)?, (a.1 + c.1)?))
            }
            Expr::Sub(a, c) => {
                let (a, c) = (walk(a, d)?, walk(c, d)?);
                Some(((a.0 - c.0)?, (a.1 - c.1)?))
            }
            Expr::Mul(a, c) => {
                let (a, c) = (walk(a, d)?, walk(c, d)?);
                times(a, c, *d)
            }
            Expr::Div(a, c) => {
                let (a, c) = (walk(a, d)?, walk(c, d)?);
                if !c.1.is_zero() {
                    return None;
                }
                Some(((a.0 / c.0)?, (a.1 / c.0)?))
            }
            Expr::Pow(a, k) => {
                let a = walk(a, d)?;
                let k = crate::rational::eval_exact_rational(k, &HashMap::new()).filter(|k| k.den == 1 && (0..=12).contains(&k.num))?;
                (0..k.num).try_fold((Rational::from_int(1), zero), |acc, _| times(acc, a, *d))
            }
            Expr::Call(f, a) if f == "sqrt" => {
                let r = crate::rational::eval_exact_rational(a, &HashMap::new()).filter(|r| r.den == 1 && r.num > 0)?;
                if *d == 0 {
                    *d = r.num;
                }
                (*d == r.num).then_some((zero, Rational::from_int(1)))
            }
            _ => None,
        }
    }
    let mut d = 0;
    let (p, q) = walk(e, &mut d)?;
    let root = Expr::Mul(b(rational_to_expr(q)), b(Expr::Call("sqrt".into(), b(Expr::Num(d as f64)))));
    Some(simplify(&if q.is_zero() { rational_to_expr(p) } else { Expr::Add(b(rational_to_expr(p)), b(root)) }))
}

/// `e` with every `|p|` and `sgn p` replaced by its form at the sample point.
fn on_piece(e: &Expr, var: &str, at: f64) -> Option<Expr> {
    let env = HashMap::from([(var.to_string(), at)]);
    let sign = |p: &Expr| eval(p, &env).ok().map(f64::signum);
    Some(match e {
        Expr::Abs(p) if contains_var_calc(p, var) => {
            let inner = on_piece(p, var, at)?;
            if sign(p)? > 0.0 { inner } else { Expr::Neg(b(inner)) }
        }
        Expr::Call(f, p) if matches!(f.as_str(), "sign" | "sgn") && contains_var_calc(p, var) => Expr::Num(sign(p)?),
        Expr::Call(f, p) if f == "frac" && contains_var_calc(p, var) => {
            let floor = eval(p, &env).ok()?.floor();
            Expr::Sub(b(on_piece(p, var, at)?), b(Expr::Num(floor)))
        }
        Expr::Call(f, p) if matches!(f.as_str(), "floor" | "ceil" | "trunc" | "round") && contains_var_calc(p, var) => {
            Expr::Num(eval(e, &env).ok()?)
        }
        _ => {
            let mut ok = true;
            let out = e.map_children(&mut |c| {
                on_piece(c, var, at).unwrap_or_else(|| {
                    ok = false;
                    c.clone()
                })
            });
            return ok.then_some(out);
        }
    })
}

/// Points in `(lo, hi)` where the integrand changes its formula, for definite integrals.
pub(super) fn break_points(e: &Expr, var: &str, lo: f64, hi: f64) -> Vec<f64> {
    fn steps(e: &Expr, var: &str, lo: f64, hi: f64, out: &mut Vec<f64>) {
        if let Expr::Call(f, u) = e
            && matches!(f.as_str(), "floor" | "ceil" | "frac" | "trunc" | "round")
            && contains_var_calc(u, var)
        {
            let shift = if f == "round" { 0.5 } else { 0.0 };
            let at = |x: f64| eval(u, &HashMap::from([(var.to_string(), x)])).ok();
            // Crossings of the integers by a continuous argument, located by bisection.
            const CELLS: i32 = 4096;
            let x = |k: i32| lo + (hi - lo) * f64::from(k) / f64::from(CELLS);
            for k in 0..CELLS {
                let (Some(p), Some(q)) = (at(x(k)), at(x(k + 1))) else { continue };
                let (p, q) = (p - shift, q - shift);
                let (low, high) = (p.min(q).ceil(), p.max(q).floor());
                if high < low || high - low > 64.0 {
                    continue;
                }
                let mut level = low;
                while level <= high {
                    let (mut a, mut c) = (x(k), x(k + 1));
                    let rising = q > p;
                    for _ in 0..60 {
                        let m = 0.5 * (a + c);
                        match at(m) {
                            Some(v) if (v - shift < level) == rising => a = m,
                            _ => c = m,
                        }
                    }
                    let nearest = (c * 5040.0).round() / 5040.0;
                    out.push(if (nearest - c).abs() < 1e-13 * c.abs().max(1.0) { nearest } else { c });
                    level += 1.0;
                }
            }
        }
        e.map_children(&mut |c| {
            steps(c, var, lo, hi, out);
            Expr::Num(0.0)
        });
    }
    let e = with_abs(e, var);
    let mut inner = Vec::new();
    arguments(&e, var, &mut inner);
    let mut out: Vec<f64> = inner.iter().flat_map(|p| crate::cas::find_roots(p, var, &HashMap::new())).collect();
    steps(&e, var, lo, hi, &mut out);
    out.retain(|x| *x > lo && *x < hi);
    out.sort_by(f64::total_cmp);
    out.dedup_by(|p, q| (*p - *q).abs() < 1e-12 * (1.0 + q.abs()));
    if out.len() > 2000 { Vec::new() } else { out }
}

/// The formula on every piece between the sign changes of `|p|`, `max`, … over the whole line.
pub(crate) struct FormulaPieces {
    pub breaks: Vec<(Expr, f64)>,
    pub formulas: Vec<Expr>,
}

pub(crate) fn formula_pieces(e: &Expr, var: &str) -> Option<FormulaPieces> {
    let e = with_abs(e, var);
    let mut inner = Vec::new();
    arguments(&e, var, &mut inner);
    if inner.is_empty() {
        return None;
    }
    let mut breaks = Vec::new();
    for p in &inner {
        breaks.extend(sign_changes(p, var)?);
    }
    breaks.sort_by(|p, q| p.1.total_cmp(&q.1));
    breaks.dedup_by(|p, q| (p.1 - q.1).abs() < 1e-12);
    if breaks.len() > MAX_BREAKS {
        return None;
    }
    let inside = |k: usize| match (k.checked_sub(1).map(|i| breaks[i].1), breaks.get(k).map(|r| r.1)) {
        (None, None) => 0.37,
        (None, Some(r)) => r - 0.73,
        (Some(l), None) => l + 0.73,
        (Some(l), Some(r)) => 0.5 * (l + r),
    };
    let formulas = (0..=breaks.len()).map(|k| Some(simplify(&on_piece(&e, var, inside(k))?))).collect::<Option<_>>()?;
    Some(FormulaPieces { breaks, formulas })
}

/// The integrand grows without bound at an inner break. The rounded break would then cost half
/// of the digits (`arcsin(x/√2)` at `√2`), so the singularity code has to handle the interval.
pub(super) fn singular_break(pieces: &[(f64, f64, Expr)], var: &str) -> bool {
    let grows = |f: &Expr, end: f64, side: f64| {
        let at = |h: f64| {
            let x = end + side * h * end.abs().max(1.0);
            eval(f, &HashMap::from([(var.to_string(), x)])).map_or(f64::INFINITY, f64::abs)
        };
        at(1e-12) > 5.0 * at(1e-6) && at(1e-12) > 1.0
    };
    pieces.windows(2).any(|w| grows(&w[0].2, w[0].1, -1.0) || grows(&w[1].2, w[1].0, 1.0))
}

/// Pieces `(lo, hi, formula)` of an integrand that changes its formula inside `(lo, hi)`.
pub(super) fn split(e: &Expr, var: &str, lo: f64, hi: f64) -> Option<Vec<(f64, f64, Expr)>> {
    let smooth = with_abs(e, var);
    let mut inner = Vec::new();
    arguments(&smooth, var, &mut inner);
    let mut ends = vec![lo];
    ends.extend(break_points(e, var, lo, hi));
    ends.push(hi);
    if inner.is_empty() && ends.len() == 2 {
        return None;
    }
    ends.windows(2)
        .map(|w| {
            let at = match (w[0].is_finite(), w[1].is_finite()) {
                (true, true) => w[0].midpoint(w[1]),
                (true, false) => w[0] + 1.0,
                (false, true) => w[1] - 1.0,
                _ => 0.5,
            };
            Some((w[0], w[1], simplify(&on_piece(&smooth, var, at)?)))
        })
        .collect()
}

pub(super) fn integrate(e: &Expr, var: &str) -> Option<Expr> {
    let FormulaPieces { breaks, formulas } = formula_pieces(e, var)?;
    let mut pieces: Vec<Expr> = Vec::new();
    for (k, formula) in formulas.iter().enumerate() {
        let f = symbolic_integrate_plain(formula, var).ok()?;
        let f = match k.checked_sub(1) {
            None => f,
            Some(i) => {
                let r = &breaks[i].0;
                let jump = simplify(&Expr::Sub(b(substitute(&pieces[i], var, r)), b(substitute(&f, var, r))));
                eval(&jump, &HashMap::new()).ok()?;
                simplify(&Expr::Add(b(f), b(surd_value(&jump).unwrap_or_else(|| crate::tidy::tidy(&jump)))))
            }
        };
        pieces.push(f);
    }
    let last = pieces.pop()?;
    if pieces.is_empty() {
        return Some(last);
    }
    let mut branches: Vec<(Expr, Condition)> = pieces
        .into_iter()
        .zip(&breaks)
        .map(|(f, (r, _))| (f, Condition::Compare(b(Expr::Var(var.into())), CmpOp::Lt, b(r.clone()))))
        .collect();
    branches.push((last, Condition::Always));
    Some(Expr::Piecewise(branches))
}
