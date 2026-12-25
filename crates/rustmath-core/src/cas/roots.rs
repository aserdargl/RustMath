//! Real roots of polynomials and general one-variable expressions.
use std::collections::HashMap;

use super::{Expr, eval, simplify};
use crate::poly::UniPoly;

/// Find real roots of `expr == 0` for `var`.
///
/// Polynomials are solved over the whole real line. Other expressions are searched on
/// `[-100, 100]`, plus whatever Newton iterations started near the origin reach beyond it.
/// The search grid follows the fastest sine or cosine; see [`search_note`] for its limits.
pub fn find_roots(expr: &Expr, var: &str, base_vars: &HashMap<String, f64>) -> Vec<f64> {
    let target = match expr {
        Expr::Equation(lhs, rhs) => Expr::Sub(lhs.clone(), rhs.clone()),
        other => other.clone(),
    };
    let constants: Vec<(&str, Expr)> = base_vars
        .iter()
        .filter(|(name, _)| *name != var)
        .map(|(name, value)| (name.as_str(), Expr::Num(*value)))
        .collect();
    let bindings: Vec<_> = constants.iter().map(|(name, value)| (*name, value)).collect();
    let substituted = crate::calculus::substitute_many(&target, &bindings);
    let original = UniPoly::from_expr(&substituted, var);
    let simplified = original.is_none();
    if let Some(poly) = original.or_else(|| UniPoly::from_expr(&simplify(&substituted), var))
        && poly.degree() >= 1
        && let Some(mut roots) = polynomial_real_roots(&poly)
    {
        // Simplifying a quotient or radical can remove a domain restriction.
        if simplified {
            let mut env = base_vars.clone();
            roots.retain(|&x| {
                env.insert(var.to_owned(), x);
                let (l, r) = match &target {
                    Expr::Sub(l, r) => (eval(l, &env), eval(r, &env)),
                    _ => (eval(&target, &env), Ok(0.)),
                };
                matches!((l,r), (Ok(y),Ok(z)) if y.is_finite() && z.is_finite()
                    && (y-z).abs() <= 1e-9 * (1. + y.abs().max(z.abs())))
            });
        }
        return roots;
    }

    let mut env = base_vars.clone();
    env.entry(var.to_owned()).or_default();
    let mut f = |x: f64| -> Option<f64> {
        *env.get_mut(var)? = x;
        eval(&target, &env).ok()
    };
    let mut roots = Vec::new();

    const STEP: f64 = 0.5;
    let cells = i32::try_from(grid_refinement(&substituted, var).0).unwrap_or(1);
    let grid: Vec<(f64, Option<f64>)> = (-200 * cells..=200 * cells)
        .map(|k| {
            let x = f64::from(k) * STEP / f64::from(cells);
            (x, f(x))
        })
        .collect();
    for (i, &(x, y)) in grid.iter().enumerate() {
        if y == Some(0.0) {
            if isolated_zero(&mut f, x) {
                push_root(&mut roots, x);
            }
            continue;
        }
        let Some(y) = y else { continue };
        let Some(&(next_x, Some(next_y))) = grid.get(i + 1) else { continue };
        if next_y != 0.0 && y.is_sign_negative() != next_y.is_sign_negative() {
            if let Some(root) = crossing(&mut f, x, next_x) {
                push_root(&mut roots, root);
            }
            continue;
        }
        // Same sign on three points with the smallest value in the middle: the curve may
        // touch zero there, or cross it twice between two grid points.
        if i > 0
            && let (previous_x, Some(previous_y)) = grid[i - 1]
            && previous_y != 0.0 && previous_y.is_sign_negative() == y.is_sign_negative()
            && next_y != 0.0
            && y.abs() <= previous_y.abs()
            && y.abs() <= next_y.abs()
        {
            for root in near_minimum(&mut f, previous_x, next_x) {
                push_root(&mut roots, root);
            }
        }
    }

    // Newton iterations reach roots outside the grid and pairs hidden inside one cell.
    let derivative = super::differentiate(&target, var).ok();
    let mut slope_env = base_vars.clone();
    slope_env.entry(var.to_owned()).or_default();
    for k in -25..=25 {
        let mut x = f64::from(k) * STEP;
        for _ in 0..45 {
            let Some(fx) = f(x) else { break };
            if fx == 0.0 {
                break;
            }
            let slope = match &derivative {
                Some(d) => {
                    slope_env.insert(var.to_owned(), x);
                    eval(d, &slope_env).ok()
                }
                None => match (f(x + 1e-6), f(x - 1e-6)) {
                    (Some(right), Some(left)) => Some((right - left) / 2e-6),
                    _ => None,
                },
            };
            let Some(slope) = slope.filter(|s| *s != 0.0) else { break };
            let next = x - fx / slope;
            if !next.is_finite() || next.abs() > 1e6 {
                break;
            }
            let done = (next - x).abs() <= 1e-10 * (1.0 + x.abs());
            x = next;
            if done {
                break;
            }
        }
        // A small value alone proves nothing: `exp(x)` is tiny far to the left without a root.
        for root in confirm(&mut f, x) {
            push_root(&mut roots, root);
        }
    }
    // Newton lands on an arbitrary few of the infinitely many roots an oscillating equation can
    // have outside the interval, so only the searched part is reported.
    if grid_refinement(&substituted, var).2 {
        roots.retain(|r| r.abs() <= 100.0);
    }
    roots.sort_by(f64::total_cmp);
    // A rounded extremum, e.g. sin(x) = 1, can have a short plateau of
    // identical zeros. Collapse that plateau only, preserving close crossings
    // with a nonzero residual between them.
    roots.dedup_by(|x, y| {
        (*x - *y).abs() <= 1e-6 * (1. + x.abs())
            && f(*x) == Some(0.)
            && f(*y) == Some(0.)
            && [0.25, 0.5, 0.75].iter().all(|t| f(*x + t * (*y - *x)) == Some(0.))
    });
    roots
}

/// Grid cells are never split further than this.
const MAX_REFINEMENT: u32 = 256;

/// Number of parts of each half-unit cell that gives the oscillating terms of `e` at least
/// eight samples per period on `[-100, 100]`, whether the limit was reached, and whether `e`
/// oscillates at all.
fn grid_refinement(e: &Expr, var: &str) -> (u32, bool, bool) {
    fn phases(e: &Expr, var: &str, out: &mut Vec<Expr>) {
        if let Expr::Call(f, a) = e
            && matches!(f.as_str(), "sin" | "cos" | "tan" | "cot" | "sec" | "csc")
            && !out.contains(a)
        {
            let mut names = std::collections::BTreeSet::new();
            super::collect_vars(a, &mut names);
            if names.contains(var) {
                out.push(a.as_ref().clone());
            }
        }
        e.map_children(&mut |child| {
            phases(child, var, out);
            Expr::Num(0.0)
        });
    }
    let mut args = Vec::new();
    phases(e, var, &mut args);
    let rates: Vec<Option<Expr>> = args.iter().map(|a| super::differentiate(a, var).ok()).collect();
    let mut fastest = 0.0_f64;
    for k in -200..=200 {
        let env = HashMap::from([(var.to_owned(), f64::from(k) * 0.5)]);
        // Products of oscillations contain the sum of their frequencies.
        let rate: f64 = rates
            .iter()
            .flatten()
            .filter_map(|d| eval(d, &env).ok())
            .filter(|v| v.is_finite())
            .map(f64::abs)
            .sum();
        fastest = fastest.max(rate);
    }
    let parts = (0.5 * fastest * 8.0 / std::f64::consts::TAU).ceil().max(1.0);
    let capped = rates.iter().any(Option::is_none) || args.iter().any(|a| unbounded_phase(a, var)) || parts > f64::from(MAX_REFINEMENT);
    (parts.min(f64::from(MAX_REFINEMENT)) as u32, capped, !args.is_empty())
}

/// The phase grows without bound next to a point of the grid where it is undefined, as in
/// `sin(1/x)`; the roots then accumulate there.
fn unbounded_phase(arg: &Expr, var: &str) -> bool {
    let at = |x: f64| eval(arg, &HashMap::from([(var.to_owned(), x)])).ok().filter(|v| v.is_finite());
    (-200..=200).any(|k| {
        let x = f64::from(k) * 0.5;
        at(x).is_none()
            && [1.0, -1.0].iter().any(|side| {
                matches!((at(x + side * 1e-3), at(x + side * 1e-6)), (Some(far), Some(near)) if near.abs() > 5.0 * far.abs() && near.abs() > 10.0)
            })
    })
}

/// What a list from [`find_roots`] leaves open for an oscillating equation, which can have
/// roots outside the searched interval. `None` for polynomials and non-oscillating equations.
pub(crate) fn search_note(expr: &Expr, var: &str) -> Option<&'static str> {
    let (_, capped, oscillates) = grid_refinement(expr, var);
    match (oscillates, capped) {
        (false, _) => None,
        (true, false) => Some("yalnızca [-100, 100] aralığı tarandı"),
        (true, true) => Some("yalnızca [-100, 100] aralığı tarandı; hızlı salınım nedeniyle kök eksik olabilir"),
    }
}

type Function<'a> = dyn FnMut(f64) -> Option<f64> + 'a;

fn push_root(roots: &mut Vec<f64>, x: f64) {
    let same = |r: &f64| (r - x).abs() <= 64. * f64::EPSILON * (1.0 + x.abs());
    if !roots.iter().any(same) {
        roots.push(x);
    }
}

fn reach(x: f64) -> f64 {
    1e-4 * (1.0 + x.abs())
}

/// Exactly zero at `x`, but not part of a flat or underflowed stretch.
fn isolated_zero(f: &mut Function, x: f64) -> bool {
    let h = reach(x);
    let (left, right) = (f(x - h), f(x + h));
    left != Some(0.0) && right != Some(0.0) && (left.is_some() || right.is_some())
}

/// A sign change is a root only if the value shrinks there; at a pole it grows.
fn crossing(f: &mut Function, a: f64, b: f64) -> Option<f64> {
    let scale = f(a)?.abs().max(f(b)?.abs());
    let root = super::brent_root(&mut |x| f(x), a, b, 1e-14, 200)?;
    (f(root)?.abs() <= 1e-6 * scale).then_some(root)
}

fn confirm(f: &mut Function, x: f64) -> Vec<f64> {
    if f(x) == Some(0.0) {
        return if isolated_zero(f, x) { vec![x] } else { Vec::new() };
    }
    let h = reach(x);
    match (f(x - h), f(x + h)) {
        (Some(left), Some(right)) if left != 0. && right != 0. && left.is_sign_negative() != right.is_sign_negative() => {
            crossing(f, x - h, x + h).into_iter().collect()
        }
        (Some(left), Some(right)) if left != 0.0 && right != 0.0 => near_minimum(f, x - h, x + h),
        _ => Vec::new(),
    }
}

/// Minimize `|f|` on an interval whose ends share a sign. Returns a touching root, or both
/// crossings when the curve dips through zero in between.
fn near_minimum(f: &mut Function, a: f64, b: f64) -> Vec<f64> {
    const RATIO: f64 = 0.618_033_988_749_894_9;
    let (Some(fa), Some(fb)) = (f(a), f(b)) else { return Vec::new() };
    let sign = fa.signum();
    let (mut lo, mut hi) = (a, b);
    let mut best = (0.5 * (a + b), f64::INFINITY);
    for _ in 0..70 {
        let (x1, x2) = (hi - RATIO * (hi - lo), lo + RATIO * (hi - lo));
        let (Some(y1), Some(y2)) = (f(x1), f(x2)) else { return Vec::new() };
        let (y1, y2) = (y1 * sign, y2 * sign);
        for (x, y) in [(x1, y1), (x2, y2)] {
            if y < 0.0 {
                return [crossing(f, a, x), crossing(f, x, b)].into_iter().flatten().collect();
            }
            if y < best.1 {
                best = (x, y);
            }
        }
        if y1 < y2 { hi = x2 } else { lo = x1 }
    }
    if best.1 <= 1e-10 * fa.abs().min(fb.abs()) { vec![best.0] } else { Vec::new() }
}

/// All distinct real roots, or `None` when the coefficients leave the range of `f64`.
fn polynomial_real_roots(poly: &UniPoly) -> Option<Vec<f64>> {
    // Repeated factors make roots ill-conditioned, so divide them out exactly when possible.
    let reduced = poly
        .derivative()
        .and_then(|d| poly.gcd(&d))
        .filter(|g| g.degree() > 0)
        .and_then(|g| poly.div_rem(&g))
        .map(|(quotient, _)| quotient);
    let source = reduced.as_ref().unwrap_or(poly);
    if let Some(pair) = source.quadratic_roots() {
        let mut xs: Vec<_> = pair.into_iter().filter(|z| z.im == 0.).map(|z| z.re).collect();
        xs.dedup();
        return Some(xs);
    }
    let zeros = source.coeffs.iter().take_while(|c| c.is_zero()).count();
    let coeffs: Vec<f64> = source.coeffs[zeros..].iter().map(|c| c.to_f64()).collect();
    if coeffs.iter().any(|c| !c.is_finite()) || coeffs.last().is_none_or(|c| *c == 0.0) {
        return None;
    }
    let mut roots = isolate(&coeffs, true)?;
    if zeros > 0 {
        roots.push(0.0);
    }
    for root in &mut roots {
        let whole = root.round();
        if *root != whole
            && (*root - whole).abs() < 1e-9
            && whole.abs() < 1e15
            && source
                .eval_rational(crate::Rational::from_int(whole as i128))
                .is_some_and(|v| v.is_zero())
        {
            *root = whole;
        }
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup();
    Some(roots)
}

/// Between neighbouring critical points a polynomial is monotone and has at most one root.
fn isolate(coeffs: &[f64], touching: bool) -> Option<Vec<f64>> {
    let degree = coeffs.len() - 1;
    match degree {
        0 => return Some(Vec::new()),
        1 => return Some(vec![-coeffs[0] / coeffs[1]]),
        _ => {}
    }
    let value = |x: f64| coeffs.iter().rev().fold(0.0, |acc, c| acc * x + c);
    let noise = |x: f64| {
        let size = coeffs.iter().rev().fold(0.0, |acc, c| acc * x.abs() + c.abs());
        16.0 * degree as f64 * f64::EPSILON * size
    };
    // Fujiwara's bound encloses every root.
    let lead = coeffs[degree].abs();
    let bound = 2.0
        * (0..degree)
            .map(|i| (coeffs[i].abs() / lead).powf(1.0 / (degree - i) as f64))
            .fold(0.0, f64::max)
        * (1.0 + 1e-9);
    if !bound.is_finite() {
        return None;
    }
    let slope: Vec<f64> = coeffs.iter().enumerate().skip(1).map(|(i, c)| c * i as f64).collect();
    let mut points = vec![-bound];
    points.extend(isolate(&slope, false)?.into_iter().filter(|x| x.abs() < bound));
    points.push(bound);

    let mut roots = Vec::new();
    let last = points.len() - 1;
    let values: Vec<f64> = points
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            let y = value(x);
            // At a critical point a value within rounding error is a repeated root.
            if touching && i > 0 && i < last && y.abs() <= noise(x) { 0.0 } else { y }
        })
        .collect();
    if values.iter().any(|v| v.is_nan()) {
        return None;
    }
    for i in 0..=last {
        if values[i] == 0.0 {
            roots.push(points[i]);
        }
        if i == last || values[i] == 0.0 || values[i + 1] == 0.0 || (values[i] > 0.0) == (values[i + 1] > 0.0) {
            continue;
        }
        let (mut lo, mut hi) = (points[i], points[i + 1]);
        loop {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            let y = value(mid);
            if y == 0.0 {
                (lo, hi) = (mid, mid);
            } else if (y > 0.0) == (values[i] > 0.0) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        roots.push(if value(lo).abs() <= value(hi).abs() { lo } else { hi });
    }
    Some(roots)
}
