//! Inspect the original integrand before any endpoint subtraction or sampling.
//! An unknown denominator is not a certificate of continuity.
use super::*;
use crate::Rational as Q;
use crate::poly::UniPoly;
use Expr::*;

const UNKNOWN: &str = "İntegralin yakınsaklığı hakkında karar verilemedi";
const ONE: Q = Q { num: 1, den: 1 };
const ZERO: Q = Q { num: 0, den: 1 };

fn exponent(e: &Expr) -> Option<(&Expr, Q)> {
    match e {
        Pow(a, b) => Some((a, crate::eval_exact_rational(b, &HashMap::new())?)),
        Call(f, a) if f == "sqrt" => Some((a, Q::new(1, 2)?)),
        Call(f, a) if f == "cbrt" => Some((a, Q::new(1, 3)?)),
        _ => None,
    }
}

// A root is identified by its irreducible polynomial, so common zeros
// in different factors cancel by exact multiplicities, never by proximity.
#[derive(Clone)]
struct Root {
    at: f64,
    factor: UniPoly,
}

fn zeros(e: &Expr, x: &str, out: &mut Vec<Root>) -> Option<()> {
    match e {
        Neg(a) | Abs(a) => return zeros(a, x, out),
        Call(f, a) if f == "abs" => return zeros(a, x, out),
        Call(f, _) if f == "exp" => return Some(()),
        Pow(a, _) if matches!(&**a,Var(v) if v=="e") => return Some(()),
        Add(a, b)
            if exponent(a)
                .zip(exponent(b))
                .is_some_and(|((u, k), (v, j))| {
                    u == v && k > ZERO && j > ZERO && (k.den % 2 == 0 || j.den % 2 == 0)
                }) =>
        {
            return zeros(a, x, out);
        }
        Mul(a, b) => {
            zeros(a, x, out)?;
            return zeros(b, x, out);
        }
        Div(a, _) => return zeros(a, x, out),
        Sub(a, b) if **b == Num(1.) => match &**a {
            Pow(c, u) if matches!(&**c, Var(v) if v=="e") => return zeros(u, x, out),
            Call(f, u) if f == "exp" => return zeros(u, x, out),
            _ => {}
        },
        _ => {}
    }
    if let Some((base, _)) = exponent(e) {
        return zeros(base, x, out);
    }
    let mut p = UniPoly::from_expr(e, x)?;
    if p.is_zero() {
        return None;
    }
    if p.degree() > 1 {
        p = p.div_rem(&p.gcd(&p.derivative()?)?)?.0;
        for r in p.rational_roots() {
            let factor = UniPoly::from_coeffs(vec![-r, ONE]);
            p = p.div_rem(&factor)?.0;
            out.push(Root {
                at: r.to_f64(),
                factor,
            });
        }
    }
    match p.degree() {
        0 => {}
        1 => out.push(Root {
            at: (-p.coeffs[0] / p.coeffs[1])?.to_f64(),
            factor: p,
        }),
        2 => {
            let (c, b, a) = (p.coeffs[0], p.coeffs[1], p.coeffs[2]);
            let d = ((b * b)? - ((Q::from_int(4) * a)? * c)?)?;
            if d > ZERO {
                let q = -0.5 * (b.to_f64() + d.to_f64().sqrt().copysign(b.to_f64()));
                for at in [q / a.to_f64(), c.to_f64() / q] {
                    out.push(Root {
                        at,
                        factor: p.clone(),
                    });
                }
            }
        }
        _ if p.coeffs.iter().enumerate().all(|(i, c)| {
            c.is_zero() || i % 2 == 0 && c.signum() == p.leading_coeff().signum()
        }) => {}
        _ => return None,
    }
    Some(())
}

// For polynomial radicands, sign is constant between consecutive roots.
// A negative branch is a domain problem, not evidence of divergence.
fn real_power(base: &Expr, x: &str, lo: f64, hi: f64) -> Option<()> {
    if matches!(base, Abs(_)) || matches!(base,Call(f,_) if f=="abs" || f=="exp") {
        return Some(());
    }
    if !contains_var_calc(base, x) {
        return eval(base, &HashMap::new())
            .ok()
            .filter(|v| v.is_finite() && *v >= 0.)
            .map(|_| ());
    }
    if ranges(base, x, lo, hi, &|r| r.lo >= -1e-12 * (1. + r.hi.abs())) {
        return Some(());
    }
    let p = UniPoly::from_expr(base, x)?;
    if p.is_zero() {
        return Some(());
    }
    let mut roots = Vec::new();
    zeros(base, x, &mut roots)?;
    let mut cuts = vec![lo, hi];
    cuts.extend(roots.iter().map(|r| r.at).filter(|&v| v > lo && v < hi));
    cuts.sort_by(f64::total_cmp);
    for w in cuts.windows(2) {
        let s = if w[0].is_infinite() {
            p.leading_coeff().signum() * if p.degree() % 2 == 0 { 1 } else { -1 }
        } else if w[1].is_infinite() {
            p.leading_coeff().signum()
        } else {
            p.eval_rational(Q::from_f64_exact(w[0].midpoint(w[1]))?)?
                .signum()
        };
        if s <= 0 {
            return None;
        }
    }
    Some(())
}

fn bounded_away(e: &Expr, x: &str, lo: f64, hi: f64) -> bool {
    ranges(e, x, lo, hi, &|r| r.lo > 0.) || ranges(e, x, lo, hi, &|r| r.hi < 0.)
}

/// `accept` holds for the interval enclosure of `e` on every cell of a subdivision of `[lo, hi]`.
fn ranges(e: &Expr, x: &str, lo: f64, hi: f64, accept: &dyn Fn(crate::interval::Interval) -> bool) -> bool {
    use crate::interval::{Interval, eval_interval};
    if !lo.is_finite() || !hi.is_finite() || lo > hi {
        return false;
    }
    let mut cells = vec![(lo, hi)];
    let mut left = 2000;
    while let Some((a, b)) = cells.pop() {
        if eval_interval(e, &HashMap::from([(x.to_owned(), Interval { lo: a, hi: b })])).is_some_and(accept) {
            continue;
        }
        left -= 1;
        let mid = a.midpoint(b);
        // Depth first: a cell that cannot be accepted ends the search quickly.
        if left == 0 || b - a <= 1e-9 * (hi - lo) || mid <= a || mid >= b {
            return false;
        }
        cells.push((a, mid));
        cells.push((mid, b));
    }
    true
}

/// `∫` of an oscillating integrand from `at` to `±∞` (`dir`); see [`oscillatory::tail`].
pub(super) fn oscillating_tail(
    expr: &Expr,
    x: &str,
    at: f64,
    dir: i128,
    vars: &HashMap<String, f64>,
) -> Option<Result<(f64, f64), String>> {
    let mut e = expr.clone();
    for (k, v) in vars {
        if k != x {
            e = substitute(&e, k, &Num(*v));
        }
    }
    if dir < 0 {
        e = simplify(&substitute(&e, x, &Neg(Box::new(Var(x.to_owned())))));
    }
    let from = if dir < 0 { -at } else { at };
    oscillatory::tail(
        &e,
        x,
        from,
        |a| Some(order(a, x, None)?.to_f64()),
        |a| {
            let mut roots = Vec::new();
            scan(a, x, &mut roots, from + 1., f64::INFINITY)?;
            Some(roots.iter().map(|r| r.at).fold(from, f64::max))
        },
    )
}

fn scan(e: &Expr, x: &str, out: &mut Vec<Root>, lo: f64, hi: f64) -> Option<()> {
    if let Some((a, p)) = exponent(e) {
        if p < ZERO && !bounded_away(a, x, lo, hi) {
            zeros(a, x, out)?;
        }
        if p.den % 2 == 0 {
            real_power(a, x, lo, hi)?;
        }
        return scan(a, x, out, lo, hi);
    }
    match e {
        Div(a, b) => {
            if !bounded_away(b, x, lo, hi) {
                zeros(b, x, out)?;
            }
            scan(a, x, out, lo, hi)?;
            scan(b, x, out, lo, hi)
        }
        Add(a, b) | Sub(a, b) | Mul(a, b) | Pow(a, b) => {
            scan(a, x, out, lo, hi)?;
            scan(b, x, out, lo, hi)
        }
        Call(f, a) if matches!(f.as_str(), "tan" | "cot" | "sec" | "csc") => {
            let den = if matches!(f.as_str(), "tan" | "sec") {
                "cos"
            } else {
                "sin"
            };
            bounded_away(&Call(den.into(), a.clone()), x, lo, hi).then_some(())?;
            scan(a, x, out, lo, hi)
        }
        Call(f, _) if matches!(f.as_str(), "coth" | "csch") => None,
        Piecewise(_) => None,
        CallMulti(_, args) => args.iter().try_for_each(|a| scan(a, x, out, lo, hi)),
        Call(_, a) | Abs(a) | Neg(a) => scan(a, x, out, lo, hi),
        _ => Some(()),
    }
}

// None as the location denotes infinity. For algebraic factors the
// exponent of the product is the sum of the local exponents.
fn order(e: &Expr, x: &str, root: Option<&Root>) -> Option<Q> {
    if let Some(mut p) = UniPoly::from_expr(e, x) {
        if p.is_zero() {
            return None;
        }
        let Some(r) = root else {
            return Some(Q::from_int(p.degree() as i128));
        };
        let mut n = 0;
        while p.degree() >= r.factor.degree() {
            let (q, rem) = p.div_rem(&r.factor)?;
            if !rem.is_zero() {
                break;
            }
            p = q;
            n += 1;
        }
        return Some(Q::from_int(n));
    }
    if let Some((a, k)) = exponent(e) {
        return order(a, x, root)? * k;
    }
    // At algebraic roots a polynomial phase is algebraic. sin has
    // no nonzero algebraic zeros, and cos has none.
    let ord = |a| order(a, x, root);
    match e {
        Abs(a) | Neg(a) => ord(a),
        Call(f, a) if f == "abs" => ord(a),
        Mul(a, b) => ord(a)? + ord(b)?,
        Div(a, b) => ord(a)? - ord(b)?,
        Add(a, b) | Sub(a, b) => {
            let (i, j) = (ord(a)?, ord(b)?);
            (i != j).then_some(if root.is_some() { i.min(j) } else { i.max(j) })
        }
        Call(f, a)
            if root.is_some()
                && matches!(f.as_str(), "sin" | "arctan" | "sinh")
                && UniPoly::from_expr(a, x).is_some() =>
        {
            ord(a)
        }
        Call(f, a)
            if root.is_some()
                && matches!(f.as_str(), "exp" | "cosh" | "cos")
                && UniPoly::from_expr(a, x).is_some() =>
        {
            Some(ZERO)
        }
        _ => None,
    }
}

// Translate polynomial subexpressions exactly before sampling. In particular
// (r+t)-r is t even when t is much smaller than one ulp of r.
fn translate(e: &Expr, x: &str, r: Q, dir: i128, root: Option<&Root>) -> Option<Expr> {
    let shift = UniPoly::from_coeffs(vec![r, Q::from_int(dir)]);
    if let Some(p) = UniPoly::from_expr(e, x) {
        if let Some(root) = root
            && root.factor.degree() == 2
        {
            // Taylor coefficients at an algebraic endpoint: reduce every
            // derivative modulo its polynomial *before* approximating it.
            let mut d = p;
            let mut coeffs = Vec::new();
            let mut scale = 1.;
            while !d.is_zero() {
                let rem = d.div_rem(&root.factor)?.1;
                let v = rem.eval_f64(root.at) * scale;
                coeffs.push(Q::from_f64_exact(v)?);
                scale *= dir as f64 / coeffs.len() as f64;
                d = d.derivative()?;
            }
            return Some(UniPoly::from_coeffs(coeffs).to_expr(x));
        }
        let mut v = UniPoly::zero();
        for &c in p.coeffs.iter().rev() {
            v = v.mul(&shift)?.add(&UniPoly::constant(c))?;
        }
        return Some(v.to_expr(x));
    }
    let tr = |u: &Expr| translate(u, x, r, dir, root).map(Box::new);
    Some(match e {
        Neg(a) => Neg(tr(a)?),
        Abs(a) => Abs(tr(a)?),
        Call(f, a) => Call(f.clone(), tr(a)?),
        Add(a, b) => Add(tr(a)?, tr(b)?),
        Sub(a, b) => Sub(tr(a)?, tr(b)?),
        Mul(a, b) => Mul(tr(a)?, tr(b)?),
        Div(a, b) => Div(tr(a)?, tr(b)?),
        Pow(a, b) => Pow(tr(a)?, tr(b)?),
        _ => substitute(e, x, &shift.to_expr(x)),
    })
}

/// A pole of `tan`, `cot`, `sec` or `csc` of a linear argument where the whole integrand grows
/// at least like `1/|x − c|`.
fn trigonometric_pole(whole: &Expr, e: &Expr, x: &str, lo: f64, hi: f64) -> Option<f64> {
    use std::f64::consts::{FRAC_PI_2, PI};
    fn has_log(e: &Expr) -> bool {
        let mut found = matches!(e, Call(f, _) if f.starts_with("ln") || f.starts_with("log"));
        e.map_children(&mut |c| {
            found |= has_log(c);
            Num(0.)
        });
        found
    }
    let mut hit = None;
    if let Call(f, u) = e
        && let Some(shift) = match f.as_str() {
            "tan" | "sec" => Some(FRAC_PI_2),
            "cot" | "csc" => Some(0.),
            _ => None,
        }
        && let Some((a, b)) = super::integration_table::as_linear_f64(u, x)
        && a != 0.
        && lo.is_finite()
        && hi.is_finite()
        && !has_log(whole)
    {
        let (p, q) = ((a * lo + b - shift) / PI, (a * hi + b - shift) / PI);
        let first = (p.min(q) - 1e-12).ceil();
        for k in 0..64 {
            let level = first + f64::from(k);
            if level > p.max(q) + 1e-12 {
                break;
            }
            let c = (level * PI + shift - b) / a;
            let grows = |side: f64| {
                let at = |h: f64| eval(whole, &HashMap::from([(x.to_owned(), c + side * h)])).ok().map(f64::abs);
                let span = hi - lo;
                let inside = c + side * 1e-3 * span;
                if inside <= lo || inside >= hi {
                    return false;
                }
                matches!((at(1e-4 * span), at(1e-6 * span)), (Some(u), Some(v)) if u > 0. && v / u > 99.)
            };
            if grows(1.) || grows(-1.) {
                return Some(c);
            }
        }
    }
    e.map_children(&mut |c| {
        if hit.is_none() {
            hit = trigonometric_pole(whole, c, x, lo, hi);
        }
        Num(0.)
    });
    hit
}

pub(super) fn check(
    expr: &Expr,
    x: &str,
    lo: f64,
    hi: f64,
    vars: &HashMap<String, f64>,
) -> Result<Option<(f64, f64)>, String> {
    let mut e = expr.clone();
    for (k, v) in vars {
        if k != x {
            e = substitute(&e, k, &Num(*v));
        }
    }
    if let Some(at) = trigonometric_pole(&e, &e, x, lo, hi) {
        return Err(format!("İntegral ıraksak (x = {at} noktasında kutup)"));
    }
    let mut roots = Vec::new();
    scan(&e, x, &mut roots, lo, hi).ok_or(UNKNOWN)?;
    roots.retain(|r| r.at >= lo && r.at <= hi);
    roots.sort_by(|a, b| a.at.total_cmp(&b.at));
    roots.dedup_by(|a, b| a.at == b.at);
    let mut split = false;
    for r in &roots {
        match order(&e, x, Some(r)) {
            Some(q) if q <= -ONE => {
                return Err(format!(
                    "İntegral ıraksak (x = {} noktasında kutup, mertebe {})",
                    r.at, -q
                ));
            }
            Some(q) => split |= q < ZERO || !q.is_integer() || (lo < r.at && r.at < hi),
            None if lo < r.at && r.at < hi => return Err(UNKNOWN.into()),
            None => {}
        }
    }
    if (!lo.is_finite() || !hi.is_finite()) && order(&e, x, None).is_some_and(|p| p >= -ONE) {
        return Err("İntegral ıraksak (kuyruk en az 1/|x| mertebesinde)".into());
    }
    if !split {
        return Ok(None);
    }
    // Near exponent -1 the omitted tanh-sinh tail can still be large.
    // Prefer the two exact one-sided power primitives in this case.
    if lo.is_finite()
        && hi.is_finite()
        && let Some(v) = integrate_affine_kernel(&e, x, lo, hi)
        && v.is_finite()
    {
        return Ok(Some((v, 8. * f64::EPSILON * v.abs())));
    }
    let shifted_at = |at: f64, dir: i128| {
        let root = roots.iter().find(|r| r.at == at);
        let r = match root {
            Some(r) if r.factor.degree() == 1 => (-r.factor.coeffs[0] / r.factor.coeffs[1])?,
            _ => Q::from_f64_exact(at)?,
        };
        translate(&e, x, r, dir, root)
    };
    let mut cuts = vec![lo];
    cuts.extend(roots.iter().map(|r| r.at).filter(|&t| lo < t && t < hi));
    cuts.push(hi);
    let (mut value, mut error) = (0., 0.);
    for w in cuts.windows(2) {
        if !w[0].is_finite() || !w[1].is_finite() {
            let (at, dir) = if w[0].is_finite() {
                (w[0], 1)
            } else {
                (w[1], -1)
            };
            let shifted = shifted_at(at, dir).ok_or(UNKNOWN)?;
            let (a, da) = tanh_sinh_finite(&shifted, x, 0., 1., vars)?;
            let (b, db) = match oscillating_tail(&shifted, x, 1., 1, vars) {
                Some(tail) => tail?,
                None => exp_sinh_semi_infinite(&shifted, x, 1., 1., vars)?,
            };
            value += a + b;
            error += da + db;
            continue;
        }
        for (at, dir) in [(w[0], 1), (w[1], -1)] {
            let shifted = shifted_at(at, dir).ok_or(UNKNOWN)?;
            let (v, err) = tanh_sinh_finite(&shifted, x, 0., (w[1] - w[0]) / 2., vars)?;
            value += v;
            error += err;
        }
    }
    Ok(Some((value, error)))
}
