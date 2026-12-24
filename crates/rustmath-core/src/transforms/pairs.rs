//! Laplace pairs beyond the rational table: `f(t)/t`, `t f(t)`, `|sin at|`, `erf`, Bessel
//! functions, logarithms, and inverses of `ln`, `arctan` and shifted powers.
use super::*;
use crate::calculus::{LimitPoint, LimitResult, symbolic_limit_exact};

fn v(name: &str) -> Expr {
    Expr::Var(name.into())
}

fn n(x: f64) -> Expr {
    Expr::Num(x)
}

fn call(f: &str, a: Expr) -> Expr {
    Expr::Call(f.into(), Box::new(a))
}

/// Scale of `a·t` with a positive number `a`.
fn scale(u: &Expr, t: &str) -> Option<Expr> {
    let (a, b) = extract_linear(u, t)?;
    (is_zero(&b) && eval_const_real(&a).is_some_and(|a| a > 0.0)).then_some(a)
}

fn root(a: &Expr, s: &str) -> Expr {
    call("sqrt", simplify(&add_e(pow_e(v(s), n(2.0)), pow_e(a.clone(), n(2.0)))))
}

fn table(e: &Expr, t: &str, s: &str) -> Option<Expr> {
    match e {
        Expr::Call(f, u) if f == "erf" => {
            // e^{s²/4a²} erfc(s/2a) / s
            let a = scale(u, t)?;
            let q = simplify(&div_e(v(s), mul_e(n(2.0), a)));
            Some(div_e(mul_e(make_exp(pow_e(q.clone(), n(2.0))), call("erfc", q)), v(s)))
        }
        Expr::Call(f, u) if f == "erfc" => {
            Some(sub_e(div_e(n(1.0), v(s)), table(&Expr::Call("erf".into(), u.clone()), t, s)?))
        }
        Expr::CallMulti(f, args) if matches!(f.as_str(), "bessel_j" | "J" | "besselj") && args.len() == 2 => {
            // ((√(s²+a²) − s)/a)^k / √(s²+a²)
            let k = extract_nonneg_int(&args[0])?;
            let a = scale(&args[1], t)?;
            let r = root(&a, s);
            let top = if k == 0 { n(1.0) } else { pow_e(div_e(sub_e(r.clone(), v(s)), a), n(f64::from(k))) };
            Some(div_e(top, r))
        }
        Expr::Abs(inner) => {
            let Expr::Call(f, u) = &**inner else { return None };
            let a = scale(u, t)?;
            let half = simplify(&div_e(mul_e(v("pi"), v(s)), mul_e(n(2.0), a.clone())));
            let denominator = add_e(pow_e(v(s), n(2.0)), pow_e(a.clone(), n(2.0)));
            match f.as_str() {
                "sin" => Some(div_e(mul_e(a, call("coth", half)), simplify(&denominator))),
                "cos" => Some(div_e(add_e(v(s), mul_e(a, call("csch", half))), simplify(&denominator))),
                _ => None,
            }
        }
        _ => None,
    }
}

fn with_factor(e: &Expr, t: &str, power: i32) -> Option<Expr> {
    // e = t^power · rest with rest free of the removed factor
    match e {
        Expr::Div(a, b) if power < 0 => match &**b {
            Expr::Var(x) if x == t => Some((**a).clone()),
            Expr::Mul(p, q) => {
                let (hit, other) = if matches!(&**p, Expr::Var(x) if x == t) { (true, q) } else { (matches!(&**q, Expr::Var(x) if x == t), p) };
                hit.then(|| div_e((**a).clone(), (**other).clone()))
            }
            _ => None,
        },
        Expr::Mul(a, b) if power > 0 => {
            let lower = |x: &Expr| match x {
                Expr::Var(x) if x == t => Some(n(1.0)),
                Expr::Pow(x, k) if matches!(&**x, Expr::Var(x) if x == t) => {
                    let k = extract_nonneg_int(k).filter(|k| *k >= 1)?;
                    Some(simplify(&pow_e(v(t), n(f64::from(k - 1)))))
                }
                _ => None,
            };
            lower(a)
                .map(|a| mul_e(a, (**b).clone()))
                .or_else(|| lower(b).map(|b| mul_e((**a).clone(), b)))
                .or_else(|| with_factor(a, t, power).map(|a| mul_e(a, (**b).clone())))
        }
        _ => None,
    }
}

/// Transform of `f` when the main table has no entry.
pub(super) fn laplace(f: &Expr, t: &str, s: &str, depth: usize) -> Option<Expr> {
    if depth > 12 {
        return None;
    }
    let transform = |g: &Expr| laplace_expr(g, t, s, 0).ok().or_else(|| laplace(g, t, s, depth + 1));
    let f = simplify(f);
    if let Some(found) = table(&f, t, s) {
        return Some(found);
    }
    // F(s) = ∫_s^∞ L{g}(σ) dσ for f = g/t, if f stays bounded at 0
    if let Some(g) = with_factor(&f, t, -1) {
        if !matches!(symbolic_limit_exact(&f, t, LimitPoint::Right(0.0)), LimitResult::Finite(_) | LimitResult::Symbolic(_)) {
            return None;
        }
        let image = transform(&g)?;
        let primitive = crate::calculus::symbolic_integrate(&image, s).ok()?;
        let primitive = joined_logs(&primitive);
        let end = match symbolic_limit_exact(&primitive, s, LimitPoint::PosInfinity) {
            LimitResult::Finite(v) => clean_f64_expr(v),
            LimitResult::Symbolic(e) => e,
            _ => return None,
        };
        return Some(simplify(&sub_e(end, primitive)));
    }
    // L{t g} = −G'(s)
    if let Some(g) = with_factor(&f, t, 1) {
        let image = transform(&simplify(&g))?;
        return Some(simplify(&neg_e(crate::cas::differentiate(&image, s).ok()?)));
    }
    match &f {
        Expr::Neg(a) => Some(neg_e(transform(a)?)),
        Expr::Add(a, b) => Some(add_e(transform(a)?, transform(b)?)),
        Expr::Sub(a, b) => Some(sub_e(transform(a)?, transform(b)?)),
        Expr::Div(a, b) if !has_var(b, t) => Some(div_e(transform(a)?, (**b).clone())),
        Expr::Mul(a, b) if !has_var(a, t) => Some(mul_e((**a).clone(), transform(b)?)),
        Expr::Mul(a, b) if !has_var(b, t) => Some(mul_e((**b).clone(), transform(a)?)),
        Expr::Mul(a, b) => {
            // e^{ct} g(t) shifts s
            let (c, g) = match (as_exp_arg(a), as_exp_arg(b)) {
                (Some(u), _) => (u, b),
                (_, Some(u)) => (u, a),
                _ => return None,
            };
            let (c, zero) = extract_linear(&c, t)?;
            is_zero(&zero).then_some(())?;
            Some(simplify(&crate::calculus::substitute(&transform(g)?, s, &simplify(&sub_e(v(s), c)))))
        }
        _ => None,
    }
}

/// `Σ c_i ln|u_i|` with rational `c_i` written as one logarithm, so that its limit is visible.
fn joined_logs(e: &Expr) -> Expr {
    fn collect(e: &Expr, k: f64, logs: &mut Vec<(f64, Expr)>, rest: &mut Vec<Expr>) {
        let constant = |x: &Expr| crate::eval(x, &Default::default()).ok();
        match e {
            Expr::Add(a, b) => {
                collect(a, k, logs, rest);
                collect(b, k, logs, rest);
            }
            Expr::Sub(a, b) => {
                collect(a, k, logs, rest);
                collect(b, -k, logs, rest);
            }
            Expr::Neg(a) => collect(a, -k, logs, rest),
            Expr::Mul(a, b) if constant(a).is_some() => collect(b, k * constant(a).unwrap_or(0.0), logs, rest),
            Expr::Mul(a, b) if constant(b).is_some() => collect(a, k * constant(b).unwrap_or(0.0), logs, rest),
            Expr::Div(a, b) if constant(b).is_some_and(|b| b != 0.0) => collect(a, k / constant(b).unwrap_or(1.0), logs, rest),
            Expr::Call(f, u) if f == "ln" => logs.push((k, match &**u {
                Expr::Abs(u) => (**u).clone(),
                u => u.clone(),
            })),
            other => rest.push(mul_e(clean_f64_expr(k), other.clone())),
        }
    }
    let (mut logs, mut rest) = (Vec::new(), Vec::new());
    collect(e, 1.0, &mut logs, &mut rest);
    let Some(unit) = logs.iter().map(|(k, _)| k.abs()).reduce(f64::min) else { return e.clone() };
    if logs.len() < 2 || logs.iter().any(|(k, _)| ((k / unit).round() - k / unit).abs() > 1e-9 || (k / unit).abs() > 8.5) {
        return e.clone();
    }
    let power = |sign: f64| {
        logs.iter()
            .filter(|(k, _)| k * sign > 0.0)
            .map(|(k, u)| simplify(&pow_e(u.clone(), n((k / unit).abs().round()))))
            .reduce(mul_e)
            .unwrap_or(n(1.0))
    };
    let log = mul_e(clean_f64_expr(unit), call("ln", div_e(power(1.0), power(-1.0))));
    rest.into_iter().fold(log, add_e)
}

/// Inverse transform when the main table has no entry.
pub(super) fn inverse(f: &Expr, s: &str, t: &str) -> Option<Expr> {
    fn transcendental(e: &Expr, s: &str) -> bool {
        let mut found = matches!(e, Expr::Call(g, u) if matches!(g.as_str(), "ln" | "atan" | "arctan" | "arccot" | "acot") && has_var(u, s));
        e.map_children(&mut |c| {
            found |= transcendental(c, s);
            n(0.0)
        });
        found
    }
    let f = simplify(f);
    if transcendental(&f, s) {
        // L⁻¹{F} = −L⁻¹{F'}/t, valid because F(s) → 0
        let vanishes = match symbolic_limit_exact(&f, s, LimitPoint::PosInfinity) {
            LimitResult::Finite(l) => l == 0.0,
            LimitResult::Symbolic(e) => eval_const_real(&e) == Some(0.0),
            _ => false,
        };
        let slope = crate::cas::differentiate(&f, s).ok().filter(|d| vanishes && !transcendental(d, s))?;
        let slope = simplify(&slope);
        let slope = crate::calculus::single_fraction(&slope).unwrap_or(slope);
        let image = inverse_laplace_expr(&slope, s, t, 0).ok()?;
        return Some(simplify(&div_e(neg_e(image), v(t))));
    }
    // c (s + a)^{-p}: t^{p−1} e^{−at}/Γ(p)
    let (c, base, p) = match &f {
        Expr::Div(c, d) if !has_var(c, s) => match &**d {
            Expr::Call(g, u) if g == "sqrt" => (c.clone(), u.clone(), Expr::Div(Box::new(n(1.0)), Box::new(n(2.0)))),
            Expr::Pow(u, p) if !has_var(p, s) => (c.clone(), u.clone(), (**p).clone()),
            _ => return None,
        },
        _ => return None,
    };
    let (slope, a) = extract_linear(&base, s)?;
    let power = eval_const_real(&p).filter(|p| *p > 0.0)?;
    eval_const_real(&slope).filter(|k| *k > 0.0)?;
    let shift = simplify(&div_e(a, slope.clone()));
    let front = div_e(*c, mul_e(pow_e(slope, p.clone()), if power == 0.5 { call("sqrt", v("pi")) } else { call("gamma", p.clone()) }));
    let body = if power == 0.5 {
        div_e(n(1.0), call("sqrt", v(t)))
    } else {
        pow_e(v(t), simplify(&sub_e(p, n(1.0))))
    };
    Some(simplify(&mul_e(front, mul_e(body, make_exp(simplify(&neg_e(mul_e(shift, v(t)))))))))
}
