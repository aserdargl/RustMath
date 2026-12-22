//! Evaluate the original differential operator, independently of all transformations.
use super::*;
use crate::interval::{Interval as Range, eval_interval};

pub(super) const SAMPLES: [f64; 5] = [0.137, 0.312, 0.473, 0.661, 0.859];

pub(super) fn close(a: f64, b: f64, tol: f64) -> Result<(), String> {
    if !a.is_finite() || !b.is_finite() || (a - b).abs() > tol * (1. + a.abs() + b.abs()) {
        return Err("Denklem, mod veya koşul sayısal olarak doğrulanamadı.".into());
    }
    Ok(())
}

pub(super) fn range(e: &Expr, x: &str, lo: f64, hi: f64) -> Option<Range> {
    eval_interval(e, &HashMap::from([(x.into(), Range { lo, hi })]))
}

// Retain the original domain even if a later algebraic step cancels a denominator.
pub(super) fn regular(e: &Expr, x: &str, span: (f64, f64), positive: bool) -> bool {
    use Expr::*;
    let valid = |z| regular(z, x, span, positive);
    let pos = |z: &Expr| {
        value(z).is_some_and(|v| v > 0.)
            || positive && *z == var(x)
            || x != "t" && range(z, "t", 0., f64::INFINITY).is_some_and(|r| r.lo > 0.)
            || range(z, x, span.0, span.1).is_some_and(|v| v.lo > 0.)
    };
    let nonzero = |z: &Expr| pos(z) || pos(&neg(z.clone())) || matches!(z,Pow(b,n) if pos(b)&&value(n).is_some());
    match e {
        Num(v) => v.is_finite(),
        ExactInt(_) | Var(_) => true,
        Neg(a) => valid(a),
        Add(a, b) | Sub(a, b) | Mul(a, b) => valid(a) && valid(b),
        Div(a, b) => valid(a) && valid(b) && nonzero(b),
        Pow(a, b) => valid(a) && valid(b) && (pos(a) || value(b).is_some_and(|v| v.fract() == 0. && v >= 0.)),
        Call(f, a) => {
            valid(a)
                && (matches!(
                    f.as_str(),
                    "sin" | "cos" | "exp" | "sinh" | "cosh" | "sinc" | "erf" | "airy_ai" | "airy_bi"
                ) || matches!(f.as_str(), "ln" | "log" | "sqrt") && pos(a))
        }
        CallMulti(f, args) if matches!(f.as_str(), "jzero" | "bessel_j" | "besselj" | "J" | "max") => args.iter().all(valid),
        _ => false,
    }
}

pub(super) fn bounded(e: &Expr, vars: &[&str]) -> bool {
    free(e)
        .iter()
        .all(|v| vars.contains(&v.as_str()) || matches!(v.as_str(), "pi" | "π" | "e"))
}

pub(super) fn point(p: &Problem, x: f64, t: f64) -> Env {
    HashMap::from([(p.x.clone(), x), (p.t.clone(), t)])
}

// Bypass symbolic integration while sampling a heat convolution. The
// Gaussian change of variables fixes the scale; compare two finite cutoffs.
fn sample(u: &Expr, env: &Env) -> Result<f64, String> {
    if let Expr::Integral { var, lower, upper, body } = u
        && **upper == num_inf()
        && (**lower == neg(num_inf()) || **lower == Expr::Num(f64::NEG_INFINITY))
    {
        let cutoff = |r: f64| separation::coefficient(&integral(var, num(-r), num(r), *body.clone()), env);
        let result = cutoff(10.)?;
        close(result, cutoff(8.)?, 1e-10)?;
        return Ok(result);
    }
    match u {
        Expr::Mul(a, b) => Ok(sample(a, env)? * sample(b, env)?),
        Expr::Div(a, b) => Ok(sample(a, env)? / sample(b, env)?),
        _ => eval(u, env),
    }
}

// Five-point stencils do not share differentiation code with the solver, and
// also work for quadratures, indexed special functions and terminal payoffs.
pub(super) fn derivative(u: &Expr, env: &Env, v: &str, h: f64, order: usize) -> Result<f64, String> {
    let mut local = env.clone();
    let mut f = |offset: f64| {
        local.insert(v.into(), env[v] + h * offset);
        sample(u, &local)
    };
    match order {
        1 => Ok((f(-2.)? - 8. * f(-1.)? + 8. * f(1.)? - f(2.)?) / (12. * h)),
        2 => Ok((-f(-2.)? + 16. * f(-1.)? - 30. * f(0.)? + 16. * f(1.)? - f(2.)?) / (12. * h * h)),
        _ => Err(UNSUPPORTED.into()),
    }
}

pub(super) fn residual(p: &Problem, u: &Expr, env: &Env) -> Result<(), String> {
    let mut local = env.clone();
    let mut scale = 1.;
    for (d, c) in &p.coeffs {
        let v = if d.is_empty() {
            sample(u, env)?
        } else {
            let v = d.chars().next().ok_or(DATA)?.to_string();
            let order = d.chars().count();
            if !env.contains_key(&v) {
                return Err(UNSUPPORTED.into());
            }
            if v.repeat(order) == *d {
                derivative(u, env, &v, 0.00045 * env[&v].abs().max(0.08), order)?
            } else if order == 2 {
                let other = d.chars().nth(1).ok_or(DATA)?.to_string();
                if !env.contains_key(&other) {
                    return Err(UNSUPPORTED.into());
                }
                let h = 0.0002;
                let mut shifted = env.clone();
                shifted.insert(other.clone(), env[&other] + h);
                let plus = derivative(u, &shifted, &v, h, 1)?;
                shifted.insert(other.clone(), env[&other] - h);
                (plus - derivative(u, &shifted, &v, h, 1)?) / (2. * h)
            } else {
                return Err(UNSUPPORTED.into());
            }
        };
        local.insert(
            if d.is_empty() {
                p.func.clone()
            } else {
                format!("{}_{d}", p.func)
            },
            v,
        );
        scale += (eval(c, env)? * v).abs();
    }
    close(eval(&p.residual, &local)? / scale, 0., 0.000012)
}

pub(super) fn boundary(u: &Expr, x: &str, end: &Boundary, env: &Env) -> Result<(), String> {
    let mut env = env.clone();
    env.insert(x.into(), end.at);
    let y = eval(u, &env)?;
    match end.kind {
        BoundaryKind::Value => close(y, 0., 2e-7),
        BoundaryKind::Slope(h) => close(derivative(u, &env, x, 0.00015, 1)?, -h * y, 2e-6),
        BoundaryKind::Bounded => close(y, y, 1e-7),
    }
}

pub(super) fn check_data(p: &Problem, d: &Evolution, span: (f64, f64), positive: bool) -> Result<(), String> {
    let lead = get(p, if d.wave { "tt" } else { "t" });
    if !regular(&p.residual, &p.x, span, positive) || !regular(&div(num(1.), lead), &p.x, span, positive) {
        return Err(DOMAIN.into());
    }
    for data in [&d.f, &d.g] {
        if !bounded(data, &[&p.x, "K"]) || !regular(data, &p.x, span, positive) {
            return Err(DOMAIN.into());
        }
        for end in &d.ends {
            boundary(data, &p.x, end, &Env::new())?
        }
    }
    Ok(())
}

pub(super) fn verify_solution(p: &Problem, d: &Evolution, u: Expr, span: (f64, f64), method: &str) -> Answer {
    verify_with(p, d, u, span, method, &Env::new())
}

pub(super) fn verify_with(p: &Problem, d: &Evolution, u: Expr, span: (f64, f64), method: &str, params: &Env) -> Answer {
    let start = eval(&d.start, params)?;
    for (i, s) in SAMPLES.iter().enumerate() {
        let x = span.0 + s * (span.1 - span.0);
        let t = if start > 0. {
            start * (1. - s)
        } else {
            0.041 + 0.057 * ((i * 3) % 5) as f64
        };
        let mut env = point(p, x, t);
        env.extend(params.clone());
        if d.a == var("k") {
            env.insert("k".into(), 0.6 + s);
        }
        residual(p, &u, &env)?;
        for end in &d.ends {
            boundary(&u, &p.x, end, &env)?
        }
        env.insert(p.t.clone(), start);
        close(sample(&u, &env)?, eval(&d.f, &env)?, 2e-7)?;
        if d.wave {
            close(derivative(&u, &env, &p.t, 0.0002, 1)?, eval(&d.g, &env)?, 2e-6)?
        }
    }
    answer(&p.func, u, method)
}
