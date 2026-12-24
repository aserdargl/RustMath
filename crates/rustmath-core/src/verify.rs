//! Independent checks of finished results, and the label that says how far a result is trusted.
//!
//! The checks use a different route than the solvers: an antiderivative is differentiated, a
//! root is put back into its equation, a transform is compared with numerical integration.
use std::collections::HashMap;

use crate::build::{call, free_vars, mul, n, neg, parse, sub, v};
use crate::calculus::{LimitPoint, LimitResult, substitute};
use crate::cas::{Expr, differentiate, eval, simplify};

/// How a result was confirmed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Certainty {
    /// The check reduced to an identity symbolically.
    Proven,
    /// The check agreed numerically at every sampled point.
    Checked,
    /// The result itself is a floating-point approximation.
    Numeric,
    /// Every listed item is right, but the list may be incomplete.
    Incomplete,
    /// The result could not be checked independently.
    Unchecked,
}

impl Certainty {
    pub fn label(self) -> &'static str {
        match self {
            Certainty::Proven => "kanıtlı (sembolik sağlama sıfıra indirgendi)",
            Certainty::Checked => "denetlendi (örnek noktalarda sayısal sağlama tuttu)",
            Certainty::Numeric => "sayısal (yuvarlanmış yaklaşık değer)",
            Certainty::Incomplete => "eksik olabilir (yazılan sonuçlar doğru, liste tam olmayabilir)",
            Certainty::Unchecked => "denetlenemedi",
        }
    }
}

const POINTS: [f64; 14] = [0.31, 0.83, 1.27, 1.93, 2.71, 4.3, 7.9, 19.1, -0.29, -0.79, -1.33, -2.17, -3.61, -8.3];

/// Agreement of `f` and `g` as functions: `Err` with a counterexample, `None` without samples.
fn compare(f: &Expr, g: &Expr, tolerance: f64) -> Result<Option<usize>, String> {
    let mut names = free_vars(f);
    names.extend(free_vars(g));
    let mut agreed = 0;
    for (k, x) in POINTS.iter().enumerate() {
        let env: HashMap<String, f64> =
            names.iter().enumerate().map(|(i, name)| (name.clone(), if i == 0 { *x } else { x.abs() * (0.7 + 0.45 * i as f64) + 0.1 * k as f64 })).collect();
        let (Ok(p), Ok(q)) = (eval(f, &env), eval(g, &env)) else { continue };
        if !p.is_finite() || !q.is_finite() || p.abs().max(q.abs()) > 1e12 {
            continue;
        }
        if (p - q).abs() > tolerance * (1.0 + p.abs().max(q.abs())) {
            let mut at: Vec<String> = env.iter().map(|(k, v)| format!("{k}={v}")).collect();
            at.sort();
            return Err(format!("Sağlama tutmadı ({}): {p} ≠ {q}", at.join(", ")));
        }
        agreed += 1;
    }
    Ok((agreed >= 3).then_some(agreed))
}

fn identity(f: &Expr, g: &Expr, tolerance: f64) -> Result<Certainty, String> {
    let agreed = compare(f, g, tolerance)?;
    if matches!(simplify(&sub(f.clone(), g.clone())), Expr::Num(0.0)) {
        return Ok(Certainty::Proven);
    }
    Ok(if agreed.is_some() { Certainty::Checked } else { Certainty::Unchecked })
}

/// `F' = f`?
pub fn antiderivative(integrand: &Expr, primitive: &Expr, var: &str) -> Result<Certainty, String> {
    match differentiate(primitive, var) {
        Ok(slope) => identity(&slope, integrand, 1e-7),
        Err(_) => Ok(Certainty::Unchecked),
    }
}

/// `F(s) = ∫₀^∞ f(t) e^{−st} dt` by quadrature at a few values of `s`.
pub fn laplace(f: &Expr, image: &Expr, t: &str, s: &str) -> Result<Certainty, String> {
    let mut agreed = 0;
    let mut names = free_vars(f);
    names.remove(t);
    let params: HashMap<String, f64> = names.iter().enumerate().map(|(i, k)| (k.clone(), 0.8 + 0.35 * i as f64)).collect();
    for at in [6.3, 9.1] {
        let kernel = call("exp", neg(mul(n(at), v(t))));
        let mut env = params.clone();
        env.insert(s.into(), at);
        // Combine exponentials before sampling the infinite tail to avoid ∞ × 0.
        let mut body = match f {
            Expr::Call(name, arg) if name == "exp" => {
                call("exp", simplify(&sub((**arg).clone(), mul(n(at), v(t)))))
            }
            _ => mul(f.clone(), kernel),
        };
        for (k, value) in &params {
            body = substitute(&body, k, &n(*value));
        }
        let (Ok((area, error, _)), Ok(value)) =
            (crate::calculus::definite_integrate_with_error(&body, t, 0.0, f64::INFINITY, &HashMap::new()), eval(image, &env))
        else {
            continue;
        };
        let tolerance = 1e-6 * (1.0 + value.abs());
        if !area.is_finite() || !value.is_finite() || !error.is_finite() || error > tolerance {
            continue;
        }
        if (area - value).abs() > tolerance + 10.0 * error {
            return Err(format!("Sağlama tutmadı ({s}={at}): {area} ≠ {value}"));
        }
        agreed += 1;
    }
    Ok(if agreed == 2 { Certainty::Checked } else { Certainty::Unchecked })
}

/// Values of `f` close to the limit point.
pub fn limit(f: &Expr, var: &str, point: LimitPoint, result: &LimitResult) -> Result<Certainty, String> {
    let expected = match result {
        LimitResult::Finite(x) => *x,
        LimitResult::Symbolic(e) => match eval(e, &HashMap::new()) {
            Ok(x) => x,
            Err(_) => return Ok(Certainty::Unchecked),
        },
        LimitResult::PosInfinity => f64::INFINITY,
        LimitResult::NegInfinity => f64::NEG_INFINITY,
        LimitResult::Undefined(_) => return Ok(Certainty::Unchecked),
    };
    let samples = |h: f64| -> Option<Vec<f64>> {
        let at = match point {
            LimitPoint::Finite(a) => vec![a - h, a + h],
            LimitPoint::Left(a) => vec![a - h],
            LimitPoint::Right(a) => vec![a + h],
            LimitPoint::PosInfinity => vec![1.0 / h],
            LimitPoint::NegInfinity => vec![-1.0 / h],
        };
        at.into_iter()
            .map(|x| {
                if matches!(point, LimitPoint::Finite(a) | LimitPoint::Left(a) | LimitPoint::Right(a) if x == a) {
                    return None;
                }
                crate::precision::sample(f, var, &crate::BigRational::from_f64_exact(x)?).filter(|y| y.is_finite())
            })
            .collect()
    };
    let distance = |h: f64| -> Option<f64> {
        let values = samples(h)?;
        if expected.is_nan() {
            return None;
        }
        Some(values.iter().map(|y| if expected.is_finite() { (y - expected).abs() } else { 1.0 / (y * expected.signum()).max(1e-300) }).fold(0.0, f64::max))
    };
    let (Some(far), Some(near), Some(close)) = (distance(1e-2), distance(1e-4), distance(1e-6)) else {
        return Ok(Certainty::Unchecked);
    };
    // A falling error alone may converge to a nonzero offset. Require
    // numerical agreement and progress, or agreement to roundoff already.
    let scale = if expected.is_finite() { 1.0 + expected.abs() } else { 1.0 };
    // Require material improvement: even a bounded function such as
    // 1e9 - x² can grow monotonically as x approaches zero.
    let converging = close <= 0.5 * near && near <= 0.5 * far;
    let roundoff = expected.is_finite() && close <= 32.0 * f64::EPSILON * scale && near <= 32.0 * f64::EPSILON * scale;
    // A steep but smooth function may need a smaller step. Keep the
    // same tolerance and demand continued improvement on both sides.
    let refined = expected.is_finite() && converging && close > 1e-5 * scale
        && distance(1e-8).is_some_and(|d| d <= close * 0.5 && d <= 1e-5 * scale);
    Ok(if roundoff || refined || (converging && close <= 1e-5 * scale) {
        Certainty::Checked
    } else {
        Certainty::Unchecked
    })
}

/// `±a` as `+a` and `−a`.
fn both_signs(text: &str) -> Vec<String> {
    if text.contains("\\pm") { vec![text.replace("\\pm", ""), text.replace("\\pm", "-")] } else { vec![text.to_string()] }
}

/// Put every root written in a solver result back into the equation.
pub fn roots(equation: &Expr, var: &str, result: &str) -> Result<Certainty, String> {
    let residual = match equation {
        Expr::Equation(l, r) => sub((**l).clone(), (**r).clone()),
        other => other.clone(),
    };
    if free_vars(&residual).len() > 1 {
        return Ok(Certainty::Unchecked);
    }
    let numeric = result.contains("\\approx");
    let partial = result.contains("aralığı tarandı");
    let mut checked = 0;
    let mut skipped = false;
    let cleaned = match (result.find("\\text{(yalnızca"), result.rfind(')')) {
        (Some(a), Some(b)) if a < b => format!("{}{}", &result[..a], result[b + 1..].trim_start_matches('}')),
        _ => result.to_string(),
    };
    let items: Vec<String> = match (cleaned.find("\\{"), cleaned.rfind("\\right\\}").or_else(|| cleaned.rfind("\\}"))) {
        (Some(a), Some(b)) if a < b && !cleaned.contains("\\cup") => cleaned[a + 2..b].split([',', ';']).map(str::to_string).collect(),
        _ => cleaned
            .split("\\quad")
            .filter_map(|part| part.split_once('=').map(|(_, value)| value.split("\\approx").next().unwrap_or(value).to_string()))
            .collect(),
    };
    for item in items.iter().flat_map(|i| both_signs(i)) {
        let item = item.trim().trim_end_matches(['\\', ',', ';', ' ']).trim();
        if item.is_empty() || item.starts_with('0') && item.len() > 40 {
            continue;
        }
        let Ok(value) = parse(item) else {
            skipped = true;
            continue;
        };
        for k in [0.0, 1.0, -1.0, 4.0] {
            let env = HashMap::from([("k".to_string(), k), ("m".to_string(), k)]);
            let Ok(x) = eval(&value, &env) else {
                skipped = true;
                break;
            };
            let at = |x: f64| eval(&residual, &HashMap::from([(var.to_string(), x)]));
            let size = 1.0 + x.abs();
            let accuracy = if numeric { 1e-6 } else { 1e-11 } * size;
            // The residual may be steep: it has to be small next to its change over the rounding.
            match (at(x), at(x - accuracy), at(x + accuracy)) {
                (Ok(y), l, r) => {
                    let near = [l, r].into_iter().flatten().map(|z| (z - y).abs()).fold(0.0, f64::max);
                    if y.abs() > 1e-9 && y.abs() > 4.0 * near {
                        return Err(format!("Sağlama tutmadı: {var} = {x} için kalan {y}"));
                    }
                    checked += 1;
                }
                (Err(_), Ok(_), _) | (Err(_), _, Ok(_)) => checked += 1,
                _ => skipped = true,
            }
        }
    }
    Ok(match (checked, skipped) {
        (0, _) | (_, true) => Certainty::Unchecked,
        _ if partial => Certainty::Incomplete,
        _ if numeric && !result.contains("W_{") => Certainty::Numeric,
        _ => Certainty::Checked,
    })
}

/// Values of the solution families in a solver result that lie in `[lo, hi]`.
pub fn listed_values(result: &str, lo: f64, hi: f64) -> Option<Vec<f64>> {
    if result == "\\emptyset" {
        return Some(Vec::new());
    }
    if result.contains("\\text") || result.contains("\\in\\left") {
        return None;
    }
    let mut out: Vec<f64> = Vec::new();
    for part in result.split("\\quad").flat_map(both_signs) {
        let Some((_, value)) = part.split_once('=') else { continue };
        let value = value.split("\\approx").next()?.trim().trim_end_matches(['\\', ',', ' ']);
        let e = parse(value).ok()?;
        let family = free_vars(&e);
        for k in if family.is_empty() { 0..=0 } else { -60..=60 } {
            let x = eval(&e, &family.iter().map(|name| (name.clone(), f64::from(k))).collect()).ok()?;
            if x >= lo && x <= hi {
                out.push(x);
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    Some(out)
}
