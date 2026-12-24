//! Adaptive numeric integration that refuses to answer when it has not converged.
use std::collections::HashMap;

use crate::cas::{Expr, eval};

/// Panels examined before refinement starts, so a narrow feature is not stepped over.
const INITIAL_PANELS: usize = 32;
const MAX_DEPTH: u8 = 40;
/// Faster integrands start from this many panels and usually end undecided.
const MAX_PERIODS: f64 = 20_000.0;
const MAX_PANELS: usize = 6_000;
const REFINE_TOLERANCE: f64 = 1e-11;
const ACCEPT_TOLERANCE: f64 = 1e-6;
const ROUNDING_FLOOR: f64 = 1e-14;

struct Panel {
    value: f64,
    error: f64,
    /// Integral of `|f|`, the scale against which errors are judged.
    magnitude: f64,
}

/// Integrate `expr` over finite limits and return `(value, absolute error estimate)`.
pub(crate) fn integrate(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64), String> {
    if !lower.is_finite() || !upper.is_finite() {
        return Err("Sayısal integral sonlu sınırlar gerektirir".into());
    }
    if lower == upper {
        return Ok((0.0, 0.0));
    }
    let mut env = base_vars.clone();
    env.insert(var.to_string(), lower);
    let mut sample = |x: f64| -> Result<f64, String> {
        *env.get_mut(var).expect("integration variable is bound") = x;
        eval(expr, &env)
    };

    // A 15-point panel resolves about one period; coarser panels can alias or run out of budget.
    let periods = phase_change(expr, var, lower, upper, base_vars) / std::f64::consts::TAU;
    let initial = INITIAL_PANELS.max((periods.min(MAX_PERIODS) as usize) + 1);
    let budget = MAX_PANELS + 4 * initial;
    let mut edges: Vec<f64> =
        (0..initial).map(|i| lower + (upper - lower) * (i as f64 / initial as f64)).chain([upper]).collect();
    // `e^{-10⁶(1-x)}` lives next to one point; without panels there every sample reads zero.
    let mut peaks = Vec::new();
    exponential_peaks(expr, var, lower, upper, base_vars, &mut peaks);
    let (low, high) = (lower.min(upper), lower.max(upper));
    // Rounding in an exponent of size `c` leaves a relative error of about `c ε` in every sample.
    let steepest = peaks.iter().map(|p| p.1).fold(0.0, f64::max);
    let floor = ROUNDING_FLOOR.max(4.0 * f64::EPSILON * steepest);
    for (at, change) in peaks {
        for k in 1..=(change.log2().ceil() as i32 + 3).min(60) {
            let gap = (high - low) * 0.5f64.powi(k);
            edges.extend([at - gap, at + gap].into_iter().filter(|x| (low..=high).contains(x)));
        }
        edges.push(at);
    }
    edges.sort_by(|a, b| if lower <= upper { a.total_cmp(b) } else { b.total_cmp(a) });
    edges.dedup();
    let initial = edges.len() - 1;
    let budget = budget + 4 * initial;
    let edge = |i: usize| edges[i];
    let mut stack = Vec::with_capacity(initial + MAX_DEPTH as usize);
    let mut magnitude = 0.0;
    for i in (0..initial).rev() {
        let panel = panel(&mut sample, edge(i), edge(i + 1))?;
        magnitude += panel.magnitude;
        stack.push((edge(i), edge(i + 1), panel, 0));
    }

    let (mut value, mut error, mut total) = (0.0, 0.0, 0.0);
    let mut panels = initial;
    while let Some((a, b, current, depth)) = stack.pop() {
        let share = ((b - a) / (upper - lower)).abs();
        let settled = current.error <= REFINE_TOLERANCE * magnitude * share
            || current.error <= floor * current.magnitude;
        let mid = 0.5 * (a + b);
        if settled || depth == MAX_DEPTH || panels >= budget || mid == a || mid == b {
            value += current.value;
            error += current.error;
            total += current.magnitude;
            continue;
        }
        panels += 2;
        stack.push((mid, b, panel(&mut sample, mid, b)?, depth + 1));
        stack.push((a, mid, panel(&mut sample, a, mid)?, depth + 1));
    }
    if !value.is_finite() || error > ACCEPT_TOLERANCE * total {
        return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
    }
    Ok((value, error))
}

/// Where the exponentials of `e` are largest, with the change of their exponents over the
/// interval, for exponents steep enough to fall between the panels.
fn exponential_peaks(e: &Expr, var: &str, lower: f64, upper: f64, vars: &HashMap<String, f64>, out: &mut Vec<(f64, f64)>) {
    const STEPS: usize = 64;
    let exponent = match e {
        Expr::Call(f, u) if f == "exp" => Some((1.0, u.as_ref())),
        Expr::Pow(b, u) => match b.as_ref() {
            Expr::Var(name) if name == "e" => Some((1.0, u.as_ref())),
            Expr::Num(b) if *b > 0.0 => Some((b.ln(), u.as_ref())),
            _ => None,
        },
        _ => None,
    };
    if let Some((scale, u)) = exponent
        && out.len() < 8
    {
        let mut env = vars.clone();
        let mut at = |x: f64| {
            env.insert(var.to_string(), x);
            eval(u, &env).ok().map(|v| scale * v).filter(|v| v.is_finite())
        };
        let point = |k: usize| if k == STEPS { upper } else { lower + (upper - lower) * k as f64 / STEPS as f64 };
        let values: Vec<(usize, f64)> = (0..=STEPS).filter_map(|k| Some((k, at(point(k))?))).collect();
        let best = values.iter().copied().max_by(|a, b| a.1.total_cmp(&b.1));
        let least = values.iter().map(|v| v.1).fold(f64::INFINITY, f64::min);
        if let Some((k, top)) = best
            && top - least > 20.0
        {
            // The exponent has one maximum between the neighbours of the best sample.
            let (mut a, mut b) = (point(k.saturating_sub(1)), point((k + 1).min(STEPS)));
            for _ in 0..80 {
                let (p, q) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
                match (at(p), at(q)) {
                    (Some(fp), Some(fq)) if fp < fq => a = p,
                    (Some(_), Some(_)) => b = q,
                    _ => break,
                }
            }
            let mid = 0.5 * (a + b);
            let end = [lower, upper].into_iter().find(|x| (x - mid).abs() <= 1e-9 * (upper - lower).abs());
            out.push((end.unwrap_or(mid), top - least));
        }
    }
    e.map_children(&mut |child| {
        exponential_peaks(child, var, lower, upper, vars, out);
        Expr::Num(0.0)
    });
}

/// Total change of the arguments of all sines and cosines in `e` over the interval. Sampling at
/// 65 points is enough for the smooth arguments met in practice; it only sizes the first grid.
fn phase_change(e: &Expr, var: &str, lower: f64, upper: f64, vars: &HashMap<String, f64>) -> f64 {
    let mut total = 0.0;
    if let Expr::Call(f, arg) = e
        && matches!(f.as_str(), "sin" | "cos")
    {
        let mut env = vars.clone();
        let values: Vec<f64> = (0..=64)
            .filter_map(|k| {
                env.insert(var.to_string(), lower + (upper - lower) * f64::from(k) / 64.0);
                eval(arg, &env).ok().filter(|v| v.is_finite())
            })
            .collect();
        total = values.windows(2).map(|w| (w[1] - w[0]).abs()).sum();
    }
    let repeat = match e {
        Expr::Pow(_, k) => eval(k, vars).ok().filter(|k| (1.0..=16.0).contains(k)).unwrap_or(1.0),
        _ => 1.0,
    };
    e.map_children(&mut |child| {
        total += phase_change(child, var, lower, upper, vars);
        Expr::Num(0.0)
    });
    total * repeat
}

/// 15-point Gauss-Kronrod (G7-K15) rule on `[a, b]`.
fn panel(
    sample: &mut dyn FnMut(f64) -> Result<f64, String>,
    a: f64,
    b: f64,
) -> Result<Panel, String> {
    // Abscissae on [-1, 1] (non-negative half; symmetric)
    const XGK: [f64; 8] = [
        0.0000000000000000,
        0.2077849550078985,
        0.4058451513773972,
        0.5860872354676911,
        0.7415311855993944,
        0.8648644233597691,
        0.9491079123427585,
        0.9914553711208126,
    ];
    const WGK: [f64; 8] = [
        0.2094821410847278,
        0.2044329400752989,
        0.1903505780647854,
        0.1690047266392679,
        0.1406532597155259,
        0.1047900103222502,
        0.0630920926299785,
        0.0229353220105292,
    ];
    // Gauss weights belong to the even abscissa indices 0, 2, 4, 6.
    const WG7: [f64; 4] = [
        0.4179591836734694,
        0.3818300505051189,
        0.2797053914892767,
        0.1294849661688697,
    ];
    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    // A single undefined point (`sin(x)/x` at 0) has no weight in the integral. Step beside it;
    // next to a real singularity the shifted sample is huge and convergence fails instead.
    let mut at = |x: f64| {
        sample(x).or_else(|error| sample(x + half * 1e-7).map_err(|_| error))
    };
    let center = at(mid)?;
    let mut kronrod = WGK[0] * center;
    let mut gauss = WG7[0] * center;
    let mut magnitude = WGK[0] * center.abs();
    for j in 1..8 {
        let dx = half * XGK[j];
        let (left, right) = (at(mid - dx)?, at(mid + dx)?);
        kronrod += WGK[j] * (left + right);
        magnitude += WGK[j] * (left.abs() + right.abs());
        if j % 2 == 0 {
            gauss += WG7[j / 2] * (left + right);
        }
    }
    Ok(Panel {
        value: kronrod * half,
        error: ((kronrod - gauss) * half).abs(),
        magnitude: (magnitude * half).abs(),
    })
}
