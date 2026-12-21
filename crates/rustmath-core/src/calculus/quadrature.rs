//! Adaptive numeric integration that refuses to answer when it has not converged.
use std::collections::HashMap;

use crate::cas::{Expr, eval};

/// Panels examined before refinement starts, so a narrow feature is not stepped over.
const INITIAL_PANELS: usize = 32;
const MAX_DEPTH: u8 = 40;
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

    let edge = |i: usize| {
        if i == INITIAL_PANELS {
            upper
        } else {
            lower + (upper - lower) * (i as f64 / INITIAL_PANELS as f64)
        }
    };
    let mut stack = Vec::with_capacity(INITIAL_PANELS + MAX_DEPTH as usize);
    let mut magnitude = 0.0;
    for i in (0..INITIAL_PANELS).rev() {
        let panel = panel(&mut sample, edge(i), edge(i + 1))?;
        magnitude += panel.magnitude;
        stack.push((edge(i), edge(i + 1), panel, 0));
    }

    let (mut value, mut error, mut total) = (0.0, 0.0, 0.0);
    let mut panels = INITIAL_PANELS;
    while let Some((a, b, current, depth)) = stack.pop() {
        let share = ((b - a) / (upper - lower)).abs();
        let settled = current.error <= REFINE_TOLERANCE * magnitude * share
            || current.error <= ROUNDING_FLOOR * current.magnitude;
        let mid = 0.5 * (a + b);
        if settled || depth == MAX_DEPTH || panels >= MAX_PANELS || mid == a || mid == b {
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
        return Err("İntegral yakınsamadı; aralıkta tekillik olabilir veya integral ıraksak".into());
    }
    Ok((value, error))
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
