//! Descriptive statistics, linear regression, and probability distributions (Normal, t, χ², Binomial, Poisson).

use serde::{Deserialize, Serialize};

/// Linear regression result `y = slope * x + intercept` with `r_squared`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LinearRegressionResult {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
}

pub fn mean(xs: &[f64]) -> Option<f64> {
    if xs.is_empty() {
        return None;
    }
    // Neumaier compensation keeps small observations through cancellation.
    // If the sum overflows, scale before accumulating and restore the mean.
    let average = |scale: f64| {
        let (mut sum, mut correction) = (0.0_f64, 0.0);
        for &v in xs {
            let x = v / scale;
            let next = sum + x;
            correction += if sum.abs() >= x.abs() { (sum - next) + x } else { (x - next) + sum };
            sum = next;
        }
        ((sum + correction) / xs.len() as f64) * scale
    };
    let m = average(1.0);
    Some(if m.is_finite() || !xs.iter().all(|x| x.is_finite()) {
        m
    } else {
        average(xs.iter().map(|x| x.abs()).fold(0.0, f64::max))
    })
}

/// Sample variance (divide by `n - 1`) when `sample == true`, or population variance (`n`).
pub fn variance(xs: &[f64], sample: bool) -> Option<f64> {
    let denom = if sample {
        xs.len().checked_sub(1)?
    } else {
        if xs.is_empty() {
            return None;
        }
        xs.len()
    };
    if denom == 0 {
        return None;
    }
    let m = mean(xs)?;
    let ss: f64 = xs.iter().map(|&x| (x - m) * (x - m)).sum();
    Some(ss / denom as f64)
}

pub fn std_dev(xs: &[f64], sample: bool) -> Option<f64> {
    variance(xs, sample).map(f64::sqrt)
}

pub fn median(xs: &[f64]) -> Option<f64> {
    if xs.is_empty() {
        return None;
    }
    let mut sorted = xs.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let n = sorted.len();
    if n % 2 == 1 {
        Some(sorted[n / 2])
    } else {
        mean(&sorted[n / 2 - 1..=n / 2])
    }
}

pub fn covariance(xs: &[f64], ys: &[f64], sample: bool) -> Option<f64> {
    if xs.len() != ys.len() {
        return None;
    }
    let denom = if sample {
        xs.len().checked_sub(1)?
    } else {
        if xs.is_empty() {
            return None;
        }
        xs.len()
    };
    if denom == 0 {
        return None;
    }
    let mx = mean(xs)?;
    let my = mean(ys)?;
    let sum: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    Some(sum / denom as f64)
}

pub fn correlation(xs: &[f64], ys: &[f64]) -> Option<f64> {
    // Correlation is invariant under positive rescaling of each series.
    let normalize = |v: &[f64]| {
        let scale = v.iter().map(|x| x.abs()).fold(0.0, f64::max);
        (scale > 0.0 && scale.is_finite()).then(|| v.iter().map(|x| x / scale).collect::<Vec<_>>())
    };
    let (x, y) = (normalize(xs)?, normalize(ys)?);
    let r = covariance(&x, &y, true)? / (std_dev(&x, true)? * std_dev(&y, true)?);
    r.is_finite().then(|| r.clamp(-1.0, 1.0))
}

pub fn linear_regression(xs: &[f64], ys: &[f64]) -> Option<LinearRegressionResult> {
    if xs.len() != ys.len() || xs.len() < 2 {
        return None;
    }
    // Work in units of the largest observations to keep second moments in range.
    let scale = |v: &[f64]| v.iter().map(|x| x.abs()).fold(0.0, f64::max);
    let sx = scale(xs);
    let sy = scale(ys);
    if sx == 0.0 || !xs.iter().chain(ys).all(|v| v.is_finite()) {
        return None;
    }
    let sy = if sy == 0.0 { 1.0 } else { sy };
    let mx = xs.iter().map(|x| x / sx).sum::<f64>() / xs.len() as f64;
    let my = ys.iter().map(|y| y / sy).sum::<f64>() / ys.len() as f64;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x / sx - mx;
        let dy = y / sy - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx == 0.0 {
        return None;
    }
    let slope = sxy / sxx;
    let intercept = (my - slope * mx) * sy;
    let slope = slope * sy / sx;
    if !slope.is_finite() || !intercept.is_finite() {
        return None;
    }
    let r_squared = if syy == 0.0 {
        1.0
    } else {
        (sxy / sxx.sqrt() / syy.sqrt()).powi(2).min(1.0)
    };
    Some(LinearRegressionResult {
        slope,
        intercept,
        r_squared,
    })
}

// ============================================================================
// Special Functions & Probability Distributions
// ============================================================================

/// Error function `erf(x)` to ~1e-15 accuracy via confluent hypergeometric series (`|x| <= 2.5`)
/// and Legendre continued fraction for `erfc(x)` (`|x| > 2.5`).
pub fn erf(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        return 0.0;
    }
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    if ax >= 6.0 {
        return sign;
    }
    let two_over_sqrt_pi = std::f64::consts::FRAC_2_SQRT_PI;
    if ax <= 2.5 {
        // Positive-term expansion: erf(x) = (2/sqrt(pi)) * x * exp(-x^2) * sum_{k>=0} (2 x^2)^k / (2k+1)!!
        let x2_2 = 2.0 * ax * ax;
        let mut term = 1.0_f64;
        let mut sum = 1.0_f64;
        for k in 1..60 {
            term *= x2_2 / (2 * k + 1) as f64;
            sum += term;
            if term < 1e-17 * sum {
                break;
            }
        }
        return sign * two_over_sqrt_pi * ax * (-ax * ax).exp() * sum;
    }
    // Modified Lentz continued fraction for erfc(x) = e^{-x^2}/(x*sqrt(pi)) * (1 / (1 + a1/(1 + a2/...)))
    let inv_2x2 = 0.5 / (ax * ax);
    let b = 1.0_f64;
    let mut c = 1e30_f64;
    let mut d = 1.0 / b;
    let mut f = d;
    for k in 1..40 {
        let a = (k as f64) * inv_2x2;
        d = b + a * d;
        if d.abs() < 1e-30 { d = 1e-30; }
        c = b + a / c;
        if c.abs() < 1e-30 { c = 1e-30; }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < 1e-16 {
            break;
        }
    }
    let erfc = (0.5 * two_over_sqrt_pi / ax) * (-ax * ax).exp() * f;
    sign * (1.0 - erfc)
}

/// Natural log of the Gamma function `ln(Γ(z))` via Lanczos approximation (`z > 0`).
pub fn gamma_ln(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.5203681218851,
        -1259.1392167224028,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507343278686905,
        -0.13857109526572012,
        9.984_369_578_019_572e-6,
        1.5056327351493116e-7,
    ];
    if z < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * z).sin().abs().ln() - gamma_ln(1.0 - z)
    } else {
        let z = z - 1.0;
        let mut x = COEFFS[0];
        for (i, &c) in COEFFS.iter().enumerate().skip(1) {
            x += c / (z + i as f64);
        }
        let t = z + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
    }
}

pub fn normal_pdf(x: f64, mu: f64, sigma: f64) -> f64 {
    if sigma <= 0.0 {
        return f64::NAN;
    }
    let z = (x - mu) / sigma;
    (-0.5 * z * z).exp() / (sigma * (2.0 * std::f64::consts::PI).sqrt())
}

pub fn normal_cdf(x: f64, mu: f64, sigma: f64) -> f64 {
    if sigma <= 0.0 {
        return f64::NAN;
    }
    let z = (x - mu) / sigma;
    if z < -3.0 {
        // Evaluate the small tail directly instead of subtracting nearly equal numbers.
        return crate::hypergeometric::gamma_ratios(0.5, 0.5 * z * z)
            .map_or(f64::NAN, |(_, q)| 0.5 * q);
    }
    0.5 * (1.0 + erf(z / std::f64::consts::SQRT_2))
}

/// Inverse Normal CDF (Acklam's rational approximation).
pub fn normal_quantile(p: f64, mu: f64, sigma: f64) -> f64 {
    if !(0.0..=1.0).contains(&p) || sigma <= 0.0 {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    const A: [f64; 6] = [
        -3.969683028665376e+01,
        2.209460984245205e+02,
        -2.759285104469687e+02,
        1.383_577_518_672_69e2,
        -3.066479806614716e+01,
        2.506628277459239e+00,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e+01,
        1.615858368580409e+02,
        -1.556989798598866e+02,
        6.680131188771972e+01,
        -1.328068155288572e+01,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e+00,
        3.754408661907416e+00,
    ];
    const P_LOW: f64 = 0.02425;
    const P_HIGH: f64 = 1.0 - P_LOW;

    let z = if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= P_HIGH {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    mu + sigma * z
}

pub fn binomial_pmf(k: u64, n: u64, p: f64) -> f64 {
    if k > n || !(0.0..=1.0).contains(&p) {
        return 0.0;
    }
    let log_comb = gamma_ln((n + 1) as f64) - gamma_ln((k + 1) as f64) - gamma_ln((n - k + 1) as f64);
    let log_p = if p == 0.0 {
        if k == 0 { 0.0 } else { return 0.0; }
    } else {
        (k as f64) * p.ln()
    };
    let log_q = if p == 1.0 {
        if k == n { 0.0 } else { return 0.0; }
    } else {
        ((n - k) as f64) * (1.0 - p).ln()
    };
    (log_comb + log_p + log_q).exp()
}

pub fn binomial_cdf(k: u64, n: u64, p: f64) -> f64 {
    let k = k.min(n);
    if k < DIRECT_SUM_TERMS || p.is_nan() {
        return (0..=k.min(DIRECT_SUM_TERMS)).map(|i| binomial_pmf(i, n, p)).sum();
    }
    if k == n || p <= 0.0 {
        return 1.0;
    }
    if p >= 1.0 {
        return 0.0;
    }
    let (nf, q) = (n as f64, 1.0 - p);
    let var = nf * p * q;
    let mode = (nf * p).floor().min(nf);
    lattice_cdf(k as f64, nf * p, var, (q - p) / var.sqrt(), mode, |i| (nf - i) / (i + 1.0) * (p / q))
}

/// Up to this many terms a cumulative probability is summed term by term.
const DIRECT_SUM_TERMS: u64 = 10_000;

/// Cumulative probability of a unimodal integer distribution whose neighbouring
/// probabilities have the known ratio `P(i+1)/P(i)`. Work grows with the standard
/// deviation, not with `k`.
fn lattice_cdf(k: f64, mean: f64, var: f64, skew: f64, mode: f64, ratio: impl Fn(f64) -> f64) -> f64 {
    if var > 1e12 {
        // Normal limit with skewness correction; the remaining error is of order 1/var.
        let z = (k + 0.5 - mean) / var.sqrt();
        let phi = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
        return (normal_cdf(z, 0.0, 1.0) - phi * skew * (z * z - 1.0) / 6.0).clamp(0.0, 1.0);
    }
    const NEGLIGIBLE: f64 = 1e-20;
    let (mut below, mut above) = (0.0, 0.0);
    let mut add = |i: f64, w: f64| if i <= k { below += w } else { above += w };
    add(mode, 1.0);
    let (mut i, mut w) = (mode, 1.0);
    while w > NEGLIGIBLE {
        w *= ratio(i);
        i += 1.0;
        add(i, w);
    }
    (i, w) = (mode, 1.0);
    while w > NEGLIGIBLE && i > 0.0 {
        i -= 1.0;
        w /= ratio(i);
        add(i, w);
    }
    below / (below + above)
}

pub fn poisson_pmf(k: u64, lambda: f64) -> f64 {
    if lambda <= 0.0 {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    ((k as f64) * lambda.ln() - lambda - gamma_ln((k + 1) as f64)).exp()
}

pub fn poisson_cdf(k: u64, lambda: f64) -> f64 {
    if k < DIRECT_SUM_TERMS || lambda.is_nan() {
        return (0..=k.min(DIRECT_SUM_TERMS)).map(|i| poisson_pmf(i, lambda)).sum();
    }
    if lambda <= 0.0 {
        return 1.0;
    }
    if lambda.is_infinite() {
        return 0.0;
    }
    lattice_cdf(k as f64, lambda, lambda, 1.0 / lambda.sqrt(), lambda.floor(), |i| lambda / (i + 1.0))
}

pub fn chi2_pdf(x: f64, df: f64) -> f64 {
    if x <= 0.0 || df <= 0.0 {
        return 0.0;
    }
    let k2 = 0.5 * df;
    ((k2 - 1.0) * x.ln() - 0.5 * x - k2 * 2.0_f64.ln() - gamma_ln(k2)).exp()
}

pub fn student_t_pdf(x: f64, df: f64) -> f64 {
    if df <= 0.0 {
        return f64::NAN;
    }
    let log_norm = gamma_ln(0.5 * (df + 1.0)) - gamma_ln(0.5 * df) - 0.5 * (df * std::f64::consts::PI).ln();
    (log_norm - 0.5 * (df + 1.0) * (1.0 + x * x / df).ln()).exp()
}
