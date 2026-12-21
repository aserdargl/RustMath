//! Infinite series `Σ_{k=s}^{∞} a_k` and products `Π_{k=s}^{∞} a_k` in double precision.
//!
//! * terms with ratio `|a_{k+1}/a_k| → r < 1`: direct (Kahan) summation until negligible;
//! * alternating terms: Cohen–Rodriguez Villegas–Zagier acceleration;
//! * same-sign algebraically decaying terms: partial sum to `N` plus the Euler–Maclaurin tail
//!   `∫_N^∞ f + f(N)/2 − f'(N)/12 + f'''(N)/720 − f⁽⁵⁾(N)/30240` with exact derivatives;
//! * `a_k ~ C k^{-p}` with `p ≤ 1`, or terms not tending to 0: reported as divergent.

use std::collections::HashMap;

use crate::cas::{Expr, eval};

fn term(body: &Expr, var: &str, k: f64, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let mut local = vars.clone();
    local.insert(var.to_string(), k);
    eval(body, &local)
}

struct Kahan {
    sum: f64,
    c: f64,
}

impl Kahan {
    fn new() -> Self {
        Kahan { sum: 0.0, c: 0.0 }
    }
    fn add(&mut self, x: f64) {
        let y = x - self.c;
        let t = self.sum + y;
        self.c = (t - self.sum) - y;
        self.sum = t;
    }
}

/// Cohen–Villegas–Zagier: `Σ_{k≥0} (−1)^k b_k` from `b_0 … b_{n−1}`.
fn cvz(b: &[f64]) -> f64 {
    let n = b.len() as f64;
    let mut d = (3.0 + 8f64.sqrt()).powf(n);
    d = (d + 1.0 / d) / 2.0;
    let (mut bb, mut c, mut s) = (-1.0, -d, 0.0);
    for (k, bk) in b.iter().enumerate() {
        let k = k as f64;
        c = bb - c;
        s += c * bk;
        bb = (k + n) * (k - n) * bb / ((k + 0.5) * (k + 1.0));
    }
    s / d
}

fn divergent() -> String {
    "Seri ıraksak (terimler yeterince hızlı sıfıra gitmiyor)".into()
}

/// `Σ_{k=start}^{∞} body`.
pub fn infinite_sum(body: &Expr, var: &str, start: i64, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let s = start as f64;
    let probe: Vec<f64> = (0..80).map(|i| term(body, var, s + i as f64, vars)).collect::<Result<_, _>>()?;
    if probe.iter().any(|v| !v.is_finite()) {
        return Err("Serinin bir terimi tanımsız".into());
    }
    // Fast (geometric or faster) convergence.
    let ratio = |i: usize| (probe[i + 1] / probe[i]).abs();
    let tail_ratio = if probe[60] != 0.0 && probe[70] != 0.0 { ratio(70) } else { 0.0 };
    if probe[70..80].iter().all(|v| *v == 0.0) || tail_ratio < 0.95 {
        let mut acc = Kahan::new();
        let mut k = s;
        let mut small = 0;
        for _ in 0..100_000 {
            let t = term(body, var, k, vars)?;
            if !t.is_finite() {
                return Err(divergent());
            }
            acc.add(t);
            if t.abs() <= 1e-18 * acc.sum.abs().max(1e-300) || t == 0.0 {
                small += 1;
                if small > 5 {
                    return Ok(acc.sum);
                }
            } else {
                small = 0;
            }
            k += 1.0;
        }
        return Err(divergent());
    }
    let alternating = probe[10..80].windows(2).all(|w| w[0] * w[1] < 0.0);
    let same_sign = probe[10..80].iter().all(|v| *v > 0.0) || probe[10..80].iter().all(|v| *v < 0.0);
    // Decay exponent from a_N vs a_{2N}.
    let n = 2000.0;
    let (a1, a2) = (term(body, var, s + n, vars)?.abs(), term(body, var, s + 2.0 * n, vars)?.abs());
    if a1 == 0.0 && a2 == 0.0 {
        let mut acc = Kahan::new();
        for i in 0..=(n as i64) {
            acc.add(term(body, var, s + i as f64, vars)?);
        }
        return Ok(acc.sum);
    }
    let p = (a1 / a2).ln() / 2f64.ln();
    if alternating {
        if a1 > 1e-3 && p < 0.05 {
            return Err(divergent());
        }
        // b_k = (−1)^k a_{s+k}
        let b: Vec<f64> = (0..40).map(|k| if k % 2 == 0 { probe[k] } else { -probe[k] }).collect();
        return Ok(cvz(&b));
    }
    if !same_sign {
        return oscillating_sum(body, var, s, vars);
    }
    if p < 1.02 {
        return Err(divergent());
    }
    euler_maclaurin(body, var, s, vars)
}

fn euler_maclaurin(body: &Expr, var: &str, s: f64, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let n_terms = 1000i64;
    let big_n = s + n_terms as f64;
    let mut acc = Kahan::new();
    for i in 0..n_terms {
        acc.add(term(body, var, s + i as f64, vars)?);
    }
    let (tail_int, _) = crate::calculus::definite_integrate(body, var, big_n, f64::INFINITY, vars)?;
    let mut derivs = vec![body.clone()];
    for _ in 0..5 {
        let next = crate::differentiate(derivs.last().unwrap_or(body), var).map_err(|e| format!("Euler–Maclaurin türevi: {e}"))?;
        derivs.push(crate::cas::simplify(&next));
    }
    let d = |k: usize| term(&derivs[k], var, big_n, vars);
    let correction = d(0)? / 2.0 - d(1)? / 12.0 + d(3)? / 720.0 - d(5)? / 30240.0;
    acc.add(tail_int);
    acc.add(correction);
    Ok(acc.sum)
}

/// `Π_{k=start}^{∞} body` via `exp(Σ ln a_k)` (all factors must be positive).
pub fn infinite_product(body: &Expr, var: &str, start: i64, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let s = start as f64;
    for i in 0..50 {
        let v = term(body, var, s + i as f64, vars)?;
        if v <= 0.0 {
            if v == 0.0 {
                return Ok(0.0);
            }
            return Err("Sonsuz çarpım için çarpanlar pozitif olmalı".into());
        }
    }
    // ln(1 + g) with g = a_k − 1 computed symbolically, so factors near 1 keep full precision.
    let g = crate::cas::simplify(&Expr::Sub(Box::new(body.clone()), Box::new(Expr::Num(1.0))));
    let log_body = Expr::Call("log1p".into(), Box::new(g));
    infinite_sum(&log_body, var, start, vars).map(f64::exp)
}

/// Sums such as Fourier series whose signs follow no simple pattern: summed directly when the
/// envelope decays fast enough for the tail bound `N·a_N/(p−1)` to be negligible.
fn oscillating_sum(body: &Expr, var: &str, s: f64, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let undecided = "Seri işaret değiştiriyor ve yavaş yakınsıyor; toplam hesaplanamadı";
    let envelope = |from: usize| -> Result<f64, String> {
        (0..64).try_fold(0.0f64, |m, i| Ok(m.max(term(body, var, s + (from + i) as f64, vars)?.abs())))
    };
    let (a, b) = (envelope(1000)?, envelope(4000)?);
    let p = (a / b).ln() / 4f64.ln();
    if b != 0.0 && p.is_nan() || p < 1.5 {
        return Err(undecided.into());
    }
    let mut acc = Kahan::new();
    let mut done = 0;
    for stop in [10_000usize, 40_000, 160_000] {
        for k in done..stop {
            acc.add(term(body, var, s + k as f64, vars)?);
        }
        done = stop;
        if envelope(stop)? * stop as f64 / (p - 1.0) < 1e-9 * (1.0 + acc.sum.abs()) {
            return Ok(acc.sum);
        }
    }
    Err(undecided.into())
}
