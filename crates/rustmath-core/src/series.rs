//! Infinite series `Σ_{k=s}^{∞} a_k` and products `Π_{k=s}^{∞} a_k` in double precision.
//!
//! * terms with ratio `|a_{k+1}/a_k| → r < 1`: direct (Kahan) summation until negligible;
//! * alternating terms: Cohen–Rodriguez Villegas–Zagier acceleration;
//! * same-sign algebraically decaying terms: partial sum to `N` plus the Euler–Maclaurin tail
//!   `∫_N^∞ f + f(N)/2 − f'(N)/12 + f'''(N)/720 − f⁽⁵⁾(N)/30240` with exact derivatives;
//! * `a_k ~ C k^{-p}` with `p ≤ 1`, or terms not tending to 0: undecided unless divergence is established.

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

fn undecided() -> String {
    "Serinin yakınsaklığı hakkında karar verilemedi".into()
}

// Euler–Maclaurin with an analytic tail, including p arbitrarily close to 1.
// For the logarithmic family substitute u=ln(t) in the tail integral.
fn standard_sum(body: &Expr, var: &str, start: i64) -> Option<Result<f64, String>> {
    use Expr::*;
    let x = Var(var.into());
    // If sin(n) tended to zero, the addition formula for sin(n+1)
    // would force cos(n) to zero too, contradicting sin²+cos²=1.
    // The same proof works for any nonzero rational step, since it
    // cannot be a multiple of pi.
    if let Call(f, u) = body
        && matches!(f.as_str(), "sin" | "cos")
        && crate::poly::UniPoly::from_expr(u, var).is_some_and(|p| p.degree() == 1)
    {
        return Some(Err("Seri ıraksak (terimler sıfıra gitmiyor)".into()));
    }
    let Div(a, b) = body else { return None };
    if start == 1 && **b == x && matches!(&**a,Call(f,u) if f=="cos" && **u==x) {
        return Some(Ok(-(2. * 0.5_f64.sin()).ln()));
    }
    if start == 1 && **b == x && matches!(&**a,Call(f,u) if f=="sin" && **u==x) {
        // Fourier series of the sawtooth at one radian.
        return Some(Ok((std::f64::consts::PI - 1.) / 2.));
    }
    if start < 1 || **a != Num(1.) {
        return None;
    }
    let (base, log) = match &**b {
        Mul(n, t) if **n == x => (t.as_ref(), true),
        Mul(t, n) if **n == x => (t.as_ref(), true),
        t => (t, false),
    };
    let (base, p) = match base {
        Pow(u, p) => (u.as_ref(), crate::eval_exact_rational(p, &HashMap::new())?),
        _ => (base, crate::Rational::from_int(1)),
    };
    let unsupported = if log {
        start < 2 || !matches!(base,Call(f,u) if f=="ln" && **u==x)
    } else {
        *base != x
    };
    if unsupported {
        return None;
    }
    let gap = (p - crate::Rational::from_int(1))?.to_f64();
    if gap <= 0. {
        return Some(Err("Seri ıraksak (integral testi)".into()));
    }
    let p = p.to_f64();
    if p > 32. || start > 1 << 52 {
        return None;
    }
    let n = start + 4096;
    let f = |t: f64| if log { t.ln().powf(-p) / t } else { t.powf(-p) };
    let mut acc = Kahan::new();
    for i in start..n {
        acc.add(f(i as f64));
    }
    let n = n as f64;
    let (u, decay) = if log {
        (n.ln(), 1. + p / n.ln())
    } else {
        (n, p)
    };
    // The next correction is O(f(n) (1+p)^3 / (720 n³)).
    acc.add(u.powf(-gap) / gap);
    acc.add(f(n) * (0.5 + decay / (12. * n)));
    Some(Ok(acc.sum))
}

/// `Σ_{k=start}^{∞} body`.
pub fn infinite_sum(
    body: &Expr,
    var: &str,
    start: i64,
    vars: &HashMap<String, f64>,
) -> Result<f64, String> {
    if let Some(answer) = standard_sum(body, var, start) {
        return answer;
    }
    let s = start as f64;
    let probe: Vec<f64> = (0..80).map(|i| term(body, var, s + i as f64, vars)).collect::<Result<_, _>>()?;
    if probe.iter().any(|v| !v.is_finite()) {
        return Err("Serinin bir terimi tanımsız".into());
    }
    // Fast (geometric or faster) convergence.
    // Windows rather than single quotients: one factor sin(nx) may vanish at an index.
    let mut known = probe.clone();
    let peak = |from: usize, to: usize| probe[from..to].iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let (early, late) = (peak(40, 60), peak(60, 80));
    let tail_ratio = if early > 0.0 { (late / early).powf(0.05) } else { 0.0 };
    if probe[70..80].iter().all(|v| *v == 0.0) || tail_ratio < 0.95 {
        let mut acc = Kahan::new();
        let mut k = s;
        let mut small = 0;
        for _ in 0..100_000 {
            let index = (k - s) as usize;
            if index == known.len() {
                known.push(term(body, var, k, vars)?);
            }
            let t = known[index];
            if !t.is_finite() {
                return Err(undecided());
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
            // A power law can look geometric this early; leave it to the tail methods. A ratio of
            // 0.95 needs fewer than 900 terms.
            if k - s > 2_000.0 {
                break;
            }
        }
    }
    let alternating = probe[10..80].windows(2).all(|w| w[0] * w[1] < 0.0);
    let same_sign = probe[10..80].iter().all(|v| *v > 0.0) || probe[10..80].iter().all(|v| *v < 0.0);
    // Decay exponent from a_N vs a_{2N}.
    let n = 2000.0;
    let near = |k: f64| (0..4).try_fold(0.0f64, |m, i| Ok::<f64, String>(m.max(term(body, var, k + i as f64, vars)?.abs())));
    let (a1, a2) = (near(s + n)?, near(s + 2.0 * n)?);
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
            return Err(undecided());
        }
        // b_k = (−1)^k a_{s+k}
        let b: Vec<f64> = (0..40).map(|k| if k % 2 == 0 { probe[k] } else { -probe[k] }).collect();
        return Ok(cvz(&b));
    }
    if !same_sign {
        return oscillating_sum(body, var, s, vars, known);
    }
    if p < 1.02 {
        return Err(undecided());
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
fn oscillating_sum(body: &Expr, var: &str, s: f64, vars: &HashMap<String, f64>, mut terms: Vec<f64>) -> Result<f64, String> {
    let undecided = "Seri işaret değiştiriyor ve yavaş yakınsıyor; toplam hesaplanamadı";
    let envelope = |from: usize| -> Result<f64, String> {
        (0..64).try_fold(0.0f64, |m, i| Ok(m.max(term(body, var, s + (from + i) as f64, vars)?.abs())))
    };
    let (a, b) = (envelope(1000)?, envelope(4000)?);
    let p = (a / b).ln() / 4f64.ln();
    if b > 0.0 && p < 0.05 {
        return Err("Serinin yakınsaklığı hakkında karar verilemedi".into());
    }
    if b != 0.0 && p.is_nan() || p < 0.5 {
        return Err(undecided.into());
    }
    // A smooth cutoff removes the oscillating part of the tail faster than any power of N; the
    // part that does not oscillate would show as a difference between the two lengths.
    let mut smooth = |n: usize| -> Result<f64, String> {
        for k in terms.len()..n {
            terms.push(term(body, var, s + k as f64, vars)?);
        }
        let mut acc = Kahan::new();
        for (k, t) in terms[..n].iter().enumerate() {
            let v = 2.0 * k as f64 / n as f64 - 1.0;
            let weight = if v <= 0.0 { 1.0 } else { 1.0 / (1.0 + (1.0 / (1.0 - v) - 1.0 / v).exp()) };
            acc.add(weight * t);
        }
        Ok(acc.sum)
    };
    for n in [200, 400, 700, 1_500, 6_000, 24_000] {
        let (short, long) = (smooth(n)?, smooth(n * 8 / 5)?);
        if (short - long).abs() < 1e-10 * (1.0 + long.abs()) {
            return Ok(long);
        }
    }
    if p < 1.5 {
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

/// Exact finite sums for a symbolic nonnegative integer upper bound.
/// Keep the condition in the displayed result instead of changing the
/// evaluation domain of the discrete operator.
pub fn symbolic_sum_latex(e: &Expr) -> Option<String> {
    use crate::Rational as Q;
    use crate::poly::UniPoly as P;
    use Expr::*;
    let Sum {
        var,
        start,
        end,
        body,
    } = e
    else {
        return None;
    };
    let Var(n) = &**end else {
        return None;
    };
    if n == var || matches!(n.as_str(), "e" | "π" | "pi") {
        return None;
    }
    let x = Var(var.clone());
    let int = Q::from_int;
    let value = if let Pow(r, k) = &**body
        && **k == x
        && let Var(r) = &**r
        && r != var
        && matches!(&**start, Num(0.) | Num(1.))
    {
        let count = if **start == Num(0.) {
            format!("{n}+1")
        } else {
            n.clone()
        };
        let first = if **start == Num(0.) { "1" } else { r };
        format!(
            r"\begin{{cases}}{count}&{r}=1\\\frac{{{first}-{r}^{{{n}+1}}}}{{1-{r}}}&{r}\ne 1\end{{cases}}"
        )
    } else {
        if **start != Num(1.) {
            return None;
        }
        let p = P::from_expr(body, var)?;
        if p.degree() > 8 {
            return None;
        }
        // Solve S(n)-S(n-1)=p(n) from highest degree down, S(0)=0.
        let prev = P::from_coeffs(vec![int(-1), int(1)]);
        let mut rem = p;
        let mut sum = P::zero();
        for k in (1..=rem.degree() + 1).rev() {
            if rem.is_zero() {
                break;
            }
            if rem.degree() != k - 1 {
                continue;
            }
            let term = P::var().pow(k as u32)?;
            let scale = (rem.leading_coeff() / int(k as i128))?;
            sum = sum.add(&term.scale(scale)?)?;
            rem = rem.sub(&term.sub(&prev.pow(k as u32)?)?.scale(scale)?)?;
        }
        if !rem.is_zero() {
            return None;
        }
        crate::expr_to_latex(&sum.to_expr(n))
    };
    Some(format!(r"{value},\quad {n}\in\mathbb{{Z}}_{{\ge 0}}"))
}

pub(crate) fn fourier_latex(e: &Expr) -> Option<&'static str> {
    use Expr::*;
    let Sum {
        var,
        start,
        end,
        body,
    } = e
    else {
        return None;
    };
    let Div(a, b) = &**body else {
        return None;
    };
    if **start == Num(1.)
        && **end == Num(f64::INFINITY)
        && **b == Var(var.clone())
        && matches!(&**a,Call(f,u) if f=="cos" && u==b)
    {
        Some(r"-\ln\left(2\sin\left(\frac{1}{2}\right)\right)")
    } else {
        None
    }
}
