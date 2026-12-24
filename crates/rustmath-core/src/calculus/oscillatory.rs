//! Integrals over an infinite tail of `A(x)·cos(w x + φ)` with an algebraic amplitude, such as
//! `sin(x)²/x²` or `cos(x)/(1 + x²)`. Sampling the tail directly never settles, because the
//! terms change sign forever; their half-period integrals form an alternating series instead.
use super::*;
use std::f64::consts::{FRAC_PI_2, PI};

/// `amplitude · cos(rate·x + phase)` with `rate ≥ 0`; a zero rate means no oscillation.
struct Wave {
    amplitude: Expr,
    rate: f64,
    phase: f64,
}

const MAX_WAVES: usize = 64;

fn times(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}

fn scaled(w: Wave, factor: f64) -> Wave {
    Wave { amplitude: times(Expr::Num(factor), w.amplitude), ..w }
}

/// `cos u cos v = (cos(u − v) + cos(u + v))/2`.
fn product(a: &[Wave], b: &[Wave]) -> Option<Vec<Wave>> {
    if a.len() * b.len() > MAX_WAVES {
        return None;
    }
    let mut out = Vec::new();
    for p in a {
        for q in b {
            let both = times(p.amplitude.clone(), q.amplitude.clone());
            if p.rate == 0.0 || q.rate == 0.0 {
                // A constant wave always carries the phase zero.
                out.push(Wave { amplitude: both, rate: p.rate + q.rate, phase: p.phase + q.phase });
                continue;
            }
            for sign in [1.0, -1.0] {
                out.push(wave(times(Expr::Num(0.5), both.clone()), p.rate + sign * q.rate, p.phase + sign * q.phase));
            }
        }
    }
    Some(out)
}

fn wave(amplitude: Expr, rate: f64, phase: f64) -> Wave {
    if rate.abs() < 1e-14 {
        scaled(Wave { amplitude, rate: 0.0, phase: 0.0 }, phase.cos())
    } else if rate < 0.0 {
        Wave { amplitude, rate: -rate, phase: -phase }
    } else {
        Wave { amplitude, rate, phase }
    }
}

fn algebraic(e: &Expr, x: &str) -> bool {
    match e {
        Expr::Num(v) => v.is_finite(),
        Expr::ExactInt(_) => true,
        Expr::Var(name) => name == x || name == "pi" || name == "e",
        Expr::Neg(a) | Expr::Abs(a) => algebraic(a, x),
        Expr::Call(f, a) => f == "sqrt" && algebraic(a, x),
        Expr::Pow(a, k) => algebraic(a, x) && !contains_var_calc(k, x),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => algebraic(a, x) && algebraic(b, x),
        _ => false,
    }
}

fn waves(e: &Expr, x: &str) -> Option<Vec<Wave>> {
    if algebraic(e, x) {
        return Some(vec![Wave { amplitude: e.clone(), rate: 0.0, phase: 0.0 }]);
    }
    match e {
        Expr::Neg(a) => Some(waves(a, x)?.into_iter().map(|w| scaled(w, -1.0)).collect()),
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let sign = if matches!(e, Expr::Add(..)) { 1.0 } else { -1.0 };
            let mut out = waves(a, x)?;
            out.extend(waves(b, x)?.into_iter().map(|w| scaled(w, sign)));
            (out.len() <= MAX_WAVES).then_some(out)
        }
        Expr::Mul(a, b) => product(&waves(a, x)?, &waves(b, x)?),
        Expr::Div(a, b) if algebraic(b, x) => Some(
            waves(a, x)?
                .into_iter()
                .map(|w| Wave { amplitude: Expr::Div(Box::new(w.amplitude), b.clone()), ..w })
                .collect(),
        ),
        Expr::Pow(a, k) => {
            let n = eval(k, &HashMap::new()).ok().filter(|n| n.fract() == 0.0 && (1.0..=8.0).contains(n))?;
            let base = waves(a, x)?;
            let mut out = waves(a, x)?;
            for _ in 1..n as usize {
                out = merged(product(&out, &base)?);
            }
            Some(out)
        }
        Expr::Call(f, u) if f == "sin" || f == "cos" => {
            let (rate, phase) = integration_table::as_linear_f64(u, x)?;
            let shift = if f == "sin" { -FRAC_PI_2 } else { 0.0 };
            Some(vec![wave(Expr::Num(1.0), rate, phase + shift)])
        }
        _ => None,
    }
}

/// Waves of equal rate and phase (up to a sign) become one, so opposite terms cancel exactly.
fn merged(list: Vec<Wave>) -> Vec<Wave> {
    let mut out: Vec<Wave> = Vec::new();
    for w in list {
        let same = out.iter_mut().find_map(|o| {
            let turn = (w.phase - o.phase) / PI;
            let whole = turn.round();
            ((w.rate - o.rate).abs() < 1e-13 * (1.0 + w.rate) && (turn - whole).abs() < 1e-13)
                .then_some((o, if whole.rem_euclid(2.0) == 0.0 { 1.0 } else { -1.0 }))
        });
        match same {
            Some((o, sign)) => {
                let sum = Expr::Add(Box::new(o.amplitude.clone()), Box::new(scaled(w, sign).amplitude));
                o.amplitude = simplify(&sum);
            }
            None => out.push(w),
        }
    }
    out.retain(|w| simplify(&w.amplitude) != Expr::Num(0.0));
    out
}

/// `∫_from^∞ e dx`. `None` when `e` is not of this kind or its behaviour at infinity is unknown;
/// `Err` when the integral is proved divergent.
///
/// `order` gives the exponent of an algebraic amplitude at infinity, `last_root` the largest
/// real zero of its denominators.
pub(super) fn tail(
    e: &Expr,
    x: &str,
    from: f64,
    order: impl Fn(&Expr) -> Option<f64>,
    last_root: impl Fn(&Expr) -> Option<f64>,
) -> Option<Result<(f64, f64), String>> {
    let list = merged(waves(e, x)?);
    if list.iter().all(|w| w.rate == 0.0) {
        return None;
    }
    let mut start = from + 1.0;
    let mut divergent = false;
    for (i, w) in list.iter().enumerate() {
        let p = order(&simplify(&w.amplitude))?;
        if p >= if w.rate == 0.0 { -1.0 } else { 0.0 } {
            // Two phases of one rate can still cancel; different rates cannot.
            if list.iter().enumerate().any(|(j, o)| j != i && (o.rate - w.rate).abs() < 1e-9 * (1.0 + w.rate)) {
                return None;
            }
            divergent = true;
        }
        start = start.max(last_root(&w.amplitude)? + 1.0).max(10.0);
        if w.rate > 0.0 {
            start = start.max(4.0 * PI / w.rate);
        }
    }
    if divergent {
        return Some(Err("İntegral ıraksak (salınan veya sabit terim sonsuzda sönmüyor)".into()));
    }
    let fast = list.iter().map(|w| w.rate).fold(0.0, f64::max);
    if fast * (start - from) > 2e5 {
        return None;
    }
    let none = HashMap::new();
    let (mut value, mut error) = quadrature::integrate(e, x, from, start, &none).ok()?;
    for w in &list {
        let amplitude = simplify(&w.amplitude);
        let (v, d) = if w.rate == 0.0 {
            definite::exp_sinh_semi_infinite(&amplitude, x, start, 1.0, &none).ok()?
        } else {
            alternating(&amplitude, x, w.rate, w.phase, start)?
        };
        value += v;
        error += d;
    }
    (value.is_finite() && error <= 1e-9 * (1.0 + value.abs())).then_some(Ok((value, error)))
}

/// Sum of the half-period integrals by the Cohen–Villegas–Zagier acceleration; two lengths must
/// agree.
fn alternating(amplitude: &Expr, x: &str, rate: f64, phase: f64, start: f64) -> Option<(f64, f64)> {
    const LONG: usize = 26;
    let half = PI / rate;
    let carrier = rate * start + phase;
    let (nodes, weights) = gauss_legendre(24);
    let mut env = HashMap::from([(x.to_owned(), 0.0)]);
    let mut terms = Vec::with_capacity(LONG);
    for k in 0..LONG {
        let mut sum = 0.0;
        for (t, w) in nodes.iter().zip(&weights) {
            let s = 0.5 * half * (t + 1.0);
            *env.get_mut(x)? = start + k as f64 * half + s;
            sum += w * eval(amplitude, &env).ok()? * (carrier + rate * s).cos();
        }
        terms.push(0.5 * half * sum);
    }
    let accelerate = |n: usize| {
        let power = (3.0 + 8f64.sqrt()).powi(n as i32);
        let d = 0.5 * (power + 1.0 / power);
        let (mut b, mut c, mut s) = (-1.0, -d, 0.0);
        for (k, a) in terms[..n].iter().enumerate() {
            c = b - c;
            s += c * a;
            let (k, n) = (k as f64, n as f64);
            b *= (k + n) * (k - n) / ((k + 0.5) * (k + 1.0));
        }
        s / d
    };
    let (short, long) = (accelerate(18), accelerate(LONG));
    let error = (long - short).abs() + 1e-15 * terms[0].abs();
    long.is_finite().then_some((long, error))
}

/// Nodes and weights of the `n`-point Gauss–Legendre rule on `[-1, 1]`.
pub(super) fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let (mut nodes, mut weights) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for i in 0..n {
        let mut t = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut slope = 1.0;
        for _ in 0..100 {
            let (mut p, mut q) = (1.0, 0.0);
            for k in 0..n {
                let k = k as f64;
                (p, q) = (((2.0 * k + 1.0) * t * p - k * q) / (k + 1.0), p);
            }
            slope = n as f64 * (t * p - q) / (t * t - 1.0);
            let step = p / slope;
            t -= step;
            if step.abs() < 1e-15 {
                break;
            }
        }
        nodes.push(t);
        weights.push(2.0 / ((1.0 - t * t) * slope * slope));
    }
    (nodes, weights)
}
