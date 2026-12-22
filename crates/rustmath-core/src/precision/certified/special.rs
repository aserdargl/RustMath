//! Certified enclosures of special functions: Euler's constant, Si, Ci, Ei, E₁, li, ζ, Bessel
//! and Airy functions.
//!
//! Every power series below is summed in interval arithmetic and closed with a proven tail
//! bound: once all later term ratios are at most 1/2 (or 1/4), the tail is at most the last term
//! (times the weight bound stated at the call).
use super::{I, Z, exp, gamma, ln, pi, point, sqrt, trig, z};

/// Largest |x| accepted: beyond it cancellation exceeds every guard precision anyway.
const MAX_ARGUMENT: i64 = 1000;

fn in_range(x: &I, s: &Z) -> Option<()> {
    (x.norm() <= s.clone() * z(MAX_ARGUMENT)).then_some(())
}

fn widen(sum: &I, by: Z) -> I {
    sum.add(&I(-by.clone(), by))
}

/// `Σ_{k≥0} t_k`, `t_0 = first`, `t_k = t_{k−1}·y / d(k)`, with `d` positive and non-decreasing
/// for `k ≥ from`. `weigh(k, t_k)` gives the k-th summand and `cap(k)` satisfies
/// `|weigh(j, t)| ≤ cap(k)·2^{j−k}·|t|` for `j ≥ k`.
fn sum(
    first: I,
    y: &I,
    s: &Z,
    from: i64,
    d: impl Fn(i64) -> I,
    weigh: impl Fn(i64, &I) -> I,
    cap: impl Fn(i64) -> i64,
) -> Option<I> {
    let mut t = first;
    let mut total = weigh(0, &t);
    for k in 1..=100_000i64 {
        t = t.mul(y, s).div(&d(k), s)?;
        total = total.add(&weigh(k, &t));
        let next = d(k + 1);
        // ratios |y|/d(j) ≤ 1/4 for j > k: tail ≤ cap·|t_k|·Σ_{i≥1} (2/4)^i = cap·|t_k|
        if k >= from && next.0.is_positive() && y.norm() * z(4) <= next.0 && t.norm() <= z(4) {
            return Some(widen(&total, (t.norm() + z(1)) * z(cap(k))));
        }
    }
    None
}

fn integer(n: i64, s: &Z) -> I {
    point(s.clone()).times(n)
}

/// Euler's constant from `γ = −ln n − Σ_{k≥1} (−n)^k/(k·k!) − E₁(n)`, `0 < E₁(n) < e^{−n}/n`.
/// Terms reach e^n, so the sum runs in doubled precision.
pub(super) fn euler_gamma(s: &Z) -> Option<I> {
    thread_local! {
        static LAST: std::cell::RefCell<Option<(Z, I)>> = const { std::cell::RefCell::new(None) };
    }
    if let Some(v) = LAST.with_borrow(|l| l.as_ref().filter(|l| l.0 == *s).map(|l| l.1.clone())) {
        return Some(v);
    }
    let v = compute_euler_gamma(s)?;
    LAST.with_borrow_mut(|l| *l = Some((s.clone(), v.clone())));
    Some(v)
}

fn compute_euler_gamma(s: &Z) -> Option<I> {
    let digits = s.decimal_digits() as i64;
    let n = digits * 24 / 10 + 8;
    let s2 = s.clone() * s.clone();
    let y = integer(-n, &s2);
    let series = sum(point(s2.clone()), &y, &s2, 1, |k| integer(k, &s2), |k, t| if k == 0 { point(z(0)) } else { t.over(&z(k)) }, |_| 1)?;
    let e1 = exp(&y, &s2)?.1;
    let g = ln(&integer(n, &s2), &s2)?.add(&series).neg().add(&I(-e1, z(0)));
    Some(g.over(s))
}

/// `Σ_{k≥1} y^k/(k·k!)`
fn ein(y: &I, s: &Z) -> Option<I> {
    in_range(y, s)?;
    sum(point(s.clone()), y, s, 1, |k| integer(k, s), |k, t| if k == 0 { point(z(0)) } else { t.over(&z(k)) }, |_| 1)
}

pub(super) fn si(x: &I, s: &Z) -> Option<I> {
    in_range(x, s)?;
    let y = x.mul(x, s).neg();
    sum(x.clone(), &y, s, 1, |k| integer(2 * k * (2 * k + 1), s), |k, t| t.over(&z(2 * k + 1)), |_| 1)
}

pub(super) fn ci(x: &I, s: &Z) -> Option<I> {
    in_range(x, s)?;
    let y = x.mul(x, s).neg();
    let tail = sum(
        point(s.clone()),
        &y,
        s,
        1,
        |k| integer(2 * k * (2 * k - 1), s),
        |k, t| if k == 0 { point(z(0)) } else { t.over(&z(2 * k)) },
        |_| 1,
    )?;
    Some(euler_gamma(s)?.add(&ln(x, s)?).add(&tail))
}

pub(super) fn ei(x: &I, s: &Z) -> Option<I> {
    let size = if x.0.is_positive() {
        x.clone()
    } else if x.1.is_negative() {
        x.neg()
    } else {
        return None;
    };
    Some(euler_gamma(s)?.add(&ln(&size, s)?).add(&ein(x, s)?))
}

pub(super) fn e1(x: &I, s: &Z) -> Option<I> {
    x.0.is_positive().then_some(())?;
    Some(ei(&x.neg(), s)?.neg())
}

pub(super) fn li(x: &I, s: &Z) -> Option<I> {
    ei(&ln(x, s)?, s)
}

/// Riemann ζ on the real axis: Borwein's algorithm with
/// `|error| ≤ 3 / ((3 + √8)^n |1 − 2^{1−x}|)` for `x ≥ 1/2`, reflection below.
pub(super) fn zeta(x: &I, s: &Z) -> Option<I> {
    let one = point(s.clone());
    if x.0.is_zero() && x.1.is_zero() {
        return Some(one.over(&z(2)).neg());
    }
    let two_to = |e: &I| exp(&e.mul(&ln(&one.times(2), s)?, s), s);
    if x.0.clone() * z(2) < *s {
        if x.norm() > s.clone() * z(200) {
            return None;
        }
        // ζ(x) = 2^x π^{x−1} sin(πx/2) Γ(1−x) ζ(1−x)
        let p = pi(s)?;
        let y = one.add(&x.neg());
        let powers = two_to(x)?.mul(&exp(&y.neg().mul(&ln(&p, s)?, s), s)?, s);
        let sine = trig(&p.mul(x, s).over(&z(2)), s)?.0;
        return Some(powers.mul(&sine, s).mul(&gamma(&y, s)?, s).mul(&zeta(&y, s)?, s));
    }
    let n = s.decimal_digits() as i64 * 4 / 3 + 5; // 1/log10(3 + √8) < 4/3
    // d_k = n Σ_{i≤k} (n+i−1)! 4^i / ((n−i)! (2i)!), all integers
    let mut term = z(1);
    let mut d = vec![z(1)];
    for i in 1..=n {
        // term_i = term_{i−1} · 4 (n+i−1)(n−i+1) / ((2i−1)(2i)), exact in this order for n·term
        let num = term * z(4) * z(n + i - 1) * z(n - i + 1);
        let (q, r) = num.div_rem(&z((2 * i - 1) * (2 * i)))?;
        if !r.is_zero() {
            return None;
        }
        term = q;
        d.push(d[d.len() - 1].clone() + term.clone());
    }
    let last = d[n as usize].clone();
    let whole = as_integer(x, s).and_then(|m| u32::try_from(m).ok());
    let mut total = point(z(0));
    for k in 0..n {
        let weight = last.clone() - d[k as usize].clone();
        let power = if k == 0 {
            one.clone()
        } else if let Some(m) = whole {
            one.over(&z(k + 1).pow(m))
        } else { exp(&x.neg().mul(&ln(&one.times(k + 1), s)?, s), s)? };
        let t = I(power.0 * weight.clone(), power.1 * weight);
        total = total.add(&if k % 2 == 0 { t } else { t.neg() });
    }
    let factor = one.add(&two_to(&one.add(&x.neg()))?.neg());
    // (3+√8)^n > 10^{3n/4}
    let slack = s.clone() * z(3);
    let error = slack.div_rem(&z(10).pow((n * 3 / 4) as u32))?.0 + z(1);
    widen(&total.over(&last), error).div(&factor, s)
}

/// `x` as an integer when the enclosure is exactly one.
pub(super) fn as_integer(x: &I, s: &Z) -> Option<i64> {
    if x.0 != x.1 {
        return None;
    }
    let (q, r) = x.0.div_rem(s)?;
    r.is_zero().then(|| q.to_i128()).flatten().and_then(|n| i64::try_from(n).ok())
}

fn power(x: &I, n: i64, s: &Z) -> I {
    (0..n).fold(point(s.clone()), |p, _| p.mul(x, s))
}

fn factorial(n: i64) -> Z {
    (1..=n).fold(z(1), |f, k| f * z(k))
}

/// `(x/2)^ν/Γ(ν+1) · Σ (±x²/4)^k / (k! (ν+1)_k)`: `J_ν` (minus) or `I_ν` (plus).
fn first_kind(nu: &I, x: &I, modified: bool, s: &Z) -> Option<I> {
    in_range(x, s)?;
    in_range(nu, s)?;
    let half = x.over(&z(2));
    let q = half.mul(&half, s);
    let y = if modified { q } else { q.neg() };
    let front = match as_integer(nu, s) {
        Some(n) if n < 0 => {
            let v = first_kind(&nu.neg(), x, modified, s)?;
            return Some(if modified || n % 2 == 0 { v } else { v.neg() });
        }
        Some(n) => power(&half, n, s).over(&factorial(n)),
        None => {
            if !x.0.is_positive() {
                return None;
            }
            exp(&nu.mul(&ln(&half, s)?, s), s)?.div(&gamma(&nu.add(&point(s.clone())), s)?, s)?
        }
    };
    // k(ν + k) increases once k > |ν|
    let from = (nu.norm().div_rem(s)?.0.to_i128()? + 1) as i64;
    let series = sum(point(s.clone()), &y, s, from, |k| nu.add(&integer(k, s)).times(k), |_, t| t.clone(), |_| 1)?;
    Some(front.mul(&series, s))
}

pub(super) fn bessel(kind: &str, nu: &I, x: &I, s: &Z) -> Option<I> {
    match kind {
        "J" => return first_kind(nu, x, false, s),
        "I" => return first_kind(nu, x, true, s),
        _ => {}
    }
    if !x.0.is_positive() {
        return None;
    }
    let modified = kind == "K";
    let p = pi(s)?;
    let Some(n) = as_integer(nu, s) else {
        let (sn, cs) = trig(&p.mul(nu, s), s)?;
        let (a, b) = (first_kind(nu, x, modified, s)?, first_kind(&nu.neg(), x, modified, s)?);
        return if modified {
            Some(p.over(&z(2)).mul(&b.add(&a.neg()).div(&sn, s)?, s))
        } else {
            a.mul(&cs, s).add(&b.neg()).div(&sn, s)
        };
    };
    if n < 0 {
        let v = bessel(kind, &nu.neg(), x, s)?;
        return Some(if modified || n % 2 == 0 { v } else { v.neg() });
    }
    let half = x.over(&z(2));
    let q = half.mul(&half, s);
    let y = if modified { q.clone() } else { q.neg() };
    let two_gamma = euler_gamma(s)?.times(2);
    // (ψ(k+1) + ψ(n+k+1)) t_k with ψ(m+1) = H_m − γ; |ψ + ψ| ≤ 2(n+k+1) and doubles at most per step
    let harmonic = |m: i64| (1..=m).fold(point(z(0)), |h, j| h.add(&point(s.clone()).over(&z(j))));
    let hs = std::cell::RefCell::new((0i64, harmonic(0).add(&harmonic(n))));
    let weigh = |k: i64, t: &I| {
        let mut h = hs.borrow_mut();
        while h.0 < k {
            let j = h.0 + 1;
            let step = point(s.clone()).over(&z(j)).add(&point(s.clone()).over(&z(n + j)));
            *h = (j, h.1.add(&step));
        }
        t.mul(&h.1.add(&two_gamma.neg()), s)
    };
    let first = point(s.clone()).over(&factorial(n));
    let series = sum(first, &y, s, 1, |k| integer(k * (n + k), s), weigh, |k| 2 * (n + k + 1))?;
    let up = power(&half, n, s);
    let series = series.mul(&up, s);
    // Σ_{k<n} (n−k−1)!/k! (±q)^k / (x/2)^n
    let mut finite = point(z(0));
    let finite_y = if modified { q.neg() } else { q };
    let mut pw = point(s.clone());
    for k in 0..n {
        let f = factorial(n - k - 1);
        finite = finite.add(&I(pw.0.clone() * f.clone(), pw.1.clone() * f).over(&factorial(k)));
        pw = pw.mul(&finite_y, s);
    }
    let finite = if n == 0 { finite } else { finite.div(&up, s)? };
    let log = ln(&half, s)?.mul(&first_kind(nu, x, modified, s)?, s);
    if modified {
        // K_n = ½F + (−1)^{n+1} ln(x/2) I_n + (−1)^n ½S
        let rest = series.over(&z(2)).add(&log.neg());
        Some(finite.over(&z(2)).add(&if n % 2 == 0 { rest } else { rest.neg() }))
    } else {
        // πY_n = 2 ln(x/2) J_n − F − S
        log.times(2).add(&finite.neg()).add(&series.neg()).div(&p, s)
    }
}

/// `Ai`, `Bi` or a derivative, from the two Maclaurin solutions `f`, `g` of `y'' = x y`.
pub(super) fn airy(second: bool, derivative: bool, x: &I, s: &Z) -> Option<I> {
    in_range(x, s)?;
    let one = point(s.clone());
    let x2 = x.mul(x, s);
    let x3 = x2.mul(x, s);
    let plain = |_: i64, t: &I| t.clone();
    let (f, g) = if derivative {
        // f' = x²/2 · Σ x^{3k}/Π (3j)(3j+2);  g' = Σ x^{3k}/Π (3j−2)(3j)
        (
            sum(x2.over(&z(2)), &x3, s, 1, |k| integer(3 * k * (3 * k + 2), s), plain, |_| 1)?,
            sum(one.clone(), &x3, s, 1, |k| integer((3 * k - 2) * 3 * k, s), plain, |_| 1)?,
        )
    } else {
        (
            sum(one.clone(), &x3, s, 1, |k| integer((3 * k - 1) * 3 * k, s), plain, |_| 1)?,
            sum(x.clone(), &x3, s, 1, |k| integer(3 * k * (3 * k + 1), s), plain, |_| 1)?,
        )
    };
    let third = one.over(&z(3));
    let ln3 = ln(&one.times(3), s)?;
    let c1 = exp(&ln3.times(-2).over(&z(3)), s)?.div(&gamma(&third.times(2), s)?, s)?;
    let c2 = exp(&ln3.neg().over(&z(3)), s)?.div(&gamma(&third, s)?, s)?;
    let (a, b) = (c1.mul(&f, s), c2.mul(&g, s));
    Some(if second { a.add(&b).mul(&sqrt(&one.times(3), s)?, s) } else { a.add(&b.neg()) })
}
