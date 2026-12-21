//! Numerical evaluation of special functions to ~1e-13..1e-15 relative accuracy on the real line.
//!
//! Includes Gamma/Beta/Digamma, Riemann Zeta, complementary/inverse error functions,
//! sine/cosine/exponential/logarithmic integrals, Fresnel integrals, Bessel functions (J, Y, I, K),
//! Lambert W (branches 0 and -1), Airy functions (Ai, Bi), complete elliptic integrals (K, E),
//! and the polylogarithm Li_s(x) for |x| <= 1.
#![allow(
    // Dense numeric kernels index several arrays in lock-step; recursive symbolic helpers
    // thread context through many parameters.
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::only_used_in_recursion,
    clippy::question_mark
)]

use std::f64::consts::{E, FRAC_2_SQRT_PI, FRAC_PI_2, LN_2, PI};
use std::sync::OnceLock;

/// Euler-Mascheroni constant γ.
pub const EULER_GAMMA: f64 = std::f64::consts::EULER_GAMMA;

const DOMAIN_ERR: &str = "Gerçel tanım kümesi dışında";
const OVERFLOW_ERR: &str = "Sayısal taşma";

// Minimal complex arithmetic helper for continued fractions (Si/Ci, Fresnel, Bessel J/Y).
#[derive(Clone, Copy, Debug)]
struct C64 {
    re: f64,
    im: f64,
}

impl C64 {
    const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn add(self, o: Self) -> Self {
        Self::new(self.re + o.re, self.im + o.im)
    }
    fn sub(self, o: Self) -> Self {
        Self::new(self.re - o.re, self.im - o.im)
    }
    fn mul(self, o: Self) -> Self {
        Self::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }
    fn inv(self) -> Self {
        // Overflow-safe reciprocal via Smith's formula
        if self.re.abs() >= self.im.abs() {
            let r = self.im / self.re;
            let d = self.re + self.im * r;
            Self::new(1.0 / d, -r / d)
        } else {
            let r = self.re / self.im;
            let d = self.im + self.re * r;
            Self::new(r / d, -1.0 / d)
        }
    }
    fn div(self, o: Self) -> Self {
        self.mul(o.inv())
    }
}

/// Accurate `sin(pi * x)` with range reduction to avoid precision loss at large `|x|`.
fn sin_pi(x: f64) -> f64 {
    let m = x.floor();
    let f = x - m;
    if f == 0.0 {
        return 0.0;
    }
    let s = if f <= 0.5 {
        (PI * f).sin()
    } else {
        (PI * (1.0 - f)).sin()
    };
    let parity = (m % 2.0).abs();
    if parity > 0.5 { -s } else { s }
}

/// Accurate `cos(pi * x)` with range reduction.
fn cos_pi(x: f64) -> f64 {
    sin_pi(x + 0.5)
}

/// Accurate `cot(pi * x) = cos(pi * x) / sin(pi * x)` for non-integer `x`.
fn cot_pi(x: f64) -> f64 {
    let f = x - x.floor();
    if f == 0.5 {
        0.0
    } else if f < 0.5 {
        1.0 / (PI * f).tan()
    } else {
        -1.0 / (PI * (1.0 - f)).tan()
    }
}

fn is_non_positive_int(x: f64) -> bool {
    x <= 0.0 && x.fract() == 0.0
}

// ============================================================================
// Gamma, Log-Gamma, Beta, Digamma
// ============================================================================

const LANCZOS_G: f64 = 7.0;
const LANCZOS_COEFFS: [f64; 9] = [
    0.999_999_999_999_809_9,
    676.520_368_121_885_1,
    -1_259.139_216_722_402_8,
    771.323_428_777_653_1,
    -176.615_029_162_140_6,
    12.507_343_278_686_905,
    -0.138_571_095_265_720_12,
    9.984_369_578_019_572e-6,
    1.505_632_735_149_311_6e-7,
];

fn lgamma_pos(x: f64) -> f64 {
    let z = x - 1.0;
    let mut sum = LANCZOS_COEFFS[0];
    for (i, &c) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        sum += c / (z + i as f64);
    }
    let t = z + LANCZOS_G + 0.5;
    0.5 * (2.0 * PI).ln() + (z + 0.5) * t.ln() - t + sum.ln()
}

/// Natural log of `|Γ(x)|`. Returns `Err` at non-positive integer poles.
pub fn lgamma(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if is_non_positive_int(x) {
        return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if x < 0.5 {
        let s = sin_pi(x).abs();
        let val = PI.ln() - s.ln() - lgamma_pos(1.0 - x);
        if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
    } else {
        let val = lgamma_pos(x);
        if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
    }
}

/// Returns `(ln|Γ(x)|, sign(Γ(x)))`.
fn lgamma_sign(x: f64) -> Result<(f64, f64), String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if is_non_positive_int(x) {
        return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if x > 0.0 {
        Ok((lgamma(x)?, 1.0))
    } else {
        let s = sin_pi(x);
        let sign = if s < 0.0 { -1.0 } else { 1.0 };
        let val = PI.ln() - s.abs().ln() - lgamma_pos(1.0 - x);
        Ok((val, sign))
    }
}

/// Euler Gamma function `Γ(x)` for real `x` (Lanczos + reflection for negatives).
pub fn gamma(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if is_non_positive_int(x) {
        return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    // Exact integer factorials up to 22! (fit cleanly in f64)
    if (1.0..=23.0).contains(&x) && x.fract() == 0.0 {
        let n = x as u64;
        let mut acc = 1.0_f64;
        for k in 2..n {
            acc *= k as f64;
        }
        return Ok(acc);
    }
    if x < 0.5 {
        let s = sin_pi(x);
        if 1.0 - x > 171.6 {
            // |Γ(1 - x)| overflows while sin(pi*x) != 0 -> Γ(x) underflows to 0
            return Ok(0.0);
        }
        let g1 = gamma(1.0 - x)?;
        let res = PI / (s * g1);
        return if res.is_finite() { Ok(res) } else { Err(OVERFLOW_ERR.into()) };
    }
    if x > 171.624_376_956_302_7 {
        return Err(OVERFLOW_ERR.into());
    }
    let z = x - 1.0;
    let mut sum = LANCZOS_COEFFS[0];
    for (i, &c) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        sum += c / (z + i as f64);
    }
    let t = z + LANCZOS_G + 0.5;
    let res = if x > 140.0 {
        let half = t.powf(0.5 * (z + 0.5));
        (2.0 * PI).sqrt() * half * (-t).exp() * half * sum
    } else {
        (2.0 * PI).sqrt() * t.powf(z + 0.5) * (-t).exp() * sum
    };
    if res.is_finite() { Ok(res) } else { Err(OVERFLOW_ERR.into()) }
}

/// Euler Beta function `B(a, b) = Γ(a) Γ(b) / Γ(a + b)`.
pub fn beta(a: f64, b: f64) -> Result<f64, String> {
    if !a.is_finite() || !b.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if is_non_positive_int(a) || is_non_positive_int(b) {
        return Err("Beta fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if is_non_positive_int(a + b) {
        // Numerator is finite, denominator has a pole -> 0
        return Ok(0.0);
    }
    if a > 0.0 && b > 0.0 && a + b < 140.0 {
        let ga = gamma(a)?;
        let gb = gamma(b)?;
        let gab = gamma(a + b)?;
        let res = ga * (gb / gab);
        if res.is_finite() {
            return Ok(res);
        }
    }
    let (la, sa) = lgamma_sign(a)?;
    let (lb, sb) = lgamma_sign(b)?;
    let (lab, sab) = lgamma_sign(a + b)?;
    let res = (sa * sb * sab) * (la + lb - lab).exp();
    if res.is_finite() { Ok(res) } else { Err(OVERFLOW_ERR.into()) }
}

/// Generalized binomial coefficient `C(n, k)` for real `n` and `k`.
pub fn binomial_real(n: f64, k: f64) -> Result<f64, String> {
    if !n.is_finite() || !k.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    // Non-negative integer k
    if k >= 0.0 && k.fract() == 0.0 {
        let ki = k as u64;
        if ki == 0 {
            return Ok(1.0);
        }
        if n >= 0.0 && n.fract() == 0.0 && n < (1u64 << 53) as f64 {
            let ni = n as u64;
            if ki > ni {
                return Ok(0.0);
            }
            if let Some(exact) = crate::number_theory::binomial(ni, ki) {
                return Ok(exact as f64);
            }
            let res = (lgamma(n + 1.0)? - lgamma(k + 1.0)? - lgamma(n - k + 1.0)?).exp();
            return if res.is_finite() { Ok(res) } else { Err(OVERFLOW_ERR.into()) };
        }
        // Direct falling product for moderate integer k (exact for negative integer n too)
        if ki <= 1000 {
            let mut acc = 1.0_f64;
            for j in 0..ki {
                acc *= (n - j as f64) / (j + 1) as f64;
            }
            return if acc.is_finite() { Ok(acc) } else { Err(OVERFLOW_ERR.into()) };
        }
    }
    // Negative integer k: denominator Γ(k+1) has a pole
    if k < 0.0 && k.fract() == 0.0 {
        if n >= 0.0 || n.fract() != 0.0 {
            return Ok(0.0);
        }
        // Both n and k are negative integers: if n - k >= 0 (i.e., k <= n < 0),
        // analytic continuation gives (-1)^(n - k) * C(-k - 1, n - k), else 0.
        let diff = n - k;
        if diff < 0.0 {
            return Ok(0.0);
        }
        let sign = if (diff as i64) % 2 == 0 { 1.0 } else { -1.0 };
        return Ok(sign * binomial_real(-k - 1.0, diff)?);
    }
    // Real k: if n - k is a negative integer while n is not, denominator Γ(n-k+1) is a pole -> 0
    if is_non_positive_int(n - k + 1.0) && !is_non_positive_int(n + 1.0) {
        return Ok(0.0);
    }
    if is_non_positive_int(n + 1.0) {
        return Err("Binom katsayısı bu değerlerde tanımsızdır".into());
    }
    let (ln1, sn1) = lgamma_sign(n + 1.0)?;
    let (lk1, sk1) = lgamma_sign(k + 1.0)?;
    let (lnk1, snk1) = lgamma_sign(n - k + 1.0)?;
    let res = (sn1 * sk1 * snk1) * (ln1 - lk1 - lnk1).exp();
    if res.is_finite() { Ok(res) } else { Err(OVERFLOW_ERR.into()) }
}

/// Digamma function `ψ(x) = Γ'(x) / Γ(x)` via reflection + recurrence + Bernoulli asymptotics.
pub fn digamma(mut x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if is_non_positive_int(x) {
        return Err("Digamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    let mut result = 0.0;
    if x < 0.5 {
        result -= PI * cot_pi(x);
        x = 1.0 - x;
    }
    while x < 10.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    // -sum_{k=1}^8 B_{2k} / (2k * x^{2k})
    const C: [f64; 8] = [
        -1.0 / 12.0,
        1.0 / 120.0,
        -1.0 / 252.0,
        1.0 / 240.0,
        -1.0 / 132.0,
        691.0 / 32_760.0,
        -1.0 / 12.0,
        3617.0 / 8_160.0,
    ];
    let poly = C[0]
        + inv2
            * (C[1]
                + inv2
                    * (C[2]
                        + inv2
                            * (C[3]
                                + inv2
                                    * (C[4]
                                        + inv2 * (C[5] + inv2 * (C[6] + inv2 * C[7]))))));
    result += x.ln() - 0.5 * inv + inv2 * poly;
    if result.is_finite() { Ok(result) } else { Err(OVERFLOW_ERR.into()) }
}

/// Polygamma function `ψ^(n)(x) = d^n/dx^n ψ(x)` for non-negative integer `n` and real `x`
/// away from non-positive integers.
pub fn polygamma(n: u32, mut x: f64) -> Result<f64, String> {
    if n == 0 {
        return digamma(x);
    }
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if is_non_positive_int(x) {
        return Err("Poligamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if n > 20 {
        return Err("Poligamma mertebesi desteklenen aralığın dışında (0..=20)".into());
    }

    // Reflection for x < 0.5:
    // ψ^(n)(x) = (-1)^n ψ^(n)(1 - x) - π * d^n/dx^n [cot(π x)]
    // where d^n/dx^n [cot(π x)] = π^n * P_n(cot(π x)),
    // P_0(t) = t, P_{k+1}(t) = -(1 + t^2) * P'_k(t).
    if x < 0.5 {
        let reflected = polygamma(n, 1.0 - x)?;
        let sign = if n.is_multiple_of(2) { 1.0 } else { -1.0 };
        let mut coeffs = vec![0.0_f64, 1.0_f64]; // P_0(t) = t
        for _ in 0..n {
            let deg = coeffs.len() - 1;
            let mut next = vec![0.0_f64; deg + 2];
            for k in 1..=deg {
                let dk = (k as f64) * coeffs[k];
                // -(1 + t^2) * dk * t^(k-1)
                next[k - 1] -= dk;
                next[k + 1] -= dk;
            }
            coeffs = next;
        }
        let t = cot_pi(x);
        let mut p_val = 0.0_f64;
        for &c in coeffs.iter().rev() {
            p_val = p_val * t + c;
        }
        let val = sign * reflected - PI.powi((n + 1) as i32) * p_val;
        return if val.is_finite() {
            Ok(val)
        } else {
            Err(OVERFLOW_ERR.into())
        };
    }

    let mut n_fact = 1.0_f64;
    for k in 2..=n {
        n_fact *= k as f64;
    }
    let sign = if n.is_multiple_of(2) { -1.0 } else { 1.0 }; // (-1)^(n+1)
    let x_min = (12.0_f64).max(n as f64 + 8.0);
    let mut sum = 0.0_f64;
    while x < x_min {
        sum += sign * n_fact / x.powi((n + 1) as i32);
        x += 1.0;
    }

    // Asymptotic expansion:
    // ψ^(n)(x) ~ (-1)^(n+1) [ (n-1)!/x^n + n!/(2 x^(n+1)) + sum_{k>=1} B_{2k} * (2k+n-1)!/((2k)! x^(2k+n)) ]
    let nm1_fact = n_fact / (n as f64);
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    let base = nm1_fact * inv.powi(n as i32);
    let mut asymp = base * (1.0 + 0.5 * (n as f64) * inv);

    const B2K: [f64; 8] = [
        1.0 / 6.0,
        -1.0 / 30.0,
        1.0 / 42.0,
        -1.0 / 30.0,
        5.0 / 66.0,
        -691.0 / 2730.0,
        7.0 / 6.0,
        -3617.0 / 510.0,
    ];
    let mut binom_coeff = 1.0_f64; // (2k+n-1)! / ((2k)! * (n-1)!)
    let mut inv_pow = 1.0_f64;
    let mut prev_abs = f64::INFINITY;
    for (idx, &b2k) in B2K.iter().enumerate() {
        let k = (idx + 1) as f64;
        let two_k = 2.0 * k;
        binom_coeff *= (two_k + (n as f64) - 2.0) * (two_k + (n as f64) - 1.0)
            / ((two_k - 1.0) * two_k);
        inv_pow *= inv2;
        let term = b2k * binom_coeff * base * inv_pow;
        let abs_t = term.abs();
        if abs_t > prev_abs {
            break;
        }
        asymp += term;
        prev_abs = abs_t;
        if abs_t <= 1e-16 * asymp.abs() {
            break;
        }
    }

    let val = sum + sign * asymp;
    if val.is_finite() {
        Ok(val)
    } else {
        Err(OVERFLOW_ERR.into())
    }
}

// ============================================================================
// Riemann Zeta & Dirichlet Eta
// ============================================================================

/// Borwein's algorithm (n = 22) weights `e_k = (d_n - d_k) / d_n` computed exactly in `u128`.
fn borwein_weights() -> &'static [f64; 22] {
    static WEIGHTS: OnceLock<[f64; 22]> = OnceLock::new();
    WEIGHTS.get_or_init(|| {
        const N: usize = 22;
        let mut d = [0_u128; N + 1];
        let mut term: u128 = 1;
        d[0] = 1;
        for i in 1..=N {
            // c_i = c_{i-1} * 4 * (N + i - 1) * (N - i + 1) / ((2*i - 1) * (2*i))
            let num = term * 4 * (N + i - 1) as u128 * (N - i + 1) as u128;
            let den = (2 * i - 1) as u128 * (2 * i) as u128;
            term = num / den;
            d[i] = d[i - 1] + term;
        }
        let dn = d[N];
        let dn_f = dn as f64;
        let mut out = [0.0_f64; N];
        for k in 0..N {
            out[k] = (dn - d[k]) as f64 / dn_f;
        }
        out
    })
}

/// Dirichlet eta function `η(s) = sum_{k>=1} (-1)^{k-1} / k^s` for `s >= 0` via Borwein's algorithm.
fn dirichlet_eta_nonneg(s: f64) -> f64 {
    let w = borwein_weights();
    let mut sum = 0.0_f64;
    for (k, &wk) in w.iter().enumerate() {
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        sum += sign * wk * ((k + 1) as f64).powf(-s);
    }
    sum
}

/// Riemann zeta function `ζ(s)` for real `s != 1`, including negative values via the functional equation.
pub fn zeta(s: f64) -> Result<f64, String> {
    if !s.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if s == 1.0 {
        return Err("Riemann zeta fonksiyonu s = 1 noktasında tanımsızdır".into());
    }
    if s == 0.0 {
        return Ok(-0.5);
    }
    if s > 55.0 {
        return Ok(1.0 + 2.0_f64.powf(-s) + 3.0_f64.powf(-s));
    }
    if s > 0.0 {
        let eta = dirichlet_eta_nonneg(s);
        // 1 - 2^(1-s) = -expm1((1-s)*ln(2)), accurate even very close to s = 1
        let denom = -((1.0 - s) * LN_2).exp_m1();
        if denom == 0.0 {
            return Err("Riemann zeta fonksiyonu s = 1 noktasında tanımsızdır".into());
        }
        let val = eta / denom;
        return if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) };
    }
    // Negative s: trivial zeros at negative even integers
    if s.fract() == 0.0 && (s as i64) % 2 == 0 {
        return Ok(0.0);
    }
    // Functional equation: ζ(s) = 2^s * π^(s-1) * sin(π*s/2) * Γ(1 - s) * ζ(1 - s)
    let sin_half = sin_pi(0.5 * s);
    let z1 = zeta(1.0 - s)?;
    if 1.0 - s < 140.0 {
        let g1 = gamma(1.0 - s)?;
        let val = 2.0_f64.powf(s) * PI.powf(s - 1.0) * sin_half * g1 * z1;
        return if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) };
    }
    let log_mag = s * LN_2 + (s - 1.0) * PI.ln() + lgamma(1.0 - s)? + z1.ln();
    let val = sin_half * log_mag.exp();
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

// ============================================================================
// Error Functions: erf, erfc (tail-accurate), erfinv
// ============================================================================

/// Error function `erf(x)` to ~1e-15 accuracy.
pub fn erf(x: f64) -> f64 {
    crate::stats::erf(x)
}

/// Complementary error function `erfc(x) = 1 - erf(x)`, accurate in the tails (`x >> 1`).
pub fn erfc(x: f64) -> Result<f64, String> {
    if x.is_nan() {
        return Err(DOMAIN_ERR.into());
    }
    if x.is_infinite() {
        return Ok(if x.is_sign_positive() { 0.0 } else { 2.0 });
    }
    if x == 0.0 {
        return Ok(1.0);
    }
    if x < 0.0 {
        return Ok(2.0 - erfc(-x)?);
    }
    if x < 1.2 {
        return Ok(1.0 - erf(x));
    }
    if x > 27.3 {
        return Ok(0.0);
    }
    // Modified Lentz on Laplace continued fraction:
    // erfc(x) = (exp(-x^2) / sqrt(pi)) * (1 / (x + (1/2)/(x + 1/(x + (3/2)/(x + ...)))))
    const TINY: f64 = 1e-30;
    let mut f = x;
    let mut c = f;
    let mut d = 0.0_f64;
    for k in 1..200 {
        let a = 0.5 * k as f64;
        d = x + a * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = x + a / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < 1e-16 {
            break;
        }
    }
    Ok((-x * x).exp() / (PI.sqrt() * f))
}

/// Imaginary error function `erfi(x) = -i * erf(i*x) = (2/sqrt(pi)) * ∫_0^x e^(t^2) dt`.
pub fn erfi(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    let sign = x.signum();
    let ax = x.abs();
    if ax <= 7.0 {
        // Strictly positive Taylor series: zero cancellation, full f64 accuracy.
        let x2 = ax * ax;
        let mut fact_term = ax;
        let mut sum = ax;
        for n in 1..200 {
            fact_term *= x2 / (n as f64);
            let term = fact_term / (2 * n + 1) as f64;
            sum += term;
            if term <= 1e-16 * sum {
                break;
            }
        }
        let val = sign * FRAC_2_SQRT_PI * sum;
        return if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) };
    }
    if ax > 26.63 {
        return Err(OVERFLOW_ERR.into());
    }
    // Asymptotic expansion: erfi(x) ~ (e^(x^2) / (sqrt(pi) * x)) * sum_{k>=0} (2k-1)!! / (2 x^2)^k
    let inv_2x2 = 0.5 / (ax * ax);
    let mut term = 1.0_f64;
    let mut sum = 1.0_f64;
    for k in 1..100 {
        let next = term * ((2 * k - 1) as f64) * inv_2x2;
        if next > term {
            break;
        }
        term = next;
        sum += term;
        if term <= 1e-16 * sum {
            break;
        }
    }
    let val = if ax <= 26.0 {
        sign * (ax * ax).exp() * sum / (PI.sqrt() * ax)
    } else {
        sign * (ax * ax + (sum / (PI.sqrt() * ax)).ln()).exp()
    };
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

/// Inverse error function `erfinv(y)` for `-1 < y < 1`, refined with Halley's method to ~1e-15.
pub fn erfinv(y: f64) -> Result<f64, String> {
    if !y.is_finite() || y.abs() >= 1.0 {
        return Err(DOMAIN_ERR.into());
    }
    if y == 0.0 {
        return Ok(0.0);
    }
    let sign = y.signum();
    let ay = y.abs();
    // Initial guess via Acklam's normal quantile (preserving precision in the tail 1 - ay)
    let mut x = if ay <= 0.75 {
        let p = 0.5 * (1.0 + ay);
        crate::stats::normal_quantile(p, 0.0, 1.0) / std::f64::consts::SQRT_2
    } else {
        let q = 0.5 * (1.0 - ay);
        -crate::stats::normal_quantile(q, 0.0, 1.0) / std::f64::consts::SQRT_2
    };
    // 3 Halley iterations give full f64 machine precision
    for _ in 0..4 {
        let deriv = FRAC_2_SQRT_PI * (-x * x).exp();
        let err = if ay <= 0.75 {
            erf(x) - ay
        } else {
            (1.0 - ay) - erfc(x)?
        };
        let u = err / deriv;
        let step = u / (1.0 + x * u);
        x -= step;
        if step.abs() <= 1e-15 * x.abs().max(1e-30) {
            break;
        }
    }
    Ok(sign * x)
}

// ============================================================================
// Sine, Cosine, Exponential, and Logarithmic Integrals: Si, Ci, Ei, E1, li
// ============================================================================

/// Computes `e^(i*x) * E_1(i*x) = f(x) + i*g(x)` via the contracted Laguerre continued fraction
/// for `x > 0` (used for `x > 4.0`).
fn sici_aux_cf(x: f64) -> (f64, f64) {
    // e^z E_1(z) = 1 / (z + 1 - 1^2/(z + 3 - 2^2/(z + 5 - ...))) at z = i*x
    const TINY: f64 = 1e-30;
    let z = C64::new(0.0, x);
    let b0 = z.add(C64::new(1.0, 0.0));
    let mut f = b0;
    let mut c = f;
    let mut d = C64::new(0.0, 0.0);
    for k in 1..200 {
        let ak = -((k * k) as f64);
        let bk = C64::new((2 * k + 1) as f64, x);
        d = bk.add(d.scale(ak));
        if d.abs() < TINY {
            d = C64::new(TINY, 0.0);
        }
        c = bk.add(c.inv().scale(ak));
        if c.abs() < TINY {
            c = C64::new(TINY, 0.0);
        }
        d = d.inv();
        let delta = c.mul(d);
        f = f.mul(delta);
        if delta.sub(C64::new(1.0, 0.0)).abs() < 1e-16 {
            break;
        }
    }
    let val = f.inv();
    // e^(ix) E_1(ix) = f(x) + i*(-g(x))? Check!
    // E_1(ix) = -Ci(x) + i*(Si(x) - pi/2)
    // Wait: let's verify! E_1(ix) = int_x^inf (e^{-it}/t) dt = -Ci(x) - i*(pi/2 - Si(x)).
    // Multiply by e^{ix} = cos(x) + i*sin(x):
    // e^{ix} E_1(ix) = (-Ci cos + (pi/2 - Si) sin) + i*(-Ci sin - (pi/2 - Si) cos)
    // Recall f = (pi/2 - Si)*cos + Ci*sin, g = (pi/2 - Si)*sin - Ci*cos:
    // So e^{ix} E_1(ix) = g(x) - i*f(x)!
    // Check x -> inf: e^{ix} E_1(ix) ~ 1/(ix) + (-1)/(ix)^2 = 1/x^2 - i/x -> g ~ 1/x^2, f ~ 1/x!
    (-val.im, val.re)
}

/// Sine integral `Si(x) = ∫_0^x (sin t / t) dt`.
pub fn si(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        if x.is_infinite() {
            return Ok(x.signum() * FRAC_PI_2);
        }
        return Err(DOMAIN_ERR.into());
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    let sign = x.signum();
    let ax = x.abs();
    if ax <= 4.0 {
        let x2 = ax * ax;
        let mut fact_term = ax;
        let mut sum = ax;
        for k in 1..60 {
            let m = (2 * k + 1) as f64;
            fact_term *= -x2 / ((2 * k) as f64 * m);
            let term = fact_term / m;
            sum += term;
            if term.abs() <= 1e-16 * sum.abs() {
                break;
            }
        }
        return Ok(sign * sum);
    }
    let (f, g) = sici_aux_cf(ax);
    Ok(sign * (FRAC_PI_2 - f * ax.cos() - g * ax.sin()))
}

/// Cosine integral `Ci(x) = γ + ln(x) + ∫_0^x ((cos t - 1) / t) dt` for `x > 0`.
pub fn ci(x: f64) -> Result<f64, String> {
    if !x.is_finite() || x <= 0.0 {
        return Err(DOMAIN_ERR.into());
    }
    if x <= 4.0 {
        let x2 = x * x;
        let mut fact_term = 1.0_f64;
        let mut sum = 0.0_f64;
        for k in 1..60 {
            let m = (2 * k) as f64;
            fact_term *= -x2 / ((2 * k - 1) as f64 * m);
            let term = fact_term / m;
            sum += term;
            if term.abs() <= 1e-16 * (sum.abs() + 1.0) {
                break;
            }
        }
        return Ok(EULER_GAMMA + x.ln() + sum);
    }
    let (f, g) = sici_aux_cf(x);
    Ok(f * x.sin() - g * x.cos())
}

/// Exponential integral `E_1(x) = ∫_x^∞ (e^{-t} / t) dt` for `x > 0`.
pub fn e1(x: f64) -> Result<f64, String> {
    if !x.is_finite() || x <= 0.0 {
        return Err(DOMAIN_ERR.into());
    }
    if x <= 1.0 {
        let mut fact_term = 1.0_f64;
        let mut sum = 0.0_f64;
        for k in 1..50 {
            fact_term *= -x / (k as f64);
            let term = fact_term / (k as f64);
            sum += term;
            if term.abs() <= 1e-16 * (sum.abs() + 1.0) {
                break;
            }
        }
        return Ok(-EULER_GAMMA - x.ln() - sum);
    }
    if x > 710.0 {
        return Ok(0.0);
    }
    // Contracted continued fraction: E_1(x) = exp(-x) / (x + 1 - 1^2/(x + 3 - 2^2/(x + 5 - ...)))
    const TINY: f64 = 1e-30;
    let mut f = x + 1.0;
    let mut c = f;
    let mut d = 0.0_f64;
    for k in 1..200 {
        let ak = -((k * k) as f64);
        let bk = x + (2 * k + 1) as f64;
        d = bk + ak * d;
        if d.abs() < TINY {
            d = TINY;
        }
        c = bk + ak / c;
        if c.abs() < TINY {
            c = TINY;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < 1e-16 {
            break;
        }
    }
    Ok((-x).exp() / f)
}

/// Exponential integral `Ei(x) = PV ∫_{-∞}^x (e^t / t) dt` for `x != 0`.
pub fn ei(x: f64) -> Result<f64, String> {
    if !x.is_finite() || x == 0.0 {
        return Err(DOMAIN_ERR.into());
    }
    if x < 0.0 {
        return Ok(-e1(-x)?);
    }
    if x <= 40.0 {
        let mut fact_term = 1.0_f64;
        let mut sum = 0.0_f64;
        for k in 1..200 {
            fact_term *= x / (k as f64);
            let term = fact_term / (k as f64);
            sum += term;
            if term <= 1e-16 * sum {
                break;
            }
        }
        return Ok(EULER_GAMMA + x.ln() + sum);
    }
    // Asymptotic expansion: Ei(x) ~ (e^x / x) * sum_{k>=0} k! / x^k
    let mut term = 1.0_f64;
    let mut sum = 1.0_f64;
    for k in 1..100 {
        let next = term * (k as f64) / x;
        if next > term {
            break;
        }
        term = next;
        sum += term;
        if term <= 1e-16 * sum {
            break;
        }
    }
    let val = (x.exp() / x) * sum;
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

/// Logarithmic integral `li(x) = PV ∫_0^x dt / ln(t) = Ei(ln x)` for `x >= 0, x != 1`.
pub fn li(x: f64) -> Result<f64, String> {
    if !x.is_finite() || x < 0.0 || x == 1.0 {
        return Err(DOMAIN_ERR.into());
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    ei(x.ln())
}

// ============================================================================
// Fresnel Integrals: S(x) and C(x) (DLMF/SciPy/SymPy normalization: pi/2 * t^2)
// ============================================================================

/// Returns `(S(x), C(x))` where `S(x) = ∫_0^x sin(pi*t^2/2) dt`, `C(x) = ∫_0^x cos(pi*t^2/2) dt`.
pub fn fresnel_sc(x: f64) -> Result<(f64, f64), String> {
    if !x.is_finite() {
        if x.is_infinite() {
            let s = 0.5 * x.signum();
            return Ok((s, s));
        }
        return Err(DOMAIN_ERR.into());
    }
    if x == 0.0 {
        return Ok((0.0, 0.0));
    }
    let sign = x.signum();
    let ax = x.abs();
    if ax <= 1.6 {
        let t = FRAC_PI_2 * ax * ax;
        let t2 = t * t;
        // C(x) = x * sum_{n>=0} (-1)^n t^(2n) / ((2n)! * (4n+1))
        let mut c_fact = 1.0_f64;
        let mut c_sum = 1.0_f64;
        for n in 1..40 {
            c_fact *= -t2 / ((2 * n - 1) as f64 * (2 * n) as f64);
            let term = c_fact / (4 * n + 1) as f64;
            c_sum += term;
            if term.abs() <= 1e-16 * c_sum.abs() {
                break;
            }
        }
        // S(x) = x * t * sum_{n>=0} (-1)^n t^(2n) / ((2n+1)! * (4n+3))
        let mut s_fact = t;
        let mut s_sum = t / 3.0;
        for n in 1..40 {
            s_fact *= -t2 / ((2 * n) as f64 * (2 * n + 1) as f64);
            let term = s_fact / (4 * n + 3) as f64;
            s_sum += term;
            if term.abs() <= 1e-16 * s_sum.abs() {
                break;
            }
        }
        return Ok((sign * ax * s_sum, sign * ax * c_sum));
    }
    // Complex continued fraction for F(z) = sqrt(pi) * e^(z^2) * erfc(z)
    // at z = (sqrt(pi)/2)*(1 - i)*ax, so z^2 = -i*(pi/2)*ax^2:
    // F(z) = z / (z^2 + 1/2 - (1/2*1)/(z^2 + 5/2 - (3/2*2)/(z^2 + 9/2 - ...)))
    const TINY: f64 = 1e-30;
    let theta = FRAC_PI_2 * ax * ax;
    let z = C64::new(0.5 * PI.sqrt() * ax, -0.5 * PI.sqrt() * ax);
    let z2 = C64::new(0.0, -theta);
    let b0 = z2.add(C64::new(0.5, 0.0));
    let mut f = b0;
    let mut c = f;
    let mut d = C64::new(0.0, 0.0);
    for k in 1..200 {
        let ak = -(k as f64) * (k as f64 - 0.5);
        let bk = z2.add(C64::new(2.0 * k as f64 + 0.5, 0.0));
        d = bk.add(d.scale(ak));
        if d.abs() < TINY {
            d = C64::new(TINY, 0.0);
        }
        c = bk.add(c.inv().scale(ak));
        if c.abs() < TINY {
            c = C64::new(TINY, 0.0);
        }
        d = d.inv();
        let delta = c.mul(d);
        f = f.mul(delta);
        if delta.sub(C64::new(1.0, 0.0)).abs() < 1e-16 {
            break;
        }
    }
    let big_f = z.div(f); // sqrt(pi) * e^(z^2) * erfc(z)
    // erfc(z) = (1/sqrt(pi)) * e^(-z^2) * big_f, e^(-z^2) = cos(theta) + i*sin(theta)
    let erfc_z = C64::new(theta.cos(), theta.sin()).mul(big_f).scale(1.0 / PI.sqrt());
    // C(ax) + i*S(ax) = ((1 + i)/2) * (1 - erfc(z))
    let w = C64::new(0.5, 0.5).mul(C64::new(1.0, 0.0).sub(erfc_z));
    Ok((sign * w.im, sign * w.re))
}

pub fn fresnel_s(x: f64) -> Result<f64, String> {
    Ok(fresnel_sc(x)?.0)
}

pub fn fresnel_c(x: f64) -> Result<f64, String> {
    Ok(fresnel_sc(x)?.1)
}

// ============================================================================
// Bessel Functions: J_v(x), Y_v(x), I_v(x), K_v(x) for real order v
// ============================================================================

/// Taylor coefficients of `1 / Γ(1 + t) = sum_{k=0}^{21} c_k t^k` via exact recurrence.
fn inv_gamma_taylor_coeffs() -> &'static [f64; 22] {
    static COEFFS: OnceLock<[f64; 22]> = OnceLock::new();
    COEFFS.get_or_init(|| {
        const M: usize = 22;
        let mut c = [0.0_f64; M];
        c[0] = 1.0;
        c[1] = EULER_GAMMA;
        let mut zetas = [0.0_f64; M];
        for m in 2..M {
            zetas[m] = zeta(m as f64).unwrap_or(1.0);
        }
        for k in 2..M {
            let mut acc = EULER_GAMMA * c[k - 1];
            for m in 2..=k {
                let sign = if m % 2 == 0 { -1.0 } else { 1.0 };
                acc += sign * zetas[m] * c[k - m];
            }
            c[k] = acc / (k as f64);
        }
        c
    })
}

/// Computes `Γ_1(μ) = (1/Γ(1-μ) - 1/Γ(1+μ)) / (2μ)` and `Γ_2(μ) = (1/Γ(1-μ) + 1/Γ(1+μ)) / 2`
/// without cancellation near `μ = 0` for `|μ| <= 0.5`.
fn gamma1_gamma2(mu: f64) -> (f64, f64) {
    let c = inv_gamma_taylor_coeffs();
    let mu2 = mu * mu;
    // 1/Γ(1+μ) = even(μ^2) + μ*odd(μ^2)
    // 1/Γ(1-μ) = even(μ^2) - μ*odd(μ^2)
    // => Γ_1(μ) = -odd(μ^2), Γ_2(μ) = even(μ^2)
    let mut even = 0.0;
    let mut odd = 0.0;
    for k in (0..c.len()).rev() {
        if k % 2 == 0 {
            even = even * mu2 + c[k];
        } else {
            odd = odd * mu2 + c[k];
        }
    }
    (-odd, even)
}

/// Computes `(J_v(x), Y_v(x), J'_v(x), Y'_v(x))` for `v >= 0` and `x > 0`
/// using Steed's algorithm (CF1 + CF2/Temme + Wronskian).
fn bessjy_pos(v: f64, x: f64) -> Result<(f64, f64, f64, f64), String> {
    const EPS: f64 = 1e-16;
    const FPMIN: f64 = 1e-300;
    const MAXIT: usize = 10_000;

    let nl = if x < 2.0 {
        (v + 0.5).floor() as i64
    } else {
        0_i64.max((v - x + 1.5).floor() as i64)
    };
    let mu = v - nl as f64;
    let mu2 = mu * mu;
    let xi = 1.0 / x;
    let xi2 = 2.0 * xi;
    let w = xi2 / PI; // Wronskian 2 / (pi * x)

    // CF1 for f = J'_v(x) / J_v(x), tracking sign of J_v(x)
    let mut isign = 1.0_f64;
    let mut h = v * xi;
    if h < FPMIN {
        h = FPMIN;
    }
    let mut b = xi2 * v;
    let mut d = 0.0_f64;
    let mut c = h;
    for _ in 1..=MAXIT {
        b += xi2;
        d = b - d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = b - 1.0 / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = c * d;
        h *= del;
        if d < 0.0 {
            isign = -isign;
        }
        if (del - 1.0).abs() < EPS {
            break;
        }
    }

    // Downward recurrence for J from v down to mu
    let mut rjl = isign * FPMIN;
    let mut rjp = h * rjl;
    let rjl1 = rjl;
    let rjp1 = rjp;
    let mut fact = v * xi;
    for _ in 0..nl {
        let rjtemp = fact * rjl + rjp;
        fact -= xi;
        rjp = fact * rjtemp - rjl;
        rjl = rjtemp;
    }
    if rjl == 0.0 {
        rjl = EPS;
    }
    let f = rjp / rjl; // J'_mu(x) / J_mu(x)

    let (rjmu, rymu, rymup, ry1);
    if x < 2.0 {
        // Temme's series for Y_mu(x) and Y_{mu+1}(x) (non-singular at mu = 0)
        let x2 = 0.5 * x;
        let pimu = PI * mu;
        let fact_pi = if pimu.abs() < 1e-12 {
            1.0
        } else {
            pimu / pimu.sin()
        };
        let d_ln = -x2.ln();
        let e_val = mu * d_ln;
        let fact2 = if e_val.abs() < 1e-12 {
            1.0
        } else {
            e_val.sinh() / e_val
        };
        let (gam1, gam2) = gamma1_gamma2(mu);
        let inv_gp = 1.0 / gamma(1.0 + mu)?;
        let inv_gm = 1.0 / gamma(1.0 - mu)?;
        let mut p_k = e_val.exp() * inv_gm;
        let mut q_k = (-e_val).exp() * inv_gp;
        let cos_pimu = pimu.cos();
        let tan_half = (0.5 * pimu).tan();

        let mut f_k = 2.0 * fact_pi * (gam1 * e_val.cosh() + gam2 * fact2 * d_ln)
            + PI * tan_half * q_k;
        let mut g_k = fact_pi * (p_k + cos_pimu * q_k);
        let mut sum_y = f_k;
        let mut sum_y1 = -mu * f_k - g_k;
        let x2_neg = -x2 * x2;
        let mut coeff = 1.0_f64;
        for k in 1..=MAXIT {
            let kf = k as f64;
            coeff *= x2_neg / kf;
            f_k = (kf * f_k + g_k) / (kf * kf - mu2);
            p_k /= kf - mu;
            q_k /= kf + mu;
            g_k = fact_pi * (p_k + cos_pimu * q_k);
            let term_y = coeff * f_k;
            let term_y1 = coeff * ((2.0 * kf - mu) * f_k - g_k);
            sum_y += term_y;
            sum_y1 += term_y1;
            if term_y.abs() <= EPS * sum_y.abs() && term_y1.abs() <= EPS * sum_y1.abs() {
                break;
            }
        }
        rymu = -sum_y / PI;
        ry1 = sum_y1 / (PI * x);
        rymup = mu * xi * rymu - ry1;
        // Wronskian: J_mu * (Y'_mu - f * Y_mu) = 2 / (pi * x)
        rjmu = w / (rymup - f * rymu);
    } else {
        // Steed's complex CF2 for p + i*q = H^(1)'_mu(x) / H^(1)_mu(x)
        const TINY: f64 = 1e-30;
        let a1 = 0.25 - mu2;
        let mut cf_val = C64::new(0.0, 0.0);
        if a1.abs() > 0.0 {
            let b1 = C64::new(2.0 * x, 2.0);
            let mut cf_f = b1;
            let mut cf_c = cf_f;
            let mut cf_d = C64::new(0.0, 0.0);
            for k in 2..=MAXIT {
                let ak = (k as f64 - 0.5).powi(2) - mu2;
                let bk = C64::new(2.0 * x, 2.0 * k as f64);
                cf_d = bk.add(cf_d.scale(ak));
                if cf_d.abs() < TINY {
                    cf_d = C64::new(TINY, 0.0);
                }
                cf_c = bk.add(cf_c.inv().scale(ak));
                if cf_c.abs() < TINY {
                    cf_c = C64::new(TINY, 0.0);
                }
                cf_d = cf_d.inv();
                let delta = cf_c.mul(cf_d);
                cf_f = cf_f.mul(delta);
                if delta.sub(C64::new(1.0, 0.0)).abs() < EPS {
                    break;
                }
            }
            // (i / x) * a1 / cf_f
            cf_val = C64::new(0.0, a1 * xi).div(cf_f);
        }
        let p = -0.5 * xi + cf_val.re;
        let q = 1.0 + cf_val.im;
        let gam = (p - f) / q;
        let j_mag = (w / (q * (1.0 + gam * gam))).sqrt();
        rjmu = if rjl >= 0.0 { j_mag } else { -j_mag };
        rymu = gam * rjmu;
        rymup = (q + p * gam) * rjmu;
        ry1 = mu * xi * rymu - rymup;
    }

    // Rescale J_v and J'_v from downward recurrence
    let scale = rjmu / rjl;
    let rj = rjl1 * scale;
    let rjp_out = rjp1 * scale;

    // Upward recurrence for Y from mu to v (unconditionally stable)
    let mut rym = rymu;
    let mut ryp = ry1;
    for i in 1..=nl {
        let rytemp = (mu + i as f64) * xi2 * ryp - rym;
        rym = ryp;
        ryp = rytemp;
    }
    let ry = rym;
    let ryp_out = v * xi * ry - ryp;
    Ok((rj, ry, rjp_out, ryp_out))
}

/// Bessel function of the first kind `J_v(x)` for real order `v`.
pub fn bessel_j(v: f64, x: f64) -> Result<f64, String> {
    if !v.is_finite() || !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    let is_int = v.fract() == 0.0;
    if x == 0.0 {
        if v == 0.0 {
            return Ok(1.0);
        }
        if v > 0.0 || is_int {
            return Ok(0.0);
        }
        return Err(DOMAIN_ERR.into());
    }
    if x < 0.0 {
        if !is_int {
            return Err(DOMAIN_ERR.into());
        }
        let sign = if (v as i64) % 2 == 0 { 1.0 } else { -1.0 };
        return Ok(sign * bessel_j(v, -x)?);
    }
    if v < 0.0 {
        if is_int {
            let sign = if (v as i64) % 2 == 0 { 1.0 } else { -1.0 };
            return Ok(sign * bessjy_pos(-v, x)?.0);
        }
        let (jp, yp, _, _) = bessjy_pos(-v, x)?;
        return Ok(cos_pi(-v) * jp - sin_pi(-v) * yp);
    }
    let val = bessjy_pos(v, x)?.0;
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

/// Bessel function of the second kind `Y_v(x)` for real order `v` (`x > 0`).
pub fn bessel_y(v: f64, x: f64) -> Result<f64, String> {
    if !v.is_finite() || !x.is_finite() || x <= 0.0 {
        return Err(DOMAIN_ERR.into());
    }
    if v < 0.0 {
        if v.fract() == 0.0 {
            let sign = if (v as i64) % 2 == 0 { 1.0 } else { -1.0 };
            return Ok(sign * bessjy_pos(-v, x)?.1);
        }
        let (jp, yp, _, _) = bessjy_pos(-v, x)?;
        return Ok(sin_pi(-v) * jp + cos_pi(-v) * yp);
    }
    let val = bessjy_pos(v, x)?.1;
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

/// Computes scaled modified Bessel functions `(e^{-x} I_v(x), e^{x} K_v(x))` for `v >= 0, x > 0`.
fn bessik_scaled(v: f64, x: f64) -> Result<(f64, f64), String> {
    const EPS: f64 = 1e-16;
    const FPMIN: f64 = 1e-300;
    const MAXIT: usize = 10_000;

    let nl = (v + 0.5).floor() as i64;
    let mu = v - nl as f64;
    let mu2 = mu * mu;
    let xi = 1.0 / x;
    let xi2 = 2.0 * xi;

    // CF1 for h = I'_v(x) / I_v(x)
    let mut h = (v * xi).max(FPMIN);
    let mut b = xi2 * v;
    let mut d = 0.0_f64;
    let mut c = h;
    for _ in 1..=MAXIT {
        b += xi2;
        d = 1.0 / (b + d);
        c = b + 1.0 / c;
        let del = c * d;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }

    // Downward recurrence for I from v to mu
    let mut ril = FPMIN;
    let mut rip = h * ril;
    let ril1 = ril;
    let mut fact = v * xi;
    let mut rescale_exp = 0.0_f64;
    for _ in 0..nl {
        let ritemp = fact * ril + rip;
        fact -= xi;
        rip = fact * ritemp + ril;
        ril = ritemp;
        if ril > 1e100 {
            ril *= 1e-100;
            rip *= 1e-100;
            rescale_exp += 100.0 * 10.0_f64.ln();
        }
    }
    let f = rip / ril; // I'_mu(x) / I_mu(x)

    let (rkmu_s, rk1_s); // e^x * K_mu(x) and e^x * K_{mu+1}(x)
    if x <= 2.0 {
        // Temme's series for K_mu(x) and K_{mu+1}(x)
        let x2 = 0.5 * x;
        let pimu = PI * mu;
        let fact_pi = if pimu.abs() < 1e-12 {
            1.0
        } else {
            pimu / pimu.sin()
        };
        let d_ln = -x2.ln();
        let e_val = mu * d_ln;
        let fact2 = if e_val.abs() < 1e-12 {
            1.0
        } else {
            e_val.sinh() / e_val
        };
        let (gam1, gam2) = gamma1_gamma2(mu);
        let inv_gp = 1.0 / gamma(1.0 + mu)?;
        let inv_gm = 1.0 / gamma(1.0 - mu)?;
        let mut p_k = e_val.exp() * inv_gm;
        let mut q_k = (-e_val).exp() * inv_gp;
        let mut f_k = fact_pi * (gam1 * e_val.cosh() + gam2 * fact2 * d_ln);
        let mut g_k = 0.5 * fact_pi * (p_k + q_k);
        let mut sum_k = f_k;
        let mut sum_k1 = g_k + mu * f_k;
        let x2_sq = x2 * x2;
        let mut coeff = 1.0_f64;
        for k in 1..=MAXIT {
            let kf = k as f64;
            coeff *= x2_sq / kf;
            f_k = (kf * f_k + g_k) / (kf * kf - mu2);
            p_k /= kf - mu;
            q_k /= kf + mu;
            g_k = 0.5 * fact_pi * (p_k + q_k);
            let term_k = coeff * f_k;
            let term_k1 = coeff * (g_k - (2.0 * kf - mu) * f_k);
            sum_k += term_k;
            sum_k1 += term_k1;
            if term_k.abs() <= EPS * sum_k.abs() && term_k1.abs() <= EPS * sum_k1.abs() {
                break;
            }
        }
        let ex = x.exp();
        rkmu_s = ex * sum_k;
        rk1_s = ex * (sum_k1 * xi);
    } else {
        // Steed's CF2 + Thompson-Barnett normalization for e^x * K_mu(x)
        let mut b2 = 2.0 * (1.0 + x);
        let mut d2 = 1.0 / b2;
        let mut delh = d2;
        let mut h2 = delh;
        let mut q1 = 0.0_f64;
        let mut q2 = 1.0_f64;
        let a1 = 0.25 - mu2;
        let mut q = a1;
        let mut c2 = a1;
        let mut a = -a1;
        let mut s = 1.0 + q * delh;
        for i in 2..=MAXIT {
            a -= 2.0 * (i - 1) as f64;
            c2 = -a * c2 / (i as f64);
            let qnew = (q1 - b2 * q2) / a;
            q1 = q2;
            q2 = qnew;
            q += c2 * qnew;
            b2 += 2.0;
            d2 = 1.0 / (b2 + a * d2);
            delh *= b2 * d2 - 1.0;
            h2 += delh;
            let dels = q * delh;
            s += dels;
            if dels.abs() <= EPS * s.abs() {
                break;
            }
        }
        h2 *= a1;
        rkmu_s = (FRAC_PI_2 * xi).sqrt() / s;
        rk1_s = rkmu_s * (mu + x + 0.5 - h2) * xi;
    }

    // Wronskian: (e^{-x} I_mu) * (e^x K_{mu+1} + (f - mu/x) * e^x K_mu) = 1/x
    let rimu_s = xi / (rk1_s + (f - mu * xi) * rkmu_s);
    // e^{-x} I_v(x) = (ril1 / (ril * exp(rescale_exp))) * rimu_s
    let ri_s = if rescale_exp == 0.0 {
        (ril1 / ril) * rimu_s
    } else {
        (ril1.ln() - ril.ln() - rescale_exp + rimu_s.ln()).exp()
    };

    // Upward recurrence for e^x * K from mu to v
    let mut rkm = rkmu_s;
    let mut rkp = rk1_s;
    for i in 1..=nl {
        let rktemp = (mu + i as f64) * xi2 * rkp + rkm;
        rkm = rkp;
        rkp = rktemp;
    }
    Ok((ri_s, rkm))
}

/// Modified Bessel function of the first kind `I_v(x)` for real order `v`.
pub fn bessel_i(v: f64, x: f64) -> Result<f64, String> {
    if !v.is_finite() || !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    let is_int = v.fract() == 0.0;
    if x == 0.0 {
        if v == 0.0 {
            return Ok(1.0);
        }
        if v > 0.0 || is_int {
            return Ok(0.0);
        }
        return Err(DOMAIN_ERR.into());
    }
    if x < 0.0 {
        if !is_int {
            return Err(DOMAIN_ERR.into());
        }
        let sign = if (v as i64) % 2 == 0 { 1.0 } else { -1.0 };
        return Ok(sign * bessel_i(v, -x)?);
    }
    if v < 0.0 {
        if is_int {
            return bessel_i(-v, x);
        }
        let (ri_s, rk_s) = bessik_scaled(-v, x)?;
        let iv = (ri_s.ln() + x).exp();
        let kv = if x > 710.0 { 0.0 } else { rk_s * (-x).exp() };
        let val = iv + (2.0 / PI) * sin_pi(-v) * kv;
        return if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) };
    }
    let (ri_s, _) = bessik_scaled(v, x)?;
    let val = if ri_s == 0.0 {
        0.0
    } else {
        (ri_s.ln() + x).exp()
    };
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

/// Modified Bessel function of the second kind `K_v(x)` for real order `v` (`x > 0`).
pub fn bessel_k(v: f64, x: f64) -> Result<f64, String> {
    if !v.is_finite() || !x.is_finite() || x <= 0.0 {
        return Err(DOMAIN_ERR.into());
    }
    let av = v.abs(); // K_{-v}(x) = K_v(x)
    let (_, rk_s) = bessik_scaled(av, x)?;
    if !rk_s.is_finite() {
        return Err(OVERFLOW_ERR.into());
    }
    let val = if x > 700.0 {
        (rk_s.ln() - x).exp()
    } else {
        rk_s * (-x).exp()
    };
    if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) }
}

// ============================================================================
// Lambert W Function: W_0(x) and W_{-1}(x)
// ============================================================================

/// Principal branch `W_0(x)` of the Lambert W function (`x >= -1/e`).
pub fn lambertw(x: f64) -> Result<f64, String> {
    lambertw_branch(0, x)
}

/// Lambert W function `W_k(x)` for real branches `k = 0` (`x >= -1/e`) and `k = -1` (`-1/e <= x < 0`).
pub fn lambertw_branch(k: i64, x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    let neg_inv_e = -1.0 / E;
    match k {
        0 => {
            if x < neg_inv_e - 1e-16 {
                return Err(DOMAIN_ERR.into());
            }
            if x == 0.0 {
                return Ok(0.0);
            }
            let delta = E * x + 1.0;
            if delta <= 0.0 {
                return Ok(-1.0);
            }
            if delta < 1e-12 {
                let p = (2.0 * delta).sqrt();
                return Ok(-1.0 + p - (1.0 / 3.0) * p * p + (11.0 / 72.0) * p.powi(3)
                    - (43.0 / 540.0) * p.powi(4));
            }
            // Large x: solve w + ln(w) = ln(x) to avoid exp(w) overflow
            if x > 1e100 {
                let lnx = x.ln();
                let mut w = lnx - lnx.ln() + lnx.ln() / lnx;
                for _ in 0..10 {
                    let f = w + w.ln() - lnx;
                    let fp = 1.0 + 1.0 / w;
                    let step = f / fp;
                    w -= step;
                    if step.abs() <= 1e-15 * w.abs() {
                        break;
                    }
                }
                return Ok(w);
            }
            let mut w = if x < -0.3 {
                let p = (2.0 * delta).sqrt();
                -1.0 + p - (1.0 / 3.0) * p * p + (11.0 / 72.0) * p.powi(3)
            } else if x <= 1.0 {
                x * (1.0 + (4.0 / 3.0) * x) / (1.0 + (7.0 / 3.0) * x + (5.0 / 6.0) * x * x)
            } else {
                let l1 = x.ln();
                let l2 = l1.ln();
                l1 - l2 + l2 / l1
            };
            for _ in 0..32 {
                let ew = w.exp();
                let f = w * ew - x;
                let wp1 = w + 1.0;
                let denom = ew * wp1 - (w + 2.0) * f / (2.0 * wp1);
                let step = f / denom;
                w -= step;
                if step.abs() <= 1e-15 * w.abs().max(1e-30) {
                    break;
                }
            }
            Ok(w)
        }
        -1 => {
            if x < neg_inv_e - 1e-16 || x >= 0.0 {
                return Err(DOMAIN_ERR.into());
            }
            let delta = E * x + 1.0;
            if delta <= 0.0 {
                return Ok(-1.0);
            }
            if delta < 1e-12 {
                let p = -(2.0 * delta).sqrt();
                return Ok(-1.0 + p - (1.0 / 3.0) * p * p + (11.0 / 72.0) * p.powi(3)
                    - (43.0 / 540.0) * p.powi(4));
            }
            let mut w = if x < -0.3 {
                let p = -(2.0 * delta).sqrt();
                -1.0 + p - (1.0 / 3.0) * p * p + (11.0 / 72.0) * p.powi(3)
            } else {
                let l1 = (-x).ln();
                let l2 = (-l1).ln();
                l1 - l2 + l2 / l1
            };
            for _ in 0..32 {
                let ew = w.exp();
                let f = w * ew - x;
                let wp1 = w + 1.0;
                let denom = ew * wp1 - (w + 2.0) * f / (2.0 * wp1);
                let step = f / denom;
                w -= step;
                if step.abs() <= 1e-15 * w.abs() {
                    break;
                }
            }
            Ok(w)
        }
        _ => Err("Lambert W fonksiyonu gerçel sayılarda yalnızca k = 0 ve k = -1 dallarını destekler".into()),
    }
}

// ============================================================================
// Airy Functions: Ai(x) and Bi(x)
// ============================================================================

const AIRY_C1: f64 = 0.355_028_053_887_817_2; // Ai(0) = 1 / (3^(2/3) * Γ(2/3))
const AIRY_C2: f64 = 0.258_819_403_792_806_8;  // -Ai'(0) = 1 / (3^(1/3) * Γ(1/3))

fn airy_maclaurin(x: f64) -> (f64, f64) {
    let x3 = x * x * x;
    let mut f_term = 1.0_f64;
    let mut f_sum = 1.0_f64;
    let mut g_term = x;
    let mut g_sum = x;
    for k in 1..40 {
        let m = (3 * k) as f64;
        f_term *= x3 / (m * (m - 1.0));
        g_term *= x3 / (m * (m + 1.0));
        f_sum += f_term;
        g_sum += g_term;
        if f_term.abs() <= 1e-16 * f_sum.abs() && g_term.abs() <= 1e-16 * (g_sum.abs() + 1e-30) {
            break;
        }
    }
    let ai = AIRY_C1 * f_sum - AIRY_C2 * g_sum;
    let bi = 3.0_f64.sqrt() * (AIRY_C1 * f_sum + AIRY_C2 * g_sum);
    (ai, bi)
}

/// Airy function of the first kind `Ai(x)`.
pub fn airy_ai(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if x.abs() <= 1.5 {
        return Ok(airy_maclaurin(x).0);
    }
    if x > 0.0 {
        let z = (2.0 / 3.0) * x * x.sqrt();
        if z > 720.0 {
            return Ok(0.0);
        }
        let k13 = bessel_k(1.0 / 3.0, z)?;
        return Ok((x / 3.0).sqrt() * k13 / PI);
    }
    let t = -x;
    let z = (2.0 / 3.0) * t * t.sqrt();
    let (j13, y13, _, _) = bessjy_pos(1.0 / 3.0, z)?;
    Ok(0.5 * t.sqrt() * (j13 - y13 / 3.0_f64.sqrt()))
}

/// Airy function of the second kind `Bi(x)`.
pub fn airy_bi(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if x.abs() <= 1.5 {
        return Ok(airy_maclaurin(x).1);
    }
    if x > 0.0 {
        let z = (2.0 / 3.0) * x * x.sqrt();
        let (ri_s, rk_s) = bessik_scaled(1.0 / 3.0, z)?;
        // Bi(x) = sqrt(x/3) * (2*I_{1/3}(z) + (sqrt(3)/pi)*K_{1/3}(z))
        let i_term = (ri_s.ln() + z).exp();
        let k_term = if z > 700.0 { 0.0 } else { rk_s * (-z).exp() };
        let val = (x / 3.0).sqrt() * (2.0 * i_term + (3.0_f64.sqrt() / PI) * k_term);
        return if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) };
    }
    let t = -x;
    let z = (2.0 / 3.0) * t * t.sqrt();
    let (j13, y13, _, _) = bessjy_pos(1.0 / 3.0, z)?;
    Ok(-0.5 * t.sqrt() * (j13 / 3.0_f64.sqrt() + y13))
}

fn airy_prime_maclaurin(x: f64) -> (f64, f64) {
    let x3 = x * x * x;
    let mut fp_term = 0.5 * x * x;
    let mut fp_sum = fp_term;
    let mut gp_term = 1.0_f64;
    let mut gp_sum = 1.0_f64;
    for k in 1..40 {
        let m = (3 * k) as f64;
        if k >= 2 {
            fp_term *= x3 / ((m - 3.0) * (m - 1.0));
            fp_sum += fp_term;
        }
        gp_term *= x3 / ((m - 2.0) * m);
        gp_sum += gp_term;
        if fp_term.abs() <= 1e-16 * (fp_sum.abs() + 1e-30)
            && gp_term.abs() <= 1e-16 * gp_sum.abs()
        {
            break;
        }
    }
    let aip = AIRY_C1 * fp_sum - AIRY_C2 * gp_sum;
    let bip = 3.0_f64.sqrt() * (AIRY_C1 * fp_sum + AIRY_C2 * gp_sum);
    (aip, bip)
}

/// Derivative of the Airy function of the first kind `Ai'(x)`.
pub fn airy_ai_prime(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if x.abs() <= 1.5 {
        return Ok(airy_prime_maclaurin(x).0);
    }
    if x > 0.0 {
        let z = (2.0 / 3.0) * x * x.sqrt();
        if z > 720.0 {
            return Ok(0.0);
        }
        let k23 = bessel_k(2.0 / 3.0, z)?;
        return Ok(-x * k23 / (PI * 3.0_f64.sqrt()));
    }
    let t = -x;
    let z = (2.0 / 3.0) * t * t.sqrt();
    let (j23, y23, _, _) = bessjy_pos(2.0 / 3.0, z)?;
    Ok(0.5 * t * (j23 + y23 / 3.0_f64.sqrt()))
}

/// Derivative of the Airy function of the second kind `Bi'(x)`.
pub fn airy_bi_prime(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN_ERR.into());
    }
    if x.abs() <= 1.5 {
        return Ok(airy_prime_maclaurin(x).1);
    }
    if x > 0.0 {
        let z = (2.0 / 3.0) * x * x.sqrt();
        let (ri_s, rk_s) = bessik_scaled(2.0 / 3.0, z)?;
        let i_term = (ri_s.ln() + z).exp();
        let k_term = if z > 700.0 { 0.0 } else { rk_s * (-z).exp() };
        let val = (x / 3.0_f64.sqrt()) * (2.0 * i_term + (3.0_f64.sqrt() / PI) * k_term);
        return if val.is_finite() { Ok(val) } else { Err(OVERFLOW_ERR.into()) };
    }
    let t = -x;
    let z = (2.0 / 3.0) * t * t.sqrt();
    let (j23, y23, _, _) = bessjy_pos(2.0 / 3.0, z)?;
    Ok(0.5 * t * (j23 / 3.0_f64.sqrt() - y23))
}

// ============================================================================
// Complete Elliptic Integrals: K(m) and E(m) (parameter m = k^2)
// ============================================================================

/// Complete elliptic integral of the first kind `K(m) = ∫_0^{π/2} dθ / sqrt(1 - m sin²θ)` for `m < 1`.
pub fn elliptic_k(m: f64) -> Result<f64, String> {
    if !m.is_finite() || m >= 1.0 {
        return Err(DOMAIN_ERR.into());
    }
    if m == 0.0 {
        return Ok(FRAC_PI_2);
    }
    let mut a = 1.0_f64;
    let mut b = (1.0 - m).sqrt();
    for _ in 0..64 {
        let an = 0.5 * (a + b);
        let bn = (a * b).sqrt();
        if (a - b).abs() <= 1e-15 * a {
            a = an;
            break;
        }
        a = an;
        b = bn;
    }
    Ok(FRAC_PI_2 / a)
}

/// Complete elliptic integral of the second kind `E(m) = ∫_0^{π/2} sqrt(1 - m sin²θ) dθ` for `m <= 1`.
pub fn elliptic_e(m: f64) -> Result<f64, String> {
    if !m.is_finite() || m > 1.0 {
        return Err(DOMAIN_ERR.into());
    }
    if m == 1.0 {
        return Ok(1.0);
    }
    if m == 0.0 {
        return Ok(FRAC_PI_2);
    }
    let mut a = 1.0_f64;
    let mut b = (1.0 - m).sqrt();
    let mut sum = 0.5 * m; // 2^{-1} * c_0^2 where c_0^2 = m
    let mut pow2 = 1.0_f64;
    for _ in 0..64 {
        let c = 0.5 * (a - b);
        let an = 0.5 * (a + b);
        let bn = (a * b).sqrt();
        sum += pow2 * c * c;
        pow2 *= 2.0;
        a = an;
        b = bn;
        if c.abs() <= 1e-15 * a {
            break;
        }
    }
    let k_val = FRAC_PI_2 / a;
    Ok(k_val * (1.0 - sum))
}

// ============================================================================
// Polylogarithm: Li_s(x) for real s and |x| <= 1
// ============================================================================

/// Polylogarithm `Li_s(x) = sum_{k>=1} x^k / k^s` for real `s` and `|x| <= 1`.
pub fn polylog(s: f64, x: f64) -> Result<f64, String> {
    if s == 1.0 && x < 1.0 {
        return Ok(-(-x).ln_1p());
    }
    if x < -1.0 && x.is_finite() && (s == 2.0 || s == 3.0) {
        // Inversion: Li_s(x) in terms of Li_s(1/x)
        let (inner, l) = (polylog(s, 1.0 / x)?, (-x).ln());
        let pi2_6 = std::f64::consts::PI * std::f64::consts::PI / 6.0;
        return Ok(if s == 2.0 { -pi2_6 - l * l / 2.0 - inner } else { inner - pi2_6 * l - l * l * l / 6.0 });
    }
    if !s.is_finite() || !x.is_finite() || x.abs() > 1.0 {
        return Err(DOMAIN_ERR.into());
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    if x == 1.0 {
        if s <= 1.0 {
            return Err(DOMAIN_ERR.into());
        }
        return zeta(s);
    }
    if x == -1.0 {
        if s == 1.0 {
            return Ok(-LN_2);
        }
        if s >= 0.0 {
            return Ok(-dirichlet_eta_nonneg(s));
        }
        return Ok(-(1.0 - 2.0_f64.powf(1.0 - s)) * zeta(s)?);
    }
    // Exact rational / elementary closed forms
    if s == 1.0 {
        return Ok(-(1.0 - x).ln());
    }
    if s == 0.0 {
        return Ok(x / (1.0 - x));
    }
    if s == -1.0 {
        let d = 1.0 - x;
        return Ok(x / (d * d));
    }
    if s == -2.0 {
        let d = 1.0 - x;
        return Ok(x * (1.0 + x) / (d * d * d));
    }
    if s == -3.0 {
        let d = 1.0 - x;
        return Ok(x * (1.0 + 4.0 * x + x * x) / (d * d * d * d));
    }
    // Direct power series for |x| <= 0.5 (converges in <= 60 terms to 1e-16)
    if x.abs() <= 0.5 {
        let mut xk = x;
        let mut sum = x;
        for k in 2..200 {
            xk *= x;
            let term = xk * (k as f64).powf(-s);
            sum += term;
            if term.abs() <= 1e-16 * sum.abs() {
                break;
            }
        }
        return if sum.is_finite() { Ok(sum) } else { Err(OVERFLOW_ERR.into()) };
    }
    // Negative x in (-1, -0.5)
    if x < 0.0 {
        let u = -x;
        if s >= 0.0 {
            // Borwein's acceleration on completely monotonic a_k = u^(k+1) / (k+1)^s
            let w = borwein_weights();
            let mut sum = 0.0_f64;
            let mut uk = u;
            for (k, &wk) in w.iter().enumerate() {
                let sign = if k % 2 == 0 { -1.0 } else { 1.0 };
                sum += sign * wk * uk * ((k + 1) as f64).powf(-s);
                uk *= u;
            }
            return Ok(sum);
        }
        // Generalized Euler transform for s < 0, u in (0.5, 1):
        // Li_s(-u) = -(u/(1+u)) * sum_{m>=0} (-u/(1+u))^m * Delta_+^m b_0, where b_k = (k+1)^{-s}
        const M: usize = 64;
        let mut diff = [0.0_f64; M];
        for k in 0..M {
            diff[k] = ((k + 1) as f64).powf(-s);
        }
        let r = u / (1.0 + u);
        let mut factor = -r;
        let mut sum = factor * diff[0];
        for m in 1..M {
            for k in 0..(M - m) {
                diff[k] = diff[k + 1] - diff[k];
            }
            factor *= -r;
            let term = factor * diff[0];
            sum += term;
            if term.abs() <= 1e-15 * sum.abs() && m > (-s).ceil() as usize + 2 {
                break;
            }
        }
        return if sum.is_finite() { Ok(sum) } else { Err(OVERFLOW_ERR.into()) };
    }
    // Positive x in (0.5, 1.0): Wood/Crandall series in mu = ln(x) (|mu| < ln 2 << 2*pi)
    polylog_wood_pos(s, x)
}

fn polylog_wood_pos(s: f64, x: f64) -> Result<f64, String> {
    let mu = x.ln(); // mu < 0, |mu| < ln(2)
    let neg_mu = -mu;
    let n_near = s.round();
    let delta = s - n_near;
    let near_pos_int = n_near >= 1.0 && delta.abs() < 1e-4;

    if near_pos_int {
        let n = n_near as usize;
        let mut h_nm1 = 0.0_f64;
        let mut h2_nm1 = 0.0_f64;
        let mut h3_nm1 = 0.0_f64;
        let mut h4_nm1 = 0.0_f64;
        for j in 1..n {
            let inv = 1.0 / (j as f64);
            let inv2 = inv * inv;
            h_nm1 += inv;
            h2_nm1 += inv2;
            h3_nm1 += inv2 * inv;
            h4_nm1 += inv2 * inv2;
        }
        let mut fact_nm1 = 1.0_f64;
        for j in 2..n {
            fact_nm1 *= j as f64;
        }
        // Combined singular term for s = n + delta:
        // (mu^(n-1)/(n-1)!) * [ (1 - A(delta))/delta + (zeta(1+delta) - 1/delta) ]
        let singular_coeff = if delta == 0.0 {
            h_nm1 - neg_mu.ln()
        } else {
            let l1 = neg_mu.ln() + EULER_GAMMA - h_nm1;
            let psi1 = PI * PI / 6.0 - h2_nm1;
            let psi2 = -2.0 * zeta(3.0)? + 2.0 * h3_nm1;
            let psi3 = PI.powi(4) / 15.0 - 6.0 * h4_nm1;
            let l2 = PI * PI / 3.0 - psi1;
            let l3 = -psi2;
            let l4 = 2.0 * PI.powi(4) / 15.0 - psi3;
            // A(delta) = exp(l1*d + l2/2*d^2 + l3/6*d^3 + l4/24*d^4) = 1 + c1*d + c2*d^2 + c3*d^3 + c4*d^4
            let c1 = l1;
            let c2 = 0.5 * (l2 + l1 * l1);
            let c3 = (l3 + 3.0 * l1 * l2 + l1.powi(3)) / 6.0;
            let c4 = (l4 + 4.0 * l1 * l3 + 3.0 * l2 * l2 + 6.0 * l1 * l1 * l2 + l1.powi(4)) / 24.0;
            let one_minus_a_over_d = -c1 - delta * (c2 + delta * (c3 + delta * c4));
            // Stieltjes expansion of zeta(1 + delta) - 1/delta
            const G1: f64 = -0.072_815_845_483_676_72;
            const G2: f64 = -0.009_690_363_192_872_318;
            const G3: f64 = 0.002_053_834_420_303_346;
            let zeta_reg = EULER_GAMMA + delta * (-G1 + delta * (0.5 * G2 - delta * (G3 / 6.0)));
            one_minus_a_over_d + zeta_reg
        };
        let mut sum = (mu.powi((n - 1) as i32) / fact_nm1) * singular_coeff;
        let mut mu_pow_over_fact = 1.0_f64;
        let mut prev_abs = f64::INFINITY;
        for k in 0..80 {
            if k > 0 {
                mu_pow_over_fact *= mu / (k as f64);
            }
            if k == n - 1 {
                continue;
            }
            let term = zeta(s - k as f64)? * mu_pow_over_fact;
            sum += term;
            // Require two consecutive tiny terms because zeta(-2m) == 0 produces alternating zero terms
            let cur_abs = term.abs();
            if k > n + 2 && cur_abs <= 1e-16 * sum.abs() && prev_abs <= 1e-16 * sum.abs() {
                break;
            }
            prev_abs = cur_abs;
        }
        return if sum.is_finite() { Ok(sum) } else { Err(OVERFLOW_ERR.into()) };
    }

    let mut sum = gamma(1.0 - s)? * neg_mu.powf(s - 1.0);
    let mut mu_pow_over_fact = 1.0_f64;
    let mut prev_abs = f64::INFINITY;
    for k in 0..80 {
        if k > 0 {
            mu_pow_over_fact *= mu / (k as f64);
        }
        let term = zeta(s - k as f64)? * mu_pow_over_fact;
        sum += term;
        let cur_abs = term.abs();
        if k > 4 && cur_abs <= 1e-16 * sum.abs() && prev_abs <= 1e-16 * sum.abs() {
            break;
        }
        prev_abs = cur_abs;
    }
    if sum.is_finite() { Ok(sum) } else { Err(OVERFLOW_ERR.into()) }
}
