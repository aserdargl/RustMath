//! Symbolic integral transforms (Laplace, Fourier, Z-transform and their inverses)
//! and numerical signal processing tools (radix-2 & Bluestein FFT/IFFT, direct & FFT
//! convolution, and DFT of sampled symbolic expressions).
//!
//! # Transform Conventions
//!
//! - **Unilateral Laplace transform**:
//!   $$\mathcal{L}\{f(t)\}(s) = \int_{0^-}^{\infty} f(t)\,e^{-st}\,dt$$
//! - **Continuous Fourier transform** (non-unitary, angular frequency $\omega$):
//!   $$\mathcal{F}\{f(t)\}(\omega) = \int_{-\infty}^{\infty} f(t)\,e^{-i\omega t}\,dt$$
//!   $$\mathcal{F}^{-1}\{F(\omega)\}(t) = \frac{1}{2\pi}\int_{-\infty}^{\infty} F(\omega)\,e^{i\omega t}\,d\omega$$
//!   The unnormalized mathematical sinc convention $\operatorname{sinc}(x) = \frac{\sin x}{x}$
//!   (with $\operatorname{sinc}(0) = 1$) and unit pulse $\operatorname{rect}(x) = \mathbf{1}_{|x| \le 1/2}$
//!   are used throughout, so $\mathcal{F}\{\operatorname{rect}(t)\}(\omega) = \operatorname{sinc}(\omega / 2)$
//!   and $\mathcal{F}\{\operatorname{sinc}(t)\}(\omega) = \pi\,\operatorname{rect}(\omega / 2)$.
//! - **Unilateral Z-transform**:
//!   $$\mathcal{Z}\{x[n]\}(z) = \sum_{n=0}^{\infty} x[n]\,z^{-n}$$
//! - **Discrete Fourier Transform (FFT / IFFT)**:
//!   $$X[k] = \sum_{n=0}^{N-1} x[n]\,e^{-i 2\pi k n / N}, \qquad x[n] = \frac{1}{N}\sum_{k=0}^{N-1} X[k]\,e^{+i 2\pi k n / N}$$
#![allow(
    // Dense numeric kernels index several arrays in lock-step; recursive symbolic helpers
    // thread context through many parameters.
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::only_used_in_recursion,
    clippy::question_mark
)]

use std::collections::{BTreeSet, HashMap};
use std::f64::consts::PI;

use crate::calculus::substitute;
use crate::cas::{
    canonical_deriv_var, collect_vars, differentiate, eval, simplify, simplify_algebraic,
    split_deriv_var, Expr,
};
use crate::complex::{eval_complex, polynomial_roots_complex, Complex};
use crate::poly::{expand, factor_unipoly, rational_to_expr, simplify_radical_int, UniPoly};
use crate::rational::Rational;

mod expansion;
mod pairs;
pub(crate) use expansion::gated_sum;
mod numeric;
pub use numeric::{InverseLaplaceEstimate, inverse_laplace_numeric, inverse_laplace_at};

// ============================================================================
// Public API — Symbolic Transforms
// ============================================================================

/// Compute the unilateral symbolic Laplace transform
/// `L{f(t)}(s) = ∫_{0^-}^{∞} f(t) e^{-s t} dt`.
pub fn laplace(f: &Expr, t: &str, s: &str) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if t.is_empty() || s.is_empty() {
            return Err("Dönüşüm değişken adları boş olamaz".into());
        }
        let t_var = resolve_input_var(f, t);
        let expanded = expand_for_laplace(f, &t_var);
        let raw = match laplace_expr(&expanded, &t_var, s, 0) {
            Ok(raw) => raw,
            Err(error) => return pairs::laplace(f, &t_var, s, 0).map(|e| crate::tidy::tidy(&e)).ok_or(error),
        };
        Ok(simplify_laplace_output(&clean_transform_expr(&raw), s))
    })
}

/// Compute the symbolic inverse Laplace transform `L^{-1}{F(s)}(t)`.
/// Recognized delay recurrences yield locally finite sums for positive
/// times. At an actual jump the point value is left undefined.
pub fn inverse_laplace(f: &Expr, s: &str, t: &str) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if s.is_empty() || t.is_empty() {
            return Err("Dönüşüm değişken adları boş olamaz".into());
        }
        let s_var = resolve_input_var(f, s);
        let f = expansion::implicit_calls(f, &s_var);
        if let Some(answer) = expansion::formula(&f, &s_var, t) {
            return answer;
        }
        let raw = inverse_laplace_expr(&f, &s_var, t, 0).or_else(|err| pairs::inverse(&f, &s_var, t).ok_or(err)).map_err(|err| {
            if expansion::candidate(&f, true) {
                format!("{err}. Sayısal ters dönüşüm için --at ile pozitif bir zaman verin")
            } else {
                err
            }
        })?;
        Ok(clean_transform_expr(&raw))
    })
}

/// Compute the symbolic continuous Fourier transform under the convention
/// `F{f(t)}(ω) = ∫_{-∞}^{∞} f(t) e^{-i ω t} dt`.
pub fn fourier(f: &Expr, t: &str, omega: &str) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if t.is_empty() || omega.is_empty() {
            return Err("Dönüşüm değişken adları boş olamaz".into());
        }
        let t_var = resolve_input_var(f, t);
        let expanded = expand_for_transform(f, &t_var);
        let raw = fourier_expr(&expanded, &t_var, omega, 0)?;
        Ok(clean_fourier_expr(&raw))
    })
}

/// Compute the symbolic inverse continuous Fourier transform under the convention
/// `F^{-1}{F(ω)}(t) = (1 / 2π) ∫_{-∞}^{∞} F(ω) e^{i ω t} dω`.
pub fn inverse_fourier(f: &Expr, omega: &str, t: &str) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if omega.is_empty() || t.is_empty() {
            return Err("Dönüşüm değişken adları boş olamaz".into());
        }
        let w_var = resolve_input_var(f, omega);
        let expanded = expand_for_transform(f, &w_var);
        let raw = inverse_fourier_expr(&expanded, &w_var, t, 0)?;
        Ok(clean_fourier_expr(&raw))
    })
}

/// Compute the unilateral symbolic Z-transform
/// `Z{x[n]}(z) = ∑_{n=0}^{∞} x[n] z^{-n}`.
pub fn z_transform(f: &Expr, n: &str, z: &str) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if n.is_empty() || z.is_empty() {
            return Err("Dönüşüm değişken adları boş olamaz".into());
        }
        let n_var = resolve_input_var(f, n);
        let expanded = expand_for_transform(f, &n_var);
        let raw = z_transform_expr(&expanded, &n_var, z, 0)?;
        Ok(clean_transform_expr(&raw))
    })
}

/// Compute the causal symbolic inverse Z-transform `Z^{-1}{X(z)}(n)` for rational `X(z)`.
pub fn inverse_z_transform(f: &Expr, z: &str, n: &str) -> Result<Expr, String> {
    crate::calculus::big_stack(move || {
        if z.is_empty() || n.is_empty() {
            return Err("Dönüşüm değişken adları boş olamaz".into());
        }
        let z_var = resolve_input_var(f, z);
        let raw = inverse_z_expr(f, &z_var, n, 0)?;
        Ok(clean_transform_expr(&raw))
    })
}

// ============================================================================
// Public API — Numeric Signal Processing (FFT, IFFT, Convolution, DFT)
// ============================================================================

/// Fast Fourier Transform `X[k] = ∑_{n=0}^{N-1} x[n] e^{-i 2π k n / N}` for any length `N`.
///
/// Uses iterative radix-2 Cooley-Tukey FFT when `N` is a power of two and Bluestein's
/// chirp-Z algorithm for arbitrary lengths (including primes and odd composites), running
/// in `O(N log N)` time for all inputs.
pub fn fft(input: &[Complex]) -> Vec<Complex> {
    let n = input.len();
    if n <= 1 {
        return input.to_vec();
    }
    if n.is_power_of_two() {
        let mut buf = input.to_vec();
        radix2_fft_in_place(&mut buf, false);
        buf
    } else {
        bluestein_fft(input, false)
    }
}

/// Inverse Fast Fourier Transform `x[n] = (1/N) ∑_{k=0}^{N-1} X[k] e^{+i 2π k n / N}`
/// for any length `N`.
pub fn ifft(input: &[Complex]) -> Vec<Complex> {
    let n = input.len();
    if n <= 1 {
        return input.to_vec();
    }
    if n.is_power_of_two() {
        let mut buf = input.to_vec();
        radix2_fft_in_place(&mut buf, true);
        let inv = 1.0 / (n as f64);
        for c in &mut buf {
            c.re *= inv;
            c.im *= inv;
        }
        buf
    } else {
        let mut buf = bluestein_fft(input, true);
        let inv = 1.0 / (n as f64);
        for c in &mut buf {
            c.re *= inv;
            c.im *= inv;
        }
        buf
    }
}

/// Direct `O(N · M)` linear convolution `(a * b)[k] = ∑_j a[j] b[k - j]`.
pub fn convolve_direct(a: &[Complex], b: &[Complex]) -> Vec<Complex> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    let mut out = vec![Complex::ZERO; out_len];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = out[i + j] + ai * bj;
        }
    }
    out
}

/// FFT-based `O((N + M) log(N + M))` linear convolution `(a * b)[k] = ∑_j a[j] b[k - j]`.
pub fn convolve_fft(a: &[Complex], b: &[Complex]) -> Vec<Complex> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let out_len = a.len() + b.len() - 1;
    if out_len <= 16 {
        return convolve_direct(a, b);
    }
    let m = out_len.next_power_of_two();
    let mut fa = vec![Complex::ZERO; m];
    let mut fb = vec![Complex::ZERO; m];
    fa[..a.len()].copy_from_slice(a);
    fb[..b.len()].copy_from_slice(b);
    radix2_fft_in_place(&mut fa, false);
    radix2_fft_in_place(&mut fb, false);
    for k in 0..m {
        fa[k] = fa[k] * fb[k];
    }
    radix2_fft_in_place(&mut fa, true);
    let inv = 1.0 / (m as f64);
    fa.truncate(out_len);
    for c in &mut fa {
        c.re *= inv;
        c.im *= inv;
    }
    fa
}

/// Sample a symbolic expression `expr(var)` at `t_k = t0 + k * dt` (`k = 0..n`) and compute its DFT.
pub fn dft_expr(
    expr: &Expr,
    var: &str,
    t0: f64,
    dt: f64,
    n: usize,
    extra_vars: &HashMap<String, f64>,
) -> Result<Vec<Complex>, String> {
    if n == 0 {
        return Err("Örnek sayısı (n) sıfırdan büyük olmalıdır".into());
    }
    if !t0.is_finite() || !dt.is_finite() {
        return Err("Örnekleme başlangıcı ve adımı sonlu sayılar olmalıdır".into());
    }
    let target_var = resolve_input_var(expr, var);
    let mut cvars: HashMap<String, Complex> = extra_vars
        .iter()
        .map(|(k, &v)| (k.clone(), Complex::from_real(v)))
        .collect();
    let mut samples = Vec::with_capacity(n);
    for k in 0..n {
        let tk = t0 + (k as f64) * dt;
        cvars.insert(target_var.clone(), Complex::from_real(tk));
        let val = eval_complex(expr, &cvars)?;
        if !val.is_finite() {
            return Err(format!("İfade {target_var} = {tk} noktasında sonlu değil"));
        }
        samples.push(val);
    }
    Ok(fft(&samples))
}

fn radix2_fft_in_place(buf: &mut [Complex], inverse: bool) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
    if n <= 1 {
        return;
    }
    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }

    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let angle_step = sign * 2.0 * PI / (len as f64);
        let w_step = Complex::new(angle_step.cos(), angle_step.sin());
        let mut start = 0usize;
        while start < n {
            let mut w = Complex::ONE;
            for k in 0..half {
                let u = buf[start + k];
                let v = buf[start + k + half] * w;
                buf[start + k] = u + v;
                buf[start + k + half] = u - v;
                w = w * w_step;
            }
            start += len;
        }
        len <<= 1;
    }
}

fn bluestein_fft(input: &[Complex], inverse: bool) -> Vec<Complex> {
    let n = input.len();
    let m = (2 * n - 1).next_power_of_two();
    let sign = if inverse { 1.0 } else { -1.0 };

    // Chirp sequence c[k] = exp(sign * i * pi * k^2 / n) with k^2 reduced mod 2n for precision.
    let two_n = (2 * n) as u128;
    let mut chirp = Vec::with_capacity(n);
    for k in 0..n {
        let k2_mod = ((k as u128) * (k as u128)) % two_n;
        let angle = sign * PI * (k2_mod as f64) / (n as f64);
        chirp.push(Complex::new(angle.cos(), angle.sin()));
    }

    let mut a = vec![Complex::ZERO; m];
    let mut b = vec![Complex::ZERO; m];
    for k in 0..n {
        a[k] = input[k] * chirp[k];
    }
    b[0] = chirp[0].conj();
    for k in 1..n {
        let c_conj = chirp[k].conj();
        b[k] = c_conj;
        b[m - k] = c_conj;
    }

    radix2_fft_in_place(&mut a, false);
    radix2_fft_in_place(&mut b, false);
    for k in 0..m {
        a[k] = a[k] * b[k];
    }
    radix2_fft_in_place(&mut a, true);

    let inv_m = 1.0 / (m as f64);
    let mut out = Vec::with_capacity(n);
    for k in 0..n {
        let conv = Complex::new(a[k].re * inv_m, a[k].im * inv_m);
        out.push(conv * chirp[k]);
    }
    out
}

// ============================================================================
// Common Algebraic & Pattern-Matching Helpers
// ============================================================================

const MAX_TRANSFORM_DEPTH: usize = 24;

/// Resolve Greek aliases (e.g. `"omega"` <-> `"ω"`) when matching against an expression's variables.
pub(crate) fn resolve_input_var(expr: &Expr, var: &str) -> String {
    let trimmed = var.trim();
    if has_var(expr, trimmed) {
        return trimmed.to_string();
    }
    let alt = match trimmed {
        "omega" | "\\omega" => Some("ω"),
        "ω" => Some("omega"),
        "tau" | "\\tau" => Some("τ"),
        "τ" => Some("tau"),
        "xi" | "\\xi" => Some("ξ"),
        "ξ" => Some("xi"),
        "theta" | "\\theta" => Some("θ"),
        "θ" => Some("theta"),
        _ => None,
    };
    if let Some(a) = alt
        && has_var(expr, a)
    {
        return a.to_string();
    }
    match trimmed {
        "omega" | "\\omega" => "ω".to_string(),
        _ => trimmed.to_string(),
    }
}

fn has_var(expr: &Expr, var: &str) -> bool {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    vars.contains(var)
}

fn is_zero(expr: &Expr) -> bool {
    match expr {
        Expr::Num(v) => *v == 0.0,
        _ => matches!(simplify(expr), Expr::Num(v) if v == 0.0),
    }
}

fn is_one(expr: &Expr) -> bool {
    match expr {
        Expr::Num(v) => (*v - 1.0).abs() < 1e-14,
        _ => matches!(simplify(expr), Expr::Num(v) if (v - 1.0).abs() < 1e-14),
    }
}

fn eval_const_real(expr: &Expr) -> Option<f64> {
    eval(expr, &HashMap::new()).ok().filter(|v| v.is_finite())
}

fn as_exp_arg(expr: &Expr) -> Option<Expr> {
    match expr {
        Expr::Call(name, arg) if name == "exp" => Some((**arg).clone()),
        Expr::Pow(base, exp) if matches!(base.as_ref(), Expr::Var(v) if v == "e") => {
            Some((**exp).clone())
        }
        _ => None,
    }
}

fn as_abs_arg(expr: &Expr) -> Option<Expr> {
    match expr {
        Expr::Abs(u) => Some((**u).clone()),
        Expr::Call(name, u) if name == "abs" => Some((**u).clone()),
        _ => None,
    }
}

fn is_heaviside_name(name: &str) -> bool {
    matches!(name, "heaviside" | "step" | "unit_step" | "H" | "u")
}

fn is_delta_name(name: &str) -> bool {
    matches!(name, "delta" | "dirac" | "dirac_delta")
}

fn is_builtin_fn_name(name: &str) -> bool {
    matches!(
        name,
        "sin"
            | "cos"
            | "tan"
            | "cot"
            | "sec"
            | "csc"
            | "arcsin"
            | "arccos"
            | "arctan"
            | "asin"
            | "acos"
            | "atan"
            | "sinh"
            | "cosh"
            | "tanh"
            | "coth"
            | "sech"
            | "csch"
            | "asinh"
            | "acosh"
            | "atanh"
            | "exp"
            | "ln"
            | "log"
            | "log2"
            | "log10"
            | "sqrt"
            | "cbrt"
            | "abs"
            | "floor"
            | "ceil"
            | "round"
            | "sign"
            | "sgn"
            | "ramp"
            | "rect"
            | "sinc"
            | "heaviside"
            | "step"
            | "unit_step"
            | "H"
            | "delta"
            | "dirac"
            | "dirac_delta"
            | "erf"
            | "erfc"
            | "erfi"
            | "gamma"
            | "Gamma"
            | "lgamma"
            | "zeta"
            | "Si"
            | "Ci"
            | "Ei"
            | "li"
            | "E1"
            | "lambertw"
            | "W"
    )
}

fn make_exp(arg: Expr) -> Expr {
    let s = simplify(&arg);
    if is_zero(&s) {
        return Expr::Num(1.0);
    }
    Expr::Pow(Box::new(Expr::Var("e".into())), Box::new(s))
}

fn add_e(a: Expr, b: Expr) -> Expr {
    if is_zero(&a) {
        return b;
    }
    if is_zero(&b) {
        return a;
    }
    if let Expr::Neg(inner) = b {
        return Expr::Sub(Box::new(a), inner);
    }
    Expr::Add(Box::new(a), Box::new(b))
}

fn sub_e(a: Expr, b: Expr) -> Expr {
    if is_zero(&b) {
        return a;
    }
    if is_zero(&a) {
        return neg_e(b);
    }
    if let Expr::Neg(inner) = b {
        return Expr::Add(Box::new(a), inner);
    }
    Expr::Sub(Box::new(a), Box::new(b))
}

fn neg_e(a: Expr) -> Expr {
    match a {
        Expr::Num(v) => Expr::Num(if v == 0.0 { 0.0 } else { -v }),
        Expr::Neg(inner) => *inner,
        other => Expr::Neg(Box::new(other)),
    }
}

fn mul_e(a: Expr, b: Expr) -> Expr {
    if is_zero(&a) || is_zero(&b) {
        return Expr::Num(0.0);
    }
    if is_one(&a) {
        return b;
    }
    if is_one(&b) {
        return a;
    }
    if matches!(a, Expr::Num(v) if (v + 1.0).abs() < 1e-14) {
        return neg_e(b);
    }
    if matches!(b, Expr::Num(v) if (v + 1.0).abs() < 1e-14) {
        return neg_e(a);
    }
    Expr::Mul(Box::new(a), Box::new(b))
}

fn div_e(a: Expr, b: Expr) -> Expr {
    if is_zero(&a) {
        return Expr::Num(0.0);
    }
    if is_one(&b) {
        return a;
    }
    if matches!(b, Expr::Num(v) if (v + 1.0).abs() < 1e-14) {
        return neg_e(a);
    }
    Expr::Div(Box::new(a), Box::new(b))
}

fn pow_e(base: Expr, exp: Expr) -> Expr {
    if is_zero(&exp) {
        return Expr::Num(1.0);
    }
    if is_one(&exp) {
        return base;
    }
    Expr::Pow(Box::new(base), Box::new(exp))
}

fn clean_f64_expr(v: f64) -> Expr {
    if v.abs() < 1e-12 {
        return Expr::Num(0.0);
    }
    let rounded = v.round();
    if (v - rounded).abs() < 1e-11 && rounded.abs() < 1e12 {
        return Expr::Num(rounded);
    }
    if let Some(r) = approx_rational(v, 1_000, 1e-11) {
        return rational_to_expr(r);
    }
    Expr::Num(v)
}

fn approx_rational(v: f64, max_den: i128, tol: f64) -> Option<Rational> {
    if !v.is_finite() {
        return None;
    }
    let sign = if v < 0.0 { -1_i128 } else { 1_i128 };
    let x = v.abs();
    // Continued fraction convergents
    let mut h0 = 0_i128;
    let mut h1 = 1_i128;
    let mut k0 = 1_i128;
    let mut k1 = 0_i128;
    let mut rem = x;
    for _ in 0..24 {
        let a = rem.floor() as i128;
        let h2 = a.checked_mul(h1)?.checked_add(h0)?;
        let k2 = a.checked_mul(k1)?.checked_add(k0)?;
        if k2 > max_den {
            break;
        }
        h0 = h1;
        h1 = h2;
        k0 = k1;
        k1 = k2;
        let approx = (h1 as f64) / (k1 as f64);
        if (approx - x).abs() <= tol * (1.0 + x) {
            return Rational::new(sign * h1, k1);
        }
        let frac = rem - (a as f64);
        if frac < 1e-13 {
            break;
        }
        rem = 1.0 / frac;
    }
    None
}

fn clean_angle_expr(theta: f64) -> Expr {
    // Recognize clean rational multiples of pi (e.g. pi/2, pi/3, pi/4, pi/6, 2*pi/3)
    if let Some(r) = approx_rational(theta / PI, 24, 1e-11)
        && !r.is_zero()
    {
        return simplify(&mul_e(rational_to_expr(r), Expr::Var("pi".into())));
    }
    clean_f64_expr(theta)
}

fn factorial_u64(n: u32) -> f64 {
    let mut acc = 1.0_f64;
    for k in 2..=n {
        acc *= k as f64;
    }
    acc
}

fn extract_nonneg_int(expr: &Expr) -> Option<u32> {
    let v = eval_const_real(expr)?;
    if v >= 0.0 && (v - v.round()).abs() < 1e-12 && v <= 20.0 {
        Some(v.round() as u32)
    } else {
        None
    }
}

fn extract_int(expr: &Expr) -> Option<i64> {
    let v = eval_const_real(expr)?;
    if (v - v.round()).abs() < 1e-12 && v.abs() <= 1000.0 {
        Some(v.round() as i64)
    } else {
        None
    }
}

/// Structurally extract `(a, b)` such that `expr == a * var + b`, with `a, b` independent of `var`.
fn extract_linear(expr: &Expr, var: &str) -> Option<(Expr, Expr)> {
    if !has_var(expr, var) {
        return Some((Expr::Num(0.0), expr.clone()));
    }
    match expr {
        Expr::Var(v) if v == var => Some((Expr::Num(1.0), Expr::Num(0.0))),
        Expr::Neg(inner) => {
            let (a, b) = extract_linear(inner, var)?;
            Some((simplify(&neg_e(a)), simplify(&neg_e(b))))
        }
        Expr::Add(x, y) => {
            let (ax, bx) = extract_linear(x, var)?;
            let (ay, by) = extract_linear(y, var)?;
            Some((simplify(&add_e(ax, ay)), simplify(&add_e(bx, by))))
        }
        Expr::Sub(x, y) => {
            let (ax, bx) = extract_linear(x, var)?;
            let (ay, by) = extract_linear(y, var)?;
            Some((simplify(&sub_e(ax, ay)), simplify(&sub_e(bx, by))))
        }
        Expr::Mul(x, y) => {
            if !has_var(x, var) {
                let (ay, by) = extract_linear(y, var)?;
                Some((
                    simplify(&mul_e((**x).clone(), ay)),
                    simplify(&mul_e((**x).clone(), by)),
                ))
            } else if !has_var(y, var) {
                let (ax, bx) = extract_linear(x, var)?;
                Some((
                    simplify(&mul_e(ax, (**y).clone())),
                    simplify(&mul_e(bx, (**y).clone())),
                ))
            } else {
                None
            }
        }
        Expr::Div(x, y) if !has_var(y, var) => {
            let (ax, bx) = extract_linear(x, var)?;
            Some((
                simplify(&div_e(ax, (**y).clone())),
                simplify(&div_e(bx, (**y).clone())),
            ))
        }
        Expr::Pow(base, exp) => {
            let e = extract_nonneg_int(exp)?;
            match e {
                0 => Some((Expr::Num(0.0), Expr::Num(1.0))),
                1 => extract_linear(base, var),
                _ => None,
            }
        }
        _ => None,
    }
}

/// Structurally extract `(a, b, c)` such that `expr == a * var^2 + b * var + c`,
/// with `a, b, c` independent of `var`.
fn extract_quadratic(expr: &Expr, var: &str) -> Option<(Expr, Expr, Expr)> {
    if !has_var(expr, var) {
        return Some((Expr::Num(0.0), Expr::Num(0.0), expr.clone()));
    }
    match expr {
        Expr::Var(v) if v == var => Some((Expr::Num(0.0), Expr::Num(1.0), Expr::Num(0.0))),
        Expr::Neg(inner) => {
            let (a, b, c) = extract_quadratic(inner, var)?;
            Some((
                simplify(&neg_e(a)),
                simplify(&neg_e(b)),
                simplify(&neg_e(c)),
            ))
        }
        Expr::Add(x, y) => {
            let (a1, b1, c1) = extract_quadratic(x, var)?;
            let (a2, b2, c2) = extract_quadratic(y, var)?;
            Some((
                simplify(&add_e(a1, a2)),
                simplify(&add_e(b1, b2)),
                simplify(&add_e(c1, c2)),
            ))
        }
        Expr::Sub(x, y) => {
            let (a1, b1, c1) = extract_quadratic(x, var)?;
            let (a2, b2, c2) = extract_quadratic(y, var)?;
            Some((
                simplify(&sub_e(a1, a2)),
                simplify(&sub_e(b1, b2)),
                simplify(&sub_e(c1, c2)),
            ))
        }
        Expr::Mul(x, y) => {
            let (a1, b1, c1) = extract_quadratic(x, var)?;
            let (a2, b2, c2) = extract_quadratic(y, var)?;
            // Degree check: result must have degree <= 2
            let d1 = if !is_zero(&a1) {
                2
            } else if !is_zero(&b1) {
                1
            } else {
                0
            };
            let d2 = if !is_zero(&a2) {
                2
            } else if !is_zero(&b2) {
                1
            } else {
                0
            };
            if d1 + d2 > 2 {
                return None;
            }
            let a = simplify(&add_e(
                add_e(mul_e(a1.clone(), c2.clone()), mul_e(b1.clone(), b2.clone())),
                mul_e(c1.clone(), a2.clone()),
            ));
            let b = simplify(&add_e(
                mul_e(b1, c2.clone()),
                mul_e(c1.clone(), b2),
            ));
            let c = simplify(&mul_e(c1, c2));
            Some((a, b, c))
        }
        Expr::Div(x, y) if !has_var(y, var) => {
            let (a, b, c) = extract_quadratic(x, var)?;
            Some((
                simplify(&div_e(a, (**y).clone())),
                simplify(&div_e(b, (**y).clone())),
                simplify(&div_e(c, (**y).clone())),
            ))
        }
        Expr::Pow(base, exp) => {
            let e = extract_nonneg_int(exp)?;
            match e {
                0 => Some((Expr::Num(0.0), Expr::Num(0.0), Expr::Num(1.0))),
                1 => extract_quadratic(base, var),
                2 => {
                    let (a, b) = extract_linear(base, var)?;
                    let c2 = simplify(&pow_e(a.clone(), Expr::Num(2.0)));
                    let c1 = simplify(&mul_e(Expr::Num(2.0), mul_e(a, b.clone())));
                    let c0 = simplify(&pow_e(b, Expr::Num(2.0)));
                    Some((c2, c1, c0))
                }
                _ => None,
            }
        }
        _ => None,
    }
}

fn contains_step_or_delta(expr: &Expr) -> bool {
    match expr {
        Expr::Call(name, arg) => {
            is_heaviside_name(name) || is_delta_name(name) || contains_step_or_delta(arg)
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) => contains_step_or_delta(a),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b) => contains_step_or_delta(a) || contains_step_or_delta(b),
        _ => false,
    }
}

/// Laplace-aware expansion: distributes sums and small integer powers EXCEPT across
/// products containing `heaviside`/`delta`, so the second shifting theorem sees
/// `heaviside(t - a) * g(t - a)` intact before shifting `t -> t + a`.
fn expand_for_laplace(expr: &Expr, var: &str) -> Expr {
    match expr {
        Expr::Neg(a) => neg_e(expand_for_laplace(a, var)),
        Expr::Add(a, b) => add_e(expand_for_laplace(a, var), expand_for_laplace(b, var)),
        Expr::Sub(a, b) => sub_e(expand_for_laplace(a, var), expand_for_laplace(b, var)),
        Expr::Mul(a, b) => {
            if contains_step_or_delta(a) || contains_step_or_delta(b) {
                return mul_e((**a).clone(), (**b).clone());
            }
            let ea = expand_for_laplace(a, var);
            let eb = expand_for_laplace(b, var);
            distribute_sum_mul(&ea, &eb)
        }
        Expr::Div(a, b) if !has_var(b, var) => {
            if contains_step_or_delta(a) {
                return div_e((**a).clone(), (**b).clone());
            }
            let ea = expand_for_laplace(a, var);
            distribute_sum_div(&ea, b)
        }
        Expr::Pow(base, exp) => {
            if let Some(n) = extract_nonneg_int(exp)
                && (2..=8).contains(&n)
                && matches!(base.as_ref(), Expr::Add(_, _) | Expr::Sub(_, _))
            {
                let eb = expand_for_laplace(base, var);
                let mut acc = eb.clone();
                for _ in 1..n {
                    acc = distribute_sum_mul(&acc, &eb);
                }
                return acc;
            }
            expr.clone()
        }
        other => other.clone(),
    }
}

/// Expand products of sums and small integer powers so linearity can split additive terms,
/// without touching arguments inside transcendental/distribution calls.
fn expand_for_transform(expr: &Expr, var: &str) -> Expr {
    match expr {
        Expr::Neg(a) => neg_e(expand_for_transform(a, var)),
        Expr::Add(a, b) => add_e(
            expand_for_transform(a, var),
            expand_for_transform(b, var),
        ),
        Expr::Sub(a, b) => sub_e(
            expand_for_transform(a, var),
            expand_for_transform(b, var),
        ),
        Expr::Mul(a, b) => {
            let ea = expand_for_transform(a, var);
            let eb = expand_for_transform(b, var);
            distribute_sum_mul(&ea, &eb)
        }
        Expr::Div(a, b) if !has_var(b, var) => {
            let ea = expand_for_transform(a, var);
            distribute_sum_div(&ea, b)
        }
        Expr::Pow(base, exp) => {
            if let Some(n) = extract_nonneg_int(exp)
                && (2..=8).contains(&n)
                && matches!(base.as_ref(), Expr::Add(_, _) | Expr::Sub(_, _))
            {
                let eb = expand_for_transform(base, var);
                let mut acc = eb.clone();
                for _ in 1..n {
                    acc = distribute_sum_mul(&acc, &eb);
                }
                return acc;
            }
            expr.clone()
        }
        other => other.clone(),
    }
}

fn distribute_sum_mul(a: &Expr, b: &Expr) -> Expr {
    match (a, b) {
        (Expr::Add(a1, a2), _) => add_e(distribute_sum_mul(a1, b), distribute_sum_mul(a2, b)),
        (Expr::Sub(a1, a2), _) => sub_e(distribute_sum_mul(a1, b), distribute_sum_mul(a2, b)),
        (_, Expr::Add(b1, b2)) => add_e(distribute_sum_mul(a, b1), distribute_sum_mul(a, b2)),
        (_, Expr::Sub(b1, b2)) => sub_e(distribute_sum_mul(a, b1), distribute_sum_mul(a, b2)),
        _ => mul_e(a.clone(), b.clone()),
    }
}

fn distribute_sum_div(a: &Expr, den: &Expr) -> Expr {
    match a {
        Expr::Add(a1, a2) => add_e(distribute_sum_div(a1, den), distribute_sum_div(a2, den)),
        Expr::Sub(a1, a2) => sub_e(distribute_sum_div(a1, den), distribute_sum_div(a2, den)),
        _ => div_e(a.clone(), den.clone()),
    }
}

/// Flatten a product/quotient into `(const_factor, var_factors)`.
/// Factors in a denominator independent of `var` are folded into `const_factor`.
/// Factors in a denominator depending on `var` are kept as `Pow(f, -1)` or `Div(1, f)`.
fn split_mul_const_and_var(expr: &Expr, var: &str) -> (Expr, Vec<Expr>) {
    let mut const_num = Vec::new();
    let mut const_den = Vec::new();
    let mut var_factors = Vec::new();

    fn rec(
        e: &Expr,
        var: &str,
        const_num: &mut Vec<Expr>,
        const_den: &mut Vec<Expr>,
        var_factors: &mut Vec<Expr>,
    ) {
        if !has_var(e, var) {
            const_num.push(e.clone());
            return;
        }
        match e {
            Expr::Neg(inner) => {
                const_num.push(Expr::Num(-1.0));
                rec(inner, var, const_num, const_den, var_factors);
            }
            Expr::Mul(a, b) => {
                rec(a, var, const_num, const_den, var_factors);
                rec(b, var, const_num, const_den, var_factors);
            }
            Expr::Div(a, b) => {
                rec(a, var, const_num, const_den, var_factors);
                if !has_var(b, var) {
                    const_den.push((**b).clone());
                } else {
                    var_factors.push(Expr::Div(Box::new(Expr::Num(1.0)), b.clone()));
                }
            }
            other => var_factors.push(other.clone()),
        }
    }

    rec(expr, var, &mut const_num, &mut const_den, &mut var_factors);

    let num = const_num
        .into_iter()
        .reduce(mul_e)
        .unwrap_or(Expr::Num(1.0));
    let den = const_den
        .into_iter()
        .reduce(mul_e)
        .unwrap_or(Expr::Num(1.0));
    let c = simplify(&div_e(num, den));
    (c, var_factors)
}

fn clean_transform_expr(expr: &Expr) -> Expr {
    let s = simplify(expr);
    clean_pow_abs(&s)
}

fn clean_pow_abs(expr: &Expr) -> Expr {
    match expr {
        Expr::Neg(a) => neg_e(clean_pow_abs(a)),
        Expr::Add(a, b) => add_e(clean_pow_abs(a), clean_pow_abs(b)),
        Expr::Sub(a, b) => sub_e(clean_pow_abs(a), clean_pow_abs(b)),
        Expr::Mul(a, b) => mul_e(clean_pow_abs(a), clean_pow_abs(b)),
        Expr::Div(a, b) => div_e(clean_pow_abs(a), clean_pow_abs(b)),
        Expr::Pow(a, b) => {
            let ca = clean_pow_abs(a);
            let cb = clean_pow_abs(b);
            // (-u)^2 -> u^2
            if let Expr::Num(p) = cb
                && (p - 2.0).abs() < 1e-14
                && let Expr::Neg(inner) = ca
            {
                return Expr::Pow(inner, Box::new(Expr::Num(2.0)));
            }
            pow_e(ca, cb)
        }
        Expr::Abs(a) => {
            let ca = clean_pow_abs(a);
            match ca {
                Expr::Neg(inner) => Expr::Abs(inner),
                Expr::Sub(l, r) if matches!(l.as_ref(), Expr::Num(_)) && !matches!(r.as_ref(), Expr::Num(_)) => {
                    // |a - t| -> |t - a|
                    Expr::Abs(Box::new(Expr::Sub(r, l)))
                }
                other => Expr::Abs(Box::new(other)),
            }
        }
        Expr::Call(name, arg) => {
            let ca = clean_pow_abs(arg);
            if is_delta_name(name)
                && let Expr::Sub(l, r) = &ca
                && matches!(l.as_ref(), Expr::Num(_))
                && !matches!(r.as_ref(), Expr::Num(_))
            {
                return Expr::Call(name.clone(), Box::new(Expr::Sub(r.clone(), l.clone())));
            }
            simplify(&Expr::Call(name.clone(), Box::new(ca)))
        }
        other => other.clone(),
    }
}

/// Clean Fourier expressions: cancel `pi/pi`, `sqrt(pi)*sqrt(pi) -> pi`, `i^2 -> -1`, `|-t| -> |t|`.
fn clean_fourier_expr(expr: &Expr) -> Expr {
    let c = clean_pow_abs(expr);
    let c = simplify_imaginary_and_pi(&c);
    simplify(&clean_pow_abs(&c))
}

fn is_pure_real_const(expr: &Expr) -> bool {
    let mut vars = BTreeSet::new();
    collect_vars(expr, &mut vars);
    vars.remove("pi");
    vars.remove("π");
    vars.remove("e");
    vars.is_empty() && eval_const_real(expr).is_some()
}

fn format_clean_pi_const(val: f64) -> Option<Expr> {
    if !val.is_finite() {
        return None;
    }
    if val.abs() < 1e-12 {
        return Some(Expr::Num(0.0));
    }
    if let Some(r) = approx_rational(val, 1000, 1e-11) {
        return Some(rational_to_expr(r));
    }
    if let Some(r) = approx_rational(val / PI, 1000, 1e-11) {
        return Some(simplify(&mul_e(rational_to_expr(r), Expr::Var("pi".into()))));
    }
    let sqrt_pi = PI.sqrt();
    if let Some(r) = approx_rational(val / sqrt_pi, 1000, 1e-11) {
        return Some(simplify(&mul_e(
            rational_to_expr(r),
            Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into()))),
        )));
    }
    None
}

fn simplify_mul_div_constants(expr: &Expr) -> Expr {
    let mut const_num = Vec::new();
    let mut const_den = Vec::new();
    let mut var_num = Vec::new();
    let mut var_den = Vec::new();

    fn collect(
        e: &Expr,
        in_den: bool,
        cn: &mut Vec<Expr>,
        cd: &mut Vec<Expr>,
        vn: &mut Vec<Expr>,
        vd: &mut Vec<Expr>,
    ) {
        if is_pure_real_const(e) {
            if in_den {
                cd.push(e.clone());
            } else {
                cn.push(e.clone());
            }
            return;
        }
        match e {
            Expr::Neg(a) => {
                if in_den {
                    cd.push(Expr::Num(-1.0));
                } else {
                    cn.push(Expr::Num(-1.0));
                }
                collect(a, in_den, cn, cd, vn, vd);
            }
            Expr::Mul(a, b) => {
                collect(a, in_den, cn, cd, vn, vd);
                collect(b, in_den, cn, cd, vn, vd);
            }
            Expr::Div(a, b) => {
                collect(a, in_den, cn, cd, vn, vd);
                collect(b, !in_den, cn, cd, vn, vd);
            }
            other => {
                if in_den {
                    vd.push(other.clone());
                } else {
                    vn.push(other.clone());
                }
            }
        }
    }

    collect(
        expr,
        false,
        &mut const_num,
        &mut const_den,
        &mut var_num,
        &mut var_den,
    );

    if const_num.is_empty() && const_den.is_empty() {
        return expr.clone();
    }

    let c_num_val = const_num
        .iter()
        .try_fold(1.0_f64, |acc, e| Some(acc * eval_const_real(e)?));
    let c_den_val = const_den
        .iter()
        .try_fold(1.0_f64, |acc, e| Some(acc * eval_const_real(e)?));

    let combined_const = match (c_num_val, c_den_val) {
        (Some(nv), Some(dv)) if dv.abs() > 1e-15 => {
            format_clean_pi_const(nv / dv)
        }
        _ => None,
    };

    let Some(c_expr) = combined_const else {
        return expr.clone();
    };
    if is_zero(&c_expr) {
        return Expr::Num(0.0);
    }

    let vn_expr = var_num.into_iter().reduce(mul_e);
    let vd_expr = var_den.into_iter().reduce(mul_e);
    let num = match vn_expr {
        Some(v) => mul_e(c_expr, v),
        None => c_expr,
    };
    match vd_expr {
        Some(d) => div_e(num, d),
        None => num,
    }
}

fn simplify_imaginary_and_pi(expr: &Expr) -> Expr {
    match expr {
        Expr::Neg(a) => neg_e(simplify_imaginary_and_pi(a)),
        Expr::Add(a, b) => add_e(simplify_imaginary_and_pi(a), simplify_imaginary_and_pi(b)),
        Expr::Sub(a, b) => sub_e(simplify_imaginary_and_pi(a), simplify_imaginary_and_pi(b)),
        Expr::Mul(a, b) => {
            let sa = simplify_imaginary_and_pi(a);
            let sb = simplify_imaginary_and_pi(b);
            // i * i -> -1
            if matches!(&sa, Expr::Var(v) if v == "i") && matches!(&sb, Expr::Var(v) if v == "i") {
                return Expr::Num(-1.0);
            }
            simplify_mul_div_constants(&mul_e(sa, sb))
        }
        Expr::Div(a, b) => {
            let sa = simplify_imaginary_and_pi(a);
            let sb = simplify_imaginary_and_pi(b);
            simplify_mul_div_constants(&div_e(sa, sb))
        }
        Expr::Pow(a, b) => {
            let sa = simplify_imaginary_and_pi(a);
            let sb = simplify_imaginary_and_pi(b);
            if matches!(&sa, Expr::Var(v) if v == "i")
                && let Some(n) = extract_nonneg_int(&sb)
            {
                return match n % 4 {
                    0 => Expr::Num(1.0),
                    1 => Expr::Var("i".into()),
                    2 => Expr::Num(-1.0),
                    _ => Expr::Neg(Box::new(Expr::Var("i".into()))),
                };
            }
            pow_e(sa, sb)
        }
        Expr::Call(name, arg) => {
            let sa = simplify_imaginary_and_pi(arg);
            Expr::Call(name.clone(), Box::new(sa))
        }
        Expr::Abs(arg) => Expr::Abs(Box::new(simplify_imaginary_and_pi(arg))),
        other => other.clone(),
    }
}

/// Extract positive square root symbolically: `a^2 -> a`, `9 -> 3`, `4*a^2 -> 2*a`, else `sqrt(expr)`.
fn symbolic_sqrt_positive(expr: &Expr) -> Result<Expr, String> {
    let s = simplify(expr);
    if let Some(v) = eval_const_real(&s) {
        if v <= 0.0 {
            return Err("Pozitif parametre bekleniyordu (değer <= 0)".into());
        }
        if let Some(r) = approx_rational(v, 10_000, 1e-12)
            && let (Some((kn, rn)), Some((kd, rd))) =
                (simplify_radical_int(r.num), simplify_radical_int(r.den))
                && rn == 1
                && rd == 1
                && let Some(root_r) = Rational::new(kn, kd)
            {
                return Ok(rational_to_expr(root_r));
            }
        return Ok(Expr::Call("sqrt".into(), Box::new(s)));
    }
    match &s {
        Expr::Pow(base, exp) if extract_nonneg_int(exp) == Some(2) => Ok((**base).clone()),
        Expr::Mul(a, b) => {
            if let (Ok(sa), Ok(sb)) = (symbolic_sqrt_positive(a), symbolic_sqrt_positive(b))
                && (!matches!(sa, Expr::Call(ref n, _) if n == "sqrt")
                    || !matches!(sb, Expr::Call(ref n, _) if n == "sqrt"))
            {
                return Ok(simplify(&mul_e(sa, sb)));
            }
            Ok(Expr::Call("sqrt".into(), Box::new(s)))
        }
        _ => Ok(Expr::Call("sqrt".into(), Box::new(s))),
    }
}

/// Check that a parameter (if purely numeric) is strictly positive; symbolic parameters are accepted.
fn check_positive_param(param: &Expr, context: &str) -> Result<(), String> {
    if let Some(v) = eval_const_real(param)
        && v <= 0.0
    {
        return Err(format!(
            "{context}: parametre pozitif olmalıdır (verilen değer: {v})"
        ));
    }
    Ok(())
}

/// Check that a parameter (if purely numeric) is nonzero.
fn check_nonzero_param(param: &Expr, context: &str) -> Result<(), String> {
    if let Some(v) = eval_const_real(param)
        && v.abs() < 1e-15
    {
        return Err(format!("{context}: parametre sıfır olamaz"));
    }
    Ok(())
}

/// Convert unknown function name `f` to its Laplace transform symbol `F` (e.g. `f -> F`, `y -> Y`).
fn laplace_image_name(base: &str) -> String {
    let mut chars = base.chars();
    let Some(first) = chars.next() else {
        return "F".to_string();
    };
    let rest: String = chars.collect();
    if first.is_ascii_lowercase() {
        format!("{}{}", first.to_ascii_uppercase(), rest)
    } else {
        format!("L_{base}")
    }
}

// ============================================================================
// 1. Symbolic Laplace Transform
// ============================================================================

fn laplace_expr(expr: &Expr, t: &str, s: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Laplace dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let e = simplify(expr);
    if is_zero(&e) {
        return Ok(Expr::Num(0.0));
    }

    // For real s>0 integrate the sine transform from s to infinity.
    if let Expr::Div(a, b) = &e
        && matches!(&**b,Expr::Var(v) if v==t)
        && let Expr::Call(f, u) = &**a
        && f == "sin"
        && let Some((frequency, Expr::Num(0.))) = extract_linear(u, t)
    {
        return Ok(Expr::Call(
            "arctan".into(),
            Box::new(div_e(frequency, Expr::Var(s.into()))),
        ));
    }
    // Differentiate Gamma(alpha+1)/s^(alpha+1) at alpha=0.
    if let Expr::Call(f, u) = &e
        && f == "ln"
        && let Some((scale, Expr::Num(0.))) = extract_linear(u, t)
        && crate::eval(&scale, &Default::default()).is_ok_and(|k| k > 0. && k.is_finite())
    {
        let z = Expr::Var(s.into());
        let log = Expr::Call("ln".into(), Box::new(simplify(&div_e(z.clone(), scale))));
        return Ok(neg_e(div_e(add_e(log, Expr::Var("γ".into())), z)));
    }

    // Linearity: Add / Sub / Neg / scalar Div
    match &e {
        Expr::Neg(a) => return Ok(simplify(&neg_e(laplace_expr(a, t, s, depth + 1)?))),
        Expr::Add(a, b) => {
            let la = laplace_expr(a, t, s, depth + 1)?;
            let lb = laplace_expr(b, t, s, depth + 1)?;
            return Ok(simplify(&add_e(la, lb)));
        }
        Expr::Sub(a, b) => {
            let la = laplace_expr(a, t, s, depth + 1)?;
            let lb = laplace_expr(b, t, s, depth + 1)?;
            return Ok(simplify(&sub_e(la, lb)));
        }
        Expr::Div(a, b) if !has_var(b, t) => {
            let la = laplace_expr(a, t, s, depth + 1)?;
            return Ok(simplify(&div_e(la, (**b).clone())));
        }
        _ => {}
    }

    // Unknown derivative variable `f'`, `f''`, `f^{(n)}` (from Leibniz `\frac{df}{dt}` or primes)
    if let Expr::Var(name) = &e {
        let (base, ord) = split_deriv_var(name);
        if ord >= 1 && !base.is_empty() && base != t {
            return Ok(laplace_unknown_derivative(base, ord, s));
        }
    }

    // Constant w.r.t. t (and not an unknown derivative variable): L{c} = c / s
    if !has_var(&e, t) {
        if let Some(d_res) = try_laplace_unknown_deriv_product(&e, t, s) {
            return Ok(d_res);
        }
        return Ok(simplify(&div_e(e, Expr::Var(s.into()))));
    }

    // Split into constant scalar * t-dependent factors
    let (const_c, factors) = split_mul_const_and_var(&e, t);
    if factors.is_empty() {
        return Ok(simplify(&div_e(const_c, Expr::Var(s.into()))));
    }

    let core = laplace_product(&factors, t, s, depth + 1)?;
    Ok(simplify(&mul_e(const_c, core)))
}

fn try_laplace_unknown_deriv_product(expr: &Expr, t: &str, s: &str) -> Option<Expr> {
    match expr {
        Expr::Var(name) => {
            let (base, ord) = split_deriv_var(name);
            if ord >= 1 && !base.is_empty() && base != t {
                return Some(laplace_unknown_derivative(base, ord, s));
            }
            None
        }
        Expr::Mul(a, b) => {
            if let Some(la) = try_laplace_unknown_deriv_product(a, t, s) {
                return Some(simplify(&mul_e(la, (**b).clone())));
            }
            if let Some(lb) = try_laplace_unknown_deriv_product(b, t, s) {
                return Some(simplify(&mul_e((**a).clone(), lb)));
            }
            None
        }
        Expr::Div(a, b) => {
            let la = try_laplace_unknown_deriv_product(a, t, s)?;
            Some(simplify(&div_e(la, (**b).clone())))
        }
        Expr::Neg(a) => Some(simplify(&neg_e(try_laplace_unknown_deriv_product(a, t, s)?))),
        _ => None,
    }
}

fn laplace_unknown_derivative(base: &str, order: usize, s: &str) -> Expr {
    let f_s = Expr::Call(laplace_image_name(base), Box::new(Expr::Var(s.into())));
    let s_var = Expr::Var(s.into());
    let mut acc = mul_e(pow_e(s_var.clone(), Expr::Num(order as f64)), f_s);
    for k in 0..order {
        let s_pow = order - 1 - k;
        let fk0 = Expr::Call(canonical_deriv_var(base, k), Box::new(Expr::Num(0.0)));
        let term = if s_pow == 0 {
            fk0
        } else {
            mul_e(pow_e(s_var.clone(), Expr::Num(s_pow as f64)), fk0)
        };
        acc = sub_e(acc, term);
    }
    simplify(&acc)
}

fn laplace_product(factors: &[Expr], t: &str, s: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Laplace dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }

    // 1. Dirac delta factor (sifting property): g(t) * delta(c*t + d)
    if let Some(idx) = factors.iter().position(|f| matches!(f, Expr::Call(n, _) if is_delta_name(n))) {
        let Expr::Call(_, arg) = &factors[idx] else {
            unreachable!()
        };
        let (c, d) = extract_linear(arg, t).ok_or_else(|| {
            "Dirac delta argümanı zaman değişkeninde doğrusal olmalıdır".to_string()
        })?;
        check_nonzero_param(&c, "Dirac delta")?;
        // delta(c*t + d) = (1/|c|) * delta(t - a), where a = -d / c
        let a = simplify(&div_e(neg_e(d), c.clone()));
        if let Some(av) = eval_const_real(&a)
            && av < -1e-12
        {
            return Ok(Expr::Num(0.0));
        }
        let scale = if let Some(cv) = eval_const_real(&c) {
            div_e(Expr::Num(1.0), clean_f64_expr(cv.abs()))
        } else {
            div_e(Expr::Num(1.0), Expr::Abs(Box::new(c)))
        };
        let rest_at_a = factors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != idx)
            .map(|(_, f)| substitute(f, t, &a))
            .reduce(mul_e)
            .unwrap_or(Expr::Num(1.0));
        let shift_exp = make_exp(neg_e(mul_e(a, Expr::Var(s.into()))));
        return Ok(simplify(&mul_e(scale, mul_e(rest_at_a, shift_exp))));
    }

    // 2. Heaviside step factor (second shifting theorem): g(t) * u(c*t + d)
    if let Some(idx) = factors
        .iter()
        .position(|f| matches!(f, Expr::Call(n, _) if is_heaviside_name(n)))
    {
        let Expr::Call(_, arg) = &factors[idx] else {
            unreachable!()
        };
        let (c, d) = extract_linear(arg, t).ok_or_else(|| {
            "Heaviside basamak fonksiyonu argümanı doğrusal olmalıdır".to_string()
        })?;
        check_nonzero_param(&c, "Heaviside")?;
        let rest_expr = factors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != idx)
            .map(|(_, f)| f.clone())
            .reduce(mul_e)
            .unwrap_or(Expr::Num(1.0));

        // Check sign of c (if numeric negative: u(a - t) = 1 - u(t - a))
        if let Some(cv) = eval_const_real(&c)
            && cv < 0.0
        {
            // c*t + d >= 0 <=> t <= -d/c = a
            let a = simplify(&div_e(neg_e(d), c));
            if let Some(av) = eval_const_real(&a)
                && av <= 0.0
            {
                return Ok(Expr::Num(0.0));
            }
            let full = laplace_expr(&rest_expr, t, s, depth + 1)?;
            let shifted = substitute(&rest_expr, t, &add_e(Expr::Var(t.into()), a.clone()));
            let tail = mul_e(
                make_exp(neg_e(mul_e(a, Expr::Var(s.into())))),
                laplace_expr(&expand_for_transform(&shifted, t), t, s, depth + 1)?,
            );
            return Ok(simplify(&sub_e(full, tail)));
        }

        // c > 0 (or symbolic): u(c*(t - a)) = u(t - a) with a = -d / c
        let a = simplify(&div_e(neg_e(d), c));
        if let Some(av) = eval_const_real(&a)
            && av <= 0.0
        {
            // u(t - a) = 1 for all t >= 0
            return laplace_expr(&rest_expr, t, s, depth + 1);
        }
        let shifted = simplify(&expand(&substitute(
            &rest_expr,
            t,
            &add_e(Expr::Var(t.into()), a.clone()),
        )));
        let l_shifted = laplace_expr(&expand_for_laplace(&shifted, t), t, s, depth + 1)?;
        let exp_factor = make_exp(neg_e(mul_e(a, Expr::Var(s.into()))));
        return Ok(simplify(&mul_e(exp_factor, l_shifted)));
    }

    // 3. Extract exponential factors e^{a*t + b} and c^{a*t + b} (First Shifting Theorem)
    let mut exp_a = Expr::Num(0.0);
    let mut exp_b = Expr::Num(0.0);
    let mut non_exp = Vec::new();
    for f in factors {
        if let Some(u) = as_exp_arg(f)
            && let Some((a, b)) = extract_linear(&u, t)
        {
            exp_a = simplify(&add_e(exp_a, a));
            exp_b = simplify(&add_e(exp_b, b));
            continue;
        }
        if let Expr::Pow(base, exp) = f
            && !has_var(base, t)
            && has_var(exp, t)
            && let Some((a, b)) = extract_linear(exp, t)
        {
            let ln_base = Expr::Call("ln".into(), base.clone());
            exp_a = simplify(&add_e(exp_a, mul_e(a, ln_base.clone())));
            exp_b = simplify(&add_e(exp_b, mul_e(b, ln_base)));
            continue;
        }
        non_exp.push(f.clone());
    }

    if !is_zero(&exp_a) || !is_zero(&exp_b) {
        let scale = make_exp(exp_b);
        if non_exp.is_empty() {
            // L{e^{a*t}} = 1 / (s - a)
            return Ok(simplify(&div_e(
                scale,
                sub_e(Expr::Var(s.into()), exp_a),
            )));
        }
        // First shifting theorem: L{e^{a*t} h(t)}(s) = H(s - a)
        let inner = laplace_product(&non_exp, t, s, depth + 1)?;
        let shifted = substitute(&inner, s, &sub_e(Expr::Var(s.into()), exp_a));
        return Ok(simplify(&mul_e(scale, shifted)));
    }

    // 4. Reduce powers of sin/cos/sinh/cosh (k >= 2) and expand sinh/cosh in multi-factor products
    //    (e.g. sin^2(t), cos^3(t), t*sin^2(t), sinh(t)*cos(t), cosh(t)*sin(2t), sinh(t)*cosh(2t))
    if let Some(reduced) = try_reduce_trig_hyp_factors(factors, t) {
        return laplace_expr(&reduced, t, s, depth + 1);
    }

    // 5. Extract polynomial power t^n factors (Frequency differentiation: L{t^n h(t)} = (-1)^n d^n/ds^n H(s))
    let mut t_pow: u32 = 0;
    let mut rest = Vec::new();
    for f in factors {
        if matches!(f, Expr::Var(v) if v == t) {
            t_pow += 1;
            continue;
        }
        if let Expr::Pow(base, exp) = f
            && matches!(base.as_ref(), Expr::Var(v) if v == t)
            && let Some(k) = extract_nonneg_int(exp)
        {
            t_pow += k;
            continue;
        }
        rest.push(f.clone());
    }

    if rest.is_empty() {
        // L{t^n} = n! / s^{n+1}
        let fact = Expr::Num(factorial_u64(t_pow));
        let den = pow_e(Expr::Var(s.into()), Expr::Num((t_pow + 1) as f64));
        return Ok(simplify(&div_e(fact, den)));
    }

    if t_pow > 0 {
        let mut h = laplace_product(&rest, t, s, depth + 1)?;
        for _ in 0..t_pow {
            h = push_neg_into_div(simplify(&neg_e(differentiate(&h, s)?)));
        }
        return Ok(h);
    }

    // 6. Product of trig functions -> product-to-sum reduction
    if rest.len() >= 2
        && let Some(reduced) = try_trig_hyp_product_to_sum(&rest, t)
    {
        return laplace_expr(&reduced, t, s, depth + 1);
    }

    // 7. Single elementary factor
    if rest.len() == 1 {
        if matches!(rest[0], Expr::Add(_, _) | Expr::Sub(_, _) | Expr::Neg(_)) {
            return laplace_expr(&rest[0], t, s, depth + 1);
        }
        return laplace_single(&rest[0], t, s, depth + 1);
    }

    Err("Bu çarpım ifadesinin sembolik Laplace dönüşümü desteklenmiyor".into())
}

/// Reduce integer powers of `sin`, `cos`, `sinh`, `cosh` (`k >= 2`) via power-reduction /
/// exponential identities, and rewrite `sinh`/`cosh` inside multi-factor products into
/// `(e^u ± e^{-u})/2` so first-shifting handles `sinh*cos`, `cosh*sin`, `sinh*cosh`, `t^n*sinh*cos`, etc.
fn try_reduce_trig_hyp_factors(factors: &[Expr], t: &str) -> Option<Expr> {
    // 1. Any integer power (k >= 2) of sin/cos/sinh/cosh
    for (idx, f) in factors.iter().enumerate() {
        if let Expr::Pow(base, exp) = f
            && let Some(k) = extract_nonneg_int(exp)
            && (2..=10).contains(&k)
            && let Expr::Call(name, arg) = base.as_ref()
            && extract_linear(arg, t).is_some()
        {
            let replacement = match name.as_str() {
                "sin" => {
                    // sin^2(u) = (1 - cos(2u))/2; for k > 2, sin^k(u) = sin^2(u) * sin^{k-2}(u)
                    let two_u = simplify(&mul_e(Expr::Num(2.0), (**arg).clone()));
                    let sq = div_e(
                        sub_e(Expr::Num(1.0), Expr::Call("cos".into(), Box::new(two_u))),
                        Expr::Num(2.0),
                    );
                    if k == 2 {
                        sq
                    } else {
                        mul_e(sq, pow_e((**base).clone(), Expr::Num((k - 2) as f64)))
                    }
                }
                "cos" => {
                    let two_u = simplify(&mul_e(Expr::Num(2.0), (**arg).clone()));
                    let sq = div_e(
                        add_e(Expr::Num(1.0), Expr::Call("cos".into(), Box::new(two_u))),
                        Expr::Num(2.0),
                    );
                    if k == 2 {
                        sq
                    } else {
                        mul_e(sq, pow_e((**base).clone(), Expr::Num((k - 2) as f64)))
                    }
                }
                "sinh" => {
                    // sinh^2(u) = (cosh(2u) - 1) / 2
                    let two_u = simplify(&mul_e(Expr::Num(2.0), (**arg).clone()));
                    let sq = div_e(
                        sub_e(Expr::Call("cosh".into(), Box::new(two_u)), Expr::Num(1.0)),
                        Expr::Num(2.0),
                    );
                    if k == 2 {
                        sq
                    } else {
                        mul_e(sq, pow_e((**base).clone(), Expr::Num((k - 2) as f64)))
                    }
                }
                "cosh" => {
                    // cosh^2(u) = (cosh(2u) + 1) / 2
                    let two_u = simplify(&mul_e(Expr::Num(2.0), (**arg).clone()));
                    let sq = div_e(
                        add_e(Expr::Call("cosh".into(), Box::new(two_u)), Expr::Num(1.0)),
                        Expr::Num(2.0),
                    );
                    if k == 2 {
                        sq
                    } else {
                        mul_e(sq, pow_e((**base).clone(), Expr::Num((k - 2) as f64)))
                    }
                }
                _ => continue,
            };
            let combined = factors
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != idx)
                .map(|(_, other)| other.clone())
                .fold(replacement, mul_e);
            return Some(expand_for_laplace(&combined, t));
        }
    }

    // 2. Rewrite sinh(u) / cosh(u) as (e^u ± e^{-u})/2 whenever multiplied by another factor
    //    (covers sinh*cos, sinh*sin, cosh*cos, cosh*sin, sinh*cosh, t*sinh*cos, etc.)
    if factors.len() >= 2 {
        for (idx, f) in factors.iter().enumerate() {
            if let Expr::Call(name, arg) = f
                && matches!(name.as_str(), "sinh" | "cosh")
                && extract_linear(arg, t).is_some()
            {
                let eu = make_exp((**arg).clone());
                let emu = make_exp(neg_e((**arg).clone()));
                let repl = if name == "sinh" {
                    div_e(sub_e(eu, emu), Expr::Num(2.0))
                } else {
                    div_e(add_e(eu, emu), Expr::Num(2.0))
                };
                let combined = factors
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != idx)
                    .map(|(_, other)| other.clone())
                    .fold(repl, mul_e);
                return Some(expand_for_laplace(&combined, t));
            }
        }
    }

    None
}

/// Push unary negation into a fraction numerator when doing so removes a leading negative
/// (e.g. `-((-s^2 + 4) / (s^2 + 4)^2) -> (s^2 - 4) / (s^2 + 4)^2`).
fn push_neg_into_div(expr: Expr) -> Expr {
    match expr {
        Expr::Neg(inner) => match *inner {
            Expr::Div(num, den) => {
                let flipped = simplify(&neg_e(*num.clone()));
                let orig_neg_lead = has_negative_leading_add_term(&num);
                let flipped_neg_lead = has_negative_leading_add_term(&flipped);
                let constant_minus_term = matches!(num.as_ref(), Expr::Sub(a, b) if matches!(a.as_ref(), Expr::Num(_)) && !matches!(b.as_ref(), Expr::Num(_)));
                if (orig_neg_lead && !flipped_neg_lead) || constant_minus_term {
                    Expr::Div(Box::new(flipped), den)
                } else {
                    Expr::Neg(Box::new(Expr::Div(num, den)))
                }
            }
            other => Expr::Neg(Box::new(push_neg_into_div(other))),
        },
        Expr::Add(a, b) => add_e(push_neg_into_div(*a), push_neg_into_div(*b)),
        Expr::Sub(a, b) => sub_e(push_neg_into_div(*a), push_neg_into_div(*b)),
        other => other,
    }
}

fn has_negative_leading_add_term(expr: &Expr) -> bool {
    match expr {
        Expr::Neg(_) => true,
        Expr::Num(v) => *v < 0.0,
        Expr::Add(a, _) | Expr::Sub(a, _) => has_negative_leading_add_term(a),
        Expr::Mul(a, _) => has_negative_leading_add_term(a),
        _ => false,
    }
}

/// Simplify Laplace transform outputs:
/// - Push double-negative signs cleanly into fraction numerators (`-((-s^2+4)/...) -> (s^2-4)/...`)
/// - Collect and combine rational terms in `s` grouped by identical `e^{-a*s}` delay factors
/// - Fold `e^{-a*s} * (num / den)` cleanly into `(num * e^{-a*s}) / den`
fn simplify_laplace_output(expr: &Expr, s: &str) -> Expr {
    let cleaned = push_neg_into_div(expr.clone());

    // Split top-level additive terms
    let mut flat_terms: Vec<Expr> = Vec::new();
    fn collect_add(e: &Expr, sign: bool, out: &mut Vec<Expr>) {
        match e {
            Expr::Add(a, b) => {
                collect_add(a, sign, out);
                collect_add(b, sign, out);
            }
            Expr::Sub(a, b) => {
                collect_add(a, sign, out);
                collect_add(b, !sign, out);
            }
            Expr::Neg(a) => collect_add(a, !sign, out),
            other => out.push(if sign { other.clone() } else { neg_e(other.clone()) }),
        }
    }
    collect_add(&cleaned, true, &mut flat_terms);

    // Group rational terms by optional delay `a` (for e^{-a*s})
    let mut groups: Vec<(Option<Expr>, Vec<(UniPoly, UniPoly)>, Vec<Expr>)> = Vec::new();
    let mut non_rat: Vec<Expr> = Vec::new();

    for term in flat_terms {
        let (delay_opt, core) = match extract_laplace_delay(&term, s) {
            Ok(Some((delay_a, scale_b, rest))) if is_zero(&scale_b) => {
                let d = if is_zero(&delay_a) { None } else { Some(delay_a) };
                (d, rest)
            }
            _ => (None, term.clone()),
        };

        let (num_e, den_e) = split_rational_expr(&core, s);
        if let (Some(p), Some(q)) = (UniPoly::from_expr(&num_e, s), UniPoly::from_expr(&den_e, s))
            && !q.is_zero()
        {
            if let Some((_, rats, origs)) = groups.iter_mut().find(|(d, _, _)| *d == delay_opt) {
                rats.push((p, q));
                origs.push(core);
            } else {
                groups.push((delay_opt, vec![(p, q)], vec![core]));
            }
        } else {
            non_rat.push(term);
        }
    }

    let mut out_terms: Vec<Expr> = Vec::new();
    for (delay_opt, rats, origs) in groups {
        // Combine and normalize rational terms via exact UniPoly arithmetic
        if let Some((sum_p, sum_q)) = sum_unipoly_rationals(&rats) {
            if sum_p.is_zero() {
                continue;
            }
            let combined_rat = unipoly_ratio_to_clean_expr(&sum_p, &sum_q, s);
            out_terms.push(attach_laplace_delay(delay_opt, combined_rat, s));
        } else {
            for orig in origs {
                out_terms.push(attach_laplace_delay(
                    delay_opt.clone(),
                    push_neg_into_div(orig),
                    s,
                ));
            }
        }
    }
    out_terms.extend(non_rat);

    push_neg_into_div(sum_terms(out_terms))
}

fn attach_laplace_delay(delay_opt: Option<Expr>, core: Expr, s: &str) -> Expr {
    let Some(delay_a) = delay_opt else {
        return core;
    };
    let exp_f = make_exp(neg_e(mul_e(delay_a, Expr::Var(s.into()))));
    match core {
        Expr::Div(num, den) => Expr::Div(Box::new(mul_e(*num, exp_f)), den),
        Expr::Neg(inner) => match *inner {
            Expr::Div(num, den) => Expr::Neg(Box::new(Expr::Div(Box::new(mul_e(*num, exp_f)), den))),
            other => Expr::Neg(Box::new(mul_e(other, exp_f))),
        },
        other => mul_e(other, exp_f),
    }
}

fn sum_unipoly_rationals(rats: &[(UniPoly, UniPoly)]) -> Option<(UniPoly, UniPoly)> {
    let mut acc_p = UniPoly::zero();
    let mut acc_q = UniPoly::constant(Rational::from_int(1));
    for (p, q) in rats {
        let g = acc_q.gcd(q)?;
        let q_red = q.div_rem(&g)?.0;
        let acc_q_red = acc_q.div_rem(&g)?.0;
        let new_p = acc_p.mul(&q_red)?.add(&p.mul(&acc_q_red)?)?;
        let new_q = acc_q.mul(&q_red)?;
        let g2 = new_p.gcd(&new_q)?;
        if g2.degree() > 0 {
            acc_p = new_p.div_rem(&g2)?.0;
            acc_q = new_q.div_rem(&g2)?.0;
        } else {
            acc_p = new_p;
            acc_q = new_q;
        }
    }
    // Clear denominators and normalize denominator leading coeff positive
    if acc_p.is_zero() {
        return Some((UniPoly::zero(), UniPoly::constant(Rational::from_int(1))));
    }
    let mut lcm_den: i128 = 1;
    for c in acc_p.coeffs.iter().chain(acc_q.coeffs.iter()) {
        if !c.is_zero() {
            let g = gcd_i128_local(lcm_den, c.den);
            lcm_den = (lcm_den / g).checked_mul(c.den)?;
        }
    }
    let mut gcd_num: i128 = 0;
    for c in acc_p.coeffs.iter().chain(acc_q.coeffs.iter()) {
        if !c.is_zero() {
            let scaled = c.num.checked_mul(lcm_den / c.den)?.abs();
            gcd_num = if gcd_num == 0 {
                scaled
            } else {
                gcd_i128_local(gcd_num, scaled)
            };
        }
    }
    let sign = if acc_q.leading_coeff().num < 0 { -1 } else { 1 };
    let factor = Rational::new(sign * lcm_den, gcd_num.max(1))?;
    Some((acc_p.scale(factor)?, acc_q.scale(factor)?))
}

fn gcd_i128_local(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.max(1)
}

fn unipoly_ratio_to_clean_expr(p: &UniPoly, q: &UniPoly, var: &str) -> Expr {
    if q.degree() == 0
        && let Some(inv) = Rational::from_int(1) / q.leading_coeff()
            && let Some(scaled) = p.scale(inv)
        {
            return scaled.to_expr(var);
        }
    // Factor denominator cleanly when it has repeated or monomial/quadratic factors (e.g. s*(s^2+4), (s^2+4)^2)
    let den_expr = if let Some((lc, factors)) = factor_complete_over_q(q)
        && !factors.is_empty()
        && (factors.len() > 1 || factors[0].1 > 1)
    {
        let mut prod: Option<Expr> = if lc == Rational::from_int(1) {
            None
        } else {
            Some(rational_to_expr(lc))
        };
        for (fac, mult) in factors {
            let term = pow_e(fac.to_expr(var), Expr::Num(mult as f64));
            prod = Some(match prod {
                None => term,
                Some(acc) => mul_e(acc, term),
            });
        }
        prod.unwrap_or_else(|| q.to_expr(var))
    } else {
        q.to_expr(var)
    };
    Expr::Div(Box::new(p.to_expr(var)), Box::new(den_expr))
}

fn laplace_single(expr: &Expr, t: &str, s: &str, depth: usize) -> Result<Expr, String> {
    let s_var = Expr::Var(s.into());
    match expr {
        // Fractional/real power t^alpha (alpha > -1): Gamma(alpha + 1) / s^{alpha + 1}
        Expr::Pow(base, exp) if matches!(base.as_ref(), Expr::Var(v) if v == t) && !has_var(exp, t) => {
            if let Some(n) = extract_nonneg_int(exp) {
                return Ok(simplify(&div_e(
                    Expr::Num(factorial_u64(n)),
                    pow_e(s_var, Expr::Num((n + 1) as f64)),
                )));
            }
            if let Some(alpha) = eval_const_real(exp) {
                if alpha <= -1.0 {
                    return Err("Laplace dönüşümü yakınsamıyor: t^α için α > -1 olmalıdır".into());
                }
                let ap1 = simplify(&add_e((**exp).clone(), Expr::Num(1.0)));
                let num = if (alpha - 0.5).abs() < 1e-12 {
                    div_e(
                        Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into()))),
                        Expr::Num(2.0),
                    )
                } else if (alpha + 0.5).abs() < 1e-12 {
                    Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))
                } else {
                    Expr::Call("gamma".into(), Box::new(ap1.clone()))
                };
                return Ok(simplify(&div_e(num, pow_e(s_var, ap1))));
            }
            let ap1 = simplify(&add_e((**exp).clone(), Expr::Num(1.0)));
            Ok(simplify(&div_e(
                Expr::Call("gamma".into(), Box::new(ap1.clone())),
                pow_e(s_var, ap1),
            )))
        }
        // Powers of sin/cos/sinh/cosh like sin^2(a*t), cos^2(a*t)
        Expr::Pow(base, exp) if extract_nonneg_int(exp) == Some(2) => {
            if let Expr::Call(name, arg) = base.as_ref() {
                let two_u = simplify(&mul_e(Expr::Num(2.0), (**arg).clone()));
                let expanded = match name.as_str() {
                    "sin" => Some(div_e(
                        sub_e(Expr::Num(1.0), Expr::Call("cos".into(), Box::new(two_u))),
                        Expr::Num(2.0),
                    )),
                    "cos" => Some(div_e(
                        add_e(Expr::Num(1.0), Expr::Call("cos".into(), Box::new(two_u))),
                        Expr::Num(2.0),
                    )),
                    "sinh" => Some(div_e(
                        sub_e(Expr::Call("cosh".into(), Box::new(two_u)), Expr::Num(1.0)),
                        Expr::Num(2.0),
                    )),
                    "cosh" => Some(div_e(
                        add_e(Expr::Call("cosh".into(), Box::new(two_u)), Expr::Num(1.0)),
                        Expr::Num(2.0),
                    )),
                    _ => None,
                };
                if let Some(ex) = expanded {
                    return laplace_expr(&ex, t, s, depth + 1);
                }
            }
            Err("Bu kuvvet ifadesinin sembolik Laplace dönüşümü desteklenmiyor".into())
        }
        Expr::Call(name, arg) => match name.as_str() {
            "sqrt" => {
                // sqrt(a*t) = sqrt(a) * t^{1/2}
                let (a, b) = extract_linear(arg, t).ok_or_else(|| {
                    "Karekök ifadesinin Laplace dönüşümü yalnızca a*t biçimi için desteklenir"
                        .to_string()
                })?;
                if !is_zero(&b) {
                    return Err("Karekök ifadesinde kaydırmalı Laplace dönüşümü desteklenmiyor".into());
                }
                check_positive_param(&a, "sqrt(a*t)")?;
                let sa = symbolic_sqrt_positive(&a)?;
                let l_sqrt_t = div_e(
                    Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into()))),
                    mul_e(Expr::Num(2.0), pow_e(s_var, div_e(Expr::Num(3.0), Expr::Num(2.0)))),
                );
                Ok(simplify(&mul_e(sa, l_sqrt_t)))
            }
            "sin" => {
                let (w, phi) = extract_linear(arg, t).ok_or_else(|| {
                    "sin argümanı zaman değişkeninde doğrusal olmalıdır".to_string()
                })?;
                let den = add_e(pow_e(s_var.clone(), Expr::Num(2.0)), pow_e(w.clone(), Expr::Num(2.0)));
                if is_zero(&phi) {
                    Ok(simplify(&div_e(w, den)))
                } else {
                    let num = add_e(
                        mul_e(Expr::Call("cos".into(), Box::new(phi.clone())), w),
                        mul_e(Expr::Call("sin".into(), Box::new(phi)), s_var),
                    );
                    Ok(simplify(&div_e(num, den)))
                }
            }
            "cos" => {
                let (w, phi) = extract_linear(arg, t).ok_or_else(|| {
                    "cos argümanı zaman değişkeninde doğrusal olmalıdır".to_string()
                })?;
                let den = add_e(pow_e(s_var.clone(), Expr::Num(2.0)), pow_e(w.clone(), Expr::Num(2.0)));
                if is_zero(&phi) {
                    Ok(simplify(&div_e(s_var, den)))
                } else {
                    let num = sub_e(
                        mul_e(Expr::Call("cos".into(), Box::new(phi.clone())), s_var),
                        mul_e(Expr::Call("sin".into(), Box::new(phi)), w),
                    );
                    Ok(simplify(&div_e(num, den)))
                }
            }
            "sinh" => {
                let (a, b) = extract_linear(arg, t).ok_or_else(|| {
                    "sinh argümanı zaman değişkeninde doğrusal olmalıdır".to_string()
                })?;
                let den = sub_e(pow_e(s_var.clone(), Expr::Num(2.0)), pow_e(a.clone(), Expr::Num(2.0)));
                if is_zero(&b) {
                    Ok(simplify(&div_e(a, den)))
                } else {
                    let num = add_e(
                        mul_e(Expr::Call("cosh".into(), Box::new(b.clone())), a),
                        mul_e(Expr::Call("sinh".into(), Box::new(b)), s_var),
                    );
                    Ok(simplify(&div_e(num, den)))
                }
            }
            "cosh" => {
                let (a, b) = extract_linear(arg, t).ok_or_else(|| {
                    "cosh argümanı zaman değişkeninde doğrusal olmalıdır".to_string()
                })?;
                let den = sub_e(pow_e(s_var.clone(), Expr::Num(2.0)), pow_e(a.clone(), Expr::Num(2.0)));
                if is_zero(&b) {
                    Ok(simplify(&div_e(s_var, den)))
                } else {
                    let num = add_e(
                        mul_e(Expr::Call("cosh".into(), Box::new(b.clone())), s_var),
                        mul_e(Expr::Call("sinh".into(), Box::new(b)), a),
                    );
                    Ok(simplify(&div_e(num, den)))
                }
            }
            "rect" => {
                // rect(c*t + d): supported via Heaviside decomposition u(t - a) - u(t - b)
                let (c, d) = extract_linear(arg, t).ok_or_else(|| {
                    "rect argümanı doğrusal olmalıdır".to_string()
                })?;
                check_nonzero_param(&c, "rect")?;
                // |c*t + d| <= 1/2 <=> t in [center - half_w, center + half_w]
                let center = simplify(&div_e(neg_e(d), c.clone()));
                let half_w = if let Some(cv) = eval_const_real(&c) {
                    clean_f64_expr(0.5 / cv.abs())
                } else {
                    div_e(Expr::Num(1.0), mul_e(Expr::Num(2.0), Expr::Abs(Box::new(c))))
                };
                let lo = simplify(&sub_e(center.clone(), half_w.clone()));
                let hi = simplify(&add_e(center, half_w));
                let diff_u = sub_e(
                    Expr::Call("heaviside".into(), Box::new(sub_e(Expr::Var(t.into()), lo))),
                    Expr::Call("heaviside".into(), Box::new(sub_e(Expr::Var(t.into()), hi))),
                );
                laplace_expr(&diff_u, t, s, depth + 1)
            }
            "ramp" => {
                let (c, d) = extract_linear(arg, t).ok_or_else(|| {
                    "ramp argümanı doğrusal olmalıdır".to_string()
                })?;
                let as_u = mul_e(
                    (**arg).clone(),
                    Expr::Call("heaviside".into(), arg.clone()),
                );
                let _ = (c, d);
                laplace_expr(&as_u, t, s, depth + 1)
            }
            other if !is_builtin_fn_name(other) => {
                // Unknown function f(t), f'(t), f''(t), f^{(n)}(t)
                let (base, ord) = split_deriv_var(other);
                if matches!(arg.as_ref(), Expr::Var(v) if v == t) {
                    Ok(laplace_unknown_derivative(base, ord, s))
                } else if let Some((a, b)) = extract_linear(arg, t)
                    && is_one(&a)
                    && ord == 0
                {
                    // f(t - c) is only standard with heaviside(t - c); without heaviside, reject
                    let _ = b;
                    Err(format!(
                        "Kaydırılmış bilinmeyen fonksiyon `{other}` için Heaviside basamak faktörü gereklidir"
                    ))
                } else {
                    Err(format!("`{other}` fonksiyonunun Laplace dönüşümü desteklenmiyor"))
                }
            }
            other => Err(format!(
                "`{other}` fonksiyonunun sembolik Laplace dönüşümü desteklenmiyor"
            )),
        },
        _ => Err("Bu ifadenin sembolik Laplace dönüşümü desteklenmiyor".into()),
    }
}

fn try_trig_hyp_product_to_sum(factors: &[Expr], t: &str) -> Option<Expr> {
    if factors.len() < 2 {
        return None;
    }
    let is_trig_hyp = |e: &Expr| {
        matches!(e, Expr::Call(n, a) if matches!(n.as_str(), "sin" | "cos" | "sinh" | "cosh") && extract_linear(a, t).is_some())
    };
    let i = factors.iter().position(is_trig_hyp)?;
    let j = factors.iter().enumerate().position(|(k, f)| k > i && is_trig_hyp(f))?;
    let (Expr::Call(n1, a1), Expr::Call(n2, a2)) = (&factors[i], &factors[j]) else {
        return None;
    };
    let sum = add_e((**a1).clone(), (**a2).clone());
    let diff = sub_e((**a1).clone(), (**a2).clone());
    let pair = match (n1.as_str(), n2.as_str()) {
        ("sin", "cos") => div_e(
            add_e(
                Expr::Call("sin".into(), Box::new(sum)),
                Expr::Call("sin".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        ("cos", "sin") => div_e(
            sub_e(
                Expr::Call("sin".into(), Box::new(sum)),
                Expr::Call("sin".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        ("cos", "cos") => div_e(
            add_e(
                Expr::Call("cos".into(), Box::new(sum)),
                Expr::Call("cos".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        ("sin", "sin") => div_e(
            sub_e(
                Expr::Call("cos".into(), Box::new(diff)),
                Expr::Call("cos".into(), Box::new(sum)),
            ),
            Expr::Num(2.0),
        ),
        ("sinh", "cosh") => div_e(
            add_e(
                Expr::Call("sinh".into(), Box::new(sum)),
                Expr::Call("sinh".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        ("cosh", "sinh") => div_e(
            sub_e(
                Expr::Call("sinh".into(), Box::new(sum)),
                Expr::Call("sinh".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        ("cosh", "cosh") => div_e(
            add_e(
                Expr::Call("cosh".into(), Box::new(sum)),
                Expr::Call("cosh".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        ("sinh", "sinh") => div_e(
            sub_e(
                Expr::Call("cosh".into(), Box::new(sum)),
                Expr::Call("cosh".into(), Box::new(diff)),
            ),
            Expr::Num(2.0),
        ),
        _ => return None,
    };

    let rest = factors
        .iter()
        .enumerate()
        .filter(|&(k, _)| k != i && k != j)
        .map(|(_, f)| f.clone())
        .fold(pair, mul_e);
    Some(expand_for_transform(&rest, t))
}

// ============================================================================
// 2. Symbolic Inverse Laplace Transform
// ============================================================================

fn inverse_laplace_expr(expr: &Expr, s: &str, t: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Ters Laplace dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let e = simplify(expr);
    if is_zero(&e) {
        return Ok(Expr::Num(0.0));
    }

    // Constant w.r.t. s: L^{-1}{c} = c * delta(t)
    if !has_var(&e, s) {
        return Ok(simplify(&mul_e(
            e,
            Expr::Call("delta".into(), Box::new(Expr::Var(t.into()))),
        )));
    }

    // Linearity: Neg / Add / Sub
    match &e {
        Expr::Neg(a) => return Ok(simplify(&neg_e(inverse_laplace_expr(a, s, t, depth + 1)?))),
        Expr::Add(a, b) => {
            if let (Ok(ia), Ok(ib)) = (
                inverse_laplace_expr(a, s, t, depth + 1),
                inverse_laplace_expr(b, s, t, depth + 1),
            ) {
                return Ok(simplify(&add_e(ia, ib)));
            }
            // Fallback: combine into a single rational fraction if individual terms were improper
            if let Some(combined) = combine_rational_sum(&e, s) {
                return inverse_laplace_rational(&combined, s, t);
            }
            let ia = inverse_laplace_expr(a, s, t, depth + 1)?;
            let ib = inverse_laplace_expr(b, s, t, depth + 1)?;
            return Ok(simplify(&add_e(ia, ib)));
        }
        Expr::Sub(a, b) => {
            if let (Ok(ia), Ok(ib)) = (
                inverse_laplace_expr(a, s, t, depth + 1),
                inverse_laplace_expr(b, s, t, depth + 1),
            ) {
                return Ok(simplify(&sub_e(ia, ib)));
            }
            if let Some(combined) = combine_rational_sum(&e, s) {
                return inverse_laplace_rational(&combined, s, t);
            }
            let ia = inverse_laplace_expr(a, s, t, depth + 1)?;
            let ib = inverse_laplace_expr(b, s, t, depth + 1)?;
            return Ok(simplify(&sub_e(ia, ib)));
        }
        _ => {}
    }

    // If numerator of a division contains an exponential in s AND is a sum, distribute it
    if let Expr::Div(num, den) = &e
        && contains_exp_of_var(num, s)
    {
        let num_exp = expand_for_transform(num, s);
        if matches!(num_exp, Expr::Add(_, _) | Expr::Sub(_, _)) {
            let split = distribute_sum_div(&num_exp, den);
            return inverse_laplace_expr(&split, s, t, depth + 1);
        }
    }

    // Check for e^{-a*s + b} delay factor
    if let Some((delay_a, scale_b, rest)) = extract_laplace_delay(&e, s)? {
        // Delay must satisfy a >= 0 for causal unilateral Laplace transform
        if let Some(av) = eval_const_real(&delay_a)
            && av < -1e-12
        {
            return Err(format!(
                "Ters Laplace gecikme faktörü e^(-a*s) için a >= 0 olmalıdır (verilen a = {av})"
            ));
        }
        let scale = make_exp(scale_b);
        if !has_var(&rest, s) {
            // L^{-1}{c * e^{-a*s}} = c * delta(t - a)
            let arg = sub_e(Expr::Var(t.into()), delay_a);
            return Ok(simplify(&mul_e(
                mul_e(scale, rest),
                Expr::Call("delta".into(), Box::new(arg)),
            )));
        }
        let g_t = inverse_laplace_expr(&rest, s, t, depth + 1)?;
        if is_zero(&delay_a) {
            return Ok(simplify(&mul_e(scale, g_t)));
        }
        let shifted_t = sub_e(Expr::Var(t.into()), delay_a);
        let g_shifted = substitute(&g_t, t, &shifted_t);
        let u_shifted = Expr::Call("heaviside".into(), Box::new(shifted_t));
        return Ok(simplify(&mul_e(scale, mul_e(g_shifted, u_shifted))));
    }

    // Handle constant scalar multiplication cleanly
    if let Expr::Mul(a, b) = &e {
        if !has_var(a, s) {
            return Ok(simplify(&mul_e(
                (**a).clone(),
                inverse_laplace_expr(b, s, t, depth + 1)?,
            )));
        }
        if !has_var(b, s) {
            return Ok(simplify(&mul_e(
                (**b).clone(),
                inverse_laplace_expr(a, s, t, depth + 1)?,
            )));
        }
    }
    if let Expr::Div(a, b) = &e
        && !has_var(b, s)
    {
        return Ok(simplify(&div_e(
            inverse_laplace_expr(a, s, t, depth + 1)?,
            (**b).clone(),
        )));
    }

    // Power form: (s - a)^{-n}
    if let Expr::Pow(base, exp) = &e
        && let Some(k) = eval_const_real(exp)
        && k < 0.0
    {
        let pos_exp = clean_f64_expr(-k);
        let as_div = Expr::Div(
            Box::new(Expr::Num(1.0)),
            Box::new(pow_e((**base).clone(), pos_exp)),
        );
        return inverse_laplace_expr(&as_div, s, t, depth + 1);
    }

    // Rational function P(s) / Q(s)
    if let Some(res) = try_inverse_laplace_rational(&e, s, t)? {
        return Ok(res);
    }

    // Special fractional power: c / s^{alpha} (alpha > 0) -> c * t^{alpha - 1} / Gamma(alpha)
    if let Expr::Div(num, den) = &e
        && !has_var(num, s)
        && let Expr::Pow(base, exp) = den.as_ref()
        && matches!(base.as_ref(), Expr::Var(v) if v == s)
        && let Some(alpha) = eval_const_real(exp)
        && alpha > 0.0
    {
        let am1 = simplify(&sub_e((**exp).clone(), Expr::Num(1.0)));
        let denom_gamma = if (alpha - 0.5).abs() < 1e-12 {
            Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))
        } else if (alpha - 1.5).abs() < 1e-12 {
            div_e(
                Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into()))),
                Expr::Num(2.0),
            )
        } else {
            Expr::Call("gamma".into(), exp.clone())
        };
        return Ok(simplify(&mul_e(
            div_e((**num).clone(), denom_gamma),
            pow_e(Expr::Var(t.into()), am1),
        )));
    }

    if let Some(res) = inverse_laplace_root(&e, s, t) {
        return Ok(res);
    }

    Err("Bu ifadenin sembolik ters Laplace dönüşümü desteklenmiyor".into())
}

/// `c/√(s²±a²) → c·J₀(at), c·I₀(at)`, `e^{-k√s} → k/(2√(πt³))·e^{-k²/4t}`, `e^{-k√s}/s → erfc(k/(2√t))`.
fn inverse_laplace_root(e: &Expr, s: &str, t: &str) -> Option<Expr> {
    let time = || Expr::Var(t.into());
    let root = |x: Expr| Expr::Call("sqrt".into(), Box::new(x));
    // k in e^{-k√s}
    let decay = |e: &Expr| -> Option<f64> {
        let exponent = match e {
            Expr::Call(f, u) if f == "exp" => u.as_ref(),
            Expr::Pow(b, u) if matches!(b.as_ref(), Expr::Var(v) if v == "e") => u.as_ref(),
            _ => return None,
        };
        let at = |v: f64| eval(exponent, &HashMap::from([(s.to_string(), v)])).ok();
        let k = -at(1.0)?;
        let fits = [0.25, 2.0, 9.0].iter().all(|&v: &f64| at(v).is_some_and(|y| (y + k * v.sqrt()).abs() < 1e-12 * k.abs()));
        (k > 0.0 && fits).then_some(k)
    };
    if let Some(k) = decay(e) {
        let tail = Expr::Call("exp".into(), Box::new(div_e(clean_f64_expr(-k * k / 4.0), time())));
        let scale = mul_e(Expr::Num(2.0), root(mul_e(Expr::Var("pi".into()), pow_e(time(), Expr::Num(3.0)))));
        return Some(div_e(mul_e(clean_f64_expr(k), tail), scale));
    }
    let Expr::Div(num, den) = e else { return None };
    if matches!(den.as_ref(), Expr::Var(v) if v == s)
        && let Some(k) = decay(num)
    {
        let arg = div_e(clean_f64_expr(k), mul_e(Expr::Num(2.0), root(time())));
        return Some(Expr::Call("erfc".into(), Box::new(arg)));
    }
    if has_var(num, s) {
        return None;
    }
    let inside = match den.as_ref() {
        Expr::Call(f, u) if f == "sqrt" => u.as_ref(),
        Expr::Pow(u, p) if eval_const_real(p) == Some(0.5) => u.as_ref(),
        _ => return None,
    };
    let p = crate::poly::UniPoly::from_expr(inside, s)?;
    let c: Vec<f64> = p.coeffs.iter().map(|c| c.to_f64()).collect();
    let [c0, c1, c2] = c[..] else { return None };
    if c1 != 0.0 || c0 == 0.0 || c2 <= 0.0 {
        return None;
    }
    let a = simplify(&root(clean_f64_expr((c0 / c2).abs())));
    let kernel = if c0 > 0.0 { "bessel_j" } else { "bessel_i" };
    let value = Expr::CallMulti(kernel.into(), vec![Expr::Num(0.0), simplify(&mul_e(a, time()))]);
    Some(simplify(&mul_e(div_e((**num).clone(), root(clean_f64_expr(c2))), value)))
}

fn contains_exp_of_var(expr: &Expr, var: &str) -> bool {
    if let Some(u) = as_exp_arg(expr)
        && has_var(&u, var)
    {
        return true;
    }
    match expr {
        Expr::Neg(a) | Expr::Abs(a) | Expr::Call(_, a) => contains_exp_of_var(a, var),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b) => contains_exp_of_var(a, var) || contains_exp_of_var(b, var),
        _ => false,
    }
}

/// Extract `(delay_a, scale_b, rest)` such that `expr == e^{-delay_a * s + scale_b} * rest`.
fn extract_laplace_delay(expr: &Expr, s: &str) -> Result<Option<(Expr, Expr, Expr)>, String> {
    let mut neg_a = Expr::Num(0.0); // coefficient of s in exponent: exp(neg_a * s + b)
    let mut b_acc = Expr::Num(0.0);
    let mut found = false;

    fn collect(
        e: &Expr,
        s: &str,
        in_den: bool,
        neg_a: &mut Expr,
        b_acc: &mut Expr,
        found: &mut bool,
        rem_num: &mut Vec<Expr>,
        rem_den: &mut Vec<Expr>,
    ) {
        if let Some(u) = as_exp_arg(e)
            && let Some((a, b)) = extract_linear(&u, s)
            && !is_zero(&a)
        {
            *found = true;
            if in_den {
                *neg_a = simplify(&sub_e(neg_a.clone(), a));
                *b_acc = simplify(&sub_e(b_acc.clone(), b));
            } else {
                *neg_a = simplify(&add_e(neg_a.clone(), a));
                *b_acc = simplify(&add_e(b_acc.clone(), b));
            }
            return;
        }
        match e {
            Expr::Mul(x, y) => {
                collect(x, s, in_den, neg_a, b_acc, found, rem_num, rem_den);
                collect(y, s, in_den, neg_a, b_acc, found, rem_num, rem_den);
            }
            Expr::Div(x, y) => {
                collect(x, s, in_den, neg_a, b_acc, found, rem_num, rem_den);
                collect(y, s, !in_den, neg_a, b_acc, found, rem_num, rem_den);
            }
            Expr::Neg(x) => {
                rem_num.push(Expr::Num(-1.0));
                collect(x, s, in_den, neg_a, b_acc, found, rem_num, rem_den);
            }
            other => {
                if in_den {
                    rem_den.push(other.clone());
                } else {
                    rem_num.push(other.clone());
                }
            }
        }
    }

    let mut rem_num = Vec::new();
    let mut rem_den = Vec::new();
    collect(
        expr,
        s,
        false,
        &mut neg_a,
        &mut b_acc,
        &mut found,
        &mut rem_num,
        &mut rem_den,
    );

    if !found {
        return Ok(None);
    }
    let delay_a = simplify(&neg_e(neg_a));
    let num = rem_num.into_iter().reduce(mul_e).unwrap_or(Expr::Num(1.0));
    let rest = if rem_den.is_empty() {
        num
    } else {
        let den = rem_den.into_iter().reduce(mul_e).unwrap_or(Expr::Num(1.0));
        div_e(num, den)
    };
    Ok(Some((delay_a, b_acc, simplify(&rest))))
}

/// Split an expression into `(num, den)` as a rational fraction if possible.
fn split_rational_expr(expr: &Expr, var: &str) -> (Expr, Expr) {
    match expr {
        Expr::Div(a, b) => {
            let (na, da) = split_rational_expr(a, var);
            let (nb, db) = split_rational_expr(b, var);
            (mul_e(na, db), mul_e(da, nb))
        }
        Expr::Mul(a, b) => {
            let (na, da) = split_rational_expr(a, var);
            let (nb, db) = split_rational_expr(b, var);
            (mul_e(na, nb), mul_e(da, db))
        }
        Expr::Neg(a) => {
            let (na, da) = split_rational_expr(a, var);
            (neg_e(na), da)
        }
        Expr::Add(a, b) => {
            let (na, da) = split_rational_expr(a, var);
            let (nb, db) = split_rational_expr(b, var);
            if da == db {
                (add_e(na, nb), da)
            } else {
                (add_e(mul_e(na, db.clone()), mul_e(nb, da.clone())), mul_e(da, db))
            }
        }
        Expr::Sub(a, b) => {
            let (na, da) = split_rational_expr(a, var);
            let (nb, db) = split_rational_expr(b, var);
            if da == db {
                (sub_e(na, nb), da)
            } else {
                (sub_e(mul_e(na, db.clone()), mul_e(nb, da.clone())), mul_e(da, db))
            }
        }
        Expr::Pow(base, exp) => {
            if let Some(k) = extract_int(exp)
                && k < 0
            {
                let (nb, db) = split_rational_expr(base, var);
                let pk = (-k) as f64;
                return (pow_e(db, Expr::Num(pk)), pow_e(nb, Expr::Num(pk)));
            }
            (expr.clone(), Expr::Num(1.0))
        }
        other => (other.clone(), Expr::Num(1.0)),
    }
}

fn combine_rational_sum(expr: &Expr, var: &str) -> Option<Expr> {
    let (n, d) = split_rational_expr(expr, var);
    if has_var(&d, var) {
        Some(Expr::Div(Box::new(n), Box::new(d)))
    } else {
        None
    }
}

fn inverse_laplace_rational(expr: &Expr, s: &str, t: &str) -> Result<Expr, String> {
    try_inverse_laplace_rational(expr, s, t)?.ok_or_else(|| {
        "Bu rasyonel ifadenin ters Laplace dönüşümü hesaplanamadı".into()
    })
}

fn try_inverse_laplace_rational(expr: &Expr, s: &str, t: &str) -> Result<Option<Expr>, String> {
    let (num_e, den_e) = split_rational_expr(expr, s);
    if !has_var(&den_e, s) {
        // Pure polynomial in s
        if let Some(p) = UniPoly::from_expr(&num_e, s)
            && p.degree() >= 1
        {
            return Err(
                "Ters Laplace dönüşümü pay derecesi payda derecesinden büyük ifadeler için desteklenmiyor"
                    .into(),
            );
        }
        return Ok(None);
    }

    // 1. Exact rational UniPoly P(s)/Q(s) over Q[s] (reusing poly.rs!)
    if let (Some(p), Some(q)) = (UniPoly::from_expr(&num_e, s), UniPoly::from_expr(&den_e, s)) {
        if q.is_zero() {
            return Err("Sıfıra bölme hatası".into());
        }
        return inverse_laplace_unipoly(&p, &q, t).map(Some);
    }

    // 2. Float-coefficient univariate polynomial ratio P(s)/Q(s) over R[s]
    if let (Some(fp), Some(fq)) = (
        FloatPoly::from_expr(&num_e, s),
        FloatPoly::from_expr(&den_e, s),
    ) {
        if fq.is_zero() {
            return Err("Sıfıra bölme hatası".into());
        }
        return inverse_laplace_float_poly(&fp, &fq, t).map(Some);
    }

    // 3. Symbolic-parameter rational forms (e.g. w/(s^2 + w^2), (s-a)/((s-a)^2 + w^2), 1/(s-a)^n)
    if let Some(res) = try_inverse_laplace_symbolic_rational(&num_e, &den_e, s, t)? {
        return Ok(Some(res));
    }

    Ok(None)
}

/// Square-free + irreducible factorization over `ℚ[x]` returning `(leading_coeff, vec![(monic_factor, mult)])`.
fn factor_complete_over_q(poly: &UniPoly) -> Option<(Rational, Vec<(UniPoly, u32)>)> {
    if poly.is_zero() {
        return Some((Rational::from_int(0), Vec::new()));
    }
    let lc = poly.leading_coeff();
    let mut cur = poly.monic()?;
    if cur.degree() == 0 {
        return Some((lc, Vec::new()));
    }

    // Step 1: Square-free decomposition via repeated GCD(cur, cur')
    // ws[k] = product of all distinct irreducible factors with multiplicity >= k + 1
    let mut ws: Vec<UniPoly> = Vec::new();
    while cur.degree() > 0 {
        let dp = cur.derivative()?;
        let g = cur.gcd(&dp)?;
        let (w, rem) = cur.div_rem(&g)?;
        if !rem.is_zero() {
            return None;
        }
        ws.push(w);
        cur = g;
    }

    let mut all_factors: Vec<(UniPoly, u32)> = Vec::new();
    for k in 0..ws.len() {
        let sf_k = if k + 1 < ws.len() {
            let (q, r) = ws[k].div_rem(&ws[k + 1])?;
            if !r.is_zero() {
                return None;
            }
            q
        } else {
            ws[k].clone()
        };
        if sf_k.degree() == 0 {
            continue;
        }
        let mult = (k + 1) as u32;
        for f in factor_squarefree_q(&sf_k)? {
            all_factors.push((f, mult));
        }
    }
    Some((lc, all_factors))
}

fn factor_squarefree_q(p: &UniPoly) -> Option<Vec<UniPoly>> {
    let (_, base_factors) = factor_unipoly(p)?;
    let mut out = Vec::new();
    for (f, _m) in base_factors {
        // Also factor biquadratics x^4 + b*x^2 + c over Q (discriminant square or Sophie Germain)
        if f.degree() == 4 && f.coeffs[1].is_zero() && f.coeffs[3].is_zero() {
            let b = f.coeffs[2];
            let c = f.coeffs[0];
            if let Some(disc) = (b * b).and_then(|b2| (c * Rational::from_int(4)).and_then(|c4| b2 - c4))
                && disc.num >= 0
                && let Some(sd) = rational_sqrt_exact(disc)
            {
                let two = Rational::from_int(2);
                if let (Some(r1), Some(r2)) = (
                    (b + sd).and_then(|v| v / two),
                    (b - sd).and_then(|v| v / two),
                ) {
                    out.push(UniPoly::from_coeffs(vec![r1, Rational::from_int(0), Rational::from_int(1)]));
                    out.push(UniPoly::from_coeffs(vec![r2, Rational::from_int(0), Rational::from_int(1)]));
                    continue;
                }
            }
            if c.num > 0
                && let Some(s) = rational_sqrt_exact(c)
                && let Some(two_s) = s * Rational::from_int(2)
                && let Some(k2) = two_s - b
                && k2.num > 0
                && let Some(k) = rational_sqrt_exact(k2)
            {
                out.push(UniPoly::from_coeffs(vec![s, -k, Rational::from_int(1)]));
                out.push(UniPoly::from_coeffs(vec![s, k, Rational::from_int(1)]));
                continue;
            }
        }
        out.push(f);
    }
    Some(out)
}

fn rational_sqrt_exact(r: Rational) -> Option<Rational> {
    if r.num < 0 {
        return None;
    }
    if r.num == 0 {
        return Some(Rational::from_int(0));
    }
    let (kn, rn) = simplify_radical_int(r.num)?;
    let (kd, rd) = simplify_radical_int(r.den)?;
    if rn == 1 && rd == 1 {
        Rational::new(kn, kd)
    } else {
        None
    }
}

/// Exact partial-fraction decomposition of proper `rem / prod(f_i^{m_i})` over `ℚ[x]`,
/// returning `vec![(base_factor, power_k, numerator_poly)]` for `num / base_factor^k`.
fn partial_fraction_terms_over_q(
    rem: &UniPoly,
    den: &UniPoly,
) -> Option<Vec<(UniPoly, u32, UniPoly)>> {
    let (lc, factors) = factor_complete_over_q(den)?;
    if factors.is_empty() {
        return Some(Vec::new());
    }
    let lc_inv = (Rational::from_int(1) / lc)?;
    let rem_norm = rem.scale(lc_inv)?;

    let mut powers: Vec<(UniPoly, u32, UniPoly)> = Vec::with_capacity(factors.len());
    for (f, m) in &factors {
        powers.push((f.clone(), *m, f.pow(*m)?));
    }

    let mut split: Vec<(UniPoly, u32, UniPoly)> = Vec::new();
    let mut cur_num = rem_norm;
    let mut cur_den = powers.iter().try_fold(
        UniPoly::constant(Rational::from_int(1)),
        |acc, (_, _, q)| acc.mul(q),
    )?;

    for idx in 0..powers.len() {
        let (ref base_f, mult, ref q_i) = powers[idx];
        if idx + 1 == powers.len() {
            split.push((base_f.clone(), mult, cur_num.clone()));
            break;
        }
        let (other_den, r_chk) = cur_den.div_rem(q_i)?;
        if !r_chk.is_zero() {
            return None;
        }
        let (g, s, t) = q_i.extended_gcd(&other_den)?;
        if g.degree() != 0 {
            return None;
        }
        let g_inv = (Rational::from_int(1) / g.leading_coeff())?;
        let s = s.scale(g_inv)?;
        let t = t.scale(g_inv)?;
        let (_, n_i) = cur_num.mul(&t)?.div_rem(q_i)?;
        let (_, next_num) = cur_num.mul(&s)?.div_rem(&other_den)?;
        split.push((base_f.clone(), mult, n_i));
        cur_num = next_num;
        cur_den = other_den;
    }

    let mut out = Vec::new();
    for (base_f, mult, mut n_i) in split {
        let mut stack = Vec::new();
        for k in (1..=mult).rev() {
            if n_i.is_zero() {
                break;
            }
            let (q, r) = n_i.div_rem(&base_f)?;
            if !r.is_zero() {
                stack.push((k, r));
            }
            n_i = q;
        }
        stack.reverse();
        for (k, r) in stack {
            out.push((base_f.clone(), k, r));
        }
    }
    Some(out)
}

fn inverse_laplace_unipoly(p: &UniPoly, q: &UniPoly, t: &str) -> Result<Expr, String> {
    // Cancel common GCD
    let g = p.gcd(q).ok_or_else(|| "Polinom EBOB hesaplanamadı".to_string())?;
    let (p, q) = if g.degree() > 0 {
        (
            p.div_rem(&g).ok_or("Polinom bölme hatası")?.0,
            q.div_rem(&g).ok_or("Polinom bölme hatası")?.0,
        )
    } else {
        (p.clone(), q.clone())
    };

    let (quot, rem) = p.div_rem(&q).ok_or("Polinom bölme hatası")?;
    if quot.degree() >= 1 {
        return Err(
            "Ters Laplace dönüşümü pay derecesi payda derecesinden büyük rasyonel ifadeler için desteklenmiyor"
                .into(),
        );
    }

    let mut terms: Vec<Expr> = Vec::new();
    if !quot.is_zero() {
        let c0 = rational_to_expr(quot.coeffs[0]);
        terms.push(mul_e(
            c0,
            Expr::Call("delta".into(), Box::new(Expr::Var(t.into()))),
        ));
    }

    if rem.is_zero() {
        return Ok(simplify(&sum_terms(terms)));
    }

    if let Some(pf_terms) = partial_fraction_terms_over_q(&rem, &q) {
        let mut all_ok = true;
        for (base_f, k, num_r) in &pf_terms {
            if let Some(inv_t) = invert_laplace_pf_term_exact(base_f, *k, num_r, t) {
                terms.push(inv_t);
            } else {
                // Fall back to FloatPoly/complex residues for this irreducible factor (e.g. deg >= 3)
                let den_pow = base_f.pow(*k);
                if let Some(dp) = den_pow {
                    let fp = FloatPoly::from_unipoly(num_r);
                    let fq = FloatPoly::from_unipoly(&dp);
                    terms.push(inverse_laplace_float_poly(&fp, &fq, t)?);
                } else {
                    all_ok = false;
                    break;
                }
            }
        }
        if all_ok {
            return Ok(simplify(&sum_terms(terms)));
        }
    }

    // General numeric fallback via Aberth-Ehrlich / companion complex roots
    let fp = FloatPoly::from_unipoly(&rem);
    let fq = FloatPoly::from_unipoly(&q);
    terms.push(inverse_laplace_float_poly(&fp, &fq, t)?);
    Ok(simplify(&sum_terms(terms)))
}

fn invert_laplace_pf_term_exact(
    base_f: &UniPoly,
    k: u32,
    num_r: &UniPoly,
    t: &str,
) -> Option<Expr> {
    let t_var = Expr::Var(t.into());
    if base_f.degree() == 1 {
        // c / (s - a)^k where base_f = s + c0 => a = -c0
        let a = -base_f.coeffs[0];
        let c = num_r.coeffs.first().copied().unwrap_or(Rational::from_int(0));
        if c.is_zero() {
            return Some(Expr::Num(0.0));
        }
        let fact = Rational::from_int(factorial_u64(k - 1) as i128);
        let coeff = (c / fact)?;
        let mut term = rational_to_expr(coeff);
        if k > 1 {
            term = mul_e(term, pow_e(t_var.clone(), Expr::Num((k - 1) as f64)));
        }
        if !a.is_zero() {
            term = mul_e(term, make_exp(mul_e(rational_to_expr(a), t_var)));
        }
        return Some(simplify(&term));
    }

    if base_f.degree() == 2 {
        // (A*s + B) / (s^2 + p*s + q)^k
        // Complete square: (s - alpha)^2 + delta, alpha = -p/2, delta = q - p^2/4
        let two = Rational::from_int(2);
        let p_c = base_f.coeffs[1];
        let q_c = base_f.coeffs[0];
        let alpha = (-p_c / two)?;
        let delta = (q_c - (alpha * alpha)?)?;
        let a_num = num_r.coeffs.get(1).copied().unwrap_or(Rational::from_int(0));
        let b_num = num_r.coeffs.first().copied().unwrap_or(Rational::from_int(0));
        // A*s + B = A*(s - alpha) + C, C = B + A*alpha
        let c_num = (b_num + (a_num * alpha)?)?;

        let exp_part = if alpha.is_zero() {
            Expr::Num(1.0)
        } else {
            make_exp(mul_e(rational_to_expr(alpha), t_var.clone()))
        };

        if delta.num > 0 {
            // Complex conjugate poles alpha ± i*w, w = sqrt(delta)
            let w_expr = exact_rat_sqrt_expr(delta)?;
            let wt = mul_e(w_expr.clone(), t_var.clone());
            if k == 1 {
                let mut inner = Expr::Num(0.0);
                if !a_num.is_zero() {
                    inner = add_e(
                        inner,
                        mul_e(rational_to_expr(a_num), Expr::Call("cos".into(), Box::new(wt.clone()))),
                    );
                }
                if !c_num.is_zero() {
                    let sin_coeff = exact_rat_div_sqrt(c_num, delta)?;
                    inner = add_e(
                        inner,
                        mul_e(sin_coeff, Expr::Call("sin".into(), Box::new(wt))),
                    );
                }
                return Some(simplify(&mul_e(exp_part, inner)));
            }
            if k == 2 {
                // L^{-1}{(s - alpha) / ((s - alpha)^2 + w^2)^2} = e^{alpha t} * t * sin(wt) / (2 w)
                // L^{-1}{1 / ((s - alpha)^2 + w^2)^2} = e^{alpha t} * (sin(wt) - w t cos(wt)) / (2 w^3)
                let mut inner = Expr::Num(0.0);
                if !a_num.is_zero() {
                    let c_a = exact_rat_div_sqrt((a_num / two)?, delta)?;
                    inner = add_e(
                        inner,
                        mul_e(
                            c_a,
                            mul_e(t_var.clone(), Expr::Call("sin".into(), Box::new(wt.clone()))),
                        ),
                    );
                }
                if !c_num.is_zero() {
                    // C / (2 w^3) = (C / (2 * delta)) / w
                    let c_sin = exact_rat_div_sqrt((c_num / (two * delta)?)?, delta)?;
                    let c_cos = rational_to_expr((c_num / (two * delta)?)?);
                    let term_sin = mul_e(c_sin, Expr::Call("sin".into(), Box::new(wt.clone())));
                    let term_cos = mul_e(
                        c_cos,
                        mul_e(t_var, Expr::Call("cos".into(), Box::new(wt))),
                    );
                    inner = add_e(inner, sub_e(term_sin, term_cos));
                }
                return Some(simplify(&mul_e(exp_part, inner)));
            }
            if k >= 3 {
                // Exact complex conjugate poles p = alpha ± i*w of multiplicity k (avoids O(eps^{1/k}) root error)
                let alpha_f = alpha.to_f64();
                let w_f = delta.to_f64().sqrt();
                let poles = vec![
                    (Complex::new(alpha_f, w_f), k as usize),
                    (Complex::new(alpha_f, -w_f), k as usize),
                ];
                let num_fp = FloatPoly::from_unipoly(num_r);
                let cs = laurent_principal_part(&num_fp, &poles, 0, 1.0)?;
                let mut inner = Expr::Num(0.0);
                for (r_idx, &cr) in cs.iter().enumerate() {
                    let r = r_idx + 1;
                    let inv_fact = 1.0 / factorial_u64((r - 1) as u32);
                    let cos_c = 2.0 * cr.re * inv_fact;
                    let sin_c = -2.0 * cr.im * inv_fact;
                    let mut piece = Expr::Num(0.0);
                    if cos_c.abs() > 1e-11 {
                        piece = add_e(
                            piece,
                            mul_e(
                                clean_f64_expr(cos_c),
                                Expr::Call("cos".into(), Box::new(wt.clone())),
                            ),
                        );
                    }
                    if sin_c.abs() > 1e-11 {
                        piece = add_e(
                            piece,
                            mul_e(
                                clean_f64_expr(sin_c),
                                Expr::Call("sin".into(), Box::new(wt.clone())),
                            ),
                        );
                    }
                    if !is_zero(&piece) {
                        if r > 1 {
                            piece = mul_e(pow_e(t_var.clone(), Expr::Num((r - 1) as f64)), piece);
                        }
                        inner = add_e(inner, piece);
                    }
                }
                return Some(simplify(&mul_e(exp_part, inner)));
            }
            return None;
        } else if delta.num < 0 && k == 1 {
            // Two distinct irrational real poles alpha ± beta, beta = sqrt(-delta)
            let neg_delta = -delta;
            let beta_expr = exact_rat_sqrt_expr(neg_delta)?;
            let bt = mul_e(beta_expr, t_var);
            let mut inner = Expr::Num(0.0);
            if !a_num.is_zero() {
                inner = add_e(
                    inner,
                    mul_e(rational_to_expr(a_num), Expr::Call("cosh".into(), Box::new(bt.clone()))),
                );
            }
            if !c_num.is_zero() {
                let sh_coeff = exact_rat_div_sqrt(c_num, neg_delta)?;
                inner = add_e(
                    inner,
                    mul_e(sh_coeff, Expr::Call("sinh".into(), Box::new(bt))),
                );
            }
            return Some(simplify(&mul_e(exp_part, inner)));
        }
    }
    None
}

fn exact_rat_sqrt_expr(r: Rational) -> Option<Expr> {
    if r.num <= 0 {
        return None;
    }
    if let Some(root) = rational_sqrt_exact(r) {
        return Some(rational_to_expr(root));
    }
    let (kn, rn) = simplify_radical_int(r.num).unwrap_or((1, r.num));
    let (kd, rd) = simplify_radical_int(r.den).unwrap_or((1, r.den));
    let rad_int = rn.checked_mul(rd)?;
    let (k_extra, rad_sf) = simplify_radical_int(rad_int).unwrap_or((1, rad_int));
    let scale = Rational::new(kn.checked_mul(k_extra)?, kd.checked_mul(rd)?)?;
    let sq = Expr::Call("sqrt".into(), Box::new(Expr::Num(rad_sf as f64)));
    Some(simplify(&mul_e(rational_to_expr(scale), sq)))
}

fn exact_rat_div_sqrt(r: Rational, rad_sq: Rational) -> Option<Expr> {
    if r.is_zero() {
        return Some(Expr::Num(0.0));
    }
    let ratio = (r / rad_sq)?;
    let sq = exact_rat_sqrt_expr(rad_sq)?;
    Some(simplify(&mul_e(rational_to_expr(ratio), sq)))
}

/// Detect if `den` is an expanded symbolic perfect power `lc * (var - root)^deg` (`deg >= 2`),
/// such as `s^2 - 2*a*s + a^2` or `s^3 - 3*a*s^2 + 3*a^2*s - a^3`.
fn detect_symbolic_perfect_power(den: &Expr, var: &str) -> Option<(Expr, Expr, u32)> {
    // Compute polynomial coefficients by repeated differentiation at var = 0 (up to degree 6)
    let mut cur = den.clone();
    let mut derivs = Vec::new();
    for k in 0..=6u32 {
        let val0 = simplify(&substitute(&cur, var, &Expr::Num(0.0)));
        derivs.push((k, val0));
        if !has_var(&cur, var) {
            break;
        }
        cur = simplify(&differentiate(&cur, var).ok()?);
    }
    if has_var(&cur, var) {
        return None;
    }
    let deg = derivs
        .iter()
        .rev()
        .find(|(_, v)| !is_zero(v))
        .map(|&(k, _)| k)?;
    if deg < 2 {
        return None;
    }
    let lc = simplify(&div_e(
        derivs[deg as usize].1.clone(),
        Expr::Num(factorial_u64(deg)),
    ));
    let c_dm1 = simplify(&div_e(
        derivs[(deg - 1) as usize].1.clone(),
        Expr::Num(factorial_u64(deg - 1)),
    ));
    // lc * (var - root)^deg has (deg-1)-th coeff = -deg * lc * root => root = -c_dm1 / (deg * lc)
    let root = simplify(&div_e(
        neg_e(c_dm1),
        mul_e(Expr::Num(deg as f64), lc.clone()),
    ));
    let candidate = mul_e(
        lc.clone(),
        pow_e(sub_e(Expr::Var(var.into()), root.clone()), Expr::Num(deg as f64)),
    );
    if is_zero(&simplify(&expand(&sub_e(den.clone(), candidate)))) {
        Some((lc, root, deg))
    } else {
        None
    }
}

/// Symbolic-parameter inverse Laplace for rational expressions containing free parameters (`a`, `w`, ...).
fn try_inverse_laplace_symbolic_rational(
    num: &Expr,
    den: &Expr,
    s: &str,
    t: &str,
) -> Result<Option<Expr>, String> {
    let t_var = Expr::Var(t.into());
    let mut num = simplify(num);
    let den = simplify(den);

    // Case 1: c / (p*s + q)^n (both unexpanded and expanded perfect powers like s^3 - 3a s^2 + 3a^2 s - a^3)
    let (den_base, den_pow) = match &den {
        Expr::Pow(b, e) => match extract_nonneg_int(e) {
            Some(n) if n >= 1 => ((**b).clone(), n),
            _ => (den.clone(), 1),
        },
        _ => {
            if let Some((lc, root, deg)) = detect_symbolic_perfect_power(&den, s) {
                num = simplify(&div_e(num, lc));
                (sub_e(Expr::Var(s.into()), root), deg)
            } else {
                (den.clone(), 1)
            }
        }
    };

    if let Some((p, q)) = extract_linear(&den_base, s)
        && !is_zero(&p)
    {
        // Rewrite numerator in powers of u = p*s + q (for now handle constant or linear num)
        if !has_var(&num, s) {
            let a = simplify(&div_e(neg_e(q), p.clone()));
            let p_pow = pow_e(p, Expr::Num(den_pow as f64));
            let fact = Expr::Num(factorial_u64(den_pow - 1));
            let coeff = div_e(num, mul_e(p_pow, fact));
            let mut term = coeff;
            if den_pow > 1 {
                term = mul_e(term, pow_e(t_var.clone(), Expr::Num((den_pow - 1) as f64)));
            }
            if !is_zero(&a) {
                term = mul_e(term, make_exp(mul_e(a, t_var)));
            }
            return Ok(Some(simplify(&term)));
        }
        // Linear numerator (A*s + B) / (p*s + q)^n where n >= 2
        if den_pow >= 2
            && let Some((a_n, b_n)) = extract_linear(&num, s)
        {
            // A*s + B = (A/p)*(p*s + q) + (B - A*q/p)
            let c1 = simplify(&div_e(a_n.clone(), p.clone()));
            let c0 = simplify(&sub_e(b_n, mul_e(c1.clone(), q)));
            let t1 = try_inverse_laplace_symbolic_rational(
                &c1,
                &pow_e(den_base.clone(), Expr::Num((den_pow - 1) as f64)),
                s,
                t,
            )?;
            let t0 = try_inverse_laplace_symbolic_rational(&c0, &den, s, t)?;
            if let (Some(e1), Some(e0)) = (t1, t0) {
                return Ok(Some(simplify(&add_e(e1, e0))));
            }
        }
    }

    // Case 2: (A*s + B) / ((s - alpha)^2 ± w^2)^k  or expanded quadratic (a2*s^2 + a1*s + a0)^k
    if let Some((a2, a1, a0)) = extract_quadratic(&den_base, s)
        && !is_zero(&a2)
        && (den_pow == 1 || den_pow == 2)
    {
        // Normalize monic: alpha = -a1/(2*a2), delta = a0/a2 - alpha^2
        let alpha = simplify(&div_e(neg_e(a1), mul_e(Expr::Num(2.0), a2.clone())));
        let delta = simplify(&expand(&sub_e(
            div_e(a0, a2.clone()),
            pow_e(alpha.clone(), Expr::Num(2.0)),
        )));

        // Handle linear numerator (A*s + B) or quadratic numerator for k=2 (like s^2 - w^2)
        if den_pow == 2
            && let Some((n2, _n1, _n0)) = extract_quadratic(&num, s)
            && !is_zero(&n2)
        {
            // Write n2*s^2 + n1*s + n0 = (n2/a2)*den_base + linear_rem
            let q_const = simplify(&div_e(n2, a2.clone()));
            let rem = simplify(&expand(&sub_e(num.clone(), mul_e(q_const.clone(), den_base.clone()))));
            let part1 = try_inverse_laplace_symbolic_rational(&q_const, &den_base, s, t)?;
            let part2 = try_inverse_laplace_symbolic_rational(&rem, &den, s, t)?;
            if let (Some(p1), Some(p2)) = (part1, part2) {
                return Ok(Some(simplify(&add_e(p1, p2))));
            }
        }

        if let Some((na, nb)) = extract_linear(&num, s) {
            let scale_den = pow_e(a2, Expr::Num(den_pow as f64));
            let a_c = simplify(&div_e(na, scale_den.clone()));
            let b_c = simplify(&div_e(nb, scale_den));
            let c_c = simplify(&add_e(b_c, mul_e(a_c.clone(), alpha.clone())));
            let exp_part = if is_zero(&alpha) {
                Expr::Num(1.0)
            } else {
                make_exp(mul_e(alpha, t_var.clone()))
            };

            // Determine sign of delta: positive (`+ w^2`) vs negative (`- w^2`)
            if let Some((is_pos, w_expr)) = classify_symbolic_delta(&delta) {
                let wt = mul_e(w_expr.clone(), t_var.clone());
                if den_pow == 1 {
                    let inner = if is_pos {
                        add_e(
                            mul_e(a_c, Expr::Call("cos".into(), Box::new(wt.clone()))),
                            mul_e(div_e(c_c, w_expr), Expr::Call("sin".into(), Box::new(wt))),
                        )
                    } else {
                        add_e(
                            mul_e(a_c, Expr::Call("cosh".into(), Box::new(wt.clone()))),
                            mul_e(div_e(c_c, w_expr), Expr::Call("sinh".into(), Box::new(wt))),
                        )
                    };
                    return Ok(Some(simplify(&mul_e(exp_part, inner))));
                }
                if den_pow == 2 && is_pos {
                    let t_sin = mul_e(
                        div_e(a_c, mul_e(Expr::Num(2.0), w_expr.clone())),
                        mul_e(t_var.clone(), Expr::Call("sin".into(), Box::new(wt.clone()))),
                    );
                    let sin_minus = div_e(
                        mul_e(
                            c_c,
                            sub_e(
                                Expr::Call("sin".into(), Box::new(wt.clone())),
                                mul_e(
                                    mul_e(w_expr.clone(), t_var),
                                    Expr::Call("cos".into(), Box::new(wt)),
                                ),
                            ),
                        ),
                        mul_e(Expr::Num(2.0), pow_e(w_expr, Expr::Num(3.0))),
                    );
                    return Ok(Some(simplify(&mul_e(exp_part, add_e(t_sin, sin_minus)))));
                }
            }
        }
    }

    // Case 3: Factored product of two linear symbolic factors (s - a)*(s - b)
    if let Expr::Mul(f1, f2) = &den
        && let (Some((p1, q1)), Some((p2, q2))) = (extract_linear(f1, s), extract_linear(f2, s))
        && !is_zero(&p1)
        && !is_zero(&p2)
        && let Some((na, nb)) = extract_linear(&num, s)
    {
        let r1 = simplify(&div_e(neg_e(q1), p1.clone()));
        let r2 = simplify(&div_e(neg_e(q2), p2.clone()));
        let diff = simplify(&sub_e(r1.clone(), r2.clone()));
        if !is_zero(&diff) {
            // (na*s + nb) / (p1*p2*(s - r1)*(s - r2))
            let p12 = mul_e(p1, p2);
            let res1 = simplify(&div_e(
                add_e(mul_e(na.clone(), r1.clone()), nb.clone()),
                mul_e(p12.clone(), diff.clone()),
            ));
            let res2 = simplify(&div_e(
                add_e(mul_e(na, r2.clone()), nb),
                mul_e(p12, neg_e(diff)),
            ));
            let e1 = mul_e(res1, make_exp(mul_e(r1, t_var.clone())));
            let e2 = mul_e(res2, make_exp(mul_e(r2, t_var)));
            return Ok(Some(simplify(&add_e(e1, e2))));
        }
    }

    Ok(None)
}

/// Classify a symbolic discriminant `delta` as `(true, w)` for `+w^2` or `(false, w)` for `-w^2`.
fn classify_symbolic_delta(delta: &Expr) -> Option<(bool, Expr)> {
    let d = simplify(delta);
    if is_zero(&d) {
        return None;
    }
    if let Some(v) = eval_const_real(&d) {
        return if v > 0.0 {
            Some((true, symbolic_sqrt_positive(&d).ok()?))
        } else {
            Some((false, symbolic_sqrt_positive(&clean_f64_expr(-v)).ok()?))
        };
    }
    // Check manifestly negative form `-w^2`
    if let Expr::Neg(inner) = &d {
        let w = symbolic_sqrt_positive(inner).ok()?;
        return Some((false, w));
    }
    if let Expr::Mul(a, b) = &d
        && let Some(va) = eval_const_real(a)
        && va < 0.0
    {
        let pos = simplify(&mul_e(clean_f64_expr(-va), (**b).clone()));
        let w = symbolic_sqrt_positive(&pos).ok()?;
        return Some((false, w));
    }
    // Default for symbolic expression like `w^2` or `a^2 + b^2`: positive
    let w = symbolic_sqrt_positive(&d).ok()?;
    Some((true, w))
}

// ============================================================================
// FloatPoly + Exact Complex Laurent Residue Engine (for Laplace & Z inverses)
// ============================================================================

#[derive(Debug, Clone)]
struct FloatPoly {
    coeffs: Vec<f64>, // [c0, c1, ..., cd]
}

impl FloatPoly {
    fn from_coeffs(mut coeffs: Vec<f64>) -> Self {
        let scale = coeffs.iter().fold(0.0_f64, |m, &c| m.max(c.abs())).max(1.0);
        while coeffs.last().is_some_and(|&c| c.abs() <= 1e-13 * scale) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    fn from_unipoly(p: &UniPoly) -> Self {
        Self::from_coeffs(p.coeffs.iter().map(|r| r.to_f64()).collect())
    }

    fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    fn degree(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    fn leading_coeff(&self) -> f64 {
        self.coeffs.last().copied().unwrap_or(0.0)
    }

    fn scale(&self, k: f64) -> Self {
        Self::from_coeffs(self.coeffs.iter().map(|&c| c * k).collect())
    }

    fn add(&self, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = vec![0.0; n];
        for i in 0..n {
            out[i] = self.coeffs.get(i).copied().unwrap_or(0.0)
                + rhs.coeffs.get(i).copied().unwrap_or(0.0);
        }
        Self::from_coeffs(out)
    }

    fn sub(&self, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = vec![0.0; n];
        for i in 0..n {
            out[i] = self.coeffs.get(i).copied().unwrap_or(0.0)
                - rhs.coeffs.get(i).copied().unwrap_or(0.0);
        }
        Self::from_coeffs(out)
    }

    fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self { coeffs: Vec::new() };
        }
        let mut out = vec![0.0; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                out[i + j] += a * b;
            }
        }
        Self::from_coeffs(out)
    }

    fn pow(&self, mut e: u32) -> Self {
        let mut res = Self::from_coeffs(vec![1.0]);
        let mut base = self.clone();
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        res
    }

    fn div_rem(&self, d: &Self) -> Option<(Self, Self)> {
        if d.is_zero() {
            return None;
        }
        if self.is_zero() || self.degree() < d.degree() {
            return Some((Self { coeffs: Vec::new() }, self.clone()));
        }
        let d_deg = d.degree();
        let d_lc = d.leading_coeff();
        let mut rem = self.coeffs.clone();
        let mut q = vec![0.0; self.degree() - d_deg + 1];
        for i in (d_deg..self.coeffs.len()).rev() {
            let c = rem[i];
            if c.abs() < 1e-15 {
                continue;
            }
            let f = c / d_lc;
            let shift = i - d_deg;
            q[shift] = f;
            for j in 0..=d_deg {
                rem[j + shift] -= f * d.coeffs[j];
            }
        }
        Some((Self::from_coeffs(q), Self::from_coeffs(rem)))
    }

    fn from_expr(expr: &Expr, var: &str) -> Option<Self> {
        if !has_var(expr, var) {
            let v = eval_const_real(expr)?;
            return Some(Self::from_coeffs(vec![v]));
        }
        match expr {
            Expr::Var(v) if v == var => Some(Self::from_coeffs(vec![0.0, 1.0])),
            Expr::Neg(a) => Some(Self::from_expr(a, var)?.scale(-1.0)),
            Expr::Add(a, b) => Some(Self::from_expr(a, var)?.add(&Self::from_expr(b, var)?)),
            Expr::Sub(a, b) => Some(Self::from_expr(a, var)?.sub(&Self::from_expr(b, var)?)),
            Expr::Mul(a, b) => Some(Self::from_expr(a, var)?.mul(&Self::from_expr(b, var)?)),
            Expr::Div(a, b) if !has_var(b, var) => {
                let d = eval_const_real(b)?;
                if d.abs() < 1e-15 {
                    return None;
                }
                Some(Self::from_expr(a, var)?.scale(1.0 / d))
            }
            Expr::Pow(base, exp) => {
                let e = extract_nonneg_int(exp)?;
                Some(Self::from_expr(base, var)?.pow(e))
            }
            _ => None,
        }
    }
}

/// Group complex polynomial roots into `(pole, multiplicity)` pairs.
fn cluster_poles(roots: &[Complex]) -> Vec<(Complex, usize)> {
    let mut clusters: Vec<(Complex, usize)> = Vec::new();
    for &r in roots {
        let tol = 1e-4 * (1.0 + r.abs());
        if let Some((mean, count)) = clusters.iter_mut().find(|(m, _)| (*m - r).abs() < tol) {
            let c = *count as f64;
            *mean = Complex::new((mean.re * c + r.re) / (c + 1.0), (mean.im * c + r.im) / (c + 1.0));
            *count += 1;
        } else {
            clusters.push((r, 1));
        }
    }
    // Snap near-real poles to exact real axis
    for (p, _) in &mut clusters {
        if p.im.abs() < 1e-6 * (1.0 + p.abs()) {
            p.im = 0.0;
        }
        if p.re.abs() < 1e-10 {
            p.re = 0.0;
        }
    }
    clusters
}

/// Compute Taylor coefficients `a_j = P^{(j)}(p) / j!` for `j = 0..m` via complex Horner shift.
fn complex_taylor_shift(coeffs: &[Complex], p: Complex, m: usize) -> Vec<Complex> {
    let mut cur = coeffs.to_vec();
    let mut out = Vec::with_capacity(m);
    for _ in 0..m {
        if cur.is_empty() {
            out.push(Complex::ZERO);
            continue;
        }
        // Synthetic division by (z - p): cur(z) = q(z)*(z - p) + rem
        let deg = cur.len() - 1;
        let mut q = vec![Complex::ZERO; deg];
        let mut acc = cur[deg];
        for i in (0..deg).rev() {
            q[i] = acc;
            acc = acc * p + cur[i];
        }
        out.push(acc);
        cur = q;
    }
    out
}

/// Compute Laurent principal-part coefficients `[c_1, c_2, ..., c_m]` where
/// `P(z) / Q(z) = sum_{r=1}^{m} c_r / (z - p)^r + O(1)` near pole `p` of multiplicity `m`.
fn laurent_principal_part(
    num: &FloatPoly,
    poles: &[(Complex, usize)],
    target_idx: usize,
    den_lc: f64,
) -> Option<Vec<Complex>> {
    let (p, m) = poles[target_idx];
    // Build R(z) = den_lc * prod_{j != target_idx} (z - p_j)^{m_j}
    let mut r_poly = vec![Complex::from_real(den_lc)];
    for (j, &(pj, mj)) in poles.iter().enumerate() {
        if j == target_idx {
            continue;
        }
        for _ in 0..mj {
            let mut next = vec![Complex::ZERO; r_poly.len() + 1];
            for (k, &ck) in r_poly.iter().enumerate() {
                next[k] = next[k] - ck * pj;
                next[k + 1] = next[k + 1] + ck;
            }
            r_poly = next;
        }
    }

    let p_complex: Vec<Complex> = num.coeffs.iter().map(|&c| Complex::from_real(c)).collect();
    let a = complex_taylor_shift(&p_complex, p, m);
    let b = complex_taylor_shift(&r_poly, p, m);
    if b.is_empty() || b[0].abs() < 1e-14 {
        return None;
    }

    // Power series division H(u) = A(u) / B(u) mod u^m
    let mut h = vec![Complex::ZERO; m];
    for j in 0..m {
        let mut sum = a[j];
        for l in 1..=j {
            sum = sum - b[l] * h[j - l];
        }
        h[j] = sum / b[0];
    }

    // c_r = h[m - r] for r = 1..=m
    let mut c = Vec::with_capacity(m);
    for r in 1..=m {
        c.push(h[m - r]);
    }
    Some(c)
}

fn inverse_laplace_float_poly(p: &FloatPoly, q: &FloatPoly, t: &str) -> Result<Expr, String> {
    let (quot, rem) = p.div_rem(q).ok_or("Polinom bölme hatası")?;
    if quot.degree() >= 1 {
        return Err(
            "Ters Laplace dönüşümü pay derecesi payda derecesinden büyük ifadeler için desteklenmiyor"
                .into(),
        );
    }
    let mut terms = Vec::new();
    if !quot.is_zero() {
        terms.push(mul_e(
            clean_f64_expr(quot.coeffs[0]),
            Expr::Call("delta".into(), Box::new(Expr::Var(t.into()))),
        ));
    }
    if rem.is_zero() {
        return Ok(simplify(&sum_terms(terms)));
    }

    let roots = polynomial_roots_complex(&q.coeffs);
    if roots.len() != q.degree() {
        return Err("Payda polinomunun kökleri bulunamadı".into());
    }
    let poles = cluster_poles(&roots);
    let lc = q.leading_coeff();
    let t_var = Expr::Var(t.into());

    for (idx, &(pole, _mult)) in poles.iter().enumerate() {
        if pole.im < -1e-6 {
            continue; // conjugate partner handled with pole.im > 0
        }
        let cs = laurent_principal_part(&rem, &poles, idx, lc)
            .ok_or_else(|| "Kutup artık katsayıları hesaplanamadı".to_string())?;
        let exp_part = if pole.re.abs() < 1e-10 {
            Expr::Num(1.0)
        } else {
            make_exp(mul_e(clean_f64_expr(pole.re), t_var.clone()))
        };

        if pole.im.abs() <= 1e-6 {
            // Real pole of multiplicity `mult`
            for (r_idx, &cr) in cs.iter().enumerate() {
                let r = r_idx + 1;
                let coeff = cr.re / factorial_u64((r - 1) as u32);
                if coeff.abs() < 1e-11 {
                    continue;
                }
                let mut term = clean_f64_expr(coeff);
                if r > 1 {
                    term = mul_e(term, pow_e(t_var.clone(), Expr::Num((r - 1) as f64)));
                }
                term = mul_e(term, exp_part.clone());
                terms.push(term);
            }
        } else {
            // Complex conjugate pair alpha ± i*w
            let w_expr = clean_f64_expr(pole.im);
            let wt = mul_e(w_expr, t_var.clone());
            for (r_idx, &cr) in cs.iter().enumerate() {
                let r = r_idx + 1;
                let inv_fact = 1.0 / factorial_u64((r - 1) as u32);
                let cos_c = 2.0 * cr.re * inv_fact;
                let sin_c = -2.0 * cr.im * inv_fact;
                let mut inner = Expr::Num(0.0);
                if cos_c.abs() > 1e-11 {
                    inner = add_e(
                        inner,
                        mul_e(clean_f64_expr(cos_c), Expr::Call("cos".into(), Box::new(wt.clone()))),
                    );
                }
                if sin_c.abs() > 1e-11 {
                    inner = add_e(
                        inner,
                        mul_e(clean_f64_expr(sin_c), Expr::Call("sin".into(), Box::new(wt.clone()))),
                    );
                }
                if is_zero(&inner) {
                    continue;
                }
                let mut term = inner;
                if r > 1 {
                    term = mul_e(pow_e(t_var.clone(), Expr::Num((r - 1) as f64)), term);
                }
                term = mul_e(exp_part.clone(), term);
                terms.push(term);
            }
        }
    }

    Ok(simplify(&sum_terms(terms)))
}

fn sum_terms(terms: Vec<Expr>) -> Expr {
    let mut iter = terms.into_iter().filter(|e| !is_zero(e));
    let Some(first) = iter.next() else {
        return Expr::Num(0.0);
    };
    iter.fold(first, add_e)
}

// ============================================================================
// 3. Symbolic Fourier Transform & Inverse Fourier Transform
// ============================================================================
// Convention:
//   F{f(t)}(w)    = ∫_{-∞}^{∞} f(t) e^{-i w t} dt
//   F^{-1}{F(w)}(t) = (1 / 2π) ∫_{-∞}^{∞} F(w) e^{i w t} dw = (1 / 2π) F{F(u)}(-t)

fn fourier_expr(expr: &Expr, t: &str, w: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Fourier dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let e = simplify(expr);
    if is_zero(&e) {
        return Ok(Expr::Num(0.0));
    }

    // Linearity: Neg / Add / Sub
    match &e {
        Expr::Neg(a) => return Ok(simplify(&neg_e(fourier_expr(a, t, w, depth + 1)?))),
        Expr::Add(a, b) => {
            let fa = fourier_expr(a, t, w, depth + 1)?;
            let fb = fourier_expr(b, t, w, depth + 1)?;
            return Ok(simplify(&add_e(fa, fb)));
        }
        Expr::Sub(a, b) => {
            let fa = fourier_expr(a, t, w, depth + 1)?;
            let fb = fourier_expr(b, t, w, depth + 1)?;
            return Ok(simplify(&sub_e(fa, fb)));
        }
        _ => {}
    }

    // Constant c: F{c}(w) = 2 * pi * c * delta(w)
    if !has_var(&e, t) {
        return Ok(simplify(&mul_e(
            mul_e(Expr::Num(2.0), mul_e(Expr::Var("pi".into()), e)),
            Expr::Call("delta".into(), Box::new(Expr::Var(w.into()))),
        )));
    }

    let (const_c, factors) = split_mul_const_and_var(&e, t);
    if factors.is_empty() {
        return Ok(simplify(&mul_e(
            mul_e(Expr::Num(2.0), mul_e(Expr::Var("pi".into()), const_c)),
            Expr::Call("delta".into(), Box::new(Expr::Var(w.into()))),
        )));
    }

    let core = fourier_product(&factors, t, w, depth + 1)?;
    Ok(simplify(&mul_e(const_c, core)))
}

fn fourier_product(factors: &[Expr], t: &str, w: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Fourier dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let w_var = Expr::Var(w.into());
    let i_var = Expr::Var("i".into());

    // 1. Dirac delta factor: g(t) * delta(a*t + b) -> (1/|a|) * g(t0) * e^{-i*w*t0}, t0 = -b/a
    if let Some(idx) = factors
        .iter()
        .position(|f| matches!(f, Expr::Call(n, _) if is_delta_name(n)))
    {
        let Expr::Call(_, arg) = &factors[idx] else {
            unreachable!()
        };
        let (a, b) = extract_linear(arg, t)
            .ok_or_else(|| "Dirac delta argümanı doğrusal olmalıdır".to_string())?;
        check_nonzero_param(&a, "Dirac delta")?;
        let t0 = simplify(&div_e(neg_e(b), a.clone()));
        let inv_abs_a = reciprocal_abs_expr(&a);
        let rest_at_t0 = factors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != idx)
            .map(|(_, f)| substitute(f, t, &t0))
            .reduce(mul_e)
            .unwrap_or(Expr::Num(1.0));
        let phase = make_exp(neg_e(mul_e(i_var, mul_e(w_var, t0))));
        return Ok(simplify(&mul_e(inv_abs_a, mul_e(rest_at_t0, phase))));
    }

    // 2. Modulation: extract pure imaginary exponential factors e^{i * w0 * t + b}
    let mut mod_w0 = Expr::Num(0.0);
    let mut mod_b = Expr::Num(0.0);
    let mut has_mod = false;
    let mut non_mod = Vec::new();
    for f in factors {
        if let Some(u) = as_exp_arg(f)
            && let Some((a, b)) = extract_linear(&u, t)
            && !is_zero(&a)
            && let Some(w0) = extract_imaginary_coeff(&a)
        {
            has_mod = true;
            mod_w0 = simplify(&add_e(mod_w0, w0));
            mod_b = simplify(&add_e(mod_b, b));
            continue;
        }
        non_mod.push(f.clone());
    }
    if has_mod {
        let scale = make_exp(mod_b);
        if non_mod.is_empty() {
            // F{e^{i*w0*t}} = 2*pi*delta(w - w0)
            return Ok(simplify(&mul_e(
                scale,
                mul_e(
                    mul_e(Expr::Num(2.0), Expr::Var("pi".into())),
                    Expr::Call("delta".into(), Box::new(sub_e(w_var, mod_w0))),
                ),
            )));
        }
        // F{e^{i*w0*t} h(t)}(w) = H(w - w0)
        let inner = fourier_product(&non_mod, t, w, depth + 1)?;
        let shifted = substitute(&inner, w, &sub_e(w_var, mod_w0));
        return Ok(simplify(&mul_e(scale, shifted)));
    }

    // 3. One-sided causal exponential: e^{-a*t} * heaviside(t) -> 1 / (a + i*w) (a > 0)
    if factors.len() == 2 {
        let pair_try = match (&factors[0], &factors[1]) {
            (e1, Expr::Call(n, h_arg)) if is_heaviside_name(n) => Some((e1, h_arg.as_ref())),
            (Expr::Call(n, h_arg), e1) if is_heaviside_name(n) => Some((e1, h_arg.as_ref())),
            _ => None,
        };
        if let Some((exp_f, h_arg)) = pair_try
            && let Some(u) = as_exp_arg(exp_f)
            && let Some((ea, eb)) = extract_linear(&u, t)
            && let Some((hc, hd)) = extract_linear(h_arg, t)
            && !is_zero(&hc)
        {
            let neg_ea = simplify(&neg_e(ea));
            // Check u(hc*(t - t0)) with hc > 0 and neg_ea > 0
            let hc_pos = eval_const_real(&hc).map(|v| v > 0.0).unwrap_or(true);
            if hc_pos {
                check_positive_param(&neg_ea, "Fourier tek taraflı üstel e^{-a*t}u(t)")?;
                let t0 = simplify(&div_e(neg_e(hd), hc));
                // ∫_{t0}^∞ e^{-a*t + eb} e^{-i*w*t} dt = e^{eb - (a + i*w)*t0} / (a + i*w)
                let denom = add_e(neg_ea.clone(), mul_e(i_var, w_var));
                let exponent = sub_e(eb, mul_e(denom.clone(), t0));
                return Ok(simplify(&div_e(make_exp(exponent), denom)));
            }
        }
    }

    // 4. sin(a*t + b) / (c*t + d) -> scaled sinc when roots coincide!
    if factors.len() == 2
        && let Some(res) = try_fourier_sin_over_t(factors, t, w, depth)?
    {
        return Ok(res);
    }

    // 5. Modulation by cos(w0*t) or sin(w0*t): cos(w0*t)*h(t) = (1/2)(e^{i w0 t} + e^{-i w0 t}) h(t)
    if factors.len() >= 2
        && let Some(idx) = factors.iter().position(|f| {
            matches!(f, Expr::Call(n, a) if (n == "cos" || n == "sin") && extract_linear(a, t).is_some())
        })
    {
        let Expr::Call(name, arg) = &factors[idx] else {
            unreachable!()
        };
        let (w0, phi) = extract_linear(arg, t).unwrap();
        let rest_expr = factors
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != idx)
            .map(|(_, f)| f.clone())
            .reduce(mul_e)
            .unwrap_or(Expr::Num(1.0));
        let h_w = fourier_expr(&rest_expr, t, w, depth + 1)?;
        let h_minus = substitute(&h_w, w, &sub_e(w_var.clone(), w0.clone()));
        let h_plus = substitute(&h_w, w, &add_e(w_var, w0));
        let e_pos_phi = make_exp(mul_e(i_var.clone(), phi.clone()));
        let e_neg_phi = make_exp(neg_e(mul_e(i_var.clone(), phi)));
        return if name == "cos" {
            Ok(simplify(&div_e(
                add_e(mul_e(e_pos_phi, h_minus), mul_e(e_neg_phi, h_plus)),
                Expr::Num(2.0),
            )))
        } else {
            Ok(simplify(&div_e(
                sub_e(mul_e(e_pos_phi, h_minus), mul_e(e_neg_phi, h_plus)),
                mul_e(Expr::Num(2.0), i_var),
            )))
        };
    }

    // 6. Multiplication by t^n: F{t^n h(t)}(w) = i^n d^n/dw^n H(w)
    let mut t_pow: u32 = 0;
    let mut rest = Vec::new();
    for f in factors {
        if matches!(f, Expr::Var(v) if v == t) {
            t_pow += 1;
            continue;
        }
        if let Expr::Pow(base, exp) = f
            && matches!(base.as_ref(), Expr::Var(v) if v == t)
            && let Some(k) = extract_nonneg_int(exp)
        {
            t_pow += k;
            continue;
        }
        rest.push(f.clone());
    }
    if t_pow > 0 && !rest.is_empty() {
        let mut h = fourier_product(&rest, t, w, depth + 1)?;
        for _ in 0..t_pow {
            h = simplify(&mul_e(i_var.clone(), differentiate(&h, w)?));
        }
        return Ok(h);
    }

    if factors.len() == 1 {
        return fourier_single(&factors[0], t, w, depth + 1);
    }

    Err("Bu çarpım ifadesinin sembolik Fourier dönüşümü desteklenmiyor".into())
}

fn try_fourier_sin_over_t(
    factors: &[Expr],
    t: &str,
    w: &str,
    depth: usize,
) -> Result<Option<Expr>, String> {
    let (sin_e, inv_e) = match (&factors[0], &factors[1]) {
        (s_e @ Expr::Call(n, _), d_e @ Expr::Div(_, _)) if n == "sin" => (s_e, d_e),
        (d_e @ Expr::Div(_, _), s_e @ Expr::Call(n, _)) if n == "sin" => (s_e, d_e),
        _ => return Ok(None),
    };
    let Expr::Call(_, s_arg) = sin_e else { return Ok(None) };
    let Expr::Div(one, den) = inv_e else { return Ok(None) };
    if has_var(one, t) {
        return Ok(None);
    }
    let Some((sa, sb)) = extract_linear(s_arg, t) else {
        return Ok(None);
    };
    let Some((da, db)) = extract_linear(den, t) else {
        return Ok(None);
    };
    if is_zero(&sa) || is_zero(&da) {
        return Ok(None);
    }
    // Check that sin(sa*(t - t0)) / (da*(t - t0)) share the same root t0 = -sb/sa = -db/da
    let t0_s = simplify(&div_e(neg_e(sb), sa.clone()));
    let t0_d = simplify(&div_e(neg_e(db), da.clone()));
    if !is_zero(&simplify(&sub_e(t0_s.clone(), t0_d))) {
        return Ok(None);
    }
    // sin(sa*(t - t0)) / (da*(t - t0)) = (sa / da) * sinc(sa*(t - t0))
    let coeff = simplify(&mul_e((**one).clone(), div_e(sa.clone(), da)));
    let sinc_expr = Expr::Call("sinc".into(), Box::new((**s_arg).clone()));
    let f_sinc = fourier_single(&sinc_expr, t, w, depth + 1)?;
    Ok(Some(simplify(&mul_e(coeff, f_sinc))))
}

fn fourier_single(expr: &Expr, t: &str, w: &str, depth: usize) -> Result<Expr, String> {
    let w_var = Expr::Var(w.into());
    let i_var = Expr::Var("i".into());

    // 1. Exponential forms: e^{-a |c*t + d|}, e^{-a t^2 + b t + c}, e^{i*w0*t}
    if let Some(u) = as_exp_arg(expr) {
        // 1a. e^{-a |c*t + d| + b_const}: double-sided exponential
        if let Some((a_pos, inner_abs, b_const)) = extract_neg_abs_exponent(&u, t) {
            check_positive_param(&a_pos, "Fourier e^{-a|t|}")?;
            let (c, d) = extract_linear(&inner_abs, t).ok_or_else(|| {
                "Mutlak değer içindeki ifade doğrusal olmalıdır".to_string()
            })?;
            check_nonzero_param(&c, "Fourier e^{-a|c*t+d|}")?;
            // |c*t + d| = |c| * |t - t0| => effective decay rate alpha = a_pos * |c|
            let abs_c = abs_const_expr(&c);
            let alpha = simplify(&mul_e(a_pos, abs_c));
            check_positive_param(&alpha, "Fourier e^{-a|t|}")?;
            let t0 = simplify(&div_e(neg_e(d), c));
            // F{e^{-alpha |t - t0|}} = e^{-i*w*t0} * 2*alpha / (alpha^2 + w^2)
            let base_f = div_e(
                mul_e(Expr::Num(2.0), alpha.clone()),
                add_e(pow_e(alpha, Expr::Num(2.0)), pow_e(w_var.clone(), Expr::Num(2.0))),
            );
            let shift = make_exp(neg_e(mul_e(i_var, mul_e(w_var, t0))));
            return Ok(simplify(&mul_e(make_exp(b_const), mul_e(shift, base_f))));
        }

        // 1b. Gaussian e^{-a t^2 + b t + c} (a > 0)
        if let Some((q2, q1, q0)) = extract_quadratic(&u, t)
            && !is_zero(&q2)
        {
            let a = simplify(&neg_e(q2));
            check_positive_param(&a, "Fourier Gauss e^{-a t^2}")?;
            // Complete square: -a*(t - t0)^2 + (q0 + a*t0^2), where t0 = q1 / (2*a)
            let t0 = simplify(&div_e(q1, mul_e(Expr::Num(2.0), a.clone())));
            let const_exp = simplify(&add_e(q0, mul_e(a.clone(), pow_e(t0.clone(), Expr::Num(2.0)))));
            // F{e^{-a*(t - t0)^2}} = e^{-i*w*t0} * sqrt(pi / a) * e^{-w^2 / (4*a)}
            let prefactor = Expr::Call(
                "sqrt".into(),
                Box::new(div_e(Expr::Var("pi".into()), a.clone())),
            );
            let gauss_w = make_exp(neg_e(div_e(
                pow_e(w_var.clone(), Expr::Num(2.0)),
                mul_e(Expr::Num(4.0), a),
            )));
            let shift = make_exp(neg_e(mul_e(i_var, mul_e(w_var, t0))));
            return Ok(simplify(&mul_e(
                make_exp(const_exp),
                mul_e(shift, mul_e(prefactor, gauss_w)),
            )));
        }

        // 1c. Pure imaginary linear exponential e^{i*w0*t + b}
        if let Some((a, b)) = extract_linear(&u, t)
            && !is_zero(&a)
        {
            if let Some(w0) = extract_imaginary_coeff(&a) {
                return Ok(simplify(&mul_e(
                    make_exp(b),
                    mul_e(
                        mul_e(Expr::Num(2.0), Expr::Var("pi".into())),
                        Expr::Call("delta".into(), Box::new(sub_e(w_var, w0))),
                    ),
                )));
            }
            return Err("Fourier dönüşümü yakınsamıyor: gerçel üstel e^{a*t} tüm gerçel eksende integrallenebilir değil".into());
        }
    }

    // 2. Lorentzian: c / (a2*t^2 + a1*t + a0) with discriminant < 0 (a2 > 0, delta > 0)
    if let Expr::Div(num, den) = expr
        && !has_var(num, t)
        && let Some((a2, a1, a0)) = extract_quadratic(den, t)
        && !is_zero(&a2)
    {
        // Rewrite a2*t^2 + a1*t + a0 = a2 * ((t - t0)^2 + alpha^2)
        // t0 = -a1 / (2*a2), alpha^2 = a0/a2 - t0^2
        let t0 = simplify(&div_e(neg_e(a1), mul_e(Expr::Num(2.0), a2.clone())));
        let alpha_sq = simplify(&expand(&sub_e(
            div_e(a0, a2.clone()),
            pow_e(t0.clone(), Expr::Num(2.0)),
        )));
        check_positive_param(&alpha_sq, "Fourier Lorentzian 1/(a^2 + t^2)")?;
        let alpha = symbolic_sqrt_positive(&alpha_sq)?;
        // F{1 / ((t - t0)^2 + alpha^2)} = e^{-i*w*t0} * (pi / alpha) * e^{-alpha * |w|}
        let base_f = mul_e(
            div_e(Expr::Var("pi".into()), alpha.clone()),
            make_exp(neg_e(mul_e(alpha, Expr::Abs(Box::new(w_var.clone()))))),
        );
        let shift = make_exp(neg_e(mul_e(i_var, mul_e(w_var, t0))));
        return Ok(simplify(&mul_e(
            div_e((**num).clone(), a2),
            mul_e(shift, base_f),
        )));
    }

    // 3. Named functions: rect, sinc, cos, sin, delta
    if let Expr::Call(name, arg) = expr {
        match name.as_str() {
            "rect" => {
                // F{rect(a*t + b)}(w) = (1/|a|) * e^{i*w*b/a} * sinc(w / (2*|a|))
                let (a, b) = extract_linear(arg, t)
                    .ok_or_else(|| "rect argümanı doğrusal olmalıdır".to_string())?;
                check_nonzero_param(&a, "rect")?;
                let abs_a = abs_const_expr(&a);
                let t0 = simplify(&div_e(neg_e(b), a));
                let sinc_arg = div_e(w_var.clone(), mul_e(Expr::Num(2.0), abs_a.clone()));
                let base_f = div_e(Expr::Call("sinc".into(), Box::new(sinc_arg)), abs_a);
                let shift = make_exp(neg_e(mul_e(i_var, mul_e(w_var, t0))));
                return Ok(simplify(&mul_e(shift, base_f)));
            }
            "sinc" => {
                // F{sinc(a*t + b)}(w) = (pi / |a|) * e^{-i*w*t0} * rect(w / (2*|a|))
                let (a, b) = extract_linear(arg, t)
                    .ok_or_else(|| "sinc argümanı doğrusal olmalıdır".to_string())?;
                check_nonzero_param(&a, "sinc")?;
                let abs_a = abs_const_expr(&a);
                let t0 = simplify(&div_e(neg_e(b), a));
                let rect_arg = div_e(w_var.clone(), mul_e(Expr::Num(2.0), abs_a.clone()));
                let base_f = mul_e(
                    div_e(Expr::Var("pi".into()), abs_a),
                    Expr::Call("rect".into(), Box::new(rect_arg)),
                );
                let shift = make_exp(neg_e(mul_e(i_var, mul_e(w_var, t0))));
                return Ok(simplify(&mul_e(shift, base_f)));
            }
            "cos" => {
                // F{cos(w0*t + phi)} = pi * (e^{i*phi}*delta(w - w0) + e^{-i*phi}*delta(w + w0))
                let (w0, phi) = extract_linear(arg, t)
                    .ok_or_else(|| "cos argümanı doğrusal olmalıdır".to_string())?;
                let d_minus = Expr::Call("delta".into(), Box::new(sub_e(w_var.clone(), w0.clone())));
                let d_plus = Expr::Call("delta".into(), Box::new(add_e(w_var, w0)));
                let e_p = make_exp(mul_e(i_var.clone(), phi.clone()));
                let e_m = make_exp(neg_e(mul_e(i_var, phi)));
                return Ok(simplify(&mul_e(
                    Expr::Var("pi".into()),
                    add_e(mul_e(e_p, d_minus), mul_e(e_m, d_plus)),
                )));
            }
            "sin" => {
                // F{sin(w0*t + phi)} = -i * pi * (e^{i*phi}*delta(w - w0) - e^{-i*phi}*delta(w + w0))
                let (w0, phi) = extract_linear(arg, t)
                    .ok_or_else(|| "sin argümanı doğrusal olmalıdır".to_string())?;
                let d_minus = Expr::Call("delta".into(), Box::new(sub_e(w_var.clone(), w0.clone())));
                let d_plus = Expr::Call("delta".into(), Box::new(add_e(w_var, w0)));
                let e_p = make_exp(mul_e(i_var.clone(), phi.clone()));
                let e_m = make_exp(neg_e(mul_e(i_var.clone(), phi)));
                return Ok(simplify(&mul_e(
                    neg_e(mul_e(i_var, Expr::Var("pi".into()))),
                    sub_e(mul_e(e_p, d_minus), mul_e(e_m, d_plus)),
                )));
            }
            n if is_delta_name(n) => {
                return fourier_product(std::slice::from_ref(expr), t, w, depth + 1);
            }
            _ => {}
        }
    }

    Err("Bu ifadenin sembolik Fourier dönüşümü desteklenmiyor".into())
}

/// Inverse Fourier transform using exact duality `F^{-1}{F(w)}(t) = (1 / 2π) F{F(u)}(-t)`,
/// plus direct handling for causal `1 / (a + i*w)`.
fn inverse_fourier_expr(expr: &Expr, w: &str, t: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Ters Fourier dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let e = simplify(expr);
    if is_zero(&e) {
        return Ok(Expr::Num(0.0));
    }

    // Direct linearity so `delta(w - w0) ± delta(w + w0)` can recombine cleanly to cos/sin
    if let Some(trig) = try_inverse_fourier_delta_pair(&e, w, t) {
        return Ok(trig);
    }

    // Direct causal pole: c / (a + i*w) -> c * e^{-a*t} * heaviside(t) for a > 0
    if let Expr::Div(num, den) = &e
        && !has_var(num, w)
        && let Some((coeff_w, a)) = extract_linear(den, w)
        && let Some(im_w) = extract_imaginary_coeff(&coeff_w)
        && !is_zero(&im_w)
    {
        // den = a + i * im_w * w = im_w * (a/im_w + i*w)
        let alpha = simplify(&div_e(a, im_w.clone()));
        if let Some(av) = eval_const_real(&alpha) {
            if av > 0.0 {
                let scale = simplify(&div_e((**num).clone(), im_w));
                return Ok(simplify(&mul_e(
                    scale,
                    mul_e(
                        make_exp(neg_e(mul_e(alpha, Expr::Var(t.into())))),
                        Expr::Call("heaviside".into(), Box::new(Expr::Var(t.into()))),
                    ),
                )));
            }
        } else {
            let scale = simplify(&div_e((**num).clone(), im_w));
            return Ok(simplify(&mul_e(
                scale,
                mul_e(
                    make_exp(neg_e(mul_e(alpha, Expr::Var(t.into())))),
                    Expr::Call("heaviside".into(), Box::new(Expr::Var(t.into()))),
                ),
            )));
        }
    }

    // General exact duality: F^{-1}{F(w)}(t) = (1 / 2π) * F{F(w)}(v)|_{v = -t}
    let tmp_var = "__rustmath_ift_v";
    let fwd = fourier_expr(&e, w, tmp_var, depth + 1)?;
    let dual = substitute(&fwd, tmp_var, &neg_e(Expr::Var(t.into())));
    let res = div_e(dual, mul_e(Expr::Num(2.0), Expr::Var("pi".into())));
    Ok(clean_fourier_expr(&res))
}

/// Recognize `c * (delta(w - w0) + delta(w + w0)) -> (c/pi)*cos(w0*t)` and
/// `c * (delta(w - w0) - delta(w + w0)) -> (i*c/pi)*sin(w0*t)` for clean real output.
fn try_inverse_fourier_delta_pair(expr: &Expr, w: &str, t: &str) -> Option<Expr> {
    let (scale, inner) = match expr {
        Expr::Mul(a, b) if !has_var(a, w) => ((**a).clone(), (**b).clone()),
        Expr::Mul(a, b) if !has_var(b, w) => ((**b).clone(), (**a).clone()),
        Expr::Div(a, b) if !has_var(b, w) => (div_e(Expr::Num(1.0), (**b).clone()), (**a).clone()),
        _ => (Expr::Num(1.0), expr.clone()),
    };

    let (is_sub, d1, d2) = match &inner {
        Expr::Add(a, b) => (false, a.as_ref(), b.as_ref()),
        Expr::Sub(a, b) => (true, a.as_ref(), b.as_ref()),
        _ => return None,
    };

    let (Expr::Call(n1, a1), Expr::Call(n2, a2)) = (d1, d2) else {
        return None;
    };
    if !is_delta_name(n1) || !is_delta_name(n2) {
        return None;
    }
    let (c1, b1) = extract_linear(a1, w)?;
    let (c2, b2) = extract_linear(a2, w)?;
    if !is_one(&c1) || !is_one(&c2) {
        return None;
    }
    // Check b1 == -b2 (so delta(w - w0) ± delta(w + w0), where w0 = -b1 = b2)
    if !is_zero(&simplify(&add_e(b1.clone(), b2))) {
        return None;
    }
    let w0 = simplify(&neg_e(b1));
    let w0t = mul_e(w0, Expr::Var(t.into()));
    let pi = Expr::Var("pi".into());
    if !is_sub {
        // (scale / pi) * cos(w0 * t)
        let coeff = clean_fourier_expr(&div_e(scale, pi));
        Some(simplify(&mul_e(coeff, Expr::Call("cos".into(), Box::new(w0t)))))
    } else {
        // (i * scale / pi) * sin(w0 * t)
        let coeff = clean_fourier_expr(&div_e(mul_e(Expr::Var("i".into()), scale), pi));
        Some(simplify(&mul_e(coeff, Expr::Call("sin".into(), Box::new(w0t)))))
    }
}

/// Extract `(a_pos, abs_inner, b_const)` from an exponent `-a_pos * |abs_inner| + b_const`.
fn extract_neg_abs_exponent(expr: &Expr, var: &str) -> Option<(Expr, Expr, Expr)> {
    let e = simplify(expr);
    if !has_var(&e, var) {
        return None;
    }
    // Split additive constant term independent of var
    let mut const_terms = Vec::new();
    let mut var_terms = Vec::new();
    fn split_add(e: &Expr, sign: bool, var: &str, cs: &mut Vec<Expr>, vs: &mut Vec<Expr>) {
        match e {
            Expr::Add(a, b) => {
                split_add(a, sign, var, cs, vs);
                split_add(b, sign, var, cs, vs);
            }
            Expr::Sub(a, b) => {
                split_add(a, sign, var, cs, vs);
                split_add(b, !sign, var, cs, vs);
            }
            Expr::Neg(a) => split_add(a, !sign, var, cs, vs),
            other => {
                let signed = if sign { other.clone() } else { neg_e(other.clone()) };
                if has_var(other, var) {
                    vs.push(signed);
                } else {
                    cs.push(signed);
                }
            }
        }
    }
    split_add(&e, true, var, &mut const_terms, &mut var_terms);
    if var_terms.len() != 1 {
        return None;
    }
    let b_const = simplify(&sum_terms(const_terms));
    let (coeff, v_factors) = split_mul_const_and_var(&var_terms[0], var);
    if v_factors.len() != 1 {
        return None;
    }
    let inner = as_abs_arg(&v_factors[0])?;
    let a_pos = simplify(&neg_e(coeff));
    Some((a_pos, inner, b_const))
}

/// If `expr` is purely imaginary (`expr == i * real_expr`), extract `real_expr`.
fn extract_imaginary_coeff(expr: &Expr) -> Option<Expr> {
    let e = simplify(expr);
    if has_var(&e, "i") {
        // Check linearity in i with zero real part
        let (im_part, re_part) = extract_linear(&e, "i")?;
        if is_zero(&re_part) && !is_zero(&im_part) {
            return Some(im_part);
        }
    }
    None
}

fn abs_const_expr(expr: &Expr) -> Expr {
    if let Some(v) = eval_const_real(expr) {
        clean_f64_expr(v.abs())
    } else {
        expr.clone()
    }
}

fn reciprocal_abs_expr(expr: &Expr) -> Expr {
    let a = abs_const_expr(expr);
    simplify(&div_e(Expr::Num(1.0), a))
}

// ============================================================================
// 4. Symbolic Z-Transform & Inverse Z-Transform
// ============================================================================
// Convention (unilateral): Z{x[n]}(z) = sum_{n=0}^{∞} x[n] z^{-n}

fn z_transform_expr(expr: &Expr, n: &str, z: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Z-dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let e = simplify(expr);
    if is_zero(&e) {
        return Ok(Expr::Num(0.0));
    }

    // Linearity: Neg / Add / Sub
    match &e {
        Expr::Neg(a) => return Ok(simplify(&neg_e(z_transform_expr(a, n, z, depth + 1)?))),
        Expr::Add(a, b) => {
            let za = z_transform_expr(a, n, z, depth + 1)?;
            let zb = z_transform_expr(b, n, z, depth + 1)?;
            return Ok(simplify(&add_e(za, zb)));
        }
        Expr::Sub(a, b) => {
            let za = z_transform_expr(a, n, z, depth + 1)?;
            let zb = z_transform_expr(b, n, z, depth + 1)?;
            return Ok(simplify(&sub_e(za, zb)));
        }
        _ => {}
    }

    let z_var = Expr::Var(z.into());

    // Constant c (unit step): Z{c} = c * z / (z - 1)
    if !has_var(&e, n) {
        return Ok(simplify(&div_e(
            mul_e(e, z_var.clone()),
            sub_e(z_var, Expr::Num(1.0)),
        )));
    }

    let (const_c, factors) = split_mul_const_and_var(&e, n);
    if factors.is_empty() {
        return Ok(simplify(&div_e(
            mul_e(const_c, z_var.clone()),
            sub_e(z_var, Expr::Num(1.0)),
        )));
    }

    let core = z_transform_product(&factors, n, z, depth + 1)?;
    Ok(simplify(&mul_e(const_c, core)))
}

fn z_transform_product(factors: &[Expr], n: &str, z: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Z-dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let z_var = Expr::Var(z.into());

    // 1. Unit impulse delta(n - k): Z{g[n] * delta[n - k]} = g[k] * z^{-k} (k >= 0)
    if let Some(idx) = factors
        .iter()
        .position(|f| matches!(f, Expr::Call(name, _) if is_delta_name(name)))
    {
        let Expr::Call(_, arg) = &factors[idx] else {
            unreachable!()
        };
        let (a, b) = extract_linear(arg, n)
            .ok_or_else(|| "Birim dürtü argümanı doğrusal olmalıdır".to_string())?;
        if !is_one(&a) && !matches!(eval_const_real(&a), Some(v) if (v + 1.0).abs() < 1e-12) {
            return Err("Birim dürtü argümanı n - k biçiminde olmalıdır".into());
        }
        let k_expr = simplify(&div_e(neg_e(b), a));
        let k = extract_int(&k_expr)
            .ok_or_else(|| "Birim dürtü gecikmesi tam sayı olmalıdır".to_string())?;
        if k < 0 {
            return Ok(Expr::Num(0.0));
        }
        let rest_at_k = factors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != idx)
            .map(|(_, f)| substitute(f, n, &Expr::Num(k as f64)))
            .reduce(mul_e)
            .unwrap_or(Expr::Num(1.0));
        return if k == 0 {
            Ok(simplify(&rest_at_k))
        } else {
            Ok(simplify(&div_e(
                rest_at_k,
                pow_e(z_var, Expr::Num(k as f64)),
            )))
        };
    }

    // 2. Unit step heaviside(n - k): Z{g[n] * u[n - k]} = z^{-k} Z{g[n + k]} (k >= 0)
    if let Some(idx) = factors
        .iter()
        .position(|f| matches!(f, Expr::Call(name, _) if is_heaviside_name(name)))
    {
        let Expr::Call(_, arg) = &factors[idx] else {
            unreachable!()
        };
        let (a, b) = extract_linear(arg, n)
            .ok_or_else(|| "Birim basamak argümanı doğrusal olmalıdır".to_string())?;
        let av = eval_const_real(&a).unwrap_or(1.0);
        if av <= 0.0 {
            return Err("Birim basamak u(n - k) için n katsayısı pozitif olmalıdır".into());
        }
        let k_expr = simplify(&div_e(neg_e(b), a));
        let rest_expr = factors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != idx)
            .map(|(_, f)| f.clone())
            .reduce(mul_e)
            .unwrap_or(Expr::Num(1.0));
        if let Some(k) = extract_int(&k_expr) {
            if k <= 0 {
                return z_transform_expr(&rest_expr, n, z, depth + 1);
            }
            let shifted = substitute(&rest_expr, n, &add_e(Expr::Var(n.into()), Expr::Num(k as f64)));
            let z_shifted = z_transform_expr(&expand_for_transform(&shifted, n), n, z, depth + 1)?;
            return Ok(simplify(&div_e(
                z_shifted,
                pow_e(z_var, Expr::Num(k as f64)),
            )));
        }
        return Err("Birim basamak gecikmesi tam sayı olmalıdır".into());
    }

    // 3. Geometric factors a^{c*n + d} and e^{c*n + d}: combine into scale * base^n
    let mut base_acc = Expr::Num(1.0);
    let mut scale_acc = Expr::Num(1.0);
    let mut non_geom = Vec::new();
    for f in factors {
        if let Some(u) = as_exp_arg(f)
            && let Some((c, d)) = extract_linear(&u, n)
            && !is_zero(&c)
        {
            base_acc = simplify(&mul_e(base_acc, make_exp(c)));
            scale_acc = simplify(&mul_e(scale_acc, make_exp(d)));
            continue;
        }
        if let Expr::Pow(base, exp) = f
            && !has_var(base, n)
            && has_var(exp, n)
            && let Some((c, d)) = extract_linear(exp, n)
            && !is_zero(&c)
        {
            base_acc = simplify(&mul_e(base_acc, pow_e((**base).clone(), c)));
            scale_acc = simplify(&mul_e(scale_acc, pow_e((**base).clone(), d)));
            continue;
        }
        non_geom.push(f.clone());
    }

    // Collect polynomial powers n^k
    let mut n_pow: u32 = 0;
    let mut rest = Vec::new();
    for f in &non_geom {
        if matches!(f, Expr::Var(v) if v == n) {
            n_pow += 1;
            continue;
        }
        if let Expr::Pow(base, exp) = f
            && matches!(base.as_ref(), Expr::Var(v) if v == n)
            && let Some(k) = extract_nonneg_int(exp)
        {
            n_pow += k;
            continue;
        }
        rest.push(f.clone());
    }

    // Clean direct formulas for a^n, n*a^n, n^2*a^n, a^n*sin(w*n), a^n*cos(w*n)
    if rest.is_empty() {
        let a = base_acc;
        let core = match n_pow {
            0 => div_e(z_var.clone(), sub_e(z_var, a)),
            1 => div_e(
                mul_e(a.clone(), z_var.clone()),
                pow_e(sub_e(z_var, a), Expr::Num(2.0)),
            ),
            2 => div_e(
                mul_e(a.clone(), mul_e(z_var.clone(), add_e(z_var.clone(), a.clone()))),
                pow_e(sub_e(z_var, a), Expr::Num(3.0)),
            ),
            k => {
                // Apply (-z d/dz)^k (z / (z - a))
                let mut cur = div_e(z_var.clone(), sub_e(z_var.clone(), a));
                for _ in 0..k {
                    cur = simplify(&neg_e(mul_e(z_var.clone(), differentiate(&cur, z)?)));
                }
                cur
            }
        };
        return Ok(simplify(&mul_e(scale_acc, core)));
    }

    // Damped sinusoids: a^n * sin(w*n + phi) or a^n * cos(w*n + phi) (with optional n^k via -z d/dz)
    if rest.len() == 1
        && let Expr::Call(fname, arg) = &rest[0]
        && matches!(fname.as_str(), "sin" | "cos" | "sinh" | "cosh")
    {
        let (w_c, phi) = extract_linear(arg, n)
            .ok_or_else(|| format!("{fname} argümanı n değişkeninde doğrusal olmalıdır"))?;
        let a = base_acc;
        let mut core = match fname.as_str() {
            "sin" => {
                let den = add_e(
                    sub_e(
                        pow_e(z_var.clone(), Expr::Num(2.0)),
                        mul_e(
                            Expr::Num(2.0),
                            mul_e(
                                a.clone(),
                                mul_e(z_var.clone(), Expr::Call("cos".into(), Box::new(w_c.clone()))),
                            ),
                        ),
                    ),
                    pow_e(a.clone(), Expr::Num(2.0)),
                );
                if is_zero(&phi) {
                    div_e(
                        mul_e(a, mul_e(z_var.clone(), Expr::Call("sin".into(), Box::new(w_c)))),
                        den,
                    )
                } else {
                    // cos(phi)*Z{a^n sin(wn)} + sin(phi)*Z{a^n cos(wn)}
                    let num_sin = mul_e(
                        Expr::Call("cos".into(), Box::new(phi.clone())),
                        mul_e(a.clone(), mul_e(z_var.clone(), Expr::Call("sin".into(), Box::new(w_c.clone())))),
                    );
                    let num_cos = mul_e(
                        Expr::Call("sin".into(), Box::new(phi)),
                        mul_e(
                            z_var.clone(),
                            sub_e(z_var.clone(), mul_e(a, Expr::Call("cos".into(), Box::new(w_c)))),
                        ),
                    );
                    div_e(add_e(num_sin, num_cos), den)
                }
            }
            "cos" => {
                let den = add_e(
                    sub_e(
                        pow_e(z_var.clone(), Expr::Num(2.0)),
                        mul_e(
                            Expr::Num(2.0),
                            mul_e(
                                a.clone(),
                                mul_e(z_var.clone(), Expr::Call("cos".into(), Box::new(w_c.clone()))),
                            ),
                        ),
                    ),
                    pow_e(a.clone(), Expr::Num(2.0)),
                );
                if is_zero(&phi) {
                    div_e(
                        mul_e(
                            z_var.clone(),
                            sub_e(z_var.clone(), mul_e(a, Expr::Call("cos".into(), Box::new(w_c)))),
                        ),
                        den,
                    )
                } else {
                    let num_cos = mul_e(
                        Expr::Call("cos".into(), Box::new(phi.clone())),
                        mul_e(
                            z_var.clone(),
                            sub_e(z_var.clone(), mul_e(a.clone(), Expr::Call("cos".into(), Box::new(w_c.clone())))),
                        ),
                    );
                    let num_sin = mul_e(
                        Expr::Call("sin".into(), Box::new(phi)),
                        mul_e(a, mul_e(z_var.clone(), Expr::Call("sin".into(), Box::new(w_c)))),
                    );
                    div_e(sub_e(num_cos, num_sin), den)
                }
            }
            "sinh" | "cosh" => {
                // Expand sinh/cosh to exponentials (e^{w_c n + phi} ± e^{-(w_c n + phi)}) / 2
                let ep = make_exp((**arg).clone());
                let em = make_exp(neg_e((**arg).clone()));
                let expanded = if fname == "sinh" {
                    div_e(sub_e(ep, em), Expr::Num(2.0))
                } else {
                    div_e(add_e(ep, em), Expr::Num(2.0))
                };
                let full = mul_e(pow_e(a, Expr::Var(n.into())), expanded);
                z_transform_expr(&expand_for_transform(&full, n), n, z, depth + 1)?
            }
            _ => unreachable!(),
        };
        for _ in 0..n_pow {
            core = simplify(&neg_e(mul_e(z_var.clone(), differentiate(&core, z)?)));
        }
        return Ok(simplify(&mul_e(scale_acc, core)));
    }

    // General scaling + differentiation
    if !is_one(&base_acc) || n_pow > 0 {
        let h_expr = rest.into_iter().reduce(mul_e).unwrap_or(Expr::Num(1.0));
        let mut hz = z_transform_expr(&h_expr, n, z, depth + 1)?;
        if !is_one(&base_acc) {
            hz = substitute(&hz, z, &div_e(z_var.clone(), base_acc));
        }
        for _ in 0..n_pow {
            hz = simplify(&neg_e(mul_e(z_var.clone(), differentiate(&hz, z)?)));
        }
        return Ok(simplify(&mul_e(scale_acc, hz)));
    }

    Err("Bu ifadenin sembolik Z-dönüşümü desteklenmiyor".into())
}

// ============================================================================
// 4b. Symbolic Inverse Z-Transform (via partial fractions on X(z) / z)
// ============================================================================

fn inverse_z_expr(expr: &Expr, z: &str, n: &str, depth: usize) -> Result<Expr, String> {
    if depth > MAX_TRANSFORM_DEPTH {
        return Err("Ters Z-dönüşümü özyineleme derinliği sınırı aşıldı".into());
    }
    let e = simplify(expr);
    if is_zero(&e) {
        return Ok(Expr::Num(0.0));
    }

    // Constant c: Z^{-1}{c} = c * delta(n)
    if !has_var(&e, z) {
        return Ok(simplify(&mul_e(
            e,
            Expr::Call("delta".into(), Box::new(Expr::Var(n.into()))),
        )));
    }

    // Linearity: Neg / Add / Sub
    match &e {
        Expr::Neg(a) => return Ok(simplify(&neg_e(inverse_z_expr(a, z, n, depth + 1)?))),
        Expr::Add(a, b) => {
            if let (Ok(ia), Ok(ib)) = (
                inverse_z_expr(a, z, n, depth + 1),
                inverse_z_expr(b, z, n, depth + 1),
            ) {
                return Ok(simplify(&add_e(ia, ib)));
            }
            if let Some(combined) = combine_rational_sum(&e, z) {
                return inverse_z_rational(&combined, z, n);
            }
            let ia = inverse_z_expr(a, z, n, depth + 1)?;
            let ib = inverse_z_expr(b, z, n, depth + 1)?;
            return Ok(simplify(&add_e(ia, ib)));
        }
        Expr::Sub(a, b) => {
            if let (Ok(ia), Ok(ib)) = (
                inverse_z_expr(a, z, n, depth + 1),
                inverse_z_expr(b, z, n, depth + 1),
            ) {
                return Ok(simplify(&sub_e(ia, ib)));
            }
            if let Some(combined) = combine_rational_sum(&e, z) {
                return inverse_z_rational(&combined, z, n);
            }
            let ia = inverse_z_expr(a, z, n, depth + 1)?;
            let ib = inverse_z_expr(b, z, n, depth + 1)?;
            return Ok(simplify(&sub_e(ia, ib)));
        }
        _ => {}
    }

    // Constant scalar factor
    if let Expr::Mul(a, b) = &e {
        if !has_var(a, z) {
            return Ok(simplify(&mul_e(
                (**a).clone(),
                inverse_z_expr(b, z, n, depth + 1)?,
            )));
        }
        if !has_var(b, z) {
            return Ok(simplify(&mul_e(
                (**b).clone(),
                inverse_z_expr(a, z, n, depth + 1)?,
            )));
        }
    }
    if let Expr::Div(a, b) = &e
        && !has_var(b, z)
    {
        return Ok(simplify(&div_e(
            inverse_z_expr(a, z, n, depth + 1)?,
            (**b).clone(),
        )));
    }

    // Simple negative power z^{-k} -> delta(n - k)
    if let Expr::Pow(base, exp) = &e
        && matches!(base.as_ref(), Expr::Var(v) if v == z)
        && let Some(k) = extract_int(exp)
    {
        if k > 0 {
            return Err("Nedensel ters Z-dönüşümü pozitif z kuvvetleri için desteklenmiyor".into());
        }
        let d = -k;
        return Ok(Expr::Call(
            "delta".into(),
            Box::new(sub_e(Expr::Var(n.into()), Expr::Num(d as f64))),
        ));
    }

    inverse_z_rational(&e, z, n)
}

fn inverse_z_rational(expr: &Expr, z: &str, n: &str) -> Result<Expr, String> {
    let (num_e, den_e) = split_rational_expr(expr, z);
    let z_var = Expr::Var(z.into());

    // Form G(z) = X(z) / z = num_e / (z * den_e)
    // 1. Exact UniPoly over Q[z]
    if let (Some(p), Some(q)) = (UniPoly::from_expr(&num_e, z), UniPoly::from_expr(&den_e, z)) {
        if q.is_zero() {
            return Err("Sıfıra bölme hatası".into());
        }
        return inverse_z_unipoly(&p, &q, n);
    }

    // 2. FloatPoly over R[z] (handles e.g. z^2 - 2*cos(1)*z + 1)
    if let (Some(fp), Some(fq)) = (
        FloatPoly::from_expr(&num_e, z),
        FloatPoly::from_expr(&den_e, z),
    ) {
        if fq.is_zero() {
            return Err("Sıfıra bölme hatası".into());
        }
        return inverse_z_float_poly(&fp, &fq, n);
    }

    // 3. Symbolic-parameter rational forms in z
    let _ = z_var;
    if let Some(res) = try_inverse_z_symbolic(&num_e, &den_e, z, n)? {
        return Ok(res);
    }

    Err("Bu ifadenin sembolik ters Z-dönüşümü desteklenmiyor".into())
}

fn inverse_z_unipoly(p: &UniPoly, q: &UniPoly, n: &str) -> Result<Expr, String> {
    let g = p.gcd(q).ok_or("Polinom EBOB hatası")?;
    let (p, q) = if g.degree() > 0 {
        (
            p.div_rem(&g).ok_or("Polinom bölme hatası")?.0,
            q.div_rem(&g).ok_or("Polinom bölme hatası")?.0,
        )
    } else {
        (p.clone(), q.clone())
    };

    if p.degree() > q.degree() {
        return Err(
            "Nedensel ters Z-dönüşümü için pay derecesi payda derecesini aşmamalıdır".into(),
        );
    }
    if p.is_zero() {
        return Ok(Expr::Num(0.0));
    }

    // G(z) = P(z) / (z * Q(z)) is strictly proper since deg(P) <= deg(Q) < deg(z*Q)
    let z_poly = UniPoly::var();
    let zq = z_poly.mul(&q).ok_or("Polinom çarpım taşması")?;
    let g2 = p.gcd(&zq).ok_or("Polinom EBOB hatası")?;
    let (gp, gq) = if g2.degree() > 0 {
        (
            p.div_rem(&g2).ok_or("Polinom bölme hatası")?.0,
            zq.div_rem(&g2).ok_or("Polinom bölme hatası")?.0,
        )
    } else {
        (p.clone(), zq)
    };

    if gq.degree() == 0 {
        let c = (gp.coeffs.first().copied().unwrap_or(Rational::from_int(0)) / gq.leading_coeff())
            .ok_or("Sıfıra bölme hatası")?;
        return Ok(simplify(&mul_e(
            rational_to_expr(c),
            Expr::Call("delta".into(), Box::new(Expr::Var(n.into()))),
        )));
    }

    if let Some(pf_terms) = partial_fraction_terms_over_q(&gp, &gq) {
        let mut terms = Vec::new();
        let mut ok = true;
        for (base_f, k, num_r) in &pf_terms {
            if let Some(inv_n) = invert_z_pf_term_exact(base_f, *k, num_r, n) {
                terms.push(inv_n);
            } else if let Some(dp) = base_f.pow(*k) {
                // Delegate this factor `z * num_r / base_f^k` to FloatPoly residue solver
                let z_num = UniPoly::var().mul(num_r).ok_or("Polinom çarpım taşması")?;
                let fp = FloatPoly::from_unipoly(&z_num);
                let fq = FloatPoly::from_unipoly(&dp);
                terms.push(inverse_z_float_poly(&fp, &fq, n)?);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            return Ok(simplify(&sum_terms(terms)));
        }
    }

    let fp = FloatPoly::from_unipoly(&p);
    let fq = FloatPoly::from_unipoly(&q);
    inverse_z_float_poly(&fp, &fq, n)
}

fn invert_z_pf_term_exact(base_f: &UniPoly, k: u32, num_r: &UniPoly, n: &str) -> Option<Expr> {
    let n_var = Expr::Var(n.into());
    if base_f.degree() == 1 {
        // Term in G(z) = c / (z - p)^k => term in X(z) = c * z / (z - p)^k
        let p = -base_f.coeffs[0];
        let c = num_r.coeffs.first().copied().unwrap_or(Rational::from_int(0));
        if c.is_zero() {
            return Some(Expr::Num(0.0));
        }
        if p.is_zero() {
            // c * z / z^k = c * z^{-(k-1)} -> c * delta(n - (k - 1))
            let arg = if k == 1 {
                n_var
            } else {
                sub_e(n_var, Expr::Num((k - 1) as f64))
            };
            return Some(simplify(&mul_e(
                rational_to_expr(c),
                Expr::Call("delta".into(), Box::new(arg)),
            )));
        }
        // Nonzero real pole p: c * (prod_{j=0}^{k-2} (n - j) / ((k-1)! * p^{k-1})) * p^n
        let mut falling = Expr::Num(1.0);
        for j in 0..(k - 1) {
            let fac = if j == 0 {
                n_var.clone()
            } else {
                sub_e(n_var.clone(), Expr::Num(j as f64))
            };
            falling = mul_e(falling, fac);
        }
        let fact = Rational::from_int(factorial_u64(k - 1) as i128);
        let mut p_pow = Rational::from_int(1);
        for _ in 0..(k - 1) {
            p_pow = (p_pow * p)?;
        }
        let coeff = (c / (fact * p_pow)?)?;
        let pn = if p == Rational::from_int(1) {
            Expr::Num(1.0)
        } else {
            pow_e(rational_to_expr(p), n_var)
        };
        return Some(simplify(&mul_e(rational_to_expr(coeff), mul_e(falling, pn))));
    }

    if base_f.degree() == 2 && k == 1 {
        // Term in X(z): z * (A*z + B) / (z^2 + alpha*z + beta), beta > 0, alpha^2 - 4*beta < 0
        let alpha = base_f.coeffs[1].to_f64();
        let beta = base_f.coeffs[0].to_f64();
        let disc = alpha * alpha - 4.0 * beta;
        if beta > 0.0 && disc < -1e-12 {
            let a_c = num_r.coeffs.get(1).copied().unwrap_or(Rational::from_int(0)).to_f64();
            let b_c = num_r.coeffs.first().copied().unwrap_or(Rational::from_int(0)).to_f64();
            let r = beta.sqrt();
            let cos_t = (-alpha / (2.0 * r)).clamp(-1.0, 1.0);
            let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
            let theta = cos_t.acos();
            let c_cos = a_c;
            let c_sin = (b_c - 0.5 * a_c * alpha) / (r * sin_t);
            let theta_e = clean_angle_expr(theta);
            let tn = mul_e(theta_e, n_var.clone());
            let mut inner = Expr::Num(0.0);
            if c_cos.abs() > 1e-11 {
                inner = add_e(
                    inner,
                    mul_e(clean_f64_expr(c_cos), Expr::Call("cos".into(), Box::new(tn.clone()))),
                );
            }
            if c_sin.abs() > 1e-11 {
                inner = add_e(
                    inner,
                    mul_e(clean_f64_expr(c_sin), Expr::Call("sin".into(), Box::new(tn))),
                );
            }
            let r_pow = if (r - 1.0).abs() < 1e-11 {
                Expr::Num(1.0)
            } else {
                let r_expr = exact_rat_sqrt_expr(base_f.coeffs[0]).unwrap_or_else(|| clean_f64_expr(r));
                pow_e(r_expr, n_var)
            };
            return Some(simplify(&mul_e(r_pow, inner)));
        }
    }
    None
}

fn inverse_z_float_poly(p: &FloatPoly, q: &FloatPoly, n: &str) -> Result<Expr, String> {
    if p.degree() > q.degree() {
        return Err(
            "Nedensel ters Z-dönüşümü için pay derecesi payda derecesini aşmamalıdır".into(),
        );
    }
    if p.is_zero() {
        return Ok(Expr::Num(0.0));
    }

    // Build G(z) = P(z) / (z * Q(z))
    let z_poly = FloatPoly::from_coeffs(vec![0.0, 1.0]);
    let mut g_num = p.clone();
    let mut g_den = z_poly.mul(q);
    // Cancel trivial common factors of z if both have c0 == 0
    while g_num.coeffs.first().is_some_and(|c| c.abs() < 1e-13)
        && g_den.coeffs.first().is_some_and(|c| c.abs() < 1e-13)
        && g_den.degree() >= 1
    {
        g_num.coeffs.remove(0);
        g_den.coeffs.remove(0);
    }

    let n_var = Expr::Var(n.into());
    if g_den.degree() == 0 {
        let c = g_num.coeffs.first().copied().unwrap_or(0.0) / g_den.leading_coeff();
        return Ok(simplify(&mul_e(
            clean_f64_expr(c),
            Expr::Call("delta".into(), Box::new(n_var)),
        )));
    }

    let roots = polynomial_roots_complex(&g_den.coeffs);
    if roots.len() != g_den.degree() {
        return Err("Z-dönüşümü payda kökleri bulunamadı".into());
    }
    let poles = cluster_poles(&roots);
    let lc = g_den.leading_coeff();
    let mut terms = Vec::new();

    for (idx, &(pole, _mult)) in poles.iter().enumerate() {
        if pole.im < -1e-6 {
            continue;
        }
        let cs = laurent_principal_part(&g_num, &poles, idx, lc)
            .ok_or_else(|| "Z-dönüşümü kutup artıkları hesaplanamadı".to_string())?;

        if pole.abs() < 1e-9 {
            // Pole at z = 0: c_r * delta(n - (r - 1))
            for (r_idx, &cr) in cs.iter().enumerate() {
                if cr.re.abs() < 1e-11 {
                    continue;
                }
                let arg = if r_idx == 0 {
                    n_var.clone()
                } else {
                    sub_e(n_var.clone(), Expr::Num(r_idx as f64))
                };
                terms.push(mul_e(
                    clean_f64_expr(cr.re),
                    Expr::Call("delta".into(), Box::new(arg)),
                ));
            }
        } else if pole.im.abs() <= 1e-6 {
            // Nonzero real pole p
            let p_re = pole.re;
            let p_pow_n = if (p_re - 1.0).abs() < 1e-11 {
                Expr::Num(1.0)
            } else {
                pow_e(clean_f64_expr(p_re), n_var.clone())
            };
            for (r_idx, &cr) in cs.iter().enumerate() {
                let r = r_idx + 1;
                let coeff = cr.re / (factorial_u64((r - 1) as u32) * p_re.powi((r - 1) as i32));
                if coeff.abs() < 1e-11 {
                    continue;
                }
                let falling = falling_factorial_expr(&n_var, r - 1);
                terms.push(mul_e(
                    clean_f64_expr(coeff),
                    mul_e(falling, p_pow_n.clone()),
                ));
            }
        } else {
            // Complex conjugate pair p = rho * e^{i * theta}
            let rho = pole.abs();
            let theta = pole.arg();
            let r_pow_n = if (rho - 1.0).abs() < 1e-11 {
                Expr::Num(1.0)
            } else {
                pow_e(clean_f64_expr(rho), n_var.clone())
            };
            let tn = mul_e(clean_angle_expr(theta), n_var.clone());
            let mut p_pow = Complex::ONE;
            for (r_idx, &cr) in cs.iter().enumerate() {
                let r = r_idx + 1;
                let dr = cr / p_pow;
                let inv_fact = 1.0 / factorial_u64((r - 1) as u32);
                let cos_c = 2.0 * dr.re * inv_fact;
                let sin_c = -2.0 * dr.im * inv_fact;
                let mut inner = Expr::Num(0.0);
                if cos_c.abs() > 1e-11 {
                    inner = add_e(
                        inner,
                        mul_e(clean_f64_expr(cos_c), Expr::Call("cos".into(), Box::new(tn.clone()))),
                    );
                }
                if sin_c.abs() > 1e-11 {
                    inner = add_e(
                        inner,
                        mul_e(clean_f64_expr(sin_c), Expr::Call("sin".into(), Box::new(tn.clone()))),
                    );
                }
                if !is_zero(&inner) {
                    let falling = falling_factorial_expr(&n_var, r - 1);
                    terms.push(mul_e(r_pow_n.clone(), mul_e(falling, inner)));
                }
                p_pow = p_pow * pole;
            }
        }
    }

    Ok(simplify(&sum_terms(terms)))
}

fn falling_factorial_expr(n_var: &Expr, k: usize) -> Expr {
    let mut acc = Expr::Num(1.0);
    for j in 0..k {
        let fac = if j == 0 {
            n_var.clone()
        } else {
            sub_e(n_var.clone(), Expr::Num(j as f64))
        };
        acc = mul_e(acc, fac);
    }
    acc
}

/// Symbolic-parameter inverse Z-transform for standard forms with free parameters (`a`, `w`, ...).
fn try_inverse_z_symbolic(num: &Expr, den: &Expr, z: &str, n: &str) -> Result<Option<Expr>, String> {
    let n_var = Expr::Var(n.into());
    let mut num = simplify(num);
    let den = simplify(den);

    let (den_base, den_pow) = match &den {
        Expr::Pow(b, e) => match extract_nonneg_int(e) {
            Some(k) if k >= 1 => ((**b).clone(), k),
            _ => (den.clone(), 1),
        },
        _ => {
            if let Some((lc, root, deg)) = detect_symbolic_perfect_power(&den, z) {
                num = simplify(&div_e(num, lc));
                (sub_e(Expr::Var(z.into()), root), deg)
            } else {
                (den.clone(), 1)
            }
        }
    };

    // Case 1: (A*z + B) / (p*z + q)^k
    if let Some((p, q)) = extract_linear(&den_base, z)
        && !is_zero(&p)
    {
        let pole = simplify(&div_e(neg_e(q), p.clone()));
        if let Some((na, nb)) = extract_linear(&num, z) {
            // Case 1a: k == 1 -> (na*z + nb) / (p*(z - pole))
            if den_pow == 1 {
                // If nb == 0: (na / p) * pole^n
                let a_term = simplify(&div_e(na, p.clone()));
                let b_term = simplify(&div_e(nb, p));
                let pn = if is_one(&pole) {
                    Expr::Num(1.0)
                } else {
                    pow_e(pole.clone(), n_var.clone())
                };
                if is_zero(&b_term) {
                    return Ok(Some(simplify(&mul_e(a_term, pn))));
                }
                // b_term / (z - pole) = (b_term / pole) * (z / (z - pole) - 1)
                // -> (b_term / pole) * (pole^n - delta(n))
                let combined_coeff = simplify(&add_e(a_term, div_e(b_term.clone(), pole.clone())));
                let delta_coeff = simplify(&neg_e(div_e(b_term, pole)));
                let res = add_e(
                    mul_e(combined_coeff, pn),
                    mul_e(delta_coeff, Expr::Call("delta".into(), Box::new(n_var))),
                );
                return Ok(Some(simplify(&res)));
            }
            // Case 1b: k == 2 and nb == 0 -> na*z / (p^2 * (z - pole)^2) = (na / (p^2 * pole)) * n * pole^n
            if den_pow == 2 && is_zero(&nb) {
                let coeff = simplify(&div_e(
                    na,
                    mul_e(pow_e(p, Expr::Num(2.0)), pole.clone()),
                ));
                let pn = if is_one(&pole) {
                    Expr::Num(1.0)
                } else {
                    pow_e(pole, n_var.clone())
                };
                return Ok(Some(simplify(&mul_e(coeff, mul_e(n_var, pn)))));
            }
        }
    }

    // Case 2: Quadratic denominator z^2 - 2*r*cos(w)*z + r^2 (sin/cos(w*n) and r^n sin/cos(w*n))
    if den_pow == 1
        && let Some((a2, a1, a0)) = extract_quadratic(&den_base, z)
        && !is_zero(&a2)
        && let Some((n2, n1, n0)) = extract_quadratic(&num, z)
        && is_zero(&n0)
    {
        // Normalize denominator to monic: z^2 + alpha*z + beta
        let alpha = simplify(&div_e(a1, a2.clone()));
        let beta = simplify(&div_e(a0, a2.clone()));
        let num_z = simplify(&div_e(n2, a2.clone())); // coeff of z^2 in X(z) = coeff of z in G(z)
        let num_c = simplify(&div_e(n1, a2)); // coeff of z in X(z) = const in G(z)

        // Try to recognize alpha = -2 * r * cos(w) and beta = r^2
        if let Some((r_expr, w_expr)) = match_z_quad_polar(&alpha, &beta) {
            // X(z) = z*(num_z*z + num_c) / (z^2 - 2*r*cos(w)*z + r^2)
            // cos coeff = num_z, sin coeff = (num_c + num_z*r*cos(w)) / (r*sin(w))
            let cos_w = Expr::Call("cos".into(), Box::new(w_expr.clone()));
            let sin_w = Expr::Call("sin".into(), Box::new(w_expr.clone()));
            let sin_num = simplify(&expand(&add_e(
                num_c,
                mul_e(num_z.clone(), mul_e(r_expr.clone(), cos_w)),
            )));
            let sin_den = simplify(&mul_e(r_expr.clone(), sin_w));
            let c_sin = if is_zero(&simplify(&expand(&sub_e(sin_num.clone(), sin_den.clone())))) {
                Expr::Num(1.0)
            } else if is_zero(&simplify(&expand(&add_e(sin_num.clone(), sin_den.clone())))) {
                Expr::Num(-1.0)
            } else {
                simplify_algebraic(&div_e(sin_num, sin_den))
            };
            let wn = mul_e(w_expr, n_var.clone());
            let mut inner = Expr::Num(0.0);
            if !is_zero(&num_z) {
                inner = add_e(inner, mul_e(num_z, Expr::Call("cos".into(), Box::new(wn.clone()))));
            }
            if !is_zero(&c_sin) {
                inner = add_e(inner, mul_e(c_sin, Expr::Call("sin".into(), Box::new(wn))));
            }
            let r_pow = if is_one(&r_expr) {
                Expr::Num(1.0)
            } else {
                pow_e(r_expr, n_var)
            };
            return Ok(Some(simplify(&mul_e(r_pow, inner))));
        }
    }

    Ok(None)
}

/// Match `alpha == -2 * r * cos(w)` and `beta == r^2`, returning `(r, w)`.
fn match_z_quad_polar(alpha: &Expr, beta: &Expr) -> Option<(Expr, Expr)> {
    let r = symbolic_sqrt_positive(beta).ok()?;
    // Search for a `cos(w)` call inside `alpha`
    fn find_cos_arg(e: &Expr) -> Option<Expr> {
        match e {
            Expr::Call(name, arg) if name == "cos" => Some((**arg).clone()),
            Expr::Neg(a) => find_cos_arg(a),
            Expr::Mul(a, b) | Expr::Div(a, b) => find_cos_arg(a).or_else(|| find_cos_arg(b)),
            _ => None,
        }
    }
    let w = find_cos_arg(alpha)?;
    let expected = simplify(&neg_e(mul_e(
        Expr::Num(2.0),
        mul_e(r.clone(), Expr::Call("cos".into(), Box::new(w.clone()))),
    )));
    if is_zero(&simplify(&expand(&sub_e(alpha.clone(), expected)))) {
        Some((r, w))
    } else {
        None
    }
}
