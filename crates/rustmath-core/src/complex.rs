//! Complex number arithmetic, elementary & special functions on principal branches,
//! symbolic expression evaluation over `ℂ`, and complex polynomial root finding.
//!
//! # Branch-Cut Conventions (C99 Annex G / NumPy / Mathematica)
//!
//! All multi-valued functions follow the principal branch conventions of ISO C99 Annex G,
//! NumPy, and Python's `cmath`, with `+0.0` approaching horizontal cuts from the upper half-plane
//! and vertical cuts from the right half-plane:
//!
//! | Function | Branch cut(s) | Principal range / continuity |
//! |----------|---------------|------------------------------|
//! | `ln(z)`, `log2(z)`, `log10(z)` | `(-∞, 0]` | `Im(ln z) ∈ (-π, π]`; `ln(-1 + 0i) = iπ` |
//! | `sqrt(z)` | `(-∞, 0]` | `Re(sqrt z) >= 0`; `sqrt(-1 + 0i) = i` |
//! | `cbrt(z)` | `(-∞, 0]` | `arg(cbrt z) ∈ (-π/3, π/3]`; `cbrt(-8 + 0i) = 1 + i√3` |
//! | `arcsin(z)` | `(-∞, -1]` and `[1, +∞)` | `Re ∈ [-π/2, π/2]`; `asin(2 + 0i) = π/2 + i·acosh(2)` |
//! | `arccos(z)` | `(-∞, -1]` and `[1, +∞)` | `Re ∈ [0, π]`; `acos(2 + 0i) = -i·acosh(2)` |
//! | `arctan(z)` | `(-i∞, -i]` and `[i, +i∞)` | `Re ∈ [-π/2, π/2]`; `atan(2i) = π/2 + i·atanh(1/2)` |
//! | `asinh(z)` | `(-i∞, -i]` and `[i, +i∞)` | `Im ∈ [-π/2, π/2]`; `asinh(2i) = acosh(2) + iπ/2` |
//! | `acosh(z)` | `(-∞, 1]` | `Re >= 0, Im ∈ (-π, π]`; `acosh(-2 + 0i) = acosh(2) + iπ` |
//! | `atanh(z)` | `(-∞, -1]` and `[1, +∞)` | `Im ∈ [-π/2, π/2]`; `atanh(2 + 0i) = atanh(1/2) + iπ/2` |
//! | `lgamma(z)` | `(-∞, 0]` | Analytic on `ℂ \ (-∞, 0]`, real on `(0, ∞)`, continuous branch |
//! | `lambertw(k, z)` | `(-∞, -1/e]` (`k=0`), `(-∞, 0]` (`k≠0`) | Solves `w·e^w = z` on branch `k ∈ ℤ` |

use std::collections::HashMap;
use std::f64::consts::{E, FRAC_PI_2, LN_10, LN_2, PI};
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::cas::{CmpOp, Condition, Expr};

/// Complex number `re + im * i`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl From<f64> for Complex {
    fn from(re: f64) -> Self {
        Self::from_real(re)
    }
}

impl Complex {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };
    pub const ONE: Self = Self { re: 1.0, im: 0.0 };
    pub const I: Self = Self { re: 0.0, im: 1.0 };

    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn from_real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }

    pub fn from_polar(r: f64, theta: f64) -> Self {
        Self {
            re: r * theta.cos(),
            im: r * theta.sin(),
        }
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn arg(self) -> f64 {
        let im = if self.im == 0.0 { 0.0 } else { self.im };
        im.atan2(self.re)
    }

    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }

    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }

    pub fn is_real(self) -> bool {
        self.im.abs() < 1e-10
    }

    /// Drop a part that is only a rounding residue of the other one.
    pub fn cleaned(self) -> Self {
        let residue = 1e-12 * self.abs().min(1.0);
        Self {
            re: if self.re.abs() < residue { 0.0 } else { self.re },
            im: if self.im.abs() < residue { 0.0 } else { self.im },
        }
    }

    /// Complex signum `z / |z|` for `z != 0`, and `0` for `z == 0`.
    pub fn sign(self) -> Self {
        let r = self.abs();
        if r == 0.0 {
            Self::ZERO
        } else {
            Self::new(self.re / r, self.im / r)
        }
    }

    pub fn exp(self) -> Self {
        let r = self.re.exp();
        Self::new(r * self.im.cos(), r * self.im.sin())
    }

    /// Principal natural logarithm `ln(z) = ln|z| + i·arg(z)`, branch cut on `(-∞, 0]`.
    pub fn ln(self) -> Self {
        let ax = self.re.abs();
        let ay = self.im.abs();
        // Overflow-safe ln|z| even for |z| > 1e154
        let re = if ax.max(ay) > 1e150 || ax.max(ay) < 1e-150 {
            let m = ax.max(ay);
            if m == 0.0 {
                f64::NEG_INFINITY
            } else {
                let s = ax.min(ay) / m;
                m.ln() + 0.5 * (s * s).ln_1p()
            }
        } else {
            self.abs().ln()
        };
        Self::new(re, self.arg())
    }

    /// Principal base-2 logarithm `log2(z) = ln(z) / ln(2)`.
    pub fn log2(self) -> Self {
        let l = self.ln();
        Self::new(l.re / LN_2, l.im / LN_2)
    }

    /// Principal base-10 logarithm `log10(z) = ln(z) / ln(10)`.
    pub fn log10(self) -> Self {
        let l = self.ln();
        Self::new(l.re / LN_10, l.im / LN_10)
    }

    /// Principal square root with branch cut on `(-∞, 0]`, cancellation-free and overflow-safe.
    pub fn sqrt(self) -> Self {
        if self.re == 0.0 && self.im == 0.0 {
            return Self::ZERO;
        }
        let ax = self.re.abs();
        let ay = self.im.abs();
        // Scale down/up to avoid hypot/sum overflow or underflow
        let (scale, inv_scale) = if ax.max(ay) > 1e150 {
            (0.25, 2.0)
        } else if ax.max(ay) < 1e-150 {
            (1e150, 1e-75)
        } else {
            (1.0, 1.0)
        };
        let sx = self.re * scale;
        let sy = self.im * scale;
        let r = sx.hypot(sy);
        if sx >= 0.0 {
            let u = ((r + sx) * 0.5).sqrt();
            let v = if u == 0.0 || self.im == 0.0 { 0.0 } else { sy / (2.0 * u) };
            Self::new(u * inv_scale, v * inv_scale)
        } else {
            let v = ((r - sx) * 0.5).sqrt();
            let u = if v == 0.0 || self.im == 0.0 { 0.0 } else { sy.abs() / (2.0 * v) };
            let signed_v = if self.im < 0.0 { -v } else { v };
            Self::new(u * inv_scale, signed_v * inv_scale)
        }
    }

    /// Principal cube root `|z|^(1/3) · exp(i · arg(z) / 3)`, branch cut on `(-∞, 0]`.
    pub fn cbrt(self) -> Self {
        if self.re == 0.0 && self.im == 0.0 {
            return Self::ZERO;
        }
        let r = self.abs().cbrt();
        let theta = self.arg() / 3.0;
        Self::from_polar(r, theta)
    }

    pub fn powc(self, exp: Self) -> Self {
        if self.re == 0.0 && self.im == 0.0 {
            if exp.re == 0.0 && exp.im == 0.0 {
                return Self::ONE;
            }
            if exp.re > 0.0 && exp.im == 0.0 {
                return Self::ZERO;
            }
            return Self::new(f64::NAN, f64::NAN);
        }
        (self.ln() * exp).exp()
    }

    pub fn sin(self) -> Self {
        Self::new(
            self.re.sin() * self.im.cosh(),
            self.re.cos() * self.im.sinh(),
        )
    }

    pub fn cos(self) -> Self {
        Self::new(
            self.re.cos() * self.im.cosh(),
            -self.re.sin() * self.im.sinh(),
        )
    }

    /// Complex tangent `tan(z) = sin(z) / cos(z)`, overflow-safe for large `|Im(z)|`.
    pub fn tan(self) -> Self {
        if self.im == 0.0 {
            return Self::from_real(self.re.tan());
        }
        if self.im > 20.0 {
            return Self::I;
        }
        if self.im < -20.0 {
            return -Self::I;
        }
        let two_x = 2.0 * self.re;
        let two_y = 2.0 * self.im;
        let denom = two_x.cos() + two_y.cosh();
        Self::new(two_x.sin() / denom, two_y.sinh() / denom)
    }

    /// Complex cotangent `cot(z) = cos(z) / sin(z)`, overflow-safe for large `|Im(z)|`.
    pub fn cot(self) -> Self {
        if self.im > 20.0 {
            return -Self::I;
        }
        if self.im < -20.0 {
            return Self::I;
        }
        self.cos() / self.sin()
    }

    /// Complex secant `sec(z) = 1 / cos(z)`.
    pub fn sec(self) -> Self {
        if self.im.abs() > 710.0 {
            return Self::ZERO;
        }
        Self::ONE / self.cos()
    }

    /// Complex cosecant `csc(z) = 1 / sin(z)`.
    pub fn csc(self) -> Self {
        if self.im.abs() > 710.0 {
            return Self::ZERO;
        }
        Self::ONE / self.sin()
    }

    pub fn sinh(self) -> Self {
        Self::new(
            self.re.sinh() * self.im.cos(),
            self.re.cosh() * self.im.sin(),
        )
    }

    pub fn cosh(self) -> Self {
        Self::new(
            self.re.cosh() * self.im.cos(),
            self.re.sinh() * self.im.sin(),
        )
    }

    /// Complex hyperbolic tangent `tanh(z) = sinh(z) / cosh(z)`, overflow-safe for large `|Re(z)|`.
    pub fn tanh(self) -> Self {
        if self.im == 0.0 {
            return Self::from_real(self.re.tanh());
        }
        if self.re > 20.0 {
            return Self::ONE;
        }
        if self.re < -20.0 {
            return -Self::ONE;
        }
        let two_x = 2.0 * self.re;
        let two_y = 2.0 * self.im;
        let denom = two_x.cosh() + two_y.cos();
        Self::new(two_x.sinh() / denom, two_y.sin() / denom)
    }

    /// Complex hyperbolic cotangent `coth(z) = cosh(z) / sinh(z)`, overflow-safe for large `|Re(z)|`.
    pub fn coth(self) -> Self {
        if self.re > 20.0 {
            return Self::ONE;
        }
        if self.re < -20.0 {
            return -Self::ONE;
        }
        self.cosh() / self.sinh()
    }

    /// Complex hyperbolic secant `sech(z) = 1 / cosh(z)`.
    pub fn sech(self) -> Self {
        if self.re.abs() > 710.0 {
            return Self::ZERO;
        }
        Self::ONE / self.cosh()
    }

    /// Complex hyperbolic cosecant `csch(z) = 1 / sinh(z)`.
    pub fn csch(self) -> Self {
        if self.re.abs() > 710.0 {
            return Self::ZERO;
        }
        Self::ONE / self.sinh()
    }

    /// Principal `arcsin(z)` via the Hull–Fairgrieve–Tang (1997) algorithm.
    ///
    /// Branch cuts: `(-∞, -1]` and `[1, +∞)` (C99 / NumPy convention: `asin(2 + 0i) = π/2 + i·acosh(2)`).
    pub fn asin(self) -> Self {
        let x = if self.re == 0.0 { 0.0 } else { self.re };
        let y = if self.im == 0.0 { 0.0 } else { self.im };
        let (re, im) = hull_asin_q1(x.abs(), y.abs());
        Self::new(
            if x == 0.0 { 0.0 } else { re.copysign(x) },
            if im == 0.0 { 0.0 } else { im.copysign(y) },
        )
    }

    /// Principal `arccos(z)` via the Hull–Fairgrieve–Tang (1997) algorithm.
    ///
    /// Branch cuts: `(-∞, -1]` and `[1, +∞)` (C99 / NumPy convention: `acos(2 + 0i) = -i·acosh(2)`).
    pub fn acos(self) -> Self {
        let x = if self.re == 0.0 { 0.0 } else { self.re };
        let y = if self.im == 0.0 { 0.0 } else { self.im };
        let (re_q1, im_q1) = hull_acos_q1(x.abs(), y.abs());
        let re = if x < 0.0 { PI - re_q1 } else { re_q1 };
        let im = if im_q1 == 0.0 { 0.0 } else { -im_q1.copysign(y) };
        Self::new(re, im)
    }

    /// Principal `arctan(z) = -i · atanh(i · z)` via Kahan's stable formula.
    ///
    /// Branch cuts: `(-i∞, -i]` and `[i, +i∞)`. Poles at `z = ±i`.
    pub fn atan(self) -> Self {
        let x = if self.re == 0.0 { 0.0 } else { self.re };
        let y = if self.im == 0.0 { 0.0 } else { self.im };
        let (re_t, im_t) = kahan_atanh_components(-y, x);
        Self::new(im_t, if re_t == 0.0 { 0.0 } else { -re_t })
    }

    /// Principal `arccot(z) = atan(1 / z)` with `arccot(0) = π/2`.
    ///
    /// Branch cut: `[-i, i]`. Poles at `z = ±i`.
    pub fn acot(self) -> Self {
        if self.re == 0.0 && self.im == 0.0 {
            return Self::from_real(FRAC_PI_2);
        }
        (Self::ONE / self).atan()
    }

    /// Principal `arcsec(z) = acos(1 / z)`. Pole at `z = 0`.
    pub fn asec(self) -> Self {
        (Self::ONE / self).acos()
    }

    /// Principal `arccsc(z) = asin(1 / z)`. Pole at `z = 0`.
    pub fn acsc(self) -> Self {
        (Self::ONE / self).asin()
    }

    /// Principal `asinh(z)` via Hull–Fairgrieve–Tang (1997) (stable for large `|z|` and near cuts).
    ///
    /// Branch cuts: `(-i∞, -i]` and `[i, +i∞)`.
    pub fn asinh(self) -> Self {
        let x = if self.re == 0.0 { 0.0 } else { self.re };
        let y = if self.im == 0.0 { 0.0 } else { self.im };
        let (im_q1, re_q1) = hull_asin_q1(y.abs(), x.abs());
        Self::new(
            if re_q1 == 0.0 { 0.0 } else { re_q1.copysign(x) },
            if y == 0.0 { 0.0 } else { im_q1.copysign(y) },
        )
    }

    /// Principal `acosh(z)` via Hull–Fairgrieve–Tang (1997) (stable for large `|z|` and near `z = 1`).
    ///
    /// Branch cut: `(-∞, 1]`. Always satisfies `Re(acosh z) >= 0`.
    pub fn acosh(self) -> Self {
        let x = if self.re == 0.0 { 0.0 } else { self.re };
        let y = if self.im == 0.0 { 0.0 } else { self.im };
        let (angle_q1, re_q1) = hull_acos_q1(x.abs(), y.abs());
        let im_abs = if x < 0.0 { PI - angle_q1 } else { angle_q1 };
        let im = if im_abs == 0.0 { 0.0 } else { im_abs.copysign(y) };
        Self::new(re_q1, im)
    }

    /// Principal `atanh(z)` via Kahan's stable formula (cancellation-free near 0 and overflow-safe).
    ///
    /// Branch cuts: `(-∞, -1]` and `[1, +∞)`. Poles at `z = ±1`.
    pub fn atanh(self) -> Self {
        let x = if self.re == 0.0 { 0.0 } else { self.re };
        let y = if self.im == 0.0 { 0.0 } else { self.im };
        let (re, im) = kahan_atanh_components(x, y);
        Self::new(re, im)
    }

    /// Principal `acoth(z) = atanh(1 / z)` with `acoth(0) = i·π/2`.
    ///
    /// Branch cut: `[-1, 1]`. Poles at `z = ±1`.
    pub fn acoth(self) -> Self {
        if self.re == 0.0 && self.im == 0.0 {
            return Self::new(0.0, FRAC_PI_2);
        }
        (Self::ONE / self).atanh()
    }

    /// Principal `asech(z) = acosh(1 / z)`. Pole at `z = 0`.
    pub fn asech(self) -> Self {
        (Self::ONE / self).acosh()
    }

    /// Principal `acsch(z) = asinh(1 / z)`. Pole at `z = 0`.
    pub fn acsch(self) -> Self {
        (Self::ONE / self).asinh()
    }

    pub fn format_latex(self) -> String {
        self.format_cartesian()
    }

    pub fn format_cartesian(self) -> String {
        self.format_with_digits(None)
    }

    /// `format_cartesian` with a number of significant digits; `None` is the automatic format.
    pub fn format_with_digits(self, digits: Option<u32>) -> String {
        let fmt_f = |v: f64| match digits {
            Some(_) => crate::evaluation_scope::format_digits(v, digits),
            None => fmt_f(v),
        };
        let c = self.cleaned();
        if c.im == 0.0 {
            return fmt_f(c.re);
        }
        if c.re == 0.0 {
            if (c.im - 1.0).abs() < 1e-10 {
                return "i".into();
            }
            if (c.im + 1.0).abs() < 1e-10 {
                return "-i".into();
            }
            return format!("{}i", fmt_f(c.im));
        }
        let sign = if c.im >= 0.0 { "+" } else { "-" };
        let abs_im = c.im.abs();
        let im_str = if (abs_im - 1.0).abs() < 1e-10 {
            "i".to_string()
        } else {
            format!("{}i", fmt_f(abs_im))
        };
        format!("{} {} {}", fmt_f(c.re), sign, im_str)
    }

    pub fn format_polar_latex(self) -> String {
        let r = self.abs();
        let theta_deg = self.arg().to_degrees();
        format!("{} \\angle {}^\\circ", fmt_f(r), fmt_f(theta_deg))
    }
}

impl Complex {
    /// High-precision display used by the CLI: up to 15 significant digits per part,
    /// scientific `a \times 10^{k}` for tiny or huge parts, and a part is dropped only
    /// when it is negligible relative to `|z|` (so `Γ(0.5+10i) ≈ 2.5·10⁻⁷` stays visible).
    pub fn format_latex_precise(self) -> String {
        let scale = self.abs();
        let tiny = |v: f64| v == 0.0 || (scale.is_finite() && v.abs() <= 1e-14 * scale);
        let re = if tiny(self.re) { 0.0 } else { self.re };
        let im = if tiny(self.im) { 0.0 } else { self.im };
        let imag = |v: f64| {
            if v == 1.0 {
                "i".to_string()
            } else {
                let t = format_real_precise(v);
                if t.contains("\\times") { format!("{t} \\, i") } else { format!("{t}i") }
            }
        };
        if im == 0.0 {
            return format_real_precise(re);
        }
        if re == 0.0 {
            return if im < 0.0 { format!("-{}", imag(-im)) } else { imag(im) };
        }
        let sign = if im < 0.0 { "-" } else { "+" };
        format!("{} {} {}", format_real_precise(re), sign, imag(im.abs()))
    }

    /// Polar form with the same precise number formatting.
    pub fn format_polar_latex_precise(self) -> String {
        format!(
            "{} \\angle {}^\\circ",
            format_real_precise(self.abs()),
            format_real_precise(self.arg().to_degrees())
        )
    }
}

/// Format a real number with up to 15 significant digits; values with `|v| >= 1e21`
/// or `0 < |v| < 1e-7` use LaTeX scientific notation `a \times 10^{k}`.
pub fn format_real_precise(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v}");
    }
    if v == 0.0 {
        return "0".into();
    }
    let a = v.abs();
    if a >= 1e21 || a < 1e-7 {
        let s = format!("{:.14e}", v);
        let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
        let mant = if mant.contains('.') {
            mant.trim_end_matches('0').trim_end_matches('.')
        } else {
            mant
        };
        let exp: i32 = exp.parse().unwrap_or(0);
        return format!("{mant} \\times 10^{{{exp}}}");
    }
    // 15 significant digits, then trim; integers print without a decimal point.
    let digits = (14 - a.log10().floor() as i32).clamp(0, 20) as usize;
    let s = format!("{:.*}", digits, v);
    let s = if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    };
    if s == "-0" { "0".into() } else { s }
}

fn fmt_f(v: f64) -> String {
    if !v.is_finite() {
        return format!("{}", v);
    }
    if (v - v.round()).abs() < 1e-10 && v.abs() < 1e12 && (v == 0.0 || v.abs() > 0.5) {
        format!("{}", v.round() as i64)
    } else if v.abs() < 1e-4 || v.abs() >= 1e12 {
        crate::evaluation_scope::format_f64(v)
    } else {
        let s = format!("{:.6}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

impl fmt::Display for Complex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.format_cartesian())
    }
}

impl Add for Complex {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for Complex {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for Complex {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for Complex {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        // Scale first: the square of a tiny or huge divisor leaves the number range.
        let size = rhs.re.abs().max(rhs.im.abs());
        let rhs = Self::new(rhs.re / size, rhs.im / size);
        let denom = rhs.norm_sqr() * size;
        Self::new(
            (self.re * rhs.re + self.im * rhs.im) / denom,
            (self.im * rhs.re - self.re * rhs.im) / denom,
        )
    }
}

impl Neg for Complex {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(
            if self.re == 0.0 { 0.0 } else { -self.re },
            if self.im == 0.0 { 0.0 } else { -self.im },
        )
    }
}

// ============================================================================
// Numerically Stable Inverse Trig / Hyperbolic Kernels (Hull-Fairgrieve-Tang / Kahan)
// ============================================================================

/// Hull–Fairgrieve–Tang (1997) first-quadrant kernel for `asin(x + i*y)` (`x >= 0, y >= 0`).
/// Returns `(Re >= 0, Im >= 0)` without overflow for large `|z|` or cancellation near `z = 1`.
fn hull_asin_q1(x: f64, y: f64) -> (f64, f64) {
    const B_CROSSOVER: f64 = 0.6417;
    const A_CROSSOVER: f64 = 1.5;

    let big = x.max(y);
    if big > 1e150 {
        let small = x.min(y);
        let ratio = small / big;
        let re = x.atan2(y);
        let im = big.ln() + 0.5 * (ratio * ratio).ln_1p() + LN_2;
        return (re, im);
    }

    let xp1 = x + 1.0;
    let xm1 = x - 1.0;
    let r = xp1.hypot(y);
    let s = xm1.hypot(y);
    let a = 0.5 * (r + s);
    let b = x / a;

    let re = if b <= B_CROSSOVER {
        b.asin()
    } else if x <= 1.0 {
        let d = 0.5 * (a + x) * ((y * y) / (r + xp1) + (s + (1.0 - x)));
        (x / d.sqrt()).atan()
    } else if y == 0.0 {
        FRAC_PI_2
    } else {
        let a_px = a + x;
        let d = 0.5 * (a_px / (r + xp1) + a_px / (s + xm1));
        (x / (y * d.sqrt())).atan()
    };

    let im = if a <= A_CROSSOVER {
        let am1 = if x < 1.0 {
            0.5 * ((y * y) / (r + xp1) + (y * y) / (s + (1.0 - x)))
        } else {
            0.5 * ((y * y) / (r + xp1) + (s + xm1))
        };
        (am1 + (am1 * (a + 1.0)).sqrt()).ln_1p()
    } else if big > 1e8 {
        x.hypot(y).ln() + LN_2
    } else {
        (a + (a * a - 1.0).sqrt()).ln()
    };

    (re, im)
}

/// Hull–Fairgrieve–Tang (1997) first-quadrant kernel for `acos(x + i*y)` (`x >= 0, y >= 0`).
/// Returns `(re_acos >= 0, |im_acos| >= 0)` without `π/2 - asin(x)` cancellation near `x = 1`.
fn hull_acos_q1(x: f64, y: f64) -> (f64, f64) {
    const B_CROSSOVER: f64 = 0.6417;
    const A_CROSSOVER: f64 = 1.5;

    let big = x.max(y);
    if big > 1e150 {
        let small = x.min(y);
        let ratio = small / big;
        let re = y.atan2(x);
        let im = big.ln() + 0.5 * (ratio * ratio).ln_1p() + LN_2;
        return (re, im);
    }

    let xp1 = x + 1.0;
    let xm1 = x - 1.0;
    let r = xp1.hypot(y);
    let s = xm1.hypot(y);
    let a = 0.5 * (r + s);
    let b = x / a;

    let re = if b <= B_CROSSOVER {
        b.acos()
    } else if x <= 1.0 {
        let d = 0.5 * (a + x) * ((y * y) / (r + xp1) + (s + (1.0 - x)));
        (d.sqrt() / x).atan()
    } else if y == 0.0 {
        0.0
    } else {
        let a_px = a + x;
        let d = 0.5 * (a_px / (r + xp1) + a_px / (s + xm1));
        ((y * d.sqrt()) / x).atan()
    };

    let im = if a <= A_CROSSOVER {
        let am1 = if x < 1.0 {
            0.5 * ((y * y) / (r + xp1) + (y * y) / (s + (1.0 - x)))
        } else {
            0.5 * ((y * y) / (r + xp1) + (s + xm1))
        };
        (am1 + (am1 * (a + 1.0)).sqrt()).ln_1p()
    } else if big > 1e8 {
        x.hypot(y).ln() + LN_2
    } else {
        (a + (a * a - 1.0).sqrt()).ln()
    };

    (re, im)
}

/// Kahan-style overflow-safe, cancellation-free kernel for `atanh(x + i*y)`.
fn kahan_atanh_components(x: f64, y: f64) -> (f64, f64) {
    let ax = x.abs();
    let ay = y.abs();
    if ax == 1.0 && ay == 0.0 {
        return (f64::INFINITY.copysign(x), 0.0);
    }
    let big = ax.max(ay);
    let re_abs = if big > 1e8 {
        // atanh(z) = 1/z + O(1/z^3) -> Re(1/z) = x / (x^2 + y^2) computed without overflow
        let r = ax.hypot(ay);
        (ax / r) / r
    } else if ax == 1.0 {
        0.5 * (2.0_f64.hypot(ay) / ay).ln()
    } else {
        let omx = 1.0 - ax;
        let t = omx * omx + ay * ay;
        0.25 * (4.0 * ax / t).ln_1p()
    };

    let im_abs = if big > 1e8 {
        // 1 - x^2 - y^2 < 0 and |2y| << x^2 + y^2 -> atan2 -> pi -> 0.5*pi
        let inv = 1.0 / big;
        let sx = ax * inv;
        let sy = ay * inv;
        0.5 * (2.0 * sy * inv).atan2(inv * inv - sx * sx - sy * sy)
    } else {
        0.5 * (2.0 * ay).atan2((1.0 - ax) * (1.0 + ax) - ay * ay)
    };

    let re = if re_abs == 0.0 { 0.0 } else { re_abs.copysign(x) };
    let im = if im_abs == 0.0 { 0.0 } else { im_abs.copysign(y) };
    (re, im)
}

// ============================================================================
// Complex Special Functions: Gamma, LogGamma, Beta, Erf/Erfc/Erfi, Zeta, Lambert W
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

fn is_non_positive_int_complex(z: Complex) -> bool {
    z.im == 0.0 && z.re <= 0.0 && z.re.fract() == 0.0
}

/// Range-reduced `sin(π * z)` for complex `z`, avoiding precision loss for large `|Re(z)|`.
fn sin_pi_complex(z: Complex) -> Complex {
    let m = z.re.floor();
    let f = z.re - m;
    let s = Complex::new(PI * f, PI * z.im).sin();
    let parity = (m % 2.0).abs();
    if parity > 0.5 { -s } else { s }
}

/// Complex Lanczos `lgamma(z)` on `Re(z) >= 0.5` (analytic, continuous branch, no 2π jumps).
fn lgamma_lanczos_right(z: Complex) -> Complex {
    let w = z - Complex::ONE;
    let mut sum = Complex::from_real(LANCZOS_COEFFS[0]);
    for (i, &c) in LANCZOS_COEFFS.iter().enumerate().skip(1) {
        sum = sum + Complex::from_real(c) / (w + Complex::from_real(i as f64));
    }
    let t = w + Complex::from_real(LANCZOS_G + 0.5);
    Complex::from_real(0.5 * (2.0 * PI).ln()) + (w + Complex::from_real(0.5)) * t.ln() - t
        + sum.ln()
}

/// Continuous branch of `ln(sin(π * z))` for `Im(z) >= 0` (used in `lgamma` reflection).
fn log_sin_pi_upper(z: Complex) -> Result<Complex, String> {
    if is_non_positive_int_complex(z) || (z.im == 0.0 && z.re.fract() == 0.0) {
        return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if z.im == 0.0 {
        let m = z.re.floor();
        let f = z.re - m;
        let mag = (PI * f).sin().abs();
        if mag == 0.0 {
            return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
        }
        // For real x < 0 approached from Im(z) = +0:
        // sin(pi*x) = (i/2) * exp(-i*pi*x) * (1 - exp(2i*pi*x)) -> continuous arg is -pi * floor(x)
        return Ok(Complex::new(mag.ln(), -PI * m));
    }
    // sin(pi*z) = (i/2) * exp(-i*pi*z) * (1 - exp(2i*pi*z)), with |exp(2i*pi*z)| = exp(-2*pi*y) < 1
    let two_i_pi_z = Complex::new(-2.0 * PI * z.im, 2.0 * PI * (z.re - z.re.floor()));
    let one_minus = Complex::ONE - two_i_pi_z.exp();
    let base = Complex::new(-LN_2, FRAC_PI_2) - Complex::new(0.0, PI) * z + one_minus.ln();
    Ok(base)
}

/// Complex log-gamma `lgamma(z)` on the principal analytic branch (branch cut `(-∞, 0]`).
///
/// Matches Mathematica `LogGamma[z]` and SciPy `loggamma(z)`: analytic on `ℂ \ (-∞, 0]`,
/// real on `(0, ∞)`, and continuous across the entire upper/lower half-planes without
/// artificial `2π` wrapping. Returns `Err` at poles `z ∈ {0, -1, -2, ...}`.
pub fn complex_lgamma(z: Complex) -> Result<Complex, String> {
    if !z.is_finite() {
        return Err("Karmaşık gamma fonksiyonu sonlu argüman gerektirir".into());
    }
    if is_non_positive_int_complex(z) {
        return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if z.re >= 0.5 {
        let val = lgamma_lanczos_right(z);
        return if val.is_finite() {
            Ok(val)
        } else {
            Err("Sayısal taşma".into())
        };
    }
    if z.re > -20.0 {
        // Recurrence shift: lgamma(z) = lgamma(z + m) - sum_{k=0}^{m-1} ln(z + k)
        // Preserves the exact continuous branch on ℂ \ (-∞, 0] and on (-∞, 0) + 0i.
        let m = (0.5 - z.re).ceil() as i32;
        let mut shift_log = Complex::ZERO;
        for k in 0..m {
            shift_log = shift_log + (z + Complex::from_real(k as f64)).ln();
        }
        let val = lgamma_lanczos_right(z + Complex::from_real(m as f64)) - shift_log;
        return if val.is_finite() {
            Ok(val)
        } else {
            Err("Sayısal taşma".into())
        };
    }
    // Large negative Re(z): reflection formula lgamma(z) = ln(π) - log_sin_pi(z) - lgamma(1 - z)
    if z.im < 0.0 {
        return Ok(complex_lgamma(z.conj())?.conj());
    }
    let log_sin = log_sin_pi_upper(z)?;
    let val = Complex::from_real(PI.ln()) - log_sin - lgamma_lanczos_right(Complex::ONE - z);
    if val.is_finite() {
        Ok(val)
    } else {
        Err("Sayısal taşma".into())
    }
}

/// Complex Euler Gamma function `Γ(z)` via Lanczos approximation + Euler reflection formula.
///
/// Returns `Err` at non-positive integer poles `z ∈ {0, -1, -2, ...}` or on overflow.
pub fn complex_gamma(z: Complex) -> Result<Complex, String> {
    if !z.is_finite() {
        return Err("Karmaşık gamma fonksiyonu sonlu argüman gerektirir".into());
    }
    if is_non_positive_int_complex(z) {
        return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
    }
    if z.im == 0.0 {
        return crate::special::gamma(z.re).map(Complex::from_real);
    }
    if z.re < 0.5 {
        let sin_p = sin_pi_complex(z);
        if sin_p.abs() == 0.0 {
            return Err("Gamma fonksiyonu sıfır ve negatif tam sayılarda tanımsızdır".into());
        }
        let g1 = complex_gamma(Complex::ONE - z)?;
        let res = Complex::from_real(PI) / (sin_p * g1);
        return if res.is_finite() {
            Ok(res)
        } else {
            Err("Sayısal taşma".into())
        };
    }
    let lg = lgamma_lanczos_right(z);
    let res = lg.exp();
    if res.is_finite() {
        Ok(res)
    } else {
        Err("Sayısal taşma".into())
    }
}

/// Complex Euler Beta function `B(a, b) = Γ(a) Γ(b) / Γ(a + b)`.
pub fn complex_beta(a: Complex, b: Complex) -> Result<Complex, String> {
    if !a.is_finite() || !b.is_finite() {
        return Err("Karmaşık beta fonksiyonu sonlu argümanlar gerektirir".into());
    }
    if is_non_positive_int_complex(a) || is_non_positive_int_complex(b) {
        return Err("Beta fonksiyonu sıfır veya negatif tam sayı argümanlarda tanımsızdır".into());
    }
    let ab = a + b;
    if is_non_positive_int_complex(ab) {
        return Ok(Complex::ZERO);
    }
    if a.im == 0.0 && b.im == 0.0 {
        return crate::special::beta(a.re, b.re).map(Complex::from_real);
    }
    let lg = complex_lgamma(a)? + complex_lgamma(b)? - complex_lgamma(ab)?;
    let res = lg.exp();
    if res.is_finite() {
        Ok(res)
    } else {
        Err("Sayısal taşma".into())
    }
}

// ============================================================================
// Complex Error Functions: erf, erfc, erfi (Series + Weideman Rational Faddeeva)
// ============================================================================

const WEIDEMAN_N: usize = 80;

fn weideman_coeffs() -> &'static (f64, [f64; WEIDEMAN_N]) {
    static COEFFS: OnceLock<(f64, [f64; WEIDEMAN_N])> = OnceLock::new();
    COEFFS.get_or_init(|| {
        // Weideman (1994), SIAM J. Numer. Anal. 31(5):
        // Expansion e^{-t^2} = sum_{n=-∞}^{∞} a_n (L + it)^n / (L - it)^{n+1}, t = L*tan(theta/2)
        // => a_n = (1/pi) * ∫_0^pi e^{-t^2} * (L*cos(n*theta) - t*sin(n*theta)) dtheta
        // With N = 80, decay ~ exp(-3*(N/2)^(2/3)) ≈ 5e-16 across the entire upper half-plane!
        let l = ((WEIDEMAN_N as f64) / 2.0_f64.sqrt()).sqrt();
        let m = 512usize; // Midpoint quadrature on [0, pi] gives machine precision for smooth periodic integrand
        let h = PI / (m as f64);
        let mut a = [0.0_f64; WEIDEMAN_N];
        for j in 0..m {
            let theta = (j as f64 + 0.5) * h;
            let t = l * (0.5 * theta).tan();
            let t2 = t * t;
            if t2 > 700.0 {
                continue;
            }
            let w = (-t2).exp() * (h / PI);
            for (n, an) in a.iter_mut().enumerate() {
                let nt = (n as f64) * theta;
                *an += w * (l * nt.cos() - t * nt.sin());
            }
        }
        (l, a)
    })
}

/// Faddeeva function `w(u) = exp(-u^2) * erfc(-i*u)` on the closed upper half-plane `Im(u) >= 0`
/// via Weideman's 40-term rational expansion (max error < 2e-15 across all `Im(u) >= 0`).
fn faddeeva_upper(u: Complex) -> Complex {
    let &(l, ref coeffs) = weideman_coeffs();
    let iu = Complex::new(-u.im, u.re);
    let denom = Complex::from_real(l) - iu;
    let z = (Complex::from_real(l) + iu) / denom;
    let mut acc = Complex::ZERO;
    for &c in coeffs.iter().rev() {
        acc = acc * z + Complex::from_real(c);
    }
    Complex::from_real(2.0) * acc / denom
}

/// Complex error function `erf(z)` across the entire complex plane `ℂ` (~1e-14..1e-15 accuracy).
pub fn complex_erf(z: Complex) -> Result<Complex, String> {
    if !z.is_finite() {
        return Err("Karmaşık erf fonksiyonu sonlu argüman gerektirir".into());
    }
    if z.im == 0.0 {
        return Ok(Complex::from_real(crate::stats::erf(z.re)));
    }
    if z.re == 0.0 {
        return crate::special::erfi(z.im).map(|v| Complex::new(0.0, v));
    }

    // Use symmetries erf(-z) = -erf(z), erf(conj(z)) = conj(erf(z)) to reduce to Q1 (x > 0, y > 0)
    let neg_re = z.re < 0.0;
    let neg_im = z.im < 0.0;
    let q1 = Complex::new(z.re.abs(), z.im.abs());

    let res_q1 = if q1.abs() <= 2.5 {
        // Cancellation-free series near origin:
        // Kummer when Re(z^2) >= 0 (x >= y), Maclaurin when Re(z^2) < 0 (y > x)
        let z2 = q1 * q1;
        let two_over_sqrt_pi = 2.0 / PI.sqrt();
        if q1.re >= q1.im {
            let two_z2 = z2 * Complex::from_real(2.0);
            let mut term = Complex::ONE;
            let mut sum = Complex::ONE;
            for n in 1..120 {
                term = term * two_z2 / Complex::from_real((2 * n + 1) as f64);
                sum = sum + term;
                if term.abs() <= 1e-16 * sum.abs() {
                    break;
                }
            }
            Complex::from_real(two_over_sqrt_pi) * q1 * (-z2).exp() * sum
        } else {
            let neg_z2 = -z2;
            let mut power = q1;
            let mut sum = q1;
            for n in 1..120 {
                power = power * neg_z2 / Complex::from_real(n as f64);
                let term = power / Complex::from_real((2 * n + 1) as f64);
                sum = sum + term;
                if term.abs() <= 1e-16 * sum.abs() {
                    break;
                }
            }
            Complex::from_real(two_over_sqrt_pi) * sum
        }
    } else {
        // For Q1 (x > 0, y > 0): u = i*q1 = -y + i*x has Im(u) = x > 0 (strictly in upper half-plane).
        // erfc(q1) = exp(-q1^2) * w(i*q1), erf(q1) = 1 - erfc(q1).
        let neg_z2 = -(q1 * q1);
        if neg_z2.re > 709.0 {
            return Err("Sayısal taşma".into());
        }
        let u = Complex::new(-q1.im, q1.re);
        let w = faddeeva_upper(u);
        Complex::ONE - neg_z2.exp() * w
    };

    if !res_q1.is_finite() {
        return Err("Sayısal taşma".into());
    }
    let mut out = res_q1;
    if neg_re {
        // erf(-x + iy) = -erf(x - iy) = -conj(erf(x + iy))
        out = -out.conj();
    }
    if neg_im {
        out = out.conj();
    }
    Ok(out)
}

/// Complex complementary error function `erfc(z) = 1 - erf(z)`.
pub fn complex_erfc(z: Complex) -> Result<Complex, String> {
    if !z.is_finite() {
        return Err("Karmaşık erfc fonksiyonu sonlu argüman gerektirir".into());
    }
    if z.im == 0.0 {
        return crate::special::erfc(z.re).map(Complex::from_real);
    }
    if z.re >= 0.0 && z.abs() > 2.5 {
        let neg_z2 = -(z * z);
        if neg_z2.re > 709.0 {
            return Err("Sayısal taşma".into());
        }
        let u = Complex::new(-z.im, z.re);
        let res = neg_z2.exp() * faddeeva_upper(u);
        return if res.is_finite() {
            Ok(res)
        } else {
            Err("Sayısal taşma".into())
        };
    }
    Ok(Complex::ONE - complex_erf(z)?)
}

/// Complex imaginary error function `erfi(z) = -i · erf(i · z)`.
pub fn complex_erfi(z: Complex) -> Result<Complex, String> {
    if z.im == 0.0 {
        return crate::special::erfi(z.re).map(Complex::from_real);
    }
    let iz = Complex::new(-z.im, z.re);
    let e = complex_erf(iz)?;
    Ok(Complex::new(e.im, -e.re))
}

// ============================================================================
// Complex Riemann Zeta Function: Euler-Maclaurin + Functional Equation
// ============================================================================

/// `B_{2k} / (2k)!` for `k = 1..=10` (exact Bernoulli coefficients for Euler–Maclaurin).
const BERNOULLI_OVER_FACT: [f64; 10] = [
    1.0 / 12.0,                        // B_2 / 2!
    -1.0 / 720.0,                      // B_4 / 4!
    1.0 / 30_240.0,                    // B_6 / 6!
    -1.0 / 1_209_600.0,                // B_8 / 8!
    1.0 / 47_900_160.0,                // B_10 / 10!
    -691.0 / 1_307_674_368_000.0,      // B_12 / 12!
    1.0 / 74_724_249_600.0,            // B_14 / 14!
    -3617.0 / 10_670_622_842_880_000.0, // B_16 / 16!
    43_867.0 / 5_109_094_217_170_944_000.0, // B_18 / 18!
    -174_611.0 / 802_857_662_698_291_200_000.0, // B_20 / 20!
];

/// Complex Riemann zeta function `ζ(s)` on `ℂ \ {1}`.
///
/// Uses Euler–Maclaurin summation for `Re(s) >= 0` (including the critical strip and critical line
/// `Re(s) = 1/2`), and the Riemann functional equation `ζ(s) = 2^s π^{s-1} sin(πs/2) Γ(1-s) ζ(1-s)`
/// for `Re(s) < 0`. Returns `Err` at the simple pole `s = 1`.
pub fn complex_zeta(s: Complex) -> Result<Complex, String> {
    if !s.is_finite() {
        return Err("Riemann zeta fonksiyonu sonlu argüman gerektirir".into());
    }
    if (s - Complex::ONE).abs() < 1e-15 {
        return Err("Riemann zeta fonksiyonu s = 1 noktasında tanımsızdır".into());
    }
    if s.im == 0.0 {
        return crate::special::zeta(s.re).map(Complex::from_real);
    }
    if s.re > 55.0 {
        let two = Complex::from_real(2.0).powc(-s);
        let three = Complex::from_real(3.0).powc(-s);
        return Ok(Complex::ONE + two + three);
    }
    if s.re >= 0.0 {
        return zeta_euler_maclaurin(s);
    }

    // Functional equation for Re(s) < 0:
    // ζ(s) = 2^s * π^(s-1) * sin(π*s/2) * Γ(1 - s) * ζ(1 - s)
    let one_minus_s = Complex::ONE - s;
    let z1 = zeta_euler_maclaurin(one_minus_s)?;
    let sin_half = sin_pi_complex(s * Complex::from_real(0.5));
    let factor = Complex::from_real(2.0).powc(s)
        * Complex::from_real(PI).powc(s - Complex::ONE)
        * sin_half;
    let g1 = complex_gamma(one_minus_s)?;
    let res = factor * g1 * z1;
    if res.is_finite() {
        Ok(res)
    } else {
        Err("Sayısal taşma".into())
    }
}

fn zeta_euler_maclaurin(s: Complex) -> Result<Complex, String> {
    // Choose cutoff M scaling with |Im(s)| so the asymptotic Euler-Maclaurin remainder is < 1e-15
    let m = (16.0 + 1.5 * s.im.abs()).ceil().clamp(16.0, 256.0) as usize;
    let mut sum = Complex::ZERO;
    for n in 1..m {
        let ln_n = (n as f64).ln();
        sum = sum + (Complex::from_real(-ln_n) * s).exp();
    }
    let m_f = m as f64;
    let ln_m = m_f.ln();
    let m_neg_s = (Complex::from_real(-ln_m) * s).exp();
    let m_1_minus_s = m_neg_s * Complex::from_real(m_f);

    // Main integral + trapezoidal endpoint term: M^(1-s)/(s-1) + (1/2) M^(-s)
    sum = sum + m_1_minus_s / (s - Complex::ONE) + m_neg_s * Complex::from_real(0.5);

    // Bernoulli correction terms: sum_{k=1}^{10} (B_{2k}/(2k)!) * s(s+1)...(s+2k-2) * M^{-(s+2k-1)}
    let inv_m = 1.0 / m_f;
    let inv_m2 = inv_m * inv_m;
    let mut poch = s; // s
    let mut m_pow = m_neg_s * Complex::from_real(inv_m); // M^{-(s+1)}
    for (idx, &bk) in BERNOULLI_OVER_FACT.iter().enumerate() {
        if idx > 0 {
            let k2 = (2 * idx) as f64;
            poch = poch * (s + Complex::from_real(k2 - 1.0)) * (s + Complex::from_real(k2));
            m_pow = m_pow * Complex::from_real(inv_m2);
        }
        let term = Complex::from_real(bk) * poch * m_pow;
        sum = sum + term;
        if term.abs() <= 1e-16 * sum.abs().max(1e-30) {
            break;
        }
    }

    if sum.is_finite() {
        Ok(sum)
    } else {
        Err("Sayısal taşma".into())
    }
}

// ============================================================================
// Complex Lambert W Function: W_k(z) for any integer branch k ∈ ℤ
// ============================================================================

/// Complex Lambert W function `W_k(z)` solving `w · exp(w) = z` on integer branch `k ∈ ℤ`.
///
/// Uses Corless–Gonnet–Hare–Jeffrey–Knuth (1996) asymptotic & branch-point initializers
/// followed by cubic-convergent Halley iteration.
pub fn complex_lambertw(k: i64, z: Complex) -> Result<Complex, String> {
    if !z.is_finite() {
        return Err("Lambert W fonksiyonu sonlu argüman gerektirir".into());
    }
    if z.re == 0.0 && z.im == 0.0 {
        return if k == 0 {
            Ok(Complex::ZERO)
        } else {
            Err("Lambert W fonksiyonu k ≠ 0 dallarında z = 0 noktasında tanımsızdır".into())
        };
    }
    let neg_inv_e = -1.0 / E;
    // Delegate exact real-valued domain to special::lambertw_branch
    if z.im == 0.0
        && ((k == 0 && z.re >= neg_inv_e) || (k == -1 && z.re >= neg_inv_e && z.re < 0.0))
    {
        return crate::special::lambertw_branch(k, z.re).map(Complex::from_real);
    }

    let delta = Complex::from_real(E) * z + Complex::ONE;
    if (k == 0 || k == -1) && delta.abs() < 1e-15 {
        return Ok(Complex::from_real(-1.0));
    }

    // Large |z| (> 1e100): solve w + ln(w) = ln(z) + 2πik directly to avoid exp(w) overflow
    let two_pi_i_k = Complex::new(0.0, 2.0 * PI * (k as f64));
    if z.abs() > 1e100 {
        let l1 = z.ln() + two_pi_i_k;
        let l2 = l1.ln();
        let mut w = l1 - l2 + l2 / l1;
        for _ in 0..16 {
            let f = w + w.ln() - l1;
            let fp = Complex::ONE + Complex::ONE / w;
            let step = f / fp;
            w = w - step;
            if step.abs() <= 1e-15 * w.abs() {
                break;
            }
        }
        return if w.is_finite() {
            Ok(w)
        } else {
            Err("Sayısal taşma".into())
        };
    }

    // Choose Corless et al. (1996) initial estimate
    let near_bp = delta.abs() < 0.5;
    let mut w = if near_bp && (k == 0 || (k == -1 && z.im >= 0.0) || (k == 1 && z.im < 0.0)) {
        let p_raw = (Complex::from_real(2.0) * delta).sqrt();
        let p = if k == 0 { p_raw } else { -p_raw };
        let p2 = p * p;
        let p3 = p2 * p;
        Complex::from_real(-1.0)
            + p
            - p2 * Complex::from_real(1.0 / 3.0)
            + p3 * Complex::from_real(11.0 / 72.0)
    } else if k == 0 && z.abs() < 0.5 {
        let z2 = z * z;
        let num = z * (Complex::ONE + z * Complex::from_real(4.0 / 3.0));
        let den = Complex::ONE
            + z * Complex::from_real(7.0 / 3.0)
            + z2 * Complex::from_real(5.0 / 6.0);
        num / den
    } else {
        let l1 = z.ln() + two_pi_i_k;
        if l1.abs() < 0.15 {
            z
        } else {
            let l2 = l1.ln();
            l1 - l2 + l2 / l1
        }
    };

    // Halley's method (cubic convergence)
    for _ in 0..48 {
        let ew = w.exp();
        let f = w * ew - z;
        let wp1 = w + Complex::ONE;
        let denom =
            ew * wp1 - (w + Complex::from_real(2.0)) * f / (Complex::from_real(2.0) * wp1);
        if denom.abs() < 1e-300 {
            break;
        }
        let step = f / denom;
        w = w - step;
        if step.abs() <= 1e-15 * w.abs().max(1e-30) {
            break;
        }
    }

    if w.is_finite() {
        Ok(w)
    } else {
        Err("Lambert W fonksiyonu yakınsamadı".into())
    }
}

// ============================================================================
// Complex Polynomial Root Finding (Aberth–Ehrlich + Newton Polishing)
// ============================================================================

/// Find all complex roots of the polynomial `P(z) = c_0 + c_1 z + ... + c_n z^n`
/// given coefficients in ascending degree order `[c_0, c_1, ..., c_n]` (accepts `&[f64]` or `&[Complex]`).
///
/// Uses exact formulas for degrees 1 and 2, zero-root deflation, Fujiwara/Cauchy initialization,
/// simultaneous Aberth–Ehrlich iteration, and Newton–Raphson polishing.
/// Returns all `n` roots (counted with multiplicity), ordered deterministically (real roots first).
pub fn polynomial_roots_complex<T: Copy + Into<Complex>>(coeffs: &[T]) -> Vec<Complex> {
    let mut c: Vec<Complex> = coeffs.iter().copied().map(Into::into).collect();
    let max_coeff = c.iter().fold(0.0_f64, |m, z| m.max(z.abs()));
    if max_coeff == 0.0 || !max_coeff.is_finite() {
        return Vec::new();
    }
    let zero_tol = 1e-15 * max_coeff;
    while c.last().is_some_and(|z| z.abs() <= zero_tol) {
        c.pop();
    }
    if c.len() <= 1 {
        return Vec::new();
    }

    let is_real_poly = c.iter().all(|z| z.im.abs() <= 1e-14 * max_coeff);
    let mut roots: Vec<Complex> = Vec::with_capacity(c.len() - 1);

    // Strip zero roots (c_0 == c_1 == ... == 0)
    let mut lead_zeros = 0usize;
    while lead_zeros < c.len() - 1 && c[lead_zeros].abs() <= zero_tol {
        roots.push(Complex::ZERO);
        lead_zeros += 1;
    }
    let mut p: Vec<Complex> = c[lead_zeros..].to_vec();
    let d = p.len() - 1;

    if d == 0 {
        // For a monomial every root was deflated above.
        return roots;
    }
    if d == 1 {
        roots.push(-p[0] / p[1]);
        finalize_roots(&mut roots, &c, is_real_poly);
        return roots;
    }
    if d == 2 {
        // Exact quadratic formula: p[2]*z^2 + p[1]*z + p[0] = 0
        let a = p[2];
        let b = p[1];
        let c0 = p[0];
        let disc = (b * b - Complex::from_real(4.0) * a * c0).sqrt();
        let two_a = Complex::from_real(2.0) * a;
        roots.push((-b - disc) / two_a);
        roots.push((-b + disc) / two_a);
        finalize_roots(&mut roots, &c, is_real_poly);
        return roots;
    }

    // Normalize to monic: z^d + a_{d-1} z^{d-1} + ... + a_0
    let lc = p[d];
    for coeff in &mut p {
        *coeff = *coeff / lc;
    }

    // Centroid shift = -a_{d-1} / d; Fujiwara radius bound
    let center = -p[d - 1] / Complex::from_real(d as f64);
    let mut radius = 0.0_f64;
    for (k, &ak) in p.iter().enumerate().take(d) {
        let mag = ak.abs();
        if mag > 0.0 {
            let r_k = mag.powf(1.0 / ((d - k) as f64));
            if r_k > radius {
                radius = r_k;
            }
        }
    }
    radius = (2.0 * radius).max(1.0);

    // Asymmetric circle initialization (avoids symmetry lock on z^n ± 1)
    let mut z: Vec<Complex> = (0..d)
        .map(|k| {
            let angle = 2.0 * PI * (k as f64) / (d as f64) + 0.123456789;
            let r_jitter = radius * (1.0 + 0.01 * ((k % 3) as f64));
            center + Complex::from_polar(r_jitter, angle)
        })
        .collect();

    // Simultaneous Aberth–Ehrlich iterations
    for _iter in 0..300 {
        let mut max_step = 0.0_f64;
        for i in 0..d {
            let zi = z[i];
            let (pv, dpv) = eval_poly_and_deriv(&p, zi);
            if pv.abs() <= 1e-15 * (1.0 + zi.abs().powi(d.min(20) as i32)) {
                continue;
            }
            if dpv.abs() < 1e-300 {
                // Tiny perturbation to escape critical point / exact multiple root stagnation
                z[i] = zi + Complex::new(1e-7, 1.3e-7);
                continue;
            }
            let newton = pv / dpv;
            let mut sum = Complex::ZERO;
            for (j, &zj) in z.iter().enumerate() {
                if i != j {
                    let diff = zi - zj;
                    if diff.abs() > 1e-300 {
                        sum = sum + Complex::ONE / diff;
                    }
                }
            }
            let denom = Complex::ONE - newton * sum;
            let step = if denom.abs() > 1e-300 {
                newton / denom
            } else {
                newton
            };
            if step.is_finite() {
                z[i] = zi - step;
                let rel = step.abs() / (1.0 + z[i].abs());
                if rel > max_step {
                    max_step = rel;
                }
            }
        }
        if max_step <= 1e-14 {
            break;
        }
    }

    // Individual Newton polishing on the monic polynomial (accept only residual-reducing steps)
    for zi in &mut z {
        for _ in 0..6 {
            let (pv, dpv) = eval_poly_and_deriv(&p, *zi);
            if dpv.abs() < 1e-300 {
                break;
            }
            let cand = *zi - pv / dpv;
            if !cand.is_finite() {
                break;
            }
            let (pv_new, _) = eval_poly_and_deriv(&p, cand);
            if pv_new.abs() < pv.abs() {
                *zi = cand;
            } else {
                break;
            }
        }
    }

    roots.extend(z);
    finalize_roots(&mut roots, &c, is_real_poly);
    roots
}

fn eval_poly_and_deriv(p: &[Complex], z: Complex) -> (Complex, Complex) {
    let mut val = *p.last().unwrap();
    let mut deriv = Complex::ZERO;
    for &coeff in p.iter().rev().skip(1) {
        deriv = deriv * z + val;
        val = val * z + coeff;
    }
    (val, deriv)
}

fn finalize_roots(roots: &mut [Complex], orig: &[Complex], is_real_poly: bool) {
    for r in roots.iter_mut() {
        if is_real_poly && r.im.abs() < 1e-10 * (1.0 + r.re.abs()) {
            let real_cand = Complex::from_real(r.re);
            let (p_orig, _) = eval_poly_and_deriv(orig, *r);
            let (p_real, _) = eval_poly_and_deriv(orig, real_cand);
            if p_real.abs() <= p_orig.abs().max(1e-12) * 100.0 {
                r.im = 0.0;
            }
        }
        if r.re.abs() < 1e-14 {
            r.re = 0.0;
        }
        if r.im.abs() < 1e-14 {
            r.im = 0.0;
        }
    }

    // Deterministic order: real roots ascending first, then complex roots by (re, |im|, +im before -im)
    roots.sort_by(|a, b| {
        let a_real = a.im == 0.0;
        let b_real = b.im == 0.0;
        match (a_real, b_real) {
            (true, false) => std::cmp::Ordering::Less,
            (false, true) => std::cmp::Ordering::Greater,
            (true, true) => a.re.total_cmp(&b.re),
            (false, false) => a
                .re
                .total_cmp(&b.re)
                .then_with(|| a.im.abs().total_cmp(&b.im.abs()))
                .then_with(|| b.im.total_cmp(&a.im)),
        }
    });
}

// ============================================================================
// Symbolic Expression Evaluation over ℂ
// ============================================================================

fn check_finite(z: Complex, context: &str) -> Result<Complex, String> {
    if z.is_finite() {
        Ok(z)
    } else {
        Err(format!("{} noktasında tekillik veya sayısal taşma", context))
    }
}

fn eval_real_only_unary(name: &str, z: Complex) -> Result<Complex, String> {
    if !z.is_real() {
        return Err(format!(
            "`{}` fonksiyonu yalnızca gerçel sayılar için tanımlıdır (karmaşık argüman verildi)",
            name
        ));
    }
    let real_expr = Expr::Call(name.to_string(), Box::new(Expr::Num(z.re)));
    crate::cas::eval(&real_expr, &HashMap::new()).map(Complex::from_real)
}

fn eval_real_only_multi(name: &str, args: &[Complex]) -> Result<Complex, String> {
    if !args.iter().all(|z| z.is_real()) {
        return Err(format!(
            "`{}` fonksiyonu yalnızca gerçel argümanlar için tanımlıdır",
            name
        ));
    }
    let real_args = args.iter().map(|z| Expr::Num(z.re)).collect();
    let real_expr = Expr::CallMulti(name.to_string(), real_args);
    crate::cas::eval(&real_expr, &HashMap::new()).map(Complex::from_real)
}

fn eval_complex_condition(cond: &Condition, vars: &HashMap<String, Complex>) -> Result<bool, String> {
    match cond {
        Condition::Always => Ok(true),
        Condition::And(a, b) => Ok(eval_complex_condition(a, vars)? && eval_complex_condition(b, vars)?),
        Condition::Or(a, b) => Ok(eval_complex_condition(a, vars)? || eval_complex_condition(b, vars)?),
        Condition::Compare(lhs, op, rhs) => {
            let l = eval_complex(lhs, vars)?;
            let r = eval_complex(rhs, vars)?;
            eval_complex_cmp(l, *op, r)
        }
    }
}

fn eval_complex_cmp(l: Complex, op: CmpOp, r: Complex) -> Result<bool, String> {
    match op {
        CmpOp::Eq => Ok((l - r).abs() <= 1e-12),
        CmpOp::Ne => Ok((l - r).abs() > 1e-12),
        CmpOp::Lt | CmpOp::Le | CmpOp::Gt | CmpOp::Ge => {
            if !l.is_real() || !r.is_real() {
                return Err(
                    "Karmaşık sayılarda sıralama karşılaştırması (<, ≤, >, ≥) tanımlı değildir"
                        .into(),
                );
            }
            Ok(match op {
                CmpOp::Lt => l.re < r.re,
                CmpOp::Le => l.re <= r.re,
                CmpOp::Gt => l.re > r.re,
                CmpOp::Ge => l.re >= r.re,
                _ => unreachable!(),
            })
        }
    }
}

/// Evaluate a symbolic `Expr` over the complex numbers `ℂ` (recognizing `i` and `j` as `√(-1)`).
pub fn eval_complex(expr: &Expr, vars: &HashMap<String, Complex>) -> Result<Complex, String> {
    match expr {
        Expr::Num(v) => Ok(Complex::from_real(*v)),
        Expr::ExactInt(s) => Ok(Complex::from_real(
            s.parse::<f64>()
                .map_err(|_| format!("Geçersiz tam sayı: {}", s))?,
        )),
        Expr::Var(name) => {
            if let Some(&v) = vars.get(name) {
                return Ok(v);
            }
            match name.as_str() {
                "i" | "j" => Ok(Complex::I),
                "pi" | "π" => Ok(Complex::from_real(PI)),
                "e" => Ok(Complex::from_real(E)),
                "tau" | "τ" => Ok(Complex::from_real(std::f64::consts::TAU)),
                _ => Err(format!("Tanımsız karmaşık değişken: {}", name)),
            }
        }
        Expr::Neg(a) => Ok(-eval_complex(a, vars)?),
        Expr::Add(a, b) => Ok(eval_complex(a, vars)? + eval_complex(b, vars)?),
        Expr::Sub(a, b) => Ok(eval_complex(a, vars)? - eval_complex(b, vars)?),
        Expr::Mul(a, b) => Ok(eval_complex(a, vars)? * eval_complex(b, vars)?),
        Expr::Div(a, b) => {
            let bv = eval_complex(b, vars)?;
            if bv == Complex::ZERO {
                return Err("Karmaşık sıfıra bölme hatası".into());
            }
            check_finite(eval_complex(a, vars)? / bv, "Bölme")
        }
        Expr::Pow(a, b) => {
            let av = eval_complex(a, vars)?;
            let bv = eval_complex(b, vars)?;
            if av.abs() == 0.0 && (bv.re < 0.0 || (bv.re == 0.0 && bv.im != 0.0)) {
                return Err("Sıfırın negatif veya karmaşık kuvveti tanımsızdır".into());
            }
            check_finite(av.powc(bv), "Üs alma")
        }
        Expr::Abs(a) => Ok(Complex::from_real(eval_complex(a, vars)?.abs())),
        Expr::Call(name, arg) => {
            let z = eval_complex(arg, vars)?;
            match name.as_str() {
                // Trig & reciprocal trig
                "sin" => check_finite(z.sin(), "sin"),
                "cos" => check_finite(z.cos(), "cos"),
                "sinc" => {
                    if z.abs() < 1e-8 {
                        let z2 = z * z;
                        Ok(Complex::ONE - z2 / Complex::from_real(6.0))
                    } else {
                        check_finite(z.sin() / z, "sinc")
                    }
                }
                "tan" => {
                    if z.im == 0.0
                        && matches!(
                            crate::assumptions::exact_trig_pi_multiple("cos", arg),
                            Some(Expr::Num(0.0))
                        )
                    {
                        return Err("Tanjant bu açıda tanımsız".into());
                    }
                    if z.cos().abs() < 1e-15 {
                        return Err("tan fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.tan(), "tan")
                }
                "cot" => {
                    if z.sin().abs() < 1e-15 {
                        return Err("cot fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.cot(), "cot")
                }
                "sec" => {
                    if z.cos().abs() < 1e-15 {
                        return Err("sec fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.sec(), "sec")
                }
                "csc" => {
                    if z.sin().abs() < 1e-15 {
                        return Err("csc fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.csc(), "csc")
                }

                // Inverse trig (+ all aliases accepted by real eval)
                "arcsin" | "asin" => check_finite(z.asin(), name),
                "arccos" | "acos" => check_finite(z.acos(), name),
                "arctan" | "atan" => {
                    if z.re == 0.0 && (z.im.abs() - 1.0).abs() < 1e-15 {
                        return Err("arctan fonksiyonu ±i noktalarında tanımsızdır".into());
                    }
                    check_finite(z.atan(), name)
                }
                "arccot" | "acot" => {
                    if z.re == 0.0 && (z.im.abs() - 1.0).abs() < 1e-15 {
                        return Err("arccot fonksiyonu ±i noktalarında tanımsızdır".into());
                    }
                    check_finite(z.acot(), name)
                }
                "arcsec" | "asec" => {
                    if z.abs() == 0.0 {
                        return Err("arcsec fonksiyonu 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.asec(), name)
                }
                "arccsc" | "acsc" => {
                    if z.abs() == 0.0 {
                        return Err("arccsc fonksiyonu 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.acsc(), name)
                }

                // Hyperbolic & reciprocal hyperbolic
                "sinh" => check_finite(z.sinh(), "sinh"),
                "cosh" => check_finite(z.cosh(), "cosh"),
                "tanh" => {
                    if z.cosh().abs() < 1e-15 {
                        return Err("tanh fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.tanh(), "tanh")
                }
                "coth" => {
                    if z.sinh().abs() < 1e-15 {
                        return Err("coth fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.coth(), "coth")
                }
                "sech" => {
                    if z.cosh().abs() < 1e-15 {
                        return Err("sech fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.sech(), "sech")
                }
                "csch" => {
                    if z.sinh().abs() < 1e-15 {
                        return Err("csch fonksiyonu bu noktada tanımsız (kutup)".into());
                    }
                    check_finite(z.csch(), "csch")
                }

                // Inverse hyperbolic (+ all aliases accepted by real eval)
                "asinh" | "arsinh" | "arcsinh" => check_finite(z.asinh(), name),
                "acosh" | "arcosh" | "arccosh" => check_finite(z.acosh(), name),
                "atanh" | "artanh" | "arctanh" => {
                    if z.im == 0.0 && (z.re.abs() - 1.0).abs() < 1e-15 {
                        return Err("atanh fonksiyonu ±1 noktalarında tanımsızdır".into());
                    }
                    check_finite(z.atanh(), name)
                }
                "acoth" | "arcoth" | "arccoth" => {
                    if z.im == 0.0 && (z.re.abs() - 1.0).abs() < 1e-15 {
                        return Err("acoth fonksiyonu ±1 noktalarında tanımsızdır".into());
                    }
                    check_finite(z.acoth(), name)
                }
                "asech" | "arsech" | "arcsech" => {
                    if z.abs() == 0.0 {
                        return Err("asech fonksiyonu 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.asech(), name)
                }
                "acsch" | "arcsch" | "arccsch" => {
                    if z.abs() == 0.0 {
                        return Err("acsch fonksiyonu 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.acsch(), name)
                }

                // Exponential, logarithms, roots
                "exp" => check_finite(z.exp(), "exp"),
                "ln" => {
                    if z.abs() == 0.0 {
                        return Err("Logaritma 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.ln(), "ln")
                }
                "log" | "log10" => {
                    if z.abs() == 0.0 {
                        return Err("Logaritma 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.log10(), name)
                }
                "log2" => {
                    if z.abs() == 0.0 {
                        return Err("Logaritma 0 noktasında tanımsızdır".into());
                    }
                    check_finite(z.log2(), "log2")
                }
                "sqrt" => Ok(z.sqrt()),
                // `cbrt` is the real-valued surd on the real axis (cbrt(-8) = -2, as in real mode);
                // `(-8)^{1/3}` keeps the principal complex value.
                "cbrt" if z.im == 0.0 => Ok(Complex::from_real(z.re.cbrt())),
                "cbrt" => Ok(z.cbrt()),

                // Complex projections & predicates
                "abs" => Ok(Complex::from_real(z.abs())),
                "re" | "Re" => Ok(Complex::from_real(z.re)),
                "im" | "Im" => Ok(Complex::from_real(z.im)),
                "arg" | "angle" => Ok(Complex::from_real(z.arg())),
                "conj" => Ok(z.conj()),
                "sign" | "sgn" => Ok(z.sign()),

                // Complex special functions
                "gamma" | "Gamma" => complex_gamma(z),
                "lgamma" | "gamma_ln" => complex_lgamma(z),
                "erf" => complex_erf(z),
                "erfc" => complex_erfc(z),
                "erfi" => complex_erfi(z),
                "zeta" => complex_zeta(z),
                "lambertw" | "W" | "W_0" => complex_lambertw(0, z),

                // Underscore-parameterized complex functions (W_k, log_b) + real-only fallback
                other => {
                    if let Some((prefix, suffix)) = other.split_once('_') {
                        if prefix == "W"
                            && let Ok(k) = suffix.parse::<i64>()
                        {
                            return complex_lambertw(k, z);
                        }
                        if prefix == "log"
                            && let Ok(b) = suffix.parse::<f64>()
                        {
                            if z.abs() == 0.0 || b <= 0.0 || b == 1.0 {
                                return Err("Logaritma bu değerlerde tanımsızdır".into());
                            }
                            let lb = Complex::from_real(b).ln();
                            return check_finite(z.ln() / lb, other);
                        }
                    }
                    eval_real_only_unary(other, z)
                }
            }
        }
        Expr::CallMulti(name, args) => {
            let vals: Vec<Complex> = args
                .iter()
                .map(|a| eval_complex(a, vars))
                .collect::<Result<Vec<_>, _>>()?;
            match (name.as_str(), vals.as_slice()) {
                ("log", [z, base]) => {
                    if z.abs() == 0.0 || base.abs() == 0.0 || (*base - Complex::ONE).abs() < 1e-15 {
                        return Err("Logaritma bu argümanlarda tanımsızdır".into());
                    }
                    check_finite(z.ln() / base.ln(), "log")
                }
                ("pow", [z, w]) => {
                    if z.abs() == 0.0 && (w.re < 0.0 || (w.re == 0.0 && w.im != 0.0)) {
                        return Err("Sıfırın negatif veya karmaşık kuvveti tanımsızdır".into());
                    }
                    check_finite(z.powc(*w), "pow")
                }
                ("root" | "nthroot", [n, z]) => {
                    if n.abs() == 0.0 {
                        return Err("Kök derecesi sıfır olamaz".into());
                    }
                    let exp = Complex::ONE / *n;
                    if z.abs() == 0.0 && (exp.re < 0.0 || (exp.re == 0.0 && exp.im != 0.0)) {
                        return Err("Sıfırın negatif veya karmaşık kökü tanımsızdır".into());
                    }
                    check_finite(z.powc(exp), name)
                }
                ("polar" | "rect", [r, theta]) => {
                    if !r.is_real() || !theta.is_real() {
                        return Err(format!(
                            "`{}` fonksiyonu gerçel yarıçap ve açı (r, θ) gerektirir",
                            name
                        ));
                    }
                    Ok(Complex::from_polar(r.re, theta.re))
                }
                ("beta" | "Beta", [a, b]) => complex_beta(*a, *b),
                ("lambertw" | "W", [k, z]) => {
                    if !k.is_real() || (k.re - k.re.round()).abs() > 1e-12 || k.re.abs() > 1e9 {
                        return Err("Lambert W dal indeksi tam sayı olmalıdır".into());
                    }
                    complex_lambertw(k.re.round() as i64, *z)
                }
                ("atan2", [y, x]) => {
                    if !y.is_real() || !x.is_real() {
                        return Err("`atan2` fonksiyonu yalnızca gerçel argümanlar için tanımlıdır".into());
                    }
                    Ok(Complex::from_real(y.re.atan2(x.re)))
                }
                ("hypot", list) if !list.is_empty() => {
                    if !list.iter().all(|z| z.is_real()) {
                        return Err("`hypot` fonksiyonu yalnızca gerçel argümanlar için tanımlıdır".into());
                    }
                    Ok(Complex::from_real(
                        list.iter().map(|z| z.re).fold(0.0_f64, f64::hypot),
                    ))
                }
                ("min", list) if !list.is_empty() => {
                    if !list.iter().all(|z| z.is_real()) {
                        return Err("`min` fonksiyonu karmaşık sayılarda tanımlı değildir".into());
                    }
                    Ok(Complex::from_real(
                        list.iter().map(|z| z.re).fold(f64::INFINITY, f64::min),
                    ))
                }
                ("max", list) if !list.is_empty() => {
                    if !list.iter().all(|z| z.is_real()) {
                        return Err("`max` fonksiyonu karmaşık sayılarda tanımlı değildir".into());
                    }
                    Ok(Complex::from_real(
                        list.iter().map(|z| z.re).fold(f64::NEG_INFINITY, f64::max),
                    ))
                }
                _ => eval_real_only_multi(name, &vals),
            }
        }
        Expr::Equation(lhs, rhs) => {
            let value = eval_complex(rhs, vars)?;
            // `z = …` names a value. Anything else on the left is a claim to be checked.
            if matches!(lhs.as_ref(), Expr::Var(_) | Expr::Call(..) | Expr::CallMulti(..)) {
                return Ok(value);
            }
            let left = eval_complex(lhs, vars).map_err(|e| {
                format!("{e}. Bu bir denklem; çözmek için --to steps-solve kullanın")
            })?;
            if (left - value).abs() <= 1e-12 * (1.0 + left.abs().max(value.abs())) {
                Ok(value)
            } else {
                Err(format!("Eşitlik sağlanmıyor: sol taraf {left}, sağ taraf {value}"))
            }
        }
        Expr::Factorial(a) => {
            let z = eval_complex(a, vars)?;
            if z.is_real() && (z.re - z.re.round()).abs() < 1e-12 {
                if z.re < 0.0 {
                    return Err("Faktöriyel negatif tam sayılarda tanımsızdır".into());
                }
                if z.re > 170.0 {
                    return Err("Faktöriyel taşma hatası (n > 170)".into());
                }
                let n = z.re.round() as u64;
                let mut acc = 1.0_f64;
                for k in 2..=n {
                    acc *= k as f64;
                }
                return Ok(Complex::from_real(acc));
            }
            complex_gamma(z + Complex::ONE)
        }
        Expr::Sum { var, start, end, body } => {
            let sv = eval_complex(start, vars)?;
            let ev = eval_complex(end, vars)?;
            if !sv.is_real() || !ev.is_real() {
                return Err("Toplam sınırları gerçel tam sayı olmalıdır".into());
            }
            let s = sv.re.round() as i64;
            let e = ev.re.round() as i64;
            if (e - s).abs() > 10_000 {
                return Err("Toplam aralığı çok büyük".into());
            }
            let mut local = vars.clone();
            let mut acc = Complex::ZERO;
            for k in s..=e {
                local.insert(var.clone(), Complex::from_real(k as f64));
                acc = acc + eval_complex(body, &local)?;
            }
            Ok(acc)
        }
        Expr::Prod { var, start, end, body } => {
            let sv = eval_complex(start, vars)?;
            let ev = eval_complex(end, vars)?;
            if !sv.is_real() || !ev.is_real() {
                return Err("Çarpım sınırları gerçel tam sayı olmalıdır".into());
            }
            let s = sv.re.round() as i64;
            let e = ev.re.round() as i64;
            if (e - s).abs() > 10_000 {
                return Err("Çarpım aralığı çok büyük".into());
            }
            let mut local = vars.clone();
            let mut acc = Complex::ONE;
            for k in s..=e {
                local.insert(var.clone(), Complex::from_real(k as f64));
                acc = acc * eval_complex(body, &local)?;
            }
            Ok(acc)
        }
        Expr::Compare(lhs, op, rhs) => {
            let l = eval_complex(lhs, vars)?;
            let r = eval_complex(rhs, vars)?;
            let matched = eval_complex_cmp(l, *op, r)?;
            Ok(if matched { Complex::ONE } else { Complex::ZERO })
        }
        Expr::Piecewise(branches) => {
            for (val, cond) in branches {
                if eval_complex_condition(cond, vars)? {
                    return eval_complex(val, vars);
                }
            }
            Err("Parçalı fonksiyonda hiçbir koşul sağlanmadı".into())
        }
        Expr::Integral { .. } => Err("Karmaşık integral için reel değerlendirme kullanın".into()),
        Expr::Index(_, _) => Err("İndeksli ifade karmaşık skaler olarak değerlendirilemiyor".into()),
    }
}

/// Logarithm lifted along a polygonal path from the principal starting value.
/// The sheet is relative to the principal argument at the endpoint.
#[derive(Debug, Clone, Copy)]
pub struct ContinuedLog {
    pub value: Complex,
    pub sheet: i64,
}

impl ContinuedLog {
    /// Continue a real power on the same path, including roots.
    pub fn power(&self, exponent: f64) -> Option<Complex> {
        let y = (self.value * Complex::from_real(exponent)).exp();
        y.is_finite().then_some(y)
    }
}

pub fn continue_log(path: &[Complex]) -> Result<ContinuedLog, String> {
    use std::f64::consts::{PI, TAU};
    let end = path.last().ok_or("Boş devam yolu")?;
    if path.iter().any(|z| !z.is_finite() || (z.re == 0. && z.im == 0.)) {
        return Err("Yol sonlu olmalı ve sıfıra değmemeli".into());
    }
    let mut sheet = 0;
    for pair in path.windows(2) {
        let delta = pair[1].arg() - pair[0].arg();
        // Antipodal endpoint rays imply a segment through zero. Refuse
        // numerically indistinguishable cases rather than guessing a side.
        if (delta.abs() - PI).abs() <= 16. * f64::EPSILON {
            return Err("Yol parçası sıfırdan geçiyor veya çok yakın".into());
        }
        if delta < -PI {
            sheet += 1;
        } else if delta > PI {
            sheet -= 1;
        }
    }
    let mut value = end.ln();
    value.im += TAU * sheet as f64;
    Ok(ContinuedLog { value, sheet })
}
