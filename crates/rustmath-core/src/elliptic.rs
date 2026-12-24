//! Incomplete elliptic integrals, Jacobi elliptic functions, and the real companions of the
//! dilogarithm (Clausen function `Cl2`, inverse tangent integral `Ti2`).
//!
//! The elliptic parameter is `m = k²` throughout, as in `elliptic_k(m)` and `elliptic_e(m)`.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

const DOMAIN: &str = "Tanım kümesi dışı (eliptik fonksiyon)";

/// Carlson `R_F(x, y, z)` for non-negative arguments, at most one of them zero.
pub fn carlson_rf(mut x: f64, mut y: f64, mut z: f64) -> f64 {
    for _ in 0..60 {
        let l = (x * y).sqrt() + (y * z).sqrt() + (z * x).sqrt();
        (x, y, z) = ((x + l) / 4.0, (y + l) / 4.0, (z + l) / 4.0);
        let a = (x + y + z) / 3.0;
        let (dx, dy, dz) = (1.0 - x / a, 1.0 - y / a, 1.0 - z / a);
        if dx.abs().max(dy.abs()).max(dz.abs()) < 1e-3 {
            let e2 = dx * dy - dz * dz;
            let e3 = dx * dy * dz;
            return (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0) / a.sqrt();
        }
    }
    f64::NAN
}

/// Carlson `R_D(x, y, z)`; `z > 0`, at most one of `x`, `y` zero.
pub fn carlson_rd(mut x: f64, mut y: f64, mut z: f64) -> f64 {
    let (mut sum, mut scale) = (0.0, 1.0);
    for _ in 0..60 {
        let l = (x * y).sqrt() + (y * z).sqrt() + (z * x).sqrt();
        sum += scale / (z.sqrt() * (z + l));
        scale /= 4.0;
        (x, y, z) = ((x + l) / 4.0, (y + l) / 4.0, (z + l) / 4.0);
        let a = (x + y + 3.0 * z) / 5.0;
        let (dx, dy, dz) = (1.0 - x / a, 1.0 - y / a, 1.0 - z / a);
        if dx.abs().max(dy.abs()).max(dz.abs()) < 1e-3 {
            let (ea, eb) = (dx * dy, dz * dz);
            let (ec, ed) = (ea - eb, ea - 6.0 * eb);
            let ee = ed + 2.0 * ec;
            let poly = 1.0 + ed * (-3.0 / 14.0 + 9.0 / 88.0 * ed - 4.5 / 26.0 * dz * ee)
                + dz * (ee / 6.0 + dz * (-9.0 / 22.0 * ec + dz * 3.0 / 26.0 * ea));
            return 3.0 * sum + scale * poly / (a * a.sqrt());
        }
    }
    f64::NAN
}

/// `(n, r)` with `phi = nπ + r`, `|r| ≤ π/2`, after checking `1 - m sin² > 0` on the way.
fn reduce(phi: f64, m: f64) -> Result<(f64, f64), String> {
    if !phi.is_finite() || !m.is_finite() {
        return Err(DOMAIN.into());
    }
    let n = (phi / PI).round();
    let r = phi - n * PI;
    let s = r.sin();
    if m * s * s > 1.0 || (n != 0.0 && m >= 1.0) {
        return Err(DOMAIN.into());
    }
    Ok((n, r))
}

/// `F(φ | m) = ∫₀^φ dθ / √(1 − m sin²θ)`.
pub fn elliptic_f(phi: f64, m: f64) -> Result<f64, String> {
    let (n, r) = reduce(phi, m)?;
    let (s, c) = r.sin_cos();
    let q = 1.0 - m * s * s;
    if q <= 0.0 && (c * c < 1e-300 || m >= 1.0 && r.abs() >= FRAC_PI_2) {
        return Err(DOMAIN.into());
    }
    let part = s * carlson_rf(c * c, q.max(0.0), 1.0);
    let whole = if n == 0.0 { 0.0 } else { 2.0 * n * crate::special::elliptic_k(m)? };
    Ok(whole + part)
}

/// `E(φ | m) = ∫₀^φ √(1 − m sin²θ) dθ`.
pub fn elliptic_e_inc(phi: f64, m: f64) -> Result<f64, String> {
    if m == 1.0 && phi.is_finite() {
        let n = (phi / PI).round();
        return Ok(2.0 * n + (phi - n * PI).sin());
    }
    let (n, r) = reduce(phi, m)?;
    let (s, c) = r.sin_cos();
    let q = (1.0 - m * s * s).max(0.0);
    let part = s * carlson_rf(c * c, q, 1.0) - m * s * s * s / 3.0 * carlson_rd(c * c, q, 1.0);
    let whole = if n == 0.0 { 0.0 } else { 2.0 * n * crate::special::elliptic_e(m)? };
    Ok(whole + part)
}

/// Carlson `R_C(x, y)` for `x ≥ 0`, `y > 0`.
fn carlson_rc(x: f64, y: f64) -> f64 {
    let d = (y - x).abs().sqrt();
    if d < 1e-4 * y.sqrt() {
        return carlson_rf(x, y, y);
    }
    if y > x { (d / x.sqrt()).atan() / d } else { ((x.sqrt() + d) / y.sqrt()).ln() / d }
}

/// Carlson `R_J(x, y, z, p)`; the Cauchy principal value when `p < 0`.
pub fn carlson_rj(mut x: f64, mut y: f64, mut z: f64, mut p: f64) -> f64 {
    if p < 0.0 {
        let mut s = [x, y, z];
        s.sort_by(f64::total_cmp);
        let ([x, y, z], q) = (s, -p);
        let p = (z * (x + y + q) - x * y) / (z + q);
        let c = x * y + p * q;
        return ((p - z) * carlson_rj(x, y, z, p) - 3.0 * carlson_rf(x, y, z) + 3.0 * (x * y * z / c).sqrt() * carlson_rc(c, p * q)) / (q + z);
    }
    let (mut sum, mut scale) = (0.0, 1.0);
    for _ in 0..60 {
        let l = (x * y).sqrt() + (y * z).sqrt() + (z * x).sqrt();
        let a = (p * (x.sqrt() + y.sqrt() + z.sqrt()) + (x * y * z).sqrt()).powi(2);
        let b = p * (p + l).powi(2);
        sum += scale * carlson_rc(a, b);
        scale /= 4.0;
        (x, y, z, p) = ((x + l) / 4.0, (y + l) / 4.0, (z + l) / 4.0, (p + l) / 4.0);
        let m = (x + y + z + 2.0 * p) / 5.0;
        let (dx, dy, dz, dp) = (1.0 - x / m, 1.0 - y / m, 1.0 - z / m, 1.0 - p / m);
        if [dx, dy, dz, dp].iter().all(|d| d.abs() < 1e-3) {
            let ea = dx * dy + dy * dz + dz * dx;
            let eb = dx * dy * dz;
            let ec = dp * dp;
            let e2 = ea - 3.0 * ec;
            let e3 = eb + 2.0 * dp * (ea - ec);
            let poly = 1.0 + e2 * (-3.0 / 14.0 + 9.0 / 88.0 * e2 - 4.5 / 26.0 * e3)
                + eb * (1.0 / 6.0 + dp * (-6.0 / 22.0 + dp * 3.0 / 26.0))
                + dp * ea * (1.0 / 3.0 - dp * 3.0 / 22.0)
                - dp * ec / 3.0;
            return 3.0 * sum + scale * poly / (m * m.sqrt());
        }
    }
    f64::NAN
}

/// `Π(n; φ | m) = ∫₀^φ dθ / ((1 − n sin²θ) √(1 − m sin²θ))`, a principal value past a pole.
pub fn elliptic_pi(n: f64, phi: f64, m: f64) -> Result<f64, String> {
    let (turns, r) = reduce(phi, m)?;
    let part = |s: f64, c2: f64| -> Result<f64, String> {
        let (q, p) = ((1.0 - m * s * s).max(0.0), 1.0 - n * s * s);
        if !n.is_finite() || p == 0.0 || (q == 0.0 && c2 == 0.0) {
            return Err(DOMAIN.into());
        }
        Ok(s * carlson_rf(c2, q, 1.0) + n * s * s * s / 3.0 * carlson_rj(c2, q, 1.0, p))
    };
    let (s, c) = r.sin_cos();
    let whole = if turns == 0.0 { 0.0 } else { 2.0 * turns * part(1.0, 0.0)? };
    Ok(whole + part(s, c * c)?)
}

/// Jacobi `(sn, cn, dn)(u | m)` for real `u` and `m`.
pub fn jacobi(u: f64, m: f64) -> Result<(f64, f64, f64), String> {
    if !u.is_finite() || !m.is_finite() {
        return Err(DOMAIN.into());
    }
    if m < 0.0 {
        let k = (1.0 - m).sqrt();
        let (s, c, d) = jacobi(u * k, -m / (1.0 - m))?;
        return Ok((s / (d * k), c / d, 1.0 / d));
    }
    if m > 1.0 {
        let k = m.sqrt();
        let (s, c, d) = jacobi(u * k, 1.0 / m)?;
        return Ok((s / k, d, c));
    }
    if m == 1.0 {
        let c = 1.0 / u.cosh();
        return Ok((u.tanh(), c, c));
    }
    let (mut a, mut b) = (1.0_f64, (1.0 - m).sqrt());
    let mut ratios = Vec::new();
    let mut c = m.sqrt();
    while c.abs() > 1e-17 && ratios.len() < 40 {
        let next = (a + b) / 2.0;
        c = (a - b) / 2.0;
        b = (a * b).sqrt();
        a = next;
        ratios.push(c / a);
    }
    let mut phi = (1u64 << ratios.len()) as f64 * a * u;
    for r in ratios.iter().rev() {
        phi = (phi + (r * phi.sin()).clamp(-1.0, 1.0).asin()) / 2.0;
    }
    let (s, c) = phi.sin_cos();
    Ok((s, c, (1.0 - m * s * s).sqrt()))
}

/// Clausen function `Cl₂(θ) = −∫₀^θ ln|2 sin(t/2)| dt = Σ sin(kθ)/k²`.
pub fn clausen2(theta: f64) -> Result<f64, String> {
    if !theta.is_finite() {
        return Err(DOMAIN.into());
    }
    let t = theta - (theta / TAU).round() * TAU;
    if t == 0.0 {
        return Ok(0.0);
    }
    let q = (t / TAU) * (t / TAU);
    let (mut sum, mut p) = (t * (1.0 - t.abs().ln()), 1.0);
    for k in 1..=40 {
        p *= q;
        let kk = (2 * k) as f64;
        let term = 2.0 * crate::special::zeta(kk)? * p * t / (kk * (kk + 1.0));
        sum += term;
        if term.abs() < 1e-18 * sum.abs() {
            break;
        }
    }
    Ok(sum)
}

/// Inverse tangent integral `Ti₂(x) = ∫₀^x arctan(t)/t dt = Im Li₂(ix)`.
pub fn ti2(x: f64) -> Result<f64, String> {
    if !x.is_finite() {
        return Err(DOMAIN.into());
    }
    let a = x.abs();
    let v = if a <= 0.5 {
        let (mut sum, mut p) = (0.0, a);
        for k in 0..40 {
            let d = (2 * k + 1) as f64;
            sum += if k % 2 == 0 { p } else { -p } / (d * d);
            p *= a * a;
        }
        sum
    } else {
        let t = a.atan();
        t * a.ln() + (clausen2(2.0 * t)? + clausen2(PI - 2.0 * t)?) / 2.0
    };
    Ok(v.copysign(x))
}

/// `name(args)` for the functions of this module; `None` when the name is not one of them.
pub(crate) fn eval_call(name: &str, args: &[f64]) -> Option<Result<f64, String>> {
    Some(match (name, args) {
        ("EllipticF" | "ellipticF", [p, m]) => elliptic_f(*p, *m),
        ("EllipticE" | "ellipticE", [p, m]) => elliptic_e_inc(*p, *m),
        ("EllipticPi" | "ellipticPi", [n, p, m]) => elliptic_pi(*n, *p, *m),
        ("sn", [u, m]) => jacobi(*u, *m).map(|r| r.0),
        ("cn", [u, m]) => jacobi(*u, *m).map(|r| r.1),
        ("dn", [u, m]) => jacobi(*u, *m).map(|r| r.2),
        ("Cl2", [x]) => clausen2(*x),
        ("Ti2", [x]) => ti2(*x),
        _ => return None,
    })
}
