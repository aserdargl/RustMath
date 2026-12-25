use super::*;
// Descending Landen transformation for Jacobi sn, cn and dn.
fn jacobi(u: f64, m: f64) -> (f64, f64, f64) {
    let (mut a, mut b) = (1., (1. - m).sqrt());
    let mut ratios = vec![];
    while (a - b).abs() > 1e-15 && ratios.len() < 32 {
        ratios.push((a - b) / (a + b));
        (a, b) = ((a + b) * 0.5, (a * b).sqrt());
    }
    let mut phi = a * u * 2f64.powi(ratios.len() as i32);
    for r in ratios.into_iter().rev() {
        phi = (phi + (r * phi.sin()).asin()) * 0.5
    }
    let (s, c) = phi.sin_cos();
    (s, c, (1. - m * s * s).sqrt())
}
// Solve the elliptic degree equation by theta series.
fn elliptic(n: f64, eps: f64, stop: f64) -> Option<(f64, f64, f64)> {
    let t = eps * eps / (10f64.powf(stop / 10.) - 1.);
    let k = |m| rm::special::elliptic_k(m).ok();
    let q = (-PI * k(1. - t)? / (n * k(t)?)).exp();
    if q >= 0.85 {
        return None;
    }
    let a = (0..64).map(|j| q.powi(j * (j + 1))).sum::<f64>();
    let b = 1. + 2. * (1..64).map(|j| q.powi(j * j)).sum::<f64>();
    let m = 16. * q * (a / b).powi(4);
    let r = rm::elliptic::elliptic_f((1. / eps).atan(), 1. - t).ok()?;
    Some((m, k(m)?, k(m)? * r / (n * k(t)?)))
}
/// Low-pass digital SOS [b0,b1,b2,a1,a2], a0=1. Frequencies in Hz, losses in dB.
pub fn lowpass(
    kind: &str,
    order: usize,
    fs: f64,
    fc: f64,
    ripple: f64,
    stop: f64,
) -> Option<Vec<[f64; 5]>> {
    if !(1..=12).contains(&order)
        || !valid(&[fs, fc, ripple, stop])
        || !(0. < fc && fc < fs / 2.)
        || !matches!(kind, "butterworth" | "chebyshev" | "elliptic")
    {
        return None;
    }
    let n = order as f64;
    let eps = (10f64.powf(ripple / 10.) - 1.).sqrt();
    if kind != "butterworth" && !(eps > 0. && eps.is_finite()) {
        return None;
    }
    if kind == "elliptic" && stop <= ripple {
        return None;
    }
    let el = if kind == "elliptic" && order > 1 {
        Some(elliptic(n, eps, stop)?)
    } else {
        None
    };
    let warp = (PI * fc / fs).tan();
    let map = |z: C| (1. + warp * z) / (1. - warp * z);
    let h = (1. / eps).asinh() / n;
    let mut out = vec![];
    for j in ((order + 1) % 2..order).step_by(2) {
        let theta = PI * j as f64 / (2. * n);
        let (pole, zero) = if let Some((m, k, v)) = el {
            let (s, c, d) = jacobi(j as f64 * k / n, m);
            let (sv, cv, dv) = jacobi(v, 1. - m);
            let p = C::new(-c * d * sv * cv, s * dv) / (1. - (d * sv).powi(2));
            (
                p,
                if j == 0 {
                    None
                } else {
                    Some(C::new(0., 1. / (m.sqrt() * s)))
                },
            )
        } else if kind == "butterworth" {
            (C::new(-theta.cos(), theta.sin()), None)
        } else {
            (
                C::new(-theta.cos() * h.sinh(), theta.sin() * h.cosh()),
                None,
            )
        };
        let p = map(pole);
        let z = zero.map_or(C::new(-1., 0.), map);
        let coeff = |v: C| {
            if j == 0 {
                (-v.re, 0.)
            } else {
                (-2. * v.re, v.norm_sqr())
            }
        };
        let (a, b) = coeff(p);
        let (c, d) = coeff(z);
        let mut gain = (1. + a + b) / (1. + c + d);
        if j == 1 && kind != "butterworth" {
            gain *= 10f64.powf(-ripple / 20.)
        }
        let row = [gain, gain * c, gain * d, a, b];
        if !valid(&row) || p.norm() >= 1. || gain <= 0. {
            return None;
        }
        out.push(row);
    }
    Some(out)
}
/// Transposed direct form II, initially at rest.
pub fn apply(sos: &[[f64; 5]], x: &[f64]) -> Option<Vec<f64>> {
    if !valid(x) || sos.is_empty() {
        return None;
    }
    let mut y = x.to_vec();
    for &[b, c, d, a, e] in sos {
        let (mut u, mut v) = (0., 0.);
        for s in &mut y {
            let z = b * *s + u;
            u = c * *s - a * z + v;
            v = d * *s - e * z;
            *s = z;
        }
    }
    valid(&y).then_some(y)
}
