//! Scaled trust-region Levenberg–Marquardt for rectangular root problems.
use super::{NonlinearSystemResult, solve_linear_system};

fn norm(v: &[f64]) -> f64 {
    v.iter().copied().fold(0., f64::hypot)
}

/// Solve m equations in n unknowns. Invalid trial points may return nonfinite
/// residuals. The optional analytic Jacobian has one row per residual.
/// Convergence requires a small residual in every row, never just a small step.
pub fn solve_trust_region(
    mut f: impl FnMut(&[f64]) -> Vec<f64>,
    mut derivative: impl FnMut(&[f64]) -> Option<Vec<Vec<f64>>>,
    initial: &[f64],
    atol: f64,
    rtol: f64,
    limit: usize,
) -> Result<NonlinearSystemResult, String> {
    let mut x = initial.to_vec();
    let n = x.len();
    if n == 0
        || !x.iter().all(|a| a.is_finite())
        || !atol.is_finite()
        || atol <= 0.
        || !rtol.is_finite()
        || rtol < 0.
        || rtol >= 1.
    {
        return Err("Geçersiz başlangıç veya tolerans".into());
    }
    let mut r = f(&x);
    let m = r.len();
    if m == 0 || !norm(&r).is_finite() {
        return Err("Geçersiz başlangıç kalanı".into());
    }
    let mut radius = 1.0_f64;
    let mut lambda = 1e-4_f64;
    let mut iterations = 0;
    let mut converged = false;
    loop {
        if r.iter().all(|&v| v == 0.) {
            converged = true;
            break;
        }
        let mut j = if let Some(mat) = derivative(&x) {
            mat
        } else {
            let mut mat = vec![vec![0.; n]; m];
            for k in 0..n {
                let h = f64::EPSILON.cbrt() * x[k].abs().max(1.);
                let mut trial = x.clone();
                trial[k] += h;
                let plus = f(&trial);
                trial[k] = x[k] - h;
                let minus = f(&trial);
                if plus.len() != m || minus.len() != m {
                    return Err("Denklem sayısı değişti".into());
                }
                for i in 0..m {
                    mat[i][k] = match (plus[i].is_finite(), minus[i].is_finite()) {
                        (true, true) => (plus[i] - minus[i]) / (2. * h),
                        (true, false) => (plus[i] - r[i]) / h,
                        (false, true) => (r[i] - minus[i]) / h,
                        _ => return Err("Türev tanımsız".into()),
                    };
                }
            }
            mat
        };
        if j.len() != m || j.iter().any(|row| row.len() != n || !norm(row).is_finite()) {
            return Err("Geçersiz Jacobian".into());
        }
        // Estimate residual scale locally. Keep these weights fixed across trial steps.
        let mut weights = Vec::with_capacity(m);
        for (row, &y) in j.iter_mut().zip(&r) {
            let scale = norm(row).max(y.abs()).max(f64::MIN_POSITIVE);
            weights.push(scale);
            for v in row {
                *v /= scale;
            }
        }
        let b: Vec<_> = r.iter().zip(&weights).map(|(v, w)| v / w).collect();
        let cols: Vec<_> = (0..n)
            .map(|k| j.iter().fold(0_f64, |a, row| a.hypot(row[k])).max(1e-12))
            .collect();
        if b.iter().zip(&j).all(|(v, row)| {
            v.abs()
                <= atol
                    + rtol
                        * row
                            .iter()
                            .zip(&x)
                            .map(|(a, t)| (a * t).abs())
                            .sum::<f64>()
                            .min(1e6)
        }) {
            converged = true;
            break;
        }
        if iterations >= limit {
            break;
        }
        for row in &mut j {
            for (a, c) in row.iter_mut().zip(&cols) {
                *a /= c;
            }
        }
        let mut normal = vec![vec![0.; n]; n];
        let mut rhs = vec![0.; n];
        for (row, y) in j.iter().zip(&b) {
            for k in 0..n {
                rhs[k] -= row[k] * y;
                for l in 0..n {
                    normal[k][l] += row[k] * row[l];
                }
            }
        }
        iterations += 1;
        let mut accepted = false;
        for _ in 0..20 {
            let mut mat = normal.clone();
            for (k, row) in mat.iter_mut().enumerate() {
                row[k] += lambda;
            }
            let Some(mut step) = solve_linear_system(mat, rhs.clone()) else {
                lambda *= 10.;
                continue;
            };
            let len = norm(&step);
            if len > radius {
                for s in &mut step {
                    *s *= radius / len;
                }
            }
            let trial: Vec<_> = (0..n).map(|k| x[k] + step[k] / cols[k]).collect();
            let predicted: Vec<_> = j
                .iter()
                .zip(&b)
                .map(|(row, y)| y + row.iter().zip(&step).map(|(a, s)| a * s).sum::<f64>())
                .collect();
            let improvement = norm(&b).powi(2) - norm(&predicted).powi(2);
            if improvement > 0. && trial.iter().all(|t| t.is_finite()) {
                let next = f(&trial);
                if next.len() != m {
                    return Err("Denklem sayısı değişti".into());
                }
                let error = next
                    .iter()
                    .zip(&weights)
                    .fold(0_f64, |a, (v, w)| a.hypot(v / w));
                let gain = (norm(&b).powi(2) - error.powi(2)) / improvement;
                if gain > 1e-4 {
                    if gain > 0.75 {
                        radius = (2. * radius).min(1e12);
                        lambda = (lambda / 3.).max(1e-14);
                    } else if gain < 0.25 {
                        radius *= 0.5;
                        lambda *= 2.;
                    }
                    x = trial;
                    r = next;
                    accepted = true;
                    break;
                }
            }
            radius *= 0.5;
            lambda *= 4.;
        }
        if !accepted {
            break;
        }
    }
    Ok(NonlinearSystemResult {
        x,
        residual_norm: norm(&r),
        iterations,
        converged,
    })
}
