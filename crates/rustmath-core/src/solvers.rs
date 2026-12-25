use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::cas::{eval, mathlist_to_expr};
use crate::parser::parse_auto;

/// Trajectory output of an adaptive Dormand-Prince RK45 ODE / IVP solver.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OdeSolution {
    pub ts: Vec<f64>,
    pub ys: Vec<Vec<f64>>,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
}

fn checked_vector(v: Vec<f64>, n: usize) -> Result<Vec<f64>, String> {
    if v.len() != n || !v.iter().all(|a| a.is_finite()) {
        return Err(format!("Beklenen çıktı: {n} sonlu bileşen"));
    }
    Ok(v)
}

/// Solve an initial-value ODE system `dy/dt = f(t, y)` on `[t0, t1]` using the
/// **adaptive Dormand-Prince 5(4) (RK45)** Runge-Kutta method (the same family as MATLAB `ode45`
/// and `scipy.integrate.solve_ivp(method='RK45')`).
pub fn solve_ode_rk45<F>(
    f: F,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rtol: f64,
    atol: f64,
    max_steps: usize,
) -> Result<OdeSolution, String>
where
    F: FnMut(f64, &[f64]) -> Vec<f64>,
{
    rk45(f, t0, t1, y0, rtol, atol, max_steps, |_, _, _, _, _| Ok(()))
}

#[allow(clippy::too_many_arguments)]
fn rk45<F, G>(
    mut f: F,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rtol: f64,
    atol: f64,
    max_steps: usize,
    mut accepted_step: G,
) -> Result<OdeSolution, String>
where
    G: FnMut(f64, f64, &[f64], &[f64], [&[f64]; 7]) -> Result<(), String>,
    F: FnMut(f64, &[f64]) -> Vec<f64>,
{
    let n = y0.len();
    if n == 0 {
        return Err("Boş başlangıç durum vektörü".into());
    }
    if !(t1-t0).is_finite() || !y0.iter().all(|x| x.is_finite())
        || !rtol.is_finite() || !atol.is_finite() || rtol < 0.0 || atol <= 0.0 {
        return Err("Geçersiz ODE aralığı, başlangıç değeri veya tolerans".into());
    }
    if t1 == t0 {
        return Ok(OdeSolution {
            ts: vec![t0],
            ys: vec![y0.to_vec()],
            accepted_steps: 0,
            rejected_steps: 0,
        });
    }

    let dir = (t1 - t0).signum();
    let span = (t1 - t0).abs();
    let mut h = (span / 50.0).clamp(1e-6, 0.1) * dir;
    let h_min = span * 1e-12;

    let mut t = t0;
    let mut y = y0.to_vec();
    let mut ts = vec![t];
    let mut ys = vec![y.clone()];
    let mut accepted = 0usize;
    let mut rejected = 0usize;

    // Dormand-Prince Butcher tableau coefficients
    const C2: f64 = 1.0 / 5.0;
    const C3: f64 = 3.0 / 10.0;
    const C4: f64 = 4.0 / 5.0;
    const C5: f64 = 8.0 / 9.0;

    const A21: f64 = 1.0 / 5.0;
    const A31: f64 = 3.0 / 40.0;
    const A32: f64 = 9.0 / 40.0;
    const A41: f64 = 44.0 / 45.0;
    const A42: f64 = -56.0 / 15.0;
    const A43: f64 = 32.0 / 9.0;
    const A51: f64 = 19372.0 / 6561.0;
    const A52: f64 = -25360.0 / 2187.0;
    const A53: f64 = 64448.0 / 6561.0;
    const A54: f64 = -212.0 / 729.0;
    const A61: f64 = 9017.0 / 3168.0;
    const A62: f64 = -355.0 / 33.0;
    const A63: f64 = 46732.0 / 5247.0;
    const A64: f64 = 49.0 / 176.0;
    const A65: f64 = -5103.0 / 18656.0;

    // 5th-order solution weights
    const B1: f64 = 35.0 / 384.0;
    const B3: f64 = 500.0 / 1113.0;
    const B4: f64 = 125.0 / 192.0;
    const B5: f64 = -2187.0 / 6784.0;
    const B6: f64 = 11.0 / 84.0;

    // Error weights (5th order minus 4th order)
    const E1: f64 = 71.0 / 57600.0;
    const E3: f64 = -71.0 / 16695.0;
    const E4: f64 = 71.0 / 1920.0;
    const E5: f64 = -17253.0 / 339200.0;
    const E6: f64 = 22.0 / 525.0;
    const E7: f64 = -1.0 / 40.0;

    let mut k1 = checked_vector(f(t, &y), n)?;
    let mut tmp = vec![0.0; n];
    let mut y_next = vec![0.0; n];

    for _ in 0..max_steps {
        if dir * (t - t1) >= 0.0 {
            break;
        }
        if dir * (t + h - t1) > 0.0 {
            h = t1 - t;
        }

        for i in 0..n {
            tmp[i] = y[i] + h * A21 * k1[i];
        }
        let k2 = checked_vector(f(t + C2 * h, &tmp), n)?;

        for i in 0..n {
            tmp[i] = y[i] + h * (A31 * k1[i] + A32 * k2[i]);
        }
        let k3 = checked_vector(f(t + C3 * h, &tmp), n)?;

        for i in 0..n {
            tmp[i] = y[i] + h * (A41 * k1[i] + A42 * k2[i] + A43 * k3[i]);
        }
        let k4 = checked_vector(f(t + C4 * h, &tmp), n)?;

        for i in 0..n {
            tmp[i] = y[i] + h * (A51 * k1[i] + A52 * k2[i] + A53 * k3[i] + A54 * k4[i]);
        }
        let k5 = checked_vector(f(t + C5 * h, &tmp), n)?;

        for i in 0..n {
            tmp[i] = y[i]
                + h * (A61 * k1[i] + A62 * k2[i] + A63 * k3[i] + A64 * k4[i] + A65 * k5[i]);
        }
        let k6 = checked_vector(f(t + h, &tmp), n)?;

        for i in 0..n {
            y_next[i] = y[i] + h * (B1 * k1[i] + B3 * k3[i] + B4 * k4[i] + B5 * k5[i] + B6 * k6[i]);
        }
        let k7 = checked_vector(f(t + h, &y_next), n)?;

        // Scaled RMS error norm
        let mut err_sq = 0.0_f64;
        for i in 0..n {
            let err_i = h
                * (E1 * k1[i]
                    + E3 * k3[i]
                    + E4 * k4[i]
                    + E5 * k5[i]
                    + E6 * k6[i]
                    + E7 * k7[i]);
            let sc = atol + rtol * y[i].abs().max(y_next[i].abs());
            let r = err_i / sc;
            err_sq += r * r;
        }
        let err = (err_sq / n as f64).sqrt();

        if !err.is_finite() || t + h == t || (err > 1.0 && h.abs() <= h_min) {
            return Err("ODE adımı istenen toleransa ulaşamadı".into());
        }
        if err <= 1.0 {
            accepted_step(t, h, &y, &y_next, [&k1, &k2, &k3, &k4, &k5, &k6, &k7])?;
            t += h;
            y.copy_from_slice(&y_next);
            k1 = k7; // FSAL (First Same As Last)
            ts.push(t);
            ys.push(y.clone());
            accepted += 1;

            let factor = if err < 1e-12 {
                5.0
            } else {
                (0.9 * err.powf(-0.2)).clamp(0.2, 5.0)
            };
            h *= factor;
        } else {
            rejected += 1;
            let factor = (0.9 * err.powf(-0.25)).clamp(0.1, 0.5);
            h *= factor;
        }
    }

    if dir * (t1-t) > 0.0 {
        return Err("Adım sınırında ODE bitiş noktasına ulaşılamadı".into());
    }
    Ok(OdeSolution {
        ts,
        ys,
        accepted_steps: accepted,
        rejected_steps: rejected,
    })
}

/// Convenience wrapper: solve a scalar 1st-order ODE `dy/dt = rhs_formula(t, y)` given as LaTeX/ASCII.
pub fn solve_ode_scalar_formula(
    rhs_formula: &str,
    t_var: &str,
    y_var: &str,
    t0: f64,
    t1: f64,
    y0: f64,
) -> Result<OdeSolution, String> {
    let ast = parse_auto(rhs_formula);
    let expr = mathlist_to_expr(&ast).map_err(|e| format!("ODE sağ tarafı ayrıştırılamadı: {}", e))?;
    let mut vars = HashMap::new();
    solve_ode_rk45(
        |t, y| {
            vars.insert(t_var.to_string(), t);
            vars.insert(y_var.to_string(), y[0]);
            let dy = eval(&expr, &vars).unwrap_or(f64::NAN);
            vec![dy]
        },
        t0,
        t1,
        &[y0],
        1e-7,
        1e-9,
        10_000,
    )
}

#[path = "trust_region.rs"]
mod trust_region;
pub use trust_region::solve_trust_region;

/// Result of solving a multivariable nonlinear system `F(x) = 0`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NonlinearSystemResult {
    pub x: Vec<f64>,
    pub residual_norm: f64,
    pub iterations: usize,
    pub converged: bool,
}

/// Solve a multivariable nonlinear system `F(x) = 0` via **damped Newton-Raphson**
/// with central finite-difference Jacobian and partial-pivoting Gaussian elimination.
pub fn solve_nonlinear_system<F>(
    mut f: F,
    x0: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<NonlinearSystemResult, String>
where
    F: FnMut(&[f64]) -> Vec<f64>,
{
    let n = x0.len();
    if n == 0 {
        return Err("Boş başlangıç tahmini".into());
    }
    if !tol.is_finite() || tol <= 0.0 || !x0.iter().all(|x| x.is_finite()) {
        return Err("Geçersiz Newton başlangıcı veya toleransı".into());
    }
    let mut x = x0.to_vec();
    let mut fx = checked_vector(f(&x), n)?;
    let norm = |v: &[f64]| v.iter().copied().fold(0.0_f64, f64::hypot);
    let mut res = norm(&fx);

    for iter in 0..max_iter {
        if res < tol {
            return Ok(NonlinearSystemResult {
                x,
                residual_norm: res,
                iterations: iter,
                converged: true,
            });
        }

        // Central finite-difference Jacobian
        let mut jac = vec![vec![0.0_f64; n]; n];
        for j in 0..n {
            let h = 1e-6 * x[j].abs().max(1.0);
            let orig = x[j];
            x[j] = orig + h;
            let fp = checked_vector(f(&x), n)?;
            x[j] = orig - h;
            let fm = checked_vector(f(&x), n)?;
            x[j] = orig;
            for i in 0..n {
                jac[i][j] = (fp[i] - fm[i]) / (2.0 * h);
            }
        }

        let rhs: Vec<f64> = fx.iter().map(|v| -v).collect();
        let Some(dx) = solve_linear_system(jac, rhs) else {
            return newton_rescue(f, &x, tol, max_iter, iter);
        };

        // Backtracking line search for global convergence stability
        let mut alpha = 1.0_f64;
        let mut improved = false;
        for _ in 0..12 {
            let cand: Vec<f64> = (0..n).map(|i| x[i] + alpha * dx[i]).collect();
            let f_cand = f(&cand);
            if f_cand.len() != n { return Err("Newton denklem sayısı değişti".into()); }
            if !cand.iter().chain(&f_cand).all(|x| x.is_finite()) {
                alpha *= 0.5;
                continue;
            }
            let res_cand = norm(&f_cand);
            if res_cand < res || res_cand < tol {
                x = cand;
                fx = f_cand;
                res = res_cand;
                improved = true;
                break;
            }
            alpha *= 0.5;
        }
        if !improved {
            return newton_rescue(f, &x, tol, max_iter, iter);
        }
    }

    Ok(NonlinearSystemResult {
        x,
        residual_norm: res,
        iterations: max_iter,
        converged: res < tol,
    })
}

fn newton_rescue(f: impl FnMut(&[f64]) -> Vec<f64>, x: &[f64], tol: f64, limit: usize, used: usize) -> Result<NonlinearSystemResult, String> {
    let mut result = solve_trust_region(f, |_| None, x, tol.min(1e-12), 0., limit - used)?;
    result.iterations += used;
    result.converged = result.residual_norm < tol;
    Ok(result)
}

/// Result of Levenberg-Marquardt nonlinear least-squares curve fitting.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CurveFitResult {
    pub params: Vec<f64>,
    pub rmse: f64,
    pub r_squared: f64,
    pub iterations: usize,
    pub converged: bool,
}

/// Fit a parametric model `model(x, params)` to experimental data `(xs, ys)` via
/// **Levenberg-Marquardt nonlinear least squares**.
pub fn fit_nonlinear_least_squares<M>(
    mut model: M,
    xs: &[f64],
    ys: &[f64],
    initial_params: &[f64],
    max_iter: usize,
) -> Result<CurveFitResult, String>
where
    M: FnMut(f64, &[f64]) -> f64,
{
    let m = xs.len();
    let p = initial_params.len();
    if m == 0 || m != ys.len() || p == 0 {
        return Err("Geçersiz veri veya parametre boyutu".into());
    }

    let mut params = initial_params.to_vec();
    let mut lambda = 1e-3_f64;

    let compute_residuals = |model: &mut M, prm: &[f64]| -> Vec<f64> {
        (0..m).map(|i| ys[i] - model(xs[i], prm)).collect()
    };
    let ssr = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();

    let mut r = compute_residuals(&mut model, &params);
    let mut cost = ssr(&r);
    let mut converged = false;
    let mut iters = 0usize;

    for iter in 0..max_iter {
        iters = iter + 1;
        // Jacobian J[i][j] = d(model(x_i, params))/d(param_j)
        let mut j_mat = vec![vec![0.0_f64; p]; m];
        for j in 0..p {
            let h = 1e-6 * params[j].abs().max(1.0);
            let orig = params[j];
            params[j] = orig + h;
            let yp: Vec<f64> = xs.iter().map(|&x| model(x, &params)).collect();
            params[j] = orig - h;
            let ym: Vec<f64> = xs.iter().map(|&x| model(x, &params)).collect();
            params[j] = orig;
            for i in 0..m {
                j_mat[i][j] = (yp[i] - ym[i]) / (2.0 * h);
            }
        }

        // Normal equations: (J^T J + lambda * diag(J^T J)) dp = J^T r
        let mut a = vec![vec![0.0_f64; p]; p];
        let mut b = vec![0.0_f64; p];
        for i in 0..m {
            for c1 in 0..p {
                b[c1] += j_mat[i][c1] * r[i];
                for c2 in 0..p {
                    a[c1][c2] += j_mat[i][c1] * j_mat[i][c2];
                }
            }
        }
        for (c, row) in a.iter_mut().enumerate().take(p) {
            row[c] += lambda * row[c].max(1e-6);
        }

        let Some(dp) = solve_linear_system(a, b) else {
            lambda *= 10.0;
            continue;
        };

        let cand: Vec<f64> = (0..p).map(|j| params[j] + dp[j]).collect();
        let r_cand = compute_residuals(&mut model, &cand);
        let cost_cand = ssr(&r_cand);

        if cost_cand < cost {
            let rel_improv = (cost - cost_cand) / cost.max(1e-15);
            params = cand;
            r = r_cand;
            cost = cost_cand;
            lambda = (lambda * 0.3).max(1e-12);
            if rel_improv < 1e-10 || cost < 1e-18 {
                converged = true;
                break;
            }
        } else {
            lambda = (lambda * 5.0).min(1e12);
        }
    }

    let y_mean = ys.iter().sum::<f64>() / m as f64;
    let sst: f64 = ys.iter().map(|y| (y - y_mean).powi(2)).sum();
    let r_squared = if sst > 1e-15 {
        1.0 - cost / sst
    } else {
        1.0
    };
    let rmse = (cost / m as f64).sqrt();

    Ok(CurveFitResult {
        params,
        rmse,
        r_squared,
        iterations: iters,
        converged,
    })
}

fn solve_linear_system(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let mut pivot = col;
        let mut max_val = a[col][col].abs();
        for (row, r_vec) in a.iter().enumerate().skip(col + 1) {
            let val = r_vec[col].abs();
            if val > max_val {
                max_val = val;
                pivot = row;
            }
        }
        if max_val < 1e-14 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);

        let diag = a[col][col];
        for row in (col + 1)..n {
            let factor = a[row][col] / diag;
            for k in col..n {
                a[row][k] -= factor * a[col][k];
            }
            b[row] -= factor * b[col];
        }
    }

    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut sum = b[i];
        for j in (i + 1)..n {
            sum -= a[i][j] * x[j];
        }
        x[i] = sum / a[i][i];
    }
    Some(x)
}

/// Solve a stiff ODE system `dy/dt = f(t, y)` on `[t0, t1]` using an adaptive
/// **TR-BDF2 (Trapezoidal + BDF2)** L-stable implicit method with Newton-Raphson iteration.
pub fn solve_ode_stiff_bdf<F>(
    mut f: F,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rtol: f64,
    atol: f64,
    max_steps: usize,
) -> Result<OdeSolution, String>
where
    F: FnMut(f64, &[f64]) -> Vec<f64>,
{
    let n = y0.len();
    if n == 0 {
        return Err("Boş başlangıç durum vektörü".into());
    }
    if !(t1-t0).is_finite() || !y0.iter().all(|x| x.is_finite())
        || !rtol.is_finite() || !atol.is_finite() || rtol < 0.0 || atol <= 0.0 {
        return Err("Geçersiz ODE aralığı, başlangıç değeri veya tolerans".into());
    }
    if t1 == t0 {
        return Ok(OdeSolution {
            ts: vec![t0],
            ys: vec![y0.to_vec()],
            accepted_steps: 0,
            rejected_steps: 0,
        });
    }

    // L-stable TR-BDF2: gamma = 2 - sqrt(2)
    let gamma = 2.0 - std::f64::consts::SQRT_2;
    let dir = (t1 - t0).signum();
    let span = (t1 - t0).abs();
    let mut h = (span / 50.0).clamp(1e-6, 0.1) * dir;
    let h_min = span * 1e-12;

    let mut t = t0;
    let mut y = y0.to_vec();
    let mut ts = vec![t];
    let mut ys = vec![y.clone()];
    let mut accepted = 0usize;
    let mut rejected = 0usize;

    let fd_jacobian = |f_fn: &mut F, tj: f64, yj: &[f64], fj: &[f64]| -> Result<Vec<Vec<f64>>, String> {
        let mut jac = vec![vec![0.0; n]; n];
        let mut y_pert = yj.to_vec();
        for j in 0..n {
            let eps = 1e-7 * (1.0 + yj[j].abs());
            y_pert[j] = yj[j] + eps;
            let fp = checked_vector(f_fn(tj, &y_pert), n)?;
            y_pert[j] = yj[j];
            for i in 0..n {
                jac[i][j] = (fp[i] - fj[i]) / eps;
            }
        }
        Ok(jac)
    };

    for _ in 0..max_steps {
        if dir * (t - t1) >= 0.0 {
            break;
        }
        if dir * (t + h - t1) > 0.0 {
            h = t1 - t;
        }

        let fn_t = checked_vector(f(t, &y), n)?;
        // Stage 1: Trapezoidal step to t + gamma*h
        let t_g = t + gamma * h;
        let half_gh = 0.5 * gamma * h;
        let mut y_g = y.clone();
        let mut ok1 = false;
        for _ in 0..10 {
            let fg = checked_vector(f(t_g, &y_g), n)?;
            let mut res = vec![0.0; n];
            let mut norm = 0.0;
            for i in 0..n {
                res[i] = y_g[i] - y[i] - half_gh * (fn_t[i] + fg[i]);
                let sc = atol + rtol * y_g[i].abs().max(y[i].abs());
                norm += (res[i] / sc).powi(2);
            }
            if (norm / n as f64).sqrt() < 1e-3 {
                ok1 = true;
                break;
            }
            let jac = fd_jacobian(&mut f, t_g, &y_g, &fg)?;
            let mut mat = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in 0..n {
                    mat[i][j] = (if i == j { 1.0 } else { 0.0 }) - half_gh * jac[i][j];
                }
            }
            let rhs: Vec<f64> = res.iter().map(|r| -r).collect();
            let Some(delta) = solve_linear_system(mat, rhs) else {
                break;
            };
            for i in 0..n {
                y_g[i] += delta[i];
            }
        }
        if !ok1 {
            rejected += 1;
            h *= 0.5;
            if h.abs() < h_min {
                return Err("Sert ODE çözücüsü minimum adım boyutunun altına düştü".into());
            }
            continue;
        }

        // Stage 2: BDF2 step from (y, y_g) to t + h
        let t_next = t + h;
        let w1 = (1.0 - gamma) / (2.0 - gamma);
        let a_g = 1.0 / (gamma * (2.0 - gamma));
        let a_0 = (1.0 - gamma).powi(2) / (gamma * (2.0 - gamma));
        let mut y_next = y_g.clone();
        let mut ok2 = false;
        for _ in 0..10 {
            let f_next = checked_vector(f(t_next, &y_next), n)?;
            let mut res = vec![0.0; n];
            let mut norm = 0.0;
            for i in 0..n {
                res[i] = y_next[i] - a_g * y_g[i] + a_0 * y[i] - w1 * h * f_next[i];
                let sc = atol + rtol * y_next[i].abs().max(y[i].abs());
                norm += (res[i] / sc).powi(2);
            }
            if (norm / n as f64).sqrt() < 1e-3 {
                ok2 = true;
                break;
            }
            let jac = fd_jacobian(&mut f, t_next, &y_next, &f_next)?;
            let mut mat = vec![vec![0.0; n]; n];
            for i in 0..n {
                for j in 0..n {
                    mat[i][j] = (if i == j { 1.0 } else { 0.0 }) - w1 * h * jac[i][j];
                }
            }
            let rhs: Vec<f64> = res.iter().map(|r| -r).collect();
            let Some(delta) = solve_linear_system(mat, rhs) else {
                break;
            };
            for i in 0..n {
                y_next[i] += delta[i];
            }
        }
        if !ok2 {
            rejected += 1;
            h *= 0.5;
            if h.abs() < h_min {
                return Err("Sert ODE çözücüsü BDF2 aşamasında yakınsamadı".into());
            }
            continue;
        }

        // Embedded 2nd/1st-order error estimate using y_next vs linear extrapolation
        let fg = checked_vector(f(t_g, &y_g), n)?;
        let f_next = checked_vector(f(t_next, &y_next), n)?;
        let k_err = (3.0 * gamma * gamma - 4.0 * gamma + 2.0) / (6.0 * (2.0 - gamma));
        let mut err_sq = 0.0;
        for i in 0..n {
            let err_i = h * k_err * (fn_t[i] - fg[i] / gamma + (1.0 - gamma) * f_next[i] / gamma);
            let sc = atol + rtol * y[i].abs().max(y_next[i].abs());
            err_sq += (err_i / sc).powi(2);
        }
        let err = (err_sq / n as f64).sqrt();
        if !err.is_finite() || t + h == t || (err > 1.0 && h.abs() <= h_min) {
            return Err("ODE adımı istenen toleransa ulaşamadı".into());
        }
        if err <= 1.0 {
            t = t_next;
            y = y_next;
            ts.push(t);
            ys.push(y.clone());
            accepted += 1;
            let fac = if err < 1e-12 {
                2.5
            } else {
                0.9 * err.powf(-1.0 / 3.0)
            };
            h *= fac.clamp(0.2, 2.5);
        } else {
            rejected += 1;
            let fac = (0.9 * err.powf(-1.0 / 3.0)).clamp(0.1, 0.5);
            h *= fac;
        }
    }

    if dir * (t1-t) > 0.0 {
        return Err("Adım sınırında ODE bitiş noktasına ulaşılamadı".into());
    }
    Ok(OdeSolution {
        ts,
        ys,
        accepted_steps: accepted,
        rejected_steps: rejected,
    })
}

/// Detected zero-crossing event during ODE integration.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OdeEvent {
    pub t: f64,
    pub y: Vec<f64>,
}

/// Solve an ODE with RK45 and detect zero-crossings of `event_fn(t, y) = 0`.
#[allow(clippy::too_many_arguments)]
pub fn solve_ode_rk45_with_events<F, E>(
    f: F,
    event_fn: E,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rtol: f64,
    atol: f64,
    max_steps: usize,
) -> Result<(OdeSolution, Vec<OdeEvent>), String>
where
    F: FnMut(f64, &[f64]) -> Vec<f64>,
    E: FnMut(f64, &[f64]) -> f64,
{
    solve_ode_rk45_with_directed_events(
        f,
        event_fn,
        EventDirection::Any,
        t0,
        t1,
        y0,
        rtol,
        atol,
        max_steps,
    )
}

/// Crossing direction in order of integration (including backward solves).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EventDirection {
    Any,
    Rising,
    Falling,
}

/// Shampine's quartic continuous extension for Dormand–Prince 5(4).
/// The endpoint values and slopes determine the cubic Hermite part.
fn dense_value(x: f64, h: f64, a: &[f64], b: &[f64], k: [&[f64]; 7]) -> Vec<f64> {
    const D: [f64; 7] = [
        -12715105075. / 11282082432.,
        0.,
        87487479700. / 32700410799.,
        -10690763975. / 1880347072.,
        701980252875. / 199316789632.,
        -1453857185. / 822651844.,
        69997945. / 29380423.,
    ];
    (0..a.len())
        .map(|i| {
            let delta = b[i] - a[i];
            let left = h * k[0][i] - delta;
            let right = delta - h * k[6][i] - left;
            let quartic = h * D.iter().zip(k).map(|(d, stage)| d * stage[i]).sum::<f64>();
            a[i] + x * (delta + (1. - x) * (left + x * (right + (1. - x) * quartic)))
        })
        .collect()
}

/// Locate at most one bracketed crossing per accepted step.
#[allow(clippy::too_many_arguments)]
pub fn solve_ode_rk45_with_directed_events<F, E>(
    f: F,
    mut event_fn: E,
    direction: EventDirection,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rtol: f64,
    atol: f64,
    max_steps: usize,
) -> Result<(OdeSolution, Vec<OdeEvent>), String>
where
    F: FnMut(f64, &[f64]) -> Vec<f64>,
    E: FnMut(f64, &[f64]) -> f64,
{
    let mut events = Vec::new();
    let mut event = |t, y: &[f64]| {
        let v = event_fn(t, y);
        v.is_finite()
            .then_some(v)
            .ok_or_else(|| "Olay fonksiyonu sonlu değil".to_string())
    };
    let mut previous = None;
    let sol = rk45(f, t0, t1, y0, rtol, atol, max_steps, |t, h, a, b, k| {
        let first = previous.is_none();
        let left = match previous {
            Some(v) => v,
            None => event(t, a)?,
        };
        let right = event(t + h, b)?;
        previous = Some(right);
        if (left == 0. && !first)
            || (left == right)
            || (left != 0. && right != 0. && left.is_sign_positive() == right.is_sign_positive())
            || (direction == EventDirection::Rising && left > right)
            || (direction == EventDirection::Falling && left < right)
        {
            return Ok(());
        }
        let hit = if left == 0. {
            OdeEvent { t, y: a.to_vec() }
        } else if right == 0. {
            OdeEvent {
                t: t + h,
                y: b.to_vec(),
            }
        } else {
            let (mut lo, mut hi) = (0., 1.);
            for _ in 0..56 {
                let x = (lo + hi) * 0.5;
                let v = event(t + x * h, &dense_value(x, h, a, b, k))?;
                if v == 0. {
                    lo = x;
                    hi = x;
                    break;
                }
                if v.is_sign_positive() == left.is_sign_positive() {
                    lo = x;
                } else {
                    hi = x;
                }
            }
            let x = (lo + hi) * 0.5;
            OdeEvent {
                t: t + x * h,
                y: dense_value(x, h, a, b, k),
            }
        };
        events.push(hit);
        Ok(())
    })?;
    Ok((sol, events))
}

/// Solve an `n`-th order scalar ODE `y^(n) = f(t, [y, y', ..., y^(n-1)])` on `[t0, t1]`
/// with initial state `y0 = [y(t0), y'(t0), ..., y^(n-1)(t0)]`.
pub fn solve_higher_order_ode<F>(
    mut rhs: F,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rtol: f64,
    atol: f64,
    max_steps: usize,
) -> Result<OdeSolution, String>
where
    F: FnMut(f64, &[f64]) -> f64,
{
    let n = y0.len();
    if n == 0 {
        return Err("Yüksek mertebe ODE için başlangıç koşulları boş olamaz".into());
    }
    solve_ode_rk45(
        move |t, state| {
            let mut dy = Vec::with_capacity(n);
            for i in 0..(n - 1) {
                dy.push(state[i + 1]);
            }
            dy.push(rhs(t, state));
            dy
        },
        t0,
        t1,
        y0,
        rtol,
        atol,
        max_steps,
    )
}
