use super::*;
#[path = "singularities.rs"]
mod singularities;
use std::f64::consts::FRAC_PI_2;

/// Evaluate a definite or improper integral `∫_lower^upper expr d(var)` with estimated error bound.
/// 1. Tries symbolic FTC `F(b^-) - F(a^+)` when `symbolic_integrate` succeeds AND `F` is verified
///    continuous on `(lower, upper)` with finite endpoint limits.
/// 2. Falls back to adaptive 15-point Gauss-Kronrod (G7-K15) and Tanh-Sinh / Exp-Sinh double-exponential
///    quadrature (handles endpoint singularities and infinite limits `-∞`, `+∞`).
pub(super) fn definite_integrate_with_error_impl(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64, Option<Expr>), String> {
    if lower.is_nan() || upper.is_nan() {
        return Err("İntegral sınırları geçersiz".into());
    }
    if lower.is_infinite() && upper.is_infinite() && lower.signum() == upper.signum() {
        return Err("Geçersiz sonsuz integral sınırları".into());
    }
    if lower.is_finite() && upper.is_finite() && upper == lower {
        return Ok((0.0, 0.0, None));
    }
    if lower > upper {
        let (v, e, anti) =
            definite_integrate_with_error_impl(expr, var, upper, lower, base_vars)?;
        return Ok((-v, e, anti));
    }

    // `|p|`, `max`, `floor` … : a smooth integrand on every piece.
    if base_vars.keys().all(|k| k == var)
        && let Some(pieces) = piecewise_integral::split(expr, var, lower, upper)
        && pieces.iter().all(|p| p.2 != *expr)
        && !piecewise_integral::singular_break(&pieces, var)
    {
        let (mut value, mut error) = (0.0, 0.0);
        for (lo, hi, f) in &pieces {
            let (v, e, _) = definite_integrate_with_error_impl(f, var, *lo, *hi, base_vars)?;
            value += v;
            error += e;
        }
        return Ok((value, error, None));
    }

    if let Some((v, error)) = singularities::check(expr, var, lower, upper, base_vars)? {
        return Ok((v, error, None));
    }

    if lower.is_finite()
        && upper.is_finite()
        && let Some(v) = integrate_affine_kernel(expr, var, lower, upper)
        && v.is_finite()
    {
        return Ok((v, 8. * f64::EPSILON * v.abs(), None));
    }

    // An interior pole can hide from sampling (`1/x` on [-1, 2] has F(2) − F(−1) = ln 2), so on a
    // finite interval the convergence-checked rule decides whether the integral exists at all.
    let checked = if lower.is_finite() && upper.is_finite() {
        Some(checked_quadrature(expr, var, lower, upper, base_vars)?)
    } else {
        None
    };

    // 1. Symbolic FTC when continuous on [lower, upper]
    if let Ok(anti) = remembered_antiderivative(expr, var)
        && let (Some(lo), Some(hi)) = (
            eval_antideriv_endpoint(&anti, var, lower, 1.0, base_vars),
            eval_antideriv_endpoint(&anti, var, upper, -1.0, base_vars),
        ) {
            let ftc_val = hi - lo;
            let agrees = match checked {
                Some(Some((v, e))) => (ftc_val - v).abs() <= 10.0 * e + 1e-9 * (hi.abs() + lo.abs() + v.abs()),
                _ => true,
            };
            if ftc_val.is_finite() && agrees && verify_ftc_continuity(expr, &anti, var, lower, upper, base_vars) {
                return Ok((ftc_val, 0.0, Some(anti)));
            }
        }

    if let Some(Some((v, e))) = checked
        && e <= 1e-10 * (1.0 + v.abs())
    {
        return Ok((v, e, None));
    }

    // 2. Numeric quadrature fallback (GK15 + Tanh-Sinh / Exp-Sinh)
    let (val, err) = numeric_definite_integrate(expr, var, lower, upper, base_vars)?;
    Ok((val, err, None))
}

/// [`symbolic_integrate`] for integrals evaluated again and again with other parameter values, as
/// in the terms of a series: the search depends on the expression alone.
fn remembered_antiderivative(expr: &Expr, var: &str) -> Result<Expr, String> {
    type Entry = (Expr, String, Result<Expr, String>);
    thread_local! {
        static RECENT: std::cell::RefCell<Vec<Entry>> = const { std::cell::RefCell::new(Vec::new()) };
    }
    let known = RECENT.with_borrow(|r| r.iter().find(|(e, v, _)| v == var && e == expr).map(|x| x.2.clone()));
    known.unwrap_or_else(|| {
        let result = symbolic_integrate(expr, var);
        RECENT.with_borrow_mut(|r| {
            if r.len() == 8 {
                drop(r.remove(0));
            }
            r.push((expr.clone(), var.to_string(), result.clone()));
        });
        result
    })
}

/// Convergence-checked value on a finite interval. `Ok(None)` when only an integrable endpoint
/// singularity stopped the rule; `Err` when the interior does not converge either.
fn checked_quadrature(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<Option<(f64, f64)>, String> {
    if let Ok(r) = quadrature::integrate(expr, var, lower, upper, base_vars) {
        return Ok(Some(r));
    }
    let margin = 1e-3 * (upper - lower);
    quadrature::integrate(expr, var, lower + margin, upper - margin, base_vars).map(|_| None)
}

/// Evaluate `F(bound)` either directly (if finite) or via one-sided / infinite limit.
fn eval_antideriv_endpoint(
    anti: &Expr,
    var: &str,
    bound: f64,
    dir: f64, // +1.0 for lower (from right), -1.0 for upper (from left)
    base_vars: &HashMap<String, f64>,
) -> Option<f64> {
    if bound.is_infinite() {
        return eval_inf_limit(anti, var, bound.is_sign_positive(), base_vars);
    }
    let mut env = base_vars.clone();
    env.insert(var.to_string(), bound);
    if let Ok(v) = eval(anti, &env)
        && v.is_finite()
    {
        // Confirm continuity from inside the interval so jump/isolated removable artifacts don't sneak through
        let h = 1e-8 * bound.abs().max(1.0);
        env.insert(var.to_string(), bound + dir * h);
        if let Ok(vn) = eval(anti, &env)
            && vn.is_finite()
            && (vn - v).abs() <= 1e-2 * (1.0 + v.abs())
        {
            return Some(v);
        }
    }
    // One-sided limit approaching bound from inside the interval.
    // Shift `var = bound + dir * t` so singularities at `bound` (like `x*ln(x) - x` at 0+
    // or `(x-1)*ln(x-1)` at 1+) can be probed down to t = 1e-200 without float cancellation.
    let dummy = "__lim_t";
    let t_var = Expr::Var(dummy.into());
    let shift_expr = if bound.abs() < 1e-15 {
        if dir > 0.0 {
            t_var.clone()
        } else {
            Expr::Neg(Box::new(t_var.clone()))
        }
    } else if dir > 0.0 {
        Expr::Add(Box::new(Expr::Num(bound)), Box::new(t_var.clone()))
    } else {
        Expr::Sub(Box::new(Expr::Num(bound)), Box::new(t_var.clone()))
    };
    let shifted_raw = substitute(anti, var, &shift_expr);
    let shifted = simplify(&shifted_raw);
    let can_use_deep_steps = if bound.abs() < 1e-15 {
        true
    } else if shifted != shifted_raw {
        // Confirm algebraic shift simplification preserved exact value near bound
        let h_chk = 1e-6;
        let mut e1 = base_vars.clone();
        e1.insert(var.to_string(), bound + dir * h_chk);
        let mut e2 = base_vars.clone();
        e2.insert(dummy.to_string(), h_chk);
        match (eval(anti, &e1), eval(&shifted, &e2)) {
            (Ok(v1), Ok(v2)) if v1.is_finite() && v2.is_finite() => {
                (v1 - v2).abs() <= 1e-8 * (1.0 + v1.abs())
            }
            _ => false,
        }
    } else {
        false
    };

    if can_use_deep_steps {
        let deep_steps = [1e-3, 1e-6, 1e-10, 1e-15, 1e-25, 1e-50, 1e-100, 1e-200];
        let mut t_env = base_vars.clone();
        let mut vals = Vec::new();
        for &h in &deep_steps {
            t_env.insert(dummy.to_string(), h);
            if let Ok(v) = eval(&shifted, &t_env)
                && v.is_finite()
            {
                vals.push(v);
            }
        }
        if vals.len() >= 3 {
            let last = vals[vals.len() - 1];
            let prev = vals[vals.len() - 2];
            let prev2 = vals[vals.len() - 3];
            let tol = 1e-9 * (1.0 + last.abs());
            if (last - prev).abs() <= tol && (prev - prev2).abs() <= 100.0 * tol {
                return Some(if last.abs() < 1e-14 { 0.0 } else { last });
            }
        }
    }

    // Fallback: symbolic one-sided limit when there are no extra parameter bindings
    if base_vars.is_empty() {
        let lp = if dir > 0.0 {
            LimitPoint::Right(bound)
        } else {
            LimitPoint::Left(bound)
        };
        if let LimitResult::Finite(v) = symbolic_limit(anti, var, lp)
            && v.is_finite()
        {
            return Some(if v.abs() < 1e-14 { 0.0 } else { v });
        }
    }

    // Fallback direct probing around `bound + dir * h`
    let steps = [1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 1e-13];
    let mut vals = Vec::new();
    for &h in &steps {
        env.insert(var.to_string(), bound + dir * h);
        if let Ok(v) = eval(anti, &env)
            && v.is_finite()
        {
            vals.push(v);
        }
    }
    if vals.len() >= 3 {
        let last = vals[vals.len() - 1];
        let prev = vals[vals.len() - 2];
        let prev2 = vals[vals.len() - 3];
        let tol = 1e-7 * (1.0 + last.abs());
        if (last - prev).abs() <= tol && (prev - prev2).abs() <= 100.0 * tol {
            return Some(if last.abs() < 1e-13 { 0.0 } else { last });
        }
    }
    None
}

fn eval_inf_limit(
    expr: &Expr,
    var: &str,
    pos_inf: bool,
    base_vars: &HashMap<String, f64>,
) -> Option<f64> {
    let sign = if pos_inf { 1.0 } else { -1.0 };
    let scales = [10.0, 30.0, 100.0, 300.0, 1e3, 1e5, 1e7, 1e9, 1e11, 1e13, 1e15];
    let mut env = base_vars.clone();
    let mut vals = Vec::new();
    for &s in &scales {
        env.insert(var.to_string(), sign * s);
        match eval(expr, &env) {
            Ok(v) if v.is_finite() => {
                vals.push(v);
                if vals.len() >= 3 {
                    let n = vals.len();
                    let a = vals[n - 3];
                    let b = vals[n - 2];
                    let c = vals[n - 1];
                    let tol = 1e-11 * (1.0 + c.abs());
                    if (c - b).abs() <= tol && (b - a).abs() <= 10.0 * tol {
                        return Some(if c.abs() < 1e-14 { 0.0 } else { c });
                    }
                }
            }
            _ => break,
        }
    }
    if vals.len() >= 3 {
        let n = vals.len();
        let a = vals[n - 3];
        let b = vals[n - 2];
        let c = vals[n - 1];
        let tol = 1e-7 * (1.0 + c.abs());
        if (c - b).abs() <= tol && (b - a).abs() <= 100.0 * tol && (c - b).abs() <= (b - a).abs() + 1e-14 {
            return Some(if c.abs() < 1e-13 { 0.0 } else { c });
        }
    }
    None
}

/// Verify that `anti` is continuous and has no interior poles/branch-cut jumps on `(lower, upper)`
/// by checking `F(x_{k+1}) - F(x_k)` against `gk15_panel` on interior subintervals.
fn verify_ftc_continuity(
    expr: &Expr,
    anti: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> bool {
    let (win_lo, win_hi) = match (lower.is_finite(), upper.is_finite()) {
        (true, true) => {
            let eps = 1e-6 * (upper - lower);
            (lower + eps, upper - eps)
        }
        (true, false) => (lower + 1e-5, lower + 10.0),
        (false, true) => (upper - 10.0, upper - 1e-5),
        (false, false) => (-10.0, 10.0),
    };
    if win_hi <= win_lo {
        return true;
    }

    let n = 12usize;
    let step = (win_hi - win_lo) / (n as f64);
    let mut env = base_vars.clone();
    let mut prev_x = win_lo;
    env.insert(var.to_string(), prev_x);
    let Ok(mut prev_f) = eval(anti, &env) else {
        return false;
    };
    if !prev_f.is_finite() {
        return false;
    }

    for k in 1..=n {
        let cur_x = win_lo + (k as f64) * step;
        env.insert(var.to_string(), cur_x);
        let Ok(cur_f) = eval(anti, &env) else {
            return false;
        };
        if !cur_f.is_finite() {
            return false;
        }
        let delta_f = cur_f - prev_f;
        let Ok((gk_val, gk_err)) = gk15_panel(expr, var, prev_x, cur_x, base_vars) else {
            return false;
        };
        // If GK15 is accurate on this panel, delta_f MUST match gk_val (catches poles & branch-cut jumps!)
        let scale = 1.0 + delta_f.abs().max(gk_val.abs());
        if gk_err <= 1e-3 * scale {
            if (delta_f - gk_val).abs() > 1e-3 * scale + 10.0 * gk_err {
                return false;
            }
        } else {
            // Subdivide once if highly oscillatory or near a singularity
            let mid = 0.5 * (prev_x + cur_x);
            env.insert(var.to_string(), mid);
            let Ok(mid_f) = eval(anti, &env) else {
                return false;
            };
            if !mid_f.is_finite() {
                return false;
            }
            for (xa, xb, fa, fb) in [(prev_x, mid, prev_f, mid_f), (mid, cur_x, mid_f, cur_f)] {
                let Ok((gv, ge)) = gk15_panel(expr, var, xa, xb, base_vars) else {
                    return false;
                };
                let df = fb - fa;
                let sc = 1.0 + df.abs().max(gv.abs());
                if ge <= 1e-2 * sc && (df - gv).abs() > 1e-2 * sc + 10.0 * ge {
                    return false;
                }
            }
        }
        prev_x = cur_x;
        prev_f = cur_f;
    }

    // For infinite limits, also verify integrand decays toward infinity (prevents false FTC on divergent tails)
    if upper.is_infinite() {
        env.insert(var.to_string(), lower.max(0.0) + 1e4);
        if let Ok(tail) = eval(expr, &env)
            && (!tail.is_finite() || tail.abs() > 1.0) {
                return false;
            }
    }
    if lower.is_infinite() {
        env.insert(var.to_string(), upper.min(0.0) - 1e4);
        if let Ok(tail) = eval(expr, &env)
            && (!tail.is_finite() || tail.abs() > 1.0) {
                return false;
            }
    }

    true
}

// ============================================================================
// Numerical Quadrature: Adaptive GK15 + Tanh-Sinh + Exp-Sinh
// ============================================================================

fn numeric_definite_integrate(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64), String> {
    if !lower.is_finite() || !upper.is_finite() {
        // One or two tails starting at a finite point, each written over [a, ∞).
        let (split, both) = match (lower.is_finite(), upper.is_finite()) {
            (true, _) => (lower, false),
            (_, true) => (upper, false),
            _ => (0.0, true),
        };
        let right = || singularities::oscillating_tail(expr, var, split, 1, base_vars);
        let left = || singularities::oscillating_tail(expr, var, split, -1, base_vars);
        let found = match (both, lower.is_finite()) {
            (true, _) => right().zip(left()).map(|(a, b)| {
                let (a, b) = (a?, b?);
                Ok((a.0 + b.0, a.1 + b.1))
            }),
            (false, true) => right(),
            (false, false) => left(),
        };
        if let Some(result) = found {
            return result;
        }
    }
    match (lower.is_finite(), upper.is_finite()) {
        (true, true) => {
            // Try adaptive GK15 first (fast for smooth integrands)
            if let Ok((val, err)) =
                adaptive_gauss_kronrod(expr, var, lower, upper, base_vars, 1e-10, 12)
                && val.is_finite()
                && err <= 1e-8 * (1.0 + val.abs())
            {
                return Ok((val, err));
            }
            // Fallback to Tanh-Sinh double-exponential quadrature (excels at endpoint singularities!)
            tanh_sinh_finite(expr, var, lower, upper, base_vars)
        }
        (true, false) => {
            // [a, +∞) via Exp-Sinh double-exponential quadrature
            exp_sinh_semi_infinite(expr, var, lower, 1.0, base_vars)
        }
        (false, true) => {
            // (-∞, b] via Exp-Sinh double-exponential quadrature
            exp_sinh_semi_infinite(expr, var, upper, -1.0, base_vars)
        }
        (false, false) => {
            // (-∞, +∞) = (-∞, 0] + [0, +∞)
            let (v_neg, e_neg) = exp_sinh_semi_infinite(expr, var, 0.0, -1.0, base_vars)?;
            let (v_pos, e_pos) = exp_sinh_semi_infinite(expr, var, 0.0, 1.0, base_vars)?;
            Ok((v_neg + v_pos, e_neg + e_pos))
        }
    }
}

/// Tanh-Sinh (double-exponential) quadrature on finite `[a, b]`.
/// Integrates algebraic and logarithmic endpoint singularities (`1/sqrt(x)`, `ln(x)`, etc.)
/// to ~1e-11..1e-14 accuracy without evaluating at exact endpoints.
fn tanh_sinh_finite(
    expr: &Expr,
    var: &str,
    a: f64,
    b: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64), String> {
    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    let mut env = base_vars.clone();

    env.insert(var.to_string(), mid);
    let f0 = eval(expr, &env).map_err(|_| "İntegral aralığında tanımsız değer".to_string())?;
    if !f0.is_finite() {
        return Err("İntegral aralığında tekillik".into());
    }

    let mut sum = FRAC_PI_2 * f0;
    let mut h = 1.0_f64;
    let mut prev_est = sum * h * half;

    for level in 1..=7 {
        if level > 1 {
            h *= 0.5;
        }
        let step_k = if level == 1 { 1 } else { 2 };
        let mut k = 1usize;
        let mut tiny_streak = 0u32;
        while k < 2000 {
            let t = (k as f64) * h;
            let s = FRAC_PI_2 * t.sinh();
            if s > 150.0 {
                break;
            }
            let e_neg2s = (-2.0 * s).exp();
            if e_neg2s == 0.0 {
                break;
            }
            let denom = 1.0 + e_neg2s;
            // 1 - tanh(s) = 2 * e^{-2s} / (1 + e^{-2s}), preserves full precision near endpoints!
            let one_minus_u = 2.0 * e_neg2s / denom;
            let x_hi = b - half * one_minus_u;
            let x_lo = a + half * one_minus_u;
            if x_hi >= b && x_lo <= a {
                break;
            }
            // Weight w(t) = (pi/2) * cosh(t) / cosh^2(s) = 2*pi * cosh(t) * e^{-2s} / (1 + e^{-2s})^2
            let w = (2.0 * std::f64::consts::PI * t.cosh() * e_neg2s) / (denom * denom);
            if w == 0.0 || !w.is_finite() {
                break;
            }
            let mut pair = 0.0;
            if x_hi < b {
                env.insert(var.to_string(), x_hi);
                if let Ok(v) = eval(expr, &env)
                    && v.is_finite()
                {
                    pair += v;
                } else {
                    return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
                }
            }
            if x_lo > a {
                env.insert(var.to_string(), x_lo);
                if let Ok(v) = eval(expr, &env)
                    && v.is_finite()
                {
                    pair += v;
                } else {
                    return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
                }
            }
            let term = w * pair;
            sum += term;
            if term.abs() <= 1e-16 * sum.abs().max(1.0) {
                tiny_streak += 1;
                if tiny_streak >= 4 {
                    break;
                }
            } else {
                tiny_streak = 0;
            }
            k += step_k;
        }
        let est = sum * h * half;
        if !est.is_finite() {
            return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
        }
        let err = (est - prev_est).abs();
        if level >= 3 && err <= 1e-9 * (1.0 + est.abs()) {
            return Ok((est, err));
        }
        prev_est = est;
    }

    Err("İntegralin yakınsaklığı hakkında karar verilemedi".into())
}

/// Exp-Sinh double-exponential quadrature on `[origin, +∞)` (`dir = +1.0`)
/// or `(-∞, origin]` (`dir = -1.0`):
/// `x = origin + dir * exp(pi/2 * sinh(t))`, `|dx/dt| = (pi/2) * cosh(t) * exp(pi/2 * sinh(t))`.
pub(super) fn exp_sinh_semi_infinite(
    expr: &Expr,
    var: &str,
    origin: f64,
    dir: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64), String> {
    let mut env = base_vars.clone();

    // t = 0: x = origin + dir * 1.0, weight = pi/2
    env.insert(var.to_string(), origin + dir);
    let f0 = eval(expr, &env).map_err(|_| "Genelleştirilmiş integral değerlendirilemedi".to_string())?;
    if !f0.is_finite() {
        return Err("İntegral aralığında tekillik".into());
    }

    let mut sum = FRAC_PI_2 * f0;
    let mut h = 1.0_f64;
    let mut prev_est = sum * h;
    let mut prev_err = f64::INFINITY;

    for level in 1..=7 {
        if level > 1 {
            h *= 0.5;
        }
        let step_k = if level == 1 { 1 } else { 2 };

        // Positive t -> x -> ±∞
        let mut k = 1usize;
        let mut tiny_streak = 0u32;
        while k < 1500 {
            let t = (k as f64) * h;
            let s = FRAC_PI_2 * t.sinh();
            if s > 80.0 {
                break;
            }
            let es = s.exp();
            let x = origin + dir * es;
            let w = FRAC_PI_2 * t.cosh() * es;
            if !w.is_finite() || !x.is_finite() {
                break;
            }
            env.insert(var.to_string(), x);
            match eval(expr, &env) {
                Ok(v) if v.is_finite() => {
                    let term = w * v;
                    if !term.is_finite() {
                        return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
                    }
                    sum += term;
                    if term.abs() <= 1e-16 * sum.abs().max(1.0) {
                        tiny_streak += 1;
                        if tiny_streak >= 4 {
                            break;
                        }
                    } else {
                        tiny_streak = 0;
                    }
                }
                _ => {
                    // Far-tail overflow inside a decaying expression (e.g. 1/(1+x^4) at x > 1e80,
                    // x/(e^x - 1) once e^x overflows) after the terms have already died out.
                    if es > 1e12 || tiny_streak > 0 || es > 600.0 {
                        break;
                    }
                    return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
                }
            }
            k += step_k;
        }

        // Negative t -> x -> origin (handles endpoint singularities at origin!)
        let mut k = 1usize;
        let mut tiny_streak = 0u32;
        while k < 1500 {
            let t = (k as f64) * h;
            let s = FRAC_PI_2 * t.sinh();
            if s > 36.0 {
                break;
            }
            let es = (-s).exp();
            let x = origin + dir * es;
            let w = FRAC_PI_2 * t.cosh() * es;
            if w == 0.0 || x == origin {
                break;
            }
            env.insert(var.to_string(), x);
            match eval(expr, &env) {
                Ok(v) if v.is_finite() => {
                    let term = w * v;
                    if !term.is_finite() {
                        return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
                    }
                    sum += term;
                    if term.abs() <= 1e-16 * sum.abs().max(1.0) {
                        tiny_streak += 1;
                        if tiny_streak >= 4 {
                            break;
                        }
                    } else {
                        tiny_streak = 0;
                    }
                }
                _ => return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into()),
            }
            k += step_k;
        }

        let est = sum * h;
        if !est.is_finite() {
            return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
        }
        let err = (est - prev_est).abs();
        if level >= 3 && err <= 1e-8 * (1.0 + est.abs()) {
            return Ok((est, err));
        }
        if level >= 5 && err > prev_err * 100.0 && err > 1.0 {
            return Err("İntegralin yakınsaklığı hakkında karar verilemedi".into());
        }
        prev_est = est;
        prev_err = err;
    }

    Err("İntegralin yakınsaklığı hakkında karar verilemedi".into())
}

/// 15-point Gauss-Kronrod (G7-K15) quadrature on `[a, b]`.
pub(super) fn gk15_panel(
    expr: &Expr,
    var: &str,
    a: f64,
    b: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64), String> {
    const XGK: [f64; 8] = [
        0.0000000000000000,
        0.2077849550078985,
        0.4058451513773972,
        0.5860872354676911,
        0.7415311855993944,
        0.8648644233597691,
        0.9491079123427585,
        0.9914553711208126,
    ];
    const WGK: [f64; 8] = [
        0.2094821410847278,
        0.2044329400752989,
        0.1903505780647854,
        0.1690047266392679,
        0.1406532597155259,
        0.1047900103222502,
        0.0630920926299785,
        0.0229353220105292,
    ];
    const WG7: [f64; 4] = [
        0.4179591836734694,
        0.3818300505051189,
        0.2797053914892767,
        0.1294849661688697,
    ];

    let mid = 0.5 * (a + b);
    let half = 0.5 * (b - a);
    let mut local = base_vars.clone();

    local.insert(var.to_string(), mid);
    let f_mid = eval(expr, &local)?;
    if !f_mid.is_finite() {
        return Err("İntegral aralığında tanımsız değer".into());
    }

    let mut res_k = WGK[0] * f_mid;
    let mut res_g = WG7[0] * f_mid;

    for j in 1..8 {
        let dx = half * XGK[j];
        local.insert(var.to_string(), mid - dx);
        let f1 = eval(expr, &local)?;
        local.insert(var.to_string(), mid + dx);
        let f2 = eval(expr, &local)?;
        let fsum = if f1.is_finite() && f2.is_finite() {
            f1 + f2
        } else {
            return Err("İntegral aralığında tekillik".into());
        };
        res_k += WGK[j] * fsum;
        if j % 2 == 0 {
            res_g += WG7[j / 2] * fsum;
        }
    }

    let k_val = res_k * half;
    let g_val = res_g * half;
    let err = (k_val - g_val).abs();
    Ok((k_val, err))
}

fn adaptive_gauss_kronrod(
    expr: &Expr,
    var: &str,
    a: f64,
    b: f64,
    base_vars: &HashMap<String, f64>,
    tol: f64,
    depth: u8,
) -> Result<(f64, f64), String> {
    let (val, err) = gk15_panel(expr, var, a, b, base_vars)?;
    if depth == 0 || err <= tol.max(1e-13 * val.abs()) {
        return Ok((val, err));
    }
    let mid = 0.5 * (a + b);
    let (v1, e1) = adaptive_gauss_kronrod(expr, var, a, mid, base_vars, tol * 0.5, depth - 1)?;
    let (v2, e2) = adaptive_gauss_kronrod(expr, var, mid, b, base_vars, tol * 0.5, depth - 1)?;
    Ok((v1 + v2, e1 + e2))
}

/// Analytic integrals that can alias a fixed quadrature grid or have a
/// non-smooth interior point. Split the real power at its zero explicitly.
fn integrate_affine_kernel(e: &Expr, x: &str, lo: f64, hi: f64) -> Option<f64> {
    use Expr::*;
    if let Call(f, u) = e
        && matches!(f.as_str(), "sin" | "cos")
    {
        let (a, b) = as_linear_in(u, x)?;
        if a == 0. {
            return None;
        }
        let middle = a * (lo / 2. + hi / 2.) + b;
        let value = if f == "sin" {
            middle.sin()
        } else {
            middle.cos()
        };
        return Some(2. * value * (a * (hi - lo) / 2.).sin() / a);
    }
    let (base, r) = match e {
        Pow(base, p) => (base, crate::eval_exact_rational(p, &HashMap::new())?),
        Div(one, d) if **one == Num(1.) => {
            let Pow(base, p) = &**d else {
                return None;
            };
            (base, -crate::eval_exact_rational(p, &HashMap::new())?)
        }
        _ => return None,
    };
    let q = (r + crate::Rational::from_int(1))?.to_f64();
    if q <= 0. || q >= 1. {
        return None;
    }
    let (u, abs) = match &**base {
        Abs(a) => (a.as_ref(), true),
        Call(f, a) if f == "abs" => (a.as_ref(), true),
        a => (a, false),
    };
    let (a, b) = as_linear_in(u, x)?;
    if a == 0. {
        return None;
    }
    let (l, h) = (a * lo + b, a * hi + b);
    if l.min(h) > 0. || l.max(h) < 0. || (!abs && l.min(h) < 0. && r.den % 2 == 0) {
        return None;
    }
    let primitive = |t: f64| {
        let sign = if t < 0. && (abs || r.num % 2 == 0) {
            -1.
        } else {
            1.
        };
        sign * t.abs().powf(q) / q
    };
    Some((primitive(h) - primitive(l)) / a)
}
