#![allow(
    // Dense numeric kernels index several arrays in lock-step; recursive symbolic helpers
    // thread context through many parameters.
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::only_used_in_recursion,
    clippy::question_mark
)]
use super::*;
use super::integration_table::{as_linear_f64, as_quadratic_in, nice_num, scale_by_const};
use crate::simplify_algebraic;

/// Stage 6: Algebraic & radical integration:
/// 1. Direct closed forms for quadratic radicals `sqrt(A*x^2 + B*x + C)` and `1/sqrt(...)`
///    (completing the square -> arcsin, asinh, ln|u + sqrt(u^2 - a^2)| — full domain!)
/// 2. `(p*x + q) * sqrt(Q)`, `(p*x + q) / sqrt(Q)`, `x^n * sqrt(Q)`, `x^n / sqrt(Q)`
/// 3. `1 / ((p*x + q) * sqrt(Q))` (standard closed forms + Euler fallback)
/// 4. Rational substitution `t = sqrt(a*x + b)` for rational functions of `x` and `sqrt(a*x + b)`
/// 5. Euler substitutions (1st, 2nd, 3rd) for general rational functions of `x` and `sqrt(A*x^2 + B*x + C)`
pub(super) fn try_radical_integrate(expr: &Expr, var: &str, depth: u8) -> Option<(Expr, &'static str)> {
    // 1. Direct sqrt(Q(x)) where Q(x) = A*x^2 + B*x + C, A != 0
    if let Expr::Call(name, arg) = expr
        && name == "sqrt"
        && let Some((a, b, c)) = as_quadratic_in(arg, var)
        && a.abs() > 1e-12
    {
        return integrate_sqrt_quad(a, b, c, var).map(|e| (e, "Karekök integrali (tam kare)"));
    }

    // 2. Direct 1 / sqrt(Q(x)) or (p*x + q) / sqrt(Q(x)) or P(x) / sqrt(Q(x))
    if let Expr::Div(num, den) = expr {
        if let Some((q_expr, a, b, c)) = match_sqrt_quad(den, var)
            && let Some(res) = integrate_poly_over_sqrt_quad(num, &q_expr, a, b, c, var, depth) {
                return Some((res, "Karekök integrali (tam kare)"));
            }
        // Check 1 / ((p*x + q) * sqrt(Q(x))) — direct forms & Euler substitution
        if let Some(res) = try_linear_times_sqrt_quad_denom(num, den, var) {
            return Some((res, "Karekök integrali (cebirsel)"));
        }
    }

    // 3. Direct P(x) * sqrt(Q(x))
    if let Expr::Mul(l, r) = expr {
        if let Some((q_expr, a, b, c)) = match_sqrt_quad(r, var)
            && let Some(res) = integrate_poly_times_sqrt_quad(l, &q_expr, a, b, c, var, depth) {
                return Some((res, "Karekök integrali (tam kare)"));
            }
        if let Some((q_expr, a, b, c)) = match_sqrt_quad(l, var)
            && let Some(res) = integrate_poly_times_sqrt_quad(r, &q_expr, a, b, c, var, depth) {
                return Some((res, "Karekök integrali (tam kare)"));
            }
    }

    // 4. Rational function of x and a single linear radical sqrt(a*x + b): t = sqrt(a*x + b)
    if let Some(rad_arg) = find_unique_linear_sqrt(expr, var)
        && let Some(res) = try_linear_sqrt_substitution(expr, &rad_arg, var, depth) {
            return Some((res, "Köklü rasyonel dönüşüm (t = √(ax+b))"));
        }

    // 5. General rational function of x and a single quadratic radical sqrt(A*x^2 + B*x + C):
    //    Euler substitutions (1st when A > 0, 2nd when C > 0, 3rd when Δ > 0)
    if let Some((rad_arg, a, b, c)) = find_unique_quad_sqrt(expr, var)
        && let Some(res) = try_euler_substitution(expr, &rad_arg, a, b, c, var, depth) {
            return Some((res, "Euler dönüşümü"));
        }

    None
}

fn match_sqrt_quad(expr: &Expr, var: &str) -> Option<(Expr, f64, f64, f64)> {
    let Expr::Call(name, arg) = expr else {
        return None;
    };
    if name != "sqrt" {
        return None;
    }
    let (a, b, c) = as_quadratic_in(arg, var)?;
    if a.abs() < 1e-12 {
        return None;
    }
    Some((arg.as_ref().clone(), a, b, c))
}

fn shifted_var(var: &str, h: f64) -> Expr {
    if h.abs() < 1e-13 {
        Expr::Var(var.into())
    } else if h > 0.0 {
        Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(h)))
    } else {
        Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(-h)))
    }
}

fn quad_expr(a: f64, b: f64, c: f64, var: &str) -> Expr {
    let mut e = scale_by_const(
        Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(2.0))),
        a,
    );
    if b.abs() > 1e-13 {
        let bx = scale_by_const(Expr::Var(var.into()), b.abs());
        e = if b > 0.0 {
            Expr::Add(Box::new(e), Box::new(bx))
        } else {
            Expr::Sub(Box::new(e), Box::new(bx))
        };
    }
    if c.abs() > 1e-13 {
        e = if c > 0.0 {
            Expr::Add(Box::new(e), Box::new(nice_num(c)))
        } else {
            Expr::Sub(Box::new(e), Box::new(nice_num(-c)))
        };
    }
    e
}

/// Integrate `1 / sqrt(A*x^2 + B*x + C)` with `A != 0` by completing the square:
/// `A*x^2 + B*x + C = A * ((x + h)^2 + k)` where `h = B/(2A)`, `k = C/A - h^2`.
fn integrate_inv_sqrt_quad(a: f64, b: f64, c: f64, var: &str) -> Option<Expr> {
    let h = b / (2.0 * a);
    let k = c / a - h * h;
    let u = shifted_var(var, h);

    if a > 0.0 {
        let sqrt_a = a.sqrt();
        // 1 / (sqrt(A) * sqrt(u^2 + k))
        let anti_u = if k.abs() < 1e-13 {
            // 1 / |u| -> sign(u) * ln|u|
            Expr::Mul(
                Box::new(Expr::Call("sign".into(), Box::new(u.clone()))),
                Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(u))))),
            )
        } else if k > 0.0 {
            // 1 / sqrt(u^2 + d^2) -> asinh(u / d)
            let d = k.sqrt();
            Expr::Call(
                "asinh".into(),
                Box::new(Expr::Div(Box::new(u), Box::new(nice_num(d)))),
            )
        } else {
            // 1 / sqrt(u^2 - d^2) -> ln|u + sqrt(u^2 - d^2)| (valid for BOTH u > d and u < -d!)
            let d2 = -k;
            let rad = Expr::Call(
                "sqrt".into(),
                Box::new(Expr::Sub(
                    Box::new(Expr::Pow(Box::new(u.clone()), Box::new(Expr::Num(2.0)))),
                    Box::new(nice_num(d2)),
                )),
            );
            Expr::Call(
                "ln".into(),
                Box::new(Expr::Abs(Box::new(Expr::Add(Box::new(u), Box::new(rad))))),
            )
        };
        Some(scale_by_const(anti_u, 1.0 / sqrt_a))
    } else {
        // A < 0: A*x^2 + B*x + C = |A| * (d^2 - u^2) where d^2 = -k must be > 0 for real domain
        let abs_a = -a;
        let d2 = -k;
        if d2 <= 1e-13 {
            return None; // No real domain
        }
        let d = d2.sqrt();
        let anti_u = Expr::Call(
            "arcsin".into(),
            Box::new(Expr::Div(Box::new(u), Box::new(nice_num(d)))),
        );
        Some(scale_by_const(anti_u, 1.0 / abs_a.sqrt()))
    }
}

/// Integrate `sqrt(A*x^2 + B*x + C)` with `A != 0`:
/// `∫ sqrt(Q(x)) dx = ((2Ax + B)/(4A)) * sqrt(Q(x)) + (4AC - B^2)/(8A) * ∫ 1/sqrt(Q(x)) dx`
fn integrate_sqrt_quad(a: f64, b: f64, c: f64, var: &str) -> Option<Expr> {
    let h = b / (2.0 * a);
    let u = shifted_var(var, h);
    let q = quad_expr(a, b, c, var);
    let sqrt_q = Expr::Call("sqrt".into(), Box::new(q));

    // Check real domain when A < 0
    let k = c / a - h * h;
    if a < 0.0 && k >= -1e-13 {
        return None;
    }

    let first = Expr::Mul(
        Box::new(scale_by_const(u, 0.5)),
        Box::new(sqrt_q),
    );
    let c_coeff = (4.0 * a * c - b * b) / (8.0 * a);
    if c_coeff.abs() < 1e-13 {
        return Some(first);
    }
    let inv_part = integrate_inv_sqrt_quad(a, b, c, var)?;
    Some(Expr::Add(
        Box::new(first),
        Box::new(scale_by_const(inv_part, c_coeff)),
    ))
}

/// Integrate `P(x) / sqrt(Q(x))` where `P(x)` is a polynomial of degree <= 4.
/// Uses linear decomposition for deg <= 1 and algebraic reduction for deg >= 2.
fn integrate_poly_over_sqrt_quad(
    num: &Expr,
    q_expr: &Expr,
    a: f64,
    b: f64,
    c: f64,
    var: &str,
    _depth: u8,
) -> Option<Expr> {
    // Check polynomial coefficients up to degree 4
    let coeffs = extract_poly_f64_coeffs(num, var, 4)?;
    let deg = coeffs.len().saturating_sub(1);

    // Reduction for degree <= 4:
    // ∫ P(x) / sqrt(Q(x)) dx = R(x) * sqrt(Q(x)) + K * ∫ 1/sqrt(Q(x)) dx
    // where deg(R) = deg(P) - 1.
    // Differentiation identity:
    // d/dx [ R(x) * sqrt(Q) ] = (R'(x) * Q(x) + 1/2 * R(x) * Q'(x)) / sqrt(Q)
    // Match coefficients from highest degree down!
    if deg == 0 {
        let k0 = coeffs.first().copied().unwrap_or(0.0);
        if k0.abs() < 1e-14 {
            return Some(Expr::Num(0.0));
        }
        return integrate_inv_sqrt_quad(a, b, c, var).map(|e| scale_by_const(e, k0));
    }

    let mut rem = coeffs;
    let mut r_coeffs = vec![0.0_f64; deg]; // deg(R) = deg - 1
    // Leading term of (R'*Q + 0.5*R*Q') for R = r_k x^k:
    // Q = a x^2 + b x + c, Q' = 2a x + b
    // (k * r_k * x^(k-1)) * (a x^2 + b x + c) + 0.5 * r_k * x^k * (2a x + b)
    // = r_k * [ (k + 1) * a * x^(k+1) + (k + 0.5) * b * x^k + k * c * x^(k-1) ]
    for k in (0..deg).rev() {
        let target_deg = k + 1;
        let p_top = rem[target_deg];
        let rk = p_top / (((k + 1) as f64) * a);
        r_coeffs[k] = rk;
        rem[target_deg] -= rk * ((k + 1) as f64) * a;
        rem[k] -= rk * ((k as f64) + 0.5) * b;
        if k >= 1 {
            rem[k - 1] -= rk * (k as f64) * c;
        }
    }

    let k_const = rem[0];
    let mut parts: Vec<Expr> = Vec::new();
    if let Some(r_expr) = poly_f64_to_expr(&r_coeffs, var) {
        parts.push(Expr::Mul(
            Box::new(r_expr),
            Box::new(Expr::Call("sqrt".into(), Box::new(q_expr.clone()))),
        ));
    }
    if k_const.abs() > 1e-13 {
        let inv = integrate_inv_sqrt_quad(a, b, c, var)?;
        parts.push(scale_by_const(inv, k_const));
    }
    if parts.is_empty() {
        return Some(Expr::Num(0.0));
    }
    parts
        .into_iter()
        .reduce(|x, y| Expr::Add(Box::new(x), Box::new(y)))
}

/// Integrate `P(x) * sqrt(Q(x))` = `(P(x) * Q(x)) / sqrt(Q(x))` for deg(P) <= 2!
fn integrate_poly_times_sqrt_quad(
    poly_expr: &Expr,
    q_expr: &Expr,
    a: f64,
    b: f64,
    c: f64,
    var: &str,
    depth: u8,
) -> Option<Expr> {
    let p_coeffs = extract_poly_f64_coeffs(poly_expr, var, 2)?;
    // Multiply P(x) * Q(x)
    let q_coeffs = [c, b, a];
    let mut prod = vec![0.0_f64; p_coeffs.len() + 2];
    for (i, &pc) in p_coeffs.iter().enumerate() {
        for (j, &qc) in q_coeffs.iter().enumerate() {
            prod[i + j] += pc * qc;
        }
    }
    let prod_expr = poly_f64_to_expr(&prod, var).unwrap_or(Expr::Num(0.0));
    integrate_poly_over_sqrt_quad(&prod_expr, q_expr, a, b, c, var, depth)
}

/// Closed forms for `c / (x * sqrt(a^2 - x^2))`, `c / (x * sqrt(x^2 + a^2))`, `c / (x * sqrt(x^2 - a^2))`
/// (valid across the entire real domain, including negative x!).
fn try_linear_times_sqrt_quad_denom(num: &Expr, den: &Expr, var: &str) -> Option<Expr> {
    if contains_var_calc(num, var) {
        return None;
    }
    let c_num = eval(num, &HashMap::new()).ok()?;
    let Expr::Mul(f1, f2) = den else {
        return None;
    };
    let (lin, q_expr, a, b, c) = if let Some((qe, a, b, c)) = match_sqrt_quad(f2, var) {
        (f1.as_ref(), qe, a, b, c)
    } else if let Some((qe, a, b, c)) = match_sqrt_quad(f1, var) {
        (f2.as_ref(), qe, a, b, c)
    } else {
        return None;
    };
    let (p, q0) = as_linear_f64(lin, var)?;
    if p.abs() < 1e-12 || q0.abs() > 1e-12 || b.abs() > 1e-12 {
        // Non-centered cases handled by Euler substitution below!
        return None;
    }
    let x = Expr::Var(var.into());
    let sqrt_q = Expr::Call("sqrt".into(), Box::new(q_expr));
    let scale = c_num / p;

    if a < 0.0 && c > 0.0 {
        // 1 / (x * sqrt(c - |a|*x^2)) = -1/sqrt(c) * ln|(sqrt(c) + sqrt(c - |a|*x^2)) / x|
        let sc = c.sqrt();
        let arg = Expr::Div(
            Box::new(Expr::Add(Box::new(nice_num(sc)), Box::new(sqrt_q))),
            Box::new(x),
        );
        return Some(scale_by_const(
            Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(arg)))),
            -scale / sc,
        ));
    }
    if a > 0.0 && c > 0.0 {
        // 1 / (x * sqrt(a*x^2 + c)) = -1/sqrt(c) * ln|(sqrt(c) + sqrt(a*x^2 + c)) / x|
        let sc = c.sqrt();
        let arg = Expr::Div(
            Box::new(Expr::Add(Box::new(nice_num(sc)), Box::new(sqrt_q))),
            Box::new(x),
        );
        return Some(scale_by_const(
            Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(arg)))),
            -scale / sc,
        ));
    }
    if a > 0.0 && c < 0.0 {
        // 1 / (x * sqrt(a*x^2 - |c|)) = 1/sqrt(|c|) * arctan(sqrt(a*x^2 - |c|) / sqrt(|c|))
        // Exact for BOTH x > sqrt(|c|/a) AND x < -sqrt(|c|/a)!
        let sc = (-c).sqrt();
        let arg = Expr::Div(Box::new(sqrt_q), Box::new(nice_num(sc)));
        return Some(scale_by_const(
            Expr::Call("arctan".into(), Box::new(arg)),
            scale / sc,
        ));
    }
    None
}

// ============================================================================
// Rational Substitution for sqrt(a*x + b)
// ============================================================================

/// Find a unique linear radical `sqrt(a*x + b)` if `expr` is otherwise a rational function of `x` and it.
fn find_unique_linear_sqrt(expr: &Expr, var: &str) -> Option<Expr> {
    let mut found: Option<Expr> = None;
    fn walk(e: &Expr, var: &str, found: &mut Option<Expr>) -> bool {
        if !contains_var_calc(e, var) {
            return true;
        }
        match e {
            Expr::Var(v) if v == var => true,
            Expr::Neg(a) => walk(a, var, found),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                walk(a, var, found) && walk(b, var, found)
            }
            Expr::Pow(base, exp) => {
                if contains_var_calc(exp, var) {
                    return false;
                }
                let Ok(ev) = eval(exp, &HashMap::new()) else {
                    return false;
                };
                if (ev - ev.round()).abs() < 1e-12 && ev.abs() <= 6.0 {
                    walk(base, var, found)
                } else {
                    false
                }
            }
            Expr::Call(name, arg) if name == "sqrt" => {
                let Some((a, _)) = as_linear_f64(arg, var) else {
                    return false;
                };
                if a.abs() < 1e-12 {
                    return false;
                }
                match found {
                    None => {
                        *found = Some(arg.as_ref().clone());
                        true
                    }
                    Some(prev) => prev == arg.as_ref(),
                }
            }
            _ => false,
        }
    }
    if walk(expr, var, &mut found) {
        found
    } else {
        None
    }
}

fn try_linear_sqrt_substitution(expr: &Expr, rad_arg: &Expr, var: &str, depth: u8) -> Option<Expr> {
    let (a, b) = as_linear_f64(rad_arg, var)?;
    if a.abs() < 1e-12 {
        return None;
    }
    let dummy = "__rad_t";
    let t = Expr::Var(dummy.into());
    // t = sqrt(a*x + b) => x = (t^2 - b) / a, dx = (2*t / a) dt
    let t2 = Expr::Pow(Box::new(t.clone()), Box::new(Expr::Num(2.0)));
    let x_of_t = Expr::Div(
        Box::new(Expr::Sub(Box::new(t2), Box::new(nice_num(b)))),
        Box::new(nice_num(a)),
    );
    let dx_dt = Expr::Div(
        Box::new(Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(t.clone()))),
        Box::new(nice_num(a)),
    );

    let sqrt_target = Expr::Call("sqrt".into(), Box::new(rad_arg.clone()));
    let replaced = replace_expr_and_var(expr, &sqrt_target, &t, var, &x_of_t);
    let integrand_t = simplify_algebraic(&Expr::Mul(Box::new(replaced), Box::new(dx_dt)));
    // Normalize rational expression in t into a single P(t)/Q(t) fraction!
    let (num_t, den_t) = combine_rational(&integrand_t)?;
    let combined = Expr::Div(Box::new(num_t), Box::new(den_t));
    let (anti_t, _) = super::integration_rational::try_rational_integrate(&combined, dummy)
        .or_else(|| super::integration::integrate_staged(&combined, dummy, depth + 1).ok())?;
    Some(substitute(&anti_t, dummy, &sqrt_target))
}

// ============================================================================
// Euler Substitutions for Rational Functions of x and sqrt(A*x^2 + B*x + C)
// ============================================================================

fn find_unique_quad_sqrt(expr: &Expr, var: &str) -> Option<(Expr, f64, f64, f64)> {
    let mut found: Option<(Expr, f64, f64, f64)> = None;
    fn walk(e: &Expr, var: &str, found: &mut Option<(Expr, f64, f64, f64)>) -> bool {
        if !contains_var_calc(e, var) {
            return true;
        }
        match e {
            Expr::Var(v) if v == var => true,
            Expr::Neg(a) => walk(a, var, found),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                walk(a, var, found) && walk(b, var, found)
            }
            Expr::Pow(base, exp) => {
                if contains_var_calc(exp, var) {
                    return false;
                }
                let Ok(ev) = eval(exp, &HashMap::new()) else {
                    return false;
                };
                if (ev - ev.round()).abs() < 1e-12 && ev.abs() <= 4.0 {
                    walk(base, var, found)
                } else {
                    false
                }
            }
            Expr::Call(name, arg) if name == "sqrt" => {
                let Some((a, b, c)) = as_quadratic_in(arg, var) else {
                    return false;
                };
                if a.abs() < 1e-12 {
                    return false;
                }
                match found {
                    None => {
                        *found = Some((arg.as_ref().clone(), a, b, c));
                        true
                    }
                    Some((prev, _, _, _)) => prev == arg.as_ref(),
                }
            }
            _ => false,
        }
    }
    if walk(expr, var, &mut found) {
        found
    } else {
        None
    }
}

fn try_euler_substitution(
    expr: &Expr,
    rad_arg: &Expr,
    a: f64,
    b: f64,
    c: f64,
    var: &str,
    depth: u8,
) -> Option<Expr> {
    let dummy = "__euler_t";
    let t = Expr::Var(dummy.into());
    let t2 = Expr::Pow(Box::new(t.clone()), Box::new(Expr::Num(2.0)));
    let sqrt_target = Expr::Call("sqrt".into(), Box::new(rad_arg.clone()));

    let (x_of_t, rad_of_t, dx_dt, t_of_x) = if a > 0.0 {
        // 1st Euler substitution: sqrt(a*x^2 + b*x + c) = t - sqrt(a)*x
        // x = (t^2 - c) / (b + 2*sqrt(a)*t)
        // sqrt(...) = (sqrt(a)*t^2 + b*t + sqrt(a)*c) / (b + 2*sqrt(a)*t)
        // dx/dt = 2 * (sqrt(a)*t^2 + b*t + sqrt(a)*c) / (b + 2*sqrt(a)*t)^2
        let sa = a.sqrt();
        let den = Expr::Add(
            Box::new(nice_num(b)),
            Box::new(scale_by_const(t.clone(), 2.0 * sa)),
        );
        let x_t = Expr::Div(
            Box::new(Expr::Sub(Box::new(t2.clone()), Box::new(nice_num(c)))),
            Box::new(den.clone()),
        );
        let rad_num = Expr::Add(
            Box::new(Expr::Add(
                Box::new(scale_by_const(t2.clone(), sa)),
                Box::new(scale_by_const(t.clone(), b)),
            )),
            Box::new(nice_num(sa * c)),
        );
        let rad_t = Expr::Div(Box::new(rad_num.clone()), Box::new(den.clone()));
        let dx_t = Expr::Div(
            Box::new(Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(rad_num))),
            Box::new(Expr::Pow(Box::new(den), Box::new(Expr::Num(2.0)))),
        );
        let t_x = Expr::Add(
            Box::new(sqrt_target.clone()),
            Box::new(scale_by_const(Expr::Var(var.into()), sa)),
        );
        (x_t, rad_t, dx_t, t_x)
    } else if c > 0.0 {
        // 2nd Euler substitution: sqrt(a*x^2 + b*x + c) = x*t + sqrt(c)
        // x = (2*sqrt(c)*t - b) / (a - t^2)
        // sqrt(...) = (sqrt(c)*t^2 - b*t + a*sqrt(c)) / (a - t^2)
        // dx/dt = 2 * (sqrt(c)*t^2 - b*t + a*sqrt(c)) / (a - t^2)^2
        let sc = c.sqrt();
        let den = Expr::Sub(Box::new(nice_num(a)), Box::new(t2.clone()));
        let x_t = Expr::Div(
            Box::new(Expr::Sub(
                Box::new(scale_by_const(t.clone(), 2.0 * sc)),
                Box::new(nice_num(b)),
            )),
            Box::new(den.clone()),
        );
        let rad_num = Expr::Add(
            Box::new(Expr::Sub(
                Box::new(scale_by_const(t2.clone(), sc)),
                Box::new(scale_by_const(t.clone(), b)),
            )),
            Box::new(nice_num(a * sc)),
        );
        let rad_t = Expr::Div(Box::new(rad_num.clone()), Box::new(den.clone()));
        let dx_t = Expr::Div(
            Box::new(Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(rad_num))),
            Box::new(Expr::Pow(Box::new(den), Box::new(Expr::Num(2.0)))),
        );
        let t_x = Expr::Div(
            Box::new(Expr::Sub(Box::new(sqrt_target.clone()), Box::new(nice_num(sc)))),
            Box::new(Expr::Var(var.into())),
        );
        (x_t, rad_t, dx_t, t_x)
    } else {
        // 3rd Euler substitution: a*x^2 + b*x + c = a*(x - r1)*(x - r2) with real roots r1 < r2
        let disc = b * b - 4.0 * a * c;
        if disc <= 1e-12 {
            return None;
        }
        let sd = disc.sqrt();
        let r1 = (-b + sd) / (2.0 * a);
        let r2 = (-b - sd) / (2.0 * a);
        // sqrt(a*(x - r1)*(x - r2)) = (x - r1) * t => a*(x - r2) = (x - r1)*t^2
        // x = (a*r2 - r1*t^2) / (a - t^2)
        // x - r1 = a*(r2 - r1) / (a - t^2)
        // dx/dt = 2*a*(r2 - r1)*t / (a - t^2)^2
        let den = Expr::Sub(Box::new(nice_num(a)), Box::new(t2.clone()));
        let x_t = Expr::Div(
            Box::new(Expr::Sub(
                Box::new(nice_num(a * r2)),
                Box::new(scale_by_const(t2.clone(), r1)),
            )),
            Box::new(den.clone()),
        );
        let rad_t = Expr::Div(
            Box::new(scale_by_const(t.clone(), a * (r2 - r1))),
            Box::new(den.clone()),
        );
        let dx_t = Expr::Div(
            Box::new(scale_by_const(t.clone(), 2.0 * a * (r2 - r1))),
            Box::new(Expr::Pow(Box::new(den), Box::new(Expr::Num(2.0)))),
        );
        let t_x = Expr::Div(
            Box::new(sqrt_target.clone()),
            Box::new(Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(r1)))),
        );
        (x_t, rad_t, dx_t, t_x)
    };

    let replaced = replace_expr_and_var(expr, &sqrt_target, &rad_of_t, var, &x_of_t);
    let integrand_t = Expr::Mul(Box::new(replaced), Box::new(dx_dt));
    let (num_t, den_t) = combine_rational(&integrand_t)?;
    let combined = Expr::Div(Box::new(num_t), Box::new(den_t));
    let (anti_t, _) = super::integration_rational::try_rational_integrate(&combined, dummy)
        .or_else(|| super::integration::integrate_staged(&combined, dummy, depth + 1).ok())?;
    Some(substitute(&anti_t, dummy, &t_of_x))
}

/// Replace occurrences of `target` with `target_rep` and `Var(var)` with `var_rep`.
fn replace_expr_and_var(
    expr: &Expr,
    target: &Expr,
    target_rep: &Expr,
    var: &str,
    var_rep: &Expr,
) -> Expr {
    if expr == target {
        return target_rep.clone();
    }
    match expr {
        Expr::Var(v) if v == var => var_rep.clone(),
        Expr::Neg(a) => Expr::Neg(Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep)),
            Box::new(replace_expr_and_var(b, target, target_rep, var, var_rep)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep)),
            Box::new(replace_expr_and_var(b, target, target_rep, var, var_rep)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep)),
            Box::new(replace_expr_and_var(b, target, target_rep, var, var_rep)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep)),
            Box::new(replace_expr_and_var(b, target, target_rep, var, var_rep)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep)),
            Box::new(replace_expr_and_var(b, target, target_rep, var, var_rep)),
        ),
        Expr::Call(n, a) => Expr::Call(
            n.clone(),
            Box::new(replace_expr_and_var(a, target, target_rep, var, var_rep)),
        ),
        other => other.clone(),
    }
}

/// Put a nested rational expression into a single `(numerator, denominator)` pair of polynomial expressions.
pub(super) fn combine_rational(expr: &Expr) -> Option<(Expr, Expr)> {
    match expr {
        Expr::Num(_) | Expr::Var(_) | Expr::ExactInt(_) => Some((expr.clone(), Expr::Num(1.0))),
        Expr::Neg(a) => {
            let (n, d) = combine_rational(a)?;
            Some((Expr::Neg(Box::new(n)), d))
        }
        Expr::Add(a, b) => {
            let (n1, d1) = combine_rational(a)?;
            let (n2, d2) = combine_rational(b)?;
            if d1 == d2 {
                Some((simplify_algebraic(&Expr::Add(Box::new(n1), Box::new(n2))), d1))
            } else {
                let num = simplify_algebraic(&Expr::Add(
                    Box::new(Expr::Mul(Box::new(n1), Box::new(d2.clone()))),
                    Box::new(Expr::Mul(Box::new(n2), Box::new(d1.clone()))),
                ));
                let den = simplify_algebraic(&Expr::Mul(Box::new(d1), Box::new(d2)));
                Some((num, den))
            }
        }
        Expr::Sub(a, b) => {
            let (n1, d1) = combine_rational(a)?;
            let (n2, d2) = combine_rational(b)?;
            if d1 == d2 {
                Some((simplify_algebraic(&Expr::Sub(Box::new(n1), Box::new(n2))), d1))
            } else {
                let num = simplify_algebraic(&Expr::Sub(
                    Box::new(Expr::Mul(Box::new(n1), Box::new(d2.clone()))),
                    Box::new(Expr::Mul(Box::new(n2), Box::new(d1.clone()))),
                ));
                let den = simplify_algebraic(&Expr::Mul(Box::new(d1), Box::new(d2)));
                Some((num, den))
            }
        }
        Expr::Mul(a, b) => {
            let (n1, d1) = combine_rational(a)?;
            let (n2, d2) = combine_rational(b)?;
            Some((
                simplify_algebraic(&Expr::Mul(Box::new(n1), Box::new(n2))),
                simplify_algebraic(&Expr::Mul(Box::new(d1), Box::new(d2))),
            ))
        }
        Expr::Div(a, b) => {
            let (n1, d1) = combine_rational(a)?;
            let (n2, d2) = combine_rational(b)?;
            Some((
                simplify_algebraic(&Expr::Mul(Box::new(n1), Box::new(d2))),
                simplify_algebraic(&Expr::Mul(Box::new(d1), Box::new(n2))),
            ))
        }
        Expr::Pow(base, exp) => {
            let ev = eval(exp, &HashMap::new()).ok()?;
            if (ev - ev.round()).abs() > 1e-12 || ev.abs() > 6.0 {
                return None;
            }
            let k = ev.round() as i32;
            let (n, d) = combine_rational(base)?;
            if k == 0 {
                Some((Expr::Num(1.0), Expr::Num(1.0)))
            } else if k > 0 {
                Some((
                    simplify_algebraic(&Expr::Pow(Box::new(n), Box::new(Expr::Num(k as f64)))),
                    simplify_algebraic(&Expr::Pow(Box::new(d), Box::new(Expr::Num(k as f64)))),
                ))
            } else {
                let ak = (-k) as f64;
                Some((
                    simplify_algebraic(&Expr::Pow(Box::new(d), Box::new(Expr::Num(ak)))),
                    simplify_algebraic(&Expr::Pow(Box::new(n), Box::new(Expr::Num(ak)))),
                ))
            }
        }
        _ => None,
    }
}

fn extract_poly_f64_coeffs(expr: &Expr, var: &str, max_deg: usize) -> Option<Vec<f64>> {
    if !contains_var_calc(expr, var) {
        let v = eval(expr, &HashMap::new()).ok()?;
        return Some(vec![v]);
    }
    match expr {
        Expr::Var(v) if v == var => {
            if max_deg < 1 {
                return None;
            }
            Some(vec![0.0, 1.0])
        }
        Expr::Neg(a) => Some(
            extract_poly_f64_coeffs(a, var, max_deg)?
                .into_iter()
                .map(|c| -c)
                .collect(),
        ),
        Expr::Add(a, b) => {
            let ca = extract_poly_f64_coeffs(a, var, max_deg)?;
            let cb = extract_poly_f64_coeffs(b, var, max_deg)?;
            let n = ca.len().max(cb.len());
            let mut out = vec![0.0; n];
            for i in 0..n {
                out[i] = ca.get(i).copied().unwrap_or(0.0) + cb.get(i).copied().unwrap_or(0.0);
            }
            Some(out)
        }
        Expr::Sub(a, b) => {
            let ca = extract_poly_f64_coeffs(a, var, max_deg)?;
            let cb = extract_poly_f64_coeffs(b, var, max_deg)?;
            let n = ca.len().max(cb.len());
            let mut out = vec![0.0; n];
            for i in 0..n {
                out[i] = ca.get(i).copied().unwrap_or(0.0) - cb.get(i).copied().unwrap_or(0.0);
            }
            Some(out)
        }
        Expr::Mul(a, b) => {
            let ca = extract_poly_f64_coeffs(a, var, max_deg)?;
            let cb = extract_poly_f64_coeffs(b, var, max_deg)?;
            let da = ca.len().saturating_sub(1);
            let db = cb.len().saturating_sub(1);
            if da + db > max_deg {
                return None;
            }
            let mut out = vec![0.0; da + db + 1];
            for (i, &x) in ca.iter().enumerate() {
                for (j, &y) in cb.iter().enumerate() {
                    out[i + j] += x * y;
                }
            }
            Some(out)
        }
        Expr::Div(a, b) => {
            if contains_var_calc(b, var) {
                return None;
            }
            let d = eval(b, &HashMap::new()).ok()?;
            if d.abs() < 1e-14 {
                return None;
            }
            Some(
                extract_poly_f64_coeffs(a, var, max_deg)?
                    .into_iter()
                    .map(|c| c / d)
                    .collect(),
            )
        }
        Expr::Pow(base, exp) => {
            if contains_var_calc(exp, var) {
                return None;
            }
            let e = eval(exp, &HashMap::new()).ok()?;
            if e < 0.0 || (e - e.round()).abs() > 1e-12 {
                return None;
            }
            let k = e.round() as usize;
            let cb = extract_poly_f64_coeffs(base, var, max_deg)?;
            let db = cb.len().saturating_sub(1);
            if db * k > max_deg {
                return None;
            }
            let mut acc = vec![1.0];
            for _ in 0..k {
                let mut next = vec![0.0; acc.len() + cb.len() - 1];
                for (i, &x) in acc.iter().enumerate() {
                    for (j, &y) in cb.iter().enumerate() {
                        next[i + j] += x * y;
                    }
                }
                acc = next;
            }
            Some(acc)
        }
        _ => None,
    }
}

fn poly_f64_to_expr(coeffs: &[f64], var: &str) -> Option<Expr> {
    let mut terms = Vec::new();
    for (deg, &c) in coeffs.iter().enumerate().rev() {
        if c.abs() < 1e-13 {
            continue;
        }
        let term = if deg == 0 {
            nice_num(c)
        } else if deg == 1 {
            scale_by_const(Expr::Var(var.into()), c)
        } else {
            scale_by_const(
                Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(deg as f64))),
                c,
            )
        };
        terms.push(term);
    }
    terms
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
}
