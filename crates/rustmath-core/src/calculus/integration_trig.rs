use super::*;
use super::integration_table::{as_linear_f64, div_by_linear_slope, nice_num, scale_by_const};

/// Stage 4: Trigonometric and hyperbolic powers and products:
/// - sin(ax+c)*cos(bx+d), sin*sin, cos*cos (product-to-sum)
/// - sinh*cosh, sinh*sinh, cosh*cosh (product-to-sum)
/// - sin^m(u) * cos^n(u) (odd u-sub, even reduction, negative powers -> tan/sec)
/// - tan^n(u), cot^n(u), sec^n(u), csc^n(u)
/// - sec^m(u)*tan^n(u), csc^m(u)*cot^n(u)
/// - sinh^m(u)*cosh^n(u), tanh^n(u), coth^n(u), sech^n(u), csch^n(u)
pub(super) fn try_trig_integrate(expr: &Expr, var: &str, depth: u8) -> Option<(Expr, &'static str)> {
    // 1. Product-to-sum for distinct linear arguments: sin(u)*cos(v), sin(u)*sin(v), cos(u)*cos(v), etc.
    if let Expr::Mul(l, r) = expr
        && let Some(res) = try_product_to_sum(l, r, var, depth) {
            return Some((res, "Trigonometrik çarpım-toplam dönüşümü"));
        }

    // 2. General product/quotient of trig powers with the SAME linear argument u = a*x + b
    if let Some(res) = try_same_arg_trig_powers(expr, var, depth) {
        return Some((res, "Trigonometrik kuvvet indirgemesi"));
    }

    // 3. General product/quotient of hyperbolic powers with the SAME linear argument u = a*x + b
    if let Some(res) = try_same_arg_hyp_powers(expr, var, depth) {
        return Some((res, "Hiperbolik kuvvet indirgemesi"));
    }

    None
}

fn try_product_to_sum(l: &Expr, r: &Expr, var: &str, depth: u8) -> Option<Expr> {
    let (Expr::Call(n1, a1), Expr::Call(n2, a2)) = (l, r) else {
        return None;
    };
    let (k1, b1) = as_linear_f64(a1, var)?;
    let (k2, b2) = as_linear_f64(a2, var)?;
    if k1.abs() < 1e-12 || k2.abs() < 1e-12 {
        return None;
    }
    // Only use product-to-sum when arguments are distinct (same-arg handled by powers below)
    if (k1 - k2).abs() < 1e-12 && (b1 - b2).abs() < 1e-12 {
        return None;
    }
    let sum_arg = simplify(&Expr::Add(a1.clone(), a2.clone()));
    let diff_arg = simplify(&Expr::Sub(a1.clone(), a2.clone()));
    let half = Expr::Div(Box::new(Expr::Num(1.0)), Box::new(Expr::Num(2.0)));

    let rewritten = match (n1.as_str(), n2.as_str()) {
        ("sin", "cos") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Add(
                Box::new(Expr::Call("sin".into(), Box::new(sum_arg))),
                Box::new(Expr::Call("sin".into(), Box::new(diff_arg))),
            )),
        ),
        ("cos", "sin") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Sub(
                Box::new(Expr::Call("sin".into(), Box::new(sum_arg))),
                Box::new(Expr::Call("sin".into(), Box::new(diff_arg))),
            )),
        ),
        ("sin", "sin") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Sub(
                Box::new(Expr::Call("cos".into(), Box::new(diff_arg))),
                Box::new(Expr::Call("cos".into(), Box::new(sum_arg))),
            )),
        ),
        ("cos", "cos") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Add(
                Box::new(Expr::Call("cos".into(), Box::new(diff_arg))),
                Box::new(Expr::Call("cos".into(), Box::new(sum_arg))),
            )),
        ),
        ("sinh", "cosh") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Add(
                Box::new(Expr::Call("sinh".into(), Box::new(sum_arg))),
                Box::new(Expr::Call("sinh".into(), Box::new(diff_arg))),
            )),
        ),
        ("cosh", "sinh") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Sub(
                Box::new(Expr::Call("sinh".into(), Box::new(sum_arg))),
                Box::new(Expr::Call("sinh".into(), Box::new(diff_arg))),
            )),
        ),
        ("sinh", "sinh") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Sub(
                Box::new(Expr::Call("cosh".into(), Box::new(sum_arg))),
                Box::new(Expr::Call("cosh".into(), Box::new(diff_arg))),
            )),
        ),
        ("cosh", "cosh") => Expr::Mul(
            Box::new(half),
            Box::new(Expr::Add(
                Box::new(Expr::Call("cosh".into(), Box::new(sum_arg))),
                Box::new(Expr::Call("cosh".into(), Box::new(diff_arg))),
            )),
        ),
        _ => return None,
    };
    super::integration::integrate_staged(&rewritten, var, depth + 1)
        .ok()
        .map(|(e, _)| e)
}

/// Decompose `expr` into `const_coeff * sin(u)^p * cos(u)^q` (representing tan = sin/cos, sec = 1/cos, etc.)
/// where `u = a*x + b` is a shared linear argument.
fn extract_sin_cos_powers(expr: &Expr, var: &str) -> Option<(f64, Expr, f64, i32, i32)> {
    let mut coeff = 1.0_f64;
    let mut arg: Option<(Expr, f64, f64)> = None;
    let mut p_sin = 0_i32;
    let mut p_cos = 0_i32;

    fn collect(
        e: &Expr,
        var: &str,
        sign: i32,
        coeff: &mut f64,
        arg: &mut Option<(Expr, f64, f64)>,
        p_sin: &mut i32,
        p_cos: &mut i32,
    ) -> bool {
        if !contains_var_calc(e, var) {
            let Ok(v) = eval(e, &HashMap::new()) else {
                return false;
            };
            if sign > 0 {
                *coeff *= v;
            } else {
                if v.abs() < 1e-14 {
                    return false;
                }
                *coeff /= v;
            }
            return true;
        }
        match e {
            Expr::Neg(inner) => {
                *coeff = -*coeff;
                collect(inner, var, sign, coeff, arg, p_sin, p_cos)
            }
            Expr::Mul(a, b) => {
                collect(a, var, sign, coeff, arg, p_sin, p_cos)
                    && collect(b, var, sign, coeff, arg, p_sin, p_cos)
            }
            Expr::Div(a, b) => {
                collect(a, var, sign, coeff, arg, p_sin, p_cos)
                    && collect(b, var, -sign, coeff, arg, p_sin, p_cos)
            }
            Expr::Pow(base, exp) => {
                if contains_var_calc(exp, var) {
                    return false;
                }
                let Ok(ev) = eval(exp, &HashMap::new()) else {
                    return false;
                };
                if (ev - ev.round()).abs() > 1e-12 || ev.abs() > 12.0 {
                    return false;
                }
                let k = (ev.round() as i32) * sign;
                if k == 0 {
                    return true;
                }
                collect(base, var, k, coeff, arg, p_sin, p_cos)
            }
            Expr::Call(name, u) => {
                let Some((a, b)) = as_linear_f64(u, var) else {
                    return false;
                };
                if a.abs() < 1e-12 {
                    return false;
                }
                match arg {
                    None => *arg = Some((u.as_ref().clone(), a, b)),
                    Some((_, a0, b0)) => {
                        if (a - *a0).abs() > 1e-11 || (b - *b0).abs() > 1e-11 {
                            return false;
                        }
                    }
                }
                match name.as_str() {
                    "sin" => *p_sin += sign,
                    "cos" => *p_cos += sign,
                    "tan" => {
                        *p_sin += sign;
                        *p_cos -= sign;
                    }
                    "cot" => {
                        *p_cos += sign;
                        *p_sin -= sign;
                    }
                    "sec" => *p_cos -= sign,
                    "csc" => *p_sin -= sign,
                    _ => return false,
                }
                true
            }
            _ => false,
        }
    }

    if !collect(expr, var, 1, &mut coeff, &mut arg, &mut p_sin, &mut p_cos) {
        return None;
    }
    let (u, a, _) = arg?;
    if p_sin.abs() > 12 || p_cos.abs() > 12 {
        return None;
    }
    Some((coeff, u, a, p_sin, p_cos))
}

fn try_same_arg_trig_powers(expr: &Expr, var: &str, depth: u8) -> Option<Expr> {
    let (coeff, u, a, m, n) = extract_sin_cos_powers(expr, var)?;
    if m == 0 && n == 0 {
        // All trig factors cancelled identically (e.g. sec(x)*cos(x) == 1, cos(x)/cos(x) == 1).
        return Some(scale_by_const(Expr::Var(var.into()), coeff));
    }
    let anti_u = integrate_sin_cos_u(&u, m, n, depth)?;
    Some(scale_by_const(div_by_linear_slope(anti_u, a), coeff))
}

/// Integrate `sin(u)^m * cos(u)^n du` for integers `m, n`.
fn integrate_sin_cos_u(u: &Expr, m: i32, n: i32, depth: u8) -> Option<Expr> {
    if m == 0 && n == 0 {
        return Some(u.clone());
    }
    // Pure tan^k: m > 0, n = -m
    if m > 0 && n == -m {
        return Some(integrate_tan_pow_u(u, m as u32));
    }
    // Pure cot^k: n > 0, m = -n
    if n > 0 && m == -n {
        return Some(integrate_cot_pow_u(u, n as u32));
    }
    // Pure sec^k: m = 0, n < 0
    if m == 0 && n < 0 {
        return Some(integrate_sec_pow_u(u, (-n) as u32));
    }
    // Pure csc^k: n = 0, m < 0
    if n == 0 && m < 0 {
        return Some(integrate_csc_pow_u(u, (-m) as u32));
    }
    // Non-negative powers: sin^m(u) * cos^n(u)
    if m >= 0 && n >= 0 {
        return Some(integrate_sin_cos_nonneg_u(u, m as u32, n as u32));
    }
    // General integer powers (m < 0 or n < 0):
    // 1. If m is odd: w = cos(u), dw = -sin(u) du -> -(1 - w^2)^((m-1)/2) * w^n dw
    if m.rem_euclid(2) == 1 {
        let dummy = "__trig_w";
        let w = Expr::Var(dummy.into());
        let one_minus_w2 = Expr::Sub(
            Box::new(Expr::Num(1.0)),
            Box::new(Expr::Pow(Box::new(w.clone()), Box::new(Expr::Num(2.0)))),
        );
        let k = (m - 1) / 2;
        let sin_part = int_pow_expr(one_minus_w2, k);
        let cos_part = int_pow_expr(w, n);
        let integrand_w = Expr::Neg(Box::new(Expr::Mul(Box::new(sin_part), Box::new(cos_part))));
        let (anti_w, _) = super::integration::integrate_staged(&integrand_w, dummy, depth + 1).ok()?;
        return Some(substitute(&anti_w, dummy, &Expr::Call("cos".into(), Box::new(u.clone()))));
    }
    // 2. If n is odd: w = sin(u), dw = cos(u) du -> w^m * (1 - w^2)^((n-1)/2) dw
    if n.rem_euclid(2) == 1 {
        let dummy = "__trig_w";
        let w = Expr::Var(dummy.into());
        let one_minus_w2 = Expr::Sub(
            Box::new(Expr::Num(1.0)),
            Box::new(Expr::Pow(Box::new(w.clone()), Box::new(Expr::Num(2.0)))),
        );
        let k = (n - 1) / 2;
        let sin_part = int_pow_expr(w, m);
        let cos_part = int_pow_expr(one_minus_w2, k);
        let integrand_w = Expr::Mul(Box::new(sin_part), Box::new(cos_part));
        let (anti_w, _) = super::integration::integrate_staged(&integrand_w, dummy, depth + 1).ok()?;
        return Some(substitute(&anti_w, dummy, &Expr::Call("sin".into(), Box::new(u.clone()))));
    }
    // 3. Both m and n are even: substitute w = tan(u), du = dw / (1 + w^2),
    //    sin^2(u) = w^2 / (1 + w^2), cos^2(u) = 1 / (1 + w^2)
    //    => sin^m cos^n du = w^m * (1 + w^2)^(-(m + n)/2 - 1) dw
    let dummy = "__trig_t";
    let w = Expr::Var(dummy.into());
    let one_plus_w2 = Expr::Add(
        Box::new(Expr::Num(1.0)),
        Box::new(Expr::Pow(Box::new(w.clone()), Box::new(Expr::Num(2.0)))),
    );
    let p_num = int_pow_expr(w, m);
    let q_exp = -(m + n) / 2 - 1;
    let q_part = int_pow_expr(one_plus_w2, q_exp);
    let integrand_w = Expr::Mul(Box::new(p_num), Box::new(q_part));
    let (anti_w, _) = super::integration::integrate_staged(&integrand_w, dummy, depth + 1).ok()?;
    Some(substitute(&anti_w, dummy, &Expr::Call("tan".into(), Box::new(u.clone()))))
}

fn int_pow_expr(base: Expr, exp: i32) -> Expr {
    if exp == 0 {
        Expr::Num(1.0)
    } else if exp == 1 {
        base
    } else if exp > 1 {
        Expr::Pow(Box::new(base), Box::new(Expr::Num(exp as f64)))
    } else if exp == -1 {
        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(base))
    } else {
        Expr::Div(
            Box::new(Expr::Num(1.0)),
            Box::new(Expr::Pow(Box::new(base), Box::new(Expr::Num((-exp) as f64)))),
        )
    }
}

fn trig_pow(fn_name: &str, u: &Expr, k: u32) -> Expr {
    let call = Expr::Call(fn_name.into(), Box::new(u.clone()));
    if k == 0 {
        Expr::Num(1.0)
    } else if k == 1 {
        call
    } else {
        Expr::Pow(Box::new(call), Box::new(Expr::Num(k as f64)))
    }
}

/// Integrate `sin(u)^m * cos(u)^n du` for non-negative integers `m, n`.
fn integrate_sin_cos_nonneg_u(u: &Expr, m: u32, n: u32) -> Expr {
    match (m, n) {
        (0, 0) => u.clone(),
        (1, 0) => Expr::Neg(Box::new(Expr::Call("cos".into(), Box::new(u.clone())))),
        (0, 1) => Expr::Call("sin".into(), Box::new(u.clone())),
        // Odd m = 2k + 1: substitute w = cos(u) -> -∫ (1 - w^2)^k * w^n dw
        (m, n) if m % 2 == 1 => {
            let k = (m - 1) / 2;
            let mut terms = Vec::new();
            let mut binom = 1_i64;
            for j in 0..=k {
                if j > 0 {
                    binom = binom * ((k - j + 1) as i64) / (j as i64);
                }
                let sign = if j % 2 == 0 { -1.0 } else { 1.0 }; // includes leading minus from dw = -sin u du
                let deg = n + 2 * j + 1;
                let coeff = (sign * binom as f64) / (deg as f64);
                terms.push(scale_by_const(trig_pow("cos", u, deg), coeff));
            }
            terms.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b))).unwrap()
        }
        // Odd n = 2k + 1: substitute w = sin(u) -> ∫ w^m * (1 - w^2)^k dw
        (m, n) if n % 2 == 1 => {
            let k = (n - 1) / 2;
            let mut terms = Vec::new();
            let mut binom = 1_i64;
            for j in 0..=k {
                if j > 0 {
                    binom = binom * ((k - j + 1) as i64) / (j as i64);
                }
                let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                let deg = m + 2 * j + 1;
                let coeff = (sign * binom as f64) / (deg as f64);
                terms.push(scale_by_const(trig_pow("sin", u, deg), coeff));
            }
            terms.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b))).unwrap()
        }
        // Both even, m >= 2: reduction
        // ∫ sin^m cos^n du = -sin^(m-1) cos^(n+1) / (m+n) + (m-1)/(m+n) ∫ sin^(m-2) cos^n du
        (m, n) if m >= 2 => {
            let lead = Expr::Neg(Box::new(Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("sin", u, m - 1)),
                    Box::new(trig_pow("cos", u, n + 1)),
                )),
                Box::new(Expr::Num((m + n) as f64)),
            )));
            let rest = integrate_sin_cos_nonneg_u(u, m - 2, n);
            let frac = nice_num((m - 1) as f64 / (m + n) as f64);
            Expr::Add(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
        // m == 0, n even >= 2:
        // ∫ cos^n du = cos^(n-1) sin / n + (n-1)/n ∫ cos^(n-2) du
        (0, n) => {
            let lead = Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("cos", u, n - 1)),
                    Box::new(Expr::Call("sin".into(), Box::new(u.clone()))),
                )),
                Box::new(Expr::Num(n as f64)),
            );
            let rest = integrate_sin_cos_nonneg_u(u, 0, n - 2);
            let frac = nice_num((n - 1) as f64 / (n as f64));
            Expr::Add(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
        _ => unreachable!(),
    }
}

fn integrate_tan_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Neg(Box::new(Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call("cos".into(), Box::new(u.clone()))))),
        ))),
        _ => {
            let lead = Expr::Div(
                Box::new(trig_pow("tan", u, n - 1)),
                Box::new(Expr::Num((n - 1) as f64)),
            );
            let rest = integrate_tan_pow_u(u, n - 2);
            Expr::Sub(Box::new(lead), Box::new(rest))
        }
    }
}

fn integrate_cot_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call("sin".into(), Box::new(u.clone()))))),
        ),
        _ => {
            let lead = Expr::Neg(Box::new(Expr::Div(
                Box::new(trig_pow("cot", u, n - 1)),
                Box::new(Expr::Num((n - 1) as f64)),
            )));
            let rest = integrate_cot_pow_u(u, n - 2);
            Expr::Sub(Box::new(lead), Box::new(rest))
        }
    }
}

fn integrate_sec_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Add(
                Box::new(Expr::Call("sec".into(), Box::new(u.clone()))),
                Box::new(Expr::Call("tan".into(), Box::new(u.clone()))),
            )))),
        ),
        2 => Expr::Call("tan".into(), Box::new(u.clone())),
        _ => {
            let lead = Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("sec", u, n - 2)),
                    Box::new(Expr::Call("tan".into(), Box::new(u.clone()))),
                )),
                Box::new(Expr::Num((n - 1) as f64)),
            );
            let rest = integrate_sec_pow_u(u, n - 2);
            let frac = nice_num((n - 2) as f64 / (n - 1) as f64);
            Expr::Add(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
    }
}

fn integrate_csc_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Sub(
                Box::new(Expr::Call("csc".into(), Box::new(u.clone()))),
                Box::new(Expr::Call("cot".into(), Box::new(u.clone()))),
            )))),
        ),
        2 => Expr::Neg(Box::new(Expr::Call("cot".into(), Box::new(u.clone())))),
        _ => {
            let lead = Expr::Neg(Box::new(Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("csc", u, n - 2)),
                    Box::new(Expr::Call("cot".into(), Box::new(u.clone()))),
                )),
                Box::new(Expr::Num((n - 1) as f64)),
            )));
            let rest = integrate_csc_pow_u(u, n - 2);
            let frac = nice_num((n - 2) as f64 / (n - 1) as f64);
            Expr::Add(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
    }
}

// ============================================================================
// Hyperbolic Powers
// ============================================================================

fn extract_sinh_cosh_powers(expr: &Expr, var: &str) -> Option<(f64, Expr, f64, i32, i32)> {
    let mut coeff = 1.0_f64;
    let mut arg: Option<(Expr, f64, f64)> = None;
    let mut p_sinh = 0_i32;
    let mut p_cosh = 0_i32;

    fn collect(
        e: &Expr,
        var: &str,
        sign: i32,
        coeff: &mut f64,
        arg: &mut Option<(Expr, f64, f64)>,
        p_sinh: &mut i32,
        p_cosh: &mut i32,
    ) -> bool {
        if !contains_var_calc(e, var) {
            let Ok(v) = eval(e, &HashMap::new()) else {
                return false;
            };
            if sign > 0 {
                *coeff *= v;
            } else {
                if v.abs() < 1e-14 {
                    return false;
                }
                *coeff /= v;
            }
            return true;
        }
        match e {
            Expr::Neg(inner) => {
                *coeff = -*coeff;
                collect(inner, var, sign, coeff, arg, p_sinh, p_cosh)
            }
            Expr::Mul(a, b) => {
                collect(a, var, sign, coeff, arg, p_sinh, p_cosh)
                    && collect(b, var, sign, coeff, arg, p_sinh, p_cosh)
            }
            Expr::Div(a, b) => {
                collect(a, var, sign, coeff, arg, p_sinh, p_cosh)
                    && collect(b, var, -sign, coeff, arg, p_sinh, p_cosh)
            }
            Expr::Pow(base, exp) => {
                if contains_var_calc(exp, var) {
                    return false;
                }
                let Ok(ev) = eval(exp, &HashMap::new()) else {
                    return false;
                };
                if (ev - ev.round()).abs() > 1e-12 || ev.abs() > 10.0 {
                    return false;
                }
                let k = (ev.round() as i32) * sign;
                if k == 0 {
                    return true;
                }
                collect(base, var, k, coeff, arg, p_sinh, p_cosh)
            }
            Expr::Call(name, u) => {
                let Some((a, b)) = as_linear_f64(u, var) else {
                    return false;
                };
                if a.abs() < 1e-12 {
                    return false;
                }
                match arg {
                    None => *arg = Some((u.as_ref().clone(), a, b)),
                    Some((_, a0, b0)) => {
                        if (a - *a0).abs() > 1e-11 || (b - *b0).abs() > 1e-11 {
                            return false;
                        }
                    }
                }
                match name.as_str() {
                    "sinh" => *p_sinh += sign,
                    "cosh" => *p_cosh += sign,
                    "tanh" => {
                        *p_sinh += sign;
                        *p_cosh -= sign;
                    }
                    "coth" => {
                        *p_cosh += sign;
                        *p_sinh -= sign;
                    }
                    "sech" => *p_cosh -= sign,
                    "csch" => *p_sinh -= sign,
                    _ => return false,
                }
                true
            }
            _ => false,
        }
    }

    if !collect(expr, var, 1, &mut coeff, &mut arg, &mut p_sinh, &mut p_cosh) {
        return None;
    }
    let (u, a, _) = arg?;
    if p_sinh.abs() > 10 || p_cosh.abs() > 10 {
        return None;
    }
    Some((coeff, u, a, p_sinh, p_cosh))
}

fn try_same_arg_hyp_powers(expr: &Expr, var: &str, depth: u8) -> Option<Expr> {
    let (coeff, u, a, m, n) = extract_sinh_cosh_powers(expr, var)?;
    if m == 0 && n == 0 {
        return None;
    }
    let anti_u = integrate_sinh_cosh_u(&u, m, n, depth)?;
    Some(scale_by_const(div_by_linear_slope(anti_u, a), coeff))
}

fn integrate_sinh_cosh_u(u: &Expr, m: i32, n: i32, depth: u8) -> Option<Expr> {
    if m == 0 && n == 0 {
        return Some(u.clone());
    }
    if m > 0 && n == -m {
        return Some(integrate_tanh_pow_u(u, m as u32));
    }
    if n > 0 && m == -n {
        return Some(integrate_coth_pow_u(u, n as u32));
    }
    if m == 0 && n < 0 {
        return Some(integrate_sech_pow_u(u, (-n) as u32));
    }
    if n == 0 && m < 0 {
        return Some(integrate_csch_pow_u(u, (-m) as u32));
    }
    if m >= 0 && n >= 0 {
        return Some(integrate_sinh_cosh_nonneg_u(u, m as u32, n as u32));
    }
    // Odd m: w = cosh(u), dw = sinh(u) du, sinh^2 = w^2 - 1
    if m.rem_euclid(2) == 1 {
        let dummy = "__hyp_w";
        let w = Expr::Var(dummy.into());
        let w2_minus_1 = Expr::Sub(
            Box::new(Expr::Pow(Box::new(w.clone()), Box::new(Expr::Num(2.0)))),
            Box::new(Expr::Num(1.0)),
        );
        let k = (m - 1) / 2;
        let integrand_w = Expr::Mul(Box::new(int_pow_expr(w2_minus_1, k)), Box::new(int_pow_expr(w, n)));
        let (anti_w, _) = super::integration::integrate_staged(&integrand_w, dummy, depth + 1).ok()?;
        return Some(substitute(&anti_w, dummy, &Expr::Call("cosh".into(), Box::new(u.clone()))));
    }
    // Odd n: w = sinh(u), dw = cosh(u) du, cosh^2 = 1 + w^2
    if n.rem_euclid(2) == 1 {
        let dummy = "__hyp_w";
        let w = Expr::Var(dummy.into());
        let one_plus_w2 = Expr::Add(
            Box::new(Expr::Num(1.0)),
            Box::new(Expr::Pow(Box::new(w.clone()), Box::new(Expr::Num(2.0)))),
        );
        let k = (n - 1) / 2;
        let integrand_w = Expr::Mul(Box::new(int_pow_expr(w, m)), Box::new(int_pow_expr(one_plus_w2, k)));
        let (anti_w, _) = super::integration::integrate_staged(&integrand_w, dummy, depth + 1).ok()?;
        return Some(substitute(&anti_w, dummy, &Expr::Call("sinh".into(), Box::new(u.clone()))));
    }
    // Both even: w = tanh(u), du = dw / (1 - w^2), sinh^2 = w^2 / (1 - w^2), cosh^2 = 1 / (1 - w^2)
    let dummy = "__hyp_t";
    let w = Expr::Var(dummy.into());
    let one_minus_w2 = Expr::Sub(
        Box::new(Expr::Num(1.0)),
        Box::new(Expr::Pow(Box::new(w.clone()), Box::new(Expr::Num(2.0)))),
    );
    let q_exp = -(m + n) / 2 - 1;
    let integrand_w = Expr::Mul(Box::new(int_pow_expr(w, m)), Box::new(int_pow_expr(one_minus_w2, q_exp)));
    let (anti_w, _) = super::integration::integrate_staged(&integrand_w, dummy, depth + 1).ok()?;
    Some(substitute(&anti_w, dummy, &Expr::Call("tanh".into(), Box::new(u.clone()))))
}

fn integrate_sinh_cosh_nonneg_u(u: &Expr, m: u32, n: u32) -> Expr {
    match (m, n) {
        (0, 0) => u.clone(),
        (1, 0) => Expr::Call("cosh".into(), Box::new(u.clone())),
        (0, 1) => Expr::Call("sinh".into(), Box::new(u.clone())),
        // Odd m = 2k + 1: w = cosh(u), sinh^(2k) = (w^2 - 1)^k
        (m, n) if m % 2 == 1 => {
            let k = (m - 1) / 2;
            let mut terms = Vec::new();
            let mut binom = 1_i64;
            for j in 0..=k {
                if j > 0 {
                    binom = binom * ((k - j + 1) as i64) / (j as i64);
                }
                let sign = if (k - j) % 2 == 0 { 1.0 } else { -1.0 };
                let deg = n + 2 * j + 1;
                let coeff = (sign * binom as f64) / (deg as f64);
                terms.push(scale_by_const(trig_pow("cosh", u, deg), coeff));
            }
            terms.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b))).unwrap()
        }
        // Odd n = 2k + 1: w = sinh(u), cosh^(2k) = (1 + w^2)^k
        (m, n) if n % 2 == 1 => {
            let k = (n - 1) / 2;
            let mut terms = Vec::new();
            let mut binom = 1_i64;
            for j in 0..=k {
                if j > 0 {
                    binom = binom * ((k - j + 1) as i64) / (j as i64);
                }
                let deg = m + 2 * j + 1;
                let coeff = (binom as f64) / (deg as f64);
                terms.push(scale_by_const(trig_pow("sinh", u, deg), coeff));
            }
            terms.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b))).unwrap()
        }
        // Both even, m >= 2:
        // d/du [sinh^(m-1) cosh^(n+1)] = (m-1) sinh^(m-2) cosh^(n+2) + (n+1) sinh^m cosh^n
        // = (m-1) sinh^(m-2) cosh^n (1 + sinh^2) + (n+1) sinh^m cosh^n
        // = (m+n) sinh^m cosh^n + (m-1) sinh^(m-2) cosh^n
        (m, n) if m >= 2 => {
            let lead = Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("sinh", u, m - 1)),
                    Box::new(trig_pow("cosh", u, n + 1)),
                )),
                Box::new(Expr::Num((m + n) as f64)),
            );
            let rest = integrate_sinh_cosh_nonneg_u(u, m - 2, n);
            let frac = nice_num((m - 1) as f64 / (m + n) as f64);
            Expr::Sub(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
        // m == 0, n even >= 2:
        // ∫ cosh^n du = cosh^(n-1) sinh / n + (n-1)/n ∫ cosh^(n-2) du
        (0, n) => {
            let lead = Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("cosh", u, n - 1)),
                    Box::new(Expr::Call("sinh".into(), Box::new(u.clone()))),
                )),
                Box::new(Expr::Num(n as f64)),
            );
            let rest = integrate_sinh_cosh_nonneg_u(u, 0, n - 2);
            let frac = nice_num((n - 1) as f64 / (n as f64));
            Expr::Add(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
        _ => unreachable!(),
    }
}

fn integrate_tanh_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call("ln".into(), Box::new(Expr::Call("cosh".into(), Box::new(u.clone())))),
        _ => {
            let lead = Expr::Neg(Box::new(Expr::Div(
                Box::new(trig_pow("tanh", u, n - 1)),
                Box::new(Expr::Num((n - 1) as f64)),
            )));
            let rest = integrate_tanh_pow_u(u, n - 2);
            Expr::Add(Box::new(lead), Box::new(rest))
        }
    }
}

fn integrate_coth_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call("sinh".into(), Box::new(u.clone()))))),
        ),
        _ => {
            let lead = Expr::Neg(Box::new(Expr::Div(
                Box::new(trig_pow("coth", u, n - 1)),
                Box::new(Expr::Num((n - 1) as f64)),
            )));
            let rest = integrate_coth_pow_u(u, n - 2);
            Expr::Add(Box::new(lead), Box::new(rest))
        }
    }
}

fn integrate_sech_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call("arctan".into(), Box::new(Expr::Call("sinh".into(), Box::new(u.clone())))),
        2 => Expr::Call("tanh".into(), Box::new(u.clone())),
        _ => {
            let lead = Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("sech", u, n - 2)),
                    Box::new(Expr::Call("tanh".into(), Box::new(u.clone()))),
                )),
                Box::new(Expr::Num((n - 1) as f64)),
            );
            let rest = integrate_sech_pow_u(u, n - 2);
            let frac = nice_num((n - 2) as f64 / (n - 1) as f64);
            Expr::Add(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
    }
}

fn integrate_csch_pow_u(u: &Expr, n: u32) -> Expr {
    match n {
        0 => u.clone(),
        1 => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call(
                "tanh".into(),
                Box::new(Expr::Div(Box::new(u.clone()), Box::new(Expr::Num(2.0)))),
            )))),
        ),
        2 => Expr::Neg(Box::new(Expr::Call("coth".into(), Box::new(u.clone())))),
        _ => {
            let lead = Expr::Neg(Box::new(Expr::Div(
                Box::new(Expr::Mul(
                    Box::new(trig_pow("csch", u, n - 2)),
                    Box::new(Expr::Call("coth".into(), Box::new(u.clone()))),
                )),
                Box::new(Expr::Num((n - 1) as f64)),
            )));
            let rest = integrate_csch_pow_u(u, n - 2);
            let frac = nice_num((n - 2) as f64 / (n - 1) as f64);
            Expr::Sub(Box::new(lead), Box::new(Expr::Mul(Box::new(frac), Box::new(rest))))
        }
    }
}
