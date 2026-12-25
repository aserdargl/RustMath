use super::*;
use crate::poly::rational_to_expr;
use crate::rational::Rational;

/// Convert a finite f64 to a clean exact rational Expr if it matches a small rational, else Num.
pub(super) fn nice_num(v: f64) -> Expr {
    if !v.is_finite() {
        return Expr::Num(v);
    }
    if v.abs() < 1e-14 {
        return Expr::Num(0.0);
    }
    let rounded = v.round();
    if (v - rounded).abs() < 1e-12 && rounded.abs() < 1e12 {
        return Expr::Num(rounded);
    }
    // Check small denominators up to 360 (covers common trig/rational fractions cleanly)
    for den in 2..=360_i128 {
        let num = (v * den as f64).round();
        if num.abs() < 1e9 && (v - num / den as f64).abs() < 1e-12 * v.abs().max(1.0)
            && let Some(r) = Rational::new(num as i128, den) {
                return rational_to_expr(r);
            }
    }
    Expr::Num(v)
}

pub(super) fn scale_by_const(expr: Expr, c: f64) -> Expr {
    if (c - 1.0).abs() < 1e-12 {
        expr
    } else if (c + 1.0).abs() < 1e-12 {
        Expr::Neg(Box::new(expr))
    } else if c.abs() < 1e-14 {
        Expr::Num(0.0)
    } else {
        Expr::Mul(Box::new(nice_num(c)), Box::new(expr))
    }
}

pub(super) fn div_by_linear_slope(expr: Expr, a: f64) -> Expr {
    if (a - 1.0).abs() < 1e-12 {
        expr
    } else if (a + 1.0).abs() < 1e-12 {
        Expr::Neg(Box::new(expr))
    } else {
        Expr::Div(Box::new(expr), Box::new(nice_num(a)))
    }
}

/// Extract quadratic form `A*var^2 + B*var + C` if `expr` is a polynomial of degree <= 2 in `var`
/// with constant (numerically evaluable) coefficients.
pub(super) fn as_quadratic_in(expr: &Expr, var: &str) -> Option<(f64, f64, f64)> {
    if !contains_var_calc(expr, var) {
        let c = eval(expr, &HashMap::new()).ok()?;
        return Some((0.0, 0.0, c));
    }
    match expr {
        Expr::Var(v) if v == var => Some((0.0, 1.0, 0.0)),
        Expr::Neg(inner) => {
            let (a, b, c) = as_quadratic_in(inner, var)?;
            Some((-a, -b, -c))
        }
        Expr::Add(l, r) => {
            let (a1, b1, c1) = as_quadratic_in(l, var)?;
            let (a2, b2, c2) = as_quadratic_in(r, var)?;
            Some((a1 + a2, b1 + b2, c1 + c2))
        }
        Expr::Sub(l, r) => {
            let (a1, b1, c1) = as_quadratic_in(l, var)?;
            let (a2, b2, c2) = as_quadratic_in(r, var)?;
            Some((a1 - a2, b1 - b2, c1 - c2))
        }
        Expr::Mul(l, r) => {
            let (a1, b1, c1) = as_quadratic_in(l, var)?;
            let (a2, b2, c2) = as_quadratic_in(r, var)?;
            // Reject degree > 2
            if (a1 != 0.0 && (a2 != 0.0 || b2 != 0.0)) || (a2 != 0.0 && b1 != 0.0) {
                return None;
            }
            Some((
                a1 * c2 + b1 * b2 + c1 * a2,
                b1 * c2 + c1 * b2,
                c1 * c2,
            ))
        }
        Expr::Div(l, r) => {
            if contains_var_calc(r, var) {
                return None;
            }
            let d = eval(r, &HashMap::new()).ok()?;
            if d.abs() < 1e-14 {
                return None;
            }
            let (a, b, c) = as_quadratic_in(l, var)?;
            Some((a / d, b / d, c / d))
        }
        Expr::Pow(base, exp) => {
            if contains_var_calc(exp, var) {
                return None;
            }
            let e = eval(exp, &HashMap::new()).ok()?;
            if (e - 2.0).abs() < 1e-12 {
                let (a, b) = as_linear_in(base, var)?;
                Some((a * a, 2.0 * a * b, b * b))
            } else if (e - 1.0).abs() < 1e-12 {
                as_quadratic_in(base, var)
            } else if e.abs() < 1e-12 {
                Some((0.0, 0.0, 1.0))
            } else {
                None
            }
        }
        _ => None,
    }
}

/// Extract linear form `a * var + b` where `a` and `b` can be general constants (not containing `var`)
/// evaluated to f64.
pub(super) fn as_linear_f64(expr: &Expr, var: &str) -> Option<(f64, f64)> {
    let (q, a, b) = as_quadratic_in(expr, var)?;
    if q.abs() < 1e-13 {
        Some((a, b))
    } else {
        None
    }
}

/// Stage 1: Elementary & special function table for linear argument `u = a*x + b`,
/// plus direct patterns for sec^2, csc^2, sec*tan, csc*cot, sech^2, csch^2, sech*tanh, csch*coth,
/// and non-elementary special integrals (erf, erfi, Si, Ci, Ei, li, Fresnel S/C).
pub(super) fn try_table_integrate(expr: &Expr, var: &str) -> Option<(Expr, &'static str)> {
    // 1. Absolute value: ∫ |a*x + b| dx = (a*x + b) * |a*x + b| / (2*a)
    if let Expr::Abs(inner) = expr
        && let Some((a, _)) = as_linear_f64(inner, var)
            && a.abs() > 1e-12
        {
            let anti_u = Expr::Div(
                Box::new(Expr::Mul(inner.clone(), Box::new(Expr::Abs(inner.clone())))),
                Box::new(Expr::Num(2.0)),
            );
            return Some((div_by_linear_slope(anti_u, a), "Tablo (mutlak değer)"));
        }

    // 2. Single function call f(arg)
    if let Expr::Call(name, arg) = expr {
        // 2a. Non-elementary Gaussian: exp(A*x^2 + B*x + C) -> erf / erfi
        if name == "exp"
            && let Some((a2, b1, c0)) = as_quadratic_in(arg, var)
                && a2.abs() > 1e-12
            {
                let h = b1 / (2.0 * a2);
                let shift_const = c0 - (b1 * b1) / (4.0 * a2);
                let x_plus_h = if h.abs() < 1e-13 {
                    Expr::Var(var.into())
                } else if h > 0.0 {
                    Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(h)))
                } else {
                    Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(-h)))
                };
                let abs_a = a2.abs();
                let sqrt_a = if (abs_a - 1.0).abs() < 1e-12 {
                    Expr::Num(1.0)
                } else {
                    simplify(&Expr::Call("sqrt".into(), Box::new(nice_num(abs_a))))
                };
                let inner_arg = if sqrt_a == Expr::Num(1.0) {
                    x_plus_h
                } else {
                    Expr::Mul(Box::new(sqrt_a.clone()), Box::new(x_plus_h))
                };
                let fn_name = if a2 < 0.0 { "erf" } else { "erfi" };
                let special_call = Expr::Call(fn_name.into(), Box::new(inner_arg));
                let coeff = Expr::Div(
                    Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
                    Box::new(simplify(&Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(sqrt_a)))),
                );
                let mut res = Expr::Mul(Box::new(coeff), Box::new(special_call));
                if shift_const.abs() > 1e-13 {
                    let factor = Expr::Call("exp".into(), Box::new(nice_num(shift_const)));
                    res = Expr::Mul(Box::new(factor), Box::new(res));
                }
                return Some((res, "Özel fonksiyon (hata fonksiyonu)"));
            }

        // 2b. Non-elementary Fresnel: sin(A*x^2 + B*x + C), cos(A*x^2 + B*x + C)
        if matches!(name.as_str(), "sin" | "cos")
            && let Some((a2, b1, c0)) = as_quadratic_in(arg, var)
                && a2.abs() > 1e-12
            {
                return try_fresnel_quadratic(name, a2, b1, c0, var)
                    .map(|e| (e, "Özel fonksiyon (Fresnel integrali)"));
            }

        // 2c. Elementary + special functions with linear argument u = a*x + b
        if let Some((a, _)) = as_linear_f64(arg, var)
            && a.abs() > 1e-12
            && let Some(anti_u) = table_elementary_u(name, arg) {
                return Some((div_by_linear_slope(anti_u, a), "Tablo (doğrusal yerine koyma)"));
            }
    }

    // 3. Squared trig/hyperbolic direct table: sec^2(u), csc^2(u), sech^2(u), csch^2(u)
    if let Expr::Pow(base, exp) = expr
        && !contains_var_calc(exp, var)
            && let Ok(ev) = eval(exp, &HashMap::new())
            && (ev - 2.0).abs() < 1e-12
            && let Expr::Call(name, arg) = base.as_ref()
            && let Some((a, _)) = as_linear_f64(arg, var)
            && a.abs() > 1e-12
        {
            let anti_u = match name.as_str() {
                "sec" => Some(Expr::Call("tan".into(), arg.clone())),
                "csc" => Some(Expr::Neg(Box::new(Expr::Call("cot".into(), arg.clone())))),
                "sech" => Some(Expr::Call("tanh".into(), arg.clone())),
                "csch" => Some(Expr::Neg(Box::new(Expr::Call("coth".into(), arg.clone())))),
                _ => None,
            };
            if let Some(au) = anti_u {
                return Some((div_by_linear_slope(au, a), "Tablo (temel türev tersi)"));
            }
        }

    // 4. Products: sec(u)*tan(u), csc(u)*cot(u), sech(u)*tanh(u), csch(u)*coth(u)
    if let Expr::Mul(l, r) = expr
        && let Some(res) = try_trig_pair_derivative(l, r, var)
            .or_else(|| try_trig_pair_derivative(r, l, var))
        {
            return Some((res, "Tablo (temel türev tersi)"));
        }

    // 5. Special quotients: sin(a*u)/u -> Si, cos(a*u)/u -> Ci, exp(a*u)/u -> Ei, 1/ln(a*x+b) -> li
    if let Expr::Div(num, den) = expr
        && let Some(res) = try_special_quotient(num, den, var) {
            return Some(res);
        }

    None
}

fn try_fresnel_quadratic(name: &str, a2: f64, b1: f64, c0: f64, var: &str) -> Option<Expr> {
    let h = b1 / (2.0 * a2);
    let phi = c0 - (b1 * b1) / (4.0 * a2);
    let abs_a = a2.abs();
    let sign_a = if a2 >= 0.0 { 1.0 } else { -1.0 };

    let x_plus_h = if h.abs() < 1e-13 {
        Expr::Var(var.into())
    } else if h > 0.0 {
        Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(h)))
    } else {
        Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(-h)))
    };

    // t = sqrt(2*|a|/pi) * (x + h), scale = sqrt(pi / (2*|a|))
    let two_a = nice_num(2.0 * abs_a);
    let scale = Expr::Call(
        "sqrt".into(),
        Box::new(Expr::Div(Box::new(Expr::Var("pi".into())), Box::new(two_a.clone()))),
    );
    let arg_factor = Expr::Call(
        "sqrt".into(),
        Box::new(Expr::Div(Box::new(two_a), Box::new(Expr::Var("pi".into())))),
    );
    let t_arg = Expr::Mul(Box::new(arg_factor), Box::new(x_plus_h));

    let s_term = Expr::Mul(
        Box::new(scale.clone()),
        Box::new(Expr::Call("fresnel_s".into(), Box::new(t_arg.clone()))),
    );
    let c_term = Expr::Mul(
        Box::new(scale),
        Box::new(Expr::Call("fresnel_c".into(), Box::new(t_arg))),
    );

    if phi.abs() < 1e-13 {
        return Some(match name {
            "sin" => {
                if sign_a > 0.0 {
                    s_term
                } else {
                    Expr::Neg(Box::new(s_term))
                }
            }
            "cos" => c_term,
            _ => return None,
        });
    }

    // With phase shift phi:
    // sin(sign_a * |a| (x+h)^2 + phi) = cos(phi) * sign_a * sin(|a|(x+h)^2) + sin(phi) * cos(|a|(x+h)^2)
    // cos(sign_a * |a| (x+h)^2 + phi) = cos(phi) * cos(|a|(x+h)^2) - sin(phi) * sign_a * sin(|a|(x+h)^2)
    let c_phi = Expr::Call("cos".into(), Box::new(nice_num(phi)));
    let s_phi = Expr::Call("sin".into(), Box::new(nice_num(phi)));
    Some(match name {
        "sin" => {
            let first = if sign_a > 0.0 {
                Expr::Mul(Box::new(c_phi), Box::new(s_term))
            } else {
                Expr::Neg(Box::new(Expr::Mul(Box::new(c_phi), Box::new(s_term))))
            };
            let second = Expr::Mul(Box::new(s_phi), Box::new(c_term));
            Expr::Add(Box::new(first), Box::new(second))
        }
        "cos" => {
            let first = Expr::Mul(Box::new(c_phi), Box::new(c_term));
            let second = Expr::Mul(Box::new(s_phi), Box::new(s_term));
            if sign_a > 0.0 {
                Expr::Sub(Box::new(first), Box::new(second))
            } else {
                Expr::Add(Box::new(first), Box::new(second))
            }
        }
        _ => return None,
    })
}

fn try_trig_pair_derivative(a: &Expr, b: &Expr, var: &str) -> Option<Expr> {
    if let (Expr::Call(n1, u1), Expr::Call(n2, u2)) = (a, b) {
        if u1 != u2 {
            return None;
        }
        let (slope, _) = as_linear_f64(u1, var)?;
        if slope.abs() < 1e-12 {
            return None;
        }
        let anti_u = match (n1.as_str(), n2.as_str()) {
            ("sec", "tan") => Some(Expr::Call("sec".into(), u1.clone())),
            ("csc", "cot") => Some(Expr::Neg(Box::new(Expr::Call("csc".into(), u1.clone())))),
            ("sech", "tanh") => Some(Expr::Neg(Box::new(Expr::Call("sech".into(), u1.clone())))),
            ("csch", "coth") => Some(Expr::Neg(Box::new(Expr::Call("csch".into(), u1.clone())))),
            _ => None,
        }?;
        return Some(div_by_linear_slope(anti_u, slope));
    }
    None
}

fn try_special_quotient(num: &Expr, den: &Expr, var: &str) -> Option<(Expr, &'static str)> {
    // 1 / ln(a*x + b) -> li(a*x + b) / a
    if !contains_var_calc(num, var)
        && let Expr::Call(fn_name, arg) = den
        && fn_name == "ln"
        && let Some((a, _)) = as_linear_f64(arg, var)
        && a.abs() > 1e-12
    {
        let li_term = Expr::Call("li".into(), arg.clone());
        let scaled = Expr::Mul(Box::new(num.clone()), Box::new(div_by_linear_slope(li_term, a)));
        return Some((scaled, "Özel fonksiyon (logaritmik integral)"));
    }

    // c * sin(k * u) / u -> c * Si(k * u) / a_u  (where u = a_u * x + b_u, and arg = k * u)
    // c * cos(k * u) / u -> c * Ci(|k * u|) / a_u
    // c * exp(k * u) / u -> c * Ei(k * u) / a_u
    if let Some((a_d, b_d)) = as_linear_f64(den, var)
        && a_d.abs() > 1e-12
    {
        let (c_num, core_num) = super::integration::split_const_factor(num, var);
        if let Expr::Call(fn_name, arg) = &core_num
            && matches!(fn_name.as_str(), "sin" | "cos" | "exp")
            && let Some((a_n, b_n)) = as_linear_f64(arg, var)
            && a_n.abs() > 1e-12
        {
            // Check proportionality: arg = k * den  <=>  a_n * b_d == b_n * a_d
            if (a_n * b_d - b_n * a_d).abs() < 1e-11 * (a_n.abs() + a_d.abs() + 1.0) {
                let (special_expr, label) = match fn_name.as_str() {
                    "sin" => (Expr::Call("Si".into(), arg.clone()), "Özel fonksiyon (sinüs integrali)"),
                    "cos" => (
                        Expr::Call("Ci".into(), Box::new(Expr::Abs(arg.clone()))),
                        "Özel fonksiyon (kosinüs integrali)",
                    ),
                    "exp" => (Expr::Call("Ei".into(), arg.clone()), "Özel fonksiyon (üstel integral)"),
                    _ => unreachable!(),
                };
                let res = Expr::Mul(
                    Box::new(c_num),
                    Box::new(div_by_linear_slope(special_expr, a_d)),
                );
                return Some((res, label));
            }
        }
    }

    // 1 / cos(u)^2 -> tan(u), 1 / sin(u)^2 -> -cot(u), 1 / cosh(u)^2 -> tanh(u), 1 / sinh(u)^2 -> -coth(u)
    // and 1 / cos(u) -> sec(u) table, 1 / sin(u) -> csc(u) table, etc.
    if !contains_var_calc(num, var) {
        if let Expr::Call(fn_name, arg) = den
            && let Some((a, _)) = as_linear_f64(arg, var)
            && a.abs() > 1e-12
        {
            let recip_name = match fn_name.as_str() {
                "cos" => Some("sec"),
                "sin" => Some("csc"),
                "tan" => Some("cot"),
                "cot" => Some("tan"),
                "cosh" => Some("sech"),
                "sinh" => Some("csch"),
                "tanh" => Some("coth"),
                "coth" => Some("tanh"),
                _ => None,
            };
            if let Some(rn) = recip_name
                && let Some(anti_u) = table_elementary_u(rn, arg)
            {
                return Some((
                    Expr::Mul(Box::new(num.clone()), Box::new(div_by_linear_slope(anti_u, a))),
                    "Tablo (doğrusal yerine koyma)",
                ));
            }
        }
        if let Expr::Pow(base, exp) = den
            && !contains_var_calc(exp, var)
            && let Ok(ev) = eval(exp, &HashMap::new())
            && (ev - 2.0).abs() < 1e-12
            && let Expr::Call(fn_name, arg) = base.as_ref()
            && let Some((a, _)) = as_linear_f64(arg, var)
            && a.abs() > 1e-12
        {
            let anti_u = match fn_name.as_str() {
                "cos" => Some(Expr::Call("tan".into(), arg.clone())),
                "sin" => Some(Expr::Neg(Box::new(Expr::Call("cot".into(), arg.clone())))),
                "cosh" => Some(Expr::Call("tanh".into(), arg.clone())),
                "sinh" => Some(Expr::Neg(Box::new(Expr::Call("coth".into(), arg.clone())))),
                _ => None,
            };
            if let Some(au) = anti_u {
                return Some((
                    Expr::Mul(Box::new(num.clone()), Box::new(div_by_linear_slope(au, a))),
                    "Tablo (temel türev tersi)",
                ));
            }
        }
    }

    None
}

/// Antiderivative F(u) of f(u) with respect to u.
pub(super) fn table_elementary_u(name: &str, u: &Expr) -> Option<Expr> {
    let u_box = || Box::new(u.clone());
    let u2 = || Expr::Pow(u_box(), Box::new(Expr::Num(2.0)));
    let half = || Expr::Div(Box::new(Expr::Num(1.0)), Box::new(Expr::Num(2.0)));

    let res = match name {
        "sinc" => Expr::Call("Si".into(), u_box()),
        "log1p" => {
            let shifted = Expr::Add(Box::new(Expr::Num(1.0)), u_box());
            Expr::Sub(Box::new(Expr::Mul(Box::new(shifted), Box::new(Expr::Call("log1p".into(), u_box())))), u_box())
        }
        // Basic trig
        "sin" => Expr::Neg(Box::new(Expr::Call("cos".into(), u_box()))),
        "cos" => Expr::Call("sin".into(), u_box()),
        "tan" => Expr::Neg(Box::new(Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call("cos".into(), u_box())))),
        ))),
        "cot" => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call("sin".into(), u_box())))),
        ),
        "sec" => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Add(
                Box::new(Expr::Call("sec".into(), u_box())),
                Box::new(Expr::Call("tan".into(), u_box())),
            )))),
        ),
        "csc" => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Sub(
                Box::new(Expr::Call("csc".into(), u_box())),
                Box::new(Expr::Call("cot".into(), u_box())),
            )))),
        ),

        // Hyperbolic
        "sinh" => Expr::Call("cosh".into(), u_box()),
        "cosh" => Expr::Call("sinh".into(), u_box()),
        "tanh" => Expr::Call("ln".into(), Box::new(Expr::Call("cosh".into(), u_box()))),
        "coth" => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call("sinh".into(), u_box())))),
        ),
        "sech" => Expr::Call("arctan".into(), Box::new(Expr::Call("sinh".into(), u_box()))),
        "csch" => Expr::Call(
            "ln".into(),
            Box::new(Expr::Abs(Box::new(Expr::Call(
                "tanh".into(),
                Box::new(Expr::Div(u_box(), Box::new(Expr::Num(2.0)))),
            )))),
        ),

        // Inverse trig
        "arcsin" | "asin" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("arcsin".into(), u_box())))),
            Box::new(Expr::Call(
                "sqrt".into(),
                Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
            )),
        ),
        "arccos" | "acos" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("arccos".into(), u_box())))),
            Box::new(Expr::Call(
                "sqrt".into(),
                Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
            )),
        ),
        "arctan" | "atan" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("arctan".into(), u_box())))),
            Box::new(Expr::Mul(
                Box::new(half()),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Add(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                )),
            )),
        ),
        "arccot" | "acot" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("arccot".into(), u_box())))),
            Box::new(Expr::Mul(
                Box::new(half()),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Add(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                )),
            )),
        ),
        // Domain-safe for both u > 1 and u < -1: u*arcsec(u) - acosh(|u|)
        "arcsec" | "asec" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("arcsec".into(), u_box())))),
            Box::new(Expr::Call("acosh".into(), Box::new(Expr::Abs(u_box())))),
        ),
        // Domain-safe for both u > 1 and u < -1: u*arccsc(u) + acosh(|u|)
        "arccsc" | "acsc" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("arccsc".into(), u_box())))),
            Box::new(Expr::Call("acosh".into(), Box::new(Expr::Abs(u_box())))),
        ),

        // Inverse hyperbolic
        "asinh" | "arsinh" | "arcsinh" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("asinh".into(), u_box())))),
            Box::new(Expr::Call(
                "sqrt".into(),
                Box::new(Expr::Add(Box::new(u2()), Box::new(Expr::Num(1.0)))),
            )),
        ),
        "acosh" | "arcosh" | "arccosh" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("acosh".into(), u_box())))),
            Box::new(Expr::Call(
                "sqrt".into(),
                Box::new(Expr::Sub(Box::new(u2()), Box::new(Expr::Num(1.0)))),
            )),
        ),
        "atanh" | "artanh" | "arctanh" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("atanh".into(), u_box())))),
            Box::new(Expr::Mul(
                Box::new(half()),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                )),
            )),
        ),
        "acoth" | "arcoth" | "arccoth" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("acoth".into(), u_box())))),
            Box::new(Expr::Mul(
                Box::new(half()),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Sub(Box::new(u2()), Box::new(Expr::Num(1.0)))),
                )),
            )),
        ),
        "asech" | "arsech" | "arcsech" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("asech".into(), u_box())))),
            Box::new(Expr::Call("arcsin".into(), u_box())),
        ),
        // Domain-safe for both u > 0 and u < 0: u*acsch(u) + asinh(|u|)
        "acsch" | "arcsch" | "arccsch" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("acsch".into(), u_box())))),
            Box::new(Expr::Call("asinh".into(), Box::new(Expr::Abs(u_box())))),
        ),

        // Exponentials, logarithms, roots
        "exp" => Expr::Call("exp".into(), u_box()),
        "ln" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("ln".into(), u_box())))),
            u_box(),
        ),
        "log" | "log10" => Expr::Div(
            Box::new(Expr::Sub(
                Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("ln".into(), u_box())))),
                u_box(),
            )),
            Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(10.0)))),
        ),
        "log2" => Expr::Div(
            Box::new(Expr::Sub(
                Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("ln".into(), u_box())))),
                u_box(),
            )),
            Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(2.0)))),
        ),
        "sqrt" => Expr::Mul(
            Box::new(Expr::Div(Box::new(Expr::Num(2.0)), Box::new(Expr::Num(3.0)))),
            Box::new(Expr::Pow(
                u_box(),
                Box::new(Expr::Div(Box::new(Expr::Num(3.0)), Box::new(Expr::Num(2.0)))),
            )),
        ),
        // Works on both negative and positive u without fractional-power domain issues
        "cbrt" => Expr::Mul(
            Box::new(Expr::Div(Box::new(Expr::Num(3.0)), Box::new(Expr::Num(4.0)))),
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("cbrt".into(), u_box())))),
        ),

        // Non-smooth & piecewise functions
        "abs" => Expr::Div(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Abs(u_box())))),
            Box::new(Expr::Num(2.0)),
        ),
        "sign" | "sgn" => Expr::Abs(u_box()),
        "heaviside" | "step" | "unit_step" | "H" => Expr::Call("ramp".into(), u_box()),
        "ramp" => Expr::Div(
            Box::new(Expr::Pow(
                Box::new(Expr::Call("ramp".into(), u_box())),
                Box::new(Expr::Num(2.0)),
            )),
            Box::new(Expr::Num(2.0)),
        ),

        // Error functions
        "erf" => Expr::Add(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("erf".into(), u_box())))),
            Box::new(Expr::Div(
                Box::new(Expr::Call("exp".into(), Box::new(Expr::Neg(Box::new(u2()))))),
                Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
            )),
        ),
        "erfc" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("erfc".into(), u_box())))),
            Box::new(Expr::Div(
                Box::new(Expr::Call("exp".into(), Box::new(Expr::Neg(Box::new(u2()))))),
                Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
            )),
        ),
        "erfi" => Expr::Sub(
            Box::new(Expr::Mul(u_box(), Box::new(Expr::Call("erfi".into(), u_box())))),
            Box::new(Expr::Div(
                Box::new(Expr::Call("exp".into(), Box::new(u2()))),
                Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
            )),
        ),

        _ => return None,
    };
    Some(res)
}
