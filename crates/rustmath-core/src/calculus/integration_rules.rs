use super::*;
use super::integration_table::{as_linear_f64, div_by_linear_slope, nice_num, scale_by_const};
use crate::simplify_algebraic;

// ============================================================================
// Stage 2: Generic u-Substitution & Logarithmic Derivative
// ============================================================================

/// Try logarithmic derivative `c * f'(x) / f(x) -> c * ln|f(x)|` and general u-substitution
/// `h(g(x)) * g'(x) * c -> H(g(x)) * c`.
pub(super) fn try_u_substitution_general(
    expr: &Expr,
    var: &str,
    depth: u8,
) -> Option<(Expr, &'static str)> {
    if depth >= 6 {
        return None;
    }

    // 1. Direct logarithmic derivative: num / den where num / den' is constant
    if let Expr::Div(num, den) = expr
        && contains_var_calc(den, var)
        && let Some(ratio) = constant_ratio_over_deriv_expr(num, den, var)
    {
        return Some((
            Expr::Mul(
                Box::new(ratio),
                Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(den.clone())))),
            ),
            "Değişken değiştirme (f'/f → ln|f|)",
        ));
    }

    // 2. Collect candidate inner subexpressions g(x) from expr
    let mut candidates: Vec<Expr> = Vec::new();
    collect_usub_candidates(expr, var, &mut candidates);

    for cand in candidates {
        if let Some(res) = try_usub_with_candidate(expr, &cand, var, depth) {
            return Some((res, "Değişken değiştirme (u-dönüşümü)"));
        }
    }

    None
}

fn collect_usub_candidates(expr: &Expr, var: &str, out: &mut Vec<Expr>) {
    let mut push_unique = |e: Expr| {
        if !contains_var_calc(&e, var) {
            return;
        }
        // Skip trivial var itself or exact copy of top-level expr
        if matches!(&e, Expr::Var(v) if v == var) || &e == expr {
            return;
        }
        if !out.contains(&e) {
            out.push(e);
        }
    };

    fn walk<F: FnMut(Expr)>(e: &Expr, var: &str, push: &mut F) {
        if !contains_var_calc(e, var) {
            return;
        }
        match e {
            Expr::Call(name, arg) => {
                // Both the function call itself (e.g. ln(x), sin(x), exp(x), arctan(x), sqrt(x))
                // and its argument (e.g. x^2 in exp(x^2), 1+x^2 in sqrt(1+x^2)) are prime candidates.
                push(e.clone());
                push(arg.as_ref().clone());
                // If exp(k * w) with integer k >= 2 or k <= -1, also suggest exp(w)
                if name == "exp"
                    && let Some((a, b)) = as_linear_f64(arg, var)
                        && a.abs() > 1e-12
                        && b.abs() < 1e-12
                        && (a - 1.0).abs() > 1e-12
                        && (a - a.round()).abs() < 1e-12
                        && a.abs() <= 4.0
                    {
                        push(Expr::Call("exp".into(), Box::new(Expr::Var(var.into()))));
                    }
                walk(arg, var, push);
            }
            Expr::Pow(base, exp) => {
                if !contains_var_calc(exp, var) {
                    push(base.as_ref().clone());
                } else if !contains_var_calc(base, var) {
                    push(exp.as_ref().clone());
                    push(e.clone());
                }
                walk(base, var, push);
                walk(exp, var, push);
            }
            Expr::Add(a, b) | Expr::Sub(a, b) => {
                // Sums like `1 + x^2`, `1 + sin(x)^2`, `x^2 + x + 1` are great u-sub candidates
                push(e.clone());
                walk(a, var, push);
                walk(b, var, push);
            }
            Expr::Mul(a, b) | Expr::Div(a, b) => {
                walk(a, var, push);
                walk(b, var, push);
            }
            Expr::Neg(a) | Expr::Abs(a) => {
                walk(a, var, push);
            }
            _ => {}
        }
    }

    walk(expr, var, &mut push_unique);
}

fn try_usub_with_candidate(expr: &Expr, g: &Expr, var: &str, depth: u8) -> Option<Expr> {
    let dg = simplify(&differentiate(g, var).ok()?);
    if matches!(dg, Expr::Num(v) if v.abs() < 1e-14) {
        return None;
    }

    // Rewrite exp(k*w) -> exp(w)^k if g == exp(w)
    let prepared = if let Expr::Call(name, arg) = g
        && name == "exp"
    {
        rewrite_exp_multiples(expr, arg, var)
    } else {
        expr.clone()
    };

    let dummy = "__u_sub";
    let u_var = Expr::Var(dummy.into());

    // Flatten multiplicative factors into (num_factors, den_factors)
    let mut num_factors = Vec::new();
    let mut den_factors = Vec::new();
    collect_mul_div_factors(&prepared, true, &mut num_factors, &mut den_factors);

    let mut u_num = Vec::new();
    let mut u_den = Vec::new();
    let mut x_num = Vec::new();
    let mut x_den = Vec::new();

    for f in num_factors {
        let rep = replace_subexpr_smart(&f, g, &u_var, var);
        if !contains_var_calc(&rep, var) {
            u_num.push(rep);
        } else {
            x_num.push(f);
        }
    }
    for f in den_factors {
        let rep = replace_subexpr_smart(&f, g, &u_var, var);
        if !contains_var_calc(&rep, var) {
            u_den.push(rep);
        } else {
            x_den.push(f);
        }
    }

    let h_u = build_ratio(&u_num, &u_den);
    let rem_x = build_ratio(&x_num, &x_den);

    // Must have actually replaced something involving var into h_u
    if !contains_var_calc(&h_u, dummy) {
        return None;
    }

    // Case A: rem_x / dg is constant c (algebraic or numeric equivalence!)
    if let Some(c_expr) = constant_ratio_expr(&rem_x, &dg, var) {
        let integrand_u = simplify(&Expr::Mul(Box::new(c_expr), Box::new(h_u.clone())));
        if !contains_var_calc(&integrand_u, var) && !is_same_complexity_linear(&integrand_u, dummy, expr, var, g)
            && let Ok((anti_u, _)) = super::integration::integrate_staged(&integrand_u, dummy, depth + 1) {
                return Some(substitute(&anti_u, dummy, g));
            }
    }

    // Case B: rem_x / dg simplifies to a pure function of u = g(x)
    // (e.g. g = exp(x) => dg = exp(x) = u, or g = sqrt(x) => dg = 1/(2u))
    let dg_u = replace_subexpr_smart(&dg, g, &u_var, var);
    if !contains_var_calc(&rem_x, var) && !contains_var_calc(&dg_u, var) {
        let raw_u = cancel_common_factors(&Expr::Div(
            Box::new(Expr::Mul(Box::new(rem_x.clone()), Box::new(h_u.clone()))),
            Box::new(dg_u),
        ));
        let integrand_u = simplify_algebraic(&raw_u);
        if !contains_var_calc(&integrand_u, var)
            && !is_same_complexity_linear(&integrand_u, dummy, expr, var, g)
            && let Ok((anti_u, _)) = super::integration::integrate_staged(&integrand_u, dummy, depth + 1) {
                return Some(substitute(&anti_u, dummy, g));
            }
    }

    // Case C: simplify_algebraic(rem_x / dg) and replace g -> u (handles e.g. x^3 * exp(x^2)!)
    let quot = simplify_algebraic(&Expr::Div(Box::new(rem_x), Box::new(dg)));
    let quot_u = replace_subexpr_smart(&quot, g, &u_var, var);
    if !contains_var_calc(&quot_u, var) {
        let raw_u = cancel_common_factors(&Expr::Mul(Box::new(quot_u), Box::new(h_u)));
        let integrand_u = simplify_algebraic(&raw_u);
        if !contains_var_calc(&integrand_u, var)
            && !is_same_complexity_linear(&integrand_u, dummy, expr, var, g)
            && let Ok((anti_u, _)) = super::integration::integrate_staged(&integrand_u, dummy, depth + 1) {
                return Some(substitute(&anti_u, dummy, g));
            }
    }

    None
}

/// Flatten a product/quotient and cancel identical multiplicative factors between numerator and denominator.
fn cancel_common_factors(expr: &Expr) -> Expr {
    let mut num = Vec::new();
    let mut den = Vec::new();
    collect_mul_div_factors(expr, true, &mut num, &mut den);
    let mut i = 0;
    while i < num.len() {
        if let Some(j) = den.iter().position(|d| d == &num[i]) {
            num.remove(i);
            den.remove(j);
        } else {
            i += 1;
        }
    }
    build_ratio(&num, &den)
}

/// Prevent infinite recursion when g is linear `a*x + b` and integrand_u is essentially the same expr.
fn is_same_complexity_linear(
    integrand_u: &Expr,
    dummy: &str,
    orig: &Expr,
    var: &str,
    g: &Expr,
) -> bool {
    if as_linear_f64(g, var).is_some() {
        let back = substitute(integrand_u, dummy, &Expr::Var(var.into()));
        if &back == orig {
            return true;
        }
    }
    false
}

/// Rewrite `exp(k * w)` as `exp(w)^k` for integer `k` (`|k| <= 6`) so substituting `u = exp(w)` works.
fn rewrite_exp_multiples(expr: &Expr, w: &Expr, var: &str) -> Expr {
    match expr {
        Expr::Call(name, arg) if name == "exp" && arg.as_ref() != w => {
            if let (Some((a1, b1)), Some((a0, b0))) = (as_linear_f64(arg, var), as_linear_f64(w, var))
                && a0.abs() > 1e-12
            {
                let k = a1 / a0;
                if (k - k.round()).abs() < 1e-12 && k.abs() >= 1.0 && k.abs() <= 6.0 {
                    let ki = k.round() as i32;
                    let shift = b1 - (ki as f64) * b0;
                    let exp_w = Expr::Call("exp".into(), Box::new(w.clone()));
                    let pow_e = if ki == 1 {
                        exp_w
                    } else if ki == -1 {
                        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(exp_w))
                    } else if ki > 1 {
                        Expr::Pow(Box::new(exp_w), Box::new(Expr::Num(ki as f64)))
                    } else {
                        Expr::Div(
                            Box::new(Expr::Num(1.0)),
                            Box::new(Expr::Pow(Box::new(exp_w), Box::new(Expr::Num((-ki) as f64)))),
                        )
                    };
                    if shift.abs() < 1e-12 {
                        return pow_e;
                    } else {
                        return Expr::Mul(
                            Box::new(Expr::Call("exp".into(), Box::new(nice_num(shift)))),
                            Box::new(pow_e),
                        );
                    }
                }
            }
            Expr::Call(name.clone(), Box::new(rewrite_exp_multiples(arg, w, var)))
        }
        Expr::Neg(a) => Expr::Neg(Box::new(rewrite_exp_multiples(a, w, var))),
        Expr::Abs(a) => Expr::Abs(Box::new(rewrite_exp_multiples(a, w, var))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(rewrite_exp_multiples(a, w, var)),
            Box::new(rewrite_exp_multiples(b, w, var)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(rewrite_exp_multiples(a, w, var)),
            Box::new(rewrite_exp_multiples(b, w, var)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(rewrite_exp_multiples(a, w, var)),
            Box::new(rewrite_exp_multiples(b, w, var)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(rewrite_exp_multiples(a, w, var)),
            Box::new(rewrite_exp_multiples(b, w, var)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(rewrite_exp_multiples(a, w, var)),
            Box::new(rewrite_exp_multiples(b, w, var)),
        ),
        Expr::Call(n, a) => Expr::Call(n.clone(), Box::new(rewrite_exp_multiples(a, w, var))),
        other => other.clone(),
    }
}

/// Replace `target` with `rep`, also handling `x^(k*q)` when `target == x^k` and `c*target` linearity.
fn replace_subexpr_smart(expr: &Expr, target: &Expr, rep: &Expr, var: &str) -> Expr {
    if expr == target {
        return rep.clone();
    }
    // If target is x^k (integer k >= 2) and expr is x^n with n multiple of k -> rep^(n/k)
    if let Expr::Pow(tb, te) = target
        && matches!(tb.as_ref(), Expr::Var(v) if v == var)
        && let Ok(kv) = eval(te, &HashMap::new())
        && (kv - kv.round()).abs() < 1e-12
        && kv >= 2.0
    {
        let k = kv.round() as i32;
        if let Expr::Pow(eb, ee) = expr
            && matches!(eb.as_ref(), Expr::Var(v) if v == var)
            && let Ok(nv) = eval(ee, &HashMap::new())
            && (nv - nv.round()).abs() < 1e-12
        {
            let n = nv.round() as i32;
            if n > 0 && n % k == 0 {
                let q = n / k;
                return if q == 1 {
                    rep.clone()
                } else {
                    Expr::Pow(Box::new(rep.clone()), Box::new(Expr::Num(q as f64)))
                };
            }
        }
    }
    match expr {
        Expr::Neg(a) => Expr::Neg(Box::new(replace_subexpr_smart(a, target, rep, var))),
        Expr::Abs(a) => Expr::Abs(Box::new(replace_subexpr_smart(a, target, rep, var))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(replace_subexpr_smart(a, target, rep, var)),
            Box::new(replace_subexpr_smart(b, target, rep, var)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(replace_subexpr_smart(a, target, rep, var)),
            Box::new(replace_subexpr_smart(b, target, rep, var)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(replace_subexpr_smart(a, target, rep, var)),
            Box::new(replace_subexpr_smart(b, target, rep, var)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(replace_subexpr_smart(a, target, rep, var)),
            Box::new(replace_subexpr_smart(b, target, rep, var)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(replace_subexpr_smart(a, target, rep, var)),
            Box::new(replace_subexpr_smart(b, target, rep, var)),
        ),
        Expr::Call(n, a) => Expr::Call(n.clone(), Box::new(replace_subexpr_smart(a, target, rep, var))),
        other => other.clone(),
    }
}

pub(super) fn collect_mul_div_factors(
    expr: &Expr,
    in_num: bool,
    num: &mut Vec<Expr>,
    den: &mut Vec<Expr>,
) {
    match expr {
        Expr::Mul(a, b) => {
            collect_mul_div_factors(a, in_num, num, den);
            collect_mul_div_factors(b, in_num, num, den);
        }
        Expr::Div(a, b) => {
            collect_mul_div_factors(a, in_num, num, den);
            collect_mul_div_factors(b, !in_num, num, den);
        }
        Expr::Neg(a) => {
            num.push(Expr::Num(-1.0));
            collect_mul_div_factors(a, in_num, num, den);
        }
        other => {
            if !matches!(other, Expr::Num(v) if (*v - 1.0).abs() < 1e-14) {
                if in_num {
                    num.push(other.clone());
                } else {
                    den.push(other.clone());
                }
            }
        }
    }
}

pub(super) fn build_ratio(num: &[Expr], den: &[Expr]) -> Expr {
    let n = num
        .iter()
        .cloned()
        .reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b)))
        .unwrap_or(Expr::Num(1.0));
    if den.is_empty() {
        n
    } else {
        let d = den
            .iter()
            .cloned()
            .reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b)))
            .unwrap();
        Expr::Div(Box::new(n), Box::new(d))
    }
}

/// Check if `num / u'(x)` is constant in `var` (both algebraically and numerically).
pub(super) fn constant_ratio_over_deriv_expr(num: &Expr, u: &Expr, var: &str) -> Option<Expr> {
    let du = simplify(&differentiate(u, var).ok()?);
    constant_ratio_expr(num, &du, var)
}

/// Check if `a / b` is independent of `var`: first via algebraic simplification, then via
/// numerical sampling at 5+ domain points (catches trig/hyperbolic identities like sec^2 / (1/cos^2)).
pub(super) fn constant_ratio_expr(a: &Expr, b: &Expr, var: &str) -> Option<Expr> {
    let q = crate::simplify_algebraic(&Expr::Div(Box::new(a.clone()), Box::new(b.clone())));
    if !contains_var_calc(&q, var)
        && (eval(&q, &HashMap::new()).is_ok_and(|v| v.is_finite()) || has_extra_free_vars(&q, var)) {
            return Some(q);
        }

    // Numeric equivalence check at multiple sample points (only when no unbound extra parameters)
    if has_extra_free_vars(a, var) || has_extra_free_vars(b, var) {
        return None;
    }
    const PROBES: [f64; 12] = [
        0.23, 0.47, 0.71, 1.13, 1.67, 2.29, 3.17, -0.31, -0.67, -1.27, -2.11, 4.37,
    ];
    let mut env = HashMap::new();
    let mut ratios: Vec<f64> = Vec::new();
    for &x in &PROBES {
        env.insert(var.to_string(), x);
        if let (Ok(va), Ok(vb)) = (eval(a, &env), eval(b, &env))
            && va.is_finite()
            && vb.is_finite()
            && vb.abs() > 1e-9
            && va.abs() < 1e10
        {
            let r = va / vb;
            if r.is_finite() {
                ratios.push(r);
                if ratios.len() >= 6 {
                    break;
                }
            }
        }
    }
    if ratios.len() < 4 {
        return None;
    }
    let r0 = ratios[0];
    if r0.abs() < 1e-13 {
        return None;
    }
    let tol = 1e-8 * (1.0 + r0.abs());
    if ratios.iter().all(|&r| (r - r0).abs() <= tol) {
        Some(nice_num(r0))
    } else {
        None
    }
}

fn has_extra_free_vars(expr: &Expr, var: &str) -> bool {
    let mut vars = BTreeSet::new();
    crate::cas::collect_vars(expr, &mut vars);
    vars.remove(var);
    vars.remove("pi");
    vars.remove("π");
    vars.remove("e");
    !vars.is_empty()
}

// ============================================================================
// Stage 3: Integration by Parts (Cyclic + LIATE Heuristic)
// ============================================================================

/// Try Integration by Parts:
/// 1. Cyclic closed forms: e^{ax+c} sin/cos/sinh/cosh(bx+d), sin/cos(k*ln(ax+b)), x^m sin/cos(k*ln x)
/// 2. Standalone ln(g(x)) (e.g. ln(x^2+1)) and ln(ax+b)^n
/// 3. Products & quotients: x^m * ln(x)^n (any rational m != -1, incl. negative via Div),
///    x^n * exp(a*x^2 + b*x + c) (Gaussian polynomial reduction -> erf/erfi),
///    x^n * c^(a*x + b) (closed-form tabular IBP),
///    and general LIATE heuristic on products & quotients (e.g. arctan(x)/x^2).
pub(super) fn try_ibp_general(expr: &Expr, var: &str, depth: u8) -> Option<(Expr, &'static str)> {
    if depth >= 8 {
        return None;
    }

    // 1. Standalone sin(k*ln(ax+b)) or cos(k*ln(ax+b))
    if let Expr::Call(name, arg) = expr
        && matches!(name.as_str(), "sin" | "cos")
        && let Some((k, u, a)) = match_k_ln_linear(arg, var)
    {
        let anti_u = cyclic_power_trig_ln(0.0, k, name, &u)?;
        return Some((div_by_linear_slope(anti_u, a), "Kısmi integrasyon (döngüsel)"));
    }

    // 2a. Standalone ln(a*x + b)^n (integer n >= 2)
    if let Expr::Pow(base, exp) = expr
        && let Expr::Call(name, arg) = base.as_ref()
        && name == "ln"
        && let Some((a, _)) = as_linear_f64(arg, var)
        && a.abs() > 1e-12
        && !contains_var_calc(exp, var)
        && let Ok(ev) = eval(exp, &HashMap::new())
        && (ev - ev.round()).abs() < 1e-12
        && (2.0..=8.0).contains(&ev)
    {
        let n = ev.round() as u32;
        let anti_u = integrate_ln_power_u(arg, n);
        return Some((div_by_linear_slope(anti_u, a), "Kısmi integrasyon (LIATE)"));
    }

    // 2b. Standalone ln(p(x)) / ln(p(x))^k / inverse trig or hyperbolic of non-linear arg:
    //     u = f(x), dv = 1 -> x * f(x) - ∫ x * f'(x) dx (e.g. ln(x^2 + 1) -> x ln(x^2+1) - 2x + 2 arctan(x))
    if depth < 5 && is_standalone_ibp_candidate(expr, var)
        && let Ok(du_raw) = differentiate(expr, var) {
            let x_var = Expr::Var(var.into());
            let v_du = super::integration::flatten_fraction_product(&Expr::Mul(
                Box::new(x_var.clone()),
                Box::new(simplify(&du_raw)),
            ));
            let v_du_simp = simplify(&v_du);
            if let Ok((rest, _)) = super::integration::integrate_staged(&v_du_simp, var, depth + 1) {
                let uv = Expr::Mul(Box::new(x_var), Box::new(expr.clone()));
                return Some((Expr::Sub(Box::new(uv), Box::new(rest)), "Kısmi integrasyon (LIATE)"));
            }
        }

    // 3. Product AND quotient cases
    if !matches!(expr, Expr::Mul(_, _) | Expr::Div(_, _)) {
        return None;
    }

    // 3a. x^m * ln(x)^n (including quotients like ln(x)/x^2, ln(x)/sqrt(x), ln(x)^2/x^3; any rational m != -1)
    if let Some(res) = try_general_power_ln_power(expr, var) {
        return Some((res, "Kısmi integrasyon (LIATE)"));
    }

    if let Expr::Mul(l, r) = expr {
        // 3b. Cyclic: exp(a*x+c) * sin/cos/sinh/cosh(b*x+d)
        if let Some(res) = try_cyclic_exp_trig(l, r, var)
            .or_else(|| try_cyclic_exp_trig(r, l, var))
        {
            return Some((res, "Kısmi integrasyon (döngüsel)"));
        }

        // 3c. Cyclic: x^m * sin(k*ln(x)) or x^m * cos(k*ln(x))
        if let Some(res) = try_poly_trig_ln(l, r, var)
            .or_else(|| try_poly_trig_ln(r, l, var))
        {
            return Some((res, "Kısmi integrasyon (döngüsel)"));
        }

        // 3d. Gaussian polynomial reduction: x^n * exp(a*x^2 + b*x + c) -> poly * exp + erf/erfi
        if let Some(res) = try_poly_gaussian_exp(l, r, var)
            .or_else(|| try_poly_gaussian_exp(r, l, var))
        {
            return Some((res, "Kısmi integrasyon (Gauss indirgeme)"));
        }

        // 3e. Tabular IBP: x^n * c^(a*x + b) (exact closed-form sum, incl. x^n * a^x and x^n * 2^x)
        if let Some(res) = try_poly_base_exp(l, r, var)
            .or_else(|| try_poly_base_exp(r, l, var))
        {
            return Some((res, "Kısmi integrasyon (LIATE)"));
        }
    }

    // 3f. General LIATE heuristic on products and quotients (e.g. arctan(x)/x^2, arcsin(x)/x^2)
    if let Some(res) = try_liate_ibp(expr, var, depth) {
        return Some((res, "Kısmi integrasyon (LIATE)"));
    }

    None
}

fn is_standalone_ibp_candidate(expr: &Expr, var: &str) -> bool {
    match expr {
        Expr::Call(name, arg) => {
            matches!(
                name.as_str(),
                "ln" | "arcsin" | "arccos" | "arctan" | "arccot" | "asinh" | "acosh" | "atanh"
            ) && contains_var_calc(arg, var)
                && as_linear_f64(arg, var).is_none()
        }
        Expr::Pow(base, exp) if !contains_var_calc(exp, var) => {
            if let Expr::Call(name, arg) = base.as_ref()
                && name == "ln"
                && contains_var_calc(arg, var)
                && as_linear_f64(arg, var).is_none()
            {
                eval(exp, &HashMap::new())
                    .ok()
                    .is_some_and(|e| (e - e.round()).abs() < 1e-12 && (2.0..=4.0).contains(&e))
            } else {
                false
            }
        }
        _ => false,
    }
}

/// Integrate any product/quotient of `c * x^m * ln(x)^n` for rational/real `m != -1` and integer `n >= 1`.
/// Covers `ln(x)/x^2`, `ln(x)/sqrt(x)`, `x^(-3/2)*ln(x)`, `x^2*ln(x)^2`, etc.
fn try_general_power_ln_power(expr: &Expr, var: &str) -> Option<Expr> {
    let mut num = Vec::new();
    let mut den = Vec::new();
    collect_mul_div_factors(expr, true, &mut num, &mut den);

    let mut total_power = 0.0_f64;
    let mut coeff = 1.0_f64;
    let mut ln_power: u32 = 0;

    for f in num {
        if !contains_var_calc(&f, var) {
            coeff *= eval(&f, &HashMap::new()).ok()?;
        } else if let Some(k) = extract_ln_var_power(&f, var) {
            ln_power = ln_power.checked_add(k)?;
        } else if let Some((p, c)) = extract_poly_power_f64(&f, var) {
            total_power += p;
            coeff *= c;
        } else {
            return None;
        }
    }
    for f in den {
        if !contains_var_calc(&f, var) {
            let d = eval(&f, &HashMap::new()).ok()?;
            if d.abs() < 1e-14 {
                return None;
            }
            coeff /= d;
        } else if let Some((p, c)) = extract_poly_power_f64(&f, var) {
            if c.abs() < 1e-14 {
                return None;
            }
            total_power -= p;
            coeff /= c;
        } else {
            return None;
        }
    }

    if ln_power == 0 || ln_power > 8 || (total_power + 1.0).abs() < 1e-12 {
        return None;
    }
    let res = integrate_xm_ln_n(var, total_power, ln_power);
    Some(scale_by_const(res, coeff))
}

fn extract_ln_var_power(expr: &Expr, var: &str) -> Option<u32> {
    match expr {
        Expr::Call(name, arg) if name == "ln" && matches!(arg.as_ref(), Expr::Var(v) if v == var) => {
            Some(1)
        }
        Expr::Pow(base, exp) if !contains_var_calc(exp, var) => {
            if let Expr::Call(name, arg) = base.as_ref()
                && name == "ln"
                && matches!(arg.as_ref(), Expr::Var(v) if v == var)
            {
                let ev = eval(exp, &HashMap::new()).ok()?;
                if (ev - ev.round()).abs() < 1e-12 && (1.0..=8.0).contains(&ev) {
                    return Some(ev.round() as u32);
                }
            }
            None
        }
        _ => None,
    }
}

/// Gaussian polynomial IBP reduction: `∫ x^n * exp(a*x^2 + b*x + c) dx` for integer `1 <= n <= 10`, `a != 0`.
fn try_poly_gaussian_exp(poly_side: &Expr, exp_side: &Expr, var: &str) -> Option<Expr> {
    let Expr::Call(name, arg) = exp_side else {
        return None;
    };
    if name != "exp" {
        return None;
    }
    let (a, b, _) = super::integration_table::as_quadratic_in(arg, var)?;
    if a.abs() < 1e-12 {
        return None;
    }
    let (m, coeff) = extract_poly_power_f64(poly_side, var)?;
    if (m - m.round()).abs() > 1e-12 || m < 1.0 || m > 10.0 {
        return None;
    }
    let n = m.round() as u32;
    let res = integrate_xn_exp_quad(var, n, a, b, exp_side)?;
    Some(scale_by_const(res, coeff))
}

/// Recursive reduction:
/// `∫ x^n e^{Q} dx = (x^{n-1}/(2a)) e^Q - ((n-1)/(2a)) ∫ x^{n-2} e^Q dx - (b/(2a)) ∫ x^{n-1} e^Q dx`.
fn integrate_xn_exp_quad(var: &str, n: u32, a: f64, b: f64, exp_q: &Expr) -> Option<Expr> {
    if n == 0 {
        let (base, _) = super::integration_table::try_table_integrate(exp_q, var)?;
        return Some(base);
    }
    let two_a = 2.0 * a;
    let x_nm1 = if n == 1 {
        Expr::Num(1.0)
    } else if n == 2 {
        Expr::Var(var.into())
    } else {
        Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num((n - 1) as f64)))
    };
    let lead = if x_nm1 == Expr::Num(1.0) {
        Expr::Div(Box::new(exp_q.clone()), Box::new(nice_num(two_a)))
    } else {
        Expr::Div(
            Box::new(Expr::Mul(Box::new(x_nm1), Box::new(exp_q.clone()))),
            Box::new(nice_num(two_a)),
        )
    };
    let mut acc = lead;
    if n >= 2 {
        let prev2 = integrate_xn_exp_quad(var, n - 2, a, b, exp_q)?;
        let term = scale_by_const(prev2, -((n - 1) as f64) / two_a);
        acc = Expr::Add(Box::new(acc), Box::new(term));
    }
    if b.abs() > 1e-13 {
        let prev1 = integrate_xn_exp_quad(var, n - 1, a, b, exp_q)?;
        let term = scale_by_const(prev1, -b / two_a);
        acc = Expr::Add(Box::new(acc), Box::new(term));
    }
    Some(acc)
}

/// Exact closed-form tabular IBP for `∫ x^n * base^(a*x + b) dx` (integer `1 <= n <= 10`,
/// constant `base` not containing `var`, linear exponent `a*x + b` with `a != 0`).
fn try_poly_base_exp(poly_side: &Expr, pow_side: &Expr, var: &str) -> Option<Expr> {
    let Expr::Pow(base, exp) = pow_side else {
        return None;
    };
    if contains_var_calc(base, var) {
        return None;
    }
    let (a, _) = as_linear_f64(exp, var)?;
    if a.abs() < 1e-12 {
        return None;
    }
    let (m, coeff) = extract_poly_power_f64(poly_side, var)?;
    if (m - m.round()).abs() > 1e-12 || m < 1.0 || m > 10.0 {
        return None;
    }
    let n = m.round() as u32;
    let ln_base = if matches!(base.as_ref(), Expr::Var(s) if s == "e") {
        Expr::Num(1.0)
    } else {
        Expr::Call("ln".into(), base.clone())
    };
    let alpha = simplify(&Expr::Mul(Box::new(nice_num(a)), Box::new(ln_base)));

    // ∑_{k=0}^n (-1)^k * (n! / (n-k)!) * x^(n-k) / alpha^(k+1)
    let mut sum_terms: Vec<Expr> = Vec::new();
    let mut falling = 1.0_f64;
    for k in 0..=n {
        if k > 0 {
            falling *= (n - k + 1) as f64;
        }
        let rem_pow = n - k;
        let x_part = if rem_pow == 0 {
            Expr::Num(1.0)
        } else if rem_pow == 1 {
            Expr::Var(var.into())
        } else {
            Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(rem_pow as f64)))
        };
        let numer = if (falling - 1.0).abs() < 1e-12 {
            x_part
        } else if x_part == Expr::Num(1.0) {
            Expr::Num(falling)
        } else {
            Expr::Mul(Box::new(Expr::Num(falling)), Box::new(x_part))
        };
        let denom = if k == 0 {
            alpha.clone()
        } else {
            Expr::Pow(Box::new(alpha.clone()), Box::new(Expr::Num((k + 1) as f64)))
        };
        let frac = Expr::Div(Box::new(numer), Box::new(denom));
        let signed = if k % 2 == 1 {
            Expr::Neg(Box::new(frac))
        } else {
            frac
        };
        sum_terms.push(signed);
    }
    let poly_sum = sum_terms
        .into_iter()
        .reduce(|acc, t| Expr::Add(Box::new(acc), Box::new(t)))?;
    let total = Expr::Mul(Box::new(pow_side.clone()), Box::new(poly_sum));
    Some(scale_by_const(total, coeff))
}

fn match_k_ln_linear(expr: &Expr, var: &str) -> Option<(f64, Expr, f64)> {
    let (c_expr, core) = super::integration::split_const_factor(expr, var);
    let k = eval(&c_expr, &HashMap::new()).ok()?;
    if k.abs() < 1e-12 {
        return None;
    }
    let Expr::Call(name, arg) = core else {
        return None;
    };
    if name != "ln" {
        return None;
    }
    let (a, _) = as_linear_f64(&arg, var)?;
    if a.abs() < 1e-12 {
        return None;
    }
    Some((k, *arg, a))
}

/// ∫ u^m * sin(k * ln(u)) du = u^(m+1) / ((m+1)^2 + k^2) * ((m+1)*sin(k*ln u) - k*cos(k*ln u))
/// ∫ u^m * cos(k * ln(u)) du = u^(m+1) / ((m+1)^2 + k^2) * ((m+1)*cos(k*ln u) + k*sin(k*ln u))
fn cyclic_power_trig_ln(m: f64, k: f64, trig: &str, u: &Expr) -> Option<Expr> {
    let mp1 = m + 1.0;
    let denom = mp1 * mp1 + k * k;
    if denom < 1e-12 {
        return None;
    }
    let k_ln_u = scale_by_const(Expr::Call("ln".into(), Box::new(u.clone())), k);
    let sin_term = Expr::Call("sin".into(), Box::new(k_ln_u.clone()));
    let cos_term = Expr::Call("cos".into(), Box::new(k_ln_u));

    let inner = if trig == "sin" {
        Expr::Sub(
            Box::new(scale_by_const(sin_term, mp1)),
            Box::new(scale_by_const(cos_term, k)),
        )
    } else {
        Expr::Add(
            Box::new(scale_by_const(cos_term, mp1)),
            Box::new(scale_by_const(sin_term, k)),
        )
    };
    let u_pow = if (mp1 - 1.0).abs() < 1e-12 {
        u.clone()
    } else {
        Expr::Pow(Box::new(u.clone()), Box::new(nice_num(mp1)))
    };
    Some(Expr::Div(
        Box::new(Expr::Mul(Box::new(u_pow), Box::new(inner))),
        Box::new(nice_num(denom)),
    ))
}

fn try_poly_trig_ln(a: &Expr, b: &Expr, var: &str) -> Option<Expr> {
    let (n, coeff) = extract_poly_power_f64(a, var)?;
    let Expr::Call(name, arg) = b else {
        return None;
    };
    if !matches!(name.as_str(), "sin" | "cos") {
        return None;
    }
    let (k, u, slope) = match_k_ln_linear(arg, var)?;
    if (slope - 1.0).abs() > 1e-12 || !matches!(u, Expr::Var(ref v) if v == var) {
        return None;
    }
    let res = cyclic_power_trig_ln(n, k, name, &u)?;
    Some(scale_by_const(res, coeff))
}

fn integrate_ln_power_u(u: &Expr, n: u32) -> Expr {
    if n == 0 {
        return u.clone();
    }
    let ln_u = Expr::Call("ln".into(), Box::new(u.clone()));
    let ln_pow = if n == 1 {
        ln_u
    } else {
        Expr::Pow(Box::new(ln_u), Box::new(Expr::Num(n as f64)))
    };
    let first = Expr::Mul(Box::new(u.clone()), Box::new(ln_pow));
    let rest = integrate_ln_power_u(u, n - 1);
    Expr::Sub(
        Box::new(first),
        Box::new(scale_by_const(rest, n as f64)),
    )
}

fn integrate_xm_ln_n(var: &str, m: f64, n: u32) -> Expr {
    let mp1 = m + 1.0;
    let x_var = Expr::Var(var.into());
    let ln_x = Expr::Call("ln".into(), Box::new(x_var.clone()));
    let ln_pow = if n == 0 {
        None
    } else if n == 1 {
        Some(ln_x)
    } else {
        Some(Expr::Pow(Box::new(ln_x), Box::new(Expr::Num(n as f64))))
    };

    let build_term = |extra: Option<Expr>| -> Expr {
        let abs_mp1 = mp1.abs();
        let coeff_den = if (abs_mp1 - 1.0).abs() < 1e-12 {
            None
        } else {
            Some(nice_num(abs_mp1))
        };
        let (x_in_num, x_in_den) = if (mp1 - 1.0).abs() < 1e-12 {
            (Some(x_var.clone()), None)
        } else if (mp1 + 1.0).abs() < 1e-12 {
            (None, Some(x_var.clone()))
        } else if (mp1 - 0.5).abs() < 1e-12 {
            (Some(Expr::Call("sqrt".into(), Box::new(x_var.clone()))), None)
        } else if (mp1 + 0.5).abs() < 1e-12 {
            (None, Some(Expr::Call("sqrt".into(), Box::new(x_var.clone()))))
        } else if mp1 < 0.0 {
            (
                None,
                Some(Expr::Pow(Box::new(x_var.clone()), Box::new(nice_num(-mp1)))),
            )
        } else {
            (
                Some(Expr::Pow(Box::new(x_var.clone()), Box::new(nice_num(mp1)))),
                None,
            )
        };
        let num = match (x_in_num, extra) {
            (Some(a), Some(b)) => Expr::Mul(Box::new(a), Box::new(b)),
            (Some(a), None) => a,
            (None, Some(b)) => b,
            (None, None) => Expr::Num(1.0),
        };
        let den = match (coeff_den, x_in_den) {
            (Some(a), Some(b)) => Some(Expr::Mul(Box::new(a), Box::new(b))),
            (Some(a), None) => Some(a),
            (None, Some(b)) => Some(b),
            (None, None) => None,
        };
        let mag = match den {
            Some(d) => Expr::Div(Box::new(num), Box::new(d)),
            None => num,
        };
        if mp1 < 0.0 {
            Expr::Neg(Box::new(mag))
        } else {
            mag
        }
    };

    if n == 0 {
        return build_term(None);
    }
    let first = build_term(ln_pow);
    let rest = integrate_xm_ln_n(var, m, n - 1);
    Expr::Sub(
        Box::new(first),
        Box::new(scale_by_const(rest, (n as f64) / mp1)),
    )
}

fn try_cyclic_exp_trig(exp_side: &Expr, trig_side: &Expr, var: &str) -> Option<Expr> {
    let Expr::Call(n1, a1) = exp_side else {
        return None;
    };
    let Expr::Call(n2, a2) = trig_side else {
        return None;
    };
    if n1 != "exp" || !matches!(n2.as_str(), "sin" | "cos" | "sinh" | "cosh") {
        return None;
    }
    let (a, _) = as_linear_f64(a1, var)?;
    let (b, _) = as_linear_f64(a2, var)?;
    if a.abs() < 1e-12 || b.abs() < 1e-12 {
        return None;
    }

    match n2.as_str() {
        "sin" | "cos" => {
            let denom = a * a + b * b;
            let inner = if n2 == "sin" {
                Expr::Sub(
                    Box::new(scale_by_const(trig_side.clone(), a)),
                    Box::new(scale_by_const(Expr::Call("cos".into(), a2.clone()), b)),
                )
            } else {
                Expr::Add(
                    Box::new(scale_by_const(trig_side.clone(), a)),
                    Box::new(scale_by_const(Expr::Call("sin".into(), a2.clone()), b)),
                )
            };
            Some(Expr::Div(
                Box::new(Expr::Mul(Box::new(exp_side.clone()), Box::new(inner))),
                Box::new(nice_num(denom)),
            ))
        }
        "sinh" | "cosh" => {
            let denom = a * a - b * b;
            if denom.abs() > 1e-10 {
                let inner = if n2 == "sinh" {
                    Expr::Sub(
                        Box::new(scale_by_const(trig_side.clone(), a)),
                        Box::new(scale_by_const(Expr::Call("cosh".into(), a2.clone()), b)),
                    )
                } else {
                    Expr::Sub(
                        Box::new(scale_by_const(trig_side.clone(), a)),
                        Box::new(scale_by_const(Expr::Call("sinh".into(), a2.clone()), b)),
                    )
                };
                Some(Expr::Div(
                    Box::new(Expr::Mul(Box::new(exp_side.clone()), Box::new(inner))),
                    Box::new(nice_num(denom)),
                ))
            } else {
                // a == ±b: rewrite sinh/cosh via exponentials
                let half = Expr::Div(Box::new(Expr::Num(1.0)), Box::new(Expr::Num(2.0)));
                let e_plus = Expr::Call("exp".into(), Box::new(simplify(&Expr::Add(a1.clone(), a2.clone()))));
                let e_minus = Expr::Call("exp".into(), Box::new(simplify(&Expr::Sub(a1.clone(), a2.clone()))));
                let rewritten = if n2 == "sinh" {
                    Expr::Mul(Box::new(half), Box::new(Expr::Sub(Box::new(e_plus), Box::new(e_minus))))
                } else {
                    Expr::Mul(Box::new(half), Box::new(Expr::Add(Box::new(e_plus), Box::new(e_minus))))
                };
                super::integration::integrate_staged(&rewritten, var, 1)
                    .ok()
                    .map(|(e, _)| e)
            }
        }
        _ => None,
    }
}

/// Assign LIATE priority (lower = prefer as `u` to differentiate; None = not suitable as `u` or `dv`).
/// 1: L (Logarithmic)
/// 2: I (Inverse trig / inverse hyperbolic / error functions)
/// 3: A (Algebraic / polynomial)
/// 4: T (Trig / hyperbolic)
/// 5: E (Exponential)
fn liate_rank(expr: &Expr, var: &str) -> Option<u8> {
    if !contains_var_calc(expr, var) {
        return None;
    }
    match expr {
        Expr::Call(name, _) => match name.as_str() {
            "ln" | "log" | "log10" | "log2" => Some(1),
            "arcsin" | "arccos" | "arctan" | "arccot" | "arcsec" | "arccsc" | "asinh"
            | "acosh" | "atanh" | "acoth" | "asech" | "acsch" | "erf" | "erfc" | "erfi" => Some(2),
            "sin" | "cos" | "tan" | "cot" | "sec" | "csc" | "sinh" | "cosh" | "tanh" | "coth"
            | "sech" | "csch" => Some(4),
            "exp" => Some(5),
            _ => None,
        },
        Expr::Pow(base, exp) if !contains_var_calc(exp, var) => {
            if let Expr::Call(name, _) = base.as_ref() {
                if name == "ln" {
                    return Some(1);
                }
                if matches!(name.as_str(), "sec" | "csc" | "sech" | "csch" | "sin" | "cos") {
                    return Some(4);
                }
            }
            if is_polynomial_in(expr, var) {
                return Some(3);
            }
            None
        }
        Expr::Pow(base, _) if !contains_var_calc(base, var) => Some(5),
        Expr::Div(num, den) if !contains_var_calc(num, var) => {
            if is_polynomial_in(den, var) || extract_poly_power_f64(den, var).is_some() {
                Some(3)
            } else {
                None
            }
        }
        _ if is_polynomial_in(expr, var) || extract_poly_power_f64(expr, var).is_some() => Some(3),
        _ => None,
    }
}

fn is_polynomial_in(expr: &Expr, var: &str) -> bool {
    if !contains_var_calc(expr, var) {
        return true;
    }
    match expr {
        Expr::Var(v) => v == var,
        Expr::Neg(a) => is_polynomial_in(a, var),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => {
            is_polynomial_in(a, var) && is_polynomial_in(b, var)
        }
        Expr::Div(a, b) => !contains_var_calc(b, var) && is_polynomial_in(a, var),
        Expr::Pow(base, exp) => {
            if contains_var_calc(exp, var) {
                return false;
            }
            eval(exp, &HashMap::new())
                .ok()
                .is_some_and(|e| e >= 0.0 && (e - e.round()).abs() < 1e-12 && e <= 8.0)
                && is_polynomial_in(base, var)
        }
        _ => false,
    }
}

fn extract_poly_power_f64(expr: &Expr, var: &str) -> Option<(f64, f64)> {
    match expr {
        Expr::Var(v) if v == var => Some((1.0, 1.0)),
        Expr::Neg(inner) => {
            let (n, k) = extract_poly_power_f64(inner, var)?;
            Some((n, -k))
        }
        Expr::Call(name, arg) if name == "sqrt" => {
            let (n, k) = extract_poly_power_f64(arg, var)?;
            if k <= 0.0 {
                return None;
            }
            Some((0.5 * n, k.sqrt()))
        }
        Expr::Call(name, arg) if name == "cbrt" => {
            let (n, k) = extract_poly_power_f64(arg, var)?;
            Some((n / 3.0, k.cbrt()))
        }
        Expr::Pow(b, e) if matches!(b.as_ref(), Expr::Var(v) if v == var) => {
            let ev = eval(e, &HashMap::new()).ok()?;
            if ev.is_finite() && (-10.0..=10.0).contains(&ev) {
                Some((ev, 1.0))
            } else {
                None
            }
        }
        Expr::Mul(c, inner) if !contains_var_calc(c, var) => {
            let cv = eval(c, &HashMap::new()).ok()?;
            let (n, k) = extract_poly_power_f64(inner, var)?;
            Some((n, cv * k))
        }
        Expr::Mul(inner, c) if !contains_var_calc(c, var) => {
            let cv = eval(c, &HashMap::new()).ok()?;
            let (n, k) = extract_poly_power_f64(inner, var)?;
            Some((n, cv * k))
        }
        Expr::Div(num, den) => {
            if !contains_var_calc(num, var) {
                let cv = eval(num, &HashMap::new()).ok()?;
                let (n, k) = extract_poly_power_f64(den, var)?;
                if k.abs() < 1e-14 {
                    return None;
                }
                Some((-n, cv / k))
            } else if !contains_var_calc(den, var) {
                let dv = eval(den, &HashMap::new()).ok()?;
                if dv.abs() < 1e-14 {
                    return None;
                }
                let (n, k) = extract_poly_power_f64(num, var)?;
                Some((n, k / dv))
            } else {
                let (n1, k1) = extract_poly_power_f64(num, var)?;
                let (n2, k2) = extract_poly_power_f64(den, var)?;
                if k2.abs() < 1e-14 {
                    return None;
                }
                Some((n1 - n2, k1 / k2))
            }
        }
        _ => None,
    }
}

fn try_liate_ibp(expr: &Expr, var: &str, depth: u8) -> Option<Expr> {
    // Flatten product & quotient factors (without splitting sums)
    let mut num_factors = Vec::new();
    let mut den_factors = Vec::new();
    collect_mul_div_factors(expr, true, &mut num_factors, &mut den_factors);
    let mut factors = num_factors;
    for d in den_factors {
        factors.push(Expr::Div(Box::new(Expr::Num(1.0)), Box::new(d)));
    }
    if factors.len() < 2 {
        return None;
    }

    // Group polynomial factors together so e.g. x * (x + 1) * e^x has u = x*(x+1), dv = e^x
    let mut poly_factors = Vec::new();
    let mut other_factors = Vec::new();
    for f in factors {
        if is_polynomial_in(&f, var) {
            poly_factors.push(f);
        } else {
            other_factors.push(f);
        }
    }
    let mut grouped = Vec::new();
    if !poly_factors.is_empty() {
        grouped.push(
            poly_factors
                .into_iter()
                .reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b)))
                .unwrap(),
        );
    }
    grouped.extend(other_factors);
    if grouped.len() < 2 {
        return None;
    }

    // Score each factor as candidate `u` by LIATE rank
    let mut candidates: Vec<(u8, usize)> = grouped
        .iter()
        .enumerate()
        .filter_map(|(idx, f)| liate_rank(f, var).map(|rank| (rank, idx)))
        .collect();
    candidates.sort_by_key(|&(rank, _)| rank);

    for (u_rank, u_idx) in candidates {
        // Don't pick E as u if there's an algebraic/trig/log factor; cyclic exp*trig is already handled above
        if u_rank >= 5 {
            continue;
        }
        let u = &grouped[u_idx];
        let dv = grouped
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != u_idx)
            .map(|(_, f)| f.clone())
            .reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b)))
            .unwrap();

        // Check polynomial degree guard for algebraic u (avoid excessive recursion on x^20 * e^x)
        if u_rank == 3
            && let Some(p) = crate::poly::UniPoly::from_expr(u, var)
            && p.degree() > 8
        {
            continue;
        }

        // Integrate dv first (must succeed cleanly!)
        let dv_clean = super::integration::flatten_fraction_product(&dv);
        let Ok((v, _)) = super::integration::integrate_staged(&dv_clean, var, depth + 1) else {
            continue;
        };
        let Ok(du_raw) = differentiate(u, var) else {
            continue;
        };
        let du = simplify(&du_raw);
        let uv = super::integration::flatten_fraction_product(&Expr::Mul(
            Box::new(u.clone()),
            Box::new(v.clone()),
        ));
        let v_du = super::integration::flatten_fraction_product(&Expr::Mul(Box::new(v), Box::new(du)));
        let v_du_simp = simplify(&v_du);

        if let Ok((rest, _)) = super::integration::integrate_staged(&v_du_simp, var, depth + 1) {
            return Some(Expr::Sub(Box::new(uv), Box::new(rest)));
        }
    }

    None
}

// ============================================================================
// Hermite Reduction (used by integration_rational.rs)
// ============================================================================

type HermiteReduction = (
    Option<(crate::poly::UniPoly, crate::poly::UniPoly)>,
    crate::poly::UniPoly,
    crate::poly::UniPoly,
);

/// Hermite reduction for `P(x) / Q(x)` (`deg(P) < deg(Q)`):
/// extracts the rational algebraic part `A / D` and leaves a square-free denominator `R_num / R_den`.
pub(super) fn hermite_reduce(
    num: &crate::poly::UniPoly,
    den: &crate::poly::UniPoly,
) -> Option<HermiteReduction> {
    use crate::poly::UniPoly;
    use crate::rational::Rational;

    if num.is_zero() {
        return Some((None, UniPoly::zero(), UniPoly::constant(Rational::from_int(1))));
    }
    let lc = den.leading_coeff();
    let q_monic = den.monic()?;
    let lc_inv = (Rational::from_int(1) / lc)?;
    let mut cur_num = num.scale(lc_inv)?;
    let cur_den = q_monic;

    // Check if denominator is already square-free
    let q_deriv = cur_den.derivative()?;
    let g_init = cur_den.gcd(&q_deriv)?;
    if g_init.degree() == 0 {
        return None;
    }

    // Yun-style square-free decomposition: sqfree = [(f_k, k)] where den = prod f_k^k
    let mut sqfree: Vec<(UniPoly, u32)> = Vec::new();
    let mut f = den.monic()?;
    let mut k_pow = 1u32;
    while f.degree() > 0 {
        let fd = f.derivative()?;
        let g = f.gcd(&fd)?;
        if g.degree() == 0 {
            sqfree.push((f, k_pow));
            break;
        }
        let (w, _) = f.div_rem(&g)?;
        let wg = w.gcd(&g)?;
        let (f1, _) = w.div_rem(&wg)?;
        if f1.degree() > 0 {
            sqfree.push((f1, k_pow));
        }
        f = g;
        k_pow += 1;
        if k_pow > 16 {
            return None;
        }
    }

    let has_repeated = sqfree.iter().any(|&(_, m)| m >= 2);
    if !has_repeated {
        return None;
    }

    let mut alg_num = UniPoly::zero();
    let mut alg_den = UniPoly::constant(Rational::from_int(1));
    let mut sf_num = UniPoly::zero();
    let mut sf_den = UniPoly::constant(Rational::from_int(1));

    let mut rem_den = den.monic()?;
    for idx in 0..sqfree.len() {
        let (ref fi, mi) = sqfree[idx];
        let fi_pow = fi.pow(mi)?;
        let mut p_i = if idx + 1 == sqfree.len() {
            cur_num.clone()
        } else {
            let (other, _) = rem_den.div_rem(&fi_pow)?;
            let (g, s, t) = fi_pow.extended_gcd(&other)?;
            if g.degree() != 0 {
                return None;
            }
            let (_, pi) = cur_num.mul(&t)?.div_rem(&fi_pow)?;
            let (_, next_num) = cur_num.mul(&s)?.div_rem(&other)?;
            cur_num = next_num;
            rem_den = other;
            pi
        };

        let fi_deriv = fi.derivative()?;
        let mut m = mi;
        while m >= 2 {
            let (g, b_raw, _c_raw) = fi_deriv.extended_gcd(fi)?;
            if g.degree() != 0 {
                return None;
            }
            let (_, b) = p_i.mul(&b_raw)?.div_rem(fi)?;
            let b_fi_d = b.mul(&fi_deriv)?;
            let (c, c_rem) = p_i.sub(&b_fi_d)?.div_rem(fi)?;
            if !c_rem.is_zero() {
                return None;
            }
            let m_minus_1 = Rational::from_int((m - 1) as i128);
            let neg_inv = (Rational::from_int(-1) / m_minus_1)?;
            let term_num = b.scale(neg_inv)?;
            let term_den = fi.pow(m - 1)?;
            alg_num = alg_num.mul(&term_den)?.add(&term_num.mul(&alg_den)?)?;
            alg_den = alg_den.mul(&term_den)?;
            if let Some(g_alg) = alg_num.gcd(&alg_den)
                && g_alg.degree() > 0
            {
                alg_num = alg_num.div_rem(&g_alg)?.0;
                alg_den = alg_den.div_rem(&g_alg)?.0;
            }

            let b_deriv = b.derivative()?;
            let inv = (Rational::from_int(1) / m_minus_1)?;
            p_i = c.add(&b_deriv.scale(inv)?)?;
            m -= 1;
        }

        if !p_i.is_zero() {
            sf_num = sf_num.mul(fi)?.add(&p_i.mul(&sf_den)?)?;
            sf_den = sf_den.mul(fi)?;
        }
    }

    let alg_part = if alg_num.is_zero() {
        None
    } else {
        Some((alg_num, alg_den))
    };
    Some((alg_part, sf_num, sf_den))
}
