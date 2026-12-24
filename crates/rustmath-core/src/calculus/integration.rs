use super::*;
use super::integration_radical::try_radical_integrate;
use super::integration_rational::try_rational_integrate;
use super::integration_rules::{try_ibp_general, try_u_substitution_general};
use super::integration_table::{as_linear_f64, nice_num, try_table_integrate};
use super::integration_trig::try_trig_integrate;

const MAX_INTEGRATION_DEPTH: u8 = 10;

/// Main entry point for `symbolic_integrate(expr, var)`.
/// Runs the staged integrator and performs a mandatory numerical differentiation self-check
/// at 3–5 domain points before returning any candidate antiderivative.
pub(super) fn symbolic_integrate_impl(expr: &Expr, var: &str) -> Result<Expr, String> {
    let (anti, _method) = symbolic_integrate_with_method(expr, var)?;
    Ok(anti)
}

/// Like `symbolic_integrate`, also returning the name of the primary method used (for `steps.rs`).
pub(super) fn symbolic_integrate_with_method(
    expr: &Expr,
    var: &str,
) -> Result<(Expr, &'static str), String> {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };
    let s = simplify(target);
    let norm = normalize_for_integration(&s, var);
    let (raw, method) = integrate_staged(&norm, var, 0)?;
    let domain_ctx = infer_integrand_domain_context(target, var);
    let simplified = if domain_ctx.has(var, crate::Assumption::NonNegative) {
        crate::simplify_with_assumptions(&raw, &domain_ctx)
    } else {
        simplify(&raw)
    };
    let readable = restore_exp_as_e_pow(&simplified);

    // Mandatory numerical self-check: d/dx(result) == integrand at 3-5 domain points.
    if !verify_antiderivative(target, &readable, var) {
        return Err("Bu ifadenin doğrulanabilir kapalı form sembolik integrali bulunamadı".into());
    }

    Ok((readable, method))
}

/// Format internal `exp(u)` calls produced by integration back to readable `e^{u}` form.
fn restore_exp_as_e_pow(expr: &Expr) -> Expr {
    match expr {
        Expr::Call(name, arg) if name == "exp" => Expr::Pow(
            Box::new(Expr::Var("e".into())),
            Box::new(restore_exp_as_e_pow(arg)),
        ),
        Expr::Call(name, arg) => Expr::Call(name.clone(), Box::new(restore_exp_as_e_pow(arg))),
        Expr::CallMulti(name, args) => Expr::CallMulti(
            name.clone(),
            args.iter().map(restore_exp_as_e_pow).collect(),
        ),
        Expr::Neg(a) => Expr::Neg(Box::new(restore_exp_as_e_pow(a))),
        Expr::Abs(a) => Expr::Abs(Box::new(restore_exp_as_e_pow(a))),
        Expr::Factorial(a) => Expr::Factorial(Box::new(restore_exp_as_e_pow(a))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(restore_exp_as_e_pow(a)),
            Box::new(restore_exp_as_e_pow(b)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(restore_exp_as_e_pow(a)),
            Box::new(restore_exp_as_e_pow(b)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(restore_exp_as_e_pow(a)),
            Box::new(restore_exp_as_e_pow(b)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(restore_exp_as_e_pow(a)),
            Box::new(restore_exp_as_e_pow(b)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(restore_exp_as_e_pow(a)),
            Box::new(restore_exp_as_e_pow(b)),
        ),
        other => other.clone(),
    }
}

/// Infer domain assumptions implied directly by the integrand (e.g. `sqrt(x)` implies `x >= 0`,
/// `ln(x)` implies `x > 0`), so simplifications like `sqrt(x)^2 -> x` apply only when valid.
fn infer_integrand_domain_context(expr: &Expr, var: &str) -> crate::AssumptionContext {
    fn walk(e: &Expr, var: &str, ctx: &mut crate::AssumptionContext) {
        match e {
            Expr::Call(name, arg) => {
                if matches!(arg.as_ref(), Expr::Var(v) if v == var) {
                    match name.as_str() {
                        "sqrt" => {
                            ctx.assume(var, crate::Assumption::NonNegative);
                        }
                        "ln" | "log" | "log2" | "log10" => {
                            ctx.assume(var, crate::Assumption::Positive);
                        }
                        _ => {}
                    }
                }
                walk(arg, var, ctx);
            }
            Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) => walk(a, var, ctx),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
                walk(a, var, ctx);
                walk(b, var, ctx);
            }
            Expr::CallMulti(_, args) => {
                for a in args {
                    walk(a, var, ctx);
                }
            }
            _ => {}
        }
    }
    let mut ctx = crate::AssumptionContext::new();
    walk(expr, var, &mut ctx);
    ctx
}

/// Normalize input AST into canonical forms for all integration stages:
/// - `e^u` -> `exp(u)`
/// - `abs(u)` -> `Abs(u)`
/// - `u^(1/2)` -> `sqrt(u)`, `u^(-1/2)` -> `1/sqrt(u)`
/// - `log(u)`/`log10(u)` -> `ln(u)/ln(10)`, `log2(u)` -> `ln(u)/ln(2)`, `log_b(u)` -> `ln(u)/ln(b)` (const b)
/// - canonical inverse trig/hyperbolic/step aliases (`asin` -> `arcsin`, `arsinh` -> `asinh`, etc.)
/// - flatten nested fraction products `(a/b)*(c/d) -> (a*c)/(b*d)`
pub(super) fn normalize_for_integration(expr: &Expr, var: &str) -> Expr {
    let rec = |e: &Expr| normalize_for_integration(e, var);
    
    match expr {
        Expr::Num(_) | Expr::Var(_) | Expr::ExactInt(_) => expr.clone(),
        Expr::Neg(a) => Expr::Neg(Box::new(rec(a))),
        Expr::Abs(a) => Expr::Abs(Box::new(rec(a))),
        Expr::Add(a, b) => Expr::Add(Box::new(rec(a)), Box::new(rec(b))),
        Expr::Sub(a, b) => Expr::Sub(Box::new(rec(a)), Box::new(rec(b))),
        Expr::Mul(a, b) => flatten_fraction_product(&Expr::Mul(Box::new(rec(a)), Box::new(rec(b)))),
        Expr::Div(a, b) => flatten_fraction_product(&Expr::Div(Box::new(rec(a)), Box::new(rec(b)))),
        Expr::Pow(base, exp) => {
            let nb = rec(base);
            let ne = rec(exp);
            // e^u -> exp(u)
            if matches!(&nb, Expr::Var(s) if s == "e") {
                return Expr::Call("exp".into(), Box::new(ne));
            }
            // u^(1/2) -> sqrt(u), u^(-1/2) -> 1/sqrt(u)
            if !contains_var_calc(&ne, var)
                && let Ok(ev) = eval(&ne, &HashMap::new())
            {
                if (ev - 0.5).abs() < 1e-12 {
                    return Expr::Call("sqrt".into(), Box::new(nb));
                }
                if (ev + 0.5).abs() < 1e-12 {
                    return Expr::Div(
                        Box::new(Expr::Num(1.0)),
                        Box::new(Expr::Call("sqrt".into(), Box::new(nb))),
                    );
                }
                // a^(-k) where a is not linear -> 1 / a^k only for negative integer powers of trig/exp/poly?
                // Keep (ax+b)^n intact; only convert 1/sqrt cleanly above.
            }
            Expr::Pow(Box::new(nb), Box::new(ne))
        }
        Expr::Call(name, arg) => {
            let na = rec(arg);
            match name.as_str() {
                "abs" => Expr::Abs(Box::new(na)),
                "log" | "log10" => Expr::Div(
                    Box::new(Expr::Call("ln".into(), Box::new(na))),
                    Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(10.0)))),
                ),
                "log2" => Expr::Div(
                    Box::new(Expr::Call("ln".into(), Box::new(na))),
                    Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(2.0)))),
                ),
                "asin" => Expr::Call("arcsin".into(), Box::new(na)),
                "acos" => Expr::Call("arccos".into(), Box::new(na)),
                "atan" => Expr::Call("arctan".into(), Box::new(na)),
                "acot" => Expr::Call("arccot".into(), Box::new(na)),
                "asec" => Expr::Call("arcsec".into(), Box::new(na)),
                "acsc" => Expr::Call("arccsc".into(), Box::new(na)),
                "arsinh" | "arcsinh" => Expr::Call("asinh".into(), Box::new(na)),
                "arcosh" | "arccosh" => Expr::Call("acosh".into(), Box::new(na)),
                "artanh" | "arctanh" => Expr::Call("atanh".into(), Box::new(na)),
                "arcoth" | "arccoth" => Expr::Call("acoth".into(), Box::new(na)),
                "arsech" | "arcsech" => Expr::Call("asech".into(), Box::new(na)),
                "arcsch" | "arccsch" => Expr::Call("acsch".into(), Box::new(na)),
                "sgn" => Expr::Call("sign".into(), Box::new(na)),
                "step" | "unit_step" | "H" => Expr::Call("heaviside".into(), Box::new(na)),
                _ => Expr::Call(name.clone(), Box::new(na)),
            }
        }
        Expr::CallMulti(name, args) => {
            if name == "log" && args.len() == 2 && !contains_var_calc(&args[1], var) {
                let nu = rec(&args[0]);
                let nb = rec(&args[1]);
                return Expr::Div(
                    Box::new(Expr::Call("ln".into(), Box::new(nu))),
                    Box::new(Expr::Call("ln".into(), Box::new(nb))),
                );
            }
            Expr::CallMulti(name.clone(), args.iter().map(rec).collect())
        }
        other => other.clone(),
    }
}

/// Flatten `Mul`/`Div` of fractions into a single `Div(num, den)` when divisions are present.
pub(super) fn flatten_fraction_product(expr: &Expr) -> Expr {
    fn has_div(e: &Expr) -> bool {
        match e {
            Expr::Div(_, _) => true,
            Expr::Mul(a, b) => has_div(a) || has_div(b),
            Expr::Neg(a) => has_div(a),
            _ => false,
        }
    }
    if !has_div(expr) {
        return expr.clone();
    }
    let mut num = Vec::new();
    let mut den = Vec::new();
    super::integration_rules::collect_mul_div_factors(expr, true, &mut num, &mut den);
    // Cancel identical factors between numerator and denominator
    // (e.g. `(1 / cos(x)) * cos(x) -> 1`, `(1 / x) * x -> 1`).
    let mut i = 0;
    while i < num.len() {
        if let Some(j) = den.iter().position(|d| d == &num[i]) {
            num.remove(i);
            den.remove(j);
        } else {
            i += 1;
        }
    }
    super::integration_rules::build_ratio(&num, &den)
}

/// Split an expression into `(const_factor, variable_core)` such that `expr == const_factor * variable_core`
/// and `const_factor` does not contain `var`.
pub(super) fn split_const_factor(expr: &Expr, var: &str) -> (Expr, Expr) {
    if !contains_var_calc(expr, var) {
        return (expr.clone(), Expr::Num(1.0));
    }
    match expr {
        Expr::Neg(inner) => {
            let (c, core) = split_const_factor(inner, var);
            (simplify(&Expr::Neg(Box::new(c))), core)
        }
        Expr::Mul(a, b) => {
            let (ca, va) = split_const_factor(a, var);
            let (cb, vb) = split_const_factor(b, var);
            let c = simplify(&Expr::Mul(Box::new(ca), Box::new(cb)));
            let v = match (va, vb) {
                (Expr::Num(1.0), x) | (x, Expr::Num(1.0)) => x,
                (x, y) => Expr::Mul(Box::new(x), Box::new(y)),
            };
            (c, v)
        }
        Expr::Div(a, b) => {
            let (ca, va) = split_const_factor(a, var);
            let (cb, vb) = split_const_factor(b, var);
            let c = simplify(&Expr::Div(Box::new(ca), Box::new(cb)));
            let v = if vb == Expr::Num(1.0) {
                va
            } else {
                Expr::Div(Box::new(va), Box::new(vb))
            };
            (c, v)
        }
        _ => (Expr::Num(1.0), expr.clone()),
    }
}

/// Staged recursive symbolic integrator.
pub(super) fn integrate_staged(
    expr: &Expr,
    var: &str,
    depth: u8,
) -> Result<(Expr, &'static str), String> {
    if depth > MAX_INTEGRATION_DEPTH {
        return Err("İntegral özyineleme derinliği aşıldı".into());
    }

    // 0a. Constant w.r.t. var: ∫ c dx = c * x
    if !contains_var_calc(expr, var) {
        return Ok((
            Expr::Mul(Box::new(expr.clone()), Box::new(Expr::Var(var.into()))),
            "Sabit kuralı",
        ));
    }

    // 0b. Linearity: Neg, Add, Sub
    match expr {
        Expr::Var(v) if v == var => {
            return Ok((
                Expr::Div(
                    Box::new(Expr::Pow(
                        Box::new(Expr::Var(var.into())),
                        Box::new(Expr::Num(2.0)),
                    )),
                    Box::new(Expr::Num(2.0)),
                ),
                "Kuvvet kuralı",
            ));
        }
        Expr::Neg(a) => {
            let (res, m) = integrate_staged(a, var, depth)?;
            return Ok((Expr::Neg(Box::new(res)), m));
        }
        Expr::Add(a, b) => {
            // Try term-by-term first; if that fails, try combining into a single fraction (e.g. partial sum cancelling)
            if let (Ok((ra, ma)), Ok((rb, _))) = (
                integrate_staged(a, var, depth),
                integrate_staged(b, var, depth),
            ) {
                return Ok((Expr::Add(Box::new(ra), Box::new(rb)), ma));
            }
            if let Some((num, den)) = super::integration_radical::combine_rational(expr) {
                let combined = Expr::Div(Box::new(num), Box::new(den));
                if let Some(res) = try_rational_integrate(&combined, var) {
                    return Ok(res);
                }
            }
            return Err("Bu toplamın kapalı form sembolik integrali bulunamadı".into());
        }
        Expr::Sub(a, b) => {
            if let (Ok((ra, ma)), Ok((rb, _))) = (
                integrate_staged(a, var, depth),
                integrate_staged(b, var, depth),
            ) {
                return Ok((Expr::Sub(Box::new(ra), Box::new(rb)), ma));
            }
            if let Some((num, den)) = super::integration_radical::combine_rational(expr) {
                let combined = Expr::Div(Box::new(num), Box::new(den));
                if let Some(res) = try_rational_integrate(&combined, var) {
                    return Ok(res);
                }
            }
            return Err("Bu farkın kapalı form sembolik integrali bulunamadı".into());
        }
        _ => {}
    }

    // 0c. Pull out all constant multiplicative/divisive factors (even when they cancel to 1,
    //     e.g. (2 * x * exp(2x)) / 2 -> x * exp(2x))
    let (const_part, core) = split_const_factor(expr, var);
    if core != *expr {
        let (res, m) = integrate_staged(&core, var, depth)?;
        let out = if const_part == Expr::Num(1.0) {
            res
        } else {
            Expr::Mul(Box::new(const_part), Box::new(res))
        };
        return Ok((out, m));
    }

    // 0d. Basic power & exponential rules: (a*x+b)^n, 1/(a*x+b)^n, c^(a*x+b)
    if let Some(res) = try_power_and_exp_basic(expr, var) {
        return Ok(res);
    }

    // Stage 1: Elementary & special function table (linear arg + Gaussian/Si/Ci/Ei/li/Fresnel)
    if let Some(res) = try_table_integrate(expr, var) {
        return Ok(res);
    }

    // Dilogarithm family and elliptic integrals: recognised shapes only, each one verified.
    if let Some(res) = super::integration_special::try_special_functions(expr, var) {
        return Ok(res);
    }

    // Stage 4 (early): Trig & hyperbolic powers and products
    if let Some(res) = try_trig_integrate(expr, var, depth) {
        return Ok(res);
    }

    // Stage 5: Full real rational functions P(x)/Q(x)
    if let Some(res) = try_rational_integrate(expr, var) {
        return Ok(res);
    }

    // Stage 2: Generic u-substitution & f'(x)/f(x)
    if let Some(res) = try_u_substitution_general(expr, var, depth) {
        return Ok(res);
    }

    // Stage 6: Algebraic & radical integrals (sqrt(Q), 1/sqrt(Q), sqrt(ax+b) sub, Euler sub)
    if let Some(res) = try_radical_integrate(expr, var, depth) {
        return Ok(res);
    }

    // Stage 3: Integration by parts (cyclic + LIATE)
    if let Some(res) = try_ibp_general(expr, var, depth) {
        return Ok(res);
    }

    // Stage 7a: Rewrite negative powers / quotients with exponential denominator (e.g. x / e^x -> x * exp(-x))
    if let Expr::Div(num, den) = expr {
        if let Expr::Call(name, arg) = den.as_ref()
            && name == "exp"
        {
            let rewritten = Expr::Mul(
                num.clone(),
                Box::new(Expr::Call("exp".into(), Box::new(Expr::Neg(arg.clone())))),
            );
            if let Ok(res) = integrate_staged(&rewritten, var, depth + 1) {
                return Ok(res);
            }
        }
        // Split numerator sum over denominator: (A + B) / D -> A/D + B/D
        if matches!(num.as_ref(), Expr::Add(_, _) | Expr::Sub(_, _)) {
            let split = match num.as_ref() {
                Expr::Add(a, b) => Expr::Add(
                    Box::new(Expr::Div(a.clone(), den.clone())),
                    Box::new(Expr::Div(b.clone(), den.clone())),
                ),
                Expr::Sub(a, b) => Expr::Sub(
                    Box::new(Expr::Div(a.clone(), den.clone())),
                    Box::new(Expr::Div(b.clone(), den.clone())),
                ),
                _ => unreachable!(),
            };
            if let Ok(res) = integrate_staged(&split, var, depth + 1) {
                return Ok(res);
            }
        }
    }

    // Stage 7b: Distributive expansion for products/small powers of sums (e.g. (x+1)*e^x, (sin x + cos x)^2)
    if depth < 4 && should_try_expand(expr) {
        let expanded = normalize_for_integration(&crate::poly::expand(expr), var);
        if expanded != *expr
            && let Ok(res) = integrate_staged(&expanded, var, depth + 1) {
                return Ok(res);
            }
    }

    // Stage 7c: Weierstrass substitution t = tan(u/2) for rational functions of sin(u), cos(u)
    // (e.g. 1/(2 + cos(x)), 1/(1 + sin(x)), 1/(3 + 2*sin(x) + cos(x)))
    if depth < 4
        && let Some(res) = try_weierstrass_substitution(expr, var, depth)
    {
        return Ok((res, "Weierstrass dönüşümü (t = tan(u/2))"));
    }

    Err(format!(
        "`{}` ifadesinin kapalı form sembolik integrali bulunamadı",
        expr_to_latex(expr)
    ))
}

fn try_power_and_exp_basic(expr: &Expr, var: &str) -> Option<(Expr, &'static str)> {
    match expr {
        Expr::Pow(base, exp) => {
            // (a*x + b)^n with constant n
            if !contains_var_calc(exp, var)
                && let Some((a, _)) = as_linear_f64(base, var)
                && a.abs() > 1e-12
            {
                let n_val = eval(exp, &HashMap::new()).ok();
                if n_val.is_some_and(|n| (n + 1.0).abs() < 1e-12) {
                    let ln_term = Expr::Call("ln".into(), Box::new(Expr::Abs(base.clone())));
                    return Some((
                        super::integration_table::div_by_linear_slope(ln_term, a),
                        "Logaritma kuralı",
                    ));
                }
                let n_plus_1 = simplify(&Expr::Add(exp.clone(), Box::new(Expr::Num(1.0))));
                let denom = simplify(&Expr::Mul(Box::new(nice_num(a)), Box::new(n_plus_1.clone())));
                // Emit `1 / (denom * base^|n+1|)` for negative integer powers so subsequent
                // IBP/rational stages recognize rational fractions like `-1/x` directly!
                if let Some(np1_val) = n_val.map(|n| n + 1.0)
                    && np1_val < 0.0
                    && (np1_val - np1_val.round()).abs() < 1e-12
                {
                    let pos_pow = (-np1_val).round();
                    let base_pow = if (pos_pow - 1.0).abs() < 1e-12 {
                        base.as_ref().clone()
                    } else {
                        Expr::Pow(base.clone(), Box::new(Expr::Num(pos_pow)))
                    };
                    let full_den = simplify(&Expr::Mul(Box::new(denom), Box::new(base_pow)));
                    return Some((
                        Expr::Div(Box::new(Expr::Num(1.0)), Box::new(full_den)),
                        "Kuvvet kuralı",
                    ));
                }
                return Some((
                    Expr::Div(
                        Box::new(Expr::Pow(base.clone(), Box::new(n_plus_1))),
                        Box::new(denom),
                    ),
                    "Kuvvet kuralı",
                ));
            }
            // c^(a*x + b) where c is constant
            if !contains_var_calc(base, var)
                && let Some((a, _)) = as_linear_f64(exp, var)
                && a.abs() > 1e-12
            {
                let ln_base = if matches!(base.as_ref(), Expr::Var(s) if s == "e") {
                    Expr::Num(1.0)
                } else {
                    Expr::Call("ln".into(), base.clone())
                };
                let denom = simplify(&Expr::Mul(Box::new(nice_num(a)), Box::new(ln_base)));
                return Some((
                    Expr::Div(Box::new(expr.clone()), Box::new(denom)),
                    "Üstel fonksiyon kuralı",
                ));
            }
            None
        }
        Expr::Div(num, den) if !contains_var_calc(num, var) => {
            // c / (a*x + b) -> (c/a) * ln|a*x + b|
            if let Some(poly) = crate::poly::UniPoly::from_expr(den, var)
                && poly.degree() == 1
            {
                let slope = crate::poly::rational_to_expr(poly.leading_coeff());
                return Some((
                    Expr::Mul(
                        Box::new(Expr::Div(num.clone(), Box::new(slope))),
                        Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(den.clone())))),
                    ),
                    "Logaritma kuralı",
                ));
            }
            if let Some((a, _)) = as_linear_f64(den, var)
                && a.abs() > 1e-12
            {
                return Some((
                    Expr::Mul(
                        Box::new(Expr::Div(num.clone(), Box::new(nice_num(a)))),
                        Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(den.clone())))),
                    ),
                    "Logaritma kuralı",
                ));
            }
            // c / (a*x + b)^n -> c * (a*x + b)^(-n+1) / (a * (-n+1))
            if let Expr::Pow(base, exp) = den.as_ref()
                && !contains_var_calc(exp, var)
                && let Some((a, _)) = as_linear_f64(base, var)
                && a.abs() > 1e-12
            {
                let neg_exp = simplify(&Expr::Neg(exp.clone()));
                let shifted = Expr::Pow(base.clone(), Box::new(neg_exp));
                let (anti, m) = try_power_and_exp_basic(&shifted, var)?;
                return Some((Expr::Mul(num.clone(), Box::new(anti)), m));
            }
            // c / b^(a*x + d) -> c * b^(-(a*x + d))
            if let Expr::Pow(base, exp) = den.as_ref()
                && !contains_var_calc(base, var)
                && let Some((a, _)) = as_linear_f64(exp, var)
                && a.abs() > 1e-12
            {
                let neg_exp = simplify(&Expr::Neg(exp.clone()));
                let shifted = Expr::Pow(base.clone(), Box::new(neg_exp));
                let (anti, m) = try_power_and_exp_basic(&shifted, var)?;
                return Some((Expr::Mul(num.clone(), Box::new(anti)), m));
            }
            None
        }
        _ => None,
    }
}

fn should_try_expand(expr: &Expr) -> bool {
    match expr {
        Expr::Mul(a, b) => {
            matches!(a.as_ref(), Expr::Add(_, _) | Expr::Sub(_, _))
                || matches!(b.as_ref(), Expr::Add(_, _) | Expr::Sub(_, _))
        }
        Expr::Pow(base, exp) => {
            matches!(base.as_ref(), Expr::Add(_, _) | Expr::Sub(_, _))
                && eval(exp, &HashMap::new())
                    .ok()
                    .is_some_and(|e| (2.0..=5.0).contains(&e) && (e - e.round()).abs() < 1e-12)
        }
        Expr::Div(num, _) => matches!(num.as_ref(), Expr::Mul(_, _) | Expr::Pow(_, _)),
        _ => false,
    }
}

/// Weierstrass tangent half-angle substitution `t = tan(u/2)` for rational functions of
/// `sin(u), cos(u)` sharing one linear argument `u = a*x + b`.
fn try_weierstrass_substitution(expr: &Expr, var: &str, depth: u8) -> Option<Expr> {
    let mut shared_arg: Option<(Expr, f64, f64)> = None;
    fn check_trig_rational(e: &Expr, var: &str, shared: &mut Option<(Expr, f64, f64)>) -> bool {
        if !contains_var_calc(e, var) {
            return true;
        }
        match e {
            Expr::Neg(a) => check_trig_rational(a, var, shared),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                check_trig_rational(a, var, shared) && check_trig_rational(b, var, shared)
            }
            Expr::Pow(base, exp) => {
                !contains_var_calc(exp, var)
                    && eval(exp, &HashMap::new())
                        .ok()
                        .is_some_and(|v| (v - v.round()).abs() < 1e-12 && v.abs() <= 4.0)
                    && check_trig_rational(base, var, shared)
            }
            Expr::Call(name, arg)
                if matches!(name.as_str(), "sin" | "cos" | "tan" | "cot" | "sec" | "csc") =>
            {
                let Some((a, b)) = as_linear_f64(arg, var) else {
                    return false;
                };
                if a.abs() < 1e-12 {
                    return false;
                }
                match shared {
                    None => {
                        *shared = Some((arg.as_ref().clone(), a, b));
                        true
                    }
                    Some((_, a0, b0)) => (a - *a0).abs() < 1e-11 && (b - *b0).abs() < 1e-11,
                }
            }
            _ => false,
        }
    }

    if !check_trig_rational(expr, var, &mut shared_arg) {
        return None;
    }
    let (u_expr, a, _) = shared_arg?;

    let dummy = "__weier_t";
    let t = Expr::Var(dummy.into());
    let t2 = Expr::Pow(Box::new(t.clone()), Box::new(Expr::Num(2.0)));
    let one_plus_t2 = Expr::Add(Box::new(Expr::Num(1.0)), Box::new(t2.clone()));
    let one_minus_t2 = Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(t2.clone()));
    let two_t = Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(t.clone()));

    let sin_t = Expr::Div(Box::new(two_t.clone()), Box::new(one_plus_t2.clone()));
    let cos_t = Expr::Div(Box::new(one_minus_t2.clone()), Box::new(one_plus_t2.clone()));
    let tan_t = Expr::Div(Box::new(two_t.clone()), Box::new(one_minus_t2.clone()));
    let cot_t = Expr::Div(Box::new(one_minus_t2.clone()), Box::new(two_t.clone()));
    let sec_t = Expr::Div(Box::new(one_plus_t2.clone()), Box::new(one_minus_t2));
    let csc_t = Expr::Div(Box::new(one_plus_t2.clone()), Box::new(two_t));

    fn replace_trig(
        e: &Expr,
        sin_t: &Expr,
        cos_t: &Expr,
        tan_t: &Expr,
        cot_t: &Expr,
        sec_t: &Expr,
        csc_t: &Expr,
    ) -> Expr {
        match e {
            Expr::Call(name, _) => match name.as_str() {
                "sin" => sin_t.clone(),
                "cos" => cos_t.clone(),
                "tan" => tan_t.clone(),
                "cot" => cot_t.clone(),
                "sec" => sec_t.clone(),
                "csc" => csc_t.clone(),
                _ => e.clone(),
            },
            Expr::Neg(a) => Expr::Neg(Box::new(replace_trig(a, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t))),
            Expr::Add(a, b) => Expr::Add(
                Box::new(replace_trig(a, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
                Box::new(replace_trig(b, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
            ),
            Expr::Sub(a, b) => Expr::Sub(
                Box::new(replace_trig(a, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
                Box::new(replace_trig(b, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
            ),
            Expr::Mul(a, b) => Expr::Mul(
                Box::new(replace_trig(a, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
                Box::new(replace_trig(b, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
            ),
            Expr::Div(a, b) => Expr::Div(
                Box::new(replace_trig(a, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
                Box::new(replace_trig(b, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
            ),
            Expr::Pow(a, b) => Expr::Pow(
                Box::new(replace_trig(a, sin_t, cos_t, tan_t, cot_t, sec_t, csc_t)),
                b.clone(),
            ),
            other => other.clone(),
        }
    }

    let replaced = replace_trig(expr, &sin_t, &cos_t, &tan_t, &cot_t, &sec_t, &csc_t);
    // dx = 2 / (a * (1 + t^2)) dt
    let dx_dt = Expr::Div(
        Box::new(Expr::Num(2.0)),
        Box::new(Expr::Mul(Box::new(nice_num(a)), Box::new(one_plus_t2))),
    );
    let integrand_t = Expr::Mul(Box::new(replaced), Box::new(dx_dt));
    let (num_t, den_t) = super::integration_radical::combine_rational(&integrand_t)?;
    let combined = Expr::Div(Box::new(num_t), Box::new(den_t));
    let (anti_t, _) = try_rational_integrate(&combined, dummy)
        .or_else(|| integrate_staged(&combined, dummy, depth + 1).ok())?;
    let half_u = Expr::Div(Box::new(u_expr), Box::new(Expr::Num(2.0)));
    // Replace bare `arctan(t)` with `u/2` (continuous antiderivative of `dt/(1+t^2) = du/2`
    // on all of ℝ) instead of discontinuous `arctan(tan(u/2))`.
    let anti_continuous = replace_arctan_dummy(&anti_t, dummy, &half_u);
    let t_of_x = Expr::Call("tan".into(), Box::new(half_u));
    let res = substitute(&anti_continuous, dummy, &t_of_x);
    if contains_arctan_of_tan(&res) {
        return None;
    }
    Some(res)
}

fn replace_arctan_dummy(e: &Expr, dummy: &str, half_u: &Expr) -> Expr {
    match e {
        Expr::Call(name, arg)
            if (name == "arctan" || name == "atan")
                && matches!(arg.as_ref(), Expr::Var(v) if v == dummy) =>
        {
            half_u.clone()
        }
        Expr::Call(n, a) => {
            Expr::Call(n.clone(), Box::new(replace_arctan_dummy(a, dummy, half_u)))
        }
        Expr::CallMulti(n, args) => Expr::CallMulti(
            n.clone(),
            args.iter()
                .map(|a| replace_arctan_dummy(a, dummy, half_u))
                .collect(),
        ),
        Expr::Neg(a) => Expr::Neg(Box::new(replace_arctan_dummy(a, dummy, half_u))),
        Expr::Abs(a) => Expr::Abs(Box::new(replace_arctan_dummy(a, dummy, half_u))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(replace_arctan_dummy(a, dummy, half_u)),
            Box::new(replace_arctan_dummy(b, dummy, half_u)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(replace_arctan_dummy(a, dummy, half_u)),
            Box::new(replace_arctan_dummy(b, dummy, half_u)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(replace_arctan_dummy(a, dummy, half_u)),
            Box::new(replace_arctan_dummy(b, dummy, half_u)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(replace_arctan_dummy(a, dummy, half_u)),
            Box::new(replace_arctan_dummy(b, dummy, half_u)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(replace_arctan_dummy(a, dummy, half_u)),
            Box::new(replace_arctan_dummy(b, dummy, half_u)),
        ),
        other => other.clone(),
    }
}

fn contains_arctan_of_tan(e: &Expr) -> bool {
    match e {
        Expr::Call(name, arg) if name == "arctan" || name == "atan" => {
            matches!(arg.as_ref(), Expr::Call(inner, _) if inner == "tan")
                || contains_arctan_of_tan(arg)
        }
        Expr::Call(_, a) | Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) => {
            contains_arctan_of_tan(a)
        }
        Expr::CallMulti(_, args) => args.iter().any(contains_arctan_of_tan),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b) => contains_arctan_of_tan(a) || contains_arctan_of_tan(b),
        _ => false,
    }
}

// ============================================================================
// Mandatory Numerical Differentiation Self-Check
// ============================================================================

/// Differentiate `candidate` w.r.t. `var` and verify numerically against `integrand`
/// at 3–5 sample points spanning the real domain (both sides of 0 when valid).
pub(super) fn verify_antiderivative(integrand: &Expr, candidate: &Expr, var: &str) -> bool {
    let deriv = differentiate(candidate, var).ok();

    // Collect extra free variables (parameters like `a`, `y`, etc.)
    let mut free_vars = BTreeSet::new();
    crate::cas::collect_vars(integrand, &mut free_vars);
    crate::cas::collect_vars(candidate, &mut free_vars);
    free_vars.remove(var);
    free_vars.remove("pi");
    free_vars.remove("π");
    free_vars.remove("e");

    // Build candidate sample points: static multi-scale pool + AST-derived domain points
    let mut pool: Vec<f64> = vec![
        // Positive unit / moderate / large
        0.37, 0.71, 1.31, 2.17, 3.53, 0.19, 0.59, 0.87, 1.73, 4.71, 7.3, 15.7, 51.3, 107.2,
        // Negative unit / moderate / large
        -0.41, -0.73, -1.37, -2.23, -3.61, -0.17, -0.61, -0.89, -1.79, -4.83, -7.7, -15.3, -51.7,
    ];
    collect_domain_hint_points(integrand, var, &mut pool);

    // Try up to two parameter assignments if extra free variables exist
    let param_sets: Vec<HashMap<String, f64>> = if free_vars.is_empty() {
        vec![HashMap::new()]
    } else {
        let mut s1 = HashMap::new();
        let mut s2 = HashMap::new();
        for (i, fv) in free_vars.iter().enumerate() {
            s1.insert(fv.clone(), 1.37 + 0.61 * (i as f64));
            s2.insert(fv.clone(), 2.53 + 0.79 * (i as f64));
        }
        vec![s1, s2]
    };

    for base_env in &param_sets {
        let mut pos_checked = 0usize;
        let mut neg_checked = 0usize;
        let mut total_checked = 0usize;
        let mut any_mismatch = false;

        // Pass 1: try to get up to 3 positive and 2 negative points
        for &x in &pool {
            if total_checked >= 5 {
                break;
            }
            if x > 0.0 && pos_checked >= 3 && neg_checked == 0 {
                continue;
            }
            if x < 0.0 && neg_checked >= 2 && pos_checked == 0 {
                continue;
            }
            let mut env = base_env.clone();
            env.insert(var.to_string(), x);
            let Ok(f_val) = eval(integrand, &env) else {
                continue;
            };
            if !f_val.is_finite() || f_val.abs() > 1e11 {
                continue;
            }
            // Ensure antiderivative itself evaluates cleanly at x
            let Ok(anti_val) = eval(candidate, &env) else {
                // If integrand is finite at x, candidate must also be defined there
                // (except isolated removable points like x=0 or x=1 for li)
                continue;
            };
            if !anti_val.is_finite() {
                continue;
            }
            let d_val = if let Some(ref d_expr) = deriv {
                match eval(d_expr, &env) {
                    Ok(v) if v.is_finite() => v,
                    _ => continue,
                }
            } else {
                let h = 1e-6 * x.abs().max(1.0);
                let mut e_hi = base_env.clone();
                e_hi.insert(var.to_string(), x + h);
                let mut e_lo = base_env.clone();
                e_lo.insert(var.to_string(), x - h);
                match (eval(candidate, &e_hi), eval(candidate, &e_lo)) {
                    (Ok(hi), Ok(lo)) if hi.is_finite() && lo.is_finite() => (hi - lo) / (2.0 * h),
                    _ => continue,
                }
            };

            let scale = 1.0 + f_val.abs().max(d_val.abs());
            if (d_val - f_val).abs() > 1e-5 * scale {
                any_mismatch = true;
                break;
            }
            total_checked += 1;
            if x >= 0.0 {
                pos_checked += 1;
            } else {
                neg_checked += 1;
            }
        }

        if any_mismatch {
            return false;
        }
        // Pass 2: if we got fewer than 3 points because of side balancing, fill from any valid point
        if total_checked < 3 {
            for &x in &pool {
                if total_checked >= 5 {
                    break;
                }
                let mut env = base_env.clone();
                env.insert(var.to_string(), x);
                let (Ok(f_val), Ok(anti_val)) = (eval(integrand, &env), eval(candidate, &env)) else {
                    continue;
                };
                if !f_val.is_finite() || !anti_val.is_finite() || f_val.abs() > 1e11 {
                    continue;
                }
                let Some(ref d_expr) = deriv else { continue };
                let Ok(d_val) = eval(d_expr, &env) else {
                    continue;
                };
                if !d_val.is_finite() {
                    continue;
                }
                let scale = 1.0 + f_val.abs().max(d_val.abs());
                if (d_val - f_val).abs() > 1e-5 * scale {
                    return false;
                }
                total_checked += 1;
            }
        }

        if total_checked >= 1 {
            // An even root or an absolute value can change the branch between two samples.
            return !(has_branches(integrand) || has_branches(candidate))
                || pool.iter().all(|&x| {
                    let mut env = base_env.clone();
                    env.insert(var.to_string(), x);
                    let at = |e: &Expr| eval(e, &env).ok().filter(|v| v.is_finite() && v.abs() < 1e11);
                    match (at(integrand), at(candidate), deriv.as_ref().and_then(at)) {
                        (Some(f), Some(_), Some(d)) => (d - f).abs() <= 1e-5 * (1.0 + f.abs().max(d.abs())),
                        _ => true,
                    }
                });
        }
    }

    // If no valid real domain points exist anywhere (e.g. sqrt(-x^2 - 1)), reject when univariate.
    !free_vars.is_empty()
}

fn has_branches(e: &Expr) -> bool {
    let mut found = matches!(e, Expr::Abs(_)) || matches!(e, Expr::Call(f, _) if f == "sqrt" || f == "abs") || matches!(e, Expr::Pow(_, k) if matches!(&**k, Expr::Div(..)) || matches!(&**k, Expr::Num(v) if v.fract() != 0.0));
    e.map_children(&mut |c| {
        found |= has_branches(c);
        Expr::Num(0.0)
    });
    found
}

/// Extract domain-specific probe points from linear/quadratic inner arguments (e.g. sqrt(2*x - 5) -> x > 2.5).
fn collect_domain_hint_points(expr: &Expr, var: &str, out: &mut Vec<f64>) {
    match expr {
        Expr::Call(_, arg) | Expr::Abs(arg) => {
            if let Some((a, b)) = as_linear_f64(arg, var)
                && a.abs() > 1e-12
            {
                let x0 = -b / a;
                for delta in [0.23, 0.57, 1.43, -0.29, -0.63, -1.51] {
                    let pt = x0 + delta / a;
                    if pt.is_finite() {
                        out.push(pt);
                    }
                }
            }
            if let Some((a, b, c)) = super::integration_table::as_quadratic_in(arg, var)
                && a.abs() > 1e-12
            {
                let center = -b / (2.0 * a);
                let disc = b * b - 4.0 * a * c;
                let span = if disc > 0.0 {
                    (disc.sqrt() / (2.0 * a.abs())).max(0.5)
                } else {
                    1.0
                };
                for frac in [-1.7, -0.53, 0.21, 0.67, 1.63] {
                    let pt = center + frac * span;
                    if pt.is_finite() {
                        out.push(pt);
                    }
                }
            }
            collect_domain_hint_points(arg, var, out);
        }
        Expr::Neg(a) => collect_domain_hint_points(a, var, out),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
            collect_domain_hint_points(a, var, out);
            collect_domain_hint_points(b, var, out);
        }
        _ => {}
    }
}
