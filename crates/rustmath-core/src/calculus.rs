use std::collections::{BTreeSet, HashMap};

use crate::cas::{differentiate, eval, expr_to_latex, simplify, Expr};

// ============================================================================
// Variable Substitution & Multivariable Calculus
// ============================================================================

/// Substitute `var -> replacement` throughout an expression.
pub fn substitute(expr: &Expr, var: &str, replacement: &Expr) -> Expr {
    match expr {
        Expr::Num(v) => Expr::Num(*v),
        Expr::Var(v) => {
            if v == var {
                replacement.clone()
            } else {
                Expr::Var(v.clone())
            }
        }
        Expr::Neg(a) => Expr::Neg(Box::new(substitute(a, var, replacement))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(substitute(a, var, replacement)),
            Box::new(substitute(b, var, replacement)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(substitute(a, var, replacement)),
            Box::new(substitute(b, var, replacement)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(substitute(a, var, replacement)),
            Box::new(substitute(b, var, replacement)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(substitute(a, var, replacement)),
            Box::new(substitute(b, var, replacement)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(substitute(a, var, replacement)),
            Box::new(substitute(b, var, replacement)),
        ),
        Expr::Call(n, a) => Expr::Call(n.clone(), Box::new(substitute(a, var, replacement))),
        Expr::Abs(a) => Expr::Abs(Box::new(substitute(a, var, replacement))),
        Expr::Factorial(a) => Expr::Factorial(Box::new(substitute(a, var, replacement))),
        Expr::Equation(l, r) => Expr::Equation(
            Box::new(substitute(l, var, replacement)),
            Box::new(substitute(r, var, replacement)),
        ),
        Expr::Compare(l, op, r) => Expr::Compare(
            Box::new(substitute(l, var, replacement)),
            *op,
            Box::new(substitute(r, var, replacement)),
        ),
        other => other.clone(),
    }
}

/// Partial derivative `∂f/∂var`.
pub fn partial_derivative(expr: &Expr, var: &str) -> Result<Expr, String> {
    differentiate(expr, var)
}

/// Gradient vector `∇f = [∂f/∂v₁, ∂f/∂v₂, ...]` for the given variable list.
pub fn gradient(expr: &Expr, vars: &[&str]) -> Result<Vec<Expr>, String> {
    vars.iter().map(|v| differentiate(expr, v)).collect()
}

/// Format a gradient vector as a LaTeX column vector `\begin{pmatrix} ... \end{pmatrix}`.
pub fn gradient_to_latex(grad: &[Expr]) -> String {
    let rows: Vec<String> = grad.iter().map(expr_to_latex).collect();
    format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ "))
}

/// Jacobian matrix `J_{ij} = ∂f_i / ∂x_j`.
pub fn jacobian(funcs: &[Expr], vars: &[&str]) -> Result<Vec<Vec<Expr>>, String> {
    let mut mat = Vec::with_capacity(funcs.len());
    for f in funcs {
        let mut row = Vec::with_capacity(vars.len());
        for v in vars {
            row.push(differentiate(f, v)?);
        }
        mat.push(row);
    }
    Ok(mat)
}

/// Hessian matrix `H_{ij} = ∂²f / (∂x_i ∂x_j)`.
pub fn hessian(expr: &Expr, vars: &[&str]) -> Result<Vec<Vec<Expr>>, String> {
    let grad = gradient(expr, vars)?;
    jacobian(&grad, vars)
}

/// Format a symbolic matrix (Jacobian or Hessian) as LaTeX `pmatrix`.
pub fn symbolic_matrix_to_latex(mat: &[Vec<Expr>]) -> String {
    let rows: Vec<String> = mat
        .iter()
        .map(|row| row.iter().map(expr_to_latex).collect::<Vec<_>>().join(" & "))
        .collect();
    format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ "))
}

// ============================================================================
// Taylor / Maclaurin Series Expansion
// ============================================================================

/// Compute the Taylor series polynomial of `expr` around `var = center` up to `order`.
pub fn taylor_series(expr: &Expr, var: &str, center: f64, order: usize) -> Result<Expr, String> {
    let mut cur = match expr {
        Expr::Equation(_, rhs) => rhs.as_ref().clone(),
        other => other.clone(),
    };
    let mut env = HashMap::new();
    env.insert(var.to_string(), center);

    let mut terms: Vec<Expr> = Vec::new();
    let mut fact = 1.0_f64;

    for k in 0..=order {
        if k > 0 {
            fact *= k as f64;
        }
        let val = eval(&cur, &env)
            .map_err(|e| format!("Taylor serisi {}. mertebede değerlendirilemedi: {}", k, e))?;
        if val.is_finite() && val.abs() > 1e-12 {
            let coeff = val / fact;
            let term = if k == 0 {
                Expr::Num(coeff)
            } else {
                let shifted = if center.abs() < 1e-12 {
                    Expr::Var(var.to_string())
                } else if center > 0.0 {
                    Expr::Sub(Box::new(Expr::Var(var.to_string())), Box::new(Expr::Num(center)))
                } else {
                    Expr::Add(Box::new(Expr::Var(var.to_string())), Box::new(Expr::Num(-center)))
                };
                let pow = if k == 1 {
                    shifted
                } else {
                    Expr::Pow(Box::new(shifted), Box::new(Expr::Num(k as f64)))
                };
                if (coeff - 1.0).abs() < 1e-12 {
                    pow
                } else if (coeff + 1.0).abs() < 1e-12 {
                    Expr::Neg(Box::new(pow))
                } else {
                    Expr::Mul(Box::new(Expr::Num(coeff)), Box::new(pow))
                }
            };
            terms.push(term);
        }
        if k < order {
            cur = differentiate(&cur, var)?;
        }
    }

    if terms.is_empty() {
        return Ok(Expr::Num(0.0));
    }
    let mut iter = terms.into_iter();
    let first = iter.next().unwrap();
    Ok(simplify(
        &iter.fold(first, |acc, t| Expr::Add(Box::new(acc), Box::new(t))),
    ))
}

// ============================================================================
// Symbolic Limits (Direct, L'Hôpital's Rule, Infinity, Numeric Fallback)
// ============================================================================

/// Limit target point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LimitPoint {
    Finite(f64),
    PosInfinity,
    NegInfinity,
}

/// Result of a symbolic/numeric limit evaluation.
#[derive(Debug, Clone, PartialEq)]
pub enum LimitResult {
    Finite(f64),
    PosInfinity,
    NegInfinity,
    Undefined(String),
}

impl LimitResult {
    pub fn to_latex(&self) -> String {
        match self {
            LimitResult::Finite(v) => {
                if (v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
                    format!("{}", v.round() as i64)
                } else {
                    let s = format!("{:.6}", v);
                    s.trim_end_matches('0').trim_end_matches('.').to_string()
                }
            }
            LimitResult::PosInfinity => "\\infty".into(),
            LimitResult::NegInfinity => "-\\infty".into(),
            LimitResult::Undefined(msg) => format!("\\text{{{}}}", msg),
        }
    }
}

/// Compute `lim_{var -> point} expr` using direct substitution, L'Hôpital's rule (up to 4 iterations),
/// and symmetric two-sided asymptotic verification.
pub fn symbolic_limit(expr: &Expr, var: &str, point: LimitPoint) -> LimitResult {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };

    match point {
        LimitPoint::Finite(a) => {
            let mut env = HashMap::new();
            env.insert(var.to_string(), a);

            // 1. Direct substitution
            if let Ok(v) = eval(target, &env) {
                if v.is_finite() {
                    return LimitResult::Finite(if v.abs() < 1e-12 { 0.0 } else { v });
                }
            }

            // 2. L'Hôpital's rule for 0/0 or ∞/∞
            if let Expr::Div(num, den) = target {
                let mut cur_n = num.as_ref().clone();
                let mut cur_d = den.as_ref().clone();
                for _ in 0..4 {
                    let nv = eval(&cur_n, &env).ok();
                    let dv = eval(&cur_d, &env).ok();
                    let is_zero_zero = matches!((nv, dv), (Some(n), Some(d)) if n.abs() < 1e-9 && d.abs() < 1e-9);
                    let is_inf_inf = matches!((nv, dv), (Some(n), Some(d)) if !n.is_finite() && !d.is_finite());
                    if is_zero_zero || is_inf_inf {
                        if let (Ok(dn), Ok(dd)) = (differentiate(&cur_n, var), differentiate(&cur_d, var)) {
                            cur_n = dn;
                            cur_d = dd;
                            if let (Ok(n2), Ok(d2)) = (eval(&cur_n, &env), eval(&cur_d, &env)) {
                                if n2.is_finite() && d2.is_finite() && d2.abs() > 1e-12 {
                                    let q = n2 / d2;
                                    return LimitResult::Finite(if q.abs() < 1e-12 { 0.0 } else { q });
                                }
                            }
                        } else {
                            break;
                        }
                    } else {
                        break;
                    }
                }
            }

            // 3. Two-sided numerical approach
            let mut left_vals = Vec::new();
            let mut right_vals = Vec::new();
            for &h in &[1e-4, 1e-6, 1e-8] {
                env.insert(var.to_string(), a - h);
                if let Ok(v) = eval(target, &env) {
                    left_vals.push(v);
                }
                env.insert(var.to_string(), a + h);
                if let Ok(v) = eval(target, &env) {
                    right_vals.push(v);
                }
            }

            if let (Some(&l), Some(&r)) = (left_vals.last(), right_vals.last()) {
                if l.is_finite() && r.is_finite() {
                    if (l - r).abs() < 1e-3 * (1.0 + l.abs().max(r.abs())) {
                        let mid = 0.5 * (l + r);
                        return LimitResult::Finite(if mid.abs() < 1e-10 { 0.0 } else { mid });
                    }
                    if l > 1e6 && r > 1e6 {
                        return LimitResult::PosInfinity;
                    }
                    if l < -1e6 && r < -1e6 {
                        return LimitResult::NegInfinity;
                    }
                    return LimitResult::Undefined("Sağ ve sol limitler farklı".into());
                }
            }
            LimitResult::Undefined("Limit mevcut değil".into())
        }
        LimitPoint::PosInfinity | LimitPoint::NegInfinity => {
            let sign = if point == LimitPoint::PosInfinity { 1.0 } else { -1.0 };
            let mut env = HashMap::new();
            let xs = [1e3 * sign, 1e5 * sign, 1e7 * sign];
            let mut vals = Vec::new();
            for x in xs {
                env.insert(var.to_string(), x);
                if let Ok(v) = eval(target, &env) {
                    vals.push(v);
                }
            }
            if vals.len() >= 2 {
                let last = *vals.last().unwrap();
                let prev = vals[vals.len() - 2];
                if last.is_finite() && prev.is_finite() && (last - prev).abs() < 1e-3 * (1.0 + last.abs()) {
                    return LimitResult::Finite(if last.abs() < 1e-10 { 0.0 } else { last });
                }
                if last > 1e6 && last > prev {
                    return LimitResult::PosInfinity;
                }
                if last < -1e6 && last < prev {
                    return LimitResult::NegInfinity;
                }
            }
            LimitResult::Undefined("Sonsuzda limit yakınsamadı".into())
        }
    }
}

// ============================================================================
// Symbolic Integration (Elementary Rules + Linear Substitution)
// ============================================================================

fn contains_var_calc(expr: &Expr, var: &str) -> bool {
    let mut set = BTreeSet::new();
    collect_vars_calc(expr, &mut set);
    set.contains(var)
}

fn collect_vars_calc(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Num(_) => {}
        Expr::Var(v) => {
            out.insert(v.clone());
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => {
            collect_vars_calc(a, out);
        }
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b)
        | Expr::Compare(a, _, b) => {
            collect_vars_calc(a, out);
            collect_vars_calc(b, out);
        }
        _ => {}
    }
}

/// Extract linear form `a * var + b` if `expr` is affine in `var` with `a != 0`.
fn as_linear_in(expr: &Expr, var: &str) -> Option<(f64, f64)> {
    match expr {
        Expr::Num(c) => Some((0.0, *c)),
        Expr::Var(v) if v == var => Some((1.0, 0.0)),
        Expr::Neg(inner) => {
            let (a, b) = as_linear_in(inner, var)?;
            Some((-a, -b))
        }
        Expr::Add(l, r) => {
            let (a1, b1) = as_linear_in(l, var)?;
            let (a2, b2) = as_linear_in(r, var)?;
            Some((a1 + a2, b1 + b2))
        }
        Expr::Sub(l, r) => {
            let (a1, b1) = as_linear_in(l, var)?;
            let (a2, b2) = as_linear_in(r, var)?;
            Some((a1 - a2, b1 - b2))
        }
        Expr::Mul(l, r) => {
            let (a1, b1) = as_linear_in(l, var)?;
            let (a2, b2) = as_linear_in(r, var)?;
            if a1 != 0.0 && a2 != 0.0 {
                return None;
            }
            Some((a1 * b2 + a2 * b1, b1 * b2))
        }
        Expr::Div(l, r) => {
            let (a2, b2) = as_linear_in(r, var)?;
            if a2 != 0.0 || b2.abs() < 1e-12 {
                return None;
            }
            let (a1, b1) = as_linear_in(l, var)?;
            Some((a1 / b2, b1 / b2))
        }
        _ => None,
    }
}

/// Compute an elementary symbolic antiderivative `∫ expr d(var)` (omitting `+ C`).
pub fn symbolic_integrate(expr: &Expr, var: &str) -> Result<Expr, String> {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };
    let s = simplify(target);
    let raw = integrate_raw(&s, var)?;
    Ok(simplify(&raw))
}

fn integrate_raw(expr: &Expr, var: &str) -> Result<Expr, String> {
    // Constant w.r.t. var: ∫ c dx = c * x
    if !contains_var_calc(expr, var) {
        return Ok(Expr::Mul(Box::new(expr.clone()), Box::new(Expr::Var(var.into()))));
    }

    match expr {
        Expr::Var(v) if v == var => {
            // ∫ x dx = x^2 / 2
            Ok(Expr::Div(
                Box::new(Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(2.0)))),
                Box::new(Expr::Num(2.0)),
            ))
        }
        Expr::Neg(a) => Ok(Expr::Neg(Box::new(integrate_raw(a, var)?))),
        Expr::Add(a, b) => Ok(Expr::Add(
            Box::new(integrate_raw(a, var)?),
            Box::new(integrate_raw(b, var)?),
        )),
        Expr::Sub(a, b) => Ok(Expr::Sub(
            Box::new(integrate_raw(a, var)?),
            Box::new(integrate_raw(b, var)?),
        )),
        Expr::Mul(a, b) => {
            if !contains_var_calc(a, var) {
                return Ok(Expr::Mul(a.clone(), Box::new(integrate_raw(b, var)?)));
            }
            if !contains_var_calc(b, var) {
                return Ok(Expr::Mul(b.clone(), Box::new(integrate_raw(a, var)?)));
            }
            // x * e^x or x * sin(x) / x * cos(x) by integration by parts
            if matches!(a.as_ref(), Expr::Var(v) if v == var) {
                if let Expr::Call(name, arg) = b.as_ref() {
                    if matches!(arg.as_ref(), Expr::Var(v) if v == var) {
                        let x = Expr::Var(var.into());
                        match name.as_str() {
                            "exp" => {
                                // ∫ x e^x dx = (x - 1) e^x
                                return Ok(Expr::Mul(
                                    Box::new(Expr::Sub(Box::new(x), Box::new(Expr::Num(1.0)))),
                                    b.clone(),
                                ));
                            }
                            "sin" => {
                                // ∫ x sin(x) dx = sin(x) - x cos(x)
                                return Ok(Expr::Sub(
                                    Box::new(Expr::Call("sin".into(), Box::new(x.clone()))),
                                    Box::new(Expr::Mul(
                                        Box::new(x.clone()),
                                        Box::new(Expr::Call("cos".into(), Box::new(x))),
                                    )),
                                ));
                            }
                            "cos" => {
                                // ∫ x cos(x) dx = cos(x) + x sin(x)
                                return Ok(Expr::Add(
                                    Box::new(Expr::Call("cos".into(), Box::new(x.clone()))),
                                    Box::new(Expr::Mul(
                                        Box::new(x.clone()),
                                        Box::new(Expr::Call("sin".into(), Box::new(x))),
                                    )),
                                ));
                            }
                            _ => {}
                        }
                    }
                }
            }
            Err("Bu çarpımın kapalı form sembolik integrali desteklenmiyor".into())
        }
        Expr::Div(num, den) => {
            if !contains_var_calc(den, var) {
                return Ok(Expr::Div(Box::new(integrate_raw(num, var)?), den.clone()));
            }
            // c / (a*x + b) -> (c/a) * ln|a*x + b|
            if !contains_var_calc(num, var) {
                if let Some((a, _b)) = as_linear_in(den, var) {
                    if a.abs() > 1e-12 {
                        return Ok(Expr::Mul(
                            Box::new(Expr::Div(num.clone(), Box::new(Expr::Num(a)))),
                            Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(den.clone())))),
                        ));
                    }
                }
                // 1 / (1 + x^2) -> arctan(x)
                if let Expr::Add(p1, p2) = den.as_ref() {
                    let is_1_plus_x2 = (matches!(p1.as_ref(), Expr::Num(v) if (*v - 1.0).abs() < 1e-12)
                        && matches!(p2.as_ref(), Expr::Pow(bx, ex) if matches!(bx.as_ref(), Expr::Var(v) if v == var) && matches!(ex.as_ref(), Expr::Num(e) if (*e - 2.0).abs() < 1e-12)))
                        || (matches!(p2.as_ref(), Expr::Num(v) if (*v - 1.0).abs() < 1e-12)
                            && matches!(p1.as_ref(), Expr::Pow(bx, ex) if matches!(bx.as_ref(), Expr::Var(v) if v == var) && matches!(ex.as_ref(), Expr::Num(e) if (*e - 2.0).abs() < 1e-12)));
                    if is_1_plus_x2 {
                        return Ok(Expr::Mul(
                            num.clone(),
                            Box::new(Expr::Call("arctan".into(), Box::new(Expr::Var(var.into())))),
                        ));
                    }
                }
                // 1 / x^n -> x^(-n+1) / (-n+1)
                if let Expr::Pow(base, exp) = den.as_ref() {
                    if !contains_var_calc(exp, var) {
                        let neg_exp = Expr::Neg(exp.clone());
                        let shifted = Expr::Pow(base.clone(), Box::new(neg_exp));
                        return Ok(Expr::Mul(num.clone(), Box::new(integrate_raw(&shifted, var)?)));
                    }
                }
            }
            Err("Bu bölümün kapalı form sembolik integrali desteklenmiyor".into())
        }
        Expr::Pow(base, exp) => {
            // (a*x + b)^n where n is constant
            if !contains_var_calc(exp, var) {
                if let Some((a, _b)) = as_linear_in(base, var) {
                    if a.abs() > 1e-12 {
                        let n_val = eval(exp, &HashMap::new()).ok();
                        if n_val.is_some_and(|n| (n + 1.0).abs() < 1e-12) {
                            return Ok(Expr::Div(
                                Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(base.clone())))),
                                Box::new(Expr::Num(a)),
                            ));
                        }
                        let n_plus_1 = simplify(&Expr::Add(exp.clone(), Box::new(Expr::Num(1.0))));
                        let denom = simplify(&Expr::Mul(Box::new(Expr::Num(a)), Box::new(n_plus_1.clone())));
                        return Ok(Expr::Div(
                            Box::new(Expr::Pow(base.clone(), Box::new(n_plus_1))),
                            Box::new(denom),
                        ));
                    }
                }
            }
            // c^(a*x + b)
            if !contains_var_calc(base, var) {
                if let Some((a, _b)) = as_linear_in(exp, var) {
                    if a.abs() > 1e-12 {
                        let ln_base = if matches!(base.as_ref(), Expr::Var(s) if s == "e") {
                            Expr::Num(1.0)
                        } else {
                            Expr::Call("ln".into(), base.clone())
                        };
                        let denom = simplify(&Expr::Mul(Box::new(Expr::Num(a)), Box::new(ln_base)));
                        return Ok(Expr::Div(Box::new(expr.clone()), Box::new(denom)));
                    }
                }
            }
            Err("Bu kuvvet ifadesinin kapalı form sembolik integrali desteklenmiyor".into())
        }
        Expr::Call(name, arg) => {
            // Linear substitution u = a*x + b
            if let Some((a, _b)) = as_linear_in(arg, var) {
                if a.abs() > 1e-12 {
                    let anti_u = match name.as_str() {
                        "sin" => Expr::Neg(Box::new(Expr::Call("cos".into(), arg.clone()))),
                        "cos" => Expr::Call("sin".into(), arg.clone()),
                        "exp" => Expr::Call("exp".into(), arg.clone()),
                        "sinh" => Expr::Call("cosh".into(), arg.clone()),
                        "cosh" => Expr::Call("sinh".into(), arg.clone()),
                        "sqrt" => Expr::Mul(
                            Box::new(Expr::Div(Box::new(Expr::Num(2.0)), Box::new(Expr::Num(3.0)))),
                            Box::new(Expr::Pow(
                                arg.clone(),
                                Box::new(Expr::Div(Box::new(Expr::Num(3.0)), Box::new(Expr::Num(2.0)))),
                            )),
                        ),
                        "ln" => Expr::Sub(
                            Box::new(Expr::Mul(arg.clone(), Box::new(Expr::Call("ln".into(), arg.clone())))),
                            arg.clone(),
                        ),
                        "tan" => Expr::Neg(Box::new(Expr::Call(
                            "ln".into(),
                            Box::new(Expr::Abs(Box::new(Expr::Call("cos".into(), arg.clone())))),
                        ))),
                        _ => {
                            return Err(format!(
                                "`{}` fonksiyonunun sembolik integrali desteklenmiyor",
                                name
                            ))
                        }
                    };
                    return Ok(if (a - 1.0).abs() < 1e-12 {
                        anti_u
                    } else {
                        Expr::Div(Box::new(anti_u), Box::new(Expr::Num(a)))
                    });
                }
            }
            Err(format!("`{}` ifadesinin sembolik integrali bulunamadı", expr_to_latex(expr)))
        }
        _ => Err("Bu ifadenin sembolik integrali desteklenmiyor".into()),
    }
}

/// Evaluate a definite integral `∫_a^b f(var) d(var)`: tries Fundamental Theorem of Calculus
/// using `symbolic_integrate`, and falls back to composite Simpson's rule if needed.
pub fn definite_integrate(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, Option<Expr>), String> {
    if let Ok(anti) = symbolic_integrate(expr, var) {
        let mut env_hi = base_vars.clone();
        env_hi.insert(var.to_string(), upper);
        let mut env_lo = base_vars.clone();
        env_lo.insert(var.to_string(), lower);
        if let (Ok(hi), Ok(lo)) = (eval(&anti, &env_hi), eval(&anti, &env_lo)) {
            if hi.is_finite() && lo.is_finite() {
                return Ok((hi - lo, Some(anti)));
            }
        }
    }
    // Composite Simpson fallback
    let n = 400usize;
    let h = (upper - lower) / (n as f64);
    let mut local = base_vars.clone();
    let mut sum = 0.0;
    for i in 0..=n {
        let x = lower + (i as f64) * h;
        local.insert(var.to_string(), x);
        let fx = eval(expr, &local)?;
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += w * fx;
    }
    Ok((sum * h / 3.0, None))
}
