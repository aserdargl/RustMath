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

/// Divergence `∇ · F = ∑ ∂F_i / ∂x_i` of a vector field `field` with respect to `vars`.
pub fn divergence(field: &[Expr], vars: &[&str]) -> Result<Expr, String> {
    if field.len() != vars.len() || field.is_empty() {
        return Err(format!(
            "Diverjans için vektör alanı ({}) ve değişken sayısı ({}) eşit ve sıfırdan büyük olmalı",
            field.len(),
            vars.len()
        ));
    }
    let mut terms = Vec::with_capacity(field.len());
    for (f, v) in field.iter().zip(vars.iter()) {
        terms.push(differentiate(f, v)?);
    }
    let mut iter = terms.into_iter();
    let first = iter.next().unwrap();
    Ok(simplify(&iter.fold(first, |acc, t| Expr::Add(Box::new(acc), Box::new(t)))))
}

/// Curl `∇ × F` of a 3D vector field `[F_x, F_y, F_z]` with respect to 3 variables `[x, y, z]`.
pub fn curl(field: &[Expr], vars: &[&str]) -> Result<Vec<Expr>, String> {
    if field.len() != 3 || vars.len() != 3 {
        return Err("Rotasyonel (curl) yalnızca 3 boyutlu vektör alanları için tanımlı".into());
    }
    let cx = simplify(&Expr::Sub(
        Box::new(differentiate(&field[2], vars[1])?),
        Box::new(differentiate(&field[1], vars[2])?),
    ));
    let cy = simplify(&Expr::Sub(
        Box::new(differentiate(&field[0], vars[2])?),
        Box::new(differentiate(&field[2], vars[0])?),
    ));
    let cz = simplify(&Expr::Sub(
        Box::new(differentiate(&field[1], vars[0])?),
        Box::new(differentiate(&field[0], vars[1])?),
    ));
    Ok(vec![cx, cy, cz])
}

/// Laplacian `∇²f = ∑ ∂²f / ∂x_i²` of a scalar field `expr`.
pub fn laplacian(expr: &Expr, vars: &[&str]) -> Result<Expr, String> {
    if vars.is_empty() {
        return Err("Laplasyen için en az bir değişken gerekli".into());
    }
    let mut terms = Vec::with_capacity(vars.len());
    for v in vars {
        let d1 = differentiate(expr, v)?;
        let d2 = differentiate(&d1, v)?;
        terms.push(d2);
    }
    let mut iter = terms.into_iter();
    let first = iter.next().unwrap();
    Ok(simplify(&iter.fold(first, |acc, t| Expr::Add(Box::new(acc), Box::new(t)))))
}

/// Directional derivative `D_u f = ∇f · (dir / ||dir||)` in the unit direction of `dir`.
pub fn directional_derivative(expr: &Expr, vars: &[&str], dir: &[f64]) -> Result<Expr, String> {
    if vars.len() != dir.len() || vars.is_empty() {
        return Err("Değişken ve yön vektörü boyutları eşleşmeli".into());
    }
    let norm = dir.iter().map(|x| x * x).sum::<f64>().sqrt();
    if norm < 1e-15 {
        return Err("Yön vektörü sıfır olamaz".into());
    }
    let grad = gradient(expr, vars)?;
    let mut acc: Option<Expr> = None;
    for (g, &d) in grad.into_iter().zip(dir.iter()) {
        let u = d / norm;
        if u.abs() < 1e-15 {
            continue;
        }
        let term = Expr::Mul(Box::new(Expr::Num(u)), Box::new(g));
        acc = Some(match acc {
            None => term,
            Some(prev) => Expr::Add(Box::new(prev), Box::new(term)),
        });
    }
    Ok(simplify(&acc.unwrap_or(Expr::Num(0.0))))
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
        if val.is_finite() && val != 0.0 {
            let coeff = val / fact;
            let term = if k == 0 {
                Expr::Num(coeff)
            } else {
                let shifted = if center == 0.0 {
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
                if coeff == 1.0 {
                    pow
                } else if coeff == -1.0 {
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

/// Compute the Laurent series of `expr` around `var = center` up to `order` (supports poles up to order 8).
pub fn laurent_series(expr: &Expr, var: &str, center: f64, order: i32) -> Result<Expr, String> {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs.as_ref().clone(),
        other => other.clone(),
    };
    let shifted = if center == 0.0 {
        Expr::Var(var.to_string())
    } else if center > 0.0 {
        Expr::Sub(Box::new(Expr::Var(var.to_string())), Box::new(Expr::Num(center)))
    } else {
        Expr::Add(Box::new(Expr::Var(var.to_string())), Box::new(Expr::Num(-center)))
    };

    let mut center_env = HashMap::new();
    center_env.insert(var.to_string(), center);

    let mut pole_order: i32 = 0;
    let mut g = target.clone();
    loop {
        let direct_ok = eval(&g, &center_env).is_ok_and(|v| v.is_finite() && v.abs() < 1e8);
        if direct_ok {
            break;
        }
        let lim = symbolic_limit(&g, var, LimitPoint::Finite(center));
        if matches!(lim, LimitResult::Finite(v) if v.is_finite() && v.abs() < 1e8) {
            break;
        }
        if pole_order >= 8 {
            return Err("Laurent serisi için kutup mertebesi çok yüksek veya esas tekillik var".into());
        }
        pole_order += 1;
        let factor = if pole_order == 1 {
            shifted.clone()
        } else {
            Expr::Pow(Box::new(shifted.clone()), Box::new(Expr::Num(pole_order as f64)))
        };
        g = if let Expr::Div(ref num, ref den) = target {
            if **den == factor {
                (**num).clone()
            } else {
                simplify(&Expr::Mul(Box::new(factor), Box::new(target.clone())))
            }
        } else {
            simplify(&Expr::Mul(Box::new(factor), Box::new(target.clone())))
        };
    }

    let max_k = (order + pole_order).max(0) as usize;
    let mut cur = g;
    let mut terms: Vec<Expr> = Vec::new();
    let mut fact = 1.0_f64;
    for k in 0..=max_k {
        if k > 0 {
            fact *= k as f64;
        }
        let val = match symbolic_limit(&cur, var, LimitPoint::Finite(center)) {
            LimitResult::Finite(v) if v.is_finite() => v,
            _ => {
                let h = 1e-5;
                let mut e1 = HashMap::new();
                e1.insert(var.to_string(), center + h);
                let mut e2 = HashMap::new();
                e2.insert(var.to_string(), center - h);
                let v1 = eval(&cur, &e1)?;
                let v2 = eval(&cur, &e2)?;
                0.5 * (v1 + v2)
            }
        };
        let deg = (k as i32) - pole_order;
        if val.is_finite() && val.abs() > 1e-10 && deg <= order {
            let coeff = val / fact;
            let term = if deg == 0 {
                Expr::Num(coeff)
            } else if deg > 0 {
                let pow = if deg == 1 {
                    shifted.clone()
                } else {
                    Expr::Pow(Box::new(shifted.clone()), Box::new(Expr::Num(deg as f64)))
                };
                if coeff == 1.0 {
                    pow
                } else if coeff == -1.0 {
                    Expr::Neg(Box::new(pow))
                } else {
                    Expr::Mul(Box::new(Expr::Num(coeff)), Box::new(pow))
                }
            } else {
                let abs_deg = -deg;
                let denom = if abs_deg == 1 {
                    shifted.clone()
                } else {
                    Expr::Pow(Box::new(shifted.clone()), Box::new(Expr::Num(abs_deg as f64)))
                };
                Expr::Div(Box::new(Expr::Num(coeff)), Box::new(denom))
            };
            terms.push(term);
        }
        if k < max_k {
            cur = simplify(&differentiate(&cur, var)?);
        }
    }
    if terms.is_empty() {
        return Ok(Expr::Num(0.0));
    }
    let mut it = terms.into_iter();
    let first = it.next().unwrap();
    Ok(it.fold(first, |acc, t| Expr::Add(Box::new(acc), Box::new(t))))
}

fn match_neg_ax2(expr: &Expr, var: &str) -> Option<f64> {
    match expr {
        Expr::Neg(inner) => {
            if let Expr::Pow(b, e) = inner.as_ref()
                && matches!(b.as_ref(), Expr::Var(v) if v == var)
                    && matches!(e.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12)
                {
                    return Some(1.0);
                }
            if let Expr::Mul(c, p) = inner.as_ref()
                && let (Expr::Num(a), Expr::Pow(b, e)) = (c.as_ref(), p.as_ref())
                    && *a > 0.0
                        && matches!(b.as_ref(), Expr::Var(v) if v == var)
                        && matches!(e.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12)
                    {
                        return Some(*a);
                    }
            None
        }
        Expr::Mul(c, p) => {
            if let (Expr::Num(a), Expr::Pow(b, e)) = (c.as_ref(), p.as_ref())
                && *a < 0.0
                    && matches!(b.as_ref(), Expr::Var(v) if v == var)
                    && matches!(e.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12)
                {
                    return Some(-*a);
                }
            None
        }
        _ => None,
    }
}

// ============================================================================
// Symbolic Limits (Direct, L'Hôpital's Rule, Infinity, Numeric Fallback)
// ============================================================================

/// Limit target point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LimitPoint {
    Finite(f64),
    Left(f64),
    Right(f64),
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
            LimitResult::Finite(v) => v.to_string(),
            LimitResult::PosInfinity => "\\infty".into(),
            LimitResult::NegInfinity => "-\\infty".into(),
            LimitResult::Undefined(msg) => format!("\\text{{{}}}", msg),
        }
    }
}

/// Compute `lim_{var -> point} expr` using direct substitution, indeterminate form
/// transformations (`0·∞`, `∞-∞`, `1^∞`, `0^0`, `∞^0`), L'Hôpital's rule (up to 6 iterations),
/// Taylor series dominant-term analysis, and one/two-sided numerical verification.
pub fn symbolic_limit(expr: &Expr, var: &str, point: LimitPoint) -> LimitResult {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };

    match point {
        LimitPoint::Finite(a) => eval_finite_limit(target, var, a, 0),
        LimitPoint::Left(a) => eval_onesided_limit(target, var, a, -1.0),
        LimitPoint::Right(a) => eval_onesided_limit(target, var, a, 1.0),
        LimitPoint::PosInfinity | LimitPoint::NegInfinity => {
            let sign = if point == LimitPoint::PosInfinity { 1.0 } else { -1.0 };
            // Try transforming x -> 1/t as t -> 0^+ or 0^-
            let inv_t = Expr::Div(Box::new(Expr::Num(1.0)), Box::new(Expr::Var("__lim_t".into())));
            let transformed = simplify(&substitute(target, var, &inv_t));
            let side = if sign > 0.0 { 1.0 } else { -1.0 };
            if let LimitResult::Finite(v) = eval_onesided_limit_raw(&transformed, "__lim_t", 0.0, side) {
                return LimitResult::Finite(v);
            }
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

fn eval_finite_limit(target: &Expr, var: &str, a: f64, depth: u8) -> LimitResult {
    if depth > 3 {
        return LimitResult::Undefined("Limit derinliği aşıldı".into());
    }
    let mut env = HashMap::new();
    env.insert(var.to_string(), a);

    // 1. Direct substitution
    if let Ok(v) = eval(target, &env)
        && v.is_finite() {
            return LimitResult::Finite(v);
        }

    // 2. Indeterminate power forms: f(x)^g(x) = exp(g(x) * ln(f(x)))
    if let Expr::Pow(base, exp) = target {
        let bv = eval(base, &env).ok();
        let ev = eval(exp, &env).ok();
        let is_indet_pow = match (bv, ev) {
            (Some(b), Some(e)) if (b - 1.0).abs() < 1e-9 && !e.is_finite() => true,
            (Some(b), Some(e)) if b.abs() < 1e-9 && e.abs() < 1e-9 => true,
            (Some(b), Some(e)) if !b.is_finite() && e.abs() < 1e-9 => true,
            (Some(b), None) if (b - 1.0).abs() < 1e-9 || b.abs() < 1e-9 => true,
            _ => false,
        };
        if is_indet_pow {
            let log_prod = Expr::Mul(
                exp.clone(),
                Box::new(Expr::Call("ln".into(), base.clone())),
            );
            match eval_finite_limit(&log_prod, var, a, depth + 1) {
                LimitResult::Finite(l) => {
                    let res = l.exp();
                    return LimitResult::Finite(if res.abs() < 1e-12 { 0.0 } else { res });
                }
                LimitResult::PosInfinity => return LimitResult::PosInfinity,
                LimitResult::NegInfinity => return LimitResult::Finite(0.0),
                _ => {}
            }
        }
    }

    // 3. Indeterminate product 0 * ∞ -> f / (1/g)
    if let Expr::Mul(lhs, rhs) = target {
        let lv = eval(lhs, &env).ok();
        let rv = eval(rhs, &env).ok();
        let recast = match (lv, rv) {
            (Some(l), r) if l.abs() < 1e-9 && !r.is_some_and(|v| v.is_finite()) => {
                Some(Expr::Div(lhs.clone(), Box::new(Expr::Div(Box::new(Expr::Num(1.0)), rhs.clone()))))
            }
            (l, Some(r)) if r.abs() < 1e-9 && !l.is_some_and(|v| v.is_finite()) => {
                Some(Expr::Div(rhs.clone(), Box::new(Expr::Div(Box::new(Expr::Num(1.0)), lhs.clone()))))
            }
            _ => None,
        };
        if let Some(frac) = recast
            && let LimitResult::Finite(v) = eval_finite_limit(&frac, var, a, depth + 1) {
                return LimitResult::Finite(v);
            }
    }

    // 4. L'Hôpital's rule for 0/0 or ∞/∞ (up to 6 iterations)
    if let Expr::Div(num, den) = target {
        // Compare exact lowest powers at the origin before numerical sampling.
        if a == 0.0
            && let Some(p) = crate::poly::UniPoly::from_expr(num,var)
            && let Some(q) = crate::poly::UniPoly::from_expr(den,var)
        {
            let first = |p: &crate::poly::UniPoly| p.coeffs.iter().position(|c| !c.is_zero());
            let Some(j) = first(&q) else { return LimitResult::Undefined("Sıfır payda".into()); };
            let Some(i) = first(&p) else { return LimitResult::Finite(0.0); };
            if i > j { return LimitResult::Finite(0.0); }
            let coefficient = p.coeffs[i].to_f64() / q.coeffs[j].to_f64();
            if i == j { return LimitResult::Finite(coefficient); }
            if (j-i)%2 == 1 { return LimitResult::Undefined("Sağ ve sol limitler farklı".into()); }
            return if coefficient > 0.0 { LimitResult::PosInfinity } else { LimitResult::NegInfinity };
        }
        let mut cur_n = num.as_ref().clone();
        let mut cur_d = den.as_ref().clone();
        for _ in 0..6 {
            let nv = eval(&cur_n, &env).ok();
            let dv = eval(&cur_d, &env).ok();
            let is_zero_zero = matches!((nv, dv), (Some(n), Some(d)) if n == 0.0 && d == 0.0);
            let is_inf_inf = matches!((nv, dv), (Some(n), Some(d)) if !n.is_finite() && !d.is_finite());
            if is_zero_zero || is_inf_inf {
                if let (Ok(dn), Ok(dd)) = (differentiate(&cur_n, var), differentiate(&cur_d, var)) {
                    cur_n = simplify(&dn);
                    cur_d = simplify(&dd);
                    if let (Ok(n2), Ok(d2)) = (eval(&cur_n, &env), eval(&cur_d, &env))
                        && n2.is_finite() && d2.is_finite() && d2 != 0.0 {
                            let q = n2 / d2;
                            return LimitResult::Finite(q);
                        }
                } else {
                    break;
                }
            } else {
                break;
            }
        }

        // 5. Taylor dominant-term fallback for 0/0 fractions
        if let Some(val) = taylor_fraction_limit(num, den, var, a) {
            return LimitResult::Finite(val);
        }
    }

    // 6. Two-sided numerical approach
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

    if let (Some(&l), Some(&r)) = (left_vals.last(), right_vals.last())
        && l.is_finite() && r.is_finite() {
            // Agreement across sides alone also holds for even poles.
            let growing = |values: &[f64]| matches!(values,
                [a, b, c] if a.signum() == b.signum() && b.signum() == c.signum()
                    && b.abs() > 10.0 * a.abs() && c.abs() > 10.0 * b.abs());
            if growing(&left_vals) && growing(&right_vals) && l.signum() == r.signum() {
                return if l > 0.0 { LimitResult::PosInfinity } else { LimitResult::NegInfinity };
            }
            let close = |x: f64, y: f64| (x-y).abs() < 1e-5 * (1.0 + x.abs().max(y.abs()));
            if close(l,r) && left_vals.len() == 3 && right_vals.len() == 3
                && close(l,left_vals[1]) && close(r,right_vals[1]) {
                return LimitResult::Finite(l.midpoint(r));
            }
            return LimitResult::Undefined("Sağ ve sol limitler farklı".into());
        }
    LimitResult::Undefined("Limit mevcut değil".into())
}

fn eval_onesided_limit(target: &Expr, var: &str, a: f64, dir: f64) -> LimitResult {
    let mut env = HashMap::new();
    env.insert(var.to_string(), a);
    if let Ok(v) = eval(target, &env)
        && v.is_finite() {
            return LimitResult::Finite(v);
        }
    eval_onesided_limit_raw(target, var, a, dir)
}

fn eval_onesided_limit_raw(target: &Expr, var: &str, a: f64, dir: f64) -> LimitResult {
    let mut env = HashMap::new();
    let mut vals = Vec::new();
    for &h in &[1e-3, 1e-5, 1e-7, 1e-9] {
        env.insert(var.to_string(), a + dir * h);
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
    LimitResult::Undefined("Tek taraflı limit mevcut değil".into())
}

fn taylor_fraction_limit(num: &Expr, den: &Expr, var: &str, a: f64) -> Option<f64> {
    let mut env = HashMap::new();
    env.insert(var.to_string(), a);
    let mut cn = num.clone();
    let mut cd = den.clone();
    for _ in 0..8 {
        let nv = eval(&cn, &env).ok()?;
        let dv = eval(&cd, &env).ok()?;
        if !nv.is_finite() || !dv.is_finite() {
            return None;
        }
        if nv != 0.0 || dv != 0.0 {
            if dv == 0.0 {
                return None;
            }
            return Some(nv / dv);
        }
        cn = simplify(&differentiate(&cn, var).ok()?);
        cd = simplify(&differentiate(&cd, var).ok()?);
    }
    None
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
            // Generalized integration by parts for x^n * exp/sin/cos/ln and exp(ax) * sin/cos(bx)
            if let Some(ibp) = try_integrate_by_parts(a, b, var)
                .or_else(|| try_integrate_by_parts(b, a, var))
            {
                return Ok(ibp);
            }
            // General u-substitution: check if one factor is c * u'(x) for u inside the other factor
            if let Some(usub) = try_u_substitution(a, b, var)
                .or_else(|| try_u_substitution(b, a, var))
            {
                return Ok(usub);
            }
            Err("Bu çarpımın kapalı form sembolik integrali desteklenmiyor".into())
        }
        Expr::Div(num, den) => {
            if !contains_var_calc(den, var) {
                return Ok(Expr::Div(Box::new(integrate_raw(num, var)?), den.clone()));
            }
            // c / (a*x + b) -> (c/a) * ln|a*x + b|
            if !contains_var_calc(num, var) {
                if let Some((a, _b)) = as_linear_in(den, var)
                    && a.abs() > 1e-12 {
                        return Ok(Expr::Mul(
                            Box::new(Expr::Div(num.clone(), Box::new(Expr::Num(a)))),
                            Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(den.clone())))),
                        ));
                    }
                // 1 / sqrt(a^2 - x^2) -> arcsin(x / a)
                if let Expr::Call(fn_name, inner) = den.as_ref()
                    && fn_name == "sqrt"
                        && let Some(a2) = match_const_minus_x2(inner, var)
                            && a2 > 0.0 {
                                let a_val = a2.sqrt();
                                return Ok(Expr::Mul(
                                    num.clone(),
                                    Box::new(Expr::Call(
                                        "arcsin".into(),
                                        Box::new(Expr::Div(
                                            Box::new(Expr::Var(var.into())),
                                            Box::new(Expr::Num(a_val)),
                                        )),
                                    )),
                                ));
                            }
                // 1 / (a^2 + x^2) -> (1/a) * arctan(x/a)
                if let Some(a2) = match_const_plus_x2(den, var)
                    && a2 > 0.0 {
                        let a_val = a2.sqrt();
                        return Ok(Expr::Mul(
                            Box::new(Expr::Div(num.clone(), Box::new(Expr::Num(a_val)))),
                            Box::new(Expr::Call(
                                "arctan".into(),
                                Box::new(Expr::Div(
                                    Box::new(Expr::Var(var.into())),
                                    Box::new(Expr::Num(a_val)),
                                )),
                            )),
                        ));
                    }
                // 1 / x^n -> x^(-n+1) / (-n+1)
                if let Expr::Pow(base, exp) = den.as_ref()
                    && !contains_var_calc(exp, var) {
                        let neg_exp = Expr::Neg(exp.clone());
                        let shifted = Expr::Pow(base.clone(), Box::new(neg_exp));
                        return Ok(Expr::Mul(num.clone(), Box::new(integrate_raw(&shifted, var)?)));
                    }
            }
            // Rational function P(x)/Q(x): polynomial division + partial fractions
            if let Some(pf) = try_integrate_rational(num, den, var) {
                return Ok(pf);
            }
            // Quotient u-substitution: k * u'(x) / u(x) -> k * ln|u(x)|
            if let Some(ratio) = constant_ratio_over_deriv(num, den, var) {
                return Ok(Expr::Mul(
                    Box::new(Expr::Num(ratio)),
                    Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(den.clone())))),
                ));
            }
            // Special functions: ∫ sin(a*x)/x dx = Si(a*x), ∫ exp(a*x)/x dx = Ei(a*x)
            if matches!(den.as_ref(), Expr::Var(v) if v == var)
                && let Expr::Call(fn_name, arg) = num.as_ref()
                    && let Some((a, b)) = as_linear_in(arg, var)
                        && b.abs() < 1e-12 && a.abs() > 1e-12 {
                            if fn_name == "sin" {
                                return Ok(Expr::Call("Si".into(), arg.clone()));
                            }
                            if fn_name == "exp" {
                                return Ok(Expr::Call("Ei".into(), arg.clone()));
                            }
                        }
            Err("Bu bölümün kapalı form sembolik integrali desteklenmiyor".into())
        }
        Expr::Pow(base, exp) => {
            // sin^2(a*x + b) and cos^2(a*x + b)
            if matches!(exp.as_ref(), Expr::Num(v) if (*v - 2.0).abs() < 1e-12)
                && let Expr::Call(fn_name, arg) = base.as_ref()
                    && let Some((a, _)) = as_linear_in(arg, var)
                        && a.abs() > 1e-12 && (fn_name == "sin" || fn_name == "cos") {
                            let two_arg = Expr::Mul(Box::new(Expr::Num(2.0)), arg.clone());
                            let sin_2arg = Expr::Div(
                                Box::new(Expr::Call("sin".into(), Box::new(two_arg))),
                                Box::new(Expr::Num(4.0 * a)),
                            );
                            let half_x = Expr::Div(
                                Box::new(Expr::Var(var.into())),
                                Box::new(Expr::Num(2.0)),
                            );
                            return Ok(if fn_name == "sin" {
                                Expr::Sub(Box::new(half_x), Box::new(sin_2arg))
                            } else {
                                Expr::Add(Box::new(half_x), Box::new(sin_2arg))
                            });
                        }
            // (a*x + b)^n where n is constant
            if !contains_var_calc(exp, var)
                && let Some((a, _b)) = as_linear_in(base, var)
                    && a.abs() > 1e-12 {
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
            // c^(a*x + b)
            if !contains_var_calc(base, var)
                && let Some((a, _b)) = as_linear_in(exp, var)
                    && a.abs() > 1e-12 {
                        let ln_base = if matches!(base.as_ref(), Expr::Var(s) if s == "e") {
                            Expr::Num(1.0)
                        } else {
                            Expr::Call("ln".into(), base.clone())
                        };
                        let denom = simplify(&Expr::Mul(Box::new(Expr::Num(a)), Box::new(ln_base)));
                        return Ok(Expr::Div(Box::new(expr.clone()), Box::new(denom)));
                    }
            Err("Bu kuvvet ifadesinin kapalı form sembolik integrali desteklenmiyor".into())
        }
        Expr::Call(name, arg) => {
            // Gaussian integral: ∫ exp(-a*x^2) dx = sqrt(pi)/(2*sqrt(a)) * erf(sqrt(a)*x)
            if name == "exp"
                && let Some(a) = match_neg_ax2(arg, var)
                    && a > 0.0 {
                        let sqrt_a = a.sqrt();
                        let inner = if (sqrt_a - 1.0).abs() < 1e-12 {
                            Expr::Var(var.into())
                        } else {
                            Expr::Mul(Box::new(Expr::Num(sqrt_a)), Box::new(Expr::Var(var.into())))
                        };
                        let erf_call = Expr::Call("erf".into(), Box::new(inner));
                        let coeff = Expr::Div(
                            Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
                            Box::new(Expr::Num(2.0 * sqrt_a)),
                        );
                        return Ok(Expr::Mul(Box::new(coeff), Box::new(erf_call)));
                    }
            // Linear substitution u = a*x + b
            if let Some((a, _b)) = as_linear_in(arg, var)
                && a.abs() > 1e-12 {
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
            Err(format!("`{}` ifadesinin sembolik integrali bulunamadı", expr_to_latex(expr)))
        }
        _ => Err("Bu ifadenin sembolik integrali desteklenmiyor".into()),
    }
}

/// Evaluate a definite integral `∫_a^b f(var) d(var)`: tries Fundamental Theorem of Calculus
/// using `symbolic_integrate`, and falls back to adaptive 15-point Gauss-Kronrod (G7-K15) quadrature.
pub fn definite_integrate(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, Option<Expr>), String> {
    let (val, _err, anti) = definite_integrate_with_error(expr, var, lower, upper, base_vars)?;
    Ok((val, anti))
}

/// Evaluate a definite integral with an estimated absolute error bound `(value, abs_error, antiderivative)`.
pub fn definite_integrate_with_error(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64, Option<Expr>), String> {
    if (upper - lower).abs() < 1e-15 {
        return Ok((0.0, 0.0, None));
    }
    if let Ok(anti) = symbolic_integrate(expr, var) {
        let mut env_hi = base_vars.clone();
        env_hi.insert(var.to_string(), upper);
        let mut env_lo = base_vars.clone();
        env_lo.insert(var.to_string(), lower);
        if let (Ok(hi), Ok(lo)) = (eval(&anti, &env_hi), eval(&anti, &env_lo))
            && hi.is_finite() && lo.is_finite() {
                return Ok((hi - lo, 0.0, Some(anti)));
            }
    }
    let (val, err) = adaptive_gauss_kronrod(expr, var, lower, upper, base_vars, 1e-10, 12)?;
    Ok((val, err, None))
}

/// 15-point Gauss-Kronrod (G7-K15) quadrature on `[a, b]`.
fn gk15_panel(
    expr: &Expr,
    var: &str,
    a: f64,
    b: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64), String> {
    // Abscissae on [-1, 1] (non-negative half; symmetric)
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
    // K15 weights for XGK[0..8]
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
    // G7 weights (only odd indices 0, 2, 4, 6 correspond to Gauss-7 nodes)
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

// ============================================================================
// Integration Helpers: IBP, u-substitution, Partial Fractions
// ============================================================================

fn extract_poly_power(expr: &Expr, var: &str) -> Option<(u32, f64)> {
    match expr {
        Expr::Var(v) if v == var => Some((1, 1.0)),
        Expr::Pow(b, e) if matches!(b.as_ref(), Expr::Var(v) if v == var) => {
            let ev = eval(e, &HashMap::new()).ok()?;
            if ev >= 1.0 && (ev - ev.round()).abs() < 1e-12 && ev <= 8.0 {
                Some((ev.round() as u32, 1.0))
            } else {
                None
            }
        }
        Expr::Mul(c, inner) if !contains_var_calc(c, var) => {
            let cv = eval(c, &HashMap::new()).ok()?;
            let (n, k) = extract_poly_power(inner, var)?;
            Some((n, cv * k))
        }
        _ => None,
    }
}

fn try_integrate_by_parts(poly_side: &Expr, fn_side: &Expr, var: &str) -> Option<Expr> {
    // Case 1: e^{ax} * sin(bx) or e^{ax} * cos(bx)
    if let (Expr::Call(n1, a1), Expr::Call(n2, a2)) = (poly_side, fn_side)
        && n1 == "exp" && (n2 == "sin" || n2 == "cos")
            && let (Some((a, _)), Some((b, _))) = (as_linear_in(a1, var), as_linear_in(a2, var)) {
                let denom = a * a + b * b;
                if denom > 1e-12 {
                    let inner = if n2 == "sin" {
                        Expr::Sub(
                            Box::new(Expr::Mul(Box::new(Expr::Num(a)), Box::new(fn_side.clone()))),
                            Box::new(Expr::Mul(
                                Box::new(Expr::Num(b)),
                                Box::new(Expr::Call("cos".into(), a2.clone())),
                            )),
                        )
                    } else {
                        Expr::Add(
                            Box::new(Expr::Mul(Box::new(Expr::Num(a)), Box::new(fn_side.clone()))),
                            Box::new(Expr::Mul(
                                Box::new(Expr::Num(b)),
                                Box::new(Expr::Call("sin".into(), a2.clone())),
                            )),
                        )
                    };
                    return Some(Expr::Div(
                        Box::new(Expr::Mul(Box::new(poly_side.clone()), Box::new(inner))),
                        Box::new(Expr::Num(denom)),
                    ));
                }
            }

    // Case 2: k * x^n * f(ax+b) where f in {exp, sin, cos, ln}
    let (n, coeff) = extract_poly_power(poly_side, var)?;
    if let Expr::Call(name, arg) = fn_side {
        let (a, _) = as_linear_in(arg, var)?;
        if a.abs() < 1e-12 {
            return None;
        }
        if name == "ln" && matches!(arg.as_ref(), Expr::Var(v) if v == var) {
            // ∫ x^n ln(x) dx = x^(n+1)/(n+1) * (ln(x) - 1/(n+1))
            let np1 = (n + 1) as f64;
            let x_np1 = Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(np1)));
            let term = Expr::Mul(
                Box::new(Expr::Div(Box::new(x_np1), Box::new(Expr::Num(np1)))),
                Box::new(Expr::Sub(
                    Box::new(fn_side.clone()),
                    Box::new(Expr::Div(Box::new(Expr::Num(1.0)), Box::new(Expr::Num(np1)))),
                )),
            );
            return Some(if coeff == 1.0 {
                term
            } else {
                Expr::Mul(Box::new(Expr::Num(coeff)), Box::new(term))
            });
        }
        if matches!(name.as_str(), "exp" | "sin" | "cos") {
            let u = Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(n as f64)));
            let v = integrate_raw(fn_side, var).ok()?;
            let uv = Expr::Mul(Box::new(u), Box::new(v.clone()));
            let du = if n == 1 {
                Expr::Num(1.0)
            } else {
                Expr::Mul(
                    Box::new(Expr::Num(n as f64)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Var(var.into())),
                        Box::new(Expr::Num((n - 1) as f64)),
                    )),
                )
            };
            let rest = integrate_raw(&simplify(&Expr::Mul(Box::new(du), Box::new(v))), var).ok()?;
            let res = Expr::Sub(Box::new(uv), Box::new(rest));
            return Some(if coeff == 1.0 {
                res
            } else {
                Expr::Mul(Box::new(Expr::Num(coeff)), Box::new(res))
            });
        }
    }
    None
}

fn try_u_substitution(factor_du: &Expr, factor_f: &Expr, var: &str) -> Option<Expr> {
    // Try u = inner of Call or Pow base in factor_f
    let candidate_u = match factor_f {
        Expr::Call(_, arg) => arg.as_ref().clone(),
        Expr::Pow(base, exp) if !contains_var_calc(exp, var) => base.as_ref().clone(),
        _ => return None,
    };
    if !contains_var_calc(&candidate_u, var) {
        return None;
    }
    let ratio = constant_ratio_over_deriv(factor_du, &candidate_u, var)?;
    // Replace u with a dummy variable, integrate w.r.t. dummy, then substitute u back
    let dummy = "__u_sub";
    let f_of_u = match factor_f {
        Expr::Call(name, _) => Expr::Call(name.clone(), Box::new(Expr::Var(dummy.into()))),
        Expr::Pow(_, exp) => Expr::Pow(Box::new(Expr::Var(dummy.into())), exp.clone()),
        _ => return None,
    };
    let anti_u = integrate_raw(&f_of_u, dummy).ok()?;
    let anti_x = substitute(&anti_u, dummy, &candidate_u);
    Some(if (ratio - 1.0).abs() < 1e-12 {
        anti_x
    } else {
        Expr::Mul(Box::new(Expr::Num(ratio)), Box::new(anti_x))
    })
}

fn constant_ratio_over_deriv(num: &Expr, u: &Expr, var: &str) -> Option<f64> {
    let du = simplify(&differentiate(u, var).ok()?);
    // Test formal proportionality, including removable zeros of the derivative.
    let q = crate::simplify_algebraic(&Expr::Div(Box::new(num.clone()), Box::new(du)));
    if contains_var_calc(&q, var) {
        return None;
    }
    eval(&q, &HashMap::new()).ok().filter(|v| v.is_finite())
}

fn match_const_plus_x2(expr: &Expr, var: &str) -> Option<f64> {
    if let Expr::Add(p1, p2) = expr {
        let is_x2 = |e: &Expr| {
            matches!(e, Expr::Pow(b, ex) if matches!(b.as_ref(), Expr::Var(v) if v == var) && matches!(ex.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12))
        };
        if is_x2(p2) && !contains_var_calc(p1, var) {
            return eval(p1, &HashMap::new()).ok();
        }
        if is_x2(p1) && !contains_var_calc(p2, var) {
            return eval(p2, &HashMap::new()).ok();
        }
    }
    None
}

fn match_const_minus_x2(expr: &Expr, var: &str) -> Option<f64> {
    if let Expr::Sub(p1, p2) = expr {
        let is_x2 = matches!(p2.as_ref(), Expr::Pow(b, ex) if matches!(b.as_ref(), Expr::Var(v) if v == var) && matches!(ex.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12));
        if is_x2 && !contains_var_calc(p1, var) {
            return eval(p1, &HashMap::new()).ok();
        }
    }
    None
}

/// Partial-fraction symbolic integration for univariate rational functions `P(x) / Q(x)`
/// when `Q(x)` splits into distinct rational roots (or a single irreducible quadratic).
fn try_integrate_rational(num: &Expr, den: &Expr, var: &str) -> Option<Expr> {
    use crate::poly::UniPoly;
    use crate::rational::Rational;

    let p = UniPoly::from_expr(num, var)?;
    let q = UniPoly::from_expr(den, var)?;
    if q.is_zero() || q.degree() == 0 {
        return None;
    }
    let (quot, rem) = p.div_rem(&q)?;
    let mut parts: Vec<Expr> = Vec::new();
    if !quot.is_zero() {
        parts.push(integrate_raw(&quot.to_expr(var), var).ok()?);
    }
    if rem.is_zero() {
        return parts.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
    }

    // Factor Q(x) by rational roots (handles distinct linear factors)
    let lc = q.leading_coeff();
    let q_monic = q.monic()?;
    let roots = q_monic.rational_roots();
    if roots.len() == q_monic.degree() && !roots.is_empty() {
        // Simple roots: Heaviside cover-up A_i = R(r_i) / (lc * ∏_{j≠i} (r_i - r_j))
        let q_deriv = q_monic.derivative()?;
        for &r in &roots {
            let num_val = rem.eval_rational(r)?;
            let den_val = (lc * q_deriv.eval_rational(r)?)?;
            let coeff = (num_val / den_val)?;
            if coeff.is_zero() {
                continue;
            }
            let x_minus_r = if r.is_zero() {
                Expr::Var(var.into())
            } else {
                Expr::Sub(
                    Box::new(Expr::Var(var.into())),
                    Box::new(crate::poly::rational_to_expr(r)),
                )
            };
            let ln_term = Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(x_minus_r))));
            parts.push(Expr::Mul(
                Box::new(crate::poly::rational_to_expr(coeff)),
                Box::new(ln_term),
            ));
        }
        return parts.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
    }

    // Irreducible quadratic denominator: (Ax + B) / (x^2 + px + q0)
    if q_monic.degree() == 2 && roots.is_empty() {
        let q0 = q_monic.coeffs[0].to_f64();
        let p_coef = q_monic.coeffs.get(1).copied().unwrap_or_else(|| Rational::from_int(0)).to_f64();
        let lc_f = lc.to_f64();
        let a_lin = rem.coeffs.get(1).copied().unwrap_or_else(|| Rational::from_int(0)).to_f64() / lc_f;
        let b_const = rem.coeffs.first().copied().unwrap_or_else(|| Rational::from_int(0)).to_f64() / lc_f;
        // Complete the square: x^2 + p*x + q0 = (x + p/2)^2 + w^2, w^2 = q0 - p^2/4 > 0
        let w2 = q0 - 0.25 * p_coef * p_coef;
        if w2 > 1e-12 {
            let w = w2.sqrt();
            let shifted = Expr::Add(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(0.5 * p_coef)));
            let den_expr = q_monic.to_expr(var);
            // (a_lin / 2) * ln|x^2 + p x + q0| + ((b_const - a_lin*p/2) / w) * arctan((x + p/2)/w)
            let c_ln = 0.5 * a_lin;
            let c_atan = (b_const - 0.5 * a_lin * p_coef) / w;
            if c_ln.abs() > 1e-12 {
                parts.push(Expr::Mul(
                    Box::new(Expr::Num(c_ln)),
                    Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(den_expr))))),
                ));
            }
            if c_atan.abs() > 1e-12 {
                parts.push(Expr::Mul(
                    Box::new(Expr::Num(c_atan)),
                    Box::new(Expr::Call(
                        "arctan".into(),
                        Box::new(Expr::Div(Box::new(shifted), Box::new(Expr::Num(w)))),
                    )),
                ));
            }
            return parts.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
        }
    }

    // Fallback to general partial_fractions (handles repeated roots and mixed factors)
    let div_expr = Expr::Div(Box::new(num.clone()), Box::new(den.clone()));
    if let Some(pf) = crate::poly::partial_fractions(&div_expr, var)
        && pf != div_expr
            && let Ok(integrated) = integrate_raw(&pf, var) {
                return Some(integrated);
            }

    // Hermite reduction for repeated irreducible factors (e.g. 1 / (x^2 + 1)^2)
    if let Some((alg_part, rem_num, rem_den)) = hermite_reduce(&rem, &q) {
        let mut total = parts;
        if let Some((an, ad)) = alg_part {
            total.push(Expr::Div(Box::new(an.to_expr(var)), Box::new(ad.to_expr(var))));
        }
        if !rem_num.is_zero() {
            {
                let rem_int = try_integrate_rational(&rem_num.to_expr(var), &rem_den.to_expr(var), var)?;
                total.push(rem_int);
            }
        }
        return total.into_iter().reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
    }

    None
}

type HermiteReduction = (
    Option<(crate::poly::UniPoly, crate::poly::UniPoly)>,
    crate::poly::UniPoly,
    crate::poly::UniPoly,
);

/// Hermite reduction for `P(x) / Q(x)` (`deg(P) < deg(Q)`):
/// extracts the rational algebraic part `A / D` and leaves a square-free denominator `R_num / R_den`.
fn hermite_reduce(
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

    // Square-free decomposition of cur_den: sqfree = [(f_k, k)] where den = prod f_k^k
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

    // Reconstruct cur_den = prod (f_i^m_i)
    let has_repeated = sqfree.iter().any(|&(_, m)| m >= 2);
    if !has_repeated {
        return None;
    }

    // Hermite reduction on each (f_i, m_i) with m_i >= 2
    let mut alg_num = UniPoly::zero();
    let mut alg_den = UniPoly::constant(Rational::from_int(1));
    let mut sf_num = UniPoly::zero();
    let mut sf_den = UniPoly::constant(Rational::from_int(1));

    // Split cur_num / prod(f_i^m_i) into sum_i p_i / f_i^m_i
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
            // B * fi' + C * fi = p_i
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
            // Add term_num / term_den to alg_num / alg_den
            alg_num = alg_num.mul(&term_den)?.add(&term_num.mul(&alg_den)?)?;
            alg_den = alg_den.mul(&term_den)?;
            if let Some(g_alg) = alg_num.gcd(&alg_den)
                && g_alg.degree() > 0 {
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
