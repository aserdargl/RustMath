use std::collections::{BTreeSet, HashMap};

use crate::cas::{collect_vars, differentiate, eval, expr_to_latex, simplify, Expr};

// ============================================================================
// Variable Substitution & Multivariable Calculus
// ============================================================================

/// Substitute `var -> replacement` throughout an expression, respecting bound variables
/// in `Sum`, `Prod`, and `Integral`.
pub fn substitute(expr: &Expr, var: &str, replacement: &Expr) -> Expr {
    substitute_many(expr, &[(var, replacement)])
}

/// Replace several variables at once, so `f(x, y) = x - y` called as `f(y, x)` gives `y - x`.
/// Indices bound by sums, products and integrals stay local and are renamed when a
/// replacement mentions the same name.
pub fn substitute_many(expr: &Expr, bindings: &[(&str, &Expr)]) -> Expr {
    if bindings.is_empty() {
        return expr.clone();
    }
    match expr {
        Expr::Var(v) => bindings
            .iter()
            .find(|(name, _)| name == v)
            .map_or_else(|| expr.clone(), |(_, replacement)| (*replacement).clone()),
        Expr::Sum { var, start, end, body } | Expr::Prod { var, start, end, body } => {
            let (var, body) = substitute_bound(var, body, bindings);
            let start = Box::new(substitute_many(start, bindings));
            let end = Box::new(substitute_many(end, bindings));
            let body = Box::new(body);
            if matches!(expr, Expr::Sum { .. }) {
                Expr::Sum { var, start, end, body }
            } else {
                Expr::Prod { var, start, end, body }
            }
        }
        Expr::Integral { var, lower, upper, body } => {
            let (var, body) = substitute_bound(var, body, bindings);
            Expr::Integral {
                var,
                lower: Box::new(substitute_many(lower, bindings)),
                upper: Box::new(substitute_many(upper, bindings)),
                body: Box::new(body),
            }
        }
        _ => expr.map_children(&mut |child| substitute_many(child, bindings)),
    }
}

fn substitute_bound(var: &str, body: &Expr, bindings: &[(&str, &Expr)]) -> (String, Expr) {
    let mut free = BTreeSet::new();
    collect_vars(body, &mut free);
    let outer: Vec<_> = bindings
        .iter()
        .copied()
        .filter(|(name, _)| *name != var && free.contains(*name))
        .collect();
    let mut incoming = BTreeSet::new();
    for (_, replacement) in &outer {
        collect_vars(replacement, &mut incoming);
    }
    if !incoming.contains(var) {
        return (var.to_string(), substitute_many(body, &outer));
    }
    let (fresh, body) = rename_bound(var, body, &incoming);
    (fresh, substitute_many(&body, &outer))
}

/// Rename a bound index to a name used neither in `body` nor in `taken`.
pub(crate) fn rename_bound(var: &str, body: &Expr, taken: &BTreeSet<String>) -> (String, Expr) {
    let mut used = BTreeSet::new();
    collect_vars(body, &mut used);
    let fresh = (1..)
        .map(|n| format!("{var}_{n}"))
        .find(|name| !used.contains(name) && !taken.contains(name))
        .expect("an unused index name always exists");
    let renamed = substitute_many(body, &[(var, &Expr::Var(fresh.clone()))]);
    (fresh, renamed)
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

pub(crate) fn exact_expr(value: crate::BigRational) -> Expr {
    if let Some(r) = value.to_rational() && r.num != i128::MIN {
        return crate::poly::rational_to_expr(r);
    }
    let mut result = Expr::ExactInt(value.num.abs().to_string());
    if !value.is_integer() {
        result = Expr::Div(Box::new(result), Box::new(Expr::ExactInt(value.den.to_string())));
    }
    if value.num.is_negative() { Expr::Neg(Box::new(result)) } else { result }
}

mod jets;
mod piecewise_integral;
mod removable;

/// Invert (exp(x)-1)/x as a formal power series with constant term 1.
/// This extends the function only for the local series calculation.
fn bernoulli_series(e: &Expr, var: &str, order: usize) -> Option<Expr> {
    use crate::{BigInt, BigRational};
    let Expr::Div(u, v) = e else { return None };
    let Expr::Sub(exp, c) = &**v else { return None };
    if !matches!(&**u,Expr::Var(x) if x==var)
        || **c != Expr::Num(1.)
        || !(matches!(&**exp,Expr::Call(f,a) if f=="exp" && a==u)
            || matches!(&**exp,Expr::Pow(b,a) if matches!(&**b,Expr::Var(v) if v=="e") && a==u))
    {
        return None;
    }
    let mut fact = BigInt::one();
    let mut q = vec![BigRational::from_int(BigInt::one())];
    let mut d = Vec::new();
    let mut out = Expr::Num(1.);
    for n in 1..=order {
        fact = fact * BigInt::from_u128(n as u128 + 1);
        d.push(BigRational::new(BigInt::one(), fact.clone())?);
        let mut coeff = BigRational::from_int(BigInt::zero());
        for (a, b) in d.iter().zip(q.iter().rev()) {
            coeff = coeff - a.clone() * b.clone();
        }
        q.push(coeff.clone());
        if !coeff.is_zero() {
            let power = if n == 1 {
                *u.clone()
            } else {
                Expr::Pow(u.clone(), Box::new(Expr::Num(n as f64)))
            };
            let term = Expr::Mul(Box::new(exact_expr(coeff)), Box::new(power));
            out = Expr::Add(Box::new(out), Box::new(term));
        }
    }
    Some(out)
}

/// Compute the Taylor series polynomial of `expr` around `var = center` up to `order`.
pub fn taylor_series(expr: &Expr, var: &str, center: f64, order: usize) -> Result<Expr, String> {
    let mut cur = match expr {
        Expr::Equation(_, rhs) => rhs.as_ref().clone(),
        other => other.clone(),
    };
    if center == 0.
        && let Some(poly) = bernoulli_series(&cur, var, order)
    {
        return Ok(poly);
    }
    if let Some(poly) = removable::quotient(&cur, var, center, order) {
        return Ok(poly);
    }
    let mut env = HashMap::new();
    env.insert(var.to_string(), center);

    let mut terms: Vec<Expr> = Vec::new();
    use crate::{BigInt, BigRational};
    let mut fact = BigInt::one();
    let exact_env = BigRational::from_f64_exact(center)
        .map(|v| HashMap::from([(var.to_owned(), v)]));
    // Rational coefficients come from series arithmetic, without repeated differentiation.
    let jet = jets::coefficients(&cur, var, center, order);

    for k in 0..=order {
        if k > 0 {
            fact = fact * BigInt::from_u128(k as u128);
        }
        let divisor = BigRational::from_int(fact.clone());
        let coeff = if let Some(jet) = &jet {
            exact_expr(jet[k].clone())
        } else if let Some(value) = exact_env.as_ref()
            .and_then(|vars| crate::eval_exact_big_rational(&cur, vars))
        {
            exact_expr((value / divisor).expect("factorial is positive"))
        } else {
            // Check the domain but keep irrational values symbolic.
            eval(&cur, &env)
                .map_err(|e| format!("Taylor serisi {}. mertebede değerlendirilemedi: {}", k, e))?;
            let value = substitute(&cur, var, &Expr::Num(center));
            simplify(&Expr::Div(Box::new(value), Box::new(exact_expr(divisor))))
        };
        if coeff != Expr::Num(0.0) {
            let term = if k == 0 {
                coeff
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
                if coeff == Expr::Num(1.0) {
                    pow
                } else if matches!(&coeff, Expr::Neg(n) if **n == Expr::Num(1.0)) {
                    Expr::Neg(Box::new(pow))
                } else {
                    Expr::Mul(Box::new(coeff), Box::new(pow))
                }
            };
            terms.push(term);
        }
        if k < order && jet.is_none() {
            cur = differentiate(&cur, var)?;
        }
    }

    if terms.is_empty() {
        return Ok(Expr::Num(0.0));
    }
    if jet.is_some() && center == 0.0 {
        // Already collected, one term per power; written from the highest power down.
        return Ok(terms
            .into_iter()
            .rev()
            .reduce(|sum, term| match term {
                Expr::Neg(t) => Expr::Sub(Box::new(sum), t),
                Expr::Mul(c, p) => match *c {
                    Expr::Neg(c) => Expr::Sub(Box::new(sum), Box::new(Expr::Mul(c, p))),
                    c => Expr::Add(Box::new(sum), Box::new(Expr::Mul(Box::new(c), p))),
                },
                term => Expr::Add(Box::new(sum), Box::new(term)),
            })
            .unwrap_or(Expr::Num(0.0)));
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
    Symbolic(Expr),
    PosInfinity,
    NegInfinity,
    Undefined(String),
}

impl LimitResult {
    pub fn to_latex(&self) -> String {
        match self {
            LimitResult::Finite(v) => v.to_string(),
            LimitResult::Symbolic(e) => expr_to_latex(e),
            LimitResult::PosInfinity => "\\infty".into(),
            LimitResult::NegInfinity => "-\\infty".into(),
            LimitResult::Undefined(msg) => format!("\\text{{{}}}", msg),
        }
    }
}

// For (1 + u)^v, log(1+u)/u -> 1 by L'Hôpital as u -> 0.
// For rational u and polynomial v the leading terms give lim u*v exactly.
fn exponential_limit(target: &Expr, var: &str) -> Option<LimitResult> {
    use crate::poly::{UniPoly, rational_to_expr};
    let Expr::Pow(base, exponent) = target else { return None };
    let (fraction, sign) = match base.as_ref() {
        Expr::Add(one, other) if **one == Expr::Num(1.0) => (other, 1),
        Expr::Add(other, one) if **one == Expr::Num(1.0) => (other, 1),
        Expr::Sub(one, other) if **one == Expr::Num(1.0) => (other, -1),
        _ => return None,
    };
    let Expr::Div(n, d) = fraction.as_ref() else { return None };
    if d == exponent
        && matches!(&**d,Expr::Var(v) if v==var)
        && matches!(&**n,Expr::Var(v) if v!=var)
    {
        let power = if sign > 0 {
            n.clone()
        } else {
            Box::new(Expr::Neg(n.clone()))
        };
        return Some(LimitResult::Symbolic(Expr::Pow(
            Box::new(Expr::Var("e".into())),
            power,
        )));
    }
    let n = UniPoly::from_expr(n, var)?;
    let d = UniPoly::from_expr(d, var)?;
    let v = UniPoly::from_expr(exponent, var)?;
    if n.degree() >= d.degree() || n.degree() + v.degree() != d.degree() {
        return None;
    }
    let ratio = ((n.leading_coeff() * v.leading_coeff())? / d.leading_coeff())?;
    let power = (ratio * crate::Rational::from_int(sign))?;
    if power.is_zero() { return Some(LimitResult::Finite(1.0)); }
    let e = Expr::Var("e".into());
    Some(LimitResult::Symbolic(if power == crate::Rational::from_int(1) {
        e
    } else {
        Expr::Pow(Box::new(e), Box::new(rational_to_expr(power)))
    }))
}

/// Compute `lim_{var -> point} expr` using direct substitution, indeterminate form
/// transformations (`0·∞`, `∞-∞`, `1^∞`, `0^0`, `∞^0`), L'Hôpital's rule (up to 6 iterations),
/// Taylor series dominant-term analysis, and one/two-sided numerical verification.
pub fn symbolic_limit(expr: &Expr, var: &str, point: LimitPoint) -> LimitResult {
    match symbolic_limit_exact(expr, var, point) {
        // Keep the established API: rational values, and every numeric value at a finite
        // point, are `Finite`; closed forms at ±∞ (`e^{2}`) stay `Symbolic` as before.
        LimitResult::Symbolic(e) => {
            let rational = crate::eval_exact_big_rational(&e, &HashMap::new()).is_some();
            let finite_point = !matches!(point, LimitPoint::PosInfinity | LimitPoint::NegInfinity);
            match eval(&e, &HashMap::new()) {
                Ok(v) if v.is_finite() && (rational || finite_point) => LimitResult::Finite(v),
                _ => LimitResult::Symbolic(e),
            }
        }
        other => other,
    }
}

/// Like [`symbolic_limit`], but finite results stay exact expressions when the structural
/// method finds them (`e`, `\frac{1}{2}`, `\frac{\pi}{2}`, `e^{a}`).
pub fn symbolic_limit_exact(expr: &Expr, var: &str, point: LimitPoint) -> LimitResult {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs.as_ref(),
        other => other,
    };
    if !limits::within_budget(target) {
        return LimitResult::Undefined("İşlem sınırında limit hakkında karar verilemedi".into());
    }
    if let Some(value) = growth::structural(target, var, point) {
        return value;
    }
    if matches!(point, LimitPoint::PosInfinity | LimitPoint::NegInfinity)
        && let Some(value) = exponential_limit(target, var)
    {
        return value;
    }
    if point == LimitPoint::PosInfinity
        && let Some(result) = growth::positive_infinity(target, var)
    {
        return result;
    }
    let mut names = BTreeSet::new();
    collect_vars(target, &mut names);
    let parameters = names
        .iter()
        .any(|v| v != var && !matches!(v.as_str(), "pi" | "e" | "π"));
    if matches!(
        point,
        LimitPoint::Finite(0.) | LimitPoint::Left(0.) | LimitPoint::Right(0.)
    ) && let Expr::Div(top, bottom) = target
        && let Expr::Sub(power, one) = &**top
        && let Expr::Pow(base, p) = &**power
        && p == bottom
        && matches!(&**p,Expr::Var(v) if v==var)
        && matches!(&**base,Expr::Var(v) if v!=var && v!="e")
    {
        let log = Expr::Call("ln".into(), base.clone());
        if **one == Expr::Num(1.) {
            return LimitResult::Symbolic(log);
        }
        if let Expr::Pow(b, q) = &**one
            && q == p
            && matches!(&**b,Expr::Var(v) if v!=var)
        {
            return LimitResult::Symbolic(Expr::Sub(
                Box::new(log),
                Box::new(Expr::Call("ln".into(), b.clone())),
            ));
        }
    }
    if let Some(result) = limits::exact_limit(target, var, point)
        && (!parameters || !matches!(result, LimitResult::Undefined(_)))
    {
        return result;
    }
    if parameters || limits::has_jump(target) {
        return LimitResult::Undefined("Limit hakkında karar verilemedi".into());
    }
    let result = numeric_limit(expr, var, point);
    if limits::contradicts_precise_samples(target, var, point, &result) {
        return LimitResult::Undefined("Limit sayısal olarak güvenilir biçimde hesaplanamadı".into());
    }
    result
}

fn numeric_limit(expr: &Expr, var: &str, point: LimitPoint) -> LimitResult {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };

    match point {
        LimitPoint::Finite(a) => eval_finite_limit(target, var, a, 0),
        LimitPoint::Left(a) => eval_onesided_limit(target, var, a, -1.0),
        LimitPoint::Right(a) => eval_onesided_limit(target, var, a, 1.0),
        LimitPoint::PosInfinity | LimitPoint::NegInfinity => {
            // Rational limits at infinity follow from the leading terms. Sampling
            // 1/x near zero would otherwise return a small nonzero approximation.
            if let Expr::Div(num, den) = target
                && let Some(p) = crate::poly::UniPoly::from_expr(num, var)
                && let Some(q) = crate::poly::UniPoly::from_expr(den, var)
            {
                if q.is_zero() {
                    return LimitResult::Undefined("Sıfır payda".into());
                }
                if p.is_zero() || p.degree() < q.degree() {
                    return LimitResult::Finite(0.0);
                }
                let ratio = p.leading_coeff().to_f64() / q.leading_coeff().to_f64();
                if p.degree() == q.degree() {
                    return LimitResult::Finite(ratio);
                }
                let odd = (p.degree() - q.degree()) % 2 == 1;
                let negative = (ratio < 0.0) ^ (point == LimitPoint::NegInfinity && odd);
                return if negative { LimitResult::NegInfinity } else { LimitResult::PosInfinity };
            }
            let sign = if point == LimitPoint::PosInfinity { 1.0 } else { -1.0 };
            let at = |x: f64| eval(target, &HashMap::from([(var.to_string(), x)])).ok();
            let sampled = sampled_limit_at_infinity(target, var, sign);
            // Points between the samples expose oscillation such as `x*sin(x)`.
            let between = (1..=6).filter_map(|k| at(sign * (1e7 + 1.7 * k as f64)));
            settled_limit(sampled, |scale| at(sign * scale), at(sign * 1e3), between)
        }
    }
}

fn sampled_limit_at_infinity(target: &Expr, var: &str, sign: f64) -> LimitResult {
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
    LimitResult::Undefined("Limit hakkında karar verilemedi".into())
}

/// Limit from values at `10^(2^k)` for growing `k`. Each step doubles a logarithm, so slow
/// functions still separate clearly: `ln` grows in ever larger steps, `1/ln` halves.
fn slow_limit(at: impl Fn(f64) -> Option<f64>) -> Option<LimitResult> {
    let values: Vec<f64> = (0..8)
        .map(|k| at(10f64.powi(1 << k)))
        .take_while(|v| v.is_some_and(f64::is_finite))
        .flatten()
        .collect();
    let tail = &values[values.len().saturating_sub(6)..];
    if tail.len() < 5 {
        return None;
    }
    let steps: Vec<f64> = tail.windows(2).map(|w| w[1] - w[0]).collect();
    let last = *tail.last()?;
    if steps[steps.len() - 2..].iter().all(|d| *d == 0.0) {
        return Some(LimitResult::Finite(last));
    }
    if steps.iter().any(|d| d.signum() != steps[0].signum() || *d == 0.0) {
        return None;
    }
    let ratios: Vec<f64> = steps.windows(2).map(|w| w[1] / w[0]).collect();
    if ratios.iter().all(|r| *r >= 0.95) && steps[0].abs() > 1e-6 {
        return Some(if steps[0] > 0.0 { LimitResult::PosInfinity } else { LimitResult::NegInfinity });
    }
    if ratios.iter().any(|r| *r > 0.8) {
        return None;
    }
    // The remaining steps form a geometric series.
    let estimate = |k: usize| tail[k + 2] + steps[k + 1] * ratios[k] / (1.0 - ratios[k]);
    let (now, before) = (estimate(ratios.len() - 1), estimate(ratios.len() - 2));
    ((now - before).abs() < 1e-6 * (1.0 + now.abs()))
        .then_some(LimitResult::Finite(if now.abs() < 1e-9 { 0.0 } else { now }))
}

/// Check a sampled limit against the slow-growth test and against values between the samples.
fn settled_limit(
    sampled: LimitResult,
    at: impl Fn(f64) -> Option<f64>,
    far: Option<f64>,
    between: impl Iterator<Item = f64>,
) -> LimitResult {
    let slow = slow_limit(&at);
    let result = match (&sampled, slow) {
        (LimitResult::Undefined(_), Some(found)) => found,
        // Far samples can lose all digits to cancellation, so they only sharpen a value.
        (LimitResult::Finite(v), Some(LimitResult::Finite(exact)))
            if (exact - v).abs() < 1e-6 * v.abs()
                || (exact == 0.0 && far.is_some_and(|f| v.abs() < 0.01 * f.abs())) =>
        {
            LimitResult::Finite(exact)
        }
        // `sin(x)/x` keeps shrinking although its steps change sign.
        (LimitResult::Finite(v), None)
            if *v != 0.0 && v.abs() < 1e-6
                && [1e16, 1e32].iter().all(|scale| at(*scale).is_some_and(|y| y.abs() < 1e-3 * v.abs())) =>
        {
            LimitResult::Finite(0.0)
        }
        _ => sampled,
    };
    for y in between {
        let agrees = match result {
            LimitResult::Finite(v) => (y - v).abs() < 0.1 * (1.0 + v.abs()),
            LimitResult::PosInfinity => y > 0.0,
            LimitResult::NegInfinity => y < 0.0,
            LimitResult::Undefined(_) | LimitResult::Symbolic(_) => true,
        };
        if !agrees {
            return LimitResult::Undefined("Limit hakkında karar verilemedi".into());
        }
    }
    result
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
            if (j-i)%2 == 1 { return LimitResult::Undefined("İki taraflı limit hakkında karar verilemedi".into()); }
            return if coefficient > 0.0 { LimitResult::PosInfinity } else { LimitResult::NegInfinity };
        }
        let mut cur_n = num.as_ref().clone();
        let mut cur_d = den.as_ref().clone();
        for _ in 0..6 {
            if !limits::within_budget(&cur_n) || !limits::within_budget(&cur_d) {
                break;
            }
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
            return LimitResult::Undefined("İki taraflı limit hakkında karar verilemedi".into());
        }
    LimitResult::Undefined("Limit hakkında karar verilemedi".into())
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
    let sampled = sampled_onesided_limit(target, var, a, dir);
    // Move the point to zero: distances such as 1e-128 vanish next to any other number.
    let shifted = if a == 0.0 {
        target.clone()
    } else {
        simplify(&substitute(target, var, &Expr::Add(
            Box::new(Expr::Num(a)), Box::new(Expr::Var(var.to_string())),
        )))
    };
    let at = |distance: f64| eval(&shifted, &HashMap::from([(var.to_string(), dir * distance)])).ok();
    if a != 0.0 {
        return match (&sampled, slow_limit(|scale| at(1.0 / scale))) {
            (LimitResult::Undefined(_), Some(found @ (LimitResult::PosInfinity | LimitResult::NegInfinity))) => found,
            _ => sampled,
        };
    }
    settled_limit(sampled, |scale| at(1.0 / scale), at(1e-3), std::iter::empty())
}

fn sampled_onesided_limit(target: &Expr, var: &str, a: f64, dir: f64) -> LimitResult {
    let mut env = HashMap::new();
    let mut vals = Vec::new();
    for &h in &[1e-3, 1e-5, 1e-7, 1e-9] {
        env.insert(var.to_string(), a + dir * h);
        if let Ok(v) = eval(target, &env) {
            vals.push(v);
        }
    }
    // Settled far out but different closer in: rounding has cancelled every digit
    // (`(1 - cos t^5)/t^10` reads 0), so the samples prove nothing.
    if let [a, b, c, d] = vals[..]
        && (a - b).abs() < 1e-3 * a.abs()
        && (c - d).abs() < 1e-3 * (1.0 + d.abs())
        && (b - c).abs() > 1e-2 * b.abs()
        && b.abs() > 1e-6
    {
        return LimitResult::Undefined("Limit sayısal olarak güvenilir biçimde hesaplanamadı".into());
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
    LimitResult::Undefined("Limit hakkında karar verilemedi".into())
}

fn taylor_fraction_limit(num: &Expr, den: &Expr, var: &str, a: f64) -> Option<f64> {
    let mut env = HashMap::new();
    env.insert(var.to_string(), a);
    let mut cn = num.clone();
    let mut cd = den.clone();
    for _ in 0..8 {
        if !limits::within_budget(&cn) || !limits::within_budget(&cd) {
            return None;
        }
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
    collect_vars(expr, &mut set);
    set.contains(var)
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

/// Compute a symbolic antiderivative `∫ expr d(var)` (omitting `+ C`).
/// Existing table rules retain their usual domain conventions. The Risch
/// fallback redirects conditional answers to `--to risch` instead of
/// discarding their specialization conditions.
/// Uses a staged integrator (table, trig/hyperbolic, rational, u-substitution, radicals, IBP)
/// with a mandatory numerical differentiation self-check before returning.
pub fn symbolic_integrate(expr: &Expr, var: &str) -> Result<Expr, String> {
    if crate::units::has_units(expr) {
        let (plain, pairs) = crate::units::units_as_parameters(expr);
        return symbolic_integrate(&plain, var).map(|found| crate::units::swap_symbols(&found, &pairs, false));
    }
    let target = if let Expr::Equation(_, rhs) = expr { rhs } else { expr };
    let conditional = |result: &crate::RischResult| {
        format!("Parametre koşulları için --to risch kullanın. {}", result.conditions.join(", "))
    };
    // Composite parameter powers can send recursive IBP into a large
    // search before the new exceptional exponent is even considered.
    let early = crate::risch::composite_power(target, var)
        .then(|| crate::risch_integrate_with_conditions(target, var));
    if let Some(result) = &early && !result.conditions.is_empty() {
        return Err(conditional(result));
    }
    let by_curve = || big_stack(|| crate::risch::curve::integrate(target, var).ok_or_else(String::new));
    let heavy = crate::risch::curve::heavy(target);
    if heavy && let Ok(anti) = by_curve() {
        return Ok(anti);
    }
    symbolic_integrate_plain(expr, var).or_else(|original| {
        if let Some(anti) = piecewise_integral::integrate(target, var) {
            return Ok(anti);
        }
        if !heavy && let Ok(anti) = by_curve() {
            return Ok(anti);
        }
        let result = early.unwrap_or_else(|| crate::risch_integrate_with_conditions(target, var));
        if !result.conditions.is_empty() {
            return Err(conditional(&result));
        }
        match result.outcome {
            crate::RischOutcome::Elementary(anti) => Ok(anti),
            crate::RischOutcome::NonElementary { proof } =>
                Err(format!("Temel kapalı form yok. {proof}")),
            crate::RischOutcome::Undecided { .. } => Err(original),
        }
    })
}

pub(crate) use piecewise_integral::formula_pieces;

/// A sum of fractions as one fraction.
pub(crate) fn single_fraction(e: &Expr) -> Option<Expr> {
    let (n, d) = integration_radical::combine_rational(e)?;
    Some(Expr::Div(Box::new(n), Box::new(d)))
}

fn symbolic_integrate_plain(expr: &Expr, var: &str) -> Result<Expr, String> {
    on_big_stack(expr, var, integration::symbolic_integrate_impl)
}

/// Display additive Risch domain guards as restrictions. Keep the
/// guarded expression intact for evaluation, substitution and documents.
pub fn primitive_latex(anti: &Expr) -> String {
    let mut body = anti;
    let mut restrictions = Vec::new();
    while let Expr::Add(a, b) = body {
        let Expr::Div(z, d) = &**b else {
            break;
        };
        if **z != Expr::Num(0.) {
            break;
        }
        restrictions.push(format!(r"{}\ne 0", expr_to_latex(d)));
        body = a;
    }
    let value = expr_to_latex(&crate::tidy::tidy(body));
    if restrictions.is_empty() {
        format!("{value} + C")
    } else {
        format!(r"{value} + C,\quad {}", restrictions.join(", "))
    }
}

fn on_big_stack<T: Send>(expr: &Expr, var: &str, f: fn(&Expr, &str) -> Result<T, String>) -> Result<T, String> {
    big_stack(|| f(expr, var))
}

thread_local! {
    static BIG: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether deep recursion may run in place; the browser build has no threads.
pub(crate) fn on_big_stack_now() -> bool {
    cfg!(target_arch = "wasm32") || BIG.with(|b| b.get())
}

/// Run a deeply recursive solver on a thread with a large stack (the Windows main thread has
/// only 1 MiB); nested calls already on such a thread run in place.
pub(crate) fn big_stack<T: Send>(f: impl FnOnce() -> Result<T, String> + Send) -> Result<T, String> {
    if on_big_stack_now() {
        return f();
    }
    let limit = crate::limits::current();
    std::thread::scope(|scope| {
        std::thread::Builder::new()
            .stack_size(512 << 20)
            .spawn_scoped(scope, || {
                BIG.with(|b| b.set(true));
                crate::limits::adopt(limit);
                f()
            })
            .map_err(|err| err.to_string())?
            .join()
            .map_err(crate::limits::helper_failed)?
    })
}

/// Compute a symbolic antiderivative together with a Turkish label of the primary method used.
pub(crate) fn symbolic_integrate_with_method(
    expr: &Expr,
    var: &str,
) -> Result<(Expr, &'static str), String> {
    on_big_stack(expr, var, integration::symbolic_integrate_with_method)
}

/// Evaluate a definite integral `∫_a^b f(var) d(var)`: tries Fundamental Theorem of Calculus
/// using `symbolic_integrate`, checked against and backed by adaptive Gauss-Kronrod quadrature.
/// Divergent integrals and unresolved singularities are errors.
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
/// Supports finite and infinite limits (`-∞`, `+∞`) as well as integrable endpoint singularities.
pub fn definite_integrate_with_error(
    expr: &Expr,
    var: &str,
    lower: f64,
    upper: f64,
    base_vars: &HashMap<String, f64>,
) -> Result<(f64, f64, Option<Expr>), String> {
    definite::definite_integrate_with_error_impl(expr, var, lower, upper, base_vars)
}

mod definite;
pub mod closed_form;
mod iterated;
pub(crate) use iterated::polynomial_definite;
mod limits;
mod growth;
mod integration;
mod integration_radical;
mod integration_rational;
mod integration_rules;
mod integration_table;
mod integration_trig;
mod integration_special;
/// `v` as an exact fraction when it is one within rounding.
pub(crate) fn nice_number(v: f64) -> Expr {
    integration_table::nice_num(v)
}
/// `x(1-x)` and `t(…)` are products here: the independent variables are not functions.
pub(crate) fn products(e: &Expr, vars: &[&str]) -> Expr {
    let e = e.map_children(&mut |c| products(c, vars));
    match &e {
        Expr::Call(f, a) if vars.contains(&f.as_str()) => Expr::Mul(Box::new(Expr::Var(f.clone())), a.clone()),
        _ => e,
    }
}

/// `e = c · rest` with `c` free of `var`.
pub(crate) fn constant_factor(e: &Expr, var: &str) -> (Expr, Expr) {
    integration::split_const_factor(e, var)
}
mod multi_limit;
pub use multi_limit::multivariable_limit;
mod oscillatory;
/// Nodes and weights for a bounded Gauss–Legendre quadrature on [-1, 1].
pub fn quadrature_rule(order: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    (1..=64).contains(&order).then(|| oscillatory::gauss_legendre(order))
}
mod quadrature;
pub(crate) mod repeated;
