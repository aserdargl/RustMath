//! Augmented Lagrangian minimization for smooth equalities and inequalities.
//! The inner solver handles box bounds. Multipliers correspond to residuals
//! h(x) = 0 and g(x) <= 0 in the caller's order.
use crate::{
    Expr, OptimizeOptions, StopReason, differentiate, eval, mathlist_to_expr, minimize, parse_auto,
    validate_formula,
};
use serde::Serialize;
use std::collections::HashMap;

#[derive(Debug, Serialize, PartialEq, Eq)]
pub enum ConstraintStatus {
    Stationary,
    OuterLimit,
    InnerLimit,
    PenaltyLimit,
}
#[derive(Debug, Serialize)]
pub struct ConstrainedMinimum {
    pub x: Vec<f64>,
    pub value: f64,
    pub multipliers: Vec<f64>,
    pub residuals: Vec<f64>,
    pub max_violation: f64,
    pub complementarity: f64,
    pub projected_gradient_norm: f64,
    pub outer_iterations: usize,
    pub inner_iterations: usize,
    pub evaluations: usize,
    pub reason: ConstraintStatus,
}
impl ConstrainedMinimum {
    pub fn converged(&self) -> bool {
        self.reason == ConstraintStatus::Stationary
    }
}
struct Function {
    expr: Expr,
    grad: Vec<Expr>,
}
impl Function {
    fn compile(src: &str, names: &[String]) -> Result<Self, String> {
        validate_formula(src)?;
        let expr = mathlist_to_expr(&parse_auto(src))?;
        if matches!(expr, Expr::Equation(..) | Expr::Compare(..)) {
            return Err("Skaler ifade gerekli".into());
        }
        let grad = names
            .iter()
            .map(|n| differentiate(&expr, n))
            .collect::<Result<_, _>>()?;
        Ok(Self { expr, grad })
    }
    fn at(&self, env: &HashMap<String, f64>) -> Result<(f64, Vec<f64>), String> {
        Ok((
            eval(&self.expr, env)?,
            self.grad
                .iter()
                .map(|d| eval(d, env))
                .collect::<Result<_, _>>()?,
        ))
    }
}
fn constraint(src: &str, names: &[String]) -> Result<(Function, bool), String> {
    for op in ["<=", ">=", "≤", "≥", "==", "="] {
        if let Some((a, b)) = src.split_once(op) {
            let (a, b) = if matches!(op, ">=" | "≥") {
                (b, a)
            } else {
                (a, b)
            };
            if [a, b]
                .iter()
                .any(|s| s.trim().is_empty() || s.contains(['=', '>', '<', '≤', '≥', '!']))
            {
                break;
            }
            return Ok((
                Function::compile(&format!("({a})-({b})"), names)?,
                matches!(op, "=" | "=="),
            ));
        }
    }
    Err(format!("Geçersiz kısıt: {src}. =, <= veya >= kullanın"))
}

/// Minimize a scalar formula subject to simultaneous nonlinear constraints.
/// Each constraint is a formula such as "x^2+y^2<=1". The tolerance applies
/// to primal violation, complementarity and projected Lagrangian gradient.
pub fn minimize_constrained(
    source: &str,
    names: &[String],
    initial: &[f64],
    constraints: &[String],
    options: &OptimizeOptions,
) -> Result<ConstrainedMinimum, String> {
    solve(source, names, initial, constraints, options, false)
}

/// Normalize variables and constraint rows. Residuals and multipliers are
/// returned in original units, stopping norms in scaled units.
pub fn minimize_scaled(
    source: &str,
    names: &[String],
    initial: &[f64],
    constraints: &[String],
    options: &OptimizeOptions,
) -> Result<ConstrainedMinimum, String> {
    solve(source, names, initial, constraints, options, true)
}

fn solve(
    source: &str,
    names: &[String],
    initial: &[f64],
    constraints: &[String],
    options: &OptimizeOptions,
    scaled: bool,
) -> Result<ConstrainedMinimum, String> {
    let mut env: HashMap<_, _> = names.iter().cloned().zip(initial.iter().copied()).collect();
    if names.len() != initial.len()
        || env.len() != names.len()
        || names
            .iter()
            .any(|v| matches!(v.as_str(), "" | "pi" | "π" | "e"))
        || constraints.is_empty()
    {
        return Err("Geçersiz değişken veya boş kısıt listesi".into());
    }
    let objective = Function::compile(source, names)?;
    let funcs = constraints
        .iter()
        .map(|s| constraint(s, names))
        .collect::<Result<Vec<_>, _>>()?;
    let scales = crate::search::scales(initial, options, scaled)?;
    let opts = crate::search::normalize(options, &scales);
    let mut x: Vec<_> = initial.iter().zip(&scales).map(|(x, s)| x / s).collect();
    for ((v, b), s) in x.iter_mut().zip(&opts.bounds).zip(&scales) {
        if b.0.is_nan() || b.1.is_nan() || b.0 > b.1 || !s.is_finite() {
            return Err("Invalid bounds".into());
        }
        *v = v.clamp(b.0, b.1);
    }
    for ((k, v), s) in names.iter().zip(&x).zip(&scales) {
        env.insert(k.clone(), v * s);
    }
    let mut rows = vec![1.; funcs.len()];
    if scaled {
        for ((f, _), r) in funcs.iter().zip(&mut rows) {
            let (c, g) = f.at(&env)?;
            let norm = g
                .iter()
                .zip(&scales)
                .map(|(a, b)| (a * b).abs())
                .fold(0., f64::max);
            *r = if norm > 0. {
                norm
            } else if c != 0. {
                c.abs()
            } else {
                1.
            };
            if !r.is_finite() {
                return Err("Invalid constraint scale".into());
            }
        }
    }
    let mut lambda = vec![0.; funcs.len()];
    let mut penalty = 10.;
    let mut previous = f64::INFINITY;
    let mut evaluations = 0;
    let mut inner_iterations = 0;
    let tol = options.gradient_tolerance;
    let set = |env: &mut HashMap<String, f64>, x: &[f64]| {
        for ((k, &v), s) in names.iter().zip(x).zip(&scales) {
            *env.get_mut(k).unwrap() = v * s;
        }
    };
    const LIMIT: usize = 60;
    for outer in 1..=LIMIT {
        let inner = minimize(
            |point| {
                set(&mut env, point);
                let (mut value, mut grad) = objective.at(&env)?;
                for (((f, equality), &l), r) in funcs.iter().zip(&lambda).zip(&rows) {
                    let (c, dc) = f.at(&env)?;
                    let c = c / r;
                    let w = l + penalty * c;
                    if *equality || w > 0. {
                        value += c * (l + 0.5 * penalty * c);
                        for (g, d) in grad.iter_mut().zip(dc) {
                            *g += w * (d / r);
                        }
                    } else {
                        value -= 0.5 * l * l / penalty;
                    }
                }
                for (g, s) in grad.iter_mut().zip(&scales) {
                    *g *= s;
                }
                Ok((value, grad))
            },
            &x,
            &opts,
        )?;
        x = inner.x;
        inner_iterations += inner.iterations;
        evaluations += inner.evaluations + 1;
        set(&mut env, &x);
        let value = eval(&objective.expr, &env)?;
        let mut violation = 0_f64;
        let mut complementarity = 0_f64;
        let mut residuals = Vec::with_capacity(funcs.len());
        for (((f, equality), l), r) in funcs.iter().zip(&mut lambda).zip(&rows) {
            let c = eval(&f.expr, &env)?;
            residuals.push(c);
            let c = c / r;
            *l += penalty * c;
            if *equality {
                violation = violation.max(c.abs());
            } else {
                *l = l.max(0.);
                violation = violation.max(c.max(0.));
                complementarity = complementarity.max((*l * c).abs());
            }
            if !l.is_finite() || !complementarity.is_finite() {
                return Err("Kısıt çarpanı taştı".into());
            }
        }
        // The inner gradient at x is exactly the Lagrangian gradient at
        // the updated multipliers, including the inactive inequality case.
        let reason =
            if violation <= tol && complementarity <= tol && inner.projected_gradient_norm <= tol {
                ConstraintStatus::Stationary
            } else if inner.reason == StopReason::IterationLimit {
                ConstraintStatus::InnerLimit
            } else if outer == LIMIT {
                ConstraintStatus::OuterLimit
            } else {
                if violation > 0.5 * previous && violation > tol {
                    penalty *= 5.;
                }
                previous = violation;
                if penalty <= 1e12 {
                    continue;
                }
                ConstraintStatus::PenaltyLimit
            };
        for (v, s) in x.iter_mut().zip(&scales) {
            *v *= s;
        }
        for (v, r) in lambda.iter_mut().zip(&rows) {
            *v /= r;
        }
        return Ok(ConstrainedMinimum {
            x,
            value,
            multipliers: lambda,
            residuals,
            max_violation: violation,
            complementarity,
            projected_gradient_norm: inner.projected_gradient_norm,
            outer_iterations: outer,
            inner_iterations,
            evaluations,
            reason,
        });
    }
    unreachable!()
}
