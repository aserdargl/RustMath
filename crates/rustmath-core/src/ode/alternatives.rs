//! Solutions that a one-parameter family leaves out.
//!
//! Separating variables divides by `h(y)` and loses its zeros, Clairaut's family loses its
//! envelope, and an initial value can be met by more than one member of a family.
use super::*;

const SAMPLES: [f64; 6] = [-1.13, -0.41, 0.29, 0.7317, 1.37, 2.21];

/// A further solution next to [`OdeSolution::solution`].
#[derive(Debug, Clone, PartialEq)]
pub struct AlternativeSolution {
    /// `y = ...`, or an equation `h(y) = 0` whose roots are all constant solutions.
    pub solution: Expr,
    /// Where the solution holds, if not on its whole domain (`x \ge 0`).
    pub condition: Option<Expr>,
}

/// `y(x - 1)` next to `y'(x)` is an evaluation, not a product. Delay equations are not
/// supported, and reading the call as `y · (x - 1)` would solve a different equation.
pub(super) fn reject_shifted_argument(e: &Expr, func: &str, var: &str) -> Result<(), String> {
    fn visit(e: &Expr, func: &str, var: &str, evaluated: &mut bool, shifted: &mut Option<Expr>) {
        if let Expr::Call(name, arg) = e
            && split_deriv_var(name).0 == func
        {
            if matches!(&**arg, Expr::Var(v) if v == var) {
                *evaluated = true;
            } else if !has_any_func_or_deriv(arg, func) && !matches!(&**arg, Expr::Var(_)) {
                shifted.get_or_insert_with(|| e.clone());
            }
        }
        e.map_children(&mut |child| {
            visit(child, func, var, evaluated, shifted);
            Expr::Num(0.0)
        });
    }
    let (mut evaluated, mut shifted) = (false, None);
    visit(e, func, var, &mut evaluated, &mut shifted);
    match shifted {
        Some(call) if evaluated => Err(format!(
            "`{}` kaydırılmış argümanlı bir terim. Gecikmeli denklemleri geçmiş fonksiyonuyla birlikte `delay` hedefi çözer. \
             Çarpım kastediyorsanız çarpma işaretini açık yazın.",
            expr_to_latex(&call)
        )),
        _ => Ok(()),
    }
}

fn equation(func: &str, rhs: Expr) -> Expr {
    Expr::Equation(Box::new(Expr::Var(func.into())), Box::new(rhs))
}

fn at(e: &Expr, bindings: &[(&str, f64)]) -> Option<f64> {
    eval_finite(e, &bindings.iter().map(|(k, v)| (k.to_string(), *v)).collect())
}

fn roots_in(e: &Expr, name: &str) -> Vec<f64> {
    if !has_var(e, name) { Vec::new() } else { crate::cas::find_roots(e, name, &HashMap::new()) }
}

/// `true` if `y` and `y'` occur only linearly; such equations have no singular solutions.
fn linear(residual: &Expr, func: &str, y1: &str) -> bool {
    [func, y1].iter().all(|v| {
        differentiate(residual, v).is_ok_and(|d| {
            let d = simplify(&d);
            !has_var(&d, func) && !has_var(&d, y1)
        })
    })
}

/// Constants `k` for which `y = k` solves the first-order equation, or `h(y) = 0` when there
/// are more of them than can be listed.
fn constant_solutions(residual: &Expr, func: &str, var: &str, y1: &str) -> (Vec<f64>, Option<Expr>) {
    let rest = simplify(&substitute(residual, y1, &Expr::Num(0.0)));
    let zero_everywhere = |k: f64| {
        let values: Vec<f64> = SAMPLES.iter().filter_map(|&x| at(&rest, &[(var, x), (func, k)])).collect();
        values.len() >= 2 && values.iter().all(|v| v.abs() < 1e-10)
    };
    let slice = simplify(&substitute(&rest, var, &Expr::Num(SAMPLES[3])));
    let found: Vec<f64> = roots_in(&slice, func)
        .into_iter()
        .map(|k| at(&nice_f64_to_expr(k), &[]).filter(|n| (n - k).abs() < 1e-7 * (1.0 + k.abs())).unwrap_or(k))
        .filter(|&k| zero_everywhere(k))
        .collect();
    if found.len() <= 6 {
        return (found, None);
    }
    let h = split_separable(&rest, var, func).map_or(rest, |(_, h)| h);
    let family = (!has_var(&h, var)).then(|| Expr::Equation(Box::new(simplify(&h)), Box::new(Expr::Num(0.0))));
    (found, family)
}

/// Is `y = k` a member of the family for some value of its constant?
fn in_family(solution: &OdeSolution, func: &str, var: &str, k: f64) -> bool {
    let Some(c) = solution.constants.first() else { return false };
    match solution.rhs() {
        Some(rhs) => {
            let slice = Expr::Sub(
                Box::new(substitute(rhs, var, &Expr::Num(SAMPLES[3]))),
                Box::new(Expr::Num(k)),
            );
            roots_in(&slice, c).into_iter().take(64).any(|value| {
                let ys: Vec<f64> = SAMPLES.iter().filter_map(|&x| at(rhs, &[(var, x), (c, value)])).collect();
                ys.len() >= 2 && ys.iter().all(|y| (y - k).abs() < 1e-8 * (1.0 + k.abs()))
            })
        }
        None => {
            let Expr::Equation(potential, _) = &solution.solution else { return false };
            let values: Vec<f64> = SAMPLES.iter().filter_map(|&x| at(potential, &[(var, x), (func, k)])).collect();
            values.len() >= 2 && values.iter().all(|v| (v - values[0]).abs() < 1e-8 * (1.0 + v.abs()))
        }
    }
}

/// Envelope of `y = C x + g(C)`: eliminate `C` with `x + g'(C) = 0`.
fn envelope(residual: &Expr, family: &Expr, c: &str, func: &str, var: &str) -> Option<Expr> {
    let g = simplify(&substitute(family, var, &Expr::Num(0.0)));
    let slope = simplify(&differentiate(&g, c).ok()?);
    let p = invert_for_var(&slope, c, &Expr::Neg(Box::new(Expr::Var(var.into()))), None, None)?;
    let y = crate::tidy::tidy(&crate::poly::expand(&simplify_ode_expr(&substitute(family, c, &p))));
    verify_explicit_solution(residual, &y, func, var, 1, &[], &[]).then_some(y)
}

/// Does `y(x)` solve the equation at `x0 + side·h` for all sampled `h`?
fn holds_beside(residual: &Expr, y: &Expr, func: &str, var: &str, y1: &str, x0: f64, side: f64) -> bool {
    let Ok(slope) = differentiate(y, var) else { return false };
    [0.05, 0.11, 0.23, 0.4].iter().all(|h| {
        let x = x0 + side * h;
        let (Some(v), Some(d)) = (at(y, &[(var, x)]), at(&slope, &[(var, x)])) else { return false };
        at(residual, &[(var, x), (func, v), (y1, d)]).is_some_and(|r| r.abs() < 1e-8 * (1.0 + v.abs() + d.abs()))
    })
}

fn same_beside(a: &Expr, b: &Expr, var: &str, x0: f64) -> bool {
    [0.05, 0.11, 0.23, -0.05, -0.11, -0.23].iter().all(|h| {
        match (at(a, &[(var, x0 + h)]), at(b, &[(var, x0 + h)])) {
            (Some(p), Some(q)) => (p - q).abs() < 1e-7 * (1.0 + p.abs()),
            (None, None) => true,
            _ => false,
        }
    })
}

/// Member of an implicit separated family `F(y) - G(x) = C` through `(x0, y0)`, solved for `y`.
fn through_point(residual: &Expr, func: &str, var: &str, start: (f64, f64), general: Option<&OdeSolution>) -> Option<Expr> {
    let (x0, y0) = start;
    let Expr::Equation(potential, _) = &general.filter(|g| g.is_implicit)?.solution else { return None };
    let level = nice_f64_to_expr(at(potential, &[(var, x0), (func, y0)])?);
    let start_expr = nice_f64_to_expr(x0);
    let of_y = simplify(&substitute(potential, var, &start_expr));
    // F(y) - G(x0) = C + G(x) - G(x0); the difference is read off at a fixed y.
    let reference = Expr::Num(1.0);
    let change = Expr::Sub(
        Box::new(substitute(&of_y, func, &reference)),
        Box::new(substitute(potential, func, &reference)),
    );
    let target = simplify_ode_expr(&Expr::Add(Box::new(level), Box::new(change)));
    let y = simplify_ode_expr(&invert_for_var(&of_y, func, &target, None, None)?);
    let y1 = canonical_deriv_var(func, 1);
    [1.0, -1.0].iter().any(|&side| holds_beside(residual, &y, func, var, &y1, x0, side)).then_some(y)
}

pub(super) fn find(
    solution: &OdeSolution,
    residual: &Expr,
    func: &str,
    var: &str,
    ics: &[(f64, usize, f64)],
    general: impl FnOnce() -> Option<OdeSolution>,
) -> Vec<AlternativeSolution> {
    let y1 = canonical_deriv_var(func, 1);
    if linear(residual, func, &y1) {
        return Vec::new();
    }
    let (constants, listed_as) = constant_solutions(residual, func, var, &y1);
    let plain = |rhs: Expr| AlternativeSolution { solution: equation(func, rhs), condition: None };
    let family_of = |s: &OdeSolution| s.constants.first().cloned().zip(s.rhs().cloned());

    if ics.is_empty() {
        let mut out: Vec<_> = match listed_as {
            Some(all) => vec![AlternativeSolution { solution: all, condition: None }],
            None => constants
                .into_iter()
                .filter(|&k| !in_family(solution, func, var, k))
                .map(|k| plain(nice_f64_to_expr(k)))
                .collect(),
        };
        if solution.method == CLAIRAUT
            && let Some((c, family)) = family_of(solution)
            && let Some(y) = envelope(residual, &family, &c, func, var)
        {
            out.push(plain(y));
        }
        return out;
    }

    let (&[(x0, 0, y0)], Some(chosen)) = (ics, solution.rhs()) else { return Vec::new() };
    let mut candidates: Vec<Expr> =
        constants.into_iter().filter(|k| (k - y0).abs() < 1e-10).map(nice_f64_to_expr).collect();
    let general_solution = general();
    if let Some(general) = &general_solution
        && let Some((c, family)) = family_of(general)
    {
        let start = Expr::Sub(Box::new(substitute(&family, var, &Expr::Num(x0))), Box::new(Expr::Num(y0)));
        candidates.extend(
            roots_in(&start, &c)
                .into_iter()
                .take(64)
                .map(|value| simplify_ode_expr(&substitute(&family, &c, &nice_f64_to_expr(value)))),
        );
        if general.method == CLAIRAUT {
            candidates.extend(envelope(residual, &family, &c, func, var));
        }
    }
    if let Some(y) = through_point(residual, func, var, (x0, y0), general_solution.as_ref()) {
        candidates.push(y);
    }
    let mut out: Vec<AlternativeSolution> = Vec::new();
    for y in candidates {
        let known = |other: &Expr| same_beside(&y, other, var, x0);
        let listed = out.iter().any(|a| matches!(&a.solution, Expr::Equation(_, rhs) if known(rhs)));
        if known(chosen) || listed || !at(&y, &[(var, x0)]).is_some_and(|v| (v - y0).abs() < 1e-8 * (1.0 + y0.abs())) {
            continue;
        }
        let holds = |side| holds_beside(residual, &y, func, var, &y1, x0, side);
        let bound = |op| Expr::Compare(Box::new(Expr::Var(var.into())), op, Box::new(nice_f64_to_expr(x0)));
        let condition = match (holds(1.0), holds(-1.0)) {
            (true, true) => None,
            (true, false) => Some(bound(crate::cas::CmpOp::Ge)),
            (false, true) => Some(bound(crate::cas::CmpOp::Le)),
            (false, false) => continue,
        };
        out.push(AlternativeSolution { solution: equation(func, y), condition });
    }
    out
}
