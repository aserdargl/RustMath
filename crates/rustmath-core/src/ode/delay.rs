//! Delay equations `y'(x) = F(x, y(x), y(x − τ), …)` by the method of steps.
use std::collections::HashMap;

use super::{dsolve, max_deriv_order, normalize_residual};
use crate::build::{add, div, mul, n, sub, v};
use crate::calculus::substitute;
use crate::cas::{Expr, canonical_deriv_var, differentiate, eval, expr_to_latex, simplify, split_deriv_var};
use crate::rational::{Rational, eval_exact_rational};

#[derive(Debug, Clone)]
pub struct DelaySolution {
    /// `(from, to, y)` on consecutive intervals.
    pub pieces: Vec<(f64, f64, Expr)>,
}

impl DelaySolution {
    pub fn eval(&self, var: &str, x: f64) -> Result<f64, String> {
        let (_, _, y) = self.pieces.iter().find(|(a, b, _)| (*a..=*b).contains(&x)).ok_or("Nokta hesaplanan aralığın dışında")?;
        eval(y, &HashMap::from([(var.to_string(), x)]))
    }
    pub fn to_latex(&self, func: &str, var: &str) -> String {
        let end = |x: f64| Rational::from_f64_exact(x).map_or_else(|| x.to_string(), |r| expr_to_latex(&crate::poly::rational_to_expr(r)));
        let rows: Vec<String> =
            self.pieces.iter().map(|(a, b, y)| format!("{} & {} \\le {var} \\le {}", expr_to_latex(y), end(*a), end(*b))).collect();
        format!("{func} = \\begin{{cases}} {} \\end{{cases}}", rows.join(" \\\\ "))
    }
}

/// Replace `y^{(k)}(x − mh)` by `piece(k, m)`.
fn replace(e: &Expr, func: &str, var: &str, h: Rational, piece: &dyn Fn(usize, usize) -> Option<Expr>) -> Option<Expr> {
    if let Expr::Call(name, arg) = e
        && split_deriv_var(name).0 == func
    {
        let order = split_deriv_var(name).1;
        let delay = eval_exact_rational(&simplify(&sub(v(var), (**arg).clone())), &HashMap::new())?;
        if delay.is_zero() {
            return Some(v(&canonical_deriv_var(func, order)));
        }
        return piece(order, (delay / h)?.num as usize);
    }
    let mut failed = false;
    let out = e.map_children(&mut |c| replace(c, func, var, h, piece).unwrap_or_else(|| {
        failed = true;
        n(0.0)
    }));
    (!failed).then_some(out)
}

/// Constants of a general solution that is linear in them, chosen exactly so that the solution
/// continues `before` at `start` (one or two constants).
fn fit(general: &super::OdeSolution, before: &Expr, var: &str, start: &Expr) -> Option<Expr> {
    let y = general.rhs().filter(|_| !general.is_implicit)?;
    let zero = |e: &Expr| general.constants.iter().fold(e.clone(), |e, c| substitute(&e, c, &n(0.0)));
    let here = |e: &Expr| simplify(&substitute(e, var, start));
    let basis: Vec<Expr> = general.constants.iter().map(|c| differentiate(y, c).ok().map(|d| simplify(&d))).collect::<Option<_>>()?;
    if basis.iter().any(|b| general.constants.iter().any(|c| super::has_var(b, c))) {
        return None;
    }
    let gap = simplify(&sub(before.clone(), zero(y)));
    let slope = |e: &Expr| differentiate(e, var).ok().map(|d| here(&d));
    let values = match &basis[..] {
        [b] => vec![div(here(&gap), here(b))],
        [a, b] => {
            let (a0, b0, g0) = (here(a), here(b), here(&gap));
            let (a1, b1, g1) = (slope(a)?, slope(b)?, slope(&gap)?);
            let det = |p: &Expr, q: &Expr, r: &Expr, s: &Expr| sub(mul(p.clone(), s.clone()), mul(q.clone(), r.clone()));
            let w = det(&a0, &b0, &a1, &b1);
            vec![div(det(&g0, &b0, &g1, &b1), w.clone()), div(det(&a0, &g0, &a1, &g1), w)]
        }
        _ => return None,
    };
    Some(general.constants.iter().zip(values).fold(y.clone(), |e, (c, value)| substitute(&e, c, &simplify(&value))))
}

/// Solve on `[x0, x0 + steps·h]`, where `h` is the greatest common divisor of the delays and
/// `y = history(x)` for `x ≤ x0`.
pub fn solve(equation: &Expr, func: &str, var: &str, history: &Expr, x0: Rational, steps: usize) -> Result<DelaySolution, String> {
    let mut delays: Vec<Rational> = Vec::new();
    let mut bad = false;
    crate::build::walk(equation, &mut |e| {
        if let Expr::Call(name, arg) = e
            && split_deriv_var(name).0 == func
        {
            match eval_exact_rational(&simplify(&sub(v(var), (**arg).clone())), &HashMap::new()) {
                Some(d) if d.num >= 0 => delays.extend((!d.is_zero()).then_some(d)),
                _ => bad = true,
            }
        }
    });
    if bad {
        return Err("Gecikmeler sabit ve pozitif olmalı (y(x-1) gibi)".into());
    }
    let h = delays.iter().copied().reduce(crate::solve_exact::rational_gcd).ok_or("Denklemde gecikmeli terim yok; dsolve kullanın")?;
    if steps == 0 || steps > 12 {
        return Err("Adım sayısı 1 ile 12 arasında olmalı".into());
    }
    let mut parts: Vec<Expr> = Vec::new();
    let mut pieces = Vec::new();
    for j in 0..steps {
        let past = |order: usize, m: usize| {
            let source = j.checked_sub(m).map_or(history, |k| &parts[k]);
            let mut y = source.clone();
            for _ in 0..order {
                y = simplify(&differentiate(&y, var).ok()?);
            }
            let delay = (h * Rational::from_int(m as i128))?;
            Some(crate::poly::expand(&substitute(&y, var, &add(v(var), crate::poly::rational_to_expr(-delay)))))
        };
        let plain = replace(equation, func, var, h, &past).ok_or("Gecikmeli terim okunamadı")?;
        let order = max_deriv_order(&normalize_residual(&plain, func), func);
        if order == 0 {
            return Err("Denklemde gecikmesiz türev yok".into());
        }
        let start = (x0 + (h * Rational::from_int(j as i128)).ok_or("Taşma")?).ok_or("Taşma")?;
        let before = if j == 0 { history } else { &parts[j - 1] };
        let mut ics = Vec::new();
        let mut y = before.clone();
        for k in 0..order {
            ics.push((start.to_f64(), k, eval(&y, &HashMap::from([(var.to_string(), start.to_f64())]))?));
            y = simplify(&differentiate(&y, var)?);
        }
        let start_value = crate::poly::rational_to_expr(start);
        let exact = dsolve(&plain, func, var, &[]).ok().and_then(|s| fit(&s, before, var, &start_value));
        let y = match exact {
            Some(y) => y,
            None => {
                let solution = dsolve(&plain, func, var, &ics).map_err(|e| format!("{}. adım çözülemedi: {e}", j + 1))?;
                solution.rhs().filter(|_| !solution.is_implicit).ok_or("Adım açık biçimde çözülemedi")?.clone()
            }
        };
        let y = simplify(&crate::tidy::tidy(&simplify(&crate::poly::expand(&y))));
        let joined = eval(&y, &HashMap::from([(var.to_string(), start.to_f64())]))?;
        if (joined - ics[0].2).abs() > 1e-8 * (1.0 + joined.abs()) {
            return Err(format!("{}. adım süreklilik denetiminden geçmedi", j + 1));
        }
        parts.push(y.clone());
        pieces.push((start.to_f64(), (start + h).ok_or("Taşma")?.to_f64(), y));
    }
    Ok(DelaySolution { pieces })
}
