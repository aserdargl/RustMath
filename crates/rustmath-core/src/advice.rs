//! What to try after a symbolic operation failed, and equivalent forms of a result.
use crate::build::{free_vars, n};
use crate::calculus::substitute;
use crate::cas::Expr;

/// Rerun a failed operation with each parameter fixed and report what then happens.
///
/// The cases are experiments at the given values, not theorems about the parameter.
pub fn parameter_cases(e: &Expr, var: &str, run: impl Fn(&Expr) -> Result<String, String>) -> Option<String> {
    let parameters: Vec<String> = free_vars(e).into_iter().filter(|k| k != var).collect();
    if parameters.is_empty() || parameters.len() > 3 {
        return None;
    }
    let with = |f: &dyn Fn(usize) -> f64| {
        let fixed = parameters.iter().enumerate().fold(e.clone(), |e, (i, p)| substitute(&e, p, &n(f(i))));
        run(&fixed).ok()
    };
    // Different primes keep accidental cancellations away.
    let primes = [2.0, 3.0, 5.0];
    let positive = with(&|i| primes[i]);
    let negative = with(&|i| -primes[i]);
    let name = |sign: &str, f: &dyn Fn(usize) -> f64| {
        let values: Vec<String> = parameters.iter().enumerate().map(|(i, p)| format!("{p} = {sign}{}", f(i))).collect();
        values.join(", ")
    };
    let mut rows = Vec::new();
    if let Some(r) = positive {
        rows.push(format!("{} için sonuç: {r}", name("", &|i| primes[i])));
    }
    if let Some(r) = negative {
        rows.push(format!("{} için sonuç: {r}", name("-", &|i| primes[i])));
    }
    if rows.is_empty() {
        return None;
    }
    let hint = match rows.len() {
        2 => "Parametre sayı olunca çözülüyor; sonuç işarete bağlı olabilir, parametreye değer verin.",
        _ if rows[0].contains("= -") => "Negatif parametre ile çözülüyor.",
        _ => "Pozitif parametre ile çözülüyor.",
    };
    Some(format!("Öneri: {hint}\n  {}", rows.join("\n  ")))
}

/// Conditions such as `x + 1 \\ne 0` that `before` imposes and `after` no longer shows.
pub fn lost_conditions(before: &Expr, after: &Expr) -> Vec<String> {
    use crate::poly::{MultiPoly, UniPoly};
    let factors = |e: &Expr| {
        let mut out: Vec<MultiPoly> = Vec::new();
        crate::build::walk(e, &mut |e| {
            let bottom = match e {
                Expr::Div(_, b) => b,
                Expr::Pow(b, k) if crate::cas::eval(k, &Default::default()).is_ok_and(|k| k < 0.0) => b,
                _ => return,
            };
            if let Some(p) = MultiPoly::from_expr(bottom) {
                out.extend(crate::canonical::factors(&p));
            }
        });
        out
    };
    let kept = factors(after);
    let mut lost: Vec<String> = Vec::new();
    for f in factors(before) {
        let e = f.to_expr();
        let never_zero = free_vars(&e).iter().next().filter(|_| free_vars(&e).len() == 1).is_some_and(|x| {
            UniPoly::from_expr(&e, x).is_some_and(|p| crate::solve_exact::real_roots(&p).is_empty())
        });
        let text = format!("{} \\ne 0", crate::cas::expr_to_latex(&e));
        if !never_zero && !kept.contains(&f) && !kept.contains(&f.neg()) && !lost.contains(&text) {
            lost.push(text);
        }
    }
    lost
}

/// The same value written in different ways, without repetitions.
pub fn forms(e: &Expr) -> Vec<(&'static str, String)> {
    use crate::cas::{expr_to_latex, simplify};
    let names = free_vars(e);
    let original = e;
    let mut out: Vec<(&'static str, String)> = Vec::new();
    let mut push = |label, e: Option<Expr>| {
        if let Some(e) = e {
            let mut text = expr_to_latex(&e);
            for c in lost_conditions(original, &e) {
                text += &format!(",\\quad {c}");
            }
            if !out.iter().any(|(_, t)| *t == text) {
                out.push((label, text));
            }
        }
    };
    push("verilen", Some(e.clone()));
    push("sade", Some(crate::tidy::tidy(&simplify(e))));
    push("çarpanlı", crate::algebra::factor_full(e));
    push("açılmış", Some(simplify(&crate::poly::expand(e))));
    push("tek kesir", crate::algebra::together(e));
    if let Some(x) = names.iter().next().filter(|_| names.len() == 1) {
        push("basit kesirler", crate::algebra::apart(e, x));
    }
    if names.is_empty()
        && let Ok(x) = crate::cas::eval(e, &std::collections::HashMap::new())
    {
        out.push(("sayısal", format!("\\approx {}", crate::tools::show(x))));
    }
    out
}
