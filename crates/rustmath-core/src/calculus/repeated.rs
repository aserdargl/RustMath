//! Numeric iterated integrals. One-dimensional rules nested in each other cost the product of
//! their sample counts, so smooth integrands use one product rule and others lose a dimension
//! by an antiderivative first.
use super::*;

struct Level<'a> {
    var: &'a str,
    lower: &'a Expr,
    upper: &'a Expr,
}

/// `∫ … ∫ f` for an integral whose body is again an integral, all bounds finite.
/// `None` leaves the work to the one-dimensional rules.
pub(crate) fn integrate(expr: &Expr, vars: &HashMap<String, f64>) -> Option<f64> {
    let mut levels = Vec::new();
    let mut body = expr;
    while let Expr::Integral { var, lower, upper, body: inner } = body {
        levels.push(Level { var, lower, upper });
        body = inner;
    }
    if !(2..=4).contains(&levels.len()) {
        return None;
    }
    if let Some(p) = polynomial_definite(expr) {
        let mut sum = 0.0;
        for (mono, c) in &p.terms {
            let mut term = c.to_f64();
            for (v, k) in mono {
                term *= vars.get(v)?.powi(i32::try_from(*k).ok()?);
            }
            sum += term;
        }
        return Some(sum);
    }
    product_rule(&levels, body, vars).or_else(|| inner_antiderivative(&levels, body, vars))
}

/// Gauss–Legendre in every variable, on the whole interval and on its two halves. Agreement of
/// both to near rounding is required; kinks, poles and narrow peaks fail it.
fn product_rule(levels: &[Level], body: &Expr, vars: &HashMap<String, f64>) -> Option<f64> {
    struct Rule<'a> {
        levels: &'a [Level<'a>],
        body: &'a Expr,
        nodes: Vec<f64>,
        weights: Vec<f64>,
        parts: u32,
    }
    fn run(rule: &Rule, depth: usize, env: &mut HashMap<String, f64>, size: &mut f64) -> Option<f64> {
        let Some(level) = rule.levels.get(depth) else {
            return eval(rule.body, env).ok().filter(|v| v.is_finite());
        };
        let (a, b) = (eval(level.lower, env).ok()?, eval(level.upper, env).ok()?);
        if !a.is_finite() || !b.is_finite() {
            return None;
        }
        let half = 0.5 * (b - a) / f64::from(rule.parts);
        let outer = env.get(level.var).copied();
        let mut sum = 0.0;
        for part in 0..rule.parts {
            let mid = a + (2.0 * f64::from(part) + 1.0) * half;
            for (t, w) in rule.nodes.iter().zip(&rule.weights) {
                env.insert(level.var.to_string(), mid + half * t);
                let v = run(rule, depth + 1, env, size)?;
                *size = size.max(v.abs());
                sum += w * v;
            }
        }
        match outer {
            Some(v) => env.insert(level.var.to_string(), v),
            None => env.remove(level.var),
        };
        Some(sum * half)
    }
    // At most about 10⁵ samples of the integrand.
    let n = match levels.len() { 2 => 24, 3 => 14, _ => 8 };
    let mut answer = [0.0; 2];
    let mut size = 0.0;
    for (slot, parts) in answer.iter_mut().zip([1, 2]) {
        let (nodes, weights) = oscillatory::gauss_legendre(n);
        let rule = Rule { levels, body, nodes, weights, parts };
        *slot = run(&rule, 0, &mut vars.clone(), &mut size)?;
    }
    let [coarse, fine] = answer;
    // A result of zero samples says nothing about a peak between them.
    (size > 1e-200 && (fine - coarse).abs() <= 1e-12 * fine.abs().max(1e-3 * size)).then_some(fine)
}

/// Integrate the innermost variable in closed form, check it against quadrature at interior
/// points of the outer variables and integrate the rest.
fn inner_antiderivative(levels: &[Level], body: &Expr, vars: &HashMap<String, f64>) -> Option<f64> {
    let (last, outer) = levels.split_last()?;
    let anti = symbolic_integrate(body, last.var).ok()?;
    let reduced = simplify(&Expr::Sub(
        Box::new(substitute(&anti, last.var, last.upper)),
        Box::new(substitute(&anti, last.var, last.lower)),
    ));
    for shift in 1..=9 {
        let mut env = vars.clone();
        for (i, level) in outer.iter().enumerate() {
            let (a, b) = (eval(level.lower, &env).ok()?, eval(level.upper, &env).ok()?);
            // Low-discrepancy points spread over the box.
            let at = (0.5 + f64::from(shift) * [0.754_877_666, 0.569_840_291, 0.430_159_709][i.min(2)]).fract();
            env.insert(level.var.to_string(), a + (b - a) * at);
        }
        let (a, b) = (eval(last.lower, &env).ok()?, eval(last.upper, &env).ok()?);
        let (direct, _) = quadrature::integrate(body, last.var, a, b, &env).ok()?;
        let closed = eval(&reduced, &env).ok()?;
        if (direct - closed).abs() > 1e-8 * (1e-3 + direct.abs()) {
            return None;
        }
    }
    let rest = outer.iter().rev().fold(reduced, |body, level| Expr::Integral {
        var: level.var.to_string(),
        lower: Box::new(level.lower.clone()),
        upper: Box::new(level.upper.clone()),
        body: Box::new(body),
    });
    eval(&rest, vars).ok().filter(|v| v.is_finite())
}
