//! Elementary antiderivatives over regular log/exp towers and selected
//! algebraic extensions. A failed construction is *not* a non-integrability
//! proof. Only the mathematical obstruction sites construct `Failure::Proof`.
//!
//! References: M. Bronstein, Symbolic Integration I, chapters 2 and 5–9;
//! Chebyshev's theorem on binomial differentials.
mod algebraic;
mod products;
pub use products::radical_product;
mod binomial;
pub(crate) mod curve;
mod field;
mod linear;
mod mixed;
mod parameters;
mod radical;
mod rational;
mod rde;
mod real;
mod reduce;
mod render;
mod tower;

use crate::{BigInt, BigRational as Q, Expr};
use field::{F, P, int, q, rational_sqrt, small};
use render::*;
use tower::{Kind, Tower};

/// The outcome concerns elementary functions on open intervals of the
/// original real domain, with the integration constant omitted.
#[derive(Clone, Debug, PartialEq)]
pub enum RischOutcome {
    /// A checked real antiderivative.
    Elementary(Expr),
    /// A completed obstruction to elementary integration.
    NonElementary {
        /// Turkish certificate identifying the field and failed criterion.
        proof: String,
    },
    /// No claim about elementarity.
    Undecided {
        /// Unsupported extension, resource limit, or failed verification.
        reason: String,
    },
}

const LIMIT: &str = "Risch hesap sınırı aşıldı";
#[derive(Debug)]
enum Failure {
    Proof(String),
    Unknown(String),
    Refine(usize, i32),
}
impl From<&str> for Failure {
    fn from(s: &str) -> Self {
        Self::Unknown(s.into())
    }
}
type Result<T> = std::result::Result<T, Failure>;

fn literal(e: &Expr) -> Result<F> {
    match e {
        Expr::Num(v) if v.is_finite() && v.abs() < 9_007_199_254_740_992.0 => Ok(F::real(
            Q::from_f64_exact(*v).ok_or("Sayı tam olarak okunamadı")?,
        )),
        Expr::ExactInt(s) if s.len() <= 1024 => Ok(F::real(Q::from_int(
            BigInt::parse_str(s).ok_or("Geçersiz tam sayı")?,
        ))),
        _ => Err("Desteklenmeyen veya kesin olmayan sayı".into()),
    }
}

fn check_size(e: &Expr, n: usize) -> Result<()> {
    let mut stack = vec![(e, 0)];
    let mut used = 0;
    use Expr::*;
    while let Some((x, d)) = stack.pop() {
        used += 1;
        if used > n || d > 128 {
            return Err(LIMIT.into());
        }
        match x {
            Num(_) | ExactInt(_) | Var(_) => {}
            Piecewise(branches) if n > 2048 => {
                for (a, cond) in branches {
                    stack.push((a, d + 1));
                    if let crate::Condition::Compare(x, _, y) = cond {
                        stack.push((x, d + 1));
                        stack.push((y, d + 1));
                    }
                }
            }
            Neg(a) | Abs(a) | Call(_, a) => stack.push((a, d + 1)),
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
                stack.push((a, d + 1));
                stack.push((b, d + 1));
            }
            _ => return Err("Risch için desteklenmeyen ifade türü".into()),
        }
    }
    Ok(())
}

// Preserve restrictions lost in field cancellation, for example x/x.
// A zero numerator is intentional: it keeps the excluded points in the AST.
fn guard(e: &Expr, out: &Expr) -> Expr {
    use Expr::*;
    fn same(x: &Expr, y: &Expr) -> bool {
        x == y || matches!((x,y),(Add(a,b),Add(c,d)) | (Mul(a,b),Mul(c,d)) if a==d && b==c)
    }
    // Sufficient sign tests only. Unknown signs retain their witnesses.
    fn positive(x: &Expr, strict: bool) -> bool {
        match x {
            Num(n) => *n > 0. || (!strict && *n == 0.),
            Call(n, _) if n == "exp" || n == "cosh" => true,
            Pow(a, _) if matches!(&**a,Var(v) if v=="e") => true,
            Pow(_, b) if !strict && matches!(&**b,Num(n) if *n>=0. && n%2.==0.) => true,
            Add(a, b) => {
                positive(a, false)
                    && positive(b, false)
                    && (!strict || positive(a, true) || positive(b, true))
            }
            _ => false,
        }
    }
    fn contains(e: &Expr, a: &Expr) -> bool {
        same(e, a)
            || match e {
                Add(b, c) | Sub(b, c) | Mul(b, c) | Div(b, c) | Pow(b, c) => {
                    contains(b, a) || contains(c, a)
                }
                Neg(b) | Abs(b) | Call(_, b) => contains(b, a),
                _ => false,
            }
    }
    fn excludes(e: &Expr, a: &Expr) -> bool {
        match e {
            Div(b, c) => same(c, a) || excludes(b, a) || excludes(c, a),
            Call(n, b) if n == "ln" => {
                same(b, a) || matches!(&**b,Abs(c) if same(c,a)) || excludes(b, a)
            }
            Add(b, c) | Sub(b, c) | Mul(b, c) | Pow(b, c) => excludes(b, a) || excludes(c, a),
            Neg(b) | Abs(b) | Call(_, b) => excludes(b, a),
            _ => false,
        }
    }
    fn nonzero(a: &Expr, out: &Expr) -> bool {
        if positive(a, true) || excludes(out, a) {
            return true;
        }
        match a {
            Num(n) => *n != 0.0,
            ExactInt(_) => true,
            Mul(b, c) => nonzero(b, out) && nonzero(c, out),
            Pow(b, c) if matches!(&**c, Num(_)) => nonzero(b, out) || excludes(out, a),
            Call(n, b) if n == "sqrt" => positive(b, true),
            _ => false,
        }
    }
    let mut guards = vec![];
    let mut stack = vec![e];
    while let Some(x) = stack.pop() {
        match x {
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) | Pow(a, b) => {
                stack.extend([a.as_ref(), b.as_ref()]);
                if matches!(x, Div(..)) && !nonzero(b, out) {
                    guards.push(Div(Box::new(num(0)), b.clone()));
                    stack.pop();
                }
                if matches!(x, Pow(..))
                    && !matches!(&**a,Var(s) if s=="e")
                    && !matches!(&**b,Num(n) if n.fract()==0.0 && *n>=0.0)
                    && !positive(a, true)
                    && !contains(out, &call("ln", *a.clone()))
                    && !contains(out, x)
                {
                    guards.push(Mul(Box::new(num(0)), Box::new(x.clone())));
                }
            }
            Call(n, a) => {
                if !matches!(n.as_str(), "exp" | "sin" | "cos" | "sinh" | "cosh" | "tanh")
                    && !contains(out, x)
                    && !(n == "sqrt" && positive(a, false))
                    && !(n == "ln" && positive(a, true))
                    && !(n == "tan" && excludes(out, &call("cos", *a.clone())))
                    && !(n == "cot" && excludes(out, &call("sin", *a.clone())))
                {
                    guards.push(Mul(Box::new(num(0)), Box::new(x.clone())));
                }
                stack.push(a);
            }
            Neg(a) | Abs(a) => stack.push(a),
            _ => {}
        }
    }
    guards.into_iter().fold(out.clone(), plus)
}

const SAMPLES: &[f64] = &[
    0.37, -0.41, 0.71, -0.83, 1.31, 1.73, -1.37, 2.17, 3.53, 4.71, 7.3, 0.13, 0.059, 0.017, 0.006,
    0.001, 0.0001, 10.3, 17.3, 25.3, 57.2, 110.1, 150.3, 200.5, -3.11, -5.7, -10.3, -17.3, -25.3,
    -57.2, -110.1, -150.3, -200.5,
];

// A formal obstruction also holds over C. Do not present it as a real
// result when we cannot even find a regular real evaluation neighborhood.
// These probes can only veto a proof, never establish one.
fn real_sample(e: &Expr, var: &str, mut env: std::collections::HashMap<String, f64>) -> bool {
    SAMPLES.iter().any(|&x| {
        [-1e-6, 0., 1e-6].iter().all(|&h| {
            env.insert(var.to_owned(), x + h);
            crate::eval(e, &env).is_ok_and(f64::is_finite)
        })
    })
}

fn verify(
    e: &Expr,
    out: &Expr,
    var: &str,
    env: std::collections::HashMap<String, f64>,
) -> Option<bool> {
    verify_with(e, out, var, env, 5)
}

/// As [verify], stopping after `enough` matching samples.
fn verify_with(
    e: &Expr,
    out: &Expr,
    var: &str,
    mut env: std::collections::HashMap<String, f64>,
    enough: usize,
) -> Option<bool> {
    let mut count = 0;
    // Check the rendered AST independently of field arithmetic. A symmetric
    // five-point stencil avoids the CAS simplifier and its domain assumptions.
    for &x in SAMPLES {
        let h = x.abs().min(1.0) * 0.0001;
        env.insert(var.to_owned(), x);
        let Ok(target) = crate::eval(e, &env) else {
            continue;
        };
        if !target.is_finite() {
            continue;
        }
        let values = [-2., -1., 0., 1., 2.].map(|k| {
            env.insert(var.to_owned(), x + k * h);
            crate::eval(out, &env).unwrap_or(f64::NAN)
        });
        if !values.iter().all(|v| v.is_finite()) {
            continue;
        }
        let [a, b, _, d, f] = values;
        let deriv = (8.0 * (d - b) - (f - a)) / (12. * h);
        let scale = target.abs().max(1e-12);
        let noise = values.iter().map(|v| v.abs()).fold(0., f64::max) * f64::EPSILON / h;
        if !deriv.is_finite() || noise > 1e-6 * scale {
            continue;
        }
        if (deriv - target).abs() > 2e-6 * scale {
            // A nearby pole or a very steep exponential can spoil the
            // stencil. Check with a much smaller step before rejecting.
            let tiny = h / 100.;
            let [a, b] = [-tiny, tiny].map(|dx| {
                env.insert(var.to_owned(), x + dx);
                crate::eval(out, &env).unwrap_or(f64::NAN)
            });
            let refined = (b - a) / (2. * tiny);
            if !refined.is_finite() || (refined - target).abs() > 2e-5 * scale {
                return Some(false);
            }
        }
        count += 1;
        if count >= enough {
            return Some(true);
        }
    }
    (count >= 3).then_some(true)
}

fn transcendental(e: &Expr, t: &mut Tower) -> Result<Expr> {
    let f = t.build(e)?;
    match t.integrate(t.steps.len(), f.clone()) {
        Err(Failure::Proof(p)) => {
            for s in &t.steps[t.base..] {
                t.leading(&s.rate)?;
            }
            let family = t.polynomial_exception(&f)?;
            Err(Failure::Proof(format!("{} {p} {family}", t.description())))
        }
        r => r,
    }
}

fn decide(expr: &Expr, var: &str, conditions: &mut Vec<String>) -> Result<Expr> {
    field::reset();
    check_size(expr, 2048)?;
    if var.is_empty() || matches!(var, "e" | "pi" | "π" | "γ" | "euler_gamma") {
        return Err("Geçersiz integral değişkeni".into());
    }
    if var == parameters::LOG2
        || parameters::names(expr, var)
            .iter()
            .any(|v| v == parameters::LOG2)
    {
        return Err("Geçersiz simge".into());
    }
    if let Some((primitive, domain)) = radical_product(expr, var) {
        conditions.extend(domain);
        return Ok(primitive);
    }
    let e = parameters::normalize(expr);
    check_size(&e, 2048)?;
    let names = parameters::names(&e, var);
    if names.len() > 8 {
        return Err(LIMIT.into());
    }
    if names
        .iter()
        .any(|s| matches!(s.as_str(), "γ" | "euler_gamma"))
    {
        return Err("Euler sabitinin cebirsel bağımsızlığı bilinmiyor".into());
    }
    let independent = names.iter().filter(|s| !parameters::free(s)).count() <= 1;
    let generic = names.iter().any(|s| parameters::free(s));
    let mut t = Tower::with_constants(var, &names);
    if generic {
        field::track(names.len());
    }
    let result = if algebraic::needed(&e)? {
        if names.is_empty() {
            match algebraic::integrate(&e, var) {
                Err(Failure::Unknown(reason)) if reason != LIMIT => {
                    mixed::integrate(&e, &mut t, &names)
                }
                r => r,
            }
        } else {
            mixed::integrate(&e, &mut t, &names)
        }
    } else if let Some(inverse) = mixed::inverse(&e) {
        mixed::invert(&e, &mut t, inverse)
    } else {
        transcendental(&e, &mut t)
    };
    let envs = parameters::environments(&names);
    let required = if generic { 4 } else { 1 };
    if generic {
        parameters::conditions(expr, var, conditions)?;
    }
    let anti = match result {
        Err(Failure::Proof(mut p)) => {
            if !independent {
                return Err("π, e ve ln(2) için ortak cebirsel bağımsızlık varsayılamaz".into());
            }
            if envs
                .into_iter()
                .filter(|env| real_sample(expr, var, env.clone()))
                .take(required)
                .count()
                < required
            {
                return Err("Gerçel tanım aralığı doğrulanamadı".into());
            }
            if generic {
                for v in field::pivots() {
                    t.leading(&v)?;
                }
                for condition in t.exceptions.take() {
                    if !conditions.contains(&condition) {
                        conditions.push(condition);
                    }
                }
                let vars = names
                    .iter()
                    .filter(|v| parameters::free(v))
                    .cloned()
                    .collect::<Vec<_>>()
                    .join(", ");
                let extra = conditions.join(", ");
                p = format!(
                    "Yalnız genel (cebirsel bağımsız) parametreler için ({vars}). Özel değerler ayrıca incelenmeli. {extra} {p}"
                );
            }
            return Err(Failure::Proof(p));
        }
        r => r?,
    };
    let anti = if names.iter().any(|s| s == parameters::LOG2) {
        mixed::replace(
            &anti,
            &Expr::Var(parameters::LOG2.into()),
            &call("ln", num(2)),
        )
    } else {
        anti
    };
    check_size(&anti, 8192)?;
    let out = guard(expr, &anti);
    check_size(&out, 12288)?;
    if generic {
        parameters::conditions(&out, var, conditions)?;
    }
    let mut verified = 0;
    for env in envs {
        match verify(expr, &out, var, env) {
            Some(false) => return Err("Türev doğrulaması başarısız".into()),
            Some(true) => verified += 1,
            None => continue,
        }
        if verified >= required {
            return Ok(out);
        }
    }
    Err("Türev yeterli sayıda noktada doğrulanamadı".into())
}

/// A Risch decision and its specialization restrictions. The original
/// integrand's real domain is always required. Obstructions with free
/// parameters are generic, even when no additional exclusions were found.
#[derive(Clone, Debug, PartialEq)]
pub struct RischResult {
    /// Verified primitive, obstruction certificate, or reason for refusal.
    pub outcome: RischOutcome,
    /// Additional conditions, in Turkish, on the generic answer.
    pub conditions: Vec<String>,
}

/// Decide elementary integrability over the rational function field of
/// independent free parameters. Use this entry point to retain conditions.
pub fn risch_integrate_with_conditions(expr: &Expr, var: &str) -> RischResult {
    use RischOutcome::*;
    crate::calculus::big_stack(|| {
        let mut conditions = vec![];
        let result = decide(expr, var, &mut conditions);
        field::pivots();
        let outcome = match result {
            Ok(a) => Elementary(a),
            Err(Failure::Proof(proof)) => NonElementary { proof },
            Err(Failure::Unknown(reason)) => Undecided { reason },
            Err(Failure::Refine(..)) => Undecided {
                reason: LIMIT.into(),
            },
        };
        if matches!(outcome, Undecided { .. }) {
            conditions.clear();
        }
        Ok(RischResult {
            outcome,
            conditions,
        })
    })
    .unwrap_or_else(|reason| RischResult {
        outcome: Undecided { reason },
        conditions: vec![],
    })
}

/// Decide elementary integrability. With free symbols the answer is generic.
/// See [`risch_integrate_with_conditions`] before specializing a parameter.
pub fn risch_integrate(expr: &Expr, var: &str) -> RischOutcome {
    risch_integrate_with_conditions(expr, var).outcome
}

pub(crate) fn composite_power(e: &Expr, var: &str) -> bool {
    use Expr::*;
    if !matches!(e, Add(..) | Sub(..) | Mul(..) | Div(..)) || check_size(e, 2048).is_err() {
        return false;
    }
    let mut stack = vec![e];
    while let Some(x) = stack.pop() {
        match x {
            Pow(a, b)
                if parameters::names(a, "").iter().any(|s| s == var)
                    && parameters::names(b, var)
                        .iter()
                        .any(|s| parameters::free(s)) =>
            {
                return true;
            }
            Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => stack.extend([a.as_ref(), b.as_ref()]),
            Neg(a) => stack.push(a),
            _ => {}
        }
    }
    false
}
