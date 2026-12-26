//! Exact reductions of injective functions and finite absolute-value branches.
use super::*;
use Expr::{Call, Equation, Neg};
use rm::{BigRational as Q, eval_exact_big_rational as eval};
type Values = HashMap<String, Q>;
fn unary(e: &Expr) -> Option<(&str, &Expr)> {
    match e {
        Expr::Abs(arg) => Some(("abs", arg)),
        Call(name, arg) => Some((name, arg)),
        _ => None,
    }
}
fn choices(e: &Expr) -> Option<Vec<Expr>> {
    let Equation(l, r) = e else { return None };
    let pair = |x: &Expr, y: &Expr| Equation(Box::new(x.clone()), Box::new(y.clone()));
    if let (Some((f, x)), Some((g, y))) = (unary(l), unary(r))
        && f == g
        && matches!(f, "sqrt" | "ln" | "exp" | "abs")
    {
        let mut out = vec![pair(x, y)];
        if f == "abs" {
            out.push(pair(x, &Neg(Box::new(y.clone()))))
        }
        return Some(out);
    }
    for (lhs, rhs) in [(l, r), (r, l)] {
        if let Some((f, x)) = unary(lhs) {
            if f == "abs" {
                return Some(vec![pair(x, rhs), pair(x, &Neg(rhs.clone()))]);
            }
            if f == "sqrt" && names(rhs).is_empty() {
                return Some(vec![Equation(
                    Box::new(x.clone()),
                    Box::new(Expr::Mul(rhs.clone(), rhs.clone())),
                )]);
            }
        }
    }
    None
}
// Compare the original sides without evaluating transcendental functions at rounded roots.
fn valid(e: &Expr, v: &Values) -> Option<bool> {
    let Equation(l, r) = e else { return None };
    if let (Some((f, x)), Some((g, y))) = (unary(l), unary(r))
        && f == g
    {
        let (x, y) = (eval(x, v)?, eval(y, v)?);
        return Some(match f {
            "ln" => x.signum() > 0 && x == y,
            "sqrt" => x.signum() >= 0 && x == y,
            "exp" => x == y,
            "abs" => x.abs() == y.abs(),
            _ => return None,
        });
    }
    for (lhs, rhs) in [(l, r), (r, l)] {
        if let Some((f, x)) = unary(lhs) {
            let (x, y) = (eval(x, v)?, eval(rhs, v)?);
            return Some(match f {
                "abs" => x.abs() == y,
                "sqrt" => y.signum() >= 0 && x == y.clone() * y,
                _ => return None,
            });
        }
    }
    Some(eval(l, v)? == eval(r, v)?)
}
fn allowed(q: &Request, name: &str, x: &Q) -> bool {
    if q.domain == Domain::Integer && !x.is_integer() {
        return false;
    }
    q.assumptions.get(name).is_none_or(|props| {
        props.iter().all(|p| match p {
            Real => true,
            Positive => x.signum() > 0,
            Negative => x.signum() < 0,
            NonNegative => x.signum() >= 0,
            NonZero => !x.is_zero(),
            Integer => x.is_integer(),
            Even => x.is_integer() && x.num.is_even(),
            Odd => x.is_integer() && !x.num.is_even(),
        })
    })
}
// When a branch is an identity, a point list cannot represent its domain.
fn identity(e: &Expr, var: &str) -> Option<String> {
    use rm::CmpOp::{Ge, Gt};
    use rm::poly::UniPoly;
    let Equation(l, r) = e else { return None };
    let zero = Expr::Num(0.);
    for (left, right) in [(l, r), (r, l)] {
        let Some((f, x)) = unary(left) else { continue };
        let p = UniPoly::from_expr(x, var)?;
        if p.degree() != 1 {
            continue;
        }
        if let Some((g, y)) = unary(right)
            && f == g
        {
            let q = UniPoly::from_expr(y, var)?;
            let equal = p.sub(&q)?.is_zero();
            if equal {
                return match f {
                    "ln" => linear_comparison(x, Gt, &zero, var),
                    "sqrt" => linear_comparison(x, Ge, &zero, var),
                    "abs" | "exp" => Some(format!("{var} ∈ ℝ")),
                    _ => None,
                };
            }
            if f == "abs" && p.add(&q)?.is_zero() {
                return Some(format!("{var} ∈ ℝ"));
            }
        } else if f == "abs" {
            let q = UniPoly::from_expr(right, var)?;
            if p.sub(&q)?.is_zero() || p.add(&q)?.is_zero() {
                return linear_comparison(right, Ge, &zero, var);
            }
        }
    }
    None
}
pub(super) fn solve(es: &[Expr], q: &Request, a: &mut Answer) -> Run<bool> {
    if q.domain == Domain::Complex
        || es.len() > 8
        || q.bounds.is_some()
        || !es
            .iter()
            .any(|e| matches!(e, Equation(l,r) if unary(l).is_some()||unary(r).is_some()))
    {
        return Ok(false);
    }
    let vars = es
        .iter()
        .flat_map(names)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    if vars.is_empty()
        || vars.len() > 8
        || q.task == Task::Equation && (vars.len() != 1 || vars[0] != a.variable)
    {
        return Ok(false);
    }
    if q.task == Task::Equation
        && q.domain == Domain::Real
        && q.assumptions.is_empty()
        && let Some(answer) = identity(&es[0], &a.variable)
    {
        a.step("Özdeşlikte tanım kümesi ve işaret koşulunu çöz");
        a.assurance.complete = Some(true);
        a.success(answer, Evidence::Exact);
        return Ok(true);
    }
    let mut all = vec![vec![]];
    let mut changed = false;
    for e in es {
        let options = choices(e).unwrap_or_else(|| vec![e.clone()]);
        changed |= options[0] != *e;
        if all.len() * options.len() > 64 {
            return Ok(false);
        }
        let mut next = vec![];
        for branch in all {
            for o in &options {
                let mut b = branch.clone();
                b.push(o.clone());
                next.push(b)
            }
        }
        all = next;
    }
    if !changed {
        return Ok(false);
    }
    let mut sols = BTreeSet::new();
    let mut steps = vec![];
    for branch in all {
        rm::limits::tick();
        let mut scratch = Answer::new(q);
        let Some(sol) = linear_system(&branch, &mut scratch) else {
            return Ok(false);
        };
        let label = branch.iter().map(tex).collect::<Vec<_>>().join(", ");
        let values = match sol {
            Linear::Family(..) => return Ok(false),
            Linear::Empty => {
                steps.push(format!("{label} → ∅"));
                continue;
            }
            Linear::Unique(v) => v,
        };
        if !vars.iter().all(|k| values.contains_key(k)) {
            return Ok(false);
        }
        let Some(ok) = es
            .iter()
            .map(|e| valid(e, &values))
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(false);
        };
        let row = vars.iter().map(|v| values[v].clone()).collect::<Vec<_>>();
        let point = vars
            .iter()
            .zip(&row)
            .map(|(k, v)| format!("{k} = {v}"))
            .collect::<Vec<_>>()
            .join(", ");
        if ok.iter().all(|v| *v) && vars.iter().zip(&row).all(|(k, v)| allowed(q, k, v)) {
            steps.push(format!("{label} → {point} ✓"));
            sols.insert(row);
        } else {
            steps.push(format!(
                "{label} → {point} elendi (tanım kümesi, işaret veya varsayım)"
            ))
        }
    }
    a.step("Birebir fonksiyonu indirgeme veya mutlak değeri işaret dallarına ayırma");
    for s in steps {
        a.step(s)
    }
    a.step("Özgün eşitlikler ve tanım koşulları tam kesirlerle kontrol edildi");
    a.assurance.complete = Some(true);
    a.assurance
        .checks
        .push("Exact branch enumeration and domain substitution".into());
    if sols.is_empty() {
        a.success("∅".into(), Evidence::Exact);
        a.status = Status::NoSolution
    } else if q.task == Task::Equation {
        for s in sols {
            let x = &s[0];
            a.roots.push(Root {
                re: x.to_f64(),
                im: 0.,
                exact: Some(x.to_string()),
                residual: 0.,
            });
        }
        roots::finish(a, Evidence::Exact)
    } else {
        a.variables = vars;
        a.components = sols
            .iter()
            .map(|r| r.iter().map(ToString::to_string).collect())
            .collect();
        if a.components.len() == 1 {
            a.assignments = a
                .variables
                .iter()
                .cloned()
                .zip(a.components[0].iter().cloned())
                .collect()
        }
        let points = a
            .components
            .iter()
            .map(|r| format!("({})", r.join(", ")))
            .collect::<Vec<_>>()
            .join(", ");
        a.success(
            format!("({}) ∈ {{{points}}}", a.variables.join(", ")),
            Evidence::Exact,
        )
    }
    Ok(true)
}
