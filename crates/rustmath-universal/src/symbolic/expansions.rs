use super::*;
use rm::poly::Monomial;
const ZERO: R = R { num: 0, den: 1 };
const ONE: R = R { num: 1, den: 1 };

// rho = max |xi|^di. The denominator's weight-one part has
// magnitude >= c*rho, and all remaining terms are o(rho).
pub(crate) fn weighted_limit(q: &Request, e: &Expr) -> Option<R> {
    let Expr::Div(l, r) = e else { return None };
    if q.coordinates.iter().any(|x| *x != 0.)
        || names(e).iter().any(|v| !q.variables.contains(v))
        || inexact_literals(&q.input)
        || !q.bindings.is_empty()
    {
        return None;
    }
    let (p, d) = (M::from_expr(l)?, M::from_expr(r)?);
    let mut degrees = BTreeMap::new();
    for v in &q.variables {
        let k = d
            .terms
            .keys()
            .filter(|m| m.len() == 1)
            .filter_map(|m| m.get(v))
            .min()?;
        if k % 2 != 0 || *k == 0 {
            return None;
        }
        degrees.insert(v, *k);
    }
    let weight = |m: &Monomial| {
        m.iter().try_fold(ZERO, |s, (v, k)| {
            s + R::new(*k as i128, *degrees.get(v)? as i128)?
        })
    };
    let mut leading = None;
    let mut sign = None;
    for (mon, &c) in &d.terms {
        let w = weight(mon)?;
        if w < ONE {
            return None;
        }
        if w == ONE {
            if mon.values().any(|k| k % 2 != 0) || sign.is_some_and(|s| s != c.signum()) {
                return None;
            }
            sign = Some(c.signum());
            leading = Some((p.terms.get(mon).copied().unwrap_or(ZERO) / c)?);
        }
    }
    let y = leading?;
    let remainder = p.sub(&d.mul(&M::constant(y))?)?;
    for m in remainder.terms.keys() {
        if weight(m)? <= ONE {
            return None;
        }
    }
    Some(y)
}

fn at(p: &P, k: usize) -> R {
    p.coeffs.get(k).copied().unwrap_or(ZERO)
}
fn truncate(mut p: P, n: usize) -> P {
    p.coeffs.truncate(n + 1);
    P::from_coeffs(p.coeffs)
}
fn quotient(p: &P, d: &P, n: usize) -> Option<P> {
    let mut cs = vec![];
    for i in 0..=n {
        let mut r = at(p, i);
        for (j, &c) in cs.iter().enumerate() {
            r = (r - (c * at(d, i - j))?)?;
        }
        cs.push((r / at(d, 0))?);
    }
    Some(P::from_coeffs(cs))
}

// Exact truncated Taylor arithmetic. Only expand ln(1+u), exp(u),
// sin(u), cos(u) where u(0)=0. Never discard a denominator zero.
fn jet(e: &Expr, v: &str, n: usize) -> Option<P> {
    if let Some(p) = P::from_expr(e, v) {
        return Some(truncate(p, n));
    }
    let sub = |x: &Expr| jet(x, v, n);
    use Expr::*;
    match e {
        Neg(x) => sub(x)?.scale(-ONE),
        Add(x, y) => sub(x)?.add(&sub(y)?),
        Sub(x, y) => sub(x)?.sub(&sub(y)?),
        Mul(x, y) => Some(truncate(sub(x)?.mul(&sub(y)?)?, n)),
        Div(x, y) => quotient(&sub(x)?, &sub(y)?, n),
        Call(f, x) => {
            let mut u = sub(x)?;
            if f == "ln" {
                u = u.sub(&P::constant(ONE))?
            }
            if at(&u, 0) != ZERO {
                return None;
            }
            let mut result = P::zero();
            let mut power = P::constant(ONE);
            let mut factorial = 1i128;
            for k in 0..=n {
                if k > 0 {
                    factorial = factorial.checked_mul(k as i128)?;
                    power = truncate(power.mul(&u)?, n);
                }
                let c = match f.as_str() {
                    "exp" => R::new(1, factorial)?,
                    "sin" | "cos" => R::new(
                        if f == "sin" {
                            [0, 1, 0, -1]
                        } else {
                            [1, 0, -1, 0]
                        }[k % 4],
                        factorial,
                    )?,
                    "ln" | "log1p" if k > 0 => R::new(if k % 2 == 1 { 1 } else { -1 }, k as i128)?,
                    "ln" | "log1p" => ZERO,
                    _ => return None,
                };
                result = result.add(&power.scale(c)?)?;
            }
            Some(result)
        }
        _ => None,
    }
}

pub(super) fn series(args: &[&str], a: &mut Answer) -> Run {
    let &[s, v, at_point, degree] = args else {
        return Err(syntax());
    };
    variable(v)?;
    let n = degree.parse::<usize>().map_err(|_| syntax())?;
    if n > 16 {
        return Err(limit());
    }
    let infinity = match at_point {
        "inf" | "infinity" | "∞" => true,
        "0" => false,
        _ => return Err(syntax()),
    };
    let e = exact_input(s)?;
    let (numerator, denominator) = match e {
        Expr::Div(p, q) => (*p, *q),
        other => (other, Expr::Num(1.)),
    };
    let unsupported = || missing("Bu merkezde kesin seri kurulamıyor".into());
    let d = P::from_expr(&denominator, v).ok_or_else(unsupported)?;
    if d.is_zero() {
        return Err(fail(Reason::Domain, "Sıfır payda"));
    }
    let (p, d, shift) = if infinity {
        let p = P::from_expr(&numerator, v).ok_or_else(unsupported)?;
        let shift = d.degree() as i32 - p.degree() as i32;
        let reverse = |p: P| P::from_coeffs(p.coeffs.into_iter().rev().collect());
        (reverse(p), reverse(d), shift)
    } else {
        let pole = d
            .coeffs
            .iter()
            .position(|x| !x.is_zero())
            .ok_or_else(syntax)?;
        if pole > 16 {
            return Err(limit());
        }
        let p = jet(&numerator, v, n + pole).ok_or_else(unsupported)?;
        (p, P::from_coeffs(d.coeffs[pole..].to_vec()), -(pole as i32))
    };
    if shift < -32 {
        return Err(limit());
    }
    let mut terms = vec![];
    if shift <= n as i32 {
        let series = quotient(&p, &d, (n as i32 - shift) as usize).ok_or_else(limit)?;
        for (i, &c) in series.coeffs.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let power = (i as i32 + shift) * if infinity { -1 } else { 1 };
            a.components.push(vec![power.to_string(), c.to_string()]);
            let value = rm::poly::rational_to_expr(c);
            let x = Expr::Var(v.into());
            let monomial = if power == 1 {
                x
            } else {
                Expr::Pow(Box::new(x), Box::new(Expr::Num(power as f64)))
            };
            terms.push(if power == 0 {
                value
            } else if c == ONE {
                monomial
            } else {
                Expr::Mul(Box::new(value), Box::new(monomial))
            });
        }
    }
    let sum = terms
        .into_iter()
        .reduce(|x, y| Expr::Add(Box::new(x), Box::new(y)))
        .unwrap_or(Expr::Num(0.));
    let order = (n as i32 + 1) * if infinity { -1 } else { 1 };
    a.variable = v.into();
    a.condition(format!("{v} → {at_point}"));
    a.step("Kesin katsayılarla kesilmiş seri ve biçimsel bölme");
    a.form = Some(SolutionForm::Series);
    a.success(
        format!("{} + O({v}^{{{order}}})", tex(&sum)),
        Evidence::Exact,
    );
    Ok(())
}
