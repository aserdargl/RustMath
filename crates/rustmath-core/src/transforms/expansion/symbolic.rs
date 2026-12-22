//! Closed forms for geometric and negative-binomial feedback in p=s-c.
//! The upper bound ceil(t/h) includes every active term. A two-branch
//! step (neither branch at zero) deliberately leaves a jump undefined.
use super::*;
use crate::cas::{CmpOp, Condition};
use crate::poly::rational_to_expr as rational;
use crate::transforms::{add_e, div_e, mul_e, pow_e, sub_e};

struct Pattern {
    spacing: Q,
    ratio: Q,
    order: usize,
    multiplicity: usize,
    second: Option<(Q, usize)>,
}

// D/D0 = (1 - ratio exp(-h s) / p^order)^multiplicity.
// Check *every* coefficient, not just the first two delays.
fn pattern(series: &Expansion) -> Option<Pattern> {
    let (&spacing, first) = series.feedback.first_key_value()?;
    let multiplicity = series.feedback.len();
    let d = series.base.degree();
    let order = d - first.degree();
    let ratio = (first.leading_coeff() / Q::from_int(multiplicity as i128))?;
    // A binomial feedback polynomial (e.g. s/(s+1)) contributes
    // a second, finite binomial sum for each delay.
    if multiplicity == 1 && series.single_pole() && series.num.len() == 1 {
        let mut lower = first.coeffs[..first.degree()]
            .iter()
            .enumerate()
            .filter(|(_, v)| !v.is_zero());
        if let Some((i, &b)) = lower.next()
            && lower.next().is_none()
        {
            return Some(Pattern {
                spacing,
                ratio,
                order,
                multiplicity,
                second: Some(((b / ratio)?, first.degree() - i)),
            });
        }
    }
    let mut weight = -ONE;
    for (i, (&a, b)) in series.feedback.iter().enumerate() {
        let j = Q::from_int((i + 1) as i128);
        weight = (((weight * (ZERO - ratio)?)? * Q::from_int((multiplicity - i) as i128))? / j)?;
        if a != (spacing * j)?
            || b.degree() + order * (i + 1) != d
            || b.leading_coeff() != weight
            || if order == 0 {
                *b != series.base.scale(weight)?
            } else {
                !series.single_pole() || b.coeffs[..b.degree()].iter().any(|v| !v.is_zero())
            }
        {
            return None;
        }
    }
    Some(Pattern {
        spacing,
        ratio,
        order,
        multiplicity,
        second: None,
    })
}

fn gated(u: Expr, weight: Expr, jump: bool, only_first: Option<&Expr>) -> Expr {
    if !jump {
        return Mul(Call("heaviside".into(), u.into()).into(), weight.into());
    }
    let compare = |v: Expr, op| Condition::Compare(v.into(), op, Num(0.).into());
    let positive = compare(u.clone(), CmpOp::Gt);
    let mut zero = compare(u, CmpOp::Lt);
    if let Some(k) = only_first {
        zero = Condition::Or(zero.into(), compare(k.clone(), CmpOp::Gt).into());
    }
    Piecewise(vec![(weight, positive), (Num(0.), zero)])
}

// Split off the finite prefix when two geometric trains of jumps
// overlap. Leaving them as independent steps would mark a cancelled
// jump undefined (e.g. (1-w)/(s*(1-w))).
fn separate_jumps(
    series: &mut Expansion,
    spacing: Q,
    ratio: Q,
    multiplicity: usize,
) -> Result<Series> {
    let mut prefix = Series::new();
    let d = series.base.degree();
    let mut pending = std::mem::take(&mut series.num);
    while let Some((a, p)) = pending.pop_first() {
        let overlap = p.degree() + 1 == d
            && pending.iter().any(|(&b, q)| {
                q.degree() + 1 == d
                    && (b - a)
                        .and_then(|gap| gap / spacing)
                        .is_some_and(|n| n.is_integer())
            });
        if !overlap {
            series.num.insert(a, p);
            continue;
        }
        if multiplicity != 1 || prefix.len() >= 32 {
            return Err(HINT);
        }
        insert(
            &mut pending,
            (a + spacing).ok_or(LIMIT)?,
            p.scale(ratio).ok_or(LIMIT)?,
        )?;
        prefix.insert(a, p);
    }
    Ok(prefix)
}

fn build(mut series: Expansion, t: &str) -> Result<Expr> {
    let d = series.base.degree();
    if series.num.values().any(|p| p.degree() >= d) {
        return Err(IMPULSE);
    }
    if series.num.is_empty() {
        return Ok(Num(0.));
    }
    let single = series.single_pole();
    let Pattern {
        spacing,
        ratio,
        order,
        multiplicity,
        second,
    } = if series.feedback.is_empty() {
        Pattern {
            spacing: ONE,
            ratio: ONE,
            order: 0,
            multiplicity: 1,
            second: None,
        }
    } else {
        pattern(&series).ok_or(HINT)?
    };
    let var = if t == "k" { "j" } else { "k" };
    let k = Var(var.into());
    let time = Var(t.into());
    let mut weight = if ratio == ONE {
        Num(1.)
    } else {
        pow_e(rational(ratio), k.clone())
    };
    if multiplicity > 1 {
        weight = mul_e(
            weight,
            CallMulti(
                "binomial".into(),
                vec![
                    add_e(k.clone(), Num((multiplicity - 1) as f64)),
                    Num((multiplicity - 1) as f64),
                ],
            ),
        );
    }
    let prefix = if series.feedback.is_empty() {
        std::mem::take(&mut series.num)
    } else if order == 0 {
        separate_jumps(&mut series, spacing, ratio, multiplicity)?
    } else {
        Series::new()
    };
    let mut terms = Vec::new();
    let mut initial = Vec::new();
    for ((a, p), repeating) in prefix
        .into_iter()
        .map(|v| (v, false))
        .chain(series.num.into_iter().map(|v| (v, true)))
    {
        let (arrival, weight, out) = if repeating {
            (
                add_e(rational(a), mul_e(rational(spacing), k.clone())),
                weight.clone(),
                &mut terms,
            )
        } else {
            (rational(a), Num(1.), &mut initial)
        };
        let u = sub_e(time.clone(), arrival);
        if !single && d > 2 {
            // A scalar train of fixed rational responses. Form the
            // entire response before testing its jump, since the
            // individual partial fractions need not start at zero.
            let mut response = Vec::new();
            for (base, m, num) in coefficients::verified_parts(&p, &series.base).ok_or(HINT)? {
                if base.degree() != 1 || num.degree() != 0 {
                    return Err(HINT);
                }
                let mut term = mul_e(weight.clone(), rational(num.coeffs[0]));
                if m > 1 {
                    let n = Num((m - 1) as f64);
                    term = mul_e(
                        term,
                        div_e(pow_e(u.clone(), n.clone()), Factorial(n.into())),
                    );
                }
                let center = (ZERO - base.coeffs[0]).ok_or(LIMIT)?;
                if !center.is_zero() {
                    let x = mul_e(rational(center), u.clone());
                    term = Mul(term.into(), Call("exp".into(), x.into()).into());
                }
                response.push(term);
            }
            let value = response
                .into_iter()
                .reduce(|a, b| Add(a.into(), b.into()))
                .ok_or(HINT)?;
            out.push(gated(u, value, p.degree() + 1 == d, None));
            continue;
        }
        for (r, &c) in p.coeffs.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let mut n = add_e(Num((d - 1 - r) as f64), mul_e(Num(order as f64), k.clone()));
            let mut term = mul_e(rational(c), weight.clone());
            let inner = if t == "j" || var == "j" { "m" } else { "j" };
            if let Some((b, step)) = second {
                let j = Var(inner.into());
                n = add_e(n, mul_e(Num(step as f64), j.clone()));
                let choose = CallMulti("binomial".into(), vec![k.clone(), j.clone()]);
                term = mul_e(term, mul_e(choose, pow_e(rational(b), j)));
            }
            if !single {
                // Geometric copies of the same shifted oscillator.
                let b = series.base.coeffs[0];
                let w = Call("sqrt".into(), rational(b.abs().ok_or(LIMIT)?).into());
                let name = match (b.num > 0, r == 0) {
                    (true, true) => "sin",
                    (true, false) => "cos",
                    (false, true) => "sinh",
                    (false, false) => "cosh",
                };
                let wave = Call(name.into(), mul_e(w.clone(), u.clone()).into());
                term = mul_e(term, if r == 0 { div_e(wave, w) } else { wave });
            } else if matches!(n, Num(1.)) {
                term = mul_e(term, u.clone());
            } else if !matches!(n, Num(0.)) {
                let power = pow_e(u.clone(), n.clone());
                term = mul_e(term, div_e(power, Factorial(n.into())));
            }
            if second.is_some() {
                term = Sum {
                    var: inner.into(),
                    start: Num(0.).into(),
                    end: k.clone().into(),
                    body: term.into(),
                };
            }
            if !series.pole.is_zero() {
                let x = mul_e(rational(series.pole), u.clone());
                term = Mul(term.into(), Call("exp".into(), x.into()).into());
            }
            let jump = r + 1 == d && (order == 0 || a != ZERO);
            out.push(gated(u.clone(), term, jump, (order > 0).then_some(&k)));
        }
    }
    let upper = Call("ceil".into(), div_e(time, rational(spacing)).into());
    if let Some(body) = terms.into_iter().reduce(|a, b| Add(a.into(), b.into())) {
        initial.push(Sum {
            var: var.into(),
            start: Num(0.).into(),
            end: upper.into(),
            body: body.into(),
        });
    }
    initial
        .into_iter()
        .reduce(|a, b| Add(a.into(), b.into()))
        .ok_or(HINT)
}

pub(in crate::transforms) fn formula(
    f: &Expr,
    s: &str,
    t: &str,
) -> Option<std::result::Result<Expr, String>> {
    let parsed = parse(f, s, None);
    let exact = parsed.is_some();
    let series = parsed
        .or_else(|| parse(f, s, Some(FINE)))?
        .and_then(Expansion::new);
    match series {
        // Preserve the table and shifting theorem for ordinary finite shifts.
        Ok(e) if e.feedback.is_empty() && !candidate(f, false) => None,
        Ok(e) if exact => Some(build(e, t).map_err(str::to_owned)),
        Ok(_) => Some(Err(HINT.into())),
        Err(err) => Some(Err(err.into())),
    }
}
