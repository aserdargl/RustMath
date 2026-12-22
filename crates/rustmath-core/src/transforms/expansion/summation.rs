//! Precision path for finite sums of gated polynomial/exponential terms.
//! Evaluate the actual AST (not the original transform). In particular,
//! computing u^k and k! as separate doubles can overflow even when their
//! quotient is tiny. A compensated f64 sum alone cannot fix that.
use super::{Expr, JUMP, LIMIT, MAX_DELAYS, coefficients::weighted};
use crate::cas::{CmpOp, Condition};
use crate::{BigFloat, BigInt, BigRational as Big, eval_exact_big_rational as exact};
use Expr::*;
use std::collections::HashMap;

type Bindings = HashMap<String, Big>;

// No reduction is needed for the final conversion to a decimal. Avoid
// the large gcd between (t-a)^n and n! in every term.
fn coefficient(e: &Expr, vars: &Bindings) -> Option<Big> {
    match e {
        Mul(a, b) => {
            let x = coefficient(a, vars)?;
            let y = coefficient(b, vars)?;
            Some(Big {
                num: x.num * y.num,
                den: x.den * y.den,
            })
        }
        Div(a, b) if matches!(&**b, Factorial(_)) => {
            let x = exact(a, vars)?;
            let y = exact(b, vars)?;
            Some(Big {
                num: x.num,
                den: x.den * y.num,
            })
        }
        _ => exact(e, vars),
    }
}

fn weight(e: &Expr, vars: &Bindings) -> Option<Result<BigFloat, String>> {
    if let Add(a, b) = e {
        let x = weight(a, vars)?;
        let y = weight(b, vars)?;
        return Some(x.and_then(|v| y.map(|w| v.add(&w))));
    }
    let (c, x) = if let Mul(c, b) = e
        && let Call(f, x) = &**b
        && f == "exp"
    {
        (coefficient(c, vars)?, exact(x, vars)?)
    } else {
        (coefficient(e, vars)?, Big::from_int(BigInt::zero()))
    };
    Some(weighted(&c, &x).map_err(str::to_owned))
}

fn term(e: &Expr, vars: &Bindings) -> Option<Result<BigFloat, String>> {
    match e {
        Add(a, b) => {
            let x = term(a, vars)?;
            let y = term(b, vars)?;
            Some(x.and_then(|v| y.map(|w| v.add(&w))))
        }
        Mul(a, b)
            if let Call(f, u) = &**a
                && f == "heaviside" =>
        {
            let y = weight(b, vars)?;
            let active = exact(u, vars)?.signum() >= 0;
            Some(y.map(|v| if active { v } else { BigFloat::zero(52) }))
        }
        Piecewise(rows)
            if let [
                (value, Condition::Compare(u, CmpOp::Gt, z)),
                (Num(0.), other),
            ] = rows.as_slice()
                && matches!(&**z, Num(0.)) =>
        {
            let (negative, continuous) = match other {
                Condition::Or(l, r)
                    if let Condition::Compare(k, CmpOp::Gt, b) = &**r
                        && b == z =>
                {
                    (l.as_ref(), exact(k, vars)?.signum() > 0)
                }
                _ => (other, false),
            };
            if !matches!(negative,Condition::Compare(v,CmpOp::Lt,b) if v==u && b==z) {
                return None;
            }
            let dt = exact(u, vars)?;
            if !continuous
                && let Sub(t, _) = &**u
                && dt.to_f64().abs() <= 32. * f64::EPSILON * exact(t, vars)?.to_f64().abs()
            {
                return Some(Err(JUMP.into()));
            }
            match dt.signum() {
                1 => weight(value, vars),
                0 if !continuous => Some(Err(JUMP.into())),
                _ => Some(Ok(BigFloat::zero(52))),
            }
        }
        _ => None,
    }
}

pub(crate) fn gated_sum(
    var: &str,
    end: &Expr,
    body: &Expr,
    vars: &HashMap<String, f64>,
) -> Option<Result<f64, String>> {
    if !matches!(end,Call(name,_) if name=="ceil") {
        return None;
    }
    let mut values = vars
        .iter()
        .map(|(k, &v)| Some((k.clone(), Big::from_f64_exact(v)?)))
        .collect::<Option<Bindings>>()?;
    let n = exact(end, &values)?.num.to_i128()?;
    if n < 0 || n > MAX_DELAYS as i128 {
        return None;
    }
    let mut sum = BigFloat::zero(52);
    for k in 0..=n {
        values.insert(var.into(), Big::from_int(BigInt::from_i128(k)));
        match term(body, &values)? {
            Ok(v) => sum = sum.add(&v),
            Err(e) => return Some(Err(e)),
        }
    }
    let v = sum.to_f64();
    Some(if v.is_finite() {
        Ok(v)
    } else {
        Err(LIMIT.into())
    })
}
