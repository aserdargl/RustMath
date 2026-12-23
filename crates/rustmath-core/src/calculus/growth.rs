//! Leading monomials at positive infinity, ordered by their logarithms.
use super::LimitResult;
use crate::cas::Expr;
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::{Rational as Q, eval_exact_rational};
use std::collections::HashMap;

// x^(a x) exp(b x) x^c log(x)^d log(log(x))^e
type Order = [Q; 5];
fn zero() -> Order {
    [Q::from_int(0); 5]
}
struct Term {
    order: Order,
    coefficient: Option<Q>,
    sign: i128,
}

impl Term {
    fn unit(i: usize, power: Q) -> Self {
        let mut order = zero();
        order[i] = power;
        Self {
            order,
            coefficient: Some(Q::from_int(1)),
            sign: 1,
        }
    }
    fn negate(mut self) -> Option<Self> {
        self.sign *= -1;
        self.coefficient = match self.coefficient {
            Some(c) => Some((Q::from_int(0) - c)?),
            None => None,
        };
        Some(self)
    }
}

fn lead(e: &Expr, x: &str) -> Option<Term> {
    use Expr::*;
    let var = |e: &Expr| matches!(e,Var(v) if v==x);
    let int = Q::from_int;
    let exact = |e| eval_exact_rational(e, &HashMap::new());
    match e {
        Var(v) if v == x => Some(Term::unit(2, int(1))),
        Neg(a) => lead(a, x)?.negate(),
        Add(a, b) | Sub(a, b) => {
            let l = lead(a, x)?;
            let r = lead(b, x)?;
            let r = if matches!(e, Sub(..)) { r.negate()? } else { r };
            match l.order.cmp(&r.order) {
                std::cmp::Ordering::Greater => Some(l),
                std::cmp::Ordering::Less => Some(r),
                std::cmp::Ordering::Equal => {
                    let c = (l.coefficient? + r.coefficient?)?;
                    // Cancellation requires lower order terms.
                    (!c.is_zero()).then_some(Term {
                        order: l.order,
                        coefficient: Some(c),
                        sign: c.num.signum(),
                    })
                }
            }
        }
        Div(a, b) | Mul(a, b) => {
            let mut l = lead(a, x)?;
            let r = lead(b, x)?;
            let divide = matches!(e, Div(..));
            for (v, w) in l.order.iter_mut().zip(r.order) {
                *v = if divide { (*v - w)? } else { (*v + w)? };
            }
            l.coefficient = l
                .coefficient
                .zip(r.coefficient)
                .and_then(|(a, b)| if divide { a / b } else { a * b });
            l.sign *= r.sign;
            Some(l)
        }
        Factorial(a) if var(a) => {
            // Stirling, with the irrational multiplier left unspecified.
            let mut t = Term::unit(0, int(1));
            t.order[1] = int(-1);
            t.order[2] = Q::new(1, 2)?;
            t.coefficient = None;
            Some(t)
        }
        Pow(a, b) if var(a) && var(b) => Some(Term::unit(0, int(1))),
        Pow(a, b) if var(a) => Some(Term::unit(2, exact(b)?)),
        Pow(a, b) if matches!(&**a,Var(v) if v=="e") => exponential(b, x),
        Call(f, a) if f == "exp" => exponential(a, x),
        Call(f, a) if var(a) && matches!(f.as_str(), "sqrt" | "cbrt") => {
            Some(Term::unit(2, Q::new(1, if f == "sqrt" { 2 } else { 3 })?))
        }
        Call(f, a) if f == "ln" => {
            let t = lead(a, x)?;
            if t.sign < 0 || t.order[..2] != zero()[..2] {
                return None;
            }
            let i = t.order.iter().position(|p| !p.is_zero())?;
            if i >= 4 {
                return None;
            }
            let mut u = Term::unit(i + 1, int(1));
            u.coefficient = Some(t.order[i]);
            u.sign = t.order[i].num.signum();
            Some(u)
        }
        Num(_) | ExactInt(_) => {
            let c = exact(e)?;
            (!c.is_zero()).then_some(Term {
                order: zero(),
                coefficient: Some(c),
                sign: c.num.signum(),
            })
        }
        _ => None,
    }
}

fn exponential(a: &Expr, x: &str) -> Option<Term> {
    let p = UniPoly::from_expr(a, x)?;
    (p.degree() == 1 && p.coeffs[0].is_zero()).then(|| Term::unit(1, p.coeffs[1]))
}

pub(super) fn positive_infinity(e: &Expr, x: &str) -> Option<LimitResult> {
    use Expr::*;
    if let Div(a, b) = e
        && let Factorial(v) = &**b
        && let Pow(base, p) = &**a
        && matches!(&**v,Var(s) if s==x)
        && p == v
        && matches!(&**base,Num(c) if c.is_finite() && *c>0.)
    {
        return Some(LimitResult::Symbolic(Num(0.)));
    }
    // (x^n + c x^(n-1) + ... )^(1/n) - x = c/n + O(1/x).
    if let Sub(a, b) = e
        && matches!(&**b,Var(v) if v==x)
    {
        let (body, n) = match &**a {
            Call(f, u) if f == "sqrt" || f == "cbrt" => (u, if f == "sqrt" { 2 } else { 3 }),
            Pow(u, p) => {
                let q = eval_exact_rational(p, &HashMap::new())?;
                if q.num != 1 || !(2..=64).contains(&q.den) {
                    return None;
                }
                (u, q.den as usize)
            }
            _ => return None,
        };
        let p = UniPoly::from_expr(body, x)?;
        if p.degree() == n && p.leading_coeff() == Q::from_int(1) {
            let c = (p.coeffs[n - 1] / Q::from_int(n as i128))?;
            return Some(LimitResult::Symbolic(rational_to_expr(c)));
        }
    }
    let t = lead(e, x)?;
    Some(if t.order < zero() {
        LimitResult::Symbolic(Num(0.))
    } else if t.order == zero() {
        LimitResult::Symbolic(rational_to_expr(t.coefficient?))
    } else if t.sign > 0 {
        LimitResult::PosInfinity
    } else {
        LimitResult::NegInfinity
    })
}
