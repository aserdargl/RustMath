//! Exact truncated series in h=x-center. A quotient is analytic if its
//! numerator vanishes to at least the order of its denominator.
use super::*;
use crate::Rational as Q;
use crate::poly::UniPoly as P;
use Expr::*;

fn coeff(p: &P, i: usize) -> Q {
    p.coeffs.get(i).copied().unwrap_or(Q::from_int(0))
}

fn jet(e: &Expr, x: &str, c: Q, n: usize) -> Option<P> {
    let int = Q::from_int;
    let trunc = |mut p: P| {
        p.coeffs.truncate(n + 1);
        P::from_coeffs(p.coeffs)
    };
    let expand = |a| jet(a, x, c, n);
    let (name, arg) = match e {
        Var(v) if v == x => return Some(P::from_coeffs(vec![c, int(1)])),
        Neg(a) => return expand(a)?.scale(int(-1)),
        Add(a, b) => return expand(a)?.add(&expand(b)?),
        Sub(a, b) => return expand(a)?.sub(&expand(b)?),
        Mul(a, b) => return Some(trunc(expand(a)?.mul(&expand(b)?)?)),
        Div(a, b) => return divide(&expand(a)?, &expand(b)?, 0, n),
        Pow(a, b) if matches!(&**a,Var(v) if v=="e") => ("exp", b),
        Pow(a, b) => {
            let k = crate::eval_exact_rational(b, &Default::default())?;
            if !k.is_integer() || !(0..=32).contains(&k.num) {
                return None;
            }
            let mut p = P::constant(int(1));
            let u = expand(a)?;
            for _ in 0..k.num {
                p = trunc(p.mul(&u)?);
            }
            return Some(p);
        }
        Call(f, a) => (f.as_str(), a),
        _ => {
            return Some(P::constant(crate::eval_exact_rational(
                e,
                &Default::default(),
            )?));
        }
    };
    let mut u = expand(arg)?;
    if name == "ln" {
        u = u.sub(&P::constant(int(1)))?;
    }
    if !coeff(&u, 0).is_zero() {
        return None;
    }
    let mut out = P::zero();
    let mut power = P::constant(int(1));
    let mut inv_fact = int(1);
    for j in 0..=n {
        if j > 0 {
            power = trunc(power.mul(&u)?);
            if power.is_zero() {
                break;
            }
            if name != "ln" {
                inv_fact = (inv_fact / int(j as i128))?;
            }
        }
        let k = match name {
            "exp" => inv_fact,
            "cos" if j % 2 == 0 => {
                if j % 4 == 0 {
                    inv_fact
                } else {
                    -inv_fact
                }
            }
            "sin" if j % 2 == 1 => {
                if j % 4 == 1 {
                    inv_fact
                } else {
                    -inv_fact
                }
            }
            "ln" if j > 0 => Q::new(if j % 2 == 1 { 1 } else { -1 }, j as i128)?,
            "ln" | "sin" | "cos" => continue,
            _ => return None,
        };
        out = out.add(&power.scale(k)?)?;
    }
    Some(out)
}

fn divide(a: &P, b: &P, shift: usize, n: usize) -> Option<P> {
    let mut q = vec![];
    for i in 0..=n {
        let mut t = coeff(a, i + shift);
        for (j, &k) in q.iter().enumerate() {
            t = (t - (k * coeff(b, shift + i - j))?)?;
        }
        q.push((t / coeff(b, shift))?);
    }
    Some(P::from_coeffs(q))
}

pub(super) fn quotient(e: &Expr, x: &str, center: f64, n: usize) -> Option<Expr> {
    let Div(a, b) = e else {
        return None;
    };
    if n > 30 || !super::limits::within_budget(e) {
        return None;
    }
    let c = Q::from_f64_exact(center)?;
    let order = jet(b, x, c, 8)?.coeffs.iter().position(|v| !v.is_zero())?;
    if order == 0 {
        return None;
    }
    let u = jet(a, x, c, n + order)?;
    if u.coeffs.iter().take(order).any(|v| !v.is_zero()) {
        return None;
    }
    let q = divide(&u, &jet(b, x, c, n + order)?, order, n)?.to_expr(x);
    if center == 0. {
        Some(q)
    } else {
        Some(substitute(
            &q,
            x,
            &Sub(Box::new(Var(x.into())), Box::new(Num(center))),
        ))
    }
}
