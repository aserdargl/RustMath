//! Exact Taylor coefficients by power-series arithmetic.
//!
//! Repeated differentiation grows the expression exponentially (`tan`, `exp(sin(x))`); the
//! recurrences here need `O(n^2)` rational operations per node. Only expansions whose
//! coefficients are all rational are handled, everything else returns `None`.
use std::collections::HashMap;

use super::contains_var_calc;
use crate::cas::Expr;
use crate::{BigInt, BigRational};

type Q = BigRational;

fn int(n: i64) -> Q {
    Q::from_int(BigInt::from_i64(n))
}

/// Coefficients of `h^0 ..= h^n` of `e(center + h)`.
pub(super) fn coefficients(e: &Expr, var: &str, center: f64, n: usize) -> Option<Vec<Q>> {
    let center = Q::from_f64_exact(center)?;
    jet(e, var, &center, n)
}

fn jet(e: &Expr, x: &str, c: &Q, n: usize) -> Option<Vec<Q>> {
    if !contains_var_calc(e, x) {
        let mut out = vec![int(0); n + 1];
        out[0] = crate::eval_exact_big_rational(e, &HashMap::new())?;
        return Some(out);
    }
    let sub = |a: &Expr| jet(a, x, c, n);
    match e {
        Expr::Var(_) => {
            let mut out = vec![int(0); n + 1];
            out[0] = c.clone();
            if n > 0 {
                out[1] = int(1);
            }
            Some(out)
        }
        Expr::Neg(a) => Some(sub(a)?.into_iter().map(|v| -v).collect()),
        Expr::Add(a, b) => Some(sub(a)?.into_iter().zip(sub(b)?).map(|(p, q)| p + q).collect()),
        Expr::Sub(a, b) => Some(sub(a)?.into_iter().zip(sub(b)?).map(|(p, q)| p - q).collect()),
        Expr::Mul(a, b) => Some(mul(&sub(a)?, &sub(b)?)),
        Expr::Div(a, b) => div(&sub(a)?, &sub(b)?),
        Expr::Pow(a, b) if matches!(&**a, Expr::Var(v) if v == "e" && x != "e") => exp(&sub(b)?),
        Expr::Pow(a, b) if !contains_var_calc(b, x) => {
            power(&sub(a)?, &crate::eval_exact_big_rational(b, &HashMap::new())?)
        }
        Expr::Call(f, a) => call(f, &sub(a)?),
        _ => None,
    }
}

fn mul(a: &[Q], b: &[Q]) -> Vec<Q> {
    (0..a.len())
        .map(|i| {
            (0..=i).filter(|&k| !a[k].is_zero() && !b[i - k].is_zero()).fold(int(0), |acc, k| acc + a[k].clone() * b[i - k].clone())
        })
        .collect()
}

fn div(a: &[Q], b: &[Q]) -> Option<Vec<Q>> {
    if b[0].is_zero() {
        return None;
    }
    let mut q: Vec<Q> = Vec::with_capacity(a.len());
    for i in 0..a.len() {
        let mut t = a[i].clone();
        for k in 0..i {
            t = t - q[k].clone() * b[i - k].clone();
        }
        q.push((t / b[0].clone())?);
    }
    Some(q)
}

/// `h · u'`: coefficient `k u_k` at `h^k`.
fn weighted(u: &[Q]) -> Vec<Q> {
    u.iter().enumerate().map(|(k, v)| int(k as i64) * v.clone()).collect()
}

/// Series with the given `h · f'` and constant term zero.
fn integrate(w: Vec<Q>) -> Option<Vec<Q>> {
    w.into_iter().enumerate().map(|(k, v)| if k == 0 { Some(int(0)) } else { v / int(k as i64) }).collect()
}

fn exp(u: &[Q]) -> Option<Vec<Q>> {
    if !u[0].is_zero() {
        return None;
    }
    let w = weighted(u);
    let mut out = vec![int(1)];
    for i in 1..u.len() {
        let sum = (1..=i).fold(int(0), |acc, k| acc + w[k].clone() * out[i - k].clone());
        out.push((sum / int(i as i64))?);
    }
    Some(out)
}

/// `(sin u, cos u)` for `sign = -1`, `(sinh u, cosh u)` for `sign = 1`.
fn sin_cos(u: &[Q], sign: i64) -> Option<(Vec<Q>, Vec<Q>)> {
    if !u[0].is_zero() {
        return None;
    }
    let w = weighted(u);
    let (mut s, mut c) = (vec![int(0)], vec![int(1)]);
    for i in 1..u.len() {
        let conv = |v: &[Q]| (1..=i).fold(int(0), |acc, k| acc + w[k].clone() * v[i - k].clone());
        let (ds, dc) = (conv(&c), conv(&s) * int(sign));
        s.push((ds / int(i as i64))?);
        c.push((dc / int(i as i64))?);
    }
    Some((s, c))
}

fn power(u: &[Q], r: &Q) -> Option<Vec<Q>> {
    let n = u.len();
    let one = || {
        let mut v = vec![int(0); n];
        v[0] = int(1);
        v
    };
    if r.is_integer() {
        let k = r.num.to_i128()?;
        if k.abs() > 256 {
            return None;
        }
        let mut acc = one();
        for _ in 0..k.abs() {
            acc = mul(&acc, u);
        }
        return if k < 0 { div(&one(), &acc) } else { Some(acc) };
    }
    // u^r with u(0) = 1: n p_n = Σ (k r − (n − k)) u_k p_{n−k}
    if u[0] != int(1) {
        return None;
    }
    let mut p = vec![int(1)];
    for i in 1..n {
        let sum = (1..=i).fold(int(0), |acc, k| {
            acc + (int(k as i64) * r.clone() - int((i - k) as i64)) * u[k].clone() * p[i - k].clone()
        });
        p.push((sum / int(i as i64))?);
    }
    Some(p)
}

fn call(f: &str, u: &[Q]) -> Option<Vec<Q>> {
    let mut one = vec![int(0); u.len()];
    one[0] = int(1);
    let half = Q::new(BigInt::one(), BigInt::from_i64(2))?;
    // f(u) with f(0) = 0 and f'(u) = (1 + sign u²)^r
    let inverse = |sign: i64, r: &Q| -> Option<Vec<Q>> {
        if !u[0].is_zero() {
            return None;
        }
        let base: Vec<Q> = one.iter().cloned().zip(mul(u, u)).map(|(a, b)| a + int(sign) * b).collect();
        integrate(mul(&weighted(u), &power(&base, r)?))
    };
    match f {
        "exp" => exp(u),
        "ln" if u[0] == int(1) => integrate(div(&weighted(u), u)?),
        "sqrt" => power(u, &half),
        "sin" => Some(sin_cos(u, -1)?.0),
        "cos" => Some(sin_cos(u, -1)?.1),
        "tan" => sin_cos(u, -1).and_then(|(s, c)| div(&s, &c)),
        "sec" => div(&one, &sin_cos(u, -1)?.1),
        "sinh" => Some(sin_cos(u, 1)?.0),
        "cosh" => Some(sin_cos(u, 1)?.1),
        "tanh" => sin_cos(u, 1).and_then(|(s, c)| div(&s, &c)),
        "atan" | "arctan" => inverse(1, &int(-1)),
        "atanh" | "artanh" => inverse(-1, &int(-1)),
        "asin" | "arcsin" => inverse(-1, &-half),
        "asinh" | "arsinh" => inverse(1, &-half),
        _ => None,
    }
}
