//! Real rendering of some algebraic constant residues left by RT. Only
//! invoked for square-free proper fractions over Q in the base variable.
//! Branch decisions use exact discriminants, never approximate roots.
use super::*;

fn square(x: Expr) -> Expr {
    power(x, num(2))
}
fn half(x: Expr) -> Expr {
    over(x, num(2))
}
fn sqrt(x: Expr) -> Expr {
    call("sqrt", x)
}
fn at(t: &Tower, p: &P, x: &Expr) -> Result<Expr> {
    p.0.iter()
        .rev()
        .try_fold(num(0), |a, c| Ok(plus(times(a, x.clone()), t.real(c)?)))
}

// Integrate (a x + b)/((x+u)^2+d). The sign of d is known exactly.
fn quadratic(x: Expr, a: Expr, b: Expr, u: Expr, d_abs: Expr, positive: bool) -> Expr {
    let v = plus(x, u.clone());
    let w = sqrt(d_abs.clone());
    let (den, part) = if positive {
        (
            plus(square(v.clone()), d_abs),
            over(call("arctan", over(v, w.clone())), w),
        )
    } else {
        (
            minus(square(v.clone()), d_abs),
            over(
                log_abs(over(minus(v.clone(), w.clone()), plus(v, w.clone()))),
                times(num(2), w),
            ),
        )
    };
    plus(
        times(half(a.clone()), log_abs(den)),
        times(minus(b, times(a, u)), part),
    )
}

// The completed square may change sign under specialization. Both
// branches are real primitives on each component of the input domain.
pub(super) fn parameter_pair(t: &Tower, n: &P, b: &P) -> Result<Expr> {
    use crate::{CmpOp, Condition};
    for v in n.0.iter().chain(&b.0) {
        if t.pair(v)?.1 != num(0) {
            return Err("İkinci derece katsayıları gerçel değil".into());
        }
    }
    let u = b.at(1).div(&int(2))?;
    let d = b.at(0).sub(&u.pow(2)?)?;
    if d.is_zero() {
        return Err("Çakışan kökler".into());
    }
    let branch = |positive: bool| -> Result<Expr> {
        Ok(quadratic(
            t.step(t.base).symbol.clone(),
            t.real(&n.at(1))?,
            t.real(&n.at(0))?,
            t.real(&u)?,
            t.real(&if positive { d.clone() } else { d.neg() })?,
            positive,
        ))
    };
    if let Some(q) = d.as_q() {
        return branch(q.signum() > 0);
    }
    let delta = t.real(&d)?;
    if matches!(&delta,Expr::Pow(_,b) if **b==num(2)) {
        return branch(true);
    }
    let cond = |op| Condition::Compare(Box::new(delta.clone()), op, Box::new(num(0)));
    Ok(Expr::Piecewise(vec![
        (branch(true)?, cond(CmpOp::Gt)),
        (branch(false)?, cond(CmpOp::Lt)),
    ]))
}

pub(super) fn cubic(t: &Tower, n: &P, b: &P) -> Result<Expr> {
    let shift = b.at(2).div(&int(3))?;
    let p = b.at(1).div(&int(3))?.sub(&shift.pow(2)?)?;
    let q = b.eval(&shift.neg())?.div(&int(2))?;
    let delta = q.pow(2)?.add(&p.pow(3)?)?;
    let sign = delta.as_q().ok_or(LIMIT)?.signum();
    let root = if sign > 0 {
        let rad = sqrt_expr(delta.as_q().ok_or(LIMIT)?);
        let m = t.real(&q.neg())?;
        plus(
            call("cbrt", plus(m.clone(), rad.clone())),
            call("cbrt", minus(m, rad)),
        )
    } else if sign < 0 {
        // Three distinct real roots. One real root suffices to split b.
        let radius = sqrt_expr(p.neg().as_q().ok_or(LIMIT)?);
        let cos = over(t.real(&q.neg())?, power(radius.clone(), num(3)));
        times(
            times(num(2), radius),
            call("cos", over(call("arccos", cos), num(3))),
        )
    } else {
        return Err("Kübik payda kare-serbest değil".into());
    };
    let s = minus(root, t.real(&shift)?);
    let x = t.step(t.base).symbol.clone();
    let residue = over(at(t, n, &s)?, at(t, &b.partial()?, &s)?);
    // b=(x-s)(x²+kx+d). Subtract the real root's partial fraction.
    let k = plus(t.real(&b.at(2))?, s.clone());
    let d = plus(t.real(&b.at(1))?, times(k.clone(), s.clone()));
    let a = minus(t.real(&n.at(2))?, residue.clone());
    let c = plus(
        minus(t.real(&n.at(1))?, times(residue.clone(), k.clone())),
        times(a.clone(), s.clone()),
    );
    let u = half(k);
    let disc = minus(d, square(u.clone()));
    let quad = quadratic(
        x.clone(),
        a,
        c,
        u,
        if sign > 0 { disc } else { neg(disc) },
        sign > 0,
    );
    Ok(plus(times(residue, log_abs(minus(x, s))), quad))
}

pub(super) fn biquadratic(t: &Tower, n: &P, b: &P) -> Result<Expr> {
    let x = t.step(t.base).symbol.clone();
    let (c, d) = (b.at(2), b.at(0));
    let delta = c.pow(2)?.sub(&d.mul(&int(4))?)?;
    let sign = delta.as_q().ok_or(LIMIT)?.signum();
    let (a0, a1, a2, a3) = (
        t.real(&n.at(0))?,
        t.real(&n.at(1))?,
        t.real(&n.at(2))?,
        t.real(&n.at(3))?,
    );
    if sign > 0 {
        // (x²+u)(x²+v), u>v. Determine signs by the product and sum.
        let diff = sqrt_expr(delta.as_q().ok_or(LIMIT)?);
        let u = half(plus(t.real(&c)?, diff.clone()));
        let v = half(minus(t.real(&c)?, diff.clone()));
        let a = over(minus(times(a3.clone(), u.clone()), a1), diff.clone());
        let k = over(minus(times(a2.clone(), u.clone()), a0), diff);
        let mixed = d.as_q().ok_or(LIMIT)?.signum() < 0;
        let both = c.as_q().ok_or(LIMIT)?.signum() > 0;
        let pos_u = mixed || both;
        let pos_v = !mixed && both;
        return Ok(plus(
            quadratic(
                x.clone(),
                a.clone(),
                k.clone(),
                num(0),
                if pos_u { u } else { neg(u) },
                pos_u,
            ),
            quadratic(
                x,
                minus(a3, a),
                minus(a2, k),
                num(0),
                if pos_v { v } else { neg(v) },
                pos_v,
            ),
        ));
    }
    if sign == 0 {
        return Err("Dördüncü derece payda kare-serbest değil".into());
    }
    // (x²+h x+y)(x²-h x+y), both positive, y=sqrt(d).
    let y = sqrt_expr(d.as_q().ok_or(LIMIT)?);
    let h = sqrt(minus(times(num(2), y.clone()), t.real(&c)?));
    let k = over(a0, y.clone());
    let da = over(minus(a2, k.clone()), h.clone());
    let db = over(minus(a1, times(a3.clone(), y.clone())), h.clone());
    let u = half(h);
    let disc = minus(y, square(u.clone()));
    Ok(plus(
        quadratic(
            x.clone(),
            half(minus(a3.clone(), da.clone())),
            half(minus(k.clone(), db.clone())),
            u.clone(),
            disc.clone(),
            true,
        ),
        quadratic(x, half(plus(a3, da)), half(plus(k, db)), neg(u), disc, true),
    ))
}
