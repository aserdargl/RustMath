//! Bracket the two real inverse branches of w exp(w).
use super::{Expr, I, Z, exp, point, z};

fn branch_point(e: &Expr) -> bool {
    use Expr::*;
    let one = |a: &Expr| *a == Num(1.);
    let minus_one = |a: &Expr| *a == Num(-1.) || matches!(a,Neg(x) if one(x));
    let natural = |a: &Expr| matches!(a,Var(v) if v=="e");
    match e {
        Div(a, b) => minus_one(a) && natural(b),
        Neg(x) => match x.as_ref() {
            Div(a, b) => one(a) && natural(b),
            Call(f, a) => f == "exp" && minus_one(a),
            Pow(a, b) => natural(a) && minus_one(b),
            _ => false,
        },
        _ => false,
    }
}

pub(super) fn w(k: i64, expr: &Expr, x: &I, s: &Z) -> Option<I> {
    if !matches!(k, 0 | -1) {
        return None;
    }
    // At the shared minimum no strict sign change is possible. Recognize
    // the exact expression only, never a rounded decimal near the minimum.
    if branch_point(expr) {
        return Some(point(-s.clone()));
    }
    if k == 0 && x.norm().is_zero() {
        return Some(point(z(0)));
    }
    if k == -1 && !x.1.is_negative() {
        return None;
    }

    // Orient both residuals so the function is increasing on the bracket.
    let residual = |v: &Z| -> Option<I> {
        let a = point(v.clone());
        let r = a.mul(&exp(&a, s)?, s).add(&x.neg());
        Some(if k == 0 { r } else { r.neg() })
    };
    let minimum = -s.clone();
    let (mut l, mut h) = if k == 0 {
        if !residual(&minimum)?.1.is_negative() {
            return None;
        }
        let mut right = s.clone();
        while !residual(&right)?.0.is_positive() {
            right = right * z(2)
        }
        (minimum, right)
    } else {
        if !residual(&minimum)?.0.is_positive() {
            return None;
        }
        let mut left = -s.clone() * z(2);
        while !residual(&left)?.1.is_negative() {
            left = left * z(2)
        }
        (left, minimum)
    };
    // Every accepted endpoint has a strict interval sign. When an
    // interior sign is unresolved retain the outer bracket, including
    // its full width in the subsequent rounding check.
    while h.clone() - l.clone() > z(8) {
        let mid = floor_half(l.clone() + h.clone());
        let r = residual(&mid)?;
        if r.1.is_negative() {
            l = mid
        } else if r.0.is_positive() {
            h = mid
        } else {
            let a = floor_half(l.clone() + mid.clone());
            let b = floor_half(h.clone() + mid);
            if !residual(&a)?.1.is_negative() || !residual(&b)?.0.is_positive() {
                break;
            }
            (l, h) = (a, b)
        }
    }
    Some(I(l, h))
}

fn floor_half(v: Z) -> Z {
    super::floor(v, &z(2))
}
