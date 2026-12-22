//! Structural linearity check shared by the differential system and PDE solvers.
use crate::cas::{Expr, collect_vars, simplify};
use std::collections::BTreeSet;

/// Return coefficients and remainder, rejecting products and denominators in the unknowns
/// before simplification. Absent terms are kept separate from zero coefficients:
/// differentiating 1/t times y with respect to x needlessly introduces 0/t.
pub(crate) fn decompose(e: &Expr, names: &[String]) -> Result<(Vec<Expr>, Expr), String> {
    fn linear(e: &Expr, names: &[String]) -> Option<Vec<Option<Expr>>> {
        use Expr::*;
        let n = names.len();
        let mut row = vec![None; n + 1];
        let neg = |a| Neg(Box::new(a));
        match e {
            Var(v) => {
                if let Some(i) = names.iter().position(|u| u == v) {
                    row[i] = Some(Num(1.))
                } else {
                    row[n] = Some(e.clone())
                }
            }
            Neg(a) => return Some(linear(a, names)?.into_iter().map(|c| c.map(neg)).collect()),
            Add(a, b) | Sub(a, b) => {
                row = linear(a, names)?;
                for (c, d) in row.iter_mut().zip(linear(b, names)?) {
                    if let Some(d) = d {
                        let y = if matches!(e, Sub(..)) { neg(d) } else { d };
                        *c = Some(if let Some(x) = c.take() {
                            Add(Box::new(x), Box::new(y))
                        } else {
                            y
                        });
                    }
                }
            }
            Mul(a, b) | Div(a, b) => {
                let mut left = linear(a, names)?;
                let mut right = linear(b, names)?;
                let divide = matches!(e, Div(..));
                if right[..n].iter().any(Option::is_some) {
                    if divide || left[..n].iter().any(Option::is_some) {
                        return None;
                    }
                    std::mem::swap(&mut left, &mut right);
                }
                let scalar = right[n].take()?;
                for (c, x) in row.iter_mut().zip(left) {
                    if let Some(x) = x {
                        *c = Some(if divide {
                            Div(Box::new(x), Box::new(scalar.clone()))
                        } else {
                            Mul(Box::new(scalar.clone()), Box::new(x))
                        });
                    }
                }
            }
            _ => {
                let mut vars = BTreeSet::new();
                collect_vars(e, &mut vars);
                if names.iter().any(|v| vars.contains(v)) {
                    return None;
                }
                row[n] = Some(e.clone());
            }
        }
        Some(row)
    }
    let mut row = linear(e, names)
        .ok_or("Bilinmeyenler ve türevleri doğrusal olmalı.")?
        .iter()
        .map(|v| v.as_ref().map_or(Expr::Num(0.), simplify))
        .collect::<Vec<_>>();
    let rest = row.pop().unwrap();
    Ok((row, rest))
}

/// Cofactor expansion for the small symbolic matrices (order at most four)
/// in scalar elimination and correlated Gaussian propagation.
pub(crate) fn determinant(a: &[Vec<Expr>]) -> Expr {
    use Expr::*;
    if a.len() == 1 {
        return a[0][0].clone();
    }
    let terms = a[0]
        .iter()
        .enumerate()
        .filter(|(_, e)| !matches!(e, Num(0.)))
        .map(|(j, e)| Mul(Box::new(e.clone()), Box::new(cofactor(a, 0, j))));
    simplify(&terms.fold(Num(0.), |s, x| Add(Box::new(s), Box::new(x))))
}

/// Signed minor of entry (i,j).
pub(crate) fn cofactor(a: &[Vec<Expr>], i: usize, j: usize) -> Expr {
    let minor = a
        .iter()
        .enumerate()
        .filter(|(k, _)| *k != i)
        .map(|(_, r)| {
            let mut row = r.clone();
            row.remove(j);
            row
        })
        .collect::<Vec<_>>();
    let d = determinant(&minor);
    if (i + j).is_multiple_of(2) {
        d
    } else {
        Expr::Neg(Box::new(d))
    }
}
