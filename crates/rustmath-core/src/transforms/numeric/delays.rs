//! Isolate a geometric series in a pure delay before contour inversion.
//! This removes a whole vertical lattice of poles at once.
use super::{Expr, InverseLaplaceEstimate, checked, eval_const_real, polynomial};
use Expr::*;

pub(super) struct Train {
    pub(super) residual: Expr,
    spacing: f64,
    ratio: f64,
}

// c * exp(-a*s + b). Only real scalar multipliers enter the ratio.
fn delayed(e: &Expr, s: &str) -> Option<(f64, f64)> {
    let (weight, child) = match e {
        Neg(a) => (-1., a),
        Mul(a, b) if eval_const_real(a).is_some() => (eval_const_real(a)?, b),
        Mul(a, b) => (eval_const_real(b)?, a),
        Div(a, b) => (eval_const_real(b)?.recip(), a),
        Call(f, a) if f == "exp" => {
            let p = polynomial(a, s)?;
            if p.degree() != 1 || p.leading_coeff() >= 0. {
                return None;
            }
            return Some((-p.leading_coeff(), p.coeffs[0].exp()));
        }
        _ => return None,
    };
    let (d, c) = delayed(child, s)?;
    Some((d, c * weight))
}

// Also recognize a distributed product H(s) + H(s) c exp(-d s).
// Keep the entire H(s) in the residual for pole and decay analysis.
fn pair(plain: &Expr, shifted: &Expr, s: &str) -> Option<(f64, f64)> {
    if let Some(c) = eval_const_real(plain) {
        let (delay, weight) = delayed(shifted, s)?;
        return Some((delay, weight / c));
    }
    if let Mul(a, b) = shifted {
        if a.as_ref() == plain {
            return delayed(b, s);
        }
        if b.as_ref() == plain {
            return delayed(a, s);
        }
    }
    None
}

// Replace just one denominator A+B exp(-d s) by A. A second, unresolved
// delay in the residual must still pass the ordinary singularity checks.
pub(super) fn extract(e: &Expr, s: &str) -> Option<Train> {
    fn visit(e: &Expr, s: &str, inverse: bool) -> Option<Train> {
        match e {
            Add(a, b) | Sub(a, b) if inverse => {
                let minus = matches!(e, Sub(..));
                let (residual, (spacing, weight)) = if let Some(p) = pair(a, b, s) {
                    (a.as_ref().clone(), p)
                } else {
                    (
                        if minus {
                            Neg(b.clone())
                        } else {
                            b.as_ref().clone()
                        },
                        pair(b, a, s)?,
                    )
                };
                let ratio = if minus { weight } else { -weight };
                if !ratio.is_finite() || ratio == 0. {
                    return None;
                }
                Some(Train {
                    residual,
                    spacing,
                    ratio,
                })
            }
            Mul(a, b) | Div(a, b) => {
                let join = if matches!(e, Mul(..)) { Mul } else { Div };
                if let Some(mut train) = visit(a, s, inverse) {
                    train.residual = join(Box::new(train.residual), b.clone());
                    return Some(train);
                }
                let mut train = visit(b, s, inverse ^ matches!(e, Div(..)))?;
                train.residual = join(a.clone(), Box::new(train.residual));
                Some(train)
            }
            Neg(a) => {
                let mut train = visit(a, s, inverse)?;
                train.residual = Neg(Box::new(train.residual));
                Some(train)
            }
            Pow(a, b) if eval_const_real(b) == Some(-1.) => {
                let mut train = visit(a, s, !inverse)?;
                train.residual = Div(Box::new(Num(1.)), Box::new(train.residual));
                Some(train)
            }
            _ => None,
        }
    }
    visit(e, s, false)
}

impl Train {
    pub(super) fn sum(
        &self,
        t: f64,
        mut at: impl FnMut(f64) -> Result<InverseLaplaceEstimate, String>,
    ) -> Result<InverseLaplaceEstimate, String> {
        // In a sufficiently far right half-plane the reciprocal expands
        // absolutely. Causality makes the sum EXACTLY finite at fixed t.
        // Treat times indistinguishable from a jump as unresolved.
        let count = t / self.spacing;
        if !count.is_finite() || count >= 4096. {
            return Err("Gecikme serisi işlem sınırını aşıyor".into());
        }
        if (count - count.round()).abs() <= 32. * f64::EPSILON * count.max(1.) {
            return Err("Gecikme serisinin sıçrama noktasında değer belirsiz".into());
        }
        let (mut total, mut correction, mut error, mut weight) = (0., 0., 0., 1.0_f64);
        for j in 0..=count.floor() as usize {
            let dt = (-self.spacing).mul_add(j as f64, t);
            if dt <= 0. || !weight.is_finite() || weight == 0. {
                return Err("Gecikme serisinde sayısal sınır aşıldı".into());
            }
            let v = at(dt)?;
            let term = weight * v.value;
            error += weight.abs() * v.error_estimate + (j as f64 + 4.) * f64::EPSILON * term.abs();
            let next = term - correction;
            let sum = total + next;
            correction = (sum - total) - next;
            total = sum;
            weight *= self.ratio;
        }
        checked(total, error)
    }
}
