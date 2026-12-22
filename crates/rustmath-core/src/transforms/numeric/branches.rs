//! Singularity locations for compositions with rational functions. Inspect
//! the actual preimages of branch points, including nonreal ones.
use super::{Bounds, Complex, Expr, polynomial_roots_complex};
use crate::{poly::UniPoly, rational::Rational};
use Expr::*;

// A bounded rational representation avoids guessing decay by probing
// F at large real s, where a constant or a distant pole could be missed.
fn ratio(e: &Expr, s: &str) -> Option<(UniPoly, UniPoly)> {
    let one = || UniPoly::constant(Rational::from_int(1));
    let (p, q) = match e {
        Neg(a) => {
            let (p, q) = ratio(a, s)?;
            (p.scale(Rational::from_int(-1))?, q)
        }
        Add(a, b) | Sub(a, b) | Mul(a, b) | Div(a, b) => {
            let (p, q) = ratio(a, s)?;
            let (r, d) = ratio(b, s)?;
            match e {
                Mul(..) => (p.mul(&r)?, q.mul(&d)?),
                Div(..) => (p.mul(&d)?, q.mul(&r)?),
                _ => {
                    let (l, r, den) = if q == d {
                        (p, r, q)
                    } else {
                        (p.mul(&d)?, r.mul(&q)?, q.mul(&d)?)
                    };
                    let num = if matches!(e, Sub(..)) {
                        l.sub(&r)?
                    } else {
                        l.add(&r)?
                    };
                    (num, den)
                }
            }
        }
        Pow(a, b) => {
            let (p, q) = ratio(a, s)?;
            let n = super::eval_const_real(b)?;
            if n.fract() != 0. || n.abs() > 32. || n.abs() * p.degree().max(q.degree()) as f64 > 32.
            {
                return None;
            }
            let k = n.abs() as u32;
            if n < 0. {
                (q.pow(k)?, p.pow(k)?)
            } else {
                (p.pow(k)?, q.pow(k)?)
            }
        }
        _ => (UniPoly::from_expr(e, s)?, one()),
    };
    (!q.is_zero() && p.degree().max(q.degree()) <= 32).then_some((p, q))
}

pub(super) fn bounded_ratio(e: &Expr, s: &str) -> bool {
    ratio(e, s).is_some_and(|(p, q)| p.degree() <= q.degree())
}

impl Bounds {
    // If approximate roots are distinct, the eigenvalues of
    // diag(r) - 1 w^T are all roots of P, where
    // w_i=P(r_i)/(leading * product_{j!=i}(r_i-r_j)).
    // Apply Gershgorin to its transpose, padding Horner residuals for
    // roundoff. Refuse unresolved clusters instead of silently discarding
    // roots. The origin needs no extra shift, so deflate exact zeros.
    pub(super) fn roots(&mut self, coeff: &[f64]) -> Option<()> {
        let start = coeff.iter().position(|&c| c != 0.)?;
        let coeff = &coeff[start..];
        let n = coeff.len() - 1;
        if n == 0 {
            return Some(());
        }
        if n > 32 || coeff.iter().any(|c| !c.is_finite()) {
            return None;
        }
        let roots = polynomial_roots_complex(coeff);
        if roots.len() != n {
            return None;
        }
        for (i, &r) in roots.iter().enumerate() {
            let mut p = Complex::ZERO;
            let mut scale = 0.;
            for &c in coeff.iter().rev() {
                p = p * r + Complex::from_real(c);
                scale = scale * r.abs() + c.abs();
            }
            let mut den = coeff[n].abs();
            for (j, &other) in roots.iter().enumerate() {
                if i != j {
                    den *= (r - other).abs()
                }
            }
            let pad = 32. * n as f64 * f64::EPSILON * scale;
            let radius = n as f64 * (p.abs() + pad) / den;
            if !r.is_finite() || !den.is_finite() || den == 0. || !radius.is_finite() {
                return None;
            }
            self.right = self.right.max(r.re + radius);
            self.frequency = self.frequency.max(r.im.abs() + radius);
        }
        Some(())
    }

    fn locate(&mut self, p: &UniPoly) -> Option<()> {
        self.roots(&p.coeffs.iter().map(|q| q.to_f64()).collect::<Vec<_>>())
    }

    pub(super) fn log_order(&mut self, e: &Expr, s: &str) -> Option<f64> {
        let (p, q) = ratio(e, s)?;
        // Poles of the argument have already been inspected recursively.
        // ln(P/Q) also branches at zeros of P. If P/Q tends to 1,
        // ln(1+v) ~ v makes the degree of P-Q essential for decay.
        self.locate(&p)?;
        let diff = p.sub(&q)?;
        if diff.is_zero() {
            return None;
        }
        Some((diff.degree() as f64 - q.degree() as f64).min(0.))
    }

    pub(super) fn log_zeros(&mut self, e: &Expr, s: &str) -> Option<()> {
        let (p, q) = ratio(e, s)?;
        self.locate(&p.sub(&q)?)
    }

    pub(super) fn atan_order(&mut self, e: &Expr, s: &str) -> Option<f64> {
        let (p, q) = ratio(e, s)?;
        // atan(P/Q) branches at P/Q = +/- i. On the real positive
        // axis it decays like P/Q only for a strictly proper argument.
        self.locate(&p.mul(&p)?.add(&q.mul(&q)?)?)?;
        Some((p.degree() as f64 - q.degree() as f64).min(0.))
    }
}
