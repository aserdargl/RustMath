//! Exact iterated definite integrals of polynomial integrands with polynomial bounds,
//! e.g. `∫_0^1 ∫_0^x x y dy dx = 1/8`. Anything else is left to numeric quadrature.

use crate::cas::Expr;
use crate::poly::{MultiPoly, Monomial};
use crate::Rational;

/// Polynomial value of `expr` after evaluating every (nested) definite integral in it,
/// or `None` when some integrand or bound is not a polynomial.
pub fn polynomial_definite(expr: &Expr) -> Option<MultiPoly> {
    match expr {
        Expr::Integral { var, lower, upper, body } => {
            let integrand = polynomial_definite(body)?;
            let lo = polynomial_definite(lower)?;
            let hi = polynomial_definite(upper)?;
            let anti = antiderivative(&integrand, var)?;
            substitute(&anti, var, &hi)?.sub(&substitute(&anti, var, &lo)?)
        }
        Expr::Neg(a) => Some(polynomial_definite(a)?.neg()),
        Expr::Add(a, b) => polynomial_definite(a)?.add(&polynomial_definite(b)?),
        Expr::Sub(a, b) => polynomial_definite(a)?.sub(&polynomial_definite(b)?),
        Expr::Mul(a, b) => polynomial_definite(a)?.mul(&polynomial_definite(b)?),
        _ => MultiPoly::from_expr(expr),
    }
}

fn antiderivative(p: &MultiPoly, var: &str) -> Option<MultiPoly> {
    let mut out = MultiPoly::zero();
    for (mono, c) in &p.terms {
        let k = mono.get(var).copied().unwrap_or(0);
        let mut m: Monomial = mono.clone();
        m.insert(var.to_string(), k + 1);
        let coeff = (*c / Rational::from_int(i128::from(k) + 1))?;
        let mut terms = std::collections::BTreeMap::new();
        terms.insert(m, coeff);
        out = out.add(&MultiPoly { terms })?;
    }
    Some(out)
}

/// `p` with `var` replaced by the polynomial `value`.
fn substitute(p: &MultiPoly, var: &str, value: &MultiPoly) -> Option<MultiPoly> {
    let mut out = MultiPoly::zero();
    for (mono, c) in &p.terms {
        let k = mono.get(var).copied().unwrap_or(0);
        let mut rest: Monomial = mono.clone();
        rest.remove(var);
        let mut terms = std::collections::BTreeMap::new();
        terms.insert(rest, *c);
        out = out.add(&MultiPoly { terms }.mul(&value.pow(k)?)?)?;
    }
    Some(out)
}
