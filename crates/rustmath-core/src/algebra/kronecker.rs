//! Bounded Kronecker substitution over Q. Encode exponent vectors as
//! mixed-radix integers. Univariate factors can be spurious, so recombine
//! them and require exact equality in the original polynomial ring.
use super::*;

pub(super) fn split(p: &MultiPoly, vars: &BTreeSet<String>) -> Option<(Expr, Expr)> {
    let mut strides = Vec::new();
    let mut size = 1usize;
    for v in vars {
        let degree = p.terms.keys().filter_map(|m| m.get(v)).max().copied()? as usize;
        strides.push((v, size));
        size = size.checked_mul(degree + 1)?;
        if size > 64 {
            return None;
        }
    }
    let mut coefficients = vec![ri(0); size];
    for (m, c) in &p.terms {
        let i = strides
            .iter()
            .map(|(v, k)| m.get(*v).copied().unwrap_or(0) as usize * k)
            .sum::<usize>();
        coefficients[i] = *c;
    }
    let image = UniPoly::from_coeffs(coefficients);
    let shift = image.coeffs.iter().position(|c| !c.is_zero())?;
    if image.degree() - shift > 16 {
        return None;
    }
    let fac = factor_poly(&UniPoly::from_coeffs(image.coeffs[shift..].to_vec()))?;
    let mut factors = fac.factors;
    if shift > 0 {
        factors.push((UniPoly::var(), shift as u32));
    }
    let count = factors
        .iter()
        .try_fold(1usize, |n, (_, m)| n.checked_mul(*m as usize + 1))?;
    if count > 8192 {
        return None;
    }
    let decode = |f: &UniPoly| {
        let mut out = MultiPoly::zero();
        for (mut i, &c) in f.coeffs.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let mut m = Monomial::new();
            for &(v, k) in strides.iter().rev() {
                if i >= k {
                    m.insert(v.clone(), (i / k) as u32);
                    i %= k;
                }
            }
            out.terms.insert(m, c);
        }
        out
    };
    // Complementary selections give the same split.
    for mut id in 1..count.div_ceil(2) {
        let mut a = UniPoly::constant(ri(1));
        for (f, n) in &factors {
            let radix = *n as usize + 1;
            a = a.mul(&f.pow((id % radix) as u32)?)?;
            id /= radix;
        }
        let b = divides(&image, &a)?;
        let (a, b) = (decode(&a), decode(&b));
        if a.mul(&b).as_ref() == Some(p) {
            return Some((a.to_expr(), b.to_expr()));
        }
    }
    None
}
