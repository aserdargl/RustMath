use super::*;
use rm::Complex as C;
fn fraction(s: &str, v: &str) -> Run<(P, P)> {
    var(v)?;
    let Expr::Div(x, y) = expression(s)? else {
        return Err(syntax());
    };
    let p = P::from_expr(&x, v).ok_or_else(unsupported)?;
    let q = P::from_expr(&y, v).ok_or_else(unsupported)?;
    if q.is_zero() {
        return Err(domain());
    }
    if q.degree() > 16 || p.degree() > 32 {
        return Err(unsupported());
    }
    let d = p.gcd(&q).ok_or_else(unsupported)?;
    Ok((
        p.div_rem(&d).ok_or_else(unsupported)?.0,
        q.div_rem(&d).ok_or_else(unsupported)?.0,
    ))
}
fn taylor(p: &P, z: C, m: usize) -> Vec<C> {
    let mut c = vec![C::ZERO; m];
    for r in p.coeffs.iter().rev() {
        for i in (1..m).rev() {
            c[i] = c[i] * z + c[i - 1]
        }
        c[0] = c[0] * z + C::from_real(r.to_f64());
    }
    c
}
// Laurent coefficient of degree -1 from series division at a pole of order k.
fn residue(p: &P, q: &P, z: C, k: usize) -> Run<C> {
    let mut u = taylor(p, z, k);
    let d = taylor(q, z, 2 * k);
    for i in 0..k {
        let mut y = u[i];
        for j in 0..i {
            y = y - u[j] * d[k + i - j]
        }
        u[i] = y / d[k];
        if !u[i].is_finite() {
            return Err(unsupported());
        }
    }
    Ok(u[k - 1])
}
pub(super) fn contour(s: &str, v: &str, re: f64, im: f64, r: f64, a: &mut Answer) -> Run {
    let (p, q) = fraction(s, v)?;
    if r <= 0. {
        return Err(domain());
    }
    let mut sum = C::ZERO;
    let center = C::new(re, im);
    let mut roots: Vec<C> = vec![];
    for (f, k) in rm::poly::factor_unipoly(&q).ok_or_else(unsupported)?.1 {
        let poles = match f.degree() {
            1 => vec![C::from_real(
                (-f.coeffs[0] / f.coeffs[1])
                    .ok_or_else(unsupported)?
                    .to_f64(),
            )],
            2 => f.quadratic_roots().ok_or_else(unsupported)?.to_vec(),
            _ => return Err(unsupported()),
        };
        for z in poles {
            let distance = (z - center).abs();
            let tol = 1e-11 * (1. + r + center.abs() + z.abs());
            if !distance.is_finite()
                || (distance - r).abs() <= tol
                || roots.iter().any(|&w| (z - w).abs() <= tol)
            {
                return Err(domain());
            }
            roots.push(z);
            if distance < r {
                let c = residue(&p, &q, z, k as usize)?;
                a.components
                    .push(vec![z.to_string(), k.to_string(), c.to_string()]);
                sum = sum + c
            }
        }
    }
    let value = C::I * C::from_real(std::f64::consts::TAU) * sum;
    if !value.is_finite() {
        return Err(domain());
    }
    a.components
        .push(vec![value.re.to_string(), value.im.to_string()]);
    a.success(format!("{}{:+}i", value.re, value.im), Evidence::Numeric);
    Ok(())
}
pub(super) fn pv(s: &str, v: &str, l: R, h: R, a: &mut Answer) -> Run {
    if l >= h {
        return Err(domain());
    }
    let (p, q) = fraction(s, v)?;
    let (poly, rem) = p.div_rem(&q).ok_or_else(unsupported)?;
    let mut total = n(0);
    let (mut u, mut w) = (n(1), n(1));
    for (i, &c) in poly.coeffs.iter().enumerate() {
        u = (u * h).ok_or_else(unsupported)?;
        w = (w * l).ok_or_else(unsupported)?;
        total = (total
            + ((c * (u - w).ok_or_else(unsupported)?).ok_or_else(unsupported)? / n(i as i128 + 1))
                .ok_or_else(unsupported)?)
        .ok_or_else(unsupported)?
    }
    let mut value = total.to_f64();
    for (f, k) in rm::poly::factor_unipoly(&q).ok_or_else(unsupported)?.1 {
        if f.degree() != 1 || k != 1 {
            return Err(unsupported());
        }
        let z = (-f.coeffs[0] / f.coeffs[1]).ok_or_else(unsupported)?;
        if l == z || h == z {
            return Err(domain());
        }
        let c = (rem.eval_rational(z).ok_or_else(unsupported)?
            / q.derivative()
                .and_then(|d| d.eval_rational(z))
                .ok_or_else(unsupported)?)
        .ok_or_else(unsupported)?;
        let ratio = ((h - z).ok_or_else(unsupported)? / (l - z).ok_or_else(unsupported)?)
            .ok_or_else(unsupported)?;
        value += c.to_f64() * ratio.to_f64().abs().ln();
        a.components
            .push(vec![z.to_string(), c.to_string(), ratio.to_string()]);
    }
    numeric(a, value)
}
pub(super) fn singular(s: &str, v: &str, h: R, a: &mut Answer) -> Run {
    var(v)?;
    if h <= n(0) {
        return Err(domain());
    }
    let Expr::Div(x, y) = expression(s)? else {
        return Err(syntax());
    };
    if !matches!(*y,Expr::Call(ref f,ref t) if f=="sqrt"&&matches!(**t,Expr::Var(ref name) if name==v))
    {
        return Err(unsupported());
    }
    let p = P::from_expr(&x, v).ok_or_else(unsupported)?;
    let mut scale = n(1);
    let mut total = n(0);
    for (i, &c) in p.coeffs.iter().enumerate() {
        let f = R::new(2, 2 * i as i128 + 1).ok_or_else(unsupported)?;
        total = (total + ((c * f).ok_or_else(unsupported)? * scale).ok_or_else(unsupported)?)
            .ok_or_else(unsupported)?;
        scale = (scale * h).ok_or_else(unsupported)?
    }
    a.step(format!("{v}=t²"));
    a.value = Some(total.to_f64() * h.to_f64().sqrt());
    a.success(format!("({total}) sqrt({h})"), Evidence::Exact);
    Ok(())
}
