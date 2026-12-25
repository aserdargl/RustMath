use super::*;
use rm::poly::rational_to_expr as scalar;

// On |x|<1 let Q=(1-x²)(1-m x²). Reduce
// P(x)/((1-n x²)√Q) to polynomial*√Q plus incomplete F,E,Π.
pub(crate) fn legendre(e: &Expr, v: &str) -> Option<Expr> {
    use Expr::*;
    let Div(num, den) = e else { return None };
    let zero = R::from_int(0);
    let one = R::from_int(1);
    let coefficient = |p: &P, i: usize| p.coeffs.get(i).copied().unwrap_or(zero);
    let radical = |x: &Expr| match x {
        Call(f, y) if f == "sqrt" => P::from_expr(y, v),
        _ => None,
    };
    let (q, pole) = match den.as_ref() {
        Mul(a, b) => {
            if let Some(q) = radical(b) {
                (q, P::from_expr(a, v)?)
            } else {
                (radical(a)?, P::from_expr(b, v)?)
            }
        }
        d => (radical(d)?, P::constant(one)),
    };
    let even = |p: &P| p.coeffs.iter().skip(1).step_by(2).all(|c| c.is_zero());
    let m = coefficient(&q, 4);
    if q.degree() != 4
        || !even(&q)
        || m >= one
        || coefficient(&q, 0) != one
        || coefficient(&q, 2) != -(one + m)?
    {
        return None;
    }
    let n = -coefficient(&pole, 2);
    if pole.degree() > 2 || !even(&pole) || n >= one || coefficient(&pole, 0) != one {
        return None;
    }
    let numerator = P::from_expr(num, v)?;
    if !even(&numerator) || numerator.degree() > 20 {
        return None;
    }
    let (mut p, rem) = numerator.div_rem(&pole)?;
    if rem.degree() != 0 {
        return None;
    }
    let half = R::new(1, 2)?;
    let slope = q.derivative()?.scale(half)?;
    let mut r = P::zero();
    while p.degree() >= 4 {
        let t = P::var().pow((p.degree() - 3) as u32)?;
        let image = t.derivative()?.mul(&q)?.add(&t.mul(&slope)?)?;
        let k = (p.leading_coeff() / image.leading_coeff())?;
        r = r.add(&t.scale(k)?)?;
        p = p.sub(&image.scale(k)?)?;
    }
    let b = (-coefficient(&p, 2) / m)?;
    let a = (coefficient(&p, 0) - b)?;
    let phi = Call("arcsin".into(), Box::new(Var(v.into())));
    let mut terms = Vec::new();
    if !r.is_zero() {
        terms.push(Mul(
            Box::new(r.to_expr(v)),
            Box::new(Call("sqrt".into(), Box::new(q.to_expr(v)))),
        ));
    }
    for (k, name) in [
        (a, "EllipticF"),
        (b, "EllipticE"),
        (coefficient(&rem, 0), "EllipticPi"),
    ] {
        if k.is_zero() {
            continue;
        }
        let mut args = vec![phi.clone(), scalar(m)];
        if name == "EllipticPi" {
            args.insert(0, scalar(n));
        }
        let call = CallMulti(name.into(), args);
        terms.push(if k == one {
            call
        } else {
            Mul(Box::new(scalar(k)), Box::new(call))
        });
    }
    terms
        .into_iter()
        .reduce(|a, b| Add(Box::new(a), Box::new(b)))
}
