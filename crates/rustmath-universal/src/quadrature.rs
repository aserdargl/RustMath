//! Additional closed forms and finite quadrature commands.
use super::*;
use rm::{
    Rational as R,
    poly::{MultiPoly as M, UniPoly as P},
};
mod oscillatory;
mod poles;
fn n(k: i128) -> R {
    R::from_int(k)
}
fn syntax() -> Fault {
    fail(Reason::Syntax, "Invalid quadrature arguments")
}
fn unsupported() -> Fault {
    fail(
        Reason::UnsupportedForm,
        "Unsupported integral or arithmetic limit",
    )
}
fn domain() -> Fault {
    fail(Reason::Domain, "Invalid integration domain")
}
fn var(v: &str) -> Run {
    if v.len() != 1 || !v.starts_with(char::is_alphabetic) || matches!(v, "e" | "i") {
        return Err(syntax());
    }
    Ok(())
}
fn expression(s: &str) -> Run<Expr> {
    if s.contains('.')
        || s.split(|c: char| !c.is_ascii_digit()).any(|t| t.len() > 15)
        || s.as_bytes()
            .windows(2)
            .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
    {
        return Err(unsupported());
    }
    let e = parse(s)?;
    plan::check_power_budget(&e)?;
    Ok(e)
}
fn rat(s: &str) -> Run<R> {
    proof::rational(s)
}
fn num(s: &str) -> Run<f64> {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(syntax)
}
fn numeric(a: &mut Answer, x: f64) -> Run {
    if !x.is_finite() {
        return Err(domain());
    }
    a.value = Some(x);
    a.success(x.to_string(), Evidence::Numeric);
    Ok(())
}
// Ordered change-of-variable rules. The quotient must be constant.
pub(super) fn rule(e: &Expr, v: &str) -> Option<(Expr, &'static str)> {
    use Expr::*;
    let scaled = |k: P, p: Expr| {
        if k == P::constant(n(1)) {
            p
        } else {
            Mul(Box::new(k.to_expr(v)), Box::new(p))
        }
    };
    if let Add(l, r) | Sub(l, r) = e {
        let (left, _) = rule(l, v)?;
        let (right, _) = rule(r, v)?;
        let op = if matches!(e, Add(..)) { Add } else { Sub };
        return Some((op(Box::new(left), Box::new(right)), "linearity"));
    }
    if let Div(l, r) = e {
        let d = P::from_expr(r, v)?.derivative()?;
        let (k, rem) = P::from_expr(l, v)?.div_rem(&d)?;
        if !rem.is_zero() || k.degree() != 0 || k.is_zero() {
            return None;
        }
        return Some((
            scaled(k, Call("ln".into(), Box::new(Abs(r.clone())))),
            "log-derivative",
        ));
    }
    let Mul(l, r) = e else { return None };
    let (weight, call) = if matches!(**r, Call(..)) {
        (l, r)
    } else {
        (r, l)
    };
    let Call(f, g) = call.as_ref() else {
        return None;
    };
    let d = P::from_expr(g, v)?.derivative()?;
    let (k, rem) = P::from_expr(weight, v)?.div_rem(&d)?;
    if !rem.is_zero() || k.degree() != 0 || k.is_zero() {
        return None;
    }
    let (primitive, id) = match f.as_str() {
        "sin" => (Neg(Box::new(Call("cos".into(), g.clone()))), "u-sin"),
        "cos" => (Call("sin".into(), g.clone()), "u-cos"),
        "exp" => (Call("exp".into(), g.clone()), "u-exp"),
        "sinh" => (Call("cosh".into(), g.clone()), "u-sinh"),
        "cosh" => (Call("sinh".into(), g.clone()), "u-cosh"),
        "ln" => (
            Sub(Box::new(Mul(g.clone(), call.clone())), g.clone()),
            "u-ln",
        ),
        _ => return None,
    };
    Some((scaled(k, primitive), id))
}
fn multiple(s: &str, bounds: &[&str], a: &mut Answer) -> Run {
    if !(2..=6).contains(&bounds.len()) {
        return Err(syntax());
    }
    let poly = |s: &str| M::from_expr(&expression(s)?).ok_or_else(unsupported);
    let mut p = poly(s)?;
    let mut seen = BTreeSet::new();
    for spec in bounds {
        let parts = spec.split(':').collect::<Vec<_>>();
        let [x, l, h] = parts.as_slice() else {
            return Err(syntax());
        };
        var(x)?;
        if !seen.insert(*x) {
            return Err(syntax());
        }
        let (lo, hi) = (poly(l)?, poly(h)?);
        if [&lo, &hi].iter().any(|m| {
            m.terms
                .keys()
                .any(|t| t.keys().any(|v| seen.contains(v.as_str())))
        }) {
            return Err(domain());
        }
        let mut sum = M::zero();
        for (mut m, c) in p.terms {
            let k = 1 + m.remove(*x).unwrap_or(0);
            if k > 32 {
                return Err(unsupported());
            }
            let term = M {
                terms: BTreeMap::from([(m, (c / n(k.into())).ok_or_else(unsupported)?)]),
            };
            let diff = hi
                .pow(k)
                .and_then(|h| h.sub(&lo.pow(k)?))
                .ok_or_else(unsupported)?;
            sum = sum
                .add(&term.mul(&diff).ok_or_else(unsupported)?)
                .ok_or_else(unsupported)?;
        }
        p = sum;
        a.components.push(vec![x.to_string(), tex(&p.to_expr())]);
    }
    if p.terms.keys().all(|t| t.is_empty()) {
        let q = p.terms.values().next().copied().unwrap_or(n(0));
        a.value = Some(q.to_f64());
        a.success(q.to_string(), Evidence::Exact);
    } else {
        a.success(tex(&p.to_expr()), Evidence::Exact)
    }
    Ok(())
}
fn special(alpha: &str, beta: &str, z: &str, a: &mut Answer) -> Run {
    let (p, b, x) = (rat(alpha)?, rat(beta)?, rat(z)?);
    if p <= n(0) || b <= n(0) || x <= n(0) {
        return Err(domain());
    }
    let h = format!(
        "({x})^({p})/({p}) * 2F1({p},{b};{};-({x}))",
        (p + n(1)).ok_or_else(unsupported)?
    );
    let g = format!(
        "({x})^({p})/Gamma({b}) * G(2,2;1,2;[{},{}];[0,{}];{x})",
        (n(1) - p).ok_or_else(unsupported)?,
        (n(1) - b).ok_or_else(unsupported)?,
        -p
    );
    a.step(format!("integral from 0 to {x} of t^({p}-1)/(1+t)^({b})"));
    // Pfaff transformation: positive series on y=x/(1+x).
    // Failure to converge leaves the symbolic transformation intact.
    let (alpha, beta, z) = (p.to_f64(), b.to_f64(), x.to_f64());
    let y = z / (1. + z);
    let (mut term, mut sum) = (1., 1.);
    for k in 0..4096 {
        rm::limits::tick();
        let i = k as f64;
        term *= y * (beta + i) / (alpha + 1. + i);
        sum += term;
        if !sum.is_finite() {
            break;
        }
        if term <= 1e-16 * sum * (1. - y) {
            let estimate = (alpha * z.ln() - beta * z.ln_1p() + sum.ln() - alpha.ln()).exp();
            if estimate.is_finite() && estimate > 0. {
                a.value = Some(estimate)
            }
            break;
        }
    }
    a.components.push(vec![h.clone(), g.clone()]);
    a.success(format!("{h} = {g}"), Evidence::Symbolic);
    Ok(())
}
pub(super) fn command(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    match args.as_slice() {
        ["rule", s, v] => {
            var(v)?;
            let e = expression(s)?;
            plan::restrictions(&e, a)?;
            let (p, id) = rule(&e, v).ok_or_else(unsupported)?;
            let check = rm::verify::antiderivative(&e, &p, v)
                .map_err(|_| fail(Reason::FailedCheck, "Derivative mismatch"))?;
            a.step(id);
            a.success(
                format!("{} + C", tex(&p)),
                match check {
                    rm::verify::Certainty::Proven => Evidence::Symbolic,
                    rm::verify::Certainty::Checked => Evidence::Sampled,
                    _ => return Err(unsupported()),
                },
            );
            Ok(())
        }
        ["binomial", p, b, x] => special(p, b, x, a),
        ["multi", s, bs @ ..] => multiple(s, bs, a),
        ["contour", s, v, re, im, r] => poles::contour(s, v, num(re)?, num(im)?, num(r)?, a),
        ["pv", s, v, l, h] => poles::pv(s, v, rat(l)?, rat(h)?, a),
        ["singular", s, v, h] => poles::singular(s, v, rat(h)?, a),
        [method @ ("filon" | "levin"), s, v, l, h, w, k] => {
            oscillatory::wave(method, s, v, [num(l)?, num(h)?, num(w)?], k, a)
        }
        ["cert", s, v, l, h, k] => oscillatory::cert(s, v, num(l)?, num(h)?, k, a),
        _ => Err(syntax()),
    }
}
