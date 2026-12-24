use super::*;
use rm::poly::UniPoly;

// Rationalize 1/(√A + √B) when A and B are affine with a common slope.
// Keeping the denominator as an expression avoids rounding the coefficient.
fn paired_roots(e: &Expr, v: &str) -> Option<Expr> {
    use Expr::*;
    let Div(n, d) = e else { return None };
    if **n != Num(1.) {
        return None;
    }
    let Add(l, r) = d.as_ref() else { return None };
    let (Call(f, x), Call(g, y)) = (l.as_ref(), r.as_ref()) else {
        return None;
    };
    if f != "sqrt" || g != "sqrt" {
        return None;
    }
    let (a, b) = (UniPoly::from_expr(x, v)?, UniPoly::from_expr(y, v)?);
    if a.degree() != 1
        || b.degree() != 1
        || a.coeffs[1] != b.coeffs[1]
        || a.coeffs[0] == b.coeffs[0]
    {
        return None;
    }
    let conjugate = Div(
        Box::new(Sub(l.clone(), r.clone())),
        Box::new(a.sub(&b)?.to_expr(v)),
    );
    rm::symbolic_integrate(&conjugate, v).ok()
}

pub(super) fn primitive(e: &Expr, v: &str, a: &mut Answer) -> Run<Expr> {
    if let Some(p) = paired_roots(e, v) {
        a.step("İki doğrusal kökün eşleniği ile rasyonelleştirme");
        return Ok(p);
    }
    match rm::symbolic_integrate(e, v) {
        Ok(p) => Ok(p),
        Err(msg) => {
            let result = rm::risch::risch_integrate_with_conditions(e, v);
            for c in result.conditions {
                a.condition(c);
            }
            use rm::risch::RischOutcome::*;
            match result.outcome {
                Elementary(p) => {
                    a.step("Risch yöntemi");
                    Ok(p)
                }
                NonElementary { proof } => Err(fail(Reason::UnsupportedForm, proof)),
                Undecided { reason } => Err(missing(format!("{msg} ({reason})"))),
            }
        }
    }
}

// For many cycles a fixed grid can alias the oscillation completely.
// Integrate the affine phase analytically with a difference identity.
pub(super) fn wave(e: &Expr, v: &str, l: f64, h: f64, a: &mut Answer) -> Run<bool> {
    let Expr::Call(name, arg) = e else {
        return Ok(false);
    };
    if !matches!(name.as_str(), "sin" | "cos") || !l.is_finite() || !h.is_finite() {
        return Ok(false);
    }
    let Some(p) = UniPoly::from_expr(arg, v).filter(|p| p.degree() == 1) else {
        return Ok(false);
    };
    let k = p.coeffs[1].to_f64();
    let (left, right) = (p.eval_f64(l), p.eval_f64(h));
    let delta = k * (h - l);
    if delta.abs() < 32. {
        return Ok(false);
    }
    if !delta.is_finite() || left.abs().max(right.abs()) > 1e12 || !k.is_finite() {
        return Err(fail(Reason::ResourceLimit, "Faz hassasiyeti yetersiz"));
    }
    let mid = left + delta / 2.;
    let (center, diff) = if name == "sin" {
        (mid.sin(), left.cos() - right.cos())
    } else {
        (mid.cos(), right.sin() - left.sin())
    };
    let y = 2. * center * (delta / 2.).sin() / k;
    let gap = (y - diff / k).abs();
    if !y.is_finite() || !gap.is_finite() {
        return Err(fail(Reason::NoConvergence, "Sonlu integral elde edilemedi"));
    }
    a.step("Doğrusal fazın ilkel fonksiyonu ve yarım açı ile uç değer farkı");
    a.value = Some(y);
    a.estimated_error = Some(gap + 8. * f64::EPSILON * (1. + left.abs() + right.abs()) / k.abs());
    a.form = Some(SolutionForm::Numerical);
    a.success(y.to_string(), Evidence::Numeric);
    if a.estimated_error.is_some_and(|x| x > 1e-8 * (1. + y.abs())) {
        a.partial(Reason::Unverified, "Faz yuvarlama hatası büyük");
    }
    Ok(true)
}

// x=t² removes the removable endpoint in x/√sin(x). The transformed
// integrand is 2t²/√sinc(t²), extended by zero at the origin.
pub(super) fn sine_root(e: &Expr, v: &str, l: f64, h: f64, a: &mut Answer) -> Run<bool> {
    let Expr::Div(x, d) = e else { return Ok(false) };
    let Expr::Call(root, s) = d.as_ref() else {
        return Ok(false);
    };
    let Expr::Call(sin, z) = s.as_ref() else {
        return Ok(false);
    };
    let b = l.max(h);
    if root != "sqrt"
        || sin != "sin"
        || x != z
        || !matches!(x.as_ref(),Expr::Var(n) if n==v)
        || l.min(h) != 0.
        || b <= 0.
        || b >= std::f64::consts::PI
    {
        return Ok(false);
    }
    let simpson = |n: usize| {
        let step = b.sqrt() / n as f64;
        let mut sum = 0.;
        for i in 1..=n {
            let w = if i == n {
                1.
            } else if i % 2 == 0 {
                2.
            } else {
                4.
            };
            let x = (step * i as f64).powi(2);
            if x != 0. {
                sum += w * 2. * x / (x.sin() / x).sqrt();
            }
        }
        (h - l).signum() * sum * step / 3.
    };
    let mut old = simpson(64);
    for n in [128, 256, 512, 1024, 2048, 4096, 8192] {
        let y = simpson(n);
        let gap = (y - old).abs();
        if gap <= 1e-11 * (1. + y.abs()) && y.is_finite() {
            a.step("x=t² dönüşümü ve iki çözünürlükte Simpson kuralı");
            a.form = Some(SolutionForm::Numerical);
            a.value = Some(y);
            a.estimated_error = Some(gap);
            a.success(y.to_string(), Evidence::Numeric);
            return Ok(true);
        }
        old = y;
    }
    Err(fail(
        Reason::NoConvergence,
        "Kök tekilliğinde çözünürlük yetersiz",
    ))
}
