//! Time changes, Gaussian propagation and logarithmic reductions.
use super::*;
use crate::cas::{CmpOp, Condition as Branch};

pub(super) fn affine(e: &Expr, x: &str) -> Option<(Expr, Expr)> {
    let slope = diff(e, x).ok()?;
    if free(&slope).contains(x) {
        return None;
    }
    Some((slope, at(e, x, num(0.))))
}

fn nonnegative(k: &Expr, t: &str) -> bool {
    if let Some(c) = value(k) {
        return c >= 0.;
    }
    if let Some(poly) = UniPoly::from_expr(k, t) {
        return poly.coeffs.iter().all(|c| c.num >= 0);
    }
    match k {
        Expr::Call(f, _) if f == "exp" => true,
        Expr::Pow(a, b) => value(a).is_some_and(|v| v > 0.) || value(b).is_some_and(|n| n % 2. == 0.),
        Expr::Add(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => nonnegative(a, t) && nonnegative(b, t),
        _ => range(k, t, 0., f64::INFINITY).is_some_and(|r| r.lo >= 0.),
    }
}

pub(super) fn clock(k: &Expr, t: &str) -> Result<Expr, String> {
    if !bounded(k, &[t])
        || !regular(k, t, (0., f64::INFINITY), true)
        || value(&at(k, t, num(0.))).is_none()
        || is_zero(k)
        || !nonnegative(k, t)
    {
        return Err("Yayılım katsayısının t ≥ 0 için negatif olmadığı doğrulanamadı.".into());
    }
    Ok(primitive(k, t, var(t)))
}

fn heat_profile(f: &Expr, x: &str, z: Expr, tau: Expr) -> Result<Expr, String> {
    let mut terms = vec![];
    split_sum(f, false, &mut terms);
    let mut total = num(0.);
    for (term, minus) in terms {
        let (c, core) = crate::calculus::constant_factor(&term, x);
        let exponent = match &core {
            Expr::Call(f, u) if f == "exp" => Some(u),
            Expr::Pow(b, u) if **b == var("e") => Some(u),
            _ => None,
        };
        let part = if let Some(p) = UniPoly::from_expr(&term, x) {
            let mut sum = substitute(&term, x, &z);
            let mut derivative = p;
            let mut fact = 1.;
            for n in 1..=derivative.degree() / 2 {
                derivative = derivative.derivative().and_then(|d| d.derivative()).ok_or(UNSUPPORTED)?;
                fact *= n as f64;
                sum = add(
                    sum,
                    mul(
                        div(pow(tau.clone(), num(n as f64)), num(fact)),
                        substitute(&derivative.to_expr(x), x, &z),
                    ),
                );
            }
            sum
        } else if let Some(u) = exponent {
            let (a, b) = affine(&diff(u, x)?, x).ok_or(UNSUPPORTED)?;
            let spread = simplify(&sub(num(1.), mul(num(2.), mul(a.clone(), tau.clone()))));
            if value(&a).is_none_or(|v| v > 0.) {
                return Err(DOMAIN.into());
            }
            // u = a x²/2 + bx + d. Complete the square without dividing by a.
            let d = at(u, x, num(0.));
            let poly = add(
                add(div(mul(a, sq(z.clone())), num(2.)), mul(b.clone(), z.clone())),
                mul(sq(b), tau.clone()),
            );
            mul(c, div(exp(add(d, div(poly, spread.clone()))), sqrt(spread)))
        } else if let Expr::Call(g, arg) = &core
            && matches!(g.as_str(), "sin" | "cos" | "sinh" | "cosh")
        {
            let (w, _) = affine(arg, x).ok_or(UNSUPPORTED)?;
            let lambda = if g.ends_with('h') { sq(w) } else { neg(sq(w)) };
            mul(exp(mul(lambda, tau.clone())), substitute(&term, x, &z))
        } else {
            // Scale out the singularity at τ=0 so the kernel has fixed weight.
            let y = add(z.clone(), mul(mul(num(2.), sqrt(tau.clone())), var("ξ")));
            if !moderate(f, x) {
                return Err(UNSUPPORTED.into());
            }
            return Ok(div(
                integral(
                    "ξ",
                    neg(num_inf()),
                    num_inf(),
                    mul(exp(neg(sq(var("ξ")))), substitute(f, x, &y)),
                ),
                sqrt(var("π")),
            ));
        };
        total = add(total, if minus { neg(part) } else { part });
    }
    Ok(simplify(&total))
}

// Polynomial growth is sufficient for the fallback Gaussian convolution.
pub(super) fn moderate(f: &Expr, x: &str) -> bool {
    if !free(f).contains(x) {
        return value(f).is_some();
    }
    match f {
        Expr::Var(v) => v == x,
        Expr::Neg(a) => moderate(a, x),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => moderate(a, x) && moderate(b, x),
        Expr::Div(a, b) => moderate(a, x) && UniPoly::from_expr(b, x).is_some(),
        Expr::Pow(a, b) => moderate(a, x) && value(b).is_some_and(|v| v >= 0. && v.fract() == 0.),
        Expr::Call(g, _) => matches!(g.as_str(), "sin" | "cos" | "erf" | "sinc"),
        _ => false,
    }
}

pub(super) fn solve(p: &Problem, d: &Evolution) -> Answer {
    let (x, t) = (&p.x, &p.t);
    if !is_zero(&d.start) {
        return euler(p, d);
    }
    if d.a == var("k") && !d.ends.is_empty() && !is_zero(&d.b) && x != "k" {
        return separation::solve(p, d);
    }
    if !bounded(&d.a, &[x, t]) || !bounded(&d.b, &[x, t]) || !bounded(&d.c, &[x, t]) {
        return Err("Katsayıların sayısal parametreleri belirtilmeli.".into());
    }
    if !free(&d.a).contains(x) && !d.wave {
        let Some((a, b)) = affine(&d.b, x) else {
            return separation::solve(p, d);
        };
        let (v, c) = affine(&d.c, x).ok_or(UNSUPPORTED)?;
        let tau = clock(&d.a, t)?;
        let time = var(t);
        let growth = primitive(&c, t, time.clone());
        if !d.ends.is_empty() {
            if is_zero(&d.b) && is_zero(&v) {
                return separation::interval(p, d, tau, growth);
            }
            return Err(UNSUPPORTED.into());
        }
        check_data(p, d, (f64::NEG_INFINITY, f64::INFINITY), false)?;
        if ![&a, &b, &v, &c].iter().all(|e| regular(e, t, (0., f64::INFINITY), false)) {
            return Err(DOMAIN.into());
        }
        // u = exp(Ax+B) H(z,τ), z=Mx+D. Solve the five scalar
        // equations by quadrature in dependency order.
        let m = simplify(&exp(primitive(&a, t, time.clone())));
        let amp = if is_zero(&v) {
            num(0.)
        } else {
            simplify(&mul(m.clone(), primitive(&div(v, m.clone()), t, time.clone())))
        };
        let extra = if is_zero(&amp) {
            num(0.)
        } else {
            primitive(
                &add(mul(d.a.clone(), sq(amp.clone())), mul(b.clone(), amp.clone())),
                t,
                time.clone(),
            )
        };
        let drift = if is_zero(&amp) {
            b
        } else {
            add(b, mul(num(2.), mul(d.a.clone(), amp.clone())))
        };
        let shift = primitive(&simplify(&mul(m.clone(), drift)), t, time.clone());
        let tau = if is_zero(&a) {
            tau
        } else {
            primitive(&simplify(&mul(d.a.clone(), sq(m.clone()))), t, time)
        };
        let z = simplify(&add(mul(m, var(x)), shift));
        let h = heat_profile(&d.f, x, z, tau)?;
        let label = if is_zero(&a) && is_zero(&amp) {
            "zaman ve konum dönüşümü"
        } else if is_zero(&amp) {
            "Ornstein–Uhlenbeck / Hermite"
        } else {
            "doğrusal potansiyel"
        };
        let prefactor = simplify(&exp(add(mul(amp, var(x)), add(growth, extra))));
        let u = if matches!(&h,Expr::Div(a,_) if matches!(&**a,Expr::Integral{..})) {
            mul(prefactor, h)
        } else {
            simplify(&mul(prefactor, h))
        };
        return verify_solution(p, d, u, (-1.6, 1.6), &format!("Isı çekirdeği, {label}; {x} ∈ ℝ, t ≥ 0"));
    }
    if d.ends.is_empty() && monomial(&d.a, x, 2).is_some() {
        return euler(p, d);
    }
    if d.wave
        && d.ends.is_empty()
        && is_zero(&d.c)
        && UniPoly::from_expr(&d.a, x).is_some_and(|a| a.degree() == 2 && a.leading_coeff().num > 0)
    {
        return metric_wave(p, d);
    }
    separation::solve(p, d)
}

pub(super) fn monomial(e: &Expr, x: &str, n: usize) -> Option<Expr> {
    if is_zero(e) {
        return Some(num(0.));
    }
    let Some(poly) = UniPoly::from_expr(e, x) else {
        let multi = crate::poly::MultiPoly::from_expr(e)?;
        if multi.terms.keys().all(|m| m.get(x).copied().unwrap_or(0) as usize == n) {
            return Some(at(e, x, num(1.)));
        }
        return None;
    };
    (poly.degree() == n && poly.coeffs[..n].iter().all(|c| c.is_zero()))
        .then(|| crate::poly::rational_to_expr(poly.leading_coeff()))
}

fn normal(z: Expr) -> Expr {
    div(add(num(1.), call("erf", div(z, sqrt(num(2.))))), num(2.))
}

fn euler(p: &Problem, d: &Evolution) -> Answer {
    let (x, t) = (&p.x, &p.t);
    if !d.ends.is_empty() {
        return Err(DATA.into());
    }
    check_data(p, d, (0., f64::INFINITY), true)?;
    let a = monomial(&d.a, x, 2).ok_or(UNSUPPORTED)?;
    let b = monomial(&d.b, x, 1).ok_or(UNSUPPORTED)?;
    let c = d.c.clone();
    let parameters = HashMap::from([
        ("s".into(), 0.25),
        ("σ".into(), 0.25),
        ("r".into(), 0.04),
        ("T".into(), 1.5),
        ("K".into(), 2.),
    ]);
    let start = eval(&d.start, &parameters)?;
    let terminal = start > 0.;
    let symbolic = value(&a).is_none()
        || value(&b).is_none()
        || value(&c).is_none()
        || value(&d.start).is_none()
        || free(&d.f).contains("K");
    if symbolic
        && (!terminal
            || d.wave
            || !bounded(&d.start, &["T"])
            || (value(&d.start).is_none() && d.start != var("T"))
            || !bounded(&b, &["r"])
            || !bounded(&c, &["r"])
            || ![&a, &b, &c].iter().all(|e| !free(e).contains(x))
            || (value(&a).is_none()
                && !["s", "σ"]
                    .iter()
                    .any(|v| monomial(&a, v, 2).and_then(|z| value(&z)).is_some_and(|v| v < 0.))))
    {
        return Err(UNSUPPORTED.into());
    }
    if start < 0. || eval(&a, &parameters).is_ok_and(|k| k == 0. || (k < 0.) != terminal) {
        return Err("Zaman yönü yayılım katsayısıyla uyumsuz.".into());
    }
    let dt = simplify(&sub(var(t), d.start.clone()));
    let tau = mul(a.clone(), dt.clone());
    let drift = sub(b.clone(), a.clone());
    let mut span = (0., 3.);
    let mut terms = vec![];
    split_sum(&d.f, false, &mut terms);
    let mut u = num(0.);
    for (term, minus) in terms {
        let (scale, core) = crate::calculus::constant_factor(&term, x);
        let mode = if let Expr::CallMulti(name, args) = &core
            && name == "max"
            && args.len() == 2
            && is_zero(&args[1])
            && !d.wave
        {
            let (s, k) = affine(&args[0], x).ok_or(UNSUPPORTED)?;
            let strike = neg(k);
            if value(&strike).is_none() && simplify(&strike) != var("K") {
                return Err(DATA.into());
            }
            let price = eval(&strike, &parameters)?;
            if price <= 0. {
                return Err(DATA.into());
            }
            if value(&s) != Some(1.) {
                return Err(DATA.into());
            }
            span = (0.2 * price, 1.9 * price);
            let sigma = sqrt(mul(num(2.), tau.clone()));
            let z = div(
                add(call("ln", div(var(x), strike.clone())), mul(drift.clone(), dt.clone())),
                sigma.clone(),
            );
            let first = mul(
                mul(var(x), exp(mul(add(b.clone(), c.clone()), dt.clone()))),
                normal(add(z.clone(), sigma)),
            );
            let second = mul(mul(strike, exp(mul(c.clone(), dt.clone()))), normal(z));
            let payoff = Expr::Piecewise(vec![
                (
                    core.clone(),
                    Branch::Compare(Box::new(var(t)), CmpOp::Eq, Box::new(d.start.clone())),
                ),
                (sub(first, second), Branch::Always),
            ]);
            mul(scale, payoff)
        } else if let Some(n) = power(&core, x) {
            let rate = simplify(&add(add(mul(a.clone(), sq(n.clone())), mul(drift.clone(), n)), c.clone()));
            let time = if d.wave {
                separation::wave_factor(rate, false)
            } else {
                exp(mul(rate, dt.clone()))
            };
            mul(term, time)
        } else if !d.wave {
            let profile = at(&term, x, exp(var("z")));
            let z = add(call("ln", var(x)), mul(drift.clone(), dt.clone()));
            mul(exp(mul(c.clone(), dt.clone())), heat_profile(&profile, "z", z, tau.clone())?)
        } else {
            return liouville(p, d, &a, &drift);
        };
        u = add(u, if minus { neg(mode) } else { mode });
    }
    if d.wave && !is_zero(&d.g) {
        let mut velocity = vec![];
        split_sum(&d.g, false, &mut velocity);
        for (term, minus) in velocity {
            let (_, core) = crate::calculus::constant_factor(&term, x);
            let Some(n) = power(&core, x) else {
                return liouville(p, d, &a, &drift);
            };
            let rate = simplify(&add(add(mul(a.clone(), sq(n.clone())), mul(drift.clone(), n)), c.clone()));
            u = add(
                u,
                mul(if minus { neg(term) } else { term }, separation::wave_factor(rate, true)),
            );
        }
    }
    let time = if terminal {
        format!("0 ≤ t ≤ {}", latex(&d.start))
    } else {
        "t ≥ 0".into()
    };
    let mut method = format!("Euler / Black–Scholes, logaritmik dönüşüm; {x} > 0, {time}");
    if symbolic {
        method.push_str(", kullanılan s, σ, K ve T pozitif, r gerçel");
        if parameters.keys().any(|key| key == x) {
            return Err(UNSUPPORTED.into());
        }
        let mut other = parameters.clone();
        for value in other.values_mut() {
            *value *= 1.6;
        }
        verify_with(p, d, simplify(&u), span, &method, &other)?;
        verify_with(p, d, simplify(&u), span, &method, &parameters)
    } else {
        verify_solution(p, d, simplify(&u), span, &method)
    }
}

fn power(core: &Expr, x: &str) -> Option<Expr> {
    if !free(core).contains(x) {
        return Some(num(0.));
    }
    if core == &var(x) {
        return Some(num(1.));
    }
    if let Expr::Pow(a, b) = core
        && **a == var(x)
        && value(b).is_some()
    {
        return Some((**b).clone());
    }
    None
}

// A(x)=a x²+b x+c, B=A'/2. In the metric coordinate ds=dx/sqrt(A)
// the spatial operator is exactly d²/ds². The translated points solve
// X''=a X+b/2, X(0)=x, X'(0)=±sqrt(A).
fn metric_wave(p: &Problem, d: &Evolution) -> Answer {
    let x = &p.x;
    let a = UniPoly::from_expr(&d.a, x).ok_or(UNSUPPORTED)?;
    if a.degree() != 2 || !is_zero(&sub(diff(&d.a, x)?, mul(num(2.), d.b.clone()))) {
        return Err(UNSUPPORTED.into());
    }
    let k = crate::poly::rational_to_expr(a.leading_coeff());
    if a.leading_coeff().num <= 0 {
        return Err(DOMAIN.into());
    }
    let offset = div(crate::poly::rational_to_expr(a.coeffs[1]), mul(num(2.), k.clone()));
    let minimum = at(&d.a, x, neg(offset.clone()));
    let lo = if is_zero(&minimum) {
        -value(&offset).ok_or(DATA)?
    } else if value(&minimum).is_some_and(|v| v > 0.) {
        f64::NEG_INFINITY
    } else {
        return Err(DOMAIN.into());
    };
    check_data(p, d, (lo, f64::INFINITY), false)?;
    let phase = mul(sqrt(k.clone()), var("t"));
    let center = sub(mul(add(var(x), offset.clone()), call("cosh", phase.clone())), offset);
    let spread = mul(sqrt(div(d.a.clone(), k)), call("sinh", phase));
    let left = sub(center.clone(), spread.clone());
    let right = add(center, spread);
    let mut u = div(add(at(&d.f, x, left.clone()), at(&d.f, x, right.clone())), num(2.));
    if !is_zero(&d.g) {
        u = add(
            u,
            div(
                integral(
                    "ξ",
                    left,
                    right,
                    substitute(&div(d.g.clone(), sqrt(d.a.clone())), x, &var("ξ")),
                ),
                num(2.),
            ),
        )
    }
    let (span, domain) = if lo.is_finite() {
        ((lo, lo + 3.), format!("{x} > {lo}"))
    } else {
        ((-1.5, 1.5), format!("{x} ∈ ℝ"))
    };
    verify_solution(p, d, simplify(&u), span, &format!("Liouville ve d’Alembert; {domain}, t ≥ 0"))
}

fn liouville(p: &Problem, d: &Evolution, a: &Expr, drift: &Expr) -> Answer {
    let x = &p.x;
    let m = div(neg(drift.clone()), mul(num(2.), a.clone()));
    if !is_zero(&sub(d.c.clone(), div(sq(drift.clone()), mul(num(4.), a.clone())))) {
        return Err(UNSUPPORTED.into());
    }
    let shift = mul(sqrt(a.clone()), var("t"));
    let left = mul(var(x), exp(neg(shift.clone())));
    let right = mul(var(x), exp(shift));
    let transform = |f: &Expr| div(f.clone(), pow(var(x), m.clone()));
    let f = transform(&d.f);
    let mut solution = div(add(at(&f, x, left.clone()), at(&f, x, right.clone())), num(2.));
    if !is_zero(&d.g) {
        solution = add(
            solution,
            div(
                integral(x, left, right, div(transform(&d.g), var(x))),
                mul(num(2.), sqrt(a.clone())),
            ),
        )
    }
    verify_solution(
        p,
        d,
        simplify(&mul(pow(var(x), m), solution)),
        (0., 3.),
        &format!("Liouville ve d’Alembert; {x} > 0, t ≥ 0"),
    )
}
