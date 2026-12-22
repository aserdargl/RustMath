//! Polar harmonic extension, degenerate Cauchy problems and direct characteristics.
use super::*;
use std::f64::consts::PI;

pub(super) fn solve(p: &Problem) -> Answer {
    if p.conditions.is_empty() {
        return canonical(p).or_else(|_| direct(p));
    }
    if p.x == "r" && p.coeffs.contains_key(&p.t.repeat(2)) && p.coeffs.contains_key("r") {
        return polar(p);
    }
    degenerate(p)
}

// A(x)u_xx+2B(x)u_xy+C(x)u_yy+D(x)u_x+E(x)u_y=0.
// A first integral y-h(x) must satisfy BOTH the principal quadratic
// and A h''+D h'=E. A double root leaves a second quadrature in x.
fn direct(p: &Problem) -> Answer {
    let (x, y) = (&p.x, &p.t);
    if p.coeffs
        .iter()
        .any(|(d, c)| d.is_empty() || d.chars().count() > 2 || !bounded(c, &[x]))
        || !regular(&p.residual, x, (0., f64::INFINITY), true)
    {
        return Err(UNSUPPORTED.into());
    }
    let a = get(p, &x.repeat(2));
    if !regular(&div(num(1.), a.clone()), x, (0., f64::INFINITY), true) {
        return Err(DOMAIN.into());
    }
    let norm = |d: &str| ratio(&div(get(p, d), a.clone()));
    let b = simplify(&div(add(norm(&format!("{x}{y}")), norm(&format!("{y}{x}"))), num(2.)));
    let disc = simplify(&sub(sq(b.clone()), norm(&y.repeat(2))));
    let repeated = is_zero(&disc);
    let root = if repeated {
        num(0.)
    } else if let Some(poly) = UniPoly::from_expr(&disc, x)
        && poly.degree() % 2 == 0
        && poly.coeffs[..poly.degree()].iter().all(|r| r.is_zero())
        && poly.leading_coeff().num > 0
    {
        simplify(&mul(
            sqrt(crate::poly::rational_to_expr(poly.leading_coeff())),
            pow(var(x), num(poly.degree() as f64 / 2.)),
        ))
    } else if range(&disc, x, 0., f64::INFINITY).is_some_and(|r| r.lo > 0.) {
        sqrt(disc)
    } else {
        return Err(UNSUPPORTED.into());
    };
    let d = norm(x);
    let mut u = num(0.);
    for (sign, name) in [(1., "F"), (-1., "G")] {
        let slope = simplify(&add(b.clone(), mul(num(sign), root.clone())));
        if !is_zero(&sub(add(diff(&slope, x)?, ratio(&mul(d.clone(), slope.clone()))), norm(y))) {
            return Err(UNSUPPORTED.into());
        }
        let z = simplify(&sub(var(y), symbolic_integrate(&slope, x)?));
        let multiplier = if repeated && sign < 0. {
            let weight = simplify(&exp(neg(symbolic_integrate(&d, x)?)));
            symbolic_integrate(&weight, x)?
        } else {
            num(1.)
        };
        for profile in [num(1.), z.clone(), sq(z.clone()), call("cos", z.clone())] {
            let probe = mul(multiplier.clone(), profile);
            for s in SAMPLES {
                residual(p, &probe, &point(p, 0.19 + 1.6 * s, 1.3 - 2. * s))?
            }
        }
        u = add(u, mul(multiplier, call(name, z)))
    }
    answer(
        &p.func,
        simplify(&u),
        &format!("Doğrudan karakteristik koordinatlar, F ve G keyfi C² fonksiyonları; {x} > 0, {y} ∈ ℝ"),
    )
}

fn canonical(p: &Problem) -> Answer {
    // For A x² u_xx + B x u_x use X=log(x)/sqrt(A); for a constant
    // principal part use X=x/sqrt(A). Remove the resulting constant drifts.
    let axis = |v: &str, sign: f64| -> Result<(Expr, Expr, String), String> {
        let lead = get(p, &v.repeat(2));
        let order = if value(&lead).is_some() { 0 } else { 2 };
        let a = evolution::monomial(&lead, v, order).ok_or(UNSUPPORTED)?;
        let b = evolution::monomial(&get(p, v), v, order / 2).ok_or(UNSUPPORTED)?;
        let k = simplify(&mul(num(sign), a));
        if value(&k).is_none_or(|v| v <= 0.) {
            return Err(UNSUPPORTED.into());
        }
        let scale = sqrt(k.clone());
        let (coordinate, correction, domain) = if order == 2 {
            (call("ln", var(v)), k, format!("{v} > 0"))
        } else {
            (var(v), num(0.), format!("{v} ∈ ℝ"))
        };
        Ok((
            simplify(&div(coordinate, scale.clone())),
            simplify(&div(sub(mul(num(sign), b), correction), scale)),
            domain,
        ))
    };
    if p.coeffs
        .keys()
        .any(|d| !d.is_empty() && d != &p.x && d != &p.t && *d != p.x.repeat(2) && *d != p.t.repeat(2))
    {
        return Err(UNSUPPORTED.into());
    }
    let sign = value(&at(&get(p, &p.x.repeat(2)), &p.x, num(1.)))
        .ok_or(UNSUPPORTED)?
        .signum();
    let (x, a, dx) = axis(&p.x, sign)?;
    let (y, b, dy) = axis(&p.t, -sign)?;
    let potential = add(mul(num(sign), get(p, "")), div(sub(sq(b.clone()), sq(a.clone())), num(4.)));
    if !is_zero(&potential) {
        return Err(UNSUPPORTED.into());
    }
    let gauge = exp(div(neg(add(mul(a, x.clone()), mul(b, y.clone()))), num(2.)));
    let left = add(x.clone(), y.clone());
    let right = sub(x, y);
    for z in [&left, &right] {
        for shape in [num(1.), z.clone(), sq(z.clone()), call("sin", z.clone())] {
            let mode = mul(gauge.clone(), shape);
            for s in SAMPLES {
                residual(p, &mode, &point(p, 0.2 + 2. * s, 1.51 - s))?
            }
        }
    }
    let u = simplify(&mul(gauge, add(call("F", left), call("G", right))));
    answer(
        &p.func,
        u,
        &format!("Kanonik dalga biçimi, F ve G keyfi C² fonksiyonları; {dx}, {dy}"),
    )
}

struct Circle {
    radius: Expr,
    at: f64,
    data: Expr,
}

fn radial(r: Expr, n: Option<Expr>, side: &Circle, other: Option<&Circle>) -> Expr {
    let scaled = div(r.clone(), side.radius.clone());
    match (n, other) {
        (None, None) => num(1.),
        (Some(n), None) => pow(scaled, n),
        (None, Some(b)) => div(
            call("ln", div(r, b.radius.clone())),
            call("ln", div(side.radius.clone(), b.radius.clone())),
        ),
        (Some(n), Some(b)) => {
            let outer = side.at > b.at;
            let ratio = |a: Expr, b: Expr| if outer { div(a, b) } else { div(b, a) };
            let term = |v: Expr| sub(num(1.), pow(ratio(b.radius.clone(), v), mul(num(2.), n.clone())));
            mul(
                pow(ratio(r.clone(), side.radius.clone()), n.clone()),
                div(term(r), term(side.radius.clone())),
            )
        }
    }
}

fn trig_terms(data: &Expr, v: &str) -> Option<Vec<(Option<Expr>, Expr)>> {
    let mut parts = vec![];
    split_sum(data, false, &mut parts);
    parts
        .into_iter()
        .map(|(term, minus)| {
            let term = if minus { neg(term) } else { term };
            if !free(&term).contains(v) {
                return Some((None, term));
            }
            let (_, core) = crate::calculus::constant_factor(&term, v);
            let Expr::Call(f, arg) = core else { return None };
            if !matches!(f.as_str(), "sin" | "cos") {
                return None;
            }
            let w = value(&evolution::affine(&arg, v)?.0)?.abs();
            (w.fract() == 0. && w > 0.).then(|| (Some(num(w)), term))
        })
        .collect()
}

// The Fourier coefficients of C/(a+b cos θ) form a geometric progression.
// Evaluating the oscillatory integrals independently far out in this tail
// can lose every significant digit even for a smooth boundary function.
fn poisson_coefficients(f: &Expr, v: &str) -> Option<(Expr, Expr)> {
    let Expr::Div(c, den) = f else { return None };
    value(c)?;
    let mut parts = vec![];
    split_sum(den, false, &mut parts);
    let mut a = num(0.);
    let mut b = num(0.);
    for (term, minus) in parts {
        let term = if minus { neg(term) } else { term };
        if value(&term).is_some() {
            a = add(a, term)
        } else {
            let (scale, core) = crate::calculus::constant_factor(&term, v);
            if core != call("cos", var(v)) {
                return None;
            }
            b = add(b, scale)
        }
    }
    let (a, b) = (simplify(&a), simplify(&b));
    if value(&a)? <= value(&b)?.abs() {
        return None;
    }
    let d = sqrt(sub(sq(a.clone()), sq(b.clone())));
    let mean = simplify(&div(*c.clone(), d.clone()));
    let rho = simplify(&div(neg(b), add(a, d)));
    Some((mean.clone(), mul(mul(num(2.), mean), pow(rho, var("n")))))
}

fn polar(p: &Problem) -> Answer {
    let v = &p.t;
    let mut circles = vec![];
    let mut center = false;
    for c in &p.conditions {
        if c.args[1] != var(v) || !bounded(&c.value, &[v]) || !regular(&c.value, v, (0., 2. * PI), false) {
            return Err(DATA.into());
        }
        let at = value(&c.args[0]).ok_or(DATA)?;
        if at == 0. && c.derivative == "bounded" && !center {
            center = true;
            continue;
        }
        if at <= 0. || !c.derivative.is_empty() {
            return Err(DATA.into());
        }
        let first = eval(&c.value, &point(p, at, 0.))?;
        close(first, eval(&c.value, &point(p, at, 2. * PI))?, 1e-9)?;
        circles.push(Circle {
            at,
            radius: c.args[0].clone(),
            data: c.value.clone(),
        })
    }
    circles.sort_by(|a, b| a.at.total_cmp(&b.at));
    let (lo, hi) = match &circles[..] {
        [a] => (0., a.at),
        [a, b] if !center && (a.at < b.at) => (a.at, b.at),
        _ => return Err(DATA.into()),
    };
    if !regular(&p.residual, "r", (lo, hi), true) {
        return Err(DOMAIN.into());
    }
    let mut total = num(0.);
    let mut infinite = false;
    for (i, side) in circles.iter().enumerate() {
        let other = circles.get(1 - i);
        let extension = |n| radial(var("r"), n, side, other);
        let check = |mode: &Expr, f: &Expr, n: f64| -> Result<(), String> {
            for s in SAMPLES {
                let mut env = point(p, lo + s * (hi - lo), s * 2. * PI);
                env.insert("n".into(), n);
                residual(p, mode, &env)?;
                env.insert("r".into(), side.at);
                close(eval(mode, &env)?, eval(f, &env)?, 1e-7)?;
                if let Some(b) = other {
                    env.insert("r".into(), b.at);
                    close(eval(mode, &env)?, 0., 1e-7)?;
                }
            }
            Ok(())
        };
        // Check the operator itself even for constant or zero data.
        for n in [1., 2., 4.] {
            let angular = call("cos", mul(num(n), var(v)));
            check(&mul(extension(Some(num(n))), angular.clone()), &angular, n)?;
        }
        if let Some(parts) = trig_terms(&side.data, v) {
            let mut side_sum = num(0.);
            for (n, f) in parts {
                let mode = simplify(&mul(extension(n), f.clone()));
                check(&mode, &f, 1.)?;
                side_sum = add(side_sum, mode)
            }
            check(&side_sum, &side.data, 1.)?;
            total = add(total, side_sum)
        } else {
            infinite = true;
            let pi = var("π");
            let two_pi = mul(num(2.), pi.clone());
            let projection = |weight: Expr, scale: Expr| {
                div(
                    integral(
                        "ξ",
                        num(0.),
                        two_pi.clone(),
                        substitute(&mul(side.data.clone(), weight), v, &var("ξ")),
                    ),
                    scale,
                )
            };
            let geometric = poisson_coefficients(&side.data, v);
            let mean = geometric
                .as_ref()
                .map_or_else(|| projection(num(1.), two_pi.clone()), |(m, _)| m.clone());
            check(&extension(None), &num(1.), 1.)?;
            total = add(total, mul(extension(None), mean.clone()));
            let mut values = [separation::coefficient(&mean, &Env::new())?; 5];
            for trig in ["sin", "cos"] {
                let shape = call(trig, mul(var("n"), var(v)));
                let coeff = if let Some((_, a)) = &geometric {
                    if trig == "sin" {
                        continue;
                    }
                    a.clone()
                } else {
                    projection(shape.clone(), pi.clone())
                };
                let mode = mul(extension(Some(var("n"))), shape.clone());
                for n in [1., 2., 5.] {
                    check(&mode, &shape, n)?
                }
                for n in 1..=64 {
                    let mut env = HashMap::from([("n".into(), n as f64)]);
                    let c = separation::coefficient(&coeff, &env)?;
                    for (s, y) in SAMPLES.into_iter().zip(&mut values) {
                        env.insert(v.clone(), s * 2. * PI);
                        *y += c * eval(&shape, &env)?;
                    }
                }
                total = add(total, series(mul(coeff, mode)))
            }
            for (s, y) in SAMPLES.into_iter().zip(values) {
                close(y, eval(&side.data, &point(p, side.at, s * 2. * PI))?, 0.0005)?
            }
        }
    }
    let label = if infinite {
        "Poisson serisi"
    } else {
        "sonlu Fourier toplamı"
    };
    let domain = if lo == 0. {
        format!("0 ≤ r < {hi}, merkezde sınırlı")
    } else {
        format!("{lo} < r < {hi}")
    };
    answer(
        &p.func,
        if infinite { total } else { simplify(&total) },
        &format!("Kutupsal Laplace, {label}; {domain}, {v} mod 2π"),
    )
}

fn degenerate(p: &Problem) -> Answer {
    let (x, y) = (&p.x, &p.t);
    let xx = x.repeat(2);
    let yy = y.repeat(2);
    if p.coeffs.keys().any(|v| v != &xx && v != &yy && v != y) {
        return Err(UNSUPPORTED.into());
    }
    let swapped = free(&get(p, &yy)).contains(x);
    let (space, time, i) = if swapped { (y, x, 0) } else { (x, y, 1) };
    let lead = get(p, &time.repeat(2));
    if !regular(&p.residual, time, (0., f64::INFINITY), true)
        || !regular(&div(num(1.), lead.clone()), time, (0., f64::INFINITY), true)
    {
        return Err(DOMAIN.into());
    }
    let coeff = ratio(&div(get(p, &space.repeat(2)), lead.clone()));
    let damping = get(p, time);
    let epd = !is_zero(&damping);
    let mut f = None;
    let mut g = None;
    for c in &p.conditions {
        if !is_zero(&c.args[i])
            || c.args[1 - i] != var(space)
            || !bounded(&c.value, &[space])
            || !regular(&c.value, space, (f64::NEG_INFINITY, f64::INFINITY), false)
        {
            return Err(DATA.into());
        }
        if c.derivative.is_empty() && f.is_none() {
            f = Some(c.value.clone())
        } else if c.derivative == *time && g.is_none() {
            g = Some(c.value.clone())
        } else {
            return Err(DATA.into());
        }
    }
    let f = f.ok_or(DATA)?;
    let g = g.ok_or(DATA)?;
    let mut u = num(0.);
    if epd {
        let m = value(&ratio(&mul(div(damping, lead), var(time))))
            .filter(|v| *v > 0.)
            .ok_or(UNSUPPORTED)?;
        let speed = value(&coeff).filter(|a| *a < 0.).ok_or(UNSUPPORTED)?;
        if !is_zero(&g) {
            return Err(DATA.into());
        }
        if let Some(poly) = UniPoly::from_expr(&f, space) {
            let mut term = f.clone();
            u = f.clone();
            for j in 1..=poly.degree() / 2 {
                let k = 2. * j as f64;
                term = simplify(&mul(
                    div(num(-speed), mul(num(k), num(k - 1. + m))),
                    diff(&diff(&term, space)?, space)?,
                ));
                u = add(u, mul(term.clone(), pow(var(time), num(k))))
            }
        } else {
            for (n, shape) in trig_terms(&f, space).ok_or(UNSUPPORTED)? {
                let Some(w) = n else {
                    u = add(u, shape);
                    continue;
                };
                let phase = mul(mul(sqrt(num(-speed)), w), var(time));
                let factor = match m {
                    1. => Expr::CallMulti("bessel_j".into(), vec![num(0.), phase]),
                    2. => call("sinc", phase),
                    _ => return Err(UNSUPPORTED.into()),
                };
                u = add(u, mul(shape, factor))
            }
        }
    } else {
        let k = evolution::monomial(&coeff, time, 1)
            .and_then(|z| value(&z))
            .filter(|z| *z > 0.)
            .ok_or(UNSUPPORTED)?;
        for (data, slope) in [(&f, false), (&g, true)] {
            for (n, shape) in trig_terms(data, space).ok_or(UNSUPPORTED)? {
                let Some(w) = n else {
                    u = add(u, if slope { mul(shape, var(time)) } else { shape });
                    continue;
                };
                let scale = pow(mul(num(k), sq(w)), div(num(1.), num(3.)));
                let z = mul(scale.clone(), var(time));
                let ai = call("airy_ai", z.clone());
                let bi = call("airy_bi", z);
                // Ai Bi' − Ai' Bi = 1/π at zero.
                let factor = if slope {
                    div(
                        sub(mul(call("airy_ai", num(0.)), bi), mul(call("airy_bi", num(0.)), ai)),
                        scale,
                    )
                } else {
                    sub(
                        mul(call("airy_bi_prime", num(0.)), ai),
                        mul(call("airy_ai_prime", num(0.)), bi),
                    )
                };
                u = add(u, mul(shape, mul(var("π"), factor)))
            }
        }
    }
    let u = simplify(&u);
    for s in SAMPLES {
        let mut env = HashMap::from([(space.clone(), 3. * s - 1.), (time.clone(), 0.1 + 0.44 * s)]);
        residual(p, &u, &env)?;
        env.insert(time.clone(), 0.);
        close(eval(&u, &env)?, eval(&f, &env)?, 2e-7)?;
        close(derivative(&u, &env, time, 0.0002, 1)?, eval(&g, &env)?, 2e-6)?;
    }
    let name = if epd { "Euler–Poisson–Darboux" } else { "Tricomi / Airy" };
    answer(&p.func, u, &format!("{name}; {space} ∈ ℝ, {time} ≥ 0"))
}
