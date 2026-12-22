//! Sturm–Liouville bases and their weighted projections.
use super::*;
use crate::poly::rational_to_expr;
use crate::rational::Rational;
use std::f64::consts::PI;

// For order 0 or 1 each (shifted) half-period bracket contains exactly
// one positive zero. Keep the index symbolic in the solution tree.
pub(crate) fn special(name: &str, a: f64, b: f64) -> Result<f64, String> {
    if name == "jzero" {
        if !matches!(a, 0. | 1.) || b.fract() != 0. || !(1.0..=100000.).contains(&b) {
            return Err("Bessel sıfırı için mertebe 0 veya 1 ve pozitif tam indis gerekli.".into());
        }
        let mut z = (b + 0.5 * a - 0.25) * PI;
        let seed = z;
        for _ in 0..8 {
            let f = crate::special::bessel_j(a, z)?;
            let derivative = a * f / z - crate::special::bessel_j(a + 1., z)?;
            z -= f / derivative;
            if (f / derivative).abs() < 1e-14 * z && (seed - z).abs() < 0.5 {
                return Ok(z);
            }
        }
        return Err("Bessel sıfırı yakınsamadı.".into());
    }
    if a.fract() != 0. || !(0.0..=100000.).contains(&a) {
        return Err("Polinom derecesi geçersiz.".into());
    }
    let mut prev = 0.;
    let mut y = 1.;
    for i in 0..a as usize {
        let n = i as f64;
        let next = match name {
            "legendre_p" => ((2. * n + 1.) * b * y - n * prev) / (n + 1.),
            "laguerre_l" => ((2. * n + 1. - b) * y - n * prev) / (n + 1.),
            "chebyshev_t" if i == 0 => b,
            "chebyshev_t" => 2. * b * y - prev,
            _ => return Err(UNSUPPORTED.into()),
        };
        prev = y;
        y = next;
    }
    if y.is_finite() {
        Ok(y)
    } else {
        Err("Polinom değeri taştı.".into())
    }
}

pub(super) fn wave_factor(rate: Expr, speed: bool) -> Expr {
    if is_zero(&rate) {
        return if speed { var("t") } else { num(1.) };
    }
    let growing = value(&rate).is_some_and(|v| v > 0.);
    let w = sqrt(if growing { rate } else { neg(rate) });
    let phase = mul(w.clone(), var("t"));
    if speed {
        div(call(if growing { "sinh" } else { "sin" }, phase), w)
    } else {
        call(if growing { "cosh" } else { "cos" }, phase)
    }
}

struct Basis {
    name: &'static str,
    span: (Expr, Expr),
    phi: Expr,
    lambda: Expr,
    weight: Expr,
    norm: Expr,
    mean: Option<Expr>,
}
impl Basis {
    fn limits(&self) -> (f64, f64) {
        (
            value(&self.span.0).unwrap_or(f64::NEG_INFINITY),
            value(&self.span.1).unwrap_or(f64::INFINITY),
        )
    }
    fn projection(&self, x: &str, f: &Expr, mean: bool) -> Expr {
        let shape = if mean { num(1.) } else { self.phi.clone() };
        let norm = if mean { self.mean.clone().unwrap() } else { self.norm.clone() };
        // Laplace transform of L_n gives the coefficients of exp(-a x)
        // without evaluating a cancellation-prone improper integral.
        if self.name == "Laguerre" {
            let (scale, core) = crate::calculus::constant_factor(f, x);
            if let Expr::Call(g, u) = &core
                && g == "exp"
                && let Some((a, c)) = evolution::affine(u, x)
                && value(&a).is_some_and(|v| v < 0.)
            {
                let den = simplify(&sub(num(1.), a.clone()));
                let factor = if mean {
                    num(1.)
                } else {
                    pow(div(neg(a), den.clone()), var("n"))
                };
                return simplify(&mul(div(mul(scale, exp(c)), den), factor));
            }
        }
        let mut lo = self.span.0.clone();
        let mut hi = self.span.1.clone();
        let mut integrand = mul(mul(self.weight.clone(), shape), f.clone());
        if self.name == "Chebyshev" {
            lo = num(0.);
            hi = var("π");
            integrand = substitute(&integrand, x, &call("cos", var(x)));
        }
        div(integral("ξ", lo, hi, substitute(&integrand, x, &var("ξ"))), norm)
    }
}
struct Propagation {
    tau: Expr,
    growth: Expr,
    wave: bool,
}
impl Propagation {
    fn time(&self, lambda: Expr, speed: bool) -> Expr {
        if self.wave {
            return wave_factor(neg(lambda), speed);
        }
        exp(sub(self.growth.clone(), mul(self.tau.clone(), lambda)))
    }
}

pub(super) fn interval(p: &Problem, d: &Evolution, tau: Expr, growth: Expr) -> Answer {
    let [lo, hi] = &d.ends[..] else { return Err(DATA.into()) };
    let end = |kind| match kind {
        BoundaryKind::Value => Ok(End::Dirichlet),
        BoundaryKind::Slope(0.) => Ok(End::Neumann),
        _ => Err(UNSUPPORTED),
    };
    let i = Interval {
        a: lo.pos.clone(),
        length: simplify(&sub(hi.pos.clone(), lo.pos.clone())),
        ends: (end(lo.kind)?, end(hi.kind)?),
        values: (num(0.), num(0.)),
    };
    let w = frequency(&i);
    let basis = Basis {
        name: "Fourier",
        span: (lo.pos.clone(), hi.pos.clone()),
        phi: shape(&i, &w, &p.x),
        lambda: sq(w),
        weight: num(1.),
        norm: div(i.length.clone(), num(2.)),
        mean: (i.ends == (End::Neumann, End::Neumann)).then_some(i.length),
    };
    project(
        p,
        d,
        &basis,
        &Propagation {
            tau,
            growth,
            wave: false,
        },
    )
}

// Separate a common temporal factor before matching the spatial generator.
// Cross-checking each separated mode against the original PDE also tests the scale.
fn split(e: &Expr, x: &str) -> (Expr, Expr) {
    if !free(e).contains(x) {
        return (e.clone(), num(1.));
    }
    match e {
        Expr::Mul(a, b) | Expr::Div(a, b) => {
            let op = if matches!(e, Expr::Mul(..)) { mul } else { div };
            let (a, b1) = split(a, x);
            let (c, b2) = split(b, x);
            (simplify(&op(a, c)), simplify(&op(b1, b2)))
        }
        Expr::Neg(a) => {
            let (k, f) = split(a, x);
            (simplify(&neg(k)), f)
        }
        _ => (num(1.), e.clone()),
    }
}

fn multiple(e: &Expr, k: &Expr, x: &str) -> Result<Expr, String> {
    if is_zero(e) {
        return Ok(num(0.));
    }
    if free(k).contains("t")
        && let Some(poly) = crate::poly::MultiPoly::from_expr(e)
    {
        let divisor = UniPoly::from_expr(k, "t").ok_or(UNSUPPORTED)?;
        let mut groups = BTreeMap::new();
        for (powers, coeff) in poly.terms {
            let ix = powers.get(x).copied().unwrap_or(0);
            let it = powers.get("t").copied().unwrap_or(0) as usize;
            let row = groups.entry(ix).or_insert_with(Vec::new);
            row.resize(row.len().max(it + 1), Rational::from_int(0));
            row[it] = coeff;
        }
        let mut out = num(0.);
        for (i, cs) in groups {
            let (q, r) = UniPoly::from_coeffs(cs).div_rem(&divisor).ok_or(UNSUPPORTED)?;
            if !r.is_zero() || q.degree() > 0 {
                return Err(UNSUPPORTED.into());
            }
            let c = q.to_expr("t");
            out = add(out, if i == 0 { c } else { mul(c, pow(var(x), num(i as f64))) });
        }
        return Ok(simplify(&out));
    }
    let (c, f) = split(e, x);
    let factor = if c == *k {
        num(1.)
    } else if is_zero(&add(c.clone(), k.clone())) {
        num(-1.)
    } else {
        ratio(&div(c, k.clone()))
    };
    if value(&factor).is_none() {
        return Err(UNSUPPORTED.into());
    }
    Ok(simplify(&mul(factor, f)))
}

pub(super) fn solve(p: &Problem, d: &Evolution) -> Answer {
    let x = &p.x;
    let (mut k, mut a) = split(&d.a, x);
    // Simplification may already have distributed k(t) over a polynomial.
    if free(&a).contains("t") || UniPoly::from_expr(&a, x).is_some_and(|p| p.degree() == 2 && !p.coeffs[0].is_zero()) {
        let at_zero = at(&d.a, x, num(0.));
        k = if is_zero(&at_zero) { at(&d.a, x, num(1.)) } else { at_zero };
        a = multiple(&d.a, &k, x)?;
    }
    if value(&at(&a, x, num(0.5))).is_some_and(|v| v < 0.) {
        k = simplify(&neg(k));
        a = simplify(&neg(a))
    }
    let b = multiple(&d.b, &k, x)?;
    if free(&d.c).contains(x) {
        return Err(UNSUPPORTED.into());
    }
    let symbolic = k == var("k");
    let prop = if d.wave {
        if !symbolic && value(&k).is_none_or(|v| v <= 0.) || !is_zero(&d.c) {
            return Err(UNSUPPORTED.into());
        }
        Propagation {
            tau: k.clone(),
            growth: num(0.),
            wave: true,
        }
    } else {
        Propagation {
            tau: if symbolic {
                mul(k.clone(), var("t"))
            } else {
                evolution::clock(&k, "t")?
            },
            growth: primitive(&d.c, "t", var("t")),
            wave: false,
        }
    };
    let mut basis = if value(&a) == Some(1.) {
        if d.wave && d.ends.is_empty() && evolution::monomial(&b, x, 1).and_then(|e| value(&e)) == Some(-2.) {
            check_data(p, d, (f64::NEG_INFINITY, f64::INFINITY), false)?;
            let mut sum = num(0.);
            for (f, speed) in [(&d.f, false), (&d.g, true)] {
                for (n, shape) in polynomials("Hermite", f, x).ok_or(UNSUPPORTED)? {
                    let rate = simplify(&mul(mul(num(2.), n), k.clone()));
                    let mode = mul(shape.clone(), prop.time(rate, speed));
                    verify_mode(p, d, &mode, &shape, speed, (-1.5, 1.5), None)?;
                    sum = add(sum, mode);
                }
            }
            return verify_solution(
                p,
                d,
                simplify(&sum),
                (-1.5, 1.5),
                &format!("Sturm–Liouville, Hermite polinomları; {x} ∈ ℝ, t ≥ 0"),
            );
        }
        let dim = value(&ratio(&mul(b.clone(), var(x)))).or_else(|| {
            let (c, f) = split(&b, x);
            (f == div(num(1.), var(x))).then(|| value(&c)).flatten()
        });
        if !matches!(dim, Some(1. | 2.)) {
            return Err(UNSUPPORTED.into());
        }
        radial(p, d, dim == Some(2.))?
    } else if evolution::monomial(&a, x, 2).and_then(|e| value(&e)) == Some(1.) {
        let drift = evolution::monomial(&b, x, 1).ok_or(UNSUPPORTED)?;
        logarithmic(p, d, drift)?
    } else {
        let poly = UniPoly::from_expr(&a, x).ok_or(UNSUPPORTED)?;
        let drift = UniPoly::from_expr(&b, x).ok_or(UNSUPPORTED)?;
        let coefficients = |p: &UniPoly| p.coeffs.iter().map(|r| r.to_f64()).collect::<Vec<_>>();
        let name = match (&coefficients(&poly)[..], &coefficients(&drift)[..]) {
            ([1., 0., -1.], [0., -2.]) => "Legendre",
            ([1., 0., -1.], [0., -1.]) => "Chebyshev",
            ([0., 1.], [1., -1.]) => "Laguerre",
            _ => return Err(UNSUPPORTED.into()),
        };
        classical(p, d, name)?
    };
    if prop.wave {
        basis.lambda = simplify(&mul(k, basis.lambda))
    }
    let mut result = project(p, d, &basis, &prop)?;
    if symbolic {
        result.method.push_str(", k > 0")
    }
    Ok(result)
}

fn radial(p: &Problem, d: &Evolution, sphere: bool) -> Result<Basis, String> {
    let x = var(&p.x);
    if sphere
        && let [l, r] = &d.ends[..]
        && l.at > 0.
        && l.kind == BoundaryKind::Value
        && r.kind == BoundaryKind::Value
    {
        let length = sub(r.pos.clone(), l.pos.clone());
        let w = div(mul(var("n"), var("π")), length.clone());
        let phi = div(call("sin", mul(w.clone(), sub(x.clone(), l.pos.clone()))), x.clone());
        return Ok(Basis {
            name: "Küresel kabuk",
            span: (l.pos.clone(), r.pos.clone()),
            phi,
            lambda: sq(w),
            weight: sq(x),
            norm: div(length, num(2.)),
            mean: None,
        });
    }
    let right = match &d.ends[..] {
        [r] => r,
        [l, r] if l.at == 0. && matches!(l.kind, BoundaryKind::Slope(0.) | BoundaryKind::Bounded) => r,
        _ => return Err(DATA.into()),
    };
    let radius = right.pos.clone();
    if right.at <= 0. {
        return Err(DATA.into());
    }
    let n = var("n");
    let (name, z, order) = match (sphere, right.kind) {
        (true, BoundaryKind::Slope(h)) if h == 1. / right.at => ("Küresel", mul(sub(n, num(0.5)), var("π")), 0.),
        (true, BoundaryKind::Value) => ("Küresel", mul(n, var("π")), 0.),
        (false, BoundaryKind::Value) => ("Bessel J₀", Expr::CallMulti("jzero".into(), vec![num(0.), n]), 0.),
        (false, BoundaryKind::Slope(0.)) => ("Bessel J₀", Expr::CallMulti("jzero".into(), vec![num(1.), n]), 1.),
        _ => return Err(UNSUPPORTED.into()),
    };
    let w = div(z.clone(), radius.clone());
    let j = |n, a| Expr::CallMulti("bessel_j".into(), vec![num(n), a]);
    let half = div(sq(radius.clone()), num(2.));
    let (phi, norm, weight) = if sphere {
        (
            mul(w.clone(), call("sinc", mul(w.clone(), x.clone()))),
            div(radius.clone(), num(2.)),
            sq(x),
        )
    } else {
        (j(0., mul(w.clone(), x.clone())), mul(half.clone(), sq(j(1. - order, z))), x)
    };
    Ok(Basis {
        name,
        span: (num(0.), radius),
        lambda: sq(w),
        phi,
        weight,
        norm,
        mean: (order == 1.).then_some(half),
    })
}

fn logarithmic(p: &Problem, d: &Evolution, b: Expr) -> Result<Basis, String> {
    let [l, r] = &d.ends[..] else { return Err(DATA.into()) };
    if l.at <= 0. {
        return Err(DOMAIN.into());
    }
    let m = simplify(&div(sub(num(1.), b), num(2.)));
    let endpoint = |e: &Boundary| match e.kind {
        BoundaryKind::Value => Ok(End::Dirichlet),
        BoundaryKind::Slope(h) if value(&m) == Some(-h * e.at) => Ok(End::Neumann),
        _ => Err(UNSUPPORTED),
    };
    let i = Interval {
        a: num(0.),
        length: call("ln", div(r.pos.clone(), l.pos.clone())),
        ends: (endpoint(l)?, endpoint(r)?),
        values: (num(0.), num(0.)),
    };
    let w = frequency(&i);
    let x = var(&p.x);
    let phase = mul(w.clone(), call("ln", div(x.clone(), l.pos.clone())));
    let phi = mul(
        pow(x.clone(), m.clone()),
        call(if i.ends.0 == End::Dirichlet { "sin" } else { "cos" }, phase),
    );
    let nn = i.ends == (End::Neumann, End::Neumann);
    if nn && !is_zero(&m) {
        return Err(UNSUPPORTED.into());
    }
    Ok(Basis {
        name: "Euler",
        span: (l.pos.clone(), r.pos.clone()),
        phi,
        lambda: add(sq(w), sq(m.clone())),
        weight: pow(x, sub(num(-1.), mul(num(2.), m))),
        norm: div(i.length.clone(), num(2.)),
        mean: nn.then_some(i.length),
    })
}

fn classical(p: &Problem, d: &Evolution, name: &'static str) -> Result<Basis, String> {
    let n = var("n");
    let (function, span, lambda, weight, norm, mean) = match name {
        "Legendre" => (
            "legendre_p",
            (num(-1.), num(1.)),
            mul(n.clone(), add(n.clone(), num(1.))),
            num(1.),
            div(num(2.), add(mul(num(2.), n.clone()), num(1.))),
            num(2.),
        ),
        "Chebyshev" => (
            "chebyshev_t",
            (num(-1.), num(1.)),
            sq(n.clone()),
            num(1.),
            div(var("π"), num(2.)),
            var("π"),
        ),
        _ => (
            "laguerre_l",
            (num(0.), num_inf()),
            n.clone(),
            exp(neg(var(&p.x))),
            num(1.),
            num(1.),
        ),
    };
    if d.ends
        .iter()
        .any(|e| e.kind != BoundaryKind::Bounded || !(Some(e.at) == value(&span.0) || Some(e.at) == value(&span.1)))
    {
        return Err(DATA.into());
    }
    Ok(Basis {
        name,
        span,
        phi: Expr::CallMulti(function.into(), vec![n, var(&p.x)]),
        lambda,
        weight,
        norm,
        mean: Some(mean),
    })
}

// Generate the polynomial basis over Q, then triangular back-substitution
// gives the finite expansion without any fitted samples.
fn polynomial_basis(name: &str, degree: usize) -> Option<Vec<UniPoly>> {
    let mut basis = vec![UniPoly::constant(Rational::from_int(1))];
    let r = Rational::from_int;
    for j in 0..degree {
        let n = j as i128;
        let (a, b, c, den) = match name {
            "Legendre" => (2 * n + 1, 0, n, n + 1),
            "Chebyshev" => (if j == 0 { 1 } else { 2 }, 0, 1, 1),
            "Laguerre" => (-1, 2 * n + 1, n, n + 1),
            "Hermite" => (2, 0, 2 * n, 1),
            _ => return None,
        };
        let mut next = basis[j].mul(&UniPoly::from_coeffs(vec![r(b), r(a)]))?;
        if j > 0 {
            next = next.sub(&basis[j - 1].scale(r(c))?)?
        }
        basis.push(next.scale(Rational::new(1, den)?)?);
    }
    Some(basis)
}

pub(super) fn named(e: &Expr) -> Option<Expr> {
    let (f, n, arg) = match e {
        Expr::Call(f, arg) => {
            let (family, index) = f.split_once('_')?;
            (family, index.parse::<usize>().ok()?, arg.as_ref())
        }
        Expr::CallMulti(f, args) if args.len() == 2 => {
            let n = value(&args[0]).filter(|n| *n >= 0. && n.fract() == 0.)?;
            (f.as_str(), n as usize, &args[1])
        }
        _ => return None,
    };
    let family = match f {
        "P" | "legendre_p" | "LegendreP" => "Legendre",
        "H" | "hermite_h" | "HermiteH" => "Hermite",
        "T" | "chebyshev_t" | "ChebyshevT" => "Chebyshev",
        "L" | "laguerre_l" | "LaguerreL" => "Laguerre",
        _ => return None,
    };
    if n > 24 {
        return None;
    }
    let Expr::Var(x) = arg else { return None };
    Some(polynomial_basis(family, n)?.last()?.to_expr(x))
}

fn polynomials(name: &str, f: &Expr, x: &str) -> Option<Vec<(Expr, Expr)>> {
    let mut rest = UniPoly::from_expr(f, x)?;
    let basis = polynomial_basis(name, rest.degree())?;
    let mut out = vec![];
    while !rest.is_zero() {
        let n = rest.degree();
        let coeff = (rest.leading_coeff() / basis[n].leading_coeff())?;
        rest = rest.sub(&basis[n].scale(coeff)?)?;
        out.push((num(n as f64), mul(rational_to_expr(coeff), basis[n].to_expr(x))));
    }
    Some(out)
}

fn frequency_hint(e: &Expr, x: &str, log: bool) -> Option<f64> {
    match e {
        Expr::Call(f, u) if matches!(f.as_str(), "sin" | "cos" | "sinc") => {
            let derivative = diff(u, x).ok()?;
            if log {
                value(&at(&derivative, x, num(1.)))
            } else {
                value(&derivative)
            }
        }
        Expr::CallMulti(f, args) if f == "bessel_j" && args.len() == 2 && value(&args[0]) == Some(0.) => {
            value(&diff(&args[1], x).ok()?)
        }
        Expr::Mul(a, b) | Expr::Div(a, b) => frequency_hint(a, x, log).or_else(|| frequency_hint(b, x, log)),
        Expr::Neg(a) => frequency_hint(a, x, log),
        _ => None,
    }
}

fn finite(b: &Basis, f: &Expr, x: &str) -> Option<Vec<(Expr, Expr)>> {
    if is_zero(f) {
        return Some(vec![]);
    }
    if matches!(b.name, "Legendre" | "Chebyshev" | "Laguerre") {
        return polynomials(b.name, f, x);
    }
    let (lo, hi) = b.limits();
    let mut terms = vec![];
    split_sum(f, false, &mut terms);
    let mut out = vec![];
    for (term, minus) in terms {
        let term = if minus { neg(term) } else { term };
        if !free(&term).contains(x) && b.mean.is_some() {
            out.push((num(0.), term));
            continue;
        }
        let log = b.name == "Euler";
        let w = frequency_hint(&term, x, log)?.abs();
        let l = if log { (hi / lo).ln() } else { hi - lo };
        let n = (w * l / PI + 1e-10).round();
        if !(1.0..=10000.).contains(&n) {
            return None;
        }
        let mut ratio = None;
        for s in [0.0713, 0.231, 0.369, 0.483, 0.576, 0.733, 0.917, 0.963] {
            let env = HashMap::from([(x.into(), lo + s * (hi - lo)), ("n".into(), n)]);
            let (y, z) = (eval(&term, &env).ok()?, eval(&b.phi, &env).ok()?);
            if z.abs() > 1e-8 {
                ratio.get_or_insert(y / z);
            }
            if let Some(c) = ratio {
                close(y, c * z, 2e-10).ok()?
            }
        }
        ratio?;
        out.push((num(n), term))
    }
    Some(out)
}

fn project(p: &Problem, d: &Evolution, b: &Basis, prop: &Propagation) -> Answer {
    let (lo, hi) = b.limits();
    let x = &p.x;
    let radial = matches!(b.name, "Küresel" | "Bessel J₀");
    check_data(p, d, (lo, hi), radial || lo > 0.)?;
    if radial {
        for f in [&d.f, &d.g] {
            if value(&substitute(f, x, &num(0.))).is_none() {
                return Err("Merkezde sınırlı başlangıç verisi gerekli.".into());
            }
        }
    }
    let span = (lo, if hi.is_finite() { hi } else { 4. });
    let mut u = num(0.);
    let mut infinite = false;
    for (f, speed) in [(&d.f, false), (&d.g, true)] {
        if is_zero(f) {
            continue;
        }
        if let Some(terms) = finite(b, f, x) {
            for (n, shape) in terms {
                let lambda = if is_zero(&n) { num(0.) } else { at(&b.lambda, "n", n) };
                let mode = simplify(&mul(shape.clone(), prop.time(lambda, speed)));
                verify_mode(p, d, &mode, &shape, speed, span, None)?;
                u = add(u, mode);
            }
        } else {
            if !hi.is_finite()
                && !evolution::moderate(f, x)
                && !matches!(f,Expr::Call(g,arg) if g=="exp" && range(arg,x,0.,hi).is_some_and(|r|r.hi.is_finite()))
            {
                return Err(DOMAIN.into());
            }
            infinite = true;
            let coeff = b.projection(x, f, false);
            let mean = if b.mean.is_some() {
                let shape = num(1.);
                let mode = prop.time(num(0.), speed);
                verify_mode(p, d, &mode, &shape, speed, span, None)?;
                let c = b.projection(x, f, true);
                u = add(u, mul(c.clone(), mode));
                Some(c)
            } else {
                None
            };
            let mode = mul(b.phi.clone(), prop.time(b.lambda.clone(), speed));
            for n in [1., 2., 3., 5., 8.] {
                verify_mode(p, d, &mode, &b.phi, speed, span, Some(n))?;
            }
            trace(x, f, &b.phi, &coeff, mean.as_ref(), span, b.name)?;
            u = add(u, series(mul(coeff, mode)));
        }
    }
    let label = if infinite {
        "özfonksiyon serisi (kesin integral katsayıları)"
    } else {
        "sonlu özfonksiyon toplamı"
    };
    let domain = if radial {
        format!("0 ≤ {x} < {} (merkezde sınırlı)", latex(&b.span.1))
    } else {
        format!("{} < {x} < {}", latex(&b.span.0), latex(&b.span.1))
    };
    let method = format!("Sturm–Liouville, {} {label}; {domain}, t ≥ 0", b.name);
    if infinite {
        answer(&p.func, u, &method)
    } else {
        verify_solution(p, d, simplify(&u), span, &method)
    }
}

fn verify_mode(
    p: &Problem,
    d: &Evolution,
    mode: &Expr,
    shape: &Expr,
    speed: bool,
    span: (f64, f64),
    index: Option<f64>,
) -> Result<(), String> {
    for (i, s) in SAMPLES.iter().enumerate() {
        let mut env = point(p, span.0 + s * (span.1 - span.0), 0.0017 + 0.044 * i as f64);
        if d.a == var("k") {
            env.insert("k".into(), 0.6 + s);
        }
        if let Some(n) = index {
            env.insert("n".into(), n);
        }
        residual(p, mode, &env)?;
        for end in &d.ends {
            boundary(mode, &p.x, end, &env)?
        }
        env.insert("t".into(), 0.);
        let want = eval(shape, &env)?;
        close(eval(mode, &env)?, if speed { 0. } else { want }, 2e-7)?;
        if d.wave {
            close(derivative(mode, &env, "t", 0.0001, 1)?, if speed { want } else { 0. }, 2e-6)?
        }
    }
    Ok(())
}

// Validate the actual integral expressions by independent composite Gauss
// quadrature. This is only a trace check, never the returned coefficient.
pub(super) fn coefficient(c: &Expr, env: &Env) -> Result<f64, String> {
    match c {
        Expr::Integral { var, lower, upper, body } => {
            let lo = eval(lower, env)?;
            let hi = if **upper == num_inf() {
                f64::INFINITY
            } else {
                eval(upper, env)?
            };
            // Positive half of the eight-point Gauss–Legendre rule.
            const NODES: [(f64, f64); 4] = [
                (0.1834346424956498, 0.362683783378362),
                (0.525532409916329, 0.3137066458778873),
                (0.7966664774136267, 0.2223810344533745),
                (0.9602898564975363, 0.1012285362903763),
            ];
            let count = if hi.is_infinite() { 96 } else { 48 };
            let h = ((if hi.is_infinite() { 160. } else { hi }) - lo) / count as f64;
            let mut local = env.clone();
            let mut sum = 0.;
            for i in 0..count {
                for (node, weight) in NODES {
                    for sign in [-1., 1.] {
                        local.insert(var.clone(), lo + (i as f64 + 0.5 + 0.5 * sign * node) * h);
                        sum += weight * eval(body, &local)?;
                    }
                }
            }
            Ok(sum * h / 2.)
        }
        Expr::Div(a, b) => Ok(coefficient(a, env)? / coefficient(b, env)?),
        _ => eval(c, env),
    }
}

pub(super) fn trace(
    x: &str,
    f: &Expr,
    shape: &Expr,
    coeff: &Expr,
    mean: Option<&Expr>,
    span: (f64, f64),
    name: &str,
) -> Result<(), String> {
    let mut env = Env::new();
    let offset = mean.map(|c| coefficient(c, &env)).transpose()?.unwrap_or(0.);
    let mut values = [offset; 5];
    for n in 1..=64 {
        env.insert("n".into(), n as f64);
        let c = coefficient(coeff, &env)?;
        for (y, s) in values.iter_mut().zip(SAMPLES) {
            env.insert(x.into(), span.0 + s * (span.1 - span.0));
            *y += c * eval(shape, &env)?;
        }
    }
    for (y, s) in values.into_iter().zip(SAMPLES) {
        env.insert(x.into(), span.0 + s * (span.1 - span.0));
        close(y, eval(f, &env)?, if name == "Laguerre" { 0.004 } else { 0.00045 })?
    }
    Ok(())
}
