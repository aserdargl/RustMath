//! Hypergeometric functions, incomplete gamma and beta functions, and the classical
//! orthogonal polynomials: values, derivatives and exact polynomials.
use crate::build::{add, div, mul, n, neg, pow, sub, v};
use crate::cas::{Expr, simplify};
use crate::poly::UniPoly;
use crate::rational::Rational;
use crate::special::{e1, gamma, lgamma};

const DOMAIN: &str = "Gerçel tanım kümesi dışında";
const LOST: &str = "Sonuç çift duyarlıkta güvenilir hesaplanamadı (basamak kaybı)";

fn terminates(a: f64) -> bool {
    a <= 0.0 && a.fract() == 0.0
}

/// `Σ Π(a)_k / Π(b)_k x^k / k!` with a check for lost digits.
fn series(top: &[f64], bottom: &[f64], x: f64) -> Result<f64, String> {
    let (mut term, mut sum, mut carry, mut largest) = (1.0f64, 1.0f64, 0.0f64, 1.0f64);
    for k in 0..20_000 {
        let k = f64::from(k);
        let up: f64 = top.iter().map(|a| a + k).product();
        if up == 0.0 {
            term = 0.0;
        } else {
            let down: f64 = bottom.iter().map(|b| b + k).product();
            if down == 0.0 {
                return Err(DOMAIN.into());
            }
            term *= up / down * x / (k + 1.0);
        }
        let y = term - carry;
        let next = sum + y;
        carry = (next - sum) - y;
        sum = next;
        largest = largest.max(term.abs());
        if !sum.is_finite() {
            return Err("Sonuç çift duyarlık aralığını aşıyor".into());
        }
        if term == 0.0 || (term.abs() < 1e-17 * sum.abs() && k > 2.0) {
            return if largest * 1e-16 > 1e-9 * sum.abs() { Err(LOST.into()) } else { Ok(sum) };
        }
    }
    Err("Seri yakınsamadı".into())
}

/// `pFq(top; bottom; x)`.
pub fn hypergeometric(top: &[f64], bottom: &[f64], x: f64) -> Result<f64, String> {
    if bottom.iter().any(|b| terminates(*b) && !top.iter().any(|a| terminates(*a) && a > b)) {
        return Err("Alt parametre sıfır veya negatif tam sayı olamaz".into());
    }
    let finite = x == 0.0 || top.iter().any(|a| terminates(*a));
    if finite {
        return series(top, bottom, x);
    }
    match (top, bottom) {
        ([a, b], [c]) => gauss(*a, *b, *c, x),
        ([a], [b]) if x < 0.0 => Ok(x.exp() * series(&[b - a], &[*b], -x)?),
        _ if top.len() <= bottom.len() => series(top, bottom, x),
        _ if top.len() == bottom.len() + 1 && x.abs() < 0.98 => series(top, bottom, x),
        _ => Err("Hipergeometrik seri bu noktada yakınsamıyor".into()),
    }
}

/// `₂F₁(a, b; c; x)` for real `x ≤ 1`.
fn gauss(a: f64, b: f64, c: f64, x: f64) -> Result<f64, String> {
    if x > 1.0 {
        return Err(DOMAIN.into());
    }
    if x == 1.0 {
        if c - a - b <= 0.0 {
            return Err("₂F₁ x = 1 noktasında ıraksar (c − a − b > 0 gerekir)".into());
        }
        if terminates(c - a) || terminates(c - b) {
            return Ok(0.0);
        }
        return Ok(gamma(c)? * gamma(c - a - b)? / (gamma(c - a)? * gamma(c - b)?));
    }
    if x < 0.0 {
        // Pfaff: the argument moves into (0, 1).
        return Ok((1.0 - x).powf(-a) * gauss_unit(a, c - b, c, x / (x - 1.0))?);
    }
    gauss_unit(a, b, c, x)
}

fn gauss_unit(a: f64, b: f64, c: f64, x: f64) -> Result<f64, String> {
    if x <= 0.5 || terminates(a) || terminates(b) {
        return series(&[a, b], &[c], x);
    }
    if 1.0 - x < 1e-12 {
        return Err(LOST.into());
    }
    // Taylor steps of the differential equation; each covers half the distance to 1.
    let mut at = 0.4;
    let mut y = series(&[a, b], &[c], at)?;
    let mut slope = a * b / c * series(&[a + 1.0, b + 1.0], &[c + 1.0], at)?;
    while at < x {
        let h = (0.4 * at.min(1.0 - at)).min(x - at);
        let (p0, p1) = (at * (1.0 - at), 1.0 - 2.0 * at);
        let (q0, q1) = (c - (a + b + 1.0) * at, -(a + b + 1.0));
        let (mut c0, mut c1) = (y, slope);
        let (mut power, mut sum, mut derivative) = (1.0, 0.0, 0.0);
        let mut k = 0.0;
        for _ in 0..80 {
            sum += c0 * power;
            derivative += (k + 1.0) * c1 * power;
            let c2 = (-(p1 * k + q0) * (k + 1.0) * c1 + (k * (k - 1.0) - q1 * k + a * b) * c0) / (p0 * (k + 1.0) * (k + 2.0));
            (c0, c1) = (c1, c2);
            power *= h;
            k += 1.0;
        }
        (y, slope) = (sum, derivative);
        at = if x - at <= h { x } else { at + h };
    }
    if y.is_finite() { Ok(y) } else { Err(LOST.into()) }
}

/// Regularised `(P(a, x), Q(a, x))` for `a > 0`, `x ≥ 0`.
pub fn gamma_ratios(a: f64, x: f64) -> Result<(f64, f64), String> {
    if a <= 0.0 || x < 0.0 || a.is_nan() || x.is_nan() {
        return Err(DOMAIN.into());
    }
    if x == 0.0 {
        return Ok((0.0, 1.0));
    }
    if x.is_infinite() {
        return Ok((1.0, 0.0));
    }
    let front = (a * x.ln() - x - lgamma(a)?).exp();
    if x < a + 1.0 {
        let (mut term, mut sum) = (1.0 / a, 1.0 / a);
        for k in 1..100_000 {
            term *= x / (a + f64::from(k));
            sum += term;
            if term < sum * 1e-17 {
                break;
            }
        }
        let p = front * sum;
        return Ok((p, 1.0 - p));
    }
    // Lentz's continued fraction
    let mut b = x + 1.0 - a;
    let mut c = 1e300;
    let mut d = 1.0 / b;
    let mut h = d;
    for k in 1..100_000 {
        let k = f64::from(k);
        let an = -k * (k - a);
        b += 2.0;
        d = 1.0 / nonzero(an * d + b);
        c = nonzero(b + an / c);
        let step = c * d;
        h *= step;
        if (step - 1.0).abs() < 1e-16 {
            break;
        }
    }
    let q = front * h;
    Ok((1.0 - q, q))
}

fn nonzero(x: f64) -> f64 {
    if x.abs() < 1e-300 { 1e-300 } else { x }
}

/// Lower incomplete gamma function `γ(a, x)`.
pub fn gamma_lower(a: f64, x: f64) -> Result<f64, String> {
    Ok(gamma_ratios(a, x)?.0 * gamma(a)?)
}

/// Upper incomplete gamma function `Γ(a, x)`; every real `a` when `x > 0`.
pub fn gamma_upper(a: f64, x: f64) -> Result<f64, String> {
    if a > 0.0 {
        return Ok(gamma_ratios(a, x)?.1 * gamma(a)?);
    }
    if x <= 0.0 || a < -60.0 {
        return Err(DOMAIN.into());
    }
    if a == 0.0 {
        return e1(x);
    }
    Ok((gamma_upper(a + 1.0, x)? - x.powf(a) * (-x).exp()) / a)
}

/// Regularised incomplete beta function `I_x(a, b)`.
pub fn beta_ratio(a: f64, b: f64, x: f64) -> Result<f64, String> {
    if a <= 0.0 || b <= 0.0 || !(0.0..=1.0).contains(&x) {
        return Err(DOMAIN.into());
    }
    if x == 0.0 || x == 1.0 {
        return Ok(x);
    }
    if x > (a + 1.0) / (a + b + 2.0) {
        return Ok(1.0 - beta_ratio(b, a, 1.0 - x)?);
    }
    let front = (lgamma(a + b)? - lgamma(a)? - lgamma(b)? + a * x.ln() + b * (-x).ln_1p()).exp();
    let mut c = 1.0;
    let mut d = 1.0 / nonzero(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..100_000 {
        let m = f64::from(m);
        let even = m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m));
        let odd = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
        let mut step = 1.0;
        for t in [even, odd] {
            d = 1.0 / nonzero(1.0 + t * d);
            c = nonzero(1.0 + t / c);
            step = c * d;
            h *= step;
        }
        if (step - 1.0).abs() < 1e-16 {
            break;
        }
    }
    Ok(front * h / a)
}

fn degree(k: f64) -> Result<u32, String> {
    if k.fract() == 0.0 && (0.0..=10_000.0).contains(&k) { Ok(k as u32) } else { Err("Polinom derecesi 0 ile 10000 arasında tam sayı olmalı".into()) }
}

fn recurrence(k: f64, first: f64, second: f64, step: impl Fn(f64, f64, f64) -> f64) -> Result<f64, String> {
    if k == -1.0 {
        return Ok(0.0);
    }
    let k = degree(k)?;
    let (mut a, mut b) = (first, second);
    for j in 1..k.max(1) {
        (a, b) = (b, step(f64::from(j), b, a));
    }
    Ok(if k == 0 { first } else { b })
}

/// Value of one of the functions of this module; `None` for other names.
pub fn eval_call(name: &str, args: &[f64]) -> Option<Result<f64, String>> {
    Some(match (name, args) {
        ("gammainc", [a, x]) => gamma_lower(*a, *x),
        ("uppergamma" | "Gamma", [a, x]) => gamma_upper(*a, *x),
        ("betainc", [a, b, x]) => beta_ratio(*a, *b, *x),
        ("hyp0f1", [b, x]) => hypergeometric(&[], &[*b], *x),
        ("hyp1f1", [a, b, x]) => hypergeometric(&[*a], &[*b], *x),
        ("hyp2f1", [a, b, c, x]) => hypergeometric(&[*a, *b], &[*c], *x),
        ("hyp1f2", [a, b, c, x]) => hypergeometric(&[*a], &[*b, *c], *x),
        ("hyp2f2", [a, b, c, d, x]) => hypergeometric(&[*a, *b], &[*c, *d], *x),
        ("hyp3f2", [a, b, c, d, e, x]) => hypergeometric(&[*a, *b, *c], &[*d, *e], *x),
        ("hermite", [k, x]) => recurrence(*k, 1.0, 2.0 * x, |j, b, a| 2.0 * x * b - 2.0 * j * a),
        ("chebyshev_u", [k, x]) => recurrence(*k, 1.0, 2.0 * x, |_, b, a| 2.0 * x * b - a),
        ("gegenbauer", [k, l, x]) => {
            recurrence(*k, 1.0, 2.0 * l * x, |j, b, a| (2.0 * (j + l) * x * b - (j + 2.0 * l - 1.0) * a) / (j + 1.0))
        }
        ("laguerre", [k, l, x]) => recurrence(*k, 1.0, 1.0 + l - x, |j, b, a| ((2.0 * j + 1.0 + l - x) * b - (j + l) * a) / (j + 1.0)),
        ("jacobi", [k, a, b, x]) => {
            let (al, be) = (*a, *b);
            recurrence(*k, 1.0, 0.5 * (al - be + (al + be + 2.0) * x), |j, p, o| {
                let m = j + 1.0;
                let s = 2.0 * m + al + be;
                ((s - 1.0) * (s * (s - 2.0) * x + al * al - be * be) * p - 2.0 * (m + al - 1.0) * (m + be - 1.0) * s * o)
                    / (2.0 * m * (m + al + be) * (s - 2.0))
            })
        }
        ("assoc_legendre", [l, m, x]) => associated_legendre(*l, *m, *x),
        _ => return None,
    })
}

/// `P_l^m(x)` with the Condon–Shortley phase, `0 ≤ m ≤ l`, `|x| ≤ 1`.
fn associated_legendre(l: f64, m: f64, x: f64) -> Result<f64, String> {
    if l == -1.0 {
        return Ok(0.0);
    }
    let (l, m) = (degree(l)?, degree(m)?);
    if x.abs() > 1.0 {
        return Err(DOMAIN.into());
    }
    if m > l {
        return Ok(0.0);
    }
    let root = (1.0 - x * x).sqrt();
    let mut b = (1..=m).fold(1.0, |p, k| -p * (2.0 * f64::from(k) - 1.0) * root);
    let mut a = 0.0;
    for j in m..l {
        let (j, m) = (f64::from(j), f64::from(m));
        (a, b) = (b, ((2.0 * j + 1.0) * x * b - (j + m) * a) / (j - m + 1.0));
    }
    Ok(b)
}

/// Derivative with respect to the last argument.
pub(crate) fn derivative(name: &str, args: &[Expr]) -> Option<Expr> {
    let multi = |name: &str, args: Vec<Expr>| Expr::CallMulti(name.into(), args);
    let (x, rest) = args.split_last()?;
    let up = |e: &Expr, k: f64| simplify(&add(e.clone(), n(k)));
    let shifted = |tops: usize| {
        let mut list: Vec<Expr> = rest.iter().map(|e| up(e, 1.0)).collect();
        list.push(x.clone());
        let product = |s: &[Expr]| s.iter().fold(n(1.0), |p, e| mul(p, e.clone()));
        mul(div(product(&rest[..tops]), product(&rest[tops..])), multi(name, list))
    };
    let weight = |a: &Expr| mul(pow(x.clone(), up(a, -1.0)), pow(v("e"), neg(x.clone())));
    Some(match (name, rest) {
        ("gammainc", [a]) => weight(a),
        ("uppergamma" | "Gamma", [a]) => neg(weight(a)),
        ("betainc", [a, b]) => div(
            mul(pow(x.clone(), up(a, -1.0)), pow(sub(n(1.0), x.clone()), up(b, -1.0))),
            multi("beta", vec![a.clone(), b.clone()]),
        ),
        ("hyp0f1", [_]) => shifted(0),
        ("hyp1f1", [_, _]) | ("hyp1f2", [_, _, _]) => shifted(1),
        ("hyp2f1", [_, _, _]) | ("hyp2f2", [_, _, _, _]) => shifted(2),
        ("hyp3f2", [_, _, _, _, _]) => shifted(3),
        ("hermite", [k]) => mul(mul(n(2.0), k.clone()), multi("hermite", vec![up(k, -1.0), x.clone()])),
        ("legendre_p", [k]) => multi("gegenbauer", vec![up(k, -1.0), n(1.5), x.clone()]),
        ("chebyshev_t", [k]) => mul(k.clone(), multi("chebyshev_u", vec![up(k, -1.0), x.clone()])),
        ("chebyshev_u", [k]) => mul(n(2.0), multi("gegenbauer", vec![up(k, -1.0), n(2.0), x.clone()])),
        ("laguerre_l", [k]) => neg(multi("laguerre", vec![up(k, -1.0), n(1.0), x.clone()])),
        ("laguerre", [k, l]) => neg(multi("laguerre", vec![up(k, -1.0), up(l, 1.0), x.clone()])),
        ("gegenbauer", [k, l]) => mul(mul(n(2.0), l.clone()), multi("gegenbauer", vec![up(k, -1.0), up(l, 1.0), x.clone()])),
        ("jacobi", [k, a, b]) => mul(
            div(simplify(&add(add(k.clone(), a.clone()), up(b, 1.0))), n(2.0)),
            multi("jacobi", vec![up(k, -1.0), up(a, 1.0), up(b, 1.0), x.clone()]),
        ),
        ("assoc_legendre", [l, m]) => div(
            sub(
                mul(mul(l.clone(), x.clone()), multi(name, args.to_vec())),
                mul(add(l.clone(), m.clone()), multi(name, vec![up(l, -1.0), m.clone(), x.clone()])),
            ),
            sub(pow(x.clone(), n(2.0)), n(1.0)),
        ),
        _ => return None,
    })
}

/// The polynomial itself, for a fixed degree and rational parameters.
pub fn polynomial(name: &str, parameters: &[Rational]) -> Option<UniPoly> {
    let int = Rational::from_int;
    let line = |a: Rational, b: Rational| UniPoly::from_coeffs(vec![a, b]);
    let (k, rest) = parameters.split_first()?;
    if k.den != 1 || !(0..=60).contains(&k.num) {
        return None;
    }
    // p₁ and p_{j+1} = (A + B x) p_j − C p_{j−1}
    type Step<'a> = Box<dyn Fn(Rational) -> Option<(UniPoly, Rational)> + 'a>;
    let (first, step): (UniPoly, Step) = match (name, rest) {
        ("hermite", []) => (line(int(0), int(2)), Box::new(move |j| Some((line(int(0), int(2)), (int(2) * j)?)))),
        ("chebyshev_t", []) => (line(int(0), int(1)), Box::new(move |_| Some((line(int(0), int(2)), int(1))))),
        ("chebyshev_u", []) => (line(int(0), int(2)), Box::new(move |_| Some((line(int(0), int(2)), int(1))))),
        ("legendre_p", []) => (
            line(int(0), int(1)),
            Box::new(move |j| {
                let m = (j + int(1))?;
                Some((line(int(0), (((int(2) * j)? + int(1))? / m)?), (j / m)?))
            }),
        ),
        ("laguerre_l", []) => return polynomial("laguerre", &[*k, int(0)]),
        ("laguerre", [l]) => {
            let l = *l;
            (
                line((int(1) + l)?, int(-1)),
                Box::new(move |j| {
                    let m = (j + int(1))?;
                    Some((line(((((int(2) * j)? + int(1))? + l)? / m)?, (int(-1) / m)?), ((j + l)? / m)?))
                }),
            )
        }
        ("gegenbauer", [l]) => {
            let l = *l;
            (
                line(int(0), (int(2) * l)?),
                Box::new(move |j| {
                    let m = (j + int(1))?;
                    Some((line(int(0), ((int(2) * (j + l)?)? / m)?), (((j + (int(2) * l)?)? - int(1))? / m)?))
                }),
            )
        }
        ("jacobi", [a, b]) => {
            let (a, b) = (*a, *b);
            let half = Rational::new(1, 2)?;
            (
                line((half * (a - b)?)?, (half * ((a + b)? + int(2))?)?),
                Box::new(move |j| {
                    let m = (j + int(1))?;
                    let s = (((int(2) * m)? + a)? + b)?;
                    let bottom = (((int(2) * m)? * ((m + a)? + b)?)? * (s - int(2))?)?;
                    let s1 = (s - int(1))?;
                    let constant = ((s1 * ((a * a)? - (b * b)?)?)? / bottom)?;
                    let slope = ((s1 * (s * (s - int(2))?)?)? / bottom)?;
                    let back = (((int(2) * ((m + a)? - int(1))?)? * (((m + b)? - int(1))? * s)?)? / bottom)?;
                    Some((line(constant, slope), back))
                }),
            )
        }
        _ => return None,
    };
    let (mut a, mut b) = (UniPoly::constant(int(1)), first);
    if k.num == 0 {
        return Some(a);
    }
    for j in 1..k.num {
        let (up, back) = step(int(j))?;
        let next = up.mul(&b)?.sub(&a.scale(back)?)?;
        (a, b) = (b, next);
    }
    Some(b)
}

/// LaTeX of the functions with their usual symbols.
pub(crate) fn latex(name: &str, args: &[String]) -> Option<String> {
    let (x, rest) = args.split_last()?;
    let split = |tops: usize| {
        format!("{{}}_{{{tops}}}F_{{{}}}\\left({}; {}; {x}\\right)", rest.len() - tops, rest[..tops].join(", "), rest[tops..].join(", "))
    };
    Some(match (name, rest) {
        ("gammainc", [a]) => format!("\\gamma\\left({a}, {x}\\right)"),
        ("uppergamma", [a]) => format!("\\Gamma\\left({a}, {x}\\right)"),
        ("betainc", [a, b]) => format!("I_{{{x}}}\\left({a}, {b}\\right)"),
        ("hyp0f1", [_]) => split(0),
        ("hyp1f1", [_, _]) | ("hyp1f2", [_, _, _]) => split(1),
        ("hyp2f1", [_, _, _]) | ("hyp2f2", [_, _, _, _]) => split(2),
        ("hyp3f2", [_, _, _, _, _]) => split(3),
        ("hermite", [k]) => format!("H_{{{k}}}\\left({x}\\right)"),
        ("chebyshev_u", [k]) => format!("U_{{{k}}}\\left({x}\\right)"),
        ("laguerre", [k, l]) => format!("L_{{{k}}}^{{\\left({l}\\right)}}\\left({x}\\right)"),
        ("gegenbauer", [k, l]) => format!("C_{{{k}}}^{{\\left({l}\\right)}}\\left({x}\\right)"),
        ("jacobi", [k, a, b]) => format!("P_{{{k}}}^{{\\left({a}, {b}\\right)}}\\left({x}\\right)"),
        ("assoc_legendre", [l, m]) => format!("P_{{{l}}}^{{{m}}}\\left({x}\\right)"),
        _ => return None,
    })
}

