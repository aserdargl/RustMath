//! Closed-form solutions of `a y'' + b y' + c y = 0` with rational functions as coefficients:
//! polynomial solutions, then cases 1 and 2 of Kovacic's algorithm for rational poles.
use std::collections::HashMap;

use super::{OdeSolution, finalize_explicit_candidate, special::linear_coeffs};
use crate::build::{add, call, div, mul, n, neg, pow, v};
use crate::calculus::symbolic_integrate;
use crate::cas::{Expr, eval, simplify};
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::Rational;

fn int(k: i128) -> Rational {
    Rational::from_int(k)
}

/// Quotient of polynomials in lowest terms with a monic denominator.
#[derive(Clone, Debug)]
struct Ratio {
    top: UniPoly,
    bottom: UniPoly,
}

impl Ratio {
    fn new(top: UniPoly, bottom: UniPoly) -> Option<Self> {
        if bottom.is_zero() {
            return None;
        }
        if top.is_zero() {
            return Some(Self::constant(int(0)));
        }
        let g = top.gcd(&bottom)?;
        let (top, bottom) = (top.div_rem(&g)?.0, bottom.div_rem(&g)?.0);
        let k = (int(1) / bottom.leading_coeff())?;
        Some(Self { top: top.scale(k)?, bottom: bottom.scale(k)? })
    }
    fn constant(c: Rational) -> Self {
        Self { top: UniPoly::constant(c), bottom: UniPoly::constant(int(1)) }
    }
    fn add(&self, o: &Self) -> Option<Self> {
        Self::new(self.top.mul(&o.bottom)?.add(&o.top.mul(&self.bottom)?)?, self.bottom.mul(&o.bottom)?)
    }
    fn mul(&self, o: &Self) -> Option<Self> {
        Self::new(self.top.mul(&o.top)?, self.bottom.mul(&o.bottom)?)
    }
    fn scale(&self, k: Rational) -> Option<Self> {
        Self::new(self.top.scale(k)?, self.bottom.clone())
    }
    fn sub(&self, o: &Self) -> Option<Self> {
        self.add(&o.scale(int(-1))?)
    }
    fn div(&self, o: &Self) -> Option<Self> {
        Self::new(self.top.mul(&o.bottom)?, self.bottom.mul(&o.top)?)
    }
    fn derivative(&self) -> Option<Self> {
        let up = self.top.derivative()?.mul(&self.bottom)?.sub(&self.top.mul(&self.bottom.derivative()?)?)?;
        Self::new(up, self.bottom.mul(&self.bottom)?)
    }
    fn from_expr(e: &Expr, x: &str) -> Option<Self> {
        if let Some(p) = UniPoly::from_expr(e, x) {
            return Self::new(p, UniPoly::constant(int(1)));
        }
        let of = |e: &Expr| Self::from_expr(e, x);
        match e {
            Expr::Add(a, b) => of(a)?.add(&of(b)?),
            Expr::Sub(a, b) => of(a)?.sub(&of(b)?),
            Expr::Mul(a, b) => of(a)?.mul(&of(b)?),
            Expr::Div(a, b) => of(a)?.div(&of(b)?),
            Expr::Neg(a) => of(a)?.scale(int(-1)),
            Expr::Pow(a, k) => {
                let k = eval(k, &HashMap::new()).ok().filter(|k| k.fract() == 0.0 && k.abs() <= 12.0)?;
                let base = of(a)?;
                let base = if k < 0.0 { Self::constant(int(1)).div(&base)? } else { base };
                (0..k.abs() as u32).try_fold(Self::constant(int(1)), |p, _| p.mul(&base))
            }
            _ => None,
        }
    }
    fn to_expr(&self, x: &str) -> Expr {
        if self.bottom.degree() == 0 {
            return self.top.to_expr(x);
        }
        div(self.top.to_expr(x), crate::poly::factor_expr(&self.bottom.to_expr(x)))
    }
}

/// `Σ_k coefficients[k] · P^{(k)} = 0` for a monic polynomial `P` of the given degree.
fn polynomial_solution(coefficients: &[Ratio], degree: usize) -> Option<UniPoly> {
    let common = coefficients.iter().try_fold(UniPoly::constant(int(1)), |acc, r| {
        let g = acc.gcd(&r.bottom)?;
        acc.mul(&r.bottom.div_rem(&g)?.0)
    })?;
    let cleared: Vec<UniPoly> = coefficients.iter().map(|r| r.top.mul(&common.div_rem(&r.bottom)?.0)).collect::<Option<_>>()?;
    // Image of x^j for every j; the one of x^degree moves to the right side.
    let mut images: Vec<UniPoly> = (0..=degree)
        .map(|j| {
            let mut p = monomial(j);
            let mut sum = UniPoly::zero();
            for a in &cleared {
                sum = sum.add(&a.mul(&p)?)?;
                p = p.derivative()?;
            }
            Some(sum)
        })
        .collect::<Option<_>>()?;
    let target = images.pop()?.scale(int(-1))?;
    let mut c = combination(&images, &target)?;
    c.push(int(1));
    Some(UniPoly::from_coeffs(c))
}

fn monomial(j: usize) -> UniPoly {
    let mut c = vec![int(0); j + 1];
    c[j] = int(1);
    UniPoly::from_coeffs(c)
}

/// Numbers `c` with `Σ c_j columns[j] = target`; free ones are zero.
fn combination(columns: &[UniPoly], target: &UniPoly) -> Option<Vec<Rational>> {
    let width = columns.len();
    let rows = columns.iter().chain([target]).map(|p| p.coeffs.len()).max()?;
    let entry = |p: &UniPoly, i: usize| p.coeffs.get(i).copied().unwrap_or(int(0));
    let mut m: Vec<Vec<Rational>> = (0..rows).map(|i| columns.iter().chain([target]).map(|p| entry(p, i)).collect()).collect();
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..width {
        let Some(k) = (r..rows).find(|&k| !m[k][c].is_zero()) else { continue };
        m.swap(r, k);
        let lead = m[r][c];
        for value in &mut m[r] {
            *value = (*value / lead)?;
        }
        let pivot = m[r].clone();
        for (k, row) in m.iter_mut().enumerate() {
            if k != r && !row[c].is_zero() {
                let f = row[c];
                for (value, p) in row.iter_mut().zip(&pivot) {
                    *value = (*value - (f * *p)?)?;
                }
            }
        }
        pivots.push(c);
        r += 1;
    }
    if m[r..].iter().any(|row| !row[width].is_zero()) {
        return None;
    }
    let mut c = vec![int(0); width];
    for (row, &p) in m.iter().zip(&pivots) {
        c[p] = row[width];
    }
    Some(c)
}

/// `(A, κ)` with `∫ W/P² = A W/P + κ ∫ W`, where `W'/W = l`.
fn reduce_integral(p: &UniPoly, l: &Ratio) -> Option<(UniPoly, Rational)> {
    // P A' − A P' + l A P + κ P² = 1, multiplied by the denominator of l
    let slope = p.derivative()?;
    let mut columns: Vec<UniPoly> = (0..=p.degree() + 4)
        .map(|j| {
            let a = monomial(j);
            let plain = p.mul(&a.derivative()?)?.sub(&a.mul(&slope)?)?;
            plain.mul(&l.bottom)?.add(&l.top.mul(&a)?.mul(p)?)
        })
        .collect::<Option<_>>()?;
    columns.push(p.mul(p)?.mul(&l.bottom)?);
    let mut c = combination(&columns, &l.bottom)?;
    let k = c.pop()?;
    Some((UniPoly::from_coeffs(c), k))
}

fn rational_sqrt(r: Rational) -> Option<Rational> {
    if r.num < 0 {
        return None;
    }
    let root = |k: i128| {
        let s = (k as f64).sqrt().round() as i128;
        (s.checked_mul(s) == Some(k)).then_some(s)
    };
    Rational::new(root(r.num)?, root(r.den)?)
}

/// `p(c + h)`.
fn shifted(p: &UniPoly, c: Rational) -> Option<UniPoly> {
    let base = UniPoly::from_coeffs(vec![c, int(1)]);
    p.coeffs.iter().rev().try_fold(UniPoly::zero(), |acc, a| acc.mul(&base)?.add(&UniPoly::constant(*a)))
}

/// First `count` coefficients of `top/bottom` as a power series; `bottom(0) ≠ 0`.
fn series(top: &[Rational], bottom: &[Rational], count: usize) -> Option<Vec<Rational>> {
    let get = |c: &[Rational], i: usize| c.get(i).copied().unwrap_or(int(0));
    let mut out: Vec<Rational> = Vec::new();
    for i in 0..count {
        let mut s = get(top, i);
        for (j, o) in out.iter().enumerate() {
            s = (s - (*o * get(bottom, i - j))?)?;
        }
        out.push((s / get(bottom, 0))?);
    }
    Some(out)
}

/// First `count` coefficients of the square root of a series with a square leading term.
fn series_sqrt(s: &[Rational], count: usize) -> Option<Vec<Rational>> {
    let mut out = vec![rational_sqrt(s[0])?];
    for i in 1..count {
        let mut rest = s.get(i).copied().unwrap_or(int(0));
        for j in 1..i {
            rest = (rest - (out[j] * out[i - j])?)?;
        }
        out.push((rest / (int(2) * out[0])?)?);
    }
    Some(out)
}

struct Place {
    /// `[√r]` at this place.
    root: Ratio,
    plus: Rational,
    minus: Rational,
}

fn pole(r: &Ratio, c: Rational, order: usize) -> Option<Option<Place>> {
    let top = shifted(&r.top, c)?;
    let bottom = shifted(&r.bottom, c)?;
    let s = series(&top.coeffs, &bottom.coeffs[order..], order + 1)?;
    let zero = Ratio::constant(int(0));
    let half = Rational::new(1, 2)?;
    let place = |root, plus, minus| Some(Some(Place { root, plus, minus }));
    match order {
        1 => place(zero, int(1), int(1)),
        2 => match rational_sqrt((int(1) + (int(4) * s[0])?)?) {
            Some(w) => place(zero, (half + (half * w)?)?, (half - (half * w)?)?),
            None => Some(None),
        },
        _ if order % 2 == 1 => Some(None),
        _ => {
            let k = order / 2;
            let Some(w) = series_sqrt(&s, k - 1) else { return Some(None) };
            // [√r] = Σ w_i h^{i-k}, i ≤ k − 2; b compares the coefficient of h^{-(k+1)}.
            let mut square = int(0);
            for i in 0..w.len() {
                if let Some(other) = (k - 1).checked_sub(i).and_then(|j| w.get(j)) {
                    square = (square + (w[i] * *other)?)?;
                }
            }
            let b = (s[k - 1] - square)?;
            let factor = UniPoly::from_coeffs(vec![-c, int(1)]);
            let mut root = zero;
            for (i, wi) in w.iter().enumerate() {
                root = root.add(&Ratio::new(UniPoly::constant(*wi), factor.pow((k - i) as u32)?)?)?;
            }
            let q = (b / w[0])?;
            place(root, (half * (int(k as i128) + q)?)?, (half * (int(k as i128) - q)?)?)
        }
    }
}

fn infinity(r: &Ratio) -> Option<Option<Place>> {
    let order = r.bottom.degree() as i64 - r.top.degree() as i64;
    let zero = Ratio::constant(int(0));
    let half = Rational::new(1, 2)?;
    let lead = r.top.leading_coeff();
    let place = |root, plus, minus| Some(Some(Place { root, plus, minus }));
    if order > 2 {
        return place(zero, int(0), int(1));
    }
    if order == 2 {
        return match rational_sqrt((int(1) + (int(4) * lead)?)?) {
            Some(w) => place(zero, (half + (half * w)?)?, (half - (half * w)?)?),
            None => Some(None),
        };
    }
    if order % 2 != 0 {
        return Some(None);
    }
    let k = (-order / 2) as usize;
    let reversed = |p: &UniPoly| -> Vec<Rational> { p.coeffs.iter().rev().copied().collect() };
    let s = series(&reversed(&r.top), &reversed(&r.bottom), k + 2)?;
    let Some(w) = series_sqrt(&s, k + 1) else { return Some(None) };
    let mut square = int(0);
    for i in 0..w.len() {
        if let Some(other) = (k + 1).checked_sub(i).and_then(|j| w.get(j)) {
            square = (square + (w[i] * *other)?)?;
        }
    }
    let q = ((s[k + 1] - square)? / w[0])?;
    let root = UniPoly::from_coeffs(w.iter().rev().copied().collect());
    place(Ratio::new(root, UniPoly::constant(int(1)))?, (half * (q - int(k as i128))?)?, (half * (-q - int(k as i128))?)?)
}

fn natural(d: Rational) -> Option<usize> {
    (d.den == 1 && (0..=20).contains(&d.num)).then_some(d.num as usize)
}

/// Solutions `P exp ∫ω` of `z'' = r z`.
fn case_one(r: &Ratio, poles: &[(Rational, usize)]) -> Option<Vec<(UniPoly, Ratio)>> {
    let places: Option<Vec<Place>> = poles.iter().map(|&(c, k)| pole(r, c, k)?).collect();
    let (Some(places), Some(end)) = (places, infinity(r)?) else { return Some(Vec::new()) };
    let mut out = Vec::new();
    for signs in 0..1u32 << (places.len() + 1) {
        let up = |i: usize| signs >> i & 1 == 0;
        let last = places.len();
        let mut d = if up(last) { end.plus } else { end.minus };
        let mut w = end.root.scale(int(if up(last) { 1 } else { -1 }))?;
        for (i, (p, (c, _))) in places.iter().zip(poles).enumerate() {
            let alpha = if up(i) { p.plus } else { p.minus };
            d = (d - alpha)?;
            let simple = Ratio::new(UniPoly::constant(alpha), UniPoly::from_coeffs(vec![-*c, int(1)]))?;
            w = w.add(&p.root.scale(int(if up(i) { 1 } else { -1 }))?)?.add(&simple)?;
        }
        let Some(d) = natural(d) else { continue };
        let rest = w.derivative()?.add(&w.mul(&w)?)?.sub(r)?;
        if let Some(p) = polynomial_solution(&[rest, w.scale(int(2))?, Ratio::constant(int(1))], d) {
            out.push((p, w));
        }
    }
    Some(out)
}

/// `(φ, 4r − 2φ' − φ²)` with solutions `exp ½∫(φ ± √…)`.
fn case_two(r: &Ratio, poles: &[(Rational, usize)]) -> Option<Option<(Ratio, Ratio)>> {
    let around = |b: Rational| -> Option<Vec<i128>> {
        let mut e = vec![2];
        if let Some(w) = rational_sqrt((int(1) + (int(4) * b)?)?) {
            for s in [2, -2] {
                let k = (int(2) + (int(s) * w)?)?;
                if k.den == 1 && !e.contains(&k.num) {
                    e.push(k.num);
                }
            }
        }
        Some(e)
    };
    let mut sets = Vec::new();
    for &(c, k) in poles {
        sets.push(match k {
            1 => vec![4],
            2 => {
                let s = series(&shifted(&r.top, c)?.coeffs, &shifted(&r.bottom, c)?.coeffs[2..], 1)?;
                around(s[0])?
            }
            k => vec![k as i128],
        });
    }
    let order = r.bottom.degree() as i128 - r.top.degree() as i128;
    let end = match order {
        3.. => vec![0, 2, 4],
        2 => around(r.top.leading_coeff())?,
        _ => vec![order],
    };
    let total: usize = sets.iter().map(Vec::len).product();
    for last in end {
        for mut code in 0..total {
            let mut d = last;
            let mut theta = Ratio::constant(int(0));
            for (set, (c, _)) in sets.iter().zip(poles) {
                let e = set[code % set.len()];
                code /= set.len();
                d -= e;
                theta = theta.add(&Ratio::new(UniPoly::constant(Rational::new(e, 2)?), UniPoly::from_coeffs(vec![-*c, int(1)]))?)?;
            }
            let Some(d) = Rational::new(d, 2).and_then(natural) else { continue };
            let d1 = theta.derivative()?;
            let square = theta.mul(&theta)?;
            let c0 = d1.derivative()?.add(&theta.mul(&d1)?.scale(int(3))?)?.add(&square.mul(&theta)?)?;
            let c0 = c0.sub(&r.mul(&theta)?.scale(int(4))?)?.sub(&r.derivative()?.scale(int(2))?)?;
            let c1 = square.scale(int(3))?.add(&d1.scale(int(3))?)?.sub(&r.scale(int(4))?)?;
            if let Some(p) = polynomial_solution(&[c0, c1, theta.scale(int(3))?, Ratio::constant(int(1))], d) {
                let phi = theta.add(&Ratio::new(p.derivative()?, p)?)?;
                let disc = r.scale(int(4))?.sub(&phi.derivative()?.scale(int(2))?)?.sub(&phi.mul(&phi)?)?;
                return Some(Some((phi, disc)));
            }
        }
    }
    Some(None)
}

/// `exp(E)` with logarithms turned into powers.
fn exponential(e: &Expr) -> Expr {
    fn terms(e: &Expr, sign: f64, out: &mut Vec<(f64, Expr)>) {
        match e {
            Expr::Add(a, b) => {
                terms(a, sign, out);
                terms(b, sign, out);
            }
            Expr::Sub(a, b) => {
                terms(a, sign, out);
                terms(b, -sign, out);
            }
            Expr::Neg(a) => terms(a, -sign, out),
            other => out.push((sign, other.clone())),
        }
    }
    fn logarithm(e: &Expr) -> Option<(f64, Expr)> {
        let number = |e: &Expr| eval(e, &HashMap::new()).ok();
        match e {
            Expr::Call(f, u) if f == "ln" => Some((1.0, (**u).clone())),
            Expr::Mul(a, b) => {
                if let Some(k) = number(a) {
                    logarithm(b).map(|(c, u)| (k * c, u))
                } else {
                    logarithm(a).zip(number(b)).map(|((c, u), k)| (k * c, u))
                }
            }
            Expr::Div(a, b) => logarithm(a).zip(number(b)).map(|((c, u), k)| (c / k, u)),
            Expr::Neg(a) => logarithm(a).map(|(c, u)| (-c, u)),
            _ => None,
        }
    }
    let mut list = Vec::new();
    terms(e, 1.0, &mut list);
    let (mut product, mut bottom, mut rest) = (n(1.0), n(1.0), n(0.0));
    for (sign, t) in list {
        match logarithm(&t) {
            Some((k, u)) => {
                let k = k * sign;
                // The sign of the base only changes the free constant.
                let base = match u {
                    Expr::Abs(inner) if k.fract() == 0.0 => *inner,
                    other => other,
                };
                let below = k < 0.0;
                let k = k.abs();
                let k = (1..=24).find(|d| (k * f64::from(*d) - (k * f64::from(*d)).round()).abs() < 1e-9).and_then(|d| Rational::new((k * f64::from(d)).round() as i128, i128::from(d))).map_or(n(k), rational_to_expr);
                let power = pow(base, k);
                if below {
                    bottom = mul(bottom, power);
                } else {
                    product = mul(product, power);
                }
            }
            None => rest = add(rest, mul(n(sign), t)),
        }
    }
    let rest = simplify(&rest);
    let top = simplify(&if rest == n(0.0) { product } else { mul(product, pow(v("e"), rest)) });
    let bottom = simplify(&bottom);
    if bottom == n(1.0) { top } else { div(top, bottom) }
}

pub(super) fn solve(residual: &Expr, func: &str, x: &str, ics: &[(f64, usize, f64)], ic_error: &mut Option<String>) -> Option<OdeSolution> {
    let c = linear_coeffs(residual, func, x)?;
    let [a0, a1, a2] = [0, 1, 2].map(|i| Ratio::from_expr(&c[i], x));
    let a2 = a2?;
    let (p, q) = (a1?.div(&a2)?, a0?.div(&a2)?);
    // y = z exp(−½∫p):  z'' = r z
    let r = p.derivative()?.scale(Rational::new(1, 2)?)?.add(&p.mul(&p)?.scale(Rational::new(1, 4)?)?)?.sub(&q)?;
    let integral = |w: &Ratio| symbolic_integrate(&w.to_expr(x), x).ok();
    let weight = |k: Rational| -> Option<Expr> { Some(exponential(&integral(&p.scale(k)?)?)) };
    let constants = ["C1".to_string(), "C2".to_string()];
    let mut finish = |y1: &Expr, y2: &Expr, method: &str| {
        let y = add(mul(v("C1"), y1.clone()), mul(v("C2"), y2.clone()));
        finalize_explicit_candidate(residual, &y, func, x, 2, &constants, ics, method, ic_error)
    };
    let independent = |a: &Expr, b: &Expr| {
        let ratio = |t: f64| -> Option<f64> {
            let env = HashMap::from([(x.to_string(), t)]);
            Some(eval(a, &env).ok()? / eval(b, &env).ok()?).filter(|r| r.is_finite())
        };
        let r: Vec<f64> = [0.3, 0.9, 1.7, 2.6].into_iter().filter_map(ratio).collect();
        r.len() > 1 && r.iter().any(|v| (v - r[0]).abs() > 1e-7 * (1.0 + r[0].abs()))
    };
    // y = P exp ∫(ω − p/2), and the second solution y ∫ exp(−2∫ω)/P²
    let half = p.scale(Rational::new(1, 2)?)?;
    let first = |poly: &UniPoly, w: &Ratio| -> Option<Expr> {
        Some(simplify(&mul(poly.to_expr(x), exponential(&integral(&w.sub(&half)?)?))))
    };
    let second = |poly: &UniPoly, w: &Ratio| -> Option<Expr> {
        let l = w.scale(int(-2))?;
        let (a, k) = reduce_integral(poly, &l)?;
        let weight = exponential(&integral(&l)?);
        let front = exponential(&integral(&w.sub(&half)?)?);
        let mut y = simplify(&mul(a.to_expr(x), simplify(&mul(front.clone(), weight.clone()))));
        if !k.is_zero() {
            let rest = mul(poly.to_expr(x), mul(front, symbolic_integrate(&weight, x).ok()?));
            y = add(y, simplify(&mul(rational_to_expr(k), rest)));
        }
        let (short, open) = (crate::tidy::tidy(&simplify(&y)), simplify(&crate::poly::expand(&y)));
        let size = |e: &Expr| crate::cas::expr_to_latex(e).len();
        Some(if size(&open) < size(&short) { open } else { short })
    };

    // Constant r: elementary oscillation or growth.
    if r.top.degree() == 0 && r.bottom.degree() == 0 {
        let k = r.top.coeffs.first().copied().unwrap_or(int(0));
        let w = weight(Rational::new(-1, 2)?)?;
        let rate = simplify(&call("sqrt", rational_to_expr(k.abs()?)));
        let angle = simplify(&mul(rate, v(x)));
        let (u1, u2) = match k.num.signum() {
            0 => (n(1.0), v(x)),
            1 => (pow(v("e"), angle.clone()), pow(v("e"), neg(angle))),
            _ => (call("cos", angle.clone()), call("sin", angle)),
        };
        return finish(&simplify(&mul(w.clone(), u1)), &simplify(&mul(w, u2)), "Normal biçime indirgeme (z'' = k z)");
    }
    // Polynomial solutions.
    let mut found: Vec<UniPoly> = Vec::new();
    for d in 0..=12 {
        if let Some(p) = polynomial_solution(&[q.clone(), p.clone(), Ratio::constant(int(1))], d) {
            found.push(p);
            if let [a, b] = &found[..] {
                return finish(&a.to_expr(x), &b.to_expr(x), "Polinom çözümler");
            }
        }
    }
    if let Some(poly) = found.first()
        && let Some(y2) = second(poly, &half)
        && let Some(s) = finish(&poly.to_expr(x), &y2, "Polinom çözüm ve mertebe düşürme")
    {
        return Some(s);
    }
    // z'' = (k + m/x²) z: √x times modified or ordinary Bessel functions
    let square = UniPoly::from_coeffs(vec![int(0), int(0), int(1)]);
    if r.bottom == square && r.top.degree() == 2 && r.top.coeffs[1].is_zero() {
        let (m, k) = (r.top.coeffs[0], r.top.coeffs[2]);
        let order = rational_sqrt((m + Rational::new(1, 4)?)?);
        // Half-integer orders are elementary and handled below.
        if let Some(order) = order.filter(|o| o.den != 2) {
            let w = simplify(&mul(weight(Rational::new(-1, 2)?)?, call("sqrt", v(x))));
            let argument = simplify(&mul(call("sqrt", rational_to_expr(k.abs()?)), v(x)));
            let names = if k.num > 0 { ["bessel_i", "bessel_k"] } else { ["bessel_j", "bessel_y"] };
            let [u1, u2] = names.map(|f| mul(w.clone(), Expr::CallMulti(f.into(), vec![rational_to_expr(order), argument.clone()])));
            return finish(&u1, &u2, "Bessel denklemine indirgeme");
        }
    }
    // Kovacic: every pole of r must be rational.
    let mut poles = Vec::new();
    for (f, k) in crate::algebra::factor_poly(&r.bottom)?.factors {
        if f.degree() != 1 {
            return None;
        }
        poles.push((((-f.coeffs[0]) / f.coeffs[1])?, k as usize));
    }
    if poles.len() > 6 {
        return None;
    }
    let list = case_one(&r, &poles)?;
    let mut solutions: Vec<Expr> = Vec::new();
    for (poly, w) in &list {
        let Some(y) = first(poly, w) else { continue };
        if solutions.iter().all(|s| independent(s, &y)) {
            solutions.push(y);
        }
        if let [y1, y2] = &solutions[..] {
            return finish(y1, y2, "Kovacic yöntemi (1. durum)");
        }
    }
    if let Some((poly, w)) = list.first() {
        return finish(&first(poly, w)?, &second(poly, w)?, "Kovacic yöntemi (1. durum) ve mertebe düşürme");
    }
    let (phi, disc) = case_two(&r, &poles)??;
    let front = exponential(&integral(&phi.sub(&p)?.scale(Rational::new(1, 2)?)?)?);
    let sample = [0.37, 1.3, 2.9].into_iter().find_map(|t| Some(disc.top.eval_f64(t) / disc.bottom.eval_f64(t)).filter(|d| d.is_finite() && *d != 0.0))?;
    let inside = if sample > 0.0 { disc } else { disc.scale(int(-1))? };
    let root = crate::tidy::tidy(&simplify(&call("sqrt", inside.to_expr(x))));
    let phase = simplify(&div(symbolic_integrate(&root, x).ok()?, n(2.0)));
    let (u1, u2) = if sample > 0.0 {
        (pow(v("e"), phase.clone()), pow(v("e"), neg(phase)))
    } else {
        (call("cos", phase.clone()), call("sin", phase))
    };
    finish(&simplify(&mul(front.clone(), u1)), &simplify(&mul(front, u2)), "Kovacic yöntemi (2. durum)")
}
