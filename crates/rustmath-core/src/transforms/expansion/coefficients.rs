//! Long division in increasing delay, without enumerating any poles.
//! The coefficient at a is N_a/D0 + sum_j (-D_j/D0) R_(a-j).
//! Store R in the basis p^r/D0^m (0 <= r < deg D0, m >= 1),
//! indexed by n = m*deg D0-r. Multiplying by feedback needs at most
//! one polynomial division per r. In particular n=1 is the entire jump.
use super::*;
use crate::transforms::numeric::{InverseLaplaceEstimate, checked, invert};
use crate::{BigFloat, BigInt, BigRational as Big};
use std::collections::btree_map::Entry;

pub(super) type Coefficient = BTreeMap<usize, Big>;
type Transition = Vec<Vec<(usize, Big)>>;
const MAX_ORDER: usize = 4096;

fn accumulate(out: &mut Coefficient, n: usize, c: Big) {
    if c.is_zero() {
        return;
    }
    match out.entry(n) {
        Entry::Vacant(e) => {
            e.insert(c);
        }
        Entry::Occupied(mut e) => {
            let sum = e.get().clone() + c;
            if sum.is_zero() {
                e.remove();
            } else {
                e.insert(sum);
            }
        }
    }
}

fn transition(b: &Poly, base: &Poly) -> Result<Transition> {
    let d = base.degree();
    let mut rows = Vec::with_capacity(d);
    for r in 0..d {
        let mut coeffs = vec![ZERO; r];
        coeffs.extend(&b.coeffs);
        let (carry, rem) = Poly::from_coeffs(coeffs).div_rem(base).ok_or(LIMIT)?;
        let mut row = Vec::new();
        for (offset, p) in [(r, carry), (d + r, rem)] {
            for (i, &v) in p.coeffs.iter().enumerate() {
                if !v.is_zero() {
                    row.push((offset - i, Big::from_rational(v)));
                }
            }
        }
        rows.push(row);
    }
    Ok(rows)
}

// Convert the exact rational only after all powers and factorials have
// been formed. BigFloat has a fixed number of *fractional* decimal places.
// Budget enough extra places to absorb multiplication by exp(x) or by
// a large coefficient, even if the final answer is close to zero.
pub(super) fn weighted(c: &Big, x: &Big) -> Result<BigFloat> {
    if x.is_zero() {
        return Ok(BigFloat::from_big_rational(c, 52));
    }
    let magnitude = BigFloat::from_big_rational(x, 8).to_f64().abs();
    let width = c
        .num
        .decimal_digits()
        .saturating_sub(c.den.decimal_digits());
    if magnitude > 800. || width > 400 {
        return Err(LIMIT);
    }
    let prec = 52 + width as u32 + (magnitude * std::f64::consts::LOG10_E).ceil() as u32;
    let factor = BigFloat::from_big_rational(x, prec).exp();
    Ok(BigFloat::from_big_rational(c, prec).mul(&factor))
}

fn repeated_pole(coef: &Coefficient, dt: Q, pole: Q) -> Result<BigFloat> {
    let u = Big::from_rational(dt);
    let mut sum = BigFloat::zero(52);
    let x = Big::from_rational(pole) * u.clone();
    for (&n, c) in coef {
        // The inverse of (s-pole)^(-n) is exp(pole*u) u^(n-1)/(n-1)!.
        // Keep the quotient unreduced to avoid a large gcd at every delay.
        let k = (n - 1) as u32;
        let weight = Big {
            num: c.num.clone() * u.num.pow(k),
            den: c.den.clone() * u.den.pow(k) * BigInt::factorial(k),
        };
        sum = sum.add(&weighted(&weight, &x)?);
    }
    Ok(sum)
}

// Verify reconstruction before either formatting or evaluating residues.
pub(super) fn verified_parts(num: &Poly, den: &Poly) -> Option<Vec<(Poly, u32, Poly)>> {
    let parts = crate::transforms::partial_fraction_terms_over_q(num, den)?;
    let mut check = Poly::zero();
    for (f, power, p) in &parts {
        if !(1..=2).contains(&f.degree())
            || p.is_zero()
            || p.degree() >= f.degree()
            || f.leading_coeff() != ONE
        {
            return None;
        }
        let (other, rem) = den.div_rem(&f.pow(*power)?)?;
        if !rem.is_zero() {
            return None;
        }
        check = check.add(&p.mul(&other)?)?;
    }
    (*num == check).then_some(parts)
}

// Convert to centered linear/quadratic blocks, keeping all
// multiplicities (no numerical pole clustering).
fn decompose(base: &Poly, n: usize) -> Option<Vec<Block>> {
    let d = base.degree();
    let m = n.div_ceil(d);
    if m * d > 64 {
        return None;
    }
    let num = Poly::var().pow((m * d - n) as u32)?;
    let den = base.pow(m as u32)?;
    let mut result = Vec::new();
    for (f, power, p) in verified_parts(&num, &den)? {
        let center = (f.coeffs[f.degree() - 1] / Q::from_int(-(f.degree() as i128)))?;
        let b = shift(&f, center).ok()?.coeffs[0];
        let p = shift(&p, center).ok()?;
        for (r, &v) in p.coeffs.iter().enumerate() {
            if !v.is_zero() {
                result.push(Block {
                    center,
                    b,
                    index: power as usize * f.degree() - r,
                    v,
                });
            }
        }
    }
    Some(result)
}

struct Block {
    center: Q,
    b: Q,
    index: usize,
    v: Q,
}

fn residues(
    coef: &Coefficient,
    base: &Poly,
    dt: Q,
    cache: &mut BTreeMap<usize, Option<Vec<Block>>>,
) -> Option<BigFloat> {
    let mut groups = BTreeMap::<(Q, Q), Coefficient>::new();
    for (&n, c) in coef {
        let blocks = cache
            .entry(n)
            .or_insert_with(|| decompose(base, n))
            .as_ref()?;
        for block in blocks {
            let group = groups.entry((block.center, block.b)).or_default();
            accumulate(group, block.index, c.clone() * Big::from_rational(block.v));
        }
    }
    let mut sum = BigFloat::zero(52);
    for ((center, b), terms) in groups {
        if terms.is_empty() {
            continue;
        }
        let value = if b.is_zero() {
            repeated_pole(&terms, dt, center)
        } else {
            super::quadratic::pair(&terms, dt, center, b)
        };
        sum = sum.add(&value.ok()?);
    }
    Some(sum)
}

// For an unresolved higher-degree factor, retain D0 in power form. The
// ordinary two independent quadratures must agree on each response.
fn residual(coef: &Coefficient, base: &Poly, dt: Q) -> Result<InverseLaplaceEstimate> {
    let d = base.degree();
    let mut val = 0.;
    let mut err = 0.;
    for (&n, c) in coef {
        let power = n.div_ceil(d);
        let r = power * d - n;
        let v = BigFloat::from_big_rational(c, 64).to_f64();
        if !v.is_finite() || v == 0. {
            return Err(LIMIT);
        }
        let mut num = Num(v);
        if r != 0 {
            num = Mul(
                num.into(),
                Pow(Var("s".into()).into(), Num(r as f64).into()).into(),
            );
        }
        let den = Pow(base.to_expr("s").into(), Num(power as f64).into());
        let term = Div(num.into(), den.into());
        let v = invert(&term, "s", dt.to_f64())
            .map_err(|_| "Gecikmeli rasyonel terim için ters Laplace yöntemleri uyuşmadı")?;
        val += v.value;
        err += v.error_estimate + 4. * f64::EPSILON * v.value.abs();
    }
    checked(val, err).map_err(|_| "Gecikmeli terimde sayısal iptal çok büyük")
}

fn near(t: Q, a: Q) -> bool {
    let x = t.to_f64();
    (x - a.to_f64()).abs() <= 32. * f64::EPSILON * x.abs()
}

impl Expansion {
    fn at(&self, t: Q) -> Result<InverseLaplaceEstimate> {
        let d = self.base.degree();
        if let (Some((&a, _)), Some((&h, _))) =
            (self.num.first_key_value(), self.feedback.first_key_value())
            && (t.to_f64() - a.to_f64()) / h.to_f64() > MAX_DELAYS as f64
            && self.num.len() == 1
        {
            return Err(LIMIT);
        }
        let mut queue: BTreeMap<Q, Coefficient> = BTreeMap::new();
        for (&a, p) in &self.num {
            // Feedback of a proper coefficient stays proper. Consequently
            // the first improper numerator cannot be cured by later terms.
            if p.degree() >= d
                && (a <= t
                    || near(t, a)
                    || self.num.first_key_value().is_some_and(|(&k, _)| k == a))
            {
                return Err(IMPULSE);
            }
            if a > t && !near(t, a) {
                continue;
            }
            let target = queue.entry(a).or_default();
            for (r, &v) in p.coeffs.iter().enumerate() {
                accumulate(target, d - r, Big::from_rational(v));
            }
        }
        let steps = self
            .feedback
            .iter()
            .map(|(&a, p)| Ok((a, transition(p, &self.base)?)))
            .collect::<Result<Vec<_>>>()?;
        let mut sum = BigFloat::zero(52);
        let mut error = 0.;
        let mut visits = 0;
        let mut cache = BTreeMap::new();
        let mut budget = 200_000usize;
        while let Some((a, coef)) = queue.pop_first() {
            if coef.is_empty() {
                continue;
            }
            visits += 1;
            if visits > MAX_DELAYS || coef.last_key_value().unwrap().0 > &MAX_ORDER {
                return Err(LIMIT);
            }
            if near(t, a) && coef.contains_key(&1) {
                return Err(JUMP);
            }
            if a >= t {
                continue;
            }
            let dt = (t - a).ok_or(LIMIT)?;
            if self.single_pole() {
                sum = sum.add(&repeated_pole(&coef, dt, self.pole)?);
            } else if d == 2 {
                sum = sum.add(&super::quadratic::pair(
                    &coef,
                    dt,
                    self.pole,
                    self.base.coeffs[0],
                )?);
            } else if let Some(value) = residues(&coef, &self.base, dt, &mut cache) {
                sum = sum.add(&value);
            } else {
                let out = residual(&coef, &self.base, dt)?;
                sum = sum.add(&BigFloat::parse_str(&out.value.to_string(), 52).ok_or(LIMIT)?);
                error += out.error_estimate + 4. * f64::EPSILON * out.value.abs();
            }
            for (delay, table) in &steps {
                let next = (a + *delay).ok_or(LIMIT)?;
                if next > t && !near(t, next) {
                    break;
                }
                let target = queue.entry(next).or_default();
                for (&n, c) in &coef {
                    let row = &table[(d - n % d) % d];
                    budget = budget.checked_sub(row.len()).ok_or(LIMIT)?;
                    for (dn, w) in row {
                        accumulate(target, n + dn, c.clone() * w.clone());
                    }
                }
                if queue.len() > MAX_DELAYS {
                    return Err(LIMIT);
                }
            }
        }
        let value = sum.to_f64();
        checked(value, error + 4. * f64::EPSILON * value.abs() + 1e-36)
            .map_err(|_| "Gecikme serisi istenen hassasiyette hesaplanamadı")
    }
}

pub(in crate::transforms) fn evaluate(
    f: &Expr,
    s: &str,
    t: f64,
) -> Option<std::result::Result<InverseLaplaceEstimate, String>> {
    let at = |parsed: Result<Fraction>| {
        parsed
            .and_then(Expansion::new)
            .and_then(|series| series.at(Q::from_f64_exact(t).ok_or(LIMIT)?))
            .map_err(str::to_owned)
    };
    if let Some(parsed) = parse(f, s, None) {
        return Some(at(parsed));
    }
    let fine = at(parse(f, s, Some(FINE))?);
    Some(fine.and_then(|v| {
        let coarse = at(parse(f, s, Some(COARSE)).ok_or(LIMIT)?)?;
        let err = (v.value - coarse.value).abs() + v.error_estimate + coarse.error_estimate;
        checked(v.value, err)
    }))
}
