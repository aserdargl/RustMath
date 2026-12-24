//! Lattice reduction (LLL) and integer relations between real numbers.
use std::collections::HashMap;

use crate::bigint::{BigInt, BigRational};

fn dot(a: &[BigInt], b: &[BigInt]) -> BigInt {
    a.iter().zip(b).fold(BigInt::zero(), |s, (x, y)| s + x.clone() * y.clone())
}

fn quotient(a: &BigInt, b: &BigInt) -> BigInt {
    BigRational::new(a.clone(), b.clone()).map_or_else(BigInt::zero, |r| r.round_half_away())
}

/// LLL-reduced basis (δ = 3/4) of linearly independent integer rows, in exact arithmetic.
pub fn lll(basis: &[Vec<BigInt>]) -> Result<Vec<Vec<BigInt>>, String> {
    let mut b = basis.to_vec();
    let count = b.len();
    if count == 0 || b.iter().any(|r| r.len() != b[0].len()) {
        return Err("Taban satırları eşit uzunlukta olmalı".into());
    }
    // Integral version of Gram–Schmidt (Cohen, algorithm 2.6.7): d[i], λ[i][j] are integers.
    let mut d = vec![BigInt::one(); count + 1];
    let mut lambda = vec![vec![BigInt::zero(); count]; count];
    let exact = |a: BigInt, b: &BigInt| a.checked_div(b).unwrap_or_else(BigInt::zero);
    let (mut k, mut done) = (0usize, 0usize);
    while k < count {
        if k >= done {
            for j in 0..=k {
                let mut u = dot(&b[k], &b[j]);
                for i in 0..j {
                    u = exact(d[i + 1].clone() * u - lambda[k][i].clone() * lambda[j][i].clone(), &d[i]);
                }
                if j < k {
                    lambda[k][j] = u;
                } else {
                    if u.is_zero() {
                        return Err("Taban satırları doğrusal bağımlı".into());
                    }
                    d[k + 1] = u;
                }
            }
            done = k + 1;
        }
        let reduce = |k: usize, l: usize, b: &mut Vec<Vec<BigInt>>, lambda: &mut Vec<Vec<BigInt>>| {
            let two = BigInt::from_i64(2);
            if two * lambda[k][l].abs() > d[l + 1] {
                let q = quotient(&lambda[k][l], &d[l + 1]);
                let row = b[l].clone();
                for (x, y) in b[k].iter_mut().zip(&row) {
                    *x = x.clone() - q.clone() * y.clone();
                }
                lambda[k][l] = lambda[k][l].clone() - q.clone() * d[l + 1].clone();
                for i in 0..l {
                    lambda[k][i] = lambda[k][i].clone() - q.clone() * lambda[l][i].clone();
                }
            }
        };
        if k == 0 {
            k = 1;
            continue;
        }
        reduce(k, k - 1, &mut b, &mut lambda);
        let l = lambda[k][k - 1].clone();
        let left = BigInt::from_i64(4) * d[k + 1].clone() * d[k - 1].clone();
        let right = BigInt::from_i64(3) * d[k].clone() * d[k].clone() - BigInt::from_i64(4) * l.clone() * l.clone();
        if left < right {
            b.swap(k, k - 1);
            for j in 0..k - 1 {
                let t = lambda[k][j].clone();
                lambda[k][j] = lambda[k - 1][j].clone();
                lambda[k - 1][j] = t;
            }
            let new = exact(d[k - 1].clone() * d[k + 1].clone() + l.clone() * l.clone(), &d[k]);
            for row in &mut lambda[k + 1..done.max(k + 1)] {
                let t = row[k].clone();
                row[k] = exact(d[k + 1].clone() * row[k - 1].clone() - l.clone() * t.clone(), &d[k]);
                row[k - 1] = exact(new.clone() * t + l.clone() * row[k].clone(), &d[k + 1]);
            }
            d[k] = new;
            k = (k - 1).max(1);
        } else {
            for l in (0..k - 1).rev() {
                reduce(k, l, &mut b, &mut lambda);
            }
            k += 1;
        }
    }
    Ok(b)
}

/// `value · 10^digits`, rounded, from a decimal string.
fn scaled(text: &str, digits: usize) -> Option<BigInt> {
    let (mantissa, exponent) = match text.split_once(['e', 'E']) {
        Some((m, e)) => (m, e.parse::<i64>().ok()?),
        None => (text, 0),
    };
    let (sign, mantissa) = mantissa.strip_prefix('-').map_or((1, mantissa), |m| (-1, m));
    let (whole, part) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let shift = exponent + digits as i64 - part.len() as i64;
    let number = BigInt::parse_str(&format!("{whole}{part}"))?;
    let ten = BigInt::from_i64(10);
    let size = ten.pow(u32::try_from(shift.unsigned_abs()).ok().filter(|s| *s < 5000)?);
    let value = if shift >= 0 { number * size } else { quotient(&number, &size) };
    Some(if sign < 0 { -value } else { value })
}

const WORK: usize = 50;
const CHECK: usize = 80;

/// Small integers `c` with `Σ c_i x_i = 0`, found with 50 digits and confirmed with 80.
/// This is numerical evidence, not a proof.
pub fn integer_relation(values: &[String]) -> Result<Option<Vec<BigInt>>, String> {
    let count = values.len();
    if !(2..=14).contains(&count) {
        return Err("2 ile 14 arasında sayı verin".into());
    }
    let decimals: Vec<String> = values
        .iter()
        .map(|s| crate::precision::evaluate_decimal(s, &HashMap::new(), (CHECK + 12) as u32).map_err(|e| format!("'{s}' yeterli duyarlıkta hesaplanamadı: {e}")))
        .collect::<Result<_, _>>()?;
    let at = |digits: usize| -> Result<Vec<BigInt>, String> {
        decimals.iter().map(|d| scaled(d, digits).ok_or_else(|| "Sayı okunamadı".to_string())).collect()
    };
    let work = at(WORK)?;
    let rows: Vec<Vec<BigInt>> = (0..count)
        .map(|i| (0..count).map(|j| BigInt::from_i64(i64::from(i == j))).chain([work[i].clone()]).collect())
        .collect();
    let reduced = lll(&rows)?;
    let fine = at(CHECK)?;
    // A chance relation has coefficients near 10^(WORK/count).
    let bound = BigInt::from_i64(10).pow((WORK / count).saturating_sub(2).clamp(1, 12) as u32);
    for row in &reduced {
        let c = &row[..count];
        let size = c.iter().fold(BigInt::zero(), |s, x| s + x.abs());
        if size.is_zero() || c.iter().any(|x| x.abs() > bound) {
            continue;
        }
        if dot(c, &fine).abs() <= size * BigInt::from_i64(2) {
            let negative = c.iter().find(|x| !x.is_zero()).is_some_and(BigInt::is_negative);
            return Ok(Some(c.iter().map(|x| if negative { -x.clone() } else { x.clone() }).collect()));
        }
    }
    Ok(None)
}

/// Integer polynomial of least degree (up to `degree`) that vanishes at the number.
pub fn minimal_polynomial(value: &str, degree: usize) -> Result<Option<Vec<BigInt>>, String> {
    for d in 1..=degree.min(12) {
        let powers: Vec<String> = (0..=d).map(|k| if k == 0 { "1".into() } else { format!("({value})^{k}") }).collect();
        if let Some(c) = integer_relation(&powers)? {
            let negative = c.iter().rev().find(|x| !x.is_zero()).is_some_and(BigInt::is_negative);
            return Ok(Some(c.into_iter().map(|x| if negative { -x } else { x }).collect()));
        }
    }
    Ok(None)
}
