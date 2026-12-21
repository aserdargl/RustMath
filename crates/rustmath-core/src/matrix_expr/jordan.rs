//! Jordan normal form of a rational matrix.
//!
//! Block sizes come from exact ranks of powers of `f(A)` for every irreducible factor `f` of the
//! characteristic polynomial, so they never depend on rounding. When all eigenvalues are
//! rational the transformation `P` with `A P = P J` is computed (and checked) exactly.

use super::{M, MatValue, big_to_expr, num, require_square, to_big};
use crate::bigint::{BigInt, BigRational};
use crate::cas::Expr;
use crate::linalg::BigRationalMatrix;
use crate::poly::UniPoly;
use crate::rational::Rational;

type Q = Vec<Vec<BigRational>>;

fn zero() -> BigRational {
    BigRational::from_int(BigInt::from_i128(0))
}

fn mul(a: &Q, b: &Q) -> Q {
    a.iter()
        .map(|r| {
            (0..b[0].len())
                .map(|j| r.iter().zip(b).fold(zero(), |s, (x, row)| if x.is_zero() { s } else { s + x.clone() * row[j].clone() }))
                .collect()
        })
        .collect()
}

fn scalar(n: usize, k: &BigRational) -> Q {
    (0..n).map(|i| (0..n).map(|j| if i == j { k.clone() } else { zero() }).collect()).collect()
}

fn add(a: &Q, b: &Q) -> Q {
    a.iter().zip(b).map(|(x, y)| x.iter().zip(y).map(|(p, q)| p.clone() + q.clone()).collect()).collect()
}

fn rank(a: &Q) -> Result<usize, String> {
    if a.is_empty() {
        return Ok(0);
    }
    Ok(BigRationalMatrix::new(a.clone())?.rref()?.1)
}

/// Basis of the null space, as rows.
fn kernel(a: &Q) -> Result<Q, String> {
    let n = a[0].len();
    let (r, rank) = BigRationalMatrix::new(a.clone())?.rref()?;
    let pivots: Vec<usize> = (0..rank).filter_map(|i| (0..n).find(|&j| !r.data[i][j].is_zero())).collect();
    Ok((0..n)
        .filter(|j| !pivots.contains(j))
        .map(|free| {
            let mut v = vec![zero(); n];
            v[free] = BigRational::from_int(BigInt::one());
            for (i, &p) in pivots.iter().enumerate() {
                v[p] = -r.data[i][free].clone();
            }
            v
        })
        .collect())
}

fn apply(a: &Q, v: &[BigRational]) -> Vec<BigRational> {
    a.iter().map(|r| r.iter().zip(v).fold(zero(), |s, (x, y)| s + x.clone() * y.clone())).collect()
}

/// `f(A)` by Horner's rule.
fn polynomial_at(f: &UniPoly, a: &Q) -> Q {
    let n = a.len();
    let c = |r: &Rational| scalar(n, &BigRational::from_rational(*r));
    f.coeffs.iter().rev().fold(scalar(n, &zero()), |acc, k| add(&mul(&acc, a), &c(k)))
}

/// Sizes of the Jordan blocks (largest first) of each root of `f`, where `f^mult ∥ charpoly`.
fn block_sizes(fa: &Q, degree: usize, mult: usize) -> Result<Vec<usize>, String> {
    let n = fa.len();
    let mut ranks = vec![n];
    let mut power = fa.clone();
    while n - ranks[ranks.len() - 1] < degree * mult {
        ranks.push(rank(&power)?);
        if ranks.len() > mult + 1 {
            return Err("Jordan blokları belirlenemedi".into());
        }
        power = mul(&power, fa);
    }
    // blocks of size ≥ j
    let at_least: Vec<usize> = ranks.windows(2).map(|w| (w[0] - w[1]) / degree).collect();
    Ok((0..at_least[0]).map(|k| at_least.iter().filter(|&&c| c > k).count()).collect())
}

/// Columns of `P` for the eigenvalue whose shifted matrix is `shifted = A − λI`.
fn chains(shifted: &Q, sizes: &[usize]) -> Result<Q, String> {
    let top = sizes[0];
    let mut powers = vec![scalar(shifted.len(), &BigRational::from_int(BigInt::one()))];
    for k in 0..top {
        powers.push(mul(&powers[k], shifted));
    }
    // chain[k] = N^k v
    let mut found: Vec<Q> = Vec::new();
    for size in (1..=top).rev() {
        let mut span: Q = if size > 1 { kernel(&powers[size - 1])? } else { vec![] };
        for c in &found {
            span.push(c[c.len() - size].clone());
        }
        let mut current = rank(&span)?;
        for v in kernel(&powers[size])? {
            if found.iter().filter(|c| c.len() == size).count() == sizes.iter().filter(|s| **s == size).count() {
                break;
            }
            span.push(v.clone());
            let next = rank(&span)?;
            if next == current {
                span.pop();
                continue;
            }
            current = next;
            found.push((0..size).map(|k| apply(&powers[k], &v)).collect());
        }
    }
    Ok(found.into_iter().flat_map(|c| c.into_iter().rev()).collect())
}

pub(super) fn jordan(m: &M) -> Result<MatValue, String> {
    let n = require_square(m, "Jordan biçimi")?;
    let a = to_big(m).ok_or("Jordan biçimi rasyonel girdiler gerektirir (yuvarlanmış sayılarla blok yapısı belirsizdir)")?.data;
    let small = a
        .iter()
        .map(|r| r.iter().map(BigRational::to_rational).collect::<Option<Vec<_>>>())
        .collect::<Option<Vec<_>>>()
        .ok_or("Matris girdileri çok büyük")?;
    let p = crate::linalg::RationalMatrix::new(small)?.characteristic_polynomial()?;
    let (_, factors) = crate::poly::factor_unipoly(&p).ok_or("Karakteristik polinom çarpanlarına ayrılamadı")?;
    let mut blocks: Vec<(Expr, usize)> = Vec::new();
    let mut columns: Q = Vec::new();
    let mut rational = true;
    // rational eigenvalues in increasing order first
    let mut factors: Vec<(UniPoly, usize)> = factors.into_iter().map(|(f, k)| (f, k as usize)).collect();
    let root = |f: &UniPoly| (f.degree() == 1).then(|| f.monic().map(|f| -f.coeffs[0])).flatten();
    factors.sort_by_key(|(f, _)| (f.degree(), root(f)));
    for (f, mult) in &factors {
        let sizes = block_sizes(&polynomial_at(f, &a), f.degree(), *mult)?;
        if let Some(lambda) = root(f) {
            let lambda = BigRational::from_rational(lambda);
            let shifted = add(&a, &scalar(n, &-lambda.clone()));
            columns.extend(chains(&shifted, &sizes)?);
            blocks.extend(sizes.iter().map(|s| (big_to_expr(&lambda), *s)));
        } else {
            rational = false;
            let roots = crate::algebra::polynomial_roots_exact(f)
                .ok_or("Özdeğerler kapalı formda yazılamıyor (derecesi 4'ten büyük indirgenemez çarpan)")?;
            for (latex, _) in roots {
                blocks.extend(sizes.iter().map(|s| (Expr::Var(latex.clone()), *s)));
            }
        }
    }
    if blocks.iter().map(|b| b.1).sum::<usize>() != n {
        return Err("Jordan blokları belirlenemedi".into());
    }
    let mut j = vec![vec![num(0.0); n]; n];
    let mut at = 0;
    for (lambda, size) in &blocks {
        for k in 0..*size {
            j[at + k][at + k] = lambda.clone();
            if k + 1 < *size {
                j[at + k][at + k + 1] = num(1.0);
            }
        }
        at += size;
    }
    let mut out = Vec::new();
    if rational {
        let p: Q = (0..n).map(|i| columns.iter().map(|c| c[i].clone()).collect()).collect();
        let jq = to_big(&j).ok_or("Jordan biçimi doğrulanamadı")?.data;
        if rank(&p)? != n || mul(&a, &p) != mul(&p, &jq) {
            return Err("Jordan biçimi doğrulanamadı".into());
        }
        out.push(("P".to_string(), MatValue::Matrix(p.iter().map(|r| r.iter().map(big_to_expr).collect()).collect())));
    }
    out.push(("J".to_string(), MatValue::Matrix(j)));
    Ok(MatValue::Named(out))
}
