//! Constant-linear constraints. Clear denominators one generator at a time;
//! each coefficient must vanish separately by algebraic independence.
use super::*;

pub(super) type Row = Vec<F>;

pub(super) fn unit(n: usize, j: usize) -> Row {
    let mut v = vec![int(0); n];
    v[j] = int(1);
    v
}

pub(super) fn dot(a: &[F], b: &[F]) -> Result<F> {
    debug_assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .try_fold(int(0), |s, (x, y)| s.add(&x.mul(y)?))
}

pub(super) fn combine(a: &[F], rows: &[Row]) -> Result<Row> {
    debug_assert_eq!(a.len(), rows.len());
    let mut ans = vec![int(0); rows[0].len()];
    for (c, r) in a.iter().zip(rows) {
        for (s, v) in ans.iter_mut().zip(r) {
            *s = s.add(&c.mul(v)?)?;
        }
    }
    Ok(ans)
}

pub(super) fn clear(l: usize, v: &[F]) -> Result<(P, Vec<P>)> {
    let parts: Vec<_> = v.iter().map(|x| x.parts(l)).collect();
    let mut d = P::one();
    for (_, b) in &parts {
        d = d.lcm(b)?;
    }
    let nums = parts
        .into_iter()
        .map(|(a, b)| a.mul(&d.exact(&b)?))
        .collect::<Result<_>>()?;
    Ok((d, nums))
}

fn collect(v: Row, rational: bool, rows: &mut Vec<Row>) -> Result<()> {
    if v.iter().all(F::is_zero) {
        return Ok(());
    }
    if rows.len() > 512 || v.len() > 96 {
        return Err(LIMIT.into());
    }
    let l = v.iter().map(F::level).max().unwrap_or(0);
    if l > 0 {
        let (_, nums) = clear(l, &v)?;
        for k in 0..=nums.iter().map(P::deg).max().unwrap_or(-1) {
            collect(
                nums.iter().map(|a| a.at(k as usize)).collect(),
                rational,
                rows,
            )?;
        }
    } else if rational {
        let mut re = vec![];
        let mut im = vec![];
        for x in v {
            let F::C(c) = x else { unreachable!() };
            re.push(F::real(c.0.clone()));
            im.push(F::real(c.1.clone()));
        }
        collect(re, false, rows)?;
        collect(im, false, rows)?;
    } else {
        rows.push(v);
    }
    Ok(())
}

/// Basis of the nullspace over Q or Q(i), including all free parameters.
pub(super) fn kernel(n: usize, eq: Vec<Row>, rational: bool) -> Result<Vec<Row>> {
    let mut rows = vec![];
    for r in eq {
        debug_assert_eq!(n, r.len());
        collect(r, rational, &mut rows)?;
    }
    let mut pivots = vec![];
    for j in 0..n {
        let k = pivots.len();
        let Some(i) = (k..rows.len()).find(|&i| !rows[i][j].is_zero()) else {
            continue;
        };
        rows.swap(i, k);
        let inv = rows[k][j].inv()?;
        for x in &mut rows[k] {
            *x = x.mul(&inv)?;
        }
        let pivot = rows[k].clone();
        for (i, r) in rows.iter_mut().enumerate() {
            if i == k || r[j].is_zero() {
                continue;
            }
            let c = r[j].clone();
            for (x, y) in r.iter_mut().zip(&pivot) {
                *x = x.sub(&c.mul(y)?)?;
            }
        }
        pivots.push(j);
    }
    let mut basis = vec![];
    for j in (0..n).filter(|j| !pivots.contains(j)) {
        let mut v = unit(n, j);
        for (i, &k) in pivots.iter().enumerate() {
            v[k] = rows[i][j].neg();
        }
        basis.push(v);
    }
    Ok(basis)
}

/// Solve for column zero as a linear combination of the others.
pub(super) fn relation(n: usize, eq: Vec<Row>) -> Result<Option<Row>> {
    for v in kernel(n, eq, true)? {
        if !v[0].is_zero() {
            return Ok(Some(
                v[1..]
                    .iter()
                    .map(|c| c.neg().div(&v[0]))
                    .collect::<Result<_>>()?,
            ));
        }
    }
    Ok(None)
}

/// Pairwise coprime square-free blocks with valuation vectors. Splitting by
/// gcd suffices: irreducibles in the same block have identical valuations.
pub(super) fn divisors(v: &[P]) -> Result<Vec<(P, Row)>> {
    let mut basis: Vec<(P, Row)> = vec![];
    for (i, p) in v.iter().enumerate() {
        let mut a = p.monic()?;
        while a.deg() > 0 {
            let mut r = a.radical()?;
            a = a.exact(&r)?;
            let mut next = vec![];
            for (b, orders) in basis {
                let d = r.gcd(&b)?;
                if b != d {
                    next.push((b.exact(&d)?, orders.clone()));
                }
                if d.deg() > 0 {
                    r = r.exact(&d)?;
                    let mut w = orders;
                    w[i] = w[i].add(&int(1))?;
                    next.push((d, w));
                }
            }
            if r.deg() > 0 {
                next.push((r, unit(v.len(), i)));
            }
            basis = next;
        }
    }
    Ok(basis)
}
