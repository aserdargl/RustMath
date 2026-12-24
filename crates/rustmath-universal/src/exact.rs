//! Checked rational certificates. If arithmetic overflows we keep the original evidence.
use super::*;
use rm::{Rational as R, poly::UniPoly as Poly};
fn int(x: i128) -> R {
    R::from_int(x)
}
fn residual(e: &Expr, v: &str) -> Option<Poly> {
    match e {
        Expr::Equation(l, r) => Poly::from_expr(l, v)?.sub(&Poly::from_expr(r, v)?),
        _ => Poly::from_expr(e, v),
    }
}
fn variations(seq: &[Poly], at: Option<R>, negative: bool) -> Option<usize> {
    let mut prev = 0;
    let mut count = 0;
    for p in seq {
        let sign = match at {
            Some(x) => p.eval_rational(x)?.signum(),
            None if negative && p.degree() % 2 == 1 => -p.leading_coeff().signum(),
            None => p.leading_coeff().signum(),
        };
        if sign != 0 {
            if prev != 0 && prev != sign {
                count += 1;
            }
            prev = sign;
        }
    }
    Some(count)
}
fn isolate(p: &Poly, bounds: Option<[f64; 2]>) -> Option<Vec<(R, R)>> {
    if p.degree() == 0 || p.degree() > 12 {
        return None;
    }
    let gcd = p.gcd(&p.derivative()?)?;
    let (square, rem) = p.div_rem(&gcd)?;
    if !rem.is_zero() {
        return None;
    }
    let mut seq = vec![square.clone(), square.derivative()?];
    while seq.last()?.degree() > 0 {
        let (_, rem) = seq[seq.len() - 2].div_rem(seq.last()?)?;
        if rem.is_zero() {
            return None;
        }
        seq.push(rem.scale(int(-1))?);
    }
    let (lo, hi) = if let Some([l, h]) = bounds {
        (R::from_f64_exact(l)?, R::from_f64_exact(h)?)
    } else {
        let total = variations(&seq, None, true)?.checked_sub(variations(&seq, None, false)?)?;
        if total == 0 {
            return Some(vec![]);
        }
        let mut k = 1;
        while k <= 1 << 30 {
            if !square.eval_rational(int(-k))?.is_zero()
                && variations(&seq, Some(int(-k)), false)?.checked_sub(variations(
                    &seq,
                    Some(int(k)),
                    false,
                )?)? == total
            {
                break;
            }
            k *= 2;
        }
        if k > 1 << 30 {
            return None;
        }
        (int(-k), int(k))
    };
    let variation = |x| variations(&seq, Some(x), false);
    let mut out = vec![];
    if square.eval_rational(lo)?.is_zero() {
        out.push((lo, lo));
    }
    // V(l)-V(h) counts the distinct roots in (l,h].
    let mut stack = vec![(lo, hi, variation(lo)?, variation(hi)?, 0)];
    while let Some((l, h, a, b, depth)) = stack.pop() {
        let n = a.checked_sub(b)?;
        if n == 0 {
            continue;
        }
        if n == 1 && square.eval_rational(h)?.is_zero() {
            out.push((h, h));
            continue;
        }
        if n == 1 && !square.eval_rational(l)?.is_zero() && h.to_f64() - l.to_f64() <= 1. / 1024. {
            out.push((l, h));
            continue;
        }
        if depth >= 60 {
            return None;
        }
        let mid = ((l + h)? / int(2))?;
        let c = variation(mid)?;
        stack.push((mid, h, c, b, depth + 1));
        stack.push((l, mid, a, c, depth + 1));
    }
    Some(out)
}
pub(super) fn certify_roots(e: &Expr, q: &Request, a: &mut Answer) -> Run<bool> {
    let Some(intervals) = residual(e, &a.variable).and_then(|p| isolate(&p, q.bounds)) else {
        return Ok(false);
    };
    a.step(format!(
        "Sturm dizisi ile {} ayrı gerçel kök",
        intervals.len()
    ));
    if intervals.is_empty() && a.roots.is_empty() {
        a.success("∅".into(), Evidence::Exact);
        a.status = Status::NoSolution;
        return Ok(true);
    }
    let mut xs: Vec<_> = a.roots.iter().map(|r| r.re).collect();
    xs.sort_by(f64::total_cmp);
    if intervals.len() != xs.len()
        || intervals
            .iter()
            .zip(xs)
            .any(|((l, h), x)| x < l.to_f64() || x > h.to_f64())
    {
        return Err(fail(
            Reason::FailedCheck,
            "Kök listesi Sturm aralıklarıyla uyuşmuyor",
        ));
    }
    a.root_intervals = intervals
        .into_iter()
        .map(|(l, h)| [l.to_string(), h.to_string()])
        .collect();
    Ok(true)
}
pub(super) fn signs(l: &Expr, op: rm::CmpOp, r: &Expr, v: &str) -> Option<String> {
    use rm::CmpOp::*;
    let mut p = Poly::from_expr(l, v)?.sub(&Poly::from_expr(r, v)?)?;
    if !(2..=12).contains(&p.degree()) {
        return None;
    }
    let mut sign = p.leading_coeff().signum();
    let mut roots = p.rational_roots();
    roots.sort();
    roots.dedup();
    let mut parts = vec![];
    let mut high = r"\infty".to_string();
    let take = |s: i128| match op {
        Lt => s < 0,
        Le => s <= 0,
        Gt => s > 0,
        Ge => s >= 0,
        Eq => s == 0,
        Ne => s != 0,
    };
    for x in roots.into_iter().rev() {
        let factor = Poly::from_coeffs(vec![-x, int(1)]);
        let low = x.to_latex();
        if take(sign) {
            parts.push(format!("({low},{high})"));
        }
        if take(0) {
            parts.push(format!(r"\{{{low}\}}"));
        }
        let before = p.degree();
        while p.degree() > 0 {
            let (rest, rem) = p.div_rem(&factor)?;
            if !rem.is_zero() {
                break;
            }
            sign = -sign;
            p = rest;
        }
        if before == p.degree() {
            return None;
        }
        high = low;
    }
    if p.degree() != 0 {
        return None;
    }
    if take(sign) {
        parts.push(format!(r"(-\infty,{high})"));
    }
    parts.reverse();
    Some(if parts.is_empty() {
        r"\emptyset".into()
    } else {
        format!(r"{v}\in {}", parts.join(r"\cup "))
    })
}

/// Check the affine parametrization on the origin and each basis vector.
/// Since every residual is affine, these tests imply the identity for all parameters.
pub(super) fn affine(original: &[Vec<R>], reduced: &[Vec<R>], n: usize) -> Option<bool> {
    let pivots: Vec<_> = reduced
        .iter()
        .filter_map(|r| r[..n].iter().position(|x| !x.is_zero()).map(|j| (j, r)))
        .collect();
    for free in (0..n)
        .filter(|i| !pivots.iter().any(|(j, _)| i == j))
        .map(Some)
        .chain([None])
    {
        let mut x = vec![int(0); n];
        if let Some(k) = free {
            x[k] = int(1);
        }
        for &(j, row) in &pivots {
            x[j] = if let Some(k) = free {
                (row[n] - row[k])?
            } else {
                row[n]
            };
        }
        for row in original {
            let y = row
                .iter()
                .zip(&x)
                .try_fold(int(0), |s, (&c, &z)| s + (c * z)?)?;
            if y != row[n] {
                return Some(false);
            }
        }
    }
    Some(true)
}
pub(super) fn limit(e: &Expr, v: &str, point: f64) -> Option<R> {
    let (mut p, mut d) = match e {
        Expr::Div(l, r) => (Poly::from_expr(l, v)?, Poly::from_expr(r, v)?),
        _ => (Poly::from_expr(e, v)?, Poly::constant(int(1))),
    };
    if d.is_zero() {
        return None;
    }
    if point.is_infinite() {
        if p.degree() < d.degree() {
            return Some(int(0));
        }
        if p.degree() == d.degree() {
            return p.leading_coeff() / d.leading_coeff();
        }
        return None;
    }
    let x = R::from_f64_exact(point)?;
    loop {
        let (a, b) = (p.eval_rational(x)?, d.eval_rational(x)?);
        if !b.is_zero() {
            return a / b;
        }
        if !a.is_zero() || d.degree() == 0 {
            return None;
        }
        p = p.derivative()?;
        d = d.derivative()?;
    }
}
pub(super) fn integral(e: &Expr, v: &str, l: f64, h: f64) -> Option<R> {
    let p = Poly::from_expr(e, v)?;
    if p.degree() > 64 {
        return None;
    }
    let (l, h) = (R::from_f64_exact(l)?, R::from_f64_exact(h)?);
    let mut coeff = vec![int(0)];
    for (i, c) in p.coeffs.iter().enumerate() {
        coeff.push((*c / int(i as i128 + 1))?);
    }
    let primitive = Poly::from_coeffs(coeff);
    if primitive.derivative()? != p {
        return None;
    }
    primitive.eval_rational(h)? - primitive.eval_rational(l)?
}
pub(super) fn critical(p: &Poly, l: f64, h: f64) -> Option<Vec<R>> {
    let d = p.derivative()?;
    let intervals = isolate(&d, Some([l, h]))?;
    let mut candidates = d.rational_roots();
    candidates.sort();
    candidates.dedup();
    intervals
        .into_iter()
        .map(|(a, b)| {
            candidates
                .iter()
                .copied()
                .find(|&x| a <= x && x <= b && d.eval_rational(x).is_some_and(|v| v.is_zero()))
        })
        .collect()
}
pub(super) fn scalar(a: &mut Answer, x: R) {
    a.value = Some(x.to_f64());
    a.expression = Some(rm::poly::rational_to_expr(x));
    a.success(x.to_string(), Evidence::Exact);
}
