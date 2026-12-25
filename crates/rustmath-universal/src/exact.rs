//! Checked rational certificates. If arithmetic overflows we keep the original evidence.
use super::*;
use rm::{Rational as R, poly::UniPoly as Poly};
fn int(x: i128) -> R {
    R::from_int(x)
}
/// Permit higher pure powers here without raising the general expansion limit.
pub(super) fn univariate(e: &Expr, v: &str) -> Option<Poly> {
    if let Some(p) = Poly::from_expr(e, v) {
        return Some(p);
    }
    match e {
        Expr::Add(l, r) => univariate(l, v)?.add(&univariate(r, v)?),
        Expr::Sub(l, r) => univariate(l, v)?.sub(&univariate(r, v)?),
        Expr::Pow(x, n) if matches!(x.as_ref(),Expr::Var(name) if name==v) => {
            let Expr::Num(d) = n.as_ref() else {
                return None;
            };
            if d.fract() != 0. || !(25.0..=32.0).contains(d) {
                return None;
            }
            let mut c = vec![int(0); *d as usize];
            c.push(int(1));
            Some(Poly::from_coeffs(c))
        }
        _ => None,
    }
}
fn residual(e: &Expr, v: &str) -> Option<Poly> {
    match e {
        Expr::Equation(l, r) => univariate(l, v)?.sub(&univariate(r, v)?),
        _ => univariate(e, v),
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
pub(super) fn isolate(p: &Poly, bounds: Option<[f64; 2]>) -> Option<Vec<(R, R)>> {
    small_isolate(p, bounds).or_else(|| big_isolate(p, bounds))
}
fn small_isolate(p: &Poly, bounds: Option<[f64; 2]>) -> Option<Vec<(R, R)>> {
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
    bisect(
        bounds,
        |at, neg| variations(&seq, at, neg),
        |x| Some(square.eval_rational(x)?.is_zero()),
    )
}

use rm::BigRational as B;
type Coeffs = Vec<B>;
fn big(n: i128) -> B {
    B::from_rational(int(n))
}
fn diff(p: &[B]) -> Coeffs {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(i, x)| x.clone() * big(i as i128))
        .collect()
}
fn divide(p: &[B], d: &[B]) -> Option<(Coeffs, Coeffs)> {
    let lead = d.last()?;
    let mut r = p.to_vec();
    let mut q = vec![big(0); p.len().saturating_sub(d.len()) + 1];
    while r.len() >= d.len() {
        let i = r.len() - d.len();
        let k = (r.last()?.clone() / lead.clone())?;
        q[i] = k.clone();
        for (j, c) in d.iter().enumerate() {
            if !c.is_zero() {
                r[i + j] = r[i + j].clone() - c.clone() * k.clone();
            }
        }
        while r.last().is_some_and(B::is_zero) {
            r.pop();
        }
    }
    Some((q, r))
}
fn chain(p: Coeffs) -> Option<Vec<Coeffs>> {
    let mut seq = vec![p.clone(), diff(&p)];
    while seq.last()?.len() > 1 {
        let (_, r) = divide(&seq[seq.len() - 2], seq.last()?)?;
        if r.is_empty() {
            break;
        }
        // Normalize by a positive constant, never change the Sturm signs.
        let scale = r.last()?.abs();
        let next = r
            .into_iter()
            .map(|v| -v / scale.clone())
            .collect::<Option<Coeffs>>()?;
        if next
            .iter()
            .any(|x| x.num.to_string().len() > 512 || x.den.to_string().len() > 512)
        {
            return None;
        }
        seq.push(next);
    }
    Some(seq)
}
fn big_sign(p: &[B], at: R) -> i64 {
    let x = B::from_rational(at);
    p.iter()
        .rev()
        .fold(big(0), |v, c| v * x.clone() + c.clone())
        .signum()
}
fn big_isolate(p: &Poly, bounds: Option<[f64; 2]>) -> Option<Vec<(R, R)>> {
    if !(1..=32).contains(&p.degree()) {
        return None;
    }
    let mut seq = chain(p.coeffs.iter().copied().map(B::from_rational).collect())?;
    if seq.last()?.len() > 1 {
        let (q, r) = divide(&seq[0], seq.last()?)?;
        if !r.is_empty() {
            return None;
        }
        seq = chain(q)?;
    }
    let count = |at: Option<R>, neg: bool| {
        let mut prev = 0;
        let mut changes = 0;
        for p in &seq {
            let sign = match at {
                Some(x) => big_sign(p, x),
                None if neg && p.len() % 2 == 0 => -p.last()?.signum(),
                None => p.last()?.signum(),
            };
            if sign != 0 {
                if prev != 0 && prev != sign {
                    changes += 1;
                }
                prev = sign;
            }
        }
        Some(changes)
    };
    bisect(bounds, count, |x| Some(big_sign(&seq[0], x) == 0))
}
fn bisect(
    bounds: Option<[f64; 2]>,
    count: impl Fn(Option<R>, bool) -> Option<usize>,
    is_root: impl Fn(R) -> Option<bool>,
) -> Option<Vec<(R, R)>> {
    let (lo, hi) = if let Some([l, h]) = bounds {
        (R::from_f64_exact(l)?, R::from_f64_exact(h)?)
    } else {
        let total = count(None, true)?.checked_sub(count(None, false)?)?;
        if total == 0 {
            return Some(vec![]);
        }
        let mut k = 1;
        while k <= 1 << 30 {
            if !is_root(int(-k))?
                && count(Some(int(-k)), false)?.checked_sub(count(Some(int(k)), false)?)? == total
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
    let variation = |x| count(Some(x), false);
    let mut out = vec![];
    if is_root(lo)? {
        out.push((lo, lo));
    }
    // V(l)-V(h) counts the distinct roots in (l,h].
    let mut stack = vec![(lo, hi, variation(lo)?, variation(hi)?, 0)];
    while let Some((l, h, a, b, depth)) = stack.pop() {
        let n = a.checked_sub(b)?;
        if n == 0 {
            continue;
        }
        if n == 1 && is_root(h)? {
            out.push((h, h));
            continue;
        }
        // Closed intervals must not share a subdivision point.
        if n == 1
            && !is_root(l)?
            && out.last().is_none_or(|(_, prev)| *prev != l)
            && h.to_f64() - l.to_f64() <= 1. / 1024.
        {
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
// Bisect the square-free polynomial, even for even multiplicities. Never
// infer a sign from a rounded f64 evaluation in a cluster of close roots.
fn recover(e: &Expr, v: &str, intervals: &[(R, R)]) -> Option<Vec<Root>> {
    if intervals.is_empty() {
        return None;
    }
    let p = residual(e, v)?;
    refine(&p, intervals)?
        .into_iter()
        .map(|(re, exact)| {
            Some(Root {
                re,
                im: 0.,
                exact,
                residual: verification::residual(e, v, rm::Complex::from_real(re)).ok()?,
            })
        })
        .collect()
}

pub(super) fn refine(p: &Poly, intervals: &[(R, R)]) -> Option<Vec<(f64, Option<String>)>> {
    let seq = chain(p.coeffs.iter().copied().map(B::from_rational).collect())?;
    let (square, rem) = divide(&seq[0], seq.last()?)?;
    if !rem.is_empty() {
        return None;
    }
    let mut roots = Vec::<(f64, Option<String>)>::new();
    for &(mut l, mut h) in intervals {
        let sign = big_sign(&square, l);
        for _ in 0..100 {
            if l.to_f64() == h.to_f64() {
                break;
            }
            let mid = ((l + h)? / int(2))?;
            match big_sign(&square, mid) {
                0 => {
                    l = mid;
                    h = mid;
                    break;
                }
                s if s == sign => l = mid,
                _ => h = mid,
            }
        }
        let re = l.to_f64().midpoint(h.to_f64());
        if !re.is_finite() || roots.last().is_some_and(|r| r.0 >= re) {
            return None;
        }
        roots.push((re, (l == h).then(|| l.to_string())));
    }
    Some(roots)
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
        let recovered = recover(e, &a.variable, &intervals).ok_or_else(|| {
            fail(
                Reason::FailedCheck,
                "Kök listesi Sturm aralıklarıyla uyuşmuyor",
            )
        })?;
        a.step("Ayrık Sturm aralıklarında büyük rasyonel işaret hesabı ve özgün denklem kontrolü");
        a.roots = recovered;
        roots::finish(a, Evidence::Numeric);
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
