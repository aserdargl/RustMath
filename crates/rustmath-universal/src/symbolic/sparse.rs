//! Sparse lexicographic rows. F4 batches critical pairs of equal degree.
//! Incremental F5 uses position-over-term signatures and regular reduction.
use super::*;
use rm::poly::Monomial as T;
fn divides(a: &T, b: &T) -> Option<T> {
    let mut t = b.clone();
    for (k, v) in a {
        let d = t.get(k)?.checked_sub(*v)?;
        if d == 0 {
            t.remove(k);
        } else {
            t.insert(k.clone(), d);
        }
    }
    Some(t)
}
fn row(t: T, r: R) -> M {
    M {
        terms: BTreeMap::from([(t, r)]),
    }
}
fn lead(p: &M, v: &[String]) -> Option<T> {
    p.terms
        .keys()
        .max_by(|a, b| v.iter().map(|x| a.get(x)).cmp(v.iter().map(|x| b.get(x))))
        .cloned()
}
fn monic(p: &M, v: &[String]) -> Option<M> {
    p.mul(&M::constant((R::from_int(1) / p.terms[&lead(p, v)?])?))
}
fn quotient(p: &M, d: &M, v: &[String]) -> Option<M> {
    let m = lead(d, v)?;
    let mut r = p.clone();
    let mut q = M::zero();
    while !r.terms.is_empty() {
        let l = lead(&r, v)?;
        let t = row(divides(&m, &l)?, (r.terms[&l] / d.terms[&m])?);
        q = q.add(&t)?;
        r = r.sub(&d.mul(&t)?)?;
        if q.terms.len() > 128 || r.terms.len() > 256 {
            return None;
        }
    }
    Some(q)
}
// Interpolate affine roots at the origin and unit parameter vectors.
// Specialization can introduce spurious factors. Exact division is mandatory.
fn affine(p: &M, v: &[String], x: &str) -> Option<Vec<M>> {
    let sample = |axis: Option<&str>| {
        let mut cs = vec![R::from_int(0); 17];
        for (m, r) in &p.terms {
            if m.keys().all(|y| y == x || Some(y.as_str()) == axis) {
                let k = m.get(x).copied().unwrap_or(0) as usize;
                cs[k] = (cs[k] + *r)?;
            }
        }
        let q = P::from_coeffs(cs);
        if q.degree() == 0
            || q.coeffs
                .iter()
                .any(|r| r.num.unsigned_abs() > 1000000 || r.den > 1000)
        {
            return None;
        }
        Some(q.rational_roots())
    };
    let mut candidates = vec![];
    for c in sample(None)? {
        let mut current = vec![M::var(x).sub(&M::constant(c))?];
        for y in v.iter().filter(|y| *y != x) {
            let mut next = vec![];
            for b in sample(Some(y))? {
                let term = M::var(y).mul(&M::constant((b - c)?))?;
                for p in &current {
                    next.push(p.sub(&term)?);
                    if next.len() > 256 {
                        return None;
                    }
                }
            }
            current = next;
        }
        candidates.extend(current);
    }
    Some(candidates)
}
pub(super) fn factor(p: M, a: &mut Answer) -> Run {
    let v = names(&p.to_expr()).into_iter().collect::<Vec<_>>();
    if !(2..=5).contains(&v.len())
        || p.terms.len() > 128
        || p.terms.keys().any(|t| t.values().sum::<u32>() > 16)
    {
        return Err(syntax());
    }
    let mut rem = p.clone();
    let mut fs = vec![];
    // Trial linear and binomial factors, including higher powers and mixed monomials.
    let mut atoms = v.iter().map(|x| M::var(x)).collect::<Vec<_>>();
    for i in 0..v.len() {
        for j in i..v.len() {
            atoms.push(atoms[i].mul(&atoms[j]).ok_or_else(limit)?)
        }
    }
    let mut candidates = atoms[..v.len()].to_vec();
    for (i, x) in atoms.iter().enumerate() {
        for y in atoms
            .iter()
            .skip(i + 1)
            .chain([&M::constant(R::from_int(1))])
        {
            for k in [-3, -2, -1, 1, 2, 3] {
                let d = x
                    .add(&y.mul(&M::constant(R::from_int(k))).ok_or_else(limit)?)
                    .ok_or_else(limit)?;
                candidates.push(d.clone());
                if i < v.len() && y.terms.keys().any(|m| m.len() == 1) && k.abs() == 1 {
                    for b in [-2, -1, 1, 2] {
                        candidates.push(d.add(&M::constant(R::from_int(b))).ok_or_else(limit)?)
                    }
                }
            }
        }
    }
    for x in &v {
        candidates.extend(affine(&p, &v, x).unwrap_or_default())
    }
    for d in candidates {
        while let Some(q) = quotient(&rem, &d, &v) {
            fs.push(d.clone());
            rem = q;
        }
        if rem.terms.keys().all(|t| t.is_empty()) {
            break;
        }
    }
    if fs.is_empty() || (fs.len() == 1 && rem.terms.keys().all(|m| m.is_empty())) {
        return Err(fail(Reason::NoMethod, "No supported factor found"));
    }
    let one = M::constant(R::from_int(1));
    if rem.terms.keys().all(|t| t.is_empty()) {
        let last = fs.last_mut().ok_or_else(limit)?;
        *last = last.mul(&rem).ok_or_else(limit)?;
    } else {
        fs.push(rem)
    }
    if fs.iter().try_fold(one, |r, f| r.mul(f)).as_ref() != Some(&p) {
        return Err(limit());
    }
    let labels = fs.iter().map(|p| tex(&p.to_expr())).collect::<Vec<_>>();
    a.components.push(labels.clone());
    a.success(format!("({})", labels.join(")(")), Evidence::Exact);
    Ok(())
}
fn pair(i: usize, j: usize, b: &[M], v: &[String]) -> Option<(T, T, u32)> {
    let (x, y) = (lead(&b[i], v)?, lead(&b[j], v)?);
    let mut l = x.clone();
    for (k, n) in &y {
        let e = l.entry(k.clone()).or_default();
        *e = (*e).max(*n)
    }
    Some((divides(&x, &l)?, divides(&y, &l)?, l.values().sum()))
}
fn shift(p: &M, t: T) -> Option<M> {
    p.mul(&row(t, R::from_int(1)))
}
fn insert(b: &mut Vec<M>, pairs: &mut Vec<(u32, usize, usize)>, p: M, v: &[String]) -> Option<()> {
    if b.len() >= 64 || p.terms.len() > 512 {
        return None;
    }
    let j = b.len();
    b.push(monic(&p, v)?);
    for i in 0..j {
        pairs.push((pair(i, j, b, v)?.2, i, j))
    }
    Some(())
}
fn f4(input: &[M], v: &[String]) -> Option<Vec<M>> {
    let mut b = vec![];
    let mut pairs = vec![];
    for p in input {
        insert(&mut b, &mut pairs, p.clone(), v)?
    }
    while !pairs.is_empty() {
        let degree = pairs.iter().map(|r| r.0).min()?;
        let mut rows = vec![];
        for &(_, i, j) in pairs.iter().filter(|r| r.0 == degree) {
            let (x, y, _) = pair(i, j, &b, v)?;
            rows.push(shift(&b[i], x)?.sub(&shift(&b[j], y)?)?);
        }
        pairs.retain(|r| r.0 != degree);
        // Symbolic preprocessing adds a reducer for every reducible column.
        let mut pending: BTreeSet<T> = rows.iter().flat_map(|p| p.terms.keys().cloned()).collect();
        let mut seen = BTreeSet::new();
        let mut pivots = BTreeMap::new();
        while let Some(m) = pending.pop_first() {
            if !seen.insert(m.clone()) {
                continue;
            }
            if seen.len() > 1024 {
                return None;
            }
            for p in &b {
                if let Some(t) = divides(&lead(p, v)?, &m) {
                    let r = shift(p, t)?;
                    pending.extend(r.terms.keys().cloned());
                    pivots.insert(m, r);
                    break;
                }
            }
        }
        for mut p in rows {
            while let Some(m) = lead(&p, v) {
                rm::limits::tick();
                if let Some(r) = pivots.get(&m) {
                    p = p.sub(&r.mul(&M::constant(p.terms[&m]))?)?
                } else {
                    pivots.insert(m, monic(&p, v)?);
                    insert(&mut b, &mut pairs, p, v)?;
                    break;
                }
            }
        }
    }
    Some(b)
}
type Sig = (usize, Vec<u32>);
fn times(s: &Sig, t: &T, v: &[String]) -> Sig {
    (
        s.0,
        v.iter()
            .zip(&s.1)
            .map(|(x, n)| n + t.get(x).copied().unwrap_or(0))
            .collect(),
    )
}
fn multiple(a: &Sig, b: &Sig) -> bool {
    a.0 == b.0 && a.1.iter().zip(&b.1).all(|(x, y)| x <= y)
}
fn f5(input: &[M], v: &[String]) -> Option<Vec<M>> {
    let mut b = vec![];
    let mut sigs: Vec<Sig> = vec![];
    let mut syz = vec![];
    for (k, p) in input.iter().enumerate() {
        let mut pairs = vec![];
        let unit = (k, vec![0; v.len()]);
        for r in &b {
            syz.push(times(&unit, &lead(r, v)?, v))
        }
        insert(&mut b, &mut pairs, p.clone(), v)?;
        sigs.push(unit);
        let mut todo = vec![];
        loop {
            for (_, i, j) in pairs.drain(..) {
                let (x, y, _) = pair(i, j, &b, v)?;
                let (l, r) = (times(&sigs[i], &x, v), times(&sigs[j], &y, v));
                if l != r {
                    todo.push((l.max(r), i, j, x, y))
                }
            }
            todo.sort_by(|a, b| b.0.cmp(&a.0));
            let Some((s, i, j, x, y)) = todo.pop() else {
                break;
            };
            rm::limits::tick();
            let rewrite = |i: usize, t: &T| {
                let u = times(&sigs[i], t, v);
                sigs[i + 1..].iter().any(|w| multiple(w, &u))
            };
            if syz.iter().any(|w| multiple(w, &s)) || rewrite(i, &x) || rewrite(j, &y) {
                continue;
            }
            let mut r = shift(&b[i], x)?.sub(&shift(&b[j], y)?)?;
            while let Some(m) = lead(&r, v) {
                let mut reduced = false;
                for (g, w) in b.iter().zip(&sigs) {
                    if let Some(t) = divides(&lead(g, v)?, &m)
                        && times(w, &t, v) < s
                    {
                        r = r.sub(&g.mul(&row(t, r.terms[&m]))?)?;
                        reduced = true;
                        break;
                    }
                }
                if !reduced {
                    break;
                }
            }
            if r.terms.is_empty() {
                syz.push(s)
            } else {
                insert(&mut b, &mut pairs, r, v)?;
                sigs.push(s)
            }
        }
    }
    Some(b)
}
pub(super) fn basis(ps: &[M], v: &[String], signature: bool) -> Option<Vec<M>> {
    let input = ps
        .iter()
        .filter(|p| !p.terms.is_empty())
        .cloned()
        .collect::<Vec<_>>();
    let b = if signature {
        f5(&input, v)?
    } else {
        f4(&input, v)?
    };
    // Check Buchberger's criterion before interreducing. No fallback to another solver.
    for i in 0..b.len() {
        for j in 0..i {
            let (x, y, _) = pair(i, j, &b, v)?;
            let s = shift(&b[i], x)?.sub(&shift(&b[j], y)?)?;
            if !rm::groebner::reduce_poly(&s, &b, v)?.terms.is_empty() {
                return None;
            }
        }
    }
    let mut minimal = vec![];
    for (i, p) in b.iter().enumerate() {
        let l = lead(p, v)?;
        if !b.iter().enumerate().any(|(j, q)| {
            let m = lead(q, v).unwrap();
            (m != l || j < i) && divides(&m, &l).is_some()
        }) {
            minimal.push(p.clone())
        }
    }
    let mut result = vec![];
    for (i, p) in minimal.iter().enumerate() {
        let others = minimal
            .iter()
            .enumerate()
            .filter(|(j, _)| *j != i)
            .map(|(_, p)| p.clone())
            .collect::<Vec<_>>();
        result.push(rm::groebner::reduce_poly(p, &others, v)?);
    }
    Some(result)
}
