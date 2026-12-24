//! Factorisation of square-free integer polynomials: factor modulo a small prime, lift the
//! factors to a power of that prime above the Mignotte bound, and combine them by trial division.
use crate::bigint::BigInt;

type Z = Vec<BigInt>;
type F = Vec<u64>;

/// Combinations of lifted factors that are tried before the search is given up.
const MAX_SUBSETS: usize = 200_000;

fn big(n: u64) -> BigInt {
    BigInt::from_u128(u128::from(n))
}

// --- polynomials over F_p, lowest coefficient first, without leading zeros -----------------

fn trim(mut a: F) -> F {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn inverse(a: u64, p: u64) -> u64 {
    crate::number_theory::mod_pow(a, p - 2, p)
}

fn mul_p(a: &F, b: &F, p: u64) -> F {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = (out[i + j] + x * y) % p;
        }
    }
    trim(out)
}

fn sub_p(a: &F, b: &F, p: u64) -> F {
    let at = |v: &F, i: usize| v.get(i).copied().unwrap_or(0);
    trim((0..a.len().max(b.len())).map(|i| (at(a, i) + p - at(b, i)) % p).collect())
}

fn div_rem_p(a: &F, b: &F, p: u64) -> (F, F) {
    let mut r = a.clone();
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let lead = inverse(b[b.len() - 1], p);
    let mut q = vec![0; r.len() - b.len() + 1];
    for i in (0..q.len()).rev() {
        let c = r[i + b.len() - 1] * lead % p;
        q[i] = c;
        for (j, y) in b.iter().enumerate() {
            r[i + j] = (r[i + j] + (p - c) * y) % p;
        }
    }
    (trim(q), trim(r))
}

fn monic_p(a: &F, p: u64) -> F {
    let k = inverse(*a.last().unwrap_or(&1), p);
    a.iter().map(|c| c * k % p).collect()
}

fn gcd_p(a: &F, b: &F, p: u64) -> F {
    let (mut a, mut b) = (a.clone(), b.clone());
    while !b.is_empty() {
        let r = div_rem_p(&a, &b, p).1;
        a = b;
        b = r;
    }
    monic_p(&a, p)
}

/// `(s, t)` with `s a + t b = 1` for coprime `a`, `b`.
fn bezout_p(a: &F, b: &F, p: u64) -> (F, F) {
    let (mut r0, mut r1) = (a.clone(), b.clone());
    let (mut s0, mut s1): (F, F) = (vec![1], Vec::new());
    let (mut t0, mut t1): (F, F) = (Vec::new(), vec![1]);
    while !r1.is_empty() {
        let (q, r) = div_rem_p(&r0, &r1, p);
        (r0, r1) = (r1, r);
        let s = sub_p(&s0, &mul_p(&q, &s1, p), p);
        (s0, s1) = (s1, s);
        let t = sub_p(&t0, &mul_p(&q, &t1, p), p);
        (t0, t1) = (t1, t);
    }
    let k = inverse(r0[0], p);
    let scale = |v: F| v.into_iter().map(|c| c * k % p).collect();
    (scale(s0), scale(t0))
}

fn power_p(base: &F, exponent: &BigInt, f: &F, p: u64) -> F {
    let mut acc: F = vec![1];
    let mut square = div_rem_p(base, f, p).1;
    let mut e = exponent.clone();
    while !e.is_zero() {
        let (half, bit) = e.div_rem_u32(2).unwrap_or((BigInt::zero(), 0));
        if bit == 1 {
            acc = div_rem_p(&mul_p(&acc, &square, p), f, p).1;
        }
        square = div_rem_p(&mul_p(&square, &square, p), f, p).1;
        e = half;
    }
    acc
}

/// Monic irreducible factors of a monic square-free polynomial over F_p, `p` odd.
fn factor_p(f: &F, p: u64) -> Vec<F> {
    let mut out = Vec::new();
    let mut rest = f.clone();
    let mut frobenius: F = vec![0, 1];
    let mut degree = 0;
    while rest.len() > 1 {
        degree += 1;
        if 2 * degree > rest.len() - 1 {
            out.push(rest);
            break;
        }
        frobenius = power_p(&frobenius, &big(p), &rest, p);
        let equal = gcd_p(&rest, &sub_p(&frobenius, &vec![0, 1], p), p);
        if equal.len() > 1 {
            rest = div_rem_p(&rest, &equal, p).0;
            frobenius = div_rem_p(&frobenius, &rest, p).1;
            split_equal(equal, degree, p, &mut out);
        }
    }
    out
}

/// Cantor–Zassenhaus splitting of a product of irreducibles of the same degree.
fn split_equal(f: F, degree: usize, p: u64, out: &mut Vec<F>) {
    if f.len() - 1 == degree {
        out.push(f);
        return;
    }
    let exponent = (big(p).pow(degree as u32) - BigInt::one()).div_rem_u32(2).map_or(BigInt::one(), |v| v.0);
    let mut state = 0x9E37_79B9_7F4A_7C15_u64 ^ f.len() as u64;
    loop {
        let trial = trim(
            (0..f.len() - 1)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    state % p
                })
                .collect(),
        );
        if trial.len() < 2 {
            continue;
        }
        let image = sub_p(&power_p(&trial, &exponent, &f, p), &vec![1], p);
        let g = gcd_p(&f, &image, p);
        if g.len() > 1 && g.len() < f.len() {
            let other = div_rem_p(&f, &g, p).0;
            split_equal(g, degree, p, out);
            split_equal(other, degree, p, out);
            return;
        }
    }
}

// --- polynomials over Z/m ------------------------------------------------------------------

fn trim_z(mut a: Z) -> Z {
    while a.last().is_some_and(BigInt::is_zero) {
        a.pop();
    }
    a
}

fn reduce(a: Z, m: &BigInt) -> Z {
    trim_z(a.into_iter().map(|c| c.rem_euclid(m).expect("modulus is not zero")).collect())
}

fn mul_z(a: &Z, b: &Z) -> Z {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] = out[i + j].clone() + x.clone() * y.clone();
        }
    }
    trim_z(out)
}

fn combine(a: &Z, b: &Z, sign: i64) -> Z {
    let at = |v: &Z, i: usize| v.get(i).cloned().unwrap_or_else(BigInt::zero);
    trim_z((0..a.len().max(b.len())).map(|i| at(a, i) + BigInt::from_i64(sign) * at(b, i)).collect())
}

/// Division by a monic polynomial.
fn div_rem_monic(a: &Z, b: &Z, m: &BigInt) -> (Z, Z) {
    let mut r = a.clone();
    if r.len() < b.len() {
        return (Vec::new(), r);
    }
    let mut q = vec![BigInt::zero(); r.len() - b.len() + 1];
    for i in (0..q.len()).rev() {
        let c = r[i + b.len() - 1].rem_euclid(m).expect("modulus is not zero");
        for (j, y) in b.iter().enumerate() {
            r[i + j] = (r[i + j].clone() - c.clone() * y.clone()).rem_euclid(m).expect("modulus is not zero");
        }
        q[i] = c;
    }
    (trim_z(q), trim_z(r))
}

/// Lift `f ≡ lead · Π factors (mod p)`, the factors monic and pairwise coprime, to `mod target`,
/// where `target = p^(2^steps)`.
fn lift(f: &Z, lead: &BigInt, factors: &[F], p: u64, steps: u32, target: &BigInt) -> Z2 {
    let to_z = |v: &F| v.iter().map(|&c| big(c)).collect::<Z>();
    if factors.len() == 1 {
        // The factor itself, made monic again.
        let inverse = lead.mod_inverse(target).expect("p does not divide the leading coefficient");
        return vec![reduce(f.iter().map(|c| c.clone() * inverse.clone()).collect(), target)];
    }
    let (left, right) = factors.split_at(factors.len() / 2);
    let product = |list: &[F]| list.iter().fold(vec![1], |acc: F, v| mul_p(&acc, v, p));
    let lead_p = lead.abs_rem_u64(p);
    let g0: F = product(left).iter().map(|c| c * lead_p % p).collect();
    let h0 = product(right);
    let (s0, t0) = bezout_p(&g0, &h0, p);
    let (mut g, mut h, mut s, mut t) = (to_z(&g0), to_z(&h0), to_z(&s0), to_z(&t0));
    let mut m = big(p);
    for _ in 0..steps {
        m = m.clone() * m;
        let e = reduce(combine(f, &mul_z(&g, &h), -1), &m);
        let (q, r) = div_rem_monic(&reduce(mul_z(&s, &e), &m), &h, &m);
        g = reduce(combine(&combine(&g, &mul_z(&t, &e), 1), &mul_z(&q, &g), 1), &m);
        h = reduce(combine(&h, &r, 1), &m);
        let b = reduce(combine(&combine(&mul_z(&s, &g), &mul_z(&t, &h), 1), &vec![BigInt::one()], -1), &m);
        let (c, d) = div_rem_monic(&reduce(mul_z(&s, &b), &m), &h, &m);
        s = reduce(combine(&s, &d, -1), &m);
        t = reduce(combine(&combine(&t, &mul_z(&t, &b), -1), &mul_z(&c, &g), -1), &m);
    }
    let mut out = lift(&g, lead, left, p, steps, target);
    out.extend(lift(&h, &BigInt::one(), right, p, steps, target));
    out
}

type Z2 = Vec<Z>;

fn primitive(a: Z) -> Z {
    let mut g = a.iter().fold(BigInt::zero(), |g, c| g.gcd(c));
    if a.last().is_some_and(BigInt::is_negative) {
        g = -g;
    }
    a.into_iter().map(|c| c / g.clone()).collect()
}

/// Exact quotient over the integers.
fn quotient(a: &Z, b: &Z) -> Option<Z> {
    let mut r = a.clone();
    if r.len() < b.len() {
        return None;
    }
    let mut q = vec![BigInt::zero(); r.len() - b.len() + 1];
    for i in (0..q.len()).rev() {
        let (c, rest) = r[i + b.len() - 1].div_rem(b.last()?)?;
        if !rest.is_zero() {
            return None;
        }
        for (j, y) in b.iter().enumerate() {
            r[i + j] = r[i + j].clone() - c.clone() * y.clone();
        }
        q[i] = c;
    }
    r.iter().all(BigInt::is_zero).then_some(q)
}

/// Greatest common divisor by the primitive remainder sequence.
pub(super) fn gcd(a: Z, b: Z) -> Z {
    let (mut a, mut b) = (primitive(trim_z(a)), primitive(trim_z(b)));
    if a.len() < b.len() {
        std::mem::swap(&mut a, &mut b);
    }
    while !b.is_empty() {
        let lead = b[b.len() - 1].clone();
        let mut r = a;
        while r.len() >= b.len() {
            let (top, shift) = (r[r.len() - 1].clone(), r.len() - b.len());
            r = r.into_iter().map(|c| c * lead.clone()).collect();
            for (j, y) in b.iter().enumerate() {
                r[shift + j] = r[shift + j].clone() - top.clone() * y.clone();
            }
            r = trim_z(r);
        }
        a = b;
        b = if r.is_empty() { r } else { primitive(r) };
    }
    a
}

fn next_subset(choice: &mut [usize], n: usize) -> bool {
    let k = choice.len();
    for i in (0..k).rev() {
        if choice[i] < n - k + i {
            choice[i] += 1;
            for j in i + 1..k {
                choice[j] = choice[j - 1] + 1;
            }
            return true;
        }
    }
    false
}

/// Irreducible primitive factors of a primitive square-free polynomial with positive leading
/// coefficient. `None` if the combination search would become too large.
pub(super) fn factor(f: &Z) -> Option<Vec<Z>> {
    if f.len() <= 2 {
        return Some(vec![f.clone()]);
    }
    let lead = f.last()?.clone();
    let mut best: Option<(u64, Vec<F>)> = None;
    let mut tried = 0;
    let mut p = 2;
    while tried < 6 {
        p = crate::number_theory::next_prime(p)?;
        if p > 5000 {
            break;
        }
        if lead.abs_rem_u64(p) == 0 {
            continue;
        }
        let image: F = f.iter().map(|c| c.rem_euclid(&big(p)).and_then(|c| c.to_u64())).collect::<Option<_>>()?;
        let image = monic_p(&image, p);
        let slope = trim(image.iter().enumerate().skip(1).map(|(k, c)| k as u64 % p * c % p).collect());
        if slope.is_empty() || gcd_p(&image, &slope, p).len() > 1 {
            continue;
        }
        tried += 1;
        let factors = factor_p(&image, p);
        if factors.len() == 1 {
            return Some(vec![f.clone()]);
        }
        if best.as_ref().is_none_or(|(_, b)| factors.len() < b.len()) {
            best = Some((p, factors));
        }
    }
    let (p, factors) = best?;
    // Mignotte: coefficients of any factor are at most 2^n Σ|c|; the leading one multiplies in.
    let norm = f.iter().fold(BigInt::zero(), |s, c| s + c.abs());
    let bound = BigInt::from_i64(2).pow(f.len() as u32 + 1) * norm * lead.clone();
    let (mut target, mut steps) = (big(p), 0);
    while target <= bound {
        target = target.clone() * target;
        steps += 1;
    }
    let mut lifted = lift(&reduce(f.clone(), &target), &lead, &factors, p, steps, &target);
    let half = target.div_rem_u32(2)?.0;
    let centred = |a: Z| -> Z { a.into_iter().map(|c| if c > half { c - target.clone() } else { c }).collect() };
    let mut rest = f.clone();
    let mut out = Vec::new();
    let mut size = 1;
    let mut budget = MAX_SUBSETS;
    while 2 * size <= lifted.len() {
        let mut choice: Vec<usize> = (0..size).collect();
        let hit = loop {
            budget = budget.checked_sub(1)?;
            let lead = rest.last()?.clone();
            let product = choice.iter().fold(vec![lead], |acc, &i| reduce(mul_z(&acc, &lifted[i]), &target));
            let candidate = primitive(trim_z(centred(product)));
            if let Some(q) = quotient(&rest, &candidate) {
                rest = primitive(q);
                out.push(candidate);
                break true;
            }
            if !next_subset(&mut choice, lifted.len()) {
                break false;
            }
        };
        if hit {
            for i in choice.into_iter().rev() {
                lifted.remove(i);
            }
        } else {
            size += 1;
        }
    }
    if rest.len() > 1 {
        out.push(rest);
    }
    Some(out)
}
