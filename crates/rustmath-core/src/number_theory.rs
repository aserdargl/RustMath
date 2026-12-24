//! Number theory and combinatorics: GCD, extended Euclidean algorithm, modular arithmetic,
//! deterministic Miller-Rabin / BPSW primality, Pollard-rho Brent prime factorization,
//! Euler's totient, and binomials (both native `u64`/`u128` and arbitrary-precision `BigInt`).

use std::collections::BTreeMap;
use std::sync::OnceLock;

use crate::bigint::BigInt;

/// Greatest common divisor `gcd(a, b)`.
pub fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Least common multiple `lcm(a, b)`, returning `None` on overflow.
pub fn lcm(a: u128, b: u128) -> Option<u128> {
    if a == 0 || b == 0 {
        return Some(0);
    }
    let g = gcd(a, b);
    (a / g).checked_mul(b)
}

/// Extended Euclidean algorithm returning `(g, x, y)` such that `a * x + b * y = g = gcd(|a|, |b|)`.
pub fn extended_gcd(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        return (a.abs(), a.signum(), 0);
    }
    let (g, x1, y1) = extended_gcd(b, a.rem_euclid(b));
    let q = a.div_euclid(b);
    (g, y1, x1 - q * y1)
}

/// Overflow-safe modular multiplication `(a * b) % m` for `u64` inputs.
fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

/// Modular exponentiation `base^exp mod modulus`.
pub fn mod_pow(mut base: u64, mut exp: u64, modulus: u64) -> u64 {
    if modulus <= 1 {
        return 0;
    }
    let mut result = 1_u64;
    base %= modulus;
    while exp > 0 {
        if exp & 1 == 1 {
            result = mul_mod_u64(result, base, modulus);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_u64(base, base, modulus);
        }
    }
    result
}

/// Modular multiplicative inverse `a^(-1) mod m`, returning `None` if `gcd(a, m) != 1`.
pub fn mod_inverse(a: i128, m: i128) -> Option<i128> {
    if m <= 0 {
        return None;
    }
    let (g, x, _) = extended_gcd(a.rem_euclid(m), m);
    if g != 1 {
        None
    } else {
        Some(x.rem_euclid(m))
    }
}

/// Bound for trial division when a square or cube factor is only wanted for display.
pub(crate) const TRIAL_LIMIT: i128 = 1_000_000;

/// `n = k² m` for `n > 0`. Primes up to the cube root of the remaining cofactor are divided
/// out, so that cofactor is 1, a prime, a product of two primes or a perfect square, and `m`
/// is square-free. Beyond [`TRIAL_LIMIT`] the square of a larger prime may stay inside `m`;
/// the identity holds in any case.
pub(crate) fn square_part(n: i128) -> (i128, i128) {
    let (mut k, mut m, mut rest, mut f) = (1i128, 1i128, n, 2i128);
    while f < TRIAL_LIMIT && f * f * f <= rest {
        while rest % (f * f) == 0 {
            rest /= f * f;
            k *= f;
        }
        if rest % f == 0 {
            rest /= f;
            m *= f;
        }
        f += if f == 2 { 1 } else { 2 };
    }
    let near = (rest as f64).sqrt() as i128;
    match (near.saturating_sub(2)..=near + 2).find(|r| *r > 0 && r.checked_mul(*r) == Some(rest)) {
        Some(root) => (k * root, m),
        None => (k, m * rest),
    }
}

/// Deterministic Miller-Rabin primality test for all 64-bit unsigned integers.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2_u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    // Deterministic witness set for all n < 2^64
    for &a in &[2_u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Prime factorization of `n` as `(prime, exponent)` pairs in ascending order.
pub fn prime_factors(mut n: u64) -> Vec<(u64, u32)> {
    let mut factors = Vec::new();
    if n < 2 {
        return factors;
    }
    let mut d = 2_u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut count = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                count += 1;
            }
            factors.push((d, count));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        factors.push((n, 1));
    }
    factors
}

/// Euler's totient function `φ(n)`.
pub fn euler_totient(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut res = n;
    for (p, _) in prime_factors(n) {
        res = res / p * (p - 1);
    }
    res
}

/// Exact binomial coefficient `C(n, k)`, returning `None` on `u128` overflow.
pub fn binomial(n: u64, k: u64) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    let k = k.min(n - k);
    let mut res = 1_u128;
    for i in 1..=k {
        res = res.checked_mul((n - k + i) as u128)? / (i as u128);
    }
    Some(res)
}

/// Exact permutation count `P(n, k) = n! / (n - k)!`.
pub fn permutations(n: u64, k: u64) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    let mut res = 1_u128;
    for i in 0..k {
        res = res.checked_mul((n - i) as u128)?;
    }
    Some(res)
}

/// Exact factorial `n!` up to `34!` (fits in `u128`).
pub fn factorial_exact(n: u64) -> Option<u128> {
    let mut res = 1_u128;
    for i in 2..=n {
        res = res.checked_mul(i as u128)?;
    }
    Some(res)
}

/// Exact double factorial `n!!` for non-negative `n`, returning `None` on `u128` overflow.
pub fn double_factorial_exact(n: u64) -> Option<u128> {
    let mut res = 1_u128;
    let mut k = n;
    while k > 1 {
        res = res.checked_mul(k as u128)?;
        k -= 2;
    }
    Some(res)
}

/// Smallest prime strictly greater than `n`.
pub fn next_prime(n: u64) -> Option<u64> {
    if n < 2 {
        return Some(2);
    }
    let mut cand = if n.is_multiple_of(2) {
        n.checked_add(1)?
    } else {
        n.checked_add(2)?
    };
    while !is_prime(cand) {
        cand = cand.checked_add(2)?;
    }
    Some(cand)
}

/// Prime-counting function `π(n) = #{p <= n : p prime}` using Lucy_Hedgehog's DP algorithm
/// (`O(n^(3/4) / log n)` time and `O(sqrt(n))` memory).
pub fn prime_pi(n: u64) -> u64 {
    if n < 2 {
        return 0;
    }
    if n < 100 {
        return (2..=n).filter(|&k| is_prime(k)).count() as u64;
    }
    let r = (n as f64).sqrt() as u64;
    let mut r = r;
    while (r + 1).saturating_mul(r + 1) <= n {
        r += 1;
    }
    while r * r > n {
        r -= 1;
    }
    let r_usize = r as usize;
    // small[i] = S(i) for 1 <= i <= r; large[i] = S(n / i) for 1 <= i <= r
    let mut small = vec![0_u64; r_usize + 1];
    let mut large = vec![0_u64; r_usize + 1];
    for i in 1..=r_usize {
        small[i] = (i as u64) - 1;
        large[i] = (n / (i as u64)) - 1;
    }
    for p in 2..=r_usize {
        if small[p] == small[p - 1] {
            continue;
        }
        let p_u64 = p as u64;
        let sp = small[p - 1];
        let p2 = p_u64 * p_u64;
        let max_large = (n / p2).min(r) as usize;
        for i in 1..=max_large {
            let ip = i * p;
            let sub = if ip <= r_usize {
                large[ip]
            } else {
                small[(n / (ip as u64)) as usize]
            };
            large[i] -= sub - sp;
        }
        let p2_usize = p2 as usize;
        if p2_usize <= r_usize {
            for v in (p2_usize..=r_usize).rev() {
                small[v] -= small[v / p] - sp;
            }
        }
    }
    large[1]
}

/// Returns the 1-indexed `n`-th prime (`nth_prime(1) == Some(2)`), returning `None` if `n == 0`
/// or exceeds the safe sieve limit.
pub fn nth_prime(n: u64) -> Option<u64> {
    if n == 0 || n > 2_000_000 {
        return None;
    }
    const SMALL: [u64; 6] = [2, 3, 5, 7, 11, 13];
    if (n as usize) <= SMALL.len() {
        return Some(SMALL[(n - 1) as usize]);
    }
    let nf = n as f64;
    let bound = (nf * (nf.ln() + nf.ln().ln())).ceil() as usize + 16;
    let mut is_comp = vec![false; bound + 1];
    let mut count = 0_u64;
    for i in 2..=bound {
        if !is_comp[i] {
            count += 1;
            if count == n {
                return Some(i as u64);
            }
            if let Some(mut j) = i.checked_mul(i) {
                while j <= bound {
                    is_comp[j] = true;
                    j += i;
                }
            }
        }
    }
    None
}

// ============================================================================
// Arbitrary-Precision (BigInt) Number Theory: Primality, Factorization, Totient
// ============================================================================

fn small_primes_up_to_10000() -> &'static [u32] {
    static PRIMES: OnceLock<Vec<u32>> = OnceLock::new();
    PRIMES.get_or_init(|| {
        const LIMIT: usize = 10_000;
        let mut is_comp = vec![false; LIMIT + 1];
        let mut out = Vec::with_capacity(1230);
        for i in 2..=LIMIT {
            if !is_comp[i] {
                out.push(i as u32);
                let mut j = i * i;
                while j <= LIMIT {
                    is_comp[j] = true;
                    j += i;
                }
            }
        }
        out
    })
}

fn miller_rabin_witness_big(n: &BigInt, n_minus_1: &BigInt, d: &BigInt, s: u32, a: u64) -> bool {
    let a_bi = BigInt::from_u128(a as u128);
    let a_mod = a_bi.div_rem(n).unwrap().1;
    if a_mod.is_zero() {
        return true;
    }
    let mut x = a_mod.mod_pow(d, n).unwrap();
    if x == BigInt::one() || x == *n_minus_1 {
        return true;
    }
    for _ in 1..s {
        x = (x.clone() * x).div_rem(n).unwrap().1;
        if x == *n_minus_1 {
            return true;
        }
    }
    false
}

/// Jacobi symbol `(a / n)` for odd `n >= 3`.
fn jacobi_big(a_in: &BigInt, n_in: &BigInt) -> i32 {
    let mut a = a_in.rem_euclid(n_in).unwrap();
    let mut n = n_in.clone();
    let mut res = 1i32;
    while !a.is_zero() {
        while a.is_even() {
            a = a.div_rem_u32(2).unwrap().0;
            let n_mod8 = n.abs_rem_u64(8);
            if n_mod8 == 3 || n_mod8 == 5 {
                res = -res;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if a.abs_rem_u64(4) == 3 && n.abs_rem_u64(4) == 3 {
            res = -res;
        }
        a = a.div_rem(&n).unwrap().1;
    }
    if n == BigInt::one() { res } else { 0 }
}

fn halve_mod_odd(x: &BigInt, n: &BigInt) -> BigInt {
    let mut r = x.rem_euclid(n).unwrap();
    if !r.is_even() {
        r = r + n.clone();
    }
    r.div_rem_u32(2).unwrap().0
}

/// Strong Lucas probable prime test using Selfridge's Method A (part of BPSW).
/// Assumes `n > 2` is odd and not a perfect square.
fn strong_lucas_prp_big(n: &BigInt) -> bool {
    let mut d_abs: i64 = 5;
    let mut sign: i64 = 1;
    let d_val: i64 = loop {
        let cand = sign * d_abs;
        let j = jacobi_big(&BigInt::from_i64(cand), n);
        if j == -1 {
            break cand;
        }
        if j == 0
            && BigInt::from_i64(d_abs) < *n {
                return false;
            }
        d_abs += 2;
        sign = -sign;
    };
    let q_val = (1 - d_val) / 4;
    let d_bi = BigInt::from_i64(d_val);
    let q_bi = BigInt::from_i64(q_val);

    // Factor n + 1 = d * 2^s with d odd
    let mut d_odd = n.clone() + BigInt::one();
    let mut s = 0u32;
    while d_odd.is_even() {
        d_odd = d_odd.div_rem_u32(2).unwrap().0;
        s += 1;
    }

    // Extract bits of d_odd from MSB to LSB
    let mut bits = Vec::new();
    let mut tmp = d_odd;
    while !tmp.is_zero() {
        let (q, rem) = tmp.div_rem_u32(2).unwrap();
        bits.push(rem == 1);
        tmp = q;
    }
    bits.reverse();

    // Initialize Lucas sequence at k = 1 (MSB is 1): U_1 = 1, V_1 = P = 1, Q^1 = Q
    let two = BigInt::from_i64(2);
    let mut u = BigInt::one();
    let mut v = BigInt::one();
    let mut qk = q_bi.rem_euclid(n).unwrap();

    for &bit in bits.iter().skip(1) {
        // Double: (U_{2k}, V_{2k}, Q^{2k})
        let u2 = (u.clone() * v.clone()).div_rem(n).unwrap().1;
        let v2 = (v.clone() * v.clone() - two.clone() * qk.clone())
            .rem_euclid(n)
            .unwrap();
        let qk2 = (qk.clone() * qk).div_rem(n).unwrap().1;
        u = u2;
        v = v2;
        qk = qk2;

        if bit {
            // Step +1 with P = 1:
            // U_{k+1} = (U_k + V_k) / 2, V_{k+1} = (D*U_k + V_k) / 2, Q^{k+1} = Q^k * Q
            let u_next = halve_mod_odd(&(u.clone() + v.clone()), n);
            let v_next = halve_mod_odd(&(d_bi.clone() * u + v), n);
            let qk_next = (qk * q_bi.clone()).rem_euclid(n).unwrap();
            u = u_next;
            v = v_next;
            qk = qk_next;
        }
    }

    if u.is_zero() || v.is_zero() {
        return true;
    }
    for _ in 1..s {
        v = (v.clone() * v - two.clone() * qk.clone())
            .rem_euclid(n)
            .unwrap();
        qk = (qk.clone() * qk).div_rem(n).unwrap().1;
        if v.is_zero() {
            return true;
        }
    }
    false
}

/// Primality test for arbitrary-precision integers (`BigInt`).
///
/// - For `n < 2^64`: deterministic 7-base Miller–Rabin via [`is_prime`].
/// - For `2^64 <= n < 3,317,044,064,679,887,385,961,981` (~`3.317e24`): deterministic
///   13-base Miller–Rabin (Sorenson & Webster 2015).
/// - For `n >= 3.317e24`: Baillie–PSW (base-2 strong PRP + perfect-square check +
///   Selfridge strong Lucas PRP).
pub fn is_prime_big(n: &BigInt) -> bool {
    if n < &BigInt::from_i64(2) {
        return false;
    }
    if let Some(u) = n.to_u64() {
        return is_prime(u);
    }
    const SMALL_TRIAL: [u64; 25] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
        89, 97,
    ];
    for &p in &SMALL_TRIAL {
        if n.abs_rem_u64(p) == 0 {
            return false;
        }
    }
    let n_minus_1 = n.clone() - BigInt::one();
    let mut d = n_minus_1.clone();
    let mut s = 0u32;
    while d.is_even() {
        d = d.div_rem_u32(2).unwrap().0;
        s += 1;
    }
    // Sorenson-Webster (2015) deterministic bound for first 13 prime bases:
    // 3,317,044,064,679,887,385,961,981
    let det_bound = BigInt::parse_str("3317044064679887385961981").unwrap();
    if n < &det_bound {
        for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41] {
            if !miller_rabin_witness_big(n, &n_minus_1, &d, s, a) {
                return false;
            }
        }
        true
    } else {
        // BPSW: base-2 Miller-Rabin + perfect square check + strong Lucas PRP
        if !miller_rabin_witness_big(n, &n_minus_1, &d, s, 2) {
            return false;
        }
        if let Some(root) = crate::bigint::integer_sqrt_floor(n)
            && root.clone() * root == *n
        {
            return false;
        }
        strong_lucas_prp_big(n)
    }
}

/// Smallest prime strictly greater than `n` for arbitrary-precision integers.
pub fn next_prime_big(n: &BigInt) -> BigInt {
    let two = BigInt::from_i64(2);
    if n < &two {
        return two;
    }
    let mut cand = if n.is_even() {
        n.clone() + BigInt::one()
    } else {
        n.clone() + two.clone()
    };
    while !is_prime_big(&cand) {
        cand = cand + two.clone();
    }
    cand
}

fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let mut a = a % m;
    let mut b = b % m;
    if let Some(prod) = a.checked_mul(b) {
        return prod % m;
    }
    let mut res: u128 = 0;
    while b > 0 {
        if b & 1 == 1 {
            res = if res >= m - a { res - (m - a) } else { res + a };
        }
        a = if a >= m - a { a - (m - a) } else { a + a };
        b >>= 1;
    }
    res
}

fn pollard_rho_brent_u128(n: u128) -> Option<u128> {
    if n.is_multiple_of(2) {
        return Some(2);
    }
    for c in 1u128..=64 {
        let mut y = (c + 1) % n;
        let mut r = 1u64;
        let mut q = 1u128;
        let mut g = 1u128;
        let mut x = y;
        let mut ys = y;
        let mut steps = 0usize;
        const M: u64 = 128;
        while g == 1 && steps < 400_000 {
            x = y;
            for _ in 0..r {
                y = (mul_mod_u128(y, y, n) + c) % n;
            }
            let mut k = 0u64;
            while k < r && g == 1 {
                ys = y;
                let lim = M.min(r - k);
                for _ in 0..lim {
                    y = (mul_mod_u128(y, y, n) + c) % n;
                    let diff = x.abs_diff(y);
                    q = mul_mod_u128(q, diff, n);
                    steps += 1;
                }
                g = gcd(q, n);
                k += lim;
            }
            r <<= 1;
        }
        if g == n {
            loop {
                ys = (mul_mod_u128(ys, ys, n) + c) % n;
                g = gcd(x.abs_diff(ys), n);
                if g > 1 {
                    break;
                }
            }
        }
        if g > 1 && g < n {
            return Some(g);
        }
    }
    None
}

fn pollard_rho_brent_big(n: &BigInt) -> Option<BigInt> {
    if n.is_even() {
        return Some(BigInt::from_i64(2));
    }
    if let Some(u) = n.to_u128() {
        return pollard_rho_brent_u128(u).map(BigInt::from_u128);
    }
    let one = BigInt::one();
    for c_i in 1i64..=32 {
        let c = BigInt::from_i64(c_i);
        let mut y = BigInt::from_i64(c_i + 1).div_rem(n).unwrap().1;
        let mut r = 1u64;
        let mut q = one.clone();
        let mut g = one.clone();
        let mut x = y.clone();
        let mut ys = y.clone();
        let mut steps = 0usize;
        const M: u64 = 128;
        while g == one && steps < 200_000 {
            x = y.clone();
            for _ in 0..r {
                y = (y.clone() * y + c.clone()).div_rem(n).unwrap().1;
            }
            let mut k = 0u64;
            while k < r && g == one {
                ys = y.clone();
                let lim = M.min(r - k);
                for _ in 0..lim {
                    y = (y.clone() * y + c.clone()).div_rem(n).unwrap().1;
                    let diff = (x.clone() - y.clone()).abs();
                    q = (q * diff).div_rem(n).unwrap().1;
                    steps += 1;
                }
                g = q.gcd(n);
                k += lim;
            }
            r <<= 1;
        }
        if g == *n {
            loop {
                ys = (ys.clone() * ys + c.clone()).div_rem(n).unwrap().1;
                g = (x.clone() - ys.clone()).abs().gcd(n);
                if g > one {
                    break;
                }
            }
        }
        if g > one && g < *n {
            return Some(g);
        }
    }
    None
}

/// Prime factorization of a positive `BigInt` (`n >= 1`) as `(prime, exponent)` pairs in
/// ascending order, using trial division up to 10,000 followed by Pollard's rho (Brent variant).
pub fn prime_factors_big(n: &BigInt) -> Result<Vec<(BigInt, u32)>, String> {
    if !n.is_positive() {
        return Err("Asal çarpanlara ayırma pozitif tam sayı gerektirir".into());
    }
    let one = BigInt::one();
    if *n == one {
        return Ok(Vec::new());
    }
    let mut counts: BTreeMap<BigInt, u32> = BTreeMap::new();
    let mut rem = n.clone();
    for &p in small_primes_up_to_10000() {
        let p_u64 = p as u64;
        if rem.abs_rem_u64(p_u64) == 0 {
            let mut exp = 0u32;
            while rem.abs_rem_u64(p_u64) == 0 {
                rem = rem.div_rem_u32(p).unwrap().0;
                exp += 1;
            }
            *counts.entry(BigInt::from_i64(p as i64)).or_insert(0) += exp;
            if rem == one {
                break;
            }
        }
    }
    let mut stack = Vec::new();
    if rem > one {
        stack.push(rem);
    }
    while let Some(m) = stack.pop() {
        if m == one {
            continue;
        }
        if is_prime_big(&m) {
            *counts.entry(m).or_insert(0) += 1;
            continue;
        }
        // Check perfect square first (Pollard's rho can struggle on prime squares)
        if let Some(root) = crate::bigint::integer_sqrt_floor(&m)
            && root.clone() * root.clone() == m
        {
            stack.push(root.clone());
            stack.push(root);
            continue;
        }
        let d = pollard_rho_brent_big(&m)
            .ok_or_else(|| "Sayı çarpanlarına ayırma sınırı aşıldı".to_string())?;
        let other = m / d.clone();
        stack.push(d);
        stack.push(other);
    }
    Ok(counts.into_iter().collect())
}

/// Format integer prime factorization in LaTeX form (e.g. `120` -> `2^{3} \cdot 3 \cdot 5`).
pub fn format_factorization_latex(n: &BigInt) -> Result<String, String> {
    if n.is_zero() {
        return Err("0 sayısı asal çarpanlarına ayrılamaz".into());
    }
    let abs_n = n.abs();
    if abs_n == BigInt::one() {
        return Ok(if n.is_negative() { "-1".into() } else { "1".into() });
    }
    let factors = prime_factors_big(&abs_n)?;
    let parts: Vec<String> = factors
        .into_iter()
        .map(|(p, e)| {
            if e == 1 {
                p.to_string()
            } else {
                format!("{p}^{{{e}}}")
            }
        })
        .collect();
    let body = parts.join(r" \cdot ");
    Ok(if n.is_negative() {
        format!("-{body}")
    } else {
        body
    })
}

/// Arbitrary-precision Euler's totient `φ(n)` for positive `BigInt`.
pub fn euler_totient_big(n: &BigInt) -> Result<BigInt, String> {
    if !n.is_positive() {
        return Err("Euler totient pozitif tam sayı gerektirir".into());
    }
    if *n == BigInt::one() {
        return Ok(BigInt::one());
    }
    let mut res = n.clone();
    for (p, _) in prime_factors_big(n)? {
        res = (res / p.clone()) * (p - BigInt::one());
    }
    Ok(res)
}

/// Arbitrary-precision modular exponentiation `base^exp mod modulus` (supports negative exponents
/// when `gcd(base, modulus) == 1`).
pub fn mod_pow_big(base: &BigInt, exp: &BigInt, modulus: &BigInt) -> Result<BigInt, String> {
    if !modulus.is_positive() {
        return Err("Modül pozitif tam sayı olmalıdır".into());
    }
    if *modulus == BigInt::one() {
        return Ok(BigInt::zero());
    }
    if exp.is_negative() {
        let inv = base
            .mod_inverse(modulus)
            .ok_or_else(|| "Modüler ters mevcut değil".to_string())?;
        inv.mod_pow(&exp.abs(), modulus)
            .ok_or_else(|| "Modüler üs hesaplanamadı".to_string())
    } else {
        base.mod_pow(exp, modulus)
            .ok_or_else(|| "Modüler üs hesaplanamadı".to_string())
    }
}

/// Arbitrary-precision modular multiplicative inverse `a^(-1) mod m`.
pub fn mod_inverse_big(a: &BigInt, m: &BigInt) -> Result<BigInt, String> {
    if !m.is_positive() {
        return Err("Modül pozitif tam sayı olmalıdır".into());
    }
    a.mod_inverse(m)
        .ok_or_else(|| "Modüler ters mevcut değil".to_string())
}
