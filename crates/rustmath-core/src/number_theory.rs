//! Number theory and combinatorics: GCD, extended Euclidean algorithm, modular arithmetic,
//! deterministic Miller-Rabin primality, prime factorization, Euler's totient, and binomials.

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
