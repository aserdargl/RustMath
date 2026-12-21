//! Arbitrary-precision signed integers (`BigInt`) and exact rationals (`BigRational`)
//! implemented in pure Rust with base-10^9 limbs (zero external dependencies).

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Rem, Sub};

use serde::{Deserialize, Serialize};

use crate::cas::Expr;
use crate::rational::Rational;

const BASE: u64 = 1_000_000_000;
pub(crate) const POWER_DIGITS: usize = 20_000;

/// Arbitrary-precision signed integer stored in little-endian base-10^9 limbs.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct BigInt {
    /// `true` if negative (never `true` for zero).
    neg: bool,
    /// Little-endian limbs in `[0, BASE)`. No trailing zero limbs.
    limbs: Vec<u32>,
}

impl BigInt {
    pub(crate) fn decimal_digits(&self) -> usize {
        self.limbs.last().map_or(1, |high| {
            9 * (self.limbs.len() - 1) + high.ilog10() as usize + 1
        })
    }

    pub fn zero() -> Self {
        Self {
            neg: false,
            limbs: Vec::new(),
        }
    }

    pub fn one() -> Self {
        Self {
            neg: false,
            limbs: vec![1],
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn is_negative(&self) -> bool {
        self.neg && !self.is_zero()
    }

    pub fn is_positive(&self) -> bool {
        !self.neg && !self.is_zero()
    }

    pub fn abs(&self) -> Self {
        Self {
            neg: false,
            limbs: self.limbs.clone(),
        }
    }

    pub fn from_i64(n: i64) -> Self {
        Self::from_i128(n as i128)
    }

    pub fn from_i128(n: i128) -> Self {
        if n == 0 {
            return Self::zero();
        }
        let neg = n < 0;
        let mut v = n.unsigned_abs();
        let mut limbs = Vec::new();
        while v > 0 {
            limbs.push((v % (BASE as u128)) as u32);
            v /= BASE as u128;
        }
        Self { neg, limbs }
    }

    pub fn from_u128(mut v: u128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let mut limbs = Vec::new();
        while v > 0 {
            limbs.push((v % (BASE as u128)) as u32);
            v /= BASE as u128;
        }
        Self { neg: false, limbs }
    }

    pub fn to_i128(&self) -> Option<i128> {
        if self.is_zero() {
            return Some(0);
        }
        let mut acc: u128 = 0;
        for &limb in self.limbs.iter().rev() {
            acc = acc.checked_mul(BASE as u128)?.checked_add(limb as u128)?;
        }
        if self.neg {
            if acc == (i128::MAX as u128) + 1 {
                Some(i128::MIN)
            } else if acc <= i128::MAX as u128 {
                Some(-(acc as i128))
            } else {
                None
            }
        } else if acc <= i128::MAX as u128 {
            Some(acc as i128)
        } else {
            None
        }
    }

    pub fn to_u64(&self) -> Option<u64> {
        if self.is_negative() {
            return None;
        }
        let mut acc: u64 = 0;
        for &limb in self.limbs.iter().rev() {
            acc = acc.checked_mul(BASE)?.checked_add(limb as u64)?;
        }
        Some(acc)
    }

    pub fn to_u128(&self) -> Option<u128> {
        if self.is_negative() {
            return None;
        }
        let mut acc: u128 = 0;
        for &limb in self.limbs.iter().rev() {
            acc = acc.checked_mul(BASE as u128)?.checked_add(limb as u128)?;
        }
        Some(acc)
    }

    pub fn is_even(&self) -> bool {
        self.limbs.first().copied().unwrap_or(0) % 2 == 0
    }

    /// Fast remainder `|self| % d` for a positive `u64` divisor.
    pub fn abs_rem_u64(&self, d: u64) -> u64 {
        debug_assert!(d > 0);
        let mut rem: u128 = 0;
        let d128 = d as u128;
        let base128 = BASE as u128;
        for &limb in self.limbs.iter().rev() {
            rem = (rem * base128 + limb as u128) % d128;
        }
        rem as u64
    }

    /// Fast division by a positive `u32`, returning `(quotient, non-negative magnitude remainder)`.
    pub fn div_rem_u32(&self, d: u32) -> Option<(Self, u32)> {
        if d == 0 {
            return None;
        }
        let (q_limbs, r) = Self::div_rem_abs_u32(&self.limbs, d);
        let mut q = Self {
            neg: !q_limbs.is_empty() && self.neg,
            limbs: q_limbs,
        };
        q.normalize();
        Some((q, r))
    }

    /// Euclidean remainder in `[0, |m|)` for non-zero `m`.
    pub fn rem_euclid(&self, m: &Self) -> Option<Self> {
        let (_, r) = self.div_rem(m)?;
        if r.is_negative() {
            Some(r + m.abs())
        } else {
            Some(r)
        }
    }

    pub fn lcm(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let a = self.abs();
        let b = other.abs();
        let g = a.gcd(&b);
        (a / g) * b
    }

    /// Extended Euclidean algorithm returning `(g, x, y)` such that `a * x + b * y = g = gcd(|a|, |b|) >= 0`.
    pub fn extended_gcd(a: &Self, b: &Self) -> (Self, Self, Self) {
        let mut old_r = a.abs();
        let mut r = b.abs();
        let mut old_s = Self::one();
        let mut s = Self::zero();
        let mut old_t = Self::zero();
        let mut t = Self::one();
        while !r.is_zero() {
            let (q, rem) = old_r.div_rem(&r).unwrap();
            old_r = r;
            r = rem;
            let new_s = old_s - q.clone() * s.clone();
            old_s = s;
            s = new_s;
            let new_t = old_t - q * t.clone();
            old_t = t;
            t = new_t;
        }
        if a.is_negative() {
            old_s = -old_s;
        }
        if b.is_negative() {
            old_t = -old_t;
        }
        (old_r, old_s, old_t)
    }

    /// Modular multiplicative inverse `self^(-1) mod m` in `[0, m)` for `m > 0`,
    /// returning `None` if `m <= 0` or `gcd(self, m) != 1`.
    pub fn mod_inverse(&self, m: &Self) -> Option<Self> {
        if !m.is_positive() {
            return None;
        }
        if *m == Self::one() {
            return Some(Self::zero());
        }
        let a = self.rem_euclid(m)?;
        let (g, x, _) = Self::extended_gcd(&a, m);
        if g != Self::one() {
            None
        } else {
            x.rem_euclid(m)
        }
    }

    /// Modular exponentiation `self^exp mod m` for `exp >= 0` and `m > 0`.
    pub fn mod_pow(&self, exp: &Self, m: &Self) -> Option<Self> {
        if !m.is_positive() || exp.is_negative() {
            return None;
        }
        if *m == Self::one() {
            return Some(Self::zero());
        }
        let mut base = self.rem_euclid(m)?;
        let mut e = exp.clone();
        let mut result = Self::one();
        while !e.is_zero() {
            let (q, rem) = e.div_rem_u32(2).unwrap();
            if rem == 1 {
                result = (result * base.clone()).div_rem(m).unwrap().1;
            }
            e = q;
            if !e.is_zero() {
                base = (base.clone() * base).div_rem(m).unwrap().1;
            }
        }
        Some(result)
    }

    pub fn to_f64(&self) -> f64 {
        if self.is_zero() {
            return 0.0;
        }
        let mut acc = 0.0_f64;
        for &limb in self.limbs.iter().rev() {
            acc = acc * (BASE as f64) + (limb as f64);
        }
        if self.neg { -acc } else { acc }
    }

    pub fn parse_str(s: &str) -> Option<Self> {
        let s = s.trim();
        if s.is_empty() {
            return None;
        }
        let (neg, digits) = if let Some(rest) = s.strip_prefix('-') {
            (true, rest)
        } else if let Some(rest) = s.strip_prefix('+') {
            (false, rest)
        } else {
            (false, s)
        };
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let digits = digits.trim_start_matches('0');
        if digits.is_empty() {
            return Some(Self::zero());
        }
        let mut limbs = Vec::new();
        let mut end = digits.len();
        while end > 0 {
            let start = end.saturating_sub(9);
            let chunk = digits[start..end].parse::<u32>().ok()?;
            limbs.push(chunk);
            end = start;
        }
        let mut out = Self { neg, limbs };
        out.normalize();
        Some(out)
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.neg = false;
        }
    }

    fn cmp_abs(a: &[u32], b: &[u32]) -> Ordering {
        match a.len().cmp(&b.len()) {
            Ordering::Equal => {
                for (&la, &lb) in a.iter().rev().zip(b.iter().rev()) {
                    match la.cmp(&lb) {
                        Ordering::Equal => continue,
                        ord => return ord,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    fn add_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry: u64 = 0;
        for i in 0..n {
            let av = a.get(i).copied().unwrap_or(0) as u64;
            let bv = b.get(i).copied().unwrap_or(0) as u64;
            let sum = av + bv + carry;
            out.push((sum % BASE) as u32);
            carry = sum / BASE;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    /// Assumes `a >= b` in magnitude.
    fn sub_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow: i64 = 0;
        for (i, &av_u32) in a.iter().enumerate() {
            let av = av_u32 as i64;
            let bv = b.get(i).copied().unwrap_or(0) as i64;
            let mut diff = av - bv - borrow;
            if diff < 0 {
                diff += BASE as i64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(diff as u32);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    fn mul_abs(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let mut carry: u64 = 0;
            for (j, &bv) in b.iter().enumerate() {
                let prod = out[i + j] + (av as u64) * (bv as u64) + carry;
                out[i + j] = prod % BASE;
                carry = prod / BASE;
            }
            if carry > 0 {
                out[i + b.len()] += carry;
            }
        }
        let mut res: Vec<u32> = Vec::with_capacity(out.len());
        let mut carry = 0u64;
        for v in out {
            let s = v + carry;
            res.push((s % BASE) as u32);
            carry = s / BASE;
        }
        while carry > 0 {
            res.push((carry % BASE) as u32);
            carry /= BASE;
        }
        while res.last() == Some(&0) {
            res.pop();
        }
        res
    }

    fn div_rem_abs_u32(a: &[u32], d: u32) -> (Vec<u32>, u32) {
        let d64 = d as u64;
        let mut q = vec![0u32; a.len()];
        let mut rem: u64 = 0;
        for i in (0..a.len()).rev() {
            let cur = rem * BASE + (a[i] as u64);
            q[i] = (cur / d64) as u32;
            rem = cur % d64;
        }
        while q.last() == Some(&0) {
            q.pop();
        }
        (q, rem as u32)
    }

    /// Knuth-style base-10^9 long division of magnitudes: returns `(quotient, remainder)`.
    fn div_rem_abs(a: &[u32], b: &[u32]) -> (Vec<u32>, Vec<u32>) {
        if b.is_empty() {
            panic!("division by zero in BigInt");
        }
        match Self::cmp_abs(a, b) {
            Ordering::Less => return (Vec::new(), a.to_vec()),
            Ordering::Equal => return (vec![1], Vec::new()),
            Ordering::Greater => {}
        }
        if b.len() == 1 {
            let (q, r) = Self::div_rem_abs_u32(a, b[0]);
            let rem = if r == 0 { Vec::new() } else { vec![r] };
            return (q, rem);
        }

        // Normalize so that highest limb of b >= BASE / 2
        let norm = (BASE / (b[b.len() - 1] as u64 + 1)) as u32;
        let mut u = if norm > 1 {
            Self::mul_abs(a, &[norm])
        } else {
            a.to_vec()
        };
        let v = if norm > 1 {
            Self::mul_abs(b, &[norm])
        } else {
            b.to_vec()
        };

        let n = v.len();
        let m = u.len() - n;
        u.resize(u.len() + 1, 0);
        let mut q = vec![0u32; m + 1];
        let v_hi = v[n - 1] as u64;
        let v_hi2 = v[n - 2] as u64;

        for j in (0..=m).rev() {
            let u2 = (u[j + n] as u64) * BASE + (u[j + n - 1] as u64);
            let mut qhat = u2 / v_hi;
            let mut rhat = u2 % v_hi;
            if qhat >= BASE {
                qhat = BASE - 1;
                rhat = u2 - qhat * v_hi;
            }
            while rhat < BASE && qhat * v_hi2 > rhat * BASE + (u[j + n - 2] as u64) {
                qhat -= 1;
                rhat += v_hi;
            }

            // Subtract qhat * v from u[j..=j+n]
            let mut borrow: i128 = 0;
            for i in 0..n {
                let prod = (qhat as i128) * (v[i] as i128);
                let sub = (u[j + i] as i128) - prod - borrow;
                if sub < 0 {
                    let k = (-sub + (BASE as i128) - 1) / (BASE as i128);
                    u[j + i] = (sub + k * (BASE as i128)) as u32;
                    borrow = k;
                } else {
                    u[j + i] = sub as u32;
                    borrow = 0;
                }
            }
            let top = (u[j + n] as i128) - borrow;
            if top < 0 {
                // qhat was 1 too large
                qhat -= 1;
                let mut carry: u64 = 0;
                for i in 0..n {
                    let sum = (u[j + i] as u64) + (v[i] as u64) + carry;
                    u[j + i] = (sum % BASE) as u32;
                    carry = sum / BASE;
                }
                u[j + n] = ((top + carry as i128) as u64 % BASE) as u32;
            } else {
                u[j + n] = top as u32;
            }
            q[j] = qhat as u32;
        }

        while q.last() == Some(&0) {
            q.pop();
        }
        let mut rem = u[..n].to_vec();
        while rem.last() == Some(&0) {
            rem.pop();
        }
        if norm > 1 && !rem.is_empty() {
            let (unnorm_rem, _) = Self::div_rem_abs_u32(&rem, norm);
            rem = unnorm_rem;
        }
        (q, rem)
    }

    /// Truncating division, returning None for a zero divisor.
    pub fn checked_div(&self, rhs: &Self) -> Option<Self> {
        self.div_rem(rhs).map(|(q, _)| q)
    }

    pub fn div_rem(&self, rhs: &Self) -> Option<(Self, Self)> {
        if rhs.is_zero() {
            return None;
        }
        let (q_limbs, r_limbs) = Self::div_rem_abs(&self.limbs, &rhs.limbs);
        let mut q = Self {
            neg: !q_limbs.is_empty() && (self.neg ^ rhs.neg),
            limbs: q_limbs,
        };
        let mut r = Self {
            neg: !r_limbs.is_empty() && self.neg,
            limbs: r_limbs,
        };
        q.normalize();
        r.normalize();
        Some((q, r))
    }

    pub fn pow(&self, mut exp: u32) -> Self {
        let mut base = self.clone();
        let mut acc = Self::one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = acc * base.clone();
            }
            exp >>= 1;
            if exp > 0 {
                base = base.clone() * base;
            }
        }
        acc
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.abs();
        let mut b = other.abs();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b).unwrap();
            a = b;
            b = r;
        }
        a
    }

    pub fn factorial(n: u32) -> Self {
        let mut acc = Self::one();
        for k in 2..=n {
            acc = acc * Self::from_u128(k as u128);
        }
        acc
    }
}

impl Ord for BigInt {
    fn cmp(&self, other: &Self) -> Ordering {
        match (self.is_negative(), other.is_negative()) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (true, true) => Self::cmp_abs(&other.limbs, &self.limbs),
            (false, false) => Self::cmp_abs(&self.limbs, &other.limbs),
        }
    }
}

impl PartialOrd for BigInt {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for BigInt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return f.write_str("0");
        }
        if self.neg {
            f.write_str("-")?;
        }
        let mut it = self.limbs.iter().rev();
        if let Some(first) = it.next() {
            write!(f, "{first}")?;
        }
        for &limb in it {
            write!(f, "{limb:09}")?;
        }
        Ok(())
    }
}

impl Neg for BigInt {
    type Output = Self;
    fn neg(mut self) -> Self {
        if !self.is_zero() {
            self.neg = !self.neg;
        }
        self
    }
}

impl Neg for &BigInt {
    type Output = BigInt;
    fn neg(self) -> BigInt {
        self.clone().neg()
    }
}

impl Add for BigInt {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        if self.is_zero() {
            return rhs;
        }
        if rhs.is_zero() {
            return self;
        }
        if self.neg == rhs.neg {
            let mut res = Self {
                neg: self.neg,
                limbs: Self::add_abs(&self.limbs, &rhs.limbs),
            };
            res.normalize();
            res
        } else {
            match Self::cmp_abs(&self.limbs, &rhs.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut res = Self {
                        neg: self.neg,
                        limbs: Self::sub_abs(&self.limbs, &rhs.limbs),
                    };
                    res.normalize();
                    res
                }
                Ordering::Less => {
                    let mut res = Self {
                        neg: rhs.neg,
                        limbs: Self::sub_abs(&rhs.limbs, &self.limbs),
                    };
                    res.normalize();
                    res
                }
            }
        }
    }
}

impl Sub for BigInt {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Mul for BigInt {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut res = Self {
            neg: self.neg ^ rhs.neg,
            limbs: Self::mul_abs(&self.limbs, &rhs.limbs),
        };
        res.normalize();
        res
    }
}

impl Div for BigInt {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        self.div_rem(&rhs).expect("division by zero").0
    }
}

impl Rem for BigInt {
    type Output = Self;
    fn rem(self, rhs: Self) -> Self {
        self.div_rem(&rhs).expect("division by zero").1
    }
}

/// Arbitrary-precision exact rational `num / den` (`den > 0`, `gcd(|num|, den) = 1`).
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct BigRational {
    pub num: BigInt,
    pub den: BigInt,
}

impl BigRational {
    pub fn new(num: BigInt, den: BigInt) -> Option<Self> {
        if den.is_zero() {
            return None;
        }
        if num.is_zero() {
            return Some(Self {
                num: BigInt::zero(),
                den: BigInt::one(),
            });
        }
        let (n, d) = if den.is_negative() {
            (-num, -den)
        } else {
            (num, den)
        };
        let g = n.gcd(&d);
        Some(Self {
            num: n / g.clone(),
            den: d / g,
        })
    }

    pub fn from_int(n: BigInt) -> Self {
        Self {
            num: n,
            den: BigInt::one(),
        }
    }

    pub fn from_rational(r: Rational) -> Self {
        Self {
            num: BigInt::from_i128(r.num),
            den: BigInt::from_i128(r.den),
        }
    }

    pub fn to_rational(&self) -> Option<Rational> {
        Rational::new(self.num.to_i128()?, self.den.to_i128()?)
    }

    pub fn from_f64_exact(v: f64) -> Option<Self> {
        Rational::from_f64_exact(v).map(Self::from_rational)
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn is_integer(&self) -> bool {
        self.den == BigInt::one()
    }

    pub fn to_f64(&self) -> f64 {
        self.num.to_f64() / self.den.to_f64()
    }

    pub fn abs(&self) -> Self {
        Self {
            num: self.num.abs(),
            den: self.den.clone(),
        }
    }

    pub fn signum(&self) -> i64 {
        if self.num.is_positive() {
            1
        } else if self.num.is_negative() {
            -1
        } else {
            0
        }
    }

    /// Greatest integer `<= self`.
    pub fn floor(&self) -> BigInt {
        big_rational_floor(self)
    }

    /// Least integer `>= self`.
    pub fn ceil(&self) -> BigInt {
        big_rational_ceil(self)
    }

    /// Nearest integer using **round-half-away-from-zero** (`0.5 -> 1`, `-0.5 -> -1`,
    /// `2.5 -> 3`, `-2.5 -> -3`), matching `Rational::round_half_away` and `f64::round`.
    pub fn round_half_away(&self) -> BigInt {
        if self.is_integer() {
            return self.num.clone();
        }
        let abs_num = self.num.abs();
        let (q, rem) = abs_num.div_rem(&self.den).expect("BigRational denominator is non-zero");
        let rounded = if rem * BigInt::from_i64(2) >= self.den {
            q + BigInt::one()
        } else {
            q
        };
        if self.num.is_negative() {
            -rounded
        } else {
            rounded
        }
    }

    // Bound expression evaluation without restricting direct arithmetic library calls.
    fn eval_power(&self, exp: i32) -> Option<Self> {
        for part in [&self.num, &self.den] {
            if !matches!(part.limbs.as_slice(), [] | [1])
                && part.decimal_digits().saturating_mul(exp.unsigned_abs() as usize) > POWER_DIGITS
            {
                return None;
            }
        }
        self.pow_i32(exp)
    }

    pub fn pow_i32(&self, exp: i32) -> Option<Self> {
        if exp == 0 {
            return Some(Self::from_int(BigInt::one()));
        }
        if exp > 0 {
            let e = exp as u32;
            Some(Self {
                num: self.num.pow(e),
                den: self.den.pow(e),
            })
        } else {
            if self.is_zero() {
                return None;
            }
            let e = exp.unsigned_abs();
            Self::new(self.den.pow(e), self.num.pow(e))
        }
    }
}

impl Ord for BigRational {
    fn cmp(&self, other: &Self) -> Ordering {
        let lhs = self.num.clone() * other.den.clone();
        let rhs = other.num.clone() * self.den.clone();
        lhs.cmp(&rhs)
    }
}

impl PartialOrd for BigRational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl fmt::Display for BigRational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den == BigInt::one() {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

impl Neg for BigRational {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            num: -self.num,
            den: self.den,
        }
    }
}

impl Add for BigRational {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        let num = self.num * rhs.den.clone() + rhs.num * self.den.clone();
        let den = self.den * rhs.den;
        Self::new(num, den).expect("non-zero denominators")
    }
}

impl Sub for BigRational {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        let num = self.num * rhs.den.clone() - rhs.num * self.den.clone();
        let den = self.den * rhs.den;
        Self::new(num, den).expect("non-zero denominators")
    }
}

impl Mul for BigRational {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        let num = self.num * rhs.num;
        let den = self.den * rhs.den;
        Self::new(num, den).expect("non-zero denominators")
    }
}

impl Div for BigRational {
    type Output = Option<Self>;
    fn div(self, rhs: Self) -> Option<Self> {
        if rhs.is_zero() {
            return None;
        }
        let num = self.num * rhs.den;
        let den = self.den * rhs.num;
        Self::new(num, den)
    }
}

/// Evaluate an `Expr` using arbitrary-precision `BigRational` arithmetic without overflow.
///
/// Supports arithmetic, integer powers (including negative exponents), `Factorial`,
/// `double_factorial`, `subfactorial`, `Sum`, `Prod` (finite integer bounds), `binomial`, `nPr`,
/// `gcd`, `lcm`, `floor`, `ceil`, `round` (half-away-from-zero: `±0.5 -> ±1`), `mod`/`%`,
/// `div`/`//`, `abs`, `sign`, `min`, `max`, exact `sqrt`/`cbrt`, exact trig at special `π`
/// multiples, and BigInt number theory (`is_prime`, `next_prime`, `euler_totient`, `mod_pow`,
/// `mod_inverse`).
/// Returns `None` if the result is inexact or exceeds the evaluation budget
/// (100,000 exponent magnitude and 20,000 estimated digits per numerator or denominator).
pub fn eval_exact_big_rational(
    expr: &Expr,
    vars: &std::collections::HashMap<String, BigRational>,
) -> Option<BigRational> {
    match expr {
        Expr::Num(v) => BigRational::from_f64_exact(*v),
        Expr::ExactInt(s) => BigInt::parse_str(s).map(BigRational::from_int),
        Expr::Var(name) => vars.get(name).cloned(),
        Expr::Neg(a) => Some(-eval_exact_big_rational(a, vars)?),
        Expr::Add(a, b) => Some(eval_exact_big_rational(a, vars)? + eval_exact_big_rational(b, vars)?),
        Expr::Sub(a, b) => Some(eval_exact_big_rational(a, vars)? - eval_exact_big_rational(b, vars)?),
        Expr::Mul(a, b) => Some(eval_exact_big_rational(a, vars)? * eval_exact_big_rational(b, vars)?),
        Expr::Div(a, b) => eval_exact_big_rational(a, vars)? / eval_exact_big_rational(b, vars)?,
        Expr::Abs(a) => Some(eval_exact_big_rational(a, vars)?.abs()),
        Expr::Factorial(a) => {
            let v = eval_exact_big_rational(a, vars)?;
            if !v.is_integer() || v.num.is_negative() {
                return None;
            }
            let n = v.num.to_i128()?;
            if n > 10_000 {
                return None;
            }
            Some(BigRational::from_int(BigInt::factorial(n as u32)))
        }
        Expr::Integral { .. } => {
            // Iterated integrals of polynomials with polynomial bounds are exact.
            let p = crate::calculus::polynomial_definite(expr)?;
            let mut acc = BigRational::from_int(BigInt::zero());
            for (mono, c) in &p.terms {
                let mut term = BigRational::from_rational(*c);
                for (v, k) in mono {
                    term = term * vars.get(v)?.pow_i32(i32::try_from(*k).ok()?)?;
                }
                acc = acc + term;
            }
            Some(acc)
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        } => {
            let sv = eval_exact_big_rational(start, vars)?;
            let ev = eval_exact_big_rational(end, vars)?;
            if !sv.is_integer() || !ev.is_integer() {
                return None;
            }
            let s = sv.num.to_i128()?;
            let e = ev.num.to_i128()?;
            if s > e {
                return Some(BigRational::from_int(BigInt::zero()));
            }
            if e.checked_sub(s)? > 10_000 {
                return None;
            }
            let mut local = vars.clone();
            let mut acc = BigRational::from_int(BigInt::zero());
            for k in s..=e {
                local.insert(var.clone(), BigRational::from_int(BigInt::from_i128(k)));
                acc = acc + eval_exact_big_rational(body, &local)?;
                if acc.num.decimal_digits() > 50_000 || acc.den.decimal_digits() > 50_000 {
                    return None;
                }
            }
            Some(acc)
        }
        Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            let sv = eval_exact_big_rational(start, vars)?;
            let ev = eval_exact_big_rational(end, vars)?;
            if !sv.is_integer() || !ev.is_integer() {
                return None;
            }
            let s = sv.num.to_i128()?;
            let e = ev.num.to_i128()?;
            if s > e {
                return Some(BigRational::from_int(BigInt::one()));
            }
            if e.checked_sub(s)? > 10_000 {
                return None;
            }
            let mut local = vars.clone();
            let mut acc = BigRational::from_int(BigInt::one());
            for k in s..=e {
                local.insert(var.clone(), BigRational::from_int(BigInt::from_i128(k)));
                acc = acc * eval_exact_big_rational(body, &local)?;
                if acc.num.decimal_digits() > 50_000 || acc.den.decimal_digits() > 50_000 {
                    return None;
                }
            }
            Some(acc)
        }
        Expr::Pow(base, exp) => {
            let e = eval_exact_big_rational(exp, vars)?;
            let k = e.num.to_i128()?;
            if !e.is_integer() || k.unsigned_abs() > 100_000 {
                return None;
            }
            // Reduce even powers before requiring an exact square root.
            // Keep the real-domain check, including for a zero exponent.
            if k % 2 == 0
                && let Expr::Call(name, arg) = base.as_ref()
                && name == "sqrt"
            {
                let r = eval_exact_big_rational(arg, vars)?;
                if r.num.is_negative() {
                    return None;
                }
                return r.eval_power((k / 2) as i32);
            }
            eval_exact_big_rational(base, vars)?.eval_power(k as i32)
        }
        Expr::Call(name, arg) => match name.as_str() {
            "abs" => Some(eval_exact_big_rational(arg, vars)?.abs()),
            "sign" | "sgn" => Some(BigRational::from_int(BigInt::from_i64(
                eval_exact_big_rational(arg, vars)?.signum(),
            ))),
            "floor" => Some(BigRational::from_int(eval_exact_big_rational(arg, vars)?.floor())),
            "ceil" => Some(BigRational::from_int(eval_exact_big_rational(arg, vars)?.ceil())),
            "round" => Some(BigRational::from_int(
                eval_exact_big_rational(arg, vars)?.round_half_away(),
            )),
            "min" | "max" => eval_exact_big_rational(arg, vars),
            "gcd" | "lcm" => {
                let v = eval_exact_big_rational(arg, vars)?;
                if !v.is_integer() {
                    return None;
                }
                Some(BigRational::from_int(v.num.abs()))
            }
            "exp" => {
                if eval_exact_big_rational(arg, vars)?.is_zero() {
                    Some(BigRational::from_int(BigInt::one()))
                } else {
                    None
                }
            }
            "sin" | "cos" | "tan" => {
                // Preserve exact values inside sums, products and nested functions.
                if !vars.contains_key("pi")
                    && let Some(value) = crate::assumptions::exact_trig_pi_multiple(name, arg)
                {
                    return eval_exact_big_rational(&value, vars);
                }
                if eval_exact_big_rational(arg, vars)?.is_zero() {
                    Some(BigRational::from_int(BigInt::from_i64(i64::from(
                        name == "cos",
                    ))))
                } else {
                    None
                }
            }
            "sqrt" => {
                let v = eval_exact_big_rational(arg, vars)?;
                if v.num.is_negative() {
                    return None;
                }
                let n_sqrt = int_sqrt_exact(&v.num)?;
                let d_sqrt = int_sqrt_exact(&v.den)?;
                BigRational::new(n_sqrt, d_sqrt)
            }
            "cbrt" => {
                let v = eval_exact_big_rational(arg, vars)?;
                let n_cbrt = int_cbrt_exact(&v.num.abs())?;
                let d_cbrt = int_cbrt_exact(&v.den)?;
                let signed_n = if v.num.is_negative() { -n_cbrt } else { n_cbrt };
                BigRational::new(signed_n, d_cbrt)
            }
            "double_factorial" | "factorial2" => {
                let v = eval_exact_big_rational(arg, vars)?;
                if !v.is_integer() || v.num.is_negative() {
                    return None;
                }
                let n = v.num.to_i128()?;
                if n > 20_000 {
                    return None;
                }
                let mut acc = BigInt::one();
                let mut k = n as i64;
                while k > 1 {
                    acc = acc * BigInt::from_i64(k);
                    k -= 2;
                }
                Some(BigRational::from_int(acc))
            }
            "subfactorial" | "derangements" => {
                let v = eval_exact_big_rational(arg, vars)?;
                if !v.is_integer() || v.num.is_negative() {
                    return None;
                }
                let n = v.num.to_i128()? as i64;
                if n > 5_000 {
                    return None;
                }
                if n == 0 {
                    return Some(BigRational::from_int(BigInt::one()));
                }
                if n == 1 {
                    return Some(BigRational::from_int(BigInt::zero()));
                }
                let mut prev2 = BigInt::one();
                let mut prev1 = BigInt::zero();
                for k in 2..=n {
                    let cur = BigInt::from_i64(k - 1) * (prev1.clone() + prev2);
                    prev2 = prev1;
                    prev1 = cur;
                }
                Some(BigRational::from_int(prev1))
            }
            "is_prime" | "isprime" => {
                let v = eval_exact_big_rational(arg, vars)?;
                if !v.is_integer() {
                    return None;
                }
                let p = if v.num >= BigInt::from_i64(2) && crate::number_theory::is_prime_big(&v.num) {
                    BigInt::one()
                } else {
                    BigInt::zero()
                };
                Some(BigRational::from_int(p))
            }
            "next_prime" | "nextprime" => {
                let v = eval_exact_big_rational(arg, vars)?;
                let n = v.floor();
                Some(BigRational::from_int(crate::number_theory::next_prime_big(&n)))
            }
            "euler_totient" | "totient" | "phi" => {
                let v = eval_exact_big_rational(arg, vars)?;
                if !v.is_integer() || !v.num.is_positive() {
                    return None;
                }
                let phi = crate::number_theory::euler_totient_big(&v.num).ok()?;
                Some(BigRational::from_int(phi))
            }
            _ => None,
        },
        Expr::CallMulti(name, args) => match (name.as_str(), args.as_slice()) {
            ("pow", [a, b]) => {
                let e = eval_exact_big_rational(b, vars)?;
                let k = e.num.to_i128()?;
                if !e.is_integer() || k.unsigned_abs() > 100_000 {
                    return None;
                }
                eval_exact_big_rational(a, vars)?.eval_power(k as i32)
            }
            ("div" | "floordiv", [a, b]) => {
                let av = eval_exact_big_rational(a, vars)?;
                let bv = eval_exact_big_rational(b, vars)?;
                if bv.is_zero() {
                    return None;
                }
                let q = (av / bv)?;
                Some(BigRational::from_int(big_rational_floor(&q)))
            }
            ("mod" | "bmod", [a, b]) => {
                let av = eval_exact_big_rational(a, vars)?;
                let bv = eval_exact_big_rational(b, vars)?;
                if bv.is_zero() {
                    return None;
                }
                let q = (av.clone() / bv.clone())?;
                let fl = BigRational::from_int(big_rational_floor(&q));
                Some(av - fl * bv)
            }
            ("binomial" | "nCr" | "ncr" | "choose" | "binom", [n, k]) => {
                let nv = eval_exact_big_rational(n, vars)?;
                let kv = eval_exact_big_rational(k, vars)?;
                if !nv.is_integer() || !kv.is_integer() || nv.num.is_negative() || kv.num.is_negative() {
                    return None;
                }
                let ni = nv.num.to_i128()?;
                let ki = kv.num.to_i128()?;
                if ni > 10_000 {
                    return None;
                }
                if ki > ni {
                    return Some(BigRational::from_int(BigInt::zero()));
                }
                let k_eff = ki.min(ni - ki) as i64;
                let mut res = BigInt::one();
                for i in 1..=k_eff {
                    res = (res * BigInt::from_i64(ni as i64 - k_eff + i)) / BigInt::from_i64(i);
                }
                Some(BigRational::from_int(res))
            }
            ("nPr" | "npr" | "permutations" | "perm", [n, k]) => {
                let nv = eval_exact_big_rational(n, vars)?;
                let kv = eval_exact_big_rational(k, vars)?;
                if !nv.is_integer() || !kv.is_integer() || nv.num.is_negative() || kv.num.is_negative() {
                    return None;
                }
                let ni = nv.num.to_i128()?;
                let ki = kv.num.to_i128()?;
                if ni > 10_000 {
                    return None;
                }
                if ki > ni {
                    return Some(BigRational::from_int(BigInt::zero()));
                }
                let mut res = BigInt::one();
                for i in 0..(ki as i64) {
                    res = res * BigInt::from_i64(ni as i64 - i);
                }
                Some(BigRational::from_int(res))
            }
            ("gcd", list) if !list.is_empty() => {
                let mut acc = BigInt::zero();
                for a in list {
                    let v = eval_exact_big_rational(a, vars)?;
                    if !v.is_integer() {
                        return None;
                    }
                    acc = acc.gcd(&v.num.abs());
                }
                Some(BigRational::from_int(acc))
            }
            ("lcm", list) if !list.is_empty() => {
                let first = eval_exact_big_rational(&list[0], vars)?;
                if !first.is_integer() {
                    return None;
                }
                let mut acc = first.num.abs();
                for a in &list[1..] {
                    let v = eval_exact_big_rational(a, vars)?;
                    if !v.is_integer() {
                        return None;
                    }
                    let b = v.num.abs();
                    if acc.is_zero() || b.is_zero() {
                        acc = BigInt::zero();
                    } else {
                        let g = acc.gcd(&b);
                        acc = (acc / g) * b;
                    }
                }
                Some(BigRational::from_int(acc))
            }
            ("min", list) if !list.is_empty() => {
                let mut best = eval_exact_big_rational(&list[0], vars)?;
                for a in &list[1..] {
                    let v = eval_exact_big_rational(a, vars)?;
                    if v < best {
                        best = v;
                    }
                }
                Some(best)
            }
            ("max", list) if !list.is_empty() => {
                let mut best = eval_exact_big_rational(&list[0], vars)?;
                for a in &list[1..] {
                    let v = eval_exact_big_rational(a, vars)?;
                    if v > best {
                        best = v;
                    }
                }
                Some(best)
            }
            ("mod_pow" | "powmod", [a, e, m]) => {
                let av = eval_exact_big_rational(a, vars)?;
                let ev = eval_exact_big_rational(e, vars)?;
                let mv = eval_exact_big_rational(m, vars)?;
                if !av.is_integer() || !ev.is_integer() || !mv.is_integer() || !mv.num.is_positive() {
                    return None;
                }
                let res = crate::number_theory::mod_pow_big(&av.num, &ev.num, &mv.num).ok()?;
                Some(BigRational::from_int(res))
            }
            ("mod_inverse" | "modinv", [a, m]) => {
                let av = eval_exact_big_rational(a, vars)?;
                let mv = eval_exact_big_rational(m, vars)?;
                if !av.is_integer() || !mv.is_integer() || !mv.num.is_positive() {
                    return None;
                }
                let res = crate::number_theory::mod_inverse_big(&av.num, &mv.num).ok()?;
                Some(BigRational::from_int(res))
            }
            _ => None,
        },
        _ => None,
    }
}

fn big_rational_floor(q: &BigRational) -> BigInt {
    if q.is_integer() {
        return q.num.clone();
    }
    let (quot, rem) = q.num.div_rem(&q.den).expect("BigRational denominator is non-zero");
    if q.num.is_negative() && !rem.is_zero() {
        quot - BigInt::one()
    } else {
        quot
    }
}

fn big_rational_ceil(q: &BigRational) -> BigInt {
    if q.is_integer() {
        return q.num.clone();
    }
    let (quot, rem) = q.num.div_rem(&q.den).expect("BigRational denominator is non-zero");
    if !q.num.is_negative() && !rem.is_zero() {
        quot + BigInt::one()
    } else {
        quot
    }
}

fn int_sqrt_exact(n: &BigInt) -> Option<BigInt> {
    let x = integer_sqrt_floor(n)?;
    (x.clone() * x.clone() == *n).then_some(x)
}

fn int_cbrt_exact(n: &BigInt) -> Option<BigInt> {
    let x = integer_cbrt_floor(n)?;
    (x.clone() * x.clone() * x.clone() == *n).then_some(x)
}

pub(crate) fn integer_cbrt_floor(n: &BigInt) -> Option<BigInt> {
    if n.is_negative() {
        return None;
    }
    if n.is_zero() {
        return Some(BigInt::zero());
    }
    if *n == BigInt::one() {
        return Some(BigInt::one());
    }
    let digits = n.decimal_digits() as u32;
    let mut x = BigInt::from_i64(10).pow(digits.div_ceil(3));
    let two = BigInt::from_i64(2);
    let three = BigInt::from_i64(3);
    loop {
        let x2 = x.clone() * x.clone();
        let y = (two.clone() * x.clone() + n.clone() / x2) / three.clone();
        if y >= x {
            break;
        }
        x = y;
    }
    Some(x)
}

pub(crate) fn integer_sqrt_floor(n: &BigInt) -> Option<BigInt> {
    if n.is_negative() {
        return None;
    }
    if n.is_zero() {
        return Some(BigInt::zero());
    }
    if *n == BigInt::one() {
        return Some(BigInt::one());
    }
    // Newton's method for integer square root
    let mut x = BigInt::from_i64(10).pow((n.to_string().len() as u32).div_ceil(2));
    let two = BigInt::from_i64(2);
    loop {
        let y = (x.clone() + n.clone() / x.clone()) / two.clone();
        if y >= x {
            break;
        }
        x = y;
    }
    Some(x)
}
