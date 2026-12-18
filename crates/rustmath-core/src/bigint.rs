//! Arbitrary-precision signed integers (`BigInt`) and exact rationals (`BigRational`)
//! implemented in pure Rust with base-10^9 limbs (zero external dependencies).

use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Rem, Sub};

use serde::{Deserialize, Serialize};

use crate::cas::Expr;
use crate::rational::Rational;

const BASE: u64 = 1_000_000_000;

/// Arbitrary-precision signed integer stored in little-endian base-10^9 limbs.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct BigInt {
    /// `true` if negative (never `true` for zero).
    neg: bool,
    /// Little-endian limbs in `[0, BASE)`. No trailing zero limbs.
    limbs: Vec<u32>,
}

impl BigInt {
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
/// Returns `None` for irrational functions (`sin`, `cos`, `pi`, `e`, non-square `sqrt`, etc.).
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
        Expr::Abs(a) => {
            let v = eval_exact_big_rational(a, vars)?;
            Some(if v.num.is_negative() { -v } else { v })
        }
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
        Expr::Pow(base, exp) => {
            let b = eval_exact_big_rational(base, vars)?;
            let e = eval_exact_big_rational(exp, vars)?;
            if e.is_integer() {
                let k = e.num.to_i128()?;
                if k.unsigned_abs() <= 100_000 {
                    return b.pow_i32(k as i32);
                }
            }
            None
        }
        Expr::Call(name, arg) if name == "sqrt" => {
            let v = eval_exact_big_rational(arg, vars)?;
            if v.num.is_negative() {
                return None;
            }
            let n_sqrt = int_sqrt_exact(&v.num)?;
            let d_sqrt = int_sqrt_exact(&v.den)?;
            BigRational::new(n_sqrt, d_sqrt)
        }
        _ => None,
    }
}

fn int_sqrt_exact(n: &BigInt) -> Option<BigInt> {
    let x=integer_sqrt_floor(n)?;
    (x.clone()*x.clone()==*n).then_some(x)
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
