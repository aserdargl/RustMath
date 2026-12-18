//! Arbitrary-precision decimal floating-point arithmetic (`BigFloat`) backed by [`BigInt`].
//!
//! Represents `mantissa * 10^(-scale)` with configurable decimal precision (`prec` digits)
//! for high-precision numerical evaluation (`pi`, `e`, `sqrt`, `exp`, `ln`, `sin`, `cos`).

use std::fmt;

use serde::{Deserialize, Serialize};

use crate::bigint::{BigInt, BigRational};

/// Arbitrary-precision decimal floating-point number: `mantissa * 10^(-scale)`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BigFloat {
    /// Scaled integer mantissa.
    pub mantissa: BigInt,
    /// Number of decimal digits after the decimal point (`>= 0`).
    pub scale: u32,
    /// Target working precision in decimal digits.
    pub prec: u32,
}

impl BigFloat {
    pub fn zero(prec: u32) -> Self {
        Self {
            mantissa: BigInt::zero(),
            scale: 0,
            prec: prec.max(10),
        }
    }

    pub fn from_i64(n: i64, prec: u32) -> Self {
        Self {
            mantissa: BigInt::from_i64(n),
            scale: 0,
            prec: prec.max(10),
        }
    }

    pub fn from_big_rational(r: &BigRational, prec: u32) -> Self {
        let p = prec.max(10);
        let factor = BigInt::from_i64(10).pow(p);
        let scaled = (r.num.clone() * factor) / r.den.clone();
        Self {
            mantissa: scaled,
            scale: p,
            prec: p,
        }
    }

    pub fn parse_str(s: &str, prec: u32) -> Option<Self> {
        let s = s.trim();
        if s.is_empty() {
            return None;
        }
        let (neg, body) = if let Some(r) = s.strip_prefix('-') {
            (true, r)
        } else if let Some(r) = s.strip_prefix('+') {
            (false, r)
        } else {
            (false, s)
        };
        let (int_part, frac_part) = body.split_once('.').unwrap_or((body, ""));
        if !int_part.bytes().all(|b| b.is_ascii_digit())
            || !frac_part.bytes().all(|b| b.is_ascii_digit())
            || (int_part.is_empty() && frac_part.is_empty())
        {
            return None;
        }
        let scale = frac_part.len() as u32;
        let combined = format!("{}{}", int_part, frac_part);
        let mut m = BigInt::parse_str(&combined)?;
        if neg {
            m = -m;
        }
        Some(Self {
            mantissa: m,
            scale,
            prec: prec.max(scale).max(10),
        })
    }

    fn rescale(&self, target_scale: u32) -> BigInt {
        if self.scale == target_scale {
            self.mantissa.clone()
        } else if self.scale < target_scale {
            self.mantissa.clone() * BigInt::from_i64(10).pow(target_scale - self.scale)
        } else {
            self.mantissa.clone() / BigInt::from_i64(10).pow(self.scale - target_scale)
        }
    }

    pub fn with_prec(&self, prec: u32) -> Self {
        let mut out = self.clone();
        out.prec = prec.max(10);
        out
    }

    pub fn neg(&self) -> Self {
        Self {
            mantissa: -self.mantissa.clone(),
            scale: self.scale,
            prec: self.prec,
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            mantissa: self.mantissa.abs(),
            scale: self.scale,
            prec: self.prec,
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let scale = self.scale.max(rhs.scale);
        let prec = self.prec.max(rhs.prec);
        let a = self.rescale(scale);
        let b = rhs.rescale(scale);
        Self {
            mantissa: a + b,
            scale,
            prec,
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let prec = self.prec.max(rhs.prec);
        let raw_scale = self.scale + rhs.scale;
        let prod = self.mantissa.clone() * rhs.mantissa.clone();
        if raw_scale > prec + 8 {
            let drop = raw_scale - (prec + 8);
            let div = BigInt::from_i64(10).pow(drop);
            Self {
                mantissa: prod / div,
                scale: prec + 8,
                prec,
            }
        } else {
            Self {
                mantissa: prod,
                scale: raw_scale,
                prec,
            }
        }
    }

    pub fn div(&self, rhs: &Self) -> Option<Self> {
        if rhs.mantissa.is_zero() {
            return None;
        }
        let prec = self.prec.max(rhs.prec);
        let work_scale = prec + 8;
        // Align the quotient once. Rescaling the divisor first can turn it into zero.
        let shift = i64::from(work_scale) + i64::from(rhs.scale) - i64::from(self.scale);
        let factor = BigInt::from_i64(10).pow(shift.unsigned_abs().try_into().ok()?);
        let (num,den) = if shift >= 0 {
            (self.mantissa.clone()*factor, rhs.mantissa.clone())
        } else {
            (self.mantissa.clone(), rhs.mantissa.clone()*factor)
        };
        Some(Self {
            mantissa: num / den,
            scale: work_scale,
            prec,
        })
    }

    pub fn to_f64(&self) -> f64 {
        format!("{}e-{}", self.mantissa, self.scale).parse().unwrap_or(f64::NAN)
    }

    /// Round to nearest decimal, resolving ties away from zero.
    pub fn rounded(&self, digits: u32) -> Self {
        let mut m = self.rescale(digits);
        if self.scale > digits {
            let factor = BigInt::from_i64(10).pow(self.scale - digits);
            let rem = self.mantissa.clone() - m.clone() * factor.clone();
            if rem.abs() * BigInt::from_i64(2) >= factor {
                m = m + BigInt::from_i64(if rem.is_negative() { -1 } else { 1 });
            }
        }
        Self { mantissa: m, scale: digits, prec: digits.max(10) }
    }

    /// Format truncated to `digits` decimal places.
    pub fn to_decimal_string(&self, digits: u32) -> String {
        let m = self.rescale(digits);
        if m.is_zero() {
            return if digits == 0 {
                "0".into()
            } else {
                format!("0.{}", "0".repeat(digits as usize))
            };
        }
        let neg = m.is_negative();
        let abs_s = m.abs().to_string();
        let d = digits as usize;
        let body = if d == 0 {
            abs_s
        } else if abs_s.len() <= d {
            format!("0.{}{}", "0".repeat(d - abs_s.len()), abs_s)
        } else {
            let split = abs_s.len() - d;
            format!("{}.{}", &abs_s[..split], &abs_s[split..])
        };
        if neg { format!("-{body}") } else { body }
    }

    /// High-precision square root via Newton-Raphson.
    pub fn sqrt(&self) -> Option<Self> {
        if self.mantissa.is_negative() {
            return None;
        }
        if self.mantissa.is_zero() {
            return Some(Self::zero(self.prec));
        }
        let work_prec = self.prec + 12;
        let scaled = self.rescale(2 * work_prec);
        // Integer sqrt of scaled = floor(sqrt(x * 10^(2*work_prec))) = floor(sqrt(x) * 10^work_prec)
        if scaled.is_zero() { return Some(Self::zero(self.prec)); }
        // Start above the root regardless of input magnitude and descend monotonically.
        let digits = scaled.to_string().len() as u32;
        let mut x = BigInt::from_i64(10).pow(digits.div_ceil(2));
        let two = BigInt::from_i64(2);
        loop {
            let next = (x.clone() + scaled.clone() / x.clone()) / two.clone();
            if next >= x { break; }
            x = next;
        }
        Some(Self {
            mantissa: x,
            scale: work_prec,
            prec: self.prec,
        })
    }

    /// High-precision `π` to `prec` decimal digits via Machin's formula:
    /// `π = 16 * arctan(1/5) - 4 * arctan(1/239)`.
    pub fn pi(prec: u32) -> Self {
        let p = prec.max(10);
        let guard = p + 12;
        let t1 = arctan_recip_fixed(5, guard) * BigInt::from_i64(16);
        let t2 = arctan_recip_fixed(239, guard) * BigInt::from_i64(4);
        let raw = t1 - t2;
        let drop = BigInt::from_i64(10).pow(12);
        Self {
            mantissa: raw / drop,
            scale: p,
            prec: p,
        }
    }

    /// High-precision `exp(x)` using range reduction `x = k*ln(2) + r` and Taylor series.
    pub fn exp(&self) -> Self {
        let p = self.prec.max(10);
        let guard = p + 14;
        let one = Self::from_i64(1, guard);
        let mut x = self.with_prec(guard);
        // Halve x until |x| < 0.25 for rapid Taylor convergence
        let mut halvings = 0u32;
        let unit = BigInt::from_i64(10).pow(guard);
        while x.rescale(guard).abs() * BigInt::from_i64(4) > unit {
            x = x.div(&Self::from_i64(2, guard)).unwrap();
            halvings += 1;
        }
        let mut sum = one.clone();
        let mut term = one;
        for k in 1_i64.. {
            term = term.mul(&x).div(&Self::from_i64(k, guard)).unwrap();
            if term.rescale(guard).is_zero() {
                break;
            }
            sum = sum.add(&term);
        }
        for _ in 0..halvings {
            sum = sum.mul(&sum);
        }
        Self {
            mantissa: sum.rescale(p),
            scale: p,
            prec: p,
        }
    }

    /// High-precision `ln(x)` for `x > 0` via range reduction to `[0.5, 2]` and `atanh` series.
    pub fn ln(&self) -> Option<Self> {
        if !self.mantissa.is_positive() {
            return None;
        }
        let p = self.prec.max(10);
        let guard = p + 14;
        let mut x = self.with_prec(guard);
        let two = Self::from_i64(2, guard);
        let mut k2: i64 = 0;
        let three = BigInt::from_i64(3) * BigInt::from_i64(10).pow(guard);
        while x.rescale(guard) * BigInt::from_i64(2) > three {
            x = x.div(&two)?;
            k2 += 1;
        }
        while x.rescale(guard) * BigInt::from_i64(4) < three {
            if x.mantissa.is_zero() { return None; }
            x = x.mul(&two);
            k2 -= 1;
        }
        let ln_x = ln_near_one(&x, guard);
        let ln_2 = ln_near_one(&two, guard);
        let res = if k2 != 0 {
            ln_x.add(&ln_2.mul(&Self::from_i64(k2, guard)))
        } else {
            ln_x
        };
        Some(Self {
            mantissa: res.rescale(p),
            scale: p,
            prec: p,
        })
    }

    /// High-precision `sin(x)` via `2*pi` reduction and Taylor series.
    pub fn sin(&self) -> Self {
        let p = self.prec.max(10);
        let magnitude = (self.mantissa.abs().to_string().len() as u32).saturating_sub(self.scale);
        let guard = p + 14 + magnitude;
        let tau = Self::pi(guard).mul(&Self::from_i64(2, guard));
        let (_, remainder) = self.rescale(guard).div_rem(&tau.mantissa).unwrap();
        let x = Self { mantissa: remainder, scale: guard, prec: guard };
        let x2 = x.mul(&x);
        let mut term = x.clone();
        let mut sum = x;
        for n in 1_i64.. {
            let denom = Self::from_i64((2 * n) * (2 * n + 1), guard);
            term = term.mul(&x2).div(&denom).unwrap().neg();
            if term.rescale(guard).is_zero() {
                break;
            }
            sum = sum.add(&term);
        }
        Self {
            mantissa: sum.rescale(p),
            scale: p,
            prec: p,
        }
    }

    /// High-precision `cos(x)` via `sin(x + pi/2)`.
    pub fn cos(&self) -> Self {
        let p = self.prec.max(10);
        let guard = p + 14;
        let half_pi = Self::pi(guard).div(&Self::from_i64(2, guard)).unwrap();
        let shifted = self.with_prec(guard).add(&half_pi).sin();
        Self {
            mantissa: shifted.rescale(p),
            scale: p,
            prec: p,
        }
    }
}

impl fmt::Display for BigFloat {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_decimal_string(self.prec.min(self.scale)))
    }
}

fn arctan_recip_fixed(n: i64, scale_digits: u32) -> BigInt {
    let unit = BigInt::from_i64(10).pow(scale_digits);
    let n_bi = BigInt::from_i64(n);
    let n2 = BigInt::from_i64(n * n);
    let mut term = unit / n_bi;
    let mut sum = term.clone();
    let mut k = 3i64;
    let mut neg = true;
    while !term.is_zero() {
        term = term / n2.clone();
        let add_term = term.clone() / BigInt::from_i64(k);
        if add_term.is_zero() {
            break;
        }
        sum = if neg { sum - add_term } else { sum + add_term };
        neg = !neg;
        k += 2;
    }
    sum
}

fn ln_near_one(x: &BigFloat, guard: u32) -> BigFloat {
    let one = BigFloat::from_i64(1, guard);
    let y = x.sub(&one).div(&x.add(&one)).unwrap();
    let y2 = y.mul(&y);
    let mut term = y.clone();
    let mut sum = term.clone();
    for k in 1_i64.. {
        term = term.mul(&y2);
        let add_term = term.div(&BigFloat::from_i64(2 * k + 1, guard)).unwrap();
        if add_term.rescale(guard).is_zero() {
            break;
        }
        sum = sum.add(&add_term);
    }
    sum.mul(&BigFloat::from_i64(2, guard))
}
