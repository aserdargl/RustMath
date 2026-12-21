use std::cmp::Ordering;
use std::collections::HashMap;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

use serde::{Deserialize, Serialize};

use crate::bigint::BigInt;
use crate::cas::Expr;

/// Exact checked fixed-width signed rational number `num / den` (`den > 0`, `gcd(|num|, den) = 1`).
/// Eliminates IEEE-754 floating-point rounding artifacts (e.g. `1/3 + 1/6 == 1/2` exactly).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Rational {
    pub num: i128,
    pub den: i128,
}

impl Rational {
    pub fn new(num: i128, den: i128) -> Option<Self> {
        if den == 0 {
            return None;
        }
        let (n, d) = if den < 0 { (num.checked_neg()?, den.checked_neg()?) } else { (num, den) };
        let g = gcd_u128(n.unsigned_abs(), d.unsigned_abs()) as i128;
        Some(Self {
            num: n / g,
            den: d / g,
        })
    }

    pub fn from_int(n: i128) -> Self {
        Self { num: n, den: 1 }
    }

    /// Interpret the shortest round-tripping decimal of a literal, without
    /// epsilon snapping. Computed approximations should stay in Number::Approx.
    pub fn from_f64_exact(v: f64) -> Option<Self> {
        if !v.is_finite() { return None; }
        if v.fract() == 0.0 && v.abs() <= 9_007_199_254_740_991.0 {
            return Some(Self::from_int(v as i128));
        }
        Self::from_decimal(&v.to_string())
    }

    /// Parse decimal/scientific source digits before any binary rounding.
    pub fn from_decimal(text: &str) -> Option<Self> {
        let (mantissa, exponent) = match text.split_once(['e','E']) {
            Some((m,e)) => (m,e.parse::<i32>().ok()?),
            None => (text,0),
        };
        let (whole, frac) = mantissa.split_once('.').unwrap_or((mantissa,""));
        if !frac.bytes().all(|b| b.is_ascii_digit()) { return None; }
        let frac = frac.trim_end_matches('0');
        let n = format!("{whole}{frac}").parse::<i128>().ok()?;
        if n == 0 { return Some(Self::from_int(0)); }
        let shift = exponent.checked_sub(i32::try_from(frac.len()).ok()?)?;
        let scale = 10i128.checked_pow(shift.unsigned_abs())?;
        if shift < 0 { Self::new(n,scale) } else { Self::new(n.checked_mul(scale)?,1) }
    }

    pub fn is_zero(&self) -> bool {
        self.num == 0
    }

    pub fn is_integer(&self) -> bool {
        self.den == 1
    }

    pub fn to_f64(&self) -> f64 {
        self.num as f64 / self.den as f64
    }

    pub fn abs(self) -> Option<Self> {
        Some(Self {
            num: self.num.checked_abs()?,
            den: self.den,
        })
    }

    pub fn signum(self) -> i128 {
        self.num.signum()
    }

    /// Greatest integer `<= self`.
    pub fn floor(self) -> i128 {
        self.num.div_euclid(self.den)
    }

    /// Least integer `>= self`.
    pub fn ceil(self) -> Option<i128> {
        let f = self.floor();
        if self.num.rem_euclid(self.den) == 0 {
            Some(f)
        } else {
            f.checked_add(1)
        }
    }

    /// Nearest integer using **round-half-away-from-zero** (`0.5 -> 1`, `-0.5 -> -1`,
    /// `2.5 -> 3`, `-2.5 -> -3`), matching Rust's `f64::round` and `BigFloat::rounded`.
    pub fn round_half_away(self) -> Option<i128> {
        let abs_num = self.num.checked_abs()?;
        let q = abs_num / self.den;
        let rem = abs_num % self.den;
        let rounded = if rem >= self.den - rem {
            q.checked_add(1)?
        } else {
            q
        };
        if self.num < 0 {
            rounded.checked_neg()
        } else {
            Some(rounded)
        }
    }

    pub fn pow_i32(self, exp: i32) -> Option<Self> {
        if exp == 0 {
            return Some(Self::from_int(1));
        }
        let (base_n, base_d, e) = if exp < 0 {
            if self.num == 0 {
                return None;
            }
            (self.den, self.num, exp.unsigned_abs())
        } else {
            (self.num, self.den, exp as u32)
        };
        let n = base_n.checked_pow(e)?;
        let d = base_d.checked_pow(e)?;
        Self::new(n, d)
    }

    pub fn to_latex(&self) -> String {
        if self.den == 1 {
            self.num.to_string()
        } else if self.num < 0 {
            format!("-\\frac{{{}}}{{{}}}", self.num.unsigned_abs(), self.den)
        } else {
            format!("\\frac{{{}}}{{{}}}", self.num, self.den)
        }
    }
}

impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.den == 1 {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

impl Neg for Rational {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            num: -self.num,
            den: self.den,
        }
    }
}

impl Add for Rational {
    type Output = Option<Self>;
    fn add(self, rhs: Self) -> Option<Self> {
        let g = gcd_u128(self.den.unsigned_abs(), rhs.den.unsigned_abs()) as i128;
        let n = self
            .num
            .checked_mul(rhs.den / g)?
            .checked_add(rhs.num.checked_mul(self.den / g)?)?;
        let d = (self.den / g).checked_mul(rhs.den)?;
        Self::new(n, d)
    }
}

impl Sub for Rational {
    type Output = Option<Self>;
    fn sub(self, rhs: Self) -> Option<Self> {
        let g = gcd_u128(self.den.unsigned_abs(), rhs.den.unsigned_abs()) as i128;
        let n = self.num.checked_mul(rhs.den / g)?
            .checked_sub(rhs.num.checked_mul(self.den / g)?)?;
        Self::new(n, (self.den / g).checked_mul(rhs.den)?)
    }
}

impl Mul for Rational {
    type Output = Option<Self>;
    fn mul(self, rhs: Self) -> Option<Self> {
        let g1 = gcd_u128(self.num.unsigned_abs(), rhs.den.unsigned_abs()) as i128;
        let g2 = gcd_u128(rhs.num.unsigned_abs(), self.den.unsigned_abs()) as i128;
        let n = (self.num / g1).checked_mul(rhs.num / g2)?;
        let d = (self.den / g2).checked_mul(rhs.den / g1)?;
        Self::new(n, d)
    }
}

impl Div for Rational {
    type Output = Option<Self>;
    fn div(self, rhs: Self) -> Option<Self> {
        if rhs.num == 0 {
            return None;
        }
        self * Rational::new(rhs.den, rhs.num)?
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        if let (Some(lhs), Some(rhs)) = (
            self.num.checked_mul(other.den),
            other.num.checked_mul(self.den),
        ) {
            lhs.cmp(&rhs)
        } else {
            let lhs = BigInt::from_i128(self.num) * BigInt::from_i128(other.den);
            let rhs = BigInt::from_i128(other.num) * BigInt::from_i128(self.den);
            lhs.cmp(&rhs)
        }
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.max(1)
}

/// Evaluate a CAS `Expr` with **exact rational arithmetic** (no floating-point rounding).
///
/// Supports arithmetic, integer powers (including negative exponents), `Factorial`,
/// `double_factorial`, `subfactorial`, `Sum`, `Prod` (finite integer bounds), `binomial`, `nPr`,
/// `gcd`, `lcm`, `floor`, `ceil`, `round` (half-away-from-zero: `±0.5 -> ±1`), `mod`/`%`,
/// `div`/`//`, `abs`, `sign`, `min`, `max`, exact `sqrt`/`cbrt`, and integer number theory.
/// Returns `None` if the expression is irrational, exceeds `i128` bounds, or is outside domain.
pub fn eval_exact_rational(expr: &Expr, vars: &HashMap<String, Rational>) -> Option<Rational> {
    match expr {
        Expr::Num(v) => Rational::from_f64_exact(*v),
        Expr::ExactInt(digits) => digits.parse::<i128>().ok().map(Rational::from_int),
        Expr::Var(name) => vars.get(name).copied(),
        Expr::Neg(inner) => Some(-eval_exact_rational(inner, vars)?),
        Expr::Abs(inner) => eval_exact_rational(inner, vars)?.abs(),
        Expr::Add(a, b) => eval_exact_rational(a, vars)? + eval_exact_rational(b, vars)?,
        Expr::Sub(a, b) => eval_exact_rational(a, vars)? - eval_exact_rational(b, vars)?,
        Expr::Mul(a, b) => eval_exact_rational(a, vars)? * eval_exact_rational(b, vars)?,
        Expr::Div(a, b) => eval_exact_rational(a, vars)? / eval_exact_rational(b, vars)?,
        Expr::Factorial(inner) => {
            let r = eval_exact_rational(inner, vars)?;
            if !r.is_integer() || r.num < 0 || r.num > 34 {
                return None;
            }
            let mut acc: i128 = 1;
            for k in 2..=r.num {
                acc = acc.checked_mul(k)?;
            }
            Some(Rational::from_int(acc))
        }
        Expr::Pow(base, exp) => {
            let b = eval_exact_rational(base, vars)?;
            let e = eval_exact_rational(exp, vars)?;
            if e.is_integer() && e.num.unsigned_abs() <= 1024 {
                b.pow_i32(e.num as i32)
            } else {
                None
            }
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        } => {
            let sv = eval_exact_rational(start, vars)?;
            let ev = eval_exact_rational(end, vars)?;
            if !sv.is_integer() || !ev.is_integer() {
                return None;
            }
            if sv.num > ev.num {
                return Some(Rational::from_int(0));
            }
            if ev.num.checked_sub(sv.num)? > 10_000 {
                return None;
            }
            let mut local = vars.clone();
            let mut acc = Rational::from_int(0);
            for k in sv.num..=ev.num {
                local.insert(var.clone(), Rational::from_int(k));
                acc = (acc + eval_exact_rational(body, &local)?)?;
            }
            Some(acc)
        }
        Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            let sv = eval_exact_rational(start, vars)?;
            let ev = eval_exact_rational(end, vars)?;
            if !sv.is_integer() || !ev.is_integer() {
                return None;
            }
            if sv.num > ev.num {
                return Some(Rational::from_int(1));
            }
            if ev.num.checked_sub(sv.num)? > 10_000 {
                return None;
            }
            let mut local = vars.clone();
            let mut acc = Rational::from_int(1);
            for k in sv.num..=ev.num {
                local.insert(var.clone(), Rational::from_int(k));
                acc = (acc * eval_exact_rational(body, &local)?)?;
            }
            Some(acc)
        }
        Expr::Call(name, arg) => match name.as_str() {
            "abs" => eval_exact_rational(arg, vars)?.abs(),
            "sign" | "sgn" => Some(Rational::from_int(eval_exact_rational(arg, vars)?.signum())),
            "floor" => Some(Rational::from_int(eval_exact_rational(arg, vars)?.floor())),
            "ceil" => eval_exact_rational(arg, vars)?.ceil().map(Rational::from_int),
            "round" => eval_exact_rational(arg, vars)?
                .round_half_away()
                .map(Rational::from_int),
            "min" | "max" => eval_exact_rational(arg, vars),
            "gcd" | "lcm" => {
                let r = eval_exact_rational(arg, vars)?;
                if !r.is_integer() {
                    return None;
                }
                r.abs()
            }
            "sqrt" => {
                let r = eval_exact_rational(arg, vars)?;
                if r.num < 0 {
                    return None;
                }
                let sn = integer_sqrt(r.num as u128)?;
                let sd = integer_sqrt(r.den as u128)?;
                Rational::new(sn as i128, sd as i128)
            }
            "cbrt" => {
                let r = eval_exact_rational(arg, vars)?;
                let cn = integer_cbrt(r.num.unsigned_abs())?;
                let cd = integer_cbrt(r.den as u128)?;
                let signed_cn = if r.num < 0 { -(cn as i128) } else { cn as i128 };
                Rational::new(signed_cn, cd as i128)
            }
            "double_factorial" | "factorial2" => {
                let r = eval_exact_rational(arg, vars)?;
                if !r.is_integer() || r.num < 0 || r.num > 64 {
                    return None;
                }
                let mut acc: i128 = 1;
                let mut k = r.num;
                while k > 1 {
                    acc = acc.checked_mul(k)?;
                    k -= 2;
                }
                Some(Rational::from_int(acc))
            }
            "subfactorial" | "derangements" => {
                let r = eval_exact_rational(arg, vars)?;
                if !r.is_integer() || r.num < 0 || r.num > 34 {
                    return None;
                }
                if r.num == 0 {
                    return Some(Rational::from_int(1));
                }
                if r.num == 1 {
                    return Some(Rational::from_int(0));
                }
                let mut prev2: i128 = 1;
                let mut prev1: i128 = 0;
                for k in 2..=r.num {
                    let cur = (k - 1).checked_mul(prev1.checked_add(prev2)?)?;
                    prev2 = prev1;
                    prev1 = cur;
                }
                Some(Rational::from_int(prev1))
            }
            "is_prime" | "isprime" => {
                let r = eval_exact_rational(arg, vars)?;
                if !r.is_integer() {
                    return None;
                }
                let p = if r.num >= 2
                    && crate::number_theory::is_prime_big(&BigInt::from_i128(r.num))
                {
                    1
                } else {
                    0
                };
                Some(Rational::from_int(p))
            }
            "next_prime" | "nextprime" => {
                let r = eval_exact_rational(arg, vars)?;
                let np = crate::number_theory::next_prime_big(&BigInt::from_i128(r.floor()));
                np.to_i128().map(Rational::from_int)
            }
            "euler_totient" | "totient" | "phi" => {
                let r = eval_exact_rational(arg, vars)?;
                if !r.is_integer() || r.num <= 0 {
                    return None;
                }
                let phi = crate::number_theory::euler_totient_big(&BigInt::from_i128(r.num)).ok()?;
                phi.to_i128().map(Rational::from_int)
            }
            _ => None,
        },
        Expr::CallMulti(name, args) => match (name.as_str(), args.as_slice()) {
            ("pow", [a, b]) => {
                let bv = eval_exact_rational(a, vars)?;
                let ev = eval_exact_rational(b, vars)?;
                if ev.is_integer() && ev.num.unsigned_abs() <= 1024 {
                    bv.pow_i32(ev.num as i32)
                } else {
                    None
                }
            }
            ("div" | "floordiv", [a, b]) => {
                let av = eval_exact_rational(a, vars)?;
                let bv = eval_exact_rational(b, vars)?;
                if bv.is_zero() {
                    return None;
                }
                let q = (av / bv)?;
                Some(Rational::from_int(q.floor()))
            }
            ("mod" | "bmod", [a, b]) => {
                let av = eval_exact_rational(a, vars)?;
                let bv = eval_exact_rational(b, vars)?;
                if bv.is_zero() {
                    return None;
                }
                let q = (av / bv)?;
                let fl = Rational::from_int(q.floor());
                av - (fl * bv)?
            }
            ("binomial" | "nCr" | "ncr" | "choose" | "binom", [n, k]) => {
                let nv = eval_exact_rational(n, vars)?;
                let kv = eval_exact_rational(k, vars)?;
                if !nv.is_integer() || !kv.is_integer() || nv.num < 0 || kv.num < 0 {
                    return None;
                }
                if kv.num > nv.num {
                    return Some(Rational::from_int(0));
                }
                let ni = nv.num as u128;
                let ki = (kv.num as u128).min(ni - kv.num as u128);
                let mut res: u128 = 1;
                for i in 1..=ki {
                    let g = gcd_u128(res, i);
                    let r_div = res / g;
                    let i_div = i / g;
                    let factor = (ni - ki + i) / i_div;
                    res = r_div.checked_mul(factor)?;
                }
                i128::try_from(res).ok().map(Rational::from_int)
            }
            ("nPr" | "npr" | "permutations" | "perm", [n, k]) => {
                let nv = eval_exact_rational(n, vars)?;
                let kv = eval_exact_rational(k, vars)?;
                if !nv.is_integer() || !kv.is_integer() || nv.num < 0 || kv.num < 0 {
                    return None;
                }
                if kv.num > nv.num {
                    return Some(Rational::from_int(0));
                }
                let mut res: i128 = 1;
                for i in 0..kv.num {
                    res = res.checked_mul(nv.num - i)?;
                }
                Some(Rational::from_int(res))
            }
            ("gcd", list) if !list.is_empty() => {
                let mut acc: u128 = 0;
                for a in list {
                    let v = eval_exact_rational(a, vars)?;
                    if !v.is_integer() {
                        return None;
                    }
                    acc = crate::number_theory::gcd(acc, v.num.unsigned_abs());
                }
                i128::try_from(acc).ok().map(Rational::from_int)
            }
            ("lcm", list) if !list.is_empty() => {
                let first = eval_exact_rational(&list[0], vars)?;
                if !first.is_integer() {
                    return None;
                }
                let mut acc = first.num.unsigned_abs();
                for a in &list[1..] {
                    let v = eval_exact_rational(a, vars)?;
                    if !v.is_integer() {
                        return None;
                    }
                    acc = crate::number_theory::lcm(acc, v.num.unsigned_abs())?;
                }
                i128::try_from(acc).ok().map(Rational::from_int)
            }
            ("min", list) if !list.is_empty() => {
                let mut best = eval_exact_rational(&list[0], vars)?;
                for a in &list[1..] {
                    let v = eval_exact_rational(a, vars)?;
                    if v < best {
                        best = v;
                    }
                }
                Some(best)
            }
            ("max", list) if !list.is_empty() => {
                let mut best = eval_exact_rational(&list[0], vars)?;
                for a in &list[1..] {
                    let v = eval_exact_rational(a, vars)?;
                    if v > best {
                        best = v;
                    }
                }
                Some(best)
            }
            ("mod_pow" | "powmod", [a, e, m]) => {
                let av = eval_exact_rational(a, vars)?;
                let ev = eval_exact_rational(e, vars)?;
                let mv = eval_exact_rational(m, vars)?;
                if !av.is_integer() || !ev.is_integer() || !mv.is_integer() || mv.num <= 0 {
                    return None;
                }
                let res = crate::number_theory::mod_pow_big(
                    &BigInt::from_i128(av.num),
                    &BigInt::from_i128(ev.num),
                    &BigInt::from_i128(mv.num),
                )
                .ok()?;
                res.to_i128().map(Rational::from_int)
            }
            ("mod_inverse" | "modinv", [a, m]) => {
                let av = eval_exact_rational(a, vars)?;
                let mv = eval_exact_rational(m, vars)?;
                if !av.is_integer() || !mv.is_integer() || mv.num <= 0 {
                    return None;
                }
                let res = crate::number_theory::mod_inverse_big(
                    &BigInt::from_i128(av.num),
                    &BigInt::from_i128(mv.num),
                )
                .ok()?;
                res.to_i128().map(Rational::from_int)
            }
            _ => None,
        },
        _ => None,
    }
}

fn integer_cbrt(n: u128) -> Option<u128> {
    if n == 0 {
        return Some(0);
    }
    let mut x = (n as f64).cbrt().round().max(1.0) as u128;
    for _ in 0..16 {
        let x2 = x.saturating_mul(x);
        if x2 == 0 {
            break;
        }
        let next = (2 * x + n / x2) / 3;
        if next >= x {
            break;
        }
        x = next;
    }
    (x.saturating_sub(2)..=x.saturating_add(2)).find(|&cand| {
        cand.checked_mul(cand)
            .and_then(|sq| sq.checked_mul(cand))
            == Some(n)
    })
}

fn integer_sqrt(n: u128) -> Option<u128> {
    if n == 0 {
        return Some(0);
    }
    let mut x = (n as f64).sqrt() as u128;
    // Newton refinement
    for _ in 0..8 {
        if x == 0 {
            break;
        }
        let next = (x + n / x) / 2;
        if next >= x {
            break;
        }
        x = next;
    }
    (x.saturating_sub(1)..=x.saturating_add(1))
        .find(|&cand| cand.checked_mul(cand) == Some(n))
}
