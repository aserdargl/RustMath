use std::collections::HashMap;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

use serde::{Deserialize, Serialize};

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

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.max(1)
}

/// Evaluate a CAS `Expr` with **exact rational arithmetic** (no floating-point rounding).
/// Returns `None` if the expression contains irrational functions (`sin`, `π`, non-perfect-square `sqrt`, etc.).
pub fn eval_exact_rational(expr: &Expr, vars: &HashMap<String, Rational>) -> Option<Rational> {
    match expr {
        Expr::Num(v) => Rational::from_f64_exact(*v),
        Expr::ExactInt(digits) => digits.parse::<i128>().ok().map(Rational::from_int),
        Expr::Var(name) => vars.get(name).copied(),
        Expr::Neg(inner) => Some(-eval_exact_rational(inner, vars)?),
        Expr::Add(a, b) => eval_exact_rational(a, vars)? + eval_exact_rational(b, vars)?,
        Expr::Sub(a, b) => eval_exact_rational(a, vars)? - eval_exact_rational(b, vars)?,
        Expr::Mul(a, b) => eval_exact_rational(a, vars)? * eval_exact_rational(b, vars)?,
        Expr::Div(a, b) => eval_exact_rational(a, vars)? / eval_exact_rational(b, vars)?,
        Expr::Pow(base, exp) => {
            let b = eval_exact_rational(base, vars)?;
            let e = eval_exact_rational(exp, vars)?;
            if e.is_integer() && e.num.unsigned_abs() <= 64 {
                b.pow_i32(e.num as i32)
            } else {
                None
            }
        }
        Expr::Call(name, arg) if name == "abs" => {
            let r = eval_exact_rational(arg, vars)?;
            Some(Rational {
                num: r.num.checked_abs()?,
                den: r.den,
            })
        }
        Expr::Call(name, arg) if name == "sqrt" => {
            let r = eval_exact_rational(arg, vars)?;
            if r.num < 0 {
                return None;
            }
            let sn = integer_sqrt(r.num as u128)?;
            let sd = integer_sqrt(r.den as u128)?;
            Rational::new(sn as i128, sd as i128)
        }
        _ => None,
    }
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
