//! Recursive fractions. Numerator and monic denominator are coprime; constants
//! and fractions independent of the last generator are always demoted.
use super::*;
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};

thread_local! {
    static FUEL:Cell<usize> = const {Cell::new(0)};
    // Capture nonzero pivots used by gcd, resultant and linear elimination
    // for reporting exceptional specializations of generic certificates.
    static CONSTANTS:Cell<usize> = const {Cell::new(0)};
    static PIVOTS:RefCell<Vec<F>> = const {RefCell::new(Vec::new())};
}
pub(super) fn track(n: usize) {
    CONSTANTS.set(n);
}
pub(super) fn pivots() -> Vec<F> {
    CONSTANTS.set(0);
    PIVOTS.take()
}
pub(super) fn reset() {
    FUEL.set(600_000);
    pivots();
}
pub(super) fn charge(n: usize) -> Result<()> {
    FUEL.set(FUEL.get().checked_sub(n).ok_or(LIMIT)?);
    Ok(())
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum F {
    C(Rc<(Q, Q)>),
    Rat(usize, Rc<(P, P)>),
}
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub(super) struct P(pub Vec<F>);

pub(super) fn q(n: i64) -> Q {
    Q::from_int(BigInt::from_i64(n))
}
pub(super) fn int(n: i64) -> F {
    F::real(q(n))
}
pub(super) fn small(n: &Q) -> Result<i32> {
    if !n.is_integer() {
        return Err("Tam sayı üs gerekli".into());
    }
    let v = n.num.to_i128().ok_or(LIMIT)?;
    if v.unsigned_abs() > 128 {
        return Err(LIMIT.into());
    }
    Ok(v as i32)
}

// A failed small-square test only declines a rendering shortcut.
pub(super) fn rational_sqrt(v: &F) -> Option<F> {
    let v = v.as_q()?;
    let n = v.num.to_u128()?;
    let d = v.den.to_u128()?;
    let (x, y) = (n.isqrt(), d.isqrt());
    if x * x != n || y * y != d {
        return None;
    }
    Some(F::real(Q::new(BigInt::from_u128(x), BigInt::from_u128(y))?))
}

impl F {
    pub fn real(a: Q) -> Self {
        Self::C(Rc::new((a, q(0))))
    }
    pub fn i() -> Self {
        Self::C(Rc::new((q(0), q(1))))
    }
    fn constant(a: Q, b: Q) -> Result<Self> {
        for x in [&a, &b] {
            let size = x.num.decimal_digits() + x.den.decimal_digits();
            if size > 1024 {
                return Err(LIMIT.into());
            }
            charge(size / 16)?;
        }
        Ok(Self::C(Rc::new((a, b))))
    }
    pub fn as_q(&self) -> Option<&Q> {
        match self {
            Self::C(c) if c.1.is_zero() => Some(&c.0),
            _ => None,
        }
    }
    pub fn is_zero(&self) -> bool {
        matches!(self,Self::C(c) if c.0.is_zero() && c.1.is_zero())
    }
    pub fn is_one(&self) -> bool {
        matches!(self,Self::C(c) if c.0==q(1) && c.1.is_zero())
    }
    pub fn level(&self) -> usize {
        match self {
            Self::C(_) => 0,
            Self::Rat(l, _) => *l,
        }
    }
    pub fn parts(&self, l: usize) -> (P, P) {
        debug_assert!(l >= self.level());
        match self {
            Self::Rat(k, p) if *k == l => p.as_ref().clone(),
            _ => (P::from(self.clone()), P::one()),
        }
    }
    pub fn t(l: usize) -> Self {
        Self::Rat(l, Rc::new((P::t(), P::one())))
    }
    pub fn poly(l: usize, a: P) -> Self {
        if a.deg() < 1 {
            a.at(0)
        } else {
            Self::Rat(l, Rc::new((a, P::one())))
        }
    }
    pub fn frac(l: usize, mut a: P, mut b: P) -> Result<Self> {
        if b.zero() {
            return Err("Sıfır payda".into());
        }
        if a.zero() {
            return Ok(int(0));
        }
        if b == P::one() {
            return Ok(Self::poly(l, a));
        }
        if b.deg() > 0 && a.deg() > 0 {
            let d = a.gcd(&b)?;
            a = a.exact(&d)?;
            b = b.exact(&d)?;
        }
        let scale = b.lc().inv()?;
        a = a.scale(&scale)?;
        if b.deg() == 0 {
            return Ok(Self::poly(l, a));
        }
        Ok(Self::Rat(l, Rc::new((a, b.scale(&scale)?))))
    }
    pub fn neg(&self) -> Self {
        match self {
            Self::C(c) => Self::C(Rc::new((-c.0.clone(), -c.1.clone()))),
            Self::Rat(l, p) => Self::Rat(*l, Rc::new((p.0.neg(), p.1.clone()))),
        }
    }
    pub fn add(&self, b: &Self) -> Result<Self> {
        charge(1)?;
        if self.is_zero() {
            return Ok(b.clone());
        }
        if b.is_zero() {
            return Ok(self.clone());
        }
        if let (Self::C(x), Self::C(y)) = (self, b) {
            return Self::constant(x.0.clone() + y.0.clone(), x.1.clone() + y.1.clone());
        }
        let l = self.level().max(b.level());
        let (u, v) = self.parts(l);
        let (w, z) = b.parts(l);
        if v == z {
            return Self::frac(l, u.add(&w)?, v);
        }
        Self::frac(l, u.mul(&z)?.add(&v.mul(&w)?)?, v.mul(&z)?)
    }
    pub fn sub(&self, b: &Self) -> Result<Self> {
        if self == b {
            Ok(int(0))
        } else {
            self.add(&b.neg())
        }
    }
    pub fn mul(&self, b: &Self) -> Result<Self> {
        charge(1)?;
        if self.is_zero() || b.is_one() {
            return Ok(self.clone());
        }
        if b.is_zero() || self.is_one() {
            return Ok(b.clone());
        }
        if let (Self::C(x), Self::C(y)) = (self, b) {
            if x.1.is_zero() && y.1.is_zero() {
                return Self::constant(x.0.clone() * y.0.clone(), q(0));
            }
            return Self::constant(
                x.0.clone() * y.0.clone() - x.1.clone() * y.1.clone(),
                x.0.clone() * y.1.clone() + x.1.clone() * y.0.clone(),
            );
        }
        let l = self.level().max(b.level());
        let (u, v) = self.parts(l);
        let (w, z) = b.parts(l);
        Self::frac(l, u.mul(&w)?, v.mul(&z)?)
    }
    pub fn inv(&self) -> Result<Self> {
        if self.is_zero() {
            return Err("Sıfıra bölme".into());
        }
        if self.is_one() {
            return Ok(self.clone());
        }
        match self {
            Self::C(x) => {
                let d = x.0.clone() * x.0.clone() + x.1.clone() * x.1.clone();
                Self::constant(
                    (x.0.clone() / d.clone()).ok_or(LIMIT)?,
                    (-x.1.clone() / d).ok_or(LIMIT)?,
                )
            }
            Self::Rat(l, p) => {
                if *l <= CONSTANTS.get() {
                    PIVOTS.with_borrow_mut(|v| -> Result<()> {
                        if !v.contains(self) {
                            if v.len() >= 128 {
                                return Err(LIMIT.into());
                            }
                            v.push(self.clone());
                        }
                        Ok(())
                    })?;
                }
                Self::frac(*l, p.1.clone(), p.0.clone())
            }
        }
    }
    pub fn div(&self, b: &Self) -> Result<Self> {
        self.mul(&b.inv()?)
    }
    pub fn pow(&self, n: i32) -> Result<Self> {
        if n.unsigned_abs() > 128 {
            return Err(LIMIT.into());
        }
        if n < 0 {
            return self.inv()?.pow(-n);
        }
        if n == 0 {
            return Ok(int(1));
        }
        if n == 1 {
            return Ok(self.clone());
        }
        let a = self.pow(n / 2)?;
        let b = a.mul(&a)?;
        if n % 2 == 0 { Ok(b) } else { b.mul(self) }
    }
}

impl From<F> for P {
    fn from(x: F) -> P {
        if x.is_zero() {
            P::default()
        } else {
            P(vec![x])
        }
    }
}
impl P {
    pub fn new(mut a: Vec<F>) -> Self {
        while a.last().is_some_and(F::is_zero) {
            a.pop();
        }
        Self(a)
    }
    pub fn t() -> Self {
        Self(vec![int(0), int(1)])
    }
    pub fn one() -> Self {
        Self::from(int(1))
    }
    pub fn zero(&self) -> bool {
        self.0.is_empty()
    }
    pub fn at(&self, i: usize) -> F {
        self.0.get(i).cloned().unwrap_or_else(|| int(0))
    }
    pub fn lc(&self) -> F {
        self.0.last().cloned().unwrap_or_else(|| int(0))
    }
    pub fn deg(&self) -> i32 {
        self.0.len() as i32 - 1
    }
    pub fn ord(&self) -> usize {
        self.0.iter().take_while(|a| a.is_zero()).count()
    }
    pub fn shift(&self, n: usize) -> Result<P> {
        if self.zero() {
            return Ok(self.clone());
        }
        if n + self.0.len() > 161 {
            return Err(LIMIT.into());
        }
        let mut a = vec![int(0); n];
        a.extend(self.0.clone());
        Ok(P(a))
    }
    pub fn neg(&self) -> P {
        P(self.0.iter().map(F::neg).collect())
    }
    pub fn add(&self, b: &P) -> Result<P> {
        let mut a = self.0.clone();
        a.resize(a.len().max(b.0.len()), int(0));
        for (x, y) in a.iter_mut().zip(&b.0) {
            *x = x.add(y)?;
        }
        Ok(P::new(a))
    }
    pub fn sub(&self, b: &P) -> Result<P> {
        self.add(&b.neg())
    }
    pub fn scale(&self, c: &F) -> Result<P> {
        if c.is_one() {
            return Ok(self.clone());
        }
        if c.is_zero() {
            return Ok(P::default());
        }
        Ok(P(self.0.iter().map(|a| a.mul(c)).collect::<Result<_>>()?))
    }
    pub fn mul(&self, b: &P) -> Result<P> {
        if self.zero() || b.zero() {
            return Ok(P::default());
        }
        if self.deg() + b.deg() > 160 {
            return Err(LIMIT.into());
        }
        if self.deg() == 0 {
            return b.scale(&self.lc());
        }
        if b.deg() == 0 {
            return self.scale(&b.lc());
        }
        let mut a = vec![int(0); self.0.len() + b.0.len() - 1];
        for (i, x) in self.0.iter().enumerate() {
            if x.is_zero() {
                continue;
            }
            for (j, y) in b.0.iter().enumerate() {
                if !y.is_zero() {
                    a[i + j] = a[i + j].add(&x.mul(y)?)?;
                }
            }
        }
        Ok(P(a))
    }
    pub fn qr(&self, b: &P) -> Result<(P, P)> {
        if b.zero() {
            return Err("Polinom paydası sıfır".into());
        }
        if b.deg() == 0 {
            return Ok((self.scale(&b.lc().inv()?)?, P::default()));
        }
        let mut r = self.clone();
        let mut a = vec![int(0); (1 + self.deg() - b.deg()).max(0) as usize];
        let inv = b.lc().inv()?;
        while r.deg() >= b.deg() {
            let k = (r.deg() - b.deg()) as usize;
            let t = r.lc().mul(&inv)?;
            r = r.sub(&b.scale(&t)?.shift(k)?)?;
            a[k] = t;
        }
        Ok((P(a), r))
    }
    pub fn rem(&self, b: &P) -> Result<P> {
        Ok(self.qr(b)?.1)
    }
    pub fn exact(&self, b: &P) -> Result<P> {
        let (a, r) = self.qr(b)?;
        if !r.zero() {
            return Err("Tam polinom bölmesi sağlanmadı".into());
        }
        Ok(a)
    }
    pub fn monic(&self) -> Result<P> {
        self.scale(&self.lc().inv()?)
    }
    pub fn gcd(&self, b: &P) -> Result<P> {
        let (mut a, mut b) = (self.clone(), b.clone());
        while !b.zero() {
            if b.deg() == 0 {
                return Ok(P::one());
            }
            (a, b) = (b.clone(), a.rem(&b)?);
        }
        a.monic()
    }
    pub fn lcm(&self, b: &P) -> Result<P> {
        self.exact(&self.gcd(b)?)?.mul(b)
    }
    pub fn inv_mod(&self, m: &P) -> Result<P> {
        let (mut a, mut b) = (m.clone(), self.rem(m)?);
        let (mut u, mut v) = (P::default(), P::one());
        while !b.zero() {
            let (s, r) = a.qr(&b)?;
            (a, b) = (b, r);
            (u, v) = (v.clone(), u.sub(&s.mul(&v)?)?);
        }
        if a.deg() != 0 {
            return Err("Modüler ters bulunamadı".into());
        }
        u.scale(&a.lc().inv()?)
    }
    pub fn partial(&self) -> Result<P> {
        Ok(P(self
            .0
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, x)| x.mul(&int(i as i64)))
            .collect::<Result<_>>()?))
    }
    pub fn radical(&self) -> Result<P> {
        self.exact(&self.gcd(&self.partial()?)?)
    }
    pub fn eval(&self, x: &F) -> Result<F> {
        self.0
            .iter()
            .rev()
            .try_fold(int(0), |a, c| a.mul(x)?.add(c))
    }
}
