//! Exact polynomial and rational-function algebra over `Rational` (`ℚ[x]` and `ℚ[x₁, …, xₙ]`).
//!
//! Provides canonical polynomial arithmetic, Euclidean division, polynomial GCD,
//! Rational Root Theorem, multivariate expansion (`expand`), and radical extraction.

use std::collections::{BTreeMap, BTreeSet};

use crate::cas::Expr;
use crate::rational::Rational;

fn int_to_expr(n: i128) -> Expr {
    const MAX_EXACT_F64_INT: i128 = 9_007_199_254_740_991; // 2^53 - 1
    if (-MAX_EXACT_F64_INT..=MAX_EXACT_F64_INT).contains(&n) {
        Expr::Num(n as f64)
    } else if n < 0 {
        Expr::Neg(Box::new(Expr::ExactInt((-n).to_string())))
    } else {
        Expr::ExactInt(n.to_string())
    }
}

/// Convert a `Rational` into an exact `Expr` (preserving fractions as `Div(Num(n), Num(d))` and large integers as `ExactInt`).
pub fn rational_to_expr(r: Rational) -> Expr {
    if r.den == 1 {
        if r.num < 0 {
            Expr::Neg(Box::new(int_to_expr(-r.num)))
        } else {
            int_to_expr(r.num)
        }
    } else if r.num < 0 {
        Expr::Neg(Box::new(Expr::Div(
            Box::new(int_to_expr(-r.num)),
            Box::new(int_to_expr(r.den)),
        )))
    } else {
        Expr::Div(
            Box::new(int_to_expr(r.num)),
            Box::new(int_to_expr(r.den)),
        )
    }
}

fn expr_to_rational(expr: &Expr) -> Option<Rational> {
    match expr {
        Expr::Num(v) => Rational::from_f64_exact(*v),
        Expr::ExactInt(s) => s.parse::<i128>().ok().map(Rational::from_int),
        Expr::Neg(a) => Some(-expr_to_rational(a)?),
        Expr::Div(a, b) => expr_to_rational(a)? / expr_to_rational(b)?,
        _ => None,
    }
}

// ============================================================================
// Univariate Polynomial over ℚ: UniPoly
// ============================================================================

/// Univariate polynomial `∑ c_i x^i` over `Rational` (`ℚ[x]`).
/// Invariant: trailing zero coefficients are stripped (`coeffs.last() != Some(&0)`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UniPoly {
    /// Coefficients `[c_0, c_1, ..., c_d]`.
    pub coeffs: Vec<Rational>,
}

impl UniPoly {
    /// Both quadratic roots, including multiplicity. Compute the discriminant
    /// exactly before conversion, and use Vieta's product for the smaller root.
    pub fn quadratic_roots(&self) -> Option<[crate::Complex; 2]> {
        use crate::{BigRational as Big, Complex};
        if self.degree() != 2 || self.coeffs[2].is_zero() {
            return None;
        }
        let [c, b, a] = [0, 1, 2].map(|i| Big::from_rational(self.coeffs[i]));
        let delta = b.clone() * b.clone()
            - Big::from_rational(Rational::from_int(4)) * a.clone() * c.clone();
        let (a, b, c) = (a.to_f64(), b.to_f64(), c.to_f64());
        let center = -0.5 * b / a;
        let d = delta.to_f64().abs().sqrt();
        match delta.signum() {
            -1 => {
                let im = 0.5 * d / a.abs();
                Some([Complex::new(center, -im), Complex::new(center, im)])
            }
            0 => Some([Complex::from_real(center); 2]),
            _ => {
                let q = -0.5 * (b + d.copysign(b));
                let (x, y) = (q / a, c / q);
                Some([Complex::from_real(x.min(y)), Complex::from_real(x.max(y))])
            }
        }
    }

    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn constant(c: Rational) -> Self {
        if c.is_zero() {
            Self::zero()
        } else {
            Self { coeffs: vec![c] }
        }
    }

    pub fn var() -> Self {
        Self {
            coeffs: vec![Rational::from_int(0), Rational::from_int(1)],
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<Rational>) -> Self {
        while coeffs.last().is_some_and(|c| c.is_zero()) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn degree(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn leading_coeff(&self) -> Rational {
        self.coeffs
            .last()
            .copied()
            .unwrap_or_else(|| Rational::from_int(0))
    }

    pub fn add(&self, rhs: &Self) -> Option<Self> {
        let len = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let a = self
                .coeffs
                .get(i)
                .copied()
                .unwrap_or_else(|| Rational::from_int(0));
            let b = rhs
                .coeffs
                .get(i)
                .copied()
                .unwrap_or_else(|| Rational::from_int(0));
            out.push((a + b)?);
        }
        Some(Self::from_coeffs(out))
    }

    pub fn sub(&self, rhs: &Self) -> Option<Self> {
        let len = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let a = self
                .coeffs
                .get(i)
                .copied()
                .unwrap_or_else(|| Rational::from_int(0));
            let b = rhs
                .coeffs
                .get(i)
                .copied()
                .unwrap_or_else(|| Rational::from_int(0));
            out.push((a - b)?);
        }
        Some(Self::from_coeffs(out))
    }

    pub fn scale(&self, k: Rational) -> Option<Self> {
        if k.is_zero() || self.is_zero() {
            return Some(Self::zero());
        }
        let mut out = Vec::with_capacity(self.coeffs.len());
        for &c in &self.coeffs {
            out.push((c * k)?);
        }
        Some(Self::from_coeffs(out))
    }

    pub fn mul(&self, rhs: &Self) -> Option<Self> {
        crate::limits::tick();
        if self.is_zero() || rhs.is_zero() {
            return Some(Self::zero());
        }
        let mut out = vec![Rational::from_int(0); self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let prod = (a * b)?;
                out[i + j] = (out[i + j] + prod)?;
            }
        }
        Some(Self::from_coeffs(out))
    }

    pub fn pow(&self, exp: u32) -> Option<Self> {
        let mut res = Self::constant(Rational::from_int(1));
        let mut base = self.clone();
        let mut e = exp;
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base)?;
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base)?;
            }
        }
        Some(res)
    }

    /// Monic normalization: divide all coefficients by the leading coefficient.
    pub fn monic(&self) -> Option<Self> {
        if self.is_zero() {
            return Some(Self::zero());
        }
        let lc = self.leading_coeff();
        let inv = (Rational::from_int(1) / lc)?;
        self.scale(inv)
    }

    /// Euclidean division `self = q * divisor + r` over `ℚ[x]`.
    pub fn div_rem(&self, divisor: &Self) -> Option<(Self, Self)> {
        if divisor.is_zero() {
            return None;
        }
        if self.is_zero() || self.degree() < divisor.degree() {
            return Some((Self::zero(), self.clone()));
        }
        let d_deg = divisor.degree();
        let d_lc = divisor.leading_coeff();
        let mut rem = self.coeffs.clone();
        let q_len = self.degree() - d_deg + 1;
        let mut q = vec![Rational::from_int(0); q_len];

        for i in (d_deg..self.coeffs.len()).rev() {
            let c = rem[i];
            if c.is_zero() {
                continue;
            }
            let factor = (c / d_lc)?;
            let shift = i - d_deg;
            q[shift] = factor;
            for j in 0..=d_deg {
                let sub_term = (factor * divisor.coeffs[j])?;
                rem[j + shift] = (rem[j + shift] - sub_term)?;
            }
        }
        Some((Self::from_coeffs(q), Self::from_coeffs(rem)))
    }

    /// Monic Greatest Common Divisor in `ℚ[x]` via Euclidean algorithm.
    pub fn gcd(&self, other: &Self) -> Option<Self> {
        if self.is_zero() {
            return other.monic();
        }
        if other.is_zero() {
            return self.monic();
        }
        let euclid = || {
            let mut a = self.monic()?;
            let mut b = other.monic()?;
            while !b.is_zero() {
                let (_, r) = a.div_rem(&b)?;
                a = b;
                b = r;
            }
            a.monic()
        };
        // Remainder coefficients grow quickly; repeat with big integers when they overflow.
        euclid().or_else(|| crate::algebra::gcd_exact(self, other))
    }

    pub fn derivative(&self) -> Option<Self> {
        if self.coeffs.len() <= 1 {
            return Some(Self::zero());
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push((c * Rational::from_int(i as i128))?);
        }
        Some(Self::from_coeffs(out))
    }

    pub fn eval_rational(&self, x: Rational) -> Option<Rational> {
        let mut acc = Rational::from_int(0);
        for &c in self.coeffs.iter().rev() {
            acc = ((acc * x)? + c)?;
        }
        Some(acc)
    }

    pub fn eval_f64(&self, x: f64) -> f64 {
        let mut acc = 0.0_f64;
        for &c in self.coeffs.iter().rev() {
            acc = acc * x + c.to_f64();
        }
        acc
    }

    /// Find all distinct rational roots of `self` via the Rational Root Theorem.
    pub fn rational_roots(&self) -> Vec<Rational> {
        if self.is_zero() {
            return Vec::new();
        }
        // Clear denominators to obtain integer coefficients
        let mut lcm_den: i128 = 1;
        for c in &self.coeffs {
            let g = gcd_i128(lcm_den, c.den);
            let Some(next) = (lcm_den / g).checked_mul(c.den) else {
                return Vec::new();
            };
            lcm_den = next;
        }
        let int_coeffs: Vec<i128> = match self
            .coeffs
            .iter()
            .map(|c| c.num.checked_mul(lcm_den / c.den))
            .collect()
        {
            Some(v) => v,
            None => return Vec::new(),
        };

        let mut roots = Vec::new();
        let mut first_nz = 0usize;
        while first_nz < int_coeffs.len() && int_coeffs[first_nz] == 0 {
            first_nz += 1;
        }
        if first_nz > 0 {
            roots.push(Rational::from_int(0));
        }
        if first_nz >= int_coeffs.len() - 1 {
            return roots;
        }

        let a0 = int_coeffs[first_nz].abs();
        let an = int_coeffs.last().unwrap().abs();
        if a0 > 10_000_000 || an > 10_000_000 {
            return roots;
        }
        let p_divs = positive_divisors(a0);
        let q_divs = positive_divisors(an);

        let mut seen = BTreeSet::new();
        for &p in &p_divs {
            for &q in &q_divs {
                if gcd_i128(p, q) != 1 {
                    continue;
                }
                for sign in [1_i128, -1_i128] {
                    if let Some(cand) = Rational::new(sign * p, q) {
                        let key = (cand.num, cand.den);
                        if seen.insert(key)
                            && let Some(val) = self.eval_rational(cand)
                                && val.is_zero() {
                                    roots.push(cand);
                                }
                    }
                }
            }
        }
        roots.sort_by(|a, b| a.to_f64().partial_cmp(&b.to_f64()).unwrap_or(std::cmp::Ordering::Equal));
        roots
    }

    /// Try converting an `Expr` into a `UniPoly` in `var`.
    pub fn from_expr(expr: &Expr, var: &str) -> Option<Self> {
        if let Some(r) = expr_to_rational(expr) {
            return Some(Self::constant(r));
        }
        match expr {
            Expr::Var(v) if v == var => Some(Self::var()),
            Expr::Neg(a) => Self::from_expr(a, var)?.scale(Rational::from_int(-1)),
            Expr::Add(a, b) => Self::from_expr(a, var)?.add(&Self::from_expr(b, var)?),
            Expr::Sub(a, b) => Self::from_expr(a, var)?.sub(&Self::from_expr(b, var)?),
            Expr::Mul(a, b) => Self::from_expr(a, var)?.mul(&Self::from_expr(b, var)?),
            Expr::Div(a, b) => {
                let den = expr_to_rational(b)?;
                if den.is_zero() {
                    return None;
                }
                let inv = (Rational::from_int(1) / den)?;
                Self::from_expr(a, var)?.scale(inv)
            }
            Expr::Pow(base, exp) => {
                let e = expr_to_rational(exp)?;
                if !e.is_integer() || e.num < 0 || e.num > 24 {
                    return None;
                }
                Self::from_expr(base, var)?.pow(e.num as u32)
            }
            _ => None,
        }
    }

    /// Convert back to a clean symbolic `Expr`.
    pub fn to_expr(&self, var: &str) -> Expr {
        if self.is_zero() {
            return Expr::Num(0.0);
        }
        let mut terms: Vec<(bool, Expr)> = Vec::new(); // (is_negative, abs_term)
        for (deg, &c) in self.coeffs.iter().enumerate().rev() {
            if c.is_zero() {
                continue;
            }
            let neg = c.num < 0;
            let abs_c = Rational {
                num: c.num.abs(),
                den: c.den,
            };
            let var_part = match deg {
                0 => None,
                1 => Some(Expr::Var(var.to_string())),
                d => Some(Expr::Pow(
                    Box::new(Expr::Var(var.to_string())),
                    Box::new(Expr::Num(d as f64)),
                )),
            };
            let abs_expr = match var_part {
                None => rational_to_expr(abs_c),
                Some(vp) => {
                    if abs_c.num == 1 && abs_c.den == 1 {
                        vp
                    } else if abs_c.den == 1 {
                        Expr::Mul(Box::new(Expr::Num(abs_c.num as f64)), Box::new(vp))
                    } else if abs_c.num == 1 {
                        Expr::Div(Box::new(vp), Box::new(Expr::Num(abs_c.den as f64)))
                    } else {
                        Expr::Mul(Box::new(rational_to_expr(abs_c)), Box::new(vp))
                    }
                }
            };
            terms.push((neg, abs_expr));
        }

        let mut iter = terms.into_iter();
        let (first_neg, first_expr) = iter.next().unwrap();
        let mut acc = if first_neg {
            Expr::Neg(Box::new(first_expr))
        } else {
            first_expr
        };
        for (neg, expr) in iter {
            if neg {
                acc = Expr::Sub(Box::new(acc), Box::new(expr));
            } else {
                acc = Expr::Add(Box::new(acc), Box::new(expr));
            }
        }
        acc
    }
}

// ============================================================================
// Sparse Multivariate Polynomial over ℚ: MultiPoly
// ============================================================================

/// Monomial represented as sorted `var -> exponent` map (exponents > 0).
pub type Monomial = BTreeMap<String, u32>;

/// Sparse multivariate polynomial over `Rational`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MultiPoly {
    pub terms: BTreeMap<Monomial, Rational>,
}

impl MultiPoly {
    pub fn zero() -> Self {
        Self {
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(c: Rational) -> Self {
        if c.is_zero() {
            Self::zero()
        } else {
            let mut terms = BTreeMap::new();
            terms.insert(BTreeMap::new(), c);
            Self { terms }
        }
    }

    pub fn var(name: &str) -> Self {
        let mut m = BTreeMap::new();
        m.insert(name.to_string(), 1);
        let mut terms = BTreeMap::new();
        terms.insert(m, Rational::from_int(1));
        Self { terms }
    }

    fn add_term(&mut self, mono: Monomial, coeff: Rational) -> Option<()> {
        if coeff.is_zero() {
            return Some(());
        }
        if let Some(existing) = self.terms.get(&mono).copied() {
            let sum = (existing + coeff)?;
            if sum.is_zero() {
                self.terms.remove(&mono);
            } else {
                self.terms.insert(mono, sum);
            }
        } else {
            self.terms.insert(mono, coeff);
        }
        Some(())
    }

    pub fn add(&self, rhs: &Self) -> Option<Self> {
        let mut out = self.clone();
        for (m, &c) in &rhs.terms {
            out.add_term(m.clone(), c)?;
        }
        Some(out)
    }

    pub fn sub(&self, rhs: &Self) -> Option<Self> {
        let mut out = self.clone();
        for (m, &c) in &rhs.terms {
            out.add_term(m.clone(), -c)?;
        }
        Some(out)
    }

    pub fn neg(&self) -> Self {
        let mut out = Self::zero();
        for (m, &c) in &self.terms {
            out.terms.insert(m.clone(), -c);
        }
        out
    }

    pub fn mul(&self, rhs: &Self) -> Option<Self> {
        crate::limits::tick();
        let mut out = Self::zero();
        // Fall back to a factored expression before a combinatorial expansion.
        if self.terms.len().checked_mul(rhs.terms.len())? > 100_000 {
            return None;
        }
        for (m1, &c1) in &self.terms {
            for (m2, &c2) in &rhs.terms {
                let mut m = m1.clone();
                for (v, &e) in m2 {
                    let degree = m.entry(v.clone()).or_insert(0);
                    *degree = degree.checked_add(e)?;
                }
                out.add_term(m, (c1 * c2)?)?;
            }
        }
        Some(out)
    }

    pub fn pow(&self, exp: u32) -> Option<Self> {
        let mut res = Self::constant(Rational::from_int(1));
        let mut base = self.clone();
        let mut e = exp;
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base)?;
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base)?;
            }
        }
        Some(res)
    }

    pub fn from_expr(expr: &Expr) -> Option<Self> {
        if let Some(r) = expr_to_rational(expr) {
            return Some(Self::constant(r));
        }
        match expr {
            Expr::Var(v) => Some(Self::var(v)),
            Expr::Neg(a) => Some(Self::from_expr(a)?.neg()),
            Expr::Add(a, b) => Self::from_expr(a)?.add(&Self::from_expr(b)?),
            Expr::Sub(a, b) => Self::from_expr(a)?.sub(&Self::from_expr(b)?),
            Expr::Mul(a, b) => Self::from_expr(a)?.mul(&Self::from_expr(b)?),
            Expr::Div(a, b) => {
                let den = expr_to_rational(b)?;
                if den.is_zero() {
                    return None;
                }
                let inv = (Rational::from_int(1) / den)?;
                Self::from_expr(a)?.mul(&Self::constant(inv))
            }
            Expr::Pow(base, exp) => {
                let e = expr_to_rational(exp)?;
                if !e.is_integer() || e.num < 0 || e.num > 16 {
                    return None;
                }
                Self::from_expr(base)?.pow(e.num as u32)
            }
            _ => None,
        }
    }

    pub fn to_expr(&self) -> Expr {
        if self.terms.is_empty() {
            return Expr::Num(0.0);
        }
        // Order by total degree descending, then lexicographically
        let mut ordered: Vec<(&Monomial, Rational)> =
            self.terms.iter().map(|(m, &c)| (m, c)).collect();
        ordered.sort_by(|(m1, _), (m2, _)| {
            let d1: u32 = m1.values().sum();
            let d2: u32 = m2.values().sum();
            d2.cmp(&d1).then_with(|| m1.cmp(m2))
        });

        let mut iter = ordered.into_iter().map(|(mono, c)| {
            let neg = c.num < 0;
            let abs_c = Rational {
                num: c.num.abs(),
                den: c.den,
            };
            let mono_expr = monomial_to_expr(mono);
            let term = match mono_expr {
                None => rational_to_expr(abs_c),
                Some(me) => {
                    if abs_c.num == 1 && abs_c.den == 1 {
                        me
                    } else if abs_c.den == 1 {
                        Expr::Mul(Box::new(int_to_expr(abs_c.num)), Box::new(me))
                    } else {
                        Expr::Mul(Box::new(rational_to_expr(abs_c)), Box::new(me))
                    }
                }
            };
            (neg, term)
        });

        let (first_neg, first_term) = iter.next().unwrap();
        let mut acc = if first_neg {
            Expr::Neg(Box::new(first_term))
        } else {
            first_term
        };
        for (neg, term) in iter {
            if neg {
                acc = Expr::Sub(Box::new(acc), Box::new(term));
            } else {
                acc = Expr::Add(Box::new(acc), Box::new(term));
            }
        }
        acc
    }
}

fn monomial_to_expr(mono: &Monomial) -> Option<Expr> {
    let mut factors: Vec<Expr> = Vec::new();
    for (v, &e) in mono {
        if e == 0 {
            continue;
        }
        if e == 1 {
            factors.push(Expr::Var(v.clone()));
        } else {
            factors.push(Expr::Pow(
                Box::new(Expr::Var(v.clone())),
                Box::new(Expr::Num(e as f64)),
            ));
        }
    }
    if factors.is_empty() {
        return None;
    }
    let mut iter = factors.into_iter();
    let first = iter.next().unwrap();
    Some(iter.fold(first, |acc, f| Expr::Mul(Box::new(acc), Box::new(f))))
}

// ============================================================================
// Public Algebraic Helpers: expand, rational cancellation, radical simplification
// ============================================================================

/// Expand products and positive integer powers in an expression and collect like terms.
pub fn expand(expr: &Expr) -> Expr {
    if let Some(mp) = MultiPoly::from_expr(expr) {
        return mp.to_expr();
    }
    match expr {
        Expr::Neg(a) => Expr::Neg(Box::new(expand(a))),
        Expr::Add(a, b) => {
            let ea = expand(a);
            let eb = expand(b);
            let sum = Expr::Add(Box::new(ea), Box::new(eb));
            MultiPoly::from_expr(&sum).map(|p| p.to_expr()).unwrap_or(sum)
        }
        Expr::Sub(a, b) => {
            let ea = expand(a);
            let eb = expand(b);
            if ea == eb {
                return crate::cas::simplify(&Expr::Sub(Box::new(ea), Box::new(eb)));
            }
            let diff = Expr::Sub(Box::new(ea), Box::new(eb));
            MultiPoly::from_expr(&diff).map(|p| p.to_expr()).unwrap_or(diff)
        }
        Expr::Mul(a, b) => {
            let ea = expand(a);
            let eb = expand(b);
            if matches!(&ea, Expr::Call(f, _) if f == "sqrt")
                && matches!(&eb, Expr::Call(f, _) if f == "sqrt")
            {
                return crate::cas::simplify(&Expr::Mul(Box::new(ea), Box::new(eb)));
            }
            distribute_mul(&ea, &eb)
        }
        Expr::Div(a, b) => Expr::Div(Box::new(expand(a)), Box::new(expand(b))),
        Expr::Pow(base, exp) => {
            let eb = expand(base);
            if let Some(r) = expr_to_rational(exp)
                && r.is_integer() && r.num >= 2 && r.num <= 8 {
                    let mut acc = eb.clone();
                    for _ in 1..r.num {
                        acc = distribute_mul(&acc, &eb);
                    }
                    return acc;
                }
            Expr::Pow(Box::new(eb), Box::new(expand(exp)))
        }
        Expr::Call(n, a) => Expr::Call(n.clone(), Box::new(expand(a))),
        other => other.clone(),
    }
}

fn distribute_mul(a: &Expr, b: &Expr) -> Expr {
    match (a, b) {
        (Expr::Add(a1, a2), _) => Expr::Add(
            Box::new(distribute_mul(a1, b)),
            Box::new(distribute_mul(a2, b)),
        ),
        (Expr::Sub(a1, a2), _) => Expr::Sub(
            Box::new(distribute_mul(a1, b)),
            Box::new(distribute_mul(a2, b)),
        ),
        (_, Expr::Add(b1, b2)) => Expr::Add(
            Box::new(distribute_mul(a, b1)),
            Box::new(distribute_mul(a, b2)),
        ),
        (_, Expr::Sub(b1, b2)) => Expr::Sub(
            Box::new(distribute_mul(a, b1)),
            Box::new(distribute_mul(a, b2)),
        ),
        _ => {
            let prod = Expr::Mul(Box::new(a.clone()), Box::new(b.clone()));
            MultiPoly::from_expr(&prod).map(|p| p.to_expr()).unwrap_or(prod)
        }
    }
}

/// Cancel common polynomial factors between `num` and `den` when both are univariate in the same variable.
pub fn simplify_rational_fraction(num: &Expr, den: &Expr) -> Option<Expr> {
    let mut vars = BTreeSet::new();
    collect_poly_vars(num, &mut vars);
    collect_poly_vars(den, &mut vars);
    if vars.len() != 1 {
        return None;
    }
    let var = vars.into_iter().next().unwrap();
    let p_num = UniPoly::from_expr(num, &var)?;
    let p_den = UniPoly::from_expr(den, &var)?;
    if p_den.is_zero() {
        return None;
    }
    let g = p_num.gcd(&p_den)?;
    if g.degree() == 0 {
        return None;
    }
    let (q_num, r1) = p_num.div_rem(&g)?;
    let (q_den, r2) = p_den.div_rem(&g)?;
    if !r1.is_zero() || !r2.is_zero() {
        return None;
    }
    if q_den.degree() == 0 {
        let c = q_den.leading_coeff();
        let inv = (Rational::from_int(1) / c)?;
        return Some(q_num.scale(inv)?.to_expr(&var));
    }
    Some(Expr::Div(
        Box::new(q_num.to_expr(&var)),
        Box::new(q_den.to_expr(&var)),
    ))
}

fn collect_poly_vars(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Var(v) => {
            out.insert(v.clone());
        }
        Expr::Neg(a) => collect_poly_vars(a, out),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) => {
            collect_poly_vars(a, out);
            collect_poly_vars(b, out);
        }
        _ => {}
    }
}

/// Factor out the largest square `k^2` from a positive integer `n`: `sqrt(n) = k * sqrt(rem)`.
pub fn simplify_radical_int(n: i128) -> Option<(i128, i128)> {
    if n <= 0 || n > 1_000_000_000 {
        return None;
    }
    let mut k = 1_i128;
    let mut rem = n;
    let mut d = 2_i128;
    while d * d <= rem {
        while rem % (d * d) == 0 {
            k *= d;
            rem /= d * d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if k > 1 || rem == 1 {
        Some((k, rem))
    } else {
        None
    }
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.max(1)
}

fn positive_divisors(n: i128) -> Vec<i128> {
    let n = n.abs();
    if n == 0 {
        return vec![1];
    }
    let mut small = Vec::new();
    let mut large = Vec::new();
    let mut d = 1_i128;
    while d * d <= n {
        if n % d == 0 {
            small.push(d);
            if d * d != n {
                large.push(n / d);
            }
        }
        d += 1;
    }
    large.reverse();
    small.extend(large);
    small
}

impl UniPoly {
    /// Extended Euclidean algorithm in `ℚ[x]`: returns `(g, s, t)` with `g` monic (if non-zero)
    /// such that `s * self + t * other == g`.
    pub fn extended_gcd(&self, other: &Self) -> Option<(Self, Self, Self)> {
        let mut r0 = self.clone();
        let mut r1 = other.clone();
        let mut s0 = Self::constant(Rational::from_int(1));
        let mut s1 = Self::zero();
        let mut t0 = Self::zero();
        let mut t1 = Self::constant(Rational::from_int(1));

        while !r1.is_zero() {
            let (q, r) = r0.div_rem(&r1)?;
            let next_s = s0.sub(&q.mul(&s1)?)?;
            let next_t = t0.sub(&q.mul(&t1)?)?;
            r0 = r1;
            r1 = r;
            s0 = s1;
            s1 = next_s;
            t0 = t1;
            t1 = next_t;
        }
        if r0.is_zero() {
            return Some((r0, s0, t0));
        }
        let inv = (Rational::from_int(1) / r0.leading_coeff())?;
        Some((r0.scale(inv)?, s0.scale(inv)?, t0.scale(inv)?))
    }
}

/// Factor a univariate polynomial over `ℚ` into `(leading_coeff, vec![(monic_factor, multiplicity)])`.
pub fn factor_unipoly(p: &UniPoly) -> Option<(Rational, Vec<(UniPoly, u32)>)> {
    if p.is_zero() {
        return Some((Rational::from_int(0), Vec::new()));
    }
    let lc = p.leading_coeff();
    let mut rem = p.monic()?;
    if rem.degree() == 0 {
        return Some((lc, Vec::new()));
    }
    // Complete factorization over ℚ (monic factors).
    if let Some(full) = crate::algebra::factor_poly(&rem) {
        let factors: Option<Vec<(UniPoly, u32)>> = full.factors.iter().map(|(f, m)| Some((f.monic()?, *m))).collect();
        if let Some(factors) = factors {
            return Some((lc, factors));
        }
    }

    let mut factors: Vec<(UniPoly, u32)> = Vec::new();
    // Extract all rational roots with multiplicity
    loop {
        let roots = rem.rational_roots();
        if roots.is_empty() {
            break;
        }
        let r = roots[0];
        let lin = UniPoly::from_coeffs(vec![-r, Rational::from_int(1)]);
        let mut mult = 0u32;
        while let Some((q, r_rem)) = rem.div_rem(&lin) {
            if r_rem.is_zero() {
                rem = q;
                mult += 1;
            } else {
                break;
            }
        }
        if mult > 0 {
            factors.push((lin, mult));
        } else {
            break;
        }
        if rem.degree() == 0 {
            break;
        }
    }

    // If remaining polynomial is a difference of squares in x^2 (degree 4: x^4 - a^2)
    if rem.degree() == 4
        && rem.coeffs[1].is_zero()
        && rem.coeffs[2].is_zero()
        && rem.coeffs[3].is_zero()
    {
        let c0 = rem.coeffs[0];
        if c0.num < 0 {
            let pos = Rational::new(-c0.num, c0.den)?;
            if let (Some((k_n, r_n)), Some((k_d, r_d))) =
                (simplify_radical_int(pos.num), simplify_radical_int(pos.den))
                && r_n == 1 && r_d == 1 {
                    let a = Rational::new(k_n, k_d)?;
                    let f1 = UniPoly::from_coeffs(vec![-a, Rational::from_int(0), Rational::from_int(1)]);
                    let f2 = UniPoly::from_coeffs(vec![a, Rational::from_int(0), Rational::from_int(1)]);
                    factors.push((f1, 1));
                    factors.push((f2, 1));
                    return Some((lc, factors));
                }
        }
    }

    if rem.degree() > 0 {
        factors.push((rem, 1));
    }
    Some((lc, factors))
}

/// Factor a univariate polynomial `Expr` over `ℚ` (returns original `expr` if not factorable).
pub fn factor_expr(expr: &Expr) -> Expr {
    let mut vars = BTreeSet::new();
    collect_poly_vars(expr, &mut vars);
    if vars.len() != 1 {
        return expr.clone();
    }
    let var = vars.into_iter().next().unwrap();
    let Some(p) = UniPoly::from_expr(expr, &var) else {
        return expr.clone();
    };
    let Some((lc, factors)) = factor_unipoly(&p) else {
        return expr.clone();
    };
    if factors.is_empty() {
        return rational_to_expr(lc);
    }

    let mut prod: Option<Expr> = None;
    let one = Rational::from_int(1);
    if lc != one {
        prod = Some(rational_to_expr(lc));
    }
    for (fac, mult) in factors {
        let base = fac.to_expr(&var);
        let term = if mult == 1 {
            base
        } else {
            Expr::Pow(Box::new(base), Box::new(Expr::Num(mult as f64)))
        };
        prod = Some(match prod {
            None => term,
            Some(acc) => Expr::Mul(Box::new(acc), Box::new(term)),
        });
    }
    prod.unwrap_or_else(|| expr.clone())
}

/// Compute partial fraction decomposition of a rational function `num / den` in `var` over `ℚ`.
pub fn partial_fractions(expr: &Expr, var: &str) -> Option<Expr> {
    let Expr::Div(num_expr, den_expr) = expr else {
        return None;
    };
    let num = UniPoly::from_expr(num_expr, var)?;
    let den = UniPoly::from_expr(den_expr, var)?;
    if den.is_zero() || den.degree() == 0 {
        return None;
    }

    let (quot, rem) = num.div_rem(&den)?;
    let mut terms: Vec<Expr> = Vec::new();
    if !quot.is_zero() {
        terms.push(quot.to_expr(var));
    }
    if rem.is_zero() {
        return Some(sum_exprs(terms));
    }

    let (lc, factors) = factor_unipoly(&den)?;
    let lc_inv = (Rational::from_int(1) / lc)?;
    let rem_norm = rem.scale(lc_inv)?;

    // Build full power factors q_i = factor_i ^ mult_i
    let mut powers: Vec<(UniPoly, u32, UniPoly)> = Vec::with_capacity(factors.len());
    for (f, m) in &factors {
        powers.push((f.clone(), *m, f.pow(*m)?));
    }

    // Split rem_norm / prod(q_i) into sum_i (n_i / q_i) using Bezout
    let mut split_numerators: Vec<(UniPoly, u32, UniPoly)> = Vec::new();
    let mut cur_num = rem_norm;
    let mut cur_den = powers.iter().try_fold(
        UniPoly::constant(Rational::from_int(1)),
        |acc, (_, _, q)| acc.mul(q),
    )?;

    for idx in 0..powers.len() {
        let (ref base_f, mult, ref q_i) = powers[idx];
        if idx + 1 == powers.len() {
            split_numerators.push((base_f.clone(), mult, cur_num.clone()));
            break;
        }
        let (other_den, r_check) = cur_den.div_rem(q_i)?;
        if !r_check.is_zero() {
            return None;
        }
        // s * q_i + t * other_den = 1
        let (g, s, t) = q_i.extended_gcd(&other_den)?;
        if g.degree() != 0 {
            return None;
        }
        let g_inv = (Rational::from_int(1) / g.leading_coeff())?;
        let s = s.scale(g_inv)?;
        let t = t.scale(g_inv)?;

        // cur_num / (q_i * other_den) = (cur_num * t) / q_i + (cur_num * s) / other_den
        let (_, n_i) = cur_num.mul(&t)?.div_rem(q_i)?;
        let (_, next_num) = cur_num.mul(&s)?.div_rem(&other_den)?;
        split_numerators.push((base_f.clone(), mult, n_i));
        cur_num = next_num;
        cur_den = other_den;
    }

    // Expand each (n_i / base_f^mult) into sum_{k=1..=mult} r_k / base_f^k
    for (base_f, mult, mut n_i) in split_numerators {
        let mut stack: Vec<(u32, UniPoly)> = Vec::new();
        for k in (1..=mult).rev() {
            if n_i.is_zero() {
                break;
            }
            let (q, r) = n_i.div_rem(&base_f)?;
            if !r.is_zero() {
                stack.push((k, r));
            }
            n_i = q;
        }
        stack.reverse();
        for (k, r) in stack {
            let denom = if k == 1 {
                base_f.to_expr(var)
            } else {
                Expr::Pow(Box::new(base_f.to_expr(var)), Box::new(Expr::Num(k as f64)))
            };
            terms.push(Expr::Div(Box::new(r.to_expr(var)), Box::new(denom)));
        }
    }

    Some(sum_exprs(terms))
}

fn sum_exprs(terms: Vec<Expr>) -> Expr {
    let mut it = terms.into_iter();
    let Some(first) = it.next() else {
        return Expr::Num(0.0);
    };
    it.fold(first, |acc, t| Expr::Add(Box::new(acc), Box::new(t)))
}
