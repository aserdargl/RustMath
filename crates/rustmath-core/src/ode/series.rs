//! Power-series solutions.
//!
//! * [`frobenius`]: `P(x) y'' + Q(x) y' + R(x) y = 0` with polynomial (or rational)
//!   coefficients, at an ordinary or regular singular point. Coefficients are exact rationals;
//!   the logarithmic second solution is included when the indicial roots differ by an integer.
//! * [`taylor`]: Taylor polynomial of an initial value problem, linear or not.

use std::collections::HashMap;

use super::special::linear_coeffs;
use super::{canonicalize_derivs, max_deriv_order, nice_f64_to_expr as num, normalize_residual};
use crate::cas::{Expr, canonical_deriv_var, differentiate, eval, expr_to_latex, simplify};
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::Rational;

/// Truncated series solution(s) around `point`.
#[derive(Debug, Clone)]
pub struct SeriesSolution {
    /// One polynomial for an initial value problem, two basis functions otherwise.
    pub basis: Vec<Expr>,
    pub point: f64,
    /// First omitted power of `x - point` relative to the leading one.
    pub order: usize,
    pub method: String,
    latex: String,
}

impl SeriesSolution {
    pub fn to_latex(&self) -> &str {
        &self.latex
    }
}

type R = Rational;

fn int(n: i64) -> R {
    R::from_int(n as i128)
}
fn add(a: R, b: R) -> Option<R> {
    a + b
}
fn mul(a: R, b: R) -> Option<R> {
    a * b
}
fn neg(a: R) -> R {
    -a
}
fn quot(a: R, b: R) -> Option<R> {
    if b.is_zero() { None } else { a / b }
}

/// Coefficients of `p(x0 + s)` in powers of `s`.
fn shifted(p: &UniPoly, x0: R) -> Option<Vec<R>> {
    let mut c = p.coeffs.clone();
    for i in 0..c.len() {
        for j in (i..c.len() - 1).rev() {
            c[j] = add(c[j], mul(x0, c[j + 1])?)?;
        }
    }
    Some(c)
}

/// The three coefficients as polynomials after clearing denominators.
fn polynomial_coeffs(c: &[Expr], x: &str) -> Option<Vec<UniPoly>> {
    let mut parts = Vec::new();
    for e in c {
        let (n, d) = match UniPoly::from_expr(e, x) {
            Some(p) => (p, UniPoly::constant(int(1))),
            None => match crate::algebra::together(e)? {
                Expr::Div(n, d) => (UniPoly::from_expr(&n, x)?, UniPoly::from_expr(&d, x)?),
                other => (UniPoly::from_expr(&other, x)?, UniPoly::constant(int(1))),
            },
        };
        parts.push((n, d));
    }
    let mut common = UniPoly::constant(int(1));
    for (_, d) in &parts {
        let g = common.gcd(d)?;
        common = common.mul(&d.div_rem(&g)?.0)?;
    }
    parts.iter().map(|(n, d)| n.mul(&common.div_rem(d)?.0)).collect()
}

struct Operator {
    /// `s² p(s)`, `s q(s)`, `r(s)` as coefficient lists after division by the lowest power.
    p: Vec<R>,
    q: Vec<R>,
    r: Vec<R>,
}

impl Operator {
    fn at(c: &[R], k: usize) -> R {
        c.get(k).copied().unwrap_or(int(0))
    }
    /// `ρ(ρ−1) p_k + ρ q_k + r_k`
    fn symbol(&self, rho: R, k: usize) -> Option<R> {
        let quad = mul(rho, add(rho, int(-1))?)?;
        add(add(mul(quad, Self::at(&self.p, k))?, mul(rho, Self::at(&self.q, k))?)?, Self::at(&self.r, k))
    }
    /// Coefficients `b_0..b_{n-1}` of `s^ρ Σ b_k s^k` with `L = −source`; `start` fixes `b_0`.
    /// `resonance` is the index whose equation is solved by the logarithm instead.
    fn recurrence(&self, rho: R, start: R, n: usize, skip: usize, source: &[R]) -> Option<Vec<R>> {
        let mut b = vec![start];
        for m in 1..n {
            let mut rhs = Self::at(source, m);
            for (j, bj) in b.iter().enumerate() {
                rhs = add(rhs, mul(*bj, self.symbol(add(rho, int(j as i64))?, m - j)?)?)?;
            }
            b.push(if m == skip { int(0) } else { neg(quot(rhs, self.symbol(add(rho, int(m as i64))?, 0)?)?) });
        }
        Some(b)
    }
}

fn series_expr(b: &[R], rho: R, s: &Expr) -> Expr {
    let mut sum: Option<Expr> = None;
    for (k, c) in b.iter().enumerate().filter(|(_, c)| !c.is_zero()) {
        let Some(exponent) = add(rho, int(k as i64)) else { break };
        let power = if exponent.is_zero() {
            None
        } else if exponent == int(1) {
            Some(s.clone())
        } else {
            Some(Expr::Pow(Box::new(s.clone()), Box::new(rational_to_expr(exponent))))
        };
        let size = if c.num < 0 { -*c } else { *c };
        let term = match power {
            None => rational_to_expr(size),
            Some(p) if size == int(1) => p,
            Some(p) if size.num == 1 => Expr::Div(Box::new(p), Box::new(Expr::Num(size.den as f64))),
            Some(p) => Expr::Mul(Box::new(rational_to_expr(size)), Box::new(p)),
        };
        sum = Some(match (sum, c.num < 0) {
            (None, false) => term,
            (None, true) => Expr::Neg(Box::new(term)),
            (Some(a), false) => Expr::Add(Box::new(a), Box::new(term)),
            (Some(a), true) => Expr::Sub(Box::new(a), Box::new(term)),
        });
    }
    sum.unwrap_or(Expr::Num(0.0))
}

/// Series basis with `terms` coefficients each, around the rational point `x0`.
pub fn frobenius(equation: &Expr, func: &str, x: &str, x0: f64, terms: usize) -> Result<SeriesSolution, String> {
    crate::calculus::big_stack(move || {
        let residual = canonicalize_derivs(&normalize_residual(&crate::calculus::products(equation, &[x]), func), func);
        if max_deriv_order(&residual, func) != 2 {
            return Err("Seri çözümü ikinci mertebeden doğrusal homojen denklemler içindir".into());
        }
        let coeffs = linear_coeffs(&residual, func, x).ok_or("Denklem doğrusal ve homojen değil")?;
        let polys = polynomial_coeffs(&coeffs, x).ok_or("Katsayılar polinom veya rasyonel fonksiyon olmalı")?;
        let point = super::approx_rational(x0, 1000, 1e-12).ok_or("Açılım noktası rasyonel olmalı")?;
        let overflow = "Seri katsayıları taştı; daha az terim isteyin";
        let c: Vec<Vec<R>> = polys.iter().map(|p| shifted(p, point)).collect::<Option<_>>().ok_or(overflow)?;
        let low = |c: &[R]| c.iter().position(|v| !v.is_zero());
        let k = low(&c[2]).ok_or("İkinci türev katsayısı sıfır")?;
        // Multiply by s² / s^k: p = P/s^k, q = s Q/s^k, r = s² R/s^k must be polynomials.
        let shift = |c: &[R], up: usize| -> Option<Vec<R>> {
            let need = k.saturating_sub(up);
            if low(c).is_some_and(|l| l < need) {
                return None;
            }
            let mut v = vec![int(0); up.saturating_sub(k)];
            v.extend(c.iter().skip(need));
            Some(v)
        };
        let irregular = "Nokta düzensiz tekil; Frobenius serisi yok";
        let op = Operator {
            p: shift(&c[2], 0).ok_or(irregular)?,
            q: shift(&c[1], 1).ok_or(irregular)?,
            r: shift(&c[0], 2).ok_or(irregular)?,
        };
        let n = terms.clamp(2, 30);
        // indicial: p0 ρ² + (q0 − p0) ρ + r0
        let (p0, q0, r0) = (op.p[0], Operator::at(&op.q, 0), Operator::at(&op.r, 0));
        let indicial = UniPoly::from_coeffs(vec![r0, add(q0, -p0).ok_or(overflow)?, p0]);
        let mut roots = indicial.rational_roots();
        roots.sort();
        let (r1, r2) = match roots.as_slice() {
            [a, b] => (*b, *a),
            [a] => (*a, *a),
            _ => return Err("İndis denkleminin kökleri rasyonel değil; seri katsayıları kesin yazılamıyor".into()),
        };
        let s = if x0 == 0.0 {
            Expr::Var(x.into())
        } else {
            simplify(&Expr::Sub(Box::new(Expr::Var(x.into())), Box::new(num(x0))))
        };
        let ordinary = k == 0;
        let first = op.recurrence(r1, int(1), n, usize::MAX, &[]).ok_or(overflow)?;
        let y1 = series_expr(&first, r1, &s);
        let gap = add(r1, -r2).ok_or(overflow)?;
        let y2 = if gap.den != 1 {
            series_expr(&op.recurrence(r2, int(1), n, usize::MAX, &[]).ok_or(overflow)?, r2, &s)
        } else {
            // L[y₁ ln s] = Σ g_m s^{r1+m}
            let gap = gap.num as usize;
            let g: Vec<R> = (0..n)
                .map(|m| {
                    let mut v = int(0);
                    for (j, a) in first.iter().enumerate().take(m + 1) {
                        let rho = add(r1, int(j as i64))?;
                        let w = add(mul(add(mul(int(2), rho)?, int(-1))?, Operator::at(&op.p, m - j))?, Operator::at(&op.q, m - j))?;
                        v = add(v, mul(*a, w)?)?;
                    }
                    Some(v)
                })
                .collect::<Option<_>>()
                .ok_or(overflow)?;
            let solve = || -> Option<(R, Vec<R>)> {
                let c = if gap == 0 {
                    int(1)
                } else {
                    let b = op.recurrence(r2, int(1), gap, usize::MAX, &[])?;
                    let mut rhs = int(0);
                    for (j, bj) in b.iter().enumerate() {
                        rhs = add(rhs, mul(*bj, op.symbol(add(r2, int(j as i64))?, gap - j)?)?)?;
                    }
                    neg(quot(rhs, g[0])?)
                };
                let mut source = vec![int(0); gap];
                for v in &g {
                    source.push(mul(c, *v)?);
                }
                let start = int((gap > 0) as i64);
                // for gap = 0 the m = 0 equation holds because g₀ = 0
                op.recurrence(r2, start, n, if gap == 0 { usize::MAX } else { gap }, &source).map(|b| (c, b))
            };
            let (c, b) = solve().ok_or(overflow)?;
            let tail = series_expr(&b, r2, &s);
            if c.is_zero() {
                tail
            } else {
                let log = Expr::Mul(Box::new(y1.clone()), Box::new(Expr::Call("ln".into(), Box::new(s.clone()))));
                let log = if c == int(1) { log } else { Expr::Mul(Box::new(rational_to_expr(c)), Box::new(log)) };
                Expr::Add(Box::new(log), Box::new(tail))
            }
        };
        let latex = format!(
            "{func} = C_{{1}}\\left({}\\right) + C_{{2}}\\left({}\\right) + O\\left({}^{{{}}}\\right)",
            expr_to_latex(&y1),
            expr_to_latex(&y2),
            if x0 == 0.0 { x.to_string() } else { format!("\\left({}\\right)", expr_to_latex(&s)) },
            expr_to_latex(&rational_to_expr(add(r2, int(n as i64)).ok_or(overflow)?))
        );
        Ok(SeriesSolution {
            basis: if ordinary { vec![y2, y1] } else { vec![y1, y2] },
            point: x0,
            order: n,
            method: if ordinary { "Kuvvet serisi (adi nokta)" } else { "Frobenius yöntemi (düzenli tekil nokta)" }.into(),
            latex,
        })
    })
}

/// Taylor polynomial of degree `degree` of the solution with `y(x0), y'(x0), …` given.
pub fn taylor(
    equation: &Expr,
    func: &str,
    x: &str,
    ics: &[(f64, usize, f64)],
    degree: usize,
) -> Result<SeriesSolution, String> {
    crate::calculus::big_stack(move || {
        let residual = canonicalize_derivs(&normalize_residual(&crate::calculus::products(equation, &[x]), func), func);
        let m = max_deriv_order(&residual, func);
        let name = |k: usize| canonical_deriv_var(func, k);
        let mut start = vec![None; m];
        let x0 = ics.first().ok_or("Taylor çözümü için başlangıç koşulları gerekli")?.0;
        for &(at, k, v) in ics {
            if at != x0 || k >= m {
                return Err("Başlangıç koşulları aynı noktada ve denklemin mertebesinden düşük olmalı".into());
            }
            start[k] = Some(v);
        }
        let start: Vec<f64> = start.into_iter().collect::<Option<_>>().ok_or(format!("{m} başlangıç koşulu gerekli"))?;
        // R = A y^{(m)} + B
        let top = name(m);
        let a = simplify(&differentiate(&residual, &top)?);
        let mut free = std::collections::BTreeSet::new();
        crate::cas::collect_vars(&a, &mut free);
        if free.contains(&top) {
            return Err("Denklem en yüksek türeve göre doğrusal olmalı".into());
        }
        let b = crate::calculus::substitute(&residual, &top, &Expr::Num(0.0));
        let g = simplify(&Expr::Neg(Box::new(Expr::Div(Box::new(b), Box::new(a)))));
        let mut env: HashMap<String, f64> = start.iter().enumerate().map(|(k, v)| (name(k), *v)).collect();
        env.insert(x.to_string(), x0);
        let degree = degree.clamp(m, 12);
        let mut values = start.clone();
        let mut current = g.clone();
        for k in m..=degree {
            let v = eval(&current, &env).ok().filter(|v| v.is_finite()).ok_or("Çözüm bu noktada analitik değil (en yüksek türevin katsayısı sıfır)")?;
            values.push(v);
            if k == degree {
                break;
            }
            // total derivative along solutions
            let mut next = differentiate(&current, x)?;
            for j in 0..m {
                let slope = if j + 1 == m { g.clone() } else { Expr::Var(name(j + 1)) };
                let part = Expr::Mul(Box::new(differentiate(&current, &name(j))?), Box::new(slope));
                next = Expr::Add(Box::new(next), Box::new(part));
            }
            current = simplify(&next);
        }
        let s = if x0 == 0.0 { Expr::Var(x.into()) } else { simplify(&Expr::Sub(Box::new(Expr::Var(x.into())), Box::new(num(x0)))) };
        let mut factorial = 1.0;
        let mut sum: Option<Expr> = None;
        for (k, v) in values.iter().enumerate() {
            factorial *= k.max(1) as f64;
            let c = v / factorial;
            if c.abs() < 1e-14 {
                continue;
            }
            let power = match k {
                0 => None,
                1 => Some(s.clone()),
                _ => Some(Expr::Pow(Box::new(s.clone()), Box::new(Expr::Num(k as f64)))),
            };
            let term = match power {
                None => num(c),
                Some(p) => simplify(&Expr::Mul(Box::new(num(c)), Box::new(p))),
            };
            sum = Some(match sum {
                None => term,
                Some(a) => Expr::Add(Box::new(a), Box::new(term)),
            });
        }
        let y = simplify(&sum.unwrap_or(Expr::Num(0.0)));
        let base = if x0 == 0.0 { x.to_string() } else { format!("\\left({}\\right)", expr_to_latex(&s)) };
        Ok(SeriesSolution {
            latex: format!("{func} = {} + O\\left({base}^{{{}}}\\right)", expr_to_latex(&y), degree + 1),
            basis: vec![y],
            point: x0,
            order: degree + 1,
            method: "Taylor serisi (başlangıç değer problemi)".into(),
        })
    })
}
