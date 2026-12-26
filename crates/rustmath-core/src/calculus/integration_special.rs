//! Integrals whose antiderivatives need the dilogarithm family (`Li₂`, `Cl₂`, `Ti₂`) or
//! elliptic integrals. Every candidate is checked by differentiation before it is returned.

use super::contains_var_calc;
use super::integration::verify_antiderivative;
use super::integration_table::{as_linear_f64, nice_num as n};
use crate::cas::{Expr, simplify};
use crate::poly::UniPoly;

fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}
fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Sub(Box::new(a), Box::new(b))
}
fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}
fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}
fn call(f: &str, a: Expr) -> Expr {
    Expr::Call(f.into(), Box::new(a))
}
fn sqrt(a: Expr) -> Expr {
    call("sqrt", a)
}
fn ln_abs(a: Expr) -> Expr {
    call("ln", Expr::Abs(Box::new(a)))
}
fn neg_quotient(a: Expr, b: Expr) -> Expr {
    Expr::Neg(Box::new(div(a, b)))
}
fn li2(a: Expr) -> Expr {
    Expr::CallMulti("polylog".into(), vec![n(2.0), a])
}
fn elliptic(f: &str, phi: Expr, m: Expr) -> Expr {
    Expr::CallMulti(f.into(), vec![simplify(&phi), simplify(&m)])
}

pub(super) fn try_special_functions(expr: &Expr, var: &str) -> Option<(Expr, &'static str)> {
    let (candidate, label) = log_moment(expr, var)
        .map(|e| (e, "Logaritmik moment, kısmi integrasyon ve polilogaritma"))
        .or_else(|| dilogarithm(expr, var)
        .map(|e| (e, "Özel fonksiyon (dilogaritma ailesi)")))
        .or_else(|| elliptic_integral(expr, var).map(|e| (e, "Özel fonksiyon (eliptik integral)")))?;
    let candidate = simplify(&candidate);
    verify_antiderivative(expr, &candidate, var).then_some((candidate, label))
}

// Integral of x^(k-1) log(x)^m/(1+c*x^k), x>0. Differentiating
// Li_j(-c*x^k) gives k*Li_(j-1)(-c*x^k)/x. Stop at m=2 because
// the real evaluator supports continuation below -1 up to Li_3.
fn log_moment(e: &Expr, var: &str) -> Option<Expr> {
    let Expr::Div(top, base) = e else { return None };
    let x = Expr::Var(var.into());
    let log = call("ln", x.clone());
    let square = mul(log.clone(), log.clone());
    let degree = |v: &Expr| match v {
        _ if *v == log => Some(1),
        Expr::Pow(l, k) if **l == log && **k == n(2.) => Some(2),
        _ if *v == square => Some(2),
        _ => None,
    };
    let (m, weight) = match top.as_ref() {
        Expr::Mul(l, r) if degree(l).is_some() => (degree(l)?, (**r).clone()),
        Expr::Mul(l, r) if degree(r).is_some() => (degree(r)?, (**l).clone()),
        t => (degree(t)?, n(1.)),
    };
    let p = UniPoly::from_expr(base, var)?;
    let k = p.degree();
    if !(1..=16).contains(&k) || p.coeffs[0] != crate::Rational::from_int(1)
        || p.coeffs[1..k].iter().any(|v| !v.is_zero()) || p.coeffs[k].signum() <= 0
        || UniPoly::from_expr(&weight, var)?.coeffs != UniPoly::var().pow((k-1) as u32)?.coeffs
    { return None; }
    let c = crate::poly::rational_to_expr(p.coeffs[k]);
    let k = n(k as f64);
    let z = Expr::Neg(Box::new(mul(c.clone(), Expr::Pow(Box::new(x), Box::new(k.clone())))));
    let l = call("ln", (**base).clone());
    let d = div(li2(z.clone()), k.clone());
    let primitive = if m == 1 {
        add(mul(log, l), d)
    } else {
        let tri = Expr::CallMulti("polylog".into(), vec![n(3.), z]);
        let last = div(tri, mul(k.clone(), k.clone()));
        add(mul(square, l), mul(n(2.), sub(mul(log, d), last)))
    };
    Some(div(primitive, mul(k, c)))
}

fn poly(e: &Expr, var: &str) -> Option<Vec<f64>> {
    Some(UniPoly::from_expr(e, var)?.coeffs.iter().map(|c| c.to_f64()).collect())
}

fn dilogarithm(expr: &Expr, var: &str) -> Option<Expr> {
    let x = || Expr::Var(var.into());
    match expr {
        // ln sin u, ln cos u, ln tan u
        Expr::Call(f, inner) if f == "ln" => {
            let inner = match inner.as_ref() {
                Expr::Abs(a) => a,
                other => other,
            };
            let Expr::Call(g, u) = inner else { return None };
            let (a, _) = as_linear_f64(u, var)?;
            log_trig(g, u).map(|e| div(e, n(a)))
        }
        // x cot x, x tan x by parts
        Expr::Mul(a, b) => {
            let (Expr::Var(v), Expr::Call(g, u)) = (a.as_ref(), b.as_ref()) else {
                let (Expr::Call(..), Expr::Var(_)) = (a.as_ref(), b.as_ref()) else { return None };
                return dilogarithm(&mul((**b).clone(), (**a).clone()), var);
            };
            let (k, _) = as_linear_f64(u, var).filter(|_| v == var)?;
            let (h, sign) = match g.as_str() {
                "cot" => ("sin", 1.0),
                "tan" => ("cos", -1.0),
                _ => return None,
            };
            let logs = ln_abs(call(h, (**u).clone()));
            Some(mul(n(sign / k), sub(mul(x(), logs), div(log_trig(h, u)?, n(k)))))
        }
        Expr::Div(num, den) => match num.as_ref() {
            Expr::Call(f, w) if f == "ln" => {
                if let Some((g, d)) = as_linear_f64(den, var).filter(|l| l.0 != 0.0) {
                    if let Some((al, be)) = as_linear_f64(w, var).filter(|l| l.0 != 0.0) {
                        // u = x + d/g, α x + β = α u + B
                        let b = be - al * d / g;
                        let u = add(x(), n(d / g));
                        let part = if b == 1.0 {
                            mul(n(-1.0), li2(mul(n(-al), u)))
                        } else if b > 0.0 {
                            sub(mul(call("ln", n(b)), ln_abs(u.clone())), li2(mul(n(-al / b), u)))
                        } else if b < 0.0 {
                            let t = div((**w).clone(), n(b));
                            add(mul(call("ln", (**w).clone()), call("ln", sub(n(1.0), t.clone()))), li2(t))
                        } else {
                            return None;
                        };
                        return Some(div(part, n(g)));
                    }
                    // ln(a + b x^k)/x
                    let c = poly(w, var).filter(|_| d == 0.0)?;
                    let k = c.len().checked_sub(1).filter(|&k| k >= 2 && c[0] > 0.0 && c[1..k].iter().all(|v| *v == 0.0))?;
                    let t = mul(n(-c[k] / c[0]), Expr::Pow(Box::new(x()), Box::new(n(k as f64))));
                    return Some(div(sub(mul(call("ln", n(c[0])), ln_abs(x())), div(li2(t), n(k as f64))), n(g)));
                }
                None
            }
            Expr::Call(f, w) if f == "arctan" || f == "atan" => {
                let (_, b) = as_linear_f64(w, var)?;
                let (g, d) = as_linear_f64(den, var)?;
                (b == 0.0 && d == 0.0 && g != 0.0).then(|| div(call("Ti2", (**w).clone()), n(g)))
            }
            Expr::Var(v) if v == var => {
                // x/(e^{kx} ∓ 1)
                let (e, one) = match den.as_ref() {
                    Expr::Add(a, b) => (a, crate::eval(b, &Default::default()).ok()?),
                    Expr::Sub(a, b) => (a, -crate::eval(b, &Default::default()).ok()?),
                    _ => return None,
                };
                let u = match e.as_ref() {
                    Expr::Call(f, u) if f == "exp" => u,
                    Expr::Pow(b, u) if matches!(b.as_ref(), Expr::Var(v) if v == "e") => u,
                    _ => return None,
                };
                let (k, b) = as_linear_f64(u, var)?;
                if b != 0.0 || k == 0.0 || one.abs() != 1.0 {
                    return None;
                }
                let half = div(Expr::Pow(Box::new(x()), Box::new(n(2.0))), n(2.0));
                let ek = call("exp", (**u).clone());
                Some(if one < 0.0 {
                    sub(mul(n(-1.0 / (k * k)), li2(sub(n(1.0), ek))), half)
                } else {
                    sub(sub(half, div(mul(x(), call("ln", add(n(1.0), ek.clone()))), n(k))), div(li2(mul(n(-1.0), ek)), n(k * k)))
                })
            }
            _ => None,
        },
        _ => None,
    }
}

/// `∫ ln|g(u)| du`.
fn log_trig(g: &str, u: &Expr) -> Option<Expr> {
    let two_u = || mul(n(2.0), u.clone());
    let ln2 = || mul(call("ln", n(2.0)), u.clone());
    let cl = |a: Expr| div(call("Cl2", a), n(2.0));
    let co = || cl(sub(Expr::Var("π".into()), two_u()));
    Some(match g {
        "sin" => sub(mul(n(-1.0), ln2()), cl(two_u())),
        "cos" => sub(co(), ln2()),
        "tan" => sub(mul(n(-1.0), cl(two_u())), co()),
        "cot" => add(cl(two_u()), co()),
        _ => return None,
    })
}

/// `e = P^{±1/2}`; products and quotients of square roots are merged.
fn radical(e: &Expr) -> Option<(Expr, bool)> {
    match e {
        Expr::Call(f, p) if f == "sqrt" => Some(((**p).clone(), true)),
        Expr::Pow(p, k) => match crate::eval(k, &Default::default()).ok()? {
            0.5 => Some(((**p).clone(), true)),
            -0.5 => Some(((**p).clone(), false)),
            _ => None,
        },
        Expr::Mul(a, b) => {
            let ((p, s), (q, t)) = (radical(a)?, radical(b)?);
            (s == t).then(|| (mul(p, q), s))
        }
        Expr::Div(a, b) if matches!(a.as_ref(), Expr::Num(v) if *v == 1.0) => radical(b).map(|(p, s)| (p, !s)),
        _ => None,
    }
}

fn elliptic_integral(expr: &Expr, var: &str) -> Option<Expr> {
    let (p, positive) = radical(expr)?;
    if !contains_var_calc(&p, var) {
        return None;
    }
    if let Some(c) = poly(&p, var) {
        let inverse = match c.as_slice() {
            [_, _, _, a] if *a != 0.0 => inverse_cubic(&p, var),
            [c, b1, b, b3, a] if *b1 == 0.0 && *b3 == 0.0 => inverse_biquadratic(*a, *b, *c, var),
            _ => None,
        }?;
        if !positive {
            return Some(inverse);
        }
        // ∫√(a x⁴ + c) = x√P/3 + (2c/3) ∫ 1/√P
        let [c0, _, b, _, _] = c.as_slice() else { return None };
        return (*b == 0.0).then(|| add(div(mul(Expr::Var(var.into()), sqrt(p)), n(3.0)), mul(n(2.0 * c0 / 3.0), inverse)));
    }
    trigonometric(&p, positive, var)
}

/// `(A + B sin²u)^{±1/2}` and the forms that reduce to it.
fn trigonometric(p: &Expr, positive: bool, var: &str) -> Option<Expr> {
    fn find(e: &Expr, var: &str) -> Option<Expr> {
        if let Expr::Call(f, u) = e
            && (f == "sin" || f == "cos")
            && contains_var_calc(u, var)
        {
            return Some(e.clone());
        }
        let mut hit = None;
        e.map_children(&mut |c| {
            if hit.is_none() {
                hit = find(c, var);
            }
            c.clone()
        });
        hit
    }
    fn swap(e: &Expr, from: &Expr, to: &Expr) -> Expr {
        if e == from { to.clone() } else { e.map_children(&mut |c| swap(c, from, to)) }
    }
    let kernel = find(p, var)?;
    let in_t = swap(p, &kernel, &Expr::Var("τ_ell".into()));
    if contains_var_calc(&in_t, var) {
        return None;
    }
    let mut c = poly(&in_t, "τ_ell")?;
    c.resize(c.len().max(3), 0.0);
    let Expr::Call(f, u) = &kernel else { return None };
    let (slope, _) = as_linear_f64(u, var)?;
    let u = (**u).clone();
    let quarter = div(Expr::Var("π".into()), n(4.0));
    // P = a + b sin²(φ), φ = φ(u), dφ/du = rate
    let (a, b, phi, rate) = match (f.as_str(), c.as_slice()) {
        ("sin", [a, 0.0, b]) => (*a, *b, u, 1.0),
        ("cos", [a, 0.0, b]) => (a + b, -b, u, 1.0),
        ("cos", [a, b, 0.0]) => (a + b, -2.0 * b, div(u, n(2.0)), 0.5),
        ("sin", [a, b, 0.0]) => (a + b, -2.0 * b, sub(div(u, n(2.0)), quarter), 0.5),
        _ => return None,
    };
    let scale = n(1.0 / (slope * rate));
    let root = || if positive { sqrt(p.clone()) } else { div(n(1.0), sqrt(p.clone())) };
    // The radicand is a square: a cos²φ or b sin²φ. The modulus would be 1 or infinite there.
    if a + b == 0.0 && a > 0.0 {
        let (s, c) = (call("sin", phi.clone()), call("cos", phi.clone()));
        let rest = if positive { div(s, c) } else { mul(c, ln_abs(add(call("sec", phi.clone()), call("tan", phi)))) };
        return Some(mul(scale, mul(root(), rest)));
    }
    if a == 0.0 && b > 0.0 {
        let (s, c) = (call("sin", phi.clone()), call("cos", phi.clone()));
        let rest = if positive { neg_quotient(c, s) } else { mul(s, ln_abs(call("tan", div(phi, n(2.0))))) };
        return Some(mul(scale, mul(root(), rest)));
    }
    if a <= 0.0 {
        return None;
    }
    let (name, front) = if positive { ("EllipticE", sqrt(n(a))) } else { ("EllipticF", div(n(1.0), sqrt(n(a)))) };
    Some(mul(mul(scale, front), elliptic(name, phi, n(-b / a))))
}

/// `∫ dx / √(a x⁴ + b x² + c)` with `c > 0`.
fn inverse_biquadratic(a: f64, b: f64, c: f64, var: &str) -> Option<Expr> {
    if c <= 0.0 || a == 0.0 {
        return None;
    }
    let x = Expr::Var(var.into());
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        // a > 0: x = (c/a)^{1/4} tan(ψ/2)
        let root = sqrt(n(a * c));
        let lambda = sqrt(sqrt(n(c / a)));
        let m = sub(n(0.5), div(n(b), mul(n(4.0), root)));
        let phi = mul(n(2.0), call("arctan", div(x, lambda.clone())));
        return Some(mul(div(lambda, mul(n(2.0), sqrt(n(c)))), elliptic("EllipticF", phi, m)));
    }
    let y = |sign: f64| {
        let value = (-b + sign * disc.sqrt()) / (2.0 * a);
        (value, simplify(&div(add(n(-b), mul(n(sign), sqrt(n(disc)))), n(2.0 * a))))
    };
    let (mut p, mut q) = (y(1.0), y(-1.0));
    if p.0 < 0.0 && q.0 < 0.0 {
        // (1 + x²/P)(1 + x²/Q), P ≤ Q
        if p.0 < q.0 {
            std::mem::swap(&mut p, &mut q);
        }
        let big_p = mul(n(-1.0), p.1.clone());
        let phi = call("arctan", div(x, sqrt(simplify(&big_p))));
        let m = sub(n(1.0), div(p.1, q.1));
        return Some(mul(sqrt(div(big_p, n(c))), elliptic("EllipticF", phi, m)));
    }
    // smallest positive root first
    if p.0 < 0.0 || q.0 > 0.0 && q.0 < p.0 {
        std::mem::swap(&mut p, &mut q);
    }
    let phi = call("arcsin", div(x, sqrt(p.1.clone())));
    Some(mul(sqrt(div(p.1.clone(), n(c))), elliptic("EllipticF", phi, div(p.1, q.1))))
}

/// `∫ dx / √(cubic)` on the unbounded interval where the cubic is positive, from its extreme
/// real root `r`: `x = r ± λ tan²(ψ/2)`.
fn inverse_cubic(p: &Expr, var: &str) -> Option<Expr> {
    let poly = UniPoly::from_expr(p, var)?;
    let lead = poly.leading_coeff().to_f64();
    let side = lead.signum();
    let r = poly.rational_roots().into_iter().max_by(|a, b| (side * a.to_f64()).total_cmp(&(side * b.to_f64())))?;
    let c: Vec<f64> = poly.coeffs.iter().map(|v| v.to_f64()).collect();
    let rv = r.to_f64();
    // monic quotient x² + q1 x + q0
    let q1 = c[2] / c[3] + rv;
    let q0 = c[1] / c[3] + rv * q1;
    let (value, slope) = (rv * rv + q1 * rv + q0, side * (2.0 * rv + q1));
    if value <= 0.0 {
        return None;
    }
    let disc = q1 * q1 - 4.0 * q0;
    if disc >= 0.0 && slope <= 0.0 {
        return None; // another root lies further out
    }
    let lambda = sqrt(n(value));
    let distance = mul(n(side), sub(Expr::Var(var.into()), n(rv)));
    let phi = mul(n(2.0), call("arctan", sqrt(div(distance, lambda.clone()))));
    let m = sub(n(0.5), div(n(slope), mul(n(4.0), lambda.clone())));
    Some(div(mul(n(side), elliptic("EllipticF", phi, m)), sqrt(mul(n(lead.abs()), lambda))))
}
