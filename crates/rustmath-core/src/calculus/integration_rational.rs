#![allow(
    // Dense numeric kernels index several arrays in lock-step; recursive symbolic helpers
    // thread context through many parameters.
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity,
    clippy::only_used_in_recursion,
    clippy::question_mark
)]
use super::*;
use super::integration_table::{nice_num, scale_by_const};
use crate::complex::Complex;
use crate::poly::{UniPoly, rational_to_expr};
use crate::rational::Rational;

/// Stage 5: Full real rational function integration for `P(x) / Q(x)`:
/// 1. Exact polynomial long division over Q (or f64 fallback for irrational constants like pi)
/// 2. Square-free decomposition + Hermite reduction for repeated factors (linear, quadratic, higher)
/// 3. Exact partial fractions over Q (linear factors, quadratic factors, biquadratics)
/// 4. Exact quadratic completing-the-square (both Δ < 0 -> ln + arctan, and Δ > 0 -> ln ratio)
/// 5. Aberth-Ehrlich real/complex-pair residue integration for any remaining square-free factor
/// 6. Symbolic-constant fallback for `c / (a^2 ± x^2)` when coefficients contain free parameters
pub(super) fn try_rational_integrate(expr: &Expr, var: &str) -> Option<(Expr, &'static str)> {
    let Expr::Div(num, den) = expr else {
        return None;
    };
    if !contains_var_calc(den, var) {
        return None;
    }

    // 1. Exact Q[x] rational integration
    if let (Some(p), Some(q)) = (UniPoly::from_expr(num, var), UniPoly::from_expr(den, var))
        && let Some(res) = integrate_unipoly_ratio(&p, &q, var) {
            return Some((res, "Rasyonel fonksiyon (basit kesirler)"));
        }

    // 2. Float-coefficient univariate polynomial ratio (handles e.g. 1/(x^2 + pi) or 1/(x^3 - 1.5))
    if let (Some(p), Some(q)) = (FloatPoly::from_expr(num, var), FloatPoly::from_expr(den, var))
        && let Some(res) = integrate_float_poly_ratio(&p, &q, var) {
            return Some((res, "Rasyonel fonksiyon (gerçel ayrıştırma)"));
        }

    // 3. Symbolic-parameter quadratic denominators: c / (a^2 + x^2) or c / (a^2 - x^2)
    if let Some(res) = try_symbolic_param_quadratic(num, den, var) {
        return Some((res, "Tablo (parametrik rasyonel)"));
    }

    None
}

fn integrate_unipoly_expr(p: &UniPoly, var: &str) -> Expr {
    if p.is_zero() {
        return Expr::Num(0.0);
    }
    let mut terms = Vec::new();
    for (deg, &c) in p.coeffs.iter().enumerate().rev() {
        if c.is_zero() {
            continue;
        }
        let np1 = Rational::from_int((deg + 1) as i128);
        let Some(coeff) = c / np1 else { continue };
        let power = if deg == 0 {
            Expr::Var(var.into())
        } else {
            Expr::Pow(
                Box::new(Expr::Var(var.into())),
                Box::new(Expr::Num((deg + 1) as f64)),
            )
        };
        let term = if coeff == Rational::from_int(1) {
            power
        } else if coeff == Rational::from_int(-1) {
            Expr::Neg(Box::new(power))
        } else {
            Expr::Mul(Box::new(rational_to_expr(coeff)), Box::new(power))
        };
        terms.push(term);
    }
    terms
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
        .unwrap_or(Expr::Num(0.0))
}

fn integrate_unipoly_ratio(p: &UniPoly, q: &UniPoly, var: &str) -> Option<Expr> {
    if q.is_zero() || q.degree() == 0 {
        return None;
    }
    // Cancel common polynomial GCD first
    let g = p.gcd(q)?;
    let (p, q) = if g.degree() > 0 {
        (p.div_rem(&g)?.0, q.div_rem(&g)?.0)
    } else {
        (p.clone(), q.clone())
    };
    if q.degree() == 0 {
        let inv = (Rational::from_int(1) / q.leading_coeff())?;
        return Some(integrate_unipoly_expr(&p.scale(inv)?, var));
    }

    let (quot, rem) = p.div_rem(&q)?;
    let mut parts: Vec<Expr> = Vec::new();
    if !quot.is_zero() {
        parts.push(integrate_unipoly_expr(&quot, var));
    }
    if rem.is_zero() {
        return parts
            .into_iter()
            .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
    }

    // Hermite reduction strips all repeated factors into an algebraic part + square-free part
    let (sf_num, sf_den) = if let Some((alg_part, r_num, r_den)) = hermite_reduce_poly(&rem, &q) {
        if let Some((an, ad)) = alg_part {
            parts.push(Expr::Div(
                Box::new(an.to_expr(var)),
                Box::new(ad.to_expr(var)),
            ));
        }
        (r_num, r_den)
    } else {
        let lc = q.leading_coeff();
        let inv = (Rational::from_int(1) / lc)?;
        (rem.scale(inv)?, q.monic()?)
    };

    if !sf_num.is_zero() && sf_den.degree() > 0 {
        let sf_int = integrate_squarefree_monic(&sf_num, &sf_den, var)?;
        parts.push(sf_int);
    }

    parts
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
}

/// Integrate `num / den` where `den` is monic and square-free, `deg(num) < deg(den)`.
fn integrate_squarefree_monic(num: &UniPoly, den: &UniPoly, var: &str) -> Option<Expr> {
    if num.is_zero() {
        return Some(Expr::Num(0.0));
    }
    let deg = den.degree();
    if deg == 1 {
        // c / (x + b) -> c * ln|x + b|
        let c = num.coeffs.first().copied().unwrap_or(Rational::from_int(0));
        if c.is_zero() {
            return Some(Expr::Num(0.0));
        }
        let ln_term = Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(den.to_expr(var)))));
        return Some(if c == Rational::from_int(1) {
            ln_term
        } else if c == Rational::from_int(-1) {
            Expr::Neg(Box::new(ln_term))
        } else {
            Expr::Mul(Box::new(rational_to_expr(c)), Box::new(ln_term))
        });
    }
    if deg == 2 {
        return integrate_quadratic_exact(num, den, var);
    }

    // Try exact factoring over Q: linear roots + exact biquadratic factors
    let factors = factor_squarefree_over_q(den)?;
    if factors.len() > 1 {
        // Split num / prod(f_i) into sum(n_i / f_i) via Bezout
        let mut cur_num = num.clone();
        let mut cur_den = den.clone();
        let mut parts = Vec::new();
        for (idx, fi) in factors.iter().enumerate() {
            let ni = if idx + 1 == factors.len() {
                cur_num.clone()
            } else {
                let (other, r_chk) = cur_den.div_rem(fi)?;
                if !r_chk.is_zero() {
                    return None;
                }
                let (g, s, t) = fi.extended_gcd(&other)?;
                if g.degree() != 0 {
                    return None;
                }
                let g_inv = (Rational::from_int(1) / g.leading_coeff())?;
                let s = s.scale(g_inv)?;
                let t = t.scale(g_inv)?;
                let (_, ni) = cur_num.mul(&t)?.div_rem(fi)?;
                let (_, next_num) = cur_num.mul(&s)?.div_rem(&other)?;
                cur_num = next_num;
                cur_den = other;
                ni
            };
            if !ni.is_zero() {
                parts.push(integrate_squarefree_monic(&ni, fi, var)?);
            }
        }
        return parts
            .into_iter()
            .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
    }

    // Irreducible over Q of degree >= 3 (e.g. x^4 + 1, x^3 - 2, x^5 + x + 1):
    // Try exact Sophie Germain / real biquadratic for x^4 + p*x^2 + q
    if deg == 4
        && den.coeffs[1].is_zero()
        && den.coeffs[3].is_zero()
        && let Some(res) = integrate_biquadratic_real(num, den, var) {
            return Some(res);
        }

    // General fallback: Aberth-Ehrlich complex residue decomposition over R
    let fp = FloatPoly::from_unipoly(num);
    let fq = FloatPoly::from_unipoly(den);
    integrate_squarefree_aberth(&fp, &fq, var)
}

/// Exact integration of `(A*x + B) / (x^2 + p*x + q)` (handles BOTH Δ < 0 and Δ > 0!).
fn integrate_quadratic_exact(num: &UniPoly, den_monic: &UniPoly, var: &str) -> Option<Expr> {
    use crate::BigRational;

    let coeff = |poly: &UniPoly, idx: usize| {
        BigRational::from_rational(poly.coeffs.get(idx).copied().unwrap_or(Rational::from_int(0)))
    };
    let two = BigRational::from_rational(Rational::from_int(2));
    let p_c = coeff(den_monic, 1);
    let q_c = coeff(den_monic, 0);
    let h = (p_c / two.clone())?;
    let w2 = q_c - h.clone() * h.clone(); // (x + h)^2 + w2

    let a = coeff(num, 1);
    let b = coeff(num, 0);
    let residual = b - a.clone() * h.clone();

    let mut parts: Vec<Expr> = Vec::new();
    if !a.is_zero() {
        parts.push(Expr::Mul(
            Box::new(exact_expr((a / two.clone())?)),
            Box::new(Expr::Call(
                "ln".into(),
                Box::new(Expr::Abs(Box::new(den_monic.to_expr(var)))),
            )),
        ));
    }

    if !residual.is_zero() {
        if w2.num.is_positive() {
            // Irreducible: (x + h)^2 + w^2 -> (residual / w) * arctan((x + h) / w)
            let root = crate::bigint::integer_sqrt_floor(&w2.den)?;
            let (scale, radicand) = if root.clone() * root.clone() == w2.den {
                (root, w2.num)
            } else {
                (w2.den.clone(), w2.num * w2.den)
            };
            let scale = BigRational::from_int(scale);
            let radicand = BigRational::from_int(radicand);
            let w = simplify(&Expr::Call("sqrt".into(), Box::new(exact_expr(radicand))));
            let shifted = Expr::Add(
                Box::new(Expr::Mul(
                    Box::new(exact_expr(scale.clone())),
                    Box::new(Expr::Var(var.into())),
                )),
                Box::new(exact_expr(h * scale.clone())),
            );
            parts.push(Expr::Mul(
                Box::new(Expr::Div(
                    Box::new(exact_expr(residual * scale)),
                    Box::new(w.clone()),
                )),
                Box::new(Expr::Call(
                    "arctan".into(),
                    Box::new(Expr::Div(Box::new(shifted), Box::new(w))),
                )),
            ));
        } else if w2.num.is_negative() {
            // Two distinct real roots (possibly irrational, e.g. x^2 - 2):
            // (x + h)^2 - d^2 -> residual / (2*d) * ln|(x + h - d) / (x + h + d)|
            let d2 = BigRational::from_rational(Rational::from_int(0)) - w2;
            let root = crate::bigint::integer_sqrt_floor(&d2.den)?;
            let (scale, radicand) = if root.clone() * root.clone() == d2.den {
                (root, d2.num)
            } else {
                (d2.den.clone(), d2.num * d2.den)
            };
            let scale = BigRational::from_int(scale);
            let radicand = BigRational::from_int(radicand);
            let d_scaled = simplify(&Expr::Call("sqrt".into(), Box::new(exact_expr(radicand))));
            let shifted = simplify(&Expr::Add(
                Box::new(Expr::Mul(
                    Box::new(exact_expr(scale.clone())),
                    Box::new(Expr::Var(var.into())),
                )),
                Box::new(exact_expr(h * scale.clone())),
            ));
            let numer_log = Expr::Sub(Box::new(shifted.clone()), Box::new(d_scaled.clone()));
            let denom_log = Expr::Add(Box::new(shifted), Box::new(d_scaled.clone()));
            let coeff_expr = Expr::Div(
                Box::new(exact_expr(residual * scale)),
                Box::new(Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(d_scaled))),
            );
            parts.push(Expr::Mul(
                Box::new(coeff_expr),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Abs(Box::new(Expr::Div(
                        Box::new(numer_log),
                        Box::new(denom_log),
                    )))),
                )),
            ));
        }
    }

    parts
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
}

/// Factor a square-free monic polynomial over Q into linear roots, exact biquadratics,
/// and exact Sophie Germain factors (x^4 + 4a^4 = (x^2 - 2ax + 2a^2)(x^2 + 2ax + 2a^2)).
fn factor_squarefree_over_q(p: &UniPoly) -> Option<Vec<UniPoly>> {
    let mut rem = p.monic()?;
    let mut factors = Vec::new();

    // Extract rational roots
    for r in rem.rational_roots() {
        let lin = UniPoly::from_coeffs(vec![-r, Rational::from_int(1)]);
        if let Some((q, r_rem)) = rem.div_rem(&lin)
            && r_rem.is_zero()
        {
            factors.push(lin);
            rem = q;
        }
    }

    // Factor biquadratic x^4 + b*x^2 + c over Q
    if rem.degree() == 4 && rem.coeffs[1].is_zero() && rem.coeffs[3].is_zero() {
        let b = rem.coeffs[2];
        let c = rem.coeffs[0];
        // Case A: discriminant b^2 - 4c is a rational square -> (x^2 + r1)(x^2 + r2)
        if let Some(disc) = b.mul_checked(b).and_then(|b2| {
            c.mul_checked(Rational::from_int(4)).and_then(|c4| b2 - c4)
        }) && disc.num >= 0
            && let Some(sd) = rational_sqrt_exact(disc)
        {
            let two = Rational::from_int(2);
            if let (Some(r1), Some(r2)) = (((b + sd).and_then(|v| v / two)), ((b - sd).and_then(|v| v / two))) {
                let f1 = UniPoly::from_coeffs(vec![r1, Rational::from_int(0), Rational::from_int(1)]);
                let f2 = UniPoly::from_coeffs(vec![r2, Rational::from_int(0), Rational::from_int(1)]);
                factors.push(f1);
                factors.push(f2);
                return Some(factors);
            }
        }
        // Case B: Sophie Germain: c > 0, sqrt(c) = s in Q, and 2s - b = k^2 in Q
        if c.num > 0
            && let Some(s) = rational_sqrt_exact(c)
            && let Some(two_s) = s.mul_checked(Rational::from_int(2))
            && let Some(k2) = two_s - b
            && k2.num > 0
            && let Some(k) = rational_sqrt_exact(k2)
        {
            let f1 = UniPoly::from_coeffs(vec![s, -k, Rational::from_int(1)]);
            let f2 = UniPoly::from_coeffs(vec![s, k, Rational::from_int(1)]);
            factors.push(f1);
            factors.push(f2);
            return Some(factors);
        }
    }

    if rem.degree() > 0 {
        factors.push(rem);
    }
    Some(factors)
}

fn rational_sqrt_exact(r: Rational) -> Option<Rational> {
    if r.num < 0 {
        return None;
    }
    if r.num == 0 {
        return Some(Rational::from_int(0));
    }
    let (kn, rn) = crate::poly::simplify_radical_int(r.num)?;
    let (kd, rd) = crate::poly::simplify_radical_int(r.den)?;
    if rn == 1 && rd == 1 {
        Rational::new(kn, kd)
    } else {
        None
    }
}

trait RationalCheckedExt {
    fn mul_checked(self, rhs: Rational) -> Option<Rational>;
}
impl RationalCheckedExt for Rational {
    fn mul_checked(self, rhs: Rational) -> Option<Rational> {
        self * rhs
    }
}

/// Build exact simplified `r * sqrt(rad_sq)` (for `rad_sq > 0`) as a clean rationalized Expr
/// (e.g. `(1/4) * sqrt(1/2)` -> `\frac{\sqrt{2}}{8}`).
fn exact_rat_times_sqrt(r: Rational, rad_sq: Rational) -> Option<Expr> {
    if r.is_zero() {
        return Some(Expr::Num(0.0));
    }
    if rad_sq.num <= 0 {
        return None;
    }
    let (kn, rn) = crate::poly::simplify_radical_int(rad_sq.num).unwrap_or((1, rad_sq.num));
    let (kd, rd) = crate::poly::simplify_radical_int(rad_sq.den).unwrap_or((1, rad_sq.den));
    // sqrt(rad_sq) = (kn / (kd * rd)) * sqrt(rn * rd)
    let rad_int = rn.checked_mul(rd)?;
    let (k_extra, rad_sf) = crate::poly::simplify_radical_int(rad_int).unwrap_or((1, rad_int));
    let coeff_num = kn.checked_mul(k_extra)?;
    let coeff_den = kd.checked_mul(rd)?;
    let scale = Rational::new(coeff_num, coeff_den)?;
    let total = (r * scale)?;
    if rad_sf == 1 {
        return Some(rational_to_expr(total));
    }
    let sqrt_expr = Expr::Call("sqrt".into(), Box::new(Expr::Num(rad_sf as f64)));
    let abs_num = total.num.unsigned_abs() as i128;
    let numer = if abs_num == 1 {
        sqrt_expr
    } else {
        Expr::Mul(Box::new(Expr::Num(abs_num as f64)), Box::new(sqrt_expr))
    };
    let mag = if total.den == 1 {
        numer
    } else {
        Expr::Div(Box::new(numer), Box::new(Expr::Num(total.den as f64)))
    };
    Some(if total.num < 0 {
        Expr::Neg(Box::new(mag))
    } else {
        mag
    })
}

/// Build exact simplified `r / sqrt(rad_sq)` (for `rad_sq > 0`) = `(r / rad_sq) * sqrt(rad_sq)`.
fn exact_rat_div_sqrt(r: Rational, rad_sq: Rational) -> Option<Expr> {
    if r.is_zero() {
        return Some(Expr::Num(0.0));
    }
    let ratio = (r / rad_sq)?;
    exact_rat_times_sqrt(ratio, rad_sq)
}

/// Exact symbolic integration of real biquadratic `P(x) / (x^4 + p*x^2 + q)` (`p, q ∈ Q`, `deg(P) < 4`):
/// - Case 1 (`p^2 - 4q < 0` and `q = s^2` with `s ∈ Q`, e.g. `1/(x^4 + 1)`):
///   exact radical partial fractions over `(x^2 - k x + s)(x^2 + k x + s)` with `k = sqrt(2s - p)`, `m = sqrt(2s + p)`.
/// - Case 2 (`p^2 - 4q > 0` non-square, e.g. `1/(x^4 - 2)`):
///   exact radical partial fractions over `(x^2 - r1)(x^2 - r2)` with `r1, r2 = (-p ± sqrt(p^2 - 4q)) / 2`.
fn integrate_biquadratic_real(num: &UniPoly, den: &UniPoly, var: &str) -> Option<Expr> {
    let p = den.coeffs[2];
    let q = den.coeffs[0];
    let c0 = num.coeffs.first().copied().unwrap_or(Rational::from_int(0));
    let c1 = num.coeffs.get(1).copied().unwrap_or(Rational::from_int(0));
    let c2 = num.coeffs.get(2).copied().unwrap_or(Rational::from_int(0));
    let c3 = num.coeffs.get(3).copied().unwrap_or(Rational::from_int(0));

    let two = Rational::from_int(2);
    let four = Rational::from_int(4);
    let disc = p.mul_checked(p).and_then(|p2| {
        q.mul_checked(four).and_then(|q4| p2 - q4)
    })?;

    // Case 1: p^2 - 4q < 0 and q = s^2 for rational s > 0 (e.g. x^4 + 1, x^4 + x^2 + 1, x^4 + 16)
    if disc.num < 0
        && q.num > 0
        && let Some(s) = rational_sqrt_exact(q)
        && s.num > 0
    {
        let two_s = s.mul_checked(two)?;
        let k2 = (two_s - p)?; // > 0 since p^2 < 4s^2 => |p| < 2s
        let m2 = (two_s + p)?; // > 0
        if k2.num > 0 && m2.num > 0 {
            let k_expr = exact_rat_times_sqrt(Rational::from_int(1), k2)?;
            let s_expr = rational_to_expr(s);
            let x = Expr::Var(var.into());
            let x2 = Expr::Pow(Box::new(x.clone()), Box::new(Expr::Num(2.0)));
            let kx = Expr::Mul(Box::new(k_expr), Box::new(x.clone()));

            // x^2 - k*x + s and x^2 + k*x + s (always strictly positive since k^2 - 4s = -m^2 < 0)
            let q_minus = Expr::Add(
                Box::new(Expr::Sub(Box::new(x2.clone()), Box::new(kx.clone()))),
                Box::new(s_expr.clone()),
            );
            let q_plus = Expr::Add(
                Box::new(Expr::Add(Box::new(x2), Box::new(kx))),
                Box::new(s_expr),
            );

            // ln coefficients:
            // A1/2 = c3/4 + (c2 - c0/s)/(4*k),  A2/2 = c3/4 - (c2 - c0/s)/(4*k)
            let c0_over_s = (c0 / s)?;
            let alpha = (c3 / four)?;
            let beta = ((c2 - c0_over_s)? / four)?;

            let mut parts: Vec<Expr> = Vec::new();
            if alpha.is_zero() && !beta.is_zero() {
                // Combine symmetric opposite logs: (-beta/k) * ln((x^2 + kx + s)/(x^2 - kx + s))
                // or (beta/k) * ln((x^2 - kx + s)/(x^2 + kx + s)) with positive leading coeff
                let (coeff_rat, top, bot) = if beta.num < 0 {
                    (-beta, q_plus.clone(), q_minus.clone())
                } else {
                    (beta, q_minus.clone(), q_plus.clone())
                };
                let ln_coeff = exact_rat_div_sqrt(coeff_rat, k2)?;
                parts.push(Expr::Mul(
                    Box::new(ln_coeff),
                    Box::new(Expr::Call(
                        "ln".into(),
                        Box::new(Expr::Div(Box::new(top), Box::new(bot))),
                    )),
                ));
            } else {
                let a1_half = match (alpha.is_zero(), beta.is_zero()) {
                    (true, true) => None,
                    (false, true) => Some(rational_to_expr(alpha)),
                    (true, false) => Some(exact_rat_div_sqrt(beta, k2)?),
                    (false, false) => Some(Expr::Add(
                        Box::new(rational_to_expr(alpha)),
                        Box::new(exact_rat_div_sqrt(beta, k2)?),
                    )),
                };
                let a2_half = match (alpha.is_zero(), beta.is_zero()) {
                    (true, true) => None,
                    (false, true) => Some(rational_to_expr(alpha)),
                    (true, false) => Some(exact_rat_div_sqrt(-beta, k2)?),
                    (false, false) => Some(Expr::Sub(
                        Box::new(rational_to_expr(alpha)),
                        Box::new(exact_rat_div_sqrt(beta, k2)?),
                    )),
                };
                if let Some(c) = a1_half {
                    parts.push(Expr::Mul(
                        Box::new(c),
                        Box::new(Expr::Call("ln".into(), Box::new(q_minus))),
                    ));
                }
                if let Some(c) = a2_half {
                    parts.push(Expr::Mul(
                        Box::new(c),
                        Box::new(Expr::Call("ln".into(), Box::new(q_plus))),
                    ));
                }
            }

            // arctan terms:
            // res1 = (c2 + c0/s)/4 + (2*c1 - p*c3)/(4*k)
            // res2 = (c2 + c0/s)/4 - (2*c1 - p*c3)/(4*k)
            // coeff_i = res_i / (m/2) = 2*res_i / m
            // arg1 = (2/m)*x - k/m,  arg2 = (2/m)*x + k/m
            let r_even = ((c2 + c0_over_s)? / two)?; // 2 * (c2 + c0/s)/4 = (c2 + c0/s)/2
            let two_c1_minus_pc3 = (c1.mul_checked(two)? - p.mul_checked(c3)?)?;
            let r_odd = (two_c1_minus_pc3 / two)?; // 2 * (2*c1 - p*c3)/(4*k) = r_odd / k

            // 2*res_i / m = r_even / m ± r_odd / sqrt(k2 * m2)
            let km2 = k2.mul_checked(m2)?;
            let build_atan_coeff = |sign_odd: i128| -> Option<Option<Expr>> {
                let odd_signed = r_odd.mul_checked(Rational::from_int(sign_odd))?;
                match (r_even.is_zero(), odd_signed.is_zero()) {
                    (true, true) => Some(None),
                    (false, true) => Some(Some(exact_rat_div_sqrt(r_even, m2)?)),
                    (true, false) => Some(Some(exact_rat_div_sqrt(odd_signed, km2)?)),
                    (false, false) => Some(Some(Expr::Add(
                        Box::new(exact_rat_div_sqrt(r_even, m2)?),
                        Box::new(exact_rat_div_sqrt(odd_signed, km2)?),
                    ))),
                }
            };

            let slope_expr = exact_rat_div_sqrt(two, m2)?;
            let shift_expr = exact_rat_times_sqrt(Rational::from_int(1), (k2 / m2)?)?;
            let slope_x = Expr::Mul(Box::new(slope_expr), Box::new(x));
            let arg_plus = Expr::Add(Box::new(slope_x.clone()), Box::new(shift_expr.clone()));
            let arg_minus = Expr::Sub(Box::new(slope_x), Box::new(shift_expr));

            if let Some(c_plus) = build_atan_coeff(-1)? {
                parts.push(Expr::Mul(
                    Box::new(c_plus),
                    Box::new(Expr::Call("arctan".into(), Box::new(arg_plus))),
                ));
            }
            if let Some(c_minus) = build_atan_coeff(1)? {
                parts.push(Expr::Mul(
                    Box::new(c_minus),
                    Box::new(Expr::Call("arctan".into(), Box::new(arg_minus))),
                ));
            }

            if !parts.is_empty() {
                return parts
                    .into_iter()
                    .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
            }
        }
    }

    // Case 2: x^4 + q (p == 0, q < 0, e.g. x^4 - 2): (x^2 - r)(x^2 + r) with r = sqrt(-q)
    if p.is_zero() && q.num < 0 {
        let neg_q = -q;
        let r_expr = exact_rat_times_sqrt(Rational::from_int(1), neg_q)?;
        let x = Expr::Var(var.into());
        let x2 = Expr::Pow(Box::new(x.clone()), Box::new(Expr::Num(2.0)));
        // P(x) = (c2 x^2 + c0) + x(c3 x^2 + c1)
        // 1/(x^4 - r^2) = (1/(2r)) * (1/(x^2 - r) - 1/(x^2 + r))
        // x^2/(x^4 - r^2) = (1/2) * (1/(x^2 - r) + 1/(x^2 + r))
        // x/(x^4 - r^2) = (1/(2r)) * (x/(x^2 - r) - x/(x^2 + r))
        // x^3/(x^4 - r^2) = (1/2) * (x/(x^2 - r) + x/(x^2 + r))
        // Note: ∫ 1/(x^2 - r) dx = 1/(2*sqrt(r)) * ln|(x - sqrt(r))/(x + sqrt(r))|
        //       ∫ 1/(x^2 + r) dx = 1/sqrt(r) * arctan(x/sqrt(r))
        //       ∫ x/(x^2 ± r) dx = (1/2) * ln|x^2 ± r|
        let sqrt_r = Expr::Call("sqrt".into(), Box::new(r_expr.clone()));
        let mut parts = Vec::new();
        // Odd terms -> logs of (x^2 - r) and (x^2 + r)
        let odd_m = match (c3.is_zero(), c1.is_zero()) {
            (true, true) => None,
            (false, true) => Some(rational_to_expr((c3 / four)?)),
            (true, false) => Some(exact_rat_div_sqrt((c1 / four)?, neg_q)?),
            (false, false) => Some(Expr::Add(
                Box::new(rational_to_expr((c3 / four)?)),
                Box::new(exact_rat_div_sqrt((c1 / four)?, neg_q)?),
            )),
        };
        let odd_p = match (c3.is_zero(), c1.is_zero()) {
            (true, true) => None,
            (false, true) => Some(rational_to_expr((c3 / four)?)),
            (true, false) => Some(exact_rat_div_sqrt((-c1 / four)?, neg_q)?),
            (false, false) => Some(Expr::Sub(
                Box::new(rational_to_expr((c3 / four)?)),
                Box::new(exact_rat_div_sqrt((c1 / four)?, neg_q)?),
            )),
        };
        if let Some(cm) = odd_m {
            parts.push(Expr::Mul(
                Box::new(cm),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Abs(Box::new(Expr::Sub(
                        Box::new(x2.clone()),
                        Box::new(r_expr.clone()),
                    )))),
                )),
            ));
        }
        if let Some(cp) = odd_p {
            parts.push(Expr::Mul(
                Box::new(cp),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Add(Box::new(x2), Box::new(r_expr.clone()))),
                )),
            ));
        }
        // Even terms: A_m / (x^2 - r) + A_p / (x^2 + r)
        // A_m = c2/2 + c0/(2r), A_p = c2/2 - c0/(2r)
        let build_even = |sign_c0: i128| -> Option<Option<Expr>> {
            let s0 = c0.mul_checked(Rational::from_int(sign_c0))?;
            match (c2.is_zero(), s0.is_zero()) {
                (true, true) => Some(None),
                (false, true) => Some(Some(rational_to_expr((c2 / two)?))),
                (true, false) => Some(Some(exact_rat_div_sqrt((s0 / two)?, neg_q)?)),
                (false, false) => Some(Some(Expr::Add(
                    Box::new(rational_to_expr((c2 / two)?)),
                    Box::new(exact_rat_div_sqrt((s0 / two)?, neg_q)?),
                ))),
            }
        };
        if let Some(am) = build_even(1)? {
            parts.push(Expr::Mul(
                Box::new(Expr::Div(
                    Box::new(am),
                    Box::new(Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(sqrt_r.clone()))),
                )),
                Box::new(Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Abs(Box::new(Expr::Div(
                        Box::new(Expr::Sub(Box::new(x.clone()), Box::new(sqrt_r.clone()))),
                        Box::new(Expr::Add(Box::new(x.clone()), Box::new(sqrt_r.clone()))),
                    )))),
                )),
            ));
        }
        if let Some(ap) = build_even(-1)? {
            parts.push(Expr::Mul(
                Box::new(Expr::Div(Box::new(ap), Box::new(sqrt_r.clone()))),
                Box::new(Expr::Call(
                    "arctan".into(),
                    Box::new(Expr::Div(Box::new(x), Box::new(sqrt_r))),
                )),
            ));
        }
        if !parts.is_empty() {
            return parts
                .into_iter()
                .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
        }
    }

    None
}

/// Hermite reduction wrapper returning `(alg_part, sf_num, sf_den)`.
fn hermite_reduce_poly(
    num: &UniPoly,
    den: &UniPoly,
) -> Option<(Option<(UniPoly, UniPoly)>, UniPoly, UniPoly)> {
    super::integration_rules::hermite_reduce(num, den)
}

// ============================================================================
// Float-coefficient Polynomial & Aberth-Ehrlich Complex Residue Integration
// ============================================================================

#[derive(Debug, Clone)]
struct FloatPoly {
    coeffs: Vec<f64>, // [c0, c1, ..., cd], trailing ~0 stripped
}

impl FloatPoly {
    fn from_coeffs(mut coeffs: Vec<f64>) -> Self {
        let scale = coeffs.iter().fold(0.0_f64, |m, &c| m.max(c.abs())).max(1.0);
        while coeffs.last().is_some_and(|&c| c.abs() <= 1e-13 * scale) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    fn from_unipoly(p: &UniPoly) -> Self {
        Self::from_coeffs(p.coeffs.iter().map(|r| r.to_f64()).collect())
    }

    fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    fn degree(&self) -> usize {
        if self.coeffs.is_empty() { 0 } else { self.coeffs.len() - 1 }
    }

    fn leading_coeff(&self) -> f64 {
        self.coeffs.last().copied().unwrap_or(0.0)
    }

    fn scale(&self, k: f64) -> Self {
        Self::from_coeffs(self.coeffs.iter().map(|&c| c * k).collect())
    }

    fn add(&self, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = vec![0.0; n];
        for i in 0..n {
            out[i] = self.coeffs.get(i).copied().unwrap_or(0.0)
                + rhs.coeffs.get(i).copied().unwrap_or(0.0);
        }
        Self::from_coeffs(out)
    }

    fn sub(&self, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = vec![0.0; n];
        for i in 0..n {
            out[i] = self.coeffs.get(i).copied().unwrap_or(0.0)
                - rhs.coeffs.get(i).copied().unwrap_or(0.0);
        }
        Self::from_coeffs(out)
    }

    fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self { coeffs: Vec::new() };
        }
        let mut out = vec![0.0; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            for (j, &b) in rhs.coeffs.iter().enumerate() {
                out[i + j] += a * b;
            }
        }
        Self::from_coeffs(out)
    }

    fn pow(&self, mut e: u32) -> Self {
        let mut res = Self::from_coeffs(vec![1.0]);
        let mut base = self.clone();
        while e > 0 {
            if e & 1 == 1 {
                res = res.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        res
    }

    fn div_rem(&self, d: &Self) -> Option<(Self, Self)> {
        if d.is_zero() {
            return None;
        }
        if self.is_zero() || self.degree() < d.degree() {
            return Some((Self { coeffs: Vec::new() }, self.clone()));
        }
        let d_deg = d.degree();
        let d_lc = d.leading_coeff();
        let mut rem = self.coeffs.clone();
        let mut q = vec![0.0; self.degree() - d_deg + 1];
        for i in (d_deg..self.coeffs.len()).rev() {
            let f = rem[i] / d_lc;
            let shift = i - d_deg;
            q[shift] = f;
            for j in 0..=d_deg {
                rem[j + shift] -= f * d.coeffs[j];
            }
        }
        Some((Self::from_coeffs(q), Self::from_coeffs(rem)))
    }

    fn eval_c(&self, z: Complex) -> Complex {
        let mut acc = Complex::new(0.0, 0.0);
        for &c in self.coeffs.iter().rev() {
            acc = acc * z + Complex::from_real(c);
        }
        acc
    }

    fn eval_deriv_c(&self, z: Complex) -> Complex {
        let mut acc = Complex::new(0.0, 0.0);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1).rev() {
            acc = acc * z + Complex::from_real(c * (i as f64));
        }
        acc
    }

    fn from_expr(expr: &Expr, var: &str) -> Option<Self> {
        if !contains_var_calc(expr, var) {
            let v = eval(expr, &HashMap::new()).ok()?;
            return Some(Self::from_coeffs(vec![v]));
        }
        match expr {
            Expr::Var(v) if v == var => Some(Self::from_coeffs(vec![0.0, 1.0])),
            Expr::Neg(a) => Some(Self::from_expr(a, var)?.scale(-1.0)),
            Expr::Add(a, b) => Some(Self::from_expr(a, var)?.add(&Self::from_expr(b, var)?)),
            Expr::Sub(a, b) => Some(Self::from_expr(a, var)?.sub(&Self::from_expr(b, var)?)),
            Expr::Mul(a, b) => Some(Self::from_expr(a, var)?.mul(&Self::from_expr(b, var)?)),
            Expr::Div(a, b) => {
                if contains_var_calc(b, var) {
                    return None;
                }
                let d = eval(b, &HashMap::new()).ok()?;
                if d.abs() < 1e-14 {
                    return None;
                }
                Some(Self::from_expr(a, var)?.scale(1.0 / d))
            }
            Expr::Pow(base, exp) => {
                if contains_var_calc(exp, var) {
                    return None;
                }
                let e = eval(exp, &HashMap::new()).ok()?;
                if e < 0.0 || (e - e.round()).abs() > 1e-12 || e > 16.0 {
                    return None;
                }
                Some(Self::from_expr(base, var)?.pow(e.round() as u32))
            }
            _ => None,
        }
    }

    fn integrate_to_expr(&self, var: &str) -> Expr {
        if self.is_zero() {
            return Expr::Num(0.0);
        }
        let mut terms = Vec::new();
        for (deg, &c) in self.coeffs.iter().enumerate().rev() {
            if c.abs() < 1e-14 {
                continue;
            }
            let coeff = c / ((deg + 1) as f64);
            let power = if deg == 0 {
                Expr::Var(var.into())
            } else {
                Expr::Pow(
                    Box::new(Expr::Var(var.into())),
                    Box::new(Expr::Num((deg + 1) as f64)),
                )
            };
            terms.push(scale_by_const(power, coeff));
        }
        terms
            .into_iter()
            .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
            .unwrap_or(Expr::Num(0.0))
    }
}

fn integrate_float_poly_ratio(p: &FloatPoly, q: &FloatPoly, var: &str) -> Option<Expr> {
    if q.is_zero() || q.degree() == 0 {
        return None;
    }
    let (quot, rem) = p.div_rem(q)?;
    let mut parts: Vec<Expr> = Vec::new();
    if !quot.is_zero() {
        parts.push(quot.integrate_to_expr(var));
    }
    if rem.is_zero() {
        return parts
            .into_iter()
            .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)));
    }
    let lc = q.leading_coeff();
    let rem_m = rem.scale(1.0 / lc);
    let q_m = q.scale(1.0 / lc);

    if q_m.degree() == 1 {
        let b = q_m.coeffs[0];
        let c = rem_m.coeffs.first().copied().unwrap_or(0.0);
        let lin = if b.abs() < 1e-14 {
            Expr::Var(var.into())
        } else if b > 0.0 {
            Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(b)))
        } else {
            Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(-b)))
        };
        parts.push(scale_by_const(
            Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(lin)))),
            c,
        ));
    } else if q_m.degree() == 2 {
        parts.push(integrate_float_quadratic(&rem_m, &q_m, var)?);
    } else {
        parts.push(integrate_squarefree_aberth(&rem_m, &q_m, var)?);
    }

    parts
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
}

fn integrate_float_quadratic(rem: &FloatPoly, q_monic: &FloatPoly, var: &str) -> Option<Expr> {
    let p_c = q_monic.coeffs.get(1).copied().unwrap_or(0.0);
    let q_c = q_monic.coeffs.first().copied().unwrap_or(0.0);
    let a = rem.coeffs.get(1).copied().unwrap_or(0.0);
    let b = rem.coeffs.first().copied().unwrap_or(0.0);
    let h = 0.5 * p_c;
    let w2 = q_c - h * h;
    let res = b - a * h;

    let mut parts = Vec::new();
    let q_expr = build_float_quad_expr(p_c, q_c, var);

    if a.abs() > 1e-13 {
        parts.push(scale_by_const(
            Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(q_expr)))),
            0.5 * a,
        ));
    }
    if res.abs() > 1e-13 {
        let shifted = if h.abs() < 1e-13 {
            Expr::Var(var.into())
        } else if h > 0.0 {
            Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(h)))
        } else {
            Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(-h)))
        };
        if w2 > 1e-12 {
            let w = w2.sqrt();
            parts.push(scale_by_const(
                Expr::Call(
                    "arctan".into(),
                    Box::new(Expr::Div(Box::new(shifted), Box::new(nice_num(w)))),
                ),
                res / w,
            ));
        } else if w2 < -1e-12 {
            let d = (-w2).sqrt();
            let top = Expr::Sub(Box::new(shifted.clone()), Box::new(nice_num(d)));
            let bot = Expr::Add(Box::new(shifted), Box::new(nice_num(d)));
            parts.push(scale_by_const(
                Expr::Call(
                    "ln".into(),
                    Box::new(Expr::Abs(Box::new(Expr::Div(Box::new(top), Box::new(bot))))),
                ),
                res / (2.0 * d),
            ));
        } else {
            // Double real root: res / (x + h)^2 -> -res / (x + h)
            parts.push(Expr::Div(Box::new(nice_num(-res)), Box::new(shifted)));
        }
    }
    parts
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
}

fn build_float_quad_expr(p: f64, q: f64, var: &str) -> Expr {
    let mut e = Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(2.0)));
    if p.abs() > 1e-13 {
        let px = scale_by_const(Expr::Var(var.into()), p.abs());
        e = if p > 0.0 {
            Expr::Add(Box::new(e), Box::new(px))
        } else {
            Expr::Sub(Box::new(e), Box::new(px))
        };
    }
    if q.abs() > 1e-13 {
        e = if q > 0.0 {
            Expr::Add(Box::new(e), Box::new(nice_num(q)))
        } else {
            Expr::Sub(Box::new(e), Box::new(nice_num(-q)))
        };
    }
    e
}

/// Aberth-Ehrlich root finding + complex residue integration for any square-free monic `q_monic`
/// of degree 2..=12 with `deg(rem) < deg(q_monic)`.
fn integrate_squarefree_aberth(rem: &FloatPoly, q_monic: &FloatPoly, var: &str) -> Option<Expr> {
    let d = q_monic.degree();
    if d == 0 || d > 12 {
        return None;
    }
    // Cauchy bound
    let radius = 1.0
        + q_monic.coeffs[..d]
            .iter()
            .fold(0.0_f64, |m, &c| m.max(c.abs()));
    let mut roots: Vec<Complex> = (0..d)
        .map(|k| {
            let theta = 2.0 * std::f64::consts::PI * (k as f64) / (d as f64) + 0.1234567;
            Complex::new(radius * theta.cos(), radius * theta.sin())
        })
        .collect();

    // Aberth-Ehrlich iterations
    for _ in 0..80 {
        let mut max_step = 0.0_f64;
        for i in 0..d {
            let z = roots[i];
            let p_val = q_monic.eval_c(z);
            let dp_val = q_monic.eval_deriv_c(z);
            if dp_val.abs() < 1e-30 {
                continue;
            }
            let newton = p_val / dp_val;
            let mut sum = Complex::new(0.0, 0.0);
            for (j, &zj) in roots.iter().enumerate() {
                if i != j {
                    let diff = z - zj;
                    if diff.abs() > 1e-30 {
                        sum = sum + (Complex::from_real(1.0) / diff);
                    }
                }
            }
            let denom = Complex::from_real(1.0) - newton * sum;
            if denom.abs() < 1e-30 {
                continue;
            }
            let w = newton / denom;
            roots[i] = z - w;
            max_step = max_step.max(w.abs());
        }
        if max_step < 1e-14 {
            break;
        }
    }

    // Verify roots converged and are distinct (square-free)
    for i in 0..d {
        let res = q_monic.eval_c(roots[i]).abs();
        let scale = 1.0 + roots[i].abs().powi(d as i32);
        if !res.is_finite() || res > 1e-6 * scale {
            return None;
        }
        for j in (i + 1)..d {
            if (roots[i] - roots[j]).abs() < 1e-5 {
                return None;
            }
        }
    }

    // Build real antiderivative from residues:
    // Real root r: A = R(r)/Q'(r) -> A * ln|x - r|
    // Complex conjugate pair z = α + iβ (β > 0): c = u + iv = R(z)/Q'(z)
    //   -> u * ln((x - α)^2 + β^2) - 2*v * arctan((x - α) / β)
    let mut parts: Vec<Expr> = Vec::new();
    for &z in &roots {
        if z.im.abs() < 1e-7 {
            let r = z.re;
            let num_v = rem.eval_c(Complex::from_real(r)).re;
            let den_v = q_monic.eval_deriv_c(Complex::from_real(r)).re;
            if den_v.abs() < 1e-14 {
                return None;
            }
            let a = num_v / den_v;
            if a.abs() > 1e-13 {
                let lin = if r.abs() < 1e-13 {
                    Expr::Var(var.into())
                } else if r > 0.0 {
                    Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(r)))
                } else {
                    Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(-r)))
                };
                parts.push(scale_by_const(
                    Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(lin)))),
                    a,
                ));
            }
        } else if z.im > 0.0 {
            let alpha = z.re;
            let beta = z.im;
            let num_c = rem.eval_c(z);
            let den_c = q_monic.eval_deriv_c(z);
            if den_c.abs() < 1e-14 {
                return None;
            }
            let c = num_c / den_c;
            let u = c.re;
            let v = c.im;
            // (x - alpha)^2 + beta^2 = x^2 - 2*alpha*x + (alpha^2 + beta^2)
            let quad = build_float_quad_expr(-2.0 * alpha, alpha * alpha + beta * beta, var);
            if u.abs() > 1e-13 {
                parts.push(scale_by_const(
                    Expr::Call("ln".into(), Box::new(quad)),
                    u,
                ));
            }
            if v.abs() > 1e-13 {
                let shifted = if alpha.abs() < 1e-13 {
                    Expr::Var(var.into())
                } else if alpha > 0.0 {
                    Expr::Sub(Box::new(Expr::Var(var.into())), Box::new(nice_num(alpha)))
                } else {
                    Expr::Add(Box::new(Expr::Var(var.into())), Box::new(nice_num(-alpha)))
                };
                parts.push(scale_by_const(
                    Expr::Call(
                        "arctan".into(),
                        Box::new(Expr::Div(Box::new(shifted), Box::new(nice_num(beta)))),
                    ),
                    -2.0 * v,
                ));
            }
        }
    }

    parts
        .into_iter()
        .reduce(|a, b| Expr::Add(Box::new(a), Box::new(b)))
}

/// Symbolic-parameter fallback for `c / (a^2 + x^2)` or `c / (k + x^2)` when `k` contains free symbols.
fn try_symbolic_param_quadratic(num: &Expr, den: &Expr, var: &str) -> Option<Expr> {
    if contains_var_calc(num, var) {
        return None;
    }
    let is_x2 = |e: &Expr| {
        matches!(e, Expr::Pow(b, ex)
            if matches!(b.as_ref(), Expr::Var(v) if v == var)
                && matches!(ex.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12))
    };
    let extract_sq_root = |e: &Expr| -> Expr {
        if let Expr::Pow(b, ex) = e
            && matches!(ex.as_ref(), Expr::Num(n) if (*n - 2.0).abs() < 1e-12)
        {
            b.as_ref().clone()
        } else {
            Expr::Call("sqrt".into(), Box::new(e.clone()))
        }
    };
    if let Expr::Add(p1, p2) = den {
        let k = if is_x2(p2) && !contains_var_calc(p1, var) {
            p1
        } else if is_x2(p1) && !contains_var_calc(p2, var) {
            p2
        } else {
            return None;
        };
        let a_sym = extract_sq_root(k);
        return Some(Expr::Mul(
            Box::new(Expr::Div(Box::new(num.clone()), Box::new(a_sym.clone()))),
            Box::new(Expr::Call(
                "arctan".into(),
                Box::new(Expr::Div(Box::new(Expr::Var(var.into())), Box::new(a_sym))),
            )),
        ));
    }
    None
}
