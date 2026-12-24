use super::*;
use rm::{Complex, Rational, poly::UniPoly};

fn empty(a: &mut Answer) {
    a.success("∅".into(), Evidence::Exact);
    a.status = Status::NoSolution;
}
fn finish(a: &mut Answer, evidence: Evidence) {
    let labels = a
        .roots
        .iter()
        .map(|r| {
            r.exact.clone().unwrap_or_else(|| {
                if r.im == 0. {
                    r.re.to_string()
                } else {
                    format!("{}{:+}i", r.re, r.im)
                }
            })
        })
        .collect::<Vec<_>>();
    a.success(
        format!("{} ∈ {{{}}}", a.variable, labels.join(", ")),
        evidence,
    );
}
fn allowed(q: &Request, var: &str, x: f64) -> bool {
    (q.domain != Domain::Integer || x.fract() == 0.)
        && q.assumptions
            .get(var)
            .is_none_or(|set| plan::accepts(set, x))
}
pub(super) fn equation(e: &Expr, q: &Request, a: &mut Answer) -> Run {
    let v = a.variable.clone();
    let residual = match e {
        Expr::Equation(l, r) => Expr::Sub(l.clone(), r.clone()),
        other => other.clone(),
    };
    if let Some(p) = UniPoly::from_expr(&residual, &v) {
        return polynomial(p, &residual, q, a);
    }
    if let Some(p) = rational_numerator(&residual, &v) {
        a.step("Payda köklerini dışlayarak polinoma indirgeme");
        return polynomial(p, &residual, q, a);
    }
    if q.domain != Domain::Real {
        return Err(fail(
            Reason::UnsupportedDomain,
            "Polinom dışı denklemler gerçel alanda çözülür",
        ));
    }
    if names(&residual).is_empty() {
        return Err(fail(
            Reason::NoMethod,
            "Sabit ilişkinin doğruluğu kesinleştirilemedi",
        ));
    }
    if !q.assumptions.contains_key(&v) {
        a.step("Sembolik ters fonksiyon ve çözüm ailesi");
        if let Some(s) = rm::solve_exact::solve_by_kernel(&residual, &v) {
            let check = rm::verify::roots(e, &v, &s).map_err(checked)?;
            if matches!(
                check,
                rm::verify::Certainty::Checked | rm::verify::Certainty::Proven
            ) {
                a.success(s, Evidence::Sampled);
                a.partial(
                    Reason::IncompleteSearch,
                    "Örnekler doğrulandı, ailenin eksiksizliği kanıtlanmadı",
                );
                return Ok(());
            }
        }
    }
    a.step("Gerçel kök taraması ve özgün ifadede yerine koyma");
    for x in rm::find_roots(&residual, &v, &HashMap::new()) {
        if !x.is_finite() || !allowed(q, &v, x) {
            continue;
        }
        if let Ok(err) = verification::residual(&residual, &v, Complex::from_real(x)) {
            a.roots.push(Root {
                re: x,
                im: 0.,
                residual: err,
                exact: None,
            })
        }
    }
    if a.roots.is_empty() {
        return Err(fail(
            Reason::IncompleteSearch,
            "Sınırlı taramada doğrulanmış kök bulunamadı",
        ));
    }
    finish(a, Evidence::Sampled);
    a.partial(
        Reason::IncompleteSearch,
        "[-100,100] taraması tüm kökleri garanti etmez",
    );
    Ok(())
}
fn polynomial(mut p: UniPoly, e: &Expr, q: &Request, a: &mut Answer) -> Run {
    let v = a.variable.clone();
    a.step(format!("Rasyonel katsayılı polinom, derece {}", p.degree()));
    if p.is_zero() {
        a.success(format!("{} ∈ {:?}", v, q.domain), Evidence::Exact);
        return Ok(());
    }
    if p.degree() == 0 {
        empty(a);
        return Ok(());
    }
    if p.degree() > 64 {
        return Err(fail(
            Reason::ResourceLimit,
            "Polinom derecesi 64 sınırını aştı",
        ));
    }
    let props = q.assumptions.get(&v).map(Vec::as_slice).unwrap_or_default();
    let integer = q.domain == Domain::Integer
        || props
            .iter()
            .any(|x| matches!(x, Assumption::Odd | Assumption::Even | Assumption::Integer));
    let mut candidates = if p.degree() == 1 {
        (-p.coeffs[0] / p.coeffs[1]).into_iter().collect()
    } else {
        p.rational_roots()
    };
    candidates.sort_by(|r, s| r.to_f64().total_cmp(&s.to_f64()));
    candidates.dedup();
    for r in candidates {
        let divisor = UniPoly::from_coeffs(vec![-r, Rational::from_int(1)]);
        let degree = p.degree();
        while p.degree() > 0 {
            let Some((rest, rem)) = p.div_rem(&divisor) else {
                break;
            };
            if !rem.is_zero() {
                break;
            }
            p = rest;
        }
        if degree == p.degree() {
            continue;
        }
        let exact = rm::eval_exact_big_rational(
            e,
            &HashMap::from([(v.clone(), rm::BigRational::from_rational(r))]),
        );
        if !exact.is_some_and(|n| n.is_zero()) {
            return Err(fail(
                Reason::FailedCheck,
                "Kesin kök özgün denklemde doğrulanamadı",
            ));
        }
        a.step(format!(
            "{v}={r}, katlılık {}, kesin kalan 0",
            degree - p.degree()
        ));
        if integer && !r.is_integer() {
            continue;
        }
        if props.iter().all(|prop| match prop {
            Assumption::Positive => r.num > 0,
            Assumption::Negative => r.num < 0,
            Assumption::NonNegative => r.num >= 0,
            Assumption::NonZero => r.num != 0,
            Assumption::Even => r.num % 2 == 0,
            Assumption::Odd => r.num % 2 != 0,
            _ => true,
        }) {
            a.roots.push(Root {
                re: r.to_f64(),
                im: 0.,
                exact: Some(r.to_string()),
                residual: 0.,
            })
        }
    }
    let negative_discriminant = if p.degree() == 2 {
        let [c, b, d] = [p.coeffs[0], p.coeffs[1], p.coeffs[2]];
        let discriminant = || (b * b)? - ((Rational::from_int(4) * c)? * d)?;
        discriminant().is_some_and(|x| x.num < 0)
    } else {
        false
    };
    if p.degree() == 0 || negative_discriminant && q.domain != Domain::Complex {
        if negative_discriminant {
            a.step("Kalan ikinci derecenin diskriminantı negatif")
        }
        if a.roots.is_empty() {
            empty(a)
        } else {
            finish(a, Evidence::Exact)
        }
        return Ok(());
    }
    if integer {
        // A missing residue class rules out all integer roots, independently
        // of the rational root enumerator's divisor cutoff.
        if p.coeffs.iter().all(|r| r.is_integer())
            && [2i128, 3, 5, 7, 11, 13, 17, 19, 23].into_iter().any(|m| {
                (0..m).all(|x| {
                    p.coeffs
                        .iter()
                        .rev()
                        .fold(0, |y, c| (y * x + c.num % m) % m)
                        != 0
                })
            })
        {
            a.step("Kalan polinom bir modülde hiç sıfır olmuyor");
            if a.roots.is_empty() {
                empty(a)
            } else {
                finish(a, Evidence::Exact)
            }
            return Ok(());
        }
        if a.roots.is_empty() {
            return Err(fail(
                Reason::IncompleteSearch,
                "Tam sayı kökleri kesinleştirilemedi",
            ));
        }
        finish(a, Evidence::Exact);
        a.partial(Reason::IncompleteSearch, "Kalan çarpan çözülemedi");
        return Ok(());
    }
    let coeff: Vec<_> = p.coeffs.iter().map(|r| r.to_f64()).collect();
    a.step("Sayısal karmaşık kökler, katsayıları yeniden kurma ve yerine koyma");
    // Balance constant and leading terms before the underlying solver's
    // absolute near-zero tests. Undo this substitution before both checks.
    let leading = coeff[p.degree()];
    let scale = if coeff[0] == 0. {
        1.
    } else {
        (coeff[0] / leading).abs().powf(1. / p.degree() as f64)
    };
    let balanced: Vec<_> = coeff
        .iter()
        .enumerate()
        .map(|(i, &c)| c / leading * scale.powi(i as i32 - p.degree() as i32))
        .collect();
    if !scale.is_finite() || scale == 0. || balanced.iter().any(|v| !v.is_finite()) {
        return Err(fail(Reason::NoConvergence, "Polinom ölçeklenemedi"));
    }
    let zs: Vec<_> = rm::polynomial_roots_complex(&balanced)
        .into_iter()
        .map(|z| Complex::new(z.re * scale, z.im * scale))
        .collect();
    verification::coefficients(&coeff, &zs).map_err(checked)?;
    for z in zs {
        if q.domain != Domain::Complex && (z.im != 0. || !allowed(q, &v, z.re)) {
            continue;
        }
        let err = verification::residual(e, &v, z).map_err(checked)?;
        if !a.roots.iter().any(|r| r.re == z.re && r.im == z.im) {
            a.roots.push(Root {
                re: z.re,
                im: z.im,
                exact: None,
                residual: err,
            })
        }
    }
    if a.roots.is_empty() {
        return Err(fail(
            Reason::IncompleteSearch,
            "Seçilen alanda kök bulunamadı, yokluk kanıtlanmadı",
        ));
    }
    finish(a, Evidence::Numeric);
    Ok(())
}

/// Clear a quotient on either side. Remove every numerator factor
/// supported on a pole, including repeated factors. Keep the original
/// expression for checking roots and displaying excluded values.
fn rational_numerator(e: &Expr, v: &str) -> Option<UniPoly> {
    fn parts(e: &Expr, v: &str) -> Option<(UniPoly, UniPoly)> {
        if let Expr::Div(n, d) = e {
            let denominator = UniPoly::from_expr(d, v)?;
            if denominator.is_zero() {
                return None;
            }
            Some((UniPoly::from_expr(n, v)?, denominator))
        } else {
            Some((
                UniPoly::from_expr(e, v)?,
                UniPoly::constant(Rational::from_int(1)),
            ))
        }
    }
    let (mut p, d) = if let Expr::Sub(l, r) = e {
        let (a, b) = parts(l, v)?;
        let (c, d) = parts(r, v)?;
        (a.mul(&d)?.sub(&c.mul(&b)?)?, b.mul(&d)?)
    } else {
        parts(e, v)?
    };
    if p.degree() > 64 || d.degree() > 64 {
        return None;
    }
    while !p.is_zero() {
        let common = p.gcd(&d)?;
        if common.degree() == 0 {
            break;
        }
        let (next, rem) = p.div_rem(&common)?;
        if !rem.is_zero() || next.degree() >= p.degree() {
            return None;
        }
        p = next;
    }
    Some(p)
}
