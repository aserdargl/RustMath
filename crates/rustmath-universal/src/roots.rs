use super::*;
use rm::{Complex, Rational, poly::UniPoly};

fn empty(a: &mut Answer) {
    a.success("∅".into(), Evidence::Exact);
    a.status = Status::NoSolution;
}
pub(super) fn finish(a: &mut Answer, evidence: Evidence) {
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
    if names(e).iter().any(|v| v != &a.variable) {
        return parameters(e, q, a);
    }
    let Some([lo, hi]) = q.bounds else {
        return unrestricted(e, q, a);
    };
    if q.domain == Domain::Complex
        || !lo.is_finite()
        || !hi.is_finite()
        || lo >= hi
        || !(hi - lo).is_finite()
    {
        return Err(fail(
            Reason::Domain,
            "Kök aralığı sonlu ve artan olmalı, karmaşık alan kullanılamaz",
        ));
    }
    a.condition(format!("{lo} ≤ {} ≤ {hi}", a.variable));
    unrestricted(e, q, a)?;
    if !a.roots.is_empty() {
        a.roots.retain(|r| (lo..=hi).contains(&r.re));
        if a.roots.is_empty() {
            if a.evidence == Evidence::Exact && a.status == Status::Solved {
                empty(a);
            } else {
                return Err(fail(
                    Reason::IncompleteSearch,
                    "Aralıkta doğrulanmış kök bulunamadı",
                ));
            }
        } else {
            let status = a.status;
            finish(a, a.evidence);
            a.status = status;
        }
    } else if a.status == Status::Solved {
        a.result = format!("{} ∈ [{lo}, {hi}] ∩ {:?}", a.variable, q.domain);
    }
    Ok(())
}

fn parameters(e: &Expr, q: &Request, a: &mut Answer) -> Run {
    use rm::poly::MultiPoly;
    if q.domain == Domain::Integer || q.bounds.is_some() || q.assumptions.contains_key(&a.variable)
    {
        return Err(fail(
            Reason::UnsupportedDomain,
            "Parametreli denklem için sınırsız gerçel veya karmaşık bilinmeyen gerekli",
        ));
    }
    let diff = match e {
        Expr::Equation(l, r) => Expr::Sub(l.clone(), r.clone()),
        _ => e.clone(),
    };
    let p = MultiPoly::from_expr(&diff)
        .ok_or_else(|| fail(Reason::UnsupportedForm, "Polinom katsayıları gerekli"))?;
    let x = &a.variable.clone();
    let field = if q.domain == Domain::Complex {
        "C"
    } else {
        "R"
    };
    let degree = p
        .terms
        .keys()
        .filter_map(|t| t.get(x))
        .copied()
        .max()
        .unwrap_or(0);
    if degree > 2
        && p.terms
            .keys()
            .all(|t| t.get(x).is_none_or(|&k| k == degree))
    {
        let (mut lead, mut constant) = (MultiPoly::zero(), MultiPoly::zero());
        for (mut term, k) in p.terms {
            if term.remove(x).is_some() {
                lead.terms.insert(term, k);
            } else {
                constant.terms.insert(term, k);
            }
        }
        let (d, c) = (tex(&lead.to_expr()), tex(&constant.to_expr()));
        let used = names(e);
        let t = if used.contains("t") { r"\tau_{0}" } else { "t" };
        let k = if used.contains("k") { r"k_{0}" } else { "k" };
        let roots = if q.domain == Domain::Complex {
            format!(
                r"{t}=0:\ {x}=0;\quad {t}\ne 0:\ {x}=|{t}|^{{1/{degree}}}\exp(i(\arg {t}+2{k}\pi)/{degree}),\ {k}=0,\ldots,{}",
                degree - 1
            )
        } else if degree % 2 == 0 {
            format!(r"{t}\ge 0:\ {x}=\pm\sqrt[{degree}]{{{t}}};\quad {t}<0:\ \emptyset")
        } else {
            format!(r"{x}=\sqrt[{degree}]{{{t}}}")
        };
        a.step(format!(
            "Derece {degree}: baş katsayı sıfırsa sabit denklemi incele"
        ));
        a.step(format!(
            "{x}^{degree}={t} için {field} alanındaki dalları ayır"
        ));
        let zero_case = if lead.terms.keys().all(|m| m.is_empty()) {
            String::new()
        } else {
            let result = if constant.terms.is_empty() {
                format!(r"{d}=0:\ {x}\in\mathbb{{{field}}}")
            } else if constant.terms.keys().all(|m| m.is_empty()) {
                format!(r"{d}=0:\ \emptyset")
            } else {
                format!(
                    r"{d}=0,\ {c}=0:\ {x}\in\mathbb{{{field}}};\quad {d}=0,\ {c}\ne 0:\ \emptyset"
                )
            };
            format!(r"{result};\quad {d}\ne 0,\ ")
        };
        a.success(
            format!(r"{zero_case}{t}=-\frac{{{c}}}{{{d}}}:\ {roots}"),
            Evidence::Symbolic,
        );
        return Ok(());
    }
    let mut coeff = [MultiPoly::zero(), MultiPoly::zero(), MultiPoly::zero()];
    for (mut term, k) in p.terms {
        let degree = term.remove(x).unwrap_or(0) as usize;
        let c = coeff.get_mut(degree).ok_or_else(|| {
            fail(
                Reason::UnsupportedForm,
                "Genel parametreli polinomlarda derece en çok iki olabilir. Daha yüksek derecede yalnız baş terim ve sabit terim desteklenir",
            )
        })?;
        c.terms.insert(term, k);
    }
    let [constant_c, constant_b, constant_d] = coeff
        .each_ref()
        .map(|p| p.terms.keys().all(|m| m.is_empty()));
    let [zero_c, zero_b, zero_d] = coeff.each_ref().map(|p| p.terms.is_empty());
    let [c, b, d] = coeff.map(|p| tex(&p.to_expr()));
    let mut rows = Vec::new();
    let mut guard = String::new();
    if !zero_d {
        let delta = format!(r"({b})^2-4({d})({c})");
        let lead = if constant_d {
            String::new()
        } else {
            format!(r"{d}\ne 0,\ ")
        };
        rows.push(format!(r"\Delta={delta}"));
        let delta_guard = if q.domain == Domain::Complex {
            ""
        } else {
            r"\Delta\ge 0:\ "
        };
        rows.push(format!(
            r"{lead}{delta_guard}{x}=\frac{{-({b})\pm\sqrt{{\Delta}}}}{{2({d})}}"
        ));
        if q.domain == Domain::Real {
            rows.push(format!(r"{lead}\Delta<0:\ \emptyset"));
        }
        guard = format!(r"{d}=0,\ ");
    }
    if zero_d || !constant_d {
        if !zero_b {
            let lead = if constant_b {
                String::new()
            } else {
                format!(r"{b}\ne 0:\ ")
            };
            rows.push(format!(r"{guard}{lead}{x}=\frac{{-({c})}}{{{b}}}"));
            guard.push_str(&format!(r"{b}=0,\ "));
        }
        if zero_b || !constant_b {
            if constant_c {
                let result = if zero_c {
                    format!(r"{x}\in\mathbb{{{field}}}")
                } else {
                    r"\emptyset".to_string()
                };
                rows.push(format!("{guard}{result}"));
            } else {
                rows.push(format!(r"{guard}{c}=0:\ {x}\in\mathbb{{{field}}}"));
                rows.push(format!(r"{guard}{c}\ne 0:\ \emptyset"));
            }
        }
    }
    a.step("Katsayılara ayırma, diskriminant ve derece düşmesi");
    a.success(rows.join(r";\quad "), Evidence::Symbolic);
    Ok(())
}

fn unrestricted(e: &Expr, q: &Request, a: &mut Answer) -> Run {
    let v = a.variable.clone();
    let residual = match e {
        Expr::Equation(l, r) => Expr::Sub(l.clone(), r.clone()),
        other => other.clone(),
    };
    if let Some(p) = exact::univariate(&residual, &v) {
        return polynomial(p, &residual, q, a);
    }
    if let Some(p) = rational_numerator(&residual, &v) {
        a.step("Payda köklerini dışlayarak polinoma indirgeme");
        return polynomial(p, &residual, q, a);
    }
    if branches::solve(e, q, a).is_some() {
        return Ok(());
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
    if q.bounds.is_none() && !q.assumptions.contains_key(&v) {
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
    let candidates = if let Some([lo, hi]) = q.bounds {
        // Map the core search grid [-100,100] onto the requested interval.
        let mid = lo.midpoint(hi);
        let scale = (hi - lo) / 200.;
        let mapped = Expr::Add(
            Box::new(Expr::Num(mid)),
            Box::new(Expr::Mul(
                Box::new(Expr::Num(scale)),
                Box::new(Expr::Var(v.clone())),
            )),
        );
        let transformed = rm::calculus::substitute(&residual, &v, &mapped);
        let mut xs: Vec<_> = rm::find_roots(&transformed, &v, &HashMap::new())
            .into_iter()
            .map(|t| scale.mul_add(t, mid))
            .filter(|x| (lo..=hi).contains(x))
            .collect();
        for x in [lo, hi] {
            if rm::eval(&residual, &HashMap::from([(v.clone(), x)])) == Ok(0.) {
                xs.push(x);
            }
        }
        xs.sort_by(f64::total_cmp);
        xs.dedup_by(|a, b| (*a - *b).abs() <= 8. * f64::EPSILON * a.abs().max(b.abs()));
        xs
    } else {
        rm::find_roots(&residual, &v, &HashMap::new())
    };
    for x in candidates {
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
        "Sayısal tarama tüm kökleri garanti etmez",
    );
    Ok(())
}
fn polynomial(mut p: UniPoly, e: &Expr, q: &Request, a: &mut Answer) -> Run {
    let v = a.variable.clone();
    a.step(format!("Rasyonel katsayılı polinom, derece {}", p.degree()));
    match p.coeffs.as_slice() {
        [c, b] => a.step(format!("({b})·{v} + ({c}) = 0 ⇒ {v} = −({c})/({b})")),
        [c, b, d] => {
            a.step(format!("Δ = ({b})² − 4·({d})·({c})"));
            a.step(format!("{v} = (−({b}) ± √Δ)/(2·({d}))"));
        }
        _ => {}
    }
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
    // Repeated irrational roots destabilize simultaneous floating point iteration.
    // The API returns distinct roots, so iterate on the square-free part.
    if p.degree() <= 12
        && let Some(d) = p.derivative()
        && let Some(gcd) = p.gcd(&d)
        && gcd.degree() > 0
        && let Some((square, rem)) = p.div_rem(&gcd)
        && rem.is_zero()
    {
        a.step("Sayısal aramadan önce katlı çarpanları ayırma");
        p = square;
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
    let zs: Vec<_> = if let Some(pair) = p.quadratic_roots() {
        a.step("Diskriminantı büyük rasyonellerle hesapla, gerçek köklerde Vieta çarpımını kullan");
        pair.to_vec()
    } else {
        rm::polynomial_roots_complex(&balanced)
            .into_iter()
            .map(|z| Complex::new(z.re * scale, z.im * scale))
            .collect()
    };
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
