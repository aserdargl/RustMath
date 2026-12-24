//! Algebra, interval sets, quantities and Cartesian fields.
use super::*;
use Task::*;

pub(super) fn algebra(q: &Request, a: &mut Answer, e: &Expr) -> Run {
    if q.task == Factor && names(e).is_empty() {
        let n = rm::eval_exact_big_rational(e, &HashMap::new())
            .filter(|r| r.is_integer())
            .ok_or_else(|| {
                fail(
                    Reason::UnsupportedForm,
                    "Sabit çarpan ayrımı için tam sayı gerekli",
                )
            })?
            .num;
        if n.is_zero() {
            return Err(fail(Reason::Domain, "Sıfırın asal çarpan ayrımı yok"));
        }
        a.step("Tam sayının asal çarpanları");
        a.success(
            rm::format_factorization_latex(&n).map_err(missing)?,
            Evidence::Exact,
        );
        return Ok(());
    }
    let result = match q.task {
        Factor => rm::algebra::factor_full(e),
        Expand => rm::poly::MultiPoly::from_expr(e).map(|p| p.to_expr()),
        Apart => rm::algebra::apart(e, &a.variable),
        _ => unreachable!(),
    }
    .ok_or_else(|| {
        fail(
            Reason::UnsupportedForm,
            "Bu dönüşüm için uygun polinom veya rasyonel ifade gerekli",
        )
    })?;
    a.step("Pay ve paydaların çapraz çarpımlarını katsayı bazında karşılaştırma");
    match rm::algebra::rational_identity(e, &result) {
        Some(true) => a.success(tex(&result), Evidence::Symbolic),
        Some(false) => return Err(checked("Dönüşüm özgün ifadeyle uyuşmuyor".into())),
        None => {
            a.success(tex(&result), Evidence::Unchecked);
            a.partial(Reason::Unverified, "Katsayı eşitliği doğrulanamadı");
        }
    }
    a.expression = Some(result);
    Ok(())
}

pub(super) fn physical_or_set(q: &Request, a: &mut Answer) -> Run {
    if q.task == Sets {
        a.step("Küme işlemlerini ve aralık uçlarını değerlendirme");
        let result = rm::sets::evaluate_set_latex(&q.input).map_err(|s| fail(Reason::Syntax, s))?;
        a.success(result, Evidence::Symbolic);
    } else {
        a.step("Birim boyutlarını ve sıcaklık türlerini denetleme");
        let mut quantity = rm::eval_quantity_text(&q.input, &HashMap::new())
            .map_err(|s| fail(Reason::Domain, s))?;
        if rm::units::split_conversion(&q.input).is_none() {
            quantity.display_unit = None;
        }
        let (value, unit) = quantity.shown();
        if !value.is_finite() || !quantity.si_value.is_finite() {
            return Err(fail(Reason::Domain, "Sonlu büyüklük gerekli"));
        }
        a.value = Some(value);
        a.unit = Some(unit);
        a.success(quantity.format_pretty(), Evidence::Numeric);
    }
    Ok(())
}

pub(super) fn vector(q: &Request, a: &mut Answer, es: &[Expr]) -> Run {
    let vars: Vec<_> = q.variables.iter().map(String::as_str).collect();
    let result = match q.task {
        Divergence => vec![rm::calculus::divergence(es, &vars).map_err(missing)?],
        Curl => rm::calculus::curl(es, &vars).map_err(missing)?,
        Laplacian => vec![rm::calculus::laplacian(&es[0], &vars).map_err(missing)?],
        _ => unreachable!(),
    };
    a.step("Kartezyen alanda iki adım genişliğiyle sonlu fark denetimi");
    let mut count = 0;
    let all: BTreeSet<_> = es
        .iter()
        .flat_map(names)
        .chain(q.variables.iter().cloned())
        .collect();
    for t in [-2.1, -0.6, 0.25, 0.8, 1.6, 2.3] {
        let env: HashMap<_, _> = all
            .iter()
            .enumerate()
            .map(|(i, k)| (k.clone(), t + 0.17 * i as f64))
            .collect();
        // Large constant offsets can erase the differences at a fixed step.
        // Increase the step only when the roundoff estimate requires it.
        let Some((coarse, fine)) = [0.001, 0.01, 0.1, 1., 10.].into_iter().find_map(|h| {
            Some((
                differences(q, es, &env, h)?,
                differences(q, es, &env, h / 2.)?,
            ))
        }) else {
            continue;
        };
        let mut stable = true;
        for ((r, l), h) in result.iter().zip(coarse).zip(fine) {
            let Ok(y) = rm::eval(r, &env) else {
                stable = false;
                break;
            };
            let tol = 1e-5 * (1. + h.abs());
            if ![l, h, y].iter().all(|x| x.is_finite()) || (l - h).abs() > tol {
                stable = false;
                break;
            }
            if (y - h).abs() > 4. * tol {
                return Err(checked("Vektör işlemi sonlu farkla uyuşmuyor".into()));
            }
        }
        count += usize::from(stable);
    }
    let output = if q.task == Curl {
        a.components = result.iter().map(|e| vec![tex(e)]).collect();
        rm::calculus::gradient_to_latex(&result)
    } else {
        a.expression = Some(result[0].clone());
        tex(&result[0])
    };
    a.success(
        output,
        if count >= 3 {
            Evidence::Sampled
        } else {
            Evidence::Unchecked
        },
    );
    if count < 3 {
        a.partial(Reason::Unverified, "Yeterli kararlı örnek bulunamadı");
    }
    Ok(())
}

fn differences(q: &Request, es: &[Expr], env: &HashMap<String, f64>, h: f64) -> Option<Vec<f64>> {
    let d = |i: usize, j: usize| {
        let v = &q.variables[j];
        let mut point = env.clone();
        *point.get_mut(v)? += h;
        let hi = rm::eval(&es[i], &point).ok()?;
        *point.get_mut(v)? = env[v] - h;
        let lo = rm::eval(&es[i], &point).ok()?;
        let (value, scale) = if q.task == Laplacian {
            let mid = rm::eval(&es[i], env).ok()?;
            (
                ((hi - mid) + (lo - mid)) / (h * h),
                (hi.abs() + lo.abs() + 2. * mid.abs()) / (h * h),
            )
        } else {
            ((hi - lo) / (2. * h), (hi.abs() + lo.abs()) / (2. * h))
        };
        (8. * f64::EPSILON * scale <= 1e-5 * (1. + value.abs())).then_some(value)
    };
    if q.task == Curl {
        return Some(vec![
            d(2, 1)? - d(1, 2)?,
            d(0, 2)? - d(2, 0)?,
            d(1, 0)? - d(0, 1)?,
        ]);
    }
    let mut sum = 0.;
    for i in 0..q.variables.len() {
        sum += d(if q.task == Laplacian { 0 } else { i }, i)?;
    }
    Some(vec![sum])
}

/// Keep the coordinate convention of the core nabla tool.
pub(super) fn nabla(q: &Request, a: &mut Answer) -> Run {
    let (op, system) = q.input.split_once(';').unwrap_or((&q.input, "cartesian"));
    let coordinates =
        rm::fields::Coordinates::parse(system).map_err(|s| fail(Reason::Syntax, s))?;
    let result = coordinates
        .evaluate(op)
        .map_err(|s| fail(Reason::Syntax, s))?;
    a.variables = coordinates.names.into();
    if a.variables[0] == "r" {
        a.condition("r > 0".into());
        if a.variables[2] == "φ" {
            a.condition("0 < θ < π".into());
        }
    }
    a.step(format!(
        "Ortogonel koordinat ölçekleri ({})",
        a.variables.join(", ")
    ));
    a.success(result, Evidence::Symbolic);
    Ok(())
}
