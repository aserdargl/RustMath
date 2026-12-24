use super::*;
use rm::calculus::{LimitPoint, LimitResult};
use rm::verify::Certainty;
pub(super) fn compute(e: &Expr, q: &Request, a: &mut Answer, ctx: &AssumptionContext) -> Run {
    let v = a.variable.clone();
    match a.task {
        Task::Evaluate => scalar(e, q, a),
        Task::Simplify | Task::Derivative | Task::Integral => {
            let (answer, check) = match a.task {
                Task::Integral => {
                    a.step("İlkel fonksiyon ve ters türev denetimi");
                    let primitive = integrals::primitive(e, &v, a)?;
                    a.form = Some(SolutionForm::Closed);
                    let certainty =
                        rm::verify::antiderivative(e, &primitive, &v).map_err(checked)?;
                    (
                        primitive,
                        match certainty {
                            Certainty::Proven => Evidence::Symbolic,
                            Certainty::Checked => Evidence::Sampled,
                            _ => Evidence::Unchecked,
                        },
                    )
                }
                other => {
                    let derivative = other == Task::Derivative;
                    let f = if derivative {
                        a.step("Sembolik türev ve iki adımlı merkezî sonlu fark");
                        rm::differentiate(e, &v).map_err(missing)?
                    } else {
                        a.step("Varsayımlarla sadeleştirme ve nokta denetimi");
                        rm::simplify_with_assumptions(e, ctx)
                    };
                    let n = verification::samples(e, &f, q, &v, derivative)?;
                    a.step(format!("{n} karşılaştırma"));
                    (
                        f,
                        if n >= 3 {
                            Evidence::Sampled
                        } else {
                            Evidence::Unchecked
                        },
                    )
                }
            };
            if a.task == Task::Derivative {
                super::plan::restrictions(&answer, a)?;
            }
            let mut text = tex(&answer);
            if a.task == Task::Integral {
                text.push_str(" + C")
            }
            a.value = rm::eval(&answer, &HashMap::new())
                .ok()
                .filter(|x| x.is_finite());
            a.expression = Some(answer);
            a.success(text, check);
            if check == Evidence::Unchecked {
                a.partial(Reason::Unverified, "Bağımsız sağlama yetersiz")
            }
            Ok(())
        }
        Task::Definite => {
            let [l, h] = q
                .bounds
                .ok_or_else(|| fail(Reason::MissingParameter, "İki integral sınırı gerekli"))?;
            if l.is_nan() || h.is_nan() || l == h && l.is_infinite() {
                return Err(fail(Reason::Domain, "Geçersiz integral sınırları"));
            }
            if integrals::sine_root(e, &v, l, h, a)? || integrals::wave(e, &v, l, h, a)? {
                return Ok(());
            }
            if let Some(y) = exact::integral(e, &v, l, h) {
                a.form = Some(SolutionForm::Closed);
                a.step("Rasyonel ilkel fonksiyonun türevi ve uç değer farkı");
                exact::scalar(a, y);
                a.estimated_error = Some(0.);
                return Ok(());
            }
            a.form = Some(SolutionForm::Numerical);
            if l.is_infinite() || h.is_infinite() {
                a.step("Sonsuz uçlar için değişken dönüşümü");
            }
            a.step("Belirli integral ve bağımsız orta nokta kuralı");
            let (y, err, _) =
                rm::calculus::definite_integrate_with_error(e, &v, l, h, &HashMap::new())
                    .map_err(missing)?;
            if !y.is_finite() || !err.is_finite() {
                return Err(fail(Reason::NoConvergence, "Sonlu integral elde edilemedi"));
            }
            if let Some(expected) = checks::exponential_area(e, &v, l, h) {
                let difference = (expected - y).abs();
                if difference > err.abs() + 1e-10 * expected.abs().max(f64::MIN_POSITIVE) {
                    return Err(fail(
                        Reason::FailedCheck,
                        "Analitik üstel integral ile sonuç uyuşmadı",
                    ));
                }
                a.step("Doğrusal üstel integrali uç noktalarda taşma ve çıkarma kaybı olmadan denetlendi");
                a.value = Some(y);
                a.estimated_error = Some(err.abs().max(difference));
                a.success(y.to_string(), Evidence::Sampled);
                return checks::integral(e, &v, l, h, y, a);
            }
            let coarse = verification::integral(e, &v, l, h, 128);
            let fine = verification::integral(e, &v, l, h, 512);
            let mut evidence = Evidence::Numeric;
            if let (Some(b), Some(c)) = (coarse, fine) {
                let gap = (c - b).abs();
                if gap < 1e-4 * (1. + c.abs()) {
                    if (y - c).abs() > 2. * gap + 1e-7 * (1. + c.abs()) + err.abs() {
                        return Err(fail(Reason::FailedCheck, "Bağımsız integral uyuşmuyor"));
                    }
                    evidence = Evidence::Sampled;
                }
            }
            a.value = Some(y);
            a.estimated_error = Some(err);
            a.success(y.to_string(), evidence);
            if evidence == Evidence::Numeric {
                a.partial(Reason::Unverified, "Orta nokta denetimi kararsız")
            }
            checks::integral(e, &v, l, h, y, a)
        }
        Task::Limit => {
            let point = q
                .point
                .ok_or_else(|| fail(Reason::MissingParameter, "Limit noktası gerekli"))?;
            let at = match (point, q.direction) {
                (f64::INFINITY, Direction::Both) => LimitPoint::PosInfinity,
                (f64::NEG_INFINITY, Direction::Both) => LimitPoint::NegInfinity,
                (x, _) if !x.is_finite() => {
                    return Err(fail(Reason::Domain, "Geçersiz limit yönü veya noktası"));
                }
                (x, Direction::Both) => LimitPoint::Finite(x),
                (x, Direction::Left) => LimitPoint::Left(x),
                (x, Direction::Right) => LimitPoint::Right(x),
            };
            a.step(format!("Limit noktası: {at:?}"));
            if let Some(y) = exact::limit(e, &v, point) {
                a.step("Polinom oranında sıfır mertebeleri veya baş katsayılar");
                exact::scalar(a, y);
                return Ok(());
            }
            a.step("Sembolik limit ve yakın noktalarda kontrol");
            let mut result = rm::calculus::symbolic_limit_exact(e, &v, at);
            if matches!(result, LimitResult::Undefined(_)) {
                a.step("Sayısal limit denemesi");
                result = rm::calculus::symbolic_limit(e, &v, at);
            }
            a.value = match &result {
                LimitResult::Undefined(s) => return Err(fail(Reason::NoMethod, s)),
                LimitResult::Finite(x) => Some(*x),
                LimitResult::Symbolic(x) => rm::eval(x, &HashMap::new()).ok(),
                _ => None,
            };
            let check = rm::verify::limit(e, &v, at, &result).map_err(checked)?;
            let verified = matches!(check, Certainty::Checked | Certainty::Proven);
            a.success(
                result.to_latex(),
                if verified {
                    Evidence::Sampled
                } else {
                    Evidence::Unchecked
                },
            );
            if !verified {
                a.partial(Reason::Unverified, "Limit sağlanamadı")
            }
            Ok(())
        }
        Task::GlobalMinimize | Task::Maximize => global(e, q, a),
        Task::Minimize => {
            let [l, h] = bounds(q)?;
            if l >= h || !(h - l).is_finite() {
                return Err(fail(Reason::Domain, "Sonlu ve artan sınırlar gerekli"));
            }
            a.step("Beş başlangıçlı L-BFGS ve komşuluk kontrolü");
            let derivative = rm::differentiate(e, &v).map_err(missing)?;
            let eval = |x: f64| rm::eval(e, &HashMap::from([(v.clone(), x)]));
            let opts = rm::OptimizeOptions {
                bounds: vec![(l, h)],
                ..Default::default()
            };
            let m = (0..=4)
                .filter_map(|i| {
                    let x = l + (h - l) * (i as f64 / 4.);
                    rm::minimize(
                        |p| {
                            let d = rm::eval(&derivative, &HashMap::from([(v.clone(), p[0])]))?;
                            Ok((eval(p[0])?, vec![d]))
                        },
                        &[x],
                        &opts,
                    )
                    .ok()
                    .filter(|m| m.converged())
                })
                .min_by(|a, b| a.value.total_cmp(&b.value))
                .ok_or_else(|| fail(Reason::NoConvergence, "Yerel yöntem yakınsamadı"))?;
            let x = m.x[0];
            let delta = 1e-4 * (h - l);
            for t in [(x - delta).max(l), (x + delta).min(h)] {
                if eval(t).map_err(checked)? < m.value - 1e-10 * (1. + m.value.abs()) {
                    return Err(fail(Reason::FailedCheck, "Komşu değer daha küçük"));
                }
            }
            a.value = Some(m.value);
            a.success(format!("{v} = {x}, f = {}", m.value), Evidence::Sampled);
            a.partial(
                Reason::IncompleteSearch,
                "Yerel minimum adayı, küresellik kanıtlanmadı",
            );
            Ok(())
        }
        _ => Err(fail(Reason::UnsupportedForm, "İşlem desteklenmiyor")),
    }
}
fn bounds(q: &Request) -> Run<[f64; 2]> {
    q.bounds
        .filter(|b| b.iter().all(|x| x.is_finite()))
        .ok_or_else(|| fail(Reason::MissingParameter, "İki sonlu sınır gerekli"))
}
fn scalar(e: &Expr, q: &Request, a: &mut Answer) -> Run {
    if q.digits > 1000 {
        return Err(fail(Reason::ResourceLimit, "En çok 1000 basamak"));
    }
    let env = HashMap::new();

    let vars = q
        .bindings
        .iter()
        .map(|(k, x)| (k.clone(), x.to_string()))
        .collect();
    // Preserve decimal literals, even when the display AST uses binary floats.
    if !q.input.contains(['.', 'e', 'E'])
        && q.bindings.is_empty()
        && let Some(r) = rm::eval_exact_big_rational(e, &HashMap::new())
    {
        a.step("Kesin rasyonel aritmetik");
        a.value = Some(r.to_f64()).filter(|x| x.is_finite());
        a.success(r.to_string(), Evidence::Exact);
        return Ok(());
    }
    a.step("Aralıkla yuvarlama denetimi");
    if let Ok(text) =
        rm::evaluate_decimal_certified(&q.input, &vars, q.digits, rm::Rounding::HalfEven)
    {
        a.value = text.parse::<f64>().ok().filter(|x| x.is_finite());
        a.success(text, Evidence::Certified);
        return Ok(());
    }
    a.step("Yaklaşık değerlendirme");
    let x = rm::eval_accurate(e, &env).map_err(missing)?;
    a.value = Some(x);
    a.success(x.to_string(), Evidence::Numeric);
    a.partial(Reason::Unverified, "Yuvarlama doğrulanamadı");
    Ok(())
}

// Compare endpoints and all stationary points only after proving completeness.
fn exact_extremum(
    e: &Expr,
    var: &str,
    l: f64,
    h: f64,
    max: bool,
) -> Option<(rm::Rational, rm::Rational)> {
    use rm::Rational as R;
    let p = rm::poly::UniPoly::from_expr(e, var)?;
    if p.degree() > 13 {
        return None;
    }
    let (lo, hi) = (R::from_f64_exact(l)?, R::from_f64_exact(h)?);
    let mut points = vec![lo, hi];
    if p.degree() > 2 {
        points.extend(exact::critical(&p, l, h)?);
    }
    if p.degree() == 2 {
        let x = (-p.coeffs[1] / (R::from_int(2) * p.coeffs[2])?)?;
        if (lo..=hi).contains(&x) {
            points.push(x);
        }
    }
    let mut best = (lo, p.eval_rational(lo)?);
    for x in points {
        let y = p.eval_rational(x)?;
        if if max { y > best.1 } else { y < best.1 } {
            best = (x, y);
        }
    }
    Some(best)
}
fn global(e: &Expr, q: &Request, a: &mut Answer) -> Run {
    let [l, h] = bounds(q)?;
    if l >= h || !(h - l).is_finite() {
        return Err(fail(Reason::Domain, "Sonlu ve artan sınırlar gerekli"));
    }
    let v = a.variable.clone();
    let max = q.task == Task::Maximize;
    if let Some((x, y)) = exact_extremum(e, &v, l, h, max) {
        a.step("Uç noktalar ve tüm durağan noktaların kesin karşılaştırması");
        a.value = Some(y.to_f64());
        a.assignments.insert(v.clone(), x.to_string());
        a.success(format!("{v} = {x}, f = {y}"), Evidence::Exact);
        return Ok(());
    }
    a.step("Diferansiyel evrim, uç noktalar ve aralık daraltma");
    let sign = if max { -1. } else { 1. };
    let eval = |x: f64| {
        rm::eval(e, &HashMap::from([(v.clone(), x)]))
            .ok()
            .filter(|y| y.is_finite())
            .map_or(f64::INFINITY, |y| sign * y)
    };
    let result = rm::search::differential_evolution(|x| eval(x[0]), &[(l, h)], 36, 90, 42);
    let mut candidates = checks::extrema(e, &v, l, h, max, a).unwrap_or_else(|| vec![l, h]);
    candidates.push(l.midpoint(h));
    if let Ok(m) = result {
        candidates.push(m.x[0]);
    }
    let (mut x, mut y) = candidates
        .into_iter()
        .map(|x| (x, eval(x)))
        .filter(|(_, y)| y.is_finite())
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .ok_or_else(|| fail(Reason::NoConvergence, "Sonlu aday bulunamadı"))?;
    let mut step = (h - l) / 128.;
    for _ in 0..48 {
        for t in [(x - step).max(l), (x + step).min(h)] {
            let z = eval(t);
            if z < y {
                x = t;
                y = z;
            }
        }
        step *= 0.5;
    }
    if let Some([lo, hi]) = a.enclosure {
        let tol = 1e-9 * (1. + y.abs());
        if sign * y < lo - tol || sign * y > hi + tol {
            return Err(fail(
                Reason::FailedCheck,
                "Aday durağan nokta sınırları dışında",
            ));
        }
    }
    a.value = Some(sign * y);
    a.assignments.insert(v.clone(), x.to_string());
    a.success(format!("{v} ≈ {x}, f ≈ {}", sign * y), Evidence::Numeric);
    a.partial(
        Reason::IncompleteSearch,
        "Küresel arama adayı, optimum olduğu kanıtlanmadı",
    );
    Ok(())
}
