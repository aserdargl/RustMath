//! Symbolic random variables, numerical distributions and sample statistics.
use super::*;
use Task::*;
use rm::{hypothesis as hyp, stats as st};

pub(super) fn operation(name: &str) -> Option<Task> {
    match name {
        "normal_pdf" | "normal_cdf" | "normal_quantile" | "binomial_pmf" | "binomial_cdf"
        | "poisson_pmf" | "poisson_cdf" | "chi2_pdf" | "student_t_pdf" | "t_two_sided"
        | "f_upper" | "chi2_upper" | "t_critical" => Some(Probability),
        "mean" | "median" | "variance" | "sample_variance" | "std_dev" | "sample_std_dev"
        | "covariance" | "sample_covariance" | "correlation" | "linear_regression"
        | "t_one_sample" | "t_two_sample" | "t_paired" | "z_test" | "f_test" | "chi2_fit"
        | "anova" | "ks_normal" | "chi2_independence" => Some(Statistics),
        _ => None,
    }
}

fn invalid() -> Fault {
    fail(
        Reason::Domain,
        "Dağılım parametreleri veya örneklem geçersiz",
    )
}
fn number(s: &str) -> Run<f64> {
    s.trim()
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| fail(Reason::Syntax, "Sonlu sayı bekleniyor"))
}
fn list(s: &str) -> Run<Vec<f64>> {
    let body = s
        .strip_prefix('[')
        .and_then(|x| x.strip_suffix(']'))
        .ok_or_else(|| fail(Reason::Syntax, "Köşeli parantez içinde veri dizisi gerekli"))?;
    body.split(',').map(number).collect()
}
fn scalar(a: &mut Answer, y: f64) -> Run {
    if !y.is_finite() {
        return Err(invalid());
    }
    a.value = Some(y);
    a.success(y.to_string(), Evidence::Numeric);
    Ok(())
}
fn probability(name: &str, args: &[&str], a: &mut Answer) -> Run {
    let values = args.iter().map(|s| number(s)).collect::<Run<Vec<_>>>()?;
    let count = |x: f64| {
        if x.fract() == 0. && (0.0..=9_007_199_254_740_991.).contains(&x) {
            Ok(x as u64)
        } else {
            Err(invalid())
        }
    };
    let y = match (name, values.as_slice()) {
        ("normal_pdf", [x, m, s]) if *s > 0. => st::normal_pdf(*x, *m, *s),
        ("normal_cdf", [x, m, s]) if *s > 0. => st::normal_cdf(*x, *m, *s),
        ("normal_quantile", [p, m, s]) if *s > 0. && *p > 0. && *p < 1. => {
            st::normal_quantile(*p, *m, *s)
        }
        ("binomial_pmf" | "binomial_cdf", [k, n, p]) if (0.0..=1.).contains(p) => {
            let (k, n) = (count(*k)?, count(*n)?);
            if name == "binomial_cdf" {
                st::binomial_cdf(k, n, *p)
            } else {
                st::binomial_pmf(k, n, *p)
            }
        }
        ("poisson_pmf", [k, l]) if *l >= 0. => st::poisson_pmf(count(*k)?, *l),
        ("poisson_cdf", [k, l]) if *l >= 0. => st::poisson_cdf(count(*k)?, *l),
        ("chi2_pdf", [x, d]) if *d > 0. => {
            if *x == 0. && *d < 2. {
                return Err(invalid());
            }
            if *x == 0. && *d == 2. {
                0.5
            } else {
                st::chi2_pdf(*x, *d)
            }
        }
        ("student_t_pdf", [x, d]) if *d > 0. => st::student_t_pdf(*x, *d),
        ("t_critical", [alpha, d]) if *alpha > 0. && *alpha < 1. && *d > 0. => {
            hyp::t_critical(*alpha, *d).map_err(missing)?
        }
        ("t_two_sided", [x, d]) if *d > 0. => hyp::t_two_sided(*x, *d).map_err(missing)?,
        ("f_upper", [x, d, f]) if *d > 0. && *f > 0. => {
            hyp::f_upper(*x, *d, *f).map_err(missing)?
        }
        ("chi2_upper", [x, d]) if *d > 0. => hyp::chi2_upper(*x, *d).map_err(missing)?,
        _ => return Err(invalid()),
    };
    let y = if name.ends_with("_pdf") || matches!(name, "normal_quantile" | "t_critical") {
        y
    } else {
        if !(-1e-10..=1. + 1e-10).contains(&y) {
            return Err(checked("Olasılık [0,1] dışında".into()));
        }
        y.clamp(0., 1.)
    };
    scalar(a, y)
}

fn fields(a: &mut Answer, values: &[(&str, f64)]) -> Run {
    if values.iter().any(|(_, v)| !v.is_finite()) {
        return Err(invalid());
    }
    let mut parts = vec![];
    for &(key, v) in values {
        a.assignments.insert(key.into(), v.to_string());
        parts.push(format!("{key} = {v}"));
    }
    a.success(parts.join(", "), Evidence::Numeric);
    Ok(())
}
fn statistics(name: &str, args: &[&str], a: &mut Answer) -> Run {
    let sample = name.starts_with("sample_");
    if matches!(
        name,
        "variance"
            | "sample_variance"
            | "std_dev"
            | "sample_std_dev"
            | "covariance"
            | "sample_covariance"
    ) {
        a.step(if sample {
            "Örneklem böleni n−1"
        } else {
            "Anakütle böleni n"
        });
    }
    let xs = if args[0].starts_with('[') {
        list(args[0])?
    } else {
        args.iter().map(|s| number(s)).collect::<Run<Vec<_>>>()?
    };
    let single = !args[0].starts_with('[') || args.len() == 1;
    let y = match name {
        "mean" if single => st::mean(&xs),
        "median" if single => st::median(&xs),
        "variance" | "sample_variance" if single => st::variance(&xs, sample),
        "std_dev" | "sample_std_dev" if single => st::std_dev(&xs, sample),
        "covariance" | "sample_covariance" | "correlation" | "linear_regression"
            if args.len() == 2 =>
        {
            let ys = list(args[1])?;
            match name {
                "linear_regression" => {
                    let r = st::linear_regression(&xs, &ys).ok_or_else(invalid)?;
                    return fields(
                        a,
                        &[
                            ("slope", r.slope),
                            ("intercept", r.intercept),
                            ("r_squared", r.r_squared),
                        ],
                    );
                }
                "correlation" => st::correlation(&xs, &ys),
                _ => st::covariance(&xs, &ys, sample),
            }
        }
        _ => {
            if !args[0].starts_with('[') {
                return Err(invalid());
            }
            let test = match (name, args) {
                ("t_one_sample", [_, mu]) => hyp::t_one_sample(&xs, number(mu)?),
                ("t_two_sample", [_, ys]) => hyp::t_two_sample(&xs, &list(ys)?),
                ("t_paired", [_, ys]) => hyp::t_paired(&xs, &list(ys)?),
                ("z_test", [_, mu, s]) => hyp::z_test(&xs, number(mu)?, number(s)?),
                ("f_test", [_, ys]) => hyp::f_test(&xs, &list(ys)?),
                ("chi2_fit", [_, ys]) => hyp::chi2_fit(&xs, &list(ys)?),
                ("ks_normal", [_, mu, s]) => hyp::ks_normal(&xs, number(mu)?, number(s)?),
                ("anova" | "chi2_independence", _) => {
                    let rows = args.iter().map(|s| list(s)).collect::<Run<Vec<_>>>()?;
                    if name == "anova" {
                        hyp::anova(&rows)
                    } else {
                        hyp::chi2_independence(&rows)
                    }
                }
                _ => return Err(invalid()),
            }
            .map_err(|s| fail(Reason::Domain, s))?;
            if !(0.0..=1.).contains(&test.p_value) {
                return Err(invalid());
            }
            let mut values = vec![("statistic", test.statistic), ("p_value", test.p_value)];
            values.extend(["df", "df2"].into_iter().zip(test.df));
            if let Some((lo, hi)) = test.interval {
                values.extend([("ci95_low", lo), ("ci95_high", hi)]);
            }
            a.step(test.name);
            return fields(a, &values);
        }
    };
    scalar(a, y.ok_or_else(invalid)?)
}
pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    let (name, body) = q
        .input
        .trim()
        .strip_suffix(')')
        .and_then(|s| s.split_once('('))
        .ok_or_else(invalid)?;
    let name = name.trim();
    if operation(name) != Some(q.task) {
        return Err(fail(Reason::UnsupportedForm, "İşlem bu gruba ait değil"));
    }
    let args = plan::arguments(body)?;
    a.step(format!("{name} için parametre ve sonlu değer denetimi"));
    if q.task == Probability {
        probability(name, &args, a)
    } else {
        statistics(name, &args, a)
    }
}

pub(super) fn random(q: &Request, a: &mut Answer) -> Run {
    let mut parts = q.input.split(';').map(str::trim);
    let query = parts.next_back().unwrap_or_default();
    let laws: Vec<_> = parts.collect();
    if laws.is_empty() || query.contains('~') || query.is_empty() {
        return Err(fail(Reason::Syntax, "Dağılım ve bir soru gerekli"));
    }
    let mut names = BTreeSet::new();
    for law in &laws {
        let (key, _) = law.split_once('~').ok_or_else(invalid)?;
        let key = key.trim();
        if !key.starts_with(char::is_alphabetic)
            || !key.chars().all(char::is_alphanumeric)
            || matches!(key, "pi" | "π" | "e")
            || !names.insert(key)
        {
            return Err(fail(
                Reason::Syntax,
                "Rastgele değişken adları geçerli ve farklı olmalı",
            ));
        }
    }
    let model = rm::random_variables::Model::new(&laws).map_err(|s| fail(Reason::Domain, s))?;
    let result = model.answer(query).map_err(missing)?;
    a.variables = names.into_iter().map(String::from).collect();
    if laws.len() > 1 {
        a.condition("Rastgele değişkenler bağımsız".into());
    }
    for law in laws {
        a.condition(law.into());
    }
    a.step("Dağılım modelinden moment veya olasılık hesabı");
    let evidence = if result.starts_with(r"\approx") {
        Evidence::Numeric
    } else {
        Evidence::Symbolic
    };
    a.success(result, evidence);
    Ok(())
}
