//! Random variables with symbolic parameters: moments, probabilities, densities and
//! generating functions of functions of independent variables.
use std::collections::{BTreeMap, HashMap};

use crate::build::{add, call, div, free_vars, mul, n, neg, parse, pow, sub, v};
use crate::calculus::substitute;
use crate::cas::{Expr, differentiate, eval, simplify};

#[derive(Debug, Clone)]
pub struct Distribution {
    kind: &'static str,
    p: Vec<Expr>,
}

/// `(names, parameter count, kind)`
const KINDS: &[(&[&str], usize, &str)] = &[
    (&["normal", "n"], 2, "normal"),
    (&["exponential", "exp"], 1, "exponential"),
    (&["uniform", "u"], 2, "uniform"),
    (&["gamma"], 2, "gamma"),
    (&["beta"], 2, "beta"),
    (&["chi2", "chisquare"], 1, "chi2"),
    (&["student", "t"], 1, "student"),
    (&["f"], 2, "f"),
    (&["weibull"], 2, "weibull"),
    (&["lognormal"], 2, "lognormal"),
    (&["cauchy"], 2, "cauchy"),
    (&["poisson"], 1, "poisson"),
    (&["binomial", "bin"], 2, "binomial"),
    (&["geometric", "geom"], 1, "geometric"),
];

fn multi(name: &str, args: Vec<Expr>) -> Expr {
    Expr::CallMulti(name.into(), args)
}
fn exp(e: Expr) -> Expr {
    pow(v("e"), e)
}
fn half(e: Expr) -> Expr {
    div(e, n(2.0))
}
/// Stirling numbers of the second kind `S(k, j)`.
fn stirling(k: usize, j: usize) -> f64 {
    let mut row = vec![1.0];
    for m in 1..=k {
        let mut next = vec![0.0; m + 1];
        for (i, value) in row.iter().enumerate() {
            next[i] += i as f64 * value;
            next[i + 1] += value;
        }
        row = next;
    }
    row.get(j).copied().unwrap_or(0.0)
}
fn choose(a: usize, b: usize) -> f64 {
    (0..b).fold(1.0, |p, i| p * (a - i) as f64 / (i + 1) as f64).round()
}
fn factorial(k: usize) -> f64 {
    (1..=k).map(|i| i as f64).product()
}
fn sum(list: impl IntoIterator<Item = Expr>) -> Expr {
    list.into_iter().reduce(add).unwrap_or(n(0.0))
}
fn product(list: impl IntoIterator<Item = Expr>) -> Expr {
    list.into_iter().reduce(mul).unwrap_or(n(1.0))
}

impl Distribution {
    pub fn parse(text: &str) -> Result<Self, String> {
        let (name, rest) = text.trim().split_once('(').ok_or("Dağılım Normal(0,1) biçiminde yazılmalı")?;
        let rest = rest.strip_suffix(')').ok_or("Dağılımda kapanış parantezi eksik")?;
        let p: Vec<Expr> = split_top(rest).iter().map(|s| parse(s)).collect::<Result<_, _>>()?;
        let key = name.trim().to_lowercase();
        let (_, count, kind) = KINDS.iter().find(|(names, ..)| names.contains(&key.as_str())).ok_or_else(|| {
            format!("Bilinmeyen dağılım '{name}'. Desteklenenler: {}", KINDS.iter().map(|k| k.0[0]).collect::<Vec<_>>().join(", "))
        })?;
        if p.len() != *count {
            return Err(format!("{name} dağılımı {count} parametre ister"));
        }
        let d = Self { kind, p };
        d.check()?;
        Ok(d)
    }

    /// Parameters given as numbers must be valid.
    fn check(&self) -> Result<(), String> {
        let value = |i: usize| self.p.get(i).and_then(|e| eval(e, &HashMap::new()).ok());
        let positive: &[usize] = match self.kind {
            "normal" | "lognormal" | "cauchy" => &[1],
            "uniform" | "binomial" | "geometric" => &[],
            _ => &[0, 1],
        };
        let mut bad = positive.iter().any(|&i| value(i).is_some_and(|x| x <= 0.0));
        bad |= match self.kind {
            "uniform" => value(0).zip(value(1)).is_some_and(|(a, b)| a >= b),
            "binomial" => value(0).is_some_and(|k| k < 0.0 || k.fract() != 0.0) || value(1).is_some_and(|p| !(0.0..=1.0).contains(&p)),
            "geometric" => value(0).is_some_and(|p| p <= 0.0 || p > 1.0),
            _ => false,
        };
        if bad { Err("Dağılım parametreleri geçersiz".into()) } else { Ok(()) }
    }

    pub fn discrete(&self) -> bool {
        matches!(self.kind, "poisson" | "binomial" | "geometric")
    }

    fn q(&self, i: usize) -> Expr {
        self.p[i].clone()
    }

    /// `E[X^k]`.
    pub fn moment(&self, k: usize) -> Result<Expr, String> {
        if k == 0 {
            return Ok(n(1.0));
        }
        let (a, b) = (self.q(0), self.p.get(1).cloned().unwrap_or(n(1.0)));
        let kf = k as f64;
        // Moments of heavy tails exist only for large parameters.
        let exists = |parameter: &Expr, limit: f64| match eval(parameter, &HashMap::new()) {
            Ok(value) if value > limit => Ok(()),
            Ok(_) => Err(format!("E[X^{k}] yok (ıraksar)")),
            Err(_) => Ok(()),
        };
        let rising = |e: &Expr| product((0..k).map(|i| add(e.clone(), n(i as f64))));
        let e = match self.kind {
            "normal" => sum((0..=k / 2).map(|j| {
                let odd: f64 = (1..=j).map(|i| (2 * i - 1) as f64).product();
                mul(n(choose(k, 2 * j) * odd), mul(pow(a.clone(), n((k - 2 * j) as f64)), pow(b.clone(), n(2.0 * j as f64))))
            })),
            "exponential" => div(n(factorial(k)), pow(a, n(kf))),
            "uniform" => div(sum((0..=k).map(|i| mul(pow(a.clone(), n(i as f64)), pow(b.clone(), n((k - i) as f64))))), n(kf + 1.0)),
            "gamma" => mul(pow(b, n(kf)), rising(&a)),
            "chi2" => product((0..k).map(|i| add(a.clone(), n(2.0 * i as f64)))),
            "beta" => div(rising(&a), rising(&add(a.clone(), b))),
            "student" => {
                exists(&a, kf)?;
                if k % 2 == 1 {
                    n(0.0)
                } else {
                    let j = k / 2;
                    let odd: f64 = (1..=j).map(|i| (2 * i - 1) as f64).product();
                    div(mul(n(odd), pow(a.clone(), n(j as f64))), product((1..=j).map(|i| sub(a.clone(), n(2.0 * i as f64)))))
                }
            }
            "f" => {
                exists(&b, 2.0 * kf)?;
                let up = product((0..k).map(|i| add(a.clone(), n(2.0 * i as f64))));
                let down = product((1..=k).map(|i| sub(b.clone(), n(2.0 * i as f64))));
                mul(pow(div(b.clone(), a.clone()), n(kf)), div(up, down))
            }
            "weibull" => mul(pow(b, n(kf)), call("gamma", add(n(1.0), div(n(kf), a)))),
            "lognormal" => exp(add(mul(n(kf), a), half(mul(n(kf * kf), pow(b, n(2.0)))))),
            "cauchy" => return Err(format!("Cauchy dağılımında E[X^{k}] yok")),
            "poisson" => sum((1..=k).map(|j| mul(n(stirling(k, j)), pow(a.clone(), n(j as f64))))),
            "binomial" => sum((1..=k).map(|j| {
                let falling = product((0..j).map(|i| sub(a.clone(), n(i as f64))));
                mul(n(stirling(k, j)), mul(falling, pow(b.clone(), n(j as f64))))
            })),
            "geometric" => sum((1..=k).map(|j| {
                let tail = pow(sub(n(1.0), a.clone()), n(j as f64 - 1.0));
                div(mul(n(stirling(k, j) * factorial(j)), tail), pow(a.clone(), n(j as f64)))
            })),
            _ => unreachable!("every kind is listed"),
        };
        Ok(tidy(&e))
    }

    /// `E[e^{tX}]` and its condition.
    pub fn mgf(&self, t: &Expr) -> Result<(Expr, String), String> {
        let (a, b, t) = (self.q(0), self.p.get(1).cloned().unwrap_or(n(1.0)), t.clone());
        let l = |e: &Expr| crate::cas::expr_to_latex(e);
        let one = |e: Expr| sub(n(1.0), e);
        let (e, condition) = match self.kind {
            "normal" => (exp(add(mul(a, t.clone()), half(mul(pow(b, n(2.0)), pow(t, n(2.0)))))), String::new()),
            "exponential" => (div(a.clone(), sub(a.clone(), t.clone())), format!("{} < {}", l(&t), l(&a))),
            "uniform" => (div(sub(exp(mul(b.clone(), t.clone())), exp(mul(a.clone(), t.clone()))), mul(t.clone(), sub(b, a))), format!("{} \\ne 0", l(&t))),
            "gamma" => (pow(one(mul(b.clone(), t.clone())), neg(a)), format!("{} < {}", l(&t), l(&simplify(&div(n(1.0), b))))),
            "chi2" => (pow(one(mul(n(2.0), t.clone())), neg(half(a))), format!("{} < \\frac{{1}}{{2}}", l(&t))),
            "beta" => (multi("hyp1f1", vec![a.clone(), simplify(&add(a, b)), t]), String::new()),
            "poisson" => (exp(mul(a, sub(exp(t), n(1.0)))), String::new()),
            "binomial" => (pow(add(one(b.clone()), mul(b, exp(t))), a), String::new()),
            "geometric" => {
                let stay = one(a.clone());
                (div(mul(a, exp(t.clone())), one(mul(stay.clone(), exp(t.clone())))), format!("{} < {}", l(&t), l(&simplify(&neg(call("ln", stay))))))
            }
            _ => return Err("Bu dağılımın moment üreten fonksiyonu yok veya kapalı biçimi yok".into()),
        };
        Ok((simplify(&e), condition))
    }

    /// Density or probability function at `x`, inside the support.
    pub fn density(&self, x: &Expr) -> Expr {
        let (a, b, x) = (self.q(0), self.p.get(1).cloned().unwrap_or(n(1.0)), x.clone());
        let one = || n(1.0);
        let root_two_pi = || call("sqrt", mul(n(2.0), v("pi")));
        let less = |e: &Expr| sub(e.clone(), n(1.0));
        let square = |e: Expr| pow(e, n(2.0));
        let e = match self.kind {
            "normal" => div(exp(neg(div(square(sub(x, a)), mul(n(2.0), square(b.clone()))))), mul(b, root_two_pi())),
            "exponential" => mul(a.clone(), exp(neg(mul(a, x)))),
            "uniform" => div(one(), sub(b, a)),
            "gamma" => div(mul(pow(x.clone(), less(&a)), exp(neg(div(x, b.clone())))), mul(call("gamma", a.clone()), pow(b, a))),
            "chi2" => {
                let k = half(a);
                div(mul(pow(x.clone(), less(&k)), exp(neg(half(x)))), mul(pow(n(2.0), k.clone()), call("gamma", k)))
            }
            "beta" => div(mul(pow(x.clone(), less(&a)), pow(sub(one(), x), less(&b))), multi("beta", vec![a, b])),
            "student" => {
                let k = half(add(a.clone(), one()));
                let c = div(call("gamma", k.clone()), mul(call("sqrt", mul(a.clone(), v("pi"))), call("gamma", half(a.clone()))));
                mul(c, pow(add(one(), div(square(x), a)), neg(k)))
            }
            "f" => {
                let (h, k) = (half(a.clone()), half(b.clone()));
                let r = div(a, b);
                let top = mul(pow(r.clone(), h.clone()), pow(x.clone(), less(&h)));
                div(top, mul(multi("beta", vec![h.clone(), k.clone()]), pow(add(one(), mul(r, x)), add(h, k))))
            }
            "weibull" => {
                let u = div(x, b.clone());
                mul(mul(div(a.clone(), b), pow(u.clone(), less(&a))), exp(neg(pow(u, a))))
            }
            "lognormal" => div(
                exp(neg(div(square(sub(call("ln", x.clone()), a)), mul(n(2.0), square(b.clone()))))),
                mul(mul(x, b), root_two_pi()),
            ),
            "cauchy" => div(one(), mul(mul(v("pi"), b.clone()), add(one(), square(div(sub(x, a), b))))),
            "poisson" => div(mul(pow(a.clone(), x.clone()), exp(neg(a))), call("gamma", add(x, one()))),
            "binomial" => {
                let ways = div(call("gamma", add(a.clone(), one())), mul(call("gamma", add(x.clone(), one())), call("gamma", add(sub(a.clone(), x.clone()), one()))));
                mul(ways, mul(pow(b.clone(), x.clone()), pow(sub(one(), b), sub(a, x))))
            }
            "geometric" => mul(a.clone(), pow(sub(one(), a), less(&x))),
            _ => unreachable!("every kind is listed"),
        };
        simplify(&e)
    }

    /// `P(X ≤ x)` for a point of the support of a continuous distribution.
    pub fn cumulative(&self, x: &Expr) -> Expr {
        let (a, b, x) = (self.q(0), self.p.get(1).cloned().unwrap_or(n(1.0)), x.clone());
        let normal = |z: Expr| half(add(n(1.0), call("erf", div(z, call("sqrt", n(2.0))))));
        let regular = |a: Expr, x: Expr| div(multi("gammainc", vec![a.clone(), x]), call("gamma", a));
        let e = match self.kind {
            "normal" => normal(div(sub(x, a), b)),
            "lognormal" => normal(div(sub(call("ln", x), a), b)),
            "exponential" => sub(n(1.0), exp(neg(mul(a, x)))),
            "uniform" => div(sub(x, a.clone()), sub(b, a)),
            "gamma" => regular(a, div(x, b)),
            "chi2" => regular(half(a), half(x)),
            "beta" => multi("betainc", vec![a, b, x]),
            "weibull" => sub(n(1.0), exp(neg(pow(div(x, b), a)))),
            "cauchy" => add(n(0.5), div(call("arctan", div(sub(x, a), b)), v("pi"))),
            "f" => {
                let t = mul(a.clone(), x);
                multi("betainc", vec![half(a), half(b.clone()), div(t.clone(), add(t, b))])
            }
            "student" => {
                let tail = half(multi("betainc", vec![half(a.clone()), n(0.5), div(a.clone(), add(a, pow(x.clone(), n(2.0))))]));
                // 1/2 + sgn(x)(1/2 − tail)
                add(n(0.5), mul(call("sgn", x), sub(n(0.5), tail)))
            }
            _ => unreachable!("continuous kinds only"),
        };
        simplify(&e)
    }

    /// Support as numbers when the parameters are numbers.
    fn support(&self) -> (f64, f64) {
        let value = |i: usize| eval(&self.p[i], &HashMap::new()).unwrap_or(f64::NAN);
        match self.kind {
            "normal" | "student" | "cauchy" => (f64::NEG_INFINITY, f64::INFINITY),
            "uniform" => (value(0), value(1)),
            "beta" => (0.0, 1.0),
            "geometric" => (1.0, f64::INFINITY),
            "binomial" => (0.0, value(0)),
            _ => (0.0, f64::INFINITY),
        }
    }

    /// `P(lo ≤ X ≤ hi)`; the flags include the ends.
    pub fn probability(&self, lo: Option<(Expr, bool)>, hi: Option<(Expr, bool)>) -> Result<Expr, String> {
        let number = |e: &Expr| eval(e, &HashMap::new()).ok();
        let (first, last) = self.support();
        if self.discrete() {
            let whole = |b: &Option<(Expr, bool)>, up: bool| -> Result<Option<f64>, String> {
                b.as_ref()
                    .map(|(e, closed)| {
                        let x = number(e).ok_or("Kesikli dağılımda sınırlar sayı olmalı")?;
                        Ok(match (up, *closed) {
                            (false, true) => x.ceil(),
                            (false, false) => x.floor() + 1.0,
                            (true, true) => x.floor(),
                            (true, false) => x.ceil() - 1.0,
                        })
                    })
                    .transpose()
            };
            let (low, high) = (whole(&lo, false)?.unwrap_or(first).max(first), whole(&hi, true)?);
            let total = |a: f64, b: f64| -> Result<Expr, String> {
                if b - a > 400.0 {
                    return Err("Toplanacak terim sayısı çok büyük".into());
                }
                let list = (0..).map(|i| a + f64::from(i)).take_while(|k| *k <= b);
                Ok(sum(list.map(|k| self.mass(k))))
            };
            let high = match high {
                Some(h) if last.is_nan() => Some(h),
                Some(h) => Some(h.min(last)),
                None if last.is_finite() => Some(last),
                None => None,
            };
            let e = match high {
                Some(h) => total(low, h)?,
                None => sub(n(1.0), total(first, low - 1.0)?),
            };
            return Ok(tidy(&e));
        }
        let at = |b: &Option<(Expr, bool)>, missing: f64| -> Expr {
            match b {
                None => n(missing),
                Some((e, _)) => match number(e) {
                    Some(x) if x <= first => n(0.0),
                    Some(x) if x >= last => n(1.0),
                    _ => self.cumulative(e),
                },
            }
        };
        if let (Some((a, _)), Some((b, _))) = (&lo, &hi)
            && number(a).zip(number(b)).is_some_and(|(a, b)| a > b)
        {
            return Ok(n(0.0));
        }
        Ok(tidy(&sub(at(&hi, 1.0), at(&lo, 0.0))))
    }

    /// Probability function at an integer with exact binomial coefficients.
    fn mass(&self, k: f64) -> Expr {
        let a = self.q(0);
        let e = match self.kind {
            "poisson" => div(mul(pow(a.clone(), n(k)), exp(neg(a))), n(factorial(k as usize))),
            "binomial" => {
                let b = self.q(1);
                let ways = div(product((0..k as usize).map(|i| sub(a.clone(), n(i as f64)))), n(factorial(k as usize)));
                mul(ways, mul(pow(b.clone(), n(k)), pow(sub(n(1.0), b), sub(a, n(k)))))
            }
            _ => mul(a.clone(), pow(sub(n(1.0), a), n(k - 1.0))),
        };
        simplify(&e)
    }
}

fn tidy(e: &Expr) -> Expr {
    match crate::rational::eval_exact_rational(e, &HashMap::new()) {
        Some(r) => crate::poly::rational_to_expr(r),
        None => crate::canonical::shortest(e),
    }
}

/// Split at commas outside brackets.
pub(crate) fn split_top(s: &str) -> Vec<String> {
    let (mut depth, mut out) = (0, vec![String::new()]);
    for c in s.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ',' if depth == 0 => {
                out.push(String::new());
                continue;
            }
            _ => {}
        }
        if let Some(last) = out.last_mut() {
            last.push(c);
        }
    }
    out.into_iter().map(|s| s.trim().to_string()).collect()
}

/// Independent random variables by name.
pub struct Model {
    variables: BTreeMap<String, Distribution>,
}

impl Model {
    pub fn new(definitions: &[&str]) -> Result<Self, String> {
        let mut variables = BTreeMap::new();
        for d in definitions {
            let (name, law) = d.split_once('~').ok_or("Tanım X~Normal(0,1) biçiminde olmalı")?;
            variables.insert(name.trim().to_string(), Distribution::parse(law)?);
        }
        Ok(Self { variables })
    }

    /// `E[g]`: exact for polynomials and `e^{tX}`, numerical otherwise.
    pub fn expectation(&self, g: &Expr) -> Result<(Expr, bool), String> {
        let mut e = simplify(g);
        for (name, law) in &self.variables {
            if !free_vars(&e).contains(name) {
                continue;
            }
            if let Some(coefficients) = polynomial_in(&e, name) {
                let terms: Vec<Expr> = coefficients
                    .into_iter()
                    .enumerate()
                    .filter(|(_, c)| *c != n(0.0))
                    .map(|(k, c)| Ok(mul(c, law.moment(k)?)))
                    .collect::<Result<_, String>>()?;
                e = tidy(&sum(terms));
                continue;
            }
            if let Expr::Pow(base, t) = &e
                && matches!(&**base, Expr::Var(b) if b == "e")
                && let Some([c, k]) = polynomial_in(t, name).and_then(|c| <[Expr; 2]>::try_from(c).ok())
            {
                e = simplify(&mul(exp(c), law.mgf(&k)?.0));
                continue;
            }
            return self.numeric(&e).map(|x| (n(x), false));
        }
        Ok((tidy(&e), true))
    }

    fn numeric(&self, g: &Expr) -> Result<f64, String> {
        const HARD: &str = "Bu beklenen değer kapalı biçimde bulunamadı; sayısal sonuç için tek değişken ve sayısal parametreler gerekir";
        let names: Vec<String> = free_vars(g).into_iter().collect();
        let [name] = &names[..] else { return Err(HARD.into()) };
        let law = self.variables.get(name).ok_or(HARD)?;
        if law.p.iter().any(|p| !free_vars(p).is_empty()) {
            return Err(HARD.into());
        }
        let f = simplify(&mul(g.clone(), law.density(&v(name))));
        let (lo, hi) = law.support();
        if law.discrete() {
            let mut total = 0.0;
            for k in 0..100_000 {
                let x = lo + f64::from(k);
                if x > hi {
                    return Ok(total);
                }
                let term = eval(g, &HashMap::from([(name.clone(), x)]))? * eval(&law.mass(x), &HashMap::new())?;
                total += term;
                if k > 20 && term.abs() < 1e-17 * total.abs() {
                    return Ok(total);
                }
            }
            return Err("Toplam yakınsamadı".into());
        }
        if lo.is_infinite() || hi.is_infinite() {
            // A tail that decays no faster than 1/x has no finite mean.
            for s in [1.0, -1.0] {
                if (s < 0.0 && lo.is_infinite()) || (s > 0.0 && hi.is_infinite()) {
                    let size: Vec<f64> = [1e3, 1e5, 1e7]
                        .iter()
                        .map(|x| eval(&f, &HashMap::from([(name.clone(), s * x)])).map_or(f64::NAN, |y| (y * x).abs()))
                        .collect();
                    if size.iter().any(|y| y.is_nan()) || (size[2] > 0.0 && size[2] >= 0.5 * size[0]) {
                        return Err("Beklenen değer yok veya sonlu olduğu gösterilemedi (kuyruk yeterince hızlı azalmıyor)".into());
                    }
                }
            }
            let whole = if lo.is_infinite() && hi.is_infinite() {
                // Split where |x| and similar integrands have their corner.
                let mirrored = simplify(&substitute(&f, name, &neg(v(name))));
                quadrature(&f, name, 0.0, hi).zip(quadrature(&mirrored, name, 0.0, hi)).map(|(a, b)| a + b)
            } else {
                quadrature(&f, name, lo, hi)
            };
            if let Some(value) = whole {
                return Ok(value);
            }
        }
        crate::calculus::definite_integrate(&f, name, lo, hi, &HashMap::new())
            .map(|r| r.0)
            .map_err(|e| format!("Beklenen değer hesaplanamadı: {e}"))
    }

    /// `E(…)`, `Var(…)`, `Std(…)`, `Cov(…, …)`, `P(…)`, `pdf(X)`, `cdf(X)`, `mgf(X)`.
    pub fn answer(&self, query: &str) -> Result<String, String> {
        let (name, body) = query.trim().split_once('(').ok_or("Soru E(X^2), Var(X), P(X>1) gibi yazılmalı")?;
        let body = body.strip_suffix(')').ok_or("Soruda kapanış parantezi eksik")?;
        let l = |(e, exact): (Expr, bool)| {
            let text = crate::cas::expr_to_latex(&e);
            let value = eval(&e, &HashMap::new()).ok();
            match (exact, value) {
                (false, _) => format!("\\approx {text}"),
                (true, Some(x)) if !matches!(e, Expr::Num(_)) => format!("{text} \\approx {}", crate::tools::show(x)),
                _ => text,
            }
        };
        let mean = |e: &Expr| self.expectation(e);
        let covariance = |a: &Expr, b: &Expr| -> Result<(Expr, bool), String> {
            let (ab, ea, eb) = (mean(&mul(a.clone(), b.clone()))?, mean(a)?, mean(b)?);
            Ok((tidy(&sub(ab.0, mul(ea.0, eb.0))), ab.1 && ea.1 && eb.1))
        };
        let single = || -> Result<(&String, &Distribution), String> {
            self.variables.get_key_value(body.trim()).ok_or_else(|| format!("'{body}' tanımlı bir rastgele değişken değil"))
        };
        match name.trim().to_lowercase().as_str() {
            "e" => mean(&parse(body)?).map(l),
            "var" => {
                let g = parse(body)?;
                covariance(&g, &g).map(l)
            }
            "std" => {
                let g = parse(body)?;
                covariance(&g, &g).map(|(e, exact)| l((simplify(&call("sqrt", e)), exact)))
            }
            "cov" => {
                let parts = split_top(body);
                let [a, b] = &parts[..] else { return Err("Cov iki bağımsız değişken ister: Cov(X, X+Y)".into()) };
                covariance(&parse(a)?, &parse(b)?).map(l)
            }
            "pdf" | "pmf" => single().map(|(x, law)| l((law.density(&v(&x.to_lowercase())), true))),
            "cdf" => {
                let (x, law) = single()?;
                if law.discrete() {
                    return Err("Kesikli dağılım için P(X<=k) kullanın".into());
                }
                Ok(l((law.cumulative(&v(&x.to_lowercase())), true)))
            }
            "mgf" => {
                let (e, condition) = single()?.1.mgf(&v("t"))?;
                Ok(if condition.is_empty() { l((e, true)) } else { format!("{},\\quad {condition}", l((e, true))) })
            }
            "p" => self.probability(body).map(|e| l((e, true))),
            other => Err(format!("Bilinmeyen soru '{other}' (E, Var, Std, Cov, P, pdf, cdf, mgf)")),
        }
    }

    fn probability(&self, text: &str) -> Result<Expr, String> {
        let text = text.replace("\\le", "<=").replace("\\ge", ">=").replace('≤', "<=").replace('≥', ">=");
        let (mut parts, mut signs, mut rest) = (Vec::new(), Vec::new(), text.as_str());
        while let Some(i) = rest.find(['<', '>', '=']) {
            let size = if rest[i + 1..].starts_with('=') { 2 } else { 1 };
            parts.push(rest[..i].trim());
            signs.push(&rest[i..i + size]);
            rest = &rest[i + size..];
        }
        parts.push(rest.trim());
        let place = parts.iter().position(|p| self.variables.contains_key(*p)).ok_or("Olasılıkta değişken yalın durmalı: P(1<X<2)")?;
        let law = &self.variables[parts[place]];
        let (mut lo, mut hi) = (None, None);
        for (k, sign) in signs.iter().enumerate() {
            let (other, upper) = if k == place { (k + 1, sign.starts_with('<')) } else if k + 1 == place { (k, sign.starts_with('>')) } else { return Err("Eşitsizlik okunamadı".into()) };
            let bound = parse(parts[other])?;
            if *sign == "=" {
                if !law.discrete() {
                    return Ok(n(0.0));
                }
                return law.probability(Some((bound.clone(), true)), Some((bound, true)));
            }
            let entry = Some((bound, sign.len() == 2));
            if upper {
                hi = entry;
            } else {
                lo = entry;
            }
        }
        law.probability(lo, hi)
    }
}

/// Integral over a half-line with double-exponential nodes. `None` unless the
/// integrand is negligible far out and three step sizes agree.
fn quadrature(f: &Expr, x: &str, lo: f64, hi: f64) -> Option<f64> {
    if !lo.is_finite() || hi.is_finite() {
        return None;
    }
    let at = |t: f64| eval(f, &HashMap::from([(x.to_string(), t)])).ok().filter(|y| y.is_finite());
    // The integrand must decay faster than 1/x² with room to spare.
    for t in [200.0f64, 1e3, 1e4] {
        if at(t)?.abs() * t.powi(3) > 1e-6 {
            return None;
        }
    }
    let rule = |h: f64| -> Option<f64> {
        let mut sum = 0.0;
        let count = (4.0 / h) as i32;
        for k in -count..=count {
            let t = f64::from(k) * h;
            let u = (std::f64::consts::FRAC_PI_2 * t.sinh()).exp();
            let (point, weight) = (lo + u, u * std::f64::consts::FRAC_PI_2 * t.cosh());
            if !point.is_finite() || !weight.is_finite() || point.abs() > 1e8 || point <= lo {
                continue;
            }
            sum += weight * at(point)?;
        }
        Some(sum * h)
    };
    let (a, b, c) = (rule(1.0 / 32.0)?, rule(1.0 / 64.0)?, rule(1.0 / 128.0)?);
    let close = |x: f64, y: f64| (x - y).abs() < 1e-9 * (1.0 + y.abs());
    (close(a, c) && close(b, c)).then_some(c)
}

/// Coefficients in `x` of a polynomial of degree at most 16.
fn polynomial_in(e: &Expr, x: &str) -> Option<Vec<Expr>> {
    // Repeated derivatives of anything else would only grow.
    fn shape(e: &Expr, x: &str) -> bool {
        match e {
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => shape(a, x) && shape(b, x),
            Expr::Neg(a) => shape(a, x),
            Expr::Div(a, b) => shape(a, x) && !free_vars(b).contains(x),
            Expr::Pow(a, k) if matches!(&**k, Expr::Num(k) if k.fract() == 0.0 && (0.0..=16.0).contains(k)) => shape(a, x),
            Expr::Var(_) => true,
            _ => !free_vars(e).contains(x),
        }
    }
    if !shape(e, x) {
        return None;
    }
    let mut out = Vec::new();
    let mut d = simplify(e);
    for k in 0..=16 {
        if !free_vars(&d).contains(x) {
            out.push(simplify(&div(d, n(factorial(k)))));
            return Some(out);
        }
        out.push(simplify(&div(substitute(&d, x, &n(0.0)), n(factorial(k)))));
        d = simplify(&crate::poly::expand(&differentiate(&d, x).ok()?));
    }
    None
}
