//! Exact one-variable equation derivations and checkable solution sets.
use super::*;
use rm::{Rational as R, poly::UniPoly as P};
mod lean;
fn syntax() -> Fault {
    fail(Reason::Syntax, "İfade, değişken veya varsayım geçersiz")
}
fn unsupported() -> Fault {
    fail(
        Reason::UnsupportedForm,
        "Bu biçim için tam rasyonel türetim yok",
    )
}
fn limit() -> Fault {
    fail(Reason::ResourceLimit, "Polinom veya kesir sınırı aşıldı")
}
fn invalid() -> Fault {
    fail(Reason::FailedCheck, "Çözüm kümesi doğrulanamadı")
}
fn int(n: i128) -> R {
    R::from_int(n)
}
fn one() -> P {
    P::constant(int(1))
}
pub(super) fn rational(s: &str) -> Run<R> {
    let parse = |x: &str| {
        x.trim()
            .parse::<i128>()
            .ok()
            .filter(|v| *v != i128::MIN)
            .ok_or_else(syntax)
    };
    let (n, d) = s.split_once('/').unwrap_or((s, "1"));
    R::new(parse(n)?, parse(d)?).ok_or_else(syntax)
}
pub(super) fn source(s: &str, v: &str) -> Run<Expr> {
    if v.len() != 1
        || !v.starts_with(|c: char| c.is_ascii_alphabetic())
        || matches!(v, "i" | "e")
        || s.contains('.')
        || s.split(|c: char| !c.is_ascii_digit()).any(|t| t.len() > 15)
        || s.as_bytes()
            .windows(2)
            .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
    {
        return Err(syntax());
    }
    let e = parse(s)?;
    if names(&e).iter().any(|n| n != v) {
        return Err(syntax());
    }
    Ok(e)
}
// Keep every original divisor in guard, including nested reciprocal holes.
struct Fraction {
    p: P,
    q: P,
    guard: P,
}
impl Fraction {
    fn new(e: &Expr, v: &str) -> Run<Self> {
        use Expr::*;
        let z = match e {
            Num(_) | Var(_) => Self {
                p: P::from_expr(e, v).ok_or_else(unsupported)?,
                q: one(),
                guard: one(),
            },
            Neg(x) => {
                let mut a = Self::new(x, v)?;
                a.p = a.p.scale(int(-1)).ok_or_else(limit)?;
                a
            }
            Add(l, r) | Sub(l, r) | Mul(l, r) | Div(l, r) => {
                let a = Self::new(l, v)?;
                let b = Self::new(r, v)?;
                let mut guard = a.guard.mul(&b.guard).ok_or_else(limit)?;
                let (p, q) = match e {
                    Div(..) => {
                        guard = guard.mul(&b.p).ok_or_else(limit)?;
                        (a.p.mul(&b.q), a.q.mul(&b.p))
                    }
                    Mul(..) => (a.p.mul(&b.p), a.q.mul(&b.q)),
                    _ => {
                        let l = a.p.mul(&b.q).ok_or_else(limit)?;
                        let r = b.p.mul(&a.q).ok_or_else(limit)?;
                        (
                            if matches!(e, Add(..)) {
                                l.add(&r)
                            } else {
                                l.sub(&r)
                            },
                            a.q.mul(&b.q),
                        )
                    }
                };
                Self {
                    p: p.ok_or_else(limit)?,
                    q: q.ok_or_else(limit)?,
                    guard,
                }
            }
            Pow(x, n) => {
                let a = Self::new(x, v)?;
                let n = rm::eval_exact_rational(n, &HashMap::new())
                    .filter(|n| n.den == 1 && (1..=16).contains(&n.num))
                    .ok_or_else(unsupported)?
                    .num as u32;
                if a.p.degree().max(a.q.degree()) * n as usize > 24 {
                    return Err(limit());
                }
                Self {
                    p: a.p.pow(n).ok_or_else(limit)?,
                    q: a.q.pow(n).ok_or_else(limit)?,
                    guard: a.guard,
                }
            }
            _ => return Err(unsupported()),
        };
        if z.guard.is_zero() || z.q.is_zero() {
            return Err(fail(Reason::Domain, "Payda özdeş sıfır"));
        }
        if [z.p.degree(), z.q.degree(), z.guard.degree()]
            .into_iter()
            .any(|d| d > 24)
        {
            return Err(limit());
        }
        Ok(z)
    }
    fn defined(&self, x: R) -> Run<bool> {
        Ok(!self.guard.eval_rational(x).ok_or_else(limit)?.is_zero())
    }
    fn poles(&self) -> Run<P> {
        let g = self.q.gcd(&self.p).ok_or_else(limit)?;
        Ok(self.q.div_rem(&g).ok_or_else(limit)?.0)
    }
}
fn equation(e: &Expr, v: &str) -> Run<Fraction> {
    let Expr::Equation(l, r) = e else {
        return Err(syntax());
    };
    Fraction::new(&Expr::Sub(l.clone(), r.clone()), v)
}
fn coeff(p: &P, i: usize) -> R {
    p.coeffs.get(i).copied().unwrap_or(int(0))
}
fn factor(x: R) -> P {
    P::from_coeffs(vec![-x, int(1)])
}
fn discriminant(p: &P) -> Run<R> {
    let (a, b, c) = (coeff(p, 2), coeff(p, 1), coeff(p, 0));
    (|| (b * b)? - ((int(4) * a)? * c)?)().ok_or_else(limit)
}
fn candidates(p: &P) -> Run<Vec<R>> {
    if p.is_zero() {
        return Err(unsupported());
    }
    let mut xs = match p.degree() {
        0 => vec![],
        1 => vec![(-coeff(p, 0) / coeff(p, 1)).ok_or_else(limit)?],
        2 => {
            let d = discriminant(p)?;
            if d.num < 0 {
                return Ok(vec![]);
            }
            let (n, m) = (d.num.isqrt(), d.den.isqrt());
            if n * n != d.num || m * m != d.den {
                return Err(unsupported());
            }
            let r = R::new(n, m).ok_or_else(limit)?;
            let den = (int(2) * coeff(p, 2)).ok_or_else(limit)?;
            [r, -r]
                .into_iter()
                .map(|k| (|| (k - coeff(p, 1))? / den)().ok_or_else(limit))
                .collect::<Run<Vec<_>>>()?
        }
        _ => p.rational_roots(),
    };
    xs.sort();
    xs.dedup();
    Ok(xs)
}
fn assumptions(s: &str) -> Run<Vec<Assumption>> {
    use Assumption::*;
    let mut list = vec![];
    for name in s.split(';') {
        let p = match name.trim() {
            "real" => Real,
            "positive" => Positive,
            "negative" => Negative,
            "nonnegative" => NonNegative,
            "nonzero" => NonZero,
            "integer" => Integer,
            "even" => Even,
            "odd" => Odd,
            _ => return Err(syntax()),
        };
        if !list.contains(&p) {
            list.push(p)
        }
    }
    if list.contains(&Negative) && (list.contains(&Positive) || list.contains(&NonNegative))
        || list.contains(&Even) && list.contains(&Odd)
    {
        return Err(fail(Reason::Contradiction, "Çelişkili varsayımlar"));
    }
    Ok(list)
}
fn accepts(ps: &[Assumption], x: R) -> bool {
    use Assumption::*;
    ps.iter().all(|p| match p {
        Real => true,
        Positive => x.num > 0,
        Negative => x.num < 0,
        NonNegative => x.num >= 0,
        NonZero => x.num != 0,
        Integer => x.den == 1,
        Even => x.den == 1 && x.num % 2 == 0,
        Odd => x.den == 1 && x.num % 2 != 0,
    })
}
fn display(xs: &[R]) -> String {
    format!(
        "{{{}}}",
        xs.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    )
}
fn poly(p: &P, v: &str) -> String {
    tex(&p.to_expr(v))
}
// Verify existence by exact substitution, then divide all multiplicities
// out and count the remaining *real* roots by Sturm, independently of search.
fn check(p: &P, xs: &[R]) -> Run<P> {
    if p.is_zero() || xs.len() > p.degree() {
        return Err(invalid());
    }
    let mut rest = p.clone();
    for &x in xs {
        if !rest.eval_rational(x).ok_or_else(limit)?.is_zero() {
            return Err(invalid());
        }
        while rest.degree() > 0 {
            let (q, r) = rest.div_rem(&factor(x)).ok_or_else(limit)?;
            if !r.is_zero() {
                break;
            }
            rest = q;
        }
    }
    if rest.degree() > 0 && !exact::isolate(&rest, None).ok_or_else(limit)?.is_empty() {
        return Err(unsupported());
    }
    Ok(rest)
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Certificate {
    equation: String,
    variable: String,
    assumptions: String,
    candidates: Vec<String>,
    solutions: Vec<String>,
}
fn filtered(e: &Expr, v: &str, f: &Fraction, ps: &[Assumption], xs: &[R]) -> Run<Vec<R>> {
    let Expr::Equation(l, r) = e else {
        return Err(syntax());
    };
    let mut accepted = vec![];
    for &x in xs {
        if f.defined(x)? && accepts(ps, x) {
            let env = HashMap::from([(v.to_string(), x)]);
            let eval = |e| rm::eval_exact_rational(e, &env).ok_or_else(limit);
            if eval(l)? != eval(r)? {
                return Err(invalid());
            }
            accepted.push(x)
        }
    }
    Ok(accepted)
}
/// Check both inclusion directions. Inputs are supplied independently of
/// the certificate so it cannot switch the equation or the assumptions.
pub fn verify_certificate(src: &str, v: &str, props: &str, json: &str) -> bool {
    fn verify(src: &str, v: &str, props: &str, json: &str) -> Run {
        if src.len() > 4096
            || src.chars().filter(|c| "+-*/^(".contains(*c)).count() > 128
            || json.len() > 16384
        {
            return Err(limit());
        }
        let cert: Certificate = serde_json::from_str(json).map_err(|_| invalid())?;
        if (src, v, props)
            != (
                cert.equation.as_str(),
                cert.variable.as_str(),
                cert.assumptions.as_str(),
            )
        {
            return Err(invalid());
        }
        let e = source(src, v)?;
        let f = equation(&e, v)?;
        let xs = cert
            .candidates
            .iter()
            .map(|x| rational(x))
            .collect::<Run<Vec<_>>>()?;
        if xs.windows(2).any(|w| w[0] >= w[1]) {
            return Err(invalid());
        }
        check(&f.p, &xs)?;
        let ys = filtered(&e, v, &f, &assumptions(props)?, &xs)?;
        if ys.iter().map(ToString::to_string).ne(cert.solutions) {
            return Err(invalid());
        }
        Ok(())
    }
    verify(src, v, props, json).is_ok()
}
fn derive(args: &[&str], a: &mut Answer) -> Run {
    let (op, src, v, props, proposed) = match *args {
        ["verify", s, v, ys] => ("verify", s, v, "real", Some(ys)),
        ["verify", s, v, ys, p] => ("verify", s, v, p, Some(ys)),
        [op, s, v] if op != "verify" => (op, s, v, "real", None),
        [op, s, v, p] if op != "verify" => (op, s, v, p, None),
        _ => return Err(syntax()),
    };
    let e = source(src, v)?;
    let ps = assumptions(props)?;
    let f = equation(&e, v)?;
    a.variable = v.into();
    a.step(format!("Başlangıç denklemi {src}, varsayımlar {props}"));
    if f.guard.degree() > 0 {
        a.condition(format!("{} ≠ 0", poly(&f.guard, v)))
    }
    a.step(format!(
        "İki tarafın farkı ({})/({})",
        poly(&f.p, v),
        poly(&f.q, v)
    ));
    a.step(format!(
        "Tanım kümesinde pay sıfır olmalı, {} = 0",
        poly(&f.p, v)
    ));
    let xs = candidates(&f.p)?;
    let rest = check(&f.p, &xs)?;
    if f.p.degree() == 2 {
        let d = discriminant(&f.p)?;
        let (b, c) = (coeff(&f.p, 1), coeff(&f.p, 2));
        let twice = (int(2) * c).ok_or_else(limit)?;
        a.step(format!(
            "Diskriminant Δ = ({b})² − 4·({c})·({}) = {d}",
            coeff(&f.p, 0)
        ));
        a.step(format!("Kareye tamamlama (({twice})·{v} + ({b}))² = {d}"));
        if d.num >= 0 {
            a.step(format!("{v} = (−({b}) ± √({d}))/({twice})"))
        }
    } else if f.p.degree() == 1 {
        a.step(format!("{v} = −({})/({})", coeff(&f.p, 0), coeff(&f.p, 1)));
    }
    let mut rem = f.p.clone();
    let mut factors = vec![];
    for &x in &xs {
        while rem.degree() > 0 {
            let (q, r) = rem.div_rem(&factor(x)).ok_or_else(limit)?;
            if !r.is_zero() {
                break;
            }
            rem = q;
            factors.push(format!("({v}−({x}))"));
        }
    }
    a.step(format!(
        "Çarpanlara ayırma ({}){} = 0",
        poly(&rest, v),
        factors.join("")
    ));
    if rest.degree() > 0 {
        a.step("Sturm sayımı kalan çarpanda gerçek kök olmadığını doğruladı")
    }
    if op == "alternatives" && (f.p.degree() != 2 || xs.is_empty()) {
        return Err(unsupported());
    }
    let ys = filtered(&e, v, &f, &ps, &xs)?;
    for &x in &xs {
        let why = if !f.defined(x)? {
            "tanımsız"
        } else if !accepts(&ps, x) {
            "varsayımla uyumsuz"
        } else {
            "özgün denklemde iki taraf eşit"
        };
        a.step(format!("{v}={x}, {why}"));
    }
    if let Some(list) = proposed {
        let mut values = if list == "empty" {
            vec![]
        } else {
            list.split(';').map(rational).collect::<Run<Vec<_>>>()?
        };
        values.sort();
        values.dedup();
        if values != ys {
            return Err(invalid());
        }
    }
    if op == "lean" {
        if props != "real" {
            return Err(unsupported());
        }
        a.success(lean::theorem(&e, v, &f.p, &xs)?, Evidence::Symbolic);
        a.step("Lean kaynak kodu üretildi. Canlı doğrulama ayrıca çalıştırılır.");
        return Ok(());
    }
    let cert = Certificate {
        equation: src.into(),
        variable: v.into(),
        assumptions: props.into(),
        candidates: xs.iter().map(ToString::to_string).collect(),
        solutions: ys.iter().map(ToString::to_string).collect(),
    };
    a.components.push(cert.solutions.clone());
    a.components
        .push(vec![serde_json::to_string(&cert).map_err(|_| invalid())?]);
    a.step(format!("Kök kümesi {}", display(&ys)));
    a.success(display(&ys), Evidence::Certified);
    Ok(())
}

fn inspect(args: &[&str], a: &mut Answer) -> Run {
    let (mode, s, v, props) = match *args {
        [m, s, v] => (m, s, v, "real"),
        [m, s, v, p] => (m, s, v, p),
        _ => return Err(syntax()),
    };
    let e = source(s, v)?;
    let ps = assumptions(props)?;
    a.variable = v.into();
    a.condition(format!("{v} ∈ {props}"));
    match mode {
        "assume" => {
            let mut ctx = AssumptionContext::new();
            for p in ps {
                ctx.assume(v, p);
            }
            let value = rm::simplify_with_assumptions(&e, &ctx);
            a.step(format!("{} → {}", tex(&e), tex(&value)));
            a.success(tex(&value), Evidence::Symbolic);
            a.expression = Some(value);
        }
        "domain" => {
            let f = Fraction::new(&e, v)?;
            let poles = f.poles()?;
            let mut excluded = vec![];
            let known = candidates(&f.guard).unwrap_or_default();
            for root in symbolic::RealAlgebraic::roots(&f.guard).ok_or_else(limit)? {
                let (lo, hi) = root.interval();
                let value = known.iter().copied().find(|x| lo <= *x && *x <= hi);
                let label = if let Some(x) = value {
                    if !accepts(&ps, x) {
                        continue;
                    }
                    x.to_string()
                } else {
                    let sign = root.sign_of(&P::var()).ok_or_else(limit)?;
                    if ps.iter().any(|p| {
                        matches!(p, Assumption::Integer | Assumption::Even | Assumption::Odd)
                    }) {
                        return Err(unsupported());
                    }
                    if !accepts(&ps, int(sign)) {
                        continue;
                    }
                    format!(
                        "RootOf({},{v},{})",
                        poly(root.polynomial(), v),
                        root.index()
                    )
                };
                let kind = if root.sign_of(&poles).ok_or_else(limit)? == 0 {
                    "pole"
                } else {
                    "removable"
                };
                a.components.push(vec![label.clone(), kind.into()]);
                excluded.push(label)
            }
            a.step(format!("Özgün payda koşulu {} ≠ 0", poly(&f.guard, v)));
            a.step(format!(
                "Ortak çarpanlardan sonra payda {}",
                poly(&poles, v)
            ));
            a.success(
                format!("{props} ∖ {{{}}}", excluded.join(", ")),
                Evidence::Certified,
            );
        }
        "counterexample" => {
            let Expr::Equation(l, r) = &e else {
                return Err(syntax());
            };
            let f = equation(&e, v)?;
            if f.p.is_zero() {
                a.condition(format!("{} ≠ 0", poly(&f.guard, v)));
                a.success("identity".into(), Evidence::Exact);
                return Ok(());
            }
            for i in 0..=128 {
                for x in [int(i), int(-i)] {
                    if !accepts(&ps, x) || !f.defined(x)? {
                        continue;
                    }
                    let env = HashMap::from([(v.to_owned(), x)]);
                    let left = rm::eval_exact_rational(l, &env).ok_or_else(limit)?;
                    let right = rm::eval_exact_rational(r, &env).ok_or_else(limit)?;
                    if left != right {
                        a.components
                            .push(vec![x.to_string(), left.to_string(), right.to_string()]);
                        a.success(format!("{v}={x}, {left} ≠ {right}"), Evidence::Exact);
                        return Ok(());
                    }
                }
            }
            return Err(unsupported());
        }
        _ => return Err(syntax()),
    }
    Ok(())
}
fn calculus(s: &str, a: &mut Answer) -> Option<()> {
    let v = a.variable.as_str();
    let body = s.split_once('(')?.1.strip_suffix(')')?;
    let args = plan::arguments(body).ok()?;
    let p = P::from_expr(&source(args.first()?, v).ok()?, v)?;
    let r = P::from_expr(a.expression.as_ref()?, v)?;
    let (original, derivative) = if a.task == Task::Derivative {
        (&p, &r)
    } else {
        (&r, &p)
    };
    if original.derivative()?.coeffs != derivative.coeffs {
        return None;
    }
    let mut steps = vec![];
    for (k, &c) in original.coeffs.iter().enumerate().rev() {
        if c.is_zero() {
            continue;
        }
        let rhs = if k == 0 {
            "0".into()
        } else {
            format!("({})·{v}^{}", (c * int(k as i128))?, k - 1)
        };
        steps.push(format!("d/d{v} [({c})·{v}^{k}] = {rhs}"));
    }
    a.trace.extend(steps);
    a.step("Kuvvet kuralı ve katsayı denetimi eşleşti");
    Some(())
}
fn explain(q: &Request, a: &mut Answer) -> Run {
    if classify(&q.input).map_err(|_| syntax())? == Task::Explain {
        return Err(syntax());
    }
    let mut nested = super::dispatch(
        Request {
            input: q.input.clone(),
            schema_version: q.schema_version,
            ..Default::default()
        },
        None,
    );
    if nested.task == Task::Equation && nested.status == Status::Solved {
        let mut derivation = Answer::new(q);
        if derive(&["derive", &q.input, &nested.variable], &mut derivation).is_ok() {
            if nested.domain == Domain::Real && !nested.roots.is_empty() {
                let mut values = nested.roots.iter().map(|r| r.re).collect::<Vec<_>>();
                values.sort_by(f64::total_cmp);
                let expected = &derivation.components[0];
                let matched = values.len() == expected.len()
                    && values.iter().zip(expected).all(|(v, r)| {
                        rational(r).is_ok_and(|r| (v - r.to_f64()).abs() <= 1e-9 * (1. + v.abs()))
                    });
                if !matched {
                    nested.partial(
                        Reason::FailedCheck,
                        "Sayısal kökler ve tam çözüm kümesi uyuşmadı",
                    )
                }
            }
            nested.trace.extend(derivation.trace);
        }
    }
    if nested.status == Status::Solved && matches!(nested.task, Task::Derivative | Task::Integral) {
        calculus(&q.input, &mut nested);
    }
    nested.trace.insert(0, format!("Girdi {}", q.input));
    if !nested.conditions.is_empty() {
        nested.step(format!("Koşullar {}", nested.conditions.join(", ")))
    }
    if let Some(err) = nested.estimated_error {
        nested.step(format!("Hata göstergesi {err}"))
    }
    nested.step(format!(
        "Durum {:?}, dayanak {:?}",
        nested.status, nested.evidence
    ));
    if !nested.result.is_empty() {
        nested.step(format!("Sonuç {}", nested.result))
    }
    *a = nested;
    Ok(())
}
pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    if q.task == Task::Explain {
        return explain(q, a);
    }
    let args = plan::arguments(&q.input)?;
    match args.first().copied() {
        Some("derive" | "verify" | "lean" | "alternatives" | "certificate") => derive(&args, a),
        _ => inspect(&args, a),
    }
}

pub(super) fn hole(e: &Expr, v: &str, point: i32) -> bool {
    Fraction::new(e, v).and_then(|f| f.defined(int(point.into()))) == Ok(false)
}

// Strip every factor with a root forbidden by an original denominator.
// Even one cancellation must not restore a hole of higher multiplicity.
pub(super) fn valid_polynomial(e: &Expr, v: &str) -> Option<(P, P)> {
    let f = equation(e, v).ok()?;
    if f.p.is_zero() {
        return None;
    }
    let mut p = f.p;
    while p.degree() > 0 && f.guard.degree() > 0 {
        let d = p.gcd(&f.guard)?;
        if d.degree() == 0 {
            break;
        }
        p = p.div_rem(&d)?.0;
    }
    Some((p, f.guard))
}
