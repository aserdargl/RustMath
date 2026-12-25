use super::*;
use rm::{linalg::Matrix as M, matrix_expr::MatValue as V};
fn numeric(v: &V) -> Option<M> {
    let V::Matrix(rows) = v else { return None };
    M::new(
        rows.iter()
            .map(|row| {
                row.iter()
                    .map(|e| rm::eval(e, &HashMap::new()).ok().filter(|x| x.is_finite()))
                    .collect()
            })
            .collect::<Option<_>>()?,
    )
    .ok()
}
fn norm(m: &M) -> f64 {
    m.data
        .iter()
        .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
        .fold(0., f64::max)
}
fn compare(x: &M, y: &M) -> Option<bool> {
    let d = x.sub(y).ok()?;
    let scale = norm(x).max(norm(y));
    Some(scale.is_finite() && norm(&d) <= 1e-8 * scale)
}
fn orthogonal(m: &M) -> Option<bool> {
    compare(&m.transpose().mul(m).ok()?, &M::identity(m.cols))
}
fn reconstruct(op: &str, m: &M, value: &V) -> Option<bool> {
    let parts = |name: &str| {
        let V::Named(parts) = value else { return None };
        numeric(&parts.iter().find(|(k, _)| k == name)?.1)
    };
    match op {
        "inv" => {
            let b = numeric(value)?;
            if norm(m) * norm(&b) > 1e10 {
                return None;
            }
            let id = M::identity(m.rows);
            Some(compare(&m.mul(&b).ok()?, &id)? && compare(&b.mul(m).ok()?, &id)?)
        }
        "det" => {
            let V::Scalar(e) = value else { return None };
            let y = rm::eval(e, &HashMap::new()).ok()?;
            let x = m.determinant()?;
            if m.rows > 8 || x == 0. || !x.is_finite() {
                return None;
            }
            Some((x - y).abs() <= 1e-8 * x.abs())
        }
        "lu" => compare(
            &parts("P")?.mul(m).ok()?,
            &parts("L")?.mul(&parts("U")?).ok()?,
        ),
        "qr" => {
            let q = parts("Q")?;
            Some(orthogonal(&q)? && compare(&q.mul(&parts("R")?).ok()?, m)?)
        }
        "chol" | "cholesky" => {
            let l = parts("L")?;
            compare(&l.mul(&l.transpose()).ok()?, m)
        }
        "svd" => {
            let (u, v, s) = (parts("U")?, parts("V")?, parts("\\Sigma")?);
            let mut d = M::zeros(u.cols, v.cols);
            if s.cols != u.cols.min(v.cols) {
                return None;
            }
            for (i, &x) in s.data.first()?.iter().enumerate() {
                if x < 0. {
                    return Some(false);
                }
                d.data[i][i] = x;
            }
            Some(
                orthogonal(&u)?
                    && orthogonal(&v)?
                    && compare(&u.mul(&d).ok()?.mul(&v.transpose()).ok()?, m)?,
            )
        }
        "eig" => {
            let V::Named(entries) = value else {
                return None;
            };
            let lambdas = parts("\\lambda")?;
            let mut remaining = lambdas.data.first()?.clone();
            if remaining.len() != m.rows || entries.len() != m.rows + 1 {
                return None;
            }
            for (label, v) in entries.iter().skip(1) {
                let lambda = label
                    .split_once("\\lambda=")?
                    .1
                    .strip_suffix(')')?
                    .parse::<f64>()
                    .ok()?;
                let vector = numeric(v)?;
                if norm(&vector) == 0. {
                    return Some(false);
                }
                let av = m.mul(&vector).ok()?;
                let residual = norm(&av.sub(&vector.scale(lambda)).ok()?);
                if !residual.is_finite()
                    || residual > 1e-8 * (norm(m) + lambda.abs()) * norm(&vector)
                {
                    return Some(false);
                }
                let i = remaining
                    .iter()
                    .position(|x| (x - lambda).abs() <= 1e-8 * (norm(m) + lambda.abs()))?;
                remaining.remove(i);
            }
            Some(remaining.is_empty())
        }
        _ => None,
    }
}
pub(super) fn matrix(input: &str, value: &V, a: &mut Answer) -> Run<bool> {
    let s = input.trim();
    let (op, arg) = if let Some(arg) = s.strip_suffix("^{-1}") {
        ("inv", arg)
    } else if let Some(arg) = s.strip_prefix("\\det") {
        ("det", arg)
    } else if let Some((op, arg)) = s
        .strip_prefix("\\operatorname{")
        .and_then(|x| x.split_once('}'))
    {
        (op, arg)
    } else {
        return Ok(false);
    };
    let arg = arg.trim();
    let arg = arg
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .unwrap_or(arg);
    if !arg.starts_with("\\begin{")
        || arg.matches("\\begin").count() != 1
        || !arg.ends_with("matrix}")
    {
        return Ok(false);
    }
    let Some(m) = rm::matrix_expr::evaluate_matrix_program(arg, &HashMap::new())
        .ok()
        .as_ref()
        .and_then(numeric)
    else {
        return Ok(false);
    };
    let Some(ok) = reconstruct(op, &m, value) else {
        return Ok(false);
    };
    if !ok {
        return Err(fail(Reason::FailedCheck, "Matris kalanı toleransı aşıyor"));
    }
    a.step(format!("{op}: sayısal matris özdeşliği denetlendi"));
    Ok(true)
}

use Task::*;
use rm::Complex as C;
fn eval(e: &Expr, v: &str, x: f64) -> Option<C> {
    let y = rm::eval(e, &HashMap::from([(v.into(), x)]))
        .map(C::from_real)
        .or_else(|_| rm::eval_complex(e, &HashMap::from([(v.into(), C::from_real(x))])))
        .ok()?;
    y.is_finite().then_some(y)
}
/// Evaluate defining sums or quadrature, independently of symbolic transform tables.
fn integrate(task: Task, f: &Expr, v: &str, s: f64, n: usize, order: f64) -> Option<C> {
    let mut sum = C::ZERO;
    let mut edge = 0.;
    let span = if n == 512 { 16. } else { 24. };
    let h = 2. * span / n as f64;
    for i in 0..n {
        let t = (i as f64 + 0.5) * h - span;
        let (at, k) = match task {
            ZTransform | InverseZTransform => (i as f64, C::from_real(s.powi(-(i as i32)))),
            Fourier | InverseFourier => {
                (t, C::new((t * s).cos(), -(t * s).sin()) * C::from_real(h))
            }
            Mellin => (t.exp(), C::from_real((s * t).exp() * h)),
            Hankel => {
                let x = (t + span) * 0.5;
                (
                    x,
                    C::from_real(rm::special::bessel_j(order, x * s).ok()? * x * h * 0.5),
                )
            }
            _ => return None,
        };
        let term = eval(f, v, at)? * k;
        if !term.is_finite() {
            return None;
        }
        if i >= n - n / 16 || (matches!(task, Fourier | InverseFourier | Mellin) && i < n / 16) {
            edge += term.abs();
        }
        sum = sum + term;
    }
    (sum.is_finite() && edge < 2e-5 * (1. + sum.abs())).then_some(sum)
}
pub(super) fn transform(
    q: &Request,
    e: &Expr,
    image: &Expr,
    strip: Option<(f64, f64)>,
    a: &mut Answer,
) -> Run<rm::verify::Certainty> {
    use rm::verify::Certainty::*;
    let (v, w) = (&q.variables[0], &q.variables[1]);
    let (f, g, x, y) = if matches!(q.task, InverseFourier | InverseZTransform) {
        (image, e, w, v)
    } else {
        (e, image, v, w)
    };
    if names(f).iter().any(|k| k != x && k != "i") {
        return Ok(Unchecked);
    }
    let samples = match q.task {
        ZTransform | InverseZTransform => [2.7, 4.1, 6.3],
        Mellin => [1., 1.5, 2.],
        _ => [0.37, 0.83, 1.21],
    };
    let mut success = 0;
    for s in samples {
        if strip.is_some_and(|(lo, hi)| s <= lo || s >= hi) {
            continue;
        }
        let Some(target) = eval(g, y, s) else {
            continue;
        };
        let approx = |n| integrate(q.task, f, x, s, n, q.order.unwrap_or_default() as f64);
        let (Some(u), Some(b)) = (approx(512), approx(2048)) else {
            continue;
        };
        let gap = (u - b).abs();
        if gap > 1e-4 * (1. + b.abs()) {
            continue;
        }
        if (target - b).abs() > 4. * gap + 1e-6 * (1. + b.abs()) {
            return Err(fail(
                Reason::FailedCheck,
                format!("Dönüşüm {y}={s} noktasında uyuşmadı"),
            ));
        }
        success += 1;
        a.step(format!(
            "{y}={s}: iki kesme sınırında toplam veya integral denetlendi"
        ));
    }
    if success >= 2 {
        a.condition("Yakınsama yalnız örnek noktalarında sınandı".into());
        Ok(Checked)
    } else {
        Ok(Unchecked)
    }
}

pub(super) fn inequality(l: &Expr, op: rm::CmpOp, r: &Expr, a: &mut Answer) -> Run {
    use rm::CmpOp::*;
    let mut parts = vec![];
    let v = &a.variable;
    let Ok(text) = rm::solve_exact::inequality_chart(l, op, r, v, Some(&mut parts)) else {
        let text = rm::solve_exact::solve_inequality_chart(l, op, r, v).map_err(missing)?;
        a.success(text, Evidence::Unchecked);
        a.partial(Reason::Unverified, "Sonlu aralık listesi yok");
        return Ok(());
    };
    let mut endpoints: Vec<_> = parts
        .iter()
        .flat_map(|p| [p.lo, p.hi])
        .filter(|x| x.is_finite())
        .collect();
    endpoints.sort_by(f64::total_cmp);
    endpoints.dedup();
    let mut probes = vec![-3., -1., 0., 1., 3.];
    for &x in &endpoints {
        let h = 1e-5 * (1. + x.abs());
        probes.extend([x - h, x, x + h]);
    }
    for pair in endpoints.windows(2) {
        probes.push(pair[0].midpoint(pair[1]));
    }
    for x in probes {
        let included = parts.iter().any(|p| {
            (x > p.lo || x == p.lo && p.lo_closed) && (x < p.hi || x == p.hi && p.hi_closed)
        });
        let ctx = HashMap::from([(v.clone(), x)]);
        let holds = match (rm::eval(l, &ctx), rm::eval(r, &ctx)) {
            (Ok(y), Ok(z)) if y.is_finite() && z.is_finite() => {
                let d = y - z;
                let equal = d.abs() <= 1e-10 * (1. + y.abs() + z.abs()) && endpoints.contains(&x)
                    || d == 0.;
                match op {
                    Lt => d < 0. && !equal,
                    Gt => d > 0. && !equal,
                    Ge => d > 0. || equal,
                    Le => d < 0. || equal,
                    Eq => equal,
                    Ne => !equal,
                }
            }
            _ => false,
        };
        if included != holds {
            return Err(fail(
                Reason::FailedCheck,
                format!("Aralık özgün koşulla uyuşmuyor: {v}={x}"),
            ));
        }
    }
    a.step("Uçlar, komşu değerler ve iç noktalar özgün koşulda denetlendi");
    a.success(text, Evidence::Sampled);
    a.partial(
        Reason::IncompleteSearch,
        "Örnekleme tüm aralıkların bulunduğunu kanıtlamaz",
    );
    Ok(())
}
pub(super) fn nonlinear(es: &[Expr], a: &mut Answer) -> Run<bool> {
    let vars: Vec<_> = es
        .iter()
        .flat_map(names)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    if !(2..=5).contains(&vars.len()) || es.len() > 8 {
        return Ok(false);
    }
    let Some(polys) = es
        .iter()
        .map(|e| match e {
            Expr::Equation(l, r) => {
                rm::poly::MultiPoly::from_expr(&Expr::Sub(l.clone(), r.clone()))
            }
            _ => None,
        })
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(false);
    };
    if elimination::complete(&polys, &vars, es, a).is_some() {
        return Ok(true);
    }
    let Some(tuples) = rm::solve_exact::polynomial_candidates(&polys, &vars) else {
        return Ok(false);
    };
    if tuples.is_empty() {
        a.success("∅".into(), Evidence::Exact);
        a.status = Status::NoSolution;
        return Ok(true);
    }
    let mut checked = vec![];
    for row in tuples {
        if row.iter().any(|(_, z)| z.im != 0. || !z.is_finite()) {
            continue;
        }
        let env = vars
            .iter()
            .cloned()
            .zip(row.iter().map(|(_, z)| z.re))
            .collect();
        for eq in es {
            let Expr::Equation(l, r) = eq else {
                unreachable!()
            };
            let y = rm::eval(l, &env).map_err(super::checked)?;
            let z = rm::eval(r, &env).map_err(super::checked)?;
            if !y.is_finite()
                || !z.is_finite()
                || (y - z).abs() > 1e-8 * (1. + y.abs().max(z.abs()))
            {
                return Err(fail(Reason::FailedCheck, "Aday özgün sistemi sağlamıyor"));
            }
        }
        checked.push(row.into_iter().map(|(s, _)| s).collect::<Vec<_>>());
    }
    if checked.is_empty() {
        return Err(fail(Reason::IncompleteSearch, "Doğrulanan gerçel aday yok"));
    }
    let text = checked
        .iter()
        .map(|r| format!("({}) = ({})", vars.join(", "), r.join(", ")))
        .collect::<Vec<_>>()
        .join("; ");
    a.step("Her gerçel aday özgün denklemlerin iki tarafında denetlendi");
    a.variables = vars;
    a.components = checked;
    a.success(text, Evidence::Sampled);
    a.partial(
        Reason::IncompleteSearch,
        "Tüm çözüm dallarının bulunduğu kanıtlanmadı",
    );
    Ok(true)
}

/// Distinct exact path limits disprove a joint limit, agreement is only a check.
pub(super) fn paths(q: &Request, e: &Expr, a: &mut Answer) -> Run<Option<rm::Rational>> {
    if q.variables.len() != 2 || names(e).iter().any(|v| !q.variables.contains(v)) {
        return Ok(None);
    }
    let mut first = None;
    let mut seen = 0;
    for (i, j, k) in [
        (1, 1, 0.),
        (1, 1, 1.),
        (1, 1, -1.),
        (1, 2, 1.),
        (2, 1, 1.),
        (1, 3, 1.),
        (3, 1, 1.),
    ] {
        let axis = |index: usize, power: i32, factor: f64| {
            let t = Expr::Pow(
                Box::new(Expr::Var("_path".into())),
                Box::new(Expr::Num(power as f64)),
            );
            Expr::Add(
                Box::new(Expr::Num(q.coordinates[index])),
                Box::new(Expr::Mul(Box::new(Expr::Num(factor)), Box::new(t))),
            )
        };
        let path = rm::calculus::substitute_many(
            e,
            &[
                (&q.variables[0], &axis(0, i, 1.)),
                (&q.variables[1], &axis(1, j, k)),
            ],
        );
        if let Some(y) = exact::limit(&path, "_path", 0.) {
            a.step(format!("(t^{i}, {k}·t^{j}) yönünde limit {y}"));
            if first.is_some_and(|z| z != y) {
                a.success("Ortak limit yok".into(), Evidence::Exact);
                a.status = Status::NoSolution;
                return Ok(None);
            }
            seen += 1;
            first = Some(y);
        }
    }
    Ok(first.filter(|_| seen > 1))
}
pub(super) fn series(e: &Expr, p: &Expr, n: u32, at: f64, a: &mut Answer) {
    use rm::poly::UniPoly as U;
    let v = a.variable.clone();
    if U::from_expr(e, &v).is_some_and(|f| Some(f) == U::from_expr(p, &v)) {
        a.condition("Seri tam polinom, kalan 0".into());
        a.estimated_error = Some(0.);
        return;
    }
    if at == 0.
        && let Expr::Call(name, arg) = e
        && matches!(arg.as_ref(),Expr::Var(s) if *s==v)
        && matches!(name.as_str(), "sin" | "cos" | "exp")
    {
        let k = n + 1;
        let scale = if name == "exp" {
            format!("exp(|{v}|)·")
        } else {
            String::new()
        };
        a.condition(format!("Tüm gerçel {v} için |R| ≤ {scale}|{v}|^{k}/{k}!"));
        return;
    }
    if let Expr::Div(num, den) = e
        && let (Some(top), Some(bottom)) = (U::from_expr(num, &v), U::from_expr(den, &v))
    {
        if let Expr::Div(pn, pd) = p
            && let (Some(x), Some(y)) = (U::from_expr(pn, &v), U::from_expr(pd, &v))
            && let (Some(l), Some(r)) = (top.mul(&y), bottom.mul(&x))
            && l == r
            && !y.is_zero()
        {
            a.condition(format!("{} ≠ 0 ve {} ≠ 0 için kalan 0", tex(den), tex(pd)));
            a.estimated_error = Some(0.);
            return;
        }
        if bottom.degree() == 1
            && let Some(x) = U::from_expr(p, &v)
            && let Some(prod) = x.mul(&bottom)
            && let Some(diff) = top.sub(&prod)
            && let Some(root) = -bottom.coeffs[0] / bottom.coeffs[1]
        {
            let radius = (root.to_f64() - at).abs();
            if radius > 0. {
                a.condition(format!(
                    "|{v} - ({at})| < {radius} içinde kalan ({})/({})",
                    tex(&diff.to_expr(&v)),
                    tex(den)
                ));
                return;
            }
        }
    }
    a.partial(
        Reason::Unverified,
        "Seri katsayıları üretildi, kalan sınırı doğrulanmadı",
    );
}

use rm::interval::{Interval as I, eval_interval};
fn range(e: &Expr, v: &str, l: f64, h: f64) -> Option<I> {
    let r = eval_interval(e, &HashMap::from([(v.into(), I::new(l, h)?)]))?;
    (r.lo.is_finite() && r.hi.is_finite()).then_some(r)
}
pub(super) fn integral(e: &Expr, v: &str, l: f64, h: f64, y: f64, a: &mut Answer) -> Run {
    let (lo, hi) = (l.min(h), l.max(h));
    let sign = if l <= h { 1. } else { -1. };
    if !lo.is_finite() || !hi.is_finite() {
        if let Expr::Call(name, arg) = e
            && name == "exp"
            && let Some(p) = rm::poly::UniPoly::from_expr(arg, v)
            && p.degree() == 1
        {
            let k = p.coeffs[1].to_f64();
            let at = if hi.is_infinite() && k < 0. && lo.is_finite() {
                lo
            } else if lo.is_infinite() && k > 0. && hi.is_finite() {
                hi
            } else {
                return Err(fail(Reason::Domain, "Üstel kuyruk ıraksak"));
            };
            let expected = sign * p.eval_f64(at).exp() / k.abs();
            if !expected.is_finite() || (expected - y).abs() > 1e-8 * (1. + expected.abs()) {
                return Err(fail(
                    Reason::FailedCheck,
                    "Üstel kuyrukla integral uyuşmadı",
                ));
            }
            a.step("Üstel kuyrukta işaret ve analitik integral denetlendi");
            a.estimated_error = Some((expected - y).abs().max(a.estimated_error.unwrap_or(0.)));
            a.evidence = Evidence::Sampled;
            a.status = Status::Solved;
            a.message = None;
            a.reason = None;
        } else {
            a.partial(
                Reason::Unverified,
                "Sonsuz kuyruk için bağımsız yakınsama sınırı yok",
            );
        }
        return Ok(());
    }
    if !(hi - lo).is_finite() {
        a.partial(Reason::Unverified, "Aralık genişliği temsil edilemiyor");
        return Ok(());
    }
    if lo == hi {
        return Ok(());
    }
    let mut sum = I::point(0.).unwrap();
    let mut left = lo;
    for i in 1..=256 {
        let right = if i == 256 {
            hi
        } else {
            lo + (hi - lo) * (i as f64 / 256.)
        };
        let Some(area) = range(e, v, left, right) else {
            a.partial(
                Reason::Unverified,
                "Tekillik veya aralık denetimi desteklenmeyen ifade",
            );
            return Ok(());
        };
        sum = sum.add(area.mul(I::point(right).unwrap().sub(I::point(left).unwrap())));
        left = right;
    }
    if !sum.lo.is_finite() || !sum.hi.is_finite() {
        return Ok(());
    }
    if !sum.contains(sign * y) {
        return Err(fail(Reason::FailedCheck, "İntegral aralık toplamı dışında"));
    }
    let (low, high) = if sign > 0. {
        (sum.lo, sum.hi)
    } else {
        (-sum.hi, -sum.lo)
    };
    a.step(format!(
        "256 alt aralıkta integral denetimi [{low}, {high}]"
    ));
    a.enclosure = Some([low, high]);
    Ok(())
}
/// Compare all stationary boxes, including irrational stationary points.
pub(super) fn extrema(
    e: &Expr,
    v: &str,
    l: f64,
    h: f64,
    max: bool,
    a: &mut Answer,
) -> Option<Vec<f64>> {
    let p = rm::poly::UniPoly::from_expr(e, v)?;
    let d = p.derivative()?;
    let boxes = exact::isolate(&d, Some([l, h]))?;
    let mut candidates = vec![l, h];
    let mut intervals = vec![range(e, v, l, l)?, range(e, v, h, h)?];
    for (low, high) in boxes {
        let mut x = low.to_f64().next_down().max(l);
        let mut y = high.to_f64().next_up().min(h);
        if d.eval_f64(x).is_sign_positive() != d.eval_f64(y).is_sign_positive() {
            for _ in 0..48 {
                let m = x.midpoint(y);
                let s = range(&d.to_expr(v), v, m, m)?;
                if s.contains_zero() {
                    break;
                }
                let at = range(&d.to_expr(v), v, x, x)?;
                if at.contains_zero() {
                    break;
                }
                if (at.lo > 0.) == (s.lo > 0.) {
                    x = m;
                } else {
                    y = m;
                }
            }
        }
        candidates.push(x.midpoint(y));
        intervals.push(range(e, v, x, y)?);
    }
    let op = if max { f64::max } else { f64::min };
    a.enclosure = Some([
        intervals.iter().map(|i| i.lo).reduce(op)?,
        intervals.iter().map(|i| i.hi).reduce(op)?,
    ]);
    a.step(format!(
        "Uçlar dahil {} aday aralığı karşılaştırıldı",
        intervals.len()
    ));
    Some(candidates)
}

pub(super) fn exponential_area(e: &Expr, v: &str, l: f64, h: f64) -> Option<f64> {
    if !l.is_finite() || !h.is_finite() {
        return None;
    }
    let Expr::Call(name, arg) = e else {
        return None;
    };
    if name != "exp" {
        return None;
    }
    let p = rm::poly::UniPoly::from_expr(arg, v)?;
    if p.degree() != 1 {
        return None;
    }
    let k = p.coeffs[1].to_f64();
    let (x, y) = (p.eval_f64(l), p.eval_f64(h));
    let area = -x.max(y).exp() * (-(k * (h - l)).abs()).exp_m1() / k.abs();
    area.is_finite()
        .then_some(if h >= l { area } else { -area })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn corrupted_results_fail() {
        let m = M::identity(2);
        let bad = V::Matrix(vec![
            vec![Expr::Num(1.), Expr::Num(0.)],
            vec![Expr::Num(0.), Expr::Num(2.)],
        ]);
        assert_eq!(reconstruct("inv", &m, &bad), Some(false));
        let mut q = Request {
            task: ZTransform,
            variables: vec!["n".into(), "z".into()],
            ..Default::default()
        };
        let mut a = Answer::new(&q);
        assert!(transform(&q, &Expr::Num(1.), &Expr::Num(123.), None, &mut a).is_err());
        q.task = Fourier;
        assert!(
            transform(
                &q,
                &parse("exp(-n^2)").unwrap(),
                &Expr::Num(123.),
                None,
                &mut a
            )
            .is_err()
        );
        assert!(integral(&parse("exp(x)").unwrap(), "x", 0., 1., 100., &mut a).is_err());
    }
}
