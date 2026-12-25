//! Assurance for the returned object, separate from the solver's method.
use super::*;
use numerics::tape::{Tape, bounds};
use rm::Interval as I;

#[derive(Debug, Default, Serialize, PartialEq, Eq, Clone, Copy)]
pub enum Level {
    Proven,
    Certified,
    Exact,
    Verified,
    Numerical,
    Heuristic,
    #[default]
    Unknown,
}
#[derive(Debug, Default, Serialize)]
pub struct Report {
    pub level: Level,
    pub plan: Option<strategy::Plan>,
    pub checks: Vec<String>,
    pub warnings: Vec<String>,
    pub working_digits: Vec<u32>,
    pub complete: Option<bool>,
    pub coefficients_verified: bool,
    pub regression: Option<Regression>,
}
#[derive(Debug, Serialize, Deserialize)]
pub struct Regression {
    pub input: String,
    pub variable: String,
    pub point: i32,
    pub expected: Option<String>,
    pub observed: Option<String>,
}
fn at_point(e: &Expr, v: &str, point: i32) -> Option<Option<String>> {
    let env = HashMap::from([(
        v.to_owned(),
        rm::BigRational::from_rational(rm::Rational::from_int(point.into())),
    )]);
    match rm::eval_exact_big_rational(e, &env) {
        Some(n) => Some(Some(n.to_string())),
        None if proof::hole(e, v, point) => Some(None),
        None => None,
    }
}
impl Regression {
    /// Test a corrected expression at the stored point, including a domain hole.
    pub fn passes(&self, candidate: &str) -> Result<bool, String> {
        if candidate.len() > 4096 {
            return Err("Expression too long".into());
        }
        let e = proof::source(candidate, &self.variable).map_err(|r| r.1)?;
        plan::check_power_budget(&e).map_err(|r| r.1)?;
        at_point(&e, &self.variable, self.point)
            .map(|result| result == self.expected)
            .ok_or_else(|| "Exact evaluation unavailable".into())
    }
}
pub(super) fn finish(a: &mut Answer) {
    use Level::*;
    a.assurance.level = match (a.status, a.evidence) {
        (Status::Solved | Status::NoSolution, Evidence::Certified) => Certified,
        (Status::Solved | Status::NoSolution, Evidence::Exact) => Exact,
        (Status::Solved, Evidence::Symbolic | Evidence::Sampled)
            if a.assurance.coefficients_verified =>
        {
            Verified
        }
        (Status::Solved | Status::Partial, Evidence::Numeric) => Numerical,
        (Status::Solved | Status::Partial, Evidence::Sampled | Evidence::Symbolic) => Heuristic,
        _ => Unknown,
    };
}
fn roots_for(e: &Expr, v: &str, b: Option<[f64; 2]>) -> Option<Vec<f64>> {
    let (p, _) = proof::valid_polynomial(e, v)?;
    if p.degree() == 0 {
        return Some(vec![]);
    }
    let boxes = exact::isolate(&p, b)?;
    if boxes.is_empty() {
        return Some(vec![]);
    }
    Some(
        exact::refine(&p, &boxes)?
            .into_iter()
            .map(|r| r.0)
            .collect(),
    )
}
fn compare(e: &Expr, v: &str, a: &mut Answer, mut expected: Vec<f64>, xs: &[f64]) {
    let mut extra = vec![];
    for &x in xs {
        if verification::residual(e, v, rm::Complex::from_real(x))
            .is_ok_and(|r| r.is_finite() && r <= 1e-8)
            && let Some(i) = expected
                .iter()
                .position(|y| (x - y).abs() <= 1e-9 * x.abs().max(y.abs()).max(1.))
        {
            expected.remove(i);
        } else {
            extra.push(x)
        }
    }
    let r = &mut a.assurance;
    r.checks
        .push("Sturm + rational domain; coordinate tolerance 1e-9".into());
    r.complete = Some(extra.is_empty() && expected.is_empty());
    if !extra.is_empty() {
        r.warnings.push(format!("extra or duplicate: {extra:?}"))
    }
    if !expected.is_empty() {
        r.warnings.push(format!("missing: {expected:?}"))
    }
}
pub(super) fn inspect(q: &Request, a: &mut Answer, es: &[Expr]) -> Run {
    if a.value.is_some_and(|x| !x.is_finite())
        || a.roots
            .iter()
            .any(|r| ![r.re, r.im, r.residual].iter().all(|x| x.is_finite()))
    {
        a.assurance
            .warnings
            .push("non-finite numeric output".into());
        return Err(fail(Reason::FailedCheck, "Non-finite numeric output"));
    }
    let parsed;
    let e = if let Some(e) = es.first() {
        e
    } else if q.task == Task::Certified {
        if let Ok(x) = parse(&q.input) {
            parsed = x;
            &parsed
        } else {
            return Ok(());
        }
    } else {
        return Ok(());
    };
    let v = &a.variable;
    if q.task == Task::Equation
        && q.domain == Domain::Real
        && q.assumptions.is_empty()
        && q.bindings.is_empty()
        && (!a.roots.is_empty() || a.status == Status::NoSolution)
        && proof::source(&q.input, v).is_ok()
        && let Some(ys) = roots_for(e, v, q.bounds)
    {
        let xs = a.roots.iter().map(|r| r.re).collect::<Vec<_>>();
        compare(e, &v.clone(), a, ys, &xs);
        if a.assurance.complete == Some(false) {
            a.partial(Reason::IncompleteSearch, "Root set mismatch")
        }
    }
    if matches!(q.task, Task::Evaluate | Task::Certified) {
        let r = &mut a.assurance;
        match (rm::eval(e, &HashMap::new()), a.value) {
            (_, None) => r.warnings.push("outside binary64 range".into()),
            (Ok(x), Some(y)) if x.is_finite() => {
                if y == 0. && a.result.bytes().any(|d| matches!(d, b'1'..=b'9')) {
                    r.warnings.push("binary64 underflow".into())
                }
                if (x - y).abs()
                    > 1e-12 * x.abs().max(y.abs())
                        + if a.evidence == Evidence::Certified {
                            0.51 * 10f64.powi(-(q.digits as i32))
                        } else {
                            0.
                        }
                {
                    r.warnings
                        .push("binary64 precision loss or cancellation".into())
                } else if matches!(a.evidence, Evidence::Exact | Evidence::Certified) {
                    r.checks.push("binary64 cross-check".into())
                }
            }
            _ => r
                .warnings
                .push("binary64 overflow or evaluation failure".into()),
        }
    }
    if matches!(q.task, Task::Derivative | Task::Integral)
        && q.order.unwrap_or(1) == 1
        && let Some(y) = &a.expression
    {
        use rm::poly::UniPoly as P;
        let (f, d) = if q.task == Task::Derivative {
            (e, y)
        } else {
            (y, e)
        };
        if let Some(p) = P::from_expr(f, &a.variable).and_then(|p| p.derivative())
            && let Some(dp) = P::from_expr(d, &a.variable)
        {
            if p.coeffs != dp.coeffs {
                return Err(fail(Reason::FailedCheck, "Polynomial coefficient mismatch"));
            }
            a.assurance.coefficients_verified = true;
            a.assurance
                .checks
                .push("exact polynomial coefficients".into());
        }
    }
    Ok(())
}
fn identity(l: &str, r: &str, v: &str, a: &mut Answer) -> Run {
    let (f, g) = (proof::source(l, v)?, proof::source(r, v)?);
    plan::check_power_budget(&f)?;
    plan::check_power_budget(&g)?;
    for k in 0..65 {
        rm::limits::tick();
        let point = if k % 2 == 0 { k / 2 } else { -(k + 1) / 2 };
        let (Some(expected), Some(observed)) = (at_point(&f, v, point), at_point(&g, v, point))
        else {
            continue;
        };
        if expected != observed {
            a.assurance.regression = Some(Regression {
                input: format!("audit({l},{r},{v})"),
                variable: v.into(),
                point,
                expected,
                observed,
            });
            a.success(format!("{v}={point}"), Evidence::Exact);
            return Ok(());
        }
    }
    Err(fail(Reason::Unverified, "No exact counterexample found"))
}
fn tighten(t: &Tape, x: &[I]) -> Run<I> {
    let mut y = t.interval(x, None)?.0;
    let mid: Vec<_> = x
        .iter()
        .map(|b| {
            let m = b.midpoint();
            I { lo: m, hi: m }
        })
        .collect();
    if let Ok((mut center, _)) = t.interval(&mid, None) {
        for (i, b) in x.iter().enumerate() {
            let Ok((_, d)) = t.interval(x, Some(i)) else {
                return Ok(y);
            };
            center = center.add(d.mul(b.sub(mid[i])));
        }
        if center.lo <= center.hi && center.lo <= y.hi && center.hi >= y.lo {
            y.lo = y.lo.max(center.lo);
            y.hi = y.hi.min(center.hi);
        }
    }
    Ok(y)
}
fn enclose(s: &str, vars: &str, count: &str, a: &mut Answer) -> Run {
    let n = count
        .parse::<usize>()
        .ok()
        .filter(|n| (1..=256).contains(n))
        .ok_or_else(|| fail(Reason::ResourceLimit, "1..256 boxes"))?;
    let (v, x) = bounds(vars)?;
    let t = Tape::new(s, &v)?;
    let mut todo = vec![(x, n)];
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    while let Some((mut x, k)) = todo.pop() {
        if k > 1
            && let Some((i, b)) = x
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.width().total_cmp(&b.1.width()))
        {
            let m = b.midpoint();
            if m > b.lo && m < b.hi {
                let mut right = x.clone();
                right[i].lo = m;
                x[i].hi = m;
                todo.push((x, k / 2));
                todo.push((right, k - k / 2));
                continue;
            }
        }
        let y = tighten(&t, &x)?;
        lo = lo.min(y.lo);
        hi = hi.max(y.hi)
    }
    a.enclosure = Some([lo, hi]);
    a.variables = v;
    a.assurance
        .checks
        .push("outward intervals, centered intersection; binary64 inputs".into());
    a.success(format!("[{lo}, {hi}]"), Evidence::Certified);
    Ok(())
}
pub(super) fn command(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    match (q.task, args.as_slice()) {
        (Task::Smart, args) => strategy::command(args, a),
        (Task::Enclose, [s, v, n]) => enclose(s, v, n, a),
        (Task::Audit, [l, r, v]) => identity(l, r, v, a),
        (Task::Audit, ["roots", s, v, xs]) => {
            let syntax = || {
                fail(
                    Reason::UnsupportedForm,
                    "Rational equation and finite roots expected",
                )
            };
            let e = proof::source(s, v)?;
            let ys = roots_for(&e, v, None).ok_or_else(syntax)?;
            let xs = xs
                .split(';')
                .filter(|_| *xs != "empty")
                .map(|x| {
                    x.trim()
                        .parse::<f64>()
                        .ok()
                        .filter(|x| x.is_finite())
                        .ok_or_else(syntax)
                })
                .collect::<Run<Vec<_>>>()?;
            compare(&e, v, a, ys, &xs);
            a.success(
                format!("{}", a.assurance.complete == Some(true)),
                Evidence::Sampled,
            );
            Ok(())
        }
        _ => Err(fail(Reason::Syntax, "Invalid assurance command")),
    }
}
