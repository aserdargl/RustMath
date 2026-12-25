//! Checks use the input, not the simplifications returned by the planner.
use super::*;
use rm::Complex;
pub fn residual(e: &Expr, v: &str, z: Complex) -> Result<f64, String> {
    let env = HashMap::from([(v.to_string(), z)]);
    let at = |f: &Expr| {
        if z.im == 0. {
            rm::eval(f, &HashMap::from([(v.into(), z.re)])).map(Complex::from_real)
        } else {
            rm::eval_complex(f, &env)
        }
    };
    let (l, r) = match e {
        Expr::Sub(l, r) | Expr::Equation(l, r) => (at(l)?, at(r)?),
        _ => (at(e)?, Complex::ZERO),
    };
    let err = (l - r).abs();
    if !l.is_finite()
        || !r.is_finite()
        || !err.is_finite()
        || err > 1e-8 * (1. + l.abs().max(r.abs()))
    {
        return Err(format!("Kök kalanı: {err}"));
    }
    Ok(err)
}
/// Multiplying the linear factors detects duplicated or omitted numerical roots.
pub fn coefficients(c: &[f64], roots: &[Complex]) -> Result<(), String> {
    if c.len() != roots.len() + 1
        || roots.is_empty()
        || c.last() == Some(&0.)
        || c.iter().any(|x| !x.is_finite())
    {
        return Err("Kök sayısı veya katsayılar geçersiz".into());
    }
    let mut p = vec![Complex::from_real(c[c.len() - 1])];
    // Track the absolute convolution as a componentwise error scale.
    // A fixed absolute tolerance would accept two zeros for x² = 1e-30.
    let mut weights = vec![c[c.len() - 1].abs()];
    for &z in roots {
        let mut w = vec![0.; weights.len() + 1];
        for (i, &weight) in weights.iter().enumerate() {
            w[i] += weight * z.abs();
            w[i + 1] += weight;
        }
        weights = w;
        let mut next = vec![Complex::ZERO; p.len() + 1];
        for (i, &k) in p.iter().enumerate() {
            next[i] = next[i] - k * z;
            next[i + 1] = next[i + 1] + k
        }
        p = next;
    }
    for ((x, &y), weight) in p.iter().zip(c).zip(weights) {
        if !x.is_finite()
            || !weight.is_finite()
            || (*x - Complex::from_real(y)).abs() > 1e-7 * weight.max(y.abs())
        {
            return Err("Köklerden elde edilen katsayılar farklı".into());
        }
    }
    Ok(())
}
pub(super) fn samples(e: &Expr, f: &Expr, q: &Request, v: &str, derivative: bool) -> Run<usize> {
    let mut count = 0;
    let vars = names(e);
    for x in [
        -3.1_f64, -2., -1.1, -0.4, 0.23, 0.67, 1., 1.4, 2., 3., 5., 8.,
    ] {
        let mut env: HashMap<String, f64> = vars
            .iter()
            .enumerate()
            .map(|(i, k)| (k.clone(), 1.2 + i as f64))
            .collect();
        env.insert(v.into(), x);
        if q.assumptions
            .iter()
            .any(|(k, p)| env.get(k).is_some_and(|&t| !plan::accepts(p, t)))
        {
            continue;
        }
        let Ok(y) = rm::eval(f, &env) else { continue };
        let reference = if derivative {
            let h = 1e-5 * (1. + x.abs());
            env.insert(v.into(), x - h);
            let Ok(l) = rm::eval(e, &env) else { continue };
            env.insert(v.into(), x + h);
            let Ok(r) = rm::eval(e, &env) else { continue };
            // Richardson extrapolation cancels the O(h²) curvature term.
            env.insert(v.into(), x - h / 2.);
            let Ok(ll) = rm::eval(e, &env) else { continue };
            env.insert(v.into(), x + h / 2.);
            let Ok(rr) = rm::eval(e, &env) else { continue };
            (4. * (rr - ll) / h - (r - l) / (2. * h)) / 3.
        } else {
            let Ok(y) = rm::eval(e, &env) else { continue };
            y
        };
        if !reference.is_finite() || !y.is_finite() {
            continue;
        }
        if (reference - y).abs() > 2e-6 * (1. + reference.abs()) {
            return Err(fail(
                Reason::FailedCheck,
                format!("{v}={x}: {reference} ≠ {y}"),
            ));
        }
        count += 1;
    }
    Ok(count)
}
/// Independent composite midpoint rule. It is only a cross-check, not a bound.
pub(super) fn integral(e: &Expr, v: &str, l: f64, h: f64, n: usize) -> Option<f64> {
    let mut env = HashMap::from([(v.to_owned(), 0.)]);
    if l > h {
        return integral(e, v, h, l, n).map(|y| -y);
    }
    if l.is_infinite() && h.is_infinite() {
        return Some(integral(e, v, l, 0., n)? + integral(e, v, 0., h, n)?);
    }
    if l.is_infinite() || h.is_infinite() {
        let (base, sign) = if h.is_infinite() { (l, 1.) } else { (h, -1.) };
        let mut sum = 0.;
        for i in 0..n {
            let u = (i as f64 + 0.5) / n as f64;
            *env.get_mut(v)? = base + sign * u / (1. - u);
            sum += rm::eval(e, &env).ok()? / (1. - u).powi(2);
        }
        return sum.is_finite().then_some(sum / n as f64);
    }
    let dx = (h - l) / n as f64;
    let mut sum = 0.;
    for i in 0..n {
        *env.get_mut(v)? = l + dx * (i as f64 + 0.5);
        sum += rm::eval(e, &env).ok()?;
    }
    let result = sum * dx;
    result.is_finite().then_some(result)
}

/// Run the main adaptive quadrature on the caller's thread so the CAS
/// deadline and cancellation token stay active. Only bounded DAG work
/// (two fixed grids) may be sent to a helper. Small inputs run serially.
pub(super) fn with_midpoints<T>(
    e: &Expr,
    v: &str,
    l: f64,
    h: f64,
    primary: impl FnOnce() -> Run<T>,
) -> Run<(T, Option<(f64, f64)>)> {
    let compiled = if l.is_finite() && h.is_finite() {
        runtime::Program::compile(e, v, 640, runtime::Budget::default()).ok()
    } else {
        None
    };
    let Some(program) = compiled else {
        return Ok((primary()?, None));
    };
    let eval = |n: usize| {
        let dx = (h - l) / n as f64;
        let values = program
            .apply(
                n,
                |i| l + dx * (i as f64 + 0.5),
                false,
                &rm::limits::Cancel::new(),
            )
            .ok()?;
        let result = values.iter().sum::<f64>() * dx;
        result.is_finite().then_some(result)
    };
    let grids = || eval(128).zip(eval(512));
    if !cfg!(target_family = "wasm") && program.stats().cost * 640 > 100_000 {
        std::thread::scope(|scope| {
            let worker = std::thread::Builder::new().spawn_scoped(scope, grids);
            let result = primary()?;
            Ok((result, worker.ok().and_then(|w| w.join().ok()).flatten()))
        })
    } else {
        Ok((primary()?, grids()))
    }
}
