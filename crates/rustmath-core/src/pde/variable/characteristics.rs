//! Triangular affine flows. Integrate the source *along* the characteristic,
//! including attenuation from each injection time to the observation time.
use super::*;

pub(in crate::pde) fn transport(func: &str, all: &[String], r: &Expr, conditions: &[Condition]) -> Answer {
    let (time, coords) = all.split_last().ok_or(DATA)?;
    let vars = all.iter().map(String::as_str).collect::<Vec<_>>();
    let mut unknowns = all.iter().map(|v| format!("{func}_{v}")).collect::<Vec<_>>();
    unknowns.push(func.into());
    let (mut coefficients, rest) = crate::linear::decompose(r, &unknowns)?;
    let c = coefficients.pop().ok_or(DATA)?;
    let lead = coefficients.pop().ok_or(DATA)?;
    if !bounded(&lead, &[time])
        || !range(&lead, time, 0., f64::INFINITY).is_some_and(|r| r.lo > 0. || r.hi < 0.)
        || !regular(r, time, (0., f64::INFINITY), false)
    {
        return Err(DOMAIN.into());
    }
    let norm = |e| simplify(&div(e, lead.clone()));
    let source = norm(neg(rest));
    let rate = norm(c);
    let speeds = coefficients.into_iter().map(norm).collect::<Vec<_>>();
    if speeds.iter().chain([&source, &rate]).any(|e| !bounded(e, &vars)) {
        return Err(DOMAIN.into());
    }
    let initial = match conditions {
        [] => None,
        [c] if c.args.len() == all.len()
            && c.derivative.is_empty()
            && is_zero(&c.args[coords.len()])
            && coords.iter().zip(&c.args).all(|(v, a)| *a == var(v)) =>
        {
            let f = products(&c.value, &vars);
            if !bounded(&f, &vars[..coords.len()]) || !regular(&f, time, (0., f64::INFINITY), false) {
                return Err(DOMAIN.into());
            }
            Some(f)
        }
        _ => return Err(DATA.into()),
    };

    // Path at σ with the prescribed endpoint at t. Eliminate coordinates
    // whose drift depends only on already solved coordinates and time.
    let mut path = vec![None; coords.len()];
    let clock = var(time);
    let sigma = var("σ");
    let mut restrictions = Vec::new();
    // For a coupled pair with a constant matrix apply Cayley–Hamilton:
    // exp(Mh)=exp(tr(M)h/2)[C(h)I+S(h)(M-tr(M)I/2)].
    if let [x, y] = coords
        && free(&speeds[0]).contains(y)
        && free(&speeds[1]).contains(x)
    {
        let mut rows = vec![];
        for speed in &speeds {
            let (row, offset) = crate::linear::decompose(speed, coords)?;
            if !is_zero(&offset) || row.iter().any(|v| value(v).is_none()) {
                return Err(UNSUPPORTED.into());
            }
            rows.push(row);
        }
        let half = simplify(&div(add(rows[0][0].clone(), rows[1][1].clone()), num(2.)));
        let q = simplify(&add(
            sq(sub(rows[0][0].clone(), half.clone())),
            mul(rows[0][1].clone(), rows[1][0].clone()),
        ));
        let h = sub(sigma.clone(), clock.clone());
        let (c, s) = if is_zero(&q) {
            (num(1.), h.clone())
        } else {
            let oscillatory = value(&q).ok_or(UNSUPPORTED)? < 0.;
            let w = sqrt(if oscillatory { neg(q) } else { q });
            let arg = mul(w.clone(), h.clone());
            (
                call(if oscillatory { "cos" } else { "cosh" }, arg.clone()),
                div(call(if oscillatory { "sin" } else { "sinh" }, arg), w),
            )
        };
        for (i, v) in coords.iter().enumerate() {
            let rate = sub(speeds[i].clone(), mul(half.clone(), var(v)));
            path[i] = Some(simplify(&mul(
                exp(mul(half.clone(), h.clone())),
                add(mul(c.clone(), var(v)), mul(s.clone(), rate)),
            )));
        }
    }
    for _ in coords {
        let mut found = false;
        for (i, x) in coords.iter().enumerate() {
            if path[i].is_some() {
                continue;
            }
            if let Some(scale) = evolution::monomial(&speeds[i], x, 2)
                && let Some(k) = value(&scale)
                && k != 0.
            {
                // Restrict to a connected region without backward-time poles.
                restrictions.push((x.clone(), k.signum()));
                let delta = mul(scale, sub(clock.clone(), sigma.clone()));
                path[i] = Some(div(var(x), add(num(1.), mul(delta, var(x)))));
                found = true;
                continue;
            }
            let (a, b) = evolution::affine(&speeds[i], x).ok_or("Karakteristik hız kendi koordinatında doğrusal olmalı.")?;
            if !bounded(&a, &[time]) {
                continue;
            }
            let deps = free(&b);
            if coords.iter().zip(&path).any(|(v, f)| deps.contains(v) && f.is_none()) {
                continue;
            }
            let bindings = coords
                .iter()
                .zip(&path)
                .filter_map(|(v, f)| f.as_ref().map(|f| (v.as_str(), f)))
                .chain([(time.as_str(), &sigma)])
                .collect::<Vec<_>>();
            let forcing = substitute_many(&b, &bindings);
            let scale = exp(primitive(&a, time, sigma.clone()));
            let y = div(var(x), at(&scale, "σ", clock.clone()));
            let integral = simplify(&div(forcing, scale.clone()));
            let area = if is_zero(&integral) {
                num(0.)
            } else {
                let q = primitive(&integral, "σ", sigma.clone());
                sub(q.clone(), at(&q, "σ", clock.clone()))
            };
            path[i] = Some(simplify(&mul(scale, add(y, area))));
            found = true;
        }
        if path.iter().all(Option::is_some) {
            break;
        }
        if !found {
            return Err("Bağlı karakteristikler açık biçimde çözülemedi.".into());
        }
    }
    let path = path.into_iter().collect::<Option<Vec<Expr>>>().ok_or(UNSUPPORTED)?;
    let bindings = coords
        .iter()
        .zip(&path)
        .map(|(v, f)| (v.as_str(), f))
        .chain([(time.as_str(), &sigma)])
        .collect::<Vec<_>>();
    let along = |e: &Expr| simplify(&substitute_many(e, &bindings));
    let damping = primitive(&along(&rate), "σ", sigma.clone());
    let factor = exp(neg(at(&damping, "σ", clock.clone())));
    let forcing = if is_zero(&source) {
        num(0.)
    } else {
        primitive(&simplify(&mul(exp(damping), along(&source))), "σ", clock.clone())
    };
    let foot = path.iter().map(|f| at(f, "σ", num(0.))).collect::<Vec<_>>();
    let solve = |f| simplify(&mul(factor.clone(), add(f, forcing.clone())));
    let profile = |f: &Expr| at(&along(f), "σ", num(0.));
    let probe = initial
        .clone()
        .unwrap_or_else(|| coords.iter().fold(num(1.), |s, v| add(s, call("sin", var(v)))));
    let trial = solve(profile(&probe));
    for (j, s) in SAMPLES.iter().enumerate() {
        let mut env = coords
            .iter()
            .enumerate()
            .map(|(i, v)| (v.clone(), 2. * SAMPLES[(j + i) % 5] - 1.))
            .collect::<Env>();
        for (x, sign) in &restrictions {
            env.insert(x.clone(), sign * (0.1 + s));
        }
        env.insert(time.clone(), s * 0.6);
        let y = eval(&trial, &env)?;
        let mut lhs = derivative(&trial, &env, time, 0.00025, 1)? + eval(&rate, &env)? * y;
        for (v, speed) in coords.iter().zip(&speeds) {
            lhs += eval(speed, &env)? * derivative(&trial, &env, v, 0.00025, 1)?;
        }
        close(lhs, eval(&source, &env)?, 2e-6)?;
        env.insert(time.clone(), 0.);
        close(eval(&trial, &env)?, eval(&probe, &env)?, 1e-7)?;
    }
    let u = if initial.is_some() {
        trial
    } else if foot.len() == 1 {
        solve(call("F", foot[0].clone()))
    } else {
        solve(Expr::CallMulti("F".into(), foot))
    };
    let domain = coords
        .iter()
        .map(|v| {
            let range = match restrictions.iter().find(|(x, _)| x == v) {
                Some((_, s)) if *s > 0. => "≥ 0",
                Some(_) => "≤ 0",
                None => "∈ ℝ",
            };
            format!("{v} {range}")
        })
        .collect::<Vec<_>>()
        .join(", ");
    answer(
        func,
        u,
        &format!("Karakteristikler, kaynak ve integrasyon çarpanı; {domain}, {time} ≥ 0"),
    )
}
