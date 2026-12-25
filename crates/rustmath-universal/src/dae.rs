//! Semi-explicit and augmented implicit DAEs with constraint reduction.
#[path = "dae_constraints.rs"]
mod constraints;
use super::*;
fn initial(s: &str) -> Run<Vec<(String, f64)>> {
    s.split(';')
        .map(|part| {
            let (name, value) = part.split_once('=').ok_or_else(syntax)?;
            let name = name.trim();
            rm::evaluation_scope::check_variable_binding(name).map_err(|_| syntax())?;
            if matches!(name, "t" | "e" | "pi" | "π")
                || !matches!(parse(name)?,Expr::Var(v) if v==name)
            {
                return Err(syntax());
            }
            Ok((name.to_string(), number(value.trim())?))
        })
        .collect()
}

// Introduce derivative unknowns p: y'=p, F(t,y,p,z)=0.
pub(super) fn implicit(args: &[&str], a: &mut Answer) -> Run {
    let (args, project) = options(args);
    let [eq, lo, hi, y, dy, z, n] = args else {
        return Err(syntax());
    };
    let p = initial(dy)?;
    if p.len() != initial(y)?.len() {
        return Err(syntax());
    }
    let f = p
        .iter()
        .map(|(v, _)| v.as_str())
        .collect::<Vec<_>>()
        .join(";");
    let guesses = format!("{dy};{z}");
    a.step(format!(
        "Örtük sistemde türev değişkenleri: {f}. F(t,y,y′,z) = 0"
    ));
    integrate(&[&f, eq, lo, hi, y, &guesses, n], true, project, 2, a)
}

fn options<'a>(args: &'a [&'a str]) -> (&'a [&'a str], bool) {
    match args {
        [body @ .., "project"] if body.len() == 7 => (body, true),
        _ => (args, false),
    }
}
pub(super) fn solve(args: &[&str], a: &mut Answer) -> Run {
    let (args, depth) = match args {
        [body @ .., "high"] => (body, 6),
        _ => (args, 2),
    };
    let (args, project) = options(args);
    integrate(args, false, project, depth, a)
}
fn integrate(args: &[&str], implicit: bool, project: bool, depth: usize, a: &mut Answer) -> Run {
    let [f, g, lo, hi, states, guesses, n] = args else {
        return Err(syntax());
    };
    let (lo, hi, n) = (number(lo)?, number(hi)?, count(n)?);
    let mut init = initial(states)?;
    let ny = init.len();
    init.extend(initial(guesses)?);
    let nz = init.len() - ny;
    let mut labels = vec!["t"];
    labels.extend(init.iter().map(|(s, _)| s.as_str()));
    // Implicit form includes one named derivative per differential state.
    // Keep the eight-variable limit on physical and algebraic unknowns.
    let physical = if implicit {
        init.len() - ny
    } else {
        init.len()
    };
    if physical > 8 || labels.iter().collect::<BTreeSet<_>>().len() != labels.len() {
        return Err(syntax());
    }
    let parse_list = |s: &str| {
        s.split(';')
            .map(|x| formula(x.trim(), &labels))
            .collect::<Run<Vec<_>>>()
    };
    let (f, g) = (parse_list(f)?, parse_list(g)?);
    if f.len() != ny || g.len() != nz {
        return Err(syntax());
    }
    if g.iter().any(|row| {
        !names(row)
            .iter()
            .any(|v| labels[1 + ny..].contains(&v.as_str()))
    }) {
        return constraints::Problem {
            labels: &labels,
            f: &f,
            g: &g,
            bounds: [lo, hi],
            n,
            implicit,
            project,
            depth,
        }
        .solve(init.iter().map(|(_, x)| *x).collect(), a);
    }
    if project {
        return Err(fail(
            Reason::Syntax,
            "project yalnızca yüksek indisli durum kısıtları için kullanılır",
        ));
    }
    let gz = rm::calculus::jacobian(&g, &labels[1 + ny..]).map_err(missing)?;
    let env = |t: f64, x: &[f64]| {
        labels
            .iter()
            .map(|s| s.to_string())
            .zip(std::iter::once(t).chain(x.iter().copied()))
            .collect::<HashMap<_, _>>()
    };
    let values = |eq: &[Expr], point: &HashMap<String, f64>| {
        eq.iter()
            .map(|e| rm::eval(e, point).unwrap_or(f64::NAN))
            .collect::<Vec<_>>()
    };
    let regular = |point: &HashMap<String, f64>| {
        let j = gz.iter().map(|r| values(r, point)).collect::<Vec<_>>();
        if j.iter().flatten().any(|x| !x.is_finite()) {
            return false;
        }
        let Ok(inv) = rm::linalg::Matrix::new(j).and_then(|m| m.inverse()) else {
            return false;
        };
        let residual = values(&g, point);
        inv.data.iter().enumerate().all(|(i, row)| {
            let correction = row.iter().zip(&residual).map(|(a, b)| a * b).sum::<f64>();
            correction.abs() <= 1e-10 * (1. + point[labels[ny + 1 + i]].abs())
        })
    };
    let mut start = init.iter().map(|(_, x)| *x).collect::<Vec<_>>();
    let project = |z: &[f64]| values(&g, &env(lo, &[&start[..ny], z].concat()));
    let consistent =
        rm::solvers::solve_trust_region(project, |_| None, &start[ny..], 1e-12, 1e-12, 64)
            .map_err(|_| unstable())?;
    start[ny..].copy_from_slice(&consistent.x);
    let p = env(lo, &start);
    if !consistent.converged || !regular(&p) || values(&f, &p).iter().any(|v| !v.is_finite()) {
        return Err(fail(
            Reason::Domain,
            "Başlangıç kısıtları çözülemedi veya cebirsel Jacobian tekil",
        ));
    }
    a.step(format!(
        "{ny} diferansiyel ve {nz} cebirsel denklem. Tutarlı başlangıç {start:?}"
    ));
    a.step("İlk adımda geri Euler, sonra 3yᵢ − 4yᵢ₋₁ + yᵢ₋₂ = 2Δt fᵢ ve gᵢ = 0");
    compare(a, &labels, n, |n| {
        let dt = step(lo, hi, n)?;
        let mut current = start.clone();
        let mut prev = start.clone();
        let mut rows = vec![[vec![lo], start.clone()].concat()];
        for i in 1..=n {
            let t = if i == n { hi } else { lo + dt * i as f64 };
            let residual = |x: &[f64]| {
                let point = env(t, x);
                let mut r = values(&f, &point);
                for k in 0..ny {
                    r[k] = if i == 1 {
                        x[k] - current[k] - dt * r[k]
                    } else {
                        1.5 * (x[k] - current[k]) - 0.5 * (current[k] - prev[k]) - dt * r[k]
                    };
                }
                r.extend(values(&g, &point));
                r
            };
            let sol =
                rm::solvers::solve_trust_region(residual, |_| None, &current, 1e-12, 1e-12, 48)
                    .map_err(|_| unstable())?;
            if !sol.converged
                || !regular(&env(t, &sol.x))
                || residual(&sol.x)[..ny]
                    .iter()
                    .enumerate()
                    .any(|(k, r)| !r.is_finite() || r.abs() > 1e-9 * (1. + sol.x[k].abs()))
            {
                return Err(unstable());
            }
            prev = current;
            current = sol.x;
            rows.push([vec![t], current.clone()].concat());
        }
        Ok(rows)
    })
}
