//! Numerical differential problems. Compare nested meshes on shared nodes.
use super::*;
#[path = "dae.rs"]
mod dae;
#[path = "grid_pde.rs"]
mod grid_pde;
fn syntax() -> Fault {
    fail(Reason::Syntax, "Geçersiz ağ veya denklem parametresi")
}
fn unstable() -> Fault {
    fail(
        Reason::NoConvergence,
        "Tekil sistem, tanımsız değer veya yakınsamayan adım",
    )
}
fn number(s: &str) -> Run<f64> {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(syntax)
}
fn count(s: &str) -> Run<usize> {
    s.parse::<usize>()
        .ok()
        .filter(|n| (2..=512).contains(n))
        .ok_or_else(syntax)
}
fn formula(s: &str, vars: &[&str]) -> Run<Expr> {
    let e = parse(s)?;
    plan::check_power_budget(&e)?;
    if names(&e).iter().any(|v| !vars.contains(&v.as_str()))
        || matches!(e, Expr::Equation(..) | Expr::Compare(..))
    {
        return Err(syntax());
    }
    Ok(e)
}
fn at(e: &Expr, x: f64) -> Run<f64> {
    rm::eval(e, &HashMap::from([("x".into(), x)]))
        .ok()
        .filter(|y| y.is_finite())
        .ok_or_else(unstable)
}
fn step(l: f64, h: f64, n: usize) -> Run<f64> {
    let dx = (h - l) / n as f64;
    if !dx.is_finite() || dx <= 0. || l + dx == l || h - dx == h {
        return Err(syntax());
    }
    Ok(dx)
}
// Constant off-diagonal, with a pivot check before each elimination.
fn sweep(mut diag: Vec<f64>, off: f64, mut rhs: Vec<f64>) -> Run<Vec<f64>> {
    let n = diag.len();
    for i in 0..n {
        if i > 0 {
            let k = off / diag[i - 1];
            diag[i] -= k * off;
            rhs[i] -= k * rhs[i - 1];
        }
        if !diag[i].is_finite() || diag[i].abs() <= 64. * f64::EPSILON * off.abs() {
            return Err(unstable());
        }
    }
    for i in (0..n).rev() {
        if i + 1 < n {
            rhs[i] -= off * rhs[i + 1];
        }
        rhs[i] /= diag[i];
        if !rhs[i].is_finite() {
            return Err(unstable());
        }
    }
    Ok(rhs)
}
type Grid = Vec<Vec<f64>>;
fn compare(a: &mut Answer, labels: &[&str], n: usize, solve: impl Fn(usize) -> Run<Grid>) -> Run {
    let coarse = solve(n)?;
    let fine = solve(2 * n)?;
    let mut change = 0_f64;
    for (row, other) in coarse.iter().zip(fine.iter().step_by(2)) {
        for (&x, &y) in row.iter().zip(other).skip(1) {
            if !(x - y).is_finite() {
                return Err(unstable());
            }
            change = change.max((x - y).abs());
        }
    }
    a.step(format!(
        "{n} ve {} bölme, ortak düğümlerde en büyük fark {change:.4e}",
        2 * n
    ));
    a.estimated_error = Some(change);
    a.variables = labels.iter().map(|s| s.to_string()).collect();
    a.components = fine
        .iter()
        .map(|r| r.iter().map(f64::to_string).collect())
        .collect();
    a.form = Some(SolutionForm::Numerical);
    a.success(
        format!(
            "{}: {} düğüm, ağ farkı {change:.4e}",
            labels.join(", "),
            fine.len()
        ),
        Evidence::Numeric,
    );
    a.partial(
        Reason::IncompleteSearch,
        "Ağ farkı kesin hata sınırı değildir",
    );
    Ok(())
}
pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    if q.variable.is_some() || !q.bindings.is_empty() || !q.variables.is_empty() {
        return Err(syntax());
    }
    let args = plan::arguments(&q.input)?;
    match (q.task, args.as_slice()) {
        (Task::Bvp, [p, f, l, h, left, right, n]) => {
            let (p, f) = (formula(p, &["x"])?, formula(f, &["x"])?);
            let (l, h, left, right) = (number(l)?, number(h)?, number(left)?, number(right)?);
            a.step(format!(
                "-y'' + ({})y = {}, y({l})={left}, y({h})={right}",
                tex(&p),
                tex(&f)
            ));
            a.step("Merkezi fark: −yᵢ₋₁ + (2 + Δx² pᵢ)yᵢ − yᵢ₊₁ = Δx² fᵢ");
            compare(a, &["x", "y"], count(n)?, |n| {
                let dx = step(l, h, n)?;
                if !dx.powi(2).is_normal() {
                    return Err(unstable());
                }
                let (mut d, mut b) = (vec![], vec![]);
                for i in 1..n {
                    let x = l + i as f64 * dx;
                    d.push(2. + dx * dx * at(&p, x)?);
                    b.push(dx * dx * at(&f, x)?);
                }
                b[0] += left;
                b[n - 2] += right;
                let mut out = vec![vec![l, left]];
                for (i, y) in sweep(d, -1., b)?.into_iter().enumerate() {
                    out.push(vec![l + (i + 1) as f64 * dx, y]);
                }
                out.push(vec![h, right]);
                Ok(out)
            })
        }
        (Task::Heat, [u, k, l, t, n, m]) => {
            grid_pde::evolution(&[u, "0", "0", "0", k, l, t, n, m], a, false)
        }
        (Task::Heat, _) => grid_pde::evolution(&args, a, false),
        (Task::Wave, _) => grid_pde::evolution(&args, a, true),
        (Task::Poisson, _) => grid_pde::poisson(&args, a),
        (Task::DaeSystem, _) => dae::solve(&args, a),
        (Task::DaeImplicit, _) => dae::implicit(&args, a),
        (Task::Dae, [f, g, l, h, y, z, n]) | (Task::Dae, [f, g, l, h, y, z, n, "project"]) => {
            let constraint = formula(g, &["t", "y", "z"])?;
            if !names(&constraint).contains("z") || args.len() == 8 {
                let state = format!("y={}", number(y)?);
                let guess = format!("z={}", number(z)?);
                let system: [&str; 8] = [f, g, l, h, &state, &guess, n, "project"];
                return dae::solve(&system[..args.len()], a);
            }
            let (f, g) = (formula(f, &["t", "y", "z"])?, constraint);
            let (l, h, y, z) = (number(l)?, number(h)?, number(y)?, number(z)?);
            let eval = |e: &Expr, t, y, z| {
                rm::eval(
                    e,
                    &HashMap::from([("t".into(), t), ("y".into(), y), ("z".into(), z)]),
                )
                .unwrap_or(f64::NAN)
            };
            let regular = |t, y, z: f64| {
                let dz = f64::EPSILON.cbrt() * z.abs().max(1.);
                let slope = (eval(&g, t, y, z + dz) - eval(&g, t, y, z - dz)) / (2. * dz);
                slope.is_finite()
                    && slope != 0.
                    && (eval(&g, t, y, z) / slope).abs() <= 1e-9 * (1. + z.abs())
            };
            if !regular(l, y, z) || !eval(&f, l, y, z).is_finite() {
                return Err(fail(
                    Reason::Domain,
                    "Tutarlı başlangıç ve sıfırdan farklı ∂g/∂z gerekli",
                ));
            }
            a.step(format!(
                "y' = {}, 0 = {}, y({l})={y}, z({l})={z}",
                tex(&f),
                tex(&g)
            ));
            a.step("Geri Euler: yᵢ−yᵢ₋₁=Δt fᵢ ve gᵢ=0 sistemini birlikte çöz");
            compare(a, &["t", "y", "z"], count(n)?, |n| {
                let dt = step(l, h, n)?;
                let mut state = vec![y, z];
                let mut out = vec![vec![l, y, z]];
                for i in 1..=n {
                    let t = if i == n { h } else { l + i as f64 * dt };
                    let eq = |x: &[f64]| {
                        vec![
                            x[0] - state[0] - dt * eval(&f, t, x[0], x[1]),
                            eval(&g, t, x[0], x[1]),
                        ]
                    };
                    let sol =
                        rm::solvers::solve_trust_region(eq, |_| None, &state, 1e-12, 1e-12, 40)
                            .map_err(|_| unstable())?;
                    if !sol.converged
                        || !regular(t, sol.x[0], sol.x[1])
                        || eq(&sol.x)[0].abs() > 1e-9 * (1. + sol.x[0].abs())
                    {
                        return Err(unstable());
                    }
                    state = sol.x;
                    out.push(vec![t, state[0], state[1]]);
                }
                Ok(out)
            })
        }
        _ => Err(syntax()),
    }
}
