//! Sources, time-dependent and Robin boundary data. References are independent: a
//! finite-difference solver written here, manufactured solutions and textbook formulas.
use std::collections::HashMap;

use rustmath_core::pde::{pdsolve, pdsolve_at};
use rustmath_core::{Expr, eval};

const PI: f64 = std::f64::consts::PI;
type F2 = fn(f64, f64) -> f64;

fn at(e: &Expr, vars: &[(&str, f64)]) -> f64 {
    let env: HashMap<String, f64> = vars.iter().map(|(k, v)| (k.to_string(), *v)).collect();
    eval(e, &env).unwrap_or_else(|err| panic!("{err} at {vars:?}: {e:?}"))
}

/// `αu + βu_x = g(t)`
struct End(f64, f64, fn(f64) -> f64);

/// `u_t = k u_xx + r u + s` (or `u_tt`), second order in space and time, on `[0, l]`.
#[allow(clippy::too_many_arguments)]
fn reference(wave: bool, k: f64, r: f64, s: F2, l: f64, ends: [End; 2], f: fn(f64) -> f64, g: fn(f64) -> f64, x: f64, t: f64, n: usize) -> f64 {
    let h = l / n as f64;
    // Laplacian with ghost points at derivative ends
    let lap = |u: &[f64], t: f64, i: usize| {
        let ghost = |side: usize| {
            let End(a, b, g) = &ends[side];
            let slope = (g(t) - a * u[if side == 0 { 0 } else { n }]) / b;
            if side == 0 { u[1] - 2. * h * slope } else { u[n - 1] + 2. * h * slope }
        };
        let left = if i == 0 { ghost(0) } else { u[i - 1] };
        let right = if i == n { ghost(1) } else { u[i + 1] };
        (left - 2. * u[i] + right) / (h * h)
    };
    let fix = |u: &mut [f64], t: f64| {
        for (side, i) in [(0, 0), (1, n)] {
            if ends[side].1 == 0. {
                u[i] = ends[side].2(t) / ends[side].0;
            }
        }
    };
    let rate = |u: &[f64], t: f64| -> Vec<f64> { (0..=n).map(|i| {
        if (i == 0 && ends[0].1 == 0.) || (i == n && ends[1].1 == 0.) { 0. } else { k * lap(u, t, i) + r * u[i] + s(i as f64 * h, t) }
    }).collect() };
    let mut u: Vec<f64> = (0..=n).map(|i| f(i as f64 * h)).collect();
    if wave {
        let steps = (t / (0.5 * h / k.sqrt())).ceil() as usize;
        let dt = t / steps as f64;
        let mut old = u.clone();
        let a = rate(&u, 0.);
        for i in 0..=n {
            u[i] += dt * g(i as f64 * h) + dt * dt / 2. * a[i];
        }
        fix(&mut u, dt);
        for j in 1..steps {
            let now = j as f64 * dt;
            let a = rate(&u, now);
            let mut next: Vec<f64> = (0..=n).map(|i| 2. * u[i] - old[i] + dt * dt * a[i]).collect();
            fix(&mut next, now + dt);
            old = std::mem::replace(&mut u, next);
        }
    } else {
        // Heun steps inside the stability limit
        let steps = (t / (0.2 * h * h / k)).ceil() as usize;
        let dt = t / steps as f64;
        fix(&mut u, 0.);
        for j in 0..steps {
            let now = j as f64 * dt;
            let a = rate(&u, now);
            let mut mid: Vec<f64> = (0..=n).map(|i| u[i] + dt * a[i]).collect();
            fix(&mut mid, now + dt);
            let b = rate(&mid, now + dt);
            for i in 0..=n {
                u[i] += dt / 2. * (a[i] + b[i]);
            }
            fix(&mut u, now + dt);
        }
    }
    let i = (x / h).round() as usize;
    assert!((i as f64 * h - x).abs() < 1e-9);
    u[i]
}

struct Case {
    eq: &'static str,
    ics: &'static [&'static str],
    wave: bool,
    k: f64,
    r: f64,
    s: F2,
    l: f64,
    ends: [End; 2],
    f: fn(f64) -> f64,
    g: fn(f64) -> f64,
}

const NONE: F2 = |_, _| 0.;
const ZERO: fn(f64) -> f64 = |_| 0.;

fn cases() -> Vec<Case> {
    let base = |eq, ics, wave| Case { eq, ics, wave, k: 1., r: 0., s: NONE, l: 1., ends: [End(1., 0., ZERO), End(1., 0., ZERO)], f: ZERO, g: ZERO };
    vec![
        // time-dependent Dirichlet data
        Case { ends: [End(1., 0., |t| t), End(1., 0., ZERO)], f: |x| x * (1. - x), ..base("u_t = u_{xx}", &["u(x,0)=x(1-x)", "u(0,t)=t", "u(1,t)=0"], false) },
        Case { k: 0.5, l: 2., ends: [End(1., 0., |t| (3. * t).sin()), End(1., 0., |t| 1. - (-t).exp())], ..base("u_t = 0.5 u_{xx}", &["u(x,0)=0", "u(0,t)=\\sin(3t)", "u(2,t)=1-e^{-t}"], false) },
        // prescribed flux at one end and at both
        Case { ends: [End(0., 1., |_| -2.), End(1., 0., |_| 1.)], f: |_| 1., ..base("u_t = u_{xx}", &["u(x,0)=1", "u_x(0,t)=-2", "u(1,t)=1"], false) },
        Case { ends: [End(0., 1., |_| -1.), End(0., 1., |t| t)], ..base("u_t = u_{xx}", &["u(x,0)=0", "u_x(0,t)=-1", "u_x(1,t)=t"], false) },
        // convection: u_x + 2u = 40, insulated or heated on the other side
        Case { ends: [End(0., 1., ZERO), End(2., 1., |_| 40.)], f: |_| 100., ..base("u_t = u_{xx}", &["u(x,0)=100", "u_x(0,t)=0", "u_x(1,t)+2u(1,t)=40"], false) },
        Case { k: 0.3, ends: [End(-1., 1., |_| -5.), End(3., 1., |t| t)], f: |x| x, ..base("u_t = 0.3 u_{xx}", &["u(x,0)=x", "u_x(0,t)-u(0,t)=-5", "u_x(1,t)+3u(1,t)=t"], false) },
        // sources
        Case { s: |x, _| x, ..base("u_t = u_{xx} + x", &["u(x,0)=0", "u(0,t)=0", "u(1,t)=0"], false) },
        Case { s: |x, t| (-t).exp() * x, r: -1., ends: [End(1., 0., |_| 1.), End(0., 1., ZERO)], ..base("u_t = u_{xx} - u + x e^{-t}", &["u(x,0)=0", "u(0,t)=1", "u_x(1,t)=0"], false) },
        Case { s: |x, t| (x - t).sin(), ..base("u_t = u_{xx} + \\sin(x-t)", &["u(x,0)=0", "u(0,t)=0", "u(1,t)=0"], false) },
        Case { s: |_, _| 3., ends: [End(0., 1., ZERO), End(0., 1., ZERO)], f: |x| x, ..base("u_t = u_{xx} + 3", &["u(x,0)=x", "u_x(0,t)=0", "u_x(1,t)=0"], false) },
        Case { s: |_, t| 1. / (1. + t), ..base("u_t = u_{xx} + \\frac{1}{1+t}", &["u(x,0)=0", "u(0,t)=0", "u(1,t)=0"], false) },
        // source decays exactly like the first mode
        Case { s: |x, t| (-PI * PI * t).exp() * x, ..base("u_t = u_{xx} + x e^{-\\pi^2 t}", &["u(x,0)=0", "u(0,t)=0", "u(1,t)=0"], false) },
        // waves: moving end, gravity, resonance, elastic support, spring end
        Case { wave: true, k: 4., ends: [End(1., 0., |t| t * t), End(1., 0., ZERO)], ..base("u_{tt} = 4u_{xx}", &["u(x,0)=0", "u_t(x,0)=0", "u(0,t)=t^2", "u(1,t)=0"], true) },
        Case { wave: true, s: |_, _| -9.81, ..base("u_{tt} = u_{xx} - 9.81", &["u(x,0)=0", "u_t(x,0)=0", "u(0,t)=0", "u(1,t)=0"], true) },
        Case { wave: true, s: |x, t| (PI * t).sin() * x * (1. - x), ..base("u_{tt} = u_{xx} + x(1-x)\\sin(\\pi t)", &["u(x,0)=0", "u_t(x,0)=0", "u(0,t)=0", "u(1,t)=0"], true) },
        Case { wave: true, r: -2., f: |x| x * (1. - x), ..base("u_{tt} = u_{xx} - 2u", &["u(x,0)=x(1-x)", "u_t(x,0)=0", "u(0,t)=0", "u(1,t)=0"], true) },
        Case { wave: true, ends: [End(1., 0., ZERO), End(2., 1., ZERO)], f: |x| x * (1. - 0.75 * x), ..base("u_{tt} = u_{xx}", &["u(x,0)=x(1-0.75x)", "u_t(x,0)=0", "u(0,t)=0", "u_x(1,t)+2u(1,t)=0"], true) },
    ]
}

#[test]
fn intervals_match_finite_differences() {
    for c in cases() {
        let sol = pdsolve(c.eq, c.ics).unwrap_or_else(|e| panic!("{} {:?}: {e}", c.eq, c.ics));
        for (x, t) in [(0.25 * c.l, 0.1), (0.75 * c.l, 0.4)] {
            let ends = || [End(c.ends[0].0, c.ends[0].1, c.ends[0].2), End(c.ends[1].0, c.ends[1].1, c.ends[1].2)];
            let run = |n| reference(c.wave, c.k, c.r, c.s, c.l, ends(), c.f, c.g, x, t, n);
            let (coarse, fine) = if c.wave { (run(400), run(800)) } else { (run(40), run(80)) };
            let want = fine + (fine - coarse) / 3.;
            let got = at(sol.rhs(), &[("x", x), ("t", t)]);
            let tolerance = (0.1 * (fine - coarse).abs()).max(3e-5 * (1. + want.abs()));
            assert!((got - want).abs() < tolerance, "{} {:?} at ({x},{t}): {got} != {want}\n{}", c.eq, c.ics, sol.to_latex());
        }
    }
}

#[test]
fn rectangles_satisfy_equation_and_sides() {
    // exact solution u(x,y), its data entered as conditions
    let cases: [(&str, &[&str], F2); 5] = [
        ("u_{xx}+u_{yy}=-2", &["u(0,y)=0", "u(1,y)=0", "u(x,0)=x(1-x)", "u(x,2)=x(1-x)"], |x, _| x * (1. - x)),
        ("u_{xx}+u_{yy}=2x+2y", &["u(0,y)=0", "u(1,y)=y^2+y", "u(x,0)=0", "u(x,1)=x+x^2"], |x, y| x * y * y + x * x * y),
        ("u_{xx}+u_{yy}=0", &["u(0,y)=0", "u_x(1,y)=2y", "u(x,0)=0", "u_y(x,1)=2x"], |x, y| 2. * x * y),
        ("u_{xx}+u_{yy}=4", &["u_x(0,y)=0", "u_x(1,y)+u(1,y)=3+y^2", "u_y(x,0)=0", "u(x,1)=x^2+1"], |x, y| x * x + y * y),
        ("u_{xx}+u_{yy}=0", &["u_x(0,y)=0", "u_x(1,y)=0", "u_y(x,0)-u(x,0)=0", "u(x,1)=2"], |_, y| 1. + y),
    ];
    for (eq, ics, want) in cases {
        let sol = pdsolve(eq, ics).unwrap_or_else(|e| panic!("{eq} {ics:?}: {e}"));
        for (x, y) in [(0.3, 0.4), (0.8, 0.9), (0.5, 0.15)] {
            let got = at(sol.rhs(), &[("x", x), ("y", y)]);
            assert!((got - want(x, y)).abs() < 1e-6, "{eq} {ics:?} ({x},{y}): {got} != {}\n{}", want(x, y), sol.to_latex());
        }
    }
    // no finite answer: check the equation itself
    let sol = pdsolve("u_{xx}+u_{yy}=x y", &["u(0,y)=0", "u_x(1,y)=\\sin(y)", "u(x,0)=1", "u_y(x,1)+2u(x,1)=0"]).unwrap();
    let u = |x: f64, y: f64| at(sol.rhs(), &[("x", x), ("y", y)]);
    let h = 5e-3;
    let lap = (u(0.4 + h, 0.5) + u(0.4 - h, 0.5) + u(0.4, 0.5 + h) + u(0.4, 0.5 - h) - 4. * u(0.4, 0.5)) / (h * h);
    assert!((lap - 0.2).abs() < 1e-3, "{lap}");
    assert!(pdsolve("u_{xx}+u_{yy}=1", &["u_x(0,y)=0", "u_x(1,y)=0", "u_y(x,0)=0", "u_y(x,1)=0"]).is_err());
}

#[test]
fn unbounded_domains() {
    // manufactured on the line
    let line: [(&str, &[&str], F2); 4] = [
        ("u_t = u_{xx} + 2x", &["u(x,0)=0"], |x, t| 2. * x * t),
        ("u_t = 2u_{xx} + \\sin(x)", &["u(x,0)=0"], |x, t| x.sin() * (1. - (-2. * t).exp()) / 2.),
        ("u_t = u_{xx} - u + t", &["u(x,0)=\\cos(x)"], |x, t| x.cos() * (-2. * t).exp() + t - 1. + (-t).exp()),
        ("u_{tt} = 4u_{xx} + 6t", &["u(x,0)=x", "u_t(x,0)=1"], |x, t| x + t + t * t * t),
    ];
    for (eq, ics, want) in line {
        let sol = pdsolve(eq, ics).unwrap_or_else(|e| panic!("{eq}: {e}"));
        for (x, t) in [(0.4, 0.3), (-1.2, 1.1)] {
            let got = at(sol.rhs(), &[("x", x), ("t", t)]);
            assert!((got - want(x, t)).abs() < 1e-7, "{eq} ({x},{t}): {got} != {}\n{}", want(x, t), sol.to_latex());
        }
    }
    // semi-infinite solid: residual, surface condition and initial value
    for (end, alpha, beta, g) in [
        ("u(0,t)=5", 1., 0., (|_| 5.) as fn(f64) -> f64),
        ("u(0,t)=20+t", 1., 0., |t| 20. + t),
        ("u_x(0,t)=-3", 0., 1., |_| -3.),
        ("u_x(0,t)-2u(0,t)=-60", -2., 1., |_| -60.),
    ] {
        let sol = pdsolve("u_t = 0.5u_{xx}", &["u(x,0)=20", end]).unwrap_or_else(|e| panic!("{end}: {e}"));
        let u = |x: f64, t: f64| at(sol.rhs(), &[("x", x), ("t", t)]);
        let h = 2e-3;
        let (x, t) = (0.6, 0.7);
        let residual = (u(x, t + h) - u(x, t - h)) / (2. * h) - 0.5 * (u(x + h, t) - 2. * u(x, t) + u(x - h, t)) / (h * h);
        assert!(residual.abs() < 2e-3, "{end}: {residual}");
        let slope = (-3. * u(0., t) + 4. * u(h, t) - u(2. * h, t)) / (2. * h);
        assert!((alpha * u(0., t) + beta * slope - g(t)).abs() < 1e-3, "{end}: surface\n{}", sol.to_latex());
        assert!((u(3., 1e-3) - 20.).abs() < 1e-9, "{end}: initial");
    }
}

#[test]
fn numerical_fallback_accepts_inhomogeneous_data() {
    // variable conductivity with a source: u = x² + t solves u_t = ((1+x)u_x)_x − 1 − 4x
    let got = pdsolve_at("u_t = ((1+x)u_x)_x - 1 - 4x", &["u(x,0)=x^2", "u(0,t)=t", "u_x(1,t)+u(1,t)=3+t"], &[("x", 0.35), ("t", 0.4)]).unwrap();
    assert!((got.value - (0.35f64.powi(2) + 0.4)).abs() < 1e-4, "{got:?}");
}

#[test]
fn point_values_use_the_series() {
    // incompatible corner data (0 against 3): too rough for the mesh alone
    let conditions = ["u(x,0)=0", "u(0,t)=0", "u_x(1,t)+2u(1,t)=3"];
    let late = pdsolve_at("u_t = u_{xx}", &conditions, &[("x", 0.5), ("t", 20.0)]).unwrap();
    assert!((late.value - 0.5).abs() < 1e-9, "{}", late.value);
    // the same value by the explicit scheme below
    let early = pdsolve_at("u_t = u_{xx}", &conditions, &[("x", 0.5), ("t", 0.1)]).unwrap();
    let n = 200usize;
    let (h, mut u) = (1.0 / n as f64, vec![0.0; n + 1]);
    let dt = 0.4 * h * h;
    for _ in 0..(0.1 / dt).round() as usize {
        let old = u.clone();
        for i in 1..n {
            u[i] = old[i] + dt / h / h * (old[i - 1] - 2.0 * old[i] + old[i + 1]);
        }
        u[n] = old[n] + 2.0 * dt / h / h * (old[n - 1] - old[n] + h * (3.0 - 2.0 * old[n]));
    }
    assert!((early.value - u[n / 2]).abs() < 1e-3, "{} yerine {}", early.value, u[n / 2]);
    let plate = pdsolve_at("u_{xx}+u_{yy} = -2", &["u(0,y)=0", "u(1,y)=0", "u(x,0)=0", "u(x,1)=0"], &[("x", 0.5), ("y", 0.5)]).unwrap();
    // torsion function of the unit square at its centre
    assert!((plate.value - 0.147_342_7).abs() < 1e-5, "{}", plate.value);
}

#[test]
fn wrong_way_robin_and_missing_data_are_refused() {
    for (eq, ics) in [
        ("u_t = u_{xx}", &["u(x,0)=1", "u(0,t)=0", "u_x(1,t)-2u(1,t)=0"][..]),
        ("u_t = u_{xx}+x", &["u(0,t)=0", "u(1,t)=0"][..]),
        ("u_t = u_{xx}", &["u(x,0)=x", "u(0,t)=0"][..]),
        ("u_t = u_{xx}+x", &[][..]),
    ] {
        assert!(pdsolve(eq, ics).is_err(), "{eq} {ics:?}");
    }
}
