//! Manufactured solutions, Fourier coefficients and independent central differences.
use rustmath_core::{
    Expr, eval,
    pde::{PdeSolution, pdsolve},
};
use std::collections::HashMap;
use std::f64::consts::PI;

const BOX3: [&str; 6] = [
    "u(0,y,z,t)=0",
    "u(1,y,z,t)=0",
    "u(x,0,z,t)=0",
    "u(x,1,z,t)=0",
    "u(x,y,0,t)=0",
    "u(x,y,1,t)=0",
];
const CUBE: [&str; 6] = [
    "u(0,y,z)=0",
    "u(1,y,z)=0",
    "u(x,0,z)=0",
    "u(x,1,z)=0",
    "u(x,y,0)=0",
    "u(x,y,1)=0",
];
const SQUARE: [&str; 4] = ["u(0,y,t)=0", "u(1,y,t)=0", "u(x,0,t)=0", "u(x,1,t)=0"];
fn solve(eq: &str, faces: &[&str], ics: &[&str]) -> PdeSolution {
    pdsolve(eq, &[faces, ics].concat()).unwrap_or_else(|e| panic!("{eq} {ics:?} {faces:?}: {e}"))
}
fn at(e: &Expr, p: [f64; 4]) -> f64 {
    eval(
        e,
        &["x", "y", "z", "t"]
            .into_iter()
            .map(String::from)
            .zip(p)
            .collect::<HashMap<_, _>>(),
    )
    .unwrap()
}
fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol * (1. + b.abs()), "{a} != {b}");
}
fn residual(e: &Expr, p: [f64; 4], r: impl Fn(f64, [f64; 4], [f64; 4]) -> f64) {
    let h = 1e-4;
    let mut d = [0.; 4];
    let mut dd = d;
    let o = at(e, p);
    for i in 0..4 {
        let mut q = p;
        q[i] += h;
        let a = at(e, q);
        q[i] -= 2. * h;
        let b = at(e, q);
        d[i] = (a - b) / (2. * h);
        dd[i] = (a + b - 2. * o) / (h * h);
    }
    near(r(o, d, dd), 0., 2e-5);
}
#[test]
fn mixed_heat_wave_and_zero_mode() {
    let p = [0.23, 0.47, 0.36, 0.07];
    let [x, y, z, t] = p;
    let mixed = [
        "u(0,y,z,t)=0",
        "u_x(1,y,z,t)=0",
        "u_y(x,0,z,t)=0",
        "u_y(x,1,z,t)=0",
        "u(x,y,0,t)=0",
        "u(x,y,1,t)=0",
    ];
    let s = solve(
        "u_t=2(u_{xx}+u_{yy}+u_{zz})-3u",
        &mixed,
        &[r"u(x,y,z,0)=2\sin(\pi x/2)\cos(\pi y)\sin(\pi z)+\sin(\pi x/2)\sin(\pi z)"],
    );
    assert!(!s.to_latex().contains("sum"));
    near(
        at(s.rhs(), p),
        (PI * x / 2.).sin()
            * (PI * z).sin()
            * (-3. * t).exp()
            * (2. * (PI * y).cos() * (-4.5 * PI * PI * t).exp() + (-2.5 * PI * PI * t).exp()),
        1e-9,
    );
    residual(s.rhs(), p, |u, d, q| d[3] - 2. * (q[0] + q[1] + q[2]) + 3. * u);
    let w = solve(
        "u_tt=4(u_xx+u_yy+u_zz)",
        &BOX3,
        &[
            r"u(x,y,z,0)=\sin(\pi x)\sin(\pi y)\sin(\pi z)",
            r"u_t(x,y,z,0)=2\sin(\pi x)\sin(\pi y)\sin(\pi z)",
        ],
    );
    let omega = 2. * PI * 3f64.sqrt();
    near(
        at(w.rhs(), p),
        (PI * x).sin() * (PI * y).sin() * (PI * z).sin() * ((omega * t).cos() + 2. * (omega * t).sin() / omega),
        1e-9,
    );
    residual(w.rhs(), p, |_, _, q| q[3] - 4. * (q[0] + q[1] + q[2]));
    let mean = solve(
        "u_tt=u_xx+u_yy",
        &["u_x(0,y,t)=0", "u_x(1,y,t)=0", "u_y(x,0,t)=0", "u_y(x,1,t)=0"],
        &["u(x,y,0)=3", "u_t(x,y,0)=-2"],
    );
    near(at(mean.rhs(), p), 3. - 2. * t, 1e-10);
}
#[test]
fn partial_notations_agree() {
    let ic = [r"u(x,y,z,0)=e^{-x^2-y^2-z^2}"];
    let grouped = solve(
        r"u_t=2(\frac{\partial^2 u}{\partial x^2}+\frac{\partial^2 u}{\partial y^2}+\frac{\partial^2 u}{\partial z^2})",
        &[],
        &ic,
    );
    let args = solve("u_t(x,y,z,t)=2(u_xx(x,y,z,t)+u_yy(x,y,z,t)+u_zz(x,y,z,t))", &[], &ic);
    assert_eq!(grouped, args);
    near(at(args.rhs(), [0., 0., 0., 0.25]), 3f64.powf(-1.5), 1e-9);
    assert!(pdsolve("u_t(x,y,z,t)=u_xx(x,z,y,t)+u_yy+u_zz", &ic).is_err());
}
#[test]
fn whole_space() {
    let p = [0.3, -0.6, 0.47, 0.2];
    let [x, y, z, t] = p;
    let s = solve("u_t=u_xx+u_yy+u_zz-u", &[], &[r"u(x,y,z,0)=3e^{-x^2-y^2-z^2}"]);
    let spread = 1. + 4. * t;
    near(
        at(s.rhs(), p),
        3. * (-t - (x * x + y * y + z * z) / spread).exp() / spread.powf(1.5),
        1e-9,
    );
    residual(s.rhs(), p, |u, d, q| d[3] - q[0] - q[1] - q[2] + u);
    let w = solve(
        "u_tt=u_xx+u_yy+u_zz",
        &[],
        &[r"u(x,y,z,0)=\cos(x+2y-2z)", r"u_t(x,y,z,0)=3\sin(x+2y-2z)"],
    );
    near(at(w.rhs(), p), (x + 2. * y - 2. * z - 3. * t).cos(), 1e-9);
    residual(w.rhs(), p, |_, _, q| q[3] - q[0] - q[1] - q[2]);
    let u = solve("u_t+2u_x-u_y+3u_z=x+t", &[], &["u(x,y,z,0)=x y+z"]);
    near(
        at(u.rhs(), p),
        (x - 2. * t) * (y + t) + z - 3. * t + x * t - t * t / 2.,
        1e-9,
    );
    residual(u.rhs(), p, |_, d, _| d[3] + 2. * d[0] - d[1] + 3. * d[2] - x - t);
}
#[test]
fn elliptic_superposition() {
    let p = [0.27, 0.34, 0.48, 0.];
    let [x, y, z, _] = p;
    let mut faces = CUBE;
    faces[0] = r"u(0,y,z)=\sin(\pi y)\sin(\pi z)";
    faces[5] = r"u(x,y,1)=2\sin(\pi x)\sin(\pi y)";
    let s = solve(r"u_{xx}+u_{yy}+u_{zz}=3\sin(\pi x)\sin(\pi y)\sin(\pi z)", &faces, &[]);
    let (a, b, c) = ((PI * x).sin(), (PI * y).sin(), (PI * z).sin());
    let h = PI * 2f64.sqrt();
    near(
        at(s.rhs(), p),
        (b * c * (h * (1. - x)).sinh() + 2. * a * b * (h * z).sinh()) / h.sinh() - a * b * c / (PI * PI),
        1e-9,
    );
    residual(s.rhs(), p, |_, _, q| q[0] + q[1] + q[2] - 3. * a * b * c);
}
fn first(e: &Expr) -> Expr {
    match e {
        Expr::Sum { var, body, .. } => first(&rustmath_core::calculus::substitute(body, var, &Expr::Num(1.))),
        _ => e.clone(),
    }
}
#[test]
fn fourier_coefficients() {
    let p = [0.5, 0.5, 0.5, 0.];
    let s = solve("u_t=u_xx+u_yy", &SQUARE, &["u(x,y,0)=x(1-x)y(1-y)"]);
    assert_eq!(s.to_latex().matches("sum").count(), 2);
    // Twice the sine integral of x(1-x) is 8/(n pi)^3 for odd n.
    near(at(&first(s.rhs()), p), 64. / PI.powi(6), 1e-10);
    let s = solve("u_xx+u_yy+u_zz=1", &CUBE, &[]);
    assert_eq!(s.to_latex().matches("sum").count(), 3);
    near(at(&first(s.rhs()), p), -64. / (3. * PI.powi(5)), 1e-10);
}

#[test]
fn integral_coefficients_and_shifted_gaussians() {
    let s = solve("u_t=u_xx+u_yy", &SQUARE, &[r"u(x,y,0)=e^x x(1-x)\sin(\pi y)"]);
    assert!(s.to_latex().contains("int_"));
    // Im[2 ((z-2)exp(z)+z+2)/z³] at z=1+iπ, from two integrations by parts.
    let integral = 8. * PI * (std::f64::consts::E * (PI * PI - 1.) - 2.) / (1. + PI * PI).powi(3);
    near(at(&first(s.rhs()), [0.5, 0.5, 0., 0.]), integral, 1e-7);
    let s = solve("u_t=2(u_xx+u_yy)", &[], &[r"u(x,y,0)=e^{-(x-1)^2-2(y+1)^2}"]);
    near(at(s.rhs(), [1., -1., 0., 0.25]), 1. / 15f64.sqrt(), 1e-9);
    let correlated = solve("u_t=u_xx+u_yy", &[], &[r"u(x,y,0)=e^{-x^2+x y-y^2}"]);
    // Rotation gives principal precisions 1/2 and 3/2.
    near(at(correlated.rhs(), [0., 0., 0., 0.5]), 1. / 8f64.sqrt(), 1e-9);
}
#[test]
fn variable_transport_dilation_and_translation() {
    // dx/dt=x, dy/dt=1, so the first foot coordinate is x exp(-t).
    let s = solve("u_t+x u_x+u_y=0", &[], &["u(x,y,0)=x"]);
    near(at(s.rhs(), [0.7, -0.4, 0., 0.3]), 0.7 * (-0.3_f64).exp(), 1e-10);
}

#[test]
fn refuses_conflicting_or_missing_conditions() {
    for (eq, faces, data) in [
        ("u_t=u_xx+u_yy", &SQUARE[..3], &["u(x,y,0)=0"][..]),
        ("u_t=u_xx+u_yy", &SQUARE, &["u(x,y,0)=1"]),
        ("u_tt=u_xx+u_yy", &SQUARE, &["u(x,y,0)=0"]),
        ("u_t=u_xx+2u_yy", &SQUARE, &["u(x,y,0)=0"]),
        ("u_t=-u_xx-u_yy", &SQUARE, &["u(x,y,0)=0"]),
        ("u_t=u_xx+u_yy", &SQUARE, &["u(x,y,0)=0", "u(x,y,0)=0"]),
        ("u_t=u_xx+u_yy", &[], &["u(x,y,0)=1/x"]),
        ("u_t=u u_xx+u_yy", &[], &["u(x,y,0)=x"]),
        ("u_xx+u_yy+u_zz=0", &CUBE[..5], &["u(x,y,1)=1"]),
    ] {
        assert!(pdsolve(eq, &[faces, data].concat()).is_err(), "{eq}: {data:?}");
    }
}
