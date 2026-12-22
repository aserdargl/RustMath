use super::*;

#[test]
fn polar_harmonics() {
    let eq = "u_rr+u_r/r+u_thetatheta/r^2=0";
    for n in 1..=5 {
        let angle = n as f64 * 0.2;
        exact(
            eq,
            &[&format!("u(2,theta)=3+sin({n}*theta)")],
            &[("r", 0.8), ("θ", 0.2)],
            3. + 0.4_f64.powi(n) * angle.sin(),
        );
        let annulus = |r: f64| (r.powi(n) - r.powi(-n)) * angle.cos();
        exact(
            eq,
            &[
                "u(1,theta)=2",
                &format!("u(2,theta)=2+({}-1/{})*cos({n}*theta)", 1 << n, 1 << n),
            ],
            &[("r", 1.3), ("θ", 0.2)],
            2. + annulus(1.3),
        );
    }
    exact(
        eq,
        &["u(1,theta)=1", "u(2,theta)=0"],
        &[("r", 1.3), ("θ", 0.2)],
        (2. / 1.3_f64).ln() / 2_f64.ln(),
    );
    assert!(pdsolve(eq, &["u(1,theta)=theta"]).is_err());
    assert!(pdsolve(eq, &["u(1,theta)=1", "u(1,theta)=2"]).is_err());
}

#[test]
fn singular_cauchy_data() {
    // scipy.special.airy at zero and 4^(1/3)*.2, W=1/pi.
    exact(
        "y*u_xx+u_yy=0",
        &["u(x,0)=cos(2*x)", "u_y(x,0)=0"],
        &[("x", 0.3), ("y", 0.2)],
        0.8297421021857527,
    );
    for n in 1..=5 {
        let w = n as f64;
        let z = 0.3 * w.powf(2. / 3.);
        // Power series of h''=z h, h(0)=1, h'(0)=0.
        let mut h = 1.;
        let mut term = 1.;
        for j in 1..10 {
            term *= z.powi(3) / ((3 * j) * (3 * j - 1)) as f64;
            h += term
        }
        exact(
            "u_xx+x*u_yy=0",
            &[&format!("u(0,y)=sin({n}*y)"), "u_x(0,y)=0"],
            &[("x", 0.3), ("y", 0.2)],
            h * (0.2 * w).sin(),
        );
        xt(
            "u_tt+2*u_t/t=u_xx",
            &[&format!("u(x,0)=cos({n}*x)"), "u_t(x,0)=0"],
            (0.3 * w).cos() * (0.2 * w).sin() / (0.2 * w),
        );
        xt(
            &format!("u_tt+{n}*u_t/t=u_xx"),
            &["u(x,0)=x^2", "u_t(x,0)=0"],
            0.09 + 0.04 / (w + 1.),
        );
    }
    assert!(pdsolve("y*u_xx+u_yy=0", &["u(x,0)=sin(x)"]).is_err());
    assert!(pdsolve("u_tt+2*u_t/t=u_xx", &["u(x,0)=x", "u_t(x,0)=1"]).is_err());
}

#[test]
fn polar_poisson_series() {
    // Poisson kernel (1-a²)/(1-2a cos θ+a²) extends by replacing a with ar.
    let eq = "u_rr+u_r/r+u_thetatheta/r^2=0";
    exact(
        eq,
        &["u(1,theta)=3/(5-4*cos(theta))"],
        &[("r", 0.5), ("θ", 0.62)],
        0.9375 / (1.0625 - 0.5 * 0.62_f64.cos()),
    );
    assert!(pdsolve("u_tt+u_t/t=u_xx", &["u(x,0)=x"]).is_err());
}
