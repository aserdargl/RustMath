use super::*;

#[test]
fn classical_orthogonal_polynomials() {
    let (x, t) = (0.3_f64, 0.2_f64);
    let p2 = (3. * x * x - 1.) / 2.;
    xt("u_t=((1-x^2)*u_x)_x", &["u(x,0)=x^2"], (1. + 2. * p2 * (-6. * t).exp()) / 3.);
    xt(
        "u_tt=(1-x^2)*u_xx-2*x*u_x",
        &["u(x,0)=x^2", "u_t(x,0)=x"],
        (1. + 2. * p2 * (6f64.sqrt() * t).cos()) / 3. + x * (2f64.sqrt() * t).sin() / 2f64.sqrt(),
    );
    xt(
        "u_t=(1+t)*((1-x^2)*u_xx-2*x*u_x)",
        &["u(x,0)=x^2"],
        (1. + 2. * p2 * (-6. * (t + t * t / 2.)).exp()) / 3.,
    );
    xt(
        "u_t=(1-x^2)*u_xx-x*u_x",
        &["u(x,0)=4*x^3-3*x"],
        (4. * x.powi(3) - 3. * x) * (-9. * t).exp(),
    );
    xt(
        "u_t=x*u_xx+(1-x)*u_x",
        &["u(x,0)=x^2-4*x+2"],
        (x * x - 4. * x + 2.) * (-2. * t).exp(),
    );
    let q = (-t).exp();
    xt(
        "u_t=x*u_xx+(1-x)*u_x",
        &["u(x,0)=exp(-x)"],
        (-x * q / (2. - q)).exp() / (2. - q),
    );
    xt("u_t=u_xx-2*x*u_x", &["u(x,0)=4*x^2-2"], (4. * x * x - 2.) * (-4. * t).exp());
}

#[test]
fn bessel_heat_and_wave() {
    // scipy.special.jn_zeros, j0, and scipy.integrate.quad for the disc series.
    let env = [("r", 0.3), ("t", 0.2)];
    exact("r*u_t=(r*u_r)_r", &["u(r,0)=1-r^2", "u(1,t)=0"], &env, 0.3044903479016316);
    exact(
        "u_t=u_rr+u_r/r",
        &["u(r,0)=J_0(j_{0,1}*r)+2*J_0(j_{0,2}*r)", "u(0,t)=bounded", "u(1,t)=0"],
        &env,
        0.27492573045535246 + 2. * 0.0009549481726828178,
    );
    for (n, y) in [
        0.7748884800615189,
        0.1905047361332216,
        0.015126540271480441,
        0.2727961670528355,
        0.3213528441960221,
    ]
    .into_iter()
    .enumerate()
    {
        exact(
            "u_tt=u_rr+u_r/r",
            &[&format!("u(r,0)=bessel_j(0,jzero(0,{})*r)", n + 1), "u_t(r,0)=0", "u(1,t)=0"],
            &env,
            y,
        )
    }
    exact(
        "u_t=u_rr+u_r/r",
        &["u(r,0)=J_0(jzero(1,1)*r)", "u_r(1,t)=0"],
        &[("r", 0.), ("t", 0.2)],
        (-0.2 * 3.8317059702075125_f64.powi(2)).exp(),
    );
}

#[test]
fn spherical_and_logarithmic_modes() {
    for n in 1..=5 {
        let w = n as f64 * PI;
        let f = format!("u(r,0)=sin({n}*pi*r)/r");
        exact(
            "u_tt=4*(u_rr+2*u_r/r)",
            &[&f, "u_t(r,0)=0", "u_r(0,t)=0", "u(1,t)=0"],
            &[("r", 0.), ("t", 0.2)],
            w * (2. * w * 0.2).cos(),
        );
        let f = format!("u(x,0)=x^(-1)*sin({n}*pi*ln(x)/ln(3))");
        let w = w / 3_f64.ln();
        exact(
            "u_t=x^2*u_xx+3*x*u_x",
            &[&f, "u(1,t)=0", "u(3,t)=0"],
            &[("x", 1.7), ("t", 0.02)],
            (w * 1.7_f64.ln()).sin() / 1.7 * (-(w * w + 1.) * 0.02).exp(),
        );
    }
}

#[test]
fn incompatible_data_are_not_projected_away() {
    for (eq, cs) in [
        ("u_t=u_rr+u_r/r", vec!["u(r,0)=1", "u(1,t)=0"]),
        ("u_t=u_rr+u_r/r", vec!["u(r,0)=1/r-1", "u(1,t)=0"]),
        ("u_tt=u_rr+u_r/r", vec!["u(r,0)=0", "u(1,t)=0"]),
        ("u_t=(1-x^2)*u_xx-2*x*u_x", vec!["u(x,0)=1/(x-0.1)"]),
        ("u_t=(1-x^2)*u_xx-2*x*u_x", vec!["u(x,0)=x", "u(x,0)=x"]),
        ("u_t=x^2*u_xx+3*x*u_x", vec!["u(x,0)=x", "u(1,t)=0"]),
    ] {
        assert!(pdsolve(eq, &cs).is_err(), "{eq} {cs:?}")
    }
}

#[test]
fn named_initial_modes_and_shell() {
    let (x, t) = (0.3_f64, 0.2_f64);
    xt(
        "u_t=(1-x^2)*u_xx-2*x*u_x",
        &["u(x,0)=P_2(x)+P_3(x)"],
        (3. * x * x - 1.) / 2. * (-6. * t).exp() + (5. * x.powi(3) - 3. * x) / 2. * (-12. * t).exp(),
    );
    xt(
        "u_t=u_xx-2*x*u_x",
        &["u(x,0)=H_4(x)"],
        (16. * x.powi(4) - 48. * x * x + 12.) * (-8. * t).exp(),
    );
    xt(
        "u_t=x*u_xx+(1-x)*u_x",
        &["u(x,0)=L_2(x)"],
        (1. - 2. * x + x * x / 2.) * (-2. * t).exp(),
    );
    xt(
        "u_t=(1-x^2)*u_xx-x*u_x",
        &["u(x,0)=T_3(x)"],
        (4. * x.powi(3) - 3. * x) * (-9. * t).exp(),
    );
    exact(
        "u_t=u_rr+2*u_r/r",
        &["u(r,0)=sin(pi*(r-1))/r", "u(1,t)=0", "u(2,t)=0"],
        &[("r", 1.3), ("t", t)],
        (PI * x).sin() / 1.3 * (-PI * PI * t).exp(),
    );
}

#[test]
fn hermite_wave_and_radial_robin() {
    let t = 0.2_f64;
    xt(
        "u_tt=u_xx-2*x*u_x",
        &["u(x,0)=H_2(x)", "u_t(x,0)=1"],
        (4. * 0.09 - 2.) * (2. * t).cos() + t,
    );
    let w = PI / 2.;
    exact(
        "u_t=u_rr+2*u_r/r",
        &["u(r,0)=sin(pi*r/2)/r", "u_r(1,t)+u(1,t)=0"],
        &[("r", 0.5), ("t", t)],
        2. * (w / 2.).sin() * (-w * w * t).exp(),
    );
}
