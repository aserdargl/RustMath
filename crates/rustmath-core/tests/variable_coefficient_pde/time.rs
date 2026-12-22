use super::*;

#[test]
fn nonautonomous_heat() {
    let (x, t) = (0.3_f64, 0.2_f64);
    xt(
        "u_t=(1+t)*u_xx+t*u_x+t*u",
        &["u(x,0)=x^2"],
        (0.5 * t * t).exp() * ((x + t * t / 2.).powi(2) + 2. * t + t * t),
    );
    xt(
        "u_t=exp(t)*u_xx+t*u_x",
        &["u(x,0)=cos(2*x)"],
        (-4. * t.exp_m1()).exp() * (2. * x + t * t).cos(),
    );
    xt(
        "u_t=t*u_xx+sin(t)*u_x+cos(t)*u",
        &["u(x,0)=sin(x)"],
        (t.sin() - 0.5 * t * t).exp() * (x + 1. - t.cos()).sin(),
    );
    xt(
        "u_t=u_xx/(1+t)+t*u_x",
        &["u(x,0)=x^2"],
        (x + t * t / 2.).powi(2) + 2. * t.ln_1p(),
    );
    xt(
        "u_t=(1+t^2)*u_xx",
        &["u(x,0)=sin(pi*x/2)", "u(0,t)=0", "u_x(1,t)=0"],
        (PI * x / 2.).sin() * (-PI * PI * (t + t.powi(3) / 3.) / 4.).exp(),
    );
    xt(
        "u_t=t*u_xx+t*u",
        &["u(x,0)=1+cos(pi*x)", "u_x(0,t)=0", "u_x(1,t)=0"],
        (0.5 * t * t).exp() * (1. + (PI * x).cos() * (-PI * PI * t * t / 2.).exp()),
    );
}

#[test]
fn interval_series() {
    // SymPy: 2 integral x(1-x) sin(n pi x) = 4(1-(-1)^n)/(n pi)^3.
    let want = (1..30)
        .step_by(2)
        .map(|n| {
            let w = n as f64 * PI;
            8. / w.powi(3) * (w * 0.3).sin() * (-w * w * 0.02).exp()
        })
        .sum();
    xt("u_t=t*u_xx", &["u(x,0)=x*(1-x)", "u(0,t)=0", "u(1,t)=0"], want);
    for eq in ["u_t=(1-t)*u_xx", "u_t=-t*u_xx", "u_t=t*u_xx+u_x", "u_t=t*u_xx+1/(t-3)*u"] {
        assert!(pdsolve(eq, &["u(x,0)=x*(1-x)", "u(0,t)=0", "u(1,t)=0"]).is_err(), "{eq}");
    }
}
