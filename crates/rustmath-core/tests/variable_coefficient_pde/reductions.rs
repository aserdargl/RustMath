use super::*;

#[test]
fn logarithmic_and_terminal_data() {
    // scipy.stats.norm.cdf, S=K=100, sigma=.2, r=.05, maturity=1.
    let eq = "V_t+1/2*s^2*S^2*V_SS+r*S*V_S-r*V=0";
    let mut point = [("S", 100.), ("t", 0.2), ("s", 0.2), ("r", 0.05), ("K", 100.), ("T", 1.)];
    exact(eq, &["V(S,T)=max(S-K,0)"], &point, 9.12125903933303);
    point[1].1 = 1.;
    point[0].1 = 120.;
    exact(eq, &["V(S,T)=max(S-K,0)"], &point, 20.);
    exact(
        "V_t+0.02*S^2*V_SS+0.05*S*V_S-0.05*V=0",
        &["V(S,1)=S^2+1"],
        &[("S", 2.), ("t", 0.2)],
        4. * 0.072_f64.exp() + (-0.04_f64).exp(),
    );
    xt("u_t=x^2*u_xx", &["u(x,0)=x^3"], 0.027 * 1.2_f64.exp());
    xt("u_t=x^2*u_xx+2*x*u_x", &["u(x,0)=x^(1/2)"], 0.3_f64.sqrt() * 0.15_f64.exp());
    xt(
        "u_tt=x^2*u_xx+x*u_x",
        &["u(x,0)=sin(x)", "u_t(x,0)=0"],
        ((0.3 * 0.2_f64.exp()).sin() + (0.3 * (-0.2_f64).exp()).sin()) / 2.,
    );
    assert!(pdsolve("u_t=-x^2*u_xx", &["u(x,0)=x^2"]).is_err());
}

#[test]
fn gaussian_and_linear_potential() {
    let (x, t) = (0.3_f64, 0.2_f64);
    let s = 2. - (-4. * t).exp();
    xt(
        "u_t=u_xx-2*x*u_x",
        &["u(x,0)=exp(-x^2)"],
        (-x * x * (-4. * t).exp() / s).exp() / s.sqrt(),
    );
    xt("u_t=u_xx+(x*u)_x", &["u(x,0)=exp(-x^2/2)"], (-x * x / 2.).exp());
    xt(
        "u_t=u_xx+(1-2*x)*u_x",
        &["u(x,0)=x^2"],
        (0.5 + (x - 0.5) * (-2. * t).exp()).powi(2) + 0.5 * (1. - (-4. * t).exp()),
    );
    xt(
        "u_t=u_xx+(2*x+1)*u",
        &["u(x,0)=1"],
        ((2. * x + 1.) * t + 4. * t.powi(3) / 3.).exp(),
    );
    xt(
        "u_t=u_xx+(x+1)*u",
        &["u(x,0)=exp(-x^2)"],
        ((x + 1.) * t + t.powi(3) / 3. - (x + t * t).powi(2) / (1. + 4. * t)).exp() / (1. + 4. * t).sqrt(),
    );
    assert!(pdsolve("u_t=t*u_xx", &["u(x,0)=1/(x-2)"]).is_err());
}

#[test]
fn liouville_metric() {
    let x = 0.3_f64;
    let t = 0.2_f64;
    // asinh(x) and ln(1+x) respectively reduce the equation to unit speed.
    xt("u_tt=(1+x^2)*u_xx+x*u_x", &["u(x,0)=x", "u_t(x,0)=0"], x * t.cosh());
    xt(
        "u_tt=(1+x)^2*u_xx+(1+x)*u_x",
        &["u(x,0)=x", "u_t(x,0)=0"],
        (1. + x) * t.cosh() - 1.,
    );
    xt(
        "u_tt=(1+x^2)*u_xx+x*u_x",
        &["u(x,0)=sin(x)", "u_t(x,0)=1"],
        (x * t.cosh()).sin() * ((1. + x * x).sqrt() * t.sinh()).cos() + t,
    );
}
