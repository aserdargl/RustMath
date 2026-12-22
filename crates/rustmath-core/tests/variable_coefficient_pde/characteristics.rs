use super::*;

#[test]
fn duhamel_along_characteristics() {
    // scipy.integrate.quad of the attenuated source along x(s)=x exp(s-t).
    xt("u_t+x*u_x+t*u=x", &["u(x,0)=x^2"], 0.1128136978491058);
    let (x, t) = (0.3_f64, 0.2_f64);
    xt("u_t+x*u_x=t", &["u(x,0)=x"], x * (-t).exp() + t * t / 2.);
    xt("u_t+u_x+x*u=0", &["u(x,0)=x"], (x - t) * (-t * x + t * t / 2.).exp());
    xt("u_t+t*u_x=x", &["u(x,0)=1"], 1. + x * t - t.powi(3) / 3.);
    xt("u_t+u_x+u=1", &["u(x,0)=2"], 1. + (-t).exp());
    assert!(pdsolve("u_t+t*u_x+u=1", &["u(x,0)=x", "u(x,0)=0"]).is_err());
}

#[test]
fn independent_and_triangular_flows() {
    let (x, y, z, t) = (0.3_f64, -0.47, 0.12, 0.2);
    let point = [("x", x), ("y", y), ("z", z), ("t", t)];
    exact(
        "u_t+x*u_x+y*u_y=t",
        &["u(x,y,0)=x+y"],
        &point,
        (x + y) * (-t).exp() + t * t / 2.,
    );
    exact(
        "u_t+y*u_x+t*u_y=0",
        &["u(x,y,0)=x*y"],
        &point,
        (x - t * y + t.powi(3) / 3.) * (y - t * t / 2.),
    );
    exact(
        "u_t+x*u_x-y*u_y+t*u=0",
        &["u(x,y,0)=x*y"],
        &point,
        x * y * (-t * t / 2.).exp(),
    );
    exact(
        "u_t+x*u_x-y*u_y+2*z*u_z=1",
        &["u(x,y,z,0)=x*y+z"],
        &point,
        x * y + z * (-2. * t).exp() + t,
    );
    exact(
        "u_t+t*u_x+2*t*u_y+3*t*u_z=0",
        &["u(x,y,z,0)=x+y+z"],
        &point,
        x + y + z - 3. * t * t,
    );
}

#[test]
fn rotation_and_power_drift() {
    let (x, y, t) = (0.3_f64, 0.4, 0.2_f64);
    let x0 = x * t.cos() + y * t.sin();
    let y0 = y * t.cos() - x * t.sin();
    exact(
        "u_t-y*u_x+x*u_y=x",
        &["u(x,y,0)=x*y"],
        &[("x", x), ("y", y), ("t", t)],
        x0 * y0 + y - y0,
    );
    xt("u_t+x^2*u_x=1", &["u(x,0)=x"], x / (1. + x * t) + t);
    xt(
        "(1+t)*u_t+x*u_x=x",
        &["u(x,0)=x^2"],
        (x / (1. + t)).powi(2) + x * t / (1. + t),
    );
}
