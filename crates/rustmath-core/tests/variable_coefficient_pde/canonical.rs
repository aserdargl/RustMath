use super::*;
use rustmath_core::Expr;

#[test]
fn arbitrary_functions_have_independent_arguments() {
    fn replace(e: &Expr) -> Expr {
        match e {
            Expr::Call(f, z) if f == "F" => Expr::Call("sin".into(), z.clone()),
            Expr::Call(g, z) if g == "G" => Expr::Call("cos".into(), z.clone()),
            Expr::Add(a, b) => Expr::Add(Box::new(replace(a)), Box::new(replace(b))),
            Expr::Mul(a, b) => Expr::Mul(Box::new(replace(a)), Box::new(replace(b))),
            _ => e.clone(),
        }
    }
    let (x, y) = (1.32_f64, 0.74_f64);
    let env = [("x".to_string(), x), ("y".to_string(), y)].into_iter().collect();
    for (eq, want) in [
        (
            "x^2*u_xx-y^2*u_yy=0",
            (x * y).sqrt() * ((x * y).ln().sin() + (x / y).ln().cos()),
        ),
        ("x^2*u_xx+x*u_x-u_yy=0", (x.ln() + y).sin() + (x.ln() - y).cos()),
        (
            "u_xx+2*x*u_xy+x^2*u_yy+u_y=0",
            (y - x * x / 2.).sin() + x * (y - x * x / 2.).cos(),
        ),
        (
            "u_xx-2*x*u_xy+x^2*u_yy-u_y=0",
            (y + x * x / 2.).sin() + x * (y + x * x / 2.).cos(),
        ),
        ("u_xx-x^2*u_yy-u_x/x=0", (y - x * x / 2.).sin() + (y + x * x / 2.).cos()),
    ] {
        let u = pdsolve(eq, &[]).unwrap();
        assert!(u.method.contains("keyfi"));
        assert!((eval(&replace(u.rhs()), &env).unwrap() - want).abs() < 1e-9, "{eq}")
    }
    assert!(pdsolve("u_xx+2*x*u_xy+x^2*u_yy=0", &[]).is_err());
}
