use rustmath_universal::{Evidence, Status, solve};
#[test]
fn matrix_residuals() {
    for op in ["inv", "lu", "qr", "chol", "svd", "eig"] {
        let a = solve(&format!(
            r"matrix(\operatorname{{{op}}}\begin{{pmatrix}}4&0\\0&2\end{{pmatrix}})"
        ));
        assert_eq!(a.evidence, Evidence::Numeric, "{op}: {a:?}");
    }
    for s in [
        r"matrix(\operatorname{inv}\begin{pmatrix}1&1\\1&1\end{pmatrix})",
        r"matrix(\operatorname{inv}\begin{pmatrix}1&0\\0&0.000000000001\end{pmatrix})",
    ] {
        assert_ne!(solve(s).status, Status::Solved);
    }
}
#[test]
fn defining_integrals_and_sums() {
    for s in [
        "fourier(exp(-x^2),x,w)",
        "ifourier(exp(-w^2),w,x)",
        "ztrans(1,n,z)",
        "iztrans(z/(z-1),z,n)",
        "mellin(exp(-x),x,s)",
        "hankel(exp(-x^2),x,k,0)",
    ] {
        let a = solve(s);
        assert_eq!(a.evidence, Evidence::Sampled, "{s} {a:?}");
        assert!(!a.conditions.is_empty());
    }
}
#[test]
fn original_constraints() {
    for s in ["x^2<2", "1/(x-1)>0"] {
        let a = solve(s);
        assert_eq!(a.status, Status::Partial, "{s} {a:?}");
        assert_eq!(a.evidence, Evidence::Sampled);
    }
    let all = solve("x^2+y^2=5;x-y=1");
    assert_eq!(all.status, Status::Solved);
    assert_eq!(all.components.len(), 2);
    assert_ne!(solve("x^2+y^2=-1;x-y=1").status, Status::Solved);
}
#[test]
fn big_sturm() {
    for (s, n) in [
        ("x^13=2", 1),
        ("x^14=2", 2),
        ("x^32=1", 2),
        ("(x-1)^13=0", 1),
        ("solve(x^14=1,x,-1,1)", 2),
    ] {
        let a = solve(s);
        assert_eq!(a.root_intervals.len(), n, "{s}: {a:?}");
    }
    assert_eq!(solve("x^14+1=0").status, Status::NoSolution);
    let close = solve("(10000*x-1)*(10000*x-2)=0");
    let endpoint = |s: &str| {
        let (a, b) = s.split_once('/').unwrap_or((s, "1"));
        a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap()
    };
    assert_eq!(close.root_intervals.len(), 2);
    assert!(endpoint(&close.root_intervals[0][1]) < endpoint(&close.root_intervals[1][0]));
    for k in 1..=20 {
        let a = solve(&format!("(x-{k})*(10000*x-{})=0", k * 10000 + 1));
        assert_eq!(a.root_intervals.len(), 2, "{a:?}");
        assert_eq!(a.roots.len(), 2);
    }
}
#[test]
fn paths_and_series() {
    let a = solve("mlimit(x^2*y/(x^4+y^2),x,0,y,0)");
    assert_ne!(a.status, Status::Solved);
    assert!(a.value.is_none());
    assert!(
        solve("taylor(exp(x),x,0,4)")
            .conditions
            .iter()
            .any(|s| s.contains("|R|"))
    );
    assert_eq!(solve("laurent(1/x,x,0,3)").estimated_error, Some(0.));
    assert_ne!(solve("taylor(1/x,x,0,3)").status, Status::Solved);
}
#[test]
fn integral_bounds() {
    for (s, y) in [
        ("integrate(exp(x),x,0,1)", std::f64::consts::E - 1.),
        ("integrate(exp(x),x,1,0)", 1. - std::f64::consts::E),
        ("integrate(exp(-1000*(1-x)),x,0,1)", 0.001),
        ("integrate(exp(-1000000*(1-x)),x,0,1)", 0.000001),
    ] {
        let a = solve(s);
        let [l, h] = a.enclosure.unwrap_or_else(|| panic!("{s}: {a:?}"));
        assert!(l <= y && y <= h);
    }
    assert_ne!(solve("integrate(1/x,x,-1,1)").status, Status::Solved);
    assert_ne!(solve("integrate(exp(x),x,0,inf)").status, Status::Solved);
}
#[test]
fn stationary_boxes_and_ode() {
    let a = solve("global_minimize(x^4-4*x^2,x,-3,3)");
    let [l, h] = a.enclosure.unwrap();
    assert!(l <= -4. && h >= -4. && h - l < 1e-6, "{a:?}");
    let a = solve("ode(y'=y^2)");
    assert!(a.trace.iter().any(|s| s.contains("Ek dal")), "{a:?}");
}
