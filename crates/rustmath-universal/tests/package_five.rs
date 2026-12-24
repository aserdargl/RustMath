use rustmath_universal::{Evidence, Status, Task, classify, solve};
fn value(s: &str, expected: f64) {
    let r = solve(s);
    assert_eq!(r.status, Status::Solved, "{s}: {r:?}");
    assert!((r.value.unwrap() - expected).abs() < 1e-8, "{s}: {r:?}");
}
#[test]
fn algebra_identities_and_poles() {
    for (s, t, needle) in [
        ("factor(x^2-y^2)", Task::Factor, "x - y"),
        ("expand((x+y)^3)", Task::Expand, "y^{3}"),
        ("apart(1/(x^2-1),x)", Task::Apart, r"\frac"),
    ] {
        assert_eq!(classify(s), Ok(t));
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{a:?}");
        assert!(a.result.contains(needle));
        assert!(a.expression.is_some());
        assert_eq!(a.evidence, Evidence::Symbolic);
    }
    let a = solve("apart((x^2-1)/(x-1),x)");
    assert_eq!(a.result, "x + 1");
    assert!(a.conditions.iter().any(|c| c.contains("x - 1 ≠ 0")));
    assert!(solve("factor(360)").result.contains("2^{3}"));
    assert_eq!(solve("factor(0)").status, Status::Invalid);
    assert_ne!(solve("expand(sin(x))").status, Status::Solved);
    assert_eq!(solve("apart(1/(x-x),x)").status, Status::Invalid);
}
#[test]
fn sets_and_quantities() {
    assert_eq!(solve(r"sets([0,2)\cup(1,3])").result, r"\left[0, 3\right]");
    assert_eq!(solve(r"sets([0,1)\cap[1,3])").result, r"\emptyset");
    let s = "units(12 [kN] / 300 [mm^2] -> [MPa])";
    value(s, 40.);
    assert_eq!(solve(s).unit.as_deref(), Some("MPa"));
    value("units(100 [cm])", 1.);
    value("units(20 [degC] -> [K])", 293.15);
    assert_eq!(solve("units(2 [m]+1 [s])").status, Status::Invalid);
    assert_eq!(solve("units(1 [m] -> [s])").status, Status::Invalid);
}
#[test]
fn cartesian_fields() {
    let r = solve("curl(-y;x;0,x,y,z)");
    assert_eq!(r.evidence, Evidence::Sampled);
    assert_eq!(r.components, [["0"], ["0"], ["2"]]);
    assert_eq!(solve("divergence(x;y;z,x,y,z)").result, "3");
    assert_eq!(solve("laplacian(x^2+y^2,x,y)").result, "4");
    for s in ["curl(x;y,x,y)", "divergence(x,x,y)", "laplacian(x,x,x)"] {
        assert_eq!(solve(s).status, Status::Invalid, "{s}");
    }
}
#[test]
fn distributions() {
    for (s, y) in [
        ("normal_pdf(0,0,1)", 0.3989422804014327),
        ("normal_cdf(0,0,1)", 0.5),
        ("normal_quantile(0.5,2,3)", 2.),
        ("binomial_pmf(2,4,0.5)", 0.375),
        ("binomial_cdf(1,3,0.5)", 0.5),
        ("poisson_pmf(0,1)", (-1f64).exp()),
        ("poisson_cdf(1,1)", 2. / std::f64::consts::E),
        ("student_t_pdf(0,1)", 1. / std::f64::consts::PI),
        ("chi2_pdf(0,2)", 0.5),
        ("t_two_sided(0,4)", 1.),
        ("f_upper(1,4,4)", 0.5),
        ("chi2_upper(2,2)", (-1f64).exp()),
    ] {
        value(s, y);
    }
}
#[test]
fn sample_and_population() {
    for (s, y) in [
        ("mean(1,2,3)", 2.),
        ("median([3,1,2])", 2.),
        ("variance([1,2,3])", 2. / 3.),
        ("sample_variance([1,2,3])", 1.),
        ("std_dev(1,3)", 1.),
        ("sample_std_dev(1,2,3)", 1.),
        ("covariance([1,2],[3,5])", 0.5),
        ("sample_covariance([1,2],[3,5])", 1.),
        ("correlation([1,2,3],[4,2,0])", -1.),
    ] {
        value(s, y);
    }
    let r = solve("linear_regression([1,2,3],[3,5,7])");
    assert_eq!(r.assignments["slope"], "2");
    assert_eq!(r.assignments["r_squared"], "1");
}
#[test]
fn tests_of_hypotheses() {
    for s in [
        "t_one_sample([1,2,3],2)",
        "t_two_sample([1,2,3],[1,2,3])",
        "t_paired([1,2,3],[3,2,1])",
        "z_test([1,2,3],2,1)",
        "f_test([1,2,3],[1,2,3])",
        "chi2_fit([10,20],[10,20])",
        "anova([1,2,3],[3,2,1])",
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{s}: {a:?}");
        assert!(
            (a.assignments["p_value"].parse::<f64>().unwrap() - 1.).abs() < 1e-8,
            "{s}: {a:?}"
        );
    }
}
#[test]
fn invalid_data() {
    for s in [
        "ks_normal([-1,0,1],0,1)",
        "mean([])",
        "variance([1],2)",
        "mean(NaN)",
        "normal_cdf(0,0,0)",
        "normal_quantile(1,0,1)",
        "poisson_cdf(-1,2)",
        "binomial_pmf(1.5,3,0.5)",
        "binomial_cdf(1,3,1.1)",
        "sample_variance([1])",
        "correlation([1,2],[1])",
        "t_one_sample([2,2],2)",
    ] {
        let r = solve(s);
        assert_eq!(r.status, Status::Invalid, "{s}: {r:?}");
        assert!(r.value.is_none() && r.assignments.is_empty());
    }
}

#[test]
fn symbolic_laws_and_coordinates() {
    let a = solve("random(X~Normal(2,3);E(X^2))");
    assert_eq!(a.result, "13", "{a:?}");
    let a = solve("random(X~Normal(1,1);Y~Normal(3,1);E(X*Y))");
    assert_eq!(a.result, "3");
    assert!(a.conditions.iter().any(|c| c.contains("bağımsız")));
    assert_eq!(
        solve("random(X~Normal(1,1);X~Normal(3,1);E(X))").status,
        Status::Invalid
    );
    assert_eq!(solve("random(X~Normal(0,-1);E(X))").status, Status::Invalid);
    for s in ["nabla(∇²(1/r);spherical)", "nabla(∇²(ln(r));cylindrical)"] {
        let a = solve(s);
        assert_eq!(a.result, "0", "{a:?}");
        assert!(a.conditions.contains(&"r > 0".into()));
    }
    assert_eq!(solve("nabla(∇²(1/r);bad)").status, Status::Invalid);
    value("t_critical(0.05,10)", 2.22813885196);
    assert_eq!(
        solve("chi2_independence([5,5],[5,5])").assignments["p_value"],
        "1"
    );
    assert_eq!(solve("ks_normal([-2,-1,0,1,2],0,1)").status, Status::Solved);
}

#[test]
fn scale_and_cancellation() {
    value("mean(1e16,1,-1e16)", 1. / 3.);
    value("mean(1e308,1e308)", 1e308);
    value("median([1e308,1e308])", 1e308);
    value("correlation([1e-18,2e-18],[1,2])", 1.);
    value("correlation([1e200,2e200],[2,1])", -1.);
    let tail = solve("normal_cdf(-10,0,1)").value.unwrap();
    assert!((tail / 7.61985302416047e-24 - 1.).abs() < 1e-12);
    for (s, expected) in [
        ("divergence(1000000000000+x;0,x,y)", "1"),
        ("laplacian(10000000000+x^2,x)", "2"),
    ] {
        let a = solve(s);
        assert_ne!(a.status, Status::Rejected);
        assert_eq!(a.result, expected);
    }
}
