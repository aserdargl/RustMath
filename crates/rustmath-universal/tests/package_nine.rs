use rustmath_core::{self as rm, Rational as R, poly::UniPoly};
use rustmath_universal::{Evidence, Status, solve, symbolic::RealAlgebraic};

#[test]
fn ideal_and_elimination() {
    let a = solve("groebner(x+y;x-y;x+y,x,y)");
    assert_eq!(a.components.len(), 2, "{a:?}");
    let b = solve("eliminate(x^2-y;x-2,x,y)");
    assert_eq!(b.components.len(), 1, "{b:?}");
    assert!(b.result.contains('4') && !b.result.contains('x'));
    assert_ne!(solve("groebner(x+z,x,y)").status, Status::Solved);
}
#[test]
fn algebraic_signs_and_indices() {
    let a = solve("rootof((x^2-2)^2,x,2)");
    assert_eq!(a.evidence, Evidence::Exact, "{a:?}");
    assert_eq!(a.components[0], ["-2", "0", "1"]);
    assert!((a.value.unwrap() - 2f64.sqrt()).abs() < 1e-14);
    assert_ne!(solve("rootof(x^2-2,x,3)").status, Status::Solved);
    for invalid in [
        "rootof(x^2+1,x,1)",
        "rootof(x^2-2,x,0)",
        "rootof(x^2-1.1,x,1)",
    ] {
        assert_ne!(solve(invalid).status, Status::Solved);
    }
    let p = UniPoly::from_coeffs(vec![R::from_int(-2), R::from_int(0), R::from_int(1)]);
    let roots = RealAlgebraic::roots(&p).unwrap();
    assert_eq!(roots[0].sign_of(&p), Some(0));
    assert_eq!(roots[0].sign_of(&UniPoly::var()), Some(-1));
    assert_eq!(roots[1].sign_of(&UniPoly::var()), Some(1));
}

#[test]
fn elementary_towers() {
    let x = rm::Expr::Var("x".into());
    let f = rm::Expr::Call("softplus".into(), Box::new(x));
    let vars = std::collections::HashMap::from([("x".into(), 1000.)]);
    assert_eq!(rm::eval(&f, &vars).unwrap(), 1000.);
    assert_eq!(rm::eval(&rm::cas::differentiate(&f, "x").unwrap(), &vars).unwrap(), 1.);
    for src in [
        r"\operatorname{expm1}(2*x)",
        r"\operatorname{log1p}(x)",
        r"\operatorname{logistic}(x)",
    ] {
        let e = rm::mathlist_to_expr(&rm::parse_auto(src)).unwrap();
        let result = rm::risch::risch_integrate(&e, "x");
        assert!(
            matches!(result, rm::risch::RischOutcome::Elementary(_)),
            "{src} {result:?}"
        );
    }
}
#[test]
fn elliptic_reduction() {
    for s in [
        "integrate((x^6+2)/sqrt((1-x^2)*(1-x^2/2)),x)",
        "integrate((x^4+1)/((1-x^2/3)*sqrt((1-x^2)*(1-x^2/2))),x)",
    ] {
        let a = solve(s);
        assert_eq!(a.status, Status::Solved, "{a:?}");
        assert!(a.trace.iter().any(|t| t.contains("Legendre")), "{a:?}");
        if s.contains("/3") {
            assert!(a.result.contains(r"\Pi"), "{a:?}");
        }
    }
}

#[test]
fn uniform_limits_and_series() {
    let a = solve("mlimit((3*x^4+3*y^6+x^3*y^2)/(x^4+y^6),x,0,y,0)");
    assert_eq!(a.value, Some(3.), "{a:?}");
    assert_eq!(a.evidence, Evidence::Exact);
    assert_ne!(
        solve("mlimit(x^2*y/(x^4+y^2),x,0,y,0)").status,
        Status::Solved
    );
    let b = solve("asymptotic((exp(x)-1)/x,x,0,3)");
    assert_eq!(b.components.last().unwrap(), &["3", "1/24"], "{b:?}");
    let c = solve("asymptotic(sin(x)/x,x,0,4)");
    assert_eq!(c.components.last().unwrap(), &["4", "1/120"], "{c:?}");
    let c = solve("asymptotic(ln(1+x),x,0,3)");
    assert_eq!(c.components.last().unwrap(), &["3", "1/3"], "{c:?}");
    let d = solve("asymptotic((x^2+1)/(x-1),x,inf,2)");
    assert_eq!(d.components[0], ["1", "1"]);
    assert_eq!(d.components.last().unwrap(), &["-2", "2"]);
}

#[test]
fn cad_degree_drops_and_algebraic_sections() {
    let a = solve("cad(x^2<=t,x,t)");
    assert_eq!(a.components.len(), 3, "{a:?}");
    assert_eq!(a.components[0][1], "∅");
    assert_eq!(a.components[1][1], "{-B/(2A)}");
    assert_eq!(a.components[2][1], "[r₁, r₂]");
    let b = solve("cad((t^2-2)*x^2+x<0,x,t)");
    assert_eq!(b.components.len(), 5, "{b:?}");
    assert!(b.components[1][0].contains("RootOf"));
    assert_eq!(b.components[1][1], "(-∞, -C/B)");
    assert_eq!(b.components[2][1], "(-∞, r₁) ∪ (r₂, +∞)");
    let c = solve("cad(t*x>=0,x,t)");
    assert_eq!(c.components[1][1], "ℝ");
    assert_ne!(solve("cad(x^3<t,x,t)").status, Status::Solved);
}

#[test]
fn branch_continuation() {
    let a = solve("continue_complex(sqrt,1:0;0:1;-1:0;0:-1;1:0)");
    assert_eq!(a.components[0][2], "1");
    assert_eq!(a.components[0][0], "-1");
    let b = solve("continue_complex(log,1:0;0:-1;-1:0;0:1;1:0)");
    assert_eq!(b.components[0][2], "-1");
    assert!((b.components[0][1].parse::<f64>().unwrap() + std::f64::consts::TAU).abs() < 1e-14);
    assert_eq!(
        solve("continue_complex(log,1:0;-1:0)").status,
        Status::Invalid
    );
    assert_eq!(
        solve("continue_complex(pow,1:0;0:0,1/3)").status,
        Status::Invalid
    );
}

#[test]
fn signs_parity_and_even_powers() {
    use rm::{Assumption::*, AssumptionContext, Expr};
    let mut ctx = AssumptionContext::new();
    ctx.assume("x", Negative).assume("n", Odd);
    let f = |s: &str| {
        rm::simplify_with_assumptions(&rm::mathlist_to_expr(&rm::parse_auto(s)).unwrap(), &ctx)
    };
    assert_eq!(f(r"cos(\pi*n)"), Expr::Neg(Box::new(Expr::Num(1.))));
    assert_eq!(f(r"sin(\pi*n)"), Expr::Num(0.));
    assert_eq!(f("sign(x^3)"), Expr::Neg(Box::new(Expr::Num(1.))));
    let a = f("sqrt(x^6)");
    assert_eq!(
        rm::eval(&a, &std::collections::HashMap::from([("x".into(), -2.)])).unwrap(),
        8.
    );
    assert!(!ctx.is_odd(&Expr::Num(i64::MIN as f64)));
    assert!(!ctx.is_odd(&Expr::Num(0.5)));
    assert!(ctx.is_odd(&Expr::ExactInt("123456789123456789123456789".into())));
}
