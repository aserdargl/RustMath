//! The unit worksheet and the scope engine must agree, and slow limits must be found.

use rustmath_core::calculus::{symbolic_limit, LimitPoint, LimitResult};
use rustmath_core::evaluation_scope::Scope;
use rustmath_core::{mathlist_to_expr, parse_auto, MathWorksheet};

fn sheet(rows: &[&str]) -> Vec<String> {
    let mut sheet = MathWorksheet::new("t");
    sheet.replace_rows(rows.iter().map(|r| (String::new(), r.to_string(), None)).collect());
    sheet.rows.iter().map(|r| r.display_result.clone()).collect()
}

fn scope(rows: &[&str]) -> Vec<String> {
    let mut scope = Scope::default();
    rows.iter().map(|row| { let r = scope.evaluate(row); if r.3.is_empty() { r.1 } else { r.3 } }).collect()
}

#[test]
fn a_mass_named_m_does_not_replace_metres() {
    let rows = ["m = 15 [kg]", "v = 12 [m/s]", "E = 0.5*m*v^2"];
    assert_eq!(sheet(&rows), ["15 kg", "12 m/s", "1080 J"]);
    assert_eq!(scope(&rows), ["m = 15 kg", "v = 12 m/s", "E = 1080 J"]);
    // Products that name the variable keep using it.
    assert_eq!(scope(&["m = 15 [kg]", "2*m"])[1], "30 kg");
    assert_eq!(scope(&["m = 3", "a = 2", "a*m"])[2], "6");
}

#[test]
fn worksheet_covers_what_the_unit_engine_cannot() {
    let last = |rows: &[&str]| sheet(rows).pop().unwrap();
    assert_eq!(last(&["f(x,y)=x-y", "f(5,2)"]), "3");
    assert_eq!(last(&["A=[[1,2],[3,4]]", "det(A)"]), "-2");
    assert_eq!(last(&["A=[[1,2],[3,4]]", "q=det(A)", "q+1"]), "-1");
    assert!(last(&["A=[[1,2],[3,4]]", "A*A"]).contains("2×2"));
    assert_eq!(last(&["a:=5", "a+1"]), "6");
    assert_eq!(last(&["sum(k,k,1,4)"]), "10");
    assert_eq!(last(&["max(1,2)"]), "2");
    assert_eq!(last(&["sqrt(-4)"]), "2i");
    assert_eq!(last(&["integral(x^2,x,0,3)"]), "9");
}

#[test]
fn worksheet_still_reports_mistakes() {
    for rows in [&["y=2*x"][..], &["a=b"], &["2 [m] + 3 [s]"], &["1/0"], &["f(x)=x", "f(1,2)"], &["a=5", "a=1/0", "a+1"]] {
        assert!(sheet(rows).pop().unwrap().starts_with("Hata:"), "{rows:?}");
    }
}

#[test]
fn slow_limits() {
    let limit = |text: &str, point| symbolic_limit(&mathlist_to_expr(&parse_auto(text)).unwrap(), "x", point);
    let up = LimitPoint::PosInfinity;
    for text in ["ln(x)", "ln(ln(x))", "sqrt(x)", "x^(1/10)", "x-ln(x)"] {
        assert_eq!(limit(text, up), LimitResult::PosInfinity, "{text}");
    }
    assert_eq!(limit("-ln(x)", up), LimitResult::NegInfinity);
    assert_eq!(limit("ln(x)", LimitPoint::Right(0.0)), LimitResult::NegInfinity);
    assert_eq!(limit("ln(x-2)", LimitPoint::Right(2.0)), LimitResult::NegInfinity);
    for text in ["ln(x)/x", "1/ln(x)", "ln(x)/sqrt(x)", "sin(x)/x"] {
        assert_eq!(limit(text, up), LimitResult::Finite(0.0), "{text}");
    }
    for text in ["sin(x)", "x*sin(x)", "x-floor(x)", "cos(ln(x))"] {
        assert!(matches!(limit(text, up), LimitResult::Undefined(_)), "{text}");
    }
    let LimitResult::Finite(half) = limit("sqrt(x^2+x)-x", up) else { panic!() };
    assert!((half - 0.5).abs() < 1e-6);
}
