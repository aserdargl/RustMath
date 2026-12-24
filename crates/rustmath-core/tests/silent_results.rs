//! Inputs that used to return a plausible but wrong number without any error.
use std::collections::HashMap;

use rustmath_core::evaluation_scope::Scope;
use rustmath_core::linalg::Matrix;
use rustmath_core::{
    Expr, MathWorksheet, TargetLang, definite_integrate_with_error, eval, eval_exact_rational,
    evaluate_decimal, find_roots, generate_code, mathlist_to_expr, parse_auto, parse_latex,
    solve_equation_steps, symbolic_integrate, to_latex, to_lean4,
};

fn expr(source: &str) -> Expr {
    mathlist_to_expr(&parse_auto(source)).unwrap()
}

fn latex(source: &str) -> Result<f64, String> {
    mathlist_to_expr(&parse_latex(source)).and_then(|e| eval(&e, &HashMap::new()))
}

/// Evaluate worksheet rows in order and return the text of the last one, or its error.
fn scope(rows: &[&str]) -> Result<String, String> {
    let mut scope = Scope::default();
    let mut last = Ok(String::new());
    for row in rows {
        let (_, value, _, error, _) = scope.evaluate(row);
        last = if error.is_empty() { Ok(value) } else { Err(error) };
    }
    last
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1e-9 * (1.0 + expected.abs()),
        "{actual} != {expected}"
    );
}

fn roots(source: &str, expected: &[f64]) {
    let found = find_roots(&expr(source), "x", &HashMap::new());
    assert_eq!(found.len(), expected.len(), "{source}: {found:?}");
    for (a, b) in found.iter().zip(expected) {
        assert!((a - b).abs() <= 1e-7 * (1.0 + b.abs()), "{source}: {found:?}");
    }
}

#[test]
fn powers_apply_to_the_whole_number() {
    for (source, expected) in [
        ("10^2", 100.0),
        ("10^{2}", 100.0),
        (r"12.5^{2}", 156.25),
        (r"\frac{1}{1}+12^2", 145.0),
        (r"3\cdot10^{-3}", 0.003),
        (r"2^{10^{2}}/2^{99}", 2.0),
        (r"(1+2)^{2}", 9.0),
        (r"2\cdot3^{2}", 18.0),
        (r"2e3^{2}", 4e6),
    ] {
        close(latex(source).unwrap(), expected);
    }
    // Editing keeps the original notation; only its meaning changes.
    assert_eq!(to_latex(&parse_latex("10^{2}")), "10^{2}");
    assert_eq!(to_lean4(&parse_latex("x+12^{3}")), "x + 12 ^ 3");
    assert_eq!(generate_code(&parse_latex("12^{3}"), TargetLang::PythonNumpy), "12**3");
}

#[test]
fn decimal_commas_are_not_products() {
    assert!(latex("3,5").is_err());
    assert!(scope(&["3,5+1"]).is_err());
    close(latex(r"\max(3,5)").or_else(|_| eval(&expr("max(3,5)"), &HashMap::new())).unwrap(), 5.0);
    close(latex("3+5,").unwrap(), 8.0);
}

#[test]
fn functions_bind_their_parameters_everywhere() {
    for (rows, expected) in [
        (vec!["f(x)=max(x,0)", "x=7", "f(3)"], "3"),
        (vec!["f(x,y)=x-y", "y=10", "f(y,1)"], "9"),
        (vec!["f(x,y)=x-y", "x=2", "y=5", "f(y,x)"], "3"),
        (vec!["f(x)=x^2", "sum(f(k),k,1,3)"], "14"),
        (vec!["f(x)=x^2", "integral(f(x),x,0,3)"], "9"),
        (vec!["f(x)=sum(x*k,k,1,3)", "f(2)"], "12"),
        (vec!["f(x)=sum(x*k,k,1,3)", "k=5", "f(k)"], "30"),
    ] {
        assert_eq!(scope(&rows).as_deref(), Ok(expected), "{rows:?}");
    }
}

#[test]
fn worksheet_forgets_a_failed_redefinition() {
    let mut sheet = MathWorksheet::new("t");
    for row in ["a=2", "a=1/0", "a+1"] {
        sheet.add_row(row, "", None);
    }
    sheet.recalculate();
    assert!(!sheet.rows[2].display_result.contains('3'), "{}", sheet.rows[2].display_result);
}

#[test]
fn definite_integrals_report_divergence() {
    let none = HashMap::new();
    for (source, a, b) in [("1/x^2", -1.0, 1.0), ("1/x", -1.0, 2.0), ("tan(x)", 0.0, 3.0), ("1/x", 0.0, 1.0)] {
        let result = definite_integrate_with_error(&expr(source), "x", a, b, &none);
        assert!(result.is_err(), "{source}: {result:?}");
        let inline = Expr::Integral {
            var: "x".into(),
            lower: Box::new(Expr::Num(a)),
            upper: Box::new(Expr::Num(b)),
            body: Box::new(expr(source)),
        };
        assert!(eval(&inline, &none).is_err(), "{source}");
    }
    for (source, a, b, expected) in [
        ("max(x,1)", 0.0, 3.0, 5.0),
        ("sin(1000*x)", 0.0, 1.0, (1.0 - 1000f64.cos()) / 1000.0),
        ("x^2", 3.0, 0.0, -9.0),
        ("ln(x)", 0.0, 1.0, -1.0),
        ("sin(x)/x", -1.0, 1.0, 1.892_166_140_734_366),
        ("1e-20*x", 0.0, 2.0, 2e-20),
    ] {
        let (value, _, _) = definite_integrate_with_error(&expr(source), "x", a, b, &none).unwrap();
        assert!((value - expected).abs() <= 1e-9 * expected.abs(), "{source}: {value}");
    }
    let (value, _, _) = definite_integrate_with_error(&expr("1/sqrt(x)"), "x", 0.0, 1.0, &none).unwrap();
    assert!((value - 2.0).abs() < 1e-5, "{value}");
    let primitive = symbolic_integrate(&expr("max(x,1)"), "x").unwrap();
    let at = |x: f64| eval(&primitive, &[("x".to_string(), x)].into()).unwrap();
    assert!((at(3.0) - at(0.0) - 5.0).abs() < 1e-12);
}

#[test]
fn polynomial_roots_are_complete() {
    for n in [3, 5, 7] {
        roots(&format!("x^{n}-1"), &[1.0]);
    }
    for n in [4, 6, 8, 10, 20] {
        roots(&format!("x^{n}-1"), &[-1.0, 1.0]);
    }
    roots("(x-1)^3", &[1.0]);
    roots("x^2+1e-12", &[]);
    roots("x^3-x", &[-1.0, 0.0, 1.0]);
    let big = 2e13f64.sqrt();
    roots("x^2-20000000000000", &[-big, big]);
    let close_pair = find_roots(&expr("(x-1e-6)*(x-2e-6)"), "x", &HashMap::new());
    assert_eq!(close_pair.len(), 2, "{close_pair:?}");
}

#[test]
fn only_real_zeros_count_as_roots() {
    for source in ["exp(x)", "exp(-x^2)", "1/(x-0.123)", "1/x", "1/(1+exp(x))"] {
        roots(source, &[]);
    }
    roots("exp(x)-1", &[0.0]);
    roots("abs(x)-3", &[-3.0, 3.0]);
    roots("(exp(x)-2)^2", &[2f64.ln()]);
    let touching = find_roots(&expr("sin(x)-1"), "x", &HashMap::new());
    assert!(touching.len() >= 31, "{}", touching.len());
    for pair in touching.windows(2) {
        assert!(pair[1] - pair[0] > 6.0, "duplicate root: {pair:?}");
    }
    assert_eq!(solve_equation_steps(&expr("exp(x)=0"), "x").unwrap().result_latex, r"\emptyset");
}

#[test]
fn eigenvalues_converge_or_fail() {
    let cycle = |n: usize| {
        let mut rows = vec![vec![0.0; n]; n];
        for i in 0..n {
            rows[(i + 1) % n][i] = 1.0;
        }
        Matrix::new(rows).unwrap()
    };
    for n in 3..12 {
        let eigs = cycle(n).eigenvalues().unwrap();
        assert_eq!(eigs.len(), n);
        for z in &eigs {
            close(z.re.hypot(z.im), 1.0);
        }
        assert!(eigs.iter().any(|z| (z.re - 1.0).abs() < 1e-9 && z.im.abs() < 1e-9));
    }
    let known = Matrix::new(vec![vec![4.0, 1.0, 2.0], vec![0.0, 3.0, 5.0], vec![0.0, 0.0, -1.0]]).unwrap();
    let mut values: Vec<f64> = known.eigenvalues().unwrap().iter().map(|z| z.re).collect();
    values.sort_by(f64::total_cmp);
    for (a, b) in values.iter().zip([-1.0, 3.0, 4.0]) {
        close(*a, b);
    }
    assert!(scope(&["eigen([[0,-1],[1,0]])"]).is_err());
}

#[test]
fn small_pivots_are_not_singular() {
    let m = Matrix::new(vec![vec![1e-13, 0.0], vec![0.0, 1.0]]).unwrap();
    assert_eq!(m.determinant(), Some(1e-13));
    close(m.inverse().unwrap().data[0][0] / 1e13, 1.0);
    let singular = Matrix::new(vec![vec![1.0, 2.0, 3.0], vec![4.0, 5.0, 6.0], vec![7.0, 8.0, 9.0]]).unwrap();
    assert_eq!(singular.determinant(), Some(0.0));
    assert!(singular.inverse().is_err());
}

#[test]
fn temperatures_use_their_zero_point() {
    for (rows, expected) in [
        (vec!["T=20 [degC]", "T -> [K]"], "293.15 K"),
        (vec!["20 [degC] -> [K]"], "293.15 K"),
        (vec!["-5 [degC] -> [K]"], "268.15 K"),
        (vec!["20 [°C] -> [K]"], "293.15 K"),
        (vec!["T=20 [degC]", "T - 293.15 [K]"], "0 K"),
        (vec!["T=20 [degC]", "T + 5 [K]"], "298.15 K"),
        (vec!["300 [K] -> [degC]"], "26.85 degC"),
        (vec!["30 [degC] - 20 [degC]"], "10 K"),
        // Differences inside a compound unit carry no offset.
        (vec!["2 [kg] * 3 [J/(kg*degC)] * 10 [K]"], "60 J"),
    ] {
        assert_eq!(scope(&rows).as_deref(), Ok(expected), "{rows:?}");
    }
    assert!(scope(&["20 [degC] + 5 [degC]"]).is_err());
    assert!(scope(&["3 [J/K] * (25 [degC])"]).is_err());
}

#[test]
fn unit_powers_and_small_values_survive() {
    let huge = scope(&["b=2 [m]", "b^200"]).unwrap();
    assert!(huge.contains("m^200") && huge.contains("e60"), "{huge}");
    assert!(scope(&["b=2 [m]", "b^2000"]).is_err());
    let small = scope(&["q=3e-19 [J]", "q*2"]).unwrap();
    assert_eq!(small, "6e-19 J");
    assert_eq!(scope(&["a=2 [m]", "a/1e-20"]).as_deref(), Ok("2e20 m"));
    assert_eq!(scope(&["sin(30 [deg])"]).as_deref(), Ok("0.5"));
}

#[test]
fn lean_keeps_grouping() {
    for (source, expected) in [
        (r"\left(\frac{a}{b}\right)^{2}", "((a) / (b)) ^ 2"),
        (r"\frac{a}{b}^{2}", "((a) / (b)) ^ 2"),
        (r"(a+b)^{2}", "(a + b) ^ 2"),
        (r"\sin\frac{a}{b}", "Real.sin ((a) / (b))"),
    ] {
        assert_eq!(to_lean4(&parse_latex(source)), expected, "{source}");
    }
}

#[test]
fn exact_paths_agree_with_floating_point() {
    let e = mathlist_to_expr(&parse_latex(r"\frac{1}{2}+12^{3}")).unwrap();
    assert_eq!(eval_exact_rational(&e, &HashMap::new()).unwrap().to_f64(), 1728.5);
    assert_eq!(evaluate_decimal("10^2", &HashMap::new(), 0).unwrap(), "100");
}

/// These strings were run through Python, Node and rustc and matched `eval`.
#[test]
fn generated_code_keeps_the_value() {
    use TargetLang::*;
    let auto = |s: &str, lang| generate_code(&parse_auto(s), lang);
    for (source, lang, expected) in [
        ("-x^2", Excel, "=-(x^2)"),
        ("2^3^2", Matlab, "2.^(3.^2)"),
        ("2^3^2", Excel, "=2^(3^2)"),
        ("max(x,y,1)", PythonNumpy, "np.maximum(np.maximum(x, y), 1)"),
        ("max(x,y,1)", Rust, "(x).max(y).max(1.0_f64)"),
        ("max(x,y,1)", JavaScript, "Math.max(x, y, 1)"),
        ("max(x,y,1)", Cpp, "std::max({x, y, 1.0})"),
        ("atan2(x,y)", Excel, "=ATAN2(y, x)"),
        ("log(8,2)", Wolfram, "Log[2, 8]"),
        ("sqrt(y)", JavaScript, "Math.sqrt(y)"),
        ("sqrt(y)", PythonNumpy, "np.sqrt(y)"),
        ("0.00001*x", Wolfram, "1*^-5 * x"),
    ] {
        assert_eq!(auto(source, lang), expected, "{source}");
    }
    assert_eq!(generate_code(&parse_latex(r"\left(-2\right)^{2}"), PythonNumpy), "(-2)**2");
    let cases = parse_latex(r"\begin{cases} 1 & x^2<4 \\ 5 & x<9 \\ 7 & x\ge 9\end{cases}");
    assert_eq!(
        generate_code(&cases, JavaScript),
        "((Math.pow(x, 2) < 4) ? (1) : (((x < 9) ? (5) : (7))))"
    );
    // A later branch must not add to an earlier one that already matched.
    assert!(generate_code(&cases, Matlab).contains("~(x.^2 < 4) & (x < 9)"));
    // The quadrature helpers must not capture a user variable called `a`.
    assert!(!auto("integral(a*x,x,1,3)", Rust).contains("let (a,"));
}
