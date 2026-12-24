use rustmath_core::evaluation_scope::{Scope, format_digits};

fn sheet(digits: Option<u32>, rows: &[&str]) -> Vec<String> {
    let mut scope = Scope::default();
    scope.digits = digits;
    rows.iter()
        .map(|row| {
            let (_, value, _, error, _) = scope.evaluate(row);
            assert!(error.is_empty(), "{row}: {error}");
            value
        })
        .collect()
}

#[test]
fn a_named_result_keeps_its_full_value() {
    // Reading the value back from its text made `a` the "exact" 1767766953/1250000000.
    let rows = ["a=sqrt(2)", "a", "a^2", "b=sin(1)/10^5", "b*10^5"];
    let expected = ["a = 1.4142135624", "1.4142135624", "2", "b = 0.0000084147", "0.8414709848"];
    assert_eq!(sheet(None, &rows), expected);
    assert_eq!(sheet(Some(3), &rows), ["a = 1.41", "1.41", "2", "b = 8.41e-6", "0.841"]);
}

#[test]
fn rounded_values_never_turn_into_fractions() {
    let rows = ["a=sqrt(2)", "g(t)=a*t", "h(t)=2*g(t)", "h(1)", "w=a*u", "u=1", "w"];
    let shown = sheet(None, &rows);
    assert_eq!((shown[3].as_str(), shown[6].as_str()), ("2.8284271247", "1.4142135624"));
    let shown = sheet(Some(30), &rows);
    assert_eq!(shown[3], "2.82842712474619009760337744842");
    // The symbolic row stores a rounded coefficient, so it may not claim more than `f64`.
    assert_eq!(shown[6], "1.4142135623731");
    assert_eq!(sheet(None, &["k(t)=t/3", "k(1)"])[1], "1/3");
}

#[test]
fn digits_are_significant_and_survive_cancellation() {
    // Reference digits: Python decimal at 70 digits; tabulated values for pi and gamma(1/3).
    for (digits, source, expected) in [
        (3, "1234567.891*sqrt(2)", "1.75e6"),
        (4, "sin(1)", "0.8415"),
        (20, "pi", "3.1415926535897932385"),
        (50, "sqrt(2)", "1.4142135623730950488016887242096980785696718753769"),
        (20, "gamma(1/3)", "2.6789385347077476337"),
        (20, "ln(1+10^(-18))", "9.999999999999999995e-19"),
        (6, "e^(pi*sqrt(163))-262537412640768744", "-7.49927e-13"),
        (10, "sin(pi)", "0"),
        (15, "2.5 [kg]*9.81 [m/s^2]/7", "3.50357142857143 N"),
        (3, "sqrt(2)+3i", "1.41 + 3i"),
    ] {
        assert_eq!(sheet(Some(digits), &[source])[0], expected, "{source} @ {digits}");
    }
}

#[test]
fn exact_results_stay_exact_with_a_decimal_companion() {
    let mut scope = Scope::default();
    scope.digits = Some(20);
    assert_eq!(scope.evaluate("22/7").1, "22/7");
    assert_eq!(scope.approximate_text().unwrap(), "3.1428571428571428571");
    assert_eq!(scope.evaluate("2^70").1, "1180591620717411303424");
}

#[test]
fn a_redefinition_does_not_reuse_old_digits() {
    let shown = sheet(Some(20), &["a=sqrt(2)", "b=a", "a=a+1", "b", "a", "a=5", "a", "f(t)=b*t", "b=2", "f(1)"]);
    assert_eq!(shown[3], "1.4142135623730950488");
    assert_eq!(shown[4], "2.4142135623730950488");
    assert_eq!(shown[6], "5");
    assert_eq!(shown[9], "1.4142135623730950488");
}

#[test]
fn plain_numbers_format_without_padding() {
    for (value, digits, expected) in [
        (0.000123456, 3, "0.000123"),
        (9.996, 3, "10"),
        (999.96, 4, "1000"),
        (-1234.5, 2, "-1.2e3"),
        (1234.0, 2, "1234"),
        (0.0, 5, "0"),
        (1.0 / 3.0, 50, "0.333333333333333"),
    ] {
        assert_eq!(format_digits(value, Some(digits)), expected);
    }
}
