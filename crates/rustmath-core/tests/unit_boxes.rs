//! A unit is written only in a unit box; every letter outside it is a variable.
use std::collections::HashMap;

use rustmath_core::{
    MathWorksheet, Quantity, TargetLang, differentiate, eval, eval_quantity_text, evaluation_scope::Scope,
    expr_to_latex, generate_code, mathlist_to_expr, parse_auto, parse_unit, simplify,
};

fn si(source: &str) -> Quantity {
    eval_quantity_text(source, &HashMap::new()).unwrap_or_else(|e| panic!("{source}: {e}"))
}

fn error(source: &str) -> String {
    match eval_quantity_text(source, &HashMap::new()) {
        Ok(q) => panic!("{source} gave {q}"),
        Err(e) => e,
    }
}

fn scope(rows: &[&str]) -> Vec<String> {
    let mut scope = Scope::default();
    rows.iter().map(|row| { let r = scope.evaluate(row); if r.3.is_empty() { r.1 } else { format!("!{}", r.3) } }).collect()
}

fn sheet(rows: &[&str]) -> Vec<String> {
    let mut sheet = MathWorksheet::new("t");
    for row in rows {
        sheet.add_row("", *row, None);
    }
    sheet.rows.iter().map(|r| r.display_result.clone()).collect()
}

#[test]
fn text_and_latex_boxes_agree() {
    for (source, want, like) in [
        ("12 [kN] / 300 [mm^2]", 4e7, "Pa"),
        ("12[kN]/300[mm^2]", 4e7, "Pa"),
        (r"\frac{12 [kN]}{300 [mm^2]}", 4e7, "Pa"),
        (r"\frac{\qty{12}{kN}}{\qty{300}{mm^2}}", 4e7, "Pa"),
        (r"\frac{\SI{12}{\kilo\newton}}{300\,\unit{mm^{2}}}", 4e7, "Pa"),
        (r"\sqrt{9 [mm^2]}", 3e-3, "m"),
        ("sqrt(9 [mm^2])", 3e-3, "m"),
        ("(300 [mm])^2", 0.09, "m^2"),
        ("10^3 [N]", 1e3, "N"),
        ("2^(3 [m]/1 [m]) [s]", 8.0, "s"),
        ("2.5e-3 [m]", 2.5e-3, "m"),
        ("5 [kg]/(2 [m s])", 2.5, "Pa s"),
        ("5 [kg]/2 [ms]", 2500.0, "kg/s"),
        ("60 [km/h] * 30 [min]", 3e4, "m"),
        ("-5 [m] + 7 [m]", 2.0, "m"),
        ("|-5 [m]|", 5.0, "m"),
        ("max(0, 3 [m], 20 [cm])", 3.0, "m"),
        ("sum(k*2 [m], k, 1, 3)", 12.0, "m"),
        ("integral(3 [N/m]*x, x, 0 [m], 2 [m])", 6.0, "N m"),
        ("cos(60 [deg])", 0.5, ""),
        ("50 [%] * 8 [N]", 4.0, "N"),
        ("70 [kg] * g_0", 70.0 * 9.80665, "N"),
    ] {
        let q = si(source);
        assert!((q.si_value - want).abs() <= 1e-12 * want.abs(), "{source}: {}", q.si_value);
        assert_eq!(q.dimension, parse_unit(like).unwrap().dimension, "{source}");
    }
}

#[test]
fn variables_and_units_never_meet() {
    let rows = ["m = 3 [kg]", "s = 2", "N = 7", "F = 12 [kN]", "A = 300 [mm^2]", "sigma = F / A -> [MPa]", "m*s", "5 [m] * s", "N*m", "2*F"];
    let want = ["m = 3 kg", "s = 2", "N = 7", "F = 12 kN", "A = 300 mm^2", "sigma = 40 MPa", "6 kg", "10 m", "21 kg", "24 kN"];
    assert_eq!(scope(&rows), want);
    assert_eq!(sheet(&rows), want.map(|w| w.split_once(" = ").map_or(w, |(_, r)| r)));
    // Without a box `kN` is a name like any other.
    assert_eq!(scope(&["kN = 4", "12*kN"])[1], "48");
    assert!(sheet(&["12*kN"])[0].contains("[kN]"));
}

#[test]
fn incompatible_dimensions_are_refused() {
    for source in ["2 [m] + 3 [s]", "2 [m] + 3", "sin(2 [m])", "2^(3 [s])", "sqrt(2 [m])", "max(1 [m], 2 [s])", "3 [kg] -> [m]"] {
        assert!(!error(source).is_empty(), "{source}");
    }
    assert!(error("2 [m] + 3 [s]").contains("Boyut uyumsuzluğu"));
    assert!(error("3 [foo]").contains("foo"));
    assert!(error("300 [mm]^2").contains("kutunun içine"));
    assert!(error("3 [m] -> km").contains("[km]"));
    assert!(!error("1 [m] / 0").is_empty());
}

#[test]
fn temperature_points_and_differences_are_chosen_in_the_box() {
    let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-9, "{a} != {b}");
    close(si("20 [°C]").si_value, 293.15);
    close(si("20 [°C] + 5 [Δ°C]").si_value, 298.15);
    close(si("4186 [J/(kg °C)] * 2 [kg] * 10 [Δ°C]").si_value, 83720.0);
    assert_eq!(si("20 [°C]").to_string(), "20 °C");
    assert_eq!(si("-5 [°C]").to_string(), "-5 °C");
    assert!(error("2 [kg] * 20 [°C]").contains("Δ°C"));
    assert!(error("20 [°C] + 5 [°C]").contains("Δ°C"));
}

#[test]
fn brackets_keep_their_other_meanings() {
    let rows = ["A = [[2, -1], [-1, 4]]", "A[2, 2]", "2*A", "m = 1", "A[m, m]", "2*[[1, 2], [3, 4]]"];
    let out = scope(&rows);
    assert_eq!(out[1], "4");
    assert_eq!(out[4], "2");
    assert!(out.iter().all(|r| !r.starts_with('!')), "{out:?}");
    assert_eq!(eval(&mathlist_to_expr(&parse_auto(r"2 \cdot [3+4]")).unwrap(), &HashMap::new()), Ok(14.0));
    assert_eq!(eval(&mathlist_to_expr(&parse_auto(r"\sqrt[3]{8}")).unwrap(), &HashMap::new()), Ok(2.0));
}

#[test]
fn the_box_survives_every_round_trip() {
    for source in ["3 [mm^2]", "5 [N m]", "2 [kg/(m s)]", "7 [µm]", "4 [°C]", "1 [m s^-2]", r"\frac{12 [kN]}{300 [mm^2]}"] {
        let list = parse_auto(source);
        let expr = mathlist_to_expr(&list).unwrap();
        let q = si(source);
        for text in [rustmath_core::to_latex(&list), expr_to_latex(&expr), generate_code(&list, TargetLang::Datenburg)] {
            let back = si(&text);
            assert_eq!((back.si_value, back.dimension), (q.si_value, q.dimension), "{source} -> {text}");
        }
        assert_eq!(parse_auto(&rustmath_core::to_latex(&list)), list, "{source}");
    }
}

#[test]
fn the_engine_treats_a_box_as_a_constant() {
    let expr = mathlist_to_expr(&parse_auto("3 [N/m] * x^2")).unwrap();
    let slope = simplify(&differentiate(&expr, "x").unwrap());
    let at = HashMap::from([("x".to_string(), Quantity::with_unit(2.0, "m").unwrap())]);
    let q = rustmath_core::eval_quantity(&slope, &at).unwrap();
    assert_eq!(q.to_string(), "12 N");
    assert!(eval(&expr, &HashMap::from([("x".into(), 1.0)])).unwrap_err().contains("birim"));
    let area = rustmath_core::symbolic_integrate(&mathlist_to_expr(&parse_auto("3 [N/m] * x")).unwrap(), "x").unwrap();
    assert_eq!(rustmath_core::eval_quantity(&area, &at).unwrap().to_string(), "6 J");
    let solve = |source: &str, var: &str| {
        rustmath_core::solve_equation_steps(&mathlist_to_expr(&parse_auto(source)).unwrap(), var).unwrap().result_latex
    };
    assert_eq!(solve("F/(300 [mm^2]) = 40 [MPa]", "F"), r"F = 12000\,\unit{N}");
    assert_eq!(solve("x^2 = 9 [mm^2]", "x"), r"x_{1} = -0.003\,\unit{m},\quad x_{2} = 0.003\,\unit{m}");
    assert_eq!(solve("0.5 * 15 [kg] * v^2 = 1080 [J]", "v"), r"v_{1} = -12\,\unit{m/s},\quad v_{2} = 12\,\unit{m/s}");
    assert!(solve("F/A = 40 [MPa]", "F").contains(r"\unit{MPa}"));
    // Generated programs compute in SI.
    assert_eq!(generate_code(&parse_auto("3 [km] * k"), TargetLang::JavaScript).replace(".0", ""), "3 * 1000 * k");
    let mut undefined = Scope::default();
    let symbolic = undefined.evaluate("x * 3 [mm]");
    assert!(symbolic.3.is_empty() && symbolic.1.contains("3 [mm]"), "{symbolic:?}");
    let square = simplify(&mathlist_to_expr(&parse_auto("(3 [N/m] * x)^2")).unwrap());
    let at = HashMap::from([("x".to_string(), Quantity::with_unit(1.0, "m").unwrap())]);
    let back = eval_quantity_text(&expr_to_latex(&square), &at).unwrap();
    assert_eq!((back.si_value, back.dimension), (9.0, parse_unit("N^2").unwrap().dimension), "{}", expr_to_latex(&square));
}
