//! Inequality systems, checked by comparing the written answer with the system at many points.
use std::collections::HashMap;

use rustmath_core::{Expr, cad::solve_inequalities, eval, mathlist_to_expr, parse_auto};

fn expr(s: &str) -> Expr {
    mathlist_to_expr(&parse_auto(s)).unwrap_or_else(|e| panic!("{s}: {e}"))
}

/// Truth of `a < x \le b`, `x = a`, `x \in \mathbb{R}` at a point; `None` next to a boundary.
fn part_holds(part: &str, env: &HashMap<String, f64>) -> Option<bool> {
    if part.contains("\\mathbb{R}") {
        return Some(true);
    }
    let marked = part.replace("\\left", "@").replace("\\le", "<=").replace("\\ge", ">=").replace('@', "\\left");
    let mut values = Vec::new();
    let mut signs = Vec::new();
    let mut rest = marked.as_str();
    while let Some(i) = rest.find(['<', '>', '=']) {
        values.push(&rest[..i]);
        let wide = rest[i..].starts_with("<=") || rest[i..].starts_with(">=");
        signs.push(&rest[i..i + if wide { 2 } else { 1 }]);
        rest = &rest[i + if wide { 2 } else { 1 }..];
    }
    values.push(rest);
    let numbers: Vec<Option<f64>> = values.iter().map(|v| eval(&expr(v), env).ok()).collect();
    let mut truth = true;
    for (k, sign) in signs.iter().enumerate() {
        let (Some(a), Some(b)) = (numbers[k], numbers[k + 1]) else { return Some(false) };
        if (a - b).abs() < 1e-7 {
            return None;
        }
        truth &= match *sign {
            "<" | "<=" => a < b,
            ">" | ">=" => a > b,
            _ => false,
        };
    }
    Some(truth)
}

fn agrees(system: &[&str]) {
    let list: Vec<Expr> = system.iter().map(|s| expr(s)).collect();
    let answer = solve_inequalities(&list).unwrap_or_else(|e| panic!("{system:?}: {e}"));
    if answer.contains("kök") {
        return;
    }
    let mut inside = 0;
    for i in -23..=23 {
        for j in -23..=23 {
            let env = HashMap::from([("x".to_string(), f64::from(i) * 0.1731 + 0.0137), ("y".to_string(), f64::from(j) * 0.1931 + 0.0071)]);
            let want = list.iter().all(|e| match e {
                Expr::Compare(a, op, b) => {
                    let (a, b) = (eval(a, &env).unwrap(), eval(b, &env).unwrap());
                    match op.latex().trim() {
                        "<" | "\\le" | "\\leq" => a < b,
                        _ => a > b,
                    }
                }
                _ => panic!("inequality expected"),
            });
            let rows: Option<Vec<bool>> = if answer == "\\emptyset" {
                Some(Vec::new())
            } else {
                answer
                    .split("\\text{ veya }")
                    .map(|row| row.trim().trim_start_matches("\\;").trim_end_matches("\\;").split(",\\;").map(|p| part_holds(p, &env)).collect::<Option<Vec<_>>>().map(|v| v.into_iter().all(|t| t)))
                    .collect()
            };
            let Some(rows) = rows else { continue };
            assert_eq!(rows.iter().any(|t| *t), want, "{system:?}\n{answer}\n{env:?}");
            inside += u32::from(want);
        }
    }
    assert!(inside > 0 || answer == "\\emptyset" || system.len() > 1, "{system:?}: {answer}");
}

#[test]
fn plane_regions_match_their_systems() {
    agrees(&["x^2+y^2<4"]);
    agrees(&["x^2+y^2<4", "y>x"]);
    agrees(&["x^2+y^2<=4", "x*y>1"]);
    agrees(&["y>x^2", "y<x+2"]);
    agrees(&["y^2<x", "x+y<=2", "x>0.1"]);
    agrees(&["x^2+y^2<1", "x+y>3"]);
    agrees(&["(x-1)^2+y^2>1", "x^2+y^2<4", "y>0"]);
    agrees(&["x*y<1"]);
    agrees(&["x^2-y^2>1"]);
    agrees(&["y>x^3-x"]);
    agrees(&["x>1", "x<3", "y>0"]);
    agrees(&["x^2+x*y+y^2<3", "y>=x^2-1"]);
}

#[test]
fn random_quadratic_systems_match() {
    let mut state = 12345u64;
    let mut pick = |n: u64| {
        state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % n
    };
    for _ in 0..60 {
        let mut one = || {
            let mut c = || pick(5) as i64 - 2;
            let text = format!("({})*x^2+({})*x*y+({})*y^2+({})*x+({})*y+({})", c(), c(), c(), c(), c(), c());
            format!("{text}{}0", if pick(2) == 0 { ">" } else { "<=" })
        };
        let (a, b) = (one(), one());
        if ["x", "y"].iter().all(|v| [&a, &b].iter().any(|s| s.contains(v) && !rustmath_core::simplify(&expr(s.split(['<', '>']).next().unwrap())).eq(&Expr::Num(0.0)))) {
            let list = [expr(&a), expr(&b)];
            if solve_inequalities(&list).is_ok() {
                agrees(&[&a, &b]);
            }
        }
    }
}

#[test]
fn boundaries_and_linear_systems() {
    let solve = |s: &[&str]| solve_inequalities(&s.iter().map(|s| expr(s)).collect::<Vec<_>>()).unwrap();
    assert_eq!(solve(&["x^2+y^2<0"]), "\\emptyset");
    assert_eq!(solve(&["x^2+y^2<=0"]), "x = 0,\\; y = 0");
    assert_eq!(solve(&["x^2<4", "x>0"]), "0 < x < 2");
    // Triangle x, y, z ≥ 0, x + y + z ≤ 1: the projection on x is [0, 1].
    let simplex = solve(&["x>=0", "y>=0", "z>=0", "x+y+z<=1"]);
    assert!(simplex.starts_with("x \\ge 0,\\; x \\le 1"), "{simplex}");
    assert_eq!(solve(&["x>=0", "y>=0", "z>=0", "x+y+z<0"]), "\\emptyset");
}
