use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

use rustmath_universal::{Reason, Task};
fn result(s: &str, v: f64, u: &str) -> Answer {
    let a = ok(s);
    assert_eq!(a.task, Task::Question);
    assert!((a.value.unwrap() - v).abs() < 1e-8, "{a:?}");
    assert_eq!(a.unit.as_deref().unwrap_or(""), u);
    a
}
#[test]
fn turkish() {
    result(
        "Bir araç 80 km/saat hızla 3 saat hareket ediyor. Toplam kaç kilometre yol alır?",
        240.,
        "km",
    );
    result(
        "Bir araç 2,5 saat boyunca 60 km/sa hızla gider. Kaç km yol alır?",
        150.,
        "km",
    );
}
#[test]
fn english() {
    result(
        "A car travels at 80 km/h for 3 hours. How far does it travel?",
        240.,
        "km",
    );
    result(
        "A car covers 120 kilometers in 90 minutes. What is its speed in km/h?",
        80.,
        "km/h",
    );
}
#[test]
fn equations() {
    result(
        "Twice a number plus 4 equals 18. What is the number?",
        7.,
        "",
    );
    result("Bir sayının 3 katının 2 eksiği 10 ise sayı kaçtır?", 4., "");
    result("2 km kaç metre?", 2000., "m");
    let a = result(
        "A 3 kg mass accelerates at 4 m/s^2. What force is required?",
        12.,
        "N",
    );
    assert!(a.trace.iter().any(|s| s == "F = m * a"));
    result(
        "A force of 12 N acts on 3 kg. What is the acceleration?",
        4.,
        "m/s^2",
    );
}
#[test]
fn variables() {
    let a = result("12 V gerilim ve 4 Ohm direnç için akım kaç A?", 3., "A");
    assert_eq!(a.variable, "I");
    assert!(a.assignments.contains_key("V") && a.assignments.contains_key("R"));
}
#[test]
fn units() {
    result(
        "A 500 W heater operates for 2 minutes. How many kJ of energy?",
        60.,
        "kJ",
    );
    result(
        "A force of 2 kN acts on 100 cm². What is the pressure in kPa?",
        200.,
        "kPa",
    );
    result(
        "A 2 kg sample has volume 1 L. What is its density?",
        2000.,
        "kg/m^3",
    );
}
#[test]
fn questions() {
    result("What is 7 plus 3 times 2?", 13., "");
    result("ask(18 bölü 3 kaçtır?)", 6., "");
    assert_ne!(ok("2+3").task, Task::Question);
}
#[test]
fn explanation() {
    let a = result(
        "A car travels 100 km in 2 hours. Find speed in km/h.",
        50.,
        "km/h",
    );
    assert!(a.trace.iter().any(|s| s.contains("v = 100000 / 7200")));
    assert!(a.trace.last().unwrap().contains("km/h"));
}
#[test]
fn incomplete() {
    assert_eq!(
        solve("A car drives at 10 km/h. How far?").reason,
        Some(Reason::MissingParameter)
    );
    assert_eq!(
        solve("Bir araç 10 km/h ve 20 km/h ile 1 saat gitti. Kaç km?").reason,
        Some(Reason::Contradiction)
    );
    bad("What force for 2 kg and 3 s?");
    bad("What speed for 1 m and 0 s?");
    bad("How far at 10 km/h for three hours?");
}
