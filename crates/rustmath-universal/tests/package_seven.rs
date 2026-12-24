use rustmath_universal::{Evidence, Status, solve, solve_json};
use serde_json::json;
#[test]
fn starts_and_constraints() {
    let src = json!({"task":"optimize","input":"(x-2)^2+(y-1)^2","variables":["x","y"],
        "optimization":{"method":"bfgs","initial":[0,0],"bounds":[[-3,3],[-3,3]],"constraints":["x+y<=1","y>=0"],"starts":4,"seed":9}});
    let s = solve_json(&src.to_string());
    assert_eq!(s, solve_json(&src.to_string()));
    let a: serde_json::Value = serde_json::from_str(&s).unwrap();
    let m = &a["optimization"];
    assert_eq!(m["starts"], 4, "{s}");
    assert_eq!(m["converged"], true, "{s}");
    assert_eq!(m["variable_scales"], json!([6., 6.]));
    assert!(m["max_violation"].as_f64().unwrap() < 1e-6);
    assert!((a["value"].as_f64().unwrap() - 2.).abs() < 1e-6);
    assert_eq!(m["residuals"].as_array().unwrap().len(), 2);
    let a = solve("optimize((x-2)^2+(y-1)^2,x=0,y=0,constraint(x+y=1))");
    assert!(a.optimization.unwrap().converged);
    assert!((a.value.unwrap() - 2.).abs() < 1e-6);
}
#[test]
fn unscaled_and_limits() {
    let q = json!({"task":"optimize","input":"(x-2)^2+(y-1)^2","variables":["x","y"],
 "optimization":{"initial":[0,0],"bounds":[[-5,5],[-5,5]],"scale":false}});
    let ask = |q: &serde_json::Value| {
        serde_json::from_str::<serde_json::Value>(&solve_json(&q.to_string())).unwrap()
    };
    assert_eq!(ask(&q)["optimization"]["variable_scales"], json!([1., 1.]));
    let mut q = q;
    q["optimization"]["initial"] = json!([0]);
    assert_eq!(ask(&q)["status"], "Invalid");
    q["optimization"]["initial"] = json!([0, 0]);
    q["optimization"]["constraints"] = json!(["x<=-1", "x>=1"]);
    let r = ask(&q);
    assert_ne!(r["status"], "Solved");
    assert_ne!(r["optimization"]["converged"], true);
}
#[test]
fn required_certificates() {
    for (mode, y) in [("half_even", "0.12"), ("half_away", "0.13")] {
        let a = solve(&format!("certified(1/8,2,{mode})"));
        assert_eq!(a.evidence, Evidence::Certified);
        assert!(a.rounding.unwrap().certified);
        assert_eq!(a.result, y);
    }
    let a = solve("certified(sqrt(2),30)");
    assert_eq!(a.result, "1.414213562373095048801688724210");
    let a = solve(r"certified(\operatorname{Cl2}(1),20)");
    assert_ne!(a.status, Status::Solved);
    assert!(!a.rounding.unwrap().certified && a.result.is_empty() && a.value.is_none());
}
