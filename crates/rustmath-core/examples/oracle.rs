//! Batch worker for `tools/oracle/check.py`: one tab-separated question per line on stdin,
//! one answer per line on stdout. Results are written as fully parenthesised prefix calls so
//! that the reference side never has to interpret this engine's own notation.
use std::collections::HashMap;
use std::io::{BufRead, Write};

use rustmath_core::*;

fn plain(e: &Expr) -> String {
    let two = |f: &str, a: &Expr, b: &Expr| format!("{f}({},{})", plain(a), plain(b));
    let bound = |f: &str, var: &str, a: &Expr, b: &Expr, body: &Expr| {
        format!("{f}(lambda V_{var}: {},{},{})", plain(body), plain(a), plain(b))
    };
    match e {
        Expr::Num(v) => format!("num({v:e})"),
        Expr::ExactInt(s) => format!("mpf({s})"),
        Expr::Var(v) => format!("V_{}", v.replace('π', "pi").replace('γ', "euler").replace('ω', "omega")),
        Expr::Neg(a) => format!("neg({})", plain(a)),
        Expr::Add(a, b) => two("add", a, b),
        Expr::Sub(a, b) => two("sub", a, b),
        Expr::Mul(a, b) => two("mul", a, b),
        Expr::Div(a, b) => two("div", a, b),
        Expr::Pow(a, b) => two("power", a, b),
        Expr::Call(f, a) => format!("F_{f}({})", plain(a)),
        Expr::CallMulti(f, args) => format!("F_{f}({})", args.iter().map(plain).collect::<Vec<_>>().join(",")),
        Expr::Abs(a) => format!("F_abs({})", plain(a)),
        Expr::Factorial(a) => format!("F_factorial({})", plain(a)),
        Expr::Sum { var, start, end, body } => bound("summation", var, start, end, body),
        Expr::Prod { var, start, end, body } => bound("product", var, start, end, body),
        Expr::Integral { var, lower, upper, body } => bound("integral", var, lower, upper, body),
        Expr::Equation(a, b) => two("equation", a, b),
        Expr::Piecewise(branches) => branches.iter().rev().fold("None".into(), |rest, (value, c)| {
            format!("({} if {} else {rest})", plain(value), condition(c))
        }),
        other => format!("unsupported({:?})", format!("{other:?}").chars().take(60).collect::<String>()),
    }
}

fn condition(c: &Condition) -> String {
    match c {
        Condition::Always => "True".into(),
        Condition::Compare(a, op, b) => {
            let op = match op {
                CmpOp::Lt => "<",
                CmpOp::Le => "<=",
                CmpOp::Gt => ">",
                CmpOp::Ge => ">=",
                CmpOp::Eq => "==",
                CmpOp::Ne => "!=",
            };
            format!("({} {op} {})", plain(a), plain(b))
        }
        Condition::And(a, b) => format!("({} and {})", condition(a), condition(b)),
        Condition::Or(a, b) => format!("({} or {})", condition(a), condition(b)),
    }
}

fn answer(f: &[&str]) -> Result<String, String> {
    let arg = |i: usize| f.get(i).copied().unwrap_or("");
    let input = arg(2);
    if arg(1) == "matrix" {
        return matrix_expr::evaluate_matrix_program(input, &HashMap::new()).map(|m| m.to_latex());
    }
    if arg(1) == "tool" {
        return rustmath_core::tools::run(arg(3), input).ok_or("bilinmeyen araç")?.map(|t| t.replace('\n', " | "));
    }
    let expr = mathlist_to_expr(&parse_auto(input))?;
    let num = |s: &str| s.parse::<f64>().map_err(|_| format!("sayı değil: {s}"));
    let show = |r: Result<Expr, String>| r.map(|e| plain(&e));
    match arg(1) {
        "eval" => match evaluate(&expr, &HashMap::new())? {
            Number::Exact(r) => Ok(r.to_string()),
            Number::Approx(v) => Ok(format!("{v:e}")),
        },
        "at" => Ok(format!("{:e}", eval_accurate(&expr, &HashMap::from([("x".to_string(), num(arg(3))?)]))?)),
        "slope" => Ok(format!("{:e}", eval_accurate(&differentiate(&expr, "x")?, &HashMap::from([("x".to_string(), num(arg(3))?)]))?)),
        "parse" => Ok(plain(&expr)),
        "simplify" => Ok(plain(&tidy::tidy(&expr))),
        "expand" => Ok(plain(&expand(&expr))),
        "factor" => algebra::factor_full(&expr).map(|e| plain(&e)).ok_or_else(|| "çarpanlara ayrılamadı".into()),
        "diff" => show(differentiate(&expr, "x")),
        "integrate" => show(symbolic_integrate(&expr, "x")),
        "taylor" => show(taylor_series(&expr, "x", num(arg(3))?, arg(4).parse().unwrap_or(5))),
        "laplace" => show(laplace(&expr, "t", "s")),
        "ilaplace" => show(inverse_laplace(&expr, "s", "t")),
        "roots" => Ok(format!("{:?}", find_roots(&expr, "x", &HashMap::new()))),
        "solve" => solve_equation_steps(&expr, "x").map(|s| s.result_latex),
        "dsolve" => {
            let sol = dsolve(&expr, "y", "x", &[])?;
            match sol.rhs() {
                Some(rhs) => Ok(plain(rhs)),
                None => Ok(format!("implicit {}", plain(&sol.solution))),
            }
        }
        "family" => solve_equation_steps(&expr, "x").and_then(|s| {
            rustmath_core::verify::listed_values(&s.result_latex, -7.0, 7.0).map(|v| format!("{v:?}")).ok_or(s.result_latex)
        }),
        "limit" => {
            let point = match arg(3) {
                "oo" => LimitPoint::PosInfinity,
                "-oo" => LimitPoint::NegInfinity,
                s => LimitPoint::Finite(num(s)?),
            };
            Ok(match symbolic_limit_exact(&expr, "x", point) {
                LimitResult::Finite(v) => format!("num({v:e})"),
                LimitResult::Symbolic(e) => plain(&e),
                LimitResult::PosInfinity => "oo".into(),
                LimitResult::NegInfinity => "-oo".into(),
                other => return Err(other.to_latex()),
            })
        }
        op => Err(format!("bilinmeyen işlem {op}")),
    }
}

fn main() {
    let run = || {
        let mut out = std::io::stdout().lock();
        for line in std::io::stdin().lock().lines().map_while(Result::ok) {
            let fields: Vec<&str> = line.split('\t').collect();
            let reply = std::panic::catch_unwind(|| answer(&fields)).unwrap_or_else(|_| Err("PANİK".into()));
            let (state, text) = match reply {
                Ok(t) => ("ok", t),
                Err(t) => ("err", t),
            };
            let _ = writeln!(out, "{}\t{state}\t{}", fields[0], text.replace(['\n', '\t'], " "));
            let _ = out.flush();
        }
    };
    std::thread::Builder::new().stack_size(256 << 20).spawn(run).unwrap().join().unwrap();
}
