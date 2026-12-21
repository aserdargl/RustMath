use std::collections::{BTreeSet, HashMap};

use crate::ast::{MathList, MatrixKind, Node};
use crate::complex::{Complex, eval_complex};
use crate::linalg::Matrix;
use crate::units::{Quantity, eval_quantity, parse_unit};
use crate::{
    Expr, Rational, coalesce_known_aliases, differentiate, eval, eval_exact_rational,
    expr_to_mathlist, mathlist_to_expr, parse_auto, simplify, substitute, symbolic_integrate,
    to_latex, to_unicode_plain,
};

pub fn format_f64(v: f64) -> String {
    if !v.is_finite() {
        return v.to_string();
    }
    if v.fract() == 0.0 && v.abs() < 1e15 {
        return format!("{}", v.round() as i64);
    }
    if v != 0.0 && (v.abs() < 1e-6 || v.abs() >= 1e15) {
        return format!("{v:.8e}");
    }
    format!("{v:.10}")
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

pub fn split_assignment(input: &str) -> Option<(&str, &str)> {
    for token in [":=", "≔", r"\coloneqq", r"\coloneq"] {
        if let Some((left, right)) = input.split_once(token) {
            if token.starts_with('\\') && right.starts_with(|ch: char| ch.is_ascii_alphabetic()) {
                continue;
            }
            let lhs = left.trim();
            let rhs = right.trim();
            if is_valid_ident(lhs) && !rhs.is_empty() {
                return Some((lhs, rhs));
            }
        }
    }
    let bytes = input.as_bytes();
    for (i, &b) in bytes.iter().enumerate() {
        if b == b'=' {
            let prev = if i > 0 { bytes[i - 1] } else { 0 };
            let next = bytes.get(i + 1).copied().unwrap_or(0);
            if prev != b'=' && prev != b'<' && prev != b'>' && prev != b'!' && next != b'=' {
                let lhs = input[..i].trim();
                let rhs = input[i + 1..].trim();
                if is_valid_ident(lhs) && !rhs.is_empty() {
                    return Some((lhs, rhs));
                }
            }
        }
    }
    None
}

pub fn is_definition(input: &str) -> bool {
    split_assignment(input).is_some() || split_function_assignment(input).is_some()
}

pub fn is_valid_ident(s: &str) -> bool {
    let mut chars = s.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !(first.is_alphabetic() || first == '_') {
        return false;
    }
    chars.all(|c| c.is_alphanumeric() || c == '_')
}

fn format_rational(r: &Rational) -> String {
    if r.den == 1 {
        r.num.to_string()
    } else {
        format!("{}/{}", r.num, r.den)
    }
}

fn format_rational_latex(r: &Rational) -> String {
    if r.den == 1 {
        r.num.to_string()
    } else if r.num < 0 {
        format!("-\\frac{{{}}}{{{}}}", r.num.unsigned_abs(), r.den)
    } else {
        format!("\\frac{{{}}}{{{}}}", r.num, r.den)
    }
}

pub fn source_to_latex(raw: &str) -> String {
    let list = parse_auto(raw);
    to_latex(&list)
}

pub fn expression_for_evaluation(source: &str, aliases: &[String]) -> Result<Expr, String> {
    expression_for_evaluation_with_functions(source, aliases, &HashMap::new())
}

fn expression_for_evaluation_with_functions(
    source: &str,
    aliases: &[String],
    funcs: &HashMap<String, (Vec<String>, Expr)>,
) -> Result<Expr, String> {
    if let Some((name, call)) = source.split_once('(') {
        let name = name.trim();
        if matches!(name, "integrate" | "integral" | "diff" | "derivative")
            && let Some(body) = call.strip_suffix(')') {
                let mut level = 0;
                let mut separator = None;
                let mut balanced = true;
                for (index, character) in body.char_indices() {
                    match character {
                        '(' | '[' | '{' => level += 1,
                        ')' | ']' | '}' => {
                            level -= 1;
                            balanced &= level >= 0;
                        }
                        ',' if level == 0
                            && separator.replace(index).is_some() => {
                                balanced = false;
                                break;
                            }
                        _ => {}
                    }
                }
                if balanced && level == 0
                    && let Some(index) = separator {
                        let variable = body[index + 1..].trim();
                        if is_valid_ident(variable) {
                            let expression = expand_user_functions(
                                &expression_for_evaluation_with_functions(
                                    body[..index].trim(),
                                    aliases,
                                    funcs,
                                )?,
                                funcs,
                                0,
                            );
                            return if matches!(name, "integrate" | "integral") {
                                symbolic_integrate(&expression, variable)
                            } else {
                                differentiate(&expression, variable)
                            };
                        }
                    }
            }
    }
    let list = coalesce_known_aliases(&parse_auto(source), aliases);
    Ok(expand_user_functions(&mathlist_to_expr(&list)?, funcs, 0))
}

#[derive(Default)]
pub struct Scope {
    pub numeric: HashMap<String, f64>,
    exact: HashMap<String, Rational>,
    pub symbolic: HashMap<String, Expr>,
    pub quantities: HashMap<String, Quantity>,
    pub complex_vars: HashMap<String, Complex>,
    pub matrices: HashMap<String, Matrix>,
    pub functions: HashMap<String, (Vec<String>, Expr)>,
    definitions: HashMap<String, usize>,
    failed: std::collections::HashSet<String>,
    pub dependencies: HashMap<usize, Vec<usize>>,
    pub approximate: Option<f64>,
}

const RESERVED_FUNCTION_NAMES: &[&str] = &[
    "sin", "cos", "tan", "cot", "sec", "csc", "arcsin", "arccos", "arctan", "asin", "acos",
    "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "ln", "log", "log10", "log2",
    "exp", "sqrt", "cbrt", "abs", "floor", "ceil", "round", "sign", "min", "max", "integrate",
    "integral", "diff", "derivative", "det", "inv", "transpose", "trace", "rank", "rref",
    "eigen", "solve", "lim", "limit",
];

pub fn split_function_assignment(input: &str) -> Option<(&str, Vec<String>, &str)> {
    let mut split_at = None;
    for token in [":=", "≔", r"\coloneqq", r"\coloneq"] {
        if let Some(pos) = input.find(token) {
            let after = &input[pos + token.len()..];
            if token.starts_with('\\') && after.starts_with(|ch: char| ch.is_ascii_alphabetic()) {
                continue;
            }
            split_at = Some((pos, pos + token.len()));
            break;
        }
    }
    if split_at.is_none() {
        let bytes = input.as_bytes();
        let mut depth = 0i32;
        for (i, &b) in bytes.iter().enumerate() {
            match b {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth -= 1,
                b'=' if depth == 0 => {
                    let prev = if i > 0 { bytes[i - 1] } else { 0 };
                    let next = bytes.get(i + 1).copied().unwrap_or(0);
                    if prev != b'=' && prev != b'<' && prev != b'>' && prev != b'!' && next != b'=' {
                        split_at = Some((i, i + 1));
                        break;
                    }
                }
                _ => {}
            }
        }
    }
    let (lhs_end, rhs_start) = split_at?;
    let lhs = input[..lhs_end].trim();
    let rhs = input[rhs_start..].trim();
    if rhs.is_empty() {
        return None;
    }
    let lhs_clean = lhs.replace(r"\left(", "(").replace(r"\right)", ")");
    let open = lhs_clean.find('(')?;
    if !lhs_clean.ends_with(')') {
        return None;
    }
    let name_len = lhs.find('(').or_else(|| lhs.find(r"\left("))?;
    let name = lhs[..name_len].trim();
    if !is_valid_ident(name) || RESERVED_FUNCTION_NAMES.contains(&name) {
        return None;
    }
    let inner = lhs_clean[open + 1..lhs_clean.len() - 1].trim();
    if inner.is_empty() {
        return None;
    }
    let params: Vec<String> = inner
        .split(',')
        .map(|p| p.trim().to_string())
        .collect();
    if params.iter().any(|p| !is_valid_ident(p)) {
        return None;
    }
    let unique: std::collections::HashSet<&str> = params.iter().map(String::as_str).collect();
    if unique.len() != params.len() {
        return None;
    }
    Some((name, params, rhs))
}

fn split_unit_conversion(rhs: &str) -> Option<(&str, &str)> {
    let mut depth = 0i32;
    for (i, ch) in rhs.char_indices() {
        match ch {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ if depth == 0 => {
                for tok in ["->", r"\rightarrow", r"\to"] {
                    if rhs[i..].starts_with(tok) {
                        let after = &rhs[i + tok.len()..];
                        if tok.starts_with('\\') && after.starts_with(|c: char| c.is_ascii_alphabetic()) {
                            continue;
                        }
                        let left = rhs[..i].trim();
                        let unit = after.trim();
                        if !left.is_empty() && !unit.is_empty() && parse_unit(unit).is_ok() {
                            return Some((left, unit));
                        }
                    }
                }
            }
            _ => {}
        }
    }
    None
}

fn expand_user_functions(
    expr: &Expr,
    funcs: &HashMap<String, (Vec<String>, Expr)>,
    depth: u8,
) -> Expr {
    if funcs.is_empty() || depth > 8 {
        return expr.clone();
    }
    match expr {
        Expr::Neg(a) => Expr::Neg(Box::new(expand_user_functions(a, funcs, depth))),
        Expr::Abs(a) => Expr::Abs(Box::new(expand_user_functions(a, funcs, depth))),
        Expr::Factorial(a) => Expr::Factorial(Box::new(expand_user_functions(a, funcs, depth))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(expand_user_functions(a, funcs, depth)),
            Box::new(expand_user_functions(b, funcs, depth)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(expand_user_functions(a, funcs, depth)),
            Box::new(expand_user_functions(b, funcs, depth)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(expand_user_functions(a, funcs, depth)),
            Box::new(expand_user_functions(b, funcs, depth)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(expand_user_functions(a, funcs, depth)),
            Box::new(expand_user_functions(b, funcs, depth)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(expand_user_functions(a, funcs, depth)),
            Box::new(expand_user_functions(b, funcs, depth)),
        ),
        Expr::Equation(a, b) => Expr::Equation(
            Box::new(expand_user_functions(a, funcs, depth)),
            Box::new(expand_user_functions(b, funcs, depth)),
        ),
        Expr::Call(name, arg) => {
            let expanded_arg = expand_user_functions(arg, funcs, depth);
            if let Some((params, body)) = funcs.get(name)
                && params.len() == 1 {
                    let sub = substitute(body, &params[0], &expanded_arg);
                    return expand_user_functions(&sub, funcs, depth + 1);
                }
            Expr::Call(name.clone(), Box::new(expanded_arg))
        }
        Expr::CallMulti(name, args) => {
            let expanded_args: Vec<Expr> = args
                .iter()
                .map(|a| expand_user_functions(a, funcs, depth))
                .collect();
            if let Some((params, body)) = funcs.get(name)
                && params.len() == expanded_args.len() {
                    let mut sub = body.clone();
                    for (p, a) in params.iter().zip(expanded_args.iter()) {
                        sub = substitute(&sub, p, a);
                    }
                    return expand_user_functions(&sub, funcs, depth + 1);
                }
            Expr::CallMulti(name.clone(), expanded_args)
        }
        _ => expr.clone(),
    }
}

fn collect_called_names(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Call(name, a) => {
            out.insert(name.clone());
            collect_called_names(a, out);
        }
        Expr::CallMulti(name, args) => {
            out.insert(name.clone());
            for a in args {
                collect_called_names(a, out);
            }
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) => collect_called_names(a, out),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b) => {
            collect_called_names(a, out);
            collect_called_names(b, out);
        }
        Expr::Index(base, idx) => {
            collect_called_names(base, out);
            for e in idx {
                collect_called_names(e, out);
            }
        }
        _ => {}
    }
}

enum MatVal {
    Mat(Matrix),
    Scalar(f64),
}

fn eval_matrix_mathlist(list: &MathList, scope: &Scope) -> Option<Result<MatVal, String>> {
    if list.nodes.len() == 1
        && let Node::Matrix { kind, rows } = &list.nodes[0] {
            if *kind == MatrixKind::Cases {
                return None;
            }
            let res = (|| {
                let mut data = Vec::with_capacity(rows.len());
                for row in rows {
                    let mut r = Vec::with_capacity(row.len());
                    for cell in row {
                        let expr = expand_user_functions(&mathlist_to_expr(cell)?, &scope.functions, 0);
                        let mut ast = expr;
                        for (n, s) in &scope.symbolic {
                            ast = substitute(&ast, n, s);
                        }
                        r.push(eval(&ast, &scope.numeric)?);
                    }
                    data.push(r);
                }
                let mat = Matrix::new(data)?;
                if *kind == MatrixKind::Pipe {
                    let d = mat
                        .determinant()
                        .ok_or_else(|| "Determinant için kare matris gerekir".to_string())?;
                    Ok(MatVal::Scalar(d))
                } else {
                    Ok(MatVal::Mat(mat))
                }
            })();
            return Some(res);
        }
    None
}

fn eval_matrix_expr(expr: &Expr, scope: &Scope) -> Result<MatVal, String> {
    match expr {
        Expr::Num(v) => Ok(MatVal::Scalar(*v)),
        Expr::ExactInt(s) => Ok(MatVal::Scalar(
            s.parse::<f64>().map_err(|_| format!("Geçersiz sayı: {s}"))?,
        )),
        Expr::Var(name) => {
            if let Some(m) = scope.matrices.get(name) {
                Ok(MatVal::Mat(m.clone()))
            } else {
                Ok(MatVal::Scalar(eval(expr, &scope.numeric)?))
            }
        }
        Expr::Neg(a) => match eval_matrix_expr(a, scope)? {
            MatVal::Mat(m) => Ok(MatVal::Mat(m.scale(-1.0))),
            MatVal::Scalar(s) => Ok(MatVal::Scalar(-s)),
        },
        Expr::Add(a, b) => match (eval_matrix_expr(a, scope)?, eval_matrix_expr(b, scope)?) {
            (MatVal::Mat(ma), MatVal::Mat(mb)) => Ok(MatVal::Mat(ma.add(&mb)?)),
            (MatVal::Scalar(sa), MatVal::Scalar(sb)) => Ok(MatVal::Scalar(sa + sb)),
            _ => Err("Matris ile skaler toplanamaz".into()),
        },
        Expr::Sub(a, b) => match (eval_matrix_expr(a, scope)?, eval_matrix_expr(b, scope)?) {
            (MatVal::Mat(ma), MatVal::Mat(mb)) => Ok(MatVal::Mat(ma.sub(&mb)?)),
            (MatVal::Scalar(sa), MatVal::Scalar(sb)) => Ok(MatVal::Scalar(sa - sb)),
            _ => Err("Matris ile skaler çıkarılamaz".into()),
        },
        Expr::Mul(a, b) => match (eval_matrix_expr(a, scope)?, eval_matrix_expr(b, scope)?) {
            (MatVal::Mat(ma), MatVal::Mat(mb)) => Ok(MatVal::Mat(ma.mul(&mb)?)),
            (MatVal::Scalar(k), MatVal::Mat(m)) | (MatVal::Mat(m), MatVal::Scalar(k)) => {
                Ok(MatVal::Mat(m.scale(k)))
            }
            (MatVal::Scalar(sa), MatVal::Scalar(sb)) => Ok(MatVal::Scalar(sa * sb)),
        },
        Expr::Div(a, b) => match (eval_matrix_expr(a, scope)?, eval_matrix_expr(b, scope)?) {
            (MatVal::Mat(m), MatVal::Scalar(k)) => {
                if k.abs() < 1e-15 {
                    Err("Sıfıra bölme hatası".into())
                } else {
                    Ok(MatVal::Mat(m.scale(1.0 / k)))
                }
            }
            (MatVal::Scalar(sa), MatVal::Scalar(sb)) => {
                if sb.abs() < 1e-15 {
                    Err("Sıfıra bölme hatası".into())
                } else {
                    Ok(MatVal::Scalar(sa / sb))
                }
            }
            _ => Err("Matrise doğrudan bölme desteklenmiyor; inv(...) kullanın".into()),
        },
        Expr::Pow(a, b) => match (eval_matrix_expr(a, scope)?, eval_matrix_expr(b, scope)?) {
            (MatVal::Mat(m), MatVal::Scalar(k)) => {
                let ki = k.round() as i32;
                if (k - ki as f64).abs() > 1e-9 {
                    return Err("Matris üssü tam sayı olmalıdır".into());
                }
                if ki == -1 {
                    Ok(MatVal::Mat(m.inverse()?))
                } else if ki < -1 {
                    let inv = m.inverse()?;
                    Ok(MatVal::Mat(inv.pow((-ki) as u32)?))
                } else {
                    Ok(MatVal::Mat(m.pow(ki as u32)?))
                }
            }
            (MatVal::Scalar(sa), MatVal::Scalar(sb)) => Ok(MatVal::Scalar(sa.powf(sb))),
            _ => Err("Geçersiz üs işlemi".into()),
        },
        Expr::Call(name, arg) => match (name.as_str(), eval_matrix_expr(arg, scope)?) {
            ("det", MatVal::Mat(m)) => Ok(MatVal::Scalar(
                m.determinant()
                    .ok_or_else(|| "Determinant için kare matris gerekir".to_string())?,
            )),
            ("inv", MatVal::Mat(m)) => Ok(MatVal::Mat(m.inverse()?)),
            ("transpose" | "T", MatVal::Mat(m)) => Ok(MatVal::Mat(m.transpose())),
            ("trace" | "tr", MatVal::Mat(m)) => Ok(MatVal::Scalar(
                m.trace()
                    .ok_or_else(|| "İz için kare matris gerekir".to_string())?,
            )),
            ("rank", MatVal::Mat(m)) => Ok(MatVal::Scalar(m.rref().1 as f64)),
            ("rref", MatVal::Mat(m)) => Ok(MatVal::Mat(m.rref().0)),
            ("eigen", MatVal::Mat(m)) => {
                let eigs = m.eigenvalues()?;
                let col: Vec<Vec<f64>> = eigs.into_iter().map(|c| vec![c.re]).collect();
                Ok(MatVal::Mat(Matrix::new(col)?))
            }
            ("lu_l", MatVal::Mat(m)) => Ok(MatVal::Mat(m.lu()?.0)),
            ("lu_u", MatVal::Mat(m)) => Ok(MatVal::Mat(m.lu()?.1)),
            ("qr_q", MatVal::Mat(m)) => Ok(MatVal::Mat(m.qr()?.0)),
            ("qr_r", MatVal::Mat(m)) => Ok(MatVal::Mat(m.qr()?.1)),
            ("cholesky" | "chol", MatVal::Mat(m)) => Ok(MatVal::Mat(m.cholesky()?)),
            ("svd_s", MatVal::Mat(m)) => {
                let (_, s, _) = m.svd()?;
                let col: Vec<Vec<f64>> = s.into_iter().map(|v| vec![v]).collect();
                Ok(MatVal::Mat(Matrix::new(col)?))
            }
            ("mean", MatVal::Mat(m)) => {
                let flat: Vec<f64> = m.data.iter().flatten().copied().collect();
                Ok(MatVal::Scalar(crate::stats::mean(&flat).ok_or("Boş veri")?))
            }
            ("median", MatVal::Mat(m)) => {
                let flat: Vec<f64> = m.data.iter().flatten().copied().collect();
                Ok(MatVal::Scalar(crate::stats::median(&flat).ok_or("Boş veri")?))
            }
            ("variance" | "var", MatVal::Mat(m)) => {
                let flat: Vec<f64> = m.data.iter().flatten().copied().collect();
                Ok(MatVal::Scalar(crate::stats::variance(&flat, true).ok_or("En az 2 eleman gerekir")?))
            }
            ("std_dev" | "stddev", MatVal::Mat(m)) => {
                let flat: Vec<f64> = m.data.iter().flatten().copied().collect();
                Ok(MatVal::Scalar(crate::stats::std_dev(&flat, true).ok_or("En az 2 eleman gerekir")?))
            }
            (_, MatVal::Scalar(s)) => Ok(MatVal::Scalar(eval(
                &Expr::Call(name.clone(), Box::new(Expr::Num(s))),
                &scope.numeric,
            )?)),
            _ => Err(format!("Bilinmeyen matris fonksiyonu: {name}")),
        },
        Expr::CallMulti(name, args) if name == "solve" && args.len() == 2 => {
            match (eval_matrix_expr(&args[0], scope)?, eval_matrix_expr(&args[1], scope)?) {
                (MatVal::Mat(a), MatVal::Mat(b)) => {
                    if b.cols != 1 {
                        return Err("solve(A, b) için b sütun vektörü olmalıdır".into());
                    }
                    let rhs: Vec<f64> = b.data.iter().map(|r| r[0]).collect();
                    let sol = a.solve_linear_system(&rhs)?;
                    let col: Vec<Vec<f64>> = sol.into_iter().map(|v| vec![v]).collect();
                    Ok(MatVal::Mat(Matrix::new(col)?))
                }
                _ => Err("solve(A, b) için iki matris gerekir".into()),
            }
        }
        Expr::Index(base, indices) => match eval_matrix_expr(base, scope)? {
            MatVal::Mat(m) => {
                let mut idxs = Vec::with_capacity(indices.len());
                for idx in indices {
                    let v = match eval_matrix_expr(idx, scope)? {
                        MatVal::Scalar(s) => s.round() as isize,
                        MatVal::Mat(_) => return Err("İndis skaler olmalıdır".into()),
                    };
                    if v < 1 {
                        return Err("Matris indisi 1 tabanlı olmalıdır".into());
                    }
                    idxs.push((v - 1) as usize);
                }
                match idxs.as_slice() {
                    [r, c] => m
                        .data
                        .get(*r)
                        .and_then(|row| row.get(*c))
                        .copied()
                        .map(MatVal::Scalar)
                        .ok_or_else(|| "Matris indisi sınır dışı".into()),
                    [i] if m.cols == 1 => m
                        .data
                        .get(*i)
                        .map(|row| row[0])
                        .map(MatVal::Scalar)
                        .ok_or_else(|| "Vektör indisi sınır dışı".into()),
                    [i] if m.rows == 1 => m
                        .data[0]
                        .get(*i)
                        .copied()
                        .map(MatVal::Scalar)
                        .ok_or_else(|| "Vektör indisi sınır dışı".into()),
                    _ => Err("Geçersiz matris indisi".into()),
                }
            }
            MatVal::Scalar(_) => Err("Skaler indekslenemez".into()),
        },
        _ => Ok(MatVal::Scalar(eval(expr, &scope.numeric)?)),
    }
}

fn format_matrix_compact(m: &Matrix) -> String {
    let rows: Vec<String> = m
        .data
        .iter()
        .map(|r| {
            let vals: Vec<String> = r.iter().map(|&v| format_f64(v)).collect();
            format!("[{}]", vals.join(", "))
        })
        .collect();
    if rows.len() == 1 {
        rows[0].clone()
    } else {
        format!("[{}]", rows.join(", "))
    }
}

fn should_try_matrix(expr: &Expr, scope: &Scope) -> bool {
    let mut vars = BTreeSet::new();
    crate::cas::collect_vars(expr, &mut vars);
    if vars.iter().any(|v| scope.matrices.contains_key(v)) {
        return true;
    }
    let mut calls = BTreeSet::new();
    collect_called_names(expr, &mut calls);
    calls.iter().any(|c| {
        matches!(
            c.as_str(),
            "det" | "inv" | "transpose" | "T" | "trace" | "tr" | "rank" | "rref" | "eigen"
                | "solve" | "lu_l" | "lu_u" | "qr_q" | "qr_r" | "cholesky" | "chol" | "svd_s"
                | "mean" | "median" | "variance" | "var" | "std_dev" | "stddev"
        )
    })
}

fn should_try_complex(expr: &Expr, scope: &Scope) -> bool {
    let mut vars = BTreeSet::new();
    crate::cas::collect_vars(expr, &mut vars);
    vars.iter().any(|v| {
        scope.complex_vars.contains_key(v)
            || (v == "i"
                && !scope.numeric.contains_key("i")
                && !scope.symbolic.contains_key("i")
                && !scope.quantities.contains_key("i"))
    })
}

impl Scope {
    pub fn clear_binding(&mut self, name: &str) {
        self.numeric.remove(name);
        self.exact.remove(name);
        self.symbolic.remove(name);
        self.quantities.remove(name);
        self.complex_vars.remove(name);
        self.matrices.remove(name);
        self.functions.remove(name);
        self.definitions.remove(name);
        self.failed.remove(name);
    }

    pub fn bind_numeric(&mut self, name: String, value: f64) {
        self.failed.remove(&name);
        self.exact.remove(&name);
        self.symbolic.remove(&name);
        self.quantities.remove(&name);
        self.complex_vars.remove(&name);
        self.matrices.remove(&name);
        self.functions.remove(&name);
        if let Some(r) = Rational::from_f64_exact(value) {
            self.exact.insert(name.clone(), r);
        }
        self.numeric.insert(name, value);
    }

    pub fn parse_expr_with_functions(&self, source: &str, aliases: &[String]) -> Result<Expr, String> {
        let ast = expression_for_evaluation_with_functions(source, aliases, &self.functions)?;
        Ok(expand_user_functions(&ast, &self.functions, 0))
    }

    fn clear_non_symbolic(&mut self, name: &str) {
        self.numeric.remove(name);
        self.exact.remove(name);
        self.symbolic.remove(name);
        self.quantities.remove(name);
        self.complex_vars.remove(name);
        self.matrices.remove(name);
        self.functions.remove(name);
    }

    pub fn evaluate(&mut self, source: &str) -> (String, String, String, String, bool) {
        self.evaluate_row(self.dependencies.len(), source)
    }

    /// Respect worksheet order. A redefinition binds subsequent rows only.
    pub fn evaluate_row(
        &mut self,
        row: usize,
        source: &str,
    ) -> (String, String, String, String, bool) {
        self.approximate = None;
        self.dependencies.insert(row, Vec::new());
        let source = source.trim();
        if source.is_empty() {
            return Default::default();
        }

        // 1. User-defined function: e.g. `f(x) := x^2 + 1` or `g(x, y) = a*x + y`
        if let Some((fn_name, params, rhs)) = split_function_assignment(source) {
            let mut aliases: Vec<String> = self
                .numeric
                .keys()
                .chain(self.symbolic.keys())
                .chain(self.functions.keys())
                .chain(self.failed.iter())
                .cloned()
                .collect();
            aliases.extend(params.iter().cloned());
            let parsed = expression_for_evaluation_with_functions(rhs, &aliases, &self.functions);
            let latex_rhs = source_to_latex(rhs);
            let lhs_raw = format!("{}({})", fn_name, params.join(", "));
            let lhs_ltx = source_to_latex(&lhs_raw);
            let full_ltx = format!("{lhs_ltx} = {latex_rhs}");

            match parsed {
                Ok(mut ast) => {
                    ast = expand_user_functions(&ast, &self.functions, 0);
                    let mut vars = BTreeSet::new();
                    crate::cas::collect_vars(&ast, &mut vars);
                    let mut called = BTreeSet::new();
                    collect_called_names(&ast, &mut called);
                    let mut edges: Vec<usize> = vars
                        .iter()
                        .chain(called.iter())
                        .filter(|name| !params.iter().any(|p| p == *name))
                        .filter_map(|name| self.definitions.get(name).copied())
                        .collect();
                    edges.sort_unstable();
                    edges.dedup();
                    self.dependencies.insert(row, edges);

                    if let Some(bad) = vars
                        .iter()
                        .find(|name| !params.contains(*name) && self.failed.contains(*name))
                    {
                        self.definitions.insert(fn_name.into(), row);
                        self.failed.insert(fn_name.into());
                        self.clear_non_symbolic(fn_name);
                        return (full_ltx, String::new(), String::new(), format!("Hatalı tanım: {bad}"), true);
                    }
                    for var in vars {
                        if params.contains(&var) {
                            continue;
                        }
                        if let Some(expr) = self.symbolic.get(&var) {
                            ast = substitute(&ast, &var, expr);
                        } else if let Some(&v) = self.numeric.get(&var) {
                            ast = substitute(&ast, &var, &Expr::Num(v));
                        }
                    }
                    let simplified = simplify(&ast);
                    let ml = expr_to_mathlist(&simplified);
                    self.clear_non_symbolic(fn_name);
                    self.failed.remove(fn_name);
                    self.definitions.insert(fn_name.into(), row);
                    self.functions.insert(fn_name.into(), (params.clone(), simplified));
                    let body_txt = to_unicode_plain(&ml);
                    let body_ltx = to_latex(&ml);
                    return (
                        full_ltx,
                        format!("{fn_name}({}) = {body_txt}", params.join(", ")),
                        format!("{lhs_ltx} = {body_ltx}"),
                        String::new(),
                        true,
                    );
                }
                Err(e) => {
                    self.definitions.insert(fn_name.into(), row);
                    self.failed.insert(fn_name.into());
                    self.clear_non_symbolic(fn_name);
                    return (full_ltx, String::new(), String::new(), e, true);
                }
            }
        }

        let assignment = split_assignment(source);
        let rhs_full = assignment.map_or(source, |(_, rhs)| rhs);
        let unit_conv = split_unit_conversion(rhs_full);
        let rhs = unit_conv.map_or(rhs_full, |(expr_part, _)| expr_part);
        let mut latex = source_to_latex(rhs);
        let aliases: Vec<String> = self
            .numeric
            .keys()
            .chain(self.symbolic.keys())
            .chain(self.quantities.keys())
            .chain(self.complex_vars.keys())
            .chain(self.matrices.keys())
            .chain(self.functions.keys())
            .chain(self.failed.iter())
            .cloned()
            .collect();

        // 2. Direct matrix literal (e.g. `A = [[1, 2], [3, 4]]` or `\begin{pmatrix}...\end{pmatrix}`)
        let rhs_list = coalesce_known_aliases(&parse_auto(rhs), &aliases);
        if let Some(mat_res) = eval_matrix_mathlist(&rhs_list, self) {
            if let Some((name, _)) = assignment {
                self.definitions.insert(name.into(), row);
                let lhs = source_to_latex(name);
                let full_ltx = format!("{lhs} = {latex}");
                return match mat_res {
                    Ok(MatVal::Mat(m)) => {
                        self.failed.remove(name);
                        self.clear_non_symbolic(name);
                        self.matrices.insert(name.into(), m.clone());
                        (
                            full_ltx,
                            format!("{name} = {}", format_matrix_compact(&m)),
                            format!("{lhs} = {}", m.to_latex()),
                            String::new(),
                            true,
                        )
                    }
                    Ok(MatVal::Scalar(v)) => {
                        self.bind_numeric(name.into(), v);
                        let txt = format_f64(v);
                        (full_ltx, format!("{name} = {txt}"), format!("{lhs} = {txt}"), String::new(), true)
                    }
                    Err(e) => {
                        self.failed.insert(name.into());
                        self.clear_non_symbolic(name);
                        (full_ltx, String::new(), String::new(), e, true)
                    }
                };
            } else {
                return match mat_res {
                    Ok(MatVal::Mat(m)) => (latex, format_matrix_compact(&m), m.to_latex(), String::new(), false),
                    Ok(MatVal::Scalar(v)) => {
                        let txt = format_f64(v);
                        (latex, txt.clone(), txt, String::new(), false)
                    }
                    Err(e) => (latex, String::new(), String::new(), e, false),
                };
            }
        }

        let parsed = expression_for_evaluation_with_functions(rhs, &aliases, &self.functions);
        enum EvalOutcome {
            Scalar(String, String),
            Matrix(Matrix),
            Quantity(Quantity, Option<String>),
            Complex(Complex),
            Symbolic(Expr, String, String),
        }

        let result: Result<EvalOutcome, String> = parsed.and_then(|mut ast| {
            ast = expand_user_functions(&ast, &self.functions, 0);
            let mut vars = BTreeSet::new();
            crate::cas::collect_vars(&ast, &mut vars);
            let mut called = BTreeSet::new();
            collect_called_names(&ast, &mut called);
            let mut edges: Vec<usize> = vars
                .iter()
                .chain(called.iter())
                .filter_map(|name| self.definitions.get(name).copied())
                .collect();
            edges.sort_unstable();
            edges.dedup();
            self.dependencies.insert(row, edges);

            if let Some(bad) = vars.iter().find(|name| self.failed.contains(*name)) {
                return Err(format!("Hatalı tanım: {bad}"));
            }
            for var in &vars {
                if let Some(expr) = self.symbolic.get(var) {
                    ast = substitute(&ast, var, expr);
                }
            }

            // Matrix expression evaluation (`det(A)`, `A * B`, `A^-1`, `solve(A, b)`, `A[1,2]`)
            if should_try_matrix(&ast, self) {
                match eval_matrix_expr(&ast, self) {
                    Ok(MatVal::Mat(m)) => return Ok(EvalOutcome::Matrix(m)),
                    Ok(MatVal::Scalar(v)) if v.is_finite() => {
                        let txt = format_f64(v);
                        return Ok(EvalOutcome::Scalar(txt.clone(), txt));
                    }
                    Ok(MatVal::Scalar(_)) => return Err("Tanımsız sonuç".into()),
                    Err(e) => return Err(e),
                }
            }

            // Physical unit evaluation if target unit specified or references a Quantity variable
            let refs_qty = vars.iter().any(|v| self.quantities.contains_key(v));
            let build_qty_env = || -> HashMap<String, Quantity> {
                let mut qenv = self.quantities.clone();
                for (k, &v) in &self.numeric {
                    qenv.entry(k.clone()).or_insert_with(|| Quantity::dimensionless(v));
                }
                qenv
            };
            if unit_conv.is_some() || refs_qty {
                let qenv = build_qty_env();
                let q = eval_quantity(&ast, &qenv)?;
                if let Some((_, target_u)) = unit_conv {
                    let converted = q.convert_to(target_u)?;
                    let converted_q = Quantity::with_unit(converted, target_u)?;
                    return Ok(EvalOutcome::Quantity(converted_q, Some(target_u.to_string())));
                }
                return Ok(EvalOutcome::Quantity(q, None));
            }

            // Complex evaluation if expression uses `i` or complex variables
            let build_complex_env = || -> HashMap<String, Complex> {
                let mut cenv = self.complex_vars.clone();
                for (k, &v) in &self.numeric {
                    cenv.entry(k.clone()).or_insert_with(|| Complex::from_real(v));
                }
                cenv
            };
            if should_try_complex(&ast, self)
                && let Ok(c) = eval_complex(&ast, &build_complex_env())
                    && c.is_finite() {
                        return Ok(EvalOutcome::Complex(c));
                    }

            // Exact rational evaluation before f64 simplification
            if let Some(r) = eval_exact_rational(&ast, &self.exact) {
                if r.den != 1 {
                    self.approximate = Some(r.to_f64());
                }
                return Ok(EvalOutcome::Scalar(format_rational(&r), format_rational_latex(&r)));
            }

            match eval(&ast, &self.numeric) {
                Ok(v) if v.is_finite() => {
                    let txt = format_f64(v);
                    Ok(EvalOutcome::Scalar(txt.clone(), txt))
                }
                Ok(_) => Err("Tanımsız sonuç".into()),
                Err(error) => {
                    // Try unit expression automatically (e.g. `5 kg * 9.8 m/s^2`)
                    let qenv = build_qty_env();
                    if let Ok(q) = eval_quantity(&ast, &qenv)
                        && (!q.dimension.is_dimensionless() || q.display_unit.is_some()) {
                            return Ok(EvalOutcome::Quantity(q, None));
                        }
                    // Try complex fallback (e.g. `sqrt(-4)`)
                    if let Ok(c) = eval_complex(&ast, &build_complex_env())
                        && c.is_finite() && c.im.abs() > 1e-12 {
                            return Ok(EvalOutcome::Complex(c));
                        }

                    let mut free = BTreeSet::new();
                    crate::cas::collect_vars(&ast, &mut free);
                    if free.iter().all(|v| self.numeric.contains_key(v)) {
                        return Err(error);
                    }
                    for var in free {
                        if let Some(&v) = self.numeric.get(&var) {
                            ast = substitute(&ast, &var, &Expr::Num(v));
                        }
                    }
                    let simplified = simplify(&ast);
                    let ml = expr_to_mathlist(&simplified);
                    Ok(EvalOutcome::Symbolic(
                        simplified,
                        to_unicode_plain(&ml),
                        to_latex(&ml),
                    ))
                }
            }
        });

        if let Some((name, _)) = assignment {
            self.definitions.insert(name.into(), row);
            if result.is_err() {
                self.failed.insert(name.into());
            } else {
                self.failed.remove(name);
            }
            let lhs = source_to_latex(name);
            latex = format!("{lhs} = {latex}");
            match result {
                Ok(EvalOutcome::Scalar(v, l)) => {
                    if let Ok(r) = v.parse::<f64>() {
                        self.bind_numeric(name.into(), r);
                    } else if let Some((num_s, den_s)) = v.split_once('/')
                        && let (Ok(num), Ok(den)) = (num_s.parse::<i128>(), den_s.parse::<i128>())
                            && let Some(r) = Rational::new(num, den) {
                                self.bind_numeric(name.into(), r.to_f64());
                                self.exact.insert(name.into(), r);
                            }
                    (latex, format!("{name} = {v}"), format!("{lhs} = {l}"), String::new(), true)
                }
                Ok(EvalOutcome::Matrix(m)) => {
                    self.clear_non_symbolic(name);
                    self.matrices.insert(name.into(), m.clone());
                    (
                        latex,
                        format!("{name} = {}", format_matrix_compact(&m)),
                        format!("{lhs} = {}", m.to_latex()),
                        String::new(),
                        true,
                    )
                }
                Ok(EvalOutcome::Quantity(q, target)) => {
                    self.clear_non_symbolic(name);
                    self.quantities.insert(name.into(), q.clone());
                    let pretty = if let Some(u) = target {
                        format!("{} {}", format_f64(q.convert_to(&u).unwrap_or(q.si_value)), u)
                    } else {
                        q.format_pretty()
                    };
                    (latex, format!("{name} = {pretty}"), format!("{lhs} = {pretty}"), String::new(), true)
                }
                Ok(EvalOutcome::Complex(c)) => {
                    self.clear_non_symbolic(name);
                    self.complex_vars.insert(name.into(), c);
                    let txt = c.format_latex();
                    (latex, format!("{name} = {txt}"), format!("{lhs} = {txt}"), String::new(), true)
                }
                Ok(EvalOutcome::Symbolic(simplified, plain, ltx)) => {
                    let mut names = BTreeSet::new();
                    crate::cas::collect_vars(&simplified, &mut names);
                    if names.contains(name) {
                        self.failed.insert(name.into());
                        self.clear_non_symbolic(name);
                        return (latex, String::new(), String::new(), format!("Döngüsel tanım: {name}"), true);
                    }
                    self.clear_non_symbolic(name);
                    self.symbolic.insert(name.into(), simplified);
                    (latex, format!("{name} = {plain}"), format!("{lhs} = {ltx}"), String::new(), true)
                }
                Err(e) => {
                    self.clear_non_symbolic(name);
                    (latex, String::new(), String::new(), e, true)
                }
            }
        } else {
            match result {
                Ok(EvalOutcome::Scalar(v, l)) => (latex, v, l, String::new(), false),
                Ok(EvalOutcome::Matrix(m)) => (latex, format_matrix_compact(&m), m.to_latex(), String::new(), false),
                Ok(EvalOutcome::Quantity(q, target)) => {
                    let pretty = if let Some(u) = target {
                        format!("{} {}", format_f64(q.convert_to(&u).unwrap_or(q.si_value)), u)
                    } else {
                        q.format_pretty()
                    };
                    (latex, pretty.clone(), pretty, String::new(), false)
                }
                Ok(EvalOutcome::Complex(c)) => {
                    let txt = c.format_latex();
                    (latex, txt.clone(), txt, String::new(), false)
                }
                Ok(EvalOutcome::Symbolic(_, plain, ltx)) => (latex, plain, ltx, String::new(), false),
                Err(e) => (latex, String::new(), String::new(), e, false),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn dependency_errors_follow_redefinitions() {
        let mut s = Scope::default();
        s.evaluate_row(1, "a=1/0");
        assert!(!s.evaluate_row(3, "b=2*a").3.is_empty());
        assert_eq!(s.dependencies[&3], vec![1]);
        s.evaluate_row(4, "a=3");
        assert_eq!(s.evaluate_row(5, "a+1").1, "4");
        assert_eq!(s.dependencies[&5], vec![4]);
        assert!(!s.evaluate_row(6, "b+1").3.is_empty());
    }

    #[test]
    fn exact_chain_and_redefinition() {
        let mut s = Scope::default();
        s.evaluate("a:=1/3");
        s.evaluate("b=2*a");
        assert_eq!(s.evaluate("b+1/9").1, "7/9");
        assert_eq!(s.evaluate("1/3").1, "1/3");
        s.evaluate("a=5");
        assert_eq!(s.evaluate("a+1").1, "6");
        assert_eq!(s.evaluate("b").1, "2/3");
        assert!(!s.evaluate("a=1/0").3.is_empty());
        assert!(!s.numeric.contains_key("a"));
    }

    #[test]
    fn user_functions_units_complex_and_matrices() {
        let mut s = Scope::default();
        assert_eq!(s.evaluate("a := 2").1, "a = 2");
        assert!(s.evaluate("f(x) := a * x^2 + 1").3.is_empty());
        assert_eq!(s.evaluate("f(3)").1, "19");
        assert_eq!(s.evaluate("diff(f(x), x)").1, "4x");

        assert!(s.evaluate("v := 10 m/s").3.is_empty());
        assert_eq!(s.evaluate("v -> km/h").1, "36 km/h");

        assert_eq!(s.evaluate("z := 3 + 4i").1, "z = 3 + 4i");
        assert_eq!(s.evaluate("z * (1 - i)").1, "7 + i");

        assert!(s.evaluate("A := [[2, -1], [-1, 2]]").3.is_empty());
        assert_eq!(s.evaluate("det(A)").1, "3");
        assert_eq!(s.evaluate("A[1, 1]").1, "2");
        assert_eq!(s.evaluate("trace(A)").1, "4");
    }
}
