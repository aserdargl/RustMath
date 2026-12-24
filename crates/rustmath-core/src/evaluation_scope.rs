use std::collections::{BTreeSet, HashMap};

use crate::ast::{MathList, MatrixKind, Node};
use crate::complex::{Complex, eval_complex};
use crate::linalg::Matrix;
use crate::units::{Quantity, eval_quantity, parse_unit};
use crate::{
    Expr, Rational, coalesce_known_aliases, differentiate, eval, eval_exact_rational,
    expr_to_mathlist, mathlist_to_expr, parse_auto, simplify, substitute, substitute_many, symbolic_integrate,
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

/// `v` with at most `digits` significant digits; `None` keeps the automatic format.
/// A computed `f64` carries about 15 digits, so larger requests stop there.
pub fn format_digits(v: f64, digits: Option<u32>) -> String {
    let Some(digits) = digits else { return format_f64(v) };
    if !v.is_finite() || (v.fract() == 0.0 && v.abs() < 1e15) {
        return format_f64(v);
    }
    let digits = digits.clamp(1, 15);
    let text = format!("{:.*e}", digits as usize - 1, v);
    let (mantissa, exponent) = text.split_once('e').unwrap_or((&text, "0"));
    crate::precision::place_digits(mantissa, exponent.parse().unwrap_or(0), digits)
}

/// Shorten the decimal coefficients of a symbolic answer for display.
fn round_coefficients(expr: &Expr, digits: Option<u32>) -> Expr {
    match (expr, digits) {
        (_, None) => expr.clone(),
        (Expr::Num(v), Some(n)) if v.is_finite() && v.fract() != 0.0 => {
            Expr::Num(format!("{:.*e}", n.clamp(1, 15) as usize - 1, v).parse().unwrap_or(*v))
        }
        _ => expr.map_children(&mut |child| round_coefficients(child, digits)),
    }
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

/// Validate user bindings only. Bound indices in sums and integrals are local.
pub fn check_variable_binding(name: &str) -> Result<(), String> {
    let name = name.trim();
    let token = name.strip_prefix('\\').unwrap_or(name);
    let reason = match token {
        "d" | "∂" | "partial" | "∇" | "nabla" => "türev",
        "e" | "pi" | "π" | "tau" | "τ" => "matematiksel sabit",
        "i" | "j" => "sanal birim",
        "∞" | "inf" | "infty" | "infinity" => "sonsuzluk",
        _ if token.chars().count() == 1 && !is_valid_ident(token) => "matematiksel işaret",
        _ if crate::symbols::is_known_function(token)
            || crate::symbols::lookup_big_op(token).is_some()
            || RESERVED_FUNCTION_NAMES.contains(&token) => "yerleşik fonksiyon veya operatör",
        _ if matches!(crate::symbols::lookup_symbol_node(token),
            Some(Node::Symbol { display, .. }) if !display.chars().all(char::is_alphabetic))
            => "matematiksel işlem",
        _ => return Ok(()),
    };
    Err(format!("'{name}' {reason} için ayrılmıştır. Başka bir değişken adı seçin."))
}

/// Validate external parameter maps before entering the evaluator's local scopes.
pub fn check_bindings<T>(vars: &HashMap<String, T>) -> Result<(), String> {
    vars.keys().try_for_each(|name| check_variable_binding(name))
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

fn definition_body(root: &MathList) -> Option<MathList> {
    let pos = root.nodes.iter().position(|node| matches!(node,
        Node::Symbol {display,..} if matches!(display.as_str(), "=" | "≔" | ":=")))?;
    Some(MathList::from_nodes(root.nodes[pos + 1..].to_vec()))
}

/// Short math labels for result displays only. Keep diagnostics in the evaluator.
pub fn answer_warning(scope: &Scope, source: &str, editor: impl FnOnce() -> Option<MathList>, error: &str) -> Option<&'static str> {
    // Only match known mathematical outcomes. Parser and solver diagnostics stay intact.
    match error {
        "Limit +∞, sonlu bir değer yok" => Some("+∞"),
        "Limit −∞, sonlu bir değer yok" => Some("−∞"),
        "Sıfıra bölme hatası" => {
            let assignment = split_assignment(source);
            let rhs = assignment.map_or(source, |(_, rhs)| rhs);
            let expr = editor().and_then(|tree| {
                let body = assignment.and_then(|_| definition_body(&tree));
                scope.editor_expression(body.as_ref().unwrap_or(&tree)).ok()
            }).or_else(|| {
                let aliases = scope.numeric.keys().cloned().collect::<Vec<_>>();
                scope.parse_expr_with_functions(rhs, &aliases).ok()
            });
            if let Some(Expr::Div(a, b)) = expr
                && eval(&a, &scope.numeric) == Ok(0.0)
                && eval(&b, &scope.numeric) == Ok(0.0)
            {
                return Some("0/0");
            }
            Some("tanımsız")
        }
        "Tanımsız sonuç" | "Gerçel tanım kümesi dışında" | "Tanjant bu açıda tanımsız"
        | "Sıfır payda" | "Sağ ve sol limitler farklı" | "Limit mevcut değil"
        | "Tek taraflı limit mevcut değil" | "İntegral aralığında tanımsız değer" => Some("tanımsız"),
        _ => None,
    }
}

fn display_symbols(text: &str) -> MathList {
    MathList::from_nodes(text.chars().map(Node::char_symbol).collect())
}

fn matrix_nodes(m: &Matrix, digits: Option<u32>) -> MathList {
    MathList::single(Node::Matrix {
        kind: MatrixKind::Bracket,
        rows: m.data.iter().map(|values| values.iter()
            .map(|v| display_symbols(&format_digits(*v, digits))).collect()).collect(),
    })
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
    /// Significant digits of displayed results; `None` is the automatic format. Only the
    /// display is rounded: later rows always continue with the full value.
    pub digits: Option<u32>,
    fraction: Option<Rational>,
    // Closed expressions behind rounded values, kept only while `digits` is set.
    precise: HashMap<String, Expr>,
    // Functions and symbolic names whose stored formula contains a rounded value.
    rounded: std::collections::HashSet<String>,
    precise_functions: HashMap<String, (Vec<String>, Expr)>,
}

const RESERVED_FUNCTION_NAMES: &[&str] = &[
    "sin", "cos", "tan", "cot", "sec", "csc", "arcsin", "arccos", "arctan", "asin", "acos",
    "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "ln", "log", "log10", "log2",
    "exp", "sqrt", "cbrt", "abs", "floor", "ceil", "round", "sign", "min", "max", "integrate",
    "integral", "diff", "derivative", "det", "inv", "transpose", "trace", "rank", "rref",
    "eigen", "solve", "lim", "limit", "array", "matrix", "norm", "piecewise",
    "atan2", "hypot", "pow", "clamp", "heaviside", "step", "unit_step", "sgn", "ramp",
    "rect", "erf", "gamma_ln", "lgamma", "normal_pdf", "normal_cdf", "normal_quantile",
    "chi2_pdf", "student_t_pdf", "t_pdf", "binomial_pmf", "binomial_cdf", "poisson_pmf",
    "poisson_cdf", "re", "Re", "im", "Im", "angle", "conj",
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
    // `f(x) = x + k` inside `sum(f(k), k, 1, 3)` refers to the outer `k`, not to the index.
    let isolated = isolate_bound_index(expr, funcs);
    let expr = isolated.as_ref().unwrap_or(expr);
    let expanded = expr.map_children(&mut |child| expand_user_functions(child, funcs, depth));
    let (name, args) = match &expanded {
        Expr::Call(name, arg) => (name, std::slice::from_ref(arg.as_ref())),
        Expr::CallMulti(name, args) => (name, args.as_slice()),
        _ => return expanded,
    };
    match funcs.get(name) {
        Some((params, body)) if params.len() == args.len() => {
            let bindings: Vec<_> = params.iter().map(String::as_str).zip(args).collect();
            expand_user_functions(&substitute_many(body, &bindings), funcs, depth + 1)
        }
        _ => expanded,
    }
}

/// `12 m/s` or `5 kg*m` stays a unit after `m = 15 kg`. Only the usual names of mass and
/// distance, `m` and `s`, give way, and only next to a unit that no variable explains:
/// `3*m*g` and `2*m` still refer to the variable.
fn names_literal_unit(expr: &Expr, bound: impl Fn(&str) -> bool) -> bool {
    fn walk(expr: &Expr, below: bool, out: &mut Vec<(String, bool)>, number: &mut bool) -> bool {
        match expr {
            Expr::Num(_) if !below && !*number => {
                *number = true;
                true
            }
            Expr::Var(name) => {
                out.push((name.clone(), below));
                true
            }
            Expr::Pow(base, power) => {
                matches!((base.as_ref(), power.as_ref()), (Expr::Var(_), Expr::Num(_)))
                    && walk(base, below, out, number)
            }
            Expr::Mul(a, b) => walk(a, below, out, number) && walk(b, below, out, number),
            Expr::Div(a, b) => walk(a, below, out, number) && walk(b, !below, out, number),
            _ => false,
        }
    }
    let (mut names, mut number) = (Vec::new(), false);
    walk(expr, false, &mut names, &mut number)
        && number
        && names.iter().all(|(name, _)| parse_unit(name).is_ok())
        && names.iter().any(|(name, _)| bound(name))
        && names.iter().filter(|(name, _)| bound(name)).all(|(name, _)| name == "m" || name == "s")
        && names.iter().any(|(name, below)| !bound(name) && (*below || name.chars().count() > 1))
}

fn isolate_bound_index(
    expr: &Expr,
    funcs: &HashMap<String, (Vec<String>, Expr)>,
) -> Option<Expr> {
    let (Expr::Sum { var, body, .. } | Expr::Prod { var, body, .. } | Expr::Integral { var, body, .. }) = expr
    else {
        return None;
    };
    let mut called = BTreeSet::new();
    collect_called_names(body, &mut called);
    if called.is_empty() {
        return None;
    }
    let mut outer = BTreeSet::new();
    for (params, function) in funcs.values() {
        let mut free = BTreeSet::new();
        crate::cas::collect_vars(function, &mut free);
        outer.extend(free.into_iter().filter(|name| !params.contains(name)));
    }
    if !outer.contains(var) {
        return None;
    }
    let (fresh, renamed) = crate::calculus::rename_bound(var, body, &outer);
    let mut out = expr.clone();
    if let Expr::Sum { var, body, .. } | Expr::Prod { var, body, .. } | Expr::Integral { var, body, .. } = &mut out {
        *var = fresh;
        **body = renamed;
    }
    Some(out)
}

fn collect_called_names(expr: &Expr, out: &mut BTreeSet<String>) {
    if let Expr::Call(name, _) | Expr::CallMulti(name, _) = expr {
        out.insert(name.clone());
    }
    expr.map_children(&mut |child| {
        collect_called_names(child, out);
        Expr::Num(0.0)
    });
}

/// Whether an expression is small enough to evaluate with many digits on every refresh.
fn affordable(expr: &Expr, budget: &mut i64) -> bool {
    if let Expr::Sum { start, end, .. } | Expr::Prod { start, end, .. } = expr {
        let none = HashMap::new();
        match (eval(start, &none), eval(end, &none)) {
            (Ok(a), Ok(b)) if (b - a).abs() <= 200.0 => *budget -= 5 * (b - a).abs() as i64,
            _ => return false,
        }
    }
    *budget -= 1;
    let mut ok = *budget > 0 && !matches!(expr, Expr::Integral { .. });
    expr.map_children(&mut |child| {
        ok = ok && affordable(child, budget);
        Expr::Num(0.0)
    });
    ok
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
                if eigs.iter().any(|z| !z.is_real()) {
                    let list: Vec<String> = eigs.iter().map(ToString::to_string).collect();
                    return Err(format!("Karmaşık özdeğerler: {}", list.join(", ")));
                }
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

fn format_matrix_compact(m: &Matrix, digits: Option<u32>) -> String {
    let rows: Vec<String> = m
        .data
        .iter()
        .map(|r| {
            let vals: Vec<String> = r.iter().map(|&v| format_digits(v, digits)).collect();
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
        self.precise.remove(name);
        self.rounded.remove(name);
        self.precise_functions.remove(name);
        self.symbolic.remove(name);
        self.quantities.remove(name);
        self.complex_vars.remove(name);
        self.matrices.remove(name);
        self.functions.remove(name);
        self.definitions.remove(name);
        self.failed.remove(name);
    }

    pub fn bind_numeric(&mut self, name: String, value: f64) {
        if check_variable_binding(&name).is_err() {
            return;
        }
        self.failed.remove(&name);
        self.exact.remove(&name);
        self.precise.remove(&name);
        self.rounded.remove(&name);
        self.precise_functions.remove(&name);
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

    /// Bind a computed value. It is no exact decimal, but `sqrt(2)^2` still counts as 2.
    fn bind_computed(&mut self, name: &str, value: f64) {
        let whole = value.round();
        if whole != 0.0 && (value - whole).abs() <= 1e-13 * whole.abs() {
            return self.bind_numeric(name.into(), whole);
        }
        self.bind_numeric(name.into(), value);
        if value != 0.0 {
            self.exact.remove(name);
        self.precise.remove(name);
        self.rounded.remove(name);
        self.precise_functions.remove(name);
        }
    }

    /// `list` with every rounded name replaced by its definition and decimal literals kept
    /// exact. `None` when some name is known only as a rounded value.
    fn precise_expression(&self, list: &MathList, params: &[String]) -> Option<Expr> {
        self.digits?;
        let mut list = list.clone();
        crate::precision::preserve_literals(&mut list).ok()?;
        let expr = mathlist_to_expr(&list).ok()?;
        let mut called = BTreeSet::new();
        collect_called_names(&expr, &mut called);
        if called.iter().any(|f| self.functions.contains_key(f) && !self.precise_functions.contains_key(f)) {
            return None;
        }
        let expr = expand_user_functions(&expr, &self.precise_functions, 0);
        let mut vars = BTreeSet::new();
        crate::cas::collect_vars(&expr, &mut vars);
        let mut bindings = Vec::new();
        for var in vars.iter().filter(|var| !params.contains(var)) {
            if let Some(value) = self.precise.get(var) {
                bindings.push((var.as_str(), value));
            } else if self.is_bound(var) && !self.exact.contains_key(var) {
                return None;
            }
        }
        let expr = substitute_many(&expr, &bindings);
        // Chained definitions can grow exponentially, and long sums are slow at every refresh.
        let mut budget = 2000;
        affordable(&expr, &mut budget).then_some(expr)
    }

    /// Whether a formula depends on a value that is only known rounded.
    fn uses_rounded<'a>(&self, mut names: impl Iterator<Item = &'a String>) -> bool {
        names.any(|name| {
            self.rounded.contains(name)
                || (self.numeric.contains_key(name) && !self.exact.contains_key(name))
        })
    }

    /// Text of a computed value with the requested digits, proven where the certified
    /// evaluator reaches and otherwise limited to what `f64` holds.
    fn computed_text(&self, value: f64, precise: Option<&Expr>) -> String {
        let proven = self.digits.zip(precise).and_then(|(digits, expr)| {
            // Both routes must read the formula alike before the digits are trusted.
            let same = eval(expr, &self.numeric).ok()?;
            if (same - value).abs() > 1e-9 * value.abs().max(1e-6) {
                return None;
            }
            let exact = self.exact.iter()
                .map(|(k, r)| (k.clone(), crate::BigRational::from_rational(*r))).collect();
            crate::precision::significant_text(expr, &exact, digits, value)
        });
        proven.unwrap_or_else(|| format_digits(value, self.digits))
    }

    /// Decimal companion of an exact fraction (see `approximate`).
    pub fn approximate_text(&self) -> Option<String> {
        let v = self.approximate?;
        self.digits.zip(self.fraction).and_then(|(digits, r)| {
            let ratio = Expr::Div(Box::new(Expr::ExactInt(r.num.to_string())), Box::new(Expr::ExactInt(r.den.to_string())));
            crate::precision::significant_text(&ratio, &HashMap::new(), digits, v)
        }).or_else(|| Some(format_digits(v, self.digits)))
    }

    /// Resolve worksheet aliases and named functions without flattening editor nodes.
    pub fn editor_expression(&self, root: &MathList) -> Result<Expr, String> {
        let aliases: Vec<_> = self.numeric.keys().chain(self.symbolic.keys())
            .chain(self.functions.keys()).cloned().collect();
        let list = coalesce_known_aliases(root, &aliases);
        Ok(expand_user_functions(&mathlist_to_expr(&list)?, &self.functions, 0))
    }

    pub fn parse_expr_with_functions(&self, source: &str, aliases: &[String]) -> Result<Expr, String> {
        let ast = expression_for_evaluation_with_functions(source, aliases, &self.functions)?;
        Ok(expand_user_functions(&ast, &self.functions, 0))
    }

    fn is_bound(&self, name: &str) -> bool {
        self.numeric.contains_key(name)
            || self.symbolic.contains_key(name)
            || self.quantities.contains_key(name)
            || self.complex_vars.contains_key(name)
            || self.matrices.contains_key(name)
            || self.failed.contains(name)
    }

    /// Take over a value computed by the worksheet engine.
    pub(crate) fn bind_value(&mut self, name: &str, value: &crate::worksheet::WorksheetValue) {
        use crate::worksheet::WorksheetValue;
        self.forget(name);
        match value {
            WorksheetValue::Quantity(q) if q.dimension.is_dimensionless() => {
                self.bind_numeric(name.into(), q.si_value);
            }
            WorksheetValue::Quantity(q) => {
                self.quantities.insert(name.into(), q.clone());
            }
            WorksheetValue::Complex(z) => {
                self.complex_vars.insert(name.into(), *z);
            }
            WorksheetValue::Matrix(m) => {
                self.matrices.insert(name.into(), m.clone());
            }
            _ => {}
        }
    }

    /// The value of a name in the worksheet engine's terms.
    pub(crate) fn value_of(&self, name: &str) -> Option<crate::worksheet::WorksheetValue> {
        use crate::worksheet::WorksheetValue;
        if let Some(q) = self.quantities.get(name) {
            return Some(WorksheetValue::Quantity(q.clone()));
        }
        if let Some(&v) = self.numeric.get(name) {
            return Some(WorksheetValue::Quantity(Quantity::dimensionless(v)));
        }
        if let Some(&z) = self.complex_vars.get(name) {
            return Some(WorksheetValue::Complex(z));
        }
        if let Some(m) = self.matrices.get(name) {
            return Some(WorksheetValue::Matrix(m.clone()));
        }
        self.symbolic.get(name).map(|expr| WorksheetValue::Symbolic {
            text: to_unicode_plain(&expr_to_mathlist(expr)),
        })
    }

    pub(crate) fn forget(&mut self, name: &str) {
        self.clear_non_symbolic(name);
        self.failed.remove(name);
        self.definitions.remove(name);
    }

    fn clear_non_symbolic(&mut self, name: &str) {
        self.numeric.remove(name);
        self.exact.remove(name);
        self.precise.remove(name);
        self.rounded.remove(name);
        self.precise_functions.remove(name);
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
        self.evaluate_inner(row, source, None, None)
    }

    /// Compute the right hand side as editor nodes, without a TeX export pass.
    pub fn evaluate_native(&mut self, row: usize, source: &str) -> (String, MathList, String, bool) {
        self.evaluate_editor(row, source, None)
    }

    /// Prefer the live editor tree. Source is retained for worksheet directives
    /// (definition names, unit conversions and named calculus calls).
    /// Replace calls of the functions defined so far by their bodies.
    pub fn expand_functions(&self, expr: &Expr) -> Expr {
        expand_user_functions(expr, &self.functions, 0)
    }

    pub fn evaluate_editor(&mut self, row: usize, source: &str, editor: Option<&MathList>)
        -> (String, MathList, String, bool)
    {
        let mut nodes = MathList::new();
        let (_, value, _, error, assignment) = self.evaluate_inner(row, source, editor, Some(&mut nodes));
        if !error.is_empty() {
            nodes = MathList::new();
        } else if nodes.is_empty() {
            let rhs = value.split_once(" = ").map_or(value.as_str(), |(_, rhs)| rhs);
            nodes = display_symbols(rhs);
        }
        (value, nodes, error, assignment)
    }

    fn evaluate_inner(&mut self, row: usize, source: &str, editor: Option<&MathList>, mut native: Option<&mut MathList>)
        -> (String, String, String, String, bool)
    {
        let export = native.is_none();
        let digits = self.digits;
        let source_to_latex = |s: &str| if export { source_to_latex(s) } else { String::new() };
        let mut notation = |list: &MathList| {
            if let Some(out) = native.as_deref_mut() {
                out.clone_from(list);
                String::new()
            } else {
                to_latex(list)
            }
        };
        self.approximate = None;
        self.fraction = None;
        self.dependencies.insert(row, Vec::new());
        let source = source.trim();
        if source.is_empty() {
            return Default::default();
        }

        // 1. User-defined function: e.g. `f(x) := x^2 + 1` or `g(x, y) = a*x + y`
        if let Some((fn_name, params, rhs)) = split_function_assignment(source) {
            for name in std::iter::once(fn_name).chain(params.iter().map(String::as_str)) {
                if let Err(error) = check_variable_binding(name) {
                    return (source_to_latex(source), String::new(), String::new(), error, true);
                }
            }
            let mut aliases: Vec<String> = self
                .numeric
                .keys()
                .chain(self.symbolic.keys())
                .chain(self.functions.keys())
                .chain(self.failed.iter())
                .cloned()
                .collect();
            aliases.extend(params.iter().cloned());
            let body_list = coalesce_known_aliases(
                &editor.and_then(definition_body).unwrap_or_else(|| parse_auto(rhs)), &aliases);
            let parsed = if let Some(body) = editor.and_then(definition_body) {
                mathlist_to_expr(&coalesce_known_aliases(&body, &aliases))
            } else {
                expression_for_evaluation_with_functions(rhs, &aliases, &self.functions)
            };
            let latex_rhs = source_to_latex(rhs);
            let lhs_raw = format!("{}({})", fn_name, params.join(", "));
            let lhs_ltx = source_to_latex(&lhs_raw);
            let full_ltx = format!("{lhs_ltx} = {latex_rhs}");

            match parsed {
                Ok(mut ast) => {
                    // `ast` may already have its calls expanded.
                    let mut source_calls = BTreeSet::new();
                    if let Ok(body) = mathlist_to_expr(&body_list) {
                        collect_called_names(&body, &mut source_calls);
                    }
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
                    let rounded = self.uses_rounded(
                        vars.iter().chain(&source_calls).filter(|name| !params.contains(name)));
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
                    let ml = expr_to_mathlist(&round_coefficients(&simplified, digits));
                    let precise = self.precise_expression(&body_list, &params);
                    self.clear_non_symbolic(fn_name);
                    self.failed.remove(fn_name);
                    self.definitions.insert(fn_name.into(), row);
                    self.functions.insert(fn_name.into(), (params.clone(), simplified));
                    if rounded {
                        self.rounded.insert(fn_name.into());
                    }
                    if let Some(body) = precise {
                        self.precise_functions.insert(fn_name.into(), (params.clone(), body));
                    }
                    let body_txt = to_unicode_plain(&ml);
                    let body_ltx = notation(&ml);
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
        if let Some((name, _)) = assignment
            && let Err(error) = check_variable_binding(name)
        {
            return (source_to_latex(source), String::new(), String::new(), error, true);
        }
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
        let live = editor.filter(|_| unit_conv.is_none()).and_then(|root| {
            if assignment.is_none() { return Some(root.clone()); }
            definition_body(root)
        });
        let rhs_list = coalesce_known_aliases(
            &live.unwrap_or_else(|| {
                if rhs.contains('\\') {
                    parse_auto(&crate::units::spell_units(rhs, &|name| self.is_bound(name), true))
                } else {
                    parse_auto(rhs)
                }
            }),
            &aliases,
        );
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
                            format!("{name} = {}", format_matrix_compact(&m, digits)),
                            format!("{lhs} = {}", if export && digits.is_none() { m.to_latex() } else { notation(&matrix_nodes(&m, digits)) }),
                            String::new(),
                            true,
                        )
                    }
                    Ok(MatVal::Scalar(v)) => {
                        self.bind_computed(name, v);
                        let txt = format_digits(v, digits);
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
                    Ok(MatVal::Mat(m)) => (latex, format_matrix_compact(&m, digits), if export && digits.is_none() { m.to_latex() } else { notation(&matrix_nodes(&m, digits)) }, String::new(), false),
                    Ok(MatVal::Scalar(v)) => {
                        let txt = format_digits(v, digits);
                        (latex, txt.clone(), txt, String::new(), false)
                    }
                    Err(e) => (latex, String::new(), String::new(), e, false),
                };
            }
        }

        let parsed = if matches!(rhs.split_once('(').map(|(name,_)|name.trim()),
            Some("integrate" | "integral" | "diff" | "derivative")) {
            expression_for_evaluation_with_functions(rhs, &aliases, &self.functions)
        } else {
            mathlist_to_expr(&rhs_list)
        };
        enum EvalOutcome {
            Exact(Rational, String),
            Computed(f64, String, Option<Expr>),
            Matrix(Matrix),
            Quantity(Quantity, Option<String>),
            Complex(Complex),
            Symbolic(Expr, String, String),
        }

        let mut rounded = false;
        let result: Result<EvalOutcome, String> = parsed.and_then(|mut ast| {
            let mut names = BTreeSet::new();
            crate::cas::collect_vars(&ast, &mut names);
            collect_called_names(&ast, &mut names);
            if let Ok(written) = mathlist_to_expr(&rhs_list) {
                collect_called_names(&written, &mut names);
            }
            rounded = self.uses_rounded(names.iter());
            ast = expand_user_functions(&ast, &self.functions, 0);
            let mut vars = BTreeSet::new();
            crate::cas::collect_vars(&ast, &mut vars);
            // The typed words tell `m s` from `ms`; a formula edited on screen has only its symbols.
            let quantity = |ast: &Expr, env: &HashMap<String, Quantity>| {
                let typed = if editor.is_none() {
                    crate::units::eval_quantity_typed(rhs, env, |e| expand_user_functions(&e, &self.functions, 0)).ok()
                } else {
                    None
                };
                typed.map_or_else(|| eval_quantity(ast, env), Ok)
            };
            if names_literal_unit(&ast, |name| self.is_bound(name))
                && let Ok(q) = quantity(&ast, &HashMap::new())
            {
                let Some((_, target)) = unit_conv else {
                    return Ok(EvalOutcome::Quantity(q, None));
                };
                let converted = Quantity::with_unit(q.convert_to(target)?, target)?;
                return Ok(EvalOutcome::Quantity(converted, Some(target.to_string())));
            }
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
                        return Ok(EvalOutcome::Computed(v, format_digits(v, digits), None));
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
                let q = quantity(&ast, &qenv)?;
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
            if !rounded && let Some(r) = eval_exact_rational(&ast, &self.exact) {
                if r.den != 1 {
                    self.approximate = Some(r.to_f64());
                    self.fraction = Some(r);
                }
                let display = if export {
                    format_rational_latex(&r)
                } else if r.den == 1 {
                    String::new()
                } else {
                    let mut list = MathList::new();
                    if r.num < 0 { list.push(Node::char_symbol('-')); }
                    list.push(Node::Fraction {
                        num: display_symbols(&r.num.unsigned_abs().to_string()),
                        den: display_symbols(&r.den.to_string()),
                        kind: crate::ast::FractionKind::Standard,
                    });
                    notation(&list)
                };
                return Ok(EvalOutcome::Exact(r, display));
            }

            match crate::precision::eval_accurate(&ast, &self.numeric) {
                Ok(v) if v.is_finite() => {
                    let precise = self.precise_expression(&rhs_list, &[]);
                    let txt = self.computed_text(v, precise.as_ref());
                    Ok(EvalOutcome::Computed(v, txt, precise))
                }
                Ok(_) => Err("Tanımsız sonuç".into()),
                Err(error) => {
                    // Try unit expression automatically (e.g. `5 kg * 9.8 m/s^2`)
                    let qenv = build_qty_env();
                    // An angle such as `sin(30 deg)` ends dimensionless; `eval` failed on it only
                    // because `deg` is no variable. Other failures keep their own message.
                    let names_unit = error.starts_with("Tanımsız değişken");
                    if let Ok(q) = quantity(&ast, &qenv)
                        && q.si_value.is_finite()
                        && (names_unit || !q.dimension.is_dimensionless() || q.display_unit.is_some()) {
                            return Ok(EvalOutcome::Quantity(q, None));
                        }
                    if let Err(reason) = quantity(&ast, &qenv)
                        && reason.contains("ıcaklık nokta")
                        && ["degC", "degF", "°"].iter().any(|unit| rhs.contains(unit)) {
                            return Err(reason);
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
                    let ml = expr_to_mathlist(&round_coefficients(&simplified, digits));
                    Ok(EvalOutcome::Symbolic(
                        simplified,
                        to_unicode_plain(&ml),
                        notation(&ml),
                    ))
                }
            }
        });

        // Matrix algebra beyond the scalar expression tree (`A^T`, `\operatorname{jordan}(A)`, …).
        let result = result.or_else(|error| {
            if error.starts_with("Hatalı tanım") {
                return Err(error);
            }
            let defs: HashMap<String, MathList> =
                self.matrices.iter().map(|(k, m)| (k.clone(), matrix_nodes(m, None))).collect();
            let list = crate::matrix_expr::substitute_symbols(&rhs_list, &defs);
            if !crate::matrix_expr::contains_matrix_anywhere(&list) {
                return Err(error);
            }
            use crate::matrix_expr::MatValue;
            let value = crate::matrix_expr::evaluate_matrix_expr(&list, &self.numeric)?;
            let number = |e: &Expr| eval(e, &HashMap::new()).ok().filter(|v| v.is_finite());
            match &value {
                MatValue::Scalar(e) if number(e).is_some() => {
                    let v = number(e).unwrap_or_default();
                    return Ok(EvalOutcome::Computed(v, format_digits(v, digits), None));
                }
                MatValue::Matrix(rows) => {
                    let data: Option<Vec<Vec<f64>>> = rows.iter().map(|r| r.iter().map(number).collect()).collect();
                    if let Some(data) = data {
                        return Ok(EvalOutcome::Matrix(Matrix::new(data)?));
                    }
                }
                _ => {}
            }
            if assignment.is_some() {
                return Err("Yalnızca sayısal matrisler ve sayılar adlandırılabilir".into());
            }
            let latex = value.to_latex();
            let shown = parse_auto(&latex);
            let text = if export { latex } else { notation(&shown) };
            Ok(EvalOutcome::Symbolic(Expr::Num(0.0), to_unicode_plain(&shown), text))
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
                Ok(EvalOutcome::Computed(v, text, precise)) => {
                    self.bind_computed(name, v);
                    // The definition must not refer to the name it is stored under.
                    if let Some(expr) = precise.filter(|_| !self.exact.contains_key(name)) {
                        self.precise.insert(name.into(), expr);
                    }
                    (latex, format!("{name} = {text}"), format!("{lhs} = {text}"), String::new(), true)
                }
                Ok(EvalOutcome::Exact(r, l)) => {
                    self.bind_numeric(name.into(), r.to_f64());
                    self.exact.insert(name.into(), r);
                    let v = format_rational(&r);
                    (latex, format!("{name} = {v}"), format!("{lhs} = {l}"), String::new(), true)
                }
                Ok(EvalOutcome::Matrix(m)) => {
                    self.clear_non_symbolic(name);
                    self.matrices.insert(name.into(), m.clone());
                    (
                        latex,
                        format!("{name} = {}", format_matrix_compact(&m, digits)),
                        format!("{lhs} = {}", if export && digits.is_none() { m.to_latex() } else { notation(&matrix_nodes(&m, digits)) }),
                        String::new(),
                        true,
                    )
                }
                Ok(EvalOutcome::Quantity(q, target)) => {
                    self.clear_non_symbolic(name);
                    self.quantities.insert(name.into(), q.clone());
                    let pretty = if let Some(u) = target {
                        format!("{} {}", format_digits(q.convert_to(&u).unwrap_or(q.si_value), digits), u)
                    } else {
                        q.format_with_digits(digits)
                    };
                    (latex, format!("{name} = {pretty}"), format!("{lhs} = {pretty}"), String::new(), true)
                }
                Ok(EvalOutcome::Complex(c)) => {
                    self.clear_non_symbolic(name);
                    self.complex_vars.insert(name.into(), c);
                    let txt = c.format_with_digits(digits);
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
                    if rounded {
                        self.rounded.insert(name.into());
                    }
                    (latex, format!("{name} = {plain}"), format!("{lhs} = {ltx}"), String::new(), true)
                }
                Err(e) => {
                    self.clear_non_symbolic(name);
                    (latex, String::new(), String::new(), e, true)
                }
            }
        } else {
            match result {
                Ok(EvalOutcome::Computed(_, text, _)) => (latex, text.clone(), text, String::new(), false),
                Ok(EvalOutcome::Exact(r, l)) => (latex, format_rational(&r), l, String::new(), false),
                Ok(EvalOutcome::Matrix(m)) => (latex, format_matrix_compact(&m, digits), if export && digits.is_none() { m.to_latex() } else { notation(&matrix_nodes(&m, digits)) }, String::new(), false),
                Ok(EvalOutcome::Quantity(q, target)) => {
                    let pretty = if let Some(u) = target {
                        format!("{} {}", format_digits(q.convert_to(&u).unwrap_or(q.si_value), digits), u)
                    } else {
                        q.format_with_digits(digits)
                    };
                    (latex, pretty.clone(), pretty, String::new(), false)
                }
                Ok(EvalOutcome::Complex(c)) => {
                    let txt = c.format_with_digits(digits);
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
    fn reserved_bindings_do_not_shadow_math() {
        let mut scope = Scope::default();
        for name in ["e", "pi", "π", "i", "j", "tau", "τ", "inf", "infty", "partial",
                     "nabla", "sum", "prod", "int", "div", "sin", "sqrt", "log", "diff",
                     "det", "norm", "atan2", "conj", "erf", "limit"] {
            let source = format!("{name} = 7");
            assert!(!scope.evaluate(&source).3.is_empty(), "{name}");
            scope.bind_numeric(name.into(), 7.0);
            assert!(!scope.numeric.contains_key(name));
            let mut sheet = crate::worksheet::MathWorksheet::new("Test");
            sheet.add_row("", source, None);
            assert!(sheet.rows[0].defined_name.is_none(), "{name}");
        }
        for source in ["f(pi)=pi+1", "g(i)=i", "pi(x)=x"] {
            assert!(!scope.evaluate(source).3.is_empty(), "{source}");
        }
        for name in ["∑", "∫", "∂", "∞", "√", "∇", "×", r"\pi", r"\sin"] {
            assert!(check_variable_binding(name).is_err(), "{name}");
        }
        for name in ["D", "E", "I", "J", "dx", "speed", "sinus", "θ", "σ", "i0", "pi2"] {
            assert!(check_variable_binding(name).is_ok(), "{name}");
        }
        assert!(scope.evaluate("sin(0)").3.is_empty());
    }

    #[test]
    fn differential_binding_is_reserved() {
        let mut scope = Scope::default();
        for source in ["d=2", "d := 3", "d ≔ 4"] {
            assert!(scope.evaluate(source).3.contains("türev"));
        }
        assert!(!scope.numeric.contains_key("d"));
        for source in ["D=2", "distance=3", "θ=4"] {
            assert!(scope.evaluate(source).3.is_empty());
        }
        assert_eq!(scope.evaluate("θ+1").1, "5");
        let mut sheet = crate::worksheet::MathWorksheet::new("Test");
        sheet.add_row("", "d = 2 m", None);
        assert!(sheet.rows[0].defined_name.is_none());
        assert!(sheet.rows[0].display_result.contains("türev"));
    }

    #[test]
    fn native_editor_results_are_structured_and_isolated() {
        let mut scope = Scope::default();
        let live = parse_auto("a=1/3");
        let (value, nodes, error, assignment) = scope.evaluate_editor(0, "a=0", Some(&live));
        assert!(assignment && error.is_empty());
        assert_eq!(value, "a = 1/3");
        assert!(matches!(nodes.nodes.as_slice(), [Node::Fraction { .. }]));
        let (_, nodes, error, _) = scope.evaluate_native(1, "x^2/2");
        assert!(error.is_empty());
        // Simplification normalizes x²/2 to (1/2) · x².
        assert!(matches!(nodes.nodes.as_slice(), [
            Node::Fraction { .. }, Node::Symbol { display, .. }, Node::Script { sup: Some(_), .. }
        ] if display == "·"), "{nodes:?}");
        let (_, nodes, error, _) = scope.evaluate_native(2, "1/0");
        assert!(!error.is_empty() && nodes.is_empty());
    }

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
