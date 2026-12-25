use std::collections::{BTreeSet, HashMap};

use crate::ast::{
    BigOpKind, DelimiterKind, FractionKind, MathList, Node, SymbolClass,
};
mod calculus_operators;

/// Comparison operator used in piecewise function branch conditions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CmpOp {
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
}

impl CmpOp {
    pub fn latex(&self) -> &'static str {
        match self {
            CmpOp::Lt => "<",
            CmpOp::Le => "\\leq",
            CmpOp::Gt => ">",
            CmpOp::Ge => "\\geq",
            CmpOp::Eq => "=",
            CmpOp::Ne => "\\neq",
        }
    }

    pub fn code_op(&self) -> &'static str {
        match self {
            CmpOp::Lt => "<",
            CmpOp::Le => "<=",
            CmpOp::Gt => ">",
            CmpOp::Ge => ">=",
            CmpOp::Eq => "==",
            CmpOp::Ne => "!=",
        }
    }
}

/// Boolean condition guarding a branch of a piecewise function (supports chained inequalities like `0 <= x < 2`).
#[derive(Debug, Clone, PartialEq)]
pub enum Condition {
    Always,
    Compare(Box<Expr>, CmpOp, Box<Expr>),
    And(Box<Condition>, Box<Condition>),
    Or(Box<Condition>, Box<Condition>),
}

/// Symbolic mathematical expression for evaluation, differentiation, simplification, and solving.
#[derive(Debug, Clone, PartialEq)]
pub enum Expr {
    Num(f64),
    /// Exact integer literal exceeding safe f64 mantissa or compact formatting threshold (e.g. `9007199254740993`).
    ExactInt(String),
    Var(String),
    Neg(Box<Expr>),
    Add(Box<Expr>, Box<Expr>),
    Sub(Box<Expr>, Box<Expr>),
    Mul(Box<Expr>, Box<Expr>),
    Div(Box<Expr>, Box<Expr>),
    Pow(Box<Expr>, Box<Expr>),
    Call(String, Box<Expr>),
    CallMulti(String, Vec<Expr>),
    Index(Box<Expr>, Vec<Expr>),
    Abs(Box<Expr>),
    Factorial(Box<Expr>),
    Piecewise(Vec<(Expr, Condition)>),
    Sum {
        var: String,
        start: Box<Expr>,
        end: Box<Expr>,
        body: Box<Expr>,
    },
    Prod {
        var: String,
        start: Box<Expr>,
        end: Box<Expr>,
        body: Box<Expr>,
    },
    Integral {
        var: String,
        lower: Box<Expr>,
        upper: Box<Expr>,
        body: Box<Expr>,
    },
    Equation(Box<Expr>, Box<Expr>),
    Compare(Box<Expr>, CmpOp, Box<Expr>),
}

/// Result of analyzing an editable `MathList` with the CAS engine.
#[derive(Debug, Clone)]
pub struct CasReport {
    pub expr: Option<Expr>,
    pub variables: Vec<String>,
    pub numeric_value: Option<f64>,
    pub matrix_determinant: Option<f64>,
    pub error: Option<String>,
}

/// Analyze a `MathList` with given variable bindings.
pub fn analyze_mathlist(list: &MathList, vars: &HashMap<String, f64>) -> CasReport {
    if let Err(error) = crate::evaluation_scope::check_bindings(vars) {
        return CasReport {
            expr: None, variables: Vec::new(), numeric_value: None,
            matrix_determinant: None, error: Some(error),
        };
    }
    // Special case: single numeric square matrix -> compute determinant!
    if list.nodes.len() == 1
        && let Node::Matrix { rows, .. } = &list.nodes[0]
            && let Some(det) = eval_matrix_determinant(rows, vars) {
                return CasReport {
                    expr: None,
                    variables: Vec::new(),
                    numeric_value: None,
                    matrix_determinant: Some(det),
                    error: None,
                };
            }

    match mathlist_to_expr(list) {
        Ok(expr) => {
            let mut var_set = BTreeSet::new();
            collect_vars(&expr, &mut var_set);
            // Exclude known constants
            var_set.remove("pi");
            var_set.remove("π");
            var_set.remove("e");
            var_set.remove("γ");
            var_set.remove("euler_gamma");
            let variables: Vec<String> = var_set.into_iter().collect();

            let variables_bound = variables.iter().all(|v| vars.contains_key(v));
            let result = match &expr {
                Expr::Equation(_, rhs) => {
                    // For equations like y = x^2 + 1 or f(x) = ..., evaluate RHS!
                    crate::precision::eval_accurate(rhs, vars)
                }
                _ => crate::precision::eval_accurate(&expr, vars),
            };

            CasReport {
                expr: Some(expr),
                variables,
                numeric_value: result.as_ref().ok().copied(),
                matrix_determinant: None,
                error: result.err().filter(|_| variables_bound),
            }
        }
        Err(err) => CasReport {
            expr: None,
            variables: Vec::new(),
            numeric_value: None,
            matrix_determinant: None,
            error: Some(err),
        },
    }
}

impl Expr {
    /// Rebuild this node with `f` applied to each direct child expression.
    ///
    /// The match is exhaustive on purpose: a new variant must decide here what its children
    /// are, instead of being skipped silently by every rewrite.
    pub(crate) fn map_children(&self, f: &mut dyn FnMut(&Expr) -> Expr) -> Expr {
        fn cond(c: &Condition, f: &mut dyn FnMut(&Expr) -> Expr) -> Condition {
            match c {
                Condition::Always => Condition::Always,
                Condition::Compare(a, op, b) => {
                    Condition::Compare(Box::new(f(a)), *op, Box::new(f(b)))
                }
                Condition::And(a, b) => Condition::And(Box::new(cond(a, f)), Box::new(cond(b, f))),
                Condition::Or(a, b) => Condition::Or(Box::new(cond(a, f)), Box::new(cond(b, f))),
            }
        }
        match self {
            Expr::Num(_) | Expr::ExactInt(_) | Expr::Var(_) => self.clone(),
            Expr::Neg(a) => Expr::Neg(Box::new(f(a))),
            Expr::Abs(a) => Expr::Abs(Box::new(f(a))),
            Expr::Factorial(a) => Expr::Factorial(Box::new(f(a))),
            Expr::Add(a, b) => Expr::Add(Box::new(f(a)), Box::new(f(b))),
            Expr::Sub(a, b) => Expr::Sub(Box::new(f(a)), Box::new(f(b))),
            Expr::Mul(a, b) => Expr::Mul(Box::new(f(a)), Box::new(f(b))),
            Expr::Div(a, b) => Expr::Div(Box::new(f(a)), Box::new(f(b))),
            Expr::Pow(a, b) => Expr::Pow(Box::new(f(a)), Box::new(f(b))),
            Expr::Equation(a, b) => Expr::Equation(Box::new(f(a)), Box::new(f(b))),
            Expr::Compare(a, op, b) => Expr::Compare(Box::new(f(a)), *op, Box::new(f(b))),
            Expr::Call(name, a) => Expr::Call(name.clone(), Box::new(f(a))),
            Expr::CallMulti(name, args) => {
                Expr::CallMulti(name.clone(), args.iter().map(f).collect())
            }
            Expr::Index(base, indices) => {
                let base = Box::new(f(base));
                Expr::Index(base, indices.iter().map(f).collect())
            }
            Expr::Piecewise(branches) => Expr::Piecewise(
                branches
                    .iter()
                    .map(|(value, c)| {
                        let value = f(value);
                        (value, cond(c, f))
                    })
                    .collect(),
            ),
            Expr::Sum { var, start, end, body } => Expr::Sum {
                var: var.clone(),
                start: Box::new(f(start)),
                end: Box::new(f(end)),
                body: Box::new(f(body)),
            },
            Expr::Prod { var, start, end, body } => Expr::Prod {
                var: var.clone(),
                start: Box::new(f(start)),
                end: Box::new(f(end)),
                body: Box::new(f(body)),
            },
            Expr::Integral { var, lower, upper, body } => Expr::Integral {
                var: var.clone(),
                lower: Box::new(f(lower)),
                upper: Box::new(f(upper)),
                body: Box::new(f(body)),
            },
        }
    }
}

pub fn collect_vars(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Num(_) | Expr::ExactInt(_) => {}
        // A unit box is a constant of its own, never an unknown.
        Expr::Var(v) if crate::units::boxed_unit(v).is_some() => {}
        Expr::Var(v) => {
            out.insert(v.clone());
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => collect_vars(a, out),
        Expr::CallMulti(_, args) => {
            for a in args {
                collect_vars(a, out);
            }
        }
        Expr::Index(base, indices) => {
            collect_vars(base, out);
            for idx in indices {
                collect_vars(idx, out);
            }
        }
        Expr::Piecewise(branches) => {
            for (val, cond) in branches {
                collect_vars(val, out);
                collect_cond_vars(cond, out);
            }
        }
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b)
        | Expr::Compare(a, _, b) => {
            collect_vars(a, out);
            collect_vars(b, out);
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        }
        | Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            collect_vars(start, out);
            collect_vars(end, out);
            let mut inner = BTreeSet::new();
            collect_vars(body, &mut inner);
            inner.remove(var);
            out.extend(inner);
        }
        Expr::Integral {
            var,
            lower,
            upper,
            body,
        } => {
            collect_vars(lower, out);
            collect_vars(upper, out);
            let mut inner = BTreeSet::new();
            collect_vars(body, &mut inner);
            inner.remove(var);
            out.extend(inner);
        }
    }
}

fn collect_cond_vars(cond: &Condition, out: &mut BTreeSet<String>) {
    match cond {
        Condition::Always => {}
        Condition::Compare(l, _, r) => {
            collect_vars(l, out);
            collect_vars(r, out);
        }
        Condition::And(a, b) | Condition::Or(a, b) => {
            collect_cond_vars(a, out);
            collect_cond_vars(b, out);
        }
    }
}

// ============================================================================
// MathList -> Expr Converter (supports implicit multiplication, big ops, etc.)
// ============================================================================

#[derive(Debug, Clone)]
enum Token {
    Num(f64),
    ExactInt(String),
    Var(String),
    Func(String, Option<Expr>, Option<Expr>),
    Plus,
    Minus,
    Mul,
    Div,
    Mod,
    FloorDiv,
    Eq,
    Cmp(CmpOp),
    Bang,
    DoubleBang,
    Group(Expr),
    ParenGroup(Vec<Expr>),
    Bracket(Vec<Expr>),
    AbsGroup(Expr),
    BigOp {
        kind: BigOpKind,
        lower: Option<MathList>,
        upper: Option<MathList>,
    },
    /// A unit box; it belongs to the value right before it.
    Unit(String),
}

/// Deepest expression tree the engine accepts. Evaluation, simplification and the other
/// passes recurse over the tree, and a program's main thread has a 1 MB stack on Windows.
const MAX_EXPR_DEPTH: usize = 400;

fn too_deep() -> String {
    format!("İfade çok uzun veya çok iç içe (en fazla {MAX_EXPR_DEPTH} düzey). Parçalara bölün")
}

fn deeper_than(expr: &Expr, limit: usize) -> bool {
    let Some(limit) = limit.checked_sub(1) else { return true };
    let any = |list: &[Expr]| list.iter().any(|e| deeper_than(e, limit));
    match expr {
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => deeper_than(a, limit),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b)
        | Expr::Equation(a, b) | Expr::Compare(a, _, b) => deeper_than(a, limit) || deeper_than(b, limit),
        Expr::CallMulti(_, args) => any(args),
        Expr::Index(a, args) => deeper_than(a, limit) || any(args),
        Expr::Sum { start, end, body, .. } | Expr::Prod { start, end, body, .. } => {
            deeper_than(start, limit) || deeper_than(end, limit) || deeper_than(body, limit)
        }
        Expr::Integral { lower, upper, body, .. } => {
            deeper_than(lower, limit) || deeper_than(upper, limit) || deeper_than(body, limit)
        }
        Expr::Piecewise(branches) => branches.iter().any(|(value, _)| deeper_than(value, limit)),
        _ => false,
    }
}

pub fn mathlist_to_expr(list: &MathList) -> Result<Expr, String> {
    if list.is_empty() {
        return Err("Boş ifade".into());
    }
    let tokens = tokenize_mathlist(list)?;
    if tokens.is_empty() {
        return Err("Değerlendirilebilir terim yok".into());
    }
    let mut p = ExprParser { tokens: &tokens, pos: 0, signs: 0 };
    let expr = p.parse_equation()?;
    if deeper_than(&expr, MAX_EXPR_DEPTH) {
        return Err(too_deep());
    }
    if p.pos < p.tokens.len() {
        return Err("İfadenin tamamı ayrıştırılamadı (beklenmeyen son ek)".into());
    }
    Ok(expr)
}

fn with_power(base: Expr, power: Option<Expr>) -> Expr {
    match power {
        Some(p) => Expr::Pow(Box::new(base), Box::new(p)),
        None => base,
    }
}

fn function_call(
    name: String,
    mut args: Vec<Expr>,
    power: Option<Expr>,
    sub: Option<Expr>,
) -> Result<Expr, String> {
    let call = if let Some(sub_expr) = sub {
        if args.len() != 1 {
            return Err("Desteklenmeyen fonksiyon alt indisi".into());
        }
        let arg = args.remove(0);
        match name.as_str() {
            "log" => Expr::CallMulti("log".into(), vec![arg, sub_expr]),
            "Li" | "polylog" => Expr::CallMulti("polylog".into(), vec![sub_expr, arg]),
            "W" | "lambertw" => Expr::CallMulti("lambertw".into(), vec![sub_expr, arg]),
            "J" | "bessel_j" => Expr::CallMulti("bessel_j".into(), vec![sub_expr, arg]),
            "Y" | "bessel_y" => Expr::CallMulti("bessel_y".into(), vec![sub_expr, arg]),
            "I" | "bessel_i" => Expr::CallMulti("bessel_i".into(), vec![sub_expr, arg]),
            "K" | "bessel_k" => Expr::CallMulti("bessel_k".into(), vec![sub_expr, arg]),
            "polygamma" => Expr::CallMulti("polygamma".into(), vec![sub_expr, arg]),
            "E" if sub_expr == Expr::Num(1.0) => Expr::Call("E1".into(), Box::new(arg)),
            _ => return Err("Desteklenmeyen fonksiyon alt indisi".into()),
        }
    } else if args.len() == 1 && let Some(base) = name.strip_prefix("log_")
        && (base.chars().count() == 1 && base.starts_with(char::is_alphabetic)
            || !base.is_empty() && base.bytes().all(|c| c.is_ascii_digit()))
    {
        // Match plain log_b(x) and log_10(x) to the subscripted LaTeX form.
        let b = if base.starts_with(char::is_alphabetic) {
            Expr::Var(base.into())
        } else if let Ok(n) = base.parse::<u32>() {
            Expr::Num(f64::from(n))
        } else {
            Expr::ExactInt(base.trim_start_matches('0').into())
        };
        Expr::CallMulti("log".into(), vec![args.remove(0), b])
    } else if args.len() == 1 {
        Expr::Call(name, Box::new(args.remove(0)))
    } else {
        Expr::CallMulti(name, args)
    };
    Ok(with_power(call, power))
}

fn function_script(name: &str, power: Option<Expr>, sub: Option<Expr>) -> Token {
    // Only a script on the function name denotes an inverse. A power
    // applied to an already delimited call still denotes a reciprocal.
    if matches!(name, "sin" | "cos" | "tan")
        && (matches!(&power, Some(Expr::Neg(n)) if **n == Expr::Num(1.0))
            || power == Some(Expr::Num(-1.0)))
    {
        Token::Func(format!("arc{name}"), None, sub)
    } else {
        Token::Func(name.into(), power, sub)
    }
}

fn next_is_paren_call(nodes: &[Node], i: usize) -> bool {
    match nodes.get(i + 1) {
        Some(Node::Delimiter { kind: DelimiterKind::Paren, .. }) => true,
        Some(Node::Script { base, sub: None, .. }) => matches!(
            base.nodes.as_slice(),
            [Node::Delimiter { kind: DelimiterKind::Paren, .. }]
        ),
        _ => false,
    }
}

fn greek_symbol_fn_name(latex: &str, display: &str) -> Option<&'static str> {
    match (latex, display) {
        ("\\Gamma", _) | (_, "Γ") => Some("gamma"),
        ("\\Beta", _) | (_, "Β") => Some("beta"),
        ("\\zeta", _) | (_, "ζ") => Some("zeta"),
        ("\\psi", _) | (_, "ψ") => Some("digamma"),
        ("\\phi" | "\\varphi", _) | (_, "φ" | "ϕ") => Some("euler_totient"),
        ("\\Re", _) | (_, "ℜ") => Some("Re"),
        ("\\Im", _) | (_, "ℑ") => Some("Im"),
        ("\\delta", _) | (_, "δ") => Some("delta"),
        _ => None,
    }
}

fn subscripted_special_fn_name(name: &str) -> Option<&'static str> {
    match name {
        "J" | "bessel_j" => Some("bessel_j"),
        "Y" | "bessel_y" => Some("bessel_y"),
        "I" | "bessel_i" => Some("bessel_i"),
        "K" | "bessel_k" => Some("bessel_k"),
        "W" | "lambertw" => Some("lambertw"),
        "Li" | "polylog" => Some("polylog"),
        "E" => Some("E"),
        _ => None,
    }
}

pub(crate) fn ode_derivative_info(
    num: &MathList,
    den: &MathList,
) -> Option<(String, String, usize)> {
    calculus_operators::ode_derivative(num, den)
}

pub(crate) fn canonical_deriv_var(base: &str, order: usize) -> String {
    match order {
        0 => base.to_string(),
        1 => format!("{base}'"),
        2 => format!("{base}''"),
        3 => format!("{base}'''"),
        n => format!("{base}^{{({n})}}"),
    }
}

pub(crate) fn split_deriv_var(name: &str) -> (&str, usize) {
    if let Some(idx) = name.find("^{(")
        && let Some(rest) = name[idx + 3..].strip_suffix(")}")
        && let Ok(n) = rest.parse::<usize>()
        && n >= 1
    {
        return (&name[..idx], n);
    }
    let trimmed = name.trim_end_matches('\'');
    let primes = name.len() - trimmed.len();
    (trimmed, primes)
}

fn is_prime_node(node: &Node) -> bool {
    matches!(
        node,
        Node::Symbol { display, latex, .. }
            if display == "'" || display == "′" || latex == "'" || latex == "\\prime"
    )
}

fn count_prime_nodes(list: &MathList) -> Option<usize> {
    if list.is_empty() {
        return None;
    }
    let mut count = 0usize;
    for n in &list.nodes {
        if is_prime_node(n) {
            count += 1;
        } else {
            return None;
        }
    }
    Some(count)
}

fn parse_parenthesized_deriv_order(sup: &MathList) -> Option<usize> {
    if let [Node::Delimiter { kind: DelimiterKind::Paren, body }] = sup.nodes.as_slice() {
        let plain = crate::export::to_unicode_plain(body);
        let trimmed = plain.trim();
        if !trimmed.is_empty() && trimmed.bytes().all(|b| b.is_ascii_digit()) {
            return trimmed.parse::<usize>().ok().filter(|n| (1..=10).contains(n));
        }
    }
    None
}

fn tokenize_mathlist(list: &MathList) -> Result<Vec<Token>, String> {
    let mut tokens = Vec::new();
    let mut i = 0;
    let merged = list.merge_number_bases();
    let nodes = &merged.nodes;

    while i < nodes.len() {
        match &nodes[i] {
            Node::Symbol { display, latex, class } => {
                if *class == SymbolClass::Number {
                    let mut num_str = String::new();
                    while i < nodes.len() {
                        if let Node::Symbol {
                            display: d,
                            class: SymbolClass::Number,
                            ..
                        } = &nodes[i]
                        {
                            num_str.push_str(d);
                            i += 1;
                        } else {
                            break;
                        }
                    }
                    // Coalesce interactively typed scientific notation (`1`, `e`, `-`, `3` -> `1e-3`)
                    // when `e`/`E` is followed by optional `+`/`-` and one or more digits (not letters).
                    if !num_str.contains(['e', 'E']) && i < nodes.len()
                        && let Node::Symbol {
                            display: e_disp,
                            class: SymbolClass::Ordinary,
                            ..
                        } = &nodes[i]
                            && (e_disp == "e" || e_disp == "E") {
                                let mut j = i + 1;
                                let mut sign = "";
                                if j < nodes.len()
                                    && let Node::Symbol { display: sd, latex: sl, .. } = &nodes[j] {
                                        if sl == "+" || sd == "+" {
                                            sign = "+";
                                            j += 1;
                                        } else if sl == "-" || sd == "-" || sd == "−" {
                                            sign = "-";
                                            j += 1;
                                        }
                                    }
                                let mut exp_digits = String::new();
                                while j < nodes.len() {
                                    if let Node::Symbol {
                                        display: d,
                                        class: SymbolClass::Number,
                                        ..
                                    } = &nodes[j]
                                        && d.bytes().all(|b| b.is_ascii_digit()) {
                                            exp_digits.push_str(d);
                                            j += 1;
                                            continue;
                                        }
                                    break;
                                }
                                // Only absorb if digits follow AND next node isn't `.` (avoid `1e2.3`)
                                let next_is_dot = matches!(
                                    nodes.get(j),
                                    Some(Node::Symbol { display, .. }) if display == "."
                                );
                                if !exp_digits.is_empty() && !next_is_dot {
                                    num_str.push_str(e_disp);
                                    num_str.push_str(sign);
                                    num_str.push_str(&exp_digits);
                                    i = j;
                                }
                            }
                    // Preserve exact integer literals whose digits exceed safe f64 / compact int bounds
                    // (e.g. `9007199254740993` > 2^53) so they never silently round on round-trip.
                    if num_str.len() > 12 && num_str.bytes().all(|b| b.is_ascii_digit()) {
                        tokens.push(Token::ExactInt(num_str));
                        continue;
                    }
                    let val = num_str
                        .parse::<f64>()
                        .map_err(|_| format!("Geçersiz sayı: {}", num_str))?;
                    let mantissa = num_str.split(['e', 'E']).next().unwrap_or_default();
                    if !val.is_finite() || (val == 0.0 && mantissa.contains(['1','2','3','4','5','6','7','8','9'])) {
                        return Err(format!("Sayı desteklenen aralığın dışında: {num_str}"));
                    }
                    if num_str.len() > 15
                        && let Some(exact) = crate::Rational::from_decimal(&num_str)
                        && Some(exact) != crate::Rational::from_f64_exact(val) {
                        tokens.push(Token::Group(crate::poly::rational_to_expr(exact)));
                    } else {
                        tokens.push(Token::Num(val));
                    }
                    continue;
                }
                match latex.as_str() {
                    "+" => tokens.push(Token::Plus),
                    "-" => tokens.push(Token::Minus),
                    "\\cdot" | "\\times" | "*" => tokens.push(Token::Mul),
                    "//" => tokens.push(Token::FloorDiv),
                    "/" => {
                        if matches!(
                            nodes.get(i + 1),
                            Some(Node::Symbol { latex: l2, .. }) if l2 == "/"
                        ) {
                            tokens.push(Token::FloorDiv);
                            i += 2;
                            continue;
                        }
                        tokens.push(Token::Div);
                    }
                    "\\div" => tokens.push(Token::Div),
                    "%" | "\\bmod" => tokens.push(Token::Mod),
                    "\\coloneq" | "\\coloneqq" => tokens.push(Token::Eq),
                    "=" => {
                        if matches!(tokens.last(), Some(Token::Bang)) {
                            tokens.pop();
                            tokens.push(Token::Cmp(CmpOp::Ne));
                        } else if matches!(tokens.last(), Some(Token::Eq)) {
                            tokens.pop();
                            tokens.push(Token::Cmp(CmpOp::Eq));
                        } else if matches!(tokens.last(), Some(Token::Cmp(CmpOp::Lt))) {
                            tokens.pop();
                            tokens.push(Token::Cmp(CmpOp::Le));
                        } else if matches!(tokens.last(), Some(Token::Cmp(CmpOp::Gt))) {
                            tokens.pop();
                            tokens.push(Token::Cmp(CmpOp::Ge));
                        } else {
                            tokens.push(Token::Eq);
                        }
                    }
                    "\\neq" | "\\ne" | "!=" => tokens.push(Token::Cmp(CmpOp::Ne)),
                    "\\leq" | "\\le" | "<=" => tokens.push(Token::Cmp(CmpOp::Le)),
                    "\\geq" | "\\ge" | ">=" => tokens.push(Token::Cmp(CmpOp::Ge)),
                    "<" => tokens.push(Token::Cmp(CmpOp::Lt)),
                    ">" => tokens.push(Token::Cmp(CmpOp::Gt)),
                    "==" => tokens.push(Token::Cmp(CmpOp::Eq)),
                    "!!" => tokens.push(Token::DoubleBang),
                    "!" => {
                        if matches!(tokens.last(), Some(Token::Bang)) {
                            tokens.pop();
                            tokens.push(Token::DoubleBang);
                        } else {
                            tokens.push(Token::Bang);
                        }
                    }
                    "\\pi" => tokens.push(Token::Var("pi".into())),
                    "\\infty" => tokens.push(Token::Num(f64::INFINITY)),
                    "\\," | " " => {}
                    _ => {
                        if display == "!!" {
                            tokens.push(Token::DoubleBang);
                        } else if display == "!" {
                            if matches!(tokens.last(), Some(Token::Bang)) {
                                tokens.pop();
                                tokens.push(Token::DoubleBang);
                            } else {
                                tokens.push(Token::Bang);
                            }
                        } else if display == "%" {
                            tokens.push(Token::Mod);
                        } else if let Some(fn_name) = greek_symbol_fn_name(latex, display)
                            && next_is_paren_call(nodes, i)
                        {
                            tokens.push(Token::Func(fn_name.into(), None, None));
                        } else if display == "=" {
                            if matches!(tokens.last(), Some(Token::Bang)) {
                                tokens.pop();
                                tokens.push(Token::Cmp(CmpOp::Ne));
                            } else if matches!(tokens.last(), Some(Token::Eq)) {
                                tokens.pop();
                                tokens.push(Token::Cmp(CmpOp::Eq));
                            } else {
                                tokens.push(Token::Eq);
                            }
                        } else if display == "≠" {
                            tokens.push(Token::Cmp(CmpOp::Ne));
                        } else if display == "≤" {
                            tokens.push(Token::Cmp(CmpOp::Le));
                        } else if display == "≥" {
                            tokens.push(Token::Cmp(CmpOp::Ge));
                        } else if display == "<" {
                            tokens.push(Token::Cmp(CmpOp::Lt));
                        } else if display == ">" {
                            tokens.push(Token::Cmp(CmpOp::Gt));
                        } else if display == "+" {
                            tokens.push(Token::Plus);
                        } else if display == "−" || display == "-" {
                            tokens.push(Token::Minus);
                        } else if display == "·" || display == "×" {
                            tokens.push(Token::Mul);
                        } else if display == "÷" {
                            tokens.push(Token::Div);
                        } else if display == "'" || display == "′" || latex == "\\prime" {
                            if let Some(Token::Var(prev)) = tokens.last_mut() {
                                let (base, ord) = split_deriv_var(prev);
                                *prev = canonical_deriv_var(base, ord + 1);
                            } else if let Some(Token::Func(name, None, None)) = tokens.last_mut()
                                && let Some(prime) = match name.as_str() {
                                    "airy_ai" | "Ai" => Some("airy_ai_prime"),
                                    "airy_bi" | "Bi" => Some("airy_bi_prime"),
                                    _ => None,
                                }
                            {
                                *name = prime.into();
                            } else {
                                return Err("Türev işareti (') bir değişkenden sonra gelmelidir".into());
                            }
                        } else if *class == SymbolClass::Ordinary {
                            if display == "C" {
                                // Coalesce ODE integration constants like `C1`, `C2`, ... in LaTeX
                                let mut j = i + 1;
                                let mut digits = String::new();
                                while j < nodes.len() {
                                    if let Node::Symbol {
                                        display: d,
                                        class: SymbolClass::Number,
                                        ..
                                    } = &nodes[j]
                                        && !d.is_empty()
                                        && d.bytes().all(|b| b.is_ascii_digit())
                                    {
                                        digits.push_str(d);
                                        j += 1;
                                    } else {
                                        break;
                                    }
                                }
                                let next_is_dot = matches!(
                                    nodes.get(j),
                                    Some(Node::Symbol { display: d, .. }) if d == "."
                                );
                                if !digits.is_empty() && !next_is_dot {
                                    tokens.push(Token::Var(format!("C{digits}")));
                                    i = j;
                                    continue;
                                }
                            }
                            // Bare function names typed without a backslash inside LaTeX input,
                            // e.g. `sin(\frac{1}{2})` or `floor(x)`: letters that spell a known
                            // function and are directly followed by a parenthesis.
                            let mut j = i;
                            let mut word = String::new();
                            while let Some(Node::Symbol {
                                display: d,
                                class: SymbolClass::Ordinary,
                                ..
                            }) = nodes.get(j)
                                && d.len() == 1
                                && d.bytes().all(|b| b.is_ascii_alphabetic())
                            {
                                word.push_str(d);
                                j += 1;
                            }
                            let followed_by_paren = matches!(
                                nodes.get(j),
                                Some(Node::Delimiter { kind: DelimiterKind::Paren, .. })
                            );
                            if word.len() >= 2
                                && followed_by_paren
                                && (crate::symbols::is_known_function(&word)
                                    || crate::parser::is_callable_latex_command(&word)
                                    || matches!(word.as_str(), "floor" | "ceil" | "round" | "trunc" | "frac" | "cbrt" | "log2" | "log10" | "factorint" | "factor"))
                            {
                                tokens.push(Token::Func(word, None, None));
                                i = j;
                                continue;
                            }
                            if is_valid_var_symbol(display) {
                                tokens.push(Token::Var(display.clone()));
                            } else {
                                return Err(format!("Geçersiz veya desteklenmeyen sembol: '{}'", display));
                            }
                        } else if *class == SymbolClass::Binary || *class == SymbolClass::Relation {
                            return Err(format!("Desteklenmeyen operatör: '{}'", display.trim()));
                        } else if display == "," {
                            // A comma closing pasted display math is only punctuation.
                            if i + 1 < nodes.len() {
                                return Err("Beklenmeyen virgül. Ondalık ayırıcı olarak nokta kullanın (örn. 3.5)".into());
                            }
                        } else if matches!(class, SymbolClass::Punct | SymbolClass::Open | SymbolClass::Close) {
                            return Err(format!("Beklenmeyen sembol: '{}'", display.trim()));
                        }
                    }
                }
            }
            Node::Function { name } => {
                // `\gamma` without an argument is the Euler–Mascheroni constant γ;
                // `\gamma(x)` / `\Gamma(x)` stay the gamma function.
                let has_argument = matches!(nodes.get(i + 1), Some(Node::Delimiter { .. }));
                if name == "gamma" && !has_argument {
                    tokens.push(Token::Var("γ".into()));
                } else {
                    tokens.push(Token::Func(name.clone(), None, None));
                }
            }
            Node::Fraction { num, den, kind } => {
                let next_is_paren = matches!(
                    nodes.get(i + 1),
                    Some(Node::Delimiter { kind: DelimiterKind::Paren, .. })
                );
                if *kind != FractionKind::Binomial
                    && let Some((var, order)) = calculus_operators::derivative(num, den, next_is_paren)?
                {
                    let Some(Node::Delimiter { kind: DelimiterKind::Paren, body }) = nodes.get(i + 1) else {
                        return Err("Türev için parantez içinde ifade gerekli".into());
                    };
                    let mut expr = mathlist_to_expr(body)?;
                    for _ in 0..order {
                        expr = differentiate(&expr, &var)?;
                    }
                    tokens.push(Token::Group(expr));
                    i += 2;
                    continue;
                }
                if *kind != FractionKind::Binomial
                    && let Some((func, _var, order)) = calculus_operators::ode_derivative(num, den)
                {
                    tokens.push(Token::Var(canonical_deriv_var(&func, order)));
                    i += 1;
                    continue;
                }
                let n = mathlist_to_expr(num)?;
                let d = mathlist_to_expr(den)?;
                if *kind == FractionKind::Binomial {
                    tokens.push(Token::Group(Expr::CallMulti("binomial".into(), vec![n, d])));
                } else {
                    tokens.push(Token::Group(Expr::Div(Box::new(n), Box::new(d))));
                }
            }
            Node::Radical { radicand, index } => {
                let r = mathlist_to_expr(radicand)?;
                if let Some(idx) = index {
                    let n = mathlist_to_expr(idx)?;
                    tokens.push(Token::Group(Expr::Pow(
                        Box::new(r),
                        Box::new(Expr::Div(Box::new(Expr::Num(1.0)), Box::new(n))),
                    )));
                } else {
                    tokens.push(Token::Group(Expr::Call("sqrt".into(), Box::new(r))));
                }
            }
            Node::Script { base, .. }
                if matches!(base.nodes.last(), Some(Node::Styled { style: crate::ast::StyleKind::Unit, .. })) =>
            {
                return Err("Birimin kuvvetini kutunun içine yazın: 300 [mm^2]".into());
            }
            Node::Script { base, sup, sub } => {
                // Handle e.g. `x_1`, `x^2`, `\sin^2`, `\log_{b}(x)`, `\operatorname{Li}_{s}(x)`
                if base.nodes.len() == 1
                    && let Node::Function { name } = &base.nodes[0] {
                        let sub_expr = if let Some(s) = sub {
                            if name == "log" || subscripted_special_fn_name(name).is_some() {
                                Some(mathlist_to_expr(s)?)
                            } else {
                                return Err("Desteklenmeyen fonksiyon alt indisi".into());
                            }
                        } else {
                            None
                        };
                        tokens.push(function_script(
                            name,
                            sup.as_ref().map(mathlist_to_expr).transpose()?,
                            sub_expr,
                        ));
                        i += 1;
                        continue;
                    }
                // Handle Greek-letter function with superscript like `\Gamma^2(x)` or `\zeta^2(2)`
                if base.nodes.len() == 1
                    && sub.is_none()
                    && next_is_paren_call(nodes, i)
                    && let Node::Symbol { latex, display, .. } = &base.nodes[0]
                    && let Some(fn_name) = greek_symbol_fn_name(latex, display)
                {
                    // `\psi^{(n)}(x)` is the n-th derivative, not a power.
                    if fn_name == "digamma"
                        && let Some(order) = sup.as_ref().and_then(parse_parenthesized_deriv_order)
                    {
                        tokens.push(Token::Func("polygamma".into(), None, Some(Expr::Num(order as f64))));
                        i += 1;
                        continue;
                    }
                    tokens.push(Token::Func(
                        fn_name.into(),
                        sup.as_ref().map(mathlist_to_expr).transpose()?,
                        None,
                    ));
                    i += 1;
                    continue;
                }
                // Handle subscripted special functions like `J_0(x)`, `Y_n(x)`, `I_n(x)`, `K_n(x)`, `W_{-1}(x)`, `E_1(x)`
                if base.nodes.len() == 1
                    && let Some(lo) = sub
                    && next_is_paren_call(nodes, i)
                    && let Node::Symbol { display, class: SymbolClass::Ordinary, .. } = &base.nodes[0]
                    && let Some(fn_name) = subscripted_special_fn_name(display)
                {
                    let sub_expr = mathlist_to_expr(lo)?;
                    if fn_name != "E" || sub_expr == Expr::Num(1.0) {
                        tokens.push(Token::Func(
                            fn_name.into(),
                            sup.as_ref().map(mathlist_to_expr).transpose()?,
                            Some(sub_expr),
                        ));
                        i += 1;
                        continue;
                    }
                }
                // A script on the argument delimiters applies to the completed call.
                if let [Node::Delimiter { kind: DelimiterKind::Paren, body }] = base.nodes.as_slice()
                    && matches!(tokens.last(), Some(Token::Func(..)))
                    && sub.is_none()
                {
                    let args = split_mathlist_by_comma_allow_empty(body)?;
                    if let Some(Token::Func(name, power, fsub)) = tokens.pop() {
                        let call = function_call(name, args, power, fsub)?;
                        tokens.push(Token::Group(with_power(call, sup.as_ref().map(mathlist_to_expr).transpose()?)));
                    }
                    i += 1;
                    continue;
                }
                // Handle `y'^2` in LaTeX where `^2` attached to the prime symbol: `Script { base: ['], sup: [2] }`
                if sub.is_none()
                    && let Some(hi) = sup
                    && let Some(p_count) = count_prime_nodes(base)
                    && let Some(Token::Var(prev)) = tokens.pop()
                {
                    let (b, ord) = split_deriv_var(&prev);
                    let dname = canonical_deriv_var(b, ord + p_count);
                    let exp_expr = mathlist_to_expr(hi)?;
                    tokens.push(Token::Group(Expr::Pow(
                        Box::new(Expr::Var(dname)),
                        Box::new(exp_expr),
                    )));
                    i += 1;
                    continue;
                }
                // Handle `y^{(4)}` and `y^{\prime\prime}` higher-order derivative notations
                if base.nodes.len() == 1
                    && sub.is_none()
                    && let Some(hi) = sup
                    && let Node::Symbol {
                        display,
                        class: SymbolClass::Ordinary,
                        ..
                    } = &base.nodes[0]
                    && is_valid_var_symbol(display)
                    && display != "e"
                    && display != "pi"
                    && display != "π"
                {
                    if let Some(n) = parse_parenthesized_deriv_order(hi) {
                        tokens.push(Token::Var(canonical_deriv_var(display, n)));
                        i += 1;
                        continue;
                    }
                    if let Some(p_count) = count_prime_nodes(hi) {
                        tokens.push(Token::Var(canonical_deriv_var(display, p_count)));
                        i += 1;
                        continue;
                    }
                }
                let mut base_expr = if base.is_empty() {
                    return Err("Üs/alt indis tabanı boş".into());
                } else if let (Some(lo), true) = (sub, base.nodes.len() == 1) {
                    if let Node::Symbol {
                        display,
                        class: SymbolClass::Ordinary,
                        ..
                    } = &base.nodes[0]
                    {
                        let sub_text = crate::export::to_unicode_plain(lo);
                        // `j_{0,n}`, the n-th positive zero of J_0, as printed for Bessel series.
                        if display == "j"
                            && let Some((order @ ("0" | "1"), index)) = sub_text.replace(' ', "").split_once(',')
                            && !index.contains(',')
                        {
                            let index = mathlist_to_expr(&crate::parse_auto(index))?;
                            Expr::CallMulti("jzero".into(), vec![Expr::Num(if order == "0" { 0.0 } else { 1.0 }), index])
                        } else {
                            Expr::Var(format!("{}_{}", display, sub_text))
                        }
                    } else {
                        mathlist_to_expr(base)?
                    }
                } else {
                    mathlist_to_expr(base)?
                };
                if let Some(hi) = sup {
                    let exp_expr = mathlist_to_expr(hi)?;
                    base_expr = Expr::Pow(Box::new(base_expr), Box::new(exp_expr));
                }
                tokens.push(Token::Group(base_expr));
            }
            Node::Delimiter { kind, body } => {
                match kind {
                    DelimiterKind::Paren => {
                        let args = split_mathlist_by_comma_allow_empty(body)?;
                        tokens.push(Token::ParenGroup(args));
                    }
                    DelimiterKind::Bracket => {
                        let args = split_mathlist_by_comma(body)?;
                        tokens.push(Token::Bracket(args));
                    }
                    DelimiterKind::Abs | DelimiterKind::Norm => {
                        let inner = mathlist_to_expr(body)?;
                        tokens.push(Token::AbsGroup(inner));
                    }
                    DelimiterKind::Floor => {
                        let inner = mathlist_to_expr(body)?;
                        tokens.push(Token::Group(Expr::Call("floor".into(), Box::new(inner))));
                    }
                    DelimiterKind::Ceil => {
                        let inner = mathlist_to_expr(body)?;
                        tokens.push(Token::Group(Expr::Call("ceil".into(), Box::new(inner))));
                    }
                    _ => {
                        let inner = mathlist_to_expr(body)?;
                        tokens.push(Token::Group(inner));
                    }
                }
            }
            Node::BigOp { kind, lower, upper } => {
                tokens.push(Token::BigOp {
                    kind: *kind,
                    lower: lower.clone(),
                    upper: upper.clone(),
                });
            }
            Node::Accent { kind, body } => {
                if !body.is_empty() {
                    match kind {
                        crate::ast::AccentKind::Dot | crate::ast::AccentKind::Ddot => {
                            let add = if *kind == crate::ast::AccentKind::Dot { 1 } else { 2 };
                            let inner = mathlist_to_expr(body)?;
                            if let Expr::Var(name) = inner {
                                let (b, ord) = split_deriv_var(&name);
                                tokens.push(Token::Var(canonical_deriv_var(b, ord + add)));
                            } else {
                                tokens.push(Token::Group(inner));
                            }
                        }
                        _ => {
                            tokens.push(Token::Group(mathlist_to_expr(body)?));
                        }
                    }
                }
            }
            Node::Styled { style: crate::ast::StyleKind::Unit, body } => {
                let unit = crate::units::unit_text(body);
                if unit.is_empty() {
                    return Err("Birim kutusu boş".into());
                }
                crate::units::parse_unit(&unit)?;
                tokens.push(Token::Unit(unit));
            }
            Node::Styled { style, body } => {
                if !body.is_empty() {
                    if matches!(style, crate::ast::StyleKind::Roman | crate::ast::StyleKind::Text) {
                        let plain = crate::export::to_unicode_plain(body);
                        if !plain.is_empty()
                            && plain.chars().all(|c| c.is_alphanumeric() || c == '_')
                            && is_valid_var_symbol(&plain)
                        {
                            tokens.push(Token::Var(plain));
                            i += 1;
                            continue;
                        }
                    }
                    tokens.push(Token::Group(mathlist_to_expr(body)?));
                }
            }
            Node::Matrix { kind, rows } => {
                if *kind == crate::ast::MatrixKind::Cases {
                    let mut branches = Vec::with_capacity(rows.len());
                    for row in rows {
                        let val_list = row.first().cloned().unwrap_or_default();
                        let trimmed_val = strip_trailing_comma(&val_list);
                        if trimmed_val.is_empty() {
                            return Err("Parçalı fonksiyonda boş değer dalı var".into());
                        }
                        let val_expr = mathlist_to_expr(&trimmed_val)?;
                        let cond = if let Some(cond_list) = row.get(1) {
                            parse_condition_mathlist(cond_list)?
                        } else {
                            Condition::Always
                        };
                        branches.push((val_expr, cond));
                    }
                    if branches.is_empty() {
                        return Err("Boş parçalı fonksiyon".into());
                    }
                    tokens.push(Token::Group(Expr::Piecewise(branches)));
                } else {
                    return Err("Matris ifadesi skaler formül içinde kullanılamaz".into());
                }
            }
            Node::Placeholder => {
                return Err("Doldurulmamış boş kutu (□) var".into());
            }
        }
        i += 1;
    }

    Ok(tokens)
}

struct ExprParser<'a> {
    tokens: &'a [Token],
    pos: usize,
    /// Leading signs seen so far; each one is a recursive call.
    signs: usize,
}

impl<'a> ExprParser<'a> {
    fn peek(&self) -> Option<&'a Token> {
        self.tokens.get(self.pos)
    }

    fn bump(&mut self) -> Option<&'a Token> {
        let t = self.tokens.get(self.pos)?;
        self.pos += 1;
        Some(t)
    }

    fn parse_equation(&mut self) -> Result<Expr, String> {
        let lhs = self.parse_add()?;
        if matches!(self.peek(), Some(Token::Eq)) {
            self.bump();
            let rhs = self.parse_add()?;
            Ok(Expr::Equation(Box::new(lhs), Box::new(rhs)))
        } else if let Some(Token::Cmp(op)) = self.peek().cloned() {
            self.bump();
            let rhs = self.parse_add()?;
            Ok(Expr::Compare(Box::new(lhs), op, Box::new(rhs)))
        } else {
            Ok(lhs)
        }
    }

    fn parse_add(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_mul()?;
        for steps in 0.. {
            if steps > MAX_EXPR_DEPTH {
                return Err(too_deep());
            }
            match self.peek() {
                Some(Token::Plus) => {
                    self.bump();
                    let right = self.parse_mul()?;
                    left = Expr::Add(Box::new(left), Box::new(right));
                }
                Some(Token::Minus) => {
                    self.bump();
                    let right = self.parse_mul()?;
                    left = Expr::Sub(Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn starts_implicit_mul(&self) -> bool {
        matches!(
            self.peek(),
            Some(
                Token::Num(_)
                    | Token::ExactInt(_)
                    | Token::Var(_)
                    | Token::Func(_, _, _)
                    | Token::Group(_)
                    | Token::ParenGroup(_)
                    | Token::AbsGroup(_)
                    | Token::BigOp { .. }
                    | Token::Unit(_)
            )
        )
    }

    fn parse_mul(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_unary()?;
        for steps in 0.. {
            if steps > MAX_EXPR_DEPTH {
                return Err(too_deep());
            }
            match self.peek() {
                Some(Token::Mul) => {
                    self.bump();
                    let right = self.parse_unary()?;
                    left = Expr::Mul(Box::new(left), Box::new(right));
                }
                Some(Token::Div) => {
                    self.bump();
                    let right = self.parse_unary()?;
                    left = Expr::Div(Box::new(left), Box::new(right));
                }
                Some(Token::Mod) => {
                    self.bump();
                    let right = self.parse_unary()?;
                    left = Expr::CallMulti("mod".into(), vec![left, right]);
                }
                Some(Token::FloorDiv) => {
                    self.bump();
                    let right = self.parse_unary()?;
                    left = Expr::CallMulti("div".into(), vec![left, right]);
                }
                Some(Token::Func(name, None, None))
                    if name == "mod"
                        && !matches!(
                            self.tokens.get(self.pos + 1),
                            Some(Token::ParenGroup(args)) if args.len() == 2
                        ) =>
                {
                    self.bump();
                    let right = self.parse_unary()?;
                    left = Expr::CallMulti("mod".into(), vec![left, right]);
                }
                _ if self.starts_implicit_mul() => {
                    // Stop implicit multiplication before differential `d x` inside an integral
                    if self.is_differential_tail() {
                        break;
                    }
                    let right = self.parse_unary()?;
                    left = Expr::Mul(Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn is_differential_tail(&self) -> bool {
        if let (Some(Token::Var(d)), Some(Token::Var(_))) =
            (self.tokens.get(self.pos), self.tokens.get(self.pos + 1))
        {
            return d == "d" && self.pos + 2 == self.tokens.len();
        }
        false
    }

    fn parse_unary(&mut self) -> Result<Expr, String> {
        if matches!(self.peek(), Some(Token::Plus | Token::Minus)) {
            self.signs += 1;
            if self.signs > MAX_EXPR_DEPTH {
                return Err(too_deep());
            }
        }
        match self.peek() {
            Some(Token::Plus) => {
                self.bump();
                self.parse_unary()
            }
            Some(Token::Minus) => {
                self.bump();
                let inner = self.parse_unary()?;
                Ok(Expr::Neg(Box::new(inner)))
            }
            _ => self.parse_postfix(),
        }
    }

    fn parse_postfix(&mut self) -> Result<Expr, String> {
        let mut expr = self.parse_primary()?;
        for steps in 0.. {
            if steps > MAX_EXPR_DEPTH {
                return Err(too_deep());
            }
            match self.peek() {
                Some(Token::Bang) => {
                    self.bump();
                    expr = Expr::Factorial(Box::new(expr));
                }
                Some(Token::DoubleBang) => {
                    self.bump();
                    expr = Expr::Call("double_factorial".into(), Box::new(expr));
                }
                Some(Token::Bracket(indices)) => {
                    let idxs = indices.clone();
                    self.bump();
                    expr = Expr::Index(Box::new(expr), idxs);
                }
                // `F / 300 [mm^2]` divides by the whole measured value.
                Some(Token::Unit(unit)) => {
                    self.bump();
                    expr = Expr::Mul(Box::new(expr), Box::new(crate::units::unit_symbol(unit)));
                }
                Some(Token::ParenGroup(args))
                    if args.len() == 1
                        && matches!(&expr, Expr::Var(name) if split_deriv_var(name).1 >= 1) =>
                {
                    let arg = args[0].clone();
                    let Expr::Var(name) = expr else {
                        unreachable!()
                    };
                    self.bump();
                    expr = Expr::Call(name, Box::new(arg));
                }
                _ => break,
            }
        }
        Ok(expr)
    }

    fn parse_primary(&mut self) -> Result<Expr, String> {
        let tok = self.bump().ok_or_else(|| "Eksik terim".to_string())?;
        match tok {
            Token::Num(v) => Ok(Expr::Num(*v)),
            Token::ExactInt(s) => Ok(Expr::ExactInt(s.clone())),
            Token::Var(v) => Ok(Expr::Var(v.clone())),
            Token::Unit(unit) => Ok(crate::units::unit_symbol(unit)),
            Token::Group(e) => Ok(e.clone()),
            Token::ParenGroup(args) => {
                if args.len() == 1 {
                    Ok(args[0].clone())
                } else {
                    Err("Parantez içinde geçersiz argüman listesi".into())
                }
            }
            Token::Bracket(indices) => {
                if indices.len() == 1 {
                    Ok(indices[0].clone())
                } else {
                    Err("Beklenmeyen çoklu köşeli parantez grubu".into())
                }
            }
            Token::AbsGroup(e) => Ok(Expr::Abs(Box::new(e.clone()))),
            Token::Func(name, power, sub) => {
                let (name, power, sub) = (name.clone(), power.clone(), sub.clone());
                let args = if let Some(Token::ParenGroup(args)) = self.peek() {
                    let args = args.clone();
                    self.bump();
                    args
                } else {
                    vec![self.parse_unary()?]
                };
                function_call(name, args, power, sub)
            }
            Token::BigOp { kind, lower, upper } => match kind {
                BigOpKind::Sum | BigOpKind::Prod => {
                    let (var, start) = parse_index_assignment(lower.as_ref())?;
                    let end = upper
                        .as_ref()
                        .ok_or_else(|| "Üst sınır eksik".to_string())
                        .and_then(mathlist_to_expr)?;
                    let body = self.parse_mul()?;
                    if *kind == BigOpKind::Sum {
                        Ok(Expr::Sum {
                            var,
                            start: Box::new(start),
                            end: Box::new(end),
                            body: Box::new(body),
                        })
                    } else {
                        Ok(Expr::Prod {
                            var,
                            start: Box::new(start),
                            end: Box::new(end),
                            body: Box::new(body),
                        })
                    }
                }
                BigOpKind::Integral => {
                    let bounds = match (lower, upper) {
                        (None, None) => None,
                        (Some(lo), Some(hi)) => Some((mathlist_to_expr(lo)?, mathlist_to_expr(hi)?)),
                        (None, _) => return Err("İntegral alt sınırı eksik".into()),
                        (_, None) => return Err("İntegral üst sınırı eksik".into()),
                    };
                    // The integrand ends at this integral's own differential `d v`. With nested
                    // integrals (`\int \int f \, dy \, dx`) each inner integral claims the
                    // first unclaimed differential, so ours is found by counting.
                    let mut nesting = 0usize;
                    let mut own = None;
                    let mut k = self.pos;
                    while k + 1 < self.tokens.len() {
                        match (&self.tokens[k], &self.tokens[k + 1]) {
                            (Token::BigOp { kind: BigOpKind::Integral, .. }, _) => nesting += 1,
                            (Token::Var(d), Token::Var(_)) if d == "d" => {
                                if nesting == 0 {
                                    own = Some(k);
                                    break;
                                }
                                nesting -= 1;
                                k += 1;
                            }
                            _ => {}
                        }
                        k += 1;
                    }
                    let body = if let Some(end) = own {
                        let mut inner = ExprParser { tokens: &self.tokens[..end], pos: self.pos, signs: self.signs };
                        let body = inner.parse_add()?;
                        if inner.pos != end {
                            return Err("İntegralin içi ayrıştırılamadı".into());
                        }
                        self.pos = end;
                        body
                    } else {
                        self.parse_add()?
                    };
                    // Consume optional trailing `dx`
                    let mut differential = None;
                    if let (Some(Token::Var(d)), Some(Token::Var(v))) =
                        (self.tokens.get(self.pos), self.tokens.get(self.pos + 1))
                        && d == "d" {
                            differential = Some(v.clone());
                            self.pos += 2;
                        }
                    let Some((lo, hi)) = bounds else {
                        let var = differential.ok_or_else(|| "İntegral diferansiyeli eksik".to_string())?;
                        return crate::symbolic_integrate(&body, &var);
                    };
                    let var = differential.unwrap_or_else(|| "x".to_string());
                    Ok(Expr::Integral {
                        var,
                        lower: Box::new(lo),
                        upper: Box::new(hi),
                        body: Box::new(body),
                    })
                }
                BigOpKind::Limit => {
                    if upper.is_some() {
                        return Err("Limitte üst sınır kullanılamaz".into());
                    }
                    if let Some(target) = calculus_operators::vector_target(lower.as_ref()) {
                        let (vars, point) = target?;
                        let body = self.parse_mul()?;
                        return calculus_operators::vector_limit(&body, &vars, &point);
                    }
                    let (var, point) = calculus_operators::target(lower.as_ref())?;
                    let body = self.parse_mul()?;
                    calculus_operators::limit(&body, &var, point)
                }
                BigOpKind::DoubleIntegral | BigOpKind::TripleIntegral => {
                    if upper.is_some() {
                        return Err("Çok katlı integralde bölgeyi alt indiste verin: \\iint_{[0,1]\\times[0,2]} veya \\iint_{0 \\le x \\le 1, 0 \\le y \\le 2}".into());
                    }
                    let count = if *kind == BigOpKind::DoubleIntegral { 2 } else { 3 };
                    // `dA` / `dV`: area/volume element over the body's variables.
                    let element = matches!(
                        (self.tokens.len().checked_sub(2).and_then(|k| self.tokens.get(k)), self.tokens.last()),
                        (Some(Token::Var(d)), Some(Token::Var(a))) if d == "d" && matches!(a.as_str(), "A" | "V" | "S")
                    );
                    let end = self.tokens.len().saturating_sub(if element { 2 } else { count * 2 });
                    if end < self.pos {
                        return Err("Çok katlı integralde ifade veya diferansiyel eksik".into());
                    }
                    let mut body = if end == self.pos {
                        Expr::Num(1.0)
                    } else {
                        let mut inner = ExprParser { tokens: &self.tokens[..end], pos: self.pos, signs: self.signs };
                        let expr = inner.parse_add()?;
                        if inner.pos != end {
                            return Err("Çok katlı integralin içi ayrıştırılamadı".into());
                        }
                        expr
                    };
                    let mut order = Vec::new();
                    if element {
                        let mut vars = BTreeSet::new();
                        collect_vars(&body, &mut vars);
                        for c in ["pi", "π", "e"] {
                            vars.remove(c);
                        }
                        if vars.len() > count {
                            return Err("dA/dV için integrandın değişkenleri belirsiz; dx dy kullanın".into());
                        }
                        order = ["x", "y", "z"].iter().take(count).map(|v| v.to_string()).collect();
                        if !vars.iter().all(|v| order.contains(v)) {
                            order = vars.into_iter().collect();
                            if order.len() != count {
                                return Err("dA/dV için integrandın değişkenleri belirsiz; dx dy kullanın".into());
                            }
                        }
                    }
                    for pair in self.tokens[end..].as_chunks::<2>().0.iter().filter(|_| !element) {
                        match pair {
                            [Token::Var(d), Token::Var(var)] if d == "d" => order.push(var.clone()),
                            _ => return Err("Her integral için bir diferansiyel gerekli (dx dy)".into()),
                        }
                    }
                    self.pos = self.tokens.len();
                    if let Some(region) = lower {
                        // Definite: innermost integral is the first differential.
                        let bounds = calculus_operators::integration_region(region, &order)?;
                        for (var, lo, hi) in bounds {
                            body = Expr::Integral { var, lower: Box::new(lo), upper: Box::new(hi), body: Box::new(body) };
                        }
                        return Ok(body);
                    }
                    for var in &order {
                        body = crate::symbolic_integrate(&body, var)?;
                    }
                    Ok(body)
                }
                BigOpKind::ContourIntegral => {
                    let Some(path) = lower else {
                        return Err("Çizgi integrali için yol gerekli: \\oint_{|z|=1} f(z) \\, dz".into());
                    };
                    // Body up to the trailing differential `d z`.
                    let end = self.tokens.len().saturating_sub(2);
                    let (Some(Token::Var(d)), Some(Token::Var(var))) = (self.tokens.get(end), self.tokens.get(end + 1)) else {
                        return Err("Çizgi integralinde diferansiyel eksik (dz)".into());
                    };
                    if d != "d" || end <= self.pos {
                        return Err("Çizgi integralinde diferansiyel eksik (dz)".into());
                    }
                    let var = var.clone();
                    let mut inner = ExprParser { tokens: &self.tokens[..end], pos: self.pos, signs: self.signs };
                    let body = inner.parse_add()?;
                    if inner.pos != end {
                        return Err("Çizgi integralinin içi ayrıştırılamadı".into());
                    }
                    self.pos = self.tokens.len();
                    calculus_operators::contour_integral(&body, &var, path)
                }
                BigOpKind::BigCup | BigOpKind::BigCap => Err(format!(
                    "{} bir küme üretir; küme ifadesi olarak değerlendirin (CLI: --to sets)",
                    kind.symbol()
                )),
                _ => Err(format!("{} operatörü skaler hesaplamayı desteklemiyor", kind.symbol())),
            },
            _ => Err("Beklenmeyen sembol".into()),
        }
    }
}

fn strip_trailing_comma(list: &MathList) -> MathList {
    let mut nodes = list.nodes.clone();
    while let Some(last) = nodes.last() {
        if matches!(last, Node::Symbol { display, .. } if display == "," || display == " ") {
            nodes.pop();
        } else {
            break;
        }
    }
    MathList::from_nodes(nodes)
}

fn parse_condition_mathlist(list: &MathList) -> Result<Condition, String> {
    let plain = crate::export::to_unicode_plain(list).trim().to_string();
    let lower = plain.to_lowercase();
    if lower.is_empty()
        || lower == "otherwise"
        || lower == "else"
        || lower == "true"
        || lower == "diğer"
        || lower == "diger"
        || lower == "aksi halde"
        || lower == "diğer durumlarda"
    {
        return Ok(Condition::Always);
    }

    // Strip optional leading `if ` / `for ` / `eğer ` / `için ` text nodes
    let mut nodes = list.nodes.clone();
    if let Some(Node::Styled {
        style: crate::ast::StyleKind::Text,
        body,
    }) = nodes.first()
    {
        let t = crate::export::to_unicode_plain(body).trim().to_lowercase();
        if matches!(
            t.as_str(),
            "if" | "for" | "when" | "eğer" | "eger" | "için" | "icin"
        ) {
            nodes.remove(0);
        }
    }

    // Split on logical OR (`\lor`, `∨`) first (lower precedence)
    let or_parts = split_condition_nodes(&nodes, |n| {
        matches!(
            n,
            Node::Symbol { display, latex, .. }
                if display == "∨" || latex == "\\lor" || latex == "\\vee"
        )
    });
    if or_parts.len() > 1 {
        let mut iter = or_parts.into_iter();
        let mut cond = parse_condition_mathlist(&MathList::from_nodes(iter.next().unwrap()))?;
        for part in iter {
            let rhs = parse_condition_mathlist(&MathList::from_nodes(part))?;
            cond = Condition::Or(Box::new(cond), Box::new(rhs));
        }
        return Ok(cond);
    }

    // Split on logical AND (`\land`, `∧`) next (higher precedence)
    let and_parts = split_condition_nodes(&nodes, |n| {
        matches!(
            n,
            Node::Symbol { display, latex, .. }
                if display == "∧" || latex == "\\land" || latex == "\\wedge"
        )
    });
    if and_parts.len() > 1 {
        let mut iter = and_parts.into_iter();
        let mut cond = parse_condition_mathlist(&MathList::from_nodes(iter.next().unwrap()))?;
        for part in iter {
            let rhs = parse_condition_mathlist(&MathList::from_nodes(part))?;
            cond = Condition::And(Box::new(cond), Box::new(rhs));
        }
        return Ok(cond);
    }

    // Split into comparison segments separated by relational symbols (<, ≤, >, ≥, =, ≠)
    let mut segments: Vec<Vec<Node>> = Vec::new();
    let mut ops: Vec<CmpOp> = Vec::new();
    let mut cur: Vec<Node> = Vec::new();

    for node in nodes {
        let maybe_op = match &node {
            Node::Symbol { display, latex, .. } => match (display.as_str(), latex.as_str()) {
                ("<", _) => Some(CmpOp::Lt),
                ("≤", _) | (_, "\\leq") | (_, "\\le") => Some(CmpOp::Le),
                (">", _) => Some(CmpOp::Gt),
                ("≥", _) | (_, "\\geq") | (_, "\\ge") => Some(CmpOp::Ge),
                ("=" | "==", _) => Some(CmpOp::Eq),
                ("≠", _) | (_, "\\neq") | (_, "\\ne") => Some(CmpOp::Ne),
                _ => None,
            },
            _ => None,
        };
        if let Some(op) = maybe_op {
            segments.push(std::mem::take(&mut cur));
            ops.push(op);
        } else {
            cur.push(node);
        }
    }
    segments.push(cur);

    if ops.is_empty() {
        return Ok(Condition::Always);
    }

    let mut exprs = Vec::with_capacity(segments.len());
    for seg in segments {
        let trimmed = strip_trailing_comma(&MathList::from_nodes(seg));
        exprs.push(mathlist_to_expr(&trimmed)?);
    }

    // Support chained inequalities: `a <= x < b` => `(a <= x) AND (x < b)`
    let mut cond = Condition::Compare(
        Box::new(exprs[0].clone()),
        ops[0],
        Box::new(exprs[1].clone()),
    );
    for idx in 1..ops.len() {
        let next = Condition::Compare(
            Box::new(exprs[idx].clone()),
            ops[idx],
            Box::new(exprs[idx + 1].clone()),
        );
        cond = Condition::And(Box::new(cond), Box::new(next));
    }
    Ok(cond)
}

fn split_condition_nodes<F>(nodes: &[Node], is_sep: F) -> Vec<Vec<Node>>
where
    F: Fn(&Node) -> bool,
{
    let mut parts = Vec::new();
    let mut cur = Vec::new();
    for node in nodes {
        if is_sep(node) {
            parts.push(std::mem::take(&mut cur));
        } else {
            cur.push(node.clone());
        }
    }
    parts.push(cur);
    parts
}

pub fn eval_condition(cond: &Condition, vars: &HashMap<String, f64>) -> Result<bool, String> {
    match cond {
        Condition::Always => Ok(true),
        Condition::Compare(l, op, r) => {
            let lv = eval(l, vars)?;
            let rv = eval(r, vars)?;
            Ok(match op {
                CmpOp::Lt => lv < rv,
                CmpOp::Le => lv <= rv + 1e-12,
                CmpOp::Gt => lv > rv,
                CmpOp::Ge => lv + 1e-12 >= rv,
                CmpOp::Eq => (lv - rv).abs() < 1e-10,
                CmpOp::Ne => (lv - rv).abs() >= 1e-10,
            })
        }
        Condition::And(a, b) => Ok(eval_condition(a, vars)? && eval_condition(b, vars)?),
        Condition::Or(a, b) => Ok(eval_condition(a, vars)? || eval_condition(b, vars)?),
    }
}

fn is_valid_var_symbol(display: &str) -> bool {
    let mut chars = display.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    // `30°` and `20 °C` reach the unit engine as ordinary symbols.
    if display == "°" {
        return true;
    }
    if !(first.is_alphabetic() || first == '_') {
        return false;
    }
    chars.all(|c| c.is_alphanumeric() || c == '_')
}

fn split_mathlist_by_comma_allow_empty(list: &MathList) -> Result<Vec<Expr>, String> {
    if list.is_empty() {
        return Ok(Vec::new());
    }
    split_mathlist_by_comma(list)
}

fn split_mathlist_by_comma(list: &MathList) -> Result<Vec<Expr>, String> {
    let mut parts: Vec<Vec<Node>> = Vec::new();
    let mut current: Vec<Node> = Vec::new();
    for node in &list.nodes {
        if matches!(node, Node::Symbol { display, .. } if display == ",") {
            parts.push(std::mem::take(&mut current));
        } else {
            current.push(node.clone());
        }
    }
    if !current.is_empty() || parts.is_empty() {
        parts.push(current);
    }
    parts
        .into_iter()
        .map(|nodes| mathlist_to_expr(&MathList::from_nodes(nodes)))
        .collect()
}

fn parse_index_assignment(lower: Option<&MathList>) -> Result<(String, Expr), String> {
    let list = lower.ok_or_else(|| "Alt sınır eksik (örn. n=1)".to_string())?;
    let expr = mathlist_to_expr(list)?;
    if let Expr::Equation(lhs, rhs) = expr
        && let Expr::Var(v) = *lhs {
            return Ok((v, *rhs));
        }
    Err("Alt sınır `n=1` biçiminde olmalıdır".into())
}

// ============================================================================
// Numeric Evaluator
// ============================================================================

pub fn eval(expr: &Expr, vars: &HashMap<String, f64>) -> Result<f64, String> {
    crate::limits::tick();
    let value = eval_inner(expr, vars)?;
    if value.is_finite() {
        Ok(value)
    } else {
        Err(if value.is_nan() { "Gerçel tanım kümesi dışında" } else { "Sayısal taşma" }.into())
    }
}

/// Evaluate one parsed formula across many samples. Failure is local to each point.
pub fn eval_batch(expr: &Expr, variable: &str, samples: &[f64], vars: &HashMap<String,f64>) -> Vec<Result<f64,String>> {
    if let Err(error) = crate::evaluation_scope::check_variable_binding(variable)
        .and_then(|_| crate::evaluation_scope::check_bindings(vars))
    {
        return vec![Err(error); samples.len()];
    }
    let mut env = vars.clone();
    env.entry(variable.to_owned()).or_default();
    samples.iter().map(|&x| {
        *env.get_mut(variable).expect("sample key was initialized") = x;
        eval(expr,&env)
    }).collect()
}

fn discrete_bound(expr: &Expr, vars: &HashMap<String, f64>) -> Result<i64, String> {
    let value = eval(expr, vars)?;
    if value.fract() != 0.0 || value.abs() >= (1u64 << 53) as f64 {
        return Err("Toplam ve çarpım sınırları tam sayı olmalıdır".into());
    }
    Ok(value as i64)
}

fn eval_as_i64(value: f64, err_msg: &str) -> Result<i64, String> {
    if !value.is_finite() || value.fract() != 0.0 || value.abs() >= (1u64 << 53) as f64 {
        return Err(err_msg.into());
    }
    Ok(value as i64)
}

fn eval_as_u64(value: f64, err_msg: &str) -> Result<u64, String> {
    if !value.is_finite() || value < 0.0 || value.fract() != 0.0 || value >= (1u64 << 53) as f64 {
        return Err(err_msg.into());
    }
    Ok(value as u64)
}

fn exact_bigint_arg(expr: &Expr, vars: &HashMap<String, f64>) -> Option<crate::BigInt> {
    let big_vars: HashMap<String, crate::BigRational> = vars
        .iter()
        .filter_map(|(k, &v)| crate::BigRational::from_f64_exact(v).map(|r| (k.clone(), r)))
        .collect();
    let r = crate::eval_exact_big_rational(expr, &big_vars)?;
    if r.is_integer() {
        Some(r.num)
    } else {
        None
    }
}

fn eval_inner(expr: &Expr, vars: &HashMap<String, f64>) -> Result<f64, String> {
    match expr {
        Expr::Num(v) => Ok(*v),
        Expr::ExactInt(s) => s
            .parse::<f64>()
            .map_err(|_| format!("Geçersiz tam sayı: {}", s)),
        Expr::Var(name) => match name.as_str() {
            "pi" | "π" => Ok(std::f64::consts::PI),
            "e" => Ok(std::f64::consts::E),
            "γ" | "euler_gamma" => Ok(vars
                .get(name)
                .copied()
                .unwrap_or(crate::special::EULER_GAMMA)),
            _ => vars.get(name).copied().ok_or_else(|| match crate::units::boxed_unit(name) {
                Some(unit) => format!("Bu işlem birim kabul etmiyor: [{unit}]"),
                None => format!("Tanımsız değişken: {name}"),
            }),
        },
        Expr::Neg(a) => Ok(-eval(a, vars)?),
        Expr::Add(..) | Expr::Sub(..) => {
            // Long sums nest to the left; walking the spine keeps the stack flat.
            let mut terms = Vec::new();
            let mut head = expr;
            while let Expr::Add(a, b) | Expr::Sub(a, b) = head {
                terms.push((b.as_ref(), matches!(head, Expr::Sub(..))));
                head = a.as_ref();
            }
            let mut total = eval(head, vars)?;
            for (term, minus) in terms.into_iter().rev() {
                let v = eval(term, vars)?;
                total = if minus { total - v } else { total + v };
            }
            Ok(total)
        }
        Expr::Mul(a, b) => {
            // Evaluate equal real square roots before rounding either factor.
            let radicand = match a.as_ref() {
                Expr::Call(name, x) if name == "sqrt" => Some(x),
                Expr::Pow(x, p) if matches!(p.as_ref(), Expr::Num(0.5))
                    || matches!(p.as_ref(), Expr::Div(n, d)
                        if matches!(n.as_ref(), Expr::Num(1.0))
                            && matches!(d.as_ref(), Expr::Num(2.0))) => Some(x),
                _ => None,
            };
            if let Some(x) = radicand && a == b {
                let value = eval(x, vars)?;
                if value >= 0.0 {
                    return Ok(value);
                }
            }
            Ok(eval(a, vars)? * eval(b, vars)?)
        }
        Expr::Div(a, b) => {
            let denom = eval(b, vars)?;
            if denom == 0.0 {
                Err("Sıfıra bölme hatası".into())
            } else {
                Ok(eval(a, vars)? / denom)
            }
        }
        Expr::Pow(a, b) => {
            let base = eval(a, vars)?;
            let power = eval(b, vars)?;
            if base < 0.0 && power.fract() != 0.0
                && let Some(r) = crate::eval_exact_rational(b, &HashMap::new())
                && r.den % 2 != 0
            {
                let magnitude = (-base).powf(power);
                return Ok(if r.num % 2 == 0 { magnitude } else { -magnitude });
            }
            if base == 0.0 && power < 0.0 {
                return Err("Sıfıra bölme hatası".into());
            }
            Ok(base.powf(power))
        }
        Expr::CallMulti(name, args) => {
            // Exact BigInt fast paths for number-theoretic functions beyond 2^53.
            match (name.as_str(), args.as_slice()) {
                ("gcd", list) if !list.is_empty() => {
                    if let Some(ints) = list
                        .iter()
                        .map(|a| exact_bigint_arg(a, vars))
                        .collect::<Option<Vec<_>>>()
                    {
                        let mut acc = crate::BigInt::zero();
                        for n in ints {
                            acc = acc.gcd(&n.abs());
                        }
                        return Ok(acc.to_f64());
                    }
                }
                ("lcm", list) if !list.is_empty() => {
                    if let Some(ints) = list
                        .iter()
                        .map(|a| exact_bigint_arg(a, vars))
                        .collect::<Option<Vec<_>>>()
                    {
                        let mut acc = ints[0].abs();
                        for n in &ints[1..] {
                            acc = acc.lcm(n);
                        }
                        let v = acc.to_f64();
                        return if v.is_finite() {
                            Ok(v)
                        } else {
                            Err("Sayısal taşma".into())
                        };
                    }
                }
                ("mod_pow" | "powmod", [a, e, m]) => {
                    if let (Some(ai), Some(ei), Some(mi)) = (
                        exact_bigint_arg(a, vars),
                        exact_bigint_arg(e, vars),
                        exact_bigint_arg(m, vars),
                    ) {
                        return crate::number_theory::mod_pow_big(&ai, &ei, &mi)
                            .map(|v| v.to_f64());
                    }
                }
                ("mod_inverse" | "modinv", [a, m]) => {
                    if let (Some(ai), Some(mi)) = (
                        exact_bigint_arg(a, vars),
                        exact_bigint_arg(m, vars),
                    ) {
                        return crate::number_theory::mod_inverse_big(&ai, &mi)
                            .map(|v| v.to_f64());
                    }
                }
                _ => {}
            }
            let vals: Vec<f64> = args
                .iter()
                .map(|a| eval(a, vars))
                .collect::<Result<Vec<_>, _>>()?;
            match (name.as_str(), vals.as_slice()) {
                ("atan2", [y, x]) => Ok(y.atan2(*x)),
                ("hypot", list) if !list.is_empty() => {
                    Ok(list.iter().copied().fold(0.0_f64, f64::hypot))
                }
                ("pow", [a, b]) => {
                    if *a == 0.0 && *b < 0.0 {
                        Err("Sıfıra bölme hatası".into())
                    } else {
                        Ok(a.powf(*b))
                    }
                }
                ("root" | "nthroot", [n, x]) => {
                    if *n == 0.0 {
                        Err("Kök derecesi sıfır olamaz".into())
                    } else if *x < 0.0 {
                        if n.fract() == 0.0 && (*n as i64).abs() % 2 == 1 {
                            Ok(-(-*x).powf(1.0 / *n))
                        } else {
                            Err("Gerçel tanım kümesi dışında".into())
                        }
                    } else if *x == 0.0 && *n < 0.0 {
                        Err("Sıfıra bölme hatası".into())
                    } else {
                        Ok(x.powf(1.0 / *n))
                    }
                }
                ("log", [x, base]) => {
                    if *x <= 0.0 || *base <= 0.0 || *base == 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok(x.log(*base))
                    }
                }
                ("mod" | "bmod", [a, b]) => {
                    if *b == 0.0 {
                        Err("Sıfıra bölme hatası".into())
                    } else {
                        let mut r = *a % *b;
                        if r != 0.0 && (r < 0.0) != (*b < 0.0) {
                            r += *b;
                        }
                        Ok(if r == 0.0 { 0.0 } else { r })
                    }
                }
                ("div" | "floordiv", [a, b]) => {
                    if *b == 0.0 {
                        Err("Sıfıra bölme hatası".into())
                    } else {
                        Ok((*a / *b).floor())
                    }
                }
                ("beta" | "Beta", [a, b]) => crate::special::beta(*a, *b),
                ("polygamma", [n, x]) => {
                    let ni = eval_as_u64(*n, "Poligamma mertebesi negatif olmayan tam sayı olmalıdır")?;
                    if ni > 20 {
                        return Err("Poligamma mertebesi desteklenen aralığın dışında (0..=20)".into());
                    }
                    crate::special::polygamma(ni as u32, *x)
                }
                ("robinzero", [a,b,n]) => crate::pde::robin_zero(*a,*b,*n),
                ("robinzero", [a,n]) => crate::pde::robin_zero(*a,f64::INFINITY,*n),
                ("jzero" | "legendre_p" | "chebyshev_t" | "laguerre_l", [a,b]) => crate::pde::spectral_value(name,*a,*b),
                ("bessel_j" | "besselj" | "J", [n, x]) => crate::special::bessel_j(*n, *x),
                ("bessel_y" | "bessely" | "Y", [n, x]) => crate::special::bessel_y(*n, *x),
                ("bessel_i" | "besseli" | "I", [n, x]) => crate::special::bessel_i(*n, *x),
                ("bessel_k" | "besselk" | "K", [n, x]) => crate::special::bessel_k(*n, *x),
                ("lambertw" | "W", [k, x]) => {
                    let ki = eval_as_i64(*k, "Lambert W dal indeksi tam sayı olmalıdır")?;
                    crate::special::lambertw_branch(ki, *x)
                }
                ("polylog" | "Li", [s, x]) => crate::special::polylog(*s, *x),
                ("EllipticF" | "ellipticF" | "EllipticE" | "ellipticE" | "sn" | "cn" | "dn", args @ [_, _]) => {
                    crate::elliptic::eval_call(name, args).ok_or("Bilinmeyen fonksiyon")?
                }
                ("EllipticPi" | "ellipticPi", args @ [_, _, _]) => {
                    crate::elliptic::eval_call(name, args).ok_or("Bilinmeyen fonksiyon")?
                }
                ("gcd", list) if !list.is_empty() => {
                    let mut acc = 0_u128;
                    for &v in list {
                        let iv = eval_as_i64(v, "gcd yalnızca tam sayılar için tanımlıdır")?;
                        acc = crate::number_theory::gcd(acc, iv.unsigned_abs() as u128);
                    }
                    Ok(acc as f64)
                }
                ("lcm", list) if !list.is_empty() => {
                    let first = eval_as_i64(list[0], "lcm yalnızca tam sayılar için tanımlıdır")?;
                    let mut acc = first.unsigned_abs() as u128;
                    for &v in &list[1..] {
                        let iv = eval_as_i64(v, "lcm yalnızca tam sayılar için tanımlıdır")?;
                        acc = crate::number_theory::lcm(acc, iv.unsigned_abs() as u128)
                            .ok_or_else(|| "Sayısal taşma".to_string())?;
                    }
                    Ok(acc as f64)
                }
                ("binomial" | "nCr" | "ncr" | "choose" | "binom", [n, k]) => {
                    crate::special::binomial_real(*n, *k)
                }
                ("nPr" | "npr" | "permutations" | "perm", [n, k]) => {
                    let ni = eval_as_u64(*n, "Permütasyon negatif olmayan tam sayılar gerektirir")?;
                    let ki = eval_as_u64(*k, "Permütasyon negatif olmayan tam sayılar gerektirir")?;
                    if ki > ni {
                        return Ok(0.0);
                    }
                    if let Some(exact) = crate::number_theory::permutations(ni, ki) {
                        Ok(exact as f64)
                    } else {
                        let val = (crate::special::lgamma(*n + 1.0)?
                            - crate::special::lgamma(*n - *k + 1.0)?)
                        .exp();
                        if val.is_finite() { Ok(val) } else { Err("Sayısal taşma".into()) }
                    }
                }
                ("mod_pow" | "powmod", [a, e, m]) => {
                    let ai = eval_as_i64(*a, "mod_pow tam sayı argümanlar gerektirir")?;
                    let ei = eval_as_i64(*e, "mod_pow tam sayı argümanlar gerektirir")?;
                    let mi = eval_as_i64(*m, "mod_pow pozitif tam sayı modül gerektirir")?;
                    if mi <= 0 {
                        return Err("Modül pozitif tam sayı olmalıdır".into());
                    }
                    if mi == 1 {
                        return Ok(0.0);
                    }
                    let base = ai.rem_euclid(mi) as u64;
                    let modulus = mi as u64;
                    if ei < 0 {
                        let inv = crate::number_theory::mod_inverse(ai as i128, mi as i128)
                            .ok_or_else(|| "Modüler ters mevcut değil".to_string())?
                            as u64;
                        Ok(crate::number_theory::mod_pow(inv, ei.unsigned_abs(), modulus) as f64)
                    } else {
                        Ok(crate::number_theory::mod_pow(base, ei as u64, modulus) as f64)
                    }
                }
                ("mod_inverse" | "modinv", [a, m]) => {
                    let ai = eval_as_i64(*a, "mod_inverse tam sayı argümanlar gerektirir")?;
                    let mi = eval_as_i64(*m, "mod_inverse pozitif tam sayı modül gerektirir")?;
                    if mi <= 0 {
                        return Err("Modül pozitif tam sayı olmalıdır".into());
                    }
                    crate::number_theory::mod_inverse(ai as i128, mi as i128)
                        .map(|v| v as f64)
                        .ok_or_else(|| "Modüler ters mevcut değil".into())
                }
                ("min", list) if !list.is_empty() => {
                    Ok(list.iter().copied().fold(f64::INFINITY, f64::min))
                }
                ("max", list) if !list.is_empty() => {
                    Ok(list.iter().copied().fold(f64::NEG_INFINITY, f64::max))
                }
                ("clamp", [x, lo, hi]) if lo <= hi => Ok(x.clamp(*lo, *hi)),
                ("clamp", [_, _, _]) => Err("clamp: alt sınır üst sınırdan büyük olamaz".into()),
                ("normal_pdf", [x, mu, sigma]) => Ok(crate::stats::normal_pdf(*x, *mu, *sigma)),
                ("normal_cdf", [x, mu, sigma]) => Ok(crate::stats::normal_cdf(*x, *mu, *sigma)),
                ("normal_quantile", [p, mu, sigma]) => Ok(crate::stats::normal_quantile(*p, *mu, *sigma)),
                ("chi2_pdf", [x, df]) => Ok(crate::stats::chi2_pdf(*x, *df)),
                ("student_t_pdf" | "t_pdf", [x, df]) => Ok(crate::stats::student_t_pdf(*x, *df)),
                ("binomial_pmf", [k, n, p]) => Ok(crate::stats::binomial_pmf(k.round().max(0.0) as u64, n.round().max(0.0) as u64, *p)),
                ("binomial_cdf", [k, n, p]) => Ok(crate::stats::binomial_cdf(k.round().max(0.0) as u64, n.round().max(0.0) as u64, *p)),
                ("poisson_pmf", [k, lambda]) => Ok(crate::stats::poisson_pmf(k.round().max(0.0) as u64, *lambda)),
                ("poisson_cdf", [k, lambda]) => Ok(crate::stats::poisson_cdf(k.round().max(0.0) as u64, *lambda)),
                _ => crate::hypergeometric::eval_call(name, &vals)
                    .unwrap_or_else(|| Err(format!("Bilinmeyen fonksiyon: {}", name))),
            }
        }
        Expr::Index(_, _) => Err("İndeksli ifade skaler olarak değerlendirilemiyor".into()),
        Expr::Piecewise(branches) => {
            for (val, cond) in branches {
                if eval_condition(cond, vars)? {
                    return eval(val, vars);
                }
            }
            Err("Parçalı fonksiyonda hiçbir koşul sağlanmadı".into())
        }
        Expr::Abs(a) => Ok(eval(a, vars)?.abs()),
        Expr::Factorial(a) => {
            let v = eval(a, vars)?;
            if v < 0.0 || (v - v.round()).abs() > 1e-9 || v > 170.0 {
                return Err("Faktöriyel yalnızca 0..170 tam sayıları için hesaplanır".into());
            }
            let n = v.round() as u64;
            let mut acc = 1.0_f64;
            for k in 2..=n {
                acc *= k as f64;
            }
            Ok(acc)
        }
        Expr::Call(name, arg) => {
            // Exact BigInt paths for number-theoretic functions beyond 2^53.
            match name.as_str() {
                "is_prime" | "isprime" => {
                    if let Some(n) = exact_bigint_arg(arg, vars) {
                        return Ok(if n >= crate::BigInt::from_i64(2)
                            && crate::number_theory::is_prime_big(&n)
                        {
                            1.0
                        } else {
                            0.0
                        });
                    }
                }
                "next_prime" | "nextprime" => {
                    if let Some(n) = exact_bigint_arg(arg, vars) {
                        let p = crate::number_theory::next_prime_big(&n).to_f64();
                        return if p.is_finite() {
                            Ok(p)
                        } else {
                            Err("Sayısal taşma".into())
                        };
                    }
                }
                "euler_totient" | "totient" | "phi" => {
                    if let Some(n) = exact_bigint_arg(arg, vars) {
                        return crate::number_theory::euler_totient_big(&n).map(|v| v.to_f64());
                    }
                }
                "gcd" | "lcm" => {
                    if let Some(n) = exact_bigint_arg(arg, vars) {
                        return Ok(n.abs().to_f64());
                    }
                }
                _ => {}
            }
            let x = eval(arg, vars)?;
            match name.as_str() {
                "sin" => Ok(x.sin()),
                "cos" => Ok(x.cos()),
                "tan" if matches!(crate::assumptions::exact_trig_pi_multiple("cos", arg),
                    Some(Expr::Num(0.0))) => Err("Tanjant bu açıda tanımsız".into()),
                "tan" => Ok(x.tan()),
                "cot" | "csc"
                    if x == 0.0
                        || matches!(
                            crate::assumptions::exact_trig_pi_multiple("sin", arg),
                            Some(Expr::Num(0.0))
                        ) =>
                {
                    Err("Gerçel tanım kümesi dışında".into())
                }
                "cot" => Ok(1.0 / x.tan()),
                "sec"
                    if matches!(
                        crate::assumptions::exact_trig_pi_multiple("cos", arg),
                        Some(Expr::Num(0.0))
                    ) =>
                {
                    Err("Gerçel tanım kümesi dışında".into())
                }
                "sec" => Ok(1.0 / x.cos()),
                "csc" => Ok(1.0 / x.sin()),
                "arcsin" | "asin" => Ok(x.asin()),
                "arccos" | "acos" => Ok(x.acos()),
                "arctan" | "atan" => Ok(x.atan()),
                "acot" | "arccot" => Ok(if x == 0.0 {
                    std::f64::consts::FRAC_PI_2
                } else {
                    (1.0 / x).atan()
                }),
                "asec" | "arcsec" => {
                    if x.abs() < 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok((1.0 / x).acos())
                    }
                }
                "acsc" | "arccsc" => {
                    if x.abs() < 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok((1.0 / x).asin())
                    }
                }
                "sinh" => Ok(x.sinh()),
                "cosh" => Ok(x.cosh()),
                "tanh" => Ok(x.tanh()),
                "coth" => {
                    if x == 0.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok(1.0 / x.tanh())
                    }
                }
                "sech" => Ok(1.0 / x.cosh()),
                "csch" => {
                    if x == 0.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok(1.0 / x.sinh())
                    }
                }
                "asinh" | "arsinh" | "arcsinh" => Ok(x.asinh()),
                "acosh" | "arcosh" | "arccosh" => {
                    if x < 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok(x.acosh())
                    }
                }
                "atanh" | "artanh" | "arctanh" => {
                    if x.abs() >= 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok(x.atanh())
                    }
                }
                "acoth" | "arcoth" | "arccoth" => {
                    if x.abs() <= 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok((1.0 / x).atanh())
                    }
                }
                "asech" | "arsech" | "arcsech" => {
                    if x <= 0.0 || x > 1.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok((1.0 / x).acosh())
                    }
                }
                "acsch" | "arcsch" | "arccsch" => {
                    if x == 0.0 {
                        Err("Gerçel tanım kümesi dışında".into())
                    } else {
                        Ok((1.0 / x).asinh())
                    }
                }
                "sqrt" => Ok(x.sqrt()),
                "cbrt" => Ok(x.cbrt()),
                "ln" | "log" | "log10" | "log2" if x <= 0.0 => {
                    Err("Gerçel tanım kümesi dışında".into())
                }
                "ln" => Ok(x.ln()),
                "log1p" if x <= -1.0 => Err("Gerçel tanım kümesi dışında".into()),
                "log1p" => Ok(x.ln_1p()),
                "expm1" => Ok(x.exp_m1()),
                "logistic" if x < 0.0 => Ok(x.exp() / (1.0 + x.exp())),
                "logistic" => Ok(1.0 / (1.0 + (-x).exp())),
                "softplus" => Ok(x.max(0.0) + (-x.abs()).exp().ln_1p()),
                "log" | "log10" => Ok(x.log10()),
                "log2" => Ok(x.log2()),
                "exp" => Ok(x.exp()),
                "floor" => Ok(x.floor()),
                "ceil" => Ok(x.ceil()),
                "round" => Ok(x.round()),
                "abs" => Ok(x.abs()),
                "heaviside" | "step" | "unit_step" | "H" => Ok(if x < 0.0 { 0.0 } else { 1.0 }),
                "sign" | "sgn" => Ok(if x > 0.0 {
                    1.0
                } else if x < 0.0 {
                    -1.0
                } else {
                    0.0
                }),
                "ramp" => Ok(x.max(0.0)),
                "rect" => Ok(if x.abs() <= 0.5 { 1.0 } else { 0.0 }),
                "sinc" => {
                    if x.abs() < 1e-8 {
                        let x2 = x * x;
                        Ok(1.0 - x2 / 6.0 + x2 * x2 / 120.0)
                    } else {
                        Ok(x.sin() / x)
                    }
                }
                "erf" => Ok(crate::stats::erf(x)),
                "erfc" => crate::special::erfc(x),
                "erfi" => crate::special::erfi(x),
                "erfinv" => crate::special::erfinv(x),
                "gamma" | "Gamma" => crate::special::gamma(x),
                "gamma_ln" | "lgamma" => crate::special::lgamma(x),
                "digamma" | "psi" => crate::special::digamma(x),
                "trigamma" => crate::special::polygamma(1, x),
                "tetragamma" => crate::special::polygamma(2, x),
                "zeta" => crate::special::zeta(x),
                "Si" => crate::special::si(x),
                "Ci" => crate::special::ci(x),
                "Ei" => crate::special::ei(x),
                "li" => crate::special::li(x),
                "E1" | "E_1" => crate::special::e1(x),
                "fresnel_s" | "fresnels" | "fresnelS" | "S" => crate::special::fresnel_s(x),
                "fresnel_c" | "fresnelc" | "fresnelC" | "C" => crate::special::fresnel_c(x),
                "lambertw" | "W" | "W_0" => crate::special::lambertw(x),
                "airy_ai" | "Ai" => crate::special::airy_ai(x),
                "airy_ai_prime" | "Ai_prime" | "aiprime" => crate::special::airy_ai_prime(x),
                "airy_bi" | "Bi" => crate::special::airy_bi(x),
                "airy_bi_prime" | "Bi_prime" | "biprime" => crate::special::airy_bi_prime(x),
                "Cl2" => crate::elliptic::clausen2(x),
                "Ti2" => crate::elliptic::ti2(x),
                "elliptic_k" | "ellipk" | "K" => crate::special::elliptic_k(x),
                "elliptic_e" | "ellipe" | "E" => crate::special::elliptic_e(x),
                "hypot" => Ok(x.abs()),
                "min" | "max" => Ok(x),
                "double_factorial" | "factorial2" => {
                    let n = eval_as_u64(x, "Çift faktöriyel negatif olmayan tam sayılar için tanımlıdır")?;
                    if n > 300 {
                        return Err("Sayısal taşma".into());
                    }
                    let mut acc = 1.0_f64;
                    let mut k = n;
                    while k > 1 {
                        acc *= k as f64;
                        k -= 2;
                    }
                    if acc.is_finite() { Ok(acc) } else { Err("Sayısal taşma".into()) }
                }
                "subfactorial" | "derangements" => {
                    let n = eval_as_u64(x, "Alt faktöriyel negatif olmayan tam sayılar için tanımlıdır")?;
                    if n > 170 {
                        return Err("Sayısal taşma".into());
                    }
                    if n == 0 {
                        return Ok(1.0);
                    }
                    if n == 1 {
                        return Ok(0.0);
                    }
                    let mut prev2 = 1.0_f64;
                    let mut prev1 = 0.0_f64;
                    for k in 2..=n {
                        let cur = (k - 1) as f64 * (prev1 + prev2);
                        prev2 = prev1;
                        prev1 = cur;
                    }
                    if prev1.is_finite() { Ok(prev1) } else { Err("Sayısal taşma".into()) }
                }
                "euler_totient" | "totient" | "phi" => {
                    let n = eval_as_u64(x, "Euler totient pozitif tam sayı gerektirir")?;
                    if n == 0 {
                        return Err("Euler totient pozitif tam sayı gerektirir".into());
                    }
                    Ok(crate::number_theory::euler_totient(n) as f64)
                }
                "is_prime" | "isprime" => {
                    let n = eval_as_i64(x, "Asallık testi tam sayı gerektirir")?;
                    Ok(if n >= 2 && crate::number_theory::is_prime(n as u64) {
                        1.0
                    } else {
                        0.0
                    })
                }
                "next_prime" | "nextprime" => {
                    if !x.is_finite() || x >= (1u64 << 53) as f64 {
                        return Err("next_prime argümanı desteklenen aralığın dışında".into());
                    }
                    if x < 2.0 {
                        return Ok(2.0);
                    }
                    let n = x.floor() as u64;
                    crate::number_theory::next_prime(n)
                        .map(|p| p as f64)
                        .ok_or_else(|| "Sayısal taşma".into())
                }
                "prime_pi" | "primepi" => {
                    if !x.is_finite() {
                        return Err("Gerçel tanım kümesi dışında".into());
                    }
                    if x < 2.0 {
                        return Ok(0.0);
                    }
                    if x > 1e10 {
                        return Err("prime_pi argümanı çok büyük".into());
                    }
                    Ok(crate::number_theory::prime_pi(x.floor() as u64) as f64)
                }
                "nth_prime" => {
                    let n = eval_as_u64(x, "nth_prime pozitif tam sayı gerektirir")?;
                    if n == 0 {
                        return Err("nth_prime pozitif tam sayı gerektirir".into());
                    }
                    crate::number_theory::nth_prime(n)
                        .map(|p| p as f64)
                        .ok_or_else(|| "nth_prime argümanı desteklenen aralığın dışında".into())
                }
                "gcd" | "lcm" => {
                    let n = eval_as_i64(x, "Tam sayı argüman gerekli")?;
                    Ok(n.unsigned_abs() as f64)
                }
                "normal_pdf" => Ok(crate::stats::normal_pdf(x, 0.0, 1.0)),
                "normal_cdf" => Ok(crate::stats::normal_cdf(x, 0.0, 1.0)),
                "normal_quantile" => Ok(crate::stats::normal_quantile(x, 0.0, 1.0)),
                other => {
                    if let Some((prefix, suffix)) = other.split_once('_')
                        && let Ok(param) = suffix.parse::<f64>()
                    {
                        match prefix {
                            "J" => return crate::special::bessel_j(param, x),
                            "Y" => return crate::special::bessel_y(param, x),
                            "I" => return crate::special::bessel_i(param, x),
                            "K" => return crate::special::bessel_k(param, x),
                            "W" if param.fract() == 0.0 => {
                                return crate::special::lambertw_branch(param as i64, x);
                            }
                            "Li" => return crate::special::polylog(param, x),
                            "psi" | "polygamma"
                                if param >= 0.0 && param.fract() == 0.0 && param <= 20.0 =>
                            {
                                return crate::special::polygamma(param as u32, x);
                            }
                            "log" => {
                                return if x <= 0.0 || param <= 0.0 || param == 1.0 {
                                    Err("Gerçel tanım kümesi dışında".into())
                                } else {
                                    Ok(x.log(param))
                                };
                            }
                            _ => {}
                        }
                    }
                    Err(format!("Bilinmeyen fonksiyon: {}", other))
                }
            }
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        } => {
            let s = discrete_bound(start, vars)?;
            if matches!(end.as_ref(), Expr::Num(v) if *v == f64::INFINITY) {
                return crate::series::infinite_sum(body, var, s, vars);
            }
            if s == 0 && let Some(result) = crate::transforms::gated_sum(var, end, body, vars) {
                return result;
            }
            let e = discrete_bound(end, vars)?;
            if s.abs_diff(e) > 100_000 {
                return Err("Toplam aralığı çok büyük".into());
            }
            let mut local = vars.clone();
            let mut acc = 0.0;
            for k in s..=e {
                local.insert(var.clone(), k as f64);
                acc += eval(body, &local)?;
            }
            Ok(acc)
        }
        Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            let s = discrete_bound(start, vars)?;
            if matches!(end.as_ref(), Expr::Num(v) if *v == f64::INFINITY) {
                return crate::series::infinite_product(body, var, s, vars);
            }
            let e = discrete_bound(end, vars)?;
            if s.abs_diff(e) > 10_000 {
                return Err("Çarpım aralığı çok büyük".into());
            }
            let mut local = vars.clone();
            let mut acc = 1.0;
            for k in s..=e {
                local.insert(var.clone(), k as f64);
                acc *= eval(body, &local)?;
            }
            Ok(acc)
        }
        Expr::Integral {
            var,
            lower,
            upper,
            body,
        } => {
            fn eval_bound(e: &Expr, vars: &HashMap<String, f64>) -> Result<f64, String> {
                match e {
                    Expr::Num(v) if v.is_infinite() => Ok(*v),
                    Expr::Neg(inner) => match eval_bound(inner, vars) {
                        Ok(v) if v.is_infinite() => Ok(-v),
                        _ => eval(e, vars),
                    },
                    _ => eval(e, vars),
                }
            }
            if matches!(body.as_ref(), Expr::Integral { .. })
                && let Some(v) = crate::calculus::repeated::integrate(expr, vars)
            {
                return Ok(v);
            }
            let a = eval_bound(lower, vars)?;
            let b = eval_bound(upper, vars)?;
            let (val, _) = crate::calculus::definite_integrate(body, var, a, b, vars)?;
            Ok(val)
        }
        Expr::Equation(lhs, rhs) => Ok(eval(lhs, vars)? - eval(rhs, vars)?),
        Expr::Compare(lhs, op, rhs) => {
            let l = eval(lhs, vars)?;
            let r = eval(rhs, vars)?;
            let matched = match op {
                CmpOp::Lt => l < r,
                CmpOp::Le => l <= r,
                CmpOp::Gt => l > r,
                CmpOp::Ge => l >= r,
                CmpOp::Eq => (l - r).abs() <= 1e-12,
                CmpOp::Ne => (l - r).abs() > 1e-12,
            };
            Ok(if matched { 1.0 } else { 0.0 })
        }
    }
}

// ============================================================================
// Symbolic Simplification & Differentiation
// ============================================================================

pub fn simplify(expr: &Expr) -> Expr {
    crate::limits::tick();
    let run = || simplify_in_domain(expr, &crate::AssumptionContext::new());
    if needs_big_stack(expr) {
        crate::calculus::big_stack(|| Ok(run())).unwrap_or_else(|_| expr.clone())
    } else {
        run()
    }
}

/// Rewriting recurses once or more per level, and a Windows main thread has only 1 MiB.
fn needs_big_stack(expr: &Expr) -> bool {
    !crate::calculus::on_big_stack_now() && deeper_than(expr, 16)
}

/// Keep potentially undefined subexpressions unless their domain is established.
/// Recurse through total operators so unrelated terms can still be reduced.
pub(crate) fn simplify_in_domain(expr: &Expr, ctx: &crate::AssumptionContext) -> Expr {
    use Expr::*;
    fn total(e: &Expr, ctx: &crate::AssumptionContext) -> bool {
        match e {
            Num(n) => n.is_finite(),
            Var(_) | ExactInt(_) => true,
            Neg(a) | Abs(a) => total(a,ctx),
            Add(a,b) | Sub(a,b) | Mul(a,b) => total(a,ctx) && total(b,ctx),
            Div(a,b) => total(a,ctx) && total(b,ctx) && ctx.is_nonzero(b),
            Pow(a,b) => total(a,ctx) && total(b,ctx) &&
                (ctx.is_positive(a) || (ctx.is_integer(b) && (ctx.is_non_negative(b) || ctx.is_nonzero(a)))),
            Call(name,a) => total(a,ctx) && match name.as_str() {
                "sin" | "cos" | "exp" | "abs" | "arctan" => true,
                "sqrt" => ctx.is_non_negative(a),
                "ln" | "log" => ctx.is_positive(a),
                _ => false,
            },
            _ => false,
        }
    }
    if total(expr,ctx) { return simplify_algebraic(expr); }
    let sub = |e: &Expr| Box::new(simplify_in_domain(e,ctx));
    let neg_clean = |e: Expr| match e {
        Num(v) => Num(if v == 0.0 { 0.0 } else { -v }),
        Neg(inner) => *inner,
        other => Neg(Box::new(other)),
    };
    match expr {
        Neg(a) => neg_clean(*sub(a)),
        Abs(a) => Abs(sub(a)),
        Add(a,b) => {
            let sa = *sub(a);
            let sb = *sub(b);
            simplify_add_sub_safe(Add(Box::new(sa), Box::new(sb)), ctx)
        }
        Sub(a,b) => {
            let sa = *sub(a);
            let sb = *sub(b);
            simplify_add_sub_safe(Sub(Box::new(sa), Box::new(sb)), ctx)
        }
        Mul(a,b) => match (*sub(a), *sub(b)) {
            (Num(1.0), r) | (r, Num(1.0)) => r,
            (Num(-1.0), r) | (r, Num(-1.0)) => neg_clean(r),
            (Num(x), Num(y)) => Num(x * y),
            (Num(0.0), r) if total(&r, ctx) => Num(0.0),
            (l, Num(0.0)) if total(&l, ctx) => Num(0.0),
            (Neg(l), Neg(r)) => Mul(l, r),
            (Neg(l), r) => neg_clean(Mul(l, Box::new(r))),
            (l, Neg(r)) => neg_clean(Mul(Box::new(l), r)),
            (l, r) => Mul(Box::new(l), Box::new(r)),
        },
        Div(a,b) => {
            let sa = *sub(a);
            let sb = *sub(b);
            if let Some(clean) = simplify_div_readability(&sa, &sb) {
                return clean;
            }
            match (sa, sb) {
                (l, Num(1.0)) => l,
                (l, Num(-1.0)) => neg_clean(l),
                (Neg(l), Num(y)) if y < 0.0 => Div(l, Box::new(Num(-y))),
                (l, Num(y)) if y < 0.0 => neg_clean(Div(Box::new(l), Box::new(Num(-y)))),
                (Neg(l), Neg(r)) => Div(l, r),
                (Neg(l), r) => neg_clean(Div(l, Box::new(r))),
                (l, Neg(r)) => neg_clean(Div(Box::new(l), r)),
                (l, r) => Div(Box::new(l), Box::new(r)),
            }
        }
        Pow(a,b) => match (*sub(a), *sub(b)) {
            (l, Num(1.0)) => l,
            (Call(name, inner), Num(2.0)) if name == "sqrt" && ctx.is_non_negative(&inner) => *inner,
            (l, r) => Pow(Box::new(l), Box::new(r)),
        },
        Call(name,a) => {
            let sa = *sub(a);
            simplify_call_parity(name, sa)
        }
        CallMulti(name, args) => CallMulti(
            name.clone(),
            args.iter().map(|a| simplify_in_domain(a, ctx)).collect(),
        ),
        Piecewise(branches) => Piecewise(
            branches
                .iter()
                .map(|(v, c)| (simplify_in_domain(v, ctx), c.clone()))
                .collect(),
        ),
        Sum { var, start, end, body } => Sum {
            var: var.clone(),
            start: sub(start),
            end: sub(end),
            body: sub(body),
        },
        Prod { var, start, end, body } => Prod {
            var: var.clone(),
            start: sub(start),
            end: sub(end),
            body: sub(body),
        },
        Integral { var, lower, upper, body } => Integral {
            var: var.clone(),
            lower: sub(lower),
            upper: sub(upper),
            body: sub(body),
        },
        _ => expr.clone(),
    }
}

/// Formal algebra on the original domain. Cancellation can erase holes.
/// Use `simplify` when the result will be evaluated independently.
pub fn simplify_algebraic(expr: &Expr) -> Expr {
    let has_approx = contains_approx_float(expr);
    // Try exact rational constant folding for pure constant expressions first
    // (skip when expression already contains computed irrational/float approximations!)
    if !has_approx
        && let Some(r) = crate::rational::eval_exact_rational(expr, &HashMap::new())
    {
        return crate::poly::rational_to_expr(r);
    }
    // Try multivariate polynomial normalization (like-term collection with exact Rational coefficients)
    if !has_approx
        && let Some(mp) = crate::poly::MultiPoly::from_expr(expr)
    {
        return mp.to_expr();
    }

    match expr {
        Expr::Num(v) => Expr::Num(*v),
        Expr::ExactInt(s) => Expr::ExactInt(s.clone()),
        Expr::Var(v) => Expr::Var(v.clone()),
        Expr::Neg(a) => match simplify_algebraic(a) {
            Expr::Num(v) => Expr::Num(if v == 0.0 { 0.0 } else { -v }),
            Expr::Neg(inner) => *inner,
            other => Expr::Neg(Box::new(other)),
        },
        Expr::Add(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            // Try polynomial normalization after simplifying children
            let combined = Expr::Add(Box::new(sa.clone()), Box::new(sb.clone()));
            if !contains_approx_float(&combined)
                && let Some(mp) = crate::poly::MultiPoly::from_expr(&combined)
            {
                return mp.to_expr();
            }
            // Pythagorean identity: sin^2(u) + cos^2(u) = 1
            if is_pythagorean_pair(&sa, &sb) {
                return Expr::Num(1.0);
            }
            let flat = simplify_add_sub_algebraic(combined);
            if let Expr::Add(l, r) = flat {
                match (*l, *r) {
                    (Expr::Num(x), Expr::Num(y)) => Expr::Num(x + y),
                    (Expr::Num(0.0), r) => r,
                    (l, Expr::Num(0.0)) => l,
                    (l, Expr::Neg(r)) => simplify_algebraic(&Expr::Sub(Box::new(l), r)),
                    (l, r) if l == r => simplify_algebraic(&Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(l))),
                    (l, r) => Expr::Add(Box::new(l), Box::new(r)),
                }
            } else {
                flat
            }
        }
        Expr::Sub(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            let combined = Expr::Sub(Box::new(sa.clone()), Box::new(sb.clone()));
            if !contains_approx_float(&combined)
                && let Some(mp) = crate::poly::MultiPoly::from_expr(&combined)
            {
                return mp.to_expr();
            }
            let flat = simplify_add_sub_algebraic(combined);
            if let Expr::Sub(l, r) = flat {
                match (*l, *r) {
                    (Expr::Num(x), Expr::Num(y)) => Expr::Num(x - y),
                    (l, Expr::Num(0.0)) => l,
                    (Expr::Num(0.0), r) => simplify_algebraic(&Expr::Neg(Box::new(r))),
                    (l, r) if l == r => Expr::Num(0.0),
                    (l, Expr::Neg(r)) => simplify_algebraic(&Expr::Add(Box::new(l), r)),
                    (l, r) => Expr::Sub(Box::new(l), Box::new(r)),
                }
            } else {
                flat
            }
        }
        Expr::Mul(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            match (sa, sb) {
                (Expr::Call(f, ref a), Expr::Call(g, ref b))
                    if f == "sqrt"
                        && g == "sqrt"
                        && let (Expr::Num(x), Expr::Num(y)) = (&**a, &**b)
                        && *x >= 0.
                        && *y >= 0.
                        && x.fract() == 0.
                        && y.fract() == 0.
                        && x * y < 1e12 =>
                {
                    simplify_algebraic(&Expr::Call(f, Box::new(Expr::Num(x * y))))
                }
                (Expr::Num(x), Expr::Num(y)) => Expr::Num(x * y),
                (Expr::Num(0.0), _) | (_, Expr::Num(0.0)) => Expr::Num(0.0),
                (Expr::Num(1.0), r) => r,
                (l, Expr::Num(1.0)) => l,
                (Expr::Num(-1.0), r) => simplify_algebraic(&Expr::Neg(Box::new(r))),
                (l, Expr::Num(-1.0)) => simplify_algebraic(&Expr::Neg(Box::new(l))),
                (Expr::Neg(l), Expr::Neg(r)) => simplify_algebraic(&Expr::Mul(l, r)),
                (Expr::Neg(l), r) => Expr::Neg(Box::new(Expr::Mul(l, Box::new(r)))),
                (l, Expr::Neg(r)) => Expr::Neg(Box::new(Expr::Mul(Box::new(l), r))),
                // Combine constant * (constant * expr)
                (Expr::Num(c1), Expr::Mul(box_c2, rest)) => {
                    if let Expr::Num(c2) = *box_c2 {
                        simplify_algebraic(&Expr::Mul(Box::new(Expr::Num(c1 * c2)), rest))
                    } else {
                        Expr::Mul(Box::new(Expr::Num(c1)), Box::new(Expr::Mul(box_c2, rest)))
                    }
                }
                (l, r) => Expr::Mul(Box::new(l), Box::new(r)),
            }
        }
        Expr::Div(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            if sb == Expr::Num(0.0) {
                return Expr::Div(Box::new(sa), Box::new(sb));
            }
            if !contains_approx_float(&sa)
                && !contains_approx_float(&sb)
                && let Some(reduced) = crate::poly::simplify_rational_fraction(&sa, &sb)
            {
                return reduced;
            }
            if let Some(clean) = simplify_div_readability(&sa, &sb) {
                return clean;
            }
            match (sa, sb) {
                (Expr::Num(0.0), _) => Expr::Num(0.0),
                (l, Expr::Num(1.0)) => l,
                (l, Expr::Num(-1.0)) => simplify_algebraic(&Expr::Neg(Box::new(l))),
                (Expr::Num(x), Expr::Num(y)) if y != 0.0 => {
                    if let (Some(rx), Some(ry)) = (
                        crate::rational::Rational::from_f64_exact(x),
                        crate::rational::Rational::from_f64_exact(y),
                    )
                        && rx.den <= 1_000_000
                        && ry.den <= 1_000_000
                        && let Some(q) = rx / ry
                    {
                        return crate::poly::rational_to_expr(q);
                    }
                    if (x / y).fract().abs() < 1e-12 {
                        Expr::Num(x / y)
                    } else if y < 0.0 {
                        simplify_algebraic(&Expr::Neg(Box::new(Expr::Div(
                            Box::new(Expr::Num(x)),
                            Box::new(Expr::Num(-y)),
                        ))))
                    } else {
                        Expr::Div(Box::new(Expr::Num(x)), Box::new(Expr::Num(y)))
                    }
                }
                (l, r) if l == r => Expr::Num(1.0),
                (Expr::Neg(l), Expr::Num(y)) if y < 0.0 => Expr::Div(l, Box::new(Expr::Num(-y))),
                (l, Expr::Num(y)) if y < 0.0 => {
                    Expr::Neg(Box::new(Expr::Div(Box::new(l), Box::new(Expr::Num(-y)))))
                }
                (Expr::Neg(l), Expr::Neg(r)) => Expr::Div(l, r),
                (Expr::Neg(l), r) => Expr::Neg(Box::new(Expr::Div(l, Box::new(r)))),
                (l, Expr::Neg(r)) => Expr::Neg(Box::new(Expr::Div(Box::new(l), r))),
                (l, r) => Expr::Div(Box::new(l), Box::new(r)),
            }
        }
        Expr::Pow(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            // e^(ln(u)) -> u
            if matches!(&sa, Expr::Var(v) if v == "e")
                && let Expr::Call(name, inner) = &sb
                    && name == "ln" {
                        return inner.as_ref().clone();
                    }
            match (sa, sb) {
                (_, Expr::Num(0.0)) => Expr::Num(1.0),
                (l, Expr::Num(1.0)) => l,
                (Expr::Num(0.0), Expr::Num(n)) if n > 0.0 => Expr::Num(0.0),
                (Expr::Num(0.0), r) => Expr::Pow(Box::new(Expr::Num(0.0)), Box::new(r)),
                (Expr::Num(1.0), _) => Expr::Num(1.0),
                (Expr::Call(name, inner), Expr::Num(2.0))
                    if name == "sqrt" && crate::AssumptionContext::new().is_non_negative(&inner) =>
                {
                    *inner
                }
                (Expr::Num(x), Expr::Num(y)) => {
                    if y.fract() == 0.0 {
                        Expr::Num(x.powf(y))
                    } else {
                        Expr::Pow(Box::new(Expr::Num(x)), Box::new(Expr::Num(y)))
                    }
                }
                (l, r) => Expr::Pow(Box::new(l), Box::new(r)),
            }
        }
        Expr::Call(name, arg) => {
            let sarg = simplify_algebraic(arg);
            match (name.as_str(), &sarg) {
                ("sin", Expr::Num(v)) if *v == 0.0 => Expr::Num(0.0),
                ("cos", Expr::Num(v)) if *v == 0.0 => Expr::Num(1.0),
                ("tan", Expr::Num(v)) if *v == 0.0 => Expr::Num(0.0),
                ("exp", Expr::Num(v)) if *v == 0.0 => Expr::Num(1.0),
                ("ln", Expr::Num(v)) if *v == 1.0 => Expr::Num(0.0),
                ("ln", Expr::Var(v)) if v == "e" => Expr::Num(1.0),
                ("ln", Expr::Call(inner_fn, inner_arg)) if inner_fn == "exp" => {
                    inner_arg.as_ref().clone()
                }
                ("ln", Expr::Pow(base, exp)) if matches!(base.as_ref(), Expr::Var(v) if v == "e") => {
                    exp.as_ref().clone()
                }
                ("exp", Expr::Call(inner_fn, inner_arg)) if inner_fn == "ln" => {
                    inner_arg.as_ref().clone()
                }
                ("sqrt", Expr::Num(v)) if *v >= 0.0 && *v < 1e12 && v.fract() == 0.0 => {
                    let n = v.round() as i128;
                    if let Some((k, rem)) = crate::poly::simplify_radical_int(n) {
                        if rem == 1 {
                            Expr::Num(k as f64)
                        } else if k == 1 {
                            Expr::Call("sqrt".into(), Box::new(Expr::Num(rem as f64)))
                        } else {
                            Expr::Mul(
                                Box::new(Expr::Num(k as f64)),
                                Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Num(rem as f64)))),
                            )
                        }
                    } else {
                        Expr::Call(name.clone(), Box::new(sarg))
                    }
                }
                _ => simplify_call_parity(name, sarg),
            }
        }
        Expr::CallMulti(name, args) => {
            Expr::CallMulti(name.clone(), args.iter().map(simplify).collect())
        }
        Expr::Index(base, indices) => Expr::Index(
            Box::new(simplify_algebraic(base)),
            indices.iter().map(simplify).collect(),
        ),
        Expr::Piecewise(branches) => Expr::Piecewise(
            branches
                .iter()
                .map(|(v, c)| (simplify_algebraic(v), c.clone()))
                .collect(),
        ),
        Expr::Abs(a) => Expr::Abs(Box::new(simplify_algebraic(a))),
        Expr::Factorial(a) => Expr::Factorial(Box::new(simplify_algebraic(a))),
        Expr::Equation(l, r) => Expr::Equation(Box::new(simplify_algebraic(l)), Box::new(simplify_algebraic(r))),
        Expr::Compare(l, op, r) => {
            Expr::Compare(Box::new(simplify_algebraic(l)), *op, Box::new(simplify_algebraic(r)))
        }
        other => other.clone(),
    }
}

fn is_pythagorean_pair(a: &Expr, b: &Expr) -> bool {
    fn extract_trig_sq(e: &Expr) -> Option<(&'static str, &Expr)> {
        if let Expr::Pow(base, exp) = e
            && matches!(exp.as_ref(), Expr::Num(v) if *v == 2.0)
                && let Expr::Call(fn_name, arg) = base.as_ref() {
                    if fn_name == "sin" {
                        return Some(("sin", arg.as_ref()));
                    } else if fn_name == "cos" {
                        return Some(("cos", arg.as_ref()));
                    }
                }
        None
    }
    match (extract_trig_sq(a), extract_trig_sq(b)) {
        (Some(("sin", u1)), Some(("cos", u2))) | (Some(("cos", u1)), Some(("sin", u2))) => {
            u1 == u2
        }
        _ => false,
    }
}

/// Detect computed floating-point approximations (e.g. `0.7071067811865476`) so symbolic
/// simplification never converts them into huge 17-digit rational fractions.
fn contains_approx_float(expr: &Expr) -> bool {
    match expr {
        Expr::Num(v) => {
            v.is_finite()
                && v.fract() != 0.0
                && crate::rational::Rational::from_f64_exact(*v).is_none_or(|r| r.den > 1_000_000)
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => {
            contains_approx_float(a)
        }
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b)
        | Expr::Compare(a, _, b) => contains_approx_float(a) || contains_approx_float(b),
        Expr::CallMulti(_, args) => args.iter().any(contains_approx_float),
        Expr::Index(base, idxs) => {
            contains_approx_float(base) || idxs.iter().any(contains_approx_float)
        }
        Expr::Piecewise(branches) => branches.iter().any(|(v, _)| contains_approx_float(v)),
        _ => false,
    }
}

/// If `expr` has a manifestly negative sign (`-u`, `-c`, `(-c)*u`), return `Some(positive_inner)`.
fn strip_leading_neg(expr: &Expr) -> Option<Expr> {
    match expr {
        Expr::Neg(inner) => Some(inner.as_ref().clone()),
        Expr::Num(v) if *v < 0.0 => Some(Expr::Num(-v)),
        Expr::Mul(a, b) => {
            if let Expr::Num(v) = a.as_ref()
                && *v < 0.0
            {
                if (*v + 1.0).abs() < 1e-14 {
                    return Some(b.as_ref().clone());
                }
                return Some(Expr::Mul(Box::new(Expr::Num(-v)), b.clone()));
            }
            if let Expr::Neg(inner) = a.as_ref() {
                return Some(Expr::Mul(inner.clone(), b.clone()));
            }
            None
        }
        _ => None,
    }
}

/// Apply even/odd function parity on manifestly negated arguments (e.g. `cos(-2x) -> cos(2x)`).
fn simplify_call_parity(name: &str, arg: Expr) -> Expr {
    if let Some(pos) = strip_leading_neg(&arg) {
        match name {
            "cos" | "cosh" | "sec" | "sech" | "abs" | "sinc" | "rect" | "delta" | "dirac"
            | "dirac_delta" => {
                return Expr::Call(name.to_string(), Box::new(pos));
            }
            "sin" | "tan" | "cot" | "csc" | "sinh" | "tanh" | "coth" | "csch" | "arcsin"
            | "arctan" | "asinh" | "atanh" | "erf" | "erfi" => {
                return Expr::Neg(Box::new(Expr::Call(name.to_string(), Box::new(pos))));
            }
            _ => {}
        }
    }
    Expr::Call(name.to_string(), Box::new(arg))
}

/// Readability-preserving division simplifications that NEVER erase domain holes:
/// 1. Rationalize constant integer square-root denominators (`2/(2*sqrt(2)) -> sqrt(2)/2`, `1/sqrt(2) -> sqrt(2)/2`).
/// 2. Cancel common nonzero constant content from univariate polynomial fractions (`2x/(2x+2) -> x/(x+1)`).
fn simplify_div_readability(num: &Expr, den: &Expr) -> Option<Expr> {
    // 1. Constant square-root denominator rationalization: c / (k * sqrt(n))
    fn extract_const_int_sqrt(e: &Expr) -> Option<(i128, i128)> {
        let as_int = |x: f64| -> Option<i128> {
            if x.is_finite() && x.fract() == 0.0 && x.abs() < 1e9 {
                Some(x.round() as i128)
            } else {
                None
            }
        };
        match e {
            Expr::Call(name, arg) if name == "sqrt" => {
                if let Expr::Num(n) = arg.as_ref()
                    && let Some(ni) = as_int(*n)
                    && ni >= 2
                {
                    return Some((1, ni));
                }
                None
            }
            Expr::Mul(a, b) => {
                if let Expr::Num(k) = a.as_ref()
                    && let Some(ki) = as_int(*k)
                    && ki != 0
                    && let Some((k2, n)) = extract_const_int_sqrt(b)
                {
                    return Some((ki.checked_mul(k2)?, n));
                }
                if let Expr::Num(k) = b.as_ref()
                    && let Some(ki) = as_int(*k)
                    && ki != 0
                    && let Some((k2, n)) = extract_const_int_sqrt(a)
                {
                    return Some((ki.checked_mul(k2)?, n));
                }
                None
            }
            Expr::Neg(inner) => {
                let (k, n) = extract_const_int_sqrt(inner)?;
                Some((k.checked_neg()?, n))
            }
            _ => None,
        }
    }

    if let Some((k, n)) = extract_const_int_sqrt(den) {
        let as_int = |x: f64| -> Option<i128> {
            if x.is_finite() && x.fract() == 0.0 && x.abs() < 1e9 {
                Some(x.round() as i128)
            } else {
                None
            }
        };
        let (c_int, rest): (i128, Option<Expr>) = match num {
            Expr::Num(c) => (as_int(*c)?, None),
            Expr::Neg(inner) => match inner.as_ref() {
                Expr::Num(c) => (as_int(*c)?.checked_neg()?, None),
                other => (-1, Some(other.clone())),
            },
            Expr::Mul(a, b) => match (a.as_ref(), b.as_ref()) {
                (Expr::Num(c), other) => (as_int(*c)?, Some(other.clone())),
                (other, Expr::Num(c)) => (as_int(*c)?, Some(other.clone())),
                _ => (1, Some(num.clone())),
            },
            other => (1, Some(other.clone())),
        };
        if c_int != 0 {
            // c_int * rest / (k * sqrt(n)) = (c_int / (k * n)) * sqrt(n) * rest
            let (s_out, rem_rad) = crate::poly::simplify_radical_int(n).unwrap_or((1, n));
            let kn = k.checked_mul(n)?;
            let frac = crate::rational::Rational::new(c_int.checked_mul(s_out)?, kn)?;
            let sqrt_part = if rem_rad == 1 {
                None
            } else {
                Some(Expr::Call("sqrt".into(), Box::new(Expr::Num(rem_rad as f64))))
            };
            let abs_num = frac.num.unsigned_abs() as i128;
            let mut factors: Vec<Expr> = Vec::new();
            if abs_num != 1 || (sqrt_part.is_none() && rest.is_none()) {
                factors.push(Expr::Num(abs_num as f64));
            }
            if let Some(sp) = sqrt_part {
                factors.push(sp);
            }
            if let Some(r) = rest {
                factors.push(r);
            }
            let numer = factors
                .into_iter()
                .reduce(|a, b| Expr::Mul(Box::new(a), Box::new(b)))
                .unwrap_or(Expr::Num(1.0));
            let mag = if frac.den == 1 {
                numer
            } else {
                Expr::Div(Box::new(numer), Box::new(Expr::Num(frac.den as f64)))
            };
            return Some(if frac.num < 0 {
                Expr::Neg(Box::new(mag))
            } else {
                mag
            });
        }
    }

    // 2. Cancel nonzero constant content between univariate polynomials (never cancels variable factors!)
    if !contains_approx_float(num) && !contains_approx_float(den) {
        let mut vars = BTreeSet::new();
        collect_vars(num, &mut vars);
        collect_vars(den, &mut vars);
        if vars.len() == 1 {
            let var = vars.iter().next().unwrap();
            if let (Some(p), Some(q)) = (
                crate::poly::UniPoly::from_expr(num, var),
                crate::poly::UniPoly::from_expr(den, var),
            ) && !q.is_zero()
                && q.degree() >= 1
            {
                let lc = q.leading_coeff();
                // Compute LCM of all denominators and GCD of all numerators across p and q
                let mut lcm_den: i128 = 1;
                for c in p.coeffs.iter().chain(q.coeffs.iter()) {
                    if !c.is_zero() {
                        let g = gcd_i128(lcm_den, c.den);
                        lcm_den = (lcm_den / g).checked_mul(c.den)?;
                    }
                }
                let mut gcd_num: i128 = 0;
                for c in p.coeffs.iter().chain(q.coeffs.iter()) {
                    if !c.is_zero() {
                        let scaled = c.num.checked_mul(lcm_den / c.den)?.abs();
                        gcd_num = if gcd_num == 0 { scaled } else { gcd_i128(gcd_num, scaled) };
                    }
                }
                if gcd_num > 0 {
                    let sign = if lc.num < 0 { -1 } else { 1 };
                    let factor = crate::rational::Rational::new(sign * lcm_den, gcd_num)?;
                    if factor != crate::rational::Rational::from_int(1) {
                        let p2 = p.scale(factor)?;
                        let q2 = q.scale(factor)?;
                        return Some(Expr::Div(
                            Box::new(p2.to_expr(var)),
                            Box::new(q2.to_expr(var)),
                        ));
                    }
                }
            }
        }
    }

    None
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.max(1)
}

/// Flatten Add/Sub chains, combine pure numeric constants (`2*exp(x) + 1 - 1 -> 2*exp(x)`),
/// and cancel identical opposite terms when allowed.
fn simplify_add_sub_safe(expr: Expr, ctx: &crate::AssumptionContext) -> Expr {
    simplify_add_sub_inner(expr, Some(ctx))
}

fn simplify_add_sub_algebraic(expr: Expr) -> Expr {
    simplify_add_sub_inner(expr, None)
}

fn simplify_add_sub_inner(expr: Expr, domain_ctx: Option<&crate::AssumptionContext>) -> Expr {
    fn collect_terms(e: Expr, positive: bool, out: &mut Vec<(bool, Expr)>) {
        match e {
            Expr::Add(a, b) => {
                collect_terms(*a, positive, out);
                collect_terms(*b, positive, out);
            }
            Expr::Sub(a, b) => {
                collect_terms(*a, positive, out);
                collect_terms(*b, !positive, out);
            }
            Expr::Neg(inner) => collect_terms(*inner, !positive, out),
            other => out.push((positive, other)),
        }
    }

    let mut raw_terms = Vec::new();
    collect_terms(expr, true, &mut raw_terms);

    let mut num_sum = 0.0_f64;
    let mut kept: Vec<(bool, Expr)> = Vec::new();
    for (pos, term) in raw_terms {
        if let Expr::Num(v) = term
            && v.is_finite()
        {
            if pos {
                num_sum += v;
            } else {
                num_sum -= v;
            }
            continue;
        }
        // Cancel exact opposite terms when safe (algebraic mode or constant/total term)
        let can_cancel = domain_ctx.is_none() || matches!(&term, Expr::Var(_) | Expr::ExactInt(_));
        if can_cancel
            && let Some(idx) = kept.iter().position(|(p, t)| *p != pos && t == &term)
        {
            kept.remove(idx);
            continue;
        }
        kept.push((pos, term));
    }

    if num_sum.abs() > 1e-15 {
        if num_sum > 0.0 {
            kept.push((true, Expr::Num(num_sum)));
        } else {
            kept.push((false, Expr::Num(-num_sum)));
        }
    }

    if kept.is_empty() {
        return Expr::Num(0.0);
    }

    let mut iter = kept.into_iter();
    let (first_pos, first_term) = iter.next().unwrap();
    let mut acc = if first_pos {
        first_term
    } else {
        match first_term {
            Expr::Num(v) => Expr::Num(-v),
            Expr::Neg(inner) => *inner,
            other => Expr::Neg(Box::new(other)),
        }
    };
    for (pos, term) in iter {
        if pos {
            acc = Expr::Add(Box::new(acc), Box::new(term));
        } else {
            acc = Expr::Sub(Box::new(acc), Box::new(term));
        }
    }
    acc
}

/// Symbolic differentiation `d/d(var)` with automatic simplification.
pub fn differentiate(expr: &Expr, var: &str) -> Result<Expr, String> {
    let run = || diff_raw(expr, var).map(|raw| simplify(&raw));
    if needs_big_stack(expr) { crate::calculus::big_stack(run) } else { run() }
}

fn chain_mul(outer: Expr, du: Expr) -> Expr {
    match (outer, du) {
        (_, Expr::Num(0.0)) | (Expr::Num(0.0), _) => Expr::Num(0.0),
        (o, Expr::Num(1.0)) => o,
        (o, Expr::Num(-1.0)) => Expr::Neg(Box::new(o)),
        (Expr::Num(1.0), d) => d,
        (Expr::Num(-1.0), d) => Expr::Neg(Box::new(d)),
        (Expr::Div(num, den), d) if matches!(num.as_ref(), Expr::Num(1.0)) => {
            Expr::Div(Box::new(d), den)
        }
        (Expr::Neg(inner), d) => match *inner {
            Expr::Div(num, den) if matches!(num.as_ref(), Expr::Num(1.0)) => {
                Expr::Neg(Box::new(Expr::Div(Box::new(d), den)))
            }
            other => Expr::Neg(Box::new(chain_mul(other, d))),
        },
        (o, d) => Expr::Mul(Box::new(o), Box::new(d)),
    }
}

fn sum_exprs(terms: Vec<Expr>) -> Expr {
    let mut iter = terms
        .into_iter()
        .filter(|t| !matches!(t, Expr::Num(v) if *v == 0.0));
    let Some(first) = iter.next() else {
        return Expr::Num(0.0);
    };
    iter.fold(first, |acc, t| match t {
        Expr::Neg(inner) => Expr::Sub(Box::new(acc), inner),
        other => Expr::Add(Box::new(acc), Box::new(other)),
    })
}

/// Multivariable chain rule: `sum_i (∂f/∂a_i) * a_i'`, skipping arguments independent of `var`.
fn multivar_chain<F>(args: &[Expr], var: &str, mut partial: F) -> Result<Expr, String>
where
    F: FnMut(usize) -> Result<Expr, String>,
{
    let mut terms = Vec::new();
    for (i, arg) in args.iter().enumerate() {
        if !contains_var(arg, var) {
            continue;
        }
        let da = simplify(&diff_raw(arg, var)?);
        if matches!(da, Expr::Num(0.0)) {
            continue;
        }
        let p = partial(i)?;
        terms.push(chain_mul(p, da));
    }
    Ok(sum_exprs(terms))
}

fn diff_bessel(kind: &str, n: &Expr, u: &Expr, var: &str) -> Result<Expr, String> {
    if contains_var(n, var) {
        return Err("Bessel fonksiyonunun mertebe parametresine göre türevi desteklenmiyor".into());
    }
    let du = diff_raw(u, var)?;
    if matches!(du, Expr::Num(0.0)) && !contains_var(u, var) {
        return Ok(Expr::Num(0.0));
    }
    let n_simp = simplify(n);
    let canon = match kind {
        "bessel_j" | "besselj" | "J" => "bessel_j",
        "bessel_y" | "bessely" | "Y" => "bessel_y",
        "bessel_i" | "besseli" | "I" => "bessel_i",
        "bessel_k" | "besselk" | "K" => "bessel_k",
        _ => return Err(format!("`{}` fonksiyonunun sembolik türevi desteklenmiyor", kind)),
    };
    let outer = if matches!(n_simp, Expr::Num(v) if v == 0.0) {
        let f1 = Expr::CallMulti(canon.into(), vec![Expr::Num(1.0), u.clone()]);
        match canon {
            "bessel_i" => f1,
            _ => Expr::Neg(Box::new(f1)),
        }
    } else {
        let nm1 = simplify(&Expr::Sub(Box::new(n_simp.clone()), Box::new(Expr::Num(1.0))));
        let np1 = simplify(&Expr::Add(Box::new(n_simp), Box::new(Expr::Num(1.0))));
        let fm = Expr::CallMulti(canon.into(), vec![nm1, u.clone()]);
        let fp = Expr::CallMulti(canon.into(), vec![np1, u.clone()]);
        match canon {
            "bessel_j" | "bessel_y" => Expr::Div(
                Box::new(Expr::Sub(Box::new(fm), Box::new(fp))),
                Box::new(Expr::Num(2.0)),
            ),
            "bessel_i" => Expr::Div(
                Box::new(Expr::Add(Box::new(fm), Box::new(fp))),
                Box::new(Expr::Num(2.0)),
            ),
            "bessel_k" => Expr::Neg(Box::new(Expr::Div(
                Box::new(Expr::Add(Box::new(fm), Box::new(fp))),
                Box::new(Expr::Num(2.0)),
            ))),
            _ => unreachable!(),
        }
    };
    Ok(chain_mul(outer, du))
}

fn diff_lambertw_expr(w_expr: Expr, u: &Expr, var: &str) -> Result<Expr, String> {
    let du = diff_raw(u, var)?;
    if matches!(du, Expr::Num(0.0)) && !contains_var(u, var) {
        return Ok(Expr::Num(0.0));
    }
    let outer = Expr::Div(
        Box::new(w_expr.clone()),
        Box::new(Expr::Mul(
            Box::new(u.clone()),
            Box::new(Expr::Add(Box::new(Expr::Num(1.0)), Box::new(w_expr))),
        )),
    );
    Ok(chain_mul(outer, du))
}

fn diff_call_multi(name: &str, args: &[Expr], var: &str) -> Result<Expr, String> {
    if let Some((x, rest)) = args.split_last()
        && let Some(outer) = crate::hypergeometric::derivative(name, args)
    {
        if rest.iter().any(|p| contains_var(p, var)) {
            return Err(format!("`{name}` fonksiyonunun parametresine göre türevi desteklenmiyor"));
        }
        return Ok(chain_mul(simplify(&outer), diff_raw(x, var)?));
    }
    match (name, args) {
        ("atan2", [y, x]) => {
            if !contains_var(y, var) && !contains_var(x, var) {
                return Ok(Expr::Num(0.0));
            }
            let dy = diff_raw(y, var)?;
            let dx = diff_raw(x, var)?;
            let denom = Expr::Add(
                Box::new(Expr::Pow(Box::new(x.clone()), Box::new(Expr::Num(2.0)))),
                Box::new(Expr::Pow(Box::new(y.clone()), Box::new(Expr::Num(2.0)))),
            );
            let t1 = if contains_var(y, var) {
                chain_mul(x.clone(), dy)
            } else {
                Expr::Num(0.0)
            };
            let t2 = if contains_var(x, var) {
                Expr::Neg(Box::new(chain_mul(y.clone(), dx)))
            } else {
                Expr::Num(0.0)
            };
            let num = sum_exprs(vec![t1, t2]);
            if matches!(num, Expr::Num(0.0)) {
                Ok(Expr::Num(0.0))
            } else {
                Ok(Expr::Div(Box::new(num), Box::new(denom)))
            }
        }
        ("hypot", list) if !list.is_empty() => {
            if list.len() == 1 {
                return diff_raw(&Expr::Abs(Box::new(list[0].clone())), var);
            }
            if !list.iter().any(|a| contains_var(a, var)) {
                return Ok(Expr::Num(0.0));
            }
            let mut num_terms = Vec::new();
            for a in list {
                if !contains_var(a, var) {
                    continue;
                }
                let da = diff_raw(a, var)?;
                num_terms.push(chain_mul(a.clone(), da));
            }
            let num = sum_exprs(num_terms);
            if matches!(num, Expr::Num(0.0)) {
                Ok(Expr::Num(0.0))
            } else {
                Ok(Expr::Div(
                    Box::new(num),
                    Box::new(Expr::CallMulti("hypot".into(), list.to_vec())),
                ))
            }
        }
        ("log", [u, b]) => {
            if !contains_var(b, var) {
                let du = diff_raw(u, var)?;
                if matches!(du, Expr::Num(0.0)) && !contains_var(u, var) {
                    return Ok(Expr::Num(0.0));
                }
                let outer = Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(u.clone()),
                        Box::new(Expr::Call("ln".into(), Box::new(b.clone()))),
                    )),
                );
                Ok(chain_mul(outer, du))
            } else {
                let ratio = Expr::Div(
                    Box::new(Expr::Call("ln".into(), Box::new(u.clone()))),
                    Box::new(Expr::Call("ln".into(), Box::new(b.clone()))),
                );
                diff_raw(&ratio, var)
            }
        }
        ("pow", [a, b]) => diff_raw(&Expr::Pow(Box::new(a.clone()), Box::new(b.clone())), var),
        ("root" | "nthroot", [n, x]) => {
            let exp = Expr::Div(Box::new(Expr::Num(1.0)), Box::new(n.clone()));
            diff_raw(&Expr::Pow(Box::new(x.clone()), Box::new(exp)), var)
        }
        ("min" | "max", list) if !list.is_empty() => {
            if list.len() == 1 {
                return diff_raw(&list[0], var);
            }
            let cmp_op = if name == "min" { CmpOp::Le } else { CmpOp::Ge };
            let mut branches = Vec::with_capacity(list.len());
            for (i, a) in list.iter().enumerate() {
                let da = diff_raw(a, var)?;
                let cond = if i + 1 == list.len() {
                    Condition::Always
                } else {
                    let mut conds = list
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| j != i)
                        .map(|(_, b)| {
                            Condition::Compare(Box::new(a.clone()), cmp_op, Box::new(b.clone()))
                        });
                    let first = conds.next().unwrap();
                    conds.fold(first, |acc, c| Condition::And(Box::new(acc), Box::new(c)))
                };
                branches.push((da, cond));
            }
            Ok(Expr::Piecewise(branches))
        }
        ("clamp", [x, lo, hi]) => {
            let d_lo = diff_raw(lo, var)?;
            let d_hi = diff_raw(hi, var)?;
            let d_x = diff_raw(x, var)?;
            Ok(Expr::Piecewise(vec![
                (d_lo, Condition::Compare(Box::new(x.clone()), CmpOp::Lt, Box::new(lo.clone()))),
                (d_hi, Condition::Compare(Box::new(x.clone()), CmpOp::Gt, Box::new(hi.clone()))),
                (d_x, Condition::Always),
            ]))
        }
        ("beta" | "Beta", [a, b]) => {
            let beta_ab = Expr::CallMulti("beta".into(), vec![a.clone(), b.clone()]);
            let psi_ab = Expr::Call(
                "digamma".into(),
                Box::new(Expr::Add(Box::new(a.clone()), Box::new(b.clone()))),
            );
            multivar_chain(args, var, |idx| {
                let arg = if idx == 0 { a } else { b };
                let diff_psi = Expr::Sub(
                    Box::new(Expr::Call("digamma".into(), Box::new(arg.clone()))),
                    Box::new(psi_ab.clone()),
                );
                Ok(Expr::Mul(Box::new(beta_ab.clone()), Box::new(diff_psi)))
            })
        }
        ("bessel_j" | "besselj" | "J"
        | "bessel_y" | "bessely" | "Y"
        | "bessel_i" | "besseli" | "I"
        | "bessel_k" | "besselk" | "K", [n, u]) => diff_bessel(name, n, u, var),
        ("lambertw" | "W", [k, u]) => {
            if contains_var(k, var) {
                return Err(
                    "Lambert W fonksiyonunun dal indeksine göre türevi desteklenmiyor".into(),
                );
            }
            let w_expr = Expr::CallMulti("lambertw".into(), vec![k.clone(), u.clone()]);
            diff_lambertw_expr(w_expr, u, var)
        }
        ("polygamma", [n, u]) => {
            if contains_var(n, var) {
                return Err(
                    "Poligamma fonksiyonunun mertebe parametresine göre türevi desteklenmiyor"
                        .into(),
                );
            }
            let du = diff_raw(u, var)?;
            if matches!(du, Expr::Num(0.0)) && !contains_var(u, var) {
                return Ok(Expr::Num(0.0));
            }
            let np1 = simplify(&Expr::Add(Box::new(n.clone()), Box::new(Expr::Num(1.0))));
            let outer = Expr::CallMulti("polygamma".into(), vec![np1, u.clone()]);
            Ok(chain_mul(outer, du))
        }
        ("EllipticF" | "ellipticF" | "EllipticE" | "ellipticE" | "sn" | "cn" | "dn", [u, m]) => {
            diff_elliptic(name, u, m, var)
        }
        ("EllipticPi" | "ellipticPi", [n, u, m]) => {
            if contains_var(n, var) || contains_var(m, var) {
                return Err("Üçüncü tür eliptik integralin yalnız açıya göre türevi destekleniyor".into());
            }
            let sin2 = Expr::Pow(Box::new(Expr::Call("sin".into(), Box::new(u.clone()))), Box::new(Expr::Num(2.0)));
            let rest = |c: &Expr| Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(Expr::Mul(Box::new(c.clone()), Box::new(sin2.clone()))));
            let den = Expr::Mul(Box::new(rest(n)), Box::new(Expr::Call("sqrt".into(), Box::new(rest(m)))));
            Ok(chain_mul(Expr::Div(Box::new(Expr::Num(1.0)), Box::new(den)), diff_raw(u, var)?))
        }
        ("polylog" | "Li", [s, u]) => {
            if contains_var(s, var) {
                return Err(
                    "Polilogaritma fonksiyonunun mertebe parametresine göre türevi desteklenmiyor"
                        .into(),
                );
            }
            let du = diff_raw(u, var)?;
            if matches!(du, Expr::Num(0.0)) && !contains_var(u, var) {
                return Ok(Expr::Num(0.0));
            }
            let sm1 = simplify(&Expr::Sub(Box::new(s.clone()), Box::new(Expr::Num(1.0))));
            let outer = Expr::Div(
                Box::new(Expr::CallMulti("polylog".into(), vec![sm1, u.clone()])),
                Box::new(u.clone()),
            );
            Ok(chain_mul(outer, du))
        }
        ("mod" | "bmod", [a, b]) => {
            // Away from jump discontinuities where a/b ∈ ℤ, d/dx floor(a/b) = 0
            // (distributional Dirac deltas are not represented in the AST).
            let da = diff_raw(a, var)?;
            if !contains_var(b, var) {
                return Ok(da);
            }
            let db = diff_raw(b, var)?;
            let q = Expr::Call(
                "floor".into(),
                Box::new(Expr::Div(Box::new(a.clone()), Box::new(b.clone()))),
            );
            let sub_term = chain_mul(q, db);
            Ok(sum_exprs(vec![da, Expr::Neg(Box::new(sub_term))]))
        }
        ("div" | "floordiv", [_, _]) => {
            // Piecewise-constant away from jumps (distributional deltas not represented).
            Ok(Expr::Num(0.0))
        }
        ("normal_pdf", [x, mu, sigma]) => {
            let pdf = Expr::CallMulti("normal_pdf".into(), vec![x.clone(), mu.clone(), sigma.clone()]);
            let diff = Expr::Sub(Box::new(x.clone()), Box::new(mu.clone()));
            let sigma2 = Expr::Pow(Box::new(sigma.clone()), Box::new(Expr::Num(2.0)));
            let sigma3 = Expr::Pow(Box::new(sigma.clone()), Box::new(Expr::Num(3.0)));
            multivar_chain(args, var, |idx| match idx {
                0 => Ok(Expr::Neg(Box::new(Expr::Mul(
                    Box::new(Expr::Div(Box::new(diff.clone()), Box::new(sigma2.clone()))),
                    Box::new(pdf.clone()),
                )))),
                1 => Ok(Expr::Mul(
                    Box::new(Expr::Div(Box::new(diff.clone()), Box::new(sigma2.clone()))),
                    Box::new(pdf.clone()),
                )),
                2 => {
                    let num = Expr::Sub(
                        Box::new(Expr::Pow(Box::new(diff.clone()), Box::new(Expr::Num(2.0)))),
                        Box::new(sigma2.clone()),
                    );
                    Ok(Expr::Mul(
                        Box::new(Expr::Div(Box::new(num), Box::new(sigma3.clone()))),
                        Box::new(pdf.clone()),
                    ))
                }
                _ => unreachable!(),
            })
        }
        ("normal_cdf", [x, mu, sigma]) => {
            let pdf = Expr::CallMulti("normal_pdf".into(), vec![x.clone(), mu.clone(), sigma.clone()]);
            let diff = Expr::Sub(Box::new(x.clone()), Box::new(mu.clone()));
            multivar_chain(args, var, |idx| match idx {
                0 => Ok(pdf.clone()),
                1 => Ok(Expr::Neg(Box::new(pdf.clone()))),
                2 => Ok(Expr::Neg(Box::new(Expr::Mul(
                    Box::new(Expr::Div(Box::new(diff.clone()), Box::new(sigma.clone()))),
                    Box::new(pdf.clone()),
                )))),
                _ => unreachable!(),
            })
        }
        ("normal_quantile", [p, mu, sigma]) => {
            let q = Expr::CallMulti(
                "normal_quantile".into(),
                vec![p.clone(), mu.clone(), sigma.clone()],
            );
            let q_std = Expr::Call("normal_quantile".into(), Box::new(p.clone()));
            let pdf_at_q = Expr::CallMulti("normal_pdf".into(), vec![q, mu.clone(), sigma.clone()]);
            multivar_chain(args, var, |idx| match idx {
                0 => Ok(Expr::Div(Box::new(Expr::Num(1.0)), Box::new(pdf_at_q.clone()))),
                1 => Ok(Expr::Num(1.0)),
                2 => Ok(q_std.clone()),
                _ => unreachable!(),
            })
        }
        ("binomial" | "nCr" | "ncr" | "choose" | "binom", [n, k]) => {
            let binom = Expr::CallMulti("binomial".into(), vec![n.clone(), k.clone()]);
            let np1 = Expr::Add(Box::new(n.clone()), Box::new(Expr::Num(1.0)));
            let kp1 = Expr::Add(Box::new(k.clone()), Box::new(Expr::Num(1.0)));
            let nmkp1 = Expr::Add(
                Box::new(Expr::Sub(Box::new(n.clone()), Box::new(k.clone()))),
                Box::new(Expr::Num(1.0)),
            );
            let psi_np1 = Expr::Call("digamma".into(), Box::new(np1));
            let psi_kp1 = Expr::Call("digamma".into(), Box::new(kp1));
            let psi_nmkp1 = Expr::Call("digamma".into(), Box::new(nmkp1));
            multivar_chain(args, var, |idx| match idx {
                0 => Ok(Expr::Mul(
                    Box::new(binom.clone()),
                    Box::new(Expr::Sub(Box::new(psi_np1.clone()), Box::new(psi_nmkp1.clone()))),
                )),
                1 => Ok(Expr::Mul(
                    Box::new(binom.clone()),
                    Box::new(Expr::Sub(Box::new(psi_nmkp1.clone()), Box::new(psi_kp1.clone()))),
                )),
                _ => unreachable!(),
            })
        }
        _ => Err(format!(
            "`{}` çok argümanlı fonksiyonunun sembolik türevi desteklenmiyor",
            name
        )),
    }
}

fn diff_raw(expr: &Expr, var: &str) -> Result<Expr, String> {
    match expr {
        Expr::Num(_) | Expr::ExactInt(_) => Ok(Expr::Num(0.0)),
        Expr::Var(v) => Ok(Expr::Num(if v == var { 1.0 } else { 0.0 })),
        Expr::Neg(a) => Ok(Expr::Neg(Box::new(diff_raw(a, var)?))),
        Expr::Add(a, b) => Ok(Expr::Add(
            Box::new(diff_raw(a, var)?),
            Box::new(diff_raw(b, var)?),
        )),
        Expr::Sub(a, b) => Ok(Expr::Sub(
            Box::new(diff_raw(a, var)?),
            Box::new(diff_raw(b, var)?),
        )),
        Expr::Mul(u, v) => {
            let u_has = contains_var(u, var);
            let v_has = contains_var(v, var);
            match (u_has, v_has) {
                (false, false) => Ok(Expr::Num(0.0)),
                (false, true) => Ok(Expr::Mul(u.clone(), Box::new(diff_raw(v, var)?))),
                (true, false) => Ok(Expr::Mul(Box::new(diff_raw(u, var)?), v.clone())),
                (true, true) => {
                    let du = diff_raw(u, var)?;
                    let dv = diff_raw(v, var)?;
                    Ok(Expr::Add(
                        Box::new(Expr::Mul(Box::new(du), v.clone())),
                        Box::new(Expr::Mul(u.clone(), Box::new(dv))),
                    ))
                }
            }
        }
        Expr::Div(u, v) => {
            let u_has = contains_var(u, var);
            let v_has = contains_var(v, var);
            match (u_has, v_has) {
                (false, false) => Ok(Expr::Num(0.0)),
                (true, false) => Ok(Expr::Div(Box::new(diff_raw(u, var)?), v.clone())),
                (false, true) => {
                    let dv = diff_raw(v, var)?;
                    let num = Expr::Neg(Box::new(chain_mul((**u).clone(), dv)));
                    let den = Expr::Pow(v.clone(), Box::new(Expr::Num(2.0)));
                    Ok(Expr::Div(Box::new(num), Box::new(den)))
                }
                (true, true) => {
                    let du = diff_raw(u, var)?;
                    let dv = diff_raw(v, var)?;
                    let num = Expr::Sub(
                        Box::new(Expr::Mul(Box::new(du), v.clone())),
                        Box::new(Expr::Mul(u.clone(), Box::new(dv))),
                    );
                    let den = Expr::Pow(v.clone(), Box::new(Expr::Num(2.0)));
                    Ok(Expr::Div(Box::new(num), Box::new(den)))
                }
            }
        }
        Expr::Pow(u, n) => {
            // If exponent is constant: n * u^(n-1) * u'
            if !contains_var(n, var) {
                if matches!(n.as_ref(), Expr::Num(0.0)) || !contains_var(u, var) {
                    return Ok(Expr::Num(0.0));
                }
                let du = diff_raw(u, var)?;
                let n_minus_1 = simplify(&Expr::Sub(n.clone(), Box::new(Expr::Num(1.0))));
                let outer = Expr::Mul(
                    n.clone(),
                    Box::new(Expr::Pow(u.clone(), Box::new(n_minus_1))),
                );
                Ok(chain_mul(outer, du))
            } else if !contains_var(u, var) {
                // a^v -> a^v * ln(a) * v'
                let dv = diff_raw(n, var)?;
                let ln_u = if matches!(u.as_ref(), Expr::Var(s) if s == "e") {
                    Expr::Num(1.0)
                } else {
                    Expr::Call("ln".into(), u.clone())
                };
                let outer = Expr::Mul(Box::new(expr.clone()), Box::new(ln_u));
                Ok(chain_mul(outer, dv))
            } else {
                // General u^v = exp(v * ln(u)) -> u^v * (v' ln(u) + v * u'/u)
                let du = diff_raw(u, var)?;
                let dv = diff_raw(n, var)?;
                let term1 = Expr::Mul(Box::new(dv), Box::new(Expr::Call("ln".into(), u.clone())));
                // The retained ln(u) still enforces u > 0.
                let term2 = if n == u { du } else {
                    Expr::Mul(n.clone(), Box::new(Expr::Div(Box::new(du), u.clone())))
                };
                Ok(Expr::Mul(
                    Box::new(expr.clone()),
                    Box::new(Expr::Add(Box::new(term1), Box::new(term2))),
                ))
            }
        }
        Expr::Call(name, u) => {
            // Piecewise-constant / step-like functions: distributional Dirac deltas are not
            // represented in the AST; derivative is 0 valid away from jump discontinuities.
            if matches!(
                name.as_str(),
                "sign" | "sgn" | "heaviside" | "step" | "unit_step" | "H" | "floor" | "ceil" | "round" | "rect"
            ) {
                return Ok(Expr::Num(0.0));
            }
            if matches!(name.as_str(), "delta" | "dirac" | "dirac_delta") && !contains_var(u, var) {
                return Ok(Expr::Num(0.0));
            }
            if name == "zeta" {
                return Err("Riemann zeta fonksiyonunun sembolik türevi desteklenmiyor".into());
            }
            if name == "abs" || name == "hypot" {
                return diff_raw(&Expr::Abs(u.clone()), var);
            }
            if name == "min" || name == "max" {
                return diff_raw(u, var);
            }
            let du = diff_raw(u, var)?;
            let u2 = || Expr::Pow(u.clone(), Box::new(Expr::Num(2.0)));
            let outer = match name.as_str() {
                // Elementary trig & reciprocal trig
                "sin" => Expr::Call("cos".into(), u.clone()),
                "cos" => Expr::Neg(Box::new(Expr::Call("sin".into(), u.clone()))),
                "tan" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Call("cos".into(), u.clone())),
                        Box::new(Expr::Num(2.0)),
                    )),
                ),
                "cot" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Call("sin".into(), u.clone())),
                        Box::new(Expr::Num(2.0)),
                    )),
                ))),
                "sec" => Expr::Mul(Box::new(expr.clone()), Box::new(Expr::Call("tan".into(), u.clone()))),
                "csc" => Expr::Neg(Box::new(Expr::Mul(
                    Box::new(expr.clone()),
                    Box::new(Expr::Call("cot".into(), u.clone())),
                ))),

                // Inverse trig & inverse reciprocal trig (+ aliases)
                "arcsin" | "asin" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call(
                        "sqrt".into(),
                        Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                    )),
                ),
                "arccos" | "acos" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call(
                        "sqrt".into(),
                        Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                    )),
                ))),
                "arctan" | "atan" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Add(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                ),
                "acot" | "arccot" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Add(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                ))),
                "asec" | "arcsec" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Abs(u.clone())),
                        Box::new(Expr::Call(
                            "sqrt".into(),
                            Box::new(Expr::Sub(Box::new(u2()), Box::new(Expr::Num(1.0)))),
                        )),
                    )),
                ),
                "acsc" | "arccsc" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Abs(u.clone())),
                        Box::new(Expr::Call(
                            "sqrt".into(),
                            Box::new(Expr::Sub(Box::new(u2()), Box::new(Expr::Num(1.0)))),
                        )),
                    )),
                ))),

                // Hyperbolic & reciprocal hyperbolic
                "sinh" => Expr::Call("cosh".into(), u.clone()),
                "cosh" => Expr::Call("sinh".into(), u.clone()),
                "tanh" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Call("cosh".into(), u.clone())),
                        Box::new(Expr::Num(2.0)),
                    )),
                ),
                "coth" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Call("sinh".into(), u.clone())),
                        Box::new(Expr::Num(2.0)),
                    )),
                ))),
                "sech" => Expr::Neg(Box::new(Expr::Mul(
                    Box::new(Expr::Call("sech".into(), u.clone())),
                    Box::new(Expr::Call("tanh".into(), u.clone())),
                ))),
                "csch" => Expr::Neg(Box::new(Expr::Mul(
                    Box::new(Expr::Call("csch".into(), u.clone())),
                    Box::new(Expr::Call("coth".into(), u.clone())),
                ))),

                // Inverse hyperbolic & inverse reciprocal hyperbolic (+ aliases)
                "asinh" | "arsinh" | "arcsinh" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call(
                        "sqrt".into(),
                        Box::new(Expr::Add(Box::new(u2()), Box::new(Expr::Num(1.0)))),
                    )),
                ),
                "acosh" | "arcosh" | "arccosh" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call(
                        "sqrt".into(),
                        Box::new(Expr::Sub(Box::new(u2()), Box::new(Expr::Num(1.0)))),
                    )),
                ),
                "atanh" | "artanh" | "arctanh" | "acoth" | "arcoth" | "arccoth" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                ),
                "asech" | "arsech" | "arcsech" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        u.clone(),
                        Box::new(Expr::Call(
                            "sqrt".into(),
                            Box::new(Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                        )),
                    )),
                ))),
                "acsch" | "arcsch" | "arccsch" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Abs(u.clone())),
                        Box::new(Expr::Call(
                            "sqrt".into(),
                            Box::new(Expr::Add(Box::new(Expr::Num(1.0)), Box::new(u2()))),
                        )),
                    )),
                ))),

                // Exponentials, logarithms, roots
                "exp" | "expm1" => Expr::Call("exp".into(), u.clone()),
                "softplus" => Expr::Call("logistic".into(), u.clone()),
                "logistic" => Expr::Mul(
                    Box::new(Expr::Call("logistic".into(), u.clone())),
                    Box::new(Expr::Call("logistic".into(), Box::new(Expr::Neg(u.clone())))),
                ),
                "ln" => Expr::Div(Box::new(Expr::Num(1.0)), u.clone()),
                "log1p" => Expr::Div(Box::new(Expr::Num(1.0)), Box::new(Expr::Add(Box::new(Expr::Num(1.0)), u.clone()))),
                "log" | "log10" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        u.clone(),
                        Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(10.0)))),
                    )),
                ),
                "log2" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        u.clone(),
                        Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(2.0)))),
                    )),
                ),
                "sqrt" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Num(2.0)),
                        Box::new(Expr::Call("sqrt".into(), u.clone())),
                    )),
                ),
                "cbrt" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Num(3.0)),
                        Box::new(Expr::Pow(
                            Box::new(Expr::Call("cbrt".into(), u.clone())),
                            Box::new(Expr::Num(2.0)),
                        )),
                    )),
                ),

                // Error functions
                "erf" => Expr::Mul(
                    Box::new(Expr::Div(
                        Box::new(Expr::Num(2.0)),
                        Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
                    )),
                    Box::new(Expr::Call("exp".into(), Box::new(Expr::Neg(Box::new(u2()))))),
                ),
                "erfc" => Expr::Neg(Box::new(Expr::Mul(
                    Box::new(Expr::Div(
                        Box::new(Expr::Num(2.0)),
                        Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
                    )),
                    Box::new(Expr::Call("exp".into(), Box::new(Expr::Neg(Box::new(u2()))))),
                ))),
                "erfi" => Expr::Mul(
                    Box::new(Expr::Div(
                        Box::new(Expr::Num(2.0)),
                        Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
                    )),
                    Box::new(Expr::Call("exp".into(), Box::new(u2()))),
                ),
                "erfinv" => Expr::Mul(
                    Box::new(Expr::Div(
                        Box::new(Expr::Call("sqrt".into(), Box::new(Expr::Var("pi".into())))),
                        Box::new(Expr::Num(2.0)),
                    )),
                    Box::new(Expr::Call(
                        "exp".into(),
                        Box::new(Expr::Pow(
                            Box::new(Expr::Call("erfinv".into(), u.clone())),
                            Box::new(Expr::Num(2.0)),
                        )),
                    )),
                ),

                // Gamma, log-gamma, digamma, polygamma
                "gamma" | "Gamma" => Expr::Mul(
                    Box::new(Expr::Call("gamma".into(), u.clone())),
                    Box::new(Expr::Call("digamma".into(), u.clone())),
                ),
                "lgamma" | "gamma_ln" => Expr::Call("digamma".into(), u.clone()),
                "digamma" | "psi" => Expr::CallMulti("polygamma".into(), vec![Expr::Num(1.0), (**u).clone()]),
                "trigamma" => Expr::CallMulti("polygamma".into(), vec![Expr::Num(2.0), (**u).clone()]),
                "tetragamma" => Expr::CallMulti("polygamma".into(), vec![Expr::Num(3.0), (**u).clone()]),

                // Special integrals (Si, Ci, Ei, li, E1, Fresnel S/C)
                "Si" => Expr::Div(Box::new(Expr::Call("sin".into(), u.clone())), u.clone()),
                "Ci" => Expr::Div(Box::new(Expr::Call("cos".into(), u.clone())), u.clone()),
                "Ei" => Expr::Div(Box::new(Expr::Call("exp".into(), u.clone())), u.clone()),
                "li" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call("ln".into(), u.clone())),
                ),
                "E1" | "E_1" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Call("exp".into(), Box::new(Expr::Neg(u.clone())))),
                    u.clone(),
                ))),
                "fresnel_s" | "fresnels" | "fresnelS" | "S" => Expr::Call(
                    "sin".into(),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Div(
                            Box::new(Expr::Var("pi".into())),
                            Box::new(Expr::Num(2.0)),
                        )),
                        Box::new(u2()),
                    )),
                ),
                "fresnel_c" | "fresnelc" | "fresnelC" | "C" => Expr::Call(
                    "cos".into(),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Div(
                            Box::new(Expr::Var("pi".into())),
                            Box::new(Expr::Num(2.0)),
                        )),
                        Box::new(u2()),
                    )),
                ),

                // Lambert W
                "lambertw" | "W" | "W_0" => {
                    return diff_lambertw_expr(Expr::Call("lambertw".into(), u.clone()), u, var);
                }

                // Airy functions and their derivatives (Ai''(x) = x Ai(x), Bi''(x) = x Bi(x))
                "airy_ai" | "Ai" => Expr::Call("airy_ai_prime".into(), u.clone()),
                "airy_ai_prime" | "Ai_prime" | "aiprime" => {
                    Expr::Mul(u.clone(), Box::new(Expr::Call("airy_ai".into(), u.clone())))
                }
                "airy_bi" | "Bi" => Expr::Call("airy_bi_prime".into(), u.clone()),
                "airy_bi_prime" | "Bi_prime" | "biprime" => {
                    Expr::Mul(u.clone(), Box::new(Expr::Call("airy_bi".into(), u.clone())))
                }

                "Ti2" => Expr::Div(Box::new(Expr::Call("arctan".into(), u.clone())), u.clone()),
                "Cl2" => {
                    let half = Expr::Div(u.clone(), Box::new(Expr::Num(2.0)));
                    let two_sin = Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(Expr::Call("sin".into(), Box::new(half))));
                    Expr::Neg(Box::new(Expr::Call("ln".into(), Box::new(Expr::Abs(Box::new(two_sin))))))
                }

                // Complete elliptic integrals K(m), E(m) in parameter m = k^2
                "elliptic_k" | "ellipk" | "K" => {
                    let one_minus_u = Expr::Sub(Box::new(Expr::Num(1.0)), u.clone());
                    let num = Expr::Sub(
                        Box::new(Expr::Call("elliptic_e".into(), u.clone())),
                        Box::new(Expr::Mul(
                            Box::new(one_minus_u.clone()),
                            Box::new(Expr::Call("elliptic_k".into(), u.clone())),
                        )),
                    );
                    let den = Expr::Mul(
                        Box::new(Expr::Mul(Box::new(Expr::Num(2.0)), u.clone())),
                        Box::new(one_minus_u),
                    );
                    Expr::Div(Box::new(num), Box::new(den))
                }
                "elliptic_e" | "ellipe" | "E" => {
                    let num = Expr::Sub(
                        Box::new(Expr::Call("elliptic_e".into(), u.clone())),
                        Box::new(Expr::Call("elliptic_k".into(), u.clone())),
                    );
                    let den = Expr::Mul(Box::new(Expr::Num(2.0)), u.clone());
                    Expr::Div(Box::new(num), Box::new(den))
                }

                // Non-smooth ramp & standard normal distribution
                "ramp" => Expr::Call("heaviside".into(), u.clone()),
                "sinc" => {
                    let u_cos = Expr::Mul(
                        u.clone(),
                        Box::new(Expr::Call("cos".into(), u.clone())),
                    );
                    let num = Expr::Sub(
                        Box::new(u_cos),
                        Box::new(Expr::Call("sin".into(), u.clone())),
                    );
                    let den = Expr::Pow(u.clone(), Box::new(Expr::Num(2.0)));
                    Expr::Div(Box::new(num), Box::new(den))
                }
                "normal_pdf" => Expr::Neg(Box::new(Expr::Mul(
                    u.clone(),
                    Box::new(Expr::Call("normal_pdf".into(), u.clone())),
                ))),
                "normal_cdf" => Expr::Call("normal_pdf".into(), u.clone()),
                "normal_quantile" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call(
                        "normal_pdf".into(),
                        Box::new(Expr::Call("normal_quantile".into(), u.clone())),
                    )),
                ),

                other => {
                    if let Some((prefix, suffix)) = other.split_once('_')
                        && let Ok(param) = suffix.parse::<f64>()
                    {
                        match prefix {
                            "J" => return diff_bessel("bessel_j", &Expr::Num(param), u, var),
                            "Y" => return diff_bessel("bessel_y", &Expr::Num(param), u, var),
                            "I" => return diff_bessel("bessel_i", &Expr::Num(param), u, var),
                            "K" => return diff_bessel("bessel_k", &Expr::Num(param), u, var),
                            "W" if param.fract() == 0.0 => {
                                return diff_lambertw_expr(
                                    Expr::CallMulti("lambertw".into(), vec![Expr::Num(param), (**u).clone()]),
                                    u,
                                    var,
                                );
                            }
                            "Li" => {
                                return diff_call_multi(
                                    "polylog",
                                    &[Expr::Num(param), (**u).clone()],
                                    var,
                                );
                            }
                            "psi" | "polygamma" if param >= 0.0 && param.fract() == 0.0 => {
                                return diff_call_multi(
                                    "polygamma",
                                    &[Expr::Num(param), (**u).clone()],
                                    var,
                                );
                            }
                            "log" => {
                                return diff_call_multi(
                                    "log",
                                    &[(**u).clone(), Expr::Num(param)],
                                    var,
                                );
                            }
                            _ => {}
                        }
                    }
                    return Err(format!("`{}` fonksiyonunun sembolik türevi desteklenmiyor", name));
                }
            };
            Ok(chain_mul(outer, du))
        }
        Expr::CallMulti(name, args) => diff_call_multi(name, args, var),
        Expr::Abs(u) => {
            let du = diff_raw(u, var)?;
            if matches!(du, Expr::Num(0.0)) && !contains_var(u, var) {
                return Ok(Expr::Num(0.0));
            }
            Ok(Expr::Div(
                Box::new(chain_mul((**u).clone(), du)),
                Box::new(Expr::Abs(u.clone())),
            ))
        }
        Expr::Sum {
            var: k,
            start,
            end,
            body,
        } => {
            if contains_var(start, var) || contains_var(end, var) {
                return Err(
                    "Toplam sınırları türev değişkenine bağlı olduğunda sembolik türev desteklenmiyor"
                        .into(),
                );
            }
            if k == var || !contains_var(body, var) {
                return Ok(Expr::Num(0.0));
            }
            let dbody = simplify(&diff_raw(body, var)?);
            if matches!(dbody, Expr::Num(0.0)) {
                return Ok(Expr::Num(0.0));
            }
            Ok(Expr::Sum {
                var: k.clone(),
                start: start.clone(),
                end: end.clone(),
                body: Box::new(dbody),
            })
        }
        Expr::Prod {
            var: k,
            start,
            end,
            body,
        } => {
            if contains_var(start, var) || contains_var(end, var) {
                return Err(
                    "Çarpım sınırları türev değişkenine bağlı olduğunda sembolik türev desteklenmiyor"
                        .into(),
                );
            }
            if k == var || !contains_var(body, var) {
                return Ok(Expr::Num(0.0));
            }
            let dbody = simplify(&diff_raw(body, var)?);
            if matches!(dbody, Expr::Num(0.0)) {
                return Ok(Expr::Num(0.0));
            }
            // When bounds are small constant integers, expand explicitly so zeros of individual
            // factors never cause 0/0 in the logarithmic derivative form.
            let empty_vars = HashMap::new();
            if let (Ok(s), Ok(e)) = (
                discrete_bound(start, &empty_vars),
                discrete_bound(end, &empty_vars),
            ) {
                if s > e {
                    return Ok(Expr::Num(0.0));
                }
                if e - s <= 8 {
                    let mut expanded = crate::calculus::substitute(body, k, &Expr::Num(s as f64));
                    for idx in (s + 1)..=e {
                        let factor = crate::calculus::substitute(body, k, &Expr::Num(idx as f64));
                        expanded = Expr::Mul(Box::new(expanded), Box::new(factor));
                    }
                    return diff_raw(&expanded, var);
                }
            }
            let log_deriv = Expr::Sum {
                var: k.clone(),
                start: start.clone(),
                end: end.clone(),
                body: Box::new(simplify(&Expr::Div(Box::new(dbody), body.clone()))),
            };
            Ok(Expr::Mul(Box::new(expr.clone()), Box::new(log_deriv)))
        }
        Expr::Integral {
            var: t,
            lower,
            upper,
            body,
        } => {
            // Leibniz integral rule:
            // d/dx ∫_{a(x)}^{b(x)} f(t, x) dt = f(b(x), x)*b'(x) - f(a(x), x)*a'(x) + ∫_{a(x)}^{b(x)} ∂f/∂x dt
            let mut terms = Vec::new();
            if contains_var(upper, var) {
                let db = simplify(&diff_raw(upper, var)?);
                if !matches!(db, Expr::Num(0.0)) {
                    let f_at_b = crate::calculus::substitute(body, t, upper);
                    terms.push(chain_mul(f_at_b, db));
                }
            }
            if contains_var(lower, var) {
                let da = simplify(&diff_raw(lower, var)?);
                if !matches!(da, Expr::Num(0.0)) {
                    let f_at_a = crate::calculus::substitute(body, t, lower);
                    terms.push(Expr::Neg(Box::new(chain_mul(f_at_a, da))));
                }
            }
            if t != var && contains_var(body, var) {
                let df = simplify(&diff_raw(body, var)?);
                if !matches!(df, Expr::Num(0.0)) {
                    terms.push(Expr::Integral {
                        var: t.clone(),
                        lower: lower.clone(),
                        upper: upper.clone(),
                        body: Box::new(df),
                    });
                }
            }
            Ok(sum_exprs(terms))
        }
        Expr::Equation(_, rhs) => diff_raw(rhs, var),
        Expr::Piecewise(branches) => {
            let mut out = Vec::with_capacity(branches.len());
            for (v, c) in branches {
                out.push((diff_raw(v, var)?, c.clone()));
            }
            Ok(Expr::Piecewise(out))
        }
        _ => Err("Bu ifadenin sembolik türevi desteklenmiyor".into()),
    }
}

fn contains_var(expr: &Expr, var: &str) -> bool {
    let mut set = BTreeSet::new();
    collect_vars(expr, &mut set);
    set.contains(var)
}

fn brent_root<F>(f: &mut F, mut a: f64, mut b: f64, tol: f64, max_iter: usize) -> Option<f64>
where
    F: FnMut(f64) -> Option<f64>,
{
    let mut fa = f(a)?;
    let mut fb = f(b)?;
    if fa * fb > 0.0 {
        return None;
    }
    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;

    for _ in 0..max_iter {
        if fb * fc > 0.0 {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb.abs() < 1e-13 {
            return Some(b);
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (p, q) = if (a - c).abs() < 1e-15 {
                (2.0 * xm * s, 1.0 - s)
            } else {
                let q = fa / fc;
                let r = fb / fc;
                (
                    s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0)),
                    (q - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            let (p, q) = if p > 0.0 { (p, -q) } else { (-p, q) };
            if 2.0 * p < (3.0 * xm * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol1 { d } else { tol1.copysign(xm) };
        fb = f(b)?;
    }
    Some(b)
}

mod formatting;
mod notation;
mod roots;
pub use roots::find_roots;
pub(crate) use roots::search_note;
pub use formatting::*;

// ============================================================================
// Matrix Determinant (Gaussian elimination with partial pivoting)
// ============================================================================

/// Coalesce adjacent single-character `Symbol` runs inside a `MathList` that match
/// registered multi-character `known_aliases` (e.g. when a user types `Force` + `_max`
/// character-by-character in the WYSIWYG canvas) without disturbing ordinary implicit products like `4ac`.
pub fn coalesce_known_aliases(list: &MathList, aliases: &[String]) -> MathList {
    if aliases.is_empty() {
        return list.clone();
    }
    // Collect both full aliases (`Force_max`) and their base prefixes (`Force`, `Area`)
    let mut targets: Vec<String> = Vec::new();
    for a in aliases {
        let t = a.trim();
        if t.chars().count() > 1 {
            targets.push(t.to_string());
            if let Some((head, _)) = t.split_once('_')
                && head.chars().count() > 1 {
                    targets.push(head.to_string());
                }
        }
    }
    targets.sort_by_key(|t| std::cmp::Reverse(t.len()));
    targets.dedup();
    if targets.is_empty() {
        return list.clone();
    }
    coalesce_list_rec(list, &targets)
}

fn coalesce_list_rec(list: &MathList, targets: &[String]) -> MathList {
    // First recurse into children
    let mapped: Vec<Node> = list
        .nodes
        .iter()
        .map(|n| match n {
            Node::Fraction { num, den, kind } => Node::Fraction {
                num: coalesce_list_rec(num, targets),
                den: coalesce_list_rec(den, targets),
                kind: *kind,
            },
            Node::Radical { radicand, index } => Node::Radical {
                radicand: coalesce_list_rec(radicand, targets),
                index: index.as_ref().map(|i| coalesce_list_rec(i, targets)),
            },
            Node::Script { base, sup, sub } => Node::Script {
                base: coalesce_list_rec(base, targets),
                sup: sup.as_ref().map(|s| coalesce_list_rec(s, targets)),
                sub: sub.as_ref().map(|s| coalesce_list_rec(s, targets)),
            },
            Node::BigOp { kind, lower, upper } => Node::BigOp {
                kind: *kind,
                lower: lower.as_ref().map(|l| coalesce_list_rec(l, targets)),
                upper: upper.as_ref().map(|u| coalesce_list_rec(u, targets)),
            },
            Node::Delimiter { kind, body } => Node::Delimiter {
                kind: *kind,
                body: coalesce_list_rec(body, targets),
            },
            Node::Matrix { kind, rows } => Node::Matrix {
                kind: *kind,
                rows: rows
                    .iter()
                    .map(|r| r.iter().map(|c| coalesce_list_rec(c, targets)).collect())
                    .collect(),
            },
            Node::Accent { kind, body } => Node::Accent {
                kind: *kind,
                body: coalesce_list_rec(body, targets),
            },
            Node::Styled { style: crate::ast::StyleKind::Unit, .. } => n.clone(),
            Node::Styled { style, body } => Node::Styled {
                style: style.clone(),
                body: coalesce_list_rec(body, targets),
            },
            other => other.clone(),
        })
        .collect();

    // Now scan runs of single-letter Ordinary/Number symbols and merge longest matching alias
    let mut out = Vec::with_capacity(mapped.len());
    let mut i = 0;
    while i < mapped.len() {
        let mut matched: Option<(usize, Node)> = None;
        if matches!(
            &mapped[i],
            Node::Symbol {
                class: SymbolClass::Ordinary,
                ..
            }
        ) {
            for target in targets {
                // Case 1: plain multi-char symbol run `F`, `o`, `r`, `c`, `e` -> `Force`
                let mut buf = String::new();
                let mut end = i;
                while end < mapped.len() && buf.len() < target.len() {
                    if let Node::Symbol {
                        display,
                        class: SymbolClass::Ordinary | SymbolClass::Number,
                        ..
                    } = &mapped[end]
                    {
                        buf.push_str(display);
                        end += 1;
                    } else if let Node::Script {
                        base,
                        sup: None,
                        sub: Some(sub),
                    } = &mapped[end]
                    {
                        // Handle `F`, `o`, `r`, `c`, `e_{max}` -> `Force_{max}`!
                        let b_txt = crate::export::to_unicode_plain(base);
                        let s_txt = crate::export::to_unicode_plain(sub);
                        let combined = format!("{}{}_{}", buf, b_txt, s_txt);
                        if combined == *target {
                            let head = format!("{}{}", buf, b_txt);
                            matched = Some((
                                end + 1,
                                Node::Script {
                                    base: MathList::single(Node::Symbol {
                                        display: head.clone(),
                                        latex: format!("\\mathrm{{{}}}", head),
                                        class: SymbolClass::Ordinary,
                                    }),
                                    sup: None,
                                    sub: Some(sub.clone()),
                                },
                            ));
                        }
                        break;
                    } else {
                        break;
                    }
                }
                if matched.is_some() {
                    break;
                }
                if buf == *target && end > i + 1 {
                    matched = Some((
                        end,
                        Node::Symbol {
                            display: target.clone(),
                            latex: format!("\\mathrm{{{}}}", target.replace('_', "\\_")),
                            class: SymbolClass::Ordinary,
                        },
                    ));
                    break;
                }
            }
        }
        if let Some((next_i, node)) = matched {
            out.push(node);
            i = next_i;
        } else {
            out.push(mapped[i].clone());
            i += 1;
        }
    }
    MathList::from_nodes(out)
}

pub fn eval_matrix_determinant(rows: &[Vec<MathList>], vars: &HashMap<String, f64>) -> Option<f64> {
    let n = rows.len();
    if n == 0 || rows.iter().any(|r| r.len() != n) {
        return None;
    }
    let mut m: Vec<Vec<f64>> = Vec::with_capacity(n);
    for row in rows {
        let mut r = Vec::with_capacity(n);
        for cell in row {
            let expr = mathlist_to_expr(cell).ok()?;
            let val = eval(&expr, vars).ok()?;
            r.push(val);
        }
        m.push(r);
    }

    let mut det = 1.0_f64;
    for i in 0..n {
        let mut pivot = i;
        for r in (i + 1)..n {
            if m[r][i].abs() > m[pivot][i].abs() {
                pivot = r;
            }
        }
        if m[pivot][i].abs() < 1e-12 {
            return Some(0.0);
        }
        if pivot != i {
            m.swap(i, pivot);
            det = -det;
        }
        let piv_val = m[i][i];
        det *= piv_val;
        for r in (i + 1)..n {
            let factor = m[r][i] / piv_val;
            for c in i..n {
                m[r][c] -= factor * m[i][c];
            }
        }
    }
    Some(det)
}

/// Derivatives of incomplete elliptic integrals (both arguments) and Jacobi functions (first).
fn diff_elliptic(name: &str, u: &Expr, m: &Expr, var: &str) -> Result<Expr, String> {
    let multi = |f: &str| Expr::CallMulti(f.into(), vec![u.clone(), m.clone()]);
    let mul = |a: Expr, b: Expr| Expr::Mul(Box::new(a), Box::new(b));
    let div = |a: Expr, b: Expr| Expr::Div(Box::new(a), Box::new(b));
    let sub = |a: Expr, b: Expr| Expr::Sub(Box::new(a), Box::new(b));
    let num = Expr::Num;
    let sin = Expr::Call("sin".into(), Box::new(u.clone()));
    let root = Expr::Call(
        "sqrt".into(),
        Box::new(sub(num(1.0), mul(m.clone(), Expr::Pow(Box::new(sin.clone()), Box::new(num(2.0)))))),
    );
    let first = matches!(name, "EllipticF" | "ellipticF");
    let by_u = match name {
        "sn" => mul(multi("cn"), multi("dn")),
        "cn" => Expr::Neg(Box::new(mul(multi("sn"), multi("dn")))),
        "dn" => Expr::Neg(Box::new(mul(m.clone(), mul(multi("sn"), multi("cn"))))),
        _ if first => div(num(1.0), root.clone()),
        _ => root.clone(),
    };
    let mut parts = Vec::new();
    if contains_var(u, var) {
        parts.push(chain_mul(by_u, diff_raw(u, var)?));
    }
    if contains_var(m, var) {
        let two_m = mul(num(2.0), m.clone());
        let by_m = match name {
            "sn" | "cn" | "dn" => return Err("Jacobi fonksiyonunun m parametresine göre türevi desteklenmiyor".into()),
            _ if first => {
                let co = sub(num(1.0), m.clone());
                let cos = Expr::Call("cos".into(), Box::new(u.clone()));
                sub(
                    sub(div(multi("EllipticE"), mul(two_m.clone(), co.clone())), div(multi("EllipticF"), two_m)),
                    div(mul(sin, cos), mul(mul(num(2.0), co), root)),
                )
            }
            _ => div(sub(multi("EllipticE"), multi("EllipticF")), two_m),
        };
        parts.push(chain_mul(by_m, diff_raw(m, var)?));
    }
    Ok(match parts.len() {
        0 => num(0.0),
        1 => parts.remove(0),
        _ => sum_exprs(parts),
    })
}
