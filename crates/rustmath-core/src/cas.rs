use std::collections::{BTreeSet, HashMap};

use crate::ast::{
    BigOpKind, DelimiterKind, FractionKind, MathList, Node, SymbolClass,
};
use crate::parser::parse_latex;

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
            let variables: Vec<String> = var_set.into_iter().collect();

            let variables_bound = variables.iter().all(|v| vars.contains_key(v));
            let result = match &expr {
                Expr::Equation(_, rhs) => {
                    // For equations like y = x^2 + 1 or f(x) = ..., evaluate RHS!
                    eval(rhs, vars)
                }
                _ => eval(&expr, vars),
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

pub(crate) fn collect_vars(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Num(_) | Expr::ExactInt(_) => {}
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
    Func(String, Option<Expr>),
    Plus,
    Minus,
    Mul,
    Div,
    Eq,
    Cmp(CmpOp),
    Bang,
    Group(Expr),
    ParenGroup(Vec<Expr>),
    Bracket(Vec<Expr>),
    AbsGroup(Expr),
    BigOp {
        kind: BigOpKind,
        lower: Option<MathList>,
        upper: Option<MathList>,
    },
}

pub fn mathlist_to_expr(list: &MathList) -> Result<Expr, String> {
    if list.is_empty() {
        return Err("Boş ifade".into());
    }
    let tokens = tokenize_mathlist(list)?;
    if tokens.is_empty() {
        return Err("Değerlendirilebilir terim yok".into());
    }
    let mut p = ExprParser { tokens: &tokens, pos: 0 };
    let expr = p.parse_equation()?;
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

fn function_call(name: String, mut args: Vec<Expr>, power: Option<Expr>) -> Expr {
    let call = if args.len() == 1 {
        Expr::Call(name, Box::new(args.remove(0)))
    } else {
        Expr::CallMulti(name, args)
    };
    with_power(call, power)
}

fn tokenize_mathlist(list: &MathList) -> Result<Vec<Token>, String> {
    let mut tokens = Vec::new();
    let mut i = 0;
    let nodes = &list.nodes;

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
                    "\\div" | "/" => tokens.push(Token::Div),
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
                    "!" => tokens.push(Token::Bang),
                    "\\pi" => tokens.push(Token::Var("pi".into())),
                    "\\infty" => tokens.push(Token::Num(f64::INFINITY)),
                    "\\," | " " => {}
                    _ => {
                        if display == "!" {
                            tokens.push(Token::Bang);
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
                        } else if *class == SymbolClass::Ordinary {
                            if is_valid_var_symbol(display) {
                                tokens.push(Token::Var(display.clone()));
                            } else {
                                return Err(format!("Geçersiz veya desteklenmeyen sembol: '{}'", display));
                            }
                        } else if *class == SymbolClass::Binary || *class == SymbolClass::Relation {
                            return Err(format!("Desteklenmeyen operatör: '{}'", display.trim()));
                        }
                    }
                }
            }
            Node::Function { name } => {
                tokens.push(Token::Func(name.clone(), None));
            }
            Node::Fraction { num, den, kind } => {
                let n = mathlist_to_expr(num)?;
                let d = mathlist_to_expr(den)?;
                if *kind == FractionKind::Binomial {
                    // n! / (k! (n-k)!)
                    let num_f = Expr::Factorial(Box::new(n.clone()));
                    let den_f = Expr::Mul(
                        Box::new(Expr::Factorial(Box::new(d.clone()))),
                        Box::new(Expr::Factorial(Box::new(Expr::Sub(
                            Box::new(n),
                            Box::new(d),
                        )))),
                    );
                    tokens.push(Token::Group(Expr::Div(Box::new(num_f), Box::new(den_f))));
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
            Node::Script { base, sup, sub } => {
                // Handle e.g. `x_1`, `x^2`, `\sin^2`
                if base.nodes.len() == 1
                    && let Node::Function { name } = &base.nodes[0] {
                        if sub.is_some() {
                            return Err("Desteklenmeyen fonksiyon alt indisi".into());
                        }
                        tokens.push(Token::Func(name.clone(), sup.as_ref().map(mathlist_to_expr).transpose()?));
                        i += 1;
                        continue;
                    }
                // A script on the argument delimiters applies to the completed call.
                if let [Node::Delimiter { kind: DelimiterKind::Paren, body }] = base.nodes.as_slice()
                    && matches!(tokens.last(), Some(Token::Func(..)))
                    && sub.is_none()
                {
                    let args = split_mathlist_by_comma_allow_empty(body)?;
                    if let Some(Token::Func(name, power)) = tokens.pop() {
                        let call = function_call(name, args, power);
                        tokens.push(Token::Group(with_power(call, sup.as_ref().map(mathlist_to_expr).transpose()?)));
                    }
                    i += 1;
                    continue;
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
                        Expr::Var(format!("{}_{}", display, sub_text))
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
            Node::Accent { body, .. } => {
                if !body.is_empty() {
                    tokens.push(Token::Group(mathlist_to_expr(body)?));
                }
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
        loop {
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
                    | Token::Func(_, _)
                    | Token::Group(_)
                    | Token::ParenGroup(_)
                    | Token::AbsGroup(_)
                    | Token::BigOp { .. }
            )
        )
    }

    fn parse_mul(&mut self) -> Result<Expr, String> {
        let mut left = self.parse_unary()?;
        loop {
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
        loop {
            match self.peek() {
                Some(Token::Bang) => {
                    self.bump();
                    expr = Expr::Factorial(Box::new(expr));
                }
                Some(Token::Bracket(indices)) => {
                    let idxs = indices.clone();
                    self.bump();
                    expr = Expr::Index(Box::new(expr), idxs);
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
            Token::Func(name, power) => {
                let (name, power) = (name.clone(), power.clone());
                let args = if let Some(Token::ParenGroup(args)) = self.peek() {
                    let args = args.clone();
                    self.bump();
                    args
                } else {
                    vec![self.parse_unary()?]
                };
                Ok(function_call(name, args, power))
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
                    let body = self.parse_add()?;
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
                _ => Err("Bu büyük operatör sayısal olarak değerlendirilemiyor".into()),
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
    let value = eval_inner(expr, vars)?;
    if value.is_finite() {
        Ok(value)
    } else {
        Err("Gerçel tanım kümesi dışında veya sayısal taşma".into())
    }
}

/// Evaluate one parsed formula across many samples. Failure is local to each point.
pub fn eval_batch(expr: &Expr, variable: &str, samples: &[f64], vars: &HashMap<String,f64>) -> Vec<Result<f64,String>> {
    let mut env = vars.clone();
    env.entry(variable.to_owned()).or_default();
    samples.iter().map(|&x| {
        *env.get_mut(variable).expect("sample key was initialized") = x;
        eval(expr,&env)
    }).collect()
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
            _ => vars
                .get(name)
                .copied()
                .ok_or_else(|| format!("Tanımsız değişken: {}", name)),
        },
        Expr::Neg(a) => Ok(-eval(a, vars)?),
        Expr::Add(a, b) => Ok(eval(a, vars)? + eval(b, vars)?),
        Expr::Sub(a, b) => Ok(eval(a, vars)? - eval(b, vars)?),
        Expr::Mul(a, b) => Ok(eval(a, vars)? * eval(b, vars)?),
        Expr::Div(a, b) => {
            let denom = eval(b, vars)?;
            if denom == 0.0 {
                Err("Sıfıra bölme hatası".into())
            } else {
                Ok(eval(a, vars)? / denom)
            }
        }
        Expr::Pow(a, b) => Ok(eval(a, vars)?.powf(eval(b, vars)?)),
        Expr::CallMulti(name, args) => {
            let vals: Vec<f64> = args
                .iter()
                .map(|a| eval(a, vars))
                .collect::<Result<Vec<_>, _>>()?;
            match (name.as_str(), vals.as_slice()) {
                ("atan2", [y, x]) => Ok(y.atan2(*x)),
                ("hypot", [a, b]) => Ok(a.hypot(*b)),
                ("pow", [a, b]) => Ok(a.powf(*b)),
                ("log", [x, base]) => Ok(x.log(*base)),
                ("min", list) if !list.is_empty() => {
                    Ok(list.iter().copied().fold(f64::INFINITY, f64::min))
                }
                ("max", list) if !list.is_empty() => {
                    Ok(list.iter().copied().fold(f64::NEG_INFINITY, f64::max))
                }
                ("clamp", [x, lo, hi]) => Ok(x.clamp(*lo, *hi)),
                ("normal_pdf", [x, mu, sigma]) => Ok(crate::stats::normal_pdf(*x, *mu, *sigma)),
                ("normal_cdf", [x, mu, sigma]) => Ok(crate::stats::normal_cdf(*x, *mu, *sigma)),
                ("normal_quantile", [p, mu, sigma]) => Ok(crate::stats::normal_quantile(*p, *mu, *sigma)),
                ("chi2_pdf", [x, df]) => Ok(crate::stats::chi2_pdf(*x, *df)),
                ("student_t_pdf" | "t_pdf", [x, df]) => Ok(crate::stats::student_t_pdf(*x, *df)),
                ("binomial_pmf", [k, n, p]) => Ok(crate::stats::binomial_pmf(k.round().max(0.0) as u64, n.round().max(0.0) as u64, *p)),
                ("binomial_cdf", [k, n, p]) => Ok(crate::stats::binomial_cdf(k.round().max(0.0) as u64, n.round().max(0.0) as u64, *p)),
                ("poisson_pmf", [k, lambda]) => Ok(crate::stats::poisson_pmf(k.round().max(0.0) as u64, *lambda)),
                ("poisson_cdf", [k, lambda]) => Ok(crate::stats::poisson_cdf(k.round().max(0.0) as u64, *lambda)),
                _ => Err(format!("Bilinmeyen fonksiyon: {}", name)),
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
            let x = eval(arg, vars)?;
            match name.as_str() {
                "sin" => Ok(x.sin()),
                "cos" => Ok(x.cos()),
                "tan" => Ok(x.tan()),
                "cot" => Ok(1.0 / x.tan()),
                "sec" => Ok(1.0 / x.cos()),
                "csc" => Ok(1.0 / x.sin()),
                "arcsin" => Ok(x.asin()),
                "arccos" => Ok(x.acos()),
                "arctan" => Ok(x.atan()),
                "sinh" => Ok(x.sinh()),
                "cosh" => Ok(x.cosh()),
                "tanh" => Ok(x.tanh()),
                "sqrt" => Ok(x.sqrt()),
                "ln" => Ok(x.ln()),
                "log" => Ok(x.log10()),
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
                "erf" => Ok(crate::stats::erf(x)),
                "gamma_ln" | "lgamma" => Ok(crate::stats::gamma_ln(x)),
                "normal_pdf" => Ok(crate::stats::normal_pdf(x, 0.0, 1.0)),
                "normal_cdf" => Ok(crate::stats::normal_cdf(x, 0.0, 1.0)),
                "normal_quantile" => Ok(crate::stats::normal_quantile(x, 0.0, 1.0)),
                _ => Err(format!("Bilinmeyen fonksiyon: {}", name)),
            }
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        } => {
            let s = eval(start, vars)?.round() as i64;
            let e = eval(end, vars)?.round() as i64;
            if (e - s).abs() > 100_000 {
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
            let s = eval(start, vars)?.round() as i64;
            let e = eval(end, vars)?.round() as i64;
            if (e - s).abs() > 10_000 {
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
            // Composite Simpson's rule (n = 400 intervals)
            let a = eval(lower, vars)?;
            let b = eval(upper, vars)?;
            if !a.is_finite() || !b.is_finite() {
                return Err("Sayısal integral sonlu sınırlar gerektirir".into());
            }
            let n = 400usize;
            let h = (b - a) / (n as f64);
            let mut local = vars.clone();
            let mut sum = 0.0;
            for i in 0..=n {
                let x = a + (i as f64) * h;
                local.insert(var.clone(), x);
                let fx = eval(body, &local)?;
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                sum += w * fx;
            }
            Ok(sum * h / 3.0)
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
    simplify_in_domain(expr, &crate::AssumptionContext::new())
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
                "sin" | "cos" | "exp" | "abs" => true,
                "sqrt" => ctx.is_non_negative(a),
                "ln" | "log" => ctx.is_positive(a),
                _ => false,
            },
            _ => false,
        }
    }
    if total(expr,ctx) { return simplify_algebraic(expr); }
    let sub = |e: &Expr| Box::new(simplify_in_domain(e,ctx));
    match expr {
        Neg(a) => Neg(sub(a)),
        Abs(a) => Abs(sub(a)),
        Add(a,b) => Add(sub(a),sub(b)),
        Sub(a,b) => Sub(sub(a),sub(b)),
        Mul(a,b) => Mul(sub(a),sub(b)),
        Div(a,b) => Div(sub(a),sub(b)),
        Pow(a,b) => Pow(sub(a),sub(b)),
        Call(name,a) => Call(name.clone(), sub(a)),
        _ => expr.clone(),
    }
}

/// Formal algebra on the original domain. Cancellation can erase holes.
/// Use `simplify` when the result will be evaluated independently.
pub fn simplify_algebraic(expr: &Expr) -> Expr {
    // Try exact rational constant folding for pure constant expressions first
    if let Some(r) = crate::rational::eval_exact_rational(expr, &HashMap::new()) {
        return crate::poly::rational_to_expr(r);
    }
    // Try multivariate polynomial normalization (like-term collection with exact Rational coefficients)
    if let Some(mp) = crate::poly::MultiPoly::from_expr(expr) {
        return mp.to_expr();
    }

    match expr {
        Expr::Num(v) => Expr::Num(*v),
        Expr::ExactInt(s) => Expr::ExactInt(s.clone()),
        Expr::Var(v) => Expr::Var(v.clone()),
        Expr::Neg(a) => match simplify_algebraic(a) {
            Expr::Num(v) => Expr::Num(-v),
            Expr::Neg(inner) => *inner,
            other => Expr::Neg(Box::new(other)),
        },
        Expr::Add(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            // Try polynomial normalization after simplifying children
            let combined = Expr::Add(Box::new(sa.clone()), Box::new(sb.clone()));
            if let Some(mp) = crate::poly::MultiPoly::from_expr(&combined) {
                return mp.to_expr();
            }
            // Pythagorean identity: sin^2(u) + cos^2(u) = 1
            if is_pythagorean_pair(&sa, &sb) {
                return Expr::Num(1.0);
            }
            match (sa, sb) {
                (Expr::Num(x), Expr::Num(y)) => Expr::Num(x + y),
                (Expr::Num(0.0), r) => r,
                (l, Expr::Num(0.0)) => l,
                (l, Expr::Neg(r)) => simplify_algebraic(&Expr::Sub(Box::new(l), r)),
                (l, r) if l == r => simplify_algebraic(&Expr::Mul(Box::new(Expr::Num(2.0)), Box::new(l))),
                (l, r) => Expr::Add(Box::new(l), Box::new(r)),
            }
        }
        Expr::Sub(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            let combined = Expr::Sub(Box::new(sa.clone()), Box::new(sb.clone()));
            if let Some(mp) = crate::poly::MultiPoly::from_expr(&combined) {
                return mp.to_expr();
            }
            match (sa, sb) {
                (Expr::Num(x), Expr::Num(y)) => Expr::Num(x - y),
                (l, Expr::Num(0.0)) => l,
                (Expr::Num(0.0), r) => simplify_algebraic(&Expr::Neg(Box::new(r))),
                (l, r) if l == r => Expr::Num(0.0),
                (l, Expr::Neg(r)) => simplify_algebraic(&Expr::Add(Box::new(l), r)),
                (l, r) => Expr::Sub(Box::new(l), Box::new(r)),
            }
        }
        Expr::Mul(a, b) => {
            let sa = simplify_algebraic(a);
            let sb = simplify_algebraic(b);
            match (sa, sb) {
                (Expr::Num(x), Expr::Num(y)) => Expr::Num(x * y),
                (Expr::Num(0.0), _) | (_, Expr::Num(0.0)) => Expr::Num(0.0),
                (Expr::Num(1.0), r) => r,
                (l, Expr::Num(1.0)) => l,
                (Expr::Num(-1.0), r) => simplify_algebraic(&Expr::Neg(Box::new(r))),
                (l, Expr::Num(-1.0)) => simplify_algebraic(&Expr::Neg(Box::new(l))),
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
            if let Some(reduced) = crate::poly::simplify_rational_fraction(&sa, &sb) {
                return reduced;
            }
            match (sa, sb) {
                (Expr::Num(0.0), _) => Expr::Num(0.0),
                (l, Expr::Num(1.0)) => l,
                (Expr::Num(x), Expr::Num(y)) if y != 0.0 => {
                    if let (Some(rx), Some(ry)) = (
                        crate::rational::Rational::from_f64_exact(x),
                        crate::rational::Rational::from_f64_exact(y),
                    )
                        && let Some(q) = rx / ry {
                            return crate::poly::rational_to_expr(q);
                        }
                    if (x / y).fract().abs() < 1e-12 {
                        Expr::Num(x / y)
                    } else {
                        Expr::Div(Box::new(Expr::Num(x)), Box::new(Expr::Num(y)))
                    }
                }
                (l, r) if l == r => Expr::Num(1.0),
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
                _ => Expr::Call(name.clone(), Box::new(sarg)),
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

/// Symbolic differentiation `d/d(var)` with automatic simplification.
pub fn differentiate(expr: &Expr, var: &str) -> Result<Expr, String> {
    let raw = diff_raw(expr, var)?;
    Ok(simplify(&raw))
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
            let du = diff_raw(u, var)?;
            let dv = diff_raw(v, var)?;
            Ok(Expr::Add(
                Box::new(Expr::Mul(Box::new(du), v.clone())),
                Box::new(Expr::Mul(u.clone(), Box::new(dv))),
            ))
        }
        Expr::Div(u, v) => {
            let du = diff_raw(u, var)?;
            let dv = diff_raw(v, var)?;
            let num = Expr::Sub(
                Box::new(Expr::Mul(Box::new(du), v.clone())),
                Box::new(Expr::Mul(u.clone(), Box::new(dv))),
            );
            let den = Expr::Pow(v.clone(), Box::new(Expr::Num(2.0)));
            Ok(Expr::Div(Box::new(num), Box::new(den)))
        }
        Expr::Pow(u, n) => {
            // If exponent is constant: n * u^(n-1) * u'
            if !contains_var(n, var) {
                if matches!(n.as_ref(), Expr::Num(0.0)) {
                    return Ok(Expr::Num(0.0));
                }
                let du = diff_raw(u, var)?;
                let n_minus_1 = simplify(&Expr::Sub(n.clone(), Box::new(Expr::Num(1.0))));
                Ok(Expr::Mul(
                    Box::new(Expr::Mul(
                        n.clone(),
                        Box::new(Expr::Pow(u.clone(), Box::new(n_minus_1))),
                    )),
                    Box::new(du),
                ))
            } else if !contains_var(u, var) {
                // a^v -> a^v * ln(a) * v'
                let dv = diff_raw(n, var)?;
                let ln_u = if matches!(u.as_ref(), Expr::Var(s) if s == "e") {
                    Expr::Num(1.0)
                } else {
                    Expr::Call("ln".into(), u.clone())
                };
                Ok(Expr::Mul(
                    Box::new(Expr::Mul(Box::new(expr.clone()), Box::new(ln_u))),
                    Box::new(dv),
                ))
            } else {
                // General u^v = exp(v * ln(u)) -> u^v * (v' ln(u) + v * u'/u)
                let du = diff_raw(u, var)?;
                let dv = diff_raw(n, var)?;
                let term1 = Expr::Mul(Box::new(dv), Box::new(Expr::Call("ln".into(), u.clone())));
                let term2 = Expr::Mul(n.clone(), Box::new(Expr::Div(Box::new(du), u.clone())));
                Ok(Expr::Mul(
                    Box::new(expr.clone()),
                    Box::new(Expr::Add(Box::new(term1), Box::new(term2))),
                ))
            }
        }
        Expr::Call(name, u) => {
            let du = diff_raw(u, var)?;
            let outer = match name.as_str() {
                "sin" => Expr::Call("cos".into(), u.clone()),
                "cos" => Expr::Neg(Box::new(Expr::Call("sin".into(), u.clone()))),
                "tan" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Call("cos".into(), u.clone())),
                        Box::new(Expr::Num(2.0)),
                    )),
                ),
                "exp" => Expr::Call("exp".into(), u.clone()),
                "ln" => Expr::Div(Box::new(Expr::Num(1.0)), u.clone()),
                "log" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        u.clone(),
                        Box::new(Expr::Call("ln".into(), Box::new(Expr::Num(10.0)))),
                    )),
                ),
                "sqrt" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Mul(
                        Box::new(Expr::Num(2.0)),
                        Box::new(Expr::Call("sqrt".into(), u.clone())),
                    )),
                ),
                "sinh" => Expr::Call("cosh".into(), u.clone()),
                "cosh" => Expr::Call("sinh".into(), u.clone()),
                "tanh" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(
                        Box::new(Expr::Call("cosh".into(), u.clone())),
                        Box::new(Expr::Num(2.0)),
                    )),
                ),
                "arccos" => return Ok(Expr::Neg(Box::new(diff_raw(
                    &Expr::Call("arcsin".into(), u.clone()), var,
                )?))),
                "cot" => Expr::Neg(Box::new(Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Pow(Box::new(Expr::Call("sin".into(),u.clone())),Box::new(Expr::Num(2.0)))),
                ))),
                "sec" => Expr::Mul(Box::new(expr.clone()), Box::new(Expr::Call("tan".into(),u.clone()))),
                "csc" => Expr::Neg(Box::new(Expr::Mul(Box::new(expr.clone()),Box::new(Expr::Call("cot".into(),u.clone()))))),
                "arcsin" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Call(
                        "sqrt".into(),
                        Box::new(Expr::Sub(
                            Box::new(Expr::Num(1.0)),
                            Box::new(Expr::Pow(u.clone(), Box::new(Expr::Num(2.0)))),
                        )),
                    )),
                ),
                "arctan" => Expr::Div(
                    Box::new(Expr::Num(1.0)),
                    Box::new(Expr::Add(
                        Box::new(Expr::Num(1.0)),
                        Box::new(Expr::Pow(u.clone(), Box::new(Expr::Num(2.0)))),
                    )),
                ),
                _ => return Err(format!("`{}` fonksiyonunun sembolik türevi desteklenmiyor", name)),
            };
            Ok(Expr::Mul(Box::new(outer), Box::new(du)))
        }
        Expr::Abs(u) => {
            let du = diff_raw(u, var)?;
            Ok(Expr::Div(
                Box::new(Expr::Mul(u.clone(), Box::new(du))),
                Box::new(Expr::Abs(u.clone())),
            ))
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

/// Multi-start Newton-Raphson numeric root finder for `f(var) = 0`.
/// Find real roots of `expr` (or `lhs = rhs`) with respect to `var`.
///
/// Uses companion-matrix eigenvalues for univariate polynomials (finding all real roots
/// across `ℝ`), and analytic-derivative Newton-Raphson + Brent bracketing for general expressions.
pub fn find_roots(expr: &Expr, var: &str, base_vars: &HashMap<String, f64>) -> Vec<f64> {
    let target = match expr {
        Expr::Equation(lhs, rhs) => Expr::Sub(lhs.clone(), rhs.clone()),
        other => other.clone(),
    };

    // Substitute known base_vars into a copy for polynomial detection
    let mut substituted = target.clone();
    for (k, &v) in base_vars {
        if k != var {
            substituted = crate::calculus::substitute(&substituted, k, &Expr::Num(v));
        }
    }
    if let Some(poly) = crate::poly::UniPoly::from_expr(&simplify(&substituted), var)
        && poly.degree() >= 1
            && let Some(roots) = polynomial_real_roots(&poly) {
                return roots;
            }

    let mut roots: Vec<f64> = Vec::new();
    let mut local = base_vars.clone();
    local.entry(var.to_owned()).or_default();
    let analytic_deriv = differentiate(&target, var).ok();

    let eval_at = |x: f64, map: &mut HashMap<String, f64>| -> Option<f64> {
        *map.get_mut(var)? = x;
        eval(&target, map).ok().filter(|v| v.is_finite())
    };

    let push_root = |roots: &mut Vec<f64>, val: f64| {
        let clean = if val.abs() < 1e-9 { 0.0 } else { val };
        if !roots.iter().any(|r| (r - clean).abs() < 1e-5) {
            roots.push(clean);
        }
    };

    // 1. Bracketing + Brent's method on [-100, 100]
    let grid: Vec<f64> = (-200..=200).map(|k| k as f64 * 0.5).collect();
    for w in grid.windows(2) {
        let (a, b) = (w[0], w[1]);
        let (Some(fa), Some(fb)) = (eval_at(a, &mut local), eval_at(b, &mut local)) else {
            continue;
        };
        if fa.abs() < 1e-11 {
            push_root(&mut roots, a);
        } else if fa * fb < 0.0
            && let Some(r) = brent_root(&mut |x| eval_at(x, &mut local), a, b, 1e-12, 60)
            && eval_at(r, &mut local).is_some_and(|v| v.abs() < 1e-8) {
                push_root(&mut roots, r);
            }
    }

    // 2. Analytic-derivative Newton-Raphson from seed points (catches even-multiplicity tangent roots)
    let seeds: Vec<f64> = (-25..=25).map(|k| k as f64 * 0.5).collect();
    for seed in seeds {
        let mut x = seed;
        let mut converged = false;
        for _ in 0..45 {
            let Some(fx) = eval_at(x, &mut local) else {
                break;
            };
            if fx.abs() < 1e-10 {
                converged = true;
                break;
            }
            let df = if let Some(ref d_expr) = analytic_deriv {
                // eval_at just bound x in this environment.
                eval(d_expr, &local).ok().filter(|v| v.is_finite())
            } else {
                let h = 1e-6;
                match (eval_at(x + h, &mut local), eval_at(x - h, &mut local)) {
                    (Some(fp), Some(fm)) => Some((fp - fm) / (2.0 * h)),
                    _ => None,
                }
            };
            let Some(df) = df else {
                break;
            };
            if df.abs() < 1e-12 {
                break;
            }
            let next = x - fx / df;
            if !next.is_finite() || next.abs() > 1e6 {
                break;
            }
            if (next - x).abs() < 1e-10 {
                x = next;
                if let Some(check) = eval_at(x, &mut local)
                    && check.abs() < 1e-7 {
                        converged = true;
                    }
                break;
            }
            x = next;
        }
        if converged {
            push_root(&mut roots, x);
        }
    }
    roots.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    roots
}

fn polynomial_real_roots(poly: &crate::poly::UniPoly) -> Option<Vec<f64>> {
    let n = poly.degree();
    if n == 0 {
        return Some(Vec::new());
    }
    if n == 1 {
        let r = -poly.coeffs[0].to_f64() / poly.coeffs[1].to_f64();
        return Some(vec![r]);
    }
    let monic = poly.monic()?;
    let mut comp = crate::linalg::Matrix::zeros(n, n);
    for i in 1..n {
        comp.data[i][i - 1] = 1.0;
    }
    for i in 0..n {
        comp.data[i][n - 1] = -monic.coeffs[i].to_f64();
    }
    let eigs = comp.eigenvalues().ok()?;
    let mut roots: Vec<f64> = Vec::new();
    let deriv = poly.derivative()?;
    for c in eigs {
        if c.im.abs() < 1e-6 {
            // Polish with 4 Newton steps on the polynomial
            let mut x = c.re;
            for _ in 0..6 {
                let fx = poly.eval_f64(x);
                let dfx = deriv.eval_f64(x);
                if dfx.abs() < 1e-14 {
                    break;
                }
                x -= fx / dfx;
            }
            if poly.eval_f64(x).abs() < 1e-5 {
                let clean = if x.abs() < 1e-9 { 0.0 } else { x };
                if !roots.iter().any(|r| (r - clean).abs() < 1e-5) {
                    roots.push(clean);
                }
            }
        }
    }
    roots.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    Some(roots)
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

/// Convert symbolic `Expr` back to clean LaTeX string.
pub fn expr_to_latex(expr: &Expr) -> String {
    expr_to_latex_prec(expr, 0)
}

fn format_num(v: f64) -> String {
    v.to_string()
}

fn expr_to_latex_prec(expr: &Expr, parent_prec: u8) -> String {
    match expr {
        Expr::Num(v) if parent_prec >= 4 && *v < 0.0 => format!("\\left({v}\\right)"),
        Expr::Num(v) => format_num(*v),
        Expr::Var(v) => {
            if v == "pi" {
                "\\pi".into()
            } else {
                v.clone()
            }
        }
        Expr::Neg(a) => {
            let inner = expr_to_latex_prec(a, 3);
            let s = format!("-{}", inner);
            if parent_prec > 2 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Add(a, b) => {
            let s = format!("{} + {}", expr_to_latex_prec(a, 1), expr_to_latex_prec(b, 1));
            if parent_prec > 1 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Sub(a, b) => {
            let s = format!("{} - {}", expr_to_latex_prec(a, 1), expr_to_latex_prec(b, 2));
            if parent_prec > 1 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Mul(a, b) => {
            let ls = expr_to_latex_prec(a, 2);
            let rs = expr_to_latex_prec(b, 2);
            let sep = match (a.as_ref(), b.as_ref()) {
                (Expr::Num(_), Expr::Var(_) | Expr::Call(_, _) | Expr::Pow(_, _)) => "",
                _ => " \\cdot ",
            };
            let s = format!("{}{}{}", ls, sep, rs);
            if parent_prec > 2 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Div(a, b) => format!(
            "\\frac{{{}}}{{{}}}",
            expr_to_latex_prec(a, 0),
            expr_to_latex_prec(b, 0)
        ),
        Expr::Pow(a, b) => {
            let power = format!("{}^{{{}}}", expr_to_latex_prec(a, 4), expr_to_latex_prec(b, 0));
            if parent_prec >= 4 { format!("\\left({power}\\right)") } else { power }
        }
        Expr::Call(name, arg) => {
            if name == "sqrt" {
                format!("\\sqrt{{{}}}", expr_to_latex_prec(arg, 0))
            } else if crate::symbols::is_known_function(name) {
                format!("\\{}\\left({}\\right)", name, expr_to_latex_prec(arg, 0))
            } else {
                format!(
                    "\\operatorname{{{}}}\\left({}\\right)",
                    name.replace('_', "\\_"),
                    expr_to_latex_prec(arg, 0)
                )
            }
        }
        Expr::CallMulti(name, args) => {
            let rendered: Vec<String> = args.iter().map(|a| expr_to_latex_prec(a, 0)).collect();
            let head = if crate::symbols::is_known_function(name) {
                format!("\\{}", name)
            } else {
                format!("\\operatorname{{{}}}", name.replace('_', "\\_"))
            };
            format!("{}\\left({}\\right)", head, rendered.join(", "))
        }
        Expr::Index(base, indices) => {
            let idxs: Vec<String> = indices.iter().map(|e| expr_to_latex_prec(e, 0)).collect();
            format!(
                "{}\\left[{}\\right]",
                expr_to_latex_prec(base, 4),
                idxs.join(", ")
            )
        }
        Expr::Abs(a) => format!("\\left|{}\\right|", expr_to_latex_prec(a, 0)),
        Expr::Factorial(a) => format!("{}!", expr_to_latex_prec(a, 4)),
        Expr::Equation(l, r) => format!("{} = {}", expr_to_latex_prec(l, 0), expr_to_latex_prec(r, 0)),
        Expr::Compare(l, op, r) => format!(
            "{} {} {}",
            expr_to_latex_prec(l, 0),
            op.latex(),
            expr_to_latex_prec(r, 0)
        ),
        Expr::ExactInt(s) => s.clone(),
        Expr::Piecewise(branches) => {
            let rows: Vec<String> = branches
                .iter()
                .map(|(v, c)| format!("{} & {}", expr_to_latex_prec(v, 0), cond_to_latex(c)))
                .collect();
            format!("\\begin{{cases}} {} \\end{{cases}}", rows.join(" \\\\ "))
        }
        _ => String::new(),
    }
}

fn cond_to_latex(cond: &Condition) -> String {
    match cond {
        Condition::Always => "\\text{otherwise}".into(),
        Condition::Compare(l, op, r) => format!(
            "{} {} {}",
            expr_to_latex_prec(l, 0),
            op.latex(),
            expr_to_latex_prec(r, 0)
        ),
        Condition::And(a, b) => format!("{} \\land {}", cond_to_latex(a), cond_to_latex(b)),
        Condition::Or(a, b) => format!("{} \\lor {}", cond_to_latex(a), cond_to_latex(b)),
    }
}

pub fn expr_to_mathlist(expr: &Expr) -> MathList {
    parse_latex(&expr_to_latex(expr))
}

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
