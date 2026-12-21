use std::collections::{BTreeSet, HashMap};

use serde::{Deserialize, Serialize};

use crate::ast::Node;
use crate::calculus::substitute;
use crate::cas::{expr_to_latex, mathlist_to_expr, Expr};
use crate::complex::{eval_complex, Complex};
use crate::linalg::Matrix;
use crate::parser::parse_auto;
use crate::units::{eval_quantity, Quantity};

/// Evaluated value of a single worksheet cell.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind")]
pub enum WorksheetValue {
    Quantity(Quantity),
    Complex(Complex),
    Matrix(Matrix),
    FunctionDef {
        name: String,
        param: String,
        body_latex: String,
    },
    Comment(String),
    Empty,
    Error(String),
}

impl WorksheetValue {
    pub fn display_string(&self, target_unit: Option<&str>) -> String {
        match self {
            WorksheetValue::Quantity(q) => {
                if let Some(u) = target_unit.filter(|s| !s.trim().is_empty()) {
                    match q.convert_to(u) {
                        Ok(val) => format!("{} {}", fmt_val(val), u.trim()),
                        Err(e) => format!("Hata: {}", e),
                    }
                } else {
                    q.format_pretty()
                }
            }
            WorksheetValue::Complex(z) => z.format_latex(),
            WorksheetValue::Matrix(m) => format!(
                "{}×{} matris{}",
                m.rows,
                m.cols,
                m.determinant()
                    .map(|d| format!(" (det = {})", fmt_val(d)))
                    .unwrap_or_default()
            ),
            WorksheetValue::FunctionDef { name, param, body_latex } => {
                format!("{}({}) = {}", name, param, body_latex)
            }
            WorksheetValue::Comment(s) => s.clone(),
            WorksheetValue::Empty => String::new(),
            WorksheetValue::Error(e) => format!("Hata: {}", e),
        }
    }
}

/// A single row in a reactive Mathcad/SMath-style calculation sheet.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WorksheetRow {
    pub id: usize,
    pub title: String,
    pub input: String,
    /// Optional target output unit (e.g., `"kJ"`, `"MPa"`, `"km/h"`).
    pub target_unit: Option<String>,
    pub defined_name: Option<String>,
    pub value: WorksheetValue,
    pub display_result: String,
    pub latex_preview: String,
}

/// Live reactive calculation sheet where modifying any upstream variable or function
/// automatically recalculates all downstream dependent formulas.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct MathWorksheet {
    pub name: String,
    pub rows: Vec<WorksheetRow>,
    next_id: usize,
}

impl MathWorksheet {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            rows: Vec::new(),
            next_id: 1,
        }
    }

    /// Create a pre-populated engineering demonstration worksheet (kinetic energy & stress).
    pub fn demo_engineering() -> Self {
        let mut ws = Self::new("Mühendislik Hesap Sayfası");
        ws.add_row("Kütle", "m = 15 kg", None);
        ws.add_row("Hız", "v = 12 m/s", None);
        ws.add_row("Kinetik Enerji", "E = 0.5 * m * v^2", Some("kJ".into()));
        ws.add_row("Kuvvet", "F = 2500 N", None);
        ws.add_row("Kesit Alanı", "A = 0.005 m^2", None);
        ws.add_row("Normal Gerilme", "sigma = F / A", Some("MPa".into()));
        ws.add_row("Özel Fonksiyon", "f(x) = x^2 + 2*x + 1", None);
        ws.add_row("Fonksiyon Değeri", "y = f(4)", None);
        ws.recalculate();
        ws
    }

    pub fn add_row(
        &mut self,
        title: impl Into<String>,
        input: impl Into<String>,
        target_unit: Option<String>,
    ) -> usize {
        let id = self.push_row(title.into(), input.into(), target_unit);
        self.recalculate();
        id
    }

    pub fn replace_rows(&mut self, rows: Vec<(String, String, Option<String>)>) {
        self.rows.clear();
        self.next_id = 1;
        for (title, input, unit) in rows {
            self.push_row(title, input, unit);
        }
        self.recalculate();
    }

    fn push_row(&mut self, title: String, input: String, target_unit: Option<String>) -> usize {
        let id = self.next_id;
        self.next_id += 1;
        self.rows.push(WorksheetRow {
            id,
            title,
            input,
            target_unit,
            defined_name: None,
            value: WorksheetValue::Empty,
            display_result: String::new(),
            latex_preview: String::new(),
        });
        id
    }

    pub fn set_row_input(&mut self, idx: usize, input: impl Into<String>) {
        if let Some(row) = self.rows.get_mut(idx) {
            row.input = input.into();
            self.recalculate();
        }
    }

    pub fn set_row_unit(&mut self, idx: usize, unit: Option<String>) {
        if let Some(row) = self.rows.get_mut(idx) {
            row.target_unit = unit.filter(|u| !u.trim().is_empty());
            self.recalculate();
        }
    }

    pub fn remove_row(&mut self, idx: usize) {
        if idx < self.rows.len() {
            self.rows.remove(idx);
            self.recalculate();
        }
    }

    /// Re-evaluate every row sequentially, propagating variables, units, complex numbers,
    /// matrices, and user-defined functions.
    pub fn recalculate(&mut self) {
        let mut qty_vars: HashMap<String, Quantity> = HashMap::new();
        let mut complex_vars: HashMap<String, Complex> = HashMap::new();
        let mut scalar_vars: HashMap<String, f64> = HashMap::new();
        let mut matrix_vars: HashMap<String, Matrix> = HashMap::new();
        let mut user_funcs: HashMap<String, (String, Expr)> = HashMap::new();

        for row in &mut self.rows {
            row.defined_name = None;
            let raw = row.input.trim();
            if raw.is_empty() {
                row.value = WorksheetValue::Empty;
                row.display_result.clear();
                row.latex_preview.clear();
                continue;
            }
            if let Some(comment) = raw.strip_prefix('#').or_else(|| raw.strip_prefix("//")) {
                row.value = WorksheetValue::Comment(comment.trim().to_string());
                row.display_result = comment.trim().to_string();
                row.latex_preview = format!("\\text{{{}}}", comment.trim());
                continue;
            }

            // Optional inline unit conversion syntax: `<expr> in <unit>` or `<expr> -> <unit>`
            let (expr_str, inline_unit) = split_inline_unit(raw);
            let effective_unit = inline_unit.or_else(|| row.target_unit.clone());

            // Check for function definition: `f(x) = <rhs>`
            if let Some((fname, param, rhs_str)) = parse_function_def(expr_str) {
                let rhs_ast = parse_auto(rhs_str);
                match mathlist_to_expr(&rhs_ast) {
                    Ok(body_expr) => {
                        let body_latex = expr_to_latex(&body_expr);
                        user_funcs.insert(fname.clone(), (param.clone(), body_expr));
                        row.defined_name = Some(fname.clone());
                        row.latex_preview = format!("{}({}) = {}", fname, param, body_latex);
                        row.value = WorksheetValue::FunctionDef {
                            name: fname,
                            param,
                            body_latex,
                        };
                        row.display_result = row.value.display_string(None);
                    }
                    Err(e) => {
                        row.value = WorksheetValue::Error(e);
                        row.display_result = row.value.display_string(None);
                    }
                }
                continue;
            }

            // Check for simple assignment: `<ident> = <rhs>`
            let (lhs_name, rhs_str) = split_assignment(expr_str);
            let rhs_ast = parse_auto(rhs_str);
            row.latex_preview = if let Some(ref name) = lhs_name {
                format!("{} = {}", name, crate::export::to_latex(&rhs_ast))
            } else {
                crate::export::to_latex(&rhs_ast)
            };

            // Fast-path: literal physical quantity `<number> <unit>` (e.g. `12 m/s`, `15 kg`, `0.005 m^2`)
            // so user variables like `m` (mass), `s` (displacement), `A` (area) never shadow units!
            if let Some(mut q) = try_parse_literal_quantity(rhs_str) {
                if let Some(ref u) = effective_unit
                    && q.convert_to(u).is_ok() {
                        q.display_unit = Some(u.clone());
                    }
                if let Some(ref name) = lhs_name {
                    qty_vars.insert(name.clone(), q.clone());
                    scalar_vars.insert(name.clone(), q.si_value);
                    complex_vars.insert(name.clone(), Complex::from_real(q.si_value));
                    row.defined_name = Some(name.clone());
                }
                row.display_result = WorksheetValue::Quantity(q.clone())
                    .display_string(effective_unit.as_deref());
                row.value = WorksheetValue::Quantity(q);
                continue;
            }

            // Check if RHS is a matrix literal
            if rhs_ast.nodes.len() == 1
                && let Node::Matrix { rows: mrows, .. } = &rhs_ast.nodes[0] {
                    match Matrix::from_mathlist_rows(mrows, &scalar_vars) {
                        Ok(mat) => {
                            if let Some(ref name) = lhs_name {
                                matrix_vars.insert(name.clone(), mat.clone());
                                row.defined_name = Some(name.clone());
                            }
                            row.value = WorksheetValue::Matrix(mat);
                            row.display_result = row.value.display_string(None);
                            continue;
                        }
                        Err(e) => {
                            row.value = WorksheetValue::Error(e);
                            row.display_result = row.value.display_string(None);
                            continue;
                        }
                    }
                }

            // Parse RHS expression and inline any user-defined function calls `f(arg)`
            match mathlist_to_expr(&rhs_ast) {
                Ok(parsed) => {
                    let expanded = expand_user_functions(&parsed, &user_funcs, 0);

                    // Try complex evaluation if expression references `i` or complex variables
                    let uses_i = expr_uses_complex(&expanded, &complex_vars);
                    if uses_i {
                        match eval_complex(&expanded, &complex_vars) {
                            Ok(z) => {
                                if let Some(ref name) = lhs_name {
                                    complex_vars.insert(name.clone(), z);
                                    if z.is_real() {
                                        scalar_vars.insert(name.clone(), z.re);
                                        qty_vars.insert(name.clone(), Quantity::dimensionless(z.re));
                                    }
                                    row.defined_name = Some(name.clone());
                                }
                                row.value = WorksheetValue::Complex(z);
                                row.display_result = row.value.display_string(None);
                                continue;
                            }
                            Err(e) => {
                                row.value = WorksheetValue::Error(e);
                                row.display_result = row.value.display_string(None);
                                continue;
                            }
                        }
                    }

                    // Standard unit-aware quantity evaluation
                    match eval_quantity(&expanded, &qty_vars) {
                        Ok(mut q) => {
                            if let Some(ref u) = effective_unit
                                && q.convert_to(u).is_ok() {
                                    q.display_unit = Some(u.clone());
                                }
                            if let Some(ref name) = lhs_name {
                                qty_vars.insert(name.clone(), q.clone());
                                scalar_vars.insert(name.clone(), q.si_value);
                                complex_vars.insert(name.clone(), Complex::from_real(q.si_value));
                                row.defined_name = Some(name.clone());
                            }
                            row.display_result = WorksheetValue::Quantity(q.clone())
                                .display_string(effective_unit.as_deref());
                            row.value = WorksheetValue::Quantity(q);
                        }
                        Err(e) => {
                            // Check if it's a matrix reference name
                            if let Expr::Var(ref mname) = expanded
                                && let Some(m) = matrix_vars.get(mname) {
                                    row.value = WorksheetValue::Matrix(m.clone());
                                    row.display_result = row.value.display_string(None);
                                    continue;
                                }
                            row.value = WorksheetValue::Error(e);
                            row.display_result = row.value.display_string(None);
                        }
                    }
                }
                Err(e) => {
                    row.value = WorksheetValue::Error(e);
                    row.display_result = row.value.display_string(None);
                }
            }
        }
    }
}

fn try_parse_literal_quantity(s: &str) -> Option<Quantity> {
    let trimmed = s.trim();
    // Require whitespace separation between leading numeric literal and unit spec, e.g. `12 m/s`, `15 kg`, `0.005 m^2`
    let ws_idx = trimmed.find(char::is_whitespace)?;
    let num_part = trimmed[..ws_idx].trim();
    let raw_unit = trimmed[ws_idx..].trim();
    let raw_unit = raw_unit.strip_prefix('*').map(str::trim).unwrap_or(raw_unit);
    if raw_unit.is_empty()
        || raw_unit.contains('+')
        || raw_unit.contains('-')
        || raw_unit.contains('=')
        || raw_unit.contains('(')
    {
        return None;
    }
    let unit_norm = raw_unit.replace("**", "^").replace(" / ", "/").replace(" * ", "*");
    let val: f64 = num_part.parse().ok()?;
    Quantity::with_unit(val, &unit_norm).ok()
}

fn split_inline_unit(s: &str) -> (&str, Option<String>) {
    if let Some((left, right)) = s.rsplit_once(" in ") {
        let u = right.trim();
        if !u.is_empty() && !u.contains('=') {
            return (left.trim(), Some(u.to_string()));
        }
    }
    if let Some((left, right)) = s.rsplit_once("->") {
        let u = right.trim();
        if !u.is_empty() && !u.contains('=') {
            return (left.trim(), Some(u.to_string()));
        }
    }
    (s, None)
}

fn parse_function_def(s: &str) -> Option<(String, String, &str)> {
    let (lhs, rhs) = s.split_once('=')?;
    let lhs = lhs.trim();
    if lhs.contains("==") || rhs.starts_with('=') {
        return None;
    }
    let open = lhs.find('(')?;
    let close = lhs.rfind(')')?;
    if close != lhs.len() - 1 || close <= open + 1 {
        return None;
    }
    let fname = lhs[..open].trim();
    let param = lhs[open + 1..close].trim();
    if fname.is_empty()
        || !fname.chars().all(|c| c.is_alphanumeric() || c == '_')
        || param.is_empty()
        || !param.chars().all(|c| c.is_alphanumeric() || c == '_')
    {
        return None;
    }
    Some((fname.to_string(), param.to_string(), rhs.trim()))
}

fn split_assignment(s: &str) -> (Option<String>, &str) {
    if let Some((lhs, rhs)) = s.split_once('=') {
        let l = lhs.trim();
        if !rhs.starts_with('=')
            && !l.is_empty()
            && !l.ends_with('<')
            && !l.ends_with('>')
            && !l.ends_with('!')
            && l.chars().all(|c| c.is_alphanumeric() || c == '_' || !c.is_ascii())
            && !l.chars().next().unwrap().is_ascii_digit()
        {
            return (Some(l.to_string()), rhs.trim());
        }
    }
    (None, s)
}

fn expand_user_functions(
    expr: &Expr,
    funcs: &HashMap<String, (String, Expr)>,
    depth: usize,
) -> Expr {
    if depth > 8 {
        return expr.clone();
    }
    match expr {
        Expr::Call(name, arg) => {
            let expanded_arg = expand_user_functions(arg, funcs, depth + 1);
            if let Some((param, body)) = funcs.get(name) {
                let inlined = substitute(body, param, &expanded_arg);
                return expand_user_functions(&inlined, funcs, depth + 1);
            }
            Expr::Call(name.clone(), Box::new(expanded_arg))
        }
        Expr::Neg(a) => Expr::Neg(Box::new(expand_user_functions(a, funcs, depth + 1))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(expand_user_functions(a, funcs, depth + 1)),
            Box::new(expand_user_functions(b, funcs, depth + 1)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(expand_user_functions(a, funcs, depth + 1)),
            Box::new(expand_user_functions(b, funcs, depth + 1)),
        ),
        Expr::Mul(a, b) => {
            // Parser often parses `f(x)` for unknown `f` as `Mul(Var("f"), arg)`!
            if let Expr::Var(fname) = a.as_ref()
                && let Some((param, body)) = funcs.get(fname) {
                    let expanded_arg = expand_user_functions(b, funcs, depth + 1);
                    let inlined = substitute(body, param, &expanded_arg);
                    return expand_user_functions(&inlined, funcs, depth + 1);
                }
            Expr::Mul(
                Box::new(expand_user_functions(a, funcs, depth + 1)),
                Box::new(expand_user_functions(b, funcs, depth + 1)),
            )
        }
        Expr::Div(a, b) => Expr::Div(
            Box::new(expand_user_functions(a, funcs, depth + 1)),
            Box::new(expand_user_functions(b, funcs, depth + 1)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(expand_user_functions(a, funcs, depth + 1)),
            Box::new(expand_user_functions(b, funcs, depth + 1)),
        ),
        Expr::Abs(a) => Expr::Abs(Box::new(expand_user_functions(a, funcs, depth + 1))),
        other => other.clone(),
    }
}

fn expr_uses_complex(expr: &Expr, complex_vars: &HashMap<String, Complex>) -> bool {
    let mut vars = BTreeSet::new();
    collect_vars_ws(expr, &mut vars);
    if vars.contains("i") {
        return true;
    }
    vars.iter()
        .any(|v| complex_vars.get(v).is_some_and(|z| !z.is_real()))
}

fn collect_vars_ws(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Var(v) => {
            out.insert(v.clone());
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => {
            collect_vars_ws(a, out);
        }
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b)
        | Expr::Compare(a, _, b) => {
            collect_vars_ws(a, out);
            collect_vars_ws(b, out);
        }
        _ => {}
    }
}

fn fmt_val(v: f64) -> String {
    if !v.is_finite() {
        return format!("{}", v);
    }
    if (v - v.round()).abs() < 1e-10 && v.abs() < 1e12 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{:.6}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}
