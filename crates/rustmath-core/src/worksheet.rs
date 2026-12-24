use std::collections::{BTreeSet, HashMap};

use serde::{Deserialize, Serialize};

use crate::ast::Node;
use crate::calculus::substitute;
use crate::cas::{expr_to_latex, mathlist_to_expr, Expr};
use crate::complex::{eval_complex, Complex};
use crate::evaluation_scope::{self, Scope};
use crate::linalg::Matrix;
use crate::parser::parse_auto;
use crate::units::{fmt_qty, eval_quantity, Quantity};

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
    /// Result with free variables, such as a derivative.
    Symbolic { text: String },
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
                        Ok(val) => format!("{} {}", fmt_qty(val), u.trim()),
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
                    .map(|d| format!(" (det = {})", fmt_qty(d)))
                    .unwrap_or_default()
            ),
            WorksheetValue::FunctionDef { name, param, body_latex } => {
                format!("{}({}) = {}", name, param, body_latex)
            }
            WorksheetValue::Symbolic { text } => text.clone(),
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

        // The scope engine covers what the unit engine below cannot: matrix algebra, sums,
        // calculus, functions of several variables.
        let mut scope = Scope::default();
        let mut assigned: Option<String> = None;
        for index in 0..=self.rows.len() {
            if index > 0 {
                let row = &mut self.rows[index - 1];
                complete_row(row, &mut scope);
                if let Some(name) = &row.defined_name {
                    match &row.value {
                        WorksheetValue::Quantity(q) => {
                            qty_vars.insert(name.clone(), q.clone());
                            scalar_vars.insert(name.clone(), q.si_value);
                            complex_vars.insert(name.clone(), Complex::from_real(q.si_value));
                        }
                        WorksheetValue::Complex(z) => {
                            complex_vars.insert(name.clone(), *z);
                            if !z.is_real() {
                                qty_vars.remove(name);
                                scalar_vars.remove(name);
                            }
                        }
                        WorksheetValue::Matrix(m) => {
                            matrix_vars.insert(name.clone(), m.clone());
                        }
                        _ => {}
                    }
                    let single = matches!(&row.value,
                        WorksheetValue::FunctionDef { param, .. } if !param.contains(','));
                    if !single {
                        user_funcs.remove(name);
                    }
                }
            }
            // Later rows must see the latest definition only: neither the value from before a
            // failed redefinition nor one left over from a different kind of value.
            if let Some(name) = assigned.take() {
                let value = &self.rows[index - 1].value;
                if matches!(value, WorksheetValue::Error(_) | WorksheetValue::Matrix(_)
                    | WorksheetValue::Symbolic { .. }) {
                    scalar_vars.remove(&name);
                    qty_vars.remove(&name);
                    complex_vars.remove(&name);
                }
                if !matches!(value, WorksheetValue::Matrix(_)) {
                    matrix_vars.remove(&name);
                }
            }
            let Some(row) = self.rows.get_mut(index) else {
                break;
            };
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
                if let Err(error) = crate::evaluation_scope::check_variable_binding(&fname)
                    .and_then(|_| crate::evaluation_scope::check_variable_binding(&param))
                {
                    row.latex_preview.clear();
                    row.value = WorksheetValue::Error(error);
                    row.display_result = row.value.display_string(None);
                    continue;
                }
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
            assigned.clone_from(&lhs_name);
            if let Some(name) = &lhs_name
                && let Err(error) = crate::evaluation_scope::check_variable_binding(name)
            {
                row.latex_preview.clear();
                row.value = WorksheetValue::Error(error);
                row.display_result = row.value.display_string(None);
                continue;
            }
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

                    // `A*A` with a matrix `A` must not be read as square amperes.
                    let mut names = BTreeSet::new();
                    crate::cas::collect_vars(&expanded, &mut names);
                    if !matches!(expanded, Expr::Var(_))
                        && names.iter().any(|name| matrix_vars.contains_key(name))
                    {
                        row.value = WorksheetValue::Error("Matris ifadesi hesaplanamadı".into());
                        row.display_result = row.value.display_string(None);
                        continue;
                    }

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
                    let typed = crate::units::eval_quantity_typed(rhs_str, &qty_vars, |e| {
                        expand_user_functions(&e, &user_funcs, 0)
                    });
                    match typed.or_else(|_| eval_quantity(&expanded, &qty_vars)) {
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

/// Hand a row that the unit engine could not evaluate to the scope engine, and keep the
/// scope's definitions in step with the worksheet.
fn complete_row(row: &mut WorksheetRow, scope: &mut Scope) {
    const RESULT: &str = "rustmath_row_result";
    let raw = row.input.trim();
    let (source, inline_unit) = split_inline_unit(raw);
    let unit = inline_unit.or_else(|| row.target_unit.clone());
    let unfinished = match &row.value {
        WorksheetValue::Error(_) => true,
        WorksheetValue::Quantity(q) => !q.si_value.is_finite(),
        _ => false,
    };
    if !unfinished {
        if matches!(row.value, WorksheetValue::FunctionDef { .. }) {
            scope.evaluate(source);
        } else if let Some(name) = &row.defined_name {
            scope.bind_value(name, &row.value);
        }
        return;
    }

    if let Some((name, params, body)) = evaluation_scope::split_function_assignment(source) {
        if params.len() > 1 && scope.evaluate(source).3.is_empty() {
            let body_latex = crate::export::to_latex(&parse_auto(body));
            let param = params.join(", ");
            row.latex_preview = format!("{name}({param}) = {body_latex}");
            row.defined_name = Some(name.to_string());
            row.value = WorksheetValue::FunctionDef { name: name.to_string(), param, body_latex };
            row.display_result = row.value.display_string(None);
        }
        return;
    }

    let (name, rhs) = split_assignment(source);
    if let Some(name) = &name
        && evaluation_scope::check_variable_binding(name).is_err()
    {
        return;
    }
    let target = name.as_deref().unwrap_or(RESULT);
    let refers_to_symbolic = {
        let mut names = BTreeSet::new();
        if let Ok(expr) = mathlist_to_expr(&parse_auto(rhs)) {
            crate::cas::collect_vars(&expr, &mut names);
        }
        names.iter().any(|name| scope.symbolic.contains_key(name))
    };
    let calculus = rhs.split_once('(').is_some_and(|(call, _)| {
        matches!(call.trim(), "diff" | "derivative" | "integrate" | "integral")
    });
    let error = scope.evaluate(&format!("{target} = {rhs}")).3;
    let value = scope.value_of(target).filter(|value| match value {
        // An undefined name is an error in a worksheet, not a symbolic result.
        WorksheetValue::Symbolic { .. } => calculus || refers_to_symbolic,
        WorksheetValue::Quantity(q) => q.si_value.is_finite(),
        _ => true,
    });
    match value {
        Some(mut value) if error.is_empty() => {
            if let WorksheetValue::Quantity(q) = &mut value
                && let Some(unit) = &unit
                && q.convert_to(unit).is_ok()
            {
                q.display_unit = Some(unit.clone());
            }
            row.display_result = value.display_string(unit.as_deref());
            row.value = value;
            row.defined_name = name.clone();
        }
        _ => {
            scope.forget(target);
            let vague = match &row.value {
                WorksheetValue::Error(e) => e.contains("birim motorunda") || e.contains("Matris ifadesi"),
                _ => true,
            };
            if vague {
                let reason = if error.is_empty() { "Tanımsız sonuç".to_string() } else { error };
                row.value = WorksheetValue::Error(reason);
                row.display_result = row.value.display_string(None);
            }
            row.defined_name = None;
        }
    }
    scope.forget(RESULT);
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
    if (s.contains(":=") || s.contains('≔'))
        && let Some((name, rhs)) = evaluation_scope::split_assignment(s)
    {
        return (Some(name.to_string()), rhs);
    }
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
    // Parser often parses `f(x)` for unknown `f` as `Mul(Var("f"), arg)`!
    if let Expr::Mul(a, b) = expr
        && let Expr::Var(fname) = a.as_ref()
        && let Some((param, body)) = funcs.get(fname)
    {
        let expanded_arg = expand_user_functions(b, funcs, depth);
        let inlined = substitute(body, param, &expanded_arg);
        return expand_user_functions(&inlined, funcs, depth + 1);
    }
    match expr {
        Expr::Call(name, arg) => {
            let expanded_arg = expand_user_functions(arg, funcs, depth);
            if let Some((param, body)) = funcs.get(name) {
                let inlined = substitute(body, param, &expanded_arg);
                return expand_user_functions(&inlined, funcs, depth + 1);
            }
            Expr::Call(name.clone(), Box::new(expanded_arg))
        }
        other => other.map_children(&mut |child| expand_user_functions(child, funcs, depth)),
    }
}

fn expr_uses_complex(expr: &Expr, complex_vars: &HashMap<String, Complex>) -> bool {
    let mut vars = BTreeSet::new();
    crate::cas::collect_vars(expr, &mut vars);
    if vars.contains("i") {
        return true;
    }
    vars.iter()
        .any(|v| complex_vars.get(v).is_some_and(|z| !z.is_real()))
}
