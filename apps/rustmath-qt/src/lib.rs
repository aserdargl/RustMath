use std::collections::HashMap;
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_void};
use std::ptr;

mod symbolic;
mod automatic;
mod engineering;

use rustmath_core::{
    analyze_mathlist, curl, differentiate, divergence, eval, eval_interval,
    expand, factor_expr, find_roots, generate_code, generate_lean4_theorem,
    gradient, hessian, jacobian, laplacian, laurent_series, mathlist_to_expr,
    mean, median, normal_cdf, normal_pdf, parse_auto, partial_fractions,
    simplify_with_assumptions,
    solve_ode_rk45, std_dev, symbolic_integrate, symbolic_limit,
    taylor_series, to_asciimath, to_clipboard_html_mathml, to_latex,
    to_lean4, to_mathml, to_omml, to_typst, variance, Assumption, AssumptionContext,
    DelimiterKind, Expr, Interval, LimitPoint, Matrix, MatrixKind, Node, TargetLang,
};
use rustmath_editor::{MathEditor};
use rustmath_lean::{
    verify_lean4_code, warmup_lean4_server, Lean4VerifyResult,
};
use rustmath_layout::{
    layout_math, render_pdf, render_png, render_rgba, DefaultMetrics, DrawItem,
    OpenTypeMathFont,
};

#[repr(C)]
pub struct RmImage {
    pub px_w: u32,
    pub px_h: u32,
    pub logical_w: f32,
    pub logical_h: f32,
    pub pad: f32,
    pub caret_x: f32,
    pub caret_y: f32,
    pub caret_h: f32,
    pub has_caret: i32,
    pub rgba: *mut u8,
    pub len: usize,
}

impl RmImage {
    fn empty() -> Self {
        Self {
            px_w: 0,
            px_h: 0,
            logical_w: 0.0,
            logical_h: 0.0,
            pad: 0.0,
            caret_x: 0.0,
            caret_y: 0.0,
            caret_h: 0.0,
            has_caret: 0,
            rgba: ptr::null_mut(),
            len: 0,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SheetEngine {
    RustCas,
    Lean4,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CellKind {
    Equation,
    Note,
}

struct MathCell {
    row_height: Option<i32>,
    worksheet_id: Option<String>,
    // Original plain-text input and its initial editor representation.
    origin: Option<(String, rustmath_core::MathList)>,
    kind: CellKind,
    note_text: String,
    editor: MathEditor,
    lean_code: String,
    lean_custom_edited: bool,
    lean_result: Option<Lean4VerifyResult>,
}

fn parse_finite(text: &str) -> Option<f64> {
    text.trim().parse::<f64>().ok().filter(|n| n.is_finite())
}

// Text is a readable companion for legacy readers. Only the tree is authoritative.
fn companion_text(root: &rustmath_core::MathList) -> String {
    rustmath_core::to_unicode_plain(root).replace('−', "-")
}

fn editor_from_input(input: &str) -> MathEditor {
    if input.starts_with('{') && let Ok(tree) = serde_json::from_str(input) {
        return MathEditor::from_nodes(tree);
    }
    MathEditor::from_auto(input)
}

/// # Safety
/// The engine must be live, and exclusively borrowed for cut operations.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_math_payload(e: *mut RustMathEngine, row: i32, selection: bool, cut: bool) -> *mut c_char {
    let engine = unsafe { &mut *e };
    let Some(cell) = engine.sheet_mut().cells.get_mut(row as usize) else { return ptr::null_mut(); };
    let list = if cut { cell.editor.cut_nodes() } else if selection {
        cell.editor.copy_nodes()
    } else { cell.editor.root.clone() };
    if cut { engine.sync_lean_if_needed(row as usize); }
    to_c_str(serde_json::json!({
        "math":list, "text":rustmath_core::to_unicode_plain(&list), "expression":companion_text(&list)
    }).to_string())
}

/// # Safety
/// Engine must be exclusively borrowed and json must be a readable C string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_paste_math(e: *mut RustMathEngine, row: i32, json: *const c_char) -> bool {
    let Ok(list) = serde_json::from_str::<rustmath_core::MathList>(from_c_str(json)) else { return false; };
    let engine = unsafe { &mut *e };
    let Some(cell) = engine.sheet_mut().cells.get_mut(row as usize) else { return false; };
    cell.editor.paste_nodes(list);
    engine.sync_lean_if_needed(row as usize);
    true
}

impl MathCell {
    fn source(&self) -> String {
        if let Some((source, initial)) = &self.origin
            && initial == &self.editor.root { return source.clone(); }
        companion_text(&self.editor.root)
    }

    fn duplicate_equation(&self) -> Self {
        let mut copy = Self::equation("");
        copy.editor.paste_nodes(self.editor.root.clone());
        copy.editor.clear_history();
        copy.origin = self.origin.clone();
        copy.row_height = self.row_height;
        copy.lean_code = generate_lean4_theorem(&copy.editor.root, "rustmath_thm");
        copy
    }

    fn equation(latex: &str) -> Self {
        let editor = if latex.is_empty() { MathEditor::new() } else { MathEditor::from_latex(latex) };
        let lean_code = generate_lean4_theorem(&editor.root, "rustmath_thm");
        Self {
            worksheet_id: None,
            row_height: None,
            origin: None,
            kind: CellKind::Equation,
            note_text: String::new(),
            editor,
            lean_code,
            lean_custom_edited: false,
            lean_result: None,
        }
    }

    fn note(text: &str) -> Self {
        Self {
            worksheet_id: None,
            row_height: None,
            origin: None,
            kind: CellKind::Note,
            note_text: text.to_string(),
            editor: MathEditor::new(),
            lean_code: String::new(),
            lean_custom_edited: false,
            lean_result: None,
        }
    }

    fn refresh_lean_code(&mut self, row_index: usize) {
        if self.kind == CellKind::Equation {
            self.lean_code =
                generate_lean4_theorem(&self.editor.root, &format!("eq_{}", row_index + 1));
            self.lean_custom_edited = false;
            self.lean_result = None;
        }
    }
}

#[derive(Debug, Clone)]
enum VarDef {
    Numeric(f64),
    Symbolic(String),
}

struct CalcSheet {
    name: String,
    engine: SheetEngine,
    cells: Vec<MathCell>,
    active_cell: usize,
    variables: HashMap<String, VarDef>,
}

impl CalcSheet {
    fn demo_sheet() -> Self {
        let mut vars = HashMap::new();
        vars.insert("x".into(), VarDef::Numeric(2.0));
        vars.insert("a".into(), VarDef::Numeric(1.0));
        vars.insert("b".into(), VarDef::Numeric(-3.0));
        vars.insert("c".into(), VarDef::Numeric(2.0));
        vars.insert("k".into(), VarDef::Symbolic(String::new()));

        let cells = vec![
            MathCell::equation(r"\sin\left(x\right) + \frac{x^{2}}{4} - 1"),
            MathCell::equation(r"\int_{0}^{3} x^{2}\,dx"),
            MathCell::equation(
                r"\begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix}",
            ),
        ];

        Self {
            name: "Calculus Sheet".into(),
            engine: SheetEngine::RustCas,
            cells,
            active_cell: 0,
            variables: vars,
        }
    }

    fn lean_sheet() -> Self {
        let mut vars = HashMap::new();
        vars.insert("x".into(), VarDef::Symbolic(String::new()));
        vars.insert("y".into(), VarDef::Symbolic(String::new()));

        let mut c1 = MathCell::equation(r"\left(x + 1\right)^{2} = x^{2} + 2x + 1");
        c1.refresh_lean_code(0);
        let mut c2 = MathCell::equation(r"2 + 3 = 5");
        c2.refresh_lean_code(1);

        Self {
            name: "Lean 4".into(),
            engine: SheetEngine::Lean4,
            cells: vec![c1, c2],
            active_cell: 0,
            variables: vars,
        }
    }

    fn blank(name: String, engine: SheetEngine) -> Self {
        let mut vars = HashMap::new();
        vars.insert(
            "x".into(),
            if engine == SheetEngine::Lean4 {
                VarDef::Symbolic(String::new())
            } else {
                VarDef::Numeric(1.0)
            },
        );
        let mut c = MathCell::equation("");
        if engine == SheetEngine::Lean4 {
            c.refresh_lean_code(0);
        }
        Self {
            name,
            engine,
            cells: vec![c],
            active_cell: 0,
            variables: vars,
        }
    }

    fn numeric_vars(&self) -> HashMap<String, f64> {
        self.variables
            .iter()
            .filter(|(k, _)| rustmath_core::evaluation_scope::check_variable_binding(k).is_ok())
            .filter_map(|(k, v)| match v {
                VarDef::Numeric(n) => Some((k.clone(), *n)),
                VarDef::Symbolic(_) => None,
            })
            .collect()
    }

    fn symbolic_exprs(&self) -> HashMap<String, Expr> {
        let mut out = HashMap::new();
        for (k, v) in &self.variables {
            if let VarDef::Symbolic(raw) = v
                && rustmath_core::evaluation_scope::check_variable_binding(k).is_ok()
            {
                let trimmed = raw.trim();
                if !trimmed.is_empty() {
                    let ml = parse_auto(trimmed);
                    if let Ok(ex) = mathlist_to_expr(&ml) {
                        out.insert(k.clone(), ex);
                    }
                }
            }
        }
        out
    }

    fn sorted_var_names(&self) -> Vec<String> {
        let mut names: Vec<String> = self.variables.keys().cloned().collect();
        names.sort();
        names
    }

    fn scope_before(&self, row: usize) -> rustmath_core::evaluation_scope::Scope {
        self.scope_with_digits(row, 0)
    }

    /// `scope_before` that also shows its results with `digits` significant digits.
    fn scope_with_digits(&self, row: usize, digits: u32) -> rustmath_core::evaluation_scope::Scope {
        RESULT_DIGITS.set(digits);
        let mut scope = rustmath_core::evaluation_scope::Scope::default();
        scope.digits = (digits > 0).then_some(digits);
        for (name, value) in self.numeric_vars() {
            scope.bind_numeric(name, value);
        }
        scope.symbolic = self.symbolic_exprs();
        for (index, cell) in self.cells.iter().take(row).enumerate() {
            if cell.kind == CellKind::Equation {
                let source = cell.source();
                if rustmath_core::evaluation_scope::is_definition(&source) {
                    scope.evaluate_editor(index, &source, Some(&cell.editor.root));
                }
            }
        }
        scope
    }
}

/// Replace symbolic definitions, following definitions that use one another. Each pass is
/// simultaneous, so `a = b, b = a` swaps names instead of merging them.
fn apply_sym_map(expr: &Expr, sym_map: &HashMap<String, Expr>) -> Expr {
    let bindings: Vec<(&str, &Expr)> = sym_map.iter().map(|(name, value)| (name.as_str(), value)).collect();
    let mut cur = expr.clone();
    for _ in 0..4 {
        let next = rustmath_core::substitute_many(&cur, &bindings);
        if next == cur {
            break;
        }
        cur = next;
    }
    cur
}

pub struct RustMathEngine {
    sheets: Vec<CalcSheet>,
    active_sheet: usize,
    ot_font: Option<OpenTypeMathFont>,
    font_revision: u64,
    lean_rx: Option<std::sync::mpsc::Receiver<(usize, usize, String, Lean4VerifyResult)>>,
    lean_running: Option<(usize, usize)>,
    result_digits: u32,
}

impl RustMathEngine {
    /// Use the same face for rendering and pointer hit testing.
    pub fn set_formula_font(&mut self, font: Option<OpenTypeMathFont>) {
        self.ot_font = font;
        self.font_revision = self.font_revision.wrapping_add(1);
    }

    pub fn formula_font(&self) -> Option<&OpenTypeMathFont> {
        self.ot_font.as_ref()
    }

    /// Access the standalone formula editor for host-specific caret navigation.
    pub fn formula_editor_mut(&mut self) -> Option<&mut MathEditor> {
        let cells = &mut self.sheet_mut().cells;
        if cells.len() != 1 || cells[0].kind != CellKind::Equation {
            return None;
        }
        Some(&mut cells[0].editor)
    }

    fn new() -> Self {
        Self {
            sheets: vec![CalcSheet::demo_sheet(), CalcSheet::lean_sheet()],
            active_sheet: 0,
            ot_font: OpenTypeMathFont::from_embedded_or_system(),
            font_revision: 0,
            lean_rx: None,
            lean_running: None,
            result_digits: 0,
        }
    }

    fn sheet(&self) -> &CalcSheet {
        &self.sheets[self.active_sheet]
    }

    fn sheet_mut(&mut self) -> &mut CalcSheet {
        &mut self.sheets[self.active_sheet]
    }

    fn sync_lean_if_needed(&mut self, row: usize) {
        if self.sheet().engine == SheetEngine::Lean4
            && let Some(cell) = self.sheet_mut().cells.get_mut(row)
            {
                // Hand-written code stays, but its verdict no longer speaks for this formula.
                cell.lean_result = None;
                if !cell.lean_custom_edited {
                    cell.refresh_lean_code(row);
                }
            }
    }
}

#[allow(improper_ctypes)]
unsafe extern "C" {
    fn rustmath_qt_run_app(engine: *mut RustMathEngine) -> i32;
    fn rustmath_qt_create_studio(
        engine: *mut RustMathEngine,
        parent: *mut c_void,
        settings: *mut c_void,
    ) -> *mut c_void;
    fn rustmath_qt_save_studio(studio: *mut c_void);
}

/// Create a Studio widget on the host Qt GUI thread. The parent owns the widget.
///
/// # Safety
/// Both pointers must be live Qt objects in this process and on this thread.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_studio_create(parent: *mut c_void, settings: *mut c_void) -> *mut c_void {
    if parent.is_null() || settings.is_null() {
        return ptr::null_mut();
    }
    let engine = Box::into_raw(Box::new(RustMathEngine::new()));
    let studio = unsafe { rustmath_qt_create_studio(engine, parent, settings) };
    if studio.is_null() {
        unsafe { rm_drop_studio_engine(engine) };
    }
    studio
}

/// # Safety
/// The pointer must be a live widget returned by `rm_studio_create`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_studio_save(studio: *mut c_void) {
    if !studio.is_null() {
        unsafe { rustmath_qt_save_studio(studio) };
    }
}

/// # Safety
/// The pointer must be a Studio engine whose ownership is being released.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_drop_studio_engine(engine: *mut RustMathEngine) {
    unsafe { drop(Box::from_raw(engine)) };
}

/// # Safety
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_create_formula_engine(source: *const c_char) -> *mut RustMathEngine {
    let mut sheet = CalcSheet::blank(String::new(), SheetEngine::RustCas);
    sheet.cells[0].editor = editor_from_input(from_c_str(source));
    Box::into_raw(Box::new(RustMathEngine {
        sheets: vec![sheet],
        active_sheet: 0,
        ot_font: OpenTypeMathFont::from_embedded_or_system(),
        font_revision: 0,
        lean_rx: None,
        lean_running: None,
        result_digits: 0,
    }))
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_select_all(e: *mut RustMathEngine, row: i32) {
    if let Some(cell) = unsafe { &mut *e }.sheet_mut().cells.get_mut(row as usize) {
        cell.editor.select_all();
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_paste(e: *mut RustMathEngine, row: i32, text: *const c_char) {
    let engine = unsafe { &mut *e };
    if let Some(cell) = engine.sheet_mut().cells.get_mut(row as usize) {
        cell.editor.paste_nodes(parse_auto(from_c_str(text)));
        engine.sync_lean_if_needed(row as usize);
    }
}

/// Launch the native C++ Qt 6 Widgets RustMath application.
pub fn run() -> Result<(), String> {
    let engine = Box::into_raw(Box::new(RustMathEngine::new()));
    let code = unsafe { rustmath_qt_run_app(engine) };
    unsafe {
        drop(Box::from_raw(engine));
    }
    if code == 0 {
        Ok(())
    } else {
        Err(format!("Qt uygulaması çıkış kodu: {}", code))
    }
}

fn to_c_str(s: impl Into<String>) -> *mut c_char {
    let clean = s.into().replace('\0', "");
    CString::new(clean)
        .map(CString::into_raw)
        .unwrap_or(ptr::null_mut())
}

fn from_c_str<'a>(p: *const c_char) -> &'a str {
    if p.is_null() {
        return "";
    }
    unsafe { CStr::from_ptr(p).to_str().unwrap_or("") }
}

thread_local! {
    // Significant digits of the engine whose answer is being written; 0 is automatic.
    static RESULT_DIGITS: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}

/// Significant digits of displayed results, 0 for the automatic format. Stored values keep
/// their full precision.
/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_result_digits(e: *mut RustMathEngine, digits: i32) {
    unsafe { &mut *e }.result_digits = digits.clamp(0, 50) as u32;
}

fn format_result(v: f64) -> String {
    let digits = RESULT_DIGITS.get();
    if digits > 0 {
        return rustmath_core::evaluation_scope::format_digits(v, Some(digits));
    }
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

/// # Safety
/// Pass null or an unchanged RustMath-owned string exactly once, with no outstanding borrows.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_free_str(s: *mut c_char) {
    if !s.is_null() {
        unsafe {
            let _ = CString::from_raw(s);
        }
    }
}

/// # Safety
/// Pass an unchanged RustMath image exactly once, with no outstanding pixel borrows.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_free_image(img: RmImage) {
    if !img.rgba.is_null() {
        unsafe {
            drop(Box::from_raw(ptr::slice_from_raw_parts_mut(img.rgba, img.len)));
        }
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_sheet_count(e: *const RustMathEngine) -> i32 {
    unsafe { (*e).sheets.len() as i32 }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_active_sheet(e: *const RustMathEngine) -> i32 {
    unsafe { (*e).active_sheet as i32 }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_active_sheet(e: *mut RustMathEngine, idx: i32) {
    let eng = unsafe { &mut *e };
    if idx >= 0 && (idx as usize) < eng.sheets.len() {
        eng.active_sheet = idx as usize;
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_sheet_name(e: *const RustMathEngine, idx: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    if idx >= 0 && (idx as usize) < eng.sheets.len() {
        to_c_str(eng.sheets[idx as usize].name.clone())
    } else {
        to_c_str("")
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_sheet_name(e: *mut RustMathEngine, idx: i32, name: *const c_char) {
    let eng = unsafe { &mut *e };
    if idx >= 0 && (idx as usize) < eng.sheets.len() {
        eng.sheets[idx as usize].name = from_c_str(name).to_string();
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_sheet_is_lean(e: *const RustMathEngine, idx: i32) -> i32 {
    let eng = unsafe { &*e };
    if idx >= 0 && (idx as usize) < eng.sheets.len() {
        i32::from(eng.sheets[idx as usize].engine == SheetEngine::Lean4)
    } else {
        0
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_add_sheet(e: *mut RustMathEngine, is_lean: i32) -> i32 {
    let eng = unsafe { &mut *e };
    let n = eng.sheets.len() + 1;
    let engine = if is_lean != 0 {
        SheetEngine::Lean4
    } else {
        SheetEngine::RustCas
    };
    let name = if is_lean != 0 {
        format!("Lean {}", n)
    } else {
        format!("Sheet {}", n)
    };
    eng.sheets.push(CalcSheet::blank(name, engine));
    eng.active_sheet = eng.sheets.len() - 1;
    eng.active_sheet as i32
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_delete_sheet(e: *mut RustMathEngine, idx: i32) -> i32 {
    let eng = unsafe { &mut *e };
    if eng.sheets.len() <= 1 || idx < 0 || (idx as usize) >= eng.sheets.len() {
        return 0;
    }
    let idx = idx as usize;
    eng.sheets.remove(idx);
    if eng.active_sheet >= eng.sheets.len() {
        eng.active_sheet = eng.sheets.len() - 1;
    } else if eng.active_sheet > idx {
        eng.active_sheet -= 1;
    }
    1
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_duplicate_sheet(e: *mut RustMathEngine, idx: i32) -> i32 {
    let eng = unsafe { &mut *e };
    if idx < 0 || (idx as usize) >= eng.sheets.len() {
        return -1;
    }
    let src = &eng.sheets[idx as usize];
    let cells = src
        .cells
        .iter()
        .map(|c| {
            let mut copy = if c.kind == CellKind::Note {
                MathCell::note(&c.note_text)
            } else {
                c.duplicate_equation()
            };
            copy.lean_code = c.lean_code.clone();
            copy.lean_custom_edited = c.lean_custom_edited;
            copy
        })
        .collect();
    let copy_sheet = CalcSheet {
        name: format!("{} (Kopya)", src.name),
        engine: src.engine,
        cells,
        active_cell: src.active_cell,
        variables: src.variables.clone(),
    };
    eng.sheets.push(copy_sheet);
    eng.active_sheet = eng.sheets.len() - 1;
    eng.active_sheet as i32
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_sheet_lean(e: *mut RustMathEngine, idx: i32, is_lean: i32) {
    let eng = unsafe { &mut *e };
    if idx < 0 || (idx as usize) >= eng.sheets.len() {
        return;
    }
    let target = if is_lean != 0 {
        SheetEngine::Lean4
    } else {
        SheetEngine::RustCas
    };
    let sheet = &mut eng.sheets[idx as usize];
    if sheet.engine == target {
        return;
    }
    sheet.engine = target;
    if target == SheetEngine::Lean4 {
        for (i, cell) in sheet.cells.iter_mut().enumerate() {
            if cell.kind == CellKind::Equation && !cell.lean_custom_edited {
                cell.refresh_lean_code(i);
            }
        }
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_height(e: *const RustMathEngine, row: i32) -> i32 {
    unsafe { &*e }.sheet().cells.get(row as usize).and_then(|c| c.row_height).unwrap_or(-1)
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_row_height(e: *mut RustMathEngine, row: i32, height: i32) {
    if let Some(cell) = unsafe { &mut *e }.sheet_mut().cells.get_mut(row as usize) {
        cell.row_height = valid_row_height(height);
    }
}

// Missing follows the user preference. Zero fits the equation dynamically.
fn valid_row_height(height: i32) -> Option<i32> {
    // Match Qt's QWIDGETSIZE_MAX for saved and interactively resized rows.
    (height == 0 || (40..=16_777_215).contains(&height)).then_some(height)
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_count(e: *const RustMathEngine) -> i32 {
    unsafe { (*e).sheet().cells.len() as i32 }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_active_row(e: *const RustMathEngine) -> i32 {
    unsafe { (*e).sheet().active_cell as i32 }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_active_row(e: *mut RustMathEngine, idx: i32) {
    let eng = unsafe { &mut *e };
    if idx >= 0 && (idx as usize) < eng.sheet().cells.len() {
        eng.sheet_mut().active_cell = idx as usize;
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_is_note(e: *const RustMathEngine, row: i32) -> i32 {
    let eng = unsafe { &*e };
    eng.sheet()
        .cells
        .get(row as usize)
        .map(|c| i32::from(c.kind == CellKind::Note))
        .unwrap_or(0)
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_note_text(e: *const RustMathEngine, row: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    let txt = eng
        .sheet()
        .cells
        .get(row as usize)
        .map(|c| c.note_text.clone())
        .unwrap_or_default();
    to_c_str(txt)
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_row_note_text(e: *mut RustMathEngine, row: i32, text: *const c_char) {
    let eng = unsafe { &mut *e };
    if let Some(cell) = eng.sheet_mut().cells.get_mut(row as usize) {
        cell.note_text = from_c_str(text).to_string();
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_latex(e: *const RustMathEngine, row: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    let ltx = eng
        .sheet()
        .cells
        .get(row as usize)
        .map(|c| to_latex(&c.editor.root))
        .unwrap_or_default();
    to_c_str(ltx)
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_row_latex(e: *mut RustMathEngine, row: i32, latex: *const c_char) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(r) {
        cell.editor.set_value_auto(from_c_str(latex));
    }
    eng.sync_lean_if_needed(r);
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_add_row_after(
    e: *mut RustMathEngine,
    after_idx: i32,
    latex: *const c_char,
) -> i32 {
    let eng = unsafe { &mut *e };
    let len = eng.sheet().cells.len();
    let pos = if after_idx < 0 {
        len
    } else {
        (after_idx as usize + 1).min(len)
    };
    let mut cell = MathCell::equation("");
    cell.editor = editor_from_input(from_c_str(latex));
    if eng.sheet().engine == SheetEngine::Lean4 {
        cell.refresh_lean_code(pos);
    }
    eng.sheet_mut().cells.insert(pos, cell);
    eng.sheet_mut().active_cell = pos;
    pos as i32
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_add_note_after(
    e: *mut RustMathEngine,
    after_idx: i32,
    text: *const c_char,
) -> i32 {
    let eng = unsafe { &mut *e };
    let len = eng.sheet().cells.len();
    let pos = if after_idx < 0 {
        len
    } else {
        (after_idx as usize + 1).min(len)
    };
    eng.sheet_mut().cells.insert(pos, MathCell::note(from_c_str(text)));
    eng.sheet_mut().active_cell = pos;
    pos as i32
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_delete_row(e: *mut RustMathEngine, row: i32) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    if eng.sheet().cells.len() > 1 && r < eng.sheet().cells.len() {
        eng.sheet_mut().cells.remove(r);
        let new_len = eng.sheet().cells.len();
        if eng.sheet().active_cell >= new_len {
            eng.sheet_mut().active_cell = new_len - 1;
        }
    } else if !eng.sheet().cells.is_empty() {
        eng.sheet_mut().cells[0] = MathCell::equation("");
        eng.sheet_mut().active_cell = 0;
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_duplicate_row(e: *mut RustMathEngine, row: i32) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    if let Some(cell) = eng.sheet().cells.get(r) {
        let cloned = match cell.kind {
            CellKind::Equation => cell.duplicate_equation(),
            CellKind::Note => MathCell::note(&cell.note_text),
        };
        let pos = r + 1;
        eng.sheet_mut().cells.insert(pos, cloned);
        eng.sheet_mut().active_cell = pos;
        eng.sync_lean_if_needed(pos);
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_swap_rows(e: *mut RustMathEngine, a: i32, b: i32) {
    let eng = unsafe { &mut *e };
    let len = eng.sheet().cells.len();
    if a >= 0 && b >= 0 && (a as usize) < len && (b as usize) < len && a != b {
        eng.sheet_mut().cells.swap(a as usize, b as usize);
        if eng.sheet().active_cell == a as usize {
            eng.sheet_mut().active_cell = b as usize;
        } else if eng.sheet().active_cell == b as usize {
            eng.sheet_mut().active_cell = a as usize;
        }
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_render_row_image(
    e: *const RustMathEngine,
    row: i32,
    font_px: f32,
    scale: f32,
    dark: i32,
    show_caret: i32,
) -> RmImage {
    let eng = unsafe { &*e };
    let Some(cell) = eng.sheet().cells.get(row as usize) else {
        return RmImage::empty();
    };
    let mut owned_root;
    let mut owned_sel;
    let (root_ref, sel_opt) = if let Some(cmd) = &cell.editor.command_input {
        owned_root = cell.editor.root.clone();
        owned_sel = cell.editor.selection.clone();
        let path = owned_sel.focus.path.clone();
        if let Some(list) = rustmath_core::cursor::resolve_list_mut(&mut owned_root, &path) {
            let mut pos = owned_sel.focus.offset.min(list.len());
            if pos < list.len() && matches!(list.nodes[pos], Node::Placeholder) {
                list.nodes.remove(pos);
            } else if pos > 0 && list.len() == 1 && matches!(list.nodes[0], Node::Placeholder) {
                list.nodes.remove(0);
                pos = 0;
            }
            let txt = format!("\\{}", cmd.buffer);
            let preview_node = Node::Styled {
                style: rustmath_core::ast::StyleKind::Color(
                    if dark != 0 { "#60A5FA" } else { "#2563EB" }.to_string(),
                ),
                body: rustmath_core::ast::MathList::single(Node::Styled {
                    style: rustmath_core::ast::StyleKind::Monospace,
                    body: rustmath_core::ast::MathList::single(Node::symbol(
                        txt.clone(),
                        txt,
                        rustmath_core::ast::SymbolClass::Ordinary,
                    )),
                }),
            };
            list.nodes.insert(pos, preview_node);
            owned_sel = rustmath_core::cursor::Selection::collapsed(
                rustmath_core::cursor::Cursor::new(path, pos + 1),
            );
        }
        (&owned_root, if show_caret != 0 { Some(&owned_sel) } else { None })
    } else {
        (
            &cell.editor.root,
            if show_caret != 0 {
                Some(&cell.editor.selection)
            } else {
                None
            },
        )
    };
    let layout = if let Some(ref ot) = eng.ot_font {
        layout_math(root_ref, ot, font_px, sel_opt, true)
    } else {
        layout_math(root_ref, &DefaultMetrics, font_px, sel_opt, true)
    };

    render_canvas(&layout, eng.ot_font.as_ref(), scale, dark)
}

/// Keep the worksheet editor's hit boxes and render with the Studio rasterizer.
/// # Safety
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_render_canvas_layout(json: *const c_char, scale: f32, dark: i32) -> RmImage {
    let Ok(layout) = serde_json::from_str::<rustmath_layout::LayoutResult>(from_c_str(json)) else {
        return RmImage::empty();
    };
    let font = OpenTypeMathFont::from_embedded_or_system();
    render_canvas(&layout, font.as_ref(), scale, dark)
}

fn render_canvas(
    layout: &rustmath_layout::LayoutResult,
    font: Option<&OpenTypeMathFont>,
    scale: f32,
    dark: i32,
) -> RmImage {
    let mut caret_x = 0.0_f32;
    let mut caret_y = 0.0_f32;
    let mut caret_h = 0.0;
    let mut has_caret = 0;
    for item in &layout.items {
        if let DrawItem::Caret { x, y_top, y_bottom } = item {
            caret_x = *x;
            caret_y = *y_top;
            caret_h = (*y_bottom - *y_top).max(12.0);
            has_caret = 1;
            break;
        }
    }

    let pad = 4.0_f32;
    let fg_hex = if dark != 0 { "#f1f5f9" } else { "#111827" };
    let render_scale = scale.clamp(1.0, 4.0);

    match render_rgba(layout, font, fg_hex, None, pad, render_scale) {
        Ok((px_w, px_h, rgba)) => {
            let mut rgba = rgba.into_boxed_slice();
            let len = rgba.len();
            let ptr = rgba.as_mut_ptr();
            std::mem::forget(rgba);
            RmImage {
                px_w,
                px_h,
                logical_w: px_w as f32 / render_scale,
                logical_h: px_h as f32 / render_scale,
                pad,
                caret_x,
                caret_y,
                caret_h,
                has_caret,
                rgba: ptr,
                len,
            }
        }
        Err(_) => RmImage::empty(),
    }
}

/// # Safety
/// The argument must be a readable NUL-terminated serialized RustMath list.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_render_math_tile(
    json: *const c_char, font_px: f32, max_w: f32, max_h: f32, scale: f32, dark: i32,
) -> RmImage {
    let Ok(ast) = serde_json::from_str::<rustmath_core::MathList>(from_c_str(json)) else {
        return RmImage::empty();
    };
    if ast.is_empty() { return RmImage::empty(); }
    render_tile(ast, font_px, max_w, max_h, scale, dark)
}

fn render_tile(ast: rustmath_core::MathList, font_px: f32, max_w: f32, max_h: f32, scale: f32, dark: i32) -> RmImage {
    let ot = OpenTypeMathFont::from_embedded_or_system();
    render_font_tile(ast, ot.as_ref(), font_px, max_w, max_h, scale, dark)
}

#[unsafe(no_mangle)]
unsafe extern "C" fn rm_formula_font_revision(engine: *const RustMathEngine) -> u64 {
    unsafe { (*engine).font_revision }
}

// Use the same parser as insertion and the font of the current paper.
#[unsafe(no_mangle)]
unsafe extern "C" fn rm_render_input_name(
    engine: *const RustMathEngine, name: *const c_char, font_px: f32,
    max_w: f32, max_h: f32, scale: f32, dark: i32,
) -> RmImage {
    let engine = unsafe { &*engine };
    render_font_tile(parse_auto(from_c_str(name)), engine.formula_font(), font_px, max_w, max_h, scale, dark)
}

fn render_font_tile(
    ast: rustmath_core::MathList, ot: Option<&OpenTypeMathFont>, font_px: f32,
    max_w: f32, max_h: f32, scale: f32, dark: i32,
) -> RmImage {
    let mut size = font_px;
    let mut layout = if let Some(f) = ot {
        layout_math(&ast, f, size, None, false)
    } else {
        layout_math(&ast, &DefaultMetrics, size, None, false)
    };
    let sx = if layout.width > max_w { max_w / layout.width } else { 1.0 };
    let sy = if layout.total_height() > max_h {
        max_h / layout.total_height()
    } else {
        1.0
    };
    let fit = sx.min(sy);
    if fit < 0.98 {
        size = (size * fit * 0.98).clamp(8.0, font_px);
        layout = if let Some(f) = ot {
            layout_math(&ast, f, size, None, false)
        } else {
            layout_math(&ast, &DefaultMetrics, size, None, false)
        };
    }

    let fg_hex = if dark != 0 { "#f1f5f9" } else { "#102a43" };
    let pad = 1.0_f32;
    let render_scale = scale.clamp(1.0, 4.0);
    match render_rgba(&layout, ot, fg_hex, None, pad, render_scale) {
        Ok((px_w, px_h, rgba)) => {
            let mut rgba = rgba.into_boxed_slice();
            let len = rgba.len();
            let ptr = rgba.as_mut_ptr();
            std::mem::forget(rgba);
            RmImage {
                px_w,
                px_h,
                logical_w: px_w as f32 / render_scale,
                logical_h: px_h as f32 / render_scale,
                pad,
                caret_x: 0.0,
                caret_y: 0.0,
                caret_h: 0.0,
                has_caret: 0,
                rgba: ptr,
                len,
            }
        }
        Err(_) => RmImage::empty(),
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_insert_text(e: *mut RustMathEngine, row: i32, text: *const c_char) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(r) {
        for c in from_c_str(text).chars() {
            if !c.is_control() {
                cell.editor.insert_char(c);
            }
        }
    }
    eng.sync_lean_if_needed(r);
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_in_command_mode(e: *const RustMathEngine, row: i32) -> i32 {
    let eng = unsafe { &*e };
    eng.sheet()
        .cells
        .get(row as usize)
        .map(|c| i32::from(c.editor.is_in_command_mode()))
        .unwrap_or(0)
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_key(e: *mut RustMathEngine, row: i32, key_code: i32, shift: i32) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    let sh = shift != 0;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(r) {
        match key_code {
            1 => cell.editor.backspace(),
            2 => cell.editor.delete_forward(),
            3 => cell.editor.move_left(sh),
            4 => cell.editor.move_right(sh),
            5 => cell.editor.move_up(),
            6 => cell.editor.move_down(),
            7 => cell.editor.move_home(sh),
            8 => cell.editor.move_end(sh),
            9 => cell.editor.tab_next(false),
            10 => cell.editor.tab_next(true),
            11 => {
                if cell.editor.is_in_command_mode() {
                    let _ = cell.editor.commit_command_mode();
                }
            }
            12
                if cell.editor.is_in_command_mode() => {
                    cell.editor.cancel_command_mode();
                }
            _ => {}
        }
    }
    eng.sync_lean_if_needed(r);
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_click(
    e: *mut RustMathEngine,
    row: i32,
    lx: f32,
    ly: f32,
    font_px: f32,
    shift: i32,
) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    if r >= eng.sheet().cells.len() {
        return;
    }
    let layout = if let Some(ref ot) = eng.ot_font {
        layout_math(&eng.sheet().cells[r].editor.root, ot, font_px, None, true)
    } else {
        layout_math(
            &eng.sheet().cells[r].editor.root,
            &DefaultMetrics,
            font_px,
            None,
            true,
        )
    };
    let cur = layout.hit_test(lx, ly);
    if shift != 0 {
        eng.sheet_mut().cells[r].editor.extend_selection_to(cur);
    } else {
        eng.sheet_mut().cells[r].editor.set_cursor(cur);
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_insert_tool(
    e: *mut RustMathEngine,
    tool_kind: i32,
    arg: *const c_char,
    p1: i32,
    p2: i32,
) {
    let eng = unsafe { &mut *e };
    let active = eng.sheet().active_cell;
    if eng
        .sheet()
        .cells
        .get(active)
        .map(|c| c.kind != CellKind::Equation)
        .unwrap_or(true)
    {
        return;
    }
    let arg_s = from_c_str(arg);
    if let Some(cell) = eng.sheet_mut().cells.get_mut(active) {
        match tool_kind {
            0 => cell.editor.insert_template_latex(arg_s),
            6 => {
                if let Ok(nodes) = serde_json::from_str(arg_s) {
                    cell.editor.insert_template_nodes(nodes);
                }
            }
            7 => {
                if let Ok([base, sub]) = serde_json::from_str::<[String; 2]>(arg_s) {
                    let slot = |s: &str| if s.is_empty() {
                        rustmath_core::MathList::single(Node::Placeholder)
                    } else { parse_auto(s) };
                    cell.editor.insert_template_nodes(rustmath_core::MathList::single(Node::Script {
                        base: slot(&base), sub: Some(slot(&sub)), sup: None,
                    }));
                }
            }
            8 => cell.editor.insert_template_nodes(parse_auto(arg_s)),
            1 => {
                let _ = cell.editor.insert_command(arg_s);
            }
            2 => cell.editor.insert_script(true),
            3 => cell.editor.insert_script(false),
            4 => {
                let dk = match p1 {
                    1 => DelimiterKind::Bracket,
                    2 => DelimiterKind::Brace,
                    _ => DelimiterKind::Paren,
                };
                cell.editor.insert_delimiter(dk);
            }
            5 => {
                let mk = match arg_s {
                    "bracket" => MatrixKind::Bracket,
                    "pipe" => MatrixKind::Pipe,
                    "brace" => MatrixKind::Brace,
                    _ => MatrixKind::Paren,
                };
                cell.editor.insert_matrix(mk, p1.max(1) as usize, p2.max(1) as usize);
            }
            _ => {}
        }
    }
    eng.sync_lean_if_needed(active);
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_can_undo(e: *const RustMathEngine) -> i32 {
    let eng = unsafe { &*e };
    let idx = eng.sheet().active_cell;
    eng.sheet()
        .cells
        .get(idx)
        .map(|c| i32::from(c.kind == CellKind::Equation && c.editor.can_undo()))
        .unwrap_or(0)
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_can_redo(e: *const RustMathEngine) -> i32 {
    let eng = unsafe { &*e };
    let idx = eng.sheet().active_cell;
    eng.sheet()
        .cells
        .get(idx)
        .map(|c| i32::from(c.kind == CellKind::Equation && c.editor.can_redo()))
        .unwrap_or(0)
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_undo(e: *mut RustMathEngine) {
    let eng = unsafe { &mut *e };
    let idx = eng.sheet().active_cell;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(idx) {
        cell.editor.undo();
    }
    eng.sync_lean_if_needed(idx);
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_redo(e: *mut RustMathEngine) {
    let eng = unsafe { &mut *e };
    let idx = eng.sheet().active_cell;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(idx) {
        cell.editor.redo();
    }
    eng.sync_lean_if_needed(idx);
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null outputs must point to distinct, aligned, exclusively writable slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_eval_badge(
    e: *const RustMathEngine,
    row: i32,
    out_is_symbolic: *mut i32,
) -> *mut c_char {
    let eng = unsafe { &*e };
    if !out_is_symbolic.is_null() {
        unsafe { *out_is_symbolic = 0 };
    }
    let Some(cell) = eng.sheet().cells.get(row as usize) else {
        return to_c_str("");
    };
    if cell.kind != CellKind::Equation {
        return to_c_str("");
    }
    if eng.sheet().engine == SheetEngine::Lean4 {
        if eng.lean_running == Some((eng.active_sheet, row as usize)) {
            if !out_is_symbolic.is_null() {
                unsafe { *out_is_symbolic = 1 };
            }
            return to_c_str("⏳ Lean 4...");
        }
        if let Some(ref res) = cell.lean_result {
            if !res.available {
                if !out_is_symbolic.is_null() {
                    unsafe { *out_is_symbolic = 1 };
                }
                return to_c_str("Lean 4 yok");
            } else if res.verified {
                return to_c_str("✓ Lean 4");
            } else {
                if !out_is_symbolic.is_null() {
                    unsafe { *out_is_symbolic = 2 };
                }
                return to_c_str("✗ Lean 4");
            }
        }
        let l4 = to_lean4(&cell.editor.root);
        if !out_is_symbolic.is_null() {
            unsafe { *out_is_symbolic = 1 };
        }
        let short = if l4.chars().count() > 28 {
            format!("{}…", l4.chars().take(28).collect::<String>())
        } else {
            l4
        };
        return to_c_str(short);
    }

    let mut scope = eng.sheet().scope_with_digits(row as usize, eng.result_digits);
    let (text, status, _) = badge_for(cell, row as usize, &mut scope);
    if !out_is_symbolic.is_null() { unsafe { *out_is_symbolic = status }; }
    to_c_str(text)
}

fn badge_for(cell: &MathCell, index: usize, scope: &mut rustmath_core::evaluation_scope::Scope) -> (String, i32, String) {
    let source = cell.source();
    let (value, mut math, error, assignment) = scope.evaluate_editor(index, &source, Some(&cell.editor.root));
    if !error.is_empty() {
        if let Some(label) = rustmath_core::evaluation_scope::answer_warning(
            scope, &source, || Some(cell.editor.root.clone()), &error,
        ) {
            return (format!("= {label}"), 2, math_json(literal(&format!("={label}"))));
        }
        let report = analyze_mathlist(&cell.editor.root, &scope.numeric);
        if let Some(det) = report.matrix_determinant {
            let text = format!("det = {}", format_result(det));
            return (text, 0, String::new());
        }
        return (error, 2, String::new());
    }
    let symbolic = !assignment && value.chars().any(char::is_alphabetic);
    if !math.is_empty() {
        let mut prefix = if assignment {
            value.split_once(" = ").map(|(lhs,_)| parse_auto(lhs)).unwrap_or_default()
        } else { rustmath_core::MathList::new() };
        prefix.push(Node::char_symbol('='));
        prefix.nodes.append(&mut math.nodes);
        math = prefix;
    }
    let text = if assignment || value.is_empty() { value } else { format!("= {value}") };
    (text, i32::from(symbolic), serde_json::to_string(&math).unwrap_or_default())
}

/// One pass through all dependencies for each Notebook refresh.
/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_sheet_badges(e: *const RustMathEngine) -> *mut c_char {
    let engine = unsafe { &*e };
    let sheet = engine.sheet();
    let mut scope = sheet.scope_with_digits(0, engine.result_digits);
    let mut rows = Vec::with_capacity(sheet.cells.len());
    for (i,cell) in sheet.cells.iter().enumerate() {
        if cell.kind == CellKind::Note {
            rows.push(serde_json::Value::Null);
            continue;
        }
        let (value, status, math) = badge_for(cell,i,&mut scope);
        rows.push(serde_json::json!({
            "value":value, "status":status, "math":math,
            "approximate":scope.approximate_text()
        }));
    }
    to_c_str(serde_json::Value::Array(rows).to_string())
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_count(e: *const RustMathEngine) -> i32 {
    unsafe { (*e).sheet().variables.len() as i32 }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_name(e: *const RustMathEngine, idx: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    let names = eng.sheet().sorted_var_names();
    to_c_str(names.get(idx as usize).cloned().unwrap_or_default())
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_is_symbolic(e: *const RustMathEngine, name: *const c_char) -> i32 {
    let eng = unsafe { &*e };
    match eng.sheet().variables.get(from_c_str(name)) {
        Some(VarDef::Symbolic(_)) => 1,
        _ => 0,
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_numeric(e: *const RustMathEngine, name: *const c_char) -> f64 {
    let eng = unsafe { &*e };
    match eng.sheet().variables.get(from_c_str(name)) {
        Some(VarDef::Numeric(n)) => *n,
        _ => 0.0,
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_symbolic_expr(e: *const RustMathEngine, name: *const c_char) -> *mut c_char {
    let eng = unsafe { &*e };
    match eng.sheet().variables.get(from_c_str(name)) {
        Some(VarDef::Symbolic(s)) => to_c_str(s.clone()),
        _ => to_c_str(""),
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_set_numeric(e: *mut RustMathEngine, name: *const c_char, val: f64) {
    let eng = unsafe { &mut *e };
    // JSON has no infinity or NaN, so such a value could not be saved.
    if !val.is_finite() {
        return;
    }
    let k = from_c_str(name).trim().to_string();
    if !k.is_empty() && rustmath_core::evaluation_scope::check_variable_binding(&k).is_ok() {
        eng.sheet_mut().variables.insert(k, VarDef::Numeric(val));
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_set_symbolic(
    e: *mut RustMathEngine,
    name: *const c_char,
    expr: *const c_char,
) {
    let eng = unsafe { &mut *e };
    let k = from_c_str(name).trim().to_string();
    if !k.is_empty() && rustmath_core::evaluation_scope::check_variable_binding(&k).is_ok() {
        eng.sheet_mut()
            .variables
            .insert(k, VarDef::Symbolic(from_c_str(expr).to_string()));
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_toggle_mode(e: *mut RustMathEngine, name: *const c_char) {
    let eng = unsafe { &mut *e };
    if let Some(cur) = eng.sheet_mut().variables.get_mut(from_c_str(name)) {
        *cur = match cur {
            VarDef::Numeric(_) => VarDef::Symbolic(String::new()),
            VarDef::Symbolic(s) => VarDef::Numeric(parse_finite(s).unwrap_or(1.0)),
        };
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_add(
    e: *mut RustMathEngine,
    name: *const c_char,
    is_sym: i32,
    value_or_expr: *const c_char,
) {
    let eng = unsafe { &mut *e };
    let k = from_c_str(name).trim().to_string();
    let raw = from_c_str(value_or_expr).trim().to_string();
    if k.is_empty() || rustmath_core::evaluation_scope::check_variable_binding(&k).is_err() {
        return;
    }
    let def = if is_sym != 0 || raw.is_empty() {
        VarDef::Symbolic(raw)
    } else if let Some(num) = parse_finite(&raw) {
        VarDef::Numeric(num)
    } else {
        VarDef::Symbolic(raw)
    };
    eng.sheet_mut().variables.insert(k, def);
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_var_remove(e: *mut RustMathEngine, name: *const c_char) {
    let eng = unsafe { &mut *e };
    let k = from_c_str(name);
    if k != "x" {
        eng.sheet_mut().variables.remove(k);
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_insert_var_name(e: *mut RustMathEngine, name: *const c_char) {
    let eng = unsafe { &mut *e };
    let idx = eng.sheet().active_cell;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(idx)
        && cell.kind == CellKind::Equation {
            cell.editor.paste_nodes(parse_auto(from_c_str(name)));
        }
    eng.sync_lean_if_needed(idx);
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_dependencies(e: *const RustMathEngine, row: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    let sheet = eng.sheet();
    let idx = row as usize;
    if idx >= sheet.cells.len() {
        return to_c_str("[]");
    }
    let mut scope = sheet.scope_before(idx);
    if let Some(cell) = sheet.cells.get(idx)
        && cell.kind == CellKind::Equation {
            scope.evaluate_editor(idx, &cell.source(), Some(&cell.editor.root));
        }
    let deps = scope.dependencies.get(&idx).cloned().unwrap_or_default();
    to_c_str(serde_json::Value::Array(deps.into_iter().map(Into::into).collect()).to_string())
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null outputs must point to distinct, aligned, exclusively writable slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_cas_math(
    e: *mut RustMathEngine,
    op_id: i32,
    out_math: *mut *mut c_char,
    out_steps: *mut *mut c_char,
) -> *mut c_char {
    unsafe {
        rm_cas_math_with_options(
            e,
            op_id,
            ptr::null(),
            ptr::null(),
            5,
            0,
            out_math,
            out_steps,
        )
    }
}

use rustmath_core::{MathList,expr_to_mathlist,steps::{solve_math, derivative_math, inequality_math, simplify_math, MathSolution}};

/// # Safety
/// The input must be a readable NUL-terminated serialized MathList.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_math_text(json: *const c_char) -> *mut c_char {
    to_c_str(serde_json::from_str::<MathList>(from_c_str(json))
        .map(|tree|companion_text(&tree)).unwrap_or_default())
}

fn encode_output(output: String) -> String {
    if output.is_empty() || output.starts_with('{') { output } else { math_json(literal(&output)) }
}

fn math_json(list: MathList) -> String {
    serde_json::to_string(&list).unwrap_or_default()
}
fn literal(s: &str) -> MathList {
    MathList::from_nodes(s.chars().map(Node::char_symbol).collect())
}
fn matrix_node(m: &Matrix) -> Node {
    Node::Matrix {kind:MatrixKind::Bracket,rows:m.data.iter().map(|row|
        row.iter().map(|n|literal(&format_result(*n))).collect()).collect()}
}
fn matrix_pair(a:&str, left:&Matrix, b:&str, right:&Matrix)->String {
    let mut list=literal(a);
    list.push(matrix_node(left));
    list.nodes.extend(literal(b).nodes);
    list.push(matrix_node(right));
    math_json(list)
}
fn symbolic_matrix(rows:&[Vec<Expr>])->String {
    math_json(MathList::single(Node::Matrix{kind:MatrixKind::Bracket,
        rows:rows.iter().map(|r|r.iter().map(expr_to_mathlist).collect()).collect()}))
}
fn expr_json(expr:&Expr)->String { math_json(expr_to_mathlist(expr)) }
fn step_output(result:Result<MathSolution,String>)->(String,String,String) {
    match result {
        Ok(sol)=>{ let details=sol.description(); (sol.title,math_json(sol.answer),details) }
        Err(err)=>(err,String::new(),String::new())
    }
}
fn lean_calc(sol:&MathSolution, name:&str)->String {
    let rows=sol.steps.iter().map(|(_,tree)|tree.clone()).collect::<Vec<_>>();
    rustmath_core::lean4::mathlists_to_lean4_calc(&rows,name)
}

fn parse_limit_point_spec(spec: &str) -> LimitPoint {
    let s = spec.trim().to_lowercase();
    if s.is_empty() || s == "0" {
        return LimitPoint::Finite(0.0);
    }
    if s == "inf" || s == "+inf" || s == "∞" || s == "+∞" || s == "infty" {
        return LimitPoint::PosInfinity;
    }
    if s == "-inf" || s == "-∞" || s == "-infty" {
        return LimitPoint::NegInfinity;
    }
    if let Some(num_s) = s.strip_suffix('+')
        && let Ok(v) = num_s.trim().parse::<f64>() {
            return LimitPoint::Right(v);
        }
    if let Some(num_s) = s.strip_suffix('-')
        && let Ok(v) = num_s.trim().parse::<f64>() {
            return LimitPoint::Left(v);
        }
    if s == "pi" || s == "π" {
        return LimitPoint::Finite(std::f64::consts::PI);
    }
    if s == "e" {
        return LimitPoint::Finite(std::f64::consts::E);
    }
    LimitPoint::Finite(s.parse::<f64>().unwrap_or(0.0))
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
/// Non-null outputs must point to distinct, aligned, exclusively writable slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_cas_math_with_options(
    e: *mut RustMathEngine,
    op_id: i32,
    var_name: *const c_char,
    point_spec: *const c_char,
    taylor_order: i32,
    assumption_mode: i32,
    out_math: *mut *mut c_char,
    out_steps: *mut *mut c_char,
) -> *mut c_char {
    let eng = unsafe { &*e };
    let idx = eng.sheet().active_cell;
    let Some(cell) = eng.sheet().cells.get(idx) else {
        return to_c_str("");
    };
    let target_var = {
        let s = from_c_str(var_name).trim();
        if s.is_empty() { "x" } else { s }
    };
    if op_id == 41 {
        let answer = automatic::solve(eng, target_var, assumption_mode);
        let title = format!("Otomatik · {}", answer.summary());
        if !out_math.is_null() { unsafe { *out_math=to_c_str(if answer.result.is_empty(){String::new()}else{math_json(answer.math())}) }; }
        if !out_steps.is_null() { unsafe { *out_steps=to_c_str(answer.explanation()) }; }
        return to_c_str(title);
    }
    let point_str = from_c_str(point_spec).trim();
    let lim_point = parse_limit_point_spec(point_str);
    let center_val = match lim_point {
        LimitPoint::Finite(v) | LimitPoint::Left(v) | LimitPoint::Right(v) => v,
        _ => 0.0,
    };
    let order = taylor_order.clamp(1, 12) as usize;

    let mut assumptions = AssumptionContext::new();
    match assumption_mode {
        1 => {
            assumptions.assume(target_var, Assumption::Positive);
        }
        2 => {
            assumptions.assume(target_var, Assumption::NonNegative);
        }
        3 => {
            assumptions.assume(target_var, Assumption::Real);
        }
        4 => {
            assumptions.assume(target_var, Assumption::Integer);
        }
        _ => {}
    }

    let scope = eng.sheet().scope_with_digits(idx, eng.result_digits);
    let num_vars = scope.numeric.clone();

    if matches!(op_id, 18 | 21 | 22 | 23 | 24) {
        let extract_matrix = || -> Option<Matrix> {
            if cell.editor.root.nodes.len() == 1
                && let Node::Matrix { rows, .. } = &cell.editor.root.nodes[0]
                    && let Ok(m) = Matrix::from_mathlist_rows(rows, &num_vars) {
                        return Some(m);
                    }
            let src = cell.source();
            let rhs = rustmath_core::evaluation_scope::split_assignment(&src)
                .map_or(src.trim(), |(_, r)| r.trim());
            scope.matrices.get(rhs).cloned()
        };
        let extract_vec_exprs = || -> Result<Vec<Expr>, String> {
            if cell.editor.root.nodes.len() == 1
                && let Node::Matrix { rows, .. } = &cell.editor.root.nodes[0] {
                    let mut out = Vec::new();
                    for r in rows {
                        for cell_ml in r {
                            out.push(apply_sym_map(&mathlist_to_expr(cell_ml)?, &scope.symbolic));
                        }
                    }
                    if !out.is_empty() {
                        return Ok(out);
                    }
                }
            let src = cell.source();
            let trimmed = src.trim().trim_start_matches('[').trim_end_matches(']');
            let aliases: Vec<String> = num_vars.keys().chain(scope.symbolic.keys()).cloned().collect();
            let mut out = Vec::new();
            for part in trimmed.split([',', ';']) {
                let p = part.trim();
                if !p.is_empty() {
                    let e = rustmath_core::evaluation_scope::expression_for_evaluation(p, &aliases)?;
                    out.push(apply_sym_map(&e, &scope.symbolic));
                }
            }
            if out.is_empty() {
                Err("Vektör/fonksiyon listesi girin (ör. [x^2*y, sin(x+y)] veya x^2, x*y)".into())
            } else {
                Ok(out)
            }
        };

        let (title, output, steps_str): (String, String, String) = match op_id {
            18 => match extract_matrix() {
                Some(mat) => {
                    let info = mat.analyze();
                    let mut lines = vec![
                        format!("Boyut: {}×{}, Rank: {}", info.rows, info.cols, info.rank),
                    ];
                    if let Some(d) = info.determinant {
                        lines.push(format!("det = {}", format_result(d)));
                    }
                    if let Some(tr) = info.trace {
                        lines.push(format!("iz (trace) = {}", format_result(tr)));
                    }
                    if !info.eigenvalues.is_empty() {
                        let eigs: Vec<String> = info
                            .eigenvalues
                            .iter()
                            .map(|c| c.format_cartesian())
                            .collect();
                        lines.push(format!("Özdeğerler: {}", eigs.join(", ")));
                    }
                    let ltx = math_json(MathList::single(matrix_node(info.inverse.as_ref().unwrap_or(&info.rref))));
                    let title: String = if info.inverse.is_some() {
                        "Matris Analizi (Ters A⁻¹)".into()
                    } else {
                        "Matris Analizi (RREF)".into()
                    };
                    (title, ltx, lines.join("\n"))
                }
                None => ("Seçili satırda matris bulunamadı".into(), String::new(), String::new()),
            },
            21 => match extract_vec_exprs() {
                Ok(funcs) => {
                    let var_pool = [target_var, "y", "z"];
                    let vars_slice: Vec<&str> = match funcs.len() {
                        1 => vec![target_var, "y"],
                        2 => vec![var_pool[0], var_pool[1]],
                        _ => vec![var_pool[0], var_pool[1], var_pool[2]],
                    };
                    match jacobian(&funcs, &vars_slice) {
                        Ok(j) => ("Jacobian J(f)".into(), symbolic_matrix(&j), String::new()),
                        Err(e) => (e, String::new(), String::new()),
                    }
                }
                Err(e) => (e, String::new(), String::new()),
            },
            22 => match extract_vec_exprs() {
                Ok(field) if field.len() == 3 => {
                    let vars = ["x", "y", "z"];
                    let div_s = divergence(&field,&vars).map(|d|format!("∇·F = {}",companion_text(&expr_to_mathlist(&d)))).unwrap_or_default();
                    let curl_s = curl(&field,&vars).map(|c| {
                        let mut list=literal("∇×F=");
                        list.push(Node::Matrix{kind:MatrixKind::Bracket,rows:c.iter().map(|e|vec![expr_to_mathlist(e)]).collect()});
                        math_json(list)
                    }).unwrap_or_default();
                    ("Vektör Analizi (Div & Curl)".into(), curl_s, div_s)
                }
                Ok(_) => ("Div/Curl için 3 bileşenli alan girin [Fx, Fy, Fz]".into(), String::new(), String::new()),
                Err(e) => (e, String::new(), String::new()),
            },
            23 => match extract_matrix() {
                Some(mat) => {
                    let mut lines = Vec::new();
                    let mut primary_ltx = String::new();
                    if let Ok((q, r)) = mat.qr() {
                        primary_ltx = matrix_pair("Q=",&q,", R=",&r);
                        lines.push("QR: A = Q·R hesaplandı".into());
                    }
                    if let Ok((l, u, perm)) = mat.lu() {
                        if primary_ltx.is_empty() {
                            primary_ltx = matrix_pair("L=",&l,", U=",&u);
                        }
                        lines.push(format!("LU permütasyon: {:?}", perm));
                    }
                    if let Ok(chol) = mat.cholesky() {
                        let ch_s = chol
                            .data
                            .iter()
                            .map(|r| {
                                format!(
                                    "[{}]",
                                    r.iter().map(|&v| format_result(v)).collect::<Vec<_>>().join(", ")
                                )
                            })
                            .collect::<Vec<_>>()
                            .join(", ");
                        lines.push(format!("Cholesky L: [{ch_s}]"));
                    }
                    if let Ok((_, sigmas, _)) = mat.svd() {
                        let s_str = sigmas.iter().map(|v| format_result(*v)).collect::<Vec<_>>().join(", ");
                        lines.push(format!("SVD tekil değerler: [{s_str}]"));
                    }
                    ("Matris Ayrıştırma (LU / QR / Chol / SVD)".into(), primary_ltx, lines.join("\n"))
                }
                None => ("Ayrıştırma için matris satırı seçin".into(), String::new(), String::new()),
            },
            24 => {
                if let Some(mat) = extract_matrix() {
                    let flat: Vec<f64> = mat.data.iter().flatten().copied().collect();
                    let m = mean(&flat).unwrap_or(0.0);
                    let med = median(&flat).unwrap_or(0.0);
                    let var = variance(&flat, true).unwrap_or(0.0);
                    let sd = std_dev(&flat, true).unwrap_or(0.0);
                    (
                        format!("Tanımlayıcı İstatistik (n = {})", flat.len()),
                        format!("μ = {}, Med = {}, σ = {}",
                            format_result(m), format_result(med), format_result(sd)),
                        format!("Ortalama = {} | Medyan = {} | Varyans = {} | Std. Sapma = {}",
                            format_result(m), format_result(med), format_result(var), format_result(sd)),
                    )
                } else {
                    let rep = analyze_mathlist(&cell.editor.root, &num_vars);
                    if let Some(ex) = rep.expr.as_ref() {
                        if let Ok(v) = eval(ex, &num_vars) {
                            let npdf = normal_pdf(v, 0.0, 1.0);
                            let ncdf = normal_cdf(v, 0.0, 1.0);
                            (
                                format!("Standart Normal Dağılım (z = {})", format_result(v)),
                                format!("φ(z) = {}, Φ(z) = {}", format_result(npdf), format_result(ncdf)),
                                format!("PDF = {} | CDF = {} | 1 - CDF = {}",
                                    format_result(npdf), format_result(ncdf), format_result(1.0 - ncdf)),
                            )
                        } else {
                            ("Sayısal değer veya veri vektörü seçin".into(), String::new(), String::new())
                        }
                    } else {
                        ("İstatistik için veri vektörü veya sayı seçin".into(), String::new(), String::new())
                    }
                }
            }
            _ => unreachable!(),
        };
        if !out_math.is_null() {
            unsafe { *out_math = to_c_str(encode_output(output)) };
        }
        if !out_steps.is_null() {
            unsafe { *out_steps = to_c_str(steps_str) };
        }
        return to_c_str(title);
    }

    if symbolic::handles(op_id) {
        let expr = scope.editor_expression(&cell.editor.root).ok().map(|raw| apply_sym_map(&raw, &scope.symbolic));
        let source = to_latex(&cell.editor.root);
        let (title, output, steps) = match symbolic::run(op_id, &source, expr.as_ref(), &num_vars, target_var, center_val, order) {
            Ok((title, latex, steps)) => (title, math_json(parse_auto(&latex)), steps),
            Err(err) => (err, String::new(), String::new()),
        };
        if !out_math.is_null() {
            unsafe { *out_math = to_c_str(output) };
        }
        if !out_steps.is_null() {
            unsafe { *out_steps = to_c_str(steps) };
        }
        return to_c_str(title);
    }

    let Ok(raw) = scope.editor_expression(&cell.editor.root) else {
        return to_c_str("Sembolik ifade çözümlenemedi");
    };
    let expr = apply_sym_map(&raw, &scope.symbolic);

    let (title, output, steps_str): (String, String, String) = match op_id {
        0 => (
            "Sadeleştirme".into(),
            expr_json(&simplify_with_assumptions(&expr, &assumptions)),
            String::new(),
        ),
        1 => match differentiate(&expr, target_var) {
            Ok(d) => (format!("Türev (d/d{target_var})"), expr_json(&d), String::new()),
            Err(err) => (err, String::new(), String::new()),
        },
        2 => match symbolic_integrate(&expr, target_var) {
            Ok(a) => (
                format!("İntegral (∫ d{target_var})"),
                { let mut nodes=expr_to_mathlist(&a); nodes.nodes.extend(literal("+C").nodes); math_json(nodes) },
                String::new(),
            ),
            Err(err) => (err, String::new(), String::new()),
        },
        3 => step_output(solve_math(&expr,target_var)),
        4 => {
            let lim = symbolic_limit(&expr, target_var, lim_point);
            let label = if point_str.is_empty() { "0" } else { point_str };
            (format!("lim ({target_var} → {label})"), math_json(match lim {
                rustmath_core::LimitResult::Finite(n)=>literal(&format_result(n)),
                rustmath_core::LimitResult::Symbolic(e)=>expr_to_mathlist(&e),
                rustmath_core::LimitResult::PosInfinity=>literal("∞"),
                rustmath_core::LimitResult::NegInfinity=>literal("-∞"),
                rustmath_core::LimitResult::Undefined(msg)=>literal(&msg),
            }), String::new())
        }
        5 => match taylor_series(&expr, target_var, center_val, order) {
            Ok(t) => (
                format!("Taylor ({target_var}={}, n={})", format_result(center_val), order),
                expr_json(&t),
                String::new(),
            ),
            Err(err) => (err, String::new(), String::new()),
        },
        6 => step_output(derivative_math(&expr,target_var)),
        7 => step_output(Ok(simplify_math(&expr))),
        8 => match gradient(&expr, &["x", "y", "z"]) {
            Ok(g) => ("Gradyan ∇f".into(), symbolic_matrix(&[g]), String::new()),
            Err(err) => (err, String::new(), String::new()),
        },
        9 => {
            let roots = find_roots(&expr, target_var, &num_vars);
            if roots.is_empty() {
                ("Kök bulunamadı".into(), String::new(), String::new())
            } else {
                let s = roots
                    .iter()
                    .map(|r| format_result(*r))
                    .collect::<Vec<_>>()
                    .join(", ");
                ("Kökler".into(), format!("{target_var} ≈ {s}"), String::new())
            }
        }
        10 => (
            "Çarpanlara Ayır".into(),
            expr_json(&rustmath_core::algebra::factor_full(&expr).unwrap_or_else(|| factor_expr(&expr))),
            String::new(),
        ),
        11 => ("Genişlet".into(), expr_json(&expand(&expr)), String::new()),
        12 => match partial_fractions(&expr, target_var) {
            Some(pf) => ("Kısmi Kesirler".into(), expr_json(&pf), String::new()),
            None => (
                "Rasyonel ifade kısmi kesirlere ayrılamadı".into(),
                String::new(),
                String::new(),
            ),
        },
        13 => {
            let sol = simplify_math(&expr);
            let lean_code=lean_calc(&sol,"rustmath_steps");
            let res=verify_lean4_code(&lean_code);
            let badge = if !res.available {
                "Lean 4 kurulu değil (calc kanıtı üretildi)"
            } else if res.verified {
                "Lean 4: Tüm adımlar doğrulandı"
            } else {
                "Lean 4: Doğrulama başarısız"
            };
            (
                badge.into(),
                math_json(sol.answer),
                format!("{}\n\n--- Lean 4 calc ---\n{}", res.raw_output, lean_code),
            )
        }
        14 => step_output(inequality_math(&expr,target_var)),
        15 => match laurent_series(&expr, target_var, center_val, order as i32) {
            Ok(l) => (
                format!("Laurent ({target_var}={}, n={})", format_result(center_val), order),
                expr_json(&l),
                String::new(),
            ),
            Err(err) => (err, String::new(), String::new()),
        },
        16 => match hessian(&expr, &["x", "y"]) {
            Ok(h) => ("Hessian H(f)".into(), symbolic_matrix(&h), String::new()),
            Err(err) => (err, String::new(), String::new()),
        },
        17 => match laplacian(&expr, &["x", "y", "z"]) {
            Ok(l) => ("Laplasyen ∇²f".into(), expr_json(&l), String::new()),
            Err(err) => (err, String::new(), String::new()),
        },
        19 => {
            let rhs_expr = match &expr {
                Expr::Equation(_, r) => r.as_ref().clone(),
                other => other.clone(),
            };
            let x0 = 0.0;
            let y0 = center_val;
            let x_end = x0 + 5.0;
            let mut vars = num_vars.clone();
            match solve_ode_rk45(
                |t, y| {
                    vars.insert(target_var.to_string(), t);
                    vars.insert("y".to_string(), y[0]);
                    vec![eval(&rhs_expr, &vars).unwrap_or(0.0)]
                },
                x0,
                x_end,
                &[y0],
                1e-6,
                1e-9,
                5000,
            ) {
                Ok(sol) => {
                    let stride = (sol.ts.len() / 6).max(1);
                    let preview: Vec<String> = sol
                        .ts
                        .iter()
                        .zip(sol.ys.iter())
                        .step_by(stride)
                        .map(|(t, yv)| {
                            format!(
                                "{target_var}={} → y={}",
                                format_result(*t),
                                format_result(yv.first().copied().unwrap_or(0.0))
                            )
                        })
                        .collect();
                    let final_y = sol.ys.last().and_then(|v| v.first()).copied().unwrap_or(0.0);
                    (
                        format!("ODE RK45 (y({})={})", format_result(x0), format_result(y0)),
                        format!("y({}) ≈ {}", format_result(x_end), format_result(final_y)),
                        preview.join("   |   "),
                    )
                }
                Err(err) => (err, String::new(), String::new()),
            }
        }
        20 => {
            let mut iv_vars = HashMap::new();
            for (k, &v) in &num_vars {
                if let Some(iv) = Interval::new(v - 0.5, v + 0.5) {
                    iv_vars.insert(k.clone(), iv);
                }
            }
            if !iv_vars.contains_key(target_var)
                && let Some(iv) = Interval::new(center_val - 0.5, center_val + 0.5) {
                    iv_vars.insert(target_var.to_string(), iv);
                }
            match eval_interval(&expr, &iv_vars) {
                Some(iv) => (
                    "Aralık Aritmetiği (±0.5)".into(),
                    format!("[{}, {}]", format_result(iv.lo), format_result(iv.hi)),
                    String::new(),
                ),
                None => ("Aralık hesaplanamadı (tanımsız bölge veya tekillik)".into(), String::new(), String::new()),
            }
        }
        _ => (String::new(), String::new(), String::new()),
    };

    if !out_math.is_null() {
        unsafe { *out_math = to_c_str(encode_output(output)) };
    }
    if !out_steps.is_null() {
        unsafe { *out_steps = to_c_str(steps_str) };
    }
    to_c_str(title)
}

/// Apply an inline CAS / evaluation action directly on a row's `MathEditor` (`undo`-aware):
/// `mode`: `0` = evaluate inline (`= ...`), `1` = simplify, `2` = expand, `3` = factor.
/// Returns `1` if modified, `0` otherwise.
/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_inline_cas(e: *mut RustMathEngine, row: i32, mode: i32) -> i32 {
    let eng = unsafe { &mut *e };
    let Some(cell) = eng.sheet_mut().cells.get_mut(row as usize) else {
        return 0;
    };
    let changed = match mode {
        0 => cell.editor.evaluate_inline().is_some(),
        1 => cell.editor.simplify_selection_or_all(),
        2 => cell.editor.expand_selection_or_all(),
        3 => cell.editor.factor_selection_or_all(),
        _ => false,
    };
    if changed {
        cell.refresh_lean_code(row as usize);
        1
    } else {
        0
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_lean_code(e: *const RustMathEngine, row: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    let code = eng
        .sheet()
        .cells
        .get(row as usize)
        .map(|c| {
            if c.lean_custom_edited || c.kind == CellKind::Note {
                c.lean_code.clone()
            } else {
                generate_lean4_theorem(&c.editor.root, &format!("eq_{}", row + 1))
            }
        })
        .unwrap_or_default();
    to_c_str(code)
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null string inputs must remain readable and NUL-terminated for the call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_set_row_lean_code(e: *mut RustMathEngine, row: i32, code: *const c_char) {
    let eng = unsafe { &mut *e };
    if let Some(cell) = eng.sheet_mut().cells.get_mut(row as usize) {
        let code = from_c_str(code);
        if cell.lean_code != code {
            cell.lean_result = None;
        }
        cell.lean_code = code.to_string();
        cell.lean_custom_edited = true;
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_refresh_row_lean_code(e: *mut RustMathEngine, row: i32) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    if let Some(cell) = eng.sheet_mut().cells.get_mut(r) {
        cell.refresh_lean_code(r);
    }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_lean_steps_calc(e: *mut RustMathEngine, row: i32) {
    let eng = unsafe { &mut *e };
    let r = row as usize;
    let num_vars = eng.sheet().scope_before(r).numeric;
    let Some(cell) = eng.sheet().cells.get(r) else {
        return;
    };
    let rep = analyze_mathlist(&cell.editor.root, &num_vars);
    if let Some(ex) = rep.expr.as_ref() {
        let sol = simplify_math(ex);
        let calc = lean_calc(&sol, &format!("eq_{}_calc", r + 1));
        if !calc.is_empty()
            && let Some(cell_mut) = eng.sheet_mut().cells.get_mut(r) {
                cell_mut.lean_code = calc;
                cell_mut.lean_custom_edited = true;
                cell_mut.lean_result = None;
            }
    }
}

fn format_lean_result_msg(res: &Lean4VerifyResult) -> (i32, String) {
    let status = if !res.available {
        0
    } else if res.verified {
        1
    } else {
        2
    };
    let msg = if res.messages.is_empty() {
        if res.verified {
            "✓ Lean 4 tarafından doğrulandı".to_string()
        } else {
            "Lean 4 çıktısı yok".to_string()
        }
    } else if res.verified {
        format!("✓ Lean 4 tarafından doğrulandı\n{}", res.messages.join("\n"))
    } else {
        res.messages.join("\n")
    };
    (status, msg)
}

#[unsafe(no_mangle)]
pub extern "C" fn rm_warmup_lean_server() {
    static WARMED: std::sync::OnceLock<()> = std::sync::OnceLock::new();
    WARMED.get_or_init(|| {
        std::thread::spawn(|| {
            warmup_lean4_server();
        });
    });
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_start_lean_verify(e: *mut RustMathEngine, row: i32) -> i32 {
    let eng = unsafe { &mut *e };
    if eng.lean_running.is_some() {
        return 0;
    }
    let s_idx = eng.active_sheet;
    let r_idx = row as usize;
    let Some(code) = eng.sheet().cells.get(r_idx).map(|c| c.lean_code.clone()) else {
        return 0;
    };
    let (tx, rx) = std::sync::mpsc::channel();
    eng.lean_rx = Some(rx);
    eng.lean_running = Some((s_idx, r_idx));
    std::thread::spawn(move || {
        let res = verify_lean4_code(&code);
        let _ = tx.send((s_idx, r_idx, code, res));
    });
    1
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_is_lean_verifying(e: *const RustMathEngine) -> i32 {
    let eng = unsafe { &*e };
    if eng.lean_running.is_some() { 1 } else { 0 }
}

/// # Safety
/// The engine must be live and exclusively borrowed for this call.
/// Non-null outputs must point to distinct, aligned, exclusively writable slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_poll_lean_verify(
    e: *mut RustMathEngine,
    out_sheet: *mut i32,
    out_row: *mut i32,
    out_status: *mut i32,
) -> *mut c_char {
    let eng = unsafe { &mut *e };
    let Some(ref rx) = eng.lean_rx else {
        return ptr::null_mut();
    };
    match rx.try_recv() {
        Ok((s_idx, mut r_idx, code, res)) => {
            eng.lean_rx = None;
            eng.lean_running = None;
            let (mut status, mut msg) = format_lean_result_msg(&res);
            // Rows may have moved or changed while Lean ran; the verdict belongs to the code.
            let cells = eng.sheets.get_mut(s_idx).map(|sheet| &mut sheet.cells);
            let target = cells.and_then(|cells| {
                let same = |cell: &MathCell| cell.lean_code == code;
                let row = if cells.get(r_idx).is_some_and(same) { Some(r_idx) } else { cells.iter().position(same) };
                row.map(|row| (row, &mut cells[row]))
            });
            if let Some((row, cell)) = target {
                r_idx = row;
                cell.lean_result = Some(res);
            } else {
                status = 0;
                msg = "Kod doğrulama sırasında değişti; yeniden doğrulayın.".into();
            }
            if !out_sheet.is_null() {
                unsafe { *out_sheet = s_idx as i32 };
            }
            if !out_row.is_null() {
                unsafe { *out_row = r_idx as i32 };
            }
            if !out_status.is_null() {
                unsafe { *out_status = status };
            }
            to_c_str(msg)
        }
        Err(std::sync::mpsc::TryRecvError::Empty) => ptr::null_mut(),
        Err(std::sync::mpsc::TryRecvError::Disconnected) => {
            let (s_idx, r_idx) = eng.lean_running.take().unwrap_or((eng.active_sheet, 0));
            eng.lean_rx = None;
            if !out_sheet.is_null() {
                unsafe { *out_sheet = s_idx as i32 };
            }
            if !out_row.is_null() {
                unsafe { *out_row = r_idx as i32 };
            }
            if !out_status.is_null() {
                unsafe { *out_status = 2 };
            }
            to_c_str("Lean 4 doğrulama iş parçacığı beklenmedik şekilde sonlandı.")
        }
    }
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null outputs must point to distinct, aligned, exclusively writable slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_row_lean_result(
    e: *const RustMathEngine,
    row: i32,
    out_status: *mut i32,
) -> *mut c_char {
    let eng = unsafe { &*e };
    let r = row as usize;
    let Some(cell) = eng.sheet().cells.get(r) else {
        return ptr::null_mut();
    };
    let Some(ref res) = cell.lean_result else {
        return ptr::null_mut();
    };
    let (status, msg) = format_lean_result_msg(res);
    if !out_status.is_null() {
        unsafe { *out_status = status };
    }
    to_c_str(msg)
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_export_code(e: *const RustMathEngine, format_idx: i32) -> *mut c_char {
    let eng = unsafe { &*e };
    let idx = eng.sheet().active_cell;
    let Some(cell) = eng.sheet().cells.get(idx) else {
        return to_c_str("");
    };
    let root = &cell.editor.root;
    let out = match format_idx {
        0 => generate_code(root, TargetLang::Rust),
        1 => generate_code(root, TargetLang::PythonNumpy),
        2 => to_latex(root),
        3 => to_typst(root),
        4 => to_asciimath(root),
        5 => to_mathml(root),
        6 => to_omml(root),
        7 => to_clipboard_html_mathml(root),
        8 => generate_code(root, TargetLang::Matlab),
        9 => generate_code(root, TargetLang::Cpp),
        10 => generate_code(root, TargetLang::PythonSympy),
        11 => generate_code(root, TargetLang::Excel),
        _ => generate_code(root, TargetLang::Rust),
    };
    to_c_str(out)
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// The sink must accept context and borrow the byte slice only during the callback.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_render_export(
    e: *const RustMathEngine,
    kind: i32,
    sink: extern "C" fn(*mut c_void, *const u8, usize),
    context: *mut c_void,
) -> *mut c_char {
    let eng = unsafe { &*e };
    let sheet = eng.sheet();
    let Some(cell) = sheet.cells.get(sheet.active_cell) else {
        return to_c_str("Hücre yok");
    };
    if cell.kind != CellKind::Equation || cell.editor.root.is_empty() {
        return to_c_str("Dışa aktarmak için bir denklem seçin.");
    }
    let lo = match eng.formula_font() {
        Some(font) => layout_math(&cell.editor.root, font, 28.0, None, false),
        None => layout_math(&cell.editor.root, &DefaultMetrics, 28.0, None, false),
    };
    let data = match kind {
        0 => Ok(rustmath_layout::render_svg_with_font(&lo, eng.formula_font(), &rustmath_layout::SvgRenderOptions::vector_paths()).svg.into_bytes()),
        1 => render_png(&lo, eng.ot_font.as_ref(), "#111827", None, 12.0, 300.0),
        2 => render_pdf(&lo, eng.ot_font.as_ref(), "#111827", None, 12.0),
        _ => Err("Geçersiz dosya biçimi".into()),
    };
    match data {
        Ok(bytes) => {
            sink(context, bytes.as_ptr(), bytes.len());
            ptr::null_mut()
        }
        Err(message) => to_c_str(message),
    }
}

fn plot_expression_for_cell(
    cell: &MathCell,
    scope: &rustmath_core::evaluation_scope::Scope,
) -> String {
    let source = cell.source();
    let rhs = rustmath_core::evaluation_scope::split_function_assignment(&source)
        .map(|(_, _, r)| r)
        .or_else(|| rustmath_core::evaluation_scope::split_assignment(&source).map(|(_, r)| r))
        .unwrap_or(source.as_str());
    if scope.functions.is_empty() && scope.symbolic.is_empty() {
        return rhs.to_string();
    }
    let aliases: Vec<String> = scope
        .numeric
        .keys()
        .chain(scope.symbolic.keys())
        .chain(scope.functions.keys())
        .cloned()
        .collect();
    let Ok(mut expr) = rustmath_core::evaluation_scope::expression_for_evaluation(rhs, &aliases) else {
        return rhs.to_string();
    };
    expr = scope.expand_functions(&expr);
    expr = apply_sym_map(&expr, &scope.symbolic);
    rustmath_core::to_unicode_plain(&rustmath_core::cas::expr_to_mathlist(&expr))
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_plot_input(e: *const RustMathEngine) -> *mut c_char {
    let sheet = unsafe { &*e }.sheet();
    let Some(cell) = sheet.cells.get(sheet.active_cell) else { return to_c_str("{}") };
    if cell.kind != CellKind::Equation { return to_c_str("{}") }
    let scope = sheet.scope_before(sheet.active_cell);
    let rhs = plot_expression_for_cell(cell, &scope);
    to_c_str(serde_json::json!({"expression":rhs,"variables":scope.numeric}).to_string())
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_plot_multi_segments(
    e: *const RustMathEngine,
    min: f64,
    max: f64,
    include_prev: i32,
) -> *mut c_char {
    let sheet = unsafe { &*e }.sheet();
    let Some(active) = sheet.cells.get(sheet.active_cell) else {
        return to_c_str("[]");
    };
    let mut series = Vec::new();
    let base_scope = sheet.scope_before(sheet.active_cell);
    let active_aliases = base_scope.numeric.keys().cloned().collect::<Vec<_>>();
    let active_src = active.source();
    let multi_parts: Vec<&str> = active_src
        .split(';')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    if multi_parts.len() > 1 {
        for part in multi_parts.into_iter().take(6) {
            let rhs = rustmath_core::evaluation_scope::split_function_assignment(part)
                .map(|(_, _, r)| r)
                .or_else(|| rustmath_core::evaluation_scope::split_assignment(part).map(|(_, r)| r))
                .unwrap_or(part);
            if let Ok(curve) = rustmath_plot::sample_plot_curve(
                rhs,
                "x",
                min,
                max,
                500,
                base_scope.numeric.clone(),
                &active_aliases,
            )
                && !curve.segments.is_empty() {
                    series.push(serde_json::json!({"label": part, "segments": curve.segments}));
                }
        }
    } else {
        let active_expr = plot_expression_for_cell(active, &base_scope);
        if let Ok(curve) = rustmath_plot::sample_plot_curve(
            &active_expr,
            "x",
            min,
            max,
            600,
            base_scope.numeric.clone(),
            &active_aliases,
        )
            && !curve.segments.is_empty() {
                series.push(serde_json::json!({
                    "label": active.source().trim(),
                    "segments": curve.segments
                }));
            }
        if include_prev != 0 {
            for r in (0..sheet.active_cell).rev() {
                if series.len() >= 5 {
                    break;
                }
                let cell = &sheet.cells[r];
                if cell.kind != CellKind::Equation {
                    continue;
                }
                let raw = cell.source();
                if !raw.contains('x') && rustmath_core::evaluation_scope::split_function_assignment(&raw).is_none() {
                    continue;
                }
                let sc = sheet.scope_before(r);
                let al: Vec<String> = sc.numeric.keys().cloned().collect();
                let ex = plot_expression_for_cell(cell, &sc);
                if let Ok(curve) = rustmath_plot::sample_plot_curve(&ex, "x", min, max, 500, sc.numeric, &al)
                    && !curve.segments.is_empty() {
                        series.push(serde_json::json!({"label": raw.trim(), "segments": curve.segments}));
                    }
            }
        }
    }
    to_c_str(serde_json::Value::Array(series).to_string())
}

/// # Safety
/// The engine must be live and immutably borrowed for this call.
/// Non-null outputs must point to distinct, aligned, exclusively writable slots.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rm_eval_graph_y(
    e: *const RustMathEngine,
    x: f64,
    out_ok: *mut i32,
) -> f64 {
    let eng = unsafe { &*e };
    if !out_ok.is_null() {
        unsafe { *out_ok = 0 };
    }
    let idx = eng.sheet().active_cell;
    let Some(cell) = eng.sheet().cells.get(idx) else {
        return 0.0;
    };
    if cell.kind != CellKind::Equation {
        return 0.0;
    }
    let scope = eng.sheet().scope_before(idx);
    let expr_str = plot_expression_for_cell(cell, &scope);
    let (mut vars, sym_exprs) = (scope.numeric, scope.symbolic);
    vars.insert("x".into(), x);
    let aliases: Vec<String> = vars.keys().cloned().collect();
    let ex = rustmath_core::evaluation_scope::expression_for_evaluation(&expr_str, &aliases)
        .ok()
        .map(|raw_ex| apply_sym_map(&raw_ex, &sym_exprs))
        .or_else(|| {
            analyze_mathlist(&cell.editor.root, &vars)
                .expr
                .map(|raw_ex| apply_sym_map(&raw_ex, &sym_exprs))
        });
    let Some(ex) = ex else {
        return 0.0;
    };
    if let Ok(y) = eval(&ex, &vars)
        && y.is_finite() {
            if !out_ok.is_null() {
                unsafe { *out_ok = 1 };
            }
            return y;
        }
    0.0
}

#[derive(serde::Serialize, serde::Deserialize)]
struct NotebookCellDto {
    #[serde(default, rename = "rowHeight", skip_serializing_if = "Option::is_none")]
    row_height: Option<i32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    worksheet_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    source: Option<String>,
    #[serde(default, rename = "rustMath", skip_serializing_if = "Option::is_none")]
    math: Option<rustmath_core::MathList>,
    kind: String,
    content: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    custom_lean: Option<String>,
}

#[derive(serde::Serialize, serde::Deserialize)]
struct NotebookVarDto {
    name: String,
    symbolic: bool,
    /// `null` in files written while a variable was infinite or NaN.
    numeric: Option<f64>,
    expr: String,
}

#[derive(serde::Serialize, serde::Deserialize)]
struct NotebookFileDto {
    name: String,
    lean_mode: bool,
    cells: Vec<NotebookCellDto>,
    variables: Vec<NotebookVarDto>,
}

mod notebook;
pub use notebook::*;

#[cfg(test)]
mod transfer_tests {
    use super::*;

    extern "C" fn copy_bytes(context: *mut c_void, data: *const u8, len: usize) {
        let out = unsafe { &mut *context.cast::<Vec<u8>>() };
        out.extend_from_slice(unsafe { std::slice::from_raw_parts(data, len) });
    }

    fn read_string(ptr: *mut c_char) -> String {
        let value = from_c_str(ptr).to_string();
        unsafe { rm_free_str(ptr) };
        value
    }

    #[test]
    fn notebook_height_follows_cell_and_roundtrips() {
        let mut sheet = CalcSheet::blank("test".into(), SheetEngine::RustCas);
        sheet.cells[0].row_height = Some(148);
        sheet.cells.push(sheet.cells[0].duplicate_equation());
        sheet.cells[0].row_height = Some(0);
        sheet.cells.push(MathCell::equation(""));
        for session in [false, true] {
            let dto = notebook::notebook_from_sheet(&sheet, session);
            let mut json = serde_json::to_value(dto).unwrap();
            assert!(json["cells"][2].get("rowHeight").is_none());
            let restored = notebook::sheet_from_notebook(serde_json::from_value(json.clone()).unwrap(), 0);
            assert_eq!(restored.cells[0].row_height, Some(0));
            assert_eq!(restored.cells[1].row_height, Some(148));
            assert_eq!(restored.cells[2].row_height, None);
            json["cells"][0]["rowHeight"] = 9000.into();
            let restored = notebook::sheet_from_notebook(serde_json::from_value(json.clone()).unwrap(), 0);
            assert_eq!(restored.cells[0].row_height, Some(9000));
            json["cells"][0]["rowHeight"] = 16_777_216.into();
            let restored = notebook::sheet_from_notebook(serde_json::from_value(json).unwrap(), 0);
            assert_eq!(restored.cells[0].row_height, None);
        }
    }

    #[test]
    fn native_notebook_roundtrip_prefers_tree_and_reads_legacy_content() {
        let mut sheet = CalcSheet::blank("test".into(), SheetEngine::RustCas);
        sheet.cells[0] = MathCell::equation(r"\frac{x^2}{\sqrt{3}}");
        for session in [false, true] {
            let dto = notebook::notebook_from_sheet(&sheet, session);
            let mut json = serde_json::to_value(dto).unwrap();
            assert!(json["cells"][0]["rustMath"]["nodes"][0]["Fraction"].is_object());
            assert!(!json["cells"][0]["content"].as_str().unwrap().contains('\\'));
            json["cells"][0]["content"] = "unrelated".into();
            let restored = notebook::sheet_from_notebook(serde_json::from_value(json).unwrap(),0);
            assert_eq!(restored.cells[0].editor.root, sheet.cells[0].editor.root);
        }
        let mut legacy = notebook::notebook_from_sheet(&sheet,false);
        legacy.cells[0].math = None;
        legacy.cells[0].content = r"\frac{x^2}{\sqrt{3}}".into();
        assert_eq!(notebook::sheet_from_notebook(legacy,0).cells[0].editor.root, sheet.cells[0].editor.root);
    }

    fn text(value: &str) -> CString {
        CString::new(value).unwrap()
    }

    #[test]
    fn a_saved_notebook_keeps_lean_proofs_and_always_reopens() {
        let dir = std::env::temp_dir().join(format!("rustmath-notebook-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("defter.rustmath");
        let path = text(file.to_str().unwrap());
        let mut engine = RustMathEngine::new();
        let sheet = engine.sheet_mut();
        sheet.cells = vec![MathCell::equation("x^2")];
        sheet.active_cell = 0;
        sheet.cells[0].lean_code = "theorem mine : 1 = 1 := rfl".into();
        sheet.cells[0].lean_custom_edited = true;
        unsafe {
            for (name, value) in [("p", "inf"), ("q", "nan"), ("r", "2.5")] {
                rm_var_add(&mut engine, text(name).as_ptr(), 0, text(value).as_ptr());
            }
            rm_var_set_numeric(&mut engine, text("r").as_ptr(), f64::INFINITY);
            assert!(read_string(rm_notebook_save_json(&engine, path.as_ptr())).starts_with("Kaydedildi"));
            assert_eq!(rm_notebook_load_json(&mut engine, path.as_ptr()), 1);
        }
        assert_eq!(engine.sheet().cells[0].lean_code, "theorem mine : 1 = 1 := rfl");
        assert!(engine.sheet().cells[0].lean_custom_edited);
        assert!(matches!(engine.sheet().variables["r"], VarDef::Numeric(2.5)));
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);

        // Files written by earlier versions hold `null` for an infinite variable.
        let old = std::fs::read_to_string(&file).unwrap().replace("2.5", "null");
        std::fs::write(&file, old).unwrap();
        assert_eq!(unsafe { rm_notebook_load_json(&mut engine, path.as_ptr()) }, 1);
        assert!(matches!(engine.sheet().variables["r"], VarDef::Symbolic(_)));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_failed_save_keeps_the_previous_file() {
        let dir = std::env::temp_dir().join(format!("rustmath-failed-save-{}", std::process::id()));
        // The target is a directory, so the final swap fails.
        std::fs::create_dir_all(dir.join("defter.rustmath")).unwrap();
        let engine = RustMathEngine::new();
        let path = text(dir.join("defter.rustmath").to_str().unwrap());
        assert!(read_string(unsafe { rm_notebook_save_json(&engine, path.as_ptr()) }).contains("hatası"));
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn replacing_a_row_moves_the_cursor_into_the_new_formula() {
        let mut engine = RustMathEngine::new();
        engine.sheet_mut().cells = vec![MathCell::equation(r"\frac{a+b+c+d}{\sqrt{x}}")];
        engine.sheet_mut().active_cell = 0;
        engine.sheet_mut().cells[0].editor.move_left(false);
        unsafe { rm_set_row_latex(&mut engine, 0, text("y").as_ptr()) };
        let editor = &mut engine.sheet_mut().cells[0].editor;
        editor.insert_char('2');
        editor.backspace();
        assert_eq!(rustmath_core::to_latex(&editor.root), "y");
    }

    #[test]
    fn cas_returns_editable_trees_and_reinserts_them_without_parsing_text() {
        for (id, input) in [(41,"x^5-x-1=0"),(0,"x^2+0"),(1,"x^3"),(2,"x"),(3,"2x=1"),(4,"x"),(5,"x^2"),
            (6,"x^2"),(7,"x+x"),(8,"x+y"),(10,"x^2-1"),(11,"(x+1)^2"),(14,"x<3"),
            (16,"x^2+y^2"),(17,"x^2"),(18,r"\begin{bmatrix}1&2\\3&4\end{bmatrix}")] {
            let mut engine = RustMathEngine::new();
            engine.sheet_mut().cells = vec![MathCell::equation(input)];
            engine.sheet_mut().active_cell = 0;
            let (mut math,mut detail) = (ptr::null_mut(),ptr::null_mut());
            let title=read_string(unsafe{rm_cas_math(&mut engine,id,&mut math,&mut detail)});
            let json=read_string(math);
            let details = read_string(detail);
            if id==41 { assert!(details.contains("Çözüldü") || details.contains("Kısmi çözüm")); }
            let tree:MathList=serde_json::from_str(&json).unwrap_or_else(|_|panic!("{id} {title} {json}"));
            assert!(!tree.is_empty(),"{id} {title}");
            if id==3 { assert!(matches!(tree.nodes.last(),Some(Node::Fraction{..}))); }
            let bytes=CString::new(json).unwrap();
            unsafe { rm_add_row_after(&mut engine,0,bytes.as_ptr()); }
            assert_eq!(engine.sheet().cells[1].editor.root,tree);
        }
    }

    #[test]
    fn extended_symbolic_actions_return_editable_answers() {
        for (id, input, expected) in [
            (25, r"\frac{1}{x}+\frac{1}{x+1}", "x"),
            (26, "y'=y, y(0)=1", "e"),
            (27, "y''+y=0", "x"),
            (28, r"u_t+2u_x=0, u(x,0)=\sin(x)", "sin"),
            (29, r"\sin(t)", "s"),
            (30, r"\frac{1}{s^2+1}", "sin"),
            (31, "e^{-t^2}", r"\omega"),
            (33, "2^n", "z"),
            (34, r"\frac{z}{z-2}", "n"),
            (35, "e^{-x}", "Gamma"),
            (36, "e^{-r^2}", "k"),
            (37, r"\sum_{n=1}^{\infty}\frac{1}{n^2}", "pi"),
            (38, r"\begin{pmatrix}1&2\\3&4\end{pmatrix}^{-1}", "matrix"),
            (39, r"\{1,2\}\cup\{3\}", "3"),
            (40, r"\sqrt{2}", "1.41421356237309504880168872421"),
        ] {
            let mut engine = RustMathEngine::new();
            engine.sheet_mut().cells = vec![MathCell::equation(input)];
            engine.sheet_mut().active_cell = 0;
            let (mut math, mut detail) = (ptr::null_mut(), ptr::null_mut());
            let title = read_string(unsafe { rm_cas_math(&mut engine, id, &mut math, &mut detail) });
            let json = read_string(math);
            let _ = read_string(detail);
            let tree: MathList = serde_json::from_str(&json).unwrap_or_else(|_| panic!("{id} {title} {json}"));
            let latex = to_latex(&tree);
            assert!(latex.contains(expected), "{id} {title}: {latex}");
        }
        // A row that does not fit the action gives its reason and no result.
        let mut engine = RustMathEngine::new();
        engine.sheet_mut().cells = vec![MathCell::equation("x+1")];
        engine.sheet_mut().active_cell = 0;
        let (mut math, mut detail) = (ptr::null_mut(), ptr::null_mut());
        let title = read_string(unsafe { rm_cas_math(&mut engine, 28, &mut math, &mut detail) });
        assert!(!title.is_empty() && read_string(math).is_empty());
        let _ = read_string(detail);
    }

    #[test]
    fn renders_three_formats_without_a_filesystem_destination() {
        let mut engine = RustMathEngine::new();
        engine.sheet_mut().cells = vec![MathCell::equation("x^2")];
        engine.sheet_mut().active_cell = 0;
        for kind in 0..3 {
            let mut bytes = Vec::<u8>::new();
            let result = unsafe { rm_render_export(&engine, kind, copy_bytes, std::ptr::from_mut(&mut bytes).cast()) };
            assert!(result.is_null(), "{}", read_string(result));
            match kind {
                0 => assert!(String::from_utf8(bytes).unwrap().contains("<svg")),
                1 => assert!(bytes.starts_with(b"\x89PNG")),
                _ => assert!(bytes.starts_with(b"%PDF")),
            }
        }
        engine.sheet_mut().cells[0] = MathCell::note("test");
        let mut bytes = Vec::<u8>::new();
        let error = unsafe { rm_render_export(&engine, 0, copy_bytes, std::ptr::from_mut(&mut bytes).cast()) };
        assert!(!read_string(error).is_empty());
        assert!(bytes.is_empty());
    }

    #[test]
    fn variable_controls_reject_reserved_names() {
        let mut engine = RustMathEngine::new();
        engine.sheet_mut().variables.clear();
        unsafe {
            rm_var_add(&mut engine, c"pi".as_ptr(), 0, c"2".as_ptr());
            rm_var_set_numeric(&mut engine, c" d ".as_ptr(), 7.0);
            rm_var_set_symbolic(&mut engine, c"sin".as_ptr(), c"x".as_ptr());
            assert_eq!(rm_var_count(&engine), 0);
            rm_var_add(&mut engine, c"θ".as_ptr(), 0, c"2".as_ptr());
            assert_eq!(rm_var_count(&engine), 1);
        }
    }

    #[test]
    fn transfers_current_draft_and_only_preceding_plot_bindings() {
        let mut engine = RustMathEngine::new();
        let sheet = engine.sheet_mut();
        sheet.variables.clear();
        sheet.cells = vec![MathCell::equation("a=3"),MathCell::equation("x"),MathCell::equation("a=8")];
        sheet.active_cell = 1;
        unsafe { rm_set_row_latex(&mut engine,1,c"a*x".as_ptr()) };
        let plot: serde_json::Value = serde_json::from_str(&read_string(unsafe { rm_plot_input(&engine) })).unwrap();
        assert_eq!(plot["variables"]["a"],3.0);
        let expected = generate_lean4_theorem(&engine.sheet().cells[1].editor.root,"eq_2");
        assert_eq!(read_string(unsafe { rm_row_lean_code(&engine,1) }),expected);
        unsafe { rm_set_row_lean_code(&mut engine,1,c"#check Nat".as_ptr()) };
        assert_eq!(read_string(unsafe { rm_row_lean_code(&engine,1) }),"#check Nat");
    }
}

#[cfg(test)]
#[test]
fn result_badge_renders_only_math_warnings_as_answers() {
    let mut scope = rustmath_core::evaluation_scope::Scope::default();
    for (source, label) in [
        (r"\frac{0}{0}", "0/0"), ("0/0", "0/0"), ("1/0", "tanımsız"),
        ("limit(1/x^2,x,0)", "+∞"), ("limit(-1/x^2,x,0)", "−∞"),
        ("limit(1/x,x,0)", "tanımsız"),
    ] {
        let mut cell = MathCell::equation("");
        cell.editor.root = parse_auto(source);
        let (text, status, math) = badge_for(&cell, 0, &mut scope);
        assert_eq!(text, format!("= {label}"), "{source}");
        assert_eq!(status, 2);
        let list = serde_json::from_str(&math).unwrap();
        assert_eq!(rustmath_core::to_unicode_plain(&list), format!("={label}"));
    }
    let (text, status, math) = badge_for(&MathCell::equation("1+"), 0, &mut scope);
    assert!(status == 2 && !text.is_empty() && math.is_empty(), "{text}");
}

#[cfg(test)]
#[test]
fn result_badge_preserves_fraction_notation() {
    let mut scope = rustmath_core::evaluation_scope::Scope::default();
    let (_, status, math) = badge_for(&MathCell::equation(r"\frac{1}{3}"), 0, &mut scope);
    assert_ne!(status, 2);
    let list: rustmath_core::MathList = serde_json::from_str(&math).unwrap();
    assert!(matches!(list.nodes.as_slice(), [Node::Symbol{display,..}, Node::Fraction{..}] if display=="="));
}

#[cfg(test)]
#[test]
fn a_lean_verdict_belongs_to_the_code_it_checked() {
    let passed = || Lean4VerifyResult {
        available: true,
        verified: true,
        messages: Vec::new(),
        raw_output: String::new(),
    };
    let mut engine = RustMathEngine::new();
    engine.active_sheet = 1;
    engine.sheet_mut().cells[0].lean_result = Some(passed());
    unsafe { rm_set_row_lean_code(&mut engine, 0, c"theorem t : False := by".as_ptr()) };
    assert!(engine.sheet().cells[0].lean_result.is_none(), "edited code kept its verdict");

    let finish = |engine: &mut RustMathEngine, code: &str| {
        let (tx, rx) = std::sync::mpsc::channel();
        tx.send((1, 0, code.to_string(), passed())).unwrap();
        engine.lean_rx = Some(rx);
        engine.lean_running = Some((1, 0));
        let (mut row, mut status) = (-1, -1);
        let text = unsafe { rm_poll_lean_verify(engine, ptr::null_mut(), &mut row, &mut status) };
        unsafe { rm_free_str(text) };
        (row, status)
    };
    // The code changed while Lean ran.
    assert_eq!(finish(&mut engine, "old code").1, 0);
    assert!(engine.sheet().cells.iter().all(|cell| cell.lean_result.is_none()));
    // The row moved while Lean ran.
    let code = engine.sheet().cells[0].lean_code.clone();
    engine.sheet_mut().cells.swap(0, 1);
    assert_eq!(finish(&mut engine, &code), (1, 1));
    assert!(engine.sheet().cells[1].lean_result.is_some());
}

#[cfg(test)]
#[test]
fn plots_expand_functions_inside_expressions() {
    let mut scope = rustmath_core::evaluation_scope::Scope::default();
    for row in ["f(x,y)=x-y", "g(x)=x^2"] {
        scope.evaluate(row);
    }
    let value = |source: &str| {
        let text = plot_expression_for_cell(&MathCell::equation(source), &scope);
        let expr = mathlist_to_expr(&parse_auto(&text)).unwrap();
        rustmath_core::eval(&expr, &HashMap::from([("x".to_string(), 3.0)])).unwrap()
    };
    assert_eq!(value("2 g(x)+1"), 19.0);
    assert_eq!(value("f(1,x)"), -2.0);
    let swap = HashMap::from([
        ("a".to_string(), Expr::Var("b".into())),
        ("b".to_string(), Expr::Num(2.0)),
    ]);
    assert_eq!(apply_sym_map(&Expr::Var("a".into()), &swap), Expr::Num(2.0));
}

#[cfg(test)]
#[test]
fn result_digits_change_the_display_only() {
    let mut engine = RustMathEngine::new();
    engine.sheets[0].cells = ["a=\\sqrt{2}", "a^2", "\\frac{1}{3}"].map(MathCell::equation).into();
    engine.sheets[0].variables.clear();
    let mut badges = |digits| {
        unsafe { rm_set_result_digits(&mut engine, digits) };
        let raw = unsafe { rm_sheet_badges(&engine) };
        let rows: serde_json::Value = serde_json::from_str(from_c_str(raw)).unwrap();
        unsafe { rm_free_str(raw) };
        [rows[0]["value"].clone(), rows[1]["value"].clone(), rows[2]["approximate"].clone()]
            .map(|value| value.as_str().unwrap().to_owned())
    };
    assert_eq!(badges(3), ["a = 1.41", "= 2", "0.333"]);
    assert_eq!(badges(20), ["a = 1.4142135623730950488", "= 2", "0.33333333333333333333"]);
    assert_eq!(badges(0), ["a = 1.4142135624", "= 2", "0.3333333333"]);
}

#[cfg(test)]
#[test]
fn units_are_typed_in_a_box_and_letters_stay_variables() {
    let mut engine = RustMathEngine::new();
    let rows = ["m=3[kg]", "F=12[kN]", "A=300[mm^2]", "F/A ->[MPa]", "m*2", "5[m]+1[s]"];
    engine.sheets[0].cells = rows.map(|_| MathCell::equation("")).into();
    engine.sheets[0].variables.clear();
    for (row, keys) in rows.iter().enumerate() {
        let keys = CString::new(*keys).unwrap();
        unsafe { rm_row_insert_text(&mut engine, row as i32, keys.as_ptr()) };
    }
    let raw = unsafe { rm_sheet_badges(&engine) };
    let badges: serde_json::Value = serde_json::from_str(from_c_str(raw)).unwrap();
    unsafe { rm_free_str(raw) };
    let value = |row: usize| badges[row]["value"].as_str().unwrap().to_owned();
    assert_eq!([0, 1, 2, 3, 4].map(value), ["m = 3 kg", "F = 12 kN", "A = 300 mm^2", "= 40 MPa", "= 6 kg"]);
    assert_eq!(badges[5]["status"], 2, "{badges}");
}
