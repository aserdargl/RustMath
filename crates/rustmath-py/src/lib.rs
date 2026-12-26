use std::collections::HashMap;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rustmath_editor::ReferenceCompletionRange;
use rustmath_core::{
    analyze_mathlist, coalesce_known_aliases, differentiate, differentiate_steps, eval_complex,
    eval_quantity, expr_to_latex, find_roots, generate_code, gradient, gradient_to_latex,
    parse_auto, simplify, simplify_steps, solve_equation_steps, symbolic_integrate, symbolic_limit,
    taylor_series, to_asciimath, to_clipboard_html_mathml, to_latex, to_mathml, to_omml, to_typst,
    try_generate_code, try_parse_datenburg_formula, validate_formula, DelimiterKind, LimitPoint,
    MathWorksheet, Matrix, MatrixKind, Node, TargetLang,
};
use rustmath_editor::{FormulaCompletion, MathEditor};
use rustmath_plot::{
    BatchPlotRequest, ImplicitSurface3DSampler, Mesh3DData, ParametricCurve3DSampler,
    ParametricSurfaceSampler, PlotSampler, SurfaceSampler, VectorField3DSampler, sample_plot_curve,
    sample_plot_curves_batch,
};
use rustmath_layout::{
    layout_math_with_aliases, render_pdf, render_png, render_svg,
    BatchSvgRequest, DefaultMetrics, LayoutResult, OpenTypeMathFont, SvgRenderCache,
};

use rustmath_core::worksheet::WorksheetValue;
use rustmath_layout::qt::EditorMetrics;

mod presets;

#[pyfunction]
fn formula_presets() -> Vec<(&'static str, &'static str, &'static str)> {
    presets::formula_presets()
        .iter()
        .map(|preset| (preset.category, preset.title, preset.latex))
        .collect()
}

#[pyfunction]
fn export_targets() -> Vec<(&'static str, &'static str)> {
    TargetLang::all_export_targets()
        .iter()
        .map(|target| (target.display_name(), target.cli_name()))
        .collect()
}

#[pyclass(name = "MathEditor")]
pub struct PyMathEditor {
    inner: MathEditor,
    font: Option<OpenTypeMathFont>,
    last_layout: Option<LayoutResult>,
}

#[pymethods]
impl PyMathEditor {
    #[new]
    #[pyo3(signature = (initial = None))]
    fn new(initial: Option<&str>) -> Self {
        let inner = match initial {
            Some(text) if !text.trim().is_empty() => MathEditor::from_auto(text),
            _ => MathEditor::new(),
        };
        Self {
            inner,
            font: None,
            last_layout: None,
        }
    }

    /// Set content from either Datenburg FormulaEngine syntax or LaTeX automatically.
    fn set_value(&mut self, text: &str) {
        self.inner.set_value_auto(text);
    }

    #[staticmethod]
    fn diagnose_latex(source: &str) -> PyResult<String> {
        serde_json::to_string(&rustmath_core::diagnostics::diagnose_latex(source))
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    fn to_speech_tr(&self) -> String {
        rustmath_core::speech::to_speech_tr(&self.inner.root)
    }

    fn to_speech_en(&self) -> String {
        rustmath_core::speech::to_speech_en(&self.inner.root)
    }

    fn variables(&self) -> Vec<String> {
        let normalized = coalesce_known_aliases(&self.inner.root, &self.inner.known_aliases);
        analyze_mathlist(&normalized, &HashMap::new()).variables
    }

    fn clear_history(&mut self) {
        self.inner.clear_history();
    }

    fn set_latex(&mut self, latex: &str) {
        self.inner.set_latex(latex);
    }

    fn clear(&mut self) {
        self.inner.clear();
    }

    fn to_datenburg(&self) -> String {
        self.inner.to_datenburg()
    }

    fn to_latex(&self) -> String {
        self.inner.to_latex()
    }

    fn to_mathml(&self) -> String {
        to_mathml(&self.inner.root)
    }

    fn to_omml(&self) -> String {
        to_omml(&self.inner.root)
    }

    fn to_clipboard_html_mathml(&self) -> String {
        to_clipboard_html_mathml(&self.inner.root)
    }

    #[pyo3(signature = (font_size = 40.0, fg = "#111827", bg = None, dpi = 300.0))]
    fn to_png_bytes(
        &self,
        font_size: f32,
        fg: &str,
        bg: Option<&str>,
        dpi: f32,
    ) -> PyResult<Vec<u8>> {
        let ot = self.font.clone().or_else(OpenTypeMathFont::from_embedded_or_system);
        let layout = if let Some(ref f) = ot {
            layout_math_with_aliases(&self.inner.root, f, font_size, None, false, &self.inner.known_aliases)
        } else {
            layout_math_with_aliases(&self.inner.root, &DefaultMetrics, font_size, None, false, &self.inner.known_aliases)
        };
        render_png(&layout, ot.as_ref(), fg, bg, 16.0, dpi).map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (font_size = 40.0, fg = "#111827", bg = None))]
    fn to_pdf_bytes(&self, font_size: f32, fg: &str, bg: Option<&str>) -> PyResult<Vec<u8>> {
        let ot = self.font.clone().or_else(OpenTypeMathFont::from_embedded_or_system);
        let layout = if let Some(ref f) = ot {
            layout_math_with_aliases(&self.inner.root, f, font_size, None, false, &self.inner.known_aliases)
        } else {
            layout_math_with_aliases(&self.inner.root, &DefaultMetrics, font_size, None, false, &self.inner.known_aliases)
        };
        render_pdf(&layout, ot.as_ref(), fg, bg, 16.0).map_err(PyValueError::new_err)
    }

    fn to_typst(&self) -> String {
        to_typst(&self.inner.root)
    }

    fn to_asciimath(&self) -> String {
        to_asciimath(&self.inner.root)
    }

    fn to_code(&self, lang: &str) -> PyResult<String> {
        let target = TargetLang::from_cli_name(lang)
            .ok_or_else(|| PyValueError::new_err(format!("Unsupported target language: {lang}")))?;
        let normalized = coalesce_known_aliases(&self.inner.root, &self.inner.known_aliases);
        Ok(generate_code(&normalized, target))
    }

    fn validate(&self) -> PyResult<()> {
        self.inner.validate().map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (font_size = 32.0, fg = "#111827", bg = None))]
    fn to_svg(&self, font_size: f32, fg: &str, bg: Option<&str>) -> String {
        let ot = self.font.clone().or_else(OpenTypeMathFont::from_embedded_or_system);
        let layout = if let Some(ref f) = ot {
            layout_math_with_aliases(&self.inner.root, f, font_size, None, false, &self.inner.known_aliases)
        } else {
            layout_math_with_aliases(
                &self.inner.root,
                &DefaultMetrics,
                font_size,
                None,
                false,
                &self.inner.known_aliases,
            )
        };
        rustmath_layout::render_svg_with_font(&layout, ot.as_ref(), &rustmath_layout::SvgRenderOptions {
            fg_color: fg.into(), bg_color: bg.map(str::to_owned), ..rustmath_layout::SvgRenderOptions::vector_paths()
        }).svg
    }

    /// Jupyter / IPython rich SVG representation.
    fn _repr_svg_(&self) -> String {
        self.to_svg(28.0, "currentColor", None)
    }

    /// Jupyter / IPython rich LaTeX representation.
    fn _repr_latex_(&self) -> String {
        format!("$${}$$", self.to_latex())
    }

    #[pyo3(signature = (font_size = 18.0, fg = "currentColor", padding = 2.0))]
    fn to_inline_svg_json(&self, font_size: f32, fg: &str, padding: f32) -> PyResult<String> {
        let ot = self.font.clone().or_else(OpenTypeMathFont::from_embedded_or_system);
        let layout = if let Some(ref f) = ot {
            layout_math_with_aliases(&self.inner.root, f, font_size, None, false, &self.inner.known_aliases)
        } else {
            layout_math_with_aliases(
                &self.inner.root,
                &DefaultMetrics,
                font_size,
                None,
                false,
                &self.inner.known_aliases,
            )
        };
        let label = self.inner.to_datenburg();
        let rendered = rustmath_layout::render_svg_with_font(&layout, ot.as_ref(), &rustmath_layout::SvgRenderOptions {
            fg_color: fg.into(), padding, aria_label: (!label.is_empty()).then_some(label),
            inline_baseline: true, ..rustmath_layout::SvgRenderOptions::vector_paths()
        });
        serde_json::to_string(&rendered).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    #[pyo3(signature = (path=None))]
    fn set_math_font(&mut self, path: Option<&str>) -> PyResult<()> {
        let font = path.map(OpenTypeMathFont::from_file).transpose().map_err(PyValueError::new_err)?;
        if font.as_ref().is_some_and(|f| !f.has_math_table()) {
            return Err(PyValueError::new_err("Missing OpenType MATH table"));
        }
        self.font = font;
        self.last_layout = None;
        Ok(())
    }

    fn select_math_family(&mut self, family: &str) -> bool {
        self.font = OpenTypeMathFont::from_family(family);
        self.last_layout = None;
        self.font.is_some()
    }

    #[staticmethod]
    fn bundled_math_font() -> Option<Vec<u8>> {
        OpenTypeMathFont::from_family("STIX Two Math").map(|f|f.font_bytes().to_vec())
    }

    fn is_empty(&self) -> bool {
        self.inner.root.is_empty()
    }

    // --- Interactive Editing ---

    #[pyo3(signature = (ch, smart_superscript = false))]
    fn insert_char(&mut self, ch: &str, smart_superscript: bool) {
        for c in ch.chars() {
            if !c.is_control() {
                self.inner.insert_char_with_options(c, smart_superscript);
            }
        }
    }

    fn insert_command(&mut self, name: &str) -> bool {
        let cleaned = name.trim().trim_start_matches('\\');
        self.inner.insert_command(cleaned)
    }

    fn insert_template(&mut self, template: &str) {
        let trimmed = template.trim();
        if trimmed.is_empty() {
            return;
        }
        // Normalize legacy `#@` / `#?` placeholders to `\square` for seamless Datenburg compatibility
        let normalized = trimmed
            .replace("#@", "\\square")
            .replace("#?", "\\square")
            .replace("#0", "\\square");
        if normalized.contains('\\') || normalized.contains('^') || normalized.contains('_') {
            self.inner.insert_template_latex(&normalized);
        } else if !self.inner.insert_command(&normalized) {
            self.inner.paste_auto(&normalized);
        }
    }

    fn insert_symbol(&mut self, value: &str) {
        let trimmed = value.trim();
        if trimmed.is_empty() {
            return;
        }
        if let Some(cmd) = trimmed.strip_prefix('\\') {
            if !cmd.contains('{') && !cmd.contains(' ') && self.inner.insert_command(cmd) {
                return;
            }
            self.inner.insert_template_latex(trimmed);
        } else if trimmed.chars().count() == 1 {
            self.inner.insert_char(trimmed.chars().next().unwrap());
        } else {
            self.inner.paste_auto(trimmed);
        }
    }

    fn insert_fraction(&mut self) {
        self.inner.insert_smart_fraction();
    }

    fn insert_script(&mut self, is_sup: bool) {
        self.inner.insert_script(is_sup);
    }

    fn insert_delimiter(&mut self, kind: &str) {
        let dk = match kind.to_lowercase().as_str() {
            "bracket" | "[" => DelimiterKind::Bracket,
            "brace" | "{" => DelimiterKind::Brace,
            "abs" | "|" => DelimiterKind::Abs,
            "norm" | "||" => DelimiterKind::Norm,
            "angle" => DelimiterKind::Angle,
            "floor" => DelimiterKind::Floor,
            "ceil" => DelimiterKind::Ceil,
            _ => DelimiterKind::Paren,
        };
        self.inner.insert_delimiter(dk);
    }

    fn insert_matrix(&mut self, kind: &str, rows: usize, cols: usize) {
        let mk = match kind {
            "bmatrix" | "bracket" | "[" => MatrixKind::Bracket,
            "Bmatrix" | "brace" | "{" => MatrixKind::Brace,
            "vmatrix" | "pipe" | "|" => MatrixKind::Pipe,
            "Vmatrix" | "double_pipe" | "||" => MatrixKind::DoublePipe,
            "cases" => MatrixKind::Cases,
            "aligned" => MatrixKind::Aligned,
            "align" => MatrixKind::Align,
            "align*" => MatrixKind::AlignStar,
            "gather" => MatrixKind::Gather,
            "gather*" => MatrixKind::GatherStar,
            "matrix" | "plain" => MatrixKind::Plain,
            _ => MatrixKind::Paren,
        };
        self.inner.insert_matrix(mk, rows, cols);
    }

    fn is_inside_matrix(&self) -> bool {
        self.inner.is_inside_matrix()
    }

    fn matrix_add_row(&mut self) -> bool {
        self.inner.matrix_add_row()
    }

    fn matrix_remove_row(&mut self) -> bool {
        self.inner.matrix_remove_row()
    }

    fn matrix_add_col(&mut self) -> bool {
        self.inner.matrix_add_col()
    }

    fn matrix_remove_col(&mut self) -> bool {
        self.inner.matrix_remove_col()
    }

    fn backspace(&mut self) {
        self.inner.backspace();
    }

    fn delete_forward(&mut self) {
        self.inner.delete_forward();
    }

    #[pyo3(signature = (extend = false))]
    fn move_left(&mut self, extend: bool) {
        self.inner.move_left(extend);
    }

    #[pyo3(signature = (extend = false))]
    fn move_right(&mut self, extend: bool) {
        self.inner.move_right(extend);
    }

    fn move_up(&mut self) {
        self.inner.move_up();
    }

    fn move_down(&mut self) {
        self.inner.move_down();
    }

    #[pyo3(signature = (extend = false))]
    fn move_home(&mut self, extend: bool) {
        self.inner.move_home(extend);
    }

    #[pyo3(signature = (extend = false))]
    fn move_end(&mut self, extend: bool) {
        self.inner.move_end(extend);
    }

    #[pyo3(signature = (backwards = false))]
    fn tab_next(&mut self, backwards: bool) {
        self.inner.tab_next(backwards);
    }

    fn select_all(&mut self) {
        self.inner.select_all();
    }

    fn undo(&mut self) -> bool {
        self.inner.undo()
    }

    fn redo(&mut self) -> bool {
        self.inner.redo()
    }

    fn can_undo(&self) -> bool {
        self.inner.can_undo()
    }

    fn can_redo(&self) -> bool {
        self.inner.can_redo()
    }

    fn copy_latex(&self) -> String {
        self.inner.copy_latex()
    }

    fn cut_latex(&mut self) -> String {
        self.inner.cut_latex()
    }

    fn paste_text(&mut self, text: &str) {
        self.inner.paste_auto(text);
    }

    // --- Command / Autocomplete Mode ---

    fn is_in_command_mode(&self) -> bool {
        self.inner.is_in_command_mode()
    }

    fn command_buffer(&self) -> Option<String> {
        self.inner.command_input.as_ref().map(|c| c.buffer.clone())
    }

    fn command_selected_index(&self) -> usize {
        self.inner
            .command_input
            .as_ref()
            .map(|c| c.selected_index)
            .unwrap_or(0)
    }

    #[pyo3(signature = (limit = 10))]
    fn command_suggestions_json(&self, limit: usize) -> String {
        let list = self.inner.active_suggestions(limit);
        serde_json::to_string(&list).unwrap_or_else(|_| "[]".into())
    }

    fn commit_command_mode(&mut self) -> bool {
        self.inner.commit_command_mode()
    }

    fn cancel_command_mode(&mut self) {
        self.inner.cancel_command_mode();
    }

    // --- Datenburg Semantic Aliases & Formula Completions ---

    fn set_known_aliases(&mut self, aliases: Vec<String>) {
        self.inner.set_known_aliases(aliases);
    }

    fn reference_at_caret_json(&self) -> Option<String> {
        serde_json::to_string(&self.inner.reference_at_caret()?).ok()
    }

    fn complete_reference(&mut self, expected_json: &str, value: &str) -> PyResult<bool> {
        let expected: ReferenceCompletionRange =
            serde_json::from_str(expected_json).map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(self.inner.complete_reference(&expected, value))
    }

    /// Pass Datenburg completion dicts serialized as JSON array:
    /// `[{"label": "E", "insert": "E", "detail": "Young's Modulus", "category": "Definition"}]`.
    fn set_formula_completions_json(&mut self, json_str: &str) -> PyResult<()> {
        let parsed: Vec<serde_json::Value> = serde_json::from_str(json_str)
            .map_err(|e| PyValueError::new_err(format!("Invalid completions JSON: {e}")))?;
        let mut items = Vec::with_capacity(parsed.len());
        for v in parsed {
            let label = v
                .get("label")
                .or_else(|| v.get("name"))
                .and_then(|s| s.as_str())
                .unwrap_or("")
                .to_string();
            if label.is_empty() {
                continue;
            }
            let insert = v
                .get("insert")
                .or_else(|| v.get("value"))
                .and_then(|s| s.as_str())
                .unwrap_or(&label)
                .to_string();
            let detail = v
                .get("detail")
                .or_else(|| v.get("description"))
                .and_then(|s| s.as_str())
                .unwrap_or("")
                .to_string();
            let category = v
                .get("category")
                .or_else(|| v.get("group"))
                .and_then(|s| s.as_str())
                .unwrap_or("Definition")
                .to_string();
            items.push(FormulaCompletion {
                label,
                insert,
                detail,
                category,
            });
        }
        self.inner.set_formula_completions(items);
        Ok(())
    }

    // --- 2D Layout & Hit-Testing for PyQt6 QPainter ---

    #[pyo3(signature = (font_size = 28.0, active = true, italic_ink_bounds = None))]
    fn layout_json(
        &mut self,
        font_size: f32,
        active: bool,
        italic_ink_bounds: Option<HashMap<char, (f32, f32)>>,
    ) -> String {
        let sel = if active {
            Some(&self.inner.selection)
        } else {
            None
        };
        let layout = if let Some(font) = &self.font {
            layout_math_with_aliases(&self.inner.root, font, font_size, sel, true, &self.inner.known_aliases)
        } else { layout_math_with_aliases(
            &self.inner.root,
            &EditorMetrics { italic: italic_ink_bounds.unwrap_or_default(), dark_references: false },
            font_size,
            sel,
            true,
            &self.inner.known_aliases,
        ) };
        let mut output = serde_json::json!(layout);
        for (index, item) in layout.items.iter().enumerate() {
            if let Some(commands) = self.font.as_ref().map_or_else(|| rustmath_layout::qt::outline(item), |font| rustmath_layout::qt::outline_with_font(item, font)) {
                let glyph = &mut output["items"][index];
                glyph["kind"] = "Polyline".into();
                glyph["outline"] = serde_json::json!(commands);
            }
        }
        let json = output.to_string();
        self.last_layout = Some(layout);
        json
    }

    #[pyo3(signature = (x, y, extend = false))]
    fn hit_test(&mut self, x: f32, y: f32, extend: bool) {
        if let Some(layout) = &self.last_layout {
            let cursor = layout.hit_test(x, y);
            if extend {
                self.inner.extend_selection_to(cursor);
            } else {
                self.inner.set_cursor(cursor);
            }
        }
    }

    // --- Built-in CAS Utilities ---

    #[pyo3(signature = (vars = None))]
    fn evaluate(&self, vars: Option<HashMap<String, f64>>) -> PyResult<Option<f64>> {
        let map = checked_bindings(vars)?;
        let rep = analyze_mathlist(&self.inner.root, &map);
        Ok(rep.matrix_determinant.or(rep.numeric_value))
    }

    #[pyo3(signature = (var = "x"))]
    fn differentiate(&self, var: &str) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let d = differentiate(&expr, var).map_err(PyValueError::new_err)?;
        Ok(expr_to_latex(&d))
    }

    fn simplify(&self) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        Ok(expr_to_latex(&simplify(&expr)))
    }

    #[pyo3(signature = (var = "x", vars = None))]
    fn find_roots(&self, var: &str, vars: Option<HashMap<String, f64>>) -> PyResult<Vec<f64>> {
        let map = checked_bindings(vars)?;
        let rep = analyze_mathlist(&self.inner.root, &map);
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        Ok(find_roots(&expr, var, &map))
    }

    #[pyo3(signature = (var = "x"))]
    fn integrate(&self, var: &str) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let anti = symbolic_integrate(&expr, var).map_err(PyValueError::new_err)?;
        Ok(expr_to_latex(&anti))
    }

    #[pyo3(signature = (var = "x"))]
    fn differentiate_steps_json(&self, var: &str) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let sol = differentiate_steps(&expr, var).map_err(PyValueError::new_err)?;
        serde_json::to_string(&sol).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    fn simplify_steps_json(&self) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let sol = simplify_steps(&expr);
        serde_json::to_string(&sol).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    #[pyo3(signature = (var = "x"))]
    fn solve_steps_json(&self, var: &str) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let sol = solve_equation_steps(&expr, var).map_err(PyValueError::new_err)?;
        serde_json::to_string(&sol).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    #[pyo3(signature = (var = "x", center = 0.0, order = 5))]
    fn taylor_series(&self, var: &str, center: f64, order: usize) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let poly = taylor_series(&expr, var, center, order).map_err(PyValueError::new_err)?;
        Ok(expr_to_latex(&poly))
    }

    #[pyo3(signature = (var = "x", point = "0"))]
    fn limit(&self, var: &str, point: &str) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let pt = match point.trim().to_lowercase().as_str() {
            "inf" | "+inf" | "oo" => LimitPoint::PosInfinity,
            "-inf" | "-oo" => LimitPoint::NegInfinity,
            s => LimitPoint::Finite(s.parse::<f64>().unwrap_or(0.0)),
        };
        Ok(symbolic_limit(&expr, var, pt).to_latex())
    }

    #[pyo3(signature = (vars = None))]
    fn gradient(&self, vars: Option<Vec<String>>) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let owned = vars.unwrap_or_else(|| {
            if rep.variables.is_empty() {
                vec!["x".into(), "y".into()]
            } else {
                rep.variables
            }
        });
        let refs: Vec<&str> = owned.iter().map(|s| s.as_str()).collect();
        let g = gradient(&expr, &refs).map_err(PyValueError::new_err)?;
        Ok(gradient_to_latex(&g))
    }

    fn evaluate_complex(&self) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let z = eval_complex(&expr, &HashMap::new()).map_err(PyValueError::new_err)?;
        Ok(z.format_latex())
    }

    #[pyo3(signature = (target_unit = None))]
    fn evaluate_units(&self, target_unit: Option<&str>) -> PyResult<String> {
        let rep = analyze_mathlist(&self.inner.root, &HashMap::new());
        let expr = rep
            .expr
            .ok_or_else(|| PyValueError::new_err("Expression could not be parsed for CAS"))?;
        let q = eval_quantity(&expr, &HashMap::new()).map_err(PyValueError::new_err)?;
        if let Some(u) = target_unit {
            let v = q.convert_to(u).map_err(PyValueError::new_err)?;
            Ok(format!("{} {}", v, u))
        } else {
            Ok(q.format_pretty())
        }
    }

    #[pyo3(signature = (vars = None))]
    fn analyze_matrix_json(&self, vars: Option<HashMap<String, f64>>) -> PyResult<String> {
        let map = checked_bindings(vars)?;
        if self.inner.root.nodes.len() == 1
            && let Node::Matrix { rows, .. } = &self.inner.root.nodes[0]
        {
            let mat = Matrix::from_mathlist_rows(rows, &map).map_err(PyValueError::new_err)?;
            return serde_json::to_string(&mat.analyze())
                .map_err(|e| PyValueError::new_err(e.to_string()));
        }
        Err(PyValueError::new_err("Active expression is not a matrix"))
    }
}

#[pyclass(name = "MathWorksheet")]
pub struct PyMathWorksheet {
    inner: MathWorksheet,
}

#[pymethods]
impl PyMathWorksheet {
    #[new]
    #[pyo3(signature = (name = "Hesap Sayfası"))]
    fn new(name: &str) -> Self {
        Self {
            inner: MathWorksheet::new(name),
        }
    }

    #[staticmethod]
    fn demo_engineering() -> Self {
        Self {
            inner: MathWorksheet::demo_engineering(),
        }
    }

    #[pyo3(signature = (title, input, target_unit = None))]
    fn add_row(&mut self, title: &str, input: &str, target_unit: Option<String>) -> usize {
        self.inner.add_row(title, input, target_unit)
    }

    fn set_row_input(&mut self, idx: usize, input: &str) {
        self.inner.set_row_input(idx, input);
    }

    #[pyo3(signature = (idx, unit = None))]
    fn set_row_unit(&mut self, idx: usize, unit: Option<String>) {
        self.inner.set_row_unit(idx, unit);
    }

    fn remove_row(&mut self, idx: usize) {
        self.inner.remove_row(idx);
    }

    fn recalculate(&mut self) {
        self.inner.recalculate();
    }

    fn replace_rows(&mut self, rows: Vec<(String, String, Option<String>)>) {
        self.inner.replace_rows(rows);
    }

    #[allow(clippy::type_complexity)]
    fn results(&self) -> Vec<(&str, bool, Option<(&str, f64)>)> {
        self.inner
            .rows
            .iter()
            .map(|row| {
                let binding = match (&row.defined_name, &row.value) {
                    (Some(name), WorksheetValue::Quantity(quantity)) => {
                        Some((name.as_str(), quantity.si_value))
                    }
                    _ => None,
                };
                let error = matches!(row.value, WorksheetValue::Error(_))
                    || row.display_result.starts_with("Hata:");
                (row.display_result.as_str(), error, binding)
            })
            .collect()
    }

    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Jupyter / IPython rich HTML table representation of the worksheet.
    fn _repr_html_(&self) -> String {
        let mut html = String::from(
            "<div style=\"font-family:system-ui,sans-serif;border:1px solid #e2e8f0;border-radius:8px;overflow:hidden\">",
        );
        html.push_str(&format!(
            "<div style=\"padding:8px 12px;background:#f8fafc;font-weight:600;border-bottom:1px solid #e2e8f0\">{}</div>",
            self.inner.name.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
        ));
        html.push_str("<table style=\"width:100%;border-collapse:collapse\">");
        for row in &self.inner.rows {
            let ast = parse_auto(&row.input);
            let layout = layout_math_with_aliases(&ast, &DefaultMetrics, 20.0, None, false, &[]);
            let svg = render_svg(&layout, "currentColor", None, 4.0);
            let res_str = row.value.display_string(row.target_unit.as_deref());
            let title_esc = row.title.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;");
            let res_esc = res_str.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;");
            html.push_str(&format!(
                "<tr style=\"border-bottom:1px solid #f1f5f9\"><td style=\"padding:6px 12px;color:#475569;font-size:13px\">{}</td><td style=\"padding:6px 12px\">{}</td><td style=\"padding:6px 12px;font-family:monospace;font-weight:600;color:#2563eb\">{}</td></tr>",
                title_esc, svg, res_esc
            ));
        }
        html.push_str("</table></div>");
        html
    }
}

#[pyfunction]
fn convert_formula(py: Python<'_>, text: &str, target: &str) -> PyResult<String> {
    py.detach(move || {
        let lang = TargetLang::from_cli_name(target)
            .ok_or_else(|| PyValueError::new_err(format!("Unknown target format: {target}")))?;
        let ast = parse_auto(text);
        Ok(generate_code(&ast, lang))
    })
}

#[pyfunction]
fn try_convert_formula(py: Python<'_>, text: &str, target: &str) -> PyResult<String> {
    py.detach(move || {
        let lang = TargetLang::from_cli_name(target)
            .ok_or_else(|| PyValueError::new_err(format!("Unknown target format: {target}")))?;
        let trimmed = text.trim();
        let ast = if trimmed.contains('\\') {
            parse_auto(trimmed)
        } else {
            try_parse_datenburg_formula(trimmed).map_err(PyValueError::new_err)?
        };
        try_generate_code(&ast, lang).map_err(PyValueError::new_err)
    })
}

#[pyfunction]
fn check_formula(text: &str) -> PyResult<()> {
    validate_formula(text).map_err(PyValueError::new_err)
}

#[pyfunction]
fn latex_to_datenburg(latex: &str) -> String {
    let ast = parse_auto(latex);
    generate_code(&ast, TargetLang::Datenburg)
}

#[pyfunction]
fn datenburg_to_latex(expr: &str) -> String {
    let ast = parse_auto(expr);
    to_latex(&ast)
}

#[pyclass(name = "SvgRenderer")]
pub struct PySvgRenderer {
    inner: SvgRenderCache,
}

#[pymethods]
impl PySvgRenderer {
    #[new]
    #[pyo3(signature = (capacity = 4096))]
    fn new(capacity: usize) -> Self {
        Self {
            inner: SvgRenderCache::new(capacity),
        }
    }

    /// Render a single formula (LaTeX or Datenburg syntax) to cached inline SVG + baseline metrics JSON.
    #[pyo3(signature = (text, font_size = 18.0, fg = "currentColor", padding = 2.0, inline = true, aliases = None, font_family = None, id = None))]
    #[allow(clippy::too_many_arguments)]
    fn render_json(
        &mut self,
        text: &str,
        font_size: f32,
        fg: &str,
        padding: f32,
        inline: bool,
        aliases: Option<Vec<String>>,
        font_family: Option<&str>,
        id: Option<String>,
    ) -> PyResult<String> {
        let alias_list = aliases.unwrap_or_default();
        let res = self.inner.render_formula(
            id,
            text,
            font_size,
            fg,
            padding,
            inline,
            &alias_list,
            font_family,
        );
        serde_json::to_string(&res).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Render a JSON array of `BatchSvgRequest` items in a single Rust pass (for Sheet / Calculations / Plotter).
    fn render_batch_json(&mut self, requests_json: &str) -> PyResult<String> {
        let reqs: Vec<BatchSvgRequest> = serde_json::from_str(requests_json)
            .map_err(|e| PyValueError::new_err(format!("Invalid batch request JSON: {e}")))?;
        let results = self.inner.render_batch(&reqs);
        serde_json::to_string(&results).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    fn stats_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner.stats())
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    fn clear(&mut self) {
        self.inner.clear();
    }
}

#[pyfunction]
#[pyo3(signature = (text, font_size = 32.0, fg = "#111827", bg = None))]
fn formula_to_svg(py: Python<'_>, text: &str, font_size: f32, fg: &str, bg: Option<&str>) -> String {
    py.detach(move || {
        let ast = parse_auto(text);
        let ot = OpenTypeMathFont::from_embedded_or_system();
        let layout = if let Some(ref f) = ot {
            layout_math_with_aliases(&ast, f, font_size, None, false, &[])
        } else {
            layout_math_with_aliases(&ast, &DefaultMetrics, font_size, None, false, &[])
        };
        rustmath_layout::render_svg_with_font(&layout, ot.as_ref(), &rustmath_layout::SvgRenderOptions {
                fg_color: fg.into(), bg_color: bg.map(str::to_owned), ..rustmath_layout::SvgRenderOptions::vector_paths()
            }).svg
    })
}

#[pyfunction]
#[pyo3(signature = (text, font_size = 18.0, fg = "currentColor", padding = 2.0, aliases = None))]
fn render_inline_svg_json(
    py: Python<'_>,
    text: &str,
    font_size: f32,
    fg: &str,
    padding: f32,
    aliases: Option<Vec<String>>,
) -> PyResult<String> {
    py.detach(move || {
        let mut renderer = SvgRenderCache::new(16);
        let list = aliases.unwrap_or_default();
        let res = renderer.render_formula(None, text, font_size, fg, padding, true, &list, None);
        serde_json::to_string(&res).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

fn checked_bindings(vars: Option<HashMap<String, f64>>) -> PyResult<HashMap<String, f64>> {
    let map = vars.unwrap_or_default();
    rustmath_core::evaluation_scope::check_bindings(&map).map_err(PyValueError::new_err)?;
    Ok(map)
}

#[pyfunction]
#[pyo3(signature = (text, vars = None))]
fn evaluate_formula(py: Python<'_>, text: &str, vars: Option<HashMap<String, f64>>) -> PyResult<Option<f64>> {
    py.detach(move || {
        let ast = parse_auto(text);
        let map = checked_bindings(vars)?;
        let rep = analyze_mathlist(&ast, &map);
        Ok(rep.matrix_determinant.or(rep.numeric_value))
    })
}

/// Decimal inputs and output are strings to preserve all supplied digits.
#[pyfunction]
#[pyo3(signature = (source, digits=50, vars=None, rounding="half-away", certified=false))]
fn evaluate_decimal(py: Python<'_>, source: &str, digits: u32, vars: Option<HashMap<String,String>>, rounding: &str, certified: bool) -> PyResult<String> {
    py.detach(move || {
        let mode = rounding.parse().map_err(PyValueError::new_err)?;
        let evaluate=if certified {rustmath_core::evaluate_decimal_certified}else{rustmath_core::evaluate_decimal_with_rounding};
        evaluate(source, &vars.unwrap_or_default(), digits, mode)
            .map_err(PyValueError::new_err)
    })
}

#[pyfunction]
#[pyo3(signature = (source, names, initial, bounds=None, method="lbfgs", constraints=None, starts=None, scale=false, workers=1))]
#[allow(clippy::too_many_arguments)]
fn minimize_json(py: Python<'_>, source: &str, names: Vec<String>, initial: Vec<f64>,
    bounds: Option<Vec<(f64,f64)>>, method: &str, constraints: Option<Vec<String>>, starts: Option<Vec<Vec<f64>>>, scale: bool, workers:usize) -> PyResult<String> {
    py.detach(move || {
        let options = rustmath_core::OptimizeOptions {
            bounds: bounds.unwrap_or_default(),
            method: match method {
                "bfgs" => rustmath_core::Method::Bfgs,
                "lbfgs" => rustmath_core::Method::Lbfgs(10),
                _ => return Err(PyValueError::new_err("Expected bfgs or lbfgs")),
            },
            ..Default::default()
        };
        if scale || starts.is_some() {
            let mut points = vec![initial];
            points.extend(starts.unwrap_or_default());
            let report=rustmath_core::search::multi_start(source,&names,&points,&constraints.unwrap_or_default(),&options,scale,workers)
                .map_err(PyValueError::new_err)?;
            return serde_json::to_string(&report).map_err(|e| PyValueError::new_err(e.to_string()));
        }
        if let Some(items) = constraints.filter(|items| !items.is_empty()) {
            let result = rustmath_core::minimize_constrained(source, &names, &initial, &items, &options)
                .map_err(PyValueError::new_err)?;
            return serde_json::to_string(&result).map_err(|e| PyValueError::new_err(e.to_string()));
        }
        let result = rustmath_core::minimize_formula(source, &names, &initial, &options)
            .map_err(PyValueError::new_err)?;
        serde_json::to_string(&result).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

/// Parse once and evaluate many points. A domain error affects only that point.
#[pyfunction]
#[pyo3(signature = (text, variable, samples, vars = None))]
fn evaluate_batch(py: Python<'_>, text: &str, variable: &str, samples: Vec<f64>, vars: Option<HashMap<String,f64>>) -> PyResult<Vec<Option<f64>>> {
    py.detach(move || {
        let expr = rustmath_core::mathlist_to_expr(&parse_auto(text)).map_err(PyValueError::new_err)?;
        rustmath_core::evaluation_scope::check_variable_binding(variable).map_err(PyValueError::new_err)?;
        Ok(rustmath_core::eval_batch(&expr,variable,&samples,&checked_bindings(vars)?)
            .into_iter().map(Result::ok).collect())
    })
}

#[pyclass(name = "PlotSampler")]
pub struct PyPlotSampler {
    inner: PlotSampler,
}

#[pymethods]
impl PyPlotSampler {
    /// Compile a LaTeX or Datenburg expression once for sub-millisecond pan/zoom CarbonPlot sampling.
    #[new]
    #[pyo3(signature = (text, var_name = "x", vars = None, aliases = None))]
    fn new(
        text: &str,
        var_name: &str,
        vars: Option<HashMap<String, f64>>,
        aliases: Option<Vec<String>>,
    ) -> PyResult<Self> {
        let alias_list = aliases.unwrap_or_default();
        let inner = PlotSampler::compile(text, var_name, vars.unwrap_or_default(), &alias_list)
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    fn var_name(&self) -> String {
        self.inner.var_name().to_string()
    }

    fn set_var(&mut self, name: &str, value: f64) -> PyResult<()> {
        rustmath_core::evaluation_scope::check_variable_binding(name).map_err(PyValueError::new_err)?;
        self.inner.set_var(name, value);
        Ok(())
    }

    fn eval_at(&self, x: f64) -> Option<f64> {
        self.inner.eval_at(x)
    }

    /// Return flat `(xs, ys)` float vectors with `NaN` breaks — zero-JSON direct feed for CarbonPlot / NumPy.
    #[pyo3(signature = (x_min = -10.0, x_max = 10.0, num_samples = 600))]
    fn sample_xy(slf: Bound<'_, Self>, x_min: f64, x_max: f64, num_samples: usize) -> (Vec<f64>, Vec<f64>) {
        let inner = slf.borrow().inner.clone();
        let data = slf.py().detach(move || inner.sample(x_min, x_max, num_samples));
        (data.xs, data.ys)
    }

    /// Return full JSON payload: `segments`, `discontinuities` (jump/asymptote/hole), `roots`, `extrema`, `y_min`, `y_max`.
    #[pyo3(signature = (x_min = -10.0, x_max = 10.0, num_samples = 600))]
    fn sample_json(slf: Bound<'_, Self>, x_min: f64, x_max: f64, num_samples: usize) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        let data = slf.py().detach(move || inner.sample(x_min, x_max, num_samples));
        serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
    }
}

#[pyfunction]
#[pyo3(signature = (text, var_name = "x", x_min = -10.0, x_max = 10.0, num_samples = 600, vars = None, aliases = None))]
#[allow(clippy::too_many_arguments)]
fn sample_curve_xy(
    py: Python<'_>,
    text: &str,
    var_name: &str,
    x_min: f64,
    x_max: f64,
    num_samples: usize,
    vars: Option<HashMap<String, f64>>,
    aliases: Option<Vec<String>>,
) -> PyResult<(Vec<f64>, Vec<f64>)> {
    py.detach(move || {
        let alias_list = aliases.unwrap_or_default();
        let data = sample_plot_curve(
            text,
            var_name,
            x_min,
            x_max,
            num_samples,
            vars.unwrap_or_default(),
            &alias_list,
        )
        .map_err(PyValueError::new_err)?;
        Ok((data.xs, data.ys))
    })
}

#[pyfunction]
#[pyo3(signature = (text, var_name = "x", x_min = -10.0, x_max = 10.0, num_samples = 600, vars = None, aliases = None))]
#[allow(clippy::too_many_arguments)]
fn sample_curve_json(
    py: Python<'_>,
    text: &str,
    var_name: &str,
    x_min: f64,
    x_max: f64,
    num_samples: usize,
    vars: Option<HashMap<String, f64>>,
    aliases: Option<Vec<String>>,
) -> PyResult<String> {
    py.detach(move || {
        let alias_list = aliases.unwrap_or_default();
        let data = sample_plot_curve(
            text,
            var_name,
            x_min,
            x_max,
            num_samples,
            vars.unwrap_or_default(),
            &alias_list,
        )
        .map_err(PyValueError::new_err)?;
        serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
fn sample_curves_batch_json(py: Python<'_>, requests_json: &str) -> PyResult<String> {
    py.detach(move || {
        let reqs: Vec<BatchPlotRequest> = serde_json::from_str(requests_json)
            .map_err(|e| PyValueError::new_err(format!("Invalid batch plot request JSON: {e}")))?;
        let raw = sample_plot_curves_batch(&reqs);
        let out: Vec<serde_json::Value> = raw
            .into_iter()
            .enumerate()
            .map(|(idx, res)| match res {
                Ok(data) => serde_json::to_value(data).unwrap_or_else(|_| serde_json::json!({})),
                Err(err) => serde_json::json!({
                    "id": reqs.get(idx).and_then(|r| r.id.clone()),
                    "error": err,
                    "segments": [],
                    "discontinuities": [],
                    "roots": [],
                    "extrema": []
                }),
            })
            .collect();
        serde_json::to_string(&out).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

fn mesh_to_flat_buffers(mesh: Mesh3DData) -> (Vec<f64>, Vec<f64>, Vec<u32>, f64, f64) {
    let mut verts = Vec::with_capacity(mesh.vertices.len() * 3);
    for [x, y, z] in mesh.vertices {
        verts.push(x);
        verts.push(y);
        verts.push(z);
    }
    let mut norms = Vec::with_capacity(mesh.normals.len() * 3);
    for [nx, ny, nz] in mesh.normals {
        norms.push(nx);
        norms.push(ny);
        norms.push(nz);
    }
    (verts, norms, mesh.indices, mesh.scalar_min, mesh.scalar_max)
}

#[pyclass(name = "SurfaceSampler")]
pub struct PySurfaceSampler {
    inner: SurfaceSampler,
}

#[pymethods]
impl PySurfaceSampler {
    /// Compile an explicit 3D surface `z = f(x, y)` once for fast CarbonPlot / wgpu sampling.
    #[new]
    #[pyo3(signature = (text, x_var = "x", y_var = "y", vars = None, aliases = None))]
    fn new(
        text: &str,
        x_var: &str,
        y_var: &str,
        vars: Option<HashMap<String, f64>>,
        aliases: Option<Vec<String>>,
    ) -> PyResult<Self> {
        let alias_list = aliases.unwrap_or_default();
        let inner = SurfaceSampler::compile(text, x_var, y_var, vars.unwrap_or_default(), &alias_list)
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    fn set_var(&mut self, name: &str, value: f64) -> PyResult<()> {
        rustmath_core::evaluation_scope::check_variable_binding(name).map_err(PyValueError::new_err)?;
        self.inner.set_var(name, value);
        Ok(())
    }

    fn eval_at(&self, x: f64, y: f64) -> Option<f64> {
        self.inner.eval_at(x, y)
    }

    /// Return flat `(vertices_xyz, normals_xyz, indices_u32, z_min, z_max)` for direct GPU / CarbonPlot upload.
    #[pyo3(signature = (x_min = -4.0, x_max = 4.0, y_min = -4.0, y_max = 4.0, nx = 48, ny = 48))]
    fn sample_buffers(
        slf: Bound<'_, Self>,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        nx: usize,
        ny: usize,
    ) -> (Vec<f64>, Vec<f64>, Vec<u32>, f64, f64) {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            mesh_to_flat_buffers(inner.sample_grid(x_min, x_max, y_min, y_max, nx, ny))
        })
    }

    #[pyo3(signature = (x_min = -4.0, x_max = 4.0, y_min = -4.0, y_max = 4.0, nx = 48, ny = 48))]
    fn sample_grid_json(
        slf: Bound<'_, Self>,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        nx: usize,
        ny: usize,
    ) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner.sample_grid(x_min, x_max, y_min, y_max, nx, ny);
            serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }

    /// Extract Marching Squares iso-elevation contour lines as JSON.
    #[pyo3(signature = (x_min = -4.0, x_max = 4.0, y_min = -4.0, y_max = 4.0, nx = 48, ny = 48, num_levels = 10))]
    #[allow(clippy::too_many_arguments)]
    fn sample_contours_json(
        slf: Bound<'_, Self>,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        nx: usize,
        ny: usize,
        num_levels: usize,
    ) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let levels = inner
                .sample_contours(x_min, x_max, y_min, y_max, nx, ny, num_levels);
            serde_json::to_string(&levels).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }
}

#[pyclass(name = "ParametricSurfaceSampler")]
pub struct PyParametricSurfaceSampler {
    inner: ParametricSurfaceSampler,
}

#[pymethods]
impl PyParametricSurfaceSampler {
    /// Compile a parametric 3D surface `(x(u, v), y(u, v), z(u, v))` (spheres, tori, Möbius strips, shells).
    #[new]
    #[pyo3(signature = (x_expr, y_expr, z_expr, u_var = "u", v_var = "v", vars = None, aliases = None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        x_expr: &str,
        y_expr: &str,
        z_expr: &str,
        u_var: &str,
        v_var: &str,
        vars: Option<HashMap<String, f64>>,
        aliases: Option<Vec<String>>,
    ) -> PyResult<Self> {
        let alias_list = aliases.unwrap_or_default();
        let inner = ParametricSurfaceSampler::compile(
            x_expr,
            y_expr,
            z_expr,
            u_var,
            v_var,
            vars.unwrap_or_default(),
            &alias_list,
        )
        .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    #[pyo3(signature = (u_min = 0.0, u_max = std::f64::consts::TAU, v_min = 0.0, v_max = std::f64::consts::TAU, nu = 48, nv = 32))]
    fn sample_buffers(
        slf: Bound<'_, Self>,
        u_min: f64,
        u_max: f64,
        v_min: f64,
        v_max: f64,
        nu: usize,
        nv: usize,
    ) -> (Vec<f64>, Vec<f64>, Vec<u32>, f64, f64) {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            mesh_to_flat_buffers(inner.sample_grid(u_min, u_max, v_min, v_max, nu, nv))
        })
    }

    #[pyo3(signature = (u_min = 0.0, u_max = std::f64::consts::TAU, v_min = 0.0, v_max = std::f64::consts::TAU, nu = 48, nv = 32))]
    fn sample_grid_json(
        slf: Bound<'_, Self>,
        u_min: f64,
        u_max: f64,
        v_min: f64,
        v_max: f64,
        nu: usize,
        nv: usize,
    ) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner.sample_grid(u_min, u_max, v_min, v_max, nu, nv);
            serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }
}

#[pyclass(name = "ParametricCurve3DSampler")]
pub struct PyParametricCurve3DSampler {
    inner: ParametricCurve3DSampler,
}

#[pymethods]
impl PyParametricCurve3DSampler {
    /// Compile a 3D parametric space curve `(x(t), y(t), z(t))` with arc length, unit tangents, and curvature.
    #[new]
    #[pyo3(signature = (x_expr, y_expr, z_expr, t_var = "t", vars = None, aliases = None))]
    fn new(
        x_expr: &str,
        y_expr: &str,
        z_expr: &str,
        t_var: &str,
        vars: Option<HashMap<String, f64>>,
        aliases: Option<Vec<String>>,
    ) -> PyResult<Self> {
        let alias_list = aliases.unwrap_or_default();
        let inner = ParametricCurve3DSampler::compile(
            x_expr,
            y_expr,
            z_expr,
            t_var,
            vars.unwrap_or_default(),
            &alias_list,
        )
        .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    #[pyo3(signature = (t_min = 0.0, t_max = 12.5663706, num_samples = 500))]
    fn sample_xyz(
        slf: Bound<'_, Self>,
        t_min: f64,
        t_max: f64,
        num_samples: usize,
    ) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner.sample(t_min, t_max, num_samples);
            (data.xs, data.ys, data.zs)
        })
    }

    #[pyo3(signature = (t_min = 0.0, t_max = 12.5663706, num_samples = 500))]
    fn sample_json(slf: Bound<'_, Self>, t_min: f64, t_max: f64, num_samples: usize) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner.sample(t_min, t_max, num_samples);
            serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }
}

#[pyclass(name = "VectorField3DSampler")]
pub struct PyVectorField3DSampler {
    inner: VectorField3DSampler,
}

#[pymethods]
impl PyVectorField3DSampler {
    /// Compile a 3D vector field `(Fx(x,y,z), Fy(x,y,z), Fz(x,y,z))` with grid sampling & RK4 streamlines.
    #[new]
    #[pyo3(signature = (fx_expr, fy_expr, fz_expr, vars = None, aliases = None))]
    fn new(
        fx_expr: &str,
        fy_expr: &str,
        fz_expr: &str,
        vars: Option<HashMap<String, f64>>,
        aliases: Option<Vec<String>>,
    ) -> PyResult<Self> {
        let alias_list = aliases.unwrap_or_default();
        let inner = VectorField3DSampler::compile(
            fx_expr,
            fy_expr,
            fz_expr,
            vars.unwrap_or_default(),
            &alias_list,
        )
        .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    #[pyo3(signature = (x_min = -2.0, x_max = 2.0, y_min = -2.0, y_max = 2.0, z_min = -2.0, z_max = 2.0, nx = 6, ny = 6, nz = 6))]
    #[allow(clippy::too_many_arguments)]
    fn sample_grid_json(
        slf: Bound<'_, Self>,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        z_min: f64,
        z_max: f64,
        nx: usize,
        ny: usize,
        nz: usize,
    ) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner
                .sample_grid([x_min, y_min, z_min], [x_max, y_max, z_max], nx, ny, nz);
            serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }

    #[pyo3(signature = (x, y, z, step_size = 0.08, max_steps = 200))]
    fn trace_streamline_json(
        slf: Bound<'_, Self>,
        x: f64,
        y: f64,
        z: f64,
        step_size: f64,
        max_steps: usize,
    ) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner.trace_streamline([x, y, z], step_size, max_steps);
            serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }
}

#[pyclass(name = "ImplicitSurface3DSampler")]
pub struct PyImplicitSurface3DSampler {
    inner: ImplicitSurface3DSampler,
}

#[pymethods]
impl PyImplicitSurface3DSampler {
    /// Compile an implicit 3D isosurface `F(x, y, z) = 0` (spheres, tori, gyroids, metaballs) via Surface Nets.
    #[new]
    #[pyo3(signature = (text, vars = None, aliases = None))]
    fn new(
        text: &str,
        vars: Option<HashMap<String, f64>>,
        aliases: Option<Vec<String>>,
    ) -> PyResult<Self> {
        let alias_list = aliases.unwrap_or_default();
        let inner = ImplicitSurface3DSampler::compile(text, vars.unwrap_or_default(), &alias_list)
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    #[pyo3(signature = (x_min = -2.5, x_max = 2.5, y_min = -2.5, y_max = 2.5, z_min = -2.5, z_max = 2.5, nx = 28, ny = 28, nz = 28, iso = 0.0))]
    #[allow(clippy::too_many_arguments)]
    fn sample_buffers(
        slf: Bound<'_, Self>,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        z_min: f64,
        z_max: f64,
        nx: usize,
        ny: usize,
        nz: usize,
        iso: f64,
    ) -> (Vec<f64>, Vec<f64>, Vec<u32>, f64, f64) {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            mesh_to_flat_buffers(inner.sample_mesh(
                [x_min, y_min, z_min],
                [x_max, y_max, z_max],
                nx,
                ny,
                nz,
                iso,
            ))
        })
    }

    #[pyo3(signature = (x_min = -2.5, x_max = 2.5, y_min = -2.5, y_max = 2.5, z_min = -2.5, z_max = 2.5, nx = 28, ny = 28, nz = 28, iso = 0.0))]
    #[allow(clippy::too_many_arguments)]
    fn sample_mesh_json(
        slf: Bound<'_, Self>,
        x_min: f64,
        x_max: f64,
        y_min: f64,
        y_max: f64,
        z_min: f64,
        z_max: f64,
        nx: usize,
        ny: usize,
        nz: usize,
        iso: f64,
    ) -> PyResult<String> {
        let inner = slf.borrow().inner.clone();
        slf.py().detach(move || {
            let data = inner.sample_mesh(
                [x_min, y_min, z_min],
                [x_max, y_max, z_max],
                nx,
                ny,
                nz,
                iso,
            );
            serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
        })
    }
}

#[pyfunction]
#[pyo3(signature = (text, x_min = -4.0, x_max = 4.0, y_min = -4.0, y_max = 4.0, nx = 40, ny = 40, vars = None, aliases = None))]
#[allow(clippy::too_many_arguments)]
fn sample_surface_json(
    py: Python<'_>,
    text: &str,
    x_min: f64,
    x_max: f64,
    y_min: f64,
    y_max: f64,
    nx: usize,
    ny: usize,
    vars: Option<HashMap<String, f64>>,
    aliases: Option<Vec<String>>,
) -> PyResult<String> {
    py.detach(move || {
        let alias_list = aliases.unwrap_or_default();
        let sampler = SurfaceSampler::compile(text, "x", "y", vars.unwrap_or_default(), &alias_list)
            .map_err(PyValueError::new_err)?;
        let data = sampler.sample_grid(x_min, x_max, y_min, y_max, nx, ny);
        serde_json::to_string(&data).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
#[pyo3(signature = (text, font_size = 28.0, fg = "currentColor", bg = None, padding = 6.0))]
fn formula_to_vector_svg(
    py: Python<'_>,
    text: &str,
    font_size: f32,
    fg: &str,
    bg: Option<&str>,
    padding: f32,
) -> String {
    py.detach(move || {
        let ast = parse_auto(text);
        let ot = OpenTypeMathFont::from_embedded_or_system();
        let layout = if let Some(ref f) = ot {
            layout_math_with_aliases(&ast, f, font_size, None, false, &[])
        } else {
            layout_math_with_aliases(&ast, &DefaultMetrics, font_size, None, false, &[])
        };
        let mut opts = rustmath_layout::SvgRenderOptions::vector_paths();
        opts.fg_color = fg.to_string();
        opts.bg_color = bg.map(str::to_string);
        opts.padding = padding;
        rustmath_layout::render_svg_with_font(&layout, ot.as_ref(), &opts).svg
    })
}

#[pyfunction]
#[pyo3(signature = (text, font_size = 24.0, max_width = 320.0, fg = "currentColor"))]
fn formula_to_wrapped_svg(py: Python<'_>, text: &str, font_size: f32, max_width: f32, fg: &str) -> String {
    py.detach(move || {
        let ast = parse_auto(text);
        let ot = OpenTypeMathFont::from_embedded_or_system();
        let layout = if let Some(ref f) = ot {
            rustmath_layout::layout_math_wrapped(
                &ast,
                f,
                font_size,
                rustmath_layout::MathStyle::Display,
                max_width,
                None,
                false,
                &[],
            )
        } else {
            rustmath_layout::layout_math_wrapped(
                &ast,
                &DefaultMetrics,
                font_size,
                rustmath_layout::MathStyle::Display,
                max_width,
                None,
                false,
                &[],
            )
        };
        let mut opts = rustmath_layout::SvgRenderOptions::vector_paths();
        opts.fg_color = fg.to_string();
        opts.padding = 6.0;
        rustmath_layout::render_svg_with_font(&layout, ot.as_ref(), &opts).svg
    })
}

#[pyfunction]
#[pyo3(signature = (markdown, title = "RustMath Document", vector_paths = true, number_equations = true))]
fn render_doc_html(
    py: Python<'_>,
    markdown: &str,
    title: &str,
    vector_paths: bool,
    number_equations: bool,
) -> String {
    py.detach(move || {
        let opts = rustmath_layout::DocRenderOptions {
            title: title.to_string(),
            vector_paths,
            number_equations,
            ..rustmath_layout::DocRenderOptions::default()
        };
        rustmath_layout::render_markdown_math_html(markdown, &opts)
    })
}

mod bindings;
use bindings::*;

/// Return the same solution, explanation and editable math as the Qt client.
#[pyfunction]
fn solve_universal_editor_json(py: Python<'_>, input: String) -> String {
    py.detach(move || {
        let answer = rustmath_universal::solve_input(&input);
        serde_json::json!({
            "summary": answer.summary(),
            "explanation": answer.explanation(),
            "math": answer.math(),
            "answer": answer,
        }).to_string()
    })
}

/// Accept a formula or a JSON request and return a structured solver answer.
#[pyfunction]
fn solve_universal_json(py: Python<'_>, input: String) -> String {
    py.detach(move || rustmath_universal::solve_json(&input))
}

#[pymodule]
fn rustmath_py(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(formula_presets, m)?)?;
    m.add_function(wrap_pyfunction!(export_targets, m)?)?;
    m.add_class::<PyMathEditor>()?;
    m.add_class::<PyMathWorksheet>()?;
    m.add_class::<PySvgRenderer>()?;
    m.add_class::<PyPlotSampler>()?;
    m.add_class::<PySurfaceSampler>()?;
    m.add_class::<PyParametricSurfaceSampler>()?;
    m.add_class::<PyParametricCurve3DSampler>()?;
    m.add_class::<PyVectorField3DSampler>()?;
    m.add_class::<PyImplicitSurface3DSampler>()?;
    m.add_function(wrap_pyfunction!(convert_formula, m)?)?;
    m.add_function(wrap_pyfunction!(try_convert_formula, m)?)?;
    m.add_function(wrap_pyfunction!(check_formula, m)?)?;
    m.add_function(wrap_pyfunction!(latex_to_datenburg, m)?)?;
    m.add_function(wrap_pyfunction!(datenburg_to_latex, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_svg, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_vector_svg, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_wrapped_svg, m)?)?;
    m.add_function(wrap_pyfunction!(render_doc_html, m)?)?;
    m.add_function(wrap_pyfunction!(render_inline_svg_json, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_lean4, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_lean4_theorem, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_lean4_identity, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_lean4_derivative, m)?)?;
    m.add_function(wrap_pyfunction!(lean4_to_latex, m)?)?;
    m.add_function(wrap_pyfunction!(verify_lean4_json, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_speech_tr, m)?)?;
    m.add_function(wrap_pyfunction!(formula_to_speech_en, m)?)?;
    m.add_function(wrap_pyfunction!(diagnose_formula_json, m)?)?;
    m.add_function(wrap_pyfunction!(solve_inequality_steps_json, m)?)?;
    m.add_function(wrap_pyfunction!(vector_calculus_laplacian, m)?)?;
    m.add_function(wrap_pyfunction!(vector_calculus_divergence, m)?)?;
    m.add_function(wrap_pyfunction!(vector_calculus_curl, m)?)?;
    m.add_function(wrap_pyfunction!(matrix_svd_json, m)?)?;
    m.add_function(wrap_pyfunction!(matrix_least_squares, m)?)?;
    m.add_function(wrap_pyfunction!(number_theory_prime_factors, m)?)?;
    m.add_function(wrap_pyfunction!(number_theory_is_prime, m)?)?;
    m.add_function(wrap_pyfunction!(number_theory_gcd, m)?)?;
    m.add_function(wrap_pyfunction!(stats_linear_regression_json, m)?)?;
    m.add_function(wrap_pyfunction!(stats_normal_cdf, m)?)?;
    m.add_function(wrap_pyfunction!(stats_normal_quantile, m)?)?;
    m.add_function(wrap_pyfunction!(sample_curve_xy, m)?)?;
    m.add_function(wrap_pyfunction!(sample_curve_json, m)?)?;
    m.add_function(wrap_pyfunction!(sample_curves_batch_json, m)?)?;
    m.add_function(wrap_pyfunction!(sample_surface_json, m)?)?;
    m.add_function(wrap_pyfunction!(sample_curve_carbonplot_json, m)?)?;
    m.add_function(wrap_pyfunction!(sample_surface_carbonplot_json, m)?)?;
    m.add_function(wrap_pyfunction!(evaluate_formula, m)?)?;
    m.add_function(wrap_pyfunction!(solve_universal_json, m)?)?;
    m.add_function(wrap_pyfunction!(solve_universal_editor_json, m)?)?;
    m.add_function(wrap_pyfunction!(evaluate_decimal, m)?)?;
    m.add_function(wrap_pyfunction!(minimize_json, m)?)?;
    m.add_function(wrap_pyfunction!(evaluate_batch, m)?)?;
    Ok(())
}
