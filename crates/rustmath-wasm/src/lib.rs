use rustmath_core::{
    diagnose_latex, generate_lean4_theorem, parse_auto, parse_lean4, to_lean4, to_speech_en,
    to_speech_tr,
};
use rustmath_layout::{
    DefaultMetrics, MathStyle, OpenTypeMathFont, SvgRenderOptions, layout_math_styled,
    layout_math_wrapped, render_svg_with_font,
};
use wasm_bindgen::prelude::*;

/// Values in vars_json are strings so JavaScript cannot round the literals.
#[wasm_bindgen]
pub fn evaluate_decimal(input: &str, digits: u32, vars_json: &str) -> Result<String, JsValue> {
    evaluate_decimal_rounded(input, digits, vars_json, "half-away")
}

#[wasm_bindgen]
pub fn evaluate_decimal_rounded(
    input: &str,
    digits: u32,
    vars_json: &str,
    rounding: &str,
) -> Result<String, JsValue> {
    let vars = serde_json::from_str(vars_json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let mode = rounding
        .parse()
        .map_err(|e: String| JsValue::from_str(&e))?;
    rustmath_core::evaluate_decimal_with_rounding(input, &vars, digits, mode)
        .map_err(|e| JsValue::from_str(&e))
}

#[wasm_bindgen]
pub fn evaluate_decimal_certified(
    input: &str,
    digits: u32,
    vars_json: &str,
    rounding: &str,
) -> Result<String, JsValue> {
    let vars = serde_json::from_str(vars_json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let mode = rounding
        .parse()
        .map_err(|e: String| JsValue::from_str(&e))?;
    rustmath_core::evaluate_decimal_certified(input, &vars, digits, mode)
        .map_err(|e| JsValue::from_str(&e))
}

#[cfg(test)]
#[test]
fn decimal_keeps_source_digits() {
    assert_eq!(
        evaluate_decimal_rounded("sin(pi/6)+1", 0, "{}", "half-even").unwrap(),
        "2"
    );
    assert_eq!(evaluate_decimal("sqrt(2)^2/4", 0, "{}").unwrap(), "1");
    assert_eq!(
        evaluate_decimal_rounded("1.005", 2, "{}", "half-even").unwrap(),
        "1.00"
    );
    assert_eq!(
        evaluate_decimal("x-1", 20, r#"{"x":"1.00000000000000000001"}"#).unwrap(),
        "0.00000000000000000001"
    );
}

/// Parse once. The returned JSON array uses null for undefined samples.
#[wasm_bindgen]
pub fn evaluate_batch_json(
    input: &str,
    variable: &str,
    samples: &[f64],
    vars_json: &str,
) -> Result<String, JsValue> {
    let vars = serde_json::from_str(vars_json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let expr =
        rustmath_core::mathlist_to_expr(&parse_auto(input)).map_err(|e| JsValue::from_str(&e))?;
    let values: Vec<_> = rustmath_core::eval_batch(&expr, variable, samples, &vars)
        .into_iter()
        .map(Result::ok)
        .collect();
    serde_json::to_string(&values).map_err(|e| JsValue::from_str(&e.to_string()))
}

#[cfg(test)]
#[test]
fn batch_keeps_domain_gaps() {
    assert_eq!(
        evaluate_batch_json("a/x", "x", &[-1., 0., 1.], r#"{"a":2}"#).unwrap(),
        "[-2.0,null,2.0]"
    );
}

/// Render a LaTeX or Datenburg math formula to baseline-aligned inline SVG.
#[wasm_bindgen]
pub fn render_svg(input: &str, font_size: f32, display: bool) -> String {
    let ast = parse_auto(input);
    let style = if display {
        MathStyle::Display
    } else {
        MathStyle::Text
    };
    let font = OpenTypeMathFont::from_embedded_or_system();
    let layout = match &font {
        Some(face) => layout_math_styled(&ast, face, font_size, style, None, false, &[]),
        None => layout_math_styled(&ast, &DefaultMetrics, font_size, style, None, false, &[]),
    };
    let mut opts = SvgRenderOptions::inline();
    opts.aria_label = Some(to_speech_en(&ast));
    opts.outline_glyphs = font.is_some();
    render_svg_with_font(&layout, font.as_ref(), &opts).svg
}

/// Render a formula using caller-supplied OpenType MATH font bytes (`.otf`/`.ttf`)
/// into 100% font-independent `<defs>`/`<use>` vector-path SVG.
#[wasm_bindgen]
pub fn render_vector_svg_with_font(
    input: &str,
    font_bytes: &[u8],
    font_size: f32,
    display: bool,
) -> Result<String, JsValue> {
    let font = OpenTypeMathFont::from_bytes(font_bytes.to_vec(), "math-font")
        .map_err(|e| JsValue::from_str(&e))?;
    let ast = parse_auto(input);
    let style = if display {
        MathStyle::Display
    } else {
        MathStyle::Text
    };
    let layout = layout_math_styled(&ast, &font, font_size, style, None, false, &[]);
    let mut opts = SvgRenderOptions::vector_paths();
    opts.inline_baseline = true;
    opts.fg_color = String::from("currentColor");
    opts.padding = 2.0;
    opts.aria_label = Some(to_speech_en(&ast));
    Ok(render_svg_with_font(&layout, Some(&font), &opts).svg)
}

/// Render a long equation with automatic TeX penalty-based line breaking at `max_width`.
#[wasm_bindgen]
pub fn render_wrapped_svg(input: &str, font_size: f32, max_width: f32) -> String {
    let ast = parse_auto(input);
    let font = OpenTypeMathFont::from_embedded_or_system();
    let layout = match &font {
        Some(face) => layout_math_wrapped(
            &ast,
            face,
            font_size,
            MathStyle::Display,
            max_width,
            None,
            false,
            &[],
        ),
        None => layout_math_wrapped(
            &ast,
            &DefaultMetrics,
            font_size,
            MathStyle::Display,
            max_width,
            None,
            false,
            &[],
        ),
    };
    let mut opts = SvgRenderOptions::inline();
    opts.aria_label = Some(to_speech_en(&ast));
    opts.outline_glyphs = font.is_some();
    render_svg_with_font(&layout, font.as_ref(), &opts).svg
}

/// Generate accessible natural-language Turkish speech (`aria-label`) for a formula.
#[wasm_bindgen]
pub fn speech_tr(input: &str) -> String {
    to_speech_tr(&parse_auto(input))
}

/// Generate accessible natural-language English speech (`aria-label`) for a formula.
#[wasm_bindgen]
pub fn speech_en(input: &str) -> String {
    to_speech_en(&parse_auto(input))
}

/// Run span-accurate LaTeX diagnostics and return JSON array of `FormulaDiagnostic`.
#[wasm_bindgen]
pub fn diagnose_json(input: &str) -> String {
    let diags = diagnose_latex(input);
    serde_json::to_string(&diags).unwrap_or_else(|_| "[]".to_string())
}

/// Return interactive `SlotHitBox` geometry as JSON for click/hover highlighting in browser.
#[wasm_bindgen]
pub fn hit_boxes_json(input: &str, font_size: f32, display: bool) -> String {
    let ast = parse_auto(input);
    let style = if display {
        MathStyle::Display
    } else {
        MathStyle::Text
    };
    let font = OpenTypeMathFont::from_embedded_or_system();
    let layout = match &font {
        Some(face) => layout_math_styled(&ast, face, font_size, style, None, false, &[]),
        None => layout_math_styled(&ast, &DefaultMetrics, font_size, style, None, false, &[]),
    };
    serde_json::to_string(&layout.hit_boxes).unwrap_or_else(|_| "[]".to_string())
}

/// Simplify a formula symbolically (polynomial/rational/trig/radical) and return LaTeX.
#[wasm_bindgen]
pub fn simplify_formula_latex(input: &str) -> Result<String, JsValue> {
    let expr =
        rustmath_core::mathlist_to_expr(&parse_auto(input)).map_err(|e| JsValue::from_str(&e))?;
    Ok(rustmath_core::expr_to_latex(&rustmath_core::simplify(
        &expr,
    )))
}

/// Solve an equation or inequality step-by-step and return JSON `StepSolution`.
#[wasm_bindgen]
pub fn solve_steps_json(input: &str, var: &str) -> Result<String, JsValue> {
    let expr =
        rustmath_core::mathlist_to_expr(&parse_auto(input)).map_err(|e| JsValue::from_str(&e))?;
    let sol = match expr {
        rustmath_core::Expr::Compare(_, _, _) => rustmath_core::solve_inequality_steps(&expr, var),
        _ => rustmath_core::solve_equation_steps(&expr, var),
    }
    .map_err(|e| JsValue::from_str(&e))?;
    serde_json::to_string(&sol).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Generate a Lean 4 `ring` / `field_simp; ring` identity theorem for `lhs = rhs`.
#[wasm_bindgen]
pub fn lean4_identity_theorem_wasm(lhs: &str, rhs: &str, name: &str) -> Result<String, JsValue> {
    rustmath_core::lean4_identity_theorem(lhs, rhs, name)
        .map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Translate LaTeX / formula into Lean 4 / Mathlib expression syntax.
#[wasm_bindgen]
pub fn to_lean4_expr(input: &str) -> String {
    to_lean4(&parse_auto(input))
}

/// Generate a full Lean 4 / Mathlib theorem skeleton from a formula.
#[wasm_bindgen]
pub fn to_lean4_theorem(input: &str, theorem_name: &str) -> String {
    generate_lean4_theorem(&parse_auto(input), theorem_name)
}

/// Render a Lean 4 / Mathlib expression directly into inline 2D TeX SVG.
#[wasm_bindgen]
pub fn render_lean4_svg(lean_input: &str, font_size: f32) -> String {
    let ast = parse_lean4(lean_input);
    let font = OpenTypeMathFont::from_embedded_or_system();
    let layout = match &font {
        Some(face) => {
            layout_math_styled(&ast, face, font_size, MathStyle::Display, None, false, &[])
        }
        None => layout_math_styled(
            &ast,
            &DefaultMetrics,
            font_size,
            MathStyle::Display,
            None,
            false,
            &[],
        ),
    };
    let mut opts = SvgRenderOptions::inline();
    opts.aria_label = Some(to_speech_en(&ast));
    opts.outline_glyphs = font.is_some();
    render_svg_with_font(&layout, font.as_ref(), &opts).svg
}

/// Interactive WYSIWYG formula editor for browser / WASM playgrounds.
#[wasm_bindgen]
pub struct WasmMathEditor {
    inner: rustmath_editor::MathEditor,
}

#[wasm_bindgen]
impl WasmMathEditor {
    #[wasm_bindgen(constructor)]
    pub fn new(initial: Option<String>) -> Self {
        let inner = match initial {
            Some(s) if !s.trim().is_empty() => rustmath_editor::MathEditor::from_auto(&s),
            _ => rustmath_editor::MathEditor::new(),
        };
        Self { inner }
    }

    pub fn set_latex(&mut self, latex: &str) {
        self.inner.set_latex(latex);
    }

    pub fn to_latex(&self) -> String {
        self.inner.to_latex()
    }

    pub fn insert_char(&mut self, ch: &str) {
        if let Some(c) = ch.chars().next() {
            self.inner.insert_char(c);
        }
    }

    pub fn insert_command(&mut self, name: &str) -> bool {
        self.inner.insert_command(name)
    }

    pub fn insert_template_latex(&mut self, latex: &str) {
        self.inner.insert_template_latex(latex);
    }

    pub fn backspace(&mut self) {
        self.inner.backspace();
    }

    pub fn delete_forward(&mut self) {
        self.inner.delete_forward();
    }

    pub fn move_left(&mut self, extend_selection: bool) {
        self.inner.move_left(extend_selection);
    }

    pub fn move_right(&mut self, extend_selection: bool) {
        self.inner.move_right(extend_selection);
    }

    pub fn move_up(&mut self) {
        self.inner.move_up();
    }

    pub fn move_down(&mut self) {
        self.inner.move_down();
    }

    pub fn undo(&mut self) -> bool {
        self.inner.undo()
    }

    pub fn redo(&mut self) -> bool {
        self.inner.redo()
    }

    pub fn render_svg(&self, font_size: f32) -> String {
        let sel = rustmath_core::Selection::collapsed(self.inner.cursor().clone());
        let font = OpenTypeMathFont::from_embedded_or_system();
        let layout = match &font {
            Some(face) => layout_math_styled(
                &self.inner.root,
                face,
                font_size,
                MathStyle::Display,
                Some(&sel),
                false,
                &self.inner.known_aliases,
            ),
            None => layout_math_styled(
                &self.inner.root,
                &DefaultMetrics,
                font_size,
                MathStyle::Display,
                Some(&sel),
                false,
                &self.inner.known_aliases,
            ),
        };
        let mut opts = SvgRenderOptions::inline();
        opts.aria_label = Some(to_speech_en(&self.inner.root));
        opts.outline_glyphs = font.is_some();
        render_svg_with_font(&layout, font.as_ref(), &opts).svg
    }

    pub fn evaluate(&self) -> String {
        let latex = self.inner.to_latex();
        match rustmath_core::evaluate_latex(&latex, &std::collections::HashMap::new()) {
            Ok(v) => v.to_string(),
            Err(e) => format!("Err: {e}"),
        }
    }
}

/// Sample a 2D curve with optional parameter map (`params_json`, e.g. `{"a":2.0}`) and return JSON.
#[wasm_bindgen]
pub fn sample_plot_2d_json(
    formula: &str,
    var: &str,
    x_min: f64,
    x_max: f64,
    samples: usize,
    params_json: &str,
) -> Result<String, JsValue> {
    let params: std::collections::HashMap<String, f64> = if params_json.trim().is_empty() {
        std::collections::HashMap::new()
    } else {
        serde_json::from_str(params_json).map_err(|e| JsValue::from_str(&e.to_string()))?
    };
    let data = rustmath_plot::sample_plot_curve(formula, var, x_min, x_max, samples, params, &[])
        .map_err(|e| JsValue::from_str(&e))?;
    serde_json::to_string(&data).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Sample a 3D surface `z = f(x, y)` on `[x_min, x_max] × [y_min, y_max]` and return JSON.
#[wasm_bindgen]
pub fn sample_plot_3d_json(
    formula: &str,
    x_min: f64,
    x_max: f64,
    y_min: f64,
    y_max: f64,
    nx: usize,
    ny: usize,
) -> Result<String, JsValue> {
    let sampler = rustmath_plot::SurfaceSampler::compile(
        formula,
        "x",
        "y",
        std::collections::HashMap::new(),
        &[],
    )
    .map_err(|e| JsValue::from_str(&e))?;
    let mesh = sampler.sample_grid(x_min, x_max, y_min, y_max, nx, ny);
    serde_json::to_string(&mesh).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Accept a formula or a JSON request and return a structured solver answer.
#[wasm_bindgen]
pub fn solve_universal_json(input: &str) -> String {
    rustmath_universal::solve_json(input)
}

#[test]
fn universal_wire_roundtrip() {
    for input in ["x^2=4", r#"{"input":"x^2+1=0","domain":"complex"}"#] {
        let answer: serde_json::Value = serde_json::from_str(&solve_universal_json(input)).unwrap();
        assert_eq!(answer["roots"].as_array().unwrap().len(), 2);
    }
}

#[test]
fn universal_quantities_and_statistics() {
    let read = |input| serde_json::from_str::<serde_json::Value>(&solve_universal_json(input)).unwrap();
    let units = read(r#"{"task":"units","input":"2 [m] -> [cm]"}"#);
    assert_eq!(units["value"], 200.0);
    assert_eq!(units["unit"], "cm");
    assert_eq!(read("mean([1,2,3])")["value"], 2.0);
    assert_eq!(read("random(X~Normal(2,3);E(X^2))")["result"], "13");
    assert_eq!(read("curl(-y;x;0,x,y,z)")["components"][2][0], "2");
}

#[test]
fn universal_calculus_and_isolation() {
    let read = |input| serde_json::from_str::<serde_json::Value>(&solve_universal_json(input)).unwrap();
    let jac = read("jacobian(x+y;2*x-y,x,y)");
    assert_eq!(jac["variables"], serde_json::json!(["x", "y"]));
    assert_eq!(jac["components"][1][0], "2");
    assert_eq!(read("x^2=2")["root_intervals"].as_array().unwrap().len(), 2);
}
