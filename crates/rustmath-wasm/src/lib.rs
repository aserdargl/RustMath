use rustmath_core::{
    diagnose_latex, generate_lean4_theorem, parse_auto, parse_lean4, to_lean4, to_speech_en,
    to_speech_tr,
};
use rustmath_layout::{
    layout_math_styled, layout_math_wrapped, render_svg_with_font, DefaultMetrics, MathStyle,
    OpenTypeMathFont, SvgRenderOptions,
};
use wasm_bindgen::prelude::*;

/// Render a LaTeX or Datenburg math formula to baseline-aligned inline SVG.
#[wasm_bindgen]
pub fn render_svg(input: &str, font_size: f32, display: bool) -> String {
    let ast = parse_auto(input);
    let style = if display {
        MathStyle::Display
    } else {
        MathStyle::Text
    };
    let layout = layout_math_styled(&ast, &DefaultMetrics, font_size, style, None, false, &[]);
    let mut opts = SvgRenderOptions::inline();
    opts.aria_label = Some(to_speech_en(&ast));
    render_svg_with_font(&layout, None, &opts).svg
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
    let layout = layout_math_wrapped(
        &ast,
        &DefaultMetrics,
        font_size,
        MathStyle::Display,
        max_width,
        None,
        false,
        &[],
    );
    let mut opts = SvgRenderOptions::inline();
    opts.aria_label = Some(to_speech_en(&ast));
    render_svg_with_font(&layout, None, &opts).svg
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

/// Return interactive `SlotHitBox` geometry as JSON for click/hover highlighting in WebView/browser.
#[wasm_bindgen]
pub fn hit_boxes_json(input: &str, font_size: f32, display: bool) -> String {
    let ast = parse_auto(input);
    let style = if display {
        MathStyle::Display
    } else {
        MathStyle::Text
    };
    let layout = layout_math_styled(&ast, &DefaultMetrics, font_size, style, None, false, &[]);
    serde_json::to_string(&layout.hit_boxes).unwrap_or_else(|_| "[]".to_string())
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
    let layout = layout_math_styled(&ast, &DefaultMetrics, font_size, MathStyle::Display, None, false, &[]);
    let mut opts = SvgRenderOptions::inline();
    opts.aria_label = Some(to_speech_en(&ast));
    render_svg_with_font(&layout, None, &opts).svg
}
