use rustmath_core::{Node, SymbolClass};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum FontFace {
    MathItalic,
    MathRoman,
    MathBold,
    Blackboard,
    Calligraphic,
    Fraktur,
    SansSerif,
    Monospace,
    Text,
}

/// All 8 TeXbook mathematical typesetting styles (Chapter 17 / Appendix G).
///
/// Cramped styles (`*Cramped`) lower superscripts so they do not collide with
/// fraction bars, radical vinculums, or overlying bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum MathStyle {
    Display,
    DisplayCramped,
    Text,
    TextCramped,
    Script,
    ScriptCramped,
    ScriptScript,
    ScriptScriptCramped,
}

impl MathStyle {
    #[inline]
    pub fn is_display(self) -> bool {
        matches!(self, MathStyle::Display | MathStyle::DisplayCramped)
    }

    #[inline]
    pub fn is_cramped(self) -> bool {
        matches!(
            self,
            MathStyle::DisplayCramped
                | MathStyle::TextCramped
                | MathStyle::ScriptCramped
                | MathStyle::ScriptScriptCramped
        )
    }

    #[inline]
    pub fn is_script(self) -> bool {
        matches!(
            self,
            MathStyle::Script
                | MathStyle::ScriptCramped
                | MathStyle::ScriptScript
                | MathStyle::ScriptScriptCramped
        )
    }

    /// Nesting depth: `0` = Display/Text, `1` = Script, `2` = ScriptScript.
    #[inline]
    pub fn depth(self) -> u8 {
        match self {
            MathStyle::Display
            | MathStyle::DisplayCramped
            | MathStyle::Text
            | MathStyle::TextCramped => 0,
            MathStyle::Script | MathStyle::ScriptCramped => 1,
            MathStyle::ScriptScript | MathStyle::ScriptScriptCramped => 2,
        }
    }

    /// Return the cramped counterpart of this style (used for radicands, overlines, etc.).
    #[inline]
    pub fn cramp(self) -> Self {
        match self {
            MathStyle::Display | MathStyle::DisplayCramped => MathStyle::DisplayCramped,
            MathStyle::Text | MathStyle::TextCramped => MathStyle::TextCramped,
            MathStyle::Script | MathStyle::ScriptCramped => MathStyle::ScriptCramped,
            MathStyle::ScriptScript | MathStyle::ScriptScriptCramped => {
                MathStyle::ScriptScriptCramped
            }
        }
    }

    /// TeX style transition for a fraction numerator.
    #[inline]
    pub fn numerator(self) -> Self {
        match self {
            MathStyle::Display => MathStyle::Text,
            MathStyle::DisplayCramped => MathStyle::TextCramped,
            MathStyle::Text => MathStyle::Script,
            MathStyle::TextCramped => MathStyle::ScriptCramped,
            MathStyle::Script | MathStyle::ScriptScript => MathStyle::ScriptScript,
            MathStyle::ScriptCramped | MathStyle::ScriptScriptCramped => {
                MathStyle::ScriptScriptCramped
            }
        }
    }

    /// TeX style transition for a fraction denominator (always cramped).
    #[inline]
    pub fn denominator(self) -> Self {
        self.numerator().cramp()
    }

    /// TeX style transition for a superscript.
    #[inline]
    pub fn superscript(self) -> Self {
        match self {
            MathStyle::Display | MathStyle::Text => MathStyle::Script,
            MathStyle::DisplayCramped | MathStyle::TextCramped => MathStyle::ScriptCramped,
            MathStyle::Script | MathStyle::ScriptScript => MathStyle::ScriptScript,
            MathStyle::ScriptCramped | MathStyle::ScriptScriptCramped => {
                MathStyle::ScriptScriptCramped
            }
        }
    }

    /// TeX style transition for a subscript (always cramped).
    #[inline]
    pub fn subscript(self) -> Self {
        self.superscript().cramp()
    }

    /// TeX style transition for a radical's radicand (always cramped).
    #[inline]
    pub fn radical(self) -> Self {
        self.cramp()
    }
}

/// Full 8-category TeX mathematical atom classes (TeXbook p. 158 & p. 170).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AtomClass {
    Ord,
    Op,
    Bin,
    Rel,
    Open,
    Close,
    Punct,
    Inner,
}

impl From<SymbolClass> for AtomClass {
    fn from(sc: SymbolClass) -> Self {
        match sc {
            SymbolClass::Ordinary | SymbolClass::Number => AtomClass::Ord,
            SymbolClass::Binary => AtomClass::Bin,
            SymbolClass::Relation => AtomClass::Rel,
            SymbolClass::Punct => AtomClass::Punct,
            SymbolClass::Open => AtomClass::Open,
            SymbolClass::Close => AtomClass::Close,
        }
    }
}

/// Classify a raw AST node into its initial TeX atom class before unary/binary resolution.
pub fn raw_node_atom_class(node: &Node) -> AtomClass {
    match node {
        Node::Symbol { class, .. } => AtomClass::from(*class),
        Node::Function { .. } | Node::BigOp { .. } => AtomClass::Op,
        Node::Fraction { .. } | Node::Delimiter { .. } => AtomClass::Inner,
        Node::Script { base, .. } => {
            if base.nodes.len() == 1 {
                raw_node_atom_class(&base.nodes[0])
            } else {
                AtomClass::Ord
            }
        }
        _ => AtomClass::Ord,
    }
}

/// Resolve TeXbook Chapter 18 (Rules 5 & 6) contextual `Bin -> Ord` conversions for a horizontal
/// sequence of math nodes so unary `+`/`-` in `-x`, `(-x)`, `a = -b`, `\sin -x`, `a, -b`, or
/// trailing operators receive tight ordinary spacing instead of binary operator spacing.
pub fn resolve_atom_classes(nodes: &[Node]) -> Vec<AtomClass> {
    let mut classes: Vec<AtomClass> = nodes.iter().map(raw_node_atom_class).collect();
    let len = classes.len();
    for i in 0..len {
        if classes[i] == AtomClass::Bin {
            let prev_forces_ord = if i == 0 {
                true
            } else {
                matches!(
                    classes[i - 1],
                    AtomClass::Bin
                        | AtomClass::Op
                        | AtomClass::Rel
                        | AtomClass::Open
                        | AtomClass::Punct
                )
            };
            let next_forces_ord = if i + 1 >= len {
                true
            } else {
                matches!(
                    classes[i + 1],
                    AtomClass::Rel | AtomClass::Close | AtomClass::Punct
                )
            };
            if prev_forces_ord || next_forces_ord {
                classes[i] = AtomClass::Ord;
            }
        }
    }
    classes
}

/// Normalized OpenType `MATH` table typographic constants (expressed as multiples of font em-size).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MathConstants {
    pub axis_height: f32,
    pub fraction_rule_thickness: f32,
    pub fraction_num_gap_min: f32,
    pub fraction_den_gap_min: f32,
    pub fraction_num_shift_up: f32,
    pub fraction_den_shift_down: f32,
    pub radical_rule_thickness: f32,
    pub radical_vertical_gap: f32,
    pub radical_degree_bottom_raise_percent: f32,
    pub radical_kern_before_degree: f32,
    pub radical_kern_after_degree: f32,
    pub script_scale: f32,
    pub script_script_scale: f32,
    pub superscript_shift_up: f32,
    pub superscript_shift_up_cramped: f32,
    pub superscript_bottom_min: f32,
    pub superscript_bottom_max_with_subscript: f32,
    pub subscript_shift_down: f32,
    pub subscript_top_max: f32,
    pub sub_superscript_gap_min: f32,
    pub space_after_script: f32,
    pub upper_limit_gap_min: f32,
    pub lower_limit_gap_min: f32,
    pub overbar_rule_thickness: f32,
    pub display_operator_min_height: f32,
    pub accent_base_height: f32,
}

impl Default for MathConstants {
    /// Calibrated to OpenType MATH / STIX Two Math / TeX Computer Modern proportions.
    fn default() -> Self {
        Self {
            axis_height: 0.28,
            fraction_rule_thickness: 0.055,
            fraction_num_gap_min: 0.14,
            fraction_den_gap_min: 0.14,
            fraction_num_shift_up: 0.46,
            fraction_den_shift_down: 0.46,
            radical_rule_thickness: 0.055,
            radical_vertical_gap: 0.14,
            radical_degree_bottom_raise_percent: 0.60,
            radical_kern_before_degree: 0.25,
            radical_kern_after_degree: -0.50,
            script_scale: 0.70,
            script_script_scale: 0.54,
            superscript_shift_up: 0.42,
            superscript_shift_up_cramped: 0.34,
            superscript_bottom_min: 0.25,
            superscript_bottom_max_with_subscript: 0.40,
            subscript_shift_down: 0.22,
            subscript_top_max: 0.40,
            sub_superscript_gap_min: 0.16,
            space_after_script: 0.055,
            upper_limit_gap_min: 0.12,
            lower_limit_gap_min: 0.12,
            overbar_rule_thickness: 0.055,
            display_operator_min_height: 1.30,
            accent_base_height: 0.45,
        }
    }
}

/// A single positioned glyph piece inside an OpenType `MATH` stretchy variant or glyph assembly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StretchyPart {
    pub glyph_id: u16,
    /// Horizontal offset relative to the stretchy glyph box's left edge (in px).
    pub dx: f32,
    /// Baseline Y offset relative to the stretchy glyph box's top edge (in px, downward positive).
    pub baseline_dy: f32,
}

/// Result of querying an OpenType `MATH` stretchy vertical or horizontal glyph construction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StretchyGlyph {
    pub parts: Vec<StretchyPart>,
    pub width: f32,
    pub height: f32,
    /// Baseline Y position relative to the top of the stretchy glyph box (useful for single variants).
    pub ascent: f32,
    pub descent: f32,
    /// Italic correction (in px) for the constructed glyph, if provided by the `MATH` table.
    pub italic_correction: f32,
}

/// Abstract font metrics so the layout engine works identically for OpenType MATH, egui, SVG, PNG, PDF, or WASM.
pub trait FontMetrics {
    /// Color for semantic references without an explicit text color.
    fn alias_highlight(&self) -> &str {
        "teal"
    }

    /// Optional glyph ink bounds in em units for a single italic letter.
    fn italic_letter_ink_bounds(&self, _letter: char) -> Option<(f32, f32)> {
        None
    }

    fn measure_text(&self, text: &str, size: f32, face: FontFace) -> (f32, f32, f32);

    /// OpenType MATH table typographic constants for fractions, radicals, scripts, and limits.
    fn math_constants(&self) -> MathConstants {
        MathConstants::default()
    }

    /// OpenType `MATH` italic correction (in px) for the rightmost glyph of `text`.
    fn italic_correction(&self, _text: &str, _size: f32, _face: FontFace) -> f32 {
        0.0
    }

    /// OpenType `MATH` optical top-accent horizontal anchor (in px from left edge of `text`).
    fn top_accent_attachment(&self, _text: &str, _size: f32, _face: FontFace) -> Option<f32> {
        None
    }

    /// OpenType `MATH` 4-corner cut-in kerning on the right side of `text` at `correction_height`
    /// (in px, typically negative to tuck scripts closer to slanted/concave bases like `V_i`, `f^2`).
    fn math_kern_right(
        &self,
        _text: &str,
        _size: f32,
        _face: FontFace,
        _is_super: bool,
        _correction_height: f32,
    ) -> f32 {
        0.0
    }

    /// Query OpenType `MATH` vertical stretchy variant or multi-part glyph assembly
    /// (`(`, `)`, `[`, `]`, `{`, `}`, `⟨`, `⟩`, `⌊`, `⌋`, `⌈`, `⌉`, `√`, `∫`, `∑`, `∏`).
    fn stretchy_vertical_glyph(
        &self,
        _c: char,
        _size: f32,
        _min_height_px: f32,
    ) -> Option<StretchyGlyph> {
        None
    }

    /// Query OpenType `MATH` horizontal stretchy variant or multi-part glyph assembly
    /// (`\overbrace`, `\underbrace`, `\widehat`, `\widetilde`, `\overrightarrow`).
    fn stretchy_horizontal_glyph(
        &self,
        _c: char,
        _size: f32,
        _min_width_px: f32,
    ) -> Option<StretchyGlyph> {
        None
    }
}

/// Proportional math font metrics calibrated to TeX Computer Modern / STIX proportions.
#[derive(Debug, Clone, Copy, Default)]
pub struct DefaultMetrics;

impl DefaultMetrics {
    fn char_width_ratio(c: char) -> f32 {
        match c {
            'i' | 'l' | 'j' | '!' | '|' | '∣' | ',' | '.' | ';' | ':' | '\'' => 0.32,
            'f' | 'r' | 't' | '(' | ')' | '[' | ']' => 0.40,
            '1' => 0.50,
            '0'..='9' => 0.54,
            'm' | 'w' | 'M' | 'W' | '∑' | '∏' | 'Ω' | 'Φ' | 'Ψ' | 'Δ' | '∞' => 0.84,
            '∫' | '∬' | '∭' | '∮' => 0.62,
            '+' | '−' | '-' | '=' | '±' | '∓' | '×' | '÷' | '≤' | '≥' | '≠' | '≈' | '≡' => 0.72,
            '→' | '←' | '↔' | '⇒' | '⇔' | '↦' => 0.88,
            '·' | '∘' | '•' => 0.36,
            ' ' => 0.30,
            'A'..='Z' => 0.68,
            _ => 0.56,
        }
    }
}

impl FontMetrics for DefaultMetrics {
    fn measure_text(&self, text: &str, size: f32, face: FontFace) -> (f32, f32, f32) {
        let bold_factor = if face == FontFace::MathBold { 1.06 } else { 1.0 };
        let width: f32 = text
            .chars()
            .map(|c| Self::char_width_ratio(c) * size * bold_factor)
            .sum();
        let ascent = size * 0.78;
        let descent = size * 0.24;
        (width.max(size * 0.22), ascent, descent)
    }
}

/// Full TeXbook p. 170 8×8 inter-atom horizontal spacing table in `mu` units (`1 em = 18 mu`).
///
/// Spacing codes:
/// - `0` = no space
/// - `1` = thin space (`3mu` = `1/6 em`) always
/// - `2` = thin space (`3mu`) only in Display/Text styles (0 in Script/ScriptScript)
/// - `3` = medium space (`4mu` = `2/9 em`) only in Display/Text styles
/// - `4` = thick space (`5mu` = `5/18 em`) only in Display/Text styles
pub fn tex_inter_atom_space(
    prev: AtomClass,
    next: AtomClass,
    style: MathStyle,
    size: f32,
) -> f32 {
    use AtomClass::*;
    let code: u8 = match (prev, next) {
        // Row: Ord
        (Ord, Op) => 1,
        (Ord, Bin) => 3,
        (Ord, Rel) => 4,
        (Ord, Inner) => 2,
        // Row: Op
        (Op, Ord) => 1,
        (Op, Op) => 1,
        (Op, Rel) => 4,
        (Op, Inner) => 2,
        // Row: Bin
        (Bin, Ord) => 3,
        (Bin, Op) => 3,
        (Bin, Open) => 3,
        (Bin, Inner) => 3,
        // Row: Rel
        (Rel, Ord) => 4,
        (Rel, Op) => 4,
        (Rel, Open) => 4,
        (Rel, Inner) => 4,
        // Row: Open -> always 0
        // Row: Close
        (Close, Op) => 1,
        (Close, Bin) => 3,
        (Close, Rel) => 4,
        (Close, Inner) => 2,
        // Row: Punct
        (Punct, Ord) => 2,
        (Punct, Op) => 2,
        (Punct, Rel) => 2,
        (Punct, Open) => 2,
        (Punct, Close) => 2,
        (Punct, Punct) => 2,
        (Punct, Inner) => 2,
        // Row: Inner
        (Inner, Ord) => 2,
        (Inner, Op) => 1,
        (Inner, Bin) => 3,
        (Inner, Rel) => 4,
        (Inner, Open) => 2,
        (Inner, Punct) => 2,
        (Inner, Inner) => 2,
        _ => 0,
    };

    let is_script = style.is_script();
    let mu: f32 = match code {
        0 => 0.0,
        1 => 3.0,
        2 => if is_script { 0.0 } else { 3.0 },
        3 => if is_script { 0.0 } else { 4.0 },
        4 => if is_script { 0.0 } else { 5.0 },
        _ => 0.0,
    };
    (mu / 18.0) * size
}

/// Legacy inter-atom horizontal spacing helper (kept for backwards compatibility).
pub fn inter_atom_space(prev: Option<SymbolClass>, next: Option<SymbolClass>, size: f32) -> f32 {
    let (Some(p), Some(n)) = (prev, next) else {
        return 0.0;
    };
    tex_inter_atom_space(AtomClass::from(p), AtomClass::from(n), MathStyle::Display, size)
}

/// Script font scaling factor by nesting depth (0 = display, 1 = script, 2+ = scriptscript).
pub fn script_size(base_size: f32, depth: u8) -> f32 {
    script_size_with_constants(base_size, depth, &MathConstants::default())
}

/// Script font scaling using real OpenType MATH `scriptPercentScaleDown` constants.
pub fn script_size_with_constants(base_size: f32, depth: u8, mc: &MathConstants) -> f32 {
    match depth {
        0 => base_size,
        1 => (base_size * mc.script_scale).max(10.0),
        _ => (base_size * mc.script_script_scale).max(8.5),
    }
}
