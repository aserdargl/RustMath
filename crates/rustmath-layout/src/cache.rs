use std::collections::{HashMap, VecDeque};

use rustmath_core::{
    coalesce_known_aliases, generate_code, parse_auto, to_latex, validate_formula, TargetLang,
};
use serde::{Deserialize, Serialize};

use crate::layout::layout_math_with_aliases;
use crate::metrics::DefaultMetrics;
use crate::opentype_math::OpenTypeMathFont;
use crate::svg::{render_svg_with_font, SvgRenderOptions};

/// Request item for high-throughput batch SVG rendering (e.g. Sheet cells, Calculations rows, Plotter legends).
#[derive(Debug, Clone, Deserialize)]
pub struct BatchSvgRequest {
    /// Optional caller-assigned identifier echoed back in the response (e.g. `"B4"`, `"eq-3"`).
    #[serde(default)]
    pub id: Option<String>,
    /// Formula in either Datenburg syntax (`x**2 / 2`, `Force_max / Area_0`) or LaTeX (`\frac{x^2}{2}`).
    pub text: String,
    /// Target font size in CSS pixels (default `18.0`).
    #[serde(default = "default_inline_font_size")]
    pub font_size: f32,
    /// Foreground SVG color (default `"currentColor"` for CSS light/dark inheritance).
    #[serde(default = "default_fg")]
    pub fg: String,
    /// Outer padding in CSS pixels (default `2.0`).
    #[serde(default = "default_padding")]
    pub padding: f32,
    /// Inline baseline-aligned SVG mode (default `true`).
    #[serde(default = "default_inline")]
    pub inline: bool,
    /// Known multi-letter variable aliases (e.g. `["Force_max", "Area_0"]`).
    #[serde(default)]
    pub aliases: Vec<String>,
    /// Optional font family override (e.g. `"STIX Two Math"`).
    #[serde(default)]
    pub font_family: Option<String>,
}

fn default_inline_font_size() -> f32 {
    18.0
}
fn default_fg() -> String {
    String::from("currentColor")
}
fn default_padding() -> f32 {
    2.0
}
fn default_inline() -> bool {
    true
}

/// Rendered inline SVG + exact metrics + semantic conversion & validation metadata.
#[derive(Debug, Clone, Serialize)]
pub struct CachedFormulaSvg {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub id: Option<String>,
    pub svg: String,
    pub width: f32,
    pub height: f32,
    pub ascent: f32,
    pub descent: f32,
    pub baseline_shift: f32,
    pub latex: String,
    pub datenburg: String,
    pub valid: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    pub cache_hit: bool,
}

/// Telemetry snapshot for `SvgRenderCache`.
#[derive(Debug, Clone, Serialize)]
pub struct SvgCacheStats {
    pub entries: usize,
    pub capacity: usize,
    pub hits: u64,
    pub misses: u64,
    pub hit_rate: f64,
    pub math_font: String,
    pub has_opentype_math: bool,
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct CacheKey {
    text: String,
    font_size_tenths: i32,
    fg: String,
    padding_tenths: i32,
    inline: bool,
    aliases: Vec<String>,
    font_family: Option<String>,
}

/// High-throughput, OpenType `MATH`-backed SVG renderer with bounded in-memory caching.
///
/// Used for read-only worksheet cells and equation legends.
pub struct SvgRenderCache {
    ot_font: Option<OpenTypeMathFont>,
    capacity: usize,
    entries: HashMap<CacheKey, CachedFormulaSvg>,
    order: VecDeque<CacheKey>,
    hits: u64,
    misses: u64,
}

impl Default for SvgRenderCache {
    fn default() -> Self {
        Self::new(4096)
    }
}

impl SvgRenderCache {
    pub fn new(capacity: usize) -> Self {
        Self {
            ot_font: OpenTypeMathFont::from_embedded_or_system(),
            capacity: capacity.max(16),
            entries: HashMap::new(),
            order: VecDeque::new(),
            hits: 0,
            misses: 0,
        }
    }

    /// Replace the document font. Cached glyph IDs and advances belong to the old face.
    pub fn set_math_font(&mut self, font: OpenTypeMathFont) -> Result<(), String> {
        if !font.has_math_table() { return Err("Missing OpenType MATH table".into()); }
        self.ot_font = Some(font);
        self.clear();
        Ok(())
    }

    pub fn clear(&mut self) {
        self.entries.clear();
        self.order.clear();
        self.hits = 0;
        self.misses = 0;
    }

    pub fn stats(&self) -> SvgCacheStats {
        let total = self.hits + self.misses;
        let hit_rate = if total == 0 {
            0.0
        } else {
            self.hits as f64 / total as f64
        };
        let (math_font, has_opentype_math) = match &self.ot_font {
            Some(f) => (f.font_name().to_string(), f.has_math_table()),
            None => (String::from("DefaultMetrics"), false),
        };
        SvgCacheStats {
            entries: self.entries.len(),
            capacity: self.capacity,
            hits: self.hits,
            misses: self.misses,
            hit_rate,
            math_font,
            has_opentype_math,
        }
    }

    /// Render a single formula (LaTeX or Datenburg syntax) to crisp baseline-aligned SVG using cached OpenType MATH metrics.
    #[allow(clippy::too_many_arguments)]
    pub fn render_formula(
        &mut self,
        id: Option<String>,
        text: &str,
        font_size: f32,
        fg: &str,
        padding: f32,
        inline: bool,
        aliases: &[String],
        font_family: Option<&str>,
    ) -> CachedFormulaSvg {
        let clamped_size = font_size.clamp(8.0, 128.0);
        let clamped_pad = padding.clamp(0.0, 48.0);
        let fg_norm = if fg.trim().is_empty() {
            if inline {
                "currentColor"
            } else {
                "#111827"
            }
        } else {
            fg.trim()
        };
        let mut sorted_aliases: Vec<String> = aliases
            .iter()
            .map(|a| a.trim().to_string())
            .filter(|a| !a.is_empty())
            .collect();
        sorted_aliases.sort();
        sorted_aliases.dedup();

        let key = CacheKey {
            text: text.to_string(),
            font_size_tenths: (clamped_size * 10.0).round() as i32,
            fg: fg_norm.to_string(),
            padding_tenths: (clamped_pad * 10.0).round() as i32,
            inline,
            aliases: sorted_aliases.clone(),
            font_family: font_family.map(|s| s.trim().to_string()).filter(|s| !s.is_empty()),
        };

        if let Some(cached) = self.entries.get(&key).cloned() {
            self.hits += 1;
            // True LRU: promote accessed key to most-recently-used position
            if let Some(pos) = self.order.iter().position(|k| k == &key)
                && let Some(k) = self.order.remove(pos) {
                    self.order.push_back(k);
                }
            let mut hit = cached;
            hit.id = id;
            hit.cache_hit = true;
            return hit;
        }

        self.misses += 1;

        let trimmed = text.trim();
        let (valid, error) = if trimmed.is_empty() {
            (true, None)
        } else {
            match validate_formula(trimmed) {
                Ok(()) => (true, None),
                Err(msg) => (false, Some(msg)),
            }
        };

        let raw_ast = parse_auto(trimmed);
        let ast = coalesce_known_aliases(&raw_ast, &sorted_aliases);
        let latex = to_latex(&ast);
        let datenburg = generate_code(&ast, TargetLang::Datenburg);

        let layout = if let Some(ref ot) = self.ot_font {
            layout_math_with_aliases(&ast, ot, clamped_size, None, false, &sorted_aliases)
        } else {
            layout_math_with_aliases(
                &ast,
                &DefaultMetrics,
                clamped_size,
                None,
                false,
                &sorted_aliases,
            )
        };

        let opts = SvgRenderOptions {
            fg_color: fg_norm.to_string(),
            bg_color: None,
            padding: clamped_pad,
            inline_baseline: inline,
            aria_label: if trimmed.is_empty() {
                None
            } else {
                Some(datenburg.clone())
            },
            font_family: key.font_family.clone(),
            outline_glyphs: key.font_family.is_none(),
        };
        let rendered = render_svg_with_font(&layout, self.ot_font.as_ref(), &opts);

        let result = CachedFormulaSvg {
            id: None,
            svg: rendered.svg,
            width: rendered.width,
            height: rendered.height,
            ascent: rendered.ascent,
            descent: rendered.descent,
            baseline_shift: rendered.baseline_shift,
            latex,
            datenburg,
            valid,
            error,
            cache_hit: false,
        };

        if self.entries.len() >= self.capacity
            && let Some(evict_key) = self.order.pop_front() {
                self.entries.remove(&evict_key);
            }
        self.order.push_back(key.clone());
        self.entries.insert(key, result.clone());

        let mut out = result;
        out.id = id;
        out
    }

    /// Render a batch of formulas in one pass — amortizing FFI/IPC overhead for Sheet & Calculations views.
    pub fn render_batch(&mut self, requests: &[BatchSvgRequest]) -> Vec<CachedFormulaSvg> {
        requests
            .iter()
            .map(|req| {
                self.render_formula(
                    req.id.clone(),
                    &req.text,
                    req.font_size,
                    &req.fg,
                    req.padding,
                    req.inline,
                    &req.aliases,
                    req.font_family.as_deref(),
                )
            })
            .collect()
    }
}
