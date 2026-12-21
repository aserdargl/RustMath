use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, OnceLock, RwLock};

use ttf_parser::{Face, GlyphId, OutlineBuilder};

use crate::metrics::{
    DefaultMetrics, FontFace, FontMetrics, MathConstants, StretchyGlyph, StretchyPart,
};

#[derive(Debug, Clone, Copy)]
struct CachedGlyphMetrics {
    adv_em: f32,
    asc_em: f32,
    desc_em: f32,
    ic_em: f32,
    top_accent_em: Option<f32>,
}

type GlyphMetricsCache = Arc<RwLock<HashMap<(char, FontFace), Option<CachedGlyphMetrics>>>>;

/// OpenType `MATH`-table backed math font metrics & vector outline provider.
/// Supports STIX Two Math, Latin Modern Math, Cambria Math (`.ttc`), and standard OpenType fonts.
#[derive(Clone)]
pub struct OpenTypeMathFont {
    data: Arc<Vec<u8>>,
    face_index: u32,
    constants: MathConstants,
    has_math_table: bool,
    font_name: String,
    glyph_cache: GlyphMetricsCache,
}

impl std::fmt::Debug for OpenTypeMathFont {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OpenTypeMathFont")
            .field("font_name", &self.font_name)
            .field("face_index", &self.face_index)
            .field("has_math_table", &self.has_math_table)
            .field("constants", &self.constants)
            .finish()
    }
}

impl OpenTypeMathFont {
    /// Load a `.ttf`, `.otf`, or `.ttc` font file from disk.
    pub fn from_file(path: impl AsRef<Path>) -> Result<Self, String> {
        let path_ref = path.as_ref();
        let bytes = std::fs::read(path_ref)
            .map_err(|e| format!("Font dosyası okunamadı ({}): {}", path_ref.display(), e))?;
        Self::from_bytes(
            bytes,
            path_ref
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("math-font"),
        )
    }

    /// Parse font bytes (`.otf`, `.ttf`, or `.ttc` font collection).
    /// Automatically selects the TTC sub-face that contains an OpenType `MATH` table (e.g., Cambria Math).
    pub fn from_bytes(bytes: Vec<u8>, fallback_name: &str) -> Result<Self, String> {
        let count = ttf_parser::fonts_in_collection(&bytes).unwrap_or(1);
        let mut chosen_index = 0u32;
        let mut has_math = false;

        for idx in 0..count {
            if let Ok(face) = Face::parse(&bytes, idx)
                && face.tables().math.is_some()
            {
                chosen_index = idx;
                has_math = true;
                break;
            }
        }

        let face = Face::parse(&bytes, chosen_index)
            .map_err(|e| format!("OpenType font ayrıştırılamadı: {:?}", e))?;

        let constants = extract_math_constants(&face);
        let font_name = face
            .names()
            .into_iter()
            .find(|n| n.name_id == ttf_parser::name_id::FULL_NAME && n.is_unicode())
            .and_then(|n| n.to_string())
            .unwrap_or_else(|| fallback_name.to_string());

        Ok(Self {
            data: Arc::new(bytes),
            face_index: chosen_index,
            constants,
            has_math_table: has_math,
            font_name,
            glyph_cache: Arc::new(RwLock::new(HashMap::with_capacity(256))),
        })
    }

    /// Load the best available OpenType Math font: uses the compile-time embedded font when
    /// built with `--features embedded-font`, otherwise auto-discovers the best system math font.
    pub fn from_embedded_or_system() -> Option<Self> {
        #[cfg(feature = "embedded-font")]
        {
            static EMBEDDED: OnceLock<Option<OpenTypeMathFont>> = OnceLock::new();
            if let Some(font) = EMBEDDED
                .get_or_init(|| {
                    let bytes = include_bytes!("../assets/STIXTwoMath-Regular.ttf").to_vec();
                    Self::from_bytes(bytes, "STIXTwoMath-Regular.ttf").ok()
                })
                .clone()
            {
                return Some(font);
            }
        }
        Self::load_system_math_font()
    }

    fn system_candidates() -> &'static [&'static str] {
        &[
            // STIX Two Math & Latin Modern Math (OFL-1.1) — preferred if installed
            r"C:\Windows\Fonts\STIXTwoMath-Regular.otf",
            r"C:\Windows\Fonts\latinmodern-math.otf",
            // Windows built-in OpenType MATH font (Cambria Math inside cambria.ttc)
            r"C:\Windows\Fonts\cambria.ttc",
            // Linux paths
            "/usr/share/fonts/opentype/stix/STIXTwoMath-Regular.otf",
            "/usr/share/fonts/truetype/stix/STIXTwoMath-Regular.otf",
            "/usr/share/fonts/opentype/lm-math/latinmodern-math.otf",
            "/usr/share/fonts/texmf/fonts/opentype/public/lm-math/latinmodern-math.otf",
            "/usr/share/fonts/truetype/dejavu/DejaVuMathTeXGyre.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
            // macOS paths
            "/System/Library/Fonts/Supplemental/STIXTwoMath-Regular.otf",
            "/Library/Fonts/STIXTwoMath-Regular.otf",
            "/System/Library/Fonts/Supplemental/Times New Roman.ttf",
        ]
    }

    /// Select a known installed math family or the bundled STIX face.
    /// This does not mutate the default font or affect other documents.
    pub fn from_family(name: &str) -> Option<Self> {
        let matches = |f: &Self| {
            f.has_math_table()
                && f.font_name()
                    .trim_end_matches(" Regular")
                    .eq_ignore_ascii_case(name.trim())
        };
        if let Some(f) = Self::from_embedded_or_system().filter(matches) {
            return Some(f);
        }
        Self::system_candidates()
            .iter()
            .filter_map(|p| Self::from_file(p).ok())
            .find(matches)
    }

    /// Auto-discover and cache the best installed OpenType Math font on the system
    /// (STIX Two Math, Latin Modern Math, Cambria Math, DejaVu Math TeX Gyre, etc.).
    pub fn load_system_math_font() -> Option<Self> {
        static CACHED: OnceLock<Option<OpenTypeMathFont>> = OnceLock::new();
        CACHED
            .get_or_init(|| {
                let mut fallback: Option<OpenTypeMathFont> = None;
                for p in Self::system_candidates() {
                    if Path::new(p).exists()
                        && let Ok(font) = Self::from_file(p)
                    {
                        if font.has_math_table {
                            return Some(font);
                        }
                        if fallback.is_none() {
                            fallback = Some(font);
                        }
                    }
                }
                fallback
            })
            .clone()
    }

    pub fn font_name(&self) -> &str {
        &self.font_name
    }

    pub fn has_math_table(&self) -> bool {
        self.has_math_table
    }

    pub fn face_index(&self) -> u32 {
        self.face_index
    }

    pub fn font_bytes(&self) -> &[u8] {
        &self.data
    }

    pub fn face(&self) -> Option<Face<'_>> {
        Face::parse(&self.data, self.face_index).ok()
    }

    /// Map a character to its Unicode Mathematical Alphanumeric Symbol according to `FontFace`,
    /// falling back to the original character if the font doesn't contain the styled glyph.
    pub fn resolve_glyph(
        &self,
        face: &Face<'_>,
        c: char,
        style: FontFace,
    ) -> Option<(GlyphId, f32)> {
        let mapped = map_math_alphanumeric(c, style);
        let gid = face.glyph_index(mapped).or_else(|| face.glyph_index(c))?;
        let adv = face
            .glyph_hor_advance(gid)
            .map(|a| a as f32 / face.units_per_em() as f32)
            .unwrap_or(0.56);
        Some((gid, adv))
    }

    /// Query OpenType `MATH` vertical glyph variants for stretchy delimiters or large operators
    /// (`∫`, `∑`, `(`, `)`, `[`, `]`, `{`, `}`, `√`). Returns the smallest variant `GlyphId`
    /// whose advance height >= `min_height_px`, if available.
    pub fn vertical_variant_glyph(
        &self,
        c: char,
        size: f32,
        min_height_px: f32,
    ) -> Option<GlyphId> {
        let face = self.face()?;
        let math = face.tables().math?;
        let variants = math.variants?;
        let base_gid = face.glyph_index(c)?;
        let construction = variants.vertical_constructions.get(base_gid)?;
        let upem = face.units_per_em() as f32;
        let scale = size / upem;

        let mut best: Option<GlyphId> = None;
        for record in construction.variants {
            let h_px = record.advance_measurement as f32 * scale;
            best = Some(record.variant_glyph);
            if h_px >= min_height_px * 0.92 {
                return Some(record.variant_glyph);
            }
        }
        best
    }

    /// Outline a single glyph by its OpenType `GlyphId` into a caller-supplied `OutlineBuilder`
    /// transformed into layout coordinates (origin top-left, y downward, baseline at `baseline_y`).
    pub fn outline_glyph_id<B: OutlineBuilder>(
        &self,
        glyph_id: u16,
        size: f32,
        x: f32,
        baseline_y: f32,
        builder: &mut B,
    ) -> bool {
        let Some(face) = self.face() else {
            return false;
        };
        let upem = face.units_per_em().max(1) as f32;
        let scale = size / upem;
        let mut xf = TransformOutline {
            inner: builder,
            ox: x,
            oy: baseline_y,
            scale,
        };
        face.outline_glyph(GlyphId(glyph_id), &mut xf).is_some()
    }

    /// Outline a text string into a caller-supplied `ttf_parser::OutlineBuilder`
    /// transformed into layout coordinates (origin top-left, y downward, baseline at `baseline_y`).
    pub fn outline_text<B: OutlineBuilder>(
        &self,
        text: &str,
        size: f32,
        style: FontFace,
        x: f32,
        baseline_y: f32,
        builder: &mut B,
    ) -> bool {
        let Some(face) = self.face() else {
            return false;
        };
        let upem = face.units_per_em().max(1) as f32;
        let scale = size / upem;
        let mut cursor_x = x;
        let mut drew_any = false;

        for ch in text.chars() {
            if let Some((gid, adv_em)) = self.resolve_glyph(&face, ch, style) {
                let mut xf = TransformOutline {
                    inner: builder,
                    ox: cursor_x,
                    oy: baseline_y,
                    scale,
                };
                if face.outline_glyph(gid, &mut xf).is_some() {
                    drew_any = true;
                }
                cursor_x += adv_em * size;
            } else {
                cursor_x += size * 0.52;
            }
        }
        drew_any
    }

    /// Construct a vertical stretchy glyph (pre-designed variant OR multi-part `GlyphAssembly`).
    fn build_vertical_stretchy(
        &self,
        c: char,
        size: f32,
        min_height_px: f32,
    ) -> Option<StretchyGlyph> {
        let face = self.face()?;
        let math = face.tables().math?;
        let variants = math.variants?;
        let base_gid = face.glyph_index(c)?;
        let construction = variants.vertical_constructions.get(base_gid)?;
        let upem = face.units_per_em().max(1) as f32;
        let scale = size / upem;
        let target_du = min_height_px / scale;

        // 1. Try pre-designed size variants first
        let mut largest_variant: Option<(GlyphId, u16)> = None;
        for record in construction.variants {
            largest_variant = Some((record.variant_glyph, record.advance_measurement));
            if (record.advance_measurement as f32) >= target_du * 0.94 {
                return single_glyph_stretchy(&face, math, record.variant_glyph, scale);
            }
        }

        // 2. If taller than all single variants, assemble from `GlyphAssembly` parts
        if let Some(assembly) = construction.assembly
            && let Some(assembled) = assemble_vertical_parts(
                &face,
                assembly,
                variants.min_connector_overlap,
                target_du,
                scale,
            )
        {
            return Some(assembled);
        }

        // 3. Fallback to largest single variant if assembly is not defined
        if let Some((gid, _)) = largest_variant {
            return single_glyph_stretchy(&face, math, gid, scale);
        }
        None
    }

    /// Construct a horizontal stretchy glyph (pre-designed variant OR multi-part `GlyphAssembly`).
    fn build_horizontal_stretchy(
        &self,
        c: char,
        size: f32,
        min_width_px: f32,
    ) -> Option<StretchyGlyph> {
        let face = self.face()?;
        let math = face.tables().math?;
        let variants = math.variants?;
        let base_gid = face.glyph_index(c)?;
        let construction = variants.horizontal_constructions.get(base_gid)?;
        let upem = face.units_per_em().max(1) as f32;
        let scale = size / upem;
        let target_du = min_width_px / scale;

        // 1. Try pre-designed horizontal variants first
        let mut largest_variant: Option<(GlyphId, u16)> = None;
        for record in construction.variants {
            largest_variant = Some((record.variant_glyph, record.advance_measurement));
            if (record.advance_measurement as f32) >= target_du * 0.94 {
                return single_glyph_stretchy(&face, math, record.variant_glyph, scale);
            }
        }

        // 2. Assemble horizontally from `GlyphAssembly` parts
        if let Some(assembly) = construction.assembly
            && let Some(assembled) = assemble_horizontal_parts(
                &face,
                assembly,
                variants.min_connector_overlap,
                target_du,
                scale,
            )
        {
            return Some(assembled);
        }

        if let Some((gid, _)) = largest_variant {
            return single_glyph_stretchy(&face, math, gid, scale);
        }
        None
    }
}

fn single_glyph_stretchy(
    face: &Face<'_>,
    math: ttf_parser::math::Table<'_>,
    gid: GlyphId,
    scale: f32,
) -> Option<StretchyGlyph> {
    let bb = face.glyph_bounding_box(gid)?;
    let adv_w = face
        .glyph_hor_advance(gid)
        .map(|a| a as f32 * scale)
        .unwrap_or(((bb.x_max - bb.x_min) as f32 * scale).max(2.0));
    let asc = (bb.y_max as f32 * scale).max(0.0);
    let desc = (-bb.y_min as f32 * scale).max(0.0);
    let h = ((bb.y_max - bb.y_min) as f32 * scale).max(1.0);
    let ic = math
        .glyph_info
        .and_then(|gi| gi.italic_corrections)
        .and_then(|ic_tbl| ic_tbl.get(gid))
        .map(|v| (v.value as f32 * scale).max(0.0))
        .unwrap_or(0.0);

    Some(StretchyGlyph {
        parts: vec![StretchyPart {
            glyph_id: gid.0,
            dx: 0.0,
            baseline_dy: bb.y_max as f32 * scale,
        }],
        width: adv_w.max((bb.x_max - bb.x_min) as f32 * scale),
        height: h,
        ascent: asc,
        descent: desc,
        italic_correction: ic,
    })
}

/// Assemble a vertical OpenType `MATH` glyph from bottom-to-top `GlyphAssembly` parts.
fn assemble_vertical_parts(
    face: &Face<'_>,
    assembly: ttf_parser::math::GlyphAssembly<'_>,
    min_overlap: u16,
    target_du: f32,
    scale: f32,
) -> Option<StretchyGlyph> {
    let raw_parts: Vec<ttf_parser::math::GlyphPart> = assembly.parts.into_iter().collect();
    if raw_parts.is_empty() {
        return None;
    }

    let has_extender = raw_parts.iter().any(|p| p.part_flags.extender());
    let max_repeats: usize = if has_extender { 48 } else { 0 };

    // Find minimum extender repeat count `k` whose non-excessive-overlap span reaches `target_du`
    let mut chosen_seq: Vec<ttf_parser::math::GlyphPart> = Vec::new();
    for k in 0..=max_repeats {
        let mut seq = Vec::new();
        for p in &raw_parts {
            if p.part_flags.extender() {
                for _ in 0..k {
                    seq.push(*p);
                }
            } else {
                seq.push(*p);
            }
        }
        if seq.is_empty() {
            continue;
        }
        let max_span = compute_assembly_span(&seq, min_overlap, true);
        chosen_seq = seq;
        if max_span >= target_du {
            break;
        }
    }

    if chosen_seq.is_empty() {
        return None;
    }

    // Compute actual overlap per joint so the assembly matches `target_du` smoothly
    let n = chosen_seq.len();
    let max_span = compute_assembly_span(&chosen_seq, min_overlap, true);
    let min_span = compute_assembly_span(&chosen_seq, min_overlap, false);
    let excess = (max_span - target_du).max(0.0);
    let slack = (max_span - min_span).max(0.0);
    let t = if slack > 1.0 {
        (excess / slack).clamp(0.0, 1.0)
    } else {
        0.0
    };

    // Place parts from bottom to top in design units (y upward)
    let mut y_du = 0.0_f32;
    let mut placements: Vec<(GlyphId, f32)> = Vec::with_capacity(n);
    let mut y_min_du = f32::MAX;
    let mut y_max_du = f32::MIN;
    let mut max_adv_w = 0.0_f32;

    for i in 0..n {
        let part = chosen_seq[i];
        if i > 0 {
            let prev = chosen_seq[i - 1];
            let max_ov = prev.end_connector_length.min(part.start_connector_length) as f32;
            let min_ov = (min_overlap as f32).min(max_ov);
            let ov = min_ov + t * (max_ov - min_ov);
            y_du += prev.full_advance as f32 - ov;
        }
        placements.push((part.glyph_id, y_du));
        if let Some(bb) = face.glyph_bounding_box(part.glyph_id) {
            y_min_du = y_min_du.min(y_du + bb.y_min as f32);
            y_max_du = y_max_du.max(y_du + bb.y_max as f32);
        } else {
            y_min_du = y_min_du.min(y_du);
            y_max_du = y_max_du.max(y_du + part.full_advance as f32);
        }
        if let Some(adv) = face.glyph_hor_advance(part.glyph_id) {
            max_adv_w = max_adv_w.max(adv as f32 * scale);
        }
    }

    if y_max_du <= y_min_du {
        return None;
    }

    let total_h = (y_max_du - y_min_du) * scale;
    let parts: Vec<StretchyPart> = placements
        .into_iter()
        .map(|(gid, py_du)| StretchyPart {
            glyph_id: gid.0,
            dx: 0.0,
            // Top of bounding box is `y_max_du`; baseline of part sits at `py_du`
            baseline_dy: (y_max_du - py_du) * scale,
        })
        .collect();

    let ic = (assembly.italics_correction.value as f32 * scale).max(0.0);
    Some(StretchyGlyph {
        parts,
        width: max_adv_w.max(4.0),
        height: total_h,
        ascent: total_h * 0.5,
        descent: total_h * 0.5,
        italic_correction: ic,
    })
}

/// Assemble a horizontal OpenType `MATH` glyph from left-to-right `GlyphAssembly` parts.
fn assemble_horizontal_parts(
    face: &Face<'_>,
    assembly: ttf_parser::math::GlyphAssembly<'_>,
    min_overlap: u16,
    target_du: f32,
    scale: f32,
) -> Option<StretchyGlyph> {
    let raw_parts: Vec<ttf_parser::math::GlyphPart> = assembly.parts.into_iter().collect();
    if raw_parts.is_empty() {
        return None;
    }

    let has_extender = raw_parts.iter().any(|p| p.part_flags.extender());
    let max_repeats: usize = if has_extender { 48 } else { 0 };

    let mut chosen_seq: Vec<ttf_parser::math::GlyphPart> = Vec::new();
    for k in 0..=max_repeats {
        let mut seq = Vec::new();
        for p in &raw_parts {
            if p.part_flags.extender() {
                for _ in 0..k {
                    seq.push(*p);
                }
            } else {
                seq.push(*p);
            }
        }
        if seq.is_empty() {
            continue;
        }
        let max_span = compute_assembly_span(&seq, min_overlap, true);
        chosen_seq = seq;
        if max_span >= target_du {
            break;
        }
    }

    if chosen_seq.is_empty() {
        return None;
    }

    let n = chosen_seq.len();
    let max_span = compute_assembly_span(&chosen_seq, min_overlap, true);
    let min_span = compute_assembly_span(&chosen_seq, min_overlap, false);
    let excess = (max_span - target_du).max(0.0);
    let slack = (max_span - min_span).max(0.0);
    let t = if slack > 1.0 {
        (excess / slack).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let mut x_du = 0.0_f32;
    let mut placements: Vec<(GlyphId, f32)> = Vec::with_capacity(n);
    let mut y_min_du = f32::MAX;
    let mut y_max_du = f32::MIN;

    for i in 0..n {
        let part = chosen_seq[i];
        if i > 0 {
            let prev = chosen_seq[i - 1];
            let max_ov = prev.end_connector_length.min(part.start_connector_length) as f32;
            let min_ov = (min_overlap as f32).min(max_ov);
            let ov = min_ov + t * (max_ov - min_ov);
            x_du += prev.full_advance as f32 - ov;
        }
        placements.push((part.glyph_id, x_du));
        if let Some(bb) = face.glyph_bounding_box(part.glyph_id) {
            y_min_du = y_min_du.min(bb.y_min as f32);
            y_max_du = y_max_du.max(bb.y_max as f32);
        }
    }

    let last_adv = chosen_seq
        .last()
        .map(|p| p.full_advance as f32)
        .unwrap_or(0.0);
    let total_w = (x_du + last_adv) * scale;
    if y_max_du <= y_min_du {
        y_min_du = 0.0;
        y_max_du = 200.0;
    }
    let total_h = (y_max_du - y_min_du) * scale;
    let baseline_dy = y_max_du * scale;

    let parts: Vec<StretchyPart> = placements
        .into_iter()
        .map(|(gid, px_du)| StretchyPart {
            glyph_id: gid.0,
            dx: px_du * scale,
            baseline_dy,
        })
        .collect();

    let ic = (assembly.italics_correction.value as f32 * scale).max(0.0);
    Some(StretchyGlyph {
        parts,
        width: total_w.max(4.0),
        height: total_h.max(2.0),
        ascent: (y_max_du * scale).max(0.0),
        descent: (-y_min_du * scale).max(0.0),
        italic_correction: ic,
    })
}

fn compute_assembly_span(
    seq: &[ttf_parser::math::GlyphPart],
    min_overlap: u16,
    use_min_overlap: bool,
) -> f32 {
    if seq.is_empty() {
        return 0.0;
    }
    let mut span = seq[0].full_advance as f32;
    for i in 1..seq.len() {
        let max_ov = seq[i - 1]
            .end_connector_length
            .min(seq[i].start_connector_length) as f32;
        let ov = if use_min_overlap {
            (min_overlap as f32).min(max_ov)
        } else {
            max_ov
        };
        span += seq[i].full_advance as f32 - ov;
    }
    span
}

/// Evaluate an OpenType `MATH` staircase kerning table (`Kern`) at `correction_height_du`.
fn eval_math_kern(kern: &ttf_parser::math::Kern<'_>, correction_height_du: f32) -> f32 {
    let count = kern.count();
    for i in 0..count {
        if let Some(h) = kern.height(i)
            && correction_height_du < h.value as f32
        {
            return kern.kern(i).map(|k| k.value as f32).unwrap_or(0.0);
        }
    }
    kern.kern(count).map(|k| k.value as f32).unwrap_or(0.0)
}

impl OpenTypeMathFont {
    /// Fast cached lookup of per-glyph normalized em-metrics (`advance`, `ascent`, `descent`,
    /// `italic_correction`, `top_accent_attachment`), avoiding repeated `Face::parse` calls.
    fn cached_glyph_metrics(&self, ch: char, face_style: FontFace) -> Option<CachedGlyphMetrics> {
        if let Ok(guard) = self.glyph_cache.read()
            && let Some(hit) = guard.get(&(ch, face_style))
        {
            return *hit;
        }
        let computed = (|| {
            let face = self.face()?;
            let upem = face.units_per_em().max(1) as f32;
            let (gid, adv_em) = self.resolve_glyph(&face, ch, face_style)?;
            let (asc_em, desc_em) = face
                .glyph_bounding_box(gid)
                .map(|bb| ((bb.y_max as f32) / upem, (-bb.y_min as f32) / upem))
                .unwrap_or((0.72, 0.22));
            let math_gi = face.tables().math.and_then(|m| m.glyph_info);
            let ic_em = math_gi
                .and_then(|gi| gi.italic_corrections)
                .and_then(|tbl| tbl.get(gid))
                .map(|v| (v.value as f32 / upem).max(0.0))
                .unwrap_or(0.0);
            let top_accent_em = math_gi
                .and_then(|gi| gi.top_accent_attachments)
                .and_then(|tbl| tbl.get(gid))
                .map(|v| v.value as f32 / upem);
            Some(CachedGlyphMetrics {
                adv_em,
                asc_em,
                desc_em,
                ic_em,
                top_accent_em,
            })
        })();
        if let Ok(mut guard) = self.glyph_cache.write() {
            guard.insert((ch, face_style), computed);
        }
        computed
    }
}

impl FontMetrics for OpenTypeMathFont {
    fn measure_text(&self, text: &str, size: f32, face_style: FontFace) -> (f32, f32, f32) {
        let mut total_w = 0.0_f32;
        let mut max_asc = size * 0.72;
        let mut max_desc = size * 0.22;

        for ch in text.chars() {
            if let Some(gm) = self.cached_glyph_metrics(ch, face_style) {
                total_w += gm.adv_em * size;
                max_asc = max_asc.max(gm.asc_em * size);
                max_desc = max_desc.max(gm.desc_em * size);
            } else {
                let (fw, fa, fd) = DefaultMetrics.measure_text(&ch.to_string(), size, face_style);
                total_w += fw;
                max_asc = max_asc.max(fa);
                max_desc = max_desc.max(fd);
            }
        }

        (
            total_w.max(size * 0.22),
            max_asc.min(size * 1.35),
            max_desc.min(size * 0.6),
        )
    }

    fn math_constants(&self) -> MathConstants {
        self.constants
    }

    fn italic_correction(&self, text: &str, size: f32, face_style: FontFace) -> f32 {
        let Some(last_ch) = text.chars().last() else {
            return 0.0;
        };
        self.cached_glyph_metrics(last_ch, face_style)
            .map(|gm| gm.ic_em * size)
            .unwrap_or(0.0)
    }

    fn top_accent_attachment(&self, text: &str, size: f32, face_style: FontFace) -> Option<f32> {
        let mut chars = text.chars();
        let ch = chars.next()?;
        if chars.next().is_some() {
            return None;
        }
        self.cached_glyph_metrics(ch, face_style)?
            .top_accent_em
            .map(|em| em * size)
    }

    fn math_kern_right(
        &self,
        text: &str,
        size: f32,
        face_style: FontFace,
        is_super: bool,
        correction_height: f32,
    ) -> f32 {
        let Some(last_ch) = text.chars().last() else {
            return 0.0;
        };
        let Some(face) = self.face() else {
            return 0.0;
        };
        let Some(math) = face.tables().math else {
            return 0.0;
        };
        let Some(kern_infos) = math.glyph_info.and_then(|gi| gi.kern_infos) else {
            return 0.0;
        };
        let Some((gid, _)) = self.resolve_glyph(&face, last_ch, face_style) else {
            return 0.0;
        };
        let Some(ki) = kern_infos.get(gid) else {
            return 0.0;
        };
        let corner = if is_super {
            ki.top_right
        } else {
            ki.bottom_right
        };
        let Some(kern_tbl) = corner else {
            return 0.0;
        };
        let upem = face.units_per_em().max(1) as f32;
        let scale = size / upem;
        let h_du = correction_height / scale;
        eval_math_kern(&kern_tbl, h_du) * scale
    }

    fn stretchy_vertical_glyph(
        &self,
        c: char,
        size: f32,
        min_height_px: f32,
    ) -> Option<StretchyGlyph> {
        self.build_vertical_stretchy(c, size, min_height_px)
    }

    fn stretchy_horizontal_glyph(
        &self,
        c: char,
        size: f32,
        min_width_px: f32,
    ) -> Option<StretchyGlyph> {
        self.build_horizontal_stretchy(c, size, min_width_px)
    }
}

fn extract_math_constants(face: &Face<'_>) -> MathConstants {
    let mut mc = MathConstants::default();
    let Some(math) = face.tables().math else {
        return mc;
    };
    let Some(c) = math.constants else {
        return mc;
    };
    let upem = face.units_per_em().max(1) as f32;
    let em = |val: i16| (val as f32) / upem;

    let axis = em(c.axis_height().value);
    if axis > 0.1 && axis < 0.6 {
        mc.axis_height = axis;
    }
    let frac_rule = em(c.fraction_rule_thickness().value);
    if frac_rule > 0.01 && frac_rule < 0.2 {
        mc.fraction_rule_thickness = frac_rule;
    }
    let frac_num_gap = em(c.fraction_num_display_style_gap_min().value);
    if frac_num_gap > 0.02 && frac_num_gap < 0.5 {
        mc.fraction_num_gap_min = frac_num_gap;
    }
    let frac_den_gap = em(c.fraction_denom_display_style_gap_min().value);
    if frac_den_gap > 0.02 && frac_den_gap < 0.5 {
        mc.fraction_den_gap_min = frac_den_gap;
    }
    let frac_num_shift = em(c.fraction_numerator_shift_up().value);
    if frac_num_shift > 0.2 && frac_num_shift < 0.8 {
        mc.fraction_num_shift_up = frac_num_shift;
    }
    let frac_den_shift = em(c.fraction_denominator_shift_down().value);
    if frac_den_shift > 0.2 && frac_den_shift < 0.8 {
        mc.fraction_den_shift_down = frac_den_shift;
    }
    let rad_rule = em(c.radical_rule_thickness().value);
    if rad_rule > 0.01 && rad_rule < 0.2 {
        mc.radical_rule_thickness = rad_rule;
    }
    let rad_gap = em(c.radical_display_style_vertical_gap().value);
    if rad_gap > 0.02 && rad_gap < 0.5 {
        mc.radical_vertical_gap = rad_gap;
    }
    let rad_raise = c.radical_degree_bottom_raise_percent() as f32 / 100.0;
    if (0.2..=0.9).contains(&rad_raise) {
        mc.radical_degree_bottom_raise_percent = rad_raise;
    }
    let rad_before = em(c.radical_kern_before_degree().value);
    if (-0.2..=0.6).contains(&rad_before) {
        mc.radical_kern_before_degree = rad_before;
    }
    let rad_after = em(c.radical_kern_after_degree().value);
    if (-1.0..=0.2).contains(&rad_after) {
        mc.radical_kern_after_degree = rad_after;
    }
    let s1 = c.script_percent_scale_down() as f32 / 100.0;
    if (0.5..=0.85).contains(&s1) {
        mc.script_scale = s1;
    }
    let s2 = c.script_script_percent_scale_down() as f32 / 100.0;
    if (0.35..=0.75).contains(&s2) {
        mc.script_script_scale = s2;
    }
    let sup_up = em(c.superscript_shift_up().value);
    if sup_up > 0.15 && sup_up < 0.85 {
        mc.superscript_shift_up = sup_up;
    }
    let sup_cramped = em(c.superscript_shift_up_cramped().value);
    if sup_cramped > 0.10 && sup_cramped < 0.75 {
        mc.superscript_shift_up_cramped = sup_cramped;
    }
    let sup_bot_min = em(c.superscript_bottom_min().value);
    if sup_bot_min > 0.05 && sup_bot_min < 0.6 {
        mc.superscript_bottom_min = sup_bot_min;
    }
    let sup_bot_max = em(c.superscript_bottom_max_with_subscript().value);
    if sup_bot_max > 0.1 && sup_bot_max < 0.8 {
        mc.superscript_bottom_max_with_subscript = sup_bot_max;
    }
    let sub_dn = em(c.subscript_shift_down().value);
    if sub_dn > 0.05 && sub_dn < 0.6 {
        mc.subscript_shift_down = sub_dn;
    }
    let sub_top_max = em(c.subscript_top_max().value);
    if sub_top_max > 0.1 && sub_top_max < 0.8 {
        mc.subscript_top_max = sub_top_max;
    }
    let sub_sup_gap = em(c.sub_superscript_gap_min().value);
    if sub_sup_gap > 0.04 && sub_sup_gap < 0.5 {
        mc.sub_superscript_gap_min = sub_sup_gap;
    }
    let space_after = em(c.space_after_script().value);
    if (0.0..0.3).contains(&space_after) {
        mc.space_after_script = space_after;
    }
    let up_lim = em(c.upper_limit_gap_min().value);
    if up_lim > 0.02 && up_lim < 0.5 {
        mc.upper_limit_gap_min = up_lim;
    }
    let lo_lim = em(c.lower_limit_gap_min().value);
    if lo_lim > 0.02 && lo_lim < 0.5 {
        mc.lower_limit_gap_min = lo_lim;
    }
    let over_rule = em(c.overbar_rule_thickness().value);
    if over_rule > 0.01 && over_rule < 0.2 {
        mc.overbar_rule_thickness = over_rule;
    }
    let disp_min = (c.display_operator_min_height() as f32) / upem;
    if disp_min > 1.0 && disp_min < 3.0 {
        mc.display_operator_min_height = disp_min;
    }
    let acc_base = em(c.accent_base_height().value);
    if acc_base > 0.2 && acc_base < 0.85 {
        mc.accent_base_height = acc_base;
    }

    mc
}

/// Map standard ASCII & Greek letters to Unicode Mathematical Alphanumeric Symbols for OpenType Math fonts.
pub fn map_math_alphanumeric(c: char, face: FontFace) -> char {
    match face {
        FontFace::MathItalic => match c {
            'h' => '\u{210E}', // Planck constant / italic h
            'A'..='Z' => char::from_u32(0x1D434 + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D44E + (c as u32 - 'a' as u32)).unwrap_or(c),
            // Lowercase Greek -> Mathematical Italic Small Greek (U+1D6FC..U+1D714)
            'α'..='ω' => char::from_u32(0x1D6FC + (c as u32 - 'α' as u32)).unwrap_or(c),
            // Special Greek symbol variants in Mathematical Italic block
            '∂' => '\u{1D715}',
            'ϵ' => '\u{1D716}',
            'ϑ' => '\u{1D717}',
            'ϰ' => '\u{1D718}',
            'ϕ' => '\u{1D719}',
            'ϱ' => '\u{1D71A}',
            'ϖ' => '\u{1D71B}',
            _ => c,
        },
        FontFace::MathBold => match c {
            'A'..='Z' => char::from_u32(0x1D400 + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D41A + (c as u32 - 'a' as u32)).unwrap_or(c),
            '0'..='9' => char::from_u32(0x1D7CE + (c as u32 - '0' as u32)).unwrap_or(c),
            // Uppercase Greek -> Mathematical Bold Capital Greek (U+1D6A8..U+1D6C0)
            'Α'..='Ω' => char::from_u32(0x1D6A8 + (c as u32 - 'Α' as u32)).unwrap_or(c),
            '∇' => '\u{1D6C1}',
            // Lowercase Greek -> Mathematical Bold Small Greek (U+1D6C2..U+1D6DA)
            'α'..='ω' => char::from_u32(0x1D6C2 + (c as u32 - 'α' as u32)).unwrap_or(c),
            '∂' => '\u{1D6DB}',
            'ϵ' => '\u{1D6DC}',
            'ϑ' => '\u{1D6DD}',
            'ϰ' => '\u{1D6DE}',
            'ϕ' => '\u{1D6DF}',
            'ϱ' => '\u{1D6E0}',
            'ϖ' => '\u{1D6E1}',
            _ => c,
        },
        FontFace::Blackboard => match c {
            'C' => 'ℂ',
            'H' => 'ℍ',
            'N' => 'ℕ',
            'P' => 'ℙ',
            'Q' => 'ℚ',
            'R' => 'ℝ',
            'Z' => 'ℤ',
            'A'..='Z' => char::from_u32(0x1D538 + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D552 + (c as u32 - 'a' as u32)).unwrap_or(c),
            '0'..='9' => char::from_u32(0x1D7D8 + (c as u32 - '0' as u32)).unwrap_or(c),
            _ => c,
        },
        FontFace::Calligraphic => match c {
            'B' => 'ℬ',
            'E' => 'ℰ',
            'F' => 'ℱ',
            'H' => 'ℋ',
            'I' => 'ℐ',
            'L' => 'ℒ',
            'M' => 'ℳ',
            'R' => 'ℛ',
            'A'..='Z' => char::from_u32(0x1D49C + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D4B6 + (c as u32 - 'a' as u32)).unwrap_or(c),
            _ => c,
        },
        FontFace::Fraktur => match c {
            'C' => 'ℭ',
            'H' => 'ℌ',
            'I' => 'ℑ',
            'R' => 'ℜ',
            'Z' => 'ℨ',
            'A'..='Z' => char::from_u32(0x1D504 + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D51E + (c as u32 - 'a' as u32)).unwrap_or(c),
            _ => c,
        },
        FontFace::SansSerif => match c {
            'A'..='Z' => char::from_u32(0x1D5A0 + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D5BA + (c as u32 - 'a' as u32)).unwrap_or(c),
            '0'..='9' => char::from_u32(0x1D7E2 + (c as u32 - '0' as u32)).unwrap_or(c),
            _ => c,
        },
        FontFace::Monospace => match c {
            'A'..='Z' => char::from_u32(0x1D670 + (c as u32 - 'A' as u32)).unwrap_or(c),
            'a'..='z' => char::from_u32(0x1D68A + (c as u32 - 'a' as u32)).unwrap_or(c),
            '0'..='9' => char::from_u32(0x1D7F6 + (c as u32 - '0' as u32)).unwrap_or(c),
            _ => c,
        },
        FontFace::MathRoman | FontFace::Text => c,
    }
}

struct TransformOutline<'a, B: OutlineBuilder> {
    inner: &'a mut B,
    ox: f32,
    oy: f32,
    scale: f32,
}

impl<'a, B: OutlineBuilder> OutlineBuilder for TransformOutline<'a, B> {
    fn move_to(&mut self, x: f32, y: f32) {
        self.inner
            .move_to(self.ox + x * self.scale, self.oy - y * self.scale);
    }

    fn line_to(&mut self, x: f32, y: f32) {
        self.inner
            .line_to(self.ox + x * self.scale, self.oy - y * self.scale);
    }

    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        self.inner.quad_to(
            self.ox + x1 * self.scale,
            self.oy - y1 * self.scale,
            self.ox + x * self.scale,
            self.oy - y * self.scale,
        );
    }

    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        self.inner.curve_to(
            self.ox + x1 * self.scale,
            self.oy - y1 * self.scale,
            self.ox + x2 * self.scale,
            self.oy - y2 * self.scale,
            self.ox + x * self.scale,
            self.oy - y * self.scale,
        );
    }

    fn close(&mut self) {
        self.inner.close();
    }
}
