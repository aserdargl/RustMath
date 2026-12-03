use rustmath_core::{
    extract_row_tag, AccentKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, Path,
    Selection, SlotId, StyleKind, SymbolClass,
};

use crate::display::{DrawItem, LayoutResult, SlotHitBox};
use crate::metrics::{
    resolve_atom_classes, script_size_with_constants, tex_inter_atom_space, AtomClass, FontFace,
    FontMetrics, MathStyle,
};

#[derive(Debug, Clone)]
struct LayoutBox {
    width: f32,
    ascent: f32,
    descent: f32,
    items: Vec<DrawItem>,
    hit_boxes: Vec<SlotHitBox>,
    caret_pos: Option<(f32, f32, f32)>,
}

impl LayoutBox {
    fn new(width: f32, ascent: f32, descent: f32) -> Self {
        Self {
            width,
            ascent,
            descent,
            items: Vec::new(),
            hit_boxes: Vec::new(),
            caret_pos: None,
        }
    }

    fn shift(&mut self, dx: f32, dy: f32) {
        for item in &mut self.items {
            match item {
                DrawItem::Glyph { x, baseline_y, .. }
                | DrawItem::OutlineGlyph { x, baseline_y, .. } => {
                    *x += dx;
                    *baseline_y += dy;
                }
                DrawItem::Rule { x, y, .. }
                | DrawItem::PlaceholderBox { x, y, .. }
                | DrawItem::SelectionRect { x, y, .. } => {
                    *x += dx;
                    *y += dy;
                }
                DrawItem::Circle { cx, cy, .. } => {
                    *cx += dx;
                    *cy += dy;
                }
                DrawItem::Polyline { points, .. } => {
                    for (px, py) in points.iter_mut() {
                        *px += dx;
                        *py += dy;
                    }
                }
                DrawItem::Caret {
                    x,
                    y_top,
                    y_bottom,
                } => {
                    *x += dx;
                    *y_top += dy;
                    *y_bottom += dy;
                }
            }
        }
        for hb in &mut self.hit_boxes {
            hb.x += dx;
            hb.y_top += dy;
            hb.y_bottom += dy;
            for cx in &mut hb.caret_xs {
                *cx += dx;
            }
        }
        if let Some((cx, yt, yb)) = &mut self.caret_pos {
            *cx += dx;
            *yt += dy;
            *yb += dy;
        }
    }

    fn merge(&mut self, mut other: LayoutBox, dx: f32, dy: f32) {
        other.shift(dx, dy);
        self.items.extend(other.items);
        self.hit_boxes.extend(other.hit_boxes);
        if other.caret_pos.is_some() {
            self.caret_pos = other.caret_pos;
        }
    }
}

struct LayoutCtx<'a, M: FontMetrics> {
    metrics: &'a M,
    base_size: f32,
    selection: Option<&'a Selection>,
    show_placeholders: bool,
    color_override: Option<String>,
    face_override: Option<FontFace>,
    known_aliases: &'a [String],
}

impl<'a, M: FontMetrics> LayoutCtx<'a, M> {
    fn clone_ctx(&self) -> Self {
        Self {
            metrics: self.metrics,
            base_size: self.base_size,
            selection: self.selection,
            show_placeholders: self.show_placeholders,
            color_override: self.color_override.clone(),
            face_override: self.face_override,
            known_aliases: self.known_aliases,
        }
    }
}

/// Perform full 2D TeX-inspired math layout for `root` in Display style.
/// Output coordinates have `(0, 0)` at the top-left of the bounding box.
pub fn layout_math<M: FontMetrics>(
    root: &MathList,
    metrics: &M,
    base_size: f32,
    selection: Option<&Selection>,
    show_placeholders: bool,
) -> LayoutResult {
    layout_math_styled(
        root,
        metrics,
        base_size,
        MathStyle::Display,
        selection,
        show_placeholders,
        &[],
    )
}

/// Perform full 2D math layout with semantic highlighting for known variable aliases (Datenburg integration).
pub fn layout_math_with_aliases<M: FontMetrics>(
    root: &MathList,
    metrics: &M,
    base_size: f32,
    selection: Option<&Selection>,
    show_placeholders: bool,
    known_aliases: &[String],
) -> LayoutResult {
    layout_math_styled(
        root,
        metrics,
        base_size,
        MathStyle::Display,
        selection,
        show_placeholders,
        known_aliases,
    )
}

/// Perform full 2D TeX math layout in an explicit `MathStyle` (`Display`, `Text`, `Script`, etc.).
#[allow(clippy::too_many_arguments)]
pub fn layout_math_styled<M: FontMetrics>(
    root: &MathList,
    metrics: &M,
    base_size: f32,
    initial_style: MathStyle,
    selection: Option<&Selection>,
    show_placeholders: bool,
    known_aliases: &[String],
) -> LayoutResult {
    let ctx = LayoutCtx {
        metrics,
        base_size,
        selection,
        show_placeholders,
        color_override: None,
        face_override: None,
        known_aliases,
    };
    let mut b = layout_list(root, &Path::root(), initial_style, &ctx);
    // Shift everything down by `ascent` so top-left is (0, 0) and baseline is at `y = ascent`
    let ascent = b.ascent;
    b.shift(0.0, ascent);
    LayoutResult {
        width: b.width,
        ascent: b.ascent,
        descent: b.descent,
        items: b.items,
        hit_boxes: b.hit_boxes,
        caret_pos: b.caret_pos,
    }
}

/// Perform automatic TeX penalty-based line breaking for equations exceeding `max_width`.
///
/// Breaks preferentially before relations (`=`, `≤`, `→`) and binary operators (`+`, `-`)
/// or after punctuation (`,`, `;`), indenting continuation lines neatly while preserving
/// exact `hit_boxes` and caret geometry.
#[allow(clippy::too_many_arguments)]
pub fn layout_math_wrapped<M: FontMetrics>(
    root: &MathList,
    metrics: &M,
    base_size: f32,
    initial_style: MathStyle,
    max_width: f32,
    selection: Option<&Selection>,
    show_placeholders: bool,
    known_aliases: &[String],
) -> LayoutResult {
    let single = layout_math_styled(
        root,
        metrics,
        base_size,
        initial_style,
        selection,
        show_placeholders,
        known_aliases,
    );
    if max_width <= 0.0 || single.width <= max_width || root.nodes.len() <= 1 {
        return single;
    }

    let ctx = LayoutCtx {
        metrics,
        base_size,
        selection,
        show_placeholders,
        color_override: None,
        face_override: None,
        known_aliases,
    };
    let mc = metrics.math_constants();
    let size = script_size_with_constants(base_size, initial_style.depth(), &mc);
    let atom_classes = resolve_atom_classes(&root.nodes);
    let path = Path::root();

    // Measure every top-level atom once
    let mut boxes: Vec<LayoutBox> = Vec::with_capacity(root.nodes.len());
    for (idx, node) in root.nodes.iter().enumerate() {
        boxes.push(layout_node(node, &path, idx, initial_style, &ctx));
    }

    // Partition into lines using greedy TeX penalty-aware lookback
    let indent = size * 1.4;
    let mut line_ranges: Vec<(usize, usize)> = Vec::new();
    let mut line_start = 0usize;
    let mut cur_x = 0.0_f32;
    let mut best_break: Option<(usize, u32)> = None; // (break_index, penalty)

    for i in 0..boxes.len() {
        let gap = if i > line_start {
            tex_inter_atom_space(atom_classes[i - 1], atom_classes[i], initial_style, size)
        } else {
            0.0
        };
        let next_w = gap + boxes[i].width;
        let line_limit = if line_ranges.is_empty() {
            max_width
        } else {
            (max_width - indent).max(size * 3.0)
        };

        if i > line_start && cur_x + next_w > line_limit {
            let split_at = best_break.map(|(bi, _)| bi).unwrap_or(i);
            line_ranges.push((line_start, split_at));
            line_start = split_at;
            best_break = None;
            // Recompute cur_x from new line_start through i
            cur_x = 0.0;
            for j in line_start..=i {
                let g = if j > line_start {
                    tex_inter_atom_space(atom_classes[j - 1], atom_classes[j], initial_style, size)
                } else {
                    0.0
                };
                cur_x += g + boxes[j].width;
                if j > line_start {
                    if let Some(p) = break_penalty_before(atom_classes[j - 1], atom_classes[j]) {
                        if best_break.map(|(_, bp)| p <= bp).unwrap_or(true) {
                            best_break = Some((j, p));
                        }
                    }
                }
            }
        } else {
            cur_x += next_w;
            if i > line_start {
                if let Some(p) = break_penalty_before(atom_classes[i - 1], atom_classes[i]) {
                    // Prefer lower penalty; ties go to the rightmost break point
                    if best_break.map(|(_, bp)| p <= bp).unwrap_or(true) {
                        best_break = Some((i, p));
                    }
                }
            }
        }
    }
    if line_start < boxes.len() {
        line_ranges.push((line_start, boxes.len()));
    }

    if line_ranges.len() <= 1 {
        return single;
    }

    // Assemble stacked lines vertically
    let row_gap = size * 0.42;
    let mut box_opts: Vec<Option<LayoutBox>> = boxes.into_iter().map(Some).collect();
    let mut stacked = LayoutBox::new(0.0, 0.0, 0.0);
    let mut y_cursor = 0.0_f32;
    let mut max_line_w = 0.0_f32;
    let mut first_ascent = size * 0.78;

    for (line_idx, (start, end)) in line_ranges.iter().copied().enumerate() {
        let x_offset = if line_idx == 0 { 0.0 } else { indent };
        let mut line_asc = size * 0.78;
        let mut line_desc = size * 0.24;
        for j in start..end {
            if let Some(ref b) = box_opts[j] {
                line_asc = line_asc.max(b.ascent);
                line_desc = line_desc.max(b.descent);
            }
        }
        if line_idx == 0 {
            first_ascent = line_asc;
        }
        let baseline_y = y_cursor + line_asc;
        let mut x = x_offset;
        for j in start..end {
            if j > start {
                x += tex_inter_atom_space(atom_classes[j - 1], atom_classes[j], initial_style, size);
            }
            if let Some(b) = box_opts[j].take() {
                let w = b.width;
                stacked.merge(b, x, baseline_y);
                x += w;
            }
        }
        max_line_w = max_line_w.max(x);
        y_cursor += line_asc + line_desc;
        if line_idx + 1 < line_ranges.len() {
            y_cursor += row_gap;
        }
    }

    let total_h = y_cursor.max(size);
    LayoutResult {
        width: max_line_w.max(size * 0.25),
        ascent: first_ascent,
        descent: (total_h - first_ascent).max(size * 0.24),
        items: stacked.items,
        hit_boxes: stacked.hit_boxes,
        caret_pos: stacked.caret_pos,
    }
}

/// TeX-inspired line-break penalty before atom `cur` (lower = more desirable break point).
fn break_penalty_before(prev: AtomClass, cur: AtomClass) -> Option<u32> {
    match (prev, cur) {
        (_, AtomClass::Rel) => Some(500),
        (AtomClass::Punct, _) => Some(600),
        (_, AtomClass::Bin) => Some(700),
        _ => None,
    }
}

fn is_math_italic_char(c: char) -> bool {
    c.is_ascii_alphabetic() || matches!(c, 'α'..='ω' | 'ϵ' | 'ϑ' | 'ϰ' | 'ϕ' | 'ϱ' | 'ϖ')
}

fn resolve_symbol_face(display: &str, class: SymbolClass, face_override: Option<FontFace>) -> FontFace {
    face_override.unwrap_or_else(|| {
        if class == SymbolClass::Ordinary
            && !display.is_empty()
            && display.chars().all(is_math_italic_char)
        {
            FontFace::MathItalic
        } else {
            FontFace::MathRoman
        }
    })
}

/// Inspect the rightmost symbol/function of a `MathList` so scripts can query italic correction
/// and 4-corner OpenType `MATH` cut-in kerning.
fn trailing_symbol_info<'a>(
    list: &'a MathList,
    face_override: Option<FontFace>,
) -> Option<(&'a str, FontFace)> {
    let last = list.nodes.last()?;
    match last {
        Node::Symbol { display, class, .. } => {
            Some((display.as_str(), resolve_symbol_face(display, *class, face_override)))
        }
        Node::Function { name } => Some((name.as_str(), FontFace::MathRoman)),
        Node::Styled { style, body } => {
            let fo = match style {
                StyleKind::Bold => Some(FontFace::MathBold),
                StyleKind::Blackboard => Some(FontFace::Blackboard),
                StyleKind::Calligraphic => Some(FontFace::Calligraphic),
                StyleKind::Roman => Some(FontFace::MathRoman),
                StyleKind::Text => Some(FontFace::Text),
                _ => face_override,
            };
            trailing_symbol_info(body, fo)
        }
        _ => None,
    }
}

/// If a `MathList` consists of a single symbol, return its text and resolved `FontFace`
/// (used for OpenType `MATH` `top_accent_attachments`).
fn single_symbol_info<'a>(
    list: &'a MathList,
    face_override: Option<FontFace>,
) -> Option<(&'a str, FontFace)> {
    if list.nodes.len() != 1 {
        return None;
    }
    match &list.nodes[0] {
        Node::Symbol { display, class, .. } => {
            Some((display.as_str(), resolve_symbol_face(display, *class, face_override)))
        }
        Node::Styled { style, body } => {
            let fo = match style {
                StyleKind::Bold => Some(FontFace::MathBold),
                StyleKind::Blackboard => Some(FontFace::Blackboard),
                StyleKind::Calligraphic => Some(FontFace::Calligraphic),
                StyleKind::Roman => Some(FontFace::MathRoman),
                StyleKind::Text => Some(FontFace::Text),
                _ => face_override,
            };
            single_symbol_info(body, fo)
        }
        _ => None,
    }
}

fn layout_list<M: FontMetrics>(
    list: &MathList,
    path: &Path,
    style: MathStyle,
    ctx: &LayoutCtx<'_, M>,
) -> LayoutBox {
    let mc = ctx.metrics.math_constants();
    let size = script_size_with_constants(ctx.base_size, style.depth(), &mc);
    let default_ascent = size * 0.78;
    let default_descent = size * 0.24;

    if list.is_empty() {
        let box_w = if ctx.show_placeholders && !path.is_root() {
            size * 0.62
        } else {
            size * 0.35
        };
        let mut out = LayoutBox::new(box_w, default_ascent, default_descent);
        if ctx.show_placeholders && !path.is_root() {
            out.items.push(DrawItem::PlaceholderBox {
                x: 1.0,
                y: -default_ascent * 0.85,
                w: box_w - 2.0,
                h: default_ascent * 0.95,
            });
        }
        let caret_x = if path.is_root() { 1.0 } else { box_w * 0.5 };
        if let Some(sel) = ctx.selection {
            if sel.focus.path == *path {
                let yt = -default_ascent * 0.92;
                let yb = default_descent * 0.85;
                out.items.push(DrawItem::Caret {
                    x: caret_x,
                    y_top: yt,
                    y_bottom: yb,
                });
                out.caret_pos = Some((caret_x, yt, yb));
            }
        }
        out.hit_boxes.push(SlotHitBox {
            path: path.clone(),
            x: 0.0,
            y_top: -default_ascent,
            w: box_w,
            y_bottom: default_descent,
            caret_xs: vec![caret_x],
        });
        return out;
    }

    // Resolve TeX atom classes including contextual unary/binary `+`/`-` rules
    let atom_classes = resolve_atom_classes(&list.nodes);

    let mut x = 0.0_f32;
    let mut max_ascent = default_ascent;
    let mut max_descent = default_descent;
    let mut child_boxes: Vec<(f32, LayoutBox)> = Vec::with_capacity(list.nodes.len());
    let mut caret_xs: Vec<f32> = Vec::with_capacity(list.nodes.len() + 1);

    caret_xs.push(0.0);

    for (idx, node) in list.nodes.iter().enumerate() {
        let gap = if idx > 0 {
            tex_inter_atom_space(atom_classes[idx - 1], atom_classes[idx], style, size)
        } else {
            0.0
        };
        x += gap;

        let child = layout_node(node, path, idx, style, ctx);
        max_ascent = max_ascent.max(child.ascent);
        max_descent = max_descent.max(child.descent);

        let w = child.width;
        child_boxes.push((x, child));
        x += w;
        caret_xs.push(x);
    }

    let mut out = LayoutBox::new(x.max(size * 0.25), max_ascent, max_descent);

    // Selection highlight behind glyphs if this list has an active selection range
    if let Some(sel) = ctx.selection {
        if let Some((sel_path, start, end)) = sel.same_list_range() {
            if sel_path == path {
                let x0 = caret_xs.get(start).copied().unwrap_or(0.0);
                let x1 = caret_xs.get(end).copied().unwrap_or(x);
                out.items.push(DrawItem::SelectionRect {
                    x: x0,
                    y: -max_ascent,
                    w: (x1 - x0).max(2.0),
                    h: max_ascent + max_descent,
                });
            }
        }
    }

    for (cx, child) in child_boxes {
        out.merge(child, cx, 0.0);
    }

    // Caret line if cursor sits directly in this list
    if let Some(sel) = ctx.selection {
        if sel.focus.path == *path {
            let cx = caret_xs.get(sel.focus.offset).copied().unwrap_or(x);
            let yt = -default_ascent * 0.95;
            let yb = default_descent * 0.9;
            out.items.push(DrawItem::Caret {
                x: cx,
                y_top: yt,
                y_bottom: yb,
            });
            out.caret_pos = Some((cx, yt, yb));
        }
    }

    out.hit_boxes.push(SlotHitBox {
        path: path.clone(),
        x: 0.0,
        y_top: -max_ascent,
        w: out.width,
        y_bottom: max_descent,
        caret_xs,
    });

    out
}

fn layout_node<M: FontMetrics>(
    node: &Node,
    parent_path: &Path,
    node_idx: usize,
    style: MathStyle,
    ctx: &LayoutCtx<'_, M>,
) -> LayoutBox {
    let mc = ctx.metrics.math_constants();
    let size = script_size_with_constants(ctx.base_size, style.depth(), &mc);
    let axis = size * mc.axis_height; // OpenType MATH axis height above baseline

    match node {
        Node::Symbol { display, class, .. } => {
            let face = resolve_symbol_face(display, *class, ctx.face_override);
            let (w, asc, desc) = ctx.metrics.measure_text(display, size, face);
            let color = ctx.color_override.clone().or_else(|| {
                if *class == SymbolClass::Ordinary
                    && ctx.known_aliases.iter().any(|a| a == display)
                {
                    Some("teal".to_string())
                } else {
                    None
                }
            });
            let mut b = LayoutBox::new(w, asc, desc);
            b.items.push(DrawItem::Glyph {
                x: 0.0,
                baseline_y: 0.0,
                text: display.clone(),
                size,
                face,
                color,
            });
            b
        }

        Node::Function { name } => {
            let face = FontFace::MathRoman;
            let (w, asc, desc) = ctx.metrics.measure_text(name, size, face);
            let mut b = LayoutBox::new(w, asc, desc);
            b.items.push(DrawItem::Glyph {
                x: 0.0,
                baseline_y: 0.0,
                text: name.clone(),
                size,
                face,
                color: ctx.color_override.clone(),
            });
            b
        }

        Node::Placeholder => {
            let w = size * 0.65;
            let asc = size * 0.72;
            let desc = size * 0.12;
            let mut b = LayoutBox::new(w, asc, desc);
            b.items.push(DrawItem::PlaceholderBox {
                x: 1.0,
                y: -asc * 0.9,
                w: w - 2.0,
                h: asc * 0.92,
            });
            b
        }

        Node::Fraction { num, den, kind } => {
            let (num_style, den_style) = match kind {
                FractionKind::Display => (MathStyle::Text, MathStyle::TextCramped),
                FractionKind::Text => (MathStyle::Script, MathStyle::ScriptCramped),
                _ => (style.numerator(), style.denominator()),
            };
            let mut scaled_ctx = ctx.clone_ctx();
            let frac_ctx = if *kind == FractionKind::Standard && style.is_display() {
                // Slightly scale standard display fractions to balance visual density
                scaled_ctx.base_size = ctx.base_size * 0.84;
                &scaled_ctx
            } else {
                ctx
            };
            let num_box = layout_list(
                num,
                &parent_path.with_step(node_idx, SlotId::Num),
                num_style,
                frac_ctx,
            );
            let den_box = layout_list(
                den,
                &parent_path.with_step(node_idx, SlotId::Den),
                den_style,
                frac_ctx,
            );

            let pad_x = size * 0.14;
            let inner_w = num_box.width.max(den_box.width) + pad_x * 2.0;
            let rule_h = (size * mc.fraction_rule_thickness).max(1.1);
            let gap_num = size * mc.fraction_num_gap_min;
            let gap_den = size * mc.fraction_den_gap_min;

            // TeX Rule 15d: respect both standard shift_up/shift_down AND minimum clearance from rule
            let min_num_shift = axis + rule_h * 0.5 + gap_num + num_box.descent;
            let std_num_shift = size * mc.fraction_num_shift_up;
            let num_dy = -min_num_shift.max(std_num_shift);

            let min_den_shift = -axis + rule_h * 0.5 + gap_den + den_box.ascent;
            let std_den_shift = size * mc.fraction_den_shift_down;
            let den_dy = min_den_shift.max(std_den_shift);

            let total_ascent = (-num_dy + num_box.ascent).max(size * 0.8);
            let total_descent = (den_dy + den_box.descent).max(size * 0.25);

            if *kind == FractionKind::Binomial {
                let h = total_ascent + total_descent;
                let (lw, left_items) = build_stretchy_delimiter(
                    ctx.metrics,
                    DelimiterKind::Paren,
                    true,
                    0.0,
                    -total_ascent,
                    h,
                    size,
                    ctx.color_override.clone(),
                );
                let (rw, mut right_items) = build_stretchy_delimiter(
                    ctx.metrics,
                    DelimiterKind::Paren,
                    false,
                    0.0,
                    -total_ascent,
                    h,
                    size,
                    ctx.color_override.clone(),
                );
                let total_w = lw + inner_w + rw;
                let mut b = LayoutBox::new(total_w, total_ascent, total_descent);
                b.items.extend(left_items);
                let num_x = lw + (inner_w - num_box.width) * 0.5;
                let den_x = lw + (inner_w - den_box.width) * 0.5;
                b.merge(num_box, num_x, num_dy);
                b.merge(den_box, den_x, den_dy);
                shift_items(&mut right_items, lw + inner_w, 0.0);
                b.items.extend(right_items);
                b
            } else {
                let margin = size * 0.08;
                let mut b = LayoutBox::new(inner_w + margin * 2.0, total_ascent, total_descent);
                let num_x = margin + (inner_w - num_box.width) * 0.5;
                let den_x = margin + (inner_w - den_box.width) * 0.5;
                b.merge(num_box, num_x, num_dy);
                b.merge(den_box, den_x, den_dy);
                b.items.push(DrawItem::Rule {
                    x: margin,
                    y: -axis - rule_h * 0.5,
                    w: inner_w,
                    h: rule_h,
                    color: ctx.color_override.clone(),
                });
                b
            }
        }

        Node::Radical { radicand, index } => {
            // Radicand is always laid out in cramped style so superscripts clear the vinculum
            let rad_box = layout_list(
                radicand,
                &parent_path.with_step(node_idx, SlotId::Radicand),
                style.radical(),
                ctx,
            );
            let idx_box = index.as_ref().map(|idx_list| {
                layout_list(
                    idx_list,
                    &parent_path.with_step(node_idx, SlotId::Index),
                    MathStyle::ScriptScript,
                    ctx,
                )
            });

            let rule_h = (size * mc.radical_rule_thickness).max(1.2);
            let top_pad = size * mc.radical_vertical_gap;
            let top_y = -(rad_box.ascent + top_pad);
            let bot_y = rad_box.descent;
            let target_h = (bot_y - top_y) + rule_h;

            // Try OpenType MATH stretchy `√` glyph first
            if let Some(sg) = ctx.metrics.stretchy_vertical_glyph('√', size, target_h) {
                let sign_h = sg.height.max(target_h);
                let extra_h = (sign_h - target_h).max(0.0);
                let sign_top = top_y - extra_h * 0.5;
                let sign_bot = sign_top + sign_h;
                let sign_w = sg.width;

                let (idx_x_offset, rad_sign_x) = if let Some(ref ib) = idx_box {
                    let before = (size * mc.radical_kern_before_degree).max(0.0);
                    let after = size * mc.radical_kern_after_degree;
                    let sign_x = (before + ib.width + after).max(0.0);
                    (before, sign_x)
                } else {
                    (0.0, 0.0)
                };

                let rad_x = rad_sign_x + sign_w;
                let total_w = rad_x + rad_box.width + size * 0.10;
                let idx_baseline_y = idx_box.as_ref().map(|ib| {
                    let raise = sign_h * mc.radical_degree_bottom_raise_percent;
                    sign_bot - raise - ib.descent
                });
                let idx_top_ascent = idx_box
                    .as_ref()
                    .zip(idx_baseline_y)
                    .map(|(ib, iy)| -iy + ib.ascent)
                    .unwrap_or(0.0);

                let total_ascent = (-sign_top + rule_h * 0.5).max(idx_top_ascent);
                let total_descent = sign_bot.max(bot_y);

                let mut b = LayoutBox::new(total_w, total_ascent, total_descent);
                for part in sg.parts {
                    b.items.push(DrawItem::OutlineGlyph {
                        x: rad_sign_x + part.dx,
                        baseline_y: sign_top + part.baseline_dy,
                        glyph_id: part.glyph_id,
                        size,
                        fallback_text: "√".to_string(),
                        color: ctx.color_override.clone(),
                    });
                }
                // Vinculum bar seamlessly joining top-right of the OpenType `√` glyph
                b.items.push(DrawItem::Rule {
                    x: rad_x - rule_h * 0.8,
                    y: sign_top,
                    w: rad_box.width + size * 0.10 + rule_h * 0.8,
                    h: rule_h,
                    color: ctx.color_override.clone(),
                });
                if let (Some(ib), Some(iy)) = (idx_box, idx_baseline_y) {
                    b.merge(ib, idx_x_offset, iy);
                }
                b.merge(rad_box, rad_x, 0.0);
                return b;
            }

            // Fallback: crisp vector polyline radical sign
            let hook_w = (size * 0.52).max(11.0);
            let left_extra = idx_box
                .as_ref()
                .map(|ib| (ib.width - hook_w * 0.35).max(0.0))
                .unwrap_or(0.0);

            let total_ascent = (-top_y + rule_h).max(
                idx_box
                    .as_ref()
                    .map(|ib| ib.ascent + size * 0.45)
                    .unwrap_or(0.0),
            );
            let rad_x = left_extra + hook_w;
            let total_w = rad_x + rad_box.width + size * 0.12;

            let mut b = LayoutBox::new(total_w, total_ascent, bot_y);

            let hx0 = left_extra;
            let hx1 = left_extra + hook_w * 0.25;
            let hx2 = left_extra + hook_w * 0.52;
            let hx3 = rad_x;
            let mid_y = (top_y + bot_y) * 0.35;

            b.items.push(DrawItem::Polyline {
                points: vec![
                    (hx0, mid_y),
                    (hx1, mid_y - size * 0.06),
                    (hx2, bot_y - rule_h * 0.5),
                    (hx3, top_y),
                    (total_w - size * 0.06, top_y),
                ],
                stroke_width: rule_h.max(1.4),
                color: ctx.color_override.clone(),
            });

            if let Some(ib) = idx_box {
                let ix = (left_extra + hook_w * 0.45 - ib.width).max(0.0);
                let iy = mid_y - size * 0.14 - ib.descent;
                b.merge(ib, ix, iy);
            }
            b.merge(rad_box, rad_x, 0.0);
            b
        }

        Node::Script { base, sup, sub } => {
            // Highlight subscripted aliases like `Force_max` / `Area_0` when registered in `known_aliases`
            let script_ctx = if let Some(lo) = sub {
                let candidate = format!(
                    "{}_{}",
                    rustmath_core::to_unicode_plain(base),
                    rustmath_core::to_unicode_plain(lo)
                );
                if ctx.color_override.is_none()
                    && ctx.known_aliases.iter().any(|a| a == &candidate)
                {
                    let mut c = ctx.clone_ctx();
                    c.color_override = Some("teal".to_string());
                    Some(c)
                } else {
                    None
                }
            } else {
                None
            };
            let eff_ctx = script_ctx.as_ref().unwrap_or(ctx);

            let base_box = if base.is_empty() {
                LayoutBox::new(size * 0.12, size * 0.72, size * 0.2)
            } else {
                layout_list(
                    base,
                    &parent_path.with_step(node_idx, SlotId::Base),
                    style,
                    eff_ctx,
                )
            };

            let sup_style = style.superscript();
            let sub_style = style.subscript();
            let sup_box = sup.as_ref().map(|s| {
                layout_list(s, &parent_path.with_step(node_idx, SlotId::Sup), sup_style, ctx)
            });
            let sub_box = sub.as_ref().map(|s| {
                layout_list(s, &parent_path.with_step(node_idx, SlotId::Sub), sub_style, eff_ctx)
            });

            // OpenType MATH italic correction & 4-corner cut-in kerning
            let trailing = trailing_symbol_info(base, eff_ctx.face_override);
            let ic = trailing
                .map(|(txt, face)| ctx.metrics.italic_correction(txt, size, face))
                .unwrap_or(0.0);

            // Base vertical shifts using cramped vs non-cramped OpenType MATH constants
            let std_sup_shift = if style.is_cramped() {
                size * mc.superscript_shift_up_cramped
            } else {
                size * mc.superscript_shift_up
            };
            let mut sup_shift = (base_box.ascent * 0.56).max(std_sup_shift);
            if let Some(ref sb) = sup_box {
                // Ensure superscript ink bottom clears `superscript_bottom_min`
                sup_shift = sup_shift.max(size * mc.superscript_bottom_min + sb.descent);
            }

            let mut sub_shift = (base_box.descent + size * mc.subscript_shift_down)
                .max(size * mc.subscript_shift_down);
            if let Some(ref sb) = sub_box {
                // Ensure subscript ink top stays below `subscript_top_max`
                sub_shift = sub_shift.max(sb.ascent - size * mc.subscript_top_max);
            }

            // TeX Rule 18e: prevent vertical collision when BOTH superscript and subscript exist
            if let (Some(sup_b), Some(sub_b)) = (&sup_box, &sub_box) {
                let min_gap = size * mc.sub_superscript_gap_min;
                // In baseline-relative y-up units: sup_bottom = sup_shift - sup_b.descent,
                // sub_top = -(sub_shift - sub_b.ascent) = sub_b.ascent - sub_shift
                let sup_bottom = sup_shift - sup_b.descent;
                let sub_top = sub_b.ascent - sub_shift;
                let gap = sup_bottom - sub_top;
                if gap < min_gap {
                    let deficit = min_gap - gap;
                    // First push superscript up up to `superscript_bottom_max_with_subscript`
                    let max_sup_bottom = size * mc.superscript_bottom_max_with_subscript;
                    let can_raise_sup = (max_sup_bottom - sup_bottom).max(0.0);
                    let raise_sup = deficit.min(can_raise_sup);
                    sup_shift += raise_sup;
                    // Push subscript down for any remaining deficit
                    let remaining = (deficit - raise_sup).max(0.0);
                    sub_shift += remaining;
                }
            }

            let sup_dy = -sup_shift;
            let sub_dy = sub_shift;

            // Compute horizontal positions with italic correction + OpenType MATH cut-in kerning
            let sup_kern = if let (Some((txt, face)), Some(sb)) = (trailing, &sup_box) {
                ctx.metrics
                    .math_kern_right(txt, size, face, true, sup_shift - sb.descent)
            } else {
                0.0
            };
            let sub_kern = if let (Some((txt, face)), Some(sb)) = (trailing, &sub_box) {
                ctx.metrics
                    .math_kern_right(txt, size, face, false, sb.ascent - sub_shift)
            } else {
                0.0
            };

            let sup_x = (base_box.width + ic + sup_kern).max(base_box.width * 0.65);
            let sub_x = (base_box.width + sub_kern).max(base_box.width * 0.65);

            let sup_right = sup_box.as_ref().map(|s| sup_x + s.width).unwrap_or(base_box.width);
            let sub_right = sub_box.as_ref().map(|s| sub_x + s.width).unwrap_or(base_box.width);
            let after_space = if sup_box.is_some() || sub_box.is_some() {
                size * mc.space_after_script
            } else {
                0.0
            };
            let total_w = sup_right.max(sub_right) + after_space;

            let mut total_ascent = base_box.ascent;
            let mut total_descent = base_box.descent;
            if let Some(sb) = &sup_box {
                total_ascent = total_ascent.max(-sup_dy + sb.ascent);
            }
            if let Some(sb) = &sub_box {
                total_descent = total_descent.max(sub_dy + sb.descent);
            }

            let mut b = LayoutBox::new(total_w, total_ascent, total_descent);
            b.merge(base_box, 0.0, 0.0);
            if let Some(sb) = sup_box {
                b.merge(sb, sup_x, sup_dy);
            }
            if let Some(sb) = sub_box {
                b.merge(sb, sub_x, sub_dy);
            }
            b
        }

        Node::BigOp { kind, lower, upper } => {
            if kind.is_extensible_arrow() {
                let lo_box = lower.as_ref().map(|l| {
                    layout_list(
                        l,
                        &parent_path.with_step(node_idx, SlotId::Lower),
                        style.subscript(),
                        ctx,
                    )
                });
                let hi_box = upper.as_ref().map(|u| {
                    layout_list(
                        u,
                        &parent_path.with_step(node_idx, SlotId::Upper),
                        style.superscript(),
                        ctx,
                    )
                });
                let hi_w = hi_box.as_ref().map(|h| h.width).unwrap_or(0.0);
                let lo_w = lo_box.as_ref().map(|l| l.width).unwrap_or(0.0);
                let pad_x = size * 0.42;
                let arrow_w = hi_w.max(lo_w).max(size * 0.9) + pad_x * 2.0;
                let sw = (size * mc.fraction_rule_thickness).max(1.2);
                let ah = size * 0.18;
                let arrow_y = -axis;
                let gap = size * 0.14;

                let hi_dy = hi_box
                    .as_ref()
                    .map(|h| arrow_y - ah * 0.7 - gap - h.descent)
                    .unwrap_or(arrow_y);
                let lo_dy = lo_box
                    .as_ref()
                    .map(|l| arrow_y + ah * 0.7 + gap + l.ascent)
                    .unwrap_or(arrow_y);

                let total_asc = hi_box
                    .as_ref()
                    .map(|h| (-hi_dy + h.ascent).max(axis + ah))
                    .unwrap_or((axis + ah).max(size * 0.72));
                let total_desc = lo_box
                    .as_ref()
                    .map(|l| (lo_dy + l.descent).max(size * 0.24))
                    .unwrap_or(size * 0.24);

                let mut b = LayoutBox::new(arrow_w, total_asc, total_desc);
                let col = ctx.color_override.clone();
                // Horizontal shaft
                b.items.push(DrawItem::Polyline {
                    points: vec![(0.0, arrow_y), (arrow_w, arrow_y)],
                    stroke_width: sw,
                    color: col.clone(),
                });
                // Arrowhead (right or left)
                let head_pts = if matches!(kind, rustmath_core::BigOpKind::XRightArrow) {
                    vec![
                        (arrow_w - ah, arrow_y - ah * 0.75),
                        (arrow_w, arrow_y),
                        (arrow_w - ah, arrow_y + ah * 0.75),
                    ]
                } else {
                    vec![
                        (ah, arrow_y - ah * 0.75),
                        (0.0, arrow_y),
                        (ah, arrow_y + ah * 0.75),
                    ]
                };
                b.items.push(DrawItem::Polyline {
                    points: head_pts,
                    stroke_width: sw,
                    color: col,
                });
                if let Some(hb) = hi_box {
                    let hx = (arrow_w - hb.width) * 0.5;
                    b.merge(hb, hx, hi_dy);
                }
                if let Some(lb) = lo_box {
                    let lx = (arrow_w - lb.width) * 0.5;
                    b.merge(lb, lx, lo_dy);
                }
                return b;
            }

            let is_display = style.is_display();
            let sym = kind.symbol();
            let single_char = {
                let mut cs = sym.chars();
                match (cs.next(), cs.next()) {
                    (Some(c), None) => Some(c),
                    _ => None,
                }
            };

            // Try OpenType MATH display operator variant when in Display style
            let ot_display_op = if is_display && !kind.is_text_op() {
                let min_h = size
                    * if kind.is_integral() {
                        mc.display_operator_min_height.max(1.75)
                    } else {
                        mc.display_operator_min_height
                    };
                single_char.and_then(|c| ctx.metrics.stretchy_vertical_glyph(c, size, min_h))
            } else {
                None
            };

            let (op_w, eff_op_asc, eff_op_desc, op_ic, op_items) = if let Some(sg) = ot_display_op {
                let half_h = sg.height * 0.5;
                let top_y = -(half_h + axis);
                let items: Vec<DrawItem> = sg
                    .parts
                    .into_iter()
                    .map(|p| DrawItem::OutlineGlyph {
                        x: p.dx,
                        baseline_y: top_y + p.baseline_dy,
                        glyph_id: p.glyph_id,
                        size,
                        fallback_text: sym.to_string(),
                        color: ctx.color_override.clone(),
                    })
                    .collect();
                (sg.width, half_h + axis, half_h - axis, sg.italic_correction, items)
            } else {
                let op_size = if kind.is_text_op() {
                    size
                } else if is_display {
                    if kind.is_integral() {
                        size * 1.85
                    } else {
                        size * 1.65
                    }
                } else if kind.is_integral() {
                    size * 1.30
                } else {
                    size * 1.20
                };
                let (w, asc, desc) = ctx.metrics.measure_text(sym, op_size, FontFace::MathRoman);
                let ic = ctx.metrics.italic_correction(sym, op_size, FontFace::MathRoman);
                let op_dy = if kind.is_text_op() {
                    0.0
                } else {
                    (asc - desc) * 0.5 - axis
                };
                let items = vec![DrawItem::Glyph {
                    x: 0.0,
                    baseline_y: op_dy,
                    text: sym.to_string(),
                    size: op_size,
                    face: FontFace::MathRoman,
                    color: ctx.color_override.clone(),
                }];
                (w, asc - op_dy, desc + op_dy, ic, items)
            };

            let lo_box = lower.as_ref().map(|l| {
                layout_list(
                    l,
                    &parent_path.with_step(node_idx, SlotId::Lower),
                    style.subscript(),
                    ctx,
                )
            });
            let hi_box = upper.as_ref().map(|u| {
                layout_list(
                    u,
                    &parent_path.with_step(node_idx, SlotId::Upper),
                    style.superscript(),
                    ctx,
                )
            });

            // Integrals (and non-display inline big ops) place limits to the right;
            // Display-style sums/products/limits stack them above and below.
            let place_side_limits = kind.is_integral() || !is_display;

            if place_side_limits {
                let hi_x = op_w + op_ic + size * 0.03;
                let lo_x = if kind.is_integral() {
                    (op_w - op_ic * 0.35).max(op_w * 0.72)
                } else {
                    op_w + size * 0.03
                };
                let hi_right = hi_box.as_ref().map(|h| hi_x + h.width).unwrap_or(op_w);
                let lo_right = lo_box.as_ref().map(|l| lo_x + l.width).unwrap_or(op_w);
                let total_w = hi_right.max(lo_right) + size * mc.space_after_script;

                let hi_dy = -(eff_op_asc * 0.72);
                let lo_dy = eff_op_desc * 0.85;
                let total_asc = eff_op_asc.max(
                    hi_box.as_ref().map(|h| -hi_dy + h.ascent).unwrap_or(0.0),
                );
                let total_desc = eff_op_desc.max(
                    lo_box.as_ref().map(|l| lo_dy + l.descent).unwrap_or(0.0),
                );

                let mut b = LayoutBox::new(total_w, total_asc, total_desc);
                b.items.extend(op_items);
                if let Some(hb) = hi_box {
                    b.merge(hb, hi_x, hi_dy);
                }
                if let Some(lb) = lo_box {
                    b.merge(lb, lo_x, lo_dy);
                }
                b
            } else {
                // Display-style stacked limits above and below (`\sum`, `\prod`, `\lim`, `\bigcup`, ...)
                let hi_w = hi_box.as_ref().map(|h| h.width).unwrap_or(0.0);
                let lo_w = lo_box.as_ref().map(|l| l.width).unwrap_or(0.0);
                let delta = op_ic * 0.5;
                let col_w = op_w.max(hi_w + delta).max(lo_w + delta);
                let up_gap = size * mc.upper_limit_gap_min;
                let lo_gap = size * mc.lower_limit_gap_min;

                let hi_dy = hi_box
                    .as_ref()
                    .map(|h| -(eff_op_asc + up_gap + h.descent))
                    .unwrap_or(0.0);
                let lo_dy = lo_box
                    .as_ref()
                    .map(|l| eff_op_desc + lo_gap + l.ascent)
                    .unwrap_or(0.0);

                let total_asc = hi_box
                    .as_ref()
                    .map(|h| -hi_dy + h.ascent)
                    .unwrap_or(eff_op_asc);
                let total_desc = lo_box
                    .as_ref()
                    .map(|l| lo_dy + l.descent)
                    .unwrap_or(eff_op_desc);

                let mut b = LayoutBox::new(col_w, total_asc, total_desc);
                let mut shifted_op = op_items;
                shift_items(&mut shifted_op, (col_w - op_w) * 0.5, 0.0);
                b.items.extend(shifted_op);
                if let Some(hb) = hi_box {
                    let x = (col_w - hb.width) * 0.5 + delta * 0.5;
                    b.merge(hb, x, hi_dy);
                }
                if let Some(lb) = lo_box {
                    let x = (col_w - lb.width) * 0.5 - delta * 0.5;
                    b.merge(lb, x, lo_dy);
                }
                b
            }
        }

        Node::Delimiter { kind, body } => {
            let inner = layout_list(
                body,
                &parent_path.with_step(node_idx, SlotId::Body),
                style,
                ctx,
            );
            let pad_y = size * 0.06;
            // Center delimiter symmetrically around math axis (TeXbook Rule 19)
            let half_span = (inner.ascent - axis)
                .max(inner.descent + axis)
                .max(size * 0.52)
                + pad_y;
            let asc = (axis + half_span).max(inner.ascent + pad_y);
            let desc = (half_span - axis).max(inner.descent + pad_y);
            let h = asc + desc;

            let (lw, left_items) = build_stretchy_delimiter(
                ctx.metrics,
                *kind,
                true,
                0.0,
                -asc,
                h,
                size,
                ctx.color_override.clone(),
            );
            let (rw, mut right_items) = build_stretchy_delimiter(
                ctx.metrics,
                *kind,
                false,
                0.0,
                -asc,
                h,
                size,
                ctx.color_override.clone(),
            );
            let inner_pad = size * 0.05;
            let total_w = lw + inner.width + inner_pad * 2.0 + rw;

            let mut b = LayoutBox::new(total_w, asc, desc);
            b.items.extend(left_items);
            b.merge(inner, lw + inner_pad, 0.0);
            shift_items(&mut right_items, lw + inner_pad * 2.0 + b.width - lw - rw - inner_pad * 2.0, 0.0);
            b.items.extend(right_items);
            b
        }

        Node::Matrix { kind, rows } => {
            let nrows = rows.len().max(1);
            let ncols = rows.iter().map(|r| r.len()).max().unwrap_or(1).max(1);

            let cell_style = if *kind == MatrixKind::Substack {
                style.cramp()
            } else if *kind == MatrixKind::SmallMatrix {
                MathStyle::Script
            } else if kind.is_multiline_env() {
                style
            } else {
                MathStyle::Text
            };

            let mut cell_boxes: Vec<Vec<LayoutBox>> = Vec::with_capacity(nrows);
            let mut col_widths = vec![
                if kind.is_aligned_columns() {
                    size * 0.15
                } else {
                    size * 0.6
                };
                ncols
            ];
            let mut row_ascents = vec![size * 0.72; nrows];
            let mut row_descents = vec![size * 0.24; nrows];
            let mut row_labels: Vec<Option<String>> = Vec::with_capacity(nrows);

            let mut auto_eq_num = 1usize;
            for (r, row) in rows.iter().enumerate() {
                let (custom_tag, no_tag) = extract_row_tag(row);
                let label = if let Some(t) = custom_tag {
                    Some(format!("({})", t))
                } else if kind.is_numbered() && !no_tag {
                    let s = format!("({})", auto_eq_num);
                    auto_eq_num += 1;
                    Some(s)
                } else {
                    None
                };
                row_labels.push(label);

                let mut rb = Vec::with_capacity(ncols);
                for (c, cell) in row.iter().enumerate() {
                    let cb = layout_list(
                        cell,
                        &parent_path.with_step(node_idx, SlotId::Cell(r, c)),
                        cell_style,
                        ctx,
                    );
                    col_widths[c] = col_widths[c].max(cb.width);
                    row_ascents[r] = row_ascents[r].max(cb.ascent);
                    row_descents[r] = row_descents[r].max(cb.descent);
                    rb.push(cb);
                }
                cell_boxes.push(rb);
            }

            let col_gap_for = |c: usize| -> f32 {
                if kind.is_aligned_columns() {
                    if c % 2 == 0 {
                        size * 0.14
                    } else {
                        size * 0.90
                    }
                } else if kind.is_gathered() {
                    size * 0.25
                } else {
                    size * 0.55
                }
            };

            let row_gap = if *kind == MatrixKind::Substack || *kind == MatrixKind::SmallMatrix {
                size * 0.14
            } else if kind.is_multiline_env() || *kind == MatrixKind::Cases {
                size * 0.42
            } else {
                size * 0.30
            };

            let mut content_w: f32 = col_widths.iter().sum();
            for c in 0..ncols.saturating_sub(1) {
                content_w += col_gap_for(c);
            }
            let content_h: f32 = (0..nrows)
                .map(|r| row_ascents[r] + row_descents[r])
                .sum::<f32>()
                + row_gap * (nrows.saturating_sub(1) as f32);

            let label_size = (size * 0.82).max(11.0);
            let max_label_w = row_labels
                .iter()
                .flatten()
                .map(|lbl| ctx.metrics.measure_text(lbl, label_size, FontFace::MathRoman).0)
                .fold(0.0_f32, f32::max);
            let label_area_w = if max_label_w > 0.0 {
                size * 1.1 + max_label_w
            } else {
                0.0
            };

            let (left_d, right_d) = kind.delimiters();
            let pad_y = if *kind == MatrixKind::Cases {
                size * 0.18
            } else {
                size * 0.14
            };
            let total_h = content_h + pad_y * 2.0;

            // Center matrix vertically on math axis
            let total_asc = total_h * 0.5 + axis;
            let total_desc = total_h * 0.5 - axis;

            let (lw, left_items) = if let Some(ld) = left_d {
                let (dw, items) = build_stretchy_delimiter(
                    ctx.metrics,
                    ld,
                    true,
                    0.0,
                    -total_asc,
                    total_h,
                    size,
                    ctx.color_override.clone(),
                );
                (dw + size * 0.08, items)
            } else {
                (0.0, Vec::new())
            };

            let (rw, mut right_items) = if let Some(rd) = right_d {
                let (dw, items) = build_stretchy_delimiter(
                    ctx.metrics,
                    rd,
                    false,
                    0.0,
                    -total_asc,
                    total_h,
                    size,
                    ctx.color_override.clone(),
                );
                (dw + size * 0.08, items)
            } else {
                (0.0, Vec::new())
            };

            let total_w = lw + content_w + rw + label_area_w;
            let mut b = LayoutBox::new(total_w, total_asc, total_desc);
            b.items.extend(left_items);

            let mut y_cursor = -total_asc + pad_y;
            for (r, row_vec) in cell_boxes.into_iter().enumerate() {
                let baseline_y = y_cursor + row_ascents[r];
                let mut x_cursor = lw;
                for (c, cb) in row_vec.into_iter().enumerate() {
                    let cx = if kind.is_aligned_columns() {
                        if c % 2 == 0 {
                            x_cursor + (col_widths[c] - cb.width)
                        } else {
                            x_cursor
                        }
                    } else if *kind == MatrixKind::Cases {
                        x_cursor
                    } else {
                        x_cursor + (col_widths[c] - cb.width) * 0.5
                    };
                    b.merge(cb, cx, baseline_y);
                    x_cursor += col_widths[c] + col_gap_for(c);
                }

                // Draw right-aligned equation number `(1)`, `(2)` or custom `\tag{...}`
                if let Some(ref lbl) = row_labels[r] {
                    let (lw_lbl, _, _) =
                        ctx.metrics.measure_text(lbl, label_size, FontFace::MathRoman);
                    let lx = total_w - lw_lbl;
                    b.items.push(DrawItem::Glyph {
                        x: lx,
                        baseline_y,
                        text: lbl.clone(),
                        size: label_size,
                        face: FontFace::MathRoman,
                        color: ctx.color_override.clone(),
                    });
                }

                y_cursor += row_ascents[r] + row_descents[r] + row_gap;
            }

            if !right_items.is_empty() {
                shift_items(&mut right_items, lw + content_w + size * 0.08, 0.0);
                b.items.extend(right_items);
            }

            // Augmented matrix (`\begin{array}{cc|c}`): draw vertical divider before the last column
            if *kind == MatrixKind::Augmented && ncols >= 2 {
                let mut bar_x = lw;
                for c in 0..(ncols - 1) {
                    bar_x += col_widths[c];
                    if c + 1 < ncols - 1 {
                        bar_x += col_gap_for(c);
                    } else {
                        bar_x += col_gap_for(c) * 0.5;
                    }
                }
                let sw = (size * mc.fraction_rule_thickness).max(1.0);
                b.items.push(DrawItem::Rule {
                    x: bar_x - sw * 0.5,
                    y: -total_asc + pad_y * 0.5,
                    w: sw,
                    h: (total_h - pad_y).max(size),
                    color: ctx.color_override.clone(),
                });
            }
            b
        }

        Node::Accent { kind, body } => {
            let inner = layout_list(
                body,
                &parent_path.with_step(node_idx, SlotId::Body),
                style.cramp(),
                ctx,
            );
            let w = inner.width.max(size * 0.45);
            let sw = (size * mc.overbar_rule_thickness).max(1.2);
            let gap = size * 0.11;
            let top = -inner.ascent - gap;
            let bot = inner.descent + gap;

            // Use OpenType MATH `top_accent_attachments` for optical centering on slanted glyphs (`i`, `f`, `A`)
            let accent_cx = single_symbol_info(body, ctx.face_override)
                .and_then(|(txt, face)| ctx.metrics.top_accent_attachment(txt, size, face))
                .unwrap_or(w * 0.5);

            let mut asc = inner.ascent;
            let mut desc = inner.descent;
            let mut extra_items = Vec::new();
            let col = ctx.color_override.clone();

            match kind {
                AccentKind::Overline | AccentKind::Bar => {
                    extra_items.push(DrawItem::Rule {
                        x: 0.0,
                        y: top,
                        w,
                        h: sw,
                        color: col,
                    });
                    asc += gap + sw * 2.0;
                }
                AccentKind::Underline => {
                    extra_items.push(DrawItem::Rule {
                        x: 0.0,
                        y: bot,
                        w,
                        h: sw,
                        color: col,
                    });
                    desc += gap + sw * 2.0;
                }
                AccentKind::Hat => {
                    if let Some(sg) = ctx.metrics.stretchy_horizontal_glyph('\u{0302}', size, w) {
                        let gx = accent_cx - sg.width * 0.5;
                        let gy_top = top - sg.height;
                        for part in sg.parts {
                            extra_items.push(DrawItem::OutlineGlyph {
                                x: gx + part.dx,
                                baseline_y: gy_top + part.baseline_dy,
                                glyph_id: part.glyph_id,
                                size,
                                fallback_text: "^".to_string(),
                                color: col.clone(),
                            });
                        }
                        asc += gap + sg.height + sw * 0.5;
                    } else {
                        let h = size * 0.18;
                        let hw = (w * 0.42).min(size * 0.42);
                        extra_items.push(DrawItem::Polyline {
                            points: vec![
                                (accent_cx - hw, top),
                                (accent_cx, top - h),
                                (accent_cx + hw, top),
                            ],
                            stroke_width: sw,
                            color: col,
                        });
                        asc += gap + h + sw;
                    }
                }
                AccentKind::Vec => {
                    let y = top - size * 0.06;
                    let ah = size * 0.12;
                    let x0 = (accent_cx - w * 0.48).max(0.0);
                    let x1 = x0 + w * 0.96;
                    extra_items.push(DrawItem::Polyline {
                        points: vec![(x0, y), (x1, y)],
                        stroke_width: sw,
                        color: col.clone(),
                    });
                    extra_items.push(DrawItem::Polyline {
                        points: vec![
                            (x1 - ah, y - ah * 0.7),
                            (x1, y),
                            (x1 - ah, y + ah * 0.7),
                        ],
                        stroke_width: sw,
                        color: col,
                    });
                    asc += gap + ah + sw;
                }
                AccentKind::Dot => {
                    let r = (size * 0.055).max(1.35);
                    extra_items.push(DrawItem::Circle {
                        cx: accent_cx,
                        cy: top - r,
                        r,
                        color: col,
                    });
                    asc += gap + r * 2.5;
                }
                AccentKind::Ddot => {
                    let r = (size * 0.055).max(1.35);
                    let sep = r * 1.9;
                    extra_items.push(DrawItem::Circle {
                        cx: accent_cx - sep,
                        cy: top - r,
                        r,
                        color: col.clone(),
                    });
                    extra_items.push(DrawItem::Circle {
                        cx: accent_cx + sep,
                        cy: top - r,
                        r,
                        color: col,
                    });
                    asc += gap + r * 2.5;
                }
                AccentKind::Tilde => {
                    if let Some(sg) = ctx.metrics.stretchy_horizontal_glyph('\u{0303}', size, w) {
                        let gx = accent_cx - sg.width * 0.5;
                        let gy_top = top - sg.height;
                        for part in sg.parts {
                            extra_items.push(DrawItem::OutlineGlyph {
                                x: gx + part.dx,
                                baseline_y: gy_top + part.baseline_dy,
                                glyph_id: part.glyph_id,
                                size,
                                fallback_text: "~".to_string(),
                                color: col.clone(),
                            });
                        }
                        asc += gap + sg.height + sw * 0.5;
                    } else {
                        let a = size * 0.08;
                        let span = w * 0.84;
                        let x0 = accent_cx - span * 0.5;
                        let pts: Vec<(f32, f32)> = (0..=16)
                            .map(|i| {
                                let t = i as f32 / 16.0;
                                let px = x0 + t * span;
                                let py = top - a - (t * std::f32::consts::TAU).sin() * a;
                                (px, py)
                            })
                            .collect();
                        extra_items.push(DrawItem::Polyline {
                            points: pts,
                            stroke_width: sw,
                            color: col,
                        });
                        asc += gap + a * 2.5;
                    }
                }
                AccentKind::Overbrace => {
                    if let Some(sg) = ctx.metrics.stretchy_horizontal_glyph('⏞', size, w) {
                        let gx = (w - sg.width) * 0.5;
                        let gy_top = top - sg.height;
                        for part in sg.parts {
                            extra_items.push(DrawItem::OutlineGlyph {
                                x: gx + part.dx,
                                baseline_y: gy_top + part.baseline_dy,
                                glyph_id: part.glyph_id,
                                size,
                                fallback_text: "⏞".to_string(),
                                color: col.clone(),
                            });
                        }
                        asc += gap + sg.height + sw * 0.5;
                    } else {
                        let h = size * 0.22;
                        extra_items.push(DrawItem::Polyline {
                            points: smooth_horizontal_brace(0.0, w, top, -h),
                            stroke_width: sw,
                            color: col,
                        });
                        asc += gap + h + sw;
                    }
                }
                AccentKind::Underbrace => {
                    if let Some(sg) = ctx.metrics.stretchy_horizontal_glyph('⏟', size, w) {
                        let gx = (w - sg.width) * 0.5;
                        let gy_top = bot;
                        for part in sg.parts {
                            extra_items.push(DrawItem::OutlineGlyph {
                                x: gx + part.dx,
                                baseline_y: gy_top + part.baseline_dy,
                                glyph_id: part.glyph_id,
                                size,
                                fallback_text: "⏟".to_string(),
                                color: col.clone(),
                            });
                        }
                        desc += gap + sg.height + sw * 0.5;
                    } else {
                        let h = size * 0.22;
                        extra_items.push(DrawItem::Polyline {
                            points: smooth_horizontal_brace(0.0, w, bot, h),
                            stroke_width: sw,
                            color: col,
                        });
                        desc += gap + h + sw;
                    }
                }
            }

            let mut b = LayoutBox::new(w, asc, desc);
            b.merge(inner, 0.0, 0.0);
            b.items.extend(extra_items);
            b
        }

        Node::Styled { style: sk, body } => {
            if matches!(sk, StyleKind::EquationTag | StyleKind::NoTag) {
                return LayoutBox::new(0.0, 0.0, 0.0);
            }
            match sk {
                StyleKind::Boxed => {
                    let inner = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    let pad = size * 0.18;
                    let sw = (size * mc.fraction_rule_thickness).max(1.1);
                    let total_w = inner.width + pad * 2.0 + sw * 2.0;
                    let total_asc = inner.ascent + pad + sw;
                    let total_desc = inner.descent + pad + sw;
                    let total_h = total_asc + total_desc;
                    let col = ctx.color_override.clone();
                    let mut b = LayoutBox::new(total_w, total_asc, total_desc);
                    b.merge(inner, pad + sw, 0.0);
                    // Top, bottom, left, right border rules
                    b.items.push(DrawItem::Rule {
                        x: 0.0,
                        y: -total_asc,
                        w: total_w,
                        h: sw,
                        color: col.clone(),
                    });
                    b.items.push(DrawItem::Rule {
                        x: 0.0,
                        y: total_desc - sw,
                        w: total_w,
                        h: sw,
                        color: col.clone(),
                    });
                    b.items.push(DrawItem::Rule {
                        x: 0.0,
                        y: -total_asc,
                        w: sw,
                        h: total_h,
                        color: col.clone(),
                    });
                    b.items.push(DrawItem::Rule {
                        x: total_w - sw,
                        y: -total_asc,
                        w: sw,
                        h: total_h,
                        color: col,
                    });
                    return b;
                }
                StyleKind::Cancel => {
                    let mut inner = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    let sw = (size * mc.fraction_rule_thickness).max(1.2);
                    let pad = size * 0.06;
                    inner.items.push(DrawItem::Polyline {
                        points: vec![
                            (-pad, inner.descent + pad),
                            (inner.width + pad, -inner.ascent - pad),
                        ],
                        stroke_width: sw,
                        color: ctx.color_override.clone(),
                    });
                    return inner;
                }
                StyleKind::Phantom => {
                    let inner = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    // Reserve exact geometry without emitting any visible draw primitives
                    return LayoutBox::new(inner.width, inner.ascent, inner.descent);
                }
                StyleKind::ColorBox(bg) => {
                    let inner = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    let pad = size * 0.14;
                    let total_w = inner.width + pad * 2.0;
                    let total_asc = inner.ascent + pad;
                    let total_desc = inner.descent + pad;
                    let mut b = LayoutBox::new(total_w, total_asc, total_desc);
                    b.items.push(DrawItem::Rule {
                        x: 0.0,
                        y: -total_asc,
                        w: total_w,
                        h: total_asc + total_desc,
                        color: Some(bg.clone()),
                    });
                    b.merge(inner, pad, 0.0);
                    return b;
                }
                StyleKind::Space(mu) => {
                    let w = (*mu as f32 / 18.0) * size;
                    return LayoutBox::new(w, size * 0.72, size * 0.22);
                }
                StyleKind::CustomDelim(left_ch, right_ch) => {
                    let inner = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    let pad_y = size * 0.06;
                    let half_span = (inner.ascent - axis)
                        .max(inner.descent + axis)
                        .max(size * 0.52)
                        + pad_y;
                    let asc = (axis + half_span).max(inner.ascent + pad_y);
                    let desc = (half_span - axis).max(inner.descent + pad_y);
                    let h = asc + desc;

                    let (lw, left_items) = if let Some(lk) = delim_char_to_kind(*left_ch) {
                        build_stretchy_delimiter(
                            ctx.metrics,
                            lk,
                            true,
                            0.0,
                            -asc,
                            h,
                            size,
                            ctx.color_override.clone(),
                        )
                    } else {
                        (0.0, Vec::new())
                    };
                    let (rw, mut right_items) = if let Some(rk) = delim_char_to_kind(*right_ch) {
                        build_stretchy_delimiter(
                            ctx.metrics,
                            rk,
                            false,
                            0.0,
                            -asc,
                            h,
                            size,
                            ctx.color_override.clone(),
                        )
                    } else {
                        (0.0, Vec::new())
                    };
                    let lpad = if lw > 0.0 { size * 0.05 } else { 0.0 };
                    let rpad = if rw > 0.0 { size * 0.05 } else { 0.0 };
                    let total_w = lw + lpad + inner.width + rpad + rw;
                    let mut b = LayoutBox::new(total_w, asc, desc);
                    b.items.extend(left_items);
                    let inner_w = inner.width;
                    b.merge(inner, lw + lpad, 0.0);
                    if !right_items.is_empty() {
                        shift_items(&mut right_items, lw + lpad + inner_w + rpad, 0.0);
                        b.items.extend(right_items);
                    }
                    return b;
                }
                StyleKind::SizedDelim(level, ch) => {
                    let factor = match level {
                        1 => 1.25,
                        2 => 1.65,
                        3 => 2.10,
                        _ => 2.55,
                    };
                    let h = size * factor;
                    let asc = h * 0.5 + axis;
                    let desc = h * 0.5 - axis;
                    let is_left = matches!(ch, '(' | '[' | '{' | '⟨' | '⌊' | '⌈');
                    if let Some(dk) = delim_char_to_kind(*ch) {
                        let (w, items) = build_stretchy_delimiter(
                            ctx.metrics,
                            dk,
                            is_left,
                            0.0,
                            -asc,
                            h,
                            size,
                            ctx.color_override.clone(),
                        );
                        let mut b = LayoutBox::new(w, asc, desc);
                        b.items.extend(items);
                        return b;
                    }
                    return LayoutBox::new(size * 0.3, asc, desc);
                }
                StyleKind::MiddleDelim(ch) => {
                    let h = size * 1.55;
                    let asc = h * 0.5 + axis;
                    let desc = h * 0.5 - axis;
                    let pad = size * 0.14;
                    let dk = delim_char_to_kind(*ch).unwrap_or(DelimiterKind::Abs);
                    let (w, mut items) = build_stretchy_delimiter(
                        ctx.metrics,
                        dk,
                        true,
                        0.0,
                        -asc,
                        h,
                        size,
                        ctx.color_override.clone(),
                    );
                    shift_items(&mut items, pad, 0.0);
                    let mut b = LayoutBox::new(w + pad * 2.0, asc, desc);
                    b.items.extend(items);
                    return b;
                }
                StyleKind::Overset(top_list) => {
                    let base_box = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    let top_box = layout_list(
                        top_list,
                        &parent_path.with_step(node_idx, SlotId::Upper),
                        style.superscript(),
                        ctx,
                    );
                    let col_w = base_box.width.max(top_box.width);
                    let gap = size * mc.upper_limit_gap_min;
                    let top_dy = -(base_box.ascent + gap + top_box.descent);
                    let total_asc = -top_dy + top_box.ascent;
                    let mut b = LayoutBox::new(col_w, total_asc, base_box.descent);
                    let bx = (col_w - base_box.width) * 0.5;
                    let tx = (col_w - top_box.width) * 0.5;
                    b.merge(base_box, bx, 0.0);
                    b.merge(top_box, tx, top_dy);
                    return b;
                }
                StyleKind::Underset(bot_list) => {
                    let base_box = layout_list(
                        body,
                        &parent_path.with_step(node_idx, SlotId::Body),
                        style,
                        ctx,
                    );
                    let bot_box = layout_list(
                        bot_list,
                        &parent_path.with_step(node_idx, SlotId::Lower),
                        style.subscript(),
                        ctx,
                    );
                    let col_w = base_box.width.max(bot_box.width);
                    let gap = size * mc.lower_limit_gap_min;
                    let bot_dy = base_box.descent + gap + bot_box.ascent;
                    let total_desc = bot_dy + bot_box.descent;
                    let mut b = LayoutBox::new(col_w, base_box.ascent, total_desc);
                    let bx = (col_w - base_box.width) * 0.5;
                    let lx = (col_w - bot_box.width) * 0.5;
                    b.merge(base_box, bx, 0.0);
                    b.merge(bot_box, lx, bot_dy);
                    return b;
                }
                _ => {}
            }
            let mut child_ctx = ctx.clone_ctx();
            match sk {
                StyleKind::Bold => child_ctx.face_override = Some(FontFace::MathBold),
                StyleKind::Blackboard => child_ctx.face_override = Some(FontFace::Blackboard),
                StyleKind::Calligraphic => child_ctx.face_override = Some(FontFace::Calligraphic),
                StyleKind::Fraktur => child_ctx.face_override = Some(FontFace::Fraktur),
                StyleKind::SansSerif => child_ctx.face_override = Some(FontFace::SansSerif),
                StyleKind::Monospace => child_ctx.face_override = Some(FontFace::Monospace),
                StyleKind::Roman => child_ctx.face_override = Some(FontFace::MathRoman),
                StyleKind::Text => child_ctx.face_override = Some(FontFace::Text),
                StyleKind::Color(c) => child_ctx.color_override = Some(c.clone()),
                StyleKind::Boxed
                | StyleKind::Cancel
                | StyleKind::Phantom
                | StyleKind::ColorBox(_)
                | StyleKind::Space(_)
                | StyleKind::CustomDelim(_, _)
                | StyleKind::SizedDelim(_, _)
                | StyleKind::MiddleDelim(_)
                | StyleKind::Overset(_)
                | StyleKind::Underset(_)
                | StyleKind::EquationTag
                | StyleKind::NoTag => {}
            }
            layout_list(
                body,
                &parent_path.with_step(node_idx, SlotId::Body),
                style,
                &child_ctx,
            )
        }
    }
}

fn delim_char_to_kind(c: char) -> Option<DelimiterKind> {
    match c {
        '(' | ')' => Some(DelimiterKind::Paren),
        '[' | ']' => Some(DelimiterKind::Bracket),
        '{' | '}' => Some(DelimiterKind::Brace),
        '|' => Some(DelimiterKind::Abs),
        '‖' => Some(DelimiterKind::Norm),
        '⟨' | '⟩' => Some(DelimiterKind::Angle),
        '⌊' | '⌋' => Some(DelimiterKind::Floor),
        '⌈' | '⌉' => Some(DelimiterKind::Ceil),
        _ => None, // `.` invisible delimiter
    }
}

fn shift_items(items: &mut [DrawItem], dx: f32, dy: f32) {
    for item in items {
        match item {
            DrawItem::Glyph { x, baseline_y, .. }
            | DrawItem::OutlineGlyph { x, baseline_y, .. } => {
                *x += dx;
                *baseline_y += dy;
            }
            DrawItem::Rule { x, y, .. }
            | DrawItem::PlaceholderBox { x, y, .. }
            | DrawItem::SelectionRect { x, y, .. } => {
                *x += dx;
                *y += dy;
            }
            DrawItem::Circle { cx, cy, .. } => {
                *cx += dx;
                *cy += dy;
            }
            DrawItem::Polyline { points, .. } => {
                for (px, py) in points.iter_mut() {
                    *px += dx;
                    *py += dy;
                }
            }
            DrawItem::Caret {
                x,
                y_top,
                y_bottom,
            } => {
                *x += dx;
                *y_top += dy;
                *y_bottom += dy;
            }
        }
    }
}

/// Build an auto-sizing delimiter using OpenType `MATH` stretchy variants/assembly when available,
/// gracefully falling back to smooth vector geometry for backends without OpenType MATH outlines.
#[allow(clippy::too_many_arguments)]
fn build_stretchy_delimiter<M: FontMetrics>(
    metrics: &M,
    kind: DelimiterKind,
    is_left: bool,
    x: f32,
    y_top: f32,
    h: f32,
    size: f32,
    color: Option<String>,
) -> (f32, Vec<DrawItem>) {
    let delim_str = if is_left {
        kind.left_char()
    } else {
        kind.right_char()
    };
    if let Some(ch) = delim_str.chars().next() {
        if let Some(sg) = metrics.stretchy_vertical_glyph(ch, size, h) {
            // Vertically center the assembled/variant glyph inside [y_top, y_top + h]
            let dy_center = y_top + (h - sg.height) * 0.5;
            let items: Vec<DrawItem> = sg
                .parts
                .into_iter()
                .map(|p| DrawItem::OutlineGlyph {
                    x: x + p.dx,
                    baseline_y: dy_center + p.baseline_dy,
                    glyph_id: p.glyph_id,
                    size,
                    fallback_text: delim_str.to_string(),
                    color: color.clone(),
                })
                .collect();
            return (sg.width, items);
        }
    }

    // Fallback: smooth vector geometry
    let w = (size * 0.36).max(8.5);
    let mut items = Vec::new();
    draw_stretchy_delimiter_fallback(&mut items, kind, is_left, x, y_top, w, h, size, color);
    (w, items)
}

/// Smooth Bezier-sampled horizontal brace points (fallback when OpenType MATH horizontal assembly is unavailable).
fn smooth_horizontal_brace(x0: f32, w: f32, y_base: f32, dy: f32) -> Vec<(f32, f32)> {
    let mid_x = x0 + w * 0.5;
    let tip_y = y_base + dy;
    let mid_y = y_base + dy * 0.5;
    let r = (w * 0.10).min(dy.abs() * 0.9);
    let mut pts = Vec::with_capacity(21);
    // Left curve from (x0, y_base) to (x0 + r, mid_y)
    for i in 0..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((x0 + r * (1.0 - a.cos()), y_base + (mid_y - y_base) * a.sin()));
    }
    // Center-left curve from (mid_x - r, mid_y) to (mid_x, tip_y)
    for i in 0..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((mid_x - r * a.cos(), mid_y + (tip_y - mid_y) * (1.0 - (1.0 - a.sin()))));
    }
    // Center-right curve from (mid_x, tip_y) to (mid_x + r, mid_y)
    for i in 1..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((mid_x + r * a.sin(), tip_y + (mid_y - tip_y) * (1.0 - a.cos())));
    }
    // Right curve from (x0 + w - r, mid_y) to (x0 + w, y_base)
    for i in 0..=4 {
        let t = i as f32 / 4.0;
        let a = std::f32::consts::FRAC_PI_2 * t;
        pts.push((x0 + w - r + r * a.sin(), mid_y + (y_base - mid_y) * (1.0 - a.cos())));
    }
    pts
}

/// Draw smooth auto-sizing vector mathematical delimiters matching arbitrary height `h`.
#[allow(clippy::too_many_arguments)]
fn draw_stretchy_delimiter_fallback(
    items: &mut Vec<DrawItem>,
    kind: DelimiterKind,
    is_left: bool,
    x: f32,
    y_top: f32,
    w: f32,
    h: f32,
    size: f32,
    color: Option<String>,
) {
    let sw = (size * 0.055).max(1.3);
    let y_bot = y_top + h;
    let y_mid = y_top + h * 0.5;

    match kind {
        DelimiterKind::Paren => {
            let steps = 20usize;
            let pts: Vec<(f32, f32)> = (0..=steps)
                .map(|i| {
                    let t = i as f32 / steps as f32;
                    let py = y_top + t * h;
                    let u = 2.0 * t - 1.0;
                    let curve = (1.0 - u * u).max(0.0).sqrt();
                    let px = if is_left {
                        x + w * 0.85 - curve * (w * 0.58)
                    } else {
                        x + w * 0.15 + curve * (w * 0.58)
                    };
                    (px, py)
                })
                .collect();
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Bracket => {
            let hook = w * 0.55;
            let pts = if is_left {
                vec![
                    (x + w * 0.25 + hook, y_top),
                    (x + w * 0.25, y_top),
                    (x + w * 0.25, y_bot),
                    (x + w * 0.25 + hook, y_bot),
                ]
            } else {
                vec![
                    (x + w * 0.75 - hook, y_top),
                    (x + w * 0.75, y_top),
                    (x + w * 0.75, y_bot),
                    (x + w * 0.75 - hook, y_bot),
                ]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Brace => {
            // Smooth 20-point calligraphic brace curve
            let dir = if is_left { -1.0_f32 } else { 1.0_f32 };
            let stem_x = x + w * 0.50;
            let tip_dx = w * 0.34 * dir;
            let end_dx = -w * 0.34 * dir;
            let r = (h * 0.08).min(w * 0.85);
            let mut pts = Vec::with_capacity(20);

            for i in 0..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + end_dx * a.cos(), y_top + r * (1.0 - a.cos())));
            }
            for i in 0..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + tip_dx * (1.0 - a.cos()), y_mid - r * a.cos()));
            }
            for i in 1..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + tip_dx * a.cos(), y_mid + r * a.sin()));
            }
            for i in 0..=4 {
                let a = std::f32::consts::FRAC_PI_2 * (i as f32 / 4.0);
                pts.push((stem_x + end_dx * (1.0 - a.cos()), y_bot - r * a.cos()));
            }
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Abs => {
            let px = x + w * 0.5;
            items.push(DrawItem::Polyline {
                points: vec![(px, y_top), (px, y_bot)],
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Norm => {
            let dx = (w * 0.18).max(2.0);
            items.push(DrawItem::Polyline {
                points: vec![(x + w * 0.5 - dx, y_top), (x + w * 0.5 - dx, y_bot)],
                stroke_width: sw,
                color: color.clone(),
            });
            items.push(DrawItem::Polyline {
                points: vec![(x + w * 0.5 + dx, y_top), (x + w * 0.5 + dx, y_bot)],
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Angle => {
            let pts = if is_left {
                vec![(x + w * 0.82, y_top), (x + w * 0.18, y_mid), (x + w * 0.82, y_bot)]
            } else {
                vec![(x + w * 0.18, y_top), (x + w * 0.82, y_mid), (x + w * 0.18, y_bot)]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Floor => {
            let hook = w * 0.55;
            let pts = if is_left {
                vec![
                    (x + w * 0.25, y_top),
                    (x + w * 0.25, y_bot),
                    (x + w * 0.25 + hook, y_bot),
                ]
            } else {
                vec![
                    (x + w * 0.75, y_top),
                    (x + w * 0.75, y_bot),
                    (x + w * 0.75 - hook, y_bot),
                ]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
        DelimiterKind::Ceil => {
            let hook = w * 0.55;
            let pts = if is_left {
                vec![
                    (x + w * 0.25 + hook, y_top),
                    (x + w * 0.25, y_top),
                    (x + w * 0.25, y_bot),
                ]
            } else {
                vec![
                    (x + w * 0.75 - hook, y_top),
                    (x + w * 0.75, y_top),
                    (x + w * 0.75, y_bot),
                ]
            };
            items.push(DrawItem::Polyline {
                points: pts,
                stroke_width: sw,
                color,
            });
        }
    }
}
