use rustmath_core::{Cursor, Path};
use serde::{Deserialize, Serialize};

use crate::metrics::FontFace;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind")]
pub enum DrawItem {
    Glyph {
        x: f32,
        /// Baseline y coordinate.
        baseline_y: f32,
        text: String,
        size: f32,
        face: FontFace,
        color: Option<String>,
    },
    Rule {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
        color: Option<String>,
    },
    Polyline {
        points: Vec<(f32, f32)>,
        stroke_width: f32,
        color: Option<String>,
    },
    /// Filled circle primitive (used for crisp round `\dot`, `\ddot` accents).
    Circle {
        cx: f32,
        cy: f32,
        r: f32,
        color: Option<String>,
    },
    /// Exact OpenType `MATH` glyph by `GlyphId` (used for stretchy delimiters, radicals,
    /// large display operators, and multi-part `GlyphAssembly` pieces).
    OutlineGlyph {
        x: f32,
        /// Baseline y coordinate.
        baseline_y: f32,
        glyph_id: u16,
        size: f32,
        fallback_text: String,
        color: Option<String>,
    },
    PlaceholderBox {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    SelectionRect {
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    },
    Caret {
        x: f32,
        y_top: f32,
        y_bottom: f32,
    },
}

/// Interactive hit-test region recorded for every laid-out `MathList` slot.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SlotHitBox {
    pub path: Path,
    pub x: f32,
    pub y_top: f32,
    pub w: f32,
    pub y_bottom: f32,
    /// X coordinates corresponding to cursor offsets `0..=nodes.len()`.
    pub caret_xs: Vec<f32>,
}

/// Complete 2D layout output ready to paint in any UI backend or export to SVG.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LayoutResult {
    pub width: f32,
    pub ascent: f32,
    pub descent: f32,
    pub items: Vec<DrawItem>,
    pub hit_boxes: Vec<SlotHitBox>,
    pub caret_pos: Option<(f32, f32, f32)>,
}

impl LayoutResult {
    pub fn total_height(&self) -> f32 {
        self.ascent + self.descent
    }

    /// Map a 2D point `(x, y)` in layout coordinates (origin at top-left `(0, 0)`) to the best AST `Cursor`.
    pub fn hit_test(&self, x: f32, y: f32) -> Cursor {
        // Prefer deepest (most specific) slot whose bounding box contains `(x, y)`
        let mut best_inside: Option<&SlotHitBox> = None;
        for hb in &self.hit_boxes {
            if x >= hb.x - 4.0
                && x <= hb.x + hb.w + 4.0
                && y >= hb.y_top - 3.0
                && y <= hb.y_bottom + 3.0
            {
                let better = match best_inside {
                    None => true,
                    Some(prev) => {
                        if hb.path.steps.len() != prev.path.steps.len() {
                            hb.path.steps.len() > prev.path.steps.len()
                        } else {
                            (hb.w * (hb.y_bottom - hb.y_top))
                                < (prev.w * (prev.y_bottom - prev.y_top))
                        }
                    }
                };
                if better {
                    best_inside = Some(hb);
                }
            }
        }

        let target = if let Some(hb) = best_inside {
            hb
        } else if let Some(nearest) = self.hit_boxes.iter().min_by(|a, b| {
            let da = dist_to_box(x, y, a);
            let db = dist_to_box(x, y, b);
            da.partial_cmp(&db).unwrap_or(std::cmp::Ordering::Equal)
        }) {
            nearest
        } else {
            return Cursor::root(0);
        };

        // Pick closest caret x inside target slot
        let mut best_offset = 0usize;
        let mut best_dx = f32::MAX;
        for (i, &cx) in target.caret_xs.iter().enumerate() {
            let dx = (x - cx).abs();
            if dx < best_dx {
                best_dx = dx;
                best_offset = i;
            }
        }
        Cursor::new(target.path.clone(), best_offset)
    }

    /// True 2D visual vertical caret navigation (`↑` / `↓`):
    /// jumps from the current caret `(x, y)` to the nearest slot visually above or below
    /// while preserving the horizontal column `x` (e.g. fraction num ↔ den, matrix/align rows,
    /// stacked limits). Returns `None` if no slot exists in that direction.
    pub fn move_vertical(&self, current: &Cursor, up: bool) -> Option<Cursor> {
        let (cx, yt, yb) = self.caret_pos?;
        let cy = (yt + yb) * 0.5;

        let mut best_slot: Option<(&SlotHitBox, f32)> = None;
        for hb in &self.hit_boxes {
            if hb.path == current.path {
                continue;
            }
            // Skip enclosing ancestor containers (e.g. root list wrapping the fraction)
            if hb.path.steps.len() < current.path.steps.len()
                && current.path.steps.starts_with(&hb.path.steps)
            {
                continue;
            }
            let hy = (hb.y_top + hb.y_bottom) * 0.5;
            let dy = if up { cy - hy } else { hy - cy };
            if dy <= 4.0 {
                continue;
            }
            let dx = if cx < hb.x {
                hb.x - cx
            } else if cx > hb.x + hb.w {
                cx - (hb.x + hb.w)
            } else {
                0.0
            };
            // Strongly prefer slots directly above/below in the same horizontal column
            let score = dy + dx * 2.2;
            if best_slot.map(|(_, bs)| score < bs).unwrap_or(true) {
                best_slot = Some((hb, score));
            }
        }

        let (target, _) = best_slot?;
        let mut best_offset = 0usize;
        let mut best_dx = f32::MAX;
        for (i, &tx) in target.caret_xs.iter().enumerate() {
            let d = (cx - tx).abs();
            if d < best_dx {
                best_dx = d;
                best_offset = i;
            }
        }
        Some(Cursor::new(target.path.clone(), best_offset))
    }
}

fn dist_to_box(x: f32, y: f32, hb: &SlotHitBox) -> f32 {
    let dx = if x < hb.x {
        hb.x - x
    } else if x > hb.x + hb.w {
        x - (hb.x + hb.w)
    } else {
        0.0
    };
    let dy = if y < hb.y_top {
        hb.y_top - y
    } else if y > hb.y_bottom {
        y - hb.y_bottom
    } else {
        0.0
    };
    dx * dx + dy * dy
}
