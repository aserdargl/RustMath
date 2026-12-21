//! Font metrics and painter paths shared by native and Python Qt clients.
use crate::{DefaultMetrics, DrawItem, FontFace, FontMetrics, OpenTypeMathFont, StretchyGlyph};
use std::{collections::HashMap, sync::OnceLock};
use ttf_parser::OutlineBuilder;

fn font() -> Option<&'static OpenTypeMathFont> {
    static FONT: OnceLock<Option<OpenTypeMathFont>> = OnceLock::new();
    FONT.get_or_init(OpenTypeMathFont::from_embedded_or_system)
        .as_ref()
}

#[derive(Default)]
pub struct EditorMetrics {
    pub italic: HashMap<char, (f32, f32)>,
    pub dark_references: bool,
}

impl FontMetrics for EditorMetrics {
    fn measure_text(&self, text: &str, size: f32, face: FontFace) -> (f32, f32, f32) {
        DefaultMetrics.measure_text(text, size, face)
    }
    fn alias_highlight(&self) -> &str {
        if self.dark_references {
            "definition-reference"
        } else {
            "teal"
        }
    }
    fn italic_letter_ink_bounds(&self, letter: char) -> Option<(f32, f32)> {
        let &(left, right) = self.italic.get(&letter)?;
        (left.is_finite() && right.is_finite() && right > left).then_some((left, right))
    }
    fn stretchy_vertical_glyph(&self, c: char, size: f32, height: f32) -> Option<StretchyGlyph> {
        font()?.stretchy_vertical_glyph(c, size, height)
    }
}

/// Convert a positioned OpenType glyph to Qt path operations in layout coordinates.
pub fn outline(item: &DrawItem) -> Option<Vec<[f32; 7]>> {
    outline_with_font(item, font()?)
}

pub fn outline_with_font(item: &DrawItem, face: &OpenTypeMathFont) -> Option<Vec<[f32; 7]>> {
    let DrawItem::OutlineGlyph {
        x,
        baseline_y,
        glyph_id,
        size,
        ..
    } = *item
    else {
        return None;
    };
    let mut path = QtOutline {
        commands: Vec::new(),
    };
    face.outline_glyph_id(glyph_id, size, x, baseline_y, &mut path)
        .then_some(path.commands)
}

struct QtOutline {
    commands: Vec<[f32; 7]>,
}

impl QtOutline {
    fn push(&mut self, operation: f32, points: &[(f32, f32)]) {
        let mut command = [0.0; 7];
        command[0] = operation;
        for (pair, &(x, y)) in command[1..].as_chunks_mut::<2>().0.iter_mut().zip(points) {
            pair[0] = x;
            pair[1] = y;
        }
        self.commands.push(command);
    }
}

impl OutlineBuilder for QtOutline {
    fn move_to(&mut self, x: f32, y: f32) {
        self.push(0.0, &[(x, y)]);
    }
    fn line_to(&mut self, x: f32, y: f32) {
        self.push(1.0, &[(x, y)]);
    }
    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        self.push(2.0, &[(x1, y1), (x, y)]);
    }
    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        self.push(3.0, &[(x1, y1), (x2, y2), (x, y)]);
    }
    fn close(&mut self) {
        self.push(4.0, &[]);
    }
}
