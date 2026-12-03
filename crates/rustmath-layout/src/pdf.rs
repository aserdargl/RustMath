use std::fmt::Write as _;
use std::io::Write as _;

use flate2::{write::ZlibEncoder, Compression};
use ttf_parser::OutlineBuilder;

use crate::display::{DrawItem, LayoutResult};
use crate::opentype_math::OpenTypeMathFont;
use crate::raster::parse_color;

/// Export a `LayoutResult` to a standalone, infinitely scalable vector **PDF 1.4** document.
///
/// When an `OpenTypeMathFont` is available (supplied or auto-discovered from the system),
/// every mathematical glyph is emitted as exact cubic/quadratic Bezier vector outlines so the
/// PDF renders identically in Adobe Acrobat, Chrome, Word, and LaTeX `\includegraphics` with
/// zero missing-font issues. Falls back cleanly to standard PDF Type1 Helvetica when headless.
pub fn render_pdf(
    layout: &LayoutResult,
    font: Option<&OpenTypeMathFont>,
    fg_hex: &str,
    bg_hex: Option<&str>,
    padding: f32,
) -> Result<Vec<u8>, String> {
    render_pdf_with_actual_text(layout, font, fg_hex, bg_hex, padding, None)
}

/// Export a `LayoutResult` to a `FlateDecode`-compressed vector **PDF 1.4** document,
/// optionally embedding an ISO 32000 `/ActualText` marked-content span (UTF-16BE) so
/// viewers and screen readers can copy/read the exact LaTeX or Unicode equation text.
pub fn render_pdf_with_actual_text(
    layout: &LayoutResult,
    font: Option<&OpenTypeMathFont>,
    fg_hex: &str,
    bg_hex: Option<&str>,
    padding: f32,
    actual_text: Option<&str>,
) -> Result<Vec<u8>, String> {
    // Convert CSS px (96 DPI) to PDF points (72 pt/in)
    let px_to_pt = 0.75_f32;
    let w_pt = ((layout.width + padding * 2.0).max(20.0)) * px_to_pt;
    let h_pt = ((layout.total_height() + padding * 2.0).max(20.0)) * px_to_pt;

    let auto_font = if font.is_none() {
        OpenTypeMathFont::load_system_math_font()
    } else {
        None
    };
    let active_font = font.or(auto_font.as_ref());

    let default_fg = parse_color(fg_hex, tiny_skia::Color::from_rgba8(17, 24, 39, 255));

    let mut stream = String::new();

    // Optional background rectangle
    if let Some(bg) = bg_hex {
        let c = parse_color(bg, tiny_skia::Color::WHITE);
        let _ = writeln!(
            stream,
            "{:.4} {:.4} {:.4} rg 0 0 {:.2} {:.2} re f",
            c.red(),
            c.green(),
            c.blue(),
            w_pt,
            h_pt
        );
    }

    // Round line cap (1 J) and round line join (1 j)
    let _ = writeln!(stream, "1 J 1 j");

    // Optional ISO 32000 `/ActualText` marked-content span for copyable & accessible math
    let has_actual_text = actual_text.is_some_and(|t| !t.is_empty());
    if let Some(txt) = actual_text {
        if !txt.is_empty() {
            let hex = encode_pdf_utf16be_hex(txt);
            let _ = writeln!(stream, "/Span << /ActualText <{}> >> BDC", hex);
        }
    }

    let map_x = |lx: f32| (lx + padding) * px_to_pt;
    let map_y = |ly: f32| h_pt - (ly + padding) * px_to_pt;

    for item in &layout.items {
        match item {
            DrawItem::Glyph {
                x,
                baseline_y,
                text,
                size,
                face,
                color,
            } => {
                let c = color
                    .as_deref()
                    .map(|col| parse_color(col, default_fg))
                    .unwrap_or(default_fg);
                let _ = writeln!(stream, "{:.4} {:.4} {:.4} rg", c.red(), c.green(), c.blue());

                if let Some(f) = active_font {
                    let mut pb = PdfOutlineBuilder {
                        out: &mut stream,
                        h_pt,
                        padding,
                        px_to_pt,
                        cur_x: 0.0,
                        cur_y: 0.0,
                        has_path: false,
                    };
                    if f.outline_text(text, *size, *face, *x, *baseline_y, &mut pb) && pb.has_path {
                        let _ = writeln!(stream, "f");
                    }
                } else {
                    // Built-in PDF Helvetica fallback (ASCII safe)
                    let escaped = escape_pdf_string(text);
                    let _ = writeln!(
                        stream,
                        "BT /F1 {:.2} Tf {:.2} {:.2} Td ({}) Tj ET",
                        size * px_to_pt,
                        map_x(*x),
                        map_y(*baseline_y),
                        escaped
                    );
                }
            }
            DrawItem::OutlineGlyph {
                x,
                baseline_y,
                glyph_id,
                size,
                fallback_text,
                color,
            } => {
                let c = color
                    .as_deref()
                    .map(|col| parse_color(col, default_fg))
                    .unwrap_or(default_fg);
                let _ = writeln!(stream, "{:.4} {:.4} {:.4} rg", c.red(), c.green(), c.blue());

                if let Some(f) = active_font {
                    let mut pb = PdfOutlineBuilder {
                        out: &mut stream,
                        h_pt,
                        padding,
                        px_to_pt,
                        cur_x: 0.0,
                        cur_y: 0.0,
                        has_path: false,
                    };
                    if (f.outline_glyph_id(*glyph_id, *size, *x, *baseline_y, &mut pb)
                        || f.outline_text(
                            fallback_text,
                            *size,
                            crate::metrics::FontFace::MathRoman,
                            *x,
                            *baseline_y,
                            &mut pb,
                        ))
                        && pb.has_path
                    {
                        let _ = writeln!(stream, "f");
                    }
                }
            }
            DrawItem::Circle { cx, cy, r, color } => {
                let c = color
                    .as_deref()
                    .map(|col| parse_color(col, default_fg))
                    .unwrap_or(default_fg);
                let px = map_x(*cx);
                let py = map_y(*cy);
                let rad = (*r * px_to_pt).max(0.5);
                // 4-segment cubic Bezier circle approximation (kappa = 0.55228475)
                let k = rad * 0.55228475;
                let _ = writeln!(stream, "{:.4} {:.4} {:.4} rg", c.red(), c.green(), c.blue());
                let _ = writeln!(stream, "{:.2} {:.2} m", px + rad, py);
                let _ = writeln!(
                    stream,
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c",
                    px + rad, py + k, px + k, py + rad, px, py + rad
                );
                let _ = writeln!(
                    stream,
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c",
                    px - k, py + rad, px - rad, py + k, px - rad, py
                );
                let _ = writeln!(
                    stream,
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c",
                    px - rad, py - k, px - k, py - rad, px, py - rad
                );
                let _ = writeln!(
                    stream,
                    "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c f",
                    px + k, py - rad, px + rad, py - k, px + rad, py
                );
            }
            DrawItem::Rule { x, y, w, h, color } => {
                let c = color
                    .as_deref()
                    .map(|col| parse_color(col, default_fg))
                    .unwrap_or(default_fg);
                let rx = map_x(*x);
                let ry = map_y(*y + *h);
                let rw = (*w * px_to_pt).max(0.4);
                let rh = (*h * px_to_pt).max(0.4);
                let _ = writeln!(
                    stream,
                    "{:.4} {:.4} {:.4} rg {:.2} {:.2} {:.2} {:.2} re f",
                    c.red(),
                    c.green(),
                    c.blue(),
                    rx,
                    ry,
                    rw,
                    rh
                );
            }
            DrawItem::Polyline {
                points,
                stroke_width,
                color,
            } => {
                if points.len() < 2 {
                    continue;
                }
                let c = color
                    .as_deref()
                    .map(|col| parse_color(col, default_fg))
                    .unwrap_or(default_fg);
                let _ = writeln!(
                    stream,
                    "{:.4} {:.4} {:.4} RG {:.2} w",
                    c.red(),
                    c.green(),
                    c.blue(),
                    (*stroke_width * px_to_pt).max(0.6)
                );
                let _ = writeln!(stream, "{:.2} {:.2} m", map_x(points[0].0), map_y(points[0].1));
                for &(px, py) in &points[1..] {
                    let _ = writeln!(stream, "{:.2} {:.2} l", map_x(px), map_y(py));
                }
                let _ = writeln!(stream, "S");
            }
            DrawItem::PlaceholderBox { x, y, w, h } => {
                let rx = map_x(*x);
                let ry = map_y(*y + *h);
                let _ = writeln!(
                    stream,
                    "0.53 0.53 0.53 RG 0.8 w [2 2] 0 d {:.2} {:.2} {:.2} {:.2} re S [] 0 d",
                    rx,
                    ry,
                    *w * px_to_pt,
                    *h * px_to_pt
                );
            }
            DrawItem::SelectionRect { .. } | DrawItem::Caret { .. } => {}
        }
    }

    if has_actual_text {
        let _ = writeln!(stream, "EMC");
    }

    let mut encoder = ZlibEncoder::new(Vec::new(), Compression::best());
    encoder
        .write_all(stream.as_bytes())
        .map_err(|e| format!("PDF FlateDecode sıkıştırma hatası: {}", e))?;
    let compressed = encoder
        .finish()
        .map_err(|e| format!("PDF FlateDecode tamamlama hatası: {}", e))?;

    Ok(assemble_pdf_document(w_pt, h_pt, &compressed, true))
}

/// Encode a UTF-8 string as a PDF UTF-16BE hex string prefixed with BOM (`FEFF`).
fn encode_pdf_utf16be_hex(s: &str) -> String {
    let mut out = String::with_capacity(4 + s.len() * 4);
    out.push_str("FEFF");
    for unit in s.encode_utf16() {
        let _ = write!(out, "{:04X}", unit);
    }
    out
}

struct PdfOutlineBuilder<'a> {
    out: &'a mut String,
    h_pt: f32,
    padding: f32,
    px_to_pt: f32,
    cur_x: f32,
    cur_y: f32,
    has_path: bool,
}

impl<'a> PdfOutlineBuilder<'a> {
    fn tx(&self, x: f32) -> f32 {
        (x + self.padding) * self.px_to_pt
    }

    fn ty(&self, y: f32) -> f32 {
        self.h_pt - (y + self.padding) * self.px_to_pt
    }
}

impl<'a> OutlineBuilder for PdfOutlineBuilder<'a> {
    fn move_to(&mut self, x: f32, y: f32) {
        let (px, py) = (self.tx(x), self.ty(y));
        let _ = writeln!(self.out, "{:.2} {:.2} m", px, py);
        self.cur_x = px;
        self.cur_y = py;
        self.has_path = true;
    }

    fn line_to(&mut self, x: f32, y: f32) {
        let (px, py) = (self.tx(x), self.ty(y));
        let _ = writeln!(self.out, "{:.2} {:.2} l", px, py);
        self.cur_x = px;
        self.cur_y = py;
    }

    fn quad_to(&mut self, x1: f32, y1: f32, x: f32, y: f32) {
        // Degree elevation: quadratic Bezier (P0, Q, P2) -> cubic Bezier (P0, C1, C2, P2)
        let (qx, qy) = (self.tx(x1), self.ty(y1));
        let (px, py) = (self.tx(x), self.ty(y));
        let c1x = self.cur_x + (2.0 / 3.0) * (qx - self.cur_x);
        let c1y = self.cur_y + (2.0 / 3.0) * (qy - self.cur_y);
        let c2x = px + (2.0 / 3.0) * (qx - px);
        let c2y = py + (2.0 / 3.0) * (qy - py);
        let _ = writeln!(
            self.out,
            "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c",
            c1x, c1y, c2x, c2y, px, py
        );
        self.cur_x = px;
        self.cur_y = py;
    }

    fn curve_to(&mut self, x1: f32, y1: f32, x2: f32, y2: f32, x: f32, y: f32) {
        let (c1x, c1y) = (self.tx(x1), self.ty(y1));
        let (c2x, c2y) = (self.tx(x2), self.ty(y2));
        let (px, py) = (self.tx(x), self.ty(y));
        let _ = writeln!(
            self.out,
            "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c",
            c1x, c1y, c2x, c2y, px, py
        );
        self.cur_x = px;
        self.cur_y = py;
    }

    fn close(&mut self) {
        let _ = writeln!(self.out, "h");
    }
}

fn escape_pdf_string(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        match c {
            '(' => out.push_str("\\("),
            ')' => out.push_str("\\)"),
            '\\' => out.push_str("\\\\"),
            c if c.is_ascii() && !c.is_ascii_control() => out.push(c),
            _ => out.push('?'),
        }
    }
    out
}

fn assemble_pdf_document(
    w_pt: f32,
    h_pt: f32,
    content_stream: &[u8],
    flate_compressed: bool,
) -> Vec<u8> {
    let mut pdf = Vec::with_capacity(content_stream.len() + 1024);
    pdf.extend_from_slice(b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");

    let mut offsets: Vec<usize> = vec![0]; // obj 0 is free

    // Object 1: Catalog
    offsets.push(pdf.len());
    pdf.extend_from_slice(b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n");

    // Object 2: Pages
    offsets.push(pdf.len());
    pdf.extend_from_slice(b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n");

    // Object 3: Page
    offsets.push(pdf.len());
    let page_obj = format!(
        "3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {:.2} {:.2}] \
         /Resources << /Font << /F1 5 0 R >> >> /Contents 4 0 R >>\nendobj\n",
        w_pt, h_pt
    );
    pdf.extend_from_slice(page_obj.as_bytes());

    // Object 4: Content Stream (FlateDecode compressed)
    offsets.push(pdf.len());
    let stream_header = if flate_compressed {
        format!(
            "4 0 obj\n<< /Filter /FlateDecode /Length {} >>\nstream\n",
            content_stream.len()
        )
    } else {
        format!("4 0 obj\n<< /Length {} >>\nstream\n", content_stream.len())
    };
    pdf.extend_from_slice(stream_header.as_bytes());
    pdf.extend_from_slice(content_stream);
    pdf.extend_from_slice(b"\nendstream\nendobj\n");

    // Object 5: Standard Helvetica fallback font
    offsets.push(pdf.len());
    pdf.extend_from_slice(
        b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n",
    );

    // Cross-reference table
    let xref_offset = pdf.len();
    let xref_header = format!("xref\n0 {}\n", offsets.len());
    pdf.extend_from_slice(xref_header.as_bytes());
    pdf.extend_from_slice(b"0000000000 65535 f \n");
    for &off in &offsets[1..] {
        let line = format!("{:010} 00000 n \n", off);
        pdf.extend_from_slice(line.as_bytes());
    }

    let trailer = format!(
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{}\n%%EOF\n",
        offsets.len(),
        xref_offset
    );
    pdf.extend_from_slice(trailer.as_bytes());
    pdf
}
