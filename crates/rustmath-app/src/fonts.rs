use std::path::Path;
use std::sync::Arc;

use egui::{FontData, FontDefinitions, FontFamily};
use rustmath_layout::OpenTypeMathFont;

/// Load system mathematical & Unicode fonts (preferring true OpenType MATH fonts such as
/// STIX Two Math, Latin Modern Math, or Cambria Math with its exact TTC face index).
pub fn configure_math_fonts(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::default();

    let mut loaded_serif = false;
    let mut loaded_symbol = false;

    // First prefer an authentic OpenType MATH font (with exact TTC face_index, e.g. Cambria Math)
    if let Some(ot) = OpenTypeMathFont::load_system_math_font() {
        let mut fd = FontData::from_owned(ot.font_bytes().to_vec());
        fd.index = ot.face_index();
        fonts
            .font_data
            .insert("math_serif".to_string(), Arc::new(fd));
        loaded_serif = true;
    }

    let candidates: &[(&str, &[&str])] = &[
        (
            "math_serif",
            &[
                r"C:\Windows\Fonts\cambria.ttc",
                r"C:\Windows\Fonts\times.ttf",
                r"C:\Windows\Fonts\georgia.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
                "/System/Library/Fonts/Supplemental/Times New Roman.ttf",
            ],
        ),
        (
            "math_symbol",
            &[
                r"C:\Windows\Fonts\seguisym.ttf",
                r"C:\Windows\Fonts\seguiemj.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            ],
        ),
        (
            "ui_sans",
            &[
                r"C:\Windows\Fonts\segoeui.ttf",
                r"C:\Windows\Fonts\arial.ttf",
                "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            ],
        ),
    ];

    for (name, paths) in candidates {
        if *name == "math_serif" && loaded_serif {
            continue;
        }
        for p in *paths {
            if Path::new(p).exists() {
                if let Ok(bytes) = std::fs::read(p) {
                    fonts
                        .font_data
                        .insert((*name).to_string(), Arc::new(FontData::from_owned(bytes)));
                    match *name {
                        "math_serif" => loaded_serif = true,
                        "math_symbol" => loaded_symbol = true,
                        _ => {}
                    }
                    break;
                }
            }
        }
    }

    // Create a dedicated Math font family (`FontFamily::Name("math")`)
    let mut math_family = Vec::new();
    if loaded_serif {
        math_family.push("math_serif".to_string());
    }
    if loaded_symbol {
        math_family.push("math_symbol".to_string());
    }
    math_family.push("Ubuntu-Light".to_string());
    fonts
        .families
        .insert(FontFamily::Name("math".into()), math_family);

    // Also add symbol font as fallback for Proportional & Monospace so toolbar icons never show □
    if loaded_symbol {
        fonts
            .families
            .entry(FontFamily::Proportional)
            .or_default()
            .push("math_symbol".to_string());
        fonts
            .families
            .entry(FontFamily::Monospace)
            .or_default()
            .push("math_symbol".to_string());
    }
    if loaded_serif {
        fonts
            .families
            .entry(FontFamily::Proportional)
            .or_default()
            .push("math_serif".to_string());
    }

    ctx.set_fonts(fonts);
}
