//! # rustmath-layout
//!
//! TeX-inspired 2D mathematical typesetting engine, pixel-accurate cursor hit-testing,
//! OpenType `MATH` font loader, and vector/raster exporters (SVG, PNG, PDF, Markdown+Math HTML).
//!
//! ```
//! use rustmath_core::{parse_latex, Cursor, Selection};
//! use rustmath_layout::{layout_math, render_svg, DefaultMetrics};
//!
//! let ast = parse_latex(r"\frac{x^2 + 1}{\sqrt{x}}");
//! let sel = Selection::collapsed(Cursor::root(0));
//! let layout = layout_math(&ast, &DefaultMetrics, 32.0, Some(&sel), true);
//! let svg = render_svg(&layout, "#111", Some("#fff"), 12.0);
//! assert!(svg.starts_with("<svg "));
//! ```

pub mod cache;
pub mod display;
pub mod doc;
pub mod layout;
pub mod metrics;
pub mod opentype_math;
pub mod pdf;
pub mod qt;
pub mod raster;
pub mod svg;

pub use cache::{BatchSvgRequest, CachedFormulaSvg, SvgCacheStats, SvgRenderCache};
pub use display::{DrawItem, LayoutResult, SlotHitBox};
pub use doc::{render_markdown_math_html, DocRenderOptions};
pub use layout::{layout_math, layout_math_styled, layout_math_with_aliases, layout_math_wrapped};
pub use metrics::{
    resolve_atom_classes, script_size, script_size_with_constants, tex_inter_atom_space, AtomClass,
    DefaultMetrics, FontFace, FontMetrics, MathConstants, MathStyle, StretchyGlyph, StretchyPart,
};
pub use opentype_math::OpenTypeMathFont;
pub use pdf::{render_pdf, render_pdf_with_actual_text};
pub use raster::{render_png, render_rgba};
pub use svg::{
    render_inline_svg, render_svg, render_svg_detailed, render_svg_with_font, RenderedSvg,
    SvgRenderOptions,
};

#[cfg(test)]
mod tests {
    use super::*;
    use rustmath_core::{parse_latex, Cursor, Selection};

    #[test]
    fn repeated_division_preserves_fraction_glyph_sizes() {
        let glyph_size = |latex: &str, glyph: &str| {
            layout_math(&parse_latex(latex), &DefaultMetrics, 32.0, None, false)
                .items
                .into_iter()
                .find_map(|item| match item {
                    DrawItem::Glyph { text, size, .. } if text == glyph => Some(size),
                    _ => None,
                })
                .unwrap()
        };
        let single = r"\frac{x^2}{4}";
        for nested in [
            r"\frac{\frac{x^2}{4}}{5}",
            r"\frac{5}{\frac{6}{\frac{x^2}{4}}}",
        ] {
            for glyph in ["x", "2", "4"] {
                assert_eq!(glyph_size(nested, glyph), glyph_size(single, glyph));
            }
        }
        assert!(glyph_size(single, "2") < glyph_size(single, "x"));
        assert!(glyph_size(r"\tfrac{x}{4}", "x") < glyph_size(single, "x"));
    }

    #[test]
    fn layout_and_svg_and_hit_test() {
        let ast = parse_latex(r"\frac{x^{2} + 1}{\sqrt{x}}");
        let sel = Selection::collapsed(Cursor::root(0));
        let layout = layout_math(&ast, &DefaultMetrics, 32.0, Some(&sel), true);
        assert!(layout.width > 30.0);
        assert!(layout.total_height() > 40.0);
        assert!(layout.caret_pos.is_some());

        // Hit-testing top-middle should land inside numerator or root cleanly
        let hit = layout.hit_test(layout.width * 0.5, layout.ascent * 0.3);
        assert!(!hit.path.steps.is_empty());

        let svg = render_svg(&layout, "#111", Some("#fff"), 12.0);
        assert!(svg.starts_with("<svg "));
        assert!(svg.contains("</svg>"));
    }

    #[test]
    fn opentype_math_multiline_png_and_pdf_export() {
        let ast = parse_latex(
            r"\begin{align} E &= mc^{2} \\ \int_{0}^{\pi} \sin(x)\, dx &= 2 \end{align}",
        );
        let ot = OpenTypeMathFont::load_system_math_font();
        let layout = if let Some(ref f) = ot {
            let mc = f.math_constants();
            assert!(mc.axis_height > 0.1 && mc.axis_height < 0.6);
            layout_math(&ast, f, 36.0, None, false)
        } else {
            layout_math(&ast, &DefaultMetrics, 36.0, None, false)
        };

        // Equation numbers (1) and (2) must be present in laid-out glyph items
        let glyphs: Vec<&str> = layout
            .items
            .iter()
            .filter_map(|it| match it {
                DrawItem::Glyph { text, .. } => Some(text.as_str()),
                _ => None,
            })
            .collect();
        assert!(glyphs.contains(&"(1)"));
        assert!(glyphs.contains(&"(2)"));

        // High-DPI transparent PNG
        let png_bytes = render_png(&layout, ot.as_ref(), "#111827", None, 16.0, 300.0).unwrap();
        assert!(png_bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0D, 0x0A, 0x1A, 0x0A]));
        assert!(png_bytes.len() > 200);

        // Vector PDF 1.4
        let pdf_bytes =
            render_pdf(&layout, ot.as_ref(), "#111827", Some("#ffffff"), 16.0).unwrap();
        assert!(pdf_bytes.starts_with(b"%PDF-1.4"));
        assert!(pdf_bytes.ends_with(b"%%EOF\n"));
    }

    #[test]
    fn inline_svg_baseline_and_batch_cache() {
        let mut cache = SvgRenderCache::new(64);
        let reqs = vec![
            BatchSvgRequest {
                id: Some("B4".into()),
                text: "Force_max / Area_0".into(),
                font_size: 18.0,
                fg: "currentColor".into(),
                padding: 2.0,
                inline: true,
                aliases: vec!["Force_max".into(), "Area_0".into()],
                font_family: None,
            },
            BatchSvgRequest {
                id: Some("C4".into()),
                text: r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}".into(),
                font_size: 18.0,
                fg: "currentColor".into(),
                padding: 2.0,
                inline: true,
                aliases: vec![],
                font_family: None,
            },
            BatchSvgRequest {
                id: Some("D4".into()),
                text: "x // 2".into(),
                font_size: 18.0,
                fg: "currentColor".into(),
                padding: 2.0,
                inline: true,
                aliases: vec![],
                font_family: None,
            },
        ];

        let first = cache.render_batch(&reqs);
        assert_eq!(first.len(), 3);
        assert_eq!(first[0].id.as_deref(), Some("B4"));
        assert!(first[0].valid);
        assert_eq!(first[0].datenburg, "Force_max / Area_0");
        assert!(first[0].svg.contains("class=\"rustmath-svg\""));
        assert!(first[0].svg.contains("vertical-align:"));
        assert!(first[0].svg.contains("fill=\"currentColor\""));
        assert!(!first[0].cache_hit);
        assert!(first[0].baseline_shift < 0.0);

        assert!(first[1].valid);
        assert!(
            first[1].height > 30.0
                && (first[1].svg.contains("<path") || first[1].svg.contains("<polyline")),
            "Expected tall curly brace piecewise SVG (OpenType path or vector polyline), got h={}",
            first[1].height
        );
        // Piecewise `cases` block must always be strictly taller than a single-line fraction
        assert!(
            first[1].height > first[0].height,
            "Expected piecewise height ({}) > fraction height ({})",
            first[1].height,
            first[0].height
        );

        // Strict malformed operator check must flag `x // 2` as invalid
        assert!(!first[2].valid);
        assert!(first[2].error.is_some());

        // Second pass must hit the Rust cache with 100% hits
        let second = cache.render_batch(&reqs);
        assert!(second.iter().all(|r| r.cache_hit));
        let st = cache.stats();
        assert_eq!(st.hits, 3);
        assert_eq!(st.misses, 3);
        assert_eq!(st.entries, 3);
    }

    #[test]
    fn tex_unary_binary_spacing_and_style_transitions() {
        // Unary minus `-x` should be tighter than binary `a - x`
        let unary = parse_latex("-x");
        let binary = parse_latex("a - x");
        let unary_classes = resolve_atom_classes(&unary.nodes);
        let binary_classes = resolve_atom_classes(&binary.nodes);
        assert_eq!(unary_classes[0], AtomClass::Ord);
        assert_eq!(binary_classes[1], AtomClass::Bin);

        // `a = -b` must resolve `-` after `=` (Rel) as unary Ord
        let after_rel = parse_latex("a = -b");
        let after_rel_classes = resolve_atom_classes(&after_rel.nodes);
        assert_eq!(after_rel_classes[1], AtomClass::Rel);
        assert_eq!(after_rel_classes[2], AtomClass::Ord);

        // In script style, medium/thick spaces collapse to 0 (TeXbook p. 170)
        assert_eq!(
            tex_inter_atom_space(AtomClass::Ord, AtomClass::Bin, MathStyle::Script, 24.0),
            0.0
        );
        assert!(
            tex_inter_atom_space(AtomClass::Ord, AtomClass::Bin, MathStyle::Display, 24.0) > 4.0
        );

        // Display vs Text style for `\sum_{i=1}^{n} i`: Display stacks limits vertically (taller)
        let sum_ast = parse_latex(r"\sum_{i=1}^{n} i");
        let disp = layout_math_styled(
            &sum_ast,
            &DefaultMetrics,
            28.0,
            MathStyle::Display,
            None,
            false,
            &[],
        );
        let inline = layout_math_styled(
            &sum_ast,
            &DefaultMetrics,
            28.0,
            MathStyle::Text,
            None,
            false,
            &[],
        );
        assert!(
            disp.total_height() > inline.total_height(),
            "Display sum ({}) should be taller than inline text-style sum ({})",
            disp.total_height(),
            inline.total_height()
        );
    }

    #[test]
    fn sup_sub_collision_prevention_and_cramped_style() {
        // Tall fraction in subscript + superscript on same base must not vertically overlap
        let ast = parse_latex(r"x_{\frac{a}{b}}^{2}");
        let layout = layout_math(&ast, &DefaultMetrics, 32.0, None, false);
        // Find y of `2` (superscript) and `a` (top of subscript fraction)
        let y_sup = layout.items.iter().find_map(|it| match it {
            DrawItem::Glyph { text, baseline_y, .. } if text == "2" => Some(*baseline_y),
            _ => None,
        });
        let y_sub_num = layout.items.iter().find_map(|it| match it {
            DrawItem::Glyph { text, baseline_y, .. } if text == "a" => Some(*baseline_y),
            _ => None,
        });
        assert!(
            y_sup.unwrap() < y_sub_num.unwrap(),
            "Superscript (y={:?}) must stay strictly above subscript fraction numerator (y={:?})",
            y_sup,
            y_sub_num
        );

        // Cramped style lowers superscripts compared to non-cramped style
        let sq = parse_latex("x^2");
        let normal = layout_math_styled(&sq, &DefaultMetrics, 32.0, MathStyle::Display, None, false, &[]);
        let cramped = layout_math_styled(&sq, &DefaultMetrics, 32.0, MathStyle::DisplayCramped, None, false, &[]);
        let norm_sup_rise = normal.ascent
            - normal
                .items
                .iter()
                .find_map(|it| match it {
                    DrawItem::Glyph { text, baseline_y, .. } if text == "2" => Some(*baseline_y),
                    _ => None,
                })
                .unwrap();
        let cramp_sup_rise = cramped.ascent
            - cramped
                .items
                .iter()
                .find_map(|it| match it {
                    DrawItem::Glyph { text, baseline_y, .. } if text == "2" => Some(*baseline_y),
                    _ => None,
                })
                .unwrap();
        assert!(
            cramp_sup_rise <= norm_sup_rise,
            "Cramped superscript rise ({}) should be <= normal rise ({})",
            cramp_sup_rise,
            norm_sup_rise
        );
    }

    #[test]
    fn round_dot_accents_and_vector_path_svg_mode() {
        let ast = parse_latex(r"\dot{x} + \ddot{y} + \left(\frac{a}{b}\right) + \sqrt[3]{x^2 + 1}");
        let ot = OpenTypeMathFont::load_system_math_font();
        let layout = if let Some(ref f) = ot {
            layout_math(&ast, f, 30.0, None, false)
        } else {
            layout_math(&ast, &DefaultMetrics, 30.0, None, false)
        };

        // `\dot` and `\ddot` must emit 3 crisp Circle items total
        let circles = layout
            .items
            .iter()
            .filter(|it| matches!(it, DrawItem::Circle { .. }))
            .count();
        assert_eq!(circles, 3, "Expected 1 dot + 2 ddot Circle primitives");

        let svg_opts = SvgRenderOptions::vector_paths();
        let rendered = render_svg_with_font(&layout, ot.as_ref(), &svg_opts);
        assert!(rendered.svg.contains("<circle "));
        if ot.is_some() {
            assert!(
                rendered.svg.contains("<defs>") && rendered.svg.contains("<use href=\"#g"),
                "Vector-path SVG mode with OpenType font should emit deduplicated <defs>/<use> glyph outlines"
            );
            assert!(
                !rendered.svg.contains("<text "),
                "Vector-path SVG mode should not depend on <text> elements when OpenType font is loaded"
            );
        }
    }

    #[test]
    fn advanced_constructs_line_breaking_and_flate_pdf() {
        // 1. `\boxed`, `\cancel`, `\phantom`, `\mathfrak`, `\xrightarrow`, `\substack`
        let boxed_ast = parse_latex(r"\boxed{E = mc^2}");
        let boxed = layout_math(&boxed_ast, &DefaultMetrics, 28.0, None, false);
        let rules = boxed
            .items
            .iter()
            .filter(|it| matches!(it, DrawItem::Rule { .. }))
            .count();
        assert_eq!(rules, 4, "\\boxed must draw 4 border rules");

        let cancel_ast = parse_latex(r"\cancel{x + 1}");
        let cancel = layout_math(&cancel_ast, &DefaultMetrics, 28.0, None, false);
        assert!(cancel
            .items
            .iter()
            .any(|it| matches!(it, DrawItem::Polyline { points, .. } if points.len() == 2)));

        let phantom_ast = parse_latex(r"\phantom{x^2 + 1}");
        let phantom = layout_math(&phantom_ast, &DefaultMetrics, 28.0, None, false);
        assert!(phantom.width > 30.0);
        assert!(
            phantom.items.is_empty(),
            "\\phantom must reserve geometry while emitting zero visible draw items"
        );

        let arrow_ast = parse_latex(r"A \xrightarrow[T \to \infty]{k_1} B");
        let arrow = layout_math(&arrow_ast, &DefaultMetrics, 28.0, None, false);
        assert!(arrow.width > 60.0);

        let substack_ast = parse_latex(r"\sum_{\substack{i=1 \\ i \neq j}}^{n} a_{ij}");
        let substack = layout_math(&substack_ast, &DefaultMetrics, 28.0, None, false);
        assert!(substack.total_height() > 55.0);

        // 2. Automatic TeX penalty-based equation line breaking
        let long_ast = parse_latex("a + b + c + d + e = f + g + h + i + j");
        let unwrapped = layout_math(&long_ast, &DefaultMetrics, 28.0, None, false);
        let wrapped = layout_math_wrapped(
            &long_ast,
            &DefaultMetrics,
            28.0,
            MathStyle::Display,
            unwrapped.width * 0.55,
            None,
            false,
            &[],
        );
        assert!(
            wrapped.width < unwrapped.width,
            "Wrapped width ({}) should be narrower than unwrapped ({})",
            wrapped.width,
            unwrapped.width
        );
        assert!(
            wrapped.total_height() > unwrapped.total_height() * 1.5,
            "Wrapped height ({}) should span multiple lines vs unwrapped ({})",
            wrapped.total_height(),
            unwrapped.total_height()
        );

        // 3. FlateDecode compressed PDF with ISO 32000 `/ActualText`
        let ot = OpenTypeMathFont::load_system_math_font();
        let pdf_bytes = render_pdf_with_actual_text(
            &boxed,
            ot.as_ref(),
            "#111827",
            Some("#ffffff"),
            12.0,
            Some("E = mc²"),
        )
        .unwrap();
        assert!(pdf_bytes.starts_with(b"%PDF-1.4"));
        assert!(pdf_bytes.ends_with(b"%%EOF\n"));
        assert!(
            pdf_bytes
                .windows(b"/Filter /FlateDecode".len())
                .any(|w| w == b"/Filter /FlateDecode"),
            "PDF content stream must use FlateDecode compression"
        );
    }

    #[test]
    fn asymmetric_delims_overset_array_ce_si_speech_diagnostics_and_rgba() {
        use rustmath_core::{diagnose_latex, to_speech_en, to_speech_tr, DiagnosticSeverity};

        // Asymmetric eval bar `\left. ... \right|` + `\middle|` + `\Big`
        let eval_ast = parse_latex(r"\left. \frac{df}{dx} \right|_{x=0}");
        let eval_layout = layout_math(&eval_ast, &DefaultMetrics, 28.0, None, false);
        assert!(eval_layout.total_height() > 40.0);

        let cond_ast = parse_latex(r"P\left(A \;\middle|\; B\right) + \Big( x \Big)");
        let cond_layout = layout_math(&cond_ast, &DefaultMetrics, 28.0, None, false);
        assert!(cond_layout.width > 80.0);

        // `\overset` and `\underset`
        let stack_ast = parse_latex(r"f(x) \overset{\text{def}}{=} \underset{n \to \infty}{\lim} a_n");
        let stack_layout = layout_math(&stack_ast, &DefaultMetrics, 28.0, None, false);
        assert!(stack_layout.total_height() > 40.0);

        // Augmented matrix `\begin{array}{cc|c}` must emit vertical divider rule
        let aug_ast = parse_latex(r"\begin{array}{cc|c} 1 & 2 & 5 \\ 3 & 4 & 11 \end{array}");
        let aug_layout = layout_math(&aug_ast, &DefaultMetrics, 28.0, None, false);
        assert!(aug_layout
            .items
            .iter()
            .any(|it| matches!(it, DrawItem::Rule { h, .. } if *h > 30.0)));

        // Chemistry `\ce` and SI units `\SI`
        let chem_ast = parse_latex(r"\ce{H2O + CO2 <=> H2CO3}");
        let chem_layout = layout_math(&chem_ast, &DefaultMetrics, 26.0, None, false);
        assert!(chem_layout.width > 80.0);

        let si_ast = parse_latex(r"\SI{9.81}{\m/\s^2}");
        let si_layout = layout_math(&si_ast, &DefaultMetrics, 26.0, None, false);
        assert!(si_layout.width > 40.0);

        // Accessible Turkish & English speech synthesis
        let q_ast = parse_latex(r"\frac{x^2 + 1}{\sqrt{x}}");
        let tr = to_speech_tr(&q_ast);
        let en = to_speech_en(&q_ast);
        assert!(tr.contains("kare") && tr.contains("bölü") && tr.contains("karekök"));
        assert!(en.contains("squared") && en.contains("over") && en.contains("square root"));

        // Span-accurate LaTeX diagnostics with Levenshtein suggestions
        let diags = diagnose_latex(r"\frac{x^2 + \frca{1}{2}");
        assert!(diags.iter().any(|d| d.severity == DiagnosticSeverity::Error));
        assert!(diags
            .iter()
            .any(|d| d.suggestion.as_deref() == Some("\\frac")));

        // Direct RGBA8 rasterization for HiDPI egui canvas
        let ot = OpenTypeMathFont::from_embedded_or_system();
        let (w, h, rgba) =
            render_rgba(&eval_layout, ot.as_ref(), "#111827", None, 4.0, 2.0).unwrap();
        assert!(w > 20 && h > 20);
        assert_eq!(rgba.len(), (w * h * 4) as usize);
    }

    #[test]
    fn macros_colorbox_prescript_and_bidirectional_lean4() {
        use rustmath_core::{
            generate_code, generate_lean4_theorem, parse_lean4, to_lean4, TargetLang,
        };

        // 1. LaTeX macro expansion (`\newcommand`, `\def`, `\DeclareMathOperator`) + `\colorbox` + `\prescript`
        let macro_src = r"\newcommand{\R}{\mathbb{R}} \newcommand{\pdv}[2]{\frac{\partial #1}{\partial #2}} \DeclareMathOperator{\argmin}{argmin} \pdv{f}{x} + \argmin_{x \in \R} \colorbox{yellow}{x^2} + \prescript{14}{6}{\mathrm{C}}";
        let ast = parse_latex(macro_src);
        let layout = layout_math(&ast, &DefaultMetrics, 26.0, None, false);
        assert!(layout.width > 120.0);
        assert!(layout
            .items
            .iter()
            .any(|it| matches!(it, DrawItem::Rule { color: Some(c), .. } if c == "yellow")));

        // 2. LaTeX -> Lean 4 / Mathlib expression & theorem generation
        let poly_ast = parse_latex("x^2 + 2x + 1 = (x + 1)^2");
        let lean_expr = to_lean4(&poly_ast);
        assert!(lean_expr.contains("x ^ 2"));
        assert!(lean_expr.contains("2 * x"));
        assert_eq!(generate_code(&poly_ast, TargetLang::Lean4), lean_expr);

        let thm = generate_lean4_theorem(&poly_ast, "binomial_sq");
        assert!(thm.contains("import Mathlib"));
        assert!(thm.contains("theorem binomial_sq (x : ℝ)"));
        assert!(thm.contains("by\n  ring"));

        let sum_ast = parse_latex(r"\sum_{i=1}^{n} i^2");
        let sum_lean = to_lean4(&sum_ast);
        assert!(sum_lean.contains("Finset.Icc (1) (n)"));

        let int_ast = parse_latex(r"\int_{0}^{\pi} \sin(x) \, dx");
        let int_lean = to_lean4(&int_ast);
        assert!(int_lean.contains("∫ x in (0)..(Real.pi), Real.sin (x)"));

        // 3. Lean 4 -> RustMath 2D AST -> Layout
        let from_lean = parse_lean4("∫ x in (0)..(Real.pi), Real.sin (x) + Real.sqrt (x ^ 2 + 1)");
        let lean_layout = layout_math(&from_lean, &DefaultMetrics, 28.0, None, false);
        assert!(lean_layout.width > 80.0);
        assert!(lean_layout.total_height() > 30.0);
    }

    #[test]
    fn markdown_math_doc_compiler_and_lean4_calc_proof() {
        use rustmath_core::{simplify_steps, steps_to_lean4_calc};

        // 1. Markdown + Inline/Display Math + `\label`/`\eqref` -> Zero-JS HTML5 report
        let md = r#"# Hareket Denklemleri

Sabit ivmeli hareket için hız $v(t) = v_0 + at$ olup, konum \eqref{eq:pos} ile verilir:

$$
x(t) = x_0 + v_0 t + \frac{1}{2} a t^2 \label{eq:pos}
$$

Burada $a = \SI{9.81}{\m/\s^2}$ yerçekimi ivmesidir.
"#;
        let html = render_markdown_math_html(md, &DocRenderOptions::default());
        assert!(html.contains("<h1>Hareket Denklemleri</h1>"));
        assert!(html.contains("id=\"eq-1\""));
        assert!(html.contains("<span class=\"eq-num\">(1)</span>"));
        assert!(html.contains("href=\"#eq-1\">(1)</a>"));
        assert!(html.contains("<svg "));

        // 2. CAS simplify steps -> Lean 4 `calc` proof chain
        let ast = parse_latex("x + x + 0");
        let expr = rustmath_core::mathlist_to_expr(&ast).unwrap();
        let sol = simplify_steps(&expr);
        let calc = steps_to_lean4_calc(&sol.steps, "add_self_zero");
        assert!(calc.contains("theorem add_self_zero"));
        assert!(calc.contains("calc"));
        // The live Lean check moved to rustmath-lean (tests/verify.rs).
    }

    #[test]
    fn exact_rational_rk45_ode_fsolve_curve_fit_and_2d_vertical_nav() {
        use std::collections::HashMap;
        use rustmath_core::{
            eval_exact_rational, fit_nonlinear_least_squares, mathlist_to_expr,
            solve_nonlinear_system, solve_ode_rk45, solve_ode_scalar_formula, Path, Rational,
            SlotId,
        };

        // 1. Exact rational arithmetic: 1/3 + 1/6 == 1/2 with zero rounding drift
        let r_ast = parse_latex(r"\frac{1}{3} + \frac{1}{6}");
        let r_expr = mathlist_to_expr(&r_ast).unwrap();
        let exact = eval_exact_rational(&r_expr, &HashMap::new()).unwrap();
        assert_eq!(exact, Rational::new(1, 2).unwrap());
        assert_eq!(exact.to_latex(), r"\frac{1}{2}");

        // 2. Adaptive Dormand-Prince RK45 ODE solver: y' = y, y(0) = 1 => y(1) = e
        let ode = solve_ode_scalar_formula("y", "t", "y", 0.0, 1.0, 1.0).unwrap();
        let y_end = ode.ys.last().unwrap()[0];
        assert!(
            (y_end - std::f64::consts::E).abs() < 1e-6,
            "Expected y(1) ≈ e, got {}",
            y_end
        );

        // 2nd-order harmonic oscillator y'' = -y => [y, v]' = [v, -y], y(0)=1, v(0)=0 => y(pi) = -1
        let osc = solve_ode_rk45(
            |_t, y| vec![y[1], -y[0]],
            0.0,
            std::f64::consts::PI,
            &[1.0, 0.0],
            1e-8,
            1e-10,
            5000,
        )
        .unwrap();
        let y_pi = osc.ys.last().unwrap()[0];
        assert!((y_pi + 1.0).abs() < 1e-5, "Expected cos(pi) = -1, got {}", y_pi);

        // 3. Multivariable nonlinear system: x^2 + y^2 = 5, x - y = 1 => (2, 1)
        let sys = solve_nonlinear_system(
            |v| vec![v[0] * v[0] + v[1] * v[1] - 5.0, v[0] - v[1] - 1.0],
            &[1.5, 0.5],
            1e-10,
            50,
        )
        .unwrap();
        assert!(sys.converged);
        assert!((sys.x[0] - 2.0).abs() < 1e-7 && (sys.x[1] - 1.0).abs() < 1e-7);

        // 4. Levenberg-Marquardt nonlinear least-squares fit: y = 3.5 * exp(-0.8 * x)
        let xs: Vec<f64> = (0..12).map(|i| i as f64 * 0.4).collect();
        let ys: Vec<f64> = xs.iter().map(|&x| 3.5 * (-0.8 * x).exp()).collect();
        let fit = fit_nonlinear_least_squares(
            |x, p| p[0] * (-p[1] * x).exp(),
            &xs,
            &ys,
            &[1.0, 0.2],
            100,
        )
        .unwrap();
        assert!(fit.converged);
        assert!((fit.params[0] - 3.5).abs() < 1e-5);
        assert!((fit.params[1] - 0.8).abs() < 1e-5);
        assert!(fit.r_squared > 0.999999);

        // 5. True 2D visual vertical caret navigation (numerator -> denominator -> numerator)
        let frac_ast = parse_latex(r"\frac{a + b}{c + d}");
        let num_cur = Cursor::new(Path::root().with_step(0, SlotId::Num), 1);
        let sel = Selection::collapsed(num_cur.clone());
        let layout = layout_math(&frac_ast, &DefaultMetrics, 32.0, Some(&sel), true);
        let moved_down = layout.move_vertical(&num_cur, false).unwrap();
        assert_eq!(moved_down.path, Path::root().with_step(0, SlotId::Den));

        let sel_den = Selection::collapsed(moved_down.clone());
        let layout_den = layout_math(&frac_ast, &DefaultMetrics, 32.0, Some(&sel_den), true);
        let moved_up = layout_den.move_vertical(&moved_down, true).unwrap();
        assert_eq!(moved_up.path, Path::root().with_step(0, SlotId::Num));
    }
}

#[cfg(all(test,feature="embedded-font"))]
#[test]
fn embedded_cache_switch(){
 let f=OpenTypeMathFont::from_embedded_or_system().unwrap();
 assert!(f.has_math_table() && f.font_name().contains("STIX"));
 let mut cache=SvgRenderCache::default();
 let svg=cache.render_formula(None,"x+1",20.,"black",2.,true,&[],None);
 assert!(svg.svg.contains("<path"));
 cache.set_math_font(f).unwrap();
 assert_eq!(cache.stats().entries,0);
}
