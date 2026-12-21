//! Regression tests that drive formulas through MathEditor and the plot samplers.
//! They lived in rustmath-core before the editor and plot code got their own crates.

use std::collections::HashMap;

use rustmath_core::*;
use rustmath_editor::*;
use rustmath_plot::*;

#[test]
fn copy_across_fraction_slots_selects_the_structure_only() {
    let mut ed = MathEditor::from_latex(r"x+\frac{a}{b}+y");
    let original = ed.to_latex();
    let num = Cursor::new(Path::root().with_step(2, SlotId::Num), 0);
    let den = Cursor::new(Path::root().with_step(2, SlotId::Den), 1);
    for (start, end) in [
        (num.clone(), den.clone()),
        (den.clone(), num.clone()),
        (Cursor::root(2), den),
        (num, Cursor::root(3)),
    ] {
        ed.set_cursor(start);
        ed.extend_selection_to(end);
        assert_eq!(ed.copy_latex(), r"\frac{a}{b}");
        assert_eq!(ed.to_latex(), original);
    }
}

#[test]
fn smart_fraction_and_script_editing() {
    let mut ed = MathEditor::new();
    for c in ['x', '^', '2', ' ', '/', '2'] {
        ed.insert_char(c);
    }
    assert_eq!(ed.to_latex(), "\\frac{x^{2}}{2}");
}

#[test]
fn reference_completion_replaces_the_full_token_in_its_math_branch() {
    let mut editor = MathEditor::new();
    for c in "x/Fox".chars() {
        editor.insert_char(c);
    }
    editor.move_left(false);
    let reference = editor.reference_at_caret().unwrap();
    assert_eq!(reference.token, "Fo");
    assert!(editor.complete_reference(&reference, "Sources.Force"));
    assert_eq!(editor.to_datenburg(), "(x)/(Sources.Force)");
    assert!(editor.undo());
    assert_eq!(editor.to_latex(), r"\frac{x}{Fox}");
    assert_eq!(editor.reference_at_caret().unwrap(), reference);
    editor.move_right(false);
    assert!(!editor.complete_reference(&reference, "Force"));
    assert_eq!(editor.to_latex(), r"\frac{x}{Fox}");

    let mut editor = MathEditor::new();
    for c in "x+Force_m".chars() {
        editor.insert_char(c);
    }
    let reference = editor.reference_at_caret().unwrap();
    assert_eq!(reference.token, "Force_m");
    assert!(editor.complete_reference(&reference, "Force_max"));
    assert_eq!(editor.to_datenburg(), "x + Force_max");
}

#[test]
fn auto_shortcuts_and_undo_redo() {
    let mut ed = MathEditor::new();
    for c in "sin(pi)".chars() {
        ed.insert_char(c);
    }
    assert_eq!(ed.to_latex(), "\\sin\\left( \\pi \\right)");
    assert!(ed.undo());
    assert!(ed.redo());
    assert_eq!(ed.to_latex(), "\\sin\\left( \\pi \\right)");
}

#[test]
fn selection_wrap_command_mode_and_matrix_mutation() {
    let mut ed = MathEditor::new();
    for c in "a+b".chars() {
        ed.insert_char(c);
    }
    ed.select_all();
    ed.insert_char('/');
    ed.insert_char('c');
    assert_eq!(ed.to_latex(), "\\frac{a+b}{c}");

    // Interactive `\command` mode + autocomplete commit
    let mut ed2 = MathEditor::new();
    for c in "\\alp".chars() {
        ed2.insert_char(c);
    }
    assert!(ed2.is_in_command_mode());
    assert!(ed2.commit_command_mode());
    assert_eq!(ed2.to_latex(), "\\alpha");

    // Matrix dynamic row/col editing
    let mut ed3 = MathEditor::new();
    assert!(ed3.insert_command("pmatrix"));
    assert!(ed3.is_inside_matrix());
    assert!(ed3.matrix_add_row());
    assert!(ed3.matrix_add_col());
    if let Node::Matrix { rows, .. } = &ed3.root.nodes[0] {
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].len(), 3);
    } else {
        panic!("Expected matrix node");
    }
}

#[test]
fn multi_language_codegen_expressions_integrals_matrices() {
    let ast = parse_latex(r"\frac{\sin\left(x\right) + x^{2}}{2}");
    assert!(generate_code(&ast, TargetLang::Rust).contains("x.sin()"));
    assert!(generate_code(&ast, TargetLang::Rust).contains("x.powi(2)"));
    assert!(generate_code(&ast, TargetLang::PythonNumpy).contains("np.sin(x)"));
    assert!(generate_code(&ast, TargetLang::PythonSympy).contains("sp.sin(x)"));
    assert!(generate_code(&ast, TargetLang::Cpp).contains("std::sin(x)"));
    assert!(generate_code(&ast, TargetLang::Matlab).contains("x.^2"));
    assert!(generate_code(&ast, TargetLang::JavaScript).contains("Math.sin(x)"));
    assert!(generate_code(&ast, TargetLang::Excel).starts_with('='));
    assert!(generate_code(&ast, TargetLang::Wolfram).contains("Sin[x]"));

    // Matrix codegen
    let mat = parse_latex(r"\begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}");
    assert_eq!(
        generate_code(&mat, TargetLang::PythonNumpy),
        "np.array([[1, 2], [3, 4]])"
    );
    assert_eq!(generate_code(&mat, TargetLang::Matlab), "[1, 2; 3, 4]");
    assert_eq!(generate_code(&mat, TargetLang::Wolfram), "{{1, 2}, {3, 4}}");

    // Definite integral codegen
    let integral = parse_latex(r"\int_{0}^{3} x^{2} dx");
    assert!(generate_code(&integral, TargetLang::PythonNumpy).contains("scipy.integrate.quad"));
    assert!(generate_code(&integral, TargetLang::PythonSympy).contains("sp.integrate"));
    assert!(generate_code(&integral, TargetLang::Matlab).contains("integral(@(x)"));
    assert!(generate_code(&integral, TargetLang::Wolfram).contains("Integrate["));

    // Word-like placeholder replacement & template insertion
    let mut ed = MathEditor::new();
    ed.insert_template_latex(r"\int_{\square}^{\square} \square \, dx");
    ed.insert_char('0');
    ed.tab_next(false);
    ed.insert_char('1');
    ed.tab_next(false);
    ed.insert_char('x');
    assert!(ed.to_latex().contains("\\int_{0}^{1}"));
}

#[test]
fn datenburg_bidirectional_formula_and_completions() {
    // Parse Datenburg FormulaEngine syntax -> 2D visual AST -> back to Datenburg & LaTeX
    let f1 = parse_auto("sigma = (F_max * L) / (E * I)");
    assert!(to_latex(&f1).contains("\\frac"));
    assert!(to_latex(&f1).contains("\\sigma"));
    assert!(generate_code(&f1, TargetLang::Datenburg).contains("sigma ="));

    // Matrix & determinant round-trip
    let m1 = parse_auto("det(array([[1, 2], [3, 4]]))");
    assert!(to_latex(&m1).contains("\\begin{vmatrix}"));
    assert_eq!(
        generate_code(&m1, TargetLang::Datenburg),
        "det(array([[1, 2], [3, 4]]))"
    );

    // Piecewise round-trip
    let pw = parse_auto("piecewise(x >= 0, x**2, -x)");
    assert!(to_latex(&pw).contains("\\begin{cases}"));
    let db_pw = generate_code(&pw, TargetLang::Datenburg);
    assert!(db_pw.starts_with("piecewise("));

    // Definite integral round-trip
    let ig = parse_auto("integral(x**2, x, 0, 3)");
    assert!(to_latex(&ig).contains("\\int_{0}^{3}"));
    assert_eq!(
        generate_code(&ig, TargetLang::Datenburg),
        "integral(x**2, x, 0, 3)"
    );

    // Formula completions merged into `\command` autocomplete
    let mut ed = MathEditor::new();
    ed.set_known_aliases(vec!["E".into(), "nu".into()]);
    ed.set_formula_completions(vec![FormulaCompletion {
        label: "F_max".into(),
        insert: "F_max".into(),
        detail: "Max Force".into(),
        category: "Definition".into(),
    }]);
    for c in "\\F_m".chars() {
        ed.insert_char(c);
    }
    let sugg = ed.active_suggestions(5);
    assert!(sugg.iter().any(|s| s.name == "F_max"));
}

#[test]
fn graphcalc_functions_atomic_aliases_and_strict_operator_rules() {
    // 1. Domain/user functions like `x_at_y(2)`, `y_at_x(2)`, `atan2(y, x)` must NOT become multiplication
    for expr_str in [
        "x_at_y(2)",
        "y_at_x(2)",
        "atan2(y, x)",
        "x_at_y(2) + y_at_x(3)",
    ] {
        let ast = parse_auto(expr_str);
        assert_eq!(generate_code(&ast, TargetLang::Datenburg), expr_str);
        // Must also survive LaTeX round-trip!
        let ltx = to_latex(&ast);
        let reparsed = parse_latex(&ltx);
        assert_eq!(generate_code(&reparsed, TargetLang::Datenburg), expr_str);
    }

    // 2. Multi-letter identifiers `Force_max / Area_0` must NOT split into F*o*r*c*e
    let stress = parse_auto("Force_max / Area_0");
    assert_eq!(
        generate_code(&stress, TargetLang::Datenburg),
        "Force_max / Area_0"
    );
    let mut vars = HashMap::new();
    vars.insert("Force_max".into(), 500.0);
    vars.insert("Area_0".into(), 25.0);
    assert!((eval(&mathlist_to_expr(&stress).unwrap(), &vars).unwrap() - 20.0).abs() < 1e-9);
    // Round-trip through LaTeX keeps atomic identifiers intact
    let stress_ltx = to_latex(&stress);
    assert_eq!(
        generate_code(&parse_latex(&stress_ltx), TargetLang::Datenburg),
        "Force_max / Area_0"
    );

    // Even character-by-character typing in MathEditor with known_aliases preserves Force_max
    let mut ed = MathEditor::new();
    ed.set_known_aliases(vec!["Force_max".into(), "Area_0".into()]);
    for c in "Force_max".chars() {
        ed.insert_char(c);
    }
    assert_eq!(ed.to_datenburg(), "Force_max");

    // 3. Invalid operators like `x // 2` must NEVER silently become `x / x * 2`!
    assert!(validate_formula("x // 2").is_err());
    assert!(try_parse_datenburg_formula("x // 2").is_err());
    let bad_ast = parse_auto("x // 2");
    assert!(try_generate_code(&bad_ast, TargetLang::Datenburg).is_err());
    let bad_out = generate_code(&bad_ast, TargetLang::Datenburg);
    assert!(
        bad_out.contains("//"),
        "Expected '//' preserved for rejection, got: {bad_out}"
    );
    assert!(validate_formula("x % 2").is_err());
    assert!(validate_formula("x /").is_err());
    assert!(validate_formula("(x + 1").is_err());

    // 4. Mathematical rules: right-associative powers, left-associative division, LaTeX implicit mul, factorial
    let r_pow = parse_auto("2**3**2");
    assert!(
        (eval(&mathlist_to_expr(&r_pow).unwrap(), &HashMap::new()).unwrap() - 512.0).abs() < 1e-9
    );
    let l_pow = parse_auto("(2**3)**2");
    assert_eq!(generate_code(&l_pow, TargetLang::Datenburg), "(2**3)**2");
    assert!(
        (eval(&mathlist_to_expr(&l_pow).unwrap(), &HashMap::new()).unwrap() - 64.0).abs() < 1e-9
    );

    let div_chain = parse_auto("24 / 6 / 2");
    assert!(
        (eval(&mathlist_to_expr(&div_chain).unwrap(), &HashMap::new()).unwrap() - 2.0).abs() < 1e-9
    );
    let div_prod = parse_auto("24 / (6 * 2)");
    assert_eq!(
        generate_code(&div_prod, TargetLang::Datenburg),
        "24 / (6 * 2)"
    );
    assert!(
        (eval(&mathlist_to_expr(&div_prod).unwrap(), &HashMap::new()).unwrap() - 2.0).abs() < 1e-9
    );

    let fact_pow = parse_auto("2**3!");
    assert!(
        (eval(&mathlist_to_expr(&fact_pow).unwrap(), &HashMap::new()).unwrap() - 64.0).abs() < 1e-9
    );

    // LaTeX implicit multiplication `4ac` must remain `4 * a * c`
    let quad_disc = parse_latex(r"b^{2} - 4ac");
    assert_eq!(
        generate_code(&quad_disc, TargetLang::Datenburg),
        "b**2 - 4 * a * c"
    );
}

#[test]
fn plot_sampler_discontinuities_asymptotes_and_roots() {
    // 1. Heaviside step jump at x = 0 must split cleanly into 2 segments with a Jump discontinuity
    let h_sampler = PlotSampler::compile(
        r"H(x) = \begin{cases} 0, & x < 0 \\ 1, & x \geq 0 \end{cases}",
        "x",
        HashMap::new(),
        &[],
    )
    .unwrap();
    let h_data = h_sampler.sample(-2.0, 2.0, 200);
    assert_eq!(
        h_data.segments.len(),
        2,
        "Heaviside must split into 2 continuous segments"
    );
    assert!(
        h_data.xs.iter().any(|x| x.is_nan()),
        "Flat xs array must contain NaN separator"
    );
    assert_eq!(h_data.discontinuities.len(), 1);
    assert_eq!(h_data.discontinuities[0].kind, DiscontinuityKind::Jump);
    assert!(h_data.discontinuities[0].x.abs() < 1e-3);

    // 2. Vertical asymptote 1/x at x = 0 must split cleanly and keep robust Y bounds
    let pole_data = sample_plot_curve("1 / x", "x", -3.0, 3.0, 300, HashMap::new(), &[]).unwrap();
    assert!(pole_data.segments.len() >= 2, "1/x must split at x=0 pole");
    assert!(
        pole_data.discontinuities.iter().any(|d| d.x.abs() < 0.05),
        "1/x must detect discontinuity near x=0"
    );
    assert!(pole_data.y_max < 50.0 && pole_data.y_min > -50.0);

    // 3. Smooth sin(x) on [-4, 4] must find roots near -pi, 0, pi with zero false breaks
    let sin_data = sample_plot_curve("sin(x)", "x", -4.0, 4.0, 400, HashMap::new(), &[]).unwrap();
    assert_eq!(sin_data.segments.len(), 1);
    assert!(sin_data.discontinuities.is_empty());
    assert!(sin_data.roots.len() >= 3);
    assert!(sin_data.roots.iter().any(|r| r.abs() < 1e-4));

    // 4. Atomic alias support: Force_max * sin(x)
    let mut vars = HashMap::new();
    vars.insert("Force_max".into(), 10.0);
    let alias_sampler = PlotSampler::compile(
        "Force_max * sin(x)",
        "x",
        vars,
        &[String::from("Force_max")],
    )
    .unwrap();
    assert!((alias_sampler.eval_at(std::f64::consts::FRAC_PI_2).unwrap() - 10.0).abs() < 1e-6);
}

#[test]
fn datenburg_faz0_comparisons_exact_ints_and_interactive_scientific() {
    // 1. Comparison operators must NEVER silently collapse into implicit multiplication (`x != 2` -> `x * 2`)
    for (src, expected) in [
        ("x != 2", "x != 2"),
        ("x <= 5", "x <= 5"),
        ("x >= 0", "x >= 0"),
        ("x < 3", "x < 3"),
        ("x > 1", "x > 1"),
        ("x == 4", "x == 4"),
        (r"x \neq 2", "x != 2"),
        (r"x \leq 5", "x <= 5"),
    ] {
        let ast = parse_auto(src);
        assert_eq!(
            generate_code(&ast, TargetLang::Datenburg),
            expected,
            "src={src}"
        );
        assert!(validate_formula(src).is_ok(), "validate failed for {src}");
    }

    // Interactive typing of `x!=2` must also export `x != 2` (never `x * 2`)
    let mut ed_cmp = MathEditor::new();
    for c in "x!=2".chars() {
        ed_cmp.insert_char(c);
    }
    assert_eq!(ed_cmp.to_datenburg(), "x != 2");

    // 2. Large exact integers (> 2^53) must round-trip without f64 rounding
    let big = "9007199254740993";
    let big_ed = MathEditor::from_auto(big);
    assert_eq!(big_ed.to_datenburg(), big);
    assert_eq!(big_ed.to_latex(), big);
    assert!(big_ed.validate().is_ok());

    // 3. Interactively typed scientific notation (`1e-3`, `2.5E+6`) must match flat export
    let mut ed_sci = MathEditor::new();
    for c in "1e-3".chars() {
        ed_sci.insert_char(c);
    }
    assert_eq!(ed_sci.to_latex(), "1e-3");
    assert_eq!(ed_sci.to_datenburg(), "0.001");

    let mut ed_sci_tiny = MathEditor::new();
    for c in "1e-9".chars() {
        ed_sci_tiny.insert_char(c);
    }
    assert_eq!(ed_sci_tiny.to_latex(), "1e-9");
    assert_eq!(ed_sci_tiny.to_datenburg(), "1e-9");

    // Euler's constant `2e` typed char-by-char still stays `2 * e`
    let mut ed_euler = MathEditor::new();
    for c in "2e".chars() {
        ed_euler.insert_char(c);
    }
    assert_eq!(ed_euler.to_datenburg(), "2 * e");
}

#[test]
fn plot3d_surface_parametric_curve_vector_field_and_implicit_nets() {
    // 1. Explicit 3D surface z = sin(x) * cos(y) + Marching Squares contours
    let surf =
        SurfaceSampler::compile("z = sin(x) * cos(y)", "x", "y", HashMap::new(), &[]).unwrap();
    let mesh = surf.sample_grid(-3.0, 3.0, -3.0, 3.0, 24, 24);
    assert_eq!(mesh.vertex_count, 576);
    assert!(mesh.triangle_count > 900);
    assert!(mesh.scalar_min >= -1.01 && mesh.scalar_max <= 1.01);
    let contours = surf.sample_contours(-3.0, 3.0, -3.0, 3.0, 24, 24, 6);
    assert_eq!(contours.len(), 6);
    assert!(contours.iter().any(|c| !c.segments.is_empty()));

    // 2. Parametric 3D surface: unit sphere
    let sphere = ParametricSurfaceSampler::compile(
        "sin(v) * cos(u)",
        "sin(v) * sin(u)",
        "cos(v)",
        "u",
        "v",
        HashMap::new(),
        &[],
    )
    .unwrap();
    let smesh = sphere.sample_grid(
        0.0,
        std::f64::consts::TAU,
        0.05,
        std::f64::consts::PI - 0.05,
        24,
        16,
    );
    assert!(smesh.triangle_count > 500);
    assert!((smesh.bounds_max[2] - 1.0).abs() < 0.05);

    // 3. Parametric 3D space curve: helix (cos(t), sin(t), t) on [0, 2*pi] -> arc length = 2*pi*sqrt(2)
    let helix =
        ParametricCurve3DSampler::compile("cos(t)", "sin(t)", "t", "t", HashMap::new(), &[])
            .unwrap();
    let cdata = helix.sample(0.0, std::f64::consts::TAU, 400);
    let expected_len = std::f64::consts::TAU * 2.0_f64.sqrt();
    assert!(
        (cdata.arc_length - expected_len).abs() < 0.05,
        "arc_length={}",
        cdata.arc_length
    );

    // 4. 3D Vector field (-y, x, 0.2) + RK4 streamline
    let vf = VectorField3DSampler::compile("-y", "x", "0.2", HashMap::new(), &[]).unwrap();
    let grid = vf.sample_grid([-2.0, -2.0, -2.0], [2.0, 2.0, 2.0], 4, 4, 4);
    assert_eq!(grid.arrows.len(), 64);
    let stream = vf.trace_streamline([1.0, 0.0, 0.0], 0.1, 60);
    assert!(stream.points.len() > 50 && stream.length > 5.0);

    // 5. Implicit 3D isosurface (Surface Nets): x^2 + y^2 + z^2 = 1
    let imp =
        ImplicitSurface3DSampler::compile("x^2 + y^2 + z^2 = 1", HashMap::new(), &[]).unwrap();
    let imesh = imp.sample_mesh([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5], 16, 16, 16, 0.0);
    assert!(imesh.vertex_count > 100 && imesh.triangle_count > 150);
    assert!((imesh.bounds_max[0] - 1.0).abs() < 0.25);
}

#[test]
fn inline_cas_actions_and_live_evaluation() {
    let mut ed = MathEditor::from_latex(r"(x + 1)^{2}");
    assert!(ed.expand_selection_or_all());
    let expanded = ed.to_latex();
    assert!(expanded.contains("2") && expanded.contains("x"));

    assert!(ed.factor_selection_or_all());
    assert!(ed.differentiate_selection_or_all("x"));
    assert!(ed.undo());

    let mut eval_ed = MathEditor::from_latex(r"\frac{1}{3} + \frac{1}{6}");
    let num = eval_ed.evaluate_inline().unwrap();
    assert!(num.is_exact());
    assert!(eval_ed.to_latex().contains(r"\frac{1}{2}"));
}

#[test]
fn evaluating_a_selection_keeps_the_formula_true() {
    let select = |source: &str, end: usize| {
        let mut ed = MathEditor::from_latex(source);
        ed.selection.anchor = Cursor::root(0);
        ed.selection.focus = Cursor::root(end);
        ed
    };
    let mut ed = select("1+2+3", 3);
    assert!(ed.evaluate_inline().is_some());
    assert_eq!(ed.to_latex().replace(' ', ""), "3+3");
    assert!(ed.undo());

    let mut ed = select("1+2+3", 5);
    assert!(ed.evaluate_inline().is_some());
    assert_eq!(ed.to_latex().replace(' ', ""), "1+2+3=6");
    // Asking again must not append another relation.
    assert!(ed.evaluate_inline().is_none());

    let mut ed = select(r"1+2\cdot4", 3);
    let before = ed.to_latex();
    assert!(ed.evaluate_inline().is_none());
    assert_eq!(ed.to_latex(), before);
}

#[test]
fn edited_integrals() {
    let env = [("x".to_owned(),2.), ("y".to_owned(),3.), ("z".to_owned(),4.)].into();
    for (source, expected) in [(r"\int \square \, dx",2.), (r"\iint \square \, dA",6.), (r"\iiint \square \, dV",24.)] {
        let mut ed = MathEditor::new();
        ed.insert_template_latex(source);
        ed.insert_char('x');
        let value = |ed: &MathEditor| {
            let expr = mathlist_to_expr(&parse_auto(&ed.to_latex())).unwrap();
            eval(&expr,&env).unwrap()
        };
        assert_eq!(value(&ed),expected);
        ed.move_end(false);
        while ed.root.len()>1 { ed.backspace(); }
        for ch in "xdx".chars() { ed.insert_char(ch); }
        assert_eq!(value(&ed),2.);
        assert!(ed.to_latex().starts_with(r"\int "));
        for ch in "dy".chars() { ed.insert_char(ch); }
        assert_eq!(value(&ed),6.);
        assert!(ed.undo());
        assert!(ed.redo());
        assert_eq!(value(&ed),6.);
    }
    let mut ed = MathEditor::from_latex(r"\iint \square \, dA");
    ed.move_end(false);
    ed.backspace();
    ed.backspace();
    for ch in "xdx".chars() { ed.insert_char(ch); }
    assert_eq!(ed.to_latex(),r"\int xdx");
    let mut pasted = MathEditor::from_latex(r"\iint \square \, dA");
    pasted.move_end(false);
    pasted.move_left(true);
    pasted.move_left(true);
    pasted.paste_latex("xdx");
    assert_eq!(pasted.to_latex(), ed.to_latex());
    let mut scope = rustmath_core::evaluation_scope::Scope::default();
    for source in [r"\iint x\,dA",r"\iint dA",r"\int xdx",r"\iiint x\,dV"] {
        let (_,value,_,error,_) = scope.evaluate(source);
        assert!(error.is_empty() && !value.is_empty(), "{source}: {error} {value}");
    }
    for (source, expected) in [(r"\iint dA",6.), ("∬x dA",6.), (r"\iiint dV",24.)] {
        assert_eq!(eval(&mathlist_to_expr(&parse_auto(source)).unwrap(),&env).unwrap(), expected);
    }
}
