pub mod ast;
pub mod calculus;
pub mod cas;
pub mod codegen;
pub mod complex;
pub mod cursor;
pub mod diagnostics;
pub mod editor;
pub mod export;
pub mod lean4;
pub mod linalg;
pub mod parser;
pub mod plot3d;
pub mod plot_eval;
pub mod rational;
pub mod solvers;
pub mod speech;
pub mod steps;
pub mod symbols;
pub mod units;
pub mod worksheet;

pub use ast::{
    AccentKind, BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, SlotId,
    StyleKind, SymbolClass,
};
pub use calculus::{
    definite_integrate, gradient, gradient_to_latex, hessian, jacobian, partial_derivative,
    substitute, symbolic_integrate, symbolic_limit, symbolic_matrix_to_latex, taylor_series,
    LimitPoint, LimitResult,
};
pub use cas::{
    analyze_mathlist, coalesce_known_aliases, differentiate, eval, eval_condition, expr_to_latex,
    expr_to_mathlist, find_roots, mathlist_to_expr, simplify, CasReport, CmpOp, Condition, Expr,
};
pub use codegen::{generate_code, normalize_ident, try_generate_code, TargetLang};
pub use complex::{eval_complex, Complex};
pub use cursor::{Cursor, Path, PathStep, Selection};
pub use diagnostics::{diagnose_latex, DiagnosticSeverity, FormulaDiagnostic};
pub use editor::{CommandInput, FormulaCompletion, MathEditor, SuggestionItem};
pub use export::{
    extract_row_tag, strip_tag_nodes, to_asciimath, to_clipboard_html_mathml, to_latex, to_mathml,
    to_omml, to_typst, to_unicode_plain,
};
pub use lean4::{
    generate_lean4_theorem, parse_lean4, steps_to_lean4_calc, to_lean4, verify_lean4_code,
    Lean4VerifyResult,
};
pub use linalg::{Matrix, MatrixAnalysis};
pub use parser::{
    expand_latex_macros, parse_auto, parse_datenburg_formula, parse_latex,
    try_parse_datenburg_formula, validate_formula,
};
pub use plot3d::{
    ContourLevel, Curve3DData, ImplicitSurface3DSampler, Mesh3DData, ParametricCurve3DSampler,
    ParametricSurfaceSampler, Streamline3DData, SurfaceSampler, VectorArrow3D, VectorField3DData,
    VectorField3DSampler,
};
pub use plot_eval::{
    sample_plot_curve, sample_plot_curves_batch, BatchPlotRequest, DiscontinuityKind,
    PlotCurveData, PlotDiscontinuity, PlotSampler,
};
pub use rational::{eval_exact_rational, Rational};
pub use solvers::{
    fit_nonlinear_least_squares, solve_nonlinear_system, solve_ode_rk45, solve_ode_scalar_formula,
    CurveFitResult, NonlinearSystemResult, OdeSolution,
};
pub use speech::{list_to_speech, to_speech_en, to_speech_tr, SpeechLang};
pub use steps::{
    differentiate_steps, simplify_steps, solve_equation_steps, SolutionStep, StepSolution,
};
pub use symbols::{all_commands, search_commands, CommandCategory, LatexCommand};
pub use units::{eval_quantity, lookup_atomic_unit, parse_unit, Dimension, Quantity, UnitDef};
pub use worksheet::{MathWorksheet, WorksheetRow, WorksheetValue};

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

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
    fn latex_parse_and_multiformat_export() {
        let src = r"\frac{-b \pm \sqrt{b^{2} - 4ac}}{2a}";
        let ast = parse_latex(src);
        let latex = to_latex(&ast);
        assert!(latex.contains("\\frac"));
        assert!(latex.contains("\\sqrt"));
        assert!(to_typst(&ast).contains("sqrt("));
        assert!(to_mathml(&ast).contains("<mfrac>"));
        assert!(to_asciimath(&ast).contains("sqrt("));
    }

    #[test]
    fn cas_eval_diff_integral_and_roots() {
        let ast = parse_latex(r"x^{2} - 4");
        let expr = mathlist_to_expr(&ast).unwrap();

        let mut vars = HashMap::new();
        vars.insert("x".into(), 3.0);
        assert!((eval(&expr, &vars).unwrap() - 5.0).abs() < 1e-9);

        let deriv = differentiate(&expr, "x").unwrap();
        let mut vars2 = HashMap::new();
        vars2.insert("x".into(), 3.0);
        assert!((eval(&deriv, &vars2).unwrap() - 6.0).abs() < 1e-9);

        let roots = find_roots(&expr, "x", &HashMap::new());
        assert_eq!(roots.len(), 2);
        assert!((roots[0] + 2.0).abs() < 1e-5);
        assert!((roots[1] - 2.0).abs() < 1e-5);

        // Definite integral of x^2 from 0 to 3 should be 9.0
        let int_ast = parse_latex(r"\int_{0}^{3} x^{2} dx");
        let int_expr = mathlist_to_expr(&int_ast).unwrap();
        let val = eval(&int_expr, &HashMap::new()).unwrap();
        assert!((val - 9.0).abs() < 1e-4);
    }

    #[test]
    fn matrix_operations_and_determinant() {
        let ast = parse_latex(r"\begin{pmatrix} 3 & 2 \\ 1 & 4 \end{pmatrix}");
        let report = analyze_mathlist(&ast, &HashMap::new());
        assert!((report.matrix_determinant.unwrap() - 10.0).abs() < 1e-9);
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
    fn summation_evaluation() {
        let ast = parse_latex(r"\sum_{n=1}^{5} n^{2}");
        let expr = mathlist_to_expr(&ast).unwrap();
        let val = eval(&expr, &HashMap::new()).unwrap();
        // 1 + 4 + 9 + 16 + 25 = 55
        assert!((val - 55.0).abs() < 1e-9);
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
    fn multiline_equations_and_omml_export() {
        let src = r"\begin{align} a + b &= c \tag{A1} \\ x^{2} &= 4 \notag \\ y &= \frac{1}{2} \end{align}";
        let ast = parse_latex(src);
        let ltx = to_latex(&ast);
        assert!(ltx.contains(r"\begin{align}"));
        assert!(ltx.contains(r"\tag{A1}"));
        assert!(ltx.contains(r"\notag"));

        let mml = to_mathml(&ast);
        assert!(mml.contains("<mlabeledtr>"));
        assert!(mml.contains("(A1)"));

        let omml = to_omml(&ast);
        assert!(omml.contains("<m:oMathPara"));
        assert!(omml.contains("<m:eqArr>"));
        assert!(omml.contains("<m:f>"));

        let html = to_clipboard_html_mathml(&ast);
        assert!(html.contains("<!--StartFragment--><math"));

        // Gather environment
        let g = parse_latex(r"\begin{gather} x + 1 = 0 \\ y - 2 = 0 \end{gather}");
        assert!(to_latex(&g).contains(r"\begin{gather}"));
    }

    #[test]
    fn step_by_step_diff_simplify_and_solve() {
        // Step-by-step product + chain rule differentiation
        let ast = parse_latex(r"x^{2} \cdot \sin(x)");
        let expr = mathlist_to_expr(&ast).unwrap();
        let sol = differentiate_steps(&expr, "x").unwrap();
        assert!(sol.steps.iter().any(|s| s.rule.contains("Çarpım")));
        assert!(sol.result_latex.contains("\\cos"));

        // Step-by-step quadratic equation with real roots: x^2 - 5x + 6 = 0 -> x = 2, 3
        let eq = parse_latex(r"x^{2} - 5x + 6 = 0");
        let eq_expr = mathlist_to_expr(&eq).unwrap();
        let solved = solve_equation_steps(&eq_expr, "x").unwrap();
        assert!(solved.result_latex.contains("2"));
        assert!(solved.result_latex.contains("3"));

        // Step-by-step quadratic equation with complex conjugate roots: x^2 + 4 = 0 -> ±2i
        let eq_c = parse_latex(r"x^{2} + 4 = 0");
        let solved_c = solve_equation_steps(&mathlist_to_expr(&eq_c).unwrap(), "x").unwrap();
        assert!(solved_c.result_latex.contains("i"));

        // Step-by-step simplification
        let simp = parse_latex(r"x + x + 0");
        let ssol = simplify_steps(&mathlist_to_expr(&simp).unwrap());
        assert_eq!(ssol.result_latex, "2x");
    }

    #[test]
    fn multivariable_calculus_taylor_limit_and_integration() {
        // Gradient & Hessian of x^2 + 3xy + y^2
        let ast = parse_latex(r"x^{2} + 3 x y + y^{2}");
        let expr = mathlist_to_expr(&ast).unwrap();
        let g = gradient(&expr, &["x", "y"]).unwrap();
        assert_eq!(g.len(), 2);
        let h = hessian(&expr, &["x", "y"]).unwrap();
        assert_eq!(eval(&h[0][0], &HashMap::new()).unwrap(), 2.0);
        assert_eq!(eval(&h[0][1], &HashMap::new()).unwrap(), 3.0);

        // Taylor series of exp(x) around 0 order 4 -> evaluate at x = 1 ≈ 2.708333
        let exp_expr = mathlist_to_expr(&parse_latex(r"\exp(x)")).unwrap();
        let taylor = taylor_series(&exp_expr, "x", 0.0, 4).unwrap();
        let mut env = HashMap::new();
        env.insert("x".into(), 1.0);
        let approx = eval(&taylor, &env).unwrap();
        assert!((approx - (1.0 + 1.0 + 0.5 + 1.0 / 6.0 + 1.0 / 24.0)).abs() < 1e-6);

        // L'Hôpital limit: lim_{x->0} sin(x)/x = 1
        let sinc = mathlist_to_expr(&parse_latex(r"\frac{\sin(x)}{x}")).unwrap();
        match symbolic_limit(&sinc, "x", LimitPoint::Finite(0.0)) {
            LimitResult::Finite(v) => assert!((v - 1.0).abs() < 1e-6),
            other => panic!("Expected Finite(1.0), got {:?}", other),
        }

        // Symbolic integration: ∫ (3x^2 + cos(x)) dx -> x^3 + sin(x)
        let poly_trig = mathlist_to_expr(&parse_latex(r"3 x^{2} + \cos(x)")).unwrap();
        let anti = symbolic_integrate(&poly_trig, "x").unwrap();
        let deriv_back = differentiate(&anti, "x").unwrap();
        env.insert("x".into(), 1.3);
        let orig_v = eval(&poly_trig, &env).unwrap();
        let back_v = eval(&deriv_back, &env).unwrap();
        assert!((orig_v - back_v).abs() < 1e-6);

        // Definite integral ∫_0^3 x^2 dx = 9
        let x2 = mathlist_to_expr(&parse_latex(r"x^{2}")).unwrap();
        let (def_val, sym) = definite_integrate(&x2, "x", 0.0, 3.0, &HashMap::new()).unwrap();
        assert!(sym.is_some());
        assert!((def_val - 9.0).abs() < 1e-9);
    }

    #[test]
    fn linear_algebra_full_suite() {
        let a = Matrix::new(vec![vec![4.0, 7.0], vec![2.0, 6.0]]).unwrap();
        assert!((a.determinant().unwrap() - 10.0).abs() < 1e-9);
        assert!((a.trace().unwrap() - 10.0).abs() < 1e-9);

        let inv = a.inverse().unwrap();
        let prod = a.mul(&inv).unwrap();
        assert!((prod.data[0][0] - 1.0).abs() < 1e-9);
        assert!(prod.data[0][1].abs() < 1e-9);
        assert!((prod.data[1][1] - 1.0).abs() < 1e-9);

        let (rref, rank) = a.rref();
        assert_eq!(rank, 2);
        assert!((rref.data[0][0] - 1.0).abs() < 1e-9);

        // Solve Ax = b where x = [1, 2] -> b = [18, 14]
        let x = a.solve_linear_system(&[18.0, 14.0]).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-9);
        assert!((x[1] - 2.0).abs() < 1e-9);

        // Rotation matrix eigenvalues: ±i
        let rot = Matrix::new(vec![vec![0.0, -1.0], vec![1.0, 0.0]]).unwrap();
        let eigs = rot.eigenvalues().unwrap();
        assert_eq!(eigs.len(), 2);
        assert!((eigs[0].im.abs() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn complex_numbers_and_engineering_units() {
        // Euler's identity: e^(i*pi) + 1 = 0
        let euler = mathlist_to_expr(&parse_latex(r"e^{i \pi} + 1")).unwrap();
        let z = eval_complex(&euler, &HashMap::new()).unwrap();
        assert!(z.abs() < 1e-9);

        // sqrt(-9) = 3i
        let sq = mathlist_to_expr(&parse_latex(r"\sqrt{-9}")).unwrap();
        let z2 = eval_complex(&sq, &HashMap::new()).unwrap();
        assert!((z2.im - 3.0).abs() < 1e-9);

        // Dimensional analysis: 10 kg * 9.81 m / s^2 = 98.1 N
        let force_expr = mathlist_to_expr(&parse_auto("10 * kg * 9.81 * m / s^2")).unwrap();
        let q = eval_quantity(&force_expr, &HashMap::new()).unwrap();
        assert!((q.si_value - 98.1).abs() < 1e-9);
        assert_eq!(q.dimension.canonical_si_symbol(), "N");
        let kn = q.convert_to("kN").unwrap();
        assert!((kn - 0.0981).abs() < 1e-9);

        // Dimensional mismatch must error: 5 m + 3 s
        let bad = mathlist_to_expr(&parse_auto("5 * m + 3 * s")).unwrap();
        assert!(eval_quantity(&bad, &HashMap::new()).is_err());
    }

    #[test]
    fn reactive_math_worksheet_cascading_updates() {
        let mut ws = MathWorksheet::demo_engineering();
        // Initial: m = 15 kg, v = 12 m/s -> E = 0.5 * 15 * 144 = 1080 J = 1.08 kJ
        assert!(ws.rows[2].display_result.contains("1.08 kJ"));
        // Normal stress: 2500 N / 0.005 m^2 = 500000 Pa = 0.5 MPa
        assert!(ws.rows[5].display_result.contains("0.5 MPa"));
        // Function f(4) = 16 + 8 + 1 = 25
        assert_eq!(ws.rows[7].display_result, "25");

        // Now change v from 12 m/s to 20 m/s -> E must cascade to 0.5 * 15 * 400 = 3000 J = 3 kJ!
        ws.set_row_input(1, "v = 20 m/s");
        assert!(ws.rows[2].display_result.contains("3 kJ"));
    }

    #[test]
    fn formula_semantic_preservation_regressions() {
        let mut vars = HashMap::new();
        vars.insert("x".into(), 3.0);

        // 1. Unary minus vs exponentiation precedence: -x**2 == -(x**2) == -9, NOT (-x)**2 == +9
        let neg_sq = parse_auto("-x**2");
        assert_eq!(generate_code(&neg_sq, TargetLang::Datenburg), "-x**2");
        let neg_sq_val = eval(&mathlist_to_expr(&neg_sq).unwrap(), &vars).unwrap();
        assert!((neg_sq_val - (-9.0)).abs() < 1e-9);

        // Explicit parenthesized negative base: (-x)**2 == +9
        let paren_neg_sq = parse_auto("(-x)**2");
        assert_eq!(generate_code(&paren_neg_sq, TargetLang::Datenburg), "(-x)**2");
        let paren_val = eval(&mathlist_to_expr(&paren_neg_sq).unwrap(), &vars).unwrap();
        assert!((paren_val - 9.0).abs() < 1e-9);

        // Negative exponent: x**-2 == 1/9
        let neg_exp = parse_auto("x**-2");
        let neg_exp_code = generate_code(&neg_exp, TargetLang::Datenburg);
        assert_eq!(neg_exp_code, "x**(-2)");
        let neg_exp_val = eval(&mathlist_to_expr(&neg_exp).unwrap(), &vars).unwrap();
        assert!((neg_exp_val - (1.0 / 9.0)).abs() < 1e-9);

        // 2. Scientific notation: 1e-3*x must NOT truncate to 1 or misparse as 1*e - 3*x
        let sci = parse_auto("1e-3*x");
        let sci_code = generate_code(&sci, TargetLang::Datenburg);
        assert_eq!(sci_code, "0.001 * x");
        let sci_val = eval(&mathlist_to_expr(&sci).unwrap(), &vars).unwrap();
        assert!((sci_val - 0.003).abs() < 1e-12);

        // Very small scientific notation must preserve precision (never round to 0)
        let tiny = parse_auto("1e-9*x");
        let tiny_code = generate_code(&tiny, TargetLang::Datenburg);
        assert_eq!(tiny_code, "1e-9 * x");
        let tiny_val = eval(&mathlist_to_expr(&tiny).unwrap(), &vars).unwrap();
        assert!((tiny_val - 3e-9).abs() < 1e-18);

        // Division by scientific literal must stay atomic: 1 / 2e-3 == 500
        let div_sci = parse_auto("1 / 2e-3");
        let div_val = eval(&mathlist_to_expr(&div_sci).unwrap(), &HashMap::new()).unwrap();
        assert!((div_val - 500.0).abs() < 1e-9);

        // Euler's constant `2e` without exponent digits stays `2 * e`
        let euler_mul = parse_auto("2e");
        let euler_val = eval(&mathlist_to_expr(&euler_mul).unwrap(), &HashMap::new()).unwrap();
        assert!((euler_val - 2.0 * std::f64::consts::E).abs() < 1e-9);

        // 3. Postfix indexing: x[2], A[i, j], x[2]**2 must round-trip losslessly
        let idx1 = parse_auto("x[2]");
        assert_eq!(generate_code(&idx1, TargetLang::Datenburg), "x[2]");
        assert_eq!(generate_code(&idx1, TargetLang::Matlab), "x(2)");
        assert_eq!(generate_code(&idx1, TargetLang::Wolfram), "x[[2]]");

        let idx2 = parse_auto("A[i, j]");
        assert_eq!(generate_code(&idx2, TargetLang::Datenburg), "A[i, j]");
        assert_eq!(generate_code(&idx2, TargetLang::Rust), "A[i][j]");

        let idx_pow = parse_auto("x[2]**2 + 1");
        assert_eq!(generate_code(&idx_pow, TargetLang::Datenburg), "x[2]**2 + 1");
    }

    #[test]
    fn graphcalc_functions_atomic_aliases_and_strict_operator_rules() {
        // 1. Domain/user functions like `x_at_y(2)`, `y_at_x(2)`, `atan2(y, x)` must NOT become multiplication
        for expr_str in ["x_at_y(2)", "y_at_x(2)", "atan2(y, x)", "x_at_y(2) + y_at_x(3)"] {
            let ast = parse_auto(expr_str);
            assert_eq!(generate_code(&ast, TargetLang::Datenburg), expr_str);
            // Must also survive LaTeX round-trip!
            let ltx = to_latex(&ast);
            let reparsed = parse_latex(&ltx);
            assert_eq!(generate_code(&reparsed, TargetLang::Datenburg), expr_str);
        }

        // 2. Multi-letter identifiers `Force_max / Area_0` must NOT split into F*o*r*c*e
        let stress = parse_auto("Force_max / Area_0");
        assert_eq!(generate_code(&stress, TargetLang::Datenburg), "Force_max / Area_0");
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
        assert!(bad_out.contains("//"), "Expected '//' preserved for rejection, got: {bad_out}");
        assert!(validate_formula("x % 2").is_err());
        assert!(validate_formula("x /").is_err());
        assert!(validate_formula("(x + 1").is_err());

        // 4. Mathematical rules: right-associative powers, left-associative division, LaTeX implicit mul, factorial
        let r_pow = parse_auto("2**3**2");
        assert!((eval(&mathlist_to_expr(&r_pow).unwrap(), &HashMap::new()).unwrap() - 512.0).abs() < 1e-9);
        let l_pow = parse_auto("(2**3)**2");
        assert_eq!(generate_code(&l_pow, TargetLang::Datenburg), "(2**3)**2");
        assert!((eval(&mathlist_to_expr(&l_pow).unwrap(), &HashMap::new()).unwrap() - 64.0).abs() < 1e-9);

        let div_chain = parse_auto("24 / 6 / 2");
        assert!((eval(&mathlist_to_expr(&div_chain).unwrap(), &HashMap::new()).unwrap() - 2.0).abs() < 1e-9);
        let div_prod = parse_auto("24 / (6 * 2)");
        assert_eq!(generate_code(&div_prod, TargetLang::Datenburg), "24 / (6 * 2)");
        assert!((eval(&mathlist_to_expr(&div_prod).unwrap(), &HashMap::new()).unwrap() - 2.0).abs() < 1e-9);

        let fact_pow = parse_auto("2**3!");
        assert!((eval(&mathlist_to_expr(&fact_pow).unwrap(), &HashMap::new()).unwrap() - 64.0).abs() < 1e-9);

        // LaTeX implicit multiplication `4ac` must remain `4 * a * c`
        let quad_disc = parse_latex(r"b^{2} - 4ac");
        assert_eq!(generate_code(&quad_disc, TargetLang::Datenburg), "b**2 - 4 * a * c");
    }

    #[test]
    fn multibranch_piecewise_and_heaviside_step_eval_diff_and_codegen() {
        // 4-branch piecewise function with chained inequalities (`0 <= x < 2`, `2 <= x < 5`, `otherwise`)
        let src = r"f(x) = \begin{cases} 0, & x < 0 \\ x, & 0 \leq x < 2 \\ x^{2}, & 2 \leq x < 5 \\ 25, & \text{otherwise} \end{cases}";
        let ast = parse_latex(src);
        let mut vars = HashMap::new();

        for (x, expected) in [(-3.0, 0.0), (1.5, 1.5), (3.0, 9.0), (10.0, 25.0)] {
            vars.insert("x".into(), x);
            let rep = analyze_mathlist(&ast, &vars);
            assert!(
                (rep.numeric_value.unwrap() - expected).abs() < 1e-9,
                "at x={x} expected {expected}, got {:?}",
                rep.numeric_value
            );
        }

        // Differentiate piecewise branch-by-branch: at x=3, d/dx(x^2) = 6
        let expr = mathlist_to_expr(&ast).unwrap();
        let deriv = differentiate(&expr, "x").unwrap();
        vars.insert("x".into(), 3.0);
        assert!((eval(&deriv, &vars).unwrap() - 6.0).abs() < 1e-9);

        // Built-in Heaviside / step / sign / ramp / rect functions
        let h_ast = parse_auto("heaviside(x - 2)");
        let h_expr = mathlist_to_expr(&h_ast).unwrap();
        vars.insert("x".into(), 1.0);
        assert_eq!(eval(&h_expr, &vars).unwrap(), 0.0);
        vars.insert("x".into(), 2.5);
        assert_eq!(eval(&h_expr, &vars).unwrap(), 1.0);

        let s_ast = parse_auto("step(x) + sign(x) + ramp(x) + rect(x)");
        let s_expr = mathlist_to_expr(&s_ast).unwrap();
        vars.insert("x".into(), 0.25);
        // step(0.25)=1, sign(0.25)=1, ramp(0.25)=0.25, rect(0.25)=1 => 3.25
        assert!((eval(&s_expr, &vars).unwrap() - 3.25).abs() < 1e-9);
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
        assert_eq!(h_data.segments.len(), 2, "Heaviside must split into 2 continuous segments");
        assert!(h_data.xs.iter().any(|x| x.is_nan()), "Flat xs array must contain NaN separator");
        assert_eq!(h_data.discontinuities.len(), 1);
        assert_eq!(h_data.discontinuities[0].kind, DiscontinuityKind::Jump);
        assert!(h_data.discontinuities[0].x.abs() < 1e-3);

        // 2. Vertical asymptote 1/x at x = 0 must split cleanly and keep robust Y bounds
        let pole_data =
            sample_plot_curve("1 / x", "x", -3.0, 3.0, 300, HashMap::new(), &[]).unwrap();
        assert!(pole_data.segments.len() >= 2, "1/x must split at x=0 pole");
        assert!(
            pole_data.discontinuities.iter().any(|d| d.x.abs() < 0.05),
            "1/x must detect discontinuity near x=0"
        );
        assert!(pole_data.y_max < 50.0 && pole_data.y_min > -50.0);

        // 3. Smooth sin(x) on [-4, 4] must find roots near -pi, 0, pi with zero false breaks
        let sin_data =
            sample_plot_curve("sin(x)", "x", -4.0, 4.0, 400, HashMap::new(), &[]).unwrap();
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
            assert_eq!(generate_code(&ast, TargetLang::Datenburg), expected, "src={src}");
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
        let surf = SurfaceSampler::compile("z = sin(x) * cos(y)", "x", "y", HashMap::new(), &[]).unwrap();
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
        let smesh = sphere.sample_grid(0.0, std::f64::consts::TAU, 0.05, std::f64::consts::PI - 0.05, 24, 16);
        assert!(smesh.triangle_count > 500);
        assert!((smesh.bounds_max[2] - 1.0).abs() < 0.05);

        // 3. Parametric 3D space curve: helix (cos(t), sin(t), t) on [0, 2*pi] -> arc length = 2*pi*sqrt(2)
        let helix = ParametricCurve3DSampler::compile("cos(t)", "sin(t)", "t", "t", HashMap::new(), &[]).unwrap();
        let cdata = helix.sample(0.0, std::f64::consts::TAU, 400);
        let expected_len = std::f64::consts::TAU * 2.0_f64.sqrt();
        assert!((cdata.arc_length - expected_len).abs() < 0.05, "arc_length={}", cdata.arc_length);

        // 4. 3D Vector field (-y, x, 0.2) + RK4 streamline
        let vf = VectorField3DSampler::compile("-y", "x", "0.2", HashMap::new(), &[]).unwrap();
        let grid = vf.sample_grid([-2.0, -2.0, -2.0], [2.0, 2.0, 2.0], 4, 4, 4);
        assert_eq!(grid.arrows.len(), 64);
        let stream = vf.trace_streamline([1.0, 0.0, 0.0], 0.1, 60);
        assert!(stream.points.len() > 50 && stream.length > 5.0);

        // 5. Implicit 3D isosurface (Surface Nets): x^2 + y^2 + z^2 = 1
        let imp = ImplicitSurface3DSampler::compile("x^2 + y^2 + z^2 = 1", HashMap::new(), &[]).unwrap();
        let imesh = imp.sample_mesh([-1.5, -1.5, -1.5], [1.5, 1.5, 1.5], 16, 16, 16, 0.0);
        assert!(imesh.vertex_count > 100 && imesh.triangle_count > 150);
        assert!((imesh.bounds_max[0] - 1.0).abs() < 0.25);
    }
}
