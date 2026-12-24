//! # rustmath-core
//!
//! Math engine of RustMath: formulas as trees, parsing, evaluation and export.
//! It has no user interface, starts no processes and does no file or network I/O.
//!
//! | Area | Modules | Main entry points |
//! |---|---|---|
//! | Notation tree | [`ast`], [`cursor`], [`symbols`] | [`MathList`], [`Node`], [`Path`] |
//! | Reading formulas | [`parser`], [`diagnostics`] | [`parse_latex`], [`parse_auto`], [`diagnose_latex`] |
//! | Writing formulas | [`export`], [`speech`], [`codegen`], [`lean4`] | [`to_latex`], [`to_mathml`], [`to_typst`], [`generate_code`], [`to_lean4`] |
//! | Exact & big numbers | [`value`], [`rational`], [`bigint`], [`bigfloat`] | [`evaluate_latex`], [`Number`], [`Rational`], [`BigInt`], [`BigRational`], [`BigFloat`] |
//! | Symbolic math & algebra | [`cas`], [`calculus`], [`poly`], [`groebner`], [`assumptions`], [`steps`] | [`simplify`], [`differentiate`], [`symbolic_integrate`], [`factor_expr`], [`groebner_basis`], [`simplify_steps`] |
//! | Numerics & analysis | [`complex`], [`linalg`], [`solvers`], [`interval`], [`number_theory`], [`stats`], [`units`] | [`Matrix`], [`BigRationalMatrix`], [`solve_ode_rk45`], [`eval_interval`], [`is_prime`], [`linear_regression`], [`eval_quantity`] |
//! | Worksheets & scope | [`worksheet`], [`evaluation_scope`] | [`MathWorksheet`] |
//!
//! Related crates: `rustmath-layout` draws formulas, `rustmath-editor` edits
//! them, `rustmath-plot` samples them for graphs and `rustmath-lean` runs Lean
//! on the Lean code produced here.
//!
//! ## Exact results and Lean
//!
//! [`evaluate_latex`] returns a [`Number`] that is either exact (a rational) or
//! approximate (`f64`). Only exact values can become Lean theorems:
//!
//! ```
//! use std::collections::HashMap;
//! use rustmath_core::{evaluate_latex, lean4_value_theorem};
//!
//! let value = evaluate_latex(r"\frac{1}{3}+\frac{1}{6}", &HashMap::new()).unwrap();
//! assert!(value.is_exact());
//! let theorem = lean4_value_theorem(r"\frac{1}{3}+\frac{1}{6}", &value, "halves").unwrap();
//! assert!(theorem.contains("norm_num"));
//! ```
//!
//! ## Stability
//!
//! The names re-exported at the crate root are the supported API. Items reached
//! only through module paths (`rustmath_core::cas::...`) may change between
//! 0.x releases.

pub mod assumptions;
pub mod ast;
pub mod bigfloat;
pub mod bigint;
mod build;
pub mod advice;
pub mod codegen_shared;
pub mod limits;
pub mod uncertainty;
pub mod canonical;
pub mod curves;
pub mod diophantine;
pub mod fem;
pub mod fields;
pub mod hypothesis;
pub mod random_variables;
pub mod hypergeometric;
pub mod lattice;
pub mod tools;
pub mod cad;
pub mod calculus;
pub mod cas;
pub mod codegen;
pub mod complex;
pub mod constrained;
pub use constrained::{ConstrainedMinimum, ConstraintStatus, minimize_constrained};
pub mod cursor;
pub mod diagnostics;
pub mod export;
pub mod groebner;
pub mod interval;
pub mod lean4;
pub mod linalg;
mod linear;
pub mod matrix_expr;
pub mod matrix_functions;
pub mod number_theory;
pub mod ode;
pub mod optimization;
pub mod search;
pub mod sets;
pub use optimization::{Method, OptimizeOptions, Minimum, StopReason, minimize, minimize_formula};
pub mod parser;
pub mod poly;
pub mod precision;
pub use precision::{eval_accurate, evaluate_decimal_certified, evaluate_decimal, evaluate_decimal_with_rounding, Rounding};
pub mod rational;
pub mod risch;
pub use risch::{RischOutcome, RischResult, risch_integrate, risch_integrate_with_conditions};
pub mod solvers;
pub mod solve_exact;
pub mod special;
pub mod symbolic_proof;
pub use symbolic_proof::{conditional_symbolic_proof, ode_proof, singular_branch_proof, SymbolicOperation, SymbolicProof, symbolic_proof};
pub mod speech;
pub mod stats;
pub mod steps;
pub mod algebra;
pub mod series;
pub mod symbols;
pub mod tidy;
pub mod pde;
pub mod elliptic;
pub mod transforms_mellin;
pub mod transforms;
pub mod units;
pub mod evaluation_scope;
pub mod value;
pub mod verify;
pub mod worksheet;

pub use assumptions::{combine_logs, expand_logs, simplify_with_assumptions, Assumption, AssumptionContext};
pub use ast::{
    AccentKind, BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, SlotId,
    StyleKind, SymbolClass,
};
pub use bigfloat::BigFloat;
pub use bigint::{eval_exact_big_rational, BigInt, BigRational};
pub use calculus::{
    curl, definite_integrate, definite_integrate_with_error, directional_derivative, divergence,
    gradient, gradient_to_latex, hessian, jacobian, laplacian, laurent_series, partial_derivative,
    substitute, substitute_many, symbolic_integrate, symbolic_limit, symbolic_limit_exact, symbolic_matrix_to_latex, taylor_series,
    LimitPoint, LimitResult,
};
pub use cas::{
    analyze_mathlist, coalesce_known_aliases, differentiate, eval, eval_batch, eval_condition, expr_to_latex,
    expr_to_mathlist, find_roots, mathlist_to_expr, simplify, simplify_algebraic, CasReport, CmpOp, Condition, Expr,
};
pub use codegen::{generate_code, normalize_ident, try_generate_code, TargetLang};
pub use complex::{eval_complex, format_real_precise, polynomial_roots_complex, Complex};
pub use cursor::{Cursor, Path, PathStep, Selection};
pub use diagnostics::{diagnose_latex, DiagnosticSeverity, FormulaDiagnostic};
pub use export::{
    extract_row_tag, strip_tag_nodes, to_asciimath, to_clipboard_html_mathml, to_latex, to_mathml,
    to_omml, to_typst, to_unicode_plain,
};
pub use groebner::{groebner_basis, groebner_basis_with_order, solve_poly_system, MonomialOrder};
pub use interval::{eval_interval, isolate_roots_interval, Interval};
pub use lean4::{
    generate_lean4_theorem, generate_lean4_theorem_with_assumptions, lean4_big_value_theorem,
    lean4_derivative_theorem, lean4_identity_theorem, lean4_number_theory_theorem,
    lean4_symbolic_value_theorem, lean4_value_theorem, parse_lean4, steps_to_lean4_calc, to_lean4,
    LeanExportError,
};
pub use linalg::{
    hermite_normal_form, smith_normal_form, BigRationalMatrix, Matrix, MatrixAnalysis,
    RationalMatrix,
};
pub use ode::AlternativeSolution;
pub use ode::{
    dsolve, dsolve_laplace, dsolve_latex, dsolve_linear_system, infer_ode_func_and_var, parse_ic,
    OdeSolution as SymbolicOdeSolution, OdeSystemSolution,
};
pub use number_theory::{
    binomial, double_factorial_exact, euler_totient, euler_totient_big, extended_gcd,
    factorial_exact, format_factorization_latex, gcd, is_prime, is_prime_big, lcm, mod_inverse,
    mod_inverse_big, mod_pow, mod_pow_big, next_prime, next_prime_big, nth_prime, permutations,
    prime_factors, prime_factors_big, prime_pi,
};
pub use parser::{
    expand_latex_macros, parse_auto, parse_datenburg_formula, parse_latex,
    try_parse_datenburg_formula, validate_formula,
};
pub use poly::{expand, factor_expr, factor_unipoly, partial_fractions, MultiPoly, UniPoly};
pub use rational::{eval_exact_rational, Rational};
pub use solvers::{
    fit_nonlinear_least_squares, solve_higher_order_ode, solve_nonlinear_system, solve_ode_rk45,
    solve_ode_rk45_with_events, solve_ode_scalar_formula, solve_ode_stiff_bdf, CurveFitResult,
    NonlinearSystemResult, OdeEvent, OdeSolution,
};
pub use speech::{list_to_speech, to_speech_en, to_speech_tr, SpeechLang};
pub use stats::{
    binomial_cdf, binomial_pmf, chi2_pdf, correlation, covariance, erf, gamma_ln,
    linear_regression, mean, median, normal_cdf, normal_pdf, normal_quantile, poisson_cdf,
    poisson_pmf, std_dev, student_t_pdf, variance, LinearRegressionResult,
};
pub use steps::{
    differentiate_steps, integrate_steps, simplify_steps, solve_equation_steps,
    solve_inequality_steps, SolutionStep, StepSolution,
};
pub use symbols::{all_commands, search_commands, CommandCategory, LatexCommand};
pub use transforms::{
    convolve_direct, convolve_fft, dft_expr, fft, fourier, ifft, inverse_fourier, inverse_laplace,
    InverseLaplaceEstimate, inverse_laplace_numeric, inverse_laplace_at,
    inverse_z_transform, laplace, z_transform,
};
pub use units::{eval_quantity, eval_quantity_text, format_quantity, has_units, to_si, unit_node, unit_text, lookup_atomic_unit, parse_unit, Dimension, Quantity, UnitDef};
pub use value::{
    evaluate, evaluate_big, evaluate_latex, evaluate_latex_big, evaluate_latex_symbolic,
    evaluate_symbolic, BigNumber, Exactness, Number, SymbolicValue,
};
pub use worksheet::{MathWorksheet, WorksheetRow, WorksheetValue};

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn indefinite_integrals_use_the_written_differential() {
        for source in ["∫t dt", r"\int t\,\mathrm{d}t", "integral(t,t)"] {
            let primitive = mathlist_to_expr(&parse_auto(source)).unwrap();
            let vars = HashMap::from([("t".to_string(), 4.0)]);
            assert_eq!(eval(&primitive, &vars).unwrap(), 8.0, "{source}");
        }
        for incomplete in [r"\int_{1} x dx", r"\int^{2} x dx", r"\int x"] {
            assert!(mathlist_to_expr(&parse_auto(incomplete)).is_err(), "{incomplete}");
        }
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
    fn summation_evaluation() {
        let ast = parse_latex(r"\sum_{n=1}^{5} n^{2}");
        let expr = mathlist_to_expr(&ast).unwrap();
        let val = eval(&expr, &HashMap::new()).unwrap();
        // 1 + 4 + 9 + 16 + 25 = 55
        assert!((val - 55.0).abs() < 1e-9);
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
        let force_expr = mathlist_to_expr(&parse_auto("10 [kg] * 9.81 [m/s^2]")).unwrap();
        let q = eval_quantity(&force_expr, &HashMap::new()).unwrap();
        assert!((q.si_value - 98.1).abs() < 1e-9);
        assert_eq!(q.dimension.canonical_si_symbol(), "N");
        let kn = q.convert_to("kN").unwrap();
        assert!((kn - 0.0981).abs() < 1e-9);

        // Dimensional mismatch must error: 5 m + 3 s
        let bad = mathlist_to_expr(&parse_auto("5 [m] + 3 [s]")).unwrap();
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
        ws.set_row_input(1, "v = 20 [m/s]");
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
    fn polynomial_canonical_rational_and_trig_simplification() {
        // (1/3)x + (1/6)x = (1/2)x
        let expr = mathlist_to_expr(&parse_auto("(1/3)*x + (1/6)*x")).unwrap();
        let simp = simplify(&expr);
        let mut vars = HashMap::new();
        vars.insert("x".into(), 6.0);
        assert!((eval(&simp, &vars).unwrap() - 3.0).abs() < 1e-12);

        // (x^2 - 1)/(x - 1) -> x + 1
        let rat = mathlist_to_expr(&parse_auto("(x^2 - 1)/(x - 1)")).unwrap();
        let rat_simp = simplify_algebraic(&rat);
        vars.insert("x".into(), 1.0);
        // Evaluates smoothly at x=1 because (x-1) cancelled!
        assert!((eval(&rat_simp, &vars).unwrap() - 2.0).abs() < 1e-12);

        // expand((x + 1)^2) -> x^2 + 2x + 1
        let sq = mathlist_to_expr(&parse_auto("(x + 1)^2 - (x^2 + 2*x + 1)")).unwrap();
        assert_eq!(simplify(&sq), Expr::Num(0.0));

        // sin(x)^2 + cos(x)^2 -> 1
        let pyth = mathlist_to_expr(&parse_auto("sin(x)^2 + cos(x)^2")).unwrap();
        assert_eq!(simplify(&pyth), Expr::Num(1.0));
    }

    #[test]
    fn advanced_calculus_integration_limits_and_vector_ops() {
        let mut vars = HashMap::new();
        vars.insert("x".into(), 2.0);

        // u-substitution: ∫ 2*x*sin(x^2) dx = -cos(x^2)
        let usub = mathlist_to_expr(&parse_auto("2*x*sin(x^2)")).unwrap();
        let anti = symbolic_integrate(&usub, "x").unwrap();
        let deriv_check = differentiate(&anti, "x").unwrap();
        assert!((eval(&deriv_check, &vars).unwrap() - eval(&usub, &vars).unwrap()).abs() < 1e-9);

        // Partial fractions: ∫ 1/(x^2 - 1) dx
        let pf = mathlist_to_expr(&parse_auto("1/(x^2 - 1)")).unwrap();
        let pf_anti = symbolic_integrate(&pf, "x").unwrap();
        let pf_deriv = differentiate(&pf_anti, "x").unwrap();
        assert!((eval(&pf_deriv, &vars).unwrap() - eval(&pf, &vars).unwrap()).abs() < 1e-9);

        // Indeterminate limit: lim_{x->0} (1 + x)^(1/x) = e
        let lim_e = mathlist_to_expr(&parse_auto("(1 + x)^(1/x)")).unwrap();
        match symbolic_limit(&lim_e, "x", LimitPoint::Finite(0.0)) {
            LimitResult::Finite(v) => assert!((v - std::f64::consts::E).abs() < 1e-4),
            other => panic!("Expected e, got {other:?}"),
        }

        // Vector calculus: div([x^2, y^2, z^2]) = 2x + 2y + 2z
        let field = vec![
            mathlist_to_expr(&parse_auto("x^2")).unwrap(),
            mathlist_to_expr(&parse_auto("y^2")).unwrap(),
            mathlist_to_expr(&parse_auto("z^2")).unwrap(),
        ];
        let div = divergence(&field, &["x", "y", "z"]).unwrap();
        let mut v3 = HashMap::new();
        v3.insert("x".into(), 1.0);
        v3.insert("y".into(), 2.0);
        v3.insert("z".into(), 3.0);
        assert!((eval(&div, &v3).unwrap() - 12.0).abs() < 1e-9);

        // Adaptive Gauss-Kronrod: ∫_0^1 exp(-x^2) dx ≈ 0.7468241328
        let gauss = mathlist_to_expr(&parse_auto("exp(-x^2)")).unwrap();
        let (val, err, _) = definite_integrate_with_error(&gauss, "x", 0.0, 1.0, &HashMap::new()).unwrap();
        assert!((val - 0.746824132812427).abs() < 1e-9);
        assert!(err < 1e-9);
    }

    #[test]
    fn root_finding_cubic_and_inequality_solver() {
        // Polynomial roots far outside [-12.5, 12.5]: (x - 100)(x + 50) = x^2 - 50x - 5000
        let far = mathlist_to_expr(&parse_auto("x^2 - 50*x - 5000")).unwrap();
        let roots = find_roots(&far, "x", &HashMap::new());
        assert_eq!(roots.len(), 2);
        assert!((roots[0] + 50.0).abs() < 1e-6);
        assert!((roots[1] - 100.0).abs() < 1e-6);

        // Rational root theorem on cubic: x^3 - 6x^2 + 11x - 6 = 0 -> {1, 2, 3}
        let cubic = mathlist_to_expr(&parse_auto("x^3 - 6*x^2 + 11*x - 6 = 0")).unwrap();
        let sol = solve_equation_steps(&cubic, "x").unwrap();
        assert!(sol.result_latex.contains('1') && sol.result_latex.contains('2') && sol.result_latex.contains('3'));

        // Inequality: x^2 - 4 > 0 -> (-inf, -2) U (2, inf)
        let ineq = mathlist_to_expr(&parse_auto("x^2 - 4 > 0")).unwrap();
        let ineq_sol = solve_inequality_steps(&ineq, "x").unwrap();
        assert!(ineq_sol.result_latex.contains("-2") && ineq_sol.result_latex.contains("2"));
    }

    #[test]
    fn linalg_lu_cholesky_svd_and_rational_matrix() {
        let a = Matrix::new(vec![vec![4.0, 2.0], vec![2.0, 3.0]]).unwrap();
        let (l, u, _) = a.lu().unwrap();
        let lu = l.mul(&u).unwrap();
        assert!((lu.data[0][0] - 4.0).abs() < 1e-9);
        assert!((lu.data[1][1] - 3.0).abs() < 1e-9);

        let chol = a.cholesky().unwrap();
        let llt = chol.mul(&chol.transpose()).unwrap();
        assert!((llt.data[0][1] - 2.0).abs() < 1e-9);

        let (u_s, s, vt) = a.svd().unwrap();
        assert_eq!(s.len(), 2);
        assert!(s[0] >= s[1] && s[1] > 0.0);
        let pinv = a.pseudoinverse().unwrap();
        let prod = a.mul(&pinv).unwrap();
        assert!((prod.data[0][0] - 1.0).abs() < 1e-9);
        assert!((prod.data[0][1]).abs() < 1e-9);
        let _ = (u_s, vt);

        let rm = RationalMatrix::from_ints(vec![vec![1, 2], vec![3, 4]]).unwrap();
        assert_eq!(rm.determinant().unwrap(), Rational::from_int(-2));
    }

    #[test]
    fn stiff_ode_events_and_higher_order() {
        // Stiff decay: y' = -1000 y, y(0) = 1 -> y(0.01) = exp(-10)
        let sol = solve_ode_stiff_bdf(
            |_t, y| vec![-1000.0 * y[0]],
            0.0,
            0.01,
            &[1.0],
            1e-4,
            1e-7,
            2000,
        )
        .unwrap();
        let y_end = sol.ys.last().unwrap()[0];
        assert!((y_end - (-10.0_f64).exp()).abs() < 1e-4);

        // Higher-order harmonic oscillator: y'' = -y, y(0)=1, y'(0)=0 -> y(pi/2) ≈ 0
        let (osc, events) = solve_ode_rk45_with_events(
            |_t, s| vec![s[1], -s[0]],
            |_t, s| s[0],
            0.0,
            2.0,
            &[1.0, 0.0],
            1e-8,
            1e-10,
            2000,
        )
        .unwrap();
        assert!(!osc.ts.is_empty());
        assert!(!events.is_empty());
        assert!((events[0].t - std::f64::consts::FRAC_PI_2).abs() < 1e-4);
    }

    #[test]
    fn number_theory_statistics_and_lean4_extensions() {
        assert_eq!(gcd(48, 18), 6);
        assert_eq!(lcm(12, 18), Some(36));
        assert!(is_prime(2_147_483_647));
        assert!(!is_prime(2_147_483_649));
        assert_eq!(euler_totient(36), 12);
        assert_eq!(binomial(10, 3), Some(120));
        assert_eq!(mod_inverse(3, 11), Some(4));

        assert!((normal_cdf(0.0, 0.0, 1.0) - 0.5).abs() < 1e-7);
        assert!((normal_quantile(0.5, 0.0, 1.0)).abs() < 1e-7);
        let reg = linear_regression(&[1.0, 2.0, 3.0], &[2.0, 4.0, 6.0]).unwrap();
        assert!((reg.slope - 2.0).abs() < 1e-9);
        assert!((reg.r_squared - 1.0).abs() < 1e-9);

        let id_thm = lean4_identity_theorem("(x + 1)^2", "x^2 + 2*x + 1", "sq_sum").unwrap();
        assert!(id_thm.contains("theorem sq_sum"));
        assert!(id_thm.contains("ring"));
    }

    #[test]
    fn bigint_bigrational_and_interval_arithmetic() {
        // 50! exceeds i128::MAX (~1.7e38); BigInt handles it exactly
        let f50 = BigInt::factorial(50);
        let f49 = BigInt::factorial(49);
        assert_eq!(f50 / f49, BigInt::from_i64(50));

        let ast = parse_latex(r"\frac{50!}{48!} + \frac{1}{3}");
        let expr = mathlist_to_expr(&ast).unwrap();
        let exact = eval_exact_big_rational(&expr, &HashMap::new()).unwrap();
        // 50 * 49 + 1/3 = 2450 + 1/3 = 7351 / 3
        assert_eq!(exact.num, BigInt::from_i64(7351));
        assert_eq!(exact.den, BigInt::from_i64(3));

        // Interval arithmetic detects division by interval containing 0
        let iv_zero = Interval::new(-1.0, 1.0).unwrap();
        let mut vars = HashMap::new();
        vars.insert("x".into(), iv_zero);
        let div_expr = mathlist_to_expr(&parse_latex(r"\frac{1}{x}")).unwrap();
        assert!(eval_interval(&div_expr, &vars).is_none());

        // Safe interval enclosure for sin(x) + x^2 on [0, 1]
        vars.insert("x".into(), Interval::new(0.0, 1.0).unwrap());
        let safe_expr = mathlist_to_expr(&parse_latex(r"\sin(x) + x^{2}")).unwrap();
        let enc = eval_interval(&safe_expr, &vars).unwrap();
        let val_05 = (0.5_f64).sin() + 0.25;
        assert!(enc.contains(val_05));
    }

    #[test]
    fn assumptions_exact_radicals_trig_factoring_and_partial_fractions() {
        let mut ctx = AssumptionContext::new();
        ctx.assume("x", Assumption::Positive);
        ctx.assume("n", Assumption::Even);

        let sqrt_sq = mathlist_to_expr(&parse_latex(r"\sqrt{x^{2}}")).unwrap();
        assert_eq!(simplify_with_assumptions(&sqrt_sq, &ctx), Expr::Var("x".into()));

        let neg_one_pow = mathlist_to_expr(&parse_latex(r"(-1)^{n}")).unwrap();
        assert_eq!(simplify_with_assumptions(&neg_one_pow, &ctx), Expr::Num(1.0));

        // Exact radical: sqrt(12) -> 2*sqrt(3)
        let rad = mathlist_to_expr(&parse_latex(r"\sqrt{12}")).unwrap();
        let rad_s = simplify_with_assumptions(&rad, &ctx);
        let rad_val = eval(&rad_s, &HashMap::new()).unwrap();
        assert!((rad_val - 12.0_f64.sqrt()).abs() < 1e-12);
        assert!(expr_to_latex(&rad_s).contains("sqrt") || expr_to_latex(&rad_s).contains("\\sqrt"));

        // Exact trig: sin(pi/6) -> 1/2
        let trig = mathlist_to_expr(&parse_latex(r"\sin(\frac{\pi}{6})")).unwrap();
        let trig_s = simplify_with_assumptions(&trig, &ctx);
        assert!((eval(&trig_s, &HashMap::new()).unwrap() - 0.5).abs() < 1e-12);

        // Factoring: x^2 - 5x + 6 = (x - 2)(x - 3)
        let poly = mathlist_to_expr(&parse_latex(r"x^{2} - 5x + 6")).unwrap();
        let factored = factor_expr(&poly);
        let mut v = HashMap::new();
        v.insert("x".into(), 7.0);
        assert!((eval(&factored, &v).unwrap() - 20.0).abs() < 1e-9);
        assert!(expr_to_latex(&factored).contains("2") && expr_to_latex(&factored).contains("3"));

        // Partial fractions: 1 / (x^2 - 1) = 1/(2(x-1)) - 1/(2(x+1))
        let rat = mathlist_to_expr(&parse_latex(r"\frac{1}{x^{2} - 1}")).unwrap();
        let pf = partial_fractions(&rat, "x").unwrap();
        v.insert("x".into(), 3.0);
        assert!((eval(&pf, &v).unwrap() - 0.125).abs() < 1e-9);

        // Unit consistency diagnostics
        let bad_units = diagnose_latex(r"5\,\unit{m} + 3\,\unit{s}");
        assert!(
            bad_units.iter().any(|d| d.severity == DiagnosticSeverity::Error),
            "expected unit mismatch diagnostic, got {bad_units:?}"
        );

        // Repeated-root rational integration via partial_fractions fallback
        let rep_rat = mathlist_to_expr(&parse_latex(r"\frac{x}{(x - 1)^{2}}")).unwrap();
        let antideriv = symbolic_integrate(&rep_rat, "x").unwrap();
        // d/dx [ antideriv ] at x=3 should equal 3 / (3-1)^2 = 0.75
        let mut x3 = HashMap::new();
        x3.insert("x".into(), 3.0);
        let mut x3h = HashMap::new();
        x3h.insert("x".into(), 3.0 + 1e-6);
        let num_deriv = (eval(&antideriv, &x3h).unwrap() - eval(&antideriv, &x3).unwrap()) / 1e-6;
        assert!((num_deriv - 0.75).abs() < 1e-4, "got {num_deriv}");

        // Intermediate i128 overflow rescued by BigRational inside evaluate_latex
        let rescued = evaluate_latex(r"\frac{50!}{48!} + \frac{1}{3}", &HashMap::new()).unwrap();
        assert_eq!(rescued, Number::fraction(7351, 3).unwrap());

        // Full BigNumber + Lean 4 theorem for 50!
        let big50 = evaluate_latex_big("50!", &HashMap::new()).unwrap();
        assert!(big50.is_exact());
        let big_thm = lean4_big_value_theorem("50!", &big50, "fact_50").unwrap();
        assert!(big_thm.contains("theorem fact_50"));
        assert!(big_thm.contains("norm_num"));
    }

    #[test]
    fn rational_linalg_qr_bigfloat_groebner_laurent_and_special_integrals() {
        // 1. RationalMatrix inverse, solve, nullspace, charpoly, rational_eigenvalues
        let rm = RationalMatrix::from_ints(vec![vec![2, 1], vec![1, 2]]).unwrap();
        let inv = rm.inverse().unwrap();
        assert_eq!(inv.data[0][0], Rational::new(2, 3).unwrap());
        assert_eq!(inv.data[0][1], Rational::new(-1, 3).unwrap());
        let sol = rm
            .solve_linear_system(&[Rational::from_int(4), Rational::from_int(5)])
            .unwrap();
        assert_eq!(sol, vec![Rational::from_int(1), Rational::from_int(2)]);
        let mut eigs = rm.rational_eigenvalues().unwrap();
        eigs.sort_by(|a, b| a.to_f64().partial_cmp(&b.to_f64()).unwrap());
        assert_eq!(eigs, vec![Rational::from_int(1), Rational::from_int(3)]);

        let singular = RationalMatrix::from_ints(vec![vec![1, 2], vec![2, 4]]).unwrap();
        let ns = singular.nullspace().unwrap();
        assert_eq!(ns.len(), 1);
        assert_eq!(ns[0], vec![Rational::from_int(-2), Rational::from_int(1)]);

        // Householder QR: A = Q * R
        let a = Matrix::new(vec![vec![1.0, 2.0], vec![3.0, 4.0], vec![5.0, 6.0]]).unwrap();
        let (q, r) = a.qr().unwrap();
        let recon = q.mul(&r).unwrap();
        for i in 0..3 {
            for j in 0..2 {
                assert!((recon.data[i][j] - a.data[i][j]).abs() < 1e-10);
            }
        }

        // 2. BigFloat 40-digit pi & sqrt(2)
        let pi40 = BigFloat::pi(40);
        assert!(pi40
            .to_decimal_string(30)
            .starts_with("3.141592653589793238462643383279"));
        let two = BigFloat::from_i64(2, 40);
        let s2 = two.sqrt().unwrap();
        assert!(s2.to_decimal_string(20).starts_with("1.41421356237309504880"));
        let e1 = BigFloat::from_i64(1, 35).exp();
        assert!(e1.to_decimal_string(20).starts_with("2.71828182845904523536"));

        // 3. Gröbner basis nonlinear system: x^2 + y^2 = 25, x - y = 1 -> (4, 3), (-3, -4)
        let eq1 = Expr::Equation(
            Box::new(mathlist_to_expr(&parse_latex(r"x^{2} + y^{2}")).unwrap()),
            Box::new(Expr::Num(25.0)),
        );
        let eq2 = Expr::Equation(
            Box::new(mathlist_to_expr(&parse_latex(r"x - y")).unwrap()),
            Box::new(Expr::Num(1.0)),
        );
        let sols = solve_poly_system(&[eq1, eq2], &["x", "y"]).unwrap();
        assert_eq!(sols.len(), 2);
        assert!(sols
            .iter()
            .any(|s| (s[0].1 - 4.0).abs() < 1e-6 && (s[1].1 - 3.0).abs() < 1e-6));
        assert!(sols
            .iter()
            .any(|s| (s[0].1 + 3.0).abs() < 1e-6 && (s[1].1 + 4.0).abs() < 1e-6));

        // 4. Laurent series of exp(x)/x^2 around x = 0: 1/x^2 + 1/x + 1/2 + x/6
        let laurent_in = mathlist_to_expr(&parse_latex(r"\frac{\exp(x)}{x^{2}}")).unwrap();
        let ls = laurent_series(&laurent_in, "x", 0.0, 1).unwrap();
        let mut env = HashMap::new();
        env.insert("x".into(), 0.1);
        let ls_val = eval(&ls, &env).unwrap();
        let exact_approx = 100.0 + 10.0 + 0.5 + 0.1 / 6.0;
        assert!((ls_val - exact_approx).abs() < 1e-3, "got {ls_val}");

        // 5. Special integrals: erf, Si, Ei
        let gauss = mathlist_to_expr(&parse_latex(r"\exp(-x^{2})")).unwrap();
        let gauss_int = symbolic_integrate(&gauss, "x").unwrap();
        assert!(expr_to_latex(&gauss_int).contains("erf"));

        let sinc = mathlist_to_expr(&parse_latex(r"\frac{\sin(x)}{x}")).unwrap();
        let sinc_int = symbolic_integrate(&sinc, "x").unwrap();
        assert!(expr_to_latex(&sinc_int).contains("Si"));

        let expi = mathlist_to_expr(&parse_latex(r"\frac{\exp(2x)}{x}")).unwrap();
        let expi_int = symbolic_integrate(&expi, "x").unwrap();
        assert!(expr_to_latex(&expi_int).contains("Ei"));
    }

    #[test]
    fn symbolic_value_bigrat_matrix_hnf_snf_interval_newton_hermite_and_disambig() {
        // 1. SymbolicValue + Lean 4 radical theorem
        let sv = evaluate_latex_symbolic(r"\sqrt{12}").unwrap();
        assert!(sv.is_exact());
        assert!((sv.to_f64() - 12.0_f64.sqrt()).abs() < 1e-12);
        let rad_thm = lean4_symbolic_value_theorem(r"\sqrt{12}", &sv, "rad_12").unwrap();
        assert!(rad_thm.contains("theorem rad_12"));

        // 2. BigRationalMatrix + HNF + SNF
        let brm = BigRationalMatrix::from_ints(vec![vec![4, 7], vec![2, 6]]).unwrap();
        assert_eq!(brm.determinant().unwrap().num, BigInt::from_i64(10));
        let brm_inv = brm.inverse().unwrap();
        assert_eq!(brm_inv.data[0][0].to_string(), "3/5");

        let int_mat = vec![vec![2, 4, 4], vec![-6, 6, 12], vec![10, -4, -16]];
        let hnf = hermite_normal_form(&int_mat).unwrap();
        assert!(hnf[1][0] == 0 && hnf[2][0] == 0 && hnf[2][1] == 0);
        let (u, s, v) = smith_normal_form(&[vec![2, 4], vec![6, 8]]).unwrap();
        assert_eq!(s[0][0], 2);
        assert_eq!(s[1][1], 4);
        assert_eq!(s[0][1], 0);
        assert_eq!(s[1][0], 0);
        // Check U * A * V == S for entry (0,0) and (1,1)
        let a = [[2i128, 4], [6, 8]];
        let mut ua = [[0i128; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                ua[i][j] = u[i][0] * a[0][j] + u[i][1] * a[1][j];
            }
        }
        let mut uav = [[0i128; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                uav[i][j] = ua[i][0] * v[0][j] + ua[i][1] * v[1][j];
            }
        }
        assert_eq!(uav[0][0], s[0][0]);
        assert_eq!(uav[1][1], s[1][1]);

        // 3. Interval-Newton root isolation for x^2 - 2 on [0, 3]
        let f = mathlist_to_expr(&parse_latex(r"x^{2} - 2")).unwrap();
        let roots = isolate_roots_interval(&f, "x", Interval::new(0.0, 3.0).unwrap(), 1e-10);
        assert_eq!(roots.len(), 1);
        assert!(roots[0].contains(2.0_f64.sqrt()));

        // 4. Hermite reduction for 1 / (x^2 + 1)^2 -> x/(2(x^2+1)) + 1/2 * arctan(x)
        let rep_irred = mathlist_to_expr(&parse_latex(r"\frac{1}{(x^{2} + 1)^{2}}")).unwrap();
        let anti = symbolic_integrate(&rep_irred, "x").unwrap();
        let mut e1 = HashMap::new();
        e1.insert("x".into(), 1.0);
        let mut e1h = HashMap::new();
        e1h.insert("x".into(), 1.0 + 1e-6);
        let d_num = (eval(&anti, &e1h).unwrap() - eval(&anti, &e1).unwrap()) / 1e-6;
        assert!((d_num - 0.25).abs() < 1e-4, "got {d_num}");

        // 5. Semantic disambiguation diagnostic for f(x+1)
        let ambig = diagnose_latex("f(x+1)");
        assert!(ambig
            .iter()
            .any(|d| d.severity == DiagnosticSeverity::Warning && d.message.contains("belirsizlik")));
    }

    #[test]
    fn matrix_qr_lu_cholesky_and_lean4_assumptions() {
        let a = Matrix::new(vec![vec![4.0, 12.0, -16.0], vec![12.0, 37.0, -43.0], vec![-16.0, -43.0, 98.0]]).unwrap();
        let (q, r) = a.qr().unwrap();
        let qr = q.mul(&r).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((qr.data[i][j] - a.data[i][j]).abs() < 1e-8);
            }
        }

        let (l, u, perm) = a.lu().unwrap();
        let lu = l.mul(&u).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((lu.data[i][j] - a.data[perm[i]][j]).abs() < 1e-8);
            }
        }

        let chol = a.cholesky().unwrap();
        let llt = chol.mul(&chol.transpose()).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((llt.data[i][j] - a.data[i][j]).abs() < 1e-8);
            }
        }

        let mut ctx = AssumptionContext::new();
        ctx.assume("x", Assumption::Positive);
        ctx.assume("n", Assumption::Integer);
        let ast = parse_latex(r"\sqrt{x^{2}} + n = x + n");
        let thm = generate_lean4_theorem_with_assumptions(&ast, "sqrt_pos", &ctx);
        assert!(thm.contains("(x : ℝ)"));
        assert!(thm.contains("(n : ℤ)"));
        assert!(thm.contains("(hx_pos : 0 < x)"));
    }

    #[test]
    fn parser_depth_guard_lean_multi_integral_and_grevlex_groebner() {
        // 1. Deeply nested formulas must never stack-overflow
        let deep_parens = format!("{}x{}", "(".repeat(300), ")".repeat(300));
        let _ = parse_auto(&deep_parens);
        assert!(try_parse_datenburg_formula(&deep_parens).is_err());

        let deep_latex = format!("{}x{}", r"\frac{1}{".repeat(300), "}".repeat(300));
        let _ = parse_latex(&deep_latex);

        // 2. Multiple Lean 4 integrals in one expression
        let lean_multi = "(∫ x in (0)..(1), x) + (∫ y in (0)..(2), y^2)";
        let parsed = parse_lean4(lean_multi);
        let ltx = to_latex(&parsed);
        assert!(ltx.contains(r"\int_{0}^{1}") && ltx.contains(r"\int_{0}^{2}"), "{ltx}");

        // 3. Grevlex Gröbner basis
        let p1 = MultiPoly::from_expr(&mathlist_to_expr(&parse_auto("x^2 + y^2 - 25")).unwrap()).unwrap();
        let p2 = MultiPoly::from_expr(&mathlist_to_expr(&parse_auto("x - y - 1")).unwrap()).unwrap();
        let gb = groebner_basis_with_order(&[p1, p2], &["x".into(), "y".into()], MonomialOrder::Grevlex).unwrap();
        assert!(!gb.is_empty());
    }
}
