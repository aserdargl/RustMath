use std::collections::HashMap;

use rustmath_core::evaluation_scope::Scope;
use rustmath_core::matrix_expr::{MatValue, evaluate_matrix_latex, evaluate_matrix_program};
use rustmath_core::{Expr, eval};

fn jordan_of(rows: &str) -> Vec<(String, Vec<Vec<Expr>>)> {
    let src = format!(r"\operatorname{{jordan}}\begin{{pmatrix}}{rows}\end{{pmatrix}}");
    let MatValue::Named(items) = evaluate_matrix_program(&src, &HashMap::new()).unwrap_or_else(|e| panic!("{rows}: {e}")) else {
        panic!("{rows}")
    };
    items
        .into_iter()
        .map(|(n, v)| match v {
            MatValue::Matrix(m) => (n, m),
            _ => panic!(),
        })
        .collect()
}

fn value(e: &Expr) -> f64 {
    eval(e, &HashMap::new()).unwrap()
}

#[test]
fn rational_jordan_forms() {
    // (matrix, block sizes with eigenvalues)
    for (rows, blocks) in [
        (r"5&4&2&1\\0&1&-1&-1\\-1&-1&3&0\\1&1&-1&2", vec![(1.0, 1), (2.0, 1), (4.0, 2)]),
        (r"2&1&0\\0&2&0\\0&0&2", vec![(2.0, 2), (2.0, 1)]),
        (r"3&1&0\\-1&3&1\\0&1&3", vec![(3.0, 3)]),
        (r"0&0&0&0\\0&0&0&0\\1&0&0&0\\0&1&0&0", vec![(0.0, 2), (0.0, 2)]),
        (r"0&1&0&0&0\\0&0&1&0&0\\0&0&0&0&0\\0&0&0&0&1\\0&0&0&0&0", vec![(0.0, 3), (0.0, 2)]),
        (r"1&2\\2&1", vec![(-1.0, 1), (3.0, 1)]),
        (r"\frac{1}{2}&1\\0&\frac{1}{2}", vec![(0.5, 2)]),
        ("7", vec![(7.0, 1)]),
    ] {
        let named = jordan_of(rows);
        let j: Vec<Vec<f64>> = named.iter().find(|n| n.0 == "J").unwrap().1.iter().map(|r| r.iter().map(value).collect()).collect();
        assert!(named.iter().any(|n| n.0 == "P"), "{rows}");
        let mut at = 0;
        let mut want = vec![vec![0.0; j.len()]; j.len()];
        for (l, size) in &blocks {
            for k in 0..*size {
                want[at + k][at + k] = *l;
                if k + 1 < *size {
                    want[at + k][at + k + 1] = 1.0;
                }
            }
            at += size;
        }
        assert_eq!(j, want, "{rows}");
        // A P = P J with an independent multiplication through the evaluator
        let p = &named.iter().find(|n| n.0 == "P").unwrap().1;
        let latex = |m: &Vec<Vec<Expr>>| MatValue::Matrix(m.clone()).to_latex();
        let program = format!(
            r"A := \begin{{pmatrix}}{rows}\end{{pmatrix}}; P := {}; J := {}; P^{{-1}} A P - J",
            latex(p),
            latex(&named.iter().find(|n| n.0 == "J").unwrap().1)
        );
        match evaluate_matrix_program(&program, &HashMap::new()).unwrap() {
            MatValue::Matrix(d) => assert!(d.iter().flatten().all(|e| value(e) == 0.0), "{rows}"),
            other => panic!("{other:?}"),
        }
    }
}

#[test]
fn irrational_and_complex_jordan_forms() {
    let j = jordan_of(r"0&1&1&0\\-1&0&0&1\\0&0&0&1\\0&0&-1&0");
    assert_eq!(j.len(), 1);
    let m = &j[0].1;
    // two 2×2 blocks, for i and −i
    assert_eq!([&m[0][1], &m[1][2], &m[2][3]].map(value), [1.0, 0.0, 1.0]);
    assert!(evaluate_matrix_latex(r"\operatorname{jordan}\begin{pmatrix}1&2\\3&4\end{pmatrix}").unwrap().contains("sqrt{33}"));
    assert!(evaluate_matrix_latex(r"\operatorname{jordan}\begin{pmatrix}1&2&3\\3&4&5\end{pmatrix}").is_err());
}

#[test]
fn named_matrices() {
    let a = r"A := \begin{pmatrix}1&2\\3&4\end{pmatrix}; ";
    for (src, want) in [
        ("A^T A", r"\begin{pmatrix} 10 & 14 \\ 14 & 20 \end{pmatrix}"),
        (r"k := 3; \det(A) + k", "1"),
        (r"B := A^{-1};\; A B", r"\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}"),
        (r"T := A; A^T", r"\begin{pmatrix} 1 & 3 \\ 2 & 4 \end{pmatrix}"),
        ("Rot := 2A; Rot - A", r"\begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}"),
    ] {
        assert_eq!(evaluate_matrix_latex(&format!("{a}{src}")).unwrap(), want, "{src}");
    }
    assert!(evaluate_matrix_latex("").is_err());
    assert!(evaluate_matrix_latex(&format!("{a}L := \\operatorname{{eig}}(A); L")).is_err());
}

#[test]
fn worksheet_scope_uses_the_matrix_engine() {
    let mut s = Scope::default();
    assert!(s.evaluate("A := [[2, 1], [0, 2]]").3.is_empty());
    let t = s.evaluate("A^T");
    assert!(t.3.is_empty(), "{}", t.3);
    assert!(t.2.contains('2'), "{}", t.2);
    let j = s.evaluate(r"\operatorname{jordan}(A)");
    assert!(j.3.is_empty() && j.2.contains("J ="), "{j:?}");
    assert!(s.evaluate("B := A^T").3.is_empty());
    assert_eq!(s.matrices["B"].data, vec![vec![2.0, 0.0], vec![1.0, 2.0]]);
    // unrelated errors keep their own message
    assert!(!s.evaluate("1/0").3.contains("Matris"));
}
