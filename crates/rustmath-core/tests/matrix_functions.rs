//! WP14: robust eigenvalues, closed-form 3×3 spectra and primary matrix functions.

use rustmath_core::linalg::Matrix;
use rustmath_core::matrix_expr::evaluate_matrix_latex;

fn m(src: &str) -> String {
    evaluate_matrix_latex(src).unwrap_or_else(|e| panic!("{src}: {e}"))
}

#[test]
fn qr_stall_falls_back_to_characteristic_polynomial() {
    // Hessenberg QR with real shifts used to return the diagonal 1, 1, 1 here.
    let a = Matrix::new(vec![vec![1.0, 2.0, 0.0], vec![0.0, 1.0, 3.0], vec![1.0, 0.0, 1.0]]).unwrap();
    let mut e = a.eigenvalues().unwrap();
    e.sort_by(|x, y| y.re.total_cmp(&x.re));
    assert!((e[0].re - (1.0 + 6f64.cbrt())).abs() < 1e-12 && e[0].im.abs() < 1e-12);
    assert!((e[1].re - (1.0 - 6f64.cbrt() / 2.0)).abs() < 1e-12);
    assert!((e[1].im.abs() - 3f64.sqrt() / 2.0 * 6f64.cbrt()).abs() < 1e-12);
}

#[test]
fn closed_form_spectra() {
    let out = m(r"\operatorname{eig}\begin{pmatrix}1&2&0\\0&1&3\\1&0&1\end{pmatrix}");
    assert!(out.contains(r"1 + \sqrt[3]{6}"), "{out}");
    assert!(!out.contains("3 + 3"), "{out}");
    let out = m(r"\operatorname{eig}\begin{pmatrix}2&1&0\\1&2&1\\0&1&2\end{pmatrix}");
    assert!(out.starts_with(r"\lambda = \begin{pmatrix} 2 - \sqrt{2} & 2 & 2 + \sqrt{2} \end{pmatrix}"), "{out}");
}

#[test]
fn matrix_functions() {
    // sin of a Jordan block: [[sin 1, cos 1], [0, sin 1]].
    let out = m(r"\sin\begin{pmatrix}1&1\\0&1\end{pmatrix}");
    assert!(out.contains("0.84147098480789") && out.contains("0.54030230586813"), "{out}");
    assert_eq!(m(r"\sqrt{\begin{pmatrix}4&0\\0&9\end{pmatrix}}"), m(r"\begin{pmatrix}2&0\\0&3\end{pmatrix}"));
    // log of a rotation by 1 rad is [[0, 1], [−1, 0]].
    let out = m(r"\log\begin{pmatrix}\cos 1&\sin 1\\-\sin 1&\cos 1\end{pmatrix}");
    assert_eq!(out, m(r"\begin{pmatrix}0&1\\-1&0\end{pmatrix}"), "{out}");
    let err = evaluate_matrix_latex(r"\sqrt{\begin{pmatrix}-1&0\\0&4\end{pmatrix}}").unwrap_err();
    assert!(err.contains("Karekök"), "{err}");
}
