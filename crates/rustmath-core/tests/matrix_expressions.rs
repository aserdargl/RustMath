//! WP9: matrices as values inside LaTeX expressions.

use rustmath_core::linalg::BigRationalMatrix;
use rustmath_core::matrix_expr::evaluate_matrix_latex;

const A: &str = r"\begin{pmatrix}1&2\\3&4\end{pmatrix}";

fn m(src: &str) -> String {
    evaluate_matrix_latex(&src.replace("@A", A)).unwrap_or_else(|e| panic!("{src}: {e}"))
}

fn err(src: &str) -> String {
    evaluate_matrix_latex(&src.replace("@A", A)).expect_err(src)
}

#[test]
fn arithmetic_and_powers() {
    assert_eq!(m("@A^{-1}"), r"\begin{pmatrix} -2 & 1 \\ \frac{3}{2} & -\frac{1}{2} \end{pmatrix}");
    assert_eq!(m(r"@A \begin{pmatrix}0&1\\1&0\end{pmatrix}"), r"\begin{pmatrix} 2 & 1 \\ 4 & 3 \end{pmatrix}");
    assert_eq!(m("@A^T"), r"\begin{pmatrix} 1 & 3 \\ 2 & 4 \end{pmatrix}");
    assert_eq!(m("2@A + I_2"), r"\begin{pmatrix} 3 & 4 \\ 6 & 9 \end{pmatrix}");
    assert_eq!(m("@A^{3}"), r"\begin{pmatrix} 37 & 54 \\ 81 & 118 \end{pmatrix}");
    assert_eq!(m("@A^{0}"), r"\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}");
    assert_eq!(m("(@A + I_2)^{2}"), r"\begin{pmatrix} 10 & 14 \\ 21 & 31 \end{pmatrix}");
    assert_eq!(m("x @A"), r"\begin{pmatrix} x & 2x \\ 3x & 4x \end{pmatrix}");
    assert_eq!(
        m(r"\begin{pmatrix}1&2&3\\4&5&6\\7&8&10\end{pmatrix}^{-1}"),
        r"\begin{pmatrix} -\frac{2}{3} & -\frac{4}{3} & 1 \\ -\frac{2}{3} & \frac{11}{3} & -2 \\ 1 & -2 & 1 \end{pmatrix}"
    );
}

#[test]
fn scalar_functions() {
    assert_eq!(m(r"\det @A"), "-2");
    assert_eq!(m(r"\operatorname{tr} @A"), "5");
    assert_eq!(m(r"\operatorname{rank}\begin{pmatrix}1&2\\2&4\end{pmatrix}"), "1");
    assert_eq!(m(r"\begin{vmatrix}1&2\\3&4\end{vmatrix} + 1"), "-1");
    assert_eq!(m(r"\det\begin{pmatrix}a&b\\c&d\end{pmatrix}"), r"a \cdot d - b \cdot c");
    assert_eq!(m(r"\begin{pmatrix}1\\2\\3\end{pmatrix} \cdot \begin{pmatrix}4\\5\\6\end{pmatrix}"), "32");
    assert_eq!(m(r"\operatorname{charpoly} @A"), "λ^{2} - 5λ - 2");
}

#[test]
fn structural_results() {
    assert_eq!(
        m(r"\begin{pmatrix}1\\2\\3\end{pmatrix} \times \begin{pmatrix}4\\5\\6\end{pmatrix}"),
        r"\begin{pmatrix} -3 \\ 6 \\ -3 \end{pmatrix}"
    );
    assert_eq!(m(r"\operatorname{adj} @A"), r"\begin{pmatrix} 4 & -2 \\ -3 & 1 \end{pmatrix}");
    assert_eq!(m(r"\operatorname{rref} @A"), r"\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}");
    assert_eq!(m(r"\operatorname{null}\begin{pmatrix}1&2\\2&4\end{pmatrix}"), r"n_{1} = \begin{pmatrix} -2 \\ 1 \end{pmatrix}");
    assert_eq!(
        m(r"@A \oplus \begin{pmatrix}5\end{pmatrix}"),
        r"\begin{pmatrix} 1 & 2 & 0 \\ 3 & 4 & 0 \\ 0 & 0 & 5 \end{pmatrix}"
    );
    assert_eq!(
        m(r"@A \otimes \begin{pmatrix}0&1\\1&0\end{pmatrix}"),
        r"\begin{pmatrix} 0 & 1 & 0 & 2 \\ 1 & 0 & 2 & 0 \\ 0 & 3 & 0 & 4 \\ 3 & 0 & 4 & 0 \end{pmatrix}"
    );
    assert_eq!(m(r"\exp\begin{pmatrix}0&1\\0&0\end{pmatrix}"), r"\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}");
    assert_eq!(
        m(r"\begin{pmatrix}a&b\\c&d\end{pmatrix}^{-1}"),
        r"\begin{pmatrix} \frac{d}{a \cdot d - b \cdot c} & -\frac{b}{a \cdot d - b \cdot c} \\ -\frac{c}{a \cdot d - b \cdot c} & \frac{a}{a \cdot d - b \cdot c} \end{pmatrix}"
    );
}

#[test]
fn eigenvalues_in_closed_form() {
    let eig = |src: &str| m(&format!(r"\operatorname{{eig}}{src}"));
    assert!(eig(A).starts_with(r"\lambda = \begin{pmatrix} \frac{5 - \sqrt{33}}{2} & \frac{5 + \sqrt{33}}{2} \end{pmatrix}"));
    assert!(eig(r"\begin{pmatrix}0&-1\\1&0\end{pmatrix}").contains("-i & i"));
    assert!(eig(r"\begin{pmatrix}1&-2\\1&3\end{pmatrix}").contains("2 - i & 2 + i"));
    assert!(eig(r"\begin{pmatrix}0&2\\1&0\end{pmatrix}").contains(r"-\sqrt{2} & \sqrt{2}"));
    assert!(eig(r"\begin{pmatrix}2&1&0\\1&2&0\\0&0&5\end{pmatrix}").contains("1 & 3 & 5"));
}

#[test]
fn linear_systems() {
    assert_eq!(m(r"\operatorname{solve}(@A, \begin{pmatrix}5\\6\end{pmatrix})"), r"x = \begin{pmatrix} -4 \\ \frac{9}{2} \end{pmatrix}");
    let many = m(r"\operatorname{solve}(\begin{pmatrix}1&2\\2&4\end{pmatrix}, \begin{pmatrix}3\\6\end{pmatrix})");
    assert!(many.contains("Sonsuz") && many.contains(r"n_{1} = \begin{pmatrix} -2 \\ 1 \end{pmatrix}"), "{many}");
    let none = m(r"\operatorname{solve}(\begin{pmatrix}1&2\\2&4\end{pmatrix}, \begin{pmatrix}3\\7\end{pmatrix})");
    assert!(none.contains("Çözüm yok"), "{none}");
}

#[test]
fn errors_are_clear() {
    assert!(err(r"@A + \begin{pmatrix}1&2&3\end{pmatrix}").contains("Boyut uyuşmazlığı"));
    assert!(err(r"\begin{pmatrix}1&2\\2&4\end{pmatrix}^{-1}").contains("tekil"));
    assert!(err(r"@A \begin{pmatrix}1&2&3\end{pmatrix}").contains("Boyut uyuşmazlığı"));
}

#[test]
fn singular_rational_inverse_is_rejected() {
    // Regression: [A | I] always has full rank, so rank alone never detected singular A.
    assert!(BigRationalMatrix::from_ints(vec![vec![1, 2], vec![2, 4]]).unwrap().inverse().is_err());
    assert!(BigRationalMatrix::from_ints(vec![vec![1, 2], vec![3, 4]]).unwrap().inverse().is_ok());
}
