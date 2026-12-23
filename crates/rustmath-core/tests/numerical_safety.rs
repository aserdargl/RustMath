use rustmath_core::{
    linalg::{Matrix, hermite_normal_form, smith_normal_form},
    sets::evaluate_set_latex,
    stats::linear_regression,
};

// Independent identities: I b = b, (I + N)^-1 = I - N when N² = 0.
#[test]
fn small_components_survive() {
    let b = [1., 1e-16];
    assert_eq!(Matrix::identity(2).solve_linear_system(&b).unwrap(), b);
    let a = Matrix::new(vec![vec![1., 1e-16], vec![0., 1.]]).unwrap();
    assert_eq!(a.inverse().unwrap().data[0][1], -1e-16);
}

#[test]
fn unrepresentable_positive_pivots_and_row_growth() {
    // |MIN| and 2 * MAX both exceed i128::MAX.
    for m in [vec![vec![i128::MIN]], vec![vec![1, i128::MAX], vec![2, 0]]] {
        assert!(hermite_normal_form(&m).is_err());
        assert!(smith_normal_form(&m).is_err());
    }
}

#[test]
fn symmetric_data_have_zero_covariance() {
    for k in [1., 1e-9, 1e-180, 1e180] {
        let r = linear_regression(&[0., 1., 2.], &[0., k, 0.]).unwrap();
        assert_eq!(r.r_squared, 0.);
        assert_eq!(linear_regression(&[0., k], &[0., k]).unwrap().slope, 1.);
    }
}

#[test]
fn integer_singleton_at_binary64_boundary() {
    let s = evaluate_set_latex(r"\mathbb{Z}\cap[9007199254740992,9007199254740992]").unwrap();
    assert!(evaluate_set_latex(r"\mathbb{Z}\cap[9007199254740993,9007199254740993]").is_err());
    assert!(s.contains("9007199254740992"), "{s}");
    assert!(evaluate_set_latex(r"\mathbb{Z}\cap[0,100000]").is_err());
}
