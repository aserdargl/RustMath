use super::*;

#[pyfunction]
pub(crate) fn formula_to_lean4(py: Python<'_>, text: &str) -> String {
    py.detach(move || {
        rustmath_core::to_lean4(&parse_auto(text))
    })
}

#[pyfunction]
#[pyo3(signature = (text, theorem_name = "rustmath_thm"))]
pub(crate) fn formula_to_lean4_theorem(py: Python<'_>, text: &str, theorem_name: &str) -> String {
    py.detach(move || {
        rustmath_core::generate_lean4_theorem(&parse_auto(text), theorem_name)
    })
}

#[pyfunction]
pub(crate) fn lean4_to_latex(lean_code: &str) -> String {
    rustmath_core::to_latex(&rustmath_core::parse_lean4(lean_code))
}

#[pyfunction]
pub(crate) fn verify_lean4_json(py: Python<'_>, lean_code: &str) -> PyResult<String> {
    py.detach(move || {
        let res = rustmath_lean::verify_lean4_code(lean_code);
        serde_json::to_string(&res).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
pub(crate) fn formula_to_speech_tr(text: &str) -> String {
    rustmath_core::to_speech_tr(&parse_auto(text))
}

#[pyfunction]
pub(crate) fn formula_to_speech_en(text: &str) -> String {
    rustmath_core::to_speech_en(&parse_auto(text))
}

#[pyfunction]
pub(crate) fn diagnose_formula_json(py: Python<'_>, text: &str) -> PyResult<String> {
    py.detach(move || {
        let diags = rustmath_core::diagnose_latex(text);
        serde_json::to_string(&diags).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
#[pyo3(signature = (text, var_name = "x"))]
pub(crate) fn solve_inequality_steps_json(py: Python<'_>, text: &str, var_name: &str) -> PyResult<String> {
    py.detach(move || {
        let expr = rustmath_core::mathlist_to_expr(&parse_auto(text))
            .map_err(PyValueError::new_err)?;
        let sol = rustmath_core::solve_inequality_steps(&expr, var_name)
            .map_err(PyValueError::new_err)?;
        serde_json::to_string(&sol).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
pub(crate) fn vector_calculus_laplacian(py: Python<'_>, text: &str, vars: Vec<String>) -> PyResult<String> {
    py.detach(move || {
        let expr = rustmath_core::mathlist_to_expr(&parse_auto(text))
            .map_err(PyValueError::new_err)?;
        let vrefs: Vec<&str> = vars.iter().map(|s| s.as_str()).collect();
        let res = rustmath_core::laplacian(&expr, &vrefs).map_err(PyValueError::new_err)?;
        Ok(expr_to_latex(&res))
    })
}

#[pyfunction]
pub(crate) fn vector_calculus_divergence(py: Python<'_>, components: Vec<String>, vars: Vec<String>) -> PyResult<String> {
    py.detach(move || {
        let exprs: Vec<_> = components
            .iter()
            .map(|c| rustmath_core::mathlist_to_expr(&parse_auto(c)))
            .collect::<Result<Vec<_>, _>>()
            .map_err(PyValueError::new_err)?;
        let vrefs: Vec<&str> = vars.iter().map(|s| s.as_str()).collect();
        let res = rustmath_core::divergence(&exprs, &vrefs).map_err(PyValueError::new_err)?;
        Ok(expr_to_latex(&res))
    })
}

#[pyfunction]
pub(crate) fn vector_calculus_curl(py: Python<'_>, components: Vec<String>, vars: Vec<String>) -> PyResult<Vec<String>> {
    py.detach(move || {
        let exprs: Vec<_> = components
            .iter()
            .map(|c| rustmath_core::mathlist_to_expr(&parse_auto(c)))
            .collect::<Result<Vec<_>, _>>()
            .map_err(PyValueError::new_err)?;
        let vrefs: Vec<&str> = vars.iter().map(|s| s.as_str()).collect();
        let res = rustmath_core::curl(&exprs, &vrefs).map_err(PyValueError::new_err)?;
        Ok(res.iter().map(expr_to_latex).collect())
    })
}

#[pyfunction]
pub(crate) fn matrix_svd_json(py: Python<'_>, rows: Vec<Vec<f64>>) -> PyResult<String> {
    py.detach(move || {
        let mat = Matrix::new(rows).map_err(PyValueError::new_err)?;
        let (u, s, vt) = mat.svd().map_err(PyValueError::new_err)?;
        let cond = mat.condition_number().unwrap_or(f64::INFINITY);
        let payload = serde_json::json!({
            "u": u.data,
            "s": s,
            "vt": vt.data,
            "condition_number": cond,
        });
        serde_json::to_string(&payload).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
pub(crate) fn matrix_least_squares(py: Python<'_>, rows: Vec<Vec<f64>>, b: Vec<f64>) -> PyResult<Vec<f64>> {
    py.detach(move || {
        let mat = Matrix::new(rows).map_err(PyValueError::new_err)?;
        mat.solve_least_squares(&b).map_err(PyValueError::new_err)
    })
}

#[pyfunction]
pub(crate) fn number_theory_prime_factors(py: Python<'_>, n: u64) -> Vec<(u64, u32)> {
    py.detach(move || {
        rustmath_core::prime_factors(n)
    })
}

#[pyfunction]
pub(crate) fn number_theory_is_prime(py: Python<'_>, n: u64) -> bool {
    py.detach(move || {
        rustmath_core::is_prime(n)
    })
}

#[pyfunction]
pub(crate) fn number_theory_gcd(a: u128, b: u128) -> u128 {
    rustmath_core::gcd(a, b)
}

#[pyfunction]
pub(crate) fn stats_linear_regression_json(xs: Vec<f64>, ys: Vec<f64>) -> PyResult<String> {
    let reg = rustmath_core::linear_regression(&xs, &ys)
        .ok_or_else(|| PyValueError::new_err("Geçersiz regresyon verisi"))?;
    serde_json::to_string(&reg).map_err(|e| PyValueError::new_err(e.to_string()))
}

#[pyfunction]
#[pyo3(signature = (x, mu = 0.0, sigma = 1.0))]
pub(crate) fn stats_normal_cdf(x: f64, mu: f64, sigma: f64) -> f64 {
    rustmath_core::normal_cdf(x, mu, sigma)
}

#[pyfunction]
#[pyo3(signature = (p, mu = 0.0, sigma = 1.0))]
pub(crate) fn stats_normal_quantile(p: f64, mu: f64, sigma: f64) -> f64 {
    rustmath_core::normal_quantile(p, mu, sigma)
}

#[pyfunction]
#[pyo3(signature = (lhs, rhs, theorem_name = "rustmath_id"))]
pub(crate) fn formula_to_lean4_identity(py: Python<'_>, lhs: &str, rhs: &str, theorem_name: &str) -> PyResult<String> {
    py.detach(move || {
        rustmath_core::lean4_identity_theorem(lhs, rhs, theorem_name)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
#[pyo3(signature = (text, var_name = "x", deriv_text = None, theorem_name = "rustmath_deriv"))]
pub(crate) fn formula_to_lean4_derivative(
    py: Python<'_>,
    text: &str,
    var_name: &str,
    deriv_text: Option<&str>,
    theorem_name: &str,
) -> PyResult<String> {
    py.detach(move || {
        let deriv_str = match deriv_text {
            Some(d) => d.to_string(),
            None => {
                let expr = rustmath_core::mathlist_to_expr(&parse_auto(text))
                    .map_err(PyValueError::new_err)?;
                let d = differentiate(&expr, var_name).map_err(PyValueError::new_err)?;
                expr_to_latex(&d)
            }
        };
        rustmath_core::lean4_derivative_theorem(text, var_name, &deriv_str, theorem_name)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
#[pyo3(signature = (text, var_name = "x", x_min = -10.0, x_max = 10.0, num_samples = 600, title = None))]
pub(crate) fn sample_curve_carbonplot_json(
    py: Python<'_>,
    text: &str,
    var_name: &str,
    x_min: f64,
    x_max: f64,
    num_samples: usize,
    title: Option<&str>,
) -> PyResult<String> {
    py.detach(move || {
        let curve = sample_plot_curve(text, var_name, x_min, x_max, num_samples, HashMap::new(), &[])
            .map_err(PyValueError::new_err)?;
        let req = rustmath_plot::to_carbonplot_2d_request(&[(&curve, text)], title);
        serde_json::to_string(&req).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

#[pyfunction]
#[pyo3(signature = (text, x_var = "x", y_var = "y", x_min = -5.0, x_max = 5.0, y_min = -5.0, y_max = 5.0, nx = 40, ny = 40, name = "surface"))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn sample_surface_carbonplot_json(
    py: Python<'_>,
    text: &str,
    x_var: &str,
    y_var: &str,
    x_min: f64,
    x_max: f64,
    y_min: f64,
    y_max: f64,
    nx: usize,
    ny: usize,
    name: &str,
) -> PyResult<String> {
    py.detach(move || {
        let sampler = SurfaceSampler::compile(text, x_var, y_var, HashMap::new(), &[])
            .map_err(PyValueError::new_err)?;
        let mesh = sampler.sample_grid(x_min, x_max, y_min, y_max, nx, ny);
        let req = rustmath_plot::to_carbonplot_3d_surface_request(&mesh, name);
        serde_json::to_string(&req).map_err(|e| PyValueError::new_err(e.to_string()))
    })
}

