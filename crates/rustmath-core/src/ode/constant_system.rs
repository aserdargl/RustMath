//! Constant-coefficient systems and eigenmode verification.
use super::*;

/// Solves the first-order constant-coefficient linear ODE system `X'(var) = A X(var)`
/// using eigen-decomposition (with real form `e^{at}(u cos(bt) - w sin(bt))` for complex
/// eigenvalues and generalized eigenvectors for defective repeated eigenvalues).
pub fn dsolve_linear_system(
    a: &Matrix,
    var: &str,
    ic: Option<(f64, &[f64])>,
) -> Result<OdeSystemSolution, String> {
    crate::calculus::big_stack(move || {
        if !a.is_square() {
            return Err("Doğrusal ODE sistemi için katsayı matrisi kare olmalıdır.".into());
        }
        let n = a.rows;
        if let Some((t0, x0)) = ic
            && (!t0.is_finite() || x0.len() != n || x0.iter().any(|v| !v.is_finite())) {
                return Err(format!(
                    "Başlangıç koşulu vektörü {n} elemanlı ve sonlu gerçel sayılardan oluşmalıdır."
                ));
            }

        // Repeated eigenvalues are ill-conditioned numerically: use the exact characteristic
        // polynomial when the matrix is rational.
        let grouped = exact_char_roots(a).map_or_else(|| a.eigenvalues().map(|e| cluster_complex_roots(&e)), Ok)?;
        let t_expr = Expr::Var(var.to_string());

        // Build n linearly independent vector modes: each mode is Vec<Expr> of length n
        let mut modes: Vec<Vec<Expr>> = Vec::with_capacity(n);

        for root in &grouped {
            match root {
                CharRoot::Real { val, expr, mult } => {
                    let lam = *val;
                    let exp_t = if lam.abs() < 1e-12 {
                        Expr::Num(1.0)
                    } else {
                        e_pow(mul_clean(expr.clone(), t_expr.clone()))
                    };
                    let mut shifted = a.clone();
                    for i in 0..n {
                        shifted.data[i][i] -= lam;
                    }
                    let null_vecs = real_nullspace(&shifted);
                    let g = null_vecs.len();
                    if g == 0 {
                        return Err("Özvektör hesaplanamadı; sistem çözülemedi.".into());
                    }
                    if g < *mult {
                        // Defective: the generalised eigenspace ker (A − λI)^mult covers every Jordan structure.
                        let shifted: Vec<Vec<Complex>> =
                            shifted.data.iter().map(|r| r.iter().map(|v| Complex::from_real(*v)).collect()).collect();
                        for (re, _) in generalized_modes(&shifted, *mult, var)? {
                            modes.push(re.into_iter().map(|e| simplify_ode_expr(&mul_clean(e, exp_t.clone()))).collect());
                        }
                        continue;
                    }
                    for v in null_vecs.iter().take(*mult) {
                        let mode: Vec<Expr> = v
                            .iter()
                            .map(|&vi| simplify_ode_expr(&mul_clean(nice_f64_to_expr(vi), exp_t.clone())))
                            .collect();
                        modes.push(mode);
                    }
                }
                CharRoot::ComplexPair {
                    re,
                    im,
                    re_expr,
                    im_expr,
                    mult,
                } => {
                    let lam = Complex::new(*re, *im);
                    let exp_t = if re.abs() < 1e-12 {
                        Expr::Num(1.0)
                    } else {
                        e_pow(mul_clean(re_expr.clone(), t_expr.clone()))
                    };
                    let arg = mul_clean(im_expr.clone(), t_expr.clone());
                    let cos_bt = Expr::Call("cos".into(), Box::new(arg.clone()));
                    let sin_bt = Expr::Call("sin".into(), Box::new(arg));
                    if *mult > 1 {
                        let shifted: Vec<Vec<Complex>> = (0..n)
                            .map(|r| {
                                (0..n)
                                    .map(|c| Complex::from_real(a.data[r][c]) - if r == c { lam } else { Complex::ZERO })
                                    .collect()
                            })
                            .collect();
                        for (u, w) in generalized_modes(&shifted, *mult, var)? {
                            // e^{at}(cos bt + i sin bt)(u + i w), real and imaginary parts
                            let part = |x: &Expr, y: &Expr, minus: bool| {
                                let (p, q) = (mul_clean(x.clone(), cos_bt.clone()), mul_clean(y.clone(), sin_bt.clone()));
                                let sum = if minus { Expr::Sub(Box::new(p), Box::new(q)) } else { add_clean(p, q) };
                                simplify_ode_expr(&mul_clean(exp_t.clone(), sum))
                            };
                            modes.push(u.iter().zip(&w).map(|(u, w)| part(u, w, true)).collect());
                            modes.push(u.iter().zip(&w).map(|(u, w)| part(w, u, false)).collect());
                        }
                        continue;
                    }
                    let z_vec = complex_nullspace_vector(a, lam)
                        .ok_or_else(|| "Karmaşık özvektör hesaplanamadı.".to_string())?;

                    // Re(e^{(a+ib)t}(u+iw)) = e^{at}(u cos(bt) - w sin(bt))
                    // Im(e^{(a+ib)t}(u+iw)) = e^{at}(u sin(bt) + w cos(bt))
                    let mut mode_re = Vec::with_capacity(n);
                    let mut mode_im = Vec::with_capacity(n);
                    for z in &z_vec {
                        let u = nice_f64_to_expr(z.re);
                        let w = nice_f64_to_expr(z.im);
                        let r_comp = mul_clean(
                            exp_t.clone(),
                            Expr::Sub(
                                Box::new(mul_clean(u.clone(), cos_bt.clone())),
                                Box::new(mul_clean(w.clone(), sin_bt.clone())),
                            ),
                        );
                        let i_comp = mul_clean(
                            exp_t.clone(),
                            add_clean(
                                mul_clean(u, sin_bt.clone()),
                                mul_clean(w, cos_bt.clone()),
                            ),
                        );
                        mode_re.push(simplify_ode_expr(&r_comp));
                        mode_im.push(simplify_ode_expr(&i_comp));
                    }
                    modes.push(mode_re);
                    modes.push(mode_im);
                }
            }
        }

        if modes.len() != n {
            return Err(
                "Doğrusal ODE sistemi için tam özvektör tabanı oluşturulamadı; sayısal çözücü (`solve_ode_rk45`) kullanın."
                    .into(),
            );
        }

        // Independence is required even when an IVP removes the constants.
        let zero = HashMap::from([(var.to_string(), 0.0)]);
        let basis = modes.iter().map(|column| column.iter().map(|e| eval(e, &zero)).collect())
            .collect::<Result<Vec<Vec<_>>, String>>()?;
        Matrix::new(basis)?.inverse().map_err(|_| "Temel matrisin Wronskiyeni sıfır veya sayısal olarak belirsiz.")?;
        let constants: Vec<String> = (0..n).map(const_name).collect();
        let mut sol_vec = vec![Expr::Num(0.0); n];
        for (j, mode) in modes.iter().enumerate() {
            let cj = Expr::Var(constants[j].clone());
            for i in 0..n {
                sol_vec[i] = simplify_ode_expr(&add_clean(
                    sol_vec[i].clone(),
                    mul_clean(cj.clone(), mode[i].clone()),
                ));
            }
        }

        let (final_sols, rem_consts) = if let Some((t0, x0)) = ic {
            let mut phi_t0 = vec![vec![0.0; n]; n];
            let mut env = HashMap::new();
            env.insert(var.to_string(), t0);
            for j in 0..n {
                for i in 0..n {
                    phi_t0[i][j] = eval_finite(&modes[j][i], &env).ok_or_else(|| {
                        format!("Başlangıç noktası ({var} = {t0}) değerlendirilemedi.")
                    })?;
                }
            }
            let phi_mat = Matrix::new(phi_t0)?;
            let c_vals = phi_mat.solve_linear_system(x0).map_err(|_| {
                "Başlangıç koşulu için temel matris tekil; sabitler belirlenemedi.".to_string()
            })?;
            let snapped = snap_vector_against_system(&phi_mat, x0, &c_vals);
            let mut part = sol_vec.clone();
            for comp in &mut part {
                for (c_name, c_expr) in constants.iter().zip(snapped.iter()) {
                    *comp = substitute(comp, c_name, c_expr);
                }
                *comp = simplify_ode_expr(comp);
            }
            (part, Vec::new())
        } else {
            (sol_vec, constants)
        };

        // Mandatory verification: X'(t) == A * X(t) at several t values!
        verify_linear_system_solution(a, &final_sols, var, &rem_consts, ic)?;

        Ok(OdeSystemSolution {
            solutions: final_sols,
            method: "Sabit katsayılı doğrusal ODE sistemi (özdeğer ayrışımı)".into(),
            constants: rem_consts,
        })
    })
}

fn verify_linear_system_solution(
    a: &Matrix,
    sols: &[Expr],
    var: &str,
    constants: &[String],
    ic: Option<(f64, &[f64])>,
) -> Result<(), String> {
    let n = a.rows;
    let mut derivs = Vec::with_capacity(n);
    for s in sols {
        derivs.push(simplify(&differentiate(s, var)?));
    }

    if let Some((t0, x0)) = ic {
        let mut env = HashMap::new();
        env.insert(var.to_string(), t0);
        for i in 0..n {
            let v = eval_finite(&sols[i], &env)
                .ok_or_else(|| "Sistem çözümü başlangıç noktasında değerlendirilemedi.".to_string())?;
            if (v - x0[i]).abs() > 1e-5 * (1.0 + x0[i].abs()) {
                return Err("Sistem çözümü başlangıç koşulunu doğrulamadı.".into());
            }
        }
    }

    for &t in &[0.31, 0.89, 1.47, -0.43] {
        let mut env = HashMap::new();
        env.insert(var.to_string(), t);
        for (k, c) in constants.iter().enumerate() {
            env.insert(c.clone(), 0.7 + 0.37 * (k as f64));
        }
        let mut xv = vec![0.0; n];
        let mut dxv = vec![0.0; n];
        for i in 0..n {
            xv[i] = eval_finite(&sols[i], &env)
                .ok_or_else(|| "Sistem çözümü doğrulama noktasında tanımlı değil.".to_string())?;
            dxv[i] = eval_finite(&derivs[i], &env)
                .ok_or_else(|| "Sistem türevi doğrulama noktasında tanımlı değil.".to_string())?;
        }
        for i in 0..n {
            let ax_i: f64 = (0..n).map(|j| a.data[i][j] * xv[j]).sum();
            let scale = 1.0 + dxv[i].abs() + ax_i.abs();
            if (dxv[i] - ax_i).abs() > 1e-5 * scale {
                return Err(
                    "Sistem çözümü doğrulama testinden geçemedi; sayısal çözücü (`solve_ode_rk45`) kullanın."
                        .into(),
                );
            }
        }
    }
    Ok(())
}

fn real_nullspace(m: &Matrix) -> Vec<Vec<f64>> {
    let n = m.cols;
    let (rref_m, _) = m.rref();
    let mut pivot_cols = Vec::new();
    for r in 0..m.rows {
        if let Some(c) = (0..n).find(|&c| rref_m.data[r][c].abs() > 1e-6) {
            pivot_cols.push((r, c));
        }
    }
    let mut basis = Vec::new();
    for free_c in 0..n {
        if pivot_cols.iter().any(|&(_, pc)| pc == free_c) {
            continue;
        }
        let mut v = vec![0.0; n];
        v[free_c] = 1.0;
        for &(r, pc) in &pivot_cols {
            v[pc] = -rref_m.data[r][free_c];
        }
        // Clean scale: keep free component = 1.0 so nice integer eigenvectors stay clean!
        for x in &mut v {
            if x.abs() < 1e-10 {
                *x = 0.0;
            }
        }
        basis.push(v);
    }
    basis
}

fn exact_char_roots(a: &Matrix) -> Option<Vec<CharRoot>> {
    let rows = a
        .data
        .iter()
        .map(|r| r.iter().map(|v| approx_rational(*v, 1000, 1e-13)).collect::<Option<Vec<_>>>())
        .collect::<Option<Vec<_>>>()?;
    let p = crate::linalg::RationalMatrix::new(rows).ok()?.characteristic_polynomial().ok()?;
    let roots = exact_square_free_roots(&p)?;
    let count: usize = roots
        .iter()
        .map(|r| match r {
            CharRoot::Real { mult, .. } => *mult,
            CharRoot::ComplexPair { mult, .. } => 2 * mult,
        })
        .sum();
    (count == a.rows).then_some(roots)
}

/// For `N = A − λI` and `v` in a basis of `ker N^mult`: `Σ_k t^k/k! · N^k v`, split into real
/// and imaginary parts. Together with `e^{λt}` these are all solutions belonging to `λ`.
fn generalized_modes(n: &[Vec<Complex>], mult: usize, var: &str) -> Result<Vec<(Vec<Expr>, Vec<Expr>)>, String> {
    let size = n.len();
    let times = |a: &[Vec<Complex>], v: &[Complex]| -> Vec<Complex> {
        a.iter().map(|r| r.iter().zip(v).fold(Complex::ZERO, |s, (x, y)| s + *x * *y)).collect()
    };
    let mut power = n.to_vec();
    for _ in 1..mult {
        // N^{k+1}: rows of N^k times N
        power = power
            .iter()
            .map(|r| (0..size).map(|c| (0..size).fold(Complex::ZERO, |s, k| s + r[k] * n[k][c])).collect())
            .collect();
    }
    let basis = complex_nullspace(power);
    if basis.len() != mult {
        return Err("Genelleştirilmiş özuzay hesaplanamadı; sayısal çözücü (`solve_ode_rk45`) kullanın.".into());
    }
    Ok(basis
        .into_iter()
        .map(|v| {
            let (mut re, mut im) = (vec![Expr::Num(0.0); size], vec![Expr::Num(0.0); size]);
            let (mut w, mut fact) = (v, 1.0);
            for k in 0..mult {
                fact *= k.max(1) as f64;
                for i in 0..size {
                    let term = |c: f64| if c.abs() < 1e-10 { Expr::Num(0.0) } else { mul_clean(nice_f64_to_expr(c / fact), pow_var(var, k)) };
                    re[i] = add_clean(re[i].clone(), term(w[i].re));
                    im[i] = add_clean(im[i].clone(), term(w[i].im));
                }
                w = times(n, &w);
            }
            (re, im)
        })
        .collect())
}

/// Computes a non-trivial complex eigenvector in `null(A - lam * I)` via complex RREF.
fn complex_nullspace_vector(a: &Matrix, lam: Complex) -> Option<Vec<Complex>> {
    let n = a.rows;
    let m: Vec<Vec<Complex>> = (0..n)
        .map(|r| {
            (0..n)
                .map(|c| {
                    let mut z = Complex::from_real(a.data[r][c]);
                    if r == c {
                        z = z - lam;
                    }
                    z
                })
                .collect()
        })
        .collect();
    complex_nullspace(m).into_iter().next()
}

/// Basis of the null space of a square complex matrix.
fn complex_nullspace(mut m: Vec<Vec<Complex>>) -> Vec<Vec<Complex>> {
    let n = m.len();
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..n {
        if row >= n {
            break;
        }
        let mut best_r = row;
        let mut best_abs = m[row][col].abs();
        for r in (row + 1)..n {
            let a_abs = m[r][col].abs();
            if a_abs > best_abs {
                best_abs = a_abs;
                best_r = r;
            }
        }
        if best_abs < 1e-7 {
            continue;
        }
        m.swap(row, best_r);
        let piv = m[row][col];
        for c in col..n {
            m[row][c] = m[row][c] / piv;
        }
        for r in 0..n {
            if r != row {
                let factor = m[r][col];
                if factor.abs() > 1e-14 {
                    for c in col..n {
                        m[r][c] = m[r][c] - factor * m[row][c];
                    }
                }
            }
        }
        pivot_cols.push((row, col));
        row += 1;
    }

    (0..n)
        .filter(|c| !pivot_cols.iter().any(|&(_, pc)| pc == *c))
        .map(|free_c| {
            let mut v = vec![Complex::ZERO; n];
            v[free_c] = Complex::ONE;
            for &(r, pc) in &pivot_cols {
                v[pc] = -m[r][free_c];
            }
            for z in &mut v {
                *z = z.cleaned();
            }
            v
        })
        .collect()
}
