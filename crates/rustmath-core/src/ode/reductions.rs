use super::*;

fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}
fn call(f: &str, a: Expr) -> Expr {
    Expr::Call(f.into(), Box::new(a))
}
fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Sub(Box::new(a), Box::new(b))
}

/// Check homogeneity in dx,dy before restricting the form to a graph y(x).
pub(super) fn differentials(e: Expr, y: &str, x: &str) -> Result<Expr, String> {
    let (dx, dy) = (format!("d{x}"), format!("d{y}"));
    if !has_var(&e, &dx) || !has_var(&e, &dy) || max_deriv_order(&e, y) > 0 {
        return Ok(e);
    }
    fn degree(e: &Expr, dx: &str, dy: &str) -> Option<u32> {
        if !has_var(e, dx) && !has_var(e, dy) {
            return Some(0);
        }
        match e {
            Expr::Var(_) => Some(1),
            Expr::Neg(a) => degree(a, dx, dy),
            Expr::Mul(a, b) => Some(degree(a, dx, dy)? + degree(b, dx, dy)?),
            Expr::Div(a, b) if degree(b, dx, dy) == Some(0) => degree(a, dx, dy),
            Expr::Add(a, b) | Expr::Sub(a, b) => {
                let d = degree(a, dx, dy)?;
                (matches!(&**b, Expr::Num(0.)) || degree(b, dx, dy)? == d).then_some(d)
            }
            _ => None,
        }
    }
    if degree(&e, &dx, &dy) != Some(1) {
        return Err("Diferansiyel biçim M dx + N dy = 0 olmalı".into());
    }
    Ok(simplify(&substitute(
        &substitute(&e, &dx, &Expr::Num(1.)),
        &dy,
        &Expr::Var(canonical_deriv_var(y, 1)),
    )))
}

// (x²+k)y' + xy = q gives (sqrt(x²+k)y)' = q/sqrt(x²+k), k>0.
pub(super) fn quadratic_factor(a: &Expr, b: &Expr, neg_q: &Expr, x: &str) -> Option<Expr> {
    let p = UniPoly::from_expr(a, x)?;
    if p.degree() != 2
        || !p.coeffs[1].is_zero()
        || p.coeffs[2] != Rational::from_int(1)
        || p.coeffs[0].num <= 0
        || UniPoly::from_expr(b, x)? != UniPoly::var()
        || has_var(neg_q, x)
    {
        return None;
    }
    let u = if p.coeffs[0] == Rational::from_int(1) {
        Expr::Var(x.into())
    } else {
        div(
            Expr::Var(x.into()),
            call("sqrt", rational_to_expr(p.coeffs[0])),
        )
    };
    let integral = mul_clean(neg_clean(neg_q.clone()), call("asinh", u));
    Some(div(
        add_clean(integral, Expr::Var(const_name(0))),
        call("sqrt", a.clone()),
    ))
}

/// u=ax+by+c reduces y'=f(u) to u'=a+b f(u).
pub(super) fn affine_argument(
    residual: &Expr,
    y: &str,
    x: &str,
    ics: &[(f64, usize, f64)],
    error: &mut Option<String>,
) -> Option<OdeSolution> {
    let Expr::Sub(lhs, rhs) = residual else {
        return None;
    };
    if **lhs != Expr::Var(canonical_deriv_var(y, 1)) {
        return None;
    }
    let arg = match &**rhs {
        Expr::Call(_, a) | Expr::Pow(a, _) => a,
        _ => return None,
    };
    let py = UniPoly::from_expr(&substitute(arg, x, &Expr::Num(0.)), y)?;
    let px = UniPoly::from_expr(&substitute(arg, y, &Expr::Num(0.)), x)?;
    if py.degree() != 1 || px.degree() != 1 {
        return None;
    }
    let a = rational_to_expr(px.coeffs[1]);
    let b = rational_to_expr(py.coeffs[1]);
    let h = px.to_expr(x);
    let linear = add_clean(h.clone(), mul_clean(b.clone(), Expr::Var(y.into())));
    if crate::poly::MultiPoly::from_expr(arg)? != crate::poly::MultiPoly::from_expr(&linear)? {
        return None;
    }
    let z = "__affine_u";
    let u = Expr::Var(z.into());
    let f = match &**rhs {
        Expr::Call(name, _) => call(name, u),
        Expr::Pow(_, p) if !has_var(p, x) && !has_var(p, y) => Expr::Pow(Box::new(u), p.clone()),
        _ => return None,
    };
    let g = simplify(&add_clean(a, mul_clean(b.clone(), f)));
    let reduced = sub(Expr::Var(canonical_deriv_var(z, 1)), g.clone());
    let mut transformed = Vec::new();
    for &(t, k, v) in ics {
        if k != 0 {
            return None;
        }
        transformed.push((
            t,
            0,
            eval_finite(arg, &HashMap::from([(x.into(), t), (y.into(), v)]))?,
        ));
    }
    let method = "Doğrusal değişken dönüşümü u = ax + by + c";
    let solution = if let Some(p) = UniPoly::from_expr(&g, z)
        && p.degree() == 2
        && p.coeffs[1].is_zero()
        && p.coeffs[0].num.signum() == p.coeffs[2].num.signum()
    {
        // u'=A+B u², AB>0. The tangent branches are local between poles.
        let (a, b) = (p.coeffs[0], p.coeffs[2]);
        let amplitude = exact_sqrt_rational((a / b)?);
        let frequency = exact_sqrt_rational((a * b)?);
        let frequency = if a.num < 0 {
            neg_clean(frequency)
        } else {
            frequency
        };
        let phase = mul_clean(frequency, Expr::Var(x.into()));
        let (c, constants) = match transformed.as_slice() {
            [] => (Expr::Var(const_name(0)), vec![const_name(0)]),
            [(t, _, v)] => (
                sub(
                    call("arctan", div(num_to_clean_expr(*v), amplitude.clone())),
                    substitute(&phase, x, &num_to_clean_expr(*t)),
                ),
                vec![],
            ),
            _ => return None,
        };
        (
            mul_clean(amplitude, call("tan", add_clean(phase, c))),
            constants,
        )
    } else {
        let sol = try_separable(&reduced, &g, z, x, &transformed, &mut None)?;
        if sol.is_implicit
            && let Expr::Equation(pot, c) = &sol.solution
        {
            let potential = substitute(pot, z, arg);
            if !verify_implicit_solution(residual, &potential, c, y, x, ics) {
                return None;
            }
            return Some(OdeSolution {
                solution: Expr::Equation(Box::new(potential), c.clone()),
                method: method.into(),
                constants: sol.constants,
                is_implicit: true,
                alternatives: Vec::new(),
            });
        }
        (sol.rhs()?.clone(), sol.constants)
    };
    let result = div(sub(solution.0, h), b);
    finalize_explicit_candidate(residual, &result, y, x, 1, &solution.1, ics, method, error)
}

/// For a delayed unit impulse or step, construct the causal response from
/// 1/P(s) or 1/(sP(s)), then add the full homogeneous solution.
pub(super) fn delayed(
    e: &Expr,
    y: &str,
    x: &str,
    n: usize,
    ics: &[(f64, usize, f64)],
) -> Option<Result<OdeSolution, String>> {
    let Expr::Sub(lhs, rhs) = e else { return None };
    let Expr::Call(f, arg) = &**rhs else {
        return None;
    };
    let impulse = match f.as_str() {
        "δ" | "delta" | "dirac" | "dirac_delta" => true,
        "heaviside" | "Heaviside" | "step" | "H" | "unit_step" => false,
        _ => return None,
    };
    let p = UniPoly::from_expr(arg, x)?;
    if p.degree() != 1 || p.coeffs[1] != Rational::from_int(1) {
        return None;
    }
    let (coeffs, rest) = extract_linear_const_coeff_symbolic(lhs, y, x, n)?;
    if !matches!(rest, Expr::Num(0.)) {
        return None;
    }
    let delay = -p.coeffs[0].to_f64();
    if ics.iter().any(|&(t, _, _)| t >= delay) {
        return None;
    }
    let (hom, _, constants) = solve_const_coeff_ode(&coeffs, &Expr::Num(0.), x)?;
    let mut poly = UniPoly::from_coeffs(
        coeffs
            .iter()
            .map(|&k| Rational::from_f64_exact(k))
            .collect::<Option<Vec<_>>>()?,
    );
    if !impulse {
        poly = poly.mul(&UniPoly::var())?
    }
    let s = if x == "s" { "__frequency" } else { "s" };
    let image = div(Expr::Num(1.), poly.to_expr(s));
    Some((|| {
        let response = crate::transforms::inverse_laplace(&image, s, x)?;
        let shifted = mul_clean(
            call("heaviside", *arg.clone()),
            substitute(&response, x, arg),
        );
        let (free, constants) = apply_ics_linear_or_general(&hom, y, x, &constants, ics)?;
        Ok(OdeSolution {
            solution: Expr::Equation(
                Box::new(Expr::Var(y.into())),
                Box::new(add_clean(free, shifted)),
            ),
            method: "Nedensel Laplace kaydırması ve homojen çözüm".into(),
            constants,
            is_implicit: false,
            alternatives: Vec::new(),
        })
    })())
}
