use super::*;
const ZERO: R = R { num: 0, den: 1 };
type Jet = [[R; 4]; 4];
// Exact coefficients through degree three in each translated variable.
// The final flag records whether x=x0 is an equilibrium for every p.
fn jet(s: &str, v: &str, x: R, y: R) -> Run<(Jet, bool)> {
    let p = polynomial(s, v)?;
    let mut coeff = [[ZERO; 4]; 4];
    let mut branch = [ZERO; 17];
    let choose = |n: u32, k: u32| {
        R::from_int((0..k).fold(1i128, |c, i| c * (n - i) as i128 / (i + 1) as i128))
    };
    for (m, c) in p.terms {
        let a = *m.get("x").unwrap_or(&0);
        let b = *m.get(v).unwrap_or(&0);
        if a > 16 || b > 16 {
            return Err(limit());
        }
        let shift =
            |k: u32, i: usize, u: R| choose(k, i as u32) * u.pow_i32(k as i32 - i as i32)?;
        let r = &mut branch[b as usize];
        *r = (|| *r + (c * x.pow_i32(a as i32)?)?)().ok_or_else(limit)?;
        for (i, row) in coeff.iter_mut().enumerate().take(a as usize + 1) {
            for (j, d) in row.iter_mut().enumerate().take(b as usize + 1) {
                *d = (|| *d + ((c * shift(a, i, x)?)? * shift(b, j, y)?)?)().ok_or_else(limit)?;
            }
        }
    }
    Ok((coeff, branch.iter().all(|v| v.is_zero())))
}
pub(super) fn bifurcation(args: &[&str], out: &mut Answer) -> Run {
    let &[s, x, p] = args else {
        return Err(syntax());
    };
    let (c, branch) = jet(s, "p", rational(x)?, rational(p)?)?;
    if c[0][0] != ZERO || c[1][0] != ZERO {
        return Err(domain());
    }
    let kind = if c[0][1] != ZERO && c[2][0] != ZERO {
        "saddle-node"
    } else if branch && c[1][1] != ZERO && c[2][0] != ZERO {
        "transcritical"
    } else if branch && c[1][1] != ZERO && c[2][0] == ZERO && c[3][0] != ZERO {
        if c[3][0] < ZERO {
            "supercritical pitchfork"
        } else {
            "subcritical pitchfork"
        }
    } else {
        return Err(fail(
            Reason::UnsupportedForm,
            "Yozlaşmış veya desteklenmeyen çatallanma",
        ));
    };
    out.step(format!(
        "x={x}, p={p} için f=f_x=0 ve tam rasyonel Taylor katsayıları"
    ));
    for (i, j) in [(0, 1), (2, 0), (1, 1), (3, 0)] {
        out.components
            .push(vec![i.to_string(), j.to_string(), c[i][j].to_string()])
    }
    out.success(kind.into(), Evidence::Exact);
    Ok(())
}
pub(super) fn phase(args: &[&str], out: &mut Answer) -> Run {
    let &[f, g, x, y, x0, y0, end] = args else {
        return Err(syntax());
    };
    let (x, y) = (rational(x)?, rational(y)?);
    let (a, _) = jet(f, "y", x, y)?;
    let (b, _) = jet(g, "y", x, y)?;
    if a[0][0] != ZERO || b[0][0] != ZERO {
        return Err(domain());
    }
    let trace = (a[1][0] + b[0][1]).ok_or_else(limit)?;
    let det = (|| (a[1][0] * b[0][1])? - (a[0][1] * b[1][0])?)().ok_or_else(limit)?;
    let disc = (|| (trace * trace)? - (R::from_int(4) * det)?)().ok_or_else(limit)?;
    let kind = if det < ZERO {
        "saddle"
    } else if det == ZERO || trace == ZERO {
        "nonhyperbolic"
    } else {
        match (trace < ZERO, disc < ZERO) {
            (true, true) => "stable focus",
            (false, true) => "unstable focus",
            (true, false) => "stable node",
            (false, false) => "unstable node",
        }
    };
    let f = expr(f, &["x", "y"])?;
    let g = expr(g, &["x", "y"])?;
    let end = num(end)?;
    if end <= 0. {
        return Err(domain());
    }
    let rhs = |_: f64, u: &[f64]| {
        let env = [("x", u[0]), ("y", u[1])];
        vec![
            val(&f, &env).unwrap_or(f64::NAN),
            val(&g, &env).unwrap_or(f64::NAN),
        ]
    };
    let sol = rm::solve_ode_rk45(rhs, 0., end, &[num(x0)?, num(y0)?], 1e-7, 1e-10, 4096)
        .map_err(|_| failed())?;
    let rows = sol
        .ts
        .into_iter()
        .zip(sol.ys)
        .map(|(t, u)| vec![t, u[0], u[1]])
        .collect();
    out.step(format!(
        "({x},{y}) dengesinde iz={trace}, determinant={det}, diskriminant={disc}"
    ));
    table(
        out,
        &["t", "x", "y"],
        rows,
        "Yerel doğrusallaştırma ve RK45 faz yörüngesi",
    )?;
    out.result = format!("{kind}, {}", out.result);
    Ok(())
}

// Along the initial velocity v, test F(z0+v*u)=v*(1+b*u+c*u²)
// identically. This includes conserved transfer systems off the origin.
pub(super) fn affine(args: &[&str], out: &mut Answer) -> Run {
    let &[f, g, x, y] = args else {
        return Err(syntax());
    };
    let (x, y) = (rational(x)?, rational(y)?);
    let mut jets = vec![];
    for s in [f, g] {
        if polynomial(s, "y")?
            .terms
            .keys()
            .any(|m| m.values().copied().map(u64::from).sum::<u64>() > 2)
        {
            return Err(limit());
        }
        jets.push(jet(s, "y", x, y)?.0)
    }
    let (h, k) = (jets[0][0][0], jets[1][0][0]);
    let unsupported = || {
        fail(
            Reason::UnsupportedForm,
            "Başlangıç hızının doğrusu değişmez değil",
        )
    };
    let mut pair = None;
    for (d, v) in jets.iter().zip([h, k]) {
        let l = (|| (h * d[1][0])? + (k * d[0][1])?)().ok_or_else(limit)?;
        let q = (|| (((h * h)? * d[2][0])? + ((h * k)? * d[1][1])?)? + ((k * k)? * d[0][2])?)()
            .ok_or_else(limit)?;
        if v == ZERO {
            if l != ZERO || q != ZERO {
                return Err(unsupported());
            }
        } else {
            let p = ((l / v).ok_or_else(limit)?, (q / v).ok_or_else(limit)?);
            if pair.is_some_and(|other| other != p) {
                return Err(unsupported());
            }
            pair = Some(p)
        }
    }
    let (b, c) = pair.unwrap_or((ZERO, ZERO));
    let disc = (|| (b * b)? - (R::from_int(4) * c)?)().ok_or_else(limit)?;
    let u = if pair.is_none() {
        "0".into()
    } else if disc == ZERO {
        out.condition(format!("2-({b})*t > 0"));
        format!("2*t/(2-({b})*t)")
    } else if disc > ZERO {
        let r = format!("sqrt({disc})");
        let den = format!("({r}-({b}))*exp({r}*t)+{r}+({b})");
        out.condition(format!("{den} > 0"));
        format!("2*(exp({r}*t)-1)/({den})")
    } else {
        let r = format!("sqrt({})", -disc);
        out.condition(format!("-pi/2 < {r}*t/2+atan(({b})/{r}) < pi/2"));
        format!("2*sin({r}*t/2)/({r}*cos({r}*t/2)-({b})*sin({r}*t/2))")
    };
    out.variable = "t".into();
    out.variables = vec!["x".into(), "y".into()];
    out.components = vec![
        vec![format!("({x})+({h})*({u})")],
        vec![format!("({y})+({k})*({u})")],
    ];
    out.step(format!(
        "Başlangıç hızı ({h},{k}), u'=1+({b})u+({c})u², u(0)=0"
    ));
    out.form = Some(SolutionForm::Closed);
    out.success(
        format!("x={}, y={}", out.components[0][0], out.components[1][0]),
        Evidence::Exact,
    );
    Ok(())
}
