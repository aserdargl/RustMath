use super::*;
fn n(i: i128) -> R {
    R::from_int(i)
}
fn unsupported() -> Fault {
    fail(Reason::UnsupportedForm, "Unsupported algebraic form")
}
fn irreducible(p: &P) -> bool {
    if !(2..=12).contains(&p.degree()) || p.coeffs.iter().any(|r| !r.is_integer()) {
        return false;
    }
    [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
        .into_iter()
        .any(|q| {
            if p.leading_coeff().num % q == 0 {
                return false;
            }
            let eisenstein = p.coeffs[0].num % (q * q) != 0
                && p.coeffs[..p.degree()].iter().all(|x| x.num % q == 0);
            eisenstein
                || p.degree() <= 3
                    && (0..q).all(|x| {
                        p.coeffs
                            .iter()
                            .rev()
                            .fold(0, |a, c| (a * x + c.num % q) % q)
                            != 0
                    })
        })
}
fn element(e: &Expr, v: &str, p: &P) -> Option<P> {
    use Expr::*;
    let get = |x: &Expr| element(x, v, p);
    let r = match e {
        Add(x, y) => get(x)?.add(&get(y)?)?,
        Sub(x, y) => get(x)?.sub(&get(y)?)?,
        Mul(x, y) => get(x)?.mul(&get(y)?)?,
        Neg(x) => get(x)?.scale(n(-1))?,
        Div(x, y) => {
            let (d, s, _) = get(y)?.extended_gcd(p)?;
            if d != P::constant(n(1)) {
                return None;
            }
            get(x)?.mul(&s)?
        }
        Pow(x, y) => {
            let k = rm::eval_exact_rational(y, &HashMap::new())?;
            if !k.is_integer() || !(0..=256).contains(&k.num) {
                return None;
            }
            let b = get(x)?;
            let mut r = P::constant(n(1));
            for _ in 0..k.num {
                r = r.mul(&b)?.div_rem(p)?.1
            }
            r
        }
        Num(_) | Var(_) => P::from_expr(e, v)?,
        _ => return None,
    };
    Some(r.div_rem(p)?.1)
}
fn det(mut m: Vec<Vec<R>>) -> Option<R> {
    let mut d = n(1);
    for i in 0..m.len() {
        let Some(k) = (i..m.len()).find(|&j| !m[j][i].is_zero()) else {
            return Some(n(0));
        };
        if k != i {
            m.swap(i, k);
            d = -d
        }
        d = (d * m[i][i])?;
        for j in i + 1..m.len() {
            let c = (m[j][i] / m[i][i])?;
            for k in i + 1..m.len() {
                m[j][k] = (m[j][k] - (c * m[i][k])?)?
            }
        }
    }
    Some(d)
}
// Coefficient minors of the truncated Sylvester matrix.
fn subresultant(f: &P, g: &P, j: usize) -> Option<P> {
    let (m, k) = (f.degree(), g.degree());
    let size = m + k - 2 * j;
    let mut rows = vec![];
    for (p, count) in [(f, k - j), (g, m - j)] {
        for shift in 0..count {
            let mut row = vec![n(0); size + j];
            for (i, &c) in p.coeffs.iter().rev().enumerate() {
                row[shift + i] = c
            }
            rows.push(row)
        }
    }
    let mut cs = vec![];
    for i in 0..=j {
        rm::limits::tick();
        let matrix = rows
            .iter()
            .map(|r| {
                let mut v = r[..size - 1].to_vec();
                v.push(r[size - 1 + j - i]);
                v
            })
            .collect();
        cs.push(det(matrix)?);
    }
    Some(P::from_coeffs(cs))
}
pub(super) fn command(args: &[&str], a: &mut Answer) -> Run {
    match *args {
        ["factor", s] => {
            let e = exact_input(s)?;
            plan::check_power_budget(&e)?;
            sparse::factor(M::from_expr(&e).ok_or_else(unsupported)?, a)
        }
        ["field", s, v] | ["field", s, v, _] => {
            let p = polynomial(s, v)?.monic().ok_or_else(unsupported)?;
            if !irreducible(&p) {
                return Err(unsupported());
            }
            let mut basis = vec![];
            for i in 0..p.degree() {
                basis.push(tex(&P::var().pow(i as u32).ok_or_else(limit)?.to_expr(v)))
            }
            a.components.push(basis);
            a.condition(format!("{} = 0", tex(&p.to_expr(v))));
            if let Some(expr) = args.get(3) {
                let e = exact_input(expr)?;
                let y = element(&e, v, &p).ok_or_else(unsupported)?;
                a.components
                    .push(y.coeffs.iter().map(ToString::to_string).collect());
                a.success(tex(&y.to_expr(v)), Evidence::Exact)
            } else {
                a.success(format!("Q[{v}]/({})", tex(&p.to_expr(v))), Evidence::Exact)
            }
            Ok(())
        }
        [op @ ("resultant" | "subresultants"), s, t, v] => {
            let (f, g) = (polynomial(s, v)?, polynomial(t, v)?);
            if f.is_zero()
                || g.is_zero()
                || f.degree() + g.degree() > 20
                || f.degree() + g.degree() == 0
            {
                return Err(unsupported());
            }
            let count = if op == "resultant" {
                1
            } else {
                f.degree().min(g.degree()).max(1)
            };
            for j in 0..count {
                let r = subresultant(&f, &g, j).ok_or_else(limit)?;
                a.components.push(vec![j.to_string(), tex(&r.to_expr(v))])
            }
            a.success(
                a.components
                    .iter()
                    .map(|r| r[1].clone())
                    .collect::<Vec<_>>()
                    .join("; "),
                Evidence::Exact,
            );
            Ok(())
        }
        _ => projection::command(args, a),
    }
}
