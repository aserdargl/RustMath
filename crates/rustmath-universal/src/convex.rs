//! Exact certificates for quadratic programs and polynomial global minima.
//! Floating-point values only suggest the active set. All certificate
//! equations, signs, feasibility and the objective are recomputed over Q.
use super::*;
use rm::{Rational as R, poly::MultiPoly};
type Row = Vec<R>;
#[derive(Debug, Serialize)]
pub struct GlobalCertificate {
    pub method: &'static str,
    pub point: BTreeMap<String, String>,
    pub minimum: String,
    pub active: Vec<String>,
    pub multipliers: Vec<String>,
    pub hessian_pivots: Vec<String>,
}
struct Quad {
    h: Vec<Row>,
    g: Row,
    c: R,
}
fn int(x: i128) -> R {
    R::from_int(x)
}
fn polynomial(e: &Expr, vars: &[String]) -> Option<Quad> {
    // Accept only integer literal arithmetic and divisions by constants.
    fn safe(e: &Expr) -> bool {
        use Expr::*;
        match e {
            Num(x) => x.fract() == 0. && x.abs() < 9007199254740992.,
            Var(_) => true,
            Add(a, b) | Sub(a, b) | Mul(a, b) => safe(a) && safe(b),
            Neg(x) => safe(x),
            Div(a, b) => safe(a) && safe(b) && names(b).is_empty(),
            Pow(a, b) => safe(a) && matches!(b.as_ref(),Num(n) if *n==1.||*n==2.),
            _ => false,
        }
    }
    if !safe(e) {
        return None;
    }
    let n = vars.len();
    let mut p = Quad {
        h: vec![vec![int(0); n]; n],
        g: vec![int(0); n],
        c: int(0),
    };
    for (mon, k) in MultiPoly::from_expr(e)?.terms {
        let mut ix = vec![];
        for (key, power) in mon {
            if power > 2 {
                return None;
            }
            let i = vars.iter().position(|s| *s == key)?;
            ix.extend(std::iter::repeat_n(i, power as usize));
        }
        match ix.as_slice() {
            [] => p.c = k,
            &[i] => p.g[i] = k,
            &[i, j] if i == j => p.h[i][i] = (int(2) * k)?,
            &[i, j] => {
                p.h[i][j] = k;
                p.h[j][i] = k;
            }
            _ => return None,
        }
    }
    Some(p)
}
fn dot(x: &[R], y: &[R]) -> Option<R> {
    x.iter().zip(y).try_fold(int(0), |s, (&a, &b)| s + (a * b)?)
}
// Schur complements. A zero pivot is allowed only on a zero row.
fn psd(mut h: Vec<Row>) -> Option<Row> {
    let mut pivots = vec![];
    for i in 0..h.len() {
        let p = h[i][i];
        if p < int(0) {
            return None;
        }
        pivots.push(p);
        if p.is_zero() {
            if h[i][i..].iter().any(|x| !x.is_zero()) {
                return None;
            }
            continue;
        }
        for j in i + 1..h.len() {
            let k = (h[j][i] / p)?;
            for r in i + 1..h.len() {
                h[j][r] = (h[j][r] - (k * h[i][r])?)?;
            }
        }
    }
    Some(pivots)
}
fn solve(mut rows: Vec<Row>) -> Option<Row> {
    let n = rows.len();
    for j in 0..n {
        let i = (j..n).find(|&i| !rows[i][j].is_zero())?;
        rows.swap(i, j);
        let p = rows[j][j];
        for x in &mut rows[j][j..] {
            *x = (*x / p)?;
        }
        for i in 0..n {
            if i == j {
                continue;
            }
            let k = rows[i][j];
            for r in j..=n {
                rows[i][r] = (rows[i][r] - (k * rows[j][r])?)?;
            }
        }
    }
    Some(rows.into_iter().map(|row| row[n]).collect())
}
fn constraint(s: &str, vars: &[String]) -> Option<(Row, R, bool, String)> {
    for op in ["<=", ">=", "≤", "≥", "==", "="] {
        if let Some((l, r)) = s.split_once(op) {
            let (l, r) = if matches!(op, ">=" | "≥") {
                (r, l)
            } else {
                (l, r)
            };
            let e = Expr::Sub(
                Box::new(parse(l.trim()).ok()?),
                Box::new(parse(r.trim()).ok()?),
            );
            let poly = polynomial(&e, vars)?;
            if poly.h.iter().flatten().any(|x| !x.is_zero()) {
                return None;
            }
            return Some((poly.g, -poly.c, matches!(op, "=" | "=="), s.into()));
        }
    }
    None
}
pub(super) fn certify(
    q: &Request,
    e: &Expr,
    opts: &Optimization,
    near: &[f64],
) -> Option<GlobalCertificate> {
    // The expression parser stores literals as f64. Avoid certifying a
    // decimal that happened to round to an integer during parsing.
    for source in std::iter::once(&q.input).chain(&opts.constraints) {
        if source.contains('.')
            || source
                .split(|c: char| !c.is_ascii_digit())
                .any(|digits| digits.len() > 15)
            || source
                .as_bytes()
                .windows(2)
                .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
        {
            return None;
        }
    }
    let vars = &q.variables;
    let n = vars.len();
    let mut constraints = opts
        .constraints
        .iter()
        .map(|s| constraint(s, vars))
        .collect::<Option<Vec<_>>>()?;
    for (i, [l, h]) in opts.bounds.iter().enumerate() {
        for (sign, b) in [(-1, -*l), (1, *h)] {
            let mut row = vec![int(0); n];
            row[i] = int(sign);
            constraints.push((
                row,
                R::from_f64_exact(b)?,
                false,
                format!("{sign}*{} <= {b}", vars[i]),
            ));
        }
    }
    let Some(p) = polynomial(e, vars) else {
        let (x, minimum, method) = nonconvex(e, vars, near)?;
        for (g, b, eq, _) in &constraints {
            let value = dot(g, &x)?;
            if value > *b || (*eq && value != *b) {
                return None;
            }
        }
        return Some(GlobalCertificate {
            method,
            point: vars
                .iter()
                .cloned()
                .zip(x.iter().map(ToString::to_string))
                .collect(),
            minimum: minimum.to_string(),
            active: vec![],
            multipliers: vec![],
            hessian_pivots: vec![],
        });
    };
    let pivots = psd(p.h.clone())?;
    let active: Vec<_> = constraints
        .iter()
        .filter(|(g, b, eq, _)| {
            let value = g.iter().zip(near).map(|(v, t)| v.to_f64() * t).sum::<f64>();
            *eq || (value - b.to_f64()).abs() <= 1e-5 * (1. + b.to_f64().abs())
        })
        .collect();
    kkt(vars, &p, &pivots, &constraints, active)
}
type Constraint = (Row, R, bool, String);
fn kkt(
    vars: &[String],
    p: &Quad,
    pivots: &[R],
    constraints: &[Constraint],
    active: Vec<&Constraint>,
) -> Option<GlobalCertificate> {
    let n = vars.len();
    let m = active.len();
    if m > n {
        return None;
    }
    let mut matrix = vec![];
    for i in 0..n {
        let mut row = p.h[i].clone();
        row.extend(active.iter().map(|c| c.0[i]));
        row.push(-p.g[i]);
        matrix.push(row);
    }
    for (g, b, _, _) in &active {
        let mut row = g.clone();
        row.resize(n + m, int(0));
        row.push(*b);
        matrix.push(row);
    }
    let solution = solve(matrix)?;
    let (x, lambda) = solution.split_at(n);
    for (g, b, eq, _) in constraints {
        let y = dot(g, x)?;
        if y > *b || *eq && y != *b {
            return None;
        }
    }
    for ((g, b, eq, _), &l) in active.iter().zip(lambda) {
        if !eq && l < int(0) || dot(g, x)? != *b {
            return None;
        }
    }
    let hx = p.h.iter().map(|row| dot(row, x)).collect::<Option<Row>>()?;
    for i in 0..n {
        let mut gradient = (hx[i] + p.g[i])?;
        for (c, &l) in active.iter().zip(lambda) {
            gradient = (gradient + (c.0[i] * l)?)?;
        }
        if !gradient.is_zero() {
            return None;
        }
    }
    let minimum = ((p.c + dot(&p.g, x)?)? + (dot(&hx, x)? / int(2))?)?;
    Some(GlobalCertificate {
        method: "convex_kkt",
        minimum: minimum.to_string(),
        point: vars
            .iter()
            .cloned()
            .zip(x.iter().map(ToString::to_string))
            .collect(),
        active: active.iter().map(|c| c.3.clone()).collect(),
        multipliers: lambda.iter().map(ToString::to_string).collect(),
        hessian_pivots: pivots.iter().map(ToString::to_string).collect(),
    })
}

/// Exhaust the small active sets. All primal constraints (including
/// equalities not selected in a redundant system) are checked by kkt.
pub(super) fn program(
    src: &str,
    vars: &[String],
    cons: &str,
    linear: bool,
) -> Option<GlobalCertificate> {
    for s in [src, cons] {
        if s.contains('.')
            || s.split(|c: char| !c.is_ascii_digit()).any(|s| s.len() > 15)
            || s.as_bytes()
                .windows(2)
                .any(|w| w[0].is_ascii_digit() && matches!(w[1], b'e' | b'E'))
        {
            return None;
        }
    }
    let p = polynomial(&parse(src).ok()?, vars)?;
    if linear && p.h.iter().flatten().any(|v| !v.is_zero()) {
        return None;
    }
    let pivots = psd(p.h.clone())?;
    let constraints = if cons == "-" {
        vec![]
    } else {
        cons.split(';')
            .map(|s| constraint(s, vars))
            .collect::<Option<Vec<_>>>()?
    };
    if constraints.len() > 14 || vars.len() > 6 {
        return None;
    }
    for mask in 0usize..(1 << constraints.len()) {
        rm::limits::tick();
        let count = mask.count_ones() as usize;
        if count > vars.len() || linear && count < vars.len() {
            continue;
        }
        let active = constraints
            .iter()
            .enumerate()
            .filter_map(|(i, c)| (mask & (1 << i) != 0).then_some(c))
            .collect();
        if let Some(proof) = kkt(vars, &p, &pivots, &constraints, active) {
            return Some(proof);
        }
    }
    None
}
// A real polynomial with positive leading coefficient and even degree is
// nonnegative iff none of its odd-multiplicity factors has a real root.
// Yun's successive gcds separate multiplicities. Sturm variations at
// negative and positive infinity depend only on degree and leading sign.
fn nonnegative(p: &rm::poly::UniPoly) -> Option<bool> {
    if p.is_zero() {
        return Some(true);
    }
    if !p.degree().is_multiple_of(2) || p.leading_coeff() < int(0) {
        return Some(false);
    }
    let mut common = p.gcd(&p.derivative()?)?;
    let mut rest = p.div_rem(&common)?.0;
    for i in 1..=p.degree() {
        if rest.degree() == 0 {
            break;
        }
        let next = rest.gcd(&common)?;
        let factor = rest.div_rem(&next)?.0;
        if i % 2 == 1 && factor.degree() > 0 {
            let (mut a, mut b) = (factor.clone(), factor.derivative()?);
            let mut variations = [0, 0];
            let signs = |f: &rm::poly::UniPoly| {
                let positive = f.leading_coeff() > int(0);
                [positive ^ (f.degree() % 2 == 1), positive]
            };
            while !b.is_zero() {
                for (j, (s, t)) in signs(&a).into_iter().zip(signs(&b)).enumerate() {
                    variations[j] += usize::from(s != t);
                }
                let r = a.div_rem(&b)?.1.scale(int(-1))?;
                (a, b) = (b, r);
            }
            if variations[0] != variations[1] {
                return Some(false);
            }
        }
        common = common.div_rem(&next)?.0;
        rest = next;
    }
    Some(rest.degree() == 0)
}

fn nonconvex(e: &Expr, vars: &[String], near: &[f64]) -> Option<(Row, R, &'static str)> {
    use rm::poly::UniPoly;
    // Reconstruct small rational candidates only. The exact checks below
    // do not rely on the rounding tolerance.
    let x = near
        .iter()
        .map(|&v| {
            if !v.is_finite() || v.abs() > 1e10 {
                return None;
            }
            (1..=1024).find_map(|d| {
                let t = v * d as f64;
                if (t - t.round()).abs() > 1e-5 * d as f64 {
                    return None;
                }
                R::new(t.round() as i128, d)
            })
        })
        .collect::<Option<Row>>()?;
    let env = vars.iter().cloned().zip(x.iter().copied()).collect();
    let minimum = rm::eval_exact_rational(e, &env)?;
    fn squares(e: &Expr) -> bool {
        match e {
            Expr::Add(x, y) | Expr::Mul(x, y) => squares(x) && squares(y),
            Expr::Pow(_, n) => matches!(n.as_ref(),Expr::Num(k) if *k>=2. && *k<=24. && k%2.==0.),
            Expr::Num(k) => *k >= 0.,
            _ => false,
        }
    }
    if minimum.is_zero() && squares(e) && MultiPoly::from_expr(e).is_some() {
        return Some((x, minimum, "nonnegative_powers"));
    }
    if vars.len() > 1 {
        // For f = c + sum p_i(x_i), certify each gap independently.
        let mut parts = vec![vec![int(0); 25]; vars.len()];
        for (mon, coefficient) in MultiPoly::from_expr(e)?.terms {
            if mon.is_empty() {
                continue;
            }
            if mon.len() != 1 {
                return None;
            }
            let (name, power) = mon.into_iter().next()?;
            let i = vars.iter().position(|v| v == &name)?;
            *parts[i].get_mut(power as usize)? = coefficient;
        }
        for (coeffs, &at) in parts.into_iter().zip(&x) {
            let p = UniPoly::from_coeffs(coeffs);
            if !nonnegative(&p.sub(&UniPoly::constant(p.eval_rational(at)?))?)? {
                return None;
            }
        }
        return Some((x, minimum, "separable_sturm"));
    }
    let p = UniPoly::from_expr(e, &vars[0])?;
    if p.degree() > 24 || !nonnegative(&p.sub(&UniPoly::constant(minimum))?)? {
        return None;
    }
    Some((x, minimum, "sturm_sign"))
}
