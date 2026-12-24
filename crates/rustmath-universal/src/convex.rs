//! Exact global minimum certificate for a convex quadratic on a polyhedron.
//! Floating-point values only suggest the active set. All certificate
//! equations, signs, feasibility and the objective are recomputed over Q.
use super::*;
use rm::{Rational as R, poly::MultiPoly};
type Row = Vec<R>;
#[derive(Debug, Serialize)]
pub struct GlobalCertificate {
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
    let p = polynomial(e, vars)?;
    let pivots = psd(p.h.clone())?;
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
    let active: Vec<_> = constraints
        .iter()
        .filter(|(g, b, eq, _)| {
            let value = g.iter().zip(near).map(|(v, t)| v.to_f64() * t).sum::<f64>();
            *eq || (value - b.to_f64()).abs() <= 1e-5 * (1. + b.to_f64().abs())
        })
        .collect();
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
    for (g, b, eq, _) in &constraints {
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
