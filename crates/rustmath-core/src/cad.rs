//! Systems of polynomial inequalities: cylindrical decomposition of the plane, and
//! Fourier–Motzkin elimination for linear systems in more unknowns.
use std::collections::{BTreeSet, HashMap};

use crate::build::{add, div, free_vars, mul, n, neg, pow, sub, v};
use crate::canonical::factors;
use crate::cas::{CmpOp, Expr, eval, expr_to_latex, simplify};
use crate::poly::{Monomial, MultiPoly, UniPoly, rational_to_expr};
use crate::rational::Rational;
use crate::solve_exact::{Value, real_roots};

struct Constraint {
    /// `poly op 0`
    poly: MultiPoly,
    op: CmpOp,
}

fn constraint(e: &Expr) -> Result<Constraint, String> {
    let (l, op, r) = match e {
        Expr::Compare(l, op, r) => (l, *op, r),
        Expr::Equation(l, r) => (l, CmpOp::Eq, r),
        _ => return Err("Sistemin her satırı bir eşitsizlik veya denklem olmalı".into()),
    };
    let poly = MultiPoly::from_expr(&simplify(&sub((**l).clone(), (**r).clone())))
        .ok_or("Eşitsizlik sistemleri yalnızca kesirli katsayılı polinomlar için çözülür")?;
    Ok(Constraint { poly, op })
}

/// Solve a system of inequalities; the unknowns are taken in alphabetical order.
pub fn solve_inequalities(system: &[Expr]) -> Result<String, String> {
    let list: Vec<Constraint> = system.iter().map(constraint).collect::<Result<_, _>>()?;
    let names: Vec<String> = system.iter().flat_map(free_vars).collect::<BTreeSet<_>>().into_iter().collect();
    match &names[..] {
        [] => Err("Sistemde bilinmeyen yok".into()),
        [x] => plane(&list, x, "").ok_or_else(|| "Sistem çözülemedi".into()),
        [x, y] => plane(&list, x, y).ok_or_else(|| "Sistem çözülemedi (ara polinomlar çok büyüdü)".into()),
        _ if list.iter().all(|c| c.poly.terms.keys().all(|m| m.values().sum::<u32>() <= 1)) => linear(&list, &names),
        _ => Err("Üç veya daha çok bilinmeyenli sistemlerde yalnızca doğrusal eşitsizlikler desteklenir".into()),
    }
}

fn holds(op: CmpOp, value: f64, tolerance: f64) -> bool {
    let sign = if value.abs() <= tolerance { 0.0 } else { value };
    match op {
        CmpOp::Lt => sign < 0.0,
        CmpOp::Le => sign <= 0.0,
        CmpOp::Gt => sign > 0.0,
        CmpOp::Ge => sign >= 0.0,
        CmpOp::Eq => sign == 0.0,
        CmpOp::Ne => sign != 0.0,
    }
}

// --- the plane ------------------------------------------------------------------------------

/// Coefficients in `y`, each a polynomial in `x`.
type InY = Vec<UniPoly>;

fn in_y(p: &MultiPoly, x: &str, y: &str) -> InY {
    let mut out: Vec<Vec<Rational>> = Vec::new();
    for (m, c) in &p.terms {
        let degree = |name: &str| m.get(name).copied().unwrap_or(0) as usize;
        let (i, j) = (degree(x), degree(y));
        if out.len() <= j {
            out.resize(j + 1, Vec::new());
        }
        if out[j].len() <= i {
            out[j].resize(i + 1, Rational::from_int(0));
        }
        out[j][i] = *c;
    }
    out.into_iter().map(UniPoly::from_coeffs).collect()
}

/// Resultant in `y` by fraction-free elimination on the Sylvester matrix.
fn resultant(a: &InY, b: &InY) -> Option<UniPoly> {
    let (m, k) = (a.len() - 1, b.len() - 1);
    let size = m + k;
    if size == 0 {
        return Some(UniPoly::constant(Rational::from_int(1)));
    }
    let mut rows = vec![vec![UniPoly::zero(); size]; size];
    for (i, row) in rows.iter_mut().enumerate() {
        let (p, shift) = if i < k { (a, i) } else { (b, i - k) };
        for (j, c) in p.iter().rev().enumerate() {
            row[shift + j] = c.clone();
        }
    }
    let mut previous = UniPoly::constant(Rational::from_int(1));
    for c in 0..size - 1 {
        let pivot = (c..size).find(|&r| !rows[r][c].is_zero());
        let Some(pivot) = pivot else { return Some(UniPoly::zero()) };
        rows.swap(c, pivot);
        for r in c + 1..size {
            for j in c + 1..size {
                let cross = rows[c][c].mul(&rows[r][j])?.sub(&rows[r][c].mul(&rows[c][j])?)?;
                rows[r][j] = cross.div_rem(&previous)?.0;
            }
            rows[r][c] = UniPoly::zero();
        }
        previous = rows[c][c].clone();
    }
    Some(rows[size - 1][size - 1].clone())
}

/// One bound of a cell in `y`: a branch of a curve, or infinite.
#[derive(Clone)]
struct Bound {
    value: f64,
    /// The branch as a function of `x`, its LaTeX form, and whether it is an expression.
    curve: Option<(usize, usize)>,
}

#[derive(Clone)]
struct Cell {
    low: Bound,
    high: Bound,
    low_closed: bool,
    high_closed: bool,
}

struct Curves {
    list: Vec<InY>,
    x: String,
    y: String,
}

impl Curves {
    /// Real branches of every curve at `x`, sorted: `(value, curve, index)`.
    fn at(&self, x: f64, exact: Option<Rational>) -> Option<Vec<(f64, usize, usize)>> {
        let mut out = Vec::new();
        for (k, curve) in self.list.iter().enumerate() {
            if curve.len() < 2 {
                continue;
            }
            let roots: Vec<f64> = match exact {
                Some(q) => {
                    let p = UniPoly::from_coeffs(curve.iter().map(|c| c.eval_rational(q)).collect::<Option<_>>()?);
                    real_roots(&p).into_iter().map(|r| r.v).collect()
                }
                None => {
                    let mut c: Vec<f64> = curve.iter().map(|c| c.eval_f64(x)).collect();
                    let size = c.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
                    while c.last().is_some_and(|v| v.abs() <= 1e-9 * size) {
                        c.pop();
                    }
                    let mut r: Vec<f64> = if c.len() < 2 {
                        Vec::new()
                    } else {
                        crate::complex::polynomial_roots_complex(&c).into_iter().filter(|z| z.im.abs() < 1e-5 * (1.0 + z.re.abs())).map(|z| z.re).collect()
                    };
                    r.sort_by(f64::total_cmp);
                    r.dedup_by(|a, b| (*a - *b).abs() < 1e-5 * (1.0 + b.abs()));
                    r
                }
            };
            out.extend(roots.into_iter().enumerate().map(|(i, r)| (r, k, i)));
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        Some(out)
    }

    /// Branch `index` (from below) of curve `k` near `x` as an expression, when its degree allows.
    fn branch(&self, k: usize, index: usize, near: f64) -> Option<Expr> {
        let c: Vec<Expr> = self.list[k].iter().map(|c| c.to_expr(&self.x)).collect();
        match &c[..] {
            [c, b] => Some(simplify(&div(neg(c.clone()), b.clone()))),
            [c, b, a] => {
                let disc = sub(pow(b.clone(), n(2.0)), mul(n(4.0), mul(a.clone(), c.clone())));
                let disc = crate::poly::expand(&disc);
                let up = (index == 1) == (self.list[k][2].eval_f64(near) > 0.0);
                // b² − 4ac is divisible by 4 for even b: y = (−b/2 ± √(b²/4 − ac))/a
                let (top, root, bottom) = (neg(b.clone()), crate::build::call("sqrt", simplify(&div(disc, n(4.0)))), a.clone());
                let half = crate::poly::expand(&div(top, n(2.0)));
                let top = if up { add(half, root) } else { sub(half, root) };
                Some(simplify(&div(top, bottom)))
            }
            _ => None,
        }
    }

    fn latex(&self, k: usize, index: usize, near: f64) -> String {
        self.branch(k, index, near).map_or_else(
            || {
                let p = self.list[k].iter().enumerate().fold(n(0.0), |s, (j, c)| add(s, mul(c.to_expr(&self.x), pow(v(&self.y), n(j as f64)))));
                format!("\\operatorname{{kök}}_{{{}}}\\left({} = 0\\right)", index + 1, expr_to_latex(&simplify(&p)))
            },
            |e| expr_to_latex(&e),
        )
    }
}

fn cells(list: &[Constraint], curves: &Curves, x: f64, exact: Option<Rational>) -> Option<Vec<Cell>> {
    let branches = curves.at(x, exact)?;
    let truth = |y: f64, on: bool| {
        let env = HashMap::from([(curves.x.clone(), x), (curves.y.clone(), y)]);
        list.iter().all(|c| {
            let value = c.poly.terms.iter().map(|(m, k)| (k.to_f64(), m.iter().map(|(name, d)| env.get(name).copied().unwrap_or(0.0).powi(*d as i32)).product::<f64>())).map(|(k, p)| k * p);
            let (sum, size) = value.fold((0.0, 0.0), |(s, m): (f64, f64), t| (s + t, m + t.abs()));
            let loose = if on { if exact.is_some() { 1e-9 } else { 1e-6 } } else { 1e-13 };
            holds(c.op, sum, loose * (1.0 + size))
        })
    };
    if curves.y.is_empty() {
        let free = Bound { value: 0.0, curve: None };
        return Some(if truth(0.0, exact.is_none()) { vec![Cell { low: free.clone(), high: free, low_closed: false, high_closed: false }] } else { Vec::new() });
    }
    let mut levels: Vec<Bound> = Vec::new();
    for (value, k, i) in branches {
        if levels.last().is_none_or(|b| (b.value - value).abs() > 1e-6 * (1.0 + value.abs())) {
            levels.push(Bound { value, curve: Some((k, i)) });
        }
    }
    let infinite = |s: f64| Bound { value: s * f64::INFINITY, curve: None };
    let mut out: Vec<Cell> = Vec::new();
    let mut open: Option<Cell> = None;
    for k in 0..=levels.len() {
        let low = if k == 0 { infinite(-1.0) } else { levels[k - 1].clone() };
        let high = levels.get(k).cloned().unwrap_or_else(|| infinite(1.0));
        let middle = match (low.value.is_finite(), high.value.is_finite()) {
            (true, true) => low.value.midpoint(high.value),
            (true, false) => low.value + 1.0 + low.value.abs(),
            (false, true) => high.value - 1.0 - high.value.abs(),
            _ => 0.0,
        };
        if truth(middle, false) {
            match &mut open {
                Some(cell) => {
                    cell.high = high.clone();
                    cell.high_closed = false;
                }
                None => open = Some(Cell { low: low.clone(), high: high.clone(), low_closed: false, high_closed: false }),
            }
        } else {
            out.extend(open.take().filter(|c| c.low.value < c.high.value || c.high_closed));
        }
        if k < levels.len() {
            if truth(high.value, true) {
                match &mut open {
                    Some(cell) => cell.high_closed = true,
                    None => open = Some(Cell { low: high.clone(), high: high.clone(), low_closed: true, high_closed: true }),
                }
            } else {
                out.extend(open.take());
            }
        }
    }
    out.extend(open);
    Some(out)
}

fn cell_latex(cell: &Cell, curves: &Curves, near: f64, fixed: Option<&Value>) -> String {
    let side = |b: &Bound| {
        let (k, i) = b.curve?;
        Some(match fixed {
            None => curves.latex(k, i, near),
            Some(_) => crate::calculus::closed_form::identify_constant(b.value, 1e-9).unwrap_or_else(|| crate::complex::format_real_precise(b.value)),
        })
    };
    let y = &curves.y;
    if y.is_empty() {
        return String::new();
    }
    let sign = |closed: bool| if closed { "\\le" } else { "<" };
    match (side(&cell.low), side(&cell.high)) {
        (Some(a), Some(_)) if cell.low.value == cell.high.value => format!("{y} = {a}"),
        (Some(a), Some(b)) => format!("{a} {} {y} {} {b}", sign(cell.low_closed), sign(cell.high_closed)),
        (Some(a), None) => format!("{y} {} {a}", if cell.low_closed { "\\ge" } else { ">" }),
        (None, Some(b)) => format!("{y} {} {b}", sign(cell.high_closed)),
        (None, None) => format!("{y} \\in \\mathbb{{R}}"),
    }
}

/// Cells of a neighbouring interval continued to `x`, with cells that shrink to a point.
fn continued(cells: &[Cell], curves: &Curves, x: f64, from: f64) -> Option<Vec<(f64, f64, bool, bool)>> {
    cells
        .iter()
        .map(|c| {
            let value = |b: &Bound| -> Option<f64> {
                let Some((k, i)) = b.curve else { return Some(b.value) };
                let e = curves.branch(k, i, from)?;
                let direct = eval(&e, &HashMap::from([(curves.x.clone(), x)])).ok();
                // √ of a rounding error below zero at the end of a branch
                direct.or_else(|| eval(&e, &HashMap::from([(curves.x.clone(), x + 1e-13 * (from - x).signum())])).ok())
            };
            Some((value(&c.low)?, value(&c.high)?, c.low_closed, c.high_closed))
        })
        .filter(|c| c.as_ref().is_none_or(|(a, b, p, q)| (b - a).abs() > 1e-6 || (*p && *q)))
        .collect()
}

fn same_cells(a: &[(f64, f64, bool, bool)], b: &[Cell]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(p, c)| {
            let close = |x: f64, y: f64| x == y || (x - y).abs() < 1e-5 * (1.0 + y.abs());
            close(p.0, c.low.value) && close(p.1, c.high.value) && p.2 == c.low_closed && p.3 == c.high_closed
        })
}

struct Strip {
    low: Option<Value>,
    high: Option<Value>,
    low_closed: bool,
    high_closed: bool,
    cells: Vec<Cell>,
    sample: f64,
}

fn plane(list: &[Constraint], x: &str, y: &str) -> Option<String> {
    let mut curves: Vec<InY> = Vec::new();
    for c in list {
        for f in factors(&c.poly) {
            let p = in_y(&f, x, y);
            if !curves.contains(&p) {
                curves.push(p);
            }
        }
    }
    let mut projection: Vec<UniPoly> = Vec::new();
    for (i, p) in curves.iter().enumerate() {
        projection.extend(p.iter().filter(|c| c.degree() > 0).cloned());
        if p.len() > 2 {
            let slope: InY = p.iter().enumerate().skip(1).map(|(k, c)| c.scale(Rational::from_int(k as i128))).collect::<Option<_>>()?;
            projection.push(resultant(p, &slope)?);
        }
        for q in &curves[i + 1..] {
            if p.len() > 1 && q.len() > 1 {
                projection.push(resultant(p, q)?);
            }
        }
    }
    let mut critical: Vec<Value> = Vec::new();
    for p in projection.iter().filter(|p| !p.is_zero() && p.degree() > 0) {
        for (f, _) in crate::algebra::factor_poly(p)?.factors {
            critical.extend(real_roots(&f));
        }
    }
    critical.sort_by(|a, b| a.v.total_cmp(&b.v));
    critical.dedup_by(|a, b| (a.v - b.v).abs() < 1e-10 * (1.0 + b.v.abs()));
    let curves = Curves { list: curves, x: x.into(), y: y.into() };
    let sample = |lo: Option<&Value>, hi: Option<&Value>| -> Option<Rational> {
        let at = match (lo, hi) {
            (None, None) => 0.0,
            (Some(a), None) => a.v + 1.0,
            (None, Some(b)) => b.v - 1.0,
            (Some(a), Some(b)) => a.v.midpoint(b.v),
        };
        let gap = lo.zip(hi).map_or(1.0, |(a, b)| b.v - a.v);
        let den = (8.0 / gap).ceil().max(1.0);
        Rational::new((at * den).round() as i128, den as i128)
    };
    let mut strips: Vec<Strip> = Vec::new();
    for k in 0..=critical.len() {
        let (lo, hi) = (k.checked_sub(1).map(|i| &critical[i]), critical.get(k));
        let q = sample(lo, hi)?;
        let inside = cells(list, &curves, q.to_f64(), Some(q))?;
        let from = q.to_f64();
        let mut low_closed = false;
        // The line x = lo joins this strip, the previous one, or stands alone.
        if let Some(edge) = lo {
            let on = cells(list, &curves, edge.v, None)?;
            let joins = |cells: &[Cell], from: f64| !cells.is_empty() && continued(cells, &curves, edge.v, from).is_some_and(|c| same_cells(&c, &on));
            let right = joins(&inside, from);
            let left = strips.last().is_some_and(|s| s.high.as_ref().is_some_and(|h| h.v == edge.v) && joins(&s.cells, s.sample));
            if !on.is_empty() {
                if left && right {
                    let previous = strips.last_mut()?;
                    let same = previous.cells.len() == inside.len()
                        && previous.cells.iter().zip(&inside).all(|(a, b)| {
                            cell_latex(a, &curves, previous.sample, None) == cell_latex(b, &curves, from, None)
                        });
                    if same {
                        previous.high = hi.cloned();
                        previous.high_closed = false;
                        continue;
                    }
                    previous.high_closed = true;
                } else if left {
                    strips.last_mut()?.high_closed = true;
                } else if right {
                    low_closed = true;
                } else {
                    strips.push(Strip { low: Some(edge.clone()), high: Some(edge.clone()), low_closed: true, high_closed: true, cells: on, sample: edge.v });
                }
            }
        }
        if !inside.is_empty() {
            strips.push(Strip { low: lo.cloned(), high: hi.cloned(), low_closed, high_closed: false, cells: inside, sample: from });
        }
    }
    if strips.is_empty() {
        return Some("\\emptyset".into());
    }
    let rows: Vec<String> = strips
        .iter()
        .flat_map(|s| {
            let sign = |closed: bool| if closed { "\\le" } else { "<" };
            let single = s.low.as_ref().zip(s.high.as_ref()).filter(|(a, b)| a.v == b.v).map(|p| p.0);
            let range = match (&s.low, &s.high) {
                _ if single.is_some() => format!("{x} = {}", single.map(|v| v.latex.clone()).unwrap_or_default()),
                (Some(a), Some(b)) => format!("{} {} {x} {} {}", a.latex, sign(s.low_closed), sign(s.high_closed), b.latex),
                (Some(a), None) => format!("{x} {} {}", if s.low_closed { "\\ge" } else { ">" }, a.latex),
                (None, Some(b)) => format!("{x} {} {}", sign(s.high_closed), b.latex),
                (None, None) => format!("{x} \\in \\mathbb{{R}}"),
            };
            s.cells
                .iter()
                .map(|c| {
                    let inner = cell_latex(c, &curves, s.sample, single);
                    if inner.is_empty() { range.clone() } else { format!("{range},\\; {inner}") }
                })
                .collect::<Vec<_>>()
        })
        .collect();
    Some(rows.join(" \\;\\text{ veya }\\; "))
}

// --- linear systems -------------------------------------------------------------------------

#[derive(Clone, PartialEq)]
struct Row {
    /// `Σ a_i x_i + c`, then `> 0` or `≥ 0`.
    a: Vec<Rational>,
    c: Rational,
    strict: bool,
}

fn linear(list: &[Constraint], names: &[String]) -> Result<String, String> {
    const BIG: &str = "Doğrusal sistem çok büyüdü";
    let mut rows: Vec<Row> = Vec::new();
    for c in list {
        let read = |sign: i128, strict: bool| -> Option<Row> {
            let k = Rational::from_int(sign);
            let get = |m: &Monomial| c.poly.terms.get(m).map_or(Some(Rational::from_int(0)), |v| *v * k);
            let a = names.iter().map(|name| get(&Monomial::from([(name.clone(), 1)]))).collect::<Option<_>>()?;
            Some(Row { a, c: get(&Monomial::new())?, strict })
        };
        let signs: &[(i128, bool)] = match c.op {
            CmpOp::Gt => &[(1, true)],
            CmpOp::Ge => &[(1, false)],
            CmpOp::Lt => &[(-1, true)],
            CmpOp::Le => &[(-1, false)],
            CmpOp::Eq => &[(1, false), (-1, false)],
            CmpOp::Ne => return Err("Doğrusal sistemde ≠ desteklenmiyor".into()),
        };
        for (s, strict) in signs {
            rows.push(read(*s, *strict).ok_or(BIG)?);
        }
    }
    let mut lines = Vec::new();
    let zero = Rational::from_int(0);
    for k in (0..names.len()).rev() {
        let (with, mut rest): (Vec<Row>, Vec<Row>) = rows.into_iter().partition(|r| r.a[k] != zero);
        let (lower, upper): (Vec<Row>, Vec<Row>) = with.into_iter().partition(|r| r.a[k] > zero);
        let bound = |r: &Row| -> Option<String> {
            let mut e = rational_to_expr((-r.c / r.a[k])?);
            for (i, name) in names.iter().enumerate().take(k) {
                e = add(e, mul(rational_to_expr((-r.a[i] / r.a[k])?), v(name)));
            }
            Some(expr_to_latex(&simplify(&e)))
        };
        let side = |rows: &[Row], relation: &str| -> Option<Vec<String>> {
            rows.iter().map(|r| Some(format!("{} {}{relation} {}", names[k], if r.strict { "" } else { "\\" }, bound(r)?))).collect()
        };
        let mut parts = side(&lower, ">").ok_or(BIG)?;
        parts.extend(side(&upper, "<").ok_or(BIG)?);
        let parts: Vec<String> = parts.into_iter().map(|p| p.replace("\\>", "\\ge").replace("\\<", "\\le")).collect();
        lines.push(if parts.is_empty() { format!("{} \\in \\mathbb{{R}}", names[k]) } else { parts.join(",\\; ") });
        for l in &lower {
            for u in &upper {
                let (p, q) = (l.a[k], -u.a[k]);
                let mix = |a: Rational, b: Rational| (a * q)? + (b * p)?;
                let a = l.a.iter().zip(&u.a).map(|(a, b)| mix(*a, *b)).collect::<Option<Vec<_>>>().ok_or(BIG)?;
                let row = Row { a, c: mix(l.c, u.c).ok_or(BIG)?, strict: l.strict || u.strict };
                if !rest.contains(&row) {
                    rest.push(row);
                }
            }
        }
        if rest.len() > 2000 {
            return Err(BIG.into());
        }
        // Rows without unknowns are plain truths.
        if rest.iter().any(|r| r.a.iter().all(Rational::is_zero) && (r.c < zero || (r.strict && r.c.is_zero()))) {
            return Ok("\\emptyset".into());
        }
        rest.retain(|r| !r.a.iter().all(Rational::is_zero));
        rows = rest;
    }
    lines.reverse();
    Ok(lines.join(" \\\\ "))
}
