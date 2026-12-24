//! Solution families of trigonometric equations, equations with parameters, equations with
//! absolute values, and `a e^{kx} = b x + c`.
use super::*;
use crate::build::{add, call, div, free_vars, mul, n, neg, pow, sub, v, walk};
use crate::cas::expr_to_latex;
use crate::eval_exact_rational;

const TWO_PI: f64 = 2.0 * PI;

/// A solver beyond the polynomial and single-kernel cases, with the rule it used.
pub(crate) fn solve(standard: &Expr, var: &str) -> Option<(String, &'static str)> {
    if free_vars(standard).len() > 1 {
        return parametric(standard, var).map(|r| (r, "Parametreli Çözüm"));
    }
    trigonometric(standard, var)
        .map(|r| (r, "Genel Trigonometrik Çözüm"))
        .or_else(|| absolute(standard, var).map(|r| (r, "Mutlak Değer: Parçalara Ayırma")))
        .or_else(|| exponential_linear(standard, var).map(|r| (r, "Lambert W")))
}

// --- trigonometric equations ----------------------------------------------------------------

type Fraction = (UniPoly, UniPoly);

fn int(k: i128) -> UniPoly {
    UniPoly::constant(Rational::from_int(k))
}

fn reduced(p: UniPoly, q: UniPoly) -> Option<Fraction> {
    if q.is_zero() {
        return None;
    }
    let g = p.gcd(&q)?;
    let (p, q) = (p.div_rem(&g)?.0, q.div_rem(&g)?.0);
    let lead = UniPoly::constant((Rational::from_int(1) / q.leading_coeff())?);
    Some((p.mul(&lead)?, q.mul(&lead)?))
}

/// `cos(mθ)`, `sin(mθ)` with `t = tan(θ/2)`.
fn multiple_angle(m: i128) -> Option<(Fraction, Fraction)> {
    let t = UniPoly::from_coeffs(vec![Rational::from_int(0), Rational::from_int(1)]);
    let (one_minus, two_t) = (int(1).sub(&t.mul(&t)?)?, t.mul(&int(2))?);
    let base = int(1).add(&t.mul(&t)?)?;
    let (mut c, mut s, mut d) = (int(1), int(0), int(1));
    for _ in 0..m.abs() {
        let next = c.mul(&one_minus)?.sub(&s.mul(&two_t)?)?;
        s = s.mul(&one_minus)?.add(&c.mul(&two_t)?)?;
        c = next;
        d = d.mul(&base)?;
    }
    if m < 0 {
        s = int(0).sub(&s)?;
    }
    Some(((c, d.clone()), (s, d)))
}

fn half_angle(e: &Expr, var: &str, g: Rational) -> Option<Fraction> {
    if !contains(e, var) {
        return Some((UniPoly::constant(eval_exact_rational(e, &HashMap::new())?), int(1)));
    }
    let rec = |e: &Expr| half_angle(e, var, g);
    let quotient = |a: Fraction, b: Fraction| reduced(a.0.mul(&b.1)?, a.1.mul(&b.0)?);
    match e {
        Expr::Neg(a) => rec(a).and_then(|(p, q)| Some((int(0).sub(&p)?, q))),
        Expr::Add(a, b) | Expr::Sub(a, b) => {
            let (a, b) = (rec(a)?, rec(b)?);
            let (l, r) = (a.0.mul(&b.1)?, b.0.mul(&a.1)?);
            reduced(if matches!(e, Expr::Add(..)) { l.add(&r)? } else { l.sub(&r)? }, a.1.mul(&b.1)?)
        }
        Expr::Mul(a, b) => {
            let (a, b) = (rec(a)?, rec(b)?);
            reduced(a.0.mul(&b.0)?, a.1.mul(&b.1)?)
        }
        Expr::Div(a, b) => quotient(rec(a)?, rec(b)?),
        Expr::Pow(a, k) => {
            let k = eval_exact_rational(k, &HashMap::new()).filter(|k| k.den == 1 && k.num.abs() <= 8)?.num;
            let (p, q) = rec(a)?;
            let (p, q) = (p.pow(k.unsigned_abs() as u32)?, q.pow(k.unsigned_abs() as u32)?);
            if k < 0 { reduced(q, p) } else { Some((p, q)) }
        }
        Expr::Call(f, u) => {
            let m = (linear_coeff(u, var)? / g)?;
            if m.den != 1 || m.num.abs() > 8 {
                return None;
            }
            let (c, s) = multiple_angle(m.num)?;
            let one = || (int(1), int(1));
            match f.as_str() {
                "sin" => Some(s),
                "cos" => Some(c),
                "tan" => quotient(s, c),
                "cot" => quotient(c, s),
                "sec" => quotient(one(), c),
                "csc" => quotient(one(), s),
                _ => None,
            }
        }
        _ => None,
    }
}

/// An angle in `(−π, π]`, with its exact multiple of π when it has one.
#[derive(Clone)]
struct Angle {
    v: f64,
    latex: String,
    pi: Option<Rational>,
}

impl Angle {
    fn new(v: f64, latex: impl FnOnce() -> String) -> Self {
        let mut v = v.rem_euclid(TWO_PI);
        if v > PI + 1e-12 {
            v -= TWO_PI;
        }
        // An algebraic tangent of small height that agrees to 1e-14 with a rational angle.
        let pi = [1i128, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 24, 30, 60].iter().find_map(|&d| {
            let k = (v / PI * d as f64).round();
            ((v / PI * d as f64 - k).abs() < 1e-13 * d as f64).then(|| Rational::new(k as i128, d)).flatten()
        });
        let latex = pi.map_or_else(latex, |r| pi_latex(&r));
        Angle { v, latex, pi }
    }
}

/// All `x = θ/g + 2kπ/g`, with families merged when the set of angles repeats earlier.
fn families_latex(mut angles: Vec<Angle>, g: Rational, var: &str) -> Option<String> {
    if angles.is_empty() {
        return Some("\\emptyset".into());
    }
    let gap = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(TWO_PI);
        d.min(TWO_PI - d)
    };
    let mut unique: Vec<Angle> = Vec::new();
    for a in angles.drain(..) {
        if unique.iter().all(|b| gap(a.v, b.v) > 1e-11) {
            unique.push(a);
        }
    }
    let count = unique.len();
    let fold = (1..=count).rev().find(|m| {
        count.is_multiple_of(*m)
            && unique.iter().all(|a| unique.iter().any(|b| gap(a.v + TWO_PI / *m as f64, b.v) < 1e-10))
    })?;
    unique.sort_by(|a, b| (a.pi.is_none(), a.v.abs(), a.v < 0.0).partial_cmp(&(b.pi.is_none(), b.v.abs(), b.v < 0.0)).unwrap_or(std::cmp::Ordering::Equal));
    let step = TWO_PI / fold as f64;
    let mut kept: Vec<Angle> = Vec::new();
    for a in unique {
        if kept.iter().all(|b| {
            let d = (a.v - b.v).rem_euclid(step);
            d.min(step - d) > 1e-10
        }) {
            kept.push(a);
        }
    }
    kept.sort_by(|a, b| a.v.total_cmp(&b.v));
    let k = if var == "k" { "m" } else { "k" };
    let period = kpi_latex(&((Rational::new(2, fold as i128)?) / g)?, k);
    let parts: Option<Vec<String>> = kept
        .iter()
        .map(|a| {
            let offset = match a.pi {
                Some(r) => pi_latex(&(r / g)?),
                None if g == Rational::from_int(1) => a.latex.clone(),
                None => {
                    let inverse = (Rational::from_int(1) / g)?;
                    format!("{}\\left({}\\right)", rat_latex(&inverse), a.latex)
                }
            };
            Some(if offset == "0" { format!("{var} = {period}") } else { format!("{var} = {offset} + {period}") })
        })
        .collect();
    Some(format!("{},\\quad {k}\\in\\mathbb{{Z}}", parts?.join(",\\quad ")))
}

fn trigonometric(f: &Expr, var: &str) -> Option<String> {
    let mut frequencies: Vec<Rational> = Vec::new();
    let mut linear = true;
    walk(f, &mut |e| {
        if let Expr::Call(name, u) = e
            && contains(u, var)
        {
            match linear_coeff(u, var) {
                Some(c) if matches!(name.as_str(), "sin" | "cos" | "tan" | "cot" | "sec" | "csc") => frequencies.push(c.abs().unwrap_or(c)),
                _ => linear = false,
            }
        }
    });
    if !linear || frequencies.is_empty() {
        return None;
    }
    let g = frequencies.iter().skip(1).fold(frequencies[0], |a, b| rational_gcd(a, *b));
    let value = |theta: f64| at(f, var, theta / g.to_f64());
    if let Some((p, q)) = half_angle(f, var, g) {
        if p.is_zero() {
            return None;
        }
        let mut angles: Vec<Angle> = crate::algebra::factor_poly(&p)?
            .factors
            .iter()
            .flat_map(|(factor, _)| real_roots(factor))
            .map(|t| Angle::new(2.0 * t.v.atan(), || format!("2\\arctan\\left({}\\right)", t.latex)))
            .collect();
        // t = ∞ is the angle π.
        if p.degree() < q.degree() {
            angles.push(Angle::new(PI, String::new));
        }
        // Reducing the fraction can hide a point outside the domain (tan x · cos x at π/2).
        angles.retain(|a| {
            let beside = |h: f64| value(a.v + h).is_some_and(|y| y.abs() < 1e-2);
            value(a.v).is_some_and(|y| y.abs() < 1e-6 * (1.0 + y.abs())) && beside(1e-7) && beside(-1e-7)
        });
        return families_latex(angles, g, var);
    }
    // a sin u + b cos u = c with irrational coefficients
    if frequencies.iter().any(|w| *w != g) {
        return None;
    }
    let (y0, y1, y2) = (value(0.0)?, value(PI / 2.0)?, value(PI)?);
    let (c, b) = (-0.5 * (y0 + y2), 0.5 * (y0 - y2));
    let a = y1 + c;
    if [0.3, 1.1, 2.9, 4.4].iter().any(|t| value(*t).is_none_or(|y| (a * t.sin() + b * t.cos() - c - y).abs() > 1e-10 * (1.0 + y.abs()))) {
        return None;
    }
    let r = a.hypot(b);
    if r < 1e-12 || c.abs() > r * (1.0 + 1e-13) {
        return (r >= 1e-12).then(|| "\\emptyset".into());
    }
    let (phase, turn) = (a.atan2(b), (c / r).clamp(-1.0, 1.0).acos());
    let number = |x: f64| crate::calculus::closed_form::identify_constant(x, 1e-13).unwrap_or_else(|| crate::complex::format_real_precise(x));
    let angle = |sign: f64| Angle::new(phase + sign * turn, || number(phase + sign * turn));
    families_latex(vec![angle(1.0), angle(-1.0)], g, var)
}

// --- absolute values ------------------------------------------------------------------------

fn absolute(f: &Expr, var: &str) -> Option<String> {
    let pieces = crate::calculus::formula_pieces(f, var)?;
    let mut points: Vec<Value> = Vec::new();
    let mut intervals: Vec<(Option<usize>, Option<usize>)> = Vec::new();
    let ends: Vec<(Expr, f64)> = pieces.breaks;
    for (k, piece) in pieces.formulas.iter().enumerate() {
        let (lo, hi) = (k.checked_sub(1), (k < ends.len()).then_some(k));
        let p = UniPoly::from_expr(piece, var)?;
        if p.is_zero() {
            match intervals.last_mut() {
                Some(last) if last.1 == lo && lo.is_some() => last.1 = hi,
                _ => intervals.push((lo, hi)),
            }
            continue;
        }
        points.extend(real_roots(&p).into_iter().filter(|r| {
            lo.is_none_or(|i| r.v >= ends[i].1 - 1e-12) && hi.is_none_or(|i| r.v <= ends[i].1 + 1e-12)
        }));
    }
    let edge = |i: usize| ends[i].1;
    points.retain(|p| !intervals.iter().any(|(l, h)| l.is_none_or(|i| p.v >= edge(i) - 1e-12) && h.is_none_or(|i| p.v <= edge(i) + 1e-12)));
    points.sort_by(|a, b| a.v.total_cmp(&b.v));
    points.dedup_by(|a, b| (a.v - b.v).abs() < 1e-12);
    if intervals.is_empty() {
        return Some(match points.len() {
            0 => "\\emptyset".into(),
            _ => points.iter().map(|p| format!("{var} = {}", p.latex)).collect::<Vec<_>>().join(",\\quad "),
        });
    }
    let mut parts: Vec<String> = intervals
        .iter()
        .map(|(l, h)| {
            let low = l.map_or("(-\\infty".to_string(), |i| format!("[{}", expr_to_latex(&ends[i].0)));
            let high = h.map_or("\\infty)".to_string(), |i| format!("{}]", expr_to_latex(&ends[i].0)));
            format!("{low}, {high}")
        })
        .collect();
    if !points.is_empty() {
        parts.push(format!("\\left\\{{{}\\right\\}}", points.iter().map(|p| p.latex.clone()).collect::<Vec<_>>().join(", ")));
    }
    Some(format!("{var} \\in {}", parts.join(" \\cup ")))
}

// --- a e^{kx} + b x + c = 0 -------------------------------------------------------------------

fn exponential_linear(f: &Expr, var: &str) -> Option<String> {
    let mut exponents: Vec<Expr> = Vec::new();
    walk(f, &mut |e| {
        let u = match e {
            Expr::Call(g, u) if g == "exp" => Some(u),
            Expr::Pow(b, u) if matches!(&**b, Expr::Var(b) if b == "e") => Some(u),
            _ => None,
        };
        if let Some(u) = u
            && contains(u, var)
            && !exponents.contains(u)
        {
            exponents.push((**u).clone());
        }
    });
    let [u] = &exponents[..] else { return None };
    let k = linear_coeff(u, var).filter(|k| !k.is_zero())?;
    // f = a e^{kx} + b x + c, read off at exact points and confirmed elsewhere
    let marker = "τ_exp";
    let in_t = simplify(&swap(f, u, marker));
    let zero = |e: &Expr, x: &str| crate::calculus::substitute(e, x, &n(0.0));
    let rational = |e: &Expr| eval_exact_rational(&simplify(e), &HashMap::new());
    let a = rational(&zero(&crate::differentiate(&in_t, marker).ok()?, var))?;
    let b = rational(&zero(&crate::differentiate(&in_t, var).ok()?, marker))?;
    let c = rational(&zero(&zero(&in_t, var), marker))?;
    if a.is_zero() || b.is_zero() {
        return None;
    }
    for x in [-1.3, 0.4, 1.7] {
        let model = a.to_f64() * (k.to_f64() * x).exp() + b.to_f64() * x + c.to_f64();
        if (at(f, var, x)? - model).abs() > 1e-10 * (1.0 + model.abs()) {
            return None;
        }
    }
    // x = −c/b − W(z)/k, z = (a k / b) e^{−ck/b}
    let shift = -((c / b)?);
    let exponent = (shift * k)?;
    let front = ((a * k)? / b)?;
    let z = front.to_f64() * exponent.to_f64().exp();
    let power = pow(v("e"), crate::poly::rational_to_expr(exponent));
    let argument = expr_to_latex(&match front {
        r if r == Rational::from_int(1) => simplify(&power),
        r if r == Rational::from_int(-1) => neg(simplify(&power)),
        r => simplify(&mul(crate::poly::rational_to_expr(r), power)),
    });
    let branch = |index: i64| -> Option<Value> {
        let w = crate::special::lambertw_branch(index, z).ok()?;
        let name = if index == 0 { "W_{0}".to_string() } else { "W_{-1}".to_string() };
        let term = match (Rational::from_int(1) / k)? {
            r if r == Rational::from_int(1) => format!("{name}\\left({argument}\\right)"),
            r => format!("{}\\,{name}\\left({argument}\\right)", rat_latex(&r)),
        };
        let latex = if shift.is_zero() { format!("-{term}") } else { format!("{} - {term}", rat_latex(&shift)) };
        Some(Value { v: shift.to_f64() - w / k.to_f64(), latex })
    };
    let limit = -(-1f64).exp();
    let mut roots = Vec::new();
    if (z - limit).abs() < 1e-14 {
        roots.push(Value::rational((shift + (Rational::from_int(1) / k)?)?));
    } else if z > limit {
        roots.push(branch(0)?);
        if z < 0.0 {
            roots.push(branch(-1)?);
        }
    } else {
        return Some("\\emptyset".into());
    }
    // A nonzero rational x would make e^{kx} rational, so zero is the only rational root.
    if at(f, var, 0.0) == Some(0.0) {
        for r in roots.iter_mut().filter(|r| r.v.abs() < 1e-12) {
            *r = Value::rational(Rational::from_int(0));
        }
    }
    roots.sort_by(|a, b| a.v.total_cmp(&b.v));
    Some(roots.iter().map(|r| {
        // The computed value also confirms the formula.
        if r.exact().is_some() {
            return format!("{var} = {}", r.latex);
        }
        format!("{var} = {} \\approx {}", r.latex, crate::complex::format_real_precise(r.v))
    }).collect::<Vec<_>>().join(",\\quad "))
}

fn swap(e: &Expr, u: &Expr, marker: &str) -> Expr {
    match e {
        Expr::Call(g, w) if g == "exp" && **w == *u => v(marker),
        Expr::Pow(b, w) if matches!(&**b, Expr::Var(b) if b == "e") && **w == *u => v(marker),
        _ => e.map_children(&mut |c| swap(c, u, marker)),
    }
}

// --- parameters -----------------------------------------------------------------------------

/// Coefficients of a polynomial in `var` of degree ≤ 2 whose coefficients contain parameters.
pub(super) fn symbolic_coefficients(f: &Expr, var: &str) -> Option<[Expr; 3]> {
    let zero = |e: &Expr| simplify(&crate::calculus::substitute(e, var, &n(0.0)));
    let first = simplify(&crate::differentiate(f, var).ok()?);
    let second = simplify(&crate::differentiate(&first, var).ok()?);
    if contains(&second, var) {
        return None;
    }
    let (c, b, a) = (zero(f), zero(&first), simplify(&div(second, n(2.0))));
    let rebuilt = add(add(mul(a.clone(), pow(v(var), n(2.0))), mul(b.clone(), v(var))), c.clone());
    same_function(f, &rebuilt).then_some([c, b, a])
}

/// Equality at several parameter values.
fn same_function(f: &Expr, g: &Expr) -> bool {
    let mut names = free_vars(f);
    names.extend(free_vars(g));
    let mut agreed = 0;
    for trial in 0..6 {
        let env: HashMap<String, f64> = names
            .iter()
            .enumerate()
            .map(|(i, name)| (name.clone(), 0.37 + 0.71 * (i as f64 + 1.0) * (trial as f64 + 1.0).sqrt() * if (trial + i) % 3 == 0 { -1.0 } else { 1.0 }))
            .collect();
        if let (Ok(p), Ok(q)) = (eval(f, &env), eval(g, &env)) {
            if (p - q).abs() > 1e-9 * (1.0 + p.abs().max(q.abs())) {
                return false;
            }
            agreed += 1;
        }
    }
    agreed >= 2
}

fn number(e: &Expr) -> Option<f64> {
    eval(e, &HashMap::new()).ok()
}

fn conditions(rows: Vec<(String, String)>) -> String {
    match &rows[..] {
        [(result, condition)] if condition.is_empty() => result.clone(),
        _ => {
            let rows: Vec<String> = rows.iter().map(|(r, c)| format!("{r}, & {c}")).collect();
            format!("\\begin{{cases}} {} \\end{{cases}}", rows.join(" \\\\ "))
        }
    }
}

fn joined(parts: &[String]) -> String {
    parts.iter().filter(|p| !p.is_empty()).cloned().collect::<Vec<_>>().join(",\\; ")
}

/// `e` for a condition `e = 0`, without a leading minus.
fn unsigned_latex(e: &Expr) -> String {
    match e {
        Expr::Neg(a) => expr_to_latex(a),
        e => expr_to_latex(e),
    }
}

fn linear_rows(b: &Expr, c: &Expr, var: &str, given: &str, rows: &mut Vec<(String, String)>) {
    let (bl, cl) = (unsigned_latex(b), unsigned_latex(c));
    let root = format!("{var} = {}", expr_to_latex(&simplify(&div(neg(c.clone()), b.clone()))));
    match (number(b), number(c)) {
        (Some(0.0), Some(0.0)) => rows.push((format!("{var} \\in \\mathbb{{R}}"), given.into())),
        (Some(0.0), Some(_)) => rows.push(("\\emptyset".into(), given.into())),
        (Some(0.0), None) => {
            rows.push((format!("{var} \\in \\mathbb{{R}}"), joined(&[given.into(), format!("{cl} = 0")])));
            rows.push(("\\emptyset".into(), joined(&[given.into(), format!("{cl} \\ne 0")])));
        }
        (Some(_), _) => rows.push((root, given.into())),
        (None, constant) => {
            rows.push((root, joined(&[given.into(), format!("{bl} \\ne 0")])));
            // With b = 0 the constant decides; c may depend on the same parameter.
            match constant {
                Some(0.0) => rows.push((format!("{var} \\in \\mathbb{{R}}"), joined(&[given.into(), format!("{bl} = 0")]))),
                Some(_) => rows.push(("\\emptyset".into(), joined(&[given.into(), format!("{bl} = 0")]))),
                None => {
                    rows.push((format!("{var} \\in \\mathbb{{R}}"), joined(&[given.into(), format!("{bl} = 0"), format!("{cl} = 0")])));
                    rows.push(("\\emptyset".into(), joined(&[given.into(), format!("{bl} = 0"), format!("{cl} \\ne 0")])));
                }
            }
        }
    }
}

fn discriminant(c: &Expr, b: &Expr, a: &Expr) -> Expr {
    simplify(&sub(pow(b.clone(), n(2.0)), mul(n(4.0), mul(a.clone(), c.clone()))))
}

fn quadratic_root(b: &Expr, a: &Expr, disc: &Expr, sign: &str) -> String {
    let two_a = expr_to_latex(&simplify(&mul(n(2.0), a.clone())));
    let top = if number(b) == Some(0.0) {
        format!("{}\\sqrt{{{}}}", if sign == "+" { "" } else { sign }, expr_to_latex(disc))
    } else {
        format!("{} {sign} \\sqrt{{{}}}", expr_to_latex(&simplify(&neg(b.clone()))), expr_to_latex(disc))
    };
    format!("\\frac{{{top}}}{{{two_a}}}")
}

fn parametric(f: &Expr, var: &str) -> Option<String> {
    if !contains(f, var) {
        return None;
    }
    let (numerator, denominator) = match crate::calculus::single_fraction(f) {
        Some(Expr::Div(p, q)) if contains(&q, var) => (simplify(&p), Some(*q)),
        _ => (f.clone(), None),
    };
    // `x² = a` reads best as `x = ±√a`; a division by a parameter needs the case table.
    if let Some(short) = isolate(f, var).filter(|r| !r.contains("\\ne")) {
        return Some(short);
    }
    if let Some([c, b, a]) = symbolic_coefficients(&numerator, var) {
        let mut rows = Vec::new();
        if number(&a) == Some(0.0) {
            linear_rows(&b, &c, var, "", &mut rows);
        } else {
            let disc = discriminant(&c, &b, &a);
            let d = expr_to_latex(&disc);
            let given = if number(&a).is_some() { String::new() } else { format!("{} \\ne 0", expr_to_latex(&a)) };
            let both = format!("{var} = {}", quadratic_root(&b, &a, &disc, "\\pm"));
            match number(&disc) {
                Some(x) if x >= 0.0 => rows.push((both, given.clone())),
                Some(_) => rows.push(("\\emptyset".into(), given.clone())),
                None => {
                    rows.push((both, joined(&[given.clone(), format!("{d} \\ge 0")])));
                    rows.push(("\\emptyset".into(), joined(&[given.clone(), format!("{d} < 0")])));
                }
            }
            if !given.is_empty() {
                linear_rows(&b, &c, var, &format!("{} = 0", expr_to_latex(&a)), &mut rows);
            }
        }
        let mut out = conditions(rows);
        if let Some(q) = denominator {
            out.push_str(&format!(",\\quad {} \\ne 0", expr_to_latex(&simplify(&q))));
        }
        return Some(out);
    }
    isolate(f, var)
}

/// Undo the operations around a single occurrence of `var`, collecting real conditions.
fn isolate(f: &Expr, var: &str) -> Option<String> {
    let mut count = 0;
    walk(f, &mut |e| count += usize::from(matches!(e, Expr::Var(x) if x == var)));
    if count != 1 {
        return None;
    }
    let (mut left, mut right) = (f.clone(), n(0.0));
    let mut needs: Vec<String> = Vec::new();
    let mut prefix = "";
    let mut must = |e: &Expr, relation: &str| {
        let holds = number(e).map(|x| match relation {
            "\\ne 0" => x != 0.0,
            "> 0" => x > 0.0,
            _ => x >= 0.0,
        });
        match holds {
            Some(true) => true,
            Some(false) => false,
            None => {
                needs.push(format!("{} {relation}", expr_to_latex(&simplify(e))));
                true
            }
        }
    };
    loop {
        let has = |e: &Expr| contains(e, var);
        let (next, value) = match left {
            Expr::Var(_) => break,
            // A sign in front would have to be carried through the remaining steps.
            _ if !prefix.is_empty() => return None,
            Expr::Neg(a) => (*a, neg(right)),
            Expr::Add(a, b) if has(&a) => (*a, sub(right, *b)),
            Expr::Add(a, b) => (*b, sub(right, *a)),
            Expr::Sub(a, b) if has(&a) => (*a, add(right, *b)),
            Expr::Sub(a, b) => (*b, sub(*a, right)),
            Expr::Mul(a, b) => {
                let (x, k) = if has(&a) { (a, b) } else { (b, a) };
                if !must(&k, "\\ne 0") {
                    return None;
                }
                (*x, div(right, *k))
            }
            Expr::Div(a, b) if has(&a) => {
                if !must(&b, "\\ne 0") {
                    return None;
                }
                (*a, mul(right, *b))
            }
            Expr::Div(a, b) => {
                if !must(&a, "\\ne 0") || !must(&right, "\\ne 0") {
                    return None;
                }
                (*b, div(*a, right))
            }
            Expr::Call(g, a) => match g.as_str() {
                "exp" => {
                    if !must(&right, "> 0") {
                        return Some("\\emptyset".into());
                    }
                    (*a, call("ln", right))
                }
                "ln" => (*a, pow(v("e"), right)),
                "sqrt" => {
                    if !must(&right, "\\ge 0") {
                        return Some("\\emptyset".into());
                    }
                    (*a, pow(right, n(2.0)))
                }
                "sinh" => (*a, call("arcsinh", right)),
                _ => return None,
            },
            Expr::Pow(a, k) if has(&k) => {
                if !must(&right, "> 0") {
                    return Some("\\emptyset".into());
                }
                if matches!(&*a, Expr::Var(e) if e == "e") {
                    (*k, call("ln", right))
                } else {
                    if !must(&a, "> 0") || !must(&sub((*a).clone(), n(1.0)), "\\ne 0") {
                        return None;
                    }
                    (*k, div(call("ln", right), call("ln", *a)))
                }
            }
            Expr::Pow(a, k) => {
                let k = eval_exact_rational(&k, &HashMap::new()).filter(|k| k.den == 1 && (2..=9).contains(&k.num))?.num;
                if k % 2 == 0 {
                    if !must(&right, "\\ge 0") {
                        return Some("\\emptyset".into());
                    }
                    prefix = "\\pm ";
                }
                let root = if k == 2 { call("sqrt", right) } else if k % 2 == 1 && k != 3 { return None } else if k == 3 { call("cbrt", right) } else { pow(right, div(n(1.0), n(k as f64))) };
                (*a, root)
            }
            _ => return None,
        };
        left = next;
        right = simplify(&value);
    }
    let result = format!("{var} = {prefix}{}", expr_to_latex(&right));
    Some(if needs.is_empty() { result } else { format!("{result},\\quad {}", needs.join(",\\; ")) })
}

/// `a x² + b x + c ⋚ 0` with parameters, by the signs of `a`, `b` and the discriminant.
pub(crate) fn parametric_inequality(f: &Expr, op: CmpOp, var: &str) -> Result<String, String> {
    let [c, b, a] = symbolic_coefficients(f, var)
        .ok_or("Parametreli eşitsizlik yalnızca değişkene göre en çok ikinci derece polinomlar için çözülür")?;
    let (up, strict) = match op {
        CmpOp::Gt => (true, true),
        CmpOp::Ge => (true, false),
        CmpOp::Lt => (false, true),
        CmpOp::Le => (false, false),
        _ => return Err("Eşitsizlik çözümü için <, ≤, > veya ≥ kullanın".into()),
    };
    let relation = |positive: bool| match (positive, strict) {
        (true, true) => ">",
        (true, false) => "\\ge",
        (false, true) => "<",
        (false, false) => "\\le",
    };
    let real = format!("{var} \\in \\mathbb{{R}}");
    let none = "\\emptyset".to_string();
    let mut rows = Vec::new();
    let linear = |given: &str, rows: &mut Vec<(String, String)>| {
        let root = expr_to_latex(&simplify(&div(neg(c.clone()), b.clone())));
        let (bl, cl) = (expr_to_latex(&b), expr_to_latex(&c));
        for positive in [true, false] {
            let known = number(&b).map(|b| if positive { b > 0.0 } else { b < 0.0 });
            if known == Some(false) {
                continue;
            }
            let given_b = if known.is_some() { String::new() } else { format!("{bl} {} 0", if positive { ">" } else { "<" }) };
            rows.push((format!("{var} {} {root}", relation(up == positive)), joined(&[given.into(), given_b])));
        }
        if number(&b).is_none_or(|b| b == 0.0) {
            let zero = if number(&b).is_some() { String::new() } else { format!("{bl} = 0") };
            match number(&c) {
                Some(value) => {
                    let holds = if up { value > 0.0 || (!strict && value == 0.0) } else { value < 0.0 || (!strict && value == 0.0) };
                    rows.push((if holds { real.clone() } else { none.clone() }, joined(&[given.into(), zero])));
                }
                None => {
                    let opposite = match (up, strict) {
                        (true, true) => "\\le",
                        (true, false) => "<",
                        (false, true) => "\\ge",
                        (false, false) => ">",
                    };
                    rows.push((real.clone(), joined(&[given.into(), zero.clone(), format!("{cl} {} 0", relation(up))])));
                    rows.push((none.clone(), joined(&[given.into(), zero, format!("{cl} {opposite} 0")])));
                }
            }
        }
    };
    if number(&a) == Some(0.0) {
        linear("", &mut rows);
        return Ok(conditions(rows));
    }
    let disc = discriminant(&c, &b, &a);
    let d = expr_to_latex(&disc);
    let al = expr_to_latex(&a);
    let middle = expr_to_latex(&simplify(&div(neg(b.clone()), mul(n(2.0), a.clone()))));
    for positive in [true, false] {
        let known = number(&a).map(|a| (a > 0.0) == positive);
        if known == Some(false) {
            continue;
        }
        let given = if known.is_some() { String::new() } else { format!("{al} {} 0", if positive { ">" } else { "<" }) };
        // For a < 0 the root with +√ is the smaller one.
        let (low, high) = if positive { ("-", "+") } else { ("+", "-") };
        let (low, high) = (quadratic_root(&b, &a, &disc, low), quadratic_root(&b, &a, &disc, high));
        let outside = up == positive;
        let two = if outside {
            format!("{var} {0} {low} \\;\\text{{veya}}\\; {var} {1} {high}", if strict { "<" } else { "\\le" }, if strict { ">" } else { "\\ge" })
        } else {
            let r = if strict { "<" } else { "\\le" };
            format!("{low} {r} {var} {r} {high}")
        };
        let one = match (outside, strict) {
            (true, true) => format!("{var} \\ne {middle}"),
            (true, false) => real.clone(),
            (false, true) => none.clone(),
            (false, false) => format!("{var} = {middle}"),
        };
        let zero = if outside { real.clone() } else { none.clone() };
        // `k x² − 4`: the discriminant 16k has the sign of k.
        let ratio = [disc.clone(), a.clone()].map(|e| free_vars(&e).iter().fold(e, |e, name| crate::calculus::substitute(&e, name, &n(1.37))));
        let ratio = number(&ratio[0]).zip(number(&ratio[1])).map(|(d, a)| (d / a * 1e9).round() / 1e9);
        let ratio = ratio.filter(|r| same_function(&disc, &mul(n(*r), a.clone())));
        let sign = number(&disc).or(ratio.map(|r| if positive { r } else { -r }));
        for (row, relation, applies) in [(two, ">", sign.is_none_or(|x| x > 0.0)), (one, "=", sign.is_none_or(|x| x == 0.0)), (zero, "<", sign.is_none_or(|x| x < 0.0))] {
            if applies {
                let condition = if sign.is_some() { String::new() } else { format!("{d} {relation} 0") };
                rows.push((row, joined(&[given.clone(), condition])));
            }
        }
    }
    if number(&a).is_none() {
        linear(&format!("{al} = 0"), &mut rows);
    }
    Ok(conditions(rows))
}
