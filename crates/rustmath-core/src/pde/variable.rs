//! Variable coefficient PDEs. Keep exact separation and point estimates disjoint.
use super::*;
use crate::calculus::{products, substitute_many};
use crate::cas::expr_to_latex as latex;

mod characteristics;
mod evolution;
mod geometry;
mod numeric;
mod point;
mod separation;
mod verify;
pub(super) use characteristics::transport;
pub use numeric::PdeEstimate;
pub use point::pdsolve_at;
pub(crate) use separation::special;
use verify::*;

type Env = HashMap<String, f64>;
type Answer = Result<PdeSolution, String>;
const UNSUPPORTED: &str =
    "Bu katsayılar ve koşullar için doğrulanmış kapalı çözüm yok. Düzenli aralıkta sayısal değer için bir nokta verin (--at \"x=0.3,t=0.1\" veya pdsolve_at).";
const DATA: &str = "Başlangıç ve sınır koşulları eksik, yinelenmiş veya uyumsuz.";
const DOMAIN: &str = "Katsayıların veya verinin tanım kümesi doğrulanamadı.";
fn sq(x: Expr) -> Expr {
    pow(x, num(2.))
}
fn diff(e: &Expr, x: &str) -> Result<Expr, String> {
    differentiate(e, x).map(|d| simplify(&d))
}
fn at(e: &Expr, x: &str, a: Expr) -> Expr {
    simplify(&substitute(e, x, &a))
}
fn integral(x: &str, lower: Expr, upper: Expr, body: Expr) -> Expr {
    Expr::Integral {
        var: x.into(),
        lower: Box::new(lower),
        upper: Box::new(upper),
        body: Box::new(body),
    }
}
fn series(body: Expr) -> Expr {
    Expr::Sum {
        var: "n".into(),
        start: Box::new(num(1.)),
        end: Box::new(num_inf()),
        body: Box::new(body),
    }
}
fn primitive(f: &Expr, x: &str, upper: Expr) -> Expr {
    if is_zero(f) {
        return num(0.);
    }
    if !free(f).contains(x) {
        return simplify(&mul(f.clone(), upper));
    }
    if let Ok(a) = symbolic_integrate(f, x) {
        let zero = at(&a, x, num(0.));
        if value(&zero).is_some() || !free(&zero).is_empty() {
            return simplify(&sub(at(&a, x, upper), zero));
        }
    }
    integral(x, num(0.), upper, f.clone())
}
fn answer(func: &str, u: Expr, method: &str) -> Answer {
    Ok(PdeSolution {
        solution: Expr::Equation(Box::new(var(func)), Box::new(u)),
        method: format!("Doğrulanmış çözüm — {method}"),
    })
}

// Protect a divergence subscript from the scalar parser, which otherwise
// interprets a subscript on parentheses as a scalar index.
pub(super) fn prepare(text: &str) -> Result<String, String> {
    let mut s = text
        .replace("\\sigma", "σ")
        .replace("sigma", "σ")
        .replace("\\theta", "θ")
        .replace("theta", "θ")
        .replace("_θθ", "_{θθ}");
    for pair in ["xy", "yx", "xt", "tx", "rt", "tr", "rθ", "θr"] {
        s = s.replace(&format!("_{pair}"), &format!("_{{{pair}}}"));
    }
    // `u_xxx` would otherwise read as `u_xx · x`.
    let letters: Vec<char> = s.chars().collect();
    let mut grouped = String::new();
    let mut i = 0;
    while i < letters.len() {
        grouped.push(letters[i]);
        i += 1;
        if letters[i - 1] == '_' {
            let run = letters[i..].iter().take_while(|c| matches!(c, 'x' | 'y' | 'z' | 't' | 'r' | 'θ')).count();
            if run > 2 {
                grouped.push('{');
                grouped.extend(&letters[i..i + run]);
                grouped.push('}');
                i += run;
            }
        }
    }
    s = grouped;
    for a in 'A'..='Z' {
        if s.contains(&format!("_{a}{a}")) {
            s = s.replace(&format!("_{a}{a}"), &format!("_{{{a}{a}}}"))
        }
    }
    while let Some(pos) = s.find(")_") {
        let mut depth = 0;
        let open = s[..pos]
            .char_indices()
            .rev()
            .find_map(|(i, c)| {
                match c {
                    '(' if depth == 0 => return Some(i),
                    '(' => depth -= 1,
                    ')' => depth += 1,
                    _ => {}
                }
                None
            })
            .ok_or(DATA)?;
        let suffix = &s[pos + 2..];
        let braces = suffix.starts_with('{');
        let v = suffix
            .chars()
            .nth(usize::from(braces))
            .filter(char::is_ascii_alphabetic)
            .ok_or(DATA)?;
        let end = pos + 3 + 2 * usize::from(braces);
        if braces && !suffix.starts_with(&format!("{{{v}}}")) {
            return Err(UNSUPPORTED.into());
        }
        s.replace_range(open..end, &format!(" \\operatorname{{pdeflux}}({v},{})", &s[open + 1..pos]));
    }
    // Brace single-coordinate subscripts too in compact products such as xu_x.
    if !s.contains('{') && s.contains('_') {
        for prefix in ["u_", "V_", "v_"] {
            if let Some((_, suffix)) = s.split_once(prefix)
                && let Some(c) = suffix.chars().next().filter(char::is_ascii_alphabetic)
                && !suffix.chars().nth(1).is_some_and(|d| d.is_ascii_alphabetic())
            {
                s = s.replacen(&format!("{prefix}{c}"), &format!("{prefix}{{{c}}}"), 1);
                break;
            }
        }
    }
    Ok(multidim::braces(&s))
}

pub(super) fn expand_flux(e: Expr) -> Result<Expr, String> {
    fn expand(e: &Expr, func: &str) -> Result<Expr, String> {
        if let Expr::CallMulti(f, args) = e
            && f == "pdeflux"
        {
            let [Expr::Var(x), body] = &args[..] else {
                return Err(UNSUPPORTED.into());
            };
            let dx = format!("{func}_{x}");
            let body = products(body, &[x]);
            let (coeff, rest) = crate::linear::decompose(&body, &[func.into(), dx.clone()])?;
            if !is_zero(&rest) {
                return Err(UNSUPPORTED.into());
            }
            let mut out = num(0.);
            for (c, (a, b)) in coeff
                .iter()
                .zip([(func.to_string(), dx.clone()), (dx, format!("{func}_{x}{x}"))])
            {
                if !is_zero(c) {
                    out = add(out, add(mul(diff(c, x)?, var(&a)), mul(c.clone(), var(&b))));
                }
            }
            return Ok(out);
        }
        let mut result = Ok(());
        let out = e.map_children(&mut |a| match expand(a, func) {
            Ok(v) => v,
            Err(err) => {
                result = Err(err);
                num(0.)
            }
        });
        result.map(|_| out)
    }
    let names = free(&e);
    let Some(func) = names
        .iter()
        .find_map(|n| n.split_once('_').filter(|(a, _)| a.len() == 1).map(|p| p.0))
    else {
        return Ok(e);
    };
    expand(&e, func)
}

fn spectral_data(e: &Expr) -> Expr {
    if let Some(poly) = separation::named(e) {
        return poly;
    }
    match e {
        Expr::Var(v) if v.starts_with("j_") => {
            if let Some((a, n)) = v[2..].split_once(',')
                && let (Ok(a), Ok(n)) = (a.parse(), n.parse())
            {
                return Expr::CallMulti("jzero".into(), vec![num(a), num(n)]);
            }
        }
        Expr::Call(f, x) if f == "J_0" || f == "J0" => {
            return Expr::CallMulti("bessel_j".into(), vec![num(0.), spectral_data(x)]);
        }
        _ => {}
    }
    e.map_children(&mut spectral_data)
}

pub(super) fn condition(raw: &str, func: &str, x: &str, second: &str) -> Result<Condition, String> {
    let text = raw.replace("\\theta", "θ").replace("theta", "θ");
    let (lhs, rhs) = text.split_once('=').ok_or(DATA)?;
    let lhs = lhs.split_whitespace().collect::<String>();
    // time derivatives are initial data, so only a second space variable has Robin sides
    let normal = [x, second].into_iter().find(|v| *v != "t" && lhs.contains(&format!("{func}_{v}(")));
    let mut c = if lhs.matches(')').count() == 2 && let Some(v) = normal {
        // Convert αu+βu_x=0 to u_x+h u=0; both traces must be at the same end.
        let start = lhs.find('(').ok_or(DATA)?;
        let end = lhs.find(')').filter(|&i| i > start).ok_or(DATA)?;
        let args = &lhs[start..=end];
        let form = lhs
            .replace(&format!("{func}_{v}{args}"), "B")
            .replace(&format!("{func}{args}"), "A");
        let e = mathlist_to_expr(&crate::parse_auto(&form))?;
        let (a, r) = crate::linear::decompose(&e, &["A".into(), "B".into()])?;
        if is_zero(&a[1]) {
            return Err(DATA.into());
        }
        let right = sub(mathlist_to_expr(&crate::parse_auto(rhs))?, r);
        let h = value(&div(a[0].clone(), a[1].clone())).ok_or(DATA)?;
        let mut c = parse_condition(&format!("{func}{args}=0"), func)?;
        if c.args.get(usize::from(v != x)).is_none_or(|a| *a == var(v)) {
            return Err(DATA.into());
        }
        c.derivative = "robin".into();
        c.robin = Some(num(h));
        c.value = simplify(&div(right, a[1].clone()));
        c
    } else {
        parse_condition(&text, func)?
    };
    if c.value == var("bounded") && c.derivative.is_empty() {
        c.derivative = "bounded".into();
        c.value = num(0.);
    }
    c.value = spectral_data(&c.value);
    Ok(c)
}

fn get(p: &Problem, d: &str) -> Expr {
    p.coeffs.get(d).cloned().unwrap_or(num(0.))
}
// Reduce rational operator coefficients only on a separately checked domain.
fn ratio(e: &Expr) -> Expr {
    fn parts(e: &Expr) -> (Expr, Expr) {
        match e {
            Expr::Mul(a, b) | Expr::Div(a, b) => {
                let (u, v) = parts(a);
                let (mut w, mut z) = parts(b);
                if matches!(e, Expr::Div(..)) {
                    std::mem::swap(&mut w, &mut z)
                }
                (mul(u, w), mul(v, z))
            }
            Expr::Neg(a) => {
                let (u, v) = parts(a);
                (neg(u), v)
            }
            _ => (e.clone(), num(1.)),
        }
    }
    let (u, v) = parts(e);
    crate::poly::simplify_rational_fraction(&u, &v).unwrap_or_else(|| simplify(e))
}
struct Evolution {
    a: Expr,
    b: Expr,
    c: Expr,
    wave: bool,
    start: Expr,
    f: Expr,
    g: Expr,
    ends: Vec<Boundary>,
    /// source term and boundary carrier; both zero for the exact solvers
    source: Expr,
    shift: Expr,
}

#[derive(Clone)]
struct Boundary {
    pos: Expr,
    at: f64,
    kind: BoundaryKind,
}
#[derive(Clone, Copy, PartialEq)]
enum BoundaryKind {
    Value,
    Slope(f64),
    Bounded,
}

// On a ball, regularity selects the continuous value of sin(kr)/r at r=0.
fn sphere_limit(e: &Expr, x: &str) -> Expr {
    if let Expr::Div(a, b) = e
        && **b == var(x)
    {
        let (scale, core) = crate::calculus::constant_factor(a, x);
        if let Expr::Call(f, u) = core
            && f == "sin"
            && let Some((k, z)) = evolution::affine(&u, x)
            && is_zero(&z)
            && value(&k).is_some()
        {
            return mul(scale, mul(k, call("sinc", *u)));
        }
    }
    e.map_children(&mut |child| sphere_limit(child, x))
}

impl Evolution {
    fn parse(p: &Problem, rest: Option<&Expr>) -> Result<Self, String> {
        let (x, t) = (&p.x, &p.t);
        let xx = x.repeat(2);
        let tt = t.repeat(2);
        let wave = !is_zero(&get(p, &tt));
        let lead = if wave { &tt } else { t };
        if !p.coeffs.contains_key(lead)
            || !p.coeffs.contains_key(&xx)
            || p.coeffs.keys().any(|v| !v.is_empty() && v != x && v != lead && v != &xx)
        {
            return Err(UNSUPPORTED.into());
        }
        let mut initial = None;
        let mut velocity = None;
        let mut ends = vec![];
        let mut loads = vec![];
        for cond in &p.conditions {
            if cond.args[0] == var(x) && !free(&cond.value).contains(t) {
                if cond.derivative.is_empty() && initial.is_none() {
                    initial = Some(cond)
                } else if wave && cond.derivative == *t && velocity.is_none() && is_zero(&cond.args[1]) {
                    velocity = Some(cond)
                } else {
                    return Err(DATA.into());
                }
            } else if cond.args[1] == var(t) {
                let pos = cond.args[0].clone();
                let kind = match cond.derivative.as_str() {
                    _ if !is_zero(&cond.value) && (rest.is_none() || free(&cond.value).contains(x)) => return Err("Homojen sınır koşulu gerekli.".into()),
                    "robin" => BoundaryKind::Slope(cond.robin.as_ref().and_then(value).ok_or(DATA)?),
                    "" => BoundaryKind::Value,
                    d if d == x => BoundaryKind::Slope(0.),
                    "bounded" => BoundaryKind::Bounded,
                    _ => return Err(DATA.into()),
                };
                let at = value(&pos).ok_or(DATA)?;
                loads.push((at, cond.value.clone()));
                ends.push(Boundary { at, pos, kind });
            } else {
                return Err(DATA.into());
            }
        }
        ends.sort_by(|a, b| a.at.total_cmp(&b.at));
        loads.sort_by(|a, b| a.0.total_cmp(&b.0));
        let initial = initial.ok_or(DATA)?;
        let start = initial.args[1].clone();
        if wave && (velocity.is_none() || !is_zero(&start)) || ends.len() > 2 || ends.len() == 2 && ends[0].at >= ends[1].at {
            return Err(DATA.into());
        }
        let normalize = |key: &str| ratio(&neg(div(get(p, key), get(p, lead))));
        let a = normalize(&xx);
        let b = normalize(x);
        let radial_dimension = ratio(&div(mul(b.clone(), var(x)), a.clone()));
        let spherical =
            ends.last().is_some_and(|r| r.at > 0.) && value(&ratio(&at(&radial_dimension, "k", num(1.)))) == Some(2.);
        let profile = |e: &Expr| if spherical { sphere_limit(e, x) } else { e.clone() };
        let c = normalize("");
        let (mut f, mut g) = (profile(&initial.value), velocity.map_or(num(0.), |c| profile(&c.value)));
        let mut source = rest.map_or(num(0.), |r| simplify(&neg(div(r.clone(), get(p, lead)))));
        let mut shift = num(0.);
        if let [l, r] = &ends[..]
            && loads.iter().any(|v| !is_zero(&v.1))
        {
            let end = |b: &Boundary, load: &Expr| {
                let slope = match b.kind {
                    BoundaryKind::Value => None,
                    BoundaryKind::Slope(h) => Some(h),
                    BoundaryKind::Bounded => return Err(DATA.to_string()),
                };
                Ok((b.pos.clone(), slope, load.clone()))
            };
            let w = forced::carrier(x, end(l, &loads[0].1)?, end(r, &loads[1].1)?)?;
            let (dt, dx) = (diff(&w, t)?, diff(&w, x)?);
            let rate = if wave { diff(&dt, t)? } else { dt.clone() };
            let carried = add(add(mul(a.clone(), diff(&dx, x)?), mul(b.clone(), dx)), mul(c.clone(), w.clone()));
            source = simplify(&add(source, sub(carried, rate)));
            f = simplify(&sub(f, at(&w, t, num(0.))));
            g = if wave { simplify(&sub(g, at(&dt, t, num(0.)))) } else { g };
            shift = w;
        }
        Ok(Self { wave, a, b, c, start, f, g, ends, source, shift })
    }
}

pub(super) fn solve(p: &Problem) -> Answer {
    if [&p.func, &p.x, &p.t].iter().any(|v| matches!(v.as_str(), "e" | "π" | "n")) || p.func == p.x || p.func == p.t {
        return Err(DOMAIN.into());
    }
    if p.t != "t" || p.conditions.is_empty() || p.coeffs.contains_key("tt") && p.coeffs.contains_key("t") {
        return geometry::solve(p);
    }
    let data = Evolution::parse(p, None)?;
    evolution::solve(p, &data)
}
