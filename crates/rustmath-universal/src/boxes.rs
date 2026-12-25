//! Exhaustive bounded real root search. Outward-rounded interval AD and
//! a Krawczyk contraction. An unresolved leaf always prevents completeness.
use super::*;
use rm::interval::Interval as I;

fn pt(x: f64) -> I {
    I { lo: x, hi: x }
}
fn finite(x: I) -> bool {
    x.lo.is_finite() && x.hi.is_finite() && x.lo <= x.hi
}
fn intersect(x: I, y: I) -> Option<I> {
    I::new(x.lo.max(y.lo), x.hi.min(y.hi))
}

// Taylor enclosures without relying on correctly rounded libm. On |x| ≤ 1/2,
// the degree-16 remainder is bounded by 2*(1/2)^17/17! < 5e-20.
fn elementary(mut x: I, op: &str) -> Option<(I, I)> {
    if op == "sqrt" && x.lo > 0. {
        let y = x.sqrt()?;
        return Some((y, pt(0.5).checked_div(y)?));
    }
    if op == "ln" && x.lo > 0. {
        let endpoint = |v: f64| -> Option<I> {
            // log(m) = 2 atanh((m-1)/(m+1)), 1 ≤ m < 2.
            // The omitted tail after degree 39 is < 2e-20.
            if !v.is_normal() {
                return None;
            }
            let k = ((v.to_bits() >> 52) & 2047) as i32 - 1023;
            let m = pt(f64::from_bits(
                (v.to_bits() & ((1u64 << 52) - 1)) | (1023u64 << 52),
            ));
            let z = m.sub(pt(1.)).checked_div(m.add(pt(1.)))?;
            let z2 = z.mul(z);
            let mut sum = pt(0.);
            for i in (0..20).rev() {
                sum = sum.mul(z2).add(pt(1.).checked_div(pt((2 * i + 1) as f64))?)
            }
            Some(
                pt(2.)
                    .mul(z)
                    .mul(sum)
                    .add(pt(k as f64).mul(I::around(std::f64::consts::LN_2)?))
                    .add(I {
                        lo: -2e-20,
                        hi: 2e-20,
                    }),
            )
        };
        return Some((
            I::new(endpoint(x.lo)?.lo, endpoint(x.hi)?.hi)?,
            pt(1.).checked_div(x)?,
        ));
    }
    let mut halves = 0;
    while x.abs().hi > 0.5 {
        if halves >= 10 {
            return None;
        }
        x = x.mul(pt(0.5));
        halves += 1;
    }
    let tail = I {
        lo: -5e-20,
        hi: 5e-20,
    };
    let mut term = pt(1.);
    let mut sin = pt(0.);
    let mut cos = pt(1.);
    let exp = op == "exp";
    for i in 1..=16 {
        term = term.mul(x).checked_div(pt(i as f64))?;
        if exp {
            cos = cos.add(term)
        } else {
            match i % 4 {
                0 => cos = cos.add(term),
                1 => sin = sin.add(term),
                2 => cos = cos.sub(term),
                _ => sin = sin.sub(term),
            }
        }
    }
    sin = sin.add(tail);
    cos = cos.add(tail);
    for _ in 0..halves {
        if exp {
            cos = cos.mul(cos)
        } else {
            let unit = I { lo: -1., hi: 1. };
            (sin, cos) = (
                intersect(pt(2.).mul(sin).mul(cos), unit)?,
                intersect(cos.mul(cos).sub(sin.mul(sin)), unit)?,
            );
        }
    }
    match op {
        "exp" => Some((cos, cos)),
        "sin" => Some((sin, cos)),
        "cos" => Some((cos, sin.neg())),
        _ => None,
    }
}
#[derive(Clone, Copy)]
struct Jet {
    v: I,
    d: [I; 4],
}
impl Jet {
    fn constant(v: I) -> Self {
        Self { v, d: [pt(0.); 4] }
    }
    fn chain(self, v: I, s: I) -> Self {
        Self {
            v,
            d: self.d.map(|x| x.mul(s)),
        }
    }
    fn add(self, b: Self) -> Self {
        Self {
            v: self.v.add(b.v),
            d: std::array::from_fn(|k| self.d[k].add(b.d[k])),
        }
    }
    fn mul(self, b: Self) -> Self {
        Self {
            v: self.v.mul(b.v),
            d: std::array::from_fn(|k| self.d[k].mul(b.v).add(self.v.mul(b.d[k]))),
        }
    }
    fn neg(self) -> Self {
        Self {
            v: self.v.neg(),
            d: self.d.map(I::neg),
        }
    }
}
fn eval(e: &Expr, vars: &[String], region: &[I]) -> Option<Jet> {
    let rec = |e| eval(e, vars, region);
    use Expr::*;
    let y = match e {
        Num(x) if x.is_finite() => Jet::constant(I::around(*x)?),
        Var(s) if s == "pi" || s == "π" => Jet::constant(I::around(std::f64::consts::PI)?),
        Var(s) if s == "e" => Jet::constant(I::around(std::f64::consts::E)?),
        Var(s) => {
            let i = vars.iter().position(|v| v == s)?;
            let mut y = Jet::constant(region[i]);
            y.d[i] = pt(1.);
            y
        }
        Add(l, r) => rec(l)?.add(rec(r)?),
        Equation(l, r) | Sub(l, r) => rec(l)?.add(rec(r)?.neg()),
        Neg(x) => rec(x)?.neg(),
        Mul(l, r) => rec(l)?.mul(rec(r)?),
        Div(l, r) => {
            let b = rec(r)?;
            let inv = pt(1.).checked_div(b.v)?;
            rec(l)?.mul(b.chain(inv, inv.mul(inv).neg()))
        }
        Pow(x, n) => {
            let Num(k) = **n else { return None };
            if !(1.0..=16.).contains(&k) || k.fract() != 0. {
                return None;
            }
            let x = rec(x)?;
            (1..k as usize).fold(x, |a, _| a.mul(x))
        }
        Call(f, x) => {
            let x = rec(x)?;
            let (v, s) = elementary(x.v, f)?;
            x.chain(v, s)
        }
        _ => return None,
    };
    (finite(y.v) && y.d.iter().all(|&x| finite(x))).then_some(y)
}
enum Step {
    Empty,
    Split,
    Narrow(Vec<I>, bool),
}
fn contract(es: &[Expr], vars: &[String], region: &[I]) -> Option<Step> {
    let n = region.len();
    let jac = es
        .iter()
        .map(|e| eval(e, vars, region))
        .collect::<Option<Vec<_>>>()?;
    if jac.iter().any(|y| !y.v.contains_zero()) {
        return Some(Step::Empty);
    }
    let center: Vec<_> = region.iter().map(|x| pt(x.midpoint())).collect();
    let f = es
        .iter()
        .map(|e| eval(e, vars, &center))
        .collect::<Option<Vec<_>>>()?;
    let c = rm::linalg::Matrix::new(
        f.iter()
            .map(|y| y.d[..n].iter().map(I::midpoint).collect())
            .collect(),
    )
    .ok()?
    .inverse()
    .ok()?
    .data;
    let mut inside = true;
    let mut next = vec![];
    for i in 0..n {
        let mut image = center[i];
        for k in 0..n {
            if !c[i][k].is_finite() {
                return None;
            }
            image = image.sub(pt(c[i][k]).mul(f[k].v));
        }
        let mut norm = pt(0.);
        for j in 0..n {
            let mut r = pt(if i == j { 1. } else { 0. });
            for k in 0..n {
                r = r.sub(pt(c[i][k]).mul(jac[k].d[j]));
            }
            if !finite(r) {
                return None;
            }
            norm = norm.add(r.abs());
            image = image.add(r.mul(region[j].sub(center[j])));
        }
        if !finite(image) {
            return None;
        }
        inside &= norm.hi < 1. && image.lo > region[i].lo && image.hi < region[i].hi;
        let Some(part) = intersect(image, region[i]) else {
            return Some(Step::Empty);
        };
        next.push(part);
    }
    Some(Step::Narrow(next, inside))
}
fn supported(e: &Expr) -> bool {
    use Expr::*;
    match e {
        Num(x) => x.is_finite(),
        Var(_) => true,
        Neg(x) => supported(x),
        Add(x, y) | Sub(x, y) | Mul(x, y) | Div(x, y) => supported(x) && supported(y),
        Pow(x, y) => {
            supported(x) && matches!(**y,Num(n) if n.fract()==0. && (1.0..=16.).contains(&n))
        }
        Call(f, x) => matches!(f.as_str(), "sin" | "cos" | "exp" | "ln" | "sqrt") && supported(x),
        _ => false,
    }
}
fn syntax() -> Fault {
    fail(
        Reason::Syntax,
        "allroots(denklem;denklem,x=alt:üst,y=alt:üst) biçiminde 1–4 bilinmeyen gerekli",
    )
}
pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    if q.variable.is_some() || !q.bindings.is_empty() {
        return Err(syntax());
    }
    let args = plan::arguments(&q.input)?;
    let es = args[0].split(';').map(parse).collect::<Run<Vec<_>>>()?;
    let n = es.len();
    if !(1..=4).contains(&n) || args.len() != n + 1 {
        return Err(syntax());
    }
    let mut vars = vec![];
    let mut region = vec![];
    for arg in &args[1..] {
        let (v, b) = arg.split_once('=').ok_or_else(syntax)?;
        let (l, h) = b.split_once(':').ok_or_else(syntax)?;
        let num = |s: &str| s.trim().parse::<f64>().map_err(|_| syntax());
        let (l, h) = (num(l)?, num(h)?);
        if l >= h || !(h - l).is_finite() {
            return Err(syntax());
        }
        vars.push(v.trim().to_string());
        region.push(I { lo: l, hi: h });
    }
    let used: BTreeSet<_> = es.iter().flat_map(names).collect();
    if used.len() != n || vars.iter().cloned().collect::<BTreeSet<_>>() != used {
        return Err(syntax());
    }
    for e in &es {
        if !matches!(e, Expr::Equation(..)) {
            return Err(syntax());
        }
        plan::check_power_budget(e)?;
    }
    search(&es, vars, region, a)
}

// A sum of like-signed even powers bounds each of its terms. Use rational
// comparisons to choose strictly exterior faces even at an axis intercept.
pub(super) fn infer(es: &[Expr], q: &Request, a: &mut Answer) -> Option<()> {
    use rm::{Rational as R, poly::MultiPoly};
    let vars = es
        .iter()
        .flat_map(names)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>();
    if !(2..=4).contains(&vars.len()) || vars.len() != es.len() {
        return None;
    }
    let mut radii = BTreeMap::new();
    for e in es {
        let Expr::Equation(l, r) = e else { return None };
        let Some(p) = MultiPoly::from_expr(l).and_then(|l| l.sub(&MultiPoly::from_expr(r)?)) else {
            continue;
        };
        let Some(c) = p.terms.get(&BTreeMap::new()) else {
            continue;
        };
        if !p.terms.iter().all(|(mon, k)| {
            mon.is_empty()
                || (mon.len() == 1
                    && mon.values().all(|d| *d > 0 && d % 2 == 0)
                    && k.signum() == -c.signum())
        }) {
            continue;
        }
        for (mon, k) in &p.terms {
            let Some((v, &degree)) = mon.iter().next() else {
                continue;
            };
            let limit = (c.abs()? / k.abs()?)?;
            let mut radius = 1_i128;
            while R::from_int(radius.checked_pow(degree)?) <= limit {
                radius *= 2;
                if radius > 256 {
                    return None;
                }
            }
            let entry = radii.entry(v.clone()).or_insert(radius);
            *entry = (*entry).min(radius);
        }
    }
    let region = vars
        .iter()
        .map(|v| {
            let r = *radii.get(v)? as f64;
            Some(I { lo: -r, hi: r })
        })
        .collect::<Option<Vec<_>>>()?;
    let mut result = Answer::new(q);
    search(es, vars, region, &mut result).ok()?;
    if !matches!(result.status, Status::Solved | Status::NoSolution) {
        return None;
    }
    a.step("Aynı işaretli çift kuvvetlerden bütün gerçel çözümleri içeren sınırlar çıkarıldı");
    a.trace.extend(result.trace);
    a.conditions.extend(result.conditions);
    a.components = result.components;
    a.solution_boxes = result.solution_boxes;
    a.variables = result.variables;
    a.success(result.result, result.evidence);
    a.status = result.status;
    Some(())
}
fn search(es: &[Expr], vars: Vec<String>, region: Vec<I>, a: &mut Answer) -> Run {
    let n = vars.len();
    for (v, b) in vars.iter().zip(&region) {
        a.condition(format!("{} ≤ {v} ≤ {}", b.lo, b.hi));
    }
    if elimination::bounded(es, &vars, &region, a).is_some() {
        return Ok(());
    }
    if !es
        .iter()
        .all(|e| matches!(e,Expr::Equation(l,r) if supported(l)&&supported(r)))
    {
        return Err(fail(
            Reason::UnsupportedForm,
            "Aralık türevi için desteklenmeyen ifade",
        ));
    }
    let mut stack = vec![(region, 0)];
    let (mut visited, mut pending) = (0, 0);
    let mut boxes = vec![];
    while let Some((mut b, depth)) = stack.pop() {
        if visited >= 8192 {
            pending += 1 + stack.len();
            break;
        }
        visited += 1;
        let mut proven = false;
        let mut empty = false;
        for _ in 0..14 {
            match contract(es, &vars, &b).unwrap_or(Step::Split) {
                Step::Empty => {
                    empty = true;
                    break;
                }
                Step::Split => break,
                Step::Narrow(mut next, unique) => {
                    proven |= unique;
                    // Retain interior slack on coordinates already determined
                    // to rounding precision until the full box is certified.
                    if !proven {
                        for (y, parent) in next.iter_mut().zip(&b) {
                            let pad = 1e-9 * (1. + y.midpoint().abs());
                            y.lo = parent.lo.max(y.lo - pad);
                            y.hi = parent.hi.min(y.hi + pad);
                        }
                    }
                    let progress = next
                        .iter()
                        .zip(&b)
                        .any(|(x, y)| x.width() < 0.75 * y.width());
                    b = next;
                    if !progress
                        || b.iter()
                            .all(|x| x.width() < 1e-13 * (1. + x.midpoint().abs()))
                    {
                        break;
                    }
                }
            }
        }
        if empty {
            continue;
        }
        if proven {
            boxes.push(b);
            continue;
        }
        let k = (0..n)
            .max_by(|&i, &j| b[i].width().total_cmp(&b[j].width()))
            .unwrap();
        let mid = b[k].lo + b[k].width() * 0.493;
        if depth >= 55 || mid <= b[k].lo || mid >= b[k].hi {
            pending += 1;
            continue;
        }
        let mut right = b.clone();
        right[k].lo = mid;
        b[k].hi = mid;
        stack.push((right, depth + 1));
        stack.push((b, depth + 1));
    }
    a.variables = vars.clone();
    for b in boxes {
        let point: HashMap<_, _> = vars
            .iter()
            .cloned()
            .zip(b.iter().map(I::midpoint))
            .collect();
        if !es.iter().all(|e| {
            let Expr::Equation(l, r) = e else {
                return false;
            };
            let (Ok(x), Ok(y)) = (rm::eval(l, &point), rm::eval(r, &point)) else {
                return false;
            };
            x.is_finite() && y.is_finite() && (x - y).abs() <= 1e-9 * (1. + x.abs().max(y.abs()))
        }) {
            pending += 1;
            continue;
        }
        a.components
            .push(b.iter().map(|x| x.midpoint().to_string()).collect());
        a.solution_boxes
            .push(b.iter().map(|x| [x.lo, x.hi]).collect());
    }
    a.step(format!(
        "Aralık Jacobian ve Krawczyk daraltması: {visited} kutu incelendi, {pending} belirsiz"
    ));
    if a.components.is_empty() {
        if pending > 0 {
            return Err(fail(Reason::IncompleteSearch, "Tüm kutular elenemedi"));
        }
        a.success("∅".into(), Evidence::Certified);
        a.status = Status::NoSolution;
    } else {
        a.success(
            format!(
                "({}) ≈ {}",
                vars.join(", "),
                a.components
                    .iter()
                    .map(|r| format!("({})", r.join(", ")))
                    .collect::<Vec<_>>()
                    .join("; ")
            ),
            Evidence::Certified,
        );
        if pending > 0 {
            a.partial(
                Reason::IncompleteSearch,
                "Doğrulanan kutular dışında çözümler olabilir",
            )
        }
    }
    Ok(())
}
