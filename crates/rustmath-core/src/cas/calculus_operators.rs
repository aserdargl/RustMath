use super::{Expr, MathList, Node, eval, mathlist_to_expr};
use crate::calculus::{LimitPoint, LimitResult, symbolic_limit_exact};
use crate::export::to_unicode_plain;

fn powered(node: &Node) -> (&Node, Option<&MathList>) {
    if let Node::Script {
        base,
        sup: Some(power),
        sub: None,
    } = node
        && let [base] = base.nodes.as_slice()
    {
        return (base, Some(power));
    }
    (node, None)
}

pub(super) fn derivative(
    num: &MathList,
    den: &MathList,
    next_is_paren: bool,
) -> Result<Option<(String, usize)>, String> {
    let [top] = num.nodes.as_slice() else {
        return Ok(None);
    };
    let (top, order) = powered(top);
    let marker = |node: &Node| match node {
        Node::Styled {
            style: crate::ast::StyleKind::Roman,
            body,
        } if to_unicode_plain(body) == "d" => Some(('d', true)),
        Node::Symbol { latex, .. } if latex == r"\mathrm{d}" => Some(('d', true)),
        Node::Symbol { display, .. } if display == "∂" => Some(('∂', true)),
        Node::Symbol {
            display,
            latex,
            class: crate::ast::SymbolClass::Ordinary,
        } if display == "d" && latex == "d" && next_is_paren => Some(('d', false)),
        _ => None,
    };
    let Some((sign, _)) = marker(top) else {
        return Ok(None);
    };
    if den.nodes.first().and_then(marker).map(|(c, _)| c) != Some(sign) {
        return Ok(None);
    }
    let [_, variable] = den.nodes.as_slice() else {
        return Err("Türev değişkeni eksik veya geçersiz".into());
    };
    let (base, exponent) = powered(variable);
    let degree = |power: Option<&MathList>| match power {
        None => Ok(1),
        Some(list) => to_unicode_plain(list)
            .parse::<usize>()
            .ok()
            .filter(|n| (1..=10).contains(n))
            .ok_or("Türev derecesi 1 ile 10 arasında olmalıdır"),
    };
    let n = degree(order)?;
    if degree(exponent)? != n {
        return Err("Pay ve paydadaki türev dereceleri farklı".into());
    }
    let Expr::Var(var) = mathlist_to_expr(&MathList::single(base.clone()))? else {
        return Err("Geçersiz türev değişkeni".into());
    };
    Ok(Some((var, n)))
}

fn is_space_node(node: &Node) -> bool {
    matches!(
        node,
        Node::Styled {
            style: crate::ast::StyleKind::Space(_),
            ..
        }
    ) || matches!(node, Node::Symbol { latex, .. } if latex == "\\," || latex == " ")
}

fn is_plain_d_marker(node: &Node) -> bool {
    match node {
        Node::Styled {
            style: crate::ast::StyleKind::Roman,
            body,
        } => to_unicode_plain(body) == "d",
        Node::Symbol { latex, .. } if latex == r"\mathrm{d}" => true,
        Node::Symbol {
            display,
            latex,
            class: crate::ast::SymbolClass::Ordinary,
        } => display == "d" && latex == "d",
        _ => false,
    }
}

fn single_ordinary_var(node: &Node) -> Option<String> {
    match node {
        Node::Symbol {
            display,
            class: crate::ast::SymbolClass::Ordinary,
            ..
        } if !display.is_empty()
            && display.chars().all(|c| c.is_alphabetic() || c == '_')
            && display != "d"
            && display != "e"
            && display != "pi"
            && display != "π" =>
        {
            Some(display.clone())
        }
        _ => None,
    }
}

/// Recognizes Leibniz ODE derivatives such as `\frac{dy}{dx}`, `\frac{d^2 y}{dx^2}`,
/// `\frac{\mathrm{d}y}{\mathrm{d}x}`, `\frac{\mathrm{d}^2 y}{\mathrm{d}x^2}`, or ASCII `dy/dx`.
/// Returns `Some((func, var, order))` when matched.
pub(crate) fn ode_derivative(num: &MathList, den: &MathList) -> Option<(String, String, usize)> {
    let num_nodes: Vec<&Node> = num.nodes.iter().filter(|n| !is_space_node(n)).collect();
    let den_nodes: Vec<&Node> = den.nodes.iter().filter(|n| !is_space_node(n)).collect();

    // ASCII `dy/dx` where `FormulaParser` keeps 2-letter identifiers atomic
    if let ([Node::Symbol { display: ns, class: crate::ast::SymbolClass::Ordinary, .. }],
            [Node::Symbol { display: ds, class: crate::ast::SymbolClass::Ordinary, .. }]) =
        (num_nodes.as_slice(), den_nodes.as_slice())
        && let (Some(f), Some(v)) = (ns.strip_prefix('d'), ds.strip_prefix('d'))
        && f.len() == 1
        && v.len() == 1
        && f.chars().all(|c| c.is_ascii_alphabetic())
        && v.chars().all(|c| c.is_ascii_alphabetic())
        && f != v
        && f != "d"
        && v != "d"
    {
        return Some((f.to_string(), v.to_string(), 1));
    }

    // LaTeX `\frac{d^n y}{d x^n}` or `\frac{dy}{dx}`
    let ([num_d, num_f], [den_d, den_v]) = (num_nodes.as_slice(), den_nodes.as_slice()) else {
        return None;
    };
    let (d_base, num_ord) = powered(num_d);
    if !is_plain_d_marker(d_base) || !is_plain_d_marker(den_d) {
        return None;
    }
    let func = single_ordinary_var(num_f)?;
    let (v_base, den_ord) = powered(den_v);
    let var = single_ordinary_var(v_base)?;
    if func == var {
        return None;
    }
    let parse_deg = |p: Option<&MathList>| -> Option<usize> {
        match p {
            None => Some(1),
            Some(list) => to_unicode_plain(list)
                .trim()
                .parse::<usize>()
                .ok()
                .filter(|n| (1..=10).contains(n)),
        }
    };
    let n = parse_deg(num_ord)?;
    let m = parse_deg(den_ord)?;
    if n != m {
        return None;
    }
    Some((func, var, n))
}

pub(super) fn target(lower: Option<&MathList>) -> Result<(String, LimitPoint), String> {
    let invalid = "Limit hedefini x → 0 biçiminde belirtin";
    let nodes = &lower.ok_or(invalid)?.nodes;
    let arrow = nodes
        .iter()
        .position(|n| matches!(n, Node::Symbol { display, .. } if display == "→"))
        .ok_or(invalid)?;
    let Expr::Var(var) = mathlist_to_expr(&MathList::from_nodes(nodes[..arrow].to_vec()))? else {
        return Err(invalid.into());
    };
    let mut point = MathList::from_nodes(nodes[arrow + 1..].to_vec());
    let mut side = None;
    if let Some(last) = point.nodes.last_mut() {
        let (base, power) = powered(last);
        if let Some(power) = power {
            let direction = to_unicode_plain(power);
            if matches!(direction.as_str(), "+" | "-" | "−") {
                side = Some(direction);
                *last = base.clone();
            }
        }
    }
    let target = match to_unicode_plain(&point).as_str() {
        "∞" | "+∞" if side.is_none() => LimitPoint::PosInfinity,
        "-∞" | "−∞" if side.is_none() => LimitPoint::NegInfinity,
        _ => {
            let value = eval(&mathlist_to_expr(&point)?, &Default::default())?;
            match side.as_deref() {
                Some("+") => LimitPoint::Right(value),
                Some(_) => LimitPoint::Left(value),
                None => LimitPoint::Finite(value),
            }
        }
    };
    Ok((var, target))
}

type VectorTarget = (Vec<String>, Vec<f64>);

/// `(x, y) \\to (a, b)`: the variables and the point, or `None` for a one-variable target.
pub(super) fn vector_target(lower: Option<&MathList>) -> Option<Result<VectorTarget, String>> {
    let text = to_unicode_plain(lower?);
    let (vars, point) = text.split_once('→')?;
    let list = |t: &str| -> Option<Vec<String>> {
        let t = t.trim().strip_prefix('(')?.strip_suffix(')')?;
        // Split at top-level commas only.
        let (mut depth, mut parts) = (0, vec![String::new()]);
        for c in t.chars() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => depth -= 1,
                ',' if depth == 0 => {
                    parts.push(String::new());
                    continue;
                }
                _ => {}
            }
            parts.last_mut()?.push(c);
        }
        Some(parts.into_iter().map(|p| p.trim().to_string()).collect())
    };
    let vars = list(vars)?;
    if vars.len() < 2 {
        return None;
    }
    Some((|| {
        let point = list(point).ok_or("Limit noktasını (a, b) biçiminde belirtin")?;
        if point.len() != vars.len() {
            return Err("Limit noktasının boyutu değişken sayısına eşit olmalı".to_string());
        }
        let point = point
            .iter()
            .map(|p| eval(&mathlist_to_expr(&crate::parse_auto(p))?, &Default::default()))
            .collect::<Result<Vec<_>, _>>()?;
        Ok((vars, point))
    })())
}

pub(super) fn vector_limit(body: &Expr, vars: &[String], point: &[f64]) -> Result<Expr, String> {
    finite(crate::calculus::multivariable_limit(body, vars, point))
}

pub(super) fn limit(body: &Expr, var: &str, point: LimitPoint) -> Result<Expr, String> {
    if matches!(body, Expr::Equation(..)) {
        return Err("Limit için bir ifade gerekli".into());
    }
    finite(symbolic_limit_exact(body, var, point))
}

fn finite(result: LimitResult) -> Result<Expr, String> {
    match result {
        LimitResult::Finite(value) if value.is_finite() => Ok(Expr::Num(value)),
        LimitResult::Symbolic(expr) => Ok(expr),
        LimitResult::Undefined(reason) => Err(reason),
        LimitResult::PosInfinity => Err("Limit +∞, sonlu bir değer yok".into()),
        LimitResult::NegInfinity => Err("Limit −∞, sonlu bir değer yok".into()),
        _ => Err("Sonlu limit hesaplanamadı".into()),
    }
}

/// Bounds for `\\iint` / `\\iiint` from the subscript region, in differential order.
/// Accepts a box `[a,b]\\times[c,d]` (intervals follow the differentials) or inequalities
/// `a \\le x \\le b, c \\le y \\le d` (bounds may depend on outer variables).
pub(super) fn integration_region(region: &MathList, order: &[String]) -> Result<Vec<(String, Expr, Expr)>, String> {
    let text = crate::export::to_unicode_plain(region);
    let parse = |t: &str| -> Result<Expr, String> {
        let t = t.trim();
        if t.is_empty() {
            return Err("Bölge sınırı boş".into());
        }
        mathlist_to_expr(&crate::parse_auto(t))
    };
    let interval_box = text.contains('×') || text.trim_start().starts_with('[');
    if interval_box {
        // `[a,b]^2` / `[a,b]³`: the same interval for every variable.
        let trimmed = text.trim();
        let power = [("^2", 2), ("²", 2), ("^3", 3), ("³", 3), ("^{2}", 2), ("^{3}", 3)]
            .iter()
            .find_map(|(suffix, n)| trimmed.strip_suffix(suffix).map(|base| (base.to_string(), *n)));
        let repeated;
        let text = match power {
            Some((base, n)) if base.trim_end().ends_with(']') => {
                repeated = vec![base.trim().to_string(); n].join("×");
                repeated.as_str()
            }
            _ => text.as_str(),
        };
        let parts: Vec<&str> = text.split('×').collect();
        if parts.len() != order.len() {
            return Err(format!("Bölgede {} aralık var, {} diferansiyel var", parts.len(), order.len()));
        }
        return parts
            .iter()
            .zip(order)
            .map(|(part, var)| {
                let inner = part.trim().trim_start_matches('[').trim_end_matches(']');
                let (lo, hi) = inner.split_once(',').ok_or("Aralık [a,b] biçiminde olmalı")?;
                Ok((var.clone(), parse(lo)?, parse(hi)?))
            })
            .collect();
    }
    let mut found: Vec<(String, Expr, Expr)> = Vec::new();
    for piece in text.split([',', ';']) {
        let normalized = piece.replace("<=", "≤").replace('<', "≤");
        let parts: Vec<&str> = normalized.split('≤').collect();
        let [lo, var, hi] = parts.as_slice() else {
            return Err(format!("Bölge koşulu a ≤ x ≤ b biçiminde olmalı: {}", piece.trim()));
        };
        found.push((var.trim().to_string(), parse(lo)?, parse(hi)?));
    }
    order
        .iter()
        .map(|v| {
            found
                .iter()
                .find(|(name, _, _)| name == v)
                .cloned()
                .ok_or_else(|| format!("{v} için bölge sınırı yok"))
        })
        .collect()
}

/// `∮_{|z-a|=r} f(z) dz` over the positively oriented circle, by the trapezoidal rule on
/// `z = a + r e^{iθ}` (exponentially accurate for integrands analytic near the circle).
/// The value is returned as `re + im·i` for the complex evaluator.
pub(super) fn contour_integral(body: &Expr, var: &str, path: &MathList) -> Result<Expr, String> {
    use crate::complex::{Complex, eval_complex};
    let text = to_unicode_plain(path).replace(' ', "");
    if text.contains('→') || text.contains(',') {
        return contour_general(body, var, path);
    }
    let (lhs, rhs) = text.split_once('=').ok_or("Yol |z-a|=r biçiminde olmalı")?;
    let inside = lhs
        .strip_prefix('|')
        .and_then(|t| t.strip_suffix('|'))
        .ok_or("Yol |z-a|=r biçiminde olmalı")?;
    let r = eval(&mathlist_to_expr(&crate::parse_auto(rhs))?, &Default::default())?;
    if !(r > 0.0 && r.is_finite()) {
        return Err("Çember yarıçapı pozitif olmalı".into());
    }
    // centre a from |z - a|: evaluate (z - a) at z = 0 and negate
    let shift = mathlist_to_expr(&crate::parse_auto(inside))?;
    let zero = std::collections::HashMap::from([(var.to_string(), Complex::new(0.0, 0.0))]);
    let center = Complex::new(0.0, 0.0) - eval_complex(&shift, &zero)?;
    let integrate = |n: usize| -> Result<Complex, String> {
        let mut acc = Complex::new(0.0, 0.0);
        for k in 0..n {
            let theta = std::f64::consts::TAU * k as f64 / n as f64;
            let w = Complex::new(r * theta.cos(), r * theta.sin());
            let z = center + w;
            let env = std::collections::HashMap::from([(var.to_string(), z)]);
            let f = eval_complex(body, &env)
                .map_err(|e| format!("İntegrand yol üzerinde tanımsız (yol bir kutuptan geçiyor): {e}"))?;
            if !(f.re.is_finite() && f.im.is_finite()) {
                return Err("İntegrand yol üzerinde tanımsız (yol bir kutuptan geçiyor)".into());
            }
            // dz = i w dθ
            acc = acc + f * Complex::new(0.0, 1.0) * w;
        }
        Ok(acc * Complex::new(std::f64::consts::TAU / n as f64, 0.0))
    };
    let coarse = integrate(512)?;
    let fine = integrate(2048)?;
    let scale = 1.0 + fine.abs();
    if (fine - coarse).abs() > 1e-8 * scale {
        return Err("Çizgi integrali yakınsamadı (yol bir tekilliğe çok yakın)".into());
    }
    Ok(complex_result(fine, scale))
}

fn complex_result(fine: crate::complex::Complex, scale: f64) -> Expr {
    let clean = |v: f64| if v.abs() < 1e-12 * scale { 0.0 } else { v };
    let (re, im) = (clean(fine.re), clean(fine.im));
    // Residue sums are usually rational multiples of π: show 2πi, πi/3, ... exactly.
    let pi_multiple = |v: f64| -> Expr {
        let q = v / std::f64::consts::PI;
        for den in 1..=24_i64 {
            let num = (q * den as f64).round();
            if num != 0.0 && (q * den as f64 - num).abs() < 1e-9 * (1.0 + q.abs() * den as f64) {
                let pi = Expr::Var("π".into());
                let coef = if den == 1 {
                    Expr::Num(num)
                } else {
                    Expr::Div(Box::new(Expr::Num(num)), Box::new(Expr::Num(den as f64)))
                };
                return Expr::Mul(Box::new(coef), Box::new(pi));
            }
        }
        Expr::Num(v)
    };
    let imag = Expr::Mul(Box::new(pi_multiple(im)), Box::new(Expr::Var("i".into())));
    match (re == 0.0, im == 0.0) {
        (true, true) => Expr::Num(0.0),
        (false, true) => Expr::Num(re),
        (true, false) => imag,
        (false, false) => Expr::Add(Box::new(Expr::Num(re)), Box::new(imag)),
    }
}

/// Line integral along `z: a → b → … ` (straight segments, closed or open) or a parametrised
/// curve `z = γ(t), a ≤ t ≤ b`, by composite Gauss–Legendre with step halving.
fn contour_general(body: &Expr, var: &str, path: &MathList) -> Result<Expr, String> {
    use crate::complex::{Complex, eval_complex};
    use std::collections::HashMap;
    let split = |nodes: &[Node], marks: &[&str]| -> Vec<Vec<Node>> {
        nodes
            .split(|n| matches!(n, Node::Symbol { display, .. } if marks.contains(&display.trim())))
            .map(<[Node]>::to_vec)
            .collect()
    };
    let parse = |t: &[Node]| mathlist_to_expr(&MathList::from_nodes(t.to_vec()));
    let plain = |t: &[Node]| to_unicode_plain(&MathList::from_nodes(t.to_vec())).trim().to_string();
    let none: HashMap<String, Complex> = HashMap::new();
    // Each piece: (γ, γ', parameter name, a, b)
    let mut pieces: Vec<(Expr, Expr, String, f64, f64)> = Vec::new();
    let mut points = split(&path.nodes, &["→"]);
    if points.len() > 1 {
        // optional `z:` in front of the first point
        if let [head, first] = &split(&points[0], &[":"])[..]
            && plain(head) == var
        {
            points[0] = first.clone();
        }
        let points = points
            .iter()
            .map(|p| parse(p).and_then(|e| eval_complex(&e, &none).map(|_| e)))
            .collect::<Result<Vec<_>, _>>()?;
        for w in points.windows(2) {
            let step = Expr::Sub(Box::new(w[1].clone()), Box::new(w[0].clone()));
            let line = Expr::Add(
                Box::new(w[0].clone()),
                Box::new(Expr::Mul(Box::new(Expr::Var("t".into())), Box::new(step.clone()))),
            );
            pieces.push((line, step, "t".into(), 0.0, 1.0));
        }
    } else {
        let usage = "Yol |z-a|=r, a → b → c veya z = γ(t), a ≤ t ≤ b biçiminde olmalı";
        let halves = split(&path.nodes, &[","]);
        let [curve, range] = &halves[..] else { return Err(usage.into()) };
        let sides = split(curve, &["="]);
        let [name, curve] = &sides[..] else { return Err(usage.into()) };
        let range = split(range, &["≤", "⩽", "<="]);
        let [lo, t, hi] = &range[..] else { return Err(usage.into()) };
        if plain(name) != var {
            return Err(usage.into());
        }
        let gamma = parse(curve)?;
        let t = plain(t);
        let real = |e: &[Node]| parse(e).and_then(|e| eval(&e, &Default::default()));
        let slope = crate::cas::differentiate(&gamma, &t)?;
        pieces.push((gamma, slope, t, real(lo)?, real(hi)?));
    }
    let undefined = "İntegrand yol üzerinde tanımsız (yol bir kutuptan geçiyor)";
    // 8-point Gauss–Legendre on [-1, 1]
    const NODES: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    ];
    let integrate = |panels: usize| -> Result<(Complex, f64), String> {
        let (mut acc, mut size) = (Complex::new(0.0, 0.0), 0.0);
        for (gamma, slope, t, a, b) in &pieces {
            let h = (b - a) / panels as f64;
            for k in 0..panels {
                let mid = a + (k as f64 + 0.5) * h;
                for (x, w) in NODES.iter().flat_map(|&(x, w)| [(x, w), (-x, w)]) {
                    let at = HashMap::from([(t.clone(), Complex::from_real(mid + x * h / 2.0))]);
                    let z = eval_complex(gamma, &at)?;
                    let f = eval_complex(body, &HashMap::from([(var.to_string(), z)])).map_err(|_| undefined)?;
                    let term = f * eval_complex(slope, &at)? * Complex::from_real(w * h / 2.0);
                    if !(term.re.is_finite() && term.im.is_finite()) {
                        return Err(undefined.into());
                    }
                    acc = acc + term;
                    size += term.abs();
                }
            }
        }
        Ok((acc, size))
    };
    // The absolute integral must settle too: a pole on the path can cancel by symmetry.
    let (mut last, mut last_size) = integrate(8)?;
    for level in 4..=11 {
        let (next, size) = integrate(1 << level)?;
        if (next - last).abs() <= 1e-12 * (1.0 + size) && (size - last_size).abs() <= 1e-4 * (1.0 + size) {
            return Ok(complex_result(next, 1.0 + size));
        }
        (last, last_size) = (next, size);
    }
    Err("Çizgi integrali yakınsamadı (yol bir tekilliğe çok yakın)".into())
}

#[cfg(test)]
mod tests {
    use crate::{eval, mathlist_to_expr, parse_auto};

    #[test]
    fn calculus_operators() {
        let env = [
            ("x".to_owned(), 2.),
            ("y".to_owned(), 3.),
            ("z".to_owned(), 4.),
            ("d".to_owned(), 6.),
        ]
        .into();
        for (source, expected) in [
            (r"\lim_{x\to 0^{+}}\frac{\left|x\right|}{x}", 1.),
            (r"\lim_{x\to 0^{-}}\frac{\left|x\right|}{x}", -1.),
            (r"\lim_{t\to-\infty}\frac{2t+1}{4t-1}", 0.5),
            ("limit(sin(x)/x,x,0)", 1.),
            (r"\iint x\,\mathrm{d}x\,\mathrm{d}y", 6.),
            (r"\iiint 1\,dx\,dy\,dz", 24.),
            (r"\frac{\partial}{\partial x}\left(x^2 y\right)", 12.),
            (
                r"\frac{\mathrm{d}^{3}}{\mathrm{d}x^{3}}\left(x^4\right)",
                48.,
            ),
            (r"\frac{d}{x}", 3.), // ordinary fractions keep their original meaning
        ] {
            let expr =
                mathlist_to_expr(&parse_auto(source)).unwrap_or_else(|e| panic!("{source}: {e}"));
            assert_eq!(eval(&expr, &env).unwrap(), expected, "{source}");
        }
    }
}
