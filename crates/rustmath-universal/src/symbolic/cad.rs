//! Two-dimensional CAD for one inequality A(t)x²+B(t)x+C(t) <[=] 0.
//! The projection includes degree drops as well as the discriminant.
use super::*;

fn coefficients(e: &Expr, x: &str, t: &str) -> Option<[P; 4]> {
    let m = M::from_expr(e)?;
    let mut polys = [P::zero(), P::zero(), P::zero()];
    for (mut term, c) in m.terms {
        let i = term.remove(x).unwrap_or(0) as usize;
        let j = term.remove(t).unwrap_or(0);
        if !term.is_empty() || i > 2 || j > 6 {
            return None;
        }
        polys[i] = polys[i].add(&P::var().pow(j)?.scale(c)?)?;
    }
    let [c, b, a] = polys;
    let d = b.mul(&b)?.sub(&a.mul(&c)?.scale(R::from_int(4))?)?;
    Some([a, b, c, d])
}

fn projection(ps: &[P]) -> Option<P> {
    let mut out = P::constant(R::from_int(1));
    for p in ps.iter().filter(|p| p.degree() > 0) {
        let square = p.div_rem(&p.gcd(&p.derivative()?)?)?.0;
        out = out.mul(&square.div_rem(&out.gcd(&square)?)?.0)?.monic()?;
    }
    Some(out)
}

fn lift([a, b, c, d]: [i128; 4], closed: bool) -> String {
    let all = "ℝ".to_string();
    let none = "∅".to_string();
    let (l, r) = if closed { ("[", "]") } else { ("(", ")") };
    if a == 0 {
        return match b {
            0 if c < 0 || c == 0 && closed => all,
            0 => none,
            1 => format!("(-∞, -C/B{r}"),
            _ => format!("{l}-C/B, +∞)"),
        };
    }
    match (d, a, closed) {
        (-1, 1, _) | (0, 1, false) => none,
        (-1, -1, _) | (0, -1, true) => all,
        (0, 1, true) => "{-B/(2A)}".into(),
        (0, -1, false) => "ℝ ∖ {-B/(2A)}".into(),
        (_, 1, _) => format!("{l}r₁, r₂{r}"),
        _ => format!("(-∞, r₁{r} ∪ {l}r₂, +∞)"),
    }
}

pub(super) fn solve(args: &[&str], out: &mut Answer) -> Run {
    let &[s, x, t] = args else {
        return Err(syntax());
    };
    variable(x)?;
    variable(t)?;
    if x == t {
        return Err(syntax());
    }
    let Expr::Compare(l, op, r) = exact_input(s)? else {
        return Err(syntax());
    };
    use rm::CmpOp::*;
    let e = match op {
        Lt | Le => Expr::Sub(l, r),
        Gt | Ge => Expr::Sub(r, l),
        _ => return Err(syntax()),
    };
    let closed = matches!(op, Le | Ge);
    let ps = coefficients(&e, x, t).ok_or_else(|| {
        missing(
            "CAD için bilinmeyenin derecesi en çok 2, parametrenin derecesi en çok 6 olmalı".into(),
        )
    })?;
    let cuts = RealAlgebraic::roots(&projection(&ps).ok_or_else(limit)?).ok_or_else(limit)?;
    let labels: Vec<_> = cuts.iter().map(|c| c.label(t)).collect();
    out.variable = x.into();
    out.variables = vec![x.into(), t.into()];
    out.step("A, B, C ve diskriminantın gerçek kökleriyle izdüşüm ve hücreleri kaldırma");
    let mut rows = vec![];
    let mut emit = |cell: String, sign: &dyn Fn(&P) -> Option<i128>| -> Run {
        let mut signs = [0; 4];
        for (s, p) in signs.iter_mut().zip(&ps) {
            *s = sign(p).ok_or_else(limit)?
        }
        rows.push(vec![cell, lift(signs, closed)]);
        Ok(())
    };
    let one = R::from_int(1);
    for i in 0..=cuts.len() {
        let prev = i.checked_sub(1);
        let a = prev.map(|j| cuts[j].interval().1);
        let b = cuts.get(i).map(|z| z.interval().0);
        let sample = match (a, b) {
            (None, None) => R::from_int(0),
            (None, Some(b)) => (b - one).ok_or_else(limit)?,
            (Some(a), None) => (a + one).ok_or_else(limit)?,
            (Some(a), Some(b)) => {
                ((a + b).ok_or_else(limit)? / R::from_int(2)).ok_or_else(limit)?
            }
        };
        let left = prev.map(|j| labels[j].as_str()).unwrap_or("-∞");
        let right = labels.get(i).map(String::as_str).unwrap_or("+∞");
        emit(format!("({left}, {right})"), &|p| {
            Some(p.eval_rational(sample)?.signum())
        })?;
        if let Some(cut) = cuts.get(i) {
            emit(format!("{{{right}}}"), &|p| cut.sign_of(p))?;
        }
    }
    let defs = format!(
        "A={}, B={}, C={}, D=B²−4AC, r₁=−B/(2A)−√D/(2|A|), r₂=−B/(2A)+√D/(2|A|)",
        tex(&ps[0].to_expr(t)),
        tex(&ps[1].to_expr(t)),
        tex(&ps[2].to_expr(t))
    );
    let text = rows
        .iter()
        .map(|r| format!("{t} ∈ {} ⇒ {x} ∈ {}", r[0], r[1]))
        .collect::<Vec<_>>()
        .join("\n");
    out.components = rows;
    out.success(format!("{defs}\n{text}"), Evidence::Exact);
    Ok(())
}
