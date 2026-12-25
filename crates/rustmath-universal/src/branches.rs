//! Invertible forms and monotone pieces. Keep checks on the original AST.
use super::*;
use rm::{Complex, poly::UniPoly};
use std::f64::consts::{E, PI, TAU};

fn affine(e: &Expr, v: &str) -> Option<(f64, f64)> {
    let p = UniPoly::from_expr(e, v)?;
    (p.degree() == 1).then(|| (p.coeffs[1].to_f64(), p.coeffs[0].to_f64()))
}

pub(super) fn solve(e: &Expr, q: &Request, a: &mut Answer) -> Option<()> {
    if q.domain == Domain::Integer || q.assumptions.contains_key(&a.variable) {
        return None;
    }
    let Expr::Equation(l, r) = e else { return None };
    for (lhs, rhs) in [(l.as_ref(), r.as_ref()), (r, l)] {
        let v = a.variable.clone();
        if q.domain == Domain::Real
            && let Expr::Call(f, arg) = lhs
            && matches!(f.as_str(), "sin" | "cos")
            && matches!(arg.as_ref(),Expr::Var(s) if s==&v)
            && let Some((slope, offset)) = affine(rhs, &v)
        {
            let (xs, lo, hi) = trig_line(f, slope, offset, q.bounds)?;
            let verified = checked(e, &v, xs)?;
            a.step(format!("|{f}({v})| ≤ 1 ⇒ {lo} ≤ {v} ≤ {hi}"));
            a.step(format!(
                "Türevin sıfırlarında böl, monoton aralıklarda ikiye bölme: {} kök",
                verified.len()
            ));
            a.roots = verified;
            roots::finish(a, Evidence::Numeric);
            a.partial(
                Reason::IncompleteSearch,
                "Kritik noktalardaki işaretler kayan noktalı sayılarla hesaplandı",
            );
            return Some(());
        }
        if q.domain == Domain::Real
            && let Expr::Call(f, arg) = lhs
            && f == "sqrt"
            && let Some(line) = UniPoly::from_expr(rhs, &v)
            && line.degree() == 1
            && let Some(rad) = UniPoly::from_expr(arg, &v)
            && rad.degree() <= 1
        {
            let p = line.pow(2)?.sub(&rad)?;
            let mut xs = p.rational_roots();
            xs.sort();
            xs.dedup();
            // Do not infer completeness from an empty rational-root search.
            if xs.len() != 2 {
                continue;
            }
            let mut trace = vec![format!(
                "{} ≥ 0 olmalı. İki tarafın karesini al: ({})² = {}",
                tex(rhs),
                tex(rhs),
                tex(arg)
            )];
            let mut valid = vec![];
            for x in xs {
                let y = line.eval_rational(x)?;
                if rad.eval_rational(x)? != (y * y)? {
                    return None;
                }
                if y.num < 0 {
                    trace.push(format!("{v}={x} elendi: sağ taraf {y} < 0"));
                    continue;
                }
                let re = x.to_f64();
                let residual = verification::residual(e, &v, Complex::from_real(re)).ok()?;
                trace.push(format!("{v}={x}: √({}) = {y}", rad.eval_rational(x)?));
                valid.push(Root {
                    re,
                    im: 0.,
                    exact: Some(x.to_string()),
                    residual,
                });
            }
            a.trace.extend(trace);
            a.roots = valid;
            if a.roots.is_empty() {
                a.success("∅".into(), Evidence::Exact);
                a.status = Status::NoSolution
            } else {
                roots::finish(a, Evidence::Exact);
            }
            return Some(());
        }
        if !names(rhs).is_empty() {
            continue;
        }
        let c = rm::eval(rhs, &HashMap::new()).ok()?;
        if !c.is_finite() {
            continue;
        }
        if let Expr::Call(f, arg) = lhs
            && let Some((m, b)) = affine(arg, &v)
        {
            let target = tex(rhs);
            if q.domain == Domain::Complex && f == "exp" && c != 0. {
                let sign = rm::eval_exact_big_rational(rhs, &HashMap::new())?.signum();
                if sign == 0 {
                    return None;
                }
                let k = if v == "k" { "j" } else { "k" };
                let phase = if sign < 0 {
                    format!("(2{k}+1)")
                } else {
                    format!("2{k}")
                };
                let p = UniPoly::from_expr(arg, &v)?;
                let (m, b) = (p.coeffs[1], p.coeffs[0]);
                a.step(format!(
                    "Üstel fonksiyonun periyodu 2πi, argüman {} mod 2π",
                    if sign < 0 { "π" } else { "0" }
                ));
                a.success(format!(r"{v}=\frac{{\ln|{target}|+{phase}\pi i-({b})}}{{{m}}},\quad {k}\in\mathbb{{Z}}"),Evidence::Symbolic);
                return Some(());
            }
            if q.domain != Domain::Real {
                continue;
            }
            let (value, op) = match f.as_str() {
                "exp" if c > 0. => (c.ln(), "ln"),
                "ln" => (c.exp(), "exp"),
                "sqrt" if c >= 0. => (c * c, "kare"),
                _ => continue,
            };
            let x = (value - b) / m;
            if !value.is_finite()
                || (f == "ln" && value == 0.)
                || (f == "sqrt" && c != 0. && value == 0.)
            {
                continue;
            }
            let verified = checked(e, &v, vec![x])?;
            a.step(format!("İki tarafa {op} uygula: {m}·{v}+({b}) ≈ {value}"));
            a.step(format!(
                "{v} ≈ ({value}−({b}))/{m}, kalan {}",
                verified[0].residual
            ));
            a.roots = verified;
            roots::finish(a, Evidence::Numeric);
            return Some(());
        }
        if let Expr::Mul(u, w) = lhs {
            for (x, exp) in [(u, w), (w, u)] {
                if !matches!(x.as_ref(),Expr::Var(s) if s==&v) {
                    continue;
                }
                let Expr::Call(f, arg) = exp.as_ref() else {
                    continue;
                };
                if f != "exp" {
                    continue;
                }
                let (m, b) = affine(arg, &v)?;
                if q.domain == Domain::Complex {
                    let c = rm::eval_exact_big_rational(rhs, &HashMap::new())?;
                    if c.is_zero() {
                        let residual = verification::residual(e, &v, Complex::ZERO).ok()?;
                        a.roots.push(Root {
                            re: 0.,
                            im: 0.,
                            exact: Some("0".into()),
                            residual,
                        });
                        a.step("Karmaşık üstel fonksiyon sıfır olamaz");
                        roots::finish(a, Evidence::Exact);
                    } else {
                        let p = UniPoly::from_expr(arg, &v)?;
                        let (m, b) = (p.coeffs[1], p.coeffs[0]);
                        let k = if v == "k" { "j" } else { "k" };
                        a.step(format!("u=({m})·{v}, u exp(u)=({m})·({c}) exp(−({b}))"));
                        a.step("Lambert W fonksiyonunun tüm tam sayı indisli dallarını al");
                        a.success(format!(r"{v}=\frac{{W_{{{k}}}(({m})({c})\exp(-({b})))}}{{{m}}},\quad {k}\in\mathbb{{Z}}"),Evidence::Symbolic);
                    }
                    return Some(());
                }
                let z = m * c * (-b).exp();
                if !z.is_finite() || z < -1. / E || (z == 0. && c != 0.) {
                    continue;
                }
                let mut branches = vec![0];
                if z < 0. && z > -1. / E {
                    branches.push(-1)
                }
                let mut xs = vec![];
                for &k in &branches {
                    let t = rm::special::lambertw_branch(k, z).ok()?;
                    xs.push(t / m);
                }
                let verified = checked(e, &v, xs)?;
                if verified.len() != branches.len() {
                    continue;
                }
                a.step(format!("u={m}·{v}, u exp(u)={z}"));
                a.step(format!("{v}=Wₖ({z})/{m}, k ∈ {branches:?}"));
                a.roots = verified;
                roots::finish(a, Evidence::Numeric);
                return Some(());
            }
        }
    }
    None
}

fn checked(e: &Expr, v: &str, mut xs: Vec<f64>) -> Option<Vec<Root>> {
    if xs.is_empty() {
        return None;
    }
    xs.sort_by(f64::total_cmp);
    xs.dedup();
    xs.into_iter()
        .map(|re| {
            if !re.is_finite() {
                return None;
            }
            let residual = verification::residual(e, v, Complex::from_real(re)).ok()?;
            Some(Root {
                re,
                im: 0.,
                exact: None,
                residual,
            })
        })
        .collect()
}

fn trig_line(name: &str, m: f64, b: f64, bounds: Option<[f64; 2]>) -> Option<(Vec<f64>, f64, f64)> {
    let (p, q) = ((-1. - b) / m, (1. - b) / m);
    let (mut lo, mut hi) = (p.min(q), p.max(q));
    if let Some([l, h]) = bounds {
        lo = lo.max(l);
        hi = hi.min(h);
    }
    if lo >= hi || lo.abs().max(hi.abs()) > 1e10 || hi - lo > TAU * 4096. {
        return None;
    }
    let sin = name == "sin";
    let f = |x: f64| (if sin { x.sin() } else { x.cos() }) - m.mul_add(x, b);
    let mut cuts = vec![lo, hi];
    if m.abs() <= 1. {
        let shift = if sin { 0. } else { PI / 2. };
        for base in [m.acos() - shift, -m.acos() - shift] {
            for k in ((lo - base) / TAU).ceil() as i64..=((hi - base) / TAU).floor() as i64 {
                let x = base + TAU * k as f64;
                if lo < x && x < hi {
                    cuts.push(x)
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut xs: Vec<_> = cuts.iter().copied().filter(|&x| f(x) == 0.).collect();
    for pair in cuts.windows(2) {
        let (mut l, mut h) = (pair[0], pair[1]);
        let y = f(l);
        if y == 0. || f(h) == 0. || y.signum() == f(h).signum() {
            continue;
        }
        for _ in 0..100 {
            let mid = l.midpoint(h);
            if mid == l || mid == h {
                break;
            }
            let t = f(mid);
            if t == 0. {
                l = mid;
                h = mid;
                break;
            }
            if t.signum() == y.signum() {
                l = mid
            } else {
                h = mid
            }
        }
        xs.push(l.midpoint(h));
    }
    Some((xs, lo, hi))
}
