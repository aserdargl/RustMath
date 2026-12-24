//! Structured solutions for editor, clipboard and worksheet consumers.
use super::{discriminant, extract_quadratic_coeffs, fmt_clean, interval_answer};
use crate::cas::CmpOp;
use crate::{Expr, MathList, Node, expr_to_mathlist, simplify, to_unicode_plain};

pub struct MathSolution {
    pub title: String,
    pub steps: Vec<(String, MathList)>,
    pub answer: MathList,
}

pub fn text(s: &str) -> MathList {
    MathList::from_nodes(s.chars().map(Node::char_symbol).collect())
}

fn append(mut a: MathList, b: MathList) -> MathList {
    a.nodes.extend(b.nodes);
    a
}

fn assigned(var: &str, rhs: MathList) -> MathList {
    append(text(&format!("{var}=")), rhs)
}

impl MathSolution {
    fn new(title: &str, expr: &Expr) -> Self {
        Self {
            title: title.to_owned(),
            steps: vec![("Başlangıç".into(), expr_to_mathlist(expr))],
            answer: MathList::new(),
        }
    }
    fn finish(mut self, rule: &str, answer: MathList) -> Self {
        self.steps.push((rule.into(), answer.clone()));
        self.answer = answer;
        self
    }
    pub fn description(&self) -> String {
        self.steps
            .iter()
            .enumerate()
            .map(|(i, (rule, math))| format!("{}. {rule} → {}", i + 1, to_unicode_plain(math)))
            .collect::<Vec<_>>()
            .join("\n")
    }
}

pub fn simplify_math(expr: &Expr) -> MathSolution {
    let mut sol = MathSolution::new("Adım Adım Sadeleştirme", expr);
    let safe = simplify(expr);
    if safe != crate::simplify_algebraic(expr) {
        return sol.finish("Tanım kümesi korunur", expr_to_mathlist(&safe));
    }
    let combined = super::combine_like_terms(&safe, &mut Vec::new());
    if combined != safe {
        sol.steps.push((
            "Benzer terimler birleştirilir".into(),
            expr_to_mathlist(&combined),
        ));
    }
    sol.finish("Sonuç", expr_to_mathlist(&simplify(&combined)))
}

pub fn derivative_math(expr: &Expr, var: &str) -> Result<MathSolution, String> {
    let mut sol = MathSolution::new(&format!("Adım Adım Türev ({var})"), expr);
    let expr = match expr {
        Expr::Equation(_, rhs) => rhs.as_ref(),
        e => e,
    };
    let d = crate::differentiate(expr, var)?;
    let rule = match expr {
        Expr::Mul(..) => "Çarpım kuralı",
        Expr::Div(..) => "Bölüm kuralı",
        Expr::Pow(..) => "Kuvvet kuralı",
        Expr::Call(..) => "Zincir kuralı",
        Expr::Add(..) | Expr::Sub(..) => "Terim terim türev",
        _ => "Türev",
    };
    sol.steps.push((rule.into(), expr_to_mathlist(&d)));
    Ok(sol.finish("Sadeleştirme", expr_to_mathlist(&simplify(&d))))
}

pub fn inequality_math(expr: &Expr, var: &str) -> Result<MathSolution, String> {
    let Expr::Compare(lhs, op, rhs) = expr else {
        return Err("Eşitsizlik bekleniyor".into());
    };
    if matches!(op, CmpOp::Eq | CmpOp::Ne) {
        return Err("Eşitsizlik için <, ≤, > veya ≥ kullanın".into());
    }
    let standard = simplify(&Expr::Sub(lhs.clone(), rhs.clone()));
    let (a, b, c) = extract_quadratic_coeffs(&standard, var)
        .ok_or("Doğrusal veya ikinci derece eşitsizlik bekleniyor")?;
    let mut sol = MathSolution::new("Eşitsizlik çözümü", expr);
    sol.steps.push((
        "Standart biçim".into(),
        expr_to_mathlist(&Expr::Compare(
            Box::new(standard),
            *op,
            Box::new(Expr::Num(0.)),
        )),
    ));
    let result = interval_answer(*op, a, b, c, var, true, &mut Vec::new());
    Ok(sol.finish("İşaret analizi", text(&result)))
}

fn inverse(lhs: &Expr, rhs: &Expr, var: &str) -> Option<MathList> {
    let x = Expr::Var(var.into());
    let exact = |e: &Expr| crate::eval_exact_rational(e, &Default::default());
    let c = exact(rhs)?;
    let bin = |a: Expr, b: Expr| (Box::new(a), Box::new(b));
    if let Expr::Pow(base, exp) = lhs
        && **exp == x
    {
        let b = exact(base)?;
        if b.num <= 0 || b.num == b.den {
            return None;
        }
        if c.num <= 0 {
            return Some(text("∅"));
        }
        let mut power = crate::Rational::from_int(1);
        let sign = if (c.num > c.den) == (b.num > b.den) {
            1
        } else {
            -1
        };
        for k in 0..=127 {
            if power == c {
                return Some(text(&format!("{var}={}", k * sign)));
            }
            let Some(next) = (if sign == 1 { power * b } else { power / b }) else {
                break;
            };
            power = next;
        }
        let ln = |r| {
            Box::new(Expr::Call(
                "ln".into(),
                Box::new(crate::poly::rational_to_expr(r)),
            ))
        };
        return Some(assigned(var, expr_to_mathlist(&Expr::Div(ln(c), ln(b)))));
    }
    if let Expr::Call(name, arg) = lhs
        && **arg == x
    {
        let val = c.to_f64();
        let argument = crate::poly::rational_to_expr(c);
        if name == "sin" {
            if val.abs() > 1. {
                return Some(text("∅"));
            }
            let k = if var == "k" { "m" } else { "k" };
            let mut result = assigned(var, MathList::new());
            if c.num != 0 {
                let (base, exp) = bin(Expr::Num(-1.), Expr::Var(k.into()));
                result
                    .nodes
                    .extend(expr_to_mathlist(&Expr::Pow(base, exp)).nodes);
                result.nodes.extend(
                    expr_to_mathlist(&Expr::Call("arcsin".into(), Box::new(argument))).nodes,
                );
                result.push(Node::char_symbol('+'));
            }
            return Some(append(result, text(&format!("{k}π, {k}∈ℤ"))));
        }
        let answer = match name.as_str() {
            "ln" => Expr::Pow(Box::new(Expr::Var("e".into())), Box::new(argument)),
            "exp" if val > 0. => Expr::Call("ln".into(), Box::new(argument)),
            "sqrt" if val >= 0. => {
                simplify(&Expr::Pow(Box::new(argument), Box::new(Expr::Num(2.))))
            }
            "cos" if val.abs() <= 1. => Expr::Call("arccos".into(), Box::new(argument)),
            "tan" => Expr::Call("arctan".into(), Box::new(argument)),
            "exp" | "sqrt" | "cos" => return Some(text("∅")),
            _ => return None,
        };
        let mut solution = assigned(var, expr_to_mathlist(&answer));
        if matches!(name.as_str(), "cos" | "tan") {
            let k = if var == "k" { "m" } else { "k" };
            if name == "cos" {
                solution
                    .nodes
                    .insert(var.chars().count() + 1, Node::char_symbol('±'))
            }
            solution = append(
                solution,
                text(&format!(
                    "+{}{k}π, {k}∈ℤ",
                    if name == "cos" { "2" } else { "" }
                )),
            );
        }
        return Some(solution);
    }
    None
}

pub fn solve_math(expr: &Expr, var: &str) -> Result<MathSolution, String> {
    let mut sol = MathSolution::new(&format!("Denklem çözümü ({var})"), expr);
    let (lhs, rhs) = match expr {
        Expr::Equation(l, r) => (l.as_ref(), r.as_ref()),
        e => (e, &Expr::Num(0.)),
    };
    let standard = simplify(&Expr::Sub(Box::new(lhs.clone()), Box::new(rhs.clone())));
    sol.steps.push((
        "Standart biçim".into(),
        append(expr_to_mathlist(&standard), text("=0")),
    ));
    if let Some((a, b, c)) = extract_quadratic_coeffs(&standard, var) {
        if a == 0.0 {
            if b == 0.0 {
                return Ok(sol.finish("Sabit ifade", text(if c == 0.0 { "ℝ" } else { "∅" })));
            }
            let result = crate::poly::UniPoly::from_expr(&standard, var)
                .filter(|p| p.degree() == 1)
                .and_then(|p| -p.coeffs[0] / p.coeffs[1])
                .map(|r| expr_to_mathlist(&crate::poly::rational_to_expr(r)))
                .unwrap_or_else(|| text(&fmt_clean(-c / b)));
            return Ok(sol.finish("Katsayıya bölme", assigned(var, result)));
        }
        let disc = discriminant(a, b, c);
        sol.steps.push((
            "Diskriminant".into(),
            text(&format!("Δ={}", fmt_clean(disc))),
        ));
        let result = if disc == 0.0 {
            fmt_clean(-b / (2. * a))
        } else if disc < 0. {
            format!(
                "{}±{}i",
                fmt_clean(-b / (2. * a)),
                fmt_clean((-disc).sqrt() / (2. * a.abs()))
            )
        } else {
            format!(
                "{}, {var}={}",
                fmt_clean((-b - disc.sqrt()) / (2. * a)),
                fmt_clean((-b + disc.sqrt()) / (2. * a))
            )
        };
        return Ok(sol.finish("İkinci derece kökleri", assigned(var, text(&result))));
    }
    if let Some(root) = inverse(lhs, rhs, var).or_else(|| inverse(rhs, lhs, var)) {
        return Ok(sol.finish("Ters fonksiyon", root));
    }
    if let Some(mut poly) = crate::poly::UniPoly::from_expr(&standard, var)
        && poly.degree() > 2
    {
        let mut exact = MathList::new();
        for r in poly.rational_roots() {
            let factor = crate::poly::UniPoly::from_coeffs(vec![-r, crate::Rational::from_int(1)]);
            let mut found = false;
            while poly.degree() > 0 {
                let Some((quot, rem)) = poly.div_rem(&factor) else {
                    break;
                };
                if !rem.is_zero() || quot.degree() >= poly.degree() {
                    break;
                }
                poly = quot;
                found = true;
            }
            if found {
                if !exact.is_empty() {
                    exact.push(Node::char_symbol(','))
                }
                let term = assigned(var, expr_to_mathlist(&crate::poly::rational_to_expr(r)));
                exact = append(exact, term);
            }
        }
        if !exact.is_empty() && poly.degree() <= 2 {
            if poly.degree() > 0 {
                let remaining = solve_math(&poly.to_expr(var), var)?;
                exact.push(Node::char_symbol(','));
                exact = append(exact, remaining.answer);
            }
            return Ok(sol.finish("Rasyonel kökler ve kalan çarpan", exact));
        }
    }
    let roots = crate::find_roots(expr, var, &Default::default());
    if roots.is_empty() {
        return Err("Analitik veya sayısal reel kök bulunamadı".into());
    }
    let list = roots
        .into_iter()
        .map(fmt_clean)
        .collect::<Vec<_>>()
        .join(", ");
    let note = crate::cas::search_note(expr, var).map(|n| format!(" ({n})")).unwrap_or_default();
    Ok(sol.finish("Sayısal kökler", text(&format!("{var}≈{{{list}}}{note}"))))
}
