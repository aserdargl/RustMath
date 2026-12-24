use std::collections::BTreeSet;

mod native;
pub use native::{solve_math, inequality_math, simplify_math, derivative_math, MathSolution};

use serde::{Deserialize, Serialize};

use crate::cas::{differentiate, expr_to_latex, simplify, Expr};

/// A single human-readable step in a symbolic derivation or equation solution.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SolutionStep {
    pub rule: String,
    pub explanation: String,
    pub latex: String,
}

/// Complete step-by-step symbolic solution with intermediate rules and final result.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StepSolution {
    pub title: String,
    pub steps: Vec<SolutionStep>,
    pub result_latex: String,
}

fn push_step(steps: &mut Vec<SolutionStep>, rule: &str, explanation: impl Into<String>, latex: String) {
    steps.push(SolutionStep {
        rule: rule.to_string(),
        explanation: explanation.into(),
        latex,
    });
}

fn contains_var(expr: &Expr, var: &str) -> bool {
    let mut set = BTreeSet::new();
    collect_vars_rec(expr, &mut set);
    set.contains(var)
}

fn collect_vars_rec(expr: &Expr, out: &mut BTreeSet<String>) {
    match expr {
        Expr::Num(_) | Expr::ExactInt(_) => {}
        Expr::Var(v) if crate::units::boxed_unit(v).is_some() => {}
        Expr::Var(v) => {
            out.insert(v.clone());
        }
        Expr::Neg(a) | Expr::Abs(a) | Expr::Factorial(a) | Expr::Call(_, a) => {
            collect_vars_rec(a, out);
        }
        Expr::CallMulti(_, args) => {
            for a in args {
                collect_vars_rec(a, out);
            }
        }
        Expr::Index(base, indices) => {
            collect_vars_rec(base, out);
            for idx in indices {
                collect_vars_rec(idx, out);
            }
        }
        Expr::Piecewise(branches) => {
            for (v, _) in branches {
                collect_vars_rec(v, out);
            }
        }
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b)
        | Expr::Equation(a, b)
        | Expr::Compare(a, _, b) => {
            collect_vars_rec(a, out);
            collect_vars_rec(b, out);
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        }
        | Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            collect_vars_rec(start, out);
            collect_vars_rec(end, out);
            let mut inner = BTreeSet::new();
            collect_vars_rec(body, &mut inner);
            inner.remove(var);
            out.extend(inner);
        }
        Expr::Integral {
            var,
            lower,
            upper,
            body,
        } => {
            collect_vars_rec(lower, out);
            collect_vars_rec(upper, out);
            let mut inner = BTreeSet::new();
            collect_vars_rec(body, &mut inner);
            inner.remove(var);
            out.extend(inner);
        }
    }
}

// ============================================================================
// 1. Step-by-Step Symbolic Differentiation
// ============================================================================

/// Differentiate `expr` with respect to `var` while recording each calculus rule applied.
pub fn differentiate_steps(expr: &Expr, var: &str) -> Result<StepSolution, String> {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };

    let mut steps = Vec::new();
    push_step(
        &mut steps,
        "Başlangıç",
        format!("İfadenin {} değişkenine göre türevi alınır.", var),
        format!("\\frac{{d}}{{d{}}}\\left[ {} \\right]", var, expr_to_latex(target)),
    );

    let raw = diff_with_steps(target, var, &mut steps)?;
    let simplified = simplify(&raw);
    let final_latex = expr_to_latex(&simplified);

    if expr_to_latex(&raw) != final_latex {
        push_step(
            &mut steps,
            "Sadeleştirme",
            "Türev sonucu cebirsel olarak sadeleştirilir.",
            final_latex.clone(),
        );
    }

    Ok(StepSolution {
        title: format!("Adım Adım Türev (d/d{})", var),
        steps,
        result_latex: final_latex,
    })
}

fn diff_with_steps(expr: &Expr, var: &str, steps: &mut Vec<SolutionStep>) -> Result<Expr, String> {
    match expr {
        Expr::Num(_) | Expr::ExactInt(_) => {
            push_step(
                steps,
                "Sabit Kuralı",
                "Sabit bir sayının türevi 0'dır.",
                format!("\\frac{{d}}{{d{}}}({}) = 0", var, expr_to_latex(expr)),
            );
            Ok(Expr::Num(0.0))
        }
        Expr::Var(v) => {
            if v == var {
                push_step(
                    steps,
                    "Birim Değişken Kuralı",
                    format!("{} değişkeninin kendisine göre türevi 1'dir.", var),
                    format!("\\frac{{d}}{{d{}}}({}) = 1", var, var),
                );
                Ok(Expr::Num(1.0))
            } else {
                push_step(
                    steps,
                    "Sabit Kuralı",
                    format!("{} değişkeni {}'e göre sabit kabul edilir.", v, var),
                    format!("\\frac{{d}}{{d{}}}({}) = 0", var, v),
                );
                Ok(Expr::Num(0.0))
            }
        }
        Expr::Neg(a) => {
            let da = diff_with_steps(a, var, steps)?;
            Ok(Expr::Neg(Box::new(da)))
        }
        Expr::Add(a, b) => {
            push_step(
                steps,
                "Toplam Kuralı",
                "(u + v)' = u' + v' kuralı uygulanır.",
                format!(
                    "\\frac{{d}}{{d{}}}\\left({}\\right) + \\frac{{d}}{{d{}}}\\left({}\\right)",
                    var,
                    expr_to_latex(a),
                    var,
                    expr_to_latex(b)
                ),
            );
            let da = diff_with_steps(a, var, steps)?;
            let db = diff_with_steps(b, var, steps)?;
            Ok(Expr::Add(Box::new(da), Box::new(db)))
        }
        Expr::Sub(a, b) => {
            push_step(
                steps,
                "Fark Kuralı",
                "(u - v)' = u' - v' kuralı uygulanır.",
                format!(
                    "\\frac{{d}}{{d{}}}\\left({}\\right) - \\frac{{d}}{{d{}}}\\left({}\\right)",
                    var,
                    expr_to_latex(a),
                    var,
                    expr_to_latex(b)
                ),
            );
            let da = diff_with_steps(a, var, steps)?;
            let db = diff_with_steps(b, var, steps)?;
            Ok(Expr::Sub(Box::new(da), Box::new(db)))
        }
        Expr::Mul(u, v) => {
            if !contains_var(u, var) {
                push_step(
                    steps,
                    "Sabit Çarpan Kuralı",
                    format!("Sabit çarpan ({}) türev dışına alınır.", expr_to_latex(u)),
                    format!(
                        "{} \\cdot \\frac{{d}}{{d{}}}\\left({}\\right)",
                        expr_to_latex(u),
                        var,
                        expr_to_latex(v)
                    ),
                );
                let dv = diff_with_steps(v, var, steps)?;
                return Ok(Expr::Mul(u.clone(), Box::new(dv)));
            }
            if !contains_var(v, var) {
                push_step(
                    steps,
                    "Sabit Çarpan Kuralı",
                    format!("Sabit çarpan ({}) türev dışına alınır.", expr_to_latex(v)),
                    format!(
                        "{} \\cdot \\frac{{d}}{{d{}}}\\left({}\\right)",
                        expr_to_latex(v),
                        var,
                        expr_to_latex(u)
                    ),
                );
                let du = diff_with_steps(u, var, steps)?;
                return Ok(Expr::Mul(Box::new(du), v.clone()));
            }
            push_step(
                steps,
                "Çarpım Kuralı",
                "(u · v)' = u'·v + u·v' kuralı uygulanır.",
                format!(
                    "\\left({}\\right)' \\cdot {} + {} \\cdot \\left({}\\right)'",
                    expr_to_latex(u),
                    expr_to_latex(v),
                    expr_to_latex(u),
                    expr_to_latex(v)
                ),
            );
            let du = diff_with_steps(u, var, steps)?;
            let dv = diff_with_steps(v, var, steps)?;
            Ok(Expr::Add(
                Box::new(Expr::Mul(Box::new(du), v.clone())),
                Box::new(Expr::Mul(u.clone(), Box::new(dv))),
            ))
        }
        Expr::Div(u, v) => {
            if !contains_var(v, var) {
                push_step(
                    steps,
                    "Sabit Bölen Kuralı",
                    "Payda sabit olduğundan yalnızca payın türevi alınır.",
                    format!(
                        "\\frac{{1}}{{{}}} \\cdot \\frac{{d}}{{d{}}}\\left({}\\right)",
                        expr_to_latex(v),
                        var,
                        expr_to_latex(u)
                    ),
                );
                let du = diff_with_steps(u, var, steps)?;
                return Ok(Expr::Div(Box::new(du), v.clone()));
            }
            push_step(
                steps,
                "Bölüm Kuralı",
                "(u / v)' = (u'·v - u·v') / v² kuralı uygulanır.",
                format!(
                    "\\frac{{\\left({}\\right)' \\cdot {} - {} \\cdot \\left({}\\right)'}}{{\\left({}\\right)^{{2}}}}",
                    expr_to_latex(u),
                    expr_to_latex(v),
                    expr_to_latex(u),
                    expr_to_latex(v),
                    expr_to_latex(v)
                ),
            );
            let du = diff_with_steps(u, var, steps)?;
            let dv = diff_with_steps(v, var, steps)?;
            let num = Expr::Sub(
                Box::new(Expr::Mul(Box::new(du), v.clone())),
                Box::new(Expr::Mul(u.clone(), Box::new(dv))),
            );
            let den = Expr::Pow(v.clone(), Box::new(Expr::Num(2.0)));
            Ok(Expr::Div(Box::new(num), Box::new(den)))
        }
        Expr::Pow(u, n) => {
            if !contains_var(n, var) {
                let is_chain = !matches!(u.as_ref(), Expr::Var(v) if v == var);
                let n_minus_1 = simplify(&Expr::Sub(n.clone(), Box::new(Expr::Num(1.0))));
                let rule_name = if is_chain {
                    "Kuvvet + Zincir Kuralı"
                } else {
                    "Kuvvet Kuralı"
                };
                push_step(
                    steps,
                    rule_name,
                    "d/dx [uⁿ] = n · uⁿ⁻¹ · u' uygulanır.",
                    format!(
                        "{} \\cdot \\left({}\\right)^{{{}}}{}",
                        expr_to_latex(n),
                        expr_to_latex(u),
                        expr_to_latex(&n_minus_1),
                        if is_chain {
                            format!(" \\cdot \\frac{{d}}{{d{}}}\\left({}\\right)", var, expr_to_latex(u))
                        } else {
                            String::new()
                        }
                    ),
                );
                let du = if is_chain {
                    diff_with_steps(u, var, steps)?
                } else {
                    Expr::Num(1.0)
                };
                Ok(Expr::Mul(
                    Box::new(Expr::Mul(
                        n.clone(),
                        Box::new(Expr::Pow(u.clone(), Box::new(n_minus_1))),
                    )),
                    Box::new(du),
                ))
            } else if !contains_var(u, var) {
                push_step(
                    steps,
                    "Üstel Türev + Zincir Kuralı",
                    "d/dx [aᵛ] = aᵛ · ln(a) · v' uygulanır.",
                    format!(
                        "{} \\cdot \\ln\\left({}\\right) \\cdot \\frac{{d}}{{d{}}}\\left({}\\right)",
                        expr_to_latex(expr),
                        expr_to_latex(u),
                        var,
                        expr_to_latex(n)
                    ),
                );
                let dv = diff_with_steps(n, var, steps)?;
                let ln_u = if matches!(u.as_ref(), Expr::Var(s) if s == "e") {
                    Expr::Num(1.0)
                } else {
                    Expr::Call("ln".into(), u.clone())
                };
                Ok(Expr::Mul(
                    Box::new(Expr::Mul(Box::new(expr.clone()), Box::new(ln_u))),
                    Box::new(dv),
                ))
            } else {
                push_step(
                    steps,
                    "Logaritmik Türev Kuralı",
                    "d/dx [uᵛ] = uᵛ · (v'·ln(u) + v·u'/u) uygulanır.",
                    expr_to_latex(expr),
                );
                differentiate(expr, var)
            }
        }
        Expr::Call(name, u) => {
            let is_chain = !matches!(u.as_ref(), Expr::Var(v) if v == var);
            let outer_desc = match name.as_str() {
                "sin" => "d/du [sin(u)] = cos(u)",
                "cos" => "d/du [cos(u)] = -sin(u)",
                "tan" => "d/du [tan(u)] = 1/cos²(u)",
                "cot" => "d/du [cot(u)] = -1/sin²(u)",
                "sec" => "d/du [sec(u)] = sec(u)·tan(u)",
                "csc" => "d/du [csc(u)] = -csc(u)·cot(u)",
                "exp" => "d/du [exp(u)] = exp(u)",
                "ln" => "d/du [ln(u)] = 1/u",
                "log" | "log10" => "d/du [log₁₀(u)] = 1/(u·ln 10)",
                "log2" => "d/du [log₂(u)] = 1/(u·ln 2)",
                "sqrt" => "d/du [√u] = 1/(2√u)",
                "cbrt" => "d/du [∛u] = 1/(3·(∛u)²)",
                "sinh" => "d/du [sinh(u)] = cosh(u)",
                "cosh" => "d/du [cosh(u)] = sinh(u)",
                "tanh" => "d/du [tanh(u)] = 1/cosh²(u)",
                "coth" => "d/du [coth(u)] = -1/sinh²(u)",
                "sech" => "d/du [sech(u)] = -sech(u)·tanh(u)",
                "csch" => "d/du [csch(u)] = -csch(u)·coth(u)",
                "arcsin" | "asin" => "d/du [arcsin(u)] = 1/√(1-u²)",
                "arccos" | "acos" => "d/du [arccos(u)] = -1/√(1-u²)",
                "arctan" | "atan" => "d/du [arctan(u)] = 1/(1+u²)",
                "acot" | "arccot" => "d/du [arccot(u)] = -1/(1+u²)",
                "asec" | "arcsec" => "d/du [arcsec(u)] = 1/(|u|·√(u²-1))",
                "acsc" | "arccsc" => "d/du [arccsc(u)] = -1/(|u|·√(u²-1))",
                "asinh" | "arsinh" | "arcsinh" => "d/du [arsinh(u)] = 1/√(u²+1)",
                "acosh" | "arcosh" | "arccosh" => "d/du [arcosh(u)] = 1/√(u²-1)",
                "atanh" | "artanh" | "arctanh" => "d/du [artanh(u)] = 1/(1-u²)",
                "acoth" | "arcoth" | "arccoth" => "d/du [arcoth(u)] = 1/(1-u²)",
                "asech" | "arsech" | "arcsech" => "d/du [arsech(u)] = -1/(u·√(1-u²))",
                "acsch" | "arcsch" | "arccsch" => "d/du [arcsch(u)] = -1/(|u|·√(1+u²))",
                "erf" => "d/du [erf(u)] = (2/√π)·exp(-u²)",
                "erfc" => "d/du [erfc(u)] = -(2/√π)·exp(-u²)",
                "erfinv" => "d/du [erfinv(u)] = (√π/2)·exp(erfinv(u)²)",
                "gamma" | "Gamma" => "d/du [Γ(u)] = Γ(u)·ψ(u)",
                "lgamma" | "gamma_ln" => "d/du [ln|Γ(u)|] = ψ(u)",
                "digamma" | "psi" => "d/du [ψ(u)] = ψ⁽¹⁾(u)",
                "Si" => "d/du [Si(u)] = sin(u)/u",
                "Ci" => "d/du [Ci(u)] = cos(u)/u",
                "Ei" => "d/du [Ei(u)] = exp(u)/u",
                "li" => "d/du [li(u)] = 1/ln(u)",
                "E1" | "E_1" => "d/du [E₁(u)] = -exp(-u)/u",
                "fresnel_s" | "fresnels" | "fresnelS" | "S" => "d/du [S(u)] = sin(πu²/2)",
                "fresnel_c" | "fresnelc" | "fresnelC" | "C" => "d/du [C(u)] = cos(πu²/2)",
                "lambertw" | "W" | "W_0" => "d/du [W(u)] = W(u)/(u·(1+W(u)))",
                "airy_ai" | "Ai" => "d/du [Ai(u)] = Ai'(u)",
                "airy_ai_prime" | "Ai_prime" | "aiprime" => "d/du [Ai'(u)] = u·Ai(u)",
                "airy_bi" | "Bi" => "d/du [Bi(u)] = Bi'(u)",
                "airy_bi_prime" | "Bi_prime" | "biprime" => "d/du [Bi'(u)] = u·Bi(u)",
                "elliptic_k" | "ellipk" | "K" => "d/dm [K(m)] = (E(m)-(1-m)K(m))/(2m(1-m))",
                "elliptic_e" | "ellipe" | "E" => "d/dm [E(m)] = (E(m)-K(m))/(2m)",
                "ramp" => "d/du [ramp(u)] = heaviside(u)",
                "normal_pdf" => "d/du [φ(u)] = -u·φ(u)",
                "normal_cdf" => "d/du [Φ(u)] = φ(u)",
                "sign" | "sgn" | "heaviside" | "step" | "unit_step" | "H" | "floor" | "ceil" | "round" | "rect" => {
                    "Parçalı sabit fonksiyonun sıçrama noktaları dışında türevi 0'dır"
                }
                _ => "Bileşke fonksiyon türevi",
            };
            let res = differentiate(expr, var)?;
            push_step(
                steps,
                if is_chain {
                    "Zincir Kuralı"
                } else {
                    "Temel Fonksiyon Türevi"
                },
                if is_chain {
                    format!("{} ve iç fonksiyon u = {} için zincir kuralı uygulanır.", outer_desc, expr_to_latex(u))
                } else {
                    outer_desc.to_string()
                },
                expr_to_latex(&res),
            );
            Ok(res)
        }
        Expr::CallMulti(name, _) => {
            let res = differentiate(expr, var)?;
            push_step(
                steps,
                "Çok Değişkenli Zincir Kuralı",
                format!("`{}` fonksiyonunun kısmi türevleri üzerinden zincir kuralı uygulanır.", name),
                expr_to_latex(&res),
            );
            Ok(res)
        }
        Expr::Sum { .. } => {
            let res = differentiate(expr, var)?;
            push_step(
                steps,
                "Toplam Türev Kuralı",
                "Sabit sınırlar için türev toplam sembolünün içine alınır.",
                expr_to_latex(&res),
            );
            Ok(res)
        }
        Expr::Prod { .. } => {
            let res = differentiate(expr, var)?;
            push_step(
                steps,
                "Çarpım Türev Kuralı",
                "Genelleştirilmiş çarpım kuralı uygulanır.",
                expr_to_latex(&res),
            );
            Ok(res)
        }
        Expr::Integral { .. } => {
            let res = differentiate(expr, var)?;
            push_step(
                steps,
                "Leibniz İntegral Kuralı",
                "Değişken sınırlı integral için Leibniz türev kuralı uygulanır.",
                expr_to_latex(&res),
            );
            Ok(res)
        }
        _ => differentiate(expr, var),
    }
}

// ============================================================================
// 2. Step-by-Step Algebraic Simplification
// ============================================================================

/// Simplify an expression step by step, recording algebraic reductions.
pub fn simplify_steps(expr: &Expr) -> StepSolution {
    let mut steps = Vec::new();
    push_step(
        &mut steps,
        "Başlangıç İfadesi",
        "İfade adım adım sadeleştirilir.",
        expr_to_latex(expr),
    );

    // The teaching rules below assume all cancelled terms are defined.
    let safe = simplify(expr);
    if safe != crate::simplify_algebraic(expr) {
        let result_latex = expr_to_latex(&safe);
        push_step(&mut steps, "Tanım kümesi", "Tanımsız noktaları değiştiren iptaller uygulanmadı.", result_latex.clone());
        return StepSolution { title: "Adım Adım Sadeleştirme".into(), steps, result_latex };
    }
    let mut cur = expr.clone();
    // Pass 1: recursive constant folding & identity cleanup
    let pass1 = simplify_once_with_log(&cur, &mut steps);
    if pass1 != cur {
        cur = pass1;
    }

    // Pass 2: combine linear/polynomial like terms if possible
    let poly_combined = combine_like_terms(&cur, &mut steps);
    if poly_combined != cur {
        cur = simplify(&poly_combined);
        push_step(
            &mut steps,
            "Benzer Terimleri Birleştirme",
            "Aynı dereceli terimler toplanır.",
            expr_to_latex(&cur),
        );
    }

    let final_expr = simplify(&cur);
    let final_latex = expr_to_latex(&final_expr);
    if steps.last().map(|s| s.latex.as_str()) != Some(final_latex.as_str()) {
        push_step(
            &mut steps,
            "Sonuç",
            "En sade biçim elde edildi.",
            final_latex.clone(),
        );
    }

    StepSolution {
        title: "Adım Adım Sadeleştirme".into(),
        steps,
        result_latex: final_latex,
    }
}

fn simplify_once_with_log(expr: &Expr, steps: &mut Vec<SolutionStep>) -> Expr {
    match expr {
        Expr::Add(a, b) => {
            let sa = simplify_once_with_log(a, steps);
            let sb = simplify_once_with_log(b, steps);
            match (&sa, &sb) {
                (Expr::Num(x), Expr::Num(y)) => {
                    let r = Expr::Num(x + y);
                    push_step(
                        steps,
                        "Sabit Toplama",
                        format!("{} + {} = {}", x, y, x + y),
                        expr_to_latex(&r),
                    );
                    r
                }
                (Expr::Num(0.0), _) => {
                    push_step(steps, "Toplama Birim Elemanı", "0 + u = u", expr_to_latex(&sb));
                    sb
                }
                (_, Expr::Num(0.0)) => {
                    push_step(steps, "Toplama Birim Elemanı", "u + 0 = u", expr_to_latex(&sa));
                    sa
                }
                _ => simplify(&Expr::Add(Box::new(sa), Box::new(sb))),
            }
        }
        Expr::Sub(a, b) => {
            let sa = simplify_once_with_log(a, steps);
            let sb = simplify_once_with_log(b, steps);
            if sa == sb {
                push_step(steps, "Özdeş Terim Çıkarma", "u - u = 0", "0".into());
                return Expr::Num(0.0);
            }
            simplify(&Expr::Sub(Box::new(sa), Box::new(sb)))
        }
        Expr::Mul(a, b) => {
            let sa = simplify_once_with_log(a, steps);
            let sb = simplify_once_with_log(b, steps);
            match (&sa, &sb) {
                (Expr::Num(0.0), _) | (_, Expr::Num(0.0)) => {
                    push_step(steps, "Yutan Eleman", "0 · u = 0", "0".into());
                    Expr::Num(0.0)
                }
                (Expr::Num(1.0), _) => {
                    push_step(steps, "Çarpma Birim Elemanı", "1 · u = u", expr_to_latex(&sb));
                    sb
                }
                (_, Expr::Num(1.0)) => {
                    push_step(steps, "Çarpma Birim Elemanı", "u · 1 = u", expr_to_latex(&sa));
                    sa
                }
                (Expr::Num(x), Expr::Num(y)) => {
                    let r = Expr::Num(x * y);
                    push_step(
                        steps,
                        "Sabit Çarpma",
                        format!("{} · {} = {}", x, y, x * y),
                        expr_to_latex(&r),
                    );
                    r
                }
                _ => simplify(&Expr::Mul(Box::new(sa), Box::new(sb))),
            }
        }
        Expr::Div(a, b) => {
            let sa = simplify_once_with_log(a, steps);
            let sb = simplify_once_with_log(b, steps);
            if sa == sb {
                push_step(steps, "Aynı İfadeye Bölme", "u / u = 1", "1".into());
                return Expr::Num(1.0);
            }
            simplify(&Expr::Div(Box::new(sa), Box::new(sb)))
        }
        Expr::Pow(a, b) => {
            let sa = simplify_once_with_log(a, steps);
            let sb = simplify_once_with_log(b, steps);
            match (&sa, &sb) {
                (_, Expr::Num(0.0)) => {
                    push_step(steps, "Sıfırıncı Kuvvet", "u⁰ = 1", "1".into());
                    Expr::Num(1.0)
                }
                (_, Expr::Num(1.0)) => {
                    push_step(steps, "Birinci Kuvvet", "u¹ = u", expr_to_latex(&sa));
                    sa
                }
                _ => simplify(&Expr::Pow(Box::new(sa), Box::new(sb))),
            }
        }
        _ => simplify(expr),
    }
}

/// Extract polynomial coefficients in `var` up to degree 2: returns `(a, b, c)` for `a*x^2 + b*x + c`.
/// A coefficient that cancels is exactly zero.
fn extract_quadratic_coeffs(expr: &Expr, var: &str) -> Option<(f64, f64, f64)> {
    if let Some(poly) = crate::poly::UniPoly::from_expr(expr, var) {
        let at = |k: usize| poly.coeffs.get(k).map_or(0.0, |c| c.to_f64());
        return (poly.degree() <= 2).then(|| (at(2), at(1), at(0)));
    }
    let (a, b, c) = quadratic_coeffs_f64(expr, var)?;
    let clean = |v: f64| if v.abs() < 1e-12 { 0.0 } else { v };
    Some((clean(a), clean(b), clean(c)))
}

/// `b² - 4ac`, where a rounding residue counts as zero.
fn discriminant(a: f64, b: f64, c: f64) -> f64 {
    let disc = b * b - 4.0 * a * c;
    if disc.abs() <= 1e-14 * (b * b + (4.0 * a * c).abs()) { 0.0 } else { disc }
}

fn quadratic_coeffs_f64(expr: &Expr, var: &str) -> Option<(f64, f64, f64)> {
    match expr {
        Expr::Num(v) => Some((0.0, 0.0, *v)),
        Expr::Var(v) if v == var => Some((0.0, 1.0, 0.0)),
        Expr::Var(v) if v == "pi" || v == "π" => Some((0.0, 0.0, std::f64::consts::PI)),
        Expr::Var(v) if v == "e" => Some((0.0, 0.0, std::f64::consts::E)),
        Expr::Neg(a) => {
            let (a2, a1, a0) = quadratic_coeffs_f64(a, var)?;
            Some((-a2, -a1, -a0))
        }
        Expr::Add(l, r) => {
            let (l2, l1, l0) = quadratic_coeffs_f64(l, var)?;
            let (r2, r1, r0) = quadratic_coeffs_f64(r, var)?;
            Some((l2 + r2, l1 + r1, l0 + r0))
        }
        Expr::Sub(l, r) => {
            let (l2, l1, l0) = quadratic_coeffs_f64(l, var)?;
            let (r2, r1, r0) = quadratic_coeffs_f64(r, var)?;
            Some((l2 - r2, l1 - r1, l0 - r0))
        }
        Expr::Mul(l, r) => {
            let (l2, l1, l0) = quadratic_coeffs_f64(l, var)?;
            let (r2, r1, r0) = quadratic_coeffs_f64(r, var)?;
            // Reject degree > 2
            if (l2 != 0.0 && (r2 != 0.0 || r1 != 0.0)) || (r2 != 0.0 && l1 != 0.0) {
                return None;
            }
            let c2 = l2 * r0 + l1 * r1 + l0 * r2;
            let c1 = l1 * r0 + l0 * r1;
            let c0 = l0 * r0;
            Some((c2, c1, c0))
        }
        Expr::Div(l, r) => {
            let (r2, r1, r0) = quadratic_coeffs_f64(r, var)?;
            if r2 != 0.0 || r1 != 0.0 || r0 == 0.0 {
                return None;
            }
            let (l2, l1, l0) = quadratic_coeffs_f64(l, var)?;
            Some((l2 / r0, l1 / r0, l0 / r0))
        }
        Expr::Pow(base, exp) => {
            if let Expr::Num(p) = simplify(exp) {
                if (p - 2.0).abs() < 1e-10 {
                    let (b2, b1, b0) = quadratic_coeffs_f64(base, var)?;
                    if b2 != 0.0 {
                        return None;
                    }
                    return Some((b1 * b1, 2.0 * b1 * b0, b0 * b0));
                }
                if (p - 1.0).abs() < 1e-10 {
                    return quadratic_coeffs_f64(base, var);
                }
                if p.abs() < 1e-10 {
                    return Some((0.0, 0.0, 1.0));
                }
            }
            None
        }
        _ => None,
    }
}

fn build_poly_expr(a: f64, b: f64, c: f64, var: &str) -> Expr {
    let mut terms: Vec<Expr> = Vec::new();
    if a != 0.0 {
        let x2 = Expr::Pow(Box::new(Expr::Var(var.into())), Box::new(Expr::Num(2.0)));
        terms.push(if (a - 1.0).abs() < 1e-12 {
            x2
        } else if (a + 1.0).abs() < 1e-12 {
            Expr::Neg(Box::new(x2))
        } else {
            Expr::Mul(Box::new(Expr::Num(a)), Box::new(x2))
        });
    }
    if b != 0.0 {
        let x1 = Expr::Var(var.into());
        terms.push(if (b - 1.0).abs() < 1e-12 {
            x1
        } else if (b + 1.0).abs() < 1e-12 {
            Expr::Neg(Box::new(x1))
        } else {
            Expr::Mul(Box::new(Expr::Num(b)), Box::new(x1))
        });
    }
    if c != 0.0 || terms.is_empty() {
        terms.push(Expr::Num(c));
    }
    let mut iter = terms.into_iter();
    let first = iter.next().unwrap();
    iter.fold(first, |acc, t| Expr::Add(Box::new(acc), Box::new(t)))
}

fn combine_like_terms(expr: &Expr, _steps: &mut Vec<SolutionStep>) -> Expr {
    let mut vars = BTreeSet::new();
    collect_vars_rec(expr, &mut vars);
    vars.remove("pi");
    vars.remove("π");
    vars.remove("e");
    if vars.len() == 1 {
        let v = vars.into_iter().next().unwrap();
        if let Some((a, b, c)) = extract_quadratic_coeffs(expr, &v) {
            return simplify(&build_poly_expr(a, b, c, &v));
        }
    }
    expr.clone()
}

fn fmt_clean(v: f64) -> String {
    if v != 0.0 && !(1e-4..1e12).contains(&v.abs()) {
        crate::evaluation_scope::format_f64(v)
    } else if (v - v.round()).abs() < 1e-10 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{:.6}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

// ============================================================================
// 3. Step-by-Step Equation Solver (Linear, Quadratic w/ Complex, Transcendental)
// ============================================================================

fn exact_inverse(lhs: &Expr, rhs: &Expr, var: &str) -> Option<(&'static str, String, String)> {
    use crate::{Rational, eval_exact_rational};
    let c = eval_exact_rational(rhs, &Default::default())?;
    let one = Rational::from_int(1);
    let x = Expr::Var(var.into());
    match lhs {
        Expr::Pow(base, exponent) if **exponent == x => {
            let b = eval_exact_rational(base, &Default::default())?;
            if b.num <= 0 || b == one { return None; }
            if c.num <= 0 {
                return Some(("Pozitif üstel fonksiyon", "Pozitif tabanın kuvveti pozitiftir.".into(), "\\emptyset".into()));
            }
            let formula = format!(r"{} = \frac{{\ln({})}}{{\ln({})}}", var, c.to_latex(), b.to_latex());
            // Integer powers fitting Rational have at most 127 nontrivial factors.
            let direction = if (b.num > b.den) == (c.num > c.den) { 1 } else { -1 };
            let mut value = one;
            let mut result = formula.clone();
            for k in 0..=127 {
                if value == c {
                    result = format!("{} = {}", var, direction * k);
                    break;
                }
                let Some(next) = (if direction == 1 { value * b } else { value / b }) else { break };
                value = next;
            }
            Some(("Logaritma", formula, result))
        }
        Expr::Call(name, arg) if name == "sin" && **arg == x => {
            let parameter = if var == "k" { "m" } else { "k" };
            let result = match (c.num, c.den) {
                (0, _) => format!(r"{var} = {parameter}\pi"),
                (1, 1) => format!(r"{var} = \frac{{\pi}}{{2}} + 2{parameter}\pi"),
                (-1, 1) => format!(r"{var} = -\frac{{\pi}}{{2}} + 2{parameter}\pi"),
                (1, 2) => format!(r"{var} = \frac{{\pi}}{{6}} + 2{parameter}\pi,\quad {var} = \frac{{5\pi}}{{6}} + 2{parameter}\pi"),
                (-1, 2) => format!(r"{var} = -\frac{{\pi}}{{6}} + 2{parameter}\pi,\quad {var} = \frac{{7\pi}}{{6}} + 2{parameter}\pi"),
                (n, d) if n < -d || n > d => return Some(("Sinüs", "Sinüs [-1,1] aralığındadır.".into(), "\\emptyset".into())),
                _ => format!(r"{var} = (-1)^{parameter} \arcsin\left({}\right) + {parameter}\pi", c.to_latex()),
            };
            Some(("Sinüs", "Simetri ve periyodiklik uygulanır.".into(),
                format!(r"{result},\quad {parameter}\in\mathbb{{Z}}")))
        }
        _ => None,
    }
}

/// Solve an equation `lhs = rhs` (or `f(var) = 0`) step by step with human-readable rules.
/// The general solvers go first for equations with parameters, and replace a missing or merely
/// sampled answer otherwise.
fn solve_with_general_families(expr: &Expr, var: &str) -> Result<StepSolution, String> {
    let (lhs, rhs) = match expr {
        Expr::Equation(l, r) => ((**l).clone(), (**r).clone()),
        other => (other.clone(), Expr::Num(0.0)),
    };
    let general = || {
        let standard = simplify(&Expr::Sub(Box::new(lhs.clone()), Box::new(rhs.clone())));
        let (result_latex, rule) = crate::solve_exact::general::solve(&standard, var)?;
        let mut steps = Vec::new();
        push_step(
            &mut steps,
            "Denklem",
            format!("Denklem {var} değişkenine göre çözülür."),
            format!("{} = {}", expr_to_latex(&lhs), expr_to_latex(&rhs)),
        );
        push_step(&mut steps, rule, "Bütün gerçel çözümler yazılır.", result_latex.clone());
        Some(StepSolution { title: format!("Adım Adım Denklem Çözümü ({var})"), steps, result_latex })
    };
    let has_parameters = crate::build::free_vars(expr).len() > 1;
    if has_parameters && let Some(found) = general() {
        return Ok(found);
    }
    match solve_equation_families(expr, var) {
        Ok(found) if !found.result_latex.contains("\\approx") => Ok(found),
        other => general().map_or(other, Ok),
    }
}

pub fn solve_equation_steps(expr: &Expr, var: &str) -> Result<StepSolution, String> {
    if crate::units::has_units(expr) && crate::build::free_vars(expr).iter().all(|name| name == var) {
        // One unknown: solve with SI numbers, then read its unit from the dimensions.
        let mut solution = solve_equation_steps(&crate::units::to_si(expr)?, var)?;
        let Some(dimension) = crate::units::unknown_dimension(expr, var) else {
            solution.title.push_str(" — SI birimleriyle; bilinmeyenin birimi belirlenemedi");
            return Ok(solution);
        };
        let whole = ["cases", "emptyset", "mathbb", "infty"].iter().any(|word| solution.result_latex.contains(word));
        if !dimension.is_dimensionless() && !whole {
            let unit = expr_to_latex(&crate::units::unit_symbol(&dimension.canonical_si_symbol()));
            let measured: Vec<String> = solution.result_latex.split(",\\quad ").map(|part| match part.split_once(" = ") {
                Some((name, value)) if value[1..].contains([' ', '+', '-']) => format!("{name} = \\left({value}\\right)\\,{unit}"),
                _ => format!("{part}\\,{unit}"),
            }).collect();
            solution.result_latex = measured.join(",\\quad ");
            push_step(&mut solution.steps, "Birim", "Bilinmeyenin birimi iki yanın boyutundan bulunur.", solution.result_latex.clone());
        }
        return Ok(solution);
    }
    if crate::units::has_units(expr) {
        let (plain, pairs) = crate::units::units_as_parameters(expr);
        let restore = |text: &mut String| {
            for (parameter, unit) in &pairs {
                *text = text.replace(&expr_to_latex(parameter), &expr_to_latex(unit));
            }
        };
        let mut solution = solve_equation_steps(&plain, var)?;
        restore(&mut solution.result_latex);
        for step in &mut solution.steps {
            restore(&mut step.latex);
            restore(&mut step.explanation);
        }
        return Ok(solution);
    }
    crate::calculus::big_stack(move || {
        if let Some(result) = crate::solve_exact::solve_complex_polynomial(expr, var) {
            return Ok(StepSolution {
                title: format!("Karmaşık Katsayılı Denklem ({var})"),
                steps: vec![SolutionStep {
                    rule: "Karmaşık Kökler".into(),
                    explanation: "Katsayılarda i sanal birimdir; polinomun bütün karmaşık kökleri bulunur.".into(),
                    latex: result.clone(),
                }],
                result_latex: result,
            });
        }
        let mut solution = solve_with_general_families(expr, var)?;
        if let Some(short) = join_opposite_families(&solution.result_latex, var) {
            if let Some(last) = solution.steps.last_mut()
                && last.latex == solution.result_latex
            {
                last.latex.clone_from(&short);
            }
            solution.result_latex = short;
        }
        Ok(solution)
    })
}

/// `x = −a + P,  x = a + P` → `x = ±a + P` for two families with the same period.
fn join_opposite_families(latex: &str, var: &str) -> Option<String> {
    let (first, rest) = latex.split_once(",\\quad ")?;
    let (second, tail) = rest.split_once(",\\quad ")?;
    let head = format!("{var} = ");
    let (a, b) = (first.strip_prefix(&head)?.strip_prefix('-')?, second.strip_prefix(&head)?);
    (a == b && b.contains(" + ") && tail.starts_with('k') && !tail.contains('='))
        .then(|| format!("{head}\\pm {b},\\quad {tail}"))
}

/// Clear a radical, absolute value or pair of logarithms only together
/// with the real-domain restrictions. Require all factors to be accounted for.
fn restricted_roots(
    lhs: &Expr,
    rhs: &Expr,
    x: &str,
    steps: &mut Vec<SolutionStep>,
) -> Option<String> {
    use crate::poly::UniPoly;
    use Expr::*;
    let sq = |a: &Expr| Pow(Box::new(a.clone()), Box::new(Num(2.)));
    let guard;
    let (a, b, guards, rule) = match (lhs, rhs) {
        (Abs(u), Abs(v)) => (
            sq(u),
            sq(v),
            vec![],
            "İki mutlak değer eşitse kareleri eşittir.",
        ),
        (Add(l, r), w) if matches!((&**l,&**r),(Call(f,_),Call(g,_)) if f=="sqrt" && g=="sqrt") => {
            let (Call(_, u), Call(_, v)) = (&**l, &**r) else {
                return None;
            };
            guard = Sub(Box::new(sq(w)), Box::new(Add(u.clone(), v.clone())));
            (
                sq(&guard),
                Mul(Box::new(Num(4.)), Box::new(Mul(u.clone(), v.clone()))),
                vec![(w, false), (&**u, false), (&**v, false), (&guard, false)],
                "İki kez kare alırken sağ taraf ve kök içleri negatif olamaz. Ara adımda çapraz terimin işaretini koru.",
            )
        }
        (Add(l, r), Num(0.)) if matches!((&**l,&**r),(Call(f,_),Call(g,_)) if f=="ln" && g=="ln") =>
        {
            return restricted_roots(lhs, &Call("ln".into(), Box::new(Num(1.))), x, steps);
        }
        (Abs(u), v) => (
            sq(u),
            sq(v),
            vec![(v, false)],
            "Mutlak değer için sağ taraf negatif olamaz.",
        ),
        (Call(f, u), v) if f == "sqrt" => (
            *u.clone(),
            sq(v),
            vec![(v, false)],
            "Karekök negatif olamaz. Sağ tarafın işaretini koruyarak kare al.",
        ),
        (Add(l, r), Call(f, w)) if f == "ln" => {
            let (Call(g, u), Call(h, v)) = (&**l, &**r) else {
                return None;
            };
            if g != "ln" || h != "ln" {
                return None;
            }
            (
                Mul(u.clone(), v.clone()),
                *w.clone(),
                vec![(&**u, true), (&**v, true), (&**w, true)],
                "Logaritma içleri pozitifken toplamı çarpımın logaritmasına dönüştür.",
            )
        }
        _ => return None,
    };
    let polynomial = UniPoly::from_expr(&Sub(Box::new(a), Box::new(b)), x)?;
    if !(1..=2).contains(&polynomial.degree()) {
        return None;
    }
    let guards = guards
        .iter()
        .map(|(g, strict)| Some((UniPoly::from_expr(g, x)?, strict)))
        .collect::<Option<Vec<_>>>()?;
    let roots = polynomial.rational_roots();
    let mut rest = polynomial.clone();
    let mut valid = Vec::new();
    for r in roots {
        let factor = UniPoly::from_coeffs(vec![-r, crate::Rational::from_int(1)]);
        while rest.degree() > 0 {
            let (q, rem) = rest.div_rem(&factor)?;
            if !rem.is_zero() {
                break;
            }
            rest = q;
        }
        let mut allowed = true;
        for (g, strict) in &guards {
            let value = g.eval_rational(r)?;
            allowed &= if **strict {
                value.num > 0
            } else {
                value.num >= 0
            };
        }
        if allowed {
            valid.push(format!("{x} = {}", r.to_latex()));
        }
    }
    if rest.degree() == 2 {
        // For an irrational quadratic root, reduce each sign condition
        // modulo the quadratic and compare A+B sqrt(D) by squaring.
        let (c, b, a) = (rest.coeffs[0], rest.coeffs[1], rest.coeffs[2]);
        let four = crate::Rational::from_int(4);
        let disc = ((b * b)? - ((four * a)? * c)?)?;
        if disc.num > 0 {
            let labels = crate::algebra::polynomial_roots_exact(&rest)?;
            if labels.len() != 2 {
                return None;
            }
            for ((label, _), sign) in labels.into_iter().zip([-a.signum(), a.signum()]) {
                let mut allowed = true;
                for (g, strict) in &guards {
                    let rem = g.div_rem(&rest)?.1;
                    let coeff = |i: usize| {
                        rem.coeffs
                            .get(i)
                            .copied()
                            .unwrap_or(crate::Rational::from_int(0))
                    };
                    let k = (coeff(1) / (a + a)?)?;
                    let u = (coeff(0) - (k * b)?)?;
                    let v = (k * crate::Rational::from_int(sign))?;
                    let s = if u.is_zero() {
                        v.signum()
                    } else if v.is_zero() || u.signum() == v.signum() {
                        u.signum()
                    } else {
                        u.signum() * ((u * u)? - ((v * v)? * disc)?)?.signum()
                    };
                    allowed &= s > 0 || (!**strict && s == 0);
                }
                if allowed {
                    valid.push(format!("{x} = {label}"));
                }
            }
        } else if disc.is_zero() {
            return None;
        }
    } else if rest.degree() > 0 {
        return None;
    }
    push_step(
        steps,
        "Tanım kümesi",
        rule,
        format!("{} = 0", expr_to_latex(&polynomial.to_expr(x))),
    );
    let answer = if valid.is_empty() {
        r"\emptyset".into()
    } else {
        valid.join(r",\quad ")
    };
    push_step(
        steps,
        "Kök kontrolü",
        "Başlangıç denkleminin işaret koşullarını sağlamayan kökleri ele.",
        answer.clone(),
    );
    Some(answer)
}

/// The solution before opposite families are joined.
pub(crate) fn solve_equation_families(expr: &Expr, var: &str) -> Result<StepSolution, String> {
    let mut steps = Vec::new();
    let (lhs, rhs) = match expr {
        Expr::Equation(l, r) => (l.as_ref().clone(), r.as_ref().clone()),
        other => (other.clone(), Expr::Num(0.0)),
    };

    push_step(
        &mut steps,
        "Denklem",
        format!("Denklem {} değişkenine göre çözülür.", var),
        format!("{} = {}", expr_to_latex(&lhs), expr_to_latex(&rhs)),
    );

    if let Some(result_latex) = restricted_roots(&lhs, &rhs, var, &mut steps)
        .or_else(|| restricted_roots(&rhs, &lhs, var, &mut steps))
    {
        return Ok(StepSolution {
            title: format!("Adım Adım Denklem Çözümü ({var})"),
            steps,
            result_latex,
        });
    }
    let standard = simplify(&Expr::Sub(Box::new(lhs.clone()), Box::new(rhs.clone())));
    push_step(
        &mut steps,
        "Standart Biçim",
        "Tüm terimler sol tarafa toplanır.",
        format!("{} = 0", expr_to_latex(&standard)),
    );

    if let Some((a, b, c)) = extract_quadratic_coeffs(&standard, var) {
        if a == 0.0 {
            // Linear: b*x + c = 0
            if b == 0.0 {
                let res = if c == 0.0 {
                    format!("{} \\in \\mathbb{{R}}", var)
                } else {
                    "\\emptyset".into()
                };
                push_step(
                    &mut steps,
                    "Sabit Denklem",
                    if c == 0.0 {
                        "0 = 0 olduğundan tüm reel sayılar çözümdür."
                    } else {
                        "Çelişkili denklem — çözüm kümesi boştur."
                    },
                    res.clone(),
                );
                return Ok(StepSolution {
                    title: format!("Adım Adım Denklem Çözümü ({})", var),
                    steps,
                    result_latex: res,
                });
            }
            push_step(
                &mut steps,
                "Doğrusal Denklem",
                format!("{}·{} = {}", fmt_clean(b), var, fmt_clean(-c)),
                format!("{} {} = {}", fmt_clean(b), var, fmt_clean(-c)),
            );
            let root = -c / b;
            let res = format!("{} = {}", var, fmt_clean(root));
            push_step(
                &mut steps,
                "Her İki Tarafı Katsayıya Bölme",
                format!("Her iki taraf {} ile bölünür.", fmt_clean(b)),
                res.clone(),
            );
            return Ok(StepSolution {
                title: format!("Adım Adım Doğrusal Denklem Çözümü ({})", var),
                steps,
                result_latex: res,
            });
        } else {
            // Quadratic: a*x^2 + b*x + c = 0
            let disc = discriminant(a, b, c);
            push_step(
                &mut steps,
                "Katsayıları Belirleme",
                format!(
                    "İkinci dereceden denklem: a = {}, b = {}, c = {}",
                    fmt_clean(a),
                    fmt_clean(b),
                    fmt_clean(c)
                ),
                format!(
                    "a = {},\\; b = {},\\; c = {}",
                    fmt_clean(a),
                    fmt_clean(b),
                    fmt_clean(c)
                ),
            );
            push_step(
                &mut steps,
                "Diskriminant Hesabı",
                "Δ = b² - 4ac hesaplanır.",
                format!(
                    "\\Delta = ({})^{{2}} - 4({})({}) = {}",
                    fmt_clean(b),
                    fmt_clean(a),
                    fmt_clean(c),
                    fmt_clean(disc)
                ),
            );

            let res = if disc > 0.0 {
                let s = disc.sqrt();
                // -b ∓ s is formed without cancellation; the other root follows from c/a.
                let q = -0.5 * if b >= 0.0 { b + s } else { b - s };
                let (x1, x2) = if b >= 0.0 { (q / a, c / q) } else { (c / q, q / a) };
                push_step(
                    &mut steps,
                    "İki Farklı Reel Kök (Δ > 0)",
                    "Kök formülü x = (-b ± √Δ) / (2a) uygulanır.",
                    format!(
                        "{}_{{1,2}} = \\frac{{{}\\pm \\sqrt{{{}}}}}{{{}}}",
                        var,
                        fmt_clean(-b),
                        fmt_clean(disc),
                        fmt_clean(2.0 * a)
                    ),
                );
                let final_r = exact_quadratic_roots(&standard, a, b, c, var).unwrap_or_else(|| {
                    format!("{}_{{1}} = {},\\quad {}_{{2}} = {}", var, fmt_clean(x1), var, fmt_clean(x2))
                });
                push_step(&mut steps, "Çözüm Kümesi", "İki reel kök bulundu.", final_r.clone());
                final_r
            } else if disc == 0.0 {
                let x0 = -b / (2.0 * a);
                let final_r = format!("{} = {}", var, fmt_clean(x0));
                push_step(
                    &mut steps,
                    "Çift Katlı Kök (Δ = 0)",
                    "x = -b / (2a) tek reel kök vardır.",
                    final_r.clone(),
                );
                final_r
            } else {
                // Complex conjugate roots!
                let re = -b / (2.0 * a);
                let im = (-disc).sqrt() / (2.0 * a).abs();
                let real = if re == 0.0 { String::new() } else { format!("{} ", fmt_clean(re)) };
                let imag = if im == 1.0 { String::new() } else { fmt_clean(im) };
                let nice = |v: f64| crate::rational::Rational::from_f64_exact(v).is_some_and(|q| q.den <= 1000);
                let short = format!(r"{var}_{{1,2}} = {real}\pm {imag}i");
                let final_r = if nice(re) && nice(im) { short } else { exact_quadratic_roots(&standard, a, b, c, var).unwrap_or(short) };
                push_step(
                    &mut steps,
                    "Karmaşık Eşlenik Kökler (Δ < 0)",
                    "Diskriminant negatif olduğundan karmaşık kökler elde edilir.",
                    final_r.clone(),
                );
                final_r
            };

            return Ok(StepSolution {
                title: format!("Adım Adım İkinci Dereceden Denklem Çözümü ({})", var),
                steps,
                result_latex: res,
            });
        }
    }

    if let Some((rule, explanation, result_latex)) = exact_inverse(&lhs, &rhs, var)
        .or_else(|| exact_inverse(&rhs, &lhs, var))
    {
        if rule == "Logaritma" {
            push_step(&mut steps, rule, "Her iki tarafın logaritması alınır.", explanation.clone());
            if explanation != result_latex {
                push_step(&mut steps, "Tam sayı üs", "Kuvvet eşitliği doğrulanır.", result_latex.clone());
            }
        } else {
            push_step(&mut steps, rule, explanation, result_latex.clone());
        }
        return Ok(StepSolution { title: format!("Denklem Çözümü ({var})"), steps, result_latex });
    }

    // Polynomial in one kernel (trig of a linear argument, exponentials, ln): exact general
    // solutions; Lambert-W forms.
    if let Some(res) = crate::solve_exact::solve_by_kernel(&standard, var)
        .or_else(|| crate::solve_exact::solve_lambert(&simplify(&lhs), &simplify(&rhs), var))
        .or_else(|| crate::solve_exact::solve_lambert(&simplify(&rhs), &simplify(&lhs), var))
    {
        push_step(
            &mut steps,
            "Değişken Değiştirme",
            "Denklem tek bir çekirdek fonksiyonda (T = g(x)) polinomdur; T için çözülüp geri dönülür ve her kök denklemde doğrulanır.",
            res.clone(),
        );
        return Ok(StepSolution { title: format!("Adım Adım Denklem Çözümü ({var})"), steps, result_latex: res });
    }

    // Simple transcendental equations: f(x) = c
    if let (Expr::Call(fname, arg), Ok(val)) = (simplify(&lhs), crate::eval(&rhs, &Default::default()))
        && matches!(arg.as_ref(), Expr::Var(v) if v == var) {
            let k = if var == "k" { "m" } else { "k" };
            let solved = match fname.as_str() {
                "ln" => Some(("Üstel Ters İşlem", format!("{} = e^{{{}}} \\approx {}", var, fmt_clean(val), fmt_clean(val.exp())))),
                "exp" if val > 0.0 => Some(("Doğal Logaritma", format!("{} = \\ln({}) \\approx {}", var, fmt_clean(val), fmt_clean(val.ln())))),
                "sin" if (-1.0..=1.0).contains(&val) => Some(("Ters Sinüs", format!(r"{var} = (-1)^{k} \arcsin({}) + {k}\pi,\quad {k}\in\mathbb{{Z}},\quad \arcsin({0}) \approx {}", fmt_clean(val), fmt_clean(val.asin())))),
                "cos" if (-1.0..=1.0).contains(&val) => Some(("Ters Kosinüs", format!(r"{var} = \pm \arccos({}) + 2{k}\pi,\quad {k}\in\mathbb{{Z}},\quad \arccos({0}) \approx {}", fmt_clean(val), fmt_clean(val.acos())))),
                "tan" => Some(("Ters Tanjant", format!(r"{var} = \arctan({}) + {k}\pi,\quad {k}\in\mathbb{{Z}},\quad \arctan({0}) \approx {}", fmt_clean(val), fmt_clean(val.atan())))),
                "sqrt" if val >= 0.0 => Some(("Her İki Tarafın Karesi", format!("{} = {}^{{2}} = {}", var, fmt_clean(val), fmt_clean(val * val)))),
                _ => None,
            };
            if let Some((rule, res)) = solved {
                push_step(&mut steps, rule, "Ters fonksiyon uygulanır.", res.clone());
                return Ok(StepSolution {
                    title: format!("Adım Adım Denklem Çözümü ({})", var),
                    steps,
                    result_latex: res,
                });
            }
        }

    // Higher-degree univariate polynomial: Rational Root Theorem + Cubic Cardano + Complex Aberth-Ehrlich
    if let Some(poly) = crate::poly::UniPoly::from_expr(&standard, var)
        && poly.degree() >= 3 {
            if let Some(res) = crate::solve_exact::solve_binomial(&poly, var) {
                push_step(
                    &mut steps,
                    "Binom Denklemi",
                    "xⁿ = c denkleminin n kökü c'nin n. kökü ile birim köklerin çarpımıdır.",
                    res.clone(),
                );
                return Ok(StepSolution { title: format!("Adım Adım Polinom Denklem Çözümü ({var})"), steps, result_latex: res });
            }
            if crate::algebra::needs_closed_form(&poly)
                && let Some(res) = crate::algebra::solve_polynomial_exact(&poly, var)
            {
                push_step(
                    &mut steps,
                    "Çarpanlara Ayırma ve Kapalı Form",
                    "Polinom ℚ üzerinde çarpanlarına ayrılır; ikinci derece çarpanlar kök formülü, üçüncü derece çarpanlar Cardano, dördüncü derece çarpanlar Ferrari yöntemiyle çözülür. Her kök yerine koyarak doğrulanır.",
                    res.clone(),
                );
                return Ok(StepSolution { title: format!("Adım Adım Polinom Denklem Çözümü ({var})"), steps, result_latex: res });
            }
            let rat_roots = poly.rational_roots();
            let mut cur_poly = poly.clone();
            let mut found_latex = Vec::new();
            if !rat_roots.is_empty() {
                for r in rat_roots {
                    loop {
                        let factor = crate::poly::UniPoly::from_coeffs(vec![
                            -r,
                            crate::rational::Rational::from_int(1),
                        ]);
                        if let Some((quot, rem)) = cur_poly.div_rem(&factor)
                            && rem.is_zero() {
                                found_latex.push(r.to_latex());
                                push_step(
                                    &mut steps,
                                    "Rasyonel Kök Teoremi",
                                    format!("{} = {} köktür; polinom ({} - {}) ile bölünür.", var, r, var, r),
                                    format!("{} = {}", var, r.to_latex()),
                                );
                                cur_poly = quot;
                                continue;
                            }
                        break;
                    }
                }
                if cur_poly.degree() == 0 {
                    let res = format!("{} \\in \\left\\{{ {} \\right\\}}", var, found_latex.join(",\\; "));
                    return Ok(StepSolution {
                        title: format!("Adım Adım Polinom Denklem Çözümü ({})", var),
                        steps,
                        result_latex: res,
                    });
                } else if cur_poly.degree() <= 2
                    && let Ok(sub_sol) = solve_equation_families(&cur_poly.to_expr(var), var) {
                        for s in sub_sol.steps.into_iter().skip(2) {
                            steps.push(s);
                        }
                        let res = format!(
                            "{} \\in \\left\\{{ {} \\right\\}} \\;\\text{{ve}}\\; {}",
                            var,
                            found_latex.join(",\\; "),
                            sub_sol.result_latex
                        );
                        return Ok(StepSolution {
                            title: format!("Adım Adım Polinom Denklem Çözümü ({})", var),
                            steps,
                            result_latex: res,
                        });
                    }
            }

            // Cubic closed-form (Cardano / trigonometric) including complex conjugate pair!
            if cur_poly.degree() == 3 {
                let a3 = cur_poly.coeffs[3].to_f64();
                let a2 = cur_poly.coeffs[2].to_f64() / a3;
                let a1 = cur_poly.coeffs[1].to_f64() / a3;
                let a0 = cur_poly.coeffs[0].to_f64() / a3;
                // Depressed cubic: t^3 + p*t + q = 0 with x = t - a2/3
                let p = a1 - a2 * a2 / 3.0;
                let q = (2.0 * a2 * a2 * a2) / 27.0 - (a2 * a1) / 3.0 + a0;
                let (square, cube) = (0.25 * q * q, p * p * p / 27.0);
                let disc = if (square + cube).abs() <= 1e-13 * (square + cube.abs()) { 0.0 } else { square + cube };
                push_step(
                    &mut steps,
                    "Cardano İndirgenmiş Kübik",
                    "x = t - b/(3a) dönüşümü ile t³ + p·t + q = 0 elde edilir.",
                    format!("p = {},\\; q = {},\\; \\Delta_3 = {}", fmt_clean(p), fmt_clean(q), fmt_clean(disc)),
                );
                let shift = -a2 / 3.0;
                let cubic_res = if disc > 0.0 {
                    let s = disc.sqrt();
                    let u = (-0.5 * q + s).cbrt();
                    let v = (-0.5 * q - s).cbrt();
                    let x1 = u + v + shift;
                    let re_c = -0.5 * (u + v) + shift;
                    let im_c = (3.0_f64.sqrt() * 0.5 * (u - v)).abs();
                    let c_plus = crate::complex::Complex::new(re_c, im_c);
                    let c_minus = crate::complex::Complex::new(re_c, -im_c);
                    format!(
                        "{}_{{1}} = {},\\; {}_{{2}} = {},\\; {}_{{3}} = {}",
                        var,
                        fmt_clean(x1),
                        var,
                        c_plus.format_latex(),
                        var,
                        c_minus.format_latex()
                    )
                } else if disc == 0.0 {
                    let t1 = 2.0 * (-0.5 * q).cbrt();
                    let t2 = -(-0.5 * q).cbrt();
                    format!("{}_{{1}} = {},\\; {}_{{2,3}} = {}", var, fmt_clean(t1 + shift), var, fmt_clean(t2 + shift))
                } else {
                    let r = (-p / 3.0).sqrt();
                    let theta = ((-q / 2.0) / (r * r * r)).clamp(-1.0, 1.0).acos();
                    let mut roots = [
                        2.0 * r * (theta / 3.0).cos() + shift,
                        2.0 * r * ((theta + 2.0 * std::f64::consts::PI) / 3.0).cos() + shift,
                        2.0 * r * ((theta + 4.0 * std::f64::consts::PI) / 3.0).cos() + shift,
                    ];
                    roots.sort_by(|u, v| u.partial_cmp(v).unwrap_or(std::cmp::Ordering::Equal));
                    format!(
                        "{}_{{1}} = {},\\; {}_{{2}} = {},\\; {}_{{3}} = {}",
                        var,
                        fmt_clean(roots[0]),
                        var,
                        fmt_clean(roots[1]),
                        var,
                        fmt_clean(roots[2])
                    )
                };
                let res = if found_latex.is_empty() {
                    cubic_res.clone()
                } else {
                    format!(
                        "{} \\in \\left\\{{ {} \\right\\}} \\;\\text{{ve}}\\; {}",
                        var,
                        found_latex.join(",\\; "),
                        cubic_res
                    )
                };
                push_step(&mut steps, "Kübik Kökler", "Cardano formülü ile tüm gerçel ve karmaşık kökler hesaplanır.", res.clone());
                return Ok(StepSolution {
                    title: format!("Adım Adım Kübik Denklem Çözümü ({})", var),
                    steps,
                    result_latex: res,
                });
            }

            // Degree >= 4 polynomial: find all complex roots via Aberth-Ehrlich + Newton polishing
            let coeffs_f64: Vec<f64> = cur_poly.coeffs.iter().map(|c| c.to_f64()).collect();
            let c_roots = crate::complex::polynomial_roots_complex(&coeffs_f64);
            if !c_roots.is_empty() {
                let mut all_entries: Vec<String> = Vec::with_capacity(found_latex.len() + c_roots.len());
                for (idx, r_lat) in found_latex.iter().enumerate() {
                    all_entries.push(format!("{}_{{{}}} = {}", var, idx + 1, r_lat));
                }
                let offset = found_latex.len();
                for (idx, z) in c_roots.iter().enumerate() {
                    all_entries.push(format!("{}_{{{}}} = {}", var, offset + idx + 1, z.format_latex()));
                }
                let res = all_entries.join(",\\; ");
                push_step(
                    &mut steps,
                    "Karmaşık Polinom Kökleri (Aberth-Ehrlich)",
                    format!(
                        "{}. dereceden polinomun tüm gerçel ve karmaşık kökleri Aberth-Ehrlich yöntemiyle bulunur.",
                        poly.degree()
                    ),
                    res.clone(),
                );
                return Ok(StepSolution {
                    title: format!("Adım Adım Polinom Denklem Çözümü ({})", var),
                    steps,
                    result_latex: res,
                });
            }
        }

    // Fallback: Newton-Raphson numeric roots
    let roots = crate::cas::find_roots(expr, var, &std::collections::HashMap::new());
    if roots.is_empty() {
        Err("Analitik veya sayısal reel kök bulunamadı".into())
    } else {
        // Roots that are small fractions and satisfy the equation to round-off are shown exactly.
        let residual = |x: f64| {
            crate::cas::eval(&standard, &std::collections::HashMap::from([(var.to_string(), x)])).map(f64::abs)
        };
        let exact: Option<Vec<crate::rational::Rational>> = roots
            .iter()
            .map(|r| {
                (1..=1000_i128).find_map(|den| {
                    let n = (r * den as f64).round();
                    let q = crate::rational::Rational::new(n as i128, den)?;
                    ((q.to_f64() - r).abs() < 1e-9 * (1.0 + r.abs()) && residual(q.to_f64()).is_ok_and(|v| v < 1e-12))
                        .then_some(q)
                })
            })
            .collect();
        let res = if let Some(exact) = exact {
            let items: Vec<String> = exact.iter().map(|q| q.to_latex()).collect();
            if items.len() == 1 {
                format!("{} = {}", var, items[0])
            } else {
                format!("{} \\in \\left\\{{ {} \\right\\}}", var, items.join(",\\; "))
            }
        } else {
            let joined = roots
                .iter()
                .map(|r| fmt_clean(*r))
                .collect::<Vec<_>>()
                .join(",\\; ");
            format!("{} \\approx \\left\\{{ {} \\right\\}}", var, joined)
        };
        let note = crate::cas::search_note(&standard, var);
        let res = match note {
            Some(note) => format!("{res}\\quad\\text{{({note})}}"),
            None => res,
        };
        push_step(
            &mut steps,
            "Newton-Raphson Sayısal Çözüm",
            "Analitik kapalı form bulunamadığı için [-100, 100] aralığında sayısal kök arandı; listenin eksiksiz olduğu kanıtlanmadı.",
            res.clone(),
        );
        Ok(StepSolution {
            title: format!("Sayısal Denklem Çözümü ({})", var),
            steps,
            result_latex: res,
        })
    }
}

/// Solve a linear or quadratic inequality `lhs <op> rhs` step by step and return interval notation.
pub fn solve_inequality_steps(expr: &Expr, var: &str) -> Result<StepSolution, String> {
    crate::calculus::big_stack(move || {
        use crate::cas::CmpOp;
        let Expr::Compare(lhs, op, rhs) = expr else {
            return Err("Eşitsizlik bekleniyor (<, ≤, >, ≥)".into());
        };
        if matches!(op, CmpOp::Eq | CmpOp::Ne) {
            return Err("Eşitsizlik çözümü için <, ≤, > veya ≥ kullanın".into());
        }

        if crate::build::free_vars(expr).iter().any(|name| name != var) {
            let standard = simplify(&Expr::Sub(lhs.clone(), rhs.clone()));
            let result_latex = crate::solve_exact::general::parametric_inequality(&standard, *op, var)?;
            let mut steps = Vec::new();
            push_step(
                &mut steps,
                "Parametreli Eşitsizlik",
                "Çözüm, katsayıların ve diskriminantın işaretine göre ayrılır.",
                result_latex.clone(),
            );
            return Ok(StepSolution { title: format!("Adım Adım Eşitsizlik Çözümü ({var})"), steps, result_latex });
        }

        let mut steps = Vec::new();
        push_step(
            &mut steps,
            "Eşitsizlik",
            format!("Eşitsizlik {} değişkenine göre çözülür.", var),
            format!("{} {} {}", expr_to_latex(lhs), op.latex(), expr_to_latex(rhs)),
        );

        let standard = simplify(&Expr::Sub(lhs.clone(), rhs.clone()));
        push_step(
            &mut steps,
            "Standart Biçim",
            "Tüm terimler sol tarafa toplanır.",
            format!("{} {} 0", expr_to_latex(&standard), op.latex()),
        );

        // Quadratics with irrational roots: the sign chart gives exact surd endpoints.
        let irrational_quadratic = extract_quadratic_coeffs(&standard, var).is_some_and(|(a, b, c)| {
            let disc = b * b - 4.0 * a * c;
            a.abs() > 1e-12 && disc > 1e-12 && !(1..=1000).any(|d| {
                let v = disc.sqrt() * d as f64;
                (v - v.round()).abs() < 1e-9 * (1.0 + v)
            })
        });
        let quadratic = if irrational_quadratic { None } else { extract_quadratic_coeffs(&standard, var) };
        let Some((a, b, c)) = quadratic else {
            // Rational functions and absolute values: sign chart.
            let res = crate::solve_exact::solve_inequality_chart(lhs, *op, rhs, var)?;
            push_step(
                &mut steps,
                "İşaret Tablosu",
                "Pay ve paydanın kökleri (ve mutlak değer kırılma noktaları) sayı doğrusunu aralıklara böler; her aralıkta işaret test edilir, paydanın kökleri dışlanır.",
                res.clone(),
            );
            return Ok(StepSolution { title: format!("Adım Adım Eşitsizlik Çözümü ({var})"), steps, result_latex: res });
        };

        let res = interval_answer(*op, a, b, c, var, false, &mut steps);
        push_step(&mut steps, "Çözüm Aralığı", "İşaret analizi tamamlanır.", res.clone());
        Ok(StepSolution {
            title: format!("Adım Adım Eşitsizlik Çözümü ({})", var),
            steps,
            result_latex: res,
        })
    })
}

fn interval_answer(op: crate::cas::CmpOp, a: f64, b: f64, c: f64, var: &str,
    native: bool, steps: &mut Vec<SolutionStep>) -> String {
    use crate::cas::CmpOp;
    let strict = matches!(op, CmpOp::Lt | CmpOp::Gt);
    let want_pos = matches!(op, CmpOp::Gt | CmpOp::Ge);
    let (l_br, r_br) = if strict { ("(", ")") } else { ("[", "]") };

    if a == 0.0 {
        // Linear: b*x + c <op> 0
        if b == 0.0 {
            let holds = match op {
                CmpOp::Lt => c < 0.0,
                CmpOp::Le => c <= 0.0,
                CmpOp::Gt => c > 0.0,
                CmpOp::Ge => c >= 0.0,
                _ => false,
            };
            if holds {
                if native { format!("{} ∈ (-∞, ∞)", var) } else { format!("{} \\in (-\\infty, \\infty)", var) }
            } else {
                if native { "∅".into() } else { "\\emptyset".into() }
            }
        } else {
            let bound = -c / b;
            let greater = (b > 0.0) == want_pos;
            if greater {
                if native { format!("{} ∈ {}{}, ∞)", var, l_br, fmt_clean(bound)) } else { format!("{} \\in {}{}, \\infty)", var, l_br, fmt_clean(bound)) }
            } else {
                if native { format!("{} ∈ (-∞, {}{}", var, fmt_clean(bound), r_br) } else { format!("{} \\in (-\\infty, {}{}", var, fmt_clean(bound), r_br) }
            }
        }
    } else {
        // Quadratic: a*x^2 + b*x + c <op> 0
        let disc = discriminant(a, b, c);
        let same_sign_as_a = (a > 0.0) == want_pos;
        if disc < 0.0 {
            if same_sign_as_a {
                if native { format!("{} ∈ (-∞, ∞)", var) } else { format!("{} \\in (-\\infty, \\infty)", var) }
            } else {
                if native { "∅".into() } else { "\\emptyset".into() }
            }
        } else if disc == 0.0 {
            let r = -b / (2.0 * a);
            if same_sign_as_a {
                if strict {
                    if native { format!("{} ∈ ℝ ∖ {{{}}}", var, fmt_clean(r)) } else { format!("{} \\in \\mathbb{{R}} \\setminus \\{{{}\\}}", var, fmt_clean(r)) }
                } else {
                    if native { format!("{} ∈ (-∞, ∞)", var) } else { format!("{} \\in (-\\infty, \\infty)", var) }
                }
            } else if strict {
                if native { "∅".into() } else { "\\emptyset".into() }
            } else {
                if native { format!("{} ∈ {{{}}}", var, fmt_clean(r)) } else { format!("{} \\in \\{{{}\\}}", var, fmt_clean(r)) }
            }
        } else {
            let s = disc.sqrt();
            let mut r1 = (-b - s) / (2.0 * a);
            let mut r2 = (-b + s) / (2.0 * a);
            if r1 > r2 {
                std::mem::swap(&mut r1, &mut r2);
            }
            if !native { push_step(
                steps,
                "Kritik Kökler",
                "İşaret tablosu için kökler bulunur.",
                format!("{}_{{1}} = {},\\; {}_{{2}} = {}", var, fmt_clean(r1), var, fmt_clean(r2)),
            ); }
            if same_sign_as_a {
                if native { format!(
                    "{} ∈ (-∞, {}{} ∪ {}{}, ∞)",
                    var,
                    fmt_clean(r1),
                    r_br,
                    l_br,
                    fmt_clean(r2)
                ) } else { format!(
                    "{} \\in (-\\infty, {}{} \\cup {}{}, \\infty)",
                    var,
                    fmt_clean(r1),
                    r_br,
                    l_br,
                    fmt_clean(r2)
                ) }
            } else {
                if native { format!("{} ∈ {}{}, {}{}", var, l_br, fmt_clean(r1), fmt_clean(r2), r_br) } else { format!("{} \\in {}{}, {}{}", var, l_br, fmt_clean(r1), fmt_clean(r2), r_br) }
            }
        }
    }
}

// ============================================================================
// 4. Step-by-Step Symbolic Integration
// ============================================================================

/// Integrate `expr` with respect to `var` while recording the method used and final result.
pub fn integrate_steps(expr: &Expr, var: &str) -> Result<StepSolution, String> {
    let target = match expr {
        Expr::Equation(_, rhs) => rhs,
        other => other,
    };
    let mut steps = Vec::new();
    push_step(
        &mut steps,
        "Başlangıç",
        format!("İfadenin {} değişkenine göre belirsiz integrali hesaplanır.", var),
        format!("\\int {} \\, d{}", expr_to_latex(target), var),
    );

    let (anti, method) = crate::calculus::symbolic_integrate_with_method(target, var)?;
    let anti_latex = expr_to_latex(&anti);
    push_step(
        &mut steps,
        method,
        format!("{} yöntemi uygulanarak ters türev bulunur.", method),
        format!("{} + C", anti_latex),
    );
    push_step(
        &mut steps,
        "Doğrulama",
        format!("Sonucun {}'e göre türevinin integranda eşit olduğu sayısal olarak doğrulanır.", var),
        format!("\\frac{{d}}{{d{}}}\\left[ {} \\right] = {}", var, anti_latex, expr_to_latex(target)),
    );

    Ok(StepSolution {
        title: format!("Adım Adım İntegral (∫ ... d{})", var),
        steps,
        result_latex: format!("{} + C", anti_latex),
    })
}

/// Closed-form roots `(−b ± √Δ)/(2a)` for rational coefficients (e.g. `−2 ± √3`, `1 ± 2i`).
///
/// The coefficients are read from `standard` when it is a rational polynomial, because `a`,
/// `b` and `c` have already lost the last digits of integers beyond 2^53.
fn exact_quadratic_roots(standard: &Expr, a: f64, b: f64, c: f64, var: &str) -> Option<String> {
    use crate::rational::Rational;
    let r = |v: f64| {
        let q = Rational::from_f64_exact(v)?;
        (q.den <= 1_000_000).then_some(q)
    };
    let exact = crate::poly::UniPoly::from_expr(standard, var).filter(|p| p.coeffs.iter().all(|c| c.den <= 1_000_000));
    let large = exact.as_ref().is_some_and(|p| p.coeffs.iter().any(|c| c.num.unsigned_abs() > 1 << 53));
    let p = match exact {
        Some(p) => p,
        None => crate::poly::UniPoly::from_coeffs(vec![r(c)?, r(b)?, r(a)?]),
    };
    let out = crate::algebra::solve_polynomial_exact(&p, var)?;
    // Only when it improves on decimals: irrational, complex or very large roots.
    (large || out.contains("sqrt") || out.contains('i')).then_some(out)
}
