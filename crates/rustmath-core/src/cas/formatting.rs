use super::*;

/// Convert symbolic `Expr` back to clean LaTeX string.
pub fn expr_to_latex(expr: &Expr) -> String {
    expr_to_latex_prec(expr, 0)
}

pub(super) fn format_num(v: f64) -> String {
    if v == f64::INFINITY {
        "\\infty".into()
    } else if v == f64::NEG_INFINITY {
        "-\\infty".into()
    } else {
        v.to_string()
    }
}

pub(super) fn expr_to_latex_prec(expr: &Expr, parent_prec: u8) -> String {
    match expr {
        Expr::Num(v) if parent_prec >= 4 && *v < 0.0 => format!("\\left({v}\\right)"),
        Expr::Num(v) => format_num(*v),
        Expr::Var(v) => {
            if v == "pi" || v == "π" {
                "\\pi".into()
            } else if v == "ω" || v == "omega" {
                "\\omega".into()
            } else if let Some(unit) = crate::units::boxed_unit(v) {
                format!("\\unit{{{unit}}}")
            } else {
                v.clone()
            }
        }
        Expr::Neg(a) => {
            let inner = expr_to_latex_prec(a, if matches!(**a, Expr::Mul(..)) { 2 } else { 3 });
            let s = format!("-{}", inner);
            if parent_prec > 2 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Add(a, b) => {
            let left = expr_to_latex_prec(a, 1);
            let right = expr_to_latex_prec(b, 1);
            let s = if let Some(rest) = right.strip_prefix('-') {
                format!("{left} - {rest}")
            } else {
                format!("{left} + {right}")
            };
            if parent_prec > 1 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Sub(a, b) => {
            let s = format!("{} - {}", expr_to_latex_prec(a, 1), expr_to_latex_prec(b, 2));
            if parent_prec > 1 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Mul(a, b) => {
            let ls = expr_to_latex_prec(a, 2);
            let rs = expr_to_latex_prec(b, 2);
            let sep = match (a.as_ref(), b.as_ref()) {
                // `3·1^2` must not run together as `31^2`
                _ if rs.starts_with(|c: char| c.is_ascii_digit()) => " \\cdot ",
                (left, right) if crate::units::measured_pair(left, right) => "\\,",
                (Expr::Var(_), Expr::Call(_, _)) |
                (Expr::Num(_), Expr::Var(_) | Expr::Call(_, _) | Expr::Pow(_, _)) => "",
                _ => " \\cdot ",
            };
            let s = format!("{}{}{}", ls, sep, rs);
            if parent_prec > 2 {
                format!("\\left({}\\right)", s)
            } else {
                s
            }
        }
        Expr::Div(a, b) => {
            let s = format!(
                "\\frac{{{}}}{{{}}}",
                expr_to_latex_prec(a, 0),
                expr_to_latex_prec(b, 0)
            );
            if parent_prec >= 4 {
                format!("\\left({s}\\right)")
            } else {
                s
            }
        }
        Expr::Pow(a, b) => {
            if let Some(unit) = crate::units::unit_power(a, b) {
                return format!("\\unit{{{unit}}}");
            }
            let power = format!("{}^{{{}}}", expr_to_latex_prec(a, 4), expr_to_latex_prec(b, 0));
            if parent_prec >= 4 { format!("\\left({power}\\right)") } else { power }
        }
        Expr::Call(name, arg) => match name.as_str() {
            "sqrt" => {
                let s = format!("\\sqrt{{{}}}", expr_to_latex_prec(arg, 0));
                if parent_prec >= 4 {
                    format!("\\left({s}\\right)")
                } else {
                    s
                }
            }
            "cbrt" => {
                let s = format!("\\sqrt[3]{{{}}}", expr_to_latex_prec(arg, 0));
                if parent_prec >= 4 {
                    format!("\\left({s}\\right)")
                } else {
                    s
                }
            }
            "double_factorial" | "factorial2" => {
                let s = format!("{}!!", expr_to_latex_prec(arg, 4));
                if parent_prec >= 4 {
                    format!("\\left({s}\\right)")
                } else {
                    s
                }
            }
            "gamma" | "Gamma" => format!("\\Gamma\\left({}\\right)", expr_to_latex_prec(arg, 0)),
            "zeta" => format!("\\zeta\\left({}\\right)", expr_to_latex_prec(arg, 0)),
            "digamma" | "psi" => format!("\\psi\\left({}\\right)", expr_to_latex_prec(arg, 0)),
            "euler_totient" | "totient" | "phi" => {
                format!("\\varphi\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "log2" => format!("\\log_{{2}}\\left({}\\right)", expr_to_latex_prec(arg, 0)),
            "log10" => format!("\\log_{{10}}\\left({}\\right)", expr_to_latex_prec(arg, 0)),
            "E1" | "E_1" => {
                format!("\\operatorname{{E}}_{{1}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "fresnel_s" | "fresnels" | "fresnelS" | "S" => {
                format!("\\operatorname{{S}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "fresnel_c" | "fresnelc" | "fresnelC" | "C" => {
                format!("\\operatorname{{C}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "airy_ai" | "Ai" => {
                format!("\\operatorname{{Ai}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "airy_bi" | "Bi" => {
                format!("\\operatorname{{Bi}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "airy_ai_prime" | "Ai_prime" | "aiprime" => {
                format!("\\operatorname{{Ai}}'\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "airy_bi_prime" | "Bi_prime" | "biprime" => {
                format!("\\operatorname{{Bi}}'\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "elliptic_k" | "ellipk" | "K" => {
                format!("\\operatorname{{K}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "elliptic_e" | "ellipe" | "E" => {
                format!("\\operatorname{{E}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "lambertw" | "W" | "W_0" => {
                format!("W_{{0}}\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            "delta" | "dirac" | "dirac_delta" => {
                format!("\\delta\\left({}\\right)", expr_to_latex_prec(arg, 0))
            }
            _ if crate::symbols::is_known_function(name) => {
                format!("\\{}\\left({}\\right)", name, expr_to_latex_prec(arg, 0))
            }
            _ => format!(
                "\\operatorname{{{}}}\\left({}\\right)",
                name.replace('_', "\\_"),
                expr_to_latex_prec(arg, 0)
            ),
        },
        Expr::CallMulti(name, args) => match (name.as_str(), args.as_slice()) {
            ("mod" | "bmod", [a, b]) => {
                let s = format!(
                    "{} \\bmod {}",
                    expr_to_latex_prec(a, 2),
                    expr_to_latex_prec(b, 3)
                );
                if parent_prec > 2 {
                    format!("\\left({s}\\right)")
                } else {
                    s
                }
            }
            ("log", [x, b]) => format!(
                "\\log_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(b, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("robinzero", [rest @ .., n]) => format!(
                "\\zeta_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(n, 0),
                rest.iter().map(|e| expr_to_latex_prec(e, 0)).collect::<Vec<_>>().join(", ")
            ),
            ("EllipticPi" | "ellipticPi", [n, phi, m]) => format!(
                "\\Pi\\left({}; {} \\mid {}\\right)",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(phi, 0),
                expr_to_latex_prec(m, 0)
            ),
            ("polygamma", [n, x]) => format!(
                "\\psi^{{\\left({}\\right)}}\\left({}\\right)",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("beta" | "Beta", [a, b]) => format!(
                "\\Beta\\left({}, {}\\right)",
                expr_to_latex_prec(a, 0),
                expr_to_latex_prec(b, 0)
            ),
            ("binomial" | "nCr" | "ncr" | "choose" | "binom", [n, k]) => format!(
                "\\binom{{{}}}{{{}}}",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(k, 0)
            ),
            ("jzero", [n, k]) => format!("j_{{{},{}}}",expr_to_latex_prec(n,0),expr_to_latex_prec(k,0)),
            ("bessel_j" | "besselj" | "J", [n, x]) => format!(
                "J_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("bessel_y" | "bessely" | "Y", [n, x]) => format!(
                "Y_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("bessel_i" | "besseli" | "I", [n, x]) => format!(
                "I_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("bessel_k" | "besselk" | "K", [n, x]) => format!(
                "K_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(n, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("lambertw" | "W", [k, x]) => format!(
                "W_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(k, 0),
                expr_to_latex_prec(x, 0)
            ),
            ("polylog" | "Li", [s, x]) => format!(
                "\\operatorname{{Li}}_{{{}}}\\left({}\\right)",
                expr_to_latex_prec(s, 0),
                expr_to_latex_prec(x, 0)
            ),
            _ => {
                let rendered: Vec<String> = args.iter().map(|a| expr_to_latex_prec(a, 0)).collect();
                if let Some(text) = crate::hypergeometric::latex(name, &rendered) {
                    return text;
                }
                let head = if crate::symbols::is_known_function(name) {
                    format!("\\{}", name)
                } else {
                    format!("\\operatorname{{{}}}", name.replace('_', "\\_"))
                };
                format!("{}\\left({}\\right)", head, rendered.join(", "))
            }
        },
        Expr::Index(base, indices) => {
            let idxs: Vec<String> = indices.iter().map(|e| expr_to_latex_prec(e, 0)).collect();
            format!(
                "{}\\left[{}\\right]",
                expr_to_latex_prec(base, 4),
                idxs.join(", ")
            )
        }
        Expr::Abs(a) => format!("\\left|{}\\right|", expr_to_latex_prec(a, 0)),
        Expr::Factorial(a) => {
            let s = format!("{}!", expr_to_latex_prec(a, 4));
            if parent_prec >= 4 {
                format!("\\left({s}\\right)")
            } else {
                s
            }
        }
        Expr::Equation(l, r) => format!("{} = {}", expr_to_latex_prec(l, 0), expr_to_latex_prec(r, 0)),
        Expr::Compare(l, op, r) => format!(
            "{} {} {}",
            expr_to_latex_prec(l, 0),
            op.latex(),
            expr_to_latex_prec(r, 0)
        ),
        Expr::ExactInt(s) => s.clone(),
        Expr::Piecewise(branches) => {
            let rows: Vec<String> = branches
                .iter()
                .map(|(v, c)| format!("{} & {}", expr_to_latex_prec(v, 0), cond_to_latex(c)))
                .collect();
            format!("\\begin{{cases}} {} \\end{{cases}}", rows.join(" \\\\ "))
        }
        Expr::Sum {
            var,
            start,
            end,
            body,
        } => {
            let s = format!(
                "\\sum_{{{}={}}}^{{{}}} {}",
                var,
                expr_to_latex_prec(start, 0),
                expr_to_latex_prec(end, 0),
                expr_to_latex_prec(body, 2)
            );
            if parent_prec >= 2 {
                format!("\\left({s}\\right)")
            } else {
                s
            }
        }
        Expr::Prod {
            var,
            start,
            end,
            body,
        } => {
            let s = format!(
                "\\prod_{{{}={}}}^{{{}}} {}",
                var,
                expr_to_latex_prec(start, 0),
                expr_to_latex_prec(end, 0),
                expr_to_latex_prec(body, 2)
            );
            if parent_prec >= 2 {
                format!("\\left({s}\\right)")
            } else {
                s
            }
        }
        Expr::Integral {
            var,
            lower,
            upper,
            body,
        } => {
            let s = format!(
                "\\int_{{{}}}^{{{}}} {} \\, \\mathrm{{d}}{}",
                expr_to_latex_prec(lower, 0),
                expr_to_latex_prec(upper, 0),
                expr_to_latex_prec(body, 1),
                var
            );
            if parent_prec >= 1 {
                format!("\\left({s}\\right)")
            } else {
                s
            }
        }
    }
}

pub(super) fn cond_to_latex(cond: &Condition) -> String {
    match cond {
        Condition::Always => "\\text{otherwise}".into(),
        Condition::Compare(l, op, r) => format!(
            "{} {} {}",
            expr_to_latex_prec(l, 0),
            op.latex(),
            expr_to_latex_prec(r, 0)
        ),
        Condition::And(a, b) => format!("{} \\land {}", cond_to_latex(a), cond_to_latex(b)),
        Condition::Or(a, b) => format!("{} \\lor {}", cond_to_latex(a), cond_to_latex(b)),
    }
}

pub fn expr_to_mathlist(expr: &Expr) -> MathList {
    super::notation::build(expr, 0)
}

