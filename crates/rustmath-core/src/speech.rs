use crate::ast::{AccentKind, BigOpKind, FractionKind, MathList, Node, StyleKind};

/// Target language for accessible natural-language math speech synthesis (`aria-label`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpeechLang {
    Turkish,
    English,
}

/// Convert a `MathList` AST into accessible natural-language Turkish speech
/// (e.g. `\frac{x^2 + 1}{\sqrt{x}}` -> `"x kare artı 1 bölü karekök x"`).
pub fn to_speech_tr(list: &MathList) -> String {
    list_to_speech(list, SpeechLang::Turkish)
}

/// Convert a `MathList` AST into accessible natural-language English speech
/// (e.g. `\frac{x^2 + 1}{\sqrt{x}}` -> `"x squared plus 1 over square root of x"`).
pub fn to_speech_en(list: &MathList) -> String {
    list_to_speech(list, SpeechLang::English)
}

/// Convert a `MathList` AST into natural-language speech in `lang`.
pub fn list_to_speech(list: &MathList, lang: SpeechLang) -> String {
    let parts: Vec<String> = list
        .nodes
        .iter()
        .map(|n| node_to_speech(n, lang))
        .filter(|s| !s.is_empty())
        .collect();
    parts.join(" ")
}

fn node_to_speech(node: &Node, lang: SpeechLang) -> String {
    let tr = lang == SpeechLang::Turkish;
    match node {
        Node::Symbol { display, .. } => match display.as_str() {
            "+" => if tr { "artı" } else { "plus" }.into(),
            "−" | "-" => if tr { "eksi" } else { "minus" }.into(),
            "×" | "·" => if tr { "çarpı" } else { "times" }.into(),
            "÷" => if tr { "bölü" } else { "divided by" }.into(),
            "=" => if tr { "eşittir" } else { "equals" }.into(),
            "≠" => if tr { "eşit değildir" } else { "is not equal to" }.into(),
            "<" => if tr { "küçüktür" } else { "less than" }.into(),
            ">" => if tr { "büyüktür" } else { "greater than" }.into(),
            "≤" => if tr { "küçük eşittir" } else { "less than or equal to" }.into(),
            "≥" => if tr { "büyük eşittir" } else { "greater than or equal to" }.into(),
            "≈" => if tr { "yaklaşık eşittir" } else { "approximately equals" }.into(),
            "±" => if tr { "artı eksi" } else { "plus or minus" }.into(),
            "∞" => if tr { "sonsuz" } else { "infinity" }.into(),
            "π" => "pi".into(),
            "α" => if tr { "alfa" } else { "alpha" }.into(),
            "β" => "beta".into(),
            "γ" => "gamma".into(),
            "δ" | "Δ" => "delta".into(),
            "θ" => if tr { "teta" } else { "theta" }.into(),
            "λ" => "lambda".into(),
            "μ" => if tr { "mü" } else { "mu" }.into(),
            "σ" | "Σ" => "sigma".into(),
            "ω" | "Ω" => "omega".into(),
            "→" => if tr { "gider" } else { "approaches" }.into(),
            "⇌" => if tr { "denge ok" } else { "in equilibrium with" }.into(),
            "∂" => if tr { "kısmi türev" } else { "partial" }.into(),
            "∇" => "nabla".into(),
            "∈" => if tr { "elemanıdır" } else { "in" }.into(),
            _ => display.clone(),
        },
        Node::Function { name } => match name.as_str() {
            "sin" => if tr { "sinüs" } else { "sine" }.into(),
            "cos" => if tr { "kosinüs" } else { "cosine" }.into(),
            "tan" => if tr { "tanjant" } else { "tangent" }.into(),
            "ln" => if tr { "doğal logaritma" } else { "natural log" }.into(),
            "log" => if tr { "logaritma" } else { "log" }.into(),
            "det" => "determinant".into(),
            _ => name.clone(),
        },
        Node::Fraction { num, den, kind } => {
            let n = list_to_speech(num, lang);
            let d = list_to_speech(den, lang);
            if *kind == FractionKind::Binomial {
                if tr {
                    format!("{}'in {}'li kombinasyonu", n, d)
                } else {
                    format!("{} choose {}", n, d)
                }
            } else if tr {
                format!("{} bölü {}", n, d)
            } else {
                format!("{} over {}", n, d)
            }
        }
        Node::Radical { radicand, index } => {
            let r = list_to_speech(radicand, lang);
            match index {
                None => {
                    if tr {
                        format!("karekök {}", r)
                    } else {
                        format!("square root of {}", r)
                    }
                }
                Some(idx) => {
                    let i = list_to_speech(idx, lang);
                    if tr {
                        format!("{}. dereceden kök {}", i, r)
                    } else {
                        format!("{} root of {}", i, r)
                    }
                }
            }
        }
        Node::Script { base, sup, sub } => {
            let mut out = list_to_speech(base, lang);
            if let Some(lo) = sub {
                let s = list_to_speech(lo, lang);
                if tr {
                    out.push_str(&format!(" alt indis {}", s));
                } else {
                    out.push_str(&format!(" sub {}", s));
                }
            }
            if let Some(hi) = sup {
                let s = list_to_speech(hi, lang);
                let phrase = match (tr, s.trim()) {
                    (true, "2") => " kare".to_string(),
                    (true, "3") => " küp".to_string(),
                    (true, other) => format!(" üssü {}", other),
                    (false, "2") => " squared".to_string(),
                    (false, "3") => " cubed".to_string(),
                    (false, other) => format!(" to the power of {}", other),
                };
                out.push_str(&phrase);
            }
            out.trim().to_string()
        }
        Node::BigOp { kind, lower, upper } => {
            let op = match (kind, tr) {
                (BigOpKind::Sum, true) => "toplam",
                (BigOpKind::Sum, false) => "sum",
                (BigOpKind::Prod, true) => "çarpım",
                (BigOpKind::Prod, false) => "product",
                (BigOpKind::Integral, _) => "integral",
                (BigOpKind::DoubleIntegral, true) => "çift katlı integral",
                (BigOpKind::DoubleIntegral, false) => "double integral",
                (BigOpKind::TripleIntegral, true) => "üç katlı integral",
                (BigOpKind::TripleIntegral, false) => "triple integral",
                (BigOpKind::ContourIntegral, true) => "kapalı eğri integrali",
                (BigOpKind::ContourIntegral, false) => "contour integral",
                (BigOpKind::Limit, _) => "limit",
                (BigOpKind::XRightArrow, true) => "sağa ok",
                (BigOpKind::XRightArrow, false) => "right arrow",
                (BigOpKind::XLeftArrow, true) => "sola ok",
                (BigOpKind::XLeftArrow, false) => "left arrow",
                _ => kind.symbol(),
            };
            let mut s = op.to_string();
            if let Some(lo) = lower {
                let l = list_to_speech(lo, lang);
                if !l.is_empty() {
                    if tr {
                        s.push_str(&format!(" {}'den", l));
                    } else {
                        s.push_str(&format!(" from {}", l));
                    }
                }
            }
            if let Some(hi) = upper {
                let u = list_to_speech(hi, lang);
                if !u.is_empty() {
                    if tr {
                        s.push_str(&format!(" {}'e", u));
                    } else {
                        s.push_str(&format!(" to {}", u));
                    }
                }
            }
            s
        }
        Node::Delimiter { body, .. } => {
            let inner = list_to_speech(body, lang);
            if tr {
                format!("parantez {} parantez kapat", inner)
            } else {
                format!("open {} close", inner)
            }
        }
        Node::Matrix { rows, .. } => {
            let r = rows.len();
            let c = rows.first().map(|row| row.len()).unwrap_or(0);
            if tr {
                format!("{} çarpı {} matris", r, c)
            } else {
                format!("{} by {} matrix", r, c)
            }
        }
        Node::Accent { kind, body } => {
            let b = list_to_speech(body, lang);
            match (kind, tr) {
                (AccentKind::Hat, true) => format!("şapkalı {}", b),
                (AccentKind::Hat, false) => format!("{} hat", b),
                (AccentKind::Vec, true) => format!("vektör {}", b),
                (AccentKind::Vec, false) => format!("vector {}", b),
                (AccentKind::Dot, true) => format!("noktalı {}", b),
                (AccentKind::Dot, false) => format!("{} dot", b),
                (AccentKind::Ddot, true) => format!("çift noktalı {}", b),
                (AccentKind::Ddot, false) => format!("{} double dot", b),
                (AccentKind::Bar | AccentKind::Overline, true) => format!("üzeri çizgili {}", b),
                (AccentKind::Bar | AccentKind::Overline, false) => format!("{} bar", b),
                _ => b,
            }
        }
        Node::Styled { style, body } => match style {
            StyleKind::Space(_) | StyleKind::Phantom | StyleKind::NoTag => String::new(),
            StyleKind::Overset(top) => {
                let t = list_to_speech(top, lang);
                let b = list_to_speech(body, lang);
                if tr {
                    format!("{} üzerinde {}", b, t)
                } else {
                    format!("{} over {}", t, b)
                }
            }
            StyleKind::Underset(bot) => {
                let lo = list_to_speech(bot, lang);
                let b = list_to_speech(body, lang);
                if tr {
                    format!("{} altında {}", b, lo)
                } else {
                    format!("{} under {}", lo, b)
                }
            }
            _ => list_to_speech(body, lang),
        },
        Node::Placeholder => if tr { "boş kutu" } else { "placeholder" }.into(),
    }
}
