use crate::ast::{
    DelimiterKind, FractionKind, MathList, MatrixKind, Node, StyleKind, SymbolClass,
};

// ============================================================================
// 1. LaTeX Exporter
// ============================================================================

pub fn to_latex(list: &MathList) -> String {
    let mut out = String::new();
    for (i, node) in list.nodes.iter().enumerate() {
        let part = node_to_latex(node);
        // Add space if previous ended with an alphabetic LaTeX command and next starts with a letter
        if i > 0 && needs_latex_space(&out, &part) {
            out.push(' ');
        }
        out.push_str(&part);
    }
    out
}

fn needs_latex_space(prev: &str, next: &str) -> bool {
    let Some(next_first) = next.chars().next() else {
        return false;
    };
    if !next_first.is_ascii_alphabetic() {
        return false;
    }
    // Check if `prev` ends with `\command`
    if let Some(bs) = prev.rfind('\\') {
        let tail = &prev[bs + 1..];
        return !tail.is_empty() && tail.chars().all(|c| c.is_ascii_alphabetic());
    }
    false
}

fn node_to_latex(node: &Node) -> String {
    match node {
        Node::Symbol { latex, .. } => latex.clone(),
        Node::Function { name } => {
            if crate::symbols::is_known_function(name) {
                format!("\\{}", name)
            } else {
                format!("\\operatorname{{{}}}", name.replace('_', "\\_"))
            }
        }
        Node::Fraction { num, den, kind } => {
            let cmd = match kind {
                FractionKind::Standard => "\\frac",
                FractionKind::Display => "\\dfrac",
                FractionKind::Text => "\\tfrac",
                FractionKind::Binomial => "\\binom",
            };
            format!("{}{{{}}}{{{}}}", cmd, to_latex(num), to_latex(den))
        }
        Node::Radical { radicand, index } => {
            if let Some(idx) = index {
                format!("\\sqrt[{}]{{{}}}", to_latex(idx), to_latex(radicand))
            } else {
                format!("\\sqrt{{{}}}", to_latex(radicand))
            }
        }
        Node::Script { base, sup, sub } => {
            let mut s = if base.nodes.len() > 1 && !is_number(base) {
                format!("{{{}}}", to_latex(base))
            } else {
                to_latex(base)
            };
            if let Some(lo) = sub {
                s.push_str(&format!("_{{{}}}", to_latex(lo)));
            }
            if let Some(hi) = sup {
                s.push_str(&format!("^{{{}}}", to_latex(hi)));
            }
            s
        }
        Node::BigOp { kind, lower, upper } => {
            let mut s = kind.latex().to_string();
            if let Some(lo) = lower
                && !lo.is_empty() {
                    s.push_str(&format!("_{{{}}}", to_latex(lo)));
                }
            if let Some(hi) = upper
                && !hi.is_empty() {
                    s.push_str(&format!("^{{{}}}", to_latex(hi)));
                }
            s
        }
        Node::Delimiter { kind, body } => {
            let (l, r) = kind.latex_pair();
            format!("{} {} {}", l, to_latex(body), r)
        }
        Node::Matrix { kind, rows } => {
            let env = kind.latex_env();
            let row_strs: Vec<String> = rows
                .iter()
                .map(|row| row.iter().map(to_latex).collect::<Vec<_>>().join(" & "))
                .collect();
            format!(
                "\\begin{{{}}}{}\\end{{{}}}",
                env,
                row_strs.join(" \\\\ "),
                env
            )
        }
        Node::Accent { kind, body } => format!("{}{{{}}}", kind.latex(), to_latex(body)),
        Node::Styled { style, body } => match style {
            StyleKind::Bold => format!("\\mathbf{{{}}}", to_latex(body)),
            StyleKind::Blackboard => format!("\\mathbb{{{}}}", to_latex(body)),
            StyleKind::Calligraphic => format!("\\mathcal{{{}}}", to_latex(body)),
            StyleKind::Fraktur => format!("\\mathfrak{{{}}}", to_latex(body)),
            StyleKind::SansSerif => format!("\\mathsf{{{}}}", to_latex(body)),
            StyleKind::Monospace => format!("\\mathtt{{{}}}", to_latex(body)),
            StyleKind::Roman => format!("\\mathrm{{{}}}", to_latex(body)),
            StyleKind::Text => format!("\\text{{{}}}", to_unicode_plain(body)),
            StyleKind::Unit => format!("\\,\\unit{{{}}}", crate::units::unit_text(body)),
            StyleKind::Boxed => format!("\\boxed{{{}}}", to_latex(body)),
            StyleKind::Cancel => format!("\\cancel{{{}}}", to_latex(body)),
            StyleKind::Phantom => format!("\\phantom{{{}}}", to_latex(body)),
            StyleKind::Color(c) => format!("\\textcolor{{{}}}{{{}}}", c, to_latex(body)),
            StyleKind::ColorBox(bg) => format!("\\colorbox{{{}}}{{{}}}", bg, to_latex(body)),
            StyleKind::Space(mu) => match *mu {
                3 => "\\,".to_string(),
                4 => "\\:".to_string(),
                5 => "\\;".to_string(),
                -3 => "\\!".to_string(),
                18 => "\\quad".to_string(),
                36 => "\\qquad".to_string(),
                _ => "\\ ".to_string(),
            },
            StyleKind::CustomDelim(l, r) => format!("\\left{} {} \\right{}", l, to_latex(body), r),
            StyleKind::SizedDelim(lvl, ch) => {
                let cmd = match lvl {
                    1 => "\\big",
                    2 => "\\Big",
                    3 => "\\bigg",
                    _ => "\\Bigg",
                };
                format!("{}{}", cmd, ch)
            }
            StyleKind::MiddleDelim(ch) => format!("\\middle{}", ch),
            StyleKind::Overset(top) => format!("\\overset{{{}}}{{{}}}", to_latex(top), to_latex(body)),
            StyleKind::Underset(bot) => format!("\\underset{{{}}}{{{}}}", to_latex(bot), to_latex(body)),
            StyleKind::EquationTag => format!("\\tag{{{}}}", to_unicode_plain(body)),
            StyleKind::NoTag => "\\notag".to_string(),
        },
        Node::Placeholder => "\\square".to_string(),
    }
}

// ============================================================================
// 2. Typst Math Exporter
// ============================================================================

pub fn to_typst(list: &MathList) -> String {
    let is_digit = |node: &Node| matches!(node, Node::Symbol { class: SymbolClass::Number, .. });
    let mut out = String::new();
    for (i, node) in list.nodes.iter().enumerate() {
        // The digits of a number belong together; letters must stay apart.
        if i > 0 && !(is_digit(node) && is_digit(&list.nodes[i - 1])) {
            out.push(' ');
        }
        out.push_str(&node_to_typst(node));
    }
    out
}

/// A script applies to the whole base: `(a)/(b)^2` would square the denominator only.
fn script_base(base: &MathList, text: String) -> String {
    let single = match base.nodes.as_slice() {
        [] => true,
        [Node::Fraction { kind, .. }] => *kind == FractionKind::Binomial,
        // An outer script cannot be told from an inner one: `x^2^3`.
        [Node::Script { .. }] => false,
        [_] => true,
        nodes => nodes.iter().all(|n| matches!(n, Node::Symbol { class: SymbolClass::Number, .. })),
    };
    if single { text } else { format!("({text})") }
}

fn latex_sym_to_typst(latex: &str, display: &str) -> String {
    match latex {
        "\\alpha" => "alpha".into(),
        "\\beta" => "beta".into(),
        "\\gamma" => "gamma".into(),
        "\\delta" => "delta".into(),
        "\\epsilon" | "\\varepsilon" => "epsilon".into(),
        "\\zeta" => "zeta".into(),
        "\\eta" => "eta".into(),
        "\\theta" | "\\vartheta" => "theta".into(),
        "\\iota" => "iota".into(),
        "\\kappa" => "kappa".into(),
        "\\lambda" => "lambda".into(),
        "\\mu" => "mu".into(),
        "\\nu" => "nu".into(),
        "\\xi" => "xi".into(),
        "\\pi" => "pi".into(),
        "\\rho" => "rho".into(),
        "\\sigma" => "sigma".into(),
        "\\tau" => "tau".into(),
        "\\upsilon" => "upsilon".into(),
        "\\phi" | "\\varphi" => "phi".into(),
        "\\chi" => "chi".into(),
        "\\psi" => "psi".into(),
        "\\omega" => "omega".into(),
        "\\Gamma" => "Gamma".into(),
        "\\Delta" => "Delta".into(),
        "\\Theta" => "Theta".into(),
        "\\Lambda" => "Lambda".into(),
        "\\Xi" => "Xi".into(),
        "\\Pi" => "Pi".into(),
        "\\Sigma" => "Sigma".into(),
        "\\Phi" => "Phi".into(),
        "\\Psi" => "Psi".into(),
        "\\Omega" => "Omega".into(),
        "\\infty" => "oo".into(),
        "\\partial" => "diff".into(),
        "\\nabla" => "nabla".into(),
        "\\pm" => "plus.minus".into(),
        "\\mp" => "minus.plus".into(),
        "\\times" => "times".into(),
        "\\cdot" => "dot.op".into(),
        "\\div" => "div".into(),
        "\\leq" | "\\le" => "<=".into(),
        "\\geq" | "\\ge" => ">=".into(),
        "\\neq" | "\\ne" => "!=".into(),
        "\\approx" => "approx".into(),
        "\\equiv" => "equiv".into(),
        "\\to" | "\\rightarrow" => "->".into(),
        "\\leftarrow" => "<-".into(),
        "\\Rightarrow" => "=>".into(),
        "\\Leftrightarrow" => "<=>".into(),
        "\\forall" => "forall".into(),
        "\\exists" => "exists".into(),
        "\\in" => "in".into(),
        "\\notin" => "in.not".into(),
        "\\subset" => "subset".into(),
        "\\subseteq" => "subset.eq".into(),
        "\\cup" => "union".into(),
        "\\cap" => "sect".into(),
        "\\emptyset" => "emptyset".into(),
        "\\mathbb{R}" => "RR".into(),
        "\\mathbb{N}" => "NN".into(),
        "\\mathbb{Z}" => "ZZ".into(),
        "\\mathbb{Q}" => "QQ".into(),
        "\\mathbb{C}" => "CC".into(),
        _ => display.to_string(),
    }
}

fn node_to_typst(node: &Node) -> String {
    match node {
        Node::Symbol { display, latex, .. } => latex_sym_to_typst(latex, display),
        Node::Function { name } => name.clone(),
        Node::Fraction { num, den, kind } => {
            if *kind == FractionKind::Binomial {
                format!("binom({}, {})", to_typst(num), to_typst(den))
            } else {
                format!("({}) / ({})", to_typst(num), to_typst(den))
            }
        }
        Node::Radical { radicand, index } => {
            if let Some(idx) = index {
                format!("root({}, {})", to_typst(idx), to_typst(radicand))
            } else {
                format!("sqrt({})", to_typst(radicand))
            }
        }
        Node::Script { base, sup, sub } => {
            let mut s = script_base(base, to_typst(base));
            if let Some(lo) = sub {
                s.push_str(&format!("_({})", to_typst(lo)));
            }
            if let Some(hi) = sup {
                s.push_str(&format!("^({})", to_typst(hi)));
            }
            s
        }
        Node::BigOp { kind, lower, upper } => {
            let mut s = kind.typst().to_string();
            if let Some(lo) = lower
                && !lo.is_empty() {
                    s.push_str(&format!("_({})", to_typst(lo)));
                }
            if let Some(hi) = upper
                && !hi.is_empty() {
                    s.push_str(&format!("^({})", to_typst(hi)));
                }
            s
        }
        Node::Delimiter { kind, body } => {
            let inner = to_typst(body);
            match kind {
                DelimiterKind::Paren => format!("({})", inner),
                DelimiterKind::Bracket => format!("[{}]", inner),
                DelimiterKind::Brace => format!("lr({{ {} }})", inner),
                DelimiterKind::Abs => format!("abs({})", inner),
                DelimiterKind::Norm => format!("norm({})", inner),
                DelimiterKind::Angle => format!("angle.l {} angle.r", inner),
                DelimiterKind::Floor => format!("floor({})", inner),
                DelimiterKind::Ceil => format!("ceil({})", inner),
            }
        }
        Node::Matrix { kind, rows } => {
            match kind {
                MatrixKind::Cases => {
                    let row_strs: Vec<String> = rows
                        .iter()
                        .map(|row| row.iter().map(to_typst).collect::<Vec<_>>().join(", "))
                        .collect();
                    format!("cases({})", row_strs.join(", "))
                }
                MatrixKind::Aligned | MatrixKind::Align | MatrixKind::AlignStar => {
                    rows.iter()
                        .map(|row| row.iter().map(to_typst).collect::<Vec<_>>().join(" & "))
                        .collect::<Vec<_>>()
                        .join(" \\ ")
                }
                MatrixKind::Gather | MatrixKind::GatherStar => {
                    rows.iter()
                        .map(|row| row.iter().map(to_typst).collect::<Vec<_>>().join(" "))
                        .collect::<Vec<_>>()
                        .join(" \\ ")
                }
                _ => {
                    let row_strs: Vec<String> = rows
                        .iter()
                        .map(|row| row.iter().map(to_typst).collect::<Vec<_>>().join(", "))
                        .collect();
                    let delim = match kind {
                        MatrixKind::Bracket => "delim: \"[\", ",
                        MatrixKind::Pipe => "delim: \"|\", ",
                        MatrixKind::Brace => "delim: \"{\", ",
                        MatrixKind::Plain => "delim: #none, ",
                        _ => "",
                    };
                    format!("mat({}{})", delim, row_strs.join("; "))
                }
            }
        }
        Node::Accent { kind, body } => format!("{}({})", kind.typst(), to_typst(body)),
        Node::Styled { style, body } => match style {
            StyleKind::Bold => format!("bold({})", to_typst(body)),
            StyleKind::Blackboard => format!("bb({})", to_typst(body)),
            StyleKind::Calligraphic => format!("cal({})", to_typst(body)),
            StyleKind::Fraktur => format!("frak({})", to_typst(body)),
            StyleKind::SansSerif => format!("sans({})", to_typst(body)),
            StyleKind::Monospace => format!("mono({})", to_typst(body)),
            StyleKind::Roman => format!("upright({})", to_typst(body)),
            StyleKind::Text => format!("{:?}", to_unicode_plain(body)),
            StyleKind::Unit => format!("thin upright({})", to_typst(body)),
            StyleKind::Boxed => format!("#rect(${}$)", to_typst(body)),
            StyleKind::Cancel => format!("cancel({})", to_typst(body)),
            StyleKind::Phantom => format!("hide({})", to_typst(body)),
            StyleKind::Color(c) => format!("#text(fill: {}, ${}$)", typst_color(c), to_typst(body)),
            StyleKind::ColorBox(bg) => format!("#box(fill: {}, ${}$)", typst_color(bg), to_typst(body)),
            StyleKind::Space(mu) => if *mu >= 18 { "quad".to_string() } else { "thin".to_string() },
            StyleKind::CustomDelim(l, r) => {
                let ls = if *l == '.' { String::new() } else { l.to_string() };
                let rs = if *r == '.' { String::new() } else { r.to_string() };
                format!("{}{}{}", ls, to_typst(body), rs)
            }
            StyleKind::SizedDelim(_, ch) | StyleKind::MiddleDelim(ch) => ch.to_string(),
            StyleKind::Overset(top) => format!("limits({})^{{{}}}", to_typst(body), to_typst(top)),
            StyleKind::Underset(bot) => format!("limits({})_{{{}}}", to_typst(body), to_typst(bot)),
            StyleKind::EquationTag => format!("/* ({}) */", to_unicode_plain(body)),
            StyleKind::NoTag => String::new(),
        },
        Node::Placeholder => "square".to_string(),
    }
}

// ============================================================================
// 3. MathML Core Exporter
// ============================================================================

pub fn to_mathml(list: &MathList) -> String {
    format!(
        "<math xmlns=\"http://www.w3.org/1998/Math/MathML\" display=\"block\">{}</math>",
        list_to_mathml(list)
    )
}

fn escape_xml(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn typst_color(color: &str) -> String {
    let named = color.chars().all(|c| c.is_ascii_alphabetic());
    if named { color.to_string() } else { format!("rgb({:?})", color) }
}

fn list_to_mathml(list: &MathList) -> String {
    if list.nodes.is_empty() {
        return "<mrow></mrow>".to_string();
    }
    if list.nodes.len() == 1 {
        return node_to_mathml(&list.nodes[0]);
    }
    let inner: String = list.nodes.iter().map(node_to_mathml).collect();
    format!("<mrow>{}</mrow>", inner)
}

fn node_to_mathml(node: &Node) -> String {
    match node {
        Node::Symbol { display, class, latex } => {
            let esc = escape_xml(display);
            if latex.starts_with(r"\mathrm{")
                || display.chars().all(|c| matches!(c, 'Α'..='Ω'))
            {
                return format!("<mi mathvariant=\"normal\">{esc}</mi>");
            }
            match class {
                SymbolClass::Number => format!("<mn>{}</mn>", esc),
                SymbolClass::Binary
                | SymbolClass::Relation
                | SymbolClass::Punct
                | SymbolClass::Open
                | SymbolClass::Close => format!("<mo>{}</mo>", esc),
                SymbolClass::Ordinary => format!("<mi>{}</mi>", esc),
            }
        }
        Node::Function { name } => format!("<mi mathvariant=\"normal\">{}</mi>", escape_xml(name)),
        Node::Fraction { num, den, kind } => {
            if *kind == FractionKind::Binomial {
                format!(
                    "<mrow><mo>(</mo><mfrac linethickness=\"0\">{}{}</mfrac><mo>)</mo></mrow>",
                    list_to_mathml(num),
                    list_to_mathml(den)
                )
            } else {
                format!("<mfrac>{}{}</mfrac>", list_to_mathml(num), list_to_mathml(den))
            }
        }
        Node::Radical { radicand, index } => {
            if let Some(idx) = index {
                format!("<mroot>{}{}</mroot>", list_to_mathml(radicand), list_to_mathml(idx))
            } else {
                format!("<msqrt>{}</msqrt>", list_to_mathml(radicand))
            }
        }
        Node::Script { base, sup, sub } => {
            let b = list_to_mathml(base);
            match (sub, sup) {
                (Some(lo), Some(hi)) => {
                    format!("<msubsup>{}{}{}</msubsup>", b, list_to_mathml(lo), list_to_mathml(hi))
                }
                (Some(lo), None) => format!("<msub>{}{}</msub>", b, list_to_mathml(lo)),
                (None, Some(hi)) => format!("<msup>{}{}</msup>", b, list_to_mathml(hi)),
                (None, None) => b,
            }
        }
        Node::BigOp { kind, lower, upper } => {
            let op = format!("<mo>{}</mo>", escape_xml(kind.symbol()));
            let lo = lower.as_ref().filter(|l| !l.is_empty());
            let hi = upper.as_ref().filter(|u| !u.is_empty());
            match (lo, hi) {
                (Some(l), Some(u)) => {
                    format!("<munderover>{}{}{}</munderover>", op, list_to_mathml(l), list_to_mathml(u))
                }
                (Some(l), None) => format!("<munder>{}{}</munder>", op, list_to_mathml(l)),
                (None, Some(u)) => format!("<mover>{}{}</mover>", op, list_to_mathml(u)),
                (None, None) => op,
            }
        }
        Node::Delimiter { kind, body } => {
            format!(
                "<mrow><mo stretchy=\"true\">{}</mo>{}<mo stretchy=\"true\">{}</mo></mrow>",
                escape_xml(kind.left_char()),
                list_to_mathml(body),
                escape_xml(kind.right_char())
            )
        }
        Node::Matrix { kind, rows } => {
            let mut eq_num = 1usize;
            let mrows: String = rows
                .iter()
                .map(|row| {
                    let (custom_tag, no_tag) = extract_row_tag(row);
                    let cells: String = row
                        .iter()
                        .enumerate()
                        .map(|(c, cell)| {
                            let align_attr = if kind.is_aligned_columns() {
                                if c % 2 == 0 {
                                    " columnalign=\"right\""
                                } else {
                                    " columnalign=\"left\""
                                }
                            } else {
                                ""
                            };
                            let cleaned = strip_tag_nodes(cell);
                            format!("<mtd{}>{}</mtd>", align_attr, list_to_mathml(&cleaned))
                        })
                        .collect();
                    let label = if let Some(tag) = custom_tag {
                        Some(format!("({})", escape_xml(&tag)))
                    } else if kind.is_numbered() && !no_tag {
                        let s = format!("({})", eq_num);
                        eq_num += 1;
                        Some(s)
                    } else {
                        None
                    };
                    if let Some(lbl) = label {
                        format!("<mlabeledtr><mtd><mtext>{}</mtext></mtd>{}</mlabeledtr>", lbl, cells)
                    } else {
                        format!("<mtr>{}</mtr>", cells)
                    }
                })
                .collect();
            let table = format!("<mtable>{}</mtable>", mrows);
            let (ld, rd) = kind.delimiters();
            let l = ld
                .map(|d| format!("<mo stretchy=\"true\">{}</mo>", escape_xml(d.left_char())))
                .unwrap_or_default();
            let r = rd
                .map(|d| format!("<mo stretchy=\"true\">{}</mo>", escape_xml(d.right_char())))
                .unwrap_or_default();
            format!("<mrow>{}{}{}</mrow>", l, table, r)
        }
        Node::Accent { kind, body } => {
            let acc = match kind {
                crate::ast::AccentKind::Hat => "^",
                crate::ast::AccentKind::Bar | crate::ast::AccentKind::Overline => "¯",
                crate::ast::AccentKind::Vec => "→",
                crate::ast::AccentKind::Dot => "˙",
                crate::ast::AccentKind::Ddot => "¨",
                crate::ast::AccentKind::Tilde => "~",
                crate::ast::AccentKind::Underline => "_",
                crate::ast::AccentKind::Overbrace => "⏞",
                crate::ast::AccentKind::Underbrace => "⏟",
            };
            if matches!(
                kind,
                crate::ast::AccentKind::Underline | crate::ast::AccentKind::Underbrace
            ) {
                format!("<munder>{}<mo>{}</mo></munder>", list_to_mathml(body), acc)
            } else {
                format!("<mover>{}<mo>{}</mo></mover>", list_to_mathml(body), acc)
            }
        }
        Node::Styled { style, body } => match style {
            StyleKind::Unit => format!("<mspace width=\"0.167em\"/><mstyle mathvariant=\"normal\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Text => format!("<mtext>{}</mtext>", escape_xml(&to_unicode_plain(body))),
            StyleKind::Color(c) => format!("<mstyle mathcolor=\"{}\">{}</mstyle>", escape_xml(c), list_to_mathml(body)),
            StyleKind::ColorBox(bg) => format!("<mstyle mathbackground=\"{}\">{}</mstyle>", escape_xml(bg), list_to_mathml(body)),
            StyleKind::Bold => format!("<mstyle mathvariant=\"bold\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Blackboard => format!("<mstyle mathvariant=\"double-struck\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Calligraphic => format!("<mstyle mathvariant=\"script\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Fraktur => format!("<mstyle mathvariant=\"fraktur\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::SansSerif => format!("<mstyle mathvariant=\"sans-serif\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Monospace => format!("<mstyle mathvariant=\"monospace\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Roman => format!("<mstyle mathvariant=\"normal\">{}</mstyle>", list_to_mathml(body)),
            StyleKind::Boxed => format!("<menclose notation=\"box\">{}</menclose>", list_to_mathml(body)),
            StyleKind::Cancel => format!("<menclose notation=\"updiagonalstrike\">{}</menclose>", list_to_mathml(body)),
            StyleKind::Phantom => format!("<mphantom>{}</mphantom>", list_to_mathml(body)),
            StyleKind::Space(mu) => format!("<mspace width=\"{:.3}em\"/>", *mu as f32 / 18.0),
            StyleKind::CustomDelim(l, r) => {
                let lo = if *l == '.' { String::new() } else { format!("<mo stretchy=\"true\">{}</mo>", escape_xml(&l.to_string())) };
                let ro = if *r == '.' { String::new() } else { format!("<mo stretchy=\"true\">{}</mo>", escape_xml(&r.to_string())) };
                format!("<mrow>{}{}{}</mrow>", lo, list_to_mathml(body), ro)
            }
            StyleKind::SizedDelim(_, ch) | StyleKind::MiddleDelim(ch) => {
                format!("<mo stretchy=\"true\">{}</mo>", escape_xml(&ch.to_string()))
            }
            StyleKind::Overset(top) => format!("<mover>{}{}</mover>", list_to_mathml(body), list_to_mathml(top)),
            StyleKind::Underset(bot) => format!("<munder>{}{}</munder>", list_to_mathml(body), list_to_mathml(bot)),
            StyleKind::EquationTag => format!("<mtext>({})</mtext>", escape_xml(&to_unicode_plain(body))),
            StyleKind::NoTag => String::new(),
        },
        Node::Placeholder => "<mi>□</mi>".to_string(),
    }
}

// ============================================================================
// 4. AsciiMath Exporter
// ============================================================================

pub fn to_asciimath(list: &MathList) -> String {
    list.nodes.iter().map(node_to_ascii).collect::<Vec<_>>().join("")
}

fn node_to_ascii(node: &Node) -> String {
    match node {
        Node::Symbol { display, latex, class } => {
            let s = match latex.as_str() {
                "-" => "-".to_string(),
                "\\cdot" | "\\times" => "*".to_string(),
                "\\leq" | "\\le" => "<=".to_string(),
                "\\geq" | "\\ge" => ">=".to_string(),
                "\\neq" | "\\ne" => "!=".to_string(),
                "\\infty" => "oo".to_string(),
                "\\pi" => "pi".to_string(),
                "\\pm" => "+-".to_string(),
                _ => display.clone(),
            };
            if matches!(class, SymbolClass::Binary | SymbolClass::Relation) {
                format!(" {} ", s)
            } else {
                s
            }
        }
        Node::Function { name } => format!("{} ", name),
        Node::Fraction { num, den, kind: FractionKind::Binomial } => {
            format!("binom({})({})", to_asciimath(num), to_asciimath(den))
        }
        Node::Fraction { num, den, .. } => format!("({})/({})", to_asciimath(num), to_asciimath(den)),
        Node::Radical { radicand, index } => {
            if let Some(idx) = index {
                format!("root({})({})", to_asciimath(idx), to_asciimath(radicand))
            } else {
                format!("sqrt({})", to_asciimath(radicand))
            }
        }
        Node::Script { base, sup, sub } => {
            let mut s = script_base(base, to_asciimath(base));
            if let Some(lo) = sub {
                s.push_str(&format!("_({})", to_asciimath(lo)));
            }
            if let Some(hi) = sup {
                s.push_str(&format!("^({})", to_asciimath(hi)));
            }
            s
        }
        Node::BigOp { kind, lower, upper } => {
            let mut s = kind.typst().to_string();
            if let Some(lo) = lower
                && !lo.is_empty() {
                    s.push_str(&format!("_({})", to_asciimath(lo)));
                }
            if let Some(hi) = upper
                && !hi.is_empty() {
                    s.push_str(&format!("^({})", to_asciimath(hi)));
                }
            s.push(' ');
            s
        }
        Node::Delimiter { kind, body } => {
            format!("{}{}{}", kind.left_char(), to_asciimath(body), kind.right_char())
        }
        Node::Matrix { rows, .. } => {
            let r: Vec<String> = rows
                .iter()
                .map(|row| {
                    format!(
                        "[{}]",
                        row.iter().map(to_asciimath).collect::<Vec<_>>().join(", ")
                    )
                })
                .collect();
            format!("[{}]", r.join(", "))
        }
        Node::Accent { kind, body } => format!("{}({})", kind.typst(), to_asciimath(body)),
        Node::Styled { style: StyleKind::Unit, body } => format!("\\ \"{}\"", crate::units::unit_text(body)),
        Node::Styled { body, .. } => to_asciimath(body),
        Node::Placeholder => "□".to_string(),
    }
}

// ============================================================================
// 5. Unicode Plain Text Preview
// ============================================================================

pub fn to_unicode_plain(list: &MathList) -> String {
    list.nodes
        .iter()
        .map(|n| match n {
            Node::Symbol { display, .. } => display.clone(),
            Node::Function { name } => name.clone(),
            Node::Fraction { num, den, kind: FractionKind::Binomial } => {
                format!("binom({}, {})", to_unicode_plain(num), to_unicode_plain(den))
            }
            Node::Fraction { num, den, .. } => {
                format!("({})/({})", to_unicode_plain(num), to_unicode_plain(den))
            }
            Node::Radical { radicand, index } => {
                if let Some(idx) = index {
                    format!("{}√({})", to_unicode_plain(idx), to_unicode_plain(radicand))
                } else {
                    format!("√({})", to_unicode_plain(radicand))
                }
            }
            Node::Script { base, sup, sub } => {
                let mut s = script_base(base, to_unicode_plain(base));
                if let Some(lo) = sub {
                    s.push_str(&format!("_{}", to_unicode_plain(lo)));
                }
                if let Some(hi) = sup {
                    // `2^(x+1)`, not `2^x+1`.
                    let text = to_unicode_plain(hi);
                    let plain = text.strip_prefix(['-', '−']).unwrap_or(&text);
                    let whole = plain.chars().all(|c| c.is_alphanumeric() || c == '.')
                        || matches!(hi.nodes.as_slice(), [Node::Delimiter { .. } | Node::Symbol { .. }]);
                    s.push_str(&if whole { format!("^{text}") } else { format!("^({text})") });
                }
                s
            }
            Node::BigOp { kind, lower, upper } => {
                let mut s = kind.symbol().to_string();
                if let Some(lo) = lower
                    && !lo.is_empty() {
                        s.push_str(&format!("_{{{}}}", to_unicode_plain(lo)));
                    }
                if let Some(hi) = upper
                    && !hi.is_empty() {
                        s.push_str(&format!("^{{{}}}", to_unicode_plain(hi)));
                    }
                s
            }
            Node::Delimiter { kind, body } => {
                format!(
                    "{}{}{}",
                    kind.left_char(),
                    to_unicode_plain(body),
                    kind.right_char()
                )
            }
            Node::Matrix { rows, .. } => {
                let r: Vec<String> = rows
                    .iter()
                    .map(|row| {
                        row.iter()
                            .map(to_unicode_plain)
                            .collect::<Vec<_>>()
                            .join(", ")
                    })
                    .collect();
                format!("[{}]", r.join("; "))
            }
            Node::Styled { style: StyleKind::Unit, body } => format!(" [{}]", crate::units::unit_text(body)),
            Node::Accent { body, .. } | Node::Styled { body, .. } => to_unicode_plain(body),
            Node::Placeholder => "□".to_string(),
        })
        .collect()
}

/// Extract custom `\tag{...}` or `\notag` / `\nonumber` markers from a multi-line equation row.
pub fn extract_row_tag(row: &[MathList]) -> (Option<String>, bool) {
    let mut custom_tag = None;
    let mut no_tag = false;
    for cell in row {
        for n in &cell.nodes {
            if let Node::Styled { style, body } = n {
                match style {
                    StyleKind::EquationTag => {
                        custom_tag = Some(to_unicode_plain(body));
                    }
                    StyleKind::NoTag => {
                        no_tag = true;
                    }
                    _ => {}
                }
            }
        }
    }
    (custom_tag, no_tag)
}

/// Return a shallow clone of a `MathList` with `\tag{...}` / `\notag` metadata nodes removed.
pub fn strip_tag_nodes(list: &MathList) -> MathList {
    let nodes = list
        .nodes
        .iter()
        .filter(|n| {
            !matches!(
                n,
                Node::Styled {
                    style: StyleKind::EquationTag | StyleKind::NoTag,
                    ..
                }
            )
        })
        .cloned()
        .collect();
    MathList::from_nodes(nodes)
}

// ============================================================================
// 6. Native Microsoft Word OMML (Office Math Markup Language) Exporter
// ============================================================================

/// Export a `MathList` to native Microsoft Word OMML XML (`m:oMathPara` / `m:oMath`).
/// Compatible with `.docx` OpenXML packages and Office Math clipboard/XML import.
pub fn to_omml(list: &MathList) -> String {
    format!(
        "<m:oMathPara xmlns:m=\"http://schemas.openxmlformats.org/officeDocument/2006/math\" \
         xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">\
         <m:oMath>{}</m:oMath></m:oMathPara>",
        list_to_omml(list)
    )
}

/// Export rich HTML wrapping standard MathML (ideal for clipboard `CF_HTML` / rich paste
/// into Word, LibreOffice, Notion, and browsers).
pub fn to_clipboard_html_mathml(list: &MathList) -> String {
    let mathml = to_mathml(list);
    format!(
        "<!DOCTYPE html><html><head><meta charset=\"utf-8\"></head><body>\
         <!--StartFragment-->{}<!--EndFragment--></body></html>",
        mathml
    )
}

fn omml_run(text: &str, style: Option<&str>, color: Option<&str>) -> String {
    let mut m_rpr = String::new();
    if let Some(sty) = style {
        m_rpr.push_str(&format!("<m:rPr><m:sty m:val=\"{}\"/></m:rPr>", sty));
    }
    let mut w_rpr = String::new();
    if let Some(c) = color {
        let hex = named_color_to_hex(c);
        w_rpr.push_str(&format!("<w:rPr><w:color w:val=\"{}\"/></w:rPr>", hex));
    }
    format!(
        "<m:r>{}{}<m:t xml:space=\"preserve\">{}</m:t></m:r>",
        m_rpr,
        w_rpr,
        escape_xml(text)
    )
}

fn named_color_to_hex(c: &str) -> String {
    let t = c.trim();
    if let Some(stripped) = t.strip_prefix('#')
        && stripped.len() == 6 {
            return stripped.to_uppercase();
        }
    match t.to_lowercase().as_str() {
        "red" => "EF4444".into(),
        "blue" => "2563EB".into(),
        "green" => "16A34A".into(),
        "orange" => "EA580C".into(),
        "purple" | "violet" => "9333EA".into(),
        "teal" | "cyan" => "0D9488".into(),
        "gold" | "yellow" => "CA8A04".into(),
        "gray" | "grey" => "64748B".into(),
        _ => "111827".into(),
    }
}

fn list_to_omml(list: &MathList) -> String {
    list.nodes.iter().map(node_to_omml).collect()
}

fn node_to_omml(node: &Node) -> String {
    match node {
        Node::Symbol { display, class, latex } => {
            // Match rustmath-layout's variable face, including Greek variants.
            let sty = match class {
                SymbolClass::Ordinary if !latex.starts_with(r"\mathrm{") && display.chars().all(|c|
                    c.is_ascii_alphabetic() || matches!(c, 'α'..='ω' | 'ϵ' | 'ϑ' | 'ϰ' | 'ϕ' | 'ϱ' | 'ϖ')
                ) => None,
                _ => Some("p"),
            };
            omml_run(display, sty, None)
        }
        Node::Function { name } => omml_run(name, Some("p"), None),
        Node::Fraction { num, den, kind } => {
            if *kind == FractionKind::Binomial {
                format!(
                    "<m:d><m:dPr><m:begChr m:val=\"(\"/><m:endChr m:val=\")\"/></m:dPr>\
                     <m:e><m:f><m:fPr><m:type m:val=\"noBar\"/></m:fPr>\
                     <m:num>{}</m:num><m:den>{}</m:den></m:f></m:e></m:d>",
                    list_to_omml(num),
                    list_to_omml(den)
                )
            } else {
                let ftype = match kind {
                    FractionKind::Text => "lin",
                    _ => "bar",
                };
                format!(
                    "<m:f><m:fPr><m:type m:val=\"{}\"/></m:fPr><m:num>{}</m:num><m:den>{}</m:den></m:f>",
                    ftype,
                    list_to_omml(num),
                    list_to_omml(den)
                )
            }
        }
        Node::Radical { radicand, index } => {
            if let Some(idx) = index {
                format!(
                    "<m:rad><m:radPr><m:degHide m:val=\"0\"/></m:radPr>\
                     <m:deg>{}</m:deg><m:e>{}</m:e></m:rad>",
                    list_to_omml(idx),
                    list_to_omml(radicand)
                )
            } else {
                format!(
                    "<m:rad><m:radPr><m:degHide m:val=\"1\"/></m:radPr>\
                     <m:deg/><m:e>{}</m:e></m:rad>",
                    list_to_omml(radicand)
                )
            }
        }
        Node::Script { base, sup, sub } => {
            let b = list_to_omml(base);
            match (sub, sup) {
                (Some(lo), Some(hi)) => format!(
                    "<m:sSubSup><m:e>{}</m:e><m:sub>{}</m:sub><m:sup>{}</m:sup></m:sSubSup>",
                    b,
                    list_to_omml(lo),
                    list_to_omml(hi)
                ),
                (Some(lo), None) => format!(
                    "<m:sSub><m:e>{}</m:e><m:sub>{}</m:sub></m:sSub>",
                    b,
                    list_to_omml(lo)
                ),
                (None, Some(hi)) => format!(
                    "<m:sSup><m:e>{}</m:e><m:sup>{}</m:sup></m:sSup>",
                    b,
                    list_to_omml(hi)
                ),
                (None, None) => b,
            }
        }
        Node::BigOp { kind, lower, upper } => {
            if kind.is_text_op() {
                let op = omml_run(kind.symbol(), Some("p"), None);
                if let Some(lo) = lower.as_ref().filter(|l| !l.is_empty()) {
                    return format!(
                        "<m:limLow><m:e>{}</m:e><m:lim>{}</m:lim></m:limLow>",
                        op,
                        list_to_omml(lo)
                    );
                }
                return op;
            }
            let lim_loc = if kind.is_integral() { "subSup" } else { "undOvr" };
            let sub_hide = if lower.as_ref().is_some_and(|l| !l.is_empty()) {
                "0"
            } else {
                "1"
            };
            let sup_hide = if upper.as_ref().is_some_and(|u| !u.is_empty()) {
                "0"
            } else {
                "1"
            };
            let sub_xml = lower.as_ref().map(list_to_omml).unwrap_or_default();
            let sup_xml = upper.as_ref().map(list_to_omml).unwrap_or_default();
            format!(
                "<m:nary><m:naryPr><m:chr m:val=\"{}\"/><m:limLoc m:val=\"{}\"/>\
                 <m:subHide m:val=\"{}\"/><m:supHide m:val=\"{}\"/></m:naryPr>\
                 <m:sub>{}</m:sub><m:sup>{}</m:sup><m:e/></m:nary>",
                escape_xml(kind.symbol()),
                lim_loc,
                sub_hide,
                sup_hide,
                sub_xml,
                sup_xml
            )
        }
        Node::Delimiter { kind, body } => {
            format!(
                "<m:d><m:dPr><m:begChr m:val=\"{}\"/><m:endChr m:val=\"{}\"/></m:dPr>\
                 <m:e>{}</m:e></m:d>",
                escape_xml(kind.left_char()),
                escape_xml(kind.right_char()),
                list_to_omml(body)
            )
        }
        Node::Matrix { kind, rows } => {
            if kind.is_multiline_env() {
                let mut eq_num = 1usize;
                let eq_rows: String = rows
                    .iter()
                    .map(|row| {
                        let (custom_tag, no_tag) = extract_row_tag(row);
                        let mut line = String::new();
                        for (c, cell) in row.iter().enumerate() {
                            if c > 0 && kind.is_aligned_columns() {
                                // Alignment point marker in OMML eqArr
                                line.push_str("<m:r><m:t>&amp;</m:t></m:r>");
                            }
                            let cleaned = strip_tag_nodes(cell);
                            line.push_str(&list_to_omml(&cleaned));
                        }
                        if let Some(tag) = custom_tag {
                            line.push_str(&omml_run(&format!("  ({})", tag), Some("p"), None));
                        } else if kind.is_numbered() && !no_tag {
                            line.push_str(&omml_run(&format!("  ({})", eq_num), Some("p"), None));
                            eq_num += 1;
                        }
                        format!("<m:e>{}</m:e>", line)
                    })
                    .collect();
                return format!("<m:eqArr>{}</m:eqArr>", eq_rows);
            }

            let mrows: String = rows
                .iter()
                .map(|row| {
                    let cells: String = row
                        .iter()
                        .map(|c| format!("<m:e>{}</m:e>", list_to_omml(c)))
                        .collect();
                    format!("<m:mr>{}</m:mr>", cells)
                })
                .collect();
            let matrix_xml = format!("<m:m>{}</m:m>", mrows);
            let (ld, rd) = kind.delimiters();
            if ld.is_some() || rd.is_some() {
                let beg = ld.map(|d| d.left_char()).unwrap_or("");
                let end = rd.map(|d| d.right_char()).unwrap_or("");
                format!(
                    "<m:d><m:dPr><m:begChr m:val=\"{}\"/><m:endChr m:val=\"{}\"/></m:dPr>\
                     <m:e>{}</m:e></m:d>",
                    escape_xml(beg),
                    escape_xml(end),
                    matrix_xml
                )
            } else {
                matrix_xml
            }
        }
        Node::Accent { kind, body } => {
            use crate::ast::AccentKind;
            match kind {
                AccentKind::Overline => format!(
                    "<m:bar><m:barPr><m:pos m:val=\"top\"/></m:barPr><m:e>{}</m:e></m:bar>",
                    list_to_omml(body)
                ),
                AccentKind::Underline => format!(
                    "<m:bar><m:barPr><m:pos m:val=\"bot\"/></m:barPr><m:e>{}</m:e></m:bar>",
                    list_to_omml(body)
                ),
                AccentKind::Overbrace => format!(
                    "<m:groupChr><m:groupChrPr><m:chr m:val=\"⏞\"/><m:pos m:val=\"top\"/></m:groupChrPr><m:e>{}</m:e></m:groupChr>",
                    list_to_omml(body)
                ),
                AccentKind::Underbrace => format!(
                    "<m:groupChr><m:groupChrPr><m:chr m:val=\"⏟\"/><m:pos m:val=\"bot\"/></m:groupChrPr><m:e>{}</m:e></m:groupChr>",
                    list_to_omml(body)
                ),
                _ => {
                    let ch = match kind {
                        AccentKind::Hat => "\u{0302}",
                        AccentKind::Bar => "\u{0304}",
                        AccentKind::Vec => "\u{20D7}",
                        AccentKind::Dot => "\u{0307}",
                        AccentKind::Ddot => "\u{0308}",
                        AccentKind::Tilde => "\u{0303}",
                        _ => "\u{0302}",
                    };
                    format!(
                        "<m:acc><m:accPr><m:chr m:val=\"{}\"/></m:accPr><m:e>{}</m:e></m:acc>",
                        ch,
                        list_to_omml(body)
                    )
                }
            }
        }
        Node::Styled { style, body } => match style {
            StyleKind::Unit => omml_run(&format!("\u{2009}{}", crate::units::unit_text(body)), Some("p"), None),
            StyleKind::Text => omml_run(&to_unicode_plain(body), Some("p"), None),
            StyleKind::Bold => omml_run(&to_unicode_plain(body), Some("b"), None),
            StyleKind::Roman => omml_run(&to_unicode_plain(body), Some("p"), None),
            StyleKind::Color(c) => omml_run(&to_unicode_plain(body), None, Some(c)),
            StyleKind::ColorBox(_) => list_to_omml(body),
            StyleKind::Blackboard
            | StyleKind::Calligraphic
            | StyleKind::Fraktur
            | StyleKind::SansSerif
            | StyleKind::Monospace => omml_run(&to_unicode_plain(body), Some("p"), None),
            StyleKind::Boxed => format!("<m:box><m:e>{}</m:e></m:box>", list_to_omml(body)),
            StyleKind::Cancel => format!(
                "<m:borderBox><m:borderBoxPr><m:strikeBLTR m:val=\"1\"/></m:borderBoxPr><m:e>{}</m:e></m:borderBox>",
                list_to_omml(body)
            ),
            StyleKind::Phantom => format!(
                "<m:phant><m:phantPr><m:show m:val=\"0\"/></m:phantPr><m:e>{}</m:e></m:phant>",
                list_to_omml(body)
            ),
            StyleKind::Space(_) => omml_run(" ", Some("p"), None),
            StyleKind::CustomDelim(l, r) => {
                let beg = if *l == '.' { "" } else { &l.to_string() };
                let end = if *r == '.' { "" } else { &r.to_string() };
                format!(
                    "<m:d><m:dPr><m:begChr m:val=\"{}\"/><m:endChr m:val=\"{}\"/></m:dPr><m:e>{}</m:e></m:d>",
                    escape_xml(beg),
                    escape_xml(end),
                    list_to_omml(body)
                )
            }
            StyleKind::SizedDelim(_, ch) | StyleKind::MiddleDelim(ch) => {
                omml_run(&ch.to_string(), Some("p"), None)
            }
            StyleKind::Overset(top) => format!(
                "<m:limUpp><m:e>{}</m:e><m:lim>{}</m:lim></m:limUpp>",
                list_to_omml(body),
                list_to_omml(top)
            ),
            StyleKind::Underset(bot) => format!(
                "<m:limLow><m:e>{}</m:e><m:lim>{}</m:lim></m:limLow>",
                list_to_omml(body),
                list_to_omml(bot)
            ),
            StyleKind::EquationTag => {
                omml_run(&format!("({})", to_unicode_plain(body)), Some("p"), None)
            }
            StyleKind::NoTag => String::new(),
        },
        Node::Placeholder => omml_run("□", Some("p"), None),
    }
}

/// A script written after a number applies to the whole number, so it needs no braces.
fn is_number(list: &MathList) -> bool {
    list.nodes.iter().all(|n| matches!(n, Node::Symbol { class: SymbolClass::Number, .. }))
}
