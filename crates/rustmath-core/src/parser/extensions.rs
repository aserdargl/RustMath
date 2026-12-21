use super::*;

/// Parse mhchem-style chemical formulas and reactions (`\ce{H2O + CO2 -> H2CO3}`, `\ce{Fe^{2+}}`).
pub(super) fn parse_chemistry_ce(raw: &str) -> MathList {
    let mut nodes: Vec<Node> = Vec::new();
    let chars: Vec<char> = raw.chars().collect();
    let mut i = 0;

    while i < chars.len() {
        let ch = chars[i];
        if ch.is_whitespace() {
            i += 1;
            continue;
        }
        // Reaction arrows: `<=>`, `->`, `<-`
        if i + 2 < chars.len() && chars[i] == '<' && chars[i + 1] == '=' && chars[i + 2] == '>' {
            nodes.push(Node::symbol("⇌", "\\rightleftharpoons", SymbolClass::Relation));
            i += 3;
            continue;
        }
        if i + 1 < chars.len() && chars[i] == '-' && chars[i + 1] == '>' {
            nodes.push(Node::symbol("→", "\\rightarrow", SymbolClass::Relation));
            i += 2;
            continue;
        }
        if i + 1 < chars.len() && chars[i] == '<' && chars[i + 1] == '-' {
            nodes.push(Node::symbol("←", "\\leftarrow", SymbolClass::Relation));
            i += 2;
            continue;
        }
        // Explicit superscript charge `^{2+}` or `^+`
        if ch == '^' {
            i += 1;
            let sup_list = if i < chars.len() && chars[i] == '{' {
                i += 1;
                let start = i;
                let mut depth = 1;
                while i < chars.len() && depth > 0 {
                    if chars[i] == '{' {
                        depth += 1;
                    } else if chars[i] == '}' {
                        depth -= 1;
                    }
                    if depth > 0 {
                        i += 1;
                    }
                }
                let s: String = chars[start..i].iter().collect();
                if i < chars.len() && chars[i] == '}' {
                    i += 1;
                }
                parse_latex(&s)
            } else if i < chars.len() {
                let c = chars[i];
                i += 1;
                MathList::single(Node::char_symbol(c))
            } else {
                MathList::new()
            };
            if let Some(prev) = nodes.pop() {
                match prev {
                    Node::Script { base, sub, .. } => nodes.push(Node::Script {
                        base,
                        sup: Some(sup_list),
                        sub,
                    }),
                    other => nodes.push(Node::Script {
                        base: MathList::single(other),
                        sup: Some(sup_list),
                        sub: None,
                    }),
                }
            } else {
                nodes.push(Node::Script {
                    base: MathList::new(),
                    sup: Some(sup_list),
                    sub: None,
                });
            }
            continue;
        }
        // Trailing stoichiometric digits after an element letter or `)` become subscripts (`H2O` -> `H_2 O`)
        if ch.is_ascii_digit() {
            let start = i;
            while i < chars.len() && chars[i].is_ascii_digit() {
                i += 1;
            }
            let num_str: String = chars[start..i].iter().collect();
            let attach_as_sub = matches!(
                nodes.last(),
                Some(Node::Symbol { class: SymbolClass::Ordinary | SymbolClass::Close, .. })
            );
            if attach_as_sub {
                let prev = nodes.pop().unwrap();
                let sub_nodes: Vec<Node> = num_str.chars().map(Node::char_symbol).collect();
                nodes.push(Node::Script {
                    base: MathList::single(prev),
                    sup: None,
                    sub: Some(MathList::from_nodes(sub_nodes)),
                });
            } else {
                for d in num_str.chars() {
                    nodes.push(Node::char_symbol(d));
                }
            }
            continue;
        }
        // Chemical element letters stay upright Roman (inherited from outer `StyleKind::Roman`)
        if ch.is_ascii_alphabetic() {
            nodes.push(Node::symbol(ch.to_string(), ch.to_string(), SymbolClass::Ordinary));
            i += 1;
            continue;
        }
        nodes.push(Node::char_symbol(ch));
        i += 1;
    }

    MathList::from_nodes(nodes)
}

/// Parse siunitx-style unit macros (`\m/\s^2`, `\kilo\gram\cdot\m/\s^2`, `\ohm`, `\celsius`).
pub(super) fn parse_si_unit(raw: &str) -> MathList {
    let normalized = raw
        .replace("\\kilo", "k")
        .replace("\\milli", "m")
        .replace("\\micro", "μ")
        .replace("\\nano", "n")
        .replace("\\mega", "M")
        .replace("\\giga", "G")
        .replace("\\centi", "c")
        .replace("\\meter", "m")
        .replace("\\metre", "m")
        .replace("\\second", "s")
        .replace("\\gram", "g")
        .replace("\\kelvin", "K")
        .replace("\\ampere", "A")
        .replace("\\volt", "V")
        .replace("\\watt", "W")
        .replace("\\joule", "J")
        .replace("\\newton", "N")
        .replace("\\pascal", "Pa")
        .replace("\\hertz", "Hz")
        .replace("\\ohm", "Ω")
        .replace("\\celsius", "°C")
        .replace("\\degree", "°")
        .replace("\\per", "/")
        .replace("\\m", "m")
        .replace("\\s", "s")
        .replace("\\kg", "kg");
    parse_latex(&normalized)
}

/// Expand user-defined LaTeX macros (`\newcommand`, `\renewcommand`, `\def`, `\DeclareMathOperator`)
/// before parsing into the AST. Bounded to 8 expansion passes and `MAX_EXPANDED_LEN` bytes;
/// macros that would grow past that stay unexpanded.
pub fn expand_latex_macros(input: &str) -> String {
    const MAX_EXPANDED_LEN: usize = 1 << 20;
    let mut macros: Vec<(String, usize, String)> = Vec::new();
    let mut body = String::with_capacity(input.len());
    let chars: Vec<char> = input.chars().collect();
    let mut i = 0usize;

    let read_braced = |chars: &[char], idx: &mut usize| -> String {
        while *idx < chars.len() && chars[*idx].is_whitespace() {
            *idx += 1;
        }
        if *idx < chars.len() && chars[*idx] == '{' {
            *idx += 1;
            let start = *idx;
            let mut depth = 1usize;
            while *idx < chars.len() && depth > 0 {
                if chars[*idx] == '{' {
                    depth += 1;
                } else if chars[*idx] == '}' {
                    depth -= 1;
                }
                if depth > 0 {
                    *idx += 1;
                }
            }
            let s: String = chars[start..*idx].iter().collect();
            if *idx < chars.len() && chars[*idx] == '}' {
                *idx += 1;
            }
            s
        } else if *idx < chars.len() && chars[*idx] == '\\' {
            let start = *idx;
            *idx += 1;
            while *idx < chars.len() && chars[*idx].is_ascii_alphabetic() {
                *idx += 1;
            }
            chars[start..*idx].iter().collect()
        } else if *idx < chars.len() {
            let c = chars[*idx];
            *idx += 1;
            c.to_string()
        } else {
            String::new()
        }
    };

    while i < chars.len() {
        let starts_with = |s: &str| s.chars().enumerate().all(|(k, c)| chars.get(i + k) == Some(&c));
        if starts_with("\\newcommand") || starts_with("\\renewcommand") {
            let prefix_len = if starts_with("\\renewcommand") { 13 } else { 11 };
            i += prefix_len;
            if i < chars.len() && chars[i] == '*' {
                i += 1;
            }
            let name = read_braced(&chars, &mut i).trim().to_string();
            while i < chars.len() && chars[i].is_whitespace() {
                i += 1;
            }
            let mut argc = 0usize;
            if i < chars.len() && chars[i] == '[' {
                i += 1;
                let start = i;
                while i < chars.len() && chars[i] != ']' {
                    i += 1;
                }
                let n_str: String = chars[start..i].iter().collect();
                argc = n_str.trim().parse::<usize>().unwrap_or(0).min(9);
                if i < chars.len() && chars[i] == ']' {
                    i += 1;
                }
            }
            let replacement = read_braced(&chars, &mut i);
            if name.starts_with('\\') && name.len() > 1 {
                macros.push((name, argc, replacement));
            }
            continue;
        }
        if starts_with("\\def")
            && !chars.get(i + 4).is_some_and(|c| c.is_ascii_alphabetic())
        {
            i += 4;
            let name = read_braced(&chars, &mut i).trim().to_string();
            let replacement = read_braced(&chars, &mut i);
            if name.starts_with('\\') && name.len() > 1 {
                macros.push((name, 0, replacement));
            }
            continue;
        }
        if starts_with("\\DeclareMathOperator") {
            i += 20;
            if i < chars.len() && chars[i] == '*' {
                i += 1;
            }
            let name = read_braced(&chars, &mut i).trim().to_string();
            let op_text = read_braced(&chars, &mut i);
            if name.starts_with('\\') && name.len() > 1 {
                macros.push((name, 0, format!("\\operatorname{{{}}}", op_text)));
            }
            continue;
        }
        body.push(chars[i]);
        i += 1;
    }

    if macros.is_empty() {
        return body;
    }

    // Sort longest macro names first so `\RR` matches before `\R`
    macros.sort_by_key(|m| std::cmp::Reverse(m.0.len()));

    let mut current = body;
    for _pass in 0..8 {
        let mut changed = false;
        let cvec: Vec<char> = current.chars().collect();
        let mut out = String::with_capacity(current.len());
        let mut idx = 0usize;

        while idx < cvec.len() {
            if cvec[idx] == '\\' {
                let start = idx;
                let mut end = idx + 1;
                while end < cvec.len() && cvec[end].is_ascii_alphabetic() {
                    end += 1;
                }
                let cmd: String = cvec[start..end].iter().collect();
                if let Some((_, argc, template)) = macros.iter().find(|(n, _, _)| n == &cmd) {
                    idx = end;
                    let mut expanded = template.clone();
                    for a in 1..=*argc {
                        let arg_val = read_braced(&cvec, &mut idx);
                        let slot = format!("#{}", a);
                        let growth = expanded.matches(&slot).count().saturating_mul(arg_val.len());
                        if expanded.len().saturating_add(growth) > MAX_EXPANDED_LEN {
                            return current;
                        }
                        expanded = expanded.replace(&slot, &arg_val);
                    }
                    if out.len() + expanded.len() > MAX_EXPANDED_LEN.max(current.len()) {
                        return current;
                    }
                    out.push_str(&expanded);
                    changed = true;
                    continue;
                }
            }
            out.push(cvec[idx]);
            idx += 1;
        }
        current = out;
        if !changed {
            break;
        }
    }
    current
}
