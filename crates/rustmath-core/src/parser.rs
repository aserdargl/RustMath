use crate::ast::{
    BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, StyleKind, SymbolClass,
};
use crate::symbols::{
    is_known_function, lookup_accent, lookup_big_op, lookup_style, lookup_symbol_node,
};

/// Fault-tolerant recursive-descent LaTeX parser into the editable `MathList` AST.
/// Automatically expands `\newcommand`, `\renewcommand`, `\def`, and `\DeclareMathOperator` macros.
pub fn parse_latex(input: &str) -> MathList {
    let expanded = if input.contains("\\newcommand")
        || input.contains("\\renewcommand")
        || input.contains("\\def")
        || input.contains("\\DeclareMathOperator")
    {
        expand_latex_macros(input)
    } else {
        input.to_string()
    };
    let mut parser = LatexParser::new(&expanded);
    parser.parse_list(StopCondition::Eof)
}

/// Automatically detects whether `input` is LaTeX or Datenburg FormulaEngine / ASCII math
/// and parses it into a rich 2D visual `MathList` AST.
pub fn parse_auto(input: &str) -> MathList {
    let trimmed = input.trim();
    if trimmed.is_empty() {
        return MathList::new();
    }
    // A plain-text limit can mix an arrow subscript with ASCII functions.
    if let Some(rest) = trimmed.strip_prefix("lim_{")
        && let Some((target, body)) = rest.split_once('}')
        && !target.contains('{') && !body.contains('\\')
    {
        let mut list = parse_latex(&format!(r"\lim_{{{}}}", target.replace("->", "→")));
        list.nodes.push(Node::Delimiter {
            kind: DelimiterKind::Paren,
            body: parse_datenburg_formula(body),
        });
        return list;
    }
    if trimmed.contains(['∫', '∬', '∭', '∮', '∑', '∏']) || trimmed.starts_with("lim_{") {
        let mut latex = trimmed.replace('∫', r"\int ").replace('∬', r"\iint ")
            .replace('∭', r"\iiint ").replace('∮', r"\oint ")
            .replace('∑', r"\sum ").replace('∏', r"\prod ");
        if latex.starts_with("lim_{") {
            latex.insert(0, '\\');
        }
        return parse_latex(&latex);
    }
    if trimmed.contains('\\') || trimmed.contains("^{") || trimmed.contains("_{") {
        parse_latex(trimmed)
    } else {
        parse_datenburg_formula(trimmed)
    }
}

/// Parses Datenburg FormulaEngine / ASCII math expressions (`x**2`, `sqrt(a/b)`,
/// `array([[1, 2], [3, 4]])`, `det(array(...))`, `piecewise(x >= 0, x**2, -x)`,
/// `integral(x**2, x, 0, 3)`, `sum(1/n**2, n, 1, 10)`) into full 2D structural `MathList` AST.
pub fn parse_datenburg_formula(input: &str) -> MathList {
    parse_datenburg_formula_depth(input, 0)
}

fn parse_datenburg_formula_depth(input: &str, depth: usize) -> MathList {
    if depth >= MAX_PARSE_DEPTH {
        return MathList::new();
    }
    parse_plain_products(input, depth, false)
}

/// Textbook algebra input. Split juxtaposed coefficient letters before attaching
/// powers, without reinterpreting identifiers in worksheets or stored expressions.
pub fn parse_algebra(input: &str) -> MathList {
    if input.contains('\\') || input.contains("^{") || input.contains("_{") {
        parse_auto(input)
    } else {
        parse_plain_products(input.trim(), 0, true)
    }
}

fn parse_plain_products(input: &str, depth: usize, textbook: bool) -> MathList {
    let mut parser = FormulaParser::new_with_depth(input, depth);
    parser.textbook_products = textbook;
    let mut out = parser.parse_equation();
    // Never silently drop unconsumed trailing characters
    parser.skip_ws();
    while let Some(c) = parser.bump() {
        if !c.is_whitespace() {
            out.nodes.push(Node::char_symbol(c));
        }
    }
    out
}

/// Strict fallible parser for Datenburg / ASCII math formulas.
/// Rejects invalid/unsupported operators (such as `//`, `%`, consecutive binary operators,
/// unmatched brackets/parentheses, or trailing garbage) instead of silently mutating meaning.
pub fn try_parse_datenburg_formula(input: &str) -> Result<MathList, String> {
    let trimmed = input.trim();
    if trimmed.is_empty() {
        return Err("Boş formül".into());
    }
    let mut parser = FormulaParser::new(trimmed);
    let out = parser.parse_equation();
    parser.skip_ws();
    if let Some(ch) = parser.peek() {
        return Err(format!(
            "Beklenmeyen karakter veya tamamlanmamış ifade: '{}'",
            ch
        ));
    }
    if let Some(err) = parser.errors.into_iter().next() {
        return Err(err);
    }
    if out.is_empty() {
        return Err("Boş formül".into());
    }
    Ok(out)
}

/// Validate a formula string (either LaTeX or Datenburg syntax) strictly before accepting it.
pub fn validate_formula(input: &str) -> Result<(), String> {
    let trimmed = input.trim();
    if trimmed.is_empty() {
        return Err("Boş formül".into());
    }
    let ast = if trimmed.contains('\\') {
        parse_latex(trimmed)
    } else {
        try_parse_datenburg_formula(trimmed)?
    };
    if ast.nodes.len() == 1 && matches!(ast.nodes[0], Node::Matrix { .. }) {
        return Ok(());
    }
    crate::cas::mathlist_to_expr(&ast).map(|_| ())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StopCondition {
    Eof,
    CloseBrace,
    CloseBracket,
    RightDelim,
    EndEnv,
    /// Bare closing command such as `\rfloor` for `\lfloor x \rfloor`.
    Closing(&'static str),
}

const MAX_PARSE_DEPTH: usize = 128;

struct LatexParser<'a> {
    src: &'a str,
    pos: usize,
    depth: usize,
    in_abs: bool,
    /// Positions after an opening bracket that has no partner. Without this, every
    /// enclosing bracket would parse the rest again and the work would double per bracket.
    unclosed: std::collections::HashSet<usize>,
}

impl<'a> LatexParser<'a> {
    fn new(src: &'a str) -> Self {
        Self { src, pos: 0, depth: 0, in_abs: false, unclosed: Default::default() }
    }

    fn rest(&self) -> &'a str {
        &self.src[self.pos..]
    }

    fn peek(&self) -> Option<char> {
        self.rest().chars().next()
    }

    fn bump(&mut self) -> Option<char> {
        let c = self.peek()?;
        self.pos += c.len_utf8();
        Some(c)
    }

    fn skip_ws(&mut self) {
        while let Some(c) = self.peek() {
            if c.is_whitespace() {
                self.bump();
            } else {
                break;
            }
        }
    }

    fn starts_with(&self, s: &str) -> bool {
        self.rest().starts_with(s)
    }

    fn consume_str(&mut self, s: &str) -> bool {
        if self.starts_with(s) {
            self.pos += s.len();
            true
        } else {
            false
        }
    }

    fn read_command_name(&mut self) -> String {
        // Assumes leading `\` already consumed
        let mut name = String::new();
        if let Some(c) = self.peek()
            && !c.is_ascii_alphabetic() {
                self.bump();
                name.push(c);
                return name;
            }
        while let Some(c) = self.peek() {
            if c.is_ascii_alphabetic() {
                self.bump();
                name.push(c);
            } else {
                break;
            }
        }
        name
    }

    fn parse_group(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            return MathList::new();
        }
        self.skip_ws();
        if self.peek() == Some('{') {
            self.bump();
            let list = self.parse_list(StopCondition::CloseBrace);
            if self.peek() == Some('}') {
                self.bump();
            }
            list
        } else {
            // `\frac\frac…` nests without braces, so it counts towards the depth too.
            self.depth += 1;
            let node = self.parse_atom();
            self.depth -= 1;
            node.map(MathList::single).unwrap_or_default()
        }
    }

    fn parse_raw_braced_text(&mut self) -> String {
        self.skip_ws();
        let mut out = String::new();
        if self.peek() == Some('{') {
            self.bump();
            let mut depth = 1usize;
            while let Some(c) = self.bump() {
                if c == '{' {
                    depth += 1;
                    out.push(c);
                } else if c == '}' {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                    out.push(c);
                } else {
                    out.push(c);
                }
            }
        }
        out
    }

    fn parse_list(&mut self, stop: StopCondition) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            return MathList::new();
        }
        self.depth += 1;
        let mut nodes: Vec<Node> = Vec::new();
        loop {
            self.skip_ws();
            let Some(c) = self.peek() else {
                break;
            };
            match stop {
                StopCondition::CloseBrace if c == '}' => break,
                StopCondition::CloseBracket if c == ']' => break,
                StopCondition::RightDelim if self.starts_with("\\right") => break,
                StopCondition::Closing(close) if self.starts_with(close) => break,
                StopCondition::EndEnv
                    if self.starts_with("\\end{")
                        || c == '&'
                        || self.starts_with("\\\\") =>
                {
                    break
                }
                _ => {}
            }

            // Handle superscript/subscript attaching to previous node
            if c == '^' || c == '_' {
                let is_sup = c == '^';
                self.bump();
                let script_body = self.parse_group();
                self.attach_script(&mut nodes, is_sup, script_body);
                continue;
            }

            // `300 [mm^2]`: a box right after a number.
            if c == '[' && ends_with_number(&nodes) && let Some(unit) = self.read_unit_box() {
                nodes.push(unit);
                continue;
            }

            if let Some(node) = self.parse_atom() {
                if is_unit(&node) && matches!(nodes.last(), Some(Node::Styled { style: StyleKind::Space(3), .. })) {
                    nodes.pop();
                }
                nodes.push(node);
            } else {
                // Consume unknown/stray char to guarantee termination
                self.bump();
            }
        }
        self.depth -= 1;
        MathList::from_nodes(nodes)
    }

    fn read_unit_box(&mut self) -> Option<Node> {
        let inside = self.rest().strip_prefix('[')?;
        let inside = &inside[..inside.find(']')?];
        let unit = crate::units::from_siunitx(inside);
        if !crate::units::looks_like_unit(inside) || crate::units::parse_unit(&unit).is_err() {
            return None;
        }
        self.pos += inside.len() + 2;
        Some(crate::units::unit_node(&unit))
    }

    fn attach_script(&self, nodes: &mut Vec<Node>, is_sup: bool, body: MathList) {
        if let Some(last) = nodes.last_mut() {
            match last {
                Node::Script { sup, sub, .. } => {
                    if is_sup {
                        *sup = Some(body);
                    } else {
                        *sub = Some(body);
                    }
                    return;
                }
                Node::BigOp { lower, upper, .. } => {
                    if is_sup {
                        *upper = Some(body);
                    } else {
                        *lower = Some(body);
                    }
                    return;
                }
                _ => {
                    // Group contiguous trailing numeric literal nodes (e.g. `10^2`, `3 2^x` -> `32^x`)
                    // while leaving preceding non-numeric atoms (e.g. `x` in `x 2^x`) separate so
                    // `x 2^x` parses as `x * 2^x` and `x 12^x` parses as `x * 12^x`.
                    let base = if matches!(
                        nodes.last(),
                        Some(Node::Symbol { class: SymbolClass::Number, .. })
                    ) {
                        let mut num_nodes = Vec::new();
                        while matches!(
                            nodes.last(),
                            Some(Node::Symbol { class: SymbolClass::Number, .. })
                        ) {
                            num_nodes.push(nodes.pop().unwrap());
                        }
                        num_nodes.reverse();
                        MathList::from_nodes(num_nodes)
                    } else {
                        MathList::single(nodes.pop().unwrap())
                    };
                    let (sup, sub) = if is_sup {
                        (Some(body), None)
                    } else {
                        (None, Some(body))
                    };
                    nodes.push(Node::Script { base, sup, sub });
                    return;
                }
            }
        }
        let (sup, sub) = if is_sup {
            (Some(body), None)
        } else {
            (None, Some(body))
        };
        nodes.push(Node::Script {
            base: MathList::new(),
            sup,
            sub,
        });
    }

    fn parse_atom(&mut self) -> Option<Node> {
        if self.depth >= MAX_PARSE_DEPTH {
            return None;
        }
        self.skip_ws();
        let c = self.peek()?;
        match c {
            '□' => {
                self.bump();
                Some(Node::Placeholder)
            }
            '≔' => {
                self.bump();
                Some(Node::symbol("≔", "\\coloneqq", SymbolClass::Relation))
            }
            '#' if self.starts_with("#@") || self.starts_with("#?") => {
                self.bump();
                self.bump();
                Some(Node::Placeholder)
            }
            '\\' => {
                self.bump();
                let cmd = self.read_command_name();
                self.parse_command(&cmd)
            }
            '{' => {
                self.bump();
                let inner = self.parse_list(StopCondition::CloseBrace);
                if self.peek() == Some('}') {
                    self.bump();
                }
                // Flatten if single node, else wrap in Roman styled group or first node
                if inner.nodes.len() == 1 {
                    inner.nodes.into_iter().next()
                } else if inner.nodes.is_empty() {
                    None
                } else {
                    Some(Node::Styled {
                        style: StyleKind::Roman,
                        body: inner,
                    })
                }
            }
            '}' | '^' | '_' => None,
            '(' => {
                self.bump();
                // Parse matching plain parens only if closed cleanly, else treat as symbol
                let save = self.pos;
                if let Some(body) = self.try_parse_delimited(')') {
                    Some(Node::Delimiter {
                        kind: DelimiterKind::Paren,
                        body,
                    })
                } else {
                    self.pos = save;
                    Some(Node::char_symbol('('))
                }
            }
            '[' => {
                self.bump();
                let save = self.pos;
                if let Some(body) = self.try_parse_delimited(']') {
                    Some(Node::Delimiter {
                        kind: DelimiterKind::Bracket,
                        body,
                    })
                } else {
                    self.pos = save;
                    Some(Node::char_symbol('['))
                }
            }
            '|' if !self.in_abs => {
                self.bump();
                let save = self.pos;
                self.in_abs = true;
                let parsed = self.try_parse_delimited('|');
                self.in_abs = false;
                if let Some(body) = parsed {
                    Some(Node::Delimiter {
                        kind: DelimiterKind::Abs,
                        body,
                    })
                } else {
                    self.pos = save;
                    Some(Node::char_symbol('|'))
                }
            }
            '!' if self.starts_with("!!") => {
                self.pos += 2;
                Some(Node::symbol("!!", "!!", SymbolClass::Ordinary))
            }
            d if d.is_ascii_digit() => {
                if let Some(sci) = self.try_read_scientific_number() {
                    Some(Node::Symbol {
                        display: sci.clone(),
                        latex: sci,
                        class: SymbolClass::Number,
                    })
                } else {
                    self.bump();
                    Some(Node::char_symbol(d))
                }
            }
            c if c.is_ascii_alphabetic() => {
                // Recognize bare signal-processing function names followed by `(` or `\left(` in LaTeX
                // (e.g. `e^{-2t} heaviside(t - 1)`, `\pi rect(\omega/2)`, `sinc(\omega/2)`).
                const BARE_SIGNAL_FNS: &[&str] = &[
                    "dirac_delta",
                    "heaviside",
                    "unit_step",
                    "dirac",
                    "delta",
                    "sinc",
                    "rect",
                ];
                let rest = self.rest();
                for &fname in BARE_SIGNAL_FNS {
                    if let Some(after) = rest.strip_prefix(fname) {
                        let after_ws = after.trim_start();
                        if after_ws.starts_with('(') || after_ws.starts_with("\\left(") {
                            self.pos += fname.len();
                            return Some(Node::function(fname));
                        }
                    }
                }
                self.bump();
                Some(Node::char_symbol(c))
            }
            _ => {
                self.bump();
                Some(Node::char_symbol(c))
            }
        }
    }

    fn expects_operand(nodes: &[Node]) -> bool {
        match nodes.last() {
            None => true,
            Some(Node::Symbol { class, .. }) => {
                matches!(class, SymbolClass::Binary | SymbolClass::Relation | SymbolClass::Punct | SymbolClass::Open)
            }
            _ => false,
        }
    }

    fn try_parse_delimited(&mut self, closing: char) -> Option<MathList> {
        let start = self.pos;
        if self.depth >= MAX_PARSE_DEPTH || self.unclosed.contains(&start) {
            return None;
        }
        self.depth += 1;
        let mut nodes = Vec::new();
        let res = loop {
            self.skip_ws();
            let Some(c) = self.peek() else {
                break None;
            };
            // Inside `|...|`, a bar where an operand is expected opens a nested absolute
            // value (`||x|-1|`); elsewhere it closes the current one.
            if c == '|' && closing == '|' && Self::expects_operand(&nodes) {
                self.bump();
                let body = self.try_parse_delimited('|')?;
                nodes.push(Node::Delimiter { kind: DelimiterKind::Abs, body });
                continue;
            }
            if c == closing {
                self.bump();
                break Some(MathList::from_nodes(nodes));
            }
            if c == '}' || self.starts_with("\\end{") || self.starts_with("\\right") {
                break None;
            }
            if c == '^' || c == '_' {
                let is_sup = c == '^';
                self.bump();
                let body = self.parse_group();
                self.attach_script(&mut nodes, is_sup, body);
                continue;
            }
            // `300 [mm^2]`: a box right after a number.
            if c == '[' && ends_with_number(&nodes) && let Some(unit) = self.read_unit_box() {
                nodes.push(unit);
                continue;
            }

            if let Some(node) = self.parse_atom() {
                if is_unit(&node) && matches!(nodes.last(), Some(Node::Styled { style: StyleKind::Space(3), .. })) {
                    nodes.pop();
                }
                nodes.push(node);
            } else {
                break None;
            }
        };
        self.depth -= 1;
        if res.is_none() {
            self.unclosed.insert(start);
        }
        res
    }

    fn parse_command(&mut self, cmd: &str) -> Option<Node> {
        match cmd {
            "frac" | "dfrac" | "tfrac" | "binom" => {
                let kind = match cmd {
                    "dfrac" => FractionKind::Display,
                    "tfrac" => FractionKind::Text,
                    "binom" => FractionKind::Binomial,
                    _ => FractionKind::Standard,
                };
                let num = self.parse_group();
                let den = self.parse_group();
                Some(Node::Fraction { num, den, kind })
            }
            "sqrt" => {
                self.skip_ws();
                let index = if self.peek() == Some('[') {
                    self.bump();
                    let idx = self.parse_list(StopCondition::CloseBracket);
                    if self.peek() == Some(']') {
                        self.bump();
                    }
                    Some(idx)
                } else {
                    None
                };
                let radicand = self.parse_group();
                Some(Node::Radical { radicand, index })
            }
            "lfloor" | "lceil" | "lvert" | "lVert" => {
                // Bare `\lfloor x \rfloor`, `\lceil x \rceil`, `\lvert x \rvert`, `\lVert v \rVert`.
                let (close, kind) = match cmd {
                    "lfloor" => ("\\rfloor", DelimiterKind::Floor),
                    "lceil" => ("\\rceil", DelimiterKind::Ceil),
                    "lvert" => ("\\rvert", DelimiterKind::Abs),
                    _ => ("\\rVert", DelimiterKind::Norm),
                };
                let prev_abs = self.in_abs;
                self.in_abs = false;
                let body = self.parse_list(StopCondition::Closing(close));
                self.in_abs = prev_abs;
                self.consume_str(close);
                Some(Node::Delimiter { kind, body })
            }
            "left" => {
                let left_ch = self.read_delimiter_char();
                let body = self.parse_list(StopCondition::RightDelim);
                let right_ch = if self.consume_str("\\right") {
                    self.read_delimiter_char()
                } else {
                    '.'
                };
                if let Some(kind) = symmetric_delimiter_kind(left_ch, right_ch) {
                    Some(Node::Delimiter { kind, body })
                } else {
                    Some(Node::Styled {
                        style: StyleKind::CustomDelim(left_ch, right_ch),
                        body,
                    })
                }
            }
            "middle" => {
                let ch = self.read_delimiter_char();
                Some(Node::Styled {
                    style: StyleKind::MiddleDelim(ch),
                    body: MathList::new(),
                })
            }
            "big" | "bigl" | "bigr" | "bigm" => {
                let ch = self.read_delimiter_char();
                Some(Node::Styled {
                    style: StyleKind::SizedDelim(1, ch),
                    body: MathList::new(),
                })
            }
            "Big" | "Bigl" | "Bigr" | "Bigm" => {
                let ch = self.read_delimiter_char();
                Some(Node::Styled {
                    style: StyleKind::SizedDelim(2, ch),
                    body: MathList::new(),
                })
            }
            "bigg" | "biggl" | "biggr" | "biggm" => {
                let ch = self.read_delimiter_char();
                Some(Node::Styled {
                    style: StyleKind::SizedDelim(3, ch),
                    body: MathList::new(),
                })
            }
            "Bigg" | "Biggl" | "Biggr" | "Biggm" => {
                let ch = self.read_delimiter_char();
                Some(Node::Styled {
                    style: StyleKind::SizedDelim(4, ch),
                    body: MathList::new(),
                })
            }
            "," => Some(Node::Styled {
                style: StyleKind::Space(3),
                body: MathList::new(),
            }),
            ":" | ">" => Some(Node::Styled {
                style: StyleKind::Space(4),
                body: MathList::new(),
            }),
            ";" => Some(Node::Styled {
                style: StyleKind::Space(5),
                body: MathList::new(),
            }),
            "!" => Some(Node::Styled {
                style: StyleKind::Space(-3),
                body: MathList::new(),
            }),
            " " => Some(Node::Styled {
                style: StyleKind::Space(6),
                body: MathList::new(),
            }),
            "quad" => Some(Node::Styled {
                style: StyleKind::Space(18),
                body: MathList::new(),
            }),
            "qquad" => Some(Node::Styled {
                style: StyleKind::Space(36),
                body: MathList::new(),
            }),
            "overset" | "stackrel" => {
                let top = self.parse_group();
                let body = self.parse_group();
                Some(Node::Styled {
                    style: StyleKind::Overset(Box::new(top)),
                    body,
                })
            }
            "underset" => {
                let bot = self.parse_group();
                let body = self.parse_group();
                Some(Node::Styled {
                    style: StyleKind::Underset(Box::new(bot)),
                    body,
                })
            }
            "ce" => {
                let raw = self.parse_raw_braced_text();
                Some(Node::Styled {
                    style: StyleKind::Roman,
                    body: parse_chemistry_ce(&raw),
                })
            }
            "SI" | "qty" => {
                let val_raw = self.parse_raw_braced_text();
                let unit_raw = self.parse_raw_braced_text();
                let mut nodes = parse_latex(&val_raw).nodes;
                nodes.push(crate::units::unit_node(&crate::units::from_siunitx(&unit_raw)));
                Some(Node::Styled {
                    style: StyleKind::Roman,
                    body: MathList::from_nodes(nodes),
                })
            }
            "si" | "unit" => {
                let unit_raw = self.parse_raw_braced_text();
                Some(crate::units::unit_node(&crate::units::from_siunitx(&unit_raw)))
            }
            "begin" => {
                let env = self.parse_raw_braced_text();
                let kind = match env.as_str() {
                    "pmatrix" => MatrixKind::Paren,
                    "bmatrix" => MatrixKind::Bracket,
                    "Bmatrix" => MatrixKind::Brace,
                    "vmatrix" => MatrixKind::Pipe,
                    "Vmatrix" => MatrixKind::DoublePipe,
                    "cases" => MatrixKind::Cases,
                    "aligned" => MatrixKind::Aligned,
                    "align" => MatrixKind::Align,
                    "align*" => MatrixKind::AlignStar,
                    "gather" | "gathered" => MatrixKind::Gather,
                    "gather*" => MatrixKind::GatherStar,
                    "smallmatrix" => MatrixKind::SmallMatrix,
                    "array" => {
                        let col_spec = self.parse_raw_braced_text();
                        if col_spec.contains('|') {
                            MatrixKind::Augmented
                        } else {
                            MatrixKind::Plain
                        }
                    }
                    _ => MatrixKind::Plain,
                };
                let mut rows: Vec<Vec<MathList>> = Vec::new();
                let mut current_row: Vec<MathList> = Vec::new();
                loop {
                    let cell = self.parse_list(StopCondition::EndEnv);
                    current_row.push(cell);
                    self.skip_ws();
                    if self.peek() == Some('&') {
                        self.bump();
                    } else if self.consume_str("\\\\") {
                        rows.push(std::mem::take(&mut current_row));
                    } else if self.consume_str("\\end") {
                        let _ = self.parse_raw_braced_text();
                        rows.push(current_row);
                        break;
                    } else {
                        rows.push(current_row);
                        break;
                    }
                }
                // Normalize column count
                let max_cols = rows.iter().map(|r| r.len()).max().unwrap_or(1).max(1);
                for row in &mut rows {
                    while row.len() < max_cols {
                        row.push(MathList::new());
                    }
                }
                Some(Node::Matrix { kind, rows })
            }
            "textcolor" | "color" => {
                let color = self.parse_raw_braced_text();
                let body = self.parse_group();
                Some(Node::Styled {
                    style: StyleKind::Color(color),
                    body,
                })
            }
            "colorbox" => {
                let bg = self.parse_raw_braced_text();
                let body = self.parse_group();
                Some(Node::Styled {
                    style: StyleKind::ColorBox(bg),
                    body,
                })
            }
            "prescript" => {
                let sup = self.parse_group();
                let sub = self.parse_group();
                let base = self.parse_group();
                let mut nodes = Vec::new();
                nodes.push(Node::Script {
                    base: MathList::new(),
                    sup: if sup.is_empty() { None } else { Some(sup) },
                    sub: if sub.is_empty() { None } else { Some(sub) },
                });
                nodes.extend(base.nodes);
                Some(Node::Styled {
                    style: StyleKind::Roman,
                    body: MathList::from_nodes(nodes),
                })
            }
            "text" | "textrm" | "mbox" => {
                let text = self.parse_raw_braced_text();
                let nodes = text
                    .chars()
                    .map(|c| Node::symbol(c.to_string(), c.to_string(), SymbolClass::Ordinary))
                    .collect();
                Some(Node::Styled {
                    style: StyleKind::Text,
                    body: MathList::from_nodes(nodes),
                })
            }
            "operatorname" => {
                let name = self.parse_raw_braced_text().replace("\\_", "_");
                Some(Node::function(name))
            }
            "mathrm" => {
                let save = self.pos;
                let text = self.parse_raw_braced_text().replace("\\_", "_");
                if !text.is_empty()
                    && text
                        .chars()
                        .all(|c| c.is_alphanumeric() || c == '_')
                {
                    Some(Node::Symbol {
                        display: text.clone(),
                        latex: format!("\\mathrm{{{}}}", text),
                        class: SymbolClass::Ordinary,
                    })
                } else {
                    self.pos = save;
                    let body = self.parse_group();
                    Some(Node::Styled {
                        style: StyleKind::Roman,
                        body,
                    })
                }
            }
            "tag" => {
                let text = self.parse_raw_braced_text();
                let nodes = text
                    .chars()
                    .map(|c| Node::symbol(c.to_string(), c.to_string(), SymbolClass::Ordinary))
                    .collect();
                Some(Node::Styled {
                    style: StyleKind::EquationTag,
                    body: MathList::from_nodes(nodes),
                })
            }
            "notag" | "nonumber" => Some(Node::Styled {
                style: StyleKind::NoTag,
                body: MathList::new(),
            }),
            "xrightarrow" | "xleftarrow" => {
                let kind = if cmd == "xrightarrow" {
                    BigOpKind::XRightArrow
                } else {
                    BigOpKind::XLeftArrow
                };
                self.skip_ws();
                let lower = if self.peek() == Some('[') {
                    self.bump();
                    let l = self.parse_list(StopCondition::CloseBracket);
                    if self.peek() == Some(']') {
                        self.bump();
                    }
                    Some(l)
                } else {
                    None
                };
                let upper = Some(self.parse_group());
                Some(Node::BigOp { kind, lower, upper })
            }
            "substack" => {
                let raw = self.parse_raw_braced_text();
                let mut rows: Vec<Vec<MathList>> = raw
                    .split("\\\\")
                    .map(|line| vec![parse_latex(line.trim())])
                    .collect();
                if rows.is_empty() {
                    rows.push(vec![MathList::new()]);
                }
                Some(Node::Matrix {
                    kind: MatrixKind::Substack,
                    rows,
                })
            }
            "coloneq" | "coloneqq" => Some(Node::symbol("≔", "\\coloneqq", SymbolClass::Relation)),
            "square" => Some(Node::Placeholder),
            "placeholder" => {
                self.skip_ws();
                if self.peek() == Some('[') {
                    while self.bump().is_some_and(|ch| ch != ']') {}
                }
                if self.peek() == Some('{') {
                    self.parse_raw_braced_text();
                }
                Some(Node::Placeholder)
            }
            "{" => Some(Node::symbol("{", "\\{", SymbolClass::Open)),
            "}" => Some(Node::symbol("}", "\\}", SymbolClass::Close)),
            "|" => Some(Node::symbol("‖", "\\|", SymbolClass::Ordinary)),
            "limits" | "nolimits" | "displaystyle" | "textstyle" => None,
            _ => {
                if let Some(big) = lookup_big_op(cmd) {
                    return Some(Node::BigOp {
                        kind: big,
                        lower: None,
                        upper: None,
                    });
                }
                if let Some(acc) = lookup_accent(cmd) {
                    let body = self.parse_group();
                    return Some(Node::Accent { kind: acc, body });
                }
                if let Some(style) = lookup_style(cmd) {
                    let body = self.parse_group();
                    return Some(Node::Styled { style, body });
                }
                if is_known_function(cmd) || is_callable_latex_command(cmd) {
                    return Some(Node::function(cmd));
                }
                if let Some(sym) = lookup_symbol_node(cmd) {
                    return Some(sym);
                }
                // Fallback: preserve unknown command as ordinary symbol
                Some(Node::symbol(
                    format!("\\{}", cmd),
                    format!("\\{}", cmd),
                    SymbolClass::Ordinary,
                ))
            }
        }
    }

    /// If the upcoming characters form a scientific-notation number (e.g. `1e-3`, `2.5E+6`),
    /// consume and return it; otherwise leave `self.pos` unchanged and return `None`.
    fn try_read_scientific_number(&mut self) -> Option<String> {
        let rest = self.rest();
        let len = match_scientific_number_prefix(rest)?;
        let text = rest[..len].to_string();
        self.pos += len;
        Some(text)
    }

    fn read_delimiter_char(&mut self) -> char {
        self.skip_ws();
        match self.peek() {
            Some(c @ ('(' | ')' | '[' | ']' | '|' | '.' | '/')) => {
                self.bump();
                c
            }
            Some('\\') => {
                self.bump();
                let name = self.read_command_name();
                match name.as_str() {
                    "{" => '{',
                    "}" => '}',
                    "|" | "Vert" | "lVert" | "rVert" => '‖',
                    "langle" => '⟨',
                    "rangle" => '⟩',
                    "lfloor" => '⌊',
                    "rfloor" => '⌋',
                    "lceil" => '⌈',
                    "rceil" => '⌉',
                    "vert" | "lvert" | "rvert" => '|',
                    _ => '.',
                }
            }
            _ => '.',
        }
    }
}

// ============================================================================
// Datenburg FormulaEngine / ASCII Math -> 2D Structural MathList Parser
// ============================================================================

struct FormulaParser<'a> {
    src: &'a str,
    pos: usize,
    depth: usize,
    in_abs: bool,
    /// Inside an exponent without parentheses.
    in_exponent: bool,
    errors: Vec<String>,
    textbook_products: bool,
}

impl<'a> FormulaParser<'a> {
    fn new(src: &'a str) -> Self {
        Self::new_with_depth(src, 0)
    }

    fn new_with_depth(src: &'a str, depth: usize) -> Self {
        Self {
            src,
            pos: 0,
            depth,
            in_abs: false,
            in_exponent: false,
            errors: Vec::new(),
            textbook_products: false,
        }
    }

    fn record_error(&mut self, msg: impl Into<String>) {
        self.errors.push(msg.into());
    }

    fn rest(&self) -> &'a str {
        &self.src[self.pos..]
    }

    fn peek(&self) -> Option<char> {
        self.rest().chars().next()
    }

    fn bump(&mut self) -> Option<char> {
        let c = self.peek()?;
        self.pos += c.len_utf8();
        Some(c)
    }

    fn skip_ws(&mut self) {
        while let Some(c) = self.peek() {
            if c.is_whitespace() {
                self.bump();
            } else {
                break;
            }
        }
    }

    fn starts_with(&self, s: &str) -> bool {
        self.rest().starts_with(s)
    }

    fn consume_str(&mut self, s: &str) -> bool {
        if self.starts_with(s) {
            self.pos += s.len();
            true
        } else {
            false
        }
    }

    fn parse_equation(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            self.record_error("İfade iç içe derinlik sınırını aştı");
            return MathList::new();
        }
        self.depth += 1;
        let mut nodes = self.parse_comparison().nodes;
        loop {
            self.skip_ws();
            if self.consume_str(":=") || self.consume_str("≔") {
                nodes.push(Node::symbol("≔", "\\coloneqq", SymbolClass::Relation));
                nodes.extend(self.parse_comparison().nodes);
            } else if self.peek() == Some('=') && !self.starts_with("==") {
                self.bump();
                nodes.push(Node::char_symbol('='));
                nodes.extend(self.parse_comparison().nodes);
            } else {
                break;
            }
        }
        self.depth -= 1;
        MathList::from_nodes(nodes)
    }

    fn parse_comparison(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            return MathList::new();
        }
        let mut nodes = self.parse_additive().nodes;
        loop {
            if self.depth >= MAX_PARSE_DEPTH {
                break;
            }
            self.skip_ws();
            let op = if self.consume_str("<=") {
                Some(lookup_symbol_node("leq").unwrap())
            } else if self.consume_str(">=") {
                Some(lookup_symbol_node("geq").unwrap())
            } else if self.consume_str("!=") {
                Some(lookup_symbol_node("neq").unwrap())
            } else if self.consume_str("==") {
                Some(Node::Symbol {
                    display: "==".into(),
                    latex: "==".into(),
                    class: SymbolClass::Relation,
                })
            } else if self.peek() == Some('<') {
                self.bump();
                Some(Node::char_symbol('<'))
            } else if self.peek() == Some('>') {
                self.bump();
                Some(Node::char_symbol('>'))
            } else {
                None
            };
            if let Some(sym) = op {
                nodes.push(sym);
                nodes.extend(self.parse_additive().nodes);
            } else {
                break;
            }
        }
        MathList::from_nodes(nodes)
    }

    fn parse_additive(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            return MathList::new();
        }
        let mut nodes = self.parse_multiplicative().nodes;
        loop {
            if self.depth >= MAX_PARSE_DEPTH {
                break;
            }
            self.skip_ws();
            match self.peek() {
                Some('+') => {
                    self.bump();
                    nodes.push(Node::char_symbol('+'));
                    nodes.extend(self.parse_multiplicative().nodes);
                }
                Some('-') => {
                    self.bump();
                    nodes.push(Node::char_symbol('-'));
                    nodes.extend(self.parse_multiplicative().nodes);
                }
                _ => break,
            }
        }
        MathList::from_nodes(nodes)
    }

    fn parse_multiplicative(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            return MathList::new();
        }
        let mut left = self.parse_unary();
        loop {
            if self.depth >= MAX_PARSE_DEPTH {
                break;
            }
            self.skip_ws();
            let pos_before = self.pos;
            if self.starts_with("//") {
                self.pos += 2;
                self.record_error("Datenburg formüllerinde '//' operatörü desteklenmiyor");
                let right = self.parse_unary();
                if right.is_empty() {
                    self.record_error("Tamsayı bölme operatöründen ('//') sonra ifade eksik");
                }
                left.nodes
                    .push(Node::symbol(" // ", "//", SymbolClass::Binary));
                left.nodes.extend(right.nodes);
            } else if self.peek() == Some('%') {
                self.bump();
                self.record_error("Datenburg formüllerinde '%' operatörü desteklenmiyor");
                let right = self.parse_unary();
                if right.is_empty() {
                    self.record_error("Mod operatöründen ('%') sonra ifade eksik");
                }
                left.nodes
                    .push(Node::symbol(" % ", "%", SymbolClass::Binary));
                left.nodes.extend(right.nodes);
            } else if self.peek() == Some('/') {
                self.bump();
                let right = self.parse_unary();
                if right.is_empty() {
                    self.record_error("Bölme operatöründen ('/') sonra ifade eksik");
                }
                let num = unwrap_outer_parens(left);
                let den = unwrap_outer_parens(right);
                left = MathList::single(Node::Fraction {
                    num,
                    den,
                    kind: FractionKind::Standard,
                });
            } else if self.peek() == Some('*') && !self.starts_with("**") {
                self.bump();
                let right = self.parse_unary();
                if right.is_empty() {
                    self.record_error("Çarpma operatöründen ('*') sonra ifade eksik");
                }
                left.nodes.push(Node::symbol("·", "\\cdot", SymbolClass::Binary));
                left.nodes.extend(right.nodes);
            } else if self.peek().is_some_and(|c| {
                let left_ends_with_number = matches!(
                    left.nodes.last(),
                    Some(Node::Symbol { class: SymbolClass::Number, .. })
                );
                c.is_alphabetic()
                    || c == '('
                    || (c == '|' && !self.in_abs)
                    || (c.is_ascii_digit() && !left.is_empty() && !left_ends_with_number)
            }) {
                // Implicit multiplication (e.g. `2x`, `x 2^x`, `y 2^x`)
                let right = self.parse_unary();
                if self.pos == pos_before {
                    break;
                }
                left.nodes.push(Node::symbol("·", "\\cdot", SymbolClass::Binary));
                left.nodes.extend(right.nodes);
            } else {
                break;
            }
            if self.pos == pos_before {
                break;
            }
        }
        left
    }

    fn parse_unary(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            self.record_error("İfade iç içe derinlik sınırını aştı");
            return MathList::new();
        }
        self.skip_ws();
        match self.peek() {
            Some('-') => {
                self.bump();
                self.depth += 1;
                let mut inner = self.parse_unary();
                self.depth -= 1;
                inner.nodes.insert(0, Node::char_symbol('-'));
                inner
            }
            Some('+') => {
                self.bump();
                self.depth += 1;
                let inner = self.parse_unary();
                self.depth -= 1;
                inner
            }
            _ => self.parse_power(),
        }
    }

    fn parse_power(&mut self) -> MathList {
        let mut list = self.parse_bare_power();
        self.skip_ws();
        let measured = matches!(list.nodes.last(), Some(Node::Script { .. })) || ends_with_number(&list.nodes);
        if !self.in_exponent && self.peek() == Some('[') && measured && let Some(unit) = self.read_unit_box() {
            list.nodes.push(unit);
            self.skip_ws();
            if self.starts_with("^") || self.starts_with("**") {
                self.record_error("Birimin kuvvetini kutunun içine yazın: 300 [mm^2]");
                self.pos += if self.starts_with("^") { 1 } else { 2 };
                let sup = Some(self.parse_unary());
                let base = MathList::from_nodes(list.nodes.pop().into_iter().collect());
                list.nodes.push(Node::Script { base, sup, sub: None });
            }
        }
        list
    }

    /// `[mm^2]` at the cursor. An unknown unit is kept, so that the evaluation can name it.
    fn read_unit_box(&mut self) -> Option<Node> {
        let inside = self.rest().strip_prefix('[')?;
        let inside = &inside[..inside.find(']')?];
        if !crate::units::looks_like_unit(inside) {
            return None;
        }
        if let Err(error) = crate::units::parse_unit(inside) {
            self.record_error(error);
        }
        self.pos += inside.len() + 2;
        Some(crate::units::unit_node(inside))
    }

    fn parse_bare_power(&mut self) -> MathList {
        let base = self.parse_postfix();
        self.skip_ws();
        if self.consume_str("**") || self.consume_str("^") {
            // Exponent allows unary minus (`x**-2` -> `x**(-2)`) and right-associates (`a**b**c`)
            // The unit in `10^3 [N]` belongs to the power, not to the exponent.
            let outer = std::mem::replace(&mut self.in_exponent, true);
            let exp = unwrap_outer_parens(self.parse_unary());
            self.in_exponent = outer;
            MathList::single(Node::Script {
                base,
                sup: Some(exp),
                sub: None,
            })
        } else {
            base
        }
    }

    fn parse_postfix(&mut self) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            return MathList::new();
        }
        let mut expr = self.parse_primary();
        loop {
            if self.depth >= MAX_PARSE_DEPTH {
                break;
            }
            self.skip_ws();
            if self.peek() == Some('[') {
                let exponent = self.in_exponent && matches!(expr.nodes.as_slice(), [Node::Delimiter { .. }]);
                if (exponent || ends_with_number(&expr.nodes))
                    && self.rest()[1..].split(']').next().is_some_and(crate::units::looks_like_unit)
                {
                    break;
                }
                self.bump(); // consume `[`
                let mut idx_nodes = Vec::new();
                loop {
                    self.skip_ws();
                    if self.peek() == Some(']') || self.peek().is_none() {
                        break;
                    }
                    let arg = self.parse_equation();
                    idx_nodes.extend(arg.nodes);
                    self.skip_ws();
                    if self.peek() == Some(',') {
                        self.bump();
                        idx_nodes.push(Node::char_symbol(','));
                    } else {
                        break;
                    }
                }
                if self.peek() == Some(']') {
                    self.bump();
                }
                expr.nodes.push(Node::Delimiter {
                    kind: DelimiterKind::Bracket,
                    body: MathList::from_nodes(idx_nodes),
                });
            } else if self.starts_with("!!") {
                self.pos += 2;
                expr.nodes.push(Node::symbol("!!", "!!", SymbolClass::Ordinary));
            } else if self.peek() == Some('!') && !self.starts_with("!=") {
                self.bump();
                expr.nodes.push(Node::char_symbol('!'));
            } else if self.peek() == Some('\'') || self.peek() == Some('′') {
                self.bump();
                expr.nodes.push(Node::char_symbol('\''));
                // If primes on a variable are immediately followed by `(arg)` (e.g. `f'(t)`, `f''(t)`),
                // parse as a derivative function call rather than implicit multiplication `f' * t`.
                let mut only_ident_and_primes = expr.nodes.len() >= 2;
                if only_ident_and_primes {
                    only_ident_and_primes = matches!(
                        &expr.nodes[0],
                        Node::Symbol { class: SymbolClass::Ordinary, .. }
                    ) && expr.nodes[1..].iter().all(|n| {
                        matches!(n, Node::Symbol { display, .. } if display == "'" || display == "′")
                    });
                }
                if only_ident_and_primes
                    && !matches!(self.peek(), Some('\'') | Some('′'))
                    && self.peek() == Some('(')
                    && let Node::Symbol { display, .. } = &expr.nodes[0] {
                        let primes = "'".repeat(expr.nodes.len() - 1);
                        let fn_name = format!("{display}{primes}");
                        self.bump(); // consume `(`
                        let mut arg_nodes = Vec::new();
                        loop {
                            self.skip_ws();
                            if self.peek() == Some(')') || self.peek().is_none() {
                                break;
                            }
                            let arg = self.parse_equation();
                            arg_nodes.extend(arg.nodes);
                            self.skip_ws();
                            if self.peek() == Some(',') {
                                self.bump();
                                arg_nodes.push(Node::char_symbol(','));
                            } else {
                                break;
                            }
                        }
                        if self.peek() == Some(')') {
                            self.bump();
                        }
                        expr = MathList::from_nodes(vec![
                            Node::function(fn_name),
                            Node::Delimiter {
                                kind: DelimiterKind::Paren,
                                body: MathList::from_nodes(arg_nodes),
                            },
                        ]);
                    }
            } else {
                break;
            }
        }
        expr
    }

    fn parse_primary(&mut self) -> MathList {
        self.skip_ws();
        let Some(c) = self.peek() else {
            return MathList::new();
        };

        if self.consume_str("□") || (c == '#' && (self.consume_str("#@") || self.consume_str("#?"))) {
            return MathList::single(Node::Placeholder);
        }

        if c == '(' {
            self.bump();
            let prev_abs = self.in_abs;
            self.in_abs = false;
            let outer = std::mem::replace(&mut self.in_exponent, false);
            let inner = self.parse_equation();
            self.in_exponent = outer;
            self.in_abs = prev_abs;
            self.skip_ws();
            if self.peek() == Some(')') {
                self.bump();
            } else {
                self.record_error("Kapatılmamış parantez '('");
            }
            return MathList::single(Node::Delimiter {
                kind: DelimiterKind::Paren,
                body: inner,
            });
        }

        if c == '|' {
            // At an operand position a bar always opens an absolute value, also inside
            // another one (`||x|-1|`).
            self.bump();
            let prev_abs = self.in_abs;
            self.in_abs = true;
            let inner = self.parse_equation();
            self.in_abs = prev_abs;
            self.skip_ws();
            if self.peek() == Some('|') {
                self.bump();
            } else {
                self.record_error("Kapatılmamış mutlak değer '|'");
            }
            return MathList::single(Node::Delimiter {
                kind: DelimiterKind::Abs,
                body: inner,
            });
        }

        if c == '[' {
            return self.parse_bracket_matrix(MatrixKind::Bracket);
        }

        if c.is_ascii_digit() || c == '.' {
            // Recognize full scientific notation literals (`1e-3`, `2.5E+6`, `.5e-2`) atomically
            if let Some(len) = match_scientific_number_prefix(self.rest()) {
                let text = self.rest()[..len].to_string();
                self.pos += len;
                return MathList::single(Node::Symbol {
                    display: text.clone(),
                    latex: text,
                    class: SymbolClass::Number,
                });
            }
            let mut nodes = Vec::new();
            while let Some(d) = self.peek() {
                if d.is_ascii_digit() || d == '.' {
                    self.bump();
                    nodes.push(Node::char_symbol(d));
                } else {
                    break;
                }
            }
            return MathList::from_nodes(nodes);
        }

        if c.is_alphabetic() || c == '_' {
            // Split juxtaposed coordinate-variable runs (e.g. `xy`, `2xy^2`, `xy'`, `tx`, `xyz`)
            // so `2xy^2` parses as `2 * x * y^2` instead of `2 * (xy)^2`, while keeping
            // functions (`sin`, `exp`) and multi-letter identifiers (`Force`) atomic.
            let rest = self.rest();
            let run_len = rest
                .find(|ch: char| !(ch.is_alphanumeric() || ch == '_'))
                .unwrap_or(rest.len());
            let run = &rest[..run_len];
            if run.len() >= 2
                && (run
                    .bytes()
                    .all(|b| matches!(b, b'x' | b'y' | b'z' | b't' | b'u' | b'v'))
                    || (self.textbook_products
                        && run.bytes().all(|b| matches!(b,b'a'..=b'd'|b'x'..=b'z'))))
            {
                let first = self.bump().unwrap();
                return MathList::single(Node::char_symbol(first));
            }
            let ident = self.read_ident();
            let end = self.pos;
            self.skip_ws();
            if self.peek() == Some('(') {
                return self.parse_function_call(&ident);
            }
            // A space after a built-in unary function binds the next power.
            // Thus sin t/t is (sin t)/t and ln ln x is ln(ln(x)).
            if self.pos > end
                && matches!(
                    ident.as_str(),
                    "sin" | "cos" | "tan" | "ln" | "exp" | "sqrt" | "cbrt"
                )
                && self.peek().is_some_and(char::is_alphanumeric)
            {
                self.depth += 1;
                let body = self.parse_power();
                self.depth -= 1;
                return MathList::from_nodes(vec![
                    Node::function(&ident),
                    Node::Delimiter {
                        kind: DelimiterKind::Paren,
                        body,
                    },
                ]);
            }
            return ident_to_mathlist(&ident);
        }

        // Reject binary/closing operators appearing in primary position instead of turning them into variables!
        if matches!(c, '/' | '*' | '^' | '%' | '=' | ')' | ']' | ',' | '&' | '~') {
            self.record_error(format!("Beklenmeyen operatör veya sembol: '{}'", c));
            return MathList::new();
        }

        // Single unknown symbol fallback
        self.record_error(format!("Bilinmeyen sembol: '{}'", c));
        self.bump();
        MathList::single(Node::char_symbol(c))
    }

    fn read_ident(&mut self) -> String {
        let mut s = String::new();
        while let Some(c) = self.peek() {
            if c.is_alphanumeric() || c == '_' {
                self.bump();
                s.push(c);
            } else {
                break;
            }
        }
        s
    }

    fn parse_call_args(&mut self) -> Vec<String> {
        // Assumes `(` is next
        if self.peek() == Some('(') {
            self.bump();
        }
        let mut args = Vec::new();
        let mut cur = String::new();
        let mut depth = 0usize;
        while let Some(c) = self.bump() {
            match c {
                '(' | '[' | '{' => {
                    depth += 1;
                    cur.push(c);
                }
                ')' if depth == 0 => {
                    if !cur.trim().is_empty() {
                        args.push(cur.trim().to_string());
                    }
                    break;
                }
                ')' | ']' | '}' => {
                    depth = depth.saturating_sub(1);
                    cur.push(c);
                }
                ',' if depth == 0 => {
                    args.push(cur.trim().to_string());
                    cur.clear();
                }
                _ => cur.push(c),
            }
        }
        args
    }

    fn parse_function_call(&mut self, name: &str) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            self.record_error("İfade iç içe derinlik sınırını aştı");
            return MathList::new();
        }
        let next_depth = self.depth + 1;
        let args = self.parse_call_args();
        let lower = name.to_lowercase();

        match lower.as_str() {
            "sqrt" => {
                let rad = args
                    .first()
                    .map(|a| parse_datenburg_formula_depth(a, next_depth))
                    .unwrap_or_default();
                MathList::single(Node::Radical {
                    radicand: rad,
                    index: None,
                })
            }
            "abs" => {
                let body = args
                    .first()
                    .map(|a| parse_datenburg_formula_depth(a, next_depth))
                    .unwrap_or_default();
                MathList::single(Node::Delimiter {
                    kind: DelimiterKind::Abs,
                    body,
                })
            }
            "floor" => {
                let body = args
                    .first()
                    .map(|a| parse_datenburg_formula_depth(a, next_depth))
                    .unwrap_or_default();
                MathList::single(Node::Delimiter {
                    kind: DelimiterKind::Floor,
                    body,
                })
            }
            "ceil" => {
                let body = args
                    .first()
                    .map(|a| parse_datenburg_formula_depth(a, next_depth))
                    .unwrap_or_default();
                MathList::single(Node::Delimiter {
                    kind: DelimiterKind::Ceil,
                    body,
                })
            }
            "array" | "matrix" => {
                if let Some(arg) = args.first() {
                    let mut sub = FormulaParser::new_with_depth(arg, next_depth);
                    sub.parse_bracket_matrix(MatrixKind::Paren)
                } else {
                    MathList::new()
                }
            }
            "det" => {
                if let Some(arg) = args.first() {
                    let trimmed = arg.trim();
                    if let Some(inner) = trimmed
                        .strip_prefix("array(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let mut sub = FormulaParser::new_with_depth(inner, next_depth);
                        return sub.parse_bracket_matrix(MatrixKind::Pipe);
                    }
                    let body = parse_datenburg_formula_depth(trimmed, next_depth);
                    return MathList::from_nodes(vec![
                        Node::function("det"),
                        Node::Delimiter {
                            kind: DelimiterKind::Paren,
                            body,
                        },
                    ]);
                }
                MathList::single(Node::function("det"))
            }
            "norm" => {
                if let Some(arg) = args.first() {
                    let trimmed = arg.trim();
                    if let Some(inner) = trimmed
                        .strip_prefix("array(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let mut sub = FormulaParser::new_with_depth(inner, next_depth);
                        return sub.parse_bracket_matrix(MatrixKind::DoublePipe);
                    }
                    let body = parse_datenburg_formula_depth(trimmed, next_depth);
                    return MathList::single(Node::Delimiter {
                        kind: DelimiterKind::Norm,
                        body,
                    });
                }
                MathList::new()
            }
            "piecewise" => {
                let mut rows: Vec<Vec<MathList>> = Vec::new();
                let mut i = 0;
                while i < args.len() {
                    if i + 1 < args.len() {
                        let cond = parse_datenburg_formula_depth(&args[i], next_depth);
                        let val = parse_datenburg_formula_depth(&args[i + 1], next_depth);
                        rows.push(vec![val, cond]);
                        i += 2;
                    } else {
                        let val = parse_datenburg_formula_depth(&args[i], next_depth);
                        let otherwise = parse_latex(r"\text{otherwise}");
                        rows.push(vec![val, otherwise]);
                        i += 1;
                    }
                }
                if rows.is_empty() {
                    rows.push(vec![MathList::new(), MathList::new()]);
                }
                MathList::single(Node::Matrix {
                    kind: MatrixKind::Cases,
                    rows,
                })
            }
            "lim" | "limit" => {
                if args.len() != 3 || args.iter().any(|arg| arg.trim().is_empty()) {
                    return MathList::single(Node::Placeholder);
                }
                let mut target = parse_datenburg_formula_depth(&args[1], next_depth);
                target.nodes.push(Node::symbol("→", r"\to", SymbolClass::Relation));
                match args[2].trim() {
                    "inf" | "infinity" | "∞" => target.nodes.push(Node::symbol("∞", r"\infty", SymbolClass::Ordinary)),
                    "-inf" | "-infinity" | "-∞" => {
                        target.nodes.push(Node::char_symbol('-'));
                        target.nodes.push(Node::symbol("∞", r"\infty", SymbolClass::Ordinary));
                    }
                    _ => target.nodes.extend(parse_datenburg_formula_depth(&args[2], next_depth).nodes),
                }
                MathList::from_nodes(vec![
                    Node::BigOp { kind: BigOpKind::Limit, lower: Some(target), upper: None },
                    Node::Delimiter { kind: DelimiterKind::Paren, body: parse_datenburg_formula_depth(&args[0], next_depth) },
                ])
            }
            "integral" | "integrate" => {
                // integral(expr, x) or integral(expr, x, a, b)
                if !matches!(args.len(), 2 | 4) || args.iter().any(String::is_empty) {
                    return MathList::single(Node::Placeholder);
                }
                let body = args
                    .first()
                    .map(|a| parse_datenburg_formula_depth(a, next_depth))
                    .unwrap_or_default();
                let var = args.get(1).map(|s| s.trim()).unwrap_or("x");
                let lower = args.get(2).map(|a| parse_datenburg_formula_depth(a, next_depth));
                let upper = args.get(3).map(|a| parse_datenburg_formula_depth(a, next_depth));
                let mut nodes = vec![Node::BigOp {
                    kind: crate::ast::BigOpKind::Integral,
                    lower,
                    upper,
                }];
                nodes.extend(body.nodes);
                nodes.push(Node::symbol(" ", "\\,", SymbolClass::Ordinary));
                nodes.push(Node::char_symbol('d'));
                nodes.extend(ident_to_mathlist(var).nodes);
                MathList::from_nodes(nodes)
            }
            "sum" | "prod" => {
                // sum(body, var, start, end)
                if args.len() != 4 || args.iter().any(String::is_empty) {
                    return MathList::single(Node::Placeholder);
                }
                let kind = if lower == "sum" {
                    crate::ast::BigOpKind::Sum
                } else {
                    crate::ast::BigOpKind::Prod
                };
                let body = args
                    .first()
                    .map(|a| parse_datenburg_formula_depth(a, next_depth))
                    .unwrap_or_default();
                let var = args.get(1).map(|s| s.trim()).unwrap_or("n");
                let start = args.get(2).map(|s| s.trim()).unwrap_or("1");
                let upper = args.get(3).map(|a| parse_datenburg_formula_depth(a, next_depth));
                let lower_list = parse_datenburg_formula_depth(&format!("{} = {}", var, start), next_depth);
                let mut nodes = vec![Node::BigOp {
                    kind,
                    lower: Some(lower_list),
                    upper,
                }];
                nodes.push(Node::Delimiter { kind: DelimiterKind::Paren, body });
                MathList::from_nodes(nodes)
            }
            _ => {
                let fn_name = match lower.as_str() {
                    "asin" => "arcsin",
                    "acos" => "arccos",
                    "atan" => "arctan",
                    "log10" => "log",
                    _ => name,
                };
                let mut arg_nodes = Vec::new();
                for (i, a) in args.iter().enumerate() {
                    if i > 0 {
                        arg_nodes.push(Node::char_symbol(','));
                    }
                    arg_nodes.extend(parse_datenburg_formula_depth(a, next_depth).nodes);
                }
                // Always preserve function calls (built-in AND user/domain functions like
                // `x_at_y(2)`, `y_at_x(2)`, `atan2(y, x)`) as `Node::Function` so they never
                // degrade into implicit multiplication!
                let mut nodes = vec![Node::function(fn_name)];
                nodes.push(Node::Delimiter {
                    kind: DelimiterKind::Paren,
                    body: MathList::from_nodes(arg_nodes),
                });
                MathList::from_nodes(nodes)
            }
        }
    }

    fn parse_bracket_matrix(&mut self, kind: MatrixKind) -> MathList {
        if self.depth >= MAX_PARSE_DEPTH {
            self.record_error("İfade iç içe derinlik sınırını aştı");
            return MathList::new();
        }
        let next_depth = self.depth + 1;
        self.skip_ws();
        if self.peek() != Some('[') {
            return MathList::new();
        }
        self.bump(); // consume outer `[`
        let mut raw = String::new();
        let mut depth = 1usize;
        while let Some(c) = self.bump() {
            if c == '[' {
                depth += 1;
                raw.push(c);
            } else if c == ']' {
                depth -= 1;
                if depth == 0 {
                    break;
                }
                raw.push(c);
            } else {
                raw.push(c);
            }
        }

        // Split top-level `[...]` rows inside `[[1, 2], [3, 4]]`
        let row_strs = split_top_level(&raw, ',');
        let mut rows: Vec<Vec<MathList>> = Vec::new();
        let is_2d = row_strs.iter().any(|r| r.trim().starts_with('['));

        if is_2d {
            for r in row_strs {
                let rt = r.trim();
                let inner = rt
                    .strip_prefix('[')
                    .and_then(|s| s.strip_suffix(']'))
                    .unwrap_or(rt);
                let cells = split_top_level(inner, ',')
                    .into_iter()
                    .map(|c| parse_datenburg_formula_depth(&c, next_depth))
                    .collect();
                rows.push(cells);
            }
        } else {
            // 1D row vector `[1, 2, 3]`
            let cells = row_strs
                .into_iter()
                .map(|c| parse_datenburg_formula_depth(&c, next_depth))
                .collect();
            rows.push(cells);
        }

        let max_cols = rows.iter().map(|r| r.len()).max().unwrap_or(1).max(1);
        for row in &mut rows {
            while row.len() < max_cols {
                row.push(MathList::new());
            }
        }

        MathList::single(Node::Matrix { kind, rows })
    }
}

fn split_top_level(s: &str, sep: char) -> Vec<String> {
    let mut parts = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    for c in s.chars() {
        match c {
            '(' | '[' | '{' => {
                depth += 1;
                cur.push(c);
            }
            ')' | ']' | '}' => {
                depth = depth.saturating_sub(1);
                cur.push(c);
            }
            ch if ch == sep && depth == 0 => {
                parts.push(cur.trim().to_string());
                cur.clear();
            }
            _ => cur.push(c),
        }
    }
    if !cur.trim().is_empty() {
        parts.push(cur.trim().to_string());
    }
    parts
}

fn unwrap_outer_parens(list: MathList) -> MathList {
    if list.nodes.len() == 1
        && let Node::Delimiter {
            kind: DelimiterKind::Paren,
            body,
        } = &list.nodes[0]
        {
            return body.clone();
        }
    list
}

fn is_unit(node: &Node) -> bool {
    matches!(node, Node::Styled { style: StyleKind::Unit, .. })
}

/// A number literal or a power of one, such as `10^3`: the values a `[unit]` can follow.
fn ends_with_number(nodes: &[Node]) -> bool {
    match nodes.last() {
        Some(Node::Symbol { class: SymbolClass::Number, .. }) => true,
        Some(Node::Script { base, sub: None, .. }) => ends_with_number(&base.nodes),
        _ => false,
    }
}

fn ident_to_mathlist(ident: &str) -> MathList {
    if ident == "inf" {
        return MathList::single(lookup_symbol_node("infty").unwrap());
    }
    if let Some(sym) = lookup_symbol_node(ident) {
        return MathList::single(sym);
    }
    // Convert `Force_max` / `Area_0` / `sigma_x` into proper visual subscript while keeping
    // both head and tail atomic (NEVER splitting `Force` into `F * o * r * c * e`!).
    if let Some((head, tail)) = ident.split_once('_')
        && !head.is_empty() && !tail.is_empty() {
            let base = ident_to_mathlist(head);
            let sub_node = if tail.chars().count() == 1 {
                Node::char_symbol(tail.chars().next().unwrap())
            } else {
                Node::Symbol {
                    display: tail.to_string(),
                    latex: format!("\\mathrm{{{}}}", tail.replace('_', "\\_")),
                    class: SymbolClass::Ordinary,
                }
            };
            return MathList::single(Node::Script {
                base,
                sup: None,
                sub: Some(MathList::single(sub_node)),
            });
        }
    // Keep contiguous multi-character programming identifiers atomic (`Force`, `Area`, `x1`)
    if ident.chars().count() > 1 {
        return MathList::single(Node::Symbol {
            display: ident.to_string(),
            latex: format!("\\mathrm{{{}}}", ident.replace('_', "\\_")),
            class: SymbolClass::Ordinary,
        });
    }
    MathList::from_nodes(ident.chars().map(Node::char_symbol).collect())
}

/// Match a scientific notation number prefix like `1e-3`, `2.5E+6`, `.5e-2`, `6.022e23`.
/// Returns `Some(byte_len)` ONLY when an explicit exponent (`[eE][+-]?[0-9]+`) is present,
/// so plain numbers (`123`) and expressions like `2e` or `2e+x` are unaffected.
fn match_scientific_number_prefix(s: &str) -> Option<usize> {
    let bytes = s.as_bytes();
    let mut i = 0;
    let mut has_digit = false;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        has_digit = true;
        i += 1;
    }
    if i < bytes.len() && bytes[i] == b'.' {
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            has_digit = true;
            i += 1;
        }
    }
    if !has_digit || i >= bytes.len() || (bytes[i] != b'e' && bytes[i] != b'E') {
        return None;
    }
    i += 1; // consume e/E
    if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
        i += 1;
    }
    let exp_start = i;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    if i == exp_start {
        return None;
    }
    Some(i)
}

pub(crate) fn is_callable_latex_command(cmd: &str) -> bool {
    matches!(
        cmd,
        "sech"
            | "csch"
            | "asinh"
            | "acosh"
            | "atanh"
            | "acoth"
            | "asech"
            | "acsch"
            | "arsinh"
            | "arcosh"
            | "artanh"
            | "arcoth"
            | "arsech"
            | "arcsch"
            | "arcsinh"
            | "arccosh"
            | "arctanh"
            | "arccoth"
            | "arcsech"
            | "arccsch"
            | "acot"
            | "asec"
            | "acsc"
            | "arccot"
            | "arcsec"
            | "arccsc"
            | "asin"
            | "acos"
            | "atan"
            | "cbrt"
            | "erf"
            | "erfc"
            | "erfi"
            | "erfinv"
            | "lgamma"
            | "digamma"
            | "Si"
            | "Ci"
            | "Ei"
            | "Ti2"
            | "Cl2"
            | "sn"
            | "cn"
            | "dn"
            | "EllipticF"
            | "EllipticPi"
            | "EllipticE"
            | "li"
            | "Ai"
            | "Bi"
            | "conj"
            | "sign"
            | "sgn"
            | "re"
            | "im"
            | "lambertw"
            | "polar"
            | "rect"
            | "sinc"
            | "heaviside"
            | "unit_step"
            | "step"
            | "dirac"
            | "dirac_delta"
            | "hypot"
            | "atan2"
            | "root"
            | "nthroot"
            | "pow"
            | "beta"
            | "gamma"
    )
}

fn symmetric_delimiter_kind(left: char, right: char) -> Option<DelimiterKind> {
    match (left, right) {
        ('(', ')') => Some(DelimiterKind::Paren),
        ('[', ']') => Some(DelimiterKind::Bracket),
        ('{', '}') => Some(DelimiterKind::Brace),
        ('|', '|') => Some(DelimiterKind::Abs),
        ('‖', '‖') => Some(DelimiterKind::Norm),
        ('⟨', '⟩') => Some(DelimiterKind::Angle),
        ('⌊', '⌋') => Some(DelimiterKind::Floor),
        ('⌈', '⌉') => Some(DelimiterKind::Ceil),
        _ => None,
    }
}

mod extensions;
pub use extensions::*;
