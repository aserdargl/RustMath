use std::borrow::Cow;

use serde::{Deserialize, Serialize};

/// A sequence of math nodes forming an editable horizontal list (slot).
#[derive(Debug, Clone, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct MathList {
    pub nodes: Vec<Node>,
}

impl MathList {
    pub fn new() -> Self {
        Self { nodes: Vec::new() }
    }

    pub fn from_nodes(nodes: Vec<Node>) -> Self {
        Self { nodes }
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    pub fn push(&mut self, node: Node) {
        self.nodes.push(node);
    }

    pub fn single(node: Node) -> Self {
        Self { nodes: vec![node] }
    }

    /// Attach a script on the last digit of a number to the whole number.
    ///
    /// Editors and TeX sources store `10^2` as `1`, `0^2`. That draws correctly, but reading
    /// it literally gives `1 * 0^2`, so anything that needs the meaning of a list calls this first.
    pub fn merge_number_bases(&self) -> Cow<'_, MathList> {
        let splits_number = |pair: &[Node]| is_number(&pair[0]) || is_exponent_mark(&pair[0]);
        let affected = self.nodes.windows(2).any(|pair| {
            splits_number(pair)
                && matches!(&pair[1], Node::Script { base, .. } if is_number_run(&base.nodes))
        }) || self.nodes.windows(3).any(|w| {
            is_exponent_mark(&w[0])
                && is_sign(&w[1])
                && matches!(&w[2], Node::Script { base, .. } if is_number_run(&base.nodes))
        });
        if !affected {
            return Cow::Borrowed(self);
        }
        let mut out: Vec<Node> = Vec::with_capacity(self.nodes.len());
        for node in &self.nodes {
            let Node::Script { base, sup, sub } = node else {
                out.push(node.clone());
                continue;
            };
            if !is_number_run(&base.nodes) {
                out.push(node.clone());
                continue;
            }
            let mut start = out.len();
            while start > 0 && is_number(&out[start - 1]) {
                start -= 1;
            }
            // `2e10^2` is read as scientific notation everywhere else, so keep it together.
            let mut mark = start;
            if mark > 0 && is_sign(&out[mark - 1]) {
                mark -= 1;
            }
            if mark > 1 && is_exponent_mark(&out[mark - 1]) && is_number(&out[mark - 2]) {
                start = mark - 1;
                while start > 0 && is_number(&out[start - 1]) {
                    start -= 1;
                }
            }
            let mut digits = out.split_off(start);
            digits.extend(base.nodes.iter().cloned());
            out.push(Node::Script {
                base: MathList::from_nodes(digits),
                sup: sup.clone(),
                sub: sub.clone(),
            });
        }
        Cow::Owned(MathList::from_nodes(out))
    }
}

fn is_number(node: &Node) -> bool {
    matches!(node, Node::Symbol { class: SymbolClass::Number, .. })
}

fn is_number_run(nodes: &[Node]) -> bool {
    !nodes.is_empty() && nodes.iter().all(is_number)
}

fn is_exponent_mark(node: &Node) -> bool {
    matches!(node, Node::Symbol { display, class: SymbolClass::Ordinary, .. } if display == "e" || display == "E")
}

fn is_sign(node: &Node) -> bool {
    matches!(node, Node::Symbol { display, .. } if matches!(display.as_str(), "+" | "-" | "−"))
}

/// Visual fraction style.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FractionKind {
    Standard,
    Display,
    Text,
    Binomial,
}

/// Large operator kinds (with optional lower/upper limits).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BigOpKind {
    Sum,
    Prod,
    Coprod,
    Integral,
    DoubleIntegral,
    TripleIntegral,
    ContourIntegral,
    Limit,
    BigCup,
    BigCap,
    BigOplus,
    BigOtimes,
    XRightArrow,
    XLeftArrow,
}

impl BigOpKind {
    pub fn symbol(&self) -> &'static str {
        match self {
            BigOpKind::Sum => "∑",
            BigOpKind::Prod => "∏",
            BigOpKind::Coprod => "∐",
            BigOpKind::Integral => "∫",
            BigOpKind::DoubleIntegral => "∬",
            BigOpKind::TripleIntegral => "∭",
            BigOpKind::ContourIntegral => "∮",
            BigOpKind::Limit => "lim",
            BigOpKind::BigCup => "⋃",
            BigOpKind::BigCap => "⋂",
            BigOpKind::BigOplus => "⨁",
            BigOpKind::BigOtimes => "⨂",
            BigOpKind::XRightArrow => "→",
            BigOpKind::XLeftArrow => "←",
        }
    }

    pub fn latex(&self) -> &'static str {
        match self {
            BigOpKind::Sum => "\\sum",
            BigOpKind::Prod => "\\prod",
            BigOpKind::Coprod => "\\coprod",
            BigOpKind::Integral => "\\int",
            BigOpKind::DoubleIntegral => "\\iint",
            BigOpKind::TripleIntegral => "\\iiint",
            BigOpKind::ContourIntegral => "\\oint",
            BigOpKind::Limit => "\\lim",
            BigOpKind::BigCup => "\\bigcup",
            BigOpKind::BigCap => "\\bigcap",
            BigOpKind::BigOplus => "\\bigoplus",
            BigOpKind::BigOtimes => "\\bigotimes",
            BigOpKind::XRightArrow => "\\xrightarrow",
            BigOpKind::XLeftArrow => "\\xleftarrow",
        }
    }

    pub fn typst(&self) -> &'static str {
        match self {
            BigOpKind::Sum => "sum",
            BigOpKind::Prod => "product",
            BigOpKind::Coprod => "product.co",
            BigOpKind::Integral => "integral",
            BigOpKind::DoubleIntegral => "integral.double",
            BigOpKind::TripleIntegral => "integral.triple",
            BigOpKind::ContourIntegral => "integral.cont",
            BigOpKind::Limit => "lim",
            BigOpKind::BigCup => "union.big",
            BigOpKind::BigCap => "sect.big",
            BigOpKind::BigOplus => "plus.circle.big",
            BigOpKind::BigOtimes => "times.circle.big",
            BigOpKind::XRightArrow => "arrow.r",
            BigOpKind::XLeftArrow => "arrow.l",
        }
    }

    pub fn is_extensible_arrow(&self) -> bool {
        matches!(self, BigOpKind::XRightArrow | BigOpKind::XLeftArrow)
    }

    pub fn is_integral(&self) -> bool {
        matches!(
            self,
            BigOpKind::Integral
                | BigOpKind::DoubleIntegral
                | BigOpKind::TripleIntegral
                | BigOpKind::ContourIntegral
        )
    }

    pub fn is_text_op(&self) -> bool {
        matches!(self, BigOpKind::Limit)
    }
}

/// Stretchy paired delimiter styles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DelimiterKind {
    Paren,      // ( ... )
    Bracket,    // [ ... ]
    Brace,      // { ... }
    Abs,        // | ... |
    Norm,       // || ... ||
    Angle,      // ⟨ ... ⟩
    Floor,      // ⌊ ... ⌋
    Ceil,       // ⌈ ... ⌉
}

impl DelimiterKind {
    pub fn left_char(&self) -> &'static str {
        match self {
            DelimiterKind::Paren => "(",
            DelimiterKind::Bracket => "[",
            DelimiterKind::Brace => "{",
            DelimiterKind::Abs => "|",
            DelimiterKind::Norm => "‖",
            DelimiterKind::Angle => "⟨",
            DelimiterKind::Floor => "⌊",
            DelimiterKind::Ceil => "⌈",
        }
    }

    pub fn right_char(&self) -> &'static str {
        match self {
            DelimiterKind::Paren => ")",
            DelimiterKind::Bracket => "]",
            DelimiterKind::Brace => "}",
            DelimiterKind::Abs => "|",
            DelimiterKind::Norm => "‖",
            DelimiterKind::Angle => "⟩",
            DelimiterKind::Floor => "⌋",
            DelimiterKind::Ceil => "⌉",
        }
    }

    pub fn latex_pair(&self) -> (&'static str, &'static str) {
        match self {
            DelimiterKind::Paren => ("\\left(", "\\right)"),
            DelimiterKind::Bracket => ("\\left[", "\\right]"),
            DelimiterKind::Brace => ("\\left\\{", "\\right\\}"),
            DelimiterKind::Abs => ("\\left|", "\\right|"),
            DelimiterKind::Norm => ("\\left\\|", "\\right\\|"),
            DelimiterKind::Angle => ("\\left\\langle", "\\right\\rangle"),
            DelimiterKind::Floor => ("\\left\\lfloor", "\\right\\rfloor"),
            DelimiterKind::Ceil => ("\\left\\lceil", "\\right\\rceil"),
        }
    }
}

/// Matrix / multi-row environment kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MatrixKind {
    Plain,       // matrix
    Paren,       // pmatrix
    Bracket,     // bmatrix
    Brace,       // Bmatrix
    Pipe,        // vmatrix (determinant)
    DoublePipe,  // Vmatrix
    Cases,       // cases
    Aligned,     // aligned (unnumbered, inline)
    Align,       // align (numbered multi-line equations)
    AlignStar,   // align* (unnumbered multi-line equations)
    Gather,      // gather (centered numbered multi-line equations)
    GatherStar,  // gather* (centered unnumbered multi-line equations)
    Substack,    // \substack{a \\ b} compact multi-line stacked script
    SmallMatrix, // \begin{smallmatrix} compact inline matrix
    Augmented,   // \begin{array}{cc|c} augmented matrix with vertical bar before last column
}

impl MatrixKind {
    pub fn latex_env(&self) -> &'static str {
        match self {
            MatrixKind::Plain => "matrix",
            MatrixKind::Paren => "pmatrix",
            MatrixKind::Bracket => "bmatrix",
            MatrixKind::Brace => "Bmatrix",
            MatrixKind::Pipe => "vmatrix",
            MatrixKind::DoublePipe => "Vmatrix",
            MatrixKind::Cases => "cases",
            MatrixKind::Aligned => "aligned",
            MatrixKind::Align => "align",
            MatrixKind::AlignStar => "align*",
            MatrixKind::Gather => "gather",
            MatrixKind::GatherStar => "gather*",
            MatrixKind::Substack => "substack",
            MatrixKind::SmallMatrix => "smallmatrix",
            MatrixKind::Augmented => "array",
        }
    }

    pub fn delimiters(&self) -> (Option<DelimiterKind>, Option<DelimiterKind>) {
        match self {
            MatrixKind::Plain
            | MatrixKind::Aligned
            | MatrixKind::Align
            | MatrixKind::AlignStar
            | MatrixKind::Gather
            | MatrixKind::GatherStar
            | MatrixKind::Substack
            | MatrixKind::SmallMatrix => (None, None),
            MatrixKind::Paren | MatrixKind::Augmented => {
                (Some(DelimiterKind::Paren), Some(DelimiterKind::Paren))
            }
            MatrixKind::Bracket => (Some(DelimiterKind::Bracket), Some(DelimiterKind::Bracket)),
            MatrixKind::Brace => (Some(DelimiterKind::Brace), Some(DelimiterKind::Brace)),
            MatrixKind::Pipe => (Some(DelimiterKind::Abs), Some(DelimiterKind::Abs)),
            MatrixKind::DoublePipe => (Some(DelimiterKind::Norm), Some(DelimiterKind::Norm)),
            MatrixKind::Cases => (Some(DelimiterKind::Brace), None),
        }
    }

    pub fn is_multiline_env(&self) -> bool {
        matches!(
            self,
            MatrixKind::Aligned
                | MatrixKind::Align
                | MatrixKind::AlignStar
                | MatrixKind::Gather
                | MatrixKind::GatherStar
        )
    }

    pub fn is_numbered(&self) -> bool {
        matches!(self, MatrixKind::Align | MatrixKind::Gather)
    }

    pub fn is_aligned_columns(&self) -> bool {
        matches!(
            self,
            MatrixKind::Aligned | MatrixKind::Align | MatrixKind::AlignStar
        )
    }

    pub fn is_gathered(&self) -> bool {
        matches!(self, MatrixKind::Gather | MatrixKind::GatherStar)
    }
}

/// Mathematical accent / decoration over or under an expression.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AccentKind {
    Hat,
    Bar,
    Vec,
    Dot,
    Ddot,
    Tilde,
    Overline,
    Underline,
    Overbrace,
    Underbrace,
}

impl AccentKind {
    pub fn latex(&self) -> &'static str {
        match self {
            AccentKind::Hat => "\\hat",
            AccentKind::Bar => "\\bar",
            AccentKind::Vec => "\\vec",
            AccentKind::Dot => "\\dot",
            AccentKind::Ddot => "\\ddot",
            AccentKind::Tilde => "\\tilde",
            AccentKind::Overline => "\\overline",
            AccentKind::Underline => "\\underline",
            AccentKind::Overbrace => "\\overbrace",
            AccentKind::Underbrace => "\\underbrace",
        }
    }

    pub fn typst(&self) -> &'static str {
        match self {
            AccentKind::Hat => "hat",
            AccentKind::Bar => "macron",
            AccentKind::Vec => "arrow",
            AccentKind::Dot => "dot",
            AccentKind::Ddot => "dot.double",
            AccentKind::Tilde => "tilde",
            AccentKind::Overline => "overline",
            AccentKind::Underline => "underline",
            AccentKind::Overbrace => "overbrace",
            AccentKind::Underbrace => "underbrace",
        }
    }
}

/// Font / visual style wrapper.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum StyleKind {
    Bold,          // \mathbf
    Blackboard,    // \mathbb
    Calligraphic,  // \mathcal
    Fraktur,       // \mathfrak
    SansSerif,     // \mathsf
    Monospace,     // \mathtt
    Roman,         // \mathrm
    Text,          // \text
    Unit,          // \unit{...}: the only place where letters are units
    Boxed,                         // \boxed{...}
    Cancel,                        // \cancel{...}
    Phantom,                       // \phantom{...}
    Color(String),                 // \textcolor{...}
    ColorBox(String),              // \colorbox{bg}{...} highlighted math box
    Space(i16),                    // Explicit math spacing in mu units (\, = 3, \! = -3, \quad = 18)
    CustomDelim(char, char),       // Asymmetric stretchy delimiter pair (\left. ... \right|, \left[ ... \right))
    SizedDelim(u8, char),          // Manual delimiter size (\big=1, \Big=2, \bigg=3, \Bigg=4)
    MiddleDelim(char),             // Auto-sizing \middle| inside a delimiter group
    Overset(Box<MathList>),        // \overset{top}{body} / \stackrel{top}{body}
    Underset(Box<MathList>),       // \underset{bot}{body}
    EquationTag,                   // \tag{...} custom equation number/label
    NoTag,                         // \notag / \nonumber suppresses numbering on a row
}

/// Atom class (following TeX spacing categories).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SymbolClass {
    Ordinary, // x, y, α, ∞
    Number,   // 0-9, .
    Binary,   // +, -, ×, ·, ±
    Relation, // =, <, >, ≤, ≥, ≠, ≈, ∈, →
    Punct,    // , ; :
    Open,
    Close,
}

/// Core structural AST node inside a `MathList`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum Node {
    /// A single mathematical symbol, digit, Greek letter, or operator.
    Symbol {
        display: String,
        latex: String,
        class: SymbolClass,
    },
    /// Named upright math function like `\sin`, `\cos`, `\ln`, `\det`.
    Function {
        name: String,
    },
    /// Fraction or binomial coefficient: numerator / denominator.
    Fraction {
        num: MathList,
        den: MathList,
        kind: FractionKind,
    },
    /// Square root or n-th root: `\sqrt[index]{radicand}`.
    Radical {
        radicand: MathList,
        index: Option<MathList>,
    },
    /// Base expression with superscript and/or subscript.
    /// If `base` is empty, it attaches visually to the preceding atom.
    Script {
        base: MathList,
        sup: Option<MathList>,
        sub: Option<MathList>,
    },
    /// Large operator (`\sum`, `\int`, `\lim`, ...) with optional lower/upper limits.
    BigOp {
        kind: BigOpKind,
        lower: Option<MathList>,
        upper: Option<MathList>,
    },
    /// Auto-sizing paired delimiters `( ... )`, `[ ... ]`, `| ... |`, etc.
    Delimiter {
        kind: DelimiterKind,
        body: MathList,
    },
    /// Matrix, determinant, piecewise cases, or aligned equations.
    Matrix {
        kind: MatrixKind,
        rows: Vec<Vec<MathList>>,
    },
    /// Accent or bar/brace decoration over/under a sub-expression.
    Accent {
        kind: AccentKind,
        body: MathList,
    },
    /// Styled sub-expression (`\mathbf`, `\mathbb`, `\text`, `\textcolor`).
    Styled {
        style: StyleKind,
        body: MathList,
    },
    /// Explicit visual placeholder box `\square` for templates.
    Placeholder,
}

/// Identifies a child `MathList` slot inside a `Node`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SlotId {
    Num,
    Den,
    Radicand,
    Index,
    Base,
    Sup,
    Sub,
    Lower,
    Upper,
    Body,
    Cell(usize, usize),
}

impl Node {
    pub fn symbol(display: impl Into<String>, latex: impl Into<String>, class: SymbolClass) -> Self {
        Node::Symbol {
            display: display.into(),
            latex: latex.into(),
            class,
        }
    }

    pub fn char_symbol(c: char) -> Self {
        let s = c.to_string();
        let class = match c {
            '0'..='9' | '.' => SymbolClass::Number,
            '+' | '-' | '*' | '×' | '·' | '÷' | '±' | '∓' => SymbolClass::Binary,
            '=' | '<' | '>' | '≤' | '≥' | '≠' | '≈' | '≡' | '∼' | '∝' | '→' | '←' | '↔' | '⇒'
            | '⇔' | '∈' | '∉' | '⊂' | '⊆' | '⊃' | '⊇' => SymbolClass::Relation,
            ',' | ';' | ':' => SymbolClass::Punct,
            '(' | '[' | '{' => SymbolClass::Open,
            ')' | ']' | '}' => SymbolClass::Close,
            _ => SymbolClass::Ordinary,
        };
        let latex = match c {
            '−' => "-".to_string(),
            '*' => "\\cdot".to_string(),
            _ => s.clone(),
        };
        let display = match c {
            '-' => "−".to_string(),
            '*' => "·".to_string(),
            _ => s,
        };
        Node::Symbol {
            display,
            latex,
            class,
        }
    }

    pub fn function(name: impl Into<String>) -> Self {
        Node::Function { name: name.into() }
    }

    /// Returns ordered child slots of this node for navigation (left-to-right reading order).
    pub fn slots(&self) -> Vec<SlotId> {
        match self {
            Node::Fraction { .. } => vec![SlotId::Num, SlotId::Den],
            Node::Radical { index, .. } => {
                if index.is_some() {
                    vec![SlotId::Index, SlotId::Radicand]
                } else {
                    vec![SlotId::Radicand]
                }
            }
            Node::Script { base, sub, sup } => {
                let mut v = Vec::new();
                if !base.is_empty() {
                    v.push(SlotId::Base);
                }
                if sub.is_some() {
                    v.push(SlotId::Sub);
                }
                if sup.is_some() {
                    v.push(SlotId::Sup);
                }
                v
            }
            Node::BigOp { lower, upper, .. } => {
                let mut v = Vec::new();
                if lower.is_some() {
                    v.push(SlotId::Lower);
                }
                if upper.is_some() {
                    v.push(SlotId::Upper);
                }
                v
            }
            Node::Delimiter { .. } | Node::Accent { .. } | Node::Styled { .. } => {
                vec![SlotId::Body]
            }
            Node::Matrix { rows, .. } => {
                let mut v = Vec::new();
                for (r, row) in rows.iter().enumerate() {
                    for c in 0..row.len() {
                        v.push(SlotId::Cell(r, c));
                    }
                }
                v
            }
            Node::Symbol { .. } | Node::Function { .. } | Node::Placeholder => Vec::new(),
        }
    }

    pub fn slot(&self, id: SlotId) -> Option<&MathList> {
        match (self, id) {
            (Node::Fraction { num, .. }, SlotId::Num) => Some(num),
            (Node::Fraction { den, .. }, SlotId::Den) => Some(den),
            (Node::Radical { radicand, .. }, SlotId::Radicand) => Some(radicand),
            (Node::Radical { index: Some(idx), .. }, SlotId::Index) => Some(idx),
            (Node::Script { base, .. }, SlotId::Base) => Some(base),
            (Node::Script { sup: Some(s), .. }, SlotId::Sup) => Some(s),
            (Node::Script { sub: Some(s), .. }, SlotId::Sub) => Some(s),
            (Node::BigOp { lower: Some(l), .. }, SlotId::Lower) => Some(l),
            (Node::BigOp { upper: Some(u), .. }, SlotId::Upper) => Some(u),
            (Node::Delimiter { body, .. }, SlotId::Body)
            | (Node::Accent { body, .. }, SlotId::Body)
            | (Node::Styled { body, .. }, SlotId::Body) => Some(body),
            (Node::Matrix { rows, .. }, SlotId::Cell(r, c)) => rows.get(r).and_then(|row| row.get(c)),
            _ => None,
        }
    }

    pub fn slot_mut(&mut self, id: SlotId) -> Option<&mut MathList> {
        match (self, id) {
            (Node::Fraction { num, .. }, SlotId::Num) => Some(num),
            (Node::Fraction { den, .. }, SlotId::Den) => Some(den),
            (Node::Radical { radicand, .. }, SlotId::Radicand) => Some(radicand),
            (Node::Radical { index: Some(idx), .. }, SlotId::Index) => Some(idx),
            (Node::Script { base, .. }, SlotId::Base) => Some(base),
            (Node::Script { sup: Some(s), .. }, SlotId::Sup) => Some(s),
            (Node::Script { sub: Some(s), .. }, SlotId::Sub) => Some(s),
            (Node::BigOp { lower: Some(l), .. }, SlotId::Lower) => Some(l),
            (Node::BigOp { upper: Some(u), .. }, SlotId::Upper) => Some(u),
            (Node::Delimiter { body, .. }, SlotId::Body)
            | (Node::Accent { body, .. }, SlotId::Body)
            | (Node::Styled { body, .. }, SlotId::Body) => Some(body),
            (Node::Matrix { rows, .. }, SlotId::Cell(r, c)) => {
                rows.get_mut(r).and_then(|row| row.get_mut(c))
            }
            _ => None,
        }
    }

    pub fn has_children(&self) -> bool {
        !self.slots().is_empty()
    }
}
