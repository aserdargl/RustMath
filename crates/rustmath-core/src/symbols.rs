use crate::ast::{
    AccentKind, BigOpKind, DelimiterKind, FractionKind, MathList, MatrixKind, Node, StyleKind,
    SymbolClass,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CommandCategory {
    Greek,
    Operator,
    Relation,
    LogicSet,
    Arrow,
    Function,
    Structure,
    Calculus,
    Matrix,
    Accent,
    Style,
    Constant,
}

#[derive(Debug, Clone)]
pub struct LatexCommand {
    pub name: &'static str,
    pub display: &'static str,
    pub description: &'static str,
    pub category: CommandCategory,
}

/// Complete catalog of supported LaTeX commands for autocomplete, toolbar, and parsing.
pub fn all_commands() -> &'static [LatexCommand] {
    &[
        // Structures
        LatexCommand { name: "frac", display: "a/b", description: "Kesir (Fraction)", category: CommandCategory::Structure },
        LatexCommand { name: "dfrac", display: "a/b", description: "Büyük kesir (Display fraction)", category: CommandCategory::Structure },
        LatexCommand { name: "binom", display: "(n k)", description: "Binom katsayısı", category: CommandCategory::Structure },
        LatexCommand { name: "sqrt", display: "√x", description: "Karekök", category: CommandCategory::Structure },
        LatexCommand { name: "nthroot", display: "ⁿ√x", description: "n. dereceden kök", category: CommandCategory::Structure },
        LatexCommand { name: "abs", display: "|x|", description: "Mutlak değer", category: CommandCategory::Structure },
        LatexCommand { name: "norm", display: "‖x‖", description: "Norm", category: CommandCategory::Structure },
        LatexCommand { name: "floor", display: "⌊x⌋", description: "Taban fonksiyonu", category: CommandCategory::Structure },
        LatexCommand { name: "ceil", display: "⌈x⌉", description: "Tavan fonksiyonu", category: CommandCategory::Structure },
        LatexCommand { name: "langle", display: "⟨x⟩", description: "İç çarpım / açı parantezi", category: CommandCategory::Structure },
        // Calculus
        LatexCommand { name: "int", display: "∫", description: "İntegral", category: CommandCategory::Calculus },
        LatexCommand { name: "iint", display: "∬", description: "Çift katlı integral", category: CommandCategory::Calculus },
        LatexCommand { name: "iiint", display: "∭", description: "Üç katlı integral", category: CommandCategory::Calculus },
        LatexCommand { name: "oint", display: "∮", description: "Kapalı eğri integrali", category: CommandCategory::Calculus },
        LatexCommand { name: "sum", display: "∑", description: "Toplam sembolü", category: CommandCategory::Calculus },
        LatexCommand { name: "prod", display: "∏", description: "Çarpım sembolü", category: CommandCategory::Calculus },
        LatexCommand { name: "lim", display: "lim", description: "Limit", category: CommandCategory::Calculus },
        LatexCommand { name: "partial", display: "∂", description: "Kısmi türev", category: CommandCategory::Calculus },
        LatexCommand { name: "nabla", display: "∇", description: "Nabla / Gradyan", category: CommandCategory::Calculus },
        LatexCommand { name: "infty", display: "∞", description: "Sonsuz", category: CommandCategory::Calculus },
        LatexCommand { name: "bigcup", display: "⋃", description: "Büyük birleşim", category: CommandCategory::Calculus },
        LatexCommand { name: "bigcap", display: "⋂", description: "Büyük kesişim", category: CommandCategory::Calculus },
        // Matrices
        LatexCommand { name: "pmatrix", display: "(M)", description: "Parantezli matris (2×2)", category: CommandCategory::Matrix },
        LatexCommand { name: "bmatrix", display: "[M]", description: "Köşeli parantezli matris (2×2)", category: CommandCategory::Matrix },
        LatexCommand { name: "vmatrix", display: "|M|", description: "Determinant (2×2)", category: CommandCategory::Matrix },
        LatexCommand { name: "Bmatrix", display: "{M}", description: "Süslü parantezli matris", category: CommandCategory::Matrix },
        LatexCommand { name: "cases", display: "{...", description: "Parçalı fonksiyon", category: CommandCategory::Matrix },
        LatexCommand { name: "aligned", display: "≡", description: "Hizalanmış denklem sistemi", category: CommandCategory::Matrix },
        // Accents
        LatexCommand { name: "hat", display: "x̂", description: "Şapka (Hat)", category: CommandCategory::Accent },
        LatexCommand { name: "vec", display: "x⃗", description: "Vektör oku", category: CommandCategory::Accent },
        LatexCommand { name: "bar", display: "x̄", description: "Ortalama çizgisi (Bar)", category: CommandCategory::Accent },
        LatexCommand { name: "dot", display: "ẋ", description: "Tek nokta türev", category: CommandCategory::Accent },
        LatexCommand { name: "ddot", display: "ẍ", description: "Çift nokta türev", category: CommandCategory::Accent },
        LatexCommand { name: "tilde", display: "x̃", description: "Tilde", category: CommandCategory::Accent },
        LatexCommand { name: "overline", display: "x̅", description: "Üst çizgi", category: CommandCategory::Accent },
        LatexCommand { name: "underline", display: "x̲", description: "Alt çizgi", category: CommandCategory::Accent },
        LatexCommand { name: "overbrace", display: "⏞", description: "Üst süslü parantez", category: CommandCategory::Accent },
        LatexCommand { name: "underbrace", display: "⏟", description: "Alt süslü parantez", category: CommandCategory::Accent },
        // Styles & Decorations
        LatexCommand { name: "mathbf", display: "𝐱", description: "Kalın (Bold)", category: CommandCategory::Style },
        LatexCommand { name: "mathbb", display: "ℝ", description: "Blackboard (Sayı kümeleri)", category: CommandCategory::Style },
        LatexCommand { name: "mathcal", display: "ℒ", description: "Kaligrafik", category: CommandCategory::Style },
        LatexCommand { name: "mathfrak", display: "𝔤", description: "Fraktur (Lie cebiri)", category: CommandCategory::Style },
        LatexCommand { name: "mathsf", display: "𝖳", description: "Sans-serif (Tensör)", category: CommandCategory::Style },
        LatexCommand { name: "mathtt", display: "𝚝", description: "Monospace (Kod)", category: CommandCategory::Style },
        LatexCommand { name: "mathrm", display: "x", description: "Dik yazı (Roman)", category: CommandCategory::Style },
        LatexCommand { name: "text", display: "Abc", description: "Metin modu", category: CommandCategory::Style },
        LatexCommand { name: "boxed", display: "☐", description: "Çerçeveli kutu (Boxed)", category: CommandCategory::Style },
        LatexCommand { name: "cancel", display: "x̸", description: "Üstü çizili sadeleştirme", category: CommandCategory::Style },
        LatexCommand { name: "colorbox", display: "▓", description: "Renkli arka plan vurgusu", category: CommandCategory::Style },
        LatexCommand { name: "phantom", display: "␣", description: "Görünmez yer tutucu", category: CommandCategory::Style },
        LatexCommand { name: "xrightarrow", display: "⟶", description: "Etiketli uzayan sağa ok", category: CommandCategory::Arrow },
        LatexCommand { name: "xleftarrow", display: "⟵", description: "Etiketli uzayan sola ok", category: CommandCategory::Arrow },
        LatexCommand { name: "overset", display: "a/b", description: "Üst etiket (Overset)", category: CommandCategory::Structure },
        LatexCommand { name: "underset", display: "a\\b", description: "Alt etiket (Underset)", category: CommandCategory::Structure },
        LatexCommand { name: "substack", display: "⋮", description: "Çok satırlı alt indis", category: CommandCategory::Structure },
        LatexCommand { name: "prescript", display: "ⁿx", description: "Sol üst/alt indis (İzotop/Tensör)", category: CommandCategory::Structure },
        LatexCommand { name: "ce", display: "H₂O", description: "Kimyasal formül/reaksiyon", category: CommandCategory::Structure },
        LatexCommand { name: "unit", display: "[kN]", description: "Birim kutusu", category: CommandCategory::Structure },
        LatexCommand { name: "SI", display: "m/s", description: "SI fiziksel birim", category: CommandCategory::Structure },
        // Functions
        LatexCommand { name: "sin", display: "sin", description: "Sinüs", category: CommandCategory::Function },
        LatexCommand { name: "cos", display: "cos", description: "Kosinüs", category: CommandCategory::Function },
        LatexCommand { name: "tan", display: "tan", description: "Tanjant", category: CommandCategory::Function },
        LatexCommand { name: "cot", display: "cot", description: "Kotanjant", category: CommandCategory::Function },
        LatexCommand { name: "sec", display: "sec", description: "Sekant", category: CommandCategory::Function },
        LatexCommand { name: "csc", display: "csc", description: "Kosekant", category: CommandCategory::Function },
        LatexCommand { name: "arcsin", display: "arcsin", description: "Arksinüs", category: CommandCategory::Function },
        LatexCommand { name: "arccos", display: "arccos", description: "Arkkosinüs", category: CommandCategory::Function },
        LatexCommand { name: "arctan", display: "arctan", description: "Arktanjant", category: CommandCategory::Function },
        LatexCommand { name: "sinh", display: "sinh", description: "Hiperbolik sinüs", category: CommandCategory::Function },
        LatexCommand { name: "cosh", display: "cosh", description: "Hiperbolik kosinüs", category: CommandCategory::Function },
        LatexCommand { name: "tanh", display: "tanh", description: "Hiperbolik tanjant", category: CommandCategory::Function },
        LatexCommand { name: "ln", display: "ln", description: "Doğal logaritma", category: CommandCategory::Function },
        LatexCommand { name: "log", display: "log", description: "Logaritma", category: CommandCategory::Function },
        LatexCommand { name: "exp", display: "exp", description: "Üstel fonksiyon", category: CommandCategory::Function },
        LatexCommand { name: "det", display: "det", description: "Determinant", category: CommandCategory::Function },
        LatexCommand { name: "gcd", display: "gcd", description: "EBOB", category: CommandCategory::Function },
        LatexCommand { name: "max", display: "max", description: "Maksimum", category: CommandCategory::Function },
        LatexCommand { name: "min", display: "min", description: "Minimum", category: CommandCategory::Function },
        LatexCommand { name: "sup", display: "sup", description: "Supremum", category: CommandCategory::Function },
        LatexCommand { name: "inf", display: "inf", description: "İnfimum", category: CommandCategory::Function },
        LatexCommand { name: "arg", display: "arg", description: "Argüman", category: CommandCategory::Function },
        LatexCommand { name: "deg", display: "deg", description: "Derece", category: CommandCategory::Function },
        LatexCommand { name: "dim", display: "dim", description: "Boyut", category: CommandCategory::Function },
        LatexCommand { name: "ker", display: "ker", description: "Çekirdek (Kernel)", category: CommandCategory::Function },
        // Greek lowercase
        LatexCommand { name: "alpha", display: "α", description: "Alfa", category: CommandCategory::Greek },
        LatexCommand { name: "beta", display: "β", description: "Beta", category: CommandCategory::Greek },
        LatexCommand { name: "gamma", display: "γ", description: "Gama", category: CommandCategory::Greek },
        LatexCommand { name: "delta", display: "δ", description: "Delta", category: CommandCategory::Greek },
        LatexCommand { name: "epsilon", display: "ε", description: "Epsilon", category: CommandCategory::Greek },
        LatexCommand { name: "varepsilon", display: "ε", description: "Varyant epsilon", category: CommandCategory::Greek },
        LatexCommand { name: "zeta", display: "ζ", description: "Zeta", category: CommandCategory::Greek },
        LatexCommand { name: "eta", display: "η", description: "Eta", category: CommandCategory::Greek },
        LatexCommand { name: "theta", display: "θ", description: "Teta", category: CommandCategory::Greek },
        LatexCommand { name: "vartheta", display: "ϑ", description: "Varyant teta", category: CommandCategory::Greek },
        LatexCommand { name: "iota", display: "ι", description: "İota", category: CommandCategory::Greek },
        LatexCommand { name: "kappa", display: "κ", description: "Kapa", category: CommandCategory::Greek },
        LatexCommand { name: "lambda", display: "λ", description: "Lambda", category: CommandCategory::Greek },
        LatexCommand { name: "mu", display: "μ", description: "Mü", category: CommandCategory::Greek },
        LatexCommand { name: "nu", display: "ν", description: "Nü (Poisson oranı)", category: CommandCategory::Greek },
        LatexCommand { name: "xi", display: "ξ", description: "Ksi", category: CommandCategory::Greek },
        LatexCommand { name: "pi", display: "π", description: "Pi", category: CommandCategory::Greek },
        LatexCommand { name: "rho", display: "ρ", description: "Ro", category: CommandCategory::Greek },
        LatexCommand { name: "sigma", display: "σ", description: "Sigma", category: CommandCategory::Greek },
        LatexCommand { name: "tau", display: "τ", description: "Tau", category: CommandCategory::Greek },
        LatexCommand { name: "upsilon", display: "υ", description: "Upsilon", category: CommandCategory::Greek },
        LatexCommand { name: "phi", display: "φ", description: "Fi", category: CommandCategory::Greek },
        LatexCommand { name: "varphi", display: "ϕ", description: "Varyant fi", category: CommandCategory::Greek },
        LatexCommand { name: "chi", display: "χ", description: "Ki", category: CommandCategory::Greek },
        LatexCommand { name: "psi", display: "ψ", description: "Psi", category: CommandCategory::Greek },
        LatexCommand { name: "omega", display: "ω", description: "Omega", category: CommandCategory::Greek },
        // Greek uppercase
        LatexCommand { name: "Gamma", display: "Γ", description: "Büyük Gama", category: CommandCategory::Greek },
        LatexCommand { name: "Delta", display: "Δ", description: "Büyük Delta", category: CommandCategory::Greek },
        LatexCommand { name: "Theta", display: "Θ", description: "Büyük Teta", category: CommandCategory::Greek },
        LatexCommand { name: "Lambda", display: "Λ", description: "Büyük Lambda", category: CommandCategory::Greek },
        LatexCommand { name: "Xi", display: "Ξ", description: "Büyük Ksi", category: CommandCategory::Greek },
        LatexCommand { name: "Pi", display: "Π", description: "Büyük Pi", category: CommandCategory::Greek },
        LatexCommand { name: "Sigma", display: "Σ", description: "Büyük Sigma", category: CommandCategory::Greek },
        LatexCommand { name: "Phi", display: "Φ", description: "Büyük Fi", category: CommandCategory::Greek },
        LatexCommand { name: "Psi", display: "Ψ", description: "Büyük Psi", category: CommandCategory::Greek },
        LatexCommand { name: "Omega", display: "Ω", description: "Büyük Omega", category: CommandCategory::Greek },
        // Operators
        LatexCommand { name: "pm", display: "±", description: "Artı-eksi", category: CommandCategory::Operator },
        LatexCommand { name: "mp", display: "∓", description: "Eksi-artı", category: CommandCategory::Operator },
        LatexCommand { name: "times", display: "×", description: "Çarpı", category: CommandCategory::Operator },
        LatexCommand { name: "cdot", display: "·", description: "Nokta çarpımı", category: CommandCategory::Operator },
        LatexCommand { name: "div", display: "÷", description: "Bölü", category: CommandCategory::Operator },
        LatexCommand { name: "circ", display: "∘", description: "Bileşke", category: CommandCategory::Operator },
        LatexCommand { name: "oplus", display: "⊕", description: "Direkt toplam / XOR", category: CommandCategory::Operator },
        LatexCommand { name: "otimes", display: "⊗", description: "Tensör çarpımı", category: CommandCategory::Operator },
        LatexCommand { name: "ast", display: "∗", description: "Konvolüsyon / yıldız", category: CommandCategory::Operator },
        LatexCommand { name: "star", display: "⋆", description: "Yıldız", category: CommandCategory::Operator },
        // Relations
        LatexCommand { name: "le", display: "≤", description: "Küçük eşit", category: CommandCategory::Relation },
        LatexCommand { name: "leq", display: "≤", description: "Küçük eşit", category: CommandCategory::Relation },
        LatexCommand { name: "ge", display: "≥", description: "Büyük eşit", category: CommandCategory::Relation },
        LatexCommand { name: "geq", display: "≥", description: "Büyük eşit", category: CommandCategory::Relation },
        LatexCommand { name: "ne", display: "≠", description: "Eşit değil", category: CommandCategory::Relation },
        LatexCommand { name: "neq", display: "≠", description: "Eşit değil", category: CommandCategory::Relation },
        LatexCommand { name: "approx", display: "≈", description: "Yaklaşık eşit", category: CommandCategory::Relation },
        LatexCommand { name: "equiv", display: "≡", description: "Denk", category: CommandCategory::Relation },
        LatexCommand { name: "sim", display: "∼", description: "Benzer / dağılım", category: CommandCategory::Relation },
        LatexCommand { name: "simeq", display: "≃", description: "Asimptotik eşit", category: CommandCategory::Relation },
        LatexCommand { name: "cong", display: "≅", description: "Eş / izomorfik", category: CommandCategory::Relation },
        LatexCommand { name: "propto", display: "∝", description: "Orantılı", category: CommandCategory::Relation },
        LatexCommand { name: "ll", display: "≪", description: "Çok küçük", category: CommandCategory::Relation },
        LatexCommand { name: "gg", display: "≫", description: "Çok büyük", category: CommandCategory::Relation },
        LatexCommand { name: "perp", display: "⊥", description: "Dik", category: CommandCategory::Relation },
        LatexCommand { name: "parallel", display: "∥", description: "Paralel", category: CommandCategory::Relation },
        // Logic & Sets
        LatexCommand { name: "forall", display: "∀", description: "Her (Evrensel niceleyici)", category: CommandCategory::LogicSet },
        LatexCommand { name: "exists", display: "∃", description: "En az bir (Varoluşsal)", category: CommandCategory::LogicSet },
        LatexCommand { name: "nexists", display: "∄", description: "Yoktur", category: CommandCategory::LogicSet },
        LatexCommand { name: "neg", display: "¬", description: "Değil (Mantıksal NOT)", category: CommandCategory::LogicSet },
        LatexCommand { name: "land", display: "∧", description: "Ve (AND)", category: CommandCategory::LogicSet },
        LatexCommand { name: "lor", display: "∨", description: "Veya (OR)", category: CommandCategory::LogicSet },
        LatexCommand { name: "in", display: "∈", description: "Elemanıdır", category: CommandCategory::LogicSet },
        LatexCommand { name: "notin", display: "∉", description: "Elemanı değildir", category: CommandCategory::LogicSet },
        LatexCommand { name: "subset", display: "⊂", description: "Öz alt kümesi", category: CommandCategory::LogicSet },
        LatexCommand { name: "subseteq", display: "⊆", description: "Alt kümesi", category: CommandCategory::LogicSet },
        LatexCommand { name: "supset", display: "⊃", description: "Üst kümesi", category: CommandCategory::LogicSet },
        LatexCommand { name: "supseteq", display: "⊇", description: "Kapsar", category: CommandCategory::LogicSet },
        LatexCommand { name: "cup", display: "∪", description: "Birleşim", category: CommandCategory::LogicSet },
        LatexCommand { name: "cap", display: "∩", description: "Kesişim", category: CommandCategory::LogicSet },
        LatexCommand { name: "setminus", display: "∖", description: "Küme farkı", category: CommandCategory::LogicSet },
        LatexCommand { name: "emptyset", display: "∅", description: "Boş küme", category: CommandCategory::LogicSet },
        LatexCommand { name: "therefore", display: "∴", description: "Dolayısıyla", category: CommandCategory::LogicSet },
        LatexCommand { name: "because", display: "∵", description: "Çünkü", category: CommandCategory::LogicSet },
        // Arrows
        LatexCommand { name: "to", display: "→", description: "Sağ ok (limit / fonksiyon)", category: CommandCategory::Arrow },
        LatexCommand { name: "rightarrow", display: "→", description: "Sağ ok", category: CommandCategory::Arrow },
        LatexCommand { name: "leftarrow", display: "←", description: "Sol ok", category: CommandCategory::Arrow },
        LatexCommand { name: "leftrightarrow", display: "↔", description: "Çift yönlü ok", category: CommandCategory::Arrow },
        LatexCommand { name: "Rightarrow", display: "⇒", description: "İse (Gerektirir)", category: CommandCategory::Arrow },
        LatexCommand { name: "Leftarrow", display: "⇐", description: "Sol çift ok", category: CommandCategory::Arrow },
        LatexCommand { name: "Leftrightarrow", display: "⇔", description: "Ancak ve ancak", category: CommandCategory::Arrow },
        LatexCommand { name: "mapsto", display: "↦", description: "Eşler (Maps to)", category: CommandCategory::Arrow },
        // Constants / Special
        LatexCommand { name: "mathbbR", display: "ℝ", description: "Reel sayılar", category: CommandCategory::Constant },
        LatexCommand { name: "mathbbN", display: "ℕ", description: "Doğal sayılar", category: CommandCategory::Constant },
        LatexCommand { name: "mathbbZ", display: "ℤ", description: "Tam sayılar", category: CommandCategory::Constant },
        LatexCommand { name: "mathbbQ", display: "ℚ", description: "Rasyonel sayılar", category: CommandCategory::Constant },
        LatexCommand { name: "mathbbC", display: "ℂ", description: "Karmaşık sayılar", category: CommandCategory::Constant },
        LatexCommand { name: "hbar", display: "ℏ", description: "İndirgenmiş Planck sabiti", category: CommandCategory::Constant },
        LatexCommand { name: "ell", display: "ℓ", description: "El yazısı l", category: CommandCategory::Constant },
        LatexCommand { name: "dots", display: "…", description: "Üç nokta", category: CommandCategory::Constant },
        LatexCommand { name: "cdots", display: "⋯", description: "Orta üç nokta", category: CommandCategory::Constant },
        LatexCommand { name: "vdots", display: "⋮", description: "Dikey üç nokta", category: CommandCategory::Constant },
        LatexCommand { name: "ddots", display: "⋱", description: "Çapraz üç nokta", category: CommandCategory::Constant },
        LatexCommand { name: "degree", display: "°", description: "Derece işareti", category: CommandCategory::Constant },
    ]
}

/// Fuzzy / prefix search over LaTeX commands for the floating autocomplete popup.
pub fn search_commands(query: &str, limit: usize) -> Vec<&'static LatexCommand> {
    let q = query.trim().to_lowercase();
    let mut scored: Vec<(i32, &'static LatexCommand)> = all_commands()
        .iter()
        .filter_map(|cmd| {
            if q.is_empty() {
                return Some((0, cmd));
            }
            let name_l = cmd.name.to_lowercase();
            let desc_l = cmd.description.to_lowercase();
            if name_l == q {
                Some((1000, cmd))
            } else if name_l.starts_with(&q) {
                Some((500 - (name_l.len() as i32 - q.len() as i32), cmd))
            } else if name_l.contains(&q) {
                Some((200 - name_l.len() as i32, cmd))
            } else if desc_l.contains(&q) {
                Some((100, cmd))
            } else {
                // Subsequence fuzzy match
                let mut qi = q.chars().peekable();
                for c in name_l.chars() {
                    if qi.peek() == Some(&c) {
                        qi.next();
                    }
                }
                if qi.peek().is_none() {
                    Some((50 - name_l.len() as i32, cmd))
                } else {
                    None
                }
            }
        })
        .collect();

    scored.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.name.cmp(b.1.name)));
    scored.into_iter().take(limit).map(|(_, c)| c).collect()
}

/// Lookup a single symbol command (without leading backslash) and return a `Node::Symbol`.
pub fn lookup_symbol_node(name: &str) -> Option<Node> {
    let (display, latex, class) = match name {
        // Greek lowercase
        "alpha" => ("α", "\\alpha", SymbolClass::Ordinary),
        "beta" => ("β", "\\beta", SymbolClass::Ordinary),
        "gamma" => ("γ", "\\gamma", SymbolClass::Ordinary),
        "delta" => ("δ", "\\delta", SymbolClass::Ordinary),
        "epsilon" => ("ε", "\\epsilon", SymbolClass::Ordinary),
        "varepsilon" => ("ε", "\\varepsilon", SymbolClass::Ordinary),
        "zeta" => ("ζ", "\\zeta", SymbolClass::Ordinary),
        "eta" => ("η", "\\eta", SymbolClass::Ordinary),
        "theta" => ("θ", "\\theta", SymbolClass::Ordinary),
        "vartheta" => ("ϑ", "\\vartheta", SymbolClass::Ordinary),
        "iota" => ("ι", "\\iota", SymbolClass::Ordinary),
        "kappa" => ("κ", "\\kappa", SymbolClass::Ordinary),
        "lambda" => ("λ", "\\lambda", SymbolClass::Ordinary),
        "mu" => ("μ", "\\mu", SymbolClass::Ordinary),
        "nu" => ("ν", "\\nu", SymbolClass::Ordinary),
        "xi" => ("ξ", "\\xi", SymbolClass::Ordinary),
        "pi" => ("π", "\\pi", SymbolClass::Ordinary),
        "varpi" => ("ϖ", "\\varpi", SymbolClass::Ordinary),
        "rho" => ("ρ", "\\rho", SymbolClass::Ordinary),
        "varrho" => ("ϱ", "\\varrho", SymbolClass::Ordinary),
        "sigma" => ("σ", "\\sigma", SymbolClass::Ordinary),
        "varsigma" => ("ς", "\\varsigma", SymbolClass::Ordinary),
        "tau" => ("τ", "\\tau", SymbolClass::Ordinary),
        "upsilon" => ("υ", "\\upsilon", SymbolClass::Ordinary),
        "phi" => ("φ", "\\phi", SymbolClass::Ordinary),
        "varphi" => ("ϕ", "\\varphi", SymbolClass::Ordinary),
        "chi" => ("χ", "\\chi", SymbolClass::Ordinary),
        "psi" => ("ψ", "\\psi", SymbolClass::Ordinary),
        "omega" => ("ω", "\\omega", SymbolClass::Ordinary),
        // Greek uppercase
        "Gamma" => ("Γ", "\\Gamma", SymbolClass::Ordinary),
        "Beta" => ("Β", "\\Beta", SymbolClass::Ordinary),
        "Delta" => ("Δ", "\\Delta", SymbolClass::Ordinary),
        "Theta" => ("Θ", "\\Theta", SymbolClass::Ordinary),
        "Lambda" => ("Λ", "\\Lambda", SymbolClass::Ordinary),
        "Xi" => ("Ξ", "\\Xi", SymbolClass::Ordinary),
        "Pi" => ("Π", "\\Pi", SymbolClass::Ordinary),
        "Sigma" => ("Σ", "\\Sigma", SymbolClass::Ordinary),
        "Upsilon" => ("Υ", "\\Upsilon", SymbolClass::Ordinary),
        "Phi" => ("Φ", "\\Phi", SymbolClass::Ordinary),
        "Psi" => ("Ψ", "\\Psi", SymbolClass::Ordinary),
        "Omega" => ("Ω", "\\Omega", SymbolClass::Ordinary),
        // Calculus / special
        "partial" => ("∂", "\\partial", SymbolClass::Ordinary),
        "nabla" => ("∇", "\\nabla", SymbolClass::Ordinary),
        "infty" => ("∞", "\\infty", SymbolClass::Ordinary),
        "hbar" => ("ℏ", "\\hbar", SymbolClass::Ordinary),
        "ell" => ("ℓ", "\\ell", SymbolClass::Ordinary),
        "Re" => ("ℜ", "\\Re", SymbolClass::Ordinary),
        "Im" => ("ℑ", "\\Im", SymbolClass::Ordinary),
        "aleph" => ("ℵ", "\\aleph", SymbolClass::Ordinary),
        "wp" => ("℘", "\\wp", SymbolClass::Ordinary),
        "degree" => ("°", "^\\circ", SymbolClass::Ordinary),
        "dots" | "ldots" => ("…", "\\dots", SymbolClass::Punct),
        "cdots" => ("⋯", "\\cdots", SymbolClass::Punct),
        "vdots" => ("⋮", "\\vdots", SymbolClass::Punct),
        "ddots" => ("⋱", "\\ddots", SymbolClass::Punct),
        // Blackboard shortcuts
        "mathbbR" => ("ℝ", "\\mathbb{R}", SymbolClass::Ordinary),
        "mathbbN" => ("ℕ", "\\mathbb{N}", SymbolClass::Ordinary),
        "mathbbZ" => ("ℤ", "\\mathbb{Z}", SymbolClass::Ordinary),
        "mathbbQ" => ("ℚ", "\\mathbb{Q}", SymbolClass::Ordinary),
        "mathbbC" => ("ℂ", "\\mathbb{C}", SymbolClass::Ordinary),
        // Binary ops
        "pm" => ("±", "\\pm", SymbolClass::Binary),
        "mp" => ("∓", "\\mp", SymbolClass::Binary),
        "times" => ("×", "\\times", SymbolClass::Binary),
        "cdot" => ("·", "\\cdot", SymbolClass::Binary),
        "div" => ("÷", "\\div", SymbolClass::Binary),
        "bmod" => ("mod", "\\bmod", SymbolClass::Binary),
        "circ" => ("∘", "\\circ", SymbolClass::Binary),
        "bullet" => ("•", "\\bullet", SymbolClass::Binary),
        "oplus" => ("⊕", "\\oplus", SymbolClass::Binary),
        "otimes" => ("⊗", "\\otimes", SymbolClass::Binary),
        "ominus" => ("⊖", "\\ominus", SymbolClass::Binary),
        "ast" => ("∗", "\\ast", SymbolClass::Binary),
        "star" => ("⋆", "\\star", SymbolClass::Binary),
        "wedge" | "land" => ("∧", "\\land", SymbolClass::Binary),
        "vee" | "lor" => ("∨", "\\lor", SymbolClass::Binary),
        "cup" => ("∪", "\\cup", SymbolClass::Binary),
        "cap" => ("∩", "\\cap", SymbolClass::Binary),
        "setminus" => ("∖", "\\setminus", SymbolClass::Binary),
        // Relations
        "le" | "leq" => ("≤", "\\leq", SymbolClass::Relation),
        "ge" | "geq" => ("≥", "\\geq", SymbolClass::Relation),
        "ne" | "neq" => ("≠", "\\neq", SymbolClass::Relation),
        "approx" => ("≈", "\\approx", SymbolClass::Relation),
        "equiv" => ("≡", "\\equiv", SymbolClass::Relation),
        "sim" => ("∼", "\\sim", SymbolClass::Relation),
        "simeq" => ("≃", "\\simeq", SymbolClass::Relation),
        "cong" => ("≅", "\\cong", SymbolClass::Relation),
        "propto" => ("∝", "\\propto", SymbolClass::Relation),
        "ll" => ("≪", "\\ll", SymbolClass::Relation),
        "gg" => ("≫", "\\gg", SymbolClass::Relation),
        "perp" => ("⊥", "\\perp", SymbolClass::Relation),
        "parallel" => ("∥", "\\parallel", SymbolClass::Relation),
        "in" => ("∈", "\\in", SymbolClass::Relation),
        "notin" => ("∉", "\\notin", SymbolClass::Relation),
        "ni" => ("∋", "\\ni", SymbolClass::Relation),
        "subset" => ("⊂", "\\subset", SymbolClass::Relation),
        "subseteq" => ("⊆", "\\subseteq", SymbolClass::Relation),
        "supset" => ("⊃", "\\supset", SymbolClass::Relation),
        "supseteq" => ("⊇", "\\supseteq", SymbolClass::Relation),
        "mid" => ("∣", "\\mid", SymbolClass::Relation),
        // Logic
        "forall" => ("∀", "\\forall", SymbolClass::Ordinary),
        "exists" => ("∃", "\\exists", SymbolClass::Ordinary),
        "nexists" => ("∄", "\\nexists", SymbolClass::Ordinary),
        "neg" | "lnot" => ("¬", "\\neg", SymbolClass::Ordinary),
        "emptyset" | "varnothing" => ("∅", "\\emptyset", SymbolClass::Ordinary),
        "therefore" => ("∴", "\\therefore", SymbolClass::Relation),
        "because" => ("∵", "\\because", SymbolClass::Relation),
        // Arrows
        "to" | "rightarrow" => ("→", "\\to", SymbolClass::Relation),
        "leftarrow" | "gets" => ("←", "\\leftarrow", SymbolClass::Relation),
        "leftrightarrow" => ("↔", "\\leftrightarrow", SymbolClass::Relation),
        "Rightarrow" | "implies" => ("⇒", "\\Rightarrow", SymbolClass::Relation),
        "Leftarrow" => ("⇐", "\\Leftarrow", SymbolClass::Relation),
        "Leftrightarrow" | "iff" => ("⇔", "\\Leftrightarrow", SymbolClass::Relation),
        "mapsto" => ("↦", "\\mapsto", SymbolClass::Relation),
        "uparrow" => ("↑", "\\uparrow", SymbolClass::Relation),
        "downarrow" => ("↓", "\\downarrow", SymbolClass::Relation),
        // Spacing commands
        "," | ";" | "quad" | "qquad" | " " => (" ", "\\,", SymbolClass::Ordinary),
        _ => return None,
    };
    Some(Node::symbol(display, latex, class))
}

/// Checks if a command name is a standard upright math function.
pub fn is_known_function(name: &str) -> bool {
    matches!(
        name,
        "sin"
            | "cos"
            | "tan"
            | "cot"
            | "sec"
            | "csc"
            | "arcsin"
            | "arccos"
            | "arctan"
            | "sinh"
            | "cosh"
            | "tanh"
            | "coth"
            | "ln"
            | "log"
            | "exp"
            | "det"
            | "gcd"
            | "lcm"
            | "max"
            | "min"
            | "sup"
            | "inf"
            | "arg"
            | "deg"
            | "dim"
            | "ker"
            | "hom"
            | "Pr"
            | "mod"
    )
}

/// Maps a command name to a BigOpKind if applicable.
pub fn lookup_big_op(name: &str) -> Option<BigOpKind> {
    match name {
        "sum" => Some(BigOpKind::Sum),
        "prod" => Some(BigOpKind::Prod),
        "coprod" => Some(BigOpKind::Coprod),
        "int" => Some(BigOpKind::Integral),
        "iint" => Some(BigOpKind::DoubleIntegral),
        "iiint" => Some(BigOpKind::TripleIntegral),
        "oint" => Some(BigOpKind::ContourIntegral),
        "lim" => Some(BigOpKind::Limit),
        "bigcup" => Some(BigOpKind::BigCup),
        "bigcap" => Some(BigOpKind::BigCap),
        "bigoplus" => Some(BigOpKind::BigOplus),
        "bigotimes" => Some(BigOpKind::BigOtimes),
        _ => None,
    }
}

/// Maps a command name to an AccentKind if applicable.
pub fn lookup_accent(name: &str) -> Option<AccentKind> {
    match name {
        "hat" | "widehat" => Some(AccentKind::Hat),
        "bar" => Some(AccentKind::Bar),
        "vec" | "overrightarrow" => Some(AccentKind::Vec),
        "dot" => Some(AccentKind::Dot),
        "ddot" => Some(AccentKind::Ddot),
        "tilde" | "widetilde" => Some(AccentKind::Tilde),
        "overline" => Some(AccentKind::Overline),
        "underline" => Some(AccentKind::Underline),
        "overbrace" => Some(AccentKind::Overbrace),
        "underbrace" => Some(AccentKind::Underbrace),
        _ => None,
    }
}

/// Maps a command name to a StyleKind if applicable.
pub fn lookup_style(name: &str) -> Option<StyleKind> {
    match name {
        "mathbf" | "boldsymbol" | "bm" => Some(StyleKind::Bold),
        "mathbb" => Some(StyleKind::Blackboard),
        "mathcal" | "mathscr" => Some(StyleKind::Calligraphic),
        "mathfrak" => Some(StyleKind::Fraktur),
        "mathsf" => Some(StyleKind::SansSerif),
        "mathtt" => Some(StyleKind::Monospace),
        "mathrm" | "operatorname" => Some(StyleKind::Roman),
        "unit" => Some(StyleKind::Unit),
        "text" | "textrm" | "mbox" => Some(StyleKind::Text),
        "boxed" => Some(StyleKind::Boxed),
        "cancel" => Some(StyleKind::Cancel),
        "phantom" => Some(StyleKind::Phantom),
        _ => None,
    }
}

/// Creates a template `Node` for an interactive command insertion, returning the node
/// and the initial slot to enter (if any).
pub fn build_command_template(name: &str, wrapped_body: Option<MathList>) -> Option<Node> {
    let body = wrapped_body.unwrap_or_default();

    if let Some(sym) = lookup_symbol_node(name) {
        return Some(sym);
    }
    if is_known_function(name) {
        return Some(Node::function(name));
    }
    if let Some(big) = lookup_big_op(name) {
        let (lower, upper) = match big {
            BigOpKind::Limit => (Some(MathList::new()), None),
            _ => (Some(MathList::new()), Some(MathList::new())),
        };
        return Some(Node::BigOp {
            kind: big,
            lower,
            upper,
        });
    }
    if let Some(acc) = lookup_accent(name) {
        return Some(Node::Accent { kind: acc, body });
    }
    if let Some(style) = lookup_style(name) {
        return Some(Node::Styled { style, body });
    }

    match name {
        "frac" => Some(Node::Fraction {
            num: body,
            den: MathList::new(),
            kind: FractionKind::Standard,
        }),
        "dfrac" => Some(Node::Fraction {
            num: body,
            den: MathList::new(),
            kind: FractionKind::Display,
        }),
        "tfrac" => Some(Node::Fraction {
            num: body,
            den: MathList::new(),
            kind: FractionKind::Text,
        }),
        "binom" => Some(Node::Fraction {
            num: body,
            den: MathList::new(),
            kind: FractionKind::Binomial,
        }),
        "sqrt" => Some(Node::Radical {
            radicand: body,
            index: None,
        }),
        "nthroot" => Some(Node::Radical {
            radicand: body,
            index: Some(MathList::new()),
        }),
        "abs" => Some(Node::Delimiter {
            kind: DelimiterKind::Abs,
            body,
        }),
        "norm" => Some(Node::Delimiter {
            kind: DelimiterKind::Norm,
            body,
        }),
        "floor" => Some(Node::Delimiter {
            kind: DelimiterKind::Floor,
            body,
        }),
        "ceil" => Some(Node::Delimiter {
            kind: DelimiterKind::Ceil,
            body,
        }),
        "langle" => Some(Node::Delimiter {
            kind: DelimiterKind::Angle,
            body,
        }),
        "pmatrix" => Some(Node::Matrix {
            kind: MatrixKind::Paren,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "bmatrix" => Some(Node::Matrix {
            kind: MatrixKind::Bracket,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "Bmatrix" => Some(Node::Matrix {
            kind: MatrixKind::Brace,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "vmatrix" => Some(Node::Matrix {
            kind: MatrixKind::Pipe,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "matrix" => Some(Node::Matrix {
            kind: MatrixKind::Plain,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "cases" => Some(Node::Matrix {
            kind: MatrixKind::Cases,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "aligned" => Some(Node::Matrix {
            kind: MatrixKind::Aligned,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "align" => Some(Node::Matrix {
            kind: MatrixKind::Align,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "align*" => Some(Node::Matrix {
            kind: MatrixKind::AlignStar,
            rows: vec![
                vec![MathList::new(), MathList::new()],
                vec![MathList::new(), MathList::new()],
            ],
        }),
        "gather" => Some(Node::Matrix {
            kind: MatrixKind::Gather,
            rows: vec![vec![MathList::new()], vec![MathList::new()]],
        }),
        "gather*" => Some(Node::Matrix {
            kind: MatrixKind::GatherStar,
            rows: vec![vec![MathList::new()], vec![MathList::new()]],
        }),
        _ => None,
    }
}

/// Auto-replace shortcuts while typing plain characters (Desmos / legacy UX).
/// Tuple: `(trigger_suffix, command_name)`.
pub fn auto_shortcuts() -> &'static [(&'static str, &'static str)] {
    &[
        // Two-char operator shortcuts
        ("<=", "leq"),
        (">=", "geq"),
        ("!=", "neq"),
        ("->", "to"),
        ("<-", "leftarrow"),
        ("=>", "Rightarrow"),
        ("<=>", "Leftrightarrow"),
        ("+-", "pm"),
        ("-+", "mp"),
        ("~~", "approx"),
        // Word shortcuts
        ("arcsin", "arcsin"),
        ("arccos", "arccos"),
        ("arctan", "arctan"),
        ("sinh", "sinh"),
        ("cosh", "cosh"),
        ("tanh", "tanh"),
        ("sin", "sin"),
        ("cos", "cos"),
        ("tan", "tan"),
        ("cot", "cot"),
        ("sec", "sec"),
        ("csc", "csc"),
        ("log", "log"),
        ("ln", "ln"),
        ("exp", "exp"),
        ("det", "det"),
        ("lim", "lim"),
        ("sqrt", "sqrt"),
        ("sum", "sum"),
        ("prod", "prod"),
        ("int", "int"),
        ("inf", "infty"),
        ("infty", "infty"),
        ("alpha", "alpha"),
        ("beta", "beta"),
        ("gamma", "gamma"),
        ("delta", "delta"),
        ("epsilon", "epsilon"),
        ("theta", "theta"),
        ("lambda", "lambda"),
        ("sigma", "sigma"),
        ("omega", "omega"),
        ("phi", "phi"),
        ("psi", "psi"),
        ("pi", "pi"),
        ("Delta", "Delta"),
        ("Sigma", "Sigma"),
        ("Omega", "Omega"),
        ("forall", "forall"),
        ("exists", "exists"),
    ]
}
