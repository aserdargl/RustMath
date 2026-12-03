use crate::cell::{parse_a1, CellCoord, CellError, CellValue};

/// Metadata entry for the `fx` function browser in the UI.
#[derive(Debug, Clone, Copy)]
pub struct FunctionDoc {
    pub name: &'static str,
    pub tr_alias: &'static str,
    pub category: &'static str,
    pub syntax: &'static str,
    pub description: &'static str,
}

pub const FUNCTION_CATALOG: &[FunctionDoc] = &[
    FunctionDoc {
        name: "SUM",
        tr_alias: "TOPLA",
        category: "Temel",
        syntax: "=SUM(A2:A10)",
        description: "Seçili aralık veya değerlerin toplamını hesaplar.",
    },
    FunctionDoc {
        name: "DIFF",
        tr_alias: "FARK",
        category: "Temel",
        syntax: "=DIFF(B2, A2)",
        description: "İki sayının farkını (a - b) veya bir aralığın (Maks - Min) aralığını verir.",
    },
    FunctionDoc {
        name: "PERCENT_DIFF",
        tr_alias: "YÜZDE_FARK",
        category: "Temel",
        syntax: "=PERCENT_DIFF(B2, A2)",
        description: "Yüzde değişimi ((yeni - eski) / eski * 100) hesaplar.",
    },
    FunctionDoc {
        name: "AVERAGE",
        tr_alias: "ORTALAMA",
        category: "İstatistik",
        syntax: "=AVERAGE(B2:B20)",
        description: "Sayısal hücrelerin aritmetik ortalamasını hesaplar.",
    },
    FunctionDoc {
        name: "MIN",
        tr_alias: "MİN",
        category: "İstatistik",
        syntax: "=MIN(B2:B20)",
        description: "Aralıktaki en küçük sayıyı döndürür.",
    },
    FunctionDoc {
        name: "MAX",
        tr_alias: "MAK",
        category: "İstatistik",
        syntax: "=MAX(B2:B20)",
        description: "Aralıktaki en büyük sayıyı döndürür.",
    },
    FunctionDoc {
        name: "MEDIAN",
        tr_alias: "ORTANCA",
        category: "İstatistik",
        syntax: "=MEDIAN(B2:B20)",
        description: "Aralığın medyan (ortanca) değerini hesaplar.",
    },
    FunctionDoc {
        name: "STDEV",
        tr_alias: "STDSAPMA",
        category: "İstatistik",
        syntax: "=STDEV(B2:B20)",
        description: "Örneklem standart sapmasını hesaplar (N-1).",
    },
    FunctionDoc {
        name: "VAR",
        tr_alias: "VARYANS",
        category: "İstatistik",
        syntax: "=VAR(B2:B20)",
        description: "Örneklem varyansını hesaplar.",
    },
    FunctionDoc {
        name: "COUNT",
        tr_alias: "BAĞ_DEĞ_SAY",
        category: "İstatistik",
        syntax: "=COUNT(B2:B20)",
        description: "Sayı içeren hücre adedini sayar.",
    },
    FunctionDoc {
        name: "IF",
        tr_alias: "EĞER",
        category: "Mantık",
        syntax: "=IF(B2>100, \"Yüksek\", \"Normal\")",
        description: "Koşul doğruysa ilk değeri, yanlışsa ikinci değeri döndürür.",
    },
    FunctionDoc {
        name: "IFERROR",
        tr_alias: "EĞERHATA",
        category: "Mantık",
        syntax: "=IFERROR(B2/A2, 0)",
        description: "İfade hata üretirse yedek değeri döndürür.",
    },
    FunctionDoc {
        name: "SUMIF",
        tr_alias: "ETOPLA",
        category: "Koşullu",
        syntax: "=SUMIF(A2:A20, \">10\", B2:B20)",
        description: "Ölçütü sağlayan satırlardaki değerleri toplar.",
    },
    FunctionDoc {
        name: "COUNTIF",
        tr_alias: "EĞERSAY",
        category: "Koşullu",
        syntax: "=COUNTIF(A2:A20, \"Gyroid\")",
        description: "Ölçütü sağlayan hücrelerin sayısını verir.",
    },
    FunctionDoc {
        name: "SUMPRODUCT",
        tr_alias: "TOPLA.ÇARPIM",
        category: "Mühendislik",
        syntax: "=SUMPRODUCT(A2:A10, B2:B10)",
        description: "Eşleşen elemanların çarpımlarının toplamını hesaplar.",
    },
    FunctionDoc {
        name: "SLOPE",
        tr_alias: "EĞİM",
        category: "Mühendislik",
        syntax: "=SLOPE(B2:B20, A2:A20)",
        description: "Doğrusal regresyon eğimini (Young modülü vb.) hesaplar: SLOPE(Y, X).",
    },
    FunctionDoc {
        name: "INTERCEPT",
        tr_alias: "KESMENOKTASI",
        category: "Mühendislik",
        syntax: "=INTERCEPT(B2:B20, A2:A20)",
        description: "Doğrusal regresyonun Y-ekseni kesim noktasını verir: INTERCEPT(Y, X).",
    },
    FunctionDoc {
        name: "R2",
        tr_alias: "RSQ",
        category: "Mühendislik",
        syntax: "=R2(B2:B20, A2:A20)",
        description: "Belirlilik katsayısı R² değerini hesaplar.",
    },
    FunctionDoc {
        name: "CORREL",
        tr_alias: "KORELASYON",
        category: "Mühendislik",
        syntax: "=CORREL(A2:A20, B2:B20)",
        description: "İki seri arasındaki Pearson korelasyon katsayısını verir.",
    },
    FunctionDoc {
        name: "TRAPZ",
        tr_alias: "İNTEGRAL",
        category: "Mühendislik",
        syntax: "=TRAPZ(A2:A20, B2:B20)",
        description: "Trapez kuralı ile sayısal integral (enerji sönümleme vb.) hesaplar: TRAPZ(X, Y).",
    },
    FunctionDoc {
        name: "SQRT",
        tr_alias: "KAREKÖK",
        category: "Matematik",
        syntax: "=SQRT(B2)",
        description: "Pozitif sayının karekökünü alır.",
    },
    FunctionDoc {
        name: "ABS",
        tr_alias: "MUTLAK",
        category: "Matematik",
        syntax: "=ABS(B2-A2)",
        description: "Sayının mutlak değerini döndürür.",
    },
    FunctionDoc {
        name: "ROUND",
        tr_alias: "YUVARLA",
        category: "Matematik",
        syntax: "=ROUND(B2, 2)",
        description: "Sayıyı belirtilen ondalık basamağa yuvarlar.",
    },
    FunctionDoc {
        name: "SIN / COS / TAN",
        tr_alias: "SİN",
        category: "Matematik",
        syntax: "=SIN(RADIANS(A2))",
        description: "Trigonometrik fonksiyonlar (radyan cinsinden).",
    },
    FunctionDoc {
        name: "LN / LOG10 / EXP",
        tr_alias: "ÜS",
        category: "Matematik",
        syntax: "=LOG10(B2)",
        description: "Doğal logaritma, 10 tabanlı logaritma ve üstel fonksiyon.",
    },
    FunctionDoc {
        name: "VLOOKUP",
        tr_alias: "DÜŞEYARA",
        category: "Arama",
        syntax: "=VLOOKUP(E2, A2:C20, 3, FALSE)",
        description: "Tablonun ilk sütununda arar ve belirtilen sütundan karşılığını getirir.",
    },
];

/// Reference to a single cell, possibly on another named sheet.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SheetCellRef {
    pub sheet: Option<String>,
    pub coord: CellCoord,
}

/// Reference to a rectangular range, possibly on another named sheet.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SheetRangeRef {
    pub sheet: Option<String>,
    pub start: CellCoord,
    pub end: CellCoord,
}

#[derive(Debug, Clone, PartialEq)]
pub enum FormulaExpr {
    Number(f64),
    Text(String),
    Bool(bool),
    CellRef(SheetCellRef),
    RangeRef(SheetRangeRef),
    UnaryOp {
        op: UnaryOp,
        expr: Box<FormulaExpr>,
    },
    BinaryOp {
        op: BinaryOp,
        left: Box<FormulaExpr>,
        right: Box<FormulaExpr>,
    },
    Call {
        name: String,
        args: Vec<FormulaExpr>,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnaryOp {
    Neg,
    Pos,
    Percent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BinaryOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Concat,
    Eq,
    Neq,
    Lt,
    Le,
    Gt,
    Ge,
}

#[derive(Debug, Clone, PartialEq)]
enum Token {
    Number(f64),
    Text(String),
    Ident(String),
    QuotedSheet(String),
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    Percent,
    Amp,
    Eq,
    Neq,
    Lt,
    Le,
    Gt,
    Ge,
    LParen,
    RParen,
    Comma,
    Semicolon,
    Colon,
    Bang,
}

fn tokenize(input: &str) -> Result<Vec<Token>, CellError> {
    let chars: Vec<char> = input.chars().collect();
    let mut tokens = Vec::new();
    let mut i = 0;

    while i < chars.len() {
        let ch = chars[i];
        if ch.is_whitespace() {
            i += 1;
            continue;
        }
        match ch {
            '+' => {
                tokens.push(Token::Plus);
                i += 1;
            }
            '-' => {
                tokens.push(Token::Minus);
                i += 1;
            }
            '*' => {
                tokens.push(Token::Star);
                i += 1;
            }
            '/' => {
                tokens.push(Token::Slash);
                i += 1;
            }
            '^' => {
                tokens.push(Token::Caret);
                i += 1;
            }
            '%' => {
                tokens.push(Token::Percent);
                i += 1;
            }
            '&' => {
                tokens.push(Token::Amp);
                i += 1;
            }
            '(' => {
                tokens.push(Token::LParen);
                i += 1;
            }
            ')' => {
                tokens.push(Token::RParen);
                i += 1;
            }
            ',' => {
                tokens.push(Token::Comma);
                i += 1;
            }
            ';' => {
                tokens.push(Token::Semicolon);
                i += 1;
            }
            ':' => {
                tokens.push(Token::Colon);
                i += 1;
            }
            '!' => {
                if i + 1 < chars.len() && chars[i + 1] == '=' {
                    tokens.push(Token::Neq);
                    i += 2;
                } else {
                    tokens.push(Token::Bang);
                    i += 1;
                }
            }
            '=' => {
                tokens.push(Token::Eq);
                i += 1;
            }
            '<' => {
                if i + 1 < chars.len() && chars[i + 1] == '=' {
                    tokens.push(Token::Le);
                    i += 2;
                } else if i + 1 < chars.len() && chars[i + 1] == '>' {
                    tokens.push(Token::Neq);
                    i += 2;
                } else {
                    tokens.push(Token::Lt);
                    i += 1;
                }
            }
            '>' => {
                if i + 1 < chars.len() && chars[i + 1] == '=' {
                    tokens.push(Token::Ge);
                    i += 2;
                } else {
                    tokens.push(Token::Gt);
                    i += 1;
                }
            }
            '"' => {
                i += 1;
                let mut s = String::new();
                while i < chars.len() {
                    if chars[i] == '"' {
                        if i + 1 < chars.len() && chars[i + 1] == '"' {
                            s.push('"');
                            i += 2;
                        } else {
                            i += 1;
                            break;
                        }
                    } else {
                        s.push(chars[i]);
                        i += 1;
                    }
                }
                tokens.push(Token::Text(s));
            }
            '\'' => {
                i += 1;
                let mut s = String::new();
                while i < chars.len() && chars[i] != '\'' {
                    s.push(chars[i]);
                    i += 1;
                }
                if i < chars.len() {
                    i += 1;
                }
                tokens.push(Token::QuotedSheet(s));
            }
            c if c.is_ascii_digit() || (c == '.' && i + 1 < chars.len() && chars[i + 1].is_ascii_digit()) => {
                let start = i;
                while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '.') {
                    i += 1;
                }
                if i < chars.len() && (chars[i] == 'e' || chars[i] == 'E') {
                    let exp_pos = i;
                    i += 1;
                    if i < chars.len() && (chars[i] == '+' || chars[i] == '-') {
                        i += 1;
                    }
                    let dig_start = i;
                    while i < chars.len() && chars[i].is_ascii_digit() {
                        i += 1;
                    }
                    if i == dig_start {
                        i = exp_pos;
                    }
                }
                let raw: String = chars[start..i].iter().collect();
                let num = raw
                    .parse::<f64>()
                    .map_err(|_| CellError::Parse(format!("Geçersiz sayı: {raw}")))?;
                tokens.push(Token::Number(num));
            }
            c if c == '$' || c.is_alphabetic() || c == '_' => {
                let start = i;
                while i < chars.len()
                    && (chars[i].is_alphanumeric()
                        || chars[i] == '_'
                        || chars[i] == '.'
                        || chars[i] == '$')
                {
                    i += 1;
                }
                let ident: String = chars[start..i].iter().collect();
                tokens.push(Token::Ident(ident));
            }
            other => {
                return Err(CellError::Parse(format!("Beklenmeyen karakter: '{other}'")));
            }
        }
    }

    Ok(tokens)
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Token> {
        self.tokens.get(self.pos)
    }

    fn next(&mut self) -> Option<Token> {
        if self.pos < self.tokens.len() {
            let t = self.tokens[self.pos].clone();
            self.pos += 1;
            Some(t)
        } else {
            None
        }
    }

    fn parse_expr(&mut self) -> Result<FormulaExpr, CellError> {
        self.parse_comparison()
    }

    fn parse_comparison(&mut self) -> Result<FormulaExpr, CellError> {
        let mut left = self.parse_concat()?;
        while let Some(op) = match self.peek() {
            Some(Token::Eq) => Some(BinaryOp::Eq),
            Some(Token::Neq) => Some(BinaryOp::Neq),
            Some(Token::Lt) => Some(BinaryOp::Lt),
            Some(Token::Le) => Some(BinaryOp::Le),
            Some(Token::Gt) => Some(BinaryOp::Gt),
            Some(Token::Ge) => Some(BinaryOp::Ge),
            _ => None,
        } {
            self.next();
            let right = self.parse_concat()?;
            left = FormulaExpr::BinaryOp {
                op,
                left: Box::new(left),
                right: Box::new(right),
            };
        }
        Ok(left)
    }

    fn parse_concat(&mut self) -> Result<FormulaExpr, CellError> {
        let mut left = self.parse_add_sub()?;
        while matches!(self.peek(), Some(Token::Amp)) {
            self.next();
            let right = self.parse_add_sub()?;
            left = FormulaExpr::BinaryOp {
                op: BinaryOp::Concat,
                left: Box::new(left),
                right: Box::new(right),
            };
        }
        Ok(left)
    }

    fn parse_add_sub(&mut self) -> Result<FormulaExpr, CellError> {
        let mut left = self.parse_mul_div()?;
        while let Some(op) = match self.peek() {
            Some(Token::Plus) => Some(BinaryOp::Add),
            Some(Token::Minus) => Some(BinaryOp::Sub),
            _ => None,
        } {
            self.next();
            let right = self.parse_mul_div()?;
            left = FormulaExpr::BinaryOp {
                op,
                left: Box::new(left),
                right: Box::new(right),
            };
        }
        Ok(left)
    }

    fn parse_mul_div(&mut self) -> Result<FormulaExpr, CellError> {
        let mut left = self.parse_power()?;
        while let Some(op) = match self.peek() {
            Some(Token::Star) => Some(BinaryOp::Mul),
            Some(Token::Slash) => Some(BinaryOp::Div),
            _ => None,
        } {
            self.next();
            let right = self.parse_power()?;
            left = FormulaExpr::BinaryOp {
                op,
                left: Box::new(left),
                right: Box::new(right),
            };
        }
        Ok(left)
    }

    fn parse_power(&mut self) -> Result<FormulaExpr, CellError> {
        let base = self.parse_unary()?;
        if matches!(self.peek(), Some(Token::Caret)) {
            self.next();
            let exp = self.parse_power()?;
            Ok(FormulaExpr::BinaryOp {
                op: BinaryOp::Pow,
                left: Box::new(base),
                right: Box::new(exp),
            })
        } else {
            Ok(base)
        }
    }

    fn parse_unary(&mut self) -> Result<FormulaExpr, CellError> {
        match self.peek() {
            Some(Token::Minus) => {
                self.next();
                let expr = self.parse_unary()?;
                Ok(FormulaExpr::UnaryOp {
                    op: UnaryOp::Neg,
                    expr: Box::new(expr),
                })
            }
            Some(Token::Plus) => {
                self.next();
                let expr = self.parse_unary()?;
                Ok(FormulaExpr::UnaryOp {
                    op: UnaryOp::Pos,
                    expr: Box::new(expr),
                })
            }
            _ => self.parse_postfix(),
        }
    }

    fn parse_postfix(&mut self) -> Result<FormulaExpr, CellError> {
        let mut expr = self.parse_primary()?;
        while matches!(self.peek(), Some(Token::Percent)) {
            self.next();
            expr = FormulaExpr::UnaryOp {
                op: UnaryOp::Percent,
                expr: Box::new(expr),
            };
        }
        Ok(expr)
    }

    fn parse_primary(&mut self) -> Result<FormulaExpr, CellError> {
        match self.next() {
            Some(Token::Number(n)) => Ok(FormulaExpr::Number(n)),
            Some(Token::Text(s)) => Ok(FormulaExpr::Text(s)),
            Some(Token::LParen) => {
                let expr = self.parse_expr()?;
                match self.next() {
                    Some(Token::RParen) => Ok(expr),
                    _ => Err(CellError::Parse("Kapanmayan parantez '('".into())),
                }
            }
            Some(Token::QuotedSheet(sheet_name)) => {
                if !matches!(self.next(), Some(Token::Bang)) {
                    return Err(CellError::Parse("Sayfa adından sonra '!' bekleniyor".into()));
                }
                self.parse_ref_after_sheet(Some(sheet_name))
            }
            Some(Token::Ident(ident)) => {
                // SheetName!A1
                if matches!(self.peek(), Some(Token::Bang)) {
                    self.next();
                    return self.parse_ref_after_sheet(Some(ident));
                }
                // Function call: NAME(args...)
                if matches!(self.peek(), Some(Token::LParen)) {
                    self.next();
                    let mut args = Vec::new();
                    if !matches!(self.peek(), Some(Token::RParen)) {
                        loop {
                            args.push(self.parse_expr()?);
                            match self.peek() {
                                Some(Token::Comma) | Some(Token::Semicolon) => {
                                    self.next();
                                }
                                Some(Token::RParen) => break,
                                _ => {
                                    return Err(CellError::Parse(
                                        "Fonksiyon argümanlarında ',' veya ')' bekleniyor".into(),
                                    ));
                                }
                            }
                        }
                    }
                    self.next(); // consume RParen
                    return Ok(FormulaExpr::Call {
                        name: normalize_fn_name(&ident),
                        args,
                    });
                }
                // Boolean literals
                if ident.eq_ignore_ascii_case("true") || ident.eq_ignore_ascii_case("doğru") {
                    return Ok(FormulaExpr::Bool(true));
                }
                if ident.eq_ignore_ascii_case("false") || ident.eq_ignore_ascii_case("yanlış") {
                    return Ok(FormulaExpr::Bool(false));
                }
                if ident.eq_ignore_ascii_case("pi") {
                    return Ok(FormulaExpr::Number(std::f64::consts::PI));
                }
                // Cell reference or range
                if let Some(first) = parse_a1(&ident) {
                    if matches!(self.peek(), Some(Token::Colon)) {
                        self.next();
                        if let Some(Token::Ident(rhs)) = self.next() {
                            if let Some(second) = parse_a1(&rhs) {
                                return Ok(FormulaExpr::RangeRef(SheetRangeRef {
                                    sheet: None,
                                    start: CellCoord::new(
                                        first.row.min(second.row),
                                        first.col.min(second.col),
                                    ),
                                    end: CellCoord::new(
                                        first.row.max(second.row),
                                        first.col.max(second.col),
                                    ),
                                }));
                            }
                        }
                        return Err(CellError::Ref("Geçersiz aralık ifadesi".into()));
                    }
                    return Ok(FormulaExpr::CellRef(SheetCellRef {
                        sheet: None,
                        coord: first.to_coord(),
                    }));
                }
                Err(CellError::Name(ident))
            }
            Some(other) => Err(CellError::Parse(format!("Beklenmeyen ifade: {other:?}"))),
            None => Err(CellError::Parse("Eksik formül ifadesi".into())),
        }
    }

    fn parse_ref_after_sheet(&mut self, sheet: Option<String>) -> Result<FormulaExpr, CellError> {
        let Some(Token::Ident(first_tok)) = self.next() else {
            return Err(CellError::Ref("Sayfa referansından sonra hücre bekleniyor".into()));
        };
        let first = parse_a1(&first_tok).ok_or_else(|| CellError::Ref(first_tok))?;
        if matches!(self.peek(), Some(Token::Colon)) {
            self.next();
            let Some(Token::Ident(second_tok)) = self.next() else {
                return Err(CellError::Ref("Aralık bitiş hücresi bekleniyor".into()));
            };
            let second = parse_a1(&second_tok).ok_or_else(|| CellError::Ref(second_tok))?;
            Ok(FormulaExpr::RangeRef(SheetRangeRef {
                sheet,
                start: CellCoord::new(first.row.min(second.row), first.col.min(second.col)),
                end: CellCoord::new(first.row.max(second.row), first.col.max(second.col)),
            }))
        } else {
            Ok(FormulaExpr::CellRef(SheetCellRef {
                sheet,
                coord: first.to_coord(),
            }))
        }
    }
}

/// Normalize function names (case-insensitive + Turkish Excel aliases -> canonical English).
fn normalize_fn_name(raw: &str) -> String {
    let up = raw.to_uppercase();
    match up.as_str() {
        "TOPLA" => "SUM".into(),
        "FARK" => "DIFF".into(),
        "YÜZDE_FARK" | "YUZDE_FARK" | "PCTDIFF" => "PERCENT_DIFF".into(),
        "ORTALAMA" | "AVG" => "AVERAGE".into(),
        "MİN" => "MIN".into(),
        "MAK" => "MAX".into(),
        "ORTANCA" => "MEDIAN".into(),
        "STDSAPMA" | "STDSAPMA.S" | "STDEV.S" => "STDEV".into(),
        "STDSAPMA.P" | "STDEVP" => "STDEV.P".into(),
        "VARYANS" | "VAR.S" => "VAR".into(),
        "BAĞ_DEĞ_SAY" | "BAG_DEG_SAY" | "SAY" => "COUNT".into(),
        "BAĞ_DEĞ_DOLU_SAY" => "COUNTA".into(),
        "EĞER" | "EGER" => "IF".into(),
        "EĞERHATA" | "EGERHATA" => "IFERROR".into(),
        "VE" => "AND".into(),
        "VEYA" => "OR".into(),
        "DEĞİL" | "DEGIL" => "NOT".into(),
        "MUTLAK" => "ABS".into(),
        "KAREKÖK" | "KAREKOK" => "SQRT".into(),
        "KUVVET" | "POWER" => "POW".into(),
        "ÜS" | "US" => "EXP".into(),
        "YUVARLA" => "ROUND".into(),
        "AŞAĞIYUVARLA" | "TABANAYUVARLA" => "FLOOR".into(),
        "YUKARIYUVARLA" | "TAVANAYUVARLA" | "CEILING" => "CEIL".into(),
        "İŞARET" => "SIGN".into(),
        "SİN" => "SIN".into(),
        "RADYAN" => "RADIANS".into(),
        "DERECE" => "DEGREES".into(),
        "ETOPLA" => "SUMIF".into(),
        "EĞERSAY" | "EGERSAY" => "COUNTIF".into(),
        "TOPLA.ÇARPIM" | "TOPLA.CARPIM" => "SUMPRODUCT".into(),
        "EĞİM" | "EGIM" => "SLOPE".into(),
        "KESMENOKTASI" => "INTERCEPT".into(),
        "KORELASYON" => "CORREL".into(),
        "RSQ" => "R2".into(),
        "İNTEGRAL" | "INTEGRAL" => "TRAPZ".into(),
        "DÜŞEYARA" | "DUSEYARA" => "VLOOKUP".into(),
        "İNDİS" | "INDIS" => "INDEX".into(),
        "KAÇINCI" | "KACINCI" => "MATCH".into(),
        "BİRLEŞTİR" | "CONCATENATE" => "CONCAT".into(),
        "UZUNLUK" => "LEN".into(),
        _ => up,
    }
}

/// Parse a formula string (with or without leading `'='`).
pub fn parse_formula(input: &str) -> Result<FormulaExpr, CellError> {
    let trimmed = input.trim();
    let body = trimmed.strip_prefix('=').unwrap_or(trimmed);
    let tokens = tokenize(body)?;
    if tokens.is_empty() {
        return Err(CellError::Parse("Boş formül".into()));
    }
    let mut parser = Parser { tokens, pos: 0 };
    let expr = parser.parse_expr()?;
    if parser.pos < parser.tokens.len() {
        return Err(CellError::Parse("Formül sonunda fazladan karakterler var".into()));
    }
    Ok(expr)
}

/// Collect all cell coordinates referenced by an expression (for dependency graph).
pub fn collect_dependencies(
    expr: &FormulaExpr,
    current_sheet: &str,
    out: &mut Vec<(String, CellCoord)>,
) {
    match expr {
        FormulaExpr::Number(_) | FormulaExpr::Text(_) | FormulaExpr::Bool(_) => {}
        FormulaExpr::CellRef(r) => {
            let s = r.sheet.as_deref().unwrap_or(current_sheet).to_string();
            out.push((s, r.coord));
        }
        FormulaExpr::RangeRef(r) => {
            let s = r.sheet.as_deref().unwrap_or(current_sheet);
            let max_cells = 50_000usize;
            let mut count = 0;
            for row in r.start.row..=r.end.row {
                for col in r.start.col..=r.end.col {
                    if count >= max_cells {
                        return;
                    }
                    out.push((s.to_string(), CellCoord::new(row, col)));
                    count += 1;
                }
            }
        }
        FormulaExpr::UnaryOp { expr, .. } => collect_dependencies(expr, current_sheet, out),
        FormulaExpr::BinaryOp { left, right, .. } => {
            collect_dependencies(left, current_sheet, out);
            collect_dependencies(right, current_sheet, out);
        }
        FormulaExpr::Call { args, .. } => {
            for a in args {
                collect_dependencies(a, current_sheet, out);
            }
        }
    }
}

/// Lookup callback trait supplied by `Workbook` during formula evaluation.
pub trait ValueProvider {
    fn get_cell(&self, sheet: Option<&str>, coord: CellCoord) -> CellValue;
}

/// Evaluate a parsed `FormulaExpr` against a `ValueProvider`.
pub fn eval_formula(expr: &FormulaExpr, provider: &dyn ValueProvider) -> CellValue {
    match expr {
        FormulaExpr::Number(n) => CellValue::Number(*n),
        FormulaExpr::Text(s) => CellValue::Text(s.clone()),
        FormulaExpr::Bool(b) => CellValue::Bool(*b),
        FormulaExpr::CellRef(r) => provider.get_cell(r.sheet.as_deref(), r.coord),
        FormulaExpr::RangeRef(_) => {
            CellValue::Error(CellError::Value("Aralık yalnızca fonksiyon içinde kullanılabilir".into()))
        }
        FormulaExpr::UnaryOp { op, expr } => {
            let v = eval_formula(expr, provider);
            if let CellValue::Error(_) = v {
                return v;
            }
            let Some(n) = to_num(&v) else {
                return CellValue::Error(CellError::Value("Sayısal değer bekleniyor".into()));
            };
            match op {
                UnaryOp::Neg => CellValue::Number(-n),
                UnaryOp::Pos => CellValue::Number(n),
                UnaryOp::Percent => CellValue::Number(n / 100.0),
            }
        }
        FormulaExpr::BinaryOp { op, left, right } => {
            let lv = eval_formula(left, provider);
            if let CellValue::Error(_) = lv {
                return lv;
            }
            let rv = eval_formula(right, provider);
            if let CellValue::Error(_) = rv {
                return rv;
            }
            match op {
                BinaryOp::Concat => CellValue::Text(format!("{}{}", to_str(&lv), to_str(&rv))),
                BinaryOp::Eq | BinaryOp::Neq | BinaryOp::Lt | BinaryOp::Le | BinaryOp::Gt | BinaryOp::Ge => {
                    let cmp = compare_values(&lv, &rv);
                    let res = match op {
                        BinaryOp::Eq => cmp == std::cmp::Ordering::Equal,
                        BinaryOp::Neq => cmp != std::cmp::Ordering::Equal,
                        BinaryOp::Lt => cmp == std::cmp::Ordering::Less,
                        BinaryOp::Le => cmp != std::cmp::Ordering::Greater,
                        BinaryOp::Gt => cmp == std::cmp::Ordering::Greater,
                        BinaryOp::Ge => cmp != std::cmp::Ordering::Less,
                        _ => unreachable!(),
                    };
                    CellValue::Bool(res)
                }
                _ => {
                    let (Some(a), Some(b)) = (to_num(&lv), to_num(&rv)) else {
                        return CellValue::Error(CellError::Value("Aritmetik işlem için sayı gerekli".into()));
                    };
                    let res = match op {
                        BinaryOp::Add => a + b,
                        BinaryOp::Sub => a - b,
                        BinaryOp::Mul => a * b,
                        BinaryOp::Div => {
                            if b.abs() == 0.0 {
                                return CellValue::Error(CellError::DivZero);
                            }
                            a / b
                        }
                        BinaryOp::Pow => a.powf(b),
                        _ => unreachable!(),
                    };
                    if res.is_finite() {
                        CellValue::Number(res)
                    } else {
                        CellValue::Error(CellError::Value("Sayısal taşma veya tanımsız sonuç".into()))
                    }
                }
            }
        }
        FormulaExpr::Call { name, args } => eval_function(name, args, provider),
    }
}

fn to_num(v: &CellValue) -> Option<f64> {
    match v {
        CellValue::Empty => Some(0.0),
        CellValue::Number(n) if n.is_finite() => Some(*n),
        CellValue::Bool(b) => Some(if *b { 1.0 } else { 0.0 }),
        CellValue::Text(s) => s.trim().replace(',', ".").parse::<f64>().ok().filter(|n| n.is_finite()),
        _ => None,
    }
}

fn to_bool(v: &CellValue) -> Option<bool> {
    match v {
        CellValue::Bool(b) => Some(*b),
        CellValue::Number(n) => Some(*n != 0.0),
        CellValue::Empty => Some(false),
        _ => None,
    }
}

fn to_str(v: &CellValue) -> String {
    match v {
        CellValue::Empty => String::new(),
        CellValue::Text(s) => s.clone(),
        CellValue::Bool(b) => if *b { "TRUE".into() } else { "FALSE".into() },
        CellValue::Number(n) => crate::cell::format_number(*n, crate::cell::NumberFormat::Auto),
        CellValue::Error(e) => e.to_string(),
    }
}

fn compare_values(a: &CellValue, b: &CellValue) -> std::cmp::Ordering {
    if let (Some(na), Some(nb)) = (to_num(a), to_num(b)) {
        if !matches!(a, CellValue::Text(_)) && !matches!(b, CellValue::Text(_)) {
            return na.partial_cmp(&nb).unwrap_or(std::cmp::Ordering::Equal);
        }
    }
    to_str(a)
        .to_lowercase()
        .cmp(&to_str(b).to_lowercase())
}

fn flatten_values(args: &[FormulaExpr], provider: &dyn ValueProvider) -> Result<Vec<CellValue>, CellError> {
    let mut out = Vec::new();
    for arg in args {
        match arg {
            FormulaExpr::RangeRef(r) => {
                for row in r.start.row..=r.end.row {
                    for col in r.start.col..=r.end.col {
                        let v = provider.get_cell(r.sheet.as_deref(), CellCoord::new(row, col));
                        if let CellValue::Error(e) = v {
                            return Err(e);
                        }
                        out.push(v);
                    }
                }
            }
            other => {
                let v = eval_formula(other, provider);
                if let CellValue::Error(e) = v {
                    return Err(e);
                }
                out.push(v);
            }
        }
    }
    Ok(out)
}

fn flatten_numbers(args: &[FormulaExpr], provider: &dyn ValueProvider) -> Result<Vec<f64>, CellError> {
    let vals = flatten_values(args, provider)?;
    let mut nums = Vec::new();
    for v in vals {
        match v {
            CellValue::Number(n) if n.is_finite() => nums.push(n),
            CellValue::Bool(b) => nums.push(if b { 1.0 } else { 0.0 }),
            _ => {}
        }
    }
    Ok(nums)
}

fn eval_range_numbers_ordered(arg: &FormulaExpr, provider: &dyn ValueProvider) -> Result<Vec<Option<f64>>, CellError> {
    match arg {
        FormulaExpr::RangeRef(r) => {
            let mut out = Vec::new();
            for row in r.start.row..=r.end.row {
                for col in r.start.col..=r.end.col {
                    let v = provider.get_cell(r.sheet.as_deref(), CellCoord::new(row, col));
                    if let CellValue::Error(e) = v {
                        return Err(e);
                    }
                    out.push(v.as_number());
                }
            }
            Ok(out)
        }
        other => {
            let v = eval_formula(other, provider);
            if let CellValue::Error(e) = v {
                return Err(e);
            }
            Ok(vec![v.as_number()])
        }
    }
}

fn matches_criteria(val: &CellValue, criteria: &str) -> bool {
    let c = criteria.trim();
    for (prefix, ord_match) in [
        (">=", 1u8),
        ("<=", 2),
        ("<>", 3),
        ("!=", 3),
        (">", 4),
        ("<", 5),
        ("=", 6),
    ] {
        if let Some(rest) = c.strip_prefix(prefix) {
            if let (Some(lv), Ok(rv)) = (val.as_number(), rest.trim().replace(',', ".").parse::<f64>()) {
                return match ord_match {
                    1 => lv >= rv,
                    2 => lv <= rv,
                    3 => (lv - rv).abs() > 1e-12,
                    4 => lv > rv,
                    5 => lv < rv,
                    6 => (lv - rv).abs() <= 1e-12,
                    _ => false,
                };
            } else {
                let ls = to_str(val).to_lowercase();
                let rs = rest.trim().to_lowercase();
                return match ord_match {
                    3 => ls != rs,
                    6 => ls == rs,
                    _ => false,
                };
            }
        }
    }
    if let (Some(lv), Ok(rv)) = (val.as_number(), c.replace(',', ".").parse::<f64>()) {
        return (lv - rv).abs() <= 1e-12;
    }
    to_str(val).eq_ignore_ascii_case(c)
}

fn paired_xy(y_arg: &FormulaExpr, x_arg: &FormulaExpr, provider: &dyn ValueProvider) -> Result<(Vec<f64>, Vec<f64>), CellError> {
    let ys = eval_range_numbers_ordered(y_arg, provider)?;
    let xs = eval_range_numbers_ordered(x_arg, provider)?;
    let mut px = Vec::new();
    let mut py = Vec::new();
    for (x, y) in xs.into_iter().zip(ys.into_iter()) {
        if let (Some(xv), Some(yv)) = (x, y) {
            px.push(xv);
            py.push(yv);
        }
    }
    Ok((px, py))
}

fn eval_function(name: &str, args: &[FormulaExpr], provider: &dyn ValueProvider) -> CellValue {
    match name {
        "SUM" => match flatten_numbers(args, provider) {
            Ok(nums) => CellValue::Number(nums.iter().sum()),
            Err(e) => CellValue::Error(e),
        },
        "DIFF" => {
            if args.len() == 2 && !matches!(args[0], FormulaExpr::RangeRef(_)) && !matches!(args[1], FormulaExpr::RangeRef(_)) {
                let a = eval_formula(&args[0], provider);
                let b = eval_formula(&args[1], provider);
                if let CellValue::Error(_) = a { return a; }
                if let CellValue::Error(_) = b { return b; }
                match (to_num(&a), to_num(&b)) {
                    (Some(x), Some(y)) => CellValue::Number(x - y),
                    _ => CellValue::Error(CellError::Value("DIFF için iki sayı gerekli".into())),
                }
            } else {
                match flatten_numbers(args, provider) {
                    Ok(nums) if nums.len() >= 2 => {
                        let min = nums.iter().copied().fold(f64::INFINITY, f64::min);
                        let max = nums.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                        CellValue::Number(max - min)
                    }
                    Ok(_) => CellValue::Number(0.0),
                    Err(e) => CellValue::Error(e),
                }
            }
        }
        "PERCENT_DIFF" => {
            if args.len() != 2 {
                return CellValue::Error(CellError::Value("PERCENT_DIFF(yeni, eski) 2 argüman alır".into()));
            }
            let a = eval_formula(&args[0], provider);
            let b = eval_formula(&args[1], provider);
            if let CellValue::Error(_) = a { return a; }
            if let CellValue::Error(_) = b { return b; }
            match (to_num(&a), to_num(&b)) {
                (Some(_), Some(old)) if old.abs() == 0.0 => CellValue::Error(CellError::DivZero),
                (Some(new_v), Some(old)) => CellValue::Number(((new_v - old) / old) * 100.0),
                _ => CellValue::Error(CellError::Value("Sayısal argüman gerekli".into())),
            }
        }
        "AVERAGE" => match flatten_numbers(args, provider) {
            Ok(nums) if !nums.is_empty() => CellValue::Number(nums.iter().sum::<f64>() / nums.len() as f64),
            Ok(_) => CellValue::Error(CellError::DivZero),
            Err(e) => CellValue::Error(e),
        },
        "MIN" => match flatten_numbers(args, provider) {
            Ok(nums) if !nums.is_empty() => CellValue::Number(nums.into_iter().fold(f64::INFINITY, f64::min)),
            Ok(_) => CellValue::Number(0.0),
            Err(e) => CellValue::Error(e),
        },
        "MAX" => match flatten_numbers(args, provider) {
            Ok(nums) if !nums.is_empty() => CellValue::Number(nums.into_iter().fold(f64::NEG_INFINITY, f64::max)),
            Ok(_) => CellValue::Number(0.0),
            Err(e) => CellValue::Error(e),
        },
        "MEDIAN" => match flatten_numbers(args, provider) {
            Ok(mut nums) if !nums.is_empty() => {
                nums.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let mid = nums.len() / 2;
                let m = if nums.len() % 2 == 1 {
                    nums[mid]
                } else {
                    (nums[mid - 1] + nums[mid]) * 0.5
                };
                CellValue::Number(m)
            }
            Ok(_) => CellValue::Error(CellError::Value("Boş aralık".into())),
            Err(e) => CellValue::Error(e),
        },
        "STDEV" | "VAR" | "STDEV.P" => match flatten_numbers(args, provider) {
            Ok(nums) => {
                let denom = if name == "STDEV.P" {
                    nums.len()
                } else {
                    nums.len().saturating_sub(1)
                };
                if denom == 0 {
                    return CellValue::Error(CellError::DivZero);
                }
                let mean = nums.iter().sum::<f64>() / nums.len() as f64;
                let var = nums.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / denom as f64;
                CellValue::Number(if name == "VAR" { var } else { var.sqrt() })
            }
            Err(e) => CellValue::Error(e),
        },
        "COUNT" => match flatten_numbers(args, provider) {
            Ok(nums) => CellValue::Number(nums.len() as f64),
            Err(e) => CellValue::Error(e),
        },
        "COUNTA" => match flatten_values(args, provider) {
            Ok(vals) => CellValue::Number(vals.iter().filter(|v| !v.is_empty()).count() as f64),
            Err(e) => CellValue::Error(e),
        },
        "IF" => {
            if !(2..=3).contains(&args.len()) {
                return CellValue::Error(CellError::Value("IF 2 veya 3 argüman alır".into()));
            }
            let cond = eval_formula(&args[0], provider);
            if let CellValue::Error(_) = cond { return cond; }
            match to_bool(&cond) {
                Some(true) => eval_formula(&args[1], provider),
                Some(false) => {
                    if args.len() == 3 {
                        eval_formula(&args[2], provider)
                    } else {
                        CellValue::Bool(false)
                    }
                }
                None => CellValue::Error(CellError::Value("Koşul mantıksal değil".into())),
            }
        }
        "IFERROR" => {
            if args.len() != 2 {
                return CellValue::Error(CellError::Value("IFERROR 2 argüman alır".into()));
            }
            let v = eval_formula(&args[0], provider);
            if matches!(v, CellValue::Error(_)) {
                eval_formula(&args[1], provider)
            } else {
                v
            }
        }
        "AND" => match flatten_values(args, provider) {
            Ok(vals) => {
                let mut res = true;
                for v in vals {
                    if let Some(b) = to_bool(&v) {
                        res &= b;
                    }
                }
                CellValue::Bool(res)
            }
            Err(e) => CellValue::Error(e),
        },
        "OR" => match flatten_values(args, provider) {
            Ok(vals) => {
                let mut res = false;
                for v in vals {
                    if let Some(b) = to_bool(&v) {
                        res |= b;
                    }
                }
                CellValue::Bool(res)
            }
            Err(e) => CellValue::Error(e),
        },
        "NOT" => {
            if args.len() != 1 {
                return CellValue::Error(CellError::Value("NOT 1 argüman alır".into()));
            }
            let v = eval_formula(&args[0], provider);
            match to_bool(&v) {
                Some(b) => CellValue::Bool(!b),
                None => CellValue::Error(CellError::Value("Mantıksal değer gerekli".into())),
            }
        }
        "PI" => CellValue::Number(std::f64::consts::PI),
        "ABS" | "SQRT" | "EXP" | "LN" | "LOG10" | "SIN" | "COS" | "TAN" | "ASIN" | "ACOS"
        | "ATAN" | "RADIANS" | "DEGREES" | "FLOOR" | "CEIL" | "SIGN" => {
            if args.len() != 1 {
                return CellValue::Error(CellError::Value(format!("{name} 1 argüman alır")));
            }
            let v = eval_formula(&args[0], provider);
            if let CellValue::Error(_) = v { return v; }
            let Some(x) = to_num(&v) else {
                return CellValue::Error(CellError::Value("Sayısal değer gerekli".into()));
            };
            let res = match name {
                "ABS" => x.abs(),
                "SQRT" => {
                    if x < 0.0 {
                        return CellValue::Error(CellError::Value("Negatif sayının karekökü".into()));
                    }
                    x.sqrt()
                }
                "EXP" => x.exp(),
                "LN" => x.ln(),
                "LOG10" => x.log10(),
                "SIN" => x.sin(),
                "COS" => x.cos(),
                "TAN" => x.tan(),
                "ASIN" => x.asin(),
                "ACOS" => x.acos(),
                "ATAN" => x.atan(),
                "RADIANS" => x.to_radians(),
                "DEGREES" => x.to_degrees(),
                "FLOOR" => x.floor(),
                "CEIL" => x.ceil(),
                "SIGN" => if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 0.0 },
                _ => unreachable!(),
            };
            if res.is_finite() {
                CellValue::Number(res)
            } else {
                CellValue::Error(CellError::Value("Tanımsız matematiksel sonuç".into()))
            }
        }
        "LOG" => {
            if !(1..=2).contains(&args.len()) {
                return CellValue::Error(CellError::Value("LOG(x, [taban])".into()));
            }
            let v = eval_formula(&args[0], provider);
            let Some(x) = to_num(&v) else { return CellValue::Error(CellError::Value("Sayı gerekli".into())); };
            let base = if args.len() == 2 {
                let b = eval_formula(&args[1], provider);
                to_num(&b).unwrap_or(10.0)
            } else {
                10.0
            };
            let res = x.log(base);
            if res.is_finite() { CellValue::Number(res) } else { CellValue::Error(CellError::Value("Tanımsız LOG".into())) }
        }
        "POW" | "MOD" | "ROUND" | "ATAN2" => {
            if args.len() != 2 {
                return CellValue::Error(CellError::Value(format!("{name} 2 argüman alır")));
            }
            let a = eval_formula(&args[0], provider);
            let b = eval_formula(&args[1], provider);
            if let CellValue::Error(_) = a { return a; }
            if let CellValue::Error(_) = b { return b; }
            let (Some(x), Some(y)) = (to_num(&a), to_num(&b)) else {
                return CellValue::Error(CellError::Value("Sayısal argüman gerekli".into()));
            };
            let res = match name {
                "POW" => x.powf(y),
                "MOD" => {
                    if y == 0.0 { return CellValue::Error(CellError::DivZero); }
                    x % y
                }
                "ROUND" => {
                    let factor = 10f64.powi(y.round() as i32);
                    (x * factor).round() / factor
                }
                "ATAN2" => y.atan2(x),
                _ => unreachable!(),
            };
            if res.is_finite() { CellValue::Number(res) } else { CellValue::Error(CellError::Value("Sayısal hata".into())) }
        }
        "SUMIF" => {
            if !(2..=3).contains(&args.len()) {
                return CellValue::Error(CellError::Value("SUMIF(aralık, ölçüt, [toplam_aralığı])".into()));
            }
            let crit_vals = match flatten_values(&args[0..1], provider) {
                Ok(v) => v,
                Err(e) => return CellValue::Error(e),
            };
            let crit = to_str(&eval_formula(&args[1], provider));
            let sum_vals = if args.len() == 3 {
                match flatten_values(&args[2..3], provider) {
                    Ok(v) => v,
                    Err(e) => return CellValue::Error(e),
                }
            } else {
                crit_vals.clone()
            };
            let mut total = 0.0;
            for (cv, sv) in crit_vals.iter().zip(sum_vals.iter()) {
                if matches_criteria(cv, &crit) {
                    if let Some(n) = sv.as_number() {
                        total += n;
                    }
                }
            }
            CellValue::Number(total)
        }
        "COUNTIF" => {
            if args.len() != 2 {
                return CellValue::Error(CellError::Value("COUNTIF(aralık, ölçüt)".into()));
            }
            let crit_vals = match flatten_values(&args[0..1], provider) {
                Ok(v) => v,
                Err(e) => return CellValue::Error(e),
            };
            let crit = to_str(&eval_formula(&args[1], provider));
            let count = crit_vals.iter().filter(|v| matches_criteria(v, &crit)).count();
            CellValue::Number(count as f64)
        }
        "SUMPRODUCT" => {
            if args.is_empty() {
                return CellValue::Error(CellError::Value("SUMPRODUCT en az 1 aralık alır".into()));
            }
            let mut arrays = Vec::new();
            for a in args {
                match eval_range_numbers_ordered(a, provider) {
                    Ok(v) => arrays.push(v),
                    Err(e) => return CellValue::Error(e),
                }
            }
            let len = arrays[0].len();
            let mut total = 0.0;
            for idx in 0..len {
                let mut prod = 1.0;
                for arr in &arrays {
                    prod *= arr.get(idx).copied().flatten().unwrap_or(0.0);
                }
                total += prod;
            }
            CellValue::Number(total)
        }
        "SLOPE" | "INTERCEPT" | "CORREL" | "R2" => {
            if args.len() != 2 {
                return CellValue::Error(CellError::Value(format!("{name}(Y_aralığı, X_aralığı)")));
            }
            let (xs, ys) = match paired_xy(&args[0], &args[1], provider) {
                Ok(p) => p,
                Err(e) => return CellValue::Error(e),
            };
            let n = xs.len();
            if n < 2 {
                return CellValue::Error(CellError::DivZero);
            }
            let mx = xs.iter().sum::<f64>() / n as f64;
            let my = ys.iter().sum::<f64>() / n as f64;
            let mut sxx = 0.0;
            let mut syy = 0.0;
            let mut sxy = 0.0;
            for (x, y) in xs.iter().zip(ys.iter()) {
                let dx = x - mx;
                let dy = y - my;
                sxx += dx * dx;
                syy += dy * dy;
                sxy += dx * dy;
            }
            if sxx.abs() < 1e-18 {
                return CellValue::Error(CellError::DivZero);
            }
            let slope = sxy / sxx;
            match name {
                "SLOPE" => CellValue::Number(slope),
                "INTERCEPT" => CellValue::Number(my - slope * mx),
                "CORREL" => {
                    if syy.abs() < 1e-18 {
                        return CellValue::Error(CellError::DivZero);
                    }
                    CellValue::Number(sxy / (sxx * syy).sqrt())
                }
                "R2" => {
                    if syy.abs() < 1e-18 {
                        return CellValue::Error(CellError::DivZero);
                    }
                    let r = sxy / (sxx * syy).sqrt();
                    CellValue::Number(r * r)
                }
                _ => unreachable!(),
            }
        }
        "TRAPZ" => {
            if args.len() != 2 {
                return CellValue::Error(CellError::Value("TRAPZ(X_aralığı, Y_aralığı)".into()));
            }
            // Note: TRAPZ takes (X, Y) in standard engineering order
            let (ys, xs) = match paired_xy(&args[0], &args[1], provider) {
                Ok(p) => p,
                Err(e) => return CellValue::Error(e),
            };
            // paired_xy returns (second_arg, first_arg) -> so xs is args[0] (X), ys is args[1] (Y)
            if xs.len() < 2 {
                return CellValue::Number(0.0);
            }
            let mut area = 0.0;
            for i in 1..xs.len() {
                area += 0.5 * (ys[i - 1] + ys[i]) * (xs[i] - xs[i - 1]);
            }
            CellValue::Number(area)
        }
        "VLOOKUP" => {
            if !(3..=4).contains(&args.len()) {
                return CellValue::Error(CellError::Value("VLOOKUP(aranan, tablo, sütun_no, [tam_eşleşme])".into()));
            }
            let needle = eval_formula(&args[0], provider);
            let FormulaExpr::RangeRef(table) = &args[1] else {
                return CellValue::Error(CellError::Value("VLOOKUP tablo aralığı bekler".into()));
            };
            let col_idx = match to_num(&eval_formula(&args[2], provider)) {
                Some(n) if n >= 1.0 => n as usize,
                _ => return CellValue::Error(CellError::Value("Geçersiz sütun indeksi".into())),
            };
            let target_col = table.start.col + col_idx - 1;
            if target_col > table.end.col {
                return CellValue::Error(CellError::Ref("Sütun indeksi tablo dışında".into()));
            }
            for row in table.start.row..=table.end.row {
                let candidate = provider.get_cell(table.sheet.as_deref(), CellCoord::new(row, table.start.col));
                if compare_values(&candidate, &needle) == std::cmp::Ordering::Equal {
                    return provider.get_cell(table.sheet.as_deref(), CellCoord::new(row, target_col));
                }
            }
            CellValue::Error(CellError::NotAvailable)
        }
        "INDEX" => {
            if !(2..=3).contains(&args.len()) {
                return CellValue::Error(CellError::Value("INDEX(aralık, satır, [sütun])".into()));
            }
            let FormulaExpr::RangeRef(r) = &args[0] else {
                return CellValue::Error(CellError::Value("INDEX aralık bekler".into()));
            };
            let row_off = to_num(&eval_formula(&args[1], provider)).unwrap_or(0.0) as usize;
            let col_off = if args.len() == 3 {
                to_num(&eval_formula(&args[2], provider)).unwrap_or(1.0) as usize
            } else {
                1
            };
            if row_off == 0 || col_off == 0 {
                return CellValue::Error(CellError::Ref("INDEX 1-tabanlıdır".into()));
            }
            let tr = r.start.row + row_off - 1;
            let tc = r.start.col + col_off - 1;
            if tr > r.end.row || tc > r.end.col {
                return CellValue::Error(CellError::Ref("INDEX aralık dışında".into()));
            }
            provider.get_cell(r.sheet.as_deref(), CellCoord::new(tr, tc))
        }
        "MATCH" => {
            if !(2..=3).contains(&args.len()) {
                return CellValue::Error(CellError::Value("MATCH(aranan, aralık, [tip])".into()));
            }
            let needle = eval_formula(&args[0], provider);
            let vals = match flatten_values(&args[1..2], provider) {
                Ok(v) => v,
                Err(e) => return CellValue::Error(e),
            };
            for (idx, v) in vals.iter().enumerate() {
                if compare_values(v, &needle) == std::cmp::Ordering::Equal {
                    return CellValue::Number((idx + 1) as f64);
                }
            }
            CellValue::Error(CellError::NotAvailable)
        }
        "CONCAT" => match flatten_values(args, provider) {
            Ok(vals) => CellValue::Text(vals.iter().map(to_str).collect()),
            Err(e) => CellValue::Error(e),
        },
        "LEN" => {
            if args.len() != 1 {
                return CellValue::Error(CellError::Value("LEN 1 argüman alır".into()));
            }
            let v = eval_formula(&args[0], provider);
            CellValue::Number(to_str(&v).chars().count() as f64)
        }
        other => CellValue::Error(CellError::Name(other.to_string())),
    }
}
