//! Rust and C++ functions that return a formula and its derivatives, with common
//! subexpressions computed once.
use std::collections::HashMap;
use std::fmt::Write;

use crate::build::free_vars;
use crate::cas::{Expr, differentiate, simplify};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Language {
    Rust,
    Cpp,
}

struct Emitter {
    language: Language,
    /// Uses of every compound node.
    uses: HashMap<String, usize>,
    names: HashMap<String, String>,
    body: String,
}

fn leaf(e: &Expr) -> bool {
    matches!(e, Expr::Num(_) | Expr::Var(_) | Expr::ExactInt(_))
}

impl Emitter {
    fn count(&mut self, e: &Expr) {
        if leaf(e) {
            return;
        }
        let uses = self.uses.entry(format!("{e:?}")).or_insert(0);
        *uses += 1;
        if *uses > 1 {
            return;
        }
        e.map_children(&mut |c| {
            self.count(c);
            Expr::Num(0.0)
        });
    }

    fn write(&mut self, e: &Expr) -> Result<String, String> {
        let key = format!("{e:?}");
        if let Some(name) = self.names.get(&key) {
            return Ok(name.clone());
        }
        let text = self.formula(e)?;
        if leaf(e) || self.uses.get(&key).copied().unwrap_or(0) < 2 {
            return Ok(text);
        }
        let name = format!("t{}", self.names.len());
        let word = if self.language == Language::Rust { "let" } else { "const double" };
        let _ = writeln!(self.body, "    {word} {name} = {text};");
        self.names.insert(key, name.clone());
        Ok(name)
    }

    fn number(&self, x: f64) -> Result<String, String> {
        if !x.is_finite() {
            return Err("Sonsuz sabit koda çevrilemez".into());
        }
        let text = format!("{x:?}");
        let text = if text.contains(['.', 'e']) { text } else { format!("{text}.0") };
        Ok(if x < 0.0 { format!("({text})") } else { text })
    }

    fn method(&self, x: &str, rust: &str, cpp: &str) -> String {
        match self.language {
            Language::Rust => format!("({x}).{rust}()"),
            Language::Cpp => format!("std::{cpp}({x})"),
        }
    }

    fn formula(&mut self, e: &Expr) -> Result<String, String> {
        let rust = self.language == Language::Rust;
        Ok(match e {
            Expr::Num(x) => self.number(*x)?,
            Expr::ExactInt(s) => self.number(s.parse().map_err(|_| "Tam sayı okunamadı")?)?,
            Expr::Var(name) => match name.as_str() {
                "pi" | "π" => if rust { "std::f64::consts::PI" } else { "3.141592653589793" }.into(),
                "e" => if rust { "std::f64::consts::E" } else { "2.718281828459045" }.into(),
                _ => identifier(name)?,
            },
            Expr::Neg(a) => format!("(-{})", self.write(a)?),
            Expr::Add(a, b) => format!("({} + {})", self.write(a)?, self.write(b)?),
            Expr::Sub(a, b) => format!("({} - {})", self.write(a)?, self.write(b)?),
            Expr::Mul(a, b) => format!("({} * {})", self.write(a)?, self.write(b)?),
            Expr::Div(a, b) => format!("({} / {})", self.write(a)?, self.write(b)?),
            Expr::Abs(a) => {
                let x = self.write(a)?;
                self.method(&x, "abs", "abs")
            }
            Expr::Pow(a, k) => {
                if matches!(&**a, Expr::Var(v) if v == "e") {
                    let x = self.write(k)?;
                    return Ok(self.method(&x, "exp", "exp"));
                }
                let x = self.write(a)?;
                match &**k {
                    Expr::Num(p) if *p == 2.0 && leaf(a) => format!("({x} * {x})"),
                    Expr::Num(p) if p.fract() == 0.0 && p.abs() < 1024.0 => {
                        if rust { format!("({x}).powi({p})") } else { format!("std::pow({x}, {p})") }
                    }
                    _ => {
                        let p = self.write(k)?;
                        if rust { format!("({x}).powf({p})") } else { format!("std::pow({x}, {p})") }
                    }
                }
            }
            Expr::Call(f, u) => {
                let x = self.write(u)?;
                let (r, c) = match f.as_str() {
                    "sin" | "cos" | "tan" | "sinh" | "cosh" | "tanh" | "sqrt" | "exp" | "cbrt" => (f.as_str(), f.as_str()),
                    "ln" => ("ln", "log"),
                    "log10" => ("log10", "log10"),
                    "log2" => ("log2", "log2"),
                    "abs" => ("abs", "abs"),
                    "arcsin" | "asin" => ("asin", "asin"),
                    "arccos" | "acos" => ("acos", "acos"),
                    "arctan" | "atan" => ("atan", "atan"),
                    "asinh" | "arsinh" => ("asinh", "asinh"),
                    "acosh" | "arcosh" => ("acosh", "acosh"),
                    "atanh" | "artanh" => ("atanh", "atanh"),
                    "sec" => return Ok(format!("(1.0 / {})", self.method(&x, "cos", "cos"))),
                    "csc" => return Ok(format!("(1.0 / {})", self.method(&x, "sin", "sin"))),
                    "cot" => return Ok(format!("(1.0 / {})", self.method(&x, "tan", "tan"))),
                    "sgn" | "sign" => return Ok(if rust { format!("(if {x} > 0.0 {{ 1.0 }} else if {x} < 0.0 {{ -1.0 }} else {{ 0.0 }})") } else { format!("(({x} > 0.0) - ({x} < 0.0))") }),
                    other => return Err(format!("'{other}' fonksiyonunun {} karşılığı yok", if rust { "Rust" } else { "C++" })),
                };
                self.method(&x, r, c)
            }
            _ => return Err("Bu ifade türü koda çevrilemiyor".into()),
        })
    }
}

fn identifier(name: &str) -> Result<String, String> {
    let name = crate::codegen::normalize_ident(name);
    let reserved = ["fn", "let", "if", "for", "in", "as", "do", "int", "new", "this", "self", "type", "double", "return", "const"];
    let clash = name.strip_prefix('t').is_some_and(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()));
    if name.is_empty() || !name.is_ascii() {
        return Err(format!("'{name}' kodda kullanılabilecek bir ad değil"));
    }
    Ok(if clash || reserved.contains(&name.as_str()) { format!("{name}_") } else { name })
}

/// Function that returns `[f, ∂f/∂x₁, …]` for the variables in `by`.
pub fn generate(f: &Expr, by: &[String], name: &str, language: Language) -> Result<String, String> {
    let f = simplify(&crate::units::to_si(f)?);
    let mut outputs = vec![f.clone()];
    for x in by {
        outputs.push(simplify(&differentiate(&f, x)?));
    }
    let mut em = Emitter { language, uses: HashMap::new(), names: HashMap::new(), body: String::new() };
    for e in &outputs {
        em.count(e);
    }
    let results: Vec<String> = outputs.iter().map(|e| em.write(e)).collect::<Result<_, _>>()?;
    let mut names: Vec<String> = free_vars(&f).into_iter().chain(by.iter().cloned()).map(|v| identifier(&v)).collect::<Result<_, _>>()?;
    names.sort();
    names.dedup();
    let size = outputs.len();
    let order = std::iter::once("f".to_string()).chain(by.iter().map(|x| format!("df/d{x}"))).collect::<Vec<_>>().join(", ");
    let list = results.join(",\n        ");
    Ok(match language {
        Language::Rust => format!(
            "/// Returns [{order}].\npub fn {name}({}) -> [f64; {size}] {{\n{}    [\n        {list},\n    ]\n}}",
            names.iter().map(|v| format!("{v}: f64")).collect::<Vec<_>>().join(", "),
            em.body
        ),
        Language::Cpp => format!(
            "#include <array>\n#include <cmath>\n\n// Returns {{{order}}}.\nstd::array<double, {size}> {name}({}) {{\n{}    return {{\n        {list}\n    }};\n}}",
            names.iter().map(|v| format!("double {v}")).collect::<Vec<_>>().join(", "),
            em.body
        ),
    })
}
