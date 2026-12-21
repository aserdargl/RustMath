//! Decides whether accepted Lean code proves something.
//!
//! Lean exits successfully for an empty file, for definitions alone and for proofs from a
//! user-written `axiom`, so a clean run is not enough. The audit requires a theorem and asks
//! Lean, with `#print axioms`, what each one rests on. It catches mistakes and generated
//! shortcuts; it is no sandbox for hostile metaprograms.

const TRUSTED_AXIOMS: [&str; 3] = ["propext", "Classical.choice", "Quot.sound"];

/// Words that leave a proof open or bypass the kernel. `example` has no name to audit
/// afterwards, so these are refused in the source.
const REFUSED: [&str; 9] = [
    "axiom",
    "sorry",
    "sorryAx",
    "admit",
    "native_decide",
    "run_cmd",
    "run_elab",
    "run_meta",
    "#exit",
];

pub(crate) struct Audit {
    theorems: Vec<String>,
    problem: Option<String>,
}

impl Audit {
    pub(crate) fn new(code: &str) -> Self {
        let words = words(code);
        let mut scopes: Vec<Option<&str>> = Vec::new();
        let mut theorems = Vec::new();
        let mut has_example = false;
        for (i, word) in words.iter().enumerate() {
            let next = words.get(i + 1).map(String::as_str);
            match word.as_str() {
                "namespace" => scopes.push(next),
                "section" | "mutual" => scopes.push(None),
                "end" => {
                    scopes.pop();
                }
                "theorem" | "lemma" => {
                    let Some(name) = next else { continue };
                    let name = name.trim_end_matches('.');
                    theorems.push(match name.strip_prefix("_root_.") {
                        Some(root) => root.to_string(),
                        None => scopes.iter().flatten().copied().chain([name]).collect::<Vec<_>>().join("."),
                    });
                }
                "example" => has_example = true,
                _ => {}
            }
        }
        let refused = words.iter().find(|word| {
            REFUSED.contains(&word.as_str()) || word.starts_with("debug.") || *word == "warn.sorry"
        });
        let problem = match refused {
            Some(word) => Some(format!("Doğrulanmadı: `{word}` kullanan kod kanıt sayılmaz.")),
            None if theorems.is_empty() && !has_example => {
                Some("Doğrulanmadı: kodda kanıtlanan bir teorem yok.".into())
            }
            None => None,
        };
        Self { theorems, problem }
    }

    /// The code followed by one axiom query per theorem, and the number of original lines.
    pub(crate) fn instrument(&self, code: &str) -> (String, usize) {
        let mut out = code.to_string();
        if !out.ends_with('\n') {
            out.push('\n');
        }
        let lines = out.matches('\n').count();
        for name in &self.theorems {
            out.push_str(&format!("#print axioms {name}\n"));
        }
        (out, lines)
    }

    /// Why the theorems are not established, given Lean's answers to the axiom queries.
    pub(crate) fn objection(&self, answers: &str) -> Option<String> {
        if self.problem.is_some() {
            return self.problem.clone();
        }
        let answers = answers.split_whitespace().collect::<Vec<_>>().join(" ");
        for name in &self.theorems {
            if answers.contains(&format!("'{name}' does not depend on any axioms")) {
                continue;
            }
            let list = answers
                .split_once(&format!("'{name}' depends on axioms: ["))
                .and_then(|(_, rest)| rest.split_once(']'));
            let Some((axioms, _)) = list else {
                return Some(format!("Doğrulanmadı: `{name}` teoreminin dayandığı aksiyomlar okunamadı."));
            };
            if let Some(extra) = axioms.split(',').map(str::trim).find(|a| !TRUSTED_AXIOMS.contains(a)) {
                return Some(format!("Doğrulanmadı: `{name}` teoremi `{extra}` aksiyomuna dayanıyor."));
            }
        }
        None
    }
}

/// Identifiers and keywords of Lean source, without comments and string literals.
fn words(code: &str) -> Vec<String> {
    let chars: Vec<char> = code.chars().collect();
    let at = |i: usize| chars.get(i).copied().unwrap_or('\0');
    let mut out = Vec::new();
    let mut word = String::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c == '«' {
            while i < chars.len() && chars[i] != '»' {
                word.push(chars[i]);
                i += 1;
            }
            word.push('»');
            i += 1;
            continue;
        }
        if c.is_alphanumeric() || matches!(c, '_' | '.' | '#' | '!' | '?') || (c == '\'' && !word.is_empty()) {
            word.push(c);
            i += 1;
            continue;
        }
        if !word.is_empty() {
            out.push(std::mem::take(&mut word));
        }
        if c == '-' && at(i + 1) == '-' {
            while i < chars.len() && chars[i] != '\n' {
                i += 1;
            }
        } else if c == '/' && at(i + 1) == '-' {
            let mut depth = 1;
            i += 2;
            while i < chars.len() && depth > 0 {
                if chars[i] == '/' && at(i + 1) == '-' {
                    depth += 1;
                    i += 2;
                } else if chars[i] == '-' && at(i + 1) == '/' {
                    depth -= 1;
                    i += 2;
                } else {
                    i += 1;
                }
            }
        } else if c == '\'' && at(i + 1) == '"' && at(i + 2) == '\'' {
            i += 3;
        } else if c == '"' {
            i += 1;
            while i < chars.len() && chars[i] != '"' {
                i += if chars[i] == '\\' { 2 } else { 1 };
            }
            i += 1;
        } else {
            i += 1;
        }
    }
    if !word.is_empty() {
        out.push(word);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn code_without_a_finished_theorem_is_refused() {
        for code in [
            "",
            "def x := 1",
            "-- theorem t : True := trivial",
            "/- theorem /- a -/ t -/ #check Nat",
            "axiom cheat : False\ntheorem t : 1 = 2 := cheat.elim",
            "set_option warn.sorry false\ntheorem t : 1 = 2 := by sorry",
            "example : 5 < 6 := by native_decide",
            "example : 1 = 1 := rfl\n#exit",
        ] {
            assert!(Audit::new(code).objection("").is_some(), "{code}");
        }
        assert!(Audit::new("example : 1 = 1 := rfl").objection("").is_none());
        // A word inside a comment or string is harmless.
        assert!(Audit::new("-- no sorry here\nexample : \"axiom\" = \"axiom\" := rfl").objection("").is_none());
    }

    #[test]
    fn theorem_names_follow_namespaces() {
        let code = "namespace A\nsection\ntheorem x : True := trivial\nend\nend A\n\
                    lemma y.{u} : True := trivial\nnamespace B\ntheorem _root_.z' : True := trivial";
        assert_eq!(Audit::new(code).theorems, ["A.x", "y", "z'"]);
        let (out, lines) = Audit::new("theorem t : True := trivial").instrument("theorem t : True := trivial");
        assert_eq!((out.as_str(), lines), ("theorem t : True := trivial\n#print axioms t\n", 1));
    }

    #[test]
    fn only_standard_axioms_are_trusted() {
        let audit = Audit::new("theorem t : True := trivial");
        assert!(audit.objection("'t' does not depend on any axioms").is_none());
        assert!(audit.objection("'t' depends on axioms: [propext,\n Classical.choice,\n Quot.sound]").is_none());
        assert!(audit.objection("'t' depends on axioms: [propext, sorryAx]").unwrap().contains("sorryAx"));
        assert!(audit.objection("").is_some());
    }
}
