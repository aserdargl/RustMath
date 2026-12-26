use super::*;
use rm::{MathList, Node};

fn literal(s: &str) -> MathList {
    MathList::from_nodes(s.chars().map(Node::char_symbol).collect())
}
impl Answer {
    /// A presentation tree for the existing Qt and MathSheet editors.
    pub fn math(&self) -> MathList {
        if self.result.is_empty() {
            return MathList::new();
        }
        if let Some(e) = &self.expression {
            let mut list = rm::expr_to_mathlist(e);
            if self.task == Task::Integral {
                list.nodes.extend(literal(" + C").nodes);
            }
            return list;
        }
        if !self.roots.is_empty() {
            let mut list = literal(&self.variable);
            let multiple = self.roots.len() > 1;
            let exact = self.roots.iter().all(|z| z.exact.is_some());
            list.nodes.extend(
                literal(match (multiple, exact) {
                    (false, true) => " = ",
                    (false, false) => " ≈ ",
                    (true, true) => " ∈ {",
                    (true, false) => " ≈ {",
                })
                .nodes,
            );
            for (i, r) in self.roots.iter().enumerate() {
                if i != 0 {
                    list.nodes.extend(literal(", ").nodes);
                }
                let value = match &r.exact {
                    Some(s) => rm::parse_auto(s),
                    None if r.im == 0. => literal(&r.re.to_string()),
                    None => literal(&format!("{}{:+}i", r.re, r.im)),
                };
                list.nodes.extend(value.nodes);
            }
            if multiple {
                list.push(Node::char_symbol('}'))
            }
            return list;
        }
        if self.result.contains('\\')
            || self.task == Task::Evaluate && self.evidence == Evidence::Exact
        {
            rm::parse_auto(&self.result)
        } else {
            literal(&self.result)
        }
    }
    pub fn summary(&self) -> String {
        let status = match self.status {
            Status::Solved => "Çözüldü",
            Status::Partial => "Kısmi çözüm",
            Status::NoSolution => "Çözüm yok",
            Status::Unknown => "Belirsiz",
            Status::Unsupported => "Desteklenmiyor",
            Status::Invalid => "Geçersiz girdi",
            Status::Rejected => "Doğrulama başarısız",
        };
        let evidence = match self.evidence {
            Evidence::Exact => "Kesin",
            Evidence::Certified => "Sertifikalı",
            Evidence::Symbolic => "Sembolik",
            Evidence::Sampled => "Örneklerle kontrol edildi",
            Evidence::Numeric => "Sayısal",
            Evidence::Unchecked => "Doğrulanmadı",
        };
        format!("{status} · {evidence}")
    }
    pub fn explanation(&self) -> String {
        let mut lines = vec![self.summary()];
        if let Some(form) = self.form {
            lines.push(
                match form {
                    SolutionForm::Closed => "Kapalı biçim",
                    SolutionForm::Implicit => "Örtük bağıntı",
                    SolutionForm::Series => "Seri",
                    SolutionForm::Numerical => "Sayısal yaklaşım",
                }
                .into(),
            );
        }
        if let Some(o) = &self.optimization {
            lines.push(format!(
                "Yakınsayan başlangıçlar {}/{} · En büyük kısıt ihlali {:.3e}",
                o.converged_starts, o.starts, o.max_violation
            ));
        }
        if let Some(r) = &self.rounding {
            lines.push(format!("{} ondalık basamak · {:?}", r.digits, r.mode));
        }
        lines.extend(self.trace.iter().cloned());
        if self.assurance.complete == Some(true) {
            lines.push("Çözüm kümesinin eksiksizliği doğrulandı".into());
        }
        lines.extend(self.assurance.warnings.iter().map(|w| format!("Uyarı: {w}")));
        lines.extend(self.conditions.iter().map(|c| format!("Koşul: {c}")));
        if let Some(msg) = &self.message {
            lines.push(msg.clone())
        }
        lines.join("\n")
    }
}
