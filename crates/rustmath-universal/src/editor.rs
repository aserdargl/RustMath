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
    pub fn explanation(&self) -> String {
        let mut lines = self.trace.clone();
        lines.extend(self.conditions.iter().map(|c| format!("Koşul: {c}")));
        if let Some(msg) = &self.message {
            lines.push(msg.clone())
        }
        lines.join("\n")
    }
}
