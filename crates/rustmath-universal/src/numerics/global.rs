//! Best-bound search over closed binary64 boxes, including integer coordinates.
use super::*;
use std::collections::BTreeMap;
struct Problem {
    vars: Vec<String>,
    root: Vec<I>,
    discrete: Vec<bool>,
    f: Tape,
    conditions: Vec<Tape>,
    tol: f64,
    budget: usize,
}
impl Problem {
    fn parse(op: &str, args: &[&str]) -> Run<Self> {
        let (src, spec, ints, cons, tol, count) = match (op, args) {
            ("bound", &[f, b, t, n]) => (f, b, "-", "-", t, n),
            ("mixed", &[f, b, i, c, t, n]) => (f, b, i, c, t, n),
            _ => return Err(syntax()),
        };
        let (vars, mut root) = bounds(spec)?;
        let mut discrete = vec![false; vars.len()];
        if ints != "-" {
            for name in ints.split(';') {
                let i = vars.iter().position(|v| v == name).ok_or_else(syntax)?;
                if root[i].abs().hi >= 4503599627370496. {
                    return Err(domain());
                }
                root[i] = I::new(root[i].lo.ceil(), root[i].hi.floor()).ok_or_else(domain)?;
                discrete[i] = true;
            }
        }
        let conditions = if cons == "-" {
            vec![]
        } else {
            cons.split(';')
                .map(|c| Tape::new(c, &vars))
                .collect::<Run<_>>()?
        };
        let tol = num(tol)?;
        if tol <= 0. || root.iter().any(|v| !v.width().is_finite()) {
            return Err(domain());
        }
        Ok(Self {
            f: Tape::new(src, &vars)?,
            conditions,
            vars,
            root,
            discrete,
            tol,
            budget: size(count, 50000)?,
        })
    }
    fn allowed(&self, b: &[I], strict: bool) -> Run<bool> {
        for c in &self.conditions {
            let (v, _) = c.interval(b, None)?;
            if (if strict { v.hi } else { v.lo }) > 0. {
                return Ok(false);
            }
        }
        Ok(true)
    }
    fn lower(&self, b: &[I]) -> Run<Option<f64>> {
        if !self.allowed(b, false)? {
            return Ok(None);
        }
        Ok(Some(self.f.interval(b, None)?.0.lo))
    }
    fn split(&self, b: &[I]) -> Option<[Vec<I>; 2]> {
        let (i, v) = b
            .iter()
            .enumerate()
            .filter(|(i, v)| v.lo < v.hi && (self.discrete[*i] || v.lo.next_up() < v.hi))
            .max_by(|a, b| a.1.width().total_cmp(&b.1.width()))?;
        let mut l = b.to_vec();
        let mut r = l.clone();
        if self.discrete[i] {
            let m = v.midpoint().floor();
            l[i].hi = m;
            r[i].lo = m + 1.;
        } else {
            let m = v.midpoint();
            l[i].hi = m;
            r[i].lo = m;
        }
        Some([l, r])
    }
    fn candidate(&self, b: &[I]) -> Vec<I> {
        b.iter()
            .zip(&self.discrete)
            .map(|(v, &d)| {
                point(if d {
                    v.midpoint().round()
                } else {
                    v.midpoint()
                })
            })
            .collect()
    }
}
fn order(x: f64) -> u64 {
    let v = x.to_bits();
    if x.is_sign_negative() {
        !v
    } else {
        v ^ (1 << 63)
    }
}
type Frontier = BTreeMap<(u64, usize), (f64, Vec<I>)>;
struct ResultBox {
    best: Vec<f64>,
    lower: f64,
    upper: f64,
    splits: Vec<usize>,
}
fn search(p: &Problem) -> Run<ResultBox> {
    let mut frontier = BTreeMap::new();
    let mut upper = f64::INFINITY;
    let mut best = vec![];
    let mut splits = vec![];
    let insert =
        |b: Vec<I>, id: usize, upper: &mut f64, best: &mut Vec<f64>, queue: &mut Frontier| -> Run {
            if let Some(lo) = p.lower(&b)? {
                if lo > *upper {
                    return Ok(());
                }
                let x = p.candidate(&b);
                if p.allowed(&x, true)? {
                    let hi = p.f.interval(&x, None)?.0.hi;
                    if hi < *upper {
                        *upper = hi;
                        *best = x.iter().map(|v| v.lo).collect()
                    }
                }
                queue.insert((order(lo), id), (lo, b));
            }
            Ok(())
        };
    insert(p.root.clone(), 0, &mut upper, &mut best, &mut frontier)?;
    loop {
        let Some(((_, id), (lower, b))) = frontier.pop_first() else {
            return Err(failed());
        };
        let children = p.split(&b);
        if (upper - lower).next_up() <= p.tol || splits.len() >= p.budget || children.is_none() {
            if best.is_empty() {
                return Err(failed());
            }
            return Ok(ResultBox {
                best,
                lower,
                upper,
                splits,
            });
        }
        let next = 1 + 2 * splits.len();
        splits.push(id);
        for (i, b) in children.unwrap().into_iter().enumerate() {
            insert(b, next + i, &mut upper, &mut best, &mut frontier)?;
        }
    }
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let p = Problem::parse(op, args)?;
    let r = search(&p)?;
    let gap = finite((r.upper - r.lower).next_up())?;
    a.variables = p.vars.clone();
    a.value = Some(r.upper);
    a.estimated_error = Some(gap);
    rows(
        a,
        vec![r.best.clone(), vec![r.lower, r.upper, gap]],
        "En düşük alt sınırla dallanma ve aralık elemesi",
    )?;
    a.step(format!("{} kutu bölündü", r.splits.len()));
    a.result = format!("{} ≤ min ≤ {}", r.lower, r.upper);
    if gap <= p.tol {
        let proof = Proof {
            best: r.best.iter().map(ToString::to_string).collect(),
            lower: r.lower.to_string(),
            upper: r.upper.to_string(),
            splits: r.splits,
        };
        replay(&p, &proof)?;
        a.components
            .push(vec![serde_json::to_string(&proof).map_err(|_| failed())?]);
        a.evidence = Evidence::Certified;
    } else {
        a.partial(
            Reason::IncompleteSearch,
            "İstenen küresel aralığa ulaşılamadı",
        )
    }
    Ok(())
}

// Decimal strings round-trip through f64::from_str independently of
// the caller's JSON floating point parser.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Proof {
    best: Vec<String>,
    lower: String,
    upper: String,
    splits: Vec<usize>,
}
// No optimization or priority queue in the verifier. Rebuild every leaf
// from the supplied partition and check coverage, feasibility and gap.
fn replay(p: &Problem, proof: &Proof) -> Run {
    let lo = num(&proof.lower)?;
    let hi = num(&proof.upper)?;
    if lo > hi
        || (hi - lo).next_up() > p.tol
        || proof.best.len() != p.vars.len()
        || proof.splits.len() > p.budget
    {
        return Err(failed());
    }
    let x = proof
        .best
        .iter()
        .map(|s| num(s).map(point))
        .collect::<Run<Vec<_>>>()?;
    for (j, v) in x.iter().enumerate() {
        if !p.root[j].contains(v.lo) || p.discrete[j] && v.lo.fract() != 0. {
            return Err(failed());
        }
    }
    if !p.allowed(&x, true)? || p.f.interval(&x, None)?.0.hi > hi {
        return Err(failed());
    }
    let mut leaves = BTreeMap::from([(0usize, p.root.clone())]);
    for (i, id) in proof.splits.iter().enumerate() {
        let b = leaves.remove(id).ok_or_else(failed)?;
        let [l, r] = p.split(&b).ok_or_else(failed)?;
        leaves.insert(2 * i + 1, l);
        leaves.insert(2 * i + 2, r);
    }
    for b in leaves.values() {
        if p.lower(b)?.is_some_and(|v| v < lo) {
            return Err(failed());
        }
    }
    Ok(())
}
/// Check the JSON in components[2][0] against a complete global(bound,...)
/// or global(mixed,...) command, including its requested absolute tolerance.
pub fn verify_minimum(command: &str, json: &str) -> bool {
    fn verify(s: &str, json: &str) -> Run {
        if s.len() > 4096
            || json.len() > 1_000_000
            || s.matches('^').count() > 64
            || s.chars().filter(|c| "+-*/".contains(*c)).count() > 128
        {
            return Err(limit());
        }
        let s = s
            .trim()
            .strip_prefix("global(")
            .and_then(|s| s.strip_suffix(')'))
            .ok_or_else(syntax)?;
        let args = plan::arguments(s)?;
        let (&op, args) = args.split_first().ok_or_else(syntax)?;
        let proof = serde_json::from_str(json).map_err(|_| syntax())?;
        replay(&Problem::parse(op, args)?, &proof)
    }
    verify(command, json).is_ok()
}
