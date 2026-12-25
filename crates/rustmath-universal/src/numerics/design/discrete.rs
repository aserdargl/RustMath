use super::*;
use microlp::{ComparisonOp, OptimizationDirection, Problem, SolutionStatus, SolveOptions};
#[derive(Clone, Copy)]
pub enum Variable {
    Continuous(f64, f64),
    Integer(i32, i32),
    Binary,
}
/// Sparse inequality Σ aⱼ xⱼ ≤ rhs. Repeated indices are added.
pub struct LinearRow {
    pub terms: Vec<(usize, f64)>,
    pub rhs: f64,
}
pub struct MixedModel {
    pub cost: Vec<f64>,
    pub variables: Vec<Variable>,
    pub constraints: Vec<LinearRow>,
}
pub struct Incumbent {
    pub x: Vec<f64>,
    pub cost: f64,
    pub optimal: bool,
    pub nodes: u64,
    pub gap: Option<f64>,
}
impl MixedModel {
    pub fn solve(&self, node_budget: u64, relative_gap: f64) -> Result<Incumbent, String> {
        let n = self.cost.len();
        if n == 0
            || self.variables.len() != n
            || !good(&self.cost)
            || node_budget == 0
            || !relative_gap.is_finite()
            || relative_gap < 0.
        {
            return Err("Invalid model".into());
        }
        let mut model = Problem::new(OptimizationDirection::Minimize);
        let mut cols = Vec::with_capacity(n);
        for (&c, &v) in self.cost.iter().zip(&self.variables) {
            cols.push(match v {
                Variable::Binary => model.add_binary_var(c),
                Variable::Integer(l, h) if l <= h => model.add_integer_var(c, (l.into(), h.into())),
                Variable::Continuous(l, h)
                    if l <= h && l < f64::INFINITY && h > f64::NEG_INFINITY =>
                {
                    model.add_var(c, (l, h))
                }
                _ => return Err("Invalid variable bounds".into()),
            })
        }
        for row in &self.constraints {
            rm::limits::tick();
            if !row.rhs.is_finite() {
                return Err("Nonfinite RHS".into());
            }
            let mut merged = BTreeMap::new();
            for &(i, c) in &row.terms {
                if i >= n || !c.is_finite() {
                    return Err("Invalid sparse coefficient".into());
                }
                let x = merged.entry(i).or_insert(0f64);
                *x += c;
                if !x.is_finite() {
                    return Err("Coefficient overflow".into());
                }
            }
            model.add_constraint(
                merged
                    .into_iter()
                    .filter(|p| p.1 != 0.)
                    .map(|(j, v)| (cols[j], v)),
                ComparisonOp::Le,
                row.rhs,
            );
        }
        let mut options = SolveOptions::default();
        options.node_limit = Some(node_budget);
        options.mip_gap = relative_gap;
        let result = model.solve_with(options).map_err(|e| e.to_string())?;
        let sol = result
            .solution()
            .ok_or("Budget exhausted before a feasible solution")?;
        let mut x = vec![];
        for (&v, &col) in self.variables.iter().zip(&cols) {
            let y = sol.var_value(col);
            let (lo, hi, z) = match v {
                Variable::Continuous(l, h) => (l, h, y),
                Variable::Integer(l, h) => (l as f64, h as f64, y.round()),
                Variable::Binary => (0., 1., y.round()),
            };
            if !y.is_finite() || (y - z).abs() > 1e-6 || z < lo - 1e-7 || z > hi + 1e-7 {
                return Err("Variable verification failed".into());
            }
            x.push(z);
        }
        for r in &self.constraints {
            let y = r.terms.iter().map(|&(j, c)| c * x[j]).sum::<f64>();
            if !y.is_finite() || y > r.rhs + 1e-7 * (1. + r.rhs.abs()) {
                return Err("Constraint verification failed".into());
            }
        }
        let cost = dot(&self.cost, &x);
        if !cost.is_finite() || (cost - sol.objective()).abs() > 1e-6 * (1. + cost.abs()) {
            return Err("Cost mismatch".into());
        }
        let stats = sol.stats();
        Ok(Incumbent {
            x,
            cost,
            optimal: matches!(sol.status(), SolutionStatus::Optimal),
            nodes: stats.nodes_solved,
            gap: stats.gap,
        })
    }
}
fn variables(s: &str) -> Run<Vec<Variable>> {
    s.split(';')
        .map(|v| match v.split(':').collect::<Vec<_>>().as_slice() {
            ["b"] => Ok(Variable::Binary),
            ["i", l, h] => Ok(Variable::Integer(
                l.parse().map_err(|_| syntax())?,
                h.parse().map_err(|_| syntax())?,
            )),
            ["c", l, h] => Ok(Variable::Continuous(num(l)?, num(h)?)),
            _ => Err(syntax()),
        })
        .collect()
}
fn constraints(s: &str, n: usize) -> Run<Vec<LinearRow>> {
    if s == "none" {
        return Ok(vec![]);
    }
    s.split('|')
        .map(|row| {
            let (coefs, rhs) = row.split_once("<=").ok_or_else(syntax)?;
            let c = vector(coefs)?;
            if c.len() != n {
                return Err(syntax());
            }
            Ok(LinearRow {
                terms: c.into_iter().enumerate().filter(|t| t.1 != 0.).collect(),
                rhs: num(rhs)?,
            })
        })
        .collect()
}
pub(super) fn command(op: &str, args: &[&str], a: &mut Answer) -> Run {
    let [cost, spec, cons, rest @ ..] = args else {
        return Err(syntax());
    };
    let mut variables = variables(spec)?;
    let n = variables.len();
    let mut constraints = constraints(cons, n)?;
    let scenarios = matrix(cost)?;
    if scenarios[0].len() != n {
        return Err(syntax());
    }
    let mut budget = 100000;
    let mut gap = 0.;
    let cost = match (op, rest) {
        ("milp", [nodes, tol]) if scenarios.len() == 1 => {
            budget = size(nodes, 1000000)? as u64;
            gap = num(tol)?;
            scenarios[0].clone()
        }
        ("robust", []) => {
            variables.push(Variable::Continuous(f64::NEG_INFINITY, f64::INFINITY));
            for c in &scenarios {
                constraints.push(LinearRow {
                    terms: c.iter().copied().enumerate().chain([(n, -1.)]).collect(),
                    rhs: 0.,
                })
            }
            let mut c = vec![0.; n];
            c.push(1.);
            c
        }
        ("stochastic", [weights]) => {
            let w = vector(weights)?;
            if w.len() != scenarios.len()
                || w.iter().any(|x| *x < 0.)
                || (w.iter().sum::<f64>() - 1.).abs() > 1e-10
            {
                return Err(domain());
            }
            (0..n)
                .map(|j| scenarios.iter().zip(&w).map(|(r, v)| r[j] * v).sum())
                .collect()
        }
        _ => return Err(syntax()),
    };
    let sol = MixedModel {
        cost,
        variables,
        constraints,
    }
    .solve(budget, gap)
    .map_err(|s| fail(Reason::NoConvergence, s))?;
    let x = sol.x[..n].to_vec();
    let mut info = vec![sol.nodes as f64];
    if let Some(g) = sol.gap.filter(|g| g.is_finite()) {
        info.push(g)
    }
    report(a, x.clone(), sol.cost, info, op)?;
    if op != "milp" {
        let costs = scenarios
            .iter()
            .map(|c| finite(dot(c, &x)).map(|y| y.to_string()))
            .collect::<Run<Vec<_>>>()?;
        a.components.push(costs)
    }
    if !sol.optimal {
        a.partial(Reason::IncompleteSearch, "Feasible incumbent only")
    }
    Ok(())
}
