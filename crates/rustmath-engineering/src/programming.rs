//! Sparse LP and mixed integer linear programming using microlp.
use crate::sparse::Csr;
use microlp::Problem;
pub use microlp::{ComparisonOp, Error, OptimizationDirection, SolutionStatus};

#[derive(Clone, Copy, Debug)]
pub enum Domain {
    Continuous(f64, f64),
    Integer(i32, i32),
    Binary,
}
#[derive(Debug)]
pub struct Assignment {
    pub values: Vec<f64>,
    pub objective: f64,
    pub status: SolutionStatus,
}

/// Optimize cᵀx subject to one comparison and right-hand side per row of A.
/// Bounds of continuous variables can be infinite. Check status before using the result.
pub fn solve(
    direction: OptimizationDirection,
    c: &[f64],
    domains: &[Domain],
    a: &Csr,
    rows: &[(ComparisonOp, f64)],
) -> Result<Assignment, Error> {
    if c.len() != domains.len()
        || a.storage().shape() != (rows.len(), c.len())
        || c.iter().any(|v| !v.is_finite())
    {
        return Err(Error::InvalidOperation(
            "Invalid objective or model dimensions".into(),
        ));
    }
    let mut model = Problem::new(direction);
    let mut vars = Vec::new();
    for (&coeff, &domain) in c.iter().zip(domains) {
        vars.push(match domain {
            Domain::Continuous(lo, hi)
                if lo <= hi && lo < f64::INFINITY && hi > f64::NEG_INFINITY =>
            {
                model.add_var(coeff, (lo, hi))
            }
            Domain::Integer(lo, hi) if lo <= hi => {
                model.add_integer_var(coeff, (lo.into(), hi.into()))
            }
            Domain::Binary => model.add_binary_var(coeff),
            _ => return Err(Error::InvalidOperation("Invalid variable bounds".into())),
        });
    }
    for (row, &(op, b)) in a.storage().outer_iterator().zip(rows) {
        if !b.is_finite() {
            return Err(Error::InvalidOperation("Nonfinite right-hand side".into()));
        }
        model.add_constraint(row.iter().map(|(j, &v)| (vars[j], v)), op, b);
    }
    let solution = model
        .solve()?
        .into_solution()
        .map_err(|_| Error::InternalError("Unexpected interruption without a time limit".into()))?;
    // microlp returns integer variables within its integrality tolerance.
    // Only replace the incumbent if rounding still satisfies every row.
    let mut values: Vec<_> = vars.into_iter().map(|v| solution.var_value(v)).collect();
    let mut objective = solution.objective();
    if domains.iter().any(|d| !matches!(d, Domain::Continuous(..))) {
        let mut rounded = values.clone();
        for (x, d) in rounded.iter_mut().zip(domains) {
            if !matches!(d, Domain::Continuous(..)) {
                *x = x.round();
            }
        }
        let valid = a.apply(&rounded).is_ok_and(|lhs| {
            lhs.iter().zip(rows).all(|(&l, &(op, r))| match op {
                ComparisonOp::Eq => l == r,
                ComparisonOp::Le => l <= r,
                ComparisonOp::Ge => l >= r,
            })
        });
        let cost = c.iter().zip(&rounded).map(|(ci, x)| ci * x).sum::<f64>();
        if valid && cost.is_finite() {
            values = rounded;
            objective = cost;
        }
    }
    Ok(Assignment {
        values,
        objective,
        status: solution.status(),
    })
}
