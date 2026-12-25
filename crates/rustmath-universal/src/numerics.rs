//! Numerical and global optimization commands. Expression arguments use
//! the same parser as the universal solver. Point data are finite f64.
use super::*;
use rm::{BigInt as Z, BigRational as Q, Interval as I};
mod batch;
mod complex;
#[cfg(all(windows, target_arch = "x86_64"))]
mod cuda;
mod global;
pub use global::verify_minimum;
mod inclusion;
mod optimize;
pub mod design;
mod sparse;
mod dense;
pub use dense::{blocked_mul, generalized_eigen, randomized_svd, LowRank};
pub use batch::{gpu_matvec, matvec};
pub use sparse::{Iteration, Sparse, SparseFactor, Preconditioner, Arnoldi};
pub(crate) mod tape;
pub use complex::BigComplex;
use tape::{Tape, bounds, checked, point};
pub(super) fn syntax() -> Fault {
    fail(
        Reason::Syntax,
        "Sayısal komutun argümanlarını ve boyutlarını kontrol edin",
    )
}
pub(super) fn domain() -> Fault {
    fail(
        Reason::Domain,
        "Tanım kümesi veya sonlu sayı koşulu sağlanmadı",
    )
}
fn unsupported() -> Fault {
    fail(Reason::UnsupportedForm, "Bu yöntem ifadeyi desteklemiyor")
}
fn failed() -> Fault {
    fail(
        Reason::NoConvergence,
        "Yakınsama veya artık denetimi başarısız",
    )
}
fn limit() -> Fault {
    fail(
        Reason::ResourceLimit,
        "İşlem bütçesi veya boyut sınırı aşıldı",
    )
}
fn finite(x: f64) -> Run<f64> {
    x.is_finite().then_some(x).ok_or_else(domain)
}
pub(super) fn num(s: &str) -> Run<f64> {
    finite(s.trim().parse().map_err(|_| syntax())?)
}
pub(super) fn vector(s: &str) -> Run<Vec<f64>> {
    s.split(';').map(num).collect()
}
pub(super) fn size(s: &str, max: usize) -> Run<usize> {
    let n = s.parse().map_err(|_| syntax())?;
    if n == 0 || n > max {
        return Err(limit());
    }
    Ok(n)
}
pub(super) fn rows(a: &mut Answer, data: Vec<Vec<f64>>, method: &str) -> Run {
    if data.is_empty() || data.iter().flatten().any(|v| !v.is_finite()) {
        return Err(failed());
    }
    a.components = data
        .iter()
        .map(|r| r.iter().map(ToString::to_string).collect())
        .collect();
    a.step(method);
    a.success(a.components[0].join(", "), Evidence::Numeric);
    Ok(())
}
pub(super) fn compute(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    let (&op, args) = args.split_first().ok_or_else(syntax)?;
    if q.task == Task::GlobalSearch {
        return match op {
            "milp" | "interior" | "sqp" | "sdp" | "socp" | "topology" | "shape" | "robust"
            | "stochastic" | "adjoint" => design::command(op, args, a),
            "de" | "cmaes" | "bayes" => optimize::heuristic(op, args, a),
            "lp" | "qp" => optimize::program(op, args, a),
            "pareto" => optimize::pareto(args, a),
            "bound" | "mixed" => global::command(op, args, a),
            "newton" | "krawczyk" => inclusion::command(op, args, a),
            _ => Err(syntax()),
        };
    }
    match op {
        "bounds" | "forward" | "reverse" => tape::command(op, args, a),
        "cg" | "bicgstab" | "lanczos" => sparse::command(op, args, a),
        "blocked" | "geigen" | "rsvd" => dense::command(op, args, a),
        "lu" | "cholesky" | "gmres" | "minres" | "arnoldi" | "restart" | "spmv" => {
            sparse::advanced(op, args, a)
        }
        "matvec" => batch::command(args, a),
        "stability" => batch::stability(args, a),
        "complex" => complex::command(args, a),
        _ => Err(syntax()),
    }
}
