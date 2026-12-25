//! Bounded, deterministic batch execution. Results retain input order.
use super::{Answer, Request, run_with_limits};
use rustmath_core::limits::Cancel;
use std::time::Duration;

/// Bound the number of simultaneous requests and keep the same per-request
/// solver timeout on all workers. WebAssembly has no OS threads here.
pub fn run_batch(
    requests: Vec<Request>,
    jobs: usize,
    timeout: Option<Duration>,
    cancel: &Cancel,
) -> Vec<(Answer, u128)> {
    let solve = |q| {
        #[cfg(not(target_family = "wasm"))]
        let start = std::time::Instant::now();
        let a = run_with_limits(q, timeout, cancel);
        #[cfg(not(target_family = "wasm"))]
        let ns = start.elapsed().as_nanos();
        #[cfg(target_family = "wasm")]
        let ns = 0;
        (a, ns)
    };
    let jobs = jobs.clamp(1, 32).min(requests.len());
    if jobs < 2 || cfg!(target_family = "wasm") {
        return requests.into_iter().map(solve).collect();
    }
    let mut queue: Vec<_> = requests.into_iter().enumerate().collect();
    // Dispatch the most expensive tasks first so a single slow task is
    // less likely to keep all other workers idle at the end of the batch.
    queue.sort_by_cached_key(|(_, q)| {
        let factor = if q.input.starts_with("ode(") || q.input.starts_with("integrate(") {
            8
        } else {
            1
        };
        q.input.len().saturating_mul(factor)
    });
    let queue = std::sync::Mutex::new(queue);
    let mut answers = std::thread::scope(|scope| {
        let mut workers = Vec::new();
        for _ in 0..jobs {
            workers.push(scope.spawn(|| {
                let mut out = vec![];
                loop {
                    let next = queue.lock().unwrap().pop();
                    let Some((i, q)) = next else { break };
                    out.push((i, solve(q)));
                }
                out
            }));
        }
        workers
            .into_iter()
            .flat_map(|w| w.join().unwrap())
            .collect::<Vec<_>>()
    });
    answers.sort_unstable_by_key(|v| v.0);
    answers.into_iter().map(|(_, a)| a).collect()
}

mod graph;
#[cfg(all(
    feature = "native-jit",
    target_arch = "x86_64",
    not(target_family = "wasm")
))]
mod native;
use graph::{Node, Op::*};
use rustmath_core::Expr;
use std::collections::HashMap;

/// Limits apply to one compiled expression and each individual evaluation
/// batch. Bytes cover planned graph, scratch and cache storage, not RSS.
#[derive(Clone, Copy, Debug)]
pub struct Budget {
    pub max_bytes: usize,
    pub max_nodes: usize,
    pub max_ops: usize,
}
impl Default for Budget {
    fn default() -> Self {
        Self {
            max_bytes: 8 << 20,
            max_nodes: 4096,
            max_ops: 50_000_000,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    Unsupported,
    Budget,
    Domain,
    Cancelled,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Backend {
    Dag,
    Native,
}
#[derive(Clone, Copy, Debug)]
pub struct Stats {
    pub visits: usize,
    pub nodes: usize,
    pub enodes: usize,
    pub cost: usize,
    pub backend: Backend,
}
/// Immutable reusable program. Repeated subtrees share one slot per point.
pub struct Program {
    nodes: Vec<Node>,
    budget: Budget,
    stats: Stats,
    #[cfg(all(
        feature = "native-jit",
        target_arch = "x86_64",
        not(target_family = "wasm")
    ))]
    native: Option<native::Kernel>,
}
impl Program {
    pub fn compile(
        expr: &Expr,
        var: &str,
        expected_points: usize,
        budget: Budget,
    ) -> Result<Self, Error> {
        let (nodes, visits, enodes) = graph::extract(expr, var, budget)?;
        let cost = nodes.iter().map(|n| 1 + n.cost()).sum::<usize>();
        let count = nodes.len();
        // Amortize native code generation only for hot arithmetic loops.
        #[cfg(all(
            feature = "native-jit",
            target_arch = "x86_64",
            not(target_family = "wasm")
        ))]
        let native = (count >= 3
            && cost.saturating_mul(expected_points) >= 32768
            && budget.max_bytes >= 65536 + count * 768
            && nodes
                .iter()
                .all(|n| matches!(n.0, X | Lit(_) | Add | Sub | Mul | Div | Square | Sqrt)))
        .then(|| native::Kernel::build(&nodes))
        .flatten();
        #[cfg(all(
            feature = "native-jit",
            target_arch = "x86_64",
            not(target_family = "wasm")
        ))]
        let backend = if native.is_some() {
            Backend::Native
        } else {
            Backend::Dag
        };
        #[cfg(not(all(
            feature = "native-jit",
            target_arch = "x86_64",
            not(target_family = "wasm")
        )))]
        let backend = {
            let _ = expected_points;
            Backend::Dag
        };
        Ok(Self {
            stats: Stats {
                nodes: count,
                visits,
                enodes,
                cost,
                backend,
            },
            nodes,
            budget,
            #[cfg(all(
                feature = "native-jit",
                target_arch = "x86_64",
                not(target_family = "wasm")
            ))]
            native,
        })
    }
    pub fn stats(&self) -> Stats {
        self.stats
    }
    fn point(&self, x: f64, slots: &mut [f64]) -> Result<f64, Error> {
        if !x.is_finite() {
            return Err(Error::Domain);
        }
        #[cfg(all(
            feature = "native-jit",
            target_arch = "x86_64",
            not(target_family = "wasm")
        ))]
        if let Some(code) = &self.native {
            code.run(x, slots);
            if slots.iter().any(|v| !v.is_finite()) {
                return Err(Error::Domain);
            }
            return Ok(slots[slots.len() - 1]);
        }
        for (i, &Node(op, a, b)) in self.nodes.iter().enumerate() {
            let v = match op {
                X => x,
                Lit(k) => f64::from_bits(k),
                Add => slots[a] + slots[b],
                Sub => slots[a] - slots[b],
                Mul => slots[a] * slots[b],
                Div => slots[a] / slots[b],
                Neg => -slots[a],
                Square => slots[a] * slots[a],
                Sin => slots[a].sin(),
                Cos => slots[a].cos(),
                Exp => slots[a].exp(),
                Sqrt => slots[a].sqrt(),
                Ln => slots[a].ln(),
            };
            if !v.is_finite() {
                return Err(Error::Domain);
            }
            slots[i] = v;
        }
        Ok(slots[slots.len() - 1])
    }

    /// Evaluate a vector with a batch-local, bit-exact cache. A budget
    /// failure never returns a prefix as if it were a complete answer.
    pub fn evaluate(&self, xs: &[f64], cancel: &Cancel) -> Result<Vec<f64>, Error> {
        if cancel.is_cancelled() {
            return Err(Error::Cancelled);
        }
        if xs.len() > self.budget.max_ops || xs.len() > self.budget.max_bytes / 8 {
            return Err(Error::Budget);
        }
        // Strictly increasing grids never reuse a point. Skip hashing and
        // reserve only the output array on this common plotting path.
        let cache = !xs.windows(2).all(|w| w[0] < w[1]);
        self.apply(xs.len(), |i| xs[i], cache, cancel)
    }
    pub(super) fn apply(
        &self,
        n: usize,
        x: impl Fn(usize) -> f64,
        cache: bool,
        cancel: &Cancel,
    ) -> Result<Vec<f64>, Error> {
        let bytes = n
            .saturating_mul(if cache { 96 } else { 8 })
            .saturating_add(self.nodes.len() * 64)
            .saturating_add(if self.stats.backend == Backend::Native {
                65536
            } else {
                0
            });
        if bytes > self.budget.max_bytes || n > self.budget.max_ops || bytes > isize::MAX as usize {
            return Err(Error::Budget);
        }
        let mut remaining = self.budget.max_ops;
        let mut slots = vec![0.; self.nodes.len()];
        for (i, n) in self.nodes.iter().enumerate() {
            if let Lit(k) = n.0 {
                slots[i] = f64::from_bits(k);
            }
        }
        let mut memo = HashMap::new();
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            if cancel.is_cancelled() {
                return Err(Error::Cancelled);
            }
            let value = x(i);
            let key = value.to_bits();
            if cache && let Some(y) = memo.get(&key) {
                out.push(*y);
                continue;
            }
            remaining = remaining
                .checked_sub(self.stats.cost)
                .ok_or(Error::Budget)?;
            let y = self.point(value, &mut slots)?;
            if cache {
                memo.insert(key, y);
            }
            out.push(y);
        }
        Ok(out)
    }
}
