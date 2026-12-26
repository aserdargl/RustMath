//! Unified entry point for RustMath. No global solver or assumption state.
use rustmath_core::{self as rm, Assumption, AssumptionContext, Expr, expr_to_latex as tex};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
mod advanced;
mod analysis;
pub mod assurance;
pub mod strategy;
mod checks;
mod convex;
pub use convex::GlobalCertificate;
mod data;
mod differential;
mod editor;
mod exact;
mod extrema;
mod integrals;
mod nonlinear_ode;
pub mod numerics;
pub mod signal;
mod physics;
mod engineering;
mod questions;
pub mod pde;
mod tensor;
mod operations;
pub mod proof;
mod science;
mod optimization;
pub use optimization::{Algorithm, Optimization, OptimizationReport, RoundMode, RoundReport};
mod boxes;
mod branches;
mod elimination;
mod mesh;
mod numeric_system;
mod plan;
mod quadrature;
mod roots;
pub mod runtime;
pub mod symbolic;
pub mod verification;
pub use plan::classify;

/// Stable wire contract. Unversioned requests retain the original response shape.
pub const SCHEMA_VERSION: u32 = 1;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Task {
    #[default]
    Auto,
    Evaluate,
    Simplify,
    Factor,
    Expand,
    Apart,
    Sets,
    Units,
    Divergence,
    Curl,
    Laplacian,
    Nabla,
    Random,
    Probability,
    Statistics,
    Equation,
    Inequality,
    System,
    Derivative,
    Integral,
    Definite,
    Limit,
    Optimize,
    Certified,
    Minimize,
    GlobalMinimize,
    Maximize,
    Ode,
    OdeSystem,
    Pde,
    Allroots,
    DaeSystem,
    DaeImplicit,
    Wave,
    Poisson,
    Bvp,
    Heat,
    Dae,
    Matrix,
    Gradient,
    Jacobian,
    Hessian,
    MultiLimit,
    Taylor,
    Laurent,
    Laplace,
    InverseLaplace,
    Fourier,
    InverseFourier,
    ZTransform,
    InverseZTransform,
    Mellin,
    Hankel,
    Groebner,
    Eliminate,
    RootOf,
    Asymptotic,
    Cad,
    Continuation,
    ExactFlow,
    Bdf,
    Radau,
    IndexOne,
    Dde,
    Sde,
    Parabolic,
    Parabolic2d,
    SpectralBvp,
    AdaptiveFem,
    Phase,
    Bifurcation,
    Numerics,
    GlobalSearch,
    Explain,
    Proof,
    Science,
    Audit,
    Enclose,
    Smart,
    Algebra,
    Quadrature,
    Dynamics,
    Question,
    Engineering,
    Control,
    Learning,
    Signal,
    FieldSolve,
    TensorOps,
    F4,
    F5,
}
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Domain {
    #[default]
    Real,
    Complex,
    Integer,
}
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    #[default]
    Both,
    Left,
    Right,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct Request {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub schema_version: Option<u32>,
    pub input: String,
    pub task: Task,
    pub variable: Option<String>,
    pub variables: Vec<String>,
    pub coordinates: Vec<f64>,
    pub order: Option<u32>,
    pub domain: Domain,
    pub assumptions: BTreeMap<String, Vec<Assumption>>,
    pub bindings: BTreeMap<String, f64>,
    pub bounds: Option<[f64; 2]>,
    pub point: Option<f64>,
    pub direction: Direction,
    pub initial_conditions: Vec<String>,
    pub digits: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub optimization: Option<Optimization>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rounding: Option<RoundMode>,
}
impl Default for Request {
    fn default() -> Self {
        Self {
            schema_version: None,
            input: String::new(),
            task: Task::Auto,
            variable: None,
            variables: vec![],
            coordinates: vec![],
            order: None,
            domain: Domain::Real,
            assumptions: BTreeMap::new(),
            bindings: BTreeMap::new(),
            bounds: None,
            point: None,
            direction: Direction::Both,
            initial_conditions: Vec::new(),
            digits: 16,
            optimization: None,
            rounding: None,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Status {
    Solved,
    Partial,
    NoSolution,
    Unknown,
    Unsupported,
    Invalid,
    Rejected,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum Evidence {
    Exact,
    Certified,
    Symbolic,
    Sampled,
    Numeric,
    Unchecked,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum Reason {
    Syntax,
    Domain,
    Contradiction,
    MissingParameter,
    UnsupportedDomain,
    UnsupportedForm,
    ResourceLimit,
    NoMethod,
    NoConvergence,
    FailedCheck,
    IncompleteSearch,
    Unverified,
}
#[derive(Debug, Clone, Serialize)]
pub struct Root {
    pub re: f64,
    pub im: f64,
    pub exact: Option<String>,
    pub residual: f64,
}
#[derive(Debug, Serialize, PartialEq, Eq, Clone, Copy)]
#[serde(rename_all = "snake_case")]
pub enum SolutionForm {
    Closed,
    Implicit,
    Series,
    Numerical,
}
#[derive(Debug, Serialize)]
pub struct Answer {
    pub assurance: assurance::Report,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub schema_version: Option<u32>,
    pub task: Task,
    pub domain: Domain,
    pub variable: String,
    pub status: Status,
    pub evidence: Evidence,
    pub result: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub optimization: Option<OptimizationReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rounding: Option<RoundReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub form: Option<SolutionForm>,
    pub value: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    pub roots: Vec<Root>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub root_intervals: Vec<[String; 2]>,
    pub assignments: BTreeMap<String, String>,
    pub conditions: Vec<String>,
    pub trace: Vec<String>,
    pub reason: Option<Reason>,
    pub message: Option<String>,
    pub estimated_error: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub enclosure: Option<[f64; 2]>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub components: Vec<Vec<String>>,
    /// Certified enclosures ordered like components, then variables.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub solution_boxes: Vec<Vec<[f64; 2]>>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub variables: Vec<String>,
    #[serde(skip)]
    pub expression: Option<Expr>,
}
impl Answer {
    pub fn invalid_input(message: String) -> Self {
        let mut answer = Self::new(&Request::default());
        answer.status = Status::Invalid;
        answer.reason = Some(Reason::Syntax);
        answer.message = Some(message);
        answer
    }
    fn new(req: &Request) -> Self {
        Self {
            assurance: assurance::Report::default(),
            schema_version: req.schema_version.map(|_| SCHEMA_VERSION),
            task: req.task,
            domain: req.domain,
            variable: req.variable.clone().unwrap_or_default(),
            status: Status::Unknown,
            evidence: Evidence::Unchecked,
            result: String::new(),
            optimization: None,
            rounding: None,
            form: None,
            value: None,
            unit: None,
            roots: vec![],
            root_intervals: vec![],
            assignments: BTreeMap::new(),
            conditions: vec![],
            trace: vec![],
            reason: None,
            message: None,
            estimated_error: None,
            enclosure: None,
            components: vec![],
            solution_boxes: vec![],
            variables: vec![],
            expression: None,
        }
    }
    fn success(&mut self, result: String, evidence: Evidence) {
        self.result = result;
        self.evidence = evidence;
        self.status = Status::Solved;
    }
    fn partial(&mut self, reason: Reason, message: &str) {
        self.status = Status::Partial;
        self.reason = Some(reason);
        self.message = Some(message.into())
    }
    fn condition(&mut self, condition: String) {
        if !self.conditions.contains(&condition) {
            self.conditions.push(condition)
        }
    }
    fn step(&mut self, step: impl Into<String>) {
        self.trace.push(step.into())
    }
}
type Fault = (Reason, String);
type Run<T = ()> = Result<T, Fault>;
fn fail(r: Reason, s: impl Into<String>) -> Fault {
    (r, s.into())
}
fn checked(s: String) -> Fault {
    fail(Reason::FailedCheck, s)
}
fn missing(s: String) -> Fault {
    fail(Reason::NoMethod, s)
}
fn parse(s: &str) -> Run<Expr> {
    rm::validate_formula(s).map_err(|m| fail(Reason::Syntax, m))?;
    rm::mathlist_to_expr(&rm::parse_auto(s)).map_err(|m| fail(Reason::Syntax, m))
}
fn names(e: &Expr) -> BTreeSet<String> {
    let mut v = BTreeSet::new();
    rm::cas::collect_vars(e, &mut v);
    v.retain(|s| !matches!(s.as_str(), "pi" | "π" | "e"));
    v
}
pub fn solve(input: &str) -> Answer {
    run(Request {
        input: input.into(),
        ..Default::default()
    })
}
pub fn run(request: Request) -> Answer {
    run_with_limits(
        request,
        Some(std::time::Duration::from_secs(10)),
        &rm::limits::Cancel::new(),
    )
}
/// Cooperative deadline shared with RustMath. Does not interrupt arbitrary external calls.
pub fn run_with_limits(
    request: Request,
    time: Option<std::time::Duration>,
    cancel: &rm::limits::Cancel,
) -> Answer {
    limited(request, None, time, cancel)
}

/// Keep the editor's parsed equation intact, especially aliases and exact fractions.
pub fn solve_equation(e: &Expr, variable: &str, assumptions: &[Assumption]) -> Answer {
    let mut request = Request {
        task: Task::Equation,
        variable: Some(variable.into()),
        ..Default::default()
    };
    if !assumptions.is_empty() {
        request
            .assumptions
            .insert(variable.into(), assumptions.into());
    }
    limited(
        request,
        Some(e.clone()),
        Some(std::time::Duration::from_secs(10)),
        &rm::limits::Cancel::new(),
    )
}
fn limited(
    request: Request,
    tree: Option<Expr>,
    time: Option<std::time::Duration>,
    cancel: &rm::limits::Cancel,
) -> Answer {
    // Browser WASM has no std::time::Instant implementation.
    #[cfg(target_arch = "wasm32")]
    let time = {
        let _ = time;
        None
    };
    let mut interrupted = Answer::new(&request);
    match rm::limits::run(time, cancel, || dispatch(request, tree)) {
        Ok(a) => a,
        Err(stop) => {
            interrupted.reason = Some(Reason::ResourceLimit);
            interrupted.message = Some(stop.to_string());
            interrupted
        }
    }
}
fn dispatch(mut request: Request, tree: Option<Expr>) -> Answer {
    let mut out = Answer::new(&request);
    if request.schema_version.is_some_and(|v| v != SCHEMA_VERSION) {
        out.status = Status::Unsupported;
        out.reason = Some(Reason::UnsupportedForm);
        out.message = Some(format!("Desteklenen çözücü şema sürümü {SCHEMA_VERSION}"));
        return out;
    }
    if let Err((why, msg)) = plan::dispatch(&mut request, &mut out, tree) {
        out.status = match why {
            Reason::FailedCheck => Status::Rejected,
            Reason::UnsupportedDomain | Reason::UnsupportedForm => Status::Unsupported,
            Reason::Syntax | Reason::Contradiction | Reason::MissingParameter | Reason::Domain => {
                Status::Invalid
            }
            _ => Status::Unknown,
        };
        out.reason = Some(why);
        out.message = Some(msg);
        out.result.clear();
        out.form = None;
        out.roots.clear();
        out.root_intervals.clear();
        out.assignments.clear();
        out.components.clear();
        out.solution_boxes.clear();
        out.value = None;
        out.unit = None;
        out.enclosure = None;
        out.estimated_error = None;
        out.expression = None;
        out.evidence = Evidence::Unchecked;
    }
    assurance::finish(&mut out);
    out
}

/// Shared wire format for CLI, Python and WASM.
pub fn solve_json(input: &str) -> String {
    serde_json::to_string(&solve_input(input)).expect("serializable answer")
}

/// Parse either a formula or a JSON request for editor clients.
pub fn solve_input(input: &str) -> Answer {
    if input.trim_start().starts_with('{') {
        match serde_json::from_str::<Request>(input) {
            Ok(q) => run(q),
            Err(e) => Answer::invalid_input(e.to_string()),
        }
    } else {
        solve(input)
    }
}
