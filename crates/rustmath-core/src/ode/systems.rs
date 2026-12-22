//! First-order linear systems in normal form, including the original domain restrictions.
use super::*;
use crate::ast::MatrixKind;
use crate::calculus::{big_stack, nice_number as num, products};
use crate::interval::{Interval, eval_interval};
use Expr::{Num, Var};
mod fundamental;
mod series;
type Rows = Vec<Vec<Expr>>;

/// Parsed system in equation order, with optional full initial vector.
#[derive(Debug, Clone)]
pub struct LinearSystem {
    names: Vec<String>,
    t: String,
    a: Rows,
    b: Vec<Expr>,
    guards: Vec<Expr>,
    initial: Option<(f64, Vec<f64>)>,
    positive: bool,
}

/// Component expressions with explicit domain or truncation information.
#[derive(Debug, Clone)]
pub struct SystemSolution {
    /// Component names in the same order as the expressions.
    pub names: Vec<String>,
    /// Verified closed form or polynomial part of a Taylor expansion.
    pub result: OdeSystemSolution,
    /// Independent variable.
    pub variable: String,
    /// Taylor centre and first omitted power, absent for a closed form.
    pub remainder: Option<(f64, usize)>,
    /// Domain restriction as LaTeX.
    pub domain: String,
}
impl SystemSolution {
    /// Show component names, the domain and any truncation explicitly.
    pub fn to_latex(&self) -> String {
        let t = &self.variable;
        let tail = self.remainder.map_or(String::new(), |(at, n)| {
            let s = expr_to_latex(&simplify(&sub(var(t), Num(at))));
            format!(" + O\\left( ({s})^{{{n}}} \\right)")
        });
        let lines = self
            .names
            .iter()
            .zip(&self.result.solutions)
            .map(|(v, e)| format!("{}({t}) &= {}{tail}", expr_to_latex(&var(v)), expr_to_latex(e)))
            .collect::<Vec<_>>();
        let note = if self.remainder.is_some() {
            r"\text{Kesilmiş Taylor serisi}\quad "
        } else {
            ""
        };
        format!(
            "{note}\\begin{{aligned}}{}\\end{{aligned}}\\quad {}",
            lines.join(r" \\ "),
            self.domain
        )
    }
}

fn var(v: &str) -> Expr {
    Var(v.into())
}
fn sub(l: Expr, r: Expr) -> Expr {
    Expr::Sub(Box::new(l), Box::new(r))
}
fn div(l: Expr, r: Expr) -> Expr {
    simplify(&Expr::Div(Box::new(l), Box::new(r)))
}
fn names_of(e: &Expr) -> BTreeSet<String> {
    let mut vars = BTreeSet::new();
    collect_vars(e, &mut vars);
    vars
}
fn at(e: &Expr, t: &str, x: f64) -> Option<f64> {
    eval_finite(e, &HashMap::from([(t.into(), x)]))
}
fn constant(e: &Expr) -> Option<f64> {
    eval_finite(e, &HashMap::new())
}
fn zero(e: &Expr) -> bool {
    matches!(e, Num(0.0))
}
fn entire(e: &Expr) -> bool {
    match e {
        Num(_) | Var(_) | Expr::ExactInt(_) => true,
        Expr::Neg(a) => entire(a),
        Expr::Mul(a, b) | Expr::Add(a, b) | Expr::Sub(a, b) => entire(a) && entire(b),
        Expr::Div(a, b) => entire(a) && constant(b).is_some_and(|d| d != 0.),
        Expr::Pow(a, b) => {
            entire(a)
                && entire(b)
                && (constant(a).is_some_and(|v| v > 0.) || constant(b).is_some_and(|n| n.fract() == 0. && n >= 0.))
        }
        Expr::Call(f, a) => matches!(f.as_str(), "exp" | "sin" | "cos") && entire(a),
        _ => false,
    }
}
fn bound(e: &Expr, t: &str, x: f64, y: f64) -> bool {
    let Some(range) = Interval::new(x.min(y), x.max(y)) else {
        return false;
    };
    let Some(pi) = Interval::around(std::f64::consts::PI) else {
        return false;
    };
    let vars = HashMap::from([(t.into(), range), ("π".into(), pi)]);
    // Interval sqrt clips its input at zero. A clipped enclosure does not
    // establish regularity on the original interval.
    fn regular_roots(e: &Expr, env: &HashMap<String, Interval>) -> bool {
        if let Expr::Call(f, a) = e
            && f == "sqrt"
            && eval_interval(a, env).is_none_or(|r| r.lo <= 0.)
        {
            return false;
        }
        let mut ok = true;
        e.map_children(&mut |a| {
            ok &= regular_roots(a, env);
            Num(0.)
        });
        ok
    }
    regular_roots(e, &vars) && eval_interval(e, &vars).is_some_and(|r| r.lo.is_finite() && r.hi.is_finite())
}

fn parse_rows(
    rows: &[Vec<MathList>],
    specified: Option<&str>,
    parameters: &HashMap<String, f64>,
) -> Result<LinearSystem, String> {
    let mut equations = vec![];
    let mut names = vec![];
    let mut arguments = BTreeSet::new();
    for row in rows {
        let list = MathList::from_nodes(row.iter().flat_map(|l| l.nodes.iter().cloned()).collect());
        let Expr::Equation(l, r) = mathlist_to_expr(&list)? else {
            return Err("Her satır bir denklem olmalı.".into());
        };
        let e = sub(*l, *r);
        let mut leibniz = None;
        scan_leibniz_in_mathlist(&list, &mut leibniz);
        if let Some((_, arg)) = leibniz {
            arguments.insert(arg);
        }
        let mut derivatives = BTreeSet::new();
        fn scan(e: &Expr, d: &mut BTreeSet<String>, args: &mut BTreeSet<String>) {
            if let Var(v) | Expr::Call(v, _) = e
                && split_deriv_var(v).1 > 0
            {
                d.insert(v.clone());
                if let Expr::Call(_, x) = e
                    && let Var(a) = &**x
                {
                    args.insert(a.clone());
                }
            }
            e.map_children(&mut |c| {
                scan(c, d, args);
                Num(0.0)
            });
        }
        scan(&e, &mut derivatives, &mut arguments);
        let Some(d) = derivatives.first() else {
            return Err("Her satırda bir türev gerekli.".into());
        };
        let (base, k) = split_deriv_var(d);
        if derivatives.len() != 1 || k != 1 || names.iter().any(|n| n == base) || matches!(base, "e" | "pi" | "π") {
            return Err("Her satırda farklı bir bilinmeyenin tek birinci türevi gerekli.".into());
        }
        names.push(base.to_string());
        equations.push((list, e));
    }
    if let Some(t) = specified {
        arguments.insert(t.to_string());
    }
    if arguments.len() > 1 {
        return Err("Türevlerin bağımsız değişkenleri uyuşmuyor.".into());
    }
    let mut vars = names.clone();
    vars.extend(names.iter().map(|n| canonical_deriv_var(n, 1)));
    let free: BTreeSet<_> = equations
        .iter()
        .flat_map(|(_, e)| names_of(e))
        .filter(|v| !vars.contains(v) && !parameters.contains_key(v) && !matches!(v.as_str(), "π" | "pi" | "e"))
        .collect();
    let t = arguments
        .first()
        .or_else(|| free.first())
        .cloned()
        .unwrap_or_else(|| "t".into());
    if names.contains(&t) {
        return Err("Bağımsız değişken bilinmeyenlerden farklı olmalı.".into());
    }
    fn normalize(e: &Expr, t: &str, vars: &[String]) -> Expr {
        if let Expr::Call(name, arg) = e
            && vars.contains(name)
            && **arg == var(t)
        {
            return var(name);
        }
        e.map_children(&mut |c| normalize(c, t, vars))
    }
    let mut system = LinearSystem::empty(names, &t);
    let n = system.names.len();
    // In LaTeX the scalar parser interprets x(t) as multiplication. Resolve
    // dependent functions while the grouping nodes still distinguish x(t) from x t.
    fn strip_calls(list: &mut MathList, names: &[String], t: &str) {
        for node in &mut list.nodes {
            for slot in node.slots() {
                if let Some(body) = node.slot_mut(slot) {
                    strip_calls(body, names, t);
                }
            }
        }
        for j in (1..list.nodes.len()).rev() {
            if let Node::Symbol { display, .. } = &list.nodes[j - 1]
                && names.contains(display)
                && let Node::Delimiter {
                    kind: crate::DelimiterKind::Paren,
                    body,
                } = &list.nodes[j]
                && mathlist_to_expr(body) == Ok(var(t))
            {
                list.nodes.remove(j);
            }
        }
    }
    for (i, (mut list, _)) in equations.into_iter().enumerate() {
        strip_calls(&mut list, &system.names, &t);
        let Expr::Equation(l, r) = mathlist_to_expr(&list)? else {
            return Err("Denklem bekleniyor.".into());
        };
        let mut e = products(&normalize(&sub(*l, *r), &t, &vars), &[&t]);
        for (name, x) in parameters {
            if name != &t && !vars.contains(name) {
                e = substitute(&e, name, &Num(*x));
            }
        }
        let (mut coeffs, rest) = crate::linear::decompose(&e, &vars)?;
        let lead = coeffs[n + i].clone();
        if zero(&lead) {
            return Err("Türev katsayısı sıfır.".into());
        }
        // Retain removable singularities even if normalization cancels them.
        system
            .guards
            .push(vars.iter().fold(e, |e, v| substitute(&e, v, &Num(0.0))));
        system
            .guards
            .push(Expr::Div(Box::new(Num(1.0)), Box::new(lead.clone())));
        coeffs.truncate(n);
        let rhs = |a: Expr| if zero(&a) { a } else { div(neg_clean(a), lead.clone()) };
        system.a.push(coeffs.into_iter().map(rhs).collect());
        system.b.push(rhs(rest));
    }
    Ok(system)
}

impl LinearSystem {
    fn empty(names: Vec<String>, t: &str) -> Self {
        Self {
            names,
            t: t.into(),
            a: vec![],
            b: vec![],
            guards: vec![],
            initial: None,
            positive: false,
        }
    }
    /// Parse a LaTeX cases/aligned system or a coefficient matrix. Numeric bindings
    /// apply to parameters only. Matrix components are named x1, x2, … .
    pub fn parse(
        input: &str,
        variable: Option<&str>,
        conditions: &[&str],
        parameters: &HashMap<String, f64>,
    ) -> Result<Self, String> {
        big_stack(|| {
            let ast = parse_auto(input);
            let [Node::Matrix { rows, kind, .. }] = &ast.nodes[..] else {
                return Err("Sistem için cases veya kare matris gerekli.".into());
            };
            let cases = matches!(
                kind,
                MatrixKind::Cases | MatrixKind::Aligned | MatrixKind::Align | MatrixKind::AlignStar
            );
            let mut initial = conditions
                .iter()
                .map(|c| parse_ic(c, None))
                .collect::<Result<Vec<_>, _>>()?;
            let mut equations = Vec::new();
            if cases {
                for row in rows {
                    let list = MathList::from_nodes(row.iter().flat_map(|c| c.nodes.iter().cloned()).collect());
                    if matches!(list.nodes.as_slice(),[Node::Symbol{..},Node::Delimiter{..},Node::Symbol{display,..},..] if display=="=")
                    {
                        let spec = crate::to_latex(&list).replace("\\left", "").replace("\\right", "");
                        initial.push(parse_ic(&spec, None)?);
                    } else {
                        equations.push(vec![list]);
                    }
                }
            }
            let n = if cases { equations.len() } else { rows.len() };
            if !(1..=10).contains(&n) {
                return Err("Sistem boyutu 1 ile 10 arasında olmalı.".into());
            }
            let mut s = if cases {
                parse_rows(&equations, variable, parameters)?
            } else {
                let mut s = Self::empty((1..=n).map(|i| format!("x{i}")).collect(), variable.unwrap_or("t"));
                for row in rows {
                    if row.len() != n {
                        return Err("Katsayı matrisi kare olmalı.".into());
                    }
                    let mut r = vec![];
                    for cell in row {
                        let mut e = products(&mathlist_to_expr(cell)?, &[&s.t]);
                        for (v, x) in parameters {
                            if v != &s.t {
                                e = substitute(&e, v, &Num(*x));
                            }
                        }
                        r.push(e);
                    }
                    s.a.push(r);
                    s.b.push(Num(0.0));
                }
                s
            };
            if s.t.is_empty() || matches!(s.t.as_str(), "π" | "pi" | "e") || s.names.contains(&s.t) {
                return Err("Geçersiz bağımsız değişken.".into());
            }
            if !initial.is_empty() {
                let mut start = None;
                let mut values = vec![f64::NAN; n];
                for (name, x, k, y) in initial {
                    let idx = s
                        .names
                        .iter()
                        .position(|v| v == &name || v == &name.replace("x_", "x"))
                        .ok_or_else(|| format!("Sistemde {name} yok."))?;
                    if k != 0
                        || !x.is_finite()
                        || !y.is_finite()
                        || values[idx].is_finite()
                        || start.is_some_and(|v| v != x)
                    {
                        return Err("Her bileşen için aynı noktada tek bir sonlu değer gerekli.".into());
                    }
                    values[idx] = y;
                    start = Some(x);
                }
                if values.iter().any(|x| !x.is_finite()) {
                    return Err("Tüm bileşenler için başlangıç değeri gerekli.".into());
                }
                s.initial = start.map(|x| (x, values));
            }
            s.positive = !s.regular(0.0, 0.0)
                && s.regular(1.0, 1.0)
                && s.a
                    .iter()
                    .flatten()
                    .all(|e| zero(e) || fundamental::reciprocal(e, &s.t).is_some());
            Ok(s)
        })
    }
    /// Dependent variables in equation order.
    pub fn names(&self) -> &[String] {
        &self.names
    }
    fn regular(&self, x: f64, y: f64) -> bool {
        self.a
            .iter()
            .flatten()
            .chain(&self.b)
            .chain(&self.guards)
            .all(|e| bound(e, &self.t, x, y))
    }
    fn center(&self, requested: Option<f64>) -> Result<f64, String> {
        let x = self.initial.as_ref().map(|p| p.0).or(requested).unwrap_or_else(|| {
            [0., 1., -1., 0.5, 2.]
                .into_iter()
                .find(|a| self.regular(a - 1e-8, a + 1e-8))
                .unwrap_or(0.)
        });
        if self.positive && x <= 0.0 {
            return Err(format!("Euler sistemi için {} > 0 olmalı.", self.t));
        }
        let h = 1e-9 * (1.0 + x.abs());
        if !self.regular(x - h, x + h) {
            return Err(format!(
                "{} = {x} çevresinde katsayılar düzenli değil veya sayısal parametre eksik.",
                self.t
            ));
        }
        Ok(x)
    }
    fn answer(&self, x: f64, result: OdeSystemSolution, order: Option<usize>) -> SystemSolution {
        let mut domain = if self.positive {
            format!("{}>0", self.t)
        } else {
            String::new()
        };
        if !self.a.iter().flatten().chain(&self.b).chain(&self.guards).all(entire) {
            domain.push_str(&format!(
                r"\quad\text{{{} = {x} çevresinde, denklemin ve çözümün tanımlı olduğu aralıkta}}",
                self.t
            ));
        }
        SystemSolution {
            names: self.names.clone(),
            variable: self.t.clone(),
            result,
            domain,
            remainder: order.map(|n| (x, n)),
        }
    }
    /// Try verified fundamental matrices first, then a local series of the requested
    /// order. An initial vector fixes the centre.
    pub fn solve(&self, center: Option<f64>, order: usize) -> Result<SystemSolution, String> {
        big_stack(|| {
            let x = self.center(center)?;
            if let Some(result) = self.closed(x) {
                return Ok(self.answer(x, result, None));
            }
            self.series(Some(x), order)
        })
    }
    /// Integrate the IVP with adaptive RK45 and check the endpoint against a
    /// second, tighter solve. Reject intervals crossing possible poles.
    pub fn integrate(&self, end: f64) -> Result<crate::solvers::OdeSolution, String> {
        let (_, y) = self
            .initial
            .as_ref()
            .ok_or("Sayısal çözüm için başlangıç değerleri gerekli.")?;
        let x = self.center(None)?;
        if !end.is_finite() || !self.regular(x, end) || self.positive && end <= 0.0 {
            return Err("İntegrasyon aralığının düzenliliği doğrulanamadı.".into());
        }
        let f = |t, z: &[f64]| {
            let env = HashMap::from([(self.t.clone(), t)]);
            let val = |e: &Expr| eval_finite(e, &env).unwrap_or(f64::NAN);
            self.a
                .iter()
                .zip(&self.b)
                .map(|(r, b)| val(b) + r.iter().zip(z).map(|(a, v)| val(a) * v).sum::<f64>())
                .collect()
        };
        let run = |tol: f64| crate::solve_ode_rk45(f, x, end, y, tol, tol * 0.01, 100_000);
        let coarse = run(1e-8)?;
        let fine = run(1e-11)?;
        if coarse
            .ts
            .last()
            .zip(fine.ts.last())
            .is_none_or(|(a, b)| *a != end || *b != end)
            || coarse
                .ys
                .last()
                .unwrap()
                .iter()
                .zip(fine.ys.last().unwrap())
                .any(|(a, b)| (a - b).abs() > 1e-6 * (1.0 + b.abs()))
        {
            return Err("RK45 sonuçları iki toleransta uyuşmadı.".into());
        }
        Ok(fine)
    }
}
