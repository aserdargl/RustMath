//! Closed-form solutions of the classical linear partial differential equations.
//!
//! | equation | conditions | solution |
//! |---|---|---|
//! | `a u_x + b u_t + c u = 0` (`a`, `b` may depend on `x`, `t`) | none / `u(x,0)=f` | characteristics |
//! | `u_t + k u u_x = 0` | none / `u(x,0)=f` | implicit, characteristics |
//! | `u_t = k u_xx + r u` | `u(x,0)=f`, line or `[a,b]` with Dirichlet/Neumann ends | heat kernel / eigenfunction series |
//! | `u_tt = c² u_xx` | `u(x,0)=f`, `u_t(x,0)=g`, line or `[a,b]` | d'Alembert / eigenfunction series |
//! | `u_t = k u_xx + r u + F(x,t)`, `u_tt = c² u_xx + r u + F(x,t)` | time-dependent values, fluxes or Robin data at the ends of `[a,b]` | lifting + eigenfunctions + Duhamel |
//! | the same without `r` | half line, constant initial value | `erfc` |
//! | `u_xx + u_yy = F(x,y)` | value, flux or Robin data on the four sides of a rectangle | eigenfunction series |
//!
//! Robin eigenvalues are written `robinzero(A,B,n)`, the root of
//! `z + arctan(z/A) + arctan(z/B) = nπ`; `robinzero(A,n)` has no `B` term.
//!
//! Derivatives are written `u_t`, `u_{xx}` or `\frac{\partial^2 u}{\partial x^2}`.
//! Three or more arguments use tensor products on boxes or whole-space evolution.
//!
//! Variable coefficients also accept divergence notation `((1+x) u_x)_x`.
//! Give time data at zero (both displacement and velocity for waves) or
//! terminal data `V(S,1)=max(S-100,0)` for backward pricing equations.
//! Radial data use a regular centre by default, e.g. `u(r,0)=J_0(jzero(0,1)*r)`,
//! `u(1,t)=0`. A centre condition may also be written `u(0,t)=bounded`.
//! For polar harmonics use `theta` or `θ` and evaluate with the variable `θ`.
//! Use [pdsolve_at] for a numerical value on a regular interval. Robin
//! conditions use coordinate derivatives, e.g. `u_x(1,t)+2*u(1,t)=0`.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::ast::{MathList, Node};
use crate::calculus::{nice_number as num, substitute, symbolic_integrate};
use crate::cas::{Expr, collect_vars, differentiate, eval, mathlist_to_expr, simplify};
use crate::poly::UniPoly;

mod forced;
mod multidim;
mod variable;
mod waves;
pub use variable::{PdeEstimate, pdsolve_at};
pub(crate) use forced::robin_zero;
pub(crate) use variable::special as spectral_value;

#[derive(Debug, Clone, PartialEq)]
pub struct PdeSolution {
    /// `u = …`, or an implicit relation for nonlinear transport.
    pub solution: Expr,
    pub method: String,
}

impl PdeSolution {
    pub fn to_latex(&self) -> String {
        crate::cas::expr_to_latex(&self.solution)
    }
    /// Right-hand side of `u = …`.
    pub fn rhs(&self) -> &Expr {
        match &self.solution {
            Expr::Equation(_, r) => r,
            e => e,
        }
    }
}

fn var(v: &str) -> Expr {
    Expr::Var(v.into())
}
fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}
fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Sub(Box::new(a), Box::new(b))
}
fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}
fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}
fn neg(a: Expr) -> Expr {
    Expr::Neg(Box::new(a))
}
fn pow(a: Expr, k: Expr) -> Expr {
    Expr::Pow(Box::new(a), Box::new(k))
}
fn call(f: &str, a: Expr) -> Expr {
    Expr::Call(f.into(), Box::new(a))
}
fn exp(a: Expr) -> Expr {
    pow(var("e"), simplify(&a))
}
fn sqrt(a: Expr) -> Expr {
    simplify(&call("sqrt", simplify(&a)))
}
fn free(e: &Expr) -> BTreeSet<String> {
    let mut s = BTreeSet::new();
    collect_vars(e, &mut s);
    s
}
fn value(e: &Expr) -> Option<f64> {
    eval(e, &HashMap::new()).ok().filter(|v| v.is_finite())
}
fn is_zero(e: &Expr) -> bool {
    value(&simplify(e)) == Some(0.0)
}

/// `\frac{\partial^n u}{\partial x^a \partial y^b}` → `u_{xy…}` anywhere in the list.
fn rewrite_partials(list: &MathList) -> MathList {
    let plain = |l: &MathList| crate::export::to_unicode_plain(l).replace(' ', "");
    MathList::from_nodes(
        list.nodes
            .iter()
            .flat_map(|n| {
                if let Node::Fraction { num, den, .. } = n
                    && let (top, bottom) = (plain(num), plain(den))
                    && let Some(func) = top.strip_prefix('∂').map(|t| t.trim_start_matches(|c: char| "^{}()²³⁴".contains(c) || c.is_ascii_digit()))
                    && func.chars().count() == 1
                    && bottom.starts_with('∂')
                {
                    let mut letters = String::new();
                    for part in bottom.split('∂').skip(1) {
                        let mut chars = part.chars();
                        let Some(v) = chars.next() else { return vec![n.clone()] };
                        let rest: String = chars.collect();
                        let digits: String = rest.chars().filter(char::is_ascii_digit).collect();
                        let k = match rest.as_str() {
                            "²" => 2,
                            "³" => 3,
                            "⁴" => 4,
                            _ => digits.parse().unwrap_or(1),
                        };
                        if !(1..=4).contains(&k) { return vec![n.clone()] }
                        letters.extend(std::iter::repeat_n(v, k));
                    }
                    return crate::parse_auto(&format!("{func}_{{{letters}}}")).nodes;
                }
                let mut node = n.clone();
                for slot in node.slots() {
                    if let Some(child) = node.slot_mut(slot) {
                        *child = rewrite_partials(child);
                    }
                }
                vec![node]
            })
            .collect(),
    )
}

/// A condition `u(x,0) = f`, `u_t(x,0) = g`, `u_x(0,t) = 0`.
#[derive(Debug, Clone)]
struct Condition {
    derivative: String,
    args: Vec<Expr>,
    value: Expr,
    /// `H` of `u_x + H u = value`, when `derivative` is `robin`
    robin: Option<Expr>,
}

fn parse_condition(text: &str, func: &str) -> Result<Condition, String> {
    let bad = || format!("Koşul u(x,0)=f(x) biçiminde olmalı: '{text}'");
    let (lhs, rhs) = text.split_once('=').ok_or_else(bad)?;
    let lhs: String = lhs.chars().filter(|c| !c.is_whitespace()).collect();
    let (head, args) = lhs.strip_suffix(')').and_then(|l| l.split_once('(')).ok_or_else(bad)?;
    let derivative = match head.strip_prefix(func).ok_or_else(bad)? {
        "" => String::new(),
        d => d.strip_prefix('_').ok_or_else(bad)?.trim_matches(['{', '}']).to_string(),
    };
    Ok(Condition {
        derivative,
        args: args.split(',').map(|a| mathlist_to_expr(&crate::parse_auto(a))).collect::<Result<_, _>>()?,
        value: mathlist_to_expr(&crate::parse_auto(rhs.trim()))?,
        robin: None,
    })
}

struct Problem {
    func: String,
    /// spatial variable first, time (or second spatial variable) last
    x: String,
    t: String,
    residual: Expr,
    /// derivative letters → coefficient; "" is the undifferentiated function
    coeffs: BTreeMap<String, Expr>,
    conditions: Vec<Condition>,
}

fn read_equation(equation: &str) -> Result<(String, Vec<char>, Expr), String> {
    let mut list = rewrite_partials(&crate::parse_auto(&variable::prepare(equation)?));
    let mut signature = None;
    multidim::arguments(&mut list, &mut signature)?;
    let parsed = variable::expand_flux(mathlist_to_expr(&list)?)?;
    let residual = match &parsed {
        Expr::Equation(l, r) => sub((**l).clone(), (**r).clone()),
        e => e.clone(),
    };
    let names = free(&residual);
    let derivatives: Vec<(&str, &str)> = names
        .iter()
        .filter_map(|n| n.split_once('_'))
        .map(|(f, d)| (f, d.trim_matches(['{', '}'])))
        .filter(|(f, d)| f.chars().count() == 1 && !d.is_empty() && d.chars().all(|c| c.is_ascii_alphabetic() || c == 'θ'))
        .collect();
    let func = derivatives.first().ok_or("Denklemde u_t, u_{xx} gibi kısmi türev yok")?.0.to_string();
    if derivatives.iter().any(|d| d.0 != func) {
        return Err("Tek bilinmeyen fonksiyonlu denklemler destekleniyor".into());
    }
    let mut vars: Vec<char> = derivatives.iter().flat_map(|d| d.1.chars()).collect::<BTreeSet<_>>().into_iter().collect();
    // time last; otherwise alphabetical
    vars.sort_by_key(|c| (*c == 't', *c));
    if let Some((name, args)) = signature {
        if name != func || !vars.iter().all(|v| args.contains(v)) || args.contains(&'t') != vars.contains(&'t') {
            return Err("Fonksiyon argümanları türevlerle uyuşmuyor.".into());
        }
        vars = args;
    }
    Ok((func, vars, residual))
}

fn read_problem(func: String, vars: Vec<char>, residual: Expr, conditions: &[&str]) -> Result<Problem, String> {
    let names = free(&residual);
    let [x, t] = vars[..] else { return Err("İki bağımsız değişkenli denklemler destekleniyor".into()) };
    let (x, t) = (x.to_string(), t.to_string());
    let residual = crate::calculus::products(&residual, &[&x, &t]);
    let conditions = conditions
        .iter()
        .map(|c| {
            let mut c = variable::condition(c, &func, &x, &t)?;
            c.value = crate::calculus::products(&c.value, &[&x, &t]);
            if c.args.len() != 2 {
                return Err("Koşulda iki argüman olmalı: u(x,0)".to_string());
            }
            Ok(c)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut coeffs = BTreeMap::new();

    for name in names.iter().filter(|n| **n == func || n.starts_with(&format!("{func}_"))) {
        let letters: String = name.split_once('_').map_or(String::new(), |p| p.1.trim_matches(['{', '}']).to_string());
        if coeffs.insert(letters, simplify(&differentiate(&residual, name)?)).is_some() {
            return Err("Türev gösterimi tutarsız.".into());
        }
    }
    Ok(Problem { func, x, t, residual, coeffs, conditions })
}

/// Solve a scalar PDE. The method describes the domain of variable-coefficient solutions.
pub fn pdsolve(equation: &str, conditions: &[&str]) -> Result<PdeSolution, String> {
    crate::calculus::big_stack(move || {
        let (func, vars, residual) = read_equation(equation)?;
        if vars.len() > 2 || conditions.iter().any(|c| c.split_once(')').is_some_and(|(lhs,_)| lhs.matches(',').count() >= 2)) {
            return multidim::solve(func, vars, residual, conditions);
        }
        let p = read_problem(func, vars, residual, conditions)?;
        let linear = free(&p.residual).into_iter().filter(|n| *n == p.func || n.starts_with(&format!("{}_",p.func))).collect::<Vec<_>>();
        let unknown = |e: &Expr| free(e).iter().any(|v| linear.contains(v));
        // nonlinear transport u_t + k u u_x = 0
        if let [("t", a), ("x", b)] = p.first_order()[..]
            && !unknown(a)
            && p.coeffs.len() == 3
            && unknown(b)
        {
            return p.burgers(a, b);
        }
        if let Some(found) = p.nonlinear()? {
            return Ok(found);
        }
        if p.coeffs.values().any(unknown) {
            return Err("Doğrusal olmayan kısmi diferansiyel denklem desteklenmiyor".into());
        }
        let (_, rest) = crate::linear::decompose(&p.residual, &linear)?;
        let variable = p.coeffs.values().any(|c| free(c).contains(&p.x) || free(c).contains(&p.t));
        if p.coeffs.keys().all(|d| d.chars().count() <= 1) && (!is_zero(&rest) || variable) {
            return variable::transport(&p.func, &[p.x.clone(),p.t.clone()], &p.residual, &p.conditions);
        }
        let orders: Vec<&str> = p.coeffs.iter().filter(|(k, c)| !k.is_empty() && !is_zero(c)).map(|(k, _)| k.as_str()).collect();
        let (x, t) = (p.x.as_str(), p.t.as_str());
        let (xx, tt) = (format!("{x}{x}"), format!("{t}{t}"));
        if orders.iter().all(|o| o.len() == 1) {
            return p.transport();
        }
        if variable || (orders.contains(&xx.as_str()) && orders.contains(&x) && orders.contains(&t)) {
            if !is_zero(&rest) {
                return Err("Kaynak terimli değişken katsayılı veya sürüklenmeli denklemde kapalı çözüm yok; sayısal değer için nokta verin (--at \"x=0.3,t=0.1\")".into());
            }
            return variable::solve(&p);
        }
        let has = |a: &str, b: &str| orders.len() == 2 && orders.contains(&a) && orders.contains(&b);
        if has(&xx, t) {
            // u_t = k u_xx + r u
            let lead = p.coeffs[t].clone();
            let k = simplify(&neg(div(p.coeffs[&xx].clone(), lead.clone())));
            let r = p.coeffs.get("").map_or(num(0.0), |c| simplify(&neg(div(c.clone(), lead))));
            if value(&k).is_some_and(|k| k <= 0.0) {
                return Err("Geriye doğru ısı denklemi kötü konulmuş (k > 0 olmalı)".into());
            }
            let source = simplify(&neg(div(rest, p.coeffs[t].clone())));
            if !p.conditions.is_empty() && forced::needed(&p, &source) || !is_zero(&source) {
                return forced::evolve(&p, false, &k, &r, &source);
            }
            return p.heat(&k, &r);
        }
        if has(&xx, &tt) {
            let lead = p.coeffs[&tt].clone();
            let source = simplify(&neg(div(rest, lead.clone())));
            let r = p.coeffs.get("").map_or(num(0.0), |c| simplify(&neg(div(c.clone(), lead))));
            let ratio = simplify(&neg(div(p.coeffs[&xx].clone(), p.coeffs[&tt].clone())));
            let elliptic = value(&ratio).is_some_and(|v| v < 0.0);
            if elliptic && is_zero(&r) && !p.conditions.is_empty() && (!is_zero(&source) || p.conditions.iter().any(|c| !c.derivative.is_empty())) {
                if value(&ratio) != Some(-1.0) {
                    return Err("Dikdörtgen problemi yalnızca u_xx + u_yy = s için destekleniyor".into());
                }
                return forced::rectangle(&p, &source);
            }
            if !elliptic && !p.conditions.is_empty() && (forced::needed(&p, &source) || !is_zero(&r)) {
                return forced::evolve(&p, true, &ratio, &r, &source);
            }
            if !is_zero(&source) || !is_zero(&r) {
                return Err("Bu kaynak terimli denklem için başlangıç veya sınır koşulları gerekli".into());
            }
            let c2 = simplify(&neg(div(p.coeffs[&xx].clone(), p.coeffs[&tt].clone())));
            return match value(&c2) {
                Some(v) if v < 0.0 => p.laplace(-v),
                _ => p.wave(&sqrt(c2)),
            };
        }
        Err("Bu kısmi diferansiyel denklem için kapalı form yöntemi yok (birinci mertebe, ısı, dalga ve Laplace destekleniyor)".into())
    })
}

/// End condition of an interval problem.
#[derive(Clone, Copy, PartialEq, Debug)]
enum End {
    Dirichlet,
    Neumann,
}

struct Interval {
    a: Expr,
    length: Expr,
    ends: (End, End),
    values: (Expr, Expr),
}

/// `Σ_{n≥1} coeff(n) φ_n(x) T(n,t)`, or a finite sum when the data are eigenfunctions.
struct Modes {
    /// (frequency ω, coefficient) for data that are finite combinations
    finite: Option<Vec<(Expr, Expr)>>,
    /// general coefficient as an expression in `n`
    general: Expr,
    /// mean value (Neumann–Neumann only)
    mean: Expr,
}

impl Problem {
    fn first_order(&self) -> Vec<(&str, &Expr)> {
        let mut v: Vec<(&str, &Expr)> = Vec::new();
        for (name, key) in [("t", &self.t), ("x", &self.x)] {
            if let Some(c) = self.coeffs.get(key) {
                v.push((name, c));
            }
        }
        v
    }

    fn explicit(&self, u: Expr, method: &str) -> Result<PdeSolution, String> {
        Ok(PdeSolution { solution: Expr::Equation(Box::new(var(&self.func)), Box::new(simplify(&u))), method: method.into() })
    }

    /// Value of the condition `d(x, 0)`.
    fn initial(&self, d: &str) -> Option<Expr> {
        self.conditions
            .iter()
            .find(|c| c.derivative == d && c.args[0] == var(&self.x) && is_zero(&c.args[1]))
            .map(|c| c.value.clone())
    }

    fn burgers(&self, a: &Expr, b: &Expr) -> Result<PdeSolution, String> {
        let u = var(&self.func);
        let speed = simplify(&div(b.clone(), a.clone()));
        let names = free(&speed);
        if names.contains(&self.x) || names.contains(&self.t) || names.iter().any(|n| n.starts_with(&format!("{}_", self.func))) {
            return Err("Doğrusal olmayan kısmi diferansiyel denklem desteklenmiyor".into());
        }
        // u is constant along x − s(u) t
        let foot = simplify(&sub(var(&self.x), mul(speed, var(&self.t))));
        let rhs = match self.initial("") {
            Some(f) => substitute(&f, &self.x, &foot),
            None if self.conditions.is_empty() => call("F", foot),
            None => return Err("Bu denklem için koşul u(x,0)=f(x) biçiminde olmalı".into()),
        };
        Ok(PdeSolution {
            solution: Expr::Equation(Box::new(u), Box::new(rhs)),
            method: "Karakteristikler (kapalı çözüm; ilk şok oluşana kadar geçerli)".into(),
        })
    }

    fn transport(&self) -> Result<PdeSolution, String> {
        let zero = num(0.0);
        let get = |k: &str| self.coeffs.get(k).cloned().unwrap_or(zero.clone());
        let (a, b, c) = (get(&self.x), get(&self.t), get(""));
        let (x, t) = (self.x.as_str(), self.t.as_str());
        if is_zero(&b) || is_zero(&a) {
            return Err("Denklem tek değişkene göre adi diferansiyel denklem; dsolve kullanın".into());
        }
        let speed = simplify(&div(a, b.clone()));
        let rate = simplify(&div(c, b));
        let varies = |e: &Expr| free(e).contains(x) || free(e).contains(t);
        if varies(&rate) {
            return Err("u teriminin katsayısı sabit olmalı".into());
        }
        // foot ξ(x, t): the characteristic through (x, t) meets t = 0 at ξ
        let foot = if !varies(&speed) {
            simplify(&sub(var(x), mul(speed, var(t))))
        } else {
            // x' = speed(x, t), linear in the constant: x = X0(t) + C X1(t)
            let ode = Expr::Equation(Box::new(var(&format!("{x}'"))), Box::new(speed));
            let sol = crate::ode::dsolve(&ode, x, t, &[])?;
            let path = sol.rhs().ok_or("Karakteristikler açık biçimde bulunamadı")?.clone();
            let constant = sol.constants.first().ok_or("Karakteristikler açık biçimde bulunamadı")?;
            let slope = simplify(&differentiate(&path, constant)?);
            if free(&slope).contains(constant) {
                return Err("Karakteristikler açık biçimde ters çevrilemedi".into());
            }
            let rest = substitute(&path, constant, &zero);
            let c = div(sub(var(x), rest.clone()), slope.clone());
            let at0 = |e: &Expr| simplify(&substitute(e, t, &zero));
            simplify(&add(at0(&rest), mul(at0(&slope), c)))
        };
        let profile = match self.initial("") {
            Some(f) => substitute(&f, x, &foot),
            None if self.conditions.is_empty() => call("F", foot),
            None => return Err("Bu denklem için koşul u(x,0)=f(x) biçiminde olmalı".into()),
        };
        let u = if is_zero(&rate) { profile } else { mul(exp(neg(mul(rate, var(t)))), profile) };
        self.explicit(u, "Karakteristikler yöntemi")
    }

    /// Both ends of the spatial interval, when boundary conditions are given.
    fn interval(&self) -> Result<Option<Interval>, String> {
        let mut ends = Vec::new();
        for c in &self.conditions {
            if c.args[1] != var(&self.t) {
                continue;
            }
            let kind = match c.derivative.as_str() {
                "" => End::Dirichlet,
                d if d == self.x => End::Neumann,
                _ => return Err("Sınır koşulu u(a,t) veya u_x(a,t) biçiminde olmalı".into()),
            };
            let at = value(&c.args[0]).ok_or("Sınır noktası sayı olmalı")?;
            if free(&c.value).contains(&self.t) || free(&c.value).contains(&self.x) {
                return Err("Sınır verisi x'e bağlı olamaz".into());
            }
            ends.push((at, kind, c.args[0].clone(), c.value.clone()));
        }
        ends.sort_by(|a, b| a.0.total_cmp(&b.0));
        match &ends[..] {
            [] => Ok(None),
            [l, r] if l.0 < r.0 => Ok(Some(Interval {
                a: l.2.clone(),
                length: simplify(&sub(r.2.clone(), l.2.clone())),
                ends: (l.1, r.1),
                values: (l.3.clone(), r.3.clone()),
            })),
            _ => Err("Aralığın iki ucunda birer sınır koşulu gerekli".into()),
        }
    }

    /// Steady state that carries constant boundary values.
    fn steady(&self, i: &Interval) -> Result<Expr, String> {
        let s = sub(var(&self.x), i.a.clone());
        let (l, r) = i.values.clone();
        Ok(simplify(&match i.ends {
            _ if is_zero(&l) && is_zero(&r) => num(0.0),
            (End::Dirichlet, End::Dirichlet) => add(l.clone(), mul(div(sub(r, l), i.length.clone()), s)),
            (End::Dirichlet, End::Neumann) => add(l, mul(r, s)),
            (End::Neumann, End::Dirichlet) => add(r, mul(l, sub(s, i.length.clone()))),
            _ => return Err("İki ucu da Neumann olan problemde sınır değerleri sıfır olmalı".into()),
        }))
    }

    fn heat(&self, k: &Expr, r: &Expr) -> Result<PdeSolution, String> {
        let (x, t) = (var(&self.x), var(&self.t));
        let growth = |u: Expr| if is_zero(r) { u } else { mul(exp(mul(r.clone(), t.clone())), u) };
        let Some(f) = self.initial("") else {
            if !self.conditions.is_empty() {
                return Err("Isı denklemi için u(x,0)=f(x) başlangıç koşulu gerekli".into());
            }
            // separated solution
            let l = var("λ");
            let wave = add(mul(var("C1"), call("cos", mul(l.clone(), x.clone()))), mul(var("C2"), call("sin", mul(l.clone(), x))));
            let decay = exp(neg(mul(mul(k.clone(), pow(l, num(2.0))), t.clone())));
            return self.explicit(growth(mul(decay, wave)), "Değişkenlere ayırma (λ keyfi; çözümler toplanabilir)");
        };
        let Some(i) = self.interval()? else {
            let u = self.heat_line(&f, k)?;
            return self.explicit(growth(u.0), u.1);
        };
        if !is_zero(r) && !(is_zero(&i.values.0) && is_zero(&i.values.1)) {
            return Err("u terimli ısı denkleminde sınır değerleri sıfır olmalı".into());
        }
        let steady = self.steady(&i)?;
        let modes = self.modes(&sub(f, steady.clone()), &i);
        let u = self.assemble(&modes, None, &i, &|w| exp(neg(mul(mul(k.clone(), pow(w.clone(), num(2.0))), t.clone()))), &|_| num(0.0));
        self.explicit(growth(add(steady, u)), "Özfonksiyon serisi (ısı denklemi)")
    }

    /// Heat flow on the whole line.
    fn heat_line(&self, f: &Expr, k: &Expr) -> Result<(Expr, &'static str), String> {
        let (x, t) = (self.x.as_str(), var(&self.t));
        // polynomials and eigenfunctions: Σ (k t)^n f^{(2n)}/n!
        if let Some(p) = UniPoly::from_expr(f, x) {
            let (mut u, mut d, mut factorial) = (f.clone(), f.clone(), 1.0);
            for n in 1..=p.degree() / 2 {
                d = simplify(&differentiate(&simplify(&differentiate(&d, x)?), x)?);
                factorial *= n as f64;
                u = add(u, mul(div(pow(mul(k.clone(), t.clone()), num(n as f64)), num(factorial)), d.clone()));
            }
            return Ok((u, "Isı polinomu (tüm doğru)"));
        }
        let mut terms = Vec::new();
        split_sum(f, false, &mut terms);
        let mut total: Option<Expr> = None;
        for (term, minus) in terms {
            let Some(mut u) = self.heat_term(&term, k) else {
                // Poisson integral with the heat kernel
                let s = var("ξ");
                let four = mul(num(4.0), mul(k.clone(), t.clone()));
                let kernel = div(exp(neg(div(pow(sub(var(x), s.clone()), num(2.0)), four.clone()))), sqrt(mul(var("π"), four)));
                let body = mul(kernel, substitute(f, x, &s));
                let u = Expr::Integral {
                    var: "ξ".into(),
                    lower: Box::new(neg(num_inf())),
                    upper: Box::new(num_inf()),
                    body: Box::new(body),
                };
                return Ok((u, "Isı çekirdeği (Poisson integrali)"));
            };
            if minus {
                u = neg(u);
            }
            total = Some(match total {
                Some(a) => add(a, u),
                None => u,
            });
        }
        Ok((total.ok_or("Boş başlangıç koşulu")?, "Isı çekirdeği (kapalı form)"))
    }

    fn heat_term(&self, f: &Expr, k: &Expr) -> Option<Expr> {
        let (x, t) = (self.x.as_str(), var(&self.t));
        // f'' = μ f (μ constant): e^{μ k t} f
        let d2 = simplify(&differentiate(&differentiate(f, x).ok()?, x).ok()?);
        let ratio = |at: f64| -> Option<f64> {
            let env = HashMap::from([(x.to_string(), at)]);
            Some(eval(&d2, &env).ok()? / eval(f, &env).ok()?)
        };
        let samples: Option<Vec<f64>> = [0.31, 0.83, 1.7, -0.6, 2.9].iter().map(|&s| ratio(s)).collect();
        if let Some(r) = samples
            && r.iter().all(|v| (v - r[0]).abs() < 1e-9 * (1.0 + r[0].abs()))
        {
            return Some(mul(exp(mul(mul(num(r[0]), k.clone()), t)), f.clone()));
        }
        let (c, core) = crate::calculus::constant_factor(f, x);
        // c · exp(−a x² + b x + d), a > 0
        let exponent = match &core {
            Expr::Call(g, u) if g == "exp" => Some(u),
            Expr::Pow(b, u) if **b == var("e") => Some(u),
            _ => None,
        };
        if let Some(u) = exponent {
            let p = UniPoly::from_expr(u, x)?;
            let q: Vec<f64> = p.coeffs.iter().map(|c| c.to_f64()).collect();
            let [d, b, a] = q[..] else { return None };
            if a >= 0.0 {
                return None;
            }
            // centre m = b/(2|a|), height d + b²/(4|a|)
            let (a, m) = (-a, b / (-2.0 * a));
            let spread = add(num(1.0), mul(num(4.0 * a), mul(k.clone(), t)));
            let shifted = if m == 0.0 { var(x) } else { sub(var(x), num(m)) };
            let body = exp(sub(num(d + b * b / (4.0 * a)), div(mul(num(a), pow(shifted, num(2.0))), spread.clone())));
            return Some(mul(c, div(body, sqrt(spread))));
        }
        // c · H(±(x − a))
        if let Expr::Call(g, u) = &core
            && g == "heaviside"
        {
            let p = UniPoly::from_expr(u, x).filter(|p| p.degree() == 1)?;
            let w = div((**u).clone(), mul(num(p.coeffs[1].to_f64().abs()), sqrt(mul(num(4.0), mul(k.clone(), t)))));
            return Some(mul(c, div(add(num(1.0), call("erf", w)), num(2.0))));
        }
        None
    }

    fn wave(&self, c: &Expr) -> Result<PdeSolution, String> {
        let (x, t) = (self.x.as_str(), var(&self.t));
        let ct = simplify(&mul(c.clone(), t.clone()));
        let (left, right) = (simplify(&sub(var(x), ct.clone())), simplify(&add(var(x), ct)));
        if self.conditions.is_empty() {
            return self.explicit(add(call("F", left), call("G", right)), "D'Alembert genel çözümü (F ve G keyfi)");
        }
        let f = self.initial("").ok_or("Dalga denklemi için u(x,0)=f(x) gerekli")?;
        let g = self.initial(&self.t).unwrap_or(num(0.0));
        let Some(i) = self.interval()? else {
            let half = div(add(substitute(&f, x, &left), substitute(&f, x, &right)), num(2.0));
            if is_zero(&g) {
                return self.explicit(half, "D'Alembert formülü");
            }
            let area = match symbolic_integrate(&g, x) {
                Ok(big) => sub(substitute(&big, x, &right), substitute(&big, x, &left)),
                Err(_) => Expr::Integral {
                    var: "ξ".into(),
                    lower: Box::new(left),
                    upper: Box::new(right),
                    body: Box::new(substitute(&g, x, &var("ξ"))),
                },
            };
            return self.explicit(add(half, div(area, mul(num(2.0), c.clone()))), "D'Alembert formülü");
        };
        let steady = self.steady(&i)?;
        let modes = self.modes(&sub(f, steady.clone()), &i);
        let speed = self.modes(&g, &i);
        let wt = |w: &Expr| simplify(&mul(mul(w.clone(), c.clone()), t.clone()));
        let u = self.assemble(&modes, Some(&speed), &i, &|w| call("cos", wt(w)), &|w| div(call("sin", wt(w)), simplify(&mul(w.clone(), c.clone()))));
        self.explicit(add(steady, u), "Özfonksiyon serisi (dalga denklemi)")
    }

    /// `u_xx + q u_yy = 0` on a rectangle.
    fn laplace(&self, ratio: f64) -> Result<PdeSolution, String> {
        let (x, y) = (self.x.as_str(), self.t.as_str());
        // here the residual is u_yy + ratio·u_xx = 0
        if self.conditions.is_empty() {
            let i = mul(var("i"), mul(sqrt(num(ratio)), var(y)));
            return self.explicit(add(call("F", add(var(x), i.clone())), call("G", sub(var(x), i))), "Harmonik fonksiyonların genel biçimi");
        }
        if (ratio - 1.0).abs() > 1e-14 {
            return Err("Dikdörtgen problemi yalnızca u_xx + u_yy = 0 için destekleniyor".into());
        }
        let mut sides: Vec<(bool, f64, Expr, Expr)> = Vec::new();
        for c in &self.conditions {
            if !c.derivative.is_empty() {
                return Err("Laplace denkleminde yalnızca u değerleri (Dirichlet) destekleniyor".into());
            }
            let vertical = c.args[1] == var(y);
            let fixed = if vertical { &c.args[0] } else { &c.args[1] };
            if !vertical && c.args[0] != var(x) {
                return Err("Koşul dikdörtgenin bir kenarında verilmeli".into());
            }
            sides.push((vertical, value(fixed).ok_or("Kenar konumu sayı olmalı")?, fixed.clone(), c.value.clone()));
        }
        let pair = |vertical: bool| -> Result<[(f64, Expr, Expr); 2], String> {
            let mut s: Vec<_> = sides.iter().filter(|s| s.0 == vertical).map(|s| (s.1, s.2.clone(), s.3.clone())).collect();
            s.sort_by(|a, b| a.0.total_cmp(&b.0));
            <[_; 2]>::try_from(s).ok().filter(|s| s[0].0 < s[1].0).ok_or_else(|| "Dikdörtgenin dört kenarında da koşul gerekli".to_string())
        };
        let (vx, hy) = (pair(true)?, pair(false)?);
        let mut total: Option<Expr> = None;
        // along: variable of the data; across: the other one
        for (data, along, across, span) in [(&hy, x, y, &vx), (&vx, y, x, &hy)] {
            let i = Interval {
                a: span[0].1.clone(),
                length: simplify(&sub(span[1].1.clone(), span[0].1.clone())),
                ends: (End::Dirichlet, End::Dirichlet),
                values: (num(0.0), num(0.0)),
            };
            let height = simplify(&sub(data[1].1.clone(), data[0].1.clone()));
            for (side, (_, _, f)) in data.iter().enumerate() {
                if is_zero(f) {
                    continue;
                }
                let distance = if side == 1 { sub(var(across), data[0].1.clone()) } else { sub(data[1].1.clone(), var(across)) };
                let distance = simplify(&distance);
                let modes = modes_of(f, along, &i);
                let part = assemble(along, &modes, None, &i, &|w| {
                    // sinh(w d)/sinh(w H) without overflow
                    let (d, h) = (mul(w.clone(), distance.clone()), mul(w.clone(), height.clone()));
                    let e = |a: Expr| exp(a);
                    div(
                        sub(e(sub(d.clone(), h.clone())), e(neg(add(d, h.clone())))),
                        sub(num(1.0), e(neg(mul(num(2.0), h)))),
                    )
                }, &|_| num(0.0));
                total = Some(match total {
                    Some(a) => add(a, part),
                    None => part,
                });
            }
        }
        self.explicit(total.unwrap_or(num(0.0)), "Sinüs serisi (dikdörtgende Laplace denklemi)")
    }

    fn modes(&self, f: &Expr, i: &Interval) -> Modes {
        modes_of(&simplify(f), &self.x, i)
    }

    fn assemble(&self, f: &Modes, g: Option<&Modes>, i: &Interval, time: &dyn Fn(&Expr) -> Expr, speed: &dyn Fn(&Expr) -> Expr) -> Expr {
        let mut u = assemble(&self.x, f, g, i, time, speed);
        if i.ends == (End::Neumann, End::Neumann) {
            u = add(f.mean.clone(), u);
            if let Some(g) = g
                && !is_zero(&g.mean)
            {
                u = add(u, mul(g.mean.clone(), var(&self.t)));
            }
        }
        u
    }
}

fn num_inf() -> Expr {
    Expr::Num(f64::INFINITY)
}

fn split_sum(e: &Expr, minus: bool, out: &mut Vec<(Expr, bool)>) {
    match e {
        Expr::Add(a, b) => {
            split_sum(a, minus, out);
            split_sum(b, minus, out);
        }
        Expr::Sub(a, b) => {
            split_sum(a, minus, out);
            split_sum(b, !minus, out);
        }
        Expr::Neg(a) => split_sum(a, !minus, out),
        _ => out.push((e.clone(), minus)),
    }
}

fn frequency(i: &Interval) -> Expr {
    let n = var("n");
    match i.ends {
        (a, b) if a == b => simplify(&div(mul(n, var("π")), i.length.clone())),
        _ => div(mul(sub(mul(num(2.0), n), num(1.0)), var("π")), simplify(&mul(num(2.0), i.length.clone()))),
    }
}

fn shape(i: &Interval, w: &Expr, x: &str) -> Expr {
    let s = if is_zero(&i.a) { var(x) } else { sub(var(x), i.a.clone()) };
    call(if i.ends.0 == End::Dirichlet { "sin" } else { "cos" }, simplify(&mul(w.clone(), s)))
}

fn assemble(x: &str, f: &Modes, g: Option<&Modes>, i: &Interval, time: &dyn Fn(&Expr) -> Expr, speed: &dyn Fn(&Expr) -> Expr) -> Expr {
    let finite = f.finite.is_some() && g.is_none_or(|g| g.finite.is_some());
    if finite {
        let mut u = num(0.0);
        for (modes, factor) in [(Some(f), time), (g, speed)] {
            for (w, c) in modes.and_then(|m| m.finite.as_ref()).into_iter().flatten() {
                u = add(u, mul(mul(c.clone(), factor(w)), shape(i, w, x)));
            }
        }
        return simplify(&u);
    }
    let w = frequency(i);
    let mut amplitude = mul(f.general.clone(), time(&w));
    if let Some(g) = g
        && !is_zero(&g.general)
    {
        amplitude = add(amplitude, mul(g.general.clone(), speed(&w)));
    }
    Expr::Sum {
        var: "n".into(),
        start: Box::new(num(1.0)),
        end: Box::new(num_inf()),
        body: Box::new(mul(amplitude, shape(i, &w, x))),
    }
}

fn modes_of(f: &Expr, x: &str, i: &Interval) -> Modes {
    if is_zero(f) {
        return Modes { finite: Some(vec![]), general: num(0.0), mean: num(0.0) };
    }
    let neumann = i.ends == (End::Neumann, End::Neumann);
    let shifted = if is_zero(&i.a) { f.clone() } else { simplify(&substitute(f, x, &add(var(x), i.a.clone()))) };
    if let Some((finite, mean)) = finite_modes(&shifted, x, i) {
        let general = indicator_sum(&finite, i);
        return Modes { finite: Some(finite), general, mean };
    }
    let l = i.length.clone();
    let two_over_l = simplify(&div(num(2.0), l.clone()));
    let mean = if neumann {
        let big = symbolic_integrate(&shifted, x).map(|b| sub(substitute(&b, x, &l), substitute(&b, x, &num(0.0))));
        simplify(&div(
            big.unwrap_or_else(|_| Expr::Integral { var: x.into(), lower: Box::new(num(0.0)), upper: Box::new(l.clone()), body: Box::new(shifted.clone()) }),
            l.clone(),
        ))
    } else {
        num(0.0)
    };
    let w = frequency(i);
    let general = polynomial_coefficient(&shifted, x, i, &w).unwrap_or_else(|| Expr::Integral {
        var: "ξ".into(),
        lower: Box::new(num(0.0)),
        upper: Box::new(l),
        body: Box::new(mul(
            substitute(&shifted, x, &var("ξ")),
            call(if i.ends.0 == End::Dirichlet { "sin" } else { "cos" }, mul(w.clone(), var("ξ"))),
        )),
    });
    Modes { finite: None, general: simplify(&mul(two_over_l, general)), mean }
}

/// Finite data inside an infinite series: `Σ c_k [n = n_k]` (0⁰ = 1 convention avoided).
fn indicator_sum(finite: &[(Expr, Expr)], i: &Interval) -> Expr {
    let w = frequency(i);
    let slope = simplify(&substitute(&w, "n", &num(1.0)));
    let step = if i.ends.0 == i.ends.1 { slope.clone() } else { simplify(&mul(num(2.0), slope.clone())) };
    finite.iter().fold(num(0.0), |sum, (freq, c)| {
        let index = value(&add(num(1.0), div(sub(freq.clone(), slope.clone()), step.clone()))).unwrap_or(0.0).round();
        // 1 − min(1, |n − n_k|)
        let hit = sub(num(1.0), Expr::CallMulti("min".into(), vec![num(1.0), Expr::Abs(Box::new(sub(var("n"), num(index))))]));
        add(sum, mul(c.clone(), hit))
    })
}

/// `f` as a finite combination of eigenfunctions (and a constant for Neumann ends).
fn finite_modes(f: &Expr, x: &str, i: &Interval) -> Option<(Vec<(Expr, Expr)>, Expr)> {
    let l = value(&i.length)?;
    let want = if i.ends.0 == End::Dirichlet { "sin" } else { "cos" };
    let half = i.ends.0 != i.ends.1;
    let mut terms = Vec::new();
    split_sum(f, false, &mut terms);
    let (mut out, mut mean) = (Vec::new(), num(0.0));
    for (term, minus) in terms {
        let sign = |e: Expr| if minus { simplify(&neg(e)) } else { e };
        if !free(&term).contains(x) {
            if i.ends != (End::Neumann, End::Neumann) {
                return None;
            }
            mean = add(mean, sign(term));
            continue;
        }
        let (c, core) = crate::calculus::constant_factor(&term, x);
        let Expr::Call(g, u) = &core else { return None };
        let w = simplify(&differentiate(u, x).ok()?);
        let at0 = value(&substitute(u, x, &num(0.0)))?;
        let index = value(&w)? * l / std::f64::consts::PI + if half { 0.5 } else { 0.0 };
        if g != want || at0 != 0.0 || index < 0.5 || (index - index.round()).abs() > 1e-12 {
            return None;
        }
        out.push((w, sign(c)));
    }
    Some((out, simplify(&mean)))
}

/// `∫₀^L f sin ωs ds` or `∫₀^L f cos ωs ds` for a polynomial `f`, using the exact end values
/// of the eigenfunctions.
fn polynomial_coefficient(f: &Expr, x: &str, i: &Interval, w: &Expr) -> Option<Expr> {
    UniPoly::from_expr(f, x)?;
    let sine = i.ends.0 == End::Dirichlet;
    let minus_one = |k: Expr| pow(num(-1.0), k);
    let n = var("n");
    // (sin ωL, cos ωL)
    let (sin_l, cos_l) = if i.ends.0 == i.ends.1 { (num(0.0), minus_one(n)) } else { (minus_one(add(n, num(1.0))), num(0.0)) };
    let mut derivative = f.clone();
    let mut total = num(0.0);
    let mut k = 0;
    while !is_zero(&derivative) {
        let at = |v: Expr| simplify(&substitute(&derivative, x, &v));
        let (end, start) = (at(i.length.clone()), at(num(0.0)));
        let odd = k % 2 == 1;
        // sin: −f cos/ω + f' sin/ω² + f'' cos/ω³ − …;  cos: f sin/ω + f' cos/ω² − f'' sin/ω³ − …
        let positive = if sine { matches!(k % 4, 1 | 2) } else { matches!(k % 4, 0 | 1) };
        let uses_cos = sine != odd;
        let end = if is_zero(&end) { num(0.0) } else { mul(end, if uses_cos { cos_l.clone() } else { sin_l.clone() }) };
        let boundary = match (uses_cos && !is_zero(&start), is_zero(&end)) {
            (true, true) => neg(start),
            (true, false) => sub(end, start),
            (false, _) => end,
        };
        let boundary = simplify(&boundary);
        if !is_zero(&boundary) {
            let term = div(boundary, pow(w.clone(), num((k + 1) as f64)));
            total = if positive { add(total, term) } else { sub(total, term) };
        }
        derivative = simplify(&differentiate(&derivative, x).ok()?);
        k += 1;
    }
    Some(simplify(&total))
}
