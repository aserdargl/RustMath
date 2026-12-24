//! Constant-coefficient equations in an arbitrary number of spatial coordinates.
use super::*;
use crate::calculus::products;
mod spectral;
mod whole;

type Env = HashMap<String, f64>;

// Strip only explicit, consistent multivariate argument lists. The scalar
// parser otherwise sees a parenthesized comma expression after a subscript.
pub(super) fn arguments(list: &mut MathList, signature: &mut Option<(String, Vec<char>)>) -> Result<(), String> {
    for node in &mut list.nodes {
        for slot in node.slots() {
            if let Some(child) = node.slot_mut(slot) {
                arguments(child, signature)?;
            }
        }
    }
    for j in (1..list.nodes.len()).rev() {
        let Node::Delimiter {
            kind: crate::DelimiterKind::Paren,
            body,
        } = &list.nodes[j]
        else {
            continue;
        };
        let commas = body.nodes.iter().filter(|n| matches!(n,Node::Symbol{display,..} if display==",")).count();
        if commas == 0
        {
            continue;
        }
        let head = match &list.nodes[j - 1] {
            Node::Script {
                base,
                sub: Some(_),
                sup: None,
            } if base.nodes.len() == 1 => &base.nodes[0],
            n => n,
        };
        let Node::Symbol { display, .. } = head else { continue };
        if display.chars().count() != 1 || !display.chars().all(char::is_alphabetic) {
            continue;
        }
        if commas == 1
            && !matches!(list.nodes[j-1],Node::Script{..}) && !matches!(display.as_str(),"u"|"V"|"v") {
            continue;
        }
        let error = "Fonksiyon argümanları aynı sırada, alfabetik ve t sonda olmalı.";
        let text = crate::export::to_unicode_plain(body).replace(' ', "");
        let mut vars = vec![];
        for arg in text.split(',') {
            let Some(c) = arg.chars().next().filter(|c| arg.chars().count() == 1 && (c.is_ascii_alphabetic() || *c == 'θ')) else {
                return Err(error.into());
            };
            if vars.last().is_some_and(|&v| (v == 't', v) >= (c == 't', c)) {
                return Err(error.into());
            }
            vars.push(c);
        }
        let current = (display.clone(), vars);
        if signature.as_ref().is_some_and(|old| *old != current) {
            return Err(error.into());
        }
        *signature = Some(current);
        list.nodes.remove(j);
    }
    Ok(())
}

/// Accept the common plain-text spelling u_xx as well as u_{xx}.
pub(super) fn braces(input: &str) -> String {
    let mut out = String::new();
    let mut chars = input.chars().peekable();
    while let Some(c) = chars.next() {
        out.push(c);
        if c == '_'
            && let Some(&a) = chars.peek()
            && a.is_ascii_lowercase()
        {
            chars.next();
            if chars.peek() == Some(&a) {
                chars.next();
                out.push_str(&format!("{{{a}{a}}}"));
            } else {
                out.push(a);
            }
        }
    }
    out
}

#[derive(Clone)]
enum Operator {
    Heat { diffusion: Expr, reaction: Expr },
    Wave { speed2: Expr },
    Poisson,
    Transport(Vec<Expr>),
}

struct ProblemNd {
    coordinates: Vec<String>,
    op: Operator,
    source: Expr,
    axes: Vec<Interval>,
    initial: Option<Expr>,
    velocity: Option<Expr>,
    params: Env,
}

fn square(e: Expr) -> Expr {
    pow(e, num(2.))
}
fn sum(it: impl Iterator<Item = Expr>) -> Expr {
    it.fold(num(0.), add)
}
fn close(a: f64, b: f64, tolerance: f64) -> Result<(), String> {
    if !a.is_finite() || !b.is_finite() || (a - b).abs() > tolerance * (1. + a.abs() + b.abs()) {
        Err("Denklem, sınır veya başlangıç koşulu doğrulanamadı.".into())
    } else {
        Ok(())
    }
}

// The whole real axis must be regular; in particular, never cancel a pole in data.
fn smooth(e: &Expr, variables: &[String]) -> bool {
    use Expr::*;
    let test = |a| smooth(a, variables);
    match e {
        Var(v) if variables.contains(v) => true,
        Add(a, b) | Sub(a, b) | Mul(a, b) => test(a) && test(b),
        Neg(a) => test(a),
        Div(a, b) => test(a) && value(b).is_some_and(|v| v != 0.),
        Pow(a, b) => {
            value(a).is_some_and(|x| x > 0.) && test(b)
                || test(a) && value(b).is_some_and(|v| (0.0..=100.).contains(&v) && v.fract() == 0.)
        }
        Call(f, a) if matches!(f.as_str(), "sin" | "cos" | "exp" | "sinh" | "cosh") => test(a),
        _ => value(e).is_some(),
    }
}

pub(super) fn solve(func: String, mut vars: Vec<char>, residual: Expr, raw: &[&str]) -> Result<PdeSolution, String> {
    let mut conditions = raw
        .iter()
        .map(|c| parse_condition(c, &func))
        .collect::<Result<Vec<_>, _>>()?;
    let timed = vars.contains(&'t');
    // A zero transport speed may leave a coordinate absent from the equation.
    if timed && let Some(c) = conditions.iter().find(|c| c.args.last().is_some_and(is_zero)) {
        for arg in &c.args {
            if let Expr::Var(v) = arg
                && v.len() == 1
                && v.as_bytes()[0].is_ascii_lowercase()
            {
                let a = v.as_bytes()[0] as char;
                if !vars.contains(&a) {
                    vars.push(a);
                }
            }
        }
        vars.sort_by_key(|a| (*a == 't', *a));
    }
    let all = vars.iter().map(char::to_string).collect::<Vec<_>>();
    let n = all.len() - usize::from(timed);
    if n < 2 || all.contains(&func) || all.iter().any(|v| v == "e") {
        return Err("En az iki farklı uzay değişkeni gerekli.".into());
    }
    let coordinates = all[..n].to_vec();
    let names = all.iter().map(String::as_str).collect::<Vec<_>>();
    let residual = products(&residual, &names);
    let unknowns = free(&residual)
        .into_iter()
        .filter(|v| *v == func || v.starts_with(&format!("{func}_")))
        .collect::<Vec<_>>();
    let (coeffs, rest) = crate::linear::decompose(&residual, &unknowns)?;
    if timed && unknowns.iter().all(|u| u.split_once('_').is_none_or(|(_,d)| d.trim_matches(['{','}']).len()==1))
        && unknowns.iter().zip(&coeffs).any(|(u,c)| u==&func || free(c).iter().any(|v|all.contains(v))) {
        return super::variable::transport(&func, &all, &residual, &conditions);
    }
    let allowed = free(&residual).into_iter().collect::<Vec<_>>();
    if !smooth(&residual, &allowed) {
        return Err("Denklem tüm bölgede düzenli olmalı.".into());
    }
    let mut map = BTreeMap::new();
    let mut params = Env::new();
    for (u, c) in unknowns.iter().zip(coeffs) {
        let d = u.split_once('_').map_or("", |(_, d)| d.trim_matches(['{', '}']));
        if map.insert(d, c.clone()).is_some() {
            return Err("Türev gösterimi tutarsız.".into());
        }
        for p in free(&c) {
            if all.contains(&p) {
                return Err("Katsayılar sabit olmalı.".into());
            }
            if !matches!(p.as_str(), "e" | "pi" | "π") {
                let sample = 0.8 + 0.23 * params.len() as f64;
                params.entry(p).or_insert(sample);
            }
        }
    }
    let get = |d: &str| map.get(d).cloned().unwrap_or(num(0.));
    let wave = timed && !is_zero(&get("tt"));
    let transport = timed && map.keys().all(|d| d.len() <= 1);
    let lead = if !timed {
        get(&coordinates[0].repeat(2))
    } else if wave {
        get("tt")
    } else {
        get("t")
    };
    if value(&lead).is_none_or(|v| v == 0.) {
        return Err("Baş türev katsayısı sıfırdan farklı bir sayı olmalı.".into());
    }
    let normalized = |e| simplify(&div(e, lead.clone()));
    let source = normalized(neg(rest));
    if !smooth(&source, &all) {
        return Err("Kaynak teriminin tanım kümesi doğrulanamadı.".into());
    }
    let op = if transport {
        if !is_zero(&get("")) {
            return Err("Taşınım denkleminde u terimi desteklenmiyor.".into());
        }
        Operator::Transport(coordinates.iter().map(|v| normalized(get(v))).collect())
    } else {
        let lap = get(&coordinates[0].repeat(2));
        if is_zero(&lap)
            || coordinates.iter().any(|v| get(&v.repeat(2)) != lap)
            || map.keys().any(|d| {
                !d.is_empty()
                    && !(timed && *d == if wave { "tt" } else { "t" })
                    && !coordinates.iter().any(|v| v.repeat(2) == *d)
            })
        {
            return Err("Her uzay yönünde aynı sabit katsayılı ikinci türev gerekli.".into());
        }
        if !timed {
            if !is_zero(&get("")) {
                return Err("Laplace/Poisson denkleminde u terimi desteklenmiyor.".into());
            }
            Operator::Poisson
        } else {
            let k = normalized(neg(lap));
            if !is_zero(&source) || eval(&k, &params)? <= 0. {
                return Err("Isı ve dalga için kaynak sıfır, yayılım katsayısı pozitif olmalı.".into());
            }
            if wave {
                if !is_zero(&get("")) {
                    return Err("Dalga denkleminde u terimi desteklenmiyor.".into());
                }
                Operator::Wave { speed2: k }
            } else {
                Operator::Heat {
                    diffusion: k,
                    reaction: normalized(neg(get(""))),
                }
            }
        }
    };
    let mut initial = None;
    let mut velocity = None;
    let mut faces = vec![vec![]; n];
    for c in &mut conditions {
        if c.args.len() != all.len() {
            return Err(format!("Koşul argümanları {} sırasında olmalı.", names.join(",")));
        }
        let fixed = c
            .args
            .iter()
            .zip(&all)
            .enumerate()
            .filter(|(_, (a, v))| **a != var(v))
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let [axis] = fixed[..] else {
            return Err("Koşulda yalnızca bir koordinat sabit olmalı.".into());
        };
        let pos = &c.args[axis];
        let at = value(pos).ok_or("Koşul konumu sayısal olmalı.")?;
        let data = products(&c.value, &names);
        if !smooth(&data, &all) || free(&data).contains(&all[axis]) {
            return Err("Koşul yalnızca serbest koordinatlara bağlı ve düzenli olmalı.".into());
        }
        if axis == n {
            let slot = match c.derivative.as_str() {
                "" => &mut initial,
                "t" if wave => &mut velocity,
                _ => return Err("Geçersiz başlangıç türevi.".into()),
            };
            if at != 0. || slot.replace(data).is_some() {
                return Err("Her başlangıç koşulu bir kez, t = 0 için verilmeli.".into());
            }
        } else {
            let end = match c.derivative.as_str() {
                "" => End::Dirichlet,
                v if timed && v == coordinates[axis] => End::Neumann,
                _ => return Err("Yüzde değer veya normal türev, Poisson için yalnızca değer gerekli.".into()),
            };
            faces[axis].push((at, pos.clone(), end, data));
        }
    }
    if timed && (initial.is_none() || wave && velocity.is_none()) {
        return Err("t = 0 için başlangıç değeri, dalgada ayrıca başlangıç hızı gerekli.".into());
    }
    let mut axes = vec![];
    if !timed || faces.iter().any(|v| !v.is_empty()) {
        if transport {
            return Err("Taşınım yalnızca tüm uzayda destekleniyor.".into());
        }
        for mut pair in faces {
            pair.sort_by(|a, b| a.0.total_cmp(&b.0));
            let [l, r] = &pair[..] else {
                return Err("Kutunun her yüzünde tam bir koşul gerekli.".into());
            };
            if l.0 != 0. || r.0 <= 0. {
                return Err("Kutu aralığı [0,L], L > 0 olmalı.".into());
            }
            axes.push(Interval {
                a: num(0.),
                length: r.1.clone(),
                ends: (l.2, r.2),
                values: (l.3.clone(), r.3.clone()),
            });
        }
    }
    let mut p = ProblemNd {
        coordinates,
        op,
        source,
        axes,
        initial,
        velocity,
        params,
    };
    let carrier = p.lift_faces()?;
    let (mut rhs, mut method) = if p.axes.is_empty() { p.whole()? } else { p.separate()? };
    if let Some(w) = carrier {
        rhs = simplify(&add(w, rhs));
        method.push_str(" + doğrulanmış sınır kaldırma");
    }
    if !p.params.is_empty() && !transport {
        method.push_str(" (yayılım katsayısı > 0)");
    }
    Ok(PdeSolution {
        solution: Expr::Equation(Box::new(var(&func)), Box::new(rhs)),
        method,
    })
}

impl ProblemNd {
    /// u = w + v. Interpolate a smooth solution between
    /// opposite faces, then check every face before solving for v.
    fn lift_faces(&mut self) -> Result<Option<Expr>, String> {
        if self.initial.is_none() || self.axes.iter().all(|b| is_zero(&b.values.0) && is_zero(&b.values.1)) {
            return Ok(None);
        }
        let error = "Yüzler doğrulanabilen tek bir çözümle uyuşmuyor.";
        let canonical = |f: &Expr| crate::poly::MultiPoly::from_expr(f).map(|p| p.to_expr());
        let agrees = |l: &Expr, r: &Expr| {
            let (a, b) = (simplify(l), simplify(r));
            a == b || crate::algebra::rational_identity(&a, &b) == Some(true)
        };
        let vars: Vec<_> = self.coordinates.iter().map(String::as_str).collect();
        // A solution may be affine along only one axis. Never clear a face
        // until the candidate satisfies the operator and every trace.
        let candidate = self.axes.iter().zip(&self.coordinates).find_map(|(b, x)| {
            let (l, r) = b.values.clone();
            let s = var(x);
            let interpolant = match b.ends {
                (End::Dirichlet, End::Dirichlet) => add(l.clone(), mul(s, div(sub(r, l), b.length.clone()))),
                (End::Dirichlet, End::Neumann) => add(l, mul(s, r)),
                (End::Neumann, End::Dirichlet) => add(r, mul(sub(s, b.length.clone()), l)),
                _ => return None,
            };
            let w = canonical(&interpolant).unwrap_or_else(|| simplify(&interpolant));
            let lap = crate::calculus::laplacian(&w, &vars).ok()?;
            let dt = differentiate(&w, "t").ok()?;
            let (lhs, rhs) = match &self.op {
                Operator::Heat { diffusion, reaction } => (
                    dt.clone(), add(mul(diffusion.clone(), lap), mul(reaction.clone(), w.clone()))
                ),
                Operator::Wave { speed2 } => (differentiate(&dt, "t").ok()?, mul(speed2.clone(), lap)),
                _ => return None,
            };
            if !agrees(&lhs, &rhs) {
                return None;
            }
            for (face, coord) in self.axes.iter().zip(&self.coordinates) {
                for (kind, pos, data) in [
                    (face.ends.0, num(0.), &face.values.0),
                    (face.ends.1, face.length.clone(), &face.values.1),
                ] {
                    let trace = if kind == End::Dirichlet { w.clone() } else { differentiate(&w, coord).ok()? };
                    if !agrees(&substitute(&trace, coord, &pos), data) {
                        return None;
                    }
                }
            }
            Some((w, dt))
        });
        let (w, dt) = candidate.ok_or(error)?;
        for b in &mut self.axes {
            b.values = (num(0.), num(0.));
        }
        if let Some(f) = self.initial.take() {
            let v = simplify(&sub(f,simplify(&substitute(&w,"t",&num(0.)))));
            self.initial = Some(canonical(&v).unwrap_or(v));
        }
        if let Some(g) = self.velocity.take() {
            let v = simplify(&sub(g,simplify(&substitute(&dt,"t",&num(0.)))));
            self.velocity = Some(canonical(&v).unwrap_or(v));
        }
        Ok(Some(w))
    }

    fn sample(&self, index: usize) -> Env {
        let mut env = self.params.clone();
        for (j, v) in self.coordinates.iter().enumerate() {
            let f = 0.17 + ((index * 29 + j * 17 + index * j * 7) % 67) as f64 / 100.;
            let x = if self.axes.is_empty() {
                3. * f - 1.47
            } else {
                f * value(&self.axes[j].length).unwrap()
            };
            env.insert(v.clone(), x);
        }
        env.insert("t".into(), 0.09 + 0.12 * index as f64);
        env
    }

    // Residual of a single separated mode (without its constant Fourier
    // amplitude), or of a whole-space answer. Check the actual expression tree.
    fn verify(
        &self,
        u: &Expr,
        source: &Expr,
        indices: &[String],
        data: Option<(&Expr, bool)>,
        face: Option<(usize, usize, &Expr)>,
    ) -> Result<(), String> {
        let diff = |e: &Expr, v: &str| differentiate(e, v).map(|d| simplify(&d));
        let dt = diff(u, "t")?;
        let dx = self
            .coordinates
            .iter()
            .map(|v| diff(u, v))
            .collect::<Result<Vec<_>, _>>()?;
        let mut lap = vec![];
        for (v, d) in self.coordinates.iter().zip(&dx) {
            lap.push(diff(d, v)?);
        }
        let lap = sum(lap.into_iter());
        let (lhs, rhs) = match &self.op {
            Operator::Heat { diffusion, reaction } => (
                dt.clone(),
                add(mul(diffusion.clone(), lap), mul(reaction.clone(), u.clone())),
            ),
            Operator::Wave { speed2 } => (diff(&dt, "t")?, mul(speed2.clone(), lap)),
            Operator::Poisson => (lap, source.clone()),
            Operator::Transport(speeds) => (
                add(
                    dt.clone(),
                    sum(speeds.iter().zip(&dx).map(|(a, d)| mul(a.clone(), d.clone()))),
                ),
                source.clone(),
            ),
        };
        for k in 0..4 {
            let mut env = self.sample(k);
            for (j, v) in indices.iter().enumerate() {
                env.insert(v.clone(), 1. + ((k + j) % 4) as f64);
            }
            close(eval(&lhs, &env)?, eval(&rhs, &env)?, 2e-7)?;
            for (i, axis) in self.axes.iter().enumerate() {
                let v = &self.coordinates[i];
                let saved = env[v];
                for (side, end) in [axis.ends.0, axis.ends.1].into_iter().enumerate() {
                    env.insert(v.clone(), if side == 0 { 0. } else { value(&axis.length).unwrap() });
                    let want = match face {
                        Some((j, s, f)) if (i, side) == (j, s) => eval(f, &env)?,
                        _ => 0.,
                    };
                    close(eval(if end == End::Dirichlet { u } else { &dx[i] }, &env)?, want, 3e-7)?;
                }
                env.insert(v.clone(), saved);
            }
            if let Some((f, speed)) = data {
                env.insert("t".into(), 0.);
                let expected = eval(f, &env)?;
                close(eval(u, &env)?, if speed { 0. } else { expected }, 1e-7)?;
                if matches!(self.op, Operator::Wave { .. }) {
                    close(eval(&dt, &env)?, if speed { expected } else { 0. }, 1e-7)?;
                }
            }
        }
        Ok(())
    }
}
