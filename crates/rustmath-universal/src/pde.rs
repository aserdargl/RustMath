use super::*;
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Volume {
    Hex8,
    Tet4,
    Tet10,
}
pub struct HeatBox {
    pub element: Volume,
    pub cells: [usize; 3],
    pub length: [f64; 3],
    pub k: f64,
    pub source: f64,
    pub ends: [f64; 2],
}
pub struct HeatSolution {
    pub nodes: Vec<[f64; 3]>,
    pub temperature: Vec<f64>,
    pub flux: Vec<[f64; 3]>,
    pub max_error: f64,
}
impl HeatBox {
    pub fn validate(&self) -> Result<(), String> {
        if self.cells.iter().any(|x| !(1..=256).contains(x))
            || self.cells.iter().product::<usize>() > 100000
            || self
                .length
                .iter()
                .chain([&self.k])
                .any(|x| !x.is_finite() || *x <= 0.)
            || self
                .ends
                .iter()
                .chain([&self.source])
                .any(|v| !v.is_finite())
        {
            return Err("Invalid thermal box".into());
        }
        Ok(())
    }
    pub fn check(
        &self,
        nodes: Vec<[f64; 3]>,
        temperature: Vec<f64>,
        flux: Vec<[f64; 3]>,
    ) -> Result<HeatSolution, String> {
        self.validate()?;
        if nodes.is_empty()
            || flux.is_empty()
            || nodes.len() != temperature.len()
            || nodes
                .iter()
                .chain(&flux)
                .flatten()
                .chain(&temperature)
                .any(|x| !x.is_finite())
        {
            return Err("Invalid thermal result".into());
        }
        let l = self.length[0];
        let [a, b] = self.ends;
        let mut max_error = 0f64;
        for (p, t) in nodes.iter().zip(&temperature) {
            let x = p[0];
            let error =
                (t - (a + (b - a) * x / l + self.source * x * (l - x) / (2. * self.k))).abs();
            if !error.is_finite() {
                return Err("Non-finite wall error".into());
            }
            max_error = max_error.max(error)
        }
        Ok(HeatSolution {
            nodes,
            temperature,
            flux,
            max_error,
        })
    }
}

mod elements;
mod evolution;
fn syntax() -> Fault {
    fail(Reason::Syntax, "Invalid field command")
}
fn limit() -> Fault {
    fail(Reason::ResourceLimit, "Mesh or step budget exceeded")
}
fn failed() -> Fault {
    fail(Reason::NoConvergence, "Invalid or nonconvergent field")
}
fn count(s: &str, max: usize) -> Run<usize> {
    s.parse()
        .ok()
        .filter(|n| (1..=max).contains(n))
        .ok_or_else(limit)
}
fn number(s: &str) -> Run<f64> {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(syntax)
}
fn formula(s: &str, vars: &[&str]) -> Run<Expr> {
    let e = parse(s)?;
    if names(&e).iter().any(|x| !vars.contains(&x.as_str())) {
        return Err(syntax());
    }
    Ok(e)
}
fn eval(f: &Expr, vars: &[&str], point: &[f64]) -> Run<f64> {
    let env = vars
        .iter()
        .zip(point)
        .map(|(&n, &x)| (n.to_string(), x))
        .collect();
    rm::eval(f, &env)
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(failed)
}
fn output(a: &mut Answer, labels: &[&str], data: Vec<Vec<f64>>, method: &str) -> Run {
    a.variables = labels.iter().map(|s| s.to_string()).collect();
    numerics::rows(a, data, method)?;
    a.result = format!("{method}, {} samples", a.components.len());
    Ok(())
}
pub(super) fn command(q: &Request, a: &mut Answer) -> Run {
    let args = plan::arguments(&q.input)?;
    match args.as_slice() {
        ["fem", kind, p, n, f, b] => elements::solve(kind, count(p, 3)?, count(n, 48)?, f, b, 0, a),
        ["adapt", kind, n, f, b, rounds] => {
            elements::solve(kind, 1, count(n, 16)?, f, b, count(rounds, 5)?, a)
        }
        ["spectral", n, f, b] => elements::solve("quad", 3, count(n, 20)?, f, b, 0, a),
        ["fvm", n, f, b] => elements::volume(count(n, 80)?, f, b, a),
        ["dg", rest @ ..] => evolution::dg(rest, a),
        ["system", rest @ ..] => evolution::system(rest, a),
        ["thermo", rest @ ..] => evolution::thermo(rest, a),
        _ => Err(syntax()),
    }
}
