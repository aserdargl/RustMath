//! Known solution families of nonlinear evolution equations: viscous Burgers, KdV,
//! Fisher–KPP and sine-Gordon. Every formula is substituted back into the equation.
use std::collections::HashMap;

use super::{PdeSolution, Problem, free};
use crate::build::{add, call, div, mul, n, neg, pow, sub, v};
use crate::calculus::substitute;
use crate::cas::{Expr, differentiate, eval, simplify};

impl Problem {
    fn satisfies(&self, u: &Expr) -> bool {
        let names: Vec<String> = free(&self.residual).into_iter().filter(|k| k.starts_with(&format!("{}_", self.func))).collect();
        let mut r = self.residual.clone();
        for name in names {
            let mut d = u.clone();
            for letter in name[self.func.len() + 1..].chars() {
                match differentiate(&d, &letter.to_string()) {
                    Ok(e) => d = e,
                    Err(_) => return false,
                }
            }
            r = substitute(&r, &name, &d);
        }
        r = substitute(&r, &self.func, u);
        let mut checked = 0;
        for (x, t) in [(0.3, 0.2), (-0.7, 0.5), (1.1, 0.9), (0.4, 1.3)] {
            let mut env: HashMap<String, f64> = free(&r).into_iter().map(|k| (k, 0.45)).collect();
            env.insert(self.x.clone(), x);
            env.insert(self.t.clone(), t);
            match eval(&r, &env) {
                Ok(value) if value.abs() < 1e-7 => checked += 1,
                Ok(_) => return false,
                Err(_) => {}
            }
        }
        checked >= 2
    }

    pub(super) fn nonlinear(&self) -> Result<Option<PdeSolution>, String> {
        let u = self.func.as_str();
        let constant = |e: &Expr| free(e).is_empty();
        let get = |k: &str| self.coeffs.get(k).cloned().unwrap_or(n(0.0));
        let (x, t) = (self.x.clone(), self.t.clone());
        let keys: Vec<&str> = self.coeffs.iter().filter(|(k, c)| !k.is_empty() && !super::is_zero(c)).map(|(k, _)| k.as_str()).collect();
        let (xx, xxx, tt) = (x.repeat(2), x.repeat(3), t.repeat(2));
        let is = |list: &[&str]| keys.len() == list.len() && list.iter().all(|k| keys.contains(k));
        // The equation without derivatives.
        let mut reaction = self.residual.clone();
        for name in free(&self.residual) {
            if name.starts_with(&format!("{u}_")) {
                reaction = substitute(&reaction, &name, &n(0.0));
            }
        }
        let reaction = simplify(&reaction);
        let lead = get(if is(&[tt.as_str(), xx.as_str()]) { &tt } else { &t });
        if super::is_zero(&lead) || !constant(&lead) {
            return Ok(None);
        }
        let per = |e: Expr| simplify(&div(e, lead.clone()));
        let reaction = per(reaction);
        let slope = |e: &Expr| -> Option<Expr> {
            let d = simplify(&differentiate(e, u).ok()?);
            (constant(&d) && super::is_zero(&simplify(&substitute(e, u, &n(0.0))))).then_some(d)
        };
        let family = |rhs: Expr, method: &str| -> Result<Option<PdeSolution>, String> {
            if !self.conditions.is_empty() {
                return Err(format!("{method}: verilen koşullar için kapalı çözüm yok; koşulsuz çağrı bir çözüm ailesi verir"));
            }
            let rhs = simplify(&rhs);
            Ok(self.satisfies(&rhs).then(|| PdeSolution {
                solution: Expr::Equation(Box::new(v(u)), Box::new(rhs)),
                method: format!("{method} (bir çözüm ailesi; genel çözüm değil)"),
            }))
        };
        if is(&[t.as_str(), x.as_str(), xx.as_str()]) && super::is_zero(&reaction) {
            let (Some(a), nu) = (slope(&per(get(&x))), per(neg(get(&xx)))) else { return Ok(None) };
            if !constant(&nu) || eval(&nu, &HashMap::new()).is_ok_and(|k| k <= 0.0) {
                return Ok(None);
            }
            if let Some(f) = self.initial("") {
                return self.cole_hopf(&f, &a, &nu).map(Some);
            }
            // a u = c − 2νk tanh(k(x − ct) + δ)
            let phase = add(mul(v("k"), sub(v(&x), mul(v("c"), v(&t)))), v("C1"));
            let w = sub(v("c"), mul(mul(n(2.0), mul(nu, v("k"))), call("tanh", phase)));
            return family(div(w, a), "Viskoz Burgers: yürüyen şok dalgası");
        }
        if is(&[t.as_str(), x.as_str(), xxx.as_str()]) && super::is_zero(&reaction) {
            let (Some(a), b) = (slope(&per(get(&x))), per(get(&xxx))) else { return Ok(None) };
            if !constant(&b) {
                return Ok(None);
            }
            // a u = 12βk² sech²(k(x − 4βk²t) + δ)
            let k2 = pow(v("k"), n(2.0));
            let speed = mul(n(4.0), mul(b.clone(), k2.clone()));
            let phase = add(mul(v("k"), sub(v(&x), mul(speed, v(&t)))), v("C1"));
            let w = div(mul(n(12.0), mul(b, k2)), pow(call("cosh", phase), n(2.0)));
            return family(div(w, a), "Korteweg–de Vries: soliton");
        }
        let at = |value: f64| eval(&reaction, &HashMap::from([(u.to_string(), value)])).ok();
        let shape = |g: &dyn Fn(f64) -> f64| -> Option<f64> {
            let k = at(0.4)? / g(0.4);
            [0.1, 0.7, 1.9, -0.8].iter().all(|&s| at(s).is_some_and(|y| (y - k * g(s)).abs() < 1e-9 * (1.0 + y.abs()))).then_some(k)
        };
        let diffusion = per(neg(get(&xx)));
        let Some(d) = eval(&diffusion, &HashMap::new()).ok().filter(|d| *d > 0.0) else { return Ok(None) };
        let exact = |value: f64| crate::rational::Rational::from_f64_exact(value).map_or(n(value), crate::poly::rational_to_expr);
        if is(&[t.as_str(), xx.as_str()])
            && let Some(k) = shape(&|s| s * (1.0 - s))
            && k < 0.0
        {
            // u_t = D u_xx + r u(1 − u)
            let r = exact(-k);
            let rate = call("sqrt", simplify(&div(r.clone(), mul(n(6.0), exact(d)))));
            let phase = sub(mul(rate, v(&x)), mul(div(mul(n(5.0), r), n(6.0)), v(&t)));
            let rhs = div(n(1.0), pow(add(n(1.0), mul(v("C1"), pow(v("e"), phase))), n(2.0)));
            return family(rhs, "Fisher–KPP: Ablowitz–Zeppetella dalgası");
        }
        if is(&[tt.as_str(), xx.as_str()])
            && let Some(k) = shape(&f64::sin)
            && k > 0.0
        {
            // u_tt − c²u_xx + m² sin u = 0, |v| < c
            let width = call("sqrt", sub(exact(d), pow(v("v"), n(2.0))));
            let phase = add(div(mul(call("sqrt", exact(k)), sub(v(&x), mul(v("v"), v(&t)))), width), v("C1"));
            return family(mul(n(4.0), call("arctan", pow(v("e"), phase))), "Sinüs-Gordon: kink");
        }
        Ok(None)
    }

    /// `u_t + a u u_x = ν u_xx` with `u(x, 0) = f(x)` as a quotient of integrals.
    fn cole_hopf(&self, f: &Expr, a: &Expr, nu: &Expr) -> Result<PdeSolution, String> {
        let s = "s";
        let f = simplify(&mul(a.clone(), substitute(f, &self.x, &v(s))));
        let primitive = crate::calculus::symbolic_integrate(&f, s)?;
        let start = simplify(&substitute(&primitive, s, &n(0.0)));
        let potential = div(sub(primitive, start), mul(n(2.0), nu.clone()));
        let gap = sub(v(&self.x), v(s));
        let kernel = div(pow(gap.clone(), n(2.0)), mul(n(4.0), mul(nu.clone(), v(&self.t))));
        let g = pow(v("e"), simplify(&neg(add(potential, kernel))));
        let whole = |body: Expr| Expr::Integral {
            var: s.into(),
            lower: Box::new(n(f64::NEG_INFINITY)),
            upper: Box::new(n(f64::INFINITY)),
            body: Box::new(body),
        };
        let rhs = div(whole(mul(gap, g.clone())), mul(mul(a.clone(), v(&self.t)), whole(g)));
        Ok(PdeSolution {
            solution: Expr::Equation(Box::new(v(&self.func)), Box::new(rhs)),
            method: "Viskoz Burgers: Cole–Hopf dönüşümü (t > 0)".into(),
        })
    }
}
