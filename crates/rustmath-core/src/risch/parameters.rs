//! Constants are the bottom levels of the same recursive reduced fraction
//! field as the tower. A Q-linear dependence test must still descend through
//! them, whereas SPDE elimination works *over* this field.
use super::*;
use std::collections::{BTreeSet, HashMap};

pub(super) fn names(e: &Expr, var: &str) -> Vec<String> {
    let mut vars = BTreeSet::new();
    crate::cas::collect_vars(e, &mut vars);
    vars.remove(var);
    vars.into_iter().collect()
}

// Internal only. ln(2) is transcendental by Lindemann-Weierstrass.
// No joint algebraic independence with π or e is assumed.
pub(super) const LOG2: &str = "\0ln2";

pub(super) fn free(s: &str) -> bool {
    !matches!(s, LOG2 | "pi" | "π" | "e" | "γ" | "euler_gamma")
}

// The base of e^g is an operator, not a second independent constant.
// Extract integer shifts so exp(g) and exp(g+1) use the same generator.
pub(super) fn normalize(e: &Expr) -> Expr {
    use Expr::*;
    match e {
        Var(v) if v == "π" => Var("pi".into()),
        Pow(a, b) if matches!(&**a,Var(s) if s=="e") => exponential(normalize(b)),
        Pow(a, b) if matches!(&**b,Num(k) if k.fract()==0. && k.abs()<=128. && *k!=0.) => {
            match normalize(a) {
                Call(n, g) if n == "exp" => exponential(times(*b.clone(), *g)),
                v => power(v, *b.clone()),
            }
        }
        // Stable numeric primitives have exact log/exp tower equivalents.
        // The final derivative check still uses the original expression.
        Call(n, a) if n == "log1p" => call("ln", plus(num(1), normalize(a))),
        Call(n, a) if n == "expm1" => minus(exponential(normalize(a)), num(1)),
        Call(n, a) if n == "logistic" => over(num(1), plus(num(1), exponential(neg(normalize(a))))),
        Call(n, a) if n == "softplus" => call("ln", plus(num(1), exponential(normalize(a)))),
        Call(n, a) if n == "exp" => exponential(normalize(a)),
        Call(n, a) if n == "ln" && matches!(&**a,Var(s) if s=="e") => num(1),
        Call(n, a) if n == "ln" && **a == num(2) => Var(LOG2.into()),
        Call(n, a) if n == "ln" && matches!(&**a,Mul(l,r) if **l==num(2) || **r==num(2)) => {
            let Mul(l, r) = &**a else { unreachable!() };
            let v = if **l == num(2) { r } else { l };
            plus(Var(LOG2.into()), normalize(&call("ln", *v.clone())))
        }
        _ => e.map_children(&mut normalize),
    }
}
fn exponential(g: Expr) -> Expr {
    let e = Expr::Var("e".into());
    let small_int = |a: &Expr| matches!(a, Expr::Num(v) if v.fract()==0. && v.abs()<=16.);
    match g {
        Expr::Add(a, b) if small_int(&b) => times(power(e, *b), call("exp", *a)),
        Expr::Add(a, b) if small_int(&a) => times(power(e, *a), call("exp", *b)),
        Expr::Sub(a, b) if small_int(&b) => times(power(e, neg(*b)), call("exp", *a)),
        x if small_int(&x) => power(e, x),
        x => call("exp", x),
    }
}

pub(super) fn environments(names: &[String]) -> Vec<HashMap<String, f64>> {
    let mut seed = 0x7b21_69ad_dc37_5621u64;
    let vars: Vec<_> = names.iter().filter(|v| free(v)).collect();
    (0..if vars.is_empty() { 1 } else { 16 })
        .map(|j| {
            vars.iter()
                .map(|&s| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    let sign = if j == 1 || (j > 1 && seed & 1 != 0) {
                        -1.
                    } else {
                        1.
                    };
                    (s.clone(), sign * (0.31 + ((seed >> 12) as f64) * 4.5e-16))
                })
                .collect()
        })
        .collect()
}

fn record(out: &mut Vec<String>, s: String) -> Result<()> {
    if !out.contains(&s) {
        if out.len() >= 64 || s.len() > 2048 {
            return Err(LIMIT.into());
        }
        out.push(s);
    }
    Ok(())
}

fn nonzero(x: &Expr, var: &str, out: &mut Vec<String>) -> Result<()> {
    use Expr::*;
    match x {
        Neg(a) | Abs(a) => nonzero(a, var, out),
        Mul(a, b) | Div(a, b) => {
            nonzero(a, var, out)?;
            nonzero(b, var, out)
        }
        Pow(a, b) if matches!(&**b, Num(_)) => nonzero(a, var, out),
        Call(n, a) if n == "sqrt" => nonzero(a, var, out),
        Call(n, _) if n == "exp" => Ok(()),
        _ => {
            let vars = names(x, "");
            if !vars.iter().any(|v| v == var) && vars.iter().any(|v| free(v)) {
                let cond = match x {
                    Add(a, b) if **b == num(1) && matches!(&**a, Var(_)) => {
                        format!("{} != -1", crate::expr_to_latex(a))
                    }
                    Add(a, b) if **a == num(1) && matches!(&**b, Var(_)) => {
                        format!("{} != -1", crate::expr_to_latex(b))
                    }
                    _ => format!("{} != 0", crate::expr_to_latex(x)),
                };
                record(out, cond)?;
            }
            Ok(())
        }
    }
}

pub(super) fn conditions(e: &Expr, var: &str, out: &mut Vec<String>) -> Result<()> {
    use Expr::*;
    match e {
        Div(a, b) => {
            nonzero(b, var, out)?;
            conditions(a, var, out)?;
            conditions(b, var, out)
        }
        Pow(a, b) => {
            if matches!(&**b,Num(v) if *v<0.) {
                nonzero(a, var, out)?;
            }
            if names(b, "").iter().any(|v| free(v) && v != var) && !matches!(&**a,Var(s) if s=="e")
            {
                record(out, format!("{} > 0 (gerçel üs)", crate::expr_to_latex(a)))?;
            }
            conditions(a, var, out)?;
            conditions(b, var, out)
        }
        Add(a, b) | Sub(a, b) | Mul(a, b) => {
            conditions(a, var, out)?;
            conditions(b, var, out)
        }
        Call(_, a) | Neg(a) | Abs(a) => conditions(a, var, out),
        Piecewise(branches) => {
            for (a, _) in branches {
                conditions(a, var, out)?;
            }
            Ok(())
        }
        _ => Ok(()),
    }
}

impl Tower {
    // A certificate only claims the generic case. Also name exceptional
    // specializations witnessed by its leading coefficients and residues.
    pub fn leading(&self, v: &F) -> Result<()> {
        if self.base == 1 {
            return Ok(());
        }
        if let F::Rat(l, p) = v
            && *l >= self.base
        {
            return self.leading(&p.0.lc());
        }
        if v.level() > 0 {
            let (a, b) = self.pair(v)?;
            let z = if b == num(0) {
                a
            } else if a == num(0) {
                b
            } else {
                plus(power(a, num(2)), power(b, num(2)))
            };
            nonzero(&z, &self.var, &mut self.exceptions.borrow_mut())?;
        }
        Ok(())
    }
    // For f'/f = A (x+h)^k + B/(x+h), a positive integer value
    // of (B+1)/(k+1) gives an explicit exceptional family: substitution
    // u=(x+h)^(k+1) leaves a polynomial times an exponential. This
    // observation never supplies a negative decision.
    pub fn polynomial_exception(&self, f: &F) -> Result<String> {
        if self.base == 1 || f.is_zero() {
            return Ok(String::new());
        }
        let rate = self.d(f)?.div(f)?;
        if rate.level() != self.base {
            return Ok(String::new());
        }
        let (a, d) = rate.parts(self.base);
        if d.deg() != 1 || a.deg() < 1 || a.0.iter().chain(&d.0).any(|c| c.level() >= self.base) {
            return Ok(String::new());
        }
        let (poly, rem) = a.qr(&d)?;
        if rem.at(0).level() == 0 {
            return Ok(String::new());
        }
        let k = poly.deg();
        let z = F::poly(self.base, d);
        if F::poly(self.base, poly.clone()) != poly.lc().mul(&z.pow(k)?)? {
            return Ok(String::new());
        }
        let degree = rem.at(0).sub(&int(k as i64))?.div(&int((k + 1) as i64))?;
        if self.pair(&degree)?.1 != num(0) {
            return Ok(String::new());
        }
        Ok(format!(
            "{} ∈ {{0, 1, 2, …}} olduğunda düzenli özel durumda polinom ile üstel fonksiyon çarpımına dönüşür ve integral temeldir.",
            self.show(&degree)?
        ))
    }
    pub fn integer_exception(&self, r: &F) -> Result<()> {
        if r.level() > 0 && r.level() < self.base {
            let text = self.show(r)?;
            let value = if text.starts_with('-') {
                self.show(&r.neg())?
            } else {
                text
            };
            record(
                &mut self.exceptions.borrow_mut(),
                format!("{value} ∉ ℤ (kutup ve derece sınırı)"),
            )?;
        }
        Ok(())
    }
}
