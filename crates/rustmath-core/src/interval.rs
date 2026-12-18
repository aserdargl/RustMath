//! Verified interval arithmetic (`[lo, hi]`) with outward rounding for guaranteed
//! numerical enclosures and discontinuity / pole detection.

use std::collections::HashMap;
use std::fmt;

use serde::{Deserialize, Serialize};

use crate::cas::Expr;

/// Closed real interval `[lo, hi]` with `lo <= hi`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Interval {
    pub lo: f64,
    pub hi: f64,
}

#[inline]
fn next_down(x: f64) -> f64 {
    if x.is_nan() || x == f64::NEG_INFINITY {
        return x;
    }
    if x == 0.0 {
        return -f64::from_bits(1);
    }
    let bits = x.to_bits();
    let next = if x > 0.0 { bits - 1 } else { bits + 1 };
    f64::from_bits(next)
}

#[inline]
fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let bits = x.to_bits();
    let next = if x >= 0.0 { bits + 1 } else { bits - 1 };
    f64::from_bits(next)
}

impl Interval {
    pub const ENTIRE: Self = Self {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };

    pub fn new(lo: f64, hi: f64) -> Option<Self> {
        if lo.is_nan() || hi.is_nan() || lo > hi {
            None
        } else {
            Some(Self { lo, hi })
        }
    }

    pub fn point(x: f64) -> Option<Self> {
        if x.is_nan() {
            None
        } else {
            Some(Self { lo: x, hi: x })
        }
    }

    /// Outward-rounded enclosure for a single `f64` value.
    pub fn around(x: f64) -> Option<Self> {
        if x.is_nan() {
            None
        } else {
            Some(Self {
                lo: next_down(x),
                hi: next_up(x),
            })
        }
    }

    pub fn width(&self) -> f64 {
        self.hi - self.lo
    }

    pub fn midpoint(&self) -> f64 {
        self.lo.midpoint(self.hi)
    }

    pub fn contains(&self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }

    pub fn contains_zero(&self) -> bool {
        self.lo <= 0.0 && 0.0 <= self.hi
    }

    pub fn abs(self) -> Self {
        if self.lo >= 0.0 {
            self
        } else if self.hi <= 0.0 {
            Self {
                lo: -self.hi,
                hi: -self.lo,
            }
        } else {
            Self {
                lo: 0.0,
                hi: (-self.lo).max(self.hi),
            }
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn add(self, rhs: Self) -> Self {
        Self {
            lo: next_down(self.lo + rhs.lo),
            hi: next_up(self.hi + rhs.hi),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, rhs: Self) -> Self {
        Self {
            lo: next_down(self.lo - rhs.hi),
            hi: next_up(self.hi - rhs.lo),
        }
    }

    #[allow(clippy::should_implement_trait)]
    pub fn mul(self, rhs: Self) -> Self {
        let p = [
            self.lo * rhs.lo,
            self.lo * rhs.hi,
            self.hi * rhs.lo,
            self.hi * rhs.hi,
        ];
        let lo = p.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        Self {
            lo: next_down(lo),
            hi: next_up(hi),
        }
    }

    /// Strict division: returns `None` if `rhs` contains `0.0` (possible pole/division by zero).
    pub fn checked_div(self, rhs: Self) -> Option<Self> {
        if rhs.contains_zero() {
            return None;
        }
        let inv = Self {
            lo: next_down(1.0 / rhs.hi),
            hi: next_up(1.0 / rhs.lo),
        };
        Some(self.mul(inv))
    }

    pub fn sqrt(self) -> Option<Self> {
        if self.hi < 0.0 {
            return None;
        }
        let lo = if self.lo <= 0.0 {
            0.0
        } else {
            next_down(self.lo.sqrt())
        };
        let hi = next_up(self.hi.sqrt());
        Some(Self { lo, hi })
    }

    pub fn exp(self) -> Self {
        Self {
            lo: next_down(self.lo.exp()).max(0.0),
            hi: next_up(self.hi.exp()),
        }
    }

    pub fn ln(self) -> Option<Self> {
        if self.hi <= 0.0 {
            return None;
        }
        let lo = if self.lo <= 0.0 {
            f64::NEG_INFINITY
        } else {
            next_down(self.lo.ln())
        };
        Some(Self {
            lo,
            hi: next_up(self.hi.ln()),
        })
    }

    pub fn powi(self, n: i32) -> Option<Self> {
        if n == 0 {
            return Some(Self { lo: 1.0, hi: 1.0 });
        }
        if n < 0 {
            let pos = self.powi(n.checked_neg()?)?;
            return Self { lo: 1.0, hi: 1.0 }.checked_div(pos);
        }
        let u = n as u32;
        if u % 2 == 1 || self.lo >= 0.0 {
            Some(Self {
                lo: next_down(self.lo.powi(n)),
                hi: next_up(self.hi.powi(n)),
            })
        } else if self.hi <= 0.0 {
            Some(Self {
                lo: next_down(self.hi.powi(n)),
                hi: next_up(self.lo.powi(n)),
            })
        } else {
            let max_abs = (-self.lo).max(self.hi);
            Some(Self {
                lo: 0.0,
                hi: next_up(max_abs.powi(n)),
            })
        }
    }

    pub fn sin(self) -> Self {
        if self.width() >= std::f64::consts::TAU {
            return Self { lo: -1.0, hi: 1.0 };
        }
        let a = self.lo.sin();
        let b = self.hi.sin();
        let mut lo = next_down(a.min(b)).max(-1.0);
        let mut hi = next_up(a.max(b)).min(1.0);

        // Check if pi/2 + 2*k*pi or 3*pi/2 + 2*k*pi lies in [lo, hi]
        let tau = std::f64::consts::TAU;
        let half_pi = std::f64::consts::FRAC_PI_2;
        let k_max_start = ((self.lo - half_pi) / tau).ceil();
        if half_pi + k_max_start * tau <= self.hi {
            hi = 1.0;
        }
        let three_half_pi = 3.0 * half_pi;
        let k_min_start = ((self.lo - three_half_pi) / tau).ceil();
        if three_half_pi + k_min_start * tau <= self.hi {
            lo = -1.0;
        }
        Self { lo, hi }
    }

    pub fn cos(self) -> Self {
        // cos(x) = sin(x + pi/2)
        let half_pi = Interval {
            lo: next_down(std::f64::consts::FRAC_PI_2),
            hi: next_up(std::f64::consts::FRAC_PI_2),
        };
        self.add(half_pi).sin()
    }
}

impl fmt::Display for Interval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}, {}]", self.lo, self.hi)
    }
}

/// Evaluate an `Expr` over interval variables, returning a guaranteed enclosure.
/// Returns `None` on domain errors (e.g. division by an interval containing 0, `sqrt` of negative).
pub fn eval_interval(expr: &Expr, vars: &HashMap<String, Interval>) -> Option<Interval> {
    match expr {
        Expr::Num(v) => Interval::around(*v),
        Expr::ExactInt(s) => s.parse::<f64>().ok().and_then(Interval::around),
        Expr::Var(name) => match name.as_str() {
            "pi" => Interval::around(std::f64::consts::PI),
            "e" => Interval::around(std::f64::consts::E),
            _ => vars.get(name).copied(),
        },
        Expr::Neg(a) => Some(eval_interval(a, vars)?.neg()),
        Expr::Add(a, b) => Some(eval_interval(a, vars)?.add(eval_interval(b, vars)?)),
        Expr::Sub(a, b) => Some(eval_interval(a, vars)?.sub(eval_interval(b, vars)?)),
        Expr::Mul(a, b) => Some(eval_interval(a, vars)?.mul(eval_interval(b, vars)?)),
        Expr::Div(a, b) => eval_interval(a, vars)?.checked_div(eval_interval(b, vars)?),
        Expr::Abs(a) => Some(eval_interval(a, vars)?.abs()),
        Expr::Pow(base, exp) => {
            let b = eval_interval(base, vars)?;
            if let Expr::Num(n) = exp.as_ref()
                && n.fract() == 0.0 && n.abs() < 1e6 {
                    return b.powi(n.round() as i32);
                }
            let e = eval_interval(exp, vars)?;
            if b.lo <= 0.0 {
                return None;
            }
            let ln_b = b.ln()?;
            Some(e.mul(ln_b).exp())
        }
        Expr::Call(name, arg) => {
            let x = eval_interval(arg, vars)?;
            match name.as_str() {
                "sqrt" => x.sqrt(),
                "exp" => Some(x.exp()),
                "ln" => x.ln(),
                "sin" => Some(x.sin()),
                "cos" => Some(x.cos()),
                "tan" => x.sin().checked_div(x.cos()),
                "abs" => Some(x.abs()),
                _ => None,
            }
        }
        _ => None,
    }
}

/// Isolate all simple roots of `expr(var) = 0` inside `domain` with width `<= tol`
/// using the Interval-Newton method (`X_{k+1} = (m - f(m) / f'(X_k)) ∩ X_k`).
pub fn isolate_roots_interval(expr: &Expr, var: &str, domain: Interval, tol: f64) -> Vec<Interval> {
    let Ok(deriv) = crate::cas::differentiate(expr, var) else {
        return Vec::new();
    };
    let tol = tol.max(1e-12);
    let mut stack = vec![domain];
    let mut roots = Vec::new();
    let mut iters = 0usize;

    while let Some(cur) = stack.pop() {
        iters += 1;
        if iters > 4096 {
            break;
        }
        let mut env = HashMap::new();
        env.insert(var.to_string(), cur);
        let Some(f_iv) = eval_interval(expr, &env) else {
            // Domain discontinuity: bisect if wide enough
            if cur.width() > tol * 4.0 {
                let m = cur.midpoint();
                if m > cur.lo && m < cur.hi {
                    if let Some(r) = Interval::new(m, cur.hi) {
                        stack.push(r);
                    }
                    if let Some(l) = Interval::new(cur.lo, m) {
                        stack.push(l);
                    }
                }
            }
            continue;
        };
        if !f_iv.contains_zero() {
            continue;
        }
        if cur.width() <= tol {
            roots.push(cur);
            continue;
        }

        let m = cur.midpoint();
        let mut m_env = HashMap::new();
        m_env.insert(var.to_string(), m);
        let Ok(fm) = crate::cas::eval(expr, &m_env) else {
            continue;
        };
        let Some(fm_iv) = Interval::around(fm) else {
            continue;
        };

        if let Some(df_iv) = eval_interval(&deriv, &env)
            && !df_iv.contains_zero()
                && let Some(step) = fm_iv.checked_div(df_iv)
                    && let Some(m_iv) = Interval::around(m) {
                        let newton = m_iv.sub(step);
                        let next_lo = cur.lo.max(newton.lo);
                        let next_hi = cur.hi.min(newton.hi);
                        if next_lo <= next_hi {
                            if let Some(refined) = Interval::new(next_lo, next_hi)
                                && refined.width() < cur.width() * 0.75 {
                                    stack.push(refined);
                                    continue;
                                }
                        } else {
                            continue;
                        }
                    }

        // Bisect when derivative contains 0 or Newton step didn't shrink sufficiently
        if m > cur.lo && m < cur.hi {
            if let Some(r) = Interval::new(m, cur.hi) {
                stack.push(r);
            }
            if let Some(l) = Interval::new(cur.lo, m) {
                stack.push(l);
            }
        }
    }

    roots.sort_by(|a, b| a.lo.partial_cmp(&b.lo).unwrap_or(std::cmp::Ordering::Equal));
    // Merge adjacent/overlapping root boxes
    let mut merged: Vec<Interval> = Vec::new();
    for r in roots {
        if let Some(last) = merged.last_mut()
            && r.lo <= last.hi + tol {
                last.hi = last.hi.max(r.hi);
                continue;
            }
        merged.push(r);
    }
    merged
}
