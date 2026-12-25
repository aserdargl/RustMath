//! Caller-owned method history. Failed attempts cannot relax a strict goal.
use super::*;
use rm::poly::UniPoly as Poly;
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum Goal {
    Balanced,
    Fast,
    Strict,
}
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Policy {
    pub goal: Goal,
    pub digits: u32,
    pub bytes: usize,
    pub milliseconds: u64,
}
impl Default for Policy {
    fn default() -> Self {
        Self {
            goal: Goal::Balanced,
            digits: 20,
            bytes: 64 << 20,
            milliseconds: 5000,
        }
    }
}
#[derive(Debug, Clone, Copy, Serialize, PartialEq, Eq)]
pub enum Method {
    Factors,
    Rational,
    Sturm,
    Decimal,
    Native,
}
use Method::*;
#[derive(Debug, Serialize)]
pub struct Attempt {
    pub method: Method,
    pub estimated_bytes: usize,
    pub status: Status,
    pub reason: Option<Reason>,
}
#[derive(Debug, Serialize)]
pub struct Plan {
    pub class: String,
    pub policy: Policy,
    pub candidates: Vec<Method>,
    pub attempts: Vec<Attempt>,
    pub selected: Option<Method>,
}
#[derive(Default, Debug, Serialize, Deserialize)]
pub struct Planner {
    history: BTreeMap<String, (u32, u32)>,
}
fn unsupported() -> Fault {
    fail(Reason::UnsupportedForm, "No compatible route")
}
fn budget() -> Fault {
    fail(Reason::ResourceLimit, "Planner budget exhausted")
}
fn split(e: &Expr, v: &str, p: &Poly) -> Option<(Poly, Poly)> {
    let Expr::Equation(l, r) = e else { return None };
    let Expr::Mul(x, _) = l.as_ref() else {
        return None;
    };
    if !matches!(**r, Expr::Num(0.)) {
        return None;
    }
    // Split the domain-filtered polynomial so cancelled poles stay excluded.
    let f = p.gcd(&Poly::from_expr(x, v)?)?;
    let g = p.div_rem(&f)?.0;
    (f.degree() > 0 && g.degree() > 0 && f.gcd(&g)?.degree() == 0).then_some((f, g))
}
fn hybrid(e: &Expr, a: &mut Answer, p: &Poly, parts: Option<(Poly, Poly)>) -> Run {
    let mut candidates = vec![];
    let mut isolate = |f: &Poly| -> Run {
        if f.degree() == 0 {
            return Ok(());
        }
        let boxes = exact::isolate(f, None).ok_or_else(unsupported)?;
        if !boxes.is_empty() {
            candidates.extend(exact::refine(f, &boxes).ok_or_else(unsupported)?)
        }
        Ok(())
    };
    if let Some((f, g)) = parts {
        isolate(&f)?;
        isolate(&g)?;
        a.step(format!(
            "Coprime factors of degrees {} + {}",
            f.degree(),
            g.degree()
        ));
    } else {
        isolate(p)?
    }
    candidates.sort_by(|x, y| x.0.total_cmp(&y.0));
    for (x, label) in candidates {
        let r = verification::residual(e, &a.variable, rm::Complex::from_real(x))
            .map_err(|_| unsupported())?;
        if !r.is_finite() || r > 1e-8 || a.roots.last().is_some_and(|r| r.re >= x) {
            return Err(fail(Reason::FailedCheck, "Root residual or separation"));
        }
        a.roots.push(Root {
            re: x,
            im: 0.,
            exact: label,
            residual: r,
        });
    }
    a.assurance
        .checks
        .push("Sturm isolation + original residual".into());
    if a.roots.is_empty() {
        a.success("∅".into(), Evidence::Exact);
        a.status = Status::NoSolution
    } else {
        roots::finish(a, Evidence::Numeric)
    }
    Ok(())
}
fn rational(q: &Request, e: &Expr, a: &mut Answer) -> Run {
    let result = super::dispatch(
        Request {
            input: format!("proof(derive,{},{})", q.input, a.variable),
            ..Default::default()
        },
        None,
    );
    if result.status != Status::Solved {
        return Err(fail(
            result.reason.unwrap_or(Reason::NoMethod),
            "No rational certificate",
        ));
    }
    a.components = result.components;
    a.trace.extend(result.trace);
    for s in a.components.first().ok_or_else(unsupported)? {
        let x = proof::rational(s)?.to_f64();
        let residual = verification::residual(e, &a.variable, rm::Complex::from_real(x))
            .map_err(|_| unsupported())?;
        if !residual.is_finite() || residual > 1e-8 {
            return Err(fail(Reason::FailedCheck, "Residual"));
        }
        a.roots.push(Root {
            re: x,
            im: 0.,
            exact: Some(s.clone()),
            residual,
        });
    }
    if a.roots.is_empty() {
        a.success("∅".into(), Evidence::Certified);
        a.status = Status::NoSolution
    } else {
        roots::finish(a, Evidence::Certified)
    }
    Ok(())
}
fn estimate(m: Method, q: &Request) -> usize {
    let base = match m {
        Native => 16,
        Rational => 48,
        Sturm => 96,
        Factors => 128,
        Decimal => 32,
    };
    (base << 10) + q.input.len() * 128 + q.digits as usize * 64
}
impl Planner {
    pub fn solve(&mut self, input: &str, p: Policy) -> Answer {
        let mut a = Answer::new(&Request {
            task: Task::Smart,
            ..Default::default()
        });
        if let Err((r, s)) = self.solve_into(input, p, &mut a) {
            a.reason = Some(r);
            a.message = Some(s);
            if r == Reason::Syntax {
                a.status = Status::Invalid
            }
        }
        a
    }
    fn solve_into(&mut self, input: &str, p: Policy, a: &mut Answer) -> Run {
        if p.digits > 1000 || p.milliseconds == 0 || p.milliseconds > 60000 || input.len() > 4096 {
            return Err(budget());
        }
        let mut q = Request {
            input: input.into(),
            digits: p.digits,
            schema_version: a.schema_version,
            ..Default::default()
        };
        let time = if cfg!(target_arch = "wasm32") {
            None
        } else {
            Some(std::time::Duration::from_millis(p.milliseconds))
        };
        let out =
            rm::limits::with_deadline(time, || self.execute(&mut q, p)).map_err(|_| budget())??;
        *a = out;
        Ok(())
    }
    fn execute(&mut self, q: &mut Request, p: Policy) -> Run<Answer> {
        let mut base = Answer::new(q);
        let es = plan::prepare(q, &mut base)?;
        if q.digits > 1000 {
            return Err(budget());
        }
        let p = Policy {
            digits: q.digits,
            ..p
        };
        if matches!(q.task, Task::Smart | Task::Explain) {
            return Err(unsupported());
        }
        plan::context(q, &mut base, &es)?;
        let v = &base.variable;
        let poly = if q.task == Task::Equation
            && q.bounds.is_none()
            && q.domain == Domain::Real
            && proof::source(&q.input, v).is_ok()
        {
            proof::valid_polynomial(&es[0], v).map(|r| r.0)
        } else {
            None
        };
        let mut methods = vec![];
        let mut class = format!("{:?}", q.task);
        let mut parts = poly.as_ref().and_then(|f| split(&es[0], v, f));
        if let Some(f) = &poly {
            class = format!(
                "{}:{}",
                if q.input.contains('/') {
                    "rational"
                } else {
                    "polynomial"
                },
                f.degree()
            );
            if parts.is_some() {
                methods.push(Factors)
            }
            if f.degree() <= 4 {
                methods.push(Rational)
            }
            methods.push(Sturm);
        } else if q.task == Task::Evaluate {
            if q.input.contains('.')
                || rm::eval_exact_big_rational(&es[0], &HashMap::new()).is_none()
            {
                class = "decimal".into();
                methods.push(Decimal)
            } else {
                class = "exact".into();
                methods.push(Native);
                methods.push(Decimal)
            }
        }
        if !methods.contains(&Native) {
            methods.push(Native)
        }
        let key = |m: Method| format!("{class}:{:?}:{m:?}", p.goal);
        methods.sort_by_key(|&m| {
            let (wins, losses) = self.history.get(&key(m)).copied().unwrap_or_default();
            let penalty = (losses as f64 + 1.) / (wins as f64 + losses as f64 + 2.);
            (
                p.goal == Goal::Strict && matches!(m, Factors | Sturm),
                if p.goal == Goal::Fast {
                    estimate(m, q)
                } else {
                    0
                },
                (penalty * 10000.) as u32,
            )
        });
        let mut report = Plan {
            class: class.clone(),
            policy: p,
            candidates: methods.clone(),
            attempts: vec![],
            selected: None,
        };
        let mut answer = Answer::new(q);
        let mut tried = false;
        for m in methods {
            rm::limits::tick();
            let bytes = estimate(m, q);
            if bytes > p.bytes {
                report.attempts.push(Attempt {
                    method: m,
                    estimated_bytes: bytes,
                    status: Status::Unknown,
                    reason: Some(Reason::ResourceLimit),
                });
                continue;
            }
            tried = true;
            let mut a = Answer::new(q);
            a.variable = base.variable.clone();
            a.conditions = base.conditions.clone();
            let result = match m {
                Native => {
                    a = super::dispatch(q.clone(), None);
                    Ok(())
                }
                Decimal => {
                    a = super::dispatch(
                        Request {
                            task: Task::Certified,
                            ..q.clone()
                        },
                        None,
                    );
                    a.task = q.task;
                    Ok(())
                }
                Rational => rational(q, &es[0], &mut a),
                Sturm | Factors => hybrid(
                    &es[0],
                    &mut a,
                    poly.as_ref().unwrap(),
                    if m == Factors { parts.take() } else { None },
                ),
            }
            .and_then(|_| {
                if matches!(m, Rational | Sturm | Factors) {
                    assurance::inspect(q, &mut a, &es)
                } else {
                    Ok(())
                }
            });
            if let Err((reason, msg)) = result {
                a = Answer::new(q);
                a.reason = Some(reason);
                a.message = Some(msg)
            }
            assurance::finish(&mut a);
            let accepted = matches!(a.status, Status::Solved | Status::NoSolution)
                && (p.goal != Goal::Strict
                    || matches!(a.evidence, Evidence::Exact | Evidence::Certified));
            let score = self.history.entry(key(m)).or_default();
            if accepted {
                score.0 = score.0.saturating_add(1)
            } else {
                score.1 = score.1.saturating_add(1)
            }
            report.attempts.push(Attempt {
                method: m,
                estimated_bytes: bytes,
                status: a.status,
                reason: if !accepted && a.reason.is_none() {
                    Some(Reason::Unverified)
                } else {
                    a.reason
                },
            });
            if accepted {
                report.selected = Some(m);
                answer = a;
                break;
            }
            if m == Native && p.goal != Goal::Strict {
                answer = a
            }
        }
        if report.selected.is_none() && answer.reason.is_none() {
            answer.reason = Some(if tried {
                Reason::Unverified
            } else {
                Reason::ResourceLimit
            })
        }
        answer.assurance.plan = Some(report);
        Ok(answer)
    }
}
pub(super) fn command(args: &[&str], a: &mut Answer) -> Run {
    let syntax = || {
        fail(
            Reason::Syntax,
            "smart(input[,goal,digits,bytes,milliseconds])",
        )
    };
    let (s, p) = match args {
        [s] => (*s, Policy::default()),
        [s, goal, d, b, t] => (
            *s,
            Policy {
                goal: match *goal {
                    "fast" => Goal::Fast,
                    "strict" => Goal::Strict,
                    "balanced" => Goal::Balanced,
                    _ => return Err(syntax()),
                },
                digits: d.parse().map_err(|_| syntax())?,
                bytes: b.parse().map_err(|_| syntax())?,
                milliseconds: t.parse().map_err(|_| syntax())?,
            },
        ),
        _ => return Err(syntax()),
    };
    Planner::default().solve_into(s, p, a)
}
