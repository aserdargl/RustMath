//! Gröbner bases (Buchberger's algorithm over arbitrary-precision `BigRational`)
//! and symbolic-numeric solver for multivariate polynomial equation systems.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

use crate::bigint::{BigInt, BigRational};
use crate::cas::{find_roots, simplify, Expr};
use crate::poly::{Monomial, MultiPoly};
use crate::rational::Rational;

/// Monomial ordering for Gröbner basis computations.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MonomialOrder {
    /// Pure lexicographic order (`vars[0] > vars[1] > ...`), useful for variable elimination.
    Lex,
    /// Graded reverse lexicographic order, typically faster for ideal membership / reductions.
    Grevlex,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct BigMultiPoly {
    terms: BTreeMap<Monomial, BigRational>,
}

impl BigMultiPoly {
    fn zero() -> Self {
        Self {
            terms: BTreeMap::new(),
        }
    }

    fn from_multi_poly(p: &MultiPoly) -> Self {
        let mut terms = BTreeMap::new();
        for (m, &c) in &p.terms {
            if !c.is_zero() {
                terms.insert(m.clone(), BigRational::from_rational(c));
            }
        }
        Self { terms }
    }

    fn to_multi_poly(&self) -> Option<MultiPoly> {
        let mut terms = BTreeMap::new();
        for (m, c) in &self.terms {
            if !c.is_zero() {
                terms.insert(m.clone(), c.to_rational()?);
            }
        }
        Some(MultiPoly { terms })
    }

    fn sub(&self, rhs: &Self) -> Self {
        let mut terms = self.terms.clone();
        for (m, c) in &rhs.terms {
            let entry = terms
                .entry(m.clone())
                .or_insert_with(|| BigRational::from_int(BigInt::zero()));
            *entry = entry.clone() - c.clone();
            if entry.is_zero() {
                terms.remove(m);
            }
        }
        Self { terms }
    }

    fn add(&self, rhs: &Self) -> Self {
        let mut terms = self.terms.clone();
        for (m, c) in &rhs.terms {
            let entry = terms
                .entry(m.clone())
                .or_insert_with(|| BigRational::from_int(BigInt::zero()));
            *entry = entry.clone() + c.clone();
            if entry.is_zero() {
                terms.remove(m);
            }
        }
        Self { terms }
    }

    fn to_expr(&self) -> Expr {
        if self.terms.is_empty() {
            return Expr::Num(0.0);
        }
        let mut ordered: Vec<(&Monomial, &BigRational)> = self.terms.iter().collect();
        ordered.sort_by(|(m1, _), (m2, _)| {
            let d1: u32 = m1.values().sum();
            let d2: u32 = m2.values().sum();
            d2.cmp(&d1).then_with(|| m1.cmp(m2))
        });

        let mut iter = ordered.into_iter().map(|(mono, c)| {
            let neg = c.num.is_negative();
            let abs_c = BigRational {
                num: c.num.abs(),
                den: c.den.clone(),
            };
            let coeff_expr = big_rational_to_expr(&abs_c);
            let mono_expr = monomial_to_expr(mono);
            let term = match mono_expr {
                None => coeff_expr,
                Some(me) => {
                    if abs_c.num == BigInt::one() && abs_c.den == BigInt::one() {
                        me
                    } else {
                        Expr::Mul(Box::new(coeff_expr), Box::new(me))
                    }
                }
            };
            (neg, term)
        });

        let (first_neg, first_term) = iter.next().unwrap();
        let mut acc = if first_neg {
            Expr::Neg(Box::new(first_term))
        } else {
            first_term
        };
        for (neg, term) in iter {
            if neg {
                acc = Expr::Sub(Box::new(acc), Box::new(term));
            } else {
                acc = Expr::Add(Box::new(acc), Box::new(term));
            }
        }
        acc
    }
}

fn big_int_to_expr(n: &BigInt) -> Expr {
    if let Some(i) = n.to_i128() {
        const MAX_EXACT_F64_INT: i128 = 9_007_199_254_740_991;
        if (-MAX_EXACT_F64_INT..=MAX_EXACT_F64_INT).contains(&i) {
            return Expr::Num(i as f64);
        }
    }
    if n.is_negative() {
        Expr::Neg(Box::new(Expr::ExactInt(n.abs().to_string())))
    } else {
        Expr::ExactInt(n.to_string())
    }
}

fn big_rational_to_expr(r: &BigRational) -> Expr {
    if r.is_integer() {
        big_int_to_expr(&r.num)
    } else if r.num.is_negative() {
        Expr::Neg(Box::new(Expr::Div(
            Box::new(big_int_to_expr(&r.num.abs())),
            Box::new(big_int_to_expr(&r.den)),
        )))
    } else {
        Expr::Div(
            Box::new(big_int_to_expr(&r.num)),
            Box::new(big_int_to_expr(&r.den)),
        )
    }
}

fn monomial_to_expr(mono: &Monomial) -> Option<Expr> {
    let mut factors = Vec::new();
    for (v, &e) in mono {
        if e == 0 {
            continue;
        }
        if e == 1 {
            factors.push(Expr::Var(v.clone()));
        } else {
            factors.push(Expr::Pow(
                Box::new(Expr::Var(v.clone())),
                Box::new(Expr::Num(e as f64)),
            ));
        }
    }
    if factors.is_empty() {
        return None;
    }
    let mut it = factors.into_iter();
    let first = it.next().unwrap();
    Some(it.fold(first, |acc, f| Expr::Mul(Box::new(acc), Box::new(f))))
}

/// Lexicographic comparison of two monomials under `vars[0] > vars[1] > ...`.
fn cmp_lex(a: &Monomial, b: &Monomial, vars: &[String]) -> Ordering {
    for v in vars {
        let ea = a.get(v).copied().unwrap_or(0);
        let eb = b.get(v).copied().unwrap_or(0);
        match ea.cmp(&eb) {
            Ordering::Equal => continue,
            ord => return ord,
        }
    }
    Ordering::Equal
}

/// Graded reverse lexicographic comparison of two monomials under `vars[0] > vars[1] > ...`.
fn cmp_grevlex(a: &Monomial, b: &Monomial, vars: &[String]) -> Ordering {
    let da: u32 = vars.iter().map(|v| a.get(v).copied().unwrap_or(0)).sum();
    let db: u32 = vars.iter().map(|v| b.get(v).copied().unwrap_or(0)).sum();
    match da.cmp(&db) {
        Ordering::Equal => {
            for v in vars.iter().rev() {
                let ea = a.get(v).copied().unwrap_or(0);
                let eb = b.get(v).copied().unwrap_or(0);
                match eb.cmp(&ea) {
                    Ordering::Equal => continue,
                    ord => return ord,
                }
            }
            Ordering::Equal
        }
        ord => ord,
    }
}

fn cmp_monomial(a: &Monomial, b: &Monomial, vars: &[String], order: MonomialOrder) -> Ordering {
    match order {
        MonomialOrder::Lex => cmp_lex(a, b, vars),
        MonomialOrder::Grevlex => cmp_grevlex(a, b, vars),
    }
}

fn leading_term_big<'a>(
    p: &'a BigMultiPoly,
    vars: &[String],
    order: MonomialOrder,
) -> Option<(&'a Monomial, &'a BigRational)> {
    p.terms
        .iter()
        .max_by(|(ma, _), (mb, _)| cmp_monomial(ma, mb, vars, order))
}

fn mono_lcm(a: &Monomial, b: &Monomial) -> Monomial {
    let mut out = a.clone();
    for (k, &eb) in b {
        let entry = out.entry(k.clone()).or_insert(0);
        if eb > *entry {
            *entry = eb;
        }
    }
    out.retain(|_, v| *v > 0);
    out
}

fn mono_divides(divisor: &Monomial, target: &Monomial) -> Option<Monomial> {
    for (k, &ed) in divisor {
        let et = target.get(k).copied().unwrap_or(0);
        if et < ed {
            return None;
        }
    }
    let mut quot = BTreeMap::new();
    for (k, &et) in target {
        let ed = divisor.get(k).copied().unwrap_or(0);
        let diff = et - ed;
        if diff > 0 {
            quot.insert(k.clone(), diff);
        }
    }
    Some(quot)
}

fn scale_and_shift_big(p: &BigMultiPoly, coeff: &BigRational, shift: &Monomial) -> BigMultiPoly {
    if coeff.is_zero() || p.terms.is_empty() {
        return BigMultiPoly::zero();
    }
    let mut terms = BTreeMap::new();
    for (m, c) in &p.terms {
        let nc = c.clone() * coeff.clone();
        if nc.is_zero() {
            continue;
        }
        let mut nm = m.clone();
        for (k, &es) in shift {
            *nm.entry(k.clone()).or_insert(0) += es;
        }
        terms.insert(nm, nc);
    }
    BigMultiPoly { terms }
}

fn make_monic_big(p: &BigMultiPoly, vars: &[String], order: MonomialOrder) -> Option<BigMultiPoly> {
    let Some((_, lc)) = leading_term_big(p, vars, order) else {
        return Some(BigMultiPoly::zero());
    };
    let inv = (BigRational::from_int(BigInt::one()) / lc.clone())?;
    Some(scale_and_shift_big(p, &inv, &BTreeMap::new()))
}

fn reduce_poly_big(
    p: &BigMultiPoly,
    basis: &[BigMultiPoly],
    vars: &[String],
    order: MonomialOrder,
) -> Option<BigMultiPoly> {
    let mut rem = BigMultiPoly::zero();
    let mut cur = p.clone();
    let mut steps = 0usize;
    while let Some((lt_m, lt_c)) =
        leading_term_big(&cur, vars, order).map(|(m, c)| (m.clone(), c.clone()))
    {
        steps += 1;
        if steps > 8192 {
            return None;
        }
        let mut divided = false;
        for g in basis {
            let Some((g_m, g_c)) = leading_term_big(g, vars, order) else {
                continue;
            };
            if let Some(q_m) = mono_divides(g_m, &lt_m) {
                let q_c = (lt_c.clone() / g_c.clone())?;
                let sub_term = scale_and_shift_big(g, &q_c, &q_m);
                cur = cur.sub(&sub_term);
                divided = true;
                break;
            }
        }
        if !divided {
            let mut single = BTreeMap::new();
            single.insert(lt_m, lt_c);
            let lt_poly = BigMultiPoly { terms: single };
            rem = rem.add(&lt_poly);
            cur = cur.sub(&lt_poly);
        }
    }
    Some(rem)
}

/// Multivariate polynomial remainder of `p` modulo `basis` under lex order.
pub fn reduce_poly(p: &MultiPoly, basis: &[MultiPoly], vars: &[String]) -> Option<MultiPoly> {
    let big_p = BigMultiPoly::from_multi_poly(p);
    let big_basis: Vec<BigMultiPoly> = basis.iter().map(BigMultiPoly::from_multi_poly).collect();
    reduce_poly_big(&big_p, &big_basis, vars, MonomialOrder::Lex)?.to_multi_poly()
}

fn s_polynomial_big(
    f: &BigMultiPoly,
    g: &BigMultiPoly,
    vars: &[String],
    order: MonomialOrder,
) -> Option<BigMultiPoly> {
    let (fm, fc) = leading_term_big(f, vars, order)?;
    let (gm, gc) = leading_term_big(g, vars, order)?;
    let lcm = mono_lcm(fm, gm);
    let sf = mono_divides(fm, &lcm)?;
    let sg = mono_divides(gm, &lcm)?;
    let inv_fc = (BigRational::from_int(BigInt::one()) / fc.clone())?;
    let inv_gc = (BigRational::from_int(BigInt::one()) / gc.clone())?;
    let tf = scale_and_shift_big(f, &inv_fc, &sf);
    let tg = scale_and_shift_big(g, &inv_gc, &sg);
    Some(tf.sub(&tg))
}

fn groebner_basis_big(
    polys: &[BigMultiPoly],
    vars: &[String],
    order: MonomialOrder,
) -> Option<Vec<BigMultiPoly>> {
    let mut basis: Vec<BigMultiPoly> = Vec::new();
    for p in polys {
        if !p.terms.is_empty() {
            basis.push(make_monic_big(p, vars, order)?);
        }
    }
    if basis.is_empty() {
        return Some(Vec::new());
    }

    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for i in 0..basis.len() {
        for j in (i + 1)..basis.len() {
            pairs.push((i, j));
        }
    }

    let mut iters = 0usize;
    while let Some((i, j)) = pairs.pop() {
        iters += 1;
        if iters > 2000 || basis.len() > 96 {
            return None;
        }
        crate::limits::tick();
        // Buchberger's product criterion: coprime leading monomials
        // already give a standard representation of the S-polynomial.
        let (mi, _) = leading_term_big(&basis[i], vars, order)?;
        let (mj, _) = leading_term_big(&basis[j], vars, order)?;
        if mi.keys().all(|v| !mj.contains_key(v)) {
            continue;
        }
        let s = s_polynomial_big(&basis[i], &basis[j], vars, order)?;
        let r = reduce_poly_big(&s, &basis, vars, order)?;
        if !r.terms.is_empty() {
            let monic = make_monic_big(&r, vars, order)?;
            if monic.terms.len() == 1 && monic.terms.keys().next().is_some_and(|m| m.is_empty()) {
                return Some(vec![monic]);
            }
            let new_idx = basis.len();
            for k in 0..new_idx {
                pairs.push((k, new_idx));
            }
            basis.push(monic);
        }
    }

    // Minimal + auto-reduced basis
    let mut minimal: Vec<BigMultiPoly> = Vec::new();
    for (idx, g) in basis.iter().enumerate() {
        let Some((gm, _)) = leading_term_big(g, vars, order) else {
            continue;
        };
        let redundant = basis.iter().enumerate().any(|(jdx, h)| {
            jdx != idx
                && leading_term_big(h, vars, order)
                    // Keep one representative when leading monomials tie.
                    .is_some_and(|(hm, _)| (hm != gm || jdx < idx) && mono_divides(hm, gm).is_some())
        });
        if !redundant {
            minimal.push(g.clone());
        }
    }
    let mut reduced = Vec::with_capacity(minimal.len());
    for i in 0..minimal.len() {
        let others: Vec<BigMultiPoly> = minimal
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, p)| p.clone())
            .collect();
        let r = reduce_poly_big(&minimal[i], &others, vars, order)?;
        if !r.terms.is_empty() {
            reduced.push(make_monic_big(&r, vars, order)?);
        }
    }
    Some(reduced)
}

/// Compute a reduced Gröbner basis over `ℚ` for `polys` with variable order `vars` and specified [`MonomialOrder`].
pub fn groebner_basis_with_order(
    polys: &[MultiPoly],
    vars: &[String],
    order: MonomialOrder,
) -> Option<Vec<MultiPoly>> {
    if vars.iter().collect::<std::collections::BTreeSet<_>>().len() != vars.len()
        || polys.iter().any(|p| p.terms.keys().any(|m| m.keys().any(|v| !vars.contains(v))))
    {
        return None;
    }
    let big_polys: Vec<BigMultiPoly> = polys.iter().map(BigMultiPoly::from_multi_poly).collect();
    let reduced = groebner_basis_big(&big_polys, vars, order)?;
    for p in &big_polys {
        if !reduce_poly_big(p, &reduced, vars, order)?.terms.is_empty() {
            return None;
        }
    }
    reduced.iter().map(BigMultiPoly::to_multi_poly).collect()
}

/// Compute a reduced lexicographic Gröbner basis over `ℚ` for `polys` with variable order `vars`.
pub fn groebner_basis(polys: &[MultiPoly], vars: &[String]) -> Option<Vec<MultiPoly>> {
    groebner_basis_with_order(polys, vars, MonomialOrder::Lex)
}

fn poly_vars_set(p: &BigMultiPoly) -> Vec<String> {
    let mut set = std::collections::BTreeSet::new();
    for m in p.terms.keys() {
        for k in m.keys() {
            set.insert(k.clone());
        }
    }
    set.into_iter().collect()
}

fn substitute_poly_f64(expr: &Expr, env: &HashMap<String, f64>) -> Expr {
    match expr {
        Expr::Var(v) => env.get(v).map_or_else(|| expr.clone(), |&val| Expr::Num(val)),
        Expr::Neg(a) => Expr::Neg(Box::new(substitute_poly_f64(a, env))),
        Expr::Add(a, b) => Expr::Add(
            Box::new(substitute_poly_f64(a, env)),
            Box::new(substitute_poly_f64(b, env)),
        ),
        Expr::Sub(a, b) => Expr::Sub(
            Box::new(substitute_poly_f64(a, env)),
            Box::new(substitute_poly_f64(b, env)),
        ),
        Expr::Mul(a, b) => Expr::Mul(
            Box::new(substitute_poly_f64(a, env)),
            Box::new(substitute_poly_f64(b, env)),
        ),
        Expr::Div(a, b) => Expr::Div(
            Box::new(substitute_poly_f64(a, env)),
            Box::new(substitute_poly_f64(b, env)),
        ),
        Expr::Pow(a, b) => Expr::Pow(
            Box::new(substitute_poly_f64(a, env)),
            Box::new(substitute_poly_f64(b, env)),
        ),
        _ => expr.clone(),
    }
}

/// Solve a system of polynomial equations `equations` (each `lhs = rhs` or `expr = 0`)
/// over `vars` using an arbitrary-precision lexicographic Gröbner basis and triangular back-substitution.
pub fn solve_poly_system(
    equations: &[Expr],
    vars: &[&str],
) -> Result<Vec<Vec<(String, f64)>>, String> {
    if vars.is_empty() || equations.is_empty() {
        return Err("Denklem sistemi veya değişken listesi boş".into());
    }
    let var_list: Vec<String> = vars.iter().map(|s| (*s).to_string()).collect();
    let mut polys = Vec::with_capacity(equations.len());
    for eq in equations {
        let zeroed = match eq {
            Expr::Equation(l, r) => Expr::Sub(l.clone(), r.clone()),
            other => other.clone(),
        };
        let p = MultiPoly::from_expr(&zeroed)
            .ok_or_else(|| "Denklem çok değişkenli polinoma dönüştürülemedi".to_string())?;
        polys.push(BigMultiPoly::from_multi_poly(&p));
    }

    let gb = groebner_basis_big(&polys, &var_list, MonomialOrder::Lex)
        .ok_or_else(|| "Gröbner bazı hesaplanamadı".to_string())?;
    if gb.len() == 1
        && gb[0].terms.len() == 1
        && gb[0].terms.keys().next().is_some_and(|m| m.is_empty())
    {
        return Ok(Vec::new()); // Inconsistent system
    }

    let gb_exprs: Vec<(Vec<String>, Expr)> = gb
        .iter()
        .map(|p| (poly_vars_set(p), p.to_expr()))
        .collect();

    // Back-substitute from last variable to first
    let mut partials: Vec<HashMap<String, f64>> = vec![HashMap::new()];
    for idx in (0..var_list.len()).rev() {
        let target = &var_list[idx];
        let allowed: std::collections::HashSet<&str> =
            var_list[idx..].iter().map(String::as_str).collect();
        let mut next_partials = Vec::new();
        for env in &partials {
            let candidate = gb_exprs.iter().find(|(pvars, _)| {
                pvars.iter().any(|v| v == target)
                    && pvars.iter().all(|v| allowed.contains(v.as_str()))
            });
            let Some((_, raw_e)) = candidate else {
                return Err(format!("`{target}` için eliminasyon denklemi bulunamadı (sonsuz çözüm olabilir)"));
            };
            let subbed = simplify(&substitute_poly_f64(raw_e, env));
            let roots = find_roots(&subbed, target, &HashMap::new());
            for r in roots {
                let mut next_env = env.clone();
                next_env.insert(target.clone(), r);
                next_partials.push(next_env);
            }
        }
        partials = next_partials;
    }

    // Filter against all original equations and format
    let mut solutions = Vec::new();
    for env in partials {
        let ok = equations.iter().all(|eq| {
            let zeroed = match eq {
                Expr::Equation(l, r) => Expr::Sub(l.clone(), r.clone()),
                other => other.clone(),
            };
            crate::cas::eval(&zeroed, &env).is_ok_and(|v| v.abs() < 1e-6)
        });
        if ok {
            let sol: Vec<(String, f64)> = var_list
                .iter()
                .map(|v| (v.clone(), *env.get(v).unwrap_or(&0.0)))
                .collect();
            solutions.push(sol);
        }
    }
    let _ = Rational::from_int(0);
    Ok(solutions)
}
