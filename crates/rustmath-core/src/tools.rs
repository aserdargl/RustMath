//! Text front end of the specialised solvers: one line in, one LaTeX or plain-text answer out.
//! Arguments are separated by `;`, named ones are written `name=value`.
use std::collections::HashMap;

use crate::bigint::BigInt;
use crate::build::parse;
use crate::cas::eval;
use crate::rational::{Rational, eval_exact_rational};

pub(crate) struct Args<'a> {
    list: Vec<&'a str>,
}

impl<'a> Args<'a> {
    fn new(input: &'a str) -> Self {
        Self { list: input.split(';').map(str::trim).filter(|s| !s.is_empty()).collect() }
    }
    /// Positional argument `i`.
    pub(crate) fn at(&self, i: usize, name: &str) -> Result<&'a str, String> {
        self.list.get(i).copied().ok_or_else(|| format!("Eksik girdi: {name}"))
    }
    /// Value of `key=…`.
    pub(crate) fn named(&self, key: &str) -> Option<&'a str> {
        self.list.iter().find_map(|s| s.split_once('=').filter(|(k, _)| k.trim() == key).map(|(_, value)| value.trim()))
    }
    pub(crate) fn len(&self) -> usize {
        self.list.len()
    }
    pub(crate) fn all(&self) -> &[&'a str] {
        &self.list
    }
}

pub(crate) fn number(s: &str) -> Result<f64, String> {
    eval(&parse(s)?, &HashMap::new()).map_err(|e| format!("'{s}' sayı değil: {e}"))
}

pub(crate) fn rational(s: &str) -> Result<Rational, String> {
    eval_exact_rational(&parse(s)?, &HashMap::new()).ok_or_else(|| format!("'{s}' kesirli sayı değil"))
}

pub(crate) fn numbers(s: &str) -> Result<Vec<f64>, String> {
    s.trim_matches(['[', ']', '(', ')']).split([',', ' ']).filter(|t| !t.is_empty()).map(number).collect()
}

/// `(target, usage, handler)`
type Handler = fn(&Args) -> Result<String, String>;

const TOOLS: &[(&str, &str, Handler)] = &[
    ("delay", "y'(x)=-y(x-1); y=1; 4   gecikmeli denklem; x≤0 geçmişi; adım sayısı", delay),
    ("fem", "f=x; 0,1; u(0)=0; u(1)=0 [; p=1; q=0; n=200] veya f=1; [0,1]x[0,1]; g=0; nokta=0.5,0.5", fem),
    ("orthopoly", "legendre_p(4,x)   hermite, laguerre_l, laguerre, chebyshev_t, chebyshev_u, gegenbauer, jacobi", orthopoly),
    ("lll", "1,1,1; -1,0,2; 3,5,6   satırların LLL-indirgenmiş tabanı", lll),
    ("relation", "pi; arctan(1/5); arctan(1/239)   tam sayı bağıntısı (LLL)", relation),
    ("minpoly", "sqrt(2)+sqrt(3) [; en büyük derece]   minimal polinom", minpoly),
    ("diophantine", "3x+5y=1   doğrusal, Pell, elips ve xy türü denklemlerin tam sayı çözümleri", diophantine),
    ("curve", "a=-1; b=0 [; p=101; P=0,0; k=2]   y²=x³+ax+b eliptik eğrisi", curve),
    ("random", "X~Normal(mu,sigma); E(X^2)   bağımsız değişkenler; E, Var, Std, Cov, P, pdf, cdf, mgf", random),
    ("test", "t; 5.1,4.9,5.3; mu=5   z, t, eşli, F, anova, uyum, bağımsızlık, ks", test),
    ("nabla", "∇·(r^2,0,0); küresel   ∇f, ∇·F, ∇×F, ∇²f; kartezyen, silindirik, küresel", nabla),
    ("metric", "r,θ; diag(1,r^2)   Christoffel, Riemann, Ricci, skaler eğrilik", metric),
    ("contract", "ij,jk->ik; [[1,2],[3,4]]; [[0,1],[1,0]]   indis daraltma", contract),
    ("uncertainty", "F/(w*h); F=100±2 [N]; w=5.0±0.1 [mm]; h=2.0±0.05 [mm]; birim=[MPa] [; r(w,h)=0.5]", uncertainty),
    ("sensitivity", "x^2*y; x=2; y=3   kısmi türevler ve bağıl duyarlılıklar", sensitivity),
    ("codegen", "sin(x*y)*exp(x*y); dil=rust [; ad=f; türev=x,y]   ortak alt ifadeli kod (rust, cpp)", codegen),
    ("forms", "(x^2-1)/(x^2+3x+2)   aynı ifadenin farklı yazılışları", forms),
];

/// Usage lines of every target.
pub fn usage() -> Vec<String> {
    TOOLS.iter().map(|(name, usage, _)| format!("--to {name:<14} {usage}")).collect()
}

/// Run a target; `None` when the name is not one of these tools.
pub fn run(target: &str, input: &str) -> Option<Result<String, String>> {
    let (_, usage, handler) = TOOLS.iter().find(|(name, ..)| *name == target)?;
    let args = Args::new(input);
    if args.len() == 0 {
        return Some(Err(format!("Kullanım: {usage}")));
    }
    Some(crate::calculus::big_stack(move || handler(&args)).map_err(|e| format!("{e}\nKullanım: {usage}")))
}

pub(crate) fn show(x: f64) -> String {
    let text = format!("{x:.10}");
    if x != 0.0 && (x.abs() < 1e-4 || x.abs() >= 1e10) {
        return format!("{x:.8e}");
    }
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" { "0".into() } else { text.into() }
}

fn delay(a: &Args) -> Result<String, String> {
    let list = crate::parser::parse_auto(a.at(0, "denklem")?);
    let equation = crate::cas::mathlist_to_expr(&list)?;
    let (func, var) = crate::ode::infer_ode_func_and_var(&list, &equation);
    let history = a.at(1, "geçmiş (y=…)")?;
    let history = parse(history.split_once('=').map_or(history, |(_, h)| h))?;
    let steps = a.at(2, "adım sayısı").map_or(Ok(3.0), number)?;
    let solution = crate::ode::delay::solve(&equation, &func, &var, &history, Rational::from_int(0), steps as usize)?;
    Ok(solution.to_latex(&func, &var))
}

fn fem(a: &Args) -> Result<String, String> {
    use crate::fem::{End, Rectangle, interval};
    let field = |key: &str, default: &str| parse(a.named(key).unwrap_or(default));
    let (p, q, f) = (field("p", "1")?, field("q", "0")?, field("f", "0")?);
    let cells = a.named("n").map(number).transpose()?.map(|n| n as usize);
    if let Some(area) = a.all().iter().find(|s| s.starts_with('[') && s.contains('x')) {
        let (x, y) = area.split_once('x').ok_or("Bölge [0,1]x[0,1] biçiminde olmalı")?;
        let (x, y) = (numbers(x)?, numbers(y)?);
        let ([x0, x1], [y0, y1]) = (&x[..], &y[..]) else { return Err("Bölge [0,1]x[0,1] biçiminde olmalı".into()) };
        let g = field("g", "0")?;
        let region = Rectangle { p: &p, q: &q, f: &f, boundary: &g, x: (*x0, *x1), y: (*y0, *y1) };
        let cells = cells.unwrap_or(32);
        let points: Vec<Vec<f64>> = a.all().iter().filter_map(|s| s.strip_prefix("nokta=")).map(numbers).collect::<Result<_, _>>()?;
        let points = if points.is_empty() { vec![vec![x0.midpoint(*x1), y0.midpoint(*y1)]] } else { points };
        let (coarse, fine) = (region.solve(cells)?, region.solve(2 * cells)?);
        let mut out = vec![format!("P1 sonlu elemanlar, {} üçgen", 8 * cells * cells)];
        for point in points {
            let [x, y] = point[..] else { return Err("Nokta x,y biçiminde olmalı".into()) };
            if !(*x0..=*x1).contains(&x) || !(*y0..=*y1).contains(&y) {
                return Err("Nokta bölgenin dışında".into());
            }
            let (c, u) = (region.value(&coarse, cells, x, y), region.value(&fine, 2 * cells, x, y));
            out.push(format!("u({}, {}) ≈ {}  (tahmini hata {:.1e})", show(x), show(y), show(u), (u - c).abs() / 3.0));
        }
        return Ok(out.join("\n"));
    }
    let bounds = a.all().iter().find(|s| !s.contains('=')).ok_or("Aralık 0,1 biçiminde verilmeli")?;
    let bounds = numbers(bounds)?;
    let [lo, hi] = bounds[..] else { return Err("Aralık 0,1 biçiminde verilmeli".into()) };
    let mut ends = [None, None];
    for s in a.all().iter().filter(|s| s.starts_with('u')) {
        let (_, x, order, value) = crate::ode::parse_ic(s, Some("u"))?;
        let k = if x == lo { 0 } else if x == hi { 1 } else { return Err("Koşullar aralığın uçlarında verilmeli".into()) };
        ends[k] = Some(match order {
            0 => End::Value(value),
            1 => End::Slope(value),
            _ => return Err("Uç koşulu u ya da u' için olmalı".into()),
        });
    }
    let [Some(left), Some(right)] = ends else { return Err("İki uçta da koşul gerekli".into()) };
    let elements = cells.unwrap_or(200).next_multiple_of(4);
    let coarse = interval(&p, &q, &f, lo, hi, (left, right), elements)?;
    let fine = interval(&p, &q, &f, lo, hi, (left, right), 2 * elements)?;
    let mut out = vec![format!("P1 sonlu elemanlar, {} eleman", 2 * elements)];
    for k in 0..=4 {
        let (c, u) = (coarse[k * elements / 4], fine[k * elements / 2]);
        out.push(format!("u({}) ≈ {}  (tahmini hata {:.1e})", show(lo + (hi - lo) * k as f64 / 4.0), show(u), (u - c).abs() / 3.0));
    }
    Ok(out.join("\n"))
}

fn orthopoly(a: &Args) -> Result<String, String> {
    let crate::cas::Expr::CallMulti(name, args) = parse(a.at(0, "polinom")?)? else { return Err("hermite(3,x) gibi bir çağrı bekleniyordu".into()) };
    let (x, parameters) = args.split_last().ok_or("Eksik parametre")?;
    let parameters: Vec<Rational> = parameters
        .iter()
        .map(|p| eval_exact_rational(p, &HashMap::new()).ok_or("Parametreler kesirli sayı olmalı"))
        .collect::<Result<_, _>>()?;
    let p = crate::hypergeometric::polynomial(&name, &parameters).ok_or("Bilinmeyen polinom ailesi, 60'tan büyük derece veya taşma")?;
    let e = crate::calculus::substitute(&p.to_expr("x"), "x", x);
    Ok(crate::cas::expr_to_latex(&e))
}

fn integers(s: &str) -> Result<Vec<BigInt>, String> {
    s.trim_matches(['[', ']']).split([',', ' ']).filter(|t| !t.is_empty()).map(|t| BigInt::parse_str(t).ok_or_else(|| format!("'{t}' tam sayı değil"))).collect()
}

fn lll(a: &Args) -> Result<String, String> {
    let rows: Vec<Vec<BigInt>> = a.all().iter().map(|s| integers(s)).collect::<Result<_, _>>()?;
    let reduced = crate::lattice::lll(&rows)?;
    let rows: Vec<String> = reduced.iter().map(|r| r.iter().map(ToString::to_string).collect::<Vec<_>>().join(" & ")).collect();
    Ok(format!("\\begin{{pmatrix}} {} \\end{{pmatrix}}", rows.join(" \\\\ ")))
}

const EVIDENCE: &str = "\n80 basamakla doğrulandı; sayısal kanıttır, ispat değildir";

fn relation(a: &Args) -> Result<String, String> {
    let values: Vec<String> = a.all().iter().map(ToString::to_string).collect();
    let Some(c) = crate::lattice::integer_relation(&values)? else { return Ok("Küçük katsayılı tam sayı bağıntısı bulunamadı".into()) };
    let mut text = String::new();
    for (c, name) in c.iter().zip(&values).filter(|(c, _)| !c.is_zero()) {
        let sign = if c.is_negative() { "-" } else if text.is_empty() { "" } else { "+" };
        text += &format!("{}{sign}{}·({name})", if text.is_empty() { "" } else { " " }, c.abs());
    }
    Ok(format!("{text} = 0{EVIDENCE}"))
}

fn minpoly(a: &Args) -> Result<String, String> {
    let degree = a.at(1, "derece").map_or(Ok(8.0), number)?;
    let Some(c) = crate::lattice::minimal_polynomial(a.at(0, "sayı")?, degree as usize)? else {
        return Ok(format!("{degree} dereceye kadar küçük katsayılı polinom bulunamadı"));
    };
    let mut text = String::new();
    for (k, c) in c.iter().enumerate().rev().filter(|(_, c)| !c.is_zero()) {
        let power = match k { 0 => String::new(), 1 => "x".into(), _ => format!("x^{{{k}}}") };
        let size = c.abs();
        let size = if size == BigInt::one() && k > 0 { String::new() } else { size.to_string() };
        let sign = if c.is_negative() { "-" } else { "+" };
        text += &if text.is_empty() { format!("{}{size}{power}", if sign == "-" { "-" } else { "" }) } else { format!(" {sign} {size}{power}") };
    }
    Ok(format!("{text} = 0{EVIDENCE}"))
}

fn diophantine(a: &Args) -> Result<String, String> {
    let crate::cas::Expr::Equation(l, r) = parse(a.at(0, "denklem")?)? else { return Err("Bir denklem bekleniyordu".into()) };
    let p = crate::poly::MultiPoly::from_expr(&crate::cas::simplify(&crate::build::sub(*l, *r))).ok_or("Denklem kesirli katsayılı polinom olmalı")?;
    crate::diophantine::solve(&p)
}

fn curve(a: &Args) -> Result<String, String> {
    use crate::curves::{Curve, Point};
    let whole = |key: &str| -> Result<Option<i128>, String> {
        a.named(key).map(|s| rational(s).and_then(|r| if r.den == 1 { Ok(r.num) } else { Err(format!("{key} tam sayı olmalı")) })).transpose()
    };
    let c = Curve::new(whole("a")?.unwrap_or(0), whole("b")?.unwrap_or(0))?;
    let write = |p: &Point| p.map_or("O".to_string(), |(x, y)| format!("({x}, {y})"));
    let torsion = c.torsion()?;
    let mut out = vec![
        format!("Δ = {}", c.discriminant()),
        format!("j = {}", c.j().ok_or("Katsayılar çok büyük")?),
        format!("Burulma grubu: {}", Curve::torsion_name(&torsion)),
        format!("Burulma noktaları: {}", torsion.iter().map(|(p, k)| format!("{} [mertebe {k}]", write(p))).collect::<Vec<_>>().join(", ")),
    ];
    if let Some(p) = whole("p")? {
        let count = c.count(u64::try_from(p).map_err(|_| "p pozitif olmalı")?)?;
        out.push(format!("#E(F_{p}) = {count},  iz = {}", p + 1 - i128::from(count)));
    }
    if let Some(text) = a.named("P") {
        let (x, y) = text.trim_matches(['(', ')']).split_once(',').ok_or("Nokta x,y biçiminde olmalı")?;
        let p = Some((rational(x)?, rational(y)?));
        if !c.contains(&p) {
            return Err("Nokta eğrinin üzerinde değil".into());
        }
        out.push(c.order(&p).map_or("P sonsuz mertebeli".to_string(), |k| format!("P'nin mertebesi {k}")));
        if let Some(k) = whole("k")? {
            let k = i64::try_from(k).map_err(|_| "k çok büyük")?;
            out.push(format!("{k}P = {}", write(&c.multiply(k, &p)?)));
        }
    }
    Ok(out.join("\n"))
}

fn random(a: &Args) -> Result<String, String> {
    let (laws, questions): (Vec<&str>, Vec<&str>) = a.all().iter().copied().partition(|s| s.contains('~'));
    if questions.is_empty() {
        return Err("Eksik girdi: soru (E(X) gibi)".into());
    }
    let model = crate::random_variables::Model::new(&laws)?;
    let lines: Vec<String> = questions.iter().map(|q| model.answer(q).map(|r| format!("{q} = {r}").replace("= \\approx", "\\approx"))).collect::<Result<_, _>>()?;
    Ok(lines.join("\n"))
}

fn test(a: &Args) -> Result<String, String> {
    use crate::hypothesis as h;
    let samples: Vec<Vec<f64>> = a.all()[1..].iter().filter(|s| !s.contains('=')).map(|s| numbers(s)).collect::<Result<_, _>>()?;
    let field = |key: &str| a.named(key).map(number).transpose();
    let need = |count: usize| if samples.len() < count { Err(format!("Bu test {count} veri listesi ister")) } else { Ok(()) };
    need(1)?;
    let mu = field("mu")?.unwrap_or(0.0);
    let sigma = field("sigma")?;
    let kind = a.at(0, "test adı")?.to_lowercase();
    let r = match kind.as_str() {
        "t" if samples.len() == 1 => h::t_one_sample(&samples[0], mu)?,
        "t" => h::t_two_sample(&samples[0], &samples[1])?,
        "z" => h::z_test(&samples[0], mu, sigma.ok_or("sigma=… gerekli")?)?,
        "ks" => h::ks_normal(&samples[0], mu, sigma.unwrap_or(1.0))?,
        "anova" => h::anova(&samples)?,
        "bağımsızlık" | "independence" => h::chi2_independence(&samples)?,
        "eşli" | "paired" | "f" | "uyum" | "fit" => {
            need(2)?;
            let (x, y) = (&samples[0], &samples[1]);
            match kind.as_str() {
                "f" => h::f_test(x, y)?,
                "uyum" | "fit" => h::chi2_fit(x, y)?,
                _ => h::t_paired(x, y)?,
            }
        }
        other => return Err(format!("Bilinmeyen test '{other}'")),
    };
    let df = if r.df.is_empty() { String::new() } else { format!(", sd = {}", r.df.iter().map(|d| show(*d)).collect::<Vec<_>>().join(", ")) };
    let mut out = vec![r.name, format!("{} = {}{df}", r.symbol, show(r.statistic)), format!("p = {}", show(r.p_value))];
    if let Some((lo, hi)) = r.interval {
        out.push(format!("%95 güven aralığı: [{}, {}]", show(lo), show(hi)));
    }
    Ok(out.join("\n"))
}

fn nabla(a: &Args) -> Result<String, String> {
    crate::fields::Coordinates::parse(a.all().get(1).copied().unwrap_or(""))?.evaluate(a.at(0, "ifade")?)
}

fn metric(a: &Args) -> Result<String, String> {
    let names: Vec<String> = a.at(0, "koordinatlar")?.split(',').map(|s| s.trim().to_string()).collect();
    Ok(crate::fields::curvature(&names, &crate::fields::read_matrix(a.at(1, "metrik")?)?)?.to_latex())
}

fn contract(a: &Args) -> Result<String, String> {
    let tensors: Vec<_> = a.all()[1..].iter().map(|s| crate::fields::Tensor::parse(s)).collect::<Result<_, _>>()?;
    Ok(crate::fields::contract(a.at(0, "kural")?, &tensors)?.to_text())
}

fn uncertainty(a: &Args) -> Result<String, String> {
    use crate::uncertainty::{Measured, propagate, rounded};
    let f = parse(a.at(0, "formül")?)?;
    let (mut inputs, mut correlations, mut unit) = (HashMap::new(), Vec::new(), None);
    for s in &a.all()[1..] {
        let (name, value) = s.split_once('=').ok_or_else(|| format!("'{s}' okunamadı; F=100±2 [N] gibi yazın"))?;
        let name = name.trim();
        if let Some(pair) = name.strip_prefix("r(").and_then(|t| t.strip_suffix(')')) {
            let (x, y) = pair.split_once(',').ok_or("Korelasyon r(a,b)=0.5 biçiminde olmalı")?;
            correlations.push((x.trim().to_string(), y.trim().to_string(), number(value)?));
        } else if name == "birim" {
            let value = value.trim();
            unit = Some(value.strip_prefix('[').and_then(|v| v.strip_suffix(']')).unwrap_or(value));
        } else {
            inputs.insert(name.to_string(), Measured::parse(value)?);
        }
    }
    let r = propagate(&f, &inputs, &correlations)?;
    let (name, scale) = match unit {
        Some(u) => {
            r.value.convert_to(u)?;
            (u.to_string(), crate::units::parse_unit(u)?.to_si)
        }
        None => (r.value.dimension.canonical_si_symbol(), 1.0),
    };
    let mut out = vec![format!("{} {name}", rounded(r.value.si_value / scale, r.deviation / scale)).trim().to_string()];
    out.push(format!("Katkılar: {}", r.shares.iter().map(|(k, s)| format!("{k} %{:.1}", s * 100.0)).collect::<Vec<_>>().join(", ")));
    if r.nonlinear {
        out.push("Uyarı: formül bu belirsizlik aralığında belirgin doğrusal değil; birinci mertebe tahmin kaba olabilir".into());
    }
    Ok(out.join("\n"))
}

fn sensitivity(a: &Args) -> Result<String, String> {
    let f = parse(a.at(0, "formül")?)?;
    let point: HashMap<String, f64> = a.all()[1..]
        .iter()
        .map(|s| s.split_once('=').ok_or_else(|| format!("'{s}' okunamadı")).and_then(|(k, x)| Ok((k.trim().to_string(), number(x)?))))
        .collect::<Result<_, String>>()?;
    let rows: Vec<String> = crate::uncertainty::sensitivity(&f, &point)?
        .iter()
        .map(|(k, d, s)| format!("∂f/∂{k} = {}{}", show(*d), s.map_or(String::new(), |s| format!(";  %1 {k} değişimi ≈ %{} f değişimi", show(s)))))
        .collect();
    Ok(rows.join("\n"))
}

fn codegen(a: &Args) -> Result<String, String> {
    use crate::codegen_shared::{Language, generate};
    let f = parse(a.at(0, "formül")?)?;
    let language = match a.named("dil").unwrap_or("rust").to_lowercase().as_str() {
        "rust" => Language::Rust,
        "cpp" | "c++" => Language::Cpp,
        other => return Err(format!("Bilinmeyen dil '{other}' (rust, cpp)")),
    };
    let by: Vec<String> = match a.named("türev").or_else(|| a.named("turev")) {
        Some(list) => list.split(',').map(|s| s.trim().to_string()).collect(),
        None => crate::build::free_vars(&f).into_iter().collect(),
    };
    generate(&f, &by, a.named("ad").unwrap_or("f"), language)
}

fn forms(a: &Args) -> Result<String, String> {
    let e = parse(a.at(0, "ifade")?)?;
    Ok(crate::advice::forms(&e).iter().map(|(label, text)| format!("{label}: {text}")).collect::<Vec<_>>().join("\n"))
}
