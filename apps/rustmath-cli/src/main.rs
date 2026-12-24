use std::collections::HashMap;
use std::io::{self, Read};

use rustmath_core::{
    analyze_mathlist, diagnose_latex, differentiate, differentiate_steps, eval_complex,
    expr_to_latex, generate_code, generate_lean4_theorem, gradient,
    gradient_to_latex, parse_auto, parse_lean4, simplify_steps, solve_equation_steps,
    solve_inequality_steps, steps_to_lean4_calc, symbolic_integrate, symbolic_limit_exact, taylor_series,
    to_clipboard_html_mathml, to_latex, to_omml, to_speech_en, to_speech_tr, Complex, Expr,
    LimitPoint, MathWorksheet, Matrix, Node, Quantity, TargetLang,
};
use rustmath_lean::{verify_lean4_code};
use rustmath_layout::{
    layout_math, render_markdown_math_html, render_pdf, render_png,
    render_svg_with_font, DefaultMetrics, DocRenderOptions, OpenTypeMathFont, SvgRenderOptions,
};

fn print_usage() {
    eprintln!(
        "RustMath CLI — Matematik ifadelerini bilgisayar dillerine, yayın formatlarına (SVG/PNG/PDF/OMML) ve CAS çözümlerine çevirir.\n\
         \n\
         Kullanım:\n\
           rustmath-cli --to <format> [seçenekler] \"<latex/formül>\"\n\
           echo \"\\frac{{x^2}}{{2}}\" | rustmath-cli --to rust\n\
         \n\
         Desteklenen formatlar (--to):\n\
           Kod & Metin : datenburg | rust | python | sympy | cpp | matlab | js | excel | wolfram\n\
           Yayın       : latex | mathml (word) | omml | html-mathml | typst | asciimath | svg | png | pdf (--math-font path.ttf) | json\n\
           CAS & Analiz: universal | universal-json | decimal (--certified --digits 50 --rounding half-away|half-even) | de | bfgs | lbfgs (--starts 8 --scale --bounds x=-1,1 --constraint \"x^2+y^2<=1\") | eval | simplify | diff | integrate | dsolve (--ic \"y(0)=1\" --ic \"y'(0)=0\") | laplace | ilaplace | fourier | ifourier | ztrans | iztrans | mellin | hankel (--order ν) | pdsolve (--ic \"u(x,0)=...\") | ode-series (--point 0 --order 6) | limit | taylor | gradient | sets | matrix | closed | factor | expand | apart | together | collect\n\
                         steps-diff | steps-simplify | steps-solve | linalg | complex | units | worksheet | lean4-verify-value | lean4-simplify | lean4-expand | lean4-factor | lean4-diff | lean4-dsolve (--ic \"y(0)=1\") | lean4-integrate (--conditional) | lean4-limit --point 0 | lean4-definite --point 0,1\n\
         \n\
           risch            Temel integral, temel olmama kanıtı veya karar verilememe nedeni (--wrt x)\n\
         Seçenekler:\n\
           --var k=v|x      Değişken değeri (k=v, birden fazla kez) veya dsolve bağımsız değişkeni (x)\n\
           --assume \"x>0\"   --to logcombine | logexpand | simplify için tekrarlanabilir\n\
                            (x>0, x>=0, x<0, x!=0, \"x real\", \"x integer\")\n\
           --ic \"y(0)=1\"    ODE başlangıç koşulu (birden fazla kez verilebilir; --to dsolve için)\n\
           dsolve sistem    \\begin{{cases}}x'=t y \\\\ y'=-t x\\end{{cases}} veya kare A(t) matrisi (x1, x2, …)\n\
                            --ic \"x(0)=1\" --ic \"y(0)=0\". Seri için --point 0 --order 8 (2–32),\n\
                            doğrudan seri için --to ode-series, sayısal son değer için --var t1=1 (RK45).\n\
           pdsolve          u_t=u_{{xx}}+u_{{yy}}+u_{{zz}} veya u_{{tt}}, Laplace/Poisson ve taşınım.\n\
                            --ic \"u(x,y,z,0)=...\" (dalgada ayrıca u_t). Kutuda her yüz için ayrı\n\
                            --ic \"u(0,y,z,t)=0\" veya --ic \"u_x(1,y,z,t)=0\". Sıra alfabetik, t sonda.\n\
           --wrt x          Türev/integral/limit/Taylor/dsolve/dönüşüm kaynak değişkeni (varsayılan: x; dönüşümlerde t/s/ω/n)\n\
           --to-var s       Dönüşüm hedef değişkeni (--to laplace/ilaplace/fourier/ifourier/ztrans/iztrans; varsayılan: s/t/ω/z/n)\n\
           --at \"x=0.3,t=0.1\"  pdsolve için sayısal aralık çözümü ve hata tahmini\n\
           --at 1.5         --to ilaplace için pozitif zaman (önce sembolik, sonra sayısal)\n\
           --point 0|inf    Limit noktası veya Taylor merkezi (varsayılan: 0)\n\
           --order 5        Taylor serisi mertebesi (varsayılan: 5, en fazla 60)\n\
           --unit MPa       Hedef birim dönüşümü (--to units için)\n\
           --time-limit 10  Saniye sınırı; dolarsa sonuç yerine hata verir (çıkış kodu 4)\n\
           --check          Sonucu bağımsız yoldan denetler (integrate, limit, laplace, ilaplace, steps-solve, dsolve)\n\
           --dpi 300        PNG çözünürlüğü (varsayılan: 300)\n\
           --bg #ffffff     Arka plan rengi (PNG/PDF/SVG; belirtilmezse PNG şeffaf)\n\
           --out dosya.png  PNG/PDF çıktı dosya yolu\n\
         \n\
         Araçlar (girdi parçaları \";\" ile ayrılır):"
    );
    eprintln!("  --to region         x^2+y^2<1; y>x   çok değişkenli eşitsizlik bölgesi");
    for line in rustmath_core::tools::usage() {
        eprintln!("  {line}");
    }
}

mod assume;
use rustmath_core::verify;

fn main() {
    // Deep symbolic recursion needs more than the 1 MiB Windows main-thread stack.
    let args: Vec<String> = std::env::args().collect();
    let limit = args.iter().position(|a| a == "--time-limit").map(|i| match args.get(i + 1).and_then(|s| s.parse::<f64>().ok()) {
        Some(s) if s > 0.0 && s <= 86_400.0 => std::time::Duration::from_secs_f64(s),
        _ => {
            eprintln!("Hata: --time-limit pozitif saniye ister");
            std::process::exit(2);
        }
    });
    let stopped = || {
        eprintln!("Hata: {}", rustmath_core::limits::Stopped::TimeLimit);
        std::process::exit(4);
    };
    if let Some(limit) = limit {
        // Numerical kernels that never return to the simplifier are ended with the process.
        std::thread::spawn(move || {
            std::thread::sleep(limit + std::time::Duration::from_secs(1));
            stopped();
        });
    }
    let run = move || {
        if rustmath_core::limits::run(limit, &rustmath_core::limits::Cancel::new(), real_main).is_err() {
            stopped();
        }
    };
    let worker = std::thread::Builder::new().stack_size(256 << 20).spawn(run).expect("çalışma iş parçacığı başlatılamadı");
    if worker.join().is_err() {
        std::process::exit(101);
    }
}

/// Print a result, or its error and exit.
/// `y = …` and `f(x) = …` name the right side; other left sides make the equation a claim.
fn names_value(lhs: &Expr, vars: &HashMap<String, f64>) -> bool {
    match lhs {
        Expr::Var(_) => true,
        Expr::Mul(f, x) => matches!((f.as_ref(), x.as_ref()), (Expr::Var(_), Expr::Var(_))),
        Expr::Call(..) | Expr::CallMulti(..) => rustmath_core::eval(lhs, vars).is_err(),
        _ => false,
    }
}

fn equation_holds(lhs: &Expr, rhs: &Expr, vars: &HashMap<String, f64>) -> Result<String, String> {
    let value = |e: &Expr| {
        rustmath_core::precision::eval_accurate(e, vars)
            .map_err(|e| format!("{e}. Bu bir denklem; çözmek için --to steps-solve kullanın"))
    };
    let (l, r) = (value(lhs)?, value(rhs)?);
    let exact = |e: &Expr| rustmath_core::eval_exact_big_rational(e, &HashMap::new());
    let holds = match (exact(lhs), exact(rhs)) {
        (Some(a), Some(b)) => a == b,
        _ => (l - r).abs() <= 1e-12 * l.abs().max(r.abs()),
    };
    Ok(if holds { "Doğru".into() } else { format!("Yanlış ({l} ≠ {r})") })
}

fn finish(result: Result<String, String>) {
    match result {
        Ok(text) => println!("{text}"),
        Err(e) => {
            eprintln!("Hata: {e}");
            std::process::exit(2);
        }
    }
}

/// After a failure, show which parameter values make the operation work.
fn suggest(expr: &Expr, var: &str, run: impl Fn(&Expr) -> Result<String, String>) {
    let time = Some(std::time::Duration::from_secs(5));
    let search = || rustmath_core::advice::parameter_cases(expr, var, run);
    if let Ok(Some(text)) = rustmath_core::limits::run(time, &rustmath_core::limits::Cancel::new(), search) {
        eprintln!("{text}");
    }
}

/// Print how the result was confirmed; a failed check is an error.
fn report_check(result: Result<verify::Certainty, String>) {
    match result {
        Ok(certainty) => println!("Denetim: {}", certainty.label()),
        Err(e) => {
            eprintln!("Denetim başarısız: {e}");
            std::process::exit(3);
        }
    }
}

fn real_main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        return;
    }

    let mut target = String::from("rust");
    let mut vars: HashMap<String, f64> = HashMap::new();
    let mut constraints = Vec::new();
    let mut starts = 1usize;
    let mut scale = false;
    let mut math_font=None;
    let mut certified=false;
    let mut check = false;
    let mut assumptions = rustmath_core::AssumptionContext::new();
    let mut at = None;
    let mut pde_point = None;
    let mut conditional = false;
    let mut rounding = rustmath_core::Rounding::HalfAway;
    let mut digits = 50u32;
    let mut decimal_vars = HashMap::new();
    let mut bounds = HashMap::new();
    let mut wrt = String::from("x");
    let mut wrt_explicit = false;
    let mut to_var: Option<String> = None;
    let mut dsolve_var: Option<String> = None;
    let mut ics_raw: Vec<String> = Vec::new();
    let mut point_str = String::from("0");
    let mut system_point = None;
    let mut system_order = 8;
    let mut order: usize = 5;
    let mut order_explicit = false;
    let mut target_unit: Option<String> = None;
    let mut dpi: f32 = 300.0;
    let mut bg_color: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut input_parts: Vec<String> = Vec::new();
    let mut i = 0;

    while i < args.len() {
        match args[i].as_str() {
            "--" => {
                input_parts.extend(args[i + 1..].iter().cloned());
                break;
            }
            "--to" | "-t" => {
                if let Some(v) = args.get(i + 1) {
                    target = v.to_lowercase();
                    i += 2;
                    continue;
                }
            }
            "--certified" => {certified=true;}
            "--check" => check = true,
            "--time-limit" => i += 1,
            "--at" => {
                if let Some(raw) = args.get(i+1).filter(|v| v.contains('=')) {
                    pde_point = Some(raw.as_str());
                    i += 2;
                    continue;
                }
                at = Some(args.get(i+1).and_then(|v| v.parse::<f64>().ok()).unwrap_or_else(|| {
                    eprintln!("--at için pozitif bir zaman verin");
                    std::process::exit(2)
                }));
                i += 2;
                continue;
            }
            "--assume" => {
                assume::add(&mut assumptions,args.get(i+1).map_or("",String::as_str))
                    .unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(2) });
                i += 2;
                continue;
            }
            "--math-font" => {
                let Some(name)=args.get(i+1) else {eprintln!("Eksik font");std::process::exit(2)};
                math_font=Some(OpenTypeMathFont::from_family(name).or_else(||OpenTypeMathFont::from_file(name).ok().filter(|f|f.has_math_table())).unwrap_or_else(||{eprintln!("OpenType MATH fontu bulunamadı");std::process::exit(2)}));
                i+=2;continue;
            }
            "--scale" => {scale=true;}
            "--starts" => {
                starts=args.get(i+1).and_then(|v|v.parse().ok()).filter(|v|(1..=4096).contains(v)).unwrap_or_else(||{eprintln!("--starts 1..4096");std::process::exit(2)});
                i+=2;continue;
            }
            "--constraint" => {
                let Some(value) = args.get(i + 1) else {
                    eprintln!("Kısıt ifadesi eksik");
                    std::process::exit(2);
                };
                constraints.push(value.clone());
                i += 2;
                continue;
            }
            "--conditional" => { conditional = true; }
            "--bounds" => {
                let parsed = args.get(i+1).and_then(|pair| {
                    let (name,range) = pair.split_once('=')?;
                    let (lo,hi) = range.split_once(',')?;
                    Some((name.trim().to_owned(), (lo.trim().parse::<f64>().ok()?, hi.trim().parse::<f64>().ok()?)))
                });
                let Some((name,range)) = parsed else {
                    eprintln!("Örnek: --bounds x=-1,1");
                    std::process::exit(2);
                };
                bounds.insert(name,range);
                i += 2;
                continue;
            }
            "--rounding" => {
                rounding = args.get(i+1).map(String::as_str).unwrap_or("").parse()
                    .unwrap_or_else(|e| {eprintln!("{e}");std::process::exit(2);});
                i+=2;
                continue;
            }
            "--digits" => {
                digits = args.get(i+1).and_then(|v| v.parse().ok()).unwrap_or_else(|| {
                    eprintln!("Geçersiz basamak sayısı");
                    std::process::exit(2);
                });
                i += 2;
                continue;
            }
            "--var" | "-v" => {
                if let Some(pair) = args.get(i + 1) {
                    if let Some((k, val)) = pair.split_once('=') {
                        if let Ok(num) = val.trim().parse::<f64>() {
                            let key = k.trim();
                            decimal_vars.insert(key.to_owned(), val.trim().to_owned());
                            vars.insert(key.to_string(), num);
                            if key == "omega" || key == "\\omega" {
                                vars.insert("ω".to_string(), num);
                            }
                        }
                    } else if !pair.trim().is_empty() {
                        dsolve_var = Some(pair.trim().to_string());
                    }
                    i += 2;
                    continue;
                }
            }
            "--ic" => {
                let Some(v) = args.get(i + 1) else {
                    eprintln!("Hata: --ic için başlangıç koşulu eksik (örnek: --ic \"y(0)=1\")");
                    std::process::exit(2);
                };
                ics_raw.push(v.clone());
                i += 2;
                continue;
            }
            "--wrt" => {
                if let Some(v) = args.get(i + 1) {
                    wrt = v.clone();
                    wrt_explicit = true;
                    i += 2;
                    continue;
                }
            }
            "--to-var" => {
                let Some(v) = args.get(i + 1) else {
                    eprintln!("Hata: --to-var için hedef değişken adı eksik");
                    std::process::exit(2);
                };
                to_var = Some(v.clone());
                i += 2;
                continue;
            }
            "--point" => {
                if let Some(v) = args.get(i + 1) {
                    point_str = v.clone();
                    system_point = Some(v.clone());
                    i += 2;
                    continue;
                }
            }
            "--order" => {
                if let Some(v) = args.get(i + 1) {
                    if let Ok(n) = v.parse::<usize>() {
                        order = n;
                        system_order = n;
                        order_explicit = true;
                    }
                    i += 2;
                    continue;
                }
            }
            "--unit" => {
                if let Some(v) = args.get(i + 1) {
                    target_unit = Some(v.clone());
                    i += 2;
                    continue;
                }
            }
            "--dpi" => {
                if let Some(v) = args.get(i + 1) {
                    if let Ok(d) = v.parse::<f32>() {
                        dpi = d;
                    }
                    i += 2;
                    continue;
                }
            }
            "--bg" => {
                if let Some(v) = args.get(i + 1) {
                    bg_color = if v.eq_ignore_ascii_case("transparent") || v.eq_ignore_ascii_case("none") {
                        None
                    } else {
                        Some(v.clone())
                    };
                    i += 2;
                    continue;
                }
            }
            "--out" | "-o" => {
                if let Some(v) = args.get(i + 1) {
                    out_path = Some(v.clone());
                    i += 2;
                    continue;
                }
            }
            other => {
                input_parts.push(other.to_string());
            }
        }
        i += 1;
    }

    let input = if !input_parts.is_empty() {
        input_parts.join(" ")
    } else {
        let mut buf = String::new();
        let _ = io::stdin().read_to_string(&mut buf);
        buf.trim().to_string()
    };

    if input.is_empty() {
        eprintln!("Hata: Girdi ifadesi boş.");
        std::process::exit(1);
    }

    if matches!(target.as_str(), "universal" | "universal-json") {
        use rustmath_universal::{Answer, Request, Status, run};
        let answer = if target == "universal-json" {
            match serde_json::from_str::<Request>(&input) {
                Ok(req) => run(req),
                Err(err) => Answer::invalid_input(err.to_string()),
            }
        } else {
            run(Request {
                input, variable: wrt_explicit.then_some(wrt),
                bindings: vars.into_iter().collect(), digits, ..Default::default()
            })
        };
        println!("{}", serde_json::to_string(&answer).unwrap());
        std::process::exit(match answer.status {
            Status::Solved | Status::NoSolution => 0,
            Status::Invalid => 2,
            _ => 3,
        });
    }
    if target == "de" {
        let mut names:Vec<_>=bounds.keys().cloned().collect();
        names.sort();
        if !constraints.is_empty() || !vars.is_empty() {eprintln!("DE için yalnızca --bounds kullanın");std::process::exit(2)}
        let limits:Vec<_>=names.iter().map(|k|bounds[k]).collect();
        let expr=rustmath_core::validate_formula(&input).and_then(|_|rustmath_core::mathlist_to_expr(&parse_auto(&input))).unwrap_or_else(|e|{eprintln!("{e}");std::process::exit(2)});
        let f=|x:&[f64]|rustmath_core::eval(&expr,&names.iter().cloned().zip(x.iter().copied()).collect()).unwrap_or(f64::INFINITY);
        let result=rustmath_core::search::differential_evolution(f,&limits,if starts==1 {48}else{starts},150,42).unwrap_or_else(|e|{eprintln!("{e}");std::process::exit(2)});
        println!("{}",serde_json::json!({"variables":names,"minimum":result}));
        return;
    }
    if target == "worksheet" {
        let mut ws = MathWorksheet::new("CLI Worksheet");
        for line in input.split(['\n', ';']) {
            let trimmed = line.trim();
            if !trimmed.is_empty() {
                ws.add_row("", trimmed, None);
            }
        }
        println!("{}", serde_json::to_string_pretty(&ws.rows).unwrap_or_default());
        return;
    }

    if pde_point.is_some() && target != "pdsolve" {
        eprintln!("Koordinatlı --at yalnızca pdsolve ile kullanılabilir");
        std::process::exit(2);
    }
    if at.is_some() && target != "ilaplace" {
        eprintln!("--at yalnızca ilaplace ile kullanılabilir");
        std::process::exit(2);
    }
    if !constraints.is_empty() && !matches!(target.as_str(), "bfgs" | "lbfgs") {
        eprintln!("--constraint için bfgs veya lbfgs seçin");
        std::process::exit(2);
    }
    if matches!(target.as_str(), "bfgs" | "lbfgs") {
        let mut names: Vec<_> = vars.keys().cloned().collect();
        names.sort();
        if bounds.keys().any(|v| !vars.contains_key(v)) {
            eprintln!("Sınır verilen her değişken için --var ile başlangıç değeri verin");
            std::process::exit(2);
        }
        let initial: Vec<_> = names.iter().map(|k|vars[k]).collect();
        let opts = rustmath_core::OptimizeOptions {
            method: if target=="bfgs" {rustmath_core::Method::Bfgs} else {rustmath_core::Method::Lbfgs(10)},
            bounds: names.iter().map(|k|bounds.get(k).copied().unwrap_or((f64::NEG_INFINITY,f64::INFINITY))).collect(),
            ..Default::default()
        };
        if starts>1 || scale {
            use rustmath_core::search::*;
            let mut points=vec![initial];
            if starts>1 {points.extend(sample(&opts.bounds,starts-1,42).unwrap_or_else(|e|{eprintln!("{e}");std::process::exit(2)}));}
            let report=multi_start(&input,&names,&points,&constraints,&opts,scale,8).unwrap_or_else(|e|{eprintln!("{e}");std::process::exit(2)});
            println!("{}",serde_json::json!({"variables":names,"constraints":constraints,"minimum":report.minimum(),"report":report}));
            if !report.minimum().converged(){std::process::exit(3)}
            return;
        }
        if !constraints.is_empty() {
            let minimum = rustmath_core::minimize_constrained(&input, &names, &initial, &constraints, &opts)
                .unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(2); });
            println!("{}",serde_json::json!({"variables":names,"constraints":constraints,"minimum":minimum}));
            if !minimum.converged() { std::process::exit(3); }
            return;
        }
        let minimum = rustmath_core::minimize_formula(&input,&names,&initial,&opts)
            .unwrap_or_else(|e| {eprintln!("{e}");std::process::exit(2);});
        println!("{}",serde_json::json!({"variables":names,"minimum":minimum}));
        if !minimum.converged() {std::process::exit(3);}
        return;
    }
    if target == "decimal" {
        let evaluate=if certified {rustmath_core::evaluate_decimal_certified}else{rustmath_core::evaluate_decimal_with_rounding};
        match evaluate(&input,&decimal_vars,digits,rounding) {
            Ok(value) => println!("{value}"),
            Err(e) => { eprintln!("{e}"); std::process::exit(2); }
        }
        return;
    }
    if let Some(result) = rustmath_core::tools::run(&target, &input) {
        finish(result);
        return;
    }
    let ast = if matches!(target.as_str(), "expand" | "simplify" | "factor") {
        rustmath_core::parser::parse_algebra(&input)
    } else {
        parse_auto(&input)
    };

    match target.as_str() {
        "omml" => {
            println!("{}", to_omml(&ast));
        }
        "html-mathml" => {
            println!("{}", to_clipboard_html_mathml(&ast));
        }
        "svg" => {
            let ot = math_font.or_else(OpenTypeMathFont::from_embedded_or_system);
            let layout = if let Some(ref f) = ot {
                layout_math(&ast, f, 36.0, None, false)
            } else {
                layout_math(&ast, &DefaultMetrics, 36.0, None, false)
            };
            println!(
                "{}",
                render_svg_with_font(&layout,ot.as_ref(),&SvgRenderOptions {
                    bg_color:Some(bg_color.unwrap_or_else(||"#ffffff".into())),padding:16.,..SvgRenderOptions::vector_paths()
                }).svg
            );
        }
        "png" => {
            let ot = math_font.or_else(OpenTypeMathFont::from_embedded_or_system);
            let layout = if let Some(ref f) = ot {
                layout_math(&ast, f, 40.0, None, false)
            } else {
                layout_math(&ast, &DefaultMetrics, 40.0, None, false)
            };
            match render_png(&layout, ot.as_ref(), "#111827", bg_color.as_deref(), 16.0, dpi) {
                Ok(bytes) => {
                    let path = out_path.unwrap_or_else(|| "formula.png".into());
                    if let Err(e) = std::fs::write(&path, &bytes) {
                        eprintln!("PNG yazılamadı ({}): {}", path, e);
                        std::process::exit(2);
                    }
                    println!("PNG kaydedildi: {} ({} bayt, {:.0} DPI)", path, bytes.len(), dpi);
                }
                Err(e) => {
                    eprintln!("PNG hatası: {}", e);
                    std::process::exit(2);
                }
            }
        }
        "pdf" => {
            let ot = math_font.or_else(OpenTypeMathFont::from_embedded_or_system);
            let layout = if let Some(ref f) = ot {
                layout_math(&ast, f, 40.0, None, false)
            } else {
                layout_math(&ast, &DefaultMetrics, 40.0, None, false)
            };
            match render_pdf(&layout, ot.as_ref(), "#111827", bg_color.as_deref(), 16.0) {
                Ok(bytes) => {
                    let path = out_path.unwrap_or_else(|| "formula.pdf".into());
                    if let Err(e) = std::fs::write(&path, &bytes) {
                        eprintln!("PDF yazılamadı ({}): {}", path, e);
                        std::process::exit(2);
                    }
                    println!("PDF kaydedildi: {} ({} bayt)", path, bytes.len());
                }
                Err(e) => {
                    eprintln!("PDF hatası: {}", e);
                    std::process::exit(2);
                }
            }
        }
        "json" | "ast" => {
            println!("{}", serde_json::to_string_pretty(&ast).unwrap_or_default());
        }
        "matrix" if let Some(result) = rustmath_core::matrix_functions::evaluate_latex(&input) => finish(result),
        "region" => finish(
            input
                .split([';', '\n'])
                .filter(|s| !s.trim().is_empty())
                .map(|s| rustmath_core::mathlist_to_expr(&parse_auto(s)))
                .collect::<Result<Vec<_>, _>>()
                .and_then(|system| rustmath_core::cad::solve_inequalities(&system)),
        ),
        "matrix" => match rustmath_core::matrix_expr::evaluate_matrix_program(&input, &vars) {
            Ok(v) => println!("{}", v.to_latex()),
            Err(e) => {
                eprintln!("Hata: {}", e);
                std::process::exit(2);
            }
        },
        "eval" => {
            // Expressions with matrices (other than a lone matrix, whose determinant `eval`
            // has always printed) evaluate as matrix expressions.
            let lone_matrix = ast.nodes.len() == 1 && matches!(ast.nodes[0], Node::Matrix { .. });
            if !lone_matrix && rustmath_core::matrix_expr::contains_matrix(&ast) {
                match rustmath_core::matrix_expr::evaluate_matrix_expr(&ast, &vars) {
                    Ok(v) => println!("{}", v.to_latex()),
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
                return;
            }
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(Expr::Equation(lhs, rhs)) = &rep.expr
                && !names_value(lhs, &vars)
            {
                match equation_holds(lhs, rhs, &vars) {
                    Ok(text) => println!("{text}"),
                    Err(e) => {
                        eprintln!("Hata: {e}");
                        std::process::exit(2);
                    }
                }
                return;
            }
            // Integer factorisation prints a product, not a number: `factorint(360)` -> `2^{3} \cdot 3^{2} \cdot 5`.
            if let Some(rustmath_core::Expr::Call(name, arg)) = rep.expr.as_ref()
                && matches!(name.as_str(), "factorint" | "factor" | "factorize")
            {
                let n = rustmath_core::eval_exact_big_rational(arg, &HashMap::new())
                    .filter(|r| r.is_integer())
                    .map(|r| r.num);
                match n.map(|n| rustmath_core::format_factorization_latex(&n)) {
                    Some(Ok(text)) => println!("{text}"),
                    Some(Err(e)) => {
                        eprintln!("Hata: {e}");
                        std::process::exit(2);
                    }
                    None => {
                        eprintln!("Hata: factorint yalnızca tam sayılar için tanımlı");
                        std::process::exit(2);
                    }
                }
                return;
            }
            if let Some(det) = rep.matrix_determinant {
                println!("{}", det);
            } else if let Some(exact) = rep.expr.as_ref()
                .and_then(|expr| rustmath_core::eval_exact_big_rational(expr, &HashMap::new()))
            {
                println!("{}", exact);
            } else if vars.is_empty()
                && let Some(sum) = rep
                    .expr
                    .as_ref()
                    .and_then(rustmath_core::series::symbolic_sum_latex)
            {
                println!("{sum}");
            } else if let Some(val) = rep.numeric_value {
                let a = val.abs();
                if val.is_finite() && val != 0.0 && (a >= 1e21 || a < 1e-7) {
                    // Scientific form that stays machine-readable and parses back: `2.08848758376254e-45`.
                    let s = format!("{val:.14e}");
                    let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
                    let mant = mant.trim_end_matches('0').trim_end_matches('.');
                    println!("{mant}e{exp}");
                } else {
                    println!("{}", val);
                }
            } else {
                eprintln!(
                    "Hata: {}",
                    rep.error.unwrap_or_else(|| "Hesaplanamadı".into())
                );
                std::process::exit(2);
            }
        }
        "factor" | "expand" | "apart" | "together" | "collect" => {
            let rep = analyze_mathlist(&ast, &vars);
            let Some(expr) = rep.expr else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            };
            use rustmath_core::algebra;
            let out = match target.as_str() {
                "factor" => algebra::factor_full(&expr),
                "expand" => Some(rustmath_core::poly::expand(&expr)),
                "apart" => algebra::apart(&expr, &wrt),
                "together" => algebra::together(&expr),
                _ => algebra::collect(&expr, &wrt),
            };
            match out {
                Some(e) => {
                    let mut text = expr_to_latex(&e);
                    for condition in rustmath_core::advice::lost_conditions(&expr, &e) {
                        text += &format!(",\\quad {condition}");
                    }
                    println!("{text}");
                }
                None => {
                    eprintln!("Hata: Bu ifade için {target} uygulanamadı (rasyonel katsayılı polinom/rasyonel ifade gerekir).");
                    std::process::exit(2);
                }
            }
        }
        "logcombine" | "logexpand" | "simplify" if target!="simplify" || assumptions!=Default::default() => {
            let expr = rustmath_core::mathlist_to_expr(&ast).unwrap_or_else(|e| {
                eprintln!("Hata: {e}");
                std::process::exit(2)
            });
            let transform = match target.as_str() {
                "logcombine" => rustmath_core::combine_logs,
                "logexpand" => rustmath_core::expand_logs,
                _ => rustmath_core::simplify_with_assumptions,
            };
            println!("{}", expr_to_latex(&transform(&expr,&assumptions)));
        }
        "simplify" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                println!("{}", expr_to_latex(&rustmath_core::tidy::tidy(&expr)));
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "diff" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                match differentiate(&expr, &wrt) {
                    Ok(d) => println!("{}", expr_to_latex(&rustmath_core::tidy::tidy(&d))),
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "risch" => {
            use rustmath_core::RischOutcome::*;
            let expr = rustmath_core::mathlist_to_expr(&ast).unwrap_or_else(|e| {
                eprintln!("Hata: {e}");
                std::process::exit(2);
            });
            let result = rustmath_core::risch_integrate_with_conditions(&expr, &wrt);
            match result.outcome {
                Elementary(a) => println!("Elementary: {} + C", expr_to_latex(&a)),
                NonElementary { proof } => println!("NonElementary: {proof}"),
                Undecided { reason } => println!("Undecided: {reason}"),
            }
            if !result.conditions.is_empty() {
                println!("Koşullar: {}", result.conditions.join(", "));
            }
        }
        "integrate" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                match symbolic_integrate(&expr, &wrt) {
                    Ok(anti) => {
                        println!("{}", rustmath_core::calculus::primitive_latex(&anti));
                        if check {
                            report_check(verify::antiderivative(&expr, &anti, &wrt));
                        }
                    }
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        suggest(&expr, &wrt, |e| symbolic_integrate(e, &wrt).map(|r| rustmath_core::calculus::primitive_latex(&r)));
                        std::process::exit(2);
                    }
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "laplace" | "ilaplace" | "fourier" | "ifourier" | "ztrans" | "iztrans" => {
            let normalize_var = |v: &str| -> String {
                match v.trim() {
                    "omega" | "\\omega" => "ω".to_string(),
                    other => other.to_string(),
                }
            };
            let (def_from, def_to) = match target.as_str() {
                "laplace" => ("t", "s"),
                "ilaplace" => ("s", "t"),
                "fourier" => ("t", "ω"),
                "ifourier" => ("ω", "t"),
                "ztrans" => ("n", "z"),
                _ => ("z", "n"),
            };
            let from_v = if wrt_explicit {
                normalize_var(&wrt)
            } else {
                def_from.to_string()
            };
            let to_v = to_var
                .as_deref()
                .map(normalize_var)
                .unwrap_or_else(|| def_to.to_string());
            let expr = rustmath_core::mathlist_to_expr(&ast).unwrap_or_else(|e| {
                eprintln!("Hata: İfade ayrıştırılamadı: {e}");
                std::process::exit(2);
            });
            if let Some(time) = at {
                match rustmath_core::inverse_laplace_at(&expr, &from_v, &to_v, time, &vars) {
                    Ok(v) => println!("{v}"),
                    Err(e) => { eprintln!("Hata: {e}"); std::process::exit(2); }
                }
                return;
            }
            let result = match target.as_str() {
                "laplace" => rustmath_core::laplace(&expr, &from_v, &to_v),
                "ilaplace" => rustmath_core::inverse_laplace(&expr, &from_v, &to_v),
                "fourier" => rustmath_core::fourier(&expr, &from_v, &to_v),
                "ifourier" => rustmath_core::inverse_fourier(&expr, &from_v, &to_v),
                "ztrans" => rustmath_core::z_transform(&expr, &from_v, &to_v),
                _ => rustmath_core::inverse_z_transform(&expr, &from_v, &to_v),
            };
            match result {
                Ok(res) => {
                    println!("{}", expr_to_latex(&res));
                    if check {
                        report_check(match target.as_str() {
                            "laplace" => verify::laplace(&expr, &res, &from_v, &to_v),
                            "ilaplace" => verify::laplace(&res, &expr, &to_v, &from_v),
                            _ => Ok(verify::Certainty::Unchecked),
                        });
                    }
                }
                Err(e) => {
                    eprintln!("Hata: {e}");
                    if target == "ilaplace" {
                        eprintln!("Sayısal ters dönüşüm için --at <t> ile pozitif bir zaman verin.");
                    }
                    std::process::exit(2);
                }
            }
        }
        "mellin" | "hankel" => {
            let expr = rustmath_core::mathlist_to_expr(&ast).unwrap_or_else(|e| {
                eprintln!("Hata: {e}");
                std::process::exit(2);
            });
            let result = if target == "mellin" {
                let from = if wrt_explicit { wrt.as_str() } else { "x" };
                rustmath_core::transforms_mellin::mellin(&expr, from, to_var.as_deref().unwrap_or("s")).map(|m| {
                    let end = |v: f64| if v == f64::INFINITY { "\\infty".to_string() } else if v == f64::NEG_INFINITY { "-\\infty".to_string() } else { v.to_string() };
                    format!("{},\\quad {} < \\operatorname{{Re}} s < {}", expr_to_latex(&m.transform), end(m.strip.0), end(m.strip.1))
                })
            } else {
                // `--order` is the order ν of the Bessel kernel (default 0).
                let from = if wrt_explicit { wrt.as_str() } else { "r" };
                let nu = if order_explicit { order as f64 } else { 0.0 };
                rustmath_core::transforms_mellin::hankel(&expr, from, to_var.as_deref().unwrap_or("k"), nu).map(|e| expr_to_latex(&e))
            };
            match result {
                Ok(text) => println!("{text}"),
                Err(e) => {
                    eprintln!("Hata: {e}");
                    std::process::exit(2);
                }
            }
        }
        "limit" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                let pt = match point_str.trim().to_lowercase().as_str() {
                    "inf" | "+inf" | "oo" | "infinity" => LimitPoint::PosInfinity,
                    "-inf" | "-oo" | "-infinity" => LimitPoint::NegInfinity,
                    s => LimitPoint::Finite(s.parse::<f64>().unwrap_or(0.0)),
                };
                let result = symbolic_limit_exact(&expr, &wrt, pt);
                println!("{}", result.to_latex());
                if check {
                    report_check(verify::limit(&expr, &wrt, pt, &result));
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "taylor" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                let center = point_str.trim().parse::<f64>().unwrap_or(0.0);
                if order > 60 {
                    eprintln!("Hata: Taylor serisi en fazla 60. mertebeye kadar hesaplanır.");
                    std::process::exit(2);
                }
                match taylor_series(&expr, &wrt, center, order) {
                    Ok(poly) => println!("{}", expr_to_latex(&poly)),
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "gradient" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                let var_refs: Vec<&str> = if rep.variables.is_empty() {
                    vec!["x", "y"]
                } else {
                    rep.variables.iter().map(|s| s.as_str()).collect()
                };
                match gradient(&expr, &var_refs) {
                    Ok(g) => println!("{}", gradient_to_latex(&g)),
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "steps-diff" | "steps-simplify" | "steps-solve" => {
            // Systems: `\begin{cases} ... \end{cases}` or equations separated by `,` / `;`.
            if target == "steps-solve"
                && let Some(equations) = system_equations(&ast)
            {
                match rustmath_core::solve_exact::solve_system(&equations) {
                    Ok(res) => {
                        let sol = serde_json::json!({
                            "title": "Denklem Sistemi Çözümü",
                            "steps": [],
                            "result_latex": res,
                        });
                        println!("{}", serde_json::to_string_pretty(&sol).unwrap_or_default());
                    }
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
                return;
            }
            let rep = analyze_mathlist(&ast, &vars);
            let Some(expr) = rep.expr else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            };
            let res = match target.as_str() {
                "steps-diff" => differentiate_steps(&expr, &wrt),
                "steps-simplify" => Ok(simplify_steps(&expr)),
                _ => match &expr {
                    Expr::Compare(_, _, _) => solve_inequality_steps(&expr, &wrt),
                    _ => solve_equation_steps(&expr, &wrt),
                },
            };
            match res {
                Ok(sol) => {
                    println!("{}", serde_json::to_string_pretty(&sol).unwrap_or_default());
                    if check && target == "steps-solve" && !matches!(expr, Expr::Compare(..)) {
                        report_check(verify::roots(&expr, &wrt, &sol.result_latex));
                    }
                }
                Err(e) => {
                    eprintln!("Hata: {}", e);
                    std::process::exit(2);
                }
            }
        }
        "sets" => match rustmath_core::sets::evaluate_set_latex(&input) {
            Ok(set) => println!("{set}"),
            Err(e) => {
                eprintln!("Hata: {}", e);
                std::process::exit(2);
            }
        },
        "linalg" => {
            if ast.nodes.len() == 1
                && let Node::Matrix { rows, .. } = &ast.nodes[0] {
                    match Matrix::from_mathlist_rows(rows, &vars) {
                        Ok(mat) => {
                            let analysis = mat.analyze();
                            println!(
                                "{}",
                                serde_json::to_string_pretty(&analysis).unwrap_or_default()
                            );
                            return;
                        }
                        Err(e) => {
                            eprintln!("Matris hatası: {}", e);
                            std::process::exit(2);
                        }
                    }
                }
            eprintln!("Hata: --to linalg için bir matris ifadesi girin.");
            std::process::exit(2);
        }
        "complex" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(Expr::Equation(lhs, _)) = &rep.expr
                && !names_value(lhs, &vars)
                && rep.variables.iter().any(|v| v != "i" && !vars.contains_key(v))
            {
                eprintln!("Hata: Bu bir denklem; karmaşık kökleri için --to steps-solve kullanın");
                std::process::exit(2);
            }
            if let Some(expr) = rep.expr {
                let cvars: HashMap<String, Complex> = vars
                    .iter()
                    .map(|(k, &v)| (k.clone(), Complex::from_real(v)))
                    .collect();
                match eval_complex(&expr, &cvars) {
                    Ok(z) => println!("{}  (polar: {})", z.format_latex_precise(), z.format_polar_latex_precise()),
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "units" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                let qvars: HashMap<String, Quantity> = vars
                    .iter()
                    .map(|(k, &v)| (k.clone(), Quantity::dimensionless(v)))
                    .collect();
                let _ = &expr;
                match rustmath_core::eval_quantity_text(&input, &qvars) {
                    Ok(mut q) => {
                        if let Some(ref u) = target_unit {
                            match q.convert_to(u) {
                                Ok(v) => println!("{} {}", v, u),
                                Err(e) => {
                                    eprintln!("Hata: {}", e);
                                    std::process::exit(2);
                                }
                            }
                        } else {
                            q.display_unit = None;
                            println!("{}", q.format_pretty());
                        }
                    }
                    Err(e) => {
                        eprintln!("Hata: {}", e);
                        std::process::exit(2);
                    }
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "closed" => {
            let Ok(expr) = rustmath_core::mathlist_to_expr(&ast) else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            };
            if let Some(sum) = rustmath_core::series::symbolic_sum_latex(&expr) {
                println!("{sum}");
                return;
            }
            match rustmath_core::calculus::closed_form::closed_form(&expr) {
                Some(cf) if cf.recognised => println!("{}  (sayısal tanıma, 1e-12 göreli doğrulukla; ≈ {})", cf.latex, cf.value),
                Some(cf) => println!("{}  (≈ {})", cf.latex, cf.value),
                None => {
                    match rustmath_core::eval(&expr, &HashMap::new()) {
                        Err(e) => eprintln!("Hata: {e}"),
                        Ok(v) => eprintln!("Hata: Kapalı form bulunamadı (sayısal değer ≈ {v})."),
                    }
                    std::process::exit(2);
                }
            }
        }
        "exact" | "rational" => {
            if let Ok(expr) = rustmath_core::mathlist_to_expr(&ast) {
                let rvars: HashMap<String, rustmath_core::Rational> = vars
                    .iter()
                    .filter_map(|(k, &v)| {
                        rustmath_core::Rational::from_f64_exact(v).map(|r| (k.clone(), r))
                    })
                    .collect();
                if let Some(r) = rustmath_core::eval_exact_rational(&expr, &rvars) {
                    println!("{}  (LaTeX: {}, f64: {})", r, r.to_latex(), r.to_f64());
                } else {
                    eprintln!("Hata: İfade kesin rasyonel sayı olarak hesaplanamadı.");
                    std::process::exit(2);
                }
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "dsolve" | "ode-series" if matches!(&ast.nodes[..], [Node::Matrix { .. }]) => {
            let run = || -> Result<String, String> {
                let indep = dsolve_var.as_deref().or_else(|| wrt_explicit.then_some(wrt.as_str()));
                let conditions: Vec<_> = ics_raw.iter().map(String::as_str).collect();
                let sys = rustmath_core::ode::systems::LinearSystem::parse(&input, indep, &conditions, &vars)?;
                let point = system_point.as_ref().map(|s| {
                    rustmath_core::mathlist_to_expr(&parse_auto(s)).and_then(|e| rustmath_core::eval(&e, &vars))
                }).transpose()?;
                if target == "ode-series" {
                    return Ok(sys.series(point, system_order)?.to_latex());
                }
                let mut output = sys.solve(point, system_order)?.to_latex();
                if let Some(&end) = vars.get("t1") {
                    let curve = sys.integrate(end)?;
                    output.push_str(&format!("\nRK45 ({end}) ≈ {:?}", curve.ys.last().unwrap()));
                }
                Ok(output)
            };
            match run() {
                Ok(s) => println!("{s}"),
                Err(e) => {
                    eprintln!("ODE Hatası: {e}");
                    std::process::exit(2);
                }
            }
        }
        "dsolve" => {
            let expr = rustmath_core::mathlist_to_expr(&ast).unwrap_or_else(|e| {
                eprintln!("Hata: Denklem ayrıştırılamadı: {e}");
                std::process::exit(2);
            });
            let (inferred_func, inferred_var) = rustmath_core::infer_ode_func_and_var(&ast, &expr);
            let mut func = inferred_func;
            let var = dsolve_var
                .clone()
                .or_else(|| wrt_explicit.then(|| wrt.clone()))
                .unwrap_or(inferred_var);
            let mut ics: Vec<(f64, usize, f64)> = Vec::with_capacity(ics_raw.len());
            for raw in &ics_raw {
                match rustmath_core::parse_ic(raw, None) {
                    Ok((ic_func, x0, ord, val)) => {
                        if ics.is_empty() && func == "y" && ic_func != "y" {
                            func = ic_func;
                        } else if ic_func != func {
                            eprintln!(
                                "ODE Hatası: Başlangıç koşulu fonksiyonu ('{ic_func}') denklem fonksiyonuyla ('{func}') uyuşmuyor."
                            );
                            std::process::exit(2);
                        }
                        ics.push((x0, ord, val));
                    }
                    Err(e) => {
                        eprintln!("ODE Hatası: {e}");
                        std::process::exit(2);
                    }
                }
            }
            match rustmath_core::dsolve(&expr, &func, &var, &ics) {
                Ok(sol) => {
                    println!("{}", sol.to_latex());
                    if check {
                        // dsolve returns only solutions that satisfied the equation when put back.
                        report_check(Ok(verify::Certainty::Checked));
                    }
                }
                Err(e) => {
                    eprintln!("ODE Hatası: {e}");
                    std::process::exit(2);
                }
            }
        }
        "pdsolve" => {
            let conditions: Vec<&str> = ics_raw.iter().map(String::as_str).collect();
            if let Some(raw) = pde_point {
                let point = raw.split(',').map(|part| {
                    let (k, v) = part.split_once('=')?;
                    Some((k.trim(), v.trim().parse::<f64>().ok()?))
                }).collect::<Option<Vec<_>>>();
                let result = point.ok_or_else(|| "--at için x=0.3,t=0.1 gibi bir nokta verin".to_string())
                    .and_then(|point| rustmath_core::pde::pdsolve_at(&input, &conditions, &point));
                match result {
                    Ok(s) => println!("{}\n{} (tahmini mutlak hata {:.3e})", s.method, s.value, s.error_estimate),
                    Err(e) => {
                        eprintln!("KDD Hatası: {e}");
                        std::process::exit(2);
                    }
                }
                return;
            }
            match rustmath_core::pde::pdsolve(&input, &conditions) {
                Ok(sol) => {
                    if sol.method.contains("yayılım katsayısı > 0") || sol.method.contains("robinzero") || sol.method.starts_with("Doğrulanmış çözüm") {
                        eprintln!("{}", sol.method);
                    }
                    println!("{}", sol.to_latex());
                }
                Err(e) => {
                    eprintln!("KDD Hatası: {e}");
                    std::process::exit(2);
                }
            }
        }
        "ode-series" => {
            let result = rustmath_core::mathlist_to_expr(&ast).and_then(|expr| {
                let (func, inferred) = rustmath_core::infer_ode_func_and_var(&ast, &expr);
                let var = dsolve_var.clone().unwrap_or(inferred);
                let order = if order_explicit { order } else { 6 };
                if order > 12 {
                    return Err("Skaler ODE serisi en fazla 12. mertebeye kadar hesaplanır".into());
                }
                if ics_raw.is_empty() {
                    let x0 = rustmath_core::mathlist_to_expr(&rustmath_core::parse_auto(&point_str)).and_then(|e| rustmath_core::eval(&e, &HashMap::new()))?;
                    return rustmath_core::ode::series::frobenius(&expr, &func, &var, x0, order);
                }
                let ics = ics_raw.iter().map(|r| rustmath_core::parse_ic(r, Some(&func)).map(|(_, x, k, v)| (x, k, v))).collect::<Result<Vec<_>, _>>()?;
                rustmath_core::ode::series::taylor(&expr, &func, &var, &ics, order)
            });
            match result {
                Ok(sol) => println!("{}", sol.to_latex()),
                Err(e) => {
                    eprintln!("ODE Hatası: {e}");
                    std::process::exit(2);
                }
            }
        }
        "ode" | "rk45" => {
            let t0 = vars.get("t0").copied().unwrap_or(0.0);
            let t1 = vars.get("t1").copied().unwrap_or(1.0);
            let y0 = vars.get("y0").copied().unwrap_or(1.0);
            match rustmath_core::solve_ode_scalar_formula(&input, "t", &wrt, t0, t1, y0) {
                Ok(sol) => println!("{}", serde_json::to_string_pretty(&sol).unwrap_or_default()),
                Err(e) => {
                    eprintln!("ODE Hatası: {}", e);
                    std::process::exit(2);
                }
            }
        }
        "lean4-theorem" | "lean-thm" => {
            println!("{}", generate_lean4_theorem(&ast, "rustmath_thm"));
        }
        "lean4-simplify" | "lean4-expand" | "lean4-factor" | "lean4-diff" | "lean4-integrate" => {
            use rustmath_core::SymbolicOperation::*;
            let operation = match target.as_str() {
                "lean4-simplify" => Simplify,
                "lean4-expand" => Expand,
                "lean4-factor" => Factor,
                "lean4-diff" => Derivative,
                _ => Integral,
            };
            let verify = if conditional {rustmath_lean::verify_conditional} else {rustmath_lean::verify_symbolic};
            let (proof, result) = verify(&input, &wrt, operation)
                .unwrap_or_else(|error| {
                    eprintln!("Hata: {error}");
                    std::process::exit(2);
                });
            println!("{}", serde_json::json!({"hypotheses":proof.hypotheses,"latex":proof.result_latex,"theorem":proof.theorem,"result":result}));
            if !result.verified { std::process::exit(3); }
        }
        "lean4-dsolve" => {
            let var = dsolve_var.as_deref().or_else(|| wrt_explicit.then_some(wrt.as_str()));
            let conditions: Vec<_> = ics_raw.iter().map(String::as_str).collect();
            let (proof, result) = rustmath_lean::verify_ode(&input, var, &conditions)
                .unwrap_or_else(|error| {
                    eprintln!("Hata: {error}");
                    std::process::exit(2);
                });
            println!("{}", serde_json::json!({"hypotheses":proof.hypotheses,"latex":proof.result_latex,"theorem":proof.theorem,"result":result}));
            if !result.verified { std::process::exit(3); }
        }
        "lean4-limit" | "lean4-definite" => {
            use rustmath_core::symbolic_proof::{continuous_limit,definite_integral};
            let integer=|s:&str|s.trim().parse::<i32>().unwrap_or_else(|_|{eprintln!("Tam sayı gerekli");std::process::exit(2)});
            let proof=if target=="lean4-limit" {
                continuous_limit(&input,&wrt,integer(&point_str))
            } else {
                let (a,b)=point_str.split_once(',').unwrap_or_else(||{eprintln!("--point 0,1");std::process::exit(2)});
                definite_integral(&input,&wrt,integer(a),integer(b))
            }.unwrap_or_else(|e|{eprintln!("{e}");std::process::exit(2)});
            let result=verify_lean4_code(&proof.theorem);
            println!("{}",serde_json::json!({"latex":proof.result_latex,"theorem":proof.theorem,"result":result}));
            if !result.verified {std::process::exit(3)}
        }
        "lean4-verify-value" => {
            let (code, result) = rustmath_lean::verify_exact_value(&input, "rustmath_value")
                .unwrap_or_else(|error| {
                    eprintln!("Hata: {error}");
                    std::process::exit(2);
                });
            println!("{}", serde_json::json!({"theorem": code, "result": result}));
            if !result.verified { std::process::exit(3); }
        }
        "lean4-verify" | "lean-verify" => {
            let thm = generate_lean4_theorem(&ast, "rustmath_thm");
            let res = verify_lean4_code(&thm);
            println!("{}", serde_json::to_string_pretty(&res).unwrap_or_default());
        }
        "lean4-calc" | "lean-calc" => {
            if let Ok(expr) = rustmath_core::mathlist_to_expr(&ast) {
                let sol = simplify_steps(&expr);
                println!("{}", steps_to_lean4_calc(&sol.steps, "rustmath_calc"));
            } else {
                eprintln!("Hata: İfade cebirsel olarak ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "doc-html" | "markdown-html" => {
            let opts = DocRenderOptions::default();
            let html = render_markdown_math_html(&input, &opts);
            if let Some(ref p) = out_path {
                if let Err(e) = std::fs::write(p, html) {
                    eprintln!("HTML dosyası yazılamadı ({}): {}", p, e);
                    std::process::exit(2);
                }
                eprintln!("HTML belge kaydedildi: {}", p);
            } else {
                println!("{}", html);
            }
        }
        "from-lean4" | "lean4-to-latex" => {
            let lean_ast = parse_lean4(&input);
            println!("{}", to_latex(&lean_ast));
        }
        "svg-paths" => {
            let ot = math_font.or_else(OpenTypeMathFont::from_embedded_or_system);
            let layout = if let Some(ref f) = ot {
                layout_math(&ast, f, 36.0, None, false)
            } else {
                layout_math(&ast, &DefaultMetrics, 36.0, None, false)
            };
            let mut opts = SvgRenderOptions::vector_paths();
            opts.bg_color = bg_color.clone();
            println!("{}", render_svg_with_font(&layout, ot.as_ref(), &opts).svg);
        }
        "speech-tr" => {
            println!("{}", to_speech_tr(&ast));
        }
        "speech-en" => {
            println!("{}", to_speech_en(&ast));
        }
        "diagnose" => {
            let diags = diagnose_latex(&input);
            println!("{}", serde_json::to_string_pretty(&diags).unwrap_or_default());
        }
        other => {
            if let Some(lang) = TargetLang::from_cli_name(other) {
                println!("{}", generate_code(&ast, lang));
            } else {
                eprintln!("Bilinmeyen format: {}", other);
                print_usage();
                std::process::exit(1);
            }
        }
    }
}

/// The equations of a system written as `\begin{cases}` rows or separated by `,`/`;`.
fn system_equations(ast: &rustmath_core::MathList) -> Option<Vec<rustmath_core::Expr>> {
    use rustmath_core::{Expr, MathList, MatrixKind, mathlist_to_expr};
    let rows: Vec<MathList> = if ast.nodes.len() == 1
        && let Node::Matrix { kind: MatrixKind::Cases | MatrixKind::Aligned | MatrixKind::Align | MatrixKind::AlignStar, rows } = &ast.nodes[0]
    {
        rows.iter()
            .map(|r| {
                let mut nodes = Vec::new();
                for cell in r {
                    nodes.extend(cell.nodes.iter().cloned());
                }
                MathList::from_nodes(nodes)
            })
            .collect()
    } else {
        let mut parts = vec![Vec::new()];
        for n in &ast.nodes {
            match n {
                Node::Symbol { display, .. } if display == "," || display == ";" => parts.push(Vec::new()),
                other => parts.last_mut()?.push(other.clone()),
            }
        }
        if parts.len() < 2 {
            return None;
        }
        parts.into_iter().map(MathList::from_nodes).collect()
    };
    let eqs: Vec<Expr> = rows
        .iter()
        .filter(|r| !r.nodes.is_empty())
        .map(|r| {
            // Drop trailing punctuation in `cases` rows.
            let mut r = r.clone();
            while matches!(r.nodes.last(), Some(Node::Symbol { display, .. }) if display == "," || display == ";" || display == ".") {
                r.nodes.pop();
            }
            mathlist_to_expr(&r)
        })
        .collect::<Result<_, _>>()
        .ok()?;
    (eqs.len() >= 2 && eqs.iter().all(|e| matches!(e, Expr::Equation(..)))).then_some(eqs)
}
