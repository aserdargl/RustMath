use std::collections::HashMap;
use std::io::{self, Read};

use rustmath_core::{
    analyze_mathlist, diagnose_latex, differentiate, differentiate_steps, eval_complex,
    eval_quantity, expr_to_latex, generate_code, generate_lean4_theorem, gradient,
    gradient_to_latex, parse_auto, parse_lean4, simplify, simplify_steps, solve_equation_steps,
    solve_inequality_steps, steps_to_lean4_calc, symbolic_integrate, symbolic_limit, taylor_series,
    to_clipboard_html_mathml, to_latex, to_omml, to_speech_en, to_speech_tr, Complex, Expr,
    LimitPoint, MathWorksheet, Matrix, Node, Quantity, TargetLang,
};
use rustmath_lean::{verify_lean4_code};
use rustmath_layout::{
    layout_math, render_markdown_math_html, render_pdf, render_png, render_svg,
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
           Yayın       : latex | mathml (word) | omml | html-mathml | typst | asciimath | svg | png | pdf | json\n\
           CAS & Analiz: decimal (--digits 50 --rounding half-away|half-even) | bfgs | lbfgs (--bounds x=-1,1 --constraint \"x^2+y^2<=1\") | eval | simplify | diff | integrate | limit | taylor | gradient\n\
                         steps-diff | steps-simplify | steps-solve | linalg | complex | units | worksheet | lean4-verify-value | lean4-simplify | lean4-expand | lean4-factor | lean4-diff | lean4-integrate (--conditional)\n\
         \n\
         Seçenekler:\n\
           --var k=v        Değişken değeri (birden fazla kez verilebilir)\n\
           --wrt x          Türev/integral/limit/Taylor değişkeni (varsayılan: x)\n\
           --point 0|inf    Limit noktası veya Taylor merkezi (varsayılan: 0)\n\
           --order 5        Taylor serisi mertebesi (varsayılan: 5)\n\
           --unit MPa       Hedef birim dönüşümü (--to units için)\n\
           --dpi 300        PNG çözünürlüğü (varsayılan: 300)\n\
           --bg #ffffff     Arka plan rengi (PNG/PDF/SVG; belirtilmezse PNG şeffaf)\n\
           --out dosya.png  PNG/PDF çıktı dosya yolu"
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print_usage();
        return;
    }

    let mut target = String::from("rust");
    let mut vars: HashMap<String, f64> = HashMap::new();
    let mut constraints = Vec::new();
    let mut conditional = false;
    let mut rounding = rustmath_core::Rounding::HalfAway;
    let mut digits = 50u32;
    let mut decimal_vars = HashMap::new();
    let mut bounds = HashMap::new();
    let mut wrt = String::from("x");
    let mut point_str = String::from("0");
    let mut order: usize = 5;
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
                    if let Some((k, val)) = pair.split_once('=')
                        && let Ok(num) = val.trim().parse::<f64>() {
                            decimal_vars.insert(k.trim().to_owned(),val.trim().to_owned());
                            vars.insert(k.trim().to_string(), num);
                        }
                    i += 2;
                    continue;
                }
            }
            "--wrt" => {
                if let Some(v) = args.get(i + 1) {
                    wrt = v.clone();
                    i += 2;
                    continue;
                }
            }
            "--point" => {
                if let Some(v) = args.get(i + 1) {
                    point_str = v.clone();
                    i += 2;
                    continue;
                }
            }
            "--order" => {
                if let Some(v) = args.get(i + 1) {
                    if let Ok(n) = v.parse::<usize>() {
                        order = n.min(12);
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
        match rustmath_core::evaluate_decimal_with_rounding(&input,&decimal_vars,digits,rounding) {
            Ok(value) => println!("{value}"),
            Err(e) => { eprintln!("{e}"); std::process::exit(2); }
        }
        return;
    }
    let ast = parse_auto(&input);

    match target.as_str() {
        "omml" => {
            println!("{}", to_omml(&ast));
        }
        "html-mathml" => {
            println!("{}", to_clipboard_html_mathml(&ast));
        }
        "svg" => {
            let ot = OpenTypeMathFont::load_system_math_font();
            let layout = if let Some(ref f) = ot {
                layout_math(&ast, f, 36.0, None, false)
            } else {
                layout_math(&ast, &DefaultMetrics, 36.0, None, false)
            };
            println!(
                "{}",
                render_svg(&layout, "#111827", bg_color.as_deref().or(Some("#ffffff")), 16.0)
            );
        }
        "png" => {
            let ot = OpenTypeMathFont::load_system_math_font();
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
            let ot = OpenTypeMathFont::load_system_math_font();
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
        "eval" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(det) = rep.matrix_determinant {
                println!("{}", det);
            } else if let Some(val) = rep.numeric_value {
                println!("{}", val);
            } else {
                eprintln!(
                    "Hata: {}",
                    rep.error.unwrap_or_else(|| "Hesaplanamadı".into())
                );
                std::process::exit(2);
            }
        }
        "simplify" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                println!("{}", expr_to_latex(&simplify(&expr)));
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "diff" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                match differentiate(&expr, &wrt) {
                    Ok(d) => println!("{}", expr_to_latex(&d)),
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
        "integrate" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                match symbolic_integrate(&expr, &wrt) {
                    Ok(anti) => println!("{} + C", expr_to_latex(&anti)),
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
        "limit" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                let pt = match point_str.trim().to_lowercase().as_str() {
                    "inf" | "+inf" | "oo" | "infinity" => LimitPoint::PosInfinity,
                    "-inf" | "-oo" | "-infinity" => LimitPoint::NegInfinity,
                    s => LimitPoint::Finite(s.parse::<f64>().unwrap_or(0.0)),
                };
                println!("{}", symbolic_limit(&expr, &wrt, pt).to_latex());
            } else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            }
        }
        "taylor" => {
            let rep = analyze_mathlist(&ast, &vars);
            if let Some(expr) = rep.expr {
                let center = point_str.trim().parse::<f64>().unwrap_or(0.0);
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
            let rep = analyze_mathlist(&ast, &vars);
            let Some(expr) = rep.expr else {
                eprintln!("Hata: İfade ayrıştırılamadı.");
                std::process::exit(2);
            };
            let res = match target.as_str() {
                "steps-diff" => differentiate_steps(&expr, &wrt),
                "steps-simplify" => Ok(simplify_steps(&expr)),
                _ => match expr {
                    Expr::Compare(_, _, _) => solve_inequality_steps(&expr, &wrt),
                    _ => solve_equation_steps(&expr, &wrt),
                },
            };
            match res {
                Ok(sol) => println!("{}", serde_json::to_string_pretty(&sol).unwrap_or_default()),
                Err(e) => {
                    eprintln!("Hata: {}", e);
                    std::process::exit(2);
                }
            }
        }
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
            if let Some(expr) = rep.expr {
                let cvars: HashMap<String, Complex> = vars
                    .iter()
                    .map(|(k, &v)| (k.clone(), Complex::from_real(v)))
                    .collect();
                match eval_complex(&expr, &cvars) {
                    Ok(z) => println!("{}  (polar: {})", z.format_latex(), z.format_polar_latex()),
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
                match eval_quantity(&expr, &qvars) {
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
            let ot = OpenTypeMathFont::from_embedded_or_system();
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
