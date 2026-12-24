use rustmath_universal::{Request, Status, run};
fn main() {
    let mut args = std::env::args().skip(1);
    let req = match args.next().as_deref() {
        Some("--json") => serde_json::from_reader(std::io::stdin()).unwrap_or_else(|e| {
            println!(
                "{}",
                serde_json::to_string(&rustmath_universal::Answer::invalid_input(e.to_string()))
                    .unwrap()
            );
            std::process::exit(2)
        }),
        Some(input) => Request {
            input: input.into(),
            ..Default::default()
        },
        None => {
            eprintln!("universal 'solve(x^5-x-1=0)' | universal --json < request.json");
            std::process::exit(2)
        }
    };
    if args.next().is_some() {
        eprintln!("Tek bir ifade bekleniyor");
        std::process::exit(2)
    }
    let r = run(req);
    println!("{}", serde_json::to_string_pretty(&r).unwrap());
    std::process::exit(match r.status {
        Status::Solved | Status::NoSolution => 0,
        Status::Invalid => 2,
        _ => 3,
    });
}
