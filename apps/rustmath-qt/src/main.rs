//! RustMath Studio — Native C++ Qt 6 Widgets + Pure Rust Core (`cargo run` veya RustRover'da ▶ Run).

fn main() {
    if let Err(err) = rustmath_qt::run() {
        eprintln!("RustMath Qt başlatma hatası: {}", err);
        std::process::exit(1);
    }
}
