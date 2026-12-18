//! RustMath Studio kök başlatıcısı (RustRover'da doğrudan ▶ Run ile çalıştırabilirsiniz).

fn main() {
    if let Err(err) = rustmath_qt::run() {
        eprintln!("RustMath Qt başlatma hatası: {}", err);
        std::process::exit(1);
    }
}
