# RustMath

[English](README.md)

**RustMath**; matematiksel ifadeleri ayrıştıran, Word benzeri yapıda düzenleyen, 2D TeX kalitesinde dizip çizen, sembolik (CAS) ve kesin/yüksek hassasiyetli hesaplamalar yapan, sayısal analiz ve 2D/3D grafik örneklemesi üreten ve sonuçları **Lean 4 / Mathlib** ile denetlenebilir hâle getiren saf **Rust** kütüphanesidir.

Çekirdeği arayüz ve dosya/ağ erişiminden bağımsız modüler crate'lerden (`crates/`) oluşur; yanında Python (PyO3), WebAssembly, CLI aracı ve yerel C++/Qt 6 masaüstü uygulaması bulunur.

---

## Kütüphane Ne İşe Yarar?

* **Yapısal Formül Ağacı ve Ayrıştırma (`rustmath-core`)**
  * Hata toleranslı LaTeX ayrıştırıcı (`parse_latex`): `\newcommand`/`\def`/`\DeclareMathOperator` makro açılımı, kimya (`\ce`), SI birimleri (`\SI`, `\qty`), matrisler, parçalı fonksiyonlar (`cases`) ve çok satırlı `align`/`gather` ortamları.
  * ASCII / formül ayrıştırıcı (`parse_auto`, `try_parse_datenburg_formula`): bilimsel gösterim, dizi indeksleme (`A[i, j]`), `array(...)`, `piecewise(...)`, `integral(...)`, `sum(...)`.
  * Konum hassasiyetli canlı tanılama (`diagnose_latex`): parantez/küme dengesi, birim tutarlılığı kontrolü ve Levenshtein tabanlı komut önerileri.
* **Çok Formatlı Dışa Aktarım ve Kod Üretimi**
  * **Yayın formatları:** LaTeX, MathML, Microsoft Word OMML (`to_omml`, `to_clipboard_html_mathml`), Typst, AsciiMath ve doğal dil sesli okuma (`to_speech_en`, `to_speech_tr`).
  * **Kod üretimi (`generate_code`):** İfadeleri, integralleri, toplam/çarpım serilerini, matrisleri ve parçalı fonksiyonları **Rust**, **Python (NumPy/SciPy)**, **SymPy**, **C/C++**, **MATLAB/Octave**, **JavaScript/TypeScript**, **Excel**, **Wolfram** ve **Datenburg** sözdizimine çevirir.
* **Kesin (Exact) ve Yaklaşık (Approximate) Değerler**
  * `evaluate_latex`, sonucu `Number::Exact(Rational)` veya `Number::Approx(f64)` olarak döndürür.
  * Keyfî büyüklükte tam sayılar (`BigInt`), kesin kesirler (`BigRational`), yüksek hassasiyetli ondalıklar (`BigFloat`) ve sembolik köklü değerler (`SymbolicValue`) gizli yuvarlama hatalarını önler.
* **Sembolik CAS, Cebir ve Kalkülüs**
  * Varsayım bağlamlı (`AssumptionContext`: `Positive`, `Integer`, `Even`/`Odd`) sadeleştirme, türev alma ve adım adım çözümler (`simplify_steps`, `differentiate_steps`, `solve_equation_steps`, `solve_inequality_steps`).
  * Sembolik integral (değişken değiştirme, kısmi kesirler, Hermite indirgemesi, `erf`/`Si`/`Ei`), L'Hôpital limitleri, Taylor/Laurent serileri, gradyan, Jakobiyen, Hessian, diverjans, rotasyonel ve Laplasyen.
  * Tek ve çok değişkenli polinom cebiri (`UniPoly`, `MultiPoly`, çarpanlara ayırma, EBOB, kısmi kesirler) ve keyfî hassasiyetli **Gröbner tabanları** (`groebner_basis`, `groebner_basis_with_order` — `Lex`/`Grevlex`, `solve_poly_system`).
* **Sayısal Analiz, Lineer Cebir ve Mühendislik**
  * `Matrix` (determinant, ters, RREF, rank, LU, Cholesky, QR, SVD, sözde ters, özdeğerler), kesin `RationalMatrix` / `BigRationalMatrix` ve tam sayı **Hermite** / **Smith** Normal Formları.
  * Uyarlamalı **RK45** ODE çözücü (olay yakalamalı), sert **TR-BDF2** ODE çözücü, çok değişkenli denklem sistemi çözücü, Levenberg-Marquardt eğri uydurma, aralık aritmetiği (`Interval`, kök izolasyonu).
  * Kompleks sayılar (`eval_complex`), sayılar teorisi (`gcd`, `is_prime`, `euler_totient`, `mod_inverse`, `binomial`), istatistik (`linear_regression`, `normal_cdf`, `normal_quantile`), boyutsal analiz ve SI birim dönüşümü (`eval_quantity`), reaktif çalışma sayfası (`MathWorksheet`).
* **2D TeX Dizgisi ve Çizim (`rustmath-layout`)**
  * TeX esinli 2D kutu yerleşimi, satır kırma, piksel hassasiyetli `hit_test(x, y) -> Cursor` ve OpenType `MATH` font desteği (`OpenTypeMathFont`).
  * Vektörel **SVG**, **PNG** (`tiny-skia`), **PDF 1.4** (`FlateDecode` + `ActualText`) ve **Markdown+Math HTML** belge üretimi.
* **Word Benzeri Yapısal Editör (`rustmath-editor`)**
  * İmleç tabanlı formül düzenleme (`MathEditor`): boş kutu üzerine yazma, `/` ile kesir, `^`/`_` indis, `\` komut arama, matris hücre gezintisi, geri al/yinele.
* **2D ve 3D Grafik Örnekleme (`rustmath-plot`)**
  * 2D eğrilerde süreksizlik/asimptot/delik, kök ve ekstremum tespiti; 3D yüzeyler, izohips konturları, parametrik 3D eğri/yüzeyler, vektör alanları, RK4 akım çizgileri ve örtük yüzey ağları.
* **Lean 4 / Mathlib Köprüsü (`rustmath-core` + `rustmath-lean`)**
  * Çift yönlü çeviri (`to_lean4`, `parse_lean4`), teorem üretimi, adım adım `calc` ispat zinciri (`steps_to_lean4_calc`) ve sıcak `lake env lean --server` LSP oturumu ile canlı doğrulama (`verify_lean4_code`).
  * Lean yalnızca kesin ifadeleri ispatlayabileceği için `lean4_value_theorem` yaklaşık (`f64`) değerlerde `LeanExportError::Approximate` döndürür.

---

## Depo Yapısı

### Kütüphaneler (`crates/`)

| Crate | Ne yapar | Ana Bağımlılıklar |
|---|---|---|
| **`rustmath-core`** | Arayüz ve I/O bağımsız matematik AST, ayrıştırıcılar, dışa aktarım, kod üretimi, CAS, kesin/büyük sayı aritmetiği, sayısal yöntemler, Lean 4 çevirici | `serde` |
| **`rustmath-layout`** | TeX esinli 2D dizgi, `hit_test`, OpenType `MATH`, SVG / PNG / PDF / HTML çıktı | `rustmath-core`, `ttf-parser`, `tiny-skia`, `flate2` |
| **`rustmath-editor`** | Word benzeri yapısal formül düzenleme (`MathEditor`) | `rustmath-core` |
| **`rustmath-plot`** | 2D eğri ve 3D yüzey/alan örnekleme (opsiyonel `carbonplot` özelliği) | `rustmath-core`, `serde_json` |
| **`rustmath-lean`** | Kurulu Lean 4 / Mathlib (`elan`/`lean`/`lake`) ile kod denetleme | `rustmath-core`, `serde_json` |
| `rustmath-py` | Python (PyO3) bağlantısı (`rustmath_py`) | tüm workspace crate'leri, `pyo3` |
| `rustmath-wasm` | WebAssembly (`wasm-bindgen`) bağlantısı ve tarayıcı playground'u | `rustmath-core`, `rustmath-editor`, `rustmath-layout`, `rustmath-plot` |

### Uygulamalar (`apps/`)

| Uygulama | Ne yapar |
|---|---|
| **`rustmath-cli`** | Komut satırı formül çevirici, hesaplayıcı, CAS ve SVG/PNG/PDF üretici |
| **`rustmath-qt`** | RustMath Studio masaüstü uygulaması (C++ Qt 6 Widgets + Rust FFI) |

---

## Hızlı Başlangıç

### Başka Bir Rust Projesinden Kullanma

```toml
[dependencies]
rustmath-core = { git = "https://github.com/aserdargl/RustMath" }
rustmath-layout = { git = "https://github.com/aserdargl/RustMath" } # çizim gerekiyorsa
rustmath-editor = { git = "https://github.com/aserdargl/RustMath" } # editör gerekiyorsa
rustmath-plot = { git = "https://github.com/aserdargl/RustMath" }   # grafik örnekleme gerekiyorsa
rustmath-lean = { git = "https://github.com/aserdargl/RustMath" }   # Lean denetimi gerekiyorsa
```

Örnek: kesin hesaplama ve Lean 4 teorem üretimi:

```rust
use std::collections::HashMap;
use rustmath_core::{evaluate_latex, lean4_value_theorem};
use rustmath_lean::verify_lean4_code;

let src = r"\frac{1}{3}+\frac{1}{6}";
let value = evaluate_latex(src, &HashMap::new()).unwrap(); // Number::Exact(1/2)
let lean = lean4_value_theorem(src, &value, "halves").unwrap();
let result = verify_lean4_code(&lean); // Lean kurulu değilse `available: false` döner
```

### Testler, Clippy ve Belgeler

```powershell
# Tüm saf Rust kütüphane ve CLI testleri
cargo test

# Kurulu Lean 4 + Mathlib ile canlı doğrulama testleri
cargo test -p rustmath-lean -- --ignored

# Clippy denetimi
cargo clippy --workspace --exclude rustmath-qt --all-targets -- -D warnings

# API belgelerini üret ve aç
cargo doc --workspace --exclude rustmath-qt --no-deps --open
```

### CLI Örnekleri

```powershell
cargo run -p rustmath-cli -- --to rust "\frac{\sin(x) + x^2}{2}"
cargo run -p rustmath-cli -- --to python "\int_{0}^{3} x^2 dx"
cargo run -p rustmath-cli -- --to matlab "\begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}"
cargo run -p rustmath-cli -- --to word "\frac{-b \pm \sqrt{b^2 - 4ac}}{2a}"
cargo run -p rustmath-cli -- --to eval --var x=3 "x^2 + 2x + 1"
cargo run -p rustmath-cli -- --to exact "\frac{1}{3} + \frac{1}{6}"
cargo run -p rustmath-cli -- --to svg "\sqrt{x^2 + 1}"
```

### Qt Studio, Python ve WebAssembly

```powershell
# RustMath Studio (Qt 6 SDK gerekir; otomatik bulunamazsa RUSTMATH_QT_SDK veya QT_DIR ayarlayın)
cargo run -p rustmath-qt

# Python uzantısı (PyO3)
cargo build --release --manifest-path crates/rustmath-py/Cargo.toml

# WebAssembly hedefi
cargo build --release --manifest-path crates/rustmath-wasm/Cargo.toml --target wasm32-unknown-unknown
```

**Opsiyonel özellik notları:**
* `rustmath-layout` içinde `--features embedded-font` kullanmak isterseniz `crates/rustmath-layout/assets/STIXTwoMath-Regular.otf` (OFL) dosyasını eklemeniz gerekir; varsayılan olarak `OpenTypeMathFont::from_embedded_or_system()` sistemdeki matematik fontlarını otomatik bulur.
* `rustmath-lean` Lean 4'ü gömülü olarak içermez; canlı doğrulama için `elan`/`lean` kurulu olmalı ve Mathlib için `RUSTMATH_LEAN_PROJECT` ayarlanmalıdır.

---

## Lisans

[MIT Lisansı](LICENSE) ile lisanslanmıştır.
