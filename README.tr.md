# RustMath

0.3.0 sürümünde afin sinc ve log1p integralleri, 3–8. mertebeden yalnızca en yüksek türevi içeren denklemlerde ardışık integrasyon, ayrılabilir polinomlar için küresel minimum doğrulaması ve dört bölgede doğrulanmış atan2 eklendi. Ctrl+Shift+Z işlemi yineler. İmleç yanıp sönerken yalnızca imleç alanı yeniden çizilir.


[English](README.md)

RustMath ile Rust uygulamanızda LaTeX ifadelerini hesaplayabilir, türev alabilir ve denklemleri SVG olarak çizebilirsiniz. Örneğin bir ders uygulamasında öğrencinin yazdığı kesri tam değer olarak saklayıp aynı ifadeyi bir çalışma kâğıdına aktarabilirsiniz.

## Otomatik çözücü

`cargo run -p rustmath-cli -- --to universal "x^5-x-1=0"` komutunu çalıştırın veya Qt CAS araçlarında **Otomatik** seçeneğini kullanın. [Çözücü](crates/rustmath-universal/README.md) seçilen yöntemi, sonuç durumunu, doğrulama düzeyini ve koşulları bildirir. Yerel minimum veya sınırlı aralıkta kök araması kısmi sonuç verebilir. Python ve WASM için `solve_universal_json(input)` kullanılabilir.

[İkinci çözücü paketi](crates/rustmath-universal/README.md#ikinci-geliştirme-paketi) parametreli doğrusal ve ikinci derece denklemleri, aralıkta kök aramayı, eşitsizlik kesişimlerini, dikdörtgen doğrusal sistemleri, tek yönlü limitleri, uygunsuz integralleri, ODE başlangıç koşullarını ve sınırlı aralıkta optimizasyonu kapsar. `solve(sin(x)=0,x,314,315)`, `ode(y'=y,y(0)=2)` ve `global_minimize(2*x^2-3*x,x,-2,2)` örneklerini deneyebilirsiniz.

[Çözücü kılavuzunda](crates/rustmath-universal/README.md) polinom fazlı integraller, doğrusal olmayan başlangıç değerli sistemler, zamana bağlı polinom sınırları ve dışbükey kuadratik problemler için kesin minimum sertifikaları örnekleniyor.

[Üçüncü çözücü paketi](crates/rustmath-universal/README.md#üçüncü-geliştirme-paketi) matris programlarını, çok değişkenli türev ve limitleri, serileri ve dönüşümleri ekler. `jacobian(x+y;x*y,x,y)` örneğini deneyin. Uygun polinomlarda çözücü farklı gerçel kökleri bağımsız olarak sayar ve rasyonel uçlu aralıkları `root_intervals` alanında verir.

[Dördüncü çözücü paketi](crates/rustmath-universal/README.md#dördüncü-geliştirme-paketi) aday sonuçları bağımsız sınar, uygun polinomlarda 32. dereceye kadar kökleri ayırır ve bazı integral ve ekstremum değerlerinin sınırlarını `enclosure` alanında verir.

[Beşinci çözücü paketi](crates/rustmath-universal/README.md#beşinci-geliştirme-paketi) çarpanlara ayırma, açılım, kısmi kesirler, kümeler, birimler, vektör analizi, olasılık ve istatistik işlemlerini ortak API’ye bağlar. `units(12 [kN] / 300 [mm^2] -> [MPa])` veya `sample_variance([1,2,3])` komutunu deneyin.

[Çözücü paketleri 6–8](crates/rustmath-universal/README.md#altıncı-geliştirme-paketi) diferansiyel sistemleri, bazı homojen olmayan sınır koşullarını, kısıtlı optimizasyonu, sertifikalı yuvarlamayı ve tarayıcıda iptal edilebilir hesapları kapsar. `certified(1/8,2,half_even)` komutunu deneyin.

## İlk hesaplama

Rust 2024 destekli bir projede aşağıdaki komutu çalıştırın ve örneği `src/main.rs` dosyasına koyun. Bu örnek için Qt, Python veya Lean gerekmez.

```sh
cargo add rustmath-core --git https://github.com/aserdargl/RustMath --tag v0.3.0
```

```rust
use rustmath_core::{evaluate_latex, Number, Rational};

fn main() -> Result<(), String> {
    let value = evaluate_latex(r"\frac{1}{3}+\frac{1}{6}", &Default::default())?;
    assert_eq!(value, Number::Exact(Rational::new(1, 2).unwrap()));
    println!("{value:?}");
    Ok(())
}
```

Sonuç tam olarak **1/2** çıkar. `cargo run` ile kontrol edin. Yaklaşık sonuçları uygulamanızda `Number::Approx` olarak ayrıca ele alın.

---

## Masaüstünde mühendislik

Sol panelde **Mühendislik** bölümünü açın. Altı alandaki 17 işlemden birini seçin, örnek girdileri düzenleyin ve **Hesapla** düğmesine basın. Değerleri boşlukla, satırları noktalı virgülle ayırın. Arayüzde numaralandırma 1’den, Rust API’sinde 0’dan başlar. Çıktıyı **Kopyala** ile alabilir veya 256 elemana kadar **Yeni satıra ekle** ile bağımsız bir sayı ya da matris olarak kaydedebilirsiniz.

## Studio'da sonuç hassasiyeti

Sonuçlarda gösterilecek anlamlı basamak sayısını Paper bölümündeki **Basamak** listesinden seçin (otomatik, 3–50). Yalnız gösterim yuvarlanır: sonraki satırlar tam değerle sürer, `1/3` gibi kesin sonuçlar kesin kalır. 15'ten fazla basamak yalnız sertifikalı hesap bunu kanıtlayabildiğinde gösterilir. İntegral, birim, karmaşık sayı ve matrislerde sınır 15'tir. Rust'ta `evaluation_scope::Scope::digits` alanını kullanın. Komut satırında `--to decimal --digits N` vardır; orada `N` ondalık basamak sayısıdır.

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
* **Diferansiyel Denklemler, Dönüşümler ve Özel Fonksiyonlar**
  * Birinci ve yüksek mertebeden denklemler ile doğrusal sistemler için `dsolve` (Airy, Bessel, Legendre ve Jacobi çözümleri dahil), Frobenius ve Taylor serileri için `ode::series`; taşınım, ısı, dalga, Laplace ve Poisson problemleri için `pde::pdsolve` (aralıkta kaynak terimi ve zamana bağlı, akı veya Robin sınır verisi dahil).
  * Laplace, Fourier, Z, Mellin ve Hankel dönüşümleri, tablodaki ters dönüşümler, FFT ve konvolüsyon.
  * Tek ve çok değişkenli limitler, çok katlı ve kontur integralleri, dilogaritma ve eliptik integraller, belirli integral ve serilerin kapalı biçimleri (`calculus::closed_form`).
  * Değer olarak matrisler (`A := …; A^{-1}B`, kesin özdeğerler, Jordan biçimi, matris fonksiyonları), kümeler ve aralıklar.
  * `evaluate_decimal_certified`; temel fonksiyonlar, `Γ`, `erf`, `Si`, `Ci`, `Ei`, `ζ`, Bessel ve Airy için kanıtlı basamaklar verir.
  * Motorun bilinen sınırları [docs/ROADMAP.md](docs/ROADMAP.md) içindedir.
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
| **`rustmath-units`** | Birimler, SI boyutları, dönüşüm ve büyüklükler; matematik motorundan bağımsız | `serde` |
| **`rustmath-core`** | Arayüz ve I/O bağımsız matematik AST, ayrıştırıcılar, dışa aktarım, kod üretimi, CAS, kesin/büyük sayı aritmetiği, sayısal yöntemler, Lean 4 çevirici | `rustmath-units`, `serde` |
| **`rustmath-layout`** | TeX esinli 2D dizgi, `hit_test`, OpenType `MATH`, SVG / PNG / PDF / HTML çıktı | `rustmath-core`, `ttf-parser`, `tiny-skia`, `flate2` |
| [`rustmath-engineering`](crates/rustmath-engineering/README.tr.md) | Seyrek doğrusal sistemler, tensörler, LP/MILP, hesaplamalı geometri, graf algoritmaları ve yerel diferansiyel geometri | `rustmath-core`, sprs, ndarray, microlp, spade, parry3d-f64, petgraph |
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
rustmath-core = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" }
rustmath-layout = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" } # çizim gerekiyorsa
rustmath-editor = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" } # editör gerekiyorsa
rustmath-plot = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" }   # grafik örnekleme gerekiyorsa
rustmath-lean = { git = "https://github.com/aserdargl/RustMath", tag = "v0.3.0" }   # Lean denetimi gerekiyorsa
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
cargo run -p rustmath-cli -- --to units "12 [kN] / 300 [mm^2] -> [MPa]"
cargo run -p rustmath-cli -- --to units --unit km/h "12 [m/s]"
cargo run -p rustmath-cli -- --to uncertainty "F/(w*h); F=100±2 [N]; w=5.0±0.1 [mm]; h=2.0±0.05 [mm]; birim=MPa"
cargo run -p rustmath-cli -- --to svg "\sqrt{x^2 + 1}"
```

### Cebir ve analiz örnekleri

| Komut satırı girdisi | Sonuç |
| --- | --- |
| `--to simplify "(a+b)^2-a^2-2ab-b^2"` | `0` |
| `--to factor "x^4-y^4"` | `(x-y)(x+y)(x²+y²)` |
| `--to closed "\sum_{n=1}^\infty\frac{\cos n}{n}"` | `-ln(2 sin(1/2))` |
| `--to eval "\int_0^3\frac{1}{(x-1)^{2/3}}dx"` | `3(1+∛2)` |
| `--to limit --point inf "sqrt(4x^2+x)-2x"` | `1/4` |
| `--to factor "ab+ac+db+dc"` | `(a+d)(b+c)` |
| `--to limit --point inf "sqrt(x^2+3x)-x"` | `3/2` |
| `--to sets "\{x \mid x^2<4\}"` | `(-2,2)` |
| `--to steps-solve "sqrt(x+3)=x-3"` | Sağ tarafın işareti denetlendikten sonra `x=6` |
| `--to dsolve "y''+4y=delta(x-1)"` | Homojen çözüme `heaviside(x-1) sin(2(x-1))/2` eklenir |

`simplify`, `expand` ve `factor` düz metinde `parser::parse_algebra` kullanır. Bu komutlar `a`–`d` ve `x`–`z` aralığındaki bitişik harfleri çarpan olarak okur. Çalışma kâğıtlarının değişken adı kuralları korunur. Farklı ortamlarda aynı ifadeyi kullanmak için çarpma işaretini açıkça yazın.

Limit hesabı sağ ve sol dalları ayrı inceler ve işlem sayısını sınırlar. Pozitif `a,b` için `(a^x-b^x)/x` sıfırda `ln(a)-ln(b)` değerine yaklaşır. Faz sürekli olarak sonsuza giderken genlik sıfırdan uzak kalıyorsa iki alt diziyle limitin olmadığı gösterilebilir. Kanıt yetersizse `karar verilemedi` sonucu alınabilir.

Belirli integrallerde sonsuz aralıklar dahil olmak üzere uç değerler çıkarılmadan önce paydanın kökleri aranır. Yerel üs hesabında payın kökleri de dikkate alınır. Simetrik esas değer var olsa bile integrallenemeyen kutuplar `ıraksak` sonucunu verir. İntegrallenebilir tekilliklerde aralık bölünerek tanh-sinh yöntemi uygulanabilir. Belirsiz integralin yanındaki koşullar tanım kümesini korur. `sin(x)^2/x^2` gibi cebirsel genlikli salınan kuyruklar yarım periyotlarla toplanır; sönmeyen kuyruklar ıraksak bildirilir.

`eval` ve `closed` ile `0 ≤ p ≤ 8` için `k^p` toplamı 1’den simgesel bir negatif olmayan tam sayı `n`’ye kadar hesaplanabilir. 0 veya 1’den başlayan geometrik toplamda `r=1` ayrıca ele alınır. `sin(x)/x` gibi giderilebilir tekilliklerde yerel seriler bölünür. Gerçel `s>0` ve pozitif sayısal `c` için `ln(ct)` fonksiyonunun Laplace dönüşümü `(ln(c)-γ-ln(s))/s` olur.

**Girdi kuralları.** `\sin^{-1}(x)`, `\cos^{-1}(x)` ve `\tan^{-1}(x)` artık ters fonksiyonu gösterir. Eski belgelerde çarpmaya göre ters için `1/\sin(x)` veya `(\sin(x))^{-1}` yazın. `\sin^2(x)` kare olarak kalır. Birimler yalnız birim kutusuna yazılır (aşağıda).

### Birimler

Birimi, sayısından hemen sonra bir kutuya yazın. Kutunun dışındaki her harf değişkendir; `m = 3 [kg]` tanımı `5 [m]` değerini etkilemez.

| Yer | Yazım |
|---|---|
| Studio | sayıdan sonra `[` tuşu veya Cebir bölümündeki `5 kN` düğmesi; `]` ya da boşluk kutudan çıkarır |
| Metin ve komut satırı | `300 [mm^2]` |
| LaTeX | `300\,\unit{mm^2}`, `\qty{300}{mm^2}` veya `\SI{300}{mm^2}` |
| Sonucun birimi | `F/A -> [MPa]`, Studio'da `→ MPa` düğmesi |

```text
F = 12 [kN]
A = 300 [mm^2]
F/A -> [MPa]        40 MPa
5 [m] + 1 [s]       hata: boyut uyumsuzluğu
```

- Kutu kendi sayısına aittir: `F / 300 [mm^2]`, 300 mm²'ye böler. Üs kutunun içine yazılır.
- Değişkenden veya kapanan parantezden sonra `[ ]` yine indis ya da matristir. Birimsiz bir sayıya birim vermek için `x * 1 [kN]`, ampirik formül gibi yerlerde birimi kaldırmak için `F / 1 [kN]` yazın.
- `20 [°C]` sıcaklık değeri, `20 [Δ°C]` sıcaklık farkıdır. `[C]` kulon, `[F]` faraddır.
- `->` yazılmazsa hesaplanan sonuç SI birimiyle gösterilir, örneğin `40000000 Pa`.
- Denklem ve integraller birim kabul eder: `F/(300 [mm^2]) = 40 [MPa]` çözümü `F = 12000 N` olur. Bilinmeyenin birimi belirlenemezse çözümün başlığında yazar.
- Üretilen kod SI birimleriyle hesaplar. Lean birimli ifadeleri ispatlamaz; dışa aktarımda birimin yerine `sorry` konur.
- Birim kutusu `v0.2.0` etiketinden yenidir. Kutusuz `300 mm^2` artık büyüklük olarak okunmaz.

Birimler ve boyutlar `rustmath-units` paketindedir; bu paket matematik motorunu kullanmaz. Motor yalnız SI sayılarıyla hesaplar, boyutlar ayrıca denetlenir.

### Yönlü ODE olayları

`solvers::solve_ode_rk45_with_directed_events` artan ve azalan geçişleri integrasyon yönüne göre süzer. Dördüncü dereceden ara değer polinomu ile kabul edilen her adımda en fazla bir geçiş bulunur. Aynı adımın içindeki birden fazla geçiş gözden kaçabilir.

### CarbonPlot ve indirilebilir paketler

Kaynak ağacında `rustmath-plot` paketinin isteğe bağlı `carbonplot` özelliği [CarbonPlot v0.3.0](https://github.com/aserdargl/CarbonPlot/releases/tag/v0.3.0) ile 2B grafik ve 3B sahne oluşturur. Bu bağlantıyı sınamak için `cargo test --locked -p rustmath-plot --features carbonplot` çalıştırın.

Yeni paketleme akışında Windows ZIP veya Linux tar.gz arşivini açın. Klasördeki `rustmath-cli` ile hesap yapabilir, tarayıcı demosunu aşağıdaki komutla başlatabilirsiniz. Adresi tarayıcıda açın. Python yalnızca yerel dosyaları HTTP üzerinden sunar.

```sh
python -m http.server 8000 --bind 127.0.0.1 --directory playground
```

[http://127.0.0.1:8000/](http://127.0.0.1:8000/)

Kaynak koddan paket hazırlarken Python 3.11+, Node.js 24 ve WASM kilit dosyasıyla eşleşen wasm-bindgen CLI gerekir.

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version "=0.2.130" --locked --bin wasm-bindgen
cargo build --locked --release -p rustmath-cli
cargo build --locked --release --manifest-path crates/rustmath-wasm/Cargo.toml --target wasm32-unknown-unknown
python tools/package_release.py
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
* `rustmath-layout` varsayılan olarak [STIX Two Math](crates/rustmath-layout/assets/OFL.txt) içerir. Gömülü fontu kapatmak için `default-features = false` kullanın. Bu durumda sistem fontu aranır.
* `rustmath-lean` Lean 4'ü gömülü olarak içermez; canlı doğrulama için `elan`/`lean` kurulu olmalı ve Mathlib için `RUSTMATH_LEAN_PROJECT` ayarlanmalıdır.
* 600 saniyeden uzun süren Lean denetimi durdurulur ve doğrulanmamış sayılır. Süreyi `RUSTMATH_LEAN_TIMEOUT_SECS` ile değiştirebilirsiniz.
* Studio açık sayfaları 15 saniyede bir ve kapanırken kaydeder, sonraki açılışta geri getirir. Windows'ta dosya `%APPDATA%\RustMath\Studio\session.json` konumundadır; başka dosya için `RUSTMATH_SESSION_FILE` ayarlayın. Aynı anda açılan ikinci pencere kendi dosyasını kullanır.

---

## Hesaplama ve doğrulama

- `simplify`, paydanın sıfır olabileceği durumlarda kesri korur. `simplify_with_assumptions` ile `NonZero` koşulunu verebilirsiniz. `simplify_algebraic` ortak çarpanları iptal edebilir. Bu sonucu kullanırken özgün tanım kümesini ayrıca saklayın.
- `Rational::from_decimal("1e-13")` kaynak basamaklarını doğrudan işler. Pay veya payda sabit genişliğe sığmazsa `None` dönebilir. Gerçel `eval` işlemi sonlu olmayan sonuçlarda hata döndürür.
- `eval_batch` aynı ifade ağacını birden fazla noktada çalıştırır. Python'da `rustmath_py.evaluate_batch("a/x", "x", [-1, 0, 1], {"a": 2})` sonucu `[-2.0, None, 2.0]` olur. WebAssembly'de `evaluate_batch_json` son parametreyi JSON metni olarak alır ve tanımsız noktaları `null` olarak döndürür.
- RK45 ve TR-BDF2, adım bütçesi dolduğunda bitiş zamanına ulaşamadıysa hata döndürür. Sayısal limit ve kök araması yaklaşık yöntemlerdir.
- `rustmath-cli --to lean4-verify-value "1/3+1/6"` kesin sonucu Mathlib ile denetler. Çıkış kodu doğrulamada 0, geçersiz veya yaklaşık ifadede 2, doğrulanamayan teoremde 3 olur. Önceden yapılandırılmış bir Lean ortamında `LEAN_PATH` ve `RUSTMATH_LEAN_MODE=stdin` ile doğrudan derleyiciyi kullanabilirsiniz.
- Bir sonuç yalnızca kod, Lean'in standart aksiyomlarıyla tamamlanmış bir teoremi ispatlıyorsa doğrulanmış sayılır. `sorry`, kendi `axiom` tanımı içeren veya teoremsiz kod doğrulanmamış olarak bildirilir.
- 400 düzeyden derin ifadeler, örneğin 400'den fazla terimli toplamlar, yığını taşırmak yerine hata döndürür. Bunları parçalara bölün.
- Birim yalnız kutudan okunur: `m = 15 [kg]` tanımından sonra `12 [m/s]` metre/saniyedir, `2*m` ise 30 kg.
- `MathWorksheet`; matris işlemi, toplam, türev/integral ve çok değişkenli fonksiyon içeren satırları Studio'nun kullandığı motora aktarır. Tanımsız ad `MathWorksheet` içinde hatadır, Studio'da sembolik kalır.
- Editörde formülün seçili bir parçası hesaplatılınca o parçanın yerine değeri yazılır. Bu işlem formülü değiştirecekse (`1+2*4` içinde `1+2` gibi) seçim olduğu gibi kalır.
- Santigrat ve Fahrenheit değerleri sıcaklık noktasıdır: `20 degC` 293.15 K eder. Sıcaklık farkını `20 degC + 5 K` gibi kelvinle yazın.

[Doğruluk testleri](crates/rustmath-core/tests/reliability.rs) için `cargo test -p rustmath-core --test reliability` çalıştırın.

## Yüksek hassasiyet, ispat ve optimizasyon

```powershell
rustmath-cli --to decimal --digits 500 "sqrt(2)"
rustmath-cli --to decimal --digits 2 --rounding half-even "1.005"
rustmath-cli --to lean4-simplify --conditional "x/x"
rustmath-cli --to lbfgs --var x=2 --var y=2 --constraint "x^2+y^2<=1" "(x-3)^2+(y-4)^2"
rustmath-cli --to decimal --digits 20 --var x=1.00000000000000000001 "x-1"
rustmath-cli --to lean4-diff --wrt x "x^3+sin(x)"
rustmath-cli --to lean4-integrate --wrt x "x^2"
rustmath-cli --to lbfgs --var x=-1.2 --var y=1 "(1-x)^2+100*(y-x^2)^2"
rustmath-cli --to bfgs --var x=0 --bounds x=-2,2 "(x-4)^2"
```

**Hassasiyet.** `evaluate_decimal` sayıları metinden alır ve metin döndürür. `--digits` virgülden sonraki basamak sayısını 0 ile 10.000 arasında seçer. Varsayılan 50 basamaktır. Kesirler ve tam sayılar için büyük tam sayı aritmetiği kullanılır. Karekök, üs, doğal ve onluk logaritma ile sinüs, kosinüs ve tanjant ek çalışma basamakları kullanır. Tam ortada kalan değerlerde varsayılan `half-away` sıfırdan uzağa, `half-even` son basamağı çift olan komşuya yuvarlar. Rasyonel sonuçlar ve doğrudan rasyonel karekökleri için karar tam sayılarla verilir. Diğer sayısal ifadelerde en az iki çalışma hassasiyetinde sonuç ve yuvarlama sınırına uzaklık kontrol edilir. Bu kontrol genel bir doğruluk ispatı değildir. Python'da `rounding="half-even"`, WebAssembly'de `evaluate_decimal_rounded("1.005", 2, "{}", "half-even")` kullanılabilir. Python'da `rustmath_py.evaluate_decimal("x-1", 20, {"x":"1.00000000000000000001"})`, WebAssembly'de `evaluate_decimal("sqrt(2)", 100, "{}")` kullanılabilir.

**Lean 4.** `lean4-simplify`, `lean4-expand` ve `lean4-factor` eşitlik üretir. `lean4-diff` türevi, `lean4-integrate` ise verilen ilkel fonksiyonun türevini kontrol eder. JSON çıktısında `result.verified` alanını kontrol edin. Çıkış kodu 0 doğrulandı, 2 girdi veya işlem desteklenmiyor, 3 ispat doğrulanamadı anlamına gelir. Çeviri çok harfli ve Yunanca değişkenler, polinomlar, sıfırdan farklı sabit kesir paydaları ve belirli sinüs, kosinüs, üstel fonksiyon ifadelerini kapsar. `--conditional` ile değişken paydalar, doğal logaritma ve karekök için gereken varsayımlar teoreme ve JSON içindeki `hypotheses` listesine eklenir. Karekök türevinde kök içi pozitif olmalıdır. Örneğin `x/x` sadeleştirmesi yalnızca `x ≠ 0` altında doğrulanır. Varsayımların kullanıcının probleminde geçerli olduğunu ayrıca kontrol edin. Arktanjant türevi de desteklenir. Mathlib kurulu ortamda `cargo test -p rustmath-lean --test symbolic -- --include-ignored` komutuyla canlı denetimi çalıştırabilirsiniz.

**Optimizasyon.** Her `--var` bir başlangıç değeridir. CLI sonuç vektörü `variables` dizisindeki sırayı izler. Başlangıç noktası gerekirse sınırlara izdüşürülür. BFGS tam matris, L-BFGS varsayılan olarak son 10 güncelleme çiftini saklar. Her ikisi de yerel minimum arar. Alt ve üst sınırlar için izdüşümlü Armijo adım seçimi kullanılır. Yalnızca değişken sınırları kullanılırken `minimum.reason` değeri `ProjectedGradient` ise yakınsama sağlanmıştır.

**Doğrusal olmayan kısıtlar.** Her eşitlik veya eşitsizlik için `--constraint` seçeneğini tekrarlayın. `=`, `<=` ve `>=` kullanılabilir. Python'da `minimize_json` işlevine `constraints=["x*y=1", "x+y<=3"]` verin. Artırılmış Lagrange yöntemi kısıtları girdi sırasıyla işler. Eşitsizlik kalıntılarını sıfırdan küçük veya eşit olacak şekilde düzenler. `Stationary` durumu, en büyük kısıt ihlali, tamamlayıcılık hatası ve izdüşümlü Lagrange gradyanının tolerans içinde olduğunu belirtir. Bu yerel koşul küresel minimumu garanti etmez. Diğer durumlar çözümün yakınsamadığını gösterir. Başlangıç noktasını ve kısıtların ölçeğini kontrol edin. Python örneği `rustmath_py.minimize_json("(x-4)^2", ["x"], [0.0], [(-2.0, 2.0)], "bfgs")` şeklindedir.

**Ölçüm.** `cargo bench --locked -p rustmath-core --bench performance` ısınmanın ardından 21 örnekten minimum, medyan ve 95. yüzdelik süreleri CSV biçiminde nanosaniye olarak verir. Her örnek tekrarlı bir grubun işlem başına ortalamasıdır. Lean ölçümü teorem üretimini kapsar. Derleyici süresi ölçüme dahil değildir. Rosenbrock ölçümü analitik gradyanlı geri çağırım kullanır. [Ölçüm kodu](crates/rustmath-core/benches/performance.rs)

## Font, optimizasyon ve doğrulama

```sh
rustmath-cli --to svg --math-font "STIX Two Math" "x^2+1"
rustmath-cli --to lbfgs --var x=0 --bounds x=-5,5 --starts 12 --scale "(x^2-4)^2"
rustmath-cli --to de --bounds x=-5,5 --starts 48 "(x^2-4)^2"
rustmath-cli --to decimal --certified --digits 2 --rounding half-even "1.005+sin(1)/10^70"
rustmath-cli --to lean4-limit --wrt speed --point 2 "speed^2+1"
rustmath-cli --to lean4-definite --wrt x --point 0,2 "x^2"
rustmath-cli --to lean4-dsolve --ic "y(0)=1" "y' = y^2"
```

- `--math-font` SVG, PNG ve PDF için desteklenen aile adını veya OpenType MATH dosyasını alır. Rust tarafında `OpenTypeMathFont::from_family` veya `from_file` ve belge başına `SvgRenderCache::set_math_font` kullanın. Python editöründe `set_math_font(path)` ve `select_math_family(name)` bulunur. Qt mevcut Cambria tercihini korur.
- BFGS ve L-BFGS ilk noktayı korur. Ek noktalar için tüm değişkenlere sonlu sınırlar verin. `--scale` değişkenleri sınır genişliğine veya başlangıç büyüklüğüne, kısıtları başlangıç gradyanına göre ölçekler. Python için `minimize_json(..., starts=[[1.0], [2.0]], scale=True, workers=2)` ek başlangıç noktaları alır. Kalıntı ve çarpanlar özgün birimlerde, durma ölçütleri ölçekli birimlerdedir. `report.trials` her denemeyi, `converged_range` yakınsayan amaç değerlerinin aralığını verir. `de` yalnızca kutu sınırlarıyla çalışır. Popülasyon en az 4, varsayılan 48, nesil sayısı 150, tohum 42. Bu yöntemler küresel optimum garantisi vermez.
- Standart hesaplama varsayılandır. Rust ve WASM için `evaluate_decimal_certified`, Python için `evaluate_decimal(..., certified=True)` kullanılabilir. Tam sonuçlar dışında kapalı aralıklar dışa yuvarlanır. Üstel, logaritmik ve trigonometrik işlevlerde seri kalanları sınırlandırılır. İki uç aynı değere yuvarlanmazsa en fazla 256 ek basamak denenir. Desteklenmeyen ifadeler, çözülemeyen eşitlikler ve kaynak sınırları hata döndürür.
- `lean4-dsolve` skaler bir diferansiyel denklemi çözer; açık çözümün, türevlerinin ve her `--ic` değerinin problemi sağladığını ispatlar. Tanım koşulları `hypotheses` alanında döner. İspat, çözümün tekliğini veya çözüm ailesinin eksiksizliğini kapsamaz. Örtük çözümler, lineer sistemler ve Airy, Bessel gibi özel fonksiyonlar 2 çıkış koduyla reddedilir.
- `e^x` ve `--conditional` ile `tan` çevrilir. `1+x^2` gibi açıkça pozitif paydalar koşul gerektirmez.
- Lean ayrıca sinh, cosh ve son dalı koşulsuz olan basit parçalı karşılaştırmaları çevirebilir. Limitler süreklilikle, belirli integraller ilkel fonksiyonla ispatlanır. Bu iki komut tek değişken ve tam sayı noktaları kullanır. Her zaman `result.verified` alanına bakın. [Mathlib iş akışı](.github/workflows/mathlib.yml) elle veya ilgili PR değişikliklerinde çalışır.

## Lisans

[MIT Lisansı](LICENSE) ile lisanslanmıştır.

[STIX Two Math](https://github.com/google/fonts/tree/main/ofl/stixtwomath) · [SIL Open Font License 1.1](crates/rustmath-layout/assets/OFL.txt)
