# RustMath Studio

Saf **Rust** ile yazılmış; Microsoft Word kolaylığında imleç tabanlı WYSIWYG matematik editörü, **bilgisayar dillerine anlık kod çevirici**, başka programların üzerinde çalışan **Mini Yüzen Mod**, **CLI aracı**, yerleşik **CAS** motoru ve etkileşimli **2D grafik çizici**.

## Mimari (4 Modüler Crate)

* **`crates/rustmath-core`** — UI-bağımsız (headless) çekirdek:
  * Yapısal AST: kesir, binom, kök / n. kök, üs/alt indis, büyük operatörler (`∫`, `∬`, `∭`, `∮`, `∑`, `∏`, `lim`), otomatik büyüyen parantezler, dinamik `R×C` matrisler & determinant & parçalı fonksiyon (`cases`), aksanlar, stiller.
  * **Word-benzeri düzenleme**: Boş kutu (`□`) üzerine yazınca otomatik silinir; matris içinde `Tab` / `Shift+Tab` hücreler arasında gezer; `/` önceki terimi paya alıp paydaya geçer; `^` / `_` indis açar; `\` ile 140+ LaTeX komutu aranır.
  * **Bilgisayar Dillerine Çevirici (`codegen.rs`)**: Herhangi bir cebirsel ifade, belirli integral, toplam/çarpım serisi, matris veya parçalı fonksiyonu şu dillerde hazır koda dönüştürür:
    * **Rust (`f64`)**, **Python (NumPy/SciPy)**, **Python (SymPy)**, **C / C++ (`<cmath>`)**, **MATLAB / Octave**, **JavaScript / TypeScript**, **Excel Formülü**, **Wolfram / Mathematica**, **Microsoft Word (MathML)**, **LaTeX**, **Typst**, **AsciiMath**.
  * **CAS Motoru**: Canlı sayısal hesaplama, Simpson kuralı ile belirli integral, sembolik sadeleştirme, sembolik türev (`d/dx`), Newton-Raphson kök bulma, matris determinantı.
* **`crates/rustmath-layout`** — TeX esinli 2D yerleşim motoru, piksel hassasiyetinde `hit_test(x, y) -> Cursor` ve bağımsız **SVG** üretici.
* **`crates/rustmath-app`** — Native masaüstü WYSIWYG uygulaması (`eframe` / `egui`):
  * **Başka Programlarda Kullanım**: `📌 Üstte` + `⚡ Mini Mod` ile Word, VS Code, MATLAB, Excel, Notion veya tarayıcı üzerinde sabit kalan yüzen denklem çubuğu. Hedef formatı seçip **`Ctrl+Enter`** (veya **Oto-Kopyala**) ile tek hamlede panoya aktarın ve hedef programda `Ctrl+V` yapın.
  * **Word-tarzı `⊞ Matris` 6×6 ızgara seçici** + hazır integral/toplam/limit/türev şablonları.
* **`crates/rustmath-cli`** — Başka programlar, editör eklentileri ve script'ler için komut satırı dönüştürücü/hesaplayıcı.

## Çalıştırma ve Örnekler

```powershell
# Tüm testleri çalıştır
cargo test --workspace

# Masaüstü WYSIWYG editörü başlat
cargo run -p rustmath-app

# CLI ile dış programlardan formül çevirme
cargo run -p rustmath-cli -- --to rust "\frac{\sin(x) + x^2}{2}"
cargo run -p rustmath-cli -- --to python "\int_{0}^{3} x^2 dx"
cargo run -p rustmath-cli -- --to matlab "\begin{pmatrix} 1 & 2 \\ 3 & 4 \end{pmatrix}"
cargo run -p rustmath-cli -- --to word "\frac{-b \pm \sqrt{b^2 - 4ac}}{2a}"
cargo run -p rustmath-cli -- --to eval --var x=3 "x^2 + 2x + 1"
```
