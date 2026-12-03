# Datenburg Entegrasyon Rehberi (`RustMathFormulaEditor`)

Bu paket, Datenburg'daki WebView2 + MathLive tabanlı `ui/math_formula_web_editor.py` bileşeninin yerine **sıfır WebView maliyetiyle** geçebilen, birebir aynı PyQt6 sinyal/metot arayüzüne sahip yerel Rust + `QPainter` matematik editörüdür.

## 1. `rustmath_py` Native Eklentisini Datenburg `.venv` Ortamına Derleme

Datenburg'un mevcut `maturin` ve Visual Studio MSVC ortamıyla tek komutla derlenip kurulur:

```powershell
cd D:\MySoftware\RustMath
D:\MySoftware\Datenburg\.venv\Scripts\maturin.exe develop --release --manifest-path crates\rustmath-py\Cargo.toml
```

*(MSVC ortam değişkenleri açık değilse `vcvars64.bat` ile — Datenburg'un `tools/rebuild_rust_accel.ps1` akışıyla birebir uyumludur.)*

## 2. PyQt6 Widget'ını Bağımsız Test Etme

```powershell
$env:PYTHONPATH = "D:\MySoftware\RustMath\python"
D:\MySoftware\Datenburg\.venv\Scripts\python.exe D:\MySoftware\RustMath\python\rustmath_qt\demo_qt.py
```

## 3. Datenburg'a Güvenli Özellik Bayrağıyla Bağlama (3 Satır)

`D:\MySoftware\Datenburg\ui\math_formula_web_editor_factory.py` dosyasında:

```python
import os

def create_math_formula_web_editor(parent=None, **kwargs):
    if os.environ.get("DATENBURG_MATH_EDITOR", "").lower() == "rust":
        from rustmath_qt import RustMathFormulaEditor
        return RustMathFormulaEditor(parent=parent, **kwargs)
    ...
```

Ardından Datenburg'u `DATENBURG_MATH_EDITOR=rust` ile başlatarak MathLive ve RustMath'i yan yana (A/B) güvenle test edebilirsiniz.

## Uyumluluk Özeti
* **Datenburg `FormulaEngine` Çift Yönlü Destek:**
  * `array([[...]])`, `det(array([[...]]))`, `norm(array([[...]]))`
  * `piecewise(cond1, val1, cond2, val2, default)`
  * `integral(expr, x, a, b)` & `integral(expr, x)`
  * `sum(expr, n, 1, 10)` & `prod(expr, i, 1, n)`
  * `**`, `sqrt(...)`, `ln(...)`, `log10(...)`, `abs(...)`, `pi`, `e`, alt indisli değişkenler (`F_max`, `sigma_x`)
* **Semantik Vurgulama & Tamamlama:** `setKnownAliases(...)` ve `setFormulaCompletions(...)` doğrudan desteklenir.
* **MathLive Şablon Uyumluluğu:** `insertTemplate(...)` içindeki `#@`, `#?`, `#0` yer tutucuları otomatik olarak düzenlenebilir `□` kutularına çevrilir.
