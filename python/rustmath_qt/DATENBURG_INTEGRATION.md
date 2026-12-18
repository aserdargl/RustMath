# Datenburg Entegrasyon Rehberi (`RustMathFormulaEditor`)

Bu paket RustMath formüllerini yerel Qt bileşenleriyle düzenler.

## 1. `rustmath_py` Native Eklentisini Datenburg `.venv` Ortamına Derleme

Datenburg'un mevcut `maturin` ve Visual Studio MSVC ortamıyla tek komutla derlenip kurulur:

```powershell
cd D:\MySoftware\MathSheet\RustMath
D:\MySoftware\Datenburg\.venv\Scripts\maturin.exe develop --release --manifest-path crates\rustmath-py\Cargo.toml
```

*(MSVC ortam değişkenleri açık değilse `vcvars64.bat` ile — Datenburg'un `tools/rebuild_rust_accel.ps1` akışıyla birebir uyumludur.)*

## 2. PyQt6 Widget'ını Bağımsız Test Etme

```powershell
$env:PYTHONPATH = "D:\MySoftware\MathSheet\RustMath\python"
D:\MySoftware\Datenburg\.venv\Scripts\python.exe D:\MySoftware\MathSheet\RustMath\python\rustmath_qt\demo_qt.py
```

## Uyumluluk Özeti
* **Datenburg `FormulaEngine` Çift Yönlü Destek:**
  * `array([[...]])`, `det(array([[...]]))`, `norm(array([[...]]))`
  * `piecewise(cond1, val1, cond2, val2, default)`
  * `integral(expr, x, a, b)` & `integral(expr, x)`
  * `sum(expr, n, 1, 10)` & `prod(expr, i, 1, n)`
  * `**`, `sqrt(...)`, `ln(...)`, `log10(...)`, `abs(...)`, `pi`, `e`, alt indisli değişkenler (`F_max`, `sigma_x`)
* **Semantik Vurgulama & Tamamlama:** `setKnownAliases(...)` ve `setFormulaCompletions(...)` doğrudan desteklenir.
* **Şablon Uyumluluğu:** `insertTemplate(...)` içindeki `#@`, `#?`, `#0` yer tutucuları otomatik olarak düzenlenebilir `□` kutularına çevrilir.
