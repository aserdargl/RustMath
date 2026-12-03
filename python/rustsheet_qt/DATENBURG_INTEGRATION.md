# RustSheet — Datenburg Entegrasyon Rehberi

**RustSheet**, Datenburg için saf **Rust** ile geliştirilmiş; Excel formül motoru, canlı grafik stüdyosu ve **RustMech** tarzı 3 panelli **Deney Matrisi (DoE / LHS / Taguchi / CCD / Box-Behnken)** sekmesine sahip masaüstü hesap tablosudur.

## 1. Derleme ve Bağımsız Çalıştırma

```powershell
cd D:\MySoftware\RustMath

# Testleri çalıştır
cargo test -p rustsheet-core

# Masaüstü uygulamasını başlat
cargo run -p rustsheet-app

# Release ikili (Datenburg'dan hızlı açılış için)
cargo build -p rustsheet-app --release
```

## 2. Datenburg (PyQt6 / pandas) İçinden Çağırma

```python
import sys
sys.path.insert(0, r"D:\MySoftware\RustMath\python")

from rustsheet_qt import open_in_rustsheet

# Mevcut bir DataFrame'i birimleri ve X/Y/Z eksen rolleriyle RustSheet'te aç
result = open_in_rustsheet(
    frame=df,
    name="Basma Deneyi",
    units={"Strain": "%", "Stress": "MPa"},
    axes={"Strain": "X", "Stress": "Y"},
)

# Kullanıcı "Datenburg'a Gönder" dediğinde güncellenmiş DataFrame + meta döner
if result is not None:
    edited_df, column_meta = result
```

## 3. Öne Çıkan Özellikler

* **Excel Formül Motoru (`rustsheet-core`)**: Türkçe & İngilizce fonksiyon desteği (`TOPLA`/`SUM`, `FARK`/`DIFF`, `YÜZDE_FARK`/`PERCENT_DIFF`, `ORTALAMA`/`AVERAGE`, `MİN`/`MIN`, `MAK`/`MAX`, `STDSAPMA`/`STDEV`, `EĞER`/`IF`, `EĞERHATA`/`IFERROR`, `ETOPLA`/`SUMIF`, `EĞERSAY`/`COUNTIF`, `EĞİM`/`SLOPE`, `R2`, `TRAPZ`/`İNTEGRAL`, `DÜŞEYARA`/`VLOOKUP`), döngü algılama (`#CYCLE!`), göreli/mutlak (`$A$1`) doldurma, geri al/yinele ve Excel TSV pano uyumluluğu.
* **Canlı Grafik Stüdyosu**: Çizgi, XY Saçılım, Sütun, Alan ve Histogram grafikleri; doğrusal/2. derece/3. derece polinom regresyon (`R²` + denklem etiketi), hareketli ortalama, pan/zoom, nokta yakalama (snap crosshair) ve **SVG dışa aktarım**.
* **RustMech Tarzı Deney Matrisi (DoE) Sekmesi**:
  * Sol panel: Gruplanmış parametreler, `Değişken ✓` kutuları, sabit değerler ve çıktı/yanıt sütunları.
  * Orta panel: `DoE (Tam Faktöriyel)`, `LHS (Latin Hypercube)`, `Taguchi L4/L8/L9`, `CCD`, `Box-Behnken`, `Min/Maks` veya `Değer Listesi` (`0,5; 1,25`), `Rename` adlandırma kuralı, tekrar & karıştırma.
  * Sağ panel: Canlı deney matrisi önizlemesi, 2D tasarım uzayı (Design Space) saçılım önizlemesi, tek tıkla **Excel sayfasına otomatik özet formülleriyle (`ORTALAMA/STDSAPMA/FARK`) aktarım** ve CSV/TSV dışa aktarım.
