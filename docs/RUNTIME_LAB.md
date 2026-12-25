# RustMath çalışma motoru ve doğruluk laboratuvarı

## 15. paket

`rustmath_universal::runtime::Program` tek gerçek değişkenli ifadeleri derler. Kullanıcı aynı programı farklı nokta dizilerinde tekrar kullanabilir. Sembolik çözücünün kesinlik ve tanım kümesi denetimleri korunur.

```rust
use rustmath_core::{limits::Cancel, mathlist_to_expr, parse_auto};
use rustmath_universal::runtime::{Budget, Program};

let tree = mathlist_to_expr(&parse_auto("(x+2)*(2+x)")).unwrap();
let plan = Program::compile(&tree, "x", 10000, Budget::default()).unwrap();
let values = plan.evaluate(&[1., 2., 1.], &Cancel::new()).unwrap();
assert_eq!(values, [9., 16., 9.]);
```

1. **İfade grafiği.** Alt ifadeler aynı düğümü paylaşır. Ara sonuçlar her noktada bir kez hesaplanır.
2. **Önbellek.** Tekrarlanan girdi noktaları çağrı boyunca kayan noktanın bitlerine göre saklanır. Artan ızgaralarda bu tablo kurulmaz. Farklı çağrıların bağlamları karışmaz.
3. **Eşitlik grafiği.** Sınıflar yapraklardan yukarı doğru oluşturulur. Toplama ve çarpmanın değişme özelliği, çift olumsuzlama, birim çarpan, bire bölme, pozitif sıfırı çıkarma ve kare biçimleri kullanılır. `x/x` ve `0*(1/x)` tanım kümesini kaybedecek şekilde indirgenmez.
4. **Maliyet seçimi.** Çıkarıcı ucuz temsilcileri seçer. İşlem ağırlıkları ile beklenen nokta sayısının çarpımı 32.768 veya üzerindeyse uygun aritmetik programlar JIT için değerlendirilir. Bu eşikler sezgiseldir.
5. **Paralellik.** `run_batch` ağır istekleri önce dağıtır, yanıtları girdi sırasına dizer. En fazla 32 işçi kullanır. Pahalı belirli integrallerde ana yöntem ve iki çözünürlüklü orta nokta denetimi eşzamanlı çalışabilir. WASM yolu sıralıdır.
6. **JIT.** `native-jit` özelliği x86-64 üzerinde toplama, çıkarma, çarpma, bölme, kare ve karekök için makine kodu üretir. Kod yalnızca önceden sınanmış tampon konumlarını kullanır. Diğer hedeflerde ve sinüs, kosinüs, üstel ve logaritma gibi işlemlerde DAG yürütülür. Kapsam dışı ifadeler için `Program` hata verir, integral denetimi klasik değerlendiriciye döner.
7. **Bütçe.** Varsayılan sınırlar 4.096 kaynak düğümü, 128 iç içe düzey, 8 MiB tahmini çalışma alanı ve çağrı başına 50 milyon ağırlıklı işlemdir. `Budget` tüm sürecin belleğini sınırlamaz. `Cancel` iptali ve çözücü zaman aşımı ayrıca uygulanır.
8. **Modüller.** Grafik, yerel kod, çalışma planı, belirli integral, laboratuvar referansları ve bellek ölçümü ayrı modüllerdedir.

## 16. paket

`generate_large.py` motorun çıktılarını okumadan 36 parametreli şablondan 100.000 benzersiz istek üretir. Referanslar kapalı formüller, SymPy, SciPy ve 50 basamaklı mpmath ile hesaplanır. Çözümler ve türevler birden fazla noktada, belirsiz integraller ortak sabit çıkarılarak, kökler sıra gözetilmeden denetlenir. Sayısal tolerans `1e-8 × (1 + |beklenen|)` değeridir. Bu ölçüm tüm ondalık basamakların ispatı veya genel matematik başarısı olarak yorumlanamaz.

| Alan | Sayı | Örnek aileler |
|---|---:|---|
| Cebir | 15.000 | Denklemler, kesirler, açılım |
| İntegraller | 20.000 | Polinom, salınımlı faz, ters sınırlar, ilkel fonksiyon |
| Türev ve limit | 10.000 | Zincir kuralı, giderilebilir tekillik |
| Diferansiyel denklemler | 10.000 | Birinci ve ikinci mertebeden başlangıç değerleri |
| Lineer cebir | 10.000 | 2×2 ve 3×3 determinantlar, tekil matris |
| Optimizasyon | 5.000 | İç ekstremumlar ve sınır çözümleri |
| İstatistik | 10.000 | Ortalama, varyans, medyan, normal dağılım |
| Özel fonksiyonlar | 10.000 | erf, erfc, log1p, normalpdf |
| Mühendislik | 10.000 | Basınç, sıcaklık, hız, uzunluk |

### Çalıştırma

Python ortamında `sympy`, `scipy` ve `mpmath` kurulu olmalıdır. Aşağıdaki PowerShell örneği depodan çalışır. Diğer sistemlerde aynı komutlar için geçici dizini ve çalıştırılabilir dosya adını uyarlayın.

```powershell
$x = 'D:/Temp_Test/RustMath_test/temp_test/test_x/rustmath_x/universal_x'
$env:CARGO_TARGET_DIR = "$x/cargo_x"
cargo test --locked -p rustmath-universal --features native-jit --test runtime
python -B crates/rustmath-universal/tests/generate_large.py "$x/sweep.jsonl"
& "$x/cargo_x/debug/lab.exe" --large "$x/sweep.jsonl" 6
& ./crates/rustmath-universal/measure.ps1 -OutputDir $x -LargeInput "$x/sweep.jsonl" -Jobs 6 -Runs 3
```

`lab` argümansız çalıştırıldığında mevcut 1.000 referansı korur. `lab dosya.jsonl 4` özel kümeyi dört işçiyle sınar. `--large` her kategori sayısını zorunlu kılar. `--smoke` ile üretilen 144 örneği özel küme olarak çalıştırın. JSON raporu statü, kanıt, yöntem, grup gecikmesi, başarısız örnekler ve tepe tahsis ölçümlerini içerir. En fazla 1.000 ayrıntı saklanır. `engine_probe` 32.768 ayrı noktada taşınabilir ve seçilen sıcak yolu kontrol eder, bu süreler asıl kıyaslamaya dahil edilmez.

İsteğe bağlı `python tests/compare_cas.py wolfram <lab-yolu>` veya `python tests/compare_cas.py maple <lab-yolu>` komutlarını `crates/rustmath-universal` içinde çalıştırın. Yerel Wolfram çekirdeği veya Maple komut satırı ve çalışır lisans gerekir. Her biri dokuz alanda toplam 45 sabit kontrol üretir. Kullanıcının serbest metni harici motora aktarılmaz.

### Örnek ölçüm

Windows x86-64 üzerinde 25 Aralık 2026 tarihli üç debug koşusunda altı işçiyle 100.000 sorunun tamamı eşleşti. Ortanca koşu 17,948 saniye sürdü. Soru başına ortanca 225,7 µs, p95 4,7913 ms, gözlenen tepe çalışma kümesi 21,36 MiB oldu. Ayrı tek ifade denemesinde 32.768 noktanın değerlendirilmesi DAG ile 4,94 ms, yerel JIT ile 2,91 ms sürdü. Derleme maliyeti ayrıca raporlanır. Sonuçlar makine yüküne ve ifade tipine bağlıdır.
