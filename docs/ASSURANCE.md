# Güvence raporu ve yöntem seçimi

Komutlar `rustmath_universal::solve`, `solve_json` ve `universal` üzerinden kullanılabilir. Mevcut isteklerin otomatik yöntemleri korunur. Her `Answer` içinde `assurance` bulunur.

## 17. paket

1. Skaler sonuçlar bağımsız binary64 hesabıyla, polinom türevleri ve ilkel fonksiyonlar katsayılarla karşılaştırılır. `diff(x^3,x)` örneğinde `checks` alanına bakın.
2. `enclose(x-x,x:-2:2,8)` en geniş boyutu bölerek 8 kutuya kadar ilerler. Her kutuda dışa yuvarlanan doğal aralığı, türev tanımlıysa merkezli ortalama değer aralığıyla kesiştirir. `enclose(x*y,x:1:2;y:-1:1,16)` çok değişkenli örnektir. Girdiler ve sabitler binary64 değerleridir. Dört işlem, desteklenen tam sayı üsleri ve karekök için 1–256 kutu seçilebilir. Kutup içeren bir kutu atlanmaz.
3. `certified(sqrt(2)*10^30,10)` için `working_digits` gerçek aralık denemelerini gösterir. Ek basamak sayıları 16, 32, 64, 128 ve 256'dır. Kesin kesirlerde listenin boş olması normaldir.
4. `simplify((x^2-1)/(x-1))` özgün payda koşulunu `conditions` içinde tutar. Rasyonel denklemlerde iç içe bölmelerin yasakladığı kökler de elenir.
5. `audit(roots,(x^2-1)/(x-1)=0,x,1)` fazladan 1 ve eksik −1 bildirir. Liste ayıracı `;`, boş küme `empty`. `complete` yalnızca denetlenebilen örneklerde doludur. Sturm sayımı ve özgün denklem kalanı kullanılır. Yaklaşık konum toleransı `1e-9 * max(1, |x|, |y|)`, mutlak kalan sınırı `1e-8`. Yakın köklerde sayısal eşleştirme kesinlik garantisi vermez.
6. `10^20+1-10^20` için `warnings` hassasiyet kaybını, `10^400` binary64 aralığının aşıldığını gösterir. Tam sonuç metni korunur.
7. `audit(x/x,1,x)` sıfırda tanım kümesi farkı bulur. `regression` alanı yeniden çalıştırılabilir girdiyi, değişkeni, noktayı ve iki kesin değeri içerir. `Regression::passes` düzeltilmiş ifadeyi kaydedilen noktada sınar. Tanımsız değer `null` olur. Arama 0, −1, 1, …, −32, 32 sırasını izler. Tanık bulunamazsa eşitlik iddiası üretilmez.
8. `level` sonuçtaki kanıt türünü özetler. `Exact` kesin hesap, `Certified` sertifikalı sonuç, `Verified` ek denetimli sembolik sonuç, `Numerical` sayısal sonuç, `Heuristic` örnekleme veya ek denetimsiz sembolik sonuç, `Unknown` yetersiz güvencedir. `Proven` harici ispat doğrulaması için ayrılmıştır. Lean kodu üretimi tek başına bu düzeyi vermez. `status` ve `complete` ayrı okunur.

## 18. paket

1. `smart(x^2=4)` sınıfı `assurance.plan.class` içinde verir. Gerçel tek değişkenli polinom ve rasyonel denklemleri dereceye göre ayırır.
2. `smart(1/3)` için `candidates` yerleşik hesap ve sertifikalı ondalık yollarını içerir.
3. `smart(x^2=4,fast,10,200000,5000)` daha az çalışma alanı tahmin edilen yöntemi öne alır. `balanced` yapı ve başarı geçmişini kullanır.
4. `smart(x^2=2)` rasyonel sertifika alınamazsa Sturm yöntemine geçer. `attempts` her denemenin durumunu ve gerekçesini kaydeder.
5. `smart((x^2-2)/(x-1)=0)` kesin polinom işlemlerini sayısal kök yaklaşımı ve özgün denklem denetimiyle birleştirir.
6. `smart((x^2-2)*(x-3)=0)` aralarında asal iki çarpanı ayrı çözer, kökleri sıralayıp tüm denkleme karşı denetler.
7. Geçmiş uygulamanın tuttuğu `Planner` nesnesine aittir. Başarı ve başarısızlık sayıları Serde ile saklanabilir. Tekil `smart` komutları geçmiş paylaşmaz.

```rust
use rustmath_universal::strategy::{Planner, Policy};
let mut planner = Planner::default();
let first = planner.solve("x^2=2", Policy::default());
let next = planner.solve("x^2=3", Policy::default());
```

8. `smart(sqrt(2),strict,32,1048576,2000)` sırasıyla hedef, ondalık basamak, tahmini çalışma alanı (bayt) ve süre (ms) alır. `strict` yalnızca kesin veya sertifikalı sonuçları kabul eder. Varsayılanlar `balanced`, 20, 64 MiB ve 5000 ms. Bellek tahmini yöntemleri eler, işlem belleğine sabit tavan koymaz. Süre yerel platformlarda işbirlikçi olup dış çağrının sınırını aşamaz. WASM'da duvar saati sınırı uygulanmaz.

Özel alternatifler skaler hesaplar ile sınırlı dereceli, tek ASCII değişkenli, tam sayı katsayılı veya kesirli denklemlere odaklanır. Diğer sınıflar yerleşik yöntemi kullanır. `smart` içinde `smart` ve `explain` kabul edilmez.
