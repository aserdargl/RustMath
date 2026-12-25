# 14. paket · İspat ve açıklama

Komutları `rustmath_universal::solve` ile veya JSON `input` alanında çalıştırın. `trace` işlem adımlarını, `conditions` geçerlilik koşullarını, `evidence` kanıt düzeyini taşır. Komutlar ve sınırları aşağıda verilmiştir.

| İşlem | Örnek | Çıktı |
|---|---|---|
| 1. Türetim | `explain(diff(x^3+2*x,x))`, `proof(derive,(x^2-1)/(x-1)=0,x)` | `explain` tek bir çözücü komutunun girişini, yöntem adımlarını, koşullarını ve sonucunu gösterir. Uygun polinom türev ve integrallerinde terim bazında kuvvet kuralını, denklemlerde payda ve kök kontrollerini ekler. Bazı yöntemlerde yalnız işlem özeti vardır. |
| 2. Doğrulama | `proof(verify,x^2=9,x,-3;3)` | Adayları özgün denklemde tam kesirlerle değerlendirir. Tekrarlı çarpanları böler ve kalan polinomda başka gerçek kök olmadığını Sturm ile doğrular. Eksik veya fazladan aday reddedilir. Boş liste için `empty` kullanın. |
| 3. Lean 4 | `proof(lean,x^2-5*x+6=0,x)` | Gerçek sayılarda denklem ve kök kümesinin eşdeğerliği için Mathlib teoremi üretir. Tamamen rasyonel doğrusal çarpanlara ayrılan, sabit paydalı polinomlar desteklenir. Üretilen kaynak `Symbolic` döner. Canlı Lean doğrulaması ayrı çalışır. |
| 4. Alternatifler | `proof(alternatives,x^2-6*x+8=0,x)` | Gerçek rasyonel köklü ikinci derece denklemde kareye tamamlama, diskriminant ve çarpanlara ayırma adımları. |
| 5. Karşı örnek | `proof(counterexample,x^2=x,x,positive)` | Tanımlı ve varsayımlara uyan −128…128 tamsayılarında bir tanık arar. [Tanık, sol, sağ] satırı döner. Özdeşlik yalnız pay polinomu sıfırsa bildirilir. |
| 6. Tanım kümesi | `proof(domain,(x^2-1)/((x-1)*(x+2)),x)` | Özgün bölenler saklanır. x=1 giderilebilir boşluk, x=−2 kutuptur. İrrasyonel dışlamalar `RootOf` biçiminde listelenebilir. |
| 7. Varsayımlar | `proof(assume,sqrt(x^2),x,negative)`, `proof(derive,x^2=4,x,positive;even)` | `real`, `positive`, `negative`, `nonnegative`, `nonzero`, `integer`, `even`, `odd` birlikte kullanılabilir. Çelişkili koşullar reddedilir. |
| 8. Sertifika | `proof(certificate,(x^2-4)/(x-2)=0,x)` | `components[0]` çözümleri, `components[1][0]` JSON sertifikasını içerir. Denetleyici denklemi ve varsayımları çağırandan ayrıca alır. |

Tek değişkenli rasyonel ifadelerde tam sayı ve kesir sabitleri kullanın. Polinom derecesi en çok 24, doğrudan kuvvetler 1–16 arasındadır. Sonlu rasyonel çözüm listesi çıkarılamazsa türetim tamamlanmayabilir. Örneğin `x^2=2` için normal çözücüyü veya `rootof` komutunu kullanın. Tamsayı filtreli tanım kümesi analizinde sınıflandırılamayan cebirsel kökler desteklenmez.

```rust
use rustmath_universal::{solve, proof::verify_certificate, Status};
let src = "(x^2-4)/(x-2)=0";
let a = solve(&format!("proof(certificate,{src},x)"));
assert_eq!(a.status, Status::Solved);
assert!(verify_certificate(src, "x", "real", &a.components[1][0]));
```

## 13. paket · İstatistik ve veri bilimi

`science` komutlarında satırları noktalı virgülle, aynı satırdaki değerleri iki noktayla ayırın. `components` sayısal sonuçları metin olarak taşır. Sütun anlamları `trace` içindedir. Örnekleme tohumları işaretsiz 64 bit tamsayılardır.

1. **Bayes istatistiği.** `science(beta,1,1,7,8)` önsel α, β, başarı sayısı ve deneme sayısıyla sonsal Beta parametrelerini, ortalamayı ve varyansı döndürür. `science(mcmc,-(x-2)^2/2,0,1.5,500,12000,17)` tek değişkenli sonlu log yoğunluk, başlangıç, normal teklif ölçeği, ısınma, örnek sayısı ve tohum alır. Metropolis zincirinin ortalaması, örnek varyansı, kabul oranı, %2,5 ve %97,5 nicelikleri ve blok ortalamalarından standart hata döner. Tek zincir yakınsama garantisi vermez.
2. **Zaman serileri.** `science(arima,1;3;5;7;9;11;13,0,1,0,2)` veri, p, d, q ve tahmin ufku alır. p ≤ 6, d ≤ 2, q ≤ 4, ufuk ≤ 256. Sabit terim farkı alınmış seriye aittir. Koşullu kareler toplamı, sıfır başlangıç hataları ve gelecekte sıfır yenilik kullanılır. Durağanlık veya tersinirlik zorlanmaz. `science(kalman,2;?;4,0,1,0,1)` skaler rastgele yürüyüş için ilk durum, ilk varyans, süreç ve gözlem varyansını alır. `?` eksik gözlemdir.
3. **Çok değişkenli istatistik.** `science(pca,1:2;2:4;3:6)` merkezlenmiş veriye SVD uygular. İlk satır ortalamalar, sonraki satırlar örnek kovaryansı özdeğeri, açıklanan varyans oranı ve bileşen yönüdür.
4. **Sağkalım.** `science(survival,2:1;1:0;1:1;3:1)` satırları zaman ve olay göstergesi olarak okur. 0 sağdan sansürü, 1 olayı gösterir. Aynı zamanda olaylar önce sayılır. Kaplan–Meier tahmini, Greenwood standart hatası ve Nelson–Aalen birikimli tehlikesi hesaplanır.
5. **Deney tasarımı.** `science(doe,ccd,3,2,47)` yüz merkezli bileşik tasarım, `factorial` iki seviyeli tam faktöriyel tasarım üretir. Argümanlar faktör sayısı, merkez tekrarı ve tohumdur. Çıktı rastgele sırada kodlanmış faktör değerleridir.
6. **Örnekleme.** `science(lhs,x+y,x:0:1;y:0:1,64,1)` Latin hiperküp, `mc` bağımsız Monte Carlo örnekleri üretir. Dağılımlar bağımsız ve düzgündür. İlk satır ortalama, örnek varyansı ve yalnız MC için standart hata içerir. Ardından her örneğin koordinatları ve fonksiyon değeri gelir.
7. **Regresyon.** `science(ridge,0;1;2;3,1;3;5;7,5)` SVD ile çoklu doğrusal regresyon uygular. Son argüman ceza katsayısıdır. Sabit terim cezalandırılmaz. `science(fit,a*exp(b*x),0;1;2;3,2;4;8;16,a:1;b:0.4)` Levenberg–Marquardt ile yerel parametrik uyum sağlar. Çıktı parametreler, RMSE ve tanımlıysa R², ardından tahminlerdir.
8. **Belirsizlik ve duyarlılık.** `science(delta,x*y,x:2;y:3,1:0.5;0.5:4)` ortalamalar ve kovaryans matrisi alır. Birinci derece delta yöntemiyle merkez değeri, standart belirsizliği ve varyansı hesaplar. Ardından ters otomatik türevle duyarlılıklar ve işaretli varyans katkıları gelir. Güçlü doğrusal olmayan etkiler veya sıfır gradyan için bu yaklaşım yetersiz kalabilir.

## Denetim

`cargo test --locked -p rustmath-universal --test package_fourteen --test package_thirteen` iki paketi sınar. `RUSTMATH_TEST_LEAN_PROJECT` ortam değişkeni Mathlib kurulu Lake proje dizinine ayarlandığında `lean` testi ayrıca 12 teoremi `lake env lean --stdin` ile doğrular.
