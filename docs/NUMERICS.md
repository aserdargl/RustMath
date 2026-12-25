# 11. ve 12. paketler · Sayısal hesaplama ve küresel optimizasyon

Komutları `rustmath_universal::solve` ile veya `{"input":"numeric(reverse,x^2,x:3)"}` biçiminde çalıştırın. Açık görev gönderirseniz `task` değeri `numerics` veya `global_search`, `input` ise dış parantezlerin içeriğidir. `components` satırlarında sayılar metin olarak saklanır. `status`, `evidence` ve varsa `estimated_error` alanlarını birlikte değerlendirin.

## 11. paket

| Yöntem | Komut | Sonuç |
|---|---|---|
| Büyük kompleks sayılar | `numeric(complex,div,1,1,3,0,80)` | (1+i)/3 için [gerçek, sanal] bileşenlerinin önce tam kesirleri, sonra 80 ondalık basamaklı gösterimi. `add`, `sub`, `mul`, `div` kabul edilir. Girdi tam sayı, kesir veya ondalık metin olabilir. Çıktı 1–2048 basamakta, eşit uzaklıkta sıfırdan uzağa yuvarlanır. `BigComplex` Rust API’si büyük rasyonel bileşenler kullanır. |
| Aralık ve hata | `numeric(bounds,x^2+1/3,x:-2:1)` | Alt ve üst sınır, orta nokta ve tüm aralığı örten mutlak hata. |
| Otomatik türev | `numeric(reverse,x*x*y+sin(y)/x,x:2;y:0)` | Fonksiyon ve değişken sırasıyla kısmi türevler. `forward` her giriş yönünde teğetleri, `reverse` çıkıştan girişlere eşlenik türevleri yayar. |
| Seyrek sistem | `numeric(cg,2,0:0:4;0:1:1;1:0:1;1:1:3,6;7)` | Sıfır tabanlı satır:sütun:değer üçlüleri ve sağ taraf. Tekrarlanan girişler toplanır. İlk satır çözüm, ikincisi yeniden hesaplanan artık normu ve adım sayısı. Jacobi önkoşullu CG simetrik pozitif tanımlı sistemler, `bicgstab` genel sistemler içindir. |
| Büyük özdeğer | `numeric(lanczos,2,0:0:2;0:1:1;1:0:1;1:1:2,2)` | Simetrik matriste en büyük cebirsel Ritz değeri, artık normu ve ikinci satırda vektör. En çok 128 Krylov adımı. Küçük artık bulunan çiftin doğruluğunu destekler. Başlangıç vektörüne dik bir özuzay atlanabilir. |
| Paralel CPU ve SIMD | `numeric(matvec,1;2;3;4,1;2,2)` | Satır sıralı matris, vektör ve 1–32 işçi. Uygun x86-64 donanımında AVX, diğerlerinde taşınabilir döngü, WASM'da tek işçi. |
| GPU | `numeric(matvec,1;2;3;4,1;2,gpu)` | Windows x64, NVIDIA CUDA sürücüsü ve PTX 7.0 / SM 7.5 uyumlu donanım gerekir. İlk aygıtta FP64 çarpım yapar. GPU kullanılamazsa hata verir. Bağlam kurma ve aktarım maliyeti küçük matrislerde baskın olabilir. |
| Kararlılık | `numeric(stability,4;1;1;3,6;7)` | Kare matris için iteratif iyileştirme, sonsuz normda koşul sayısı, artık ve bağıl geri hata. Üst sınır 64 satır. |

`rustmath_universal::numerics` altında `Sparse`, `matvec` ve `gpu_matvec` doğrudan dizilerle çalışır. Büyük veriler için metin komutlarının 4096 bayt sınırını aşmadan bu API'leri kullanın. Seyrek matris tam boyutlu yoğun matrise dönüştürülmez.

## 12. paket

Kutular `x:alt:üst;y:alt:üst` biçimindedir. En fazla 16 tek harfli değişken kullanılabilir. Aralık işlemleri, otomatik türev ve sezgisel arama için sayılar ikili 64 bit kayan nokta değerleridir. Aralık garantisi bu giriş değerlerine göredir. Kesin rasyonel sabitleri ifade içinde `1/3` gibi yazın. Aralıkta dört işlem, −64 ile 64 arasında tam sayı kuvvetleri ve tanımlı karekök desteklenir. Kutu bir kutup içeriyorsa işlem reddedilir. Türev ve sezgisel arama ayrıca sin, cos, exp, ln kabul eder.

1. `global(bound,(x^2-2)^2,x:-3:3,0.000001,1000)` en küçük alt sınırlı kutudan başlayarak dallanır. Son iki argüman mutlak tolerans ve bölme bütçesidir (en çok 50.000). İlk satır uygun aday, ikinci satır [alt sınır, üst sınır, fark] verir. Fark hedefi tutmazsa sonuç kısmi olabilir.
2. `global(newton,x^2-2,x:1:2)` ve `global(krawczyk,x^2+y-3;x-y,x:1.2:1.4;y:1.2:1.4)` tek kök doğrulaması yapar. Görüntü kutunun kesin içinde kalmalıdır. Krawczyk için daralma da aranır. Başarısızlık kök olmadığı anlamına gelmez.
3. `global(mixed,(x-1.8)^2+(y-0.5)^2,x:0:4;y:0:1,x,x+y-2.75,0.00001,500)` komutunda x tamsayı, y süreklidir. Tamsayı adlarını ve her biri ≤ 0 olması gereken kısıt ifadelerini kendi alanlarında noktalı virgülle ayırın. Boş alan için `-` kullanın. Uygunluk dışa yuvarlanmış üst sınırla denetlendiğinden sınırdaki bazı adaylar elenebilir.
4. `global(lp,-3*x-2*y,x;y,x>=0;y>=0;x+y<=4;x<=2)` ve `global(qp,x^2+y^2,x;y,x+y=1)` küçük doğrusal ve dışbükey kuadratik programlar içindir. En çok 6 değişken, 14 doğrusal kısıt, tam sayı ve kesir katsayıları. Aktif kümeler taranır. Sonuçta tam kesirlerle KKT koşulları ve Hessian denetimi bulunur. Tekil veya sınırsız problemlerde sertifika bulunamayabilir.
5. `global(pareto,x^2;(x-1)^2,x:-1:2,12)` iki amacı küçültür. Son argüman eksen başına bölüm sayısıdır. En fazla 100.000 noktalı ızgarada baskılanmayan [amaç₁, amaç₂, koordinatlar…] satırlarını verir.
6. `global(de,(x-1)^2+(y+2)^2,x:-5:5;y:-5:5,2000,12)` ve aynı imzalı `cmaes` sırasıyla diferansiyel evrim ve Cholesky tabanlı tam kovaryans uyarlaması kullanır. Son iki argüman değerlendirme bütçesi (12–100.000) ve tohumdur.
7. `global(bayes,(x-0.37)^2,x:0:1,24,7)` Gauss süreci, sabit kare üstel çekirdek ve alt güven sınırıyla aday seçer. 12–96 değerlendirme kabul eder. Bu üç sezgisel yöntem en iyi örneği `Sampled` olarak bildirir.
8. `bound` ve `mixed` sonuçlarında fark toleransı sağlanırsa `components[2][0]` alanından JSON sertifikasını alın. `numerics::verify_minimum` özgün komutla kutu bölümünü yeniden kurar, her yaprağı ve uygun adayı kontrol eder. Bu mutlak tolerans garantisidir. Tek bir minimizer veya kesin sembolik değer anlamına gelmez.

```rust
use rustmath_universal::{solve, numerics::verify_minimum, Evidence, Status};
let s = "global(bound,(x^2-2)^2,x:-3:3,0.000001,1000)";
let a = solve(s);
assert_eq!(a.status, Status::Solved);
assert_eq!(a.evidence, Evidence::Certified);
assert!(verify_minimum(s, &a.components[2][0]));
```

Testler için `cargo test --locked -p rustmath-universal --test package_eleven --test package_twelve` çalıştırın. CUDA karşılaştırmasını etkinleştirmek için `RUSTMATH_TEST_CUDA=1` ayarlayın.
