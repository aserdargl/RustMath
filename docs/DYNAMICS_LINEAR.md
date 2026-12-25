# İleri diferansiyel denklemler ve lineer cebir

Örnekler `rustmath_universal::solve`, `solve_json` ve `universal` ile çalışır. Python ve WASM bağlayıcılarında `solve_universal_json` kullanılabilir. Sayısal satırlar `components` içinde metin olarak saklanır. `status`, `evidence` ve `assurance` alanlarını sonuçla birlikte okuyun.

## 21. paket · Dinamik sistemler

| İşlem | Örnek | Girdi ve çıktı |
|---|---|---|
| 1. Doğrusal olmayan sistemler | `dynamics(flow,x,2*y+3*x^2,1,0)` | x′=ax, y′=by+P(x) biçiminde P derecesi en çok 16. Rezonansta t çarpanı eklenir. Örneğin sonucu x=exp(t), y=3t exp(2t). Başlangıç zamanı sıfır. |
| 2. Lie simetrisi | `dynamics(lie,scale,u^2)`, `dynamics(lie,translate,u+1,1)` | Sırasıyla y′=F(y/x) ve y′=F(y−mx) verilir. F, u cinsinden en çok sekizinci derece polinomdur. Ölçekleme ve öteleme üreteçleri denklemi ayrılabilir biçime getirir. Sabit u çözümleri ayrı gösterilir. |
| 3. Yüksek indis | `dae_system(v;w;z,x-t^3,0,1,x=0;v=0;w=0,z=1,8,high)` | Düzenli yarı açık Hessenberg sisteminde her kısıta en çok altı toplam türev uygulanır. Örnekte indis 4, x=t³ ve z=6 bulunur. `project,high` ile başlangıç projeksiyonu açıkça seçilir. Ağ farkı bir hata tahminidir ve durum `Partial` kalır. |
| 4. Değişken gecikme | `dynamics(delay,u+v,1,1;2+t,2,32)` | Sırayla sağ taraf, t≤0 geçmişi, 1–4 gecikme, bitiş zamanı ve adım sayısı. u,v,w,z gecikmiş x değerleridir. Gecikmeler t ve x'e bağlı olabilir. RK4 aşamalarında gecikme en az bir adım olmalıdır. Ara değerleme doğrusaldır. |
| 5. Çok boyutlu SDE | `dynamics(sde,0;0,1;0\|2;0,0;0,1,8,128,45)` | Itô biçiminde Euler–Maruyama. Sürüklenme, difüzyon matrisi, başlangıç, bitiş zamanı, adım, yol ve tohum. 2–4 durum (x,y,z,u), 1–4 bağımsız Wiener sütunu. Aynı sütundaki durumlar aynı artımı kullanır. İlk satır son durum ortalaması, devamı örnek kovaryansıdır. |
| 6. Kesirli türev | `dynamics(caputo,1,0.5,0,1,64)` | Sağ taraf, α, x(0), T, N. 0<α<1 için Caputo türevi, Adams öngörü ve düzeltme adımı. N≤4096, zaman O(N²), bellek O(N). Örnekte x(1)=2/√π. |
| 7. Tekil pertürbasyon | `dynamics(layer,1,0.01,1,1,1,1,100)` | [0,1] üzerinde εy″+by′=P(x). Sırasıyla P, ε, b, sol ve sağ değer, açılım derecesi ve ağ sayısı. 0<ε<b, polinom ve açılım derecesi en çok 16. Satırlar x, dış çözüm, sınır tabakası düzeltmesi ve birleşik değerdir. |
| 8. Lyapunov ve çatallanma | `dynamics(map,r*x*(1-x),0.123,3.2,4,3,100,1024)` | Bir boyutlu harita, x₀, ilk ve son r, parametre sayısı, atılan geçiş adımları ve saklanan örnek sayısı. Her parametre için x₀ yeniden kullanılır. Satırlar r, x ve ortalama log mutlak türevdir. Türev sıfırsa üs `-∞` olur. Sonlu zamanlı pozitif üs tek başına kaos ispatı sağlamaz. |

`dynamics(flow,x-y-x*(x^2+y^2),y+x-y*(x^2+y^2),1,0)` ayrıca radyal kübik sistemi katsayılarından tanır. Doğrudan `dynamics(radial,1,-1,1,1,0)` yazmak da mümkündür. Parametreler α, β, ω, x₀, y₀ sırasındadır. r′=αr+βr³ ve θ′=ω çözülür. Pozitif payda koşulu başlangıcı içeren geçerlilik aralığını belirler.

## 22. paket · Lineer cebir

Yoğun matrislerde satırları dikey çizgi, bileşenleri noktalı virgül ayırır. Seyrek matrisler boyut ve sıfır tabanlı `satır:sütun:değer` üçlülerinden oluşur. Simetrik girişlerde iki üçgeni de verin. Aynı koordinattaki değerler toplanır.

| İşlem | Örnek | Sonuç |
|---|---|---|
| 1. Bloklu çarpım | `numeric(blocked,1;2;3\|4;5;6,1;2\|3;4\|5;6,2,2)` | A ve B'den sonra blok kenarı (1–256) ve iş parçacığı sayısı (1–32) gelir. Çıktı AB'nin satırlarıdır. |
| 2. Seyrek ayrıştırmalar | `numeric(lu,2,0:1:1;1:0:2;1:1:3,2;8)`, `numeric(cholesky,2,0:0:4;1:1:2,4;6)` | Kısmi satır pivotlu LU ve simetrik pozitif tanımlı matrisler için Cholesky. İlk satır x, ikinci satır artık normu ve adım sayısı. |
| 3. Krylov | `numeric(gmres,2,0:0:4;1:1:2;1:0:1,4;5,2,none)`, `numeric(minres,2,0:1:1;1:0:1,2;1)` | GMRES için yeniden başlatma boyutu ve önkoşullandırıcı gerekir. MINRES simetrik belirsiz sistemleri kısa yinelemeyle çözer. Sonuç özgün b−Ax ile denetlenir. |
| 4. Önkoşullandırma | `numeric(gmres,2,0:0:4;1:1:2;1:0:1;0:1:1,4;5,2,amg)` | `none`, `ilu`, `icc` ve `amg`. ILU(0) ve ICC(0) girişin sıfır desenini korur. İki seviyeli AMG güçlü komşuları gruplar, PᵀAP kaba sistemini çözer ve iki ağırlıklı yumuşatma adımı uygular. ICC ve AMG simetrik pozitif tanımlı sistemlere yöneliktir. |
| 5. Arnoldi ve Lanczos | `numeric(arnoldi,2,0:1:1;1:0:1,1;0,2)`, `numeric(restart,2,0:0:1;1:1:2,2,3)` | Arnoldi ilk vektör ve adım sayısını alır, önce Q sütunlarını sonra Hessenberg H satırlarını verir. Lanczos altuzay boyutu ve çevrim sayısıyla çalışır. İlk satır Ritz değeri, artık ve adım sayısı, ikinci satır vektördür. Hedef sağlanmazsa `Partial` döner. |
| 6. Genelleştirilmiş özdeğer | `numeric(geigen,3;1\|1;3,2;1\|1;2)` | Ax=λBx için A simetrik, B simetrik pozitif tanımlı ve boyut en fazla 128. Her satır λ, artık normu ve B'ye göre normalize edilmiş vektördür. |
| 7. Düşük rank ve SVD | `numeric(rsvd,1;2;3\|2;4;6,1,1,13)` | Rank üst sınırı, kuvvet yinelemesi sayısı ve tohum. Gauss örneklemesi, en çok altı ek sütun ve yeniden ortogonalleştirme. Sıra σ, U satırları, Vᵀ satırlarıdır. `estimated_error` doğrudan hesaplanan Frobenius farkıdır. |
| 8. Paralel CSR | `numeric(spmv,2,0:1:1;1:0:1,1;2,2)` | Son argüman iş parçacığı sayısıdır. Çıktı satırları ayrık dilimlerde hesaplanır. Yoğun kopya oluşturulmaz. WASM seri çalışır. |

### Rust üzerinden tekrar kullanım

```rust
use rustmath_universal::numerics::{Preconditioner, Sparse};

let a = Sparse::new(2, [(0, 0, 4.), (1, 1, 2.)]).unwrap();
let factor = a.cholesky().unwrap();
let first = factor.solve(&[4., 6.]).unwrap();
let next = factor.solve(&[8., 2.]).unwrap();
let result = a.gmres(&[4., 6.], 1e-10, 100, 2, Preconditioner::Icc0).unwrap();
```

Büyük girdilerde doğrudan Rust API'sini kullanın. Metin komutlarında genel ifade sınırı ve seyrek boyut için 10.000 sınırı geçerlidir. `Sparse::new` en çok 2.000.000 satır alır. Ayrıştırma için satır sınırı 500.000 ve ek dolgu sırasında toplam kayıt sınırı 4.000.000'dur. Bellek gereksinimi sıfır desenine ve seçilen Krylov boyutuna bağlıdır.
