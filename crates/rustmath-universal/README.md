# RustMath Universal Solver

Bu paket RustMath çalışma alanının bir üyesidir. `cargo test --workspace` çözücü ve referans testlerini de çalıştırır. Qt araçlarında **Otomatik** komutu, MathSheet belgelerinde tek bilinmeyenli denklemler aynı çözüm motorunu kullanır. Python ve WebAssembly bağlayıcıları `solve_universal_json` ile formül veya JSON isteği alır ve JSON metni döndürür. Tarayıcıda süre sınırı ve iptal için `solveAsync` kullanın.

## Kullanım

Komutları bu klasörde çalıştırın. Windows geliştirme makinesinde geçici çıktılar için aşağıdaki yolu kullanın. Diğer makinelerde Cargo varsayılanları geçerlidir.

~~~powershell
$env:CARGO_TARGET_DIR = 'D:\Temp_Test\RustMath_test\temp_test\test_x\rustmath_x\universal_x\cargo_x'
cargo test --locked
cargo clippy --locked --all-targets --no-deps -- -D warnings
cargo run --locked --bin universal -- 'solve(x^5-x-1=0)'
'{"input":"x^5-x-1=0","domain":"complex"}' | cargo run --locked --bin universal -- --json
'{"input":"a*x^2=8","bindings":{"a":2},"assumptions":{"x":["Positive"]}}' | cargo run --locked --bin universal -- --json
~~~

Ana dizinden komut satırı kullanımı

~~~powershell
cargo run -p rustmath-cli -- --to universal 'x^5-x-1=0'
'{"input":"x^2+1=0","domain":"complex"}' | cargo run -p rustmath-cli -- --to universal-json
~~~

Çıkış kodu çözüm veya çözümsüzlük için 0, geçersiz girdi için 2, diğer durumlar için 3 olur. Rust uygulamalarında `solve` metin, `run` yapılandırılmış istek, `solve_equation` ise editörden gelen denklem ağacını kabul eder.

~~~rust
use rustmath_universal::{solve, Status};
let answer = solve("solve((x^2-1)/(x-1)=0)");
assert_eq!(answer.status, Status::Solved);
assert_eq!(answer.roots[0].exact.as_deref(), Some("-1"));
~~~

## Girdi ve plan seçimi

| Örnek | Yöntem |
|---|---|
| 1/3+1/6, sin(1) | Kesin kesir, aralıkla yuvarlama veya açıkça belirtilmiş yaklaşık değer |
| x+x, simplify(x/x) | Varsayımlı sadeleştirme ve örnek karşılaştırma |
| x^2=4, solve(x^5-x-1,x) | Rasyonel kök, çarpan ayırma, dengelenmiş karmaşık kök hesabı, katsayı ve kalan kontrolü |
| sin(x)=0 | Sembolik aile veya sınırlı gerçel kök taraması |
| -2*x+3>1 | Doğrusal işaret dönüşümü veya çekirdeğin işaret tablosu |
| x+y=5;2*x-y=1 | Rasyonel matris çözümü ve özgün denklemlerde kontrol, ardından genel sistem çözücüsü |
| diff(sin(41*x),x) | Sembolik türev ve iki farklı adımla merkezî fark |
| integrate(x^2,x) | İlkel fonksiyon ve türevle sağlama |
| integrate(x^2,x,0,1) | Belirli integral ve iki çözünürlükte orta nokta kontrolü |
| limit(sin(x)/x,x,0) | Sembolik limit, gerekirse sayısal yöntem ve yakın nokta kontrolü |
| minimize((x-2)^2,x,-5,5) | Beş başlangıçlı L-BFGS ve komşuluk kontrolü |
| ode(y'=y) | Çekirdeğin ODE yöntem seçimi |

İşlem belirtilmeyen sabit ifadeler hesaplanır. Değişkenli yalın ifadeler sadeleştirilir. Sıfıra eşitlemek için solve kullanın. Serbest parametrelere bindings ile sonlu f64 değerleri verilebilir. JSON task alanı auto, evaluate, simplify, equation, inequality, system, derivative, integral, definite, limit, minimize, global_minimize, maximize veya ode olabilir. Açık task ile input alanına yalnızca gövdeyi, diğer alanlara variable, point veya bounds değerlerini yazın.

Varsayılan domain real. Polinom denklemleri için complex ve integer da kullanılabilir. assumptions içindeki adlar Real, Positive, Negative, NonNegative, NonZero, Integer, Even, Odd. Köklerde uygun olmayan adaylar elenir. Sadeleştirme çekirdeğin varsayım bağlamını kullanır. Türev ve integralde varsayımlar koşul olarak taşınır. Desteklenmeyen alanlar reddedilir. Otomatik koşul çıkarımı temel payda, kök, logaritma ve bazı trigonometrik ifadeleri kapsar. Tüm ifadelerin en geniş tanım kümesini ispatlamaz.

## İkinci geliştirme paketi

| Girdi | Sonucun kapsamı |
|---|---|
| `solve(a*x^2+b*x+c=0,x)` | Gerçel bilinmeyeni açıkça belirtin. Polinom katsayılarıyla birinci ve ikinci derecede, baş katsayının sıfır olabildiği dallar da gösterilir. Serbest parametreler için çözüm formülü result alanındadır. |
| `solve(sin(x)=0,x,314,315)` | Kapalı aralıkta arama. Polinom kökleri aralığa süzülür. Sayısal tarama kısmi sonuç verir. Kök bulunamaması tek başına çözümsüzlük sayılmaz. |
| `-2*x<=-2;x<=3` | Tek değişkenli doğrusal koşulların kesişimi kesin hesaplanır. Genel polinom bölgeleri bağımsız doğrulanmadığı için kısmi sonuçtur. |
| `x+y=3;x-y=1;2*x=4` | Dikdörtgen doğrusal sistemler rasyonel satır indirgemeyle çözülür. Serbest değişkenler conditions içinde yer alır. |
| `limit(abs(x)/x,x,0-)` | Soldan yaklaşma. Sağdan yaklaşma için 0+, sonsuzdaki limitler için inf ve -inf yazın. |
| `integrate(exp(-x),x,0,inf)` | Sonsuz uçlarda sayısal denetim için yarı doğru sonlu aralığa dönüştürülür. İki sonsuz uç varsa integral sıfırda bölünür. |
| `ode(y'=y,y(0)=2)` | Ana dalın türevleri ve başlangıç koşulları örneklerle denetlenir. Bu kontrol teklik veya tüm dalların eksiksizliği için ispat sağlamaz. |
| `global_minimize(x^2-3*x,x,-2,2)` ve `maximize(sin(x),x,0,7)` | Kapalı aralıkta en çok ikinci dereceden rasyonel polinomlarda uçlar ve durağan nokta kesin karşılaştırılır. Üçüncü pakette daha yüksek dereceler de denetlenir. Kesin kontrol yapılamadığında diferansiyel evrim ve yerel arama yalnız aday verir. Klasik minimize yerel yöntem olarak korunur. |

JSON örnekleri

~~~json
{"task":"equation","input":"x^2=9","variable":"x","bounds":[0,4]}
{"task":"limit","input":"abs(x)/x","point":0,"direction":"right"}
{"task":"ode","input":"y'=y","initial_conditions":["y(0)=2"]}
{"task":"global_minimize","input":"x^2-3*x","bounds":[-2,2]}
~~~

Her satır bağımsız bir istektir. Sonsuz sınırlar JSON sayısı olarak yazılamaz. Böyle durumlarda input alanına yukarıdaki tam komutu yazıp task alanını auto bırakın. direction alanı both, left veya right olabilir. Aynı koşulu hem komutta hem initial_conditions içinde vermeyin.

## Üçüncü geliştirme paketi

Bu komutları Rust'ta `solve` ile veya `rustmath-cli --to universal` üzerinden çalıştırabilirsiniz. Python ve WASM için aynı metni `solve_universal_json` çağrısına verin.

| İşlem | Örnek |
|---|---|
| Matris programı | `matrix(\det\begin{pmatrix}1&2\\3&4\end{pmatrix})` |
| Gradyan | `gradient(x^2*y,x,y)` |
| Jacobian | `jacobian(x+y;x*y,x,y)` |
| Hessian | `hessian(x^2+3*x*y-y^2,x,y)` |
| Çok değişkenli limit | `mlimit(x*y+y^2,x,3,y,2)` |
| Taylor ve Laurent | `taylor(exp(x),x,0,3)`, `laurent(1/x,x,0,3)` |
| Laplace ve tersi | `laplace(t,t,s)`, `ilaplace(1/s,s,t)` |
| Fourier ve tersi | `fourier(exp(-x^2),x,w)`, `ifourier(exp(-w^2),w,x)` |
| Z ve tersi | `ztrans(1,n,z)`, `iztrans(z/(z-1),z,n)` |
| Mellin ve Hankel | `mellin(exp(-x),x,s)`, `hankel(exp(-x^2),x,k,0)` |

JSON isteklerinde `task` için matrix, gradient, jacobian, hessian, multi_limit, taylor, laurent, laplace, inverse_laplace, fourier, inverse_fourier, z_transform, inverse_z_transform, mellin veya hankel kullanılabilir. Her satır ayrı bir istektir.

```json
{"task":"jacobian","input":"x+y;x*y","variables":["x","y"]}
{"task":"multi_limit","input":"x*y","variables":["x","y"],"coordinates":[2,3]}
{"task":"taylor","input":"exp(x)","variable":"x","point":0,"order":3}
{"task":"laplace","input":"t","variables":["t","s"]}
{"task":"hankel","input":"exp(-x^2)","variables":["x","k"],"order":0}
```

Jacobian için işlevleri noktalı virgülle ayırın. `variables` sırası türevlerin sırasıdır. Dönüşümlerde ilk değişken kaynak, ikincisi hedeftir. Gradyan sütun vektörüdür. Vektör ve matris bileşenleri `components` içinde satır satır LaTeX olarak verilir. En fazla sekiz değişken ve sekiz Jacobian satırı desteklenir. Serilerde ve Hankel dönüşümünde `order` 0–16 arasında tam sayıdır. Matris programı kendi tanımlarını kullanır, dışarıdan `bindings` almaz.

### Üçüncü pakette doğrulama kapsamı

- **Kökler.** Uygun gerçel polinomlarda (derece en çok 12, ek varsayım yok) Sturm dizisi farklı kökleri sayar. `root_intervals` küçükten büyüğe sıralı rasyonel uç çiftleridir. Tek nokta bir kesin kökü gösterir. Aralıklar sayısal kök değerlerinin bütün basamaklarını garanti etmez. Kesin aritmetik sınırları aşılırsa aralık alanı atlanır.
- **Eşitsizlikler.** Rasyonel doğrusal çarpanlara tamamen ayrılan polinomlarda derece 12'ye kadar katlılığa göre işaret denetlenir. Diğer biçimlerde genel işaret tablosu gerekebilir.
- **Sistemler.** Doğrusal çözüm aileleri serbest değişkenlerin sıfır noktasında ve her baz vektöründe sınanır. Çelişkiler büyük rasyonellerle yeniden kontrol edilir.
- **Limit ve integral.** Rasyonel fonksiyonların uygun limitleri ve polinomların çok değişkenli limitleri kesin aritmetikle değerlendirilir. Sonlu sınırlı polinom integrallerinde derece 64'e kadar ilkel fonksiyonun türevi ve uç değer farkı denetlenir.
- **ODE.** Açık polinom çözüm dalı, sekizinci mertebeye ve 32. polinom derecesine kadar başlangıç koşullarıyla birlikte kesin olarak sınanabilir. Diğer dallarda örnek kontrolü kullanılabilir.
- **Optimizasyon.** Derece 13'e kadar tek değişkenli polinomlarda tüm iç durağan noktalar rasyonel olarak bulunup sayıları doğrulanırsa uç noktalarla kesin karşılaştırma yapılır. Aksi durumda sayısal aday kısmi sonuçtur.
- **Yeni işlemler.** Kısmi türevler merkezî farklarla, Laplace çiftleri uygun örneklerde sayısal integralle denetlenir. Bu pakette matris sonuçları ve bağımsız kontrolü olmayan dönüşümler `Partial` döner. Seri çıktısı belirtilen derecede kesilir, kalan terime hata sınırı verilmez.

## Dördüncü geliştirme paketi

- Doğrudan matris işlemlerinde ters, determinant, ayrışım ve gerçel özçiftler sayısal olarak denetlenir. Fourier, Z, Mellin ve Hankel çiftleri tanımdan örneklenir. `Sampled` tüm tanım bölgesinde geçerlilik garantisi vermez.
- Eşitsizliklerde sınırın iki yanı, polinom sistemlerinde adayların özgün denklemlerdeki kalanı sınanır. `components` alanında görülen adaylar çözüm kümesinin tamamı olmayabilir.
- Sturm denetimi uygun polinomlarda 32. dereceye kadar büyük rasyoneller kullanabilir. Örneğin `x^14=2` için iki ayrık aralık döner. Girdi katsayıları ve aralık uçları hâlâ sabit genişlikli rasyonellere sığmalıdır.
- `mlimit(x^2*y/(x^4+y^2),x,0,y,0)` için farklı yol limitleri iki değişkenli limiti çürütür. Sıfır merkezli sinüs, kosinüs ve üstel Taylor açılımlarında kalan sınırı `conditions` alanına yazılır. Bazı rasyonel serilerde kalan doğrudan hesaplanır.
- `enclosure` varsa sonuç değeri için alt ve üst sınırları verir. `integrate(exp(x),x,0,1)` için integral, `global_minimize(x^4-4*x^2,x,-3,3)` için minimum değer aralığıdır. Durağan noktanın konumunu göstermez. Genel uygunsuz integrallerde hata garantisi yoktur.
- Açık ODE dalları ayrı sınanır. Denetlenemeyen dallar veya küreselliği kesinleşmeyen optimumlar `Partial` kalır.

[Regresyon örnekleri](tests/package_four.rs)

## Beşinci geliştirme paketi

Kısa komut ile yapılandırılmış istek aynı yanıtı verir. Örneğin aşağıdaki iki çağrı da `value` alanında 40, `unit` alanında `MPa` döndürür.

~~~powershell
cargo run -p rustmath-cli -- --to universal 'units(12 [kN] / 300 [mm^2] -> [MPa])'
cargo run -p rustmath-cli -- --to universal-json '{"task":"units","input":"12 [kN] / 300 [mm^2] -> [MPa]"}'
~~~

| `task` | Kısa komut | Sonuç ve kapsam |
|---|---|---|
| `factor` | `factor(x^2-y^2)`, `factor(360)` | Polinom veya rasyonel ifade için çarpanlar, tam sayı için asal çarpanlar |
| `expand` | `expand((x+y)^3)` | Rasyonel katsayılı polinomu açar. Tek üs en çok 16 olabilir. |
| `apart` | `apart(1/(x^2-1),x)` | Bir değişkenli kısmi kesirler. JSON isteğinde değişken için `variable` kullanılır. |
| `sets` | `sets([0,2)\cup(1,3])` | Gerçel aralıkların birleşimi `[0,3]` olur. Kesişim için `\cap` kullanılır. JSON içinde ters eğik çizgi çift yazılır. |
| `units` | `units(100 [cm])` | Hedef verilmezse SI biriminde sonuç döner. Uyumsuz boyut veya sıcaklık türü reddedilir. |
| `divergence` | `divergence(x;y;z,x,y,z)` | Boyut ve değişken sayısı eşit olmalıdır. |
| `curl` | `curl(-y;x;0,x,y,z)` | Üç bileşenli rotasyonel `components` alanında sütun vektörüdür. |
| `laplacian` | `laplacian(x^2+y^2,x,y)` | Kartezyen Laplasyen 4 olur. |
| `nabla` | `nabla(∇²(1/r);spherical)` | `cartesian`, `cylindrical`, `spherical` koordinatlarında ∇, ∇·, ∇× ve ∇². Küresel koordinatlarda θ kutupsal açı, φ azimuttur. |
| `random` | `random(X~Normal(2,3);E(X^2))` | İkinci moment 13 olur. Birden çok değişken bağımsız kabul edilir. |
| `probability` | `binomial_pmf(2,4,0.5)` | Dört denemede iki başarı olasılığı 0,375 olur. |
| `statistics` | `sample_variance([1,2,3])` | Örneklem varyansı 1 olur. |

### Girdi biçimleri

- Cebirsel dönüşümlerde çapraz çarpımların katsayıları karşılaştırılır. `apart((x^2-1)/(x-1),x)` için `x+1` ile birlikte `x−1 ≠ 0` koşulu korunur. Özdeşlik kontrolü tüm çarpanların indirgenemezliğini göstermez.
- Kartezyen vektörlerde bileşenleri noktalı virgülle ayırın. `{"task":"curl","input":"-y;x;0","variables":["x","y","z"]}` örneğinde sonucun üçüncü bileşeni 2 olur. İki farklı adımda sonlu fark denetimi yeterli kararlı örnek bulamazsa sonuç kısmi kalır. `nabla` çekirdeğin sembolik koordinat kurallarını kullanır.
- Rastgele değişken tanımlarının ardından tek bir soru yazın. Örneğin `random(X~Normal(1,1);Y~Normal(3,1);E(X*Y))` için sonuç 3 olur. `E`, `Var`, `Std`, `Cov`, `P`, `pdf`, `pmf`, `cdf` ve `mgf` sorguları dağılıma göre desteklenir. JSON isteğinde `input` dıştaki `random(...)` komutunun içidir.
- Sayısal olasılık ve istatistik isteklerinde fonksiyon adını `input` içinde tutun. Örneğin `{"task":"statistics","input":"mean([1,2,3])"}` ve `{"task":"probability","input":"normal_cdf(0,0,1)"}`. Girdiler sonlu sayılardır. Ondalık ayracı noktadır. Sonuçlar `f64` hassasiyetindedir.

### Dağılımlar ve istatistik

| İşlem | Fonksiyonlar |
|---|---|
| Normal | `normal_pdf(x,μ,σ)`, `normal_cdf(x,μ,σ)`, `normal_quantile(p,μ,σ)`. σ pozitif ve 0 < p < 1 olmalıdır. |
| Kesikli dağılımlar | `binomial_pmf(k,n,p)`, `binomial_cdf(k,n,p)`, `poisson_pmf(k,λ)`, `poisson_cdf(k,λ)` |
| Yoğunluk, kuyruk ve kritik değer | `student_t_pdf(t,df)`, `chi2_pdf(x,df)`, `t_two_sided(t,df)`, `t_critical(alpha,df)`, `f_upper(x,df1,df2)`, `chi2_upper(x,df)` |
| Betimsel istatistik | `mean`, `median`, `variance`, `std_dev`, `covariance`, `correlation`. Varyans, standart sapma ve kovaryans varsayılan olarak n bölenini kullanır. `sample_variance`, `sample_std_dev` ve `sample_covariance` için bölen n−1 olur. |
| Regresyon | `linear_regression([1,2,3],[3,5,7])` için `assignments` içinde `slope`, `intercept` ve `r_squared` bulunur. |
| Hipotez testleri | `t_one_sample(xs,μ)`, `t_two_sample(xs,ys)`, `t_paired(xs,ys)`, `z_test(xs,μ,σ)`, `f_test(xs,ys)`, `anova(xs,ys,...)`, `chi2_fit(observed,expected)`, `chi2_independence(row1,row2,...)`, `ks_normal(xs,μ,σ)` |

Örneklemler `[1,2,3]` biçimindedir. `ks_normal` en az beş gözlem ister. Testlerde `assignments` alanı istatistiği, p değerini ve varsa serbestlik derecelerini ve %95 güven aralığını metin olarak taşır.

[Çözücü testleri](tests/package_five.rs) · [CLI ve JSON karşılaştırmaları](../../apps/rustmath-cli/tests/package_five.rs)

## Altıncı geliştirme paketi

`form` alanı varsa yanıtın biçimini gösterir. `closed` kapalı biçimi, `implicit` örtük bağıntıyı, `series` seriyi, `numerical` sayısal yaklaşımı belirtir. Doğrulama gücünü ayrıca `evidence` alanından okuyun.

| İstek | Yöntem |
|---|---|
| `integrate(1/(sqrt(x+1)+sqrt(x+2)),x)` | Eş eğimli doğrusal kökleri eşlenikle rasyonelleştirme ve türev kontrolü |
| `integrate(cos(2048*x),x,0,1)` | Yüksek frekanslı doğrusal fazda yarım açı ve uç farkı |
| `integrate(x/sqrt(sin(x)),x,0,1)` | Sıfır ile π'den küçük pozitif bir uç arasında x=t² dönüşümü ve Simpson kuralı. `estimated_error` iki çözünürlük arasındaki farktır. |
| `ode(y'=x/(1+y^2),y(0)=1)` | Düzenli örtük dalda F_y ≠ 0 koşuluyla y′ = −F_x/F_y kontrolü |
| `ode_system(x'=y;y'=-x,x(0)=1,y(0)=0)` | Doğrusal sistemde kapalı biçim aranır. Kesilmiş Taylor serisi kısmi kalır. |
| `pde(u_t=u_xx+u_yy,u(0,y,t)=y,u(1,y,t)=1+y,u(x,0,t)=x,u(x,1,t)=x+1,u(x,y,0)=x+y)` | Uyumlu yüzlerin taşıyıcısı x+y olur. Isı veya dalga denkleminde taşıyıcı çıkarılır, homojen problem çözülür ve taşıyıcı geri eklenir. |

`{"task":"ode_system","input":"x'=y;y'=-x","initial_conditions":["x(0)=1","y(0)=0"],"point":1}` isteği RK45 ile t=1 değerlerini verir. `point` yerine `"order":6` ile Taylor açılımı istenebilir. PDE için `task` değeri `pde`, kalan sınır ve başlangıç verileri `initial_conditions` listesidir.

Kutu yüzlerinde karşılıklı iki yüzden üretilen ifade zamana bağlı olabilir. Çözücü bu ifadeyi bütün yüzlerde ve PDE içinde denetler. Risch yönteminin karar veremediği ifadeler için elementer ilkel fonksiyonun olmadığı sonucuna varılmaz.

## Yedinci geliştirme paketi

`optimize((x-2)^2+(y-1)^2,x=0,y=0,constraint(x+y<=1))` yerel bir minimum adayı arar. Çoklu başlangıç için her değişkene sonlu sınırlar verin.

~~~json
{
  "task": "optimize",
  "input": "(x-2)^2+(y-1)^2",
  "variables": ["x","y"],
  "optimization": {
    "initial": [0,0],
    "bounds": [[-3,3],[-3,3]],
    "constraints": ["x+y<=1","y>=0"],
    "method": "bfgs",
    "scale": true,
    "starts": 4,
    "seed": 9
  }
}
~~~

`initial` ve `bounds` dizileri `variables` sırasındadır. Varsayılan yöntem `lbfgs`, ölçekleme açık, başlangıç sayısı 1'dir. En fazla 16 değişken, 32 kısıt, 64 başlangıç ve 5.000 iç iterasyon kullanılabilir. Kısıtlarda artırılmış Lagrange yöntemi kullanılır. `assignments` aday noktayı, `value` amaç değerini verir. `optimization` içinde `converged`, `converged_starts`, `max_violation` (özgün ölçek), `scaled_violation`, `residuals` ve `projected_gradient_norm` ayrı raporlanır. İterasyon ve değerlendirme sayıları seçilen başlangıca aittir. Çoklu başlangıç küresellik garantisi vermez.

`certified(1/8,2,half_even)` sonucu `0.12`, `half_away` sonucu `0.13` olur. Eşdeğer JSON isteği `{"task":"certified","input":"1/8","digits":2,"rounding":"half_even"}` biçimindedir. `rounding.certified` başarısız olduğunda yaklaşık bir sonuç döndürülmez. Hassasiyet için `result` metnini kullanın. `value` yalnızca kayan nokta karşılığıdır.

## Sekizinci geliştirme paketi

Qt Otomatik sonucunda yöntem ve koşullar seçilebilir. MathSheet belge çözümlerinde durum ve doğrulama düzeyi sonuç etiketinin araç ipucunda ve erişilebilir açıklamasında bulunur.

Eski istemciler şema alanını göndermeden çalışır. `"schema_version":1` gönderenler aynı sürümü yanıtta alır. Desteklenmeyen sürüm için `Unsupported` ve desteklenen sürüm numarası döner. Bilinmeyen istek alanları reddedilir.

Tarayıcı dağıtımındaki `solver.js` modülünü HTTP üzerinden kullanın. Her çağrı için ayrı bir Web Worker başlatılır. Varsayılan süre başlatma dahil 10 saniyedir. `timeoutMs` aralığı 1–120000 ms'dir.

~~~js
import { solveAsync } from "./solver.js";
const controller = new AbortController();
const job = solveAsync("certified(1/8,2)", {
  signal: controller.signal,
  timeoutMs: 5000
});
document.querySelector("#cancel").onclick = () => controller.abort();
try {
  console.log(await job);
} catch (error) {
  console.log(error.name); // AbortError veya TimeoutError
}
~~~

Senkron `solve_universal_json` çağrısında tarayıcı zaman aşımı yoktur. İptal ve süre sınırı için `solveAsync` gerekir. Sunucu `.js` dosyalarını JavaScript, `.wasm` dosyalarını `application/wasm` olarak sunmalıdır.

## İleri çözücü kapsamı

### İntegraller

`integrate((7*x^5+4*x^2+2)/sqrt(x^5+x^2+1),x)` için bir ilkel fonksiyon `2*x*sqrt(x^5+x^2+1)` olur. Çözücü `P/√Q` ifadesinden `(R√Q)'` terimini çıkarıp kalanı yeniden ele alır. Kalan çözülemezse elementer bir ilkel fonksiyonun imkânsız olduğu sonucu çıkarılamaz.

`integrate((13*x^5+3)/(x^5+1)^(1/3),x)` için `3*x*(x^5+1)^(2/3)` elde edilir. `P/Q^b` ve `P*Q^b` biçimlerinde `0 < b < 1`, `Q > 0` koşullarıyla polinom türevinden kalan sıfırsa yöntem çalışır.

`integrate(x*cos(1000*x^2),x,0,1)` için kesin sonuç `sin(1000)/2000` olur. `integrate(x^3*cos(200*x^2),x,0,1)` için iki adım gerekir. Her adımda genlik fazın türevine kalansız bölünürse ve uç değerler aralık hesabıyla yuvarlanabilirse `rounding.certified` doğru döner. Tam sayı sınırlarda metin sonucunun mutlak hata sınırı son ondalık basamağın yarısıdır. `value` ayrıca ikili kayan noktaya dönüştürülür.

`integrate(x*cos(1000*x^3),x,0,1)` gibi diğer sonlu aralıklı örneklerde faz türevi için hesaplanan üst sınır alt aralık sayısını belirler. 12 ve 20 düğümlü Gauss–Legendre sonuçlarının farkı sayısal hata tahminidir. Bu fark kesin hata sınırı sağlamaz.

### Diferansiyel denklemler

```json
{"task":"ode_system","input":"x'=x*y;y'=-x*y","initial_conditions":["x(0)=0.5","y(0)=0.5"],"point":1}
```

Ortak başlangıç zamanlı 2–8 açık birinci derece denklem için RK45 iki toleransta çalışır. Örnekte `x(1) ≈ 0.731058579` bulunur. Örtük polinom ODE dallarında Lean çıktısı kısmi türevleri, başlangıç seviyesini ve düzenli noktadaki `-F_x/F_y` eğiminin denklemi sağladığını denetler. Bu denetim tek başına varlık ve teklik sağlamaz.

`rustmath_core::singular_branch_proof("x^2-1", "x", 3)` özel bir başlangıç değer probleminin Lean ispatını üretir. `g(x)=x²−1` ve herhangi bir `a` için `(yⁿ−gⁿ)′=0`, `y(a)=g(a)` koşullarının tek gerçek çözümü `y=g` olur. İspat, farkın sabit olduğunu ve tek kuvvetin birebirliğini kullanır. Böylece `g=0` noktalarında türeve bölme gerekmez. Profil tek değişkenli polinom, üs 3–63 arasında tek sayı olmalıdır.

`pde(u_t=u_xx+u_yy,u(0,y,t)=y^2+2t,u(1,y,t)=y^2+2t,u(x,0,t)=2t,u(x,1,t)=1+2t,u(x,y,0)=y^2)` için `u=y²+2t` elde edilir. Dalga denkleminde başlangıç hızı da hesaba katılır. Karşılıklı yüzlerden biri boyunca afin bir ifade kurulabiliyorsa polinom dışı sınırlar da denenir. Örneğin `u=sin(y+t)` dalga çözümünde başlangıç değeri `sin(y)`, başlangıç hızı `cos(y)` olur. Denklem veya yüz eşitliklerinden biri doğrulanamazsa bu yöntem sonuç vermez.

### Küresel minimum ve yuvarlama

`optimize(x^2+2*y^2,x=0,y=0,constraint(x+y=1))` örneğinde `optimization.global_certificate` alanı `(2/3,1/3)` noktasında `2/3` minimumunu verir. Sayısal çözüm etkin kısıtları önerir. Dışbükeylik, uygunluk, çarpan işaretleri ve durağanlık rasyonel aritmetikle denetlenir. KKT yönteminde amaç ikinci dereceden dışbükey, kısıtlar afin veya kutu biçiminde olmalıdır. Katsayıları tam sayı veya kesir olarak yazın. Tekil sistemlerde veya aritmetik sınırlar aşılırsa sertifika çıkmayabilir. Sayısal sonuç ve sertifika ayrı alanlardır.

`global_certificate.method` üç yöntemden birini bildirir.

- `convex_kkt` yukarıdaki dışbükeylik ve kısıt denetimini kullanır.
- `sturm_sign` tek değişkenli, en çok 24. dereceden bir polinomdan aday değeri çıkarır. Farkın baş katsayısı pozitif, derecesi çift ve tek katlılıkta gerçek kökü yoksa fark hiçbir yerde negatif olamaz. Örneğin `optimize(x^4-2*x^2,x=1)` için minimum −1 olur.
- `nonnegative_powers` negatif olmayan sabitler ve çift kuvvetlerin toplam veya çarpımlarında sıfır değerine ulaşan uygun noktayı doğrular. Örneğin `optimize((x*y-1)^2+(x-y)^2,x=1,y=1)` için minimum sıfırdır.

Son iki yöntemde adayın koordinatları paydası en fazla 1024 olan rasyonellere dönüştürülür. Kısıtlar ve minimum değeri bu noktada yeniden hesaplanır. Bu denetimler tüm yerel minimumları aramaz.

`certified(cbrt(-2),20)` ve `certified(\operatorname{normalcdf}(1),20)` desteklenir. `expm1`, `log1p`, `logistic` ve `sinc` için aynı `\operatorname` biçimini kullanın. Burada `sinc(x)=sin(x)/x` olarak tanımlanır. Aynı sözdizimiyle `softplus`, `logit`, `normalpdf` ve `erfcx` de kullanılabilir. `certified(\operatorname{normalpdf}(0),12)` sonucu `0.398942280401` olur. `logit` girdisi sıfır ile bir arasında olmalıdır.

## Yanıtın yorumlanması

- status işlem durumudur. Solved ve NoSolution için çıkış kodu 0, Invalid için 2, Partial, Unknown, Unsupported ve Rejected için 3. NoSolution yalnızca yokluk gösterildiğinde kullanılır. Rejected bağımsız denetimde çelişki bulunduğunu belirtir.
- evidence ayrı bir alandır. Exact kesin aritmetik, Certified çekirdek tarafından doğrulanan yuvarlama, Symbolic sembolik yöntem, Sampled noktasal kontrol, Numeric yaklaşık sonuç, Unchecked doğrulanmamış sonuçtur. Sayısal kök kontrolü matematiksel eksiksizlik ispatı sağlamaz.
- result sunum metnidir. value sonlu f64 aktarımıdır. Hassasiyet gerektiğinde result ile roots[].exact kullanın. digits sertifikalı değerlendirmede virgülden sonraki basamak sayısıdır. Varsayılan 16, üst sınır 1000. roots benzersiz kökleri, assignments sistem çözümlerini ve adlandırılmış istatistik sonuçlarını, conditions kısıtları, trace seçilen yöntemleri, reason ve message sorunun kaynağını taşır. Köklerin katlılıkları kesin çarpanlar için trace içindedir.
- Polinom derecesi en çok 64. Polinom dışı denklemlerin varsayılan tarama ızgarası [-100,100] aralığındadır. Aralık verilmezse Newton yöntemi bu aralığın dışına da ulaşabilir. Genel ODE, doğrulanmayan sistem ve eşitsizlik sonuçları ile yerel minimum adayları Partial olarak işaretlenir. Sonsuz limit noktaları ve integral sınırları komut biçiminde kabul edilir.
- run için varsayılan süre 10 saniye. run_with_limits ile süre ve rustmath_core::limits::Cancel verilebilir. Süre kontrolü çekirdeğin denetim noktalarına bağlıdır.

## Doğruluk laboratuvarı

tests/generate.py, Python standart kütüphanesiyle 14 grupta 1000 benzersiz isteği tests/cases.jsonl içine üretir. Kesir aritmetiği, kapalı form referansları, math ve bağımsız ikiye bölme kullanılır. Beklenen değerler RustMath üzerinden üretilmez. Türev ve sadeleştirme dört noktada karşılaştırılır. İlkel fonksiyonlarda sabit farkı çıkarılır. Köklerde sayı, gerçek ve sanal kısımlar sıra bağımsız kontrol edilir. Sayısal eşik 1e-8 × (1 + |referans|). Küçük ölçekler, eksik kökler ve kutuplar ayrıca tests/solver.rs içinde sınanır.

~~~powershell
cargo test --locked
.\measure.ps1
cargo run --locked --bin lab
cargo run --locked --bin lab -- my-cases.jsonl
~~~

Her JSONL satırı group, request ve bir beklenti içerir. Örnekler aşağıdadır.

~~~json
{"group":"alan","request":{"input":"x^2=-1"},"status":"NoSolution"}
{"group":"kök","request":{"input":"x^2=4"},"roots":[[-2,0],[2,0]]}
{"group":"limit","request":{"input":"limit(sin(x)/x,x,0)"},"value":1}
~~~

lab koşu sonunda JSON üretir. Uyumsuzluk varsa çıkış kodu 1 olur. tasks ve groups kapsamı, statuses sonuç durumlarını, reasons otomatik neden dağılımını, details ise tüm uyumsuzlukları ve nedenli yanıtları gösterir. Eşleşme oranına beklenen hatalar ile yerel sonuçlar dahildir. Şablon tabanlı bu oran bilinmeyen problemler için başarı tahmini vermez. Windows ölçüm betiği debug test çalıştırıcısını beş kez çalıştırır. report.md ve report.json varsayılan olarak test_x/rustmath_x/universal_x altına yazılır.

### v0.3.0

- `separable_sturm` ayrılabilir çok değişkenli polinomlarda her tek değişkenli bileşenin aday noktasındaki değerden farkını Sturm işaret denetiminden geçirir. Her bileşenin derecesi en çok 24 olabilir. Örneğin `optimize(x^4-2*x^2+y^4-8*y^2+5,x=1,y=2)` için küresel minimum −12 olur. Karışık terimler bu yöntemle doğrulanmaz.
