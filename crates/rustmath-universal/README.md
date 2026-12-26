# RustMath Universal Solver

Bu paket RustMath çalışma alanının bir üyesidir. `cargo test --workspace` çözücü ve referans testlerini de çalıştırır. Qt araçlarında **Otomatik** komutu, MathSheet belgelerinde tek bilinmeyenli denklemler aynı çözüm motorunu kullanır. Python ve WebAssembly bağlayıcıları `solve_universal_json` ile formül veya JSON isteği alır ve JSON metni döndürür. Tarayıcıda süre sınırı ve iptal için `solveAsync` kullanın.

[Dinamik sistemler, yüksek indisli DAE ve lineer cebir örnekleri](../../docs/DYNAMICS_LINEAR.md)

[Alan denklemleri, RustFEM ve tensör komutları](../../docs/FIELDS_TENSORS.md)

[Optimizasyon, sinyal ve görüntü örnekleri](../../docs/DESIGN_SIGNAL.md)

[Kontrol sistemleri ve makine öğrenmesi örnekleri](../../docs/CONTROL_LEARNING.md)

[Mühendislik, Türkçe ve İngilizce problem çözümü](../../docs/ENGINEERING_QUESTIONS.md)

[Kesin çözüm dalları, integral ve karşılaştırma testleri](../../docs/MATURITY.md)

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
| `x*exp(x)=-0.1` | İki gerçel Lambert W dalı. Karmaşık alanda tam sayı indisli aile. |
| `sin(x)=0.001*x` | Genlik sınırı ve türevin sıfırlarıyla monoton aralıklara bölme |
| `solve(a*x^4+b=0,x)` | Baş katsayının sıfır olduğu dal, gerçel işaret koşulları veya karmaşık kök ailesi |
| `bvp(0,2,0,1,0,0,16)`, `dae(-z,z-y,0,1,1,1,64)`, `heat(sin(pi*x),1,1,0.1,16,64)` | [Sayısal sınır problemleri, DAE ve ısı denklemi](#sayısal-diferansiyel-problemler) |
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
| `solve(a*x^2+b*x+c=0,x)` | Gerçel veya karmaşık bilinmeyeni açıkça belirtin. Polinom katsayılarıyla birinci ve ikinci derecede, baş katsayının sıfır olabildiği dallar da gösterilir. Serbest parametreler için çözüm formülü result alanındadır. |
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

- **Kökler.** Uygun gerçel polinomlarda (küçük rasyonellerle en çok 12, büyük rasyonellerle en çok 32. derece, ek varsayım yok) Sturm dizisi farklı kökleri sayar. `root_intervals` küçükten büyüğe sıralı rasyonel uç çiftleridir. Tek nokta bir kesin kökü gösterir. Aralıklar sayısal kök değerlerinin bütün basamaklarını garanti etmez. Kesin aritmetik sınırları aşılırsa aralık alanı atlanır.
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
## Denklem çözümü ve doğrulama

- `trace` yöntem seçimini, ara işlemleri ve doğrulama adımlarını içerir. Örneğin `sqrt(x+6)=x` için sağ tarafın negatif olamayacağı belirtilir. Karesi alınan denklemin −2 adayı bu yüzden elenir. Kalan 3 değeri özgün denklemde sınanır.
- Bir polinomun sayısal kök listesi Sturm aralıklarıyla uyuşmuyorsa çözücü katlı çarpanları ayırıp rasyonel aralıklarda büyük rasyonel işaret hesabıyla yeniden arar. Son değerler `f64` olarak aktarılır. Farklı köklerin bu türde ayırt edilemediği durumlarda kontrol başarısız olabilir.
- `sin(x)=m*x+b` ve `cos(x)=m*x+b` için m sıfırdan farklıysa sağ tarafın [−1,1] aralığında kalması gerekir. Çözücü bu sınırı kullanıcı aralığıyla kesiştirir. En çok 4096 periyot ve mutlak uç değeri 10¹⁰ olan aralıklarda kritik noktalara göre arar. Daha geniş alanlarda genel yöntemlere döner. Kayan noktalı kritik nokta kontrolü teğet kökleri kaçırabilir.
- `exp(m*x+b)=c`, `ln(m*x+b)=c` ve `x*exp(m*x+b)=c` uygun sabitlerle ters fonksiyona indirgenir. Karmaşık üstel ve Lambert W aileleri için örnek istek `{"input":"x*exp(x)=-0.1","domain":"complex"}`. Sonsuz aile `result` içinde gösterilir.
- `x^2=1;exp(x)=y` gibi sistemlerde kesin yöntemler sonuç vermezse en çok 8 değişken ve 16 denklem için çoklu başlangıç denenir. Ölçekli Levenberg–Marquardt yöntemi güven bölgesini gerçek ve öngörülen azalmaya göre günceller. Sembolik Jacobian hesaplanamadığında sonlu fark kullanır. Doğrulanan satırlar `variables` sırasıyla `components` içine yazılır. Sayısal örnekler `Partial` döner. Özellikle eksik belirlenmiş sistemlerde bunlar çözüm kümesinin tamamını temsil etmez.
- Rust çağrıları için `rustmath_core::solvers::solve_trust_region(f, jacobian, initial, atol, rtol, limit)` dikdörtgen sistemleri de kabul eder. Sayısal türev için ikinci argümana `|_| None` verin. Toleranslar satır ölçeğinde uygulanır. `residual_norm` özgün ölçekteki Öklid normudur. Tutarsız sistemlerde bir en küçük kareler durağan noktası bulunması tek başına yakınsama sayılmaz.

## Sayısal diferansiyel problemler

| İstek | Model ve çıktı |
| --- | --- |
| `bvp(p,f,a,b,A,B,n)` | −y″ + p(x)y = f(x), y(a) = A ve y(b) = B. Merkezi farkla x ve y sütunları. |
| `dae(f,g,a,b,y0,z0,n)` | y′ = f(t,y,z), g(t,y,z) = 0. İndis-1 için tutarlı başlangıçla geri Euler, g yalnızca t ve y içeriyorsa düzenli indis-2 için kısıtlı BDF2. Çıktı sütunları t, y ve z. |
| `heat(u0,k,L,T,n,m)` | uₜ = k uₓₓ, x ∈ [0,L], sıfır uç değerleri ve u(x,0) = u0(x). Geri Euler ile T anında x ve u sütunları. k, L ve T pozitif olmalıdır. |

Bölme sayıları n ve m, 2–512 aralığında tam sayılardır. Çözücü tüm bölme sayılarını ikiye katlayarak ikinci kez hesaplar. `components` ince ağdaki 2n+1 satırı içerir. `estimated_error` ortak düğümlerdeki en büyük mutlak farktır. Bu fark hata üst sınırı sağlamaz. Sonuç `Partial`, kanıt türü `Numeric` olur. Tekil veya kararsız eleme ve yakınsamayan zaman adımları çözüm olarak sunulmaz.

Örneğin `{"task":"bvp","input":"0,2,0,1,0,0,16"}` isteği −y″ = 2 ve y(0) = y(1) = 0 problemini çözer. Analitik karşılık y = x(1−x) olduğundan ince ağın 16. indisinde y ≈ 0.25 beklenir.

## Sistemlerde tüm gerçel kökler

`x^2+y^2=5;x*y=2` iki bilinmeyenli bir polinom sistemidir. Çözücü dört noktayı da bulur. Her satır `variables` alanındaki sırayı izler. Doğrusal olmayan sistemlerde iki ayrı eksiksizlik kontrolü vardır.

1. Uygun polinom sistemlerinde Gröbner elemesiyle bir h(u) polinomu ve her bilinmeyen için bir xᵢ = pᵢ(u) bağıntısı aranır. Tek koordinat çözümleri ayırmıyorsa yardımcı doğrusal birleşimler denenir. Çözücü katlı çarpanları ayırır, özgün denklemlerin ve yardımcı bağıntının yerine koyma sonrasındaki kalanlarını tam rasyonel aritmetikle sıfıra karşı sınar. Sturm aralıkları h'nin ayrı gerçel köklerini sayar. `trace` içinde bağıntılar ve aralıklar yer alır. `Certified` çözüm kümesinin eksiksizliğini ifade eder. `components` içindeki koordinatlar sayısal yaklaşımlardır. Bu yol 2–5 değişken, en çok 8 denklem, toplam 128 terim ve en çok 32. dereceden eleme polinomu ile sınırlıdır. Uygun bağıntılar bulunamazsa diğer yöntemler denenir.
2. `allroots(sin(x)=y;y=0,x=-7:7,y=-1:1)` kapalı dikdörtgende beş çözüm verir. Her değişkene ayrı alt ve üst sınır verilir. 1–4 değişken ve aynı sayıda denklem kullanılabilir. Aralık aritmetiğiyle otomatik türev alınır. Krawczyk görüntüsü kutunun kesin olarak içinde kalıyor ve daralma katsayısı 1'in altındaysa tek kök doğrulanır. Elenemeyen kutular bölünür. Polinomlarda uygun kesin noktalar doğrudan da sınanabilir.

`x^2+y^2=1;exp(x)=y` gibi sistemlerde aynı işaretli çift kuvvetlerin toplamı her bilinmeyeni sınırlıyorsa çözücü kapsayıcı bir kutuyu kendisi çıkarır. Bu örnekte iki gerçel çözümü de doğrular. Bu işlemle elde edilen sınırlar tüm gerçel çözümleri kapsar.

`allroots` için örnek JSON isteği `{"task":"allroots","input":"exp(x)=y;y=2,x=-2:2,y=-3:3"}` biçimindedir. Satır i ve sütun j için `solution_boxes[i][j]` ilgili koordinatın alt ve üst sınırlarını verir. Sütunlar sınırların yazılma sırasındadır. Kutu uçları sonlu makine sayılarıdır. Aritmetik işlemler, 1–16 arası pozitif tam sayı kuvvetleri, sin, cos, exp, ln ve sqrt desteklenir. Trigonometrik ve üstel aralık değerlendirmesinde mutlak argüman sınırı 512'dir.

Arama en çok 8192 kutu ve 55 bölme derinliği kullanır. Sınırdaki kökler, tekil Jacobian, kutuplar, tanım kümesi sorunları ve sürekli çözüm kümeleri belirsiz kutular bırakabilir. Bu durumda doğrulanan kutular varsa `Partial`, yoksa `Unknown` döner. Yalnız bütün bölge incelenip elenmişse `NoSolution` döner. Sınırlı bir arama dışarıda kök bulunmadığını göstermez.

## Çok değişkenli ve örtük DAE

- `dae_system(f1;f2,g1;g2,a,b,y=1;v=2,z=0;w=0,n)` için y′=f1, v′=f2 ve g1=g2=0'dır. Cebirsel başlangıçlar çözüm tahminidir. Çözücü y ve v değerlerini koruyup z ve w değerlerini kısıtlarla tutarlı hale getirir. Örnek olarak `dae_system(-z;-w,z-y;w-v,0,1,y=1;v=2,z=0;w=0,32)` girilebilir.
- `dae_implicit(2*p+z;z-y,0,1,y=1,p=0,z=0,32)` için p=y′, 2p+z=0 ve z=y'dir. Çıktı sütunları t, y, p, z sırasındadır. Birden çok türev değişkeni aynı sıradaki durum değişkeniyle eşleşir. Denklem sayısı türev ve cebirsel değişken sayılarının toplamı olmalıdır.

İki işlemde de diferansiyel durumlar ve cebirsel bilinmeyenlerin toplamı en çok 8 olabilir. Zaman ve örtük biçimde ayrıca adlandırılan türevler bu sayıya girmez. İlk adım geri Euler, devamı ikinci mertebeden geri fark (BDF2) kullanır. Dal seçimi başlangıç tahminlerine bağlıdır.

### İndis-2 ve indis-3 kısıtları

Çözücü düzenli Hessenberg biçimindeki sistemlerde gerekli türev sayısını satır bazında belirler. y′ = f(t,y,z) sisteminde bir kısıt h(t,y) cebirsel değişkenleri içermiyorsa toplam türev Dh = ∂h/∂t + (∂h/∂y)f hesaplanır. Dh cebirsel değişkenleri içermiyorsa bir kez daha türev alınır. Her satırın son denklemiyle oluşturulan cebirsel Jacobian tersinir, alt düzey kısıtların durum gradyanları bağımsız olmalıdır. Doğrudan cebirsel satırlar ile bir ve iki türev gerektiren satırlar birlikte kullanılabilir.

| Örnek | Denetlenen sonuç |
| --- | --- |
| `dae(z,y-t^2,0,1,0,0,12)` | İndis-2. y=t² ve z=2t. |
| `dae_system(-x+z;-y+z,x+y-1,0,1,x=1;y=0,z=0,32)` | İndis-2. x+y=1 korunur, z=1/2. |
| `dae_system(v;z,x-sin(t),0,1,x=0;v=1,z=0,16)` | İndis-3. x=sin(t), v=cos(t), z=−sin(t). |
| `dae_implicit(p-v;q-z;x-t^2,0,1,x=0;v=0,p=0;q=0,z=0,12)` | İndis-3. p=x′=v, q=v′=z=2. |
| `dae_system(u;v;-z*x;-z*y-9.81,x^2+y^2-1,0,1,x=1;y=0;u=0;v=0,z=0,32)` | Birim uzunluklu sarkaçta x²+y²=1 ve xu+yv=0 korunur. |

Varsayılan olarak verilen diferansiyel durumlar korunur. Özgün veya türevden gelen gizli kısıtlara uymayan başlangıçlar reddedilir. Cebirsel değerler ve örtük biçimin türev değerleri ilk tahminlerdir. Başlangıç durumunu da düzeltmek için yüksek indisli isteğin sonuna `project` ekleyin. Örneğin `dae_system(v;z,x-t^2,0,1,x=0.01;v=0.1,z=0,12,project)` başlangıçta x ve v değerlerini sıfıra getirir. Bu işlem yerel bir izdüşümdür. En yakın küresel çözümü garanti etmez.

Her adımda indirgenmiş denklemlerle birlikte özgün ve gizli kısıtlar çözülür. Ayrık durum güncellemesindeki yardımcı düzeltme çarpanları çıktıdaki fiziksel cebirsel değişkenlerden ayrıdır. `trace` türetilen denklemleri, başlangıç düzeltmesini, belirlenen indisi ve iki ağdaki en büyük ölçeklenmiş kısıt kalanını gösterir. `estimated_error` iki ağın farkıdır. Sayısal sonuçlar `Partial` olarak sunulur.

Düzgün türevlenebilen bağıntılar gerekir. Örtük indis-3 için konum türevinin durumlarla bağıntısı doğrudan veya sabit katsayılı doğrusal bir polinom satırından çıkarılabilmelidir. Genel örtük sistemlerin otomatik indis ayrıştırması ve tekil geçişler desteklenmez. Yarı açık `dae_system` için son argüman olarak `high` eklenirse kısıt başına en çok altı toplam türev alınır. Örneğin `dae_system(v;w;z,x-t^3,0,1,x=0;v=0;w=0,z=1,8,high)` indis 4 örneğidir. Yöntem arka planı için [Hairer, Differential-Algebraic Equations](https://www.unige.ch/~hairer/poly-sde-mani.pdf#page=35) bölümüne bakın.

## Kaynak terimli ve iki boyutlu PDE

| İşlem | Model ve örnek |
| --- | --- |
| `heat(u0,s,A,B,k,L,T,n,m)` | uₜ=k uₓₓ+s(x,t). Örneğin `heat(x,1,t,1+t,1,1,0.25,8,16)` için u=x+t olur. |
| `wave(u0,v0,s,A,B,c,L,T,n,m)` | uₜₜ=c² uₓₓ+s(x,t), başlangıç hızı v0(x). Örneğin `wave(sin(pi*x),0,0,0,0,1,1,0.25,16,16)`. Merkezi farkın kararlılığı için cΔt/Δx ≤ 1 gerekir. |
| `poisson(f,g,Lx,Ly,n)` | [0,Lx] × [0,Ly] üzerinde −Δu=f ve sınırda u=g. Örneğin `poisson(-4,x^2+y^2,1,2,8)` için u=x²+y² olur. |

Isı ve dalga problemlerinde A(t) ve B(t) sol ve sağ uç değerleridir. Başlangıç profili bu uçlarla uyumlu olmalıdır. n uzay ve m zaman bölme sayısıdır. T anındaki profil döner. Poisson çözümünde n her yönde 2–64 arasında seçilir. Beş noktalı fark sistemi matrisi kurmadan eşlenik gradyanla çözülür ve kalan yeniden hesaplanır. Çıktı (2n+1)² adet x, y, u satırıdır. Aynı y için önce x artar. Her üç yöntemde de iki ağ arasındaki fark yaklaşık bir hata göstergesidir.
