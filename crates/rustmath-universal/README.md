# RustMath Universal Solver

Bu paket RustMath çalışma alanının bir üyesidir. `cargo test --workspace` çözücü ve referans testlerini de çalıştırır. Qt araçlarında **Otomatik** komutu, MathSheet belgelerinde tek bilinmeyenli denklemler aynı çözüm motorunu kullanır. Python ve WebAssembly bağlayıcıları `solve_universal_json` ile formül veya JSON isteği alır ve JSON metni döndürür. Tarayıcı WASM hedefinde zaman aşımı denetimi yoktur.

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

## Yanıtın yorumlanması

- status işlem durumudur. Solved ve NoSolution için çıkış kodu 0, Invalid için 2, Partial, Unknown, Unsupported ve Rejected için 3. NoSolution yalnızca yokluk gösterildiğinde kullanılır. Rejected bağımsız denetimde çelişki bulunduğunu belirtir.
- evidence ayrı bir alandır. Exact kesin aritmetik, Certified çekirdek tarafından doğrulanan yuvarlama, Symbolic sembolik özdeşlik kontrolü, Sampled noktasal kontrol, Numeric yaklaşık sonuç, Unchecked doğrulanmamış sonuçtur. Sayısal kök kontrolü matematiksel eksiksizlik ispatı sağlamaz.
- result sunum metnidir. value sonlu f64 aktarımıdır. Hassasiyet gerektiğinde result ile roots[].exact kullanın. digits sertifikalı değerlendirmede virgülden sonraki basamak sayısıdır. Varsayılan 16, üst sınır 1000. roots benzersiz kökleri, assignments kesin sistem yanıtlarını, conditions kısıtları, trace seçilen yöntemleri, reason ve message sorunun kaynağını taşır. Köklerin katlılıkları kesin çarpanlar için trace içindedir.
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
