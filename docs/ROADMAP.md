# RustMath geliştirme planı

[İlk üç paketin durumu ve sıradaki işler](#güncel-plan) belgenin sonundadır.
Aşağıdaki WP numaraları ve tarihli turlar çekirdeğin geliştirme geçmişini gösterir.
Evrensel çözücünün paket numaraları ayrı bir sırayı izler.

## Kabul kapısı (her WP için)

1. `cargo test --workspace --exclude rustmath-qt` ve `cargo clippy ... -- -D warnings` temiz.
2. Paketin kendi test dosyası; beklenen değerler bağımsız kaynaktan (ders kitabı, mpmath/scipy, elle hesap).
3. Kör test: yazarın görmediği en az 20 örnek, sayısal doğrulama (türev ↔ sonlu fark, integral ↔ türevi,
   kök ↔ yerine koyma, ODE ↔ denkleme koyma, dönüşüm ↔ sayısal integral).
4. Yanlış sonuç yerine açık Türkçe hata. Tanım kümesi genişletilmez (`x/x` sadeleşmez).
5. Worksheet ve Calculus belge biçimleri uyumlu kalır.

## 24 Aralık 2026 — Beşinci tur: yanlış sonuçlar ve belirli integraller

- **Birimler.** `\frac` ve kök içinde birim sözcükleri korunur: `\frac{12 kN}{300 mm^2}` 40 MPa'dır, `m s` metre çarpı saniyedir, `ms` milisaniyedir. Sayıdan sonra yazılan birim, harfleri değişken olarak tanımlıyken de birimdir. Ekranda düzenlenen formülde sözcük aralığı bulunmadığı için bitişik harfler en uzun birim olarak okunur.
- **Denklemler.** Çok küçük veya çok büyük sabitler (`e^{-x}=10^{-60}`) artık `∅` vermez. Salınan denklemlerde yalnız taranan aralığın kökleri yazılır; köklerin biriktiği durum ayrıca belirtilir. Katsayılardaki `i` sanal birimdir. `--to eval` eşitliğin iki yanını karşılaştırır.
- **Belirli integraller.** Sınırlı kökler aralık aritmetiğiyle ispatlanır. Cebirsel genlikli salınan sonsuz kuyruklar (`sin²x/x²`, `cos x/(1+x²)`) yarım periyotların hızlandırılmış toplamıyla hesaplanır, sönmeyenler ıraksak sayılır. İç içe integraller çarpım kuralı kullanır. Dar üstel tepeler (`e^{-10⁶(1-x)}`) artık atlanmaz.
- **Kalan.** Salınan üstel veya logaritmik genlikler, uç noktada sonsuz hızlı salınım (`sin(1/x)`), dörtten çok katlı integraller.

## 24 Aralık 2026 — Dördüncü tur: zor integraller ve homojen olmayan PDE'ler

- **İntegraller.** `risch/curve.rs`, `R(t)·√P(t)` biçimine inen integralleri Hermite indirgemesiyle çözer; `t`, `x` veya doğrusal argümanlı bir trigonometrik, hiperbolik ya da üstel fonksiyondur. Derece ≤ 2 logaritma ve arktanjant, 3 ve 4 eliptik integral verir. Üçüncü tür için `EllipticPi(n,φ,m)` eklendi. Ters fonksiyonlar, logaritmalar ve `xⁿ` çarpanları kesin parçalı integrasyonla iner; gerçel basit kutuplarda dilogaritma kullanılır. Her sonucun türevi, gerekirse yüksek hassasiyetle, örnek noktalarda denetlenir.
- **Ölçüm.** Rubi'den 1000'er soruluk üç örneklem (tohum 1, 2, 7): %79,4, %81,6, %78,0; yanlış yok. Geliştirmede yalnız ilk örneklem incelendi. Önceki motor aynı kuralla 1. örneklemde %47,3, 7. örneklemde %45,5 verir. `rubi.py` artık ara değerleri karmaşık olan noktaları saymaz ve 60 basamakla kıyaslar.
- **PDE.** Aralıkta ısı ve dalga denklemleri zamana bağlı değer, akı ve Robin verisi ile kaynak terimini, dikdörtgende Poisson denklemi karışık kenarları kabul eder. Yarı sonsuz ortamda sabit başlangıç değeri gerekir. `--at` sayısal çözücüsü de kaynak ve homojen olmayan uç verisi alır.
- **Kalan.** `1/3`, `1/4` kuvvetli kökler (hipergeometrik), karmaşık kutuplu üçüncü tür eliptik integral, dört karmaşık dal noktası, hipereliptik integraller, karmaşık kutuplu dilogaritma, `Li₃`. Üç ve daha çok değişkenli kutularda homojen olmayan yüzler.

## 24 Aralık 2026 — Üçüncü tur: güvence, çözüm aileleri, yeni alanlar

- **Bağımsız karşılaştırma.** `tools/oracle/check.py` rastgele soruları SymPy, mpmath ve python-flint ile, `stats.py` istatistiği SciPy ile kıyaslar. 6000 soruluk son koşuda yanlış yanıt yok. `ode.py` kendi ders kitabı kümemizde 61/62, `rubi.py` Rubi'den 1000'er soruluk iki örneklemde %47,3 ve %50,0 başarı verir; ikisinde de yanlış yoktur. Rubi kalanında motor çözemediğini söyler. Ters hiperbolik (%8) ve ters trigonometrik (%11) bölümler en zayıf yerlerdir. Kamke kümesi kullanılmadı.
- **Sonuç denetimi.** `--check` sonucu türev, yerine koyma veya sayısal yolla sınar ve etiketini yazar. Her hedefte yoktur.
- **Denklemler.** Trigonometrik denklemler `2πk` aileleriyle, parametreli ikinci derece denklemler `a=0` durumuyla çözülür. `cad.rs` iki değişkenli polinom ve daha çok değişkenli doğrusal eşitsizlik sistemlerini çözer; üç ve daha çok değişkenli doğrusal olmayan sistemler kapsam dışıdır.
- **Parçalı integral ve matris.** `|p|`, `max`, `min`, `floor` parçalara ayrılır. İç kırılma noktasında tekillik varsa eski tekillik yolu kullanılır. `Aⁿ` ve `e^{tA}` kesin hesaplanır.
- **ODE ve PDE.** Kovacic yönteminin 1. ve 2. durumu yalnız rasyonel kutuplarda; 3. durum yok. Gecikmeli denklemler adım yöntemiyle çözülür. Burgers, KdV, Fisher ve sine-Gordon için ilerleyen dalga aileleri verilir; bunlar genel çözüm değildir. `fem.rs` aralık ve dikdörtgende doğrusal elemanlar kullanır.
- **Özel fonksiyonlar ve sayılar.** pFq, eksik gama ve beta, dik polinomlar; LLL, tam sayı bağıntısı, minimal polinom; Pell, elips ve Pisagor türü Diophantine denklemleri; eliptik eğride burulma ve nokta sayısı. Genel Diophantine çözücü ve eğri rankı yoktur.
- **Olasılık ve istatistik.** Bağımsız değişkenlerin momentleri ve olasılıkları; z, t, F, ANOVA, ki-kare ve KS testleri. Bağımlı değişken ve ortak dağılım yoktur.
- **Vektör ve tensör.** `--to nabla`, `metric`, `contract`. `∇` yazımı yalnız bu araçta okunur, genel ayrıştırıcıda değil.
- **Mühendislik.** `uncertainty` birinci mertebe yayılımdır, birimleri ve korelasyonu korur, doğrusal olmayan durumda uyarır. `sensitivity` ve `codegen` (Rust, C++) eklendi.
- **Kullanım.** `--time-limit` süre dolunca sonuç yerine hata ve çıkış kodu 4 verir; kitaplıkta `limits::run` ve `Cancel` vardır. Çözülemeyen parametreli integralde denenen parametre değerleri gösterilir. `forms` aynı ifadeyi farklı biçimlerde yazar. `factor`, `apart`, `together` sadeleşen paydanın koşulunu (`x + 1 ≠ 0`) artık yazar.
- **Arayüz.** Yeni araçlar komut satırı ve kitaplıktadır; Studio'ya bağlanmadı.

## 24 Aralık 2026 — İkinci matematik turu

- **Cebir.** İki değişkenli homojen polinomlar tek değişkene indirilir. Diğer küçük polinomlarda seyrek özdeşlikler ve karma tabanlı Kronecker dönüşümü kullanılır. Çarpım rasyonel katsayılarla doğrulanır. İşaret, toplam dereceye ve ardından alfabetik değişken sırasındaki üs vektörüne göre seçilir. Kronecker araması 64 katsayı, ortak kuvvet çıkarıldıktan sonra 16. derece ve 8192 seçimle sınırlıdır. Genel indirgenemezlik garantisi yoktur.
- **Limitler.** Üstel oranlarda logaritmanın baskın katsayısı, kök farklarında ilk düzeltme hesaplanır. `x floor(1/x)` için sıkıştırma, sürekli ve sınırsız fazlı belirli sinüs ve kosinüs çarpımları için iki alt dizi kullanılır. İşlem, ağaç boyutu ve türev sınırları vardır. Genel Gruntz algoritması henüz yoktur.
- **İntegraller.** Uç değer farkından önce payda kökleri ve negatif kuvvetler denetlenir. Rasyonel kökler ve kalan ikinci derece çarpanlar desteklenir. Ortak sıfırların mertebeleri hesaba katılır. Uygun parçalarda değişken tekilliğe taşınarak tanh-sinh uygulanır. Cebirsel kuyruklarda üs en az −1 ise integral ıraksaktır. Çözülemeyen paydalarda karar verilemeyebilir. Belirsiz integralin tanım koşulu hesap ağacında korunur ve komut satırında ayrı gösterilir.
- **Seriler.** Kosinüs toplamında Fourier özdeşliği, sonlu polinom toplamında `S(n)-S(n-1)=p(n)` ve geometrik toplamda `r=1` dalı kullanılır. Sıfıra gitmediği kanıtlanan terimler ıraksama gerekçesiyle bildirilir. Giderilebilir bölüm için yeni Taylor yolu paydanın ilk sekiz derecesini tarar ve 30. dereceye kadar denetimli rasyonel aritmetik kullanır.
- **Tanım kümeleri.** `sqrt(x)<x` için sınır adayları özgün eşitsizlikle sınanır. İki kök, iki mutlak değer veya iki logaritmalı denklemlerde işaret koşulları ikinci derece irrasyonel köklerde de denetlenir. `ln(ct)` dönüşümü pozitif sayısal `c` için desteklenir.
- **Birimler ve gösterim.** Kulon `C`, santigrat `degC` veya `°C` ile yazılır. Bileşik sıcaklık birimleri fark ölçeğindedir. Negatif büyüklüğün gerçel karekökü reddedilir. Trigonometrik fonksiyonun üzerindeki `−1` ters fonksiyondur. Çarpmaya göre ters için `(\sin x)^{-1}` kullanılır.

## 24 Aralık 2026 — Matematik çekirdeği

- **Limitler.** Parçalı ifadeler, taban ve tavan, işaret ve mutlak değer için tek taraflı dallar özyinelemeli seçilir. Pozitif sonsuzda baskın terimler `x^(ax) exp(bx) x^c ln(x)^d ln(ln x)^e` sırasıyla karşılaştırılır. Eşit mertebede iptal olursa diğer yöntemler denenir. Monik kök farklarında ilk düzeltme kesir olarak korunur. `a>0` için `(a^x-1)/x` sıfırda `ln(a)` verir.
- **Toplam ve integral.** `sin(n)/n` toplamı Fourier serisinden, `1/n^p` ve `1/(n ln^p n)` kuyrukları integral ve Euler–Maclaurin düzeltmesinden hesaplanır. Logaritmalı seriye en erken `n=2` ile başlanır. Sonlu aralıkta doğrusal argümanlı sinüs ve kosinüs doğrudan hesaplanır. İntegrallenebilir gerçel kuvvetler iç tekillikte ikiye ayrılır.
- **Sayısal yöntemler.** Doğrusal çözümde küçük bileşenler korunur. Regresyonun merkezî momentleri ölçeklenir. Hermite ve Smith işlemleri tam sayı taşmasında hata döndürür. RK45 olayları için Dormand–Prince ara değerleri, yön süzgeci ve ortak uç denetimi eklendi.
- **Cebir ve kümeler.** Çarpanlar üslerden önce ayrılır. Seyrek polinomların çarpanları tam aritmetik ile geri çarpılarak sınanır. `\{x \mid x^2<4\}` ve `\{x : x^2<4\}` eşitsizlik tablosunu kullanır. Tam sayı kesişimi 100 000, indisli birleşim ve kesişim 10 000 adımla sınırlıdır.
- **Diferansiyel denklemler.** `(x²+k)y′+xy=q` için `k>0` ve sabit `q` durumunda karekök çarpanı, `y′=f(ax+by+c)` için ayrılabilir denkleme dönüşüm, `M dx+N dy=0` biçimi ve sabit katsayılı denklemlerde gecikmeli birim basamak ve darbe desteği eklendi. Çözüm, mevcut integral ve ters Laplace kurallarının kapsamına bağlıdır.
- **Seri, dönüşüm ve denklemler.** `x/(exp(x)-1)` için biçimsel seri bölmesi, `sin(t)/t` ve `ln(t)` için Laplace dönüşümü eklendi. Mutlak değer, karekök ve logaritma denklemlerinden elde edilen birinci ve ikinci dereceden polinomların rasyonel kökleri işaret koşullarından geçirilir.

## WP11 — Cebir çekirdeği
- Kübik için kesin Cardano (Δ>0 kök ifadesi, Δ<0 trigonometrik biçim), dördüncü derece için Ferrari.
- ℚ üzerinde çarpanlara ayırma: kare-serbest ayrışım + rasyonel kök + Kronecker (derece ≤ 8), çok değişkenli
  ikinci dereceden biçimler.
- CLI: `--to factor`, `--to expand`, `--to apart`, `--to together`, `--to collect`.
- **Yapıldı:** Cardano (rasyonel √Δ'de `1 + ∛6` gibi sade biçim), trigonometrik kübik, Ferrari, ℚ üzerinde çarpanlara
  ayırma (derece ≤ 16), çok değişkenli ve homojen çarpanlar, `factor/expand/apart/together/collect` CLI hedefleri,
  adım adım çözümde ikinci derece kökleri kesin (`−2 ± √3`).

## WP12 — Sadeleştirme 2
- Toplamlarda kesirleri birleştirme (`together`) ve ortak çarpan çıkarma; `x/√(1+x²)` türevi → `(1+x²)^{-3/2}`.
- İç içe kök açma: `√(a+b√c) = √m + √n`.
- trigsimp: çift/yarım açı, toplam-çarpım, `1+tan² = sec²`; log kuralları varsayımlarla (`assumptions.rs`).
- **Yapıldı:** `together`, iç içe kök açma (`√(3+2√2) = 1+√2`), `sin²+cos² = 1`, `2 sin x cos x = sin 2x`.
- **Yapıldı (2):** `1+tan² = sec²`, `sin x cos y + cos x sin y = sin(x+y)`.
- **Yapıldı (3):** varsayımlı logaritma birleştirme ve açma (`--to logcombine`, `--to logexpand`, `--assume "x>0"`); pozitifliği
  kanıtlanmayan terim olduğu gibi kalır.
- Tanım kümesini genişleten `sin 2x / cos x → 2 sin x` bilerek yapılmaz.

## WP13 — Denklem, eşitsizlik, küme eksikleri
- Trigonometrik ve üstel eşitsizlikler (periyodik aralık aileleri, monoton dönüşüm).
- İrrasyonel aralık uçlarını kesin yazma (`1 ± √2`).
- Polinom sistemlerinde karmaşık çözümler; Gröbner sonuçlarında kök ifadeleri.
- Karışık parantezli aralıklar `[a,b)`, `ℕ`, `ℤ` kümeleri, küme üyeliği.
- **Yapıldı:** periyodik trigonometrik ve üstel eşitsizlikler, kesin aralık uçları, `[a,b)`, `ℕ`, `ℤ`, tümleyen.
- **Yapıldı (2):** polinom sistemlerinde kesin karmaşık çözümler, `x = ±a + 2kπ` yazımı.

## WP14 — Matris 2
- Adlı matris değişkenleri (`A := …` worksheet tanımları).
- 3×3/4×4 kesin özdeğerler (karakteristik polinom + WP11 kapalı formlar).
- Jordan biçimi, matris fonksiyonları `sin/cos/log/√` (Schur–Parlett / özdeğer ayrışımı).
- **Yapıldı:** QR özdeğer takılmasında karakteristik polinoma düşen doğrulama (eski hata: `[[1,2,0],[0,1,3],[1,0,1]]`
  için λ = 1,1,1; 400 rastgele matriste numpy ile 400/400), 3×3/4×4 kesin özdeğerler, `sin/cos/tan/sinh/cosh/tanh/√/log`
  matris fonksiyonları (scipy ile 49/49, negatif özdeğerde gerçel kök/log uydurulmaz).
- **Yapıldı (2):** `A := …; A^{-1}B` programları, `\operatorname{jordan}`, `x⁴+1` köklerinin kesin biçimi.

## WP15 — Analiz 2
- Çok değişkenli limitler (yol testleri + kutupsal koordinat).
- Genel yollarda kontur integralleri, kalıntıların kesin hesabı.
- Mellin, Hankel dönüşümleri; tablo dışı ters Laplace için Bromwich sayısal ters dönüşüm.
- Risch-lite: temel olmayan integralleri tanıma (`∫e^{x²}` → `erfi`, `∫sin x/x` → `Si`) ve "temel kapalı form yok" kanıtı
  (Liouville testi, basit durumlar).
- **Yapıldı:** belirli integral ve sonsuz seri/çarpımların kapalı form tanıması (`--to closed`: π²/6, π⁴/90, π⁶/945,
  ζ(3), G, ln 2, Wallis 2/π, π coth π …), sonsuz seri ıraksama tespiti, `∫e^{x²}` → `erfi`.
- **Yapıldı (2):** çok değişkenli limitler, genel yollarda kontur integrali, Mellin/Hankel, dilogaritma ve eliptik integraller,
  `1/√(s²±a²)` ve `e^{-k√s}` ters Laplace dönüşümleri, `ψ⁽ⁿ⁾(x)`.
- **Yapıldı (3):** Risch karar yordamı (`--to risch`): Q(x) üzerinde iç içe log/üstel kuleler, trigonometrik girdi, tek karekök
  `√P(x)` ve Chebyshev ölçütü. Sonuç temel integral, "temel kapalı form yok" kanıtı ya da `Undecided` olur.
- **Yapıldı (4):** tablo dışı sayısal ters Laplace (`--to ilaplace --at t`); iki bağımsız kontur anlaşmazsa değer verilmez.
- **Yapıldı (5):** Risch'te karışık kuleler: rasyonelleştiren dönüşümler (`√x eˣ`, `√(1+eˣ)`) ve aşkın kule üzerinde tek kök
  (`√(sin x)` kanıtı, `√(tan x)` integrali). Sembolik parametreler geçerlilik koşuluyla (`xⁿ`, `n ≠ −1`); kanıtlar yalnız genel
  parametreler içindir.
- **Yapıldı (6):** sonsuz kutuplu ters Laplace (`1/(s sinh s)`, `1/(s − e^{-s})`): gecikme açılımıyla her `t` için kesin sonlu
  toplam, sembolik toplam ve `--at`. Sıçrama noktası, delta içeren ve nedensel olmayan dönüşümler reddedilir.
- **Kalan:** bağımsız birden çok kök ve genel cebirsel uzantılar (`x/√(sin x)`, `√(x + eˣ)`), pozitif cinsli eğrilerde torsiyon
  testi, `1/(√s sinh √s)` türü difüzyon dönüşümlerinin sembolik serisi (sayısal değer `--at` ile var), dağılımsal ters dönüşümler.

## WP16 — ODE 2
- Airy/Bessel tipi denklemler özel fonksiyon çözümleriyle; Frobenius seri çözümleri.
- Lineer sistemlerde tekrarlı karmaşık özdeğerler (Jordan blokları).
- Ayrılabilir PDE'ler: ısı, dalga, Laplace (dikdörtgen bölge, Fourier serisi).
- **Yapıldı:** Airy (`y'' = (ax+b)y`), Bessel J/Y ve I/K, `u'' + a xᵐ u = 0`, Legendre P/Q, Riccati → Airy/Bessel
  (`y' = y² + x`, `y' = x² + y²`), mertebe düşürme (y veya x içermeyen 2. mertebe). Özel fonksiyonlar scipy ile 13/13.
- **Yapıldı (2):** Frobenius ve Taylor seri çözümleri (`--to ode-series`), tekrarlı karmaşık özdeğerler, `y'' = a y³ + b y` ve sarkaç
  (Jacobi fonksiyonları), PDE'ler (`--to pdsolve`: taşınım, Burgers tipi, ısı, dalga, Laplace).
- **Yapıldı (3):** değişken katsayılı lineer sistemler (değişmeli, üçgensel, Euler, skaler indirgeme, parametrelerin değişimi;
  kapalı form yoksa etiketli Taylor serisi ve denetimli RK45).
- **Yapıldı (4):** çok boyutlu ısı, dalga, Laplace, Poisson ve taşınım denklemleri (kutu bölgede karma sınır koşulları, tüm uzayda
  Gauss çekirdeği ve düzlem dalgalar).
- **Yapıldı (5):** değişken katsayılı lineer PDE'ler: Sturm–Liouville serileri (Bessel, küresel, Legendre, Hermite, Laguerre,
  Chebyshev, Euler), zamana bağlı katsayılar, Black–Scholes ve OU, kutupsal Laplace, kaynaklı karakteristikler. `--at` kesin çözümü
  noktada hesaplar; kapalı form yoksa iki şemayla denetlenmiş, `SAYISAL` etiketli değer verir.
- **Yapıldı (6):** açık skaler ODE çözümlerinin Lean 4 ispatı (`--to lean4-dsolve`): türevler, denklem ve başlangıç koşulları.
- **Kalan (Lean):** örtük çözümler, lineer sistemler, özel fonksiyonlu çözümler, teklik.
- **Kalan:** çok boyutlu kutularda homojen olmayan yüzler, genel Kirchhoff başlangıç verisi, silindirik halkada özfonksiyonlar, değişken katsayılı genel operatörlerde kapalı form (sayısal değer yalnız sonlu aralıkta).

## WP17 — Sertifikalı hassasiyet
- atan, asin, acos, sinh ailesi, Γ, erf için aralık aritmetiğiyle kanıtlı kapsama (certified mode).
- **Yapıldı:** arctan, arcsin, arccos, arccot, atan2, sinh/cosh/tanh/coth/sech/csch, arsinh/arcosh/artanh, cot/sec/csc,
  log₂, log_b, erf, erfc, Γ (x! ve negatif kesirli x dahil), Beta, hypot; 40 basamakta bağımsız referansla 21/21.
- **Yapıldı (2):** γ, Si, Ci, Ei, E₁, li, ζ, Bessel J/Y/I/K, Airy ve türevleri.
- **Yapıldı (3):** polilogaritma, gerçel Lambert W dalları, tam ve eksik eliptik integraller, Jacobi sn/cn/dn.

## WP18 — Adlandırma ve arayüz
- `\operatorname{Ai}'(x)`, `\operatorname{Bi}'(x)`, `\psi^{(n)}(x)` LaTeX adları ve gidiş-dönüş.
- Yeni CLI hedeflerinin (`sets`, `matrix`, `dsolve`, dönüşümler, `factor` …) Qt uygulamasına bağlanması.
- **Yapıldı:** `\operatorname{Ai}'(x)`, `\operatorname{Bi}'(x)` yazımı ve geri okunması.

- **Yapıldı (2):** `\psi^{(n)}(x)` yazımı; Studio CAS panelinde 16 yeni işlem (dif. denklem, seri, KDD, dönüşümler, kapalı form,
  matris programı, küme, 30 sertifikalı basamak).

## WP19 — Kalite kapıları
- Özellik tabanlı fuzz: rastgele ifade üret → türev/sonlu fark, integral/türev, tidy/sayısal eşitlik.
- Performans ölçümleri (büyük polinom, 100 basamak, 50×50 matris) ve CI'da regresyon eşiği.
- **Yapıldı:** `tests/fuzz_properties.rs`, `tests/performance.rs`; özyinelemeli çözücüler geniş yığınlı iş parçacığında çalışır.

## Güncel plan

24 Aralık 2026 · İncelenen yerel `main` sürümü `35545d5`. Aşağıdaki sıra bir geliştirme önerisidir. Bir özelliğin çekirdekte bulunması, evrensel çözücüden erişilebildiği veya sonucunun bağımsız doğrulandığı anlamına gelmez.

### Tamamlanan kapsam

| Paket | Yerel commit | Teslim edilenler |
|---|---|---|
| 1 | `6a66f72` | Ortak istek, yöntem seçimi, durum ve kanıt düzeyi, varsayımlar, 1.000 referans vakası, CLI, Qt, Python ve WASM bağlantıları |
| 2 | `98ef7cf` | Parametreli doğrusal ve ikinci derece denklemler, aralıklı kök arama, eşitsizlik ve sistemler, yönlü limitler, uygunsuz integraller, ODE başlangıç koşulları ve sınırlı optimizasyon |
| 3 | `35545d5` | Matris programları, gradyan, Jacobian, Hessian, çok değişkenli limitler, seriler ve dönüşümler. Uygun girdilerde Sturm aralıkları ve kesin cebirsel kontroller |

[Kullanım ve doğrulama sınırları](../crates/rustmath-universal/README.md) · [İkinci paket testleri](../crates/rustmath-universal/tests/package_two.rs) · [Üçüncü paket testleri](../crates/rustmath-universal/tests/package_three.rs)

Son tam RustMath koşusunda 603 test geçti. Harici Lean/Mathlib gerektiren 12 test atlandı. 1.000 referansın tamamı beklenen durumla eşleşti. Dağılım 900 çözüm, 40 çözümsüzlük, 40 kısmi sonuç ve 20 geçersiz girdidir. Bu oran genel çözme başarısını ölçmez. Yeni alanların testlerini bu kümeden ayrı raporlayın.

### Önce bekleyen değişiklikleri ayır

- [ ] `codex/accuracy-six` dalındaki `cc2960c` değişikliklerini güncel çekirdekle karşılaştır. FEM yakınsaması, limit ve Laplace kontrolleri, korelasyon ve F dağılımı kuyrukları için regresyon testlerini çalıştır. Çakışan düzeltmeleri iki kez uygulama.
- [ ] `claude/unit-boxes` çalışma ağacındaki birim altyapısını incele. `rustmath-units` henüz `main` içinde yok. Sıcaklık değeri ve farkı ayrımını (`4fa807f`) bu altyapıyla birlikte doğrula. Geçici test anlık görüntüsünü (`179f1e7`) doğrudan birleştirme.
- [ ] `claude/pde-integrals` çalışma ağacındaki yerel değişikliklerle ana dalda bulunan integral ve PDE düzeltmelerini karşılaştır. Yalnız eksik ve test edilmiş değişiklikleri taşı.
- [ ] MathSheet deposunda çözücü bağlantısını diğer yerel değişikliklerden ayır. Kaydetme, yeniden açma, denklem ağacı ve kısmi sonuç uyarısını doğrula. RustMath ve MathSheet için birbiriyle uyumlu sürümleri kaydet.

### Paket 4 — Sonuçların bağımsız doğrulanması

Öncelik, [işlem yönlendiricisinde](../crates/rustmath-universal/src/plan.rs) ve [ileri işlemlerde](../crates/rustmath-universal/src/advanced.rs) hâlâ `Partial` veya `Unchecked` dönen sonuçlardır. İlk iş aşağıdaki ilk satırdır.

| Sıra | Geliştirme | Kabul ölçütü |
|---|---|---|
| 4.1 | Matris sonuçları | Ters için birim matris, ayrışımlar için yeniden çarpım, özçiftler için kalan denetimi. Tekil ve kötü koşullu örnekler ile bozulmuş sonuçlar sınanır. |
| 4.2 | Fourier, Z, Mellin ve Hankel dönüşümleri | Yakınsama koşulları kaydedilir. Desteklenen çiftler bağımsız örneklerle sınanır. Aynı kuralın tersini uygulamak tek başına yeterli sayılmaz. |
| 4.3 | Eşitsizlikler ve doğrusal olmayan sistemler | İrrasyonel uç, kutup, açık veya kapalı sınır ve sahte kök örnekleri denetlenir. Her aday özgün ilişkilerde sınanır. |
| 4.4 | Kök izolasyonu | Mevcut 12. derece ve sabit genişlikli rasyonel aritmetik sınırlarının ötesinde büyük rasyonel desteği eklenir. Yakın ve katlı köklerde aralık sayısı, ayrıklık ve uçlar doğrulanır. |
| 4.5 | Limitler ve seri hatası | Farklı yollarda farklı limitler veren örnekler reddedilir. Desteklenen Taylor ve Laurent açılımlarında geçerlilik bölgesi ve kalan sınırı belirtilir. |
| 4.6 | Belirli ve uygunsuz integraller | İç tekillik, dar tepe, salınım ve sonsuz kuyruk örneklerinde yakınsama ve hata sınırı ayrı ayrı denetlenir. |
| 4.7 | ODE ve küresel optimizasyon | ODE alternatif dalları ve başlangıç koşulları ayrı kontrol edilir. Optimizasyonda irrasyonel durağan noktalar ve uçlar karşılaştırılır. Kanıtlanmamış küresellik kısmi kalır. |
| 4.8 | Bağımsız testler ve CI | Her alan için doğru, yanlış ve belirsiz vakalar eklenir. Yanlış kesin sonuç, kısmi sonuç ve süre ayrı raporlanır. [Lean iş akışında](../.github/workflows/mathlib.yml) 12 canlı testin sonucu ayrıca kaydedilir. |

Her satır için yöntem ve kapsam sınırı sonuçta görünmelidir. Adayı doğrulamak, başka çözüm olmadığını göstermeye yetmez. Kanıt düzeyi artmadıkça yalnızca durum etiketini değiştirmeyin.

### Sonraki paketler

| Sıra | Kapsam | İlk teslim |
|---|---|---|
| 5 | Çekirdekteki işlemleri ortak çözücüye taşıma | Çarpanlara ayırma, açılım, kısmi kesirler, kümeler ve birimler için ortak istekler. Sonra vektör analizi, olasılık ve istatistik. CLI ile JSON sonuçları aynı örneklerde karşılaştırılır. |
| 6 | Zor sembolik ve sayısal problemler | WP15–16 açıklarından başlayarak cebirsel ve salınımlı integraller, örtük ODE, diferansiyel sistemler ve homojen olmayan PDE sınır koşulları. Kapalı biçim ile sayısal yaklaşım ayırt edilir. |
| 7 | Çok değişkenli optimizasyon ve hassasiyet | Mevcut kısıtlı çözücüleri ve ölçeklemeyi ortak isteğe bağla. Kısıt ihlali, yakınsama ve sertifikalı yuvarlama alanlarını ayrı raporla. |
| 8 | Kullanım, bakım ve dağıtım | Qt ve MathSheet içinde koşullar ve kanıt düzeyi, tarayıcı WASM için süre ve iptal denetimi, büyük modüllerin testlerle bölünmesi ve sürümler arası uyumluluk. |

Tarihli kayıtlar ve WP15–17 ayrıntıları açık araştırma başlıklarının kaynağıdır. Bu planı her paket sonunda gerçekleşen kapsam, kalan sınırlar ve test sonuçlarıyla güncelleyin.
