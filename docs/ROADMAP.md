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

- **Birimler.** Birim yalnız kutuya yazılır: `300 [mm^2]`, `\unit{mm^2}`. Kutu dışındaki her harf değişkendir; tahmin yapılmaz. `rustmath-units` ayrı pakettir. Motor SI sayılarıyla hesaplar, boyutlar ayrıca izlenir. Sonuç birimi `-> [MPa]` ile seçilir. Kutusuz eski yazım okunmaz.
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
- **Birimler ve gösterim.** Kulon `[C]`, sıcaklık `[°C]`, sıcaklık farkı `[Δ°C]` ile yazılır. Negatif büyüklüğün gerçel karekökü reddedilir. Trigonometrik fonksiyonun üzerindeki `−1` ters fonksiyondur. Çarpmaya göre ters için `(\sin x)^{-1}` kullanılır.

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

24 Aralık 2026 · İlk sekiz paket aşağıdaki kapsamda uygulandı. Kalan araştırma konuları ve dağıtım sınırları bu bölümün sonunda yer alıyor.

### Tamamlanan kapsam

| Paket | Yerel commit | Teslim edilenler |
|---|---|---|
| 1 | `6a66f72` | Ortak istek, yöntem seçimi, durum ve kanıt düzeyi, varsayımlar, 1.000 referans vakası, CLI, Qt, Python ve WASM bağlantıları |
| 2 | `98ef7cf` | Parametreli doğrusal ve ikinci derece denklemler, aralıklı kök arama, eşitsizlik ve sistemler, yönlü limitler, uygunsuz integraller, ODE başlangıç koşulları ve sınırlı optimizasyon |
| 3 | `35545d5` | Matris programları, gradyan, Jacobian, Hessian, çok değişkenli limitler, seriler ve dönüşümler. Uygun girdilerde Sturm aralıkları ve kesin cebirsel kontroller |
| 4 | `403a7b5` | Bağımsız aday kontrolleri, büyük rasyonellerle kök izolasyonu, integral ve ekstremum aralıkları, CI raporları |
| 5 | `29fd536` | Ortak cebir, küme, birim, vektör analizi, olasılık ve istatistik istekleri |
| 6 | `2f440d3` | Cebirsel ve salınımlı integraller, örtük ODE, doğrusal sistemler ve homojen olmayan kutu yüzleri |
| 7 | `21a896d` | Çok değişkenli ve kısıtlı optimizasyon, ölçekleme, sertifika zorunlu yuvarlama |
| 8 | Bu sürüm ve MathSheet `c11dda3` | Qt ve MathSheet açıklamaları, Web Worker, modül ayrımı, şema ve arşiv kontrolleri |

[Kullanım ve doğrulama sınırları](../crates/rustmath-universal/README.md) · [İkinci paket testleri](../crates/rustmath-universal/tests/package_two.rs) · [Üçüncü paket testleri](../crates/rustmath-universal/tests/package_three.rs) · [Dördüncü paket testleri](../crates/rustmath-universal/tests/package_four.rs)

### Tamamlanan entegrasyonlar

- [x] `28b412e` ile `cc2960c` düzeltmeleri alındı. FEM yakınsaması, limit, Laplace, korelasyon ve F dağılımı test edildi.
- [x] `1478b93` ile birim kutuları, `rustmath-units` ve sıcaklık değeri ile farkını ayıran `4fa807f` düzeltmesi birlikte alındı. Geçici test kaydı `179f1e7` dışarıda bırakıldı.
- [x] PDE ve integral değişiklikleri `5546dc5` ile karşılaştırıldı. Zaten ana dalda olan dosyalar korundu. Zor integraller ve zorlanmış PDE testleri geçti.
- [x] MathSheet `fb6699a` ile belge çözücüsü, kısmi sonuç uyarısı ve denklem ağacının kaydedilip açılması sınandı. Yerel çalışma ağacında 34 yerel uygulama testi ve 25 Python testi geçti.

### Paket 4 — Sonuçların bağımsız doğrulanması

| Sıra | Uygulanan kontrol | Kapsam sınırı |
|---|---|---|
| 4.1 | Tersin iki yönde çarpımı, determinant, LU, QR, Cholesky, SVD ve özçift kalanları | Doğrudan matris işlemleri sayısal olarak sınanır. Kötü koşullu terslerde sonuç kısmi kalır. |
| 4.2 | Fourier, Z, Mellin ve Hankel için tanımdan integral veya toplam | Sonlu kesimlerle örnekleme genel yakınsamayı kanıtlamaz. |
| 4.3 | Eşitsizlik uçları ve komşulukları, doğrusal olmayan sistemlerin özgün denklemlerinde aday kontrolü | Bütün çözümlerin bulunduğu gösterilemezse sonuç kısmi kalır. |
| 4.4 | Büyük rasyonel Sturm dizisi, katlı ve yakın kökler, kapalı uçlar | Desteklenen polinomlarda üst sınır 32. derecedir. Girdi, uç aritmetiği ve işlem bütçesi sınırlıdır. |
| 4.5 | İki değişkenli limitte farklı yollar, Taylor ve Laurent kalanları | Yolların uyuşması tek başına limitin varlığını göstermez. |
| 4.6 | Sonlu integral için aralık toplamı, doğrusal üstel fonksiyon için analitik kontrol | Genel tekillikler ve sonsuz kuyruklar için garanti yoktur. |
| 4.7 | Açık ODE dalları ve başlangıç koşulları, polinomlarda durağan nokta aralıkları ve uç değerleri | Koşullu dallar ve kesinleşmeyen küresel sonuçlar kısmi kalır. |
| 4.8 | [CI raporu](../.github/workflows/ci.yml) ve [canlı Lean günlüğü](../.github/workflows/mathlib.yml) | Referans kümesi yeni alanların bağımsız testlerinden ayrı değerlendirilir. |

1.000 referansın tamamı beklenen durumla eşleşti. Dağılım 900 çözüm, 40 çözümsüzlük, 40 kısmi sonuç ve 20 geçersiz girdidir. Bu oran genel çözme başarısını ölçmez. RustMath tam koşusunda 631 test geçti. Bu koşuda atlanan 12 canlı test ayrıca yerel Lean/Mathlib ile geçti. Son kök aralığı ve integral değişikliklerinden sonra çözücü ve CLI testleri tekrar geçti.

### Paket 5 — Çekirdek işlemlerinin ortak çözücüye bağlanması

| Sıra | İşlem | Uygulama ve kontrol |
|---|---|---|
| 5.1 | Çarpanlara ayırma | Tam sayılarda asal çarpanlar, cebirsel ifadelerde katsayı karşılaştırması |
| 5.2 | Açılım | Tek ve çok değişkenli rasyonel katsayılı polinomların açılımı |
| 5.3 | Kısmi kesirler | Tek değişkenli ayrıştırma, özgün paydanın sıfır olmama koşulu |
| 5.4 | Kümeler | Aralık işlemleri ve açık veya kapalı uçlar |
| 5.5 | Birimler | SI ve hedef birime dönüşüm, boyut ve sıcaklık türü denetimi, ayrı `value` ve `unit` alanları |
| 5.6 | Vektör analizi | Kartezyen diverjans, rotasyonel ve Laplasyen için sonlu fark kontrolü. `nabla` ile silindirik ve küresel koordinatlar |
| 5.7 | Olasılık | Dağılım fonksiyonları, kuyruk olasılıkları, sembolik rastgele değişkenler ve momentler |
| 5.8 | İstatistik | Anakütle ve örneklem ölçüleri, korelasyon, doğrusal regresyon ve hipotez testleri |

[Komutlar ve kapsam](../crates/rustmath-universal/README.md#beşinci-geliştirme-paketi) · [Dokuz regresyon grubu](../crates/rustmath-universal/tests/package_five.rs) · [CLI ve JSON eşleşmeleri](../apps/rustmath-cli/tests/package_five.rs)

RustMath tam koşusunda 642 test geçti. Harici Lean/Mathlib gerektiren 12 test bu pakette atlandı. 1.000 referansın tamamı beklenen durumla eşleşti. Beş WASM testi, wasm32 hedef kontrolü ve Clippy geçti.

12 işlem türünde kısa komut ve yapılandırılmış JSON yanıtları karşılaştırıldı. Python bağlantısında 250 ek sayısal örnek standart kütüphane sonuçlarıyla tolerans içinde eşleşti. Sayısal istatistikler kayan nokta hesabı kullanır. Örneklenen türevler ve sembolik dönüşümler genel doğruluk ispatı sunmaz.

### Paket 6 — Analiz ve diferansiyel denklemler

- [x] Eş eğimli iki doğrusal kökün eşlenikle rasyonelleştirilmesi, Risch yedek yöntemi, yüksek frekanslı doğrusal sinüs ve kosinüs fazları ve sıfır uçlu `x/sqrt(sin(x))` integrali.
- [x] Düzenli örtük dallarda türev özdeşliği ve başlangıç koşulu kontrolü. Doğrusal sistemlerde kapalı biçim, Taylor açılımı ve RK45 nokta değerleri ayrı etiketlenir.
- [x] Isı ve dalga kutularında durağan harmonik polinomla taşınabilen yüzler. Taşıyıcı bütün yüzlerde ve Laplace denkleminde sınanır.

### Paket 7 — Optimizasyon ve hassasiyet

- [x] Çok değişkenli BFGS ve L-BFGS, artırılmış Lagrange yöntemi, tekrarlanabilir çoklu başlangıç ve ölçekleme. Yakınsama, özgün ve ölçekli ihlal ile en iyi başlangıç ayrı alanlardır.
- [x] `certified` isteğinde en yakın çift veya sıfırdan uzağa yarım yuvarlama. Sertifika üretilemezse sonuç boş kalır.

### Paket 8 — Kullanım ve dağıtım

- [x] Qt Otomatik panelinde seçilebilir ayrıntılar, MathSheet belge sonucunda araç ipucu ve erişilebilir açıklama.
- [x] Tarayıcıda `solveAsync`, zaman aşımı ve iptal. Ekran dışı Chrome ile iptal, süre dolumu ve yeni çözüm sınandı. Senkron WASM dışa aktarımı süre sınırı uygulamaz.
- [x] Qt otomatik çözüm bağlantısı, skaler ODE yönlendirmesi ve sabit katsayılı sistemler ayrı modüllere taşındı. Eski JSON istekleri ve isteğe bağlı `schema_version` 1 sınandı.
- [x] Dağıtım betiği tarayıcı modüllerini içeriyor. Yerel test arşivi geliştirme derlemeleriyle doğrulandı. Yayın yapılmadı.

[Komutlar ve JSON örnekleri](../crates/rustmath-universal/README.md#altıncı-geliştirme-paketi) · [Paket 6](../crates/rustmath-universal/tests/package_six.rs) · [Paket 7](../crates/rustmath-universal/tests/package_seven.rs) · [Uyumluluk](../crates/rustmath-universal/tests/compatibility.rs)

Son koşuda RustMath’in 651 testi geçti. Harici Lean/Mathlib gerektiren 12 test bu koşuda atlandı. 1.000 referansın tamamı eşleşti. MathSheet’te 34 yerel ve 25 Python testi geçti. Beş WASM testi, Clippy, tarayıcı denemeleri ve Python üzerinden 50 ek sayısal karşılaştırma başarılı oldu.

### Sekizinci paket sonrası dört geliştirme

1. **İntegraller** — Polinom köklü ifadelerde derece düşürme ve polinom fazlı salınımlı integrallerde faza göre bölümleme eklendi.
2. **Diferansiyel denklemler** — Doğrusal olmayan başlangıç değerli sistemler iki RK45 çözümüyle karşılaştırılıyor. Isı ve dalga denklemlerinde zamana bağlı polinom sınırları denetleniyor. Lean düzenli örtük ODE dallarında eğim ve başlangıç seviyesini doğruluyor.
3. **Sertifikalar** — Afin ve kutu kısıtlı dışbükey kuadratik problemlerde rasyonel KKT sertifikası eklendi. Garantili yuvarlama küpkök, expm1, log1p, sinc, logistic ve normal dağılımın birikimli olasılığını kapsıyor.
4. **Bakım ve uyumluluk** — Ekstremumlar ve doğrusal olmayan sistemler ayrı modüllere taşındı. Gauss düğümleri önbelleğe alınıyor. Test arşivi paketleme sonrası tekrar açılıp denetleniyor. Windows, Linux ve macOS için CI iş akışı v0.1.0, v0.1.1 ve v0.2.0 kaynaklarından derlenen CLI sürümlerini karşılaştırıyor.

[Örnekler ve destek koşulları](../crates/rustmath-universal/README.md)

Windows doğrulamasında çalışma alanında 657 test geçti. Ayrı çalıştırılan 13 Lean/Mathlib testi ve 5 WASM testi geçti. 1.000 referans soru eşleşti. Son eksen ve katsayı düzeltmeleri ayrıca 8 PDE ve 5 çözücü testiyle denetlendi. Windows test arşivi, önceki yerel CLI ile 8 örnek ve şema sürümleri arasında 3 JSON örneği doğrulandı.

### Cebirsel uzantılar, tekil dallar ve sürüm denetimleri

1. **İntegraller** — Rasyonel kuvvetlerde polinom türevi ayrıştırılabiliyor. Salınımlı integrallerde faz türevine art arda kalansız bölme mümkünse uç değerler kesin ifadeye dönüştürülüyor. Garantili yuvarlama başarısızsa sayısal yöntemin hata tahmini ayrı tutuluyor.
2. **Diferansiyel denklemler** — Tek kuvvetli polinom profilinde türev farkı sıfır ve ilk değerler eşitse varlık ve teklik Lean ile doğrulanıyor. Isı ve dalga kutularında karşılıklı yüzlerden kurulabilen polinom dışı ifadeler de sınanıyor.
3. **Optimizasyon** — Dışbükey olmayan polinomlarda Sturm işaret denetimi ve negatif olmayan çift kuvvetlerin sıfır minimumu destekleniyor. Garantili yuvarlamaya softplus, logit, normalpdf ve erfcx eklendi.
4. **Sürümler** — v0.2.0 için yayımlanmış Windows ve Linux arşivlerinin SHA-256 değerleri sabitlendi. Windows ve WSL Ubuntu üzerinde ikililer sekizer örneği geçti. Windows’ta güncel CLI çıktıları ile üç JSON örneği de denetlendi. v0.1.0 ve v0.1.1 için yayımlanmış ikili bulunmadığından CI etiketli kaynakları derliyor.

25 Aralık 2026 yerel doğrulamasında 662 çalışma alanı testi ve ayrı koşudaki 14 Lean/Mathlib testi geçti. Son integral değişiklikleri 13 odaklı test ve CLI testleriyle tekrar denetlendi. 1.000 referans soru ve 80 basamakla hesaplanan 100 bağımsız karşılaştırma eşleşti. Clippy ile Python ve WASM derleme kontrolleri geçti.

### Açık sınırlar

- Genel cebirsel uzantılar ve kısmi integrasyonun sonlanmadığı salınımlı ifadeler için ispatlı hata sınırı.
- Çok dallı veya tek olmayan örtük başlangıç değer problemleri ve yüzlerden afin ara değerlemeyle kurulamayan genel PDE koşulları.
- Çok değişkenli genel dışbükey olmayan optimizasyonda küresel eniyilik ve rasyonel olmayan adayların sertifikaları.
- Güncel kaynakların üç işletim sisteminde uzak CI doğrulaması. v0.2.0 için macOS ikilisi yayımlanmadı.

### 9. paket

[Sembolik işlemler](SYMBOLIC.md) için sekiz başlığın örnekleri, kesinlik düzeyleri ve sınırları belgelendi.

### 10. paket

[Diferansiyel denklemler ve fizik](PHYSICS.md) sembolik sistemleri, sert ODE, DAE, DDE, SDE, bir ve iki boyutlu parabolik PDE, spektral ve adaptif çözümleri, kararlılık ve çatallanma analizini kapsar.

### 11. ve 12. paketler

[Sayısal hesaplama ve küresel optimizasyon](NUMERICS.md) aralık hesapları, otomatik türev, seyrek matrisler, CPU ve GPU çarpımı, küresel arama ve bağımsız sertifika kontrolünü kapsar.

### 14. ve 13. paketler

[İspat, açıklama ve istatistik](PROOFS_STATS.md) tam kesirli türetim, Lean kök teoremleri, karşı örnekler, çözüm sertifikaları, istatistik modelleri, deney tasarımı ve belirsizlik yayılımını kapsar.

### 15. ve 16. paketler

[Çalışma motoru ve doğruluk laboratuvarı](RUNTIME_LAB.md) tek değişkenli ifade grafiği, eşitlik sınıfları, bütçeli değerlendirme, isteğe bağlı x86-64 JIT ve paralel isteklerle çalışır. 36 şablon ve dokuz alandaki 100.000 örnek, mevcut 1.000 regresyon sorusundan ayrı ölçülür.

### 17. ve 18. paketler

[Güvence raporu ve yöntem seçimi](ASSURANCE.md) aralık hesaplarını, kök denetimini, karşı örnekleri, hedefe göre yöntem seçimini ve oturum geçmişini açıklar.

### 19. ve 20. paketler

[İleri cebir ve integral yöntemleri](ALGEBRA_INTEGRALS.md) F4 ve F5, sayı cisimleri, parametreli eleme, cebirsel integral dönüşümleri, kontur ve esas değer hesabı, Filon, Levin ve sertifikalı integral komutlarını örnekler.

### 21. ve 22. paketler

[Dinamik sistemler ve lineer cebir](DYNAMICS_LINEAR.md) doğrusal olmayan akışlar, Lie indirgemesi, yüksek indis, gecikme, stokastik ve kesirli denklemler, sınır tabakası, Lyapunov analizi, seyrek çözücüler ve paralel matris yöntemlerini kapsar.

### 23. ve 24. paketler

[Alan denklemleri ve tensör hesabı](FIELDS_TENSORS.md) iki ve üç boyutlu elemanları, RustFEM ısı bağlantısını, sonlu hacimleri, spektral ve kesikli yöntemleri, birleşik alanları, tensör türevlerini, eğriliği ve dış cebiri kapsar.

### 25. ve 26. paketler

[Optimizasyon, sinyal ve görüntü işleme](DESIGN_SIGNAL.md) seyrek MILP, iç nokta, SQP, SDP, SOCP, malzeme dağılımı, senaryolar ve adjoint türevleri ile çok boyutlu FFT, filtreler, Haar, STFT, güç yoğunluğu, yeniden oluşturma, görüntü işlemleri ve örneklerden sınıflandırmayı kapsar.

### 27. ve 28. paketler

[Kontrol sistemleri, ileri istatistik ve makine öğrenmesi](CONTROL_LEARNING.md) transfer fonksiyonlarını, ayrık durum uzayını, frekans ve kararlılık analizini, PID, LQR, LQG, MPC ve ARX yöntemlerini kapsar. İstatistik tarafında Bayes ve Gaussian process regresyonu, HMC ve NUTS, ağaç toplulukları, kümeleme, PCA, anomali ve değişim noktaları, deney tasarımı, yanıt yüzeyleri ve çapraz doğrulama bulunur.

### 29. ve 30. paketler

[Mühendislik modelleri ve iki dilde soru çözümü](ENGINEERING_QUESTIONS.md) boyut ve birim hesapları, termodinamik, mekanik, elektromanyetizma, taşınım, boru akışı ve kompozit modellerini içerir. Türkçe ve İngilizce sorular için desteklenen kalıplar, fiziksel bağıntılar, çözüm adımları ve eksik veri durumları aynı belgede açıklanır.

### Matematiksel olgunlaştırma

[Doğruluk, sembolik kapsam ve uygulama bağlantıları](MATURITY.md) ilk iyileştirmeleri, örnekleri, bağımsız karşılaştırmaları ve açık sınırları listeler. Dağıtık hesaplama ve yeni GPU arka uçları ertelendi.
