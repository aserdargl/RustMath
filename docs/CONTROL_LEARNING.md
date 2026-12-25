# 27 ve 28 · Kontrol sistemleri ve istatistiksel öğrenme

Komutları `rustmath_universal::solve` veya `solve_universal_json` ile çalıştırın. `components` satırlarında sayılar metin olarak döner. Örneğin `1:2;3:4` iki satır ve iki sütun, `1;2;3` üç elemanlı bir sütun vektörüdür. Matrislerde en fazla 4096 satır ve 32 sütun kullanın. Komut uzunluğu ve işlem bütçesi ayrıca uygulanır. Sayısal hesaplar çift duyarlıklıdır.

## 27 · Kontrol sistemleri

### 1. Transfer fonksiyonu

`control(tf,1,1;1,0,1)` ile G(s)=1/(s+1) fonksiyonunun s=i noktasındaki değeri [0.5, −0.5] olarak döner. Pay ve payda katsayılarını azalan kuvvet sırasıyla, ardından s’nin gerçek ve sanal kısımlarını verin.

### 2. Ayrık durum uzayı

`control(state,1:1;0:1,0;1,1:0,0,0;0,1;1;1)` sırasıyla A, B, C, D, başlangıç durumu ve giriş dizisini alır. Her giriş satırı için önce yₖ=Cxₖ+Duₖ ve xₖ döner, ardından xₖ₊₁=Axₖ+Buₖ hesaplanır. Örnekte üçüncü satır [1,1,2] olur.

### 3. Frekans yanıtı

Pay, payda ve açısal frekans dizisi girin. Çıktılar grafik çizmek için örneklenmiş verilerdir. Faz sürekliliği verilen sıraya göre hesaplandığından sık bir frekans dizisi kullanın.

- `control(bode,1,1;1,0.1;1;10)` her satırda rad/s, dB ve derece verir.
- `control(nyquist,1,1;1,-1;0;1)` frekans ile G(iω) değerinin gerçek ve sanal bileşenlerini verir.
- `control(nichols,1,1;1,0.1;1;10)` faz, dB ve frekans verir.

### 4. Kök eğrisi

`control(locus,1,1;2,0;1;2)` birim negatif geri beslemede D(s)+K N(s) köklerini hesaplar. Her satırda K ve bir kutbun gerçek ve sanal kısımları bulunur. Örnekte kutup −2’den −4’e gider. Kazançlar negatif olamaz. Derece düşüren kazançlar reddedilir. Farklı kazançlardaki kutuplar arasında dal eşleştirmesi yapılmaz.

### 5. PID tasarımı

`control(pid,2,4,2,1)` kazanç, zaman sabiti, ölü zaman ve hedef kapalı çevrim zaman sabitinden paralel PID katsayılarını [1.25,0.25,1] üretir. Birinci dereceden gecikmeli model için IMC kuralı kullanılır. Tᵢ=τ+θ/2, Kₚ=Tᵢ/[K(λ+θ/2)], Kᵢ=Kₚ/Tᵢ ve K𝒹=Kₚτθ/(2Tᵢ). Bu katsayılar için gerçek tesiste kararlılık ayrıca değerlendirilmelidir.

### 6. Ayrık LQR ve LQG

`control(lqr,1:1;0:1,0;1,1:0;0:1,1)` A,B,Q,R matrislerinden u=−Kx kazancını hesaplar. Q pozitif yarı tanımlı, R pozitif tanımlı olmalıdır. Riccati iterasyonundan sonra kapalı çevrim kutupları denetlenir.

`control(lqg,1,1,1,1,1,1,1)` A,B,C,Q,R,W,V alır. W süreç, V ölçüm gürültüsü kovaryansıdır. Önce K, ardından kestirici kazancı L döner. Kestirici güncellemesi x̂ₖ₊₁=Ax̂ₖ+Buₖ+L(yₖ−Cx̂ₖ) biçimindedir. Örnekte her iki kazanç da yaklaşık 0.618034 olur.

### 7. Model öngörülü kontrol

`control(mpc,1,1,1,1,1,0,3,-0.2,1)` A,B,Q,R, mevcut durum, sabit hedef, ufuk, ortak alt ve üst giriş sınırlarını alır. Gelecek durumların Q ağırlıklı hedef hatası ile girişlerin R ağırlıklı maliyeti en aza indirilir. En çok 100 adım ve toplam 128 karar değişkeni desteklenir. İlk satırı uygulayıp ölçülen yeni durumla tekrar çözün. Bu sürümde durum kısıtları bulunmaz.

### 8. Sistem tanımlama ve kararlılık

`control(identify,1;0;1;0,0;2;1;2.5,1,1)` tek girişli ARX modelini en küçük karelerle uydurur. Giriş, çıkış, geçmiş çıkış sayısı ve geçmiş giriş sayısı verilir. İlk satırdaki [0.5,2] katsayıları yₖ=0.5yₖ₋₁+2uₖ₋₁ anlamına gelir. Son satır eğitim RMSE değeridir.

`control(stability,ct,0:1;-2:-3)` sürekli zamanda −max Re(p), `control(stability,dt,1;-0.5)` ayrık zamanda 1−max |p| verir. Sonraki satırlar kutuplardır. Pozitif değer asimptotik kararlılığı gösterir. Sıfıra çok yakın değerler sayısal belirsizlik taşır. Tek sayı 1×1 matris, sütun vektörü karakteristik polinom, kare matris durum matrisi olarak okunur.

## 28 · İleri istatistik ve makine öğrenmesi

Her gözlem matrisin bir satırıdır. Eğitim ve tahmin sütunlarının sırası aynı olmalıdır. Rastgele yöntemlerde aynı girdiler ve tohumla deney tekrarlanabilir.

### 1. Çok değişkenli Bayes regresyonu

`learn(bayes,1:0;0:1,2;4,0;0,1:0;0:1,1)` tasarım matrisi, gözlemler, katsayıların önsel ortalaması, önsel kovaryansı ve bilinen bağımsız hata varyansını alır. Normal önsel ve normal hata altında ilk satır sonsal ortalama [1,2], diğer satırlar sonsal kovaryans 0.5 I olur. Sabit terim için tasarım matrisine birler sütunu ekleyin.

### 2. Hamiltonian Monte Carlo ve NUTS

- `learn(hmc,-(x^2+y^2)/2,x:0;y:0,0.25,7,100,500,42)`
- `learn(nuts,-(x^2+y^2)/2,x:0;y:0,0.25,5,100,500,42)`

Normalize edilmemiş log yoğunluğu, başlangıç, adım uzunluğu, HMC adım sayısı veya NUTS azami ağaç derinliği, atılacak ilk örnek sayısı, saklanacak örnek sayısı ve tohum girilir. Satırlar değişkenlerin giriş sırasını izler. Örnekleyiciler otomatik türev, birim kütle matrisi ve sabit adım uzunluğu kullanır. NUTS iki yönde ağaç kurup geri dönme ölçütünü sınar. İlk örnekler atılırken adım boyu uyarlanmaz. HMC en çok 256 adım, NUTS en çok 10 seviye kullanır. Toplam adım bütçesi 500.000’dir. Tek zincirin sonuç vermesi yakınsama garantisi sağlamaz. Farklı tohumlar ve başlangıçlarla zincirleri karşılaştırın.

### 3. Gaussian process regresyonu

`learn(gp,0;1,1;3,0;0.5;1,1,1,0.01)` eğitim noktaları, hedefler, sorgu noktaları, uzunluk ölçeği, sinyal varyansı ve gözlem gürültüsü varyansını alır. Sıfır ortalama ve izotropik RBF çekirdeği kullanılır. Her satır gizli fonksiyonun ortalamasını ve varyansını verir. Yeni gürültülü gözlemin varyansı için gürültü varyansını ekleyin. Eğitim 384, sorgu 1024 satırla sınırlıdır.

### 4. Random Forest ve Gradient Boosting

`learn(forest,1;2;3;4;5;6,0;0;0;1;1;1,1;6,80,3,42)` eğitim matrisi, hedefler, sorgu matrisi, ağaç sayısı, azami derinlik ve tohum alır. Her ağaç için yerine koyarak örnekleme, her düğüm için rastgele özellik alt kümesi kullanılır.

`learn(boost,1;2;3;4,0;0;1;1,1;4,10,1,0.2)` son parametre olarak öğrenme oranı alır. Her ağaç kare kaybının artıklarını öğrenir. İki yöntem de sorgu başına bir sayısal regresyon tahmini verir. Sınıf olasılığı üretmez.

### 5. Kümeleme ve boyut indirgeme

`learn(kmeans,0;1;10;11,2,3)` veri, küme sayısı ve tohum alır. K-means++ ile başlangıç merkezleri seçilir. Her satır sıfırdan başlayan küme kimliğini ve merkeze karesel uzaklığı verir.

`learn(pca,1:1;2:2;3:3,1)` merkezlenmiş veriye tekil değer ayrışımı uygular. İlk satır seçilen bileşenlerin örnek varyansları, izleyen satırlar gözlemlerin bileşen koordinatlarıdır. Sütunlar otomatik olarak standartlaştırılmaz.

### 6. Anomali ve değişim noktaları

`learn(anomaly,1;2;3;4;50,3)` her gözlem için medyan mutlak sapmaya dayalı işaretli z puanı ve eşik bayrağını döndürür. Medyan mutlak sapma sıfırsa puan tanımsızdır.

`learn(change,1;1;1;5;5;5,2,2)` seri, değişim başına ceza ve en az bölüm uzunluğu alır. Dinamik programlama bölüm içi hata kareleri toplamıyla değişim cezalarının toplamını en aza indirir. Çıktı satırları sıfır tabanlı başlangıç, hariç bitiş ve bölüm ortalamasıdır. Örnekte ikinci bölüm 3. indiste başlar.

### 7. Deney tasarımı ve yanıt yüzeyi

`learn(ccd,2,3)` iki faktör ve üç merkez tekrarıyla 11 satırlı döndürülebilir merkezi bileşik tasarım verir. Faktöriyel köşeler, eksen noktaları ve merkezler kodlanmış birimlerdedir.

`learn(surface,0:0;1:0;-1:0;0:1;0:-1;1:1,0;0;0;0;0;1,2:3)` eğitim matrisi, yanıtlar ve sorgu matrisini alır. Katsayı satırında önce sabit, sonra doğrusal, ardından i≤j sırasıyla xᵢxⱼ terimleri gelir. İkinci satır sorgu tahminlerini içerir. Örnekte x₁x₂ yüzeyi (2,3) noktasında 6 verir. Tasarımın sütunları doğrusal bağımsız olmalıdır.

### 8. Model seçimi ve çapraz doğrulama

`learn(cv,1;2;3;4;5;6,3;5;7;9;11;13,100;1;0,3,42)` eğitim matrisi, hedef, ridge ceza adayları, katlama sayısı ve tohum alır. Aynı karıştırılmış katlar tüm adaylar için kullanılır. Sabit terim her eğitim katında ayrıca öğrenilir ve cezalandırılmaz. Satırlar [λ, doğrulama RMSE] biçiminde küçük hatadan büyüğe sıralanır. İlk satır seçilen modeldir. Zaman sıralı veya gruplanmış gözlemler için rastgele katlama uygun olmayabilir.
