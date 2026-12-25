# 25 ve 26 · Optimizasyon, sinyal ve görüntü işleme

Komutları `rustmath_universal::solve` veya `solve_universal_json` ile çalıştırabilirsiniz. Vektör elemanlarını `;`, satırları `|` ile ayırın. Ondalık ayırıcı noktadır. Sonuç dizilerine `components` üzerinden erişilir. Sayısal sonuçlar çift duyarlıklıdır.

## 25 · Gelişmiş optimizasyon

Aksi belirtilmedikçe ilk satır karar vektörü, ikinci satır en küçük amaç değeri (`value`), üçüncü satır yöntem bilgisidir.

| Yöntem | Çalıştırılabilir örnek | Beklenen sonuç |
| --- | --- | --- |
| 1. Karma tamsayılı doğrusal model | `global(milp,-3;-2,b;b,2;2<=3,1000,0)` | (1,0), maliyet −3 |
| 2. İç nokta | `global(interior,-4,2,1,0;1\|3;-1)` | x=2, maliyet −4 |
| 3. SQP | `global(sqp,x^2+y^2,x:2;y:2,x*y-1,none)` | (1,1) yakınında durağan nokta |
| 4. SDP | `global(sdp,1,0,3,0;1\|2;0\|2;0\|0;1)` | [[x,2],[2,x]] pozitif yarı tanımlı, x≈2 |
| 5. SOCP | `global(socp,1,0,6,0;1\|3;0\|4;0)` | x≥‖(3,4)‖, x≈5 |
| 6. Topoloji ve şekil | `global(topology,1;2;3,0.5,0.05,3)` veya `global(shape,1;2;3,0.5,0.05,3)` | Toplam malzeme 1,5 |
| 7. Senaryolar | `global(robust,1;0\|0;1,c:0:1;c:0:1,-1;-1<=-1)` veya `global(stochastic,1;0\|0;1,c:0:1;c:0:1,-1;-1<=-1,0.75;0.25)` | En kötü maliyet 0,5 veya beklenen maliyet 0,25 |
| 8. Adjoint | `global(adjoint,2;0\|0;4,4;8,1;1,1;0\|0;0,0;0,0)` | Durum (2,2), eşlenik (0,5 ve 0,25), türev −1 |

### Model seçimi

- Büyük modellerde `numerics::design::MixedModel` kullanın. `LinearRow.terms` sıfırdan başlayan sütun indisi ve katsayı çiftlerini tutar. Metin biçiminde önce maliyet, ardından değişkenler (`b`, `i:alt:üst`, `c:alt:üst`), kısıtlar (`a<=b` satırları veya `none`), düğüm bütçesi ve bağıl tolerans gelir. microlp çözümünden sonra tamsayılar, sınırlar, kısıtlar ve maliyet denetlenir. Üçüncü satırda düğüm sayısı ve varsa açıklık bulunur. Bütçe dolduğunda yalnızca uygulanabilir aday varsa durum `Partial` olur. Düğüm sınırı süre garantisi vermez.
- Senaryolarda aynı karar tüm maliyet satırları için kullanılır. `robust` en büyük maliyeti, `stochastic` toplamı bir olan negatif olmayan olasılıklarla ağırlıklı maliyeti en aza indirir. Dördüncü satır gerçekleşen senaryo maliyetlerini içerir.
- İç nokta ailesinde `c,q,başlangıç,bloklar` kullanılır. Amaç cᵀx + ½Σqᵢxᵢ², qᵢ≥0. Her satır sabit terim ve ardından katsayıları içerir. `/` blokları ayırır. `interior` her satırın negatif olmamasını, `socp` ilk satırın diğerlerinin normundan küçük olmamasını, `sdp` satır sırasıyla doldurulan simetrik matrisin pozitif yarı tanımlı olmasını ister. Başlangıç kesin olarak iç bölgede olmalı. En çok 32 değişken ve 16×16 SDP bloğu desteklenir. Üçüncü satırdaki nominal bariyer açıklığı yaklaşık bir göstergedir. Rust API’sinde `Cone` türleri birlikte kullanılabilir.
- `sqp` amaç, adlandırılmış başlangıç değerleri, sıfıra eşit ifadeler ve sıfırdan küçük veya eşit ifadeler alır. Gruplarda `;` veya boş grup için `none` kullanılır. BFGS ve etkin küme taraması en çok 16 değişken ve 8 eşitsizlikle çalışır. Üçüncü satır iterasyon sayısıdır. Durağanlık küresel minimum garantisi vermez.
- Malzeme modeli eşit uzunluklu elemanlarda ΣFᵢ²/dᵢᵖ değerini hacim ve kutu sınırları altında en aza indirir. Girdiler iç kuvvetler veya momentler, hacim oranı, minimum yoğunluk veya yükseklik ve üstür. Seri elemanlarda SIMP için p=1…6, sabit genişlikli kiriş kesiti için p=3 kullanılır. Son iki satır kullanılan ve izin verilen hacim ile amaç türevlerini verir. Bu indirgenmiş modelde kuvvetler sabittir. Genel bir 3B ağın yeniden çözümü kapsam dışıdır.
- `adjoint` girdileri A, b, ∂J/∂x, A′, b′ ve doğrudan türevdir. Ax=b ve Aᵀλ=∂J/∂x artıkları denetlenir. Satırlar x, λ ve ∂J/∂p + λᵀ(b′−A′x) değerlerini verir.

## 26 · Sinyal ve görüntü işleme

Örnekler eşit aralıklı olmalıdır. Örnekleme hızı ve frekanslar Hz cinsindendir. Geniş veri dizileri için doğrudan `rustmath_universal::signal` kullanılabilir. Tek bir sinyal veya dönüşüm için üst sınır 1.048.576 örnektir. STFT sınırı tüm karelerin toplam karmaşık katsayı sayısına uygulanır.

1. **FFT ve ters FFT** — `signal(fft,2;2,1;2;3;4)` ilk satırda 10, −2, −4, 0 döndürür. İkinci satır sanal kısımdır. `signal(ifft,2;2,10;-2;-4;0,0;0;0;0)` başlangıç dizisini verir. En son boyut en hızlı değişir. Ters dönüşüm örnek sayısına bölünür.
2. **Filtre tasarımı** — `signal(filter,elliptic,4,1000,100,1,50)` alçak geçiren IIR filtrenin ikinci dereceden bölümlerini [b₀,b₁,b₂,a₁,a₂] biçiminde verir. a₀=1. Son argüman olarak örnek dizisi eklenirse sıfır başlangıç durumuyla filtrelenir. Sıra aile, derece (1–12), örnekleme hızı, kesim frekansı, geçiş bandı dalgalanması ve durdurma bandı zayıflatmasıdır. Son iki değer dB cinsindendir. `butterworth` ikisini de, `chebyshev` (Tip I) sonuncuyu kullanmaz.
3. **Wavelet** — `signal(haar,2;3;4;5,2)` iki seviyeli ortonormal Haar katsayılarını kaba yaklaşımdan ince ayrıntıya sıralar. `ihaar` aynı seviyede ters dönüşümü hesaplar. Uzunluk 2^seviye ile bölünebilmelidir.
4. **Zaman ve frekans** — `signal(stft,1;0;-1;0,4,2)` dört örneklik periyodik Hann penceresini iki örnek kaydırır. Merkezli karelerde sınırlar sıfırla doldurulur. Her kare için gerçek ve sanal satırlar gelir. `spectrogram` her kare için tek taraflı |X|² değerlerini verir. Adım pencere uzunluğunun yarısını aşamaz.
5. **Güç spektral yoğunluğu** — `signal(psd,0;1;0;-1;0;1;0;-1,8,8,4)` Welch yoğunluğu ve frekans eksenini verir. `value` sıfır frekansı dışındaki tepeyi (2 Hz) gösterir. Yalnızca tam Hann pencereleri kullanılır. Ortalama çıkarılmaz. Yoğunluğun birimi genlik²/Hz olup örnekte frekans adımıyla çarpılan toplam 0,5’tir.
6. **Gürültü giderme ve sentez** — `signal(denoise,1.1;0.9;2.1;1.9,1,0.2)` Haar ayrıntılarına yumuşak eşik uygular ve yaklaşık [1,1,2,2] verir. `signal(reconstruct,1;2;3;4;5,4,2)` STFT ve örtüşmeli toplamla geri dönüşü çalıştırır. Düzenlenmiş eşlenik simetrik kareleri `istft` ile doğrudan sentezleyebilirsiniz.
7. **Görüntü** — `signal(image,sobel,0;1;2|0;1;2|0;1;2)` gradyan büyüklüğünü verir. `blur` kutu ortalaması, `sharpen` keskinleştirme uygular. Kenarlar yansıtılır. `convolve` iki kenar uzunluğu da tek sayı olan dikdörtgen çekirdek alır. Piksel değerleri kırpılmaz.
8. **Özellikler ve sınıflandırma** — `signal(features,0;1;0;-1;0;1;0;-1,8)` ortalama, RMS, standart sapma, sıfır geçiş oranı, ortalaması çıkarılmış sinyalin tepe frekansı ve spektral ağırlık merkezini döndürür. `signal(classify,0;1;0;-1,4,slow:0;1;0;-1|fast:1;-1;1;-1)` sonucu `slow` olur. Aynı etiket tekrarlanabilir. Eğitim örneklerine göre standartlaştırılan özelliklerle en yakın sınıf merkezi seçilir. Sabit özellikler yok sayılır. En az iki sınıf gerekir. Eşit uzaklıkta sonuç verilmez. `value` uzaklıktır, olasılık anlamına gelmez.
