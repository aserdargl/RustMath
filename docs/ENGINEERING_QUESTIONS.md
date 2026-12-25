# 29 ve 30 · Mühendislik modelleri ve soru çözümü

Örnekleri `rustmath_universal::solve` veya `solve_universal_json` ile çalıştırın. Çoklu sonuçlar `components` içinde satır satır, alan açıklamaları `trace` içinde verilir. Ondalık ayırıcı komutlarda noktadır.

## 29 · Mühendislik ve fizik

### 1. Boyut analizi

`eng(pi,kg,m,s,N)` birimlerin SI boyutlarından bir matris kurar. Rasyonel satır indirgemesi ile bulunan her bağımsız boyutsuz grubun üsleri bir satırda verilir. Bu örnekte [−1,−1,2,1] elde edilir. Kuvvet × zaman² / (kütle × uzunluk) boyutsuzdur. `value` bağımsız grup sayısıdır. `eng(pi,m,s)` sıfır grup verir. En fazla 48 birim girilebilir. Sıfır noktası kaymış sıcaklık ölçeklerini önce kelvine çevirin. Katsayıları kullanırken fiziksel değerleri tutarlı birimlere dönüştürün.

### 2. Toplu ve logaritmik dönüşümler

`eng(convert,32;212,degF,degC)` yaklaşık [0,100] döndürür. `eng(convert,30,dBm,W)` sonucu 1 W, `eng(convert,1,W,dBW)` sonucu 0 dBW olur. dBm için referans 1 mW, dBW için 1 W’tır. Logaritmik hedefte sıfır ve negatif güç reddedilir. Diğer dönüşümler ortak RustMath birim tablosunu ve sıcaklık farkı kurallarını kullanır.

### 3. Termodinamik ve özellikler

Aşağıdaki modellerde girdiler ve çıktılar SI birimlerindedir.

- `eng(gas,86100,300,287,1005)` mutlak basınç, mutlak sıcaklık, özgül gaz sabiti ve sabit basınçtaki özgül ısıdan ideal gaz yoğunluğu, cᵥ, cₚ/cᵥ ve ses hızını hesaplar. Örnekte yoğunluk 1 kg/m³ olur.
- `eng(sutherland,350,300,0.000018,110)` sıcaklık, referans sıcaklık, referans dinamik viskozite ve Sutherland sabitinden dinamik viskoziteyi hesaplar. Referans değerleri ve geçerli sıcaklık aralığı seçilen gaza bağlıdır.

### 4. Sürekli ortamlar mekaniği

`eng(elastic,200000000000,0.25,0.001,-0.00025,-0.00025,0,0,0)` izotropik küçük şekil değiştirme modeli kullanır. Young modülü ve Poisson oranından sonra xx, yy, zz normal ve xy, yz, zx mühendislik kayma şekil değiştirmelerini girin. İlk altı çıktı aynı sıradaki gerilmelerdir. Son değer von Mises eşdeğer gerilmesidir. Bu örnekte 200 MPa elde edilir.

### 5. Elektromanyetizma

- `eng(wave,8.854e-12,1.256637e-6,1000000)` kayıpsız ortamın mutlak elektriksel geçirgenliği, mutlak manyetik geçirgenliği ve frekansından hız, dalga empedansı, dalga boyu ve dalga sayısını hesaplar.
- `eng(faraday,20,0.1,3)` sarım sayısı, sabit alan ve yüzeye dik manyetik akı yoğunluğunun zaman türevinden indüklenen gerilimi verir. İşaret seçilen yüzey normaline bağlıdır.

### 6. Isı ve kütle aktarımı

- `eng(wall,1,1,2,2,3,330,300)` sabit iletkenlik, kalınlık, iki taşınım katsayısı, alan ve iki akışkan sıcaklığı alır. Kararlı düz duvar için toplam ısı geçiş katsayısı, akı, ısı geçiş hızı ve iki yüzey sıcaklığı döner.
- `eng(fick,0.00001,0.02,1,5,2)` sabit difüzyon katsayısı, kalınlık, alan ve iki sınır konsantrasyonu için akı ve toplam geçiş hızını verir. Pozitif yön ilk yüzeyden ikinciye doğrudur.

### 7. Boru akışı

`eng(pipe,1000,0.001,1,0.1,1,0)` yoğunluk, dinamik viskozite, ortalama hız, çap, uzunluk ve mutlak pürüzlülük alır. Dairesel boruda Reynolds sayısı, Darcy sürtünme katsayısı, basınç kaybı ve hacimsel debi döner. Re < 2300 için 64/Re, Re ≥ 4000 için Colebrook denklemi kullanılır. Geçiş bölgesinde sonuç verilmez. Yerel kayıplar dahil değildir.

### 8. Kompozit homojenleştirme

`eng(composite,70000000000,0.2,3000000000,0.35,0.6)` lif ve matris için sırasıyla E ve ν çiftlerini, son olarak lif hacim oranını alır. Tek yönlü kompozitte boyuna Voigt modülü, enine Reuss modülü, ν₁₂, G₁₂ ve düzlem gerilme rijitlikleri Q₁₁, Q₂₂, Q₁₂, Q₆₆ döner. Bu karışım kuralları yaklaşık değerler verir. Mikro yapı veya hasar çözümü içermez.

## 30 · Türkçe ve İngilizce soru çözümü

### 1–2. Doğrudan metin girişi

`Bir araç 80 km/saat hızla 3 saat hareket ediyor. Toplam kaç kilometre yol alır?`

`A car covers 120 kilometers in 90 minutes. What is its speed in km/h?`

İlk sonuç 240 km, ikincisi 80 km/h olur. Soru sözcükleriyle otomatik algılama veya `ask(18 bölü 3 kaçtır?)` gibi açık çağrı kullanın. Serbest metin ayrıştırma kurallıdır. Sayıları rakamla, fiziksel birimleri her sayının hemen ardından yazın. Türkçe ondalık virgül ölçümlerde desteklenir.

### 3–4. Denklem, verilenler ve bilinmeyen

`Bir sayının 3 katının 2 eksiği 10 ise sayı kaçtır?` sorusu 3x−2=10 denklemine dönüşür ve x=4 bulunur. `Twice a number plus 4 equals 18. What is the number?` sorusunda x=7 elde edilir.

Fizik problemlerinde `assignments` bilinen büyüklükleri, `variable` ve `variables` aranan büyüklüğü verir. Araç örneğinde v=80 km/h ve t=3 h bilinir, aranan değişken s’dir. Çözümde kullanılan eşitlik `trace` içinde bulunur.

### 5. Birim ve bağıntı seçimi

İki farklı boyutta verilen ve istenen üçüncü boyut kullanılarak aşağıdaki ilişkilerden biri seçilir. Aynı ilişkinin ters işlemleri de desteklenir.

| Varsayım | Bağıntı | Örnek |
| --- | --- | --- |
| Sabit hız | s = vt | `A car travels at 80 km/h for 3 hours. How far does it travel?` |
| Net kuvvet | F = ma | `A force of 12 N acts on 3 kg. What is the acceleration?` |
| Ohm yasası | V = IR | `12 V gerilim ve 4 Ohm direnç için akım kaç A?` |
| Doğru akım gücü | P = VI | `A circuit has 12 V and 2 A. What is its power?` |
| Sabit güç | E = Pt | `A 500 W heater operates for 2 minutes. How many kJ of energy?` |
| Harekete paralel sabit kuvvet | E = Fs | `A force of 10 N moves a body 3 m. How much work?` |
| Sabit yoğunluk | m = ρV | `A 2 kg sample has volume 1 L. What is its density?` |
| Düzgün basınç | F = pA | `A force of 2 kN acts on 100 cm². What is the pressure in kPa?` |

### 6–7. Yanıt ve açıklama

`What is 7 plus 3 times 2?` işlem önceliğine göre 13 verir. `2 km kaç metre?` sorusuna 2000 m yanıtı döner. `result` okunabilir yanıt, `value` sayısal sonuç ve `unit` sonuç birimidir. Araç örneğinde `trace` hız ve sürenin SI karşılıklarını, s = v × t denklemini, 240000 m ara sonucunu ve 240 km yanıtını gösterir.

### 8. Eksik ve belirsiz girdi

Tek başına hızla yol bulunamaz. `A car drives at 10 km/h. How far?` için `MissingParameter` döner. Aynı boyutta iki ayrı veri veya uyuşmayan hedefler `Contradiction`, desteklenmeyen boyut birleşimi `UnsupportedForm` üretir. Birden fazla hareket aşaması, birden çok bilinmeyen, bağlamdan çıkarılacak yönler ve genel serbest metin muhakemesi kapsam dışıdır. Verilenlerin seçilen bağıntının varsayımlarına uyduğunu kontrol edin.
