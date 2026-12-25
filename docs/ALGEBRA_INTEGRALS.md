# İleri cebir ve integral yöntemleri

Aşağıdaki komutları `rustmath_universal::solve`, `solve_json` veya `universal` ile çalıştırabilirsiniz. Sonuçla birlikte `status`, `evidence`, `assurance` ve `conditions` alanlarını okuyun. Kesin modlarda tam sayı ve kesir katsayıları kullanın. Çözücü derece, aritmetik kapasitesi veya süre sınırında sonuç vermeyebilir.

## 19. paket · İleri sembolik cebir

| Yöntem | Örnek | Kapsam |
|---|---|---|
| 1. Çok değişkenli çarpanlar | `algebra(factor,(2*x+5*y+7*z-11)*(x+3*y-4*z+2))` | 2–5 değişken, toplam derece en çok 16. Doğrusal çarpanlar için özelleştirme ve interpolasyon, ayrıca küçük binom adayları. Tam bölme ve yeniden çarpma ile kontrol edilir. Kalan çarpanın indirgenemezliği garanti edilmez. |
| 2. F4 ve F5 | `f4(x*y-1;y^2-x,x,y)`, `f5(x*y-1;y^2-x,x,y)` | Rasyonel katsayılı leksikografik tabanlar. F4 eş dereceli çiftleri seyrek satırlarda indirger. Artımlı F5 imza sırasını, yeniden yazım ve ilişki ölçütlerini kullanır. Her iki yöntemde de son taban için tüm S-polinomları kontrol edilir. En çok 64 ara taban elemanı. |
| 3. Sayı cismi | `algebra(field,t^3-2,t)` | Q[t]/(f) için kuvvet tabanı. Monik biçimi tam katsayılı derece 2–12 polinomlara Eisenstein testi uygulanır. İkinci ve üçüncü derecede küçük asal modüllerde kök yokluğu da kullanılır. İndirgenemezlik gösterilemezse işlem durur. |
| 4. Uzantıda aritmetik | `algebra(field,t^2-2,t,1/(t+1))` | Sonuç t−1. `components[1]` sabit terimden başlayan katsayıları verir. Toplama, çıkarma, çarpma, genişletilmiş Öklid ile bölme ve 0–256 arası tam sayı üsleri. Gerçek kök seçimi gerekmez. |
| 5. Resultant ve alt resultantlar | `algebra(resultant,x^2-2,x-3,x)`, `algebra(subresultants,x^2-1,x^2-x,x)` | Kesilmiş Sylvester matrislerinin minörleri. İlk örnek 7, ikincinin sıfırıncı alt resultantı 0. Toplam derece en çok 20. |
| 6. Parametreli sistemler | `algebra(exists,x>=a;y>=b;x+y<c,x,y)`, `algebra(qe,exists,a*x<b;c*x>d,x)` | İlk örnekte Fourier–Motzkin ile a+b<c bulunur. Birden çok elenen değişken için katsayılar sabit olmalı. `qe` tek bilinmeyenli doğrusal sistemde polinom katsayıların işaretlerini ve sıfır durumlarını ayrı işler. |
| 7. CAD ve niceleyici eleme | `algebra(cells,x>=t^2;x<=2,x,t)`, `algebra(qe,forall,x^2>=t,x,t)` | İlkinde t için [−√2,√2] iki uç ve bir açık hücre olarak, ikincide t≤0 elde edilir. `cells` doğrusal elemeden sonra kalan tek parametrede işaret hücrelerini kurar. `qe` son parametre verilirse ikinci dereceye kadar iki değişkenli CAD ile çalışır. `algebra(qe,exists,a*x^2+b*x+c<0,x)` diskriminant ve derece düşüşlerini işler. |
| 8. Parçalı ifade | `algebra(piece,x>0,1/x,0,x:0)` | Son argüman olmadan koşul ve iki dal döner. `x:0` ile yalnızca seçilen dal hesaplanır. Birden fazla değer için `x:1;y:2` biçimi kullanılır. |

Karşılaştırmalar <, ≤, > ve ≥ türündedir. Sistemlerde noktalı virgül mantıksal «ve» anlamındadır. Genel iç içe niceleyiciler ve sınırsız dereceli doğrusal olmayan sistemler bu komutların kapsamı dışındadır.

## 20. paket · İntegral yöntemleri

| Yöntem | Örnek | Kapsam |
|---|---|---|
| 1. Risch uzantısı | `integrate((7*x+10)/(sqrt(x+1)*(x+2)^(1/3)),x)` | N/(Qᵃ Sᵇ) için 0<a,b<1 ve pozitif tabanlarda H Q¹⁻ᵃ S¹⁻ᵇ biçiminde ilkel fonksiyon aranır. Polinom H, türev denkleminde tam kalan sıfırsa kabul edilir. Aynı yöntem `risch_integrate_with_conditions` içinde de çalışır. |
| 2. Kurallar | `quad(rule,2*x*cos(x^2)+2*x*exp(x^2),x)` | Doğrusallık, logaritmik türev ve polinom iç fonksiyonlu sin, cos, sinh, cosh, exp, ln dönüşümleri. Kural adı `trace` alanındadır. `integrate` de bu kuralları kullanır. |
| 3. Özel fonksiyonlar | `quad(binomial,1/2,2,1)` | Pozitif a,b,z için 0 ile z arasında t^(a−1)/(1+t)^b integralinin ₂F₁ ve Meijer G gösterimleri. `G(p,q;m,n;üst;alt;z)` sırası kullanılır. Yakınsarsa Pfaff serisinin sayısal değeri ayrıca verilir. |
| 4. Çok katlı | `quad(multi,x+y,x:0:y,y:0:1)` | Sonuç 1/2. 2–6 polinom sınır içten dışa uygulanır. Her ara sonuç `components` alanında bulunur. Ters sınırlar yönlü integral verir. |
| 5. Kontur ve rezidü | `quad(contour,1/(x^2+1),x,0,1,0.5)` | Pozitif yönlü çemberin merkezi (0,1), yarıçapı 0,5. Sonuç π. Paydanın doğrusal ve ikinci dereceli çarpanlarından gelen kutuplarda Laurent katsayıları sayısal hesaplanır. Kontura yakın belirsiz kutuplar reddedilir. Son satır gerçek ve sanal kısımdır. |
| 6. Esas değer ve tekillik | `quad(pv,1/x,x,-1,2)`, `quad(singular,(1+x)/sqrt(x),x,1)` | İlki log(2) verir. Basit rasyonel kutuplarda simetrik Cauchy limiti alınır. Uçta kutup ve yüksek kutup mertebesi reddedilir. İkincisi 0’dan üst sınıra P(x)/√x integralini x=t² ile hesaplar. |
| 7. Filon ve Levin | `quad(filon,x^2,x,0,1,1000,8)`, `quad(levin,x^2,x,0,1,1000,8)` | f(x) exp(iωx) için sırasıyla panel momentleri ve yardımcı diferansiyel denklem. Gerçek kısım kosinüs, sanal kısım sinüs integralidir. İkinci derece interpolasyon kullanılır. `estimated_error` panel sayısı ikiye katlandığındaki farktır. |
| 8. Sertifikalı integral | `quad(cert,1/(1+x^2),x,0,1,128)` | π/4’ü kapsayan `enclosure` ve orta nokta için dışa yuvarlanmış mutlak hata üst sınırı verilir. Doğal aralık integrali türev tanımlıysa ortalama değer kalanıyla daraltılır. Girdi sabitleri ve sınırlar binary64 değerleridir. |

Sayısal panel sayısı 1–4096 arasındadır. Sertifikalı komut dört işlem, sınırlı tam sayı üsleri ve karekök ile çalışır. Tanım aralığı doğrulanamayan paneller atlanmaz. Filon ve Levin yüksek frekans için tasarlanmıştır. Bu sayısal yöntemlerin hata tahmini sertifika sayılmaz.
