# 9. paket · Sembolik işlemler

Metin komutları `rustmath_universal::solve` ile çalışır. Polinomlarda tek harfli değişkenler ve tam sayı veya kesir katsayıları kullanın. `status` ve `evidence` alanlarını birlikte okuyun. Aritmetik veya derece sınırında sonuç alınamayabilir.

| İşlem | Örnek | Kapsam |
| --- | --- | --- |
| 1. Gröbner tabanı ve eleme | `groebner(x+y;x-y;x+y,x,y)`, `eliminate(x^2-y;x-2,x,y)` | Verilen değişken sırasına göre indirgenmiş leksikografik taban. Eleme ilk değişkeni kaldırır. En fazla 6 değişken, 12 polinom, girişte toplam derece 16. |
| 2. Cebirsel sayılar | `rootof((x^2-2)^2,x,2)` | Artan sırada ikinci farklı gerçek kök √2. İndis 1’den başlar. Derece en fazla 32. `root_intervals` rasyonel sınırları, `components[0]` karesiz monik polinomun sabit terimden başlayan katsayılarını, `value` varsa yaklaşımı verir. Rust tarafında `symbolic::RealAlgebraic::sign_of` bir polinomun bu kökteki işaretini hesaplar. |
| 3. Risch | `rustmath_core::risch::risch_integrate` ile `\operatorname{logistic}(x)` | Gerçek tanım kümesinde `log1p`, `expm1`, `logistic` ve `softplus` ifadelerini logaritma ve üstel fonksiyonlara açar. Temel fonksiyonlarla integral her zaman bulunamaz. |
| 4. Eliptik integraller | `integrate((x^4+1)/((1-x^2/3)*sqrt((1-x^2)*(1-x^2/2))),x)` | −1 < x < 1 için çift polinom payı (derece ≤ 20) ve (1−nx²)√((1−x²)(1−mx²)) paydasını Legendre F, E ve Π biçimlerine indirger. m ≠ 0, m ve n birden küçük. Türev örneklerle kontrol edilir. |
| 5. Limit ve açılım | `mlimit((3*x^4+3*y^6+x^3*y^2)/(x^4+y^6),x,0,y,0)`, `asymptotic((exp(x)-1)/x,x,0,3)` | Orijinde paydanın her değişkende saf çift kuvveti ve aynı işaretli baskın çift terimleri varsa ağırlıklı dereceyle tüm yollar denetlenir. Açılımlar sıfırda uygun analitik bileşimleri ve kutupları, sonsuzda rasyonel fonksiyonları kapsar. `components` satırları [kuvvet, katsayı], istenen mertebe 0–16. |
| 6. Silindirik cebirsel ayrıştırma (CAD) | `cad(x^2<=t,x,t)` | Bir eşitsizlik, x derecesi ≤ 2, t derecesi ≤ 6. `components` satırları [parametre hücresi, çözüm kümesi]. t < 0 için ∅, t = 0 için {0}, t > 0 için [−√t, √t]. Katsayı ve diskriminant kökleri ayrı hücrelerdir. |
| 7. Analitik devam | `continue_complex(sqrt,1:0;0:1;-1:0;0:-1;1:0)` | Asal daldan başlayan doğru parçaları boyunca `log`, `sqrt` ve `pow` (üçüncü argüman rasyonel üs). Noktalar gerçek:sanal biçiminde. `components[0]` gerçek kısım, sanal kısım ve logaritma dal indisini verir. Sıfırdan geçen veya geçiş yönü sayısal olarak belirsiz yollar reddedilir. |
| 8. Varsayımlar | `rustmath_core::simplify_with_assumptions` | x negatifse √(x⁶) = −x³, n tekse cos(πn) = −1. İşaret ve parite `AssumptionContext` üzerinden sağlanır. |

Regresyonlar için `cargo test --locked -p rustmath-universal --test package_nine` çalıştırın.
