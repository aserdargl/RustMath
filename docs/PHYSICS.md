# 10. paket · Diferansiyel denklemler ve fizik

Komutları `rustmath_universal::solve` ile veya JSON isteğinin `input` alanında kullanın. Örneğin `{"input":"radau(-1000*x,1,1/100,80)"}` için `components` satırları zaman ve x değerlerini içerir. Zaman sıfırda başlar. Sağ tarafı yazarken türev işaretini atlayın. Sayısal sonuçlar `Numeric` olarak işaretlenir. Adımları sıklaştırıp sonuçları karşılaştırın. Sabit adımlı yöntemler tolerans garantisi vermez.

## 1. Sembolik sistemler

`flow_exact(f,g,x0,y0)` komutu x′=f(x,y), y′=g(x,y) için ikinci dereceye kadar rasyonel polinomlar kabul eder. Başlangıç konumu veya hızıyla belirlenen değişmez doğru üzerindeki katsayıları tam kesirlerle karşılaştırır ve skaler Riccati denklemini çözer. Sonuçta iki kapalı ifade ve başlangıcı içeren aralığın koşulu vardır. İndirgeme bulunamazsa işlem desteklenmeyen biçim olarak döner.

- `flow_exact(x*y,y^2,2,1)` için x=2/(1−t), y=1/(1−t), t<1.
- `flow_exact(-x*y,x*y,1,1)` için x+y=2 korunur.

## 2. Sert sistemler

`bdf(f,x0,T,N)` adaptif TR-BDF2 kullanır. N deneme bütçesidir. Göreli tolerans 10⁻⁶, mutlak tolerans 10⁻⁹. `radau(f,x0,T,N)` iki aşamalı, üçüncü mertebe Radau IIA ile N eşit adım kullanır. Her ikisinde de N en çok 4096. Tek durum için x, iki durum için x ve y kullanın. Zaman t ile gösterilir.

- `bdf(-1000*x,1,1/100,4096)`
- `radau(-1000*(x-y);-y,1;1,1,32)`

## 3. Diferansiyel cebirsel sistem

`dae_index1(-y,y-x^2,1,1,1,64)` komutunda ilk iki ifade x′=−y ve 0=y−x² bağıntılarını, son dört sayı x₀, y₀, T ve adım sayısını verir. Örtük trapez adımında her iki denklem birlikte çözülür. Başlangıç tutarlılığı, cebirsel artık ve ∂g/∂y kontrol edilir. Kontroller ağ noktalarındadır. Yüksek indeks veya dal değişimi için garanti yoktur.

## 4. Gecikmeli denklem

`dde(z,1,1,2,64)` komutu x′(t)=x(t−1) ve sabit geçmiş 1 için x(2)=3,5 verir. Sıra `dde(f(t,x,z),geçmiş(t),τ,T,N)` şeklindedir. z gecikmiş değerdir. Tek sabit gecikme τ ≥ T/N gerekir. RK4 aşamaları arasındaki geçmiş değerleri doğrusal ara değerlemeyle bulunur. Bu işlem toplam doğruluk mertebesini sınırlayabilir.

## 5. Stokastik denklem

`sde(milstein,0,x,1,1,64,1024,42)` skaler Itô denklemi dx=f dt+g dW için yöntem, f, g, x₀, T, adım sayısı, yol sayısı ve tohum alır. `euler` Euler–Maruyama kullanır. `milstein` için g'nin x türevi gerekir. En az 2 yol ve en çok 500.000 yol-adım çifti kullanın. Satırlar zaman, örnek ortalaması, yansız örnek varyansı ve ilk yolu gösterir.

## 6. Başlangıç ve sınır değerleri

- `parabolic(k,b,c,f,u0,sol,sağ,L,T,n,m)` aralığı [0,L] olan uₜ=(kuₓ)ₓ+buₓ+cu+f problemini örtük Euler ile çözer. Katsayılar x ve t'ye bağlı olabilir. Difüzyon pozitiftir. Uçta g(t) Dirichlet, `a:d:g` ise a·u+d·∂ₙu=g koşuludur. Normal dışa yönelir. Örneğin `parabolic(1+x,-2,1,2-x-t,x,t,1:1:2+t,1,1,16,20)` için u=x+t.
- `parabolic2d(a,b,f,u0,g,Lx,Ly,T,nx,ny,m)` dikdörtgende uₜ=auₓₓ+buᵧᵧ+f için Peaceman–Rachford ADI kullanır. a ve b pozitif sabitlerdir. Kaynak f ve Dirichlet sınırı g, x,y,t değişkenlerini kullanabilir. Örneğin `parabolic2d(2,3,y^2-4-6*t,x^2,x^2+t*y^2,2,1,1,12,8,20)` için u=x²+ty².

n veya nx,ny uzay bölme sayıları, m zaman adımı sayısıdır. T anında [x,u] veya önce x artacak şekilde [x,y,u] satırları döner. Çözüm alanı aralık ve dikdörtgenle sınırlıdır.

## 7. Spektral yöntem ve adaptif sonlu elemanlar

Her iki yöntem [0,1] üzerinde −u″+q(x)u=f(x), q≥0 için q, f, sol değer, sağ değer ve çözünürlük alır.

- `chebyshev_bvp(1,2+x*(1-x),0,0,16)` Chebyshev–Lobatto düğümlerinde kollokasyon yapar. Son sayı 2–96 arası polinom derecesidir.
- `adaptive_fem(0,exp(-100*x),0,0,4)` sekiz doğrusal elemanla başlar. Hücre artıklarını ve türev sıçramalarını kullanarak toplam karesel hata göstergesinin en az yarısını kapsayan elemanları ikiye böler. Son sayı 1–10 arası iyileştirme turudur. Gösterge kesin hata sınırı vermez.

## 8. Kararlılık ve çatallanma

`phase(-x-y,x-y,0,0,1,0,1)` iki polinom, önerilen denge noktası, başlangıç noktası ve T alır. Jacobian izini, determinantını ve diskriminantını rasyonel hesaplar. RK45 yörüngesini [t,x,y] satırlarında verir. Hiperbolik olmayan noktaların doğrusal olmayan kararlılığı açık kalır.

`bifurcation(p*x-x^3,0,0)` komutu x′=f(x,p) için verilen (x,p) adayını denetler. Katlanma, transkritik ve süperkritik veya altkritik çatal çatallanmasını yerel Taylor katsayılarıyla tanır. Transkritik ve çatal durumlarında sabit bir denge dalı aranır. Satırlar kaydırılmış x kuvveti, p kuvveti ve katsayıyı içerir. Otomatik parametre taraması yapılmaz.

Odaklı testleri `cargo test --locked -p rustmath-universal --test package_ten` ile çalıştırabilirsiniz.
