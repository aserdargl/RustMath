# Matematiksel olgunlaştırma

## Dallar, yöntem seçimi ve doğrulama

| Girdi | Beklenen sonuç |
| --- | --- |
| `abs(2*x+3)=x+4` | −7/3 ve 1 |
| `abs(x-2)=3;y=x+1` | (−1,0) ve (5,6) |
| `x+y=5;abs(x-y)=1` | (2,3) ve (3,2) |
| `ln(x)=ln(2*x+3)` | Boş küme. Eşit argümanlar negatif olur. |
| `sqrt(x+1)=-2` | Boş küme. Kare alma işaret koşulunu kaldırmaz. |
| `ln(2*x-1)=ln(2*x-1)` | x > 1/2 |
| `abs(x-2)=2-x` | x ≤ 2 |
| `y'=y*(1-y)` | Açık `ode(...)` çağrısıyla aynı yönlendirme ve doğrulama |

Mutlak değerin işaret dalları ve birebir fonksiyonların eşit argümanları doğrusal sistemlere indirgenir. En fazla sekiz denklem, sekiz değişken ve 64 dal ele alınır. Her sonlu aday özgün bağıntıda rasyonel aritmetikle kontrol edilir. Karekökte işaret, logaritmada pozitiflik ve tek değişkenli sorularda verilen varsayımlar denetlenir. Çözümün nasıl bulunduğunu `trace`, tamlık durumunu `assurance.complete` gösterir. Örneğin `abs(x-2)=3` pozitiflik varsayımıyla yalnızca 5 verir. Uygun tek değişkenli özdeşlikler doğrudan tanım aralığına dönüşür.

Sınırlı aralıklı sorgular, karmaşık alan, doğrusal olmayan indirgemeler ve desteklenmeyen serbest parametreli aileler mevcut çözücülere gider. Sayısal aramanın eksik kalabileceği durumlarda `Partial` durumunu dikkate alın. ODE değişikliği, parantezle biten denklemlerin otomatik tanınmasını düzeltir. Çözüm ailesinin eksiksizliği için ek garanti vermez.

## İntegral ve hassasiyet

`integrate(x*ln(x)^2/(1+x^2),x)` için kısmi integrasyon ve polilogaritma kullanılır. Kural x > 0, c > 0, k = 1…16 ve m = 1 veya 2 için x^(k−1) ln(x)^m / (1+c x^k) biçimine uygulanır. Türev kontrolü yapılır. Örnek noktalarında denetlenen sonuçların güven düzeyi çıktıda ayrıca belirtilir.

Aritmetik sorular ana çözücünün kesir veya yüksek hassasiyetli ondalık değerlendirmesini kullanır. `What is 9007199254740993 minus 9007199254740992?` sonucu 1’dir. Yüksek hassasiyet gerektiğinde metin olan `result` alanını okuyun. `value` alanı kayan noktalıdır. Fizik soruları çift duyarlıkta kalır.

`Bir araç saatte 60 km hızla 2 saat 30 dakika gidiyor. Kaç km yol alır?` ve `A car travels at 60 km/h for 2 hours and 30 minutes. How far?` soruları 150 km verir. Birleşik süreler azalan birim sırasıyla tanınır. Birden fazla yolculuk aşaması otomatik olarak birleştirilmez.

## Çalışma zamanı ve uygulamalar

`runtime::Program::evaluate_parallel(xs, jobs, cancel)` büyük, kesin artan veya azalan dizileri en fazla 32 CPU iş parçacığına dağıtır. Sonuçlar giriş sırasını korur. Sırasız veya tekrarlı girişler mevcut çağrı içi önbelleği kullanır. Bellek ve işlem bütçeleri korunur. WebAssembly tek iş parçacığında çalışır.

MathSheet ve Qt tarafında `solve_equation` ile alınan `Answer` nesnesinin `math()` ve `explanation()` çıktılarını kullanın. Datenburg için `rustmath_py.solve_universal_editor_json(input)` aynı sunumu `answer`, `summary`, `math` ve `explanation` alanlarına yerleştirir. Önceki `solve_universal_json` biçimi korunur. Yeni Python çağrısı güncel yerel modül gerektirir.

## Bağımsız karşılaştırma

`cargo test -p rustmath-universal --test maturity` dal, ODE, integral, editör, doğal dil ve CPU bütçesi kontrollerini çalıştırır. `python tools/oracle/maturity.py` güncel `rustmath_py`, SymPy ve mpmath yüklü ortamda 48 kök kümesini ve 32 integral farkını karşılaştırır. İntegral testinde editöre verilen LaTeX yeniden okunur. Sayısal referans doğrudan integrandın 45 basamaklı kuadratüründen gelir.

### Yerel Wolfram Engine ile karşılaştırma

Wolfram Engine geliştirme sırasında isteğe bağlıdır. RustMath çalışma zamanına veya dağıtımına eklenmez. [Wolfram'ın etkinleştirme ve kullanım koşulları](https://www.wolfram.com/engine/faq/) geçerlidir. Windows'ta kurulumdan sonra kendi terminalinizde `wolframscript -activate` çalıştırıp Wolfram hesabınızla etkinleştirin. Parolaları komut satırına, test dosyalarına veya depoya kaydetmeyin.

Proje kökünde aşağıdaki PowerShell komutlarıyla önce çevrimdışı iletişim testlerini, sonra gerçek karşılaştırmayı çalıştırın.

```powershell
.venv\Scripts\python.exe -m unittest tools.oracle.test_maturity
.venv\Scripts\python.exe tools/oracle/maturity.py --wolfram
```

`--wolfram` önce `RUSTMATH_WOLFRAM_KERNEL` değişkenine, sonra PATH'e ve Windows'taki standart kurulum dizinlerine bakar. Belirli bir çekirdek seçmek için `--wolfram-kernel` ile doğrudan WolframKernel çalıştırılabilir dosyasının yolunu verin. WolframScript tek başına yeterli değildir.

Test sabit verilerden bir yerel betik oluşturur. 48 kök kümesini `SolveValues` ile kesir olarak, 32 integral farkını `NIntegrate` ile 40 basamak çalışma hassasiyetinde denetler. RustMath'in çift duyarlıklı değerlendirmesiyle karşılaştırmada bağıl tolerans 10⁻⁷, mutlak tolerans 10⁻⁹ olur. Çekirdek başlatılmazsa, yanıt eksikse veya sonuç farklıysa komut hata koduyla sonlanır. Çevrimdışı iletişim testleri tek başına gerçek çekirdeği doğrulamaz.

Wolfram seçeneği olmadan SymPy ve mpmath kontrolleri çalışır. İsteğe bağlı `--cmaple` kurulu Maple programının yolunu alır ve aynı 48 kök kümesini karşılaştırır.
