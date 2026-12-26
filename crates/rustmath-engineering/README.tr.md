# RustMath mühendislik hesapları

Bu paketi kullanmak için tüketici projenin Cargo.toml dosyasında `rustmath-engineering` bağımlılığını bu klasöre yönlendirin. Örneğin RustMath içindeki başka bir paketten erişmek için aşağıdaki satırı bağımlılıklara ekleyebilirsiniz.

```toml
rustmath-engineering = { path = "../rustmath-engineering" }
```

Tüm indisler sıfırdan başlar. Girdiler birimsiz sayılardır; büyüklükleri önce aynı birim sistemine çevirin. [Çalıştırılabilir örnekler](README.md) ve [doğruluk testleri](tests/engineering.rs) altı modülün birlikte nasıl kullanıldığını gösterir. RustMath kökünde `cargo test --locked -p rustmath-engineering` komutuyla ikisini de çalıştırabilirsiniz.

| Modül | Girdi ve işlem | Sonucu yorumlarken |
|---|---|---|
| `sparse` | `Csr::assemble` satır, sütun ve değer üçlülerini toplar. `apply` vektörle, `multiply` başka bir seyrek matrisle çarpar. | `solve_cg` simetrik pozitif tanımlı matris ister. Sonuçtaki `residual_norm`, yeniden hesaplanan ‖Ax−b‖₂ değeridir. Tolerans mutlaktır. |
| `tensor` | `contract` eşlenen eksenleri toplar. Boş eksen listesi dış çarpım verir. `trace` iki eksen üzerinden iz alır. | Sonuçta önce sol tensörün, sonra sağ tensörün eşlenmeyen eksenleri kalır. `transform_axis` ile bir indise metrik veya ters metrik uygulanabilir. |
| `programming` | `solve` doğrusal amaç fonksiyonunu en küçükler veya en büyükler. Her değişken sürekli, tamsayılı veya ikili olabilir. Kısıt matrisi CSR biçimindedir. | `Optimal` çözücü toleransları içinde en iyi sonucu, `Feasible` yalnızca uygun çözümü bildirir. `Infeasible` ve `Unbounded` ayrı hatalardır. |
| `geometry` | `delaunay` düzlemde üçgenleri, dış sınırı ve alanı döndürür. `convex_hull_3d` dışbükey cismin köşelerini, üçgen yüzlerini, yüzey alanını ve hacmini hesaplar. | 2B indisler girdi noktalarına, 3B indisler dönen köşelere aittir. Dışbükey zarf içbükey bölgeleri ve boşlukları doldurur. |
| `graph` | `Network` yönsüz graf üzerinde bileşenleri, en kısa yolu, minimum yayılım ormanını, eşlemeyi, renklendirmeyi ve seyrek Laplasyeni hesaplar. `max_flow` yönlü ağlarda çalışır. | Ağırlıklar negatif olamaz. Eşleme kenar sayısını en büyükler. Açgözlü renklendirme en az renk sayısını garanti etmez. Akış kapasiteleri tamsayıdır. |
| `differential` | `Geometry::at` metrik ifadelerinin sembolik türevlerini alır ve verilen noktada Christoffel sembollerini, Riemann ve Ricci tensörlerini, skaler eğriliği hesaplar. | Küçük boyutlu, düzgün ve tekil olmayan bir koordinat bölgesi kullanın. Riemann tensörü n⁴ bileşen tutar. Sonuçlar sayısaldır. |

## Denetim örnekleri

- **Optimizasyon** — 2x + 3y ≤ 5 kısıtında 3x + 4y için negatif olmayan sürekli değişkenlerle en yüksek değer 7,5 olur. x tamsayı, y ikili olduğunda x = y = 1 ile 7 elde edilir.
- **Diferansiyel geometri** — Kutupsal düzlemde metrik köşegeni (1, r²) olur. Bazı Christoffel sembolleri sıfırdan farklı olsa da skaler eğrilik sıfırdır. Birim kürede (1, sin²θ) metriğinin skaler eğriliği 2’dir.
- **Graf ve matris** — Ağırlıklı grafın L = D − A Laplasyeni sabit vektörü sıfıra götürür. Bu nedenle kısıtsız graf Laplasyenini doğrudan pozitif tanımlı sistem çözücüsüne vermeyin.
