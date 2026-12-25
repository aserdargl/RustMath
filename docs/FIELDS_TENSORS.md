# Alan denklemleri ve tensör hesabı

`rustmath_universal::solve` metin alır. `solve_json` aynı komutu veya bir JSON isteğini kabul eder. Python ve WASM tarafında `solve_universal_json` kullanılabilir. `components` satırlarında sayılar metin olarak saklanır. `variables` alan çözümlerindeki sütunları, `trace` uygulanan yöntemi açıklar.

## 23. paket · Çok boyutlu FEM ve PDE

| Yöntem | Çalıştırılabilir örnek | Kapsam |
|---|---|---|
| 1. İki ve üç boyutlu FEM | `field(fem,quad,1,8,1,0)`, `field(fem,hex,1,4,1,0)` | Birim kare ve küpte −Δu=f. Tüm sınırda u=g. Sıra eleman, derece, eksen başına bölme, f, g. |
| 2. Elemanlar | `field(fem,tri,1,6,0,x+y)`, `field(fem,tet,1,3,0,x+y+z)` | Her kare iki üçgene, her küp altı tetrahedrona ayrılır. Dörtgen ve heksahedronlar doğrudan tensör çarpımı ile kurulur. |
| 3. Yüksek mertebe | `field(fem,tet,2,2,-4,x^2+y^2)` | Üçgen ve tetrahedronda P1/P2, dörtgen ve heksahedronda Q1/Q2/Q3. P2 kenar düğümleri komşu elemanlarda ortaktır. |
| 4. Uyarlamalı ağ | `field(adapt,tri,4,exp(-30*(x^2+y^2)),0,2)` | Son argüman en çok 5 tur. Birinci derecede komşu eğimlerin farkı ile aralık uzunluğunun çarpımı kullanılır. En büyük göstergenin %60'ına ulaşan aralıklar ikiye bölünür. Uyumlu ağ için aynı çizgiler her eksene taşınır. |
| 5. Sonlu hacimler | `field(fvm,12,0,x+y)` | Birim karede hücre merkezli akı dengesi, sınır yüzlerinde yarım hücre uzaklığı. Sütunlar x,y,u. |
| 6. Spektral eleman ve kesikli Galerkin | `field(spectral,2,-6*x,x^3)`, `field(dg,1+sin(2*pi*x),1,32,0.25,64)` | Karede üçüncü derece Gauss–Lobatto bazları. Ayrı DG komutu periyodik [0,1] aralığında uₜ+c uₓ=0 çözer. Başlangıç, hız, hücre sayısı, son zaman ve adım sayısı alır. |
| 7. Doğrusal olmayan zamana bağlı sistem | `field(system,-u*v,u*v,1,1,0.01,0.01,8,0.5,128)` | İki reaksiyon, iki başlangıç alanı, iki difüzyon katsayısı, düğüm sayısı, son zaman ve adım sayısı. Periyodik [0,1] üzerinde merkezî farklar ve Heun yöntemi. Reaksiyonlar x,t,u,v kullanabilir. |
| 8. Birleşik fizik | `field(thermo,2,1,10,0.1,20)` | Birim çubukta ısı kaynağı, iletkenlik, Young modülü, genleşme katsayısı ve bölme sayısı. İki uçta sıcaklık değişimi ve yer değiştirme sıfır. Durum tek yönlü ısıl genleşme ile bağlanır. Çıktı x,T,u,gerilme. |

FEM çıktısında x en hızlı değişen koordinattır. Son sütun düğüm değeridir. Kaynak terimi ve rijitlik Gauss kuadratürü ile hesaplanır. Doğrusal sistemler seyrek CSR ve önkoşullu CG ile çözülür. FEM için en fazla 16.000 düğüm ve 45 milyon yerel integrasyon işlemi bütçesi vardır. Birinci derecede en az iki bölme gerekir.

DG son andaki hücre merkezini, ortalamayı ve yerel [−1,1] koordinatındaki doğrusal katsayıyı verir. Akı rüzgâr yönüne göre seçilir. SSPRK3 için |c|Δt/h ≤ 1/3 aranır. Reaksiyon-difüzyon için DΔt/h² ≤ 1/2 her bileşende kontrol edilir. Sert reaksiyonlarda daha küçük adımlar gerekebilir. Ağ göstergeleri ve sayısal çözümler kesin hata sınırı sağlamaz.

### RustFEM bağlantısı

[thermal.rs](../integrations/rustfem/thermal.rs) hem `rust_fem` hem `rustmath-universal` kullanan ana uygulamada derlenen bir Rust modülüdür. Normal çalışma alanına RustMech yol bağımlılığı eklenmez. Modülü uygulamada `mod thermal;` ile dahil edip aşağıdaki çağrıyı kullanın.

```rust
use rustmath_universal::pde::{HeatBox, Volume};
let wall = HeatBox {
    element: Volume::Tet10, cells: [3, 2, 2], length: [1.; 3],
    k: 2., source: 0., ends: [1., 3.],
};
let solved = thermal::solve(&wall).unwrap();
assert!(solved.max_error < 1e-6);
```

Kutuya ait x ve y koordinatları sıfırdan başlatılır. x uçlarına sıcaklık verilir, diğer yüzler yalıtılır. RustFEM durağan sıcaklığı ve eleman akılarını hesaplar. RustMath düğüm değerlerini sabit kaynaklı duvarın analitik çözümüyle karşılaştırır. Modüldeki `wall` testi HEX8, TET4 ve TET10 için sıcaklık ve akıyı doğrular. Bu bağlantı masaüstü uygulamaya otomatik kurulmaz.

## 24. paket · Tensör ve diferansiyel geometri

| Yöntem | Örnek | Sonuç ve gösterim |
|---|---|---|
| 1. Tensör işlemleri | `tensor(outer,[1,2],[[1,2],[3,4]])`, `tensor(permute,[[1,2],[3,4]],1;0)` | Dış çarpım ve sıfır tabanlı eksen permütasyonu. Mertebe sabit değildir. Depolama sınırı 200.000 bileşendir. |
| 2. Einstein toplamı | `tensor(einsum,ij;jk->ik,[[1,2],[3,4]],[[2,0],[0,3]])`, `tensor(einsum,ii->,[[2,3],[4,5]])` | Noktalı virgül girdi tensörlerini ayırır. Çıktıda olmayan indisler toplanır. İkinci örnek iz alır ve 7 döndürür. Rust API kuralında girişler virgülle ayrılır. |
| 3. Koordinat dönüşümü | `tensor(coords,cyl,cart,2;pi/2;3,1;0;0)` | `cart` (x,y,z), `cyl` (ρ,φ,z), `sphere` (r,θ,φ). θ kutup, φ azimut açısıdır. Açılar radyandır. İsteğe bağlı vektör ortonormal yerel bazda dönüştürülür. Tekil bazda vektör dönüşümü reddedilir. |
| 4. Türev ve indis konumu | `tensor(cov,r;y,diag(1,r^2),u,[1,0])`, `tensor(contra,r;y,diag(1,r^2),scalar,y)`, `tensor(raise,r;y,diag(1,r^2),0,[1,2])` | Her eksen için `u` üst, `d` alt indis belirtir. `scalar` indis içermez. Türev indisi sona eklenir. `contra` bu son indisi yükseltir. `raise` ve `lower` seçilen eksene ters metrik veya metrik uygular. |
| 5. Metrik ve bağlantı | `tensor(metric,r;y,diag(1,r^2))`, `tensor(inverse,r;y,diag(1,r^2))`, `tensor(christoffel,r;y,diag(1,r^2))` | 1–4 boyutlu simetrik metrik. `diag` veya iç içe satırlar kabul edilir. Geçerlilik için determinant sıfır olmamalıdır. Bağlantı sırası Γⁱⱼₖ. |
| 6. Eğrilik | `tensor(riemann,r;y,diag(1,r^2))`, `tensor(ricci,x;y,diag(1,sin(x)^2))`, `tensor(scalar,x;y,diag(1,sin(x)^2))`, `tensor(einstein,x;y,diag(1,sin(x)^2))` | Rⁱⱼₖₗ, Ricci, skaler eğrilik ve Einstein tensörü. Düz kutupsal uzayda Riemann sıfır, birim kürede skaler eğrilik 2 bulunur. |
| 7. Dış cebir | `tensor(wedge,x;y,1,[0,1],1,[1,0])`, `tensor(exterior,x;y,1,[-y,x])` | 1–10 boyutta derece ve artan indisli katsayılar. Örneğin üç boyutlu 2-form sırası xy,xz,yz. Örnekler −dx∧dy ve 2dx∧dy verir. |
| 8. Sadeleştirme ve türev | `tensor(simplify,[x-x,x*1])`, `tensor(partial,x;y,[x*y,x+y])`, `tensor(ad,x;y,2;3,[x*y,x^2+y])` | Bileşen bazında cebirsel sadeleştirme, sembolik kısmi türev ve ters mod otomatik türev. `ad` her satırda değeri ve değişken sırasındaki türevleri verir. |

Sembolik sonuçlar `result` içinde iç içe dizidir. `components` son ekseni satır olarak korur. Rust tarafında `rustmath_core::fields` modülündeki `Tensor`, `contract`, `Form` ve `geometry` doğrudan kullanılabilir.
