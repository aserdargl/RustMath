pub struct FormulaPreset {
    pub title: &'static str,
    pub category: &'static str,
    pub latex: &'static str,
}

pub fn formula_presets() -> &'static [FormulaPreset] {
    &[
        FormulaPreset {
            title: "İkinci Dereceden Kök Formülü",
            category: "Cebir",
            latex: r"x = \frac{-b \pm \sqrt{b^{2} - 4ac}}{2a}",
        },
        FormulaPreset {
            title: "Grafik & Türev Örneği",
            category: "Analiz",
            latex: r"\sin\left(x\right) + \frac{x^{2}}{4} - 1",
        },
        FormulaPreset {
            title: "Belirli İntegral (Sayısal Hesap)",
            category: "Kalkülüs",
            latex: r"\int_{0}^{3} x^{2} dx",
        },
        FormulaPreset {
            title: "Seri Toplamı (Basel Yaklaşımı)",
            category: "Seriler",
            latex: r"\sum_{n=1}^{10} \frac{1}{n^{2}}",
        },
        FormulaPreset {
            title: "Euler Özdeşliği",
            category: "Analiz",
            latex: r"e^{i\pi} + 1 = 0",
        },
        FormulaPreset {
            title: "Poisson Oranı (Elastisite)",
            category: "Mühendislik",
            latex: r"\nu = -\frac{\varepsilon_{x}}{\varepsilon_{y}} = -\frac{\Delta W / W_{0}}{\Delta L / L_{0}}",
        },
        FormulaPreset {
            title: "3×3 Matris & Determinant",
            category: "Lineer Cebir",
            latex: r"\begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix}",
        },
        FormulaPreset {
            title: "Parçalı Fonksiyon (Cases)",
            category: "Analiz",
            latex: r"f\left(x\right) = \begin{cases} x^{2} & x \geq 0 \\ -x & x < 0 \end{cases}",
        },
        FormulaPreset {
            title: "Fourier Dönüşümü",
            category: "Sinyal",
            latex: r"\hat{f}\left(\xi\right) = \int_{-\infty}^{\infty} f\left(x\right) e^{-2\pi i x \xi} dx",
        },
        FormulaPreset {
            title: "Gauss Çan Eğrisi",
            category: "İstatistik",
            latex: r"\frac{1}{\sqrt{2\pi}} e^{-\frac{x^{2}}{2}}",
        },
    ]
}
