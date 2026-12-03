use std::collections::HashMap;
use std::fmt;
use std::ops::{Add, Div, Mul, Neg, Sub};

use serde::{Deserialize, Serialize};

use crate::cas::Expr;

/// Complex number `re + im * i`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Complex {
    pub re: f64,
    pub im: f64,
}

impl Complex {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };
    pub const ONE: Self = Self { re: 1.0, im: 0.0 };
    pub const I: Self = Self { re: 0.0, im: 1.0 };

    pub fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn from_real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }

    pub fn from_polar(r: f64, theta: f64) -> Self {
        Self {
            re: r * theta.cos(),
            im: r * theta.sin(),
        }
    }

    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn arg(self) -> f64 {
        self.im.atan2(self.re)
    }

    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }

    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }

    pub fn is_real(self) -> bool {
        self.im.abs() < 1e-10
    }

    pub fn cleaned(self) -> Self {
        Self {
            re: if self.re.abs() < 1e-12 { 0.0 } else { self.re },
            im: if self.im.abs() < 1e-12 { 0.0 } else { self.im },
        }
    }

    pub fn exp(self) -> Self {
        let r = self.re.exp();
        Self::new(r * self.im.cos(), r * self.im.sin())
    }

    pub fn ln(self) -> Self {
        Self::new(self.abs().ln(), self.arg())
    }

    pub fn sqrt(self) -> Self {
        let r = self.abs();
        let re = ((r + self.re).max(0.0) * 0.5).sqrt();
        let im_mag = ((r - self.re).max(0.0) * 0.5).sqrt();
        let im = if self.im < 0.0 { -im_mag } else { im_mag };
        Self::new(re, im)
    }

    pub fn powc(self, exp: Self) -> Self {
        if self.norm_sqr() == 0.0 {
            if exp.re == 0.0 && exp.im == 0.0 {
                return Self::ONE;
            }
            return Self::ZERO;
        }
        (self.ln() * exp).exp()
    }

    pub fn sin(self) -> Self {
        Self::new(
            self.re.sin() * self.im.cosh(),
            self.re.cos() * self.im.sinh(),
        )
    }

    pub fn cos(self) -> Self {
        Self::new(
            self.re.cos() * self.im.cosh(),
            -self.re.sin() * self.im.sinh(),
        )
    }

    pub fn tan(self) -> Self {
        self.sin() / self.cos()
    }

    pub fn sinh(self) -> Self {
        Self::new(
            self.re.sinh() * self.im.cos(),
            self.re.cosh() * self.im.sin(),
        )
    }

    pub fn cosh(self) -> Self {
        Self::new(
            self.re.cosh() * self.im.cos(),
            self.re.sinh() * self.im.sin(),
        )
    }

    pub fn tanh(self) -> Self {
        self.sinh() / self.cosh()
    }

    pub fn format_latex(self) -> String {
        let c = self.cleaned();
        if c.im == 0.0 {
            return fmt_f(c.re);
        }
        if c.re == 0.0 {
            if (c.im - 1.0).abs() < 1e-10 {
                return "i".into();
            }
            if (c.im + 1.0).abs() < 1e-10 {
                return "-i".into();
            }
            return format!("{}i", fmt_f(c.im));
        }
        let sign = if c.im >= 0.0 { "+" } else { "-" };
        let abs_im = c.im.abs();
        let im_str = if (abs_im - 1.0).abs() < 1e-10 {
            "i".to_string()
        } else {
            format!("{}i", fmt_f(abs_im))
        };
        format!("{} {} {}", fmt_f(c.re), sign, im_str)
    }

    pub fn format_polar_latex(self) -> String {
        let r = self.abs();
        let theta_deg = self.arg().to_degrees();
        format!("{} \\angle {}^\\circ", fmt_f(r), fmt_f(theta_deg))
    }
}

fn fmt_f(v: f64) -> String {
    if !v.is_finite() {
        return format!("{}", v);
    }
    if (v - v.round()).abs() < 1e-10 && v.abs() < 1e12 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{:.6}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

impl fmt::Display for Complex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.format_latex())
    }
}

impl Add for Complex {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl Sub for Complex {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl Mul for Complex {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl Div for Complex {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        let denom = rhs.norm_sqr();
        Self::new(
            (self.re * rhs.re + self.im * rhs.im) / denom,
            (self.im * rhs.re - self.re * rhs.im) / denom,
        )
    }
}

impl Neg for Complex {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}

/// Evaluate a symbolic `Expr` over the complex numbers `ℂ` (recognizing `i` and `j` as √(-1)).
pub fn eval_complex(expr: &Expr, vars: &HashMap<String, Complex>) -> Result<Complex, String> {
    match expr {
        Expr::Num(v) => Ok(Complex::from_real(*v)),
        Expr::ExactInt(s) => Ok(Complex::from_real(
            s.parse::<f64>()
                .map_err(|_| format!("Geçersiz tam sayı: {}", s))?,
        )),
        Expr::Var(name) => {
            if let Some(&v) = vars.get(name) {
                return Ok(v);
            }
            match name.as_str() {
                "i" | "j" => Ok(Complex::I),
                "pi" | "π" => Ok(Complex::from_real(std::f64::consts::PI)),
                "e" => Ok(Complex::from_real(std::f64::consts::E)),
                "tau" | "τ" => Ok(Complex::from_real(std::f64::consts::TAU)),
                _ => Err(format!("Tanımsız karmaşık değişken: {}", name)),
            }
        }
        Expr::Neg(a) => Ok(-eval_complex(a, vars)?),
        Expr::Add(a, b) => Ok(eval_complex(a, vars)? + eval_complex(b, vars)?),
        Expr::Sub(a, b) => Ok(eval_complex(a, vars)? - eval_complex(b, vars)?),
        Expr::Mul(a, b) => Ok(eval_complex(a, vars)? * eval_complex(b, vars)?),
        Expr::Div(a, b) => {
            let bv = eval_complex(b, vars)?;
            if bv.norm_sqr() < 1e-24 {
                return Err("Karmaşık sıfıra bölme hatası".into());
            }
            Ok(eval_complex(a, vars)? / bv)
        }
        Expr::Pow(a, b) => Ok(eval_complex(a, vars)?.powc(eval_complex(b, vars)?)),
        Expr::Abs(a) => Ok(Complex::from_real(eval_complex(a, vars)?.abs())),
        Expr::Call(name, arg) => {
            let z = eval_complex(arg, vars)?;
            match name.as_str() {
                "sin" => Ok(z.sin()),
                "cos" => Ok(z.cos()),
                "tan" => Ok(z.tan()),
                "sinh" => Ok(z.sinh()),
                "cosh" => Ok(z.cosh()),
                "tanh" => Ok(z.tanh()),
                "exp" => Ok(z.exp()),
                "ln" => Ok(z.ln()),
                "log" => Ok(z.ln() / Complex::from_real(10.0_f64.ln())),
                "sqrt" => Ok(z.sqrt()),
                "abs" => Ok(Complex::from_real(z.abs())),
                "re" | "Re" => Ok(Complex::from_real(z.re)),
                "im" | "Im" => Ok(Complex::from_real(z.im)),
                "arg" | "angle" => Ok(Complex::from_real(z.arg())),
                "conj" => Ok(z.conj()),
                _ => Err(format!("Karmaşık `{}` fonksiyonu desteklenmiyor", name)),
            }
        }
        Expr::Equation(_, rhs) => eval_complex(rhs, vars),
        Expr::Factorial(a) => {
            let z = eval_complex(a, vars)?;
            if !z.is_real() || z.re < 0.0 || (z.re - z.re.round()).abs() > 1e-9 || z.re > 170.0 {
                return Err("Faktöriyel yalnızca 0..170 arası tam sayılar için tanımlı".into());
            }
            let n = z.re.round() as u64;
            let mut acc = 1.0;
            for k in 2..=n {
                acc *= k as f64;
            }
            Ok(Complex::from_real(acc))
        }
        Expr::Sum { var, start, end, body } => {
            let s = eval_complex(start, vars)?.re.round() as i64;
            let e = eval_complex(end, vars)?.re.round() as i64;
            if (e - s).abs() > 10_000 {
                return Err("Toplam aralığı çok büyük".into());
            }
            let mut local = vars.clone();
            let mut acc = Complex::ZERO;
            for k in s..=e {
                local.insert(var.clone(), Complex::from_real(k as f64));
                acc = acc + eval_complex(body, &local)?;
            }
            Ok(acc)
        }
        Expr::Prod { var, start, end, body } => {
            let s = eval_complex(start, vars)?.re.round() as i64;
            let e = eval_complex(end, vars)?.re.round() as i64;
            if (e - s).abs() > 10_000 {
                return Err("Çarpım aralığı çok büyük".into());
            }
            let mut local = vars.clone();
            let mut acc = Complex::ONE;
            for k in s..=e {
                local.insert(var.clone(), Complex::from_real(k as f64));
                acc = acc * eval_complex(body, &local)?;
            }
            Ok(acc)
        }
        Expr::Integral { .. } => Err("Karmaşık integral için reel değerlendirme kullanın".into()),
        Expr::CallMulti(name, _) => Err(format!("Karmaşık çok argümanlı `{}` fonksiyonu desteklenmiyor", name)),
        Expr::Index(_, _) => Err("İndeksli ifade karmaşık skaler olarak değerlendirilemiyor".into()),
        Expr::Piecewise(_) | Expr::Compare(_, _, _) => {
            Err("Karşılaştırma / parçalı fonksiyon için reel değerlendirme kullanın".into())
        }
    }
}
