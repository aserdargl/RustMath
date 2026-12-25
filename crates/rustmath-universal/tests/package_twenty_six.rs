use rustmath_universal::{Answer, Status, solve};
fn ok(s: &str) -> Answer {
    let a = solve(s);
    assert_eq!(a.status, Status::Solved, "{s} {a:?}");
    a
}
fn bad(s: &str) {
    assert_ne!(solve(s).status, Status::Solved, "{s}")
}

use rustmath_universal::signal::*;
fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-7, "{a} vs {b}")
}
#[test]
fn fourier() {
    assert_eq!(
        ok("signal(fft,2;2,1;2;3;4)").components[0],
        ["10", "-2", "-4", "0"]
    );
    let x = (0..24).map(|j| C::new(j as f64, 3.)).collect::<Vec<_>>();
    let d = [2, 3, 4];
    let y = fft(&d, &x, false).unwrap();
    for (v, w) in fft(&d, &y, true).unwrap().iter().zip(x) {
        near((*v - w).norm(), 0.)
    }
    bad("signal(fft,2;3,1;2)");
}
#[test]
fn design() {
    for kind in ["butterworth", "chebyshev", "elliptic"] {
        for n in 1..=12 {
            let sos = lowpass(kind, n, 1000., 100., 1., 50.).unwrap();
            let response = |w: f64| {
                let z = C::from_polar(1., -w);
                sos.iter()
                    .map(|&[b, c, d, a, e]| {
                        ((b + c * z + d * z * z) / (1. + a * z + e * z * z)).norm()
                    })
                    .product::<f64>()
            };
            near(
                response(std::f64::consts::PI / 5.),
                if kind == "butterworth" {
                    0.5f64.sqrt()
                } else {
                    10f64.powf(-0.05)
                },
            );
            if kind == "elliptic" && n == 4 {
                for (i, v) in [0.90028668, 0.01549115, 0.0029287].into_iter().enumerate() {
                    near(response((i + 1) as f64 * 0.5), v)
                }
            }
        }
    }
    assert!(lowpass("elliptic", 1, 1000., 100., 1., 0.5).is_none());
    ok("signal(filter,elliptic,4,1000,100,1,50,1;0;0;0)");
    bad("signal(filter,butterworth,4,1000,500,0,0)")
}
#[test]
fn wavelet() {
    let x = [2., 3., 4., 5.];
    let y = haar(&x, 2, false).unwrap();
    near(y[0], 7.);
    for (v, w) in haar(&y, 2, true).unwrap().into_iter().zip(x) {
        near(v, w)
    }
    ok("signal(haar,2;3;4;5,2)");
    bad("signal(haar,1;2;3,1)")
}
#[test]
fn time_frequency() {
    let a = ok("signal(spectrogram,1;0;-1;0,4,2)");
    assert_eq!(a.components.len(), 3);
    assert_eq!(a.components[0].len(), 3);
    assert_eq!(ok("signal(stft,1;0;-1;0,4,2)").components.len(), 6);
    bad("signal(stft,1;2,4,3)")
}
#[test]
fn power() {
    let a = ok("signal(psd,0;1;0;-1;0;1;0;-1,8,8,4)");
    near(a.value.unwrap(), 2.);
    near(
        a.components[0]
            .iter()
            .map(|v| v.parse::<f64>().unwrap())
            .sum(),
        0.5,
    )
}
#[test]
fn reconstruction() {
    let x = [1., 2., -2., 4., 0., 7., 9.];
    for n in [4, 5, 8] {
        let y = stft(&x, n, 2).unwrap();
        for (v, w) in istft(&y, x.len(), 2).unwrap().into_iter().zip(x) {
            near(v, w)
        }
    }
    let a = ok("signal(denoise,1.1;0.9;2.1;1.9,1,0.2)");
    for (v, w) in a.components[0].iter().zip([1., 1., 2., 2.]) {
        near(v.parse().unwrap(), w)
    }
    ok("signal(reconstruct,1;2;3;4;5,4,2)");
}
#[test]
fn images() {
    let y = ok("signal(image,sobel,0;1;2|0;1;2|0;1;2)");
    assert_eq!(y.components[1], ["0", "8", "0"]);
    bad("signal(image,blur,1;2|3)");
    ok("signal(image,sharpen,2)");
}
#[test]
fn classes() {
    let a = ok("signal(features,0;1;0;-1;0;1;0;-1,8)");
    assert_eq!(a.components[0][4], "2");
    assert_eq!(
        ok("signal(classify,0;1;0;-1,4,slow:0;1;0;-1|fast:1;-1;1;-1)").result,
        "slow"
    );
    bad("signal(classify,1;1;1;1,4,a:1;1;1;1|b:1;1;1;1)")
}
