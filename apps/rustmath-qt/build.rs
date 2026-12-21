use std::fs;
use std::path::{Path, PathBuf};

fn find_qt_sdk() -> PathBuf {
    let env_candidates = ["RUSTMATH_QT_SDK", "DATENBURG_QT_SDK", "QT_DIR", "QTDIR"];
    for var in env_candidates {
        if let Some(val) = std::env::var_os(var) {
            let p = PathBuf::from(val);
            if p.join("include").join("QtWidgets").exists() {
                return p;
            }
        }
    }

    for tool in ["qtpaths6", "qmake6", "qmake"] {
        if let Ok(out) = std::process::Command::new(tool).arg("-query").arg("QT_INSTALL_PREFIX").output()
            && out.status.success()
        {
            let prefix = String::from_utf8_lossy(&out.stdout).trim().to_string();
            let p = PathBuf::from(prefix);
            if p.join("include").join("QtWidgets").exists() {
                return p;
            }
        }
    }

    let known_paths = [
        r"C:\Qt\6.10.0\msvc2022_64",
        r"C:\Qt\6.8.0\msvc2022_64",
        r"C:\Qt\6.7.0\msvc2022_64",
        r"D:\Temp_Test\Datenburg_test\temp_test\test_files\datenburg\test_assets\qt_widgets_sdk\6.10.0\msvc2022_64",
        r"C:\test\test_datenburg\test_assets\qt_widgets_sdk\6.10.0\msvc2022_64",
    ];
    for candidate in known_paths {
        let p = PathBuf::from(candidate);
        if p.join("include").join("QtWidgets").exists() {
            return p;
        }
    }

    panic!(
        "Qt 6 SDK not found. Set RUSTMATH_QT_SDK (or QT_DIR) to your Qt 6 prefix directory (e.g. C:\\Qt\\6.10.0\\msvc2022_64)."
    );
}

fn copy_if_missing(src: &Path, dst: &Path) {
    if !src.exists() {
        return;
    }
    if dst.exists() {
        return;
    }
    if let Some(parent) = dst.parent() {
        let _ = fs::create_dir_all(parent);
    }
    let _ = fs::copy(src, dst);
}

fn deploy_qt_runtime(qt: &Path) {
    // Cargo uses either build/<crate>-<hash>/out or build/<crate>/<hash>/out.
    let Some(out_dir) = std::env::var_os("OUT_DIR").map(PathBuf::from) else {
        return;
    };
    let Some(profile_dir) = out_dir
        .ancestors()
        .find(|path| path.file_name().is_some_and(|name| name == "build"))
        .and_then(Path::parent)
    else {
        return;
    };

    let bin_dir = qt.join("bin");
    for dll in ["Qt6Core.dll", "Qt6Gui.dll", "Qt6Widgets.dll"] {
        copy_if_missing(&bin_dir.join(dll), &profile_dir.join(dll));
    }

    let plugins = qt.join("plugins");
    copy_if_missing(
        &plugins.join("platforms").join("qwindows.dll"),
        &profile_dir.join("platforms").join("qwindows.dll"),
    );
    copy_if_missing(
        &plugins.join("styles").join("qmodernwindowsstyle.dll"),
        &profile_dir.join("styles").join("qmodernwindowsstyle.dll"),
    );
}

fn main() {
    println!("cargo:rerun-if-changed=cpp/worksheet_controls.h");
    println!("cargo:rerun-if-changed=cpp/math_canvas.h");
    println!("cargo:rerun-if-env-changed=RUSTMATH_QT_SDK");
    println!("cargo:rerun-if-env-changed=DATENBURG_QT_SDK");
    println!("cargo:rerun-if-changed=cpp/rustmath_qt.cpp");
    println!("cargo:rerun-if-changed=cpp/rustmath_ffi.h");

    let qt = find_qt_sdk();
    let include = qt.join("include");

    let mut build = cc::Build::new();
    build
        .cpp(true)
        .std("c++17")
        .flag_if_supported("/Zc:__cplusplus")
        .flag_if_supported("/permissive-")
        .flag_if_supported("/utf-8")
        .include(&include)
        .include("cpp")
        .file("cpp/rustmath_qt.cpp");

    for module in ["QtCore", "QtGui", "QtWidgets"] {
        build.include(include.join(module));
    }

    build.compile("rustmath_qt_cpp");

    println!(
        "cargo:rustc-link-search=native={}",
        qt.join("lib").display()
    );
    for lib in ["Qt6Widgets", "Qt6Gui", "Qt6Core"] {
        println!("cargo:rustc-link-lib=dylib={lib}");
    }
    if cfg!(windows) {
        for sys_lib in ["user32", "shell32"] {
            println!("cargo:rustc-link-lib=dylib={sys_lib}");
        }
        deploy_qt_runtime(&qt);
    }
}
