"""Assemble a RustMath CLI and browser bundle from existing Cargo outputs (Python 3.11+)."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile

ROOT = Path(__file__).resolve().parents[1]
WASM = ROOT / "crates/rustmath-wasm"
WINDOWS = sys.platform == "win32"


def read_toml(path):
    with path.open("rb") as stream:
        return tomllib.load(stream)


def bindgen_version():
    packages = read_toml(WASM / "Cargo.lock")["package"]
    return next(p["version"] for p in packages if p["name"] == "wasm-bindgen")


def assemble(target, output, tag, profile):
    version = read_toml(ROOT / "Cargo.toml")["workspace"]["package"]["version"]
    if tag and tag != f"v{version}":
        raise ValueError(f"Release tag {tag} does not match v{version}")
    if read_toml(WASM / "Cargo.toml")["package"]["version"] != version:
        raise ValueError("WASM version differs from the workspace")
    actual = subprocess.check_output(["wasm-bindgen", "--version"], text=True).split()[-1]
    if actual != bindgen_version():
        raise ValueError(f"Expected wasm-bindgen {bindgen_version()}, got {actual}")

    platform = "windows" if WINDOWS else "linux"
    name = f"rustmath-v{version}-{platform}-x86_64"
    if profile == "debug":
        name += "-test"
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output, suffix="_x") as tmp:
        bundle = Path(tmp) / name
        playground = bundle / "playground"
        playground.mkdir(parents=True)
        shutil.copy2(ROOT / "LICENSE", bundle)
        for doc in ("README.md", "README.tr.md"):
            text = (ROOT / doc).read_text(encoding="utf8")
            (bundle / doc).write_text(
                text.replace("](crates/rustmath-universal/README.md", "](SOLVER.md"),
                encoding="utf8",
            )
        shutil.copy2(ROOT / "crates/rustmath-universal/README.md", bundle / "SOLVER.md")
        cli = "rustmath-cli.exe" if WINDOWS else "rustmath-cli"
        shutil.copy2(target / profile / cli, bundle)
        result = subprocess.check_output(
            [bundle / cli, "--to", "decimal", "--digits", "0", "--rounding",
             "half-even", "sin(pi/6)+1"], text=True, timeout=30)
        if result.strip() != "2":
            raise ValueError("CLI failed the decimal midpoint check")
        for asset in ("index.html", "solver.js", "solver-worker.js"):
            shutil.copy2(WASM / "playground" / asset, playground)
        pkg = playground / "pkg"
        subprocess.run([
            "wasm-bindgen", "--target", "web", "--out-dir", pkg,
            target / "wasm32-unknown-unknown/release/rustmath_wasm.wasm",
        ], check=True)
        subprocess.run(["node", ROOT / "tools/check_playground.mjs", playground], check=True)
        if WINDOWS:
            archive = output / f"{name}.zip"
            with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as dest:
                for item in bundle.rglob("*"):
                    if item.is_file():
                        dest.write(item, item.relative_to(tmp))
        else:
            archive = output / f"{name}.tar.gz"
            with tarfile.open(archive, "w:gz") as dest:
                dest.add(bundle, arcname=name)
        # Inspect the actual distribution, not only the staging directory.
        required = {f"{name}/{path}" for path in (
            cli, "LICENSE", "README.md", "README.tr.md", "SOLVER.md", "playground/index.html", "playground/solver.js",
            "playground/solver-worker.js", "playground/pkg/rustmath_wasm.js",
            "playground/pkg/rustmath_wasm_bg.wasm",
        )}
        if WINDOWS:
            with zipfile.ZipFile(archive) as packed:
                present = {f.filename for f in packed.infolist() if f.file_size}
                if packed.testzip() is not None:
                    raise ValueError("Damaged ZIP entry")
        else:
            with tarfile.open(archive, "r:gz") as packed:
                present = {f.name for f in packed if f.isfile() and f.size}
                if not packed.getmember(f"{name}/{cli}").mode & 0o111:
                    raise ValueError("CLI is not executable")
        if required - present:
            raise ValueError(f"Missing bundle files {sorted(required - present)}")
        with archive.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        archive.with_name(archive.name + ".sha256").write_text(
            f"{digest}  {archive.name}\n", encoding="ascii")
        print(archive)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=Path, default=os.getenv("CARGO_TARGET_DIR", "target"))
    parser.add_argument("--output", type=Path, default=Path("dist"))
    parser.add_argument("--tag", default=os.getenv("RELEASE_TAG"))
    parser.add_argument("--test-cli", action="store_true",
                        help="Use a debug CLI for local packaging tests only")
    args = parser.parse_args()
    if args.test_cli and args.tag:
        parser.error("A release requires a release CLI")
    assemble(args.target.resolve(), args.output.resolve(), args.tag,
             "debug" if args.test_cli else "release")
