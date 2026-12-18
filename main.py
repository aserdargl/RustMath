"""RustMath PyQt6 demo kök başlatıcısı (PyCharm'da doğrudan Run ile çalıştırabilirsiniz)."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PYTHON_DIR = ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from rustmath_qt.demo_qt import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
