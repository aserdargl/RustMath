"""Datenburg ↔ RustSheet native bridge.

Launches the pure-Rust `rustsheet-app` spreadsheet, chart studio, and RustMech-style
DoE/LHS experiment matrix generator with an optional pandas DataFrame / Datenburg
dataset payload, and returns the exported table (with units and X/Y/Z axis roles).
"""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from typing import Any


def default_executable() -> Path:
    root = Path(__file__).resolve().parents[2]
    release = root / "target" / "release" / "rustsheet-app.exe"
    if release.exists():
        return release
    return root / "target" / "debug" / "rustsheet-app.exe"


def dataframe_to_payload(
    frame: Any,
    name: str = "Datenburg Tablosu",
    units: dict[str, str] | None = None,
    axes: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Serialize a pandas DataFrame into RustSheet's `DatenburgTablePayload` JSON schema."""
    units = units or {}
    axes = axes or {}
    columns = []
    for col_name in frame.columns:
        title = str(col_name)
        series = frame[col_name]
        values = []
        for v in series.tolist():
            if v is None or (isinstance(v, float) and v != v):
                values.append(None)
            elif hasattr(v, "item"):
                values.append(v.item())
            else:
                values.append(v)
        columns.append(
            {
                "title": title,
                "unit": str(units.get(title, "")),
                "axis": str(axes.get(title, "")),
                "values": values,
            }
        )
    return {"name": name, "rows": len(frame), "columns": columns}


def payload_to_dataframe(payload: dict[str, Any]):
    """Convert an exported `DatenburgTablePayload` back into `(DataFrame, column_meta)`."""
    import pandas as pd

    data = {}
    meta = []
    for col in payload.get("columns", []):
        title = str(col.get("title") or "Col")
        unique = title
        suffix = 2
        while unique in data:
            unique = f"{title}_{suffix}"
            suffix += 1
        data[unique] = col.get("values", [])
        meta.append(
            {
                "name": unique,
                "unit": str(col.get("unit") or ""),
                "axis": str(col.get("axis") or "").lower(),
            }
        )
    return pd.DataFrame(data), meta


def open_in_rustsheet(
    frame: Any | None = None,
    name: str = "Datenburg Tablosu",
    units: dict[str, str] | None = None,
    axes: dict[str, str] | None = None,
    executable: Path | None = None,
) -> tuple[Any, list[dict[str, str]]] | None:
    """Launch RustSheet with optional DataFrame and return `(edited_df, column_meta)` if exported."""
    exe = Path(executable) if executable is not None else default_executable()
    if not exe.exists():
        raise FileNotFoundError(
            f"RustSheet executable not found at {exe}. Build it with: cargo build -p rustsheet-app --release"
        )

    with TemporaryDirectory(prefix="datenburg-rustsheet-") as tmpdir:
        tmp = Path(tmpdir)
        out_path = tmp / "rustsheet_out.json"
        cmd = [str(exe)]
        if frame is not None:
            in_path = tmp / "rustsheet_in.json"
            payload = dataframe_to_payload(frame, name=name, units=units, axes=axes)
            in_path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
            cmd.append(str(in_path))
        cmd.extend(["--datenburg-out", str(out_path)])

        subprocess.run(cmd, check=False)

        if not out_path.exists():
            return None
        exported = json.loads(out_path.read_text(encoding="utf-8"))
        return payload_to_dataframe(exported)
