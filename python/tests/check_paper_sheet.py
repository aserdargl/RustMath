"""Exercise PaperSheet off-screen: python check_paper_sheet.py <folder holding rustmath_py>"""
import json
import os
import sys
import threading
import time
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path[:0] = [sys.argv[1], str(Path(__file__).resolve().parents[1])]

from PyQt6.QtWidgets import QApplication

app = QApplication([])

import rustmath_py
from rustmath_qt.paper_sheet import RustMathPaperSheet

editor_result = json.loads(rustmath_py.solve_universal_editor_json("abs(x-2)=3"))
assert editor_result["answer"]["assurance"]["complete"] is True
assert len(editor_result["answer"]["roots"]) == 2
assert editor_result["math"]["nodes"] and editor_result["explanation"]
assert json.loads(rustmath_py.solve_universal_json("x^2=4"))["status"] == "Solved"
request = json.dumps({"input": "x^2+1=0", "domain": "complex"})
assert sorted(r["im"] for r in json.loads(rustmath_py.solve_universal_json(request))["roots"]) == [-1, 1]

jac = json.loads(rustmath_py.solve_universal_json("jacobian(x+y;2*x-y,x,y)"))
assert jac["variables"] == ["x", "y"]
assert jac["components"] == [["1", "1"], ["2", "-1"]]
assert len(json.loads(rustmath_py.solve_universal_json("x^2=2"))["root_intervals"]) == 2
units = json.loads(rustmath_py.solve_universal_json("units(2 [m] -> [cm])"))
assert (units["value"], units["unit"]) == (200, "cm")
stats_request = json.dumps({"task": "statistics", "input": "sample_variance([1,2,3])"})
assert json.loads(rustmath_py.solve_universal_json(stats_request))["value"] == 1
assert json.loads(rustmath_py.solve_universal_json("random(X~Normal(2,3);E(X^2))"))["result"] == "13"
assert json.loads(rustmath_py.solve_universal_json("laplacian(x^2+y^2,x,y)"))["result"] == "4"

KEYS = ("x_min", "x_max", "y_min", "y_max")
DOCUMENT = {"blocks": [
    {"kind": "text", "text": "not"},
    {"kind": "math", "expr": "a=2"},
    {"kind": "plot", "expr": "sin(x)", "x_min": -0.0012, "x_max": 1e-9},
    {"kind": "plot3d", "expr": "x*y", "x_min": -0.01, "x_max": 0.02, "y_min": 0, "y_max": 2500},
    {"kind": "table", "rows": 1, "cols": 2, "cells": [["1", "2"]]},
]}

sheet = RustMathPaperSheet()
sheet.load_dict(DOCUMENT)
blocks = sheet.to_dict()["blocks"]
assert [b["kind"] for b in blocks] == [b["kind"] for b in DOCUMENT["blocks"]]
assert (blocks[2]["x_min"], blocks[2]["x_max"]) == (-0.0012, 1e-9)
assert [blocks[3][k] for k in KEYS] == [-0.01, 0.02, 0, 2500]

# A damaged document leaves the current one in place.
for bad in ({"blocks": [{"kind": "math", "expr": "b=3"}, {"kind": "plot", "x_min": "abc"}]}, {"blocks": ["x"]}, [1]):
    try:
        sheet.load_dict(bad)
    except Exception:
        pass
    else:
        raise AssertionError(f"accepted {bad}")
    assert sheet.to_dict()["blocks"] == blocks

# Other threads keep running during a long computation.
longest = 0.0
done = threading.Event()


def work():
    rustmath_py.sample_curve_xy("sum(sin(k*x)/k, k, 1, 200)", "x", -10.0, 10.0, 20000)
    done.set()


threading.Thread(target=work).start()
start = last = time.perf_counter()
while not done.is_set():
    time.sleep(0.001)
    now = time.perf_counter()
    longest, last = max(longest, now - last), now
total = last - start
assert total > 0.2, f"computation too short to judge: {total:.3f} s"
assert longest < total / 2, f"blocked for {longest:.3f} s of {total:.3f} s"
print("OK", f"{total:.2f} s computation, longest pause {longest:.3f} s")
