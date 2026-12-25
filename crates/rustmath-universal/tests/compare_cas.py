"""Optional local Wolfram/Maple reference cases for the existing lab CLI.

Only built-in templates are sent to a local CAS. No user expressions are
evaluated as Wolfram Language or Maple source.
"""
import argparse
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

# Reference outputs are either scalars or the value of the explicit
# solution at a pair of independently chosen points.
def templates(k):
    yield "algebra", f"({k}^2+7)/({k}+3)", f"({k}^2+7)/({k}+3)", f"({k}^2+7)/({k}+3)"
    yield "integrals", f"integrate(x*cos({k}*x^2),x,0,1)", f"Integrate[x Cos[{k} x^2],{{x,0,1}}]", f"int(x*cos({k}*x^2),x=0..1)"
    yield "calculus", f"limit((x^2-{k*k})/(x-{k}),x,{k})", f"Limit[(x^2-{k*k})/(x-{k}),x->{k}]", f"limit((x^2-{k*k})/(x-{k}),x={k})"
    yield "linear_algebra", rf"matrix(\det\begin{{pmatrix}}{k}&2\\3&4\end{{pmatrix}})", f"Det[{{{{{k},2}},{{3,4}}}}]", f"LinearAlgebra:-Determinant(Matrix([[{k},2],[3,4]]))"
    yield "optimization", f"global_minimize((x-{k})^2+1,x,0,100)", f"MinValue[{{(x-{k})^2+1,0<=x<=100}},x]", f"minimize((x-{k})^2+1,x=0..100)"
    yield "statistics", f"mean({k},2,5)", f"Mean[{{{k},2,5}}]", f"Statistics:-Mean([{k},2,5])"
    yield "special", rf"certified(\operatorname{{erf}}({k}/10),14)", f"Erf[{k}/10]", f"erf({k}/10)"
    yield "engineering", f"units({k} [cm] -> [m])", f'QuantityMagnitude[UnitConvert[Quantity[{k},"Centimeters"],"Meters"]]', f"convert({k},units,cm,m)"
    for t in (1, 2):
        yield "differential", f"ode(y'={k}*x,y(0)=1)", f"DSolveValue[{{y'[x]=={k} x,y[0]==1}},y[x],x]/.x->{t}", f"eval(rhs(dsolve({{diff(y(x),x)={k}*x,y(0)=1}},y(x))),x={t})"


def run(engine, lab, exe):
    wolfram = engine == "wolfram"
    binary = exe or shutil.which("wolframscript" if wolfram else "cmaple")
    if not binary:
        raise SystemExit(f"{engine} executable not found")
    cases = [row for k in (1, 3, 7, 13, 21) for row in templates(k)]
    code = []
    for i, (_, _, w, m) in enumerate(cases):
        if wolfram:
            code.append(f'Print["RM{i}=",ToString[N[({w}),16],InputForm]];')
        else:
            code.append(f'printf("RM{i}=%.16g\\n",evalf[18]({m})):')
    cmd = [binary, "-local", "-code", "\n".join(code)] if wolfram else [binary, "-q"]
    proc = subprocess.run(cmd, input="" if wolfram else "\n".join(code)+"\nquit;\n",
                          text=True, capture_output=True, timeout=120)
    if proc.returncode:
        raise SystemExit(proc.stderr or proc.stdout)
    values = dict(re.findall(r"(?m)^\s*RM(\d+)=([^\r\n]+)", proc.stdout))
    rows = {}
    for i, (group, expr, _, _) in enumerate(cases):
        val = float(re.sub(r"`[\d.]*", "", values[str(i)]).replace("*^","e"))
        if not math.isfinite(val):
            raise ValueError(expr)
        row = rows.setdefault(expr, {"group":group,"request":{"input":expr}})
        if group == "differential":
            points = row.setdefault("samples",[])
            points.append([len(points)+1,val])
        else:
            row["value"] = val
    with tempfile.TemporaryDirectory(suffix="_x") as tmp:
        path = Path(tmp) / "cases.jsonl"
        path.write_text("".join(json.dumps(row)+"\n" for row in rows.values()),encoding="utf8")
        return subprocess.call([lab, str(path)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", choices=("wolfram", "maple"))
    parser.add_argument("lab")
    parser.add_argument("--exe")
    args = parser.parse_args()
    sys.exit(run(args.engine, args.lab, args.exe))
