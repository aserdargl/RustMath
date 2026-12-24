"""Reference fixtures. Standard library only. No RustMath outputs are inputs."""
from fractions import Fraction
from pathlib import Path
import json
import math

cases = []
points = [0.25, 0.75, 1.25, 2.25]

def add(group, text, **expected):
    options = expected.pop("options", {})
    cases.append(dict(group=group, request=dict(input=text, **options), **expected))

def values(f):
    return [[x, f(x)] for x in points]

for i in range(1, 101):
    j = i % 7 + 1
    a = Fraction(i, j + 3)
    b = Fraction(2 * i + 1, j)
    expr, y = [
        (f"{i}/{j+3}+{2*i+1}/{j}", a+b),
        (f"({i}/{j+3})^2-{2*i+1}/{j}", a*a-b),
        (f"({i}/{j+3})/({2*i+1}/{j})", a/b),
        (f"({i}/{j+3})*({2*i+1}/{j})", a*b),
    ][i % 4]
    add("fraction", expr, value=float(y), exact=str(y))
    k = i % 11 + 1
    add("linear", f"{k}*x+{i}={i*i+1}", roots=[[(i*i+1-i)/k, 0]])
    add("quadratic", f"x^2+({k-i})*x={i*k}", roots=[[-k, 0], [i, 0]])
    d = i % 5 + 1
    diff, df = [
        (f"x^{d+1}+{i}*x", lambda x: (d+1)*x**d+i),
        (f"sin({i}*x)", lambda x: i*math.cos(i*x)),
        (f"ln(x+{i})", lambda x: 1/(x+i)),
        (f"x*exp(x/{i})", lambda x: math.exp(x/i)*(1+x/i)),
        (f"1/(x+{i})", lambda x: -1/(x+i)**2),
    ][i % 5]
    add("derivative", f"diff({diff},x)", samples=values(df))
    f, primitive = [
        (f"{i}*x^{d}", lambda x: i*x**(d+1)/(d+1)),
        (f"cos({i}*x)", lambda x: math.sin(i*x)/i),
        (f"1/(x+{i})", lambda x: math.log(x+i)),
        (f"exp(x/{i})", lambda x: i*math.exp(x/i)),
        (f"x^2+{i}", lambda x: x**3/3+i*x),
    ][i % 5]
    add("primitive", f"integrate({f},x)", differences=values(primitive))

for i in range(1, 81):
    x = i/11
    name, func = [("sin",math.sin),("cos",math.cos),("sqrt",math.sqrt),("exp",math.exp),("ln",math.log)][i%5]
    add("elementary", f"{name}({i}/11)", value=func(x))
    s, g = [
        (f"{i}*x+x",lambda x:(i+1)*x),
        (f"(x+{i})^2-x^2", lambda x:2*i*x+i*i),
        (f"{i}*sin(x)^2+{i}*cos(x)^2",lambda x:i),
        (f"sqrt(x^2)+{i}",lambda x:abs(x)+i),
    ][i%4]
    add("simplify",f"simplify({s})",samples=values(g))
    s, y = [
        (f"{i}*x^2",i/3),
        (f"sin(x/{i})",i*(1-math.cos(1/i))),
        (f"exp(x/{i})",i*math.expm1(1/i)),
        (f"1/(x+{i})",math.log1p(1/i)),
    ][i%4]
    add("definite",f"integrate({s},x,0,1)",value=y)

for i in range(1,61):
    if i%3==0:
        add("domain",f"x^2+{i}=0",status="NoSolution")
    elif i%3==1:
        add("domain",f"x^2={i*i}",options={"assumptions":{"x":["Positive"]}},roots=[[i,0]])
    else:
        add("domain",f"2*x={2*i+1}",options={"domain":"integer"},status="NoSolution")
    f, y = [(f"sin({i}*x)/x", i), (f"(exp({i}*x)-1)/x",i),
            (f"(x^2+{i}*x)/x",i), (f"(1-cos({i}*x))/x^2",i*i/2)][i%4]
    add("limit",f"limit({f},x,0)",value=y)

for i in range(1,41):
    # Exactly one real root. For x<=1 the maximum of x^5-x is less than 1.
    lo, hi = 1., 4.
    for _ in range(85):
        mid = (lo+hi)/2
        if mid**5-mid < i:
            lo = mid
        else:
            hi = mid
    add("quintic",f"solve(x^5-x-{i}=0)",roots=[[(lo+hi)/2,0]])
    add("complex",f"x^2+{i*i}=0",options={"domain":"complex"},roots=[[0,i],[0,-i]])
    add("minimum",f"minimize((x-{i})^2+{i},x,-50,50)",value=i,status="Partial")
for i in range(1,21):
    add("invalid",f"{i}/(x-x)",options={"bindings":{"x":i}},status="Invalid")

assert len(cases) == len({json.dumps(c["request"],sort_keys=True) for c in cases}) == 1000
Path(__file__).with_name("cases.jsonl").write_text(
    "".join(json.dumps(row, separators=(",",":"),allow_nan=False)+"\n" for row in cases),
    encoding="utf8",newline="\n")
