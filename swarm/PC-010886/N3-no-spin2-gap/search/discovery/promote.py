"""Publish an already individually checked variant."""

import sys, json
from pathlib import Path
from decimal import Decimal

sys.path.insert(0, ".")
sys.path.insert(0, "search")
from regions import *
import verify

ver = Path("verify.py")
note = Path("NOTES.md")
res = Path("result.json")
label, u, s, t, e, f, x, y, a, b = sys.argv[1:]
nr = ints(0.5, *map(float, (u, s, t, e, f)))
bounds = dict(zip(("xl", "xh", "rl", "rh"), (round(Decimal(v) * 1000000) for v in [x, y, a, b])))
R, Z = [load_data("../.tmp/%s%s.jsonl" % (prefix, label)) for prefix in ("base", "ope")]
check_regions(R, *nr)
verify.check_support(R, Z)
verify.check_ope(Z, nr[2:], bounds)
old = verify.TARGET
d = ver.read_text()
d = d.replace("TARGET = " + str(old), "TARGET = " + str(tuple(nr)))
d = d.replace("OPE = " + json.dumps(verify.OPE), "OPE = " + json.dumps(bounds))
assert "TARGET = " + str(tuple(nr)) in d and "OPE = " + json.dumps(bounds) in d


def prod(x, y):
    return format((Decimal(x) * Decimal(y)).normalize(), "f")


low = prod(x, a)
high = prod(y, b)
W = format((Decimal(t) - Decimal(s)).normalize(), "f")
txt = note.read_text()
i = txt.index("## 2.")
P = txt[:i]
A = P.index(r"\(")
B = P.index(" I use mixed")
P = (
    P[:A]
    + rf"\({s}<\Delta_\sigma<{t},\quad {e}<\Delta_\epsilon<{f}\)"
    + "\n"
    + rf"starting from \(0.5\le\Delta_\sigma\le{u}\), and prove that this even scalar occurs in \(\sigma\times\sigma\). The initial interval contains the whole N1 interval. The final width in $s$ is ${W}$. In the convention $\lambda_{{\sigma\sigma\epsilon}}>0$, I also get ${x}<\lambda_{{\sigma\sigma\epsilon}}<{y}$ and ${low}<\lambda_{{\epsilon\epsilon\epsilon}}<{high}$."
    + P[B:]
)
A = P.index("s\\in[0.5,") + len("s\\in[0.5,")
P = P[:A] + u + P[P.index("]", A) :]
A = P.index("(s,e)\\in")
P = P[:A] + rf"(s,e)\in ({s},{t})\times({e},{f})." + P[P.index("\n", A) :]
txt = P + txt[i:]
i = txt.index("## 9.")
A = txt.index("\\[\n", i) + len("\\[\n")
B = txt.index("\\]", A)
txt = (
    txt[:A]
    + rf"  {x}<L<{y},\qquad {a}<V/L<{b},\qquad"
    + "\n"
    + rf"  {low}<V<{high} ."
    + "\n"
    + txt[B:]
)
r = json.loads(res.read_text())
r["statement"] = (
    f"In a unitary three-dimensional Z2-symmetric CFT with a stress tensor, one relevant odd scalar σ of dimension in [0.5,{u}] and at most one relevant nonidentity even scalar, without any further spin or twist gap, σ × σ contains a relevant even scalar ε and (Δσ, Δε) belongs to ({s},{t}) × ({e},{f}), with {x} < λσσε < {y} and {a} < λεεε/λσσε < {b} in the λσσε > 0 convention."
)
save("certificates.jsonl", R)
save("ope.jsonl", Z)
ver.write_text(d)
note.write_text(txt)
res.write_text(json.dumps(r, ensure_ascii=False, indent=2) + "\n")
print("verified coverage; updated", nr, bounds, len(R), len(Z), W, low, high)
