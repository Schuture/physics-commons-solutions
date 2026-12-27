from pathlib import Path
from decimal import Decimal as D
import json, re

root = Path("submission")
txt = (root / "NOTES.md").read_text()


def read(n):
    return [json.loads(x) for x in (root / n).read_text().splitlines()]


def u(k):
    x = D(k) / 10**8
    return format(x, ".2f") if x * 100 == int(x * 100) else format(x.normalize(), "f")


w = re.search(r"starting from \\\(0.5\\le\\Delta_\\sigma\\le([\d\.]+)", txt).group(1)
bands = read("bands.jsonl")
strength = read("strength.jsonl")
g = next(g for b, g, c in bands if b >= 110000000)
s = max(b for b, g, c in bands if g <= 550000000)
b1, g1, c1 = strength[0]
assert g1 == 500000000 and b1 == 110000000
B = rf"""<!-- extension-summary -->
Starting even from $1/2\le s\le 1.10$, the dimension and OPE conclusions of §§1 and 9 follow if $\sigma\times\sigma$ has no coupled spin two in the open interval $(3,{u(g)})$ **when $s>{w}$**. In particular the uniform assumption $\Delta_{{T'}}\ge{u(g)}$ suffices for that larger starting range. Under the original threshold $11/2$ the range reaches ${u(s)}$. In these statements arbitrary degeneracy at dimension three is allowed. There is no need to isolate a stress operator or to assume anything about the spin-two spectrum in other OPEs.

For a more precise statement, consider the following list of $(b,g)$. Each row applies to $s$ between the preceding $b$ and this $b$ inclusive, beginning at ${w}$.

| $b$ | $g$ |
|---:|---:|
"""
B += "".join("|" + u(b) + "|" + u(h) + "|\n" for b, h, c in bands)
txt = (
    txt[: txt.index("<!-- extension-summary -->")]
    + B
    + txt[txt.index("<!-- extension-summary-end -->") :]
)
P = rf"""<!-- strength-summary -->
**Computer-assisted (certified).** A second cover in `strength.jsonl`, using the same record format for $(b,g,C)$ and the same sign and penalty check, prioritizes the size of the lower bound. It starts at ${w}$ as well.

| $b$ | $g$ | $C$ |
|---:|---:|---:|
"""
P += "".join("|" + u(b) + "|" + u(h) + "|" + str(c) + "|\n" for b, h, c in strength)
P += rf"""
**Proved consequence.** For instance throughout ${w}\le s\le1.10$ one has $\mathcal W(5)\ge1/{c1}$. It follows that
\[
       \sum_{{\ell=2,\ 3<D<5}}\kappa^2>\frac{{100}}{{{23 * c1}}}.
\]
Indeed $(4r_*)^D(D-3)(5-D)<23/100$. Write $z=D-3$, $a=47/125<c$ by the logarithm check of §6 and $b=6863/10000>4r_*$ by squaring. We have
\[
 e^{{cz}}\ge e^{{az}}\ge (27/20)\big(1+a(z-4/5)\big),\qquad 0\le z\le 2,
\]
by $e^u\ge1+u$ and the cubic Taylor lower bound for $e^{{4a/5}}>27/20$. For $q=(23/100)(27/20)$ the quadratic $q(1+a(z-4/5))-b^3z(2-z)$ has positive leading coefficient and discriminant $(2b^3-qa)^2-4b^3 q(1-4a/5)<-7/100000$. This proves the estimate. An upper bound on total OPE weight can therefore replace the gap for the wider starting interval. The stated spin normalization is important for this version.

<!-- strength-summary-end -->

"""
if "<!-- strength-summary -->" in txt:
    txt = (
        txt[: txt.index("<!-- strength-summary -->")]
        + txt[txt.index("**Proved reduction.** Each supplementary") :]
    )
txt = txt.replace(
    "**Proved reduction.** Each supplementary", P + "**Proved reduction.** Each supplementary"
)
txt = txt.replace(
    "The supplementary checker can be run separately with `python3 extension.py` in this directory.",
    "The default run of `python3 verify.py` includes this supplement at the end. It can be checked separately with `python3 extension.py`, or omitted using `python3 verify.py --main-only`.",
)
(root / "NOTES.md").write_text(txt)
print("upper", w, "1.1 gap", u(g), "5.5 reach", u(s))
