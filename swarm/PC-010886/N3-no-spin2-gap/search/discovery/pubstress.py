from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D
import ast, json

root = Path("submission")
p = root / "NOTES.md"
txt = p.read_text()
bounds = [json.loads(t) for t in (root / "stress_targets.jsonl").read_text().splitlines()]
tg = ast.literal_eval(
    next(
        x.split("=", 1)[1].strip()
        for x in (root / "verify.py").read_text().splitlines()
        if x.startswith("TARGET =")
    )
)
u = 10**8


def disp(a):
    return format((D(a) / u).normalize(), "f") if a else "–"


ds = sorted({w for k, w, b in bounds} | {0})


def get(w):
    return (
        max([b for k, d, b in bounds if k == "tl" and d <= w], default=0),
        min([b for k, d, b in bounds if k == "th" and d >= w], default=0),
        max([b for k, d, b in bounds if k == "cl" and d >= w], default=0),
        min([b for k, d, b in bounds if k == "ch" and d <= w], default=0),
    )


dg = u // 10
tmin = F(tg[2] ** 2, get(0)[1] * u)
tmax = F(tg[3] ** 2, get(dg)[0] * u)


def out(v, sgn):
    return format(D(sgn * ((sgn * 10**6 * v.numerator) // v.denominator)) / 10**6, "f")


q = rf"""<!-- stress-summary -->
**Computer-assisted (certified).** Under §1, with the same normalization of spinning blocks as in §11, define
\[
  {{\cal T}}_{{\le}}(d)=\sum_{{\ell=2,\ 3\le D\le3+d}}\kappa^2(4r_*)^{{D-3}},
\]
and use $\mathcal T_{{<}}(d)$ for the version with strict upper endpoint. The following bounds are strict. The first two columns of bounds are on the weight itself. The last two incorporate the external dimension directly. The lower bound on a ratio $s^2/\mathcal T$ is interpreted by cross multiplication if the weight vanishes. A dash gives no bound. This constrains the total coefficient even if there are many nearly conserved operators. No gap is used.

| $d$ | Lower on $\mathcal T_{{<}}$ | Upper on $\mathcal T_{{\le}}$ | Lower on $s^2/\mathcal T_{{\le}}$ | Upper on $s^2/\mathcal T_{{<}}$ |
|---:|---:|---:|---:|---:|
"""
for d in ds:
    q += "|" + (disp(d) if d else "0") + "|" + "|".join(map(disp, get(d))) + "|\n"
low = disp(get(0)[2])
high = disp(get(dg)[3])
assert F(get(0)[2], u) >= tmin and 0 < F(get(dg)[3], u) <= tmax
q += rf"""
**Computer-assisted (certified), with the Ward normalization below.** For the total stress tensor and the coefficient $C_B$ of one free real scalar in the same convention, this gives
\[
    \frac{{C_T}}{{C_B}}>{low}.
\]
The lower bound uses no further spin assumption. As a **separate conditional application**, suppose the stress tensor is the only spin two coupling to $\sigma\times\sigma$ with $3\le D<3.1$, including at dimension three. Then
\[
    \frac{{C_T}}{{C_B}}<{high}.
\]
The bounds in the table hold even if this uniqueness assumption fails.
<!-- stress-summary-end -->"""
txt = (
    txt[: txt.index("<!-- stress-summary -->")]
    + q
    + txt[txt.index("<!-- stress-summary-end -->") + len("<!-- stress-summary-end -->") :]
)
p.write_text(txt)
print(low, high, "compared with", out(tmin, 1), out(tmax, -1))
