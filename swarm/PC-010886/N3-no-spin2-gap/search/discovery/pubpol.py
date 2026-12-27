import json
from pathlib import Path
from decimal import Decimal

root = Path("submission")
data = json.loads((root / "polish.json").read_text())


def val(k):
    return format((Decimal(k) / 10**10).normalize(), "f")


lines = ["<!-- polish-summary -->", "| expression | lower | upper |", "|---|---:|---:|"]
out = []
for i, t in enumerate(
    ["L", "r", "V", "L+2s", "r-12s", "V-10s", "20L+28s+e", "10r-90s-e", "10V-87s+3e"]
):
    a, b = data["planes"][2 * i : 2 * i + 2]
    assert all(x + y == 0 for x, y in zip(a[1:], b[1:]))
    u, v = val(a[0]), val(-b[0])
    out.append((u, v))
    lines.append(f"| ${t}$ | {u} | {v} |")
note = root / "NOTES.md"
s = note.read_text()
q = s[: s.index(lines[0])] + "\n".join(lines) + "\n" + s[s.index("<!-- polish-summary-end -->") :]
a = q.index("I also get ")
b = q.index(" I use mixed", a)
(x, y), (r, w), (u, v) = out[:3]
q = (
    q[:a]
    + rf"I also get ${x}<\lambda_{{\sigma\sigma\epsilon}}<{y}$ and ${u}<\lambda_{{\epsilon\epsilon\epsilon}}<{v}$."
    + q[b:]
)
note.write_text(q)
res = root / "result.json"
j = json.loads(res.read_text())
s = j["statement"]
j["statement"] = (
    s[: s.index(", with ")]
    + f", with {x} < λσσε < {y}, {u} < λεεε < {v} and {r} < λεεε/λσσε < {w} in the λσσε > 0 convention."
)
res.write_text(json.dumps(j, indent=2, ensure_ascii=False) + "\n")
print(*lines, sep="\n")
