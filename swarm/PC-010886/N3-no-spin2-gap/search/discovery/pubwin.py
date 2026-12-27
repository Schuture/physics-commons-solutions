from pathlib import Path
import json
from decimal import Decimal

p = Path("submission/NOTES.md")
txt = p.read_text()


def dec(x, d):
    return format((Decimal(x) / d).normalize(), "f")


def limb(u, m):
    if m == 0:
        return dec(u, 10**8)
    return ("" if m == 100 else dec(m, 100)) + "s" + ("+" if u > 0 else "") + dec(u, 10**8)


table = ["<!-- interior-summary -->", "| $s$ | $A$ | $B$ | $C$ |", "|---|---|---|---:|"]
for s, t, u, m, v, n, c in map(json.loads, Path("submission/windows.jsonl").read_text().splitlines()):
    table.append(
        "| $["
        + dec(s, 10**8)
        + ","
        + dec(t, 10**8)
        + "]$ | $"
        + limb(u, m)
        + "$ | $"
        + limb(v, n)
        + "$ | "
        + str(c)
        + " |"
    )
print(*table, sep="\n")
p.write_text(
    txt[: txt.index("<!-- interior-summary -->")]
    + "\n".join(table)
    + "\n"
    + txt[txt.index("<!-- interior-summary-end -->") :]
)
