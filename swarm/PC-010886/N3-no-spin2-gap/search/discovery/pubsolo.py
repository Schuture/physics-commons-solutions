from pathlib import Path
from decimal import Decimal
import json

root = Path("submission")


def pretty(x):
    return format((Decimal(x) / 10**8).normalize(), "f")


tg = [json.loads(v) for v in (root / "solo_targets.jsonl").read_text().splitlines()]
lines = [
    "<!-- solo-summary -->",
    "| $s$ | $a$ | $b$ | Strict lower bound on $\\mathcal S(a,b)$ |",
    "|:---|---:|---:|---:|",
]
for k, x, y, a, b, v in tg:
    if k == "f":
        lines.append(
            "| $[" + pretty(x) + "," + pretty(y) + "]$ | " + " | ".join(map(pretty, (a, b, v))) + " |"
        )
lines += ["", "| $s$ | $a$ | $b$ |", "|:---|---:|---:|"]
for k, x, y, a, b, v in tg:
    if k == "s":
        lines.append(
            "| $[" + pretty(x) + "," + pretty(y) + "]$ | " + " | ".join(map(pretty, (a, b))) + " |"
        )
note = root / "NOTES.md"
s = note.read_text()
note.write_text(
    s[: s.index(lines[0])] + "\n".join(lines) + "\n" + s[s.index("<!-- solo-summary-end -->") :]
)
print(*lines, sep="\n")
