"""Choose the best directional witnesses over the final box and tabulate consequences."""

from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal
import json

root = Path("submission")


def read(p):
    for x in p.read_text().splitlines():
        if x.strip():
            yield json.loads(x)


def write(name, rows):
    (root / (name + ".jsonl")).write_text(
        "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows)
    )


def val(x, d=10**8):
    return format((Decimal(x) / d).normalize(), "f")


allrows = {}
for path in sorted(Path(".tmp").glob("ag[0-9]*/passed.jsonl")):
    for r in read(path):
        if r[5] != 0:
            continue
        if r[6] not in allrows or allrows[r[6]][7] > r[7]:
            allrows[r[6]] = r
keep = [
    allrows[k]
    for k in sorted(allrows)
    if not any(j > k and allrows[j][7] <= allrows[k][7] for j in allrows)
]
write("angle", keep)
write("angle_targets", [r[5:8] for r in keep])
note = root / "NOTES.md"
txt = note.read_text()
head = txt.index("<!-- angle-summary -->")
i = txt.index("\n", txt.index("|---:", head)) + 1
j = txt.index("<!-- angle-summary-end -->", i)
rows = []
A = Q(1412570, 518154)
for r in keep:
    _, d, k = r[5:8]
    t = max(
        Q(h, 10**8) for key, g, h in read(root / "stress_targets.jsonl") if key == "tl" and g <= d
    )
    b = Q(k, 10**8)
    v = [val(d), val(k)]
    for test in [
        lambda x: x < A * t and (A * t - x) ** 2 > b * t,
        lambda y: A * A * t + b > y and (A * A * t + b - y) ** 2 > 4 * A * A * t * b,
        lambda z: z * z < 1 - b / (A * A * t),
    ]:
        n = 0
        while test(Q(n + 1, 1000)):
            n += 1
        v.append(val(n, 1000))
    rows.append("| " + " | ".join(v) + " |")
print(*rows, sep="\n")
note.write_text(txt[:i] + "\n".join(rows) + "\n" + txt[j:])
