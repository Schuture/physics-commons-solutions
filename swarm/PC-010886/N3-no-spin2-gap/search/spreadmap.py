"""Find complete bands for spin-two weight lower bounds. This is an optional search."""

from spread import *
from regions import holes, read
import json
from pathlib import Path


def out(file, data):
    with (folder / (file + ".jsonl")).open("a") as h:
        print(json.dumps(data, default=float), file=h)


def visit(a, t, g, orders, price, unit, stop):
    B = [a, t, UNIT // 2, 3 * UNIT]
    w = (t - a) / UNIT
    i = min(len(orders) - 1, 0 if w > 0.011 else 1 if w > 0.0032 else 2)
    while True:
        n = orders[i]
        key = a, t, g, n
        if key in logs:
            tag, meta = logs[key]
        else:
            tag, r, meta = try_price(B, n, g, unit, price)
            print(a, t, g, n, tag, *meta, flush=True)
            if tag == "OK":
                out("passed", r)
            out("log", [key, tag, meta])
        if tag == "OK":
            return
        if i + 1 < len(orders) and (w < 0.01 or i == 0 or tag != "no" or t - a <= stop):
            i += 1
        elif t - a <= stop:
            out("frontier", [a, t, g])
            return
        else:
            m = (a + t) // 2
            visit(a, m, g, orders, price, unit, stop)
            visit(m, t, g, orders, price, unit, stop)
            return


if __name__ == "__main__":
    dest, idx, count, bands, orders, price, unit, minimum, *fn = sys.argv[1:]
    folder = Path(dest)
    folder.mkdir(exist_ok=True)
    logs = (
        {tuple(k): (t, v) for k, t, v in read([folder / "log.jsonl"])}
        if (folder / "log.jsonl").exists()
        else {}
    )
    if (folder / "passed.jsonl").exists():
        fn.append(folder / "passed.jsonl")
    known = read(fn)
    B = json.loads(Path(bands).read_text())
    for s, t, g in B[int(idx) :: int(count)]:
        a, b, z = ints(s, t, g)
        for l, h, e, f in holes([a, b, UNIT // 2, 3 * UNIT], [r[3] for r in known if r[-1] <= z]):
            visit(
                l,
                h,
                z,
                list(map(int, orders.split(","))),
                float(price),
                float(unit),
                round(float(minimum) * UNIT),
            )
    print("done", flush=True)
