"""Single scalar with only the dimension-three threshold and unitarity."""

from stable import *
import verify as V


def attempt(B, n, step=0.001):
    data = cached(n, max(4, round(n * 0.35)), step)
    data.unit = 0.04
    data.price = 0
    data.gap = 3.0
    v, l, y, cond, j, dt = data.solve([x / UNIT for x in B], maxit=24, threshold=1.5e-14, tol=0.0013)
    tag = "no"
    r = None
    t = time.time()
    if min(v, l) > 0:
        r = ["s", n, height(n), B, y]
        tag = V.check_tile(r)
    return tag, r, [v, l, j, round(dt, 2), round(time.time() - t, 2)]


def batch(folder, n, boxes):
    folder.mkdir(exist_ok=True)

    def save(file, q):
        with open(folder / (file + ".jsonl"), "a") as f:
            print(json.dumps(q, default=float), file=f)

    for entry in boxes:
        a, b, c, d, *opt = map(float, entry.split(","))
        s, t, e, f = ints(a, b, c, d)
        count = round(opt[0]) if opt else 1
        for i in range(count):
            x = s + (t - s) * i // count
            z = s + (t - s) * (i + 1) // count
            B = [x, z, e, f]
            tag, r, meta = attempt(B, n)
            print(n, B, tag, *meta, flush=True)
            if tag == "OK":
                save("passed", r)
            save("log", [B, n, tag, meta])


if __name__ == "__main__":
    dest, n, *boxes = sys.argv[1:]
    batch(Path(dest), int(n), boxes)
