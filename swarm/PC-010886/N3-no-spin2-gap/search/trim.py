"""Try a smaller rectangle for candidate witnesses on the second component."""

from regions import *
from domains import project, check_line, even_bounds
import verify as V
import time


def main(out, raw, idx, targets):
    root = Path(out)
    root.mkdir(exist_ok=True)
    r = read([raw])[idx]
    n, h, B = r[1:4]
    V.preload([r])
    F = V.unpack(V.decode(r)[0])[3]
    X = project(V.tab(n, h, 2, False), F, False)

    def ok(b):
        return check_line(even_bounds(X, b))

    a, b, c, d = B
    print("candidate", B, flush=True)
    for i in range(5):
        x = a + (b - a) * i // 4
        line = ""
        for j in range(5):
            y = c + (d - c) * j // 4
            line += "+" if ok((x, x, y, y)) else "-"
        print(x, line, flush=True)
    for s in targets:
        C = [a, round(float(s) * UNIT), c, d] if s != "full" else B
        t = time.time()
        cand = r.copy()
        cand[3] = C
        rec, off = V.decode(cand)
        if not V.by_parts(ok, C, 9):
            tag = "even 2"
        else:
            tag = V.check_tile(rec, inequality=off)
        print(C, tag, round(time.time() - t, 2), flush=True)
        with (root / "log").open("a") as f:
            print(
                json.dumps([C, n, tag, [Path(raw).parent.name, idx, B, round(time.time() - t, 2)]]),
                file=f,
            )
        if tag == "OK":
            with (root / "passed.jsonl").open("a") as f:
                print(json.dumps(cand), file=f)
            break


if __name__ == "__main__":
    out, raw, idx, *targets = sys.argv[1:]
    main(out, raw, int(idx), targets)
