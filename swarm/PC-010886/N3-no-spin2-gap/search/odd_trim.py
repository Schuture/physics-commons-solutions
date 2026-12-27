"""Diagnostic grid on a candidate's odd scalar coefficient."""

import sys, time
import verify as V
import domains as D


def diagnose(r, l):
    n, h, B = r[1:4]
    V.preload([r])
    P = V.tab(n, h, l, True)[0]
    F = V.unpack(V.decode(r)[0])[3]

    def ok(b):
        return D.check_line(D.quadratic_odd_bounds(P, F, b))

    a, b, c, d = B
    print("candidate", B, "spin", l, flush=True)
    for i in range(5):
        x = a + (b - a) * i // 4
        line = ""
        for j in range(5):
            y = c + (d - c) * j // 4
            line += "+" if ok((x, x, y, y)) else "-"
        print(x, line, flush=True)
    for dep in (3, 6, 9):
        t = time.time()
        tag = V.by_parts(ok, B, dep)
        print(B, dep, tag, round(time.time() - t, 2), flush=True)
        if tag:
            break


if __name__ == "__main__":
    raw, i, l = sys.argv[1:]
    diagnose(V.load_data(raw)[int(i)], int(l))
