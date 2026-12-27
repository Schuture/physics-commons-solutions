"""Find upper single-correlator caps on successive s subintervals."""

from single import *


def find(g, a, b, end, guess, step, goal, keep, opt):
    k = round(guess / step)

    def t(i):
        B = ints(a, b, step * i, end)
        v, lo, z, c, j, dt = g.solve([x / UNIT for x in B], **opt)
        print("test", g.N, B, "%.5g %.4g %d %.2fs" % (v, lo, j, dt), flush=True)
        data[i] = None
        if min(lo, v) > 0:
            y = [int(np.rint(q)) for q in z * (ld("1e42") / max(abs(z)))]
            data[i] = ["s", g.N, g.H, B, y]
        return min(lo, v) > goal

    data = {}
    ok = t(k)
    d = 1
    if ok:
        while t(k - d):
            k -= d
            d *= 2
        low = k - d
        high = k
    else:
        while not t(k + d):
            k += d
            d *= 2
            if (k + d) * step >= end:
                return
        low = k
        high = k + d
    while high - low > 1:
        m = (low + high) // 2
        if t(m):
            high = m
        else:
            low = m
    for i in range(high, high + 12):
        if i not in data:
            t(i)
        r = data[i]
        if r is None:
            continue
        start = time.time()
        tag = check_tile(r)
        print("check", g.N, r[3], tag, "%.1fs" % (time.time() - start), flush=True)
        if tag == "OK":
            with open(keep, "a") as f:
                print(json.dumps(r), file=f)
            return step * i


if __name__ == "__main__":
    out, n, b, a, delta, count, end, step, guess, slope, goal = sys.argv[1:]
    a, delta, end, step, guess, slope, goal = map(float, (a, delta, end, step, guess, slope, goal))
    n = int(n)
    g = Cut(n, height(n), float(b))
    for i in range(int(count)):
        left = a + i * delta
        v = find(g, left, left + delta, end, guess, step, goal, out, {"maxit": 18})
        if v:
            guess = v + slope * delta
