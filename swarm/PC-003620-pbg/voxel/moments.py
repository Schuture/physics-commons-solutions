"""Certified dyadic moments of a binary cubic-voxel dielectric."""

from fractions import Fraction as F
import math, sys, subprocess, struct
import numpy as np

P = 1 << 31
T = 1 << 46


def cosines(n):
    # Intervals in units 2^-128. Half-angle using the positive root
    # in the first quadrant, then reflection. Return centers in units 1/T.
    assert n >= 4 and not n & (n - 1)
    u = 1 << 128
    a = [(u, u), (0, 0), (-u, -u), (0, 0)]
    while len(a) < n:
        m = len(a) * 2
        b = [None] * m
        for j in range(m // 4 + 1):
            l, h = a[j]
            p = math.isqrt((u + l) * u // 2)
            q = min(u, math.isqrt((u + h) * u // 2) + 1)
            b[j] = b[-j % m] = (p, q)
            b[m // 2 - j] = b[m // 2 + j] = (-q, -p)
        a = b
    c = []
    for l, h in a:
        v = (l * T + u // 2) // u
        assert (v - 1) * u <= l * T <= h * T <= (v + 1) * u and abs(v) <= T
        c.append(v)
    return np.array(c, np.int64)


def mask(r, c, params):
    # f = -cos(x+y+z) + cos(-x+y+z) + cos(x-y+z) + cos(x+y-z)
    #     + second * [sum of cosines of twice these four arguments]
    # Compare with threshold by integer interval arithmetic.
    t = F(params["threshold"])
    u = F(params["second"])
    v = math.lcm(t.denominator, u.denominator)
    h, b = int(t * v), int(u * v)
    assert 4 * (v + abs(b)) + abs(h) < 65536
    tab = v * c
    double = b * c[(2 * np.arange(r)) % r]
    x, y, z = np.ogrid[:r, :r, :r]
    value = (double - tab)[(x + y + z) % r]
    for j in (-x + y + z, x - y + z, x + y - z):
        value += (double + tab)[j % r]
    value -= h * T
    assert np.abs(value).min() > 4 * (v + abs(b))
    a = (value > 0).astype(np.uint8)
    assert a.min() == 0 and a.max() == 1
    inv = (-np.arange(r)) % r
    assert np.array_equal(a, a[np.ix_(inv, inv, inv)])
    for pair in [(0, 1), (1, 2)]:
        assert np.array_equal(a, np.roll(a, (r // 2, r // 2), axis=pair))
        assert np.array_equal(a, a.swapaxes(*pair))
    assert np.array_equal(a, np.roll(a[inv], (r // 4, r // 4), axis=(1, 2)))
    return a


def sinc_table(r, m):
    # Machin formula and alternating series bound
    def at(q):
        return sum(F((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(28))

    pi = 16 * at(5) - 4 * at(239)
    assert 16 * F(1, 5**57) + 4 * F(1, 239**57) < F(1, T**2) and pi > 3
    c = cosines(2 * r)
    w = [T] + [round(int(c[r // 2 - u]) * r / (pi * u)) for u in range(1, m + 1)]
    assert max(map(abs, w)) <= T
    return w


def canonical(x, y, z):
    # Reduce frequencies to an orbit representative. The equality up to
    # the given error is checked for every mode, independently of this map.
    w = np.where(x < 0, (y + z) // 2, 0)
    x = np.abs(x)
    w += np.where(y < 0, (x + z) // 2, 0)
    y = np.abs(y)
    w += np.where(z < 0, (x + y) // 2, 0)
    z = np.abs(z)
    i, j, k = np.sort(np.stack((x, y, z)), axis=0)
    phase = np.where((i == 0) & ((j + k) % 4 != 0), 0, 1 - 2 * (w % 2))
    return i, j, k, phase


def make(cfg, tmp):
    assert __debug__ and sys.byteorder == "little"
    n = F(cfg["index"])
    m, r = 2 * cfg["H"], cfg["R"]
    assert 1 < n <= 2 and 1 <= m < r // 2 and 4 <= r <= 256 and not r & (r - 1)
    c = cosines(r)
    a = mask(r, c, cfg)
    print(
        "  high voxels %d/%d, exact threshold and symmetry checks OK"
        % (int(a.sum()), r**3),
        flush=True,
    )
    o = subprocess.check_output(
        [str(tmp / "dft")], input=struct.pack("<i", r) + c.tobytes() + a.tobytes()
    )
    d = np.frombuffer(o, dtype=np.int64).reshape((r, r, r))
    w = sinc_table(r, m)
    g = np.arange(-m, m + 1)
    x, y, z = np.meshgrid(g, g, g, indexing="ij")
    jj = ((x - y) % 2 == 0) & ((x - z) % 2 == 0)
    x, y, z = x[jj], y[jj], z[jj]
    i, j, k, phase = canonical(x, y, z)
    assert np.abs(phase * d[i, j, k] - d[x, y, z]).max() <= 256
    # Error from normalized DFT (96), replacement (256) and three sinc
    # factors (90 each), in units of 1/T, plus nearest rounding.
    assert 3 * F(96 + 256 + 3 * 90, T) + F(1, 2 * P) < F(1, P)
    table = np.zeros((m + 1,) * 3, np.int64)
    for h in range(m + 1):
        for l in range(h + 1):
            for q in range(l + 1):
                t = F(int(d[q, l, h]) * w[h] * w[l] * w[q], T**4)
                table[q, l, h] = round((n * n - 1) * P * t)
    f = np.zeros((2 * m + 1,) * 3, np.int64)
    f[x, y, z] = phase * table[i, j, k]
    f[0, 0, 0] += P
    assert np.array_equal(f[x, y, z], f[-x, -y, -z])
    assert abs(f[1, 1, 1]) > 1
    np.roll(f, (m, m, m), axis=(0, 1, 2)).tofile(tmp / "eps.bin")
    print(
        "  enclosed %d moments through cutoff %d, error < 2^-31 each OK" % (len(x), m),
        flush=True,
    )
