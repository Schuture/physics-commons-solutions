"""One exact certificate, starting from a case directory and a work directory."""

from pathlib import Path
from fractions import Fraction as F
import sys, json, zlib, subprocess
import moments


def run(case, tmp, generate=False):
    cfg = json.loads((case / "case.json").read_text())
    n = F(cfg["index"])
    h, d = cfg["H"], cfg["D"]
    a, b, c = cfg["a"], cfg["b"], cfg["c"]
    k, l = cfg["kA"], cfg["kB"]
    assert all(type(u) == int for u in [h, d, *k, *l, a, b, c])
    assert len(k) == len(l) == 3 and 2 <= d <= h <= 63 and max(map(abs, k + l)) <= 8
    assert 1 < n <= 2 and 0 < a < b < 2**24 and 1 <= c <= 100
    y = n * n
    assert F(b, 2**24) * (y + F(1, c)) * (1 + F(1, c)) < F(8, 3)
    assert F(b, 2**24) * (y + 256) < h * h
    print("case", case.name, "n =", n, "  gap (%d,%d)/2^24" % (a, b), flush=True)
    moments.make(cfg, tmp)
    matrix = tmp / "matrix.txt"
    files = [tmp / "mag.bin", tmp / "trial.bin"]
    for fn, z in zip(files, ["mag.z", "trial.z"]):
        fn.write_bytes(zlib.decompress((case / z).read_bytes()))
    arg = " ".join(map(str, [h, d, a, b, c, y.numerator, y.denominator, *k, *l])) + "\n"
    subprocess.run(
        [tmp / "proof", tmp / "eps.bin", *files, matrix], check=True, input=arg.encode()
    )
    for f in files:
        f.unlink()
    command = "search" if generate else "zone"
    subprocess.run(
        [tmp / command, matrix, case / "tree.bin", *map(str, k + l)], check=True
    )
    # Floor of one million times the relative width by integer comparisons.
    t = 2000000
    lo, hi = 0, t
    while hi - lo > 1:
        j = (lo + hi) // 2
        if b * (t - j) ** 2 >= a * (t + j) ** 2:
            lo = j
        else:
            hi = j
    print(
        "relative frequency width >= %d.%04d%%  CERTIFIED" % (lo // 10000, lo % 10000),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions required")
    case, tmp = map(lambda p: Path(p).resolve(), sys.argv[1:3])
    run(case, tmp, len(sys.argv) == 4 and sys.argv[3] == "generate")
