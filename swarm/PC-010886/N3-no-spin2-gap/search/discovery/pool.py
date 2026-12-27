from assemble import *
from pathlib import Path


def pool(base="base12", orders=(15, 17, 18, 20), extras=("rim25", "rim31", "s33y", "s37y"), outer=()):
    R = read(
        ["../.tmp/" + base + ".jsonl"]
        + ["../.tmp/r%d/passed.jsonl" % i for i in (*orders, *outer)]
        + ["../.tmp/" + i + ".jsonl" for i in extras]
    )
    if outer:
        R += read(["../.tmp/" + i + ".jsonl" for i in ["seed", "caps15", "rim31", "s35w"]])
    return R


def ope(rows=("ope6", "o18/passed", "o19/passed")):
    return read(["../.tmp/" + k + ".jsonl" for k in rows])


def promote_start(label, R, E, ui, s, t, e, f, x, y, a, b):
    tg = ints(0.5, ui, s, t, e, f)
    G = gaps(tg, R)
    print("missing", len(G), G[:10])
    if G:
        return
    OPE = dict(zip(("xl", "xh", "rl", "rh"), (round(v * 1.0e6) for v in (x, y, a, b))))
    T, Z = coverage(R, E, tg, OPE)
    print("used", len(T), len(Z), round(sum(map(duration, T))), Counter(map(family, T)))
    save("../.tmp/base%s.jsonl" % label, T)
    save("../.tmp/ope%s.jsonl" % label, Z)
    import subprocess, os

    z = [
        "python3",
        "-B",
        "../.tmp/promote.py",
        str(label),
        *[str(v) for v in (ui, s, t, e, f, x, y, a, b)],
    ]
    print(" ".join(z))
    subprocess.run(z, check=True)
