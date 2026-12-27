"""Seek a list of slanted bounds across an external box."""

from plane import *
from pathlib import Path
import json


def write(path, name, row):
    with open(path / (name + ".jsonl"), "a") as f:
        print(json.dumps(row, default=float), file=f)


def run(folder, n, zone, step, bounds, planes):
    s, t, e, f, lo, hi = bounds
    B = ints(s, t, e, f)
    sec = round(lo * IQ.DIGIT), round(hi * IQ.DIGIT)
    root = Path(folder)
    root.mkdir(parents=True, exist_ok=True)
    V = __import__("verify")
    V.preload([("m", n, height(n))])
    for test in planes:
        vals = list(map(int, test.split(",")))
        print("start", test, flush=True)
        tag, r, meta = seek(B, n, sec, *vals, zone=zone, step=step, verify=True)
        if tag == "OK":
            write(root, "passed", r)
        write(root, "log", [B + [n, *vals], tag, meta])
        print("result", n, B, vals, tag, *meta, flush=True)


if __name__ == "__main__":
    folder, n, zone, step, *params = sys.argv[1:]
    run(folder, int(n), zone, float(step), list(map(float, params[:6])), params[6:])
