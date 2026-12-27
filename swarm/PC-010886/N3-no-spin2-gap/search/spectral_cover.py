"""Choose certified interval weight bounds from the spectral_search.py output."""

from regions import covered, read, save
from verify import TARGET
from pathlib import Path
from decimal import Decimal
import argparse
import spectral


def target(r):
    return [r[0], *r[5:9]]


def covers(q, p):
    k, l, a, b, c = q
    if (k, l) != tuple(p[:2]):
        return False
    u, v, w = p[2:]
    if k[0] in ("d", "p"):
        return (u, v) == (a, b) and (c >= w if k[1] == "l" else c <= w)
    if k == "wl":
        return u <= a and b <= v and c >= w
    return a <= u and v <= b and c <= w


def choose(rows, island):
    good = []
    for r in rows:
        if all(
            i <= j and k >= m
            for i, k, j, m in (
                (r[3][0], r[3][1], island[0], island[1]),
                (r[3][2], r[3][3], island[2], island[3]),
            )
        ):
            good.append(r)
    answers = sorted(good, key=lambda r: (r[5], r[6], r[7], r[0], r[1]))
    selected = []
    for r in answers:
        if any(target(x) != target(r) and covers(target(x), target(r)) for x in good):
            continue
        if any(target(x) == target(r) for x in selected):
            continue
        selected.append(r)
    return selected


def number(x):
    return format(Decimal(x) / 10**8, "f")


def table(answers):
    print("<!-- spectral-summary -->")
    print("| Spin | $a$ | $b$ | Lower, open interval | Upper, closed interval |")
    print("|---:|---:|---:|---:|---:|")
    for l, a, b in sorted(set(tuple(target(r)[1:4]) for r in answers if r[0][0] == "w")):
        vals = []
        for k in ("wl", "wh"):
            f = max if k == "wl" else min
            c = f(
                (
                    r[8]
                    for r in answers
                    if covers(target(r), [k, l, a, b, 0 if k == "wl" else 10**16])
                ),
                default=None,
            )
            vals.append(number(c) if c else "–")
        print("| " + " | ".join([str(l), number(a), number(b), *vals]) + " |")
    if any(r[0][0] != "w" for r in answers):
        print()
        print("| Spin | $a$ | $b$ | Weight | Mean above | Mean below |")
        print("|---:|---:|---:|:---|---:|---:|")
        for l, a, b, d in sorted(set((*target(r)[1:4], r[0][0]) for r in answers if r[0][0] != "w")):
            vals = []
            for k in (d + "l", d + "h"):
                c = next((r[8] for r in answers if target(r)[:4] == [k, l, a, b]), None)
                vals.append(number(c) if c else "–")
            print(
                "| "
                + " | ".join([str(l), number(a), number(b), "1" if d == "d" else "$P$", *vals])
                + " |"
            )
    print("<!-- spectral-summary-end -->")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+")
    parser.add_argument("--output")
    args = parser.parse_args()
    records = choose(read(args.files), TARGET[2:])
    targets = [target(r) for r in records]
    spectral.coverage(records, targets, TARGET[2:])
    if args.output:
        dest = Path(args.output)
        dest.mkdir(exist_ok=True)
        save(dest / "spectral_targets.jsonl", targets)
        save(dest / "spectral.jsonl", records)
    table(records)
