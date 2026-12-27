"""Select a short set of interior spin-two certificates for several profiles.

A profile is (start,end,A,m,B,n,requested cost limit) in integer units.
Using zero as cost limit chooses the smallest available bound.
The log is a hint only. intervals.py recomputes the actual costs.
"""

from regions import *
import intervals
from collections import Counter


def read_trials(folder):
    p = Path(folder)
    logs = {}
    for key, tag, meta in load_data(p / "log.jsonl"):
        if tag == "OK":
            logs[tuple(key)] = meta[-1]
    for r in load_data(p / "passed.jsonl"):
        key = (*r[3][:2], *r[5:], r[1])
        yield r, logs[key]


def choose(records, profiles):
    picked = set()
    effective = []
    for start, end, a, m, b, n, limit in profiles:
        target = [start, end, a, m, b, n]
        use = []
        for i, (r, c) in enumerate(records):
            z = intervals.usable(r, target)
            if z:
                use.append((i, z, c))
        rect = (start, end, UNIT // 2, 3 * UNIT)
        if limit:
            use = [t for t in use if t[-1] <= limit]
        left = holes(rect, [q for i, q, c in use])
        if left:
            print("missing", target, limit, len(left), [x[:2] for x in left][:25])
            continue
        if not limit:
            limit = next(
                t
                for t in sorted(set(z for i, q, z in use))
                if covered(rect, [q for i, q, z in use if z <= t])
            )
            use = [e for e in use if e[-1] <= limit]
        for entry in sorted(
            use, key=lambda t: (t[0] in picked, -records[t[0]][0][1], t[1][1] - t[1][0], -t[-1])
        ):
            if covered(rect, [x[1] for x in use if x[0] != entry[0]]):
                use.remove(entry)
        picked.update(t[0] for t in use)
        effective.append(target + [limit])
        print("covered", effective[-1], len(use), "total", len(picked))
    take = [records[i][0] for i in sorted(picked)]
    cost = [records[i][1] for i in sorted(picked)]
    print("selected", dict(Counter(r[1] for r in take)))
    intervals.coverage(take, cost, effective)
    return take, effective


if __name__ == "__main__":
    profile, dest, *folders = sys.argv[1:]
    settings = load_data(profile)
    rows = [t for p in folders for t in read_trials(p)]
    data, targets = choose(rows, settings)
    if len(targets) == len(settings):
        p = Path(dest)
        p.mkdir(exist_ok=True)
        save(p / "windows.jsonl", targets)
        save(p / "intervals.jsonl", data)
