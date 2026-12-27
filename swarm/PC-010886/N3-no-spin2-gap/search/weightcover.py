"""Choose covers of the s axis for two families of spin-2 conclusions.

Input profile rows are integer endpoints, thresholds and a maximum allowed
penalty. Search history may overlap. Exact verification is in extension.py.
"""

from regions import *
import verify as V
import extension as X
from functools import lru_cache
from itertools import chain


def choose(rows, profile, start):
    rows = sorted(rows, key=lambda r: (r[3][0], r[3][1], r[-1], r[1]))
    picked = {}

    @lru_cache(None)
    def penalty(i):
        return X.penalty(rows[i])

    def cost(i):
        return 0.0001 if i in picked else (rows[i][1] / 17) ** 4

    def cover(a, b, g, c):
        # Dynamic programming by increasing left endpoint.
        table = {a: (0.0, [])}
        for i, r in enumerate(rows):
            s, t = r[3][:2]
            if s >= b:
                break
            if r[5] > g or t <= a:
                continue
            valid = [v for x, v in table.items() if s <= x < t]
            if not valid or penalty(i) > c:
                continue
            k, prev = min(valid)
            j = min(b, t)
            if j not in table or table[j][0] > k + cost(i):
                table[j] = k + cost(i), prev + [i]
        if b not in table:
            raise ValueError("missing between", max(table), b, "for", g, c)
        for i in table[b][1]:
            picked[i] = penalty(i)
        return max(penalty(i) for i in table[b][1])

    for sheet in profile:
        left = start
        for right, g, c in sheet:
            maximum = cover(left, right, g, c)
            print("band", left, right, g, c, "actual", maximum, flush=True)
            left = right
    used = [rows[i] for i in picked]
    for sheet in profile:
        X.coverage(used, sheet, start, list(picked.values()))
    return used


if __name__ == "__main__":
    config, dest, *files = sys.argv[1:]
    spec = json.loads(Path(config).read_text())
    rows = choose(read(files), spec, V.TARGET[1])
    Path(dest).mkdir(parents=True, exist_ok=True)
    save(Path(dest) / "extension.jsonl", rows)
    save(Path(dest) / "bands.jsonl", spec[0])
    save(Path(dest) / "strength.jsonl", spec[1])
    print("used", len(rows), "records at orders", Counter(r[1] for r in rows))
