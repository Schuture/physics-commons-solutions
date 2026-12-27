"""Reduce near-conservation trials to a short list of useful strict bounds."""

from regions import *
import stress
from verify import TARGET


def choose(rows, box):
    bounds = []
    picked = []
    for kind in ("tl", "th", "cl", "ch"):
        direction = 1 if kind.endswith("l") else -1
        order = 1 if kind in ("tl", "ch") else -1
        ks = [r for r in rows if r[0] == kind]
        last = -(10**12)
        for w in sorted({r[5] for r in ks}, reverse=order < 0):
            at = [r for r in ks if (r[5] - w) * order <= 0]
            for val in sorted({r[6] * direction for r in at}, reverse=True):
                if val <= last:
                    break
                best = [r for r in at if direction * r[6] >= val]
                if not covered(box, [r[3] for r in best]):
                    continue
                for r in sorted(best, key=lambda r: (r in picked, -r[1])):
                    if covered(box, [x[3] for x in best if x is not r]):
                        best.remove(r)
                for r in best:
                    if r not in picked:
                        picked.append(r)
                bounds.append([kind, w, val * direction])
                last = val
                break
    stress.coverage(picked, bounds, box)
    return bounds, picked


if __name__ == "__main__":
    dest, *files = sys.argv[1:]
    target, rows = choose(read(files), TARGET[2:])
    print("targets", target)
    print("records", len(rows))
    root = Path(dest)
    root.mkdir(exist_ok=True)
    save(root / "stress_targets.jsonl", target)
    save(root / "stress.jsonl", rows)
