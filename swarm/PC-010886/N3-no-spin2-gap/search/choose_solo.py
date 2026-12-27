"""Select a small number of already checked one-correlator scalar tests."""

from regions import *
import solo


def supports(rows, target, side):
    kind, start, end, lower, upper, bound = target
    for r in rows:
        k, n, h, (s, t, lo, hi), a, *ext = r
        if s >= end or t <= start:
            continue
        if k == "f" and lo >= lower and hi <= upper and ext[0] >= bound:
            yield r
        elif k == kind == "s" and (
            (side == 0 and lo == UNIT // 2 and hi >= lower)
            or (side == 1 and lo <= upper and hi == 3 * UNIT)
        ):
            yield r


def cover(rows, targets):
    picked = []
    for target in targets:
        for side in (0, 1):
            s, t = target[1:3]
            options = list(supports(rows, target, side))
            while s < t:
                best = max(
                    (r for r in options if r[3][0] <= s < r[3][1]),
                    key=lambda r: (min(r[3][1], t), r in picked, -r[1]),
                    default=None,
                )
                if best is None:
                    raise ValueError(target, "side", side, "gap", s)
                if best not in picked:
                    picked.append(best)
                s = best[3][1]
    solo.coverage(picked, targets)
    return picked


if __name__ == "__main__":
    request, folder, *files = sys.argv[1:]
    folder = Path(folder)
    folder.mkdir(exist_ok=True)
    targets = read([request])
    rows = [r for r in read(files) if r[0] in ("s", "f")]
    picked = cover(rows, targets)
    print("records", len(picked), Counter(r[1] for r in picked))
    save(folder / "solo.jsonl", picked)
    save(folder / "solo_targets.jsonl", targets)
