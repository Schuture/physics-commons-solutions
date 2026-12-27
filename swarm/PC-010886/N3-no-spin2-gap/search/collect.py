"""Select a weighted cover for the optional extensions. Signs checked elsewhere."""

from regions import *
import verify, extension
from bridge import bands


def publish(R, segments, limit, tag=""):
    picked = []
    costs = {}
    result = []
    left = verify.TARGET[1]
    ordered = sorted(R, key=lambda r: (r[3][0], r[3][1], r[5], r[1]))
    for _, t, g0 in segments:
        end, g = ints(t, g0)
        if end <= left:
            continue
        options = [r for r in ordered if r[5] <= g and r[3][0] < end and r[3][1] > left]
        G = holes([left, end, UNIT // 2, 3 * UNIT], [r[3] for r in options])
        if G:
            print("uncovered", left, end, g, G[:4])
            return
        total = {left: (0.0, [])}
        for r in options:
            path = [p for x, p in total.items() if r[3][0] <= x < r[3][1]]
            if not path:
                continue
            cost, P = min(path, key=lambda p: p[0])
            cost += (r[1] / 17) ** 3.5
            b = min(end, r[3][1])
            if b not in total or cost < total[b][0]:
                total[b] = cost, P + [r]
        selected = total[end][1]
        for r in selected:
            if id(r) not in costs:
                costs[id(r)] = extension.penalty(r)
                picked.append(r)
        worst = max(costs[id(r)] for r in selected)
        print("band", left, end, g, "records", len(selected), "penalty", worst, flush=True)
        result.append([end, g, worst])
        left = end
    print("selected", len(picked), "max cost", max(costs.values()))
    assert (
        extension.coverage(picked, result, verify.TARGET[1], [costs[id(r)] for r in picked]) >= limit
    )
    save(tag + "extension.jsonl", picked)
    save(tag + "bands.jsonl", result)


if __name__ == "__main__":
    name, *files = sys.argv[1:]
    segs = bands if name == "base" else json.loads(Path(name).read_text())
    publish(read(files), segs, round(segs[-1][1] * UNIT))
