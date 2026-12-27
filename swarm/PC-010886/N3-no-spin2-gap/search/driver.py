"""Build rectangular certificates by attempting a functional, then refining failed boxes."""

from oracle import *
from seed import integerize
from verify import check_tile, UNIT, preload
import json, os, traceback, random
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed, wait, FIRST_COMPLETED
from pathlib import Path

sizes = {9: 16, 11: 18, 13: 21, 15: 24, 17: 27, 19: 30}


@lru_cache(6)
def gcache(n, h):
    return Template(n, h, step=0.0018)


def try_mixed(task):
    box, n = task
    rect = tuple(a / UNIT for a in box)
    ts = time.time()
    try:
        H = sizes[n]
        g = gcache(n, H)
        ob = Exchange(g, rect)
        val, lo, y, j, dt = search(ob, False, keep=1e11, threshold=1.0e-8, maxit=18)
        checkt = time.time()
        tag = "no"
        rec = None
        if lo > 1e-9 and val > 1e-9:
            rec = ["m", n, H, box, integerize(y)]
            tag = check_tile(rec, sub=6)
        return tag, rec, [val, lo, j, round(dt, 2), round(time.time() - checkt, 2)]
    except Exception:
        return "error", None, [traceback.format_exc()]


def seedboxes():
    yield (0.5005, 0.55, 0.9, 1.0), 9
    yield (0.5005, 0.55, 1.0, 1.13), 9
    yield (0.5005, 0.55, 1.13, 1.23), 9
    yield (0.5005, 0.55, 1.23, 1.30), 11
    yield (0.5005, 0.51, 1.30, 1.38), 11
    yield (0.5005, 0.51, 1.38, 1.49), 11
    yield (0.5005, 0.53, 1.49, 1.65), 11
    yield (0.53, 0.55, 1.30, 1.40), 11
    yield (0.53, 0.55, 1.40, 1.45), 11
    for s in [0.53, 0.535, 0.54, 0.545]:
        for e in [1.45, 1.475, 1.50, 1.525]:
            if e >= 1.525 and s >= 0.545:
                continue
            yield (s, s + 0.005, e, e + 0.025), 13
    yield (0.545, 0.55, 1.525, 1.55), 15
    yield (0.53, 0.55, 1.55, 1.65), 13


def splitbox(B):
    s, t, e, f = B
    if f - e > 5 * (t - s):
        g = (e + f) // 2
        return [[s, t, e, g], [s, t, g, f]]
    h = (s + t) // 2
    return [[s, h, e, f], [h, t, e, f]]


def children(B, n, tag, meta):
    s, t, e, f = [v / UNIT for v in B]
    width = max(t - s, (f - e) / 6)
    if width < 0.00043:
        return []
    if e > 1.435 and t > 0.525:
        if width <= 0.004 and tag == "no":
            n = max(15, n)
        elif width <= 0.01:
            n = max(13, n)
    elif width < 0.01 and tag == "no":
        n = max(n, 11)
    return [(b, n) for b in splitbox(B)]


def run(folder, cores, init, child=children, ns=(9, 11, 13, 15), seed=42, func=try_mixed):
    from collections import deque

    path = Path(folder)
    path.mkdir(parents=True, exist_ok=True)
    start = time.time()
    done = {}
    if (path / "log").exists():
        for l in (path / "log").read_text().splitlines():
            if l.strip():
                B, n, tag, meta = json.loads(l)
                done[(tuple(B), n)] = tag, meta

    def writeln(name, z):
        with open(path / name, "a") as file:
            print(json.dumps(z, default=float), file=file)

    todo = deque(init)
    seen = set()
    passed = 0
    failed = 0
    t0 = time.time()
    print("preloading", ns, flush=True)
    preload([("m", n, sizes[n]) for n in ns])
    print("preloaded", time.time() - t0, flush=True)
    with ProcessPoolExecutor(cores, mp_context=mp.get_context("fork")) as p:
        pending = {}
        while todo or pending:
            while todo and len(pending) < cores:
                B, n = todo.popleft()
                k = (tuple(B), n)
                if k in seen:
                    continue
                seen.add(k)
                if k in done:
                    tag, meta = done[k]
                    if tag != "OK":
                        todo.extend(child(B, n, tag, meta))
                    continue
                pending[p.submit(func, (B, n))] = B, n
            if not pending:
                break
            for obj in wait(list(pending), return_when=FIRST_COMPLETED)[0]:
                B, n = pending.pop(obj)
                tag, rec, meta = obj.result()
                if tag == "OK":
                    writeln("passed.jsonl", rec)
                    passed += 1
                elif tag == "error":
                    print(B, n, meta, flush=True)
                    raise ValueError(meta)
                else:
                    more = child(B, n, tag, meta)
                    if not more:
                        writeln("frontier", [B, n])
                        failed += 1
                    todo.extend(more)
                writeln("log", [B, n, tag, meta])
                print(
                    "%4ds %3d/%d/%d %s N%d %s %.2g %.2g %d %.2fs %.2fs"
                    % (time.time() - start, passed, failed, len(todo), B, n, tag, *meta),
                    flush=True,
                )
    print("done", time.time() - t0, passed, failed, flush=True)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), [([round(v * UNIT) for v in r], n) for r, n in seedboxes()])
