"""Variable storage, solely for discovery: stream the compressed tables when needed."""

import os, sys, gc, ctypes, pickle, runpy
from pathlib import Path
import build
import verify as V
from functools import lru_cache

lookup = {}


@lru_cache(3)
def on_demand(N, H, l, mixed, isolated=False):
    k = N, H, l, mixed, isolated
    if k not in lookup:
        return fresh_tab(N, H, l, mixed, isolated)
    path, offset = lookup[k]
    with path.open("rb") as fp:
        fp.seek(offset)
        key, (cap, den) = pickle.load(fp)
    assert k == key
    if mixed and isolated and N >= 13 and not hasattr(cap, "rounded"):
        import weights as W

        cap.compress(N, 2 * W.ROOT_DEN, 2 * W.ROOT + 1, bits=224)
        cap.mat = None
    return cap, den


def reuse(data, retain=False, jobs=1):
    assert len(data) == 1 and not retain and V.gmp
    kind, n, h = data[0][:3]
    root = build.work / "search-only"
    path = root / f"compressed-{n}-{h}.pkl"
    stat = path.stat()
    index = path.with_suffix(".seek")
    if index.exists():
        size, idx = pickle.loads(index.read_bytes())
        assert size == stat.st_size
    else:
        idx = {}
        with path.open("rb") as fp:
            count = pickle.load(fp)
            for _ in range(count):
                offset = fp.tell()
                key, value = pickle.load(fp)
                idx[key] = offset
                del key, value
        index.write_bytes(pickle.dumps((stat.st_size, idx)))
        gc.collect()
        ctypes.CDLL(None).malloc_trim(0)
    for key, offset in idx.items():
        lookup[key] = (path, offset)
    print("restored discovery offsets", n, h, len(idx), flush=True)


if __name__ == "__main__":
    fresh_tab = V.tab
    V.preload = reuse
    V.tab = on_demand
    sys.argv = sys.argv[1:]
    runpy.run_path(sys.argv[0], run_name="__main__")
