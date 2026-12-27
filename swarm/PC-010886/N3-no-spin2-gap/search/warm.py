"""Optional wrapper for local discovery only.
Use only with a trusted personal cache in N3WORK. For example, in submission/,
    python3 search/warm.py search/patchwork.py ...
The unwrapped scripts do the same work, with fresh preloading every time.
None of this cache or code is used for verifying the certificate.
"""

import os, sys, runpy, pickle
from pathlib import Path
import build
import verify as V


def reuse(data, retain=False, jobs=1):
    # Only used for one-order mixed solves which share expensive moment tables.
    if len(data) != 1 or retain or V.gmp is None:
        return fresh(data, retain=retain, jobs=jobs)
    kind, n, h = data[0][:3]
    if kind != "m":
        return fresh(data, retain=retain, jobs=jobs)
    root = build.work / "search-only"
    root.mkdir(parents=True, exist_ok=True)
    cached = root / f"compressed-{n}-{h}.pkl"
    if cached.is_file():
        with cached.open("rb") as fp:
            count = pickle.load(fp)
            for _ in range(count):
                key, value = pickle.load(fp)
                cap, den = value
                if key[3] and key[4] and n >= 13 and not hasattr(cap, "rounded"):
                    import weights as W

                    cap.compress(n, 2 * W.ROOT_DEN, 2 * W.ROOT + 1, bits=224)
                    cap.mat = None
                V.tables[key] = value
        print("restored discovery cache", n, h, count, flush=True)
        return
    fresh(data, retain=retain, jobs=jobs)
    keep = [(k, v) for k, v in V.tables.items() if k[:2] == (n, h)]
    tmp = cached.with_suffix(f".{os.getpid()}.write")
    with tmp.open("wb") as fp:
        pickle.dump(len(keep), fp)
        for pair in keep:
            pickle.dump(pair, fp, protocol=5)
    tmp.replace(cached)


if __name__ == "__main__":
    fresh = V.preload
    V.preload = reuse
    sys.argv = sys.argv[1:]
    runpy.run_path(sys.argv[0], run_name="__main__")
