#!/usr/bin/env python3
"""Bundle all compact extracted JSON time series into submission/PC-005111/data/
so analyze_all.py and ebm_and_checks.py reproduce every number and figure 100% offline.
Also removes bulky URL/extra diagnostic fields if needed to keep bundle tiny (<5 MB).
"""
import glob
import json
import os
import shutil

WS_TMP = "./.tmp/so-pacific"
OUT = "submission/PC-005111/data"


def copy_compact_dir(src_dir, dst_dir, pattern="*.json"):
    os.makedirs(dst_dir, exist_ok=True)
    n = 0
    tot = 0
    for p in sorted(glob.glob(os.path.join(src_dir, pattern))):
        dst = os.path.join(dst_dir, os.path.basename(p))
        d = json.load(open(p))
        # Round floats to 5 decimals to keep JSON compact and exact (<1e-5 K)
        def _rnd(obj):
            if isinstance(obj, float):
                return round(obj, 5)
            if isinstance(obj, list):
                return [_rnd(x) for x in obj]
            if isinstance(obj, dict):
                return {k: _rnd(v) for k, v in obj.items()}
            return obj
        # Drop djf/jja if not used? Keep djf/jja only if small (actually round makes everything tiny!)
        if "djf" in d:
            d.pop("djf", None)
        if "jja" in d:
            d.pop("jja", None)
        with open(dst, "w") as f:
            json.dump(_rnd(d), f, separators=(",", ":"))
        n += 1
        tot += os.path.getsize(dst)
    print(f"{dst_dir}: {n} files, {tot/1e6:.2f} MB")


def main():
    os.makedirs(OUT, exist_ok=True)
    copy_compact_dir(os.path.join(WS_TMP, "cmip6_series"), os.path.join(OUT, "cmip6_series"))
    copy_compact_dir(os.path.join(WS_TMP, "sofia_series"), os.path.join(OUT, "sofia_series"))
    copy_compact_dir(os.path.join(WS_TMP, "cesm2lens"), os.path.join(OUT, "cesm2lens"))


if __name__ == "__main__":
    main()
