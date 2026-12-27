#!/usr/bin/env python3
"""
Recompute post_geom and energy fields for all 869 pairs from converged MACE cache(s).
Supports:
  - Primary cache (--cache_dir .tmp/cache_005): all pairs with both endpoints present are
    recomputed cleanly; any pair whose two endpoints both already satisfied old fmax <= 0.05
    and are not in cache_dir retains its archived converged fmax<=0.05 record (while all
    re-relaxed old-fmax<=0.05 structures are audited against the archive).
  - Optional tighter overlay cache (--overlay_dir .tmp/cache_001): overrides entries from
    cache_dir where tighter convergence (fmax<=0.01) is available.
"""
import argparse
import json
import math
import os
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from energy_pipeline import _rebuild_struct_from_atoms
from geom_metrics import compute_all_geom


def load_cache(cache_dir: Path, overlay_dir: Path = None):
    by_path = {}
    for src_tag, d in (("005", cache_dir), ("001", overlay_dir)):
        if d is None or not d.exists():
            continue
        for fn in sorted(d.glob("*.npz")):
            z = np.load(fn, allow_pickle=False)
            p = str(z["path"])
            by_path[p] = {
                "path": p,
                "rel_path": str(z["rel_path"]),
                "cell": z["cell"],
                "fracs": z["fracs"],
                "species": [str(x) for x in z["species"]],
                "Z": int(z["Z"]),
                "N": int(z["N"]),
                "e_init_kj": float(z["e_init_kj"]),
                "e_min_kj": float(z["e_min_kj"]),
                "e_min_f64_kj": float(z["e_min_f64_kj"]) if "e_min_f64_kj" in z.files else float("nan"),
                "fmax_at": float(z["fmax_at"]),
                "fmax_fcf": float(z["fmax_fcf"]),
                "steps": int(z["steps"]),
                "stage_steps": int(z["stage_steps"]) if "stage_steps" in z.files else int(z["steps"]),
                "status": str(z["status"]),
                "method": str(z["method"]),
                "niggli_used": bool(z["niggli_used"]) if "niggli_used" in z.files else False,
                "prim_used": bool(z["prim_used"]) if "prim_used" in z.files else False,
                "elapsed_s": float(z["elapsed_s"]) if "elapsed_s" in z.files else 0.0,
                "cache_stage": src_tag,
            }
    return by_path


_RCACHE = None
_SCACHE = {}


def _init_worker(cache_dir_str, overlay_dir_str):
    global _RCACHE, _SCACHE
    ov = Path(overlay_dir_str) if overlay_dir_str else None
    _RCACHE = load_cache(Path(cache_dir_str), ov)
    _SCACHE = {}


def _get_struct(p):
    if p not in _SCACHE:
        r = _RCACHE[p]
        _SCACHE[p] = _rebuild_struct_from_atoms(r["cell"], r["species"], r["fracs"], p + ":rel")
    return _SCACHE[p]


def _process_pair(pr):
    pa, pb = pr["path_a"], pr["path_b"]
    ra = _RCACHE.get(pa)
    rb = _RCACHE.get(pb)

    if ra is None or rb is None:
        old_e = pr["energy"]
        p2 = dict(pr)
        en = dict(old_e)
        en["recomputed"] = False
        en["cache_stage_a"] = ra["cache_stage"] if ra else ("archived_le005" if old_e["fmax_a"] <= 0.05 else "archived_cap60")
        en["cache_stage_b"] = rb["cache_stage"] if rb else ("archived_le005" if old_e["fmax_b"] <= 0.05 else "archived_cap60")
        en["status_a"] = ra["status"] if ra else ("archived_le005" if old_e["fmax_a"] <= 0.05 else "archived_cap60")
        en["status_b"] = rb["status"] if rb else ("archived_le005" if old_e["fmax_b"] <= 0.05 else "archived_cap60")
        en["dE_lat_f64_kj"] = None
        p2["energy"] = en
        return p2

    Na, Nb = ra["N"], rb["N"]
    Za, Zb = ra["Z"], rb["Z"]
    avg_nat_mol = 0.5 * (Na / max(Za, 1) + Nb / max(Zb, 1))
    ea_at = ra["e_min_kj"] / Na
    eb_at = rb["e_min_kj"] / Nb
    dE_atom = abs(ea_at - eb_at)
    dE_lat = dE_atom * avg_nat_mol
    dE_unrel = abs(ra["e_init_kj"] / Na - rb["e_init_kj"] / Nb) * avg_nat_mol

    dE_lat_f64 = None
    if math.isfinite(ra["e_min_f64_kj"]) and math.isfinite(rb["e_min_f64_kj"]):
        dE_lat_f64 = float(abs(ra["e_min_f64_kj"] / Na - rb["e_min_f64_kj"] / Nb) * avg_nat_mol)

    sA, sB = _get_struct(pa), _get_struct(pb)
    pg = compute_all_geom(sA, sB)

    p2 = dict(pr)
    p2["post_geom"] = pg
    p2["energy"] = {
        "engine": "mace",
        "e_a_atom_kj": float(ea_at),
        "e_b_atom_kj": float(eb_at),
        "dE_atom_kj": float(dE_atom),
        "dE_lat_kj": float(dE_lat),
        "dE_lat_f64_kj": dE_lat_f64,
        "dE_unrel_kj": float(dE_unrel),
        "dE_barrier_raw_kj": None,
        "dE_mid_rel_diff_kj": None,
        "mid_collapses_same": None,
        "dE_def_kj": None,
        "path_com_rmsd": None,
        "path_atom_rmsd": None,
        "fmax_a": float(ra["fmax_at"]),
        "fmax_b": float(rb["fmax_at"]),
        "fmax_fcf_a": float(ra["fmax_fcf"]),
        "fmax_fcf_b": float(rb["fmax_fcf"]),
        "steps_a": int(ra["steps"]),
        "steps_b": int(rb["steps"]),
        "status_a": ra["status"],
        "status_b": rb["status"],
        "method_a": ra["method"],
        "method_b": rb["method"],
        "cache_stage_a": ra["cache_stage"],
        "cache_stage_b": rb["cache_stage"],
        "recomputed": True,
    }
    return p2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orig_bench", type=Path, default=HERE / "benchmark_postgeom_cap60.json")
    ap.add_argument("--cache_dir", type=Path, required=True)
    ap.add_argument("--overlay_dir", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    raw = json.loads(args.orig_bench.read_text(encoding="utf-8"))
    pairs = raw["pairs"]
    rcache = load_cache(args.cache_dir, args.overlay_dir)
    needed = {p["path_a"] for p in pairs} | {p["path_b"] for p in pairs}

    # Audit already-converged (old fmax <= 0.05) endpoints that were freshly re-relaxed
    old_e_map = {}
    old_f_map = {}
    for p in pairs:
        old_f_map[p["path_a"]] = p["energy"]["fmax_a"]
        old_f_map[p["path_b"]] = p["energy"]["fmax_b"]
        old_e_map[p["path_a"]] = p["energy"]["e_a_atom_kj"]
        old_e_map[p["path_b"]] = p["energy"]["e_b_atom_kj"]

    audit_le005 = {"checked": 0, "steps_lt_60": 0, "max_dE_atom_kj": 0.0, "any_cap60": []}
    for p in sorted(needed):
        if old_f_map[p] <= 0.05 and p in rcache and rcache[p]["cache_stage"] == "005":
            r = rcache[p]
            audit_le005["checked"] += 1
            if r["steps"] < 60:
                audit_le005["steps_lt_60"] += 1
            else:
                audit_le005["any_cap60"].append((r["rel_path"], r["steps"], old_f_map[p], r["fmax_at"], r["fmax_fcf"]))
            de = abs(r["e_min_kj"] / r["N"] - old_e_map[p])
            audit_le005["max_dE_atom_kj"] = max(audit_le005["max_dE_atom_kj"], de)

    print(f"Cache coverage: {len(needed & set(rcache))}/{len(needed)} unique structures")
    print(f"Audit of re-relaxed old_fmax<=0.05 structures: {audit_le005['checked']} checked, "
          f"{audit_le005['steps_lt_60']} finished <60 steps, max |dE/N|={audit_le005['max_dE_atom_kj']:.6f} kJ/mol/atom")
    if audit_le005["any_cap60"]:
        print("  old_fmax<=0.05 that took >=60 steps:", audit_le005["any_cap60"][:10])

    statuses = Counter(rcache[p]["status"] for p in needed if p in rcache)
    stages = Counter(rcache[p]["cache_stage"] for p in needed if p in rcache)
    print(f"Cached statuses: {dict(statuses)} | stages: {dict(stages)}", flush=True)

    t0 = time.time()
    out_pairs = []
    ov_str = str(args.overlay_dir) if args.overlay_dir else ""
    if args.workers <= 1:
        _init_worker(str(args.cache_dir), ov_str)
        for idx, pr in enumerate(pairs):
            out_pairs.append(_process_pair(pr))
            if (idx + 1) % 100 == 0 or (idx + 1) == len(pairs):
                print(f"  recomputed {idx+1}/{len(pairs)} ({time.time()-t0:.1f}s)", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker,
                                 initargs=(str(args.cache_dir), ov_str)) as ex:
            for idx, p2 in enumerate(ex.map(_process_pair, pairs, chunksize=8)):
                out_pairs.append(p2)
                if (idx + 1) % 100 == 0 or (idx + 1) == len(pairs):
                    print(f"  recomputed {idx+1}/{len(pairs)} ({time.time()-t0:.1f}s)", flush=True)

    n_recomp = sum(1 for p in out_pairs if p["energy"].get("recomputed"))
    n_fmax_gt05 = sum(1 for p in out_pairs if max(p["energy"]["fmax_a"], p["energy"]["fmax_b"]) > 0.05)
    out_data = {
        "pairs": out_pairs,
        "engine": "mace",
        "n_stoich_excl": raw["n_stoich_excl"],
        "n_bad_excl": raw["n_bad_excl"],
        "relaxation_summary": {
            "unique_structures_total": len(needed),
            "unique_structures_cached": len(needed & set(rcache)),
            "pairs_recomputed": n_recomp,
            "pairs_archived_already_le005": len(out_pairs) - n_recomp,
            "pairs_any_fmax_gt_005": n_fmax_gt05,
            "cached_statuses": dict(statuses),
            "cached_stages": dict(stages),
            "audit_le005": audit_le005,
        },
    }
    args.out.write_text(json.dumps(out_data), encoding="utf-8")
    print(f"Saved {args.out}: {len(out_pairs)} pairs ({n_recomp} recomputed, {n_fmax_gt05} any fmax>0.05) in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
