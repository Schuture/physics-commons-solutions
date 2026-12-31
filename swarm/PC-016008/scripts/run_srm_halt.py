"""Parallel 2-core cGENIE batch runner for PC-016008 (SRM halting an in-progress AMOC collapse)."""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))
import cgenie_io as cg


def compute_snapshot_metrics(rst_dir: Path, tag: str, grid: Dict[str, np.ndarray]) -> Dict[str, float]:
    """Compute compact regional diagnostics from a saved cGENIE ASCII restart."""
    rst = cg.parse_restart(rst_dir, tag)
    lat = grid["lat"][:, None]
    wet = grid["wet"]
    atl = grid["atl_mask"]
    na_40_70 = atl & (lat >= 40.0) & (lat <= 70.0)
    na_50_75 = atl & (lat >= 50.0) & (lat <= 75.0)
    tr_atl = atl & (lat >= -20.0) & (lat <= 20.0)
    sa_atl = atl & (lat >= -35.0) & (lat <= -15.0)
    nh_wet = wet & (lat >= 0.0)
    nh_all = np.broadcast_to(lat >= 0.0, wet.shape)
    asurf = float(grid["asurf"][0])

    sst = rst["T"][:, :, 7]
    sss = rst["S"][:, :, 7]
    airt = rst["airt"]
    sica = rst["sica"]
    sich = rst["sich"]
    tice = rst["tice"]

    def mean_mask(arr: np.ndarray, m: np.ndarray) -> float:
        return float(np.mean(arr[m])) if np.any(m) else float("nan")

    return {
        "sst_glob": mean_mask(sst, wet),
        "sst_na_40_70": mean_mask(sst, na_40_70),
        "sst_na_50_75": mean_mask(sst, na_50_75),
        "sst_tr_atl": mean_mask(sst, tr_atl),
        "sss_na_40_70": mean_mask(sss, na_40_70),
        "sss_na_50_75": mean_mask(sss, na_50_75),
        "sss_sa_atl": mean_mask(sss, sa_atl),
        "dsss_na_sa": mean_mask(sss, na_40_70) - mean_mask(sss, sa_atl),
        "sat_glob": float(np.mean(airt)),
        "sat_nh": mean_mask(airt, nh_all),
        "sat_na_40_70": mean_mask(airt, na_40_70),
        "sat_na_50_75": mean_mask(airt, na_50_75),
        "sic_frac_na_40_70": mean_mask(sica, na_40_70),
        "sic_frac_na_50_75": mean_mask(sica, na_50_75),
        "sic_area_na_40_70_m2": float(np.sum(sica[na_40_70]) * asurf),
        "sic_area_na_50_75_m2": float(np.sum(sica[na_50_75]) * asurf),
        "sic_vol_nh_m3": float(np.sum(sica[nh_wet] * sich[nh_wet]) * asurf),
        "sic_area_nh_m2": float(np.sum(sica[nh_wet]) * asurf),
        "sic_h_na_50_75": mean_mask(sich, na_50_75),
        "tice_na_50_75": mean_mask(tice, na_50_75 & (sica > 0.01)),
    }


def _run_one(job: Dict[str, Any]) -> Dict[str, Any]:
    name = job["name"]
    run_root = Path(job["run_root"])
    out_root = Path(job["out_root"])
    out_npz = out_root / f"{name}.npz"
    out_meta = out_root / f"{name}.json"
    if job.get("skip_existing", True) and out_npz.exists() and out_meta.exists():
        return json.loads(out_meta.read_text())

    grid = cg.load_worbe2_grid()
    run_dir = run_root / name
    n_years = int(job["n_years"])
    co2_ppm = job["co2_ppm"]
    solar = job["solar"]
    assert len(co2_ppm) == n_years and len(solar) == n_years

    iwstp_years = job.get("iwstp_years", n_years)
    cg.setup_branch_run(
        run_dir=run_dir,
        template_dir=Path(job["template_dir"]),
        restart_dir=Path(job["restart_dir"]),
        restart_tag=job["restart_tag"],
        n_years=n_years,
        co2_ppm=co2_ppm,
        solar=solar,
        nyear=int(job.get("nyear", 96)),
        itstp_years=float(job.get("itstp_years", 5.0)),
        iwstp_years=float(iwstp_years),
        scl_fwf=job.get("scl_fwf"),
        extra1_scale=job.get("extra1_scale"),
        extra1_override=tuple(job["extra1_override"]) if job.get("extra1_override") else None,
        hosing=float(job.get("hosing", 0.0)),
        nyears_hosing=int(job.get("nyears_hosing", 0)),
        use_forc=bool(job.get("use_forc", True)),
        delf2x=job.get("delf2x"),
        timepptn=job.get("timepptn"),
        opt_freeze=job.get("opt_freeze"),
        exe_path=Path(job["exe_path"]) if job.get("exe_path") else None,
    )
    rc, elapsed = cg.run_cgenie(run_dir, timeout_s=int(job.get("timeout_s", 1800)))
    ts = cg.parse_timeseries(run_dir)
    if rc != 0 or "atl_max" not in ts or ts["atl_max"].size == 0:
        tail = (run_dir / "run.log").read_text(errors="replace")[-1200:] if (run_dir / "run.log").exists() else ""
        meta = {"name": name, "rc": rc, "elapsed_s": elapsed, "error": tail}
        out_meta.write_text(json.dumps(meta, indent=2))
        return meta

    # Find last written restart tag (if save_end_snap)
    snap_metrics: Dict[str, float] = {}
    end_tag = None
    gdir = run_dir / "goldstein"
    rst_files = sorted([p.name for p in gdir.glob("rst.[0-9]")], key=lambda s: (gdir / s).stat().st_mtime)
    if rst_files:
        end_tag = rst_files[-1]
        snap_metrics = compute_snapshot_metrics(run_dir, end_tag, grid)
        if job.get("save_end_restart", False):
            dst = out_root / "restarts" / name
            if dst.exists():
                shutil.rmtree(dst)
            for comp in ["embm", "goldstein", "goldsteinseaice"]:
                (dst / comp).mkdir(parents=True, exist_ok=True)
                shutil.copy2(run_dir / comp / end_tag, dst / comp / "rst.1")
        if job.get("save_end_fields", False):
            rst_arr = cg.parse_restart(run_dir, end_tag)
            np.savez_compressed(out_root / f"{name}_fields.npz", **rst_arr)

    # Save compact time series + forcing arrays
    save_dict = {k: np.asarray(v) for k, v in ts.items()}
    save_dict["forc_yr"] = np.arange(1, n_years + 1, dtype=float)
    save_dict["forc_co2_ppm"] = np.asarray(co2_ppm, dtype=float)
    save_dict["forc_solar_wm2"] = np.asarray(solar, dtype=float)
    np.savez_compressed(out_npz, **save_dict)

    # Compact summary stats
    amoc = ts["atl_max"]
    yr = ts["yr"]
    n_tail = max(1, int(np.sum(yr >= yr[-1] - 100.0)))
    meta = {
        "name": name,
        "group": job.get("group", "default"),
        "params": job.get("params", {}),
        "rc": rc,
        "elapsed_s": round(elapsed, 2),
        "n_years": n_years,
        "nyear": int(job.get("nyear", 96)),
        "end_tag": end_tag,
        "atl_start": float(amoc[0]),
        "atl_min_run": float(np.min(amoc)),
        "atl_max_run": float(np.max(amoc)),
        "atl_end_100y": float(np.mean(amoc[-n_tail:])),
        "atl_end_last": float(amoc[-1]),
        "atl_jmax_end": int(ts["atl_jmax"][-1]),
        "atl_kmax_end": int(ts["atl_kmax"][-1]),
        "pac_min_end_100y": float(np.mean(ts["pac_min"][-n_tail:])),
        "pac_max_end_100y": float(np.mean(ts["pac_max"][-n_tail:])),
        "sat_nh_min": float(np.min(ts["sat_nh"])) if "sat_nh" in ts else float("nan"),
        "sat_nh_end_100y": float(np.mean(ts["sat_nh"][-n_tail:])) if "sat_nh" in ts else float("nan"),
        "sic_area_nh_max": float(np.max(ts["sic_area_nh"])) if "sic_area_nh" in ts else float("nan"),
        "sic_area_nh_end_100y": float(np.mean(ts["sic_area_nh"][-n_tail:])) if "sic_area_nh" in ts else float("nan"),
        "hf_atl_wm2_min": float(np.min(ts["hf_atl_wm2"])) if "hf_atl_wm2" in ts else float("nan"),
        "hf_atl_wm2_end_100y": float(np.mean(ts["hf_atl_wm2"][-n_tail:])) if "hf_atl_wm2" in ts else float("nan"),
        "snap_end": snap_metrics,
    }
    out_meta.write_text(json.dumps(meta, indent=2))
    if not job.get("keep_run_dir", False):
        shutil.rmtree(run_dir, ignore_errors=True)
    return meta


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("spec_json", type=Path)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    assert 1 <= args.workers <= 2, "Approved cap is <=2 cores for PC-016008"

    spec = json.loads(args.spec_json.read_text())
    jobs: List[Dict[str, Any]] = spec["jobs"]
    out_root = Path(spec["out_root"])
    run_root = Path(spec["run_root"])
    out_root.mkdir(parents=True, exist_ok=True)
    run_root.mkdir(parents=True, exist_ok=True)
    for j in jobs:
        j.setdefault("out_root", str(out_root))
        j.setdefault("run_root", str(run_root))

    t0 = time.time()
    results: List[Dict[str, Any]] = []
    with cf.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(_run_one, j) for j in jobs]
        for fut in cf.as_completed(futs):
            r = fut.result()
            results.append(r)
            if r.get("rc") != 0:
                print(f"[FAIL] {r['name']} rc={r['rc']} {r.get('error','')[:200]}", flush=True)
            else:
                print(
                    f"[OK {len(results):2d}/{len(jobs)}] {r['name']:28s} "
                    f"AMOC {r['atl_start']:5.2f}->{r['atl_end_100y']:5.2f} Sv "
                    f"(min {r['atl_min_run']:4.2f}, j={r['atl_jmax_end']},k={r['atl_kmax_end']}) "
                    f"SAT_NH={r['sat_nh_end_100y']:5.2f}C {r['elapsed_s']:5.1f}s",
                    flush=True,
                )
    results.sort(key=lambda x: x["name"])
    summary_path = out_root / f"batch_{args.spec_json.stem}_summary.json"
    summary_path.write_text(json.dumps({"elapsed_total_s": round(time.time() - t0, 2), "results": results}, indent=2))
    print(f"Batch complete: {len(results)} jobs in {time.time() - t0:.1f}s -> {summary_path}", flush=True)


if __name__ == "__main__":
    main()
