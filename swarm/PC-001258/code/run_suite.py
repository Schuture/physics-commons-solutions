#!/usr/bin/env python3
"""
run_suite.py

Reproducible multi-phase simulation runner (respects 1-thread BLAS per worker,
max 2 concurrent workers).

Usage:
  python3 code/run_suite.py <p1_main|p1b_bisect|p5_conv_base|p5_conv_fine|all_base> [--workers 2]
"""
import argparse
import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_ROOT = os.path.abspath(os.path.join(HERE, "..", "data"))
sys.path.insert(0, HERE)
import subduction_sim as sim

FAMILIES = {
    "R_free": dict(geom="box", op_bc="none", eta_trail=4e19),
    "R_pin":  dict(geom="box", op_bc="none", eta_trail=4e23),
    "R_fix":  dict(geom="box", op_bc="fixed", eta_trail=4e23),
    "G_free": dict(geom="annulus", op_bc="none", eta_trail=4e19),
    "G_pin":  dict(geom="annulus", op_bc="none", eta_trail=4e23),
    "P_free": dict(geom="periodic", op_bc="none", eta_trail=4e19),
    "P_pin":  dict(geom="periodic", op_bc="none", eta_trail=4e23),
}


def g_tag(g: float) -> str:
    s = f"{abs(g):.3f}".rstrip("0").rstrip(".")
    if "." not in s:
        s += ".0"
    s = s.replace(".", "p")
    return f"gm{s}" if g < 0 else f"gp{s}"


def run_one_task(args):
    cfg, json_path, snap_path = args
    if os.path.isfile(json_path) and (snap_path is None or os.path.isfile(snap_path)):
        d = json.load(open(json_path))
        return cfg.case_id, d["summary"], True
    summary, _ = sim.run_simulation(cfg, save_json=json_path, save_snap=snap_path)
    return cfg.case_id, summary, False


def write_summary_csv(phase_dir: str):
    jsons = sorted(f for f in os.listdir(phase_dir) if f.endswith(".json"))
    if not jsons:
        return
    rows = []
    for fn in jsons:
        d = json.load(open(os.path.join(phase_dir, fn)))
        row = {"case_id": d["case_id"]}
        row.update(d["summary"])
        row.update(d["meta"])
        rows.append(row)
    keys = list(rows[0].keys())
    with open(os.path.join(phase_dir, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def run_batch(tasks: List[Tuple[sim.SimConfig, str, object]], phase_dir: str, workers: int):
    os.makedirs(phase_dir, exist_ok=True)
    if workers <= 1:
        for t in tasks:
            cid, s, cached = run_one_task(t)
            tag = "[cached]" if cached else f"{s['wall_s']:5.1f}s"
            print(f"  {cid:28s} mode={s['mode']} f30={s['f_lm_30']:.3f} tau={s['tau_stag_myr']:5.1f} "
                  f"v_op={s['v_op_mean']:6.2f} v_sp={s['v_sp_mean']:5.2f} ({tag})", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(run_one_task, t) for t in tasks]
            for fut in as_completed(futs):
                cid, s, cached = fut.result()
                tag = "[cached]" if cached else f"{s['wall_s']:5.1f}s"
                print(f"  {cid:28s} mode={s['mode']} f30={s['f_lm_30']:.3f} tau={s['tau_stag_myr']:5.1f} "
                      f"v_op={s['v_op_mean']:6.2f} v_sp={s['v_sp_mean']:5.2f} ({tag})", flush=True)
    write_summary_csv(phase_dir)


def run_p1_main(workers: int):
    phase_dir = os.path.join(DATA_ROOT, "p1_main")
    snap_dir = os.path.join(phase_dir, "snaps")
    gammas = [0.0, -1.5, -2.0, -2.5, -3.0, -3.5, -4.0]
    snap_gammas = {-2.0, -2.5, -3.0}
    tasks = []
    for fam, kw in FAMILIES.items():
        for g in gammas:
            cid = f"{fam}_{g_tag(g)}"
            cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=g, **kw)
            jpath = os.path.join(phase_dir, f"{cid}.json")
            spath = os.path.join(snap_dir, f"{cid}.npz") if g in snap_gammas else None
            tasks.append((cfg, jpath, spath))
    print(f"=== Running p1_main ({len(tasks)} runs, base 121x57) ===", flush=True)
    run_batch(tasks, phase_dir, workers)


def load_family_curve(fam: str, dirs: List[str], n_corr: int) -> List[Tuple[float, float]]:
    pts = {}
    for d in dirs:
        if not os.path.isdir(d):
            continue
        for fn in os.listdir(d):
            if not fn.endswith(".json"):
                continue
            if not (
                fn.startswith(f"{fam}_g")
                or fn.startswith(f"fine_{fam}_g")
                or fn.startswith(f"grid_fine_{fam}_g")
                or fn.startswith(f"finest_{fam}_g")
                or fn.startswith(f"grid_finest_{fam}_g")
                or fn.startswith(f"ultra_{fam}_g")
                or fn.startswith(f"grid_ultra_{fam}_g")
            ):
                continue
            obj = json.load(open(os.path.join(d, fn)))
            if obj["meta"]["n_corridor"] != n_corr:
                continue
            g = float(obj["meta"]["gamma_660_MPaK"])
            pts[round(g, 5)] = float(obj["summary"]["f_lm_30"])
    return sorted(pts.items())


def find_bracket(pts: List[Tuple[float, float]], thresh: float = 0.35):
    """Find sharpest bracket [g_lo, g_hi] where f(g_lo) < thresh <= f(g_hi)."""
    best = None
    for k in range(len(pts) - 1):
        g0, f0 = pts[k]
        g1, f1 = pts[k + 1]
        if f0 < thresh <= f1:
            best = (g0, f0, g1, f1)
    return best


def run_bisect_phase(phase_name: str, families: List[str], grid_kw: dict,
                     target_width: float, workers: int, seed_dirs: List[str],
                     prefix: str = "", extra_gammas: Dict[str, List[float]] = None):
    phase_dir = os.path.join(DATA_ROOT, phase_name)
    os.makedirs(phase_dir, exist_ok=True)
    n_corr = grid_kw["n_corridor"]
    dirs = list(seed_dirs) + [phase_dir]

    # First ensure every family has a valid bracket covering f_lm_30 = 0.35
    # Also run any explicit extra_gammas (e.g. R_fix -4.1..-4.4)
    if extra_gammas:
        init_tasks = []
        for fam, glist in extra_gammas.items():
            for g in glist:
                cid = f"{prefix}{fam}_{g_tag(g)}"
                cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=g, tag="bisect", **FAMILIES[fam], **grid_kw)
                init_tasks.append((cfg, os.path.join(phase_dir, f"{cid}.json"), None))
        if init_tasks:
            print(f"=== {phase_name}: running {len(init_tasks)} explicit seed/bisect runs ===", flush=True)
            run_batch(init_tasks, phase_dir, workers)

    for round_idx in range(10):
        tasks = []
        for fam in families:
            pts = load_family_curve(fam, dirs, n_corr)
            br = find_bracket(pts, 0.35)
            if br is None:
                # Expand downward or upward
                if not pts:
                    gs = [-2.0, -3.0, -4.0]
                elif pts[0][1] >= 0.35:
                    gs = [round(pts[0][0] - 0.25, 4)]
                elif pts[-1][1] < 0.35:
                    gs = [round(pts[-1][0] + 0.25, 4)]
                else:
                    continue
                for g in gs:
                    cid = f"{prefix}{fam}_{g_tag(g)}"
                    cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=g, tag="bisect", **FAMILIES[fam], **grid_kw)
                    tasks.append((cfg, os.path.join(phase_dir, f"{cid}.json"), None))
            else:
                g0, f0, g1, f1 = br
                width = g1 - g0
                if width > target_width + 1e-6:
                    gm = round(0.5 * (g0 + g1), 4)
                    cid = f"{prefix}{fam}_{g_tag(gm)}"
                    cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=gm, tag="bisect", **FAMILIES[fam], **grid_kw)
                    tasks.append((cfg, os.path.join(phase_dir, f"{cid}.json"), None))
        if not tasks:
            break
        print(f"=== {phase_name} bisection round {round_idx+1} ({len(tasks)} runs) ===", flush=True)
        run_batch(tasks, phase_dir, workers)

    # Report final brackets
    print(f"=== {phase_name} final brackets (n_corr={n_corr}) ===", flush=True)
    for fam in families:
        pts = load_family_curve(fam, dirs, n_corr)
        br = find_bracket(pts, 0.35)
        if br:
            g0, f0, g1, f1 = br
            gc = g0 + (0.35 - f0) / max(1e-9, f1 - f0) * (g1 - g0)
            print(f"  {fam:8s}: bracket=[{g0:.4f}, {g1:.4f}] (w={g1-g0:.4f}) "
                  f"f=[{f0:.3f}, {f1:.3f}] g_crit_lin={gc:.4f}", flush=True)
        else:
            print(f"  {fam:8s}: NO BRACKET! pts={pts}", flush=True)
    write_summary_csv(phase_dir)


def run_p1b_bisect(workers: int):
    # Base 121x57 bisection to <= 0.10 MPa/K + explicit R_fix at -4.1..-4.4 (Reviewer Point 1)
    grid_kw = dict(n_corridor=121, n_outer=60, nz=57, mpx=3, mpz=3)
    extra = {"R_fix": [-4.1, -4.2, -4.3, -4.4, -4.5]}
    run_bisect_phase(
        "p1b_bisect", list(FAMILIES.keys()), grid_kw,
        target_width=0.10, workers=workers,
        seed_dirs=[os.path.join(DATA_ROOT, "p1_main")],
        prefix="", extra_gammas=extra,
    )


def run_p5_conv(workers: int, include_finest: bool = True):
    phase_dir = os.path.join(DATA_ROOT, "p5_conv")
    snap_dir = os.path.join(phase_dir, "snaps")
    tasks = []
    # Reference convergence gamma = -2.5 MPa/K (where G_free is S and G_pin/R_pin/R_fix are P!)
    # Plus also include gamma = -2.0 MPa/K on all 4 grids for direct comparison with original Table 5.1!
    grids = [
        ("coarse", dict(n_corridor=91,  n_outer=45,  nz=45, mpx=3, mpz=3)),
        ("base",   dict(n_corridor=121, n_outer=60,  nz=57, mpx=3, mpz=3)),
        ("fine",   dict(n_corridor=161, n_outer=80,  nz=73, mpx=4, mpz=4)),
    ]
    if include_finest:
        grids.append(("finest", dict(n_corridor=201, n_outer=100, nz=89, mpx=4, mpz=4)))

    # 4-level grid convergence at gamma = -2.5 MPa/K (primary mode-split reference: G_free=S, G_pin/R_pin/R_fix=P)
    # and gamma = -2.0 MPa/K (R_free, R_fix, G_free, G_pin)
    for gname, gkw in grids:
        for fam in ("R_free", "R_pin", "R_fix", "G_free", "G_pin"):
            cid = f"grid_{gname}_{fam}_gm2p5"
            cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=-2.5, tag=f"grid_{gname}", **FAMILIES[fam], **gkw)
            spath = os.path.join(snap_dir, f"{cid}.npz") if gname == "fine" else None
            tasks.append((cfg, os.path.join(phase_dir, f"{cid}.json"), spath))
        if gname != "finest":
            for fam in ("R_free", "R_fix", "G_free", "G_pin"):
                cid = f"grid_{gname}_{fam}_gm2p0"
                cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=-2.0, tag=f"grid_{gname}", **FAMILIES[fam], **gkw)
                tasks.append((cfg, os.path.join(phase_dir, f"{cid}.json"), None))

    # Temporal convergence (base 121x57 at gamma=-2.5 MPa/K: R_free & G_free)
    for dt_max, cfl, dtag in [(0.50, 0.50, "0p5"), (0.25, 0.35, "0p25"),
                              (0.125, 0.25, "0p125"), (0.0625, 0.15, "0p0625")]:
        for fam in ("R_free", "G_free"):
            cid = f"dt_{dtag}_{fam}"
            cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=-2.5, dt_max_myr=dt_max, cfl=cfl,
                                tag="dt", **FAMILIES[fam])
            tasks.append((cfg, os.path.join(phase_dir, f"{cid}.json"), None))

    print(f"=== Running p5_conv ({len(tasks)} runs, include_finest={include_finest}) ===", flush=True)
    run_batch(tasks, phase_dir, workers)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["p1_main", "p1b_bisect", "p5_conv_nofinest", "p5_conv", "all_base"])
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    if args.phase == "p1_main":
        run_p1_main(args.workers)
    elif args.phase == "p1b_bisect":
        run_p1b_bisect(args.workers)
    elif args.phase == "p5_conv_nofinest":
        run_p5_conv(args.workers, include_finest=False)
    elif args.phase == "p5_conv":
        run_p5_conv(args.workers, include_finest=True)
    elif args.phase == "all_base":
        run_p1_main(args.workers)
        run_p1b_bisect(args.workers)
        run_p5_conv(args.workers, include_finest=False)


if __name__ == "__main__":
    main()
