"""Diagnostic test of Bennett-Chandler reactive-flux transmission kappa_BC(t) comparing:
  (A) Original unprojected umbrella-window initialization (stage3_anharmonic.py)
  (B) Stiff restraint + exact on-surface projection s(0) = s_sad_pmf
  (C) Stiff restraint + exact on-surface projection s(0) = s_sad_hint (T=0 saddle plane)

Demonstrates both that unprojected initialization biases kappa(0^+) < 1 and that,
even with exact on-surface projection, 1D linear dividing surfaces collapse to
kappa_BC ~ 0 on intermediate/high barriers at T = 0.50 (while remaining clean at T = 0.30).
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from polyipl import PolyIPL
import stage3_anharmonic as s3

DATA_DIR = os.path.join(_DIR, "data")


def _run_one(job):
    tag, exc_idx, T_meas, s_sad_pmf, r_cage, R_active, n_traj = job
    ex = s3.load_excitation(tag, exc_idx)
    N = ex["N"]
    s = PolyIPL(N=N, rho=0.58, seed=99900 + exc_idx + int(round(T_meas * 1000)))
    s.set_sigma(ex["sigma"])
    r_start = ex["r_start"]
    r_sad = ex["r_sad"]
    v0 = ex["v0"].copy()
    v0 -= np.mean(v0, axis=0, keepdims=True)
    v0 /= np.linalg.norm(v0)
    chord = s.mic(r_sad - r_start)
    chord -= np.mean(chord, axis=0, keepdims=True)
    if np.sum(v0 * chord) < 0:
        v0 = -v0
    s_sad_hint = float(np.sum(chord * v0))
    path_disp = np.array([
        s.mic(m - r_start) - np.mean(s.mic(m - r_start), axis=0, keepdims=True)
        for m in ex["imgs"]
    ])
    dr_max_p = np.max(np.linalg.norm(path_disp, axis=2), axis=0)
    d_core = np.linalg.norm(s.mic(r_start - r_start[ex["icore"]]), axis=1)
    active_mask = (d_core < R_active) | (dr_max_p > 0.08)
    spec_mask = (~active_mask).astype(np.int32)

    ks_orig = max(T_meas / (0.85 * (1.60 * s_sad_hint / 21.0)) ** 2, 1.8 * abs(ex["lam0_sad"]))
    modes = {}
    for mode_name, s_tgt, k_s_use, do_proj in [
        ("unproj_orig_ks_at_pmf", s_sad_pmf, ks_orig, False),
        ("stiff_proj_at_pmf", s_sad_pmf, 2000.0, True),
        ("stiff_proj_at_hint", s_sad_hint, 2000.0, True),
    ]:
        s.set_pos(r_sad + (s_tgt - s_sad_hint) * v0)
        s.run_umbrella_md(
            400, 100, 100, 0.01, T_meas, 0.5,
            mode=0, r_ref=r_start, s0=float(s_tgt), k_s=float(k_s_use),
            t_hat=v0, spec_mask=spec_mask, r_cage=r_cage, k_cage=50.0, reset_vel=1
        )
        s0_vals, sdots, s_trajs = [], [], []
        for _ in range(n_traj):
            s.run_umbrella_md(
                100, 50, 50, 0.01, T_meas, 0.5,
                mode=0, r_ref=r_start, s0=float(s_tgt), k_s=float(k_s_use),
                t_hat=v0, spec_mask=spec_mask, r_cage=r_cage, k_cage=50.0, reset_vel=0
            )
            snap = s.get_pos()
            s_cur = float(np.sum(s.mic(snap - r_start) * v0))
            if do_proj:
                s.set_pos(snap + (s_tgt - s_cur) * v0)
                s_cur = s_tgt
            s0_vals.append(s_cur)
            sdot0, st = s.run_bc_traj(400, 10, 0.01, T_meas, 0.5, r_start, v0)
            sdots.append(sdot0)
            s_trajs.append(st)
            s.set_pos(snap)
        s0_vals = np.array(s0_vals)
        sdots = np.array(sdots)
        s_trajs = np.array(s_trajs)
        den = float(np.sum(sdots[sdots > 0]))
        theta = (s_trajs > s_tgt).astype(np.float64)
        k_t = (sdots[:, None] * theta).sum(axis=0) / max(1e-12, den)
        rng = np.random.default_rng(7)
        boot = []
        for _ in range(1000):
            idx = rng.integers(0, n_traj, n_traj)
            sd_b = sdots[idx]
            den_b = float(np.sum(sd_b[sd_b > 0]))
            kt_b = (sd_b[:, None] * theta[idx]).sum(axis=0) / max(1e-12, den_b)
            boot.append(float(np.mean(kt_b[14:])))
        modes[mode_name] = {
            "s_target": float(s_tgt),
            "k_s": float(k_s_use),
            "projected": bool(do_proj),
            "s0_offset_mean": float(np.mean(s0_vals) - s_tgt),
            "s0_offset_std": float(np.std(s0_vals)),
            "k_0p1": float(k_t[0]),
            "k_0p5": float(k_t[4]),
            "k_1p5": float(k_t[14]),
            "k_4p0": float(k_t[-1]),
            "kappa_plateau": float(np.mean(k_t[14:])),
            "kappa_boot_se": float(np.std(boot, ddof=1)),
            "frac_gt_target_end": float(np.mean(theta[:, -1])),
        }
    return {
        "tag": tag, "eid": int(ex["eid"]), "T_meas": float(T_meas),
        "dE_f": float(ex["dE_f"]), "s_sad_hint": s_sad_hint, "s_sad_pmf": float(s_sad_pmf),
        "n_traj": int(n_traj), "modes": modes,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_traj", type=int, default=150)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", type=str, default="bc_diagnostic_N500.json")
    args = ap.parse_args()

    anh = json.load(open(os.path.join(DATA_DIR, "anh_N500_cv0_clean.json")))
    pmf_map = {}
    for r in anh:
        if r["cv_mode"] == 0 and abs(r["T_meas"] - r["T_par"]) < 1e-4 and abs(r["R_active"] - 4.5) < 1e-4:
            if abs(r["T_meas"] - 0.50) < 1e-4 and abs(r["r_cage"] - 0.80) > 1e-4:
                continue
            if abs(r["T_meas"] - 0.30) < 1e-4 and abs(r["r_cage"] - 0.65) > 1e-4:
                continue
            k = (r["tag"], r["eid"])
            if k not in pmf_map:
                pmf_map[k] = r["s_sad_pmf"]

    jobs = [
        ("N500_T0.50_s0", 17, 0.50, pmf_map[("N500_T0.50_s0", 17)], 0.80, 4.5, args.n_traj),
        ("N500_T0.50_s0", 3,  0.50, pmf_map[("N500_T0.50_s0", 3)],  0.80, 4.5, args.n_traj),
        ("N500_T0.50_s1", 12, 0.50, pmf_map[("N500_T0.50_s1", 12)], 0.80, 4.5, args.n_traj),
        ("N500_T0.50_s0", 4,  0.50, pmf_map[("N500_T0.50_s0", 4)],  0.80, 4.5, args.n_traj),
        ("N500_T0.50_s0", 31, 0.50, pmf_map[("N500_T0.50_s0", 31)], 0.80, 4.5, args.n_traj),
        ("N500_T0.30_s1", 4,  0.30, pmf_map[("N500_T0.30_s1", 4)],  0.65, 4.5, args.n_traj),
        ("N500_T0.30_s0", 29, 0.30, pmf_map[("N500_T0.30_s0", 29)], 0.65, 4.5, args.n_traj),
        ("N500_T0.30_s2", 33, 0.30, pmf_map[("N500_T0.30_s2", 33)], 0.65, 4.5, args.n_traj),
    ]
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(_run_one, jobs):
            results.append(r)
            m_a = r["modes"]["unproj_orig_ks_at_pmf"]
            m_b = r["modes"]["stiff_proj_at_pmf"]
            m_c = r["modes"]["stiff_proj_at_hint"]
            print(f"{r['tag']} e={r['eid']:2d} (dE={r['dE_f']:5.2f}, T={r['T_meas']:.2f}): "
                  f"unproj={m_a['kappa_plateau']:+.3f}±{m_a['kappa_boot_se']:.3f} | "
                  f"proj@pmf={m_b['kappa_plateau']:+.3f}±{m_b['kappa_boot_se']:.3f} | "
                  f"proj@hint={m_c['kappa_plateau']:+.3f}±{m_c['kappa_boot_se']:.3f}", flush=True)
    out_path = os.path.join(DATA_DIR, args.out)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
