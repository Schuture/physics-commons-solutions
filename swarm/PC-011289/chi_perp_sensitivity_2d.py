#!/usr/bin/env python3
"""Perpendicular thermal diffusivity (chi_perp/nu) & fine-beta_c sensitivity suite for PC-011289.

Imports the exact 2D single-helicity reduced two-fluid MHD solver from helicity_2d_twofluid.py
and maps how the P_m = 10 regimes depend on chi_perp/nu (chi_perp_fac) across:
  1. H = 1500, P_m = 10: chi_perp/nu in {0.10, 0.15, 0.20, 0.40, 1.00, 2.00} and
     beta_c in {0.000, 0.003, 0.008, 0.016, 0.028} (plus t_end = 4800 verification and e-2F checks).
  2. H = 1500, P_m = 10, chi_perp/nu = 0.40: fine beta_c in {0.001, 0.002, 0.005} around the
     low-beta_c two-fluid sawtooth window.
  3. Cross-Hartmann scaling at H = 500 (t_end = 2000) and H = 3000 (t_end = 3000, 6000) for
     chi_perp/nu in {0.10, 0.20, 1.00} at beta_c in {0.003, 0.016}, demonstrating collapse with
     absolute chi_perp = (chi_perp/nu)*sqrt(P_m)/H.
  4. Grid & timestep convergence (N_r = 40, M = 7, N_alpha = 32, dt = 0.025/0.05) for the
     chi_perp/nu = 0.10, 0.20, 1.00 regimes at H = 1500, P_m = 10.

Outputs CSV, JSON, and NPZ traces into results/.
"""
import csv
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

import helicity_2d_twofluid as h2

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

MODEL_DEFS = {
    "single_fluid":     (0.0,   0.0,   0.0,  True),
    "electron_2F_Yu24": (0.025, 0.0,   0.06, True),
    "full_2F_FLR_GVon": (0.025, 0.025, 0.06, True),
}


def _worker(args):
    tag, kw = args
    return tag, h2.run_sim(**kw)


def summarize_slice(res, t_cut=None, q0_eq=0.76):
    """Evaluate classify_trajectory and Q4 Ohm's-law means on [0, t_cut] (or full trajectory)."""
    t_a = res["t"]
    if t_cut is not None:
        m = t_a <= t_cut + 1e-9
    else:
        m = np.ones_like(t_a, dtype=bool)
    ts, qs, es, ps = t_a[m], res["q0"][m], res["E1"][m], res["p0"][m]
    em, eh, ee = res["emf_mhd"][m], res["emf_hall"][m], res["emf_eta"][m]
    cls = h2.classify_trajectory(ts, qs, es, ps, q0_eq=q0_eq, blowup=res["blowup"])
    m_q4 = ts >= 0.75 * ts[-1]
    return {
        **cls,
        "t_end": float(ts[-1]),
        "emf_mhd_late": float(np.mean(em[m_q4])),
        "emf_hall_late": float(np.mean(eh[m_q4])),
        "emf_eta_late": float(np.mean(ee[m_q4])),
    }


def load_baseline_scan():
    """Load baseline chi_perp/nu = 0.40 rows from results/helical2d_scan.csv if present."""
    path = os.path.join(RES, "helical2d_scan.csv")
    if not os.path.isfile(path):
        return {}
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            key = (float(r["H"]), float(r["P_m"]), r["model"], float(r["beta_c"]))
            out[key] = {k: (r[k] if k in ("model", "state") else float(r[k])) for k in r}
            out[key]["n_cyc_h2"] = int(float(r["n_cyc_h2"]))
            out[key]["n_cyc_q4"] = int(float(r["n_cyc_q4"]))
    return out


def chi_perp_abs(H, P_m, cpf):
    eta = 1.0 / (H * np.sqrt(P_m))
    nu = np.sqrt(P_m) / H
    return float(cpf * max(nu, 2.0 * eta))


def main():
    t0 = time.time()
    print(f"=== CHI_PERP/NU SENSITIVITY SUITE (HAS_NUMBA={h2.HAS_NUMBA}) ===", flush=True)
    if h2.HAS_NUMBA:
        _ = h2.run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=1.0, H=1500.0, P_m=10.0, beta_c=0.016,
                       alpha_e=0.025, alpha_i=0.025, rho_s=0.06, gv_cancel=True)

    base_scan = load_baseline_scan()
    base = dict(N_r=28, M=5, N_alpha=24, dt=0.05, P_m=10.0, chi_par=0.5,
                q0_init=0.94, q0_eq=0.76, seed_amp=3e-3, sample_every=40)

    jobs = []

    # 1) H = 1500, P_m = 10 main chi_perp/nu scan
    # Run key cpf=0.10, 0.20, 1.00 cases to t_end = 4800 and extract both t=2400 and t=4800 slices!
    long4800_keys = {
        (0.10, "single_fluid",     0.003),
        (0.10, "single_fluid",     0.008),
        (0.10, "single_fluid",     0.016),
        (0.10, "single_fluid",     0.028),
        (0.10, "full_2F_FLR_GVon", 0.003),
        (0.10, "full_2F_FLR_GVon", 0.016),
        (0.10, "electron_2F_Yu24", 0.003),
        (0.20, "full_2F_FLR_GVon", 0.003),
        (1.00, "full_2F_FLR_GVon", 0.003),
    }

    for cpf in [0.10, 0.20, 1.00, 2.00]:
        for mname in ("single_fluid", "full_2F_FLR_GVon"):
            ae, ai, rs, gvc = MODEL_DEFS[mname]
            bcs = [0.000, 0.003, 0.008, 0.016, 0.028] if cpf in (0.10, 0.20, 1.00) else [0.003, 0.008, 0.016, 0.028]
            for bc in bcs:
                te = 4800.0 if (cpf, mname, bc) in long4800_keys else 2400.0
                dt_use = 0.025 if (cpf == 0.10 and mname == "full_2F_FLR_GVon" and bc == 0.000) else 0.05
                se_use = 80 if dt_use == 0.025 else 40
                jobs.append((("h1500", cpf, mname, bc, te, dt_use),
                             dict(base, H=1500.0, chi_perp_fac=cpf, beta_c=bc, t_end=te,
                                  dt=dt_use, sample_every=se_use,
                                  alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # Intermediate cpf=0.15 transition checks at H=1500
    for mname, bc in [("single_fluid", 0.016), ("full_2F_FLR_GVon", 0.003), ("full_2F_FLR_GVon", 0.016)]:
        ae, ai, rs, gvc = MODEL_DEFS[mname]
        jobs.append((("h1500", 0.15, mname, bc, 2400.0, 0.05),
                     dict(base, H=1500.0, chi_perp_fac=0.15, beta_c=bc, t_end=2400.0,
                          alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # Cold-ion electron_2F_Yu24 checks across cpf = 0.10, 0.20, 1.00
    for cpf in [0.10, 0.20, 1.00]:
        ae, ai, rs, gvc = MODEL_DEFS["electron_2F_Yu24"]
        for bc in [0.003, 0.016]:
            te = 4800.0 if (cpf, "electron_2F_Yu24", bc) in long4800_keys else 2400.0
            jobs.append((("e2f1500", cpf, "electron_2F_Yu24", bc, te, 0.05),
                         dict(base, H=1500.0, chi_perp_fac=cpf, beta_c=bc, t_end=te,
                              alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # 2) Fine beta_c window at H=1500, P_m=10, cpf=0.40
    for mname in ("single_fluid", "full_2F_FLR_GVon"):
        ae, ai, rs, gvc = MODEL_DEFS[mname]
        for bc in [0.001, 0.002, 0.005]:
            jobs.append((("win1500", 0.40, mname, bc, 2400.0, 0.05),
                         dict(base, H=1500.0, chi_perp_fac=0.40, beta_c=bc, t_end=2400.0,
                              alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # 3) Multi-H checks at H=500 (t=2000) and H=3000 (t=3000; 6000 for key low-chi_perp runs)
    h3000_long = {
        (0.10, "single_fluid", 0.016),
        (0.20, "single_fluid", 0.016),
        (0.20, "full_2F_FLR_GVon", 0.003),
    }
    for Hv, te_def in [(500.0, 2000.0), (3000.0, 3000.0)]:
        for cpf in [0.10, 0.20, 1.00]:
            for mname in ("single_fluid", "full_2F_FLR_GVon"):
                ae, ai, rs, gvc = MODEL_DEFS[mname]
                for bc in [0.003, 0.016]:
                    te = 6000.0 if (Hv == 3000.0 and (cpf, mname, bc) in h3000_long) else te_def
                    jobs.append((("multiH", Hv, cpf, mname, bc, te),
                                 dict(base, H=Hv, chi_perp_fac=cpf, beta_c=bc, t_end=te,
                                      alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    # 4) Grid & timestep convergence checks for chi_perp/nu = 0.10, 0.20, 1.00 at H=1500, P_m=10
    conv_specs = [
        ("SF_bc016_cpf010_Nr40_dt025", "single_fluid",     0.10, 0.016, 40, 7, 32, 0.025, 2400.0, 80),
        ("2F_bc016_cpf010_Nr40_dt025", "full_2F_FLR_GVon", 0.10, 0.016, 40, 7, 32, 0.025, 2400.0, 80),
        ("2F_bc003_cpf010_Nr40_dt025", "full_2F_FLR_GVon", 0.10, 0.003, 40, 7, 32, 0.025, 2400.0, 80),
        ("2F_bc003_cpf020_Nr40_dt050", "full_2F_FLR_GVon", 0.20, 0.003, 40, 7, 32, 0.050, 2400.0, 40),
        ("2F_bc003_cpf100_Nr40_dt050", "full_2F_FLR_GVon", 1.00, 0.003, 40, 7, 32, 0.050, 2400.0, 40),
    ]
    for lbl, mname, cpf, bc, nr, m_max, na, dt_c, te, se in conv_specs:
        ae, ai, rs, gvc = MODEL_DEFS[mname]
        jobs.append((("conv", lbl, mname, cpf, bc, nr, m_max, dt_c, te),
                     dict(base, H=1500.0, chi_perp_fac=cpf, beta_c=bc, N_r=nr, M=m_max, N_alpha=na,
                          dt=dt_c, t_end=te, sample_every=se,
                          alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    print(f"Running {len(jobs)} simulations on 2 workers...", flush=True)
    res_map = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for tag, res in ex.map(_worker, jobs):
            res_map[tag] = res
            print(f"  done {tag}: {res['state']:8s} q0={res['q0_mean']:.4f}±{res['q0_std']:.4f} "
                  f"(dQ={res['q0_drift']:+.4f}) cyc={res['n_cyc_h2']}/{res['n_cyc_q4']} "
                  f"dq={res['dq_cyc_last']:.4f} dp={res['dp_cyc_last']:.4f}", flush=True)

    # ------------------------------------------------------------------
    # Assemble CSV 1: helical2d_chi_scan.csv (H=1500, P_m=10 across cpf)
    # ------------------------------------------------------------------
    def make_row(H, cpf, mname, bc, dt_v, s):
        return {
            "H": H, "P_m": 10.0, "chi_perp_fac": cpf, "chi_perp": chi_perp_abs(H, 10.0, cpf),
            "chi_perp_over_eta": 10.0 * cpf, "model": mname, "beta_c": bc, "dt": dt_v,
            "t_end": s["t_end"], "state": s["state"], "F_fp": s["F_fp"],
            "q0_q3": s["q0_q3"], "q0_mean": s["q0_mean"], "q0_drift": s["q0_drift"],
            "q0_std": s["q0_std"], "q0_min": s["q0_min"], "q0_max": s["q0_max"], "q0_end": s["q0_end"],
            "p0_amp": s["p0_amp"], "E1_end": s["E1_end"],
            "n_cyc_h2": s["n_cyc_h2"], "n_cyc_q4": s["n_cyc_q4"],
            "dq_cyc_last": s["dq_cyc_last"], "dp_cyc_last": s["dp_cyc_last"],
            "emf_mhd_late": s["emf_mhd_late"], "emf_hall_late": s["emf_hall_late"],
            "emf_eta_late": s["emf_eta_late"],
        }

    chi_rows = []
    saved_traces = {}
    for tag, res in res_map.items():
        if tag[0] in ("h1500", "e2f1500"):
            _, cpf, mname, bc, te, dt_v = tag
            if te > 2400.0:
                s24 = summarize_slice(res, t_cut=2400.0)
                chi_rows.append(make_row(1500.0, cpf, mname, bc, dt_v, s24))
            s_full = summarize_slice(res, t_cut=None)
            chi_rows.append(make_row(1500.0, cpf, mname, bc, dt_v, s_full))
            if (cpf in (0.10, 0.20, 1.00) and bc in (0.003, 0.016)) or (cpf == 0.10 and bc == 0.028 and mname == "single_fluid"):
                saved_traces[f"{mname}_cpf{cpf:.2f}_bc{bc:.3f}"] = res
    # Append baseline cpf=0.40 rows from helical2d_scan.csv for unified table
    for mname in ("single_fluid", "electron_2F_Yu24", "full_2F_FLR_GVon"):
        for bc in [0.000, 0.003, 0.008, 0.016, 0.028]:
            key = (1500.0, 10.0, mname, bc)
            if key in base_scan:
                chi_rows.append(make_row(1500.0, 0.40, mname, bc, 0.05, base_scan[key]))
    chi_rows.sort(key=lambda r: (r["model"], r["chi_perp_fac"], r["beta_c"], r["t_end"]))

    # ------------------------------------------------------------------
    # Assemble CSV 2: helical2d_chi_beta_window.csv (H=1500, cpf=0.40)
    # ------------------------------------------------------------------
    win_rows = []
    for mname in ("single_fluid", "full_2F_FLR_GVon"):
        for bc in [0.000, 0.001, 0.002, 0.003, 0.005, 0.008, 0.016, 0.028]:
            t_key = ("win1500", 0.40, mname, bc, 2400.0, 0.05)
            if t_key in res_map:
                s = summarize_slice(res_map[t_key], t_cut=None)
                win_rows.append(make_row(1500.0, 0.40, mname, bc, 0.05, s))
                saved_traces[f"win_{mname}_bc{bc:.3f}"] = res_map[t_key]
            elif (1500.0, 10.0, mname, bc) in base_scan:
                win_rows.append(make_row(1500.0, 0.40, mname, bc, 0.05, base_scan[(1500.0, 10.0, mname, bc)]))

    # ------------------------------------------------------------------
    # Assemble CSV 3: helical2d_chi_multiH.csv (H=500, 1500, 3000)
    # ------------------------------------------------------------------
    mh_rows = []
    for tag, res in res_map.items():
        if tag[0] == "multiH":
            _, Hv, cpf, mname, bc, te = tag
            if Hv == 3000.0 and te > 3000.0:
                mh_rows.append(make_row(Hv, cpf, mname, bc, 0.05, summarize_slice(res, t_cut=3000.0)))
            mh_rows.append(make_row(Hv, cpf, mname, bc, 0.05, summarize_slice(res, t_cut=None)))
            if Hv == 3000.0 and ((cpf == 0.20 and bc in (0.003, 0.016)) or (cpf == 0.10 and bc == 0.016 and mname == "single_fluid")):
                saved_traces[f"H3000_{mname}_cpf{cpf:.2f}_bc{bc:.3f}"] = res
    # Add H=1500 rows for cpf in {0.10, 0.20, 0.40, 1.00}, bc in {0.003, 0.016}
    for r in chi_rows:
        if r["model"] in ("single_fluid", "full_2F_FLR_GVon") and r["chi_perp_fac"] in (0.10, 0.20, 0.40, 1.00) and r["beta_c"] in (0.003, 0.016):
            mh_rows.append(r)
    # Add baseline cpf=0.40 for H=500 and H=3000
    for Hv in (500.0, 3000.0):
        for mname in ("single_fluid", "full_2F_FLR_GVon"):
            for bc in (0.003, 0.016):
                key = (Hv, 10.0, mname, bc)
                if key in base_scan:
                    mh_rows.append(make_row(Hv, 0.40, mname, bc, 0.05, base_scan[key]))
    mh_rows.sort(key=lambda r: (r["H"], r["chi_perp_fac"], r["model"], r["beta_c"], r["t_end"]))

    # ------------------------------------------------------------------
    # Assemble CSV 4: helical2d_chi_conv.csv
    # ------------------------------------------------------------------
    conv_rows = []
    def add_conv(mname, cpf, bc, nr, m_max, dt_c, s):
        conv_rows.append({
            "model": mname, "P_m": 10.0, "chi_perp_fac": cpf, "beta_c": bc,
            "N_r": nr, "M": m_max, "dt": dt_c, "t_end": s["t_end"],
            "state": s["state"], "F_fp": s["F_fp"], "q0_mean": s["q0_mean"],
            "q0_std": s["q0_std"], "q0_drift": s["q0_drift"], "E1_end": s["E1_end"],
            "n_cyc_h2": s["n_cyc_h2"], "n_cyc_q4": s["n_cyc_q4"],
            "dq_cyc_last": s["dq_cyc_last"], "dp_cyc_last": s["dp_cyc_last"],
        })

    # Base (28,5,dt=0.05) at t=2400 and t=4800 paired with (40,7) checks
    pairs = [
        ("single_fluid",     0.10, 0.016, "SF_bc016_cpf010_Nr40_dt025", 0.025),
        ("full_2F_FLR_GVon", 0.10, 0.016, "2F_bc016_cpf010_Nr40_dt025", 0.025),
        ("full_2F_FLR_GVon", 0.10, 0.003, "2F_bc003_cpf010_Nr40_dt025", 0.025),
        ("full_2F_FLR_GVon", 0.20, 0.003, "2F_bc003_cpf020_Nr40_dt050", 0.050),
        ("full_2F_FLR_GVon", 1.00, 0.003, "2F_bc003_cpf100_Nr40_dt050", 0.050),
    ]
    for mname, cpf, bc, clbl, dt_hi in pairs:
        r_base = res_map[("h1500", cpf, mname, bc, 4800.0, 0.05)]
        add_conv(mname, cpf, bc, 28, 5, 0.050, summarize_slice(r_base, t_cut=2400.0))
        add_conv(mname, cpf, bc, 28, 5, 0.050, summarize_slice(r_base, t_cut=4800.0))
        r_hi = res_map[("conv", clbl, mname, cpf, bc, 40, 7, dt_hi, 2400.0)]
        add_conv(mname, cpf, bc, 40, 7, dt_hi, summarize_slice(r_hi, t_cut=None))

    def save_csv(path, rows):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    save_csv(os.path.join(RES, "helical2d_chi_scan.csv"), chi_rows)
    save_csv(os.path.join(RES, "helical2d_chi_beta_window.csv"), win_rows)
    save_csv(os.path.join(RES, "helical2d_chi_multiH.csv"), mh_rows)
    save_csv(os.path.join(RES, "helical2d_chi_conv.csv"), conv_rows)
    np.savez(os.path.join(RES, "helical2d_chi_traces.npz"),
             **{f"{k}_{sub}": v[sub] for k, v in saved_traces.items()
                for sub in ("t", "q0", "E1", "p0", "emf_mhd", "emf_hall", "emf_eta")})
    with open(os.path.join(RES, "helical2d_chi_summary.json"), "w") as f:
        json.dump({
            "runtime_s": float(time.time() - t0),
            "n_jobs": len(jobs),
            "conv": conv_rows,
            "beta_window_H1500_cpf040": win_rows,
        }, f, indent=2)

    print(f"\nDONE chi_perp/nu sensitivity suite in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()
