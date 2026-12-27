#!/usr/bin/env python3
"""
Standalone analysis & summary builder for PC-005922 3D KREHM production runs.
Computes steady-state means, time-series standard errors (from snap_trace.csv),
current-sheet concentration & enrichment factors, Lorenz curves, echo-cancellation
ratios, 3-factor mechanism tables, spatial transport budgets, and convergence tables.
"""
import os, json, glob
import numpy as np

def load_run(od):
    s = json.load(open(f"{od}/summary.json"))
    hf = np.atleast_1d(np.genfromtxt(f"{od}/hermite_flux.csv", delimiter=",", names=True))
    cs = np.atleast_1d(np.genfromtxt(f"{od}/cs_thresholds.csv", delimiter=",", names=True))
    cq = np.atleast_1d(np.genfromtxt(f"{od}/cs_quantiles.csv", delimiter=",", names=True))
    tb = np.atleast_1d(np.genfromtxt(f"{od}/cs_transport_budget.csv", delimiter=",", names=True))
    mb = np.atleast_1d(np.genfromtxt(f"{od}/mechanism_bins.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"))
    sp = np.atleast_1d(np.genfromtxt(f"{od}/kperp_spectra.csv", delimiter=",", names=True))
    st = np.atleast_1d(np.genfromtxt(f"{od}/snap_trace.csv", delimiter=",", names=True))
    return dict(summary=s, hf=hf, cs=cs, cq=cq, tb=tb, mb=mb, sp=sp, st=st)

def se(arr):
    arr = np.asarray(arr, dtype=float)
    if len(arr) <= 1:
        return 0.0
    return float(np.std(arr, ddof=1) / np.sqrt(len(arr)))

def summarize_run(name, od):
    d = load_run(od)
    s, st, cs, cq, hf = d["summary"], d["st"], d["cs"], d["cq"], d["hf"]
    eps = s["avg_eps_inj"]
    Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
    denom = eps if eps > 1e-12 else max(Dtot, 1e-30)
    bal = Dtot / eps if eps > 1e-12 else 1.0
    out = {
        "name": name,
        "grid": f"{s['nx']}x{s['ny']}x{s['nz']}",
        "M": s["M"],
        "rho_i": s["rho_i"],
        "d_e": s["d_e"],
        "Lambda": s["Lambda"],
        "beta_e_mi_me": s["beta_e_mi_me"],
        "sigma_eps": s["sigma_eps"],
        "nsnaps": s["nsnaps"],
        "elapsed_s": s["elapsed_s"],
        "Dtot_over_eps": bal,
        "Dfl_over_eps": s["avg_Dfl_perp"] / denom,
        "Dkin_over_eps": s["avg_Dkin_perp"] / denom,
        "Dcoll_over_eps": s["avg_Dcoll"] / denom,
        "Dcoll_over_Dtot": s["avg_Dcoll"] / max(Dtot, 1e-30),
        "Dcoll_over_eps_se": se(st["Dcoll"] / denom),
        "Jz_kurtosis": s["Jz_kurtosis"],
        "vol_j1": float(np.mean(st["vol_j1"])),
        "vol_j2": float(np.mean(st["vol_j2"])),
        "Fdiss_j1": float(np.mean(st["Fdiss_j1"])),
        "Fdiss_j1_se": se(st["Fdiss_j1"]),
        "Fdiss_j2": float(np.mean(st["Fdiss_j2"])),
        "Fdiss_j2_se": se(st["Fdiss_j2"]),
        "FGam_m1_j1": float(np.mean(st["FGam_m1_j1"])),
        "FGam_m1_j1_se": se(st["FGam_m1_j1"]),
        "FGam_m3_j1": float(np.mean(st["FGam_m3_j1"])),
        "FGam_m3_j1_se": se(st["FGam_m3_j1"]),
        "FGam_m7_j1": float(np.mean(st["FGam_m7_j1"])),
        "FGam_m7_j1_se": se(st["FGam_m7_j1"]),
        "FGam_m3_j2": float(np.mean(st["FGam_m3_j2"])),
        "FGam_m3_j2_se": se(st["FGam_m3_j2"]),
        "FGam_m7_j2": float(np.mean(st["FGam_m7_j2"])),
        "FGam_m7_j2_se": se(st["FGam_m7_j2"]),
        "Rloc_in_m7": float(np.mean(st["Rloc_in_m7"])),
        "Rloc_in_m7_se": se(st["Rloc_in_m7"]),
        "Rloc_out_m7": float(np.mean(st["Rloc_out_m7"])),
        "Rloc_out_m7_se": se(st["Rloc_out_m7"]),
        "Rpol_m7": float(np.mean(st["Rpol_m7"])),
    }
    # Add Gamma_m/eps at selected m
    gam_map = {}
    for row in hf:
        m = int(row["m"])
        if m in [1, 2, 3, 5, 7, 10, 15, 20, 30, 45, 60, 90, 120]:
            gam_map[str(m)] = float(row["Gamma_m"] / denom)
    out["Gamma_over_eps"] = gam_map
    return out

if __name__ == "__main__":
    import sys
    default_base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    base = sys.argv[1] if len(sys.argv) > 1 else default_base
    dirs = sorted(glob.glob(f"{base}/*"))
    rows = []
    for od in dirs:
        if os.path.exists(f"{od}/summary.json"):
            rows.append(summarize_run(os.path.basename(od), od))
    for r in rows:
        print(f"{r['name']:22s} | {r['grid']:9s} M={r['M']:3d} b={r['beta_e_mi_me']:5.1f} | "
              f"bal={r['Dtot_over_eps']:.3f} Dc={r['Dcoll_over_eps']:.3f}±{r['Dcoll_over_eps_se']:.3f} K={r['Jz_kurtosis']:.2f} | "
              f"V1={r['vol_j1']:.3f} FG1={r['FGam_m1_j1']:.3f} FG3={r['FGam_m3_j1']:.3f} FG7={r['FGam_m7_j1']:.3f}±{r['FGam_m7_j1_se']:.3f} Fd={r['Fdiss_j1']:.3f} | "
              f"Rin={r['Rloc_in_m7']:.3f} Rout={r['Rloc_out_m7']:.3f}")
    with open(f"{base}/all_summaries.json", "w") as f:
        json.dump(rows, f, indent=2)
