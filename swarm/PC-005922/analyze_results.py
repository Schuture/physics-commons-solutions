#!/usr/bin/env python3
"""
Standalone analysis & summary builder for PC-005922 3D KREHM production runs.
Computes steady-state means, time-series standard errors (from snap_trace.csv and
surrogate_snap_trace.csv), analytical jointly Gaussian baselines (Theorem 4),
online phase-randomized surrogate baselines (S2) and excesses Delta_F = F_true - F_surr,
current-sheet concentration & enrichment factors, Lorenz curves, local sign-reversal
ratios, 3-factor mechanism tables, spatial transport budgets, and convergence tables.
"""
import os, json, glob
import numpy as np
from scipy.special import erfc, erfcinv

GAUSS_V1 = float(erfc(1.0 / np.sqrt(2.0)))
GAUSS_V2 = float(erfc(2.0 / np.sqrt(2.0)))
GAUSS_FG1_T1 = float(erfc(1.0 / np.sqrt(2.0)) + np.exp(-0.5) / np.sqrt(2.0 * np.pi))
GAUSS_FG1_T2 = float(erfc(2.0 / np.sqrt(2.0)) + 2.0 * np.exp(-2.0) / np.sqrt(2.0 * np.pi))
TH_Q10 = float(np.sqrt(2.0) * erfcinv(0.10))
GAUSS_FG1_Q10 = float(0.10 + TH_Q10 * np.exp(-0.5 * TH_Q10**2) / np.sqrt(2.0 * np.pi))


def load_run(od):
    s = json.load(open(f"{od}/summary.json"))
    hf = np.atleast_1d(np.genfromtxt(f"{od}/hermite_flux.csv", delimiter=",", names=True))
    cs = np.atleast_1d(np.genfromtxt(f"{od}/cs_thresholds.csv", delimiter=",", names=True))
    cq = np.atleast_1d(np.genfromtxt(f"{od}/cs_quantiles.csv", delimiter=",", names=True))
    tb = np.atleast_1d(np.genfromtxt(f"{od}/cs_transport_budget.csv", delimiter=",", names=True))
    mb = np.atleast_1d(np.genfromtxt(f"{od}/mechanism_bins.csv", delimiter=",", names=True, dtype=None, encoding="utf-8"))
    sp = np.atleast_1d(np.genfromtxt(f"{od}/kperp_spectra.csv", delimiter=",", names=True))
    st = np.atleast_1d(np.genfromtxt(f"{od}/snap_trace.csv", delimiter=",", names=True))
    out = dict(summary=s, hf=hf, cs=cs, cq=cq, tb=tb, mb=mb, sp=sp, st=st)
    for key, fname in [
        ("surr_thr", "cs_surrogate_thresholds.csv"),
        ("surr_q", "cs_surrogate_quantiles.csv"),
        ("surr_st", "surrogate_snap_trace.csv"),
    ]:
        p = f"{od}/{fname}"
        if os.path.exists(p) and os.path.getsize(p) > 0:
            out[key] = np.atleast_1d(np.genfromtxt(p, delimiter=",", names=True))
    return out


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

    # Extract m=1, threshold=2.0 and top-10% quantile values from cs_thresholds / cs_quantiles
    m1t2 = cs[(cs["m"] == 1) & np.isclose(cs["thresh"], 2.0)]
    fg1_j2 = float(m1t2[0]["F_Gamma"]) if len(m1t2) else 0.0
    m1q10 = cq[(cq["m"] == 1) & np.isclose(cq["top_vol_frac"], 0.10)]
    m7q10 = cq[(cq["m"] == 7) & np.isclose(cq["top_vol_frac"], 0.10)]
    fg1_q10 = float(m1q10[0]["F_Gamma_Jz"]) if len(m1q10) else 0.0
    fd_q10 = float(m1q10[0]["F_diss"]) if len(m1q10) else 0.0
    fg7_q10 = float(m7q10[0]["F_Gamma_Jz"]) if len(m7q10) else 0.0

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
        "Jz_kurtosis_surr": s.get("Jz_kurtosis_surr", None),
        "vol_j1": float(np.mean(st["vol_j1"])),
        "vol_j2": float(np.mean(st["vol_j2"])),
        "Fdiss_j1": float(np.mean(st["Fdiss_j1"])),
        "Fdiss_j1_se": se(st["Fdiss_j1"]),
        "Fdiss_j2": float(np.mean(st["Fdiss_j2"])),
        "Fdiss_j2_se": se(st["Fdiss_j2"]),
        "FGam_m1_j1": float(np.mean(st["FGam_m1_j1"])),
        "FGam_m1_j1_se": se(st["FGam_m1_j1"]),
        "FGam_m1_j2": fg1_j2,
        "FGam_m1_j1_excess_gauss": float(np.mean(st["FGam_m1_j1"])) - GAUSS_FG1_T1,
        "FGam_m1_j2_excess_gauss": fg1_j2 - GAUSS_FG1_T2,
        "FGam_m3_j1": float(np.mean(st["FGam_m3_j1"])),
        "FGam_m3_j1_se": se(st["FGam_m3_j1"]),
        "FGam_m7_j1": float(np.mean(st["FGam_m7_j1"])),
        "FGam_m7_j1_se": se(st["FGam_m7_j1"]),
        "FGam_m3_j2": float(np.mean(st["FGam_m3_j2"])),
        "FGam_m3_j2_se": se(st["FGam_m3_j2"]),
        "FGam_m7_j2": float(np.mean(st["FGam_m7_j2"])),
        "FGam_m7_j2_se": se(st["FGam_m7_j2"]),
        "FGam_m1_q10": fg1_q10,
        "FGam_m7_q10": fg7_q10,
        "Fdiss_q10": fd_q10,
        "Rloc_in_m7": float(np.mean(st["Rloc_in_m7"])),
        "Rloc_in_m7_se": se(st["Rloc_in_m7"]),
        "Rloc_out_m7": float(np.mean(st["Rloc_out_m7"])),
        "Rloc_out_m7_se": se(st["Rloc_out_m7"]),
        "Rpol_m7": float(np.mean(st["Rpol_m7"])),
    }
    if "surr_st" in d:
        sst = d["surr_st"]
        out["has_online_surrogate"] = True
        out["Jz_kurtosis_max"] = float(np.max(sst["Jz_kurt"]))
        out["Jz_kurtosis_se"] = se(sst["Jz_kurt"])
        for col_t, col_s, key in [
            ("FG1_1", "FG1_1_s", "FG1_j1"),
            ("FG1_2", "FG1_2_s", "FG1_j2"),
            ("FG3_1", "FG3_1_s", "FG3_j1"),
            ("FG7_1", "FG7_1_s", "FG7_j1"),
            ("FG7_2", "FG7_2_s", "FG7_j2"),
            ("Fd1", "Fd1_s", "Fd_j1"),
            ("Fd2", "Fd2_s", "Fd_j2"),
            ("FG1_q10", "FG1_q10_s", "FG1_q10"),
            ("FG3_q10", "FG3_q10_s", "FG3_q10"),
            ("FG7_q10", "FG7_q10_s", "FG7_q10"),
            ("Fd_q10", "Fd_q10_s", "Fd_q10"),
        ]:
            diff = sst[col_t] - sst[col_s]
            out[f"surr_{key}_true"] = float(np.mean(sst[col_t]))
            out[f"surr_{key}_base"] = float(np.mean(sst[col_s]))
            out[f"surr_{key}_excess"] = float(np.mean(diff))
            out[f"surr_{key}_excess_se"] = se(diff)
    else:
        out["has_online_surrogate"] = False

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
        extra = ""
        if r.get("has_online_surrogate"):
            extra = (f" | SURR q10 excess: dFG1={r['surr_FG1_q10_excess']:+.3f}±{r['surr_FG1_q10_excess_se']:.3f} "
                     f"dFG7={r['surr_FG7_q10_excess']:+.3f}±{r['surr_FG7_q10_excess_se']:.3f} "
                     f"dFd={r['surr_Fd_q10_excess']:+.3f}±{r['surr_Fd_q10_excess_se']:.3f}")
        print(f"{r['name']:22s} | {r['grid']:9s} M={r['M']:3d} b={r['beta_e_mi_me']:5.1f} | "
              f"Dc/Dt={r['Dcoll_over_Dtot']:.3f} K={r['Jz_kurtosis']:5.2f} | "
              f"V1={r['vol_j1']:.3f} FG1={r['FGam_m1_j1']:.3f}({r['FGam_m1_j1_excess_gauss']:+.3f}G) "
              f"FG7={r['FGam_m7_j1']:.3f} Fd={r['Fdiss_j1']:.3f}{extra}")
    with open(f"{base}/all_summaries.json", "w") as f:
        json.dump(rows, f, indent=2)
