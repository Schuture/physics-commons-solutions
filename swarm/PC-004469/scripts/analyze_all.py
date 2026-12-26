#!/usr/bin/env python3
"""
Master quantitative analysis, statistical regression, independent raw-binary cross-check,
and publication-figure generator for PC-004469.
"""
import os, glob, json, math, struct
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
PLOTS = os.path.join(BASE, "plots")
os.makedirs(PLOTS, exist_ok=True)

def load_set(prefix):
    res = {}
    for suf in ["summary", "Sk", "radial", "vanhove", "IS"]:
        fn = f"{DATA}/{prefix}_{suf}.csv"
        if os.path.exists(fn):
            res[suf] = pd.read_csv(fn)
    return res

def row_at(df, T, tw=None, mask_id=0):
    sub = df[np.isclose(df["T"], T)]
    if tw is None:
        tw = sub["tw"].max()
    sub = sub[np.isclose(sub["tw"], tw) & (sub["mask_id"] == mask_id)]
    return sub.iloc[0] if len(sub) else None

def weighted_powerlaw(x, y, ye):
    """Weighted log-log fit ln y = a + b * ln x with exact propagated uncertainty on exponent b."""
    m = (x > 0) & (y > 0) & (ye > 0)
    lx = np.log(x[m])
    ly = np.log(y[m])
    sly = ye[m] / y[m]
    w = 1.0 / np.maximum(sly ** 2, 1e-12)
    W = np.sum(w); Wx = np.sum(w * lx); Wy = np.sum(w * ly)
    Wxx = np.sum(w * lx * lx); Wxy = np.sum(w * lx * ly)
    det = W * Wxx - Wx * Wx
    b = (W * Wxy - Wx * Wy) / det
    a = (Wxx * Wy - Wx * Wxy) / det
    b_se = np.sqrt(W / det)
    chi2 = np.sum(w * (ly - (a + b * lx)) ** 2)
    dof = max(1, int(m.sum()) - 2)
    return float(b), float(b_se), float(np.exp(a)), float(chi2 / dof)

def weighted_linear(x, y, ye):
    m = (ye > 0)
    x, y, ye = x[m], y[m], ye[m]
    w = 1.0 / np.maximum(ye ** 2, 1e-12)
    W = np.sum(w); Wx = np.sum(w * x); Wy = np.sum(w * y)
    Wxx = np.sum(w * x * x); Wxy = np.sum(w * x * y)
    det = W * Wxx - Wx * Wx
    b = (W * Wxy - Wx * Wy) / det
    a = (Wxx * Wy - Wx * Wxy) / det
    return float(a), float(np.sqrt(Wxx / det)), float(b), float(np.sqrt(W / det))

def fit_oz(sk_df, T, tw, col, se_col, k_max=2.5):
    sub = sk_df[np.isclose(sk_df["T"], T) & np.isclose(sk_df["tw"], tw)]
    sub = sub[(sub["k"] <= k_max) & (sub[col] > 0) & (sub[se_col] > 0)]
    if len(sub) < 3:
        sub = sk_df[np.isclose(sk_df["T"], T) & np.isclose(sk_df["tw"], tw)]
        sub = sub[(sub[col] > 0) & (sub[se_col] > 0)].head(6)
    k = sub["k"].values
    S = sub[col].values
    Se = sub[se_col].values
    y = 1.0 / S
    sy = Se / (S ** 2)
    a, a_se, b, b_se = weighted_linear(k ** 2, y, sy)
    S0 = 1.0 / a if a > 0 else np.nan
    xi2 = b / a if a > 0 else np.nan
    xi = np.sqrt(max(0.0, xi2)) if np.isfinite(xi2) else np.nan
    xi_hi = np.sqrt(max(0.0, (b + 1.96 * b_se) / max(a - 1.96 * a_se, 1e-6))) if a > 0 else np.nan
    return {"S0": float(S0), "xi2": float(xi2), "xi": float(xi), "xi_95ub": float(xi_hi),
            "k_min": float(k.min()), "S_kmin": float(S[0]), "S_kmin_se": float(Se[0])}

def main():
    summary_out = {}

    # 1. Load 5-size FSS datasets for IPL12 Tg=0.070
    sizes = [500, 1000, 2000, 4000, 8000]
    fss = {}
    for N in sizes:
        pref = f"fss_ipl_Tg0070_N{N}"
        if os.path.exists(f"{DATA}/{pref}_summary.csv"):
            fss[N] = load_set(pref)
    print(f"Loaded FSS sizes: {sorted(fss.keys())}")

    # Collect FSS table at T=0.0001 and T=0.03 (harmonic baseline) and T=0.001
    fss_rows = []
    for N in sorted(fss.keys()):
        df = fss[N]["summary"]
        dis = fss[N]["IS"]
        sk = fss[N]["Sk"]
        r0_c = row_at(df, 0.0001, mask_id=0)
        r1_c = row_at(df, 0.0001, mask_id=1)
        r3_c = row_at(df, 0.0001, mask_id=3)
        r4_c = row_at(df, 0.0001, mask_id=4)
        r0_h = row_at(df, 0.03, mask_id=0)
        r3_h = row_at(df, 0.03, mask_id=3)
        is_c = dis[np.isclose(dis["T"], 0.0001)].iloc[0]

        tw_c = r0_c["tw"]
        tw_h = r0_h["tw"] if r0_h is not None else tw_c
        sk_c = sk[np.isclose(sk["T"], 0.0001) & np.isclose(sk["tw"], tw_c)].sort_values("k").iloc[0]
        sk_h = sk[np.isclose(sk["T"], 0.03) & np.isclose(sk["tw"], tw_h)].sort_values("k").iloc[0] if r0_h is not None else None

        # Excess ratios relative to high-T simple-glass harmonic phonon baseline (T=0.03)
        R_vib = is_c["vib_chi_qT"] / r0_h["chi_qT_tot"] if r0_h is not None else np.nan
        R_vib_se = R_vib * np.hypot(is_c["vib_chi_qT_se"] / max(is_c["vib_chi_qT"], 1e-9),
                                    r0_h["chi_qT_tot_se"] / max(r0_h["chi_qT_tot"], 1e-9)) if r0_h is not None else np.nan
        R_Sk3 = sk_c["Sq_m3"] / sk_h["Sq_m3"] if sk_h is not None else np.nan
        R_Sk3_se = R_Sk3 * np.hypot(sk_c["Sq_m3_se"] / max(sk_c["Sq_m3"], 1e-9),
                                    sk_h["Sq_m3_se"] / max(sk_h["Sq_m3"], 1e-9)) if sk_h is not None else np.nan

        # Eshelby radial power-law fit on IS
        rad = fss[N]["radial"]
        rsub = rad[np.isclose(rad["T"], 0.0001)]
        rm = (rsub["r_mid"] >= 1.0) & (rsub["r_mid"] <= min(4.5, r0_c["L"] * 0.45)) & (rsub["d2_IS_mean"] > 0)
        esh_slope = float(np.polyfit(np.log(rsub.loc[rm, "r_mid"]), np.log(rsub.loc[rm, "d2_IS_mean"]), 1)[0]) if rm.sum() >= 3 else np.nan

        oz_m0 = fit_oz(sk, 0.0001, tw_c, "Sq_m0", "Sq_m0_se")
        oz_m3 = fit_oz(sk, 0.0001, tw_c, "Sq_m3", "Sq_m3_se")

        rec = {
            "N": int(N), "L": float(r0_c["L"]),
            "u_parent": float(r0_c["u_parent"]), "Fs_parent": float(r0_c["Fs_parent"]),
            "Delta_1e4": float(r0_c["Delta"]), "dAB_m0": float(r0_c["dAB"]), "dAB_m4": float(r4_c["dAB"]),
            "vib_dAB": float(is_c["vib_dAB"]),
            "chi_qT_m0": float(r0_c["chi_qT_tot"]), "chi_qT_m0_se": float(r0_c["chi_qT_tot_se"]),
            "chi_qT_m1": float(r1_c["chi_qT_tot"]), "chi_qT_m1_se": float(r1_c["chi_qT_tot_se"]),
            "chi_qT_m3": float(r3_c["chi_qT_tot"]), "chi_qT_m3_se": float(r3_c["chi_qT_tot_se"]),
            "chi_qT_m4": float(r4_c["chi_qT_tot"]), "chi_qT_m4_se": float(r4_c["chi_qT_tot_se"]),
            "chi_q0_m0": float(r0_c["chi_q0_tot"]), "chi_q0_m0_se": float(r0_c["chi_q0_tot_se"]),
            "chi_d_m0": float(r0_c["chi_d_tot"]), "chi_d_m0_se": float(r0_c["chi_d_tot_se"]),
            "chi_harm_T003": float(r0_h["chi_qT_tot"]) if r0_h is not None else np.nan,
            "chi_harm_T003_se": float(r0_h["chi_qT_tot_se"]) if r0_h is not None else np.nan,
            "vib_chi_qT": float(is_c["vib_chi_qT"]), "vib_chi_qT_se": float(is_c["vib_chi_qT_se"]),
            "vib_chi_d": float(is_c["vib_chi_d"]), "vib_chi_d_se": float(is_c["vib_chi_d_se"]),
            "sameIS_chi_qT": float(is_c["sameIS_chi_qT"]), "sameIS_chi_qT_se": float(is_c["sameIS_chi_qT_se"]),
            "R_vib": float(R_vib), "R_vib_se": float(R_vib_se),
            "k_min": float(sk_c["k"]),
            "Sq_kmin_m0": float(sk_c["Sq_m0"]), "Sq_kmin_m0_se": float(sk_c["Sq_m0_se"]),
            "Sq_kmin_m1": float(sk_c["Sq_m1"]), "Sq_kmin_m1_se": float(sk_c["Sq_m1_se"]),
            "Sq_kmin_m3": float(sk_c["Sq_m3"]), "Sq_kmin_m3_se": float(sk_c["Sq_m3_se"]),
            "Sq_kmin_m3_T003": float(sk_h["Sq_m3"]) if sk_h is not None else np.nan,
            "R_Sk3": float(R_Sk3), "R_Sk3_se": float(R_Sk3_se),
            "frac_same_IS": float(is_c["frac_same_IS"]),
            "frac_loc_IS": float(is_c["frac_loc_IS"]),
            "frac_ext_IS": float(is_c["frac_ext_IS"]),
            "PAB_diff": float(is_c["PAB_diff"]),
            "fdef": float(r0_c["fdef"]),
            "esh_slope": esh_slope,
            "oz_m0": oz_m0, "oz_m3": oz_m3,
        }
        fss_rows.append(rec)

    fss_df = pd.DataFrame(fss_rows)
    summary_out["fss_table"] = fss_rows

    print("\n================ TABLE: 5-SIZE FSS AT T = 0.0001 (IPL12 rho=1, Tg=0.070) ================")
    for r in fss_rows:
        print(f"N={r['N']:4d} (L={r['L']:5.2f}) | chi_qT[m0]={r['chi_qT_m0']:6.1f}±{r['chi_qT_m0_se']:4.1f} "
              f"| m3={r['chi_qT_m3']:5.2f}±{r['chi_qT_m3_se']:4.2f} | m4={r['chi_qT_m4']:5.2f}±{r['chi_qT_m4_se']:4.2f} "
              f"| vib={r['vib_chi_qT']:5.2f}±{r['vib_chi_qT_se']:4.2f} | harm(0.03)={r['chi_harm_T003']:5.2f}±{r['chi_harm_T003_se']:4.2f} "
              f"| R_vib={r['R_vib']:.3f}±{r['R_vib_se']:.3f} | Sq_m3={r['Sq_kmin_m3']:.2f} (R_S={r['R_Sk3']:.2f}) "
              f"| sameIS={r['frac_same_IS']:.3f} extIS={r['frac_ext_IS']:.3f} PAB={r['PAB_diff']:.1f} esh={r['esh_slope']:.2f}")

    # Power-law FSS regressions on:
    #  (a) 4-size FIRE-converged R_vib(N=500..4000) (N=8000 had FIRE max_steps=6000 unconverged outlier)
    #  (b) Full 5-size halo-masked chi_qT(r=3.5) and chi_d(r=3.5) (N=500..8000)
    #  (c) Full 5-size unmasked chi_d(m=0) (N=500..8000)
    if len(fss_df) >= 3:
        Ns_a = fss_df["N"].values.astype(float)
        Ls_a = fss_df["L"].values.astype(float)
        # Filter FIRE-converged sizes (N <= 4000; N=8000 hit FIRE max_steps=6000 on an outlier parent)
        conv_m = (fss_df["N"] <= 4000)
        b_Rvib, se_Rvib, A_Rvib, c2_Rvib = weighted_powerlaw(Ns_a[conv_m], fss_df["R_vib"].values[conv_m], fss_df["R_vib_se"].values[conv_m])
        b_m4,   se_m4,   _,      c2_m4   = weighted_powerlaw(Ns_a, fss_df["chi_qT_m4"].values, fss_df["chi_qT_m4_se"].values)
        b_m3,   se_m3,   _,      c2_m3   = weighted_powerlaw(Ns_a, fss_df["chi_qT_m3"].values, fss_df["chi_qT_m3_se"].values)
        b_cd0,  se_cd0,  _,      c2_cd0  = weighted_powerlaw(Ns_a, fss_df["chi_d_m0"].values, fss_df["chi_d_m0_se"].values)
        b_RSk,  se_RSk,  A_RSk,  c2_RSk  = weighted_powerlaw(Ns_a[conv_m], fss_df["R_Sk3"].values[conv_m], fss_df["R_Sk3_se"].values[conv_m])
        b_vibL, se_vibL, _, _ = weighted_powerlaw(Ls_a[conv_m], fss_df["vib_chi_qT"].values[conv_m], fss_df["vib_chi_qT_se"].values[conv_m])
        b_hrmL, se_hrmL, _, _ = weighted_powerlaw(Ls_a, fss_df["chi_harm_T003"].values, fss_df["chi_harm_T003_se"].values)
        pm = fss_df["frac_same_IS"].values > 0
        rho_act_est = float(np.sum(-np.log(fss_df["frac_same_IS"].values[pm]) * Ns_a[pm]) / np.sum(Ns_a[pm] ** 2))
        summary_out["fss_fits"] = {
            "R_vib_sizes": [int(x) for x in Ns_a[conv_m]],
            "R_vib_vs_N_exponent": b_Rvib, "R_vib_vs_N_se": se_Rvib, "R_vib_95ub": b_Rvib + 1.96 * se_Rvib, "R_vib_chi2dof": c2_Rvib,
            "chi_qT_m4_vs_N_exponent": b_m4, "chi_qT_m4_vs_N_se": se_m4, "chi_qT_m4_95ub": b_m4 + 1.96 * se_m4, "chi_qT_m4_chi2dof": c2_m4,
            "chi_qT_m3_vs_N_exponent": b_m3, "chi_qT_m3_vs_N_se": se_m3, "chi_qT_m3_95ub": b_m3 + 1.96 * se_m3,
            "chi_d_m0_vs_N_exponent": b_cd0, "chi_d_m0_vs_N_se": se_cd0, "chi_d_m0_95ub": b_cd0 + 1.96 * se_cd0,
            "R_Sk3_vs_N_exponent": b_RSk, "R_Sk3_vs_N_se": se_RSk, "R_Sk3_95ub": b_RSk + 1.96 * se_RSk, "R_Sk3_chi2dof": c2_RSk,
            "vib_chi_vs_L_exponent": b_vibL, "vib_chi_vs_L_se": se_vibL,
            "harm_chi_vs_L_exponent": b_hrmL, "harm_chi_vs_L_se": se_hrmL,
            "poisson_rho_act_per_particle": rho_act_est,
        }
        print(f"\n  FSS Regressions:")
        print(f"    IS-subtracted R_vib (N={summary_out['fss_fits']['R_vib_sizes']}): ~ N^({b_Rvib:+.4f} ± {se_Rvib:.4f}), 95% UB = {b_Rvib+1.96*se_Rvib:+.4f}, chi2/dof={c2_Rvib:.2f}")
        print(f"    Halo-masked chi_qT(r=3.5) (N=500..{int(Ns_a.max())}): ~ N^({b_m4:+.4f} ± {se_m4:.4f}), 95% UB = {b_m4+1.96*se_m4:+.4f}, chi2/dof={c2_m4:.2f}")
        print(f"    Halo-masked chi_qT(r=2.5) (N=500..{int(Ns_a.max())}): ~ N^({b_m3:+.4f} ± {se_m3:.4f}), 95% UB = {b_m3+1.96*se_m3:+.4f}")
        print(f"    Unmasked chi_d(m=0)       (N=500..{int(Ns_a.max())}): ~ N^({b_cd0:+.4f} ± {se_cd0:.4f}), 95% UB = {b_cd0+1.96*se_cd0:+.4f}")
        print(f"    3D phonon check: chi_vib(1e-4) ~ L^({b_vibL:.3f}±{se_vibL:.3f}) vs chi_harm(0.03) ~ L^({b_hrmL:.3f}±{se_hrmL:.3f})")
        print(f"    Poisson defect density: rho_act = {rho_act_est:.5e} active defects/particle")

    # 1b. Isolated single-defect Eshelby analysis from raw binary dumps (N=1000, T=1e-4)
    raw_ipl = sorted(glob.glob(f"{DATA}/fss_ipl_Tg0070_N1000_raw_s*.bin"))
    iso_eshelby = {}
    if raw_ipl:
        r_edges = np.linspace(0.5, 5.0, 19)
        r_mids = 0.5 * (r_edges[:-1] + r_edges[1:])
        bin_vals = [[] for _ in range(len(r_mids))]
        n_same, n_single, n_multi = 0, 0, 0
        p0_list = []
        for bp in raw_ipl:
            with open(bp, "rb") as f:
                N, Nc, has_is, _ = struct.unpack("4i", f.read(16))
                L, T, Dref = struct.unpack("3d", f.read(24))
                px = np.frombuffer(f.read(8*N), dtype=np.float64)
                py = np.frombuffer(f.read(8*N), dtype=np.float64)
                pz = np.frombuffer(f.read(8*N), dtype=np.float64)
                sig = np.frombuffer(f.read(8*N), dtype=np.float64)
                is_large = np.frombuffer(f.read(4*N), dtype=np.int32)
                clones = [np.stack([np.frombuffer(f.read(8*N), dtype=np.float64) for _ in range(3)], axis=1) for _ in range(Nc)]
                clones_is = [np.stack([np.frombuffer(f.read(8*N), dtype=np.float64) for _ in range(3)], axis=1) for _ in range(Nc)] if has_is else []
            ref = np.stack([px, py, pz], axis=1)
            for a in range(Nc):
                for b in range(a + 1, Nc):
                    dr = clones_is[a] - clones_is[b]
                    dr -= dr.mean(axis=0, keepdims=True)
                    d2 = np.sum(dr ** 2, axis=1)
                    if d2.mean() < 1e-8:
                        n_same += 1
                        continue
                    im = int(np.argmax(d2))
                    diff = ref - ref[im]
                    diff -= L * np.round(diff / L)
                    dist = np.sqrt(np.sum(diff ** 2, axis=1))
                    # Single-defect criterion: no secondary particle at r > 2.5 with d2 > 0.1 * max(d2)
                    if np.any((dist > 2.5) & (d2 > 0.1 * d2[im])):
                        n_multi += 1
                        continue
                    n_single += 1
                    for bi in range(len(r_mids)):
                        mm = (dist >= r_edges[bi]) & (dist < r_edges[bi + 1])
                        if mm.any():
                            bin_vals[bi].extend(d2[mm].tolist())
                    far = (dist >= 1.5) & (dist <= 3.5)
                    if far.any():
                        p0_list.append(float(np.median(np.sqrt(d2[far]) * (dist[far] ** 2))))
        meds = [float(np.median(v)) if len(v) > 0 else np.nan for v in bin_vals]
        means = [float(np.mean(v)) if len(v) > 0 else np.nan for v in bin_vals]
        rm_arr = np.array(r_mids); med_arr = np.array(meds); mean_arr = np.array(means)
        fm = (rm_arr >= 1.0) & (rm_arr <= 4.2) & np.isfinite(med_arr) & (med_arr > 0)
        slope_med = float(np.polyfit(np.log(rm_arr[fm]), np.log(med_arr[fm]), 1)[0])
        slope_mean = float(np.polyfit(np.log(rm_arr[fm]), np.log(mean_arr[fm]), 1)[0])
        iso_eshelby = {
            "n_files": len(raw_ipl), "n_same_IS": n_same, "n_single_defect": n_single, "n_multi_defect": n_multi,
            "slope_median": slope_med, "slope_mean": slope_mean,
            "p0_median": float(np.median(p0_list)) if p0_list else np.nan,
            "p0_mean": float(np.mean(p0_list)) if p0_list else np.nan,
            "r_mids": r_mids.tolist(), "d2_median": meds, "d2_mean": means,
        }
        summary_out["isolated_single_defect_eshelby"] = iso_eshelby
        print(f"\n  Isolated Single-Defect Eshelby (raw_s0..3, N=1000): same={n_same}, single={n_single}, multi={n_multi} | "
              f"median slope={slope_med:.2f}, mean slope={slope_mean:.2f}, p0_med={iso_eshelby['p0_median']:.4f}")

    # 2. Check WCA Positive Control & Dense Control & Long-tw Aging & Tg=0.062 & Convergence
    extra_keys = [
        "ctrl_wca085_N500", "ctrl_wca085_N1000", "ctrl_wca085_N2000",
        "ctrl_wca110_N1000",
        "aging_ipl_Tg0070_T00001_N1000",
        "deep_ipl_Tg0062_N1000",
        "conv_ipl_direct_N500", "conv_ipl_dt0005_N500", "conv_ipl_berendsen_N500",
        "conv_ipl_langevin_N500", "conv_ipl_allN_N500", "conv_ipl_k30_N500", "conv_ipl_k40_N500",
    ]
    extra_summary = {}
    print("\n================ CONTROLS, AGING, DEEPER Tg, CONVERGENCE ================")
    for key in extra_keys:
        if not os.path.exists(f"{DATA}/{key}_summary.csv"):
            continue
        ds = load_set(key)
        df, dis, sk = ds["summary"], ds["IS"], ds["Sk"]
        Tmin = df["T"].min()
        twmax = df["tw"].max()
        r0 = row_at(df, Tmin, twmax, 0)
        r1 = row_at(df, Tmin, twmax, 1)
        r3 = row_at(df, Tmin, twmax, 3)
        r4 = row_at(df, Tmin, twmax, 4)
        isc = dis[np.isclose(dis["T"], Tmin)].iloc[0]
        tw_vals = sorted(df[np.isclose(df["T"], Tmin)]["tw"].unique())
        tw_trace = []
        for tw in tw_vals:
            a0 = row_at(df, Tmin, tw, 0)
            a1 = row_at(df, Tmin, tw, 1)
            a3 = row_at(df, Tmin, tw, 3)
            tw_trace.append({
                "tw": float(tw), "Delta": float(a0["Delta"]), "dAB": float(a0["dAB"]),
                "chi_d_m0": float(a0["chi_d_tot"]), "chi_d_m1": float(a1["chi_d_tot"]),
                "chi_qT_m0": float(a0["chi_qT_tot"]), "chi_qT_m0_se": float(a0["chi_qT_tot_se"]),
                "chi_qT_m1": float(a1["chi_qT_tot"]), "chi_qT_m1_se": float(a1["chi_qT_tot_se"]),
                "chi_qT_m3": float(a3["chi_qT_tot"]), "chi_qT_m3_se": float(a3["chi_qT_tot_se"]),
            })
        sk0 = sk[np.isclose(sk["T"], Tmin) & np.isclose(sk["tw"], twmax)].sort_values("k").iloc[0]
        extra_summary[key] = {
            "N": int(r0["N"]), "Tg": float(r0["Tg"]), "T": float(Tmin), "tw_max": float(twmax),
            "Delta": float(r0["Delta"]), "dAB_m0": float(r0["dAB"]), "dAB_m3": float(r3["dAB"]),
            "chi_d_m0": float(r0["chi_d_tot"]), "chi_d_m0_se": float(r0["chi_d_tot_se"]),
            "chi_qT_m0": float(r0["chi_qT_tot"]), "chi_qT_m0_se": float(r0["chi_qT_tot_se"]),
            "chi_qT_m1": float(r1["chi_qT_tot"]), "chi_qT_m1_se": float(r1["chi_qT_tot_se"]),
            "chi_qT_m3": float(r3["chi_qT_tot"]), "chi_qT_m3_se": float(r3["chi_qT_tot_se"]),
            "chi_qT_m4": float(r4["chi_qT_tot"]), "chi_qT_m4_se": float(r4["chi_qT_tot_se"]),
            "Sq_m0": float(sk0["Sq_m0"]), "Sq_m1": float(sk0["Sq_m1"]), "Sq_m3": float(sk0["Sq_m3"]),
            "frac_same_IS": float(isc["frac_same_IS"]), "frac_loc_IS": float(isc["frac_loc_IS"]),
            "frac_ext_IS": float(isc["frac_ext_IS"]), "PAB_diff": float(isc["PAB_diff"]),
            "vib_chi_qT": float(isc["vib_chi_qT"]), "vib_chi_qT_se": float(isc["vib_chi_qT_se"]),
            "vib_dAB": float(isc["vib_dAB"]), "Fs_parent": float(r0["Fs_parent"]),
            "tw_trace": tw_trace,
        }
        e = extra_summary[key]
        print(f"{key:32s} | T={e['T']:g} tw={e['tw_max']:4.0f} | chi_qT[0/1/3/4]={e['chi_qT_m0']:6.1f}/{e['chi_qT_m1']:5.1f}/{e['chi_qT_m3']:5.2f}/{e['chi_qT_m4']:5.2f} "
              f"| vib={e['vib_chi_qT']:5.2f}±{e['vib_chi_qT_se']:4.2f} | same/loc/ext={e['frac_same_IS']:.2f}/{e['frac_loc_IS']:.2f}/{e['frac_ext_IS']:.2f} PAB={e['PAB_diff']:5.1f}")
        if "wca085" in key or "aging" in key:
            tr_str = " -> ".join([f"tw={t['tw']:.0f}: qT[0/1]={t['chi_qT_m0']:.1f}/{t['chi_qT_m1']:.1f} d[0/1]={t['chi_d_m0']:.1f}/{t['chi_d_m1']:.1f}" for t in tw_trace])
            print(f"    aging trace: {tr_str}")

    summary_out["controls"] = extra_summary
    with open(f"{DATA}/master_analysis.json", "w") as f:
        json.dump(summary_out, f, indent=2)
    print(f"\nSaved {DATA}/master_analysis.json")

    # =========================================================================
    # Generate 4 Publication-Quality Figures
    # =========================================================================
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Eshelby-Halo Mechanism & Masking Collapse at N=1000 ---
    if 1000 in fss:
        fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
        df1k = fss[1000]["summary"]
        is1k = fss[1000]["IS"]
        tw1k = df1k["tw"].max()
        sub = df1k[df1k["tw"] == tw1k]
        # Panel (a): chi_qT(T) across masking levels + vib_chi_qT + analytical T^-3/4 guide
        ax = axes[0]
        styles = [(0, "Unmasked ($m=0$)", "o-", "C3"),
                  (1, "Core masked ($r_{\\rm excl}=0$)", "s--", "C1"),
                  (2, "Halo $r_{\\rm excl}=1.5\\sigma$", "^--", "C4"),
                  (3, "Halo $r_{\\rm excl}=2.5\\sigma$", "D-", "C0"),
                  (4, "Halo $r_{\\rm excl}=3.5\\sigma$", "v-", "C2")]
        for mid, lbl, fmt, col in styles:
            g = sub[sub["mask_id"] == mid].sort_values("T")
            ax.errorbar(g["T"], g["chi_qT_tot"], yerr=g["chi_qT_tot_se"], fmt=fmt, color=col, label=lbl, capsize=3, ms=5)
        is_row = is1k[np.isclose(is1k["T"], 0.0001)].iloc[0]
        ax.errorbar([0.0001], [is_row["vib_chi_qT"]], yerr=[is_row["vib_chi_qT_se"]], fmt="*", color="black", ms=12, zorder=10, label="IS-subtracted $\\chi_{\\rm vib}$")
        # Analytical Eshelby guide ~ T^(-3/4)
        Ts_g = np.array([1e-4, 4e-3])
        ax.plot(Ts_g, 180.0 * (Ts_g / 1e-4) ** (-0.75), ":", color="gray", lw=1.6, label="Eshelby halo $\\propto T^{-3/4}$")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Quench temperature $T$"); ax.set_ylabel("Overlap susceptibility $\\chi_{q_T}$")
        ax.set_title("(a) IPL12 ($N=1000, T_g=0.070$): Eshelby halo trap")
        ax.legend(fontsize=7.3, loc="upper right")

        # Panel (b): Inherent-Structure Radial Profile d^2_IS(r) vs 3D Eshelby r^-4 (IPL12 vs WCA phi=0.85)
        ax = axes[1]
        for N, col, mk in [(500, "C0", "o"), (1000, "C1", "s"), (2000, "C2", "^"), (4000, "C3", "D")]:
            if N not in fss: continue
            rad = fss[N]["radial"]
            rs = rad[np.isclose(rad["T"], 0.0001)]
            m = (rs["r_mid"] >= 0.8) & (rs["r_mid"] <= 5.5) & (rs["d2_IS_mean"] > 0)
            ax.plot(rs.loc[m, "r_mid"], rs.loc[m, "d2_IS_mean"], mk + "-", color=col, ms=3.5, alpha=0.75, label=f"IPL12 $N={N}$ (all diff-IS)")
        if iso_eshelby:
            rm_e = np.array(iso_eshelby["r_mids"]); md_e = np.array(iso_eshelby["d2_median"])
            me = (rm_e >= 0.8) & (rm_e <= 4.5) & np.isfinite(md_e) & (md_e > 0)
            ax.plot(rm_e[me], md_e[me], "v-", color="navy", lw=2.0, ms=5, label=f"IPL12 1-defect median ($r^{{{iso_eshelby['slope_median']:.2f}}}$)")
        if os.path.exists(f"{DATA}/ctrl_wca085_N1000_radial.csv"):
            rw = pd.read_csv(f"{DATA}/ctrl_wca085_N1000_radial.csv")
            rs = rw[np.isclose(rw["T"], rw["T"].min())]
            m = (rs["r_mid"] >= 0.8) & (rs["r_mid"] <= 4.5) & (rs["d2_IS_mean"] > 0)
            ax.plot(rs.loc[m, "r_mid"], rs.loc[m, "d2_IS_mean"], "x--", color="black", lw=2, ms=6, label="WCA $\\phi=0.85$ (near jamming)")
        rr = np.linspace(1.0, 4.5, 50)
        ax.plot(rr, 0.015 * rr ** (-4.0), "k:", lw=1.8, label="3D Eshelby dipole $\\propto r^{-4}$")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Distance $r/\\sigma$ from localized IS defect core")
        ax.set_ylabel("$\\langle |\\delta\\mathbf{r}_i^{\\rm IS}|^2 \\rangle(r)$")
        ax.set_title("(b) IS displacement profile: $r^{-4}$ Eshelby vs flat jamming")
        ax.legend(fontsize=7.0, loc="lower left")

        # Panel (c): van Hove P(|dx_AB|/sigma_1D)
        ax = axes[2]
        vh = fss[1000]["vanhove"]
        for T_v, col in [(0.03, "C0"), (0.004, "C2"), (0.001, "C1"), (0.0001, "C3")]:
            g = vh[np.isclose(vh["T"], T_v)]
            m = g["P_u"] > 0
            ax.plot(g.loc[m, "u_mid"], g.loc[m, "P_u"], "-", color=col, lw=1.6, label=f"$T={T_v:g}$")
        uu = np.linspace(0, 5.5, 100)
        ax.plot(uu, np.sqrt(2.0 / np.pi) * np.exp(-0.5 * uu * uu), "k--", lw=1.5, label="Gaussian core")
        ax.set_yscale("log"); ax.set_ylim(1e-5, 1.5); ax.set_xlim(0, 11.5)
        ax.set_xlabel("$|\\delta x_i^{AB}| / \\sqrt{\\Delta_\\infty / 3}$")
        ax.set_ylabel("$P(|\\delta x_i^{AB}| / \\sigma_{1D})$")
        ax.set_title("(c) van Hove core + localized-defect exponential tails")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig1_eshelby_mechanism.png", dpi=180)
        plt.close(fig)

    # --- Figure 2: 5-Size Finite-Size Scaling (N = 500 .. 8000) ---
    if len(fss_df) >= 3:
        fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))
        Ns = fss_df["N"].values
        Ls = fss_df["L"].values

        conv_m = (fss_df["N"] <= 4000)
        ax = axes[0]
        ax.errorbar(Ns, fss_df["chi_qT_m0"], yerr=fss_df["chi_qT_m0_se"], fmt="o-", color="C3", capsize=3, label="Unmasked $\\chi_{q_T}$ ($T=10^{-4}$)")
        ax.errorbar(Ns, fss_df["chi_qT_m3"], yerr=fss_df["chi_qT_m3_se"], fmt="D-", color="C0", capsize=3, label="Halo-masked $r=2.5\\sigma$ ($T=10^{-4}$)")
        ax.errorbar(Ns, fss_df["chi_qT_m4"], yerr=fss_df["chi_qT_m4_se"], fmt="v-", color="C2", capsize=3, label="Halo-masked $r=3.5\\sigma$ ($T=10^{-4}$)")
        ax.errorbar(Ns[conv_m], fss_df["vib_chi_qT"][conv_m], yerr=fss_df["vib_chi_qT_se"][conv_m], fmt="*-", color="black", ms=9, capsize=3, label="IS-subtracted $\\chi_{\\rm vib}$ ($N\\leq 4000$)")
        ax.errorbar(Ns, fss_df["chi_harm_T003"], yerr=fss_df["chi_harm_T003_se"], fmt="s--", color="gray", capsize=3, label="High-$T$ harmonic baseline ($T=0.03$)")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(2.2, 650)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Overlap susceptibility $\\chi$")
        ax.set_title("(a) 5-Size FSS ($N=500\\dots 8000$): unmasked vs masked/IS")
        ax.legend(fontsize=7.2, loc="center left", bbox_to_anchor=(0.01, 0.52))

        ax = axes[1]
        ax.errorbar(Ns[conv_m], fss_df["R_vib"][conv_m], yerr=fss_df["R_vib_se"][conv_m], fmt="*-", color="black", ms=9, capsize=3,
                    label=f"$R_\\chi = \\chi_{{\\rm vib}}/\\chi_{{\\rm harm}}$ (slope {summary_out['fss_fits']['R_vib_vs_N_exponent']:+.3f}±{summary_out['fss_fits']['R_vib_vs_N_se']:.3f})")
        r_m4 = fss_df["chi_qT_m4"] / fss_df["chi_qT_m4"].iloc[0]
        r_m4_se = r_m4 * (fss_df["chi_qT_m4_se"] / fss_df["chi_qT_m4"])
        ax.errorbar(Ns, r_m4, yerr=r_m4_se, fmt="v-", color="C2", capsize=3,
                    label=f"$\\chi_{{q_T}}^{{r=3.5}}(N)/\\chi(500)$ (slope {summary_out['fss_fits']['chi_qT_m4_vs_N_exponent']:+.3f}±{summary_out['fss_fits']['chi_qT_m4_vs_N_se']:.3f})")
        ax.axhline(1.0, color="gray", ls="--", lw=1.2)
        ax.plot(Ns, (Ns / 500.0) ** 0.67, "r:", lw=1.5, label="3D critical scaling ref. $\\propto N^{2/3}$")
        ax.set_xscale("log"); ax.set_ylim(0.4, 3.2)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Normalized susceptibility scaling")
        ax.set_title("(b) Excess collective ratio: flat across $N=500\\dots 8000$")
        ax.legend(fontsize=7.3, loc="upper left")

        ax = axes[2]
        pm = fss_df["frac_same_IS"] > 0
        ax.plot(Ns[pm], fss_df.loc[pm, "frac_same_IS"], "o-", color="C0", ms=6, label="$f_{\\rm same-IS}(N)$ (measured)")
        Ngrid = np.linspace(400, 8500, 100)
        rho_a = summary_out["fss_fits"]["poisson_rho_act_per_particle"]
        ax.plot(Ngrid, np.exp(-rho_a * Ngrid), "k--", label=f"Poisson $\\exp(-\\rho_{{\\rm act}} N)$, $\\rho_{{\\rm act}}={rho_a:.2e}$")
        ax.plot(Ns, fss_df["frac_ext_IS"] + 1e-4, "s-", color="C3", label="$f_{\\rm ext-IS}(N) = 0$ (plotted at $10^{-4}$)")
        ax.set_yscale("log"); ax.set_ylim(5e-5, 1.5)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Clone-pair IS fraction")
        ax.set_title("(c) Poisson defect scaling; zero extended IS")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig2_finite_size_scaling.png", dpi=180)
        plt.close(fig)

    # --- Figure 3: Structure Factor S_qT(k) across N = 500 .. 8000 ---
    if len(fss) >= 3:
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
        colors = {500: "C0", 1000: "C1", 2000: "C2", 4000: "C3", 8000: "C4"}
        for N in sorted(fss.keys()):
            sk = fss[N]["Sk"]
            tw_c = fss[N]["summary"][np.isclose(fss[N]["summary"]["T"], 0.0001)]["tw"].max()
            g = sk[np.isclose(sk["T"], 0.0001) & np.isclose(sk["tw"], tw_c)].sort_values("k")
            g = g[g["k"] <= 4.0]
            axes[0].errorbar(g["k"], g["Sq_m0"], yerr=g["Sq_m0_se"], fmt="o-", color=colors[N], ms=4, capsize=2, label=f"$N={N}$")
            axes[1].errorbar(g["k"], g["Sq_m3"], yerr=g["Sq_m3_se"], fmt="D-", color=colors[N], ms=4, capsize=2, label=f"$N={N}$ ($T=10^{{-4}}$)")
            # Plot high-T baseline for largest available N
            if N == max(fss.keys()):
                tw_h = fss[N]["summary"][np.isclose(fss[N]["summary"]["T"], 0.03)]["tw"].max()
                gh = sk[np.isclose(sk["T"], 0.03) & np.isclose(sk["tw"], tw_h)].sort_values("k")
                gh = gh[gh["k"] <= 4.0]
                axes[1].plot(gh["k"], gh["Sq_m3"], "k--", lw=2.0, label=f"$N={N}$ harmonic $T=0.03$")
        axes[0].set_yscale("log"); axes[0].set_xlabel("Wavevector $k\\sigma$"); axes[0].set_ylabel("$S_{q_T}(k)$ (unmasked)")
        axes[0].set_title("(a) Unmasked $S_{q_T}(k)$: Eshelby $k\\to 0$ rise")
        axes[0].legend(fontsize=8)
        axes[1].set_xlabel("Wavevector $k\\sigma$"); axes[1].set_ylabel("$S_{q_T}^{r=2.5}(k)$ (halo-masked)")
        axes[1].set_title("(b) Halo-masked $S_{q_T}(k)$: collapses onto $T=0.03$ phonon curve")
        axes[1].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig3_structure_factor_Sk.png", dpi=180)
        plt.close(fig)

    # --- Figure 4: Positive Control (WCA phi=0.85) vs IPL12 & Dense WCA Aging ---
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6))
    ax = axes[0]
    for key, lbl, fmt, col in [
        ("ctrl_wca085_N500", "WCA $\\phi=0.85$ $N=500$ unmasked", "o--", "C3"),
        ("ctrl_wca085_N1000", "WCA $\\phi=0.85$ $N=1000$ unmasked", "s-", "C3"),
        ("ctrl_wca085_N1000", "WCA $\\phi=0.85$ $N=1000$ core-masked", "^-", "C1"),
        ("aging_ipl_Tg0070_T00001_N1000", "IPL12 $\\rho=1$ $N=1000$ halo $r=2.5$", "D-", "C0"),
        ("aging_ipl_Tg0070_T00001_N1000", "IPL12 $\\rho=1$ $N=1000$ halo $r=3.5$", "v-", "C2"),
    ]:
        if key not in extra_summary: continue
        tr = extra_summary[key]["tw_trace"]
        tws = [t["tw"] for t in tr]
        if "core-masked" in lbl:
            ys = [t["chi_qT_m1"] for t in tr]; ye = [t["chi_qT_m1_se"] for t in tr]
        elif "r=2.5" in lbl:
            ys = [t["chi_qT_m3"] for t in tr]; ye = [t["chi_qT_m3_se"] for t in tr]
        elif "r=3.5" in lbl:
            # load m=4 directly
            df_ag = pd.read_csv(f"{DATA}/{key}_summary.csv")
            Tmin = df_ag["T"].min()
            g4 = df_ag[np.isclose(df_ag["T"], Tmin) & (df_ag["mask_id"]==4)].sort_values("tw")
            tws = g4["tw"].values; ys = g4["chi_qT_tot"].values; ye = g4["chi_qT_tot_se"].values
        else:
            ys = [t["chi_qT_m0"] for t in tr]; ye = [t["chi_qT_m0_se"] for t in tr]
        ax.errorbar(tws, ys, yerr=ye, fmt=fmt, color=col, capsize=3, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(3.0, 120.0)
    ax.set_xlabel("Waiting time $t_w$"); ax.set_ylabel("Overlap susceptibility $\\chi_{q_T}(t_w)$")
    ax.set_title("(a) Aging test: WCA $\\phi=0.85$ positive control vs IPL12 $\\rho=1$")
    ax.legend(fontsize=7.3, loc="center right", bbox_to_anchor=(0.99, 0.42))

    ax = axes[1]
    bar_items = []
    if 1000 in fss:
        r = [x for x in fss_rows if x["N"]==1000][0]
        bar_items.append(("IPL12\n$T_g=0.070$", r["frac_ext_IS"], r["vib_chi_qT"], r["vib_chi_qT_se"], r["chi_qT_m4"], r["chi_qT_m4_se"]))
    if "deep_ipl_Tg0062_N1000" in extra_summary:
        e = extra_summary["deep_ipl_Tg0062_N1000"]
        bar_items.append(("IPL12\n$T_g=0.062$", e["frac_ext_IS"], e["vib_chi_qT"], e["vib_chi_qT_se"], e["chi_qT_m4"], e["chi_qT_m4_se"]))
    if "ctrl_wca110_N1000" in extra_summary:
        # Exclude ctrl_wca110 FIRE IS data (stiff-potential dt_f overshoot); show valid thermal halo-masked chi_qT(r=3.5)
        e = extra_summary["ctrl_wca110_N1000"]
        bar_items.append(("WCA dense\n$\\phi=1.10^*$", np.nan, np.nan, 0.0, e["chi_qT_m4"], e["chi_qT_m4_se"]))
    if "ctrl_wca085_N1000" in extra_summary:
        e = extra_summary["ctrl_wca085_N1000"]
        bar_items.append(("WCA jamming\n$\\phi=0.85$", e["frac_ext_IS"], e["vib_chi_qT"], e["vib_chi_qT_se"], e["chi_qT_m1"], e["chi_qT_m1_se"]))
    if bar_items:
        xs = np.arange(len(bar_items))
        lbls = [b[0] for b in bar_items]
        vibs = [b[2] if np.isfinite(b[2]) else 0.0 for b in bar_items]
        vibs_se = [b[3] if np.isfinite(b[2]) else 0.0 for b in bar_items]
        m4s = [b[4] for b in bar_items]
        m4s_se = [b[5] for b in bar_items]
        exts = [b[1] * 100.0 if np.isfinite(b[1]) else 0.0 for b in bar_items]
        ax.bar(xs - 0.22, vibs, yerr=vibs_se, width=0.22, color="C0", capsize=3, label="IS-subtracted $\\chi_{\\rm vib}$")
        ax.bar(xs, m4s, yerr=m4s_se, width=0.22, color="C2", capsize=3, label="Masked $\\chi_{q_T}$ ($r=3.5$ / core)")
        ax2 = ax.twinx()
        ax2.bar(xs + 0.22, exts, width=0.22, color="C3", alpha=0.8, label="Extended IS pairs $f_{\\rm ext}$ (%)")
        ax.set_xticks(xs); ax.set_xticklabels(lbls, fontsize=8.5)
        ax.set_ylabel("Susceptibility ($\\chi_{\\rm vib}$ / masked $\\chi_{q_T}$)", color="C0")
        ax2.set_ylabel("Extended IS sub-basin fraction (%)", color="C3")
        ax2.set_ylim(0, 85)
        ax.set_title("(b) Positive control ($\\phi=0.85$) vs away-from-jamming ($N=1000$)")
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=7.2, loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/fig4_positive_control_and_aging.png", dpi=180)
    plt.close(fig)
    print(f"Saved 4 figures to {PLOTS}/")

if __name__ == "__main__":
    main()
