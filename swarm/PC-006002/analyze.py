#!/usr/bin/env python3
"""
analyze.py — Comprehensive statistical analysis & convergence tables for PC-006002
("Does rapid compression of a dilute hard-sphere fluid produce Gardner marginality?")

Reads raw per-sample simulation CSVs from a data directory (default: <script_dir>/data),
computes bootstrap uncertainties (300 resamples over independent disorder realizations),
exact within-sample vs sample-to-sample clone susceptibilities chi_AB (lab-frame q,
drift-filtered cage-relative q_CR, unbounded CR, and backbone), spatial structure factors
S_AB(k), decompression reversibility, ultrametricity z-scores, and in-flight branching.

Writes compact summary CSV files into the output directory (default: <script_dir>).
"""
import glob
import json
import math
import os
import sys
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else os.path.join(SCRIPT_DIR, "data")
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else SCRIPT_DIR
os.makedirs(OUT_DIR, exist_ok=True)


def sigma_bar_over_L(N, phi):
    # For 50:50 binary 1:1.4 HS: phi = (13*pi/72) * N * (sigma_bar/L)^3
    return ((72.0 * phi) / (13.0 * math.pi * N)) ** (1.0 / 3.0)


def fit_oz_xi(n2_vals, sk_vals, N, phi):
    """Fast closed-form Ornstein-Zernike fit: S_AB(k) = 1 + A / (1 + (k*xi)^2), k in 1/sigma_bar."""
    sb = sigma_bar_over_L(N, phi)
    ks = 2.0 * math.pi * np.sqrt(np.array(n2_vals, dtype=float)) * sb
    ys = np.array(sk_vals, dtype=float)
    exc = ys - 1.0
    if exc[0] <= 0.08:
        return 0.0, float(ys[0])
    # Fit 1/exc = c0 + c1 * k^2 over shells where exc > 0.05 (fast, exact weighted least squares!)
    mask = exc > 0.05
    if np.sum(mask) >= 2:
        x = ks[mask] ** 2
        y = 1.0 / exc[mask]
        w = exc[mask] ** 2  # weight by excess^2 (equivalent to unweighted Lorentzian fit near peak!)
        W = np.sum(w)
        mx = np.sum(w * x) / W
        my = np.sum(w * y) / W
        denom = np.sum(w * (x - mx) ** 2)
        if denom > 1e-20:
            c1 = np.sum(w * (x - mx) * (y - my)) / denom
            c0 = my - c1 * mx
            if c0 > 0.0 and c1 > 0.0:
                return float(math.sqrt(c1 / c0)), float(1.0 + 1.0 / c0)
    # 2-shell fallback
    if exc[0] > exc[1] > 0.02:
        r = exc[0] / exc[1]
        denom = ks[1]**2 - r * ks[0]**2
        if denom > 0:
            xi = math.sqrt((r - 1.0) / denom)
            return xi, float(1.0 + exc[0] * (1.0 + (ks[0] * xi)**2))
    return 0.0, float(ys[0])


def bootstrap_stat(df_samples, stat_fn, n_boot=300, seed=12345):
    """Fast bootstrap over independent disorder samples using lightweight dict-of-arrays."""
    rng = np.random.default_rng(seed)
    n = len(df_samples)
    cols = {c: df_samples[c].to_numpy() for c in df_samples.columns}
    class ArrView:
        def __init__(self, d): self._d = d
        def __getitem__(self, k): return self._d[k]
        def __len__(self): return len(next(iter(self._d.values())))
    val = stat_fn(ArrView(cols))
    if n < 2:
        return float(val), 0.0
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boots[b] = stat_fn(ArrView({c: a[idx] for c, a in cols.items()}))
    return float(val), float(np.std(boots, ddof=1))


def summarize_thermal(prefix, cw_sel=None):
    pfile = f"{prefix}_pairs.csv"
    if not os.path.exists(pfile):
        return None
    df = pd.read_csv(pfile)
    if df.empty:
        return None
    if cw_sel is None:
        cw_sel = int(df["cw"].max())
    sub = df[df["cw"] == cw_sel].copy()
    if sub.empty:
        return None

    rows = []
    n2_shells = [1, 2, 3, 4, 5, 6]
    for zi, grp in sub.groupby("z_idx"):
        N = int(grp["N"].iloc[0])
        phi_m = float(grp["phi"].mean())
        Z_m = float(grp["Z_snap"].mean())
        Z_end = float(grp["Z_end"].mean())
        ns = len(grp)

        def chi_in_fn(g, vcol, icol, scale_bb=False):
            neff = (g["N"] * g["frac_bb"]).mean() if scale_bb else N
            denom = g[icol].mean()
            return float(neff * g[vcol].mean() / denom) if denom > 1e-30 else 0.0

        def chi_tot_fn(g, mcol, vcol, icol, scale_bb=False):
            neff = (g["N"] * g["frac_bb"]).mean() if scale_bb else N
            denom = g[icol].mean()
            if denom <= 1e-30:
                return 0.0
            v_in = g[vcol].mean()
            v_s2s = g[mcol].var(ddof=1) if len(g) > 1 else 0.0
            return float(neff * (v_in + v_s2s) / denom)

        chi_D_in, chi_D_in_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "Delta_ab_var_in", "Delta_ab_i_var"))
        chi_D_tot, chi_D_tot_se = bootstrap_stat(grp, lambda g: chi_tot_fn(g, "Delta_ab_mean", "Delta_ab_var_in", "Delta_ab_i_var"))
        chi_bb_in, chi_bb_in_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "Delta_ab_bb_var_in", "Delta_ab_bb_i_var", True))
        chi_bb_tot, chi_bb_tot_se = bootstrap_stat(grp, lambda g: chi_tot_fn(g, "Delta_ab_bb_mean", "Delta_ab_bb_var_in", "Delta_ab_bb_i_var", True))
        chi_q_in, chi_q_in_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "q_ab_var_in", "q_ab_i_var"))
        chi_q_tot, chi_q_tot_se = bootstrap_stat(grp, lambda g: chi_tot_fn(g, "q_ab_mean", "q_ab_var_in", "q_ab_i_var"))
        chi_q_disj, chi_q_disj_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "disj_q_var_in", "q_ab_i_var"))
        chi_CR_in, chi_CR_in_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "Delta_ab_CR_var_in", "Delta_ab_CR_i_var"))
        has_qcr = "q_ab_CR_var_in" in grp.columns
        if has_qcr:
            chi_qCR_in, chi_qCR_in_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "q_ab_CR_var_in", "q_ab_CR_i_var"))
            chi_qCR_tot, chi_qCR_tot_se = bootstrap_stat(grp, lambda g: chi_tot_fn(g, "q_ab_CR_mean", "q_ab_CR_var_in", "q_ab_CR_i_var"))
            chi_qCR_disj, chi_qCR_disj_se = bootstrap_stat(grp, lambda g: chi_in_fn(g, "disj_qCR_var_in", "q_ab_CR_i_var"))
            sk_qcr1_m, sk_qcr1_se = bootstrap_stat(grp, lambda g: float(g["Sk_qCR_1"].mean()))
        else:
            chi_qCR_in = chi_qCR_in_se = chi_qCR_tot = chi_qCR_tot_se = chi_qCR_disj = chi_qCR_disj_se = np.nan
            sk_qcr1_m = sk_qcr1_se = np.nan

        # Spatial structure factors & OZ correlation length
        sk_q = [float(grp[f"Sk_q_{n2}"].mean()) for n2 in n2_shells]
        sk_bb = [float(grp[f"Sk_bb_{n2}"].mean()) for n2 in n2_shells]
        sk_D = [float(grp[f"Sk_D_{n2}"].mean()) for n2 in n2_shells]
        sk_q1_m, sk_q1_se = bootstrap_stat(grp, lambda g: float(g["Sk_q_1"].mean()))
        sk_bb1_m, sk_bb1_se = bootstrap_stat(grp, lambda g: float(g["Sk_bb_1"].mean()))

        def xi_q_fn(g):
            vals = [float(g[f"Sk_q_{n2}"].mean()) for n2 in n2_shells]
            return fit_oz_xi(n2_shells, vals, N, float(g["phi"].mean()))[0]

        def xi_bb_fn(g):
            vals = [float(g[f"Sk_bb_{n2}"].mean()) for n2 in n2_shells]
            return fit_oz_xi(n2_shells, vals, N, float(g["phi"].mean()))[0]

        xi_q, xi_q_se = bootstrap_stat(grp, xi_q_fn, n_boot=200)
        xi_bb, xi_bb_se = bootstrap_stat(grp, xi_bb_fn, n_boot=200)

        D_m = float(grp["Delta"].mean())
        Dab_m = float(grp["Delta_ab_mean"].mean())
        Dbb_m = float(grp["Delta_bb"].mean())
        Dab_bb_m = float(grp["Delta_ab_bb_mean"].mean())
        ratio_m, ratio_se = bootstrap_stat(grp, lambda g: float(g["Delta_ab_mean"].mean() / max(g["Delta"].mean(), 1e-30)))
        ratio_bb_m, ratio_bb_se = bootstrap_stat(grp, lambda g: float(g["Delta_ab_bb_mean"].mean() / max(g["Delta_bb"].mean(), 1e-30)))

        # Also get short-time vibrational cage size Delta(cw=16) for same (z_idx)
        sub16 = df[(df["cw"] == 16) & (df["z_idx"] == zi)]
        D_16 = float(sub16["Delta"].mean()) if not sub16.empty else np.nan
        F_16 = float(sub16["F_tw"].mean()) if not sub16.empty else np.nan
        F_m = float(grp["F_tw"].mean())

        rows.append({
            "scheme": grp["scheme"].iloc[0],
            "N": N,
            "phi_eq": float(grp["phi_eq"].iloc[0]),
            "p1": float(grp["p1"].iloc[0]),
            "p2": float(grp["p2"].iloc[0]),
            "cw": cw_sel,
            "Ns": ns,
            "z_idx": int(zi),
            "phi": phi_m,
            "L_over_sig": 1.0 / sigma_bar_over_L(N, phi_m),
            "Z_snap": Z_m,
            "Z_end": Z_end,
            "Z_relax_frac": (Z_m - Z_end) / max(Z_m, 1.0),
            "frac_large": float(grp["frac_large"].mean()),
            "Delta_16": D_16,
            "Delta": D_m,
            "Delta_ab": Dab_m,
            "Dab_over_D": ratio_m,
            "Dab_over_D_se": ratio_se,
            "Dab_over_D16": Dab_m / max(D_16, 1e-30) if not np.isnan(D_16) else np.nan,
            "Dbb_over_D": ratio_bb_m,
            "Dbb_over_D_se": ratio_bb_se,
            "frac_bb": float(grp["frac_bb"].mean()),
            "F_16": F_16,
            "F_tw": F_m,
            "dF_tw": F_m - F_16 if not np.isnan(F_16) else np.nan,
            "chi_D_in": chi_D_in, "chi_D_in_se": chi_D_in_se,
            "chi_D_tot": chi_D_tot, "chi_D_tot_se": chi_D_tot_se,
            "chi_bb_in": chi_bb_in, "chi_bb_in_se": chi_bb_in_se,
            "chi_bb_tot": chi_bb_tot, "chi_bb_tot_se": chi_bb_tot_se,
            "chi_q_in": chi_q_in, "chi_q_in_se": chi_q_in_se,
            "chi_q_tot": chi_q_tot, "chi_q_tot_se": chi_q_tot_se,
            "chi_q_disj": chi_q_disj, "chi_q_disj_se": chi_q_disj_se,
            "chi_CR_in": chi_CR_in, "chi_CR_in_se": chi_CR_in_se,
            "chi_qCR_in": chi_qCR_in, "chi_qCR_in_se": chi_qCR_in_se,
            "chi_qCR_tot": chi_qCR_tot, "chi_qCR_tot_se": chi_qCR_tot_se,
            "chi_qCR_disj": chi_qCR_disj, "chi_qCR_disj_se": chi_qCR_disj_se,
            "Sk_qCR_1": sk_qcr1_m, "Sk_qCR_1_se": sk_qcr1_se,
            "Sk_q_1": sk_q1_m, "Sk_q_1_se": sk_q1_se,
            "Sk_q_2": sk_q[1], "Sk_q_3": sk_q[2], "Sk_q_4": sk_q[3],
            "Sk_bb_1": sk_bb1_m, "Sk_bb_1_se": sk_bb1_se,
            "Sk_bb_2": sk_bb[1], "Sk_D_1": sk_D[0],
            "xi_q": xi_q, "xi_q_se": xi_q_se,
            "xi_bb": xi_bb, "xi_bb_se": xi_bb_se,
        })
    return pd.DataFrame(rows)


def summarize_decomp(prefix):
    dfile = f"{prefix}_decomp.csv"
    if not os.path.exists(dfile):
        return None
    df = pd.read_csv(dfile)
    if df.empty:
        return None
    rows = []
    for zi, g in df.groupby("z_idx"):
        r_dec, r_dec_se = bootstrap_stat(g, lambda x: float(x["Dab_dec"].mean() / max(x["Dab_ref"].mean(), 1e-30)))
        r_bb, r_bb_se = bootstrap_stat(g, lambda x: float(x["Dab_bb_dec"].mean() / max(x["Dab_bb_ref"].mean(), 1e-30)))
        q_rec, q_rec_se = bootstrap_stat(g, lambda x: float(x["q_dec"].mean() / max(x["q_ref"].mean(), 1e-30)))
        rows.append({
            "scheme": g["scheme"].iloc[0],
            "N": int(g["N"].iloc[0]),
            "Ns": len(g),
            "z_idx": int(zi),
            "phi": float(g["phi"].mean()),
            "Z_snap": float(g["Z_snap"].mean()),
            "Z_ref": float(g["Z_ref"].mean()),
            "hi_Dab_D": float(g["Dab_hi"].mean() / max(g["D_hi"].mean(), 1e-30)),
            "Dab_dec_over_ref": r_dec, "Dab_dec_over_ref_se": r_dec_se,
            "Dbb_dec_over_ref": r_bb, "Dbb_dec_over_ref_se": r_bb_se,
            "q_hi": float(g["q_hi"].mean()),
            "q_ref": float(g["q_ref"].mean()),
            "q_dec": float(g["q_dec"].mean()),
            "q_dec_over_ref": q_rec, "q_dec_over_ref_se": q_rec_se,
        })
    return pd.DataFrame(rows)


def summarize_um(prefix):
    ufile = f"{prefix}_um.csv"
    if not os.path.exists(ufile):
        return None
    df = pd.read_csv(ufile)
    if df.empty:
        return None
    rows = []
    for zi, g in df.groupby("z_idx"):
        kn_m, kn_se = bootstrap_stat(g, lambda x: float(x["K_norm"].mean()))
        kn0_m = float(g["K_norm_null"].mean())
        diff_m, diff_se = bootstrap_stat(g, lambda x: float((x["K_norm_null"] - x["K_norm"]).mean()))
        # Per-sample z-scores against shuffled null
        z_per_sample = (g["K_norm_null"] - g["K_norm"]) / np.maximum(g["K_norm_null_sd"], 1e-12)
        z_mean = float(z_per_sample.mean())
        z_pooled = float(z_per_sample.sum() / math.sqrt(len(g)))
        row = {
            "scheme": g["scheme"].iloc[0],
            "N": int(g["N"].iloc[0]),
            "Ns": len(g),
            "Nc": int(g["Nc"].iloc[0]),
            "z_idx": int(zi),
            "phi": float(g["phi"].mean()),
            "Z_snap": float(g["Z_snap"].mean()),
            "K_um": float(g["K_um"].mean()),
            "K_um_null": float(g["K_um_null"].mean()),
            "K_norm": kn_m, "K_norm_se": kn_se,
            "K_norm_null": kn0_m,
            "dK_um_gain": diff_m, "dK_um_gain_se": diff_se,
            "z_sample_mean": z_mean,
            "z_pooled": z_pooled,
        }
        if "K_norm_star" in g.columns:
            ks_m, ks_se = bootstrap_stat(g, lambda x: float((x["K_norm_star"] - x["K_norm"]).mean()))
            kb_m, kb_se = bootstrap_stat(g, lambda x: float((x["K_norm_bb_star"] - x["K_norm_bb"]).mean()))
            kc_m, kc_se = bootstrap_stat(g, lambda x: float((x["K_norm_CR_star"] - x["K_norm_CR"]).mean()))
            row.update({
                "K_norm_star": float(g["K_norm_star"].mean()),
                "dK_star_gain": ks_m, "dK_star_gain_se": ks_se,
                "K_norm_bb": float(g["K_norm_bb"].mean()),
                "K_norm_bb_star": float(g["K_norm_bb_star"].mean()),
                "dK_bb_star_gain": kb_m, "dK_bb_star_gain_se": kb_se,
                "K_norm_CR": float(g["K_norm_CR"].mean()),
                "K_norm_CR_star": float(g["K_norm_CR_star"].mean()),
                "dK_CR_star_gain": kc_m, "dK_CR_star_gain_se": kc_se,
            })
        rows.append(row)
    return pd.DataFrame(rows)


def summarize_inflight(csvfile):
    if not os.path.exists(csvfile):
        return None
    df = pd.read_csv(csvfile)
    if df.empty:
        return None
    rows = []
    for zi, g in df.groupby("z_idx"):
        N = int(g["N"].iloc[0])
        dc_m, dc_se = bootstrap_stat(g, lambda x: float(x["D_contact"].mean()))
        dphi_m, dphi_se = bootstrap_stat(g, lambda x: float((math.sqrt(N) * x["phi_J_sd"]).mean()))
        dab_m, dab_se = bootstrap_stat(g, lambda x: float(x["Dab_jam_mean"].mean()))
        dbb_m, dbb_se = bootstrap_stat(g, lambda x: float(x["Dbb_jam_mean"].mean()))
        chi_bb_m, chi_bb_se = bootstrap_stat(
            g, lambda x: float(N * x["Dbb_jam_var_in"].mean() / max(x["Dbb_jam_i_var"].mean(), 1e-30))
        )
        sk1_m, sk1_se = bootstrap_stat(g, lambda x: float(x["Sk_jam_1"].mean()))
        sk2_m = float(g["Sk_jam_2"].mean())
        rows.append({
            "scheme": g["scheme"].iloc[0],
            "N": N,
            "eps": float(g["eps"].iloc[0]),
            "Ns": len(g),
            "z_idx": int(zi),
            "phi_split": float(g["phi_split"].mean()),
            "Z_split": float(g["Z_split"].mean()),
            "phi_J": float(g["phi_J_mean"].mean()),
            "N12_sd_phiJ": dphi_m, "N12_sd_phiJ_se": dphi_se,
            "D_contact": dc_m, "D_contact_se": dc_se,
            "Dab_jam": dab_m, "Dab_jam_se": dab_se,
            "Dbb_jam": dbb_m, "Dbb_jam_se": dbb_se,
            "chi_bb_jam": chi_bb_m, "chi_bb_jam_se": chi_bb_se,
            "Sk_jam_1": sk1_m, "Sk_jam_1_se": sk1_se,
            "Sk_jam_2": sk2_m,
            "z_eff": float(g["z_eff_mean"].mean()),
        })
    return pd.DataFrame(rows)


def main():
    print(f"=== Analyzing PC-006002 data in {DATA_DIR} ===")
    all_th = []
    all_dec = []
    all_um = []
    all_if = []

    for pfile in sorted(glob.glob(os.path.join(DATA_DIR, "*_pairs.csv"))):
        pref = pfile[:-len("_pairs.csv")]
        tag = os.path.basename(pref)
        df_t = summarize_thermal(pref)
        if df_t is not None:
            df_t["tag"] = tag
            all_th.append(df_t)
        df_d = summarize_decomp(pref)
        if df_d is not None:
            df_d["tag"] = tag
            all_dec.append(df_d)
        df_u = summarize_um(pref)
        if df_u is not None:
            df_u["tag"] = tag
            all_um.append(df_u)

    for ifile in sorted(glob.glob(os.path.join(DATA_DIR, "*IF_*.csv"))):
        tag = os.path.basename(ifile)[:-4]
        df_i = summarize_inflight(ifile)
        if df_i is not None:
            df_i["tag"] = tag
            all_if.append(df_i)

    if all_th:
        th = pd.concat(all_th, ignore_index=True)
        th.to_csv(os.path.join(OUT_DIR, "summary_thermal.csv"), index=False)
        print("\n--- THERMAL CLONE PROBING SUMMARY ---")
        for tag, g in th.groupby("tag"):
            print(f"\n[{tag}] (Ns={int(g.Ns.iloc[0])}, N={int(g.N.iloc[0])}, cw={int(g.cw.iloc[0])})")
            for _, r in g.iterrows():
                print(
                    f"  z={int(r.z_idx)} phi={r.phi:.5f} Z={r.Z_snap:6.1f}->{r.Z_end:6.1f} "
                    f"Dab/D={r.Dab_over_D:.2f}+/-{r.Dab_over_D_se:.2f} "
                    f"chi_q(in/tot)=({r.chi_q_in:5.1f}+/-{r.chi_q_in_se:4.1f}/{r.chi_q_tot:5.1f}) "
                    f"chi_bb(in/tot)=({r.chi_bb_in:4.1f}/{r.chi_bb_tot:4.1f}) "
                    f"Sk_q1={r.Sk_q_1:.2f}+/-{r.Sk_q_1_se:.2f} xi_q={r.xi_q:.2f}+/-{r.xi_q_se:.2f} F={r.F_tw:.2f}"
                )

    if all_dec:
        dec = pd.concat(all_dec, ignore_index=True)
        print("\n--- DECOMPRESSION REVERSIBILITY SUMMARY (per-run; pooled summary written by make_figures.py) ---")
        for tag, g in dec.groupby("tag"):
            print(f"\n[{tag}]")
            for _, r in g.iterrows():
                print(
                    f"  z={int(r.z_idx)} Z={r.Z_snap:6.1f}->{r.Z_ref:5.1f} "
                    f"hi(Dab/D)={r.hi_Dab_D:.2f} dec/ref={r.Dab_dec_over_ref:.2f}+/-{r.Dab_dec_over_ref_se:.2f} "
                    f"bb_dec/ref={r.Dbb_dec_over_ref:.2f}+/-{r.Dbb_dec_over_ref_se:.2f} "
                    f"q(hi,ref,dec)=({r.q_hi:.2f},{r.q_ref:.2f},{r.q_dec:.2f})"
                )

    if all_um:
        um = pd.concat(all_um, ignore_index=True)
        um.to_csv(os.path.join(OUT_DIR, "summary_um.csv"), index=False)
        print("\n--- ULTRAMETRICITY SUMMARY (Nc=24) ---")
        for tag, g in um.groupby("tag"):
            print(f"\n[{tag}]")
            for _, r in g.iterrows():
                print(
                    f"  z={int(r.z_idx)} phi={r.phi:.5f} Z={r.Z_snap:6.1f} "
                    f"K_norm={r.K_norm:.4f}+/-{r.K_norm_se:.4f} vs null={r.K_norm_null:.4f} "
                    f"(gain={r.dK_um_gain:+.4f}+/-{r.dK_um_gain_se:.4f}, z_pool={r.z_pooled:+.2f})"
                )

    if all_if:
        inf = pd.concat(all_if, ignore_index=True)
        inf.to_csv(os.path.join(OUT_DIR, "summary_inflight.csv"), index=False)
        print("\n--- IN-FLIGHT PERTURBED BRANCHING SUMMARY ---")
        for tag, g in inf.groupby("tag"):
            print(f"\n[{tag}]")
            for _, r in g.iterrows():
                print(
                    f"  z={int(r.z_idx)} phi_s={r.phi_split:.5f} Z_s={r.Z_split:6.1f} "
                    f"D_c={r.D_contact:.3f}+/-{r.D_contact_se:.3f} "
                    f"N^1/2*sd_phiJ={r.N12_sd_phiJ:.4f} "
                    f"Dbb_jam={r.Dbb_jam:.2e} chi_bb_jam={r.chi_bb_jam:.2f}+/-{r.chi_bb_jam_se:.2f} "
                    f"Sk1={r.Sk_jam_1:.2f}+/-{r.Sk_jam_1_se:.2f} z_eff={r.z_eff:.2f}"
                )

    # Benchmark CM onset & optimizer convergence
    for bfile in sorted(glob.glob(os.path.join(DATA_DIR, "bench_cm_*.csv"))):
        bdf = pd.read_csv(bfile)
        print(f"\n--- {os.path.basename(bfile)} ---")
        for (peq, a, t), g in bdf.groupby(["phi_eq", "alpha", "tau"]):
            print(
                f"  phi_eq={peq:.2f} a={a:.2f} tau={t:.1f} Ns={len(g)} "
                f"phi_J={g.phi_J.mean():.5f}+/-{g.phi_J.std(ddof=1)/math.sqrt(len(g)):.5f} "
                f"phi_G_rat={g.phi_G_ratio.mean():.5f} phi_G_cap={g.phi_G_cap.mean():.5f} "
                f"z_eff={g.z_eff.mean():.2f}"
            )


if __name__ == "__main__":
    main()
