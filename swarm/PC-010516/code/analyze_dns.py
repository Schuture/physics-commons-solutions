"""
Post-process PC-010516 HIT DNS runs + slanted-gravity settling-droplet RDF runs,
combine with Buaria & Sreenivasan (2020, arXiv:2004.06274) spectra (R_lambda = 140..1300),
Ireland, Bragg & Collins (2016, arXiv:1507.07022, Fig. 25, Fr = 0.052, R_lambda = 90..398)
spherical-harmonic clustering anisotropy, and exact analytical theory (theory_results.json).
Generates summary CSVs/JSONs and a 6-panel publication-grade figure.
"""
import glob, json, math, os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import j0
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
HIT_DIR = DATA_DIR / "hit_runs"
RDF_DIR = DATA_DIR / "rdf_runs"
DG_DIR = DATA_DIR / "drop_grad_runs"
FIG_DIR = BASE_DIR / "figs"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def block_boot_se(x, nboot=2000, block_len=None, seed=42):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 4:
        return float(np.mean(x)), float("nan"), float("nan"), float("nan")
    if block_len is None:
        block_len = max(1, min(n // 5, int(round(n ** (1.0 / 3.0)))))
    rng = np.random.default_rng(seed)
    nblk = int(math.ceil(n / block_len))
    means = np.empty(nboot)
    for b in range(nboot):
        starts = rng.integers(0, n - block_len + 1, size=nblk)
        idx = np.concatenate([np.arange(s, s + block_len) for s in starts])[:n]
        means[b] = np.mean(x[idx])
    return float(np.mean(x)), float(np.std(means, ddof=1)), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def spherical_harmonics_from_bins(sub_df, col="g"):
    """Compute orthonormal spherical-harmonic ratios C_2^0/C_0^0 and C_4^0/C_0^0
    using Y_{2l}^0(theta) = sqrt(4l+1) P_{2l}(cos theta) (Y_0^0 = 1, matching IBC16 Fig. 25).
    Also computes the l<=4 reconstructed band ratio g(|cos|>0.8)/g(|cos|<0.2) as a truncation check."""
    gm = sub_df.groupby(["cos_lo", "cos_hi"], as_index=False)[col].mean().sort_values("cos_lo")
    a = gm["cos_lo"].to_numpy(dtype=float)
    b = gm["cos_hi"].to_numpy(dtype=float)
    dmu = b - a
    p2_avg = 0.5 * ((b**3 - a**3) - (b - a)) / dmu
    p4_avg = (1.0 / 8.0) * (7.0 * (b**5 - a**5) - 10.0 * (b**3 - a**3) + 3.0 * (b - a)) / dmu
    gv = gm[col].to_numpy(dtype=float)
    c0 = float(np.sum(gv * dmu))
    if c0 <= 0:
        return float("nan"), float("nan"), float("nan")
    c2 = float(np.sum(gv * math.sqrt(5.0) * p2_avg * dmu) / c0)
    c4 = float(np.sum(gv * 3.0 * p4_avg * dmu) / c0)
    # Reconstruct band ratio from l = 0, 2, 4 modes alone (exact bin averages of P_2, P_4 on [0.8,1] and [0,0.2])
    gv_rec = 1.0 + c2 * math.sqrt(5.0) * 0.72 + c4 * 3.0 * 0.2664
    gh_rec = 1.0 + c2 * math.sqrt(5.0) * (-0.48) + c4 * 3.0 * 0.3264
    return c2, c4, gv_rec / gh_rec


def main():
    runs = sorted([
        os.path.basename(p) for p in glob.glob(str(HIT_DIR / "*"))
        if os.path.isfile(os.path.join(p, "meta.json"))
    ])
    print("Found HIT DNS runs:", runs)
    rows = []
    for run in runs:
        d = str(HIT_DIR / run)
        with open(os.path.join(d, "meta.json")) as f:
            m = json.load(f)
        diag = pd.read_csv(os.path.join(d, "diag_series.csv"))
        corr = pd.read_csv(os.path.join(d, "corr.csv"))
        spec = pd.read_csv(os.path.join(d, "spectrum.csv"))

        lc_s_m, lc_s_se, _, _ = block_boot_se(diag["Lc_spec_eta"])
        lc_r_m, lc_r_se, _, _ = block_boot_se(diag["Lc_real_eta"])
        f4_m, f4_se, _, _     = block_boot_se(diag["F4_long"])
        f4p_m, f4p_se, _, _   = block_boot_se(diag["F4_perp"])
        s3_m, s3_se, _, _     = block_boot_se(diag["S3_long"])
        re_m, re_se, _, _     = block_boot_se(diag["Re_lambda"])

        r = corr["r"].to_numpy()
        eta = m["eta"]
        C11 = corr["C11"].to_numpy()
        C12 = corr["C12"].to_numpy()
        K11 = corr["K4_11"].to_numpy()
        K12 = corr["K4_12"].to_numpy()
        g11v = float(C11[0])
        g12v = float(C12[0])
        cum11 = K11 - g11v**2 - 2.0 * C11**2
        cum12 = K12 - g12v**2 - 2.0 * C12**2
        red11 = 2.0 * C11**2
        red12 = 2.0 * C12**2
        m10 = (r / eta) <= 10.0
        I_cum11 = float(np.trapezoid(cum11[m10], r[m10])) / (g11v**2 * eta)
        I_red11 = float(np.trapezoid(red11[m10], r[m10])) / (g11v**2 * eta)
        I_cum12 = float(np.trapezoid(cum12[m10], r[m10])) / (g12v**2 * eta)
        I_red12 = float(np.trapezoid(red12[m10], r[m10])) / (g12v**2 * eta)
        I_cum11_full = float(np.trapezoid(cum11, r)) / (g11v**2 * eta)
        I_cum12_full = float(np.trapezoid(cum12, r)) / (g12v**2 * eta)
        I_red11_full = float(np.trapezoid(red11, r)) / (g11v**2 * eta)
        I_red12_full = float(np.trapezoid(red12, r)) / (g12v**2 * eta)
        Kp = corr["K4perp"].to_numpy()
        gpm = float(corr["Cperp"].to_numpy()[0])
        I_kp = float(np.trapezoid((Kp - gpm**2)[m10], r[m10])) / (gpm**2 * eta)
        F4_11_ax = float(K11[0] / (g11v**2))
        F4_12_ax = float(K12[0] / (g12v**2))
        Call = corr["Call"].to_numpy()
        Lc_all = float(np.trapezoid(Call, r)) / Call[0]
        k11_m, k11_se, _, _ = block_boot_se(diag["K4_11_int"])
        k12_m, k12_se, _, _ = block_boot_se(diag["K4_12_int"])
        kp_m, kp_se, _, _   = block_boot_se(diag["K4perp_int"])
        k_sh = spec["k"].to_numpy()
        Ek = spec["E_k"].to_numpy()
        mk = k_sh >= 1
        k_sh, Ek = k_sh[mk], Ek[mk]
        Lc_shell = (5.0 * math.pi / 8.0) * float(np.sum(k_sh * Ek) / np.sum(k_sh**2 * Ek)) / eta
        ug, wug = np.polynomial.legendre.leggauss(64)
        def dns_Lc_drop(ell_g_eta):
            eg = ell_g_eta * eta
            C0 = 0.0; Id = 0.0
            for kv, ev in zip(k_sh, Ek):
                a = kv * eg
                umax = math.atan(a)
                u = 0.5 * umax * (ug + 1.0); wu = 0.5 * umax * wug
                muv = np.tan(u) / a
                C0 += kv**2 * ev * float(np.sum(wu * (1.0 - muv**4)) / a)
                Id += kv * ev * float(np.sum(wu * np.sqrt(np.maximum(0.0, 1.0 - muv**2)) * (1.0 + muv**2)) / a)
            I1 = float(np.sum(k_sh * Ek))
            return (Id / C0) / eta, (0.5 * math.pi * I1 / C0) / eta
        lc_d20, lz_d20 = dns_Lc_drop(20.0)
        lc_d30, lz_d30 = dns_Lc_drop(30.0)

        rows.append({
            "run": run, "N": m["N"], "nu": m["nu"],
            "Re_lambda": m["Re_lambda"], "Re_lambda_se": re_se,
            "kmax_eta": m["kmax_eta"], "L_int_over_eta": m["L_int"] / eta,
            "T_prod_over_TL": m["T_prod"] / m["T_L"],
            "n_corr_samples": m["n_corr_samples"],
            "Lc_spec_eta": m["Lc_spec_over_eta"], "Lc_spec_eta_se": lc_s_se,
            "Lc_shell_eta": Lc_shell,
            "Lc_real_eta": m["Lc_real_over_eta"], "Lc_real_eta_se": lc_r_se,
            "Lc_all_over_Lc_perp": (Lc_all / eta) / m["Lc_real_over_eta"],
            "c0_spec": m["c0_spec"],
            "S3_long": m["S3_long"], "S3_se": s3_se,
            "F4_long": m["F4_long"], "F4_long_se": f4_se, "F4_11_ax": F4_11_ax,
            "F4_perp": m["F4_perp"], "F4_perp_se": f4p_se, "F4_12_ax": F4_12_ax,
            "I_cum11": I_cum11, "I_cum11_full": I_cum11_full, "I_cum11_se": k11_se, "I_red11": I_red11, "R4_11": I_cum11 / I_red11, "R4_11_full": I_cum11_full / I_red11_full,
            "I_cum12": I_cum12, "I_cum12_full": I_cum12_full, "I_cum12_se": k12_se, "I_red12": I_red12, "R4_12": I_cum12 / I_red12, "R4_12_full": I_cum12_full / I_red12_full,
            "I_kp": I_kp, "I_kp_se": kp_se,
            "Lc_drop20_eta": lc_d20, "Lz_drop20_eta": lz_d20,
            "Lc_drop30_eta": lc_d30, "Lz_drop30_eta": lz_d30,
        })
    df = pd.DataFrame(rows).sort_values(["Re_lambda", "N"])
    df.to_csv(DATA_DIR / "dns_summary.csv", index=False)
    print(df[["run", "Re_lambda", "L_int_over_eta", "kmax_eta", "Lc_spec_eta", "Lc_real_eta",
              "S3_long", "F4_long", "F4_perp", "I_cum11", "I_cum12", "R4_11", "R4_12"]].to_string(index=False))

    # Power-law fits (primary 4-run set Re20..Re58, plus excess flatness & isotropic-only 3-run check)
    fit_df = df[(df["Re_lambda"] > 16.0) & (~df["run"].str.contains("_conv|_dt2"))].copy()
    fits = {}
    if len(fit_df) >= 3:
        lr = np.log(fit_df["Re_lambda"].to_numpy())
        for col in ["Lc_spec_eta", "F4_long", "F4_perp", "I_cum11", "I_cum12", "I_kp", "R4_11", "R4_12"]:
            vals = fit_df[col].to_numpy()
            if np.all(vals > 0):
                b, a = np.polyfit(lr, np.log(vals), 1)
                resid = np.log(vals) - (a + b * lr)
                s2 = np.sum(resid**2) / max(1, len(lr) - 2)
                se_b = math.sqrt(s2 / np.sum((lr - lr.mean())**2))
                fits[col] = {"slope": float(b), "se": float(se_b), "intercept": float(a)}
                print(f"Fit {col:12s} ~ Re_lambda^({b:+.3f} ± {se_b:.3f})  [n={len(fit_df)}]")
        for col, name in [("F4_long", "F4_long_minus_3"), ("F4_perp", "F4_perp_minus_3")]:
            vals = fit_df[col].to_numpy() - 3.0
            b, a = np.polyfit(lr, np.log(vals), 1)
            fits[name] = {"slope": float(b), "intercept": float(a)}
        iso_df = df[df["run"].isin(["Re32_N96_conv", "Re46_N96", "Re58_N128"])].copy()
        lr3 = np.log(iso_df["Re_lambda"].to_numpy())
        fits["isotropic_3run_slopes"] = {
            col: float(np.polyfit(lr3, np.log(iso_df[col].to_numpy()), 1)[0])
            for col in ["Lc_spec_eta", "F4_long", "F4_perp", "I_cum11", "I_cum12"]
        }
    with open(DATA_DIR / "dns_fits.json", "w") as f:
        json.dump(fits, f, indent=2)

    # Settling RDF summary + spherical harmonic decomposition
    rdf_files = sorted([
        rf for rf in glob.glob(str(RDF_DIR / "rdf_*.csv"))
        if not rf.endswith(".series.csv") and os.path.basename(rf) != "rdf_summary.csv"
    ])
    rdf_summary = []
    re50_stationarity = {}
    for rf in rdf_files:
        hdr = open(rf).readline().strip()
        d = pd.read_csv(rf, comment="#")
        meta = dict(kv.split("=") for kv in hdr.lstrip("# ").split() if "=" in kv)
        # Power-law exponent alpha_fit over 0.5 <= r/eta <= 4.0
        g_rad = d.groupby("r_over_eta", as_index=False)["g"].mean()
        sub_a = g_rad[(g_rad["r_over_eta"] >= 0.5) & (g_rad["r_over_eta"] <= 4.0)]
        alpha_fit = float(-np.polyfit(np.log(sub_a["r_over_eta"]), np.log(sub_a["g"]), 1)[0])

        ser_path = rf + ".series.csv"
        boot_se_13 = float("nan")
        boot_se_05 = float("nan")
        if os.path.isfile(ser_path):
            ser = pd.read_csv(ser_path)
            if len(ser) >= 8:
                gh_s = ser["g_hor_1_3"].to_numpy()
                gv_s = ser["g_ver_1_3"].to_numpy()
                n_s = len(ser)
                bl = max(1, min(n_s // 5, int(round(n_s ** (1.0 / 3.0)))))
                nblk = int(math.ceil(n_s / bl))
                rng = np.random.default_rng(123)
                ratios_13 = np.empty(2000)
                ratios_05 = np.empty(2000)
                gh05_s = ser["g_hor_05_15"].to_numpy()
                gv05_s = ser["g_ver_05_15"].to_numpy()
                for b in range(2000):
                    starts = rng.integers(0, n_s - bl + 1, size=nblk)
                    idx = np.concatenate([np.arange(s, s + bl) for s in starts])[:n_s]
                    mh = np.mean(gh_s[idx]); mv = np.mean(gv_s[idx])
                    ratios_13[b] = mv / mh if mh > 0 else float("nan")
                    mh05 = np.mean(gh05_s[idx]); mv05 = np.mean(gv05_s[idx])
                    ratios_05[b] = mv05 / mh05 if mh05 > 0 else float("nan")
                boot_se_13 = float(np.nanstd(ratios_13, ddof=1))
                boot_se_05 = float(np.nanstd(ratios_05, ddof=1))
                if os.path.basename(rf) == "rdf_Re50_N96_az1_Fr005.csv":
                    h1, h2 = ser.iloc[:n_s // 2], ser.iloc[n_s // 2:]
                    q1, q4 = ser.iloc[:n_s // 4], ser.iloc[3 * n_s // 4:]
                    re50_stationarity = {
                        "n_samples": int(n_s),
                        "ratio_half1": float(h1["g_ver_1_3"].mean() / h1["g_hor_1_3"].mean()),
                        "ratio_half2": float(h2["g_ver_1_3"].mean() / h2["g_hor_1_3"].mean()),
                        "ratio_mean": float(ser["g_ver_1_3"].mean() / ser["g_hor_1_3"].mean()),
                        "ratio_q1": float(q1["g_ver_1_3"].mean() / q1["g_hor_1_3"].mean()),
                        "ratio_q4": float(q4["g_ver_1_3"].mean() / q4["g_hor_1_3"].mean()),
                        "g_ver_1_3_h1": float(h1["g_ver_1_3"].mean()),
                        "g_ver_1_3_h2": float(h2["g_ver_1_3"].mean()),
                        "g_hor_1_3_h1": float(h1["g_hor_1_3"].mean()),
                        "g_hor_1_3_h2": float(h2["g_hor_1_3"].mean()),
                        "g_ver_05_15_h1": float(h1["g_ver_05_15"].mean()),
                        "g_ver_05_15_h2": float(h2["g_ver_05_15"].mean()),
                    }

        for label, rlo, rhi in [("0.5-1.5eta", 0.5, 1.5), ("1.0-3.0eta", 1.0, 3.0), ("2.0-5.0eta", 2.0, 5.0)]:
            sub = d[(d["r_over_eta"] >= rlo) & (d["r_over_eta"] <= rhi)]
            if len(sub) == 0: continue
            gh = sub[sub["cos_lo"] < 0.2]
            gv = sub[sub["cos_lo"] >= 0.8]
            g_hor = float(gh["g"].mean())
            g_ver = float(gv["g"].mean())
            g_all = float(sub["g"].mean())
            gh_exp = float((gh["counts"] / gh["g"]).sum())
            gv_exp = float((gv["counts"] / gv["g"]).sum())
            g_hor_vw = float(gh["counts"].sum()) / gh_exp if gh_exp > 0 else float("nan")
            g_ver_vw = float(gv["counts"].sum()) / gv_exp if gv_exp > 0 else float("nan")
            ratio_vw = g_ver_vw / g_hor_vw if g_hor_vw > 0 else float("nan")
            g_hor1, g_hor2 = float(gh["g_half1"].mean()), float(gh["g_half2"].mean())
            g_ver1, g_ver2 = float(gv["g_half1"].mean()), float(gv["g_half2"].mean())
            cnt_h = float(gh["counts"].sum()); cnt_v = float(gv["counts"].sum())
            ratio = g_ver / g_hor if g_hor > 0 else float("nan")
            r1 = g_ver1 / g_hor1 if g_hor1 > 0 else float("nan")
            r2 = g_ver2 / g_hor2 if g_hor2 > 0 else float("nan")
            se_half = abs(r1 - r2) / 2.0
            se_boot = boot_se_13 if label == "1.0-3.0eta" else (boot_se_05 if label == "0.5-1.5eta" else float("nan"))
            c2, c4, rec_ratio = spherical_harmonics_from_bins(sub, "g")
            c2_h1, c4_h1, _ = spherical_harmonics_from_bins(sub, "g_half1")
            c2_h2, c4_h2, _ = spherical_harmonics_from_bins(sub, "g_half2")
            rdf_summary.append({
                "file": os.path.basename(rf),
                "Nx": int(meta.get("Nx", 0)), "Nz": int(meta.get("Nz", 0)), "az": float(meta.get("az", 1)),
                "Re_lambda": float(meta.get("Re_lam", 0)), "kmax_eta": float(meta.get("kmax_eta", 0)),
                "St": float(meta.get("St", 0)), "Fr": float(meta.get("Fr", 0)), "slant": int(meta.get("slant", 0)),
                "dt": float(meta.get("dt", 0)), "T_pwarm": float(meta.get("T_pwarm", 0)), "T_prod": float(meta.get("T_prod", 0)),
                "vg_dt_eta": float(meta.get("vg_dt_eta", 0)), "ell_g_Lz": float(meta.get("ell_g_Lz", 0)),
                "band": label, "g_hor": g_hor, "g_ver": g_ver, "g_all": g_all, "ratio_v_over_h": ratio,
                "ratio_vol_weighted": ratio_vw,
                "ratio_h1": r1, "ratio_h2": r2, "se_half": se_half, "se_boot": se_boot,
                "cnt_h": cnt_h, "cnt_v": cnt_v, "alpha_fit": alpha_fit,
                "C2_over_C0": c2, "C2_se_half": abs(c2_h1 - c2_h2) / 2.0,
                "C4_over_C0": c4, "C4_se_half": abs(c4_h1 - c4_h2) / 2.0,
                "ratio_l4_recon": rec_ratio,
            })
    rdf_df = pd.DataFrame(rdf_summary)
    if len(rdf_df):
        rdf_df.to_csv(DATA_DIR / "rdf_summary.csv", index=False)
        print("\n=== Settling RDF Summary (1.0-3.0eta) ===")
        print(rdf_df[rdf_df["band"] == "1.0-3.0eta"][[
            "file", "az", "Re_lambda", "Fr", "ratio_v_over_h", "se_boot", "alpha_fit",
            "C2_over_C0", "C2_se_half", "C4_over_C0", "ratio_l4_recon"
        ]].to_string(index=False))

    # Offline analysis of Ireland, Bragg & Collins (2016) Fig. 25 (Fr = 0.052, R_lambda = 90..398)
    ibc_csv = DATA_DIR / "ibc2016_fig25_c2c4.csv"
    ibc_comp = {"re50_series_stationarity": re50_stationarity}
    ibc_df = None
    if ibc_csv.is_file():
        ibc_df = pd.read_csv(ibc_csv)
        ibc_rows = []
        for St in [0.3, 0.5, 1.0, 3.0]:
            for R in [90, 147, 230, 398]:
                s2 = ibc_df[(ibc_df["harmonic"] == "C2_over_C0") & (ibc_df["St"] == St) & (ibc_df["R_lambda"] == R)].sort_values("r_over_eta")
                s4 = ibc_df[(ibc_df["harmonic"] == "C4_over_C0") & (ibc_df["St"] == St) & (ibc_df["R_lambda"] == R)].sort_values("r_over_eta")
                r2, v2 = s2["r_over_eta"].to_numpy(), s2["coeff_ratio"].to_numpy()
                r4, v4 = s4["r_over_eta"].to_numpy(), s4["coeff_ratio"].to_numpy()
                m2 = (r2 >= 1.0) & (r2 <= 3.0)
                m4 = (r4 >= 1.0) & (r4 <= 3.0)
                v2_r0, v4_r0 = float(v2[0]), float(v4[0])
                v2_13, v4_13 = float(np.mean(v2[m2])), float(np.mean(v4[m4]))
                v2_10, v4_10 = float(np.interp(10.0, r2, v2)), float(np.interp(10.0, r4, v4))
                # Reconstruct 1-3eta band ratio and r0 point ratio from l = 0, 2, 4
                gv_b = 1.0 + v2_13 * math.sqrt(5.0) * 0.72 + v4_13 * 3.0 * 0.2664
                gh_b = 1.0 + v2_13 * math.sqrt(5.0) * (-0.48) + v4_13 * 3.0 * 0.3264
                g0 = 1.0 + v2_r0 * math.sqrt(5.0) + v4_r0 * 3.0
                g90 = 1.0 - v2_r0 * math.sqrt(5.0) / 2.0 + v4_r0 * 3.0 * 0.375
                ibc_rows.append({
                    "St": St, "R_lambda": R, "r0_over_eta": float(r2[0]),
                    "C2_over_C0_r0": v2_r0, "C4_over_C0_r0": v4_r0,
                    "C2_over_C0_1_3eta": v2_13, "C4_over_C0_1_3eta": v4_13,
                    "C2_over_C0_r10": v2_10, "C4_over_C0_r10": v4_10,
                    "recon_band_gv_over_gh_1_3eta": float(gv_b / gh_b),
                    "recon_point_g0_over_g90_r0": float(g0 / g90),
                })
        ibc_comp["ibc2016_fig25_table"] = ibc_rows
        # St = 1 local log-log slopes and saturating vs power-law fits (showing R_lambda <= 398 leaves asymptote open)
        st1 = [r for r in ibc_rows if r["St"] == 1.0]
        R_arr = np.array([r["R_lambda"] for r in st1], dtype=float)
        c2_r0 = np.array([r["C2_over_C0_r0"] for r in st1], dtype=float)
        c4_r0 = np.array([r["C4_over_C0_r0"] for r in st1], dtype=float)
        local_slopes = []
        for i in range(len(R_arr) - 1):
            local_slopes.append({
                "interval": f"{int(R_arr[i])}->{int(R_arr[i+1])}",
                "C2_log_slope": float(math.log(c2_r0[i+1] / c2_r0[i]) / math.log(R_arr[i+1] / R_arr[i])),
                "C4_log_slope": float(math.log(c4_r0[i+1] / c4_r0[i]) / math.log(R_arr[i+1] / R_arr[i])),
            })
        b_pl, a_pl = np.polyfit(np.log(R_arr), np.log(c2_r0), 1)
        b_rs, a_rs = np.polyfit(R_arr**(-0.5), c2_r0, 1)
        b_r1, a_r1 = np.polyfit(R_arr**(-1.0), c2_r0, 1)
        ibc_comp["st1_trend_analysis"] = {
            "local_log_slopes": local_slopes,
            "power_law": {
                "slope": float(b_pl),
                "max_abs_resid": float(np.max(np.abs(c2_r0 - np.exp(a_pl + b_pl * np.log(R_arr))))),
                "extrap_1e4": float(math.exp(a_pl + b_pl * math.log(1e4))),
            },
            "saturating_R_inv_sqrt": {
                "a_inf": float(a_rs), "b": float(b_rs),
                "max_abs_resid": float(np.max(np.abs(c2_r0 - (a_rs + b_rs * R_arr**(-0.5))))),
                "val_1e4": float(a_rs + b_rs * 1e-2),
            },
            "saturating_R_inv": {
                "a_inf": float(a_r1), "b": float(b_r1),
                "max_abs_resid": float(np.max(np.abs(c2_r0 - (a_r1 + b_r1 * R_arr**(-1.0))))),
                "val_1e4": float(a_r1 + b_r1 * 1e-4),
            },
        }
        print("\n=== IBC16 (arXiv:1507.07022, Fig. 25, Fr=0.052) St=1 trend ===")
        for r in st1:
            print(f"  R={r['R_lambda']:3d}: C2/C0(1.25)={r['C2_over_C0_r0']:.4f} (1-3eta:{r['C2_over_C0_1_3eta']:.4f}), "
                  f"C4/C0(1.25)={r['C4_over_C0_r0']:.4f}, recon g_v/g_h={r['recon_band_gv_over_gh_1_3eta']:.3f}")
        print("  Local C2 slopes:", [(s["interval"], round(s["C2_log_slope"], 3)) for s in local_slopes])
    ibc19_csv = DATA_DIR / "ibc2016_fig19_wrel_c2.csv"
    if ibc19_csv.is_file():
        f19 = pd.read_csv(ibc19_csv)
        wrel_rows = []
        for St in [0.3, 0.5, 1.0, 3.0]:
            for R in [90, 147, 230, 398]:
                s = f19[(f19["St"] == St) & (f19["R_lambda"] == R)].sort_values("r_over_eta")
                if len(s) == 0:
                    continue
                r = s["r_over_eta"].to_numpy(dtype=float)
                v = s["C2_over_C0_wrel"].to_numpy(dtype=float)
                m13 = (r >= 1.0) & (r <= 3.0)
                wrel_rows.append({
                    "St": St, "R_lambda": R,
                    "r0_over_eta": float(r[0]),
                    "C2_over_C0_r0": float(v[0]),
                    "C2_over_C0_r125": float(np.interp(1.25, r, v)),
                    "C2_over_C0_1_3eta": float(np.mean(v[m13])) if np.any(m13) else float("nan"),
                    "C2_over_C0_r10": float(np.interp(10.0, r, v)),
                })
        ibc_comp["ibc2016_fig19_wrel_table"] = wrel_rows
        print("\n=== IBC16 Fig. 19a (S_{-||}^p relative-velocity anisotropy C2/C0, Fr=0.052) ===")
        for St in [1.0, 3.0]:
            sub = [x for x in wrel_rows if x["St"] == St]
            vals = ", ".join([f"R={x['R_lambda']}:{x['C2_over_C0_r0']:+.4f}({x['C2_over_C0_r125']:+.4f})" for x in sub])
            print(f"  St={St:g} [r=0.25(1.25)eta]: {vals}")
    # Quantitative comparison: setup-control shifts vs. measured Re_lambda ~ 34 -> 49 shift & gap to IBC16 R_lambda = 90
    if len(rdf_df) and "ibc2016_fig25_table" in ibc_comp:
        r13 = rdf_df[rdf_df["band"] == "1.0-3.0eta"].set_index("file")
        r25 = rdf_df[rdf_df["band"] == "2.0-5.0eta"].set_index("file")
        if all(k in r13.index for k in [
            "rdf_Re34_N64_az1_Fr005.csv", "rdf_Re34_N64_az1_Fr005_noslant.csv",
            "rdf_Re34_N64_az2_Fr005.csv", "rdf_Re50_N96_az1_Fr005.csv"
        ]):
            az1 = r13.loc["rdf_Re34_N64_az1_Fr005.csv"]
            nsl = r13.loc["rdf_Re34_N64_az1_Fr005_noslant.csv"]
            az2 = r13.loc["rdf_Re34_N64_az2_Fr005.csv"]
            r50 = r13.loc["rdf_Re50_N96_az1_Fr005.csv"]
            ibc90 = [x for x in ibc_comp["ibc2016_fig25_table"] if x["St"] == 1.0 and x["R_lambda"] == 90][0]
            r50_ser = re50_stationarity.get("ratio_mean", float("nan"))
            az1_25 = r25.loc["rdf_Re34_N64_az1_Fr005.csv"]
            nsl_25 = r25.loc["rdf_Re34_N64_az1_Fr005_noslant.csv"]
            r50_25 = r25.loc["rdf_Re50_N96_az1_Fr005.csv"]
            ibc_comp["dns_setup_vs_Re_comparison"] = {
                "band_1_3eta": {
                    "slant_off_minus_az1_d_ratio": float(nsl["ratio_v_over_h"] - az1["ratio_v_over_h"]),
                    "slant_off_minus_az1_rel_ratio": float(nsl["ratio_v_over_h"] / az1["ratio_v_over_h"] - 1.0),
                    "slant_off_minus_az1_d_ratio_vw": float(nsl["ratio_vol_weighted"] - az1["ratio_vol_weighted"]),
                    "slant_off_minus_az1_rel_ratio_vw": float(nsl["ratio_vol_weighted"] / az1["ratio_vol_weighted"] - 1.0),
                    "slant_off_minus_az1_d_C2": float(nsl["C2_over_C0"] - az1["C2_over_C0"]),
                    "slant_off_minus_az1_rel_C2": float(nsl["C2_over_C0"] / az1["C2_over_C0"] - 1.0),
                    "az2_minus_az1_d_ratio": float(az2["ratio_v_over_h"] - az1["ratio_v_over_h"]),
                    "az2_minus_az1_rel_ratio": float(az2["ratio_v_over_h"] / az1["ratio_v_over_h"] - 1.0),
                    "az2_minus_az1_d_ratio_vw": float(az2["ratio_vol_weighted"] - az1["ratio_vol_weighted"]),
                    "az2_minus_az1_d_C2": float(az2["C2_over_C0"] - az1["C2_over_C0"]),
                    "az2_minus_az1_rel_C2": float(az2["C2_over_C0"] / az1["C2_over_C0"] - 1.0),
                    "Re50_minus_az1_d_ratio": float(r50["ratio_v_over_h"] - az1["ratio_v_over_h"]),
                    "Re50_minus_az1_rel_ratio": float(r50["ratio_v_over_h"] / az1["ratio_v_over_h"] - 1.0),
                    "Re50_minus_az1_d_ratio_vw": float(r50["ratio_vol_weighted"] - az1["ratio_vol_weighted"]),
                    "Re50_minus_az1_rel_ratio_vw": float(r50["ratio_vol_weighted"] / az1["ratio_vol_weighted"] - 1.0),
                    "Re50_series_minus_az1_d_ratio": float(r50_ser - az1["ratio_v_over_h"]),
                    "Re50_series_minus_az1_rel_ratio": float(r50_ser / az1["ratio_v_over_h"] - 1.0),
                    "Re50_minus_az1_d_C2": float(r50["C2_over_C0"] - az1["C2_over_C0"]),
                    "Re50_minus_az1_rel_C2": float(r50["C2_over_C0"] / az1["C2_over_C0"] - 1.0),
                    "Re50_minus_az2_d_ratio": float(r50["ratio_v_over_h"] - az2["ratio_v_over_h"]),
                    "Re50_minus_az2_d_ratio_vw": float(r50["ratio_vol_weighted"] - az2["ratio_vol_weighted"]),
                    "Re50_minus_az2_d_C2": float(r50["C2_over_C0"] - az2["C2_over_C0"]),
                    "IBC90_minus_Re50_d_C2": float(ibc90["C2_over_C0_1_3eta"] - r50["C2_over_C0"]),
                    "IBC90_minus_noslant_d_C2": float(ibc90["C2_over_C0_1_3eta"] - nsl["C2_over_C0"]),
                },
                "band_2_5eta": {
                    "slant_off_minus_az1_d_ratio": float(nsl_25["ratio_v_over_h"] - az1_25["ratio_v_over_h"]),
                    "slant_off_minus_az1_d_C2": float(nsl_25["C2_over_C0"] - az1_25["C2_over_C0"]),
                    "Re50_minus_az1_d_ratio": float(r50_25["ratio_v_over_h"] - az1_25["ratio_v_over_h"]),
                    "Re50_minus_az1_d_C2": float(r50_25["C2_over_C0"] - az1_25["C2_over_C0"]),
                },
            }
            if all(k in r13.index for k in ["rdf_Re53_N96_az1_Fr005.csv", "rdf_Re53_N96_az1_Fr005_noslant.csv"]):
                r53 = r13.loc["rdf_Re53_N96_az1_Fr005.csv"]
                r53_ns = r13.loc["rdf_Re53_N96_az1_Fr005_noslant.csv"]
                ibc_comp["dns_setup_vs_Re_comparison"]["band_1_3eta"].update({
                    "Re53_slant_ratio": float(r53["ratio_v_over_h"]),
                    "Re53_slant_ratio_vw": float(r53["ratio_vol_weighted"]),
                    "Re53_slant_C2": float(r53["C2_over_C0"]),
                    "Re53_noslant_ratio": float(r53_ns["ratio_v_over_h"]),
                    "Re53_noslant_ratio_vw": float(r53_ns["ratio_vol_weighted"]),
                    "Re53_noslant_C2": float(r53_ns["C2_over_C0"]),
                    "Re53_slant_off_minus_on_d_ratio": float(r53_ns["ratio_v_over_h"] - r53["ratio_v_over_h"]),
                    "Re53_slant_off_minus_on_rel_ratio": float(r53_ns["ratio_v_over_h"] / r53["ratio_v_over_h"] - 1.0),
                    "Re53_slant_off_minus_on_d_ratio_vw": float(r53_ns["ratio_vol_weighted"] - r53["ratio_vol_weighted"]),
                    "Re53_slant_off_minus_on_d_C2": float(r53_ns["C2_over_C0"] - r53["C2_over_C0"]),
                    "Re53_slant_off_minus_on_rel_C2": float(r53_ns["C2_over_C0"] / r53["C2_over_C0"] - 1.0),
                    "noslant_Re53_minus_Re35_d_ratio": float(r53_ns["ratio_v_over_h"] - nsl["ratio_v_over_h"]),
                    "noslant_Re53_minus_Re35_d_C2": float(r53_ns["C2_over_C0"] - nsl["C2_over_C0"]),
                    "slant_Re53_minus_Re35_d_ratio": float(r53["ratio_v_over_h"] - az1["ratio_v_over_h"]),
                    "slant_Re53_minus_Re35_d_C2": float(r53["C2_over_C0"] - az1["C2_over_C0"]),
                })
            c13 = ibc_comp["dns_setup_vs_Re_comparison"]["band_1_3eta"]
            print("\n=== Setup-control vs. Re_lambda shift (1-3eta, St=1, Fr=0.05) ===")
            print(f"  Slant off (Re=35.3): d(g_v/g_h)={c13['slant_off_minus_az1_d_ratio']:+.4f} ({c13['slant_off_minus_az1_rel_ratio']*100:+.1f}%), d(C2/C0)={c13['slant_off_minus_az1_d_C2']:+.4f} ({c13['slant_off_minus_az1_rel_C2']*100:+.1f}%)")
            print(f"  Box az=2  (Re=33.8): d(g_v/g_h)={c13['az2_minus_az1_d_ratio']:+.4f} ({c13['az2_minus_az1_rel_ratio']*100:+.1f}%), d(C2/C0)={c13['az2_minus_az1_d_C2']:+.4f} ({c13['az2_minus_az1_rel_C2']*100:+.1f}%)")
            print(f"  Re 35->49 (az=1):    d(g_v/g_h)={c13['Re50_minus_az1_d_ratio']:+.4f} (vw:{c13['Re50_minus_az1_d_ratio_vw']:+.4f}), d(C2/C0)={c13['Re50_minus_az1_d_C2']:+.4f} ({c13['Re50_minus_az1_rel_C2']*100:+.1f}%)")
            print(f"  Re 34(az2)->49:      d(g_v/g_h)={c13['Re50_minus_az2_d_ratio']:+.4f}, d(C2/C0)={c13['Re50_minus_az2_d_C2']:+.4f}; IBC90 - Re50 d(C2/C0)={c13['IBC90_minus_Re50_d_C2']:+.4f}")
            if "Re53_slant_off_minus_on_d_C2" in c13:
                print(f"  Paired Re=53.3 slant off-on: d(g_v/g_h)={c13['Re53_slant_off_minus_on_d_ratio']:+.4f} ({c13['Re53_slant_off_minus_on_rel_ratio']*100:+.1f}%), d(C2/C0)={c13['Re53_slant_off_minus_on_d_C2']:+.4f} ({c13['Re53_slant_off_minus_on_rel_C2']*100:+.1f}%)")
                print(f"  Trend Re 35->53: slanted d(C2/C0)={c13['slant_Re53_minus_Re35_d_C2']:+.4f} vs unslanted d(C2/C0)={c13['noslant_Re53_minus_Re35_d_C2']:+.4f} (SIGN REVERSAL!)")

    with open(DATA_DIR / "ibc2016_comparison.json", "w") as f:
        json.dump(ibc_comp, f, indent=2)

    # Direct 3D DNS verification of FLL22 Eq. (real) (particle-flow velocity gradients)
    dg_metas = sorted(glob.glob(str(DG_DIR / "dg_*_meta.json")))
    dg_summary = []
    dg_curves = []
    if dg_metas:
        mu_g, wmu_g = np.polynomial.legendre.leggauss(128)
        ct_h, wh_g = np.polynomial.legendre.leggauss(12)
        ct_h = 0.2 * 0.5 * (ct_h + 1.0); wh_g = 0.5 * wh_g
        ct_v, wv_g = np.polynomial.legendre.leggauss(12)
        ct_v = 0.8 + 0.2 * 0.5 * (ct_v + 1.0); wv_g = 0.5 * wv_g

        def _half_max(x, y):
            for i in range(len(x) - 1):
                if y[i] >= 0.5 and y[i + 1] < 0.5:
                    return float(x[i] + (0.5 - y[i]) * (x[i + 1] - x[i]) / (y[i + 1] - y[i]))
            return float("nan")

        print("\n=== Direct 3D DNS test of FLL22 Eq. (real) & Riccati slings ===")
        for mp in dg_metas:
            pref = mp[:-len("_meta.json")]
            name = os.path.basename(pref)
            meta = json.load(open(mp))
            spec = pd.read_csv(pref + "_spec.csv")
            corr = pd.read_csv(pref + "_corr.csv")
            k = spec["k"].to_numpy(dtype=float)
            Ek = spec["E_k"].to_numpy(dtype=float)
            eta = meta["eta"]; nu = meta["nu"]; eps = meta["eps_mean"]
            ell_g = meta["ell_g_over_eta"] * eta
            ens_spec = float(np.sum(k**2 * Ek))
            scale_ens = (eps / (2.0 * nu)) / ens_spec

            k2E = (k**2 * Ek)[:, None]
            km = k[:, None] * mu_g[None, :]
            kp = k[:, None] * np.sqrt(1.0 - mu_g[None, :]**2)
            W_h = 0.5 * k2E * ((1.0 - mu_g[None, :]**4) / (1.0 + (km * ell_g)**2)) * wmu_g[None, :]
            C0_eq_raw = float(np.sum(W_h))
            C0_eq_sc = C0_eq_raw * scale_ens
            C0_3d_raw = float(np.sum(0.5 * k2E * (2.0 / (1.0 + (km * ell_g)**2)) * wmu_g[None, :]))
            C0_3d_sc = C0_3d_raw * scale_ens

            def _c_eval(rp, zz):
                return float(np.sum(W_h * j0(kp * rp) * np.cos(km * zz))) / C0_eq_raw

            re = corr["r_over_eta"].to_numpy(dtype=float)
            r_phys = re * eta
            ch_dns = corr["C_hor_norm"].to_numpy(dtype=float)
            cv_dns = corr["C_ver_norm"].to_numpy(dtype=float)
            ch_ax = np.array([_c_eval(r, 0.0) for r in r_phys])
            cv_ax = np.array([_c_eval(0.0, r) for r in r_phys])
            ch_cone = np.array([float(np.sum(wh_g * np.array([_c_eval(r * math.sqrt(1.0 - c*c), r * c) for c in ct_h]))) for r in r_phys])
            cv_cone = np.array([float(np.sum(wv_g * np.array([_c_eval(r * math.sqrt(1.0 - c*c), r * c) for c in ct_v]))) for r in r_phys])

            m15 = re <= 15.0
            rmse_h = float(np.sqrt(np.mean((ch_dns[m15] - ch_cone[m15])**2)))
            rmse_v = float(np.sqrt(np.mean((cv_dns[m15] - cv_cone[m15])**2)))
            row = {
                "run": name,
                "N": meta["N"], "Re_lambda": meta["Re_lambda"],
                "St_actual": meta["St_actual"], "Fr_actual": meta["Fr_actual"],
                "ell_g_over_eta": meta["ell_g_over_eta"],
                "C0_fluid_horiz": meta["C0_fluid_horiz"],
                "C0_fluid_horiz_iso": 0.4 * eps / nu,
                "C0_sig_horiz_dns": meta["C0_sig_horiz"],
                "C0_sig_horiz_eq_raw": C0_eq_raw,
                "C0_sig_horiz_eq_ens": C0_eq_sc,
                "C0_sig_horiz_rel_err_raw": meta["C0_sig_horiz"] / C0_eq_raw - 1.0,
                "C0_sig_horiz_rel_err_ens": meta["C0_sig_horiz"] / C0_eq_sc - 1.0,
                "C0_sig_3d_dns": meta["C0_sig_3d"],
                "C0_sig_3d_eq_raw": C0_3d_raw,
                "C0_sig_3d_eq_ens": C0_3d_sc,
                "sig_horiz_tau_p2": meta["sig_horiz_tau_p2"],
                "r_half_dns_eta": _half_max(re, ch_dns),
                "r_half_cone_eta": _half_max(re, ch_cone),
                "r_half_axis_eta": _half_max(re, ch_ax),
                "z_half_dns_eta": _half_max(re, cv_dns),
                "z_half_cone_eta": _half_max(re, cv_cone),
                "z_half_axis_eta": _half_max(re, cv_ax),
                "rmse_hor_r15": rmse_h,
                "rmse_ver_r15": rmse_v,
                "F4_sig11": meta["F4_sig11"], "F4_sig12": meta["F4_sig12"],
                "F4_s11": meta["F4_s11"], "F4_s12": meta["F4_s12"],
                "n_slings": meta["n_slings"],
                "sling_rate_per_taup": meta["sling_rate_per_taup"],
            }
            dg_summary.append(row)
            dg_curves.append({
                "meta": row, "r_over_eta": re,
                "ch_dns": ch_dns, "ch_cone": ch_cone, "ch_ax": ch_ax,
                "cv_dns": cv_dns, "cv_cone": cv_cone, "cv_ax": cv_ax,
            })
            print(f"  {name}: Re={row['Re_lambda']:.2f}, Fr={row['Fr_actual']:.4f}, ell_g/eta={row['ell_g_over_eta']:.1f} | "
                  f"C0_h DNS={row['C0_sig_horiz_dns']:.3f} vs Eq(real)={C0_eq_raw:.3f} ({row['C0_sig_horiz_rel_err_raw']*100:+.1f}%) | "
                  f"r1/2={row['r_half_dns_eta']:.2f}(cone {row['r_half_cone_eta']:.2f}), "
                  f"z1/2={row['z_half_dns_eta']:.2f}(cone {row['z_half_cone_eta']:.2f}) | "
                  f"F4_sig=({row['F4_sig11']:.2f},{row['F4_sig12']:.2f}) | slings={row['n_slings']} ({row['sling_rate_per_taup']:.2e}/tp)")
        dg_summary.sort(key=lambda d: -d["Fr_actual"])
        dg_curves.sort(key=lambda d: -d["meta"]["Fr_actual"])
        with open(DATA_DIR / "drop_grad_summary.json", "w") as f:
            json.dump(dg_summary, f, indent=2)
        pd.DataFrame(dg_summary).to_csv(DATA_DIR / "drop_grad_summary.csv", index=False)

    # -----------------------------------------------------------------------
    # 6-panel (3x2) summary figure
    # -----------------------------------------------------------------------
    th = json.load(open(DATA_DIR / "theory_results.json"))
    fig, axs = plt.subplots(3, 2, figsize=(11.8, 12.6))

    # Panel (a): Eulerian L_c^{Eul}/eta — finite-R flows vs pure-K41 (C_K=1.58) large-R estimate & IR sensitivity
    ax = axs[0, 0]
    pope = pd.DataFrame(th["pope_Lc_Eul"])
    b20 = pd.DataFrame(th["buaria2020_spectra"])
    ax.plot(pope["R_lambda"], pope["Lc_Eul_eta"], "k--", lw=1.6, label=r"Pope (2000) finite-$R_\lambda$ (slope $+0.096$, $140$–$1300$)")
    ax.errorbar(df["Re_lambda"], df["Lc_spec_eta"], yerr=df["Lc_spec_eta_se"], fmt="o", color="#1f77b4", ms=5.5, capsize=3, label="This HIT DNS (spectral)")
    ax.errorbar(df["Re_lambda"], df["Lc_real_eta"], yerr=df["Lc_real_eta_se"], fmt="s", color="#17becf", ms=4.8, mfc="none", capsize=3, label="This HIT DNS (real-space)")
    ax.plot(b20["R_lambda"], b20["Lc_raw"], "v:", color="#ff7f0e", ms=5.8, label=r"B&S20 raw box ($+0.074$)")
    ax.plot(b20["R_lambda"], b20["Lc_fL_158"], "D-", color="#2ca02c", ms=5.0, lw=1.2, label=r"B&S20 + finite-$R_\lambda$ $f_L$ ($+0.079$)")
    ax.fill_between(b20["R_lambda"], b20["Lc_K41_150"], b20["Lc_MF_036"], color="#d62728", alpha=0.14,
                    label=r"B&S20 IR sens. ($C_K\in[1.5,1.7]$, $\mu_E=0.036$: to $16.24$)")
    ax.plot(b20["R_lambda"], b20["Lc_K41_158"], "^-", color="#d62728", ms=6.5, lw=1.5, label=r"B&S20 pure-K41 ($C_K=1.58$) est. ($-0.001$)")
    R_ref = np.geomspace(70, 1e4, 100)
    ax.plot(R_ref, 15.0 * (R_ref / 70.0)**0.10, "r-.", lw=1.2, alpha=0.85, label=r"Unbounded FLL22 ansatz $15(R_\lambda/70)^{0.1}$")
    ax.axhline(20.0, color="gray", ls=":", lw=1.0)
    ax.text(8500, 18.7, r"$g\tau^2/\eta = 20$ ($Fr=0.05, St=1$)", fontsize=7.4, color="gray", ha="right", va="top")
    ax.set_xscale("log"); ax.set_xlabel(r"$Re_\lambda$"); ax.set_ylabel(r"$L_c^{\mathrm{Eul}} / \eta = 10 c_0$")
    ax.set_title(r"(a) Eulerian $L_c^{\mathrm{Eul}}/\eta$: finite-$R_\lambda$ rise vs. pure-K41 estimate")
    ax.set_ylim(4, 30.5); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=6.3, loc="upper left")

    # Panel (b): Linearized droplet-flow ratio L_c^{drop,int} / g*tau^2 vs Fr (St = 1)
    ax = axs[0, 1]
    dp10 = pd.DataFrame(th["drop_corr_pope_10k"]).dropna(subset=["Fr_St1"])
    dpinf = pd.DataFrame(th["drop_asym_test_xL1e-10"])
    bd = pd.DataFrame(th["drop_corr_buaria"])
    dbsk = pd.DataFrame(th["drop_corr_buaria_R1300_K41_IR"])
    hw = pd.DataFrame(th["drop_half_widths_pope_10k"]).dropna(subset=["r_perp_half_over_ell_g"])
    ax.plot(dp10["Fr_St1"], dp10["Lc_drop_int_over_ell_g"], "o-", color="#1f77b4", ms=4.5, lw=1.6, label=r"Pope $Re_\lambda=10^4$ ($0.85$ at $Fr=0.05$)")
    ax.plot(dbsk["Fr_St1"], dbsk["Lc_drop_int_over_ell_g"], "s--", color="#d62728", ms=4.5, lw=1.3, label=r"B&S20 $R_\lambda=1300$ + K41 IR ($0.91$ at $0.05$)")
    for R, fmt, col in [(1300, "^-", "#2ca02c"), (390, "v:", "#ff7f0e"), (140, "d:", "#9467bd")]:
        sub = bd[bd["R_lambda"] == R].sort_values("Fr_St1")
        ax.plot(sub["Fr_St1"], sub["Lc_drop_int_over_ell_g"], fmt, color=col, ms=4.5, lw=1.2, label=rf"B&S20 $R_\lambda={R}$ ($f_L$)")
    fr_as = np.geomspace(3e-4, 0.1, 100)
    ax.plot(fr_as, th["C_int_K41_analytical_at_10k"] * fr_as**(1.0 / 3.0), "k--", lw=1.3, label=r"$Fr\to 0$ asymptote $C_{\mathrm{int}} Fr^{1/3}$")
    ax.plot(1.0 / hw["ell_g"], hw["r_perp_half_over_ell_g"], "x-.", color="gray", ms=5.0, lw=1.1, label=r"Half-max core $r_{\perp,1/2}/g\tau^2$ (Pope $10^4$)")
    ax.axhline(1.0, color="k", ls=":", lw=1.2)
    ax.text(0.00105, 1.07, r"$L_c^{\mathrm{drop,int}} = g\tau^2$", fontsize=7.3, color="k", ha="left")
    ax.axvline(0.05, color="gray", ls=":", lw=0.9, alpha=0.7)
    ax.text(0.046, 1.24, r"$Fr=0.05$", fontsize=7.3, color="gray", ha="right")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$Fr = \eta / (g\tau^2)$ (for $St = 1$)"); ax.set_ylabel(r"$L_c^{\mathrm{drop,int}} / g\tau^2$")
    ax.set_title(r"(b) Linearized $L_c^{\mathrm{drop,int}}/g\tau^2$ vs. $Fr$ ($St=1$)")
    ax.set_xlim(8e-4, 0.12); ax.set_ylim(0.05, 1.55); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=6.5, loc="lower right")

    # Panel (c): Linearized droplet-flow aspect ratio L_z / L_int vs Re_lambda
    ax = axs[1, 0]
    for eg, col in [(20.0, "#1f77b4"), (30.0, "#2ca02c"), (100.0, "#d62728")]:
        sub = bd[bd["ell_g"] == eg].sort_values("R_lambda")
        ax.plot(sub["R_lambda"], sub["aspect"], "o-", color=col, ms=5.5, label=rf"B&S20 $\ell_g/\eta={int(eg)}$ ($Fr={1/eg:.3g}$)")
        p10_asp = float(dp10[dp10["ell_g_over_eta"] == eg]["aspect_z_over_int"].iloc[0])
        ax.axhline(p10_asp, color=col, ls="--", lw=1.0, alpha=0.65)
    ax.plot([], [], "k--", lw=1.0, alpha=0.65, label=r"Pope (2000) $Re_\lambda=10^4$ limit")
    ax.axhline(1.6, color="k", ls=":", lw=1.2, label=r"Zero-gravity Eulerian baseline ($8/5=1.6$)")
    ax.set_xscale("log"); ax.set_xlabel(r"$Re_\lambda$"); ax.set_ylabel(r"$L_c^{\mathrm{drop},z} / L_c^{\mathrm{drop,int}}$")
    ax.set_title(r"(c) Linearized droplet-flow aspect ratio (Eq. real)")
    ax.set_ylim(1.0, 8.2); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=7.1)

    # Panel (d): 4th-order cumulant & flatness vs Re_lambda (Eq. fsa)
    ax = axs[1, 1]
    ax.errorbar(fit_df["Re_lambda"], fit_df["F4_long"], yerr=fit_df["F4_long_se"], fmt="o-", color="#1f77b4", capsize=3, label=r"$F_4(\partial_x u_x)$")
    ax.errorbar(fit_df["Re_lambda"], fit_df["F4_perp"], yerr=fit_df["F4_perp_se"], fmt="s-", color="#ff7f0e", capsize=3, label=r"$F_4(\partial_y u_x)$")
    ax.errorbar(fit_df["Re_lambda"], fit_df["R4_11"], yerr=fit_df["I_cum11_se"]/fit_df["I_red11"], fmt="^-", color="#2ca02c", capsize=3, label=r"$\mathcal{I}_{\mathrm{cum},11}/\mathcal{I}_{\mathrm{red},11}$")
    ax.errorbar(fit_df["Re_lambda"], fit_df["R4_12"], yerr=fit_df["I_cum12_se"]/fit_df["I_red12"], fmt="v-", color="#d62728", capsize=3, label=r"$\mathcal{I}_{\mathrm{cum},12}/\mathcal{I}_{\mathrm{red},12}$")
    if "F4_long" in fits:
        rr = np.geomspace(15, 100, 50)
        ax.plot(rr, math.exp(fits["F4_long"]["intercept"]) * rr**fits["F4_long"]["slope"], "b--", alpha=0.5, lw=1.0)
        ax.plot(rr, 3.0 * (rr / 18.0)**0.36, "k:", lw=1.2, label=r"She-Leveque $F_4 \propto Re_\lambda^{0.36}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"$Re_\lambda$"); ax.set_ylabel("Flatness / Cumulant-to-Gaussian ratio")
    ax.set_title(r"(d) Non-Gaussianity / 4th-order cumulant (Eq. fsa)")
    ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=7.2)

    # Panel (e): Radial profile of directional RDF anisotropy g(r,0)/g(r,pi/2) vs r/eta
    ax = axs[2, 0]
    style_map = {
        "rdf_Re34_N64_az1_Fr005.csv":         ("o-",  "#1f77b4", r"$Re_\lambda=35, N=64, az=1, Fr=0.05$"),
        "rdf_Re34_N64_dt2_Fr005.csv":         ("s--", "#17becf", r"$Re_\lambda=35, dt/2$"),
        "rdf_Re34_N96_az1_Fr005.csv":         ("^:",  "#2ca02c", r"$Re_\lambda=35, N=96$"),
        "rdf_Re34_N64_az2_Fr005.csv":         ("d-",  "#9467bd", r"$Re_\lambda=34, az=2$ ($L_z=4\pi$)"),
        "rdf_Re34_N64_az1_Fr005_noslant.csv": ("v--", "#d62728", r"$Re_\lambda=35$, no slant"),
        "rdf_Re34_N64_az1_Fr0033.csv":        ("x:",  "#ff7f0e", r"$Re_\lambda=33, Fr=0.033$"),
        "rdf_Re50_N96_az1_Fr005.csv":         ("P-",  "#111111", r"$Re_\lambda=49, N=96, Fr=0.05$"),
        "rdf_Re53_N96_az1_Fr005.csv":         ("*-",  "#8c564b", r"$Re_\lambda=53, N=96$ (seed 104)"),
        "rdf_Re53_N96_az1_Fr005_noslant.csv": ("v:",  "#e377c2", r"$Re_\lambda=53$, no slant"),
    }
    for rf in rdf_files:
        bn = os.path.basename(rf)
        d_r = pd.read_csv(rf, comment="#")
        gh = d_r[d_r["cos_lo"] < 0.2].groupby("r_over_eta", as_index=False)["g"].mean()
        gv = d_r[d_r["cos_lo"] >= 0.8].groupby("r_over_eta", as_index=False)["g"].mean()
        mr = gh.merge(gv, on="r_over_eta", suffixes=("_h", "_v"))
        mr = mr[mr["r_over_eta"] >= 0.5]
        fmt, col, lbl = style_map.get(bn, ("o-", "gray", bn))
        ax.plot(mr["r_over_eta"], mr["g_v"] / mr["g_h"], fmt, color=col, ms=4.2, lw=1.3, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label="Isotropy (=1)")
    ax.set_xscale("log")
    ax.set_xlabel(r"$r / \eta$"); ax.set_ylabel(r"$g(r, |\cos\theta|>0.8)\,/\,g(r, |\cos\theta|<0.2)$")
    ax.set_title(r"(e) This DNS: directional RDF anisotropy & convergence ($St=1$)")
    ax.set_ylim(0.95, 1.68); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=6.6, loc="lower left")

    # Panel (f): Spherical-harmonic clustering anisotropy C_2^0/C_0^0 vs Re_lambda (this DNS + IBC16 Fig. 25)
    ax = axs[2, 1]
    if "ibc2016_fig25_table" in ibc_comp:
        it = pd.DataFrame(ibc_comp["ibc2016_fig25_table"])
        for St, col, mk in [(3.0, "#2ca02c", "^-"), (1.0, "#1f77b4", "o-"), (0.5, "#d62728", "s-"), (0.3, "#555555", "d-")]:
            sub = it[it["St"] == St].sort_values("R_lambda")
            ax.plot(sub["R_lambda"], sub["C2_over_C0_1_3eta"], mk, color=col, ms=5.8, lw=1.5,
                    label=rf"IBC16 $St={St:g}$ ($\mathcal{{C}}_2^0/\mathcal{{C}}_0^0$)")
        sub1 = it[it["St"] == 1.0].sort_values("R_lambda")
        ax.plot(sub1["R_lambda"], sub1["C4_over_C0_1_3eta"], "o--", color="#1f77b4", mfc="none", ms=5.0, lw=1.1,
                label=r"IBC16 $St=1$ ($\mathcal{C}_4^0/\mathcal{C}_0^0$)")
    r_plot = rdf_df[(rdf_df["band"] == "1.0-3.0eta") & (rdf_df["file"].isin([
        "rdf_Re34_N64_az1_Fr005.csv", "rdf_Re34_N64_az2_Fr005.csv",
        "rdf_Re50_N96_az1_Fr005.csv", "rdf_Re53_N96_az1_Fr005.csv"
    ]))].sort_values("Re_lambda")
    ax.errorbar(r_plot["Re_lambda"], r_plot["C2_over_C0"], yerr=r_plot["C2_se_half"], fmt="P", color="#003366",
                ms=7.0, capsize=3, zorder=5, label=r"This DNS $St=1$ slanted ($\mathcal{C}_2^0/\mathcal{C}_0^0$)")
    ax.errorbar(r_plot["Re_lambda"], r_plot["C4_over_C0"], yerr=r_plot["C4_se_half"], fmt="P", color="#003366",
                mfc="none", ms=6.5, capsize=3, zorder=5, label=r"This DNS $St=1$ slanted ($\mathcal{C}_4^0/\mathcal{C}_0^0$)")
    r_ns = rdf_df[(rdf_df["band"] == "1.0-3.0eta") & (rdf_df["file"].isin([
        "rdf_Re34_N64_az1_Fr005_noslant.csv", "rdf_Re53_N96_az1_Fr005_noslant.csv"
    ]))].sort_values("Re_lambda")
    if len(r_ns):
        ax.errorbar(r_ns["Re_lambda"], r_ns["C2_over_C0"], yerr=r_ns["C2_se_half"], fmt="v", color="#d62728",
                    mfc="none", ms=7.2, capsize=3, zorder=6, label=r"This DNS no-slant ctrl ($\mathcal{C}_2^0/\mathcal{C}_0^0$)")
    ax.axhline(0.0, color="k", ls=":", lw=1.0)
    ax.set_xscale("log"); ax.set_xlim(25, 500); ax.set_ylim(-0.01, 0.365)
    ax.set_xlabel(r"$Re_\lambda$"); ax.set_ylabel(r"$\mathcal{C}_{2\ell}^0 / \mathcal{C}_0^0$ ($1 \leq r/\eta \leq 3$)")
    ax.set_title(r"(f) Clustering anisotropy vs. $Re_\lambda$ ($Fr\approx 0.05$): separate setups")
    ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=6.1, loc="upper center", ncol=2, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(FIG_DIR / "pc010516_summary.png", dpi=160)
    print(f"Saved {FIG_DIR / 'pc010516_summary.png'}")

    # Companion 2-panel validation figure for direct 3D DNS test of FLL22 Eq. (real)
    if dg_curves:
        fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6))
        cols_dg = {"dg_Re35_N64_Fr005": "#1f77b4", "dg_Re35_N64_Fr0033": "#2ca02c",
                   "dg_Re35_N64_Fr001": "#d62728", "dg_Re49_N96_Fr005": "#111111"}
        for dc in dg_curves:
            m = dc["meta"]
            if "_dt2" in m["run"]:
                continue
            col = cols_dg.get(m["run"], "#9467bd")
            tag = rf"$Re_\lambda={m['Re_lambda']:.0f}, Fr={m['Fr_actual']:.3f}$"
            m25 = dc["r_over_eta"] <= 25.0
            ax1.plot(dc["r_over_eta"][m25], dc["ch_dns"][m25], "o", color=col, ms=3.3, alpha=0.85, label=tag + " H")
            ax1.plot(dc["r_over_eta"][m25], dc["ch_cone"][m25], "-", color=col, lw=1.3, alpha=0.92)
            ax1.plot(dc["r_over_eta"][m25], dc["cv_dns"][m25], "^", color=col, ms=3.6, mfc="none", alpha=0.92, label=tag + " V")
            ax1.plot(dc["r_over_eta"][m25], dc["cv_cone"][m25], "--", color=col, lw=1.3, alpha=0.92)
        ax1.plot([], [], "k-", lw=1.3, label=r"Eq. (real) $|\cos\theta|<0.2$")
        ax1.plot([], [], "k--", lw=1.3, label=r"Eq. (real) $|\cos\theta|>0.8$")
        ax1.axhline(0.5, color="gray", ls=":", lw=1.0)
        ax1.axhline(0.0, color="k", ls=":", lw=0.8)
        ax1.set_xlabel(r"$r / \eta$"); ax1.set_ylabel(r"$C_{\mathrm{drop}}(r) / C_{\mathrm{drop}}(0)$")
        ax1.set_title(r"(a) Direct 3D DNS vs. FLL22 Eq. (real) ($St \approx 1$)")
        ax1.set_xlim(0, 25); ax1.set_ylim(-0.08, 1.32); ax1.grid(True, alpha=0.25)
        ax1.legend(fontsize=6.1, ncol=2, loc="upper right", framealpha=0.92)

        dg_main = [d for d in dg_summary if "_dt2" not in d["run"]]
        dg_35 = sorted([d for d in dg_main if d["Re_lambda"] < 42.0], key=lambda d: d["Fr_actual"])
        dg_49 = [d for d in dg_main if d["Re_lambda"] >= 42.0]
        frs = np.array([d["Fr_actual"] for d in dg_35])
        f4_11 = np.array([d["F4_sig11"] for d in dg_35])
        f4_12 = np.array([d["F4_sig12"] for d in dg_35])
        f4_s12 = np.array([d["F4_s12"] for d in dg_35])
        sr = np.array([d["sling_rate_per_taup"] for d in dg_35])
        ax2.plot(frs, f4_11, "o-", color="#1f77b4", ms=5.8, label=r"$F_4(\sigma_{l,11})$ ($Re_\lambda\approx 34$)")
        ax2.plot(frs, f4_12, "s-", color="#ff7f0e", ms=5.8, label=r"$F_4(\sigma_{l,12})$ ($Re_\lambda\approx 34$)")
        ax2.plot(frs, f4_s12, "s--", color="#ff7f0e", mfc="none", ms=5.4, alpha=0.75, label=r"$F_4(s_{12})$ fluid ($Re_\lambda\approx 34$)")
        if dg_49:
            d49 = dg_49[0]
            ax2.plot([d49["Fr_actual"]], [d49["F4_sig11"]], "*", color="#1f77b4", ms=9.5, zorder=6)
            ax2.plot([d49["Fr_actual"]], [d49["F4_sig12"]], "*", color="#ff7f0e", ms=9.5, zorder=6,
                     label=rf"$F_4(\sigma_l)$ at $Re_\lambda={d49['Re_lambda']:.0f}$ ($\star$)")
        ax2.axhline(3.0, color="gray", ls=":", lw=1.1, label="Gaussian ($F_4=3$)")
        ax2.set_xscale("log"); ax2.set_xlabel(r"$Fr$"); ax2.set_ylabel(r"Flatness $F_4$")
        ax2.set_xticks([0.01, 0.02, 0.03, 0.05, 0.07])
        ax2.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
        ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax2.set_xlim(0.0092, 0.082); ax2.set_ylim(2.4, 7.0); ax2.grid(True, which="both", alpha=0.25)
        ax2b = ax2.twinx()
        pos_sr = sr > 0
        if np.any(pos_sr):
            ax2b.plot(frs[pos_sr], sr[pos_sr], "D-", color="#d62728", ms=5.8, label=r"Riccati sling rate ($\tau_p^{-1}$, $Re_\lambda\approx 34$)")
        if dg_49 and dg_49[0]["sling_rate_per_taup"] > 0:
            ax2b.plot([dg_49[0]["Fr_actual"]], [dg_49[0]["sling_rate_per_taup"]], "P", color="#8b0000", ms=8.5, zorder=6,
                      label=rf"Sling rate at $Re_\lambda={dg_49[0]['Re_lambda']:.0f}$")
        for x, y in zip(frs, sr):
            if y == 0:
                ax2b.annotate("0 slings", xy=(x, 8e-6), fontsize=7.5, color="#d62728", ha="left")
        ax2b.set_yscale("log"); ax2b.set_ylim(5e-6, 3e-2); ax2b.set_ylabel(r"Riccati sling rate ($\tau_p^{-1}$)", color="#d62728")
        ax2.set_title(r"(b) Particle-flow non-Gaussianity & nonlinear slings")
        h1, l1 = ax2.get_legend_handles_labels()
        h2, l2 = ax2b.get_legend_handles_labels()
        ax2.legend(h1 + h2, l1 + l2, fontsize=6.4, loc="upper left", framealpha=0.92)
        plt.tight_layout()
        plt.savefig(FIG_DIR / "drop_grad_validation.png", dpi=160)
        print(f"Saved {FIG_DIR / 'drop_grad_validation.png'}")


if __name__ == "__main__":
    main()
