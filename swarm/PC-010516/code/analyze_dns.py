"""
Post-process PC-010516 DNS runs (work/shared_hit/*) + settling_rdf runs (work/PC-010516/rdf_*),
combine with Buaria & Sreenivasan (2020, arXiv:2004.06274) spectra (R_lambda = 140..1300)
and exact analytical theory (theory_results.json), compute block-bootstrap error bars,
and generate publication-grade summary JSON/CSVs + 4-panel figure.
"""
import glob, json, math, os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
HIT_DIR = DATA_DIR / "hit_runs"
RDF_DIR = DATA_DIR / "rdf_runs"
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

        # Block-bootstrap uncertainties on snapshot series
        lc_s_m, lc_s_se, _, _ = block_boot_se(diag["Lc_spec_eta"])
        lc_r_m, lc_r_se, _, _ = block_boot_se(diag["Lc_real_eta"])
        f4_m, f4_se, _, _     = block_boot_se(diag["F4_long"])
        f4p_m, f4p_se, _, _   = block_boot_se(diag["F4_perp"])
        s3_m, s3_se, _, _     = block_boot_se(diag["S3_long"])
        re_m, re_se, _, _     = block_boot_se(diag["Re_lambda"])

        # Exact 4th-order irreducible cumulant vs Gaussian reducible integral from time-averaged corr.csv
        # CRITICAL: normalize/subtract using the EXACT SAME axis-averaged variances C11[0], C12[0], Cperp[0]
        # (NOT single-component meta.json g11_var/g12_var, which differ at finite Re_lambda and add a spurious O(L/eta) offset!).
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
        # Evaluate over r <= 10*eta (converged core, suppressing finite-box tail drift) AND full [0, L/2]
        m10 = (r / eta) <= 10.0
        I_cum11 = float(np.trapezoid(cum11[m10], r[m10])) / (g11v**2 * eta)
        I_red11 = float(np.trapezoid(red11[m10], r[m10])) / (g11v**2 * eta)
        I_cum12 = float(np.trapezoid(cum12[m10], r[m10])) / (g12v**2 * eta)
        I_red12 = float(np.trapezoid(red12[m10], r[m10])) / (g12v**2 * eta)
        I_cum11_full = float(np.trapezoid(cum11, r)) / (g11v**2 * eta)
        I_cum12_full = float(np.trapezoid(cum12, r)) / (g12v**2 * eta)
        I_red11_full = float(np.trapezoid(red11, r)) / (g11v**2 * eta)
        I_red12_full = float(np.trapezoid(red12, r)) / (g12v**2 * eta)
        # Also K4perp excess correlation using exact Cperp[0]
        Kp = corr["K4perp"].to_numpy()
        gpm = float(corr["Cperp"].to_numpy()[0])
        I_kp = float(np.trapezoid((Kp - gpm**2)[m10], r[m10])) / (gpm**2 * eta)
        # Exact axis-averaged flatnesses at r = 0
        F4_11_ax = float(K11[0] / (g11v**2))
        F4_12_ax = float(K12[0] / (g12v**2))
        # Also L_c^{all} from Call(r)
        Call = corr["Call"].to_numpy()
        Lc_all = float(np.trapezoid(Call, r)) / Call[0]
        # Snapshot bootstrap SE for K4_11_int, K4_12_int, K4perp_int
        k11_m, k11_se, _, _ = block_boot_se(diag["K4_11_int"])
        k12_m, k12_se, _, _ = block_boot_se(diag["K4_12_int"])
        kp_m, kp_se, _, _   = block_boot_se(diag["K4perp_int"])
        # Direct C_drop(r_perp; ell_g) from DNS spectrum!
        k_sh = spec["k"].to_numpy()
        Ek = spec["E_k"].to_numpy()
        mk = k_sh >= 1
        k_sh, Ek = k_sh[mk], Ek[mk]
        # Compute Lc_spec from shell sum as cross-check
        Lc_shell = (5.0 * math.pi / 8.0) * float(np.sum(k_sh * Ek) / np.sum(k_sh**2 * Ek)) / eta
        # Linearized droplet-gradient correlation length for ell_g/eta = 20, 30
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
            "kmax_eta": m["kmax_eta"], "T_prod_over_TL": m["T_prod"] / m["T_L"],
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
    print(df[["run", "Re_lambda", "kmax_eta", "Lc_spec_eta", "Lc_real_eta", "Lc_all_over_Lc_perp",
              "S3_long", "F4_long", "F4_perp", "I_cum11", "I_cum12", "R4_11", "R4_12", "Lc_drop20_eta"]].to_string(index=False))

    # Fit F4_long, I_cum11, I_cum12, R4_11, R4_12 vs Re_lambda (excluding Re14_N64 forcing-band artifact & conv/dt2 duplicates!)
    fit_df = df[(df["Re_lambda"] > 16.0) & (~df["run"].str.contains("_conv|_dt2"))].copy()
    fits = {}
    if len(fit_df) >= 3:
        lr = np.log(fit_df["Re_lambda"].to_numpy())
        for col in ["Lc_spec_eta", "F4_long", "F4_perp", "I_cum11", "I_cum12", "I_kp", "R4_11", "R4_12"]:
            vals = fit_df[col].to_numpy()
            if np.all(vals > 0):
                b, a = np.polyfit(lr, np.log(vals), 1)
                # OLS SE of slope
                resid = np.log(vals) - (a + b * lr)
                s2 = np.sum(resid**2) / max(1, len(lr) - 2)
                se_b = math.sqrt(s2 / np.sum((lr - lr.mean())**2))
                fits[col] = {"slope": float(b), "se": float(se_b), "intercept": float(a)}
                print(f"Fit {col:12s} ~ Re_lambda^({b:+.3f} ± {se_b:.3f})  [n={len(fit_df)}]")
    with open(DATA_DIR / "dns_fits.json", "w") as f:
        json.dump(fits, f, indent=2)

    # Settling RDF summary if present (skip *.series.csv and rdf_summary.csv)
    rdf_files = sorted([
        rf for rf in glob.glob(str(RDF_DIR / "rdf_*.csv"))
        if not rf.endswith(".series.csv") and os.path.basename(rf) != "rdf_summary.csv"
    ])
    rdf_summary = []
    for rf in rdf_files:
        hdr = open(rf).readline().strip()
        d = pd.read_csv(rf, comment="#")
        # Extract metadata
        meta = dict(kv.split("=") for kv in hdr.lstrip("# ").split() if "=" in kv)
        # Block-bootstrap SE from per-snapshot series if present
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
        # Focus on sub-smoothness bins r/eta in [0.5, 1.5], [1.0, 3.0], [2.0, 5.0]
        for label, rlo, rhi in [("0.5-1.5eta", 0.5, 1.5), ("1.0-3.0eta", 1.0, 3.0), ("2.0-5.0eta", 2.0, 5.0)]:
            sub = d[(d["r_over_eta"] >= rlo) & (d["r_over_eta"] <= rhi)]
            if len(sub) == 0: continue
            gh = sub[sub["cos_lo"] < 0.2]
            gv = sub[sub["cos_lo"] >= 0.8]
            g_hor = float(gh["g"].mean())
            g_ver = float(gv["g"].mean())
            g_all = float(sub["g"].mean())
            g_hor1, g_hor2 = float(gh["g_half1"].mean()), float(gh["g_half2"].mean())
            g_ver1, g_ver2 = float(gv["g_half1"].mean()), float(gv["g_half2"].mean())
            cnt_h = float(gh["counts"].sum()); cnt_v = float(gv["counts"].sum())
            ratio = g_ver / g_hor if g_hor > 0 else float("nan")
            r1 = g_ver1 / g_hor1 if g_hor1 > 0 else float("nan")
            r2 = g_ver2 / g_hor2 if g_hor2 > 0 else float("nan")
            se_half = abs(r1 - r2) / 2.0
            se_boot = boot_se_13 if label == "1.0-3.0eta" else (boot_se_05 if label == "0.5-1.5eta" else float("nan"))
            rdf_summary.append({
                "file": os.path.basename(rf),
                "Nx": int(meta.get("Nx", 0)), "Nz": int(meta.get("Nz", 0)), "az": float(meta.get("az", 1)),
                "Re_lambda": float(meta.get("Re_lam", 0)), "kmax_eta": float(meta.get("kmax_eta", 0)),
                "St": float(meta.get("St", 0)), "Fr": float(meta.get("Fr", 0)), "slant": int(meta.get("slant", 0)),
                "dt": float(meta.get("dt", 0)), "T_pwarm": float(meta.get("T_pwarm", 0)), "T_prod": float(meta.get("T_prod", 0)),
                "vg_dt_eta": float(meta.get("vg_dt_eta", 0)), "ell_g_Lz": float(meta.get("ell_g_Lz", 0)),
                "band": label, "g_hor": g_hor, "g_ver": g_ver, "g_all": g_all, "ratio_v_over_h": ratio,
                "ratio_h1": r1, "ratio_h2": r2, "se_half": se_half, "se_boot": se_boot,
                "cnt_h": cnt_h, "cnt_v": cnt_v,
            })
    if rdf_summary:
        rdf_df = pd.DataFrame(rdf_summary)
        rdf_df.to_csv(DATA_DIR / "rdf_summary.csv", index=False)
        print("\n=== Settling RDF Summary (1.0-3.0eta) ===")
        print(rdf_df[rdf_df["band"] == "1.0-3.0eta"][["file", "az", "dt", "Re_lambda", "St", "Fr", "g_hor", "g_ver", "g_all", "ratio_v_over_h", "se_half", "se_boot", "cnt_h", "cnt_v"]].to_string(index=False))

    # 4-panel summary figure
    th = json.load(open(DATA_DIR / "theory_results.json"))
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.6))

    # Panel (a): Lc_Eul/eta across Re_lambda = 13..10^4
    ax = axs[0, 0]
    pope = pd.DataFrame(th["pope_Lc_Eul"])
    b20 = pd.DataFrame(th["buaria2020_spectra"])
    ax.plot(pope["R_lambda"], pope["Lc_Eul_eta"], "k--", lw=1.5, label="Pope (2000) K41 model")
    ax.errorbar(df["Re_lambda"], df["Lc_spec_eta"], yerr=df["Lc_spec_eta_se"], fmt="o", color="#1f77b4", ms=6, capsize=3, label="This HIT DNS (spectral)")
    ax.errorbar(df["Re_lambda"], df["Lc_real_eta"], yerr=df["Lc_real_eta_se"], fmt="s", color="#17becf", ms=5, mfc="none", capsize=3, label="This HIT DNS (real-space)")
    ax.plot(b20["R_lambda"], b20["Lc_K41_158"], "^-", color="#d62728", ms=7, label="Buaria & Sreenivasan (2020) + K41 IR")
    ax.plot(b20["R_lambda"], b20["Lc_raw"], "v:", color="#ff7f0e", ms=6, label="B&S (2020) raw box (IR-truncated)")
    ax.plot(b20["R_lambda"], b20["Lc_015_289"], "d--", color="#9467bd", ms=5, label=r"B&S (2020) $k\eta\in[0.015,2.89]$")
    R_ref = np.geomspace(70, 1e4, 100)
    ax.plot(R_ref, 15.0 * (R_ref / 70.0)**0.10, "r-.", lw=1.2, alpha=0.8, label=r"FLL22 ansatz $15(R_\lambda/70)^{0.1}$")
    ax.axhline(20.0, color="gray", ls=":", lw=1.0)
    ax.text(8500, 18.0, r"$g\tau^2/\eta = 20$ ($Fr=0.05, St=1$)", fontsize=7.6, color="gray", ha="right", va="top")
    ax.axhline(30.3, color="gray", ls=":", lw=1.0)
    ax.text(8500, 31.0, r"$g\tau^2/\eta = 30$ ($Fr=0.033, St=1$)", fontsize=7.6, color="gray", ha="right")
    ax.set_xscale("log"); ax.set_xlabel(r"$Re_\lambda$"); ax.set_ylabel(r"$L_c^{\mathrm{Eul}} / \eta = 10 c_0$")
    ax.set_title(r"(a) Eulerian $L_c^{\mathrm{Eul}}/\eta$: UV-saturated vs. $Re_\lambda^{0.1}$")
    ax.set_ylim(4, 35); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=7.2, loc="upper left")

    # Panel (b): Exact droplet-flow horizontal vs vertical correlation length (Eq. real)
    ax = axs[0, 1]
    bd = pd.DataFrame(th["drop_corr_buaria"])
    dp10 = pd.DataFrame(th["drop_corr_pope_10k"])
    for eg, col in [(20.0, "#1f77b4"), (30.0, "#2ca02c"), (100.0, "#d62728")]:
        sub = bd[bd["ell_g"] == eg]
        ax.plot(sub["R_lambda"], sub["aspect"], "o-", color=col, ms=6, label=rf"B&S20 $\ell_g/\eta={int(eg)}$")
        p10_asp = float(dp10[dp10["ell_g_over_eta"] == eg]["aspect_z_over_int"].iloc[0])
        ax.axhline(p10_asp, color=col, ls="--", lw=1.0, alpha=0.6)
    ax.plot([], [], "k--", lw=1.0, alpha=0.6, label=r"Pope (2000) $Re_\lambda=10^4$ limit")
    ax.axhline(1.6, color="k", ls=":", lw=1.2, label=r"Zero-gravity Eulerian baseline ($8/5=1.6$)")
    ax.set_xscale("log"); ax.set_xlabel(r"$Re_\lambda$"); ax.set_ylabel(r"$L_c^{\mathrm{drop},z} / L_c^{\mathrm{drop,int}}$")
    ax.set_title(r"(b) Linearized droplet-flow aspect ratio (Eq. real)")
    ax.set_ylim(1.0, 8.2); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=7.6)

    # Panel (c): 4th-order cumulant & flatness vs Re_lambda (intermittency breakdown!)
    ax = axs[1, 0]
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
    ax.set_title(r"(c) Non-Gaussianity / 4th-order cumulant (Eq. fsa)")
    ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=7.8)

    # Panel (d): Radial profile of directional RDF anisotropy g(r,0)/g(r,pi/2) vs r/eta
    ax = axs[1, 1]
    if rdf_files:
        style_map = {
            "rdf_Re34_N64_az1_Fr005.csv":         ("o-",  "#1f77b4", r"$Re_\lambda=35, N=64, az=1, Fr=0.05$"),
            "rdf_Re34_N64_dt2_Fr005.csv":         ("s--", "#17becf", r"$Re_\lambda=35, dt/2$"),
            "rdf_Re34_N96_az1_Fr005.csv":         ("^:",  "#2ca02c", r"$Re_\lambda=35, N=96$"),
            "rdf_Re34_N64_az2_Fr005.csv":         ("d-",  "#9467bd", r"$Re_\lambda=34, az=2$ ($L_z=4\pi$)"),
            "rdf_Re34_N64_az1_Fr005_noslant.csv": ("v--", "#d62728", r"$Re_\lambda=35$, no slant"),
            "rdf_Re34_N64_az1_Fr0033.csv":        ("x:",  "#ff7f0e", r"$Re_\lambda=33, Fr=0.033$"),
            "rdf_Re50_N96_az1_Fr005.csv":         ("P-",  "#111111", r"$Re_\lambda=50, N=96, Fr=0.05$"),
        }
        for rf in rdf_files:
            bn = os.path.basename(rf)
            d_r = pd.read_csv(rf, comment="#")
            gh = d_r[d_r["cos_lo"] < 0.2].groupby("r_over_eta", as_index=False)["g"].mean()
            gv = d_r[d_r["cos_lo"] >= 0.8].groupby("r_over_eta", as_index=False)["g"].mean()
            mr = gh.merge(gv, on="r_over_eta", suffixes=("_h", "_v"))
            mr = mr[mr["r_over_eta"] >= 0.5]
            fmt, col, lbl = style_map.get(bn, ("o-", "gray", bn))
            ax.plot(mr["r_over_eta"], mr["g_v"] / mr["g_h"], fmt, color=col, ms=4.5, lw=1.3, label=lbl)
        ax.axhline(1.0, color="k", ls=":", lw=1.2, label="Isotropy (=1)")
        ax.set_xscale("log")
        ax.set_xlabel(r"$r / \eta$"); ax.set_ylabel(r"$g(r, |\cos\theta|>0.8)\,/\,g(r, |\cos\theta|<0.2)$")
        ax.set_title(r"(d) Directional RDF anisotropy & convergence ($St=1$)")
        ax.set_ylim(0.95, 1.68); ax.grid(True, which="both", alpha=0.25); ax.legend(fontsize=6.8, loc="lower left")
    else:
        ns = pd.DataFrame(th["ndr_tail_sensitivity"])
        ax.plot(ns["gamma_NDR"], ns["Lc_Eul_eta"], "o-", color="#9467bd", ms=7)
        ax.set_xlabel(r"NDR stretched exponent $\gamma$ ($k\eta>1$)")
        ax.set_ylabel(r"$L_c^{\mathrm{Eul}} / \eta$")
        ax.set_title(r"(d) Sensitivity of $L_c^{\mathrm{Eul}}/\eta$ to NDR tail")
        ax.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(FIG_DIR / "pc010516_summary.png", dpi=160)
    print(f"Saved {FIG_DIR / 'pc010516_summary.png'}")

if __name__ == "__main__":
    main()
