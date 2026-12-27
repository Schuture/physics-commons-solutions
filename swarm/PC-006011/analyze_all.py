#!/usr/bin/env python3
"""
Self-contained master analysis and fitting script for PC-006011.

Reads exclusively from compact summary tables in ./data/ (no missing raw files
required):
  - data/qs_summary.tsv         (regenerated via run_qs_sweep.py from epm_dynamic.cpp)
  - data/qs_convergence.tsv     (QS dt=0.2 vs 0.1 convergence, from run_qs_sweep.py)
  - data/qs_corr_prof.tsv       (spatiotemporal correlations & activity profiles)
  - data/qs_px_summary.tsv      (pseudogap P(x) ~ x^theta exponents)
  - data/qs_multiseed_check.tsv (optional multi-seed zero-mode sensitivity check)
  - data/fsr_flowcurves.tsv     (198 FSR steady-shear runs)
  - data/power_spectra.tsv      (Hamming-windowed L=256 S_A(omega), from run_fsr_spectra.py)

Performs and prints every quantitative fit reported in solution.md:
  1. Instantaneous EPM QS scaling (L=32..512): d_f, nu_T, <x_min>, tau, z/d_f, 1/delta.
  2. Compressible diffusive QS L-D_T additive crossover fits:
       T(L, D_T) = T_inst(L) + c_D * L^{z_d} / D_T^{alpha_DT}
     for BOTH T2/T1 and T95 (plus T90) and BOTH eta=0 (diff_u) and eta=0.5 (diff_p),
     plus 1-parameter (z_d=2, alpha_DT=1) fits and deep-diffusive window fits.
  3. QS convergence, spatiotemporal correlations, activity shapes, and P(x) pseudogap.
  4. FSR Herschel-Bulkley fits (L>=256 composite, pure L=256, pure L=512, L=128 D_T-sweep),
     finite-size-scaling (FSS) collapse (sc, beta, nu, beta/nu), stress-fluctuation
     scaling (phi), quiescence scaling (x), L=256->512 and dt=0.2->0.1 convergence.
  5. Temporal power-spectrum S_A(omega) collapse (z*nu/beta, d_f*nu/beta, z/d_f,
     high-omega slope, low-omega eta_S) across all 6 model families.

Use --write-summaries to regenerate data/fsr_summary.tsv and
data/power_spectrum_summary.tsv directly from the fits.
"""
import argparse
import os
import numpy as np
from scipy.optimize import curve_fit, minimize


def load_tsv_dict(path, key_col=0):
    out = {}
    with open(path) as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            if not line.strip():
                continue
            p = line.strip().split("\t")
            row = {}
            for i, (k, v) in enumerate(zip(hdr, p)):
                if i == key_col:
                    row[k] = v
                else:
                    try:
                        row[k] = float(v)
                    except ValueError:
                        row[k] = v
            out[p[key_col]] = row
    return out


def load_tsv_rows(path):
    rows = []
    with open(path) as f:
        hdr = f.readline().strip().split("\t")
        for line in f:
            if not line.strip():
                continue
            p = line.strip().split("\t")
            row = {}
            for k, v in zip(hdr, p):
                try:
                    row[k] = float(v)
                except ValueError:
                    row[k] = v
            rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# 1. Instantaneous EPM QS scaling (L = 32..512)
# ---------------------------------------------------------------------------
def analyze_inst_qs(qs):
    print("=" * 84)
    print("1. INSTANTANEOUS EPM QUASISTATIC SCALING (L = 32..512, nu2=0.70, dt=0.2)")
    print("=" * 84)
    Ls = np.array([32, 64, 128, 256, 512], dtype=float)
    for tag_k, label in [("u", "inst_u (eta=0)"), ("p", "inst_p (eta=0.5)")]:
        print(f"\n--- {label} ---")
        print(f"{'L':>4} {'N':>6} {'<sig>':>7} {'<xmin>':>9} {'S2/S1':>12} {'T2/T1':>14} {'T95':>12} {'Ta2/Ta1':>8} {'<T>_[4,12]':>12} {'tau':>6} {'z/df':>6} {'1/del':>6}")
        rows = [qs[f"inst_{tag_k}_{int(L)}"] for L in Ls]
        for r in rows:
            print(
                f"{int(r['L']):4d} {int(r['N']):6d} {r['mean_sig']:7.4f} {r['mean_xmin']:9.2e} "
                f"{r['S2_S1']:5.1f}+-{r['S2_S1_se']:4.1f} "
                f"{r['T2_T1']:6.1f}+-{r['T2_T1_se']:5.1f} "
                f"{r['T95']:5.1f}+-{r['T95_se']:4.1f} "
                f"{r['Ta2_Ta1']:8.1f} "
                f"{r['T_fixS']:5.1f}+-{r['T_fixS_se']:4.1f} "
                f"{r['tau']:6.2f} {r['z_over_df_TS']:6.2f} {r['inv_delta_ST']:6.2f}"
            )
        s21 = np.array([r["S2_S1"] for r in rows])
        s21e = np.array([r["S2_S1_se"] for r in rows])
        s32 = np.array([r["S3_S2"] for r in rows])
        tfix = np.array([r["T_fixS"] for r in rows])
        tfixe = np.array([r["T_fixS_se"] for r in rows])
        xm = np.array([r["mean_xmin"] for r in rows])
        t21 = np.array([r["T2_T1"] for r in rows])
        t21e = np.array([r["T2_T1_se"] for r in rows])
        t95 = np.array([r["T95"] for r in rows])
        t95e = np.array([r["T95_se"] for r in rows])

        p_s21_u, c_s21_u = np.polyfit(np.log(Ls), np.log(s21), 1, cov=True)
        p_s21_w, c_s21_w = np.polyfit(np.log(Ls), np.log(s21), 1, w=s21 / s21e, cov=True)
        p_s32_u, c_s32_u = np.polyfit(np.log(Ls), np.log(s32), 1, cov=True)
        p_tfix, c_tfix = np.polyfit(np.log(Ls), np.log(tfix), 1, w=tfix / tfixe, cov=True)
        p_xm, c_xm = np.polyfit(np.log(Ls), np.log(xm), 1, cov=True)
        p_t21, c_t21 = np.polyfit(np.log(Ls), np.log(t21), 1, w=t21 / t21e, cov=True)
        p_t95, c_t95 = np.polyfit(np.log(Ls), np.log(t95), 1, w=t95 / t95e, cov=True)
        print(
            f"  Fits (L=32..512): d_f(S2/S1)={p_s21_u[0]:.3f}+-{np.sqrt(c_s21_u[0,0]):.3f} (wt {p_s21_w[0]:.3f}+-{np.sqrt(c_s21_w[0,0]):.3f}), "
            f"d_f(S3/S2)={p_s32_u[0]:.3f}+-{np.sqrt(c_s32_u[0,0]):.3f}, "
            f"nu_T={p_tfix[0]:.3f}+-{np.sqrt(c_tfix[0,0]):.3f}, "
            f"<xmin>~L^({p_xm[0]:.3f}+-{np.sqrt(c_xm[0,0]):.3f}), "
            f"z(T2/T1)={p_t21[0]:.3f}+-{np.sqrt(c_t21[0,0]):.3f}, "
            f"z(T95)={p_t95[0]:.3f}+-{np.sqrt(c_t95[0,0]):.3f}"
        )


# ---------------------------------------------------------------------------
# 2. Compressible Diffusive QS L-D_T Crossover & Additive Fits
# ---------------------------------------------------------------------------
def additive_model_1p(X, c):
    L, DT, t0 = X
    return t0 + c * (L**2) / DT


def additive_model_3p(X, c, z_d, alpha):
    L, DT, t0 = X
    return t0 + c * (L**z_d) / (DT**alpha)


def fit_additive_series(qs, tag_k, col, ecol, include_t0_err=True):
    inst = {32: qs[f"inst_{tag_k}_32"][col], 64: qs[f"inst_{tag_k}_64"][col]}
    inste = {32: qs[f"inst_{tag_k}_32"][ecol], 64: qs[f"inst_{tag_k}_64"][ecol]}
    pts = []
    for L in [32, 64]:
        for DT in [64, 16, 4, 1, 0.25]:
            key = f"diff_{tag_k}_64" if (L == 64 and DT == 4) else f"diff_{tag_k}_{L}_DT{DT:g}"
            if key in qs:
                pts.append((L, DT, qs[key][col], qs[key][ecol], inst[L], inste[L]))
    Ls = np.array([p[0] for p in pts], dtype=float)
    DTs = np.array([p[1] for p in pts], dtype=float)
    ys = np.array([p[2] for p in pts], dtype=float)
    es = np.array([p[3] for p in pts], dtype=float)
    T0 = np.array([p[4] for p in pts], dtype=float)
    T0e = np.array([p[5] for p in pts], dtype=float)
    sig = np.hypot(es, T0e) if include_t0_err else es

    p1, cov1 = curve_fit(additive_model_1p, (Ls, DTs, T0), ys, p0=[0.1], sigma=sig, absolute_sigma=True)
    pred1 = additive_model_1p((Ls, DTs, T0), *p1)
    rel1 = float(np.sqrt(np.mean(((ys - pred1) / ys) ** 2)) * 100.0)
    chi2r1 = float(np.sum(((ys - pred1) / sig) ** 2) / (len(ys) - 1))
    c1_se = float(np.sqrt(cov1[0, 0]))
    c1_se_resc = c1_se * np.sqrt(max(1.0, chi2r1))

    p3, cov3 = curve_fit(
        additive_model_3p, (Ls, DTs, T0), ys,
        p0=[0.1, 2.0, 1.0], sigma=sig, absolute_sigma=True, maxfev=20000,
    )
    pred3 = additive_model_3p((Ls, DTs, T0), *p3)
    rel3 = float(np.sqrt(np.mean(((ys - pred3) / ys) ** 2)) * 100.0)
    chi2r3 = float(np.sum(((ys - pred3) / sig) ** 2) / (len(ys) - 3))
    se3 = np.sqrt(np.diag(cov3))
    se3_resc = se3 * np.sqrt(max(1.0, chi2r3))

    return dict(
        n=len(ys),
        c1=float(p1[0]), c1_se=c1_se, c1_se_resc=c1_se_resc, rel1=rel1, chi2r1=chi2r1,
        c3=float(p3[0]), z_d=float(p3[1]), z_d_se=float(se3[1]), z_d_se_resc=float(se3_resc[1]),
        alpha=float(p3[2]), alpha_se=float(se3[2]), alpha_se_resc=float(se3_resc[2]),
        rel3=rel3, chi2r3=chi2r3,
    )


def analyze_diff_qs(qs, data_dir):
    print("\n" + "=" * 84)
    print("2. COMPRESSIBLE DIFFUSIVE QS L-DT CROSSOVER & ADDITIVE FITS")
    print("=" * 84)
    for tag_k, label in [("u", "diff_u (eta=0)"), ("p", "diff_p (eta=0.5)")]:
        print(f"\n--- {label} (sorted by L^2 / D_T) ---")
        print(f"{'L':>4} {'DT':>5} {'L2/DT':>6} | {'<sig>':>7} | {'S2/S1':>11} | {'T2/T1':>13} | {'T95':>11} | {'<T>_[4,12]':>11} | {'1/del':>5}")
        pts = []
        for L in [32, 64]:
            for DT in [64, 16, 4, 1, 0.25]:
                key = f"diff_{tag_k}_64" if (L == 64 and DT == 4) else f"diff_{tag_k}_{L}_DT{DT:g}"
                if key in qs:
                    r = dict(qs[key])
                    r["DT"] = DT
                    pts.append(r)
        for r in sorted(pts, key=lambda x: (x["L"] ** 2 / x["DT"], x["L"])):
            l2d = r["L"] ** 2 / r["DT"]
            print(
                f"{int(r['L']):4d} {r['DT']:5g} {l2d:6.0f} | {r['mean_sig']:7.4f} | "
                f"{r['S2_S1']:5.1f}+-{r['S2_S1_se']:4.1f} | "
                f"{r['T2_T1']:6.1f}+-{r['T2_T1_se']:5.1f} | "
                f"{r['T95']:5.1f}+-{r['T95_se']:4.1f} | "
                f"{r['T_fixS']:5.1f}+-{r['T_fixS_se']:4.1f} | {r['inv_delta_ST']:5.2f}"
            )

    print("\n--- Additive Two-Timescale Crossover Fits: T(L, D_T) = T_inst(L) + c_D * L^{z_d} / D_T^{alpha} ---")
    print("  (Quadrature weights sigma = hypot(T_se, T_inst_se); raw MC SEs and sqrt(max(1,chi2_r))-rescaled SEs)")
    for tag_k, klabel in [("u", "eta=0  "), ("p", "eta=0.5")]:
        for col, ecol in [("T2_T1", "T2_T1_se"), ("T95", "T95_se"), ("T90", "T90_se")]:
            if col not in qs["inst_u_32"]:
                continue
            f = fit_additive_series(qs, tag_k, col, ecol, include_t0_err=True)
            f_raw = fit_additive_series(qs, tag_k, col, ecol, include_t0_err=False)
            print(
                f"  diff_{tag_k} ({klabel}) {col:5s} | "
                f"1p (z=2,a=1): c_D={f['c1']:.4f}+-{f['c1_se']:.4f} (resc +-{f['c1_se_resc']:.4f}), rms={f['rel1']:.2f}%, chi2_r={f['chi2r1']:.2f} | "
                f"3p: z_d={f['z_d']:.3f}+-{f['z_d_se']:.3f} (resc +-{f['z_d_se_resc']:.3f}), "
                f"alpha={f['alpha']:.3f}+-{f['alpha_se']:.3f} (resc +-{f['alpha_se_resc']:.3f}), "
                f"rms={f['rel3']:.2f}%, chi2_r={f['chi2r3']:.2f} "
                f"[no-T0-err: z_d={f_raw['z_d']:.3f}, a={f_raw['alpha']:.3f}]"
            )

    print("\n--- Single-Power-Law Deep-Diffusive Window Fits (L^2/D_T >= 256): ln T = c0 + z_eff ln L - a_eff ln D_T ---")
    for tag_k, klabel in [("u", "eta=0  "), ("p", "eta=0.5")]:
        pts = []
        for L in [32, 64]:
            for DT in [64, 16, 4, 1, 0.25]:
                key = f"diff_{tag_k}_64" if (L == 64 and DT == 4) else f"diff_{tag_k}_{L}_DT{DT:g}"
                if key in qs and (L * L / DT) >= 256:
                    r = dict(qs[key])
                    r["DT"] = DT
                    pts.append(r)
        Ls = np.array([r["L"] for r in pts], float)
        DTs = np.array([r["DT"] for r in pts], float)
        X = np.column_stack([np.ones_like(Ls), np.log(Ls), -np.log(DTs)])
        for col, ecol in [("T2_T1", "T2_T1_se"), ("T95", "T95_se")]:
            ys = np.array([r[col] for r in pts], float)
            es = np.array([r[ecol] for r in pts], float)
            W = ys / np.maximum(es, 1e-6)
            Xw = X * W[:, None]
            yw = np.log(ys) * W
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            pred = X @ coef
            dof = max(1, len(pts) - 3)
            chi2r = float(np.sum(((np.log(ys) - pred) * W) ** 2) / dof)
            cov = np.linalg.pinv(Xw.T @ Xw) * max(1.0, chi2r)
            se = np.sqrt(np.diag(cov))
            print(f"  diff_{tag_k} ({klabel}) {col:5s} (n={len(pts)}): z_eff={coef[1]:.3f}+-{se[1]:.3f}, alpha_eff={coef[2]:.3f}+-{se[2]:.3f}, chi2_r={chi2r:.2f}")

    # Two-point L=32 -> 64 duration scaling nu_T = log2(<T>_[4,12](64) / <T>_[4,12](32))
    print("\n--- Fixed-Size Duration Scaling nu_T (L=32 -> 64) in Diffusive EPM ---")
    for tag_k, klabel in [("u", "diff_u (eta=0)  "), ("p", "diff_p (eta=0.5)")]:
        vals = []
        for DT in [64, 16, 4, 1]:
            k32 = f"diff_{tag_k}_32_DT{DT:g}"
            k64 = f"diff_{tag_k}_64" if DT == 4 else f"diff_{tag_k}_64_DT{DT:g}"
            nu_t = float(np.log2(qs[k64]["T_fixS"] / qs[k32]["T_fixS"]))
            vals.append(f"DT={DT:g}:{nu_t:.2f}")
        print(f"  {klabel}: " + ", ".join(vals))

    # Optional multi-seed check (per-seed and 4-seed ensemble-averaged diff_u additive fits)
    ms_path = os.path.join(data_dir, "qs_multiseed_check.tsv")
    if os.path.exists(ms_path):
        print("\n--- Multi-Seed Conserved Zero-Mode Check (4 seeds: 12345 + 1, 2, 3) ---")
        ms_rows = load_tsv_rows(ms_path)
        by_seed = {}
        for r in ms_rows:
            s = int(r["seed"])
            key = f"{r['prop']}_u_{int(r['L'])}" if r["prop"] == "inst" else (
                f"diff_u_64" if (int(r["L"]) == 64 and abs(r["DT"] - 4.0) < 1e-9) else f"diff_u_{int(r['L'])}_DT{r['DT']:g}"
            )
            by_seed.setdefault(s, {})[key] = r
        all_seeds = {12345: qs}
        all_seeds.update(by_seed)
        seeds_sorted = sorted(all_seeds.keys())
        for col, ecol in [("T2_T1", "T2_T1_se"), ("T95", "T95_se")]:
            zds, als = [], []
            for s in seeds_sorted:
                if "inst_u_32" in all_seeds[s] and "diff_u_64" in all_seeds[s]:
                    f = fit_additive_series(all_seeds[s], "u", col, ecol, include_t0_err=True)
                    zds.append(f["z_d"])
                    als.append(f["alpha"])
                    print(f"  seed={s:5d} diff_u {col:5s}: z_d={f['z_d']:.3f}+-{f['z_d_se']:.3f}, alpha={f['alpha']:.3f}+-{f['alpha_se']:.3f} (chi2_r={f['chi2r3']:.2f})")
            if len(zds) >= 2:
                print(
                    f"  => Across {len(zds)} seeds ({col:5s}): "
                    f"mean z_d={np.mean(zds):.3f}+-{np.std(zds, ddof=1):.3f} (SD; range {min(zds):.3f}..{max(zds):.3f}), "
                    f"mean alpha={np.mean(als):.3f}+-{np.std(als, ddof=1):.3f}"
                )
            # Also fit the 4-seed ensemble-averaged durations
            ens = {}
            for k in ["inst_u_32", "inst_u_64", "diff_u_32_DT64", "diff_u_32_DT16", "diff_u_32_DT4",
                      "diff_u_32_DT1", "diff_u_32_DT0.25", "diff_u_64_DT64", "diff_u_64_DT16", "diff_u_64", "diff_u_64_DT1"]:
                vals = [all_seeds[s][k][col] for s in seeds_sorted if k in all_seeds[s]]
                if len(vals) >= 2:
                    ens[k] = {col: float(np.mean(vals)), ecol: float(np.std(vals, ddof=1) / np.sqrt(len(vals)))}
            if len(ens) == 11:
                fe = fit_additive_series(ens, "u", col, ecol, include_t0_err=True)
                print(
                    f"  => 4-seed ensemble-mean fit ({col:5s}): "
                    f"z_d={fe['z_d']:.3f}+-{fe['z_d_se']:.3f} (resc +-{fe['z_d_se_resc']:.3f}), "
                    f"alpha={fe['alpha']:.3f}+-{fe['alpha_se']:.3f} (resc +-{fe['alpha_se_resc']:.3f}), "
                    f"rms={fe['rel3']:.2f}%, chi2_r={fe['chi2r3']:.2f} | "
                    f"1p(2,1) rms={fe['rel1']:.2f}%, chi2_r={fe['chi2r1']:.2f}"
                )


# ---------------------------------------------------------------------------
# 3. QS Convergence, Spatiotemporal Correlations, Profiles & Pseudogap P(x)
# ---------------------------------------------------------------------------
def analyze_qs_extras(data_dir):
    print("\n" + "=" * 84)
    print("3. QS CONVERGENCE (dt=0.2 vs 0.1), CORRELATIONS, PROFILES, AND P(x)")
    print("=" * 84)
    cpath = os.path.join(data_dir, "qs_convergence.tsv")
    if os.path.exists(cpath):
        print("\n--- QS Time-Step Convergence (L=64, N=8000, seed=12345) ---")
        for r in load_tsv_rows(cpath):
            print(
                f"  {r['tag']:16s} dt={r['dt']:.1f}: <sig>={r['mean_sig']:.4f} "
                f"S2/S1={r['S2_S1']:.2f}+-{r['S2_S1_se']:.2f} "
                f"T2/T1={r['T2_T1']:.2f}+-{r['T2_T1_se']:.2f} "
                f"T95={r['T95']:.2f}+-{r['T95_se']:.2f} "
                f"tau={r['tau']:.3f} z/df={r['z_over_df_TS']:.3f} 1/del={r['inv_delta_ST']:.3f}"
            )
    cppath = os.path.join(data_dir, "qs_corr_prof.tsv")
    if os.path.exists(cppath):
        print("\n--- Spatiotemporal Correlations & Normalized Activity Shapes ---")
        for r in load_tsv_rows(cppath):
            print(
                f"  {r['tag']:12s} L={int(r['L']):3d}: xi_ex~t^({r['a_excite']:.2f}) "
                f"xi_mg~t^({r['a_marginal']:.2f}) w~t^({r['a_width']:.2f}) | "
                f"w0(n={int(r['w0_n']):4d}): mid/ear={r['w0_mid_ear']:.2f} | "
                f"w1(n={int(r['w1_n']):4d}): mid/ear={r['w1_mid_ear']:.2f}"
            )
    pxpath = os.path.join(data_dir, "qs_px_summary.tsv")
    if os.path.exists(pxpath):
        print("\n--- Pseudogap P(x) ~ x^theta ---")
        for r in load_tsv_rows(pxpath):
            print(f"  {r['tag']:12s} L={int(r['L']):3d}: theta = {r['theta']:.3f} +- {r['theta_se']:.3f}")


# ---------------------------------------------------------------------------
# 4. FSR Herschel-Bulkley, FSS Collapse, Stress Fluctuations & Quiescence
# ---------------------------------------------------------------------------
def hb_model(g, sc, A, beta):
    return sc + A * (g ** (1.0 / beta))


def fit_hb(sub, se_floor=0.0):
    sub = sorted(sub, key=lambda r: r["gdot"])
    gs = np.array([r["gdot"] for r in sub], float)
    ys = np.array([r["mean_sig"] for r in sub], float)
    es = np.maximum(np.array([r["se_sig"] for r in sub], float), se_floor)
    popt, pcov = curve_fit(
        hb_model, gs, ys,
        p0=[ys[0] - 0.005, 0.2, 1.4],
        bounds=([0.5, 1e-4, 0.3], [0.95, 10.0, 5.0]),
        sigma=es, absolute_sigma=True, maxfev=20000,
    )
    perr = np.sqrt(np.diag(pcov))
    dof = max(1, len(gs) - 3)
    chi2r = float(np.sum(((ys - hb_model(gs, *popt)) / es) ** 2) / dof)
    scale = np.sqrt(max(1.0, chi2r))
    return dict(
        n=len(gs), sc=float(popt[0]), sc_se=float(perr[0]), sc_se_resc=float(perr[0] * scale),
        A=float(popt[1]), beta=float(popt[2]), beta_se=float(perr[2]),
        beta_se_resc=float(perr[2] * scale), chi2r=chi2r,
    )


def fit_fss_collapse(sub, deg=3):
    """
    Finite-size scaling collapse following Clemmer et al. (PRE 103, 042605, 2021):
        sigma(gdot, L) = sc + L^{-1/nu} * F(gdot * L^{beta/nu}),
    with F(X) = sum_{k=0}^{deg} c_k * (X^{1/beta})^k solved exactly via
    weighted linear least squares at each (sc, beta, nu).
    """
    Ls = np.array([r["L"] for r in sub], float)
    gs = np.array([r["gdot"] for r in sub], float)
    ys = np.array([r["mean_sig"] for r in sub], float)
    es = np.maximum(np.array([r["se_sig"] for r in sub], float), 1.5e-4)
    W = 1.0 / es
    dof = max(1, len(ys) - (deg + 1 + 3))

    def obj(params):
        sc, bt, nu = params
        u = (gs ** (1.0 / bt)) * (Ls ** (1.0 / nu))
        M = np.column_stack([(Ls ** (-1.0 / nu)) * (u ** k) for k in range(deg + 1)])
        Mw = M * W[:, None]
        yw = (ys - sc) * W
        coef, _, _, _ = np.linalg.lstsq(Mw, yw, rcond=None)
        pred = sc + M @ coef
        return float(np.sum(((ys - pred) / es) ** 2) / dof)

    best = None
    for sc0 in [float(np.min(ys)) + 0.005, float(np.median(ys)) - 0.01]:
        for bt0 in [1.0, 1.5, 2.0]:
            for nu0 in [0.8, 1.2, 1.6]:
                res = minimize(
                    obj, [sc0, bt0, nu0],
                    bounds=[(0.70, 0.82), (0.5, 3.0), (0.3, 2.0)],
                    method="L-BFGS-B",
                )
                if best is None or res.fun < best.fun:
                    best = res
    sc, bt, nu = map(float, best.x)
    return dict(sc=sc, beta=bt, nu=nu, beta_over_nu=bt / nu, chi2r=float(best.fun))


def fit_quiescence_x(sub):
    """
    Collapse of quiescence activity fluctuations rms_act vs gdot * L^x:
      (1) Pairwise log-log curve collapse of rms_act (equivalently (rms_act/L^2)*L^2) vs gdot * L^x.
      (2) Parametric variance scaling rms_act / mean_act = sqrt(1 + c / (gdot * L^x)).
    """
    byL = {}
    for r in sub:
        byL.setdefault(int(r["L"]), []).append((r["gdot"], r["rms_act"]))
    for L in byL:
        byL[L].sort()
    Ls_uniq = sorted(byL.keys())

    def collapse_obj(x_arr):
        x = x_arr[0]
        err = 0.0
        cnt = 0
        for i in range(len(Ls_uniq)):
            for j in range(i + 1, len(Ls_uniq)):
                L1, L2 = Ls_uniq[i], Ls_uniq[j]
                x1 = np.log([p[0] * (L1 ** x) for p in byL[L1]])
                y1 = np.log([p[1] for p in byL[L1]])
                x2 = np.log([p[0] * (L2 ** x) for p in byL[L2]])
                y2 = np.log([p[1] for p in byL[L2]])
                lo, hi = max(x1[0], x2[0]), min(x1[-1], x2[-1])
                if hi <= lo:
                    continue
                grid = np.linspace(lo, hi, 25)
                err += float(np.mean((np.interp(grid, x1, y1) - np.interp(grid, x2, y2)) ** 2))
                cnt += 1
        return err / max(cnt, 1)

    res_col = minimize(collapse_obj, [2.0], method="Nelder-Mead")

    gs = np.array([r["gdot"] for r in sub], float)
    Ls = np.array([r["L"] for r in sub], float)
    ratio = np.array([r["rms_act"] / r["mean_act"] for r in sub], float)
    res_par = minimize(
        lambda p: float(np.mean((np.log(ratio) - 0.5 * np.log(1.0 + np.exp(p[0]) / (gs * (Ls ** p[1])))) ** 2)),
        [0.0, 2.0], method="Nelder-Mead",
    )
    return float(res_col.x[0]), float(res_par.x[1])


def analyze_fsr(data_dir, write_summaries=False):
    print("\n" + "=" * 84)
    print("4. FINITE-STRAIN-RATE (FSR) RHEOLOGY, FSS COLLAPSE, FLUCTUATIONS & CONVERGENCE")
    print("=" * 84)
    rows = load_tsv_rows(os.path.join(data_dir, "fsr_flowcurves.tsv"))
    families = [
        ("inst_u", "inst", 0.0),
        ("inst_p", "inst", 0.5),
        ("diff_u", "diff", 0.0),
        ("diff_p", "diff", 0.5),
        ("kv_u",   "kv",   0.0),
        ("ball_u", "ball", 0.0),
    ]

    summary_rows = []
    print("\n--- Master FSR Fits (HB on max-L >= 256 over [3e-4, 3e-2]; FSS on L>=64, gdot<=3e-2) ---")
    print(f"{'family':7s} | {'sc_hb':>14} {'beta_hb (chi2r)':>22} | {'FSS sc, beta, nu, bt/nu (chi2r)':>34} | {'phi_std':>11} | {'x_col':>5} {'x_var':>5}")
    for fam, prop, eta in families:
        base = [r for r in rows if r["tag"] == "base" and r["prop"] == prop and abs(r["eta"] - eta) < 1e-9]
        # Largest-L composite for L>=256 over [3e-4, 3e-2]
        by_g = {}
        for r in base:
            if 2.9e-4 <= r["gdot"] <= 3.1e-2 and r["L"] >= 256:
                g = r["gdot"]
                if g not in by_g or r["L"] > by_g[g]["L"]:
                    by_g[g] = r
        hb = fit_hb(list(by_g.values()), se_floor=0.0)
        hb_256 = fit_hb([r for r in base if r["L"] == 256 and 2.9e-4 <= r["gdot"] <= 3.1e-2], se_floor=0.0)

        fss_sub = [r for r in base if r["L"] >= 64 and r["gdot"] <= 3.1e-2]
        fss = fit_fss_collapse(fss_sub, deg=4)

        # phi_std: mean +- SE of -d ln(std_sig)/d ln L across gdot in {1e-3, 3e-3, 1e-2}
        phi_slopes = []
        for g in [1e-3, 3e-3, 1e-2]:
            sub_g = [r for r in base if abs(r["gdot"] - g) < 1e-9]
            Ls_g = np.array([r["L"] for r in sub_g], float)
            ss_g = np.array([r["std_sig"] for r in sub_g], float)
            phi_slopes.append(-float(np.polyfit(np.log(Ls_g), np.log(ss_g), 1)[0]))
        phi_mean = float(np.mean(phi_slopes))
        phi_se = float(np.std(phi_slopes, ddof=1) / np.sqrt(len(phi_slopes)))

        x_col, x_var = fit_quiescence_x(base)

        print(
            f"{fam:7s} | {hb['sc']:.5f}+-{hb['sc_se']:.5f} "
            f"{hb['beta']:5.3f}+-{hb['beta_se']:.3f} (r:{hb['beta_se_resc']:.3f}, {hb['chi2r']:4.2f}) | "
            f"{fss['sc']:.4f} {fss['beta']:4.2f} {fss['nu']:4.2f} {fss['beta_over_nu']:4.2f} ({fss['chi2r']:5.2f}) | "
            f"{phi_mean:4.2f}+-{phi_se:.2f} | {x_col:5.2f} {x_var:5.2f}"
        )
        if fam in ("diff_u", "diff_p"):
            hb_512 = fit_hb([r for r in base if r["L"] == 512], se_floor=0.0)
            hb_256_4 = fit_hb([r for r in base if r["L"] == 256 and 9.9e-4 <= r["gdot"] <= 3.1e-2], se_floor=0.0)
            print(
                f"        -> pure L=256 [3e-4..3e-2]: sc={hb_256['sc']:.5f}+-{hb_256['sc_se']:.5f}, "
                f"beta={hb_256['beta']:.3f}+-{hb_256['beta_se']:.3f} (chi2r={hb_256['chi2r']:.2f})"
            )
            print(
                f"        -> matched [1e-3..3e-2] L=256: sc={hb_256_4['sc']:.5f}, beta={hb_256_4['beta']:.3f}+-{hb_256_4['beta_se']:.3f} (chi2r={hb_256_4['chi2r']:.2f}) | "
                f"L=512: sc={hb_512['sc']:.5f}, beta={hb_512['beta']:.3f}+-{hb_512['beta_se']:.3f} (chi2r={hb_512['chi2r']:.2f})"
            )

        summary_rows.append(dict(
            family=fam,
            sc_hb=hb["sc"], sc_hb_se=hb["sc_se"],
            beta_hb=hb["beta"], beta_hb_se=hb["beta_se"],
            hb_chi2r=hb["chi2r"],
            sc_fss=fss["sc"], beta_fss=fss["beta"], nu_fss=fss["nu"],
            beta_over_nu=fss["beta_over_nu"], fss_chi2r=fss["chi2r"],
            phi_std=phi_mean, phi_std_se=phi_se,
            x_quiesc=x_col, x_quiesc_var=x_var,
        ))

    print("\n--- L=128 D_T-Sweep HB Fits (gdot in [3e-4, 3e-2]) ---")
    for eta, elbl in [(0.0, "eta=0  "), (0.5, "eta=0.5")]:
        for lbl, prop, tag in [("DT=1", "diff", "DT1"), ("DT=4", "diff", "base"), ("DT=16", "diff", "DT16"), ("inst", "inst", "base")]:
            sub = [
                r for r in rows
                if r["L"] == 128 and r["prop"] == prop and r["tag"] == tag
                and abs(r["eta"] - eta) < 1e-9 and 2.9e-4 <= r["gdot"] <= 3.1e-2
            ]
            f = fit_hb(sub, se_floor=0.0)
            print(f"  L=128 {elbl} {lbl:5s}: sc={f['sc']:.5f}+-{f['sc_se']:.5f}, beta={f['beta']:.3f}+-{f['beta_se']:.3f} (resc +-{f['beta_se_resc']:.3f}, chi2r={f['chi2r']:.2f})")

    print("\n--- L=256 vs L=512 FSR Convergence (D_T=4, dt=0.2) ---")
    for fam, eta in [("diff_u", 0.0), ("diff_p", 0.5)]:
        for g in [1e-3, 3e-3, 1e-2, 3e-2]:
            r256 = [r for r in rows if r["tag"] == "base" and r["prop"] == "diff" and abs(r["eta"] - eta) < 1e-9 and r["L"] == 256 and abs(r["gdot"] - g) < 1e-9][0]
            r512 = [r for r in rows if r["tag"] == "base" and r["prop"] == "diff" and abs(r["eta"] - eta) < 1e-9 and r["L"] == 512 and abs(r["gdot"] - g) < 1e-9][0]
            ds = r512["mean_sig"] - r256["mean_sig"]
            zs = ds / np.hypot(r512["se_sig"], r256["se_sig"])
            print(
                f"  {fam} g={g:5g}: L256={r256['mean_sig']:.5f}+-{r256['se_sig']:.5f} "
                f"L512={r512['mean_sig']:.5f}+-{r512['se_sig']:.5f} d={ds:+.5f} ({zs:+.1f}s) | "
                f"std256/std512={r256['std_sig']/r512['std_sig']:.2f}"
            )

    print("\n--- L=128 FSR Time-Step Convergence (dt=0.2 vs 0.1, D_T=4) ---")
    for fam, eta in [("diff_u", 0.0), ("diff_p", 0.5)]:
        for g in [1e-3, 1e-2]:
            r02 = [r for r in rows if r["tag"] == "base" and r["prop"] == "diff" and abs(r["eta"] - eta) < 1e-9 and r["L"] == 128 and abs(r["gdot"] - g) < 1e-9][0]
            r01 = [r for r in rows if r["tag"] == "dt01" and r["prop"] == "diff" and abs(r["eta"] - eta) < 1e-9 and r["L"] == 128 and abs(r["gdot"] - g) < 1e-9][0]
            print(
                f"  {fam} g={g:5g}: dt0.2={r02['mean_sig']:.5f}+-{r02['se_sig']:.5f} "
                f"dt0.1={r01['mean_sig']:.5f}+-{r01['se_sig']:.5f} shift={r01['mean_sig']-r02['mean_sig']:+.5f} | "
                f"std: {r02['std_sig']:.5f} vs {r01['std_sig']:.5f}"
            )

    if write_summaries:
        outp = os.path.join(data_dir, "fsr_summary.tsv")
        cols = [
            "family", "sc_hb", "sc_hb_se", "beta_hb", "beta_hb_se",
            "sc_fss", "beta_fss", "nu_fss", "beta_over_nu", "phi_std", "x_quiesc",
            "hb_chi2r", "fss_chi2r", "phi_std_se", "x_quiesc_var",
        ]
        with open(outp, "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in summary_rows:
                f.write("\t".join(r[c] if c == "family" else f"{r[c]:.5f}" for c in cols) + "\n")
        print(f"\nWrote {outp}")


# ---------------------------------------------------------------------------
# 5. Temporal Power-Spectrum Collapse S_A(omega) (Clemmer et al. PRE 2021 II)
# ---------------------------------------------------------------------------
def collapse_family_spectra(spec_rows, gdot_max=1.1e-2, om_max=0.65):
    """
    Clemmer et al. (PRE 103, 042606, 2021) collapse of normalized temporal power
    spectra P(omega) = S_A(omega) / (L^2 * gdot):
        Y(tilde_omega) = P(omega) * gdot^{b}  vs  tilde_omega = omega * gdot^{-a},
    where a = z*nu/beta and b = d_f*nu/beta, so z/d_f = a/b.

    Restricts collapse to omega <= om_max = 0.65 (below the microscopic
    single-event relaxation floor at omega ~ 1/tau_off = 1) and gdot <= 1e-2.
    Also measures per-rate high-omega decay slope (above spectral peak, omega <= 0.65)
    and low-omega rise exponent eta_S (below spectral peak).
    """
    by_g = {}
    for r in spec_rows:
        if r["gdot"] <= gdot_max:
            by_g.setdefault(r["gdot"], []).append((r["omega"], r["S_A_norm"], r["n_modes"]))
    for g in by_g:
        by_g[g].sort()
    gs = sorted(by_g.keys())

    curves = {}
    for g in gs:
        pts = [(om, sa, cnt) for (om, sa, cnt) in by_g[g] if om <= om_max and sa > 0]
        curves[g] = (
            np.array([p[0] for p in pts], float),
            np.array([p[1] for p in pts], float),
            np.array([p[2] for p in pts], float),
        )

    def collapse_rms(params):
        a, b = params
        if a < 0.2 or a > 1.2 or b < 0.2 or b > 1.2:
            return 1e6
        sq_errs = []
        for i in range(len(gs)):
            for j in range(i + 1, len(gs)):
                g1, g2 = gs[i], gs[j]
                om1, s1, _ = curves[g1]
                om2, s2, _ = curves[g2]
                x1 = np.log(om1 * (g1 ** (-a)))
                y1 = np.log(s1 * (g1 ** b))
                x2 = np.log(om2 * (g2 ** (-a)))
                y2 = np.log(s2 * (g2 ** b))
                lo = max(x1[0], x2[0])
                hi = min(x1[-1], x2[-1])
                if hi - lo < 0.4:
                    continue
                grid = np.linspace(lo, hi, 30)
                diff = np.interp(grid, x1, y1) - np.interp(grid, x2, y2)
                sq_errs.append(diff ** 2)
        if not sq_errs:
            return 1e6
        return float(np.sqrt(np.mean(np.concatenate(sq_errs))))

    best = None
    for a0 in [0.45, 0.60, 0.75]:
        for b0 in [0.40, 0.60, 0.85]:
            res = minimize(collapse_rms, [a0, b0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-6})
            if best is None or res.fun < best.fun:
                best = res
    a_opt, b_opt = float(best.x[0]), float(best.x[1])
    rms_log = float(best.fun)

    hi_slopes, lo_slopes = [], []
    for g in [x for x in gs if x <= 3.1e-3]:
        om, sa, cnt = curves[g]
        om_pk = om[int(np.argmax(sa))]
        m_hi = (om >= 1.5 * om_pk) & (om <= 0.55)
        if np.sum(m_hi) >= 3:
            hi_slopes.append(float(np.polyfit(np.log(om[m_hi]), np.log(sa[m_hi]), 1)[0]))
        m_lo = om <= 0.75 * om_pk
        if np.sum(m_lo) >= 3:
            lo_slopes.append(float(np.polyfit(np.log(om[m_lo]), np.log(sa[m_lo]), 1)[0]))

    hi_mean = float(np.mean(hi_slopes)) if hi_slopes else np.nan
    hi_sd = float(np.std(hi_slopes, ddof=1)) if len(hi_slopes) > 1 else np.nan
    lo_mean = float(np.mean(lo_slopes)) if lo_slopes else np.nan
    lo_sd = float(np.std(lo_slopes, ddof=1)) if len(lo_slopes) > 1 else np.nan

    return dict(
        z_nu_over_beta=a_opt,
        df_nu_over_beta=b_opt,
        z_over_df_collapse=a_opt / b_opt,
        rms_log=rms_log,
        hi_slope=hi_mean,
        hi_slope_sd=hi_sd,
        lo_eta=lo_mean,
        lo_eta_sd=lo_sd,
    )


def analyze_power_spectra(data_dir, write_summaries=False):
    print("\n" + "=" * 84)
    print("5. TEMPORAL POWER-SPECTRUM COLLAPSE S_A(omega) (L=256, Clemmer et al. 2021 II)")
    print("=" * 84)
    sp_path = os.path.join(data_dir, "power_spectra.tsv")
    if not os.path.exists(sp_path):
        print(f"  [Missing {sp_path}; run run_fsr_spectra.py first]")
        return
    rows = load_tsv_rows(sp_path)
    families = ["inst_u", "inst_p", "diff_u", "diff_p", "kv_u", "ball_u"]
    out_rows = []
    print(f"{'family':7s} | {'z*nu/bt':>7} {'df*nu/bt':>8} {'z/df':>7} {'rms_log':>8} | {'hi_slope +- sd':>17} | {'lo_eta +- sd':>15}")
    for fam in families:
        sub = [r for r in rows if r["family"] == fam]
        if not sub:
            continue
        res = collapse_family_spectra(sub)
        res["family"] = fam
        out_rows.append(res)
        print(
            f"{fam:7s} | {res['z_nu_over_beta']:7.4f} {res['df_nu_over_beta']:8.4f} "
            f"{res['z_over_df_collapse']:7.4f} {res['rms_log']:8.4f} | "
            f"{res['hi_slope']:+7.4f} +- {res['hi_slope_sd']:6.4f} | "
            f"{res['lo_eta']:+6.4f} +- {res['lo_eta_sd']:6.4f}"
        )

    if write_summaries and out_rows:
        outp = os.path.join(data_dir, "power_spectrum_summary.tsv")
        cols = [
            "family", "z_nu_over_beta", "df_nu_over_beta", "z_over_df_collapse",
            "rms_log", "hi_slope", "hi_slope_sd", "lo_eta", "lo_eta_sd",
        ]
        with open(outp, "w") as f:
            f.write("\t".join(cols) + "\n")
            for r in out_rows:
                f.write("\t".join(r[c] if c == "family" else f"{r[c]:.4f}" for c in cols) + "\n")
        print(f"\nWrote {outp}")


def main():
    ap = argparse.ArgumentParser(description="Master analysis and fitting script for PC-006011.")
    ap.add_argument(
        "--data-dir",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"),
        help="Directory containing summary TSV tables",
    )
    ap.add_argument(
        "--write-summaries",
        action="store_true",
        help="Rewrite data/fsr_summary.tsv and data/power_spectrum_summary.tsv from computed fits",
    )
    args = ap.parse_args()

    qs = load_tsv_dict(os.path.join(args.data_dir, "qs_summary.tsv"))
    analyze_inst_qs(qs)
    analyze_diff_qs(qs, args.data_dir)
    analyze_qs_extras(args.data_dir)
    analyze_fsr(args.data_dir, write_summaries=args.write_summaries)
    analyze_power_spectra(args.data_dir, write_summaries=args.write_summaries)


if __name__ == "__main__":
    main()
