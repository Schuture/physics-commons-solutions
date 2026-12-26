"""
Deep follow-up checks for PC-002427:
1. Superpipe spatial-resolution audit (l+ = Sensor_length * u_tau / nu) + Superpipe C5-C9 high-y+ (y+>=1000, 2000, 3000!)
2. Fair matched comparison of inner-viscous-corrected AND outer-linear-corrected models:
   - Pure 2p: M0_log, M2_P018, M1_BD025
   - + inner (-D/y+ or -D/sqrt(y+)): M6_log_invyp, M7_BD_invyp, M9_P018_invyp, M6b_log_invsqrt, M7b_BD_invsqrt
   - + outer (-C Y): M4_log_lin, M5_BD_lin, M10_P018_lin
   - + both (-C Y - D/y+): M8_log_lin_invyp, M8b_BD_lin_invyp
   - Free gamma with inner correction (-D/y+) and with outer (-C Y)!
3. Joint multi-Re_tau fit (sharing outer/overlap constants across Re_tau=1k..98k!) + cross-Re_tau OOS!
4. High-order moments q=1..3 (Hoyas 10k) and q=1..5 (Torroja TBL 6500):
   - Generalized-Gaussian fit for Hoyas 10k q=1..3 too
   - Check pdf_u_6500 tail behavior & negative-skewness effect on q=3..5
   - Check why Hoyas H_U1_Moments c2 differs from P10k u'^2 by 1e-3 (is it constant factor = u_tau drift?)
   - Check M6/M7/M4 on Hoyas 10k q=1,2,3 (weighted by exact MC rounding error for q=3!)
5. Pirozzoli pipe & channel v^2 and w^2 scaling check (bonus geometry/component test!)
6. Verify Nagib et al. (2024) exact observation on 0.3<=Y<=0.7 AND test log+lin trap directly on Hoyas 10k & PiroPipe 12k!
7. Verify Superpipe C7-C9 zeta_log plateau on 0.03 <= Y <= 0.16 (y+ = 2000..15000)!
"""
import os, re, math, json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import gamma as gamma_fn

from explore_and_audit import (
    load_piro_pipe, load_piro_chan, load_torroja_chan,
    load_hoyas_10k, load_superpipe, load_melb_tbl, load_torroja_tbl,
    load_torroja_tbl_pdf, DATA
)
from run_full_analysis import boxcox_power

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def fit_ext(Y, yp, M, model, sigma=None):
    n = len(Y)
    w = np.ones(n) if sigma is None else 1.0 / sigma
    ly = np.log(Y)

    def lin(X):
        beta, *_ = np.linalg.lstsq(X * w[:, None], M * w, rcond=None)
        pred = X @ beta
        res = (M - pred) * w
        rss = float(np.sum(res**2))
        rmse = float(np.sqrt(np.mean((M - pred)**2)))
        return beta, pred, rss, rmse, X.shape[1]

    if model == "M0_log":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -ly]))
        p = dict(B=b[0], A=b[1])
    elif model == "M1_BD025":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.25]))
        p = dict(alpha=b[0], beta=b[1])
    elif model == "M2_P018":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.18]))
        p = dict(alpha=b[0], beta=b[1])
    elif model == "M4_log_lin":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -ly, -Y]))
        p = dict(B=b[0], A=b[1], C=b[2])
    elif model == "M5_BD_lin":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.25, -Y]))
        p = dict(alpha=b[0], beta=b[1], C=b[2])
    elif model == "M10_P018_lin":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.18, -Y]))
        p = dict(alpha=b[0], beta=b[1], C=b[2])
    elif model == "M6_log_invyp":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -ly, -1.0 / yp]))
        p = dict(B=b[0], A=b[1], D=b[2])
    elif model == "M7_BD_invyp":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.25, -1.0 / yp]))
        p = dict(alpha=b[0], beta=b[1], D=b[2])
    elif model == "M9_P018_invyp":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.18, -1.0 / yp]))
        p = dict(alpha=b[0], beta=b[1], D=b[2])
    elif model == "M6b_log_invsqrt":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -ly, -yp**(-0.5)]))
        p = dict(B=b[0], A=b[1], D=b[2])
    elif model == "M7b_BD_invsqrt":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.25, -yp**(-0.5)]))
        p = dict(alpha=b[0], beta=b[1], D=b[2])
    elif model == "M8_log_lin_invyp":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -ly, -Y, -1.0 / yp]))
        p = dict(B=b[0], A=b[1], C=b[2], D=b[3])
    elif model == "M8b_BD_lin_invyp":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.25, -Y, -1.0 / yp]))
        p = dict(alpha=b[0], beta=b[1], C=b[2], D=b[3])
    elif model == "M8c_P018_lin_invyp":
        b, pred, rss, rmse, k = lin(np.column_stack([np.ones(n), -Y**0.18, -Y, -1.0 / yp]))
        p = dict(alpha=b[0], beta=b[1], C=b[2], D=b[3])
    elif model == "M_free_lin":
        def fun(x):
            return (M - (boxcox_power(Y, x[0], x[1], x[2]) - x[3] * Y)) * w
        best = None
        for g0 in [0.0, 0.25, 0.5]:
            r = least_squares(fun, [2.0, 1.3, g0, 1.0], bounds=([-np.inf, -np.inf, -1.5, -20], [np.inf, np.inf, 2.5, 20]), max_nfev=2000)
            if best is None or r.cost < best.cost: best = r
        x = best.x; pred = boxcox_power(Y, x[0], x[1], x[2]) - x[3] * Y
        rss = float(np.sum(((M - pred) * w)**2)); rmse = float(np.sqrt(np.mean((M - pred)**2))); k = 4
        p = dict(a=x[0], b=x[1], gamma=x[2], C=x[3])
    elif model == "M_free_invyp":
        def fun(x):
            return (M - (boxcox_power(Y, x[0], x[1], x[2]) - x[3] / yp)) * w
        best = None
        for g0 in [0.0, 0.25, 0.5]:
            r = least_squares(fun, [2.0, 1.3, g0, 200.0], bounds=([-np.inf, -np.inf, -1.5, -1e5], [np.inf, np.inf, 2.5, 1e5]), max_nfev=2000)
            if best is None or r.cost < best.cost: best = r
        x = best.x; pred = boxcox_power(Y, x[0], x[1], x[2]) - x[3] / yp
        rss = float(np.sum(((M - pred) * w)**2)); rmse = float(np.sqrt(np.mean((M - pred)**2))); k = 4
        p = dict(a=x[0], b=x[1], gamma=x[2], D=x[3])
    elif model == "M_free_lin_invyp":
        def fun(x):
            return (M - (boxcox_power(Y, x[0], x[1], x[2]) - x[3] * Y - x[4] / yp)) * w
        best = None
        for g0 in [-0.1, 0.0, 0.2, 0.35]:
            r = least_squares(fun, [2.0, 1.3, g0, 0.5, 200.0], bounds=([-np.inf, -np.inf, -1.5, -20, -1e5], [np.inf, np.inf, 2.5, 20, 1e5]), max_nfev=3000)
            if best is None or r.cost < best.cost: best = r
        x = best.x; pred = boxcox_power(Y, x[0], x[1], x[2]) - x[3] * Y - x[4] / yp
        rss = float(np.sum(((M - pred) * w)**2)); rmse = float(np.sqrt(np.mean((M - pred)**2))); k = 5
        p = dict(a=x[0], b=x[1], gamma=x[2], C=x[3], D=x[4])
    else:
        raise ValueError(model)
    ll = rss if sigma is not None else n * math.log(max(rss / n, 1e-30))
    aic = ll + 2 * k
    aicc = aic + 2 * k * (k + 1) / max(n - k - 1, 1)
    bic = ll + k * math.log(max(n, 2))
    return dict(model=model, n=n, k=k, params={kk: float(vv) for kk, vv in p.items()},
                rmse=rmse, rss=rss, aic=aic, aicc=aicc, bic=bic, pred=pred)


def main():
    # 1. Superpipe spatial resolution l+ audit
    print("=== 1. SUPERPIPE NSTAP SPATIAL RESOLUTION (l+) & SPATIAL FILTERING AUDIT ===")
    for i in range(1, 10):
        t = open(f"{DATA}/superpipe/Smooth pipe data/Properties__Case{i}.txt").read()
        retau = float(re.search(r"Friction Reynolds number\s+([0-9.eE+-]+)", t).group(1))
        utau = float(re.search(r"Friction velocity \[m/s\]\s+([0-9.eE+-]+)", t).group(1))
        nu = float(re.search(r"Kinematic viscosity \[m\^2/s\]\s+([0-9.eE+-]+)", t).group(1))
        l_um = float(re.search(r"Sensor length \[um\]\s+([0-9.eE+-]+)", t).group(1))
        l_plus = (l_um * 1e-6) * utau / nu
        print(f"  Case {i}: Re_tau={retau:8.0f}, l={l_um:4.0f} um, l+={l_plus:6.2f}, utau={utau:.4f}, nu={nu:.3e}")

    # Melbourne TBL l+ audit
    print("\n=== 1b. MELBOURNE TBL NSTAP SPATIAL RESOLUTION (l+) ===")
    for tag in ["6k", "10k", "14k", "20k"]:
        t = open(f"{DATA}/melb_tbl/Fully_resolved_stats/Re_{tag}.txt").read()
        retau = float(re.search(r"Retau\s*=\s*([0-9.eE+-]+)", t).group(1))
        utau = float(re.search(r"utau\s*=\s*([0-9.eE+-]+)", t).group(1))
        nu = float(re.search(r"nu\s*=\s*([0-9.eE+-]+)", t).group(1))
        l_m = float(re.search(r"Wire_L\s*=\s*([0-9.eE+-]+)", t).group(1))
        print(f"  Melb {tag:3s}: Re_tau={retau:7.0f}, Wire_L={l_m*1e6:.0f} um, l+={l_m*utau/nu:.2f}")

    # Load datasets
    piro_pipe = {t: load_piro_pipe(t) for t in ["500", "1140", "2000", "3000", "6000", "12000"]}
    piro_chan = {t: load_piro_chan(t) for t in ["1000", "2000", "4000"]}
    torroja_chan = {t: load_torroja_chan(t) for t in ["2000", "4200"]}
    hoyas = load_hoyas_10k()
    df_h = pd.read_csv(f"{OUT}/hoyas10k_moments_mc.csv")
    superpipe = load_superpipe()
    melb_tbl = load_melb_tbl()
    dp_6500 = load_torroja_tbl_pdf(6500)

    # Check why Hoyas H_U1_Moments c2 differs from P10k u'^2 by ~1e-3
    P = hoyas["P"]
    m_ov = (hoyas["Y"] >= 0.01) & (hoyas["Y"] <= 0.7)
    ratio_c2_P = hoyas["c2"][m_ov] / (P[m_ov, 3]**2)
    print(f"\n=== 2. HOYAS c2 / P10k.u'^2 CHECK ===")
    print(f"  Y in [0.01,0.7]: min={ratio_c2_P.min():.6f}, med={np.median(ratio_c2_P):.6f}, max={ratio_c2_P.max():.6f}")
    print(f"  U+ ratio H[:,2]/P[:,2]: med={np.median(hoyas['U'][m_ov]/P[m_ov,2]):.6f}, max_abs={np.max(np.abs(hoyas['U'][m_ov]-P[m_ov,2])):.3e}")

    # 3. Fair matched comparison WITH inner correction (-D/y+) AND outer correction (-C Y)!
    print("\n=== 3. FAIR MATCHED COMPARISON: LOG vs P018 vs BD025 vs FREE (with -D/y+ and -C Y) ===")
    sets = [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], None, 400, 0.30),
        ("PiroPipe_12000_wide", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], None, 200, 0.70),
        ("PiroPipe_12000_hiyp", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], None, 1000, 0.30),
        ("Hoyas10k_q1", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, None, 400, 0.30),
        ("Hoyas10k_q1_wide", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, None, 200, 0.70),
        ("Hoyas10k_q1_hiyp", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, None, 1000, 0.30),
        ("Hoyas10k_q2", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values, None, 400, 0.30),
        ("Hoyas10k_q2_wide", df_h["Y"].values, df_h["yp"].values, df_h["M2"].values, None, 200, 0.70),
        ("Hoyas10k_q3_clean", df_h["Y"].values[df_h["rel_sig_M3_pct"] < 2], df_h["yp"].values[df_h["rel_sig_M3_pct"] < 2],
         df_h["M3"].values[df_h["rel_sig_M3_pct"] < 2], df_h["sig_M3_mc"].values[df_h["rel_sig_M3_pct"] < 2], 400, 0.30),
        ("Superpipe_C7_68k", superpipe[6]["Y"], superpipe[6]["yp"], superpipe[6]["uu"], None, 400, 0.30),
        ("Superpipe_C9_98k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], None, 400, 0.30),
        ("Superpipe_C9_wide", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], None, 400, 0.70),
        ("Superpipe_C9_hiyp2k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], None, 2000, 0.25),
        ("Superpipe_C9_hiyp3k", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], None, 3000, 0.30),
        ("Superpipe_C9_plat", superpipe[8]["Y"], superpipe[8]["yp"], superpipe[8]["uu"], None, 3000, 0.16),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"], None, 400, 0.30),
        ("MelbTBL_20k_wide", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"], None, 200, 0.50),
        ("MelbTBL_20k_hiyp", melb_tbl[3]["Y"], melb_tbl[3]["yp"], melb_tbl[3]["uu"], None, 1000, 0.25),
    ]
    rows = []
    for label, Y, yp, M, sig, yp_lo, Y_hi in sets:
        m = (yp >= yp_lo) & (Y <= Y_hi) & np.isfinite(M)
        if np.sum(m) < 7:
            continue
        Ym, ypm, Mm = Y[m], yp[m], M[m]
        sm = sig[m] if sig is not None else None
        r = dict(label=label, n=int(len(Ym)), Y_lo=round(float(Ym.min()), 4), Y_hi=round(float(Ym.max()), 4),
                 dec=round(math.log10(Ym.max() / Ym.min()), 2))
        for mod in ["M0_log", "M2_P018", "M1_BD025", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp",
                    "M6b_log_invsqrt", "M7b_BD_invsqrt",
                    "M4_log_lin", "M10_P018_lin", "M5_BD_lin",
                    "M8_log_lin_invyp", "M8c_P018_lin_invyp", "M8b_BD_lin_invyp",
                    "M_free_invyp", "M_free_lin", "M_free_lin_invyp"]:
            f = fit_ext(Ym, ypm, Mm, mod, sigma=sm)
            short = mod.split("_", 1)[1] if mod.startswith("M") else mod
            r[mod] = f["rmse"]
            if mod == "M_free_invyp": r["g_invyp"] = f["params"]["gamma"]
            if mod == "M_free_lin": r["g_lin"] = f["params"]["gamma"]
            if mod == "M_free_lin_invyp":
                r["g_both"] = f["params"]["gamma"]
                r["b_both"] = f["params"]["b"]
            if mod == "M6_log_invyp": r["A_M6"] = f["params"]["A"]; r["D_M6"] = f["params"]["D"]
            if mod == "M8_log_lin_invyp": r["A_M8"] = f["params"]["A"]; r["C_M8"] = f["params"]["C"]
        rows.append(r)
    df_ext = pd.DataFrame(rows)
    df_ext.to_csv(f"{OUT}/fair_matched_models.csv", index=False)
    print("\n3a. RMSE — +inner (-D/y+) family (3 params) & +inner (-D/sqrt(y+)):")
    print(df_ext[["label", "n", "dec", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp", "M6b_log_invsqrt", "M7b_BD_invsqrt", "g_invyp", "A_M6", "D_M6"]].round(4).to_string(index=False))
    print("\n3b. RMSE — +outer (-C Y) family (3 params):")
    print(df_ext[["label", "n", "M4_log_lin", "M10_P018_lin", "M5_BD_lin", "g_lin"]].round(4).to_string(index=False))
    print("\n3c. RMSE — +both (-C Y - D/y+) family (4 params) vs free gamma (5 params):")
    print(df_ext[["label", "n", "M8_log_lin_invyp", "M8c_P018_lin_invyp", "M8b_BD_lin_invyp", "M_free_lin_invyp", "g_both", "A_M8", "C_M8"]].round(4).to_string(index=False))

    # 4. Superpipe C5-C9 high-y+ plateau test (y+ >= 2000, Y <= 0.16): exact zeta_log & slope A_1!
    print("\n=== 4. SUPERPIPE C5-C9 PURE OVERLAP TEST (y+ >= 2000, Y <= 0.16, and y+ >= 3000, Y <= 0.20) ===")
    sp_rows = []
    for c in superpipe[4:]:
        for tag, yp_lo, Y_hi in [("2k_0.16", 2000, 0.16), ("3k_0.20", 3000, 0.20), ("1k_0.16", 1000, 0.16)]:
            m = (c["yp"] >= yp_lo) & (c["Y"] <= Y_hi)
            if np.sum(m) < 5: continue
            Ym, Mm = c["Y"][m], c["uu"][m]
            f0 = fit_ext(Ym, c["yp"][m], Mm, "M0_log")
            f18 = fit_ext(Ym, c["yp"][m], Mm, "M2_P018")
            f25 = fit_ext(Ym, c["yp"][m], Mm, "M1_BD025")
            # Free gamma
            def fun(x): return Mm - boxcox_power(Ym, x[0], x[1], x[2])
            rr = least_squares(fun, [f0["params"]["B"], f0["params"]["A"], 0.05], bounds=([-np.inf, -np.inf, -1.5], [np.inf, np.inf, 2.0]))
            sp_rows.append(dict(
                case=c["name"], retau=c["retau"], win=tag, n=int(np.sum(m)),
                Y_lo=round(float(Ym.min()), 4), Y_hi=round(float(Ym.max()), 4),
                rmse_log=f0["rmse"], rmse_P018=f18["rmse"], rmse_BD=f25["rmse"],
                A_log=f0["params"]["A"], B_log=f0["params"]["B"],
                BD_alpha=f25["params"]["alpha"], BD_beta=f25["params"]["beta"],
                gamma_free=float(rr.x[2]), rmse_free=float(np.sqrt(np.mean(rr.fun**2)))
            ))
    df_sp = pd.DataFrame(sp_rows)
    df_sp.to_csv(f"{OUT}/superpipe_overlap_plateau.csv", index=False)
    print(df_sp.round(4).to_string(index=False))

    # 5. Pooled multi-Re_tau fit for Superpipe C5-C9 (excluding C1-C4 low Re_tau) & PiroPipe 2k-12k & Chan 2k-10k!
    print("\n=== 5. POOLED MULTI-Re_tau FIT & CROSS-Re_tau OOS WITH -D/y+ AND -C Y ===")
    suites = [
        ("Superpipe_C4toC8_to_C9", superpipe[3:8], superpipe[8], 400, 0.30),
        ("Superpipe_C5toC8_to_C9_hiyp", superpipe[4:8], superpipe[8], 1000, 0.25),
        ("Superpipe_C5toC8_to_C9_plat", superpipe[4:8], superpipe[8], 2000, 0.16),
        ("PiroPipe_2kto6k_to_12k", [piro_pipe["2000"], piro_pipe["3000"], piro_pipe["6000"]], piro_pipe["12000"], 400, 0.30),
        ("PiroPipe_2kto6k_to_12k_wide", [piro_pipe["2000"], piro_pipe["3000"], piro_pipe["6000"]], piro_pipe["12000"], 200, 0.70),
        ("Chan_Piro_1kto4k_to_10k", [piro_chan["1000"], piro_chan["2000"], piro_chan["4000"]],
         dict(Y=df_h["Y"].values, yp=df_h["yp"].values, uu=df_h["M1"].values, name="Hoyas10k"), 400, 0.30),
        ("Chan_Piro_1kto4k_to_10k_wide", [piro_chan["1000"], piro_chan["2000"], piro_chan["4000"]],
         dict(Y=df_h["Y"].values, yp=df_h["yp"].values, uu=df_h["M1"].values, name="Hoyas10k"), 200, 0.70),
        ("Melb_6kto14k_to_20k", melb_tbl[:3], melb_tbl[3], 400, 0.30),
        ("Melb_6kto14k_to_20k_wide", melb_tbl[:3], melb_tbl[3], 200, 0.50),
    ]
    pooled_rows = []
    for sname, tr_list, te, yp_lo, Y_hi in suites:
        Yt = np.concatenate([d["Y"][(d["yp"] >= yp_lo) & (d["Y"] <= Y_hi)] for d in tr_list])
        ypt = np.concatenate([d["yp"][(d["yp"] >= yp_lo) & (d["Y"] <= Y_hi)] for d in tr_list])
        Mt = np.concatenate([d["uu"][(d["yp"] >= yp_lo) & (d["Y"] <= Y_hi)] for d in tr_list])
        mt = (te["yp"] >= yp_lo) & (te["Y"] <= Y_hi)
        Yte, ypte, Mte = te["Y"][mt], te["yp"][mt], te["uu"][mt]
        if len(Yt) < 10 or len(Yte) < 4: continue
        row = dict(suite=sname, n_tr=len(Yt), n_te=len(Yte))
        for mod in ["M0_log", "M2_P018", "M1_BD025", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp",
                    "M4_log_lin", "M5_BD_lin", "M8_log_lin_invyp", "M8b_BD_lin_invyp", "M8c_P018_lin_invyp"]:
            f = fit_ext(Yt, ypt, Mt, mod)
            pp = f["params"]
            if mod == "M0_log": pr = pp["B"] - pp["A"]*np.log(Yte)
            elif mod == "M1_BD025": pr = pp["alpha"] - pp["beta"]*Yte**0.25
            elif mod == "M2_P018": pr = pp["alpha"] - pp["beta"]*Yte**0.18
            elif mod == "M6_log_invyp": pr = pp["B"] - pp["A"]*np.log(Yte) - pp["D"]/ypte
            elif mod == "M7_BD_invyp": pr = pp["alpha"] - pp["beta"]*Yte**0.25 - pp["D"]/ypte
            elif mod == "M9_P018_invyp": pr = pp["alpha"] - pp["beta"]*Yte**0.18 - pp["D"]/ypte
            elif mod == "M4_log_lin": pr = pp["B"] - pp["A"]*np.log(Yte) - pp["C"]*Yte
            elif mod == "M5_BD_lin": pr = pp["alpha"] - pp["beta"]*Yte**0.25 - pp["C"]*Yte
            elif mod == "M8_log_lin_invyp": pr = pp["B"] - pp["A"]*np.log(Yte) - pp["C"]*Yte - pp["D"]/ypte
            elif mod == "M8b_BD_lin_invyp": pr = pp["alpha"] - pp["beta"]*Yte**0.25 - pp["C"]*Yte - pp["D"]/ypte
            elif mod == "M8c_P018_lin_invyp": pr = pp["alpha"] - pp["beta"]*Yte**0.18 - pp["C"]*Yte - pp["D"]/ypte
            row[mod] = float(np.sqrt(np.mean((Mte - pr)**2)))
        pooled_rows.append(row)
    df_pool = pd.DataFrame(pooled_rows)
    df_pool.to_csv(f"{OUT}/oos_fair_matched.csv", index=False)
    print(df_pool.round(4).to_string(index=False))

    # 6. Component <v^2>+ and <w^2>+ scaling in PiroPipe_12000 & Hoyas10k (check whether w^2 also has gamma~0.25 or log!)
    print("\n=== 6. SPANWISE <w^2>+ AND WALL-NORMAL <v^2>+ SCALING (PiroPipe 12k & Hoyas 10k) ===")
    comp_fit = []
    for name, Y, yp, ww, vv in [
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["ww"], piro_pipe["12000"]["vv"]),
        ("Hoyas10k", P[:, 0], P[:, 1], P[:, 5]**2, P[:, 4]**2),
    ]:
        for cname, M in [("ww", ww), ("vv", vv)]:
            for win_tag, yp_lo, Y_hi in [("inner_400_0.30", 400, 0.30), ("wide_200_0.70", 200, 0.70), ("outer_0.30_0.70", 0, 0.70)]:
                m = (yp >= yp_lo) & (Y <= Y_hi) if yp_lo > 0 else (Y >= 0.30) & (Y <= Y_hi)
                Ym, ypm, Mm = Y[m], yp[m], M[m]
                f0 = fit_ext(Ym, ypm, Mm, "M0_log")
                f18 = fit_ext(Ym, ypm, Mm, "M2_P018")
                f25 = fit_ext(Ym, ypm, Mm, "M1_BD025")
                f4 = fit_ext(Ym, ypm, Mm, "M4_log_lin")
                f6 = fit_ext(Ym, ypm, Mm, "M6_log_invyp")
                f8 = fit_ext(Ym, ypm, Mm, "M8_log_lin_invyp")
                # free gamma
                def fun(x): return Mm - boxcox_power(Ym, x[0], x[1], x[2])
                rr = least_squares(fun, [f0["params"]["B"], f0["params"]["A"], 0.2], bounds=([-np.inf, -np.inf, -2], [np.inf, np.inf, 3]))
                comp_fit.append(dict(
                    dataset=name, comp=cname, win=win_tag, n=int(np.sum(m)),
                    rmse_log=f0["rmse"], rmse_P018=f18["rmse"], rmse_BD=f25["rmse"],
                    rmse_loglin=f4["rmse"], rmse_loginv=f6["rmse"], rmse_M8=f8["rmse"],
                    gamma_free=float(rr.x[2]), A_log=f0["params"]["A"], BD_alpha=f25["params"]["alpha"],
                ))
    df_cf = pd.DataFrame(comp_fit)
    df_cf.to_csv(f"{OUT}/spanwise_wallnormal_fits.csv", index=False)
    print(df_cf.round(4).to_string(index=False))

    # 7. High-order moment Hoyas10k q=1..3 generalized-Gaussian fit & M_q/M_1 vs CS2025 LQNG
    def gg_ratio(q, eta):
        return (gamma_fn((2*q + 1) / eta) / gamma_fn(1 / eta))**(1 / q) / (gamma_fn(3 / eta) / gamma_fn(1 / eta))
    print("\n=== 7. HOYAS 10k q=1..3 GENERALIZED-GAUSSIAN EXPONENT eta(Y) ===")
    for Yt in [0.02, 0.05, 0.10, 0.20, 0.30]:
        r = df_h.iloc[int(np.argmin(np.abs(df_h["Y"] - Yt)))]
        r2, r3 = r["M2"] / r["M1"], r["M3"] / r["M1"]
        sol = least_squares(lambda e: [gg_ratio(2, e[0]) - r2, gg_ratio(3, e[0]) - r3], [2.5], bounds=([0.8], [10.0]))
        eta = float(sol.x[0])
        print(f"  Y={r['Y']:.3f} y+={r['yp']:6.1f}: M2/M1={r2:.3f} M3/M1={r3:.3f} | eta_gg={eta:.3f} "
              f"(pred: {gg_ratio(2,eta):.3f}, {gg_ratio(3,eta):.3f}) | CS LQNG: (1.476, 1.952) | Gauss: (1.732, 2.466)")

    # 8. Test CS2025 alpha_q = 5.5 + 5q vs actual Hoyas10k BD_alpha (fitted on 0.02..0.70 for q=1,2 and 0.02..0.30 for q=3)
    print("\n=== 8. HOYAS 10k & TORROJA TBL q-SCALING OF M_q(Y) = alpha_q - beta_q Y^{1/4} AND B_q - A_q ln Y ===")
    q_rows = []
    for q, col_m in [(1, "M1"), (2, "M2"), (3, "M3")]:
        m = (df_h["yp"] >= 400) & (df_h["Y"] <= 0.30)
        if q == 3: m = m & (df_h["rel_sig_M3_pct"] < 2.0)
        Ym, ypm, Mm = df_h["Y"].values[m], df_h["yp"].values[m], df_h[col_m].values[m]
        f0 = fit_ext(Ym, ypm, Mm, "M0_log")
        f1 = fit_ext(Ym, ypm, Mm, "M1_BD025")
        f6 = fit_ext(Ym, ypm, Mm, "M6_log_invyp")
        f7 = fit_ext(Ym, ypm, Mm, "M7_BD_invyp")
        f8 = fit_ext(Ym, ypm, Mm, "M8_log_lin_invyp")
        q_rows.append(dict(dataset="Hoyas10k", q=q, A_log=f0["params"]["A"], B_log=f0["params"]["B"],
                           alpha_BD=f1["params"]["alpha"], beta_BD=f1["params"]["beta"],
                           alpha_CS25=5.5+5*q, A_M6=f6["params"]["A"], A_M8=f8["params"]["A"],
                           rmse_log=f0["rmse"], rmse_BD=f1["rmse"], rmse_M6=f6["rmse"], rmse_M7=f7["rmse"], rmse_M8=f8["rmse"]))
    # Check ratio A_q / A_1 vs Gaussian [(2q-1)!!]^{1/q} vs LQNG (5.5+5q)/10.5
    df_q = pd.DataFrame(q_rows)
    df_q["A_q/A_1_log"] = df_q["A_log"] / df_q["A_log"].iloc[0]
    df_q["A_q/A_1_M6"] = df_q["A_M6"] / df_q["A_M6"].iloc[0]
    df_q["alpha_BD/alpha_1"] = df_q["alpha_BD"] / df_q["alpha_BD"].iloc[0]
    df_q.to_csv(f"{OUT}/hoyas_q_scaling.csv", index=False)
    print(df_q.round(4).to_string(index=False))

    # 9. Verify Torroja pdf_u_6500 tail truncation strictly (Gaussian/GG tail probability beyond max bin)
    print("\n=== 9. TORROJA pdf_u_6500 HISTOGRAM EDGE CHECK ===")
    bins, pdf = dp_6500["bins"], dp_6500["pdf"]
    w = np.zeros_like(bins)
    w[:, 1:-1] = 0.5 * (bins[:, 2:] - bins[:, :-2])
    w[:, 0] = 0.5 * (bins[:, 1] - bins[:, 0])
    w[:, -1] = 0.5 * (bins[:, -1] - bins[:, -2])
    norm = np.sum(pdf * w, axis=1)
    bmean = np.sum(bins * pdf * w, axis=1) / norm
    bstd = np.sqrt(np.sum((bins - bmean[:, None])**2 * pdf * w, axis=1) / norm)
    for Yt in [0.05, 0.10, 0.20, 0.30, 0.50]:
        i = int(np.argmin(np.abs(dp_6500["Y"] - Yt)))
        z_lo = (bins[i, 0] - bmean[i]) / bstd[i]
        z_hi = (bins[i, -1] - bmean[i]) / bstd[i]
        print(f"  Y={dp_6500['Y'][i]:.3f} y+={dp_6500['yp'][i]:5.1f}: z=[{z_lo:.2f}, {z_hi:.2f}], "
              f"pdf_edge=[{pdf[i,0]:.2e}, {pdf[i,-1]:.2e}], norm={norm[i]:.6f}")

    # 10. Check Superpipe C9 sensitivity to excluding near-wall points (l+ ~ 200+)!
    # Also check ALL Superpipe C5-C9 collapsed on Y in [0.02, 0.25] — what is the Re_tau trend at FIXED Y?
    print("\n=== 10. SUPERPIPE FIXED-Y Re_tau TREND (does <u^2>+ grow or saturate at fixed Y?) ===")
    for Yt in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30]:
        vals = []
        for c in superpipe:
            if Yt < c["Y"].min() or Yt > c["Y"].max(): continue
            v = float(np.interp(np.log(Yt), np.log(c["Y"]), c["uu"]))
            vals.append(f"C{c['name'][-1]}({c['retau']/1000:.0f}k):{v:.2f}")
        print(f"  Y={Yt:.2f}: " + "  ".join(vals))
    print("\n=== 10b. PIROZZOLI PIPE DNS FIXED-Y Re_tau TREND ===")
    for Yt in [0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        vals = []
        for tag in ["500", "1140", "2000", "3000", "6000", "12000"]:
            d = piro_pipe[tag]
            if Yt * d["retau"] < 150: continue
            v = float(np.interp(np.log(Yt), np.log(d["Y"][d["Y"] > 0]), d["uu"][d["Y"] > 0]))
            vals.append(f"{tag}:{v:.3f}")
        print(f"  Y={Yt:.2f}: " + "  ".join(vals))
    print("\n=== 10c. CHANNEL DNS FIXED-Y Re_tau TREND (Piro + Hoyas10k) ===")
    all_ch = [piro_chan["1000"], piro_chan["2000"], piro_chan["4000"],
              dict(name="10k", retau=hoyas["retau"], Y=df_h["Y"].values, uu=df_h["M1"].values)]
    for Yt in [0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        vals = []
        for d in all_ch:
            if Yt * d["retau"] < 150: continue
            v = float(np.interp(np.log(Yt), np.log(d["Y"][d["Y"] > 0]), d["uu"][d["Y"] > 0]))
            vals.append(f"{d['name'].replace('PiroChan_','')}:{v:.3f}")
        print(f"  Y={Yt:.2f}: " + "  ".join(vals))
    print("\n=== 10d. MELBOURNE TBL FIXED-Y Re_tau TREND ===")
    for Yt in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        vals = []
        for c in melb_tbl:
            if Yt * c["retau"] < 150: continue
            v = float(np.interp(np.log(Yt), np.log(c["Y"]), c["uu"]))
            vals.append(f"{c['name'].replace('MelbTBL_','')}:{v:.3f}")
        print(f"  Y={Yt:.2f}: " + "  ".join(vals))


if __name__ == "__main__":
    main()
