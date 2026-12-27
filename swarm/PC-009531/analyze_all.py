#!/usr/bin/env python3
"""Comprehensive analysis, exact theoretical comparisons, convergence tables,
and publication-grade figures for PC-009531.
"""
import os
import csv
import glob
import json
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np


import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory_check import eshelby_kernel
from exact_two_tip_dp import (
    build_tip_tau_and_slip,
    cdf_dist,
    exact_one_tip,
    exact_two_tip,
    load_expB_summary,
)


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def mean_se(arr):
    a = np.asarray(arr, dtype=float)
    if len(a) == 0:
        return float("nan"), float("nan")
    if len(a) == 1:
        return float(a[0]), 0.0
    return float(a.mean()), float(a.std(ddof=1) / np.sqrt(len(a)))


def compute_N_off_theory(G, L, l0, dist, p1, p2, dS):
    """Expected number of off-band sites (|y - y0| >= 2) pushed over threshold by the
    initial cohesive Mode-II band of length l0 (w=1) at driving stress dS.
    """
    px = np.arange(l0)
    M = -G[(px[:, None] - px[None, :]) % L, 0]
    gp = np.linalg.solve(M, np.ones(l0))
    # Compute elastic stress increment on full 2D lattice via FFT convolution
    fp = np.zeros((L, L))
    fp[0, :l0] = gp
    stress = np.fft.ifft2(np.fft.fft2(G) * np.fft.fft2(fp)).real * dS
    # Exclude |dy| <= 1 (band row and immediate flanks)
    mask = np.ones((L, L), dtype=bool)
    mask[0, :] = False
    mask[1, :] = False
    mask[L - 1, :] = False
    pos = np.maximum(stress[mask], 0.0)
    return float(cdf_dist(pos, dist, p1, p2).sum())


def compute_c_w_table(G, L):
    out = {}
    for w in [1, 2, 3, 5, 7]:
        rows = []
        for lb in [16, 32, 64, 128]:
            if lb * w > 1000:
                continue
            px = np.tile(np.arange(lb), w)
            py = np.repeat(np.arange(w), lb)
            M = -G[(px[:, None] - px[None, :]) % L, (py[:, None] - py[None, :]) % L]
            gp = np.linalg.solve(M, np.ones(lb * w))
            y0 = w // 2
            max_r = min(w + 8, 25)
            tips = [float(G[(lb - 1 + r - px) % L, (y0 - py) % L] @ gp) for r in range(1, max_r + 1)]
            a = 0.5 * lb
            aeff = (L / np.pi) * np.tan(np.pi * a / L)
            rmax = int(np.argmax(tips) + 1)
            tmax = max(tips)
            rows.append({
                "lb": lb,
                "tip_r1": tips[0],
                "tip_max": tmax,
                "r_max": rmax,
                "cw_max_with_1": (tmax + 1.0) * np.sqrt(w / aeff),
                "cw_r1_with_1": (tips[0] + 1.0) * np.sqrt(w / aeff),
            })
        out[str(w)] = rows
    return out


def analyze_all(base="work/PC-009531", out_dir="work/PC-009531/figs"):
    os.makedirs(out_dir, exist_ok=True)
    d = os.path.join(base, "data")
    summary = {}

    # 1. expA: finite_drop vs cohesive vs single_pass + L=1024 + beta=0.5 + w=3,5
    print("=== 1. expA: Mode-II cohesive vs finite_drop vs single_pass ===")
    expA_files = {
        "coh_L256_w1": "expA_coh_L256_w1.csv",
        "coh_L512_w1": "expA_coh_L512_w1.csv",
        "coh_L1024_w1": "expA_coh_L1024_w1.csv",
        "coh_L512_cont_w1": "expA_coh_L512_cont_w1.csv",
        "coh_L512_beta05": "expA_coh_L512_beta05.csv",
        "coh_L512_w3": "expA_coh_L512_w3.csv",
        "coh_L512_w5": "expA_coh_L512_w5.csv",
        "sp_L512_w1": "expA_sp_L512_w1.csv",
        "fd_L256_w1": "expA_fd_L256_w1.csv",
        "fd_L512_w1": "expA_fd_L512_w1.csv",
        "fd_L1024_w1": "expA_fd_L1024_w1.csv",
        "fd_m6_L512": "expA_fd_m6_L512.csv",
        "fd_m6_L1024": "expA_fd_m6_L1024.csv",
        "coh_m6_L512": "expA_coh_m6_L512.csv",
        "coh_m6_L1024": "expA_coh_m6_L1024.csv",
    }
    expA = {}
    for k, fn in expA_files.items():
        p = os.path.join(d, fn)
        if os.path.exists(p):
            expA[k] = load_csv(p)
    summary["expA"] = expA

    # Print key comparison fd_m6 vs coh_m6 at L=1024
    if "fd_m6_L1024" in expA and "coh_m6_L1024" in expA:
        print("  m_mat=6.0, L=1024: finite_drop(mb=1,sr=0) vs cohesive(Sigma_b=0.5):")
        cmap = {int(r["lb"]): float(r["Sigma_c"]) for r in expA["coh_m6_L1024"]}
        for r in expA["fd_m6_L1024"]:
            lb = int(r["lb"])
            sf = float(r["Sigma_c"])
            sc = cmap.get(lb, float("nan"))
            print(f"    lb={lb:3d}: fd={sf:.5f} coh={sc:.5f} diff={sf-sc:+.5f} pmax={r['n_pass_max']}")
    if "fd_L1024_w1" in expA:
        print("  m_mat=3.0, L=1024: finite_drop(mb=1,sr=0) reload floor:")
        for r in expA["fd_L1024_w1"]:
            lb = int(r["lb"])
            sf = float(r["Sigma_c"])
            print(f"    lb={lb:3d}: Sigma_c={sf:.5f} (Sigma_c-1)*lb={(sf-1)*lb:.3f} pmax={r['n_pass_max']}")

    # Compute the finite-width stress factors at L=512.
    G512, _, _ = eshelby_kernel(512, "picard", 1.0)
    summary["c_w_L512"] = compute_c_w_table(G512, 512)

    # 2. Activity counts versus the matched controls. The initial count
    # does not measure the change in runaway probability caused by the mask.
    print("\n=== 2. Activity outside the seed and the paired controls ===")
    G256, _, _ = eshelby_kernel(256, "picard", 1.0)
    activity = []
    for dist, p1, p2, stresses, tag in [
        ("uniform", 1., .5, [.60], "uni_2dcoh_L256_tr"),
        ("gaussian", 1., .1, [.54], "gau01_2dcoh_L256"),
        ("gaussian", 1., .3, [.60], "gau03_2dcoh_L256"),
        ("weibull", 1., 1.5, [.40, .55, .70], "wb15_2dcoh_L256"),
    ]:
        sim = load_expB_summary(os.path.join(d, f"expB_{tag}.csv"))
        for ds in stresses:
            s = sim[ds]
            activity.append({
                "L": 256, "dist": f"{dist}({p1},{p2})", "dSigma": ds,
                "N_off_theory_l0": compute_N_off_theory(G256, 256, 16, dist, p1, p2, ds),
                "n_off_sim_2d": s["mean_off"], "P_run_2d": s["P_run"],
                "P_run_2d_se": s["P_run_se"],
            })
    summary["off_row_activity"] = activity
    with open(os.path.join(base, "weibull_summary.json")) as f:
        paired = json.load(f)["sizes"]
    summary["weibull_controls"] = {
        key: {"original_at_055": val["original"]["points"][1],
              "fine_n_per_stress": val["fine"]["n_per_stress"],
              "thresholds": val["thresholds"]["primary"]}
        for key, val in paired.items()
    }

    # 3. Discretization, compressibility, width, finite-drop EPM, and size in expB
    print("\n=== 3. expB robustness (continuum, beta=0.5, w=3, wb15 L-FSS, 2d_epm) ===")
    extra_b = {}
    for name, fn in [
        ("uni_2dcoh_L256_pic", "expB_uni_2dcoh_L256_tr.csv"),
        ("uni_2dcoh_L512_pic", "expB_uni_2dcoh_L512_tr.csv"),
        ("uni_2dcoh_L256_cont", "expB_uni_cont_2dcoh_L256.csv"),
        ("uni_2dcoh_L256_b05", "expB_uni_b05_2dcoh_L256.csv"),
        ("uni_w3_1ds_L256", "expB_uni_w3_1ds_L256.csv"),
        ("uni_w3_2dcoh_L256", "expB_uni_w3_2dcoh_L256.csv"),
        ("wb15_2dcoh_L128", "expB_wb15_2dcoh_L128.csv"),
        ("wb15_2dcoh_L256", "expB_wb15_2dcoh_L256.csv"),
        ("wb15_2dcoh_L512", "expB_wb15_2dcoh_L512.csv"),
        ("uni_2depm_L256", "expB_uni_2depm_L256.csv"),
        ("wb15_2depm_L256", "expB_wb15_2depm_L256.csv"),
    ]:
        p = os.path.join(d, fn)
        if os.path.exists(p):
            extra_b[name] = {str(k): v for k, v in load_expB_summary(p).items()}
    # Conditional widths for the w=3 comparison in Section 4.
    w3 = load_csv(os.path.join(d, "expB_uni_w3_2dcoh_L256.csv"))
    for stress, rec in extra_b["uni_w3_2dcoh_L256"].items():
        for key, flag in [("arr", 0), ("run", 1)]:
            values = [float(r["band_width_eff"]) for r in w3
                      if float(r["dSigma"]) == float(stress)
                      and int(r["runaway"]) == flag
                      and int(r["n_total_ev"]) < 80*256]
            rec["weff_" + key] = float(np.mean(values)) if values else None
    summary["expB_extra"] = extra_b

    # Check w=3 tip_r2 prediction (since w=3 skips r=1!)
    if os.path.exists(os.path.join(d, "expB_uni_w3_2dcoh_L256.csv")):
        pts_x = np.tile(np.arange(16), 3)
        pts_y = np.repeat(np.arange(3), 16)
        tau_w3_r2 = np.zeros(128)
        for lb in range(16, 128):
            px = np.tile(np.arange(lb), 3)
            py = np.repeat(np.arange(3), lb)
            M = -G256[(px[:, None] - px[None, :]) % 256, (py[:, None] - py[None, :]) % 256]
            gp = np.linalg.solve(M, np.ones(lb * 3))
            tau_w3_r2[lb] = float(G256[(lb + 1 - px) % 256, (1 - py) % 256] @ gp)
        print("  w=3 2d_cohesive vs exact 2-tip DP using r=2 peak stress (since r=1 is cancelled):")
        for dS in [0.70, 0.85, 1.00, 1.15, 1.30]:
            F_w3 = cdf_dist(dS * tau_w3_r2[16:128], "uniform", 1.0, 0.5)
            pr2, _ = exact_two_tip(F_w3)
            s2 = extra_b["uni_w3_2dcoh_L256"][str(dS)]
            print(f"    dS={dS:.2f}: tau_r2(16)={dS*tau_w3_r2[16]:.3f} th_2tip(r=2)={pr2:.3f} sim_2d={s2['P_run']:.3f}±{s2['P_run_se']:.3f}")

    # 4. Lomax FSS up to L=2048 + power-law fit at alpha=2.0
    print("\n=== 4. Lomax heavy-tail FSS (L=128..2048, dS=0.8) ===")
    lmx_full = {}
    cached_tau = {}
    for alpha in [1.5, 2.0, 3.0]:
        tag = f"{int(round(alpha*10))}"
        rows = []
        for L in [128, 256, 512, 1024, 2048]:
            p = os.path.join(d, f"expB_lmx{tag}_L{L}.csv")
            if not os.path.exists(p):
                continue
            sim = load_expB_summary(p)[0.8]
            # Use the discrete stress table through L=1024.
            if L <= 1024:
                if L not in cached_tau:
                    cached_tau[L] = build_tip_tau_and_slip(L)[0]
                tau = cached_tau[L]
                F_vals = cdf_dist(0.8 * tau[16 : L // 2], "lomax", 0.5, alpha)
                pr1, _ = exact_one_tip(F_vals)
                pr2, _ = exact_two_tip(F_vals)
            else:
                # Retain the original asymptotic approximation tau(lb) = c_inf*sqrt((L/pi)*tan(pi*lb/(2L))) - 1
                lbs = np.arange(16, L // 2)
                aeff = (L / np.pi) * np.tan(np.pi * 0.5 * lbs / L)
                tau_a = 0.949 * np.sqrt(aeff) - 1.0
                F_vals = cdf_dist(0.8 * tau_a, "lomax", 0.5, alpha)
                pr1, _ = exact_one_tip(F_vals)
                pr2, _ = exact_two_tip(F_vals)
            rows.append({"L": L, "P_run_1tip": pr1, "P_run_2tip": pr2, "sim": sim,
                         "stress": "discrete" if L <= 1024 else "0.949 sqrt(a_eff) - 1"})
            print(f"  alpha={alpha:.1f} L={L:4d}: th1={pr1:.4f} th2={pr2:.4f} sim={sim['P_run']:.4f}±{sim['P_run_se']:.4f} adv={sim['mean_adv_arr']:.1f}")
        lmx_full[f"alpha_{alpha:.1f}"] = rows
    # Fit exponent zeta at alpha=2.0
    Ls = np.array([r["L"] for r in lmx_full["alpha_2.0"]], dtype=float)
    Ps = np.array([r["sim"]["P_run"] for r in lmx_full["alpha_2.0"]], dtype=float)
    advs = np.array([r["sim"]["mean_adv_arr"] for r in lmx_full["alpha_2.0"]], dtype=float)
    zeta_fit = -np.polyfit(np.log(Ls), np.log(Ps), 1)[0]
    eta_fit = np.polyfit(np.log(Ls), np.log(advs), 1)[0]
    print(f"  alpha=2.0 power-law fits (L=128..2048): P_run ~ L^(-{zeta_fit:.3f}), mean_adv_arr ~ L^(+{eta_fit:.3f})")
    summary["lomax_fss"] = lmx_full
    summary["lomax_alpha2_exponents"] = {"zeta_Prun": float(zeta_fit), "eta_adv": float(eta_fit)}

    # 5. Experiment C summary
    expC_sum = {}
    for path in sorted(glob.glob(os.path.join(d, "expC_*_cv.csv"))):
        tag = os.path.basename(path).replace("expC_", "").replace("_cv.csv", "")
        cv = load_csv(path)
        ev = load_csv(path.replace("_cv.csv", "_ev.csv"))
        arr = [r for r in ev if int(r["is_spanning"]) == 0 and float(r["x_tip_mean"]) > 0]
        spn = [r for r in ev if int(r["is_spanning"]) == 1]
        Sp, Spe = mean_se([r["Sigma_peak"] for r in cv])
        Sss, Ssse = mean_se([r["Sigma_ss"] for r in cv])
        dSm, dSme = mean_se([r["dSigma_max_av"] for r in cv])
        wm, wme = mean_se([r["w_eff_max_av"] for r in cv])
        rec = {
            "n_samples": len(cv), "Sp": Sp, "Sp_se": Spe, "Sss": Sss, "Sss_se": Ssse,
            "dSmax": dSm, "dSmax_se": dSme, "w_max": wm, "w_max_se": wme,
            "mean_arr": float(np.mean([int(r["n_arrested"]) for r in cv])),
            "mean_span": float(np.mean([int(r["n_spanning"]) for r in cv])),
        }
        if arr:
            xt, xte = mean_se([r["x_tip_mean"] for r in arr])
            xb, xbe = mean_se([r["x_bulk_mean"] for r in arr])
            te, tee = mean_se([r["tip_stress_excess"] for r in arr])
            of, ofe = mean_se([r["n_offband_frac"] for r in arr])
            lb = np.array([float(r["l_band"]) for r in arr])
            S = np.array([float(r["S"]) for r in arr])
            df = float(np.polyfit(np.log(lb), np.log(S), 1)[0]) if len(arr) >= 10 and np.std(np.log(lb)) > 0.1 else float("nan")
            rec.update({
                "n_arr": len(arr), "lb_mean": float(lb.mean()), "lb_q90": float(np.percentile(lb, 90)),
                "x_tip": xt, "x_tip_se": xte, "x_bulk": xb, "x_bulk_se": xbe,
                "tip_ex": te, "tip_ex_se": tee, "off_frac": of, "off_frac_se": ofe,
                "df_S_vs_lb": df,
                "pmax_arr": float(np.mean([float(r["pmax"]) for r in arr])),
                "w_eff_arr": float(np.mean([float(r["w_eff"]) for r in arr])),
            })
        if spn:
            rec.update({
                "n_span": len(spn),
                "pmax_span": float(np.mean([float(r["pmax"]) for r in spn])),
                "w_eff_span": float(np.mean([float(r["w_eff"]) for r in spn])),
                "off_frac_span": float(np.mean([float(r["n_offband_frac"]) for r in spn])),
            })
        expC_sum[tag] = rec
    summary["expC"] = expC_sum

    # 6. Experiment D: 2D atomistic soft-disk glass
    print("\n=== 6. Experiment D: 2D atomistic soft-disk glass (Ozawa 2022 model) ===")
    atom_dir = os.path.join(base, "atomistic")
    atom_groups = {
        "well_N1600": ("w1600_s1001", "w1600_s1002", "w1600_s1003", "w1600_s1004", "w1600_s1005"),
        "well_N1600_s1001_4": tuple(f"w1600_s{i}" for i in range(1001, 1005)),
        "well_N1600_s1001": ("w1600_s1001",),
        "poor_N1600": ("p1600_s2001", "p1600_s2002", "p1600_s2003", "p1600_s2004", "p1600_s2005"),
        "well_N1600_dg5e4": ("w1600_dg5e4_s1001",),
        "well_N3600": ("w3600_s3001", "w3600_s3002"),
        "poor_N3600": ("p3600_s4001", "p3600_s4002"),
    }
    atom_out = {}
    for gname, prefs in atom_groups.items():
        data_g = {
            "g_emb": [], "sig_emb": [], "sig_seed_emb": [], "sig_tip_emb": [], "sig_bulk_emb": [],
            "tip_ex_emb": [], "pred_ex_emb": [], "d2_seed_emb": [], "d2_tip_emb": [], "d2_bulk_emb": [],
            "max_drop": [], "g_drop": [],
            "init_x_tip": [], "init_x_seed": [], "init_x_bulk": [],
            "init_sY_tip": [], "init_sY_seed": [], "init_sY_bulk": [],
            "emb_x_tip": [], "emb_x_seed": [], "emb_x_bulk": [],
            "emb_sY_tip": [], "emb_sY_seed": [], "emb_sY_bulk": [],
            "emb_s0_tip": [], "emb_s0_seed": [], "emb_s0_bulk": [],
        }
        L_val = 60.0 if "3600" in gname else 40.0
        Da_val = 24.0 if "3600" in gname else 16.0
        L_int, Da_int, Db_int = int(L_val), int(Da_val), 6
        # Periodic continuum Eshelby estimate averaged on a lattice box (r=1..7, |y|<=4)
        _, _, Graw_at = eshelby_kernel(L_int, "continuum", 1.0)
        epts = [(x, y) for x in range(-Da_int, Da_int + 1) for y in range(-Db_int, Db_int + 1)
                if (x / (0.5 * Da_int)) ** 2 + (y / (0.5 * Db_int)) ** 2 <= 1.0]
        epx = np.array([p[0] for p in epts])
        epy = np.array([p[1] for p in epts])
        Me = -Graw_at[(epx[:, None] - epx[None, :]) % L_int, (epy[:, None] - epy[None, :]) % L_int]
        gpe = np.linalg.solve(Me, np.ones(len(epx)))
        box_fac = float(np.mean([
            float(Graw_at[(Da_int // 2 + r - epx) % L_int, (y - epy) % L_int] @ gpe)
            for r in range(1, 8) for y in range(-4, 5)
        ]))
        found = 0
        for pref in prefs:
            fc = os.path.join(atom_dir, f"{pref}_curve.csv")
            ft = os.path.join(atom_dir, f"{pref}_thresh.csv")
            if not (os.path.exists(fc) and os.path.exists(ft)):
                continue
            cv = load_csv(fc)
            th = load_csv(ft)
            if not cv or not th:
                continue
            found += 1
            sigs = np.array([float(r["sigma"]) for r in cv])
            gams = np.array([float(r["gamma"]) for r in cv])
            drops = np.diff(sigs)
            imin = int(np.argmin(drops))
            data_g["max_drop"].append(float(-drops[imin]))
            data_g["g_drop"].append(float(gams[imin + 1]))
            emb_rows = [r for r in th if r["stage"] in ("arrested_embryo", "pre_yield")]
            if emb_rows:
                ge = float(emb_rows[0]["gamma"])
                # Find closest curve row
                idx = int(np.argmin(np.abs(gams - ge)))
                r = cv[idx]
                s_gl = float(r["sigma"])
                s_sd = float(r["sig_seed"])
                s_tp = float(r["sig_tip"])
                s_bk = float(r["sig_bulk"])
                data_g["g_emb"].append(ge)
                data_g["sig_emb"].append(s_gl)
                data_g["sig_seed_emb"].append(s_sd)
                data_g["sig_tip_emb"].append(s_tp)
                data_g["sig_bulk_emb"].append(s_bk)
                data_g["tip_ex_emb"].append(s_tp - s_bk)
                data_g["pred_ex_emb"].append(box_fac * max(0.0, s_bk - s_sd))
                if float(r["dmin2_seed"]) >= 0:
                    data_g["d2_seed_emb"].append(float(r["dmin2_seed"]))
                    data_g["d2_tip_emb"].append(float(r["dmin2_tip"]))
                    data_g["d2_bulk_emb"].append(float(r["dmin2_bulk"]))
            for stg, pfx in [("init", "init"), ("arrested_embryo", "emb"), ("pre_yield", "emb")]:
                rows_s = [r for r in th if r["stage"] == stg]
                if not rows_s:
                    continue
                for reg, key in [("tip", "tip"), ("seed_c", "seed"), ("bulk", "bulk")]:
                    sub = [r for r in rows_s if r["region"].startswith(reg)]
                    if sub:
                        data_g[f"{pfx}_x_{key}"].append(float(np.mean([float(r["x_loc"]) for r in sub])))
                        data_g[f"{pfx}_sY_{key}"].append(float(np.mean([float(r["sigY_loc"]) for r in sub])))
                        if pfx == "emb":
                            data_g[f"emb_s0_{key}"].append(float(np.mean([float(r["sig0_loc"]) for r in sub])))
        if found == 0:
            continue
        rec = {"n_samples": found, "box_factor": box_fac,
               "n_dmin2": len(data_g["d2_seed_emb"])}
        for k, v in data_g.items():
            m, se = mean_se(v)
            rec[k] = m
            rec[f"{k}_se"] = se
        rec["seed_to_bulk_dmin2_ratio"] = rec["d2_seed_emb"]/rec["d2_bulk_emb"]
        atom_out[gname] = rec
        print(f"  {gname:18s} n={found}: g_emb={rec['g_emb']:.4f} s_seed={rec['sig_seed_emb']:.3f} "
              f"s_tip={rec['sig_tip_emb']:.3f} s_bulk={rec['sig_bulk_emb']:.3f} "
              f"tip_ex={rec['tip_ex_emb']:+.3f}±{rec['tip_ex_emb_se']:.3f} pred={rec['pred_ex_emb']:+.3f} | "
              f"init x(seed/tip/bulk)={rec['init_x_seed']:.3f}/{rec['init_x_tip']:.3f}/{rec['init_x_bulk']:.3f} | "
              f"emb x(seed/tip/bulk)={rec['emb_x_seed']:.3f}/{rec['emb_x_tip']:.3f}/{rec['emb_x_bulk']:.3f} | "
              f"max_drop={rec['max_drop']:.4f}")
    summary["atomistic"] = atom_out

    with open(os.path.join(base, "analysis_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # ---------------- Generate figures ----------------
    # Fig 1: Tip stress & Mode-II LEFM vs single-pass vs finite_drop reload floor
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for k, lbl, mk, col in [
        ("coh_m6_L1024", "Cohesive (Σ_b=0.5, L=1024)", "o-", "#1f77b4"),
        ("fd_m6_L1024", "Finite-drop (m_b=1, s_r=0, m=6)", "s--", "#d62728"),
        ("coh_L1024_w1", "Cohesive (Σ_b=1.0, m=3)", "^-", "#2ca02c"),
        ("fd_L1024_w1", "Finite-drop (m_b=1, s_r=0, m=3)", "v--", "#ff7f0e"),
        ("sp_L512_w1", "Single-pass (m=3, Δσ=1)", "d:", "#7f7f7f"),
    ]:
        if k not in expA:
            continue
        lbs = [float(r["lb"]) for r in expA[k]]
        scs = [float(r["Sigma_c"]) for r in expA[k]]
        ax.plot(lbs, scs, mk, color=col, ms=5, lw=1.6, label=lbl)
    ax.axhline(1.0, color="#ff7f0e", ls=":", alpha=0.6, lw=1)
    ax.axhline(0.5, color="#1f77b4", ls=":", alpha=0.6, lw=1)
    ax.set_xscale("log")
    ax.set_xlabel(r"Band / seed length $\ell_b$")
    ax.set_ylabel(r"First exterior yield stress $\Sigma_c$")
    ax.set_title("(a) Onset for different slip rules")
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[1]
    for w, col in [(1, "#1f77b4"), (3, "#d62728"), (5, "#2ca02c")]:
        rows_w = summary["c_w_L512"][str(w)]
        lbs = [r["lb"] for r in rows_w]
        cws = [r["cw_max_with_1"] for r in rows_w]
        ax.plot(lbs, cws, "o-", color=col, ms=5, lw=1.6, label=f"w = {w}")
    ax.set_xlabel(r"Band length $\ell_b$ (L=512, Picard)")
    ax.set_ylabel(r"$c_w = (\Delta\sigma_{\max}/\Delta\Sigma + 1)\sqrt{w / a_{\mathrm{eff}}}$")
    ax.set_title("(b) Finite-width tip factors")
    ax.set_ylim(.88, 1.30)
    ax.legend(fontsize=8, frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[2]
    # Exact complex Westergaard angular check for L=1024, lb=256, r=20
    L_a = 1024
    _, _, Graw = eshelby_kernel(L_a, "picard", 1.0)
    lb_a = 256
    px = np.arange(lb_a)
    gp_a = np.linalg.solve(-Graw[(px[:, None] - px[None, :]) % L_a, 0], np.ones(lb_a))
    degs = np.linspace(0, 140, 29)
    num_ang, west_ang = [], []
    a_h = 0.5 * lb_a
    for deg in degs:
        th = np.deg2rad(deg)
        tx = int(round(lb_a - 0.5 + 20 * np.cos(th)))
        ty = int(round(20 * np.sin(th)))
        num_ang.append(float(Graw[(tx - px) % L_a, ty % L_a] @ gp_a))
        z = (tx - 127.5) + 1j * ty
        s = np.sin(np.pi * z / L_a); c = np.cos(np.pi * z / L_a); sa = np.sin(np.pi * a_h / L_a)
        denom = np.sqrt(s * s - sa * sa)
        if np.real(s / denom) < 0:
            denom = -denom
        Z = s / denom
        Zp = -(np.pi / L_a) * c * sa * sa / (denom ** 3)
        west_ang.append(float(np.real(Z) - ty * np.imag(Zp) - 1.0))
    ax.plot(degs, west_ang, "-", color="#1f77b4", lw=2, label="Exact Westergaard-PBC")
    ax.plot(degs, num_ang, "o", color="#d62728", ms=4, label="Discrete Eshelby (L=1024)")
    ax.axhline(0, color="k", lw=0.7, ls=":")
    ax.set_xlabel(r"Angle $\theta$ from band axis (deg)")
    ax.set_ylabel(r"$\Delta\sigma_{xy}(r=20,\theta) / \Delta\Sigma$")
    ax.set_title("(c) Mode-II angular field")
    ax.legend(fontsize=8, frameon=False)
    ax.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_tip_mechanics.png"), dpi=160)
    plt.close()

    # Fig 2: Runaway probability, matched Weibull crossings and Lomax sizes
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    tau512, _, _ = build_tip_tau_and_slip(512, "picard", 1.0, 1, 256)
    ax = axes[0]
    ds_grid = np.linspace(0.38, 0.86, 40)
    p1_c, p2_c = [], []
    for ds in ds_grid:
        Fv = cdf_dist(ds * tau512[16:256], "uniform", 1.0, 0.5)
        a1, _ = exact_one_tip(Fv); a2, _ = exact_two_tip(Fv)
        p1_c.append(a1); p2_c.append(a2)
    ax.plot(ds_grid, p1_c, ":", color="#7f7f7f", lw=1.8, label="One tip (calculation)")
    ax.plot(ds_grid, p2_c, "-", color="#1f77b4", lw=2.0, label="Two tips (DP)")
    for lbl, fn, mk, col in [
        ("1D straight (L=512)", "expB_uni_1ds_L512_tr.csv", "o", "#1f77b4"),
        ("1D skip (L=512)", "expB_uni_1dsk_L512_tr.csv", "^", "#2ca02c"),
        ("2D cohesive (L=256)", "expB_uni_2dcoh_L256_tr.csv", "s", "#d62728"),
        ("2D cohesive (L=512)", "expB_uni_2dcoh_L512_tr.csv", "D", "#ff7f0e"),
    ]:
        sm = load_expB_summary(os.path.join(d, fn))
        xs = sorted(sm.keys())
        ax.errorbar(xs, [sm[x]["P_run"] for x in xs], yerr=[sm[x]["P_run_se"] for x in xs],
                    fmt=mk, color=col, ms=4.5, capsize=2, label=lbl)
    ax.set_xlabel(r"Driving excess stress $\Delta\Sigma$")
    ax.set_ylabel(r"Runaway probability $P_{\mathrm{run}}$")
    ax.set_title("(a) Uniform thresholds and path rules")
    ax.legend(fontsize=7.2, frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[1]
    sizes = ["128", "256", "512"]
    for k, lbl, mk, col, shift in [
        ("straight", "Adjacent tips (DP)", "o", "#385a8d", -.045),
        ("row", "Entire seed row", "s", "#007f79", 0.),
        ("full", "Full lattice", "^", "#cc5721", .045),
    ]:
        values = [paired[L]["thresholds"]["primary"][k] for L in sizes]
        ax.errorbar(np.arange(3)+shift, [v["dSigma"] for v in values],
                    yerr=[v["se"] for v in values], fmt=mk+"-", color=col,
                    lw=1.3, ms=5, capsize=3, label=lbl)
    ax.set_xticks(np.arange(3), sizes)
    ax.set_xlim(-.25, 2.25)
    ax.set_ylim(.34, .89)
    ax.set_xlabel(r"System size $L$")
    ax.set_ylabel(r"Half-probability stress excess $D_{50}$")
    ax.set_title("(b) Weibull(1, 1.5) at fixed stress")
    ax.legend(fontsize=7.8, loc="center left", frameon=False)
    ax.grid(alpha=0.22)

    ax = axes[2]
    for alpha, col, mk in [(1.5, "#d62728", "o"), (2.0, "#1f77b4", "s"), (3.0, "#2ca02c", "^")]:
        rows = lmx_full[f"alpha_{alpha:.1f}"]
        Ls = [r["L"] for r in rows]
        ax.plot(Ls, [r["P_run_2tip"] for r in rows], "-", color=col, lw=1.6, alpha=0.8,
                label=f"DP α={alpha:.1f}")
        ax.errorbar(Ls, [r["sim"]["P_run"] for r in rows], yerr=[r["sim"]["P_run_se"] for r in rows],
                    fmt=mk, color=col, ms=5, capsize=2, label=f"Sim α={alpha:.1f}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 1.45)
    ax.set_xticks(Ls, [str(L) for L in Ls])
    ax.tick_params(axis="x", which="minor", bottom=False, labelbottom=False)
    ax.set_xlabel(r"System size $L$")
    ax.set_ylabel(r"Runaway probability $P_{\mathrm{run}}(L)$")
    ax.set_title(r"(c) Lomax margins at $\Delta\Sigma=0.8$")
    ax.legend(fontsize=7.2, frameon=False, ncol=2)
    ax.grid(alpha=0.25, which="both")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_arrest_and_runaway.png"), dpi=160)
    plt.close()

    # Fig 3: Unconstrained 2D AQS (expC) + Atomistic (expD)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    labels_c = ["g005_s0_L128", "g005_s16_L256", "rej30_s16_L256", "g020_s0_L128", "g020_s0_L256", "wb025_s0_L128", "wb050_s0_L128"]
    labels_c = [k for k in labels_c if k in expC_sum]
    x_pos = np.arange(len(labels_c))
    tip_exs = [expC_sum[k]["tip_ex"] for k in labels_c]
    tip_err = [expC_sum[k]["tip_ex_se"] for k in labels_c]
    offs = [expC_sum[k]["off_frac"] for k in labels_c]
    ax.bar(x_pos - 0.18, tip_exs, 0.36, yerr=tip_err, color="#1f77b4", label=r"Tip stress excess $\Delta\sigma_{\mathrm{tip}}$")
    ax.bar(x_pos + 0.18, offs, 0.36, color="#d62728", alpha=0.85, label="Off-band fraction")
    ax.axhline(0.5, color="#1f77b4", ls=":", lw=1.2, label=r"$s_\infty^{(1)}(1) = 1/2$")
    ax.set_xticks(x_pos)
    ax.set_xticklabels([k.replace("_L", "\nL") for k in labels_c], fontsize=7, rotation=15)
    ax.set_ylabel("Value")
    ax.set_title("(a) Tip stress and off-band activity in AQS")
    ax.legend(fontsize=7.2, frameon=False)
    ax.grid(alpha=0.2, axis="y")

    ax = axes[1]
    # Rejuv seed peak stress vs expA cohesive & finite_drop
    if "rej30_s16_L256" in expC_sum and "fd_L1024_w1" in expA:
        sls = [8, 16, 32, 64]
        sps, spe = [], []
        for sl in sls:
            k = f"rej30_s{sl}_L256" if f"rej30_s{sl}_L256" in expC_sum else f"rej30_s{sl}_L128"
            sps.append(expC_sum[k]["Sp"]); spe.append(expC_sum[k]["Sp_se"])
        ax.errorbar(sls, sps, yerr=spe, fmt="o", color="#d62728", ms=6, capsize=3, label="Strain-controlled peak")
        ax.plot([float(r["lb"]) for r in expA["fd_L1024_w1"]], [float(r["Sigma_c"]) for r in expA["fd_L1024_w1"]],
                "s--", color="#ff7f0e", ms=4.5, label=r"Finite drops ($m_b=1$)")
        ax.plot([float(r["lb"]) for r in expA["coh_L1024_w1"]], [float(r["Sigma_c"]) for r in expA["coh_L1024_w1"]],
                "^-", color="#1f77b4", ms=4.5, label=r"Cohesive ($\Sigma_b=1$)")
        ax.axhline(0.56, color="k", ls=":", lw=1.0, label="Late stress ≈ 0.56")
        ax.set_xscale("log")
        ax.set_xlabel(r"Seed length $\ell_0$")
        ax.set_ylabel("Peak or first exterior yield stress")
        ax.set_title("(b) Seed length and yield stress")
        ax.legend(fontsize=7.2, frameon=False)
        ax.grid(alpha=0.25)

    ax = axes[2]
    # Atomistic comparison (well vs poor at arrested embryo)
    gkeys = [k for k in ["well_N1600", "poor_N1600", "well_N3600", "poor_N3600"] if k in atom_out]
    if gkeys:
        xp = np.arange(len(gkeys))
        ax.bar(xp - 0.18, [atom_out[k]["tip_ex_emb"] for k in gkeys], 0.35,
               yerr=[atom_out[k]["tip_ex_emb_se"] for k in gkeys], capsize=3, color="#1f77b4", label="Measured tip excess")
        ax.bar(xp + 0.18, [atom_out[k]["pred_ex_emb"] for k in gkeys], 0.35,
               color="#2ca02c", alpha=0.8, label="Eshelby box estimate")
        ax.axhline(0, color="k", lw=0.7)
        ax.set_xticks(xp)
        ax.set_xticklabels([k.replace("_", "\n") for k in gkeys], fontsize=8)
        ax.set_ylabel(r"$\sigma_{\mathrm{tip}} - \sigma_{\mathrm{bulk}}$")
        ax.set_title("(c) Soft-disk tip stress at the trigger")
        ax.legend(fontsize=7.5, frameon=False)
        ax.grid(alpha=0.2, axis="y")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig3_aqs_and_atomistic.png"), dpi=160)
    plt.close()

    # Fig 4: Arrest-length CCDF P(l_b - l_0 >= m) for Uniform, Gaussian(0.1, 0.3), Weibull(1.5)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    panels = [
        ("uniform", 1.0, 0.5, 0.60, "expB_uni_1ds_L512_tr.csv", "expB_uni_2dcoh_L256_tr.csv", "(a) Uniform(1, 0.5), ΔΣ=0.60"),
        ("gaussian", 1.0, 0.1, 0.54, "expB_gau01_1ds_L512.csv", "expB_gau01_2dcoh_L256.csv", "(b) Gaussian(1, 0.1), ΔΣ=0.54"),
        ("weibull", 1.0, 1.5, 0.55, "expB_wb15_tip_L512.csv", "expB_wb15_2dcoh_L512.csv", "(c) Weibull(1, 1.5), ΔΣ=0.55"),
    ]
    for ax, (dist, p1, p2, dS, f1, f2, ttl) in zip(axes, panels):
        Fv = cdf_dist(dS * tau512[16:256], dist, p1, p2)
        pr2, pa2 = exact_two_tip(Fv)
        ccdf_th = np.r_[np.cumsum(pa2[::-1])[::-1] + pr2, pr2]
        ms = np.arange(len(ccdf_th))
        ax.step(ms, ccdf_th, where="post", color="#1f77b4", lw=2.0, label="Exact 2-tip DP")
        paths = [("Straight (L=512)", f1, "#1f77b4", "--")]
        if dist == "weibull":
            paths += [("Seed row (L=512)", "expB_wb15_row_L512.csv", "#007f79", "-"),
                      ("Full (L=512)", f2, "#cc5721", "-.")]
        else:
            paths += [("Full (L=256)", f2, "#cc5721", "-.")]
        for lbl, fn, col, ls in paths:
            p = os.path.join(d, fn)
            if not os.path.exists(p):
                continue
            rows = [r for r in load_csv(p) if abs(float(r["dSigma"]) - dS) < 1e-6]
            advs = np.array([int(r["advance"]) for r in rows])
            xs = np.arange(0, int(rows[0]["L"])//2-16+1)
            ys = [float((advs >= x).mean()) for x in xs]
            ax.step(xs, ys, where="post", color=col, ls=ls, lw=1.6, label=lbl)
        ax.set_xlabel(r"Increase in span $m$")
        ax.set_ylabel(r"$P(\ell_b - \ell_0 \geq m)$")
        ax.set_title(ttl)
        if dist == "weibull":
            ax.set_xticks(range(0, 241, 40))
            ax.set_xlim(0, 240)
        else:
            ax.set_xticks(range(0, 21, 5))
            ax.set_xlim(0, 20)
        ax.set_ylim(0, 1.05)
        ax.legend(fontsize=7.5, frameon=False)
        ax.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig4_arrest_ccdf.png"), dpi=160)
    plt.close()

    plot_controls(paired, out_dir)
    print(f"\nSaved {os.path.join(base, 'analysis_summary.json')} and 5 PNG figures in {out_dir}")


def plot_controls(paired, out_dir):
    """Show the two permissions separately at each size, with sampling errors."""
    from weibull_analysis import pava
    fig, axes = plt.subplots(2, 3, figsize=(12.4, 6.5), sharex="col", sharey="row",
                             gridspec_kw=dict(height_ratios=[1.6, 1.0]))
    ink, green, orange, blue = "#25354b", "#007f79", "#cc5721", "#385a8d"
    for col, (size, record) in enumerate(paired.items()):
        ax, diff = axes[:, col]
        series = record["fine"]["points"]
        n = record["fine"]["n_per_stress"]
        x = np.array([v["dSigma"] for v in series])
        for panel in (ax, diff):
            panel.spines[["top", "right"]].set_visible(False)
            panel.spines[["bottom", "left"]].set_color("#91a0ad")
            panel.tick_params(labelsize=9, colors=ink)
            panel.grid(axis="y", color="#e1e7ed", lw=0.7)
            panel.set_axisbelow(True)
            panel.axvline(.55, color="#a3abb4", ls=":", lw=1)
        ax.axhline(.5, color="#848b94", lw=.9, ls="--")
        ax.plot(x, [v["p_straight_dp"] for v in series], ls="--", color=blue,
                label="Adjacent tips (DP)", lw=1.8)
        for key, color, mk, name in [("row", green, "o", "Seed row"),
                                     ("full", orange, "^", "Full lattice")]:
            p = [v[key]["p"] for v in series]
            se = [v[key]["se"] for v in series]
            fitted = np.array(pava([v[key]["count"] for v in series]))/n
            ax.plot(x, fitted, color=color, lw=1.4)
            ax.errorbar(x, p, yerr=se, fmt=mk, color=color, ms=4.8, lw=1.,
                        capsize=2, markeredgewidth=.9, label=name)
            d50 = record["thresholds"]["primary"][key]
            ax.vlines(d50["dSigma"], 0, .50, color=color, lw=.9, alpha=.6)
        ax.set_title(f"$L={size}$    ·    {n} pairs per stress", color=ink, fontsize=11)
        ax.set_ylim(-.03, 1.03)
        ax.set_yticks([0, .25, .5, .75, 1])
        dp = [v["full_minus_row"] for v in series]
        diff.axhline(0, color="#626e7b", lw=.9)
        diff.errorbar(x, [v["delta"] for v in dp], yerr=[v["se"] for v in dp],
                      color=ink, ms=4, fmt="o-", lw=1.1, capsize=2, label="Finer grid")
        old = record["original"]["points"][1]["full_minus_row"]
        diff.errorbar([.55], [old["delta"]], yerr=[old["se"]], color="#9162a5",
                      mfc="white", ms=6, fmt="D", lw=1.4, capsize=3,
                      label="Original seeds at 0.55")
        diff.set_xticks(np.round(np.arange(.35, .66, .05), 2)[
            (np.arange(35, 66, 5) >= round(100*x[0])-1) &
            (np.arange(35, 66, 5) <= round(100*x[-1])+1)])
        diff.set_xlim(x[0]-.012, x[-1]+.012)
        diff.set_xlabel(r"Stress excess $\Delta\Sigma$", color=ink)
    axes[0, 0].set_ylabel(r"Runaway probability $P_{\rm run}$", color=ink)
    axes[1, 0].set_ylabel(r"$P_{\rm full}-P_{\rm row}$", color=ink)
    hs, ls = axes[0, 0].get_legend_handles_labels()
    hd, ld = axes[1, 0].get_legend_handles_labels()
    fig.legend(hs+hd, ls+ld, loc="upper center", ncol=5, frameon=False,
               fontsize=9.5, bbox_to_anchor=(.5, .994), columnspacing=1.8)
    fig.subplots_adjust(top=.869, bottom=.106, left=.079, right=.982, hspace=.155, wspace=.125)
    fig.savefig(os.path.join(out_dir, "fig5_weibull_controls.png"), dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    base_arg = sys.argv[1] if len(sys.argv) > 1 else ("." if os.path.isdir("data") else "work/PC-009531")
    analyze_all(base=base_arg, out_dir=os.path.join(base_arg, "figs"))
