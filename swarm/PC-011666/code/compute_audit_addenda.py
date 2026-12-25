#!/usr/bin/env python3
"""Compute audit addenda (fixed-bins dyn scale budget, dyn 2.5x/3.0x, K2 clipping
check on y3, exact 2301.03607 Table 2 n=44 windows, exact Eq. 5.3 bug comparison,
30-rep per-observable Weinzierl MC breakdown, superfine zeta convergence row) and
fine contour grids referenced to true fitted chi2_min for PC-011666."""
import json
import math
import sys
import time
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import fit_cty3 as fc
import compute_zeta_exact_slices as czs


def main():
    t0 = time.time()
    data_dir = Path("submission/PC-011666/data")
    out_dir = Path("submission/PC-011666")
    weinz = json.loads((data_dir / "weinzierl_nnlo.json").read_text())
    zeta = json.loads((data_dir / "zeta_and_scale.json").read_text())
    hep = json.loads((data_dir / "hepdata_cty3.json").read_text())
    res = json.loads((data_dir / "fit_results.json").read_text())
    cscan = json.loads((data_dir / "crossing_scan.json").read_text())

    th = fc.TheoryTable(weinz, zeta)
    peaks = fc.fit_peak_powerlaws(hep)
    ds_all = fc.select_dataset(hep, th, peaks, C_ll=2.0, cov_mode="block_MO")
    ds_C = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("C",), cov_mode="block_MO")
    ds_T = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("T",), cov_mode="block_MO")
    ds_Y = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("y3",), cov_mode="block_MO")
    ds_CT = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("C", "T"), cov_mode="block_MO")

    add = {}

    # 1. Fixed-bins (primary 853 bins) dyn mu_0/2, mu_0, 2*mu_0 uncertainty budget
    print("=== 1. Fixed-bins dyn scale budget (primary 853 bins) ===")
    fb = {}
    for nm, ds, grp in [("C", ds_C, {"C": 0}), ("T", ds_T, {"T": 0}), ("y3", ds_Y, {"y3": 0}),
                        ("CT_1NP", ds_CT, {"C": 0, "T": 0}), ("CT_2NP", ds_CT, {"C": 0, "T": 1}),
                        ("CTy3_1NP", ds_all, {"C": 0, "T": 0, "y3": 0}),
                        ("CTy3_2NP_CT_y3", ds_all, {"C": 0, "T": 0, "y3": 1}),
                        ("CTy3_3NP", ds_all, {"C": 0, "T": 1, "y3": 2})]:
        r0 = fc.run_fit(ds, th, grp, scale_fac=1.0)
        rl = fc.run_fit(ds, th, grp, scale_fac=0.5)
        rh = fc.run_fit(ds, th, grp, scale_fac=2.0)
        c0, e = r0["alpha_s"], r0["alpha_s_err"]
        sdn, sup = rl["alpha_s"] - c0, rh["alpha_s"] - c0
        half = 0.5 * (max(sdn, sup, 0.0) - min(sdn, sup, 0.0))
        fb[nm] = {
            "n": ds["n"], "alpha_s": c0, "exp_err": e,
            "mu0_x0.5": rl["alpha_s"], "mu0_x2.0": rh["alpha_s"],
            "alpha0_x0.5": rl["alpha0"], "alpha0_x1.0": r0["alpha0"], "alpha0_x2.0": rh["alpha0"],
            "chi2_dof_x0.5": rl["chi2_dof"], "chi2_dof_x1.0": r0["chi2_dof"], "chi2_dof_x2.0": rh["chi2_dof"],
            "scale_dn": sdn, "scale_up": sup, "half_scale": half, "quad_exp_scale": math.hypot(e, half),
        }
        print(f"  {nm:15s}: {c0:.5f}±{e:.5f} [mu/2:{sdn:+.5f}, 2mu:{sup:+.5f}] half={half:.5f} quad={math.hypot(e,half):.5f} | a0={r0['alpha0'][0]:.3f}")
    add["fixed_bins_dyn_budget"] = fb

    # 2. Variable-bins y3 at 2*mu_0 vs fixed-bins y3 at 2*mu_0 & fixed Q/2 n=133 check
    ds_Y_2mu = fc.select_dataset(hep, th, peaks, C_ll=2.0, scale_fac=2.0, obs_set=("y3",), cov_mode="block_MO")
    ry_2mu_var = fc.run_fit(ds_Y_2mu, th, {"y3": 0}, scale_fac=2.0)
    ry_2mu_fix = fc.run_fit(ds_Y, th, {"y3": 0}, scale_fac=2.0)
    ry_q2_133 = fc.run_fit(ds_Y_2mu, th, {"y3": 0}, scale_mode="fixed", scale_fac=0.5)
    add["y3_extra_9bins_check"] = {
        "n_var_2mu": ds_Y_2mu["n"], "n_fix": ds_Y["n"],
        "dyn_2mu_var": {"as": ry_2mu_var["alpha_s"], "a0": ry_2mu_var["alpha0"][0], "chi2": ry_2mu_var["chi2"]},
        "dyn_2mu_fix": {"as": ry_2mu_fix["alpha_s"], "a0": ry_2mu_fix["alpha0"][0], "chi2": ry_2mu_fix["chi2"]},
        "fixed_Q2_n133": {"as": ry_q2_133["alpha_s"], "a0": ry_q2_133["alpha0"][0], "chi2": ry_q2_133["chi2"]},
    }

    # 3. dyn 2.5*mu_0 and 3.0*mu_0 (on fixed 853 bins) + K2 clipping check on y3
    print("=== 2. dyn 2.5x/3.0x & K2 clipping check ===")
    d_high = {}
    for fac in (2.5, 3.0):
        r1 = fc.run_fit(ds_all, th, {"C": 0, "T": 0, "y3": 0}, scale_fac=fac)
        r2 = fc.run_fit(ds_all, th, {"C": 0, "T": 0, "y3": 1}, scale_fac=fac, init_x=[r1["alpha_s"], r1["alpha0"][0], r1["alpha0"][0]])
        d_high[f"mu0_x{fac}"] = {
            "1NP_as": r1["alpha_s"], "1NP_a0": r1["alpha0"][0], "1NP_chi2": r1["chi2"],
            "2NP_as": r2["alpha_s"], "2NP_a0": r2["alpha0"], "2NP_chi2": r2["chi2"],
            "dchi2_12": r1["chi2"] - r2["chi2"],
        }
        print(f"  dyn {fac}x mu0: 1NP {r1['alpha_s']:.5f}({r1['alpha0'][0]:.3f}) chi2={r1['chi2']:.1f} | 2NP {r2['alpha_s']:.5f}({[round(x,3) for x in r2['alpha0']]}) chi2={r2['chi2']:.1f} dchi2={r1['chi2']-r2['chi2']:.2f}")
    add["dyn_high_scale"] = d_high

    fm_y = fc.FastModel(ds_Y, th, scale_mode="dyn", scale_fac=1.0, use_recoil=True)
    ry_fit = res["primary"]["y3"]
    a_lo = fm_y._rk4_a(fm_y.t_tot_lo, ry_fit["alpha_s"])
    sub_lo = a_lo + a_lo**2 * fm_y.sub_c2_lo + a_lo**3 * fm_y.sub_c3_lo
    hnp_lo = fm_y.pref_lo * (ry_fit["alpha0"][0] - 2.0 * math.pi * sub_lo)
    k2_raw = fm_y.c2_lo * hnp_lo
    ry_noK = fc.run_fit(ds_Y, th, {"y3": 0}, np_scheme="d", use_recoil=False)
    add["y3_k2_clipping"] = {
        "n_bins": int(fm_y.n),
        "c2_max": float(np.max(fm_y.c2_lo)),
        "k2_raw_min": float(np.min(k2_raw)),
        "k2_raw_max": float(np.max(k2_raw)),
        "n_clipped_lo": int(np.sum(k2_raw < -0.5)),
        "n_clipped_hi": int(np.sum(k2_raw > 0.5)),
        "y3_with_K2": {"as": ry_fit["alpha_s"], "a0": ry_fit["alpha0"][0], "chi2": ry_fit["chi2"]},
        "y3_noK_scheme_d": {"as": ry_noK["alpha_s"], "a0": ry_noK["alpha0"][0], "chi2": ry_noK["chi2"]},
    }
    print(f"  y3 K2 clip: c2_max={np.max(fm_y.c2_lo):.2f}, raw=[{np.min(k2_raw):.3f},{np.max(k2_raw):.3f}], n_clip_lo={np.sum(k2_raw<-0.5)}/{fm_y.n}, noK chi2={ry_noK['chi2']:.2f} (a0={ry_noK['alpha0'][0]:.4f})")

    # 4. Exact 2301.03607 Table 2 windows (ALEPH 91.2, fixed Q/2, C:[0.25,0.60], T:[0.10,0.30], y3:[0.05,0.30])
    print("=== 3. Exact 2301.03607 Table 2 ranges (ALEPH 91.2, fixed Q/2) ===")
    items_44 = []
    for sp in hep["spectra"]:
        if sp["exp"] != "ALEPH" or abs(sp["Q"] - 91.2) > 0.5:
            continue
        obs = sp["obs"]
        lo_cut, hi_cut = {"C": (0.25, 0.60), "T": (0.10, 0.30), "y3": (0.05, 0.30)}[obs]
        for b in sp["bins"]:
            vlo = math.exp(b["lo"]) if obs == "y3" else b["lo"]
            vhi = math.exp(b["hi"]) if obs == "y3" else b["hi"]
            if vlo >= lo_cut - 1e-9 and vhi <= hi_cut + 1e-9:
                items_44.append((obs, b))
    # Build dataset cleanly via select_dataset + filter
    ds_al_raw = fc.select_dataset(hep, th, peaks, C_ll=1.0, scale_mode="fixed", scale_fac=0.5, q_min=90.0, q_max=92.0, exps=("ALEPH",), v_max_map={"C":0.60,"T":0.30,"y3":0.30})
    lo_map = {"C": 0.25, "T": 0.10, "y3": 0.05}
    keep_items = [it for it in ds_al_raw["items"]
                  if (math.exp(it["lo"]) if it["obs"]=="y3" else it["lo"]) >= lo_map[it["obs"]] - 1e-9]
    n44 = len(keep_items)
    y44 = np.array([it["val"] for it in keep_items])
    st44 = np.array([it["stat"] for it in keep_items])
    sy44 = np.array([it["sys"] for it in keep_items])
    V44 = np.diag(st44**2 + sy44**2)
    for obs in ("C", "T", "y3"):
        ii = np.array([i for i, it in enumerate(keep_items) if it["obs"] == obs], dtype=int)
        if len(ii):
            s = sy44[ii]; mo = np.minimum(s[:,None]**2, s[None,:]**2); np.fill_diagonal(mo, s**2)
            V44[np.ix_(ii, ii)] = np.diag(st44[ii]**2) + mo
    L44 = np.linalg.cholesky(V44); Li44 = np.linalg.inv(L44)
    ds44 = {"n": n44, "items": keep_items, "y": y44, "V": V44, "chol": L44, "Vinv": Li44.T @ Li44}
    r44_1 = fc.run_fit(ds44, th, {"C":0,"T":0,"y3":0}, scale_mode="fixed", scale_fac=0.5)
    r44_2 = fc.run_fit(ds44, th, {"C":0,"T":0,"y3":1}, scale_mode="fixed", scale_fac=0.5, init_x=[r44_1["alpha_s"], r44_1["alpha0"][0], r44_1["alpha0"][0]])
    r44_3 = fc.run_fit(ds44, th, {"C":0,"T":1,"y3":2}, scale_mode="fixed", scale_fac=0.5, init_x=[r44_2["alpha_s"], r44_2["alpha0"][0], r44_2["alpha0"][0], r44_2["alpha0"][1]])
    add["nz2023_exact_n44"] = {
        "n": n44,
        "1NP": {"as": r44_1["alpha_s"], "a0": r44_1["alpha0"], "chi2": r44_1["chi2"], "dof": r44_1["dof"]},
        "2NP": {"as": r44_2["alpha_s"], "a0": r44_2["alpha0"], "chi2": r44_2["chi2"], "dof": r44_2["dof"]},
        "3NP": {"as": r44_3["alpha_s"], "a0": r44_3["alpha0"], "chi2": r44_3["chi2"], "dof": r44_3["dof"]},
    }
    print(f"  n={n44}: 1NP {r44_1['alpha_s']:.5f}({r44_1['alpha0'][0]:.3f}) chi2={r44_1['chi2']:.2f} | 2NP {r44_2['alpha_s']:.5f}({[round(x,3) for x in r44_2['alpha0']]}) chi2={r44_2['chi2']:.2f}")

    # 5. Exact impact of Eq. (5.3) missing -2*beta0*sigma1*ln(xR)*A term (minimized!)
    print("=== 4. Exact Eq. (5.3) bug impact (minimized) ===")
    from scipy.optimize import minimize
    eq53 = {}
    for nm, ds, grp in [("y3", ds_Y, {"y3":0}), ("CTy3_1NP", ds_all, {"C":0,"T":0,"y3":0})]:
        fm = fc.FastModel(ds, th, scale_mode="dyn", scale_fac=1.0)
        fm.cA3_lo = fm.cA3_lo + 2.0 * fc.BETA0 * fc.SIGMA1 * fm.lx_lo
        fm.cA3_hi = fm.cA3_hi + 2.0 * fc.BETA0 * fc.SIGMA1 * fm.lx_hi
        def fn(x):
            if x[0] < 0.08 or x[0] > 0.16 or x[1] < -1.0 or x[1] > 2.5: return 1e12
            r = fm.y - fm.predict(x[0], np.full(fm.n, x[1]))
            return float(r @ (fm.Vinv @ r))
        opt = minimize(fn, [0.115, 0.5], method="Nelder-Mead", options={"xatol":1e-5, "fatol":1e-4})
        dof = ds["n"] - 2
        eq53[nm] = {"as_bug": float(opt.x[0]), "a0_bug": float(opt.x[1]), "chi2_bug": float(opt.fun),
                    "chi2_dof_bug": float(opt.fun / dof), "chi2_dof_fixed": res["primary"][nm]["chi2_dof"]}
        print(f"  {nm:10s}: bug chi2/dof={opt.fun:.2f}/{dof} ({opt.fun/dof:.3f}) -> fixed ({res['primary'][nm]['chi2_dof']:.3f})")
    add["eq53_bug_minimized"] = eq53

    # 6. 30-rep per-observable Weinzierl MC error breakdown
    print("=== 5. 30-rep per-observable Weinzierl MC breakdown ===")
    mc_bd = {}
    for obs_tag in ("C", "T", "y3", "ALL"):
        rng = np.random.default_rng(2026)
        v1, v2 = [], []
        for _ in range(30):
            wz = json.loads(json.dumps(weinz))
            for k in ("T", "C", "y3"):
                if obs_tag in (k, "ALL"):
                    for row in wz[k]["rows"]:
                        row["xA"] += float(rng.normal(0, row["xA_err"]))
                        row["xB"] += float(rng.normal(0, row["xB_err"]))
                        row["xC"] += float(rng.normal(0, row["xC_err"]))
            thr = fc.TheoryTable(wz, zeta)
            r1 = fc.run_fit(ds_all, thr, {"C":0,"T":0,"y3":0})
            r2 = fc.run_fit(ds_all, thr, {"C":0,"T":0,"y3":1}, init_x=[r1["alpha_s"], r1["alpha0"][0], r1["alpha0"][0]])
            v1.append(r1["alpha_s"]); v2.append(r2["alpha_s"])
        mc_bd[obs_tag] = {"n_rep": 30, "1NP_std": float(np.std(v1)), "2NP_std": float(np.std(v2)),
                          "1NP_min": float(np.min(v1)), "1NP_max": float(np.max(v1))}
        print(f"  MC {obs_tag:3s}: 1NP std={np.std(v1):.6f}, 2NP std={np.std(v2):.6f}")
    add["weinzierl_mc_breakdown_30rep"] = mc_bd

    # 7. Superfine zeta convergence check at probe points (180, 12, 96, 48)
    print("=== 6. Superfine zeta convergence check ===")
    _, _, zt_s, _ = czs.slice_thrust(np.array([0.105, 0.205, 0.295]), 180, 12.0, 96, 48, 0.01, False)
    _, _, zc_s, _ = czs.slice_C(np.array([0.255, 0.455, 0.595]), 180, 12.0, 96, 48, 0.01, False)
    _, _, zy_s, _ = czs.slice_y3(np.array([-3.125, -2.125, -1.625, -1.375, -1.125]), 90, 10.0, 64, 32, 0.01, False)
    sf = {
        "name": "superfine", "n_pts_TC": 180, "eta_max_TC": 12.0, "n_eta_TC": 96, "n_phi_TC": 48,
        "n_pts_y3": 90, "eta_max_y3": 10.0, "n_eta_y3": 64, "n_phi_y3": 32,
        "zT_0.105": float(zt_s[0]), "zT_0.205": float(zt_s[1]), "zT_0.295": float(zt_s[2]),
        "zC_0.255": float(zc_s[0]), "zC_0.455": float(zc_s[1]), "zC_0.595": float(zc_s[2]),
        "zY_-3.125": float(zy_s[0]), "zY_-2.125": float(zy_s[1]), "zY_-1.625": float(zy_s[2]),
        "zY_-1.375": float(zy_s[3]), "zY_-1.125": float(zy_s[4]),
    }
    print("  superfine:", {k: round(v, 5) for k, v in sf.items() if isinstance(v, float) and k.startswith("z")})
    add["zeta_superfine"] = sf

    (data_dir / "audit_addenda.json").write_text(json.dumps(add, indent=2))

    # 8. Fine contour grids subtracted against TRUE fitted chi2_min!
    print("=== 7. Fine contour grids & refreshed figures ===")
    dyn_as = np.linspace(0.1085, 0.1185, 101)
    dyn_a0 = np.linspace(-0.08, 0.82, 91)
    q2_as = np.linspace(0.1125, 0.1250, 101)
    q2_a0 = np.linspace(0.32, 0.62, 61)

    def eval_grid(ds, as_g, a0_g, sm, sf):
        fm = fc.FastModel(ds, th, scale_mode=sm, scale_fac=sf)
        Z = np.zeros((len(as_g), len(a0_g)))
        for ia, av in enumerate(as_g):
            for ib, bv in enumerate(a0_g):
                r = fm.y - fm.predict(float(av), np.full(fm.n, float(bv)))
                Z[ia, ib] = float(r @ (fm.Vinv @ r))
        return Z

    grids = {
        "dyn_mu0": {"as_grid": dyn_as.tolist(), "a0_grid": dyn_a0.tolist()},
        "fixed_Q_half": {"as_grid": q2_as.tolist(), "a0_grid": q2_a0.tolist()},
    }
    for nm, ds in [("C", ds_C), ("T", ds_T), ("y3", ds_Y), ("CTy3_1NP", ds_all)]:
        Zd = eval_grid(ds, dyn_as, dyn_a0, "dyn", 1.0)
        Zq = eval_grid(ds, q2_as, q2_a0, "fixed", 0.5)
        grids["dyn_mu0"][nm] = Zd.tolist()
        grids["fixed_Q_half"][nm] = Zq.tolist()
        print(f"  {nm:8s} grid offset vs true min: dyn={np.min(Zd)-res['primary'][nm]['chi2']:+.4f}, Q/2={np.min(Zq)-res['scale_var']['fixed_Q_x0.5'][nm]['chi2']:+.4f}")
    (data_dir / "contour_grids_fine.json").write_text(json.dumps(grids))

    # Plot 1: fig_alpha0_scale_crossing.png (extend panel c ylim down to 0.02!)
    scan = cscan["scan"]
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    xs = np.array([s["xR"] for s in scan])
    dyn_pts = [
        (r"$\mu_0/2$", 0.068, res["scale_var"]["mu0_x0.5"]),
        (r"$\mu_0$",   0.136, res["primary"]),
        (r"$2\mu_0$",  0.272, res["scale_var"]["mu0_x2.0"]),
    ]

    ax = axes[0]
    ax.errorbar(xs, [s["a0_CT"] for s in scan], yerr=[s["a0_CT_err"] for s in scan],
                fmt="-o", color="#1f77b4", lw=2, ms=4.5, label=r"Fixed $\mu_R$: $\alpha_0^{CT}$ (2-NP)")
    ax.errorbar(xs, [s["a0_y3"] for s in scan], yerr=[s["a0_y3_err"] for s in scan],
                fmt="-s", color="#d62728", lw=2, ms=4.5, label=r"Fixed $\mu_R$: $\alpha_0^{y_3}$ (2-NP)")
    ax.plot(xs, [s["a0_C"] for s in scan], ":", color="#2ca02c", lw=1.4, label=r"$\alpha_0^C$ (3-NP)")
    ax.plot(xs, [s["a0_T"] for s in scan], "--", color="#9467bd", lw=1.4, label=r"$\alpha_0^T$ (3-NP)")
    for lbl, x_eff, blk in dyn_pts:
        ax.plot(x_eff, blk["CTy3_2NP_CT_y3"]["alpha0"][0], "^", color="#1f77b4", ms=8, mec="k", mew=0.6)
        ax.plot(x_eff, blk["CTy3_2NP_CT_y3"]["alpha0"][1], "v", color="#d62728", ms=8, mec="k", mew=0.6)
        ax.annotate(lbl, (x_eff, blk["CTy3_2NP_CT_y3"]["alpha0"][1] - 0.095), ha="center", fontsize=7.5, color="#555555")
    ax.axvline(0.34, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax.text(0.36, 0.88, r"$x_R^* \approx 0.34$", fontsize=8.5, color="#444444")
    ax.set_xscale("log"); ax.set_xticks([0.1, 0.2, 0.35, 0.5, 1.0, 2.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlim(0.055, 2.2); ax.set_ylim(-0.20, 1.00)
    ax.set_xlabel(r"$x_R = \mu_R / Q$ (triangles: dyn $\mu_R$ at $\langle \mu_R/Q\rangle_{y_3}$)")
    ax.set_ylabel(r"Fitted $\alpha_0(2\;\mathrm{GeV})$")
    ax.set_title(r"(a) $\alpha_0^{CT}$ vs $\alpha_0^{y_3}$ Crossing")
    ax.legend(fontsize=7.8, loc="lower right")

    ax = axes[1]
    ax.plot(xs, [s["as_1NP"] for s in scan], "-o", color="#444444", lw=2, ms=4.5, label="Fixed: 1-NP")
    ax.plot(xs, [s["as_2NP"] for s in scan], "-s", color="#d62728", lw=2, ms=4.5, label="Fixed: 2-NP {CT,$y_3$}")
    ax.plot(xs, [s["as_3NP"] for s in scan], "--^", color="#2ca02c", lw=1.5, ms=4, label="Fixed: 3-NP {C,T,$y_3$}")
    ax.axhspan(0.1180 - 0.0009, 0.1180 + 0.0009, color="gold", alpha=0.22, label=r"PDG avg $0.1180\pm0.0009$")
    for lbl, x_eff, blk in dyn_pts:
        ax.plot(x_eff, blk["CTy3_1NP"]["alpha_s"], "o", color="#444444", ms=7, mec="k", mew=0.6)
        ax.plot(x_eff, blk["CTy3_2NP_CT_y3"]["alpha_s"], "v", color="#d62728", ms=7.5, mec="k", mew=0.6)
    ax.axvline(0.34, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax.set_xscale("log"); ax.set_xticks([0.1, 0.2, 0.35, 0.5, 1.0, 2.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlim(0.055, 2.2); ax.set_ylim(0.108, 0.128)
    ax.set_xlabel(r"$x_R = \mu_R / Q$")
    ax.set_ylabel(r"$\alpha_s(M_Z)$")
    ax.set_title(r"(b) $\alpha_s(M_Z)$ Shift & Scale Slope")
    ax.legend(fontsize=7.8, loc="upper left")

    ax = axes[2]
    ax.plot(xs, [s["dchi2_12"] for s in scan], "-s", color="#d62728", lw=2, ms=4.5, label=r"$\Delta\chi^2$ (1-NP $\to$ 2-NP)")
    ax.plot(xs, [s["dchi2_23"] for s in scan], "-^", color="#2ca02c", lw=2, ms=4.5, label=r"$\Delta\chi^2$ (2-NP $\to$ 3-NP)")
    for lbl, x_eff, blk in dyn_pts:
        dc12 = blk["CTy3_1NP"]["chi2"] - blk["CTy3_2NP_CT_y3"]["chi2"]
        dc23 = blk["CTy3_2NP_CT_y3"]["chi2"] - blk["CTy3_3NP"]["chi2"]
        ax.plot(x_eff, dc12, "v", color="#d62728", ms=7.5, mec="k", mew=0.6)
        ax.plot(x_eff, dc23, "^", color="#2ca02c", ms=7, mec="k", mew=0.6)
    ax.axhline(9.0, color="gray", ls=":", lw=1.0, label=r"$3\sigma$ ($\Delta\chi^2=9$)")
    ax.set_yscale("log"); ax.set_xscale("log")
    ax.set_xticks([0.1, 0.2, 0.35, 0.5, 1.0, 2.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlim(0.055, 2.2); ax.set_ylim(0.02, 600)
    ax.set_xlabel(r"$x_R = \mu_R / Q$")
    ax.set_ylabel(r"$\Delta\chi^2$ (Wilks LR, $\Delta\mathrm{dof}=1$)")
    ax.set_title(r"(c) Universality Rejection Strength")
    ax.legend(fontsize=7.8, loc="lower right")
    fig.tight_layout()
    fig.savefig(out_dir / "fig_alpha0_scale_crossing.png", dpi=160)
    plt.close(fig)

    # Plot 2: fig_contours_cty3.png (fine grids minus TRUE fitted chi2_min!)
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.7), sharey=True)
    styles = [
        ("C", "#1f77b4", "C-parameter"),
        ("T", "#2ca02c", r"Thrust $\tau=1-T$"),
        ("y3", "#d62728", r"Durham $y_3$"),
        ("CTy3_1NP", "#111111", r"CTy3 (1-NP)"),
    ]
    for ax, key, title in [
        (axes[0], "dyn_mu0", r"Dynamical scale $\mu_R = \mu_0 = \langle k_t \rangle(v)$"),
        (axes[1], "fixed_Q_half", r"Fixed scale $\mu_R = Q/2$"),
    ]:
        blk = grids[key]
        ag = np.array(blk["as_grid"]); bg = np.array(blk["a0_grid"])
        handles = []
        for nm, col, lbl in styles:
            fit_src = res["primary"][nm] if key == "dyn_mu0" else res["scale_var"]["fixed_Q_x0.5"][nm]
            dZ = np.array(blk[nm]) - fit_src["chi2"]
            ax.contour(ag, bg, dZ.T, levels=[1.0], colors=[col], linewidths=1.8)
            ax.contour(ag, bg, dZ.T, levels=[4.0], colors=[col], linewidths=1.0, linestyles="--")
            ax.plot(fit_src["alpha_s"], fit_src["alpha0"][0], "o", color=col, ms=3.5)
            handles.append(plt.Line2D([0], [0], color=col, lw=1.8, label=lbl))
        src2 = res["primary"]["CTy3_2NP_CT_y3"] if key == "dyn_mu0" else res["scale_var"]["fixed_Q_x0.5"]["CTy3_2NP_CT_y3"]
        ax.axvline(src2["alpha_s"], color="#d62728", ls=":", lw=1.4, alpha=0.85)
        handles.append(plt.Line2D([0], [0], color="#d62728", ls=":", lw=1.4, label=rf"2-NP $\alpha_s={src2['alpha_s']:.4f}$"))
        ax.set_xlim(0.1085, 0.1248)
        ax.set_ylim(-0.08, 0.80)
        ax.set_xlabel(r"$\alpha_s(M_Z)$")
        ax.set_title(title)
        ax.legend(handles=handles, fontsize=8.3, loc="lower right" if key == "dyn_mu0" else "lower left")
    axes[0].set_ylabel(r"$\alpha_0(2\;\mathrm{GeV})$")
    fig.suptitle(r"Single-Observable vs Combined $\Delta\chi^2 = 1$ (solid), $4$ (dashed) Contours (true $\chi^2_{\min}$, 853 bins, std scheme)", fontsize=10.8)
    fig.tight_layout()
    fig.savefig(out_dir / "fig_contours_cty3.png", dpi=160)
    plt.close(fig)
    print(f"DONE in {time.time()-t0:.1f}s -> audit_addenda.json, contour_grids_fine.json, refreshed PNGs")


if __name__ == "__main__":
    main()
