#!/usr/bin/env python3
"""Analyze PC-015375 simulation outputs, print summary tables & scaling fits,
and generate publication-quality figures under figures/.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")
os.makedirs(FIGS, exist_ok=True)


def load(name):
    return json.load(open(os.path.join(DATA, name)))


def ols_with_se(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    if n < 3:
        slope, intercept = np.polyfit(x, y, 1)
        return dict(slope=float(slope), se=None, intercept=float(intercept), r2=None, n=n)
    xm, ym = x.mean(), y.mean()
    sxx = np.sum((x - xm) ** 2)
    slope = np.sum((x - xm) * (y - ym)) / sxx
    intercept = ym - slope * xm
    resid = y - (slope * x + intercept)
    s2 = np.sum(resid ** 2) / (n - 2)
    se = np.sqrt(s2 / sxx)
    sst = np.sum((y - ym) ** 2)
    r2 = 1.0 - np.sum(resid ** 2) / sst if sst > 0 else 1.0
    return dict(slope=float(slope), se=float(se), intercept=float(intercept), r2=float(r2), n=n)


def interp_crossing(xs, ys, eps):
    """Linearly interpolate first L where ys crosses above eps (returns None if never)."""
    for i, y in enumerate(ys):
        if y > eps:
            if i == 0:
                return float(xs[0])
            y0, y1 = ys[i - 1], y
            if y1 > y0:
                return float(xs[i - 1] + (eps - y0) / (y1 - y0) * (xs[i] - xs[i - 1]))
            return float(xs[i])
    return None


def main():
    chaos = load("chaos_checks.json")
    haar = load("haar_and_weingarten.json")
    xxz = load("xxz_scaling.json")
    ctrl = load("xxz_controls.json")
    ising = load("ising_scaling.json")
    dw_lt_path = os.path.join(DATA, "dw_longtime_16_18.json")
    dw_lt = json.load(open(dw_lt_path)) if os.path.exists(dw_lt_path) else {}
    rc_path = os.path.join(DATA, "revision_checks.json")
    rc = json.load(open(rc_path)) if os.path.exists(rc_path) else None

    print("=== 1. CHAOS VERIFICATION ===")
    for k, v in chaos.items():
        print(f"  {k:32s}: dim={v['dim']:4d}, <r>={v['r_bulk']:.4f}")

    print("\n=== 2. CHEBYSHEV vs ED (N=12, dt=20.0, DW) ===")
    print(" ", xxz["cheb_vs_ed_N12_dt20"])

    print("\n=== 3. q_null CONVERGENCE (XXZ N=12, dt=5.0, DW) ===")
    qconv = xxz["sizes"]["12"]["q_null_conv_DW_dt5"]
    for qk, arr in qconv.items():
        print(f"  q_null={qk}: " + " ".join(f"{v:.5f}" for v in arr))

    print("\n=== 4. NNN-XXZ(0.8, 0.5) THERMALIZATION & RECOHERENCE TABLE (eps=0.30, kinematic flags) ===")
    print("  N   D     D_eff   E_mean   t_1/e  t_0.1  t_S09 | dt   L_all t_all  t/t_01  flags         | L_t90 t_t90 | L_0L  t_0L   | inh_a inh_90")
    for Ns in sorted(xxz["sizes"].keys(), key=int):
        ent = xxz["sizes"][Ns]
        N, D = ent["N"], ent["D"]
        for sname in ["DW", "MidE", "Haar+"]:
            se = ent["states"][sname]
            th = se["therm"]
            de = f"{th['D_eff']:6.1f}" if th["D_eff"] is not None else "   n/a"
            t1e = dw_lt[Ns]["t_1e_vs_05"] if (sname == "DW" and Ns in dw_lt) else th["t_1e_first"]
            t01 = dw_lt[Ns]["t_01_vs_05"] if (sname == "DW" and Ns in dw_lt) else th["t_01_first"]
            tS = th.get("t_S_09")
            for dt in ["1.0", "2.0", "5.0", "10.0", "20.0"]:
                if dt not in se["by_dt"] and dt not in se["extreme"]:
                    continue
                L_all = se["by_dt"][dt]["cross_all"]["0.3"] if dt in se["by_dt"] else None
                L_t90 = se["by_dt"][dt]["cross_90"]["0.3"] if dt in se["by_dt"] else None
                t_all = L_all * float(dt) if L_all else None
                t_t90 = L_t90 * float(dt) if L_t90 else None
                rat = f"{t_all/t01:5.2f}" if (t_all and t01 and t01 > 0) else "  n/a"
                flags = []
                if L_all == 2:
                    flags.append("L=2")
                if t01 is not None and 2.0 * float(dt) >= t01:
                    if t_all is None or t_all >= t01:
                        flags.append("2dt>=t01")
                fstr = ",".join(flags) if flags else "dyn"
                L_0L = se["extreme"][dt]["cross_0"]["0.3"] if dt in se["extreme"] else None
                t_0L = L_0L * float(dt) if L_0L else None
                ia = se["inhom"][dt]["cross_all"]["0.3"] if dt in se["inhom"] else None
                i9 = se["inhom"][dt]["cross_90"]["0.3"] if dt in se["inhom"] else None
                print(f" {N:2d} {D:5d} {de} {th['E_mean']:6.2f}  {str(t1e):>5s}  {str(t01):>5s}  {str(tS):>5s} | "
                      f"{float(dt):4.1f}  {str(L_all):>4s}  {str(t_all):>5s}  {rat}  {fstr:13s} | {str(L_t90):>4s}  {str(t_t90):>5s} | "
                      f"{str(L_0L):>4s}  {str(t_0L):>5s} | {str(ia):>4s}  {str(i9):>4s}  [{sname}]")

    print("\n=== 5. NNN-XXZ(0.8, 0.5) BRANCH COUNT SATURATION (S_0.3(L) & B_greedy_0.3(L)) ===")
    for Ns in ["8", "10", "12", "14", "16"]:
        ent = xxz["sizes"][Ns]
        for sname in ["DW", "MidE"]:
            if "5.0" not in ent["states"][sname]["by_dt"]:
                continue
            rows = ent["states"][sname]["by_dt"]["5.0"]["rows"]
            s_seq = [r["strict"]["0.3"] for r in rows]
            n_seq = [r["n_hist"] for r in rows]
            pk_i = int(np.argmax(s_seq))
            g_seq = [r["greedy"]["0.3"] if r["greedy"] is not None else None for r in rows]
            print(f"  N={Ns:2s} {sname:4s} dt=5.0 S_0.3: {s_seq} (peak at L={rows[pk_i]['L']}, frac_end={s_seq[-1]/n_seq[-1]:.3f})")
            if any(x is not None for x in g_seq):
                print(f"             B_gr_0.3: {g_seq}")

    print("\n=== 6. NNN-XXZ(0.8, 0.5) T_0 SPECTRAL OUTLIERS ===")
    for Ns in ["6", "8", "10", "12", "14"]:
        for dt in ["5.0", "20.0"]:
            tm = xxz["sizes"][Ns]["T0_modes"][dt]
            print(f"  N={Ns:2s} dt={float(dt):4.1f}: top3|lam|={np.round(tm['top5_abs_lam'][:3],4)} "
                  f"E_top={tm['E_top']:5.2f} (Emax={xxz['sizes'][Ns]['E_max']:4.2f}) "
                  f"obs_top={tm['obs_top']:.2f} 1/IPR={tm['inv_IPR_top']:.1f} "
                  f"P(T0^k)={ {k: round(v,3) for k,v in tm['P_T0k'].items()} }")

    print("\n=== 7. NNN-XXZ(0.8, 0.5) HAAR+ 5-SEED FLUCTUATIONS (dt=5.0, 20.0) ===")
    for Ns in ["8", "10", "12"]:
        for dt in ["5.0", "20.0"]:
            he = xxz["sizes"][Ns]["haar_5seed"][dt]
            print(f"  N={Ns:2s} dt={float(dt):4.1f}: L_cross(0.3)={he['cross_all_seeds']['0.3']} "
                  f"mean_gmax(L=last)={he['mean_gmax'][-1]:.4f}±{he['std_gmax'][-1]:.4f}")

    print("\n=== 8. SCALING FITS OF L_0^L(eps=0.3) & L_end(eps=0.3) vs N AND vs sqrt(D) ===")
    for dt in ["5.0", "20.0"]:
        for sname in ["DW", "MidE", "Haar+"]:
            Ns, sqDs, Ls = [], [], []
            for nk in sorted(xxz["sizes"].keys(), key=int):
                ent = xxz["sizes"][nk]
                if dt in ent["states"][sname]["extreme"]:
                    c = ent["states"][sname]["extreme"][dt]["cross_0"]["0.3"]
                    if c is not None:
                        Ns.append(ent["N"])
                        sqDs.append(np.sqrt(ent["D"]))
                        Ls.append(c)
            if len(Ns) >= 3:
                f_lin = ols_with_se(Ns, Ls)
                f_log = ols_with_se(Ns, np.log(Ls))
                f_sqd = ols_with_se(sqDs, Ls)
                print(f"  L_0L(0.3) XXZ dt={float(dt):4.1f} {sname:5s}: N={Ns} L={Ls} | "
                      f"lin(N): slope={f_lin['slope']:.2f}±{f_lin['se']:.2f} R2={f_lin['r2']:.3f} | "
                      f"exp(N): rate={f_log['slope']:.3f}±{f_log['se']:.3f} R2={f_log['r2']:.3f} (vs s/2~0.347) | "
                      f"lin(sqrtD): R2={f_sqd['r2']:.3f}")

    # Linear vs sqrt(D) fit for MidE & Haar+ exact interpolated L_end(eps=0.20, dt=20.0)
    print("\n  Interpolated fine-history L_end(eps=0.20, dt=20.0) vs sqrt(D):")
    for sname in ["MidE", "Haar+"]:
        Ns, sqDs, Ls = [], [], []
        for nk in sorted(xxz["sizes"].keys(), key=int):
            ent = xxz["sizes"][nk]
            if "20.0" in ent["states"][sname]["by_dt"]:
                rows = ent["states"][sname]["by_dt"]["20.0"]["rows"]
                lc = interp_crossing([r["L"] for r in rows], [r["gmax_all"] for r in rows], 0.20)
                if lc is not None:
                    Ns.append(ent["N"]); sqDs.append(np.sqrt(ent["D"])); Ls.append(lc)
        if len(Ns) >= 3:
            f_lin = ols_with_se(Ns, Ls)
            f_sqd = ols_with_se(sqDs, Ls)
            print(f"  Fine L_end(0.20) dt=20 {sname:5s}: N={Ns} L={[round(float(x),2) for x in Ls]} "
                  f"L/sqrtD={[round(float(l/s),3) for l,s in zip(Ls,sqDs)]} (Haar pred={0.2/np.sqrt(np.log(2)):.3f}) | "
                  f"R2(N)={f_lin['r2']:.3f}, R2(sqrtD)={f_sqd['r2']:.3f}")

    print("\n=== 9. ZERO^L IN BORN-TYPICAL T_0.90 CHECK ===")
    for Ns in ["10", "12", "14", "16"]:
        ent = xxz["sizes"][Ns]
        for sname in ["DW", "MidE", "Haar+"]:
            for dt in ["5.0", "20.0"]:
                if dt in ent["states"][sname]["by_dt"]:
                    last = ent["states"][sname]["by_dt"][dt]["rows"][-1]
                    print(f"  N={Ns:2s} {sname:5s} dt={float(dt):4.1f} L={last['L']}: "
                          f"w_0L={last['w_0L']:.2e} w_thresh90={last['typ']['0.9']['w_thresh']:.2e} "
                          f"in_T90={last['zeroL_in_typ90']} ov_0L={last['ov_0L_pair']:.3f} gmax={last['gmax_all']:.3f}")

    print("\n=== 10. CONTROLS: XXZ(1.5,0.5), INTEGRABLE(1.5,0.0), BIASED, BULK, 3-WAY ===")
    for lab in ["chaotic_1.5_0.5", "integrable_1.5_0.0"]:
        print(f"  [{lab}]")
        for Ns, ent in sorted(ctrl[lab].items(), key=lambda kv: int(kv[0])):
            dw = ent["states"]["DW"]
            h = ent["states"]["Haar+"]
            print(f"    N={Ns:2s} (D={ent['D']:4d}): DW t_01={dw['therm']['t_01_first']} "
                  f"L_all(dt=5)={dw['by_dt']['5.0']['cross_all']['0.3']} L_0L(20)={dw['extreme']['20.0']['cross_0']['0.3']} | "
                  f"Haar+ t_01={h['therm']['t_01_first']} L_all(20)={h['by_dt']['20.0']['cross_all']['0.3']} "
                  f"L_0L(20)={h['extreme']['20.0']['cross_0']['0.3']} | top|lam(T0,20)|={ent['T0_20']['top5_abs_lam'][0]:.4f}")

    print("  [biased Imbal > 1]")
    for Ns, ent in sorted(ctrl["biased_imbal_gt1"].items(), key=lambda kv: int(kv[0])):
        for dt in ["5.0", "20.0"]:
            b = ent["by_dt"][dt]
            print(f"    N={Ns:2s} p0={ent['p0_eq']:.3f} dt={dt}: cross_all(0.3)={b['cross_all']['0.3']} "
                  f"cross_90(0.3)={b['cross_90']['0.3']} cross_50(0.3)={b['cross_50']['0.3']} "
                  f"last(all={b['rows_summary'][-1]['gmax_all']:.3f}, 90={b['rows_summary'][-1]['gmax_90']:.3f}, "
                  f"50={b['rows_summary'][-1]['gmax_50']:.3f}, best_x={b['rows_summary'][-1]['best_x']})")
            if Ns in ctrl["biased_imbal_gt1"] and dt in ent["inhom"]:
                inh = ent["inhom"][dt]
                print(f"       inhom: cross_all(0.3)={inh['cross_all']['0.3']} cross_90(0.3)={inh['cross_90']['0.3']}")

    print("  [bulk microcanonical T0 outliers]")
    for Ns, ent in sorted(ctrl["bulk_microcanonical"].items(), key=lambda kv: int(kv[0])):
        for fn in ["BULK_50", "BULK_30"]:
            for dt in ["5.0", "20.0"]:
                d = ent[fn][dt]
                print(f"    N={Ns:2s} {fn} dt={float(dt):4.1f} (D0s={d['D0s']:3d}): "
                      f"top3|lam|={np.round(d['top5_abs_lam'][:3],4)} P(T0^30)={d['P_T0k']['30']:.3f}")

    print("  [3-way coarse graining]")
    for Ns, ent in sorted(ctrl["three_way_coarse_graining"].items(), key=lambda kv: int(kv[0])):
        for sname in ["DW", "Haar"]:
            for dt in ["5.0", "20.0"]:
                gms = [round(r["gmax_all"], 3) for r in ent["by_state"][sname][dt]]
                print(f"    N={Ns:2s} {sname:4s} dt={float(dt):4.1f} ranks={ent['ranks']}: gmax(L=1..6)={gms}")

    print("\n=== 11. TILTED-FIELD ISING OBC (hz0=0.15) SUMMARY (eps=0.30) ===")
    for proj in ["halfE", "halfZ", "site0"]:
        print(f"  [{proj}]")
        for Ns, ent in sorted(ising["projectors"][proj].items(), key=lambda kv: int(kv[0])):
            for sname in ["DW", "Neel", "Haar+"]:
                if sname not in ent["states"]:
                    continue
                se = ent["states"][sname]
                th = se["therm"]
                parts = []
                for dt in ["1.0", "2.0", "5.0", "20.0"]:
                    if dt in se["by_dt"]:
                        la = se["by_dt"][dt]["cross_all"]["0.3"]
                        gm = se["by_dt"][dt]["gmax_all"][-1]
                        parts.append(f"dt{dt}:L={la}(end={gm:.2f})")
                ex_str = ""
                if "20.0" in se["extreme"]:
                    ex_str = f" L0L(20)={se['extreme']['20.0']['cross_0']['0.3']}"
                elif "5.0" in se["extreme"]:
                    ex_str = f" L0L(5)={se['extreme']['5.0']['cross_0']['0.3']}"
                print(f"    N={Ns:2s} {sname:5s} t1/e={str(th['t_1e_first']):>5s} t01={str(th['t_01_first']):>5s} | "
                      + " ".join(parts) + ex_str)
            if "T0_modes" in ent:
                tm = ent["T0_modes"]["10.0"]
                print(f"      T0(dt=10): top3|lam|={np.round(tm['top5_abs_lam'][:3],4)} P(T0^30)={tm['P_T0k']['30']:.3f}")

    if rc is not None:
        print("\n=== 12. REVISION DIAGNOSTICS: KINEMATIC FLOOR AUDIT, SMALL-dt LIMIT, DYNAMICALLY DECIDED CASES ===")
        au = rc["audit_stored_data"]["xxz"]["all_stored_finite"]
        print(f"  Stored XXZ (N=6..16, all dt, finite, eps=0.3): before={au['before_L2']}/{au['before_total']} (L=2), "
              f"at_or_after={au['at_or_after_2dt_ge_t01']}/{au['at_or_after_total']} (2dt>=t01)")
        au_c = rc["audit_stored_data"]["xxz"]["all_stored_incl_censored"]
        print(f"  Stored XXZ (incl. censored >Lmax):            before={au_c['before_L2']}/{au_c['before_total']} (L=2), "
              f"at_or_after={au_c['at_or_after_2dt_ge_t01']}/{au_c['at_or_after_total']} (2dt>=t01)")
        print("  N=14 DW small-dt G_max(L=2):")
        for r in rc["xxz_N14_DW_small_dt_L2"]:
            rat_w = r["wx"] / r["wy"] if r["wy"] > 0 else float("inf")
            print(f"    dt={r['dt']:4.2f}: gmax(L=2)={r['gmax_L2']:.6f} pair=({r['best_x']},{r['best_y']}) "
                  f"wx={r['wx']:.2e} wy={r['wy']:.2e} wx/wy={rat_w:.1f}")
        print("  N=14 DW dt=1.0 T_0.90(L) counts:")
        for r in rc["xxz_N14_DW_dt1_typ90"]:
            print(f"    L={r['L']}: k90={r['k90']} (end0={r['n_end0']}, end1={r['n_end1']}) cumw={r['cum_weight']:.4f} gmax_90={r['gmax_90']:.4f}")
        # Also print exact-ED halfE audit count (N=6..12) alongside stored [20,40] proxy count
        he_b_tot = he_b_l2 = he_a_tot = he_a_for = he_dyn = 0
        for Ns_e in ["6", "8", "10", "12"]:
            for sn_e in ["DW", "Neel", "Haar+"]:
                if Ns_e == "12":
                    t01_e = rc["ising_halfE_details"]["sizes"]["12"][sn_e]["therm_exact_ed"]["t_01_first"]
                else:
                    t01_e = ising["projectors"]["halfE"][Ns_e]["states"][sn_e]["therm"]["t_01_first"]
                for dts_e in ["1.0", "2.0", "5.0", "20.0"]:
                    dt_e = float(dts_e)
                    bd_e = ising["projectors"]["halfE"][Ns_e]["states"][sn_e]["by_dt"][dts_e]
                    la_e = bd_e["cross_all"]["0.3"]
                    lmax_e = len(bd_e["gmax_all"])
                    if la_e is not None:
                        if la_e * dt_e < t01_e:
                            he_b_tot += 1
                            if la_e == 2: he_b_l2 += 1
                            else: he_dyn += 1
                        else:
                            he_a_tot += 1
                            if 2.0 * dt_e >= t01_e: he_a_for += 1
                            elif la_e >= 3: he_dyn += 1
                    elif (lmax_e + 1) * dt_e >= t01_e:
                        he_a_tot += 1
                        if 2.0 * dt_e >= t01_e: he_a_for += 1
                        else: he_dyn += 1
        he_st = rc["audit_stored_data"]["ising"]["halfE"]
        print(f"  Stored Ising halfE (N=6..12, 48 entries, eps=0.3):")
        print(f"    exact N=12 ED: before={he_b_l2}/{he_b_tot} (L=2), at_or_after={he_a_for}/{he_a_tot} (2dt>=t01), dyn={he_dyn}/48")
        print(f"    stored [20,40]: before={he_st['before_L2']}/{he_st['before_total']} (L=2), "
              f"at_or_after={he_st['at_or_after_2dt_ge_t01']}/{he_st['at_or_after_total']} (2dt>=t01), dyn={len(he_st['dynamically_decided'])}/48")
        print("  Ising halfE N=12 exact ED thermalization:")
        for sname in ["DW", "Neel", "Haar+"]:
            te = rc["ising_halfE_details"]["sizes"]["12"][sname]["therm_exact_ed"]
            print(f"    N=12 {sname:5s}: p0={te['p0']:.4f} p_diag={te['p_diag_exact']:.4f} D_eff={te['D_eff']:.1f} t1e={te['t_1e_first']} t01={te['t_01_first']}")
        if "14" in rc["ising_halfE_details"]["sizes"]:
            print("  Ising halfE N=14 Chebyshev (tmax=200) thermalization:")
            for sname in ["DW", "Haar+"]:
                te = rc["ising_halfE_details"]["sizes"]["14"][sname]["therm_cheb_200"]
                print(f"    N=14 {sname:5s}: p0={te['p0']:.4f} p_diag[100:200]={te['p_diag_100_200']:.4f} std={te['std_100_200']:.4f} t1e={te['t_1e_first']} t01={te['t_01_first']}")
        print("  Ising halfE N=12 DW eps-sensitivity (dt=1, 2, 5; exact ED t1e=7.0, t01=12.75):")
        for dts_s in ["1.0", "2.0", "5.0"]:
            d_eps = rc["ising_halfE_details"]["sizes"]["12"]["DW"]["by_dt"][dts_s]
            ga_s, g9_s = d_eps["gmax_all"], d_eps["gmax_90"]
            dt_f = float(dts_s)
            pts_a = [f"{e}:{next((i+1 for i,v in enumerate(ga_s) if v>e), None)*dt_f if any(v>e for v in ga_s) else None}" for e in [0.20, 0.25, 0.30, 0.35]]
            pts_9 = [f"{e}:{next((i+1 for i,v in enumerate(g9_s) if v>e), None)*dt_f if any(v>e for v in g9_s) else None}" for e in [0.20, 0.25, 0.30, 0.35]]
            print(f"    dt={dt_f:3.1f} t_all: {', '.join(pts_a)} | t_90: {', '.join(pts_9)}")

    # ------------------------------------------------------------------
    # Generate Figures
    # ------------------------------------------------------------------
    make_figures(haar, xxz, ctrl, ising, rc=rc)
    print(f"[Figures saved under {FIGS}]")


def make_figures(haar, xxz, ctrl, ising, rc=None):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Exact Weingarten purity & fixed-Haar G_max vs Rayleigh union bound
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    ax = axes[0]
    for key, lbl, col in [("D40_r20", "D=40, p=0.5", "tab:blue"),
                          ("D80_r40", "D=80, p=0.5", "tab:orange"),
                          ("D80_r24", "D=80, p=0.3", "tab:green"),
                          ("D160_r80", "D=160, p=0.5", "tab:red")]:
        d = haar["purity_comparison"][key]
        k = np.array(d["k"])
        ax.plot(k, d["exact_ann"], "-", color=col, label=f"{lbl} (exact)")
        ax.plot(k, d["mc_indep"], "o", color=col, ms=5)
        ax.plot(k, d["mc_fixed_U"], "s", color=col, ms=4, alpha=0.55, fillstyle="none")
    ax.set_xlabel("Suffix length $k = L - 1$")
    ax.set_ylabel("Annealed Petz purity $P(0^k)$")
    ax.set_title("(a) Weingarten formula vs. MC (dots: indep., squares: fixed $U$)")
    ax.legend(fontsize=8)

    ax = axes[1]
    for Ds, col in [("56", "tab:blue"), ("120", "tab:orange"), ("252", "tab:green"),
                    ("500", "tab:red"), ("792", "tab:purple")]:
        d = haar["fixed_haar_gmax"][Ds]
        Ls = np.arange(2, len(d["gmax_all"]) + 1)
        ax.plot(Ls, d["gmax_all"][1:], "o-", color=col, ms=4, label=f"D={Ds}")
        ax.plot(Ls, np.minimum(1.0, d["rayleigh_pred"][1:]), "--", color=col, alpha=0.6)
    ax.axhline(0.3, color="k", ls=":", lw=1, label="$\\epsilon = 0.3$")
    ax.set_xlabel("History length $L$")
    ax.set_ylabel("$G_{\\max}^{\\mathrm{all}}(L)$")
    ax.set_title("(b) Fixed Haar $U$ vs. $\\sqrt{L(L-1)\\ln 2 / D}$")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig1_weingarten_haar.png"), dpi=160)
    plt.close(fig)

    # Fig 2: NNN-XXZ(0.8, 0.5) scaling of t_end, t_0L, t_th vs N
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    # Panel (a): G_max^all(L) at dt=20.0 across N for MidE vs Haar+ vs DW (N=14,16)
    ax = axes[0]
    for Ns, col in [("8", "tab:blue"), ("10", "tab:orange"), ("12", "tab:green"),
                    ("14", "tab:red"), ("16", "tab:purple")]:
        ent = xxz["sizes"][Ns]
        if "20.0" in ent["states"]["DW"]["by_dt"]:
            r_dw = ent["states"]["DW"]["by_dt"]["20.0"]["rows"]
            r_mi = ent["states"]["MidE"]["by_dt"]["20.0"]["rows"]
            r_ha = ent["states"]["Haar+"]["by_dt"]["20.0"]["rows"]
            ax.plot([r["L"] for r in r_dw], [r["gmax_all"] for r in r_dw], "o-", color=col, ms=4, label=f"N={Ns} DW")
            ax.plot([r["L"] for r in r_mi], [r["gmax_all"] for r in r_mi], "s--", color=col, ms=3.5, alpha=0.8)
            ax.plot([r["L"] for r in r_ha], [r["gmax_all"] for r in r_ha], "^:", color=col, ms=3.5, alpha=0.6)
    ax.axhline(0.3, color="k", ls=":", lw=1)
    ax.set_xlabel("History length $L$")
    ax.set_ylabel("$G_{\\max}^{\\mathrm{all}}(L)$")
    ax.set_title("(a) XXZ $\\Delta t=20$: DW (solid), MidE (dash), Haar+ (dot)")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=7.5, ncol=2)

    # Panel (b): Extreme pair (0^L, 0^{L-1}1) overlap up to L=60 at N=14, 16, 18 (dt=20)
    ax = axes[1]
    for Ns, col in [("10", "tab:orange"), ("12", "tab:green"), ("14", "tab:red"),
                    ("16", "tab:purple"), ("18", "tab:brown")]:
        ser = xxz["sizes"][Ns]["states"]["MidE"]["extreme"]["20.0"]["series"]
        ax.plot([r["L"] for r in ser], [r["ov_0"] for r in ser], "-", color=col, lw=1.6, label=f"N={Ns} (D={xxz['sizes'][Ns]['D']})")
    ax.axhline(0.3, color="k", ls=":", lw=1)
    ax.set_xlabel("History length $L$")
    ax.set_ylabel("$|G(0^L, 0^{L-1}1)|$")
    ax.set_title("(b) XXZ MidE $\\Delta t=20$: dominant-mode recoherence")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8)

    # Panel (c): Time ordering in XXZ (eps=0.3), separating dynamically decided vs kinematic-floor cases
    ax = axes[2]
    Ns_all = sorted([int(k) for k in xxz["sizes"].keys()])
    dw_lt_path = os.path.join(DATA, "dw_longtime_16_18.json")
    dw_lt = json.load(open(dw_lt_path)) if os.path.exists(dw_lt_path) else {}
    t01_dw_x, t01_dw_y = [], []
    t1e_dw_x, t1e_dw_y = [], []
    for N in Ns_all:
        if str(N) in dw_lt:
            t1e_dw_x.append(N); t1e_dw_y.append(dw_lt[str(N)]["t_1e_vs_05"])
            if dw_lt[str(N)]["t_01_vs_05"] is not None:
                t01_dw_x.append(N); t01_dw_y.append(dw_lt[str(N)]["t_01_vs_05"])
        else:
            t01_dw_x.append(N); t01_dw_y.append(xxz["sizes"][str(N)]["states"]["DW"]["therm"]["t_01_first"])
            t1e_dw_x.append(N); t1e_dw_y.append(xxz["sizes"][str(N)]["states"]["DW"]["therm"]["t_1e_first"])
    t01_mi = [xxz["sizes"][str(N)]["states"]["MidE"]["therm"]["t_01_first"] for N in Ns_all]
    t01_ha = [xxz["sizes"][str(N)]["states"]["Haar+"]["therm"]["t_01_first"] for N in Ns_all]
    ax.plot(t01_dw_x, t01_dw_y, "k-o", lw=2, label="$t_{0.1}$ (DW, vs 0.5)")
    ax.plot(t1e_dw_x, t1e_dw_y, "k-.+", lw=1.2, alpha=0.75, label="$t_{1/e}$ (DW, vs 0.5)")
    ax.plot(Ns_all, t01_mi, "k--s", lw=1.4, label="$t_{0.1}$ (MidE)")

    # Dynamically decided DW dt=2.5 (from revision_checks.json, all L>=3 and 2*dt=5 < t_0.1)
    if rc is not None:
        xs_25, ys_25 = [], []
        for Ns_i in ["10", "12", "14", "16"]:
            ca = rc["xxz_intermediate_dt"][Ns_i]["DW"]["2.5"]["cross_all"]["0.3"]
            if ca is not None:
                xs_25.append(int(Ns_i)); ys_25.append(ca * 2.5)
        ax.plot(xs_25, ys_25, "^-", color="tab:red", ms=6, label="DW $t_{\\mathrm{end}}^{\\mathrm{all}}$ ($\\Delta t=2.5$, dyn.)")

    # DW dt=5.0: split into dynamically decided (2*dt < t_0.1: N=14,16) vs forced (2*dt >= t_0.1: N=6..12)
    xs5_dyn, ys5_dyn, xs5_kin, ys5_kin = [], [], [], []
    for N in Ns_all:
        if N == 18:
            continue
        t01_n = dw_lt[str(N)]["t_01_vs_05"] if str(N) in dw_lt else xxz["sizes"][str(N)]["states"]["DW"]["therm"]["t_01_first"]
        if N == 16 and rc is not None:
            ca = rc["xxz_intermediate_dt"]["16"]["DW"]["5.0"]["cross_all"]["0.3"]
        else:
            bd = xxz["sizes"][str(N)]["states"]["DW"]["by_dt"]
            ca = bd["5.0"]["cross_all"]["0.3"] if "5.0" in bd else None
        if ca is not None:
            if 10.0 < t01_n:
                xs5_dyn.append(N); ys5_dyn.append(ca * 5.0)
            else:
                xs5_kin.append(N); ys5_kin.append(ca * 5.0)
    if xs5_kin:
        ax.plot(xs5_kin, ys5_kin, "v--", color="tab:orange", ms=6, fillstyle="none", label="DW $\\Delta t=5$ ($2\\Delta t\\geq t_{0.1}$)")
    if xs5_dyn:
        ax.plot(xs5_dyn, ys5_dyn, "v-", color="tab:orange", ms=6, label="DW $\\Delta t=5$ (dyn., $2\\Delta t<t_{0.1}$)")

    # Dynamically decided Haar+ dt=2.0 (N=12, 14; 2*dt=4 < t_0.1)
    xs_h2, ys_h2 = [], []
    for N in [12, 14]:
        ca = xxz["sizes"][str(N)]["states"]["Haar+"]["by_dt"]["2.0"]["cross_all"]["0.3"]
        if ca is not None:
            xs_h2.append(N); ys_h2.append(ca * 2.0)
    ax.plot(xs_h2, ys_h2, "s-", color="tab:green", ms=5.5, label="Haar+ $\\Delta t=2$ (dyn., after)")

    # Upper bound t_0L for MidE dt=5.0 and dt=20.0 (equilibrated-step regime)
    xs5, ys5, xs20, ys20 = [], [], [], []
    for N in Ns_all:
        ex = xxz["sizes"][str(N)]["states"]["MidE"]["extreme"]
        if "5.0" in ex and ex["5.0"]["cross_0"]["0.3"] is not None:
            xs5.append(N); ys5.append(ex["5.0"]["cross_0"]["0.3"] * 5.0)
        if "20.0" in ex and ex["20.0"]["cross_0"]["0.3"] is not None:
            xs20.append(N); ys20.append(ex["20.0"]["cross_0"]["0.3"] * 20.0)
    ax.plot(xs5, ys5, "d:", color="tab:blue", label="MidE $t_{0^L}$ ($\\Delta t=5$)")
    ax.plot(xs20, ys20, "P:", color="tab:purple", label="MidE $t_{0^L}$ ($\\Delta t=20$)")
    # Haar prediction L_end = 0.5 + sqrt(0.25 + 0.09*D / ln 2) at dt=20
    sq_pred = [20.0 * (0.5 + np.sqrt(0.25 + 0.09 * xxz["sizes"][str(N)]["D"] / np.log(2.0))) for N in Ns_all]
    ax.plot(Ns_all, sq_pred, "--", color="gray", lw=1.3, label="Haar $20(\\frac{1}{2}+\\sqrt{\\frac{1}{4}+\\frac{0.09D}{\\ln 2}})$")
    ax.set_yscale("log")
    ax.set_xlabel("System size $N$")
    ax.set_ylabel("Physical time $t$ (log scale)")
    ax.set_title("(c) Time ordering in XXZ ($\\epsilon=0.3$)")
    ax.legend(fontsize=6.3, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig2_xxz_scaling.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Biased projector (all vs Born-typical), inhomogeneous histories, and branch saturation
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    ax = axes[0]
    for Ns, col in [("10", "tab:blue"), ("12", "tab:green"), ("14", "tab:red")]:
        rows = ctrl["biased_imbal_gt1"][Ns]["by_dt"]["20.0"]["rows_summary"]
        Ls = [r["L"] for r in rows]
        ax.plot(Ls, [r["gmax_all"] for r in rows], "o-", color=col, ms=4, label=f"N={Ns} all")
        ax.plot(Ls, [r["gmax_90"] for r in rows], "s--", color=col, ms=3.5, alpha=0.8, label=f"N={Ns} typ-90%")
    ax.axhline(0.3, color="k", ls=":", lw=1)
    ax.set_xlabel("History length $L$")
    ax.set_ylabel("$G_{\\max}(L)$")
    ax.set_title("(a) Biased $\\Pi_0=\\{S_z^L-S_z^R>1\\}$, $\\Delta t=20$")
    ax.legend(fontsize=7.5, ncol=2)

    ax = axes[1]
    for Ns, col in [("8", "tab:blue"), ("10", "tab:orange"), ("12", "tab:green"), ("14", "tab:red")]:
        sn = xxz["sizes"][Ns]["states"]["DW"]["inhom"]["5.0"]["snaps"]
        ax.plot([s["L"] for s in sn], [s["gmax_all"] for s in sn], "o-", color=col, ms=3.5, label=f"N={Ns}")
        ax.plot([s["L"] for s in sn], [s["gmax_typ90"] for s in sn], "s--", color=col, ms=3, alpha=0.75)
    ax.plot([], [], "k-o", ms=3.5, label="all")
    ax.plot([], [], "k--s", ms=3, alpha=0.75, label="typ-90%")
    ax.axhline(0.3, color="k", ls=":", lw=1)
    ax.set_xlabel("History length $L$")
    ax.set_ylabel("$G_{\\max}^{\\mathrm{inhom}}(L)$")
    ax.set_title("(b) Inhomogeneous histories (XXZ DW, $\\Delta t=5$)")
    ax.legend(fontsize=7.2, ncol=2)

    ax = axes[2]
    for Ns, col in [("8", "tab:blue"), ("10", "tab:orange"), ("12", "tab:green"), ("14", "tab:red")]:
        rows = xxz["sizes"][Ns]["states"]["DW"]["by_dt"]["5.0"]["rows"]
        ax.plot([r["L"] for r in rows], [r["strict"]["0.3"] for r in rows], "o-", color=col, ms=4, label=f"N={Ns} $S_{{0.3}}$")
    ax.plot(np.arange(1, 11), 2 ** np.arange(1, 11), "k:", lw=1, label="$2^L$")
    ax.set_yscale("log")
    ax.set_xlabel("History length $L$")
    ax.set_ylabel("Valid branch count $S_{0.3}(L)$")
    ax.set_title("(c) Branch count saturation (XXZ DW, $\\Delta t=5$)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig3_typical_inhom_saturation.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Tilted-field Ising projector comparison (halfE, halfZ, site0)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    for ax, proj, title in zip(axes, ["halfE", "halfZ", "site0"],
                               ["(a) Ising $H_L - H_R > 0$ (conserved)",
                                "(b) Ising $M_z^L - M_z^R > 0$ (fast ext.)",
                                "(c) Ising $Z_0 > 0$ (single-site)"]):
        for Ns, col in [("6", "tab:blue"), ("8", "tab:orange"), ("10", "tab:green"),
                        ("12", "tab:red"), ("14", "tab:purple")]:
            dt_use = "2.0"
            if Ns in ising["projectors"][proj]:
                gm = ising["projectors"][proj][Ns]["states"]["DW"]["by_dt"][dt_use]["gmax_all"]
            elif proj == "halfE" and rc is not None and Ns in rc["ising_halfE_details"]["sizes"]:
                gm = rc["ising_halfE_details"]["sizes"][Ns]["DW"]["by_dt"][dt_use]["gmax_all"]
            else:
                continue
            Ls = np.arange(1, len(gm) + 1)
            ax.plot(Ls, gm, "o-", color=col, ms=4, label=f"N={Ns} (DW)")
        ax.axhline(0.3, color="k", ls=":", lw=1)
        ax.set_xlabel("History length $L$ ($\\Delta t = 2.0$)")
        ax.set_ylabel("$G_{\\max}^{\\mathrm{all}}(L)$")
        ax.set_title(title)
        ax.set_ylim(0, 1.02)
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig4_ising_projectors.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Dynamically decided before/near/after ordering & small-dt failure-to-decohere diagnostic
    if rc is not None:
        fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.3))

        # Panel (a): Tilted-field Ising halfE (dynamically decided: L_end >= 3 and 2*dt < t_0.1)
        ax = axes[0]
        ising_hE = rc["ising_halfE_details"]["sizes"]
        # Exact ED thermalization for N=10 (from ising_scaling.json) and N=12 (from revision_checks.json)
        t01_map = {
            ("10", "DW"): ising["projectors"]["halfE"]["10"]["states"]["DW"]["therm"]["t_01_first"],
            ("10", "Neel"): ising["projectors"]["halfE"]["10"]["states"]["Neel"]["therm"]["t_01_first"],
            ("10", "Haar+"): ising["projectors"]["halfE"]["10"]["states"]["Haar+"]["therm"]["t_01_first"],
            ("12", "DW"): ising_hE["12"]["DW"]["therm_exact_ed"]["t_01_first"],
            ("12", "Haar+"): ising_hE["12"]["Haar+"]["therm_exact_ed"]["t_01_first"],
        }
        t1e_map = {
            ("10", "DW"): ising["projectors"]["halfE"]["10"]["states"]["DW"]["therm"]["t_1e_first"],
            ("10", "Neel"): ising["projectors"]["halfE"]["10"]["states"]["Neel"]["therm"]["t_1e_first"],
            ("10", "Haar+"): ising["projectors"]["halfE"]["10"]["states"]["Haar+"]["therm"]["t_1e_first"],
            ("12", "DW"): ising_hE["12"]["DW"]["therm_exact_ed"]["t_1e_first"],
            ("12", "Haar+"): ising_hE["12"]["Haar+"]["therm_exact_ed"]["t_1e_first"],
        }
        series_a = [
            ("12", "DW", [1.0, 2.0, 5.0], "tab:red", "o-", "N=12 DW ($t_{1/e}=7.0, t_{0.1}=12.75$)"),
            ("10", "DW", [1.0, 2.0], "tab:orange", "s--", "N=10 DW ($t_{1/e}=3.6, t_{0.1}=8.0$)"),
            ("10", "Neel", [1.0], "tab:purple", "D", "N=10 Neel ($t_{1/e}=3.2, t_{0.1}=3.8$)"),
            ("10", "Haar+", [1.0, 2.0], "tab:blue", "^:", "N=10 Haar+ ($t_{1/e}=4.0, t_{0.1}=8.6$)"),
            ("12", "Haar+", [1.0, 2.0, 5.0], "tab:green", "v-", "N=12 Haar+ ($t_{1/e}=4.5, t_{0.1}=11.5$)"),
        ]
        if "14" in ising_hE:
            t01_map[("14", "DW")] = ising_hE["14"]["DW"]["therm_cheb_200"]["t_01_first"]
            t1e_map[("14", "DW")] = ising_hE["14"]["DW"]["therm_cheb_200"]["t_1e_first"]
            t01_map[("14", "Haar+")] = ising_hE["14"]["Haar+"]["therm_cheb_200"]["t_01_first"]
            t1e_map[("14", "Haar+")] = ising_hE["14"]["Haar+"]["therm_cheb_200"]["t_1e_first"]
            series_a.insert(0, ("14", "DW", [1.0, 2.0, 5.0], "tab:brown", "P-", "N=14 DW ($t_{1/e}=12.75, t_{0.1}=21.5$)"))
            series_a.append(("14", "Haar+", [5.0], "tab:cyan", "X", "N=14 Haar+ ($t_{1/e}=6.0, t_{0.1}=16.25$)"))
        for Ns_i, sname, dts_i, col, fmt, lbl in series_a:
            xs, ys, lb_flags = [], [], []
            for dt_v in dts_i:
                d = ising_hE[Ns_i][sname]["by_dt"][str(dt_v)]
                ca = d["cross_all"]["0.3"]
                t01 = t01_map[(Ns_i, sname)]
                if ca is not None:
                    xs.append(dt_v); ys.append(ca * dt_v / t01); lb_flags.append(False)
                else:
                    Lmax_i = d.get("Lmax", len(d["gmax_all"]))
                    xs.append(dt_v); ys.append(Lmax_i * dt_v / t01); lb_flags.append(True)
            ax.plot(xs, ys, fmt, color=col, ms=6, label=lbl)
            for xv, yv, is_lb in zip(xs, ys, lb_flags):
                if is_lb:
                    ax.annotate("", xy=(xv, yv * 1.38), xytext=(xv, yv),
                                arrowprops=dict(arrowstyle="->", color=col, lw=1.4))
            # Mark points that are also strictly before t_1/e
            for xv, yv, is_lb in zip(xs, ys, lb_flags):
                if not is_lb and yv * t01_map[(Ns_i, sname)] < t1e_map[(Ns_i, sname)]:
                    ax.plot(xv, yv, "*", color="k", ms=5, zorder=10)
        ax.axhline(1.0, color="k", ls="--", lw=1.1)
        ax.text(3.2, 1.07, "$t_{\\mathrm{end}}^{\\mathrm{all}} = t_{0.1}$", fontsize=8)
        ax.plot([], [], "*", color="k", ms=5, label="$\\star$: also $t_{\\mathrm{end}}^{\\mathrm{all}} < t_{1/e}$")
        ax.set_yscale("log")
        ax.set_xlim(0.6, 5.5)
        ax.set_ylim(0.11, 6.5)
        ax.set_xlabel("Time step $\\Delta t$ (all $2\\Delta t < t_{0.1}$, $L_{\\mathrm{end}} \\geq 3$)")
        ax.set_ylabel("$t_{\\mathrm{end}}^{\\mathrm{all}} / t_{0.1}$ ($\\epsilon=0.3$)")
        ax.set_title("(a) Ising halfE: dynamically decided ordering")
        ax.legend(fontsize=6.2, loc="lower right")

        # Panel (b): NNN-XXZ(0.8, 0.5) dynamically decided window
        ax = axes[1]
        xxz_i = rc["xxz_intermediate_dt"]
        # Series: N=14 DW (dt=2.5,3,3.5,4,5), N=16 DW (dt=2.5,3,5,10,20), N=14 MidE (dt=2.5), N=14 Haar+ (dt=2,2.5), N=16 MidE (dt=2.5,3), N=16 Haar+ (dt=2,2.5,3)
        def get_xxz_pt(Ns_i, sname, dt_v):
            dt_s = str(float(dt_v))
            if Ns_i in xxz_i and sname in xxz_i[Ns_i] and dt_s in xxz_i[Ns_i][sname]:
                d = xxz_i[Ns_i][sname][dt_s]
                return d["cross_all"]["0.3"], len(d["gmax_all"])
            bd = xxz["sizes"][Ns_i]["states"][sname]["by_dt"][dt_s]
            return bd["cross_all"]["0.3"], len(bd["rows"])

        xxz_series = [
            ("14", "DW", [2.5, 3.0, 3.5, 4.0, 5.0], 19.5, "tab:red", "o-", "N=14 DW ($t_{0.1}=19.5$)"),
            ("16", "DW", [2.5, 3.0, 5.0, 10.0, 20.0], 167.0, "tab:orange", "s-", "N=16 DW ($t_{0.1}=167$)"),
            ("14", "MidE", [2.5], 6.0, "tab:blue", "D", "N=14 MidE ($t_{0.1}=6.0$)"),
            ("16", "MidE", [2.5, 3.0], "8.0", "tab:cyan", "^--", "N=16 MidE ($t_{0.1}=8.0$)"),
            ("14", "Haar+", [2.0, 2.5], 5.5, "tab:green", "v-", "N=14 Haar+ ($t_{0.1}=5.5$)"),
            ("16", "Haar+", [2.0, 2.5, 3.0], 7.0, "tab:purple", "P:", "N=16 Haar+ ($t_{0.1}=7.0$)"),
        ]
        for Ns_i, sname, dts_i, t01_v, col, fmt, lbl in xxz_series:
            t01_f = float(t01_v)
            xs, ys, lb_flags = [], [], []
            for dt_v in dts_i:
                ca, lmax_i = get_xxz_pt(Ns_i, sname, dt_v)
                if ca is not None:
                    xs.append(dt_v); ys.append(ca * dt_v / t01_f); lb_flags.append(False)
                else:
                    xs.append(dt_v); ys.append(lmax_i * dt_v / t01_f); lb_flags.append(True)
            ax.plot(xs, ys, fmt, color=col, ms=6, label=lbl)
            for xv, yv, is_lb in zip(xs, ys, lb_flags):
                if is_lb:
                    ax.annotate("", xy=(xv, yv * 1.4), xytext=(xv, yv),
                                arrowprops=dict(arrowstyle="->", color=col, lw=1.4))
        ax.axhline(1.0, color="k", ls="--", lw=1.1)
        ax.text(8.5, 1.09, "$t_{\\mathrm{end}}^{\\mathrm{all}} = t_{0.1}$", fontsize=8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1.7, 25.0)
        ax.set_ylim(0.08, 7.5)
        ax.set_xlabel("Time step $\\Delta t$ (all $2\\Delta t < t_{0.1}$, $L_{\\mathrm{end}} \\geq 3$)")
        ax.set_ylabel("$t_{\\mathrm{end}}^{\\mathrm{all}} / t_{0.1}$ ($\\epsilon=0.3$)")
        ax.set_title("(b) NNN-XXZ: dynamically decided ordering")
        ax.legend(fontsize=6.8, loc="lower right")

        # Panel (c): Failure to decohere at small dt (N=14 DW) + inset of T_0.90(L) count k_90
        ax = axes[2]
        scan = rc["xxz_N14_DW_small_dt_L2"]
        dts_s = [r["dt"] for r in scan]
        g2_s = [r["gmax_L2"] for r in scan]
        ax.plot(dts_s, g2_s, "o-", color="tab:red", lw=1.8, ms=6, label="$G_{\\max}^{\\mathrm{all}}(L=2)$")
        ax.axhline(0.3, color="k", ls=":", lw=1.1, label="$\\epsilon = 0.3$")
        ax.axhspan(0.3, 1.04, color="tab:red", alpha=0.08)
        ax.text(1.75, 0.93, "Fails to decohere at $L=2$", fontsize=8, color="tab:red")
        ax.set_xlabel("Time step $\\Delta t$ (XXZ $N=14$ DW)")
        ax.set_ylabel("$G_{\\max}^{\\mathrm{all}}(L=2)$")
        ax.set_ylim(0, 1.04)
        ax.set_xlim(0, 5.2)
        ax.set_title("(c) $L=2$ non-decoherence ($\\Delta t \\to 0$) & $k_{90}(L)$")
        ax.legend(fontsize=7.5, loc="lower left")

        fig.tight_layout()

        # Inset placed after tight_layout so no clipped labels or layout warnings
        ins = ax.inset_axes([0.43, 0.41, 0.44, 0.40])
        t90 = rc["xxz_N14_DW_dt1_typ90"]
        Ls_t = [r["L"] for r in t90]
        k90_t = [r["k90"] for r in t90]
        g90_t = [r["gmax_90"] for r in t90]
        ins.bar(Ls_t, k90_t, color="tab:blue", alpha=0.45, width=0.6, label="$k_{90}(L)$")
        ins.set_ylabel("$k_{90}$", fontsize=7.5, color="tab:blue")
        ins.set_xlabel("$L$ ($\\Delta t=1$)", fontsize=7.5)
        ins.set_xticks(Ls_t)
        ins.set_yticks([0, 1, 2, 3, 4])
        ins.tick_params(labelsize=7)
        ins2 = ins.twinx()
        ins2.plot(Ls_t, g90_t, "ro-", ms=3.5, lw=1.2)
        ins2.axhline(0.3, color="r", ls=":", lw=0.8)
        ins2.set_ylabel("$G_{\\max}^{90}$", fontsize=7.5, color="tab:red")
        ins2.set_ylim(-0.05, 0.9)
        ins2.tick_params(labelsize=7, colors="tab:red")
        ins.grid(False)
        ins2.grid(False)
        ins.set_title("$\\mathcal{T}_{0.90}$ ($N=14$ DW, $\\Delta t=1$)", fontsize=7.2)

        fig.savefig(os.path.join(FIGS, "fig5_dynamically_decided_ordering.png"), dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    main()
