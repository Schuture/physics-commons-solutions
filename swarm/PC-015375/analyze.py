#!/usr/bin/env python3
"""Analyze PC-015375 simulation outputs, print summary tables & scaling fits,
and generate publication-quality figures under submission/PC-015375/figures/.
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

    print("=== 1. CHAOS VERIFICATION ===")
    for k, v in chaos.items():
        print(f"  {k:32s}: dim={v['dim']:4d}, <r>={v['r_bulk']:.4f}")

    print("\n=== 2. CHEBYSHEV vs ED (N=12, dt=20.0, DW) ===")
    print(" ", xxz["cheb_vs_ed_N12_dt20"])

    print("\n=== 3. q_null CONVERGENCE (XXZ N=12, dt=5.0, DW) ===")
    qconv = xxz["sizes"]["12"]["q_null_conv_DW_dt5"]
    for qk, arr in qconv.items():
        print(f"  q_null={qk}: " + " ".join(f"{v:.5f}" for v in arr))

    print("\n=== 4. NNN-XXZ(0.8, 0.5) THERMALIZATION & RECOHERENCE TABLE (eps=0.30) ===")
    print("  N   D     D_eff   E_mean   t_1/e  t_0.1  t_S09 | dt   L_all t_all  t/t_01 | L_t90 t_t90 | L_0L  t_0L   | inh_a inh_90")
    for Ns in sorted(xxz["sizes"].keys(), key=int):
        ent = xxz["sizes"][Ns]
        N, D = ent["N"], ent["D"]
        for sname in ["DW", "MidE", "Haar+"]:
            se = ent["states"][sname]
            th = se["therm"]
            de = f"{th['D_eff']:6.1f}" if th["D_eff"] is not None else "   n/a"
            t1e = th["t_1e_first"]
            t01 = th["t_01_first"]
            tS = th.get("t_S_09")
            for dt in ["2.0", "5.0", "20.0"]:
                if dt not in se["extreme"]:
                    continue
                L_all = se["by_dt"][dt]["cross_all"]["0.3"] if dt in se["by_dt"] else None
                L_t90 = se["by_dt"][dt]["cross_90"]["0.3"] if dt in se["by_dt"] else None
                t_all = L_all * float(dt) if L_all else None
                t_t90 = L_t90 * float(dt) if L_t90 else None
                rat = f"{t_all/t01:5.2f}" if (t_all and t01 and t01 > 0) else "  n/a"
                L_0L = se["extreme"][dt]["cross_0"]["0.3"]
                t_0L = L_0L * float(dt) if L_0L else None
                ia = se["inhom"][dt]["cross_all"]["0.3"] if dt in se["inhom"] else None
                i9 = se["inhom"][dt]["cross_90"]["0.3"] if dt in se["inhom"] else None
                print(f" {N:2d} {D:5d} {de} {th['E_mean']:6.2f}  {str(t1e):>5s}  {str(t01):>5s}  {str(tS):>5s} | "
                      f"{float(dt):4.1f}  {str(L_all):>4s}  {str(t_all):>5s}  {rat} | {str(L_t90):>4s}  {str(t_t90):>5s} | "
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
            print(f"  Fine L_end(0.20) dt=20 {sname:5s}: N={Ns} L={[round(x,2) for x in Ls]} "
                  f"L/sqrtD={[round(l/s,3) for l,s in zip(Ls,sqDs)]} (Haar pred={0.2/np.sqrt(np.log(2)):.3f}) | "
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

    # ------------------------------------------------------------------
    # Generate Figures
    # ------------------------------------------------------------------
    make_figures(haar, xxz, ctrl, ising)
    print(f"[Figures saved under {FIGS}]")


def make_figures(haar, xxz, ctrl, ising):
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

    # Panel (c): Time ordering t_0L(eps=0.3), t_end(DW, dt=2,5), vs t_0.1(N)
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
    ax.plot(t01_dw_x, t01_dw_y, "k-o", lw=2, label="$t_{0.1}$ (DW, vs 0.5)")
    ax.plot(t1e_dw_x, t1e_dw_y, "k-.+", lw=1.2, alpha=0.75, label="$t_{1/e}$ (DW, vs 0.5)")
    ax.plot(Ns_all, t01_mi, "k--s", lw=1.5, label="$t_{0.1}$ (MidE)")
    for dt_s, mk, col, lab in [("2.0", "^", "tab:red", "DW $t_{\\mathrm{end}}^{\\mathrm{all}}$ ($\\Delta t=2$)"),
                               ("5.0", "v", "tab:orange", "DW $t_{\\mathrm{end}}^{\\mathrm{all}}$ ($\\Delta t=5$)")]:
        xs, ys = [], []
        for N in Ns_all:
            bd = xxz["sizes"][str(N)]["states"]["DW"]["by_dt"]
            if dt_s in bd and bd[dt_s]["cross_all"]["0.3"] is not None:
                xs.append(N); ys.append(bd[dt_s]["cross_all"]["0.3"] * float(dt_s))
        ax.plot(xs, ys, f"{mk}-", color=col, ms=6, label=lab)
    # Upper bound t_0L for MidE dt=5.0 and dt=20.0
    xs5, ys5, xs20, ys20 = [], [], [], []
    for N in Ns_all:
        ex = xxz["sizes"][str(N)]["states"]["MidE"]["extreme"]
        if "5.0" in ex and ex["5.0"]["cross_0"]["0.3"] is not None:
            xs5.append(N); ys5.append(ex["5.0"]["cross_0"]["0.3"] * 5.0)
        if "20.0" in ex and ex["20.0"]["cross_0"]["0.3"] is not None:
            xs20.append(N); ys20.append(ex["20.0"]["cross_0"]["0.3"] * 20.0)
    ax.plot(xs5, ys5, "d:", color="tab:blue", label="MidE $t_{0^L}$ ($\\Delta t=5$)")
    ax.plot(xs20, ys20, "P:", color="tab:purple", label="MidE $t_{0^L}$ ($\\Delta t=20$)")
    # Haar prediction L_end = 1 + 0.3 * sqrt(D / ln 2) at dt=20
    sq_pred = [20.0 * (1.0 + 0.3 * np.sqrt(xxz["sizes"][str(N)]["D"] / np.log(2.0))) for N in Ns_all]
    ax.plot(Ns_all, sq_pred, "--", color="gray", lw=1.3, label="Haar $20(1+0.3\\sqrt{D/\\ln 2})$")
    ax.set_yscale("log")
    ax.set_xlabel("System size $N$")
    ax.set_ylabel("Physical time $t$ (log scale)")
    ax.set_title("(c) Time ordering in XXZ ($\\epsilon=0.3$)")
    ax.legend(fontsize=7, loc="upper left")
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
            if Ns not in ising["projectors"][proj]:
                continue
            dt_use = "2.0"
            gm = ising["projectors"][proj][Ns]["states"]["DW"]["by_dt"][dt_use]["gmax_all"]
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


if __name__ == "__main__":
    main()
