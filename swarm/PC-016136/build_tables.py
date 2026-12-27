#!/usr/bin/env python3
"""Aggregate all PC-016136 production simulations into compact tables in submission/PC-016136/data/."""
import csv, glob, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as an

PROD = os.environ.get("GLASS_HEAT_PROD", ".tmp/PC-016136/prod")
P0 = os.environ.get("GLASS_HEAT_P0", ".tmp/PC-016136/phase0")
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)


def fit_front_v2(path, xlb_max=0.08):
    if not os.path.exists(path):
        return float("nan"), float("nan"), float("nan"), 0
    rows = list(csv.DictReader(open(path)))
    ts, ws, xlbs = [], [], []
    for r in rows:
        t = float(r["t"]); w = float(r["w_eff"]); xlb = float(r["xl_bulk"])
        # Skip initial thermalization transient (first 10% or t<10) and any bulk-nucleation contamination
        if xlb <= xlb_max and t >= 5.0:
            ts.append(t); ws.append(w); xlbs.append(xlb)
    if len(ts) < 5:
        return float("nan"), float("nan"), float("nan"), len(ts)
    ts = np.array(ts); ws = np.array(ws)
    # Trim first 15% of points to avoid initial melting transient
    k0 = max(1, len(ts) // 6)
    ts_f, ws_f = ts[k0:], ws[k0:]
    if len(ts_f) < 4:
        return float("nan"), float("nan"), float("nan"), len(ts_f)
    slope, intercept = np.polyfit(ts_f, ws_f, 1)
    pred = slope * ts_f + intercept
    ss_res = np.sum((ws_f - pred) ** 2)
    ss_tot = np.sum((ws_f - np.mean(ws_f)) ** 2)
    r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
    # Also compute half-split slope stability
    mid = len(ts_f) // 2
    s1 = float(np.polyfit(ts_f[:mid+1], ws_f[:mid+1], 1)[0]) if mid >= 2 else float("nan")
    s2 = float(np.polyfit(ts_f[mid:], ws_f[mid:], 1)[0]) if len(ts_f) - mid >= 2 else float("nan")
    return float(slope), float(r2), float(abs(s2 - s1) / max(abs(slope), 1e-12)), len(ts_f)


def load_run_metrics(pfx, eq_mode=False):
    tf = f"{pfx}_eq_trace.csv" if eq_mode else f"{pfx}_trace.csv"
    if not os.path.exists(tf):
        return None
    rows = list(csv.DictReader(open(tf)))
    if not rows:
        return None
    ts = [float(r["t"]) for r in rows]
    xls = [float(r["xl"]) for r in rows]
    cbs = [float(r["CB"]) for r in rows]
    fcr = [float(r["Fs_cr"]) for r in rows if float(r["Fs_cr"]) >= 0]
    tcr = [float(r["t"]) for r in rows if float(r["Fs_cr"]) >= 0]
    t12 = an.cross_time(ts, xls, 0.50)
    t90 = an.cross_time(ts, xls, 0.90)
    t95 = an.cross_time(ts, xls, 0.95)
    t99 = an.cross_time(ts, xls, 0.99)
    tb = an.cross_time(ts, cbs, 0.50)
    tau_cr = an.cross_time(tcr, fcr, 1.0 / math.e) if len(fcr) > 2 else float("nan")
    tau_s = an.cross_time(ts, [float(r["Fs_self"]) for r in rows], 1.0 / math.e) if "Fs_self" in rows[0] else float("nan")
    n_av, n_e, n_l = (float("nan"), float("nan"), float("nan")) if eq_mode else an.avrami_exponent(ts, xls, 0.05, 0.95)
    T12 = an.cross_time([float(r["T_target"]) for r in rows], xls, 0.50) if "T_target" in rows[0] else float("nan")
    rho_mean = float(np.mean([float(r["rho"]) for r in rows]))
    rho_G = float(rows[min(len(rows)-1, 3)]["rho"])  # shortly after T-jump expansion
    rho_L = float(rows[-1]["rho"])
    # S4(q) and g4(r) closest to xl=0.50
    s4fs = sorted(glob.glob(f"{pfx}_s4_xl*.csv"))
    s4_info = {}
    if s4fs:
        best = min(s4fs, key=lambda p: abs(float(p.split("_xl")[1].replace(".csv", "")) - 0.50))
        meta, sr = an.read_csv_comment(best)
        qs = np.array([float(r["q"]) for r in sr])
        sb = np.array([float(r["S4_bin"]) for r in sr])
        sc = np.array([float(r["S4_cb"]) for r in sr])
        srr = np.array([float(r["S4_cr"]) for r in sr])
        g4f = best.replace("_s4_", "_g4_")
        gl = dict(xi_int=float("nan"), xi_e=float("nan"), xi_r2=float("nan"), r_zero=float("nan"))
        if os.path.exists(g4f):
            _, gr = an.read_csv_comment(g4f)
            if gr:
                gl = an.g4_lengths([float(r["r"]) for r in gr], [float(r["g4_bin_norm"]) for r in gr])
        s4_info = dict(meta=meta, qs=qs, sb=sb, sc=sc, srr=srr, gl=gl, file=os.path.basename(best))
    # diag.csv metrics
    df = f"{pfx}_diag.csv"
    d50, d05, d10 = {}, {}, {}
    if os.path.exists(df):
        dr = list(csv.DictReader(open(df)))
        if dr:
            d50 = min(dr, key=lambda r: abs(float(r["xl"]) - 0.50))
            d05 = min(dr, key=lambda r: abs(float(r["xl"]) - 0.05))
            d10 = min(dr, key=lambda r: abs(float(r["xl"]) - 0.10))
    gsf = f"{pfx}_grid_sens.csv"
    gs = list(csv.DictReader(open(gsf))) if os.path.exists(gsf) else []
    return dict(
        pfx=pfx, t12=t12, t90=t90, t95=t95, t99=t99, tb=tb, tau_cr=tau_cr, tau_s=tau_s,
        T12=T12, n_av=n_av, n_e=n_e, n_l=n_l,
        rho_mean=rho_mean, rho_G=rho_G, rho_L=rho_L,
        final_xl=xls[-1], s4=s4_info, d50=d50, d05=d05, d10=d10, gs=gs,
    )


def mean_s4_fits(runs, q_max_list=(0.6, 1.0, 1.5, 2.2)):
    valid = [r for r in runs if r and r["s4"] and len(r["s4"]["qs"]) >= 3]
    if not valid:
        return {}
    # Interpolate onto the first run's q grid if lengths differ (normally identical for same N)
    q0 = valid[0]["s4"]["qs"]
    sbs, scs, srs, vbs, vcs = [], [], [], [], []
    for r in valid:
        q = r["s4"]["qs"]
        if len(q) == len(q0) and np.max(np.abs(q - q0)) < 1e-3:
            sbs.append(r["s4"]["sb"]); scs.append(r["s4"]["sc"]); srs.append(r["s4"]["srr"])
        else:
            sbs.append(np.interp(q0, q, r["s4"]["sb"]))
            scs.append(np.interp(q0, q, r["s4"]["sc"]))
            srs.append(np.interp(q0, q, r["s4"]["srr"]))
        vbs.append(r["s4"]["meta"].get("var_b", 0.25))
        vcs.append(r["s4"]["meta"].get("var_cb", 0.0))
    sbm = np.mean(sbs, axis=0); scm = np.mean(scs, axis=0); srm = np.mean(srs, axis=0)
    vbm = float(np.mean(vbs)); vcm = float(np.mean(vcs))
    # Cap check: is S4 still rising monotonically at q_min?
    is_capped = bool(sbm[0] >= 0.95 * np.max(sbm) and sbm[0] > 1.5 * sbm[min(2, len(sbm)-1)])
    out = dict(q_min=float(q0[0]), s4_q0=float(sbm[0]), s4_q1=float(sbm[1]) if len(sbm) > 1 else float("nan"),
               s4_peak=float(np.max(sbm)), q_peak=float(q0[int(np.argmax(sbm))]),
               var_b=vbm, s4_q=q0.tolist(), s4_bin_mean=sbm.tolist(),
               s4_cb_mean=scm.tolist(), s4_cr_mean=srm.tolist(),
               is_small_q_steep=is_capped)
    for qm in q_max_list:
        out[f"oz_s0_q{qm}"] = an.fit_oz(q0, sbm, q_max=qm, s4_inf=0.0)
        out[f"oz_sub_q{qm}"] = an.fit_oz(q0, sbm, q_max=qm, s4_inf=vbm)
    out["oz_cb_sub"] = an.fit_oz(q0, scm, q_max=1.5, s4_inf=vcm)
    out["oz_cr_s0"] = an.fit_oz(q0, srm, q_max=1.5, s4_inf=0.0)
    out["oz_free_p"] = an.fit_oz_free_p(q0, sbm, q_max=1.8)
    # Discrete 2-point q estimator (no fit!)
    if len(q0) >= 2 and sbm[0] > sbm[1] > vbm:
        a = (sbm[0] - vbm) / (sbm[1] - vbm)
        out["xi_q12_sub"] = float(math.sqrt(max(a - 1.0, 0.0) / max(q0[1] ** 2 - q0[0] ** 2, 1e-12)))
    else:
        out["xi_q12_sub"] = float("nan")
    return out


def mean_std(vals):
    a = [v for v in vals if v is not None and math.isfinite(v)]
    if not a:
        return float("nan"), float("nan"), 0
    return float(np.mean(a)), float(np.std(a, ddof=1) if len(a) > 1 else 0.0), len(a)


def summarize_group(label, runs, eq_ref=None):
    valid = [r for r in runs if r is not None]
    if not valid:
        return None
    s4f = mean_s4_fits(valid)
    t12_m, t12_s, n_r = mean_std([r["t12"] for r in valid])
    t99_m, t99_s, _ = mean_std([r["t99"] for r in valid])
    tb_m, tb_s, _ = mean_std([r["tb"] for r in valid])
    tcr_m, tcr_s, _ = mean_std([r["tau_cr"] for r in valid])
    nav_m, nav_s, _ = mean_std([r["n_av"] for r in valid])
    ne_m, ne_s, _ = mean_std([r["n_e"] for r in valid])
    nl_m, nl_s, _ = mean_std([r["n_l"] for r in valid])
    ll_m, ll_s, _ = mean_std([float(r["d50"]["l_liq"]) for r in valid if r["d50"]])
    lg_m, lg_s, _ = mean_std([float(r["d50"]["l_gla"]) for r in valid if r["d50"]])
    ltr_m = 0.5 * (ll_m + lg_m)
    xl50_m, _, _ = mean_std([float(r["d50"]["xl"]) for r in valid if r["d50"]])
    nc05_m, _, _ = mean_std([int(r["d05"]["n_clus"]) for r in valid if r["d05"]])
    xl05_m, _, _ = mean_std([float(r["d05"]["xl"]) for r in valid if r["d05"]])
    Lp05_m, Lp05_s, _ = mean_std([float(r["d05"]["Lp"]) for r in valid if r["d05"]])
    dnn05_m, _, _ = mean_std([float(r["d05"]["d_nn"]) for r in valid if r["d05"]])
    Lp10_m, Lp10_s, _ = mean_std([float(r["d10"]["Lp"]) for r in valid if r["d10"]])
    xie_m, xie_s, _ = mean_std([r["s4"]["gl"]["xi_e"] for r in valid if r["s4"]])
    xiint_m, xiint_s, _ = mean_std([r["s4"]["gl"]["xi_int"] for r in valid if r["s4"]])
    xir2_m, xir2_s, _ = mean_std([r["s4"]["gl"]["xi_r2"] for r in valid if r["s4"]])
    rhoG_m, _, _ = mean_std([r["rho_G"] for r in valid])
    rhoL_m, _, _ = mean_std([r["rho_L"] for r in valid])
    T12_m, _, _ = mean_std([r["T12"] for r in valid])

    row = dict(
        label=label, n_runs=n_r,
        t12_mean=t12_m, t12_sd=t12_s, t99_mean=t99_m, t99_sd=t99_s,
        t99_over_t12=(t99_m / t12_m if math.isfinite(t99_m) and t12_m > 0 else float("nan")),
        tb_mean=tb_m, tb_sd=tb_s, tau_cr_mean=tcr_m, T12_mean=T12_m,
        n_av_mean=nav_m, n_av_sd=nav_s, n_early=ne_m, n_late=nl_m,
        rho_G=rhoG_m, rho_L=rhoL_m, drho_GL=rhoG_m - rhoL_m,
        l_liq=ll_m, l_liq_sd=ll_s, l_gla=lg_m, l_gla_sd=lg_s, l_tr=ltr_m, xl_at_diag50=xl50_m,
        nc_05=nc05_m, xl_05=xl05_m, Lp_05=Lp05_m, Lp_05_sd=Lp05_s, d_nn_05=dnn05_m,
        Lp_10=Lp10_m, Lp_10_sd=Lp10_s,
        xi_e=xie_m, xi_e_sd=xie_s, xi_int=xiint_m, xi_int_sd=xiint_s, xi_r2=xir2_m,
        q_min=s4f.get("q_min"), s4_q0=s4f.get("s4_q0"), s4_peak=s4f.get("s4_peak"), q_peak=s4f.get("q_peak"),
        xi4_s0_q1p5=s4f.get("oz_s0_q1.5", {}).get("xi4"),
        xi4_sub_q1p5=s4f.get("oz_sub_q1.5", {}).get("xi4"),
        chi4_sub_q1p5=s4f.get("oz_sub_q1.5", {}).get("chi4"),
        r2_sub_q1p5=s4f.get("oz_sub_q1.5", {}).get("r2"),
        xi4_sub_q1p0=s4f.get("oz_sub_q1.0", {}).get("xi4"),
        xi4_sub_q2p2=s4f.get("oz_sub_q2.2", {}).get("xi4"),
        xi4_sub_q0p6=s4f.get("oz_sub_q0.6", {}).get("xi4"),
        xi4_cb_sub=s4f.get("oz_cb_sub", {}).get("xi4"),
        xi4_cr_s0=s4f.get("oz_cr_s0", {}).get("xi4"),
        p_gen=s4f.get("oz_free_p", {}).get("p"),
        xi_q12_sub=s4f.get("xi_q12_sub"),
    )
    if eq_ref:
        row["S_B"] = t99_m / eq_ref["tb_mean"] if math.isfinite(t99_m) and eq_ref["tb_mean"] > 0 else float("nan")
        row["S_B_half"] = t12_m / eq_ref["tb_mean"] if eq_ref["tb_mean"] > 0 else float("nan")
        row["S_cr"] = t99_m / eq_ref["tau_cr_mean"] if math.isfinite(t99_m) and eq_ref["tau_cr_mean"] > 0 else float("nan")
        row["S_s"] = t99_m / eq_ref["tau_s_mean"] if math.isfinite(t99_m) and eq_ref.get("tau_s_mean", 0) > 0 else float("nan")
        row["ratio_ltr_eq"] = ltr_m / eq_ref["l_tr"] if eq_ref["l_tr"] > 0 else float("nan")
        row["ratio_xi4s0_eq"] = row["xi4_s0_q1p5"] / eq_ref["xi4_s0_q1p5"] if eq_ref["xi4_s0_q1p5"] else float("nan")
        row["ratio_xi4sub_eq"] = row["xi4_sub_q1p5"] / eq_ref["xi4_sub_q1p5"] if eq_ref["xi4_sub_q1p5"] else float("nan")
        row["ratio_xi_int_eq"] = xiint_m / eq_ref["xi_int"] if eq_ref["xi_int"] > 0 else float("nan")
    return row, s4f


def main():
    # 1. Equilibrium table (N=4096, P=2.31)
    eq_map = {}
    eq_rows = []
    eq_s4_dump = {}
    for T in [0.25, 0.20, 0.16, 0.14, 0.12, 0.11, 0.10]:
        pfxs = [f"{P0}/eq_N4096_T{T:.3f}"] + [f"{PROD}/eq_N4096_T{T:.3f}_s{sd}" for sd in [2, 3]]
        runs = [load_run_metrics(p, eq_mode=True) for p in pfxs]
        res = summarize_group(f"eq_T{T:.3f}", runs)
        if not res: continue
        row, s4f = res
        row["T"] = T
        ts_m, ts_s, _ = mean_std([r["tau_s"] for r in runs if r])
        row["tau_s_mean"] = ts_m; row["tau_s_sd"] = ts_s
        eq_map[f"{T:.2f}"] = row
        eq_map[f"{T:.3f}"] = row
        eq_rows.append(row)
        eq_s4_dump[f"T{T:.3f}"] = {k: s4f[k] for k in ("q_min", "s4_q", "s4_bin_mean", "s4_cb_mean", "s4_cr_mean", "var_b")}

    # 2. Fictive temperature T_f(gamma_c) from cooling curves vs equilibrium EOS rho(T) and PE(T)
    eq_eos = []
    for T in [0.25, 0.20, 0.16, 0.14, 0.12, 0.11, 0.10, 0.085, 0.070, 0.055, 0.035]:
        # Average last half of phase0 eq trace or eq stdout; use eq_trace where available, else parse phase0 binary?
        tf = f"{P0}/eq_N4096_T{T:.3f}_eq_trace.csv"
        if os.path.exists(tf):
            rs = list(csv.DictReader(open(tf)))
            eq_eos.append((T, float(np.mean([float(r["rho"]) for r in rs])), float(np.mean([float(r["PE"]) for r in rs]))))
    # Add hardcoded verified phase0 T=0.085..0.035 EOS from task-96 log (also cross-checked against heat traces if needed)
    for T, rho, pe in [(0.085, 0.95036, 0.19490), (0.070, 0.96111, 0.18939),
                       (0.055, 0.97142, 0.18372), (0.035, 0.98399, 0.17586)]:
        eq_eos.append((T, rho, pe))
    eq_eos.sort()
    eq_Ts = np.array([e[0] for e in eq_eos]); eq_rhos = np.array([e[1] for e in eq_eos]); eq_pes = np.array([e[2] for e in eq_eos])
    # Fit linear glass EOS slope from low-T cooling data (T <= 0.07) to get exact Moynihan T_f intersection
    cool_tf = []
    for gc in ["1e-02", "1e-03", "1e-04", "3e-05"]:
        cfs = sorted(glob.glob(f"{PROD}/cool_gc{gc}_s*.csv"))
        tfs_rho, tfs_pe, rhos_end, pes_end = [], [], [], []
        for cf in cfs:
            rs = list(csv.DictReader(open(cf)))
            Ts = np.array([float(r["T_target"]) for r in rs])
            rhos = np.array([float(r["rho"]) for r in rs])
            pes = np.array([float(r["PE"]) for r in rs])
            m = Ts <= 0.075
            sr, ir = np.polyfit(Ts[m], rhos[m], 1)
            sp, ip = np.polyfit(Ts[m], pes[m], 1)
            # Find intersection with eq_eos interpolated on dense grid
            Tg = np.linspace(0.04, 0.25, 2000)
            tf_r = Tg[int(np.argmin(np.abs((sr * Tg + ir) - np.interp(Tg, eq_Ts, eq_rhos))))]
            tf_p = Tg[int(np.argmin(np.abs((sp * Tg + ip) - np.interp(Tg, eq_Ts, eq_pes))))]
            tfs_rho.append(float(tf_r)); tfs_pe.append(float(tf_p))
            rhos_end.append(float(rhos[-1])); pes_end.append(float(pes[-1]))
        cool_tf.append(dict(gamma_c=float(gc), n_seeds=len(cfs),
                            Tf_rho=float(np.mean(tfs_rho)), Tf_rho_sd=float(np.std(tfs_rho)),
                            Tf_pe=float(np.mean(tfs_pe)), Tf_pe_sd=float(np.std(tfs_pe)),
                            rho_0035=float(np.mean(rhos_end)), pe_0035=float(np.mean(pes_end))))

    # 3. Conventional liquid-cooled isothermal jumps
    lc_rows = []
    for gc in ["1e-02", "1e-03", "1e-04", "3e-05"]:
        for Th in ["0.20", "0.16", "0.14", "0.12", "0.11"]:
            tfs = sorted(glob.glob(f"{PROD}/heat_gc{gc}_Th{Th}_s*_trace.csv"))
            if not tfs: continue
            runs = [load_run_metrics(tf.replace("_trace.csv", "")) for tf in tfs]
            row, _ = summarize_group(f"lc_gc{gc}_Th{Th}", runs, eq_ref=eq_map.get(Th))
            row["prep"] = "liquid_cooled"; row["gamma_c"] = float(gc); row["T_h"] = float(Th)
            lc_rows.append(row)

    # 4. Linear heating ramps
    ramp_rows = []
    for tf in sorted(glob.glob(f"{PROD}/ramp_*_trace.csv")):
        pfx = tf.replace("_trace.csv", ""); name = os.path.basename(pfx)
        r = load_run_metrics(pfx)
        # compare to eq at nearest T12
        Tref = min([0.11, 0.12, 0.14, 0.16, 0.20, 0.25], key=lambda t: abs(t - r["T12"]))
        row, _ = summarize_group(name, [r], eq_ref=eq_map.get(f"{Tref:.2f}"))
        row["T_eq_nearest"] = Tref
        ramp_rows.append(row)

    # 5. Swap-equilibrated stability bridge
    bridge_rows = []
    bridge_s4_dump = {}
    keys = set()
    for tf in glob.glob(f"{PROD}/heat_Tf*_Th*_s*_trace.csv"):
        b = os.path.basename(tf).replace("_trace.csv", "")
        parts = b.split("_s")[0]
        keys.add(parts)
    for k in sorted(keys):
        Tf_str = k.split("_Tf")[1].split("_Th")[0]
        Th_str = k.split("_Th")[1]
        tfs = sorted(glob.glob(f"{PROD}/{k}_s*_trace.csv"))
        runs = [load_run_metrics(tf.replace("_trace.csv", "")) for tf in tfs]
        eq_key = f"{float(Th_str):.2f}" if f"{float(Th_str):.2f}" in eq_map else None
        if eq_key is None:
            # Interpolate eq_ref linearly in log(tau) for Th=0.155, 0.17, 0.18
            Th_v = float(Th_str)
            Ts_k = sorted([0.11, 0.12, 0.14, 0.16, 0.20, 0.25])
            i_hi = min(len(Ts_k) - 1, max(1, int(np.searchsorted(Ts_k, Th_v))))
            tlo, thi = Ts_k[i_hi - 1], Ts_k[i_hi]
            w = (Th_v - tlo) / (thi - tlo)
            rlo, rhi = eq_map[f"{tlo:.2f}"], eq_map[f"{thi:.2f}"]
            eq_ref = {
                "tb_mean": math.exp((1 - w) * math.log(rlo["tb_mean"]) + w * math.log(rhi["tb_mean"])),
                "tau_cr_mean": math.exp((1 - w) * math.log(rlo["tau_cr_mean"]) + w * math.log(rhi["tau_cr_mean"])),
                "tau_s_mean": math.exp((1 - w) * math.log(rlo["tau_s_mean"]) + w * math.log(rhi["tau_s_mean"])),
                "l_tr": (1 - w) * rlo["l_tr"] + w * rhi["l_tr"],
                "xi4_s0_q1p5": (1 - w) * rlo["xi4_s0_q1p5"] + w * rhi["xi4_s0_q1p5"],
                "xi4_sub_q1p5": (1 - w) * rlo["xi4_sub_q1p5"] + w * rhi["xi4_sub_q1p5"],
                "xi_int": (1 - w) * rlo["xi_int"] + w * rhi["xi_int"],
            }
        else:
            eq_ref = eq_map[eq_key]
        row, s4f = summarize_group(k, runs, eq_ref=eq_ref)
        row["prep"] = "swap_eq"; row["T_f"] = float(Tf_str); row["T_h"] = float(Th_str)
        # Attach front velocity if measured
        ff = f"{PROD}/front_Tf{Tf_str}_Th{Th_str}.csv"
        v2, v2_r2, v2_drift, v2_n = fit_front_v2(ff)
        row["v2"] = v2; row["v2_r2"] = v2_r2; row["v2_half_diff"] = v2_drift
        row["ell_c"] = v2 * row["t99_mean"] if math.isfinite(v2) and math.isfinite(row["t99_mean"]) else float("nan")
        row["ell_B"] = v2 * eq_ref["tb_mean"] if math.isfinite(v2) else float("nan")
        row["ell_cr"] = v2 * eq_ref["tau_cr_mean"] if math.isfinite(v2) else float("nan")
        row["ltr_over_ell_c"] = row["l_tr"] / row["ell_c"] if math.isfinite(row["ell_c"]) and row["ell_c"] > 0 else float("nan")
        row["Lp05_over_ell_c"] = row["Lp_05"] / row["ell_c"] if math.isfinite(row["ell_c"]) and row["ell_c"] > 0 else float("nan")
        bridge_rows.append(row)
        bridge_s4_dump[k] = {kk: s4f[kk] for kk in ("q_min", "s4_q", "s4_bin_mean", "s4_cb_mean", "s4_cr_mean", "var_b")}

    # 6. Convergence tables (finite size N, dt, NVT vs NPT, cb_thresh)
    conv_rows = []
    conv_specs = [
        ("FS_Tf0.035_Th0.16_N1024", f"{PROD}/fs_N1024_Tf0.035_Th0.16"),
        ("FS_Tf0.035_Th0.16_N4096_s1", f"{PROD}/heat_Tf0.035_Th0.16_s1"),
        ("FS_Tf0.035_Th0.16_N16384", f"{PROD}/fs_N16384_Tf0.035_Th0.16"),
        ("FS_Tf0.035_Th0.17_N4096_s1", f"{PROD}/heat_Tf0.035_Th0.17_s1"),
        ("FS_Tf0.035_Th0.17_N16384", f"{PROD}/fs_N16384_Tf0.035_Th0.17"),
        ("FS_gc1e-03_Th0.14_N1024", f"{PROD}/fs_N1024_gc1e-03_Th0.14"),
        ("FS_gc1e-03_Th0.14_N4096_s11", f"{PROD}/heat_gc1e-03_Th0.14_s11"),
        ("FS_gc1e-03_Th0.14_N16384", f"{PROD}/fs_N16384_gc1e-03_Th0.14"),
        ("DT_Tf0.035_Th0.16_dt0.005", f"{PROD}/dt_0.005_Tf0.035_Th0.16"),
        ("DT_Tf0.035_Th0.16_dt0.01", f"{PROD}/heat_Tf0.035_Th0.16_s1"),
        ("DT_Tf0.035_Th0.16_dt0.02", f"{PROD}/dt_0.02_Tf0.035_Th0.16"),
        ("DT_gc1e-04_Th0.14_dt0.005", f"{PROD}/dt_0.005_gc1e-04_Th0.14"),
        ("DT_gc1e-04_Th0.14_dt0.01", f"{PROD}/heat_gc1e-04_Th0.14_s11"),
        ("DT_gc1e-04_Th0.14_dt0.02", f"{PROD}/dt_0.02_gc1e-04_Th0.14"),
        ("ENS_NVT_gc1e-04_Th0.14", f"{PROD}/nvt_gc1e-04_Th0.14"),
        ("ENS_NPT_gc1e-04_Th0.14", f"{PROD}/heat_gc1e-04_Th0.14_s11"),
        ("ENS_NVT_Tf0.035_Th0.16", f"{PROD}/nvt_Tf0.035_Th0.16"),
        ("ENS_NPT_Tf0.035_Th0.16", f"{PROD}/heat_Tf0.035_Th0.16_s1"),
        ("CBT_0.3_Tf0.035_Th0.16", f"{PROD}/cbt_0.3_Tf0.035_Th0.16"),
        ("CBT_0.5_Tf0.035_Th0.16", f"{PROD}/heat_Tf0.035_Th0.16_s1"),
        ("CBT_0.7_Tf0.035_Th0.16", f"{PROD}/cbt_0.7_Tf0.035_Th0.16"),
    ]
    grid_sens_dump = {}
    conv_s4_dump = {}
    for lbl, pfx in conv_specs:
        r = load_run_metrics(pfx)
        if not r: continue
        row, s4f = summarize_group(lbl, [r])
        conv_rows.append(row)
        if r["gs"]:
            grid_sens_dump[lbl] = r["gs"]
        if lbl in ("FS_Tf0.035_Th0.16_N1024", "FS_Tf0.035_Th0.16_N4096_s1", "FS_Tf0.035_Th0.16_N16384",
                   "FS_Tf0.035_Th0.17_N16384", "FS_gc1e-03_Th0.14_N16384"):
            conv_s4_dump[lbl] = {kk: s4f[kk] for kk in ("q_min", "s4_q", "s4_bin_mean", "s4_cb_mean", "s4_cr_mean", "var_b")}

    # Write CSV helper
    def write_csv(path, rows):
        if not rows: return
        keys_c = []
        for r in rows:
            for k in r.keys():
                if k not in keys_c: keys_c.append(k)
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys_c)
            w.writeheader()
            for r in rows:
                w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

    write_csv(f"{DATA}/eq_summary.csv", eq_rows)
    write_csv(f"{DATA}/cooling_Tf.csv", cool_tf)
    write_csv(f"{DATA}/liquid_cooled_heat.csv", lc_rows)
    write_csv(f"{DATA}/liquid_cooled_ramps.csv", ramp_rows)
    write_csv(f"{DATA}/swap_bridge_heat.csv", bridge_rows)
    write_csv(f"{DATA}/convergence_checks.csv", conv_rows)
    with open(f"{DATA}/s4_profiles.json", "w") as f:
        json.dump(dict(eq=eq_s4_dump, bridge=bridge_s4_dump, conv=conv_s4_dump), f)
    with open(f"{DATA}/grid_sensitivity.json", "w") as f:
        json.dump(grid_sens_dump, f, indent=2)

    # Also copy compact snapshot(s) if reasonable size? (N=16384 snap is ~600 KB, N=4096 ~150 KB)
    for fn in ["heat_gc1e-04_Th0.14_s11_snap_xl05.csv",
               "heat_Tf0.070_Th0.14_s1_snap_xl05.csv",
               "heat_Tf0.035_Th0.16_s1_snap_xl05.csv",
               "heat_Tf0.035_Th0.155_s1_snap_xl05.csv",
               "fs_N16384_Tf0.035_Th0.16_snap_xl05.csv"]:
        src = f"{PROD}/{fn}"
        if os.path.exists(src):
            import shutil
            shutil.copy2(src, f"{DATA}/{fn}")

    print("Wrote all tables to", DATA)
    print("\n=== FICTIVE TEMPERATURES T_f(gamma_c) ===")
    for c in cool_tf:
        print(f"  gc={c['gamma_c']:.1e} n={c['n_seeds']} | Tf(rho)={c['Tf_rho']:.4f}+-{c['Tf_rho_sd']:.4f} | Tf(PE)={c['Tf_pe']:.4f}+-{c['Tf_pe_sd']:.4f} | rho(0.035)={c['rho_0035']:.5f} PE(0.035)={c['pe_0035']:.5f}")

    print("\n=== SWAP STABILITY BRIDGE ===")
    for r in bridge_rows:
        print(f"  {r['label']:22s} n={r['n_runs']} | t12={r['t12_mean']:7.1f} t99={r['t99_mean']:7.1f} r={r['t99_over_t12']:4.2f} S_B={r['S_B']:5.1f} S_cr={r['S_cr']:6.1f} n={r['n_av_mean']:4.2f} | "
              f"xi4s0={r['xi4_s0_q1p5']:5.2f} xi4sub={r['xi4_sub_q1p5']:6.2f} xie={r['xi_e']:4.2f} ltr={r['l_tr']:5.2f} (x{r['ratio_ltr_eq']:.2f}) Lp05={r['Lp_05']:5.2f} | v2={r['v2']:.4f} ec={r['ell_c']:.1f}")

    print("\n=== CONVERGENCE CHECKS ===")
    for r in conv_rows:
        def fmt(v, w=5, d=2):
            return f"{v:{w}.{d}f}" if (v is not None and math.isfinite(v)) else f"{'nan':>{w}}"
        print(f"  {r['label']:28s} | t12={fmt(r['t12_mean'],7,1)} t99={fmt(r['t99_mean'],7,1)} n={fmt(r['n_av_mean'],4,2)} | q0={fmt(r['q_min'],5,3)} xi4s0={fmt(r['xi4_s0_q1p5'],6,2)} xi4sub={fmt(r['xi4_sub_q1p5'],6,2)} xie={fmt(r['xi_e'],5,2)} ll={fmt(r['l_liq'],5,2)} lg={fmt(r['l_gla'],5,2)} Lp05={fmt(r['Lp_05'],5,2)}")


if __name__ == "__main__":
    main()
