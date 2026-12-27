#!/usr/bin/env python3
"""
run_analysis.py -- Generates all summary CSV/JSON tables, convergence checks,
MC stress tables, 2D-vs-1D GW comparisons, and matplotlib figures for PC-012163.
"""
import os, sys, json, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analyze_all import (
    bpl, fit_bpl, fit_power_law, sod_exact, load_ts,
    jinno_2019_d3, load_Tplus_bin, gw_spectrum_from_Tplus,
    radial_model_Tplus_2bubble, radial_model_2208_2bubble,
    export_stress_table, load_real_matrix, fit_bpl_bootstrap,
    fit_bpl_paired_diff, DATA_DIR, PLOT_DIR
)

R1D = os.path.join(DATA_DIR, "r1d_ts")
R2D = os.path.join(DATA_DIR, "r2d_ts")
RMC = os.path.join(DATA_DIR, "rmc")

def analyze_1d():
    out = {"validation": {}, "convergence": [], "a100_conv": [], "ambient": [], "wake": [], "planar_col": [], "swpulse": []}

    # 1. Validation: Sod shock tube
    for tag in ["val_sod_hlle_mc", "val_sod_kt_weno5"]:
        p = f"{R1D}/{tag}.final.dat"
        if not os.path.exists(p): continue
        d = np.loadtxt(p)
        we, ve, info = sod_exact(d[:, 0], 0.4)
        out["validation"][tag] = dict(
            L1_w_rel=float(np.mean(np.abs(d[:, 1] - we) / we)),
            L1_v=float(np.mean(np.abs(d[:, 2] - ve))),
            exact=info
        )

    # 2. Validation: Active single_sph_det preservation over 2x expansion
    det_rows = []
    for tag, dx in [("val_det_1e3", 1e-3), ("val_det_5e4", 5e-4), ("val_det_2p5e4", 2.5e-4)]:
        p = f"{R1D}/{tag}.ts.dat"
        if not os.path.exists(p): continue
        hdr, d = load_ts(p)
        det_rows.append(dict(
            tag=tag, dx=dx,
            Sig_over_t_t1=float(d[0, 6] / d[0, 0]),
            Sig_over_t_t2=float(d[-1, 6] / d[-1, 0]),
            Sig_err_pct=float(100.0 * (d[-1, 6]/d[-1, 0] - d[0, 6]/d[0, 0]) / (d[0, 6]/d[0, 0])),
            Irr_over_r3_t1=float(d[0, 7] / d[0, 2]**3),
            Irr_over_r3_t2=float(d[-1, 7] / d[-1, 2]**3),
            Irr_err_pct=float(100.0 * (d[-1, 7]/d[-1, 2]**3 - d[0, 7]/d[0, 2]**3) / (d[0, 7]/d[0, 2]**3)),
            r_pk_over_t_t2=float(d[-1, 2] / d[-1, 0]),
            vw_exact=float(hdr["vw"]),
            v_pk_t1=float(d[0, 3]), v_pk_t2=float(d[-1, 3]),
            Trr_t1=float(d[0, 1]), Trr_t2=float(d[-1, 1]),
        ))
    out["validation"]["single_sph_det"] = det_rows

    def summarize_sph(tag):
        p = f"{R1D}/{tag}.ts.dat"
        if not os.path.exists(p): return None
        hdr, d = load_ts(p)
        t, Trr, rp, vp, gp, wp, Sig, Irr, rc, rs, fwhm, E, K, S = [d[:, i] for i in range(14)]
        dE_rel = float(np.max(np.abs(E - E[0])) / max(1e-30, abs(E[0])))
        # Fits over [1.05, 1.5], [1.5, 2.5], [2.0, t_end]
        res = dict(
            tag=tag, mode=hdr.get("mode"), alpha=hdr.get("alpha"), gamma_w=hdr.get("gamma_w"),
            cs2=hdr.get("cs2"), dx=hdr.get("dx"), cfl=hdr.get("cfl"),
            solver=hdr.get("solver"), recon=hdr.get("recon"), t_end=float(t[-1]),
            vw=hdr.get("vw"), vf=hdr.get("vf"), gf0=hdr.get("gf"), w0=hdr.get("w0"),
            sigma=hdr.get("sigma"), dE_rel=dE_rel,
            S_init=float(S[0]), S_end=float(S[-1]), S_ratio=float(S[-1]/max(1e-30, S[0])),
            Trr_init=float(Trr[0]), Trr_end=float(Trr[-1]),
            gp_init=float(gp[0]), gp_end=float(gp[-1]), gp_max=float(np.max(gp)),
            Sig_init=float(Sig[0]), Sig_end=float(Sig[-1]),
            Irr_init=float(Irr[0]), Irr_end=float(Irr[-1]), Irr_ratio=float(Irr[-1]/Irr[0]),
            fwhm_init=float(fwhm[0]), fwhm_end=float(fwhm[-1]),
            rs_end=float(rs[-1]),
            vs_late=float((rs[-1] - rs[max(0, int(0.75*len(rs)))]) / max(1e-12, t[-1] - t[max(0, int(0.75*len(t)))])),
        )
        for name, a, b in [
            ("win18", 1.05, 1.8),
            ("w1", 1.05, 1.5), ("w2", 1.5, 2.0), ("w3", 2.0, 2.5), ("w4", 2.5, 3.5),
            ("c28", 1.05, 2.8),
            ("early", 1.05, 1.5), ("mid", 1.5, 2.5), ("late", 2.0, float(t[-1])), ("full", 1.05, float(t[-1]))
        ]:
            if name in ("w1", "w2", "w3", "w4", "c28") and float(t[-1]) < b - 0.05:
                continue
            m = (t >= a) & (t <= min(b, float(t[-1])))
            if np.sum(m) >= 5:
                res[f"sTrr_{name}"] = fit_power_law(rp[m], Trr[m])[0]
                res[f"sSig_{name}"] = fit_power_law(rp[m], Sig[m])[0]
                res[f"sIrr_{name}"] = fit_power_law(rp[m], Irr[m])[0]
                res[f"xi_{name}"]   = 2.0 - res[f"sIrr_{name}"]
                res[f"xi_rc_{name}"] = 2.0 - fit_power_law(rc[m], Irr[m])[0]
                res[f"sf_{name}"]   = res[f"sIrr_{name}"] - 3.0
                res[f"su2_{name}"]  = fit_power_law(t[m], np.maximum(1e-12, gp[m]**2 - 1.0))[0]
                res[f"sfwhm_{name}"] = fit_power_law(rp[m], np.maximum(1e-8, fwhm[m]))[0]
        # Value at t=1.5 and t=2.0 for crisp convergence table
        for tq in [1.2, 1.5, 1.8, 2.0, 2.5, 3.0]:
            if t[-1] >= tq - 1e-3:
                i = np.argmin(np.abs(t - tq))
                res[f"Trr_t{tq}"] = float(Trr[i])
                res[f"Sig_t{tq}"] = float(Sig[i])
                res[f"Irr_t{tq}"] = float(Irr[i])
                res[f"gp_t{tq}"]  = float(gp[i])
                res[f"fwhm_t{tq}"] = float(fwhm[i])
                res[f"rs_t{tq}"]  = float(rs[i])
        return res

    # 3. Convergence tables
    for tag in ["conv_amb_4e4", "conv_amb_2e4", "conv_amb_1e4", "conv_amb_5e5",
                "conv_amb_cfl015", "conv_amb_kt", "conv_amb_weno5"]:
        r = summarize_sph(tag)
        if r: out["convergence"].append(r)
    for tag in ["conv_a100_2e4", "conv_a100_1e4", "conv_a100_5e5", "conv_a100_2p5e5"]:
        r = summarize_sph(tag)
        if r: out["a100_conv"].append(r)

    # 4. Physics scans
    for p in sorted(glob.glob(f"{R1D}/amb_*.ts.dat")):
        r = summarize_sph(os.path.basename(p).replace(".ts.dat", ""))
        if r: out["ambient"].append(r)
    for p in sorted(glob.glob(f"{R1D}/wake_*.ts.dat")):
        r = summarize_sph(os.path.basename(p).replace(".ts.dat", ""))
        if r: out["wake"].append(r)
    for p in sorted(glob.glob(f"{R1D}/swpulse_*.ts.dat")):
        r = summarize_sph(os.path.basename(p).replace(".ts.dat", ""))
        if r: out["swpulse"].append(r)

    # 5. Planar head-on thin-shell collisions (track dip/re-acceleration!)
    def summarize_pcol(tag):
        p = f"{R1D}/{tag}.ts.dat"
        if not os.path.exists(p): return None
        hdr, d = load_ts(p)
        t, Trr, rp, vp, gp, wp, Sig, Irr, rc, rs, fwhm, E, K, S = [d[:, i] for i in range(14)]
        imin = int(np.argmin(Sig[:len(Sig)//2]))
        m_post = t >= 1.5
        return dict(
            tag=tag, mode=hdr.get("mode"), alpha=hdr.get("alpha"), gamma_w=hdr.get("gamma_w"),
            cs2=hdr.get("cs2"), dx=hdr.get("dx"), t_end=float(t[-1]),
            dE_rel=float(np.max(np.abs(E - E[0])) / max(1e-30, abs(E[0]))),
            Trr_init=float(Trr[0]), Trr_post_end=float(Trr[-1]),
            Trr_ratio=float(Trr[-1]/Trr[0]),
            Sig_init=float(Sig[0]), Sig_min=float(Sig[imin]), t_min=float(t[imin]),
            Sig_min_frac=float(Sig[imin]/Sig[0]),
            w_slab_max=float(np.max(wp)), w_init=float(wp[0]),
            w_compression=float(np.max(wp)/wp[0]),
            Sig_end=float(Sig[-1]), Sig_recovery=float(Sig[-1]/Sig[0]),
            gp_init=float(gp[0]), gp_end=float(gp[-1]),
            fwhm_init=float(fwhm[0]), fwhm_end=float(fwhm[-1]),
            fwhm_ratio=float(fwhm[-1]/max(1e-12, fwhm[0])),
            S_init=float(S[0]), S_end=float(S[-1]), S_jump_pct=float(100*(S[-1]-S[0])/S[0]),
            vs_post=float((rs[-1] - rs[m_post][0])/(t[-1] - t[m_post][0])) if np.sum(m_post)>=2 else np.nan,
        )

    for tag in ["conv_pthin_4e4", "conv_pthin_2e4", "conv_pthin_1e4", "conv_pthin_5e5",
                "pthin_a1_g10_c3", "pthin_a3_g10_c3", "pthin_a10_g20_c3", "pthin_a20_g50_c3",
                "pthin_a30_g50_c3", "pthin_a100_g50_c3", "pthin_a10_g20_c4",
                "pthin_asym_a10", "pcol_a10_g20_c3"]:
        r = summarize_pcol(tag)
        if r:
            lp = f"{R1D}/{tag}.left.dat"
            if os.path.exists(lp):
                dl = np.loadtxt(lp)
                # cols: t Trr_L x_pk_L v_pk_L g_pk_L Sig_L x_c_L fwhm_L
                r["left_shell"] = dict(
                    t_first=float(dl[0, 0]), Trr_init=float(dl[0, 1]), Trr_end=float(dl[-1, 1]),
                    gp_first=float(dl[0, 4]), gp_end=float(dl[-1, 4]),
                    Sig_end=float(dl[-1, 5]), fwhm_end=float(dl[-1, 7]),
                )
            out["planar_col"].append(r)

    # 6. Compare amb_a20_g50_c3 & amb_a100_g50_c3 against Jinno et al. (1905.00899) Eqs. (4.37)-(4.39)
    jcomp = {}
    for tag in ["amb_a10_g20_c3", "amb_a20_g50_c3", "amb_a30_g50_c3", "amb_a100_g50_c3"]:
        p = f"{R1D}/{tag}.ts.dat"
        if not os.path.exists(p): continue
        hdr, d = load_ts(p)
        t = d[:, 0]
        # rho0/sigma = (3/4)/sigma (since w+=1 => rho0=3/4)
        rho0_sig = 0.75 / hdr["sigma"]
        pred = jinno_2019_d3(t, t[0], rho0_sig, hdr["gf"])
        i2 = np.argmin(np.abs(t - 2.0))
        i3 = np.argmin(np.abs(t - min(3.0, t[-1])))
        jcomp[tag] = dict(
            t2=float(t[i2]), gp_sim_t2=float(d[i2, 4]), gp_jinno_t2=float(pred["gp"][i2]),
            Trr_sim_t2=float(d[i2, 1]), Trr_jinno_t2=float(pred["Trr_wplus"][i2]),
            t3=float(t[i3]), gp_sim_t3=float(d[i3, 4]), gp_jinno_t3=float(pred["gp"][i3]),
            Trr_sim_t3=float(d[i3, 1]), Trr_jinno_t3=float(pred["Trr_wplus"][i3]),
        )
    out["jinno_1905_comparison"] = jcomp

    with open(f"{DATA_DIR}/summary_1d.json", "w") as f:
        json.dump(out, f, indent=2)
    return out

def analyze_mc():
    out = {
        "table1_repro": [], "table1_hires_L16": [], "hires_L16_measured": [],
        "paired_significance_L16": {}, "convergence": [], "convergence_paired": [],
        "measured_ambient": [], "measured_wake": [], "measured_swpulse": []
    }
    ref = {
        "env":     (3.78, 3.08, 0.98, 1.91, 1.33, 3.8),
        "xi2_v1":  (5.94, 1.03, 1.87, 1.39, 0.57, 4.0),
        "xi3_v1":  (5.14, 2.36, 2.36, 3.69, 0.66, 4.0),
        "xi2_vcs": (3.36, 1.00, 1.39, 0.71, 0.44, 3.8),
        "xi3_vcs": (3.64, 2.02, 1.38, 1.48, 0.44, 3.8),
    }
    def parse_mc(path, wmax=3.8):
        if not os.path.exists(path): return None
        hdr = {}
        with open(path) as f:
            for line in f:
                if not line.startswith('#'): break
                for tok in line[1:].split():
                    if '=' in tok:
                        k, v = tok.split('=', 1)
                        try: hdr[k] = float(v)
                        except ValueError: hdr[k] = v
        d = np.loadtxt(path)
        w, S, sem = d[:, 0], d[:, 1], d[:, 3]
        fit = fit_bpl(w, S, sem, wmin=0.03, wmax=wmax)
        m = (w >= 0.03) & (w <= wmax)
        I_clean = float(np.trapezoid(S[m], np.log(w[m])))
        wf = np.geomspace(1e-3, 1e3, 2000)
        Sf = bpl(wf, fit["A"], fit["a"], fit["b"], fit["c"], fit["wp"])
        I_bpl = float(np.trapezoid(Sf, np.log(wf)))
        return dict(file=os.path.basename(path), hdr=hdr, fit=fit, I_clean=I_clean, I_bpl=I_bpl)

    for k, r in ref.items():
        res = parse_mc(f"{RMC}/t1_{k}.dat", wmax=r[5])
        if res:
            res["ref_2208"] = dict(A100=r[0], a=r[1], b=r[2], c=r[3], wp=r[4])
            out["table1_repro"].append(res)

    # High-resolution L=16 paired runs (with bootstrap errors & geometric-mean diagnostic)
    for k in ["env", "xi2_v1", "xi3_v1", "xi2_vcs", "xi3_vcs", "amb_a20", "amb_a100", "wake_a100", "pkproxy_a20"]:
        rp = f"{RMC}/hires_L16_{k}.real.dat"
        dp = f"{RMC}/hires_L16_{k}.dat"
        if not os.path.exists(rp): continue
        w, M = load_real_matrix(rp)
        entry = {"name": k, "file": os.path.basename(dp), "n_real": int(M.shape[0]), "fits": {}}
        for wm in [3.8, 6.0, 8.0, 10.0]:
            fb = fit_bpl_bootstrap(w, M, wmin=0.03, wmax=wm, n_boot=300)
            entry["fits"][f"wmax_{wm:.1f}"] = fb
        # Also geometric-mean fit at wmax=8.0 (log-space ensemble fit)
        Sg = np.exp(np.mean(np.log(M), axis=0))
        seg = Sg * np.std(np.log(M), axis=0, ddof=1) / np.sqrt(M.shape[0])
        entry["fit_geom_wmax_8.0"] = fit_bpl(w, Sg, seg, wmin=0.03, wmax=8.0)
        if k in ref:
            r = ref[k]
            entry["ref_2208"] = dict(A100=r[0], a=r[1], b=r[2], c=r[3], wp=r[4])
            out["table1_hires_L16"].append(entry)
        else:
            out["hires_L16_measured"].append(entry)

    # Paired significance tests at L=16 vs xi3_v1
    xi3_rp = f"{RMC}/hires_L16_xi3_v1.real.dat"
    if os.path.exists(xi3_rp):
        w, M_xi3 = load_real_matrix(xi3_rp)
        for tgt in ["amb_a20", "amb_a100", "wake_a100", "pkproxy_a20"]:
            tp = f"{RMC}/hires_L16_{tgt}.real.dat"
            if not os.path.exists(tp): continue
            _, M_t = load_real_matrix(tp)
            out["paired_significance_L16"][f"{tgt}_minus_xi3_v1"] = {
                f"wmax_{wm:.1f}": fit_bpl_paired_diff(w, M_t, M_xi3, wmin=0.03, wmax=wm, n_boot=400)
                for wm in [3.8, 8.0, 10.0]
            }

    # New paired convergence runs (conv2_*.dat)
    for p in sorted(glob.glob(f"{RMC}/conv2_*.dat")):
        if p.endswith(".real.dat"): continue
        rp = p[:-4] + ".real.dat"
        if os.path.exists(rp):
            w, M = load_real_matrix(rp)
            row = {"file": os.path.basename(p), "n_real": int(M.shape[0])}
            for wm in [3.8, 8.0]:
                row[f"wmax_{wm:.1f}"] = fit_bpl_bootstrap(w, M, wmin=0.03, wmax=wm, n_boot=80)
            out["convergence_paired"].append(row)

    for p in sorted(glob.glob(f"{RMC}/conv_*.dat")):
        res = parse_mc(p, wmax=3.8)
        if res: out["convergence"].append(res)

    for p in sorted(glob.glob(f"{RMC}/meas_amb_*.dat")):
        res = parse_mc(p, wmax=3.8)
        if res: out["measured_ambient"].append(res)

    for p in sorted(glob.glob(f"{RMC}/meas_wake_*.dat")):
        res = parse_mc(p, wmax=3.8)
        if res: out["measured_wake"].append(res)

    for p in sorted(glob.glob(f"{RMC}/meas_swp_*.dat")):
        res = parse_mc(p, wmax=3.8)
        if res: out["measured_swpulse"].append(res)

    with open(f"{DATA_DIR}/summary_mc.json", "w") as f:
        json.dump(out, f, indent=2)
    return out

def analyze_2d():
    out = {"runs": []}
    for p in sorted(glob.glob(f"{R2D}/*.ts.dat")):
        tag = os.path.basename(p).replace(".ts.dat", "")
        tp_path = f"{R2D}/{tag}.Tplus.bin"
        hdr, d = load_ts(p)
        t, E, Pz, K, Q, S, Tmax, rmax, zmax, gmax = [d[:, i] for i in range(10)]
        dE = float(np.max(np.abs(E - E[0])) / max(1e-30, abs(E[0])))
        row = dict(
            tag=tag, mode=hdr.get("mode"), alpha=hdr.get("alpha"), gamma_w=hdr.get("gamma_w"),
            cs2=hdr.get("cs2"), Nr=hdr.get("Nr"), Nz=hdr.get("Nz"), solver=hdr.get("solver"),
            t_end=float(t[-1]), dE_rel=dE, K_init=float(K[0]), K_end=float(K[-1]),
            S_init=float(S[0]), S_end=float(S[-1]),
            Tmax_init=float(Tmax[0]), Tmax_end=float(Tmax[-1]),
            Q_peak_abs=float(np.max(np.abs(Q))),
        )
        if os.path.exists(tp_path):
            kgrid, gl_x, gl_w, times, Tp = load_Tplus_bin(tp_path)
            s_raw, s_win = gw_spectrum_from_Tplus(kgrid, gl_w, times, Tp, t_start=1.0, t_end=t[-1])
            row["E_gw_raw"] = float(np.trapezoid(s_raw, np.log(kgrid)))
            row["E_gw_win"] = float(np.trapezoid(s_win, np.log(kgrid)))
            ik_p = int(np.argmax(s_win))
            row["k_peak"] = float(kgrid[ik_p])
            row["spec_peak"] = float(s_win[ik_p])
            if hdr.get("mode") == "single_2d":
                row["max_Tp_over_K"] = float(np.max(np.abs(Tp)) / np.max(K))
                ik1 = int(np.argmin(np.abs(kgrid - 1.0)))
                row["max_Tp_k1_over_K"] = float(np.max(np.abs(Tp[:, ik1, :])) / np.max(K))
            elif hdr.get("mode") == "two_active":
                vw_e = float(hdr["vw"])
                a = int(round(hdr["alpha"])); g = int(round(hdr["gamma_w"]))
                c_tag = "c4" if abs(hdr["cs2"] - 0.25) < 0.01 else "c3"
                ts1_path = f"{R1D}/amb_a{a}_g{g}_{c_tag}.ts.dat"
                I0 = float(np.loadtxt(ts1_path)[0, 7]) if os.path.exists(ts1_path) else float(K[0] / (8.0 * np.pi))
                R_act = vw_e * times
                I_act = I0 * (vw_e * times) ** 3
                Tp_env = radial_model_Tplus_2bubble(kgrid, gl_x, times, R_act, I_act)
                er_raw, er_win = gw_spectrum_from_Tplus(kgrid, gl_w, times, Tp_env, t_start=1.0, t_end=t[-1])
                row["E_gw_env1d_win"] = float(np.trapezoid(er_win, np.log(kgrid)))
                row["ratio_2d_to_env1d"] = float(row["E_gw_win"] / max(1e-30, row["E_gw_env1d_win"]))
                row["k_peak_env1d"] = float(kgrid[np.argmax(er_win)])
                row["spec_peak_env1d"] = float(np.max(er_win))
                np.savetxt(
                    f"{DATA_DIR}/spec2d_{tag}.csv",
                    np.column_stack([kgrid, s_raw, s_win, er_raw, er_win]),
                    delimiter=",", header="kRc,spec2d_raw,spec2d_win,env1d_act_raw,env1d_act_win", comments=""
                )
            else:
                a = int(round(hdr["alpha"])); g = int(round(hdr["gamma_w"]))
                c_tag = "c4" if abs(hdr["cs2"] - 0.25) < 0.01 else "c3"
                ts1_path = f"{R1D}/amb_a{a}_g{g}_{c_tag}.ts.dat"
                if os.path.exists(ts1_path):
                    _, d1 = load_ts(ts1_path)
                    R_t = np.interp(times, d1[:, 0], d1[:, 8])
                    I_t = np.interp(times, d1[:, 0], d1[:, 7])
                    # 2-bubble radial envelope (uncollided cap zeroed in overlap)
                    Tp_env = radial_model_Tplus_2bubble(kgrid, gl_x, times, R_t, I_t)
                    er_raw, er_win = gw_spectrum_from_Tplus(kgrid, gl_w, times, Tp_env, t_start=1.0, t_end=t[-1])
                    row["E_gw_env1d_win"] = float(np.trapezoid(er_win, np.log(kgrid)))
                    row["ratio_2d_to_env1d"] = float(row["E_gw_win"] / max(1e-30, row["E_gw_env1d_win"]))
                    row["k_peak_env1d"] = float(kgrid[np.argmax(er_win)])
                    row["spec_peak_env1d"] = float(np.max(er_win))
                    # 2-bubble LV23 radial pass-through model: uncollided R=t, I=I_t; collided xi=3 (I~R^-1), v=1
                    tau_tab = np.linspace(1.0, 4.0, 301)
                    R_post = tau_tab
                    I_post = tau_tab ** (-1.0)
                    R_lv = times / times[0]
                    I_lv = np.interp(times, d1[:, 0], d1[:, 7])
                    Tp_lv = radial_model_2208_2bubble(kgrid, gl_x, times, R_lv, I_lv, R_post, I_post, tau_tab)
                    lv_raw, lv_win = gw_spectrum_from_Tplus(kgrid, gl_w, times, Tp_lv, t_start=1.0, t_end=t[-1])
                    row["E_gw_lv23_win"] = float(np.trapezoid(lv_win, np.log(kgrid)))
                    row["ratio_2d_to_lv23"] = float(row["E_gw_win"] / max(1e-30, row["E_gw_lv23_win"]))
                    row["k_peak_lv23"] = float(kgrid[np.argmax(lv_win)])
                    row["spec_peak_lv23"] = float(np.max(lv_win))
                    np.savetxt(
                        f"{DATA_DIR}/spec2d_{tag}.csv",
                        np.column_stack([kgrid, s_raw, s_win, er_raw, er_win, lv_raw, lv_win]),
                        delimiter=",", header="kRc,spec2d_raw,spec2d_win,env1d_raw,env1d_win,lv23_raw,lv23_win", comments=""
                    )
                else:
                    np.savetxt(
                        f"{DATA_DIR}/spec2d_{tag}.csv",
                        np.column_stack([kgrid, s_raw, s_win]),
                        delimiter=",", header="kRc,spec2d_raw,spec2d_win", comments=""
                    )
        else:
            csv_p = f"{DATA_DIR}/spec2d_{tag}.csv"
            if os.path.exists(csv_p):
                sc = np.loadtxt(csv_p, delimiter=",", skiprows=1)
                kgrid, s_raw, s_win = sc[:, 0], sc[:, 1], sc[:, 2]
                row["E_gw_raw"] = float(np.trapezoid(s_raw, np.log(kgrid)))
                row["E_gw_win"] = float(np.trapezoid(s_win, np.log(kgrid)))
                ik_p = int(np.argmax(s_win))
                row["k_peak"] = float(kgrid[ik_p])
                row["spec_peak"] = float(s_win[ik_p])
                if sc.shape[1] >= 5:
                    er_win = sc[:, 4]
                    row["E_gw_env1d_win"] = float(np.trapezoid(er_win, np.log(kgrid)))
                    row["ratio_2d_to_env1d"] = float(row["E_gw_win"] / max(1e-30, row["E_gw_env1d_win"]))
                    row["k_peak_env1d"] = float(kgrid[np.argmax(er_win)])
                    row["spec_peak_env1d"] = float(np.max(er_win))
                if sc.shape[1] >= 7:
                    lv_win = sc[:, 6]
                    row["E_gw_lv23_win"] = float(np.trapezoid(lv_win, np.log(kgrid)))
                    row["ratio_2d_to_lv23"] = float(row["E_gw_win"] / max(1e-30, row["E_gw_lv23_win"]))
                    row["k_peak_lv23"] = float(kgrid[np.argmax(lv_win)])
                    row["spec_peak_lv23"] = float(np.max(lv_win))
            elif os.path.exists(f"{DATA_DIR}/summary_2d.json"):
                prev = json.load(open(f"{DATA_DIR}/summary_2d.json")).get("runs", [])
                for pr in prev:
                    if pr.get("tag") == tag:
                        for kk in ("E_gw_raw", "E_gw_win", "k_peak", "spec_peak", "max_Tp_over_K", "max_Tp_k1_over_K"):
                            if kk in pr: row[kk] = pr[kk]
        out["runs"].append(row)
    with open(f"{DATA_DIR}/summary_2d.json", "w") as f:
        json.dump(out, f, indent=2)
    return out

def make_plots(s1, smc, s2):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: 1D ambient vs wake vs Jinno 1905.00899 at alpha=20, gamma_w=50
    p_amb = f"{R1D}/amb_a20_g50_c3.ts.dat"
    p_wk  = f"{R1D}/wake_a20_g50_c3.ts.dat"
    if os.path.exists(p_amb) and os.path.exists(p_wk):
        ha, da = load_ts(p_amb)
        hw, dw = load_ts(p_wk)
        pred = jinno_2019_d3(da[:, 0], da[0, 0], 0.75/ha["sigma"], ha["gf"])
        fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0))
        ax[0].loglog(da[:, 2], da[:, 1]/da[0, 1], label=r"Ambient $w_+$ ($T_{rr}^{\rm peak}$)")
        ax[0].loglog(dw[:, 2], dw[:, 1]/dw[0, 1], label=r"Wake $w_0$ ($T_{rr}^{\rm peak}$)")
        ax[0].loglog(da[:, 2], pred["Trr_wplus"]/pred["Trr_wplus"][0], "--", label="Jinno+19 (1905.00899)")
        ax[0].loglog(da[:, 2], (da[:, 2])**(-3), ":", color="k", label=r"$r^{-3}$ (2208.11697)")
        ax[0].loglog(da[:, 2], (da[:, 2])**(-6), "-.", color="gray", label=r"$r^{-6}$ (BM limit)")
        ax[0].set_xlabel(r"$r_{\rm peak}/R_c$"); ax[0].set_ylabel(r"$T_{rr}^{\rm peak}(t)/T_{rr}^{\rm peak}(R_c)$")
        ax[0].set_title(r"Peak stress ($\alpha=20,\gamma_w=50$)"); ax[0].legend(fontsize=7.5)

        ax[1].loglog(da[:, 2], (da[:, 7]/da[:, 2]**2)/(da[0, 7]/da[0, 2]**2), label=r"Ambient: $I_{rr}/r^2$")
        ax[1].loglog(dw[:, 2], (dw[:, 7]/dw[:, 2]**2)/(dw[0, 7]/dw[0, 2]**2), label=r"Wake: $I_{rr}/r^2$")
        ax[1].loglog(da[:, 2], (da[:, 2])**(-2), "--", color="tab:green", label=r"$r^{-2}$ (bulk flow)")
        ax[1].loglog(da[:, 2], (da[:, 2])**(-3), ":", color="k", label=r"$r^{-3}$ (2208.11697)")
        ax[1].set_xlabel(r"$r_{\rm peak}/R_c$"); ax[1].set_ylabel(r"Normalized column stress $I_{rr}/r^2$")
        ax[1].set_title(r"GW-relevant column stress"); ax[1].legend(fontsize=8)

        ax[2].plot(da[:, 0], da[:, 4], label=r"Ambient $\gamma_{\rm peak}$")
        ax[2].plot(dw[:, 0], dw[:, 4], label=r"Wake $\gamma_{\rm peak}$")
        ax[2].plot(da[:, 0], pred["gp"], "--", label="Jinno+19 (1905.00899)")
        ax[2].set_xlabel(r"$t/R_c$"); ax[2].set_ylabel(r"$\gamma_{\rm peak}$")
        ax[2].set_title(r"Shock Lorentz factor"); ax[2].legend(fontsize=8)
        plt.tight_layout(); plt.savefig(f"{PLOT_DIR}/fig1_sph_decay_a20.png", dpi=150); plt.close()

    # Fig 2: Planar head-on thin-shell collision (alpha=10, gw=20)
    pp = f"{R1D}/pthin_a10_g20_c3.ts.dat"
    if os.path.exists(pp):
        _, dp = load_ts(pp)
        fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0))
        ax[0].plot(dp[:, 0], dp[:, 6]/dp[0, 6], label=r"$\Sigma_{xx}/\Sigma_{xx}(0)$")
        ax[0].plot(dp[:, 0], dp[:, 4]/dp[0, 4], label=r"$\gamma_{\rm peak}/\gamma_0$")
        ax[0].set_xlabel(r"$t/R_c$"); ax[0].set_title("1D collision: stress & boost"); ax[0].legend()
        ax[1].semilogy(dp[:, 0], dp[:, 1], label=r"$T_{xx}^{\rm peak}$")
        ax[1].semilogy(dp[:, 0], dp[:, 5], label=r"$w_{\rm peak}$")
        ax[1].set_xlabel(r"$t/R_c$"); ax[1].set_title("Compression slab & re-expansion"); ax[1].legend()
        ax[2].plot(dp[:, 0], dp[:, 10]/dp[0, 10], label=r"FWHM / FWHM$_0$")
        ax[2].plot(dp[:, 0], dp[:, 13]/dp[0, 13], label=r"$S_{\rm tot} / S_0$")
        ax[2].set_xlabel(r"$t/R_c$"); ax[2].set_title("Broadening & entropy jump"); ax[2].legend()
        plt.tight_layout(); plt.savefig(f"{PLOT_DIR}/fig2_planar_collision_a10.png", dpi=150); plt.close()

    # Fig 3: Multi-bubble thin-shell GW spectra (High-res L=16 Table 1 vs 2208.11697, and measured vs prescribed)
    fig, ax = plt.subplots(1, 2, figsize=(12.2, 4.6))
    ref_curves = {
        "env":     (0.0378, 3.08, 0.98, 1.91, 1.33, "tab:blue", "Envelope"),
        "xi2_v1":  (0.0594, 1.03, 1.87, 1.39, 0.57, "tab:orange", r"$R^{-2},v=1$ (bulk)"),
        "xi3_v1":  (0.0514, 2.36, 2.36, 3.69, 0.66, "tab:green", r"$R^{-3},v=1$ (LV23)"),
        "xi3_vcs": (0.0364, 2.02, 1.38, 1.48, 0.44, "tab:red", r"$R^{-3},v=c_s$"),
    }
    w_ref = np.geomspace(0.03, 8.5, 200)
    for k, (A, a, b, c, wp, col, lbl) in ref_curves.items():
        p = f"{RMC}/hires_L16_{k}.dat"
        if not os.path.exists(p): p = f"{RMC}/t1_{k}.dat"
        if os.path.exists(p):
            d = np.loadtxt(p); m = d[:, 0] <= 8.5
            ax[0].loglog(d[m, 0], d[m, 1], "-", color=col, lw=1.8, label=lbl)
            ax[0].loglog(w_ref, bpl(w_ref, A, a, b, c, wp), "--", color=col, lw=1.0, alpha=0.7)
    ax[0].plot([], [], "k--", lw=1.0, alpha=0.7, label="2208.11697 Table 1")
    ax[0].set_xlabel(r"$2\pi f/\beta$"); ax[0].set_ylabel(r"$S_{\rm fluid}(f)$")
    ax[0].set_title(r"Prescribed models ($L\beta=16, n_\Omega=6000$) vs 2208.11697"); ax[0].legend(fontsize=7.5)

    for p, lbl, ls, col in [
        (f"{RMC}/hires_L16_xi3_v1.dat", r"Prescribed $R^{-3}, v=1$", ":", "tab:blue"),
        (f"{RMC}/hires_L16_xi2_v1.dat", r"Bulk $R^{-2}, v=1$", "--", "tab:orange"),
        (f"{RMC}/hires_L16_pkproxy_a20.dat", r"Peak proxy ($\alpha=20$)", "-.", "tab:green"),
        (f"{RMC}/hires_L16_amb_a20.dat", r"Measured amb $\alpha=20$", "-", "tab:purple"),
        (f"{RMC}/hires_L16_amb_a100.dat", r"Measured amb $\alpha=100$", "-", "tab:brown"),
        (f"{RMC}/hires_L16_wake_a100.dat", r"Measured wake $\alpha=100$", "-.", "tab:red"),
    ]:
        if os.path.exists(p):
            d = np.loadtxt(p); m = d[:, 0] <= 8.5
            ax[1].loglog(d[m, 0], d[m, 1], ls, color=col, lw=1.7, label=lbl)
    w_lisa = np.geomspace(0.03, 8.5, 200)
    n1, n2, a1, wb = 2.4, -2.4, 1.2, 0.69
    S_lisa = 0.050 * (w_lisa / wb)**n1 * (0.5 + 0.5 * (w_lisa / wb)**a1)**((n2 - n1) / a1)
    ax[1].loglog(w_lisa, S_lisa, "k--", lw=1.2, alpha=0.75, label=r"2403.03723 ($n_{1,2}=\pm 2.4, a_1=1.2$)")
    ax[1].set_xlabel(r"$2\pi f/\beta$"); ax[1].set_ylabel(r"$S_{\rm fluid}(f)$")
    ax[1].set_title(r"Paired measured-hydro vs prescribed ($L\beta=16$)"); ax[1].legend(fontsize=7.2, ncol=1)
    plt.tight_layout(); plt.savefig(f"{PLOT_DIR}/fig3_mc_gw_spectra.png", dpi=150); plt.close()

    # Fig 4: 2D Axisymmetric 2-bubble GW spectrum vs 1D radial envelope & LV23
    p2 = f"{DATA_DIR}/spec2d_conv_a1g5_1152.csv"
    if not os.path.exists(p2): p2 = f"{DATA_DIR}/spec2d_conv_a1g5_768.csv"
    if os.path.exists(p2):
        d = np.loadtxt(p2, delimiter=",", skiprows=1)
        fig, ax = plt.subplots(1, 2, figsize=(11.8, 4.3))
        ax[0].loglog(d[:, 0], d[:, 2], "k-", lw=2, label="2D axisym hydro (HLLC, finest)")
        for fn, lbl, ls in [
            (f"{DATA_DIR}/spec2d_conv_a1g5_384.csv", r"2D $384\times 512$", ":"),
            (f"{DATA_DIR}/spec2d_chk_a1g5_hlle.csv", r"2D $768\times 1024$ (HLLE)", "--"),
        ]:
            if os.path.exists(fn):
                dd = np.loadtxt(fn, delimiter=",", skiprows=1)
                ax[0].loglog(dd[:, 0], dd[:, 2], ls, alpha=0.85, label=lbl)
        if d.shape[1] >= 5:
            ax[0].loglog(d[:, 0], d[:, 4], "-.", label="1D radial envelope (cap zeroed)")
        if d.shape[1] >= 7:
            ax[0].loglog(d[:, 0], d[:, 6], ":", color="tab:red", lw=1.6, label=r"1D LV23 ($\xi=3, v=1$)")
        ax[0].set_ylim(1e-6, 3e-2)
        ax[0].set_xlabel(r"$k R_c$"); ax[0].set_ylabel(r"$dE_{\rm GW}/d\ln k$ (arb. units)")
        ax[0].set_title(r"2-bubble GW ($\alpha=1,\gamma_w=5$)"); ax[0].legend(fontsize=7.5)
        sl_p = f"{R2D}/conv_a1g5_768.slice_2.dat"
        if os.path.exists(sl_p):
            hdr = open(sl_p).readline().split()
            nrs = int([x.split('=')[1] for x in hdr if x.startswith('nrs=')][0])
            nzs = int([x.split('=')[1] for x in hdr if x.startswith('nzs=')][0])
            dr = float([x.split('=')[1] for x in hdr if x.startswith('dr=')][0])
            dz = float([x.split('=')[1] for x in hdr if x.startswith('dz=')][0])
            sl = np.loadtxt(sl_p)
            Trr_map = sl[:, 3].reshape(nrs, nzs).T
            im = ax[1].imshow(np.log10(np.maximum(1e-3, Trr_map)), origin="lower",
                              extent=[0, nrs*dr, 0, nzs*dz], aspect="equal", cmap="inferno")
            plt.colorbar(im, ax=ax[1], label=r"$\log_{10}(w\gamma^2 v^2 / w_+)$")
            ax[1].set_xlabel(r"$r/R_c$"); ax[1].set_ylabel(r"$z/R_c$")
            ax[1].set_title(r"2D collision slice ($t \approx 1.8 R_c$)")
        plt.tight_layout(); plt.savefig(f"{PLOT_DIR}/fig4_2d_collision_gw.png", dpi=150); plt.close()

    # Fig 5: Convergence summary (1D a=10 & a=100, MC n_omega/L)
    from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
    fig, ax = plt.subplots(1, 3, figsize=(13.8, 4.1))
    c1 = [r for r in s1["convergence"] if r["tag"] in ("conv_amb_4e4","conv_amb_2e4","conv_amb_1e4","conv_amb_5e5")]
    if c1:
        dxs = np.array([r["dx"] for r in c1])
        ax[0].semilogx(dxs, [r["Irr_t1.8"]/c1[-1]["Irr_t1.8"] for r in c1], "o-", label=r"$I_{rr}(1.8)$")
        ax[0].semilogx(dxs, [r["Sig_t1.8"]/c1[-1]["Sig_t1.8"] for r in c1], "s-", label=r"$\Sigma_{rr}(1.8)$")
        ax[0].semilogx(dxs, [r["Trr_t1.8"]/c1[-1]["Trr_t1.8"] for r in c1], "^-", label=r"$T_{rr}^{\rm peak}(1.8)$")
        ax[0].axhline(1.0, color="k", ls=":", lw=0.8)
        ax[0].invert_xaxis(); ax[0].set_xlabel(r"$\Delta x / R_c$"); ax[0].set_ylabel("Ratio to finest grid")
        ax[0].xaxis.set_major_locator(FixedLocator([4e-4, 2e-4, 1e-4, 5e-5]))
        ax[0].xaxis.set_major_formatter(FixedFormatter([r"$4\!\times\!10^{-4}$", r"$2\!\times\!10^{-4}$", r"$10^{-4}$", r"$5\!\times\!10^{-5}$"]))
        ax[0].xaxis.set_minor_formatter(NullFormatter())
        ax[0].set_title(r"1D convergence ($\alpha=10,\gamma_w=20$)"); ax[0].legend(fontsize=8)
    ca = s1["a100_conv"]
    if ca:
        dxs = np.array([r["dx"] for r in ca])
        ax[1].semilogx(dxs, [r["Irr_end"]/ca[-1]["Irr_end"] for r in ca], "o-", label=r"$I_{rr}(1.15)$")
        ax[1].semilogx(dxs, [r["Sig_end"]/ca[-1]["Sig_end"] for r in ca], "s-", label=r"$\Sigma_{rr}(1.15)$")
        ax[1].semilogx(dxs, [r["Trr_end"]/ca[-1]["Trr_end"] for r in ca], "^-", label=r"$T_{rr}^{\rm peak}(1.15)$")
        ax[1].axhline(1.0, color="k", ls=":", lw=0.8)
        ax[1].invert_xaxis(); ax[1].set_xlabel(r"$\Delta x / R_c$"); ax[1].set_ylabel("Ratio to finest grid")
        ax[1].xaxis.set_major_locator(FixedLocator([2e-4, 1e-4, 5e-5, 2.5e-5]))
        ax[1].xaxis.set_major_formatter(FixedFormatter([r"$2\!\times\!10^{-4}$", r"$10^{-4}$", r"$5\!\times\!10^{-5}$", r"$2.5\!\times\!10^{-5}$"]))
        ax[1].xaxis.set_minor_formatter(NullFormatter())
        ax[1].set_title(r"1D $\alpha=100,\gamma_w=50$ (peak vs $I_{rr}$)"); ax[1].legend(fontsize=8)
    cp = {r["file"]: r for r in smc.get("convergence_paired", [])}
    nws_b = [1200, 2400, 4800, 9600]
    b_env = [cp[f"conv2_L12p5_nw{n}_c6_env.dat"]["wmax_8.0"]["b"] for n in nws_b if f"conv2_L12p5_nw{n}_c6_env.dat" in cp]
    b_xi3 = [cp[f"conv2_L12p5_nw{n}_c6_xi3_v1.dat"]["wmax_8.0"]["b"] for n in nws_b if f"conv2_L12p5_nw{n}_c6_xi3_v1.dat" in cp]
    b_amb = [cp[f"conv2_L12p5_nw{n}_c6_amb_a20.dat"]["wmax_8.0"]["b"] for n in nws_b if f"conv2_L12p5_nw{n}_c6_amb_a20.dat" in cp]
    if len(b_env) == len(nws_b) and len(b_xi3) == len(nws_b):
        ax[2].semilogx(nws_b, b_env, "o-", color="tab:blue", label=r"Envelope $b(n_\Omega)$")
        ax[2].axhline(0.98, color="tab:blue", ls=":", lw=0.9, alpha=0.8)
        ax[2].semilogx(nws_b, b_xi3, "s-", color="tab:green", label=r"$R^{-3},v=1$ $b(n_\Omega)$")
        ax[2].axhline(2.36, color="tab:green", ls=":", lw=0.9, alpha=0.8)
        if len(b_amb) == len(nws_b):
            ax[2].semilogx(nws_b, b_amb, "^-", color="tab:purple", label=r"Amb $\alpha=20$ $b(n_\Omega)$")
        ax[2].xaxis.set_major_locator(FixedLocator(nws_b))
        ax[2].xaxis.set_major_formatter(FixedFormatter(["1200", "2400", "4800", "9600"]))
        ax[2].xaxis.set_minor_formatter(NullFormatter())
        ax[2].set_xlabel(r"$n_\Omega$ rays/bubble ($L\beta=12.5$, cube6)")
        ax[2].set_ylabel(r"UV slope $b$ (fit $\omega \leq 8$)")
        ax[2].set_title(r"MC UV-aliasing convergence")
        ax[2].legend(fontsize=7.5, loc="center right")
    else:
        mc_nw = {r["file"]: r for r in smc["convergence"]}
        nws = [(160, "conv_nw160.dat"), (640, "conv_nw640.dat"), (1200, "conv_nw1200.dat"), (2400, "conv_nw2400.dat")]
        nws = [(n, mc_nw[k]["I_clean"]) for n, k in nws if k in mc_nw]
        if nws:
            ax[2].semilogx([x[0] for x in nws], [x[1] for x in nws], "o-", label=r"$I_{\rm clean}(n_\Omega)$")
            ax[2].axhline(nws[-1][1], color="k", ls=":", lw=0.8)
            ax[2].set_xlabel(r"$n_\Omega$ rays/bubble"); ax[2].set_ylabel(r"$\int_{0.03}^{3.8} S(w)\,d\ln w$")
            ax[2].set_title(r"MC convergence ($\xi=3, v=1$)"); ax[2].legend(fontsize=8)
    plt.tight_layout(); plt.savefig(f"{PLOT_DIR}/fig5_convergence_summary.png", dpi=150); plt.close()

    # Fig 6: Local decay exponent xi(R) across alpha & collapse vs gamma_peak
    fig, ax = plt.subplots(1, 2, figsize=(12.2, 4.4))
    bench_tags = [
        ("amb_a1_g10_c3", r"$\alpha=1$"),
        ("amb_a3_g10_c3", r"$\alpha=3$"),
        ("amb_a5_g8_c3", r"$\alpha=5$"),
        ("amb_a10_g20_c3", r"$\alpha=10$"),
        ("amb_a20_g50_c3", r"$\alpha=20$"),
        ("amb_a30_g50_c3", r"$\alpha=30$"),
        ("amb_a100_g50_c3", r"$\alpha=100$"),
    ]
    cmap = plt.cm.viridis(np.linspace(0.05, 0.92, len(bench_tags)))
    for (tag, lbl), col in zip(bench_tags, cmap):
        p = f"{R1D}/{tag}.ts.dat"
        if not os.path.exists(p): continue
        _, d = load_ts(p)
        t, rp, Irr, gp = d[:, 0], d[:, 2], d[:, 7], d[:, 4]
        # Compute smooth local xi(R) over sliding +/- 8% windows in log R
        R_grid = np.linspace(max(1.12, rp[0]*1.08), rp[-1]*0.94, 40)
        xi_loc, gp_loc = [], []
        for R0 in R_grid:
            m = (rp >= R0*0.92) & (rp <= R0*1.08)
            if np.sum(m) >= 4:
                s, _ = fit_power_law(rp[m], Irr[m])
                xi_loc.append(2.0 - s)
                gp_loc.append(float(np.interp(R0, rp, gp)))
            else:
                xi_loc.append(np.nan); gp_loc.append(np.nan)
        xi_loc = np.array(xi_loc); gp_loc = np.array(gp_loc)
        ax[0].plot(R_grid, xi_loc, "-", lw=1.8, color=col, label=lbl)
        ax[1].semilogx(gp_loc, xi_loc, "-", lw=1.8, color=col, label=lbl)
    # Also overlay wake_a20 and wake_a100 as dashed curves
    for tag, lbl, col in [("wake_a10_g20_c3", r"Wake $\alpha=10$", "tab:orange"),
                          ("wake_a20_g50_c3", r"Wake $\alpha=20$", "tab:red"),
                          ("wake_a100_g50_c3", r"Wake $\alpha=100$", "tab:brown")]:
        p = f"{R1D}/{tag}.ts.dat"
        if not os.path.exists(p): continue
        _, d = load_ts(p)
        rp, Irr, gp = d[:, 2], d[:, 7], d[:, 4]
        R_grid = np.linspace(max(1.12, rp[0]*1.08), rp[-1]*0.94, 30)
        xi_loc, gp_loc = [], []
        for R0 in R_grid:
            m = (rp >= R0*0.92) & (rp <= R0*1.08)
            if np.sum(m) >= 4:
                s, _ = fit_power_law(rp[m], Irr[m])
                xi_loc.append(2.0 - s); gp_loc.append(float(np.interp(R0, rp, gp)))
            else:
                xi_loc.append(np.nan); gp_loc.append(np.nan)
        ax[0].plot(R_grid, xi_loc, "--", lw=1.3, color=col, alpha=0.8, label=lbl)
    ax[0].axhline(3.0, color="k", ls=":", lw=1.0, label=r"$\xi=3$ (2208.11697)")
    ax[0].axhline(2.0, color="gray", ls="-.", lw=1.0, label=r"$\xi=2$ (bulk flow)")
    ax[0].set_xlabel(r"$r_{\rm peak}/R_c$"); ax[0].set_ylabel(r"Local $\xi(R) = 2 - d\ln I_{rr}/d\ln r_{\rm peak}$")
    ax[0].set_title(r"Local decay exponent $\xi(R)$ ($c_s^2=1/3$)")
    ax[0].set_ylim(1.85, 3.05); ax[0].legend(fontsize=7.2, ncol=2, loc="lower right")

    ax[1].axhline(3.0, color="k", ls=":", lw=1.0)
    ax[1].axhline(2.0, color="gray", ls="-.", lw=1.0)
    ax[1].set_xlabel(r"Local shock Lorentz factor $\gamma_{\rm peak}(R)$")
    ax[1].set_ylabel(r"Local $\xi(R)$ (ambient $w_+$)")
    ax[1].set_title(r"Trans-relativistic dissipation peak collapse")
    ax[1].set_ylim(1.85, 3.05); ax[1].invert_xaxis()
    ax[1].xaxis.set_major_locator(FixedLocator([6.0, 4.0, 3.0, 2.0, 1.5, 1.2, 1.0]))
    ax[1].xaxis.set_major_formatter(FixedFormatter(["6", "4", "3", "2", "1.5", "1.2", "1"]))
    ax[1].xaxis.set_minor_formatter(NullFormatter())
    ax[1].legend(fontsize=7.8, loc="lower left")
    plt.tight_layout(); plt.savefig(f"{PLOT_DIR}/fig6_local_xi.png", dpi=150); plt.close()

if __name__ == "__main__":
    s1 = analyze_1d()
    smc = analyze_mc()
    s2 = analyze_2d()
    make_plots(s1, smc, s2)
    print("Analysis complete. Outputs in", DATA_DIR, "and", PLOT_DIR)
