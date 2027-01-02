#!/usr/bin/env python3
"""
run_hybrid_suite.py — Orchestrate and analyze the 2D3V Hybrid-PIC wave-current-sheet
experiment suite and full grid/ppc/dt/hyperresistivity convergence ladder for PC-003159.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 run_hybrid_suite.py \
      --bin .tmp/hybrid2d --sim_dir .tmp/sim_out --out_dir hybrid_results
"""

import argparse
import json
import os
import subprocess
import time
import numpy as np
import pandas as pd


def run_case(bin_path, out_prefix, flags, nthreads=2, skip_existing=True):
    diag_csv = out_prefix + "_diag.csv"
    if skip_existing and os.path.exists(diag_csv) and os.path.getsize(diag_csv) > 500:
        print(f"  [SKIP existing] {os.path.basename(out_prefix)}")
        return
    cmd = [bin_path] + [str(x) for x in flags] + ["--out", out_prefix]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(nthreads)
    t0 = time.time()
    res = subprocess.run(cmd, env=env, capture_output=True, text=True)
    dt_wall = time.time() - t0
    if res.returncode != 0:
        print(f"ERROR in {out_prefix}: {res.stderr}")
        raise RuntimeError(res.stderr)
    print(f"  [RUN {dt_wall:5.1f}s] {res.stdout.strip()}")


def analyze_run(out_prefix, meta):
    df = pd.read_csv(out_prefix + "_diag.csv")
    t = df["t"].values
    dt_d = np.diff(t)
    # Use trapezoidal time integrals for exact energy conversion vs net heating
    def tint(col):
        return float(np.trapezoid(df[col].values, t))

    etot = df["Etot"].values
    dE_rel = float((np.max(etot) - np.min(etot)) / etot[0])
    dEth = float(df["Eth_i"].iloc[-1] - df["Eth_i"].iloc[0])
    dEmag = float(df["Emag"].iloc[-1] - df["Emag"].iloc[0])
    dS = float(df["entropy"].iloc[-1] - df["entropy"].iloc[0])
    dS_maxw = float(1.5 * np.log(df["Eth_i"].iloc[-1] / df["Eth_i"].iloc[0]))

    int_pt_all  = tint("neg_ptheta_all")
    int_PiD_all = tint("PiD_all")
    int_pt_in   = tint("neg_ptheta_in")
    int_PiD_in  = tint("PiD_in")
    int_pt_out  = tint("neg_ptheta_out")
    int_PiD_out = tint("PiD_out")
    int_JEp_all = tint("JEp_all")
    int_JEp_in  = tint("JEp_in")

    # Net-to-RMS sign-cancellation ratios (descriptive only; not reversible percentages or irreversibility rankings)
    T_span = float(t[-1] - t[0])
    mean_PiD = int_PiD_all / T_span
    mean_pt  = int_pt_all / T_span
    rms_PiD_mean = float(np.mean(df["PiD_rms_all"].values[1:]))
    rms_pt_mean  = float(np.mean(df["ptheta_rms_all"].values[1:]))
    net_to_rms_PiD = mean_PiD / (rms_PiD_mean + 1e-30)
    net_to_rms_pt  = mean_pt  / (rms_pt_mean  + 1e-30)

    # Sheet modification metrics (late-time average over last 25% of run to avoid phase jitter)
    i_late = max(1, int(0.75 * len(df)))
    w0 = float(df["sheet_width"].iloc[0])
    w_late = float(np.mean(df["sheet_width"].iloc[i_late:]))
    Jmax0 = float(df["Jmax"].iloc[0])
    Jmax_late = float(np.mean(df["Jmax"].iloc[i_late:]))
    fp3_0 = float(df["f_pvi3"].iloc[0])
    fp3_mean = float(np.mean(df["f_pvi3"].iloc[1:]))
    fp3_late = float(np.mean(df["f_pvi3"].iloc[i_late:]))
    kurt0 = float(df["kurt_dB"].iloc[0])
    kurt_late = float(np.mean(df["kurt_dB"].iloc[i_late:]))

    # PVI-conditioned Pi-D fraction & concentration factor
    frac_PiD_in = int_PiD_in / (int_PiD_all + 1e-30) if abs(int_PiD_all) > 1e-8 else np.nan
    conc_PiD_in = frac_PiD_in / (fp3_mean + 1e-12) if (np.isfinite(frac_PiD_in) and fp3_mean > 1e-5) else np.nan

    # Non-adiabatic magnetic moment mu = Tperp/|B| and anisotropy inside vs outside PVI>3
    m_in_valid = df["mu_in"].values > 0
    mu_in_late = float(np.mean(df["mu_in"].iloc[i_late:][df["mu_in"].iloc[i_late:] > 0])) if np.any(df["mu_in"].iloc[i_late:] > 0) else np.nan
    mu_out_late = float(np.mean(df["mu_out"].iloc[i_late:]))
    mu_0 = float(df["mu_out"].iloc[0])
    aniso_in_late = float(np.mean((df["Tperp_in"] / np.maximum(df["Tpar_in"], 1e-6)).iloc[i_late:][df["mu_in"].iloc[i_late:] > 0])) if np.any(df["mu_in"].iloc[i_late:] > 0) else np.nan
    aniso_out_late = float(np.mean((df["Tperp_out"] / np.maximum(df["Tpar_out"], 1e-6)).iloc[i_late:]))

    # Conditioned Field-Particle Correlation (FPC) analysis (inside vs outside PVI>3)
    fpc_csv = out_prefix + "_fpc.csv"
    fpc_stats = {}
    if os.path.exists(fpc_csv):
        ff = pd.read_csv(fpc_csv)
        vpar = ff["vpar"].values
        beta_i = meta["beta_i"]
        vth = np.sqrt(beta_i)
        kx = meta.get("kx", 0.5)
        wtype = meta.get("wave", "none")
        # Exact theoretical resonant |v_par|:
        #   ICW (n=1 cyclotron): |v_res| = (1 - omega_icw) / kx
        #   KAW (Landau):        |v_res| = omega_kaw / kx
        if wtype == "icw":
            om = kx * (np.sqrt(1.0 + 0.25*kx*kx) - 0.5*kx)
            vres = (1.0 - om) / kx
        elif wtype == "kaw":
            ky = meta.get("ky", 1.309)
            om = kx * np.sqrt(1.0 + ky*ky*(0.5*meta["beta_e"] + 0.375*beta_i))
            vres = om / kx
        else:
            vres = 1.22

        band_res = np.abs(np.abs(vpar) - vres) <= 0.6 * vth
        band_core = np.abs(vpar) < 0.6 * vth

        for tag, cp_col, ca_col, f_col in [("in", "Cperp_in", "Cpar_in", "f_in"),
                                           ("out", "Cperp_out", "Cpar_out", "f_out")]:
            cp = ff[cp_col].values
            ca = ff[ca_col].values
            ftot = float(np.sum(ff[f_col].values)) + 1e-30
            P_perp = float(np.sum(cp))
            P_par  = float(np.sum(ca))
            P_perp_abs = float(np.sum(np.abs(cp))) + 1e-30
            P_par_abs  = float(np.sum(np.abs(ca))) + 1e-30
            P_perp_res = float(np.sum(cp[band_res]))
            P_par_res  = float(np.sum(ca[band_res]))
            P_perp_core = float(np.sum(cp[band_core]))
            # Normalize per unit volume fraction (intensity inside vs outside!)
            fpc_stats[f"FPC_perp_{tag}"] = P_perp
            fpc_stats[f"FPC_par_{tag}"]  = P_par
            fpc_stats[f"FPC_perp_dens_{tag}"] = P_perp / ftot
            fpc_stats[f"FPC_par_dens_{tag}"]  = P_par / ftot
            fpc_stats[f"FPC_perp_res_frac_{tag}"] = float(np.sum(np.abs(cp[band_res])) / P_perp_abs)
            fpc_stats[f"FPC_perp_res_signed_{tag}"] = P_perp_res
            fpc_stats[f"FPC_perp_res_signed_frac_{tag}"] = float(P_perp_res / P_perp) if abs(P_perp) > 1e-12 else np.nan
            fpc_stats[f"FPC_par_res_signed_{tag}"]  = P_par_res
            fpc_stats[f"FPC_perp_core_signed_{tag}"] = P_perp_core
            fpc_stats[f"FPC_perp_core_signed_frac_{tag}"] = float(P_perp_core / P_perp) if abs(P_perp) > 1e-12 else np.nan
            fpc_stats[f"FPC_vol_{tag}"] = ftot
        fpc_stats["vres_theory"] = float(vres)

    row = dict(meta)
    row.update({
        "t_end": float(t[-1]), "Emag_0": float(df["Emag"].iloc[0]), "Ekin_b_0": float(df["Ekin_bulk"].iloc[0]),
        "Etot_0": float(df["Etot"].iloc[0]), "rel_dEtot": dE_rel, "divB_max": float(df["divB_max"].max()),
        "dEth_i": dEth, "dEmag": dEmag, "dS": dS, "dS_maxw": dS_maxw,
        "int_ptheta_all": int_pt_all, "int_PiD_all": int_PiD_all,
        "int_ptheta_in": int_pt_in, "int_PiD_in": int_PiD_in,
        "int_ptheta_out": int_pt_out, "int_PiD_out": int_PiD_out,
        "int_JEp_all": int_JEp_all, "int_JEp_in": int_JEp_in,
        "closure_err_rel": float(abs(dEth - (int_pt_all + int_PiD_all)) / (abs(dEth) + 1e-6)),
        "net_to_rms_PiD": net_to_rms_PiD, "net_to_rms_ptheta": net_to_rms_pt,
        "rms_PiD": rms_PiD_mean, "rms_ptheta": rms_pt_mean,
        "w0": w0, "w_late": w_late, "w_ratio": w_late / w0,
        "Jmax_ratio": Jmax_late / Jmax0,
        "f_pvi3_0": fp3_0, "f_pvi3_mean": fp3_mean, "f_pvi3_late": fp3_late,
        "kurt_0": kurt0, "kurt_late": kurt_late, "kurt_ratio": kurt_late / kurt0,
        "frac_PiD_in": frac_PiD_in, "conc_PiD_in": conc_PiD_in,
        "dln_mu_in": float(np.log(mu_in_late / mu_0)) if np.isfinite(mu_in_late) else np.nan,
        "dln_mu_out": float(np.log(mu_out_late / mu_0)),
        "aniso_in_late": aniso_in_late, "aniso_out_late": aniso_out_late,
    })
    row.update(fpc_stats)
    return row


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default=".tmp/hybrid2d")
    ap.add_argument("--sim_dir", default=".tmp/sim_out")
    ap.add_argument("--out_dir", default=os.path.join(script_dir, "hybrid_results"))
    ap.add_argument("--nthreads", type=int, default=2)
    ap.add_argument("--only", default="", help="Optional comma-separated subset of case names to run")
    ap.add_argument("--merge_csv", default="", help="Optional existing summary CSV for untouched cases when --only is set")
    ap.add_argument("--no_skip", action="store_true", help="Re-run even if diag CSV exists")
    ap.add_argument("--t30_controls", action="store_true",
                    help="Run extended t in [0,30] saturation controls for icw_dB0.30_b0.3 and kaw_Ematched_b0.3")
    args = ap.parse_args()
    os.makedirs(args.sim_dir, exist_ok=True)
    os.makedirs(args.out_dir, exist_ok=True)

    # Geometry: Lx = 8*pi = 25.1327412287 (exact 2 wavelengths for kx=0.5, 1 for kx=0.25),
    # Ly = 48.0, delta_0 = 0.75 => analytical initial PVI_max = 0.5*sqrt(48/0.75) = 4.0 > 3.0!
    LX = 25.1327412287
    LY = 48.0
    DELTA = 0.75
    KX_ICW = 0.5
    KX_KAW = 0.25
    KY_KAW = 10.0 * (2.0 * np.pi / LY)  # 1.308997 => theta_kB = 79.19 deg!

    cases = []
    # Headline production resolution: 128x128, 64 ppc (antithetic quiet-start), dt=0.015, t=0..15 (1000 steps)
    # 1. Control (no wave) across beta = 0.1, 0.3, 1.0
    for b in [0.1, 0.3, 1.0]:
        cases.append({
            "group": "sweep", "name": f"ctrl_b{b}", "wave": "none", "dB": 0.0,
            "beta_i": b, "beta_e": b, "kx": KX_ICW, "ky": 0.0,
            "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
        })
    # 2. LH-ICW amplitude sweep at beta=0.3
    for dB in [0.05, 0.15, 0.30, 0.45]:
        cases.append({
            "group": "sweep", "name": f"icw_dB{dB:.2f}_b0.3", "wave": "icw", "dB": dB,
            "beta_i": 0.3, "beta_e": 0.3, "kx": KX_ICW, "ky": 0.0,
            "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
        })
    # 3. Oblique KAW amplitude sweep at beta=0.3 (EXACT matched magnetic energy <dB^2> = dB^2)
    for dB in [0.05, 0.15, 0.30, 0.45]:
        cases.append({
            "group": "sweep", "name": f"kaw_dB{dB:.2f}_b0.3", "wave": "kaw", "dB": dB,
            "beta_i": 0.3, "beta_e": 0.3, "kx": KX_KAW, "ky": KY_KAW,
            "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
        })
    # 4. Beta dependence at dB=0.30 for both ICW and KAW (beta=0.1 and 1.0)
    for b in [0.1, 1.0]:
        cases.append({
            "group": "sweep", "name": f"icw_dB0.30_b{b}", "wave": "icw", "dB": 0.30,
            "beta_i": b, "beta_e": b, "kx": KX_ICW, "ky": 0.0,
            "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
        })
        cases.append({
            "group": "sweep", "name": f"kaw_dB0.30_b{b}", "wave": "kaw", "dB": 0.30,
            "beta_i": b, "beta_e": b, "kx": KX_KAW, "ky": KY_KAW,
            "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
        })

    # 5. Mandatory Convergence Ladder (INCLUDING ONE FULL 2x STEP BEYOND HEADLINE 128^2, 64ppc, dt=0.015!)
    for wtype, kx, ky in [("icw", KX_ICW, 0.0), ("kaw", KX_KAW, KY_KAW)]:
        conv_list = [
            ("grid64",  64,  64,   64, 0.015,  5e-4),
            ("grid256", 256, 256,  64, 0.015,  5e-4),  # ONE FULL 2x GRID STEP BEYOND HEADLINE!
            ("ppc32",   128, 128,  32, 0.015,  5e-4),
            ("ppc128",  128, 128, 128, 0.015,  5e-4),  # ONE FULL 2x PPC STEP BEYOND HEADLINE!
            ("dt0075",  128, 128,  64, 0.0075, 5e-4),  # ONE FULL 2x DT STEP BEYOND HEADLINE!
            ("eta4lo",  128, 128,  64, 0.015,  2e-4),
        ]
        for cname, nx, ny, ppc, dt, eta4 in conv_list:
            nsteps = int(round(15.0 / dt))
            cases.append({
                "group": "conv", "name": f"conv_{wtype}_{cname}", "wave": wtype, "dB": 0.30,
                "beta_i": 0.3, "beta_e": 0.3, "kx": kx, "ky": ky,
                "nx": nx, "ny": ny, "ppc": ppc, "dt": dt, "nsteps": nsteps, "eta4": eta4,
            })

    # 6. Extra controls: (a) total-wave-energy-matched KAW (E_wave_0 = 0.118 matching corrected icw_dB0.30_b0.3),
    #                    (b) sheet-free uniform-B0 finite-amplitude KAW pair (nosheet_kaw)
    cases.append({
        "group": "control_extra", "mode": "sheet_wave", "name": "kaw_Ematched_b0.3", "wave": "kaw", "dB": 0.394,
        "beta_i": 0.3, "beta_e": 0.3, "kx": KX_KAW, "ky": KY_KAW,
        "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
    })
    cases.append({
        "group": "control_extra", "mode": "nosheet_kaw", "name": "nosheet_kaw_dB0.30_b0.3", "wave": "kaw", "dB": 0.30,
        "beta_i": 0.3, "beta_e": 0.3, "kx": KX_KAW, "ky": KY_KAW,
        "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 1000, "eta4": 5e-4,
    })

    if args.t30_controls:
        t30_cases = [
            {"group": "t30_control", "mode": "sheet_wave", "name": "icw_dB0.30_b0.3_t30", "wave": "icw", "dB": 0.30,
             "beta_i": 0.3, "beta_e": 0.3, "kx": KX_ICW, "ky": 0.0,
             "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 2000, "eta4": 5e-4},
            {"group": "t30_control", "mode": "sheet_wave", "name": "kaw_Ematched_b0.3_t30", "wave": "kaw", "dB": 0.394,
             "beta_i": 0.3, "beta_e": 0.3, "kx": KX_KAW, "ky": KY_KAW,
             "nx": 128, "ny": 128, "ppc": 64, "dt": 0.015, "nsteps": 2000, "eta4": 5e-4},
        ]
        t30_out = {}
        for c in t30_cases:
            out_p = os.path.join(args.sim_dir, c["name"])
            flags = [
                "--mode", c["mode"], "--wave", c["wave"], "--dB", c["dB"],
                "--kx", c["kx"], "--ky", c["ky"],
                "--nx", c["nx"], "--ny", c["ny"], "--lx", LX, "--ly", LY,
                "--delta", DELTA, "--beta_i", c["beta_i"], "--beta_e", c["beta_e"],
                "--ppc", c["ppc"], "--dt", c["dt"], "--subcycles", 4,
                "--nsteps", c["nsteps"], "--diag", 15,
                "--fpc_t0", 3.0, "--fpc_t1", 30.0,
                "--eta", 1e-4, "--eta4", c["eta4"], "--smooth", 1,
            ]
            run_case(args.bin, out_p, flags, nthreads=args.nthreads, skip_existing=(not args.no_skip))
            rec = analyze_run(out_p, c)
            dd = pd.read_csv(out_p + "_diag.csv")
            s15 = dd[dd["t"] >= 15.0]
            rec["dln_Tperp_in_15_30"] = float(np.log(s15["Tperp_in"][s15["mu_in"] > 0].mean() / dd["Tperp_out"].iloc[0]))
            rec["dln_Tperp_out_15_30"] = float(np.log(s15["Tperp_out"].mean() / dd["Tperp_out"].iloc[0]))
            ff = pd.read_csv(out_p + "_fpc.csv")
            vp = ff["vpar"].values; vth = np.sqrt(c["beta_i"]); vres = rec["vres_theory"]
            mn = np.abs(vp + vres) <= 0.6 * vth; mp = np.abs(vp - vres) <= 0.6 * vth
            for tag, cpc, fc in [("in", "Cperp_in", "f_in"), ("out", "Cperp_out", "f_out")]:
                ft = float(ff[fc].sum()) + 1e-30
                rec[f"FPC_neg_vres_dens_{tag}"] = float(ff[cpc].values[mn].sum() / ft)
                rec[f"FPC_pos_vres_dens_{tag}"] = float(ff[cpc].values[mp].sum() / ft)
            t30_out[c["name"]] = rec
        with open(os.path.join(args.out_dir, "long_time_t30_check.json"), "w") as f:
            json.dump(t30_out, f, indent=2)
        print("Saved long_time_t30_check.json")
        return

    only_set = set(x.strip() for x in args.only.split(",") if x.strip()) if args.only else None
    existing_map = {}
    if args.merge_csv and os.path.exists(args.merge_csv):
        df_old = pd.read_csv(args.merge_csv)
        for _, r in df_old.iterrows():
            existing_map[r["name"]] = r.to_dict()

    rows = []
    for c in cases:
        if only_set is not None and c["name"] not in only_set:
            if c["name"] in existing_map:
                rows.append(existing_map[c["name"]])
            continue
        out_p = os.path.join(args.sim_dir, c["name"])
        diag_every = max(1, int(round(0.225 / c["dt"])))  # fine diagnostic cadence for <3% pressure-strain closure!
        subc = 8 if c["nx"] >= 256 else 4
        flags = [
            "--mode", c.get("mode", "sheet_wave"), "--wave", c["wave"], "--dB", c["dB"],
            "--kx", c["kx"], "--ky", c["ky"],
            "--nx", c["nx"], "--ny", c["ny"], "--lx", LX, "--ly", LY,
            "--delta", DELTA, "--beta_i", c["beta_i"], "--beta_e", c["beta_e"],
            "--ppc", c["ppc"], "--dt", c["dt"], "--subcycles", subc,
            "--nsteps", c["nsteps"], "--diag", diag_every,
            "--fpc_t0", 3.0, "--fpc_t1", 15.0,
            "--eta", 1e-4, "--eta4", c["eta4"], "--smooth", 1,
        ]
        run_case(args.bin, out_p, flags, nthreads=args.nthreads, skip_existing=(not args.no_skip))
        rows.append(analyze_run(out_p, c))
        # Save incrementally so partial results are always persisted
        pd.DataFrame(rows).to_csv(os.path.join(args.out_dir, "hybrid_suite_summary.csv"), index=False)

    df_res = pd.DataFrame(rows)
    df_res.to_csv(os.path.join(args.out_dir, "hybrid_suite_summary.csv"), index=False)

    print("\n================ PART B1: WAVE-CURRENT-SHEET SWEEP + EXTRA CONTROLS ================")
    sw = df_res[df_res["group"].isin(["sweep", "control_extra"])]
    cols = ["name", "Emag_0", "Ekin_b_0", "w_ratio", "Jmax_ratio", "f_pvi3_0", "f_pvi3_late", "kurt_0", "kurt_late",
            "dEth_i", "dS_maxw", "int_PiD_all", "int_ptheta_all", "net_to_rms_PiD",
            "frac_PiD_in", "conc_PiD_in", "dln_mu_in", "dln_mu_out"]
    print(sw[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}" if abs(x) > 1e-2 else f"{x:.2e}"))

    print("\n================ PART B2: CONVERGENCE LADDER (INCLUDING 256^2, 128ppc, dt=0.0075, eta4=2e-4) ================")
    cv = df_res[(df_res["group"] == "conv") | (df_res["name"].isin(["icw_dB0.30_b0.3", "kaw_dB0.30_b0.3"]))]
    ccols = ["name", "nx", "ppc", "dt", "eta4", "rel_dEtot", "closure_err_rel", "w_ratio", "f_pvi3_late",
             "dEth_i", "int_PiD_all", "net_to_rms_PiD", "frac_PiD_in", "dln_mu_in", "FPC_perp_res_signed_frac_in"]
    print(cv[ccols].to_string(index=False, float_format=lambda x: f"{x:.4f}" if abs(x) > 1e-2 else f"{x:.2e}"))


if __name__ == "__main__":
    main()
