#!/usr/bin/env python3
"""
PC-004848 Part 3A: Unified, 100% Self-Contained 1D1V Continuum Vlasov-Poisson Suite.

Compiles vlasov1d1v.cpp into a temporary workspace (zero external or .tmp/ path
dependencies) and generates part3_vlasov_results.json alongside this script:
  1. Exact Linear Dispersion Benchmark (4 wavenumbers k*lDe in {0.2, 0.5, 0.8, 1.2}
     vs exact Part 1 Vlasov-Poisson roots)
  2. 4-Level Grid + 5th Box-Size Convergence Table (Lx=32: L1..L4 up to 128x768x384,
     dt=0.05; plus L5_box2x at Lx=64 with identical physical k-seed)
  3. Scan A (Scale Separation v_Ai/c): E_ext in {5e-3, 2.5e-3, 1e-3, 5e-4, 2.5e-4, 1e-4}
  4. Scan B1 (Full-Plasma Convective Replenishment): nu_repl/omega_pi in [0, 4e-2]
  5. Scan B2 (Cold-Ion-Only Replenishment at Ampère-maintained current):
     nu_i/omega_pi in [0, 5e-2], directly verifying Theorem 2.1 exact energy-momentum budget!
  6. Scan C (Regime Dependence): theta0 in {0.05, 0.10, 0.25}, mu=400,
     two-component cold+hot ions (fc=0.1, theta_c=0.01, theta_h=1.0),
     Dum3D(p=5) and Kappa(k=3) initial electrons.
"""

import json
import math
import os
import subprocess
import sys
import tempfile
import time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import part1_dispersion as p1


def compile_solver(workdir):
    src = os.path.join(HERE, "vlasov1d1v.cpp")
    binary = os.path.join(workdir, "vlasov1d1v")
    subprocess.run(
        ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", src, "-o", binary, "-lm"],
        check=True,
    )
    return binary


def run_case(binary, workdir, tag, **kw):
    csv = os.path.join(workdir, f"{tag}.csv")
    cmd = [binary, "--out", csv, "--threads", "2"]
    for k, v in kw.items():
        cmd.extend([f"--{k}", str(v)])
    t0 = time.time()
    subprocess.run(cmd, check=True)
    wall = time.time() - t0
    df = pd.read_csv(csv)
    return df, wall


def summarize_nl(df, mu, theta0, E_ext, nu_repl_wpi, wall, extra=None):
    last = df.iloc[-1]
    t_end = float(last["t_wpi"])
    half = df[df["t_wpi"] >= 0.5 * t_end]
    dE_anom_tot = float(last["int_Eanom_wpi"])
    mean_Eanom_ratio = dE_anom_tot / (t_end * E_ext) if E_ext > 0 else 0.0

    if len(half) >= 2 and E_ext > 0:
        dt_h = float(half.iloc[-1]["t_wpi"] - half.iloc[0]["t_wpi"])
        mean_Eanom_late = float(half.iloc[-1]["int_Eanom_wpi"] - half.iloc[0]["int_Eanom_wpi"]) / (dt_h * E_ext)
        Ti_late = float(half["Ti_over_Z"].mean())
        Te_late = float(half["Te"].mean())
        theta_late = float(half["theta"].mean())
        Ud_late = float(half["Ud"].mean())
        dQi_late = float(half.iloc[-1]["int_Qi_wpe"] - half.iloc[0]["int_Qi_wpe"])
        dEa_late = float(half.iloc[-1]["int_Eanom_wpi"] - half.iloc[0]["int_Eanom_wpi"])
        vph_eff_late = dQi_late / dEa_late if abs(dEa_late) > 1e-10 else float("nan")
        # Exact transient + steady Krook ion thermal power balance on late window:
        #   Q_{i,wave} = dU_i/dt + nu_repl * (U_i - U_{i0} - 0.5 * mu * u_i^2)
        dUi_dt = 0.5 * float(half.iloc[-1]["Ti_over_Z"] - half.iloc[0]["Ti_over_Z"]) / dt_h
        Ui_excess = 0.5 * (Ti_late - float(df.iloc[0]["Ti_over_Z"]))
        ui2_mean = float((half["ui"] ** 2).mean())
        Qi_steady = nu_repl_wpi * (Ui_excess - 0.5 * mu * ui2_mean)
        Qi_budget = dUi_dt + Qi_steady
        if not math.isnan(vph_eff_late) and vph_eff_late > 0:
            steady_repl_only_pred = Qi_steady / (vph_eff_late * E_ext)
            transient_dUi_dt_pred = dUi_dt / (vph_eff_late * E_ext)
            exact_budget_pred = Qi_budget / (vph_eff_late * E_ext)
        else:
            steady_repl_only_pred = 0.0
            transient_dUi_dt_pred = 0.0
            exact_budget_pred = 0.0
    else:
        mean_Eanom_late = mean_Eanom_ratio
        Ti_late, Te_late, theta_late, Ud_late = float(last["Ti_over_Z"]), float(last["Te"]), float(last["theta"]), float(last["Ud"])
        vph_eff_late = float("nan")
        steady_repl_only_pred = 0.0
        transient_dUi_dt_pred = 0.0
        exact_budget_pred = 0.0

    ew_max = float(df["E_wave"].max())
    idx_pk = int(df["E_wave"].idxmax())
    t_peak = float(df.loc[idx_pk, "t_wpi"])
    sub_on = df[df["E_wave"] >= 0.1 * ew_max]
    Ud_sat = float(sub_on.iloc[0]["Ud"]) if len(sub_on) > 0 and ew_max > 1e-7 else float(last["Ud"])
    t_sat = float(sub_on.iloc[0]["t_wpi"]) if len(sub_on) > 0 and ew_max > 1e-7 else t_end

    int_Qi = float(last["int_Qi_wpe"])
    int_Qe = float(last["int_Qe_wpe"])
    vph_eff_cs0 = int_Qi / dE_anom_tot if abs(dE_anom_tot) > 1e-10 else float("nan")
    dUi_final = 0.5 * (float(last["Ti_over_Z"]) - float(df.iloc[0]["Ti_over_Z"]))

    action_react = float(np.max(np.abs(df["E_anom_e"] - df["E_anom_i"])))
    mass_err = float(max(abs(last["Me"] - 1.0), abs(last["Mi"] - 1.0)))
    dK_tot = max(1e-8, 0.5 * (float(last["Te"]) - 1.0) + 0.5 * float(last["ue"]) ** 2 + dUi_final)
    rel_E_cons = float(np.max(np.abs(df["E_tot_cons"])) / dK_tot) if nu_repl_wpi == 0.0 else None

    rec = {
        "mu": mu, "theta0": theta0, "E_ext": E_ext, "nu_repl_wpi": nu_repl_wpi,
        "tmax_wpi": t_end, "wall_s": round(wall, 2),
        "mass_err": mass_err, "action_react_err": action_react, "rel_E_cons_err": rel_E_cons,
        "t_sat_wpi": t_sat, "t_peak_wpi": t_peak, "Ud_sat": Ud_sat,
        "peak_E_wave": ew_max, "peak_Eanom_over_E": float(df["E_anom_e"].max() / E_ext) if E_ext > 0 else 0.0,
        "mean_Eanom_over_E": mean_Eanom_ratio,
        "mean_Eanom_late_over_E": mean_Eanom_late,
        "int_Eanom_wpi": dE_anom_tot,
        "int_Qi_wpe": int_Qi, "int_Qe_wpe": int_Qe,
        "dUi_final": dUi_final,
        "Te_final": float(last["Te"]), "Ti_over_Z_final": float(last["Ti_over_Z"]),
        "theta_final": float(last["theta"]), "Ud_final": float(last["Ud"]),
        "Ti_late": Ti_late, "Te_late": Te_late, "theta_late": theta_late, "Ud_late": Ud_late,
        "vph_eff_cs0": None if math.isnan(vph_eff_cs0) else vph_eff_cs0,
        "vph_eff_late_cs0": None if math.isnan(vph_eff_late) else vph_eff_late,
        "steady_repl_only_pred": steady_repl_only_pred,
        "transient_dUi_dt_pred": transient_dUi_dt_pred,
        "exact_transient_plus_steady_pred": exact_budget_pred,
    }
    if extra:
        rec.update(extra)
    return rec


def main():
    t_start = time.time()
    out = {}
    with tempfile.TemporaryDirectory(prefix="pc004848_vlasov_") as workdir:
        binary = compile_solver(workdir)

        # 1. Exact Linear Dispersion Benchmark (4 wavenumbers)
        print("=== 1. Linear Dispersion Benchmark (mu=100, theta0=0.02, ud0=0.5) ===", flush=True)
        e_max = p1.make_electron_dist("maxwellian")
        Lx_lin = 20.0 * math.pi
        lin_bench = []
        for m, t_win, nve, dt_l, tmax_l in [
            (2,  (25.0, 50.0),  512, 0.10, 52.0),
            (5,  (14.0, 28.0),  512, 0.10, 30.0),
            (8,  (12.0, 24.0),  512, 0.10, 26.0),
            (12, (11.0, 20.0), 1024, 0.05, 26.0),
        ]:
            k = 2.0 * math.pi * m / Lx_lin
            _, g_ex, _ = p1.solve_growth_rate_at_k(
                e_max, lambda v: p1.ion_chi_unscaled_single(v, 100.0, 0.02), 100.0, 0.5, k
            )
            df, wall = run_case(
                binary, workdir, f"lin_m{m}", Nx=64, Nve=nve, Nvi=256, Lx=Lx_lin,
                ve_min=-8.0, ve_max=6.0, vi_min_cs=-5.0, vi_max_cs=4.0,
                mu=100, theta0=0.02, E_ext=0.0, ud0=0.5,
                dt=dt_l, tmax_wpi=tmax_l, eps=1e-7, diag=10, single_k=m, qn_init=1,
            )
            sub = df[(df["t_wpi"] >= t_win[0]) & (df["t_wpi"] <= t_win[1]) & (df["E_wave"] > 0)]
            slope, _ = np.polyfit(sub["t_wpi"], 0.5 * np.log(sub["E_wave"]), 1)
            rel_err = abs(slope - g_ex) / g_ex
            lin_bench.append({
                "mode": m, "k_lde": k, "Nve": nve,
                "gamma_exact_wpi": float(g_ex), "gamma_vlasov_wpi": float(slope),
                "rel_err": float(rel_err), "wall_s": round(wall, 2),
            })
            print(f"  m={m:2d} (k={k:.2f}): exact={g_ex:.6f}, Vlasov={slope:.6f}, rel_err={rel_err:.3%} ({wall:.1f}s)", flush=True)
        out["linear_benchmark"] = lin_bench

        # 2. 4-Level + Box-Size Convergence Study (E_ext=2.5e-3, tmax=120 wpi, resolved vi)
        print("\n=== 2. 4-Level + Box-Size Convergence Table (E_ext=2.5e-3, tmax=120 wpi) ===", flush=True)
        conv_specs = [
            ("L1_coarse",   32.0,  32, 256, 128, 0.20,  -14.0, 7.0),
            ("L2_medium",   32.0,  64, 384, 192, 0.125, -16.0, 8.0),
            ("L3_fine",     32.0, 128, 512, 256, 0.08,  -18.0, 8.0),
            ("L4_beyond",   32.0, 128, 768, 384, 0.05,  -18.0, 8.0),
            ("L5_box2x",    64.0, 128, 384, 192, 0.125, -16.0, 8.0),
        ]
        conv_clean = []
        for label, lx, nx, nve, nvi, dt, vemn, vemx in conv_specs:
            df, wall = run_case(
                binary, workdir, f"conv_{label}", Nx=nx, Nve=nve, Nvi=nvi, Lx=lx,
                ve_min=vemn, ve_max=vemx, vi_min_cs=-6.0, vi_max_cs=4.0,
                mu=100, theta0=0.02, E_ext=2.5e-3, ud0=0.0,
                dt=dt, tmax_wpi=120.0, eps=1e-5, diag=max(10, int(round(2.0 / dt))),
                qn_init=1, k_seed_Lref=32.0,
            )
            rec = summarize_nl(df, 100.0, 0.02, 2.5e-3, 0.0, wall,
                               {"level": label, "Lx": lx, "Nx": nx, "Nve": nve, "Nvi": nvi,
                                "dt": dt, "ve_range": [vemn, vemx], "vi_range_cs": [-6.0, 4.0]})
            conv_clean.append(rec)
            print(f"  {label:10s} (Lx={lx:.0f}, {nx}x{nve}x{nvi}, dt={dt}): Ud_sat={rec['Ud_sat']:.4f}, "
                  f"mean(Ea/E)={rec['mean_Eanom_over_E']:.5f}, Ti/Z={rec['Ti_over_Z_final']:.5f}, "
                  f"Te={rec['Te_final']:.4f}, vph/cs0={rec['vph_eff_cs0']:.4f}, "
                  f"relEerr={rec['rel_E_cons_err']:.2e} ({wall:.1f}s)", flush=True)
        out["convergence_1d1v_clean"] = conv_clean

        # 3. Scan A: Scale Separation v_Ai/c (E_ext from 5e-3 down to 1e-4, nu=0)
        print("\n=== 3. Scan A: Electric Drive / Scale Separation E_ext (mu=100, theta0=0.02, nu=0) ===", flush=True)
        scan_A_specs = [
            (5.0e-3, 120.0, -18.0, 8.0),
            (2.5e-3, 150.0, -16.0, 8.0),
            (1.0e-3, 220.0, -13.0, 7.0),
            (5.0e-4, 300.0, -11.0, 7.0),
            (2.5e-4, 420.0, -10.0, 6.0),
            (1.0e-4, 650.0,  -9.0, 6.0),
        ]
        scan_A = []
        for E_ext, tmax, vemn, vemx in scan_A_specs:
            df, wall = run_case(
                binary, workdir, f"scanA_E{E_ext:.1e}", Nx=64, Nve=384, Nvi=192, Lx=32.0,
                ve_min=vemn, ve_max=vemx, vi_min_cs=-6.0, vi_max_cs=4.0,
                mu=100, theta0=0.02, E_ext=E_ext, ud0=0.0,
                dt=0.125, tmax_wpi=tmax, eps=1e-5, diag=40, qn_init=1,
            )
            rec = summarize_nl(df, 100.0, 0.02, E_ext, 0.0, wall)
            scan_A.append(rec)
            print(f"  E_ext={E_ext:.1e}: t_sat={rec['t_sat_wpi']:5.1f}, Ud_sat={rec['Ud_sat']:.3f}, "
                  f"peak(Ea/E)={rec['peak_Eanom_over_E']:6.2f}, mean(Ea/E)={rec['mean_Eanom_over_E']:.4f}, "
                  f"Ti/Z={rec['Ti_over_Z_final']:.4f}, Te={rec['Te_final']:.3f}, theta={rec['theta_final']:.4f}, "
                  f"vph/cs0={rec['vph_eff_cs0']:.3f} ({wall:.1f}s)", flush=True)
        out["scan_A_scale_separation"] = scan_A

        # 4. Scan B1: Full-Plasma Convective Replenishment (both e & i refreshed to f0)
        print("\n=== 4. Scan B1: Full-Plasma Replenishment Sweep (mu=100, theta0=0.02, E_ext=1e-3) ===", flush=True)
        scan_B1 = []
        for nu_wpi in [0.0, 1.0e-3, 3.0e-3, 6.0e-3, 1.0e-2, 2.0e-2, 4.0e-2]:
            df, wall = run_case(
                binary, workdir, f"scanB1_nu{nu_wpi:.1e}", Nx=64, Nve=384, Nvi=192, Lx=32.0,
                ve_min=-12.0, ve_max=7.0, vi_min_cs=-6.0, vi_max_cs=4.0,
                mu=100, theta0=0.02, E_ext=1e-3,
                nu_repl_wpi=nu_wpi, repl_ions_only=0, ud0=0.0, dt=0.125, tmax_wpi=260.0,
                eps=1e-5, diag=40, qn_init=1,
            )
            rec = summarize_nl(df, 100.0, 0.02, 1e-3, nu_wpi, wall, {"repl_ions_only": False})
            scan_B1.append(rec)
            print(f"  nu/wpi={nu_wpi:.1e}: mean_late(Ea/E)={rec['mean_Eanom_late_over_E']:.4f}, "
                  f"Ti_late={rec['Ti_late']:.4f}, Ud_late={rec['Ud_late']:.3f} ({wall:.1f}s)", flush=True)
        out["scan_B_replenishment"] = scan_B1

        # 5. Scan B2: Cold-Ion-Only Replenishment at Ampère-maintained current drive
        print("\n=== 5. Scan B2: Cold-Ion-Only Replenishment Sweep (mu=100, theta0=0.02, E_ext=1e-3) ===", flush=True)
        scan_B2 = []
        for nu_wpi in [0.0, 2.0e-3, 5.0e-3, 1.0e-2, 2.0e-2, 5.0e-2]:
            df, wall = run_case(
                binary, workdir, f"scanB2_nui{nu_wpi:.1e}", Nx=64, Nve=384, Nvi=192, Lx=32.0,
                ve_min=-16.0, ve_max=8.0, vi_min_cs=-6.0, vi_max_cs=4.0,
                mu=100, theta0=0.02, E_ext=1e-3, nu_repl_wpi=nu_wpi, repl_ions_only=1,
                ud0=0.0, dt=0.125, tmax_wpi=240.0, eps=1e-5, diag=40, qn_init=1,
            )
            rec = summarize_nl(df, 100.0, 0.02, 1e-3, nu_wpi, wall, {"repl_ions_only": True})
            scan_B2.append(rec)
            print(f"  nu_i/wpi={nu_wpi:.1e}: mean_late(Ea/E)={rec['mean_Eanom_late_over_E']:.4f}, "
                  f"steady_pred={rec['steady_repl_only_pred']:.4f}, "
                  f"dUi_dt_pred={rec['transient_dUi_dt_pred']:.4f}, "
                  f"tot_budget={rec['exact_transient_plus_steady_pred']:.4f}, "
                  f"Ti_late={rec['Ti_late']:.4f}, theta_late={rec['theta_late']:.4f} ({wall:.1f}s)", flush=True)
        out["scan_B2_ion_replenishment"] = scan_B2

        # 5b. Extended-time check on Scan B2 nu_i=5e-2 (tmax=480 wpi) to track post-burst evolution
        print("\n=== 5b. Extended-Time Diagnostic: Scan B2 nu_i=5e-2 (tmax=480 wpi) ===", flush=True)
        df_ext, wall_ext = run_case(
            binary, workdir, "scanB2_nui5e-2_long", Nx=64, Nve=448, Nvi=224, Lx=32.0,
            ve_min=-22.0, ve_max=8.0, vi_min_cs=-8.0, vi_max_cs=6.0,
            mu=100, theta0=0.02, E_ext=1e-3, nu_repl_wpi=5.0e-2, repl_ions_only=1,
            ud0=0.0, dt=0.125, tmax_wpi=480.0, eps=1e-5, diag=40, qn_init=1,
        )
        ext_windows = []
        for t1, t2 in [(120.0, 240.0), (240.0, 360.0), (360.0, 480.0)]:
            wdf = df_ext[(df_ext["t_wpi"] >= t1) & (df_ext["t_wpi"] <= t2)]
            dt_w = float(wdf.iloc[-1]["t_wpi"] - wdf.iloc[0]["t_wpi"])
            mEa = float(wdf.iloc[-1]["int_Eanom_wpi"] - wdf.iloc[0]["int_Eanom_wpi"]) / (dt_w * 1e-3)
            dQi_w = float(wdf.iloc[-1]["int_Qi_wpe"] - wdf.iloc[0]["int_Qi_wpe"])
            dEa_w = float(wdf.iloc[-1]["int_Eanom_wpi"] - wdf.iloc[0]["int_Eanom_wpi"])
            vph_w = dQi_w / dEa_w if abs(dEa_w) > 1e-10 else float("nan")
            dUi_dt_w = 0.5 * float(wdf.iloc[-1]["Ti_over_Z"] - wdf.iloc[0]["Ti_over_Z"]) / dt_w
            Ui_ex_w = 0.5 * (float(wdf["Ti_over_Z"].mean()) - 0.02)
            ui2_w = float((wdf["ui"] ** 2).mean())
            steady_w = (5.0e-2 * (Ui_ex_w - 0.5 * 100.0 * ui2_w)) / (vph_w * 1e-3) if (not math.isnan(vph_w) and vph_w > 0) else 0.0
            trans_w = dUi_dt_w / (vph_w * 1e-3) if (not math.isnan(vph_w) and vph_w > 0) else 0.0
            ext_windows.append({
                "window_wpi": [t1, t2],
                "mean_Eanom_over_E": mEa,
                "steady_repl_only_pred": steady_w,
                "transient_dUi_dt_pred": trans_w,
                "exact_budget_pred": steady_w + trans_w,
                "Ti_mean": float(wdf["Ti_over_Z"].mean()),
                "Te_mean": float(wdf["Te"].mean()),
                "theta_mean": float(wdf["theta"].mean()),
                "Ud_mean": float(wdf["Ud"].mean()),
                "vph_eff_cs0": None if math.isnan(vph_w) else vph_w,
            })
            print(f"  [{t1:3.0f},{t2:3.0f}]: mean(Ea/E)={mEa:.4f} (steady={steady_w:.4f}, dUi/dt={trans_w:.4f}), "
                  f"Ti={wdf['Ti_over_Z'].mean():.4f}, th={wdf['theta'].mean():.4f}, Ud={wdf['Ud'].mean():.2f}", flush=True)
        out["scan_B2_long_nu5e2"] = {"wall_s": round(wall_ext, 2), "windows": ext_windows}

        # 6. Scan C: Temperature ratio, mass ratio, cold+hot ions, non-Maxwellian electrons
        print("\n=== 6. Scan C: Regimes (theta0, mu, cold+hot ions, non-Maxwellian e) ===", flush=True)
        scan_C_specs = [
            ("theta0_0.05", dict(mu=100, theta0=0.05, E_ext=1e-3, tmax_wpi=220.0, e_kind="maxwellian", e_param=2.0, fc=0.0)),
            ("theta0_0.10", dict(mu=100, theta0=0.10, E_ext=1e-3, tmax_wpi=220.0, e_kind="maxwellian", e_param=2.0, fc=0.0)),
            ("theta0_0.25", dict(mu=100, theta0=0.25, E_ext=1e-3, tmax_wpi=220.0, e_kind="maxwellian", e_param=2.0, fc=0.0)),
            ("mu_400",      dict(mu=400, theta0=0.02, E_ext=5e-4, tmax_wpi=220.0, e_kind="maxwellian", e_param=2.0, fc=0.0)),
            ("cold_hot_fc01", dict(mu=100, theta0=0.01, E_ext=1e-3, tmax_wpi=220.0, e_kind="maxwellian", e_param=2.0, fc=0.1, theta_h=1.0)),
            ("dum3d_p5",    dict(mu=100, theta0=0.10, E_ext=1e-3, tmax_wpi=220.0, e_kind="dum3d", e_param=5.0, fc=0.0)),
            ("kappa_3",     dict(mu=100, theta0=0.10, E_ext=1e-3, tmax_wpi=220.0, e_kind="kappa", e_param=3.0, fc=0.0,
                                 ve_min=-22.0, ve_max=14.0, Nve=512)),
        ]
        scan_C = []
        for name, pars in scan_C_specs:
            nvi = 512 if pars.get("fc", 0.0) > 0 else 192
            kw = dict(Nx=64, Nve=384, Nvi=nvi, Lx=32.0, ve_min=-13.0, ve_max=7.0,
                      vi_min_cs=-6.0, vi_max_cs=4.0,
                      ud0=0.0, dt=0.125, eps=1e-5, diag=40, qn_init=1)
            kw.update(pars)
            df, wall = run_case(binary, workdir, f"scanC_{name}", **kw)
            rec = summarize_nl(df, pars["mu"], pars["theta0"], pars["E_ext"], 0.0, wall,
                               {"case": name, "e_kind": pars["e_kind"], "e_param": pars["e_param"], "fc": pars["fc"]})
            scan_C.append(rec)
            print(f"  {name:14s}: t_sat={rec['t_sat_wpi']:5.1f}, Ud_sat={rec['Ud_sat']:.3f}, "
                  f"mean(Ea/E)={rec['mean_Eanom_over_E']:.4f}, Ti/Z={rec['Ti_over_Z_final']:.4f}, "
                  f"Te={rec['Te_final']:.3f}, theta={rec['theta_final']:.4f} ({wall:.1f}s)", flush=True)
        out["scan_C_regimes"] = scan_C

    out_path = os.path.join(HERE, "part3_vlasov_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL 1D1V VLASOV SUITE COMPLETE in {time.time()-t_start:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
