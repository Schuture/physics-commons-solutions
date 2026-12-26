#!/usr/bin/env python3
"""
Experiment 2: Full nonlinear (NL) and quasilinear (QL) 2D periodic dealiased
Boussinesq pseudospectral DNS suite measuring exact time-averaged budgets of
P_+, P_-, P_m, E_+, E_-, E_U, E_B and all triad-class fluxes:
  WWS_same_U, WWS_opp_U, WWS_same_B, WWS_opp_B, WWW_same, WWW_mixed, diss.

Suites:
  A: Spontaneous VSHF (uniform rm = 0.1 on all kx = 0 modes, U(0) = B(0) = 0,
     kf = 6, N = 31.62, eps = 6.0, nu = 1e-3), comparing:
       - isotropic_vort (NL and QL)
       - balanced_two_sign (NL and QL)
       - single_sign (NL and QL)
  B: Scale-separated evolving shear (rm = 0.05 on |kz| = 1, rm = 0.5 on |kz| > 1,
     initialized with modest seed U(z) = 1.0 cos(z) so the shear evolves freely
     under wave forcing; we test whether waves amplify/sustain or damp U(z)!):
       - B1 (single_sign, NL vs QL) across N = 10, 20, 40, 80 at fixed eps = 1.0, kf = 8
       - B2 (single_sign, NL vs QL) across eps = 0.25, 1.0, 4.0 at fixed N = 40, kf = 8
       - B3 (single_sign, NL) scale separation kf = 6, 8, 12 at N = 40, eps = 1.0 (res=128)
       - B4 (balanced_two_sign, NL and QL) at N = 40, kf = 8, eps = 1.0
       - B5 (single_sign, NL, no_B_mean=True vs False) isolating mean-buoyancy B(z) scattering
       - B6 (single_sign, NL) unseeded U(0) = 0 at kf = 8, N = 40, eps = 2.0 (does m=1 grow spontaneously?)
  C: Resolution & timestep convergence tables for a representative turbulent NL run
     (res = 64, 96, 128, 192; dt = 0.02, 0.01, 0.005 — same deterministic noise seed!).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_dns_experiments.py
"""
import json
import os
import time
import numpy as np
from dns_2d_boussinesq import Boussinesq2D, make_wave_forcing


def run_case(name, Nx=96, N=31.6227766, kf=6.0, dk=1.0, eps=6.0,
             forcing_type="isotropic_vort", mode="NL",
             r=1.0, rm=0.1, nu=1e-3, nu4=0.0,
             dt=0.01, t_end=35.0, t_avg_start=20.0,
             seed=42, U_init_amp=0.0, U_init_m=1,
             rm_mode_overrides=None, no_B_mean=False, no_U_mean=False,
             sample_every=20, save_timeseries=False):
    t0 = time.perf_counter()
    sim = Boussinesq2D(
        Nx=Nx, Nz=Nx, Lx=2.0 * np.pi, Lz=2.0 * np.pi,
        N=N, r=r, rm=rm, nu=nu, nu4=nu4,
        dealias=True, mode=mode,
        no_B_mean=no_B_mean, no_U_mean=no_U_mean,
        rm_mode_overrides=rm_mode_overrides,
    )
    if U_init_amp > 0.0:
        U_hat = np.zeros(Nx, dtype=complex)
        U_hat[U_init_m] = 0.5 * U_init_amp
        U_hat[-U_init_m] = 0.5 * U_init_amp
        sim.set_wave_amplitudes(np.zeros_like(sim.zeta), np.zeros_like(sim.b), U_hat=U_hat)

    forcing, f_info = make_wave_forcing(sim, kf=kf, dk=dk, eps=eps, forcing_type=forcing_type, seed=seed)
    nsteps = int(round(t_end / dt))

    # Accumulators for time average over t >= t_avg_start
    diag_keys = None
    ch_names = ["WWS_same_U", "WWS_opp_U", "WWS_same_B", "WWS_opp_B", "WWW_same", "WWW_mixed", "diss"]
    rate_keys = ["dEp", "dEm", "dEU", "dEB", "dPp", "dPm", "dPmean"]
    diag_sum = {}
    ch_sum = {c: {rk: 0.0 for rk in rate_keys} for c in ch_names}
    max_res = 0.0
    n_avg = 0
    ts_rec = []

    for step in range(nsteps + 1):
        if step % sample_every == 0:
            d = sim.diagnostics()
            if save_timeseries and (step % (sample_every * 5) == 0):
                ts_rec.append({
                    "t": d["t"], "E_U": d["E_U"], "E_plus": d["E_plus"], "E_minus": d["E_minus"],
                    "E_B": d["E_B"], "P_plus": d["P_plus"], "P_minus": d["P_minus"],
                    "Up_over_N": d["Up_rms_over_N"], "Fr": d["Fr_wave"], "m_dom": d["m_dom"],
                })
            if sim.t >= t_avg_start - 1e-12:
                b = sim.compute_budgets()
                if diag_keys is None:
                    diag_keys = list(d.keys())
                    diag_sum = {k: 0.0 for k in diag_keys}
                for k in diag_keys:
                    diag_sum[k] += d[k]
                for c in ch_names:
                    for rk in rate_keys:
                        ch_sum[c][rk] += b["channels"][c][rk]
                max_res = max(max_res, b["dPp_residual"], b["dPm_residual"],
                              b["dEp_residual"], b["dEm_residual"], b["dEU_residual"], b["dEB_residual"])
                n_avg += 1
        if step < nsteps:
            sim.step_ifrk4(dt, forcing=forcing)

    diag_avg = {k: float(diag_sum[k] / n_avg) for k in diag_keys}
    ch_avg = {c: {rk: float(ch_sum[c][rk] / n_avg) for rk in rate_keys} for c in ch_names}

    # Normalized summary metrics
    eps_t = f_info["eps_target"]
    I_P_target = (kf / N) * (f_info["eps_plus"] - f_info["eps_minus"])
    I_P_scale = (kf / N) * eps_t  # positive reference scale for pseudomomentum rates
    Ew = diag_avg["E_plus"] + diag_avg["E_minus"]
    # Energy transfer to shear U (positive = waves energize shear!)
    T_w2U_same = ch_avg["WWS_same_U"]["dEU"]
    T_w2U_opp = ch_avg["WWS_opp_U"]["dEU"]
    T_w2U_tot = T_w2U_same + T_w2U_opp
    # Energy transfer to mean buoyancy B
    T_w2B_tot = ch_avg["WWS_same_B"]["dEB"] + ch_avg["WWS_opp_B"]["dEB"]
    # Pseudomomentum flux ratios (normalized by I_P_scale = (kf/N)*eps)
    def p_norm(c, rk="dPp"):
        return ch_avg[c][rk] / I_P_scale

    # Ratio of P_+ <-> P_- breaking fluxes to total WWS energy-transfer proxy (T_w2U_same * kf/N)
    # and to I_P_scale
    breaking_P_tot_abs = (
        abs(ch_avg["WWS_opp_U"]["dPp"]) + abs(ch_avg["WWS_opp_B"]["dPp"])
        + abs(ch_avg["WWW_mixed"]["dPp"])
    )
    elapsed = time.perf_counter() - t0
    out = {
        "name": name,
        "params": {
            "Nx": Nx, "N": N, "kf": kf, "dk": dk, "eps": eps,
            "forcing_type": forcing_type, "mode": mode,
            "r": r, "rm": rm, "nu": nu, "nu4": nu4,
            "dt": dt, "t_end": t_end, "t_avg_start": t_avg_start,
            "seed": seed, "U_init_amp": U_init_amp, "U_init_m": U_init_m,
            "rm_mode_overrides": rm_mode_overrides,
            "no_B_mean": no_B_mean, "no_U_mean": no_U_mean,
            "n_avg": n_avg,
        },
        "avg": diag_avg,
        "channels": ch_avg,
        "summary": {
            "E_U_over_E_w": float(diag_avg["E_U"] / max(Ew, 1e-30)),
            "abs_Pm_over_Pp": float(abs(diag_avg["P_minus"]) / max(abs(diag_avg["P_plus"]), 1e-30)),
            "Em_over_Ep": float(diag_avg["E_minus"] / max(diag_avg["E_plus"], 1e-30)),
            "kf_over_m_centroid": float(kf / max(diag_avg["m_centroid"], 1e-30)) if diag_avg["m_centroid"] > 0 else 0.0,
            "kf_over_m_dom": float(kf / max(diag_avg["m_dom"], 1e-30)) if diag_avg["m_dom"] > 0 else 0.0,
            "U_rms_over_cx": float(diag_avg["U_rms"] / (N / kf)),
            "T_w2U_over_eps": float(T_w2U_tot / eps_t),
            "T_w2U_same_over_eps": float(T_w2U_same / eps_t),
            "T_w2U_opp_over_eps": float(T_w2U_opp / eps_t),
            "T_w2B_over_eps": float(T_w2B_tot / eps_t),
            "dPp_WWS_same_U_norm": float(p_norm("WWS_same_U", "dPp")),
            "dPp_WWS_opp_U_norm": float(p_norm("WWS_opp_U", "dPp")),
            "dPp_WWS_same_B_norm": float(p_norm("WWS_same_B", "dPp")),
            "dPp_WWS_opp_B_norm": float(p_norm("WWS_opp_B", "dPp")),
            "dPp_WWW_same_norm": float(p_norm("WWW_same", "dPp")),
            "dPp_WWW_mixed_norm": float(p_norm("WWW_mixed", "dPp")),
            "dPm_WWS_opp_U_norm": float(p_norm("WWS_opp_U", "dPm")),
            "dPm_WWS_opp_B_norm": float(p_norm("WWS_opp_B", "dPm")),
            "dPm_WWW_mixed_norm": float(p_norm("WWW_mixed", "dPm")),
            "dPmean_WWS_same_U_norm": float(p_norm("WWS_same_U", "dPmean")),
            "dPmean_WWS_same_B_norm": float(p_norm("WWS_same_B", "dPmean")),
            "dPmean_tot_norm": float(sum(p_norm(c, "dPmean") for c in ch_names if c != "diss")),
            "dEp_WWW_mixed_over_eps": float(ch_avg["WWW_mixed"]["dEp"] / eps_t),
            "dEU_check_diss": float(-ch_avg["diss"]["dEU"] / eps_t),
            "dE_diss_tot_over_eps": float(-(ch_avg["diss"]["dEp"] + ch_avg["diss"]["dEm"] + ch_avg["diss"]["dEU"] + ch_avg["diss"]["dEB"]) / eps_t),
            "breaking_P_tot_abs_norm": float(breaking_P_tot_abs / I_P_scale),
            "max_budget_residual": float(max_res),
        },
        "elapsed_s": float(elapsed),
    }
    if save_timeseries:
        out["timeseries"] = ts_rec

    s = out["summary"]
    a = out["avg"]
    print(f"[{name:24s}] {elapsed:5.1f}s | EU/Ew={s['E_U_over_E_w']:5.2f} Up/N={a['Up_rms_over_N']:.3f} "
          f"Fr={a['Fr_wave']:.3f} m={a['m_dom']:.0f} dN2={a['dN2_rms_over_N2']:.3f} | "
          f"|Pm|/Pp={s['abs_Pm_over_Pp']:.3e} | T_U/e={s['T_w2U_over_eps']:+.3f} "
          f"(same={s['T_w2U_same_over_eps']:+.3f},opp={s['T_w2U_opp_over_eps']:+.3f}) | "
          f"P+flux[oU={s['dPp_WWS_opp_U_norm']:+.2e},oB={s['dPp_WWS_opp_B_norm']:+.2e},"
          f"WWWm={s['dPp_WWW_mixed_norm']:+.2e},sU={s['dPp_WWS_same_U_norm']:+.2e}] | "
          f"D/e={s['dE_diss_tot_over_eps']:.3f}")
    return out


def main():
    results = {}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_dns_budgets.json")

    def save_now():
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)

    print("=== SUITE A: Unbiased Spontaneous VSHF (kf=6, N=31.62, eps=8.0, rm=0.1, nu=1e-3, res=96) ===")
    suite_a = []
    for name, ftype, mode in [
        ("A1_iso_NL", "isotropic_vort", "NL"),
        ("A2_iso_QL", "isotropic_vort", "QL"),
        ("A3_bal_NL", "balanced_two_sign", "NL"),
        ("A4_sin_NL", "single_sign", "NL"),
        ("A5_sin_QL", "single_sign", "QL"),
    ]:
        r = run_case(name, Nx=96, N=31.6227766, kf=6.0, dk=1.0, eps=8.0,
                     forcing_type=ftype, mode=mode, r=1.0, rm=0.1, nu=1e-3,
                     dt=0.01, t_end=35.0, t_avg_start=20.0, seed=42,
                     save_timeseries=(name in ("A1_iso_NL", "A4_sin_NL")))
        suite_a.append(r)
    results["suite_A_spontaneous"] = suite_a
    save_now()

    print("\n=== SUITE B1: Scale-Separated Evolving Shear vs N (kf=8, m_U=1, eps=1.0, single_sign, res=96) ===")
    # Low drag rm=0.05 on m=1, normal drag r=1.0 on higher mean modes; modest seed U=1.5 cos(z)
    rm_ov = {1: 0.05, 2: 0.5, 3: 1.0, 4: 1.0}
    suite_b1 = []
    for N_val in [10.0, 20.0, 40.0, 80.0]:
        for mode in ["NL", "QL"]:
            r = run_case(f"B1_N{int(N_val)}_{mode}", Nx=96, N=N_val, kf=8.0, dk=1.0, eps=1.0,
                         forcing_type="single_sign", mode=mode, r=1.0, rm=0.5, nu=5e-4,
                         dt=0.01, t_end=30.0, t_avg_start=15.0, seed=7,
                         U_init_amp=1.5, U_init_m=1, rm_mode_overrides=rm_ov,
                         save_timeseries=(N_val == 40.0))
            suite_b1.append(r)
    results["suite_B1_sweep_N"] = suite_b1
    save_now()

    print("\n=== SUITE B2: Scale-Separated Evolving Shear vs eps (Fr) (kf=8, m_U=1, N=40, single_sign, res=96) ===")
    suite_b2 = []
    for eps_val in [0.1, 0.4, 2.0, 6.0]:
        for mode in ["NL", "QL"]:
            r = run_case(f"B2_eps{eps_val}_{mode}", Nx=96, N=40.0, kf=8.0, dk=1.0, eps=eps_val,
                         forcing_type="single_sign", mode=mode, r=1.0, rm=0.5, nu=5e-4,
                         dt=0.01, t_end=30.0, t_avg_start=15.0, seed=11,
                         U_init_amp=1.5, U_init_m=1, rm_mode_overrides=rm_ov)
            suite_b2.append(r)
    results["suite_B2_sweep_eps"] = suite_b2
    save_now()

    print("\n=== SUITE B3: Scale Separation kf/m_U = 6, 8, 12 (m_U=1, N=40, eps=1.0, single_sign, NL, res=128) ===")
    suite_b3 = []
    for kf_val in [6.0, 8.0, 12.0]:
        r = run_case(f"B3_kf{int(kf_val)}_NL", Nx=128, N=40.0, kf=kf_val, dk=1.0, eps=1.0,
                     forcing_type="single_sign", mode="NL", r=1.0, rm=0.5, nu=3e-4,
                     dt=0.008, t_end=28.0, t_avg_start=14.0, seed=19,
                     U_init_amp=1.5, U_init_m=1, rm_mode_overrides=rm_ov)
        suite_b3.append(r)
    results["suite_B3_scale_sep"] = suite_b3
    save_now()

    print("\n=== SUITE B4-B6: Balanced forcing, no-B-mean control, and unseeded m=1 (N=40, kf=8, eps=1.0, res=96) ===")
    suite_ctrl = []
    suite_ctrl.append(run_case("B4_bal_NL", Nx=96, N=40.0, kf=8.0, dk=1.0, eps=1.0,
                               forcing_type="balanced_two_sign", mode="NL", r=1.0, rm=0.5, nu=5e-4,
                               dt=0.01, t_end=30.0, t_avg_start=15.0, seed=7,
                               U_init_amp=1.5, U_init_m=1, rm_mode_overrides=rm_ov))
    suite_ctrl.append(run_case("B4_bal_QL", Nx=96, N=40.0, kf=8.0, dk=1.0, eps=1.0,
                               forcing_type="balanced_two_sign", mode="QL", r=1.0, rm=0.5, nu=5e-4,
                               dt=0.01, t_end=30.0, t_avg_start=15.0, seed=7,
                               U_init_amp=1.5, U_init_m=1, rm_mode_overrides=rm_ov))
    suite_ctrl.append(run_case("B5_noB_NL", Nx=96, N=40.0, kf=8.0, dk=1.0, eps=1.0,
                               forcing_type="single_sign", mode="NL", r=1.0, rm=0.5, nu=5e-4,
                               dt=0.01, t_end=30.0, t_avg_start=15.0, seed=7,
                               U_init_amp=1.5, U_init_m=1, rm_mode_overrides=rm_ov, no_B_mean=True))
    # High-eps no-B control on spontaneous VSHF (A4_sin_NL had strong dN2!)
    suite_ctrl.append(run_case("B5_spont_noB_NL", Nx=96, N=31.6227766, kf=6.0, dk=1.0, eps=8.0,
                               forcing_type="single_sign", mode="NL", r=1.0, rm=0.1, nu=1e-3,
                               dt=0.01, t_end=35.0, t_avg_start=20.0, seed=42, no_B_mean=True))
    # Unseeded m=1 (does m=1 spontaneously emerge and sustain with strong shear?)
    suite_ctrl.append(run_case("B6_unseeded_NL", Nx=96, N=40.0, kf=8.0, dk=1.0, eps=4.0,
                               forcing_type="single_sign", mode="NL", r=1.0, rm=0.5, nu=5e-4,
                               dt=0.01, t_end=45.0, t_avg_start=30.0, seed=7,
                               U_init_amp=0.0, rm_mode_overrides=rm_ov, save_timeseries=True))
    # Critical-layer strong seeded shear U_init=6.0 (c_x = 40/8 = 5.0!) at N=40, kf=8, single_sign
    suite_ctrl.append(run_case("B7_critlayer_NL", Nx=128, N=40.0, kf=8.0, dk=1.0, eps=1.0,
                               forcing_type="single_sign", mode="NL", r=1.0, rm=0.5, nu=5e-4,
                               dt=0.005, t_end=30.0, t_avg_start=15.0, seed=7,
                               U_init_amp=6.0, U_init_m=1, rm_mode_overrides={1: 0.02, 2: 0.5, 3: 1.0, 4: 1.0},
                               sample_every=40))
    suite_ctrl.append(run_case("B7_critlayer_QL", Nx=128, N=40.0, kf=8.0, dk=1.0, eps=1.0,
                               forcing_type="single_sign", mode="QL", r=1.0, rm=0.5, nu=5e-4,
                               dt=0.005, t_end=30.0, t_avg_start=15.0, seed=7,
                               U_init_amp=6.0, U_init_m=1, rm_mode_overrides={1: 0.02, 2: 0.5, 3: 1.0, 4: 1.0},
                               sample_every=40))
    results["suite_B_controls"] = suite_ctrl
    save_now()

    print("\n=== SUITE C: Resolution & Timestep Convergence Table (A4_sin_NL parameters, t_end=25) ===")
    suite_c = []
    # Pure resolution convergence at fixed dt=0.005, plus pure dt convergence at fixed Nx=96
    for Nx_c, dt_c in [(64, 0.005), (96, 0.005), (128, 0.005), (192, 0.005), (96, 0.02), (96, 0.01), (96, 0.0025)]:
        r = run_case(f"C_N{Nx_c}_dt{dt_c}", Nx=Nx_c, N=31.6227766, kf=6.0, dk=1.0, eps=8.0,
                     forcing_type="single_sign", mode="NL", r=1.0, rm=0.1, nu=1e-3,
                     dt=dt_c, t_end=25.0, t_avg_start=15.0, seed=42, sample_every=int(round(0.2 / dt_c)))
        suite_c.append(r)
    results["suite_C_convergence"] = suite_c
    save_now()

    print(f"\nAll DNS suites completed and saved to {out_path}")


if __name__ == "__main__":
    main()
