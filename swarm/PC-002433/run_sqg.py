#!/usr/bin/env python3
"""Production runner for PC-002433 2D SQG forcing-universality experiments."""

import argparse
import json
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sqg_solver import SQGConfig, SQGSolver
from sqg_analysis import (
    exact_khm_snapshot,
    high_order_sf_snapshot,
    make_log_shifts,
    refined_similarity_snapshot,
)


def make_r_edges(N, L=2.0 * math.pi, n_bins=52):
    dx = L / N
    # Exact small integer grid rings up to 6*dx, then log-spaced up to L/2
    r_lin = (np.arange(0, 7) + 0.5) * dx
    r_log = np.geomspace(r_lin[-1], 0.49 * L, n_bins)
    return np.unique(np.concatenate(([0.5 * dx], r_lin, r_log)))


def make_rss_ells(N, L=2.0 * math.pi, n_ells=24):
    dx = L / N
    return np.geomspace(2.0 * dx, 0.35 * L, n_ells)


def run_experiment(args):
    os.makedirs(args.outdir, exist_ok=True)
    cfg = SQGConfig(
        N=args.N,
        L=2.0 * math.pi,
        nu=args.nu,
        m_visc=args.m_visc,
        alpha=args.alpha,
        damp_type=args.damp_type,
        k_damp=args.k_damp,
        forcing=args.forcing,
        I_inj=args.I_inj,
        k_f=args.k_f,
        dk_f=args.dk_f,
        tau_f=args.tau_f,
        f0=args.f0,
        sign_conv=args.sign_conv,
        dt=args.dt_max,
        cfl_max=args.cfl_max,
        adaptive_dt=True,
        seed=args.seed,
        workers=args.workers,
        dtype=args.dtype,
    )
    solver = SQGSolver(cfg)
    if args.init_from:
        solver.load_state_upsampled(args.init_from)
        if args.verbose:
            d0 = solver.diagnostics()
            print(f"[{args.name} LOAD] from {args.init_from}: E={d0['E']:.3f} H={d0['H']:.3f}", flush=True)
    else:
        solver.init_random(k_init=args.k_f, E_init=args.E_init)

    t0 = time.perf_counter()
    diag_list = []
    t_next_diag = args.dt_diag

    # Spinup phase
    while solver.t < args.t_spin:
        dt = min(solver.compute_cfl_dt(), args.t_spin - solver.t)
        solver.step(dt)
        if solver.t >= t_next_diag - 1e-12:
            d = solver.diagnostics()
            diag_list.append(d)
            t_next_diag += args.dt_diag
            if args.verbose and len(diag_list) % 10 == 0:
                print(
                    f"[{args.name} SPIN] t={d['t']:.2f}/{args.t_spin:.1f} step={solver.step_count} "
                    f"E={d['E']:.3f} H={d['H']:.3f} eps_nu={d['eps_nu']:.3f} eps_a={d['eps_alpha']:.3f} "
                    f"I={d['I_inj']:.3f} phi={d['phi_nu']:.3f} skew={d['th_skew']:+.2f} flat={d['th_flat']:.2f}",
                    flush=True,
                )

    t_spin_done = solver.t
    t_spin_wall = time.perf_counter() - t0
    steps_spin = solver.step_count

    # Production sampling setup
    r_edges = make_r_edges(cfg.N, cfg.L, n_bins=args.n_rbins)
    shifts = make_log_shifts(cfg.N, n_max=args.n_shifts)
    ell_rss = make_rss_ells(cfg.N, cfg.L, n_ells=args.n_rss_ells)

    prod_diags = []
    spec_Ek, spec_Tk, spec_Pik, spec_Dnu, spec_Dal, spec_Hk, spec_PiHk = [], [], [], [], [], [], []
    khm_blocks = {
        k: []
        for k in [
            "S3_par", "S3_per", "S5_par", "S5_per", "S7_par", "S7_per",
            "S4_th_fft", "S6_th_fft", "ce2_fft", "ce4_fft",
            "SH_par", "SH_per", "S2_th", "S2_up", "S2_ut",
            "M_r", "M0", "D_r", "D0", "Q_r", "Q0", "K_r", "K0", "a_om_par", "a_om_per",
        ]
    }
    sf_blocks = {
        k: []
        for k in [
            "S_th", "S_up", "S_ut", "S_mix", "S_wg",
            "S3_th", "S3_up", "S3_ut", "S3_mix", "S3_mix_per", "SH_par",
            "S4_th_s", "S4_up_s",
            "cond_eps_0", "cond_eps_2", "cond_eps_4", "cond_eps_2_sym", "cond_eps_4_sym",
            "S2_th_x", "S2_th_y", "S3_mix_x", "S3_mix_y",
        ]
    }
    rss_blocks = {"moments": [], "log_mean": [], "log_var": [], "eps_mean": []}
    snap_times = []
    r_khm_ref = None
    cnt_khm_ref = None
    r_sf_ref = None
    p_sf_ref = None
    q_rss_ref = None
    k_arr_ref = None

    t_end = t_spin_done + args.t_prod
    t_next_snap = t_spin_done + args.dt_snap
    t_next_diag = t_spin_done + args.dt_diag

    # Time-weighted average accumulator for exact white-noise balance diagnostics
    dt_sum = 0.0
    while solver.t < t_end - 1e-12:
        dt = min(solver.compute_cfl_dt(), t_end - solver.t, t_next_snap - solver.t + 1e-13)
        dt = max(dt, 1e-8)
        solver.step(dt)
        dt_sum += dt

        if solver.t >= t_next_diag - 1e-12:
            d = solver.diagnostics()
            diag_list.append(d)
            prod_diags.append(d)
            t_next_diag += args.dt_diag

        if solver.t >= t_next_snap - 1e-12:
            snap_times.append(solver.t)
            k_arr, Ek, Tk, Pik, Dnu, Dal, Hk, PiHk = solver.spectrum_and_flux()
            k_arr_ref = k_arr
            spec_Ek.append(Ek)
            spec_Tk.append(Tk)
            spec_Pik.append(Pik)
            spec_Dnu.append(Dnu)
            spec_Dal.append(Dal)
            spec_Hk.append(Hk)
            spec_PiHk.append(PiHk)

            if not args.spec_only:
                khm = exact_khm_snapshot(solver, r_edges)
                r_khm_ref = khm["r"]
                cnt_khm_ref = khm["cnt"]
                for key in khm_blocks:
                    khm_blocks[key].append(khm[key])

                sf = high_order_sf_snapshot(solver, shifts=shifts)
                r_sf_ref = sf["r"]
                p_sf_ref = sf["p_list"]
                for key in sf_blocks:
                    sf_blocks[key].append(sf[key])

                rss = refined_similarity_snapshot(solver, ell_rss)
                q_rss_ref = rss["q_list"]
                rss_blocks["moments"].append(rss["moments"])
                rss_blocks["log_mean"].append(rss["log_mean"])
                rss_blocks["log_var"].append(rss["log_var"])
                rss_blocks["eps_mean"].append(rss["eps_mean"])

            t_next_snap += args.dt_snap
            if args.verbose:
                d = prod_diags[-1] if prod_diags else solver.diagnostics()
                wall = time.perf_counter() - t0
                print(
                    f"[{args.name} PROD] snap={len(snap_times)} t={solver.t:.2f}/{t_end:.1f} "
                    f"wall={wall:.1f}s E={d['E']:.3f} eps_nu={d['eps_nu']:.3f} eps_a={d['eps_alpha']:.3f} "
                    f"phi={d['phi_nu']:.3f} k_nu={d['k_nu']:.1f} skew={d['th_skew']:+.2f} flat={d['th_flat']:.2f}",
                    flush=True,
                )

    total_wall = time.perf_counter() - t0
    if args.save_state:
        solver.save_state(args.save_state)

    # Save diagnostics
    keys_d = list(diag_list[0].keys())
    diag_arrs = {k: np.array([d[k] for d in diag_list], dtype=np.float64) for k in keys_d}
    diag_arrs["t_spin_done"] = np.array(t_spin_done)
    np.savez_compressed(os.path.join(args.outdir, "diag.npz"), **diag_arrs)

    # Save spectra (mean + per-snapshot for error bars)
    np.savez_compressed(
        os.path.join(args.outdir, "spec.npz"),
        k=k_arr_ref,
        t=np.array(snap_times),
        E_k=np.array(spec_Ek),
        T_k=np.array(spec_Tk),
        Pi_k=np.array(spec_Pik),
        D_nu=np.array(spec_Dnu),
        D_al=np.array(spec_Dal),
        H_k=np.array(spec_Hk),
        PiH_k=np.array(spec_PiHk),
    )

    if not args.spec_only and snap_times:
        khm_save = {"r": r_khm_ref, "cnt": cnt_khm_ref, "t": np.array(snap_times)}
        for key, val in khm_blocks.items():
            khm_save[key] = np.array(val)
        np.savez_compressed(os.path.join(args.outdir, "khm.npz"), **khm_save)

        sf_save = {"r": r_sf_ref, "p_list": p_sf_ref, "t": np.array(snap_times)}
        for key, val in sf_blocks.items():
            sf_save[key] = np.array(val)
        np.savez_compressed(os.path.join(args.outdir, "sf.npz"), **sf_save)

        np.savez_compressed(
            os.path.join(args.outdir, "rss.npz"),
            ell=ell_rss,
            q_list=q_rss_ref,
            t=np.array(snap_times),
            moments=np.array(rss_blocks["moments"]),
            log_mean=np.array(rss_blocks["log_mean"]),
            log_var=np.array(rss_blocks["log_var"]),
            eps_mean=np.array(rss_blocks["eps_mean"]),
        )

    # Summary statistics over production window
    p_E = np.array([d["E"] for d in prod_diags])
    p_H = np.array([d["H"] for d in prod_diags])
    p_en = np.array([d["eps_nu"] for d in prod_diags])
    p_ea = np.array([d["eps_alpha"] for d in prod_diags])
    p_gn = np.array([d["gamma_nu"] for d in prod_diags])
    p_ga = np.array([d["gamma_alpha"] for d in prod_diags])
    p_I = np.array([d["I_inj"] for d in prod_diags])
    p_eta = np.array([d["eta_inj"] for d in prod_diags])
    p_sk = np.array([d["th_skew"] for d in prod_diags])
    p_fl = np.array([d["th_flat"] for d in prod_diags])

    mean_E = float(np.mean(p_E))
    mean_H = float(np.mean(p_H))
    mean_en = float(np.mean(p_en))
    mean_ea = float(np.mean(p_ea))
    mean_gn = float(np.mean(p_gn))
    mean_ga = float(np.mean(p_ga))
    mean_I = float(np.mean(p_I))
    mean_eta = float(np.mean(p_eta))
    k_nu = mean_en / mean_gn if mean_gn > 0 else float("nan")
    k_alpha = mean_ea / mean_ga if mean_ga > 0 else float("nan")
    k_I = mean_I / mean_eta if mean_eta > 0 else solver.exact_kI
    l_I = 2.0 * math.pi / k_I if (k_I and math.isfinite(k_I) and k_I > 0) else float("nan")
    tau_I = (mean_en ** (-1.0 / 3.0)) * (k_I ** (-2.0 / 3.0)) if (mean_en > 0 and math.isfinite(k_I)) else float("nan")
    # Effective dissipative scale for hyperviscosity m: nu_m * k_diss^{2m - 2/3} ~ eps_nu^{1/3} => k_diss = (eps_nu / nu_m^3)^{1 / (6m - 2)}
    k_diss_m = (mean_en / (cfg.nu ** 3)) ** (1.0 / (6.0 * cfg.m_visc - 2.0)) if (mean_en > 0 and cfg.nu > 0) else float("nan")
    k_eta = k_diss_m if cfg.m_visc == 1 else float("nan")
    # Hyperviscous Reynolds number Re_I = eps_nu^{1/3} l_I^{2m - 2/3} / nu_m = (k_diss_m / k_I)^{2m - 2/3}
    Re_I = (k_diss_m / k_I) ** (2.0 * cfg.m_visc - 2.0 / 3.0) if (math.isfinite(k_diss_m) and math.isfinite(k_I) and k_I > 0) else float("nan")
    Re_l = (l_I * math.sqrt(2.0 * mean_E)) / cfg.nu if cfg.m_visc == 1 else Re_I

    # Check peak of dissipation spectrum D_nu(k) for resolution verification
    Dnu_mean = np.mean(np.array(spec_Dnu), axis=0)
    k_peak_D = float(k_arr_ref[int(np.argmax(Dnu_mean))]) if k_arr_ref is not None else float("nan")

    summary = {
        "name": args.name,
        "config": cfg.to_dict(),
        "wall_total_s": total_wall,
        "wall_spin_s": t_spin_wall,
        "steps_total": solver.step_count,
        "steps_spin": steps_spin,
        "n_snaps": len(snap_times),
        "n_diags_prod": len(prod_diags),
        "t_spin_done": t_spin_done,
        "t_end": solver.t,
        "E_mean": mean_E,
        "E_std": float(np.std(p_E)),
        "H_mean": mean_H,
        "eps_nu_mean": mean_en,
        "eps_nu_std": float(np.std(p_en)),
        "eps_alpha_mean": mean_ea,
        "gamma_nu_mean": mean_gn,
        "gamma_alpha_mean": mean_ga,
        "I_inj_mean": mean_I,
        "eta_inj_mean": mean_eta,
        "budget_err_rel": (mean_en + mean_ea - mean_I) / max(abs(mean_I), 1e-12),
        "ham_budget_err_rel": (mean_gn + mean_ga - mean_eta) / max(abs(mean_eta), 1e-12),
        "phi_nu": mean_en / max(mean_en + mean_ea, 1e-12),
        "phi_nu_vs_I": mean_en / max(mean_I, 1e-12),
        "k_I": k_I,
        "k_alpha": k_alpha,
        "k_nu": k_nu,
        "k_diss_m": k_diss_m,
        "k_eta": k_eta,
        "k_max": solver.k_max,
        "k_max_over_k_diss": solver.k_max / k_diss_m if math.isfinite(k_diss_m) else float("nan"),
        "k_max_over_k_nu": solver.k_max / k_nu if math.isfinite(k_nu) else float("nan"),
        "k_peak_D": k_peak_D,
        "tau_I": tau_I,
        "T_prod_over_tau_I": args.t_prod / tau_I if (math.isfinite(tau_I) and tau_I > 0) else float("nan"),
        "Re_I": Re_I,
        "Re_l": Re_l,
        "th_skew_mean": float(np.mean(p_sk)),
        "th_flat_mean": float(np.mean(p_fl)),
        "exact_k2F": solver.exact_k2F,
        "exact_chi": solver.exact_chi,
    }
    with open(os.path.join(args.outdir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    print(
        f"DONE {args.name}: wall={total_wall:.1f}s steps={solver.step_count} "
        f"E={mean_E:.3f} eps_nu={mean_en:.3f} eps_a={mean_ea:.3f} I={mean_I:.3f} "
        f"budg={summary['budget_err_rel']:+.3f} phi={summary['phi_nu']:.3f} "
        f"k_alpha={k_alpha:.2f} k_I={k_I:.2f} k_nu={k_nu:.1f} k_max/k_d={summary['k_max_over_k_diss']:.2f} "
        f"k_peakD={k_peak_D:.0f} T/tauI={summary['T_prod_over_tau_I']:.1f} "
        f"skew={summary['th_skew_mean']:+.3f} flat={summary['th_flat_mean']:.2f}",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--name", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--N", type=int, default=256)
    p.add_argument("--nu", type=float, default=2e-3)
    p.add_argument("--m_visc", type=int, default=1)
    p.add_argument("--alpha", type=float, default=0.1)
    p.add_argument("--damp_type", default="band")
    p.add_argument("--k_damp", type=float, default=3.0)
    p.add_argument("--forcing", default="W")
    p.add_argument("--I_inj", type=float, default=1.0)
    p.add_argument("--k_f", type=float, default=3.0)
    p.add_argument("--dk_f", type=float, default=0.5)
    p.add_argument("--tau_f", type=float, default=1.0)
    p.add_argument("--f0", type=float, default=1.0)
    p.add_argument("--sign_conv", default="minus")
    p.add_argument("--dt_max", type=float, default=5e-3)
    p.add_argument("--cfl_max", type=float, default=0.65)
    p.add_argument("--init_from", default="")
    p.add_argument("--save_state", default="")
    p.add_argument("--t_spin", type=float, default=20.0)
    p.add_argument("--t_prod", type=float, default=40.0)
    p.add_argument("--dt_diag", type=float, default=0.25)
    p.add_argument("--dt_snap", type=float, default=2.0)
    p.add_argument("--E_init", type=float, default=2.0)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--dtype", default="float64")
    p.add_argument("--n_rbins", type=int, default=52)
    p.add_argument("--n_shifts", type=int, default=26)
    p.add_argument("--n_rss_ells", type=int, default=24)
    p.add_argument("--spec_only", action="store_true")
    p.add_argument("--verbose", action="store_true")
    args = p.parse_args()
    run_experiment(args)


if __name__ == "__main__":
    main()
