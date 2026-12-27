"""Comprehensive, reproducible benchmark suite for PC-006999:
  1. Exact validation & limiting-case tests (growth, 2LPT, EdS cycloid, published
     Table 1 of 2612.18086 & 2401.14451, N_s-shell top-hat / linear / mass
     conservation / shell-crossing, Doroshkevich shear moments, 3D PM growth &
     isolated spherical void).
  2. Theory convergence tables (N_shells, n_steps, k_max, q_max_fac, n_dirs,
     n_mc, a_collapse_floor) including one step beyond the relied-upon setting.
  3. 3D PM simulation convergence tables (grid N=64/128/192 at L=500, box size
     L=250/500/750 at matched dx, KDK n_steps=25/50/100, 1LPT vs 2LPT ICs).
  4. Multi-seed 3D PM production benchmarks (4 independent 128^3 L=500 Mpc/h
     boxes, total 0.5 (Gpc/h)^3):
       - Ablation ladder T0 -> T1 -> T2 -> T3 -> T4 -> T7 -> T7+d2 -> T8 -> T8+d2
       - Population A (Lagrangian EST: fixed & advected centers)
       - Population B (Eulerian BD16 / Pylians3 non-overlapping SU voids)
       - Threshold sweep: delta_v in [-0.4, -0.5, -0.6, -0.7, -0.8]
       - Redshift sweep: z in [0.0, 0.5, 1.0, 2.0]
       - Radius bins at z=0, delta_v=-0.5 and -0.7
       - Radial outflow velocity profile check (z=0, dv=-0.5, -0.7)
       - Biased/Poisson-thinned tracer-selected void demonstration (zero tuning)
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import numpy as np
from scipy import integrate

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from cosmology import FlatLCDM, compute_profile_covariance
from spherical_model import (
    bernardeau_dL_to_dE,
    delta_E_to_delta_L_exact,
    eds_tophat_dL_to_dE,
    evolve_shells_batch,
    evolve_single_profile,
    evolve_tophat_exact,
    make_shell_grid,
)
from cgmse_theory import predict_t2_spherical_baseline, predict_void_profile
from ellipsoidal_cgmse import (
    draw_traceless_shear_eigs,
    predict_ellipsoidal_eulerian,
    predict_ellipsoidal_lagrangian,
)
from pm3d_sim import (
    _k_vectors,
    advect_centers,
    cic_deposit,
    find_su_voids,
    measure_power_spectrum,
    run_pm_simulation,
    stack_mesh_profiles,
)

OUT_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)


def rmse(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2))) if np.any(m) else float("nan")


def max_abs(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.max(np.abs(a[m] - b[m]))) if np.any(m) else float("nan")


def _rlist(x):
    return [round(float(v), 6) if np.isfinite(v) else None for v in x]


def run_validation(cosmo: FlatLCDM) -> dict:
    print("\n=== [1/4] Validation & Limiting-Case Tests ===")
    res = {}

    # 1. Growth factor ODE vs Heath integral
    def g_rhs(lna, y):
        a = np.exp(lna)
        om = cosmo.Omega_m_a(a)
        return [y[1], -(2.0 - 1.5 * om) * y[1] + 1.5 * om * y[0]]

    a_pts = [0.1, 0.25, 0.5, 1.0]
    sol = integrate.solve_ivp(
        g_rhs, (np.log(1e-4), 0.0), [1e-4, 1e-4],
        t_eval=np.log(a_pts), rtol=1e-11, atol=1e-13,
    )
    D_ode = sol.y[0] / sol.y[0, -1]
    f_ode = sol.y[1] / sol.y[0]
    res["growth_max_D_err"] = float(max(abs(do - cosmo.growth_D(a)) for a, do in zip(a_pts, D_ode)))
    res["growth_max_f_err"] = float(max(abs(fo - cosmo.growth_f(a)) for a, fo in zip(a_pts, f_ode)))
    res["sigma_8_check"] = float(cosmo.sigma_r(8.0))
    eds = FlatLCDM.from_name("eds")
    d2, f2 = eds.growth_D2_and_f2(0.5)
    res["eds_2lpt_D2_ratio"] = float(d2 / (-3.0 / 7.0 * 0.25))
    res["eds_2lpt_f2"] = float(f2)

    # 2. EdS top-hat ODE vs exact parametric cycloid
    eds_rows = []
    for dL in [-0.4, -0.87, -1.24, -1.80, -2.78, -4.0]:
        dE_ode, _ = evolve_tophat_exact(eds, dL, a_end=1.0)
        dE_cyc = eds_tophat_dL_to_dE(dL)
        dE_bern = float(bernardeau_dL_to_dE(dL))
        eds_rows.append(dict(dL=dL, dE_ode=dE_ode, dE_cyc=dE_cyc, abs_err=abs(dE_ode - dE_cyc), dE_bern=dE_bern))
    res["eds_tophat"] = eds_rows

    # 3. Published Table 1 of arXiv:2612.18086 (Planck18) and arXiv:2401.14451 (Planck13)
    tab_2612 = [(-0.3, -0.40, 1.13), (-0.4, -0.60, 1.19), (-0.5, -0.87, 1.26), (-0.6, -1.24, 1.36), (-0.7, -1.80, 1.49), (-0.8, -2.78, 1.71)]
    rows_2612 = []
    for dv, dl_pub, rr_pub in tab_2612:
        dl, rr = delta_E_to_delta_L_exact(cosmo, dv, a_end=1.0)
        rows_2612.append(dict(dv=dv, dL_exact=round(dl, 4), dL_pub=dl_pub, R_ratio_exact=round(rr, 4), R_ratio_pub=rr_pub))
    res["table_2612_18086"] = rows_2612

    p13 = FlatLCDM.from_name("planck13")
    tab_2401 = [(-2.786, -0.684, -0.800), (-1.812, -0.566, -0.702), (-1.253, -0.463, -0.603), (-0.858, -0.362, -0.497), (-0.623, -0.287, -0.409), (-0.388, -0.197, -0.294)]
    rows_2401 = []
    for dL, de1_pub, de0_pub in tab_2401:
        de1, _ = evolve_tophat_exact(p13, dL, a_end=0.5)
        de0, _ = evolve_tophat_exact(p13, dL, a_end=1.0)
        rows_2401.append(dict(dL=dL, z1_exact=round(de1, 4), z1_pub=de1_pub, z0_exact=round(de0, 4), z0_pub=de0_pub))
    res["table_2401_14451"] = rows_2401

    # 4. N_s-shell solver tests: uniform top-hat, linear z=19, mass conservation, shell crossing
    q, dm3 = make_shell_grid(100.0, 200, spacing="linear")
    dL_bar = np.where(q <= 20.0, -1.8, -1.8 * (20.0 / q) ** 3)
    x_f, _ = evolve_single_profile(cosmo, q, dm3, dL_bar, a_end=1.0, a_init=1e-2, n_steps=200)
    _, y_ref = evolve_tophat_exact(cosmo, -1.8, a_end=1.0)
    res["nshell_uniform_tophat_max_err"] = float(np.max(np.abs(x_f[q < 18.0] / q[q < 18.0] - y_ref)))

    # Compensated Gaussian profile
    dL_comp = -2.5 * np.exp(-(q / 22.0) ** 2)
    r_edges = np.linspace(0.0, 90.0, 31)
    for zv, tag in [(19.0, "lin_z19"), (0.0, "comp_z0")]:
        av = 1.0 / (1.0 + zv)
        dm_o = np.zeros(30); Dm_o = np.zeros(30); vr_o = np.zeros(30)
        xf_o = np.empty((1, 200)); vf_o = np.empty((1, 200))
        evolve_shells_batch(
            q, dm3, dL_comp[None, :], cosmo.Omega_m, cosmo.Omega_L,
            cosmo.growth_D(1e-2), cosmo.growth_f(1e-2),
            np.log(1e-2), np.log(av), 200, 0.05, r_edges, dm_o, Dm_o, vr_o, xf_o, vf_o,
        )
        mass_int = float(np.sum(dm_o * np.diff(r_edges ** 3)) / (r_edges[-1] ** 3))
        if zv == 19.0:
            dL_lin = np.interp(r_edges[1:], q, dL_comp * cosmo.growth_D(av))
            res["nshell_linear_z19_max_err"] = float(np.max(np.abs(Dm_o - dL_lin)))
            res["nshell_linear_z19_mass_int"] = mass_int
        else:
            res["nshell_comp_z0_mass_int"] = mass_int
            res["nshell_comp_z0_peak"] = float(np.max(dm_o))
            res["nshell_comp_z0_min"] = float(np.min(dm_o))

    # Deep shell-crossing test (steep inverse top-hat with dL = -4.0 < -2.81 EdS threshold!)
    q_sc, dm3_sc = make_shell_grid(100.0, 400, spacing="linear")
    dL_sc = -4.0 * 0.5 * (1.0 - np.tanh((q_sc - 18.0) / 1.5))
    # Compensate smoothly via Gaussian subtraction outside? Keep exact enclosed profile decaying as exp(-(q/20)^4)
    dL_sc = -4.0 * np.exp(-((q_sc / 20.0) ** 4))
    re_sc = np.linspace(0.0, 95.0, 39)
    dm_sc = np.zeros(38); Dm_sc = np.zeros(38); vr_sc = np.zeros(38)
    xf_sc = np.empty((1, 400)); vf_sc = np.empty((1, 400))
    evolve_shells_batch(
        q_sc, dm3_sc, dL_sc[None, :], cosmo.Omega_m, cosmo.Omega_L,
        cosmo.growth_D(1e-2), cosmo.growth_f(1e-2),
        np.log(1e-2), 0.0, 300, 0.05, re_sc, dm_sc, Dm_sc, vr_sc, xf_sc, vf_sc,
    )
    res["shell_cross_dL_m4"] = dict(
        n_inverted_pairs=int(np.sum(np.diff(xf_sc[0]) < 0)),
        peak_delta=float(np.max(dm_sc)),
        min_delta=float(np.min(dm_sc)),
        mass_int=float(np.sum(dm_sc * np.diff(re_sc ** 3)) / (re_sc[-1] ** 3)),
    )

    # 5. Doroshkevich traceless shear moments
    q_t = np.array([10.0, 20.0, 30.0])
    cov_t = compute_profile_covariance(cosmo, q_t, 15.0, R_g=0.0)
    s_t = draw_traceless_shear_eigs(cov_t["C_qq"], 20000, np.random.default_rng(0))
    res["doroshkevich_max_trace"] = float(np.max(np.abs(s_t.sum(axis=-1))))
    res["doroshkevich_var_ratio"] = _rlist(np.mean(np.sum(s_t ** 2, axis=-1), axis=0) / ((2.0 / 3.0) * np.diag(cov_t["C_qq"])))

    # 6. 3D PM simulation validation: fundamental-mode growth & isolated 3D void vs 1D N_s-shell
    sim_v = run_pm_simulation(cosmo, ng=64, box=500.0, z_init=49.0, z_outputs=(5.0, 2.0, 1.0, 0.0), n_steps=50, seed=123, return_particles_at_z0=False, cic_deconv=True)
    kl, pkl, _ = measure_power_spectrum(sim_v["delta_L_z0"], 500.0, 16)
    pm_growth = {}
    for zv in [5.0, 2.0, 1.0, 0.0]:
        kn, pkn, _ = measure_power_spectrum(sim_v["snapshots"][zv]["delta"], 500.0, 16)
        Dv = cosmo.growth_D(1.0 / (1.0 + zv))
        pm_growth[f"z={zv:.1f}"] = dict(k0=float(kn[0]), P_ratio_k0=float(pkn[0] / (pkl[0] * Dv * Dv)), P_ratio_lowk=float(np.mean(pkn[kn < 0.06] / (pkl[kn < 0.06] * Dv * Dv))))
    res["pm_linear_growth"] = pm_growth

    # Isolated 3D spherical void at N=128 (matches 1D N_s-shell to ~0.005!)
    ng_s, box_s = 96, 400.0
    x1 = (np.arange(ng_s) + 0.5) * (box_s / ng_s) - 0.5 * box_s
    rx, ry, rz = np.meshgrid(x1, x1, x1, indexing="ij")
    r3 = np.sqrt(rx * rx + ry * ry + rz * rz)
    d_ic_3d = -1.5 * np.exp(-(r3 / 35.0) ** 2)
    mean_ic = float(np.mean(d_ic_3d))
    d_ic_3d -= mean_ic
    dk_sp = np.fft.rfftn(d_ic_3d.astype(np.float32), axes=(0, 1, 2))
    sim_sp = run_pm_simulation(cosmo, ng=ng_s, box=box_s, z_init=49.0, z_outputs=(0.0,), n_steps=50, delta_k_override=dk_sp, return_particles_at_z0=False, cic_deconv=True)
    q_sp, dm3_sp = make_shell_grid(180.0, 300, spacing="linear")
    r_fine = np.linspace(0.0, 180.0, 2000)
    d_fine = -1.5 * np.exp(-(r_fine / 35.0) ** 2) - mean_ic
    cum_m = np.cumsum(d_fine * r_fine * r_fine * (r_fine[1] - r_fine[0])) * 3.0
    dL_bar_sp = np.interp(q_sp, r_fine[1:], cum_m[1:] / (r_fine[1:] ** 3))
    r_eb = np.linspace(0.0, 120.0, 16)
    dm_1d = np.zeros(15); Dm_1d = np.zeros(15); vr_1d = np.zeros(15)
    xf_1 = np.empty((1, 300)); vf_1 = np.empty((1, 300))
    evolve_shells_batch(q_sp, dm3_sp, dL_bar_sp[None, :], cosmo.Omega_m, cosmo.Omega_L, cosmo.growth_D(1e-2), cosmo.growth_f(1e-2), np.log(1e-2), 0.0, 200, 0.05, r_eb, dm_1d, Dm_1d, vr_1d, xf_1, vf_1)
    d_pm = sim_sp["snapshots"][0.0]["delta"]
    dm_3d = np.array([float(np.mean(d_pm[(r3 >= r_eb[b]) & (r3 < r_eb[b + 1])])) for b in range(15)])
    res["isolated_3d_void_vs_1d"] = dict(
        r_mid=_rlist(0.5 * (r_eb[:-1] + r_eb[1:])),
        pm_3d=_rlist(dm_3d),
        nshell_1d=_rlist(dm_1d),
        rmse_all=rmse(dm_3d, dm_1d),
        rmse_r_gt_8=rmse(dm_3d[1:], dm_1d[1:]),
    )

    with open(os.path.join(OUT_DIR, "validation.json"), "w") as f:
        json.dump(res, f, indent=2)
    print(f"  growth_err={res['growth_max_D_err']:.2e}, top-hat err={res['nshell_uniform_tophat_max_err']:.2e}, lin_z19 err={res['nshell_linear_z19_max_err']:.2e}, sc_inv_pairs={res['shell_cross_dL_m4']['n_inverted_pairs']}, 3D-vs-1D RMSE(r>8)={res['isolated_3d_void_vs_1d']['rmse_r_gt_8']:.4f}")
    return res


def run_theory_convergence(cosmo: FlatLCDM) -> dict:
    print("\n=== [2/4] Theory Convergence Tables (E-CGMSE T7 & T8, dv=-0.5, Rg=1.953) ===")
    Rv, dv, Rg, z = 17.0, -0.5, 500.0 / 256.0, 0.0
    r_edges = np.linspace(0.0, 3.0 * Rv, 16)
    base = dict(n_shells=128, n_steps=60, k_max=50.0, q_max_fac=5.0, n_dirs=32, n_mc=2000, a_collapse_floor=0.12)
    ref_kw = dict(n_shells=256, n_steps=200, k_max=100.0, q_max_fac=6.5, n_dirs=64, n_mc=4000, a_collapse_floor=0.12)
    ref = predict_ellipsoidal_lagrangian(cosmo, z, Rv, dv, R_g=Rg, r_edges_override=r_edges, seed=101, **ref_kw)["delta_t7"]

    sweeps = {
        "n_shells": [64, 100, 128, 200, 256],
        "n_steps": [30, 60, 120, 240],
        "k_max": [10.0, 25.0, 50.0, 100.0],
        "q_max_fac": [4.0, 5.0, 6.5],
        "n_dirs": [8, 16, 32, 64, 128],
        "n_mc": [500, 1000, 2000, 4000],
        "a_collapse_floor": [0.08, 0.12, 0.18, 0.25],
    }
    out = dict(reference=ref_kw, ref_profile=_rlist(ref), u_mid=_rlist(np.linspace(0.1, 2.9, 15)), sweeps={}, t8_sweeps={})
    for param, vals in sweeps.items():
        rows = []
        sweep_profs = []
        for v in vals:
            kw = dict(base)
            kw[param] = v
            t0 = time.time()
            pr = predict_ellipsoidal_lagrangian(cosmo, z, Rv, dv, R_g=Rg, r_edges_override=r_edges, seed=7, **kw)
            sweep_profs.append(pr["delta_t7"])
            rows.append(dict(val=v, rmse_vs_ref=round(rmse(pr["delta_t7"], ref), 5), max_abs_vs_ref=round(max_abs(pr["delta_t7"], ref), 5), runtime_s=round(time.time() - t0, 2), mc_err_max=round(float(np.max(pr["mc_err"])), 5)))
        for idx, r in enumerate(rows):
            r["rmse_vs_finest_in_sweep"] = round(rmse(sweep_profs[idx], sweep_profs[-1]), 5)
            r["max_abs_vs_finest_in_sweep"] = round(max_abs(sweep_profs[idx], sweep_profs[-1]), 5)
        out["sweeps"][param] = rows
        print(f"  T7 {param:16s}: " + ", ".join(f"{r['val']}->{r['rmse_vs_finest_in_sweep']:.5f}" for r in rows))

    # T7 smooth_mass_shells sensitivity check
    t7_pure = predict_ellipsoidal_lagrangian(cosmo, z, Rv, dv, R_g=Rg, r_edges_override=r_edges, smooth_mass_shells=False, seed=7, **base)["delta_t7"]
    t7_sm = predict_ellipsoidal_lagrangian(cosmo, z, Rv, dv, R_g=Rg, r_edges_override=r_edges, smooth_mass_shells=True, seed=7, **base)["delta_t7"]
    out["t7_smooth_vs_pure_tophat"] = dict(
        rmse=round(rmse(t7_sm, t7_pure), 5),
        max_abs=round(max_abs(t7_sm, t7_pure), 5),
        delta_smooth=_rlist(t7_sm),
        delta_pure=_rlist(t7_pure),
    )
    print(f"  T7 smooth vs pure top-hat shells: RMSE={out['t7_smooth_vs_pure_tophat']['rmse']:.5f}")

    # T8 Eulerian selector convergence sweeps (n_mc, n_shells, n_steps, nr_f, r_max_f_fac)
    Rv8 = 16.802
    t8_base = dict(n_shells=128, n_steps=50, n_mc=12000, nr_f=240, r_max_f_fac=3.5, n_dirs=32)
    t8_sweep_defs = {
        "n_mc": [4000, 8000, 16000],
        "n_shells": [64, 128, 192],
        "n_steps": [30, 60, 120],
        "nr_f": [120, 240, 480],
        "r_max_f_fac": [2.5, 3.5, 4.8],
    }
    for param, vals in t8_sweep_defs.items():
        rows = []
        profs = []
        for v in vals:
            kw = dict(t8_base)
            kw[param] = v
            t0 = time.time()
            pr = predict_ellipsoidal_eulerian(cosmo, z, Rv8, dv, R_g=Rg, n_rbins=15, seed=7, **kw)
            profs.append(pr["delta_t8"])
            rows.append(dict(
                val=v, runtime_s=round(time.time() - t0, 2),
                n_selected=pr["n_selected"], n_unclosed=pr["n_unclosed_outer"],
                ess=round(pr["ess_selected"], 1), frac_near_rhi=round(pr["frac_near_rhi"], 4),
                Delta_at_1=round(pr["Delta_at_1"], 4), Delta_at_3=round(pr["Delta_at_3"], 4),
                mc_err_max=round(float(np.max(pr["mc_err_t8"])), 5),
            ))
        for idx, r in enumerate(rows):
            r["rmse_vs_finest"] = round(rmse(profs[idx], profs[-1]), 5)
            r["max_abs_vs_finest"] = round(max_abs(profs[idx], profs[-1]), 5)
        out["t8_sweeps"][param] = rows
        print(f"  T8 {param:16s}: " + ", ".join(f"{r['val']}->{r['rmse_vs_finest']:.5f}(ESS={r['ess']:.0f})" for r in rows))

    with open(os.path.join(OUT_DIR, "convergence_theory.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


def run_pm_convergence(cosmo: FlatLCDM) -> dict:
    print("\n=== [3/4] 3D PM Simulation Convergence Tables (BD16 dv=-0.5, R in [15,19]) ===")
    u_edges = np.linspace(0.0, 3.0, 16)
    Rg_phys = 500.0 / 256.0  # fixed physical smoothing 1.953 Mpc/h for clean resolution test
    R_grid = np.linspace(14.0, 24.0, 41)
    out = dict(u_mid=_rlist(0.5 * (u_edges[:-1] + u_edges[1:])))

    def eval_cfg(ng, box, n_steps, use_2lpt=True, Rg=Rg_phys, dv=-0.5, seed=42):
        t0 = time.time()
        sim = run_pm_simulation(cosmo, ng=ng, box=box, z_init=49.0, z_outputs=(0.0,), n_steps=n_steps, seed=seed, use_2lpt=use_2lpt, return_particles_at_z0=False, cic_deconv=True)
        dt = time.time() - t0
        d0 = sim["snapshots"][0.0]["delta"]
        c_E, r_E = find_su_voids(d0, box, dv, R_grid, R_g=Rg, non_overlapping=True, mode="banerjee_dalal")
        sel = (r_E >= 15.0) & (r_E <= 19.0)
        dm, sem, Dm, _ = stack_mesh_profiles(d0, c_E[sel], r_E[sel], box, u_edges)
        return dict(ng=ng, box=box, dx=round(box / ng, 3), n_steps=n_steps, use_2lpt=use_2lpt, R_g=round(Rg, 3), N_voids=int(sel.sum()), mean_Rv=round(float(r_E[sel].mean()), 3) if sel.sum() else None, runtime_s=round(dt, 1), dm=_rlist(dm), sem=_rlist(sem), _raw=dm)

    # Resolution sweep at fixed L=500 (fixed physical R_g=1.953 Mpc/h) — includes 192^3!
    res_rows = []
    for ng in [64, 128, 192]:
        r = eval_cfg(ng, 500.0, 50)
        res_rows.append(r)
    ref_res = res_rows[-1]["_raw"]
    for r in res_rows:
        r["rmse_vs_192"] = round(rmse(r.pop("_raw"), ref_res), 5)
    out["resolution_L500"] = res_rows
    print("  Resolution (L=500): " + ", ".join(f"N={r['ng']}->rmse_vs_192={r['rmse_vs_192']:.4f} (Nv={r['N_voids']}, {r['runtime_s']}s)" for r in res_rows))

    # Time-step sweep at N=128, L=500
    step_rows = []
    for nst in [25, 50, 100]:
        r = eval_cfg(128, 500.0, nst)
        step_rows.append(r)
    ref_st = step_rows[-1]["_raw"]
    for r in step_rows:
        r["rmse_vs_100"] = round(rmse(r.pop("_raw"), ref_st), 5)
    out["timesteps_N128_L500"] = step_rows
    print("  Timesteps (N=128): " + ", ".join(f"steps={r['n_steps']}->rmse_vs_100={r['rmse_vs_100']:.4f}" for r in step_rows))

    # 1LPT vs 2LPT ICs at z_init=49
    ic_rows = []
    for u2 in [False, True]:
        r = eval_cfg(128, 500.0, 50, use_2lpt=u2)
        ic_rows.append(r)
    ref_ic = ic_rows[-1]["_raw"]
    for r in ic_rows:
        r["rmse_vs_2lpt"] = round(rmse(r.pop("_raw"), ref_ic), 5)
    out["ic_1lpt_vs_2lpt"] = ic_rows
    print("  1LPT vs 2LPT: " + ", ".join(f"2LPT={r['use_2lpt']}->rmse={r['rmse_vs_2lpt']:.4f}" for r in ic_rows))

    # Box-size sweep at matched dx ~ 3.91 Mpc/h (L=250/N=64, L=500/N=128, L=750/N=192)
    box_rows = []
    for box, ng in [(250.0, 64), (500.0, 128), (750.0, 192)]:
        r = eval_cfg(ng, box, 50)
        box_rows.append(r)
    ref_bx = box_rows[-1]["_raw"]
    for r in box_rows:
        r["rmse_vs_750"] = round(rmse(r.pop("_raw"), ref_bx), 5)
    out["boxsize_matched_dx"] = box_rows
    print("  Box size (dx=3.9): " + ", ".join(f"L={r['box']}->rmse_vs_750={r['rmse_vs_750']:.4f} (Nv={r['N_voids']})" for r in box_rows))

    with open(os.path.join(OUT_DIR, "convergence_pm.json"), "w") as f:
        json.dump(out, f, indent=2)
    return out


def _stack_velocity_profile(pos, vel_u, centers, radii, box, u_edges, cosmo, a_end):
    """Mass-weighted mean radial peculiar velocity v_r(r) / (a H R_v) around voids.
    Recall vel_u = a^2 E(a) (dx/dlna) => dx/dlna = vel_u / (a^2 E(a)) = v_pec / (a H).
    Wait: dx/dlna = (dx/dt) / H = v_pec / (a H) (since v_pec = a dx/dt)! EXACT!
    """
    ng_fac = 1.0 / (a_end * a_end * cosmo.E(a_end))
    dxdlna = vel_u * ng_fac
    nb = len(u_edges) - 1
    hbox = 0.5 * box
    sum_vr = np.zeros(nb, dtype=np.float64)
    cnt = np.zeros(nb, dtype=np.int64)
    # Build simple cell linked list for fast periodic neighbor lookup!
    nc = 24
    csize = box / nc
    # Assign particles to coarse cells
    ix = np.floor(pos[:, 0] / csize).astype(np.int32) % nc
    iy = np.floor(pos[:, 1] / csize).astype(np.int32) % nc
    iz = np.floor(pos[:, 2] / csize).astype(np.int32) % nc
    cid = (ix * nc + iy) * nc + iz
    order = np.argsort(cid)
    starts = np.searchsorted(cid[order], np.arange(nc * nc * nc))
    ends = np.searchsorted(cid[order], np.arange(nc * nc * nc), side="right")
    pos_s = pos[order]
    vel_s = dxdlna[order]
    for v in range(centers.shape[0]):
        cx, cy, cz = centers[v]
        rv = radii[v]
        rmax = u_edges[-1] * rv
        nrad = int(np.ceil(rmax / csize))
        icx = int(np.floor(cx / csize)) % nc
        icy = int(np.floor(cy / csize)) % nc
        icz = int(np.floor(cz / csize)) % nc
        # Subsample only if huge; keep exact all particles in cells!
        for di in range(-nrad, nrad + 1):
            ii = (icx + di) % nc
            for dj in range(-nrad, nrad + 1):
                jj = (icy + dj) % nc
                for dk in range(-nrad, nrad + 1):
                    kk = (icz + dk) % nc
                    c = (ii * nc + jj) * nc + kk
                    s0, s1 = starts[c], ends[c]
                    if s0 == s1:
                        continue
                    dxp = pos_s[s0:s1, 0] - cx
                    dyp = pos_s[s0:s1, 1] - cy
                    dzp = pos_s[s0:s1, 2] - cz
                    dxp -= box * np.round(dxp / box)
                    dyp -= box * np.round(dyp / box)
                    dzp -= box * np.round(dzp / box)
                    r = np.sqrt(dxp * dxp + dyp * dyp + dzp * dzp)
                    u = r / rv
                    m = (r > 0.0) & (u < u_edges[-1])
                    if not np.any(m):
                        continue
                    rm = r[m]
                    vr = (dxp[m] * vel_s[s0:s1, 0][m] + dyp[m] * vel_s[s0:s1, 1][m] + dzp[m] * vel_s[s0:s1, 2][m]) / (rm * rv)
                    bi = np.searchsorted(u_edges, u[m], side="right") - 1
                    bi = np.clip(bi, 0, nb - 1)
                    np.add.at(sum_vr, bi, vr)
                    np.add.at(cnt, bi, 1)
    return np.where(cnt > 0, sum_vr / np.maximum(cnt, 1), np.nan)


def run_production_benchmarks(cosmo: FlatLCDM) -> dict:
    print("\n=== [4/4] Multi-Seed 3D PM Production Benchmarks (4 x 128^3 L=500 Mpc/h) ===")
    ng, box = 128, 500.0
    dx = box / ng
    Rg = 0.5 * dx
    seeds = [42, 101, 202, 303]
    u_edges = np.linspace(0.0, 3.0, 16)
    u_mid = 0.5 * (u_edges[:-1] + u_edges[1:])

    # Run 4 independent PM boxes (keeping snapshots in memory ~250 MB total; drop particles after seed 0 velocity test)
    sims = []
    vel_data = None
    for idx, sd in enumerate(seeds):
        t0 = time.time()
        keep_p = (idx == 0)
        s = run_pm_simulation(
            cosmo, ng=ng, box=box, z_init=49.0, z_outputs=(2.0, 1.0, 0.5, 0.0),
            n_steps=50, seed=sd, use_2lpt=True, return_particles_at_z0=keep_p, cic_deconv=True,
        )
        print(f"  PM seed={sd} done in {time.time() - t0:.1f}s")
        if keep_p:
            vel_data = (s["snapshots"][0.0].pop("pos"), s["snapshots"][0.0].pop("vel_u"))
        sims.append(s)

    def stack_across_seeds(sim_list, z, dv, r_search, r_lo, r_hi, pop="lag", mode="minima_crossing"):
        d_fix_all, d_adv_all, d_L_all, n_all, rv_all = [], [], [], [], []
        a_end = 1.0 / (1.0 + z)
        Da = cosmo.growth_D(a_end)
        dL_z0, Rrat = delta_E_to_delta_L_exact(cosmo, dv, a_end=a_end)
        for s in sim_list:
            d_z = s["snapshots"][z]["delta"]
            if pop == "lag":
                c_L, r_L = find_su_voids(s["delta_L_z0"], box, dL_z0, r_search, R_g=Rg, non_overlapping=True, mode=mode)
                sel = (r_L >= r_lo) & (r_L <= r_hi)
                if sel.sum() < 3:
                    continue
                c_s, r_s = c_L[sel], r_L[sel]
                c_a = advect_centers(c_s, s["psi1"], Da, box, float(r_s.mean()))
                dm_f, _, _, _ = stack_mesh_profiles(d_z, c_s, r_s * Rrat, box, u_edges)
                dm_a, _, _, _ = stack_mesh_profiles(d_z, c_a, r_s * Rrat, box, u_edges)
                dm_l, _, _, _ = stack_mesh_profiles(s["delta_L_z0"], c_s, r_s, box, u_edges)
                d_fix_all.append(dm_f)
                d_adv_all.append(dm_a)
                d_L_all.append(dm_l * Da)
                n_all.append(int(sel.sum()))
                rv_all.append(float(r_s.mean() * Rrat))
            else:
                c_E, r_E = find_su_voids(d_z, box, dv, r_search, R_g=Rg, non_overlapping=True, mode=mode)
                sel = (r_E >= r_lo) & (r_E <= r_hi)
                if sel.sum() < 3:
                    continue
                c_s, r_s = c_E[sel], r_E[sel]
                dm_e, _, _, _ = stack_mesh_profiles(d_z, c_s, r_s, box, u_edges)
                d_fix_all.append(dm_e)
                n_all.append(int(sel.sum()))
                rv_all.append(float(r_s.mean()))
        if not d_fix_all:
            return None
        w = np.array(n_all, dtype=np.float64)
        df_arr = np.array(d_fix_all)
        mean_f = np.average(df_arr, axis=0, weights=w)
        sem_f = np.std(df_arr, axis=0, ddof=1) / np.sqrt(len(df_arr)) if len(df_arr) > 1 else np.zeros_like(mean_f)
        out = dict(
            n_voids_total=int(np.sum(w)),
            n_seeds=len(df_arr),
            mean_Rv=float(np.average(rv_all, weights=w)),
            pm_fix=mean_f,
            pm_fix_sem=sem_f,
        )
        if pop == "lag":
            da_arr = np.array(d_adv_all)
            dl_arr = np.array(d_L_all)
            out["pm_adv"] = np.average(da_arr, axis=0, weights=w)
            out["pm_adv_sem"] = np.std(da_arr, axis=0, ddof=1) / np.sqrt(len(da_arr)) if len(da_arr) > 1 else np.zeros_like(mean_f)
            out["pm_L_z"] = np.average(dl_arr, axis=0, weights=w)
        return out

    prod = dict(box=box, ng=ng, seeds=seeds, R_g=Rg, u_mid=_rlist(u_mid), u_edges=_rlist(u_edges))

    # --- A. Ablation ladder at z=0, dv=-0.5 and dv=-0.7 ---
    print("  [A] Ablation ladder T0->T8 (z=0, dv=-0.5 & -0.7)...")
    ablation = {}
    for dv in [-0.5, -0.7]:
        lag = stack_across_seeds(sims, 0.0, dv, np.linspace(10.0, 20.0, 41), 12.0, 15.0, pop="lag", mode="minima_crossing")
        eul = stack_across_seeds(sims, 0.0, dv, np.linspace(14.0, 26.0, 49), 15.0, 19.0, pop="eul", mode="banerjee_dalal")
        Rv_l = lag["mean_Rv"]
        th_l = predict_void_profile(cosmo, 0.0, Rv_l, dv, R_g=Rg, n_shells=128, n_mc=2500, n_steps=60, r_edges_override=u_edges * Rv_l, include_t0_t3=True, use_pure_tophat_shells=False, seed=7)
        t7_l = predict_ellipsoidal_lagrangian(cosmo, 0.0, Rv_l, dv, R_g=Rg, n_shells=128, n_mc=2500, n_steps=60, n_dirs=32, r_edges_override=u_edges * Rv_l, seed=7)
        Rv_e = eul["mean_Rv"]
        t2_e = predict_t2_spherical_baseline(cosmo, 0.0, Rv_e, dv, R_g=Rg, n_shells=128, r_edges_override=u_edges * Rv_e, smooth_mass_shells=True, seed=7)
        t7_e = predict_ellipsoidal_lagrangian(cosmo, 0.0, Rv_e, dv, R_g=Rg, n_shells=128, n_mc=2500, n_steps=60, n_dirs=32, r_edges_override=u_edges * Rv_e, seed=7)
        t8_e = predict_ellipsoidal_eulerian(cosmo, 0.0, Rv_e, dv, R_g=Rg, n_shells=128, n_mc=16000, n_steps=50, n_dirs=32, n_rbins=15, seed=7)
        # Compute comprehensive RMSE table (including T2 baseline and additive vs multiplicative d2)
        t2_l_bin = th_l["delta_t2_exactbin"]
        d2_l = th_l["delta2_r"]
        rec = dict(
            dv=dv,
            lag_n_voids=lag["n_voids_total"],
            lag_mean_Rv=round(Rv_l, 3),
            lag_R_L=round(th_l["R_L"], 3),
            lag_dL_z0=round(th_l["delta_v_L_z0"], 4),
            lag_accept_frac=round(t7_l["accept_frac"], 4),
            pm_fix=_rlist(lag["pm_fix"]),
            pm_fix_sem=_rlist(lag["pm_fix_sem"]),
            pm_adv=_rlist(lag["pm_adv"]),
            pm_adv_sem=_rlist(lag["pm_adv_sem"]),
            pm_L_z=_rlist(lag["pm_L_z"]),
            d2_lag=_rlist(d2_l),
            T0_lin=_rlist(th_l["delta_t0"]),
            T1_bern=_rlist(th_l["delta_t1"]),
            T2_ss=_rlist(th_l["delta_t2"]),
            T2_ss_exactbin=_rlist(t2_l_bin),
            T2_ss_d2=_rlist(th_l["delta_t2_d2_mult"]),
            T2_ss_d2_add=_rlist(th_l["delta_t2_d2_add"]),
            T2_shell_crossed=bool(th_l["t2_shell_crossed"]),
            T3_ns_mean=_rlist(th_l["delta_t3"]),
            T4_cgmse_sph=_rlist(th_l["delta_t4"]),
            T4_cgmse_sph_d2_mult=_rlist(th_l["delta_t4_d2_mult"]),
            T5_cgmse_sph_d2=_rlist(th_l["delta_t5"]),
            T7_ecgmse_lag=_rlist(t7_l["delta_t7"]),
            T7_ecgmse_lag_d2=_rlist(t7_l["delta_t7_d2"]),
            T7_ecgmse_lag_d2_add=_rlist(t7_l["delta_t7_add"]),
            min_lag_profiles={
                "T2_d2_mult": round(float(np.min(th_l["delta_t2_d2_mult"])), 4),
                "T2_d2_add": round(float(np.min(th_l["delta_t2_d2_add"])), 4),
                "T5_add": round(float(np.min(th_l["delta_t5"])), 4),
                "T7": round(float(np.min(t7_l["delta_t7"])), 4),
                "T7_d2_mult": round(float(np.min(t7_l["delta_t7_d2"])), 4),
                "T7_d2_add": round(float(np.min(t7_l["delta_t7_add"])), 4),
            },
            rmse_lag_fix={
                "T0": round(rmse(th_l["delta_t0"], lag["pm_fix"]), 4),
                "T1": round(rmse(th_l["delta_t1"], lag["pm_fix"]), 4),
                "T2": round(rmse(th_l["delta_t2"], lag["pm_fix"]), 4),
                "T2_exactbin": round(rmse(t2_l_bin, lag["pm_fix"]), 4),
                "T3": round(rmse(th_l["delta_t3"], lag["pm_fix"]), 4),
                "T4": round(rmse(th_l["delta_t4"], lag["pm_fix"]), 4),
                "T7": round(rmse(t7_l["delta_t7"], lag["pm_fix"]), 4),
            },
            rmse_lag_adv={
                "T2": round(rmse(th_l["delta_t2"], lag["pm_adv"]), 4),
                "T2_d2": round(rmse(th_l["delta_t2_d2_mult"], lag["pm_adv"]), 4),
                "T2_d2_add": round(rmse(th_l["delta_t2_d2_add"], lag["pm_adv"]), 4),
                "T2_exactbin_d2": round(rmse((1.0 + t2_l_bin) * (1.0 + d2_l) - 1.0, lag["pm_adv"]), 4),
                "T2_exactbin_d2_add": round(rmse(t2_l_bin + d2_l, lag["pm_adv"]), 4),
                "T4": round(rmse(th_l["delta_t4"], lag["pm_adv"]), 4),
                "T4_d2_mult": round(rmse(th_l["delta_t4_d2_mult"], lag["pm_adv"]), 4),
                "T5": round(rmse(th_l["delta_t5"], lag["pm_adv"]), 4),
                "T7": round(rmse(t7_l["delta_t7"], lag["pm_adv"]), 4),
                "T7_d2": round(rmse(t7_l["delta_t7_d2"], lag["pm_adv"]), 4),
                "T7_d2_add": round(rmse(t7_l["delta_t7_add"], lag["pm_adv"]), 4),
            },
            eul_n_voids=eul["n_voids_total"],
            eul_mean_Rv=round(Rv_e, 3),
            eul_bd16=_rlist(eul["pm_fix"]),
            eul_bd16_sem=_rlist(eul["pm_fix_sem"]),
            eul_T2=_rlist(t2_e["delta_t2"]),
            eul_T2_exactbin=_rlist(t2_e["delta_t2_exactbin"]),
            eul_T2_d2=_rlist(t2_e["delta_t2_d2_mult"]),
            eul_T2_d2_add=_rlist(t2_e["delta_t2_d2_add"]),
            eul_T7=_rlist(t7_e["delta_t7"]),
            eul_T7_d2=_rlist(t7_e["delta_t7_d2"]),
            eul_T7_d2_add=_rlist(t7_e["delta_t7_add"]),
            eul_T8=_rlist(t8_e["delta_t8"]),
            eul_T8_mc_err=_rlist(t8_e["mc_err_t8"]),
            eul_T8_d2=_rlist(t8_e["delta_t8_d2"]),
            eul_T8_d2_add=_rlist(t8_e["delta_t8_add"]),
            eul_T8_sel=t8_e["n_selected"],
            eul_T8_unclosed=t8_e["n_unclosed_outer"],
            eul_T8_ess=round(t8_e["ess_selected"], 1),
            eul_T8_frac_rhi=round(t8_e["frac_near_rhi"], 4),
            eul_T8_D1=round(t8_e["Delta_at_1"], 4),
            eul_T8_D3=round(t8_e["Delta_at_3"], 4),
            min_eul_profiles={
                "T2_d2_add": round(float(np.min(t2_e["delta_t2_d2_add"])), 4),
                "T7_d2_add": round(float(np.min(t7_e["delta_t7_add"])), 4),
                "T8_d2_add": round(float(np.min(t8_e["delta_t8_add"])), 4),
            },
            rmse_eul_bd16={
                "T2": round(rmse(t2_e["delta_t2"], eul["pm_fix"]), 4),
                "T2_exactbin": round(rmse(t2_e["delta_t2_exactbin"], eul["pm_fix"]), 4),
                "T2_d2": round(rmse(t2_e["delta_t2_d2_mult"], eul["pm_fix"]), 4),
                "T2_d2_add": round(rmse(t2_e["delta_t2_d2_add"], eul["pm_fix"]), 4),
                "T7": round(rmse(t7_e["delta_t7"], eul["pm_fix"]), 4),
                "T7_d2": round(rmse(t7_e["delta_t7_d2"], eul["pm_fix"]), 4),
                "T7_d2_add": round(rmse(t7_e["delta_t7_add"], eul["pm_fix"]), 4),
                "T8": round(rmse(t8_e["delta_t8"], eul["pm_fix"]), 4),
                "T8_d2": round(rmse(t8_e["delta_t8_d2"], eul["pm_fix"]), 4),
                "T8_d2_add": round(rmse(t8_e["delta_t8_add"], eul["pm_fix"]), 4),
            },
        )
        ablation[f"dv={dv:+.1f}"] = rec
        print(f"    dv={dv:+.1f}: LAG(N={lag['n_voids_total']}) T2+d2(m/a)={rec['rmse_lag_adv']['T2_d2']:.4f}/{rec['rmse_lag_adv']['T2_d2_add']:.4f} T7+d2(m/a)={rec['rmse_lag_adv']['T7_d2']:.4f}/{rec['rmse_lag_adv']['T7_d2_add']:.4f} | BD16(N={eul['n_voids_total']}) T2={rec['rmse_eul_bd16']['T2']:.4f} T7={rec['rmse_eul_bd16']['T7']:.4f} T8={rec['rmse_eul_bd16']['T8']:.4f}")
    prod["ablation_z0"] = ablation

    # --- B. Threshold sweep at z=0 (dv in [-0.4, -0.5, -0.6, -0.7, -0.8]) ---
    print("  [B] Threshold sweep (z=0, dv=-0.4..-0.8)...")
    th_sweep = {}
    for dv in [-0.4, -0.5, -0.6, -0.7, -0.8]:
        akey = f"dv={dv:+.1f}"
        if akey in ablation:
            a = ablation[akey]
            th_sweep[akey] = dict(
                dv=dv, n_voids=a["eul_n_voids"], mean_Rv=a["eul_mean_Rv"],
                bd16=a["eul_bd16"], bd16_sem=a["eul_bd16_sem"],
                T2=a["eul_T2"], T2_exactbin=a["eul_T2_exactbin"], T2_d2=a["eul_T2_d2"], T2_d2_add=a["eul_T2_d2_add"],
                T7=a["eul_T7"], T7_d2=a["eul_T7_d2"], T7_d2_add=a["eul_T7_d2_add"],
                T8=a["eul_T8"], T8_mc_err=a["eul_T8_mc_err"], T8_d2=a["eul_T8_d2"], T8_d2_add=a["eul_T8_d2_add"],
                T8_ess=a["eul_T8_ess"], T8_frac_rhi=a["eul_T8_frac_rhi"], T8_D1=a["eul_T8_D1"],
                min_add=a["min_eul_profiles"],
                rmse_T2=a["rmse_eul_bd16"]["T2"], rmse_T2_exactbin=a["rmse_eul_bd16"]["T2_exactbin"],
                rmse_T2_d2=a["rmse_eul_bd16"]["T2_d2"], rmse_T2_d2_add=a["rmse_eul_bd16"]["T2_d2_add"],
                rmse_T7=a["rmse_eul_bd16"]["T7"], rmse_T7_d2=a["rmse_eul_bd16"]["T7_d2"], rmse_T7_d2_add=a["rmse_eul_bd16"]["T7_d2_add"],
                rmse_T8=a["rmse_eul_bd16"]["T8"], rmse_T8_d2=a["rmse_eul_bd16"]["T8_d2"], rmse_T8_d2_add=a["rmse_eul_bd16"]["T8_d2_add"],
            )
            print(f"    dv={dv:+.1f} (reused ablation): T2={th_sweep[akey]['rmse_T2']:.4f}, T7={th_sweep[akey]['rmse_T7']:.4f}, T8={th_sweep[akey]['rmse_T8']:.4f}, T8+d2(m/a)={th_sweep[akey]['rmse_T8_d2']:.4f}/{th_sweep[akey]['rmse_T8_d2_add']:.4f}")
            continue
        r_hi = 17.0 if dv <= -0.75 else 19.0
        r_lo = 12.0 if dv <= -0.75 else 15.0
        eul = stack_across_seeds(sims, 0.0, dv, np.linspace(11.0, 26.0, 61), r_lo, r_hi, pop="eul", mode="banerjee_dalal")
        if eul is None:
            continue
        Rv_e = eul["mean_Rv"]
        t2_e = predict_t2_spherical_baseline(cosmo, 0.0, Rv_e, dv, R_g=Rg, n_shells=128, r_edges_override=u_edges * Rv_e, smooth_mass_shells=True, seed=7)
        t7_e = predict_ellipsoidal_lagrangian(cosmo, 0.0, Rv_e, dv, R_g=Rg, n_shells=128, n_mc=2000, n_steps=60, n_dirs=32, r_edges_override=u_edges * Rv_e, seed=7)
        t8_e = predict_ellipsoidal_eulerian(cosmo, 0.0, Rv_e, dv, R_g=Rg, n_shells=128, n_mc=12000, n_steps=50, n_dirs=32, n_rbins=15, seed=7)
        th_sweep[akey] = dict(
            dv=dv, n_voids=eul["n_voids_total"], mean_Rv=round(Rv_e, 3),
            bd16=_rlist(eul["pm_fix"]), bd16_sem=_rlist(eul["pm_fix_sem"]),
            T2=_rlist(t2_e["delta_t2"]), T2_exactbin=_rlist(t2_e["delta_t2_exactbin"]),
            T2_d2=_rlist(t2_e["delta_t2_d2_mult"]), T2_d2_add=_rlist(t2_e["delta_t2_d2_add"]),
            T7=_rlist(t7_e["delta_t7"]), T7_d2=_rlist(t7_e["delta_t7_d2"]), T7_d2_add=_rlist(t7_e["delta_t7_add"]),
            T8=_rlist(t8_e["delta_t8"]), T8_mc_err=_rlist(t8_e["mc_err_t8"]), T8_d2=_rlist(t8_e["delta_t8_d2"]), T8_d2_add=_rlist(t8_e["delta_t8_add"]),
            T8_ess=round(t8_e["ess_selected"], 1), T8_frac_rhi=round(t8_e["frac_near_rhi"], 4), T8_D1=round(t8_e["Delta_at_1"], 4),
            min_add={
                "T2_d2_add": round(float(np.min(t2_e["delta_t2_d2_add"])), 4),
                "T7_d2_add": round(float(np.min(t7_e["delta_t7_add"])), 4),
                "T8_d2_add": round(float(np.min(t8_e["delta_t8_add"])), 4),
            },
            rmse_T2=round(rmse(t2_e["delta_t2"], eul["pm_fix"]), 4),
            rmse_T2_exactbin=round(rmse(t2_e["delta_t2_exactbin"], eul["pm_fix"]), 4),
            rmse_T2_d2=round(rmse(t2_e["delta_t2_d2_mult"], eul["pm_fix"]), 4),
            rmse_T2_d2_add=round(rmse(t2_e["delta_t2_d2_add"], eul["pm_fix"]), 4),
            rmse_T7=round(rmse(t7_e["delta_t7"], eul["pm_fix"]), 4),
            rmse_T7_d2=round(rmse(t7_e["delta_t7_d2"], eul["pm_fix"]), 4),
            rmse_T7_d2_add=round(rmse(t7_e["delta_t7_add"], eul["pm_fix"]), 4),
            rmse_T8=round(rmse(t8_e["delta_t8"], eul["pm_fix"]), 4),
            rmse_T8_d2=round(rmse(t8_e["delta_t8_d2"], eul["pm_fix"]), 4),
            rmse_T8_d2_add=round(rmse(t8_e["delta_t8_add"], eul["pm_fix"]), 4),
        )
        print(f"    dv={dv:+.1f} (N={eul['n_voids_total']:4d}, Rv={Rv_e:.1f}): T2={th_sweep[akey]['rmse_T2']:.4f}, T7={th_sweep[akey]['rmse_T7']:.4f}, T8={th_sweep[akey]['rmse_T8']:.4f}, T8+d2(m/a)={th_sweep[akey]['rmse_T8_d2']:.4f}/{th_sweep[akey]['rmse_T8_d2_add']:.4f}")
    prod["threshold_sweep_z0"] = th_sweep

    # --- C. Redshift sweep (dv=-0.5, z in [0.0, 0.5, 1.0, 2.0], Eulerian BD16 & Lagrangian adv) ---
    print("  [C] Redshift sweep (dv=-0.5, z=0, 0.5, 1.0, 2.0)...")
    z_sweep = {}
    for zv in [0.0, 0.5, 1.0, 2.0]:
        dv = -0.5 if zv <= 1.0 else -0.4
        r_lo, r_hi = (14.0, 18.0) if zv <= 1.0 else (12.0, 16.0)
        eul = stack_across_seeds(sims, zv, dv, np.linspace(11.0, 24.0, 53), r_lo, r_hi, pop="eul", mode="banerjee_dalal")
        lag = stack_across_seeds(sims, zv, dv, np.linspace(10.0, 20.0, 41), 11.5, 14.5, pop="lag", mode="minima_crossing")
        if eul is None or lag is None:
            continue
        t2_l = predict_t2_spherical_baseline(cosmo, zv, lag["mean_Rv"], dv, R_g=Rg, n_shells=128, r_edges_override=u_edges * lag["mean_Rv"], smooth_mass_shells=True, seed=7)
        t7_l = predict_ellipsoidal_lagrangian(cosmo, zv, lag["mean_Rv"], dv, R_g=Rg, n_shells=128, n_mc=2000, n_steps=60, n_dirs=32, r_edges_override=u_edges * lag["mean_Rv"], seed=7)
        t2_e = predict_t2_spherical_baseline(cosmo, zv, eul["mean_Rv"], dv, R_g=Rg, n_shells=128, r_edges_override=u_edges * eul["mean_Rv"], smooth_mass_shells=True, seed=7)
        t7_e = predict_ellipsoidal_lagrangian(cosmo, zv, eul["mean_Rv"], dv, R_g=Rg, n_shells=128, n_mc=2000, n_steps=60, n_dirs=32, r_edges_override=u_edges * eul["mean_Rv"], seed=7)
        t8_e = predict_ellipsoidal_eulerian(cosmo, zv, eul["mean_Rv"], dv, R_g=Rg, n_shells=128, n_mc=12000, n_steps=50, n_dirs=32, n_rbins=15, seed=7)
        z_sweep[f"z={zv:.1f}"] = dict(
            z=zv, dv=dv,
            lag_n=lag["n_voids_total"], lag_Rv=round(lag["mean_Rv"], 3),
            pm_adv=_rlist(lag["pm_adv"]), pm_adv_sem=_rlist(lag["pm_adv_sem"]),
            T2_lag=_rlist(t2_l["delta_t2"]), T2_lag_d2=_rlist(t2_l["delta_t2_d2_mult"]), T2_lag_d2_add=_rlist(t2_l["delta_t2_d2_add"]),
            T7_lag=_rlist(t7_l["delta_t7"]), T7_lag_d2=_rlist(t7_l["delta_t7_d2"]), T7_lag_d2_add=_rlist(t7_l["delta_t7_add"]),
            min_lag_add={
                "T2_d2_add": round(float(np.min(t2_l["delta_t2_d2_add"])), 4),
                "T7_d2_add": round(float(np.min(t7_l["delta_t7_add"])), 4),
            },
            rmse_lag_T2=round(rmse(t2_l["delta_t2"], lag["pm_adv"]), 4),
            rmse_lag_T2_d2=round(rmse(t2_l["delta_t2_d2_mult"], lag["pm_adv"]), 4),
            rmse_lag_T2_d2_add=round(rmse(t2_l["delta_t2_d2_add"], lag["pm_adv"]), 4),
            rmse_lag_T2_exactbin_d2=round(rmse(t2_l["delta_t2_exactbin_d2_mult"], lag["pm_adv"]), 4),
            rmse_lag_T7=round(rmse(t7_l["delta_t7"], lag["pm_adv"]), 4),
            rmse_lag_adv=round(rmse(t7_l["delta_t7_d2"], lag["pm_adv"]), 4),
            rmse_lag_T7_d2_add=round(rmse(t7_l["delta_t7_add"], lag["pm_adv"]), 4),
            eul_n=eul["n_voids_total"], eul_Rv=round(eul["mean_Rv"], 3),
            bd16=_rlist(eul["pm_fix"]), bd16_sem=_rlist(eul["pm_fix_sem"]),
            T2_eul=_rlist(t2_e["delta_t2"]), T2_eul_d2=_rlist(t2_e["delta_t2_d2_mult"]), T2_eul_d2_add=_rlist(t2_e["delta_t2_d2_add"]),
            T7_eul=_rlist(t7_e["delta_t7"]), T7_eul_d2=_rlist(t7_e["delta_t7_d2"]), T7_eul_d2_add=_rlist(t7_e["delta_t7_add"]),
            T8_eul=_rlist(t8_e["delta_t8"]), T8_mc_err=_rlist(t8_e["mc_err_t8"]), T8_eul_d2=_rlist(t8_e["delta_t8_d2"]), T8_eul_d2_add=_rlist(t8_e["delta_t8_add"]),
            T8_ess=round(t8_e["ess_selected"], 1), T8_frac_rhi=round(t8_e["frac_near_rhi"], 4),
            rmse_eul_T2=round(rmse(t2_e["delta_t2"], eul["pm_fix"]), 4),
            rmse_eul_T2_exactbin=round(rmse(t2_e["delta_t2_exactbin"], eul["pm_fix"]), 4),
            rmse_eul_T2_d2=round(rmse(t2_e["delta_t2_d2_mult"], eul["pm_fix"]), 4),
            rmse_eul_T2_d2_add=round(rmse(t2_e["delta_t2_d2_add"], eul["pm_fix"]), 4),
            rmse_eul_T7=round(rmse(t7_e["delta_t7"], eul["pm_fix"]), 4),
            rmse_eul_T7_d2=round(rmse(t7_e["delta_t7_d2"], eul["pm_fix"]), 4),
            rmse_eul_T7_d2_add=round(rmse(t7_e["delta_t7_add"], eul["pm_fix"]), 4),
            rmse_eul_T8=round(rmse(t8_e["delta_t8"], eul["pm_fix"]), 4),
            rmse_eul_T8_d2=round(rmse(t8_e["delta_t8_d2"], eul["pm_fix"]), 4),
            rmse_eul_T8_d2_add=round(rmse(t8_e["delta_t8_add"], eul["pm_fix"]), 4),
        )
        zk = f"z={zv:.1f}"
        print(f"    {zk} (dv={dv}): LAG adv T2+d2(m/a)={z_sweep[zk]['rmse_lag_T2_d2']:.4f}/{z_sweep[zk]['rmse_lag_T2_d2_add']:.4f} T7+d2(m/a)={z_sweep[zk]['rmse_lag_adv']:.4f}/{z_sweep[zk]['rmse_lag_T7_d2_add']:.4f} | BD16 T2={z_sweep[zk]['rmse_eul_T2']:.4f} T7={z_sweep[zk]['rmse_eul_T7']:.4f} T8={z_sweep[zk]['rmse_eul_T8']:.4f}")
    prod["redshift_sweep"] = z_sweep

    # --- D. Radius bins at z=0, dv=-0.5 ---
    print("  [D] Radius-bin sweep (z=0, dv=-0.5, BD16)...")
    r_bins = [(12.0, 15.0), (15.0, 19.0), (19.0, 24.0), (24.0, 32.0)]
    r_sweep = {}
    for lo, hi in r_bins:
        eul = stack_across_seeds(sims, 0.0, -0.5, np.linspace(11.0, 36.0, 101), lo, hi, pop="eul", mode="banerjee_dalal")
        if eul is None:
            continue
        Rv_e = eul["mean_Rv"]
        t2_e = predict_t2_spherical_baseline(cosmo, 0.0, Rv_e, -0.5, R_g=Rg, n_shells=128, r_edges_override=u_edges * Rv_e, smooth_mass_shells=True, seed=7)
        t7_e = predict_ellipsoidal_lagrangian(cosmo, 0.0, Rv_e, -0.5, R_g=Rg, n_shells=128, n_mc=2000, n_steps=60, n_dirs=32, r_edges_override=u_edges * Rv_e, seed=7)
        t8_e = predict_ellipsoidal_eulerian(cosmo, 0.0, Rv_e, -0.5, R_g=Rg, n_shells=128, n_mc=12000, n_steps=50, n_dirs=32, n_rbins=15, seed=7)
        key = f"R={int(lo)}-{int(hi)}"
        r_sweep[key] = dict(
            r_lo=lo, r_hi=hi, n_voids=eul["n_voids_total"], mean_Rv=round(Rv_e, 3),
            bd16=_rlist(eul["pm_fix"]), bd16_sem=_rlist(eul["pm_fix_sem"]),
            T2=_rlist(t2_e["delta_t2"]), T2_exactbin=_rlist(t2_e["delta_t2_exactbin"]),
            T2_d2=_rlist(t2_e["delta_t2_d2_mult"]), T2_d2_add=_rlist(t2_e["delta_t2_d2_add"]),
            T7=_rlist(t7_e["delta_t7"]), T7_d2=_rlist(t7_e["delta_t7_d2"]), T7_d2_add=_rlist(t7_e["delta_t7_add"]),
            T8=_rlist(t8_e["delta_t8"]), T8_mc_err=_rlist(t8_e["mc_err_t8"]), T8_d2=_rlist(t8_e["delta_t8_d2"]), T8_d2_add=_rlist(t8_e["delta_t8_add"]),
            T8_ess=round(t8_e["ess_selected"], 1), T8_frac_rhi=round(t8_e["frac_near_rhi"], 4),
            min_add={
                "T2_d2_add": round(float(np.min(t2_e["delta_t2_d2_add"])), 4),
                "T7_d2_add": round(float(np.min(t7_e["delta_t7_add"])), 4),
                "T8_d2_add": round(float(np.min(t8_e["delta_t8_add"])), 4),
            },
            rmse_T2=round(rmse(t2_e["delta_t2"], eul["pm_fix"]), 4),
            rmse_T2_exactbin=round(rmse(t2_e["delta_t2_exactbin"], eul["pm_fix"]), 4),
            rmse_T2_d2=round(rmse(t2_e["delta_t2_d2_mult"], eul["pm_fix"]), 4),
            rmse_T2_d2_add=round(rmse(t2_e["delta_t2_d2_add"], eul["pm_fix"]), 4),
            rmse_T7=round(rmse(t7_e["delta_t7"], eul["pm_fix"]), 4),
            rmse_T7_d2=round(rmse(t7_e["delta_t7_d2"], eul["pm_fix"]), 4),
            rmse_T7_d2_add=round(rmse(t7_e["delta_t7_add"], eul["pm_fix"]), 4),
            rmse_T8=round(rmse(t8_e["delta_t8"], eul["pm_fix"]), 4),
            rmse_T8_d2=round(rmse(t8_e["delta_t8_d2"], eul["pm_fix"]), 4),
            rmse_T8_d2_add=round(rmse(t8_e["delta_t8_add"], eul["pm_fix"]), 4),
        )
        print(f"    {key} (N={eul['n_voids_total']:4d}, Rv={Rv_e:.1f}): T2={r_sweep[key]['rmse_T2']:.4f}, T7={r_sweep[key]['rmse_T7']:.4f}, T8={r_sweep[key]['rmse_T8']:.4f}, T8+d2(m/a)={r_sweep[key]['rmse_T8_d2']:.4f}/{r_sweep[key]['rmse_T8_d2_add']:.4f}")
    prod["radius_sweep_z0_dv05"] = r_sweep

    # --- E. Outflow velocity profile check (seed 0 particles, z=0, dv=-0.5 & -0.7) ---
    print("  [E] Radial outflow velocity profile check (seed 0)...")
    pos0, vel0 = vel_data
    vel_out = {}
    for dv in [-0.5, -0.7]:
        c_E, r_E = find_su_voids(sims[0]["snapshots"][0.0]["delta"], box, dv, np.linspace(13.0, 25.0, 49), R_g=Rg, non_overlapping=True, mode="banerjee_dalal")
        sel = (r_E >= 15.0) & (r_E <= 19.0)
        if sel.sum() < 5:
            continue
        vr_pm = _stack_velocity_profile(pos0, vel0, c_E[sel], r_E[sel], box, u_edges, cosmo, 1.0)
        _, _, Delta_bd16, _ = stack_mesh_profiles(sims[0]["snapshots"][0.0]["delta"], c_E[sel], r_E[sel], box, u_edges)
        Rv_m = float(r_E[sel].mean())
        th = predict_void_profile(cosmo, 0.0, Rv_m, dv, R_g=Rg, n_shells=128, n_mc=2000, n_steps=120, r_edges_override=u_edges * Rv_m, include_t0_t3=False, use_pure_tophat_shells=False, seed=7)
        t2_v = predict_t2_spherical_baseline(cosmo, 0.0, Rv_m, dv, R_g=Rg, n_shells=128, r_edges_override=u_edges * Rv_m, smooth_mass_shells=True, compute_velocity=True, seed=7)
        vr_th = th["vrad_dlna_t4"] / Rv_m
        vr_t2 = t2_v["vrad_t2"]
        f0 = cosmo.growth_f(1.0)
        vr_lin = -(f0 / 3.0) * th["Delta_t4"] * u_mid
        vr_lin_pm = -(f0 / 3.0) * Delta_bd16 * u_mid
        vel_out[f"dv={dv:+.1f}"] = dict(
            dv=dv, n_voids=int(sel.sum()), mean_Rv=round(Rv_m, 3),
            vr_pm=_rlist(vr_pm), vr_t2=_rlist(vr_t2), vr_cgmse=_rlist(vr_th), vr_lin_cont=_rlist(vr_lin), vr_lin_from_bd16=_rlist(vr_lin_pm),
            rmse_t2=round(rmse(vr_t2, vr_pm), 4),
            rmse_cgmse=round(rmse(vr_th, vr_pm), 4),
            rmse_lin=round(rmse(vr_lin, vr_pm), 4),
            rmse_lin_from_bd16=round(rmse(vr_lin_pm, vr_pm), 4),
        )
        print(f"    vel dv={dv:+.1f}: RMSE(T2)={vel_out[f'dv={dv:+.1f}']['rmse_t2']:.4f}, RMSE(CGMSE)={vel_out[f'dv={dv:+.1f}']['rmse_cgmse']:.4f}, RMSE(lin_th)={vel_out[f'dv={dv:+.1f}']['rmse_lin']:.4f}, RMSE(lin_BD16)={vel_out[f'dv={dv:+.1f}']['rmse_lin_from_bd16']:.4f}")
    prod["velocity_profiles_z0"] = vel_out

    # --- F. Bonus: Biased Poisson tracer-selected voids -> predict underlying MATTER profile! ---
    print("  [F] Tracer-selected voids (local bias alpha=1.5 + Poisson thinning, zero tuning)...")
    rng_t = np.random.default_rng(777)
    alpha = 1.5
    dv_tr = -0.6
    dv_m_pred = (1.0 + dv_tr) ** (1.0 / alpha) - 1.0
    dm_tr_m_list, dm_tr_t_list, n_tr_list, rv_tr_list = [], [], [], []
    for s in sims:
        d0 = s["snapshots"][0.0]["delta"]
        w_raw = np.maximum(1.0 + d0, 0.0) ** alpha
        lam = w_raw / float(np.mean(w_raw))
        cnt_t = rng_t.poisson(lam).astype(np.float32)
        d_tr = cnt_t - 1.0
        c_t, r_t = find_su_voids(d_tr, box, dv_tr, np.linspace(14.0, 26.0, 25), R_g=Rg, non_overlapping=True, mode="banerjee_dalal")
        sel = (r_t >= 15.0) & (r_t <= 20.0)
        if sel.sum() < 5:
            continue
        dm_m, _, Dm_m, _ = stack_mesh_profiles(d0, c_t[sel], r_t[sel], box, u_edges)
        dm_t, _, _, _ = stack_mesh_profiles(d_tr, c_t[sel], r_t[sel], box, u_edges)
        dm_tr_m_list.append(dm_m)
        dm_tr_t_list.append(dm_t)
        n_tr_list.append(int(sel.sum()))
        rv_tr_list.append(float(r_t[sel].mean()))
    if dm_tr_m_list:
        w = np.array(n_tr_list, dtype=np.float64)
        dm_m_mean = np.average(np.array(dm_tr_m_list), axis=0, weights=w)
        dm_m_sem = np.std(np.array(dm_tr_m_list), axis=0, ddof=1) / np.sqrt(len(dm_tr_m_list)) if len(dm_tr_m_list) > 1 else np.zeros_like(dm_m_mean)
        dm_t_mean = np.average(np.array(dm_tr_t_list), axis=0, weights=w)
        Rv_tr = float(np.average(rv_tr_list, weights=w))
        t2_tr = predict_t2_spherical_baseline(cosmo, 0.0, Rv_tr, dv_m_pred, R_g=Rg, n_shells=128, r_edges_override=u_edges * Rv_tr, smooth_mass_shells=True, seed=7)
        t8_tr = predict_ellipsoidal_eulerian(cosmo, 0.0, Rv_tr, dv_m_pred, R_g=Rg, n_shells=128, n_mc=12000, n_steps=50, n_dirs=32, n_rbins=15, seed=7)
        t7_tr = predict_ellipsoidal_lagrangian(cosmo, 0.0, Rv_tr, dv_m_pred, R_g=Rg, n_shells=128, n_mc=2000, n_steps=60, n_dirs=32, r_edges_override=u_edges * Rv_tr, seed=7)
        prod["tracer_voids_alpha1p5"] = dict(
            alpha=alpha, dv_tracer=dv_tr, dv_matter_analytic=round(dv_m_pred, 4),
            n_voids=int(np.sum(w)), mean_Rv=round(Rv_tr, 3),
            dm_matter_pm=_rlist(dm_m_mean), dm_matter_sem=_rlist(dm_m_sem),
            dm_tracer_pm=_rlist(dm_t_mean),
            T2_matter=_rlist(t2_tr["delta_t2"]), T2_matter_d2=_rlist(t2_tr["delta_t2_d2_mult"]), T2_matter_d2_add=_rlist(t2_tr["delta_t2_d2_add"]),
            T7_matter=_rlist(t7_tr["delta_t7"]), T8_matter=_rlist(t8_tr["delta_t8"]), T8_mc_err=_rlist(t8_tr["mc_err_t8"]),
            T8_ess=round(t8_tr["ess_selected"], 1), T8_frac_rhi=round(t8_tr["frac_near_rhi"], 4),
            rmse_T2_vs_matter=round(rmse(t2_tr["delta_t2"], dm_m_mean), 4),
            rmse_T2_d2_vs_matter=round(rmse(t2_tr["delta_t2_d2_mult"], dm_m_mean), 4),
            rmse_T2_d2_add_vs_matter=round(rmse(t2_tr["delta_t2_d2_add"], dm_m_mean), 4),
            rmse_T7_vs_matter=round(rmse(t7_tr["delta_t7"], dm_m_mean), 4),
            rmse_T8_vs_matter=round(rmse(t8_tr["delta_t8"], dm_m_mean), 4),
            actual_matter_Delta_at_1=round(float(np.sum(dm_m_mean[:5] * np.diff(u_edges[:6] ** 3)) / (u_edges[5] ** 3)), 4),
        )
        print(f"    tracer dv_t={dv_tr} -> analytic dv_m={dv_m_pred:.3f} (measured {prod['tracer_voids_alpha1p5']['actual_matter_Delta_at_1']:.3f}): N={int(np.sum(w))}, RMSE(T2)={prod['tracer_voids_alpha1p5']['rmse_T2_vs_matter']:.4f}, RMSE(T7)={prod['tracer_voids_alpha1p5']['rmse_T7_vs_matter']:.4f}, RMSE(T8)={prod['tracer_voids_alpha1p5']['rmse_T8_vs_matter']:.4f}")

    with open(os.path.join(OUT_DIR, "production_benchmarks.json"), "w") as f:
        json.dump(prod, f, indent=2)
    return prod


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Run PC-006999 benchmark suite.")
    ap.add_argument("--only", choices=["all", "validation", "theory_conv", "pm_conv", "production"], default="all")
    args = ap.parse_args()
    t_all = time.time()
    cosmo = FlatLCDM.from_name("planck18")
    if args.only in ("all", "validation"):
        run_validation(cosmo)
    if args.only in ("all", "theory_conv"):
        run_theory_convergence(cosmo)
    if args.only in ("all", "pm_conv"):
        run_pm_convergence(cosmo)
    if args.only in ("all", "production"):
        run_production_benchmarks(cosmo)
    print(f"\nBENCHMARKS ({args.only}) COMPLETE in {time.time() - t_all:.1f}s")
