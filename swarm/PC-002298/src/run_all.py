"""Master reproducible analysis runner for PC-002298.

Usage:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
        PYTHONPATH=submission/PC-002298 python3 -m src.run_all

Generates:
    submission/PC-002298/results/verification_benchmarks.json
    submission/PC-002298/results/convergence_tables.json
    submission/PC-002298/results/pulx_bounds.json
    submission/PC-002298/results/fig1_funnel_pareto.png
    submission/PC-002298/results/fig2_flagship_feasibility.png
"""
import json
import math
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .constants import G, C, M_SUN, M_NS_FID, R_NS_FID, E_CYC_12_KEV, KAPPA_T
from .disk_magnetosphere import solve_chashkina_disk, propeller_spindown_B_estimates
from .multipole_column import (
    compute_rosseland_opacities, MagnetizedOpacityTable,
    compute_max_column_luminosity, multipole_B_vec, multipole_psi
)
from .funnel_mc import run_funnel_mc_single
from .joint_analysis import CoupledPULXSolver


BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_PATH = os.path.join(BASE_DIR, "data", "pulx_catalog.json")
OUT_DIR = os.path.join(BASE_DIR, "results")


def _clean_for_json(obj):
    if isinstance(obj, dict):
        return {k: _clean_for_json(v) for k, v in obj.items() if k != "grids"}
    if isinstance(obj, (list, tuple)):
        return [_clean_for_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, np.ndarray):
        return _clean_for_json(obj.tolist())
    return obj


def run_verification_and_convergence():
    """Run all limiting-case benchmarks and resolution convergence tables (with one size beyond)."""
    t0 = time.time()
    bench = {}
    conv = {}

    # ------------------------------------------------------------------
    # 1. Module 1 (Chashkina+19 5-ODE) benchmarks & convergence
    # ------------------------------------------------------------------
    print("[1/4] Module 1 benchmarks & convergence (Chashkina+19 5-ODE)...")
    m1_bench = []
    for mu30, md in [(1.0, 100.0), (1.0, 300.0), (1.0, 3000.0), (10.0, 3000.0), (10.0, 10000.0)]:
        p_eq = 1.3 * (mu30 ** (6.0 / 7.0)) * (md ** (-3.0 / 7.0))
        r = solve_chashkina_disk(mu30, md, 10.0 * p_eq, n_r_out=256, rtol=1e-8, atol=1e-10)
        m1_bench.append({
            "mu30": mu30, "mdot0_ch": md, "r_in": r["r_in"],
            "r_plateau_eq29": 170.0 * (mu30 ** (4.0 / 9.0)),
            "xi": r["xi"], "xi_eff": r["xi_eff"],
            "Mdot_in_ratio": r["Mdot_in_ratio"], "r_sph": r["r_sph"],
            "eos_max_rel_err": r["eos_max_rel_err"], "converged": r["converged"],
        })
    bench["chashkina_disk"] = m1_bench

    m1_conv = []
    for nr, tol in [(64, 1e-5), (128, 1e-6), (256, 1e-8), (512, 1e-10)]:
        r = solve_chashkina_disk(10.0, 5000.0, 1.137, n_r_out=nr, rtol=tol, atol=tol * 1e-2)
        m1_conv.append({
            "N_r": nr, "rtol": tol, "r_in": r["r_in"],
            "xi_eff": r["xi_eff"], "Mdot_in_ratio": r["Mdot_in_ratio"],
            "eos_max_rel_err": r["eos_max_rel_err"],
        })
    conv["chashkina_disk"] = m1_conv

    # ------------------------------------------------------------------
    # 2. Module 2 (Opacity + Multipolar Column) benchmarks & convergence
    # ------------------------------------------------------------------
    print("[2/4] Module 2 benchmarks & convergence (Opacity + Multipolar Column)...")
    # Opacity quadrature convergence + Paczynski (1992) asymptote + zero-field Thomson
    op_conv = []
    for nqE, nqM in [(48, 16), (96, 32), (192, 64)]:
        segs = [(1e-4, 2.0, nqE // 3), (2.0, 8.0, nqE // 3), (8.0, 35.0, nqE - 2 * (nqE // 3))]
        xs, ws = [], []
        for a, b, nq in segs:
            u, w = np.polynomial.legendre.leggauss(nq)
            xs.append(0.5 * (b - a) * u + 0.5 * (b + a))
            ws.append(0.5 * (b - a) * w)
        x_nodes, x_weights = np.concatenate(xs), np.concatenate(ws)
        u_m, w_m = np.polynomial.legendre.leggauss(nqM)
        mu_nodes, mu_weights = 0.5 * (u_m + 1.0), 0.5 * w_m
        kp1, kn1, kp2, kn2 = compute_rosseland_opacities(1.0e14, 1.0, x_nodes, x_weights, mu_nodes, mu_weights, False)
        kp1_m, kn1_m, _, _ = compute_rosseland_opacities(3.0e13, 30.0, x_nodes, x_weights, mu_nodes, mu_weights, False)
        op_conv.append({
            "N_E": nqE, "N_mu": nqM,
            "kperp1_1e14_1keV": float(kn1), "kpar1_1e14_1keV": float(kp1),
            "kperp1_3e13_30keV": float(kn1_m), "kpar1_3e13_30keV": float(kp1_m),
        })
    conv["opacity_quadrature"] = op_conv

    E_cyc_1e14 = E_CYC_12_KEV * 100.0
    anal_perp = (math.pi ** 2) * (1.0 / E_cyc_1e14) ** 2
    anal_par = 2.0 * anal_perp
    # Zero-field Thomson test
    u_m, w_m = np.polynomial.legendre.leggauss(32)
    segs = [(1e-4, 2.0, 32), (2.0, 8.0, 32), (8.0, 35.0, 32)]
    xs, ws = [], []
    for a, b, nq in segs:
        u, w = np.polynomial.legendre.leggauss(nq)
        xs.append(0.5 * (b - a) * u + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w)
    kp0, kn0, kp02, kn02 = compute_rosseland_opacities(
        1.0e9, 1.0, np.concatenate(xs), np.concatenate(ws), 0.5 * (u_m + 1.0), 0.5 * w_m, False
    )
    # Exact div(B)=0 numerical finite-difference verification for dipole+octupole & dipole+quadrupole
    div_checks = {}
    for l_m in (2, 3):
        r0, th0 = 1.3 * R_NS_FID, 0.35
        dr, dth = 1e-5 * r0, 1e-6
        Br_p, _, _ = multipole_B_vec(r0 + dr, th0, 1e13, 5e13, l_m)
        Br_m, _, _ = multipole_B_vec(r0 - dr, th0, 1e13, 5e13, l_m)
        _, Bt_p, _ = multipole_B_vec(r0, th0 + dth, 1e13, 5e13, l_m)
        _, Bt_m, _ = multipole_B_vec(r0, th0 - dth, 1e13, 5e13, l_m)
        _, _, Bmag = multipole_B_vec(r0, th0, 1e13, 5e13, l_m)
        div_B = (
            ((r0 + dr) ** 2 * Br_p - (r0 - dr) ** 2 * Br_m) / (2 * dr * r0 ** 2)
            + (math.sin(th0 + dth) * Bt_p - math.sin(th0 - dth) * Bt_m) / (2 * dth * r0 * math.sin(th0))
        )
        div_checks[f"l={l_m}_rel_divB"] = abs(div_B) * r0 / Bmag

    op_tab = MagnetizedOpacityTable(n_B=55, n_T=75, n_quad_E=96, n_quad_mu=32, rel_landau=False)
    # Mushtukov+15 Fig. 3 & Fig. 4 benchmarks
    m15_fig3 = []
    for B_b, exp_list in [(1e13, [0.8e39, 1.3e39, 2.0e39]), (1e14, [13.1e39, 16.5e39, 17.2e39])]:
        for hr, le in zip([0.25, 0.5, 1.0], exp_list):
            res = compute_max_column_luminosity(B_b, 0.0, 6.66e7, op_tab, zeta=0.212, H_max_over_R=hr, n_z=200, n_x=32)
            m15_fig3.append({
                "B_G": B_b, "H_over_R": hr, "L_ours": res["L_max"], "L_Mushtukov15_Fig3": le,
                "ratio": res["L_max"] / le
            })

    m15_fig4 = []
    for B_b, le in [(1e12, 1.3e39), (1e13, 2.5e39), (3e13, 7.0e39), (1e14, 2.5e40), (3e14, 6.0e40)]:
        mu = 0.5 * B_b * R_NS_FID ** 3
        rm_fn = lambda L_acc, _mu=mu: 0.5 * (_mu ** 2 / ((L_acc * R_NS_FID / (G * M_NS_FID)) * math.sqrt(2.0 * G * M_NS_FID))) ** (2.0 / 7.0)
        res = compute_max_column_luminosity(B_b, 0.0, rm_fn, op_tab, zeta=0.2, H_max_over_R=1.0, n_z=200, n_x=32)
        m15_fig4.append({"B_G": B_b, "L_max_ours": res["L_max"], "L_max_Mushtukov15_Fig4": le, "ratio": res["L_max"] / le})

    bench["opacity_and_column"] = {
        "paczynski_kperp_ours": op_conv[1]["kperp1_1e14_1keV"],
        "paczynski_kperp_exact": anal_perp,
        "paczynski_kperp_rel_diff": abs(op_conv[1]["kperp1_1e14_1keV"] - anal_perp) / anal_perp,
        "paczynski_kpar_ours": op_conv[1]["kpar1_1e14_1keV"],
        "paczynski_kpar_exact": anal_par,
        "paczynski_kpar_rel_diff": abs(op_conv[1]["kpar1_1e14_1keV"] - anal_par) / anal_par,
        "zero_B_thomson": {"kpar1": float(kp0), "kperp1": float(kn0), "kpar2": float(kp02), "kperp2": float(kn02)},
        "div_B_checks": div_checks,
        "mushtukov15_fig3": m15_fig3,
        "mushtukov15_fig4": m15_fig4,
    }

    col_conv = []
    mu_c = 0.5 * 1e13 * R_NS_FID ** 3
    rm_c = lambda L_acc: 0.5 * (mu_c ** 2 / ((L_acc * R_NS_FID / (G * M_NS_FID)) * math.sqrt(2.0 * G * M_NS_FID))) ** (2.0 / 7.0)
    for nz, nx in [(50, 16), (100, 24), (200, 32), (400, 48)]:
        res = compute_max_column_luminosity(1e13, 1e14, rm_c, op_tab, l_mult=3, zeta=0.2, f_X=1.0, n_z=nz, n_x=nx)
        col_conv.append({"N_z": nz, "N_x": nx, "L_max": res["L_max"], "T_base_keV": res["T_center_base_keV"]})
    conv["accretion_column"] = col_conv

    # ------------------------------------------------------------------
    # 3. Module 3 (3D Numba Funnel MC) benchmarks & convergence
    # ------------------------------------------------------------------
    print("[3/4] Module 3 benchmarks & convergence (3D Numba Funnel MC)...")
    res_open = run_funnel_mc_single(
        H_over_Rin=0.0, xi_spin_deg=0.0, alpha_mag_deg=45.0,
        beam_type="pencil", beam_n=2.0, r_s_over_r_em=0.0,
        n_photons=1600000, n_mu_bins=25, n_phase_bins=24, seed=123
    )
    idx_c = 21
    mu_c_val = float(res_open["mu_centers"][idx_c])
    pf_exact = 2.0 * mu_c_val * math.sqrt(1.0 - mu_c_val ** 2)
    pf_mc = float(res_open["PF_smooth"][idx_c, 0])
    bench["funnel_mc_open_limit"] = {
        "mu_obs": mu_c_val, "PF_mc": pf_mc, "PF_exact": pf_exact,
        "rel_err": abs(pf_mc - pf_exact) / pf_exact
    }

    # MC convergence on BOTH moderate-PF funnel (H/Rin=2, alpha=60, fan) AND deep funnel (H/Rin=10)
    mc_conv_mod = []
    mc_conv_deep = []
    for ng in [100000, 400000, 1600000, 6400000]:
        r1 = run_funnel_mc_single(
            H_over_Rin=2.0, tan_theta_f=0.0, v_wind_c=0.15,
            xi_spin_deg=0.0, alpha_mag_deg=60.0,
            beam_type="fan", beam_n=2.0, r_s_over_r_em=0.25,
            tau_lt_H=0.05, n_photons=ng, n_mu_bins=20, n_phase_bins=24, seed=201
        )
        mc_conv_mod.append({
            "N_gamma": ng,
            "a_faceon": float(r1["a_beam"][-1, 0]),
            "PF_faceon": float(r1["PF_smooth"][-1, 0]),
            "a_mid": float(r1["a_beam"][14, 0]),
            "PF_mid": float(r1["PF_smooth"][14, 0]),
        })
        r2 = run_funnel_mc_single(
            H_over_Rin=10.0, tan_theta_f=0.0, v_wind_c=0.15,
            xi_spin_deg=0.0, alpha_mag_deg=60.0,
            beam_type="fan", beam_n=2.0, r_s_over_r_em=0.25,
            tau_lt_H=0.20, n_photons=ng, n_mu_bins=20, n_phase_bins=24, seed=202
        )
        mc_conv_deep.append({
            "N_gamma": ng,
            "a_faceon": float(r2["a_beam"][-1, 0]),
            "PF_faceon": float(r2["PF_smooth"][-1, 0]),
        })
    conv["funnel_mc_H2"] = mc_conv_mod
    conv["funnel_mc_H10"] = mc_conv_deep

    print(f"    Verification & convergence finished in {time.time() - t0:.1f} s.")
    return bench, conv


def run_full_pulx_study():
    """Run the full 7-PULX coupled feasibility & necessity-bound analysis + sensitivity suite."""
    t0 = time.time()
    with open(DATA_PATH) as f:
        catalog = json.load(f)
    sources = catalog["sources"]

    print("[4/4] Building CoupledPULXSolver (Chashkina table + Column tables + 3D MC Pareto)...")
    solver_fid = CoupledPULXSolver(
        M_ns=M_NS_FID, R_ns=R_NS_FID, alpha=0.1, eps_w=0.5,
        n_z_col=100, n_x_col=16, mc_photons=60000, rel_landau=False
    )
    print(f"    CoupledPULXSolver built in {time.time() - t0:.1f} s (disk grid conv={solver_fid.disk_conv_frac:.1%}).")

    # Build relativistic-Landau & massive-NS (2.0 M_sun, 12 km) column/disk sensitivity solvers
    # (reusing exact MC Pareto & disk table where physically identical!)
    solver_rel = CoupledPULXSolver(
        M_ns=M_NS_FID, R_ns=R_NS_FID, alpha=0.1, eps_w=0.5,
        n_z_col=100, n_x_col=16, mc_photons=60000, rel_landau=True,
        col_specs=[("fid_f1_z02_l3", (1.0, 0.2, 3))],
        reuse_disk_from=solver_fid, reuse_mc_from=solver_fid
    )
    solver_2msun = CoupledPULXSolver(
        M_ns=2.0 * M_SUN, R_ns=1.2e6, alpha=0.1, eps_w=0.5,
        n_z_col=100, n_x_col=16, mc_photons=60000, rel_landau=False,
        col_specs=[("fid_f1_z02_l3", (1.0, 0.2, 3))],
        reuse_disk_from=None, reuse_mc_from=solver_fid
    )

    # Run fiducial + 9 systematic sensitivity suites across all 7 PULXs!
    scenarios = [
        ("fiducial_strict",   solver_fid,   dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("fiducial_fan",      solver_fid,   dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="fan_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("fiducial_p95",      solver_fid,   dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="all_p95",    use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("mixed_pol_f07",     solver_fid,   dict(wind_mode="chashkina",   col_key="mix_f07_z02_l3", pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("thin_wall_z01",     solver_fid,   dict(wind_mode="chashkina",   col_key="thin_f1_z01_l3", pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("quadrupole_l2",     solver_fid,   dict(wind_mode="chashkina",   col_key="quad_f1_z02_l2", pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("strong_wind_ss73",  solver_fid,   dict(wind_mode="strong_ss73", col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("no_propeller",      solver_fid,   dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=False, use_m82_orbital=False, use_pf_range_min=True)),
        ("m82_with_porb",     solver_fid,   dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=True,  use_m82_orbital=True,  use_pf_range_min=True)),
        ("m82_porb_ss73",     solver_fid,   dict(wind_mode="strong_ss73", col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=True,  use_m82_orbital=True,  use_pf_range_min=True)),
        ("rel_landau_BQ",     solver_rel,   dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
        ("massive_2Msun",     solver_2msun, dict(wind_mode="chashkina",   col_key="fid_f1_z02_l3",  pf_mode="all_strict", use_propeller=True,  use_m82_orbital=False, use_pf_range_min=True)),
    ]

    all_results = {
        "pareto_frontier": {
            "a_grid": solver_fid.mc_a_grid.tolist(),
            "tau_grid": solver_fid.mc_tau_grid.tolist(),
            "PF_fan_max": solver_fid.pf_fan_max.tolist(),
            "PF_all_max": solver_fid.pf_all_max.tolist(),
            "PF_all_p95": solver_fid.pf_all_p95.tolist(),
            "max_a_by_H_fan": solver_fid.max_a_by_H_fan,
            "max_a_by_H_all": solver_fid.max_a_by_H_all,
        },
        "scenarios": {},
    }

    fid_raw_grids = {}
    fan_raw_grids = {}
    for sc_name, slv, kw in scenarios:
        sc_res = {}
        for src in sources:
            if sc_name in ("m82_with_porb", "m82_porb_ss73") and src["id"] != "M82_X2":
                continue
            r = slv.analyze_source(src, **kw)
            sc_res[src["id"]] = r
            if sc_name == "fiducial_strict":
                fid_raw_grids[src["id"]] = r
            if sc_name == "fiducial_fan":
                fan_raw_grids[src["id"]] = r
        all_results["scenarios"][sc_name] = sc_res

    # Also record NGC 5907 ULX-1 off-state propeller spin-down analytic B_dip bracket
    ngc5907 = [s for s in sources if s["id"] == "NGC5907_ULX1"][0]
    all_results["ngc5907_spindown_B"] = propeller_spindown_B_estimates(
        ngc5907["P_s"], ngc5907["Pdot_off_s_s"]
    )

    # Generate diagnostic & publication figures
    _make_figures(solver_fid, fid_raw_grids, fan_raw_grids, sources)

    return all_results


def _make_figures(solver, fid_grids, fan_grids, sources):
    os.makedirs(OUT_DIR, exist_ok=True)

    # Figure 1: 3D MC Funnel Pareto Frontier (PF_max vs a_beam across tau_lt = H_f / (c P_spin))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    a_g = solver.mc_a_grid
    colors = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]
    for idx, (tau, col) in enumerate(zip(solver.mc_tau_grid, colors)):
        ax1.plot(a_g, solver.pf_all_max[idx] * 100, "-o", color=col, ms=4, label=rf"All beams max ($\tau_{{\rm lt}}={tau:g}$)")
        if idx in (0, 2, 4):
            ax1.plot(a_g, solver.pf_fan_max[idx] * 100, "--", color=col, alpha=0.85, label=rf"Fan beam max ($\tau_{{\rm lt}}={tau:g}$)")
    ax1.axhline(20, color="gray", ls=":", lw=1)
    ax1.text(30, 21.5, "NGC 5907 / P13 (~20%)", fontsize=8, color="gray")
    ax1.axhline(60, color="gray", ls=":", lw=1)
    ax1.text(30, 61.5, "NGC 300 ULX1 (~60%)", fontsize=8, color="gray")
    ax1.set_xscale("log")
    ax1.set_xlim(1, 80)
    ax1.set_ylim(0, 100)
    ax1.set_xlabel(r"Geometric Beaming Amplification $a_{\rm beam} = L_{\rm iso}/L_{\rm int} = 1/b$")
    ax1.set_ylabel("Maximum Pulsed Fraction PF (%)")
    ax1.set_title("3D MC Wind-Funnel Pareto Frontier")
    ax1.legend(fontsize=7.2, loc="upper right", ncol=1)
    ax1.grid(True, which="both", alpha=0.25)

    hs = sorted(solver.max_a_by_H_all.keys())
    ax2.plot(hs, [solver.max_a_by_H_all[h] for h in hs], "-o", color="#1f77b4", label="All beams (cyl + conical)")
    ax2.plot(hs, [solver.max_a_by_H_fan[h] for h in hs], "--s", color="#d62728", label="Fan beam (n=2, GR, $v_w=0.15c$)")
    ax2.set_xscale("symlog", linthresh=1.0)
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Funnel Aspect Ratio $H_f / R_M$")
    ax2.set_ylabel(r"Maximum Amplification $a_{\rm max}$")
    ax2.set_title("Self-Consistent Funnel Depth vs. Max Beaming")
    ax2.legend(fontsize=8.5)
    ax2.grid(True, which="both", alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_funnel_pareto.png"), dpi=160)
    plt.close()

    # Figure 2: 2D Feasibility Maps in (B_dip, a_beam) for the 3 flagship PULXs + Swift J0243 anchor
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.2))
    plot_ids = ["NGC5907_ULX1", "M82_X2", "NGC7793_P13", "Swift_J0243"]
    for ax, sid in zip(axes.ravel(), plot_ids):
        r = fid_grids[sid]
        g = r["grids"]
        B_g = g["B_grid"]
        a_g = g["a_grid"]
        # Plot required multipole ratio R_m = B_surf/B_dip where C1..C4 hold
        rm_show = np.where(g["m_pre_full"], np.log10(np.clip(g["req_mult_ratio"], 1.0, 100.0)), np.nan)
        pcm = ax.pcolormesh(B_g, a_g, rm_show.T, shading="auto", cmap="viridis", vmin=0.0, vmax=2.0)
        # Overlay pure-dipole feasible contour (red hatching / contour)
        if np.any(g["m_dip_full"]):
            ax.contourf(B_g, a_g, g["m_dip_full"].T.astype(float), levels=[0.5, 1.5], colors="none", hatches=["///"], alpha=0)
            ax.contour(B_g, a_g, g["m_dip_full"].T.astype(float), levels=[0.5], colors="red", linewidths=2.0)
        # Overlay individual constraint boundaries: C2 (torque), C3_pf (MC PF bound), C1 (corotation)
        ax.contour(B_g, a_g, g["m_C1"].T.astype(float), levels=[0.5], colors="black", linestyles="--", linewidths=1.2)
        ax.contour(B_g, a_g, g["m_C3_pf"].T.astype(float), levels=[0.5], colors="orange", linestyles=":", linewidths=1.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e11, 3e14)
        ax.set_ylim(1.0, 80.0)
        ax.set_xlabel(r"Surface Polar Dipole $B_{\rm dip}$ (G)")
        ax.set_ylabel(r"Beaming Amplification $a_{\rm beam} = 1/b$")
        ax.set_title(f"{r['source_name']} (PF $\\geq$ {r['config']['PF_req']*100:.0f}%)")
        cb = plt.colorbar(pcm, ax=ax)
        cb.set_label(r"$\log_{10}(B_{\rm surf}/B_{\rm dip})_{\rm min}$")
        ax.grid(True, which="both", alpha=0.2)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_flagship_feasibility.png"), dpi=160)
    plt.close()


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    bench_path = os.path.join(OUT_DIR, "verification_benchmarks.json")
    conv_path = os.path.join(OUT_DIR, "convergence_tables.json")
    if os.environ.get("SKIP_BENCH") == "1" and os.path.exists(bench_path) and os.path.exists(conv_path):
        print("[1-3/4] Skipping already-verified benchmarks & convergence (SKIP_BENCH=1).")
    else:
        bench, conv = run_verification_and_convergence()
        with open(bench_path, "w") as f:
            json.dump(_clean_for_json(bench), f, indent=2)
        with open(conv_path, "w") as f:
            json.dump(_clean_for_json(conv), f, indent=2)

    all_res = run_full_pulx_study()
    with open(os.path.join(OUT_DIR, "pulx_bounds.json"), "w") as f:
        json.dump(_clean_for_json(all_res), f, indent=2)

    # Print crisp executive summary table to stdout
    print("\n" + "=" * 96)
    print("EXECUTIVE SUMMARY: FIDUCIAL STRICT BOUNDS (Chashkina+19 + Octupole + Strict All-Beam MC PF)")
    print("=" * 96)
    hdr = f"{'Source':18s} | {'a_max(trq)':>10s} | {'a_max(PF)':>9s} | {'DipDef(full)':>12s} | {'DipFeas?':>8s} | {'B_dip [G]':>19s} | {'(Bs/Bd)_min':>11s} | {'a_beam':>11s}"
    print(hdr)
    print("-" * len(hdr))
    fid = all_res["scenarios"]["fiducial_strict"]
    for sid, r in fid.items():
        mf = r["multipolar_full"]
        df = r["pure_dipole_full"]
        b_str = f"{mf['B_dip_min_G']:.1e}-{mf['B_dip_max_G']:.1e}" if mf["feasible"] else "INFEASIBLE"
        rm_str = f"{mf['mult_ratio_min']:.2f}" if mf["feasible"] else "---"
        a_str = f"{mf['a_beam_min']:.1f}-{mf['a_beam_max']:.1f}" if mf["feasible"] else "---"
        print(
            f"{r['source_name']:18s} | {r['a_max_torque_only']:10.2f} | {r['a_max_with_PF']:9.2f} | "
            f"{r['pure_dipole_deficit_full']:12.2f} | {str(df['feasible']):>8s} | {b_str:>19s} | {rm_str:>11s} | {a_str:>11s}"
        )


if __name__ == "__main__":
    main()
