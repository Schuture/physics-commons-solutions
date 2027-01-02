"""Master reproducible analysis runner for PC-002298.

Usage (from inside the submission folder):
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
        python3 -m src.run_all

Generates:
    results/verification_benchmarks.json
    results/convergence_tables.json
    results/pulx_bounds.json
    results/fig1_funnel_pareto.png
    results/fig2_flagship_feasibility.png
"""
import json
import math
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .constants import G, C, M_SUN, M_NS_FID, R_NS_FID, E_CYC_12_KEV, KAPPA_T, mdot_edd_chashkina
from .disk_magnetosphere import solve_chashkina_disk, propeller_spindown_B_estimates
from .multipole_column import (
    compute_rosseland_opacities, MagnetizedOpacityTable,
    compute_max_column_luminosity, multipole_B_vec, multipole_psi
)
from .funnel_mc import run_funnel_mc_single, run_funnel_mc_multi_tau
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

    # High-H/R Pareto-edge convergence (N_gamma = 6e4 -> 2.5e5 -> 1e6 -> 2e6/4e6) + max_scat=300 vs 100000 check
    high_h_conv = []
    tau_chk = [0.0, 0.1, 0.3, 1.0, 3.0]
    for label, H_c, tth_c, vw_c, xi_c, al_c, bt_c, bn_c, ugr_c, nlist in [
        ("H40_pen2_cyl_20_60",  40.0, 0.00, 0.00, 20.0, 60.0, "pencil", 2.0, 0.00, [60000, 250000, 1000000, 4000000]),
        ("H80_pen2_cyl_20_60",  80.0, 0.00, 0.00, 20.0, 60.0, "pencil", 2.0, 0.00, [60000, 250000, 1000000, 2000000]),
        ("H80_pen2_cone_40_75", 80.0, 0.20, 0.15, 40.0, 75.0, "pencil", 2.0, 0.00, [60000, 250000, 1000000, 4000000]),
        ("H80_fan_cone_20_60",  80.0, 0.25, 0.15, 20.0, 60.0, "fan",    2.0, 0.25, [60000, 250000, 1000000, 4000000]),
    ]:
        rows = []
        for nph in nlist:
            rl = run_funnel_mc_multi_tau(
                H_c, tau_chk, tan_theta_f=tth_c, v_wind_c=vw_c,
                xi_spin_deg=xi_c, alpha_mag_deg=al_c,
                beam_type=bt_c, beam_n=bn_c, r_s_over_r_em=ugr_c,
                n_photons=nph, n_phase_bins=24, seed=5164, max_scat=100000
            )
            a_f = rl[0]["a_beam"].ravel()
            neff_f = rl[0]["n_eff"].ravel()
            pf0_f = rl[0]["PF_smooth"].ravel()
            pf3_f = rl[4]["PF_smooth"].ravel()
            m = neff_f >= 1000
            if np.any(m):
                ma = float(np.max(a_f[m]))
                mt = m & (a_f >= 0.85 * ma)
                rows.append({
                    "N_gamma": nph, "escape_frac": rl[0]["escape_frac"],
                    "max_a_neff1000": ma,
                    "max_PF_tau0_top": float(np.max(pf0_f[mt])),
                    "max_PF_tau3_top": float(np.max(pf3_f[mt])),
                })
            else:
                rows.append({
                    "N_gamma": nph, "escape_frac": rl[0]["escape_frac"],
                    "max_a_neff1000": None, "max_PF_tau0_top": None, "max_PF_tau3_top": None,
                })
        high_h_conv.append({"config": label, "rows": rows})
    conv["funnel_mc_high_H_convergence"] = high_h_conv

    # Diagnostic check: seed 5164 at H/R=40 with max_scat=300 (truncation bug) vs max_scat=100000 (exact escape)
    scat_diag = []
    for msc in (300, 100000):
        rl = run_funnel_mc_multi_tau(
            40.0, tau_chk, tan_theta_f=0.0, v_wind_c=0.0,
            xi_spin_deg=20.0, alpha_mag_deg=60.0,
            beam_type="pencil", beam_n=2.0, r_s_over_r_em=0.0,
            n_photons=1500000, n_phase_bins=24, seed=5164, max_scat=msc
        )
        a_f = rl[0]["a_beam"].ravel()
        nr_f = rl[0]["n_raw"].ravel()
        m600 = nr_f >= 600
        ma = float(np.max(a_f[m600])) if np.any(m600) else None
        mt = m600 & (a_f >= 0.85 * ma) if ma is not None else np.zeros_like(m600)
        scat_diag.append({
            "max_scat": msc,
            "escape_frac": rl[0]["escape_frac"],
            "max_a_nr600": ma,
            "max_PF_tau0_top": float(np.max(rl[0]["PF_smooth"].ravel()[mt])) if np.any(mt) else None,
            "max_PF_tau3_top": float(np.max(rl[4]["PF_smooth"].ravel()[mt])) if np.any(mt) else None,
        })
    bench["funnel_mc_max_scat_diagnostic"] = scat_diag

    ext = run_extended_diagnostics(op_tab_fid=op_tab)
    bench.update(ext)

    print(f"    Verification & convergence finished in {time.time() - t0:.1f} s.")
    return bench, conv


def run_extended_diagnostics(op_tab_fid=None):
    """Run three reproducible extended verification checks:
      1. Exact continuous (alpha, i) open-beam (H_f=0) beaming bounds subject to PF >= PF_min
         for pencil n=2, pencil n=4, and GR fan n=2 (u_GR=0.25).
      2. Narrow-cone high-H/R MC probe (tan_theta_f=0.05, H/R=160, N=4e6, 100% escape) directly
         sampling a > 15 with both N_eff-debiased PF and split-half cross-power PF.
      3. Direct un-interpolated Chashkina 5-ODE + 2D column BVP spot-checks at revised optimal points.
    """
    ext = {}

    # 1. Exact continuous (alpha, i) open-beam (H_f = 0) bounds
    phis = np.linspace(0.0, 2.0 * math.pi, 128, endpoint=False)
    als = np.radians(np.linspace(1.0, 89.0, 89))
    incs = np.radians(np.linspace(0.5, 89.5, 90))
    mu_q = np.linspace(-0.9999, 0.9999, 4000)
    open_bounds = {}
    for name, btype, bn, ugr in [
        ("pencil_n2", "pencil", 2.0, 0.0),
        ("pencil_n4", "pencil", 4.0, 0.0),
        ("fan_n2_GR025", "fan", 2.0, 0.25),
    ]:
        if btype == "pencil":
            norm = bn + 1.0
            intens = lambda c_inf, _n=norm, _bn=bn: _n * (np.abs(c_inf) ** _bn)
        else:
            def _one_pole(c_inf, _u=ugr, _bn=bn):
                c_em = 1.0 - (1.0 - c_inf) * (1.0 - _u)
                valid = (c_em >= -1.0) & (c_em <= 1.0)
                s2 = np.where(valid, np.maximum(0.0, 1.0 - c_em * c_em), 0.0)
                return s2 ** (0.5 * _bn)
            avg_v = float(np.mean(_one_pole(mu_q) + _one_pole(-mu_q)))
            intens = lambda c_inf, _op=_one_pole, _av=avg_v: (_op(c_inf) + _op(-c_inf)) / _av

        best_any = 0.0
        best_pf = {pth: {"a_max": 0.0, "alpha_deg": 0.0, "i_deg": 0.0, "PF": 0.0} for pth in (0.15, 0.18, 0.25, 0.50)}
        for al in als:
            ca, sa = math.cos(al), math.sin(al)
            c_dot = np.cos(incs)[:, None] * ca + np.sin(incs)[:, None] * sa * np.cos(phis)[None, :]
            F = intens(c_dot)
            f_ave = np.mean(F, axis=1)
            f_max, f_min = np.max(F, axis=1), np.min(F, axis=1)
            pf = np.where(f_max + f_min > 0, (f_max - f_min) / (f_max + f_min), 0.0)
            best_any = max(best_any, float(np.max(f_ave)))
            for pth in best_pf:
                m = pf >= pth
                if np.any(m):
                    j = int(np.argmax(np.where(m, f_ave, -1.0)))
                    if f_ave[j] > best_pf[pth]["a_max"]:
                        best_pf[pth] = {
                            "a_max": float(f_ave[j]),
                            "alpha_deg": float(math.degrees(al)),
                            "i_deg": float(math.degrees(incs[j])),
                            "PF": float(pf[j]),
                        }
        open_bounds[name] = {"a_max_any_PF": best_any, "by_PF_min": {f"{k:.2f}": v for k, v in best_pf.items()}}
    ext["open_beam_analytic_bounds"] = open_bounds

    # 2. Narrow-cone high-H/R MC probe directly sampling a > 15 (N=4e6, 100% escape)
    narrow_probe = []
    for label, H_c, tth_c, vw_c, bt_c, bn_c, ugr_c, xi_c, al_c in [
        ("pen2_cone005_H160_40_75", 160.0, 0.05, 0.15, "pencil", 2.0, 0.00, 40.0, 75.0),
        ("fan_cone005_H160_20_60",  160.0, 0.05, 0.15, "fan",    2.0, 0.25, 20.0, 60.0),
    ]:
        rl = run_funnel_mc_multi_tau(
            H_c, [0.0, 0.3, 3.0], tan_theta_f=tth_c, v_wind_c=vw_c,
            xi_spin_deg=xi_c, alpha_mag_deg=al_c,
            beam_type=bt_c, beam_n=bn_c, r_s_over_r_em=ugr_c,
            n_photons=4000000, n_phase_bins=24, seed=7200, max_scat=100000
        )
        a_f = rl[0]["a_beam"].ravel()
        ne_f = rl[0]["n_eff"].ravel()
        p0_f = rl[0]["PF_smooth"].ravel()
        x0_f = rl[0]["PF_cross"].ravel()
        p3_f = rl[2]["PF_smooth"].ravel()
        x3_f = rl[2]["PF_cross"].ravel()
        m_hi = (ne_f >= 2000) & (a_f >= 15.0)
        idx_best = int(np.argmax(np.where(m_hi, p0_f, -1.0))) if np.any(m_hi) else None
        narrow_probe.append({
            "config": label, "N_gamma": 4000000, "escape_frac": rl[0]["escape_frac"],
            "max_a_neff2000": float(np.max(a_f[ne_f >= 2000])) if np.any(ne_f >= 2000) else None,
            "best_cell_a_ge_15_neff2000": None if idx_best is None else {
                "a_beam": float(a_f[idx_best]), "n_eff": float(ne_f[idx_best]),
                "PF_tau0": float(p0_f[idx_best]), "PF_cross_tau0": float(x0_f[idx_best]),
                "PF_tau3": float(p3_f[idx_best]), "PF_cross_tau3": float(x3_f[idx_best]),
            }
        })
    ext["extended_narrow_cone_probe"] = narrow_probe

    # 3. Direct un-interpolated Chashkina 5-ODE + 2D column BVP spot-checks at revised optimal points
    if op_tab_fid is None:
        op_tab_fid = MagnetizedOpacityTable(n_B=55, n_T=75, n_quad_E=96, n_quad_mu=32, rel_landau=False)
    op_tab_rel = MagnetizedOpacityTable(n_B=55, n_T=75, n_quad_E=96, n_quad_mu=32, rel_landau=True)
    with open(DATA_PATH) as f:
        cat = {s["id"]: s for s in json.load(f)["sources"]}
    spot_checks = []
    for sid, sc, mode, Bdip, ab, Mns, Rns, opt, fx, zeta, lm in [
        ("NGC5907_ULX1", "fiducial_strict", "FULL",    3.067e13,  2.783, 1.4 * M_SUN, 1.0e6, op_tab_fid, 1.0, 0.2, 3),
        ("NGC5907_ULX1", "rel_landau_BQ",   "FULL",    3.067e13,  2.783, 1.4 * M_SUN, 1.0e6, op_tab_rel, 1.0, 0.2, 3),
        ("NGC5907_ULX1", "thin_wall_z01",   "FULL",    3.067e13,  2.783, 1.4 * M_SUN, 1.0e6, op_tab_fid, 1.0, 0.1, 3),
        ("NGC5907_ULX1", "massive_2Msun",   "PF_ONLY", 2.47e13,  11.23,  2.0 * M_SUN, 1.2e6, op_tab_fid, 1.0, 0.2, 3),
        ("NGC7793_P13",  "fiducial_strict", "FULL",    9.08e12,   2.783, 1.4 * M_SUN, 1.0e6, op_tab_fid, 1.0, 0.2, 3),
        ("NGC7793_P13",  "fiducial_fan",    "PF_ONLY", 9.08e12,   2.66,  1.4 * M_SUN, 1.0e6, op_tab_fid, 1.0, 0.2, 3),
        ("Swift_J0243",  "fiducial_strict", "FULL",    5.91e12,   1.10,  1.4 * M_SUN, 1.0e6, op_tab_fid, 1.0, 0.2, 3),
    ]:
        src = cat[sid]
        L_int_cons = src["L_iso_on_range_erg_s"][0] / ab
        Mdot_in = (src["L_iso_on_erg_s"] / ab) * Rns / (G * Mns)
        mu30 = 0.5 * Bdip * (Rns ** 3) / 1.0e30
        md_ch = Mdot_in / mdot_edd_chashkina(Mns)
        dres = solve_chashkina_disk(mu30, md_ch, src["P_s"], M_ns=Mns, n_r_out=128, rtol=1e-7, atol=1e-9)
        col = compute_max_column_luminosity(
            Bdip, 0.0, dres["R_in_cm"], opt, l_mult=lm, zeta=zeta, f_X=fx,
            M_ns=Mns, R_ns=Rns, n_z=200, n_x=32
        )
        spot_checks.append({
            "source_id": sid, "scenario": sc, "mode": mode,
            "B_dip_G": Bdip, "a_beam": ab, "R_M_direct_cm": dres["R_in_cm"],
            "L_int_cons_erg_s": L_int_cons, "L_col_direct_erg_s": col["L_max"],
            "direct_pure_dipole_deficit": L_int_cons / col["L_max"],
        })
    ext["direct_bvp_spot_checks"] = spot_checks
    return ext


def run_full_pulx_study():
    """Run the full 7-PULX coupled feasibility & necessity-bound analysis + sensitivity suite."""
    t0 = time.time()
    with open(DATA_PATH) as f:
        catalog = json.load(f)
    sources = catalog["sources"]

    print("[4/4] Building CoupledPULXSolver (Chashkina table + Column tables + 3D MC Pareto)...")
    solver_fid = CoupledPULXSolver(
        M_ns=M_NS_FID, R_ns=R_NS_FID, alpha=0.1, eps_w=0.5,
        n_z_col=100, n_x_col=16, mc_photons=1000000, mc_min_neff=1000, rel_landau=False
    )
    print(f"    CoupledPULXSolver built in {time.time() - t0:.1f} s (disk grid conv={solver_fid.disk_conv_frac:.1%}).")

    # Build relativistic-Landau & massive-NS (2.0 M_sun, 12 km) column/disk sensitivity solvers
    # (reusing exact MC Pareto & disk table where physically identical!)
    solver_rel = CoupledPULXSolver(
        M_ns=M_NS_FID, R_ns=R_NS_FID, alpha=0.1, eps_w=0.5,
        n_z_col=100, n_x_col=16, mc_photons=1000000, mc_min_neff=1000, rel_landau=True,
        col_specs=[("fid_f1_z02_l3", (1.0, 0.2, 3))],
        reuse_disk_from=solver_fid, reuse_mc_from=solver_fid
    )
    solver_2msun = CoupledPULXSolver(
        M_ns=2.0 * M_SUN, R_ns=1.2e6, alpha=0.1, eps_w=0.5,
        n_z_col=100, n_x_col=16, mc_photons=1000000, mc_min_neff=1000, rel_landau=False,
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
            "mc_photons_per_cfg": solver_fid.mc_photons,
            "mc_min_neff": solver_fid.mc_min_neff,
            "mc_min_escape_frac": solver_fid.mc_min_escape_frac,
            "a_sampled_max_all": solver_fid.a_sampled_max_all,
            "a_sampled_max_fan": solver_fid.a_sampled_max_fan,
            "PF_fan_max": solver_fid.pf_fan_max.tolist(),
            "PF_fan_p95": solver_fid.pf_fan_p95.tolist(),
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
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    a_g = solver.mc_a_grid
    colors = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"]
    for idx, (tau, col) in enumerate(zip(solver.mc_tau_grid, colors)):
        m_all = np.isfinite(solver.pf_all_max[idx])
        ax1.plot(a_g[m_all], solver.pf_all_max[idx, m_all] * 100, "-o", color=col, ms=4, label=rf"All beams max ($\tau_{{\rm lt}}={tau:g}$)")
        if idx in (0, 2, 4):
            m_fan = np.isfinite(solver.pf_fan_max[idx])
            ax1.plot(a_g[m_fan], solver.pf_fan_max[idx, m_fan] * 100, "--", color=col, alpha=0.85, label=rf"Fan beam max ($\tau_{{\rm lt}}={tau:g}$)")
    # Shade unsampled high-a region (unconstrained by H/R <= 80 funnel family)
    ax1.axvspan(solver.a_sampled_max_all, 80.0, color="#eeeeee", alpha=0.85, zorder=0)
    ax1.axvline(solver.a_sampled_max_all, color="#555555", ls="-.", lw=1.1)
    ax1.text(
        solver.a_sampled_max_all * 1.08, 42.0,
        f"Unsampled in $H_f/R_M \\leq 80$\n($a > {solver.a_sampled_max_all:g}$, unconstrained)",
        fontsize=8.0, color="#444444", va="center"
    )
    ax1.axhline(20, color="gray", ls=":", lw=1)
    ax1.text(16.5, 21.8, "NGC 5907 / P13 (~20%)", fontsize=7.8, color="#555555")
    ax1.axhline(60, color="gray", ls=":", lw=1)
    ax1.text(4.2, 61.8, "NGC 300 ULX1 (~60%)", fontsize=7.8, color="#555555")
    ax1.set_xscale("log")
    ax1.set_xlim(1, 80)
    ax1.set_ylim(0, 102)
    ax1.set_xlabel(r"Geometric Beaming Amplification $a_{\rm beam} = L_{\rm iso}/L_{\rm int} = 1/b$")
    ax1.set_ylabel("Maximum Pulsed Fraction PF (%)")
    ax1.set_title(r"3D MC Wind-Funnel Pareto Frontier ($N_\gamma=10^6$, $N_{\rm eff}\geq 10^3$)")
    ax1.legend(fontsize=7.0, loc="upper right", ncol=1, framealpha=0.9)
    ax1.grid(True, which="both", alpha=0.25)

    hs = sorted(solver.max_a_by_H_all.keys())
    ax2.plot(hs, [solver.max_a_by_H_all[h] for h in hs], "-o", color="#1f77b4", label="All beams (cyl + conical, 100% esc.)")
    ax2.plot(hs, [solver.max_a_by_H_fan[h] for h in hs], "--s", color="#d62728", label="Fan beam (n=2, GR, $v_w=0.15c$)")
    ax2.set_xscale("symlog", linthresh=1.0)
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Funnel Aspect Ratio $H_f / R_M$")
    ax2.set_ylabel(r"Maximum Amplification $a_{\rm max}$")
    ax2.set_title("Self-Consistent Funnel Depth vs. Max Beaming")
    ax2.legend(fontsize=8.3, loc="upper left")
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
        # Overlay individual constraint boundaries: C1 (corotation), C3_pf (sampled MC PF bound)
        ax.contour(B_g, a_g, g["m_C1"].T.astype(float), levels=[0.5], colors="black", linestyles="--", linewidths=1.2)
        if np.any(g["m_C3_pf"]) and not np.all(g["m_C3_pf"]):
            ax.contour(B_g, a_g, g["m_C3_pf"].T.astype(float), levels=[0.5], colors="orange", linestyles=":", linewidths=1.8)
        ax.axhline(solver.a_sampled_max_all, color="#666666", ls="-.", lw=0.9, alpha=0.75)
        ax.axhspan(solver.a_sampled_max_all, 80.0, color="#eeeeee", alpha=0.45, zorder=0)
        if sid == "NGC5907_ULX1":
            ax.plot([], [], "k--", lw=1.2, label=r"Corotation ($R_M = R_{\rm co}$)")
            ax.plot([], [], color="orange", ls=":", lw=1.8, label=r"Sampled MC PF boundary ($H_f/R_M\leq 80$)")
            ax.plot([], [], color="#666666", ls="-.", lw=0.9, label=rf"Unsampled MC region ($a > {solver.a_sampled_max_all:g}$)")
            ax.legend(fontsize=7.3, loc="upper left", framealpha=0.9)
        elif sid == "M82_X2":
            ax.plot([], [], "r-", lw=2.0, label="Pure-dipole feasible (FULL)")
            ax.legend(fontsize=7.5, loc="upper left", framealpha=0.9)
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
    hdr = f"{'Source':18s} | {'a_max(trq)':>10s} | {'a_max(trq+C4)':>13s} | {'a_max(PF)':>9s} | {'DipDef(full)':>12s} | {'DipFeas?':>8s} | {'B_dip [G]':>19s} | {'(Bs/Bd)_min':>11s} | {'a_beam':>11s}"
    print("\n" + "=" * len(hdr))
    print("EXECUTIVE SUMMARY: FIDUCIAL STRICT BOUNDS (Chashkina+19 + Octupole + Strict All-Beam MC PF)")
    print("=" * len(hdr))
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
            f"{r['source_name']:18s} | {r['a_max_torque_only']:10.2f} | {r['a_max_torque_with_propeller']:13.2f} | {r['a_max_with_PF']:9.2f} | "
            f"{r['pure_dipole_deficit_full']:12.2f} | {str(df['feasible']):>8s} | {b_str:>19s} | {rm_str:>11s} | {a_str:>11s}"
        )


if __name__ == "__main__":
    main()
