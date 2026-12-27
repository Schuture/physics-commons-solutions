#!/usr/bin/env python3
"""Clean, zero-aliasing piecewise-grid rerun for cubic Fm-3m Mg2IrH6 (0 GPa).

Fixes valence t2g-spike quadrature aliasing (where uniform-panel Gauss-Legendre
integrated to occ_tot = 21.71 e- instead of 19.00 e-). Uses disjoint exact-weight
bins partitioning each band segment (valence [-12.5, -4.0], conduction [-1.15, 6.0],
upper [6.0, 15.0], gap empty) so electron count is preserved (~19.00 e-/cell) at
every grid resolution.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
import numpy as np

from run_mg2irh6 import make_spliced_dos, make_W_func_mg
from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    interp_2d_kernel,
    HA_TO_EV,
)


def build_exact_binned_grid(segs, dos_func_eV, e_ref_n=27501):
    """Build composite Gauss-Legendre energy grid with exact-weight bin-averaged DOS.

    For each panel (a, b, n) in eV, computes Gauss-Legendre nodes/weights (e_i, w_i)
    with sum w_i = b - a, partitions [a, b] into disjoint bins of exact width w_i
    (x_0 = a, x_{i+1} = x_i + w_i), and sets N_i = (1/w_i) int_{x_i}^{x_{i+1}} N(e) de.
    Guarantees exact integral conservation to machine precision with zero aliasing!
    """
    es, ws, Ns = [], [], []
    for a, b, n in segs:
        x, w = np.polynomial.legendre.leggauss(n)
        ei = 0.5 * (b - a) * x + 0.5 * (a + b)
        wi = 0.5 * (b - a) * w
        edges = np.concatenate([[a], a + np.cumsum(wi)])
        edges[-1] = b
        # Fine sub-grid for exact panel integration
        n_sub = max(2001, int((b - a) / 0.001) + 1)
        e_sub = np.linspace(a, b, n_sub)
        n_sub_val = dos_func_eV(e_sub)
        # Cumulative trapezoid integral
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (n_sub_val[:-1] + n_sub_val[1:]) * np.diff(e_sub))])
        c_edges = np.interp(edges, e_sub, cum)
        Ni = np.diff(c_edges) / wi
        es.append(ei)
        ws.append(wi)
        Ns.append(Ni)
    e_eV = np.concatenate(es)
    w_eV = np.concatenate(ws)
    N_eV_spin = np.concatenate(Ns)
    return e_eV / HA_TO_EV, w_eV / HA_TO_EV, N_eV_spin * HA_TO_EV


def make_segs(level="std"):
    if level == "std":
        # 120 pts: 40 val, 80 cond+upper (gap [-4.0, -1.15] empty)
        return [
            (-12.5, -5.8, 20), (-5.8, -4.0, 20),
            (-1.15, -0.6, 8), (-0.6, 0.0, 24), (0.0, 0.6, 24),
            (0.6, 6.0, 14), (6.0, 15.0, 10),
        ]
    elif level == "fine":
        # 180 pts: finer in every segment
        return [
            (-12.5, -5.8, 32), (-5.8, -4.0, 32),
            (-1.15, -0.6, 12), (-0.6, 0.0, 36), (0.0, 0.6, 36),
            (0.6, 6.0, 20), (6.0, 15.0, 12),
        ]
    else:
        raise ValueError(level)


def run_modes(solver, modes, T_lo=10.0, T_hi=300.0):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        print(f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} (ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) dSe={info.get('dSe',0):+.3f} it={info.get('n_norm_iter',0)} err={info.get('norm_err',0):.1e} muF={info.get('mu_F_eV',0):+.2f}", flush=True)
    return res


DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def main():
    t0 = time.time()
    har = np.load(os.path.join(DATA_DIR, "Mg2IrH6_har_a2f.npz"))
    anh = np.load(os.path.join(DATA_DIR, "Mg2IrH6_anh_a2f.npz"))
    boz_W = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_W.npz"))
    boz_dos = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_dos_clean.npz"))
    sanna_dos = np.load(os.path.join(DATA_DIR, "sanna_Mg2IrH6_dos.npz"))

    # Precompute full-range spliced Sanna DOS once so sub-panel integration preserves exact t2g bump!
    e_ref_full = np.linspace(-12.5, 15.0, 27501)
    N_sanna_ref_eV = make_spliced_dos(e_ref_full, sanna_dos, boz_dos, restore_t2g=True) / HA_TO_EV  # st/eV/spin
    sanna_fn = lambda e: np.interp(e, e_ref_full, N_sanna_ref_eV, left=0.0, right=0.0)
    boz_fn = lambda e: 0.5 * np.interp(e, boz_dos["e_eV"], boz_dos["dos"], left=0.0, right=0.0)  # st/eV/spin

    e_Ha, w_Ha, N_sanna_Ha = build_exact_binned_grid(make_segs("std"), sanna_fn)
    e_eV = e_Ha * HA_TO_EV
    _, _, N_boz_Ha = build_exact_binned_grid(make_segs("std"), boz_fn)
    W_stat_Ha = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_eV)
    N_F_sanna = float(sanna_fn(np.array([0.0]))[0] * HA_TO_EV)
    N_F_boz = float(boz_fn(np.array([0.0]))[0] * HA_TO_EV)
    m_occ = e_eV <= 0.0
    print(f"STD grid: Ne={len(e_eV)}, sanna occ={2*np.sum(w_Ha[m_occ]*N_sanna_Ha[m_occ]):.5f} tot={2*np.sum(w_Ha*N_sanna_Ha):.5f} NF={N_F_sanna/HA_TO_EV:.3f} | boz occ={2*np.sum(w_Ha[m_occ]*N_boz_Ha[m_occ]):.5f} NF={N_F_boz/HA_TO_EV:.3f}", flush=True)

    results = {"grid_std_Ne": int(len(e_eV)), "occ_sanna": round(float(2*np.sum(w_Ha[m_occ]*N_sanna_Ha[m_occ])), 5),
               "occ_boz": round(float(2*np.sum(w_Ha[m_occ]*N_boz_Ha[m_occ])), 5), "sweep": {}}

    # Static baselines
    print("\n=== 1. Clean static baselines ===", flush=True)
    s_san_stat = FullBandwidthEliashberg(e_Ha, w_Ha, N_sanna_Ha, har["w_meV"], har["a2f"],
                                         lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
                                         W_stat_Ha, N_F_Ha=N_F_sanna, wmax_ir=2.0, eps_ir=1e-9)
    results["static_sanna"] = run_modes(s_san_stat, [
        ("ph_only", "ph_only", "ph", None),
        ("mu*_0.16", "mu_star", "stat_no_chi", 0.16),
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi", "stat", "stat_w_chi", None),
    ], T_lo=20.0, T_hi=220.0)

    s_boz_stat = FullBandwidthEliashberg(e_Ha, w_Ha, N_boz_Ha, har["w_meV"], har["a2f"],
                                         lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
                                         W_stat_Ha, N_F_Ha=N_F_boz, wmax_ir=2.0, eps_ir=1e-9)
    results["static_boz"] = run_modes(s_boz_stat, [
        ("ph_only", "ph_only", "ph", None),
        ("mu*_0.16", "mu_star", "stat_no_chi", 0.16),
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi", "stat", "stat_w_chi", None),
    ], T_lo=20.0, T_hi=220.0)

    # Clean dynamical sweep (focusing on key representative models + Bozier DOS + anharmonic)
    modes_all = [
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi",  "stat", "stat_w_chi",  None),
        ("dyn_pair",    "dyn",  "ph",          None),
        ("dyn_pair_Z",  "dyn",  "dyn_Z",       None),
        ("dyn_G0W0",    "dyn",  "dyn_G0W0",    None),
        ("dyn_full",    "dyn",  "dyn_full",    None),
        ("dyn_chi_sub", "dyn",  "dyn_chi_sub", None),
        ("dyn_chi_qp",  "dyn",  "dyn_chi_qp",  None),
    ]
    modes_core = [m for m in modes_all if m[0] in ("stat_no_chi", "stat_w_chi", "dyn_pair", "dyn_pair_Z", "dyn_full", "dyn_chi_sub")]

    configs = [
        ("A_mb2.5_eps3",     "two_comp_rpa", 2.5, 3.0, False, None, "har", "sanna", modes_core),
        ("A_mb2.5_eps5",     "two_comp_rpa", 2.5, 5.0, False, None, "har", "sanna", modes_all),
        ("A_mb2.5_eps8",     "two_comp_rpa", 2.5, 8.0, False, None, "har", "sanna", modes_core),
        ("A_mb2.5_eps5_LF",  "two_comp_rpa", 2.5, 5.0, True,  None, "har", "sanna", modes_core),
        ("A_mb2.5_eps5_boz", "two_comp_rpa", 2.5, 5.0, False, None, "har", "boz",   modes_core),
        ("A_mb2.5_eps5_anh", "two_comp_rpa", 2.5, 5.0, False, None, "anh", "sanna", modes_core),
        ("B_mb2.5_eps5",     "eff_ueg",      2.5, 5.0, False, None, "har", "sanna", modes_all),
        ("C_wpc0.8",         "two_pole_gpp", 2.5, 5.0, False, 0.8,  "har", "sanna", modes_core),
        ("C_wpc1.5",         "two_pole_gpp", 2.5, 5.0, False, 1.5,  "har", "sanna", modes_all),
        ("C_wpc4.0",         "two_pole_gpp", 2.5, 5.0, False, 4.0,  "har", "sanna", modes_core),
    ]

    print("\n=== 2. Clean zero-aliasing dynamical sweep ===", flush=True)
    for cname, mod, mb, eps_i, lf, wpc, ph_t, dos_t, m_run in configs:
        N_use = N_sanna_Ha if dos_t == "sanna" else N_boz_Ha
        NF_use = N_F_sanna if dos_t == "sanna" else N_F_boz
        ph_dat = har if ph_t == "har" else anh
        W_func, V_bare, info = make_W_func_mg(e_eV, W_stat_Ha, mb, eps_i, model=mod,
                                              include_local_field=lf, q_mode="energy_dep", w_pc_eV=wpc)
        print(f"\n  [{cname}] model={mod} m_b={mb} eps_inf={eps_i} w_pc_scr={info['wp_c_screened_eV']:.2f} eV V/W0={info['v_over_w0']:.2f}", flush=True)
        s = FullBandwidthEliashberg(e_Ha, w_Ha, N_use, ph_dat["w_meV"], ph_dat["a2f"],
                                    W_func, V_bare, N_F_Ha=NF_use, wmax_ir=6.0, eps_ir=1e-9)
        r = run_modes(s, m_run, T_lo=5.0, T_hi=280.0)
        results["sweep"][cname] = {"info": info, "ph": ph_t, "dos": dos_t, "modes": r}

    # Convergence test: fine binned grid (Ne=160, wmax_ir=8, eps_ir=1e-10)
    print("\n=== 3. Convergence test (A_mb2.5_eps5, fine binned Ne=160, wmax=8, eps=1e-10) ===", flush=True)
    ef_Ha, wf_Ha, Nf_sanna_Ha = build_exact_binned_grid(make_segs("fine"), sanna_fn)
    ef_eV = ef_Ha * HA_TO_EV
    mf = ef_eV <= 0.0
    print(f"FINE grid: Ne={len(ef_eV)}, sanna occ={2*np.sum(wf_Ha[mf]*Nf_sanna_Ha[mf]):.5f} tot={2*np.sum(wf_Ha*Nf_sanna_Ha):.5f}", flush=True)
    W_sf = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, ef_eV)
    Wf_f, Vf_f, _ = make_W_func_mg(ef_eV, W_sf, 2.5, 5.0, model="two_comp_rpa", q_mode="energy_dep")
    sf = FullBandwidthEliashberg(ef_Ha, wf_Ha, Nf_sanna_Ha, har["w_meV"], har["a2f"],
                                 Wf_f, Vf_f, N_F_Ha=N_F_sanna, wmax_ir=8.0, eps_ir=1e-10)
    results["convergence_fine"] = {
        "Ne": int(len(ef_eV)),
        "occ_sanna": round(float(2*np.sum(wf_Ha[mf]*Nf_sanna_Ha[mf])), 5),
        "modes": run_modes(sf, modes_core, T_lo=5.0, T_hi=280.0),
    }

    results["elapsed_total_s"] = round(time.time() - t0, 1)
    with open(os.path.join(DATA_DIR, "mg2irh6_clean_results.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone clean Mg2IrH6 in {results['elapsed_total_s']} s!", flush=True)


if __name__ == "__main__":
    main()
