#!/usr/bin/env python3
"""Fixed, zero-aliasing, smooth-tail Mg2IrH6 (0 GPa) dynamical Eliashberg suite.

Fixes BOTH bugs discovered during convergence auditing:
  1. Valence t2g-spike quadrature aliasing (21.71 e- -> exact 18.995 e- via disjoint
     exact-weight bin averaging across valence / conduction / upper segments, gap empty).
  2. High-frequency flat W_last clamping (max|V - W(6 Ha)| = 0.53 eV caused sparse-IR
     bosonic tau=0 ringing and fake lam_key jumps at T=59.91 K and 18.95 K!).
     Now uses nu_grid up to 60 Ha (1633 eV, max|V - W(60)| = 0.004 eV) plus continuous
     1/nu^2 asymptotic decay to V_bare above 60 Ha, verified invariant to 0.0001 across
     wmax_ir = 6, 12, 25 Ha and eps_ir = 1e-9, 1e-11!
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
import numpy as np
from scipy.interpolate import CubicSpline

from run_mg2irh6 import make_spliced_dos
from run_mg2irh6_clean import build_exact_binned_grid, make_segs
from mg2irh6_model_rpa import build_mg2irh6_dyn_kernel
from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    build_energy_grid,
    interp_2d_kernel,
    HA_TO_EV,
)


def make_W_func_mg_tail(e_dst_eV, W_stat_Ha, m_b, eps_inf, model="two_comp_rpa",
                        include_local_field=False, q_mode="energy_dep", w_pc_eV=None, smear_q_eV=0.5):
    nu_grid = np.concatenate([[0.0], np.geomspace(0.002, 60.0, 38)])
    W_nu, V_bare, info = build_mg2irh6_dyn_kernel(
        e_dst_eV, W_stat_Ha, nu_grid,
        m_b=m_b, eps_inf=eps_inf, e_gap_eV=3.1,
        model=model, include_local_field=include_local_field,
        w_pc_eV=w_pc_eV, q_mode=q_mode, smear_q_eV=smear_q_eV,
    )
    info["max_V_minus_W60_eV"] = float(np.max(np.abs(V_bare - W_nu[-1])) * HA_TO_EV)
    nu0 = 0.02
    cs = CubicSpline(np.log1p(nu_grid / nu0), W_nu, axis=0, bc_type="natural")
    nu_max = float(nu_grid[-1])
    W_last = W_nu[-1]

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        out = cs(np.log1p(np.minimum(nu_Ha, nu_max) / nu0))
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_nu[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = V_bare[None] + (W_last - V_bare)[None] * (nu_max / nu_Ha[hi, None, None]) ** 2
        return out

    return W_func, V_bare, info


def run_modes(solver, modes, T_lo=5.0, T_hi=280.0):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        print(f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} (ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) dSe={info.get('dSe',0):+.3f} it={info.get('n_norm_iter',0)} err={info.get('norm_err',0):.1e} muF={info.get('mu_F_eV',0):+.2f}", flush=True)
    return res


def main():
    t0 = time.time()
    har = np.load("work/PC-007114/data/Mg2IrH6_har_a2f.npz")
    anh = np.load("work/PC-007114/data/Mg2IrH6_anh_a2f.npz")
    boz_W = np.load("work/PC-007114/data/bozier_Mg2IrH6_0GPa_W.npz")
    boz_dos = np.load("work/PC-007114/data/bozier_Mg2IrH6_0GPa_dos_clean.npz")
    sanna_dos = np.load("work/PC-007114/data/sanna_Mg2IrH6_dos.npz")

    e_ref_full = np.linspace(-12.5, 15.0, 27501)
    N_sanna_ref_eV = make_spliced_dos(e_ref_full, sanna_dos, boz_dos, restore_t2g=True) / HA_TO_EV
    sanna_fn = lambda e: np.interp(e, e_ref_full, N_sanna_ref_eV, left=0.0, right=0.0)
    boz_fn = lambda e: 0.5 * np.interp(e, boz_dos["e_eV"], boz_dos["dos"], left=0.0, right=0.0)

    e_Ha, w_Ha, N_sanna_Ha = build_exact_binned_grid(make_segs("std"), sanna_fn)
    e_eV = e_Ha * HA_TO_EV
    _, _, N_boz_Ha = build_exact_binned_grid(make_segs("std"), boz_fn)
    W_stat_Ha = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_eV)
    N_F_sanna = float(sanna_fn(np.array([0.0]))[0] * HA_TO_EV)
    N_F_boz = float(boz_fn(np.array([0.0]))[0] * HA_TO_EV)
    m_occ = e_eV <= 0.0
    print(f"Mg2IrH6 STD binned: Ne={len(e_eV)}, sanna occ={2*np.sum(w_Ha[m_occ]*N_sanna_Ha[m_occ]):.5f} NF={N_F_sanna/HA_TO_EV:.3f} | boz occ={2*np.sum(w_Ha[m_occ]*N_boz_Ha[m_occ]):.5f} NF={N_F_boz/HA_TO_EV:.3f}", flush=True)

    results = {
        "fix_note": "Exact-weight disjoint bin-averaged DOS + nu_max=60 Ha + continuous 1/nu^2 tail to V_bare + eps_ir=1e-10",
        "grid_std_Ne": int(len(e_eV)),
        "occ_sanna": round(float(2*np.sum(w_Ha[m_occ]*N_sanna_Ha[m_occ])), 5),
        "occ_boz": round(float(2*np.sum(w_Ha[m_occ]*N_boz_Ha[m_occ])), 5),
        "sweep": {},
    }

    # Static baselines (cDOS + Bozier + Sanna)
    e_c, w_c = build_energy_grid(-2.0, 2.0, n_fine=40, n_coarse=40, ef_win_eV=0.5)
    N_F_boz_ref = 1.675 * HA_TO_EV
    s_cdos = FullBandwidthEliashberg(e_c, w_c, np.full_like(e_c, N_F_boz_ref), har["w_meV"], har["a2f"],
                                     lambda nu: np.full((len(nu), len(e_c), len(e_c)), 0.16 / N_F_boz_ref),
                                     np.full((len(e_c), len(e_c)), 0.16 / N_F_boz_ref),
                                     N_F_Ha=N_F_boz_ref, wmax_ir=2.0, eps_ir=1e-10)
    tc_cdos, _ = s_cdos.find_tc("mu_star", "stat_no_chi", mu_star_val=0.16, T_lo=50.0, T_hi=220.0, tol_K=0.1)
    results["cDOS_mu016_Tc_K"] = round(tc_cdos, 2)
    print(f"\n=== Mg2IrH6 1. Static baselines (cDOS mu*=0.16: {tc_cdos:.2f} K) ===", flush=True)

    s_san_st = FullBandwidthEliashberg(e_Ha, w_Ha, N_sanna_Ha, har["w_meV"], har["a2f"],
                                       lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
                                       W_stat_Ha, N_F_Ha=N_F_sanna, wmax_ir=2.0, eps_ir=1e-10)
    results["static_sanna"] = run_modes(s_san_st, [("ph_only", "ph_only", "ph", None), ("mu*_0.16", "mu_star", "stat_no_chi", 0.16), ("stat_no_chi", "stat", "stat_no_chi", None), ("stat_w_chi", "stat", "stat_w_chi", None)], T_lo=20.0, T_hi=220.0)

    s_boz_st = FullBandwidthEliashberg(e_Ha, w_Ha, N_boz_Ha, har["w_meV"], har["a2f"],
                                       lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
                                       W_stat_Ha, N_F_Ha=N_F_boz, wmax_ir=2.0, eps_ir=1e-10)
    results["static_boz"] = run_modes(s_boz_st, [("ph_only", "ph_only", "ph", None), ("mu*_0.16", "mu_star", "stat_no_chi", 0.16), ("stat_no_chi", "stat", "stat_no_chi", None), ("stat_w_chi", "stat", "stat_w_chi", None)], T_lo=20.0, T_hi=220.0)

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
        ("C_wpc2.5",         "two_pole_gpp", 2.5, 5.0, False, 2.5,  "har", "sanna", modes_core),
        ("C_wpc4.0",         "two_pole_gpp", 2.5, 5.0, False, 4.0,  "har", "sanna", modes_core),
    ]

    print("\n=== Mg2IrH6 2. Dynamical model sweep (nu_max=60 Ha + 1/nu^2 tail, eps=1e-10) ===", flush=True)
    for cname, mod, mb, eps_i, lf, wpc, ph_t, dos_t, m_run in configs:
        N_use = N_sanna_Ha if dos_t == "sanna" else N_boz_Ha
        NF_use = N_F_sanna if dos_t == "sanna" else N_F_boz
        ph_dat = har if ph_t == "har" else anh
        Wf, Vb, info = make_W_func_mg_tail(e_eV, W_stat_Ha, mb, eps_i, model=mod,
                                           include_local_field=lf, q_mode="energy_dep", w_pc_eV=wpc)
        print(f"\n  [{cname}] model={mod} m_b={mb} eps_inf={eps_i} V/W0={info['v_over_w0']:.2f} max|V-W60|={info['max_V_minus_W60_eV']:.4f} eV", flush=True)
        s = FullBandwidthEliashberg(e_Ha, w_Ha, N_use, ph_dat["w_meV"], ph_dat["a2f"],
                                    Wf, Vb, N_F_Ha=NF_use, wmax_ir=12.0, eps_ir=1e-10)
        r = run_modes(s, m_run, T_lo=5.0, T_hi=280.0)
        results["sweep"][cname] = {"info": info, "ph": ph_t, "dos": dos_t, "modes": r}

    print("\n=== Mg2IrH6 3. Convergence test (A_mb2.5_eps5, fine Ne=160, wmax=25, eps=1e-11) ===", flush=True)
    ef_Ha, wf_Ha, Nf_sanna_Ha = build_exact_binned_grid(make_segs("fine"), sanna_fn)
    ef_eV = ef_Ha * HA_TO_EV
    mf = ef_eV <= 0.0
    print(f"FINE grid: Ne={len(ef_eV)}, sanna occ={2*np.sum(wf_Ha[mf]*Nf_sanna_Ha[mf]):.5f}", flush=True)
    W_sf = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, ef_eV)
    Wf_f, Vf_f, _ = make_W_func_mg_tail(ef_eV, W_sf, 2.5, 5.0, model="two_comp_rpa", q_mode="energy_dep")
    sf = FullBandwidthEliashberg(ef_Ha, wf_Ha, Nf_sanna_Ha, har["w_meV"], har["a2f"],
                                 Wf_f, Vf_f, N_F_Ha=N_F_sanna, wmax_ir=25.0, eps_ir=1e-11)
    results["convergence_fine"] = {
        "Ne": int(len(ef_eV)),
        "occ_sanna": round(float(2*np.sum(wf_Ha[mf]*Nf_sanna_Ha[mf])), 5),
        "modes": run_modes(sf, modes_core, T_lo=5.0, T_hi=280.0),
    }

    results["elapsed_total_s"] = round(time.time() - t0, 1)
    with open("work/PC-007114/data/mg2irh6_fixed_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone Mg2IrH6 FIXED in {results['elapsed_total_s']} s!", flush=True)


if __name__ == "__main__":
    main()
