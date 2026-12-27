#!/usr/bin/env python3
"""Run full-bandwidth variable-DOS dynamical Eliashberg calculations for cubic Fm-3m Mg2IrH6 (0 GPa).

Uses:
  - Static W(e, e', 0) extracted from Bozier & Pickard (2026) arXiv:2610.12563
  - Sharp DOS N(e) extracted from Sanna et al. (2024) arXiv:2310.06804 spliced with Bozier [6, 15] eV
    (plus sensitivity check with raw Bozier DOS!)
  - Harmonic & SSCHA anharmonic a2F(w) from Sanna et al. (2024) vector PDF
  - Three DFT-anchored dynamical screening models (two_comp_rpa, eff_ueg, two_pole_gpp)
    spanning the physical parameter space of (eps_inf, m_b, q_mode, local_field, w_pc).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq

from mg2irh6_model_rpa import build_mg2irh6_dyn_kernel, HA_TO_EV
from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    build_energy_grid,
    interp_2d_kernel,
    HA_TO_K,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def make_spliced_dos(e_dst_eV, sanna, boz, restore_t2g=True):
    """Splice sharp Sanna DOS on [-13, 6] eV with Bozier high-energy tail on [6, 15] eV (both spins).
    Optionally restore missing clipped t2g spike (~0.65 e-) near -4.6 eV so integral[-13,0] = 19.
    Note: boz is used ONLY above +5.5 eV where Sanna's published DOS plot ends; boz is NOT used
    near E_F because the digitized figure in arXiv:2610.12563 has ~0.3 eV vertex spacing there.
    """
    dos_s = np.interp(e_dst_eV, sanna["e_eV"], sanna["dos_both"], left=0.0, right=0.0)
    dos_b = np.interp(e_dst_eV, boz["e_eV"], boz["dos"], left=0.0, right=0.0)
    out = np.where(e_dst_eV <= 5.8, dos_s, dos_b)
    # Smooth blend in [5.5, 6.0]
    bl = (e_dst_eV > 5.5) & (e_dst_eV < 6.0)
    t = (e_dst_eV[bl] - 5.5) / 0.5
    out[bl] = (1.0 - t) * dos_s[bl] + t * dos_b[bl]
    # Keep exact gap [-4.05, -1.15] eV zero!
    out[(e_dst_eV > -4.05) & (e_dst_eV < -1.15)] = 0.0
    if restore_t2g:
        # Check exact electron count below EF
        m = e_dst_eV <= 0.0
        n_now = np.trapezoid(out[m], e_dst_eV[m])
        miss = 19.0 - n_now
        if miss > 0:
            bump = np.exp(-0.5 * ((e_dst_eV + 4.6) / 0.25) ** 2)
            bump /= np.trapezoid(bump, e_dst_eV)
            out += miss * bump
    return 0.5 * out * HA_TO_EV  # states/Ha/spin/cell


def make_broadened_19e_dos_eV(e_ref_eV, sanna, boz, sig_eV=0.0, restore_t2g=True):
    """Peak-resolved 19-electron DOS in states/eV/spin on uniform fine grid e_ref_eV.
    Applies Gaussian broadening sig_eV to conduction+upper bands (e >= -1.15 eV), keeps the
    band gap (-4.05, -1.15) eV strictly zero, and shifts E_F so occupied electron count is
    exactly 19.00000 e-/cell.
    """
    de = float(e_ref_eV[1] - e_ref_eV[0])
    out = 2.0 * make_spliced_dos(e_ref_eV, sanna, boz, restore_t2g=restore_t2g) / HA_TO_EV
    if sig_eV > 0.0:
        mc = e_ref_eV >= -1.15
        out[mc] = gaussian_filter1d(out[mc], sig_eV / de, mode="nearest")
        out[(e_ref_eV > -4.05) & (e_ref_eV < -1.15)] = 0.0
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (out[:-1] + out[1:]) * de)])
        e_fermi = float(np.interp(19.0, cum, e_ref_eV))
        out = np.interp(e_ref_eV + e_fermi, e_ref_eV, out, left=0.0, right=0.0)
        out[(e_ref_eV > -4.05 - e_fermi) & (e_ref_eV < -1.15 - e_fermi)] = 0.0
    return 0.5 * out  # states/eV/spin


def make_bozier_nf_dos_eV(e_ref_eV, sanna, boz, target_nf_spin=1.675):
    """Construct a peak-resolved, 19-electron Mg2IrH6 DOS matching Bozier & Pickard's
    N_F = 1.675 states/eV/spin (3.35 states/eV/cell, inferred from mu=0.633, W(0,0)=0.378 eV)
    by tuning mild conduction-band Gaussian broadening sig_eV while maintaining occ = 19.000 e-.
    Returns (dos_spin_eV, sig_eV_found).
    """
    def resid(sig):
        d = make_broadened_19e_dos_eV(e_ref_eV, sanna, boz, sig_eV=sig, restore_t2g=True)
        return float(np.interp(0.0, e_ref_eV, d)) - target_nf_spin

    sig_opt = float(brentq(resid, 0.005, 0.20, xtol=1e-6))
    return make_broadened_19e_dos_eV(e_ref_eV, sanna, boz, sig_eV=sig_opt, restore_t2g=True), sig_opt


def make_W_func_mg(e_dst_eV, W_stat_Ha, m_b, eps_inf, model="two_comp_rpa",
                   include_local_field=False, q_mode="energy_dep", w_pc_eV=None, smear_q_eV=0.5):
    nu_grid = np.concatenate([[0.0], np.geomspace(0.002, 6.0, 26)])
    W_nu, V_bare, info = build_mg2irh6_dyn_kernel(
        e_dst_eV, W_stat_Ha, nu_grid,
        m_b=m_b, eps_inf=eps_inf, e_gap_eV=3.1,
        model=model, include_local_field=include_local_field,
        w_pc_eV=w_pc_eV, q_mode=q_mode, smear_q_eV=smear_q_eV,
    )
    nu0 = 0.02
    x_src = np.log1p(nu_grid / nu0)
    cs = CubicSpline(x_src, W_nu, axis=0, bc_type="natural")
    nu_max = nu_grid[-1]
    W_last = W_nu[-1]

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        out = cs(np.log1p(np.minimum(nu_Ha, nu_max) / nu0))
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_nu[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = W_last[None, :, :]
        return out

    return W_func, V_bare, info


def run_modes(solver, modes, T_lo=15.0, T_hi=280.0):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        print(f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} (ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) dSe={info.get('dSe',0):+.3f} it={info.get('n_norm_iter',0)} err={info.get('norm_err',0):.1e} muF={info.get('mu_F_eV',0):+.2f}", flush=True)
    return res


def main():
    t0 = time.time()
    har = np.load(os.path.join(DATA_DIR, "Mg2IrH6_har_a2f.npz"))
    anh = np.load(os.path.join(DATA_DIR, "Mg2IrH6_anh_a2f.npz"))
    boz_W = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_W.npz"))
    boz_dos = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_dos_clean.npz"))
    sanna_dos = np.load(os.path.join(DATA_DIR, "sanna_Mg2IrH6_dos.npz"))

    # Energy grid resolving sharp E_F peak in [-0.5, +0.5] eV and full [-12.5, +15.0] eV
    e_Ha, w_Ha = build_energy_grid(-12.5, 15.0, n_fine=48, n_coarse=60, ef_win_eV=0.6)
    e_eV = e_Ha * HA_TO_EV
    N_sanna_Ha = make_spliced_dos(e_eV, sanna_dos, boz_dos, restore_t2g=True)
    N_boz_Ha = np.interp(e_eV, boz_dos["e_eV"], boz_dos["dos"]) * 0.5 * HA_TO_EV
    # Also construct exact gap mask on W_stat (zero inside [-4.05, -1.15] eV)
    W_stat_Ha = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_eV)
    # Check W_stat(0,0)
    ef_i = int(np.argmin(np.abs(e_eV)))
    N_F_boz = 1.675 * HA_TO_EV  # Bozier mu=0.633 / W(0,0)=0.378 eV = 1.675 st/eV/spin
    N_F_sanna = float(np.interp(0.0, e_eV, N_sanna_Ha))
    print(f"Mg2IrH6 grid: Ne={len(e_eV)}, W_stat(0,0)={W_stat_Ha[ef_i, ef_i]*HA_TO_EV:.4f} eV, N_F(sanna)={N_F_sanna/HA_TO_EV:.3f} st/eV/spin, N_F(boz_mu_ref)={N_F_boz/HA_TO_EV:.3f}", flush=True)

    # 1. Verify published static baselines!
    print("\n=== 1. Mg2IrH6 static baseline reproduction (Bozier DOS & Sanna DOS) ===", flush=True)
    # Constant-DOS check (Dolui 2024: 160 K at mu*=0.16; Bozier cDOS: 161.5 K)
    e_c, w_c = build_energy_grid(-2.0, 2.0, n_fine=40, n_coarse=40, ef_win_eV=0.5)
    N_const = np.full_like(e_c, N_F_boz)
    s_cdos = FullBandwidthEliashberg(e_c, w_c, N_const, har["w_meV"], har["a2f"],
                                     lambda nu: np.full((len(nu), len(e_c), len(e_c)), 0.16 / N_F_boz),
                                     np.full((len(e_c), len(e_c)), 0.16 / N_F_boz),
                                     N_F_Ha=N_F_boz, wmax_ir=2.0, eps_ir=1e-9)
    tc_cdos, _ = s_cdos.find_tc("mu_star", "stat_no_chi", mu_star_val=0.16, T_lo=50.0, T_hi=220.0, tol_K=0.1)
    print(f"  cDOS mu*=0.16 (w_c=2 eV): Tc = {tc_cdos:.2f} K (Dolui=160, Bozier=161.5)", flush=True)

    # vDOS Bozier DOS check (Bozier vDOS mu*=0.16: 121.5 K, vDOS static W: 83.0 K)
    s_boz_stat = FullBandwidthEliashberg(e_Ha, w_Ha, N_boz_Ha, har["w_meV"], har["a2f"],
                                         lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
                                         W_stat_Ha, N_F_Ha=float(np.interp(0.0, e_eV, N_boz_Ha)),
                                         wmax_ir=2.0, eps_ir=1e-9)
    results = {"static_baseline": {"cDOS_mu016_Tc_K": round(tc_cdos, 2)}}
    results["static_baseline"]["boz_DOS"] = run_modes(s_boz_stat, [
        ("ph_only", "ph_only", "ph", None),
        ("mu*_0.16", "mu_star", "stat_no_chi", 0.16),
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi", "stat", "stat_w_chi", None),
    ], T_lo=20.0, T_hi=220.0)

    # vDOS Sanna sharp DOS static check
    s_san_stat = FullBandwidthEliashberg(e_Ha, w_Ha, N_sanna_Ha, har["w_meV"], har["a2f"],
                                         lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
                                         W_stat_Ha, N_F_Ha=N_F_sanna, wmax_ir=2.0, eps_ir=1e-9)
    results["static_baseline"]["sanna_DOS"] = run_modes(s_san_stat, [
        ("ph_only", "ph_only", "ph", None),
        ("mu*_0.16", "mu_star", "stat_no_chi", 0.16),
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi", "stat", "stat_w_chi", None),
    ], T_lo=20.0, T_hi=220.0)

    # 2. Systematic sweep across DFT-anchored dynamical models (Sanna sharp DOS + harmonic a2F)
    modes_dyn = [
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi",  "stat", "stat_w_chi",  None),
        ("dyn_pair",    "dyn",  "ph",          None),
        ("dyn_pair_Z",  "dyn",  "dyn_Z",       None),
        ("dyn_G0W0",    "dyn",  "dyn_G0W0",    None),
        ("dyn_full",    "dyn",  "dyn_full",    None),
        ("dyn_chi_sub", "dyn",  "dyn_chi_sub", None),
        ("dyn_chi_qp",  "dyn",  "dyn_chi_qp",  None),
    ]

    sweep_configs = [
        # Model A: two_comp_rpa (vary eps_inf and m_b)
        ("A_mb2.5_eps3",   "two_comp_rpa", 2.5,  3.0, False, "energy_dep", None, 0.5, "har", "sanna"),
        ("A_mb2.5_eps5",   "two_comp_rpa", 2.5,  5.0, False, "energy_dep", None, 0.5, "har", "sanna"),
        ("A_mb2.5_eps8",   "two_comp_rpa", 2.5,  8.0, False, "energy_dep", None, 0.5, "har", "sanna"),
        ("A_mb2.5_eps5_LF","two_comp_rpa", 2.5,  5.0, True,  "energy_dep", None, 0.5, "har", "sanna"),
        ("A_mb2.5_eps5_boz","two_comp_rpa",2.5,  5.0, False, "energy_dep", None, 0.5, "har", "boz"),
        ("A_mb2.5_eps5_anh","two_comp_rpa",2.5,  5.0, False, "energy_dep", None, 0.5, "anh", "sanna"),
        # Model B: single-component effective-mass UEG in background eps_inf (fixed high-freq eps_inf!)
        ("B_mb2.5_eps5",   "eff_ueg",      2.5,  5.0, False, "energy_dep", None, 0.5, "har", "sanna"),
        # Model C: two-pole GPP (explicit carrier plasmon energy w_pc_eV!)
        ("C_wpc0.8",       "two_pole_gpp", 2.5,  5.0, False, "energy_dep", 0.8,  0.5, "har", "sanna"),
        ("C_wpc1.5",       "two_pole_gpp", 2.5,  5.0, False, "energy_dep", 1.5,  0.5, "har", "sanna"),
        ("C_wpc2.5",       "two_pole_gpp", 2.5,  5.0, False, "energy_dep", 2.5,  0.5, "har", "sanna"),
        ("C_wpc4.0",       "two_pole_gpp", 2.5,  5.0, False, "energy_dep", 4.0,  0.5, "har", "sanna"),
    ]

    results["sweep"] = {}
    print("\n=== 2. Mg2IrH6 dynamical Coulomb model sweep ===", flush=True)
    for cname, mod, mb, eps_i, lf, qm, wpc, smq, ph_t, dos_t in sweep_configs:
        N_use = N_sanna_Ha if dos_t == "sanna" else N_boz_Ha
        NF_use = N_F_sanna if dos_t == "sanna" else float(np.interp(0.0, e_eV, N_boz_Ha))
        ph_dat = har if ph_t == "har" else anh
        W_func, V_bare, info = make_W_func_mg(e_eV, W_stat_Ha, mb, eps_i, model=mod,
                                              include_local_field=lf, q_mode=qm, w_pc_eV=wpc, smear_q_eV=smq)
        print(f"\n  [{cname}] model={mod} m_b={mb} eps_inf={eps_i} r_s*={info['rs_eff']:.2f} w_pc_scr={info['wp_c_screened_eV']:.2f} eV V/W0={info['v_over_w0']:.2f}", flush=True)
        wmax_use = 6.0 if mod != "two_pole_gpp" else 6.0
        s = FullBandwidthEliashberg(e_Ha, w_Ha, N_use, ph_dat["w_meV"], ph_dat["a2f"],
                                    W_func, V_bare, N_F_Ha=NF_use,
                                    wmax_ir=wmax_use, eps_ir=1e-9)
        m_run = modes_dyn if cname in ("A_mb2.5_eps5", "B_mb2.5_eps5", "C_wpc1.5") else [m for m in modes_dyn if m[0] in ("stat_no_chi", "stat_w_chi", "dyn_pair", "dyn_pair_Z", "dyn_full", "dyn_chi_sub")]
        r = run_modes(s, m_run, T_lo=10.0, T_hi=300.0)
        results["sweep"][cname] = {"info": info, "ph": ph_t, "dos": dos_t, "modes": r}

    # 3. Convergence test for Mg2IrH6 (finer energy grid + higher wmax_ir + tighter IR eps!)
    print("\n=== 3. Convergence test (A_mb2.5_eps5, finer grid & IR) ===", flush=True)
    e_f, w_f = build_energy_grid(-12.5, 15.0, n_fine=64, n_coarse=84, ef_win_eV=0.6)
    N_f = make_spliced_dos(e_f * HA_TO_EV, sanna_dos, boz_dos, restore_t2g=True)
    W_sf = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_f * HA_TO_EV)
    Wf_f, Vf_f, _ = make_W_func_mg(e_f * HA_TO_EV, W_sf, 2.5, 5.0, model="two_comp_rpa", q_mode="energy_dep")
    sf = FullBandwidthEliashberg(e_f, w_f, N_f, har["w_meV"], har["a2f"],
                                 Wf_f, Vf_f, N_F_Ha=float(np.interp(0.0, e_f * HA_TO_EV, N_f)),
                                 wmax_ir=8.0, eps_ir=1e-10)
    results["convergence_fine"] = run_modes(sf, [m for m in modes_dyn if m[0] in ("stat_no_chi", "stat_w_chi", "dyn_pair", "dyn_pair_Z", "dyn_full", "dyn_chi_sub")], T_lo=10.0, T_hi=300.0)

    results["elapsed_total_s"] = round(time.time() - t0, 1)
    with open(os.path.join(DATA_DIR, "mg2irh6_results.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone Mg2IrH6 in {results['elapsed_total_s']} s!", flush=True)


if __name__ == "__main__":
    main()
