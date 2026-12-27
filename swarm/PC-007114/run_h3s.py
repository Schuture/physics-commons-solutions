#!/usr/bin/env python3
"""Full-bandwidth variable-DOS dynamical Eliashberg suite for cubic Im-3m H3S (195-200 GPa).

Electronic/Coulomb inputs:
  - Akashi (2026) arXiv:2601.10016 DFT-extracted 4-parameter plane-wave model (akashi4)
    at a = 5.6367 bohr (P = 195 GPa), plus nonempirical 3-parameter model (akashi3).
  - Full crystal dynamical RPA chi0_{G,G'}(q, i*nu) with local fields (NG=19, 27) and
    exact q->0 Drude/Lindhard head integrated with angular-averaged Gaussian smearing.
  - Cross-checked and anchored against Bozier & Pickard (2026) arXiv:2610.12563 static
    DFT+RPA W(e,e',0) (mu=0.295, W(0,0)=0.985 eV, NF=0.60 st/eV/cell both spins).
Phonon inputs:
  - Errea et al. (2015) arXiv:1502.02832 digitized vector PDF alpha2F(w) at 200 GPa
    (SSCHA anharmonic: lam=1.865, wlog=85.5 meV; harmonic: lam=2.664, wlog=88.4 meV).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
import numpy as np
from scipy.interpolate import CubicSpline

from h3s_model_rpa import H3SPlaneWaveModel, HA_TO_EV
from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    build_energy_grid,
    interp_2d_kernel,
    HA_TO_K,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def make_W_spline_callable(nu_grid_Ha, W_src_Ha, e_src_eV, e_dst_eV, scale_factor=1.0, V_override=None):
    W_dst = interp_2d_kernel(e_src_eV, W_src_Ha, e_dst_eV) * scale_factor
    nu0 = 0.08  # ~2.2 eV
    x_src = np.log1p(nu_grid_Ha / nu0)
    cs = CubicSpline(x_src, W_dst, axis=0, bc_type="natural")
    nu_max = nu_grid_Ha[-1]
    W_last = W_dst[-1] if V_override is None else V_override

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        x = np.log1p(np.minimum(nu_Ha, nu_max) / nu0)
        out = cs(x)
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_dst[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = W_last[None, :, :]
        return out

    return W_func, W_dst[0]


def make_bp_anchored_dyn_callable(nu_grid_Ha, W_ak_Ha, V_ak_Ha, e_ak_eV,
                                  W_bp_Ha, e_bp_eV, e_dst_eV, use_uniform_ratio=False):
    """Anchor Bozier & Pickard exact static DFT+RPA W(e,e',0) to akashi4 dynamical ratio."""
    W_ak_dst = interp_2d_kernel(e_ak_eV, W_ak_Ha, e_dst_eV)
    V_ak_dst = interp_2d_kernel(e_ak_eV, V_ak_Ha, e_dst_eV)
    # Outside [-15, 15] eV, smoothly extend W_bp using scaled W_ak (keeping continuity at +-15 eV!)
    ef_i = int(np.argmin(np.abs(e_dst_eV)))
    W_bp_dst = interp_2d_kernel(e_bp_eV, W_bp_Ha, e_dst_eV)
    scale_ef = W_bp_dst[ef_i, ef_i] / max(W_ak_dst[0, ef_i, ef_i], 1e-6)
    in_bp = (e_dst_eV >= e_bp_eV[0]) & (e_dst_eV <= e_bp_eV[-1])
    mask_2d = np.outer(in_bp, in_bp)
    W0_anch = np.where(mask_2d, W_bp_dst, scale_ef * W_ak_dst[0])
    W0_anch = 0.5 * (W0_anch + W0_anch.T)

    if use_uniform_ratio:
        r_nu = W_ak_dst[:, ef_i, ef_i] / max(W_ak_dst[0, ef_i, ef_i], 1e-12)
        W_dst = r_nu[:, None, None] * W0_anch[None, :, :]
        V_dst = (V_ak_dst[ef_i, ef_i] / max(W_ak_dst[0, ef_i, ef_i], 1e-12)) * W0_anch
    else:
        ratio = W_ak_dst / np.maximum(W_ak_dst[0][None, :, :], 1e-6)
        W_dst = ratio * W0_anch[None, :, :]
        V_dst = (V_ak_dst / np.maximum(W_ak_dst[0], 1e-6)) * W0_anch
    V_dst = 0.5 * (V_dst + V_dst.T)

    nu0 = 0.08
    x_src = np.log1p(nu_grid_Ha / nu0)
    cs = CubicSpline(x_src, W_dst, axis=0, bc_type="natural")
    nu_max = nu_grid_Ha[-1]

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        x = np.log1p(np.minimum(nu_Ha, nu_max) / nu0)
        out = cs(x)
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_dst[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = V_dst[None, :, :]
        return out

    return W_func, V_dst, W0_anch, scale_ef


def build_h3s_kernel_cached(cache_path, model_name="akashi4", nk_q=8, g2_ham=18, g2_eps=4,
                            n_bands=12, smear_eV=0.8, include_local_fields=True,
                            e_min=-26.0, e_max=34.0, n_e_src=61, n_nu=22,
                            fold_ws=True, two_step_overlap=False, n_workers=1):
    if cache_path and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return {k: d[k] for k in d.files}
    m = H3SPlaneWaveModel(model=model_name, g2_ham=g2_ham, g2_eps=g2_eps, n_bands=n_bands, fold_ws=fold_ws)
    e_src = np.linspace(e_min, e_max, n_e_src)
    # Up to 20 Ha = 544 eV so W(nu_max) == V_bare to ~0.01-0.2 eV
    nu_Ha = np.concatenate([[0.0], np.geomspace(0.01, 20.0, n_nu - 1)])
    res = m.compute_W_isoenergy(
        nu_Ha, e_src, nk_q=nk_q, smear_eV=smear_eV,
        include_local_fields=include_local_fields,
        two_step_overlap=two_step_overlap, n_workers=n_workers,
    )
    e_dos = np.linspace(e_min, e_max, 601)
    dos_dense_Ha = m.compute_dos_grid(e_dos, nk_dos=32, smear_eV=0.06)
    out = {
        "e_src_eV": e_src,
        "nu_Ha": nu_Ha,
        "W_ee_Ha": res["W_ee_Ha"],
        "V_ee_Ha": res["V_ee_Ha"],
        "e_dos_eV": e_dos,
        "dos_dense_spin_Ha": dos_dense_Ha,
        "dos_ef_both_eV": np.array(res["dos_ef_both_eV"]),
        "dos_coarse_ef_both_eV": np.array(res["dos_coarse_ef_both_eV"]),
        "wpD_eV": np.array(res["wpD_eV"]),
        "mu_stat": np.array(res["mu_stat"]),
        "W_ef_eV": np.array(res["W_ef_eV"]),
        "V_ef_eV": np.array(res["V_ef_eV"]),
        "n_elec_check": np.array(res["n_elec_check"]),
        "Nq_ibz": np.array(res["Nq_ibz"]),
        "NG": np.array(res["NG"]),
        "ef_Ha": np.array(res["ef_Ha"]),
        "elapsed_s": np.array(res["elapsed_s"]),
    }
    if cache_path:
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        np.savez_compressed(cache_path, **out)
    return out


def run_modes(solver, modes, T_lo=40.0, T_hi=420.0):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        print(f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} (ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) dSe={info.get('dSe',0):+.3f} muF={info.get('mu_F_eV',0):+.3f} eV", flush=True)
    return res


def main():
    t_start = time.time()
    os.makedirs(DATA_DIR, exist_ok=True)
    anh = np.load(os.path.join(DATA_DIR, "H3S_200GPa_anh_a2f.npz"))
    har = np.load(os.path.join(DATA_DIR, "H3S_200GPa_har_a2f.npz"))
    boz_W = np.load(os.path.join(DATA_DIR, "bozier_H3S_200GPa_W.npz"))
    boz_dos = np.load(os.path.join(DATA_DIR, "bozier_H3S_200GPa_dos_clean.npz"))

    modes_core = [
        ("ph_only",     "ph_only", "ph",          None),
        ("stat_no_chi", "stat",    "stat_no_chi", None),
        ("stat_w_chi",  "stat",    "stat_w_chi",  None),
        ("dyn_pair",    "dyn",     "ph",          None),
        ("dyn_pair_Z",  "dyn",     "dyn_Z",       None),
        ("dyn_G0W0",    "dyn",     "dyn_G0W0",    None),
        ("dyn_full",    "dyn",     "dyn_full",    None),
        ("dyn_chi_sub", "dyn",     "dyn_chi_sub", None),
        ("dyn_chi_qp",  "dyn",     "dyn_chi_qp",  None),
    ]
    modes_sub = [m for m in modes_core if m[0] in ("stat_no_chi", "stat_w_chi", "dyn_pair", "dyn_pair_Z", "dyn_full", "dyn_chi_sub")]

    all_results = {"kernel_diag": {}}

    # 1. Static Bozier & Pickard (2026) reproduction check (with their exact omega_c = 7.0 eV!)
    print("=== 1. Reproduce Bozier & Pickard (2026) static H3S (200 GPa, w_c = 7 eV, [-15, 15] eV) ===", flush=True)
    e_b, w_b = build_energy_grid(-15.0, 15.0, n_fine=30, n_coarse=50, ef_win_eV=1.0)
    N_b = np.interp(e_b * HA_TO_EV, boz_dos["e_eV"], boz_dos["dos"]) * HA_TO_EV
    W_b = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_b * HA_TO_EV)
    # Note: for mu* = 0.10, 0.16 at omega_c = 7.0 eV, use wmax_ir = 7 eV = 0.257 Ha!
    # Check constant-DOS vs vDOS static W:
    s_bp_wc = FullBandwidthEliashberg(e_b, w_b, N_b, anh["w_meV"], anh["a2f"],
                                      lambda nu: np.broadcast_to(W_b, (len(nu), len(e_b), len(e_b))).copy(),
                                      W_b, N_F_Ha=0.30 * HA_TO_EV, wmax_ir=7.0 / HA_TO_EV, eps_ir=1e-9)
    print("  [w_c=7 eV, Bozier DOS, anharmonic]: (Bozier: mu*0.1=208.5, mu*0.16=187.5, statW=157.5 K)", flush=True)
    all_results["bozier_static_check_anh"] = run_modes(s_bp_wc, [
        ("mu*_0.10", "mu_star", "stat_no_chi", 0.10),
        ("mu*_0.16", "mu_star", "stat_no_chi", 0.16),
    ], T_lo=80.0, T_hi=320.0)
    # Full [-15, 15] eV static W
    s_bp_full = FullBandwidthEliashberg(e_b, w_b, N_b, anh["w_meV"], anh["a2f"],
                                        lambda nu: np.broadcast_to(W_b, (len(nu), len(e_b), len(e_b))).copy(),
                                        W_b, N_F_Ha=0.30 * HA_TO_EV, wmax_ir=2.0, eps_ir=1e-9)
    all_results["bozier_static_check_anh"].update(run_modes(s_bp_full, [
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi", "stat", "stat_w_chi", None),
    ], T_lo=80.0, T_hi=320.0))

    # 2. Primary crystal dynamical RPA kernel: akashi4, nk_q=8, g2_eps=4, n_bands=12, smear_eV=0.8
    print("\n=== 2. Build/load H3S akashi4 dynamical RPA kernel (nk_q=8, g2_eps=4, n_bands=12, sm=0.8) ===", flush=True)
    k4 = build_h3s_kernel_cached(os.path.join(DATA_DIR, "h3s_ak4_q8_g4_b12_sm08.npz"),
                                 model_name="akashi4", nk_q=8, g2_ham=12, g2_eps=4, n_bands=12,
                                 smear_eV=0.8, include_local_fields=True, n_e_src=61, n_nu=22)
    ef_i = int(np.argmin(np.abs(k4["e_src_eV"])))
    max_asym = float(np.max(np.abs(k4["V_ee_Ha"] - k4["W_ee_Ha"][-1])) * HA_TO_EV)
    print(f"  ak4 q8 sm0.8: mu={float(k4['mu_stat']):.4f} W(0)={float(k4['W_ef_eV']):.4f} V={float(k4['V_ee_Ha'][ef_i,ef_i]*HA_TO_EV):.3f} W(544)={float(k4['W_ee_Ha'][-1,ef_i,ef_i]*HA_TO_EV):.3f} max|V-W(544)|={max_asym:.3f} eV, NF={float(k4['dos_ef_both_eV']):.4f}, wpD={float(k4['wpD_eV']):.2f} eV, t={float(k4['elapsed_s']):.1f}s", flush=True)
    all_results["kernel_diag"]["ak4_q8_sm08"] = {
        "mu": float(k4["mu_stat"]), "W_ef_eV": float(k4["W_ef_eV"]),
        "V_ef_eV": float(k4["V_ee_Ha"][ef_i, ef_i] * HA_TO_EV),
        "W_544_eV": float(k4["W_ee_Ha"][-1, ef_i, ef_i] * HA_TO_EV),
        "max_V_minus_W544_eV": max_asym,
        "NF_both_eV": float(k4["dos_ef_both_eV"]),
        "wpD_eV": float(k4["wpD_eV"]),
    }

    e_Ha, w_Ha = build_energy_grid(-26.0, 34.0, n_fine=36, n_coarse=64, ef_win_eV=1.0)
    e_eV = e_Ha * HA_TO_EV
    N_spin = np.interp(e_eV, k4["e_dos_eV"], k4["dos_dense_spin_Ha"])
    N_F_Ha = float(np.interp(0.0, k4["e_dos_eV"], k4["dos_dense_spin_Ha"]))
    W_func_4, _ = make_W_spline_callable(k4["nu_Ha"], k4["W_ee_Ha"], k4["e_src_eV"], e_eV)
    V_mat_4 = interp_2d_kernel(k4["e_src_eV"], k4["V_ee_Ha"], e_eV)

    print("\n=== 3. H3S akashi4 (raw crystal RPA, anharmonic a2F, 200 GPa) ===", flush=True)
    s_anh = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"],
                                    W_func_4, V_mat_4, N_F_Ha=N_F_Ha, n_elec_spin=None,
                                    wmax_ir=20.0, eps_ir=1e-9)
    all_results["akashi4_anh"] = run_modes(s_anh, modes_core, T_lo=40.0, T_hi=450.0)

    print("\n=== 4. H3S akashi4 (raw crystal RPA, harmonic a2F, 200 GPa) ===", flush=True)
    s_har = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, har["w_meV"], har["a2f"],
                                    W_func_4, V_mat_4, N_F_Ha=N_F_Ha, n_elec_spin=None,
                                    wmax_ir=20.0, eps_ir=1e-9)
    all_results["akashi4_har"] = run_modes(s_har, modes_core, T_lo=60.0, T_hi=520.0)

    # 5. Bozier & Pickard anchored static W(e,e',0) * akashi4 dynamical ratio! (Both anharmonic & harmonic)
    print("\n=== 5. H3S Bozier-anchored W_BP(0) * R_akashi4(e,e',i*nu) (anharmonic) ===", flush=True)
    W_fn_bp, V_bp, W0_bp, sc_bp = make_bp_anchored_dyn_callable(
        k4["nu_Ha"], k4["W_ee_Ha"], k4["V_ee_Ha"], k4["e_src_eV"],
        boz_W["W_eV"] / HA_TO_EV, boz_W["e_eV"], e_eV, use_uniform_ratio=False)
    print(f"  scale factor at EF: {sc_bp:.3f} (anchored mu={N_F_Ha * W0_bp[len(e_eV)//2, len(e_eV)//2]:.3f})", flush=True)
    s_bp_dyn_anh = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"],
                                           W_fn_bp, V_bp, N_F_Ha=N_F_Ha, n_elec_spin=None,
                                           wmax_ir=20.0, eps_ir=1e-9)
    all_results["bp_anchored_anh"] = run_modes(s_bp_dyn_anh, modes_core, T_lo=40.0, T_hi=450.0)
    all_results["kernel_diag"]["bp_anchor_scale_ef"] = float(sc_bp)

    print("\n=== 6. H3S Bozier-anchored W_BP(0) * R_akashi4(e,e',i*nu) (harmonic) ===", flush=True)
    s_bp_dyn_har = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, har["w_meV"], har["a2f"],
                                           W_fn_bp, V_bp, N_F_Ha=N_F_Ha, n_elec_spin=None,
                                           wmax_ir=20.0, eps_ir=1e-9)
    all_results["bp_anchored_har"] = run_modes(s_bp_dyn_har, modes_sub, T_lo=60.0, T_hi=520.0)

    # Uniform-ratio check (R_fs(i*nu) * W_BP(0))
    print("\n=== 7. Sensitivity: Bozier-anchored with uniform FS ratio R_ak4(EF,EF,i*nu) (anh) ===", flush=True)
    W_fn_bpu, V_bpu, _, _ = make_bp_anchored_dyn_callable(
        k4["nu_Ha"], k4["W_ee_Ha"], k4["V_ee_Ha"], k4["e_src_eV"],
        boz_W["W_eV"] / HA_TO_EV, boz_W["e_eV"], e_eV, use_uniform_ratio=True)
    s_bpu = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"],
                                    W_fn_bpu, V_bpu, N_F_Ha=N_F_Ha, n_elec_spin=None,
                                    wmax_ir=20.0, eps_ir=1e-9)
    all_results["bp_anchored_uniform_anh"] = run_modes(s_bpu, modes_sub, T_lo=40.0, T_hi=450.0)

    # 8. Sensitivity: akashi3 (nonempirical 3-param model)
    print("\n=== 8. Sensitivity: nonempirical 3-parameter model (akashi3, q8, sm0.8, anh) ===", flush=True)
    k3 = build_h3s_kernel_cached(os.path.join(DATA_DIR, "h3s_ak3_q8_g4_b12_sm08.npz"),
                                 model_name="akashi3", nk_q=8, g2_ham=12, g2_eps=4, n_bands=12,
                                 smear_eV=0.8, include_local_fields=True, n_e_src=61, n_nu=22)
    N3 = np.interp(e_eV, k3["e_dos_eV"], k3["dos_dense_spin_Ha"])
    W3, _ = make_W_spline_callable(k3["nu_Ha"], k3["W_ee_Ha"], k3["e_src_eV"], e_eV)
    V3 = interp_2d_kernel(k3["e_src_eV"], k3["V_ee_Ha"], e_eV)
    print(f"  ak3 q8 sm0.8: mu={float(k3['mu_stat']):.4f} W(0)={float(k3['W_ef_eV']):.4f} eV wpD={float(k3['wpD_eV']):.2f} eV", flush=True)
    s_3 = FullBandwidthEliashberg(e_Ha, w_Ha, N3, anh["w_meV"], anh["a2f"],
                                  W3, V3, N_F_Ha=float(np.interp(0.0, k3["e_dos_eV"], k3["dos_dense_spin_Ha"])),
                                  n_elec_spin=None, wmax_ir=20.0, eps_ir=1e-9)
    all_results["akashi3_anh"] = run_modes(s_3, modes_sub, T_lo=40.0, T_hi=450.0)
    all_results["kernel_diag"]["ak3_q8_sm08"] = {"mu": float(k3["mu_stat"]), "W_ef_eV": float(k3["W_ef_eV"]), "wpD_eV": float(k3["wpD_eV"])}

    # 9. Sensitivity: without local fields (NG=1)
    print("\n=== 9. Sensitivity: akashi4 WITHOUT local fields (NG=1, q8, sm0.8, anh) ===", flush=True)
    knlf = build_h3s_kernel_cached(os.path.join(DATA_DIR, "h3s_ak4_q8_nlf_b12_sm08.npz"),
                                   model_name="akashi4", nk_q=8, g2_ham=12, g2_eps=4, n_bands=12,
                                   smear_eV=0.8, include_local_fields=False, n_e_src=61, n_nu=22)
    Wnlf, _ = make_W_spline_callable(knlf["nu_Ha"], knlf["W_ee_Ha"], knlf["e_src_eV"], e_eV)
    Vnlf = interp_2d_kernel(knlf["e_src_eV"], knlf["V_ee_Ha"], e_eV)
    print(f"  ak4 nlf: mu={float(knlf['mu_stat']):.4f} W(0)={float(knlf['W_ef_eV']):.4f} eV", flush=True)
    s_nlf = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"],
                                    Wnlf, Vnlf, N_F_Ha=N_F_Ha, n_elec_spin=None,
                                    wmax_ir=20.0, eps_ir=1e-9)
    all_results["akashi4_nlf_anh"] = run_modes(s_nlf, modes_sub, T_lo=40.0, T_hi=450.0)

    # 10. Convergence table: q6 vs q8 vs (q8, g2_eps=6, n_bands=16, finer energy grid & IR)!
    print("\n=== 10. Convergence: q6_g4_b12 vs q8_g4_b12 vs q8_g6_b16_fine ===", flush=True)
    k4_q6 = build_h3s_kernel_cached(os.path.join(DATA_DIR, "h3s_ak4_q6_g4_b12_sm08.npz"),
                                    model_name="akashi4", nk_q=6, g2_ham=12, g2_eps=4, n_bands=12,
                                    smear_eV=0.8, include_local_fields=True, n_e_src=61, n_nu=22)
    W6, _ = make_W_spline_callable(k4_q6["nu_Ha"], k4_q6["W_ee_Ha"], k4_q6["e_src_eV"], e_eV)
    V6 = interp_2d_kernel(k4_q6["e_src_eV"], k4_q6["V_ee_Ha"], e_eV)
    s_q6 = FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"],
                                   W6, V6, N_F_Ha=N_F_Ha, n_elec_spin=None, wmax_ir=20.0, eps_ir=1e-9)
    print(f"  [q6_g4_b12_sm08] mu={float(k4_q6['mu_stat']):.4f} W(0)={float(k4_q6['W_ef_eV']):.4f} eV", flush=True)
    all_results["conv_q6"] = run_modes(s_q6, modes_sub, T_lo=40.0, T_hi=450.0)

    k4_f = build_h3s_kernel_cached(os.path.join(DATA_DIR, "h3s_ak4_q8_g6_b16_sm08.npz"),
                                   model_name="akashi4", nk_q=8, g2_ham=12, g2_eps=6, n_bands=16,
                                   smear_eV=0.8, include_local_fields=True, n_e_src=61, n_nu=22)
    ef_g, wf_g = build_energy_grid(-26.0, 34.0, n_fine=48, n_coarse=88, ef_win_eV=1.0)
    Nf_g = np.interp(ef_g * HA_TO_EV, k4_f["e_dos_eV"], k4_f["dos_dense_spin_Ha"])
    Wf, _ = make_W_spline_callable(k4_f["nu_Ha"], k4_f["W_ee_Ha"], k4_f["e_src_eV"], ef_g * HA_TO_EV)
    Vf = interp_2d_kernel(k4_f["e_src_eV"], k4_f["V_ee_Ha"], ef_g * HA_TO_EV)
    print(f"  [q8_g6_b16_sm08_fineE] mu={float(k4_f['mu_stat']):.4f} W(0)={float(k4_f['W_ef_eV']):.4f} eV", flush=True)
    s_f = FullBandwidthEliashberg(ef_g, wf_g, Nf_g, anh["w_meV"], anh["a2f"],
                                  Wf, Vf, N_F_Ha=float(np.interp(0.0, k4_f["e_dos_eV"], k4_f["dos_dense_spin_Ha"])),
                                  n_elec_spin=None, wmax_ir=25.0, eps_ir=1e-10)
    all_results["conv_q8_g6_b16_fine"] = run_modes(s_f, modes_sub, T_lo=40.0, T_hi=450.0)
    all_results["kernel_diag"]["ak4_q6_sm08"] = {"mu": float(k4_q6["mu_stat"]), "W_ef_eV": float(k4_q6["W_ef_eV"])}
    all_results["kernel_diag"]["ak4_q8_g6_b16_sm08"] = {"mu": float(k4_f["mu_stat"]), "W_ef_eV": float(k4_f["W_ef_eV"])}

    all_results["elapsed_total_s"] = round(time.time() - t_start, 1)
    with open(os.path.join(DATA_DIR, "h3s_results.json"), "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\nDone H3S in {all_results['elapsed_total_s']} s!", flush=True)


if __name__ == "__main__":
    main()
