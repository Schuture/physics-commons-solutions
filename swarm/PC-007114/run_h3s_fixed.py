#!/usr/bin/env python3
"""Fixed H3S (195-200 GPa) full-bandwidth dynamical Eliashberg suite.

Fixes the high-frequency flat clamp in run_h3s.py make_W_spline_callable by enforcing
the exact continuous 1/nu^2 asymptotic decay to V_inst above nu_max=20 Ha (544 eV),
preventing sparse-IR bosonic tau=0 ringing. Reuses cached RPA kernels in data/.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
import numpy as np
from scipy.interpolate import CubicSpline

from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    build_energy_grid,
    interp_2d_kernel,
    HA_TO_EV,
)


def make_W_tail_callable(nu_grid_Ha, W_src_Ha, V_src_Ha, e_src_eV, e_dst_eV, nu0=0.08):
    W_dst = interp_2d_kernel(e_src_eV, W_src_Ha, e_dst_eV)
    V_dst = interp_2d_kernel(e_src_eV, V_src_Ha, e_dst_eV)
    cs = CubicSpline(np.log1p(nu_grid_Ha / nu0), W_dst, axis=0, bc_type="natural")
    nu_max = float(nu_grid_Ha[-1])
    W_last = W_dst[-1]

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        out = cs(np.log1p(np.minimum(nu_Ha, nu_max) / nu0))
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_dst[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = V_dst[None] + (W_last - V_dst)[None] * (nu_max / nu_Ha[hi, None, None]) ** 2
        return out

    return W_func, V_dst, W_dst[0]


def make_bp_anchored_tail_callable(nu_grid_Ha, W_ak_Ha, V_ak_Ha, e_ak_eV,
                                   W_bp_Ha, e_bp_eV, e_dst_eV, nu0=0.08):
    W_ak_dst = interp_2d_kernel(e_ak_eV, W_ak_Ha, e_dst_eV)
    V_ak_dst = interp_2d_kernel(e_ak_eV, V_ak_Ha, e_dst_eV)
    ef_i = int(np.argmin(np.abs(e_dst_eV)))
    W_bp_dst = interp_2d_kernel(e_bp_eV, W_bp_Ha, e_dst_eV)
    scale_ef = W_bp_dst[ef_i, ef_i] / max(W_ak_dst[0, ef_i, ef_i], 1e-6)
    in_bp = (e_dst_eV >= e_bp_eV[0]) & (e_dst_eV <= e_bp_eV[-1])
    W0_anch = np.where(np.outer(in_bp, in_bp), W_bp_dst, scale_ef * W_ak_dst[0])
    W0_anch = 0.5 * (W0_anch + W0_anch.T)
    ratio = W_ak_dst / np.maximum(W_ak_dst[0][None], 1e-6)
    W_dst = ratio * W0_anch[None]
    V_dst = (V_ak_dst / np.maximum(W_ak_dst[0], 1e-6)) * W0_anch
    V_dst = 0.5 * (V_dst + V_dst.T)

    cs = CubicSpline(np.log1p(nu_grid_Ha / nu0), W_dst, axis=0, bc_type="natural")
    nu_max = float(nu_grid_Ha[-1])
    W_last = W_dst[-1]

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        out = cs(np.log1p(np.minimum(nu_Ha, nu_max) / nu0))
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_dst[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = V_dst[None] + (W_last - V_dst)[None] * (nu_max / nu_Ha[hi, None, None]) ** 2
        return out

    return W_func, V_dst, W0_anch, float(scale_ef)


def run_modes(solver, modes, T_lo=40.0, T_hi=450.0):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        print(f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} (ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) dSe={info.get('dSe',0):+.3f} it={info.get('n_norm_iter',0)} err={info.get('norm_err',0):.1e} muF={info.get('mu_F_eV',0):+.2f}", flush=True)
    return res


def main():
    t0 = time.time()
    anh = np.load("work/PC-007114/data/H3S_200GPa_anh_a2f.npz")
    har = np.load("work/PC-007114/data/H3S_200GPa_har_a2f.npz")
    boz_W = np.load("work/PC-007114/data/bozier_H3S_200GPa_W.npz")
    boz_dos = np.load("work/PC-007114/data/bozier_H3S_200GPa_dos_clean.npz")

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

    out = {"kernel_diag": {}, "fix_note": "Continuous 1/nu^2 tail to V_inst above nu_max=20 Ha + eps_ir=1e-10"}

    # 1. Bozier static baseline (same as before)
    e_b, w_b = build_energy_grid(-15.0, 15.0, n_fine=30, n_coarse=50, ef_win_eV=1.0)
    N_b = np.interp(e_b * HA_TO_EV, boz_dos["e_eV"], boz_dos["dos"]) * HA_TO_EV
    W_b = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_b * HA_TO_EV)
    print("=== H3S 1. Bozier static baseline (anh) ===", flush=True)
    s_bp_wc = FullBandwidthEliashberg(e_b, w_b, N_b, anh["w_meV"], anh["a2f"],
                                      lambda nu: np.broadcast_to(W_b, (len(nu), len(e_b), len(e_b))).copy(),
                                      W_b, N_F_Ha=0.30 * HA_TO_EV, wmax_ir=7.0 / HA_TO_EV, eps_ir=1e-10)
    out["bozier_static_check_anh"] = run_modes(s_bp_wc, [("mu*_0.10", "mu_star", "stat_no_chi", 0.10), ("mu*_0.16", "mu_star", "stat_no_chi", 0.16)], T_lo=80.0, T_hi=320.0)
    s_bp_full = FullBandwidthEliashberg(e_b, w_b, N_b, anh["w_meV"], anh["a2f"],
                                        lambda nu: np.broadcast_to(W_b, (len(nu), len(e_b), len(e_b))).copy(),
                                        W_b, N_F_Ha=0.30 * HA_TO_EV, wmax_ir=2.0, eps_ir=1e-10)
    out["bozier_static_check_anh"].update(run_modes(s_bp_full, [("stat_no_chi", "stat", "stat_no_chi", None), ("stat_w_chi", "stat", "stat_w_chi", None)], T_lo=80.0, T_hi=320.0))

    # Load primary kernel
    k4 = np.load("work/PC-007114/data/h3s_ak4_q8_g4_b12_sm08.npz")
    ef_i = int(np.argmin(np.abs(k4["e_src_eV"])))
    out["kernel_diag"]["ak4_q8_sm08"] = {
        "mu": float(k4["mu_stat"]), "W_ef_eV": float(k4["W_ef_eV"]),
        "V_ef_eV": float(k4["V_ee_Ha"][ef_i, ef_i] * HA_TO_EV),
        "W_544_eV": float(k4["W_ee_Ha"][-1, ef_i, ef_i] * HA_TO_EV),
        "max_V_minus_W544_eV": float(np.max(np.abs(k4["V_ee_Ha"] - k4["W_ee_Ha"][-1])) * HA_TO_EV),
        "NF_both_eV": float(k4["dos_ef_both_eV"]), "wpD_eV": float(k4["wpD_eV"]),
    }

    e_Ha, w_Ha = build_energy_grid(-26.0, 34.0, n_fine=36, n_coarse=64, ef_win_eV=1.0)
    e_eV = e_Ha * HA_TO_EV
    N_spin = np.interp(e_eV, k4["e_dos_eV"], k4["dos_dense_spin_Ha"])
    N_F_Ha = float(np.interp(0.0, k4["e_dos_eV"], k4["dos_dense_spin_Ha"]))
    Wf4, V4, _ = make_W_tail_callable(k4["nu_Ha"], k4["W_ee_Ha"], k4["V_ee_Ha"], k4["e_src_eV"], e_eV)

    print("\n=== H3S 2. akashi4_anh (1/nu^2 tail, eps=1e-10) ===", flush=True)
    out["akashi4_anh"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"], Wf4, V4, N_F_Ha=N_F_Ha, wmax_ir=20.0, eps_ir=1e-10), modes_core)
    print("\n=== H3S 3. akashi4_har (1/nu^2 tail, eps=1e-10) ===", flush=True)
    out["akashi4_har"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, har["w_meV"], har["a2f"], Wf4, V4, N_F_Ha=N_F_Ha, wmax_ir=20.0, eps_ir=1e-10), modes_core, T_lo=60.0, T_hi=520.0)

    print("\n=== H3S 4. bp_anchored_anh & har (1/nu^2 tail, eps=1e-10) ===", flush=True)
    Wf_bp, V_bp, _, sc_bp = make_bp_anchored_tail_callable(k4["nu_Ha"], k4["W_ee_Ha"], k4["V_ee_Ha"], k4["e_src_eV"], boz_W["W_eV"] / HA_TO_EV, boz_W["e_eV"], e_eV)
    out["kernel_diag"]["bp_anchor_scale_ef"] = sc_bp
    out["bp_anchored_anh"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"], Wf_bp, V_bp, N_F_Ha=N_F_Ha, wmax_ir=20.0, eps_ir=1e-10), modes_core)
    out["bp_anchored_har"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, har["w_meV"], har["a2f"], Wf_bp, V_bp, N_F_Ha=N_F_Ha, wmax_ir=20.0, eps_ir=1e-10), modes_sub, T_lo=60.0, T_hi=520.0)

    print("\n=== H3S 5. akashi3_anh & akashi4_nlf_anh ===", flush=True)
    k3 = np.load("work/PC-007114/data/h3s_ak3_q8_g4_b12_sm08.npz")
    N3 = np.interp(e_eV, k3["e_dos_eV"], k3["dos_dense_spin_Ha"])
    Wf3, V3, _ = make_W_tail_callable(k3["nu_Ha"], k3["W_ee_Ha"], k3["V_ee_Ha"], k3["e_src_eV"], e_eV)
    out["kernel_diag"]["ak3_q8_sm08"] = {"mu": float(k3["mu_stat"]), "W_ef_eV": float(k3["W_ef_eV"]), "wpD_eV": float(k3["wpD_eV"])}
    out["akashi3_anh"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N3, anh["w_meV"], anh["a2f"], Wf3, V3, N_F_Ha=float(np.interp(0.0, k3["e_dos_eV"], k3["dos_dense_spin_Ha"])), wmax_ir=20.0, eps_ir=1e-10), modes_sub)

    kn = np.load("work/PC-007114/data/h3s_ak4_q8_nlf_b12_sm08.npz")
    Wfn, Vn, _ = make_W_tail_callable(kn["nu_Ha"], kn["W_ee_Ha"], kn["V_ee_Ha"], kn["e_src_eV"], e_eV)
    out["kernel_diag"]["ak4_q8_nlf_sm08"] = {"mu": float(kn["mu_stat"]), "W_ef_eV": float(kn["W_ef_eV"])}
    out["akashi4_nlf_anh"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"], Wfn, Vn, N_F_Ha=N_F_Ha, wmax_ir=20.0, eps_ir=1e-10), modes_sub)

    print("\n=== H3S 6. Convergence: q6 vs q8_g6_b16_fine (wmax=25, eps=1e-11) ===", flush=True)
    k6 = np.load("work/PC-007114/data/h3s_ak4_q6_g4_b12_sm08.npz")
    Wf6, V6, _ = make_W_tail_callable(k6["nu_Ha"], k6["W_ee_Ha"], k6["V_ee_Ha"], k6["e_src_eV"], e_eV)
    out["kernel_diag"]["ak4_q6_sm08"] = {"mu": float(k6["mu_stat"]), "W_ef_eV": float(k6["W_ef_eV"])}
    out["conv_q6"] = run_modes(FullBandwidthEliashberg(e_Ha, w_Ha, N_spin, anh["w_meV"], anh["a2f"], Wf6, V6, N_F_Ha=N_F_Ha, wmax_ir=20.0, eps_ir=1e-10), modes_sub)

    kf = np.load("work/PC-007114/data/h3s_ak4_q8_g6_b16_sm08.npz")
    ef_g, wf_g = build_energy_grid(-26.0, 34.0, n_fine=48, n_coarse=88, ef_win_eV=1.0)
    Nf_g = np.interp(ef_g * HA_TO_EV, kf["e_dos_eV"], kf["dos_dense_spin_Ha"])
    Wff, Vf, _ = make_W_tail_callable(kf["nu_Ha"], kf["W_ee_Ha"], kf["V_ee_Ha"], kf["e_src_eV"], ef_g * HA_TO_EV)
    out["kernel_diag"]["ak4_q8_g6_b16_sm08"] = {"mu": float(kf["mu_stat"]), "W_ef_eV": float(kf["W_ef_eV"])}
    out["conv_q8_g6_b16_fine"] = run_modes(FullBandwidthEliashberg(ef_g, wf_g, Nf_g, anh["w_meV"], anh["a2f"], Wff, Vf, N_F_Ha=float(np.interp(0.0, kf["e_dos_eV"], kf["dos_dense_spin_Ha"])), wmax_ir=25.0, eps_ir=1e-11), modes_sub)

    out["elapsed_total_s"] = round(time.time() - t0, 1)
    with open("work/PC-007114/data/h3s_fixed_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone H3S FIXED in {out['elapsed_total_s']} s!", flush=True)


if __name__ == "__main__":
    main()
