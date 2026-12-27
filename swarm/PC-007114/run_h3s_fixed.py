#!/usr/bin/env python3
"""Fixed, symmetry-consistent, dense-q-converged H3S (195-200 GPa) dynamical Eliashberg suite.

Key features:
  1. Continuous 1/nu^2 asymptotic decay to V_inst above nu_max = 20 Ha (544 eV), eliminating
     sparse-IR bosonic tau = 0 ringing (eps_ir = 1e-10..1e-11).
  2. Wigner-Seitz 1st-BZ k-folding with exact single-step Bloch overlaps and converged
     plane-wave cutoff g2_ham = 18 (exact O_h symmetry to 0.000000 eV across all bands).
  3. Primary production cases run on a dense nk_q = 12 (1728 k-points, 72 IBZ q-points)
     mesh, backed by a full q-mesh convergence sequence nk_q = 6, 8, 10, 12, 14 (up to
     2744 k-points, 104 IBZ q-points) and a finer dielectric/band/energy/IR check
     (nk_q = 10, g2_eps = 6 [NG = 27], n_bands = 16, Ne = 136, wmax_ir = 25, eps_ir = 1e-11).
  4. Also records the legacy unfolded g2_ham = 12 two-step-overlap q-mesh sequence
     (nk_q = 6, 8, 10, 12, 14) for direct comparison with the original submission.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.interpolate import CubicSpline

from run_h3s import build_h3s_kernel_cached
from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    build_energy_grid,
    interp_2d_kernel,
    HA_TO_EV,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
KERNEL_CACHE_DIR = os.path.join(DATA_DIR, "h3s_kernels")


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


def run_modes(solver, modes, T_lo=40.0, T_hi=450.0, verbose=True):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        if verbose:
            print(
                f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} "
                f"(ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) "
                f"dSe={info.get('dSe',0):+.3f} it={info.get('n_norm_iter',0)} "
                f"err={info.get('norm_err',0):.1e} muF={info.get('mu_F_eV',0):+.2f}",
                flush=True,
            )
    return res


def _kernel_diag(k):
    ef_i = int(np.argmin(np.abs(k["e_src_eV"])))
    return {
        "mu": float(k["mu_stat"]),
        "W_ef_eV": float(k["W_ef_eV"]),
        "V_ef_eV": float(k["V_ee_Ha"][ef_i, ef_i] * HA_TO_EV),
        "W_544_eV": float(k["W_ee_Ha"][-1, ef_i, ef_i] * HA_TO_EV),
        "max_V_minus_W544_eV": float(np.max(np.abs(k["V_ee_Ha"] - k["W_ee_Ha"][-1])) * HA_TO_EV),
        "NF_both_eV": float(k["dos_ef_both_eV"]),
        "dos_coarse_ef_both_eV": float(k["dos_coarse_ef_both_eV"]) if "dos_coarse_ef_both_eV" in k else np.nan,
        "wpD_eV": float(k["wpD_eV"]),
        "n_elec_check": float(k["n_elec_check"]),
        "Nq_ibz": int(k["Nq_ibz"]) if "Nq_ibz" in k else -1,
        "NG": int(k["NG"]) if "NG" in k else -1,
    }


def _eval_case_job(job):
    name, kpath, ph_path, modes, T_lo, T_hi, bp_W_path, fine_grid = job
    k = np.load(kpath)
    ph = np.load(ph_path)
    if fine_grid:
        e_Ha, w_Ha = build_energy_grid(-26.0, 34.0, n_fine=48, n_coarse=88, ef_win_eV=1.0)
        wmax_ir, eps_ir = 25.0, 1e-11
    else:
        e_Ha, w_Ha = build_energy_grid(-26.0, 34.0, n_fine=36, n_coarse=64, ef_win_eV=1.0)
        wmax_ir, eps_ir = 20.0, 1e-10
    e_eV = e_Ha * HA_TO_EV
    N_spin = np.interp(e_eV, k["e_dos_eV"], k["dos_dense_spin_Ha"])
    N_F_Ha = float(np.interp(0.0, k["e_dos_eV"], k["dos_dense_spin_Ha"]))
    scale_ef = None
    if bp_W_path is not None:
        boz_W = np.load(bp_W_path)
        Wf, Vm, _, scale_ef = make_bp_anchored_tail_callable(
            k["nu_Ha"], k["W_ee_Ha"], k["V_ee_Ha"], k["e_src_eV"],
            boz_W["W_eV"] / HA_TO_EV, boz_W["e_eV"], e_eV,
        )
    else:
        Wf, Vm, _ = make_W_tail_callable(k["nu_Ha"], k["W_ee_Ha"], k["V_ee_Ha"], k["e_src_eV"], e_eV)
    solver = FullBandwidthEliashberg(
        e_Ha, w_Ha, N_spin, ph["w_meV"], ph["a2f"], Wf, Vm,
        N_F_Ha=N_F_Ha, wmax_ir=wmax_ir, eps_ir=eps_ir,
    )
    res = run_modes(solver, modes, T_lo=T_lo, T_hi=T_hi, verbose=False)
    return name, res, scale_ef


def main():
    t0 = time.time()
    n_workers = int(os.environ.get("N_WORKERS", "1"))
    os.makedirs(KERNEL_CACHE_DIR, exist_ok=True)
    anh_path = os.path.join(DATA_DIR, "H3S_200GPa_anh_a2f.npz")
    har_path = os.path.join(DATA_DIR, "H3S_200GPa_har_a2f.npz")
    boz_W_path = os.path.join(DATA_DIR, "bozier_H3S_200GPa_W.npz")
    boz_dos_path = os.path.join(DATA_DIR, "bozier_H3S_200GPa_dos_clean.npz")

    anh = np.load(anh_path)
    boz_W = np.load(boz_W_path)
    boz_dos = np.load(boz_dos_path)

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

    out = {
        "kernel_diag": {},
        "fix_note": (
            "Wigner-Seitz 1st-BZ folding (exact O_h symmetry) + exact single-step Bloch overlaps "
            "+ converged g2_ham=18 + continuous 1/nu^2 tail above nu_max=20 Ha + eps_ir=1e-10..1e-11; "
            "primary cases at nk_q=12 with full q-mesh convergence nk_q=6,8,10,12,14 plus legacy "
            "unfolded g2_ham=12 q-mesh cross-check."
        ),
    }

    # 1. Bozier static baseline check
    e_b, w_b = build_energy_grid(-15.0, 15.0, n_fine=30, n_coarse=50, ef_win_eV=1.0)
    N_b = np.interp(e_b * HA_TO_EV, boz_dos["e_eV"], boz_dos["dos"]) * HA_TO_EV
    W_b = interp_2d_kernel(boz_W["e_eV"], boz_W["W_eV"] / HA_TO_EV, e_b * HA_TO_EV)
    print("=== H3S 1. Bozier static baseline (anh) ===", flush=True)
    s_bp_wc = FullBandwidthEliashberg(
        e_b, w_b, N_b, anh["w_meV"], anh["a2f"],
        lambda nu: np.broadcast_to(W_b, (len(nu), len(e_b), len(e_b))).copy(),
        W_b, N_F_Ha=0.30 * HA_TO_EV, wmax_ir=7.0 / HA_TO_EV, eps_ir=1e-10,
    )
    out["bozier_static_check_anh"] = run_modes(
        s_bp_wc, [("mu*_0.10", "mu_star", "stat_no_chi", 0.10), ("mu*_0.16", "mu_star", "stat_no_chi", 0.16)],
        T_lo=80.0, T_hi=320.0,
    )
    s_bp_full = FullBandwidthEliashberg(
        e_b, w_b, N_b, anh["w_meV"], anh["a2f"],
        lambda nu: np.broadcast_to(W_b, (len(nu), len(e_b), len(e_b))).copy(),
        W_b, N_F_Ha=0.30 * HA_TO_EV, wmax_ir=2.0, eps_ir=1e-10,
    )
    out["bozier_static_check_anh"].update(
        run_modes(s_bp_full, [("stat_no_chi", "stat", "stat_no_chi", None), ("stat_w_chi", "stat", "stat_w_chi", None)], T_lo=80.0, T_hi=320.0)
    )

    # 2. Build/load all RPA kernels cleanly
    print(f"\n=== H3S 2. Build/load crystal RPA kernels (workers={n_workers}) ===", flush=True)
    kernel_specs = [
        # Primary WS-folded g2_ham=18 convergence sequence nk_q = 6, 8, 10, 12, 14
        ("ws18_ak4_q6",          "akashi4",  6, 18, 4, 12, True,  True,  False),
        ("ws18_ak4_q8",          "akashi4",  8, 18, 4, 12, True,  True,  False),
        ("ws18_ak4_q10",         "akashi4", 10, 18, 4, 12, True,  True,  False),
        ("ws18_ak4_q12",         "akashi4", 12, 18, 4, 12, True,  True,  False),
        ("ws18_ak4_q14",         "akashi4", 14, 18, 4, 12, True,  True,  False),
        # Fine dielectric/band check at dense nk_q=10 (g2_eps=6 => NG=27, n_bands=16)
        ("ws18_ak4_q10_g6_b16",  "akashi4", 10, 18, 6, 16, True,  True,  False),
        # Model/local-field variations at dense nk_q=12
        ("ws18_ak3_q12",         "akashi3", 12, 18, 4, 12, True,  True,  False),
        ("ws18_ak4_q12_nlf",     "akashi4", 12, 18, 4, 12, False, True,  False),
        # Legacy unfolded g2_ham=12 two-step overlap q-mesh cross-check (nk_q = 6, 8, 10, 12, 14)
        ("orig_ak4_q6",          "akashi4",  6, 12, 4, 12, True,  False, True),
        ("orig_ak4_q8",          "akashi4",  8, 12, 4, 12, True,  False, True),
        ("orig_ak4_q10",         "akashi4", 10, 12, 4, 12, True,  False, True),
        ("orig_ak4_q12",         "akashi4", 12, 12, 4, 12, True,  False, True),
        ("orig_ak4_q14",         "akashi4", 14, 12, 4, 12, True,  False, True),
    ]
    kpaths = {}
    for kname, mname, nk, g2h, g2e, nb, lf, fws, ts in kernel_specs:
        kp = os.path.join(KERNEL_CACHE_DIR, f"{kname}.npz")
        k = build_h3s_kernel_cached(
            kp, model_name=mname, nk_q=nk, g2_ham=g2h, g2_eps=g2e, n_bands=nb,
            smear_eV=0.8, include_local_fields=lf, fold_ws=fws, two_step_overlap=ts,
            n_workers=n_workers,
        )
        kpaths[kname] = kp
        diag = _kernel_diag(k)
        out["kernel_diag"][kname] = diag
        print(
            f"  [{kname:20s}] mu={diag['mu']:.4f} W0={diag['W_ef_eV']:.4f} V0={diag['V_ef_eV']:.4f} "
            f"dos0={diag['dos_coarse_ef_both_eV']:.3f} n_chk={diag['n_elec_check']:.4f} ({float(k['elapsed_s']):.1f}s)",
            flush=True,
        )

    # 3. Evaluate Eliashberg Tc for all cases (parallelized across cases!)
    jobs = [
        # Primary 6 physics cases at dense nk_q=12 (WS-folded g2_ham=18)
        ("akashi4_anh",            kpaths["ws18_ak4_q12"],        anh_path, modes_core, 40.0, 450.0, None,       False),
        ("akashi4_har",            kpaths["ws18_ak4_q12"],        har_path, modes_core, 60.0, 520.0, None,       False),
        ("bp_anchored_anh",        kpaths["ws18_ak4_q12"],        anh_path, modes_core, 40.0, 450.0, boz_W_path, False),
        ("bp_anchored_har",        kpaths["ws18_ak4_q12"],        har_path, modes_sub,  60.0, 520.0, boz_W_path, False),
        ("akashi3_anh",            kpaths["ws18_ak3_q12"],        anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("akashi4_nlf_anh",        kpaths["ws18_ak4_q12_nlf"],    anh_path, modes_sub,  40.0, 450.0, None,       False),
        # WS-folded q-mesh & cutoff convergence sequence (akashi4_anh)
        ("conv_q6",                kpaths["ws18_ak4_q6"],         anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("conv_q8",                kpaths["ws18_ak4_q8"],         anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("conv_q10",               kpaths["ws18_ak4_q10"],        anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("conv_q14",               kpaths["ws18_ak4_q14"],        anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("conv_q10_g6_b16_fine",   kpaths["ws18_ak4_q10_g6_b16"], anh_path, modes_sub,  40.0, 450.0, None,       True),
        # Legacy unfolded g2_ham=12 q-mesh cross-check sequence (nk_q = 6, 8, 10, 12, 14)
        ("orig_conv_q6",           kpaths["orig_ak4_q6"],         anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("orig_conv_q8",           kpaths["orig_ak4_q8"],         anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("orig_conv_q10",          kpaths["orig_ak4_q10"],        anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("orig_conv_q12",          kpaths["orig_ak4_q12"],        anh_path, modes_sub,  40.0, 450.0, None,       False),
        ("orig_conv_q14",          kpaths["orig_ak4_q14"],        anh_path, modes_sub,  40.0, 450.0, None,       False),
    ]

    print(f"\n=== H3S 3. Evaluate Eliashberg Tc ({len(jobs)} cases, workers={n_workers}) ===", flush=True)
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            results_list = list(ex.map(_eval_case_job, jobs))
    else:
        results_list = [_eval_case_job(j) for j in jobs]

    for name, res, scale_ef in results_list:
        out[name] = res
        if name == "bp_anchored_anh" and scale_ef is not None:
            out["kernel_diag"]["bp_anchor_scale_ef"] = scale_ef
        sn = res["stat_no_chi"]["Tc_K"]
        sw = res["stat_w_chi"]["Tc_K"]
        df = res["dyn_full"]["Tc_K"]
        dc = res["dyn_chi_sub"]["Tc_K"]
        print(
            f"  [{name:22s}] stat={sn:6.2f} stat_chi={sw:6.2f} "
            f"pair={res['dyn_pair']['Tc_K']:6.2f} pairZ={res['dyn_pair_Z']['Tc_K']:6.2f} "
            f"dyn_full={df:6.2f} ({100*(df-sn)/sn:+5.1f}%/{100*(df-sw)/sw:+5.1f}%) "
            f"dyn_chi_sub={dc:6.2f} ({100*(dc-sn)/sn:+5.1f}%)",
            flush=True,
        )

    out["elapsed_total_s"] = round(time.time() - t0, 1)
    out_path = os.path.join(DATA_DIR, "h3s_fixed_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone H3S FIXED in {out['elapsed_total_s']} s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
