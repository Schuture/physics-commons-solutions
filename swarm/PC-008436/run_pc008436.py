"""Reproducible, parallelized (3 processes, single-threaded BLAS/Numba) numerical suite for PC-008436.

Experiments:
  Exp 1: 1D Rice-Mele gap-preserving loop (IS strictly broken at endpoints, CW + pulses + shift vector).
  Exp 2: 2D Haldane gap-preserving, I-never-restored loops in BOTH C=-1 (C3-symmetric!) and C=0 (detour).
  Exp 3: 2D Kane-Mele (lambda_R=0, exact Qian et al. arXiv:2106.14263 params):
         3a. FHS spin-Chern / Z2 verification + exact inversion operator check.
         3b. Gap-preserving, T-preserving, I-never-restored loops in Z2=1 & Z2=0 (CW, ellip, pulses, CEP=pi).
         3c. True topological band inversion NP->TP phase shifts (CW, fixed lam_v, Qian 160fs pulse).
         3d. Fixed-Hamiltonian drive-strength E0 and ellipticity eps scans (showing pi jumps & arc coverage).
  Exp 4: Convergence (nk, steps/cyc, T1/T2 independence, RK4 vs Rodrigues midpoint integrator)
         + centrosymmetric Haldane (delta=gamma=0) band inversion check.

Saves compact output to results_data.json in this folder.
"""

from concurrent.futures import ProcessPoolExecutor
import json
import os
import sys
import time
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
if OUT_DIR not in sys.path:
    sys.path.insert(0, OUT_DIR)

from hhg_solver import (
    AU_TIME_FS,
    HaldaneParams,
    RiceMeleParams,
    haldane_bz_grid,
    haldane_d_and_grad,
    haldane_gap_and_chern,
    haldane_shift_vector_y,
    harmonic_coeffs_cw,
    harmonic_coeffs_pulse,
    make_cw_vector_potential,
    make_gaussian_pulse_A,
    mv_per_cm_to_au,
    rice_mele_d_and_grad,
    rice_mele_gap_stats,
    rice_mele_shift_vector,
    simulate_1d_ricemele,
    simulate_2d_haldane,
    simulate_2d_kanemele,
    simulate_cw_steady_state,
    wavelength_um_to_omega_au,
    wrap_pi,
)

MAX_WORKERS = int(os.environ.get("PC008436_WORKERS", "3"))


def _init_process():
    os.environ["NUMBA_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"


def phase_diff_table(E_a, E_b, max_show=15):
    rows = []
    for idx in range(min(max_show, len(E_a))):
        n = idx + 1
        amp_a = float(np.abs(E_a[idx]))
        amp_b = float(np.abs(E_b[idx]))
        phi_a = float(np.angle(E_a[idx]))
        phi_b = float(np.angle(E_b[idx]))
        dphi = float(wrap_pi(phi_b - phi_a))
        expected = 0.0 if (n % 2 == 1) else np.pi
        err = float(abs(wrap_pi(dphi - expected)))
        rows.append({
            "n": n, "amp_a": amp_a, "amp_b": amp_b,
            "phi_a": phi_a, "phi_b": phi_b, "dphi": dphi,
            "expected_inv_shift": expected, "err_from_inv_shift": err,
        })
    return rows


def max_err_above_rel(tbl, rel=1e-8):
    mx_amp = max((r["amp_a"] for r in tbl), default=0.0)
    vals = [r["err_from_inv_shift"] for r in tbl if r["amp_a"] > rel * mx_amp]
    return float(max(vals)) if vals else float("nan")


def verify_inversion_operator_2d(p_plus: HaldaneParams, p_minus: HaldaneParams, nk: int = 41):
    kx, ky, _, _, _, _ = haldane_bz_grid(nk, p_plus.a0)
    dp, gxp, gyp = haldane_d_and_grad(-kx, -ky, p_plus)
    dm, gxm, gym = haldane_d_and_grad(kx, ky, p_minus)
    rx = np.array([1.0, -1.0, -1.0])
    return {
        "err_H": float(np.max(np.abs(dp * rx - dm))),
        "err_vx": float(np.max(np.abs(-gxp * rx - gxm))),
        "err_vy": float(np.max(np.abs(-gyp * rx - gym))),
    }


def _run_haldane_cw_task(args):
    p_dict, E0, omega, eps, pol_angle, nk, T1, T2, spc, nw = args
    p = HaldaneParams(**p_dict)
    A_fn = make_cw_vector_potential(E0, omega, eps=eps, pol_angle=pol_angle)
    t_c, (jx, jy) = simulate_cw_steady_state(
        lambda tg: simulate_2d_haldane(p, A_fn, tg, nk=nk, T1=T1, T2=T2),
        omega, steps_per_cycle=spc, n_warmup=nw,
    )
    _, _, Ex = harmonic_coeffs_cw(t_c, jx, omega, max_n=15)
    _, _, Ey = harmonic_coeffs_cw(t_c, jy, omega, max_n=15)
    return Ex, Ey


def _run_km_cw_task(args):
    t, t_a, lv, gm, lso, a0, E0, omega, eps, pol_angle, nk, T1, T2, spc, nw = args
    A_fn = make_cw_vector_potential(E0, omega, eps=eps, pol_angle=pol_angle)
    t_c, (jx, jy) = simulate_cw_steady_state(
        lambda tg: simulate_2d_kanemele(t, t_a, lv, gm, lso, a0, A_fn, tg, nk=nk, T1=T1, T2=T2),
        omega, steps_per_cycle=spc, n_warmup=nw,
    )
    _, _, Ex = harmonic_coeffs_cw(t_c, jx, omega, max_n=21)
    _, _, Ey = harmonic_coeffs_cw(t_c, jy, omega, max_n=21)
    return Ex, Ey


def exp1_rice_mele():
    print("=== Exp 1: 1D Rice-Mele gap-preserving loop ===", flush=True)
    t0, R = 1.0, 0.4
    omega, E0 = 0.35, 0.45
    T = 2.0 * np.pi / omega
    T1, T2 = T, 0.5 * T
    thetas = np.linspace(-0.25 * np.pi, 1.25 * np.pi, 25)
    gap_min_all = 1e9
    loop_trace = []
    E_endpoints = {}
    A_cw = make_cw_vector_potential(E0, omega, eps=0.0, pol_angle=0.0)
    for idx, th in enumerate(thetas):
        p = RiceMeleParams(t1=t0 + R * np.sin(th), t2=t0, m=R * np.cos(th))
        gmin, _ = rice_mele_gap_stats(p)
        gap_min_all = min(gap_min_all, gmin)
        t_c, j_c = simulate_cw_steady_state(
            lambda tg, pp=p: simulate_1d_ricemele(pp, A_cw, tg, nk=400, T1=T1, T2=T2),
            omega, steps_per_cycle=400, n_warmup=24,
        )
        _, _, E_n = harmonic_coeffs_cw(t_c, j_c, omega, max_n=15)
        if idx == 0:
            E_endpoints[0] = E_n
        elif idx == len(thetas) - 1:
            E_endpoints[1] = E_n
        loop_trace.append({
            "theta": float(th), "t1": float(p.t1), "m": float(p.m), "eg_min": gmin,
            "amp_1": float(np.abs(E_n[0])), "amp_2": float(np.abs(E_n[1])),
            "amp_3": float(np.abs(E_n[2])), "amp_4": float(np.abs(E_n[3])),
            "phi2_m_phi1": float(wrap_pi(np.angle(E_n[1]) - np.angle(E_n[0]))),
            "phi4_m_phi3": float(wrap_pi(np.angle(E_n[3]) - np.angle(E_n[2]))),
            "phi6_m_phi5": float(wrap_pi(np.angle(E_n[5]) - np.angle(E_n[4]))),
        })

    p_end0 = RiceMeleParams(t0 - R / np.sqrt(2.0), t0, +R / np.sqrt(2.0))
    p_end1 = RiceMeleParams(t0 - R / np.sqrt(2.0), t0, -R / np.sqrt(2.0))
    k = np.linspace(-np.pi, np.pi, 501, endpoint=False)
    dp, _ = rice_mele_d_and_grad(-k, p_end0)
    dm, _ = rice_mele_d_and_grad(k, p_end1)
    err_H = float(np.max(np.abs(dp * np.array([1.0, -1.0, -1.0]) - dm)))
    cw_tbl = phase_diff_table(E_endpoints[0], E_endpoints[1], max_show=12)
    max_cw_err = max_err_above_rel(cw_tbl, 1e-8)

    ks = np.linspace(-np.pi, np.pi, 400, endpoint=False)
    Rp, dcvp = rice_mele_shift_vector(ks, p_end0)
    Rm, _ = rice_mele_shift_vector(-ks, p_end1)
    mask = dcvp > 1e-2
    shift_err = float(np.max(np.abs(Rp[mask] + Rm[mask])))
    shift_max = float(np.max(np.abs(Rp[mask])))

    pulse_res = {}
    for n_fwhm in [6, 12, 24]:
        fwhm = n_fwhm * T
        t_half = 3.0 * fwhm
        tg = np.linspace(-t_half, t_half, int(round(2.0 * t_half / (T / 200))) + 1)
        A_p = make_gaussian_pulse_A(E0, omega, fwhm, 0.0)
        jp = simulate_1d_ricemele(p_end0, A_p, tg, nk=300, T1=np.inf, T2=T2)
        jm = simulate_1d_ricemele(p_end1, A_p, tg, nk=300, T1=np.inf, T2=T2)
        _, _, Ep = harmonic_coeffs_pulse(tg, jp, omega, 0.0, 12)
        _, _, Em = harmonic_coeffs_pulse(tg, jm, omega, 0.0, 12)
        tbl = phase_diff_table(Ep, Em, 10)
        mx = max_err_above_rel(tbl, 1e-6)
        pulse_res[f"fwhm_{n_fwhm}cyc"] = {"max_err": mx, "pulse_res_2pi_over_N": float(2*np.pi/n_fwhm), "table": tbl}

    fwhm = 6.0 * T
    tg = np.linspace(-3.0 * fwhm, 3.0 * fwhm, int(round(6.0 * fwhm / (T / 200))) + 1)
    jp0 = simulate_1d_ricemele(p_end0, make_gaussian_pulse_A(E0, omega, fwhm, cep=0.0), tg, nk=300, T1=np.inf, T2=T2)
    jmpi = simulate_1d_ricemele(p_end1, make_gaussian_pulse_A(E0, omega, fwhm, cep=np.pi), tg, nk=300, T1=np.inf, T2=T2)
    cep_err = float(np.max(np.abs(jp0 + jmpi)))
    print(f"  gap_min={gap_min_all:.6f}, max_cw_err={max_cw_err:.2e}, shift_err={shift_err:.2e}, cep_err={cep_err:.2e}", flush=True)
    return {
        "params": {"t0": t0, "R": R, "t1_end": p_end0.t1, "m_end": p_end0.m, "omega": omega, "E0": E0, "T1_over_T": 1.0, "T2_over_T": 0.5},
        "gap_min_all": gap_min_all, "analytic_gap_bound": 2.0 * R,
        "err_H_inversion": err_H, "shift_vector_reversal_err": shift_err, "shift_vector_max_abs": shift_max,
        "cw_endpoints": cw_tbl, "max_cw_err": max_cw_err,
        "finite_pulse_cep_pi_err": cep_err, "pulse_tests": pulse_res, "loop_trace": loop_trace,
    }


def exp2_haldane(pool):
    print("\n=== Exp 2: 2D Haldane gap-preserving, I-never-restored loops ===", flush=True)
    t1, t2 = 1.0, 0.15
    crit = 3.0 * np.sqrt(3.0) * t2
    omega, E0 = 0.35, 0.40
    T = 2.0 * np.pi / omega
    T1, T2 = T, 0.5 * T
    n_warm = 22  # exp(-22) = 2.8e-10
    R, Rp = 0.30, 0.20
    thetas = np.linspace(0.0, np.pi, 13)

    infos = []
    tasks_trace = []
    for idx, th in enumerate(thetas):
        p = HaldaneParams(t1, t1, R * np.cos(th), Rp * np.sin(th), t2, 0.5 * np.pi, 1.0)
        infos.append(haldane_gap_and_chern(p, nk=48))
        nk_use = 64 if idx in (0, len(thetas) - 1) else 48
        spc_use = 320 if idx in (0, len(thetas) - 1) else 240
        tasks_trace.append((p.__dict__, E0, omega, 0.0, 0.5 * np.pi, nk_use, T1, T2, spc_use, n_warm))

    p_top0 = HaldaneParams(t1, t1, +R, 0.0, t2, 0.5 * np.pi, 1.0)
    p_top1 = HaldaneParams(t1, t1, -R, 0.0, t2, 0.5 * np.pi, 1.0)
    d0, R_triv = 1.2, 0.25
    p_tr0 = HaldaneParams(t1, t1, +d0, 0.0, t2, 0.5 * np.pi, 1.0)
    p_tr1 = HaldaneParams(t1, t1, -d0, 0.0, t2, 0.5 * np.pi, 1.0)

    extra_tasks = [
        (p_top0.__dict__, E0, omega, 0.3, 0.5 * np.pi, 64, T1, T2, 320, n_warm),
        (p_top1.__dict__, E0, omega, 0.3, 0.5 * np.pi, 64, T1, T2, 320, n_warm),
        (p_tr0.__dict__, E0, omega, 0.0, 0.5 * np.pi, 64, T1, T2, 320, n_warm),
        (p_tr1.__dict__, E0, omega, 0.0, 0.5 * np.pi, 64, T1, T2, 320, n_warm),
    ]
    all_res = list(pool.map(_run_haldane_cw_task, tasks_trace + extra_tasks))
    trace_res = all_res[:len(thetas)]
    E_el0_x, E_el0_y = all_res[len(thetas)]
    E_el1_x, E_el1_y = all_res[len(thetas) + 1]
    Etx0, Ety0 = all_res[len(thetas) + 2]
    Etx1, Ety1 = all_res[len(thetas) + 3]

    top_trace = []
    for idx, (th, info, (Ex, Ey)) in enumerate(zip(thetas, infos, trace_res)):
        top_trace.append({
            "theta": float(th), "delta": float(R * np.cos(th)), "gamma": float(Rp * np.sin(th)),
            "eg_direct_min": info["eg_direct_min"], "eg_indirect": info["eg_indirect"],
            "chern_fhs": info["chern_fhs"], "chern_int": info["chern_int"],
            "amp_y1": float(np.abs(Ey[0])), "amp_y2": float(np.abs(Ey[1])),
            "amp_y3": float(np.abs(Ey[2])), "amp_y4": float(np.abs(Ey[3])),
            "amp_x2": float(np.abs(Ex[1])), "amp_x3": float(np.abs(Ex[2])),
            "phiy2_m_phiy1": float(wrap_pi(np.angle(Ey[1]) - np.angle(Ey[0]))),
            "phiy4_m_phiy3": float(wrap_pi(np.angle(Ey[3]) - np.angle(Ey[2]))),
            "phix2_m_phix1": float(wrap_pi(np.angle(Ex[1]) - np.angle(Ex[0]))),
        })

    top_y_tbl = phase_diff_table(trace_res[0][1], trace_res[-1][1], 12)
    top_x_tbl = phase_diff_table(trace_res[0][0], trace_res[-1][0], 12)
    top_el_tbl = phase_diff_table(E_el0_y, E_el1_y, 12)
    inv_top = verify_inversion_operator_2d(p_top0, p_top1)

    kx_s = np.linspace(-np.pi, np.pi, 32, endpoint=False)
    KX, KY = np.meshgrid(kx_s, kx_s, indexing='ij')
    Rp_h, dcvp_h = haldane_shift_vector_y(KX, KY, p_top0)
    Rm_h, _ = haldane_shift_vector_y(-KX, -KY, p_top1)
    mask = dcvp_h > 1e-2
    shift_err_h = float(np.max(np.abs(Rp_h[mask] + Rm_h[mask])))

    # Finite Gaussian pulses on 2A endpoints (T1=inf, T2=T/2)
    p2a_pulses = {}
    for n_fwhm in [6, 12]:
        fwhm = n_fwhm * T
        tg = np.linspace(-3.0 * fwhm, 3.0 * fwhm, int(round(6.0 * fwhm / (T / 200))) + 1)
        Ap = make_gaussian_pulse_A(E0, omega, fwhm, 0.0, pol_angle=0.5 * np.pi)
        _, jyp = simulate_2d_haldane(p_top0, Ap, tg, nk=48, T1=np.inf, T2=T2)
        _, jym = simulate_2d_haldane(p_top1, Ap, tg, nk=48, T1=np.inf, T2=T2)
        _, _, Ep = harmonic_coeffs_pulse(tg, jyp, omega, 0.0, 12)
        _, _, Em = harmonic_coeffs_pulse(tg, jym, omega, 0.0, 12)
        tbl = phase_diff_table(Ep, Em, 10)
        p2a_pulses[f"fwhm_{n_fwhm}cyc"] = {"max_err": max_err_above_rel(tbl, 1e-6), "pulse_res_2pi_over_N": float(2*np.pi/n_fwhm), "table": tbl}

    # Trivial C=0 detour path gap & Chern check
    triv_min_gap, triv_min_indirect = 1e9, 1e9
    triv_chern_vals, triv_samples = [], []
    for s in np.linspace(0.0, 3.0, 31):
        if s <= 1.0:
            ta, dl, gm = 1.0 + 3.0 * s, d0, 0.0
        elif s <= 2.0:
            u = s - 1.0
            ta, dl, gm = 4.0, d0 * np.cos(np.pi * u), R_triv * np.sin(np.pi * u)
        else:
            u = s - 2.0
            ta, dl, gm = 4.0 - 3.0 * u, -d0, 0.0
        info = haldane_gap_and_chern(HaldaneParams(t1, ta, dl, gm, t2, 0.5 * np.pi, 1.0), nk=48)
        triv_min_gap = min(triv_min_gap, info["eg_direct_min"])
        triv_min_indirect = min(triv_min_indirect, info["eg_indirect"])
        triv_chern_vals.append(info["chern_int"])
        if round(s * 10) % 5 == 0:
            triv_samples.append({"s": float(s), "t_a": float(ta), "delta": float(dl), "gamma": float(gm), **info})

    triv_y_tbl = phase_diff_table(Ety0, Ety1, 12)
    triv_x_tbl = phase_diff_table(Etx0, Etx1, 12)
    print(f"  2A C={infos[0]['chern_int']}: min_gap={min(i['eg_direct_min'] for i in infos):.5f}, max_err y={max_err_above_rel(top_y_tbl,1e-8):.2e} x={max_err_above_rel(top_x_tbl,1e-8):.2e} ellip={max_err_above_rel(top_el_tbl,1e-8):.2e}", flush=True)
    print(f"  2B C=0: min_gap={triv_min_gap:.5f}, max_err y={max_err_above_rel(triv_y_tbl,1e-8):.2e} x={max_err_above_rel(triv_x_tbl,1e-8):.2e}", flush=True)
    return {
        "params": {"t1": t1, "t2": t2, "crit_3sqrt3_t2": crit, "omega": omega, "E0": E0, "T1_over_T": 1.0, "T2_over_T": 0.5, "n_warmup": n_warm},
        "top_C": {
            "chern": infos[0]["chern_int"], "R": R, "Rp": Rp,
            "min_gap": float(min(i["eg_direct_min"] for i in infos)),
            "K_point_min_gap": float(2.0 * (crit - np.sqrt(R**2 + (1.5 * Rp)**2))),
            "steiner_global_lower_bound": 0.60832,
            "inversion_check": inv_top, "shift_vector_y_reversal_err": shift_err_h,
            "max_err_lin_y": max_err_above_rel(top_y_tbl, 1e-8),
            "max_err_lin_x": max_err_above_rel(top_x_tbl, 1e-8),
            "max_err_ellip_y": max_err_above_rel(top_el_tbl, 1e-8),
            "lin_y": top_y_tbl, "lin_x": top_x_tbl, "ellip_y": top_el_tbl,
            "pulses_T1inf": p2a_pulses, "loop_trace": top_trace,
        },
        "triv_C0": {
            "d0": d0, "R_triv": R_triv, "min_gap": triv_min_gap, "min_indirect_gap": triv_min_indirect,
            "chern_values_seen": sorted(list(set(triv_chern_vals))),
            "max_err_lin_y": max_err_above_rel(triv_y_tbl, 1e-8),
            "max_err_lin_x": max_err_above_rel(triv_x_tbl, 1e-8),
            "lin_y": triv_y_tbl, "lin_x": triv_x_tbl, "path_samples": triv_samples,
        },
    }


def exp3_kanemele_qian(pool):
    print("\n=== Exp 3: 2D Kane-Mele (Qian et al. arXiv:2106.14263 exact params) ===", flush=True)
    t, lam_so, a0 = 0.08, 0.06 * 0.08, 5.16
    crit = 3.0 * np.sqrt(3.0) * lam_so
    lam_v_NP, lam_v_TP = 1.2 * crit, 0.8 * crit
    omega = wavelength_um_to_omega_au(6.7)
    T = 2.0 * np.pi / omega
    T_fs = T * AU_TIME_FS
    E0 = mv_per_cm_to_au(7.18)
    T1, T2 = T, 0.25 * T
    n_warm = 22

    info_NP_u = haldane_gap_and_chern(HaldaneParams(t, t, lam_v_NP, 0.0, +lam_so, 0.5*np.pi, a0), nk=66)
    info_NP_d = haldane_gap_and_chern(HaldaneParams(t, t, lam_v_NP, 0.0, -lam_so, 0.5*np.pi, a0), nk=66)
    info_TP_u = haldane_gap_and_chern(HaldaneParams(t, t, lam_v_TP, 0.0, +lam_so, 0.5*np.pi, a0), nk=66)
    info_TP_d = haldane_gap_and_chern(HaldaneParams(t, t, lam_v_TP, 0.0, -lam_so, 0.5*np.pi, a0), nk=66)
    lam_so_tp2 = 0.10 * t
    info_tp2 = haldane_gap_and_chern(HaldaneParams(t, t, +lam_v_NP, 0.0, +lam_so_tp2, 0.5*np.pi, a0), nk=48)

    gamma_R_TP, gamma_R_NP = 0.25 * crit, 0.5 * crit
    tp_loop_min_gap = min(
        haldane_gap_and_chern(HaldaneParams(t, t, lam_v_TP*np.cos(th), gamma_R_TP*np.sin(th), +lam_so, 0.5*np.pi, a0), nk=48)["eg_direct_min"]
        for th in np.linspace(0.0, np.pi, 21)
    )
    np_loop_min_gap = 1e9
    for s in np.linspace(0.0, 3.0, 31):
        if s <= 1.0:
            ta, lv, gm = t * (1.0 + 3.0 * s), lam_v_NP, 0.0
        elif s <= 2.0:
            u = s - 1.0
            ta, lv, gm = 4.0 * t, lam_v_NP * np.cos(np.pi * u), gamma_R_NP * np.sin(np.pi * u)
        else:
            u = s - 2.0
            ta, lv, gm = t * (4.0 - 3.0 * u), -lam_v_NP, 0.0
        iu = haldane_gap_and_chern(HaldaneParams(t, ta, lv, gm, +lam_so, 0.5*np.pi, a0), nk=48)
        np_loop_min_gap = min(np_loop_min_gap, iu["eg_direct_min"])
        assert iu["chern_int"] == 0

    # Parallel batch 3b/3c endpoints (nk=54, spc=280, nw=22)
    nk_km, spc = 54, 280
    ep_tasks = [
        (t, t, +lam_v_NP, 0.0, lam_so, a0, E0, omega, 0.0, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
        (t, t, -lam_v_NP, 0.0, lam_so, a0, E0, omega, 0.0, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
        (t, t, +lam_v_TP, 0.0, lam_so, a0, E0, omega, 0.0, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
        (t, t, -lam_v_TP, 0.0, lam_so, a0, E0, omega, 0.0, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
        (t, t, +lam_v_TP, 0.0, lam_so, a0, E0, omega, 0.25, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
        (t, t, -lam_v_TP, 0.0, lam_so, a0, E0, omega, 0.25, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
        (t, t, +lam_v_NP, 0.0, lam_so_tp2, a0, E0, omega, 0.0, 0.5*np.pi, nk_km, T1, T2, spc, n_warm),
    ]
    # Also scan 3d E0 (25 pts) and eps (25 pts) at fixed TP (+lam_v_TP) with nk=36, spc=200, nw=16
    e0_vals = np.linspace(1.5, 16.0, 25)
    eps_vals = np.linspace(-0.6, 0.6, 25)
    e0_tasks = [
        (t, t, +lam_v_TP, 0.0, lam_so, a0, mv_per_cm_to_au(float(ev)), omega, 0.0, 0.5*np.pi, 36, T1, T2, 200, 16)
        for ev in e0_vals
    ]
    eps_tasks = [
        (t, t, +lam_v_TP, 0.0, lam_so, a0, E0, omega, float(ep), 0.5*np.pi, 36, T1, T2, 200, 16)
        for ep in eps_vals
    ]
    # Plus intermediate TP loop trace (7 points, nk=36, spc=200, nw=16) so we see the smooth phase/amplitude path
    km_loop_thetas = np.linspace(0.0, np.pi, 9)
    loop_tasks = [
        (t, t, lam_v_TP*np.cos(th), gamma_R_TP*np.sin(th), lam_so, a0, E0, omega, 0.0, 0.5*np.pi, 36, T1, T2, 200, 16)
        for th in km_loop_thetas
    ]

    all_km = list(pool.map(_run_km_cw_task, ep_tasks + e0_tasks + eps_tasks + loop_tasks))
    ep_res = all_km[:7]
    e0_res = all_km[7:7+25]
    eps_res = all_km[7+25:7+50]
    loop_res = all_km[7+50:]

    E_NP_p, E_NP_m = ep_res[0][1], ep_res[1][1]
    E_TP_p, E_TP_m = ep_res[2][1], ep_res[3][1]
    E_TP_ep, E_TP_em = ep_res[4][1], ep_res[5][1]
    E_TP2 = ep_res[6][1]

    km_NP_inv_tbl = phase_diff_table(E_NP_p, E_NP_m, 15)
    km_TP_inv_tbl = phase_diff_table(E_TP_p, E_TP_m, 15)
    km_TP_el_inv_tbl = phase_diff_table(E_TP_ep, E_TP_em, 15)

    # Pulse checks: exact CEP=0 vs CEP=pi on 160 fs Gaussian (T1=inf, T2=T/4), plus 160/320/640 fs same-CEP check
    km_pulse_inv = {}
    for fwhm_fs in [160.0, 320.0]:
        fwhm_au = fwhm_fs / AU_TIME_FS
        t_half = 2.6 * fwhm_au
        tg = np.linspace(-t_half, t_half, int(round(2.0 * t_half / (T / 180))) + 1)
        A_gp = make_gaussian_pulse_A(E0, omega, fwhm_au, 0.0, pol_angle=0.5*np.pi)
        _, jyp = simulate_2d_kanemele(t, t, +lam_v_TP, 0.0, lam_so, a0, A_gp, tg, nk=36, T1=np.inf, T2=T2)
        _, jym = simulate_2d_kanemele(t, t, -lam_v_TP, 0.0, lam_so, a0, A_gp, tg, nk=36, T1=np.inf, T2=T2)
        _, _, Egp = harmonic_coeffs_pulse(tg, jyp, omega, 0.0, 15)
        _, _, Egm = harmonic_coeffs_pulse(tg, jym, omega, 0.0, 15)
        tbl = phase_diff_table(Egp, Egm, 15)
        # Note: odd orders only vs all orders (even orders suffer wing leakage from 400x larger odd orders at finite FWHM!)
        odd_err = max(r["err_from_inv_shift"] for r in tbl if r["n"] % 2 == 1)
        even_err = max(r["err_from_inv_shift"] for r in tbl if r["n"] % 2 == 0)
        km_pulse_inv[f"fwhm_{int(fwhm_fs)}fs_T1inf"] = {
            "n_cyc": float(fwhm_fs / T_fs), "odd_max_err": float(odd_err), "even_max_err": float(even_err), "table": tbl
        }
    # Exact CEP=pi finite-pulse check (160 fs, T1=inf, T2=T/4)
    fwhm_160 = 160.0 / AU_TIME_FS
    tg_160 = np.linspace(-2.6*fwhm_160, 2.6*fwhm_160, int(round(5.2*fwhm_160/(T/180)))+1)
    _, jy0_160 = simulate_2d_kanemele(t, t, +lam_v_TP, 0.0, lam_so, a0, make_gaussian_pulse_A(E0, omega, fwhm_160, 0.0, pol_angle=0.5*np.pi, cep=0.0), tg_160, nk=36, T1=np.inf, T2=T2)
    _, jypi_160 = simulate_2d_kanemele(t, t, -lam_v_TP, 0.0, lam_so, a0, make_gaussian_pulse_A(E0, omega, fwhm_160, 0.0, pol_angle=0.5*np.pi, cep=np.pi), tg_160, nk=36, T1=np.inf, T2=T2)
    km_cep_err = float(np.max(np.abs(jy0_160 + jypi_160)))

    # True inversion NP->TP (CW + fixed lam_v)
    inv_NP_TP_cw = []
    inv_fixed_lv = []
    for idx in range(15):
        n = idx + 1
        dp = float(wrap_pi(np.angle(E_TP_p[idx]) - np.angle(E_NP_p[idx])))
        inv_NP_TP_cw.append({
            "n": n, "amp_NP": float(np.abs(E_NP_p[idx])), "amp_TP": float(np.abs(E_TP_p[idx])),
            "dphi_TP_minus_NP": dp, "dist_from_n_pi": float(abs(wrap_pi(dp - n*np.pi))),
            "dist_from_np1_pi": float(abs(wrap_pi(dp - (n+1)*np.pi))),
        })
        dp2 = float(wrap_pi(np.angle(E_TP2[idx]) - np.angle(E_NP_p[idx])))
        inv_fixed_lv.append({
            "n": n, "amp_NP": float(np.abs(E_NP_p[idx])), "amp_TP2": float(np.abs(E_TP2[idx])),
            "dphi": dp2, "dist_from_n_pi": float(abs(wrap_pi(dp2 - n*np.pi))),
            "dist_from_np1_pi": float(abs(wrap_pi(dp2 - (n+1)*np.pi))),
        })

    # Format E0 and eps scans + arc coverage
    def pack_scan(xvals, key, res_list):
        out = []
        for xv, (_, Ey) in zip(xvals, res_list):
            out.append({
                key: float(xv),
                "amps": [float(np.abs(Ey[k])) for k in range(12)],
                "phis": [float(np.angle(Ey[k])) for k in range(12)],
                "phi2_m_phi1": float(wrap_pi(np.angle(Ey[1]) - np.angle(Ey[0]))),
                "phi4_m_phi3": float(wrap_pi(np.angle(Ey[3]) - np.angle(Ey[2]))),
                "phi6_m_phi5": float(wrap_pi(np.angle(Ey[5]) - np.angle(Ey[4]))),
                "phi8_m_phi7": float(wrap_pi(np.angle(Ey[7]) - np.angle(Ey[6]))),
            })
        return out

    def span_stats(vals):
        a = np.sort(np.mod(vals, 2.0 * np.pi))
        gaps = np.diff(np.concatenate([a, [a[0] + 2.0 * np.pi]]))
        return {"min": float(np.min(vals)), "max": float(np.max(vals)), "arc_covered_rad": float(2.0 * np.pi - np.max(gaps))}

    e0_scan = pack_scan(e0_vals, "E0_MV_cm", e0_res)
    eps_scan = pack_scan(eps_vals, "eps", eps_res)
    e0_cov = {k: span_stats([r[k] for r in e0_scan]) for k in ["phi2_m_phi1", "phi4_m_phi3", "phi6_m_phi5", "phi8_m_phi7"]}
    eps_cov = {k: span_stats([r[k] for r in eps_scan]) for k in ["phi2_m_phi1", "phi4_m_phi3", "phi6_m_phi5", "phi8_m_phi7"]}

    km_loop_trace = []
    for th, (_, Ey) in zip(km_loop_thetas, loop_res):
        km_loop_trace.append({
            "theta": float(th), "lam_v": float(lam_v_TP*np.cos(th)), "gamma": float(gamma_R_TP*np.sin(th)),
            "amp_1": float(np.abs(Ey[0])), "amp_2": float(np.abs(Ey[1])), "amp_4": float(np.abs(Ey[3])),
            "phi2_m_phi1": float(wrap_pi(np.angle(Ey[1]) - np.angle(Ey[0]))),
            "phi4_m_phi3": float(wrap_pi(np.angle(Ey[3]) - np.angle(Ey[2]))),
        })

    print(f"  3b TP err(lin)={max_err_above_rel(km_TP_inv_tbl,1e-8):.2e} err(ellip)={max_err_above_rel(km_TP_el_inv_tbl,1e-8):.2e} NP err={max_err_above_rel(km_NP_inv_tbl,1e-8):.2e} CEP_pi={km_cep_err:.2e}", flush=True)
    print(f"  3d E0 arc(rad)={ {k: round(v['arc_covered_rad'],2) for k,v in e0_cov.items()} }", flush=True)
    print(f"  3d eps arc(rad)={ {k: round(v['arc_covered_rad'],2) for k,v in eps_cov.items()} }", flush=True)
    return {
        "params": {
            "t": t, "lam_so": lam_so, "a0": a0, "crit": crit,
            "lam_v_NP": lam_v_NP, "lam_v_TP": lam_v_TP,
            "wavelength_um": 6.7, "omega_au": omega, "T_fs": T_fs,
            "E0_MV_cm": 7.18, "E0_au": E0, "T1_over_T": 1.0, "T2_over_T": 0.25, "n_warmup": n_warm,
        },
        "NP_info": info_NP_u, "NP_dn_info": info_NP_d,
        "TP_info": info_TP_u, "TP_dn_info": info_TP_d,
        "TP2_fixed_lv_info": info_tp2,
        "TP_loop_min_gap_au": tp_loop_min_gap, "TP_steiner_global_lower_bound_au": 0.005455,
        "NP_loop_min_gap_au": np_loop_min_gap,
        "gamma_R_TP": gamma_R_TP, "gamma_R_NP": gamma_R_NP,
        "km_NP_inv_cw": km_NP_inv_tbl, "km_TP_inv_cw": km_TP_inv_tbl, "km_TP_ellip_inv_cw": km_TP_el_inv_tbl,
        "km_TP_cep_pi_err": km_cep_err, "km_TP_inv_pulses_T1inf": km_pulse_inv,
        "km_TP_loop_trace": km_loop_trace,
        "true_inversion_NP_to_TP_cw": inv_NP_TP_cw, "true_inversion_fixed_lam_v": inv_fixed_lv,
        "E0_scan_fixed_TP": e0_scan, "E0_scan_coverage": e0_cov,
        "eps_scan_fixed_TP": eps_scan, "eps_scan_coverage": eps_cov,
    }


def exp4_convergence():
    print("\n=== Exp 4: Convergence, RK4 vs Rodrigues integrator, centrosymmetric test ===", flush=True)
    p = HaldaneParams(1.0, 1.0, 0.3, 0.0, 0.15, 0.5 * np.pi, 1.0)
    pm = HaldaneParams(1.0, 1.0, -0.3, 0.0, 0.15, 0.5 * np.pi, 1.0)
    omega, E0 = 0.35, 0.40
    T = 2.0 * np.pi / omega
    A_fn = make_cw_vector_potential(E0, omega, eps=0.0, pol_angle=0.5 * np.pi)
    tg = np.linspace(0.0, 2.0 * T, 801)
    jx_r, jy_r = simulate_2d_haldane(p, A_fn, tg, nk=24, T1=np.inf, T2=np.inf, method="rk4")
    jx_g, jy_g = simulate_2d_haldane(p, A_fn, tg, nk=24, T1=np.inf, T2=np.inf, method="rodrigues")
    err_rk4_vs_rod = float(max(np.max(np.abs(jx_r - jx_g)), np.max(np.abs(jy_r - jy_g))))

    conv_nk = {}
    for nk in [36, 48, 64, 96]:
        tc, (_, jy) = simulate_cw_steady_state(lambda tgr: simulate_2d_haldane(p, A_fn, tgr, nk=nk, T1=T, T2=0.5*T), omega, 240, 22)
        _, _, Ey = harmonic_coeffs_cw(tc, jy, omega, 12)
        conv_nk[str(nk)] = Ey
    ref_E = conv_nk["96"]
    nk_errs = {k: float(max(abs(wrap_pi(np.angle(v[i]) - np.angle(ref_E[i]))) for i in range(9) if np.abs(ref_E[i]) > 1e-6)) for k, v in conv_nk.items()}

    conv_spc = {}
    for spc in [160, 240, 320, 640]:
        tc, (_, jy) = simulate_cw_steady_state(lambda tgr: simulate_2d_haldane(p, A_fn, tgr, nk=48, T1=T, T2=0.5*T), omega, spc, 22)
        _, _, Ey = harmonic_coeffs_cw(tc, jy, omega, 12)
        conv_spc[str(spc)] = Ey
    ref_s = conv_spc["640"]
    spc_errs = {k: float(max(abs(wrap_pi(np.angle(v[i]) - np.angle(ref_s[i]))) for i in range(9) if np.abs(ref_s[i]) > 1e-6)) for k, v in conv_spc.items()}

    t2_errs = {}
    for label, t1v, t2v, nw in [("T1=T,T2=T/4", T, 0.25*T, 22), ("T1=T,T2=T/2", T, 0.5*T, 22), ("T1=T,T2=T", T, T, 22)]:
        tc0, (_, jy0) = simulate_cw_steady_state(lambda tgr: simulate_2d_haldane(p, A_fn, tgr, nk=36, T1=t1v, T2=t2v), omega, 240, nw)
        tc1, (_, jy1) = simulate_cw_steady_state(lambda tgr: simulate_2d_haldane(pm, A_fn, tgr, nk=36, T1=t1v, T2=t2v), omega, 240, nw)
        _, _, E0h = harmonic_coeffs_cw(tc0, jy0, omega, 12)
        _, _, E1h = harmonic_coeffs_cw(tc1, jy1, omega, 12)
        t2_errs[label] = max_err_above_rel(phase_diff_table(E0h, E1h, 12), 1e-8)

    fwhm = 4.0 * T
    tg_inf = np.linspace(-2.5 * fwhm, 2.5 * fwhm, 1601)
    _, jy_inf0 = simulate_2d_haldane(p, make_gaussian_pulse_A(E0, omega, fwhm, cep=0.0, pol_angle=0.5*np.pi), tg_inf, nk=30, T1=np.inf, T2=np.inf)
    _, jy_inf1 = simulate_2d_haldane(pm, make_gaussian_pulse_A(E0, omega, fwhm, cep=np.pi, pol_angle=0.5*np.pi), tg_inf, nk=30, T1=np.inf, T2=np.inf)
    t2_errs["inf_exact_pulse_time_domain"] = float(np.max(np.abs(jy_inf0 + jy_inf1)))

    # Centrosymmetric Haldane (delta=0, gamma=0) C=0 (ta=3) -> C=-1 (ta=1)
    p_cs0, p_cs1 = HaldaneParams(1.0, 3.0, 0.0, 0.0, 0.15, 0.5*np.pi, 1.0), HaldaneParams(1.0, 1.0, 0.0, 0.0, 0.15, 0.5*np.pi, 1.0)
    cs0_info, cs1_info = haldane_gap_and_chern(p_cs0, nk=48), haldane_gap_and_chern(p_cs1, nk=48)
    tc0, (_, jy0) = simulate_cw_steady_state(lambda tgr: simulate_2d_haldane(p_cs0, A_fn, tgr, nk=48, T1=T, T2=0.5*T), omega, 240, 22)
    tc1, (_, jy1) = simulate_cw_steady_state(lambda tgr: simulate_2d_haldane(p_cs1, A_fn, tgr, nk=48, T1=T, T2=0.5*T), omega, 240, 22)
    _, _, Ecs0 = harmonic_coeffs_cw(tc0, jy0, omega, 12)
    _, _, Ecs1 = harmonic_coeffs_cw(tc1, jy1, omega, 12)

    prm = RiceMeleParams(0.8, 1.0, 0.3)
    A1 = make_cw_vector_potential(0.45, 0.35)
    err_1d_rod = float(np.max(np.abs(
        simulate_1d_ricemele(prm, A1, tg, nk=200, T1=np.inf, T2=np.inf, method="rk4")
        - simulate_1d_ricemele(prm, A1, tg, nk=200, T1=np.inf, T2=np.inf, method="rodrigues")
    )))
    print(f"  RK4 vs Rodrigues: 2D={err_rk4_vs_rod:.2e}, 1D={err_1d_rod:.2e}", flush=True)
    print(f"  nk errs={ {k: f'{v:.2e}' for k,v in nk_errs.items()} }", flush=True)
    print(f"  spc errs={ {k: f'{v:.2e}' for k,v in spc_errs.items()} }", flush=True)
    print(f"  t2 errs={ {k: f'{v:.2e}' for k,v in t2_errs.items()} }", flush=True)
    return {
        "rk4_vs_rodrigues_2d_max_dJ": err_rk4_vs_rod, "rk4_vs_rodrigues_1d_max_dJ": err_1d_rod,
        "nk_phase_errs_vs_96_rad": nk_errs, "spc_phase_errs_vs_640_rad": spc_errs,
        "relaxation_inversion_identity_errs": t2_errs,
        "centrosymmetric_test": {
            "C0_info": cs0_info, "C1_info": cs1_info,
            "even_max_C0": float(max(abs(Ecs0[i]) for i in range(1, 12, 2))),
            "even_max_C1": float(max(abs(Ecs1[i]) for i in range(1, 12, 2))),
            "odd_dphi": [{"n": i+1, "dphi": float(wrap_pi(np.angle(Ecs1[i]) - np.angle(Ecs0[i])))} for i in range(0, 12, 2)],
        },
    }


def main():
    t_start = time.time()
    out_path = os.path.join(OUT_DIR, "results_data.json")
    data = {}
    data["exp1_rice_mele"] = exp1_rice_mele()
    with ProcessPoolExecutor(max_workers=MAX_WORKERS, initializer=_init_process) as pool:
        data["exp2_haldane"] = exp2_haldane(pool)
        data["exp3_kanemele_qian"] = exp3_kanemele_qian(pool)
    data["exp4_convergence"] = exp4_convergence()
    data["elapsed_seconds"] = float(time.time() - t_start)
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nSaved {out_path} in {data['elapsed_seconds']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
