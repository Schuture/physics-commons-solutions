"""
Unified production, benchmark, and convergence driver for PC-002765:
  Small-scale magnetic field amplitude Q(k, z) = sqrt(k^3 P_B(k, z) / (2 pi^2))
  [Gaussian Gauss, comoving a^2 B_phys] from second-order cosmological perturbations
  around k = 10 h/kpc (= 10^4 h/Mpc = 6736 Mpc^-1, Planck 2018 h = 0.6736).

Outputs:
  - results_data.npz (in the same directory as this script)
  - summary.json (in the same directory as this script)
Run with <= 2 busy CPU cores:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 solve_pc002765.py
"""
from __future__ import annotations
import json
import os
import time
from pathlib import Path
import numpy as np
from numba import njit, prange

# Enforce <= 2 threads even if env vars were not passed
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

from recomb import CosmologyBackground, PLANCK2018, WMAP9_SAGA, C_CGS
from boltzmann import solve_mode as solve_mode_scipy
from boltzmann_fast import solve_mode_fast
import mag_second_order as m2
import higher_order_vbc as hov
from plasma_checks import run_plasma_checks


@njit(parallel=True)
def rd_harrison_exact_jit(
    k_eval, kp_c, R_c, kD_inv2_c, C0_R_akp, H0_r,
    A_s, n_s, k_pivot, dke_step, n_q, n_mu, eta_max_mult, eta_min_fac,
):
    """
    Exact deep-RD tight-coupling Harrison magnetic field spectrum Q_RD(k) [G, a^2 B_phys]
    using the exact Harrison relation a^2 B_y = (C0*R/(a*kp)) * a * k * v_{b,x}^{(2)}
    (eliminating the O(10^5) Qa-Q2 cancellation!).
    In deep RD (R << 1, z >= 3e4), v_{b,x}^{(2)} = q_{g,x}^{(2)} + (v_b * tdg)_x + O(k/kp).
    Includes photon shear damping (0.9*kp + 3/eta), exact quadrupole source 0.9*kp*q2_src,
    AND O(R) baryon inertia in (qg2, q2) + db_s so residual frozen vorticity is captured cleanly.
    """
    psi_0 = (2.0 / 3.0) / (1.0 + (4.0 / 15.0) * 0.409)
    pref_B_RD = C0_R_akp * H0_r  # B_y = pref_B_RD * k * eta * vb2
    nk = k_eval.shape[0]
    Q_tot = np.zeros(nk)
    Q_qg = np.zeros(nk)
    Q_vdg = np.zeros(nk)
    Q_peak = np.zeros(nk)
    dmu = 2.0 / n_mu
    lnq_lo = np.log(0.05 * k_eval[0])
    lnq_hi = np.log(4.0 * k_eval[-1])
    dlnq = (lnq_hi - lnq_lo) / n_q
    cs = 1.0 / np.sqrt(3.0)

    for ik in prange(nk):
        k = k_eval[ik]
        eta_D = (1.0 / (k * k * kD_inv2_c)) ** (1.0 / 3.0)
        eta_end = eta_max_mult * eta_D
        eta_start = eta_min_fac / k
        n_steps = int(max(500, (k * (eta_end - eta_start)) / dke_step))
        d_eta = (eta_end - eta_start) / n_steps
        P2 = 0.0
        Pq = 0.0
        Pv = 0.0
        Ppk = 0.0
        for iq in range(n_q):
            q = np.exp(lnq_lo + (iq + 0.5) * dlnq)
            if q > 4.0 * k:
                continue
            Dz2_q = A_s * (q / k_pivot) ** (n_s - 1.0)
            for im in range(n_mu):
                mu2 = -1.0 + (im + 0.5) * dmu
                k1_sq = k * k + q * q - 2.0 * k * q * mu2
                if k1_sq <= 1e-30:
                    continue
                k1 = np.sqrt(k1_sq)
                if q > k1:
                    continue
                wt = 2.0 if q < k1 else 1.0
                mu1 = (k - q * mu2) / k1
                if mu1 > 1.0:
                    mu1 = 1.0
                elif mu1 < -1.0:
                    mu1 = -1.0
                s1 = np.sqrt(max(0.0, 1.0 - mu1 * mu1))
                k1hx = s1
                k2hx = -(k1 / q) * s1
                k1hz = mu1
                k2hz = (k - k1 * mu1) / q
                dot12 = (k * mu1 - k1) / q
                gx12 = dot12 * k2hx - (1.0 / 3.0) * k1hx
                gx21 = dot12 * k1hx - (1.0 / 3.0) * k2hx

                qg2 = 0.0
                q2_v = 0.0
                vb_dg_end = 0.0
                vb2_end = 0.0
                b_at_etaD = 0.0
                for it in range(n_steps):
                    em = eta_start + (it + 0.5) * d_eta
                    kp_m = kp_c / (em * em)
                    Rm = R_c * em
                    damp1 = np.exp(-k1 * k1 * kD_inv2_c * em ** 3)
                    damp2 = np.exp(-q * q * kD_inv2_c * em ** 3)
                    x1 = k1 * cs * em
                    x2 = q * cs * em
                    if x1 < 0.05:
                        dg1 = -2.0 * psi_0 * (1.0 - x1 * x1 / 3.0)
                        vg1 = 0.5 * k1 * em * psi_0
                        dv1 = -(Rm / kp_m) * (-0.25 * k1 * dg1)
                    else:
                        dg1 = 6.0 * psi_0 * np.cos(x1) * damp1
                        vg1 = 1.5 * np.sqrt(3.0) * psi_0 * np.sin(x1) * damp1
                        dv1 = (Rm / kp_m) * (0.25 * k1 * dg1)
                    if x2 < 0.05:
                        dg2 = -2.0 * psi_0 * (1.0 - x2 * x2 / 3.0)
                        vg2 = 0.5 * q * em * psi_0
                        dv2 = -(Rm / kp_m) * (-0.25 * q * dg2)
                    else:
                        dg2 = 6.0 * psi_0 * np.cos(x2) * damp2
                        vg2 = 1.5 * np.sqrt(3.0) * psi_0 * np.sin(x2) * damp2
                        dv2 = (Rm / kp_m) * (0.25 * q * dg2)
                    Pi1 = (32.0 / 45.0) * (k1 / kp_m) * vg1
                    Pi2 = (32.0 / 45.0) * (q / kp_m) * vg2

                    vb_dg = -0.5 * (k1hx * vg1 * dg2 + k2hx * vg2 * dg1)
                    aniso = 0.5 * 0.75 * (vg1 * Pi2 * gx12 + vg2 * Pi1 * gx21)
                    db_s = 0.5 * (k1hx * dv1 * (0.75 * dg2) + k2hx * dv2 * (0.75 * dg1))
                    q2_src = 5.0 * (k1hz * k2hx + k2hz * k1hx) * vg1 * vg2
                    # Coupled (qg2, q2) including -kp*db_s and R*(H*qg2) drag
                    #   (1+R)*dot_qg2 + R/em * qg2 + 0.2*k*q2 = -kp*db_s
                    #   dot_q2 - k*qg2 = -(0.9*kp + 3/em)*q2 + 0.9*kp*q2_src
                    rq = 0.9 * kp_m + 3.0 / em
                    a11 = (1.0 + Rm) + d_eta * (Rm / em)
                    a12 = d_eta * 0.2 * k
                    a21 = -d_eta * k
                    a22 = 1.0 + d_eta * rq
                    det = a11 * a22 - a12 * a21
                    r1 = (1.0 + Rm) * qg2 - d_eta * kp_m * db_s
                    r2 = q2_v + d_eta * 0.9 * kp_m * q2_src
                    qg2 = (a22 * r1 - a12 * r2) / det
                    q2_v = (-a21 * r1 + a11 * r2) / det
                    if abs(em - eta_D) <= 0.5 * d_eta:
                        b_at_etaD = pref_B_RD * k * em * (qg2 + vb_dg + aniso)
                    if it == n_steps - 1:
                        vb_dg_end = vb_dg
                        vb2_end = qg2 + vb_dg + aniso
                jac = wt * dlnq * dmu * (k / k1) ** 3 * Dz2_q * (A_s * (k1 / k_pivot) ** (n_s - 1.0))
                b_tot = pref_B_RD * k * eta_end * vb2_end
                b_qg = pref_B_RD * k * eta_end * qg2
                b_vdg = pref_B_RD * k * eta_end * vb_dg_end
                P2 += jac * b_tot * b_tot
                Pq += jac * b_qg * b_qg
                Pv += jac * b_vdg * b_vdg
                Ppk += jac * b_at_etaD * b_at_etaD
        Q_tot[ik] = np.sqrt(P2)
        Q_qg[ik] = np.sqrt(Pq)
        Q_vdg[ik] = np.sqrt(Pv)
        Q_peak[ik] = np.sqrt(Ppk)
    return Q_tot, Q_qg, Q_vdg, Q_peak


def run_regime_II(
    bg: CosmologyBackground,
    k_eval: np.ndarray,
    n_ktab: int = 160,
    z_max: float = 1e4,
    z_min: float = 10.0,
    n_z_hi: int = 30,
    n_z_rec: int = 110,
    n_z_lo: int = 100,
    n_q: int = 192,
    n_mu: int = 48,
    cfl: float = 0.08,
    dt_lna_max: float = 0.006,
    with_pol: bool = True,
    with_delta_xe: bool = True,
    with_baryon_pressure: bool = True,
    include_metric: bool = True,
    include_biermann: bool = True,
    lmax_g_fn=None,
    mode_2nd: int = 0,
    ns_override: float | None = None,
    k_tab_min: float = 1e-4,
    k_tab_max: float = 4e4,
    dxe_in_mag: bool | None = None,
):
    k_tab = np.geomspace(k_tab_min, k_tab_max, n_ktab)
    z_parts = []
    if z_max > 2200.0:
        z_parts.append(np.geomspace(z_max, 2200.0, n_z_hi, endpoint=False))
    if z_min < 700.0:
        z_parts.append(np.linspace(min(z_max, 2200.0), 700.0, n_z_rec, endpoint=False))
        z_parts.append(np.geomspace(700.0, z_min, n_z_lo))
    else:
        z_parts.append(np.linspace(min(z_max, 2200.0), z_min, n_z_rec))
    z_grid = np.concatenate(z_parts)
    tab = m2.build_transfer_table(
        bg, k_tab, z_grid,
        lmax_g_fn=lmax_g_fn, lmax_nu=25,
        with_pol=with_pol, with_delta_xe=with_delta_xe,
        with_baryon_pressure=with_baryon_pressure,
        cfl=cfl, dt_lna_max=dt_lna_max,
    )
    lnk0 = float(np.log(k_tab[0]))
    inv_dlnk = (len(k_tab) - 1) / float(np.log(k_tab[-1]) - lnk0)
    Hcal = bg.H_cal_of_a(tab["a"])
    R = bg.R_b_of_a(tab["a"])
    kp = np.array([bg.kappa_prime_Mpc(x) for x in tab["a"]])
    xe = np.array([bg.x_e(x) for x in tab["a"]])
    Tb = np.array([bg.T_b(x) for x in tab["a"]])
    ns_use = bg.n_s if ns_override is None else ns_override
    dxe_mag = with_delta_xe if dxe_in_mag is None else dxe_in_mag
    Qt, Qs, Qa, Q2, Qb, Qtb = m2.compute_QB_spectrum_jit(
        k_eval, k_tab, lnk0, inv_dlnk,
        tab["eta"], tab["a"], Hcal, R, kp, xe, Tb,
        bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
        bg.A_s, ns_use, bg.k_pivot,
        tab["phi"], tab["psi"], tab["delta_b"], tab["v_b"], tab["delta_Tb"], tab["delta_xe"],
        tab["delta_g"], tab["v_g"], tab["Pi_g"], tab["dv_gb"],
        k_tab[0], k_tab[-1], n_q, n_mu,
        include_metric, dxe_mag, include_biermann, mode_2nd,
    )
    return dict(k_eval=k_eval, z_grid=z_grid, tab=tab, Qt=Qt, Qs=Qs, Qa=Qa, Q2=Q2, Qb=Qb, Qtb=Qtb)


def main():
    t_start = time.time()
    out_dir = Path(__file__).resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    summary: dict = {}

    bg = CosmologyBackground(PLANCK2018, recomb_model="recfast")
    print(f"=== 0. Background (Planck 2018 RecFast) ===")
    print(f"  z_eq={bg.z_eq:.2f}, k_eq={bg.k_eq:.5f} Mpc^-1, z_star={bg.z_star:.2f}, r_s={bg.r_s_star:.3f} Mpc, eta_0={bg.eta_today:.1f} Mpc")
    summary["background"] = dict(
        h=bg.h, omega_b=bg.omega_b, omega_c=bg.omega_c, A_s=bg.A_s, n_s=bg.n_s,
        z_eq=float(bg.z_eq), k_eq_Mpc=float(bg.k_eq), z_star=float(bg.z_star),
        r_s_star_Mpc=float(bg.r_s_star), eta_0_Mpc=float(bg.eta_today),
        eta_star_Mpc=float(bg.eta_star),
        E_drag_pref0_G=float(bg.E_drag_pref0_G),
        E_biermann_pref0_G_Mpc=float(bg.E_biermann_pref0_G_Mpc),
        k_10hkpc_Mpc=float(1e4 * bg.h),
    )

    # 1. Independent scipy vs Numba linear Boltzmann cross-check
    print("\n=== 1. Independent scipy (boltzmann.py) vs Numba (boltzmann_fast.py) ===")
    z_chk = np.array([1100.0, 100.0])
    rs = solve_mode_scipy(bg, 0.1, lmax_g=100, lmax_nu=25, z_out_grid=z_chk, with_pol=True, with_delta_xe=True)
    rf = solve_mode_fast(bg, 0.1, z_chk, lmax_g=100, lmax_nu=25, with_pol=True, with_delta_xe=True, cfl=0.04, dt_lna_max=0.0025)
    print(f"  k=0.1, z=100: scipy dg={rs['delta_g'][1]:+.6f} vg={rs['v_g'][1]:+.6f} Pi={rs['Pi_g'][1]:+.6f} db={rs['delta_b'][1]:+.4f} dxe={rs['delta_xe'][1]:+.4f}")
    print(f"  k=0.1, z=100: numba dg={rf['delta_g'][1]:+.6f} vg={rf['v_g'][1]:+.6f} Pi={rf['Pi_g'][1]:+.6f} db={rf['delta_b'][1]:+.4f} dxe={rf['delta_xe'][1]:+.4f}")
    summary["linear_crosscheck_k01_z100"] = dict(
        scipy_dg=float(rs["delta_g"][1]), numba_dg=float(rf["delta_g"][1]),
        scipy_vg=float(rs["v_g"][1]), numba_vg=float(rf["v_g"][1]),
        scipy_Pi=float(rs["Pi_g"][1]), numba_Pi=float(rf["Pi_g"][1]),
        scipy_db=float(rs["delta_b"][1]), numba_db=float(rf["delta_b"][1]),
        scipy_dxe=float(rs["delta_xe"][1]), numba_dxe=float(rf["delta_xe"][1]),
    )

    # 2. Benchmark vs Fidler+ 2016 (1511.07801) & SONG (1902.00459) + lmax_g up to 1000
    print("\n=== 2. Benchmarks: 1511.07801 / 1902.00459 (Planck 2018) ===")
    k_bm = np.array([1e-3, 2.3e-3, 0.01, 0.1, 0.5, 1.0, 3.0])
    res_bm_T = run_regime_II(bg, k_bm, n_ktab=100, z_max=1e5, z_min=10.0, n_z_hi=35, n_z_rec=110, n_z_lo=90,
                             n_q=96, n_mu=28, k_tab_max=25.0, with_delta_xe=True, cfl=0.10, dt_lna_max=0.008)
    res_bm_F = run_regime_II(bg, k_bm, n_ktab=100, z_max=1e5, z_min=10.0, n_z_hi=35, n_z_rec=110, n_z_lo=90,
                             n_q=96, n_mu=28, k_tab_max=25.0, with_delta_xe=False, cfl=0.10, dt_lna_max=0.008)
    zb = res_bm_T["z_grid"]
    iz11 = int(np.argmin(np.abs(zb - 1100.0)))
    iz10 = len(zb) - 1
    sl_T = float(np.log(res_bm_T["Qt"][1, iz11] / res_bm_T["Qt"][0, iz11]) / np.log(k_bm[1] / k_bm[0]))
    sl_F = float(np.log(res_bm_F["Qt"][1, iz11] / res_bm_F["Qt"][0, iz11]) / np.log(k_bm[1] / k_bm[0]))
    # Smoothed B_lambda at lambda=3 Mpc
    k_sm = np.geomspace(1e-3, 3.0, 24)
    res_sm = run_regime_II(bg, k_sm, n_ktab=100, z_max=1e5, z_min=10.0, n_z_hi=30, n_z_rec=100, n_z_lo=80,
                           n_q=64, n_mu=24, k_tab_max=25.0, with_delta_xe=True, cfl=0.10, dt_lna_max=0.008)
    x3 = k_sm * 3.0
    W3 = 3.0 * (np.sin(x3) - x3 * np.cos(x3)) / (x3 ** 3)
    B_lam3 = float(np.sqrt(np.trapezoid((res_sm["Qt"][:, -1] ** 2) * (W3 ** 2), np.log(k_sm))))
    print(f"  Q(0.5 Mpc^-1, z=10): dxe=True {res_bm_T['Qt'][4,iz10]:.3e} G | dxe=False {res_bm_F['Qt'][4,iz10]:.3e} G  (1902.00459: 1.05e-29 G)")
    print(f"  B_lambda(3 Mpc, z=10) = {B_lam3:.3e} G  (1511.07801: ~2e-29 G)")
    print(f"  Super-horizon slope (z=1100, k=1e-3..2.3e-3): dxe=T {sl_T:.3f}, dxe=F {sl_F:.3f}  (exact causal limit: 3.500)")
    summary["benchmark_song"] = dict(
        Q_0p5_z10_dxeT=float(res_bm_T["Qt"][4, iz10]),
        Q_0p5_z10_dxeF=float(res_bm_F["Qt"][4, iz10]),
        B_lam3_z10=B_lam3,
        slope_lowk_dxeT=sl_T,
        slope_lowk_dxeF=sl_F,
    )

    # 3. Saga et al. 2015 (1504.03790) WMAP9 benchmark
    print("\n=== 3. Benchmark: Saga et al. 2015 (WMAP9, n_s=1.0, z=1100) ===")
    bg_w = CosmologyBackground(WMAP9_SAGA, recomb_model="recfast")
    k_sg = np.array([0.05, 0.1, 0.5, 1.0, 10.0, 30.0]) * bg_w.h
    r_sg0 = run_regime_II(bg_w, k_sg, n_ktab=90, z_max=1e6, z_min=1100.0, n_z_hi=50, n_z_rec=100,
                          n_q=80, n_mu=28, k_tab_min=1e-3, k_tab_max=100.0, with_delta_xe=False, mode_2nd=0)
    r_sg1 = run_regime_II(bg_w, k_sg, n_ktab=90, z_max=1e6, z_min=1100.0, n_z_hi=50, n_z_rec=100,
                          n_q=80, n_mu=28, k_tab_min=1e-3, k_tab_max=100.0, with_delta_xe=False, mode_2nd=1)
    print(f"  k=0.5 h/Mpc (z=1100): exact B_rec={r_sg0['Qt'][2,-1]*1101**2:.3e} G (Q_com={r_sg0['Qt'][2,-1]:.3e}), Saga Eq.(88) test={r_sg1['Qt'][2,-1]*1101**2:.3e} G")
    print(f"  k=30  h/Mpc (z=1100): exact Ba={r_sg0['Qa'][5,-1]*1101**2:.2e}, B2={r_sg0['Q2'][5,-1]*1101**2:.2e} -> B_tot={r_sg0['Qt'][5,-1]*1101**2:.3e} G")
    summary["benchmark_saga"] = dict(
        k0p5_Brec_exact_G=float(r_sg0["Qt"][2, -1] * 1101 ** 2),
        k0p5_Brec_eq88_G=float(r_sg1["Qt"][2, -1] * 1101 ** 2),
        k30_Ba_G=float(r_sg0["Qa"][5, -1] * 1101 ** 2),
        k30_B2_G=float(r_sg0["Q2"][5, -1] * 1101 ** 2),
        k30_Btot_G=float(r_sg0["Qt"][5, -1] * 1101 ** 2),
    )

    # 4. Regime I: Exact deep-RD tight-coupling Harrison ODE (zero cancellation!)
    print("\n=== 4. Regime I: Exact deep-RD tight-coupling Harrison ODE (dxe=False) ===")
    H0_r = bg.H0_Mpc * np.sqrt(bg.Omega_r)
    a_ref = 1e-6
    eta_ref = bg.eta_of_a(a_ref)
    kp_c = bg.kappa_prime_Mpc(a_ref) * eta_ref ** 2
    R_c = bg.R_b_of_a(a_ref) / eta_ref
    kD_inv2_c = (8.0 / 135.0) / kp_c
    C0_R_akp = (bg.mass_ratio_factor * bg.E_drag_pref0_G * a_ref ** (-2) * (bg.R_b_of_a(a_ref) / bg.kappa_prime_Mpc(a_ref))) / a_ref
    k_h_rd = np.array([10.0, 100.0, 1000.0, 3000.0, 10000.0])
    k_rd = k_h_rd * bg.h
    rd_conv = {}
    for label, dke, nq, nm, emax in [
        ("coarse", 1.0, 64, 24, 2.5),
        ("std",    0.3, 96, 32, 2.5),
        ("fine",   0.1, 96, 32, 2.5),
        ("end3.5", 0.3, 96, 32, 3.5),
        ("q128",   0.3, 128, 40, 2.5),
    ]:
        Qt_rd, Qq_rd, Qv_rd, Qpk_rd = rd_harrison_exact_jit(
            k_rd, kp_c, R_c, kD_inv2_c, C0_R_akp, H0_r,
            bg.A_s, bg.n_s, bg.k_pivot, dke, nq, nm, emax, 0.2,
        )
        print(f"  [{label:6s}] end: k=10:{Qt_rd[0]:.2e} k=100:{Qt_rd[1]:.2e} k=1e3:{Qt_rd[2]:.2e} k=3e3:{Qt_rd[3]:.2e} k=1e4:{Qt_rd[4]:.3e} | peak@etaD(1e4):{Qpk_rd[4]:.3e} G")
        rd_conv[label] = dict(end=Qt_rd.tolist(), peak_etaD=Qpk_rd.tolist())
    summary["regime_I_RD"] = dict(k_hMpc=k_h_rd.tolist(), C0_R_akp_G=float(C0_R_akp), convergence=rd_conv)

    # 5. Regime II PRODUCTION spectrum (k = 0.01 .. 10000 h/Mpc)
    print("\n=== 5. Regime II Production Spectrum (dxe=True, dxe=False, Biermann) ===")
    k_h_prod = np.array([0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0])
    k_prod = k_h_prod * bg.h
    t0 = time.time()
    prod_T = run_regime_II(
        bg, k_prod, n_ktab=160, z_max=1e4, z_min=10.0,
        n_z_hi=30, n_z_rec=110, n_z_lo=100, n_q=192, n_mu=48,
        cfl=0.08, dt_lna_max=0.006, with_delta_xe=True,
    )
    prod_F = run_regime_II(
        bg, k_prod, n_ktab=160, z_max=1e4, z_min=10.0,
        n_z_hi=30, n_z_rec=110, n_z_lo=100, n_q=192, n_mu=48,
        cfl=0.08, dt_lna_max=0.006, with_delta_xe=False,
    )
    print(f"  Production Regime II built in {time.time()-t0:.1f}s")
    zp = prod_T["z_grid"]
    z_snaps = [1100.0, 500.0, 300.0, 100.0, 30.0, 10.0]
    iz_s = [int(np.argmin(np.abs(zp - z))) for z in z_snaps]
    print(f"  {'k[h/Mpc]':>9} {'Q_T(1100)':>10} {'Q_T(100)':>10} {'Q_T(10)':>10} {'Q_F(10)':>10} {'Qb_T(10)':>10} {'Qb_F(10)':>10} {'Qtb_T(10)':>10}")
    for ik, kh in enumerate(k_h_prod):
        print(
            f"  {kh:9.2f} {prod_T['Qt'][ik,iz_s[0]]:10.3e} {prod_T['Qt'][ik,iz_s[3]]:10.3e} {prod_T['Qt'][ik,iz_s[5]]:10.3e} "
            f"{prod_F['Qt'][ik,iz_s[5]]:10.3e} {prod_T['Qb'][ik,iz_s[5]]:10.3e} {prod_F['Qb'][ik,iz_s[5]]:10.3e} {prod_T['Qtb'][ik,iz_s[5]]:10.3e}"
        )
    summary["regime_II_production"] = dict(
        k_hMpc=k_h_prod.tolist(), k_Mpc=k_prod.tolist(),
        z_snaps=[float(zp[i]) for i in iz_s],
        Q_dxeT_z10=prod_T["Qt"][:, iz_s[5]].tolist(),
        Q_dxeT_z100=prod_T["Qt"][:, iz_s[3]].tolist(),
        Q_dxeT_z1100=prod_T["Qt"][:, iz_s[0]].tolist(),
        Q_dxeF_z10=prod_F["Qt"][:, iz_s[5]].tolist(),
        Q_bier_dxeT_z10=prod_T["Qb"][:, iz_s[5]].tolist(),
        Q_bier_dxeF_z10=prod_F["Qb"][:, iz_s[5]].tolist(),
        Q_bier_dxeF_z30=prod_F["Qb"][:, iz_s[4]].tolist(),
        Q_bier_dxeF_z100=prod_F["Qb"][:, iz_s[3]].tolist(),
        Q_tot_bier_dxeT_z10=prod_T["Qtb"][:, iz_s[5]].tolist(),
    )

    # 6. Part D: Non-perturbative Tseliakhovich-Hirata v_bc (high-res n_v=10, n_mu=40!)
    print("\n=== 6. Part D: Non-perturbative TH10 v_bc (n_v=10, n_mu=40, z_match=1090) ===")
    sv = hov.compute_streaming_velocity_rms(bg, 1090.0)
    k_h_vbc = np.array([10.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0])
    k_vbc = k_h_vbc * bg.h
    t0 = time.time()
    dv_prod = hov.compute_dxe_vbc_nonperturbative(
        bg, k_vbc, z_match=1090.0, z_end=10.0,
        sig_vbc_rec=sv["sig_vbc_c"], n_v=10, n_mu=40,
    )
    print(f"  TH10 dxe*v_bc (n_v=10, n_mu=40) done in {time.time()-t0:.1f}s (sig_vbc(1090)={sv['sig_vbc_kms']:.2f} km/s)")
    # Combine z=1300->1090 initial B_rec (quadrature check)
    Q_pre1090 = prod_T["Qt"][-1, int(np.argmin(np.abs(zp - 1090.0)))]
    for ik, kh in enumerate(k_h_vbc):
        print(f"  k={kh:7.0f} h/Mpc: Q(vbc=0)={dv_prod['Q_vbc0'][ik,-1]:.3e} | Q(TH10 avg)={dv_prod['Q_vbc_avg'][ik,-1]:.3e} | "
              f"Q(TH10 1s)={dv_prod['Q_vbc_1sig'][ik,-1]:.3e} | ratio={dv_prod['Q_vbc_avg'][ik,-1]/dv_prod['Q_vbc0'][ik,-1]:.3f}")
    # Biermann with TH10 (both dxe=T and dxe=F)
    bv_T = hov.compute_biermann_with_vbc(bg, k_vbc, sv["sig_vbc_c"], z_match=1090.0, z_end=10.0, n_k=90, n_mu_v=24, use_dxe=True)
    bv_F = hov.compute_biermann_with_vbc(bg, k_vbc, sv["sig_vbc_c"], z_match=1090.0, z_end=10.0, n_k=90, n_mu_v=24, use_dxe=False)
    print("  Biermann with TH10 (z=10, z=30):")
    jb30 = int(np.argmin(np.abs(bv_T["z_grid"] - 30.0)))
    for ik, kh in enumerate(k_h_vbc):
        print(f"    k={kh:7.0f} h/Mpc: Qb_T(0/1s/avg,z=10)={bv_T['Qb_vbc0'][ik,-1]:.2e}/{bv_T['Qb_vbc1s'][ik,-1]:.2e}/{bv_T['Qb_avg'][ik,-1]:.2e} | "
              f"Qb_F(0/1s/avg,z=10)={bv_F['Qb_vbc0'][ik,-1]:.2e}/{bv_F['Qb_vbc1s'][ik,-1]:.2e}/{bv_F['Qb_avg'][ik,-1]:.2e} | "
              f"Qb_T(avg,z=30)={bv_T['Qb_avg'][ik,jb30]:.2e}")
    # Nonlinearity diagnostics
    nl = hov.compute_nonlinearity_diagnostics(bg)
    # Plasma validity
    pl = run_plasma_checks(bg, float(1e4 * bg.h))

    summary["part_D_vbc"] = dict(
        sig_vbc_1090_kms=float(sv["sig_vbc_kms"]),
        k_peak_vbc_Mpc=float(sv["k_peak_Mpc"]),
        k_hMpc=k_h_vbc.tolist(),
        Q_pre1090_at_10hkpc=float(Q_pre1090),
        Q_dxe_vbc0_z10=dv_prod["Q_vbc0"][:, -1].tolist(),
        Q_dxe_vbc_avg_z10=dv_prod["Q_vbc_avg"][:, -1].tolist(),
        Q_dxe_vbc_1sig_z10=dv_prod["Q_vbc_1sig"][:, -1].tolist(),
        Q_dxe_vbc_avg_z100=dv_prod["Q_vbc_avg"][:, int(np.argmin(np.abs(dv_prod["z_grid"] - 100.0)))].tolist(),
        Qb_T_vbc0_z10=bv_T["Qb_vbc0"][:, -1].tolist(),
        Qb_T_vbc1s_z10=bv_T["Qb_vbc1s"][:, -1].tolist(),
        Qb_T_vbc_avg_z10=bv_T["Qb_avg"][:, -1].tolist(),
        Qb_T_vbc_avg_z30=bv_T["Qb_avg"][:, jb30].tolist(),
        Qb_F_vbc0_z10=bv_F["Qb_vbc0"][:, -1].tolist(),
        Qb_F_vbc1s_z10=bv_F["Qb_vbc1s"][:, -1].tolist(),
        Qb_F_vbc_avg_z10=bv_F["Qb_avg"][:, -1].tolist(),
    )
    summary["nonlinearity"] = nl["rows"]
    summary["plasma_validity"] = pl["rows"]

    # 7. Comprehensive Convergence Table (running ONE SIZE BEYOND relied-on settings!)
    print("\n=== 7. Convergence & Sensitivity Table (at k = 10 h/kpc = 6736 Mpc^-1, z=10) ===")
    k10 = np.array([1e4 * bg.h])
    conv = {}

    def rec(name, val_qt, val_qb):
        print(f"  {name:34s}: Qt(dxe=T)={val_qt:.4e} G | Qb(dxe=T)={val_qb:.4e} G")
        conv[name] = dict(Qt=float(val_qt), Qb=float(val_qb))

    # Reference values from prod_T (160 k, 240 z, 192x48 q,mu, cfl=0.08/0.006)
    rec("PROD (160k,240z,192x48,cfl=.08)", prod_T["Qt"][-1, -1], prod_T["Qb"][-1, -1])

    # (a) k_tab density: 100, 140, 200
    for nk_t in [100, 140, 200]:
        r = run_regime_II(bg, k10, n_ktab=nk_t, n_q=192, n_mu=48, cfl=0.08, dt_lna_max=0.006)
        rec(f"k_tab={nk_t}", r["Qt"][0, -1], r["Qb"][0, -1])

    # (b) (n_q, n_mu): (64,16), (128,32), (256,64)
    for nq, nm in [(64, 16), (128, 32), (256, 64)]:
        r = run_regime_II(bg, k10, n_ktab=160, n_q=nq, n_mu=nm, cfl=0.08, dt_lna_max=0.006)
        rec(f"quad=({nq},{nm})", r["Qt"][0, -1], r["Qb"][0, -1])

    # (c) nz: (15,60,50)=125, (45,180,160)=385
    for nz_tag, (nh, nr, nl_) in [("nz=125", (15, 60, 50)), ("nz=385", (45, 180, 160))]:
        r = run_regime_II(bg, k10, n_ktab=160, n_z_hi=nh, n_z_rec=nr, n_z_lo=nl_, n_q=192, n_mu=48)
        rec(nz_tag, r["Qt"][0, -1], r["Qb"][0, -1])

    # (d) ODE cfl / dt_lna_max
    for cfl_v, dlna_v in [(0.15, 0.012), (0.04, 0.003)]:
        r = run_regime_II(bg, k10, n_ktab=160, n_q=192, n_mu=48, cfl=cfl_v, dt_lna_max=dlna_v)
        rec(f"cfl={cfl_v},dlna={dlna_v}", r["Qt"][0, -1], r["Qb"][0, -1])

    # (e) lmax_g convergence (at k=0.5 Mpc^-1 for free-streaming, AND k=6736 Mpc^-1 for high-k!)
    lmax_conv = {}
    for lm in [40, 100, 300, 600, 1000]:
        r05 = solve_mode_fast(bg, 0.5, np.array([100.0]), lmax_g=lm, lmax_nu=25, cfl=0.08, dt_lna_max=0.006)
        lmax_conv[f"k0p5_lmax={lm}"] = dict(dg=float(r05["delta_g"][0]), vg=float(r05["v_g"][0]), Pi=float(r05["Pi_g"][0]), db=float(r05["delta_b"][0]))
        print(f"  lmax_g(k=0.5,z=100)={lm:4d}: dg={r05['delta_g'][0]:+.5e} vg={r05['v_g'][0]:+.5e} Pi={r05['Pi_g'][0]:+.5e} db={r05['delta_b'][0]:+.5f}")
    for lm in [30, 60, 150, 300]:
        r = run_regime_II(bg, k10, n_ktab=140, n_q=128, n_mu=32, lmax_g_fn=lambda k, L=lm: L)
        rec(f"lmax_g={lm} (all k)", r["Qt"][0, -1], r["Qb"][0, -1])

    # (f) z_max: 3e3, 3e4
    for zm in [3e3, 3e4]:
        r = run_regime_II(bg, k10, n_ktab=160, z_max=zm, n_q=192, n_mu=48)
        rec(f"z_max={zm:.0e}", r["Qt"][0, -1], r["Qb"][0, -1])

    # (g) Physics ablations: recomb_model, with_pol, n_s=1.0, baryon_pressure, metric
    for rmod in ["peebles", "recfast_nohe"]:
        bg_alt = CosmologyBackground(PLANCK2018, recomb_model=rmod)
        r = run_regime_II(bg_alt, k10, n_ktab=160, n_q=192, n_mu=48)
        rec(f"recomb={rmod}", r["Qt"][0, -1], r["Qb"][0, -1])
    r = run_regime_II(bg, k10, n_ktab=160, n_q=192, n_mu=48, with_pol=False)
    rec("with_pol=False", r["Qt"][0, -1], r["Qb"][0, -1])
    r = run_regime_II(bg, k10, n_ktab=160, n_q=192, n_mu=48, ns_override=1.0)
    rec("n_s=1.0", r["Qt"][0, -1], r["Qb"][0, -1])
    r = run_regime_II(bg, k10, n_ktab=160, n_q=192, n_mu=48, with_baryon_pressure=False)
    rec("baryon_pressure=False", r["Qt"][0, -1], r["Qb"][0, -1])
    r = run_regime_II(bg, k10, n_ktab=160, n_q=192, n_mu=48, include_metric=False)
    rec("include_metric=False", r["Qt"][0, -1], r["Qb"][0, -1])
    r = run_regime_II(bg, k10, n_ktab=160, n_q=192, n_mu=48, with_delta_xe=True, dxe_in_mag=False)
    rec("dxe_in_lin_only (no mag xe_s)", r["Qt"][0, -1], r["Qb"][0, -1])

    # (h) TH10 convergence in (n_v, n_mu)
    th10_conv = {}
    for nv, nm in [(6, 12), (8, 24), (10, 40), (14, 56)]:
        dv_c = hov.compute_dxe_vbc_nonperturbative(bg, k10, z_match=1090.0, z_end=10.0, sig_vbc_rec=sv["sig_vbc_c"], n_v=nv, n_mu=nm)
        print(f"  TH10 ({nv:2d},{nm:2d}): Q_avg={dv_c['Q_vbc_avg'][0,-1]:.4e} G | Q_1s={dv_c['Q_vbc_1sig'][0,-1]:.4e} G")
        th10_conv[f"nv={nv},nmu={nm}"] = dict(Q_avg=float(dv_c["Q_vbc_avg"][0, -1]), Q_1s=float(dv_c["Q_vbc_1sig"][0, -1]))

    summary["convergence"] = conv
    summary["lmax_k0p5_convergence"] = lmax_conv
    summary["th10_convergence"] = th10_conv
    summary["runtime_s"] = float(time.time() - t_start)

    # Save compact npz and json
    np.savez_compressed(
        out_dir / "results_data.npz",
        k_h_prod=k_h_prod, k_prod=k_prod, z_prod=zp,
        Qt_dxeT=prod_T["Qt"], Qs_dxeT=prod_T["Qs"], Qa_dxeT=prod_T["Qa"], Q2_dxeT=prod_T["Q2"], Qb_dxeT=prod_T["Qb"], Qtb_dxeT=prod_T["Qtb"],
        Qt_dxeF=prod_F["Qt"], Qb_dxeF=prod_F["Qb"],
        k_h_rd=k_h_rd, Qt_rd_fine=np.array(rd_conv["fine"]["end"]), Qpk_rd_fine=np.array(rd_conv["fine"]["peak_etaD"]),
        k_h_vbc=k_h_vbc, z_vbc=dv_prod["z_grid"],
        Q_dxe_vbc0=dv_prod["Q_vbc0"], Q_dxe_vbc_avg=dv_prod["Q_vbc_avg"], Q_dxe_vbc_1sig=dv_prod["Q_vbc_1sig"],
        Qb_T_vbc0=bv_T["Qb_vbc0"], Qb_T_vbc1s=bv_T["Qb_vbc1s"], Qb_T_vbc_avg=bv_T["Qb_avg"],
        Qb_F_vbc0=bv_F["Qb_vbc0"], Qb_F_vbc1s=bv_F["Qb_vbc1s"], Qb_F_vbc_avg=bv_F["Qb_avg"],
        z_bier_vbc=bv_T["z_grid"],
    )
    with open(out_dir / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL DONE in {time.time()-t_start:.1f}s -> saved results_data.npz & summary.json")


if __name__ == "__main__":
    main()
