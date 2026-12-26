"""
Quick diagnostic probe of BOTH regimes for k = 10 h/kpc (= 10^4 h/Mpc = 6736 Mpc^-1):
  1. Benchmark vs Saga et al. 2015 (WMAP9, n_s=1.0, z=1100 and z=500)
  2. Regime I: Pre-recombination RD (z = 1e8 -> 1e4) for k = 10..1e4 h/Mpc
  3. Regime II: Recombination + post-recombination (z = 1e4 -> 10) for k = 1e-2..1e4 h/Mpc
  4. Compare with/without delta_xe, Biermann, baryon pressure, and exact Harrison identity.
"""
from __future__ import annotations
import time
import numpy as np
from recomb import CosmologyBackground, PLANCK2018, WMAP9_SAGA, M_P_CGS, C_CGS, E_CGS, MPC_CM
from boltzmann_fast import solve_mode_fast
import mag_second_order as m2


def check_harrison_identity(bg: CosmologyBackground):
    """Verify a^2 B_y = -(m_b c / e) * a * k * v_{b,x}^{(2)} in fully ionized RD (x_e=1, p_e=0)."""
    k_tab = np.geomspace(1e-3, 1.0, 30)
    z_grid = np.geomspace(1e5, 5e3, 60)
    tab = m2.build_transfer_table(bg, k_tab, z_grid, lmax_nu=20, cfl=0.10, dt_lna_max=0.008)
    lnk0 = float(np.log(k_tab[0])); inv_dlnk = (len(k_tab) - 1) / float(np.log(k_tab[-1]) - lnk0)
    Hcal = bg.H_cal_of_a(tab["a"]); R = bg.R_b_of_a(tab["a"])
    kp = np.array([bg.kappa_prime_Mpc(x) for x in tab["a"]])
    xe = np.array([bg.x_e(x) for x in tab["a"]])
    Tb = np.array([bg.T_b(x) for x in tab["a"]])
    # In deep RD (z=1e5->5e3), He is ionized so x_e = 1 + 2*f_He, and rho_b/n_e = (1/(1-Y_p)) * m_p / x_e
    # Wait: check exact factor in C0 * R / kp:
    a0 = tab["a"][-1]
    C0_a0 = bg.mass_ratio_factor * bg.E_drag_pref0_G * a0 ** (-2)
    lhs = C0_a0 * (R[-1] / kp[-1])
    rho_b_cgs = bg.rho_b0_g * a0 ** (-3)
    n_e_cgs = bg.n_H0 * a0 ** (-3) * xe[-1]
    rhs = bg.mass_ratio_factor * (rho_b_cgs / n_e_cgs) * C_CGS ** 2 / (E_CGS * MPC_CM) * a0
    print(f"[Harrison Identity] C0*R/kp = {lhs:.8e} G vs (rho_b/n_e)c^2/(e Mpc)*a = {rhs:.8e} G | ratio = {lhs/rhs:.8f}")
    # Also check: in dB/deta = +k * C0 * bracket, with bracket = (R/kp)*(dot vb + H vb) = (R/(a*kp))*d(a*vb)/deta
    # => B(eta) = (C0*R/(a*kp)) * a * k * vb (since C0*R/(a*kp) is constant when x_e=const!).
    # Verify numerically on one triangle (k=0.3, k1=0.25, q=0.1, mu2=0.1)!
    k, q, mu2 = 0.3, 0.1, 0.1
    k1 = np.sqrt(k * k + q * q - 2 * k * q * mu2); mu1 = (k - q * mu2) / k1
    # Check using inline loop storing vb_vec
    Tt, Ts, Ta, T2, Tbi = m2._triangle_kernels_time_series(
        k, k1, q, mu1, np.log(k1), np.log(q), lnk0, inv_dlnk,
        tab["eta"], tab["a"], Hcal, R, kp, xe, Tb,
        bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
        tab["phi"], tab["psi"], tab["delta_b"], tab["v_b"], tab["delta_Tb"], tab["delta_xe"],
        tab["delta_g"], tab["v_g"], tab["Pi_g"], tab["dv_gb"],
        True, False, False, 0,
    )
    print(f"  Deep RD cancellation at z=1e4 (k=0.3, q=0.1): Tt={Tt[-1]:+.3e} | Ts={Ts[-1]:+.3e} Ta={Ta[-1]:+.3e} T2={T2[-1]:+.3e} | cancel={(abs(Tt[-1])/max(abs(Ta[-1]),abs(Ts[-1]))):.3e}")


def check_saga_benchmark():
    print("\n=== BENCHMARK 2: WMAP9 n_s=1.0 (Saga et al. 2015, z=1100, B_rec~5e-24 G at k=0.5 h/Mpc) ===")
    bg = CosmologyBackground(WMAP9_SAGA)
    k_tab = np.geomspace(1e-3, 100.0, 90)
    z_grid = np.concatenate([
        np.geomspace(1e6, 2500.0, 50, endpoint=False),
        np.linspace(2500.0, 500.0, 120),
    ])
    t0 = time.time()
    tab = m2.build_transfer_table(bg, k_tab, z_grid, lmax_nu=25, cfl=0.10, dt_lna_max=0.008)
    print(f"  WMAP9 transfer table built in {time.time()-t0:.2f}s")
    lnk0 = float(np.log(k_tab[0])); inv_dlnk = (len(k_tab) - 1) / float(np.log(k_tab[-1]) - lnk0)
    k_h = np.array([0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0, 30.0])
    k_eval = k_h * bg.h
    Hcal = bg.H_cal_of_a(tab["a"]); R = bg.R_b_of_a(tab["a"])
    kp = np.array([bg.kappa_prime_Mpc(x) for x in tab["a"]])
    xe = np.array([bg.x_e(x) for x in tab["a"]]); Tb = np.array([bg.T_b(x) for x in tab["a"]])
    iz11 = int(np.argmin(np.abs(z_grid - 1100.0))); iz5 = int(np.argmin(np.abs(z_grid - 500.0)))
    for label, m2_flag in [("Exact 2-fluid (dxe=F)", 0), ("1st-order prod only", 2), ("Saga Eq.(88) check", 1)]:
        Qt, Qs, Qa, Q2, Qb, _ = m2.compute_QB_spectrum_jit(
            k_eval, k_tab, lnk0, inv_dlnk, tab["eta"], tab["a"], Hcal, R, kp, xe, Tb,
            bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
            bg.A_s, bg.n_s, bg.k_pivot,
            tab["phi"], tab["psi"], tab["delta_b"], tab["v_b"], tab["delta_Tb"], tab["delta_xe"],
            tab["delta_g"], tab["v_g"], tab["Pi_g"], tab["dv_gb"],
            k_tab[0], k_tab[-1], 80, 28, True, False, False, m2_flag,
        )
        print(f"  [{label}] (z=1100, physical B_rec = Q * 1101^2):")
        for ik, kh in enumerate(k_h):
            print(f"    k={kh:5.2f} h/Mpc: B_rec={Qt[ik,iz11]*1101**2:.3e} G (Q_com={Qt[ik,iz11]:.3e}) | "
                  f"Bs={Qs[ik,iz11]*1101**2:.2e} Ba={Qa[ik,iz11]*1101**2:.2e} B2={Q2[ik,iz11]*1101**2:.2e} | Q_com(z=500)={Qt[ik,iz5]:.2e}")


def probe_regime_I_and_II():
    print("\n=== PROBE REGIME I (RD z=1e8 -> 1e4) FOR k = 10..1e4 h/Mpc ===")
    bg = CosmologyBackground(PLANCK2018)
    k_tab_rd = np.geomspace(1.0, 4e4, 80)
    z_rd = np.geomspace(1e8, 1e4, 160)
    t0 = time.time()
    # In deep RD (z>=1e4), photons are tight-coupled above k_D(z); small lmax_g=30 suffices!
    tab_rd = m2.build_transfer_table(bg, k_tab_rd, z_rd, lmax_g_fn=lambda k: 40, lmax_nu=20, cfl=0.15, dt_lna_max=0.015)
    print(f"  RD transfer table built in {time.time()-t0:.2f}s")
    lnk0 = float(np.log(k_tab_rd[0])); inv_dlnk = (len(k_tab_rd) - 1) / float(np.log(k_tab_rd[-1]) - lnk0)
    k_h = np.array([10.0, 100.0, 1000.0, 5000.0, 10000.0])
    k_eval = k_h * bg.h
    Hcal = bg.H_cal_of_a(tab_rd["a"]); R = bg.R_b_of_a(tab_rd["a"])
    kp = np.array([bg.kappa_prime_Mpc(x) for x in tab_rd["a"]])
    xe = np.array([bg.x_e(x) for x in tab_rd["a"]]); Tb = np.array([bg.T_b(x) for x in tab_rd["a"]])
    for label, m2_flag in [("Exact 2-fluid RD", 0), ("1st-order prod only RD", 2), ("Saga Eq.(88) RD", 1)]:
        Qt, Qs, Qa, Q2, Qb, _ = m2.compute_QB_spectrum_jit(
            k_eval, k_tab_rd, lnk0, inv_dlnk, tab_rd["eta"], tab_rd["a"], Hcal, R, kp, xe, Tb,
            bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
            bg.A_s, bg.n_s, bg.k_pivot,
            tab_rd["phi"], tab_rd["psi"], tab_rd["delta_b"], tab_rd["v_b"], tab_rd["delta_Tb"], tab_rd["delta_xe"],
            tab_rd["delta_g"], tab_rd["v_g"], tab_rd["Pi_g"], tab_rd["dv_gb"],
            k_tab_rd[0], k_tab_rd[-1], 80, 28, True, False, True, m2_flag,
        )
        print(f"  [{label}] at z=1e4 (comoving a^2 B_phys [G]):")
        for ik, kh in enumerate(k_h):
            print(f"    k={kh:7.0f} h/Mpc: Qt={Qt[ik,-1]:.3e} (Qs={Qs[ik,-1]:.2e} Qa={Qa[ik,-1]:.2e} Q2={Q2[ik,-1]:.2e} Qb={Qb[ik,-1]:.2e})")
        sl = np.log(Qt[-1, -1] / Qt[-3, -1]) / np.log(k_h[-1] / k_h[-3])
        print(f"    RD slope (1e3..1e4 h/Mpc) = {sl:.3f}")

    print("\n=== PROBE REGIME II (z=1e4 -> 10) FOR k = 1e-1..1e4 h/Mpc ===")
    k_tab2 = np.concatenate([
        np.geomspace(1e-4, 3.0, 70, endpoint=False),
        np.geomspace(3.0, 3e4, 60),
    ])
    # Wait: _interp_col_logk assumes uniform log(k) grid! Use single uniform geomspace!
    k_tab2 = np.geomspace(1e-4, 3e4, 140)
    z_2 = np.concatenate([
        np.geomspace(1e4, 2200.0, 30, endpoint=False),
        np.linspace(2200.0, 700.0, 100, endpoint=False),
        np.geomspace(700.0, 10.0, 80),
    ])
    t0 = time.time()
    tab2 = m2.build_transfer_table(bg, k_tab2, z_2, lmax_nu=25, cfl=0.10, dt_lna_max=0.008)
    print(f"  Regime II transfer table built in {time.time()-t0:.2f}s")
    lnk0 = float(np.log(k_tab2[0])); inv_dlnk = (len(k_tab2) - 1) / float(np.log(k_tab2[-1]) - lnk0)
    k_h2 = np.array([0.1, 0.5, 1.0, 10.0, 100.0, 1000.0, 3000.0, 10000.0])
    k_eval2 = k_h2 * bg.h
    Hcal = bg.H_cal_of_a(tab2["a"]); R = bg.R_b_of_a(tab2["a"])
    kp = np.array([bg.kappa_prime_Mpc(x) for x in tab2["a"]])
    xe = np.array([bg.x_e(x) for x in tab2["a"]]); Tb = np.array([bg.T_b(x) for x in tab2["a"]])
    iz11 = int(np.argmin(np.abs(z_2 - 1100.0))); iz100 = int(np.argmin(np.abs(z_2 - 100.0))); iz10 = int(np.argmin(np.abs(z_2 - 10.0)))
    for label, dxe_f in [("dxe=False", False), ("dxe=True", True)]:
        Qt, Qs, Qa, Q2, Qb, Qtb = m2.compute_QB_spectrum_jit(
            k_eval2, k_tab2, lnk0, inv_dlnk, tab2["eta"], tab2["a"], Hcal, R, kp, xe, Tb,
            bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
            bg.A_s, bg.n_s, bg.k_pivot,
            tab2["phi"], tab2["psi"], tab2["delta_b"], tab2["v_b"], tab2["delta_Tb"], tab2["delta_xe"],
            tab2["delta_g"], tab2["v_g"], tab2["Pi_g"], tab2["dv_gb"],
            k_tab2[0], k_tab2[-1], 128, 32, True, dxe_f, True, 0,
        )
        print(f"  [Regime II, {label}] (comoving a^2 B_phys [G]):")
        for ik, kh in enumerate(k_h2):
            print(f"    k={kh:7.1f} h/Mpc: z=1100 Qt={Qt[ik,iz11]:.2e} | z=100 Qt={Qt[ik,iz100]:.2e} | z=10 Qt={Qt[ik,iz10]:.3e} (Qs={Qs[ik,iz10]:.2e} Qa={Qa[ik,iz10]:.2e} Q2={Q2[ik,iz10]:.2e} Qb={Qb[ik,iz10]:.2e})")


if __name__ == "__main__":
    bg_p = CosmologyBackground(PLANCK2018)
    check_harrison_identity(bg_p)
    check_saga_benchmark()
    probe_regime_I_and_II()
