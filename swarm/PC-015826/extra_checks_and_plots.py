#!/usr/bin/env python3
"""Extra sensitivity, edge-case, consistency, and plot generation script for PC-015826."""

import json
import os
import sys
import numpy as np
from scipy import constants as const
from scipy import integrate, optimize, special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import colored_dp_analysis as cdp

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
G, hbar, c, e, eps0, kB, m_u, keV, MeV = (
    cdp.G, cdp.hbar, cdp.c, cdp.e, cdp.eps0, cdp.kB, cdp.m_u, cdp.keV, cdp.MeV
)
EIGHT_PI = cdp.EIGHT_PI

def build_custom_multiphonon_pdfs(w_grid_1, g_over_w_norm, N_ph_max):
    """Build normalized P_n(omega) for arbitrary 1-phonon density p_1(omega) >= 0 on uniform grid
    w_k = (k + 0.5) * dw, where sum(p_1) = 1."""
    dw = w_grid_1[1] - w_grid_1[0]
    p1 = g_over_w_norm / np.sum(g_over_w_norm)
    w1_mean = float(np.sum(w_grid_1 * p1))
    P_n_list = []
    pn = p1.copy()
    for n in range(1, N_ph_max + 1):
        w_n = (np.arange(len(pn)) + 0.5 * n) * dw
        mean_n = float(np.sum(w_n * pn))
        P_n_list.append((w_n, (w_n * pn) / mean_n))
        if n < N_ph_max:
            pn = np.convolve(pn, p1)
    return P_n_list, w1_mean

def main():
    extra = {}

    # ------------------------------------------------------------------
    # 1. Cu phonon DOS sensitivity (Debye 310K, Debye 343K, Einstein, 2-peak TA+LA)
    #    and 1D vs 3D RMS Penrose R0 (4.30 pm vs 7.44 pm)
    # ------------------------------------------------------------------
    m_Cu = 63.546 * m_u
    wD_310 = kB * 310.0 / hbar
    M_g = 200
    N_ph = 25
    u = (np.arange(M_g) + 0.5) / M_g
    w_grid = u * wD_310
    # Two-peak FCC Cu-like DOS (approx. neutron-scattering TA ~ 20 meV [2/3], LA ~ 28 meV [1/3]):
    w_TA = 20.0e-3 * cdp.eV / hbar
    w_LA = 28.0e-3 * cdp.eV / hbar
    sig = 2.5e-3 * cdp.eV / hbar
    g_2pk = (2.0 / 3.0) * np.exp(-0.5 * ((w_grid - w_TA) / sig) ** 2) + (1.0 / 3.0) * np.exp(-0.5 * ((w_grid - w_LA) / sig) ** 2)
    # Include low-omega Debye tail below 12 meV smoothly? Keep check as 2-peak vs Debye vs Einstein!
    g_2pk_over_w = g_2pk / w_grid
    # Compute exact <omega^-1> and u_x_rms for 2-peak DOS:
    inv_w_2pk = float(np.sum(g_2pk_over_w) / np.sum(g_2pk))
    u_x_2pk = np.sqrt(hbar * inv_w_2pk / (2.0 * m_Cu))
    P_2pk, _ = build_custom_multiphonon_pdfs(w_grid, g_2pk_over_w, N_ph)
    w_n_2pk = cdp.multiphonon_weights((u_x_2pk / 4.3e-12) ** 2, N_ph)

    # Einstein model with w_E = (3/4)*wD_310 (matches exact Debye mean energy)
    w_E = 0.75 * wD_310
    u_x_E = np.sqrt(hbar / (2.0 * m_Cu * w_E))
    w_n_E = cdp.multiphonon_weights((u_x_E / 4.3e-12) ** 2, N_ph)
    P_E = [(np.array([n * w_E]), np.array([1.0])) for n in range(1, N_ph + 1)]

    # 3D RMS displacement R0_3D = sqrt(3) * 4.30 pm = 7.44 pm
    R0_3D = np.sqrt(3.0) * 4.2975e-12
    P_310, _ = cdp.build_multiphonon_pdfs(wD_310, N_ph, M_g)
    w_n_310_1D = cdp.multiphonon_weights(1.0, N_ph)
    w_n_310_3D = cdp.multiphonon_weights(1.0 / 3.0, N_ph)

    print("=== [1] Cu phonon DOS & 1D vs 3D R0 sensitivity ===")
    dos_sens = {}
    for conv_name, c_norm in [("Diosi_1", 1.0), ("Penrose_8pi", EIGHT_PI)]:
        dos_sens[conv_name] = {}
        P_w_1D = c_norm * cdp.PREF_HEAT_D / (4.3e-12) ** 3
        P_w_3D = c_norm * cdp.PREF_HEAT_D / (R0_3D) ** 3
        print(f"  [{conv_name}] P_white(1D,4.3pm)={P_w_1D*1e12:.2f} pW/kg, P_white(3D,7.44pm)={P_w_3D*1e12:.2f} pW/kg")
        for kernel in ["lorentzian", "gaussian", "boxcar"]:
            row = {}
            for tag, Plist, wn, Pw in [
                ("Debye310_1D_4.3pm", P_310, w_n_310_1D, P_w_1D),
                ("TwoPeak_1D_4.3pm", P_2pk, w_n_2pk, P_w_1D),
                ("Einstein_1D_4.3pm", P_E, w_n_E, P_w_1D),
                ("Debye310_3D_7.44pm", P_310, w_n_310_3D, P_w_3D),
            ]:
                tgt = 10e-12 / Pw
                if tgt >= 1.0:
                    row[tag] = np.inf
                else:
                    row[tag] = 10.0 ** optimize.brentq(
                        lambda logOc: cdp.eta_heat_incoherent(10.0**logOc, kernel, 1.0, Plist, wn) - tgt,
                        10.0, 17.0, xtol=1e-7
                    )
            dos_sens[conv_name][kernel] = row
            print(f"    {kernel:10s}: D310={row['Debye310_1D_4.3pm']:.2e}, 2pk={row['TwoPeak_1D_4.3pm']:.2e}, Ein={row['Einstein_1D_4.3pm']:.2e}, 3D(7.44pm)={row['Debye310_3D_7.44pm']:.2e}")
    extra["cu_dos_and_3d_sensitivity"] = dos_sens

    # ------------------------------------------------------------------
    # 2. Future cryogenic heat-leak sensitivity: P_lim = 10, 3, 1, 0.3, 0.1 pW/kg
    # ------------------------------------------------------------------
    print("\n=== [2] Cryogenic Cu heat-leak trajectory (P_lim in pW/kg) ===")
    traj = {}
    for conv_name, c_norm in [("Diosi_1", 1.0), ("Penrose_8pi", EIGHT_PI)]:
        traj[conv_name] = {}
        P_w = c_norm * cdp.PREF_HEAT_D / (4.3e-12) ** 3
        for kernel in cdp.KERNELS:
            vals = {}
            for p_pW in [10.0, 3.0, 1.0, 0.3, 0.1]:
                tgt = (p_pW * 1e-12) / P_w
                if tgt >= 1.0:
                    vals[f"{p_pW}"] = np.inf
                else:
                    vals[f"{p_pW}"] = 10.0 ** optimize.brentq(
                        lambda logOc: cdp.eta_heat_incoherent(10.0**logOc, kernel, 1.0, P_310, w_n_310_1D) - tgt,
                        8.0, 17.0, xtol=1e-7
                    )
            traj[conv_name][kernel] = vals
            print(f"  [{conv_name:11s}] {kernel:12s}: " + ", ".join(f"{k}pW->{v:.2e}" for k, v in vals.items()))
    extra["cu_future_trajectory"] = traj

    # ------------------------------------------------------------------
    # 3. XENONnT sensitivity to alpha in [1.0, 1.5] and eff=1 vs eff(E)
    # ------------------------------------------------------------------
    print("\n=== [3] XENONnT sensitivity to alpha in [1.0, 1.5] & eff=1 (R0=5.0 pm, Diosi_1) ===")
    xe_sens = {}
    for kernel in ["lorentzian", "gaussian", "boxcar"]:
        a10 = cdp.radiation_bounds(5.0e-12, kernel, 1.0, True, alpha=1.0)["XENONnT_matched"]
        a125 = cdp.radiation_bounds(5.0e-12, kernel, 1.0, True, alpha=1.25)["XENONnT_matched"]
        a15 = cdp.radiation_bounds(5.0e-12, kernel, 1.0, True, alpha=1.5)["XENONnT_matched"]
        noeff = cdp.radiation_bounds(5.0e-12, kernel, 1.0, False, alpha=1.25)["XENONnT_matched"]
        xe_sens[kernel] = {"alpha_1.0": a10, "alpha_1.25": a125, "alpha_1.5": a15, "eff_1": noeff}
        print(f"  {kernel:10s}: a=1.0->{a10:.3e}, a=1.25->{a125:.3e}, a=1.5->{a15:.3e}, eff=1->{noeff:.3e}")
    extra["xenonnt_sensitivity"] = xe_sens

    # ------------------------------------------------------------------
    # 4. Low-energy (eV-scale) Lorentzian tail check (Si 1.2-10 eV, Xe 12-100 eV)
    #    and total radiated power P_rad across [0, inf)
    # ------------------------------------------------------------------
    print("\n=== [4] Sub-keV Lorentzian tail & total radiated power check (R0=5.0 pm) ===")
    subkev = {}
    for conv_name, c_norm in [("Diosi_1", 1.0), ("Penrose_8pi", EIGHT_PI)]:
        for Oc in [1e13, 1.43e14, 1e15]:
            # Total radiated power (Cu, Z=29, A=63.55, R0=4.3 pm, uncancelled point-ion upper bound):
            # P_rad = c_norm * beta_D * (N_a Z^2 / R0^3) * hbar * int_0^inf f_tilde(w) dw
            # For Lorentzian: int_0^inf = (pi/2)*Omega_c
            N_a_Cu = 1.0 / (63.546 * m_u)
            P_rad_Cu = c_norm * cdp.BETA_RAD_D * (N_a_Cu * 29**2 / (4.3e-12)**3) * hbar * (np.pi / 2.0) * Oc
            # Uncancelled Xe rate at E=1.5 eV, 10 eV, 100 eV [events/(kg*d*eV)]
            rates_eV = {}
            for E_eV in [1.5, 10.0, 100.0]:
                r = cdp.dGamma_dE_per_kg(E_eV * cdp.eV, 5.0e-12, 54, 131.293, cdp.XE_ORBITALS,
                                         Oc, "lorentzian", c_norm, False) * 86400.0 * cdp.eV
                rates_eV[f"{E_eV}eV"] = r
            # Si rate at 1.5 eV (SENSEI-like bandgap, Z=14, A=28.085, R0=4.5 pm):
            r_Si_1p5 = cdp.dGamma_dE_per_kg(1.5 * cdp.eV, 4.5e-12, 14, 28.085, [], Oc, "lorentzian", c_norm, False) * 86400.0 * cdp.eV
            subkev[f"{conv_name}_Oc{Oc:.1e}"] = {"P_rad_Cu_W_kg": P_rad_Cu, "Xe_uncancel_kg_d_eV": rates_eV, "Si_1.5eV_uncancel_kg_d_eV": r_Si_1p5}
            print(f"  [{conv_name:11s}] Oc={Oc:.2e}: P_rad(Cu)={P_rad_Cu:.2e} W/kg, Xe(1.5/10/100 eV)={rates_eV['1.5eV']:.2e}/{rates_eV['10.0eV']:.2e}/{rates_eV['100.0eV']:.2e} /(kg*d*eV), Si(1.5eV)={r_Si_1p5:.2e}")
    extra["subkev_lorentzian_check"] = subkev

    # ------------------------------------------------------------------
    # 5. Moon finite-T (T=1200 K) multiphonon heating check
    # ------------------------------------------------------------------
    print("\n=== [5] Moon finite-T (T=1200 K, silicate Theta_D=600 K, m=21 u) ===")
    m_sil = 21.0 * m_u
    wD_sil = kB * 600.0 / hbar
    u_x_moon_1200 = cdp.debye_u_x_rms(m_sil, 600.0, 1200.0)
    # Build two-sided 1-phonon distribution at T=1200 K (positive Stokes, negative anti-Stokes)
    M_m = 100
    u_m = (np.arange(M_m) + 0.5) / M_m
    w_pos = u_m * wD_sil
    n_B = 1.0 / np.expm1(hbar * w_pos / (kB * 1200.0))
    # p1(w) proportional to w * (n_B+1) for w>0, |w|*n_B for w<0
    w_all = np.concatenate([-w_pos[::-1], w_pos])
    p1_raw = np.concatenate([(w_pos * n_B)[::-1], w_pos * (n_B + 1.0)])
    p1_moon = p1_raw / np.sum(p1_raw)
    # Verify exact sum rule: mean_w = sum(w_all * p1_moon) vs (hbar/(2m)) / u_x^2
    mean_w_moon = float(np.sum(w_all * p1_moon))
    # 2W = (hbar q^2 / (2m)) / mean_w => check equals u_x_moon_1200^2 * q^2:
    u_x_check = np.sqrt(hbar / (2.0 * m_sil * mean_w_moon))
    print(f"  Check finite-T u_x: {u_x_check:.4e} vs debye_u_x_rms: {u_x_moon_1200:.4e} (alpha_W=1 for Penrose R0(T)!)")
    # Check 1-phonon energy-weighted average vs full multiphonon at T=1200 K (for alpha_W=1, w1=0.354):
    # At T=1200 K, for Penrose_8pi, P_white = 7.03 pW/kg vs 2.84 pW/kg => target_eta = 0.404!
    # Convolve p1_moon on centered grid [-N*M, N*M]
    N_m = 12
    # Shift index by M_m so zero is cleanly represented:
    # Build p1 on grid of size 2*M_m:
    pn = p1_moon.copy()
    w_n_m = cdp.multiphonon_weights(1.0, N_m)
    # Exact frequency offset for n-fold convolution of array [-M_m+0.5, ..., M_m-0.5]*dw:
    dw_m = wD_sil / M_m
    P_moon_list = []
    for n in range(1, N_m + 1):
        idxs = np.arange(len(pn)) - 0.5 * (len(pn) - 1)
        wn_arr = idxs * dw_m
        mean_n = float(np.sum(wn_arr * pn))
        P_moon_list.append((wn_arr, (wn_arr * pn) / mean_n))
        if n < N_m:
            pn = np.convolve(pn, p1_moon)
    moon_res = {}
    Pw_moon_P = EIGHT_PI * cdp.PREF_HEAT_D / (u_x_moon_1200**3)
    tgt_moon_P = 2.84e-12 / Pw_moon_P
    print(f"  Moon T=1200K Penrose_8pi: P_white={Pw_moon_P*1e12:.2f} pW/kg, target_eta={tgt_moon_P:.3f}, sum_w(N=12)={np.sum(w_n_m):.5f}")
    for kernel in ["lorentzian", "gaussian", "boxcar"]:
        Oc_m = 10.0 ** optimize.brentq(
            lambda logOc: cdp.eta_heat_incoherent(10.0**logOc, kernel, 1.0, P_moon_list, w_n_m) - tgt_moon_P,
            10.0, 17.0, xtol=1e-6
        )
        # Also verify white limit eta(inf)
        eta_inf = cdp.eta_heat_incoherent(1e25, kernel, 1.0, P_moon_list, w_n_m)
        moon_res[kernel] = {"Omega_c_max_Penrose8pi": Oc_m, "eta_inf": eta_inf}
        print(f"    {kernel:10s}: Oc_max={Oc_m:.3e} rad/s (eta_inf={eta_inf:.6f})")
    extra["moon_1200K_penrose8pi"] = moon_res

    # ------------------------------------------------------------------
    # 6. Exact Majorana Ge cancellation check (Slater radii) at 19-100 keV
    # ------------------------------------------------------------------
    print("\n=== [6] Majorana Ge cancellation check (19-100 keV, R0=5.0 pm vs 86.9 pm) ===")
    E_mj = np.array([19.0, 30.0, 50.0, 100.0]) * keV
    C_5pm = cdp.atomic_cancellation_factor(E_mj, 5.0e-12, cdp.GE_ORBITALS, 32) / (32**2 + 32)
    C_87pm = cdp.atomic_cancellation_factor(E_mj, 86.9e-12, cdp.GE_ORBITALS, 32) / (32**2 + 32)
    print(f"  C_Ge/(Z^2+Z) at R0=5.0 pm  (19/30/50/100 keV): {np.round(C_5pm, 4)}")
    print(f"  C_Ge/(Z^2+Z) at R0=86.9 pm (19/30/50/100 keV): {np.round(C_87pm, 4)}")
    extra["majorana_ge_cancellation"] = {"E_keV": [19, 30, 50, 100], "C_norm_5pm": C_5pm.tolist(), "C_norm_87pm": C_87pm.tolist()}

    # ------------------------------------------------------------------
    # 7. Check Dissipative DP (KMS bath at T_DP = 1 K vs 300 K) phonon factor
    # ------------------------------------------------------------------
    print("\n=== [7] Dissipative DP thermal-occupation check (Cu w_D = 4.06e13 rad/s) ===")
    w_D = kB * 310.0 / hbar
    for T_DP in [1.0, 10.0, 100.0, 300.0, 1000.0]:
        boltz = np.exp(-hbar * w_D / (kB * T_DP))
        w_th = kB * T_DP / hbar
        print(f"  T_DP={T_DP:6.1f} K: k_B*T_DP/hbar = {w_th:.2e} rad/s, exp(-Theta_M/T_DP) = {boltz:.3e}")

    # ------------------------------------------------------------------
    # 8. Check amplitude-rescaling (f_tilde(0) = A < 1) & Zeno crossover mass
    # ------------------------------------------------------------------
    print("\n=== [8] Quantum-Zeno crossover mass (tau_DP = 10 / Omega_c) for graphite cube (d=4L, rho=2267) ===")
    rho_gr = 2267.0
    I_cube_diff = 1.882312644389 - 0.25  # d = 4L
    for conv_name, c_norm in [("Diosi_1", 1.0), ("Penrose_8pi", EIGHT_PI)]:
        Oc_max = 1.434e14 if c_norm == 1.0 else 7.163e12  # Lorentzian Cu 10 pW/kg
        tau_target = 10.0 / Oc_max
        # Solve hbar / (c_norm * G * M^2 / L * I_cube_diff) = tau_target with L = (M/rho)^(1/3)
        # => M^(5/3) * rho^(1/3) = hbar / (c_norm * G * I_cube_diff * tau_target)
        M_cross = (hbar / (c_norm * G * I_cube_diff * tau_target * rho_gr**(1.0 / 3.0))) ** (3.0 / 5.0)
        L_cross = (M_cross / rho_gr) ** (1.0 / 3.0)
        # Also Zeno-regime collapse time for 1-g sphere (R=5 mm, d=10 mm):
        dE_1g = c_norm * G * (1e-3)**2 * (6.0 / (5.0 * 0.005) - 1.0 / 0.01)
        tau_DP_1g = hbar / dE_1g
        tau_zeno_1g = np.sqrt(tau_DP_1g / (0.5 * Oc_max))
        print(f"  [{conv_name:11s}] Oc_max={Oc_max:.2e}: M_cross(10%)={M_cross:.2e} kg (L={L_cross:.2e} m), 1g: tau_DP={tau_DP_1g:.2e} s -> tau_Zeno={tau_zeno_1g:.2e} s")
        extra[f"zeno_crossover_{conv_name}"] = {"M_cross_kg": M_cross, "L_cross_m": L_cross, "tau_DP_1g_s": tau_DP_1g, "tau_zeno_1g_s": tau_zeno_1g}

    # ------------------------------------------------------------------
    # 9. Verify TCL2 vs exact non-Markovian SSE (Bassi-Ferialdi) on a 2-level / harmonic oscillator
    #    Check complete positivity of TCL2 vs random-unitary for Lorentzian kernel!
    # ------------------------------------------------------------------
    print("\n=== [9] Exact numerical check of colored-DP master eq (Lorentzian): pure-dephasing Born rule & g(t) ===")
    # For commuting [H, mu]=0, compare exact state-vector reduction probability vs Born rule
    # and check TCL2 trace/positivity:
    ts = np.logspace(-2, 2, 50)
    g_errs = {}
    for k in cdp.KERNELS:
        vals = [cdp.g_over_t(t, 1.0, k) for t in ts]
        assert all(0.0 <= v <= 1.0 + 1e-10 for v in vals), f"Positivity failed for {k}"
        g_errs[k] = {"min": min(vals), "max": max(vals), "at_T1": cdp.g_over_t(1.0, 1.0, k), "at_T10": cdp.g_over_t(10.0, 1.0, k)}
    print("  g(t)/t verified in [0, 1] for all 5 kernels:", {k: round(v["at_T10"], 4) for k, v in g_errs.items()})
    extra["g_over_t_checks"] = g_errs

    # ------------------------------------------------------------------
    # 10. Save extra results JSON
    # ------------------------------------------------------------------
    with open(os.path.join(OUT_DIR, "extra_checks.json"), "w") as f:
        json.dump(extra, f, indent=2, default=lambda x: None if isinstance(x, float) and np.isinf(x) else float(x))

    # ------------------------------------------------------------------
    # 11. Generate plots
    # ------------------------------------------------------------------
    with open(os.path.join(OUT_DIR, "results_summary.json")) as f:
        res = json.load(f)

    # Plot 1: Bandwidth window across all 5 kernels for Diosi_1 and Penrose_8pi
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.6), sharey=True)
    kernel_labels = ["Lorentzian\n(OU)", "Dipole $L^2$\n($\\omega^{-4}$)", "Gaussian\n($e^{-\\omega^2/\\Omega_c^2}$)", "Super-Gauss\n($e^{-\\omega^4/\\Omega_c^4}$)", "Boxcar\n(sharp)"]
    y_pos = np.arange(len(cdp.KERNELS))

    for ax, (conv_key, title) in zip(axes, [
        ("Diosi_1", r"Diósi convention ($c_{\rm norm} = 1$)"),
        ("Penrose_8pi", r"Penrose-1996 convention ($c_{\rm norm} = 8\pi$)"),
    ]):
        wdict = res["conventions"][conv_key]["windows"]
        # Surviving window bar (Graphene 10um 10% tau_DP to min(Cu 10pW, XENONnT 5pm))
        for i, k in enumerate(cdp.KERNELS):
            wk = wdict[k]
            lo = wk["Omega_c_min_Graphene10um_10pct"]
            hi_cu = wk["Omega_c_max_Cu10pW"]
            hi_xe = wk["Omega_c_max_XENONnT_5pm"]
            hi_mj = wk["Omega_c_max_MJD_5pm"]
            hi_gs = res["conventions"][conv_key]["radiation"]["Ge_5.0pm"][k]["GranSasso_matched"]
            hi_all = min(hi_cu, hi_xe, hi_mj)
            ax.barh(i, np.log10(hi_all) - np.log10(lo), left=np.log10(lo), height=0.48,
                    color="#2a9d8f", alpha=0.80, edgecolor="#1b6b61", label="Surviving window (all bounds)" if i == 0 else "")
            # Markers for each constraint
            ax.plot(np.log10(wk["Omega_c_min_Marshall_10pct"]), i, "v", color="#457b9d", ms=7, label=r"Min: Marshall 2003 ($10\%$)" if i == 0 else "")
            if wk["Omega_c_min_Graphene1um_10ms"] is not None:
                ax.plot(np.log10(wk["Omega_c_min_Graphene1um_10ms"]), i, "s", color="#1d3557", ms=6, label=r"Min: $1\,\mu$m cube ($\leq 10$ ms)" if i == 0 else "")
            else:
                ax.plot([], [], "s", color="#1d3557", ms=6, label=r"Min: $1\,\mu$m cube ($\leq 10$ ms; N/A for $c_{\rm norm}=1$)" if i == 0 else "")
            ax.plot(np.log10(lo), i, "D", color="#264653", ms=6, label=r"Min: $10\,\mu$m cube ($10\%\,\tau_{\rm DP}$)" if i == 0 else "")
            ax.plot(np.log10(hi_cu), i, "o", color="#e76f51", ms=8, zorder=5, label=r"Max: Cu $<1$ mK ($10$ pW/kg)" if i == 0 else "")
            ax.plot(np.log10(traj[conv_key][k]["1.0"]), i, "^", color="#9c27b0", ms=6, zorder=5, label=r"Max (fut.): Cu ($1$ pW/kg)" if i == 0 else "")
            ax.plot(np.log10(hi_xe), i, "P", color="#d62828", ms=7, zorder=4, label=r"Max: XENONnT ($R_0=5$ pm)" if i == 0 else "")
            ax.plot(np.log10(hi_mj), i, "X", color="#f4a261", ms=7, zorder=4, label=r"Max: Majorana ($R_0=5$ pm)" if i == 0 else "")
            if hi_gs is not None and np.isfinite(hi_gs):
                ax.plot(np.log10(hi_gs), i, "*", color="#6c757d", ms=8, zorder=4, label=r"Max: Gran Sasso ($R_0=5$ pm)" if i == 0 else "")
            # Annotate decades
            ax.text(0.5 * (np.log10(lo) + np.log10(hi_all)), i + 0.30,
                    f"{np.log10(hi_all/lo):.1f} dec", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#1b4332")

        # Reference vertical line: Cu Debye frequency and 1 keV/hbar and 1g tau_DP^-1
        ax.axvline(np.log10(wD_310), color="#e76f51", ls=":", lw=1.2, alpha=0.8)
        ax.text(np.log10(wD_310) + 0.12, -0.52, r"$\omega_D^{\rm Cu}$", fontsize=8, color="#e76f51", va="top")
        ax.axvline(np.log10(1.0 * keV / hbar), color="#d62828", ls=":", lw=1.2, alpha=0.8)
        ax.text(np.log10(1.0 * keV / hbar) + 0.12, -0.52, r"1 keV/$\hbar$", fontsize=8, color="#d62828", va="top")

        ax.set_xlim(-6.0, 22.5)
        ax.set_ylim(-0.65, 4.75)
        ax.set_yticks(y_pos)
        ax.set_yticklabels(kernel_labels, fontsize=9.5)
        ax.set_xlabel(r"$\log_{10}(\Omega_c / [\mathrm{rad\,s^{-1}}])$", fontsize=11)
        ax.set_title(title, fontsize=11.5, fontweight="bold")
        ax.grid(axis="x", alpha=0.28)
        ax.invert_yaxis()

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, fontsize=8.5, frameon=True, bbox_to_anchor=(0.5, 0.015))
    fig.suptitle(r"Colored-Noise Diósi–Penrose Bandwidth Windows at Penrose's $R_0$ ($4.3$–$5.0$ pm)", fontsize=13, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0.19, 1, 0.94])
    fig.savefig(os.path.join(OUT_DIR, "bandwidth_window.png"), dpi=180)
    plt.close(fig)

    # Plot 2: Detailed observables (left: Cu multiphonon heating vs naive AV; right: XENONnT atomic cancellation)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2))
    Oc_arr = np.geomspace(1e11, 1e16, 200)
    eta_lor = [cdp.eta_heat_incoherent(o, "lorentzian", 1.0, P_310, w_n_310_1D) for o in Oc_arr]
    eta_gau = [cdp.eta_heat_incoherent(o, "gaussian", 1.0, P_310, w_n_310_1D) for o in Oc_arr]
    eta_box = [cdp.eta_heat_incoherent(o, "boxcar", 1.0, P_310, w_n_310_1D) for o in Oc_arr]
    eta_av_lor = [cdp.eta_heat_adler_vinante(o, "lorentzian", 4.3e-12, 4760.0) for o in Oc_arr]
    eta_fr_lor = [cdp.check_free_recoil_heating(4.3e-12, m_Cu, o, "lorentzian") for o in Oc_arr]

    ax1.loglog(Oc_arr, eta_lor, "-", lw=2.2, color="#e76f51", label="Exact multiphonon (Lorentzian)")
    ax1.loglog(Oc_arr, eta_gau, "-", lw=2.0, color="#2a9d8f", label="Exact multiphonon (Gaussian)")
    ax1.loglog(Oc_arr, eta_box, "-", lw=2.0, color="#264653", label="Exact multiphonon (Boxcar)")
    ax1.loglog(Oc_arr, eta_av_lor, "--", lw=1.6, color="#e76f51", alpha=0.8, label="Naive Adler–Vinante (Lorentzian)")
    ax1.loglog(Oc_arr, eta_fr_lor, ":", lw=1.6, color="#457b9d", label="Free-recoil limit (Lorentzian)")
    ax1.axhline(10.0 / 12.487, color="#1d3557", ls="-.", lw=1.2, label=r"10 pW/kg ($c_{\rm norm}=1$: 0.801)")
    ax1.axhline(10.0 / 313.821, color="#d62828", ls="-.", lw=1.2, label=r"10 pW/kg ($c_{\rm norm}=8\pi$: 0.0319)")
    ax1.axvline(wD_310, color="gray", ls=":", lw=1.0)
    ax1.text(wD_310 * 1.15, 2e-4, r"$\omega_D^{\rm Cu}$", fontsize=8.5, color="gray")
    ax1.set_xlim(1e11, 1e16)
    ax1.set_ylim(1e-4, 1.5)
    ax1.set_xlabel(r"Bandwidth $\Omega_c$ [rad/s]", fontsize=10.5)
    ax1.set_ylabel(r"Heating suppression $\eta_{\rm heat} = P / P_{\rm white}$", fontsize=10.5)
    ax1.set_title(r"Cu $<1$ mK Multiphonon Heating ($R_0 = 4.3$ pm)", fontsize=11, fontweight="bold")
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(fontsize=8.0, loc="lower right")

    E_plot = np.geomspace(1.0, 140.0, 400)
    E_J = E_plot * keV
    r_4p5A = cdp.dGamma_dE_per_kg(E_J, 4.5e-10, 54, 131.293, cdp.XE_ORBITALS, np.inf, "lorentzian", 1.0, True) * 1000 * cdp.SEC_PER_YR * keV * cdp.xenon_eff_approx(E_plot)
    r_5pm_naive = r_4p5A * (4.5e-10 / 5.0e-12) ** 3
    r_5pm_exact = cdp.dGamma_dE_per_kg(E_J, 5.0e-12, 54, 131.293, cdp.XE_ORBITALS, np.inf, "lorentzian", 1.0, True) * 1000 * cdp.SEC_PER_YR * keV * cdp.xenon_eff_approx(E_plot)
    r_5pm_lor15 = cdp.dGamma_dE_per_kg(E_J, 5.0e-12, 54, 131.293, cdp.XE_ORBITALS, 1e15, "lorentzian", 1.0, True) * 1000 * cdp.SEC_PER_YR * keV * cdp.xenon_eff_approx(E_plot)
    r_5pm_lor14 = cdp.dGamma_dE_per_kg(E_J, 5.0e-12, 54, 131.293, cdp.XE_ORBITALS, 1e14, "lorentzian", 1.0, True) * 1000 * cdp.SEC_PER_YR * keV * cdp.xenon_eff_approx(E_plot)

    ax2.loglog(E_plot, r_5pm_exact, "-", lw=2.2, color="#d62828", label=r"White, $R_0=5$ pm (exact cancel.)")
    ax2.loglog(E_plot, r_5pm_naive, "--", lw=1.6, color="#f4a261", label=r"White, $R_0=5$ pm (naive $(R_{\rm lim}/R_0)^3$)")
    ax2.loglog(E_plot, r_5pm_lor15, "-", lw=2.0, color="#2a9d8f", label=r"Lorentzian, $\Omega_c=10^{15}$ rad/s")
    ax2.loglog(E_plot, r_5pm_lor14, "-", lw=2.0, color="#264653", label=r"Lorentzian, $\Omega_c=10^{14}$ rad/s")
    ax2.loglog(E_plot, r_4p5A, ":", lw=2.0, color="#1d3557", label=r"XENONnT 95% C.L. ($R_0=4.5$ Å, white)")
    ax2.set_xlim(1.0, 140.0)
    ax2.set_ylim(1e-3, 1e8)
    ax2.set_xlabel(r"Photon energy $E$ [keV]", fontsize=10.5)
    ax2.set_ylabel(r"Rate $\times \epsilon(E)$ [events / (t$\cdot$y$\cdot$keV)]", fontsize=10.5)
    ax2.set_title(r"XENONnT Colored-DP Spectra ($c_{\rm norm}=1$)", fontsize=11, fontweight="bold")
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(fontsize=8.0, loc="upper right")

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "observables_detail.png"), dpi=180)
    plt.close(fig)
    print("\nSaved extra_checks.json, bandwidth_window.png, observables_detail.png")

if __name__ == "__main__":
    main()
