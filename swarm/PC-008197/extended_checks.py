#!/usr/bin/env python3
"""
Extended sensitivity and verification audits for PC-008197.

Reproduces 8 targeted follow-up checks (~10 min on 1 CPU core, < 1.5 GB RAM):
  1. Low-T bracketed Tc audit (T = 15..92 K with consistent energy cutoff w_cut = 0.28 eV)
     on sub-threshold and near-threshold states (Dataset A dO=0.03/0.07 & pure RPA,
     Dataset C1 P=0/8 GPa, C3 Ln=Pr/Sm, and impurity control eta_inter=1.0).
  2. Shifting-frequency single-channel isotropic benchmark (Lorentzian and DHO spectra
     calibrated to Tc = 63 K with decaying susceptibility lambda(w) ~ w^{-p}), showing
     concretely why only fixed-spectrum coupling-strength variation is excluded.
  3. Smooth linear crystal-field ezs(P) sensitivity scan on C1 (s = 0.00..0.12 eV / 20 GPa),
     verifying that no linear crystal-field shift produces a ~65 K dome peaking at 16 GPa.
  4. True temperature-dependent chi0^R(q, w, T) transport check across 60..200 K on all five
     Dataset A points (dO = 0, 0.03, 0.07, 0.11, 0.15; plus pure RPA at dO = 0) and both
     single-change (B0b) and composite (B3) incipient-gamma NAO states.
  5. Full 4x4 complex Matsubara chi0(q, i*nu_m) audit quantifying the impact of the omitted
     odd imaginary part of inter-orbital chi0_{xz,xz}(i*nu_m) on Re(chi_S) and lambda_spm(62 K).
  6. Error separation: Matsubara cutoff convergence (nf = 11..36, w_max = 0.35..1.19 eV),
     independent smear_fs (6..15 meV) and eta_r (3..8 meV) transport sensitivity, and
     anisotropic rotated-ellipse Hall test verifying the off-diagonal vxy curvature term.
  7. Kubo (no velocity vertex) vs Ziman-Boltzmann transport, paramagnon parameter robustness
     (c_afm, w_pm, Gamma_pm), and full Fermi-surface s_pm gap sign & global nodelessness check.
  8. Single-parameter NAO decomposition (B0 -> ezs-only -> +tpz -> +tinp -> +gx,gz = B3,
     plus ezs=-0.045 matched-EgM control, +1 finer grid convergence, uncapped high-T Tc,
     nf cutoff / Kubo / full-FS gap audits on B0b & B3), fine delta_O scan (0..0.05 with
     low-T 15 K Tc checks) + steeper-Z / deeper-gamma non-monotonicity sensitivity in
     Dataset A, fixed-stoichiometry U_RPA fluctuation-proximity scan at dO=0, and strict
     single-change C2 (tpz=-0.545 only).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 extended_checks.py

Outputs:
  extended_checks.json
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import sys
import time
import numpy as np
import numba as nb
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import bilayer_engine as be
import isotropic_benchmark as iso
import run_all as ra


@nb.njit
def _compute_chi0_matsubara_complex_full(E, U, T, n_bos):
    """
    Exact full complex Matsubara susceptibility chi0_e, chi0_o on Nk x Nk grid
    retaining BOTH real and odd imaginary parts of inter-orbital components.
    """
    Nk = E.shape[0]
    f = np.empty((Nk, Nk, 4), dtype=np.float64)
    df_stat = np.empty((Nk, Nk, 4), dtype=np.float64)
    for ix in range(Nk):
        for iy in range(Nk):
            for b in range(4):
                x = E[ix, iy, b] / T
                if x > 500.0:
                    f[ix, iy, b] = 0.0
                    df_stat[ix, iy, b] = 0.0
                elif x < -500.0:
                    f[ix, iy, b] = 1.0
                    df_stat[ix, iy, b] = 0.0
                else:
                    f[ix, iy, b] = 1.0 / (np.exp(x) + 1.0)
                    ch = np.cosh(0.5 * x)
                    df_stat[ix, iy, b] = -1.0 / (4.0 * T * ch * ch)

    nu = np.empty(n_bos, dtype=np.float64)
    for m in range(n_bos):
        nu[m] = 2.0 * np.pi * m * T

    P00 = U[:, :, 0, :] * U[:, :, 0, :]
    P01 = U[:, :, 0, :] * U[:, :, 1, :]
    P11 = U[:, :, 1, :] * U[:, :, 1, :]

    chi_e = np.zeros((n_bos, Nk, Nk, 4, 4), dtype=np.complex128)
    chi_o = np.zeros((n_bos, Nk, Nk, 4, 4), dtype=np.complex128)
    norm = -1.0 / (2.0 * Nk * Nk)

    for qx in range(Nk):
        for qy in range(Nk):
            for ix in range(Nk):
                jx = (ix + qx) % Nk
                for iy in range(Nk):
                    jy = (iy + qy) % Nk
                    for m in range(4):
                        Em = E[ix, iy, m]
                        fm = f[ix, iy, m]
                        pm = 0 if m < 2 else 1
                        m00 = P00[ix, iy, m]; m01 = P01[ix, iy, m]; m11 = P11[ix, iy, m]
                        for n in range(4):
                            En = E[jx, jy, n]
                            fn = f[jx, jy, n]
                            df = fm - fn
                            dE = Em - En
                            if abs(df) < 1e-13 and abs(dE) < 1e-13:
                                continue
                            pn = 0 if n < 2 else 1
                            n00 = P00[jx, jy, n]; n01 = P01[jx, jy, n]; n11 = P11[jx, jy, n]
                            w00 = m00 * n00; w01 = m01 * n00; w02 = m00 * n01; w03 = m01 * n01
                            w12 = m00 * n11; w13 = m01 * n11; w21 = m11 * n00; w23 = m11 * n01; w33 = m11 * n11
                            for im in range(n_bos):
                                if im == 0 and abs(dE) < 1e-10:
                                    fac = norm * df_stat[ix, iy, m] + 0j
                                else:
                                    fac = norm * df / (1j * nu[im] + dE)
                                if pm == pn:
                                    chi_e[im, qx, qy, 0, 0] += fac * w00; chi_e[im, qx, qy, 0, 1] += fac * w02
                                    chi_e[im, qx, qy, 0, 2] += fac * w01; chi_e[im, qx, qy, 0, 3] += fac * w03
                                    chi_e[im, qx, qy, 1, 0] += fac * w02; chi_e[im, qx, qy, 1, 1] += fac * w12
                                    chi_e[im, qx, qy, 1, 2] += fac * w03; chi_e[im, qx, qy, 1, 3] += fac * w13
                                    chi_e[im, qx, qy, 2, 0] += fac * w01; chi_e[im, qx, qy, 2, 1] += fac * w03
                                    chi_e[im, qx, qy, 2, 2] += fac * w21; chi_e[im, qx, qy, 2, 3] += fac * w23
                                    chi_e[im, qx, qy, 3, 0] += fac * w03; chi_e[im, qx, qy, 3, 1] += fac * w13
                                    chi_e[im, qx, qy, 3, 2] += fac * w23; chi_e[im, qx, qy, 3, 3] += fac * w33
                                else:
                                    chi_o[im, qx, qy, 0, 0] += fac * w00; chi_o[im, qx, qy, 0, 1] += fac * w02
                                    chi_o[im, qx, qy, 0, 2] += fac * w01; chi_o[im, qx, qy, 0, 3] += fac * w03
                                    chi_o[im, qx, qy, 1, 0] += fac * w02; chi_o[im, qx, qy, 1, 1] += fac * w12
                                    chi_o[im, qx, qy, 1, 2] += fac * w03; chi_o[im, qx, qy, 1, 3] += fac * w13
                                    chi_o[im, qx, qy, 2, 0] += fac * w01; chi_o[im, qx, qy, 2, 1] += fac * w03
                                    chi_o[im, qx, qy, 2, 2] += fac * w21; chi_o[im, qx, qy, 2, 3] += fac * w23
                                    chi_o[im, qx, qy, 3, 0] += fac * w03; chi_o[im, qx, qy, 3, 1] += fac * w13
                                    chi_o[im, qx, qy, 3, 2] += fac * w23; chi_o[im, qx, qy, 3, 3] += fac * w33
    return chi_e, chi_o


def run_lowT_tc_audit():
    print("\n[1/8] Low-T Bracketed Tc Audit (15..92 K, consistent w_cut = 0.28 eV)...", flush=True)
    T_grid = (15.0, 22.0, 30.0, 38.0, 62.0, 92.0)
    specs = [
        ("A: dO=0.030",             dict(dO=0.030, Zx=0.460, Zz=0.305)),
        ("A: dO=0.070",             dict(dO=0.070, Zx=0.480, Zz=0.340)),
        ("A-abl: dO=0.000 pure RPA", dict(dO=0.000, Zx=0.450, Zz=0.280, g_pm_override=0.0)),
        ("C1: P=0GPa",              dict(dO=0.050, Zx=0.470, Zz=0.325, gx=0.014, gz=0.038, eta_i=0.70)),
        ("C1: P=8GPa",              dict(tpz=-0.555, tinp=1.03, dO=0.050, Zx=0.490, Zz=0.340, gx=0.014, gz=0.038, eta_i=0.70)),
        ("C3: Ln=Pr",               dict(dO=0.030, Zx=0.460, Zz=0.305, gx=0.012, gz=0.034, eta_i=0.65)),
        ("C3: Ln=Sm",               dict(tpz=-0.525, dO=0.070, Zx=0.480, Zz=0.340, gx=0.022, gz=0.055, eta_i=0.85)),
        ("Ctrl: gx=0.024 eta=1.0",  dict(gx=0.024, gz=0.072, eta_i=1.00)),
    ]
    rows = []
    for label, kw in specs:
        ezs = kw.get("ezs", -0.165)
        tpz = kw.get("tpz", ra.TPZ_REF)
        tinp = kw.get("tinp", 1.00)
        dO = kw.get("dO", 0.0)
        Zx = kw.get("Zx", 0.450)
        Zz = kw.get("Zz", 0.280)
        gx = kw.get("gx", 0.010)
        gz = kw.get("gz", 0.032)
        eta_i = kw.get("eta_i", 0.60)
        g_pm_ov = kw.get("g_pm_override", None)
        n_t = 3.0 - 2.0 * dO
        b_q = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        b_f = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        tpz_ratio = abs(tpz / ra.TPZ_REF)
        U = ra.U_RPA; JH = ra.JH_RAT * U; Jpz = ra.JPZ_RAT * U * (tpz_ratio ** 2)
        g_pm = (ra.G_PM_BASE * tpz_ratio) if g_pm_ov is None else float(g_pm_ov)
        el = be.find_Tc_unified(
            b_q, U, JH, Jpz, g_pm, 0.5 * (gx + gz), eta_i,
            w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM, alpha_cap=ra.ALPHA_CAP,
            T_grid=T_grid, nf_base=12, check_dwave=False, b_sub=b_f
        )
        bracketed = any(el["lams"][i] >= 1.0 > el["lams"][i + 1] for i in range(len(T_grid) - 1))
        rec = dict(
            label=label, T_grid_K=list(T_grid),
            lams_spm=[round(x, 4) for x in el["lams"]],
            Tc_lowT_K=round(float(el["Tc_K"]), 2),
            bracketed_above_15K=bracketed,
        )
        rows.append(rec)
        print(f"  {label:25s} | Tc={rec['Tc_lowT_K']:5.2f} K (brack={str(bracketed):5s}) | lams={rec['lams_spm']}", flush=True)
    return rows


def run_shifting_frequency_iso_check():
    print("\n[2/8] Shifting-Frequency Single-Channel Isotropic Check (Tc=63 K calibrated)...", flush=True)
    T_list = np.concatenate([np.linspace(8.0, 52.0, 12), np.linspace(55.0, 200.0, 30)])
    out = {}
    for model, w_ref, w_scan, exps in [
        ("lorentz_exact", 12.0, [10.0, 12.0, 18.0, 30.0, 48.0, 68.0], [1.0, 1.5]),
        ("dho",           15.0, [15.0, 22.0, 32.0, 45.0, 68.0],       [1.0, 1.5, 2.0]),
    ]:
        lam_ref = brentq(lambda l: iso.isotropic_eliashberg_max_eig(63.0, l, w_ref * 1e-3, mu_star=0.0, model=model) - 1.0,
                         0.05, 80.0, xtol=1e-4)
        out[model] = dict(w_ref_meV=w_ref, lam_ref_63K=round(float(lam_ref), 3), trajectories={})
        for p_exp in exps:
            traj = []
            for wm in w_scan:
                lam_w = lam_ref * (w_ref / wm) ** p_exp
                tc = iso.solve_isotropic_eliashberg_tc(lam_w, wm * 1e-3, mu_star=0.0, model=model)
                tr = iso.compute_isotropic_zh_transport(T_list, lam_w, wm * 1e-3, rho0=0.06, rho_sat=0.90, model=model)
                a_id = iso.fit_exp_iso(T_list, tr["rho"], 65.0, 200.0)
                a_mir = iso.fit_exp_iso(T_list, tr["rho_mir"], 65.0, 200.0)
                traj.append(dict(w_meV=wm, lam=round(float(lam_w), 3), Tc_K=round(float(tc), 2),
                                 a65_ideal=round(float(a_id), 3), a65_mir=round(float(a_mir), 3)))
            key = f"decay_p_{p_exp:.1f}"
            out[model]["trajectories"][key] = traj
            print(f"  {model:13s} p={p_exp:.1f}: w={w_scan[0]:.0f}->{w_scan[-1]:.0f} meV | "
                  f"Tc={traj[0]['Tc_K']}->{traj[-1]['Tc_K']} K | a65={traj[0]['a65_ideal']}->{traj[-1]['a65_ideal']}", flush=True)
    return out


def run_linear_pressure_sensitivity():
    print("\n[3/8] Smooth Linear Crystal-Field ezs(P) Sensitivity on C1...", flush=True)
    out = []
    for s in [0.00, 0.04, 0.08, 0.12]:
        pts = []
        for P, tpz, tinp, Zx, Zz in [
            (0,  -0.503, 1.00, 0.470, 0.325),
            (8,  -0.555, 1.03, 0.490, 0.340),
            (16, -0.610, 1.06, 0.508, 0.355),
            (20, -0.640, 1.08, 0.528, 0.385),
        ]:
            ezs = round(-0.165 - s * (P / 20.0), 4)
            rec = ra.evaluate_state(f"lin s={s:.2f} P={P:2d}", ezs=ezs, tpz=tpz, tinp=tinp, dO=0.050,
                                    Zx=Zx, Zz=Zz, gx=0.014, gz=0.038, eta_i=0.70, rsat=0.85)
            pts.append(dict(P_GPa=P, ezs_eV=ezs, EgM_meV=rec["EgM_meV"], Tc_K=rec["Tc_K"],
                            lam_62K=rec["lams_spm"][1], a65_mir=rec["a65_200_mir"], w_log_tr_meV=rec["w_log_tr_meV"]))
        out.append(dict(slope_eV_per_20GPa=s, points=pts))
    return out


def run_Tdep_chi0_transport_audit():
    print("\n[4/8] True T-Dependent chi0^R(q, w, T) Transport Audit (60..200 K)...", flush=True)
    T_sub = np.array([60.0, 65.0, 75.0, 88.0, 106.0, 120.0, 150.0, 182.0, 200.0])
    w_grid = be.make_omega_grid("fast")
    specs = [
        ("A: dO=0.000 full",     dict(ezs=-0.165, dO=0.00, Zx=0.45, Zz=0.280, rsat=0.78)),
        ("A: dO=0.000 pure RPA", dict(ezs=-0.165, dO=0.00, Zx=0.45, Zz=0.280, g_pm_override=0.0, rsat=0.78)),
        ("A: dO=0.030 full",     dict(ezs=-0.165, dO=0.03, Zx=0.46, Zz=0.305, rsat=0.78)),
        ("A: dO=0.070 full",     dict(ezs=-0.165, dO=0.07, Zx=0.48, Zz=0.340, rsat=0.78)),
        ("A: dO=0.110 full",     dict(ezs=-0.165, dO=0.11, Zx=0.50, Zz=0.380, rsat=0.78)),
        ("A: dO=0.150 full",     dict(ezs=-0.165, dO=0.15, Zx=0.52, Zz=0.420, rsat=0.78)),
        ("B0b: ezs=-0.020 only", dict(ezs=-0.020, tpz=ra.TPZ_REF, tinp=1.00, dO=0.0, Zx=0.45, Zz=0.28, gx=0.010, gz=0.032, rsat=1.85)),
        ("B3: NAO inc full",     dict(ezs=-0.020, tpz=-0.478,     tinp=1.04, dO=0.0, Zx=0.45, Zz=0.28, gx=0.012, gz=0.055, rsat=1.85)),
    ]
    rows = []
    for label, kw in specs:
        ezs = kw.get("ezs", -0.165); tpz = kw.get("tpz", ra.TPZ_REF); tinp = kw.get("tinp", 1.00)
        dO = kw.get("dO", 0.0); Zx = kw.get("Zx", 0.45); Zz = kw.get("Zz", 0.28)
        gx = kw.get("gx", 0.010); gz = kw.get("gz", 0.032); rsat = kw.get("rsat", 0.78)
        g_pm_ov = kw.get("g_pm_override", None)
        n_t = 3.0 - 2.0 * dO
        b_f = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        b_tr = be.build_hamiltonian(144, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                    ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                    Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        tpz_ratio = abs(tpz / ra.TPZ_REF)
        U = ra.U_RPA; JH = ra.JH_RAT * U; Jpz = ra.JPZ_RAT * U * (tpz_ratio ** 2)
        g_pm = (ra.G_PM_BASE * tpz_ratio) if g_pm_ov is None else float(g_pm_ov)

        ce75, co75 = be.compute_chi0_real_submesh_c4v(b_f["E"], b_f["U"], 24, w_grid, eta=0.005, T=75.0 * be.KB_EV)
        rpa75 = be.build_rpa_spectral_real(ce75, co75, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)
        rpa75 = be.add_local_paramagnon_real(rpa75, w_grid, g_pm, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM)
        tr75 = be.compute_self_energy_and_transport_fft(
            b_f, rpa75["B_e"], rpa75["B_o"], w_grid, T_sub,
            gamma_imp_x=gx, gamma_imp_z=gz, smear_fs=0.010,
            rho_sat_mOhm_cm=rsat, include_incipient_activation=True, bands_tr=b_tr
        )
        f75_b = be.fit_power_law_exponent(T_sub, tr75["rho_tr"], 65.0, 200.0)["a"]
        f75_m = be.fit_power_law_exponent(T_sub, tr75["rho_tr_mir"], 65.0, 200.0)["a"]

        rho_b_T = np.zeros(len(T_sub))
        rho_m_T = np.zeros(len(T_sub))
        ao_T, wL_T = [], []
        for i, TK in enumerate(T_sub):
            ce_t, co_t = be.compute_chi0_real_submesh_c4v(b_f["E"], b_f["U"], 24, w_grid, eta=0.005, T=TK * be.KB_EV)
            rpa_t = be.build_rpa_spectral_real(ce_t, co_t, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)
            rpa_t = be.add_local_paramagnon_real(rpa_t, w_grid, g_pm, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM)
            tr_t = be.compute_self_energy_and_transport_fft(
                b_f, rpa_t["B_e"], rpa_t["B_o"], w_grid, np.array([TK]),
                gamma_imp_x=gx, gamma_imp_z=gz, smear_fs=0.010,
                rho_sat_mOhm_cm=rsat, include_incipient_activation=True, bands_tr=b_tr
            )
            rho_b_T[i] = tr_t["rho_tr"][0]
            rho_m_T[i] = tr_t["rho_tr_mir"][0]
            ao_T.append(round(float(rpa_t["alpha_o"]), 4))
            wL_T.append(round(float(tr_t["w_log_tr_meV"]), 2))
        fT_b = be.fit_power_law_exponent(T_sub, rho_b_T, 65.0, 200.0)["a"]
        fT_m = be.fit_power_law_exponent(T_sub, rho_m_T, 65.0, 200.0)["a"]
        fT_n = be.fit_mir_exponent(T_sub, rho_m_T, 60.0, 200.0)["n"]
        rec = dict(
            label=label, T_sub_K=[float(x) for x in T_sub],
            alpha_o_60K=ao_T[0], alpha_o_200K=ao_T[-1],
            w_log_60K_meV=wL_T[0], w_log_200K_meV=wL_T[-1],
            a65_bare_frozen75=round(float(f75_b), 3), a65_bare_Tdep=round(float(fT_b), 3),
            a65_mir_frozen75=round(float(f75_m), 3), a65_mir_Tdep=round(float(fT_m), 3),
            n_mir_Tdep=round(float(fT_n), 3),
        )
        rows.append(rec)
        print(f"  {label:22s} | frozen={rec['a65_bare_frozen75']}(m:{rec['a65_mir_frozen75']}) -> "
              f"Tdep={rec['a65_bare_Tdep']}(m:{rec['a65_mir_Tdep']}, nM={rec['n_mir_Tdep']})", flush=True)
    return rows


def run_complex_matsubara_audit():
    print("\n[5/8] Full 4x4 Complex Matsubara chi0(q, i*nu_m) Audit (T=62 K, Nk=16)...", flush=True)
    TeV = 62.0 * be.KB_EV
    nf = 11; nbos = 2 * nf + 4
    I4 = np.eye(4, dtype=np.complex128)
    out = []
    for label, ezs, tpz, tinp, gx, gz in [
        ("SLAO_opt (Nk=16)", -0.165, ra.TPZ_REF, 1.00, 0.010, 0.032),
        ("NAO_inc  (Nk=16)", -0.020, -0.478,     1.04, 0.012, 0.055),
    ]:
        b16 = be.build_hamiltonian(16, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
        ce_re, co_re = be.compute_chi0_matsubara_fft(b16["E"], b16["U"], T=TeV, n_bos=nbos)
        ce_cx, co_cx = _compute_chi0_matsubara_complex_full(b16["E"], b16["U"], T=TeV, n_bos=nbos)
        re_match_err = float(max(np.max(np.abs(ce_cx.real - ce_re)), np.max(np.abs(co_cx.real - co_re))))
        max_im_o = float(np.max(np.abs(co_cx.imag)))
        max_re_o = float(np.max(np.abs(co_re)))

        tpz_ratio = abs(tpz / ra.TPZ_REF)
        U = ra.U_RPA; JH = ra.JH_RAT * U; Jpz = ra.JPZ_RAT * U * (tpz_ratio ** 2)
        g_pm = ra.G_PM_BASE * tpz_ratio; g_el = 0.5 * (gx + gz)
        Us_e, Us_o, Uc = be.build_kanamori_matrices(U, JH, Jperp=Jpz)

        rm_re = be.build_rpa_vertices_matsubara(ce_re, co_re, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)
        rm_re = be.add_local_paramagnon_matsubara(rm_re, TeV, g_pm, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM)
        el_re = be.solve_eliashberg_matsubara(b16, rm_re["Vsig_e"], rm_re["Vsig_o"],
                                              rm_re["Vpair_e"], rm_re["Vpair_o"], TeV,
                                              n_ferm=nf, gamma_imp=g_el, eta_inter=0.60,
                                              symmetry="spm", include_self_energy=True, tol=1e-5)

        # Build RPA from full complex chi0 (retaining real symmetric part of dressed vertices)
        sc_e = min(1.0, ra.ALPHA_CAP / max(rm_re["alpha_e"], 1e-9))
        sc_o = min(1.0, ra.ALPHA_CAP / max(rm_re["alpha_o"], 1e-9))
        chiS_e_cx = np.linalg.solve(I4 - sc_e * (ce_cx @ Us_e), ce_cx)
        chiS_o_cx = np.linalg.solve(I4 - sc_o * (co_cx @ Us_o), co_cx)
        chiC_e_cx = np.linalg.solve(I4 + ce_cx @ Uc, ce_cx)
        chiC_o_cx = np.linalg.solve(I4 + co_cx @ Uc, co_cx)
        rel_chiS_re_diff = float(np.max(np.abs(chiS_o_cx.real - rm_re["chiS_o"])) / np.max(np.abs(rm_re["chiS_o"])))

        Vsig_e_cx = (1.5 * Us_e @ chiS_e_cx @ Us_e + 0.5 * Uc @ chiC_e_cx @ Uc
                     - 0.5 * Us_e @ ce_cx @ Us_e - 0.5 * Uc @ ce_cx @ Uc).real
        Vsig_o_cx = (1.5 * Us_o @ chiS_o_cx @ Us_o + 0.5 * Uc @ chiC_o_cx @ Uc
                     - 0.5 * Us_o @ co_cx @ Us_o - 0.5 * Uc @ co_cx @ Uc).real
        Vpair_e_cx = (0.5 * (Us_e + Uc) + 1.5 * Us_e @ chiS_e_cx @ Us_e - 0.5 * Uc @ chiC_e_cx @ Uc).real
        Vpair_o_cx = (0.5 * (Us_o + Uc) + 1.5 * Us_o @ chiS_o_cx @ Us_o - 0.5 * Uc @ chiC_o_cx @ Uc).real
        rm_cx = dict(Vsig_e=Vsig_e_cx, Vsig_o=Vsig_o_cx, Vpair_e=Vpair_e_cx, Vpair_o=Vpair_o_cx)
        rm_cx = be.add_local_paramagnon_matsubara(rm_cx, TeV, g_pm, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM)
        el_cx = be.solve_eliashberg_matsubara(b16, rm_cx["Vsig_e"], rm_cx["Vsig_o"],
                                              rm_cx["Vpair_e"], rm_cx["Vpair_o"], TeV,
                                              n_ferm=nf, gamma_imp=g_el, eta_inter=0.60,
                                              symmetry="spm", include_self_energy=True, tol=1e-5)
        rel_lam_diff = abs(el_cx["lam"] - el_re["lam"]) / abs(el_re["lam"])
        rec = dict(
            label=label, re_part_match_err=re_match_err,
            max_Im_chi0_o=round(max_im_o, 5), max_Re_chi0_o=round(max_re_o, 5),
            max_rel_Re_chiS_o_diff=round(rel_chiS_re_diff, 6),
            lam_spm_real_chi0=round(el_re["lam"], 6),
            lam_spm_complex_chi0=round(el_cx["lam"], 6),
            rel_lam_diff_pct=round(100.0 * rel_lam_diff, 4),
        )
        out.append(rec)
        print(f"  {label:18s} | dRe(chiS_o)={rec['max_rel_Re_chiS_o_diff']:.2e} | "
              f"lam: {rec['lam_spm_real_chi0']} -> {rec['lam_spm_complex_chi0']} ({rec['rel_lam_diff_pct']:.4f}%)", flush=True)
    return out


def run_error_separation_audit():
    print("\n[6/8] Error Separation (Matsubara nf cutoff, smear_fs/eta_r, rotated-ellipse Hall vxy)...", flush=True)
    # (a) Rotated-ellipse Hall check with vxy = t1 - t2 = 0.6 != 0 (using full det sigma = sxx*syy - sxy0^2)
    Nk_h = 384
    k1 = np.linspace(-np.pi, np.pi, Nk_h, endpoint=False)
    kx, ky = np.meshgrid(k1, k1, indexing="ij")
    t1, t2, EF, T_p = 0.8, 0.2, 0.20, 0.012
    E_el = 0.5 * t1 * (kx + ky) ** 2 + 0.5 * t2 * (kx - ky) ** 2 - EF
    df = 1.0 / (4.0 * T_p * np.cosh(np.clip(E_el / (2 * T_p), -250, 250)) ** 2)
    vx = t1 * (kx + ky) + t2 * (kx - ky)
    vy = t1 * (kx + ky) - t2 * (kx - ky)
    vxx = (t1 + t2) * np.ones_like(kx)
    vyy = (t1 + t2) * np.ones_like(ky)
    vxy = (t1 - t2) * np.ones_like(kx)
    mask = (np.abs(kx) < 2.8) & (np.abs(ky) < 2.8)
    sxx = np.mean(df[mask] * (vx[mask] ** 2)) * np.mean(mask)
    syy = np.mean(df[mask] * (vy[mask] ** 2)) * np.mean(mask)
    sxy0 = np.mean(df[mask] * (vx[mask] * vy[mask])) * np.mean(mask)
    sxyB = np.mean(df[mask] * (-0.5 * (vx[mask] ** 2 * vyy[mask] + vy[mask] ** 2 * vxx[mask]
                                       - 2.0 * vx[mask] * vy[mask] * vxy[mask]))) * np.mean(mask)
    a_lat, d_bi = 3.756e-8, 10.3e-8
    RH_pref = (a_lat ** 2 * d_bi) / (2.0 * be.E_CHARGE) * 1e3
    RH_num = float(RH_pref * sxyB / (sxx * syy - sxy0 ** 2))
    n_2d = 2.0 * np.mean(1.0 / (np.exp(np.clip(E_el / T_p, -500, 500)) + 1.0))
    RH_exact = float(-1.0 / ((n_2d / (a_lat ** 2 * d_bi)) * be.E_CHARGE) * 1e3)
    rel_hall = float(abs(RH_num - RH_exact) / abs(RH_exact))
    assert rel_hall < 1e-6, f"Rotated-ellipse Hall failed: {rel_hall}"
    print(f"  Rotated-ellipse Hall (vxy=0.6): RH_num={RH_num:.5f} vs exact={RH_exact:.5f} (rel_err={rel_hall:.2e})", flush=True)

    # (b) Matsubara cutoff nf convergence at T=62 K (Nq=24, Nk_sub=48)
    TeV = 62.0 * be.KB_EV
    nf_conv = {}
    for label, ezs, tpz, tinp, gx, gz in [
        ("SLAO_opt", -0.165, ra.TPZ_REF, 1.00, 0.010, 0.032),
        ("NAO_inc",  -0.020, -0.478,     1.04, 0.012, 0.055),
    ]:
        b_q = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
        b_f = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
        tpz_r = abs(tpz / ra.TPZ_REF)
        U = ra.U_RPA; JH = ra.JH_RAT * U; Jpz = ra.JPZ_RAT * U * (tpz_r ** 2)
        g_pm = ra.G_PM_BASE * tpz_r; g_el = 0.5 * (gx + gz)
        rows_nf = []
        for nf in (11, 16, 24, 36):
            ce, co = be.compute_chi0_matsubara_submesh_c4v(b_f["E"], b_f["U"], 24, T=TeV, n_bos=2 * nf + 4)
            rm = be.build_rpa_vertices_matsubara(ce, co, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)
            rm = be.add_local_paramagnon_matsubara(rm, TeV, g_pm, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM)
            res = be.solve_eliashberg_matsubara(b_q, rm["Vsig_e"], rm["Vsig_o"],
                                                rm["Vpair_e"], rm["Vpair_o"], TeV,
                                                n_ferm=nf, gamma_imp=g_el, eta_inter=0.60,
                                                symmetry="spm", include_self_energy=True, tol=1e-4)
            wmax = (2 * nf - 1) * np.pi * TeV
            rows_nf.append(dict(nf=nf, wmax_eV=round(float(wmax), 2), lam_62K=round(float(res["lam"]), 5)))
        nf_conv[label] = rows_nf
        print(f"  nf conv {label:9s}: " + "  ".join(f"nf={x['nf']}({x['wmax_eV']:.2f}eV):{x['lam_62K']:.5f}" for x in rows_nf), flush=True)

    # (c) Independent smear_fs (6..15 meV) and eta_r (3..8 meV) transport sensitivity
    w_grid = be.make_omega_grid("fast")
    broad_sens = {}
    for label, ezs, tpz, tinp, dO, Zx, Zz, gx, gz, rsat in [
        ("SLAO_opt", -0.165, ra.TPZ_REF, 1.00, 0.00, 0.45, 0.28, 0.010, 0.032, 0.78),
        ("OverOx15", -0.165, ra.TPZ_REF, 1.00, 0.15, 0.52, 0.42, 0.010, 0.032, 0.78),
        ("NAO_inc",  -0.020, -0.478,     1.04, 0.00, 0.45, 0.28, 0.012, 0.055, 1.85),
    ]:
        n_t = 3.0 - 2.0 * dO
        b_f = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        b_tr = be.build_hamiltonian(144, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                    ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                    Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        tpz_r = abs(tpz / ra.TPZ_REF)
        U = ra.U_RPA; JH = ra.JH_RAT * U; Jpz = ra.JPZ_RAT * U * (tpz_r ** 2); g_pm = ra.G_PM_BASE * tpz_r
        rows_b = []
        for eta_r in (0.003, 0.005, 0.008):
            ce, co = be.compute_chi0_real_submesh_c4v(b_f["E"], b_f["U"], 24, w_grid, eta=eta_r, T=75.0 * be.KB_EV)
            rpa = be.build_rpa_spectral_real(ce, co, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)
            rpa = be.add_local_paramagnon_real(rpa, w_grid, g_pm, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM)
            smears = (0.006, 0.010, 0.015) if eta_r == 0.005 else (0.010,)
            for sm in smears:
                tr = be.compute_self_energy_and_transport_fft(
                    b_f, rpa["B_e"], rpa["B_o"], w_grid, ra.T_LIST,
                    gamma_imp_x=gx, gamma_imp_z=gz, smear_fs=sm,
                    rho_sat_mOhm_cm=rsat, include_incipient_activation=True, bands_tr=b_tr
                )
                ab = be.fit_power_law_exponent(ra.T_LIST, tr["rho_tr"], 65.0, 200.0)["a"]
                am = be.fit_power_law_exponent(ra.T_LIST, tr["rho_tr_mir"], 65.0, 200.0)["a"]
                nm = be.fit_mir_exponent(ra.T_LIST, tr["rho_tr_mir"], 60.0, 200.0)["n"]
                rows_b.append(dict(eta_meV=round(eta_r * 1e3, 1), smear_fs_meV=round(sm * 1e3, 1),
                                   w_log_tr_meV=round(float(tr["w_log_tr_meV"]), 2),
                                   a65_bare=round(float(ab), 3), a65_mir=round(float(am), 3),
                                   n_mir=round(float(nm), 3)))
        broad_sens[label] = rows_b
    return dict(
        rotated_ellipse_hall=dict(RH_num=round(RH_num, 5), RH_exact=round(RH_exact, 5), rel_err=rel_hall, passed=True),
        matsubara_nf_convergence_62K=nf_conv,
        broadening_error_separation=broad_sens,
    )


def run_vertex_paramagnon_and_gap_audit():
    print("\n[7/8] Kubo vs Boltzmann, Paramagnon Robustness (c_afm, w_pm, G_pm), & FS Gap Sign Audit...", flush=True)
    w_grid = be.make_omega_grid("fast")
    TeV = 62.0 * be.KB_EV
    nf = 11
    kubo_vs_tr = []
    pm_robust = {}
    fs_gap_audit = {}

    for label, ezs, tpz, tinp, dO, Zx, Zz, gx, gz, rsat in [
        ("SLAO_opt", -0.165, ra.TPZ_REF, 1.00, 0.00, 0.45, 0.28, 0.010, 0.032, 0.78),
        ("OverOx15", -0.165, ra.TPZ_REF, 1.00, 0.15, 0.52, 0.42, 0.010, 0.032, 0.78),
        ("NAO_inc",  -0.020, -0.478,     1.04, 0.00, 0.45, 0.28, 0.012, 0.055, 1.85),
    ]:
        n_t = 3.0 - 2.0 * dO
        b_q = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        b_f = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                   ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                   Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        b_tr = be.build_hamiltonian(144, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                    ez_renorm_shift=ezs, tpz_val=tpz, t_inplane_scale=tinp,
                                    Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
        tpz_r = abs(tpz / ra.TPZ_REF)
        U = ra.U_RPA; JH = ra.JH_RAT * U; Jpz = ra.JPZ_RAT * U * (tpz_r ** 2)
        g_pm = ra.G_PM_BASE * tpz_r; g_el = 0.5 * (gx + gz)

        ce_m, co_m = be.compute_chi0_matsubara_submesh_c4v(b_f["E"], b_f["U"], 24, T=TeV, n_bos=2 * nf + 4)
        rm_base = be.build_rpa_vertices_matsubara(ce_m, co_m, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)
        ce_r, co_r = be.compute_chi0_real_submesh_c4v(b_f["E"], b_f["U"], 24, w_grid, eta=0.005, T=75.0 * be.KB_EV)
        rpa_base = be.build_rpa_spectral_real(ce_r, co_r, U=U, JH=JH, Jperp=Jpz, alpha_cap=ra.ALPHA_CAP)

        rows_pm = []
        for tag, wp, gp, cafm in [
            ("base",      0.068, 0.042, 0.45),
            ("c_afm_0",   0.068, 0.042, 0.00),
            ("c_afm_085", 0.068, 0.042, 0.85),
            ("w_pm_60",   0.060, 0.042, 0.45),
            ("w_pm_76",   0.076, 0.042, 0.45),
            ("G_pm_30",   0.068, 0.030, 0.45),
            ("G_pm_60",   0.068, 0.060, 0.45),
        ]:
            rm = be.add_local_paramagnon_matsubara(rm_base, TeV, g_pm, w_pm=wp, gamma_pm=gp, c_afm=cafm)
            el = be.solve_eliashberg_matsubara(b_q, rm["Vsig_e"], rm["Vsig_o"], rm["Vpair_e"], rm["Vpair_o"],
                                               TeV, n_ferm=nf, gamma_imp=g_el, eta_inter=0.60, symmetry="spm", tol=1e-4)
            rpa = be.add_local_paramagnon_real(rpa_base, w_grid, g_pm, w_pm=wp, gamma_pm=gp, c_afm=cafm)
            tr = be.compute_self_energy_and_transport_fft(
                b_f, rpa["B_e"], rpa["B_o"], w_grid, ra.T_LIST,
                gamma_imp_x=gx, gamma_imp_z=gz, smear_fs=0.010,
                rho_sat_mOhm_cm=rsat, include_incipient_activation=True, bands_tr=b_tr
            )
            ab = be.fit_power_law_exponent(ra.T_LIST, tr["rho_tr"], 65.0, 200.0)["a"]
            am = be.fit_power_law_exponent(ra.T_LIST, tr["rho_tr_mir"], 65.0, 200.0)["a"]
            nm = be.fit_mir_exponent(ra.T_LIST, tr["rho_tr_mir"], 60.0, 200.0)["n"]
            rows_pm.append(dict(tag=tag, w_pm_meV=round(wp * 1e3, 1), G_pm_meV=round(gp * 1e3, 1), c_afm=cafm,
                                lam_62K=round(float(el["lam"]), 4), w_log_tr_meV=round(float(tr["w_log_tr_meV"]), 2),
                                a65_bare=round(float(ab), 3), a65_mir=round(float(am), 3), n_mir=round(float(nm), 3)))
            if tag == "base":
                rho_qp_mir = (tr["rho_qp"] * rsat) / (tr["rho_qp"] + rsat)
                a_qp = be.fit_power_law_exponent(ra.T_LIST, tr["rho_qp"], 65.0, 200.0)["a"]
                a_qp_m = be.fit_power_law_exponent(ra.T_LIST, rho_qp_mir, 65.0, 200.0)["a"]
                n_qp = be.fit_mir_exponent(ra.T_LIST, rho_qp_mir, 60.0, 200.0)["n"]
                i60 = int(np.argmin(np.abs(ra.T_LIST - 60.0)))
                kubo_vs_tr.append(dict(
                    label=label, a65_bare_tr=round(float(ab), 3), a65_bare_qp=round(float(a_qp), 3),
                    a65_mir_tr=round(float(am), 3), a65_mir_qp=round(float(a_qp_m), 3),
                    n_mir_qp=round(float(n_qp), 3),
                    RH_60K_tr=round(float(tr["RH_tr"][i60]), 3), RH_60K_qp=round(float(tr["RH_qp"][i60]), 3),
                ))
                if label in ("SLAO_opt", "NAO_inc"):
                    gb = el["gap_b"]
                    gmax = float(np.max(np.abs(gb[..., :3][np.abs(b_q["E"][..., :3]) < 0.04])))
                    sheets = {}
                    for b, bname in [(0, "gamma_plus"), (1, "alpha_plus"), (2, "beta_minus")]:
                        m = np.abs(b_q["E"][..., b]) < 0.04
                        if np.any(m):
                            vals = gb[..., b][m] / gmax
                            sheets[bname] = dict(
                                n_fs_pts=int(np.sum(m)), min_gap=round(float(vals.min()), 3),
                                max_gap=round(float(vals.max()), 3), mean_gap=round(float(vals.mean()), 3),
                                sign_uniform=bool(np.all(vals > 0) or np.all(vals < 0)),
                            )
                        else:
                            sheets[bname] = dict(n_fs_pts=0, incipient_gap_M=round(float(gb[12, 12, b] / gmax), 3))
                    fs_gap_audit[label] = dict(lam_62K=round(float(el["lam"]), 4), sheets=sheets)
        pm_robust[label] = rows_pm
        print(f"  {label:9s} | tr/qp a65_mir={kubo_vs_tr[-1]['a65_mir_tr']}/{kubo_vs_tr[-1]['a65_mir_qp']} | "
              f"c_afm(0..0.85) mir={rows_pm[1]['a65_mir']}..{rows_pm[2]['a65_mir']}", flush=True)
    return dict(kubo_vs_boltzmann=kubo_vs_tr, paramagnon_robustness=pm_robust, fs_gap_sign_audit=fs_gap_audit)


def run_single_change_and_fine_dO_audit():
    print("\n[8/8] Single-Parameter NAO Decomposition, B0b +1 Finer Check, Fine delta_O Scan, & Strict C2 Check...", flush=True)
    nao_decomp = [
        ra.evaluate_state("B0: SLAO opt (rsat=1.85)",      ezs=-0.165, tpz=-0.503, tinp=1.00, rsat=1.85, gx=0.010, gz=0.032),
        ra.evaluate_state("B0b: ezs=-0.020 only",          ezs=-0.020, tpz=-0.503, tinp=1.00, rsat=1.85, gx=0.010, gz=0.032, check_dwave=True),
        ra.evaluate_state("B0c: ezs=-0.045 only (EgM~B3)", ezs=-0.045, tpz=-0.503, tinp=1.00, rsat=1.85, gx=0.010, gz=0.032),
        ra.evaluate_state("B_ezs+tpz (-0.020,-0.478)",     ezs=-0.020, tpz=-0.478, tinp=1.00, rsat=1.85, gx=0.010, gz=0.032),
        ra.evaluate_state("B2: +tinp=1.04 (same imp)",     ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, gx=0.010, gz=0.032),
        ra.evaluate_state("B3: +gx=12,gz=55 meV",          ezs=-0.020, tpz=-0.478, tinp=1.04, rsat=1.85, gx=0.012, gz=0.055, check_dwave=True),
    ]
    kw_f = dict(Nq=32, Nk_fine=64, Nk_tr=192, nf_base=16, w_mode="standard", eta_r=0.004)
    b0b_finer = ra.evaluate_state(
        "Conv-B0b (finer_beyond_prod)", ezs=-0.020, tpz=-0.503, tinp=1.00, rsat=1.85, gx=0.010, gz=0.032, **kw_f
    )
    fine_dO = []
    T_low_fine = (15.0, 22.0, 30.0, 38.0, 62.0, 92.0)
    for dO, Zx, Zz in [
        (0.000, 0.4500, 0.2800),
        (0.005, 0.4517, 0.2842),
        (0.010, 0.4533, 0.2883),
        (0.015, 0.4550, 0.2925),
        (0.020, 0.4567, 0.2967),
        (0.030, 0.4600, 0.3050),
        (0.050, 0.4700, 0.3225),
    ]:
        rec = ra.evaluate_state(f"A-fine: dO={dO:.3f}", ezs=-0.165, dO=dO, Zx=Zx, Zz=Zz, rsat=0.78)
        if dO in (0.005, 0.010, 0.020):
            n_t = 3.0 - 2.0 * dO
            b_q = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                       ez_renorm_shift=-0.165, tpz_val=ra.TPZ_REF, Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
            b_f = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=n_t, T_mu=0.005,
                                       ez_renorm_shift=-0.165, tpz_val=ra.TPZ_REF, Zx_bare=Zx, Zz_bare=Zz, Z_perp=ra.Z_PERP)
            el_lt = be.find_Tc_unified(
                b_q, ra.U_RPA, ra.JH_RAT * ra.U_RPA, ra.JPZ_RAT * ra.U_RPA, ra.G_PM_BASE,
                0.5 * (0.010 + 0.032), 0.60, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM,
                alpha_cap=ra.ALPHA_CAP, T_grid=T_low_fine, nf_base=12, check_dwave=False, b_sub=b_f
            )
            rec["Tc_lowT_15K_audit_K"] = round(float(el_lt["Tc_K"]), 2)
            rec["lams_lowT_15_92K"] = [round(x, 4) for x in el_lt["lams"]]
        fine_dO.append(rec)
    c2_strict = ra.evaluate_state(
        "C2-strict: tpz=-0.545 only", ezs=-0.165, tpz=-0.545, tinp=1.00, dO=0.030,
        Zx=0.460, Zz=0.305, gx=0.012, gz=0.034, eta_i=0.65, rsat=0.85
    )

    # Uncapped high-T linearized Eliashberg Tc on B0b and B3 (directly bracketed between 200 and 260 K)
    uncapped_nao = []
    T_hi = (92.0, 140.0, 200.0, 260.0, 340.0, 420.0)
    for lbl_u, ezs_u, tpz_u, tinp_u, gx_u, gz_u in [
        ("B0b: ezs=-0.020 only", -0.020, ra.TPZ_REF, 1.00, 0.010, 0.032),
        ("B3: NAO inc",          -0.020, -0.478,     1.04, 0.012, 0.055),
    ]:
        bq_u = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                    ez_renorm_shift=ezs_u, tpz_val=tpz_u, t_inplane_scale=tinp_u,
                                    Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
        bf_u = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                    ez_renorm_shift=ezs_u, tpz_val=tpz_u, t_inplane_scale=tinp_u,
                                    Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
        tr_u = abs(tpz_u / ra.TPZ_REF)
        U_u = ra.U_RPA; JH_u = ra.JH_RAT * U_u; Jpz_u = ra.JPZ_RAT * U_u * (tr_u ** 2); gpm_u = ra.G_PM_BASE * tr_u
        el_u = be.find_Tc_unified(bq_u, U_u, JH_u, Jpz_u, gpm_u, 0.5 * (gx_u + gz_u), 0.60,
                                  w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM,
                                  alpha_cap=ra.ALPHA_CAP, T_grid=T_hi, nf_base=12, b_sub=bf_u)
        tc_u = be.extract_Tc_from_lams(T_hi, el_u["lams"], Tc_cap=1000.0)
        uncapped_nao.append(dict(
            label=lbl_u, T_grid_K=list(T_hi),
            lams_spm=[round(x, 4) for x in el_u["lams"]],
            Tc_uncapped_K=round(float(tc_u), 2),
        ))

    # Matsubara cutoff nf, full-FS gap sign, and Kubo vs Boltzmann audit on B0b
    bq_b0b = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                  ez_renorm_shift=-0.020, tpz_val=ra.TPZ_REF, t_inplane_scale=1.00,
                                  Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
    bf_b0b = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                  ez_renorm_shift=-0.020, tpz_val=ra.TPZ_REF, t_inplane_scale=1.00,
                                  Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
    btr_b0b = be.build_hamiltonian(144, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                   ez_renorm_shift=-0.020, tpz_val=ra.TPZ_REF, t_inplane_scale=1.00,
                                   Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
    TeV62 = 62.0 * be.KB_EV
    U0 = ra.U_RPA; JH0 = ra.JH_RAT * U0; Jpz0 = ra.JPZ_RAT * U0; gpm0 = ra.G_PM_BASE
    b0b_nf_rows = []
    b0b_fs_sheets = {}
    for nf in (11, 16, 24, 36):
        ce_b, co_b = be.compute_chi0_matsubara_submesh_c4v(bf_b0b["E"], bf_b0b["U"], 24, T=TeV62, n_bos=2 * nf + 4)
        rm_b = be.add_local_paramagnon_matsubara(
            be.build_rpa_vertices_matsubara(ce_b, co_b, U=U0, JH=JH0, Jperp=Jpz0, alpha_cap=ra.ALPHA_CAP),
            TeV62, gpm0, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM
        )
        res_b = be.solve_eliashberg_matsubara(bq_b0b, rm_b["Vsig_e"], rm_b["Vsig_o"], rm_b["Vpair_e"], rm_b["Vpair_o"],
                                              TeV62, n_ferm=nf, gamma_imp=0.021, eta_inter=0.60, symmetry="spm", tol=1e-4)
        b0b_nf_rows.append(dict(nf=nf, wmax_eV=round(float((2 * nf - 1) * np.pi * TeV62), 2),
                                lam_62K=round(float(res_b["lam"]), 5)))
        if nf == 11:
            gb = res_b["gap_b"]
            gmax = float(np.max(np.abs(gb[..., :3][np.abs(bq_b0b["E"][..., :3]) < 0.04])))
            for b, bname in [(0, "gamma_plus"), (1, "alpha_plus"), (2, "beta_minus")]:
                m = np.abs(bq_b0b["E"][..., b]) < 0.04
                if np.any(m):
                    vals = gb[..., b][m] / gmax
                    b0b_fs_sheets[bname] = dict(
                        n_fs_pts=int(np.sum(m)), min_gap=round(float(vals.min()), 3),
                        max_gap=round(float(vals.max()), 3), mean_gap=round(float(vals.mean()), 3),
                        sign_uniform=bool(np.all(vals > 0) or np.all(vals < 0)),
                    )
                else:
                    b0b_fs_sheets[bname] = dict(n_fs_pts=0, incipient_gap_M=round(float(gb[12, 12, b] / gmax), 3))
    wg_b = be.make_omega_grid("fast")
    ce_br, co_br = be.compute_chi0_real_submesh_c4v(bf_b0b["E"], bf_b0b["U"], 24, wg_b, eta=0.005, T=75.0 * be.KB_EV)
    rpa_br = be.add_local_paramagnon_real(
        be.build_rpa_spectral_real(ce_br, co_br, U=U0, JH=JH0, Jperp=Jpz0, alpha_cap=ra.ALPHA_CAP),
        wg_b, gpm0, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM
    )
    tr_b = be.compute_self_energy_and_transport_fft(
        bf_b0b, rpa_br["B_e"], rpa_br["B_o"], wg_b, ra.T_LIST,
        gamma_imp_x=0.010, gamma_imp_z=0.032, smear_fs=0.010,
        rho_sat_mOhm_cm=1.85, include_incipient_activation=True, bands_tr=btr_b0b
    )
    rho_qp_mir_b = (tr_b["rho_qp"] * 1.85) / (tr_b["rho_qp"] + 1.85)
    b0b_kubo = dict(
        a65_bare_tr=round(float(be.fit_power_law_exponent(ra.T_LIST, tr_b["rho_tr"], 65.0, 200.0)["a"]), 3),
        a65_bare_qp=round(float(be.fit_power_law_exponent(ra.T_LIST, tr_b["rho_qp"], 65.0, 200.0)["a"]), 3),
        a65_mir_tr=round(float(be.fit_power_law_exponent(ra.T_LIST, tr_b["rho_tr_mir"], 65.0, 200.0)["a"]), 3),
        a65_mir_qp=round(float(be.fit_power_law_exponent(ra.T_LIST, rho_qp_mir_b, 65.0, 200.0)["a"]), 3),
        n_mir_tr=round(float(be.fit_mir_exponent(ra.T_LIST, tr_b["rho_tr_mir"], 60.0, 200.0)["n"]), 3),
        n_mir_qp=round(float(be.fit_mir_exponent(ra.T_LIST, rho_qp_mir_b, 60.0, 200.0)["n"]), 3),
    )

    # Dataset A non-monotonicity sensitivity: steeper DMFT Z(dO) slope & deeper initial gamma top
    steep_Z_sweep = [
        ra.evaluate_state(f"SteepZ dO={dO:.3f}", ezs=-0.165, dO=dO, Zx=Zx, Zz=Zz, rsat=0.78)
        for dO, Zx, Zz in [
            (0.000, 0.450, 0.280),
            (0.030, 0.470, 0.336),
            (0.070, 0.500, 0.410),
            (0.110, 0.530, 0.485),
            (0.150, 0.560, 0.560),
        ]
    ]
    deep_G_sweep = [
        ra.evaluate_state(f"DeepG dO={dO:.3f}", ezs=-0.200, dO=dO, Zx=Zx, Zz=Zz, rsat=0.78)
        for dO, Zx, Zz in [
            (0.000, 0.450, 0.280),
            (0.030, 0.460, 0.305),
            (0.070, 0.480, 0.340),
            (0.110, 0.500, 0.380),
            (0.150, 0.520, 0.420),
        ]
    ]

    # Fixed-stoichiometry (dO=0, fixed bands, fixed Z, fixed disorder) U_RPA fluctuation-proximity scan
    bq_u0 = be.build_hamiltonian(24, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                 ez_renorm_shift=-0.165, tpz_val=ra.TPZ_REF, Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
    bf_u0 = be.build_hamiltonian(48, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                 ez_renorm_shift=-0.165, tpz_val=ra.TPZ_REF, Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
    btr_u0 = be.build_hamiltonian(144, p=be.PARAMS_FILM_BASE, n_target=3.0, T_mu=0.005,
                                  ez_renorm_shift=-0.165, tpz_val=ra.TPZ_REF, Zx_bare=0.45, Zz_bare=0.28, Z_perp=ra.Z_PERP)
    ce_u0, co_u0 = be.compute_chi0_real_submesh_c4v(bf_u0["E"], bf_u0["U"], 24, wg_b, eta=0.005, T=75.0 * be.KB_EV)
    fixed_stoich_u = {}
    for mkey, gpm_u0 in [("full_RPA_plus_DHO", ra.G_PM_BASE), ("pure_RPA", 0.0)]:
        u_rows = []
        for U_val in (0.380, 0.420, 0.460, 0.482, 0.505):
            JH_v = ra.JH_RAT * U_val; Jpz_v = ra.JPZ_RAT * U_val
            el_v = be.find_Tc_unified(bq_u0, U_val, JH_v, Jpz_v, gpm_u0, 0.021, 0.60,
                                      w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM,
                                      alpha_cap=ra.ALPHA_CAP, T_grid=(38.0, 62.0, 92.0), nf_base=12, b_sub=bf_u0)
            rpa_v = be.add_local_paramagnon_real(
                be.build_rpa_spectral_real(ce_u0, co_u0, U=U_val, JH=JH_v, Jperp=Jpz_v, alpha_cap=ra.ALPHA_CAP),
                wg_b, gpm_u0, w_pm=ra.W_PM, gamma_pm=ra.GAMMA_PM, c_afm=ra.C_AFM
            )
            tr_v = be.compute_self_energy_and_transport_fft(
                bf_u0, rpa_v["B_e"], rpa_v["B_o"], wg_b, ra.T_LIST,
                gamma_imp_x=0.010, gamma_imp_z=0.032, smear_fs=0.010,
                rho_sat_mOhm_cm=0.78, include_incipient_activation=True, bands_tr=btr_u0
            )
            u_rows.append(dict(
                U_RPA_eV=U_val, alpha_o_75K=round(float(rpa_v["alpha_o"]), 4),
                Tc_K=round(float(el_v["Tc_K"]), 2), lam_62K=round(float(el_v["lams"][1]), 4),
                Z_z_62K=round(float(el_v["Z_z_60K"]), 2),
                w_log_tr_meV=round(float(tr_v["w_log_tr_meV"]), 2),
                a65_bare=round(float(be.fit_power_law_exponent(ra.T_LIST, tr_v["rho_tr"], 65.0, 200.0)["a"]), 3),
                a65_mir=round(float(be.fit_power_law_exponent(ra.T_LIST, tr_v["rho_tr_mir"], 65.0, 200.0)["a"]), 3),
            ))
        fixed_stoich_u[mkey] = u_rows

    return dict(
        nao_single_change_decomposition=nao_decomp,
        b0b_finer_beyond_prod=b0b_finer,
        uncapped_highT_Tc_NAO=uncapped_nao,
        b0b_extended_audits=dict(
            matsubara_nf_convergence_62K=b0b_nf_rows,
            fs_gap_sign_audit=b0b_fs_sheets,
            kubo_vs_boltzmann=b0b_kubo,
        ),
        dataset_A_fine_dO_scan=fine_dO,
        dataset_A_nonmonotonicity_sensitivity=dict(
            steeper_DMFT_Z_sweep=steep_Z_sweep,
            deeper_initial_gamma_sweep=deep_G_sweep,
        ),
        fixed_stoich_U_rpa_tuning=fixed_stoich_u,
        c2_strict_single_change=c2_strict,
    )


def main():
    t0 = time.time()
    out = dict(
        lowT_tc_audit=run_lowT_tc_audit(),
        shifting_frequency_isotropic=run_shifting_frequency_iso_check(),
        linear_pressure_ezs_sensitivity=run_linear_pressure_sensitivity(),
        Tdep_chi0_transport_audit=run_Tdep_chi0_transport_audit(),
        complex_matsubara_audit=run_complex_matsubara_audit(),
        error_separation_audit=run_error_separation_audit(),
        vertex_paramagnon_and_gap_audit=run_vertex_paramagnon_and_gap_audit(),
        single_change_and_fine_dO_audit=run_single_change_and_fine_dO_audit(),
    )
    out["total_elapsed_s"] = round(time.time() - t0, 2)
    out_path = os.path.join(HERE, "extended_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL 8 EXTENDED CHECKS COMPLETED in {out['total_elapsed_s']:.1f} s! Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
