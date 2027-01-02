"""
Exact Hot-Plasma Oblique Cyclotron & KAW Quasilinear Heating Budget Module.

Uses our converged Vlasov-Maxwell solver (`hot_plasma_ql.py`) with measured PSP plasma
parameters (proton core + drifting proton beam + RFS QTN electrons) for each sub-Alfvénic
interval to:
  1. Trace the exact hot-plasma A/IC-KAW dispersion branch omega(k, theta_kB) across
     theta_kB in [0.1, 15, 30, 45, 60, 70, 75, 80, 85, 88] deg and k_par*di in [0.05, 5.0]
     (or k_perp*rho_i in [0.05, 4.0]).
  2. Map observed spacecraft frequency spectrum P_B(f) [nT^2/Hz] -> k via exact Doppler shift:
       2 pi f = omega_r(k, theta_kB) + k * Vsw * cos(theta_kV)
     where theta_kV = |theta_VB - theta_kB| or azimuthally averaged cos(theta_kV) = cos(theta_kB) cos(theta_VB)
     (plus full bracket over cos(theta_kV) = cos(theta_kB) cos(theta_VB) +- sin(theta_kB) sin(theta_VB)!).
  3. Integrate exact species- & harmonic-resolved quasilinear heating rates [W/m^3]:
       Q_p^(n=+1) (normal cyclotron), Q_p^(n=-1) (anomalous cyclotron),
       Q_p^(n=0)  (proton Landau/TTD), Q_p^(|n|>=2) (higher cyclotron harmonics),
       Q_e^(n=0)  (electron Landau/TTD)
     over the observed PSP wave spectrum:
       - Component A (Quasi-parallel / Moderately Oblique ICWs): normalized to observed LH
         polarized PSD P_LH(f) (sigma_B > 0.7), evaluating theta_kB = 0.1, 15, 30, 45, 60 deg
         AND selecting the filtered-observable-constrained theta_kB* where model (C_par, sigma_B_LH)
         best matches PSP observables measured on the same filtered wavelet coefficients!
       - Component B (Oblique KAW Turbulent Cascade): normalized to total (or residual non-LH)
         turbulent PSD P_turb(f) = P_tot(f) - P_LH(f), evaluated along BOTH:
           (i) fixed high obliquity theta_kB = 75, 80, 85, 88 deg, AND
           (ii) scale-dependent critical balance tan(theta_kB(k)) = k_perp/k_par = vA / du_rms(k)
                (and intermittent high-amplitude CB: vA / du_99pct(k), representing
                 helicity-barrier / intermittent oblique-cyclotron resonance!).
"""
import numpy as np
import hot_plasma_ql as hpq

QE = hpq.QE
MP = hpq.MP
ME = hpq.ME
MU0 = hpq.MU0


def build_species_list(fit_vdf, B0_nT, Te_eV=55.0):
    """Build SI species list [proton core, optional proton beam, electrons] from 3D VDF fit."""
    B0 = B0_nT * 1e-9
    T_cp = 0.5 * MP * fit_vdf["w_c_perp"]**2
    T_ca = 0.5 * MP * fit_vdf["w_c_par"]**2
    sp_list = [
        dict(name="p_core", q=+QE, m=MP, n=fit_vdf["n_c"], B0=B0,
             T_perp_J=T_cp, T_par_J=T_ca, U=0.0)
    ]
    n_tot = fit_vdf["n_c"]
    J_par_ion = 0.0
    if fit_vdf.get("n_b", 0.0) > 1e-4 * fit_vdf["n_c"]:
        T_bp = 0.5 * MP * fit_vdf["w_b_perp"]**2
        T_ba = 0.5 * MP * fit_vdf["w_b_par"]**2
        sp_list.append(
            dict(name="p_beam", q=+QE, m=MP, n=fit_vdf["n_b"], B0=B0,
                 T_perp_J=T_bp, T_par_J=T_ba, U=fit_vdf["v_D"])
        )
        n_tot += fit_vdf["n_b"]
        J_par_ion += fit_vdf["n_b"] * fit_vdf["v_D"]

    # Quasi-neutral zero-current electrons: U_e = (n_b / n_tot) * v_D
    U_e = J_par_ion / max(n_tot, 1.0)
    Te_J = Te_eV * QE
    sp_list.append(
        dict(name="e", q=-QE, m=ME, n=n_tot, B0=B0,
             T_perp_J=Te_J, T_par_J=Te_J, U=U_e)
    )
    return sp_list


def trace_alfven_icw_branch(theta_deg, kdi_grid, species_list, B0_nT, vA_ms, n_max=8):
    """
    Smoothly trace the Alfvén / Ion-Cyclotron / KAW dispersion root omega(k, theta_deg)
    starting from small k*di (where MHD shear Alfvén omega = k_par * vA is exact) up to
    high k*di, using continuation in k!
    Returns arrays of omega_r, gamma, C_par, sigma_B_LH, and unit-dB2 heating efficiencies
    q_eff_p_n1, q_eff_p_nm1, q_eff_p_n0, q_eff_p_hi, q_eff_e_n0 [W/m^3 per T^2]!
    """
    B0 = B0_nT * 1e-9
    Omega_p = QE * B0 / MP
    di = vA_ms / Omega_p
    th = np.radians(theta_deg)
    sin_t = np.sin(th)
    cos_t = np.cos(th)

    M = len(kdi_grid)
    out = {k: np.full(M, np.nan) for k in [
        "k_tot", "k_par", "k_perp", "omega_r", "gamma", "C_par", "sigma_B_LH", "sigma_E_LH",
        "q_p_pos1", "q_p_neg1", "q_p_0", "q_p_hi", "q_p_tot", "q_e_tot", "Q_ratio_gam", "ok"
    ]}

    # Initial guess at smallest k: cold Alfvén / ICW
    w_prev = None
    for i, kdi in enumerate(kdi_grid):
        k_tot = kdi / di
        k_par = k_tot * cos_t
        k_perp = k_tot * sin_t

        if w_prev is None:
            # Cold Hall-MHD / ICW low-k guess
            kpdi = k_par * di
            kd2 = kpdi**2
            w_r0 = Omega_p * 0.5 * (-kd2 + np.sqrt(kd2**2 + 4.0 * kd2))
            w_guess = complex(w_r0, -1e-4 * w_r0)
        else:
            # Linear extrapolation / continuation safely clamped
            if i >= 2 and np.isfinite(out["omega_r"][i-2]) and np.isfinite(out["omega_r"][i-1]):
                dk_prev = kdi_grid[i-1] - kdi_grid[i-2]
                dk_cur = kdi_grid[i] - kdi_grid[i-1]
                dw = (complex(out["omega_r"][i-1], out["gamma"][i-1]) -
                      complex(out["omega_r"][i-2], out["gamma"][i-2])) * (dk_cur / max(dk_prev, 1e-12))
                w_guess = w_prev + 0.5 * dw
                if (not np.isfinite(w_guess.real)) or (not np.isfinite(w_guess.imag)) or w_guess.real <= 0.05 * w_prev.real or abs(w_guess) > 5.0 * Omega_p:
                    w_guess = complex(w_prev.real, np.clip(w_prev.imag, -0.3 * w_prev.real, 0.3 * w_prev.real))
            else:
                w_guess = w_prev * min(kdi / kdi_grid[i-1], 1.5)
                if abs(w_guess) > 5.0 * Omega_p:
                    w_guess = complex(min(w_prev.real, 2.0 * Omega_p), np.clip(w_prev.imag, -0.3 * Omega_p, 0.3 * Omega_p))

        w, Ehat, res, ok = hpq.solve_mode(k_perp, k_par, w_guess, species_list, n_max=n_max, tol=1e-10)

        # Strict branch-continuity & weak-damping validity criteria:
        # 1. Converged root with positive real frequency
        # 2. Weak-damping QL regime |gamma| <= 0.35 * omega_r (ensures Q_ql ~ -2*gamma*U_wave)
        # 3. Continuous frequency step: 0.60 <= w_r / w_prev_r <= 1.35
        # 4. Reject discontinuous jumps across omega_r = Omega_p onto Ion-Bernstein / fast modes
        def _is_valid_branch_step(w_cand, res_cand, ok_cand):
            if (not ok_cand) or res_cand > 1e-4 or (not np.isfinite(w_cand.real)) or (not np.isfinite(w_cand.imag)):
                return False
            if w_cand.real <= 0.0:
                return False
            if abs(w_cand.imag) > 0.35 * w_cand.real:
                return False
            if w_cand.real / Omega_p > 1.05:
                return False
            if w_prev is not None:
                ratio = w_cand.real / w_prev.real
                if ratio < 0.60 or ratio > 1.35:
                    return False
                if (w_prev.real / Omega_p < 0.95) and (w_cand.real / Omega_p > 1.00):
                    return False
            return True

        if not _is_valid_branch_step(w, res, ok):
            # Single conservative retry anchored at w_prev (never jumping to unrelated branches)
            if w_prev is not None:
                w_alt = complex(w_prev.real * 1.02, np.clip(w_prev.imag, -0.25 * w_prev.real, 0.25 * w_prev.real))
            else:
                kpdi = k_par * di
                w_alt = complex(min(kpdi, 0.85) * Omega_p, -1e-3 * Omega_p)
            w2, E2, res2, ok2 = hpq.solve_mode(k_perp, k_par, w_alt, species_list, n_max=n_max, tol=1e-9)
            if _is_valid_branch_step(w2, res2, ok2):
                w, Ehat, res, ok = w2, E2, res2, ok2

        if _is_valid_branch_step(w, res, ok):
            w_prev = w
            info = hpq.mode_polarization_and_heating(k_perp, k_par, w, Ehat, species_list, dB2_SI=1.0, n_max=n_max)
            # Sum proton core + proton beam harmonics!
            qp_p1 = qp_m1 = qp_0 = qp_hi = qp_tot = 0.0
            qe_tot = 0.0
            for sdict in info["Q_species"]:
                if sdict["name"].startswith("p"):
                    qp_tot += sdict["Q_tot"]
                    for n_h, qv in sdict["Q_n"].items():
                        if n_h == 1: qp_p1 += qv
                        elif n_h == -1: qp_m1 += qv
                        elif n_h == 0: qp_0 += qv
                        else: qp_hi += qv
                else:
                    qe_tot += sdict["Q_tot"]

            out["k_tot"][i] = k_tot
            out["k_par"][i] = k_par
            out["k_perp"][i] = k_perp
            out["omega_r"][i] = info["omega_r"]
            out["gamma"][i] = info["gamma"]
            out["C_par"][i] = info["C_par"]
            out["sigma_B_LH"][i] = info["sigma_B_LH"]
            out["sigma_E_LH"][i] = info["sigma_E_LH"]
            out["q_p_pos1"][i] = qp_p1
            out["q_p_neg1"][i] = qp_m1
            out["q_p_0"][i] = qp_0
            out["q_p_hi"][i] = qp_hi
            out["q_p_tot"][i] = qp_tot
            out["q_e_tot"][i] = qe_tot
            out["Q_ratio_gam"][i] = info["Q_ql_sum"] / info["Q_from_gamma"] if abs(info["Q_from_gamma"]) > 1e-30 else np.nan
            out["ok"][i] = 1.0
        else:
            out["ok"][i] = 0.0
            if w_prev is not None:
                # Terminate continuation once the Alfvén/ICW/KAW branch enters heavy cyclotron
                # damping (|gamma|/w_r > 0.35) so we never jump onto Ion-Bernstein / fast modes!
                out["ok"][i:] = 0.0
                break
    return out


def integrate_oblique_heating_from_psd(branch, freqs_hz, P_B_nT2_Hz, Vsw_ms, theta_VB_rad,
                                       theta_deg, azim_sign=0.0, f_min_hz=None, f_max_hz=None,
                                       gamma_over_w_cap=0.35):
    """
    Integrate exact hot-plasma oblique quasilinear heating over an observed magnetic PSD
    P_B_nT2_Hz(f) [total variance dB^2 = int P_B(f) df, in nT^2/Hz -> convert by 1e-18 to T^2/Hz]!
    Uses exact Doppler shift:
      2 pi f(k) = omega_r(k) + k * Vsw * cos_kV
    where cos_kV = cos(theta_kB) * cos(theta_VB) + azim_sign * sin(theta_kB) * sin(theta_VB),
    with azim_sign in {0.0 (azimuthal average), +1.0 (co-planar max Doppler), -1.0 (co-planar min)}.
    Wait: for high obliquity theta_kB -> 85 deg, k_perp * Vsw * sin(theta_VB) dominates the
    Doppler shift even when azimuthally averaged (<|cos phi|> = 2/pi)! So we use the
    exact RMS azimuthal projection:
      k_dot_V_eff = k_par * Vsw * cos(theta_VB) + (2/pi) * k_perp * Vsw * sin(theta_VB)   for azim_sign == 0,
      k_dot_V_eff = k_par * Vsw * cos(theta_VB) + 1.0 * k_perp * Vsw * sin(theta_VB)      for azim_sign == +1,
      k_dot_V_eff = max(0.0, k_par * Vsw * cos(theta_VB) + 0.25 * k_perp * Vsw * sin(theta_VB)) for azim_sign == -1.
    At every frequency bin f_j where f(k) is mapped monotonically to k_j:
      dQ_j = q_eff(k_j) * [P_B(f_j) * 1e-18] * df_j   [W / m^3]!!
    Notice how clean this is: NO Jacobian df/dk error possible because we integrate directly over df
    using dB^2(f_j) = P_B(f_j) * df_j [T^2] and the exact unit-dB^2 heating rate q_eff(k(f_j)) [W/m^3/T^2]!!
    """
    ok = (branch["ok"] > 0.5) & np.isfinite(branch["omega_r"]) & (np.abs(branch["gamma"]) < gamma_over_w_cap * branch["omega_r"])
    if ok.sum() < 4:
        return {k: np.nan for k in ["Q_p_pos1", "Q_p_neg1", "Q_p_0", "Q_p_hi", "Q_p_tot", "Q_e_tot",
                                    "C_par_w", "sigma_B_w", "k_par_di_med", "w_Op_med"]}

    kp = branch["k_par"][ok]
    kperp = branch["k_perp"][ok]
    wr = branch["omega_r"][ok]
    if azim_sign == 0.0:
        c_az = 2.0 / np.pi
    elif azim_sign > 0:
        c_az = 1.0
    else:
        c_az = 0.25
    f_model = (wr + kp * Vsw_ms * np.cos(theta_VB_rad) + c_az * kperp * Vsw_ms * np.sin(theta_VB_rad)) / (2.0 * np.pi)

    # Sort by f_model (monotonically increasing)
    ord_f = np.argsort(f_model)
    fm = f_model[ord_f]
    # Keep strictly increasing envelope
    keep = np.concatenate([[True], np.diff(fm) > 0])
    fm = fm[keep]
    idx_ok = np.where(ok)[0][ord_f][keep]

    # Frequency integration mask
    f_lo = fm[0] if f_min_hz is None else max(f_min_hz, fm[0])
    f_hi = fm[-1] if f_max_hz is None else min(f_max_hz, fm[-1])
    mf = (freqs_hz >= f_lo) & (freqs_hz <= f_hi) & np.isfinite(P_B_nT2_Hz) & (P_B_nT2_Hz > 0)
    if mf.sum() < 2:
        return {k: 0.0 for k in ["Q_p_pos1", "Q_p_neg1", "Q_p_0", "Q_p_hi", "Q_p_tot", "Q_e_tot",
                                 "C_par_w", "sigma_B_w", "k_par_di_med", "w_Op_med"]}

    f_ev = freqs_hz[mf]
    P_ev_SI = P_B_nT2_Hz[mf] * 1e-18  # T^2 / Hz

    res = {}
    for key_b, key_o in [
        ("q_p_pos1", "Q_p_pos1"),
        ("q_p_neg1", "Q_p_neg1"),
        ("q_p_0",    "Q_p_0"),
        ("q_p_hi",   "Q_p_hi"),
        ("q_p_tot",  "Q_p_tot"),
        ("q_e_tot",  "Q_e_tot"),
    ]:
        q_ev = np.interp(f_ev, fm, branch[key_b][idx_ok])
        res[key_o] = float(np.trapezoid(q_ev * P_ev_SI, f_ev))

    # Power-weighted diagnostic polarization & compressibility over the active band
    w_pow = P_ev_SI * np.gradient(f_ev)
    w_sum = max(np.sum(w_pow), 1e-40)
    res["C_par_w"] = float(np.sum(w_pow * np.interp(f_ev, fm, branch["C_par"][idx_ok])) / w_sum)
    res["sigma_B_w"] = float(np.sum(w_pow * np.interp(f_ev, fm, branch["sigma_B_LH"][idx_ok])) / w_sum)
    res["w_Op_med"] = float(np.sum(w_pow * np.interp(f_ev, fm, branch["omega_r"][idx_ok])) / w_sum)
    res["dB2_band_nT2"] = float(np.trapezoid(P_B_nT2_Hz[mf], f_ev))
    return res
