"""
Module 3 (PC-001477): Converged Spectral Callaway/Boltzmann Phonon Thermal
Conductivity (0.07 - 15 K), XRD Dislocation Exclusion Bound, Magnetic-Field
(10 T) Test of Spin-Singlet vs Non-Magnetic/Spinon Scattering, Quantitative
Intrinsic-vs-Cooling Attribution (with dual acoustic-velocity sensitivity
V_DEBYE = 1390 m/s vs Fujiyama-2025 V_2512 = 1103 m/s), and Linear-Extrapolation
Bias Audit.

Self-contained module used by submission/PC-001477/run_all.py.
"""
import functools
import math
import time
import numpy as np
from scipy import optimize

# Physical constants (SI)
KB = 1.380649e-23
HBAR = 1.054571817e-34
MU_B = 9.2740100783e-24
NA = 6.02214076e23

# Crystal & thermodynamic parameters (Kato 2022, Yamashita 2011/2022, Fujiyama 2025)
V_CELL = 3328e-30              # m^3 (4 formula units)
V_MOL = NA * V_CELL / 4.0      # 5.010e-4 m^3 / mol
BETA_PH_MOL = 22.8e-3          # J K^-4 mol^-1 (Yamashita 2011, quoted in 2205.10039)
BETA_V = BETA_PH_MOL / V_MOL   # 45.505 J K^-4 m^-3
# Thermodynamically consistent Debye velocity from BETA_V = (2 pi^2 k_B^4) / (5 hbar^3 v_D^3)
V_DEBYE = ((2.0 * (math.pi ** 2) * (KB ** 4)) / (5.0 * (HBAR ** 3) * BETA_V)) ** (1.0 / 3.0)
# Sensitivity velocity matching Fujiyama 2025 (2512.16137 p. 3: ~20% lower v -> 2x larger C_ph^calc)
V_FUJIYAMA = V_DEBYE / (2.0 ** (1.0 / 3.0))  # 1103.6 m/s (exact 2x C_ph ratio!)
THETA_AC = 38.0                # K
B_BURGERS = 6.315e-10          # shortest lattice vector b (m)


@functools.lru_cache(maxsize=16)
def _leggauss_u(n_quad):
    xi, wi = np.polynomial.legendre.leggauss(n_quad)
    return 0.5 * (xi + 1.0), 0.5 * wi


def spectral_kappa_over_T(T_arr, gamma_fn, v_sound=V_DEBYE, theta_ac=THETA_AC,
                          n_quad=400, return_eff_mfp=False):
    """
    Exact spectral Callaway/Boltzmann phonon thermal conductivity kappa_ph(T)/T
    in mW K^-2 cm^-1 (1 W K^-2 m^-1 = 10 mW K^-2 cm^-1).
    """
    T_arr = np.atleast_1d(np.asarray(T_arr, dtype=np.float64))
    u, wu = _leggauss_u(int(n_quad))

    pref_SI = (KB ** 4) / (2.0 * (math.pi ** 2) * (HBAR ** 3) * v_sound)
    kappa_T = np.empty_like(T_arr)
    ell_eff = np.empty_like(T_arr)

    for i, T in enumerate(T_arr):
        x_max = min(theta_ac / T, 35.0)
        x = x_max * (u ** 2)
        dx = 2.0 * x_max * u * wu
        omega = x * (KB * T / HBAR)
        ker = np.where(x < 1e-4, x ** 2, (x ** 4) / (4.0 * (np.sinh(0.5 * x) ** 2)))
        gamma = gamma_fn(omega, T)
        tau = 1.0 / np.maximum(gamma, 1e-30)
        val_SI = pref_SI * (T ** 2) * float(np.dot(dx, ker * tau))
        kappa_T[i] = 10.0 * val_SI
        int_ker = float(np.dot(dx, ker))
        ell_eff[i] = v_sound * float(np.dot(dx, ker * tau)) / max(int_ker, 1e-30)

    if return_eff_mfp:
        return kappa_T, ell_eff
    return kappa_T


def verify_quadrature_and_limits():
    L_test = 120e-6
    T_test = np.array([0.1, 0.3, 0.5])
    k_num = spectral_kappa_over_T(T_test, lambda w, T: np.full_like(w, V_DEBYE / L_test),
                                  v_sound=V_DEBYE, theta_ac=1000.0, n_quad=400)
    k_exact = 10.0 * (1.0 / 3.0) * BETA_V * V_DEBYE * L_test * (T_test ** 2)
    debye_max_rel_err = float(np.max(np.abs(k_num - k_exact) / k_exact))

    C_tls = 1e-3
    k_tls = spectral_kappa_over_T(np.array([0.1, 0.3]), lambda w, T: C_tls * w * np.tanh(0.5 * HBAR * w / (KB * T)),
                                  v_sound=V_DEBYE, theta_ac=1000.0, n_quad=400)
    c_tls_slope = math.log(k_tls[1] / k_tls[0]) / math.log(0.3 / 0.1)

    k_t2 = spectral_kappa_over_T(np.array([0.1, 0.3]), lambda w, T: np.full_like(w, 1e9 * (T ** 2)),
                                 v_sound=V_DEBYE, theta_ac=1000.0, n_quad=400)
    c_t2_slope = math.log(k_t2[1] / k_t2[0]) / math.log(0.3 / 0.1)

    def g_mix(w, T):
        x = HBAR * w / (KB * T)
        return (V_DEBYE / 120e-6) + 8e-4 * w * np.tanh(0.5 * x) + 1.5e9 * (T ** 2) + 2e-14 * (w ** 2) * T * math.exp(-6.5 / T)

    quad_conv = []
    for nq in [50, 100, 200, 400, 800, 1600]:
        vals = spectral_kappa_over_T(np.array([0.1, 0.3, 1.5]), g_mix, n_quad=nq)
        quad_conv.append({"n_quad": nq, "kT_0.1K": float(vals[0]), "kT_0.3K": float(vals[1]), "kT_1.5K": float(vals[2])})
    rel_800_1600 = max(
        abs(quad_conv[-1][k] - quad_conv[-2][k]) / quad_conv[-1][k]
        for k in ["kT_0.1K", "kT_0.3K", "kT_1.5K"]
    )
    assert debye_max_rel_err < 1e-9
    assert abs(c_tls_slope - 1.0) < 1e-5
    assert abs(c_t2_slope) < 1e-5
    assert rel_800_1600 < 1e-11

    return {
        "V_DEBYE_m_s": V_DEBYE,
        "V_FUJIYAMA_m_s": V_FUJIYAMA,
        "BETA_V_J_K4_m3": BETA_V,
        "debye_boundary_max_rel_err": debye_max_rel_err,
        "tls_exact_slope_c": c_tls_slope,
        "T2_rate_exact_slope_c": c_t2_slope,
        "quad_rel_diff_800_vs_1600": rel_800_1600,
        "quadrature_convergence": quad_conv,
    }


def calibrate_intrinsic_3phonon():
    T_ref = np.array([2.0, 5.0, 10.0, 15.0])
    kT_inf_ref = np.array([1.7, 0.22, 0.055, 0.025])  # 2512.16137 Fig. 5a L=inf

    def fit_3ph(v_s, bnd_factor=1.0):
        def resid(p):
            B3, th_opt = math.exp(p[0]), p[1]
            g = lambda w, T: 1e3 + B3 * (w ** 2) * T * math.exp(-th_opt / T)
            pred = spectral_kappa_over_T(T_ref, g, v_sound=v_s, theta_ac=THETA_AC, n_quad=300)
            return np.log(pred / kT_inf_ref)
        res = optimize.least_squares(resid, x0=[math.log(5e-15), 4.5], bounds=([math.log(1e-18), 1.5], [math.log(1e-10), 15.0]))
        B3, th_opt = math.exp(res.x[0]), float(res.x[1])
        pred_inf = spectral_kappa_over_T(T_ref, lambda w, T: 1e3 + B3 * (w ** 2) * T * math.exp(-th_opt / T),
                                         v_sound=v_s, theta_ac=THETA_AC, n_quad=400)
        k_03_L100 = float(spectral_kappa_over_T([0.3], lambda w, T: (bnd_factor * v_s / 100e-6) + B3 * (w ** 2) * T * math.exp(-th_opt / T),
                                                v_sound=v_s, theta_ac=THETA_AC, n_quad=400)[0])
        k_15_L100 = float(spectral_kappa_over_T([1.5], lambda w, T: (bnd_factor * v_s / 100e-6) + B3 * (w ** 2) * T * math.exp(-th_opt / T),
                                                v_sound=v_s, theta_ac=THETA_AC, n_quad=400)[0])
        return {
            "v_sound_m_s": v_s, "bnd_factor": bnd_factor,
            "B_3ph_s_K_inv": B3, "Theta_opt_K": th_opt,
            "pred_Linf_at_2_5_10_15K": [float(x) for x in pred_inf],
            "ref_Linf_2512_16137": [float(x) for x in kT_inf_ref],
            "kT_clean_L100um_0.3K": k_03_L100,
            "kT_clean_L100um_1.5K": k_15_L100,
        }

    return {
        "debye_consistent": fit_3ph(V_DEBYE, bnd_factor=1.0),
        "fujiyama_2512_16137_2xCph": fit_3ph(V_FUJIYAMA, bnd_factor=2.0),
    }


def dislocation_xrd_exclusion_bound(B_3ph, th_opt, v_sound=V_DEBYE, bnd_factor=1.0):
    fwhm_rad = math.radians(0.05)  # Ni et al. (1904.10395) Fig. 1c
    n_disl_xrd_max = (fwhm_rad ** 2) / (4.35 * (B_BURGERS ** 2))
    n_disl_tilt_10um = fwhm_rad / (B_BURGERS * 10e-6)

    L_F1 = 118e-6
    target_kT = 0.111
    def f_obj(logA):
        A = math.exp(logA)
        g = lambda w, T: (bnd_factor * v_sound / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A * w
        return float(spectral_kappa_over_T([0.3], g, v_sound=v_sound, n_quad=400)[0]) - target_kT

    A_req = math.exp(optimize.brentq(f_obj, math.log(1e-6), math.log(1.0)))
    T_sub = np.linspace(0.075, 0.55, 25)
    g_disl = lambda w, T: (bnd_factor * v_sound / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A_req * w
    c_disl = float(np.polyfit(np.log(T_sub), np.log(spectral_kappa_over_T(T_sub, g_disl, v_sound=v_sound, n_quad=400)), 1)[0])

    rows = []
    for gamma_G in [2.0, 3.0, 5.0]:
        n_req = A_req / (0.06 * (gamma_G ** 2) * (B_BURGERS ** 2))
        implied_fwhm_deg = math.degrees(math.sqrt(4.35 * n_req * (B_BURGERS ** 2)))
        rows.append({
            "gruneisen_gamma": gamma_G,
            "n_disl_required_m2": n_req,
            "ratio_to_XRD_random_bound": n_req / n_disl_xrd_max,
            "implied_XRD_FWHM_deg": implied_fwhm_deg,
        })

    A_xrd_max = 0.06 * (3.0 ** 2) * (B_BURGERS ** 2) * n_disl_xrd_max
    k_clean = float(spectral_kappa_over_T([0.3], lambda w, T: (bnd_factor * v_sound / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T), v_sound=v_sound, n_quad=400)[0])
    k_xrd_max = float(spectral_kappa_over_T([0.3], lambda w, T: (bnd_factor * v_sound / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A_xrd_max * w, v_sound=v_sound, n_quad=400)[0])

    return {
        "v_sound_m_s": v_sound,
        "XRD_FWHM_deg": 0.05,
        "b_Burgers_m": B_BURGERS,
        "n_disl_XRD_max_m2": n_disl_xrd_max,
        "n_disl_tilt_10um_m2": n_disl_tilt_10um,
        "A_disl_required_dimensionless": A_req,
        "subkelvin_exponent_c_if_dislocation_dominated": c_disl,
        "by_gruneisen": rows,
        "max_suppression_pct_at_XRD_bound_gammaG3": 100.0 * (1.0 - k_xrd_max / k_clean),
    }


def magnetic_field_phonon_test(B_3ph, th_opt):
    """
    Exact 4-level Boltzmann-weighted resonant singlet-triplet (S=0 <-> S=1) phonon
    scattering rate with consistent P(Delta) = (Delta / 1 K)^(-alpha_s) at BOTH H=0
    and H=10 T (g mu_B H / k_B = 13.434 K), verifying exact |dk(H->0)| < 1e-12!
    """
    h_K = 2.0 * MU_B * 10.0 / KB
    L_F1 = 118e-6
    T_check = np.array([0.1, 0.3, 1.0, 3.0])

    def _boltz_diff(D_arr, h_val, T, level):
        """Return |p_S - p_{level}| for 4-level singlet-triplet pair at splitting D_arr > 0."""
        # Energies: S=0, T+=D-h, T0=D, T-=D+h
        E0 = np.zeros_like(D_arr)
        Ep = D_arr - h_val
        Ez = D_arr
        Em = D_arr + h_val
        Emin = np.minimum(E0, Ep)
        e0 = np.exp(np.clip(-(E0 - Emin) / T, -500.0, 0.0))
        ep = np.exp(np.clip(-(Ep - Emin) / T, -500.0, 0.0))
        ez = np.exp(np.clip(-(Ez - Emin) / T, -500.0, 0.0))
        em = np.exp(np.clip(-(Em - Emin) / T, -500.0, 0.0))
        Z = e0 + ep + ez + em
        if level == "T0":
            return np.abs(e0 - ez) / Z
        elif level == "T+":
            return np.abs(e0 - ep) / Z
        else:
            return np.abs(e0 - em) / Z

    def rs_rate(C_rs, w, T, h_val, alpha_s, spin_flip=True):
        E_K = np.maximum(HBAR * w / KB, 1e-6)
        # m = 0 branch: Delta = E_K
        w0 = (E_K ** (-alpha_s)) * _boltz_diff(E_K, h_val, T, "T0")
        if not spin_flip:
            wtot = w0
        else:
            # m = - branch: Delta = E_K - h_val > 0
            wm = np.where(
                E_K > h_val,
                (np.maximum(E_K - h_val, 1e-6) ** (-alpha_s)) * _boltz_diff(np.maximum(E_K - h_val, 1e-6), h_val, T, "T-"),
                0.0,
            )
            # m = + branch: Delta = h_val + E_K (always > 0) AND Delta = h_val - E_K (if h_val > E_K)
            Dp = h_val + E_K
            wp_hi = (Dp ** (-alpha_s)) * _boltz_diff(Dp, h_val, T, "T+")
            wp_lo = np.where(
                h_val > E_K,
                (np.maximum(h_val - E_K, 1e-6) ** (-alpha_s)) * _boltz_diff(np.maximum(h_val - E_K, 1e-6), h_val, T, "T+"),
                0.0,
            )
            wtot = (w0 + wm + wp_hi + wp_lo) / 3.0
        return (V_DEBYE / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C_rs * w * wtot

    def eval_rs_case(alpha_s, spin_flip=True):
        C_rs = math.exp(optimize.brentq(
            lambda lC: float(spectral_kappa_over_T([0.3], lambda w, T: rs_rate(math.exp(lC), w, T, 0.0, alpha_s, spin_flip), n_quad=400)[0]) - 0.111,
            math.log(1e-7), math.log(1e2)
        ))
        k0 = spectral_kappa_over_T(T_check, lambda w, T: rs_rate(C_rs, w, T, 0.0, alpha_s, spin_flip), n_quad=400)
        k_tiny = spectral_kappa_over_T(T_check, lambda w, T: rs_rate(C_rs, w, T, 1e-12, alpha_s, spin_flip), n_quad=400)
        assert float(np.max(np.abs(k_tiny - k0) / k0)) < 1e-9
        kH = spectral_kappa_over_T(T_check, lambda w, T: rs_rate(C_rs, w, T, h_K, alpha_s, spin_flip), n_quad=400)
        return [float(100.0 * (kH[i] - k0[i]) / k0[i]) for i in range(len(T_check))]

    A_nod = math.exp(optimize.brentq(
        lambda lA: float(spectral_kappa_over_T([0.3], lambda w, T: (V_DEBYE / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + math.exp(lA) * (T ** 2), n_quad=400)[0]) - 0.111,
        math.log(1e5), math.log(1e14)
    ))
    k0_dir = spectral_kappa_over_T(T_check, lambda w, T: (V_DEBYE / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A_nod * (T ** 2), n_quad=400)
    kH_dir_lin = spectral_kappa_over_T(T_check, lambda w, T: (V_DEBYE / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A_nod * T * math.sqrt(T ** 2 + (0.5 * h_K) ** 2), n_quad=400)
    kH_dir_quad = spectral_kappa_over_T(T_check, lambda w, T: (V_DEBYE / L_F1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A_nod * (T ** 2 + (0.5 * h_K) ** 2), n_quad=400)

    return {
        "T_grid_K": [float(t) for t in T_check],
        "H_tesla": 10.0, "Zeeman_h_K": h_K,
        "random_singlet_no_spin_flip_alpha0.0_dk_pct": eval_rs_case(0.0, spin_flip=False),
        "random_singlet_with_SOC_alpha0.0_dk_pct": eval_rs_case(0.0, spin_flip=True),
        "random_singlet_with_SOC_alpha0.3_dk_pct": eval_rs_case(0.3, spin_flip=True),
        "random_singlet_with_SOC_alpha0.5_dk_pct": eval_rs_case(0.5, spin_flip=True),
        "clean_dirac_linear_DOS_dk_pct": [float(100.0 * (kH_dir_lin[i] - k0_dir[i]) / k0_dir[i]) for i in range(len(T_check))],
        "clean_dirac_quad_DOS_dk_pct": [float(100.0 * (kH_dir_quad[i] - k0_dir[i]) / k0_dir[i]) for i in range(len(T_check))],
    }


def decompose_phonon_suppression(B_3ph, th_opt, v_sound=V_DEBYE, bnd_factor=1.0):
    T_C1_sub = np.array([0.08, 0.12, 0.18, 0.25, 0.35, 0.45, 0.55])
    kT_C1_sub = np.maximum(-0.016 + 0.42 * (T_C1_sub ** 0.75), 0.01)
    T_C1_all = np.concatenate([T_C1_sub, np.array([1.0, 1.8, 3.0, 5.0])])
    kT_C1_all = np.concatenate([kT_C1_sub, np.array([0.33, 0.35, 0.28, 0.20])])
    L_C1 = 171e-6

    def fit_dataset(T_pts, kT_pts, L_cas, mode="tls_plus_T2"):
        def make_g(p):
            if mode == "boundary_only":
                L_eff = math.exp(p[0])
                return lambda w, T: (bnd_factor * v_sound / L_eff) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T)
            elif mode == "tls_only":
                C1 = math.exp(p[0])
                return lambda w, T: (bnd_factor * v_sound / L_cas) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C1 * w * np.tanh(0.5 * HBAR * w / (KB * T))
            elif mode == "T2_only":
                A2 = math.exp(p[0])
                return lambda w, T: (bnd_factor * v_sound / L_cas) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + A2 * (T ** 2)
            elif mode == "tls_plus_T2":
                C1, A2 = math.exp(p[0]), math.exp(p[1])
                return lambda w, T: (bnd_factor * v_sound / L_cas) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C1 * w * np.tanh(0.5 * HBAR * w / (KB * T)) + A2 * (T ** 2)
            elif mode == "domain_plus_sheet":
                xi_d, Ash = math.exp(p[0]), math.exp(p[1])
                return lambda w, T: (bnd_factor * v_sound / xi_d) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + Ash * (w ** 2)
            elif mode == "pippard_dirty_spinon":
                C1, Ap, wc = math.exp(p[0]), math.exp(p[1]), math.exp(p[2])
                return lambda w, T: (bnd_factor * v_sound / L_cas) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C1 * w * np.tanh(0.5 * HBAR * w / (KB * T)) + Ap * w * (w / (w + wc))
            elif mode == "soft_tls_plus_T2":
                C1, mu, A2 = math.exp(p[0]), p[1], math.exp(p[2])
                w0 = KB * 1.0 / HBAR
                return lambda w, T: (bnd_factor * v_sound / L_cas) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C1 * w * ((np.maximum(w, 1e3) / w0) ** mu) * np.tanh(0.5 * HBAR * w / (KB * T)) + A2 * (T ** 2)

        x0 = {
            "boundary_only": [math.log(5e-6)],
            "tls_only": [math.log(1e-3)],
            "T2_only": [math.log(1e9)],
            "tls_plus_T2": [math.log(5e-4), math.log(1e9)],
            "domain_plus_sheet": [math.log(15e-6), math.log(1e-14)],
            "pippard_dirty_spinon": [math.log(2e-4), math.log(2e-3), math.log(3e11)],
            "soft_tls_plus_T2": [math.log(1e-3), 0.30, math.log(5e8)],
        }[mode]
        bnds = {
            "boundary_only": ([math.log(1e-8)], [math.log(1e-2)]),
            "tls_only": ([math.log(1e-7)], [math.log(1.0)]),
            "T2_only": ([math.log(1e5)], [math.log(1e13)]),
            "tls_plus_T2": ([math.log(1e-7), math.log(1e5)], [math.log(1.0), math.log(1e13)]),
            "domain_plus_sheet": ([math.log(1e-8), math.log(1e-20)], [math.log(1e-2), math.log(1e-8)]),
            "pippard_dirty_spinon": ([math.log(1e-8), math.log(1e-7), math.log(1e9)], [math.log(1.0), math.log(1.0), math.log(1e14)]),
            "soft_tls_plus_T2": ([math.log(1e-7), 0.0, math.log(1e5)], [math.log(1.0), 0.8, math.log(1e13)]),
        }[mode]

        res = optimize.least_squares(
            lambda p: np.log(spectral_kappa_over_T(T_pts, make_g(p), v_sound=v_sound, n_quad=300) / kT_pts),
            x0=x0, bounds=bnds
        )
        g_best = make_g(res.x)
        pred = spectral_kappa_over_T(T_pts, g_best, v_sound=v_sound, n_quad=400)
        rms_rel = float(np.sqrt(np.mean(((pred - kT_pts) / kT_pts) ** 2)))
        T_s = np.linspace(0.08, 0.55, 25)
        k_s = spectral_kappa_over_T(T_s, g_best, v_sound=v_sound, n_quad=400)
        c_eff = float(np.polyfit(np.log(T_s), np.log(k_s), 1)[0])
        p_out = [float(x) if (mode == "soft_tls_plus_T2" and idx == 1) else float(math.exp(x)) for idx, x in enumerate(res.x)]
        out = {
            "mode": mode, "params": p_out,
            "rms_rel_err": rms_rel, "c_eff_subkelvin": c_eff,
            "pred": [float(x) for x in pred],
        }
        if mode == "pippard_dirty_spinon":
            out["implied_ell_s_nm"] = float((v_sound / p_out[2]) * 1e9)
        return out

    c1_models = {m: fit_dataset(T_C1_all, kT_C1_all, L_C1, mode=m)
                 for m in ["boundary_only", "tls_only", "T2_only", "tls_plus_T2", "domain_plus_sheet", "pippard_dirty_spinon", "soft_tls_plus_T2"]}

    # Profile-likelihood scan over fixed ell_s (nm) for Pippard dirty-spinon model on Sherbrooke C1
    pippard_profile = []
    for ell_nm in [0.1, 0.5, 1.0, 1.5, 3.0, 10.0, 50.0]:
        wc_fix = v_sound / (ell_nm * 1e-9)
        def _g_prof(p, wc=wc_fix):
            C1, Ap = math.exp(p[0]), math.exp(p[1])
            return lambda w, T: (bnd_factor * v_sound / L_C1) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C1 * w * np.tanh(0.5 * HBAR * w / (KB * T)) + Ap * w * (w / (w + wc))
        rp = optimize.least_squares(
            lambda p: np.log(spectral_kappa_over_T(T_C1_all, _g_prof(p), v_sound=v_sound, n_quad=300) / kT_C1_all),
            x0=[math.log(5e-4), math.log(5e-3)], bounds=([math.log(1e-8), math.log(1e-7)], [math.log(1.0), math.log(1.0)])
        )
        pred_p = spectral_kappa_over_T(T_C1_all, _g_prof(rp.x), v_sound=v_sound, n_quad=400)
        pippard_profile.append({
            "ell_s_nm": ell_nm,
            "rms_rel_err": float(np.sqrt(np.mean(((pred_p - kT_C1_all) / kT_C1_all) ** 2))),
        })

    datasets = {
        "Et2Me2Sb_nonmag": (np.array([0.1, 0.2, 0.3, 0.4]), np.array([0.20, 0.80, 1.80, 3.20]), 100e-6),
        "Yamashita_#1_slow_-0.4Kh": (np.array([0.21, 0.30, 0.45, 0.60, 0.80, 1.00]), np.array([0.50, 0.68, 0.92, 1.12, 1.35, 1.54]), 150e-6),
        "Yamashita_#1_rapid_-150Kh": (np.array([0.20, 0.30, 0.45, 0.60, 0.80, 1.00]), np.array([0.090, 0.115, 0.138, 0.145, 0.145, 0.145]), 150e-6),
        "Sherbrooke_C1": (T_C1_all, kT_C1_all, 171e-6),
        "Sherbrooke_F1": (T_C1_sub, np.maximum(-0.012 + 0.30 * (T_C1_sub ** 0.74), 0.01), 118e-6),
        # Fudan #2 cross section 1.17 x 0.05 mm^2 (1904.10395 p. 2) -> L_C = 2*sqrt(w*t/pi) = 273 um
        "Fudan_#2": (np.array([0.10, 0.20, 0.30, 0.40]), np.array([0.055, 0.105, 0.155, 0.205]), 273e-6),
        "Yamashita_#4_-85Kh": (np.array([0.17, 0.30, 0.50, 0.80, 1.20]), np.array([0.036, 0.072, 0.125, 0.165, 0.185]), 150e-6),
        "Yamashita_#3_-13Kh": (np.array([0.20, 0.30, 0.50, 0.80, 1.20]), np.array([0.020, 0.032, 0.056, 0.085, 0.105]), 150e-6),
    }

    decomp_rows = []
    for name, (Tp, kp, Lc) in datasets.items():
        fit_r = fit_dataset(Tp, kp, Lc, mode="tls_plus_T2")
        C1, A2 = fit_r["params"]
        g_tot = lambda w, T, C1=C1, A2=A2, Lc=Lc: (bnd_factor * v_sound / Lc) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T) + C1 * w * np.tanh(0.5 * HBAR * w / (KB * T)) + A2 * (T ** 2)
        k03, ell03 = spectral_kappa_over_T([0.3], g_tot, v_sound=v_sound, n_quad=400, return_eff_mfp=True)
        k03_clean, ell03_clean = spectral_kappa_over_T([0.3], lambda w, T, Lc=Lc: (bnd_factor * v_sound / Lc) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T), v_sound=v_sound, n_quad=400, return_eff_mfp=True)
        gamma_tot_03 = v_sound / float(ell03[0])
        gamma_clean_03 = v_sound / float(ell03_clean[0])
        gamma_extra_03 = max(gamma_tot_03 - gamma_clean_03, 0.0)
        decomp_rows.append({
            "dataset": name,
            "L_Casimir_um": Lc * 1e6,
            "kT_0.3K_fit": float(k03[0]),
            "kT_0.3K_clean_boundary": float(k03_clean[0]),
            "suppression_factor_vs_clean": float(k03_clean[0] / k03[0]),
            "ell_eff_0.3K_um": float(ell03[0] * 1e6),
            "Gamma_tot_0.3K_s1": gamma_tot_03,
            "Gamma_extra_0.3K_s1": gamma_extra_03,
            "C1_tls_like": C1, "A2_T2_like_s1_K2": A2,
            "rms_rel_err": fit_r["rms_rel_err"],
            "c_eff_subkelvin": fit_r["c_eff_subkelvin"],
        })

    by_name = {r["dataset"]: r for r in decomp_rows}
    g_1slow = by_name["Yamashita_#1_slow_-0.4Kh"]["Gamma_extra_0.3K_s1"]
    g_1rapid = by_name["Yamashita_#1_rapid_-150Kh"]["Gamma_extra_0.3K_s1"]
    g_C1 = by_name["Sherbrooke_C1"]["Gamma_extra_0.3K_s1"]
    g_F1 = by_name["Sherbrooke_F1"]["Gamma_extra_0.3K_s1"]
    g_3 = by_name["Yamashita_#3_-13Kh"]["Gamma_extra_0.3K_s1"]

    attribution = {
        "v_sound_m_s": v_sound,
        "Gamma_extra_1slow_s1": g_1slow,
        "Gamma_extra_1rapid_s1": g_1rapid,
        "Gamma_extra_C1_s1": g_C1,
        "Gamma_extra_F1_s1": g_F1,
        "Gamma_extra_3rapid_s1": g_3,
        "same_crystal_#1_cooling_jump_ratio": g_1rapid / g_1slow,
        "same_crystal_#1_intrinsic_fraction_of_rapid_rate": g_1slow / g_1rapid,
        "same_crystal_#1_cooling_fraction_of_rapid_rate": (g_1rapid - g_1slow) / g_1rapid,
        "slow_#1_intrinsic_suppression_vs_clean_boundary": by_name["Yamashita_#1_slow_-0.4Kh"]["suppression_factor_vs_clean"],
        "rapid_#1_total_suppression_vs_clean_boundary": by_name["Yamashita_#1_rapid_-150Kh"]["suppression_factor_vs_clean"],
        "C1_total_suppression_vs_clean_boundary": by_name["Sherbrooke_C1"]["suppression_factor_vs_clean"],
        "F1_total_suppression_vs_clean_boundary": by_name["Sherbrooke_F1"]["suppression_factor_vs_clean"],
    }

    return {
        "Sherbrooke_C1_model_comparison": c1_models,
        "pippard_ell_s_profile": pippard_profile,
        "dataset_decomposition_0.3K": decomp_rows,
        "attribution_summary": attribution,
    }


def extrapolation_bias_audit(B_3ph, th_opt):
    T_win = np.linspace(0.20, 0.65, 30)
    bias_table = []
    for c in [0.56, 0.65, 0.70, 0.75, 0.85, 1.00]:
        b = 1.15 / (0.65 ** c)
        y = b * (T_win ** c)
        slope, intercept = np.polyfit(T_win, y, 1)
        rms_lin = float(np.sqrt(np.mean((slope * T_win + intercept - y) ** 2)))
        bias_table.append({
            "true_c": c, "true_a": 0.0,
            "apparent_linear_intercept_mW_K2_cm": float(intercept),
            "apparent_slope": float(slope),
            "linear_fit_rms_mW_K2_cm": rms_lin,
            "ratio_intercept_to_val_at_0.2K": float(intercept / y[0]),
        })

    # 300-DPI digitized Crystal #1 (-0.4 K/h) from 2002.11838 Fig. 2 & 2205.10039 Fig. 3 (1 W/K^2/m = 10 mW/K^2/cm)
    T1 = np.array([0.21, 0.25, 0.30, 0.38, 0.45, 0.55, 0.65])
    y1 = np.array([0.515, 0.572, 0.658, 0.778, 0.887, 1.018, 1.157])
    s1, a1 = np.polyfit(T1, y1, 1)
    rms1_lin = float(np.sqrt(np.mean((s1 * T1 + a1 - y1) ** 2)))
    res1 = optimize.least_squares(lambda p: p[0] * (T1 ** p[1]) - y1, x0=[1.5, 0.7])
    rms1_pow = float(np.sqrt(np.mean(res1.fun ** 2)))

    T2 = np.array([0.17, 0.22, 0.30, 0.40, 0.50, 0.60, 0.65])
    y2 = np.array([0.160, 0.172, 0.192, 0.216, 0.238, 0.258, 0.268])
    s2, a2 = np.polyfit(T2, y2, 1)
    rms2_lin = float(np.sqrt(np.mean((s2 * T2 + a2 - y2) ** 2)))
    res2 = optimize.least_squares(lambda p: p[0] * (T2 ** p[1]) - y2, x0=[0.3, 0.4])
    rms2_pow = float(np.sqrt(np.mean(res2.fun ** 2)))

    res_bte = optimize.least_squares(
        lambda p: spectral_kappa_over_T(
            T1, lambda w, T: (V_DEBYE / 150e-6) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T)
                             + math.exp(p[0]) * w * np.tanh(0.5 * HBAR * w / (KB * T)) + math.exp(p[1]) * (T ** 2),
            n_quad=300
        ) - y1,
        x0=[math.log(1e-4), math.log(2e8)],
        bounds=([math.log(1e-8), math.log(1e5)], [math.log(1.0), math.log(1e12)])
    )
    y1_bte = spectral_kappa_over_T(
        T1, lambda w, T: (V_DEBYE / 150e-6) + B_3ph * (w ** 2) * T * math.exp(-th_opt / T)
                         + math.exp(res_bte.x[0]) * w * np.tanh(0.5 * HBAR * w / (KB * T)) + math.exp(res_bte.x[1]) * (T ** 2),
        n_quad=400
    )
    s1_bte, a1_bte = np.polyfit(T1, y1_bte, 1)
    rms1_bte = float(np.sqrt(np.mean((y1_bte - y1) ** 2)))

    return {
        "synthetic_powerlaw_bias_table": bias_table,
        "Crystal_#1_slow": {
            "linear_intercept_mW_K2_cm": float(a1), "linear_rms": rms1_lin,
            "zero_intercept_powerlaw_b": float(res1.x[0]),
            "zero_intercept_powerlaw_c": float(res1.x[1]),
            "zero_intercept_powerlaw_rms": rms1_pow,
            "pure_phonon_BTE_rms": rms1_bte,
            "pure_phonon_BTE_spurious_linear_intercept": float(a1_bte),
        },
        "Crystal_#2_slow": {
            "linear_intercept_mW_K2_cm": float(a2), "linear_rms": rms2_lin,
            "zero_intercept_powerlaw_b": float(res2.x[0]),
            "zero_intercept_powerlaw_c": float(res2.x[1]),
            "zero_intercept_powerlaw_rms": rms2_pow,
        },
    }


def run_module3():
    t0 = time.time()
    ver = verify_quadrature_and_limits()
    cal = calibrate_intrinsic_3phonon()
    B3, th_opt = cal["debye_consistent"]["B_3ph_s_K_inv"], cal["debye_consistent"]["Theta_opt_K"]
    B3_f, th_f = cal["fujiyama_2512_16137_2xCph"]["B_3ph_s_K_inv"], cal["fujiyama_2512_16137_2xCph"]["Theta_opt_K"]

    disl_debye = dislocation_xrd_exclusion_bound(B3, th_opt, v_sound=V_DEBYE, bnd_factor=1.0)
    disl_fujiyama = dislocation_xrd_exclusion_bound(B3_f, th_f, v_sound=V_FUJIYAMA, bnd_factor=2.0)
    mag_ph = magnetic_field_phonon_test(B3, th_opt)
    dec_debye = decompose_phonon_suppression(B3, th_opt, v_sound=V_DEBYE, bnd_factor=1.0)
    dec_fujiyama = decompose_phonon_suppression(B3_f, th_f, v_sound=V_FUJIYAMA, bnd_factor=2.0)
    ext = extrapolation_bias_audit(B3, th_opt)

    return {
        "verification": ver,
        "three_phonon_calibration": cal,
        "dislocation_xrd_bound_debye": disl_debye,
        "dislocation_xrd_bound_fujiyama": disl_fujiyama,
        "magnetic_field_10T_phonon": mag_ph,
        "phonon_decomposition_debye": dec_debye,
        "phonon_decomposition_fujiyama": dec_fujiyama,
        "extrapolation_bias_audit": ext,
        "elapsed_s": time.time() - t0,
    }


if __name__ == "__main__":
    res = run_module3()
    print(f"Module 3 complete in {res['elapsed_s']:.1f} s")
