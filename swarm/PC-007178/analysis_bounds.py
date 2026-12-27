#!/usr/bin/env python3
"""
Pillar 1 & 2: Exact literature compilation, convention checks, and
model-independent algebraic / Cauchy-Schwarz / interference bounds on
the Yanase-Shimizu two-state admixture hypothesis for 199Hg.

All numbers are quoted strictly from the primary literature:
- Ban, Dobaczewski, Engel, Shukla, PRC 82, 015501 (2010), arXiv:1003.2598
- de Jesus & Engel, PRC 72, 045503 (2005), arXiv:nucl-th/0507031
- Dmitriev & Sen'kov, Phys. Atom. Nucl. 66, 1940 (2003), arXiv:nucl-th/0304048
- Yanase & Shimizu, PRC 102, 065502 (2020), arXiv:2006.15142
- Yanase, Shimizu, Higashiyama, Yoshinaga, PLB 841, 137897 (2023), arXiv:2210.08498
- Yoshinaga, Yanase, Higashiyama, JPCS 1643, 012006 (2020)
- Engel, Annu. Rev. Nucl. Part. Sci. 75, 129 (2025), arXiv:2501.02744
"""

import json
import math
import os
import numpy as np
from scipy.optimize import minimize_scalar

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# Units:
#   a0, a1, a2 in 10^{-2} e fm^3 (Engel / Ban / Yanase-Shimizu sign convention:
#     F0 = +g*g0/(8 pi mN), F1 = -g*g1/(16 pi mN), F2 = +g*g2/(8 pi mN), tau_z(n) = +1)
#   s_N = s_p + s_n in fm^2
#   b in 10^{-2} e fm^3, related to s_n by Ban Eq.(6)-(7):
#     d_n = e g / (4 pi^2 mN) ln(mN/m_pi) (g0 - g2) sigma_z
#     b / (s_n - s_p) = (hbar*c) / (4 pi^2 mN) ln(mN/m_pi) [in fm]

HBARC = 197.3269804  # MeV fm
MN = 938.9187        # MeV (isoscalar nucleon mass)
MPI = 139.57039      # MeV (charged pion mass; check sensitivity to neutral 134.977)
CONV_B_TO_S = (HBARC / (4.0 * math.pi**2 * MN)) * math.log(MN / MPI)  # fm
CONV_B_TO_S_PI0 = (HBARC / (4.0 * math.pi**2 * MN)) * math.log(MN / 134.9768)

# LSSM reference states from Yanase & Shimizu (2020) Table III & Yanase et al. (2023) Table 3
LSSM_1 = {"a0": 8.0, "a1": 7.8, "a2": 14.7, "s": 2.46, "sp": 0.02, "sn": 2.44,
          "S_p12": 0.93, "mu": 0.459, "BE2_52_sum": 22.9, "BE2_32_sum": 17.6}
LSSM_2 = {"a0": -0.05, "a1": 0.4, "a2": 1.3, "s": -1.46, "sp": -0.0001, "sn": -1.46,
          "S_p12": 0.05, "mu": 0.612, "BE2_52_sum": 3.7, "BE2_32_sum": 11.2}
IPM = {"a0": 8.4, "a1": 8.4, "a2": 16.7, "s": 2.84}

# Target models (a0, a1, a2 in 10^-2 e fm^3; b in 10^-2 e fm^3 where reported; s in fm^2)
TARGETS = {
    "HF_SLy4":      {"a0": 1.3,   "a1": -0.6,   "a2": 2.2,   "b": 0.3,  "beta": -0.13, "Eexc": 0.97, "src": "Ban 2010 Tbl IV"},
    "HF_SIII":      {"a0": 1.2,   "a1":  0.5,   "a2": 1.6,   "b": 0.4,  "beta": -0.11, "Eexc": 0.00, "src": "Ban 2010 Tbl IV"},
    "HF_SV":        {"a0": 0.9,   "a1": -0.01,  "a2": 1.6,   "b": 0.2,  "beta": -0.11, "Eexc": 0.68, "src": "Ban 2010 Tbl IV"},
    "HFB_SLy4":     {"a0": 1.3,   "a1": -0.6,   "a2": 2.4,   "b": 0.7,  "beta": -0.10, "Eexc": 0.83, "src": "Ban 2010 Tbl IV"},
    "HFB_SkM*_sph": {"a0": 4.1,   "a1": -2.7,   "a2": 6.9,   "b": 1.3,  "beta":  0.00, "Eexc": 0.82, "src": "Ban 2010 Tbl IV"},
    "HF_SLy4_unproj": {"a0": 3.9, "a1": -1.9,   "a2": 6.6,   "b": 0.9,  "beta": -0.13, "Eexc": 0.97, "src": "Ban 2010 Tbl III (b=3*0.3)"},
    "QRPA_SkM*":    {"a0": 0.9,   "a1":  7.0,   "a2": 2.2,   "b": None, "beta":  0.00, "Eexc": None, "src": "deJesus 2005 Tbl III"},
    "QRPA_SLy4":    {"a0": 0.3,   "a1":  9.0,   "a2": 1.3,   "b": None, "beta":  0.00, "Eexc": None, "src": "deJesus 2005 Tbl III"},
    "QRPA_SIII":    {"a0": 1.0,   "a1":  5.7,   "a2": 2.5,   "b": None, "beta":  0.00, "Eexc": None, "src": "deJesus 2005 Tbl III"},
    "QRPA_SkP":     {"a0": 0.2,   "a1":  6.5,   "a2": 1.1,   "b": None, "beta":  0.00, "Eexc": None, "src": "deJesus 2005 Tbl III"},
    "QRPA_SkO'":    {"a0": 1.0,   "a1":  7.4,   "a2": 1.8,   "b": None, "beta":  0.00, "Eexc": None, "src": "deJesus 2005 Tbl III"},
    "RPA_DSA":      {"a0": 0.04,  "a1":  5.5,   "a2": 0.9,   "b": 2.10 * CONV_B_TO_S * 100.0, "beta": 0.00, "Eexc": None, "src": "Dmitriev 2003/2005"},
    "PTSM_2020_raw":  {"a0": 0.171, "a1": -1.608, "a2": 6.599, "b": None, "beta": None, "Eexc": None, "src": "Yoshinaga 2020 JPCS 1643 Tbl 3 (raw)"},
    "PTSM_2020_flip": {"a0": 0.171, "a1": +1.608, "a2": 6.599, "b": None, "beta": None, "Eexc": None, "src": "Yoshinaga 2020 JPCS 1643 Tbl 3 (F1 flipped to Engel conv.)"},
    "PTSM_2018_E25":  {"a0": 1.1,   "a1":  1.4,   "a2": 3.3,   "b": None, "beta": None, "Eexc": None, "src": "Yoshinaga 2018 via Engel 2025 Tbl 3"},
}

# Control nucleus: 211Rn (Z=86, N=125), single 3p1/2 neutron hole, spherical, NO low-lying 1/2_2-
RN211_BAN = {
    "SLy4": {"a0": 4.2, "a1": -1.8,  "a2": 7.1, "b": 1.6},
    "SkM*": {"a0": 4.2, "a1": -2.8,  "a2": 7.8, "b": 1.5},
    "SIII": {"a0": 3.4, "a1": -0.04, "a2": 6.4, "b": 1.5},
}

# Analytical HO IPM check for s_n of 199Hg (nu 2p1/2, n=2, l=1, j=1/2, A=199)
def ho_ipm_sn(A=199, n_rad=2, l=1, j=0.5, Z=80):
    """Compute s_n for a single nucleon in HO state (n_rad, l, j) from Yanase et al. (2023) Eq. (4).
    Note: Eq.(4) in 2210.08498 gives
      S2,k = (1/6) d_k (r^2 - <r^2>_ch) + (2/15) sum_j d_j (Q_jk - <Q_jk>_ch),
    where Ban Eq.(4) writes:
      S_nucleon = (1/6) d (r^2 - <r^2>_ch) + (1/5) [r (r.d) - (1/3) r^2 d].
    Check factor: Q_jk = 3/2 (r_j r_k - 1/3 r^2 delta_jk), so (2/15)*Q_jk = (1/5)*(r_j r_k - 1/3 r^2 delta_jk). Exact match!
    """
    hbar_omega = 41.0 * A**(-1.0 / 3.0)
    b_ho = math.sqrt(HBARC**2 / (MN * hbar_omega))  # fm
    r2_nl = b_ho**2 * (2 * n_rad + l + 1.5)
    # Estimate <r^2>_ch from 50-82 filled proton shells + 2 holes in 2s1/2/1d3/2/0h11/2
    # Wait: Yanase 2023 says rms charge radius = 5.3 fm -> <r^2>_ch = 28.09 fm^2 (expt 5.4 fm -> 29.16)
    r2_ch_ho = 5.3**2
    r2_ch_expt = 5.447**2  # standard 199Hg charge radius ~ 5.45 fm; also test 5.4^2
    # For j=l-1/2=1/2, l=1, m=+1/2:
    #   <sigma_z> = -1/3
    #   <(r_hat . sigma) r_hat_z> = <sigma_z> - ? No! r_hat.sigma maps l=1,j=1/2 -> l=0,j=1/2, and <l=1,j=1/2| r_hat (r_hat.sigma) |l=1,j=1/2>
    #   Compute explicitly using Y_1m spinors!
    #   |l=1, j=1/2, m=+1/2> = sqrt(2/3) Y_{1,+1} |down> - sqrt(1/3) Y_{1,0} |up>
    #   Let's integrate [ (r_hat . sigma) r_hat_z - (1/3) sigma_z ] over solid angle analytically:
    #     r_hat_z = cos(t)
    #     (r_hat . sigma) = cos(t) sig_z + sin(t) (cos p sig_x + sin p sig_y)
    #   For Y_10 |up>:  <| cos^2 t |> = 3/5, <sigma_z> = +1 -> term1 = 3/5.
    #   For Y_11 |dn>:  <| cos^2 t |> = 1/5, <sigma_z> = -1 -> term1 = -1/5.
    #   Cross term: <Y_11 dn | sin t cos t e^{-ip} | Y_10 up> + c.c.
    #     Wait: Y_11 = -sqrt(3/8pi) sin t e^{ip}, Y_10 = sqrt(3/4pi) cos t
    #     Integral = 2 * (-sqrt(2/3)*sqrt(1/3)) * (-sqrt(3/8pi)*sqrt(3/4pi)) * 2pi * int_{-1}^1 sin^2 t cos^2 t d(cos t)
    #     int_{-1}^1 (1-x^2) x^2 dx = 2*(1/3 - 1/5) = 4/15
    #     prefactor = 2 * (sqrt(2)/3) * (3/(4pi*sqrt(2))) * 2pi = 1.0
    #     Cross = 1.0 * 4/15 = +4/15.
    #   Weighted diagonal = (1/3)*(3/5) + (2/3)*(-1/5) = 1/15.
    #   Total <(r_hat.sigma) r_hat_z> = 1/15 + 4/15 = +1/3!! Wait check sign:
    #     By identity (r_hat.sigma)^2 = 1 and r_hat.sigma = -sigma_r, r_hat.sigma is a unit vector reflection!
    #     In fact for ANY j=1/2 state, <r_hat_z (r_hat.sigma)> = -<sigma_z>?
    #     Check: sigma_z = |up><up| - |dn><dn|, and r_hat_z (r_hat.sigma) = (1/3) sigma_z + (2/3)[r_hat r_hat]^(2) . sigma^(1)
    #     Wait: for |1/2, +1/2>, the rank-2 quadrupole <r_hat r_hat>^(2) vanishes by Wigner-Eckart theorem?!
    #     NO! The tensor product [Y_2 \otimes sigma]^{(1)} has rank 1, so IT DOES NOT vanish for j=1/2!
    #     Let's verify exact integral numerically in the script!
    xs, ws = np.polynomial.legendre.leggauss(64)
    # Y_10(x) = sqrt(3/4pi) x, Y_11(x) = -sqrt(3/8pi) sqrt(1-x^2) e^{ip}
    # Let psi_up = -sqrt(1/3) Y_10, psi_dn = sqrt(2/3) Y_11 (stripped of e^{ip})
    c_u = -math.sqrt(1.0 / 3.0) * math.sqrt(3.0 / 2.0) * xs
    c_d =  math.sqrt(2.0 / 3.0) * (-math.sqrt(3.0 / 4.0)) * np.sqrt(1.0 - xs**2)
    sig_z = float(np.sum(ws * (c_u**2 - c_d**2)))
    # (r_hat.sigma) on (c_u, c_d e^{ip}):
    #   up component: x c_u + sqrt(1-x^2) c_d
    #   dn component: sqrt(1-x^2) c_u - x c_d  (times e^{ip})
    rs_u = xs * c_u + np.sqrt(1.0 - xs**2) * c_d
    rs_d = np.sqrt(1.0 - xs**2) * c_u - xs * c_d
    rhz_rs = float(np.sum(ws * xs * (c_u * rs_u + c_d * rs_d)))
    term2 = (1.0 / 5.0) * r2_nl * (rhz_rs - sig_z / 3.0)
    term1_53 = (1.0 / 6.0) * (r2_nl - r2_ch_ho) * sig_z
    term1_54 = (1.0 / 6.0) * (r2_nl - 5.4**2) * sig_z
    return {
        "hbar_omega_MeV": hbar_omega,
        "b_ho_fm": b_ho,
        "r2_2p12_fm2": r2_nl,
        "sigma_z": sig_z,
        "rhat_z_rhat_dot_sigma": rhz_rs,
        "term1_rch53": term1_53,
        "term1_rch54": term1_54,
        "term2": term2,
        "sn_total_rch53": term1_53 + term2,
        "sn_total_rch54": term1_54 + term2,
    }


def analyze_incoherent(target):
    """Test whether a convex combination p1*LSSM_1 + (1-p1)*LSSM_2 fits (a0, a1, a2, [s])."""
    res = {}
    for k in ["a0", "a1", "a2", "s"]:
        if k == "s":
            if target["b"] is None:
                continue
            val = target["b"] * 1e-2 / CONV_B_TO_S
        else:
            val = target[k]
        v1, v2 = LSSM_1[k], LSSM_2[k]
        p1 = (val - v2) / (v1 - v2)
        res[k] = {"target": val, "p1_inferred": p1, "p2_inferred": 1.0 - p1, "in_01": 0.0 <= p1 <= 1.0}
    # Best p1 minimizing max residual normalized by LSSM_1 (ground-state) scale
    keys = list(res.keys())
    def max_abs_resid_lssm1(p1):
        return max(abs(p1 * LSSM_1[k] + (1.0 - p1) * LSSM_2[k] - res[k]["target"]) / max(abs(LSSM_1[k]), 1.0) for k in keys)
    def rmse_norm_lssm1(p1):
        return math.sqrt(sum(((p1 * LSSM_1[k] + (1.0 - p1) * LSSM_2[k] - res[k]["target"]) / abs(LSSM_1[k]))**2 for k in keys) / len(keys))
    # Best p1 minimizing max relative deviation relative to the FITTED TARGET values
    def max_rel_err_target(p1):
        return max(abs(p1 * LSSM_1[k] + (1.0 - p1) * LSSM_2[k] - res[k]["target"]) / max(abs(res[k]["target"]), 1e-12) for k in keys)
    opt_max_lssm1 = minimize_scalar(max_abs_resid_lssm1, bounds=(0.0, 1.0), method="bounded")
    opt_l2 = minimize_scalar(rmse_norm_lssm1, bounds=(0.0, 1.0), method="bounded")
    opt_max_tgt = minimize_scalar(max_rel_err_target, bounds=(0.0, 1.0), method="bounded")
    # Refine opt_max_tgt over a dense grid + local bounded bracket (piecewise-linear max can have sharp kink!)
    p_grid = np.linspace(0.0, 1.0, 10001)
    g_vals = [max_rel_err_target(float(p)) for p in p_grid]
    ig = int(np.argmin(g_vals))
    lo_b = float(p_grid[max(0, ig - 2)])
    hi_b = float(p_grid[min(len(p_grid) - 1, ig + 2)])
    opt_max_tgt2 = minimize_scalar(max_rel_err_target, bounds=(lo_b, hi_b), method="bounded", options={"xatol": 1e-12})
    if opt_max_tgt2.fun < opt_max_tgt.fun:
        opt_max_tgt = opt_max_tgt2
    p1_lssm1 = float(opt_max_lssm1.x)
    p1_tgt = float(opt_max_tgt.x)
    res["best_p1_minmax"] = p1_lssm1
    res["minmax_rel_err_vs_lssm1"] = float(opt_max_lssm1.fun)
    res["best_p1_target_rel"] = p1_tgt
    res["minmax_rel_err_vs_target"] = float(opt_max_tgt.fun)
    res["target_rel_devs_at_p1_lssm1"] = {
        k: (p1_lssm1 * LSSM_1[k] + (1.0 - p1_lssm1) * LSSM_2[k] - res[k]["target"]) / res[k]["target"]
        for k in keys if abs(res[k]["target"]) > 1e-12
    }
    res["target_rel_devs_at_p1_target"] = {
        k: (p1_tgt * LSSM_1[k] + (1.0 - p1_tgt) * LSSM_2[k] - res[k]["target"]) / res[k]["target"]
        for k in keys if abs(res[k]["target"]) > 1e-12
    }
    res["best_p1_l2"] = float(opt_l2.x)
    res["l2_rel_err_vs_lssm1"] = float(opt_l2.fun)
    # Check a1 prediction at p1 inferred from (a0 + a2)/2
    p1_a0a2 = 0.5 * (res["a0"]["p1_inferred"] + res["a2"]["p1_inferred"])
    res["p1_from_a0a2"] = p1_a0a2
    res["a1_pred_at_p1_a0a2"] = p1_a0a2 * LSSM_1["a1"] + (1.0 - p1_a0a2) * LSSM_2["a1"]
    res["a1_deficit_vs_incoherent"] = target["a1"] - res["a1_pred_at_p1_a0a2"]
    return res


def analyze_coherent(target):
    """Exact minimum required off-diagonal matrix element |O_12| for coherent 2-state superposition:
         O(theta, phi) = cos^2(theta)*O_11 + sin^2(theta)*O_22 + sin(2*theta)*Re(e^{i*phi} O_12).
       For a single observable O_target, the global minimum of |Re(e^{i*phi} O_12)| over all theta in (0, pi/2) is:
         - 0 if O_target lies between O_11 and O_22 (inclusive),
         - sqrt((O_target - O_11)*(O_target - O_22)) if O_target lies strictly outside [min(O11,O22), max(O11,O22)]!
       Proof: f(p) = (t - (p*v1 + (1-p)*v2)) / (2*sqrt(p*(1-p))). Setting df/dp=0 when t is outside [v2,v1]:
         Let d1 = t - v1, d2 = t - v2 (same sign!). Then t - p*v1 - (1-p)*v2 = p*d1 + (1-p)*d2.
         By AM-GM: |p*d1 + (1-p)*d2| >= 2*sqrt(p*(1-p)*d1*d2), with equality at p* = |d2| / (|d1| + |d2|)!
         So |O_12|_min = sqrt(|d1 * d2|) EXACTLY!
    """
    out = {}
    for k in ["a0", "a1", "a2", "s"]:
        if k == "s":
            if target["b"] is None:
                continue
            t = target["b"] * 1e-2 / CONV_B_TO_S
        else:
            t = target[k]
        v1, v2 = LSSM_1[k], LSSM_2[k]
        lo, hi = min(v1, v2), max(v1, v2)
        if lo <= t <= hi:
            o12_min = 0.0
            p1_opt = (t - v2) / (v1 - v2)
        else:
            d1, d2 = t - v1, t - v2
            o12_min = math.sqrt(d1 * d2)
            p1_opt = abs(d2) / (abs(d1) + abs(d2))
        # Also evaluate |O_12| required at p1 = p1_from_a0a2 (clipped to (0.01, 0.99))
        p1_0 = (target["a0"] - LSSM_2["a0"]) / (LSSM_1["a0"] - LSSM_2["a0"])
        p1_2 = (target["a2"] - LSSM_2["a2"]) / (LSSM_1["a2"] - LSSM_2["a2"])
        p1_avg = min(max(0.5 * (p1_0 + p1_2), 0.01), 0.99)
        o12_at_a0a2 = (t - (p1_avg * v1 + (1.0 - p1_avg) * v2)) / (2.0 * math.sqrt(p1_avg * (1.0 - p1_avg)))
        # Also evaluate |O_12| required at p1 = 0.5 (equal mixing: sin(2*theta)=1, smallest possible denominator)
        o12_at_half = t - 0.5 * (v1 + v2)
        # Rank-1 Cauchy-Schwarz reference sqrt(|v1*v2|) (holds if operator is PSD/NSD)
        psd_ref = math.sqrt(abs(v1 * v2))
        out[k] = {
            "target": t,
            "v1": v1, "v2": v2,
            "O12_min_global": o12_min,
            "p1_at_min": p1_opt,
            "p2_at_min": 1.0 - p1_opt,
            "O12_req_at_p1_a0a2": o12_at_a0a2,
            "O12_req_at_p1_0.5": o12_at_half,
            "sqrt_abs_v1_v2": psd_ref,
            "exceeds_PSD_bound": o12_min > psd_ref,
            "ratio_to_v1": o12_min / abs(v1),
        }
    return out


def check_energy_denominator_correction():
    """Exact bound on how much E1 != E2 breaks Hermiticity of the 2x2 perturbative Schiff matrix.
    In Eq.(9) of Yanase & Shimizu (2020), for a superposition |Psi> = c1 |1> + c2 |2> with
    E_Psi = |c1|^2 E1 + |c2|^2 E2 (assuming H0 |i> = E_i |i>):
      delta_E = E2 - E1 = 0.458 MeV.
    Intermediate states sit at Type I ~ 7 MeV and Type III ~ 24 MeV (Fig. 5 of 2006.15142).
    """
    dE = 0.458
    E_I, E_III = 7.0, 24.0
    return {
        "E2_minus_E1_MeV": dE,
        "E_typeI_MeV": E_I,
        "E_typeIII_MeV": E_III,
        "max_rel_shift_typeI": dE / E_I,
        "max_rel_shift_typeIII": dE / E_III,
        "a1_shift_upper_bound_1e-2_efm3": LSSM_1["a1"] * (dE / E_I),
    }


def main():
    ipm_check = ho_ipm_sn(A=199, n_rad=2, l=1, j=0.5)
    print("=== Convention & HO IPM Checks ===")
    print(f"Ban b -> s_n conversion (m_pi+ = {MPI:.3f} MeV): {CONV_B_TO_S:.6f} fm  (1 / conv = {1/CONV_B_TO_S:.2f})")
    print(f"Ban b -> s_n conversion (m_pi0 = 134.977 MeV): {CONV_B_TO_S_PI0:.6f} fm")
    print(f"HO IPM 199Hg (nu 2p1/2, hbar*omega={ipm_check['hbar_omega_MeV']:.3f} MeV, b={ipm_check['b_ho_fm']:.4f} fm):")
    print(f"  <r^2>_2p12 = {ipm_check['r2_2p12_fm2']:.3f} fm^2, <sigma_z> = {ipm_check['sigma_z']:.6f}, <r_z(r.sigma)> = {ipm_check['rhat_z_rhat_dot_sigma']:.6f}")
    print(f"  term1 (r_ch=5.3) = {ipm_check['term1_rch53']:.4f}, (r_ch=5.4) = {ipm_check['term1_rch54']:.4f}")
    print(f"  term2 = {ipm_check['term2']:.4f}  (compare Yanase 2023 text: '2.98 fm^2'!)")
    print(f"  s_n^IPM = {ipm_check['sn_total_rch53']:.4f} (r_ch=5.3), {ipm_check['sn_total_rch54']:.4f} (r_ch=5.4)  (Yanase 2023 Tbl 3: 2.84 fm^2!)")
    print(f"  Corresponding b^IPM = {2.84 * CONV_B_TO_S * 100:.3f} x 10^-2 e fm^3 (compare Ban 211Rn b = 1.5-1.6, 199Hg SkM* b = 1.3!)")

    print("\n=== Incoherent 2-state admixture: p1 = |alpha|^2 inferred from each observable ===")
    print(f"{'Model':<16} {'p1(a0)':>8} {'p1(a1)':>8} {'p1(a2)':>8} {'p1(s)':>8} {'p1_opt':>7} {'err/v1':>7} {'err/tgt':>8} {'a1_pred':>8} {'a1_tgt':>8} {'deficit':>8}")
    incoh_all = {}
    coh_all = {}
    for name, tgt in TARGETS.items():
        inc = analyze_incoherent(tgt)
        coh = analyze_coherent(tgt)
        incoh_all[name] = inc
        coh_all[name] = coh
        p1_s = f"{inc['s']['p1_inferred']:8.3f}" if "s" in inc else "     ---"
        err_t = inc["minmax_rel_err_vs_target"]
        err_t_s = f"{err_t:8.3f}" if err_t < 100.0 else f"{err_t:8.1e}"
        print(f"{name:<16} {inc['a0']['p1_inferred']:8.3f} {inc['a1']['p1_inferred']:8.3f} "
              f"{inc['a2']['p1_inferred']:8.3f} {p1_s} {inc['best_p1_minmax']:7.3f} "
              f"{inc['minmax_rel_err_vs_lssm1']:7.3f} {err_t_s} {inc['a1_pred_at_p1_a0a2']:8.2f} {tgt['a1']:8.2f} {inc['a1_deficit_vs_incoherent']:8.2f}")

    ptsm18 = incoh_all["PTSM_2018_E25"]
    print("\n=== Detailed PTSM_2018_E25 (1.1, 1.4, 3.3) incoherent fit check ===")
    print(f"  At p1={ptsm18['best_p1_minmax']:.6f} (min max |resid|/v1 = {ptsm18['minmax_rel_err_vs_lssm1']*100:.3f}%):")
    print("    target-relative deviations:", {k: f"{v*100:+.3f}%" for k, v in ptsm18["target_rel_devs_at_p1_lssm1"].items()})
    print(f"  At p1={ptsm18['best_p1_target_rel']:.6f} (min max |resid|/|target| = {ptsm18['minmax_rel_err_vs_target']*100:.3f}%):")
    print("    target-relative deviations:", {k: f"{v*100:+.3f}%" for k, v in ptsm18["target_rel_devs_at_p1_target"].items()})

    print("\n=== Coherent 2-state admixture: exact minimum |O_12| required ===")
    print(f"{'Model':<16} {'|A1_12|min':>10} {'p1@min':>7} {'A1_12@a0a2':>11} {'|A1_12|/a1_1':>12} {'|s_12|min':>10} {'|A0_12|min':>10} {'|A2_12|min':>10}")
    for name, tgt in TARGETS.items():
        c = coh_all[name]
        s_str = f"{c['s']['O12_min_global']:10.3f}" if "s" in c else "       ---"
        print(f"{name:<16} {c['a1']['O12_min_global']:10.3f} {c['a1']['p1_at_min']:7.3f} "
              f"{c['a1']['O12_req_at_p1_a0a2']:11.3f} {c['a1']['ratio_to_v1']:12.3f} "
              f"{s_str} {c['a0']['O12_min_global']:10.3f} {c['a2']['O12_min_global']:10.3f}")

    # Verify AM-GM optimum numerically for HFB_SkM*_sph a1
    tgt_skm = TARGETS["HFB_SkM*_sph"]
    ps = np.linspace(1e-4, 1.0 - 1e-4, 100000)
    vals = np.abs(tgt_skm["a1"] - (ps * LSSM_1["a1"] + (1.0 - ps) * LSSM_2["a1"])) / (2.0 * np.sqrt(ps * (1.0 - ps)))
    num_min = float(np.min(vals))
    ana_min = coh_all["HFB_SkM*_sph"]["a1"]["O12_min_global"]
    print(f"\nCheck AM-GM exact bound for HFB SkM* a1=-2.7: analytic={ana_min:.6f}, grid={num_min:.6f}, diff={abs(ana_min-num_min):.2e}")
    print(f"PSD rank-1 ref sqrt(a1(1)*a1(2)) = {math.sqrt(LSSM_1['a1']*LSSM_2['a1']):.4f} (vs required {ana_min:.4f}, factor {ana_min/math.sqrt(LSSM_1['a1']*LSSM_2['a1']):.2f}x larger!)")
    # Also check: for HFB_SkM*_sph, if you require |A1_12| <= 0.5*a1(1) = 3.9, what is the lowest possible a1?
    for cap_frac in [0.25, 0.5, 0.75, 1.0]:
        cap = cap_frac * LSSM_1["a1"]
        a1_low = np.min(ps * LSSM_1["a1"] + (1.0 - ps) * LSSM_2["a1"] - 2.0 * np.sqrt(ps * (1.0 - ps)) * cap)
        print(f"  If |A1_12| <= {cap_frac:.2f}*a1(1) = {cap:.2f}: min achievable a1 = {a1_low:.3f} (at p1 = {ps[np.argmin(ps*LSSM_1['a1']+(1-ps)*LSSM_2['a1']-2*np.sqrt(ps*(1-ps))*cap)]:.3f})")

    # Simultaneous Ban Table IV vs 211Rn Table II comparison
    print("\n=== Control comparison: 211Rn (single spherical 3p1/2-1 hole, NO low-lying 1/2_2-) vs 199Hg HFB (SkM*, spherical) ===")
    for k in ["a0", "a1", "a2", "b"]:
        print(f"  {k}: 211Rn SkM* = {RN211_BAN['SkM*'][k]:6.2f}, 211Rn SLy4 = {RN211_BAN['SLy4'][k]:6.2f}, 211Rn SIII = {RN211_BAN['SIII'][k]:6.2f} | "
              f"199Hg SkM*(sph) = {TARGETS['HFB_SkM*_sph'][k]:6.2f}, 199Hg SLy4(unproj) = {TARGETS['HF_SLy4_unproj'][k]:6.2f}")

    # Rigid-rotor projection factor check: J/(J+1) = 1/3 for J=1/2, K=1/2
    print("\n=== Rigid-rotor projection factor check (Ban 2010 Tbl III vs Tbl IV) ===")
    for k in ["a0", "a1", "a2"]:
        ratio = TARGETS["HF_SLy4"][k] / TARGETS["HF_SLy4_unproj"][k]
        print(f"  SLy4 {k}: proj/unproj = {TARGETS['HF_SLy4'][k]:.3f} / {TARGETS['HF_SLy4_unproj'][k]:.3f} = {ratio:.4f} (rigid-rotor J/(J+1) = 1/3 = {1/3:.4f})")

    # Check Ban 2010 vs de Jesus 2005 with rigid-rotor factor 3 on deformed HF
    print("\n=== 3x projected Ban 2010 vs spherical de Jesus 2005 QRPA (and vs LSSM) ===")
    for force in ["SLy4", "SIII", "SkM*"]:
        bkey = "HFB_SkM*_sph" if force == "SkM*" else f"HF_{force}"
        qkey = f"QRPA_{force}"
        fac = 1.0 if force == "SkM*" else 3.0
        b = TARGETS[bkey]
        q = TARGETS[qkey]
        print(f"  {force:<5} (unproj x{fac:.0f}): Ban = ({b['a0']*fac:5.2f}, {b['a1']*fac:6.2f}, {b['a2']*fac:5.2f}) vs QRPA = ({q['a0']:5.2f}, {q['a1']:5.2f}, {q['a2']:5.2f})")

    # Spectroscopic factor & B(E2) bounds for incoherent mixture
    print("\n=== EM / Transfer observable constraints on p1 = |alpha|^2 (incoherent) ===")
    for name in ["HF_SLy4", "HF_SIII", "HF_SV", "HFB_SLy4", "HFB_SkM*_sph"]:
        p1 = incoh_all[name]["p1_from_a0a2"]
        p1_c = min(max(p1, 0.0), 1.0)
        S_pred = p1_c * LSSM_1["S_p12"] + (1 - p1_c) * LSSM_2["S_p12"]
        be2_52 = p1_c * LSSM_1["BE2_52_sum"] + (1 - p1_c) * LSSM_2["BE2_52_sum"]
        be2_32 = p1_c * LSSM_1["BE2_32_sum"] + (1 - p1_c) * LSSM_2["BE2_32_sum"]
        print(f"  {name:<14}: p1(a0,a2)={p1_c:.3f} => S(2p1/2)={S_pred:.2f} (expt 0.70(35)/1.10), "
              f"sum B(E2;5/2->1/2)={be2_52:.1f} (expt 22.4(10)), sum B(E2;3/2->1/2)={be2_32:.1f} (expt 24.2(20))")

    # Energy denominator bound
    ed = check_energy_denominator_correction()
    print(f"\n=== Energy-denominator non-Hermiticity bound ===")
    print(f"  dE/E_I = {ed['max_rel_shift_typeI']:.4f}, dE/E_III = {ed['max_rel_shift_typeIII']:.4f}, max shift on a1 = {ed['a1_shift_upper_bound_1e-2_efm3']:.3f} x 10^-2 e fm^3")

    # Save JSON summary
    summary = {
        "conv_b_to_s_fm": CONV_B_TO_S,
        "conv_b_to_s_pi0_fm": CONV_B_TO_S_PI0,
        "ho_ipm_check": ipm_check,
        "incoherent": incoh_all,
        "coherent": coh_all,
        "energy_denominator_bound": ed,
        "rn211_control": RN211_BAN,
    }
    out_path = os.path.join(SCRIPT_DIR, "bounds_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
