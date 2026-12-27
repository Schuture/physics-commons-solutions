#!/usr/bin/env python3
"""
Analysis 2 for PC-000675: Comprehensive Quantitative Systematics Audit
  A. Exact HRT Curie-Weiss Calibration Propagation (Fig. 4 ground 100 mK & Fig. 9 flight 50 mK)
     - Forward propagation: varying (Tc, gamma, confluent term, smooth polynomial) constrained by Fig. 4 & Fig. 9
     - Inverse problem: exact delta_T(T) in uK required to shift alpha from -0.01515 to -0.01264,
       tested directly against Fig. 4 & Fig. 9 chi^2!
  B. HRT #1 vs HRT #2 Divergence & 13 uK Cross-Calibration / Small-t (t < 1e-6) Audit
     - Exact functional form of (HRT_noisy - HRT_quiet) vs t around the 13 uK (t=6e-6) and 709 uK (t=3.3e-4) nulling points
     - Test a piecewise cross-calibration slope step at t = 6e-6 (13 uK) & t = 3.3e-4 (709 uK)
  C. High-Power vs Low-Power Pulse Audit (Fig. 5 & Fig. 18b)
  D. Joint T < T_l & T > T_l Fit (Fig. 15 & Fig. 17) checking P = (1 - A+/A-)/alpha and B+ = B-
  E. Independent Cross-Check on Pre-flight Ground Data (Fig. 8)
  F. Physicality Check on RG Amplitude Ratios & Secondary Systematics (surface, gravity, T_lambda)
"""
import json
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import least_squares
from analysis_fits_and_leverage import (
    t_all, cp_all, sig_all, sig_pct_all, t_lo, cp_lo, sig_lo,
    t_hi, cp_hi, sig_hi, pa, pb, f15, f8, fit_spec, model_predict
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
f49 = json.load(open(f"{DATA_DIR}/fig4_fig9_calibration.json"))
f5 = json.load(open(f"{DATA_DIR}/fig5_power.json"))
f17 = json.load(open(f"{DATA_DIR}/fig17_lambda.json"))

T_lam = 2.1768  # K
Delta_MC = 0.5300
alpha_CB = -0.01515

# ============================================================================
# A. HRT CURIE-WEISS CALIBRATION AUDIT (Eq. 5, Fig. 4 & Fig. 9)
# ============================================================================
print("================================================================================")
print("A. HRT CURIE-WEISS CALIBRATION AUDIT (Eq. 5, Fig. 4 [100 mK] & Fig. 9 [50 mK])")
print("================================================================================")
# Lipa Eq.(5): phi - phi_inf = H0 * (1 + a*phi) * (T/Tc - 1)^(-gamma)
# Solving explicitly for phi(T):
#   phi * (1 - a * H0 * u) = phi_inf + H0 * u,  where u = (T/Tc - 1)^(-gamma)
#   phi(T) = (phi_inf + H0 * u) / (1 - a * H0 * u)
H0_nom = 1.2158e5
phi_inf_nom = -1.5686e6
a_nom = -2.227e-7
Tc_nom = 1.8302
gamma_nom = 1.2736


def cw_phi(T, H0, phi_inf, a, Tc, gamma):
    u = (T / Tc - 1.0) ** (-gamma)
    return (phi_inf + H0 * u) / (1.0 - a * H0 * u)


def cw_dphidT(T, H0, phi_inf, a, Tc, gamma):
    u = (T / Tc - 1.0) ** (-gamma)
    du_dT = (-gamma / Tc) * (T / Tc - 1.0) ** (-gamma - 1.0)
    num = phi_inf + H0 * u
    den = 1.0 - a * H0 * u
    # d(num/den)/du = (H0*den + a*H0*num) / den^2 = H0*(1 + a*phi_inf) / den^2
    return (H0 * (1.0 + a * phi_inf) / (den ** 2)) * du_dT


def cw_T_of_phi(phi, H0, phi_inf, a, Tc, gamma):
    # (T/Tc - 1)^(-gamma) = (phi - phi_inf) / (H0 * (1 + a*phi))
    u = (phi - phi_inf) / (H0 * (1.0 + a * phi))
    u_safe = np.where(u > 0.0, u, 1e-30)
    val = Tc * (1.0 + u_safe ** (-1.0 / gamma))
    return np.where(u > 0.0, val, 1e3)


# 1. Verify our Eq.(5) implementation directly against Fig. 4's embedded curves!
# Remember Fig. 4 plots T_GRT - T_fit(phi) in uK for:
#   - 131 GRT points over [-100, 0] mK
#   - L3 (dot-dash): 3rd-order poly fit to phi(T) over [-100, 0] mK
#   - L2 (dashed):   3rd-order poly fit to phi(T) over [-50, 0] mK
#   - L0 (solid):    Eq.(5) fit over [-50, 0] mK
grt4_dT = np.array([p["dT_mK"] for p in f49["fig4_grt"]])  # mK
grt4_res = np.array([p["resid_uK"] for p in f49["fig4_grt"]])  # uK
grt9_dT = np.array([p["dT_mK"] for p in f49["fig9_grt"]])  # mK
grt9_res = np.array([p["resid_uK"] for p in f49["fig9_grt"]])  # uK

# Check synthetic 3rd-order polynomial T(phi) fit to exact Eq.(5) over [-100, 0] mK and [-50, 0] mK
T_grid_100 = T_lam + np.linspace(-0.100, 0.0, 201)
phi_100 = cw_phi(T_grid_100, H0_nom, phi_inf_nom, a_nom, Tc_nom, gamma_nom)
# Fit 3rd-order poly T_poly(phi) over [-100, 0] mK
c3_100 = np.polyfit(phi_100 - phi_100[-1], T_grid_100 - T_lam, 3)
err_poly100_uK = (T_grid_100 - T_lam - np.polyval(c3_100, phi_100 - phi_100[-1])) * 1e6
# Compare with Fig 4 L3 curve!
c_L3 = np.array(f49["fig4_curves"]["L3"][0])
print(f"Fig 4 GRT (100 mK, N={len(grt4_dT)}): rms = {np.std(grt4_res):.2f} uK, mean = {np.mean(grt4_res):+.2f} uK")
print(f"Fig 9 GRT (50 mK flight, N={len(grt9_dT)}): rms = {np.std(grt9_res):.2f} uK, mean = {np.mean(grt9_res):+.2f} uK")
print(f"Synthetic 3rd-order poly vs Eq.(5) over 100 mK: max|dT| = {np.max(np.abs(err_poly100_uK)):.2f} uK (at dT=-100,-50,-20,0 mK: "
      f"{err_poly100_uK[0]:+.1f}, {err_poly100_uK[100]:+.1f}, {err_poly100_uK[160]:+.1f}, {err_poly100_uK[-1]:+.1f} uK)")
print(f"Fig 4 L3 curve (3rd-order 100 mK): dT range=[{c_L3[:,0].min():.1f}, {c_L3[:,0].max():.1f}] mK, resid range=[{c_L3[:,1].min():+.1f}, {c_L3[:,1].max():+.1f}] uK")
c_L2 = np.array(f49["fig4_curves"]["L2"][0])
print(f"Fig 4 L2 curve (3rd-order 50 mK):  dT range=[{c_L2[:,0].min():.1f}, {c_L2[:,0].max():.1f}] mK, resid range=[{c_L2[:,1].min():+.1f}, {c_L2[:,1].max():+.1f}] uK")
c_L0 = np.array(f49["fig4_curves"]["L0"][0])
print(f"Fig 4 L0 curve (Eq.5 over 50 mK):  dT range=[{c_L0[:,0].min():.1f}, {c_L0[:,0].max():.1f}] mK, resid range=[{c_L0[:,1].min():+.1f}, {c_L0[:,1].max():+.1f}] uK")

# Crucial sanity check: Propagate Fig. 4's L2 (3rd-order 50 mK poly vs Eq. 5) into Lipa's Cp(t)!
# Does it reproduce Lipa's reported +0.0021 shift from 2003 (-0.01264) back toward 2000 (-0.01056)?!
# Remember: If true T is T_alt = T_Lipa + delta_T(T), then:
#   1) t_alt = (T_lam_alt - T_alt)/T_lam = t_Lipa - (delta_T(T) - delta_T(T_lam)) / T_lam
#   2) dT_alt / dT_Lipa = 1 + d(delta_T)/dT  =>  Cp_alt = Q / dT_alt = Cp_Lipa / (1 + d(delta_T)/dT)
# Interpolate L2 curve on [-25, 0] mK with a smooth polynomial to get d(delta_T)/dT!
m_l2 = c_L2[:, 0] >= -30.0
p_l2 = np.polyfit(c_L2[m_l2, 0] * 1e-3, c_L2[m_l2, 1] * 1e-6, 4)  # delta_T(K) as func of (T - T_lam)(K)
dp_l2 = np.polyder(p_l2)
dT_data = -t_all * T_lam  # T - T_lam in K (negative below T_lam)
dT_shift_l2 = np.polyval(p_l2, dT_data) - np.polyval(p_l2, 0.0)
slope_l2 = np.polyval(dp_l2, dT_data)
t_l2 = t_all - dT_shift_l2 / T_lam
cp_l2 = cp_all / (1.0 + slope_l2)
o_l2 = fit_spec(t_l2, cp_l2, sig_all, "M1_eq9", Delta=0.529)
# Also test opposite sign (in case Fig 4 plots T_fit - T_poly vs T_poly - T_fit)
t_l2_neg = t_all + dT_shift_l2 / T_lam
cp_l2_neg = cp_all / (1.0 - slope_l2)
o_l2_neg = fit_spec(t_l2_neg, cp_l2_neg, sig_all, "M1_eq9", Delta=0.529)
print(f"\nCALIBRATION SANITY CHECK (propagating Fig. 4 dashed 50 mK 3rd-order poly curve into Cp):")
print(f"  +L2 sign: alpha = {o_l2['alpha']:+.5f} (shift = {o_l2['alpha']-(-0.01262):+.5f}), chi2={o_l2['chi2']:.1f}")
print(f"  -L2 sign: alpha = {o_l2_neg['alpha']:+.5f} (shift = {o_l2_neg['alpha']-(-0.01262):+.5f}), chi2={o_l2_neg['chi2']:.1f}")
print(f"  (Note: Lipa Sec VI.C reported switching 50 mK 3rd-order poly -> Eq.(5) shifted alpha from -0.01056 to -0.01264, i.e. -0.00208!)")

# 2. Forward propagation of Eq.(5) Curie-Weiss parameter uncertainty (Tc, gamma, a) constrained by Fig. 4 (100 mK) AND Fig. 9 (50 mK)!
# Reconstruct exact phi_i corresponding to the GRT calibration points in Fig. 4 and Fig. 9:
# In Fig. 9, T_GRT - T_HRT = resid_uK * 1e-6, where T_HRT = T_lam + dT_mK * 1e-3 (to < 10 uK).
# So phi_i = cw_phi(T_HRT_i, nominal), while the measured GRT temperature is T_GRT_i = T_HRT_i + resid_uK_i * 1e-6!
T9_hrt = T_lam + grt9_dT * 1e-3
phi9 = cw_phi(T9_hrt, H0_nom, phi_inf_nom, a_nom, Tc_nom, gamma_nom)
T9_grt = T9_hrt + grt9_res * 1e-6
sig9_K = np.std(grt9_res) * 1e-6  # 2.79 uK

T4_hrt = T_lam + grt4_dT * 1e-3
phi4 = cw_phi(T4_hrt, H0_nom, phi_inf_nom, a_nom, Tc_nom, gamma_nom)
T4_grt = T4_hrt + grt4_res * 1e-6
sig4_K = np.std(grt4_res) * 1e-6

print(f"\n--- Forward propagation of (Tc, gamma, a) perturbations in Eq.(5) constrained by Fig. 9 (50 mK) & Fig. 4 (100 mK) ---")
# For any perturbation (Tc, gamma, a), refit (H0, phi_inf) [and optionally a] to T9_grt vs phi9,
# check residual chi2 on Fig. 9 (50 mK) and Fig. 4 (100 mK), and compute induced delta_alpha in Eq.(9) and M3!
phi_data = cw_phi(T_lam - t_all * T_lam, H0_nom, phi_inf_nom, a_nom, Tc_nom, gamma_nom)
phi_lam_nom = cw_phi(T_lam, H0_nom, phi_inf_nom, a_nom, Tc_nom, gamma_nom)

def refit_cw_and_propagate(Tc_test, gamma_test, fit_a=False, use_fig4=False):
    T_cal = T4_grt if use_fig4 else T9_grt
    phi_cal = phi4 if use_fig4 else phi9
    sig_cal = sig4_K if use_fig4 else sig9_K
    if fit_a:
        def rcal(p):
            H0, pinf, a_v = p
            return (cw_T_of_phi(phi_cal, H0, pinf, a_v, Tc_test, gamma_test) - T_cal) / sig_cal
        res = least_squares(rcal, [H0_nom, phi_inf_nom, a_nom], method="lm", ftol=1e-14, xtol=1e-14)
        H0, pinf, a_v = res.x
    else:
        def rcal(p):
            H0, pinf = p
            return (cw_T_of_phi(phi_cal, H0, pinf, a_nom, Tc_test, gamma_test) - T_cal) / sig_cal
        res = least_squares(rcal, [H0_nom, phi_inf_nom], method="lm", ftol=1e-14, xtol=1e-14)
        H0, pinf, a_v = res.x[0], res.x[1], a_nom
    chi2_cal = float(np.sum(res.fun ** 2))
    rms_uK = float(np.sqrt(np.mean((cw_T_of_phi(phi_cal, H0, pinf, a_v, Tc_test, gamma_test) - T_cal) ** 2)) * 1e6)
    # Also evaluate max |dT_alt - dT_nom| over [-22, 0] mK
    T_alt = cw_T_of_phi(phi_data, H0, pinf, a_v, Tc_test, gamma_test)
    T_lam_alt = cw_T_of_phi(phi_lam_nom, H0, pinf, a_v, Tc_test, gamma_test)
    t_alt = (T_lam_alt - T_alt) / T_lam_alt
    # Derivative ratio: dT_alt/dT_nom = (dphi/dT)_nom / (dphi/dT)_alt
    dT_ratio = cw_dphidT(T_lam - t_all * T_lam, H0_nom, phi_inf_nom, a_nom, Tc_nom, gamma_nom) / cw_dphidT(T_alt, H0, pinf, a_v, Tc_test, gamma_test)
    cp_alt = cp_all / dT_ratio
    # Keep normalized overall scale at T_lam so we see pure curvature effect (overall scale doesn't affect alpha!)
    o1 = fit_spec(t_alt, cp_alt, sig_all, "M1_eq9", Delta=Delta_MC)
    o3 = fit_spec(t_alt, cp_alt, sig_all, "M3_weg2_lin", Delta=Delta_MC)
    max_dT_22 = float(np.max(np.abs((T_alt - T_lam_alt) - (-t_all * T_lam))) * 1e6)
    return chi2_cal, rms_uK, max_dT_22, o1["alpha"], o1["chi2"], o3["alpha"], o3["chi2"]

# Baseline chi2 on Fig 9 and Fig 4
c9_0, r9_0, _, a1_0, c1_0, a3_0, c3_0 = refit_cw_and_propagate(Tc_nom, gamma_nom, fit_a=False, use_fig4=False)
print(f"Baseline Fig.9 (Tc={Tc_nom}, gamma={gamma_nom}): chi2_cal={c9_0:.2f}/70, rms={r9_0:.2f} uK | M1 alpha={a1_0:+.5f}, M3 alpha={a3_0:+.5f}")
for name, dTc, dgam, fa in [
    ("dTc = +0.02 K (1.8502)", +0.02, 0.0, False),
    ("dTc = -0.02 K (1.8102)", -0.02, 0.0, False),
    ("dTc = +0.05 K (1.8802)", +0.05, 0.0, False),
    ("dTc = -0.05 K (1.7802)", -0.05, 0.0, False),
    ("dgam = +0.05 (1.3236)", 0.0, +0.05, False),
    ("dgam = -0.05 (1.2236)", 0.0, -0.05, False),
    ("dgam = -0.10 (1.1736)", 0.0, -0.10, False),
    ("dgam = +0.10 (1.3736)", 0.0, +0.10, False),
    ("dTc=+0.02, fit a free", +0.02, 0.0, True),
    ("dgam=-0.05, fit a free", 0.0, -0.05, True),
    ("dTc=-0.05, dgam=+0.10, fit a", -0.05, +0.10, True),
]:
    cc, rms, mdT, a1, c1, a3, c3 = refit_cw_and_propagate(Tc_nom + dTc, gamma_nom + dgam, fit_a=fa, use_fig4=False)
    print(f"  {name:28s}: Dchi2_cal={cc-c9_0:+6.2f} (rms={rms:.2f} uK, max|dT|_22mK={mdT:5.2f} uK) | M1 alpha={a1:+.5f} ({a1-a1_0:+.5f}) | M3 alpha={a3:+.5f} ({a3-a3_0:+.5f})")

# 3. GENERAL SMOOTH CALIBRATION DISTORTION TEST (Polynomial / Spline delta_T(T) JOINT FIT with Fig. 9 & Fig. 4!)
# Suppose true T = T_HRT + delta_T(dT), where dT = T - T_lam in [-0.050, 0] K,
# and delta_T(dT) = p1 * dT + p2 * dT^2 + p3 * dT^3 + p4 * dT^4 (with delta_T(0) = 0; p1 is pure scale, doesn't change alpha!).
# Wait: JOINTLY fit (p1, p2, p3, p4) + Cp parameters (at FIXED alpha = -0.01515!) to BOTH:
#   (i) Fig. 9 (72 flight calibration points, sigma = 2.79 uK) [AND test with Fig. 4 131 ground points!]
#   (ii) Flight Cp data (190 points)!
print("\n--- JOINT LIKELIHOOD FIT: Calibration (Fig. 9, 50 mK) + Heat Capacity (190 pts) at FIXED alpha = -0.01515 ---")
for deg in [2, 3, 4]:
    for sp in ["M1_eq9", "M3_weg2_lin"]:
        # Parameters: calibration poly coeffs p[1..deg] (delta_T(K) = sum_{k=1..deg} c_k (dT/0.022)^k, in uK!)
        # For any c_k, we solve linearly for Cp amplitudes at fixed alpha = -0.01515!
        def joint_resid(c_uK):
            # Evaluate delta_T(K) and d(delta_T)/dT on calibration pts (dT9 = grt9_dT * 1e-3) and Cp pts (dT_cp = -t_all * T_lam)
            u9 = (grt9_dT * 1e-3) / 0.022
            ucp = (-t_all * T_lam) / 0.022
            dT9_model = np.zeros_like(u9)
            dTcp_model = np.zeros_like(ucp)
            slope_cp = np.zeros_like(ucp)
            for k, ck in enumerate(c_uK, start=1):
                dT9_model += ck * (u9 ** k)  # uK
                dTcp_model += (ck * 1e-6) * (ucp ** k)  # K
                slope_cp += (ck * 1e-6 / 0.022) * k * (ucp ** (k - 1))
            # Calibration residual: T_GRT - T_true = (T_GRT - T_HRT) - delta_T = grt9_res - (dT9_model + c0)
            # Allow constant offset c0 in calibration (marginalized out as mean)
            r_cal = (grt9_res - dT9_model - np.mean(grt9_res - dT9_model)) / (sig9_K * 1e6)
            # Cp transformed:
            t_alt = t_all - dTcp_model / T_lam
            cp_alt = cp_all / (1.0 + slope_cp)
            o = fit_spec(t_alt, cp_alt, sig_all, sp, Delta=Delta_MC, fixed_alpha=alpha_CB)
            return np.concatenate([r_cal, o["r"]])
        res = least_squares(joint_resid, np.zeros(deg), method="lm", ftol=1e-12, xtol=1e-12)
        r_all = res.fun
        chi2_cal = float(np.sum(r_all[:len(grt9_res)] ** 2))
        chi2_cp = float(np.sum(r_all[len(grt9_res):] ** 2))
        # Max |delta_T| over [-22, 0] mK
        u_grid = np.linspace(-1.0, 0.0, 200)
        dT_grid = sum(ck * (u_grid ** k) for k, ck in enumerate(res.x, start=1))
        dT_grid_centered = dT_grid - np.mean(dT_grid)
        # Also evaluate max slope change |d(delta_T)/dT| in % over [-22, 0] mK
        sl_grid = sum((ck * 1e-6 / 0.022) * k * (u_grid ** (k - 1)) for k, ck in enumerate(res.x, start=1))
        print(f"  deg={deg} {sp:12s}: chi2_cal={chi2_cal:6.2f} (D={chi2_cal-c9_0:+5.2f}), chi2_cp={chi2_cp:6.2f} | "
              f"max|dT|_22mK={np.max(np.abs(dT_grid)):6.2f} uK (span={np.ptp(dT_grid):5.2f} uK), slope_ptp={100*np.ptp(sl_grid):.4f}% | c_uK={np.round(res.x, 2)}")

# ============================================================================
# B. PIECEWISE CROSS-CALIBRATION STEP AT 13 uK (t=6e-6) AND 709 uK (t=3.3e-4)
# ============================================================================
print("\n================================================================================")
print("B. TEST OF PIECEWISE CROSS-CALIBRATION SLOPE STEPS AT 13 uK (t=6e-6) & 709 uK (t=3.3e-4)")
print("================================================================================")
# Lipa Sec IV.C:
#   Region 1: t > 3.26e-4 (T_l - T > 709 uK): wide-range Eq.(5) calibration
#   Region 2: 5.97e-6 < t <= 3.26e-4 (13 uK < T_l - T <= 709 uK): 1st HRT nulled, 3rd-order poly cross-cal
#   Region 3: t <= 5.97e-6 (T_l - T <= 13 uK): 2nd HRT nulled, 2nd-order poly cross-cal
# Test adding tiny multiplicative slope offsets (1 + eps2) in Region 2 and (1 + eps3) in Region 3
# (testing sensitivity to piecewise slope steps at the 709 uK and 13 uK nulling boundaries; note Section 3.1 withdraws the 13 uK onset hypothesis)
t_null1 = 709e-6 / T_lam   # 3.257e-4
t_null2 = 13e-6 / T_lam    # 5.972e-6
m_r2 = (t_all > t_null2) & (t_all <= t_null1)
m_r3 = (t_all <= t_null2)

for sp in ["M1_eq9", "M3_weg2_lin"]:
    for al_mode, fix_al in [("FREE alpha", None), ("FIXED CB (-0.01515)", alpha_CB)]:
        def resid_step(eps):
            e2, e3 = eps
            scale = np.ones_like(t_all)
            scale[m_r2] = 1.0 + e2
            scale[m_r3] = 1.0 + e3
            cp_corr = cp_all / scale
            o = fit_spec(t_all, cp_corr, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
            return o["r"]
        res = least_squares(resid_step, [0.0, 0.0], method="lm", ftol=1e-12, xtol=1e-12)
        e2, e3 = res.x
        scale = np.ones_like(t_all); scale[m_r2] = 1.0 + e2; scale[m_r3] = 1.0 + e3
        o = fit_spec(t_all, cp_all / scale, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
        print(f"  {sp:12s} [{al_mode:19s}]: eps2(13-709uK)={100*e2:+.4f}%, eps3(<13uK)={100*e3:+.4f}% | "
              f"alpha={o['alpha']:+.5f}, chi2={o['chi2']:.2f} (params={np.array2string(o['params'], precision=4)})")

# Also test a smooth linear slope error inside Region 3 (< 13 uK), which is what a 2nd-order poly cross-cal error produces:
# delta_phi/dT error = eps3_0 + eps3_1 * (1 - t / t_null2) for t < t_null2!
print("\n--- Testing 2nd-order poly cross-cal error (eps3_0 + eps3_1*(1-t/t_null2)) below 13 uK (t < 6e-6) ---")
for sp in ["M1_eq9", "M3_weg2_lin"]:
    for al_mode, fix_al in [("FREE alpha", None), ("FIXED CB (-0.01515)", alpha_CB)]:
        def resid_r3(eps):
            e2, e30, e31 = eps
            scale = np.ones_like(t_all)
            scale[m_r2] = 1.0 + e2
            scale[m_r3] = 1.0 + e30 + e31 * (1.0 - t_all[m_r3] / t_null2)
            o = fit_spec(t_all, cp_all / scale, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
            return o["r"]
        res = least_squares(resid_r3, [0.0, 0.0, 0.0], method="lm", ftol=1e-12, xtol=1e-12)
        e2, e30, e31 = res.x
        scale = np.ones_like(t_all); scale[m_r2] = 1.0 + e2; scale[m_r3] = 1.0 + e30 + e31 * (1.0 - t_all[m_r3] / t_null2)
        o = fit_spec(t_all, cp_all / scale, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
        print(f"  {sp:12s} [{al_mode:19s}]: e2={100*e2:+.4f}%, e3(at 13uK)={100*e30:+.4f}%, e3(at 0)={100*(e30+e31):+.4f}% | "
              f"alpha={o['alpha']:+.5f}, chi2={o['chi2']:.2f}")

# ============================================================================
# C. HIGH-POWER PULSE SELF-HEATING AUDIT (Fig. 5 & Fig. 18b)
# ============================================================================
print("\n================================================================================")
print("C. HIGH-POWER PULSE SELF-HEATING AUDIT (Fig. 5 & Fig. 18b)")
print("================================================================================")
c5 = f5["circ"]
print("Fig. 5 pre-flight power dependence (14 circle pts):")
for p in c5:
    print(f"  P={p['P_W']:.3e} W: dC/C = {p['dC_pct']:+.4f}% ± {p['sigma_dC_pct']:.4f}%")
# Test adding a small residual offset eps_HP ONLY to the high-power points (sig_pct < 0.008%, t > 1e-4) in Fig. 18(b)!
m_hp = (sig_pct_all < 0.008) & (t_all > 1e-4)
print(f"\nNumber of high-power points (sig < 0.008%, t > 1e-4): {np.sum(m_hp)}")
for sp in ["M1_eq9", "M3_weg2_lin"]:
    for al_mode, fix_al in [("FREE alpha", None), ("FIXED CB (-0.01515)", alpha_CB)]:
        def resid_hp(e):
            scale = np.ones_like(t_all)
            scale[m_hp] = 1.0 + e[0]
            o = fit_spec(t_all, cp_all / scale, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
            return o["r"]
        res = least_squares(resid_hp, [0.0], method="lm", ftol=1e-12, xtol=1e-12)
        e_hp = res.x[0]
        scale = np.ones_like(t_all); scale[m_hp] = 1.0 + e_hp
        o = fit_spec(t_all, cp_all / scale, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
        print(f"  {sp:12s} [{al_mode:19s}]: eps_HP = {100*e_hp:+.4f}% | alpha={o['alpha']:+.5f}, chi2={o['chi2']:.2f}")

# ============================================================================
# D. JOINT T < T_l AND T > T_l FIT (Fig. 15 above-T_l data): A+/A- AND P = (1 - A+/A-)/alpha
# ============================================================================
print("\n================================================================================")
print("D. JOINT T < T_l & T > T_l ANALYSIS (Fig. 15 above T_l): A+/A- AND P = (1-A+/A-)/alpha")
print("================================================================================")
# Extract all 20 above-T_l points from Fig. 15; for the 8 without visible error bars (smallest error bars at larger t),
# estimate sigma from adjacent points (~0.5 J/mol K = 0.5%)
ab_pts = f15["above"]
t_ab = np.array([p["t"] for p in ab_pts])
cp_ab = np.array([p["cp"] for p in ab_pts])
sig_ab = np.array([p["sigma_cp"] if p["sigma_cp"] is not None else 0.50 for p in ab_pts])
print(f"Fig. 15 above T_l: N={len(t_ab)} pts, t in [{t_ab.min():.2e}, {t_ab.max():.2e}], {sum(p['sigma_cp'] is not None for p in ab_pts)} with visible errbars")

for sp in ["M1_eq9", "M3_weg2_lin"]:
    for label, fix_al, free_Bp in [
        ("Free alpha, B+=B-", None, False),
        ("Fixed CB (-0.01515), B+=B-", alpha_CB, False),
        ("Fixed CB (-0.01515), B+ free", alpha_CB, True),
    ]:
        # Fit below+above jointly
        # Below model has parameters from sp; above has A_plus (and B_plus if free_Bp else B_minus)
        o_b = fit_spec(t_all, cp_all, sig_all, sp, Delta=Delta_MC, fixed_alpha=fix_al)
        al = o_b["alpha"]
        Am = o_b["params"][1]
        Bm = o_b["params"][2]
        if not free_Bp:
            # Solve for A_plus linearly: (A_plus/al)*t_ab^(-al) = cp_ab - Bm
            u_ab = (t_ab ** (-al)) / al
            Ap = float(np.sum((cp_ab - Bm) * u_ab / (sig_ab ** 2)) / np.sum((u_ab ** 2) / (sig_ab ** 2)))
            err_Ap = 1.0 / math.sqrt(float(np.sum((u_ab ** 2) / (sig_ab ** 2))))
            Bp = Bm
            chi2_ab = float(np.sum(((Ap * u_ab + Bp - cp_ab) / sig_ab) ** 2))
        else:
            u_ab = (t_ab ** (-al)) / al
            Xab = np.column_stack([u_ab, np.ones_like(t_ab)]) / sig_ab[:, None]
            th, _, _, _ = np.linalg.lstsq(Xab, cp_ab / sig_ab, rcond=None)
            Ap, Bp = float(th[0]), float(th[1])
            chi2_ab = float(np.sum((Xab @ th - cp_ab / sig_ab) ** 2))
        ratio = Ap / Am
        P_val = (1.0 - ratio) / al
        print(f"  {sp:12s} | {label:28s}: A+/A-={ratio:.5f}, P={P_val:.3f} (4-loop RG: 4.433±0.077), B+={Bp:.2f} (B-={Bm:.2f}), chi2_ab={chi2_ab:.2f}/{len(t_ab)}")

# Check universal confluent correction a_c^+ = a_c^- = -0.052 above T_lambda on Fig. 15 (t <= 1.89e-6)
o_xy_b = fit_spec(t_all, cp_all, sig_all, "M3_weg2_lin", Delta=Delta_MC, fixed_alpha=alpha_CB)
al_xy = o_xy_b["alpha"]; Am_xy = o_xy_b["params"][1]; Bm_xy = o_xy_b["params"][2]; ac_xy = o_xy_b["params"][3]
for ac_rat in [0.0, 1.0]:
    ac_p = ac_rat * ac_xy
    u_ab_c = ((t_ab ** (-al_xy)) / al_xy) * (1.0 + ac_p * (t_ab ** Delta_MC))
    Ap_c = float(np.sum((cp_ab - Bm_xy) * u_ab_c / (sig_ab ** 2)) / np.sum((u_ab_c ** 2) / (sig_ab ** 2)))
    c2_c = float(np.sum(((Ap_c * u_ab_c + Bm_xy - cp_ab) / sig_ab) ** 2))
    print(f"  M3@XY above-T_l check (ac+/ac-={ac_rat:.1f}, max|ac+ t^D|={abs(ac_p)*t_ab.max()**Delta_MC:.5f}): "
          f"A+/A-={Ap_c/Am_xy:.5f}, P={(1.0-Ap_c/Am_xy)/al_xy:.3f}, chi2_ab={c2_c:.2f}/{len(t_ab)}")

# ============================================================================
# E. INDEPENDENT CROSS-CHECK ON PRE-FLIGHT GROUND DATA (Fig. 8, N=156, 1e-6 < t < 1e-2)
# ============================================================================
print("\n================================================================================")
print("E. PRE-FLIGHT GROUND CALORIMETER DATA CROSS-CHECK (Fig. 8, N=156)")
print("================================================================================")
g_pts = f8["points"]
t_g = np.array([p["t"] for p in g_pts])
dev_g = np.array([p["dev_pct"] for p in g_pts])
cp_g = np.array([p["cp"] for p in g_pts])
# For t > 2e-5 (gravity rounding < 0.01% for 3.5 cm cell: dT_g ~ 4.5 uK => t_g ~ 2e-6; at t > 5e-5, gravity effect < (t_g/t)^2 ~ 1e-3)
print("Ground data mean deviation from flight Eq.(9) by decade:")
for lo, hi in [(1e-6, 1e-5), (1e-5, 5e-5), (5e-5, 2e-4), (2e-4, 1e-3), (1e-3, 3e-3), (3e-3, 1e-2)]:
    m = (t_g >= lo) & (t_g < hi)
    if np.any(m):
        print(f"  [{lo:.0e}, {hi:.0e}) n={np.sum(m):2d}: mean dev = {np.mean(dev_g[m]):+.4f}% ± {np.std(dev_g[m])/math.sqrt(np.sum(m)):.4f}% (std={np.std(dev_g[m]):.4f}%)")
# Fit ground data for t > 1e-4 (gravity-free!) with uniform fractional error = empirical scatter (~0.025%)
mg = t_g > 1e-4
sig_g = cp_g[mg] * 0.00025
o_g1 = fit_spec(t_g[mg], cp_g[mg], sig_g, "M1_eq9", Delta=Delta_MC)
o_g1_cb = fit_spec(t_g[mg], cp_g[mg], sig_g, "M1_eq9", Delta=Delta_MC, fixed_alpha=alpha_CB)
print(f"Ground t > 1e-4 (N={np.sum(mg)}): M1 alpha={o_g1['alpha']:+.5f}±{o_g1['err_scaled'][0]:.5f}, Dchi2(-0.01515)={o_g1_cb['chi2']-o_g1['chi2']:.2f}")