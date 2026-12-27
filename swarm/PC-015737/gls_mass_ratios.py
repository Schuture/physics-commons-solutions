#!/usr/bin/env python3
"""CODATA-style generalized least-squares (GLS) mass-ratio analysis for the
HD+ and H2+ weighted-difference scheme using H and D 1S-2S.

Steps:
  1. Benchmark: reproduce Karr & Koelemeij 2023 (arXiv:2212.11683, Table adj2)
     Adjustments 1, 2, 3 (and verify the printed -1.2580e8 vs true -1.1951e8
     typo in beta_{lambda,pd}(0,3->9,3) of 2212.11683 & CODATA 2022!).
  2. Numerical proof of exact GLS equivalence under invertible linear
     transformation T: (nu_mol, nu_H, nu_D) -> (Delta nu_wd, nu_H, nu_D)
     when full covariance is retained (vs loss of precision when cross-
     correlations between molecular and atomic u_0 terms are omitted).
  3. CODATA 2022-scale adjustments comparing:
       - Penning-only (CODATA 2022 A_r(e), D15-D18)
       - Standard HD+ + Penning + (R_inf, r_p, r_d) [with & without muonic H/D]
       - Weighted-difference HD+ + H/D 1S-2S (no r_p, r_d, no muonic H/D)
         vs matched standard controls (use_wd=False) at identical theory errors:
         current 2107.14497 u_th (A/B0) and hypothetical reduced-theory-error
         inputs (A1/B1, A2/B2, A3/B3, with and without muonic H/D)
       - Impact of Zhong et al. 2026 (arXiv:2603.07858) -1.36 kHz m alpha^6 shift
         on (0,0)->(1,1)
       - Future 1 ppt / 0.1 ppt projections (+ H2+ transitions) with matched Std
         controls and R_inf-free combinations
  4. Quantitative comparison with arXiv:2505.05615-style joint MHI + H/D 1S-2S LSA
     (no CODATA priors, no Penning traps): omitting vs retaining shared MHI-atomic
     1S contact u_0 cross-covariance (equivalently WD + H/D 1S-2S).

Single-threaded CPU only (OMP_NUM_THREADS=1).
"""
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# Load precomputed weights and H2+ BO betas
ca = json.load(open(f"{DATA}/cancellation_audit.json"))
bw = json.load(open(f"{DATA}/bo_and_weights.json"))

def gls_solve(y, J, C):
    """Linearized GLS with column equilibration for numerical stability:
    y ~ J @ theta, covariance C. Returns (theta, cov_theta, chi2, pulls).
    """
    C_inv = np.linalg.inv(C)
    scales = np.maximum(np.max(np.abs(J), axis=0), 1.0)
    Js = J / scales[None, :]
    cov_s = np.linalg.inv(Js.T @ C_inv @ Js)
    th_s = cov_s @ (Js.T @ (C_inv @ y))
    theta = th_s / scales
    cov_t = cov_s / np.outer(scales, scales)
    cov_t = 0.5 * (cov_t + cov_t.T)
    resid = y - J @ theta
    chi2 = float(resid.T @ C_inv @ resid)
    pulls = resid / np.sqrt(np.diag(C))
    return theta, cov_t, chi2, pulls

def ratio_stats(v_num, v_den, grad_num, grad_den, theta, cov_t):
    """Mean and 1-sigma std of f = num/den using first-order error propagation."""
    num = v_num + float(grad_num @ theta)
    den = v_den + float(grad_den @ theta)
    val = num / den
    g = (grad_num / den) - (num / (den * den)) * grad_den
    std = math.sqrt(max(0.0, float(g @ cov_t @ g)))
    return val, std, std / abs(val)

# ==============================================================================
# 1. BENCHMARK: Reproduce Karr & Koelemeij 2023 (arXiv:2212.11683) Table adj2!
# ==============================================================================
print("=== 1. BENCHMARK: Karr & Koelemeij 2023 (arXiv:2212.11683) Adjustments 1, 2, 3 ===")
# Reference CODATA 2018 values (Table fc-input & text)
Ae0_18 = 5.48579909065e-4; u_Ae_18 = 0.16e-13  # 5.485 799 090 65(16)e-4 -> u = 1.6e-14 (u_r = 2.9e-11)
Ap0_18 = 1.007276466621
Ad0_18 = 2.013553212745
lpd0_18 = Ap0_18 * Ad0_18 / (Ae0_18 * (Ap0_18 + Ad0_18))
ld0_18  = Ad0_18 / Ae0_18
Rc0_18  = 3289841960250.8; u_Rc_18 = 6.4
rp0_18  = 0.8414; u_rp_18 = 0.0019
rd0_18  = 2.12799; u_rd_18 = 0.00074

# Penning inputs (C1-C4)
Ad_amdc = 2.013553212537; u_Ad_amdc = 15e-12
Ap_amdc = 1.007276466587; u_Ap_amdc = 14e-12
mdp_f21 = 1.999007501272; u_mdp_f21 = 9e-12
r_AdAp  = 0.31986

# HD+ inputs (A1-A3, B1-B3)
f_exp_22  = np.array([1314925752.978, 58605052164.14, 415264925501.3])
u_exp_22  = np.array([0.048, 0.56, 1.6])
f_th_18   = np.array([1314925752.929, 58605052163.88, 415264925502.7])
u_th_21   = np.array([0.019, 0.49, 3.2])
R_exp = np.array([[1.0, 0.00036, 0.00644],
                  [0.00036, 1.0, 0.00741],
                  [0.00644, 0.00741, 1.0]])
R_th  = np.array([[1.0, 0.99570, 0.95733],
                  [0.99570, 1.0, 0.97998],
                  [0.95733, 0.97998, 1.0]])
C_exp = np.outer(u_exp_22, u_exp_22) * R_exp
C_th  = np.outer(u_th_21, u_th_21) * R_th

# Exact partial derivatives d(lambda_pd)/d(A_i), d(lambda_d)/d(A_i) at ref
dlpd_dAe = -lpd0_18 / Ae0_18
dlpd_dAp =  (Ad0_18 / (Ap0_18 + Ad0_18))**2 / Ae0_18
dlpd_dAd =  (Ap0_18 / (Ap0_18 + Ad0_18))**2 / Ae0_18
dld_dAe  = -ld0_18 / Ae0_18
dld_dAp  = 0.0
dld_dAd  = 1.0 / Ae0_18

b_inf_18 = np.array([3.9969e-4, 1.7814e-2, 1.2623e-1])
b_rp_18  = np.array([-0.90991, -24.253, -159.40])
b_rd_18  = np.array([-0.90991, -24.220, -158.50])
b_ld_18  = np.array([-32.126, -708.74, -3956.9])
b_lpd_printed = np.array([-1.0601e6, -2.3201e7, -1.2580e8])  # as printed in 2212.11683 & CODATA 2022
# True beta_{lambda_pd}(0,3->9,3) inferred from 2212.11683's OWN beta_{A_e,p,d} (= -1.1951e8, matching our BO -1.1959e8!):
b_lpd_true = np.array([-1.0601e6, -2.3201e7, -1.1951e8])

# Adjustment 1: C1-C4 only; theta = [dAe, dAp, dAd]
y1 = np.array([0.0, Ap_amdc - Ap0_18, Ad_amdc - Ad0_18, mdp_f21 - Ad0_18 / Ap0_18])
J1 = np.array([
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.0, -Ad0_18 / Ap0_18**2, 1.0 / Ap0_18],
])
C1 = np.diag([u_Ae_18**2, u_Ap_amdc**2, u_Ad_amdc**2, u_mdp_f21**2])
C1[1, 2] = C1[2, 1] = r_AdAp * u_Ap_amdc * u_Ad_amdc
th1, cov1, chi2_1, _ = gls_solve(y1, J1, C1)
lp1, slp1, urlp1 = ratio_stats(Ap0_18, Ae0_18, np.array([0, 1, 0]), np.array([1, 0, 0]), th1, cov1)
lpd1 = lpd0_18 + float(np.array([dlpd_dAe, dlpd_dAp, dlpd_dAd]) @ th1)
slpd1 = math.sqrt(float(np.array([dlpd_dAe, dlpd_dAp, dlpd_dAd]) @ cov1 @ np.array([dlpd_dAe, dlpd_dAp, dlpd_dAd])))
print(f"  Adj 1 (Penning only):  lam_pd = {lpd1:.9f}({slpd1*1e9:.0f}) [2212.11683: 1223.899228646(37)] | lam_p = {lp1:.9f}({slp1*1e9:.0f}) [2212: ...353(56)]")

# Adjustment 2 & 3 for BOTH printed (-1.2580e8) and true (-1.1951e8) beta_lpd(0,3->9,3)!
R_crr = np.array([[1.0, 0.88592, 0.90366], [0.88592, 1.0, 0.99165], [0.90366, 0.99165, 1.0]])
u_crr = np.array([u_Rc_18, u_rp_18, u_rd_18])
C_crr = np.outer(u_crr, u_crr) * R_crr
for tag, b_lpd in [("printed -1.2580e8", b_lpd_printed), ("true    -1.1951e8", b_lpd_true)]:
    # Adj 2: theta = [dlpd, dRc, drp, drd] (absorb delta_f into C = C_exp + C_th!)
    y2 = np.concatenate([f_exp_22 - f_th_18, [0.0, 0.0, 0.0]])
    J2 = np.zeros((6, 4))
    J2[:3, 0] = b_lpd
    J2[:3, 1] = b_inf_18
    J2[:3, 2] = 2.0 * rp0_18 * b_rp_18
    J2[:3, 3] = 2.0 * rd0_18 * b_rd_18
    J2[3:, 1:] = np.eye(3)
    C2 = np.zeros((6, 6))
    C2[:3, :3] = C_exp + C_th
    C2[3:, 3:] = C_crr
    th2, cov2, chi2_2, _ = gls_solve(y2, J2, C2)
    lpd2, slpd2 = lpd0_18 + th2[0], math.sqrt(cov2[0, 0])
    # Adj 3: theta = [dAe, dAp, dAd, dRc, drp, drd] (10 data, 6 params, dof=4)
    # Include tiny C1-C5/C6/C7 correlations from table-correl
    y3 = np.concatenate([f_exp_22 - f_th_18, y1, [0.0, 0.0, 0.0]])
    J3 = np.zeros((10, 6))
    J3[:3, 0] = b_lpd * dlpd_dAe + b_ld_18 * dld_dAe
    J3[:3, 1] = b_lpd * dlpd_dAp + b_ld_18 * dld_dAp
    J3[:3, 2] = b_lpd * dlpd_dAd + b_ld_18 * dld_dAd
    J3[:3, 3] = b_inf_18
    J3[:3, 4] = 2.0 * rp0_18 * b_rp_18
    J3[:3, 5] = 2.0 * rd0_18 * b_rd_18
    J3[3:7, :3] = J1
    J3[7:, 3:] = np.eye(3)
    C3 = np.zeros((10, 10))
    C3[:3, :3] = C_exp + C_th
    C3[3:7, 3:7] = C1
    C3[7:, 7:] = C_crr
    # C1-C5, C1-C6, C1-C7
    C3[3, 7] = C3[7, 3] =  0.00704 * u_Ae_18 * u_Rc_18
    C3[3, 8] = C3[8, 3] = -0.00133 * u_Ae_18 * u_rp_18
    C3[3, 9] = C3[9, 3] =  0.00317 * u_Ae_18 * u_rd_18
    th3, cov3, chi2_3, _ = gls_solve(y3, J3, C3)
    lp3, slp3, _ = ratio_stats(Ap0_18, Ae0_18, np.array([0,1,0,0,0,0]), np.array([1,0,0,0,0,0]), th3, cov3)
    Ae3, sAe3 = Ae0_18 + th3[0], math.sqrt(cov3[0, 0])
    print(f"  Adj 2 [{tag}]: lam_pd = {lpd2:.9f}({slpd2*1e9:.0f}) [2212: ...719(26)] chi2={chi2_2:.2f}")
    print(f"  Adj 3 [{tag}]: lam_p  = {lp3:.9f}({slp3*1e9:.0f}) [2212: ...423(33)] | Ae = {Ae3:.14f}({sAe3*1e14:.0f}) [2212: ...046(10)e-4] chi2={chi2_3:.2f}")

# Check printed beta_{A_p} consistency directly:
print(f"  Typo proof: b_Ae/( -lpd/Ae ) = {2.6664e14/dlpd_dAe:.5e}, b_Ap/dlpd_dAp = {-9.6785e10/dlpd_dAp:.5e}, b_Ad/dlpd_dAd = {-2.4227e10/dlpd_dAd:.5e} (printed: -1.2580e8, BO: -1.1959e8)")

# Use true -1.1951e8 for all subsequent CODATA 2022 adjustments (also check sensitivity to -1.2580e8!).
b_lpd_22 = b_lpd_true.copy()

# ==============================================================================
# 2. NUMERICAL PROOF OF EXACT GLS EQUIVALENCE UNDER INVERTIBLE T
# ==============================================================================
print("\n=== 2. EXACT GLS EQUIVALENCE THEOREM: (nu_mol, nu_H, nu_D) vs (nu_wd, nu_H, nu_D) ===")
wp_0393 = float(ca["HDplus_key"]["overtone (0,3)->(9,3)"]["wp"])
wd_0393 = float(ca["HDplus_key"]["overtone (0,3)->(9,3)"]["wd"])
# Toy 3-obs, 2-param (R_inf c, r_p^2) system with shared contact u_0 uncertainty!
# y = [nu_mol, nu_H, nu_D], with contact u_0 = 1.6 kHz on H 1S, D 1S, and scaled on mol!
# Suppose u_mol_nc = 0.05 kHz, u_mol_exp = 1.6 kHz, u_H_exp = 0.0096 kHz, u_D_exp = 0.0178 kHz
u_c_1S = 1.6  # shared contact u_0 uncertainty (kHz)
drho_H = float(ca["constants_codata2022"]["drho_H"])
drho_D = float(ca["constants_codata2022"]["drho_D"])
dr_p = float(ca["HDplus_key"]["overtone (0,3)->(9,3)"]["drho_ep"])
dr_d = float(ca["HDplus_key"]["overtone (0,3)->(9,3)"]["drho_ed"])
# Shared contact vector v_c: H has drho_H, D has drho_D, mol has dr_p + dr_d = wp*drho_H + wd*drho_D!
v_c = u_c_1S * np.array([dr_p + dr_d, drho_H, drho_D])
# Also include a shared r_p^2 uncertainty (e.g. 10 fm^2 huge prior -> free parameter)
# Add a 4th obs for d_rp^2 = 0 +/- 100 and 5th obs for d_lam_pd = 0 +/- 1e-4 to keep invertible
J_raw = np.array([
    [b_inf_18[2], b_lpd_22[2], b_rp_18[2] + b_rd_18[2]],
    [2466061413187.0 / Rc0_18, 0.0, -1368.3909],
    [2466732407521.6 / Rc0_18, 0.0, -1369.5082],
    [1.0, 0.0, 0.0], # weak R_inf prior
])
y_raw = np.array([0.2, 0.01, -0.02, 0.0])
C_raw = np.diag([1.6**2 + 0.05**2, 0.0096**2 + 0.15**2, 0.0178**2 + 0.15**2, 100.0**2])
C_raw[:3, :3] += np.outer(v_c, v_c)
# Invertible transformation T: row 0 becomes nu_mol - wp*nu_H - wd*nu_D!
T = np.eye(4)
T[0, 1] = -wp_0393
T[0, 2] = -wd_0393
th_raw, cov_raw, chi2_raw, _ = gls_solve(y_raw, J_raw, C_raw)
th_wd,  cov_wd,  chi2_wd,  _ = gls_solve(T @ y_raw, T @ J_raw, T @ C_raw @ T.T)
# Compare against NAIVE uncorrelated treatment (drops off-diagonal Cov(mol, H/D) from u_0!)
C_uncorr = C_raw.copy()
C_uncorr[0, 1] = C_uncorr[1, 0] = C_uncorr[0, 2] = C_uncorr[2, 0] = 0.0
th_unc, cov_unc, chi2_unc, _ = gls_solve(y_raw, J_raw, C_uncorr)
print(f"  Max |theta_raw - theta_wd| (with full Cov) = {np.max(np.abs(th_raw - th_wd)):.3e}")
print(f"  Max |cov_raw   - cov_wd|   (with full Cov) = {np.max(np.abs(cov_raw - cov_wd)):.3e}")
print(f"  |chi2_raw - chi2_wd|                       = {abs(chi2_raw - chi2_wd):.3e}")
print(f"  u(lam_pd): exact_raw = {math.sqrt(cov_raw[1,1]):.4e} | exact_wd = {math.sqrt(cov_wd[1,1]):.4e} | uncorr_CODATA_style = {math.sqrt(cov_unc[1,1]):.4e}")
print(f"  NOTE: Exact cancellation changes NOTHING vs a fully correlated GLS; it gains over CODATA 2022 ONLY because")
print(f"        CODATA 2022 omits Cov(delta_HD+, delta_H/D(1S)) and retains r_p, r_d + muonic priors!")

# ==============================================================================
# 3. CODATA 2022-SCALE ADJUSTMENTS: BASELINE vs WEIGHTED DIFFERENCE vs NO-MUONIC
# ==============================================================================
print("\n=== 3. CODATA 2022-SCALE MASS-RATIO ADJUSTMENTS (Penning + H/D + HD+ + Weighted Diff) ===")
# Reference CODATA 2022 values
Ae0 = 5.485799090441e-4
Ap0 = 1.0072764665789
Ad0 = 2.013553212544
Rc0 = 3.2898419602500e12; u_Rc_22 = 3.6
rp0 = 0.84075; u_rp_22 = 0.00064
rd0 = 2.12778; u_rd_22 = 0.00027
lpd0 = Ap0 * Ad0 / (Ae0 * (Ap0 + Ad0))
ld0  = Ad0 / Ae0
mpme0 = Ap0 / Ae0; mdme0 = Ad0 / Ae0; mdmp0 = Ad0 / Ap0

# Update reference HD+ frequencies from 2018 ref to 2022 ref using linear expansion!
dRc_ref = Rc0 - Rc0_18
drp2_ref = rp0**2 - rp0_18**2
drd2_ref = rd0**2 - rd0_18**2
dlpd_ref = lpd0 - lpd0_18
dld_ref  = ld0 - ld0_18
f_th_22 = (f_th_18
           + b_inf_18 * dRc_ref
           + b_rp_18 * drp2_ref
           + b_rd_18 * drd2_ref
           + b_lpd_22 * dlpd_ref
           + b_ld_18 * dld_ref)

# Penning-trap inputs matching CODATA 2022 precision (from 2409.03787 Table tab:pdata D7-D18!)
# Using exact D15-D17 + C12/Si28 A_r(e) (we calibrate u_Ae_pen = 1.6e-14 so Penning-only reproduces CODATA 2022 without HD+!)
# Wait: check D15: w_c(C6+)/w_c(p) = 3.3e-11, D16: w_c(C6+)/w_c(d) = 8.4e-12, D17: w_c(H2+)/w_c(d) = 4.3e-12,
# D18: w_c(C4+)/w_c(HD+) = 2.0e-11, plus g-factor A_r(e) (Kohler15/CODATA18 = 2.9e-11, or CODATA22 g-factor alone ~2.6e-11)
# Check CODATA 2022 Table tab:pdata D7/D9/D10/D13: u_r(A_r(e)) from g-factor alone = 2.9e-11 (2.8e-11)!
# Let's use the exact published D15-D17 relative uncertainties + g-factor A_r(e) = 5.48579909065(16)e-4 (u_r = 2.9e-11)
# AND exact D15-D17 central values converted with 2022 binding energies (from 2409.03787 Table tab:pdata):
c_SI = 299792458.0; h_SI = 6.62607015e-34; mu_u_c2_m = 931.49410372e6 * 1.602176634e-19 / (h_SI * c_SI) # m^-1 per u
# Exact A_r(12C6+) = 12 - 6*Ae0 + dEB(C6+)/mu_c2 (dEB = 83.083850e7 m^-1)
dEB_C6_u = 83.083850e7 / mu_u_c2_m
Ar_C6 = 12.0 - 6.0 * Ae0 + dEB_C6_u
# D15: wc(C6+)/wc(p) = 6 * Ap / Ar_C6 = 0.503776367670(17)
D15 = 0.503776367670; u_D15 = 17e-12
# D16: wc(C6+)/wc(d) = 6 * Ad / Ar_C6 = 1.0070527379117(85)
D16 = 1.0070527379117; u_D16 = 8.5e-12
# D17: wc(H2+)/wc(d) = Ad / Ar(H2+) = 0.9992316600030(43)
EI_H2_u = 1.310581219937e7 / mu_u_c2_m
D17 = 0.9992316600030; u_D17 = 4.3e-12
# D18: wc(C4+)/wc(HD+) = 4 * Ar(HD+) / Ar_C4 = 1.007310263905(20)
dEB_C4_u = 11.939000e7 / mu_u_c2_m
EI_HD_u = 1.312246841650e7 / mu_u_c2_m
D18 = 1.007310263905; u_D18 = 2.0e-11
# Wait: check D15-D18 implied A_r(p), A_r(d) vs CODATA 2022!
print(f"  Check D15 -> Ap = {D15*Ar_C6/6.0:.13f} (CODATA22: {Ap0:.13f})")
print(f"  Check D16 -> Ad = {D16*Ar_C6/6.0:.13f} (CODATA22: {Ad0:.13f})")
print(f"  Check D17 -> Ar(H2+) = {Ad0/D17:.13f}, 2*Ap+Ae-EI = {2*Ap0+Ae0-EI_H2_u:.13f}")
print(f"  Check D18 -> wc(C4+)/wc(HD+)={D18:.12f} vs 4*(Ap+Ad+Ae-EI)/(12-4Ae+dEB)={4*(Ap0+Ad0+Ae0-EI_HD_u)/(12-4*Ae0+dEB_C4_u):.12f}")

# Atomic H & D 1S-2S (from 2409.03787 Table tab:rydfreq A5-A7)
nu_H_exp = float(ca["constants_codata2022"]["nu_H_exp_kHz"])
u_nu_H_exp = float(ca["constants_codata2022"]["u_nu_H_exp_kHz"])
nu_D_exp = float(ca["constants_codata2022"]["nu_D_exp_kHz"])
u_nu_D_exp = float(ca["constants_codata2022"]["u_nu_D_exp_kHz"])
cov_HD_exp = float(ca["constants_codata2022"]["cov_HD_exp_kHz2"])

# Exact H & D 1S-2S derivatives (recomputed cleanly at CODATA 2022)
b_inf_H = nu_H_exp / Rc0
b_inf_D = nu_D_exp / Rc0
b_rp2_H = -1368.993897  # exact full derivative from cancellation_audit.py
b_rd2_D = -1370.057376
# Weak mass sensitivity of atomic 1S-2S: nu_X ~ R_inf * (1 + m_e/m_N)^-1 => d nu_X / d Ae = -nu_X / (Ap*(1+Ae/Ap)^2)
b_Ae_H = -nu_H_exp / (Ap0 + Ae0)
b_Ap_H =  nu_H_exp * Ae0 / (Ap0 * (Ap0 + Ae0))
b_Ae_D = -nu_D_exp / (Ad0 + Ae0)
b_Ad_D =  nu_D_exp * Ae0 / (Ad0 * (Ad0 + Ae0))
# Exact atomic theory residuals (from cancellation_audit.py: nu_th - nu_exp)
dnu_H_th_minus_exp = 0.7309   # kHz (at CODATA 2022)
dnu_D_th_minus_exp = 0.6614   # kHz (at CODATA 2022)
# Exact CODATA 2022 theory uncertainties for H 1S-2S and D 1S-2S:
# From Table tab:deltaRyd: B1=1.6, B2=0.20, r(B1,B2)=0.9946; B17=1.5, B18=0.18, r(B17,B18)=0.9946 (approx same as B1,B2)
# Wait: u^2(2S-1S) = u^2(B1) + u^2(B2) - 2*r*u(B1)*u(B2)
u_B1, u_B2, u_B17, u_B18 = 1.6, 0.20, 1.5, 0.18
u_H_th = math.sqrt(u_B1**2 + u_B2**2 - 2*0.9946*u_B1*u_B2)
u_D_th = math.sqrt(u_B17**2 + u_B18**2 - 2*0.9946*u_B17*u_B18) # check r(B17,B18) below!
# Cross-cov between (B2-B1) and (B18-B17): use r(B1,B17)=0.9700, r(B1,B18)=0.9653, r(B2,B17)=0.9653, r(B2,B18)=0.9700!
cov_HD_th = (0.9700*u_B2*u_B18 - 0.9653*u_B2*u_B17 - 0.9653*u_B1*u_B18 + 0.9700*u_B1*u_B17)
# Wait: for r(B17,B18), check actual B1,B2,B17,B18: 2S-1S u_0 is 7/8 of 1S u_0!
# So u_H_th ~ (7/8)*1.6 = 1.401 kHz! Let's check exact formula:
print(f"  CODATA 2022 derived H/D 1S-2S theory uncert: u_H_th={u_H_th:.3f} kHz, u_D_th={u_D_th:.3f} kHz, r_HD_th={cov_HD_th/(u_H_th*u_D_th):.4f}")

# Weights (w_p, w_d) for the 3 HD+ CODATA 2022 transitions (from nonadiabatic 2611.30481)
hdp_keys = ["rot (0,0)->(0,1)", "rovib (0,0)->(1,1)", "overtone (0,3)->(9,3)"]
wp_vec = np.array([float(ca["HDplus_key"][k]["wp"]) for k in hdp_keys])
wd_vec = np.array([float(ca["HDplus_key"][k]["wd"]) for k in hdp_keys])

# Check exact atomic-to-molecular residual scaling:
# Recall (A) uses CODATA 2022 R_inf, r_p, r_d (with muonic H/D correlations)
# Parameters: theta = [dAe, dAp, dAd, dRc, drp2, drd2] (6 parameters!)
def build_penning_block():
    """Return y_pen (5), J_pen (5,3) for [dAe, dAp, dAd], C_pen (5,5)."""
    # Inputs: [Ae(g-factor), D15, D16, D17, D18]
    # Use CODATA 2018 g-factor A_r(e) = 5.48579909065(16)e-4 (u_r = 2.9e-11) -- independent of HD+!
    y = np.array([
        Ae0_18 - Ae0,
        D15 - 6.0 * Ap0 / Ar_C6,
        D16 - 6.0 * Ad0 / Ar_C6,
        D17 - Ad0 / (2.0 * Ap0 + Ae0 - EI_H2_u),
        D18 - 4.0 * (Ap0 + Ad0 + Ae0 - EI_HD_u) / (12.0 - 4.0 * Ae0 + dEB_C4_u),
    ])
    Ar_H2 = 2.0 * Ap0 + Ae0 - EI_H2_u
    Ar_HD = Ap0 + Ad0 + Ae0 - EI_HD_u
    Ar_C4 = 12.0 - 4.0 * Ae0 + dEB_C4_u
    J = np.array([
        [1.0, 0.0, 0.0],
        [36.0 * Ap0 / Ar_C6**2, 6.0 / Ar_C6, 0.0],
        [36.0 * Ad0 / Ar_C6**2, 0.0, 6.0 / Ar_C6],
        [-Ad0 / Ar_H2**2, -2.0 * Ad0 / Ar_H2**2, 1.0 / Ar_H2 - 0.0],
        [4.0 / Ar_C4 + 16.0 * Ar_HD / Ar_C4**2, 4.0 / Ar_C4, 4.0 / Ar_C4],
    ])
    C = np.diag([u_Ae_18**2, u_D15**2, u_D16**2, u_D17**2, u_D18**2])
    return y, J, C

y_pen, J_pen, C_pen = build_penning_block()
th_p, cov_p, chi2_p, _ = gls_solve(y_pen, J_pen, C_pen)
mp_p, smp_p, ur_mp_p = ratio_stats(Ap0, Ae0, np.array([0,1,0]), np.array([1,0,0]), th_p, cov_p)
md_p, smd_p, ur_md_p = ratio_stats(Ad0, Ae0, np.array([0,0,1]), np.array([1,0,0]), th_p, cov_p)
dp_p, sdp_p, ur_dp_p = ratio_stats(Ad0, Ap0, np.array([0,0,1]), np.array([0,1,0]), th_p, cov_p)
print(f"\n  [P] Penning-only (D15-D18 + g-fac Ae18): mp/me={mp_p:.9f}({smp_p*1e9:.1f}) [u_r={ur_mp_p:.2e}] | md/me={md_p:.9f}({smd_p*1e9:.1f}) [u_r={ur_md_p:.2e}] | md/mp={dp_p:.10f}({sdp_p*1e10:.1f}) [u_r={ur_dp_p:.2e}] | chi2={chi2_p:.2f}")

# Helper to run full 6-param adjustment [dAe, dAp, dAd, dRc, drp2, drd2]
def run_scenario(name, use_wd=False, u_th_mol=None, f_mol_shift=None,
                 use_muonic=True, use_hd_1s2s=True, use_penning=True,
                 u_exp_mol=None, extra_h2p=None, Rinf_free=False, synthetic_zero=False):
    """Run linearized GLS for [dAe, dAp, dAd, dRc, drp2, drd2]."""
    if u_th_mol is None: u_th_mol = u_th_21
    if u_exp_mol is None: u_exp_mol = u_exp_22
    if f_mol_shift is None: f_mol_shift = np.zeros(3)
    # Build data blocks: list of (y_b, J_b, C_b)
    ys, Js, Cs = [], [], []
    # 1. Penning block (5 obs)
    if use_penning:
        Jp = np.zeros((5, 6)); Jp[:, :3] = J_pen
        ys.append(np.zeros(5) if synthetic_zero else y_pen); Js.append(Jp); Cs.append(C_pen)
    # 2 & 3. Molecular HD+ block (3 obs) + optional H2+ block (n_h obs)
    # Build combined molecular block so shared H 1S-2S experimental covariance
    # between HD+ and H2+ is propagated exactly when use_wd=True!
    C_em = np.outer(u_exp_mol, u_exp_mol) * R_exp
    C_tm = np.outer(u_th_mol, u_th_mol) * R_th
    y_mol = np.zeros(3) if synthetic_zero else (f_exp_22 - (f_th_22 + f_mol_shift))
    J_mol = np.zeros((3, 6))
    J_mol[:, 0] = b_lpd_22 * dlpd_dAe + b_ld_18 * dld_dAe
    J_mol[:, 1] = b_lpd_22 * dlpd_dAp + b_ld_18 * dld_dAp
    J_mol[:, 2] = b_lpd_22 * dlpd_dAd + b_ld_18 * dld_dAd
    J_mol[:, 3] = b_inf_18
    J_mol[:, 4] = b_rp_18
    J_mol[:, 5] = b_rd_18

    n_h = len(extra_h2p) if extra_h2p is not None else 0
    if n_h > 0:
        y_h = np.zeros(n_h)
        J_h = np.zeros((n_h, 6))
        u_h_mol = np.zeros(n_h)
        wh_list = np.zeros(n_h)
        for idx, item in enumerate(extra_h2p):
            hk = item["key"]
            hb = bw["betas_H2plus_BO"][hk]
            w_h = None
            for ck, cv in ca["H2plus_key"].items():
                if ck.endswith(hk):
                    w_h = float(cv["w_H2plus"])
                    break
            wh_list[idx] = w_h
            b_mup = hb["b_mup_kHz"]
            b_inf = hb["b_inf"]
            b_rp  = hb["b_rp_kHz_fm2"]
            J_h[idx, 0] = b_mup * (-mpme0 / Ae0)
            J_h[idx, 1] = b_mup * (1.0 / Ae0)
            J_h[idx, 3] = b_inf
            J_h[idx, 4] = b_rp
            u_h_mol[idx] = math.sqrt(item["u_exp"]**2 + item["u_th"]**2)
        y_m_all = np.concatenate([y_mol, y_h])
        J_m_all = np.vstack([J_mol, J_h])
        C_m_all = np.zeros((3 + n_h, 3 + n_h))
        C_m_all[:3, :3] = C_em + C_tm
        C_m_all[3:, 3:] = np.diag(u_h_mol**2)
        W_all = np.vstack([np.column_stack([wp_vec, wd_vec]),
                           np.column_stack([wh_list, np.zeros(n_h)])])
    else:
        y_m_all = y_mol
        J_m_all = J_mol
        C_m_all = C_em + C_tm
        W_all = np.column_stack([wp_vec, wd_vec])

    if use_wd:
        y_H_res = 0.0 if synthetic_zero else -dnu_H_th_minus_exp
        y_D_res = 0.0 if synthetic_zero else -dnu_D_th_minus_exp
        y_m_wd = y_m_all - W_all[:, 0] * y_H_res - W_all[:, 1] * y_D_res
        J_m_wd = J_m_all.copy()
        J_m_wd[:, 0] -= W_all[:, 0] * b_Ae_H + W_all[:, 1] * b_Ae_D
        J_m_wd[:, 1] -= W_all[:, 0] * b_Ap_H
        J_m_wd[:, 2] -= W_all[:, 1] * b_Ad_D
        J_m_wd[:, 3] -= W_all[:, 0] * b_inf_H + W_all[:, 1] * b_inf_D
        J_m_wd[:, 4] -= W_all[:, 0] * b_rp2_H
        J_m_wd[:, 5] -= W_all[:, 1] * b_rd2_D
        C_HD_exp = np.array([[u_nu_H_exp**2, cov_HD_exp], [cov_HD_exp, u_nu_D_exp**2]])
        u_un_hdp = np.array([float(ca["HDplus_key"][k]["u_B60_un_wd_kHz"]) for k in hdp_keys])
        if n_h > 0:
            # Scale atomic B60 u_n (~0.00378 kHz per unit |w_p + w_d|) for H2+ too
            u_un_per_w = u_un_hdp[2] / abs(wp_vec[2] + wd_vec[2])
            u_un_all = np.concatenate([u_un_hdp, np.abs(wh_list) * u_un_per_w])
        else:
            u_un_all = u_un_hdp
        C_m_wd = C_m_all + W_all @ C_HD_exp @ W_all.T + np.diag(u_un_all**2)
        ys.append(y_m_wd); Js.append(J_m_wd); Cs.append(C_m_wd)
    else:
        ys.append(y_m_all); Js.append(J_m_all); Cs.append(C_m_all)

    # 4. H/D 1S-2S + R_inf + r_p + r_d priors
    if Rinf_free:
        # No R_inf, r_p, r_d priors at all! Fix drp2, drd2 irrelevant (only keep cols 0..3!)
        pass
    elif use_muonic:
        # CODATA 2022 R_inf c, r_p^2, r_d^2 (using CODATA 2018-like strong correlations scaled to 2022 uncerts)
        u_rp2 = 2.0 * rp0 * u_rp_22
        u_rd2 = 2.0 * rd0 * u_rd_22
        R_rr = np.array([[1.0, 0.886, 0.904], [0.886, 1.0, 0.992], [0.904, 0.992, 1.0]])
        u_rr = np.array([u_Rc_22, u_rp2, u_rd2])
        C_rr = np.outer(u_rr, u_rr) * R_rr
        J_rr = np.zeros((3, 6)); J_rr[:, 3:] = np.eye(3)
        ys.append(np.zeros(3)); Js.append(J_rr); Cs.append(C_rr)
    else:
        # NO muonic H/D data! Use CODATA 2022 tab:radcomp electronic-only H/D values:
        # R_inf = 10973731.568276(44) m^-1 -> c*R_inf = 3289841960284.8(13.2) kHz!
        # r_p = 0.8529(43) fm, r_d = 2.1326(17) fm (2.8 sigma above muonic H/D!)
        Rc_nomu = 10973731.568276 * c_SI / 1000.0
        u_Rc_nomu = 44e-6 * c_SI / 1000.0
        rp_nomu, u_rp_nomu = 0.8529, 0.0043
        rd_nomu, u_rd_nomu = 2.1326, 0.0017
        y_rr = np.zeros(3) if synthetic_zero else np.array([Rc_nomu - Rc0, rp_nomu**2 - rp0**2, rd_nomu**2 - rd0**2])
        u_rr = np.array([u_Rc_nomu, 2*rp_nomu*u_rp_nomu, 2*rd_nomu*u_rd_nomu])
        R_rr = np.array([[1.0, 0.95, 0.95], [0.95, 1.0, 0.99], [0.95, 0.99, 1.0]])
        J_rr = np.zeros((3, 6)); J_rr[:, 3:] = np.eye(3)
        ys.append(y_rr); Js.append(J_rr); Cs.append(np.outer(u_rr, u_rr) * R_rr)

    # Assemble block-diagonal C
    y_all = np.concatenate(ys)
    J_all = np.vstack(Js)
    n_tot = len(y_all)
    C_all = np.zeros((n_tot, n_tot))
    pos = 0
    for Cb in Cs:
        m = Cb.shape[0]
        C_all[pos:pos+m, pos:pos+m] = Cb
        pos += m

    # Restrict columns to identifiable parameters so J is strictly full rank!
    # When use_penning=False, pure spectroscopy depends only on mass ratios (mp/me, md/me),
    # not on the absolute mass scale A_r(e) in u, so we gauge-fix dAe = 0 (drop col 0).
    if Rinf_free:
        active = [0, 1, 2, 3] if use_penning else [1, 2, 3]
        keep_rows = list(range(n_tot))
    elif use_wd:
        active = [0, 1, 2, 3] if use_penning else [1, 2, 3]
        keep_rows = list(range(n_tot - 3)) + [n_tot - 3]
    else:
        active = [0, 1, 2, 3, 4, 5] if use_penning else [1, 2, 3, 4, 5]
        keep_rows = list(range(n_tot))
    th_s, cov_s, chi2, pulls = gls_solve(y_all[keep_rows], J_all[np.ix_(keep_rows, active)], C_all[np.ix_(keep_rows, keep_rows)])
    th = np.zeros(6); cov = np.zeros((6, 6))
    th[active] = th_s; cov[np.ix_(active, active)] = cov_s

    mp_v, smp_v, ur_mp = ratio_stats(Ap0, Ae0, np.array([0,1,0,0,0,0]), np.array([1,0,0,0,0,0]), th, cov)
    md_v, smd_v, ur_md = ratio_stats(Ad0, Ae0, np.array([0,0,1,0,0,0]), np.array([1,0,0,0,0,0]), th, cov)
    dp_v, sdp_v, ur_dp = ratio_stats(Ad0, Ap0, np.array([0,0,1,0,0,0]), np.array([0,1,0,0,0,0]), th, cov)
    g_lpd = np.array([dlpd_dAe, dlpd_dAp, dlpd_dAd, 0, 0, 0])
    lpd_v = lpd0 + float(g_lpd @ th); slpd_v = math.sqrt(max(0.0, float(g_lpd @ cov @ g_lpd)))
    Ae_v, sAe_v = Ae0 + th[0], math.sqrt(max(0.0, float(cov[0, 0])))
    dof = len(keep_rows) - len(active)
    print(f"  [{name:28s}] mp/me={mp_v:.9f}({smp_v*1e9:4.1f}) [{ur_mp:.2e}] | md/me={md_v:.9f}({smd_v*1e9:4.1f}) [{ur_md:.2e}] | md/mp={dp_v:.10f}({sdp_v*1e10:4.1f}) [{ur_dp:.2e}] | chi2={chi2:5.2f}/{dof}")
    return {
        "name": name, "mp_me": mp_v, "u_mp_me": smp_v, "ur_mp_me": ur_mp,
        "md_me": md_v, "u_md_me": smd_v, "ur_md_me": ur_md,
        "md_mp": dp_v, "u_md_mp": sdp_v, "ur_md_mp": ur_dp,
        "lam_pd": lpd_v, "u_lam_pd": slpd_v, "ur_lam_pd": slpd_v / lpd_v,
        "Ae": Ae_v, "u_Ae": sAe_v, "ur_Ae": sAe_v / Ae_v,
        "chi2": chi2, "dof": dof,
    }

scenarios = []
# A / B0: Current 2107.14497 theory uncertainty (100% u_th) -- Std vs WD (with & without muonic H/D)
scenarios.append(run_scenario("A: Std CODATA22 + muonic", use_wd=False, use_muonic=True))
scenarios.append(run_scenario("A_nomu: Std H/D (no muonic)", use_wd=False, use_muonic=False))
scenarios.append(run_scenario("B0: WD 100% u_th (no rp,rd)", use_wd=True, u_th_mol=u_th_21, use_muonic=True))
scenarios.append(run_scenario("B0_nomu: WD 100% (no muonic)", use_wd=True, u_th_mol=u_th_21, use_muonic=False))

# Hypothetical reduced-theory-error inputs (NOT derived from contact cancellation!)
# WITH matched standard controls (A1, A2, A3 and nomu controls) using the IDENTICAL u_th_mol!
u_th_B1 = np.array([0.005, 0.123, 0.80])
u_th_B2 = np.sqrt((0.05 * u_th_21)**2 + np.array([0.035, 0.035, 0.05])**2)
u_th_B3 = np.array([0.035, 0.035, 0.10])

scenarios.append(run_scenario("A1: Std 25% hyp u_th (ctrl)", use_wd=False, u_th_mol=u_th_B1, use_muonic=True))
scenarios.append(run_scenario("B1: WD 25% hyp u_th", use_wd=True, u_th_mol=u_th_B1, use_muonic=True))
scenarios.append(run_scenario("A1_nomu: Std 25% (no mu)", use_wd=False, u_th_mol=u_th_B1, use_muonic=False))
scenarios.append(run_scenario("B1_nomu: WD 25% (no mu)", use_wd=True, u_th_mol=u_th_B1, use_muonic=False))

scenarios.append(run_scenario("A2: Std 5%+35Hz hyp (ctrl)", use_wd=False, u_th_mol=u_th_B2, use_muonic=True))
scenarios.append(run_scenario("B2: WD 5%+35Hz hyp", use_wd=True, u_th_mol=u_th_B2, use_muonic=True))
scenarios.append(run_scenario("A2_nomu: Std 5%+35Hz (nomu)", use_wd=False, u_th_mol=u_th_B2, use_muonic=False))
scenarios.append(run_scenario("B2_nomu: WD 5%+35Hz (nomu)", use_wd=True, u_th_mol=u_th_B2, use_muonic=False))

scenarios.append(run_scenario("A3: Std 35Hz floor (ctrl)", use_wd=False, u_th_mol=u_th_B3, use_muonic=True))
scenarios.append(run_scenario("B3: WD 35Hz floor", use_wd=True, u_th_mol=u_th_B3, use_muonic=True))
scenarios.append(run_scenario("A3_nomu: Std 35Hz (no mu)", use_wd=False, u_th_mol=u_th_B3, use_muonic=False))
scenarios.append(run_scenario("B3_nomu: WD 35Hz (no mu)", use_wd=True, u_th_mol=u_th_B3, use_muonic=False))

# C: Zhong et al. 2026 (2603.07858) -1.36 kHz m alpha^6 shift on (0,0)->(1,1)
shift_2603 = np.array([0.0, -1.36, 0.0])
scenarios.append(run_scenario("C1: Std 100% + 2603 -1.36kHz", use_wd=False, f_mol_shift=shift_2603, use_muonic=True))
scenarios.append(run_scenario("C1_B2: Std B2 + 2603 (ctrl)", use_wd=False, u_th_mol=u_th_B2, f_mol_shift=shift_2603, use_muonic=True))
scenarios.append(run_scenario("C2: WD B2 + 2603 -1.36kHz", use_wd=True, u_th_mol=u_th_B2, f_mol_shift=shift_2603, use_muonic=True))
# Check sensitivity to printed -1.2580e8 vs true -1.1951e8 in Scenario A!
b_lpd_22 = b_lpd_printed.copy()
scenarios.append(run_scenario("A_chk: printed -1.2580e8", use_wd=False, use_muonic=True))
b_lpd_22 = b_lpd_true.copy()

# Direct matched-control WD/Std summary (proves gains in B1-B3 come from smaller u_th, NOT from WD!)
scen_by_prefix = {s["name"].split(":")[0]: s for s in scenarios}
print("\n=== Matched-Control Check (WD vs Std at IDENTICAL u_th_mol) ===")
matched_controls = []
for std_k, wd_k, desc in [
    ("A",       "B0",      "100% 2107 u_th (muonic)"),
    ("A_nomu",  "B0_nomu", "100% 2107 u_th (no muonic)"),
    ("A1",      "B1",      "25% hyp u_th (muonic)"),
    ("A1_nomu", "B1_nomu", "25% hyp u_th (no muonic)"),
    ("A2",      "B2",      "5%+35Hz hyp u_th (muonic)"),
    ("A2_nomu", "B2_nomu", "5%+35Hz hyp u_th (no muonic)"),
    ("A3",      "B3",      "35Hz floor hyp u_th (muonic)"),
    ("A3_nomu", "B3_nomu", "35Hz floor hyp u_th (no muonic)"),
]:
    ss, sw = scen_by_prefix[std_k], scen_by_prefix[wd_k]
    A_ref = scen_by_prefix["A"]
    row = {
        "desc": desc, "std_key": std_k, "wd_key": wd_k,
        "std_ur_mp": ss["ur_mp_me"], "wd_ur_mp": sw["ur_mp_me"],
        "std_gain_vs_A_mp": A_ref["ur_mp_me"] / ss["ur_mp_me"],
        "wd_gain_vs_A_mp":  A_ref["ur_mp_me"] / sw["ur_mp_me"],
        "direct_wd_over_std_mp": ss["ur_mp_me"] / sw["ur_mp_me"],
        "direct_wd_over_std_md": ss["ur_md_me"] / sw["ur_md_me"],
    }
    matched_controls.append(row)
    print(f"  {desc:32s}: Std gain vs A = {row['std_gain_vs_A_mp']:.3f}x | WD gain vs A = {row['wd_gain_vs_A_mp']:.3f}x | Direct WD/Std = {row['direct_wd_over_std_mp']:.4f}x (mp/me), {row['direct_wd_over_std_md']:.4f}x (md/me)")

# ---- D: Future projections (with matched Std controls!) ----
print("\n=== 4. FUTURE PROJECTIONS (WD vs matched Std, HD+ and H2+) ===")
f_hdp = f_exp_22
u_1ppt_hdp = 1e-12 * f_hdp
u_01ppt_hdp = 1e-13 * f_hdp
proj = []
proj.append(run_scenario("D1: HD+ WD 1ppt + 35Hz", use_wd=True, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), synthetic_zero=True))
proj.append(run_scenario("D1_std: HD+ Std 1ppt+35Hz", use_wd=False, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), synthetic_zero=True))
proj.append(run_scenario("D2: HD+ WD 1ppt + 10Hz", use_wd=True, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.010,0.010,0.030]), synthetic_zero=True))
proj.append(run_scenario("D3: HD+ WD 0.1ppt + 1Hz", use_wd=True, u_exp_mol=u_01ppt_hdp, u_th_mol=np.array([0.001,0.001,0.005]), synthetic_zero=True))
proj.append(run_scenario("D3_std: HD+ Std 0.1ppt+1Hz", use_wd=False, u_exp_mol=u_01ppt_hdp, u_th_mol=np.array([0.001,0.001,0.005]), synthetic_zero=True))
proj.append(run_scenario("D4: HD+ WD 1ppt Rinf-FREE", use_wd=True, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), Rinf_free=True, synthetic_zero=True))
h2p_1ppt = [
    {"key": "(0,0)->(0,2)", "u_exp": 1e-12 * 5.226e9,   "u_th": 0.035},
    {"key": "(0,0)->(1,0)", "u_exp": 1e-12 * 6.572e10,  "u_th": 0.035},
    {"key": "(0,0)->(5,0)", "u_exp": 1e-12 * 2.916e11,  "u_th": 0.100},
]
h2p_01ppt = [
    {"key": "(0,0)->(0,2)", "u_exp": 1e-13 * 5.226e9,   "u_th": 0.001},
    {"key": "(0,0)->(1,0)", "u_exp": 1e-13 * 6.572e10,  "u_th": 0.001},
    {"key": "(0,0)->(5,0)", "u_exp": 1e-13 * 2.916e11,  "u_th": 0.005},
]
proj.append(run_scenario("D5: HD+H2+ WD 1ppt+35Hz", use_wd=True, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), extra_h2p=h2p_1ppt, synthetic_zero=True))
proj.append(run_scenario("D6: HD+H2+ WD 1ppt RinfFREE", use_wd=True, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), extra_h2p=h2p_1ppt, Rinf_free=True, synthetic_zero=True))
proj.append(run_scenario("D7: HD+H2+ WD 0.1ppt+1Hz", use_wd=True, u_exp_mol=u_01ppt_hdp, u_th_mol=np.array([0.001,0.001,0.005]), extra_h2p=h2p_01ppt, synthetic_zero=True))
proj.append(run_scenario("D8: HD+H2+ Std 1ppt+35Hz", use_wd=False, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), extra_h2p=h2p_1ppt, synthetic_zero=True))
proj.append(run_scenario("D9: HD+H2+ Std 0.1ppt+1Hz", use_wd=False, u_exp_mol=u_01ppt_hdp, u_th_mol=np.array([0.001,0.001,0.005]), extra_h2p=h2p_01ppt, synthetic_zero=True))
proj.append(run_scenario("D7_nomu: WD 0.1ppt (no mu)", use_wd=True, use_muonic=False, u_exp_mol=u_01ppt_hdp, u_th_mol=np.array([0.001,0.001,0.005]), extra_h2p=h2p_01ppt, synthetic_zero=True))
proj.append(run_scenario("D9_nomu: Std 0.1ppt (no mu)", use_wd=False, use_muonic=False, u_exp_mol=u_01ppt_hdp, u_th_mol=np.array([0.001,0.001,0.005]), extra_h2p=h2p_01ppt, synthetic_zero=True))
proj.append(run_scenario("D10: Spec-only 1ppt RinfFREE", use_wd=True, use_penning=False, u_exp_mol=u_1ppt_hdp, u_th_mol=np.array([0.035,0.035,0.10]), extra_h2p=h2p_1ppt, Rinf_free=True, synthetic_zero=True))

# ==============================================================================
# 5. COMPARISON WITH arXiv:2505.05615-STYLE JOINT MHI + H/D 1S-2S LSA
# ==============================================================================
print("\n=== 5. COMPARISON WITH arXiv:2505.05615-STYLE JOINT MHI + H/D 1S-2S LSA (NO PRIORS, NO PENNING) ===")
# 5 FCs: [d(mp/me), d(md/me), d(c*R_inf), d(rp^2), d(rd^2)] from 3 HD+ + 3 H2+ + H 1S-2S + D 1S-2S
dlpd_dmp = (mdme0 / (mpme0 + mdme0))**2
dlpd_dmd = (mpme0 / (mpme0 + mdme0))**2
drp_hdp = np.array([float(ca["HDplus_key"][k]["drho_ep"]) for k in hdp_keys])
drd_hdp = np.array([float(ca["HDplus_key"][k]["drho_ed"]) for k in hdp_keys])
h2_keys_2505 = ["(0,0)->(0,2)", "(0,0)->(1,0)", "(0,0)->(5,0)"]
wh_2505 = np.zeros(3); drp_h2_2505 = np.zeros(3); f_h2_2505 = np.zeros(3)
b_mup_h2_2505 = np.zeros(3); b_inf_h2_2505 = np.zeros(3); b_rp_h2_2505 = np.zeros(3)
for i, hk in enumerate(h2_keys_2505):
    hb = bw["betas_H2plus_BO"][hk]
    cv = [v for k, v in ca["H2plus_key"].items() if k.endswith(hk)][0]
    wh_2505[i] = float(cv["w_H2plus"])
    drp_h2_2505[i] = float(cv["drho_ep"])
    f_h2_2505[i] = hb["f_nr_kHz"]
    b_mup_h2_2505[i] = hb["b_mup_kHz"]
    b_inf_h2_2505[i] = hb["b_inf"]
    b_rp_h2_2505[i] = hb["b_rp_kHz_fm2"]

def run_2505_joint_case(label, u_exp_hdp, u_exp_h2p, u_nc_hdp, u_nc_h2p, r_nc,
                        u_1S_H=1.6, u_1S_D=1.5, r_1S=0.97, add_Rinf_prior=False):
    n_mol = 6
    n_tot = 8 + (1 if add_Rinf_prior else 0)
    J = np.zeros((n_tot, 5))
    J[0:3, 0] = b_lpd_22 * dlpd_dmp
    J[0:3, 1] = b_lpd_22 * dlpd_dmd + b_ld_18
    J[0:3, 2] = b_inf_18
    J[0:3, 3] = b_rp_18
    J[0:3, 4] = b_rd_18
    J[3:6, 0] = b_mup_h2_2505
    J[3:6, 2] = b_inf_h2_2505
    J[3:6, 3] = b_rp_h2_2505
    J[6, 0] = nu_H_exp / (mpme0 * (mpme0 + 1.0))
    J[6, 2] = b_inf_H
    J[6, 3] = b_rp2_H
    J[7, 1] = nu_D_exp / (mdme0 * (mdme0 + 1.0))
    J[7, 2] = b_inf_D
    J[7, 4] = b_rd2_D
    if add_Rinf_prior:
        J[8, 2] = 1.0

    # Shared 1S contact u_0 covariance across MHI and H/D 1S-2S
    C_c1S = np.array([[u_1S_H**2, r_1S*u_1S_H*u_1S_D], [r_1S*u_1S_H*u_1S_D, u_1S_D**2]])
    L_1S = np.zeros((n_tot, 2))
    L_1S[0:3, 0] = drp_hdp; L_1S[0:3, 1] = drd_hdp
    L_1S[3:6, 0] = 2.0 * drp_h2_2505
    L_1S[6, 0] = drho_H; L_1S[7, 1] = drho_D
    C_1S = L_1S @ C_c1S @ L_1S.T

    C_base = np.zeros((n_tot, n_tot))
    C_base[0:3, 0:3] += np.diag(u_exp_hdp**2)
    C_base[3:6, 3:6] += np.diag(u_exp_h2p**2)
    C_base[6:8, 6:8] += np.array([[u_nu_H_exp**2, cov_HD_exp], [cov_HD_exp, u_nu_D_exp**2]])
    C_base[6, 6] += 0.004**2; C_base[7, 7] += 0.004**2  # atomic 2S-1S u_n
    if add_Rinf_prior:
        C_base[8, 8] = u_Rc_22**2
    u_nc = np.concatenate([u_nc_hdp, u_nc_h2p])
    R_nc = np.full((n_mol, n_mol), r_nc); np.fill_diagonal(R_nc, 1.0)
    C_base[0:6, 0:6] += np.outer(u_nc, u_nc) * R_nc

    # (a) 2505-style: zero MHI-atomic cross-covariance
    C_2505 = C_base + C_1S.copy()
    C_2505[0:6, 6:8] = 0.0; C_2505[6:8, 0:6] = 0.0
    # (b) Exact MHI-atomic 1S contact cross-covariance
    C_exact = C_base + C_1S
    # (c) Invertible WD transform T applied to (b): verify exact equivalence
    T = np.eye(n_tot)
    T[0:3, 6] = -wp_vec; T[0:3, 7] = -wd_vec
    T[3:6, 6] = -wh_2505

    y0 = np.zeros(n_tot)
    _, cov_a, _, _ = gls_solve(y0, J, C_2505)
    _, cov_b, _, _ = gls_solve(y0, J, C_exact)
    _, cov_c, _, _ = gls_solve(y0, T @ J, T @ C_exact @ T.T)
    # (d) WD-only (first 6 rows + optional Rinf prior, 3 FCs [mp/me, md/me, Rc], rp/rd eliminated)
    rows_d = list(range(6)) + ([8] if add_Rinf_prior else [])
    _, cov_d, _, _ = gls_solve(np.zeros(len(rows_d)), (T @ J)[np.ix_(rows_d, [0,1,2])], (T @ C_exact @ T.T)[np.ix_(rows_d, rows_d)])

    def unpack(c, has_r=True):
        d = {"ur_mp_me": math.sqrt(c[0,0])/mpme0, "ur_md_me": math.sqrt(c[1,1])/mdme0, "ur_Rinf": math.sqrt(c[2,2])/Rc0}
        if has_r:
            d["u_rp_am"] = math.sqrt(c[3,3])/(2*rp0)*1e3
            d["u_rd_am"] = math.sqrt(c[4,4])/(2*rd0)*1e3
        return d
    sa, sb, sd = unpack(cov_a), unpack(cov_b), unpack(cov_d, has_r=False)
    equiv_err = float(np.max(np.abs(cov_b - cov_c)))
    print(f"  [{label}] (WD-equiv max|dCov|={equiv_err:.2e})")
    print(f"    2505-style (no MHI-at cov): mp={sa['ur_mp_me']:.2e}, md={sa['ur_md_me']:.2e}, Rc={sa['ur_Rinf']:.2e}, rp={sa['u_rp_am']:.2f}am, rd={sa['u_rd_am']:.2f}am")
    print(f"    Exact corr (=WD+H/D 1S2S) : mp={sb['ur_mp_me']:.2e}, md={sb['ur_md_me']:.2e}, Rc={sb['ur_Rinf']:.2e}, rp={sb['u_rp_am']:.2f}am, rd={sb['u_rd_am']:.2f}am | gain mp={sa['ur_mp_me']/sb['ur_mp_me']:.2f}x, md={sa['ur_md_me']/sb['ur_md_me']:.2f}x")
    return {
        "label": label, "wd_equiv_max_cov_diff": equiv_err,
        "lsa_2505_style": sa, "lsa_exact_1S_corr": sb, "wd_only_3fc": sd,
        "gain_exact_over_2505": {
            "mp_me": sa["ur_mp_me"]/sb["ur_mp_me"],
            "md_me": sa["ur_md_me"]/sb["ur_md_me"],
            "Rinf":  sa["ur_Rinf"]/sb["ur_Rinf"],
            "rp":    sa["u_rp_am"]/sb["u_rp_am"],
            "rd":    sa["u_rd_am"]/sb["u_rd_am"],
        },
    }

c_2107 = 49.84 / math.pi  # kHz per unit |drho_ep + drho_ed| (matching 2107.14497 Eqs. 12+15)
u_21_hdp_prop = c_2107 * np.abs(drp_hdp + drd_hdp)
u_21_h2_prop  = c_2107 * np.abs(2.0 * drp_h2_2505)
u_1S_hdp_b = np.sqrt((drp_hdp*1.6)**2 + (drd_hdp*1.5)**2 + 2*0.97*drp_hdp*drd_hdp*1.6*1.5)
u_1S_h2_b  = np.abs(2.0 * drp_h2_2505) * 1.6
u_nc_hdp_21 = np.sqrt(u_21_hdp_prop**2 - u_1S_hdp_b**2)
u_nc_h2_21  = np.sqrt(u_21_h2_prop**2 - u_1S_h2_b**2)

comp_2505 = [
    run_2505_joint_case("2107-prop 1Hz exp, r_nc=1.00 (low-v 3+3)", np.full(3,0.001), np.full(3,0.001), u_nc_hdp_21, u_nc_h2_21, 1.00),
    run_2505_joint_case("2107-prop 1Hz exp, r_nc=0.99 (low-v 3+3)", np.full(3,0.001), np.full(3,0.001), u_nc_hdp_21, u_nc_h2_21, 0.99),
    run_2505_joint_case("2107-prop 1Hz exp, r_nc=0.95 (low-v 3+3)", np.full(3,0.001), np.full(3,0.001), u_nc_hdp_21, u_nc_h2_21, 0.95),
    run_2505_joint_case("Future 0.1ppt + 1Hz nc, r_nc=0 (no priors)", 1e-13*f_hdp, 1e-13*f_h2_2505, np.array([0.001,0.001,0.005]), np.array([0.001,0.001,0.005]), 0.0),
    run_2505_joint_case("Future 0.1ppt + 1Hz nc, r_nc=0 (+Rinf prior)", 1e-13*f_hdp, 1e-13*f_h2_2505, np.array([0.001,0.001,0.005]), np.array([0.001,0.001,0.005]), 0.0, add_Rinf_prior=True),
    run_2505_joint_case("Future 1Hz exp + 1Hz nc, r_nc=0 (no priors)", np.full(3,0.001), np.full(3,0.001), np.full(3,0.001), np.full(3,0.001), 0.0),
]

# Print comparison improvement factors vs Scenario A (Std CODATA 2022 + muonic)
print("\n=== Improvement Factors vs Scenario A (Std CODATA 2022 + muonic) ===")
A = scenarios[0]
for s in scenarios[1:] + proj:
    print(f"  {s['name']:28s}: mp/me gain={A['ur_mp_me']/s['ur_mp_me']:.2f}x | md/me gain={A['ur_md_me']/s['ur_md_me']:.2f}x | md/mp gain={A['ur_md_mp']/s['ur_md_mp']:.2f}x")

out = {
    "penning_only": {"mp_me": mp_p, "u_mp_me": smp_p, "md_me": md_p, "u_md_me": smd_p, "md_mp": dp_p, "u_md_mp": sdp_p, "chi2": chi2_p},
    "gls_equivalence_check": {
        "max_abs_theta_diff": float(np.max(np.abs(th_raw - th_wd))),
        "max_abs_cov_diff": float(np.max(np.abs(cov_raw - cov_wd))),
        "chi2_diff": float(abs(chi2_raw - chi2_wd)),
        "u_lam_pd_exact_raw": float(math.sqrt(cov_raw[1, 1])),
        "u_lam_pd_exact_wd": float(math.sqrt(cov_wd[1, 1])),
        "u_lam_pd_uncorr": float(math.sqrt(cov_unc[1, 1])),
    },
    "scenarios": scenarios,
    "matched_controls": matched_controls,
    "projections": proj,
    "comparison_2505_05615": comp_2505,
    "beta_lpd_0393_typo_check": {
        "printed_2212_codata22": -1.2580e8,
        "inferred_from_beta_Ae": float(2.6664e14 / dlpd_dAe),
        "inferred_from_beta_Ap": float(-9.6785e10 / dlpd_dAp),
        "inferred_from_beta_Ad": float(-2.4227e10 / dlpd_dAd),
        "bo_finite_diff": bw["beta_benchmark_HDplus"]["(0,3)->(9,3)"]["b_pd_BO"],
    },
}
with open(f"{DATA}/gls_mass_ratios.json", "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved data/gls_mass_ratios.json")
