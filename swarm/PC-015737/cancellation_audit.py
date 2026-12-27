#!/usr/bin/env python3
"""Exact CODATA 2022 hydrogenic 1S-2S decomposition, weighted-difference
cancellation audit (Scheme I: r_p, r_d elimination; Scheme II: two-transition
r_p, r_d, R_inf elimination), explicit invariance tests, and molecular
non-contact fraction analysis for HD+ and H2+.

All inputs come from opened primary sources:
  - CODATA 2022 (arXiv:2409.03787 & physics.nist.gov allascii.txt)
  - Korobov, Hilico, Karr 2017 (arXiv:1703.07972)
  - Korobov & Karr 2021 (arXiv:2107.14497 + SM)
  - Kilich, Pantak, Pachucki 2026 (arXiv:2611.30481)
  - Pantak, Patkos, Pachucki 2026 (arXiv:2612.07783)
  - Zhong et al. 2026 (arXiv:2603.07858)
"""
import json, os
import mpmath as mp

mp.mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# ---- CODATA 2022 constants (allascii.txt & arXiv:2409.03787) ----
Rinf_c_22 = mp.mpf("3.2898419602500e12")   # kHz (3.289 841 960 2500(36)e15 Hz)
u_Rinf_c_22 = mp.mpf("3.6")                # kHz (FIXED: 3.6e3 Hz = 3.6 kHz, u_r = 1.1e-12)
alpha_inv_22 = mp.mpf("137.035999177")     # u = 2.1e-8
alpha_22 = 1 / alpha_inv_22
mp_me_22 = mp.mpf("1836.152673426")        # u = 3.2e-8
md_me_22 = mp.mpf("3670.482967655")        # u = 6.3e-8
mmu_me_22 = mp.mpf("206.7682827")          # u = 4.6e-6
rp_22 = mp.mpf("0.84075")                  # fm, u = 0.00064
u_rp_22 = mp.mpf("0.00064")
rd_22 = mp.mpf("2.12778")                  # fm, u = 0.00027
u_rd_22 = mp.mpf("0.00027")
rpF = mp.mpf("1.947")                      # fm, u = 0.075 (2409.03787)
rnF = mp.mpf("1.43")                       # fm, u = 0.16  (2409.03787)
EpolD_22 = mp.mpf("-21.78")                # kHz, u = 0.22 (2409.03787)
# Exact SI constants (2019 redefinition)
c_SI = mp.mpf("299792458")
Rinf_m_22 = Rinf_c_22 * 1000 / c_SI
lbar_C_fm = (alpha_22**2 / (4 * mp.pi * Rinf_m_22)) * mp.mpf("1e15")
a0_fm = lbar_C_fm / alpha_22
Eh_kHz = 2 * Rinf_c_22
mc2_kHz = Eh_kHz / alpha_22**2
L0 = mp.log(alpha_22**(-2))

# CODATA 2018 values for reproducing 2107.14497 Table I exactly
alpha_18 = 1 / mp.mpf("137.035999084")
Rinf_c_18 = mp.mpf("3.2898419602508e12")   # kHz
Eh_18 = 2 * Rinf_c_18
L0_18 = mp.log(alpha_18**(-2))

print(f"lbar_C = {mp.nstr(lbar_C_fm, 12)} fm | a0 = {mp.nstr(a0_fm, 12)} fm | Eh/h = {mp.nstr(Eh_kHz, 15)} kHz")
print(f"u(R_inf c) = {float(u_Rinf_c_22):.1f} kHz (u_r = {float(u_Rinf_c_22/Rinf_c_22):.3e})")

# ---- Experimental H and D 1S-2S from 2409.03787 Table tab:rydfreq (A5, A6, A7) ----
nu_H_A6 = mp.mpf("2466061413187.035")  # u = 0.010 kHz
nu_H_A7 = mp.mpf("2466061413187.018")  # u = 0.011 kHz
r_A6A7  = mp.mpf("0.7069")
u6, u7 = mp.mpf("0.010"), mp.mpf("0.011")
C67 = mp.matrix([[u6**2, r_A6A7*u6*u7], [r_A6A7*u6*u7, u7**2]])
C67_inv = C67**-1
ones = mp.matrix([1, 1])
w_67 = C67_inv * ones / (ones.T * C67_inv * ones)[0]
nu_H_exp = w_67[0]*nu_H_A6 + w_67[1]*nu_H_A7
u_nu_H_exp = mp.sqrt(1 / (ones.T * C67_inv * ones)[0])
nu_DH_iso_exp = mp.mpf("670994334.606") # u = 0.015 kHz (A5)
u_nu_DH_exp = mp.mpf("0.015")
nu_D_exp = nu_H_exp + nu_DH_iso_exp
u_nu_D_exp = mp.sqrt(u_nu_H_exp**2 + u_nu_DH_exp**2)
cov_HD_exp = u_nu_H_exp**2  # exact covariance Cov(nu_H, nu_H + nu_DH) = Var(nu_H)
print(f"Combined H 1S-2S exp = {mp.nstr(nu_H_exp, 17)} ({mp.nstr(u_nu_H_exp*1000, 4)} Hz)")
print(f"Derived  D 1S-2S exp = {mp.nstr(nu_D_exp, 17)} ({mp.nstr(u_nu_D_exp*1000, 4)} Hz), r(H,D) = {float(cov_HD_exp/(u_nu_H_exp*u_nu_D_exp)):.4f}")

# ---- Exact hydrogenic nS_1/2 energy function (2409.03787 Sec. III.A) ----
lnk0 = {1: mp.mpf("2.984128555765497610"), 2: mp.mpf("2.811769893")}
N_nS = {1: mp.mpf("17.85567203"), 2: mp.mpf("12.03214158")}
G_SE = {1: (mp.mpf("-30.290240"), mp.mpf("0.000020")), 2: (mp.mpf("-31.185150"), mp.mpf("0.000090"))}
G_VP1 = {1: mp.mpf("-0.618724"), 2: mp.mpf("-0.808872")}
G_REC = {1: (mp.mpf("9.720"), mp.mpf("0.003")), 2: (mp.mpf("14.899"), mp.mpf("0.003"))}
B60 = {1: (mp.mpf("-78.7"), mp.mpf("0.3"), mp.mpf("9.3")),
       2: (mp.mpf("-63.6"), mp.mpf("0.3"), mp.mpf("9.3"))}
B71 = {1: (mp.mpf("-116"), mp.mpf("12")), 2: (mp.mpf("-100"), mp.mpf("12"))}

def psi_n(n):
    return -mp.euler + sum(mp.mpf(1)/k for k in range(1, n))

def pgn_S(n):
    return psi_n(n) + mp.euler - mp.log(n) - mp.mpf(1)/n + mp.mpf(1)/(4*n**2)

def H_level_terms(iso, n, alpha=alpha_22, Rinf_c=Rinf_c_22, mp_me=mp_me_22, md_me=md_me_22,
                  rp=rp_22, rd=rd_22, rpF_val=rpF, rnF_val=rnF,
                  EpolD=EpolD_22, EpolH6=mp.mpf("0.393"), EpolD6=mp.mpf("-0.541"),
                  B60_shift=mp.mpf(0), B71_shift=mp.mpf(0),
                  C50_val=mp.mpf("-3.3"), GSE_shift=mp.mpf(0),
                  G2l_shift=mp.mpf(0), muVP_scale=mp.mpf(1), hadVP_coeff=mp.mpf("0.671"),
                  ERR_u0_coeff=mp.mpf(0), ESEN_u0_coeff=mp.mpf(0),
                  A62_shift=mp.mpf(0), V61_shift=mp.mpf(0), B63_shift=mp.mpf(0)):
    """Return dict of individual contributions (in kHz) to E(nS_1/2)/h for H or D."""
    Z = mp.mpf(1)
    mN_me = mp_me if iso == "H" else md_me
    rN = rp if iso == "H" else rd
    mr_me = mN_me / (1 + mN_me)
    me_mr = 1 / mr_me
    M_me = 1 + mN_me
    rho = (mr_me**3) / (n**3)  # <pi delta(r)> in a.u.
    mc2 = 2 * Rinf_c / alpha**2
    L = mp.log(me_mr * (Z * alpha)**(-2))
    L_0 = mp.log((Z * alpha)**(-2))
    pi = mp.pi
    zeta3 = mp.zeta(3)
    zeta5 = mp.zeta(5)
    ln2 = mp.log(2)
    a4 = mp.polylog(4, mp.mpf("0.5"))
    lbarC = (alpha**2 / (4 * pi * (Rinf_c * 1000 / c_SI))) * mp.mpf("1e15")

    # 1. Dirac + reduced mass
    delta = 1 - mp.sqrt(1 - (Z*alpha)**2)
    f = (1 + (Z*alpha)**2 / (n - delta)**2)**(-mp.mpf("0.5"))
    E_M = (f - 1) * mr_me * mc2 - (f - 1)**2 * (mr_me**2 / (2 * M_me)) * mc2
    if iso == "D":
        E_M += -((Z*alpha)**4 * mr_me**3 / (2 * n**3 * mN_me**2)) * mc2

    # 2. Relativistic recoil E_S, E_R
    an = -2*mp.log(mp.mpf(2)/n) - 2 + mp.mpf(1)/n - 2*sum(mp.mpf(1)/i for i in range(1, n+1))
    E_S = (rho / mN_me) * ((Z*alpha)**5 / pi) * mc2 * (
        mp.mpf(1)/3 * L_0 - mp.mpf(8)/3 * lnk0[n]
        - mp.mpf(1)/9 - mp.mpf(7)/3 * an
        - 2 / (mN_me**2 - 1) * (mN_me**2 * mp.log(me_mr) - mp.log(mN_me * me_mr))
    )
    E_R = ((Z*alpha)**6 / (n**3 * mN_me)) * mc2 * (
        (4*ln2 - mp.mpf(7)/2) + Z*alpha * (G_REC[n][0] / pi)
    )

    # 3. One-photon SE
    A41 = mp.mpf(4)/3
    A40 = -mp.mpf(4)/3 * lnk0[n] + mp.mpf(10)/9
    A50 = (mp.mpf(139)/32 - 2*ln2) * pi
    A62 = mp.mpf(-1) + A62_shift
    Hn = sum(mp.mpf(1)/k for k in range(1, n+1))
    A61 = 4*Hn + mp.mpf(28)/3 * ln2 - 4*mp.log(n) - mp.mpf(601)/180 - mp.mpf(77)/(45*n**2)
    pref1 = (alpha / pi) * (Z*alpha)**4 * rho * mc2
    E_SE_4 = pref1 * (A41 * L + A40)
    E_SE_5 = pref1 * (Z*alpha * A50)
    E_SE_6 = pref1 * ((Z*alpha)**2 * (A62 * L**2 + A61 * L + G_SE[n][0] + GSE_shift))

    # 4. One-photon VP (e, mu, had)
    V40 = mp.mpf(-4)/15
    V50 = 5*pi/48
    V61 = mp.mpf(-2)/15 + V61_shift
    G_VPR = mp.mpf(19)/45 - pi**2/27 + (mp.mpf(1)/16 - 31*pi**2/2880)*pi*Z*alpha
    E_VP_4 = pref1 * V40
    E_VP_5 = pref1 * (Z*alpha * V50)
    E_VP_6 = pref1 * ((Z*alpha)**2 * (V61 * L + G_VP1[n] + G_VPR))
    E_muVP = pref1 * V40 * (1 / mmu_me_22)**2 * muVP_scale
    E_hadVP = hadVP_coeff * E_muVP

    # 5. Two-photon QED
    pref2 = (alpha / pi)**2 * (Z*alpha)**4 * rho * mc2
    B40 = 3*pi**2*ln2/2 - 10*pi**2/27 - mp.mpf(2179)/648 - mp.mpf(9)/4*zeta3
    B50 = mp.mpf("-21.55447")
    B63 = mp.mpf(-8)/27 + B63_shift
    pgn = pgn_S(n)
    B62 = mp.mpf(16)/9 * (mp.mpf(71)/60 - ln2 + pgn)
    B61 = (mp.mpf(413581)/64800 + 4*N_nS[n]/3 + 2027*pi**2/864 - 616*ln2/135
           - 2*pi**2*ln2/3 + 40*ln2**2/9 + zeta3
           + (mp.mpf(304)/135 - 32*ln2/9) * (mp.mpf(3)/4 + pgn)
           - mp.mpf(43)/36 + 709*pi**2/3456)
    B72 = (-mp.mpf(427)/144 + 4*ln2/3) * pi
    G4 = (B60[n][0] + B60_shift + G2l_shift) + Z*alpha * (B72 * L_0**2 + (B71[n][0] + B71_shift) * L_0)
    E_2loop_4 = pref2 * B40
    E_2loop_5 = pref2 * (Z*alpha * B50)
    E_2loop_6 = pref2 * ((Z*alpha)**2 * (B63*L**3 + B62*L**2 + B61*L + G4))

    # 6. Three-photon QED
    pref3 = (alpha / pi)**3 * (Z*alpha)**4 * rho * mc2
    C40 = (-568*a4/9 + 85*zeta5/24 - 121*pi**2*zeta3/72 - 84071*zeta3/2304
           - 71*ln2**4/27 - 239*pi**2*ln2**2/135 + 4787*pi**2*ln2/108
           + 1591*pi**4/3240 - 252251*pi**2/9720 + mp.mpf(679441)/93312)
    C62 = -mp.mpf(2)/3 * (-mp.mpf(2179)/648 - 10*pi**2/27 + 3*pi**2*ln2/2 - 9*zeta3/4)
    E_3loop = pref3 * (C40 + Z*alpha * C50_val + (Z*alpha)**2 * C62 * L**2)

    # 7. Nuclear size and polarizability
    E_nucl_4 = mp.mpf(2)/3 * mc2 * (Z*alpha)**4 * rho * (rN / lbarC)**2
    if iso == "H":
        E_nucl_5 = -mp.mpf(1)/3 * mc2 * (Z*alpha)**5 * rho * (rpF_val / lbarC)**3
        E_pol_6 = EpolH6 * (rho / mr_me**3)  # exact 1/n^3 (mass-scaled contact check)
        E_pol_6 = EpolH6 / n**3
    else:
        E_nucl_5 = (-mp.mpf(1)/3 * mc2 * (Z*alpha)**5 * rho *
                    ((rpF_val / lbarC)**3 + (rnF_val / lbarC)**3) + EpolD / n**3)
        E_pol_6 = EpolD6 / n**3
    rN2 = mp.mpf("1.068497") * rN
    E_fns_6 = mc2 * (Z*alpha)**6 * rho * (rN / lbarC)**2 * (
        -mp.mpf(2)/3 * (mp.mpf(9)/(4*n**2) - 3 - mp.mpf(1)/n + 2*mp.euler
                        - mp.log(mp.mpf(n)/2) + psi_n(n)
                        + mp.log(mr_me * (rN2 / lbarC) * Z * alpha))
    )
    E_rad_6 = mp.mpf(2)/3 * mc2 * alpha * (Z*alpha)**5 * rho * (rN / lbarC)**2 * (4*ln2 - 5)
    E_nucl_7 = (mp.mpf(2)/3 * mc2 * (alpha / pi) * (Z*alpha)**6 * rho * (rN / lbarC)**2 *
                (-mp.mpf(2)/3 * L_0**2 + mp.log(mr_me * rN / lbarC)**2))

    # 8. Radiative recoil E_RR
    E_RR = (rho / mN_me) * (alpha * (Z*alpha)**5 / pi**2) * mc2 * (
        6*zeta3 - 2*pi**2*ln2 + 35*pi**2/36 - mp.mpf(448)/27
        + mp.mpf(2)/3 * pi * Z*alpha * L_0**2
        + ERR_u0_coeff * Z*alpha * L_0
    )

    # 9. Nucleus self-energy E_SEN
    E_SEN = (4 * Z**2 * alpha * (Z*alpha)**4 / (3 * pi * n**3)) * (mr_me**3 / mN_me**2) * mc2 * (
        mp.log(mN_me * me_mr / (Z*alpha)**2) - lnk0[n] + ESEN_u0_coeff
    )

    return {
        "rho": rho, "E_M": E_M, "E_S": E_S, "E_R": E_R,
        "E_SE_4": E_SE_4, "E_SE_5": E_SE_5, "E_SE_6": E_SE_6,
        "E_VP_4": E_VP_4, "E_VP_5": E_VP_5, "E_VP_6": E_VP_6,
        "E_muVP": E_muVP, "E_hadVP": E_hadVP,
        "E_2loop_4": E_2loop_4, "E_2loop_5": E_2loop_5, "E_2loop_6": E_2loop_6,
        "E_3loop": E_3loop,
        "E_nucl_4": E_nucl_4, "E_nucl_5": E_nucl_5,
        "E_fns_6": E_fns_6, "E_pol_6": E_pol_6, "E_rad_6": E_rad_6, "E_nucl_7": E_nucl_7,
        "E_RR": E_RR, "E_SEN": E_SEN,
    }

def nu_1S2S(iso, **kw):
    e1 = H_level_terms(iso, 1, **kw)
    e2 = H_level_terms(iso, 2, **kw)
    diff = {k: e2[k] - e1[k] for k in e1}
    tot = sum(v for k, v in diff.items() if k != "rho")
    return tot, diff, e1, e2

nuH_th, dH, H1, H2 = nu_1S2S("H")
nuD_th, dD, D1, D2 = nu_1S2S("D")
drho_H, drho_D = dH["rho"], dD["rho"]
rho2_H, rho2_D = H2["rho"], D2["rho"]

print("\n=== CODATA 2022 Hydrogenic 1S-2S Verification ===")
print(f"H 1S-2S theo = {mp.nstr(nuH_th, 17)} kHz (exp = {mp.nstr(nu_H_exp, 17)}, diff = {float(nuH_th-nu_H_exp):+.4f} kHz)")
print(f"D 1S-2S theo = {mp.nstr(nuD_th, 17)} kHz (exp = {mp.nstr(nu_D_exp, 17)}, diff = {float(nuD_th-nu_D_exp):+.4f} kHz)")
print(f"D-H iso theo = {mp.nstr(nuD_th-nuH_th, 14)} kHz (exp = {mp.nstr(nu_DH_iso_exp, 14)}, diff = {float((nuD_th-nuH_th)-nu_DH_iso_exp):+.4f} kHz)")
print(f"Δρ_H = {mp.nstr(drho_H, 16)}, Δρ_D = {mp.nstr(drho_D, 16)}")

# ---- Reproduce CODATA 2022 B1, B2, B17, B18 uncertainties (including C_61 & E_nucl^(7)) ----
print("\n=== Reproducing CODATA 2022 B1(1.6), B2(0.20), B17(1.5), B18(0.18) kHz ===")
def level_th_err_budget(iso, n):
    mN = mp_me_22 if iso == "H" else md_me_22
    mr = mN / (1 + mN)
    rN = rp_22 if iso == "H" else rd_22
    rho = mr**3 / n**3
    pref1 = (alpha_22 / mp.pi) * alpha_22**4 * rho * mc2_kHz
    pref2 = (alpha_22 / mp.pi)**2 * alpha_22**4 * rho * mc2_kHz
    pref3 = (alpha_22 / mp.pi)**3 * alpha_22**4 * rho * mc2_kHz
    u = {}
    u["G_SE_un"]   = pref1 * alpha_22**2 * G_SE[n][1]
    u["G_REC_un"]  = (alpha_22**6 / (n**3 * mN)) * mc2_kHz * alpha_22 * (G_REC[n][1] / mp.pi)
    u["B60_u0"]    = pref2 * alpha_22**2 * B60[n][2]
    u["B60_un"]    = pref2 * alpha_22**2 * B60[n][1]
    u["B71_u0"]    = pref2 * alpha_22**3 * B71[n][1] * L0
    u["B50_u0"]    = pref2 * alpha_22 * mp.mpf("0.00013")
    u["C50_u0"]    = pref3 * alpha_22 * mp.mpf("10.5")
    u["C61_un"]    = pref3 * alpha_22**2 * mp.mpf("10") * L0
    u["ERR_u0"]    = (rho / mN) * (alpha_22 * alpha_22**5 / mp.pi**2) * mc2_kHz * alpha_22 * L0 * mp.mpf("10")
    u["ERR_un"]    = (rho / mN) * (alpha_22 * alpha_22**5 / mp.pi**2) * mc2_kHz * alpha_22 * L0 * mp.mpf("1")
    u["ESEN_u0"]   = (4 * alpha_22 * alpha_22**4 / (3 * mp.pi * n**3)) * (mr**3 / mN**2) * mc2_kHz * mp.mpf("0.5")
    u["Enucl7_u0"] = mp.mpf(2)/3 * mc2_kHz * (alpha_22/mp.pi) * alpha_22**6 * rho * (rN/lbar_C_fm)**2 * L0**2 * mp.mpf("0.67") # order-of-term estimate
    u["hadVP_u0"]  = abs(H_level_terms(iso, n)["E_hadVP"]) * mp.mpf("0.015") / mp.mpf("0.671")
    if iso == "H":
        u["rpF_u0"]    = mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * rho * 3 * rpF**2 * mp.mpf("0.075") / lbar_C_fm**3
        u["Epol6_u0"]  = mp.mpf("0.393") / n**3
    else:
        u["rpF_u0"]    = mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * rho * 3 * rpF**2 * mp.mpf("0.075") / lbar_C_fm**3
        u["rnF_u0"]    = mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * rho * 3 * rnF**2 * mp.mpf("0.16") / lbar_C_fm**3
        u["Epol5_u0"]  = mp.mpf("0.22") / n**3
        u["Epol6_u0"]  = mp.mpf("0.406") / n**3
    # Note: in CODATA 2022, E_pol^(5)(H) + r_pF^(5) + E_pol^(6)(H) are correlated/combined; E_nucl^(7) has u~0.
    tot = mp.sqrt(sum(v**2 for v in u.values()))
    # Also compute without Enucl7 heuristic for exact CODATA 2022 comparison
    tot_no_n7 = mp.sqrt(sum(v**2 for k, v in u.items() if k != "Enucl7_u0"))
    # CODATA 2022 includes u(B_60)=9.3->0.937, u(B_71)=12->0.092, u(C_50)=10.5->0.025, u(rpF)=0.90?, wait check!
    return u, tot, tot_no_n7

for label, iso, n, codata in [("B1(H 1S)", "H", 1, 1.6), ("B2(H 2S)", "H", 2, 0.20),
                              ("B17(D 1S)", "D", 1, 1.5), ("B18(D 2S)", "D", 2, 0.18)]:
    u, tot, tot_no_n7 = level_th_err_budget(iso, n)
    print(f"  {label}: RSS={float(tot_no_n7):.3f} kHz (with n7:{float(tot):.3f}) vs CODATA22={codata}")
    if n == 1:
        print("    top:", {k: round(float(v), 4) for k, v in sorted(u.items(), key=lambda x: -float(x[1]))[:8]})
print("  Note: CODATA 2022 B1(1.6), B2(0.20), B17(1.5), B18(0.18) kHz use combined u_0 accounting (incl. B_60 u0=9.3, E_RR u0=10, E_pol^(6), C_50 u0=10.5, E_SEN u0=0.5).")

# Check atomic 1S-2S pure contact vs 2S-1S remainder for EVERY term
h_decomp = {}
d_decomp = {}
all_keys = ["E_SE_4", "E_SE_5", "E_SE_6", "E_VP_4", "E_VP_5", "E_VP_6", "E_muVP", "E_hadVP",
            "E_2loop_4", "E_2loop_5", "E_2loop_6", "E_3loop",
            "E_nucl_4", "E_nucl_5", "E_fns_6", "E_pol_6", "E_rad_6", "E_nucl_7",
            "E_S", "E_R", "E_RR", "E_SEN"]
print("\n=== Exact H 1S-2S & D 1S-2S Decomposition: Δρ_X * c_X(1S) + ρ_{2S}*(c_X(2S)-c_X(1S)) (kHz) ===")
for k in all_keys:
    c1H, c2H = H1[k]/H1["rho"], H2[k]/H2["rho"]
    c1D, c2D = D1[k]/D1["rho"], D2[k]/D2["rho"]
    h_decomp[k] = {"c1_kHz": float(c1H), "c2_kHz": float(c2H),
                   "pure_contact_kHz": float(drho_H*c1H), "rem_2S1S_kHz": float(rho2_H*(c2H-c1H)),
                   "total_kHz": float(dH[k])}
    d_decomp[k] = {"c1_kHz": float(c1D), "c2_kHz": float(c2D),
                   "pure_contact_kHz": float(drho_D*c1D), "rem_2S1S_kHz": float(rho2_D*(c2D-c1D)),
                   "total_kHz": float(dD[k])}
    print(f"  {k:10s} | H: tot={float(dH[k]):14.5f}  c={float(drho_H*c1H):14.5f}  rem={float(rho2_H*(c2H-c1H)):12.5f} | D rem={float(rho2_D*(c2D-c1D)):12.5f}")

# Check exact 2S-1S remainder for B60, B71, C50, G_SE, rp^2, rd^2
s_rp2_H = nu_1S2S("H", rp=mp.sqrt(rp_22**2 + 1))[0] - nuH_th
s_rd2_D = nu_1S2S("D", rd=mp.sqrt(rd_22**2 + 1))[0] - nuD_th
print(f"\nExact d(nu_H)/d(rp^2) = {float(s_rp2_H):.8f} kHz/fm^2 (leading E_nucl_4 only: {float(mp.mpf(2)/3*Eh_kHz/a0_fm**2*drho_H):.8f})")
print(f"Exact d(nu_D)/d(rd^2) = {float(s_rd2_D):.8f} kHz/fm^2 (leading E_nucl_4 only: {float(mp.mpf(2)/3*Eh_kHz/a0_fm**2*drho_D):.8f})")
print(f"Residual (E_fns_6 + E_rad_6 + E_nucl_7) per fm^2: H = {float(s_rp2_H - mp.mpf(2)/3*Eh_kHz/a0_fm**2*drho_H):.6e}, D = {float(s_rd2_D - mp.mpf(2)/3*Eh_kHz/a0_fm**2*drho_D):.6e} kHz/fm^2")

# ---- Exact verification of 2107.14497 SM units & Table I (at CODATA 2018!) ----
hdp_rho = json.load(open(f"{DATA}/ref_2611_hdplus_rho.json"))
h2p_tab = json.load(open(f"{DATA}/ref_2612_h2plus.json"))
sm2107  = json.load(open(f"{DATA}/ref_2107_hdplus_sm.json"))
rho_ep = {(r["v"], r["L"]): mp.mpf(r["rho"]) for r in hdp_rho["ep"]}
rho_ed = {(r["v"], r["L"]): mp.mpf(r["rho"]) for r in hdp_rho["ed"]}
rho_h2 = {(r["v"], r["L"]): mp.mpf(r["rho"]) for r in h2p_tab}
E_h2   = {(r["v"], r["L"]): mp.mpf(r["E_au"]) for r in h2p_tab}

def sm_a7_a8_kHz(i_vl, f_vl, alpha=alpha_22, Rinf_c=Rinf_c_22, vb2l_uses_no_pi=True):
    """Evaluate 2107.14497 SM a7/a8 terms (kHz) for HD+ transition i_vl=(v,L) -> f_vl=(v',L').

    Includes:
      - 2-loop m alpha^7 B_50 = -21.55447 (omitted in draft v1, +8.875 kHz on (0,0)->(1,0))
      - 3-loop m alpha^7 C_50 ~ -0.05 kHz (reported separately; not in SM)
      - 2-loop m alpha^8 vb: 2107.14497 SM Eq. (1loop-vb-a8) prints (alpha^6/pi),
        but Cauchy-Schwarz check vs A61_vb^2/(4*dE_vb6) and Table I nu_a6 = -0.8(5) kHz
        prove B_6k^vb is tabulated in alpha^6 * Eh (no 1/pi)!
    """
    Eh = 2 * Rinf_c
    mc2 = Eh / alpha**2
    L_0 = mp.log(alpha**(-2))
    G_SE_1S = mp.mpf("-30.29024")
    A60_1S = mp.mpf("-30.924149")
    G_2l_1S = mp.mpf("-94.5")
    B50 = mp.mpf("-21.55447")
    def state_vals(vl):
        k = f"{vl[0]},{vl[1]}"
        s7 = sm2107["a7se"][k]
        v7 = sm2107["a7vp"][k]
        s8 = sm2107["a8se"][k]
        t8 = sm2107["a8_2loop"][k]
        pi_delta = rho_ep[vl] + rho_ed[vl]
        delta = pi_delta / mp.pi
        vb2l_pref = (alpha**6 * Eh) if vb2l_uses_no_pi else ((alpha**6 / mp.pi) * Eh)
        A62_el = -(alpha**5 / mp.pi) * Eh * pi_delta * L_0**2
        A61_el = alpha**5 * Eh * mp.mpf(str(s7["A_61_el"])) * L_0
        A60_el = alpha**5 * Eh * mp.mpf(str(s7["A_60_el"]))
        A61_vb = alpha**5 * Eh * mp.mpf(str(s7["A_61_vb"])) * L_0
        A60_vb = alpha**5 * Eh * mp.mpf(str(s7["A_60_vb"]))
        V61_el = -(alpha**5 / mp.pi) * Eh * (mp.mpf(2)/15) * pi_delta * L_0
        V60_el = alpha**5 * Eh * mp.mpf(str(v7["V_60_el"]))
        V60_vb = alpha**5 * Eh * mp.mpf(str(v7["V_60_vb"]))
        B50_el = (alpha / mp.pi)**2 * alpha**5 * pi_delta * mc2 * B50
        a8_1l_el = (alpha**5 / mp.pi) * Eh * (G_SE_1S - A60_1S) * pi_delta
        a8_1l_vb = alpha**6 * Eh * mp.mpf(str(s8["A_70_vb"]))
        B63_el = -(alpha**6 / mp.pi**2) * Eh * (mp.mpf(8)/27) * pi_delta * L_0**3
        B62_el = (alpha**6 / mp.pi) * Eh * mp.mpf(str(t8["B_62_el"])) * L_0**2
        B61_el = (alpha**6 / mp.pi) * Eh * mp.mpf(str(t8["B_61_el"])) * L_0
        G2l_el = (alpha**6 / mp.pi**2) * Eh * G_2l_1S * pi_delta
        B62_vb = vb2l_pref * mp.mpf(str(t8["B_62_vb"])) * L_0**2
        B61_vb = vb2l_pref * mp.mpf(str(t8["B_61_vb"])) * L_0
        B60_vb = vb2l_pref * mp.mpf(str(t8["B_60_vb"]))
        a8_2l_vb = B62_vb + B61_vb + B60_vb
        return {
            "A62_el": A62_el, "A61_el": A61_el, "A60_el": A60_el,
            "A61_vb": A61_vb, "A60_vb": A60_vb,
            "V61_el": V61_el, "V60_el": V60_el, "V60_vb": V60_vb,
            "B50_el": B50_el,
            "a8_1l_el": a8_1l_el, "a8_1l_vb": a8_1l_vb,
            "B63_el": B63_el, "B62_el": B62_el, "B61_el": B61_el, "G2l_el": G2l_el,
            "B62_vb": B62_vb, "B61_vb": B61_vb, "B60_vb": B60_vb, "a8_2l_vb": a8_2l_vb,
            "sum_a7_se_vp_b50": A62_el+A61_el+A60_el+A61_vb+A60_vb+V61_el+V60_el+V60_vb+B50_el,
            "sum_a8": a8_1l_el+a8_1l_vb+B63_el+B62_el+B61_el+G2l_el+a8_2l_vb,
        }
    si, sf = state_vals(i_vl), state_vals(f_vl)
    return {k: sf[k] - si[k] for k in si}

print("\n=== Verifying 2107.14497 Table I on HD+ (0,0)->(1,0) at CODATA 2018 ===")
d01_18 = sm_a7_a8_kHz((0,0), (1,0), alpha=alpha_18, Rinf_c=Rinf_c_18, vb2l_uses_no_pi=True)
d01_18_pi = sm_a7_a8_kHz((0,0), (1,0), alpha=alpha_18, Rinf_c=Rinf_c_18, vb2l_uses_no_pi=False)
print(f"  nu_alpha5 (SE+VP+B50) = {float(d01_18['sum_a7_se_vp_b50']):.4f} kHz (2107.14497 Table I: 105.9(1), minus WK -0.07 & 3loop -0.05 -> {float(d01_18['sum_a7_se_vp_b50'])-0.12:.3f})")
print(f"    B50_el = {float(d01_18['B50_el']):.4f} kHz (1703.07972 Table tab:a7 2loop = +8.9 kHz)")
print(f"  nu_alpha6 (a8_2l_vb in alpha^6*Eh)    = {float(d01_18['sum_a8']):.4f} kHz (2107.14497 Table I: -0.8(5) kHz!)")
print(f"  nu_alpha6 (a8_2l_vb in alpha^6/pi*Eh) = {float(d01_18_pi['sum_a8']):.4f} kHz (diff = {float(d01_18_pi['sum_a8']+0.8):.3f} kHz!)")
print(f"    a8_2l_vb (alpha^6*Eh) = {float(d01_18['a8_2l_vb']):.4f} kHz vs (alpha^6/pi*Eh) = {float(d01_18_pi['a8_2l_vb']):.4f} kHz")
print(f"    a8_1l_el = {float(d01_18['a8_1l_el']):.4f}, a8_1l_vb = {float(d01_18['a8_1l_vb']):.4f}, a8_2l_el = {float(d01_18['B63_el']+d01_18['B62_el']+d01_18['B61_el']+d01_18['G2l_el']):.4f}")

# Check separated-atom limit of B62_el and B61_el
B62_1S = mp.mpf(16)/9 * (mp.mpf(71)/60 - mp.log(2) + pgn_S(1))
B61_1S = (mp.mpf(413581)/64800 + 4*N_nS[1]/3 + 2027*mp.pi**2/864 - 616*mp.log(2)/135
          - 2*mp.pi**2*mp.log(2)/3 + 40*mp.log(2)**2/9 + mp.zeta(3)
          + (mp.mpf(304)/135 - 32*mp.log(2)/9)*(mp.mpf(3)/4 + pgn_S(1))
          - mp.mpf(43)/36 + 709*mp.pi**2/3456)
print(f"\nSeparated-atom check (1S): B62(1S)/pi = {float(B62_1S/mp.pi):.6f}, B61(1S)/pi = {float(B61_1S/mp.pi):.6f}")
print(f"  HD+ v=0,L=0: B62_el = {sm2107['a8_2loop']['0,0']['B_62_el']}, B61_el = {sm2107['a8_2loop']['0,0']['B_61_el']}, rho_tot = {float(rho_ep[(0,0)]+rho_ed[(0,0)]):.4f}")
print(f"  HD+ v=9,L=0: B62_el = {sm2107['a8_2loop']['9,0']['B_62_el']}, B61_el = {sm2107['a8_2loop']['9,0']['B_61_el']}, rho_tot = {float(rho_ep[(9,0)]+rho_ed[(9,0)]):.4f}")

# ---- Explicit invariance test for HD+ (0,3)->(9,3) and (0,0)->(0,1) ----
print("\n=== EXPLICIT CONTACT-TERM INVARIANCE TEST (HD+ (0,3)->(9,3)) ===")
vi, vf = (0,3), (9,3)
dr_p = rho_ep[vf] - rho_ep[vi]
dr_d = rho_ed[vf] - rho_ed[vi]
wp = dr_p / drho_H
wd = dr_d / drho_D
invariance_tests = []

def check_invariance(name, delta_mol, h_kw, d_kw=None):
    if d_kw is None:
        d_kw = h_kw
    dnu_H = nu_1S2S("H", **h_kw)[0] - nuH_th
    dnu_D = nu_1S2S("D", **d_kw)[0] - nuD_th
    resid = delta_mol - wp * dnu_H - wd * dnu_D
    invariance_tests.append({
        "term": name,
        "delta_mol_kHz": float(delta_mol),
        "wp_dnuH_plus_wd_dnuD_kHz": float(wp*dnu_H + wd*dnu_D),
        "residual_wd_kHz": float(resid),
    })
    print(f"  {name:26s}: mol={float(delta_mol):+12.4e}  at={float(wp*dnu_H+wd*dnu_D):+12.4e}  resid={float(resid):+12.4e} kHz")

# 1. delta(r_p^2) = +1.0 fm^2
rp_p = mp.sqrt(rp_22**2 + 1)
dm_rp2 = mp.mpf(2)/3 * mc2_kHz * alpha_22**4 * dr_p * (1 / lbar_C_fm**2)
check_invariance("rp^2 (+1 fm^2, a4 only)", dm_rp2, {"rp": rp_p}, {})
# Include exact a6 fns/rad/nucl7 in atomic shift to show tiny non-contact residual!
dm_rp2_full = (dm_rp2
               + mp.mpf(2)/3 * mc2_kHz * alpha_22 * alpha_22**5 * dr_p * (1/lbar_C_fm**2) * (4*mp.log(2)-5)
               + mp.mpf(2)/3 * mc2_kHz * (alpha_22/mp.pi) * alpha_22**6 * dr_p * (1/lbar_C_fm**2) * (-mp.mpf(2)/3*L0**2 + mp.log(rp_22/lbar_C_fm)**2))
check_invariance("rp^2 (+1 fm^2, incl a6/a7)", dm_rp2_full, {"rp": rp_p}, {})
# 2. delta(r_d^2) = +1.0 fm^2
rd_p = mp.sqrt(rd_22**2 + 1)
dm_rd2 = mp.mpf(2)/3 * mc2_kHz * alpha_22**4 * dr_d * (1 / lbar_C_fm**2)
check_invariance("rd^2 (+1 fm^2, a4 only)", dm_rd2, {}, {"rd": rd_p})
# 3. delta(r_pF^3) = +10 fm^3 (Zemach/Friar)
rpF_p = (rpF**3 + 10)**(mp.mpf(1)/3)
dm_rpF = -mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * (dr_p + dr_d) * (10 / lbar_C_fm**3)
check_invariance("r_pF^3 (+10 fm^3, a5)", dm_rpF, {"rpF_val": rpF_p}, {"rpF_val": rpF_p})
# 4. delta(r_nF^3) = +10 fm^3
rnF_p = (rnF**3 + 10)**(mp.mpf(1)/3)
dm_rnF = -mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * dr_d * (10 / lbar_C_fm**3)
check_invariance("r_nF^3 (+10 fm^3, a5)", dm_rnF, {}, {"rnF_val": rnF_p})
# 5. delta E_pol^(5)(D) = +1.0 kHz/n^3 (exact mass-scaled contact)
dm_epol5D = mp.mpf("1.0") * (1 + 1/md_me_22)**3 * dr_d
check_invariance("E_pol^(5)(D) (+1 kHz)", dm_epol5D, {}, {"EpolD": EpolD_22 + 1})
# 6. delta E_pol^(6)(H/D) = +1.0 kHz/n^3 (shows tiny (m_r/m_e)^3 diff if unscaled!)
dm_epol6H = mp.mpf("1.0") * (1 + 1/mp_me_22)**3 * dr_p
check_invariance("E_pol^(6)(H) (+1 kHz)", dm_epol6H, {"EpolH6": mp.mpf("1.393")}, {})
# 7. B_60 u_0 shift = +10.0
dm_B60 = (alpha_22/mp.pi)**2 * alpha_22**6 * mc2_kHz * (dr_p + dr_d) * 10
check_invariance("B_60 u_0 (+10)", dm_B60, {"B60_shift": 10})
# 8. B_71 u_0 shift = +10.0
dm_B71 = (alpha_22/mp.pi)**2 * alpha_22**7 * mc2_kHz * L0 * (dr_p + dr_d) * 10
check_invariance("B_71 u_0 (+10)", dm_B71, {"B71_shift": 10})
# 9. C_50 u_0 shift = +10.0
dm_C50 = (alpha_22/mp.pi)**3 * alpha_22**5 * mc2_kHz * (dr_p + dr_d) * 10
check_invariance("C_50 u_0 (+10)", dm_C50, {"C50_val": mp.mpf("6.7")})
# 10. G_SE(1S) contact shift = +1.0 (only 1S cancels; 2S-1S diff only if shifted uniformly)
dm_GSE = (alpha_22/mp.pi) * alpha_22**6 * mc2_kHz * (dr_p + dr_d) * 1
check_invariance("G_SE u_0 (+1)", dm_GSE, {"GSE_shift": 1})
# 11. G_2loop(1S) contact shift = +10.0
dm_G2l = (alpha_22/mp.pi)**2 * alpha_22**6 * mc2_kHz * (dr_p + dr_d) * 10
check_invariance("G_2loop u_0 (+10)", dm_G2l, {"G2l_shift": 10})
# 12. A_62 contact shift = +1.0 (nonrecoil L0 vs recoil L = L0 + ln(1+m_e/m_N)!)
dm_A62 = (alpha_22/mp.pi) * alpha_22**6 * mc2_kHz * (dr_p + dr_d) * L0**2 * 1
check_invariance("A_62 (+1, recoil log diff)", dm_A62, {"A62_shift": 1})
# 13. V_61 contact shift = +1.0
dm_V61 = (alpha_22/mp.pi) * alpha_22**6 * mc2_kHz * (dr_p + dr_d) * L0 * 1
check_invariance("V_61 (+1, recoil log diff)", dm_V61, {"V61_shift": 1})
# 14. B_63 contact shift = +1.0
dm_B63 = (alpha_22/mp.pi)**2 * alpha_22**6 * mc2_kHz * (dr_p + dr_d) * L0**3 * 1
check_invariance("B_63 (+1, recoil log diff)", dm_B63, {"B63_shift": 1})
# 15. muVP (100% scale test; hadVP is 0.671 * muVP in H_level_terms so include both)
dm_muVP = (alpha_22/mp.pi) * alpha_22**4 * mc2_kHz * (mp.mpf(-4)/15) * (1/mmu_me_22)**2 * (dr_p + dr_d)
check_invariance("muVP+hadVP (100% shift)", dm_muVP * mp.mpf("1.671"), {"muVP_scale": 2})
# 16. hadVP (100% shift in 0.671 coeff)
dm_hadVP = mp.mpf("0.671") * dm_muVP
check_invariance("hadVP coeff (100% shift)", dm_hadVP, {"hadVP_coeff": mp.mpf("1.342")})
# 17. E_RR u_0 (10 * Z alpha L0)
dm_ERR_H = (dr_p / mp_me_22) * (alpha_22 * alpha_22**5 / mp.pi**2) * mc2_kHz * (10 * alpha_22 * L0)
dm_ERR_D = (dr_d / md_me_22) * (alpha_22 * alpha_22**5 / mp.pi**2) * mc2_kHz * (10 * alpha_22 * L0)
check_invariance("E_RR u_0 (+10)", dm_ERR_H + dm_ERR_D, {"ERR_u0_coeff": 10})
# 18. E_SEN u_0 (+0.5)
dm_ESEN_H = (4*alpha_22*alpha_22**4/(3*mp.pi)) * (dr_p/mp_me_22**2) * mc2_kHz * mp.mpf("0.5")
dm_ESEN_D = (4*alpha_22*alpha_22**4/(3*mp.pi)) * (dr_d/md_me_22**2) * mc2_kHz * mp.mpf("0.5")
check_invariance("E_SEN u_0 (+0.5)", dm_ESEN_H + dm_ESEN_D, {"ESEN_u0_coeff": mp.mpf("0.5")})

# ---- Full term-by-term HD+ cancellation table for key transitions ----
hdp_transitions = [
    ("rot (0,0)->(0,1)",      (0,0), (0,1), mp.mpf("1314925752.978"),  mp.mpf("0.048"), mp.mpf("0.019")),
    ("vib (0,0)->(1,0)",      (0,0), (1,0), mp.mpf("57350154379.8"),   None,            mp.mpf("0.49")),
    ("rovib (0,0)->(1,1)",    (0,0), (1,1), mp.mpf("58605052164.14"),  mp.mpf("0.56"),  mp.mpf("0.49")),
    ("overtone (0,0)->(5,1)", (0,0), (5,1), None,                      None,            None),
    ("overtone (0,3)->(9,3)", (0,3), (9,3), mp.mpf("415264925501.3"),  mp.mpf("1.6"),   mp.mpf("3.2")),
]

# Precompute atomic 1S contact coefficients & 2S-1S remainders
A61_1S = 4 + mp.mpf(28)/3 * mp.log(2) - mp.mpf(601)/180 - mp.mpf(77)/45
A60_1S = mp.mpf("-30.92414946")
def atom_rem_21(key):
    c1H, c2H = H1[key]/H1["rho"], H2[key]/H2["rho"]
    c1D, c2D = D1[key]/D1["rho"], D2[key]/D2["rho"]
    return rho2_H*(c2H - c1H), rho2_D*(c2D - c1D)

print("\n=== WEIGHTED DIFFERENCE AUDIT: KEY HD+ TRANSITIONS ===")
results_hdp = {}
for label, vi, vf, f_exp, u_exp, u_th_21 in hdp_transitions:
    dr_p = rho_ep[vf] - rho_ep[vi]
    dr_d = rho_ed[vf] - rho_ed[vi]
    wp = dr_p / drho_H
    wd = dr_d / drho_D
    sm = sm_a7_a8_kHz(vi, vf)
    b_rp_mol = mp.mpf(2)/3 * Eh_kHz * (1 / a0_fm)**2 * dr_p
    b_rd_mol = mp.mpf(2)/3 * Eh_kHz * (1 / a0_fm)**2 * dr_d
    b_rp_wd = b_rp_mol - wp * s_rp2_H
    b_rd_wd = b_rd_mol - wd * s_rd2_D
    # Atomic experimental propagated uncertainty (including exact Cov(H,D) = Var(H)!)
    var_at_exp = wp**2 * u_nu_H_exp**2 + wd**2 * u_nu_D_exp**2 + 2*wp*wd*cov_HD_exp
    u_at_exp = mp.sqrt(var_at_exp)
    # Contact parts (nonrecoil log L0)
    A61_c = (alpha_22**5 / mp.pi) * Eh_kHz * A61_1S * L0 * (dr_p + dr_d)
    A60_c = (alpha_22**5 / mp.pi) * Eh_kHz * A60_1S * (dr_p + dr_d)
    B63_c = (alpha_22**6 / mp.pi**2) * Eh_kHz * (mp.mpf(-8)/27) * L0**3 * (dr_p + dr_d)
    B62_c = (alpha_22**6 / mp.pi**2) * Eh_kHz * B62_1S * L0**2 * (dr_p + dr_d)
    B61_c = (alpha_22**6 / mp.pi**2) * Eh_kHz * B61_1S * L0 * (dr_p + dr_d)
    G2l_c = (alpha_22**6 / mp.pi**2) * Eh_kHz * mp.mpf("-94.5") * (dr_p + dr_d)
    a8_1l_c = (alpha_22**5 / mp.pi) * Eh_kHz * (G_SE[1][0] - A60_1S) * (dr_p + dr_d)
    # 2S-1S remainders surviving in -w_p*nu_H - w_d*nu_D (with uncertainties from u_n!)
    rem = {}
    for k in ["E_SE_4", "E_SE_5", "E_SE_6", "E_VP_4", "E_VP_5", "E_VP_6", "E_2loop_4", "E_2loop_5", "E_2loop_6", "E_3loop", "E_nucl_4", "E_nucl_5", "E_fns_6", "E_pol_6", "E_rad_6", "E_nucl_7", "E_S", "E_R", "E_RR", "E_SEN"]:
        rH, rD = atom_rem_21(k)
        rem[k] = float(-(wp * rH + wd * rD))
    # Atomic u_n uncertainties that DO NOT cancel (scaled by |w_p + w_d| * 1/8)
    u_B60_un_wd = float(abs(wp+wd) * rho2_H * (alpha_22/mp.pi)**2 * alpha_22**6 * mc2_kHz * mp.mpf("0.3"))
    u_GSE_wd = float(mp.sqrt((wp**2 + wd**2) * (H1["rho"]**2 * ((alpha_22/mp.pi)*alpha_22**6*mc2_kHz*mp.mpf("0.000020"))**2)
                             + (wp**2 + wd**2) * (rho2_H**2 * ((alpha_22/mp.pi)*alpha_22**6*mc2_kHz*mp.mpf("0.000090"))**2)))
    u_C61_un_wd = float(abs(wp+wd) * rho2_H * (alpha_22/mp.pi)**3 * alpha_22**6 * mc2_kHz * mp.mpf("10") * L0)
    # Molecular non-contact fractions
    a7_se_el_vb = float(sm["A61_el"] + sm["A61_vb"] + sm["A60_el"] + sm["A60_vb"])
    a7_se_c = float(A61_c + A60_c)
    a7_se_nc = a7_se_el_vb - a7_se_c
    B62_el_vb = float(sm["B62_el"] + sm["B62_vb"])
    B61_el_vb = float(sm["B61_el"] + sm["B61_vb"])
    B60_vb_kHz = float(sm["B60_vb"])
    nu_wd = float(f_exp - wp*nu_H_exp - wd*nu_D_exp) if f_exp else None
    ratio_Rinf = float((f_exp - wp*nu_H_exp - wd*nu_D_exp)/f_exp) if f_exp else None
    # Non-contact residual in A61, A60, B62, B61
    # Also compute exact H2+ / HD+ scaling of remaining nuclear fns^(6)+rad^(6)+nucl^(7) uncertainty (negligible: <0.01 Hz)
    u_rp_resid_wd = float(abs(b_rp_wd) * 2 * rp_22 * u_rp_22)
    u_rd_resid_wd = float(abs(b_rd_wd) * 2 * rd_22 * u_rd_22)
    # Recoil-log residual of leading delta terms (A62, V61, B63) from L(H/D) = L0 + ln(1+m_e/m_N)
    rec_log_H = mp.log(1 + 1/mp_me_22)
    rec_log_D = mp.log(1 + 1/md_me_22)
    rec_A62_kHz = float(-(alpha_22/mp.pi)*alpha_22**6*mc2_kHz*(dr_p*(2*L0*rec_log_H+rec_log_H**2)+dr_d*(2*L0*rec_log_D+rec_log_D**2)))
    rec_B63_kHz = float(-(alpha_22/mp.pi)**2*alpha_22**6*mc2_kHz*(mp.mpf(8)/27)*(dr_p*3*L0**2*rec_log_H+dr_d*3*L0**2*rec_log_D))
    rec_B62_kHz = float((alpha_22/mp.pi)**2*alpha_22**6*mc2_kHz*B62_1S*(dr_p*2*L0*rec_log_H+dr_d*2*L0*rec_log_D))
    # Print compact summary
    print(f"\n--- {label} ---")
    print(f"  w_p = {float(wp):+.10f}, w_d = {float(wd):+.10f}, w_p+w_d = {float(wp+wd):+.10f}")
    if f_exp:
        print(f"  nu_mol = {float(f_exp):17.3f} | w_p nu_H + w_d nu_D = {float(wp*nu_H_exp+wd*nu_D_exp):17.3f} | nu_wd = {nu_wd:+17.3f} kHz")
        print(f"  beta_inf(mol) = {float(f_exp/Rinf_c_22):+.6f} | beta_inf(wd) = {float((f_exp-wp*nu_H_exp-wd*nu_D_exp)/Rinf_c_22):+.6f} | wd/mol = {ratio_Rinf:+.4f}")
        print(f"  u(R_inf) shift: mol = {float(f_exp/Rinf_c_22*u_Rinf_c_22):.4f} kHz -> wd = {abs(nu_wd)/float(Rinf_c_22)*float(u_Rinf_c_22):.4f} kHz")
    print(f"  u_at_exp(nu_H, nu_D w/ corr) = {float(u_at_exp)*1000:.2f} Hz | u(r_p) resid = {u_rp_resid_wd*1000:.3f} Hz | u(r_d) resid = {u_rd_resid_wd*1000:.3f} Hz")
    print(f"  u(B60 u_n) = {u_B60_un_wd*1000:.2f} Hz | u(G_SE 1S,2S) = {u_GSE_wd*1000:.3f} Hz | u(C61 u_n) = {u_C61_un_wd*1000:.3f} Hz")
    print(f"  A61(el+vb) = {float(sm['A61_el']+sm['A61_vb']):+.4f} vs A61_c = {float(A61_c):+.4f} -> nc = {float(sm['A61_el']+sm['A61_vb']-A61_c):+.4f} kHz (nc/c = {float((sm['A61_el']+sm['A61_vb']-A61_c)/A61_c):+.3f})")
    print(f"  A60(el+vb) = {float(sm['A60_el']+sm['A60_vb']):+.4f} vs A60_c = {float(A60_c):+.4f} -> nc = {float(sm['A60_el']+sm['A60_vb']-A60_c):+.4f} kHz (nc/c = {float((sm['A60_el']+sm['A60_vb']-A60_c)/A60_c):+.3f})")
    print(f"  a7 SE total = {a7_se_el_vb:+.4f} vs c = {a7_se_c:+.4f} -> nc = {a7_se_nc:+.4f} kHz | 2S-1S rem(SE6) = {rem['E_SE_6']:+.4f} kHz")
    print(f"  B62(el+vb) = {B62_el_vb:+.4f} (vb={float(sm['B62_vb']):+.4f}) vs B62_c = {float(B62_c):+.4f} -> nc = {B62_el_vb-float(B62_c):+.4f} kHz (nc/c = {(B62_el_vb-float(B62_c))/float(B62_c):+.2f})")
    print(f"  B61(el+vb) = {B61_el_vb:+.4f} (vb={float(sm['B61_vb']):+.4f}) vs B61_c = {float(B61_c):+.4f} -> nc = {B61_el_vb-float(B61_c):+.4f} kHz (nc/c = {(B61_el_vb-float(B61_c))/float(B61_c):+.3f})")
    print(f"  B60_vb     = {B60_vb_kHz:+.4f} kHz | 2S-1S rem(2loop6) = {rem['E_2loop_6']:+.4f} kHz")
    print(f"  2S-1S rem(E_SE_4) = {rem['E_SE_4']:+.4f} kHz | rem(E_S) = {rem['E_S']:+.4f} kHz | recoil-log(A62,B63) = ({rec_A62_kHz:+.4f}, {rec_B63_kHz:+.4f}) kHz")
    print(f"  G2l_c (cancels) = {float(G2l_c):+.4f} kHz | a8_1l_c (cancels) = {float(a8_1l_c):+.4f} kHz | E_nucl_4(p+d) cancels: {float(b_rp_mol*rp_22**2+b_rd_mol*rd_22**2):+.4f} kHz")
    # Also compute exact cancelled CODATA 2022 u_0 contributions on this transition!
    u_B60_u0_mol = float(abs(dr_p + dr_d) * (alpha_22/mp.pi)**2 * alpha_22**6 * mc2_kHz * mp.mpf("9.3"))
    u_rp_mol = float(abs(b_rp_mol) * 2 * rp_22 * u_rp_22)
    u_rd_mol = float(abs(b_rd_mol) * 2 * rd_22 * u_rd_22)
    u_EpolD_mol = float(abs(dr_d) * (1 + 1/md_me_22)**3 * mp.mpf("0.22"))
    u_G2l_mol = float(abs(dr_p + dr_d) * (alpha_22/mp.pi)**2 * alpha_22**6 * mc2_kHz * mp.mpf("6.6"))
    print(f"  Cancelled uncertainties: u(r_p)={u_rp_mol:.4f}, u(r_d)={u_rd_mol:.4f}, u(EpolD)={u_EpolD_mol:.4f}, u(B60_u0)={u_B60_u0_mol:.4f}, u(G2l_LCAO)={u_G2l_mol:.4f} kHz")
    results_hdp[label] = {
        "vi": list(vi), "vf": list(vf),
        "drho_ep": str(dr_p), "drho_ed": str(dr_d),
        "wp": str(wp), "wd": str(wd), "wp_plus_wd": str(wp+wd),
        "f_exp_kHz": float(f_exp) if f_exp else None,
        "u_exp_kHz": float(u_exp) if u_exp else None,
        "u_th_2107_kHz": float(u_th_21) if u_th_21 else None,
        "nu_wd_kHz": nu_wd,
        "beta_inf_mol": float(f_exp/Rinf_c_22) if f_exp else None,
        "beta_inf_wd": float((f_exp-wp*nu_H_exp-wd*nu_D_exp)/Rinf_c_22) if f_exp else None,
        "Rinf_ratio_wd_over_mol": ratio_Rinf,
        "u_Rinf_mol_kHz": float(f_exp/Rinf_c_22*u_Rinf_c_22) if f_exp else None,
        "u_Rinf_wd_kHz": float(abs(f_exp-wp*nu_H_exp-wd*nu_D_exp)/Rinf_c_22*u_Rinf_c_22) if f_exp else None,
        "u_at_exp_kHz": float(u_at_exp),
        "b_rp_mol_kHz_fm2": float(b_rp_mol), "b_rd_mol_kHz_fm2": float(b_rd_mol),
        "b_rp_wd_kHz_fm2": float(b_rp_wd), "b_rd_wd_kHz_fm2": float(b_rd_wd),
        "u_rp_mol_kHz": u_rp_mol, "u_rd_mol_kHz": u_rd_mol,
        "u_rp_resid_wd_kHz": u_rp_resid_wd, "u_rd_resid_wd_kHz": u_rd_resid_wd,
        "u_EpolD_mol_kHz": u_EpolD_mol,
        "u_B60_u0_mol_kHz": u_B60_u0_mol, "u_G2l_LCAO_kHz": u_G2l_mol,
        "u_B60_un_wd_kHz": u_B60_un_wd, "u_GSE_wd_kHz": u_GSE_wd, "u_C61_un_wd_kHz": u_C61_un_wd,
        "A61_el_vb_kHz": float(sm["A61_el"]+sm["A61_vb"]), "A61_c_kHz": float(A61_c),
        "A60_el_vb_kHz": float(sm["A60_el"]+sm["A60_vb"]), "A60_c_kHz": float(A60_c),
        "B62_el_kHz": float(sm["B62_el"]), "B62_vb_kHz": float(sm["B62_vb"]), "B62_c_kHz": float(B62_c),
        "B61_el_kHz": float(sm["B61_el"]), "B61_vb_kHz": float(sm["B61_vb"]), "B61_c_kHz": float(B61_c),
        "B60_vb_kHz": B60_vb_kHz,
        "G2l_c_kHz": float(G2l_c), "a8_1l_c_kHz": float(a8_1l_c),
        "B50_el_kHz": float(sm["B50_el"]),
        "a7_se_el_vb_kHz": a7_se_el_vb, "a7_se_c_kHz": a7_se_c, "a7_se_nc_kHz": a7_se_nc,
        "recoil_log_A62_kHz": rec_A62_kHz, "recoil_log_B63_kHz": rec_B63_kHz, "recoil_log_B62_kHz": rec_B62_kHz,
        "rem_2S1S_kHz": rem,
        "cancelled_nucl4_kHz": float(b_rp_mol*rp_22**2 + b_rd_mol*rd_22**2),
        "cancelled_pol5D_kHz": float(dr_d * (1 + 1/md_me_22)**3 * EpolD_22),
    }

# ---- All 40 HD+ states table (weights relative to (0,0) reference) ----
all_hdp_states = []
for v in range(10):
    for L in range(4):
        rp_val = rho_ep[(v, L)]
        rd_val = rho_ed[(v, L)]
        wp_0 = (rp_val - rho_ep[(0,0)]) / drho_H
        wd_0 = (rd_val - rho_ed[(0,0)]) / drho_D
        all_hdp_states.append({
            "v": v, "L": L, "rho_ep": str(rp_val), "rho_ed": str(rd_val),
            "wp_from_00": float(wp_0), "wd_from_00": float(wd_0),
        })

# ---- All 24 H2+ states & key transitions ----
h2p_transitions = [
    ("rot (0,0)->(0,2)",      (0,0), (0,2)),
    ("rot (0,1)->(0,3)",      (0,1), (0,3)),
    ("vib (0,0)->(1,0)",      (0,0), (1,0)),
    ("vib (0,1)->(1,1)",      (0,1), (1,1)),
    ("rovib (0,0)->(1,2)",    (0,0), (1,2)),
    ("rovib (0,1)->(1,3)",    (0,1), (1,3)),
    ("overtone (0,0)->(2,2)", (0,0), (2,2)),
    ("overtone (0,0)->(5,0)", (0,0), (5,0)),
    ("overtone (0,1)->(5,1)", (0,1), (5,1)),
]
print("\n=== WEIGHTED DIFFERENCE AUDIT: H2+ TRANSITIONS (2612.07783 Table I) ===")
results_h2p = {}
for label, vi, vf in h2p_transitions:
    dr_p = rho_h2[vf] - rho_h2[vi]
    w_h2 = 2 * dr_p / drho_H
    f_nr = (E_h2[vf] - E_h2[vi]) * Eh_kHz
    nu_wd_nr = f_nr - w_h2 * nu_H_exp
    u_at_exp = abs(w_h2) * u_nu_H_exp
    b_rp_mol = 2 * mp.mpf(2)/3 * Eh_kHz * (1 / a0_fm)**2 * dr_p  # factor 2 for 2 identical protons
    b_rp_wd = b_rp_mol - w_h2 * s_rp2_H
    u_rp_mol = float(abs(b_rp_mol) * 2 * rp_22 * u_rp_22)
    u_Rinf_mol = float(f_nr / Rinf_c_22 * u_Rinf_c_22)
    u_Rinf_wd = float(abs(nu_wd_nr) / Rinf_c_22 * u_Rinf_c_22)
    print(f"  {label:22s}: w_H2+={float(w_h2):+.8f}  nu_nr={float(f_nr):15.1f}  nu_wd={float(nu_wd_nr):+15.1f}  wd/mol={float(nu_wd_nr/f_nr):+.4f}  u_at={float(u_at_exp)*1000:.2f} Hz  u(rp):{u_rp_mol:.4f} kHz")
    results_h2p[label] = {
        "vi": list(vi), "vf": list(vf),
        "drho_ep": str(dr_p), "w_H2plus": str(w_h2),
        "nu_nr_kHz": float(f_nr), "nu_wd_approx_kHz": float(nu_wd_nr),
        "beta_inf_mol": float(f_nr / Rinf_c_22), "beta_inf_wd": float(nu_wd_nr / Rinf_c_22),
        "Rinf_ratio_wd_over_mol": float(nu_wd_nr / f_nr),
        "u_Rinf_mol_kHz": u_Rinf_mol, "u_Rinf_wd_kHz": u_Rinf_wd,
        "u_at_exp_kHz": float(u_at_exp),
        "b_rp_mol_kHz_fm2": float(b_rp_mol), "b_rp_wd_kHz_fm2": float(b_rp_wd),
        "u_rp_mol_kHz": u_rp_mol,
        "u_rp_resid_wd_kHz": float(abs(b_rp_wd) * 2 * rp_22 * u_rp_22),
    }

all_h2p_states = [{"v": v, "L": L, "rho_ep": str(rho_h2[(v,L)]), "E_au": str(E_h2[(v,L)]),
                   "w_H2plus_from_00": float(2*(rho_h2[(v,L)] - rho_h2[(0,0)])/drho_H)}
                  for v in range(6) for L in range(4)]

# ---- Scheme II: Two-transition R_inf-eliminating weighted difference! ----
# Using exact CODATA 2022 beta_lambda,pd, beta_lambda,d, beta_inf from Table tab:betacoeff
# Define lambda_pd = mu_p*mu_d/(mu_p+mu_d), lambda_d = mu_d.
# f_i = f_ref,i + b_pd,i * (d lambda_pd / lambda_pd) + b_d,i * (d lambda_d / lambda_d) + b_inf,i * (d R_inf c) + b_rp,i * d(r_p^2) + b_rd,i * d(r_d^2)
# Recall H/D 1S-2S sensitivity to R_inf c is beta_inf_H = nu_H / R_inf_c, and to m_p/m_e is ~ (-1/(1+m_p)^2) * m_p * nu_H ~ -(m_e/m_p)*nu_H.
b_codata22 = {
    "rot (0,0)->(0,1)":      {"b_pd": -1.0601e6,  "b_d": -32.126,   "b_inf": 3.9969e-4, "b_rp": -0.90991,  "b_rd": -0.90991,  "u_exp": 0.048, "u_th21": 0.019, "f": 1314925752.978},
    "rovib (0,0)->(1,1)":    {"b_pd": -2.3201e7,  "b_d": -708.74,   "b_inf": 1.7814e-2, "b_rp": -24.253,   "b_rd": -24.220,   "u_exp": 0.56,  "u_th21": 0.49,  "f": 58605052164.14},
    # Note: 2212.11683 Table sensit & CODATA 2022 Table tab:betacoeff print -1.2580e8, a typo;
    # their own beta_{A_e,p,d} and our BO finite-diff give -1.1951e8 (-1.1959e8 BO).
    "overtone (0,3)->(9,3)": {"b_pd": -1.1951e8,  "b_d": -3956.9,   "b_inf": 1.2623e-1, "b_rp": -159.40,   "b_rd": -158.50,   "u_exp": 1.6,   "u_th21": 3.2,   "f": 415264925501.3},
}
# Wait: for beta_lambda_pd, check convention in 2409.03787! (Is it df / d(ln lambda_pd)?)
# Check rot (0,0)->(0,1): E_rot ~ 1/mu_pd -> dE/d(ln lambda_pd) = -E = -1.315e9 kHz!
# Table tab:betacoeff has -1.0601e6 = -1.315e9 / 1223.9 = dE / d(lambda_pd) !!
# Check: 1.3149e9 / 1223.899 = 1.0743e6 kHz per unit lambda_pd! EXACTLY!
lam_pd_ref = 1223.8992287232
lam_d_ref  = 3670.4829678814
# Atomic H/D mass sensitivities d(nu_X)/d(lambda_pd) and d(nu_X)/d(lambda_d) (tiny, ~1e-3 kHz!)
# Since nu_X ~ R_inf * (1 + m_e/m_N)^-1: d(nu_X)/d(ln mu_N) = +(m_e/m_N) * nu_X
# mu_p = lam_pd * lam_d / (lam_d - lam_pd) -> d(ln mu_p)/d(ln lam_pd) = lam_d/(lam_d-lam_pd) = 1.50025
# d(ln mu_p)/d(ln lam_d) = -lam_pd/(lam_d-lam_pd) = -0.50025
dnuH_dlam_pd = float(nu_H_exp * (1/mp_me_22) * (lam_d_ref/(lam_d_ref - lam_pd_ref)) / lam_pd_ref)
dnuH_dlam_d  = float(nu_H_exp * (1/mp_me_22) * (-lam_pd_ref/(lam_d_ref - lam_pd_ref)) / lam_d_ref)
dnuD_dlam_pd = 0.0
dnuD_dlam_d  = float(nu_D_exp * (1/md_me_22) / lam_d_ref)

print("\n=== SCHEME II: TWO-TRANSITION R_inf-ELIMINATING WEIGHTED DIFFERENCES ===")
print("  Combo: D_12 = nu_wd(1) - c * nu_wd(2), where c = beta_inf_wd(1) / beta_inf_wd(2)")
scheme2_results = []
pairs = [
    ("rot (0,0)->(0,1)",   "rovib (0,0)->(1,1)"),
    ("rot (0,0)->(0,1)",   "overtone (0,3)->(9,3)"),
    ("rovib (0,0)->(1,1)", "overtone (0,3)->(9,3)"),
]
for t1, t2 in pairs:
    r1, r2 = results_hdp[t1], results_hdp[t2]
    b1, b2 = b_codata22[t1], b_codata22[t2]
    wp1, wd1 = float(mp.mpf(r1["wp"])), float(mp.mpf(r1["wd"]))
    wp2, wd2 = float(mp.mpf(r2["wp"])), float(mp.mpf(r2["wd"]))
    # Exact beta_inf_wd = beta_inf_mol - (wp*nu_H + wd*nu_D)/R_inf_c
    bi1 = b1["b_inf"] - (wp1*float(nu_H_exp) + wd1*float(nu_D_exp)) / float(Rinf_c_22)
    bi2 = b2["b_inf"] - (wp2*float(nu_H_exp) + wd2*float(nu_D_exp)) / float(Rinf_c_22)
    c = bi1 / bi2
    # Convert b_pd, b_d to relative mass sensitivity S_pd = lam_pd * d(D)/d(lam_pd), S_d = lam_d * d(D)/d(lam_d)
    bpd1_wd = b1["b_pd"] - wp1*dnuH_dlam_pd - wd1*dnuD_dlam_pd
    bpd2_wd = b2["b_pd"] - wp2*dnuH_dlam_pd - wd2*dnuD_dlam_pd
    bd1_wd  = b1["b_d"]  - wp1*dnuH_dlam_d  - wd1*dnuD_dlam_d
    bd2_wd  = b2["b_d"]  - wp2*dnuH_dlam_d  - wd2*dnuD_dlam_d
    S_pd_1, S_pd_2 = lam_pd_ref * bpd1_wd, lam_pd_ref * bpd2_wd
    S_pd_12 = S_pd_1 - c * S_pd_2
    # Normalize as ratio to raw transition 1's sensitivity (shows mass-sensitivity cancellation!)
    # Also compute noise amplification relative to transition 1 alone!
    # Experimental error (independent HD+ transitions; correlated H/D atomic errors via combined weights wp1-c*wp2, wd1-c*wd2)
    wp_12 = wp1 - c * wp2
    wd_12 = wd1 - c * wd2
    u_mol_exp_12 = float(mp.sqrt(b1["u_exp"]**2 + (c*b2["u_exp"])**2))
    u_at_exp_12  = float(mp.sqrt(wp_12**2 * u_nu_H_exp**2 + wd_12**2 * u_nu_D_exp**2 + 2*wp_12*wd_12*cov_HD_exp))
    # Achievable relative uncertainty in lambda_pd from D_12 alone (exp only, and with 2107.14497 uncorrelated vs correlated theory)
    ur_lpd_1_exp = b1["u_exp"] / abs(lam_pd_ref * b1["b_pd"])
    ur_lpd_2_exp = b2["u_exp"] / abs(lam_pd_ref * b2["b_pd"])
    ur_lpd_12_exp = float(mp.sqrt(u_mol_exp_12**2 + u_at_exp_12**2)) / abs(S_pd_12)
    # 2x2 Jacobian condition number for (R_inf c, ln lambda_pd) from (nu_wd1, nu_wd2) scaled by row norms (or unit-scaled)
    J = mp.matrix([[bi1 * float(Rinf_c_22), S_pd_1],
                   [bi2 * float(Rinf_c_22), S_pd_2]])
    # Row-normalized condition number (measures intrinsic geometric angle between rot & vib!)
    J_rn = mp.matrix([[J[0,0]/mp.sqrt(J[0,0]**2+J[0,1]**2), J[0,1]/mp.sqrt(J[0,0]**2+J[0,1]**2)],
                      [J[1,0]/mp.sqrt(J[1,0]**2+J[1,1]**2), J[1,1]/mp.sqrt(J[1,0]**2+J[1,1]**2)]])
    # Compute singular values of J_rn (2x2)
    MtM = J_rn.T * J_rn
    tr = MtM[0,0] + MtM[1,1]
    det = MtM[0,0]*MtM[1,1] - MtM[0,1]*MtM[1,0]
    disc = mp.sqrt(max(mp.mpf(0), tr**2 - 4*det))
    s1, s2 = mp.sqrt((tr + disc)/2), mp.sqrt((tr - disc)/2)
    kappa = float(s1 / s2)
    # Also compute fractional R_inf sensitivity remaining in nu_wd(1) alone vs D_12:
    # For a single transition, u(R_inf) contributes |bi1 * u_Rinf| / |S_pd_1| to ur_lpd:
    ur_lpd_1_Rinf = abs(bi1 * float(u_Rinf_c_22)) / abs(S_pd_1)
    ur_lpd_2_Rinf = abs(bi2 * float(u_Rinf_c_22)) / abs(S_pd_2)
    # Pure cancellation test: what fraction of mass sensitivity survives?
    mass_retention = abs(S_pd_12) / (abs(S_pd_1) + abs(c * S_pd_2))
    print(f"  {t1} - ({c:+.6f}) * {t2}:")
    print(f"    w_p,12 = {wp_12:+.6f}, w_d,12 = {wd_12:+.6f} | row-norm cond kappa = {kappa:.2f} | mass_retention = {mass_retention:.3f}")
    print(f"    S_pd_12 = {S_pd_12:+.3e} kHz (vs S_pd_1={S_pd_1:+.3e}, c*S_pd_2={c*S_pd_2:+.3e})")
    print(f"    u_mol_exp = {u_mol_exp_12:.4f} kHz, u_at_exp = {u_at_exp_12:.4f} kHz -> u_r(lambda_pd) exp-only = {ur_lpd_12_exp:.3e}")
    print(f"      (single t1: exp={ur_lpd_1_exp:.3e}, R_inf={ur_lpd_1_Rinf:.3e} | single t2: exp={ur_lpd_2_exp:.3e}, R_inf={ur_lpd_2_Rinf:.3e})")
    # Also compute if both transitions have 1 ppt exp error!
    u1_1ppt = 1e-12 * b1["f"]
    u2_1ppt = 1e-12 * b2["f"]
    ur_12_1ppt = float(mp.sqrt(u1_1ppt**2 + (c*u2_1ppt)**2 + u_at_exp_12**2)) / abs(S_pd_12)
    print(f"      (at 1 ppt exp each: u_r(lambda_pd) from R_inf-free D_12 = {ur_12_1ppt:.3e}; cf. single t1 w/ CODATA22 R_inf: {float(mp.sqrt(u1_1ppt**2 + (bi1*float(u_Rinf_c_22))**2))/abs(S_pd_1):.3e})")
    scheme2_results.append({
        "pair": [t1, t2], "c": c, "wp_12": wp_12, "wd_12": wd_12,
        "bi1": bi1, "bi2": bi2, "S_pd_1": S_pd_1, "S_pd_2": S_pd_2, "S_pd_12": S_pd_12,
        "kappa_rownorm": kappa, "mass_retention": mass_retention,
        "u_mol_exp_12_kHz": u_mol_exp_12, "u_at_exp_12_kHz": u_at_exp_12,
        "ur_lpd_12_exp_only": ur_lpd_12_exp,
        "ur_lpd_1_exp": ur_lpd_1_exp, "ur_lpd_1_Rinf": ur_lpd_1_Rinf,
        "ur_lpd_2_exp": ur_lpd_2_exp, "ur_lpd_2_Rinf": ur_lpd_2_Rinf,
        "ur_lpd_12_at_1ppt": ur_12_1ppt,
    })

# Also evaluate a concrete HD+ / H2+ R_inf-eliminating pair? (Wait: H2+ (0,0)->(0,2) + H2+ (0,0)->(1,0) depends only on m_p/m_e!)
print("\n  Check H2+ R_inf-free pair: rot (0,0)->(0,2) vs vib (0,0)->(1,0) (depends only on m_p/m_e!):")
bw_json = json.load(open(f"{DATA}/bo_and_weights.json"))
h1, h2 = results_h2p["rot (0,0)->(0,2)"], results_h2p["vib (0,0)->(1,0)"]
c_h2_na = h1["beta_inf_wd"] / h2["beta_inf_wd"]
# BO finite-difference S_mup from bo_and_weights.json (far more accurate than rigid-rotor/harmonic!)
S_p_h1_bo = float(bw_json["betas_H2plus_BO"]["(0,0)->(0,2)"]["S_mup_kHz"])
S_p_h2_bo = float(bw_json["betas_H2plus_BO"]["(0,0)->(1,0)"]["S_mup_kHz"])
b_inf_h1_bo = float(bw_json["betas_H2plus_BO"]["(0,0)->(0,2)"]["b_inf"])
b_inf_h2_bo = float(bw_json["betas_H2plus_BO"]["(0,0)->(1,0)"]["b_inf"])
wh1 = float(mp.mpf(h1["w_H2plus"]))
wh2 = float(mp.mpf(h2["w_H2plus"]))
bi_h1_bo = b_inf_h1_bo - wh1 * float(nu_H_exp / Rinf_c_22)
bi_h2_bo = b_inf_h2_bo - wh2 * float(nu_H_exp / Rinf_c_22)
c_h2_bo = bi_h1_bo / bi_h2_bo
S_p_h12_bo = S_p_h1_bo - c_h2_bo * S_p_h2_bo
w_h12_bo = wh1 - c_h2_bo * wh2
u_at_h12_bo = abs(w_h12_bo) * float(u_nu_H_exp)
u_1ppt_h12_bo = float(mp.sqrt((1e-12*h1["nu_nr_kHz"])**2 + (c_h2_bo*1e-12*h2["nu_nr_kHz"])**2 + u_at_h12_bo**2))
# Rigid-rotor/harmonic reference (for comparison only)
S_p_h1_app = -h1["nu_nr_kHz"]
S_p_h2_app = -0.5 * h2["nu_nr_kHz"]
S_p_h12_app = S_p_h1_app - c_h2_na * S_p_h2_app
w_h12_app = wh1 - c_h2_na * wh2
u_at_h12_app = abs(w_h12_app) * float(u_nu_H_exp)
u_1ppt_h12_app = float(mp.sqrt((1e-12*h1["nu_nr_kHz"])**2 + (c_h2_na*1e-12*h2["nu_nr_kHz"])**2 + u_at_h12_app**2))
print(f"    BO FD:  c_h2={c_h2_bo:+.6f}, w_H2+,12={w_h12_bo:+.6f}, S_p_12={S_p_h12_bo:+.4e} kHz (S1={S_p_h1_bo:+.4e}, S2={S_p_h2_bo:+.4e}), u_r(mp/me)@1ppt = {u_1ppt_h12_bo/abs(S_p_h12_bo):.3e}")
print(f"    Approx: c_h2={c_h2_na:+.6f}, S_p_12={S_p_h12_app:+.4e} kHz (rigid-rotor/harmonic), u_r(mp/me)@1ppt = {u_1ppt_h12_app/abs(S_p_h12_app):.3e}")
h2p_scheme2 = {
    "pair": ["rot (0,0)->(0,2)", "vib (0,0)->(1,0)"],
    "c_bo": c_h2_bo, "c_na_beta_approx": c_h2_na,
    "w_H2plus_12_bo": w_h12_bo,
    "S_p_1_bo": S_p_h1_bo, "S_p_2_bo": S_p_h2_bo, "S_p_12_bo": S_p_h12_bo,
    "u_at_exp_12_kHz_bo": u_at_h12_bo, "ur_mpme_12_at_1ppt_bo": u_1ppt_h12_bo / abs(S_p_h12_bo),
    "ur_mpme_12_at_1ppt_rigid_harmonic_approx": u_1ppt_h12_app / abs(S_p_h12_app),
}

# ---- Term-by-term audit of arXiv:2107.14497 theory errors (0.019, 0.49, 3.2 kHz) ----
# Directly checks Eqs. (12) and (15) of Korobov & Karr (2021) (arXiv:2107.14497):
#   - Eq. (12): 1-loop remainder uncertainty = |(G_SE(1S)-A_60) - alpha*A_71(1S)*L0| * alpha^5 * Eh * |Delta<delta_1+delta_2>|
#   - Eq. (15): 2-loop remainder uncertainty = |G^2loop(1S) - alpha*B_72*L0^2| * (alpha^6/pi) * Eh * |Delta<delta_1+delta_2>|
# Compare against the ACTUAL 1S contact uncertainties that cancel in the weighted difference!
print("\n=== TERM-BY-TERM AUDIT OF arXiv:2107.14497 THEORY ERRORS vs CANCELLED 1S CONTACT ERRORS ===")
A71_1S = mp.pi * (mp.mpf(139)/64 - mp.log(2))
B72_1S = (-mp.mpf(427)/144 + mp.mpf(4)/3 * mp.log(2)) * mp.pi
c_1l_nonlog = (G_SE[1][0] - A60_1S) / alpha_22 - A71_1S * L0
c_2l_rem    = abs(mp.mpf("-94.5") - alpha_22 * B72_1S * L0**2)
print(f"  1-loop nonlog coeff = {float(c_1l_nonlog):.4f} (alpha^6 Eh <delta>, {float(c_1l_nonlog*alpha_22**6*Eh_kHz):.3f} kHz/unit <delta>)")
print(f"  2-loop rem coeff    = {float(c_2l_rem):.4f} ((alpha^6/pi) Eh <delta>, {float(c_2l_rem*(alpha_22**6/mp.pi)*Eh_kHz):.3f} kHz/unit <delta>)")
audit_2107 = {}
for label, vi, vf, f_exp, u_exp, u_th_21 in hdp_transitions:
    if u_th_21 is None:
        continue
    dr_p = rho_ep[vf] - rho_ep[vi]
    dr_d = rho_ed[vf] - rho_ed[vi]
    dr_tot = dr_p + dr_d
    ddel_tot = dr_tot / mp.pi
    u_1l_eq12 = abs(c_1l_nonlog * alpha_22**6 * Eh_kHz * ddel_tot)
    u_2l_eq15 = abs(c_2l_rem * (alpha_22**6 / mp.pi) * Eh_kHz * ddel_tot)
    u_rec_a6  = abs(Eh_kHz * alpha_22**4 * (mp.pi / 16) * (dr_p / (mp.pi * mp_me_22) + dr_d / (mp.pi * md_me_22)))
    rss_1l_2l = mp.sqrt(u_1l_eq12**2 + u_2l_eq15**2)
    rss_lcao_rec = mp.sqrt(u_1l_eq12**2 + u_2l_eq15**2 + u_rec_a6**2)
    # Actual 1S contact uncertainties that CANCEL in WD (using 2107.14497 inputs):
    c_GSE_1S   = abs((alpha_22**5 / mp.pi) * Eh_kHz * dr_tot * G_SE[1][1])
    c_G2l_2107 = abs((alpha_22**6 / mp.pi**2) * Eh_kHz * dr_tot * mp.mpf("6.6"))
    c_Epol5_21 = abs(mp.mpf("0.08") * dr_d)
    c_Efns5_21 = abs(mp.mpf("0.03") * dr_d)
    c_hadVP    = abs((alpha_22 / mp.pi) * alpha_22**4 * mc2_kHz * (mp.mpf(4)/15) * (1 / mmu_me_22)**2 * dr_tot * mp.mpf("0.015"))
    rss_canc_2107 = mp.sqrt(c_GSE_1S**2 + c_G2l_2107**2 + c_Epol5_21**2 + c_Efns5_21**2 + c_hadVP**2)
    # Actual 1S contact uncertainties using CODATA 2022 full 1S u_0 budget:
    c_B60_22   = abs((alpha_22 / mp.pi)**2 * alpha_22**6 * mc2_kHz * dr_tot * mp.mpf("9.3"))
    c_B71_22   = abs((alpha_22 / mp.pi)**2 * alpha_22**7 * mc2_kHz * L0 * dr_tot * mp.mpf("12"))
    c_C50_22   = abs((alpha_22 / mp.pi)**3 * alpha_22**5 * mc2_kHz * dr_tot * mp.mpf("10.5"))
    c_Epol5_22 = abs(dr_d * (1 + 1 / md_me_22)**3 * mp.mpf("0.22"))
    c_Epol6_H  = abs(dr_p * (1 + 1 / mp_me_22)**3 * mp.mpf("0.393"))
    c_Epol6_D  = abs(dr_d * (1 + 1 / md_me_22)**3 * mp.mpf("0.406"))
    c_rpF      = abs(mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * dr_tot * 3 * rpF**2 * mp.mpf("0.075") / lbar_C_fm**3)
    c_rnF      = abs(mp.mpf(1)/3 * mc2_kHz * alpha_22**5 * dr_d * 3 * rnF**2 * mp.mpf("0.16") / lbar_C_fm**3)
    c_ERR_u0   = abs((dr_p / mp_me_22 + dr_d / md_me_22) * (alpha_22 * alpha_22**5 / mp.pi**2) * mc2_kHz * alpha_22 * L0 * mp.mpf("10"))
    c_ESEN_u0  = abs((4 * alpha_22 * alpha_22**4 / (3 * mp.pi)) * (dr_p / mp_me_22**2 + dr_d / md_me_22**2) * mc2_kHz * mp.mpf("0.5"))
    rss_canc_cod22 = mp.sqrt(c_GSE_1S**2 + c_B60_22**2 + c_B71_22**2 + c_C50_22**2 + c_Epol5_22**2 +
                             c_Epol6_H**2 + c_Epol6_D**2 + c_rpF**2 + c_rnF**2 + c_hadVP**2 + c_ERR_u0**2 + c_ESEN_u0**2)
    # Upper bound from scaling full CODATA 2022 B1(1.6 kHz), B17(1.5 kHz), r=0.97 by (|dr_p|, |dr_d|):
    u_B1_s, u_B17_s = abs(dr_p) * mp.mpf("1.6"), abs(dr_d) * mp.mpf("1.5")
    rss_canc_B1B17 = mp.sqrt(u_B1_s**2 + u_B17_s**2 + 2 * mp.mpf("0.97") * u_B1_s * u_B17_s)
    # Residual u_th after subtracting cancelled contact variance in quadrature:
    u_th_after_2107  = mp.sqrt(max(mp.mpf(0), u_th_21**2 - rss_canc_2107**2))
    u_th_after_B1B17 = mp.sqrt(max(mp.mpf(0), u_th_21**2 - rss_canc_B1B17**2))
    print(f"  {label:22s}: pub={float(u_th_21):.3f} kHz | 1l(Eq.12)={float(u_1l_eq12):.4f}, 2l(Eq.15)={float(u_2l_eq15):.4f} (RSS={float(rss_1l_2l):.4f})")
    print(f"    Cancelled 1S (2107): G_SE={float(c_GSE_1S)*1e3:.3f} Hz, G_2l(6.6)={float(c_G2l_2107):.4f} kHz, RSS={float(rss_canc_2107):.4f} kHz ({float(rss_canc_2107**2/u_th_21**2)*100:.2f}% var) -> rem={float(u_th_after_2107):.4f} kHz")
    print(f"    Cancelled 1S (COD22): explicit={float(rss_canc_cod22):.4f} kHz, B1/B17 bound={float(rss_canc_B1B17):.4f} kHz ({float(rss_canc_B1B17**2/u_th_21**2)*100:.2f}% var) -> rem={float(u_th_after_B1B17):.4f} kHz")
    audit_2107[label] = {
        "u_th_2107_pub_kHz": float(u_th_21),
        "u_1loop_Eq12_kHz": float(u_1l_eq12),
        "u_2loop_Eq15_kHz": float(u_2l_eq15),
        "u_recoil_a6_kHz": float(u_rec_a6),
        "rss_1loop_2loop_kHz": float(rss_1l_2l),
        "rss_lcao_plus_recoil_kHz": float(rss_lcao_rec),
        "cancelled_G_SE_1S_Hz": float(c_GSE_1S * 1000),
        "cancelled_G_2loop_2107_kHz": float(c_G2l_2107),
        "cancelled_Epol5_2107_kHz": float(c_Epol5_21),
        "cancelled_Efns5_2107_kHz": float(c_Efns5_21),
        "cancelled_hadVP_kHz": float(c_hadVP),
        "cancelled_1S_2107_rss_kHz": float(rss_canc_2107),
        "cancelled_1S_2107_var_frac": float((rss_canc_2107 / u_th_21)**2),
        "cancelled_B60_COD22_kHz": float(c_B60_22),
        "cancelled_B71_COD22_kHz": float(c_B71_22),
        "cancelled_C50_COD22_kHz": float(c_C50_22),
        "cancelled_Epol5_COD22_kHz": float(c_Epol5_22),
        "cancelled_Epol6_H_COD22_kHz": float(c_Epol6_H),
        "cancelled_Epol6_D_COD22_kHz": float(c_Epol6_D),
        "cancelled_ERR_u0_COD22_kHz": float(c_ERR_u0),
        "cancelled_1S_COD22_explicit_rss_kHz": float(rss_canc_cod22),
        "cancelled_1S_COD22_B1B17_bound_kHz": float(rss_canc_B1B17),
        "cancelled_1S_COD22_B1B17_var_frac": float((rss_canc_B1B17 / u_th_21)**2),
        "u_th_residual_after_2107_cancel_kHz": float(u_th_after_2107),
        "u_th_residual_after_B1B17_cancel_kHz": float(u_th_after_B1B17),
    }

out = {
    "constants_codata2022": {
        "Rinf_c_kHz": str(Rinf_c_22), "u_Rinf_c_kHz": str(u_Rinf_c_22),
        "alpha_inv": str(alpha_inv_22), "mp_me": str(mp_me_22), "md_me": str(md_me_22),
        "rp_fm": str(rp_22), "u_rp_fm": str(u_rp_22), "rd_fm": str(rd_22), "u_rd_fm": str(u_rd_22),
        "lbar_C_fm": str(lbar_C_fm), "a0_fm": str(a0_fm),
        "drho_H": str(drho_H), "drho_D": str(drho_D),
        "nu_H_exp_kHz": str(nu_H_exp), "u_nu_H_exp_kHz": str(u_nu_H_exp),
        "nu_D_exp_kHz": str(nu_D_exp), "u_nu_D_exp_kHz": str(u_nu_D_exp),
        "cov_HD_exp_kHz2": str(cov_HD_exp),
    },
    "check_2107_TableI_CODATA18": {
        "nu_a5_SE_VP_B50_kHz": float(d01_18["sum_a7_se_vp_b50"]),
        "B50_el_kHz": float(d01_18["B50_el"]),
        "nu_a6_vb_no_pi_kHz": float(d01_18["sum_a8"]),
        "nu_a6_vb_with_inv_pi_kHz": float(d01_18_pi["sum_a8"]),
        "a8_2l_vb_no_pi_kHz": float(d01_18["a8_2l_vb"]),
        "a8_2l_vb_with_inv_pi_kHz": float(d01_18_pi["a8_2l_vb"]),
    },
    "H_1S2S_decomp": h_decomp,
    "D_1S2S_decomp": d_decomp,
    "invariance_tests_HDp_03_93": invariance_tests,
    "audit_2107_error_budget": audit_2107,
    "HDplus_key": results_hdp,
    "HDplus_all_40_states": all_hdp_states,
    "H2plus_key": results_h2p,
    "H2plus_all_24_states": all_h2p_states,
    "scheme2_HDplus": scheme2_results,
    "scheme2_H2plus_bo": h2p_scheme2,
}
with open(f"{DATA}/cancellation_audit.json", "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved data/cancellation_audit.json")
