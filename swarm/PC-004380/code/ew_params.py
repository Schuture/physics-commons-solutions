"""Canonical SM electroweak parameters, Born amplitudes/cross sections, and reference uncertainties
for PC-004380 (QED radiative and secondary fermion-pair modeling uncertainties at the Z pole).

Input values follow PDG / LEP EWWG (hep-ex/0509008), FCC-ee CDR/Tera-Z (arXiv:1809.01830 Table 2),
and the 2026 ESPPU EW WG report (arXiv:2609.18607 Table 2).
"""
import math
import numpy as np

# Physical constants (GeV units where applicable)
MZ = 91.1876            # Z pole mass (PDG, also arXiv:2004.04287 Table 1)
GZ = 2.4952             # Z total width (PDG, also arXiv:2004.04287 Table 1)
GF = 1.1663787e-5       # Fermi constant [GeV^-2]
ALPHA_0 = 1.0 / 137.035999084
ALPHA_MZ = 1.0 / 128.952 # Effective alpha_QED(M_Z^2) (arXiv:1809.01830 Table 2)
ALPHA_S_MZ = 0.1180
SW2_EFF = 0.23153       # Effective leptonic weak mixing angle sin^2(theta_eff^l)
# Note: in effective Born, kappa_f absorbs flavor-specific weak vertex corrections (notably b).
SW2_B = 0.2328          # Effective sin^2(theta_eff^b) ~ 0.2328 (R_b/A_b vertex delta_vb)
RHO_EFF_L = 1.0050      # Effective rho_l
RHO_EFF_Q = 1.0055      # Effective rho_q (u,d,s,c)
RHO_EFF_B = 0.9942      # Effective rho_b (includes top-quark Zbb vertex correction)
CONV_GEV2_NB = 389379.3721  # hbar^2 c^2 in nb * GeV^2

# Fermion masses [GeV]
M_E = 0.51099895e-3
M_MU = 0.1056583755
M_TAU = 1.77686
M_PI_CHARGED = 0.13957039
M_PI_ZERO = 0.1349768
M_RHO = 0.77526
G_RHO = 0.1491
# Effective quark masses regulating collinear QED (varied in systematics!)
M_U_EFF = 0.20
M_D_EFF = 0.20
M_S_EFF = 0.30
M_C_OS = 1.50           # varied in [1.27, 1.67]
M_B_OS = 4.78           # pole mass; varied in [4.18, 4.90]

# Fermion quantum numbers: dict key -> (Q, T3, Nc, mass, is_quark)
FERMIONS = {
    "e":   (-1.0,    -0.5, 1, M_E,     False),
    "mu":  (-1.0,    -0.5, 1, M_MU,    False),
    "tau": (-1.0,    -0.5, 1, M_TAU,   False),
    "u":   ( 2.0/3.0, 0.5, 3, M_U_EFF, True),
    "d":   (-1.0/3.0,-0.5, 3, M_D_EFF, True),
    "s":   (-1.0/3.0,-0.5, 3, M_S_EFF, True),
    "c":   ( 2.0/3.0, 0.5, 3, M_C_OS,  True),
    "b":   (-1.0/3.0,-0.5, 3, M_B_OS,  True),
}

QUARKS = ("u", "d", "s", "c", "b")

# Light-fermion masses for pair radiation (ISNS / FS)
PAIR_SPECIES = {
    "e":   {"Q": -1.0,    "Nc": 1, "m": M_E,     "m_thr": 2*M_E},
    "mu":  {"Q": -1.0,    "Nc": 1, "m": M_MU,    "m_thr": 2*M_MU},
    "tau": {"Q": -1.0,    "Nc": 1, "m": M_TAU,   "m_thr": 2*M_TAU},
    "u":   {"Q":  2.0/3.0,"Nc": 3, "m": 0.20,    "m_thr": 2*M_PI_CHARGED},
    "d":   {"Q": -1.0/3.0,"Nc": 3, "m": 0.20,    "m_thr": 2*M_PI_CHARGED},
    "s":   {"Q": -1.0/3.0,"Nc": 3, "m": 0.30,    "m_thr": 2*0.4937},
    "c":   {"Q":  2.0/3.0,"Nc": 3, "m": M_C_OS,  "m_thr": 2*M_C_OS},
    "b":   {"Q": -1.0/3.0,"Nc": 3, "m": M_B_OS,  "m_thr": 2*M_B_OS},
}


def qcd_factor(f: str, s: float) -> float:
    """Multiplicative QCD factor R_QCD(s) for quark final states (1 for leptons)."""
    if not FERMIONS[f][4]:
        return 1.0
    a_s = ALPHA_S_MZ / math.pi
    # Standard 3-loop massless QCD factor for Z -> q qbar (vector+axial averaged)
    # R_QCD = 1 + a_s + 1.409 a_s^2 - 12.77 a_s^3 - (m_q^2/s) axial suppression
    r = 1.0 + a_s + 1.4092 * a_s**2 - 12.767 * a_s**3
    if f == "b":
        # Running m_b(M_Z) ~ 2.83 GeV gives small axial suppression ~ -0.008 in R_b
        r -= 0.0080 * (MZ**2 / max(s, 4.0 * M_B_OS**2))
    elif f == "c":
        r -= 0.0005 * (MZ**2 / max(s, 4.0 * M_C_OS**2))
    return r


def couplings(f: str):
    """Return effective (v_f, a_f, A_f) using standard LEP effective Born conventions."""
    Q, T3, Nc, m, is_q = FERMIONS[f]
    sw2 = SW2_B if f == "b" else SW2_EFF
    rho = RHO_EFF_B if f == "b" else (RHO_EFF_Q if is_q else RHO_EFF_L)
    sqrt_rho = math.sqrt(rho)
    a_f = sqrt_rho * T3
    v_f = sqrt_rho * (T3 - 2.0 * Q * sw2)
    A_f = (2.0 * v_f * a_f) / (v_f**2 + a_f**2)
    return v_f, a_f, A_f


def z_propagator(s: float, s_dep_width: bool = True) -> complex:
    """chi(s) = (G_F M_Z^2 / (2 sqrt(2) pi alpha(M_Z^2))) * s / (s - M_Z^2 + i s G_Z / M_Z).

    With v_f = sqrt(rho)*(T3 - 2 Q sin^2 theta_eff) and a_f = sqrt(rho)*T3 (so v_l ~ -0.037, a_l = -0.5),
    verify peak cross section: sigma_f^0 = (12 pi / M_Z^2) * (Gamma_e Gamma_f / Gamma_Z^2)
    with Gamma_f = (G_F M_Z^3 / (6 sqrt(2) pi)) * Nc * (v_f^2 + a_f^2) * R_QCD.
    Indeed (4 pi alpha^2 Nc)/(3 s) * (v_e^2+a_e^2)(v_f^2+a_f^2) * |chi|^2
      = (4 pi alpha^2 Nc)/(3 M_Z^2) * (G_F^2 M_Z^6)/(8 pi^2 alpha^2 Gamma_Z^2) * (v_e^2+a_e^2)(v_f^2+a_f^2)
      = (12 pi / M_Z^2) * (Gamma_e Gamma_f / Gamma_Z^2) * (1/12 * 3 * 12 / ...)?
    CHECK: 4*pi / (3*8*pi^2) = 1 / (6 pi).
           12*pi * (1/(6 sqrt(2) pi))^2 = 12*pi / (72 pi^2) = 1 / (6 pi)!! EXACT!!
    """
    pref = (GF * MZ**2) / (2.0 * math.sqrt(2.0) * math.pi * ALPHA_MZ)
    if s_dep_width:
        den = complex(s - MZ**2, s * GZ / MZ)
    else:
        den = complex(s - MZ**2, MZ * GZ)
    return pref * s / den


def born_sigma_and_fb(f: str, s: float, s_dep_width: bool = True,
                      include_qcd: bool = True, cos_max: float = 1.0,
                      alpha_em: float = ALPHA_MZ):
    """Compute Born total cross section [nb], forward-backward cross section [nb],
    A_FB, and mean/FB-weighted tau (or fermion) helicity polarization <P_f>, A_FB^{pol,f}.

    Includes exact final-state mass beta_f factor in Born level.
    """
    Qe, _, _, _, _ = FERMIONS["e"]
    Qf, _, Nc, mf, is_q = FERMIONS[f]
    if s <= 4.0 * mf * mf:
        return {"sigma": 0.0, "sigma_fb": 0.0, "afb": 0.0, "p_mean": 0.0, "afb_pol": 0.0}

    beta = math.sqrt(1.0 - 4.0 * mf * mf / s)
    b2 = beta * beta
    ve, ae, _ = couplings("e")
    vf, af, _ = couplings(f)
    chi = z_propagator(s, s_dep_width=s_dep_width)
    # Note: overall factor uses (4 pi alpha_em^2)/(3 s) with effective couplings normalized to ALPHA_MZ
    # To keep gamma and Z consistently normalized with alpha_em = ALPHA_MZ for Z-dominated Born:
    chi_eff = chi * (ALPHA_MZ / alpha_em)

    # Helicity-summed / squared coefficients (with mass terms):
    # dsigma/dcos = (pi alpha_em^2 Nc beta)/(2 s) * [ C0*(1 + cos^2 theta) + C0m*(1 - cos^2 theta) + C1*2*cos theta ]
    # where (using standard normalization |gamma|^2 + 2 Re(gamma Z*) + |Z|^2):
    gg = (Qe * Qf)**2
    gz_re = 2.0 * Qe * Qf * ve * vf * chi_eff.real
    zz = (ve**2 + ae**2) * (vf**2 + af**2) * abs(chi_eff)**2

    # Vector-vector + axial-axial mass dependence:
    # VV: 1 + cos^2 + (1-b^2)*(1-cos^2) = (2 - b^2) + b^2 cos^2
    # AA: b^2 * (1 + cos^2)
    vv_term = gg + gz_re + (ve**2 + ae**2) * (vf**2) * abs(chi_eff)**2
    aa_term = (ve**2 + ae**2) * (af**2) * abs(chi_eff)**2
    # Coefficient of (1 + cos^2):
    C_even = vv_term * 0.5 * (3.0 - b2) / 1.0  # integral over [-1,1] of [(1+c^2) + (1-b^2)(1-c^2)] = 8/3 + 4/3(1-b^2) = (8/3)*(3-b^2)/2
    # Write directly in terms of angular integrals over [-cmax, cmax]:
    # I_even(c) = int_{-c}^c (1+x^2) dx = 2(c + c^3/3)
    # I_sin(c)  = int_{-c}^c (1-x^2) dx = 2(c - c^3/3)
    # I_odd(c)  = int_0^c 2x dx - int_{-c}^0 2x dx = 2 c^2
    c = cos_max
    I_even = 2.0 * (c + c**3 / 3.0)
    I_sin  = 2.0 * (c - c**3 / 3.0)
    I_odd  = 2.0 * c * c

    # Normalization: for beta=1, c=1, int_{-1}^1 (1+x^2) dx = 8/3, so prefactor * (8/3) = 4*pi*alpha^2*Nc/(3s)
    pref = (math.pi * alpha_em**2 * Nc * beta) / (2.0 * s) * CONV_GEV2_NB
    if include_qcd:
        pref *= qcd_factor(f, s)

    # Full unpolarized coefficients:
    # VV*(1+x^2 + (1-b^2)(1-x^2)) + AA*b^2*(1+x^2)
    # Check: at b=1, (VV+AA)*(1+x^2). At c=1, (VV+AA)*8/3 * pi*a^2*Nc/(2s) = 4*pi*a^2*Nc/(3s)*(VV+AA). OK!
    sig_tot = pref * (vv_term * (I_even + (1.0 - b2) * I_sin) + aa_term * b2 * I_even)

    # Forward-backward asymmetric term:
    # C_odd = 2 * beta * [ 2*Qe*Qf*ae*af*Re(chi) + 4*ve*ae*vf*af*|chi|^2 ]
    # Note: dsigma/dcos has + C_odd * cos(theta), so int_0^c - int_{-c}^0 = C_odd * c^2 = 0.5*C_odd*I_odd
    c_fb = beta * (2.0 * Qe * Qf * ae * af * chi_eff.real + 4.0 * ve * ae * vf * af * abs(chi_eff)**2)
    # Check at Z peak, b=1, c=1:
    # sig_fb = pref * 2 * c_fb * 1; sig_tot = pref * (8/3) * (ve^2+ae^2)(vf^2+af^2)|chi|^2
    # => A_FB = (2 / (8/3)) * 4*ve*ae*vf*af / ((ve^2+ae^2)(vf^2+af^2)) = (3/4) * A_e * A_f! EXACT!
    sig_fb = pref * c_fb * I_odd

    # Final-state longitudinal helicity polarization P_f = (sigma(h=+1) - sigma(h=-1)) / sigma_tot
    # (for f = tau^-, at Z peak <P_tau> = -A_tau, A_FB^{pol,tau} = -(3/4)*A_e).
    # Sign: left-handed coupling g_L = v + a gives h = -1; right-handed g_R = v - a gives h = +1.
    # |g_R|^2 - |g_L|^2 = -4 Re(v a*).
    # P-even helicity numerator (coeff of 1+x^2): -2*beta*[ 2*Qe*Qf*ve*af*Re(chi) + 2*(ve^2+ae^2)*vf*af*|chi|^2 ]
    # Check at Z peak: num_even / den_even = -2*vf*af / (vf^2+af^2) = -A_f! EXACT!
    c_pol_even = -2.0 * beta * (Qe * Qf * ve * af * chi_eff.real + (ve**2 + ae**2) * vf * af * abs(chi_eff)**2)
    # P-odd helicity numerator (coeff of x): -2*[ 2*Qe*Qf*ae*vf*Re(chi) + 2*ve*ae*(vf^2+af^2)*|chi|^2 ] * (Wait: for m->0, beta^2->1)
    # Check exact massless helicity: h_f=+1 has (g_R^f)^2 [g_R^e^2 (1+c)^2 + g_L^e^2 (1-c)^2];
    #                                h_f=-1 has (g_L^f)^2 [g_L^e^2 (1+c)^2 + g_R^e^2 (1-c)^2].
    # Difference (h=+1 - h=-1):
    #   even term (1+c^2): (g_R^f^2 - g_L^f^2)(g_R^e^2 + g_L^e^2) = (-4 v_f a_f)(2(v_e^2+a_e^2)) = -8 v_f a_f (v_e^2+a_e^2)
    #   odd  term (2c):    (g_R^f^2 + g_L^f^2)(g_R^e^2 - g_L^e^2) = (2(v_f^2+a_f^2))(-4 v_e a_e) = -8 v_e a_e (v_f^2+a_f^2)
    # Sum (h=+1 + h=-1):
    #   even term (1+c^2): 2(v_f^2+a_f^2)*2(v_e^2+a_e^2) = 4(v_e^2+a_e^2)(v_f^2+a_f^2)
    #   odd  term (2c):    (g_R^f^2 - g_L^f^2)(g_R^e^2 - g_L^e^2) = 16 v_e a_e v_f a_f
    # Divide num by den (factor 4):
    #   even: -2 v_f a_f (v_e^2+a_e^2) / ((v_e^2+a_e^2)(v_f^2+a_f^2)) = -A_f
    #   odd:  -2 v_e a_e (v_f^2+a_f^2) -> in FB integral ratio = (3/4)*(-A_e) = -(3/4)*A_e!
    # With gamma-Z interference: replace g^B_L g^B_R products ->
    #   odd coeff of 2c: -2*(Qe*Qf*ae*vf*Re(chi) + ve*ae*(vf^2+af^2)*|chi|^2) * beta^0 (actually for massive tau, P-odd is proportional to beta_f? Check: spin vector s_mu * q_mu ~ beta, so VV+AA interference gets 1, V*A gets 1 in (1+c^2)? At m_tau/M_Z ~ 0.0195, beta=0.99924, (1-b^2)=1.5e-3.)
    c_pol_odd = -2.0 * (Qe * Qf * ae * vf * chi_eff.real + ve * ae * (vf**2 + af**2) * abs(chi_eff)**2)
    # Note: int_0^c (2x) dx - int_{-c}^0 (2x) dx = 2 c^2 = I_odd
    sig_pol_even = pref * c_pol_even * I_even
    sig_pol_odd  = pref * c_pol_odd  * I_odd

    return {
        "sigma": sig_tot,
        "sigma_fb": sig_fb,
        "afb": sig_fb / sig_tot if sig_tot > 0 else 0.0,
        "sigma_pol_even": sig_pol_even,
        "sigma_pol_odd": sig_pol_odd,
        "p_mean": sig_pol_even / sig_tot if sig_tot > 0 else 0.0,
        "afb_pol": sig_pol_odd / sig_tot if sig_tot > 0 else 0.0,
    }


def born_observables(s: float = MZ**2, cos_max: float = 1.0, s_dep_width: bool = True):
    """Return dictionary of the 7 target Born observables + sigma_had at sqrt(s)."""
    q_res = {q: born_sigma_and_fb(q, s, s_dep_width=s_dep_width, cos_max=cos_max) for q in QUARKS}
    mu = born_sigma_and_fb("mu", s, s_dep_width=s_dep_width, cos_max=cos_max)
    tau = born_sigma_and_fb("tau", s, s_dep_width=s_dep_width, cos_max=cos_max)
    sig_had = sum(q_res[q]["sigma"] for q in QUARKS)
    return {
        "sigma_had_nb": sig_had,
        "sigma_mu_nb": mu["sigma"],
        "R_b": q_res["b"]["sigma"] / sig_had,
        "R_c": q_res["c"]["sigma"] / sig_had,
        "R_mu": sig_had / mu["sigma"],
        "AFB_b": q_res["b"]["afb"],
        "AFB_c": q_res["c"]["afb"],
        "AFB_mu": mu["afb"],
        "P_tau": tau["p_mean"],
        "AFB_pol_tau": tau["afb_pol"],
    }


# Reference experimental and published QED/QCD/bkg theory uncertainties (strictly from OPENED papers):
#  - arXiv:1809.01830 Table 2 (FCC-ee CDR / Tera-Z: R_b, R_l, A_FB^{b,0}, A_FB^{pol,tau}, sigma_had^0)
#  - arXiv:1903.09895 Table 1 & Sec. 4.3 (LEP A_FB^{lept.} = 0.0171(10), delta A_tau^QED = 0.0010, sin^2 theta_eff)
#  - arXiv:2609.18607 Tables 1, 2, 3 (ESPPU 2026: bkg, QED, QCD modeling uncertainties)
# Note: R_c, A_FB^c, and single-observable P_tau are not tabulated in 1809.01830 Table 2;
#       entries set to None where not directly printed in the opened references (no unverified numbers quoted).
REF_UNC = {
    "R_b": {
        "unit": "abs",
        "lep_total": 6.6e-4,          # 216290 +- 660 (x10^-6), 1809.01830 Table 2
        "fcc_stat": 0.3e-6,           # 0.3 x 10^-6, 1809.01830 Table 2
        "fcc_syst": 60e-6,            # <60 x 10^-6, 1809.01830 Table 2
        "qed_2609_current": None,
        "qed_2609_cons": None,
        "qcd_2609_current": 4.4e-4,   # 2609.18607 Table 3
        "bkg_2609_current": 0.015e-4, # 2609.18607 Table 1
    },
    "R_c": {
        "unit": "abs",
        "lep_total": None,
        "fcc_stat": None,
        "fcc_syst": None,
        "qed_2609_current": None,
        "qed_2609_cons": None,
        "qcd_2609_current": 17e-4,    # 2609.18607 Table 3
        "bkg_2609_current": 0.023e-4, # 2609.18607 Table 1
    },
    "R_mu": {
        "unit": "abs",
        "lep_total": 25e-3,           # 20.767 +- 0.025, 1903.09895 Table 1 & 1809.01830 Table 2
        "fcc_stat": 0.06e-3,          # 0.06 x 10^-3, 1809.01830 Table 2
        "fcc_syst": 1.0e-3,           # 1.0 x 10^-3, 1809.01830 Table 2
        "qed_2609_current": 12e-3,    # 12 x 10^-3, 2609.18607 Table 2
        "qed_2609_cons": 0.3e-3,      # 0.3 x 10^-3, 2609.18607 Table 2
        "qcd_2609_current": None,
        "bkg_2609_current": 2.1e-3,   # 2609.18607 Table 1
    },
    "AFB_b": {
        "unit": "abs",
        "lep_total": 16e-4,           # 992 +- 16 (x10^-4), 1809.01830 Table 2
        "fcc_stat": 0.2e-5,           # 0.02 x 10^-4, 1809.01830 Table 2
        "fcc_syst": 10e-5,            # <1 x 10^-4, 1809.01830 Table 2
        "qed_2609_current": None,
        "qed_2609_cons": None,
        "qcd_2609_current": 1.0e-4,   # 2609.18607 Table 3
        "bkg_2609_current": 1.1e-4,   # 2609.18607 Table 1
    },
    "AFB_c": {
        "unit": "abs",
        "lep_total": None,
        "fcc_stat": None,
        "fcc_syst": None,
        "qed_2609_current": None,
        "qed_2609_cons": None,
        "qcd_2609_current": 0.75e-4,  # 2609.18607 Table 3
        "bkg_2609_current": 0.8e-4,   # 2609.18607 Table 1
    },
    "AFB_mu": {
        "unit": "abs",
        "lep_total": 10e-4,           # A_FB^{lept.} = 0.0171(10), 1903.09895 Sec. 4.3
        "fcc_stat": 0.5e-5,           # from sin2th_eff 0.3e-5 * 1.75 (1903.09895 Table 1)
        "fcc_syst": 0.9e-5,           # from sin2th_eff 0.5e-5 * 1.75 (1903.09895 Table 1)
        "qed_2609_current": 5.0e-4,   # 5 x 10^-4, 2609.18607 Table 2
        "qed_2609_cons": 0.09e-4,     # 0.09 x 10^-4, 2609.18607 Table 2
        "qcd_2609_current": None,
        "bkg_2609_current": 3.4e-4,   # 2609.18607 Table 1
    },
    "P_tau": {
        "unit": "abs",
        "lep_total": None,            # 1903.09895 Table 1 quotes combined sin2th_eff = 23159(41){12}e-5 & delta A_tau^{QED}=10e-4
        "fcc_stat": 0.47e-4,          # 0.6e-5 * 7.8 (1903.09895 Table 1)
        "fcc_syst": 0.47e-4,          # <0.6e-5 * 7.8 (1903.09895 Table 1)
        "qed_2609_current": None,
        "qed_2609_cons": None,
        "qed_lep_1903": 10e-4,        # delta A_tau = 0.0010, 1903.09895 Sec. 4.3
        "qcd_2609_current": None,
        "bkg_2609_current": 3.0e-4,   # 2609.18607 Table 1
    },
    "AFB_pol_tau": {
        "unit": "abs",
        "lep_total": 49e-4,           # 1498 +- 49 (x10^-4), 1809.01830 Table 2
        "fcc_stat": 0.15e-4,          # 0.15 x 10^-4, 1809.01830 Table 2
        "fcc_syst": 2.0e-4,           # <2 x 10^-4, 1809.01830 Table 2
        "qed_2609_current": None,
        "qed_2609_cons": None,
        "qcd_2609_current": None,
        "bkg_2609_current": None,
    },
}

if __name__ == "__main__":
    obs = born_observables()
    print("=== Effective Born Observables at sqrt(s) = M_Z ===")
    for k, v in obs.items():
        print(f"  {k:14s} = {v:.8f}")
    _, _, Ae = couplings("e")
    _, _, Ab = couplings("b")
    _, _, Ac = couplings("c")
    print(f"  A_e = A_mu = A_tau = {Ae:.6f}, A_c = {Ac:.6f}, A_b = {Ab:.6f}")
    print(f"  Check: 0.75*Ae^2 = {0.75*Ae**2:.6f}, 0.75*Ae*Ac = {0.75*Ae*Ac:.6f}, 0.75*Ae*Ab = {0.75*Ae*Ab:.6f}")
    # Check exact Z partial widths and peak cross sections against PDG / LEP EWWG
    print(f"  Check Gamma_mu = {GF*MZ**3/(6*math.sqrt(2)*math.pi)*(couplings('mu')[0]**2+couplings('mu')[1]**2)*1e3:.3f} MeV (LEP: 83.99 MeV)")
    print(f"  Check Born sigma_had(M_Z) = {obs['sigma_had_nb']:.3f} nb (exp after -29% ISR ~ 41.54 nb -> Born ~ 56-59 nb)")
    print(f"  Check Born sigma_mu(M_Z)  = {obs['sigma_mu_nb']:.3f} nb (exp after -29% ISR ~ 2.00 nb -> Born ~ 2.8 nb)")
    print(f"  Check R_b={obs['R_b']:.5f} (LEP 0.21629), R_c={obs['R_c']:.5f} (LEP 0.1721), R_mu={obs['R_mu']:.4f} (LEP 20.767)")
