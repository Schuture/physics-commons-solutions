"""Source-verified SU(3), N_f = 8 lattice datasets extracted verbatim from arXiv LaTeX sources.

Sources:
- LSD 2024: R. C. Brower et al., Phys. Rev. D 110, 054501 (2024), arXiv:2306.06095
  Table VIII (stat-only) and Table IX (stat+sys with rho = 0.0165).
  NOTE on typo verified in arXiv:2306.06095 LaTeX source (lines 1361/1386 and 1698/1721):
  F_{a_{0,1}}(m_q = 0.00500) is printed as 0.1480(27) / 0.1480(36), whereas the
  commented-out earlier table in the same source has 0.01480(27) / 0.01480(36),
  consistent with the monotonic sequence 0.00691, 0.00944, 0.01480, 0.01829, 0.02047.
  Also M_{rho_i} in Tables VIII/IX are copied from LSD 2019 (PRD 99, 014509, arXiv:1807.08411).
- LSD 2022: T. Appelquist et al., Phys. Rev. D 105, 034505 (2022), arXiv:2106.13534
  Table II (9 finite-volume ensembles, I=2 s-wave scattering) and Table III (infinite-volume
  M_pi, F_pi extrapolation).
- LatKMI 2017: Y. Aoki et al., Phys. Rev. D 96, 014508 (2017), arXiv:1610.07011
  Tables in Appendix A/B and Table tab:simulations (beta = 3.8, HISQ, 130 MeV F_pi convention).
- LatKMI 2025: Y. Aoki et al., Phys. Rev. D 112, 114503 (2025), arXiv:2505.08658 (v2 Sep 2026)
  New m_f = 0.009, 48^3 x 64 ensemble (new_ensemble_spectrum.tex, definitions.tex).
- LatKMI 2026: LatKMI Collaboration, arXiv:2609.35371 (Sep 2026)
  Tables sum_rules.tex and dmo_l10_r.tex (S parameter, L_10^r(M_rho), KSRF g_{rho pi pi}).

Decay-constant normalization:
  LSD uses F_pi = 92.2 MeV convention (f_pi).
  LatKMI uses F_pi^{LatKMI} = sqrt(2) * F_pi^{LSD} (130 MeV convention); we convert to
  the 92.2 MeV convention in LATKMI_LARGE_VOL_92MEV via division by sqrt(2).
"""
import math

NF = 8

# LSD arXiv:2306.06095 Table IX (infinite-volume, stat+sys with rho = 0.0165)
# Each entry: (central, total_err)
LSD_TAB9 = {
    "am":    [0.00125, 0.00222, 0.00500, 0.00750, 0.00889],
    "M_pi":  [(0.0811, 0.0013), (0.1087, 0.0018), (0.1657, 0.0027), (0.2057, 0.0034), (0.2253, 0.0037)],
    "F_pi":  [(0.02168, 0.00036), (0.02794, 0.00047), (0.03982, 0.00066), (0.04831, 0.00080), (0.05262, 0.00088)],
    "M_sig": [(0.1174, 0.0048), (0.1545, 0.0083), (0.2408, 0.0087), (0.2744, 0.0085), (0.301, 0.012)],
    "F_S":   [(0.0254, 0.0017), (0.0361, 0.0037), (0.0536, 0.0033), (0.0711, 0.0038), (0.0787, 0.0060)],
    "M_a0":  [(0.1536, 0.0027), (0.2070, 0.0063), (0.3119, 0.0058), (0.3773, 0.0065), (0.4193, 0.0076)],
    "F_a0":  [(0.00691, 0.00017), (0.00944, 0.00045), (0.01480, 0.00036), (0.01829, 0.00039), (0.02047, 0.00054)],
    "M_rho": [(0.1709, 0.0071), (0.2197, 0.0052), (0.3024, 0.0080), (0.3696, 0.0061), (0.4093, 0.0071)],
}

# LSD arXiv:2306.06095 Table VIII (stat-only, for sensitivity checks)
LSD_TAB8_STAT = {
    "am":    [0.00125, 0.00222, 0.00500, 0.00750, 0.00889],
    "M_pi":  [(0.081082, 0.000032), (0.10870, 0.00012), (0.165691, 0.000073), (0.205711, 0.000033), (0.22534, 0.00013)],
    "F_pi":  [(0.021677, 0.000040), (0.02794, 0.00012), (0.03982, 0.00010), (0.048314, 0.000066), (0.05262, 0.00015)],
    "M_sig": [(0.1174, 0.0044), (0.1545, 0.0079), (0.2408, 0.0077), (0.2744, 0.0071), (0.301, 0.011)],
    "F_S":   [(0.0254, 0.0017), (0.0361, 0.0037), (0.0536, 0.0032), (0.0711, 0.0036), (0.0787, 0.0059)],
    "M_a0":  [(0.1536, 0.0010), (0.2070, 0.0053), (0.3119, 0.0028), (0.3773, 0.0018), (0.4193, 0.0032)],
    "F_a0":  [(0.00691, 0.00014), (0.00944, 0.00043), (0.01480, 0.00027), (0.01829, 0.00024), (0.02047, 0.00042)],
    "M_rho": [(0.1709, 0.0065), (0.2197, 0.0037), (0.3024, 0.0063), (0.36962, 0.00077), (0.4093, 0.0021)],
}

# LSD arXiv:2106.13534 Table II (all 9 ensembles, finite-volume I=2 scattering)
# Columns: vol, L, am, M_pi, F_pi, k2, kcotd, k2_over_Mpi2, Mpi_over_kcotd, is_largest_vol
LSD_SCAT_ALL9 = [
    {"vol": "24^3x48",  "L": 24, "am": 0.00889, "M_pi": (0.22754, 0.00021),  "F_pi": (0.051862, 0.000077), "k2": (0.00193, 0.00015),   "kcotd": (-0.585, 0.038),  "k2_Mpi2": (0.0374, 0.0029),   "Mpi_kcotd": (-0.391, 0.024),  "largest": False},
    {"vol": "32^3x64",  "L": 32, "am": 0.00889, "M_pi": (0.225501, 0.000085),"F_pi": (0.052449, 0.000041), "k2": (0.000745, 0.000043), "kcotd": (-0.602, 0.035),  "k2_Mpi2": (0.01466, 0.00085), "Mpi_kcotd": (-0.376, 0.019),  "largest": True},
    {"vol": "24^3x48",  "L": 24, "am": 0.00750, "M_pi": (0.20949, 0.00028),  "F_pi": (0.047428, 0.000094), "k2": (0.00240, 0.00017),   "kcotd": (-0.491, 0.031),  "k2_Mpi2": (0.0547, 0.0040),   "Mpi_kcotd": (-0.428, 0.025),  "largest": False},
    {"vol": "32^3x64",  "L": 32, "am": 0.00750, "M_pi": (0.20616, 0.00011),  "F_pi": (0.048171, 0.000051), "k2": (0.000830, 0.000045), "kcotd": (-0.548, 0.025),  "k2_Mpi2": (0.0195, 0.0011),   "Mpi_kcotd": (-0.377, 0.017),  "largest": False},
    {"vol": "48^3x96",  "L": 48, "am": 0.00750, "M_pi": (0.205686, 0.000020),"F_pi": (0.048220, 0.000015), "k2": (0.0002410, 0.0000029),"kcotd": (-0.5292, 0.0056),"k2_Mpi2": (0.005696, 0.000068),"Mpi_kcotd": (-0.3887, 0.0041),"largest": True},
    {"vol": "32^3x64",  "L": 32, "am": 0.00500, "M_pi": (0.16725, 0.00021),  "F_pi": (0.039196, 0.000081), "k2": (0.001117, 0.000075), "kcotd": (-0.429, 0.025),  "k2_Mpi2": (0.0399, 0.0027),   "Mpi_kcotd": (-0.391, 0.021),  "largest": False},
    {"vol": "48^3x96",  "L": 48, "am": 0.00500, "M_pi": (0.165841, 0.000052),"F_pi": (0.039823, 0.000028), "k2": (0.000264, 0.000016), "kcotd": (-0.489, 0.026),  "k2_Mpi2": (0.00961, 0.00057), "Mpi_kcotd": (-0.340, 0.018),  "largest": True},
    {"vol": "48^3x96",  "L": 48, "am": 0.00222, "M_pi": (0.10972, 0.00010),  "F_pi": (0.027104, 0.000044), "k2": (0.000416, 0.000025), "kcotd": (-0.330, 0.017),  "k2_Mpi2": (0.0346, 0.0022),   "Mpi_kcotd": (-0.333, 0.017),  "largest": True},
    {"vol": "64^3x128", "L": 64, "am": 0.00125, "M_pi": (0.081971, 0.000067),"F_pi": (0.021419, 0.000027), "k2": (0.000216, 0.000010), "kcotd": (-0.265, 0.011),  "k2_Mpi2": (0.0321, 0.0015),   "Mpi_kcotd": (-0.309, 0.012),  "largest": True},
]

# Largest-volume subset ordered matching LSD_TAB9["am"] = [0.00125, 0.00222, 0.00500, 0.00750, 0.00889]
LSD_SCAT_LARGEST5 = [
    next(r for r in LSD_SCAT_ALL9 if r["largest"] and abs(r["am"] - am) < 1e-8)
    for am in LSD_TAB9["am"]
]

# LatKMI largest-volume dataset (arXiv:1610.07011 + arXiv:2505.08658 v2 for m_f=0.009)
# F_pi converted from 130 MeV convention to 92.2 MeV convention (divided by sqrt(2))
# For M_sigma with asymmetric (stat)(+sys/-sys) errors, we report symmetrized quadrature error
# sigma_eff = sqrt(stat^2 + max(|+sys|, |-sys|)^2) AND also check (stat^2 + ((+sys - (-sys))/2)^2)
_SQ2 = math.sqrt(2.0)

def _sym_err(stat, sys_plus, sys_minus):
    return math.sqrt(stat**2 + (0.5 * (sys_plus + sys_minus))**2)

def _quad_max_err(stat, sys_plus, sys_minus):
    return math.sqrt(stat**2 + max(sys_plus, sys_minus)**2)

# Raw LatKMI values: (mf, L, M_pi, dM_pi, F_pi_130, dF_pi_130, M_rho, dM_rho, M_a0, dM_a0, M_sig, dM_sig_stat, dM_sig_p, dM_sig_m)
_LATKMI_RAW = [
    (0.009, 48, 0.13950, 0.00056, 0.03971, 0.00020, 0.2225, 0.0024, 0.2355, 0.0071, 0.112, 0.017, 0.000, 0.033),
    (0.012, 42, 0.16362, 0.00043, 0.04542, 0.00027, 0.2536, 0.0017, 0.279,  0.010,  0.151, 0.015, 0.000, 0.025),
    (0.015, 36, 0.18606, 0.00031, 0.05047, 0.00014, 0.2815, 0.0023, 0.3151, 0.0079, 0.162, 0.023, 0.000, 0.073),
    (0.020, 36, 0.22052, 0.00033, 0.05848, 0.00015, 0.3223, 0.0031, 0.365,  0.011,  0.190, 0.017, 0.039, 0.000),
    (0.030, 30, 0.28122, 0.00024, 0.07157, 0.00010, 0.4075, 0.0024, 0.463,  0.011,  0.282, 0.027, 0.024, 0.000),
    (0.040, 30, 0.33501, 0.00021, 0.08264, 0.00010, 0.4719, 0.0023, 0.567,  0.023,  0.365, 0.043, 0.017, 0.000),
    (0.060, 24, 0.43001, 0.00029, 0.10134, 0.00016, 0.5839, 0.0023, 0.634,  0.022,  0.46,  0.07,  0.12,  0.00),
]
# Note: for m_f=0.015, L=42 has M_pi=0.18614(15) in quoted_spectrum (0.18614(44) in 1610.07011), F_pi=0.05054(15),
# M_rho=0.2827(21), M_a0=0.310(10), while M_sigma is measured on L=36! Using L=36 keeps all observables matched on the
# same ensemble for m_f=0.015 (difference in M_pi, F_pi between L=36 and L=42 is < 0.15%).

LATKMI_DATA = [
    {
        "am": r[0], "L": r[1],
        "M_pi": (r[2], r[3]),
        "F_pi": (r[4] / _SQ2, r[5] / _SQ2),
        "M_rho": (r[6], r[7]),
        "M_a0": (r[8], r[9]),
        "M_sig": (r[10], math.sqrt(r[11]**2 + max(r[12], r[13])**2)),
        "M_sig_stat": (r[10], r[11]),
        "M_sig_asym": (r[10], r[11], r[12], r[13]),
    }
    for r in _LATKMI_RAW
]

# LatKMI 2026 (arXiv:2609.35371) KSRF & S-parameter / L_10^r(M_rho) at largest volumes
LATKMI_2026_S = [
    {"am": 0.009, "L": 48, "S_TM_inf": (0.281, math.hypot(0.005, 0.017)), "L10r_x1e3": (-5.73, math.hypot(0.11, 0.33)), "g_KSRF1": (5.53, math.hypot(0.30, 0.25)), "g_KSRF2": (5.628, math.hypot(0.100, 0.068))},
    {"am": 0.012, "L": 42, "S_TM_inf": (0.282, math.hypot(0.005, 0.014)), "L10r_x1e3": (-5.87, math.hypot(0.12, 0.29)), "g_KSRF1": (5.76, math.hypot(0.32, 0.25)), "g_KSRF2": (5.708, math.hypot(0.099, 0.065))},
    {"am": 0.015, "L": 36, "S_TM_inf": (0.275, math.hypot(0.003, 0.023)), "L10r_x1e3": (-5.84, math.hypot(0.04, 0.49)), "g_KSRF1": (5.52, math.hypot(0.20, 0.06)), "g_KSRF2": (5.670, math.hypot(0.070, 0.017))},
    {"am": 0.020, "L": 36, "S_TM_inf": (0.263, math.hypot(0.003, 0.006)), "L10r_x1e3": (-5.75, math.hypot(0.03, 0.10)), "g_KSRF1": (5.32, math.hypot(0.22, 0.36)), "g_KSRF2": (5.605, math.hypot(0.071, 0.099))},
    {"am": 0.030, "L": 30, "S_TM_inf": (0.262, math.hypot(0.004, 0.008)), "L10r_x1e3": (-5.77, math.hypot(0.05, 0.15)), "g_KSRF1": (5.54, math.hypot(0.14, 0.01)), "g_KSRF2": (5.710, math.hypot(0.045, 0.002))},
    {"am": 0.040, "L": 30, "S_TM_inf": (0.252, 0.002),                   "L10r_x1e3": (-5.67, 0.02),                   "g_KSRF1": (5.29, math.hypot(0.16, 0.20)), "g_KSRF2": (5.697, math.hypot(0.043, 0.047))},
]
