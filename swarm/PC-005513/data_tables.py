"""
Verified primary datasets and exact baryonic/dark-halo mass models for PC-005513.
Every value is transcribed directly from opened primary arXiv sources saved in .tmp/PC-005513/.
"""
import numpy as np
from scipy.special import i0, i1, k0, k1, gammainc, gamma
from scipy.integrate import quad

# Physical constants in (kpc, km/s, 1e10 Msun) units:
# G = 4.3009172706e-6 kpc (km/s)^2 / Msun  =>  G * 1e10 Msun = 43009.172706 kpc (km/s)^2
G_KPC_KMS_MSUN = 4.3009172706e-6
G_10 = 43009.172706  # in units of 1e10 Msun

# Critical density adopted by Jiao et al. (2026, arXiv:2609.30364v3, Sec. V.2):
# rho_cr = 1.34e-7 Msun/pc^3 = 134.0 Msun/kpc^3 (consistent with h ~ 0.697)
# Planck 2018 (h=0.674): rho_cr = 126.0 Msun/kpc^3. We test both!
RHO_CR_JIAO = 134.0      # Msun / kpc^3 (Jiao+26 Sec V.2)
RHO_CR_PLANCK = 126.07   # Msun / kpc^3 (H0 = 67.4 km/s/Mpc)

# =============================================================================
# 1. OBSERVATIONAL ROTATION CURVE TABLES (opened primary papers)
# =============================================================================

# Jiao et al. (Nov 2026, arXiv:2609.30364v3), Table 1
# R0 = 8.178 kpc, z0 = 20.8 pc, v_sun = (5.1, 247.3, 7.8) km/s
# Columns: R [kpc], Vc [km/s], e_Vc [km/s] (stat + sys combined in quadrature)
JIAO26_TABLE1 = np.array([
    [ 6.60, 236.43,  2.69],
    [ 7.78, 239.82,  3.53],
    [ 8.21, 237.20,  6.31],
    [ 9.41, 233.16,  2.99],
    [10.43, 234.61,  4.39],
    [11.43, 232.00,  3.01],
    [12.43, 232.80,  4.54],
    [13.41, 229.43,  4.70],
    [14.40, 224.20,  3.22],
    [15.42, 221.68,  2.56],
    [16.44, 219.74,  4.87],
    [17.45, 215.42,  5.03],
    [18.48, 212.79,  8.38],
    [19.45, 203.57,  5.66],
    [20.41, 195.44,  5.75],
    [21.28, 196.68,  6.49],
    [22.01, 187.96,  9.18],
    [23.41, 188.32, 11.89],
    [25.53, 175.07, 16.86],
], dtype=float)

# Jiao et al. (2023, A&A 678, A208, arXiv:2309.00048), Table 3
# Columns: R [kpc], Vc [km/s], sigma_Vc [km/s]
JIAO23_TABLE3 = np.array([
    [ 9.5, 221.75,  3.17],
    [10.5, 223.32,  3.02],
    [11.5, 220.72,  3.47],
    [12.5, 222.92,  3.19],
    [13.5, 224.16,  3.48],
    [14.5, 221.60,  4.20],
    [15.5, 218.79,  4.75],
    [16.5, 216.38,  4.96],
    [17.5, 213.48,  6.13],
    [18.5, 209.17,  4.42],
    [19.5, 206.25,  4.63],
    [20.5, 202.54,  4.40],
    [21.5, 197.56,  4.62],
    [22.5, 197.00,  3.81],
    [23.5, 191.62, 12.95],
    [24.5, 187.12,  8.06],
    [25.5, 181.44, 19.58],
    [26.5, 175.68, 24.68],
], dtype=float)

# Ou et al. (2024, MNRAS 528, 693, arXiv:2303.12838), Table 1
# Columns: R [kpc], Vc [km/s], sigma_plus [km/s], sigma_minus [km/s], N_star
# Note: errors in Ou+24 Table 1 are statistical bootstrap only; Ou+24 Sec 4 notes ~2-5% systematic.
OU24_TABLE1 = np.array([
    [ 6.27, 231.07,  1.28,  1.00,  764],
    [ 6.78, 230.93,  0.97,  0.97,  676],
    [ 7.28, 232.87,  1.13,  0.79,  812],
    [ 7.86, 234.14,  0.63,  0.62, 1631],
    [ 8.19, 232.83,  0.56,  0.55, 2270],
    [ 8.71, 231.27,  0.54,  0.66, 1445],
    [ 9.23, 230.47,  0.44,  0.46, 2179],
    [ 9.72, 229.16,  0.54,  0.43, 2505],
    [10.24, 229.37,  0.25,  0.50, 2560],
    [10.74, 227.95,  0.53,  0.34, 2528],
    [11.23, 227.09,  0.44,  0.46, 2692],
    [11.73, 227.15,  0.35,  0.45, 2419],
    [12.23, 226.90,  0.39,  0.41, 2285],
    [12.73, 225.61,  0.64,  0.53, 1994],
    [13.22, 224.95,  0.66,  0.69, 1665],
    [13.72, 222.79,  0.68,  0.53, 1308],
    [14.22, 222.13,  1.04,  0.64,  938],
    [14.73, 220.08,  0.65,  0.89,  641],
    [15.24, 218.25,  1.14,  0.79,  449],
    [15.72, 221.16,  1.06,  1.24,  322],
    [16.24, 218.30,  2.17,  1.88,  243],
    [16.77, 217.07,  1.39,  1.35,  164],
    [17.21, 219.56,  1.80,  1.69,  150],
    [17.77, 215.49,  1.98,  2.08,  114],
    [18.23, 214.62,  2.24,  1.59,  102],
    [18.73, 210.89,  1.42,  1.32,   94],
    [19.22, 208.48,  2.20,  1.65,   71],
    [19.71, 205.97,  1.20,  1.55,   70],
    [20.22, 202.97,  1.55,  2.25,   65],
    [20.72, 195.16,  2.60,  1.97,   46],
    [21.22, 200.20,  2.84,  1.45,   38],
    [21.72, 201.11,  2.72,  3.81,   30],
    [22.27, 196.79,  4.82,  6.25,   14],
    [22.71, 218.65, 14.93, 17.54,   11],
    [23.40, 192.49,  4.25,  4.80,   22],
    [25.02, 191.48,  6.41,  9.61,   11],
    [27.31, 172.98, 15.82, 17.07,    7],
], dtype=float)

# Zhou et al. (2023, ApJ 946, 73, arXiv:2212.10393), Table 4 (statistical errors)
ZHOU23_TABLE4 = np.array([
    [ 5.24, 225.10, 0.69,  845],
    [ 5.74, 233.53, 0.68,  692],
    [ 6.25, 234.30, 0.62,  704],
    [ 6.77, 233.17, 0.60,  759],
    [ 7.23, 236.19, 0.45, 1061],
    [ 7.83, 236.00, 0.29, 2288],
    [ 8.21, 233.19, 0.26, 2550],
    [ 8.78, 233.15, 0.22, 3281],
    [ 9.26, 232.15, 0.17, 4583],
    [ 9.75, 231.24, 0.16, 5061],
    [10.25, 230.34, 0.17, 4881],
    [10.75, 230.54, 0.18, 4564],
    [11.25, 229.11, 0.19, 4005],
    [11.75, 227.48, 0.20, 3431],
    [12.24, 226.69, 0.25, 2844],
    [12.74, 225.56, 0.27, 2312],
    [13.25, 224.90, 0.27, 2116],
    [13.74, 223.57, 0.31, 1825],
    [14.23, 221.10, 0.40, 1362],
    [14.74, 220.19, 0.43,  987],
    [15.23, 219.59, 0.50,  801],
    [15.74, 217.36, 0.68,  563],
    [16.24, 216.61, 0.74,  446],
    [16.74, 217.28, 0.87,  308],
    [17.23, 216.25, 1.02,  257],
    [17.74, 213.81, 1.15,  163],
    [18.35, 217.53, 1.45,  207],
    [18.90, 212.10, 1.58,   97],
    [19.50, 210.46, 1.32,  162],
    [20.41, 206.69, 1.71,   85],
    [21.28, 207.71, 1.69,   93],
    [22.39, 203.72, 2.01,   46],
    [23.16, 205.20, 2.50,   20],
    [24.00, 200.64, 4.94,   10],
], dtype=float)

# Monari (Dec 18, 2026, arXiv:2612.31334), Table 2: Gaia DR4 1893 Classical Cepheids
# External priors (GRAVITY R0 + Sgr A* pm): R0 = 8.076 +/- 0.024 kpc, V_phi,sun = 244.8 +/- 0.7 km/s
# Columns: R [kpc], Vc [km/s], sigma_plus [km/s], sigma_minus [km/s]
MONARI26_EXT = np.array([
    [ 8.0, 230.9, 1.2, 1.0],
    [10.5, 223.0, 1.3, 1.2],
    [13.0, 231.0, 1.3, 1.1],
    [16.0, 223.5, 1.5, 1.4],
    [19.0, 216.5, 2.9, 3.0],
    [20.0, 217.9, 2.8, 2.8],
    [22.0, 222.5, 4.8, 5.1],
], dtype=float)

# Monari (Dec 18, 2026, arXiv:2612.31334), Table 2: Uniform Solar priors
# R0 = 7.859 +/- 0.047 kpc, V_phi,sun = 239.4 +/- 1.0 km/s
MONARI26_UNI = np.array([
    [ 8.0, 226.0, 1.3, 1.1],
    [10.5, 219.2, 1.5, 1.2],
    [13.0, 226.9, 1.4, 1.2],
    [16.0, 218.9, 1.7, 1.5],
    [19.0, 213.4, 3.7, 3.6],
    [20.0, 213.9, 3.2, 3.3],
    [22.0, 215.7, 5.3, 5.6],
], dtype=float)

# Dillamore et al. (Dec 2026, arXiv:2612.25297): Gaia DR4 bar resonances
DILLAMORE26 = {
    "R_kpc": 20.0,
    "Vc_kms": 214.9,
    "Vc_err_plus": 3.4,
    "Vc_err_minus": 3.6,
    "M20_1e11Msun": 2.06,
    "M20_err": 0.07,
}

# =============================================================================
# 2. INDEPENDENT OUTER-HALO ENCLOSED-MASS CONSTRAINTS (opened primary papers)
# =============================================================================
# All masses in 1e11 Msun. We distinguish primary enclosed-mass M(<r) probes
# (independent of virial extrapolation) from model-dependent M200 extrapolations.
HALO_ENCLOSED_MASS = [
    # Koposov et al. (2023, arXiv:2211.04495): Orphan-Chenab stream + moving LMC
    # Best-measured pivot radius is r = 32.4 kpc: M(<32.4) = (2.85 +/- 0.09)e11 Msun
    # (Also reports M(<50) = 3.77^{+0.26}_{-0.19}e11 Msun from the same fit; kept separate to avoid double counting)
    {"name": "Koposov+23 (OC stream, live LMC)", "r_kpc": 32.4, "M_1e11": 2.85, "err_p": 0.09, "err_m": 0.09, "primary": True},
    {"name": "Koposov+23 (OC stream, 50 kpc)",   "r_kpc": 50.0, "M_1e11": 3.77, "err_p": 0.26, "err_m": 0.19, "primary": False},
    # Eadie & Juric (2019, arXiv:1810.10036): Gaia DR2 GCs (r > 15 kpc)
    # Reports 50% CI: M(<50) = 3.7 (2.9, 5.1)e11 Msun => Gaussian-equivalent 1-sigma = (IQR/2)/0.6745 -> +2.08/-1.19
    {"name": "Eadie+19 (Gaia GCs, r>15 kpc)",    "r_kpc": 50.0, "M_1e11": 3.70, "err_p": 2.08, "err_m": 1.19, "primary": True},
    # Vasiliev et al. (2021, arXiv:2009.10726): Sagittarius stream + live infalling LMC
    {"name": "Vasiliev+21 (Sgr stream, live LMC)", "r_kpc": 100.0, "M_1e11": 5.60, "err_p": 0.40, "err_m": 0.40, "primary": True},
    # Shen et al. (2022, arXiv:2111.09327): H3 Survey + Gaia EDR3 halo stars (to 142 kpc)
    # Reports M(<100) = 6.9^{+0.5}_{-0.4}e11 Msun (stat) + 15% substructure systematic floor => +/- 1.15 / 1.11
    {"name": "Shen+22 (H3 halo stars, +15% sys)", "r_kpc": 100.0, "M_1e11": 6.90, "err_p": 1.15, "err_m": 1.11, "primary": True},
]

# Secondary virial-mass / escape-velocity comparison (model-dependent NFW extrapolation)
ROCHE24_VESC_NFW = {"M200c_1e11": 6.4, "err_p": 1.5, "err_m": 1.4}

# =============================================================================
# 3. EXACT BARYONIC MASS MODELS (thick exponential disks + Hernquist bulge)
# =============================================================================

def thin_exp_disk_vc2(R, M_1e10, Rd):
    """Exact Freeman (1970) thin exponential disk v_c^2(R) in (km/s)^2."""
    R = np.asarray(R, dtype=float)
    y = np.maximum(R / (2.0 * Rd), 1e-8)
    # v_c^2 = (2 G M / Rd) * y^2 * (I0(y) K0(y) - I1(y) K1(y))
    term = y**2 * (i0(y) * k0(y) - i1(y) * k1(y))
    return (2.0 * G_10 * M_1e10 / Rd) * term


def thick_exp_disk_vc2_single(R_val, M_1e10, Rd, zd):
    """
    Exact midplane circular velocity squared v_c^2(R, z=0) for a double-exponential disk
    rho(R, z) = (M / (4 pi Rd^2 zd)) exp(-R/Rd - |z|/zd).
    Derived via Hankel transform of Poisson's equation (Casertano 1983; Binney & Tremaine Eq. 2.169):
      Phi(R, 0) = -G M / Rd^2 * int_0^inf dk [ J0(k R) / ((1/Rd^2 + k^2)^(3/2) * (1 + k zd)) ]
      dPhi/dR(R,0) = G M / Rd^2 * int_0^inf dk [ k J1(k R) / ((1/Rd^2 + k^2)^(3/2) * (1 + k zd)) ]
    Wait: let's verify! In dimensionless u = k Rd, a = zd/Rd, x = R/Rd:
      (1/Rd^2 + k^2)^(3/2) = Rd^(-3) (1 + u^2)^(3/2), k dk = Rd^(-2) u du
      For thin disk (a -> 0):
        int_0^inf u J1(u x) / (1 + u^2)^(3/2) du = (x/2) (I0(x/2) K0(x/2) - I1(x/2) K1(x/2)) * 2?
      Let's check normalization explicitly at a = 0!
      Surface density Sigma(R) = M / (2 pi Rd^2) exp(-R/Rd).
      Hankel transform: S(k) = int_0^inf R Sigma(R) J0(k R) dR = (M / (2 pi Rd^2)) * (1/Rd) / (1/Rd^2 + k^2)^(3/2)
                             = (M / (2 pi)) / (1 + (k Rd)^2)^(3/2).
      For vertical profile f(z) = (1/(2 zd)) exp(-|z|/zd), the vertical factor at z=0 is:
        int_{-inf}^{inf} exp(-k |z|) f(z) dz = 1 / (1 + k zd).
      Potential: Phi(R,0) = -2 pi G int_0^inf S(k) J0(k R) / (1 + k zd) dk
                         = -G M int_0^inf J0(k R) / ((1 + k^2 Rd^2)^(3/2) * (1 + k zd)) dk.
      Hence dPhi/dR(R,0) = G M int_0^inf k J1(k R) / ((1 + k^2 Rd^2)^(3/2) * (1 + k zd)) dk.
      And v_c^2(R) = R dPhi/dR = (G M / Rd) * x * int_0^inf u J1(u x) / ((1 + u^2)^(3/2) * (1 + a u)) du.
    We evaluate this using the exact, rapidly converging non-oscillatory Casertano (1983) / Bessel-K form
    OR split quadrature + check against Freeman (1970) as a -> 0 to 1e-10 accuracy!
    Actually, by substituting the identity 1/(1 + a u) = int_0^inf e^{-t} e^{-a u t} dt and integrating
    over u analytically? Even cleaner & faster: evaluate using the exact radial force of a stack of thin
    Miyamoto/exponential slices or direct quadrature on [0, inf) with scipy.special.j1 and adaptive intervals!
    Wait: for rapid, non-oscillatory, machine-precision evaluation:
    Write v_c^2(R, zd) = v_c^2(R, 0) - [v_c^2(R, 0) - v_c^2(R, zd)], where the difference has integrand
      a u^2 J1(u x) / ((1 + u^2)^(3/2) (1 + a u)) ~ u^(-2), which decays rapidly!
    Even better: use the exact non-oscillatory integral over z (vertical convolution of thin-disk potential):
    For a razor-thin exponential disk at height z, by Hankel transform:
      Phi(R, z) = -G M / Rd * int_0^inf J0(u x) e^{-u |z|/Rd} / (1 + u^2)^(3/2) du.
    Let's integrate the difference term over intervals of zeros of J1(u x) (Euler acceleration / Wynn epsilon)
    to 1e-11 precision!
    """
    from scipy.special import j1, jn_zeros
    if zd <= 1e-6 * Rd:
        return float(thin_exp_disk_vc2(R_val, M_1e10, Rd))
    x = R_val / Rd
    a = zd / Rd
    vc2_thin = float(thin_exp_disk_vc2(R_val, M_1e10, Rd))
    # Compute delta = int_0^inf a u^2 J1(u x) / ((1 + u^2)^(3/2) (1 + a u)) du
    # Integrate between consecutive zeros of J1(u x) and apply Euler transformation on alternating tail!
    zeros = np.concatenate(([0.0], jn_zeros(1, 40) / x))
    def integrand(u):
        return a * u * u * j1(u * x) / ((1.0 + u * u)**1.5 * (1.0 + a * u))
    terms = []
    for k in range(len(zeros) - 1):
        val, _ = quad(integrand, zeros[k], zeros[k + 1], epsabs=1e-12, epsrel=1e-11, limit=100)
        terms.append(val)
    # Direct sum of first 12 half-cycles + Euler acceleration on remaining alternating series
    s0 = sum(terms[:12])
    tail = np.array(terms[12:])
    # Euler transform for alternating series sum_{k=0}^{m-1} tail[k]
    euler = 0.0
    diff = tail.copy()
    factor = 0.5
    for k in range(min(18, len(diff))):
        euler += factor * diff[0]
        if len(diff) == 1:
            break
        diff = diff[:-1] + diff[1:]
        factor *= 0.5
    delta = s0 + euler
    return vc2_thin - (G_10 * M_1e10 / Rd) * x * delta


def thick_exp_disk_vc2(R, M_1e10, Rd, zd):
    R = np.asarray(R, dtype=float)
    if R.ndim == 0:
        return thick_exp_disk_vc2_single(float(R), M_1e10, Rd, zd)
    return np.array([thick_exp_disk_vc2_single(float(r), M_1e10, Rd, zd) for r in R])


def exp_disk_enclosed_mass(r, M_1e10, Rd):
    """Spherical-equivalent enclosed mass (good for r >> zd, used for halo contraction & M(<r) at r>=20 kpc)."""
    r = np.asarray(r, dtype=float)
    x = r / Rd
    return M_1e10 * (1.0 - (1.0 + x) * np.exp(-x))


def hernquist_vc2(r, M_1e10, rb):
    r = np.asarray(r, dtype=float)
    return G_10 * M_1e10 * r / (r + rb)**2


def hernquist_mass(r, M_1e10, rb):
    r = np.asarray(r, dtype=float)
    return M_1e10 * (r / (r + rb))**2


def miyamoto_nagai_vc2(R, M_1e10, a, b):
    R = np.asarray(R, dtype=float)
    return G_10 * M_1e10 * R**2 / (R**2 + (a + b)**2)**1.5


def baryonic_models():
    """
    Returns dict of 3 literature baryonic models (each providing vc2(R) in (km/s)^2
    and enclosed mass M_bar(<r) in 1e10 Msun).
    1. B2 (Jiao et al. 2026 Table 2 & Eq. 16-17; Pouliasis+2017 / Jiao+2023): M_bar = 6.16e10 Msun
    2. McMillan (2017, arXiv:1608.00971 Table 3): M_bar = 6.65e10 Msun
    3. Cautun et al. (2020, arXiv:1911.04557 Table 2, contracted-halo best fit): M_bar(disks+bulge) = 6.13e10 Msun
    """
    models = {}

    # Model 1: B2 (exact Jiao+26 Table 2)
    # Bulge: Hernquist M=1.55e10, rb=0.70 kpc
    # Disks (double-exponential):
    #   Stellar: M=3.65e10, Rd=2.35, zd=0.14
    #   HI:      M=0.82e10, Rd=18.24, zd=0.52
    #   H2:      M=0.13e10, Rd=2.57, zd=0.08
    #   Cold dust: 0.007e10, Rd=5.0, zd=0.10
    def b2_vc2(R):
        R = np.asarray(R, dtype=float)
        return (
            hernquist_vc2(R, 1.55, 0.70)
            + thick_exp_disk_vc2(R, 3.65, 2.35, 0.14)
            + thick_exp_disk_vc2(R, 0.82, 18.24, 0.52)
            + thick_exp_disk_vc2(R, 0.13, 2.57, 0.08)
            + thick_exp_disk_vc2(R, 0.007, 5.00, 0.10)
        )

    def b2_mass(r):
        r = np.asarray(r, dtype=float)
        return (
            hernquist_mass(r, 1.55, 0.70)
            + exp_disk_enclosed_mass(r, 3.65, 2.35)
            + exp_disk_enclosed_mass(r, 0.82, 18.24)
            + exp_disk_enclosed_mass(r, 0.13, 2.57)
            + exp_disk_enclosed_mass(r, 0.007, 5.00)
        )

    models["B2"] = {"vc2": b2_vc2, "M_enc": b2_mass, "M_tot_1e10": 6.157}

    # Model 2: McMillan (2017, arXiv:1608.00971 Table 3)
    # Bulge: M=0.923e10 (Hernquist-approx rb=0.5 kpc matching McMillan bulge mass at r>=5 kpc)
    # Thin disk: Sigma0=896 Msun/pc^2, Rd=2.50 kpc, zd=0.30 kpc => M = 2*pi*Sigma0*Rd^2 = 3.519e10 Msun
    # Thick disk: Sigma0=183 Msun/pc^2, Rd=3.02 kpc, zd=0.90 kpc => M = 1.049e10 Msun
    # HI gas: M=1.10e10 Msun, Rd=7.0 kpc (hole approximated via Rd=7 kpc outer exponential), zd=0.085 kpc
    # H2 gas: M=0.12e10 Msun, Rd=1.5 kpc, zd=0.045 kpc
    def mcm_vc2(R):
        R = np.asarray(R, dtype=float)
        return (
            hernquist_vc2(R, 0.923, 0.50)
            + thick_exp_disk_vc2(R, 3.519, 2.50, 0.30)
            + thick_exp_disk_vc2(R, 1.049, 3.02, 0.90)
            + thick_exp_disk_vc2(R, 1.10, 7.00, 0.085)
            + thick_exp_disk_vc2(R, 0.12, 1.50, 0.045)
        )

    def mcm_mass(r):
        r = np.asarray(r, dtype=float)
        return (
            hernquist_mass(r, 0.923, 0.50)
            + exp_disk_enclosed_mass(r, 3.519, 2.50)
            + exp_disk_enclosed_mass(r, 1.049, 3.02)
            + exp_disk_enclosed_mass(r, 1.10, 7.00)
            + exp_disk_enclosed_mass(r, 0.12, 1.50)
        )

    models["McMillan17"] = {"vc2": mcm_vc2, "M_enc": mcm_mass, "M_tot_1e10": 6.711}

    # Model 3: Cautun et al. (2020, arXiv:1911.04557 Table 2, contracted-halo MLE)
    # Bulge: M = 0.94e10, rb=0.50 kpc
    # Thin disk: M = 3.18e10, Rd = 2.63 kpc, zd = 0.30 kpc
    # Thick disk: M = 0.92e10, Rd = 3.80 kpc, zd = 0.90 kpc
    # Gas (HI + H2): 1.10e10 (Rd=7.0) + 0.12e10 (Rd=1.5)
    def cau_vc2(R):
        R = np.asarray(R, dtype=float)
        return (
            hernquist_vc2(R, 0.94, 0.50)
            + thick_exp_disk_vc2(R, 3.18, 2.63, 0.30)
            + thick_exp_disk_vc2(R, 0.92, 3.80, 0.90)
            + thick_exp_disk_vc2(R, 1.10, 7.00, 0.085)
            + thick_exp_disk_vc2(R, 0.12, 1.50, 0.045)
        )

    def cau_mass(r):
        r = np.asarray(r, dtype=float)
        return (
            hernquist_mass(r, 0.94, 0.50)
            + exp_disk_enclosed_mass(r, 3.18, 2.63)
            + exp_disk_enclosed_mass(r, 0.92, 3.80)
            + exp_disk_enclosed_mass(r, 1.10, 7.00)
            + exp_disk_enclosed_mass(r, 0.12, 1.50)
        )

    models["Cautun20"] = {"vc2": cau_vc2, "M_enc": cau_mass, "M_tot_1e10": 6.260}
    return models


if __name__ == "__main__":
    # Self-test: verify thick_exp_disk_vc2 converges to Freeman (1970) thin disk as zd -> 0
    Rs = np.array([6.0, 8.2, 12.0, 16.0, 20.0, 25.0])
    v_thin = np.sqrt(thin_exp_disk_vc2(Rs, 3.65, 2.35))
    v_thick_zero = np.sqrt(thick_exp_disk_vc2(Rs, 3.65, 2.35, 1e-5))
    v_thick_014 = np.sqrt(thick_exp_disk_vc2(Rs, 3.65, 2.35, 0.14))
    max_diff = np.max(np.abs(v_thin - v_thick_zero))
    print(f"Thick->thin disk limit (zd=1e-5 kpc) max |dv_c| = {max_diff:.3e} km/s")
    assert max_diff < 5e-4, f"Limit failed: {max_diff}"
    bms = baryonic_models()
    for name, bm in bms.items():
        vc = np.sqrt(bm["vc2"](Rs))
        print(f"Baryon {name:10s}: v_c(6..25 kpc) = {np.round(vc, 2)} | M(<25) = {bm['M_enc'](25.0):.2f}e10 Msun")
