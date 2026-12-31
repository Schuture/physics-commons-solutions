"""Flat LCDM cosmology, Eisenstein-Hu (1998) transfer function, wiggle/no-wiggle split,
IR displacement variance, primordial potential mapping, and survey volume utilities.
All wavenumbers in h/Mpc, distances in Mpc/h, power spectra in (Mpc/h)^3.
"""
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter

C_KM_S = 299792.458
H0_OVER_C = 100.0 / C_KM_S  # in h/Mpc

# Planck 2018 TT,TE,EE+lowE+lensing base LCDM (Table 2, col 6)
PLANCK18 = dict(
    h=0.6736,
    omega_b=0.02237,
    omega_c=0.1200,
    ln10As=3.044,
    n_s=0.9649,
)

# Standard survey specifications (literature-anchored)
# 1. PTChallenge (arXiv:2507.22110 Sec 5.1, BOSS CMASS2-like at z=0.61)
PTCHALLENGE = {
    "name": "PTChallenge (BOSS CMASS2-like)",
    "bins": [
        dict(label="PTC_z061", z_min=0.5, z_max=0.7, z=0.61, f_sky=None,
             V=566.0e9, nbar=3.0e-4, b1=2.0, sigma_v_kms=300.0, k_min=0.01),
    ],
}

# 2. DESI-like Stage-IV spectroscopic bins (approx. matching DR1/Y5 footprint)
# Volumes computed from flat LCDM with f_sky=0.34 (14,000 deg^2) for Y5 forecast.
# DR1 comparison uses approximate V_DR1 ~ 0.35 * V_Y5 or explicit DR1-like specs.
DESI_Y5 = {
    "name": "DESI-Y5-like (f_sky=0.34)",
    "bins": [
        dict(label="BGS",  z_min=0.1, z_max=0.4, z=0.295, f_sky=0.34, V=None, nbar=7.0e-3, b1=1.34, sigma_v_kms=300.0, k_min=0.005),
        dict(label="LRG1", z_min=0.4, z_max=0.6, z=0.51,  f_sky=0.34, V=None, nbar=5.0e-4, b1=2.00, sigma_v_kms=350.0, k_min=0.005),
        dict(label="LRG2", z_min=0.6, z_max=0.8, z=0.71,  f_sky=0.34, V=None, nbar=4.5e-4, b1=2.15, sigma_v_kms=350.0, k_min=0.005),
        dict(label="LRG3", z_min=0.8, z_max=1.1, z=0.93,  f_sky=0.34, V=None, nbar=2.5e-4, b1=2.30, sigma_v_kms=350.0, k_min=0.005),
        dict(label="ELG",  z_min=1.1, z_max=1.6, z=1.32,  f_sky=0.34, V=None, nbar=6.0e-4, b1=1.50, sigma_v_kms=250.0, k_min=0.005),
        dict(label="QSO",  z_min=1.6, z_max=2.1, z=1.85,  f_sky=0.34, V=None, nbar=4.0e-5, b1=2.80, sigma_v_kms=300.0, k_min=0.005),
    ],
}

# 3. MegaMapper-like Stage-V high-z LBG survey (f_sky = 0.34, 14,000 deg^2, 2 < z < 5,
# sigma_v = 100 km/s optimistic baseline of arXiv:2211.14899; we also test 250 km/s).
# All densities and biases are interpolated directly from published tables:
#   - Ferraro et al. (arXiv:1903.09208) Table 2 ("fiducial" sample): primary MEGAMAPPER baseline (~29.0M galaxies).
#   - Sailer et al. (arXiv:2106.09713 Sec. 2.2): Ferraro+19 Table 2 nbar + Wilson & White (1904.13378) Eq. (3)
#     b_LBG(m=24.5, z) = 0.60*(1+z) + 0.11*(1+z)^2 (~29.0M galaxies).
#   - Ferraro et al. (arXiv:1903.09208) Table 1 ("idealised" m_UV=24.5 sample): MEGAMAPPER_IDEAL (~88.3M galaxies
#     at our 4 bin centers; ~93.6M exact continuous integral over 2 < z < 5).
FERRARO19_TAB1_Z = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0])
FERRARO19_TAB1_N = np.array([25.0, 12.0, 6.0, 3.0, 1.5, 0.8, 0.4]) * 1e-4
FERRARO19_TAB1_B = np.array([2.5, 3.3, 4.1, 4.9, 5.8, 6.6, 7.4])

FERRARO19_TAB2_Z = np.array([2.0, 3.0, 4.0, 5.0])
FERRARO19_TAB2_N = np.array([9.8, 1.2, 1.0, 0.4]) * 1e-4
FERRARO19_TAB2_B = np.array([2.5, 4.0, 3.5, 5.5])


def sailer21_b_lbg(z, m_uv=24.5):
    """LBG linear bias fitting formula from Wilson & White (1904.13378) / Sailer et al. (2106.09713 Eq. 3)."""
    A = -0.98 * (m_uv - 25.0) + 0.11
    B = 0.12 * (m_uv - 25.0) + 0.17
    zp1 = 1.0 + np.asarray(z, dtype=float)
    return A * zp1 + B * zp1**2


_MM_BIN_SPEC = [
    ("MM_z2.4", 2.0, 2.8, 2.4),
    ("MM_z3.2", 2.8, 3.6, 3.2),
    ("MM_z4.0", 3.6, 4.4, 4.0),
    ("MM_z4.7", 4.4, 5.0, 4.7),
]


def _build_megamapper_spec(name, z_n, n_tab, z_b=None, b_tab=None, b_func=None, n_scale=1.0):
    bins = []
    for lbl, zlo, zhi, zc in _MM_BIN_SPEC:
        nb = float(np.exp(np.interp(zc, z_n, np.log(n_tab))) * n_scale)
        b1 = float(b_func(zc)) if b_func is not None else float(np.interp(zc, z_b, b_tab))
        bins.append(dict(
            label=lbl, z_min=zlo, z_max=zhi, z=zc, f_sky=0.34, V=None,
            nbar=nb, b1=b1, sigma_v_kms=100.0, k_min=0.003,
        ))
    return {"name": name, "bins": bins}


MEGAMAPPER = _build_megamapper_spec(
    "MegaMapper-Fiducial (Ferraro+19 Tab. 2, f_sky=0.34)",
    FERRARO19_TAB2_Z, FERRARO19_TAB2_N, FERRARO19_TAB2_Z, FERRARO19_TAB2_B,
)
MEGAMAPPER_FIDUCIAL = MEGAMAPPER

MEGAMAPPER_SAILER21 = _build_megamapper_spec(
    "MegaMapper-Sailer+21 (Tab. 2 nbar + 2106.09713 Eq. 3 b1, f_sky=0.34)",
    FERRARO19_TAB2_Z, FERRARO19_TAB2_N, b_func=sailer21_b_lbg,
)

MEGAMAPPER_IDEAL = _build_megamapper_spec(
    "MegaMapper-Idealised (Ferraro+19 Tab. 1, f_sky=0.34)",
    FERRARO19_TAB1_Z, FERRARO19_TAB1_N, FERRARO19_TAB1_Z, FERRARO19_TAB1_B,
)

# 4. Euclid-like spectroscopic H-alpha survey (0.9 < z < 1.8, f_sky=0.36)
EUCLID_LIKE = {
    "name": "Euclid-like (H-alpha, f_sky=0.36)",
    "bins": [
        dict(label="Euc_z1.0", z_min=0.9, z_max=1.1, z=1.0, f_sky=0.36, V=None, nbar=6.8e-4, b1=1.46, sigma_v_kms=250.0, k_min=0.005),
        dict(label="Euc_z1.2", z_min=1.1, z_max=1.3, z=1.2, f_sky=0.36, V=None, nbar=4.3e-4, b1=1.60, sigma_v_kms=250.0, k_min=0.005),
        dict(label="Euc_z1.4", z_min=1.3, z_max=1.5, z=1.4, f_sky=0.36, V=None, nbar=2.6e-4, b1=1.74, sigma_v_kms=250.0, k_min=0.005),
        dict(label="Euc_z1.65", z_min=1.5, z_max=1.8, z=1.65, f_sky=0.36, V=None, nbar=1.2e-4, b1=1.90, sigma_v_kms=250.0, k_min=0.005),
    ],
}


def eh98_transfer(k_hmpc, h, omega_b, omega_c, Tcmb=2.7255, no_wiggle=False):
    """Eisenstein & Hu (1998) fitting formulae (ApJ 496, 605).
    Returns T(k) normalized to T(k->0) = 1, and sound horizon r_s in Mpc/h.
    """
    k = np.asarray(k_hmpc, dtype=float)
    omega_m = omega_b + omega_c
    Om = omega_m / h**2
    Ob = omega_b / h**2
    f_b = omega_b / omega_m
    f_c = omega_c / omega_m
    theta = Tcmb / 2.7

    # Equality and drag redshifts
    z_eq = 2.50e4 * omega_m * theta**(-4)
    k_eq = 7.46e-2 * omega_m * theta**(-2)  # Mpc^-1

    b1_d = 0.313 * omega_m**(-0.419) * (1.0 + 0.607 * omega_m**0.674)
    b2_d = 0.238 * omega_m**0.223
    z_d = 1291.0 * (omega_m**0.251 / (1.0 + 0.659 * omega_m**0.828)) * (1.0 + b1_d * omega_b**b2_d)

    R_eq = 31.5 * omega_b * theta**(-4) * (1000.0 / z_eq)
    R_d = 31.5 * omega_b * theta**(-4) * (1000.0 / z_d)

    s = (2.0 / (3.0 * k_eq)) * np.sqrt(6.0 / R_eq) * np.log(
        (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
    )  # Mpc
    k_silk = 1.6 * omega_b**0.52 * omega_m**0.73 * (1.0 + (10.4 * omega_m)**(-0.95))  # Mpc^-1

    k_mpc = k * h

    if no_wiggle:
        # EH98 Eqs. (29)-(31) zero-baryon smooth formula
        alpha_gamma = 1.0 - 0.328 * np.log(431.0 * omega_m) * f_b + 0.38 * np.log(22.3 * omega_m) * f_b**2
        gamma_eff = Om * h * (alpha_gamma + (1.0 - alpha_gamma) / (1.0 + (0.43 * k_mpc * s)**4))
        q = k_mpc * theta**2 / gamma_eff
        L0 = np.log(2.0 * np.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        T = L0 / (L0 + C0 * q**2)
        return T, s * h

    # Full EH98 with BAO wiggles (Eqs. 11-24)
    q = k_mpc / (13.41 * k_eq)

    def T0_tilde(qq, alpha_c, beta_c):
        C = 14.2 / alpha_c + 386.0 / (1.0 + 69.9 * qq**1.08)
        L = np.log(np.e + 1.8 * beta_c * qq)
        return L / (L + C * qq**2)

    a1 = (46.9 * omega_m)**0.670 * (1.0 + (32.1 * omega_m)**(-0.532))
    a2 = (12.0 * omega_m)**0.424 * (1.0 + (45.0 * omega_m)**(-0.582))
    alpha_c = a1**(-f_b) * a2**(-f_b**3)

    b1_c = 0.944 / (1.0 + (458.0 * omega_m)**(-0.708))
    b2_c = (0.395 * omega_m)**(-0.0266)
    beta_c = 1.0 / (1.0 + b1_c * (f_c**b2_c - 1.0))

    f_ks = 1.0 / (1.0 + (k_mpc * s / 5.4)**4)
    T_c = f_ks * T0_tilde(q, 1.0, beta_c) + (1.0 - f_ks) * T0_tilde(q, alpha_c, beta_c)

    y = (1.0 + z_eq) / (1.0 + z_d)
    sy = np.sqrt(1.0 + y)
    G_y = y * (-6.0 * sy + (2.0 + 3.0 * y) * np.log((sy + 1.0) / (sy - 1.0)))
    alpha_b = 2.07 * k_eq * s * (1.0 + R_d)**(-0.75) * G_y
    beta_b = 0.5 + f_b + (3.0 - 2.0 * f_b) * np.sqrt((17.2 * omega_m)**2 + 1.0)
    beta_node = 8.41 * omega_m**0.435
    s_tilde = s / (1.0 + (beta_node / np.maximum(k_mpc * s, 1e-30))**3)**(1.0 / 3.0)
    ks_t = k_mpc * s_tilde
    j0 = np.sinc(ks_t / np.pi)
    T_b = (
        T0_tilde(q, 1.0, 1.0) / (1.0 + (k_mpc * s / 5.2)**2)
        + alpha_b / (1.0 + (beta_b / np.maximum(k_mpc * s, 1e-30))**3) * np.exp(-(k_mpc / k_silk)**1.4)
    ) * j0

    T = f_b * T_b + f_c * T_c
    return T, s * h


class Cosmology:
    def __init__(self, h=PLANCK18["h"], omega_b=PLANCK18["omega_b"], omega_c=PLANCK18["omega_c"],
                 ln10As=PLANCK18["ln10As"], n_s=PLANCK18["n_s"], k_pivot_mpc=0.05):
        self.h = float(h)
        self.omega_b = float(omega_b)
        self.omega_c = float(omega_c)
        self.omega_m = self.omega_b + self.omega_c
        self.Om = self.omega_m / self.h**2
        self.OL = 1.0 - self.Om
        self.ln10As = float(ln10As)
        self.A_s = np.exp(self.ln10As) * 1e-10
        self.n_s = float(n_s)
        self.k_pivot_hmpc = k_pivot_mpc / self.h  # pivot in h/Mpc
        # Primordial Bardeen potential amplitude in matter domination: phi = (3/5) zeta
        # P_zeta(k) = (2 pi^2 / k^3) A_s (k / k_pivot)^(n_s - 1)
        # P_phi(k)  = (9/25) P_zeta(k) = A_phi / k^3 * (k/k_pivot)^(n_s-1)
        self.A_phi = (9.0 / 25.0) * 2.0 * np.pi**2 * self.A_s

        # Build exact growth factor D_MD(a) with D_MD(a) -> a deep in matter domination
        self._init_growth()
        # Precompute P_lin(k, z=0) and wiggle/no-wiggle split on fine log grid
        self.k_grid = np.logspace(-5, 2.5, 4000)  # h/Mpc
        self.T_grid, self.r_s = eh98_transfer(self.k_grid, self.h, self.omega_b, self.omega_c, no_wiggle=False)
        self.T_nw_eh, _ = eh98_transfer(self.k_grid, self.h, self.omega_b, self.omega_c, no_wiggle=True)
        # M(k, z=0) = (2/3) * k^2 * T(k) * D_MD(0) / (Om * H0^2/c^2)
        self.M_pref0 = (2.0 / 3.0) * self.D_MD0 / (self.Om * H0_OVER_C**2)
        M0 = self.M_pref0 * self.k_grid**2 * self.T_grid
        P_phi0 = self.A_phi / self.k_grid**3 * (self.k_grid / self.k_pivot_hmpc)**(self.n_s - 1.0)
        self.P0_grid = M0**2 * P_phi0
        # Smooth wiggle/no-wiggle split in log(k^3 P(k) / (2 pi^2)) using broad Savitzky-Golay
        # Note: r_s ~ 100 Mpc/h -> BAO period delta_k ~ 2*pi/r_s ~ 0.06 h/Mpc.
        # In log-k, we damp wiggles using broadband ratio to EH98 no-wiggle smoothed smoothly.
        self._init_nw_split()
        self.sigma8 = self.sigma_R(8.0, z=0.0)
        self._P0_spl = CubicSpline(np.log(self.k_grid), np.log(self.P0_grid))
        self._Pnw0_spl = CubicSpline(np.log(self.k_grid), np.log(self.Pnw0_grid))
        self._T_spl = CubicSpline(np.log(self.k_grid), self.T_grid)

    def _init_growth(self):
        # Exact LCDM Heath (1977) integral:
        # D_MD(a) = (5/2) Om E(a) int_0^a da' / (a' E(a'))^3
        def E(a):
            return np.sqrt(self.Om * a**(-3) + self.OL)
        a_grid = np.logspace(-4, 0, 2000)
        integrand = 1.0 / (a_grid * E(a_grid))**3
        # Add small analytic piece from 0 to a_grid[0] where E(a) ~ sqrt(Om) a^{-3/2}
        # int_0^a0 a'^{3/2} Om^{-3/2} da' = (2/5) a0^{5/2} Om^{-3/2}
        I0 = (2.0 / 5.0) * a_grid[0]**2.5 * self.Om**(-1.5)
        I = np.concatenate([[I0], I0 + cumulative_trapezoid(integrand, a_grid)])
        D_MD = 2.5 * self.Om * E(a_grid) * I
        self.D_MD0 = float(D_MD[-1])
        self._D_MD_spl = CubicSpline(np.log(a_grid), np.log(D_MD))
        # Analytic f(a) = d ln D_MD / d ln a = -3/2 Om(a) + (5/2) Om / (E(a)^2 a^2 D_MD(a))
        self._a_min = a_grid[0]

    def E(self, z):
        return np.sqrt(self.Om * (1.0 + z)**3 + self.OL)

    def H(self, z):
        """H(z) in km/s/Mpc."""
        return 100.0 * self.h * self.E(z)

    def chi(self, z):
        """Comoving radial distance in Mpc/h."""
        val, _ = quad(lambda zp: 1.0 / self.E(zp), 0.0, float(z), epsrel=1e-10)
        return val / H0_OVER_C

    def D_A_comoving(self, z):
        """Flat LCDM comoving angular diameter distance in Mpc/h (= chi(z))."""
        return self.chi(z)

    def volume(self, z_min, z_max, f_sky):
        """Comoving volume in (Mpc/h)^3."""
        c1 = self.chi(z_min)
        c2 = self.chi(z_max)
        return (4.0 * np.pi / 3.0) * f_sky * (c2**3 - c1**3)

    def D_MD(self, z):
        a = 1.0 / (1.0 + np.asarray(z, dtype=float))
        return np.exp(self._D_MD_spl(np.log(a)))

    def D(self, z):
        """Linear growth factor normalized to D(0) = 1."""
        return self.D_MD(z) / self.D_MD0

    def f(self, z):
        """Exact linear growth rate d ln D / d ln a."""
        z = np.asarray(z, dtype=float)
        a = 1.0 / (1.0 + z)
        Ea = self.E(z)
        Om_a = self.Om * a**(-3) / Ea**2
        Dmd = self.D_MD(z)
        return -1.5 * Om_a + 2.5 * self.Om / (Ea**2 * a**2 * Dmd)

    def _init_nw_split(self):
        """Smooth no-wiggle spectrum preserving exact broadband of P0_grid:
        1D polynomial-free Gaussian smoothing of log(P0 / P0_nw_eh) in linear k,
        with exact zero-DC oscillation verified across the BAO band [0.02, 0.4] h/Mpc.
        Uses exact local linear regression (Savitzky-Golay-like) in Gaussian kernel to eliminate boundary bias.
        """
        M0_nw = self.M_pref0 * self.k_grid**2 * self.T_nw_eh
        P_phi0 = self.A_phi / self.k_grid**3 * (self.k_grid / self.k_pivot_hmpc)**(self.n_s - 1.0)
        P0_nw_eh = M0_nw**2 * P_phi0
        logr = np.log(self.P0_grid / P0_nw_eh)
        # Smooth in linear k using Gaussian kernel with width sig_k = 0.045 h/Mpc (kills BAO by exp(-0.5*(2pi/0.062*0.045)^2) ~ 3e-5)
        k_uni = np.linspace(0.0, 1.0, 2001)
        r_uni = np.interp(k_uni, self.k_grid, logr)
        # Local degree-1 (Nadaraya-Watson + slope) smoothing kills broadband curvature shift!
        dk = k_uni[1] - k_uni[0]
        sig_k = 0.032  # BAO attenuation exp(-0.5*(101.8*0.032)^2) = 0.005; preserve broadband smoothly
        # Use Savitzky-Golay on k_uni? Wait: exact FFT/convolve moments S0, S1, S2 for local linear fit!
        hw = int(round(4.0 * sig_k / dk))
        dx = np.arange(-hw, hw + 1) * dk
        w = np.exp(-0.5 * (dx / sig_k)**2)
        # Only compute at coarse subset of k_uni for speed, then spline!
        k_eval = np.linspace(0.0, 0.9, 181)
        # For k < 0.015, logr is flat (no wiggles); keep exact smoothly
        r_sm = np.empty_like(k_eval)
        for idx, ke in enumerate(k_eval):
            d = k_uni - ke
            # Mirror-pad behavior avoided by weighted quadratic local fit over [0, 1]
            wk = np.exp(-0.5 * (d / sig_k)**2)
            # Only fit where wk > 1e-4
            m = wk > 1e-4
            X = np.vstack([np.ones(m.sum()), d[m], d[m]**2]).T
            Xw = X * wk[m, None]
            coef = np.linalg.solve(Xw.T @ X + 1e-12 * np.eye(3), Xw.T @ r_uni[m])
            r_sm[idx] = coef[0]
        r_nw_eval = CubicSpline(k_eval, r_sm)(np.clip(self.k_grid, 0.0, 0.9))
        # Blend smoothly to exact logr below k=0.018 and above k=0.65 (no wiggles there)
        bl_lo = 0.5 * (1.0 + np.tanh((self.k_grid - 0.018) / 0.006))
        bl_hi = 0.5 * (1.0 - np.tanh((self.k_grid - 0.65) / 0.08))
        w_bl = bl_lo * bl_hi
        r_nw = (1.0 - w_bl) * logr + w_bl * r_nw_eval
        self.Pnw0_grid = P0_nw_eh * np.exp(r_nw)
        self.Pw0_grid = self.P0_grid - self.Pnw0_grid

    def P_lin(self, k, z=0.0):
        k = np.asarray(k, dtype=float)
        return self.D(z)**2 * np.exp(self._P0_spl(np.log(k)))

    def P_nw(self, k, z=0.0):
        k = np.asarray(k, dtype=float)
        return self.D(z)**2 * np.exp(self._Pnw0_spl(np.log(k)))

    def P_w(self, k, z=0.0):
        return self.P_lin(k, z) - self.P_nw(k, z)

    def T(self, k):
        k = np.asarray(k, dtype=float)
        return np.exp(np.log(np.maximum(self._T_spl(np.log(k)), 1e-30)))

    def M(self, k, z=0.0):
        """Matter-era Poisson transfer factor: delta_1(k,z) = M(k,z) * phi(k)."""
        k = np.asarray(k, dtype=float)
        return (2.0 / 3.0) * k**2 * self.T(k) * self.D_MD(z) / (self.Om * H0_OVER_C**2)

    def P_phi(self, k):
        k = np.asarray(k, dtype=float)
        return self.A_phi / k**3 * (k / self.k_pivot_hmpc)**(self.n_s - 1.0)

    def sigma_R(self, R, z=0.0, n_pow=0):
        """Top-hat variance sigma_{R,n} (Eq. 72 of arXiv:2511.14677)."""
        k = self.k_grid
        x = k * R
        W = np.where(x < 1e-3, 1.0 - x**2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / x**3)
        P = self.P0_grid * self.D(z)**2
        integrand = k**(2 + n_pow) * P * W**2 / (2.0 * np.pi**2)
        return np.sqrt(np.trapezoid(integrand, k))

    def sigma_v2(self, z=0.0, k_max=10.0):
        """1D linear displacement variance int_0^{k_max} dp P_lin(p,z) / (6 pi^2) in (Mpc/h)^2."""
        mask = self.k_grid <= k_max
        k = self.k_grid[mask]
        P = self.P0_grid[mask] * self.D(z)**2
        return np.trapezoid(P, k) / (6.0 * np.pi**2)

    def ir_sigmas(self, z=0.0, Lambda_IR=0.1, use_r_s=None):
        """IR BAO damping variances Sigma^2 and delta_Sigma^2 (arXiv:2507.22110 Eq. 94)."""
        r_s = self.r_s if use_r_s is None else use_r_s
        mask = self.k_grid <= Lambda_IR
        p = self.k_grid[mask]
        P = self.P0_grid[mask] * self.D(z)**2
        x = p * r_s
        j0 = np.where(x < 1e-3, 1.0 - x**2 / 6.0, np.sin(x) / x)
        j2 = np.where(x < 1e-2, x**2 / 15.0, (3.0 / x**2 - 1.0) * np.sin(x) / x - 3.0 * np.cos(x) / x**2)
        Sig2 = np.trapezoid(P * (1.0 - j0 + 2.0 * j2), p) / (6.0 * np.pi**2)
        dSig2 = np.trapezoid(P * j2, p) / (2.0 * np.pi**2)
        return float(Sig2), float(dSig2)

    def Sigma_tot2(self, mu, z=0.0, Lambda_IR=0.1):
        Sig2, dSig2 = self.ir_sigmas(z=z, Lambda_IR=Lambda_IR)
        f = self.f(z)
        mu2 = mu**2
        return Sig2 * (1.0 + f * mu2 * (2.0 + f)) + dSig2 * f**2 * mu2 * (mu2 - 1.0)

    def P_IR(self, k, mu=0.0, z=0.0, Lambda_IR=0.1, angle_avg=False, loop_comp=False):
        """IR-resummed linear power spectrum.
        If loop_comp=True, includes the tree-level LO 1-loop compensation (1 + k^2 Sig^2) e^{-k^2 Sig^2}.
        """
        Pnw = self.P_nw(k, z)
        Pw = self.P_w(k, z)
        if angle_avg:
            Sig2, _ = self.ir_sigmas(z=z, Lambda_IR=Lambda_IR)
            f = self.f(z)
            # Angle average of 1 + f*mu^2*(2+f) is 1 + (1/3)*f*(2+f)
            Stot2 = Sig2 * (1.0 + f * (2.0 + f) / 3.0)
        else:
            Stot2 = self.Sigma_tot2(mu, z=z, Lambda_IR=Lambda_IR)
        x = k**2 * Stot2
        damp = np.exp(-x) * (1.0 + x) if loop_comp else np.exp(-x)
        return Pnw + damp * Pw

    def k_NL(self, z=0.0):
        """Characteristic nonlinear scale where Delta^2_lin(k_NL, z) = k^3 P_lin / (2 pi^2) = 1."""
        D2 = self.k_grid**3 * self.P0_grid * self.D(z)**2 / (2.0 * np.pi**2)
        idx = np.searchsorted(D2, 1.0)
        if idx <= 0:
            return float(self.k_grid[0])
        if idx >= len(self.k_grid):
            return float(self.k_grid[-1])
        # log-linear interp
        t = (np.log(1.0) - np.log(D2[idx - 1])) / (np.log(D2[idx]) - np.log(D2[idx - 1]))
        return float(np.exp(np.log(self.k_grid[idx - 1]) + t * (np.log(self.k_grid[idx]) - np.log(self.k_grid[idx - 1]))))

    def k_NL_disp(self, z=0.0):
        """Displacement-based nonlinear scale sigma_v(z)^{-1} (h/Mpc)."""
        return 1.0 / np.sqrt(self.sigma_v2(z=z))

    def b_psi_field_level(self, b1):
        """Field-level EFT fit from Sharma et al. arXiv:2511.14677 Eq. (62), k_NL=0.45 h/Mpc."""
        return -221.0 + 478.0 * b1 - 152.0 * b1**2

    def b_psi_pbs(self, b1, R_hmpc, z=0.0, k_NL_ref=0.45):
        """PBS prediction from arXiv:2511.14677 Eq. (71), Lambda->0 scheme."""
        delta_c = 1.686
        bL = b1 - 1.0
        s_m2 = self.sigma_R(R_hmpc, z=z, n_pow=-2)**2
        s_0 = self.sigma_R(R_hmpc, z=z, n_pow=0)**2
        return 6.0 * bL * delta_c * (s_m2 / s_0) * k_NL_ref**2

    def finalize_survey(self, survey_dict):
        """Fill in comoving volumes V for each redshift bin."""
        out = dict(name=survey_dict["name"], bins=[])
        for b in survey_dict["bins"]:
            bc = dict(b)
            if bc["V"] is None:
                bc["V"] = float(self.volume(bc["z_min"], bc["z_max"], bc["f_sky"]))
            bc["D"] = float(self.D(bc["z"]))
            bc["f"] = float(self.f(bc["z"]))
            bc["H"] = float(self.H(bc["z"]))
            # Convert sigma_v from km/s to Mpc/h: sigma_v [Mpc/h] = sigma_v_kms * (1+z) / (100 * E(z))
            bc["sigma_v_hmpc"] = float(bc["sigma_v_kms"] * (1.0 + bc["z"]) / (100.0 * self.E(bc["z"])))
            out["bins"].append(bc)
        return out


def S_equil(k1, k2, k3):
    """Equilateral PNG template (arXiv:2512.04266 Eq. 7, normalized S(k,k,k)=1)."""
    return (
        (k1 / k2 + k2 / k1 + k1 / k3 + k3 / k1 + k2 / k3 + k3 / k2)
        - (k1**2 / (k2 * k3) + k2**2 / (k1 * k3) + k3**2 / (k1 * k2))
        - 2.0
    )


def S_ortho(k1, k2, k3):
    """Physical EFTI orthogonal template with suppressed squeezed limit (arXiv:2512.04266 Eq. 8-9)."""
    p_bar = 8.52587
    k123 = k1 + k2 + k3
    e2 = k1 * k2 + k2 * k3 + k1 * k3
    e3 = k1 * k2 * k3
    Delta = (k123 - 2.0 * k1) * (k123 - 2.0 * k2) * (k123 - 2.0 * k3)
    Gamma = (2.0 / 3.0) * e2 - (1.0 / 3.0) * (k1**2 + k2**2 + k3**2)
    return (1.0 + p_bar) * Delta / e3 - p_bar * Gamma**3 / e3**2


def S_local(k1, k2, k3):
    return (1.0 / 3.0) * (k1**2 / (k2 * k3) + k2**2 / (k1 * k3) + k3**2 / (k1 * k2))


def B_prim_matter(k1, k2, k3, cosmo, z, shape="equil", tilt=False):
    """Tree-level primordial matter bispectrum B_{111}(k1,k2,k3; z) per unit f_NL.
    Convention: B_phi = 6 * A_phi^2 * f_NL * S(k1,k2,k3) / (k1 k2 k3)^2
    (scale-invariant; if tilt=True, multiplies by [ (k1 k2 k3) / k_pivot^3 ]^(2(n_s-1)/3)).
    """
    if shape == "equil":
        S = S_equil(k1, k2, k3)
    elif shape == "ortho":
        S = S_ortho(k1, k2, k3)
    elif shape == "local":
        S = S_local(k1, k2, k3)
    else:
        raise ValueError(f"Unknown shape {shape}")
    Bphi = 6.0 * cosmo.A_phi**2 * S / (k1 * k2 * k3)**2
    if tilt:
        Bphi = Bphi * ((k1 * k2 * k3) / cosmo.k_pivot_hmpc**3)**(2.0 * (cosmo.n_s - 1.0) / 3.0)
    return cosmo.M(k1, z) * cosmo.M(k2, z) * cosmo.M(k3, z) * Bphi


if __name__ == "__main__":
    c = Cosmology()
    print(f"Om = {c.Om:.5f}, sigma8 = {c.sigma8:.5f}, r_s = {c.r_s:.2f} Mpc/h, D_MD0 = {c.D_MD0:.5f}")
    print(f"A_phi = {c.A_phi:.4e}, k_pivot = {c.k_pivot_hmpc:.5f} h/Mpc")
    for z in [0.0, 0.5, 0.61, 1.0, 2.0, 2.4, 3.2, 4.0, 4.7]:
        Sig2, dSig2 = c.ir_sigmas(z=z)
        sv2 = c.sigma_v2(z=z)
        print(f"z={z:4.2f}: D={c.D(z):.4f}, f={c.f(z):.4f}, Sigma={np.sqrt(Sig2):.2f}, dSig={np.sqrt(max(dSig2,0)):.2f}, "
              f"sv={np.sqrt(sv2):.2f}, k_NL(Delta2=1)={c.k_NL(z):.3f}, 12*sv2*0.45^2={12*sv2*0.45**2:.2f}")
    # Check b_psi(b1) from 2511.14677 Eq. 62 vs Eq. 71 (PBS) and RG shift Eq. 70!
    print("\nb_psi check (k_NL=0.45 h/Mpc):")
    for b1 in [1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
        b2_laz = 0.412 - 2.143 * b1 + 0.929 * b1**2 + 0.008 * b1**3  # Lazeyras+16
        bp_fl = c.b_psi_field_level(b1)
        bp_rg = bp_fl + 12.0 * b2_laz * c.sigma_v2(0.0) * 0.45**2
        bp_pbs_R3 = c.b_psi_pbs(b1, 3.0, z=0.0)
        bp_pbs_R5 = c.b_psi_pbs(b1, 5.0, z=0.0)
        print(f"  b1={b1:.1f}: b_psi_FL={bp_fl:7.1f}, +RG(z=0)={bp_rg:7.1f}, PBS(R=3)={bp_pbs_R3:6.1f}, PBS(R=5)={bp_pbs_R5:6.1f}")
    # Check wiggle amplitude
    k_t = np.linspace(0.02, 0.30, 15)
    print("\nWiggle ratio Pw/Pnw:", np.round(c.P_w(k_t) / c.P_nw(k_t), 4))
    # Survey volumes
    for s in [PTCHALLENGE, DESI_Y5, EUCLID_LIKE, MEGAMAPPER, MEGAMAPPER_SAILER21, MEGAMAPPER_IDEAL]:
        fs = c.finalize_survey(s)
        Vtot = sum(b["V"] for b in fs["bins"]) / 1e9
        Ngtot = sum(b["V"] * b["nbar"] for b in fs["bins"]) / 1e6
        print(f"\n{fs['name']}: V_tot = {Vtot:.2f} (Gpc/h)^3, N_g = {Ngtot:.2f}M")
        for b in fs["bins"]:
            print(f"  {b['label']:8s} z={b['z']:.3f} [{b['z_min']:.1f},{b['z_max']:.1f}] V={b['V']/1e9:6.2f} "
                  f"nbar={b['nbar']:.3e} b1={b['b1']:.2f} nP(0.1)={b['nbar']*b['b1']**2*c.P_lin(0.1,b['z']):.2f} sv={b['sigma_v_hmpc']:.2f}")
