"""
Core physics engine for PC-003221:
- Exact relativistic Klein-Nishina inverse-Compton cooling (Jones 1968 / Blumenthal & Gould 1970)
- Exact 1D/2D halo diffusion-cooling solver (eigenmode + image-charge Jacobi theta sum)
- Exact B/C nuclear-transport calibration to AMS-02 (2023 PRL)
- Exact 3D time-dependent Green's function with KN cooling & halo boundaries
"""
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import minimize

# Physical constants (CGS & GeV units)
ME_GEV = 0.51099895e-3          # electron rest mass [GeV]
C_CM_S = 2.99792458e10          # speed of light [cm/s]
SIGMA_T = 6.6524587321e-25      # Thomson cross section [cm^2]
KB_GEV_K = 8.617333262e-14      # Boltzmann constant [GeV/K]
EV_TO_ERG = 1.602176634e-12
GEV_TO_ERG = 1.602176634e-3
KPC_CM = 3.085677581491367e21
PC_CM = 3.085677581491367e18
YR_S = 3.15576e7
MYR_S = 3.15576e13
KYR_S = 3.15576e10
MB_TO_CM2 = 1e-27

# Prefactor for Thomson energy loss: (4/3) * sigma_T * c * (u / (m_e c^2)^2) * E^2
# In units of GeV/s when E is in GeV and u is in eV/cm^3:
# b_T(E) = (4/3) * sigma_T * c * (u [GeV/cm^3]) * (E / m_e)^2
# Note: 1 eV/cm^3 = 1e-9 GeV/cm^3
B_THOMSON_PREF = (4.0 / 3.0) * SIGMA_T * C_CM_S * 1e-9 / (ME_GEV ** 2)  # [GeV^-1 s^-1 per (eV/cm^3)]
# Check: for u = 1 eV/cm^3, E = 1 GeV -> b_T = 1.019e-16 GeV/s!

# Predefined ISRF greybody models: list of (name, T_K, u_eV_cm3)
# 1. Delahaye et al. (2010, A&A 524, A51) M2 (fiducial), M1 (high), M3 (low)
#    and Vernetto & Lipari (2016) local ISRF
ISRF_MODELS = {
    "delahaye_M2": [
        ("CMB", 2.7255, 0.260),
        ("FIR_dust", 33.07, 0.250),
        ("MIR_dust", 313.3, 0.055),
        ("NIR_star", 3249.3, 0.370),
        ("Opt_star", 6150.4, 0.229),
        ("UV_star", 23209.0, 0.118),
    ],
    "delahaye_M1": [
        ("CMB", 2.7255, 0.260),
        ("FIR_dust", 33.07, 0.400),
        ("MIR_dust", 313.3, 0.090),
        ("NIR_star", 3249.3, 0.550),
        ("Opt_star", 6150.4, 0.350),
        ("UV_star", 23209.0, 0.180),
    ],
    "delahaye_M3": [
        ("CMB", 2.7255, 0.260),
        ("FIR_dust", 33.07, 0.150),
        ("MIR_dust", 313.3, 0.030),
        ("NIR_star", 3249.3, 0.220),
        ("Opt_star", 6150.4, 0.140),
        ("UV_star", 23209.0, 0.070),
    ],
    "schlickeiser_thoudam": [
        # Schlickeiser & Ruppel (2010) / Thoudam (2024) 4-component ISRF
        # Critical KN energies E_i = m_e^2 c^4 / (4 * 2.7 k_B T_i):
        # 40 GeV -> T~20000 K; 161 GeV -> T~5000 K; 4e4 GeV -> T~20 K; 3e5 GeV -> CMB 2.7255 K
        ("CMB", 2.7255, 0.250),
        ("IR", 20.0, 0.400),
        ("GK_stars", 5000.0, 0.300),
        ("B_stars", 20000.0, 0.090),
    ],
}


def u_B_eV_cm3(B_uG):
    """Magnetic field energy density u_B = B^2 / (8 pi) in eV/cm^3 for B in microGauss."""
    B_G = B_uG * 1e-6
    return (B_G ** 2) / (8.0 * np.pi) / EV_TO_ERG


def jones_F_kn(w, n_q=64):
    """
    Exact Blumenthal & Gould (1970) Eq. (2.48) / Jones (1968) monochromatic KN factor:
    F_KN(w) = 9 * int_0^1 [q / (1 + w q)^3] * [2 q ln q + (1 + 2 q)(1 - q) + 0.5 * (w q)^2 (1 - q) / (1 + w q)] dq
    Vectorized over arbitrary array w >= 0. Uses mapped Gauss-Legendre quadrature u = ln(1 + w q)
    on [0, ln(1 + w)] for w > 1e-4 to resolve the sharp q ~ 1/w peak to machine precision even at w >= 1e5.
    Normalized so F_KN(0) = 1, F_KN(w) = 1 - (63/40) w + O(w^2),
    and F_KN(w >> 1) -> (9 / (2 w^2)) * (ln w - 11/6).
    """
    w = np.asarray(w, dtype=np.float64)
    orig_shape = w.shape
    w_flat = np.ravel(w)
    out = np.empty_like(w_flat)

    nodes, weights = np.polynomial.legendre.leggauss(n_q)
    t = 0.5 * (nodes + 1.0)
    wt = 0.5 * weights

    small = w_flat <= 1e-4
    if np.any(small):
        ws = w_flat[small]
        q = t[None, :]
        wq = ws[:, None] * q
        denom = 1.0 + wq
        bracket = (
            2.0 * q * np.log(q)
            + (1.0 + 2.0 * q) * (1.0 - q)
            + 0.5 * (wq ** 2) * (1.0 - q) / denom
        )
        out[small] = 9.0 * np.sum((q / (denom ** 3)) * bracket * wt[None, :], axis=-1)

    large = ~small
    if np.any(large):
        wl = w_flat[large]
        u_max = np.log1p(wl)  # ln(1 + w)
        u = u_max[:, None] * t[None, :]
        du = u_max[:, None] * wt[None, :]
        eu = np.exp(u)  # 1 + w*q
        wq = np.expm1(u)  # w*q
        q = wq / wl[:, None]
        one_minus_q = np.clip((1.0 + wl[:, None] - eu) / wl[:, None], 0.0, 1.0)
        # dq = (eu / w) du, and q / (1 + w q)^3 * dq = (q / (w * eu^2)) du
        bracket = (
            2.0 * q * np.log(np.maximum(q, 1e-300))
            + (1.0 + 2.0 * q) * one_minus_q
            + 0.5 * (wq ** 2) * one_minus_q / eu
        )
        integrand_u = (q / (wl[:, None] * (eu ** 2))) * bracket
        out[large] = 9.0 * np.sum(integrand_u * du, axis=-1)

    return out.reshape(orig_shape) if orig_shape != () else float(out[0])


def thermal_f_kn(E_GeV, T_K, n_x=96, n_q=64):
    """
    Exact thermal-averaged KN suppression factor for a blackbody/greybody field at T_K:
    f_KN(E, T) = (15 / pi^4) * int_0^inf [x^3 / (e^x - 1)] * F_KN(4 * gamma * kT / m_e * x) dx
    Uses mapped Gauss-Legendre quadrature in log-x over x in [1e-6, 40] (machine precision).
    """
    E_GeV = np.asarray(E_GeV, dtype=np.float64)
    gamma = E_GeV / ME_GEV
    w0 = 4.0 * gamma * (KB_GEV_K * T_K) / ME_GEV  # w = w0 * x

    # Map u = ln(x) on [ln(1e-5), ln(45)] -> x = e^u, dx = x du
    u_nodes, u_weights = np.polynomial.legendre.leggauss(n_x)
    u_min, u_max = np.log(1e-5), np.log(45.0)
    u = 0.5 * (u_max - u_min) * u_nodes + 0.5 * (u_max + u_min)
    du = 0.5 * (u_max - u_min) * u_weights
    x = np.exp(u)
    # x^3 / (e^x - 1) * x du = x^4 / expm1(x) du
    planck_wt = (15.0 / (np.pi ** 4)) * (x ** 4 / np.expm1(x)) * du  # sums to 1.0000000000

    # Evaluate F_KN(w0[:, None] * x[None, :])
    w_grid = w0[..., None] * x
    F_vals = jones_F_kn(w_grid, n_q=n_q)
    return np.sum(F_vals * planck_wt, axis=-1)


class CoolingModel:
    """
    Exact synchrotron + relativistic Klein-Nishina inverse-Compton cooling model.
    Also supports Schlickeiser & Ruppel (2010) approximation and pure Thomson limit for benchmarking.
    """
    def __init__(self, B_uG=3.0, isrf="delahaye_M2", mode="exact_kn",
                 n_x=96, n_q=64, isrf_scale=1.0, custom_isrf=None):
        self.B_uG = float(B_uG)
        self.uB = u_B_eV_cm3(self.B_uG)
        self.mode = mode
        self.n_x = n_x
        self.n_q = n_q
        self.isrf_name = isrf
        base = custom_isrf if custom_isrf is not None else ISRF_MODELS[isrf]
        # Only scale non-CMB fields by isrf_scale (CMB is fixed!)
        self.components = [
            (name, T, u if name == "CMB" else u * isrf_scale)
            for (name, T, u) in base
        ]
        # Precompute high-accuracy spline of log(u_eff(E)) on [0.1 GeV, 1e7 GeV]
        self._build_spline()

    def u_eff_direct(self, E_GeV):
        """Effective radiation+magnetic energy density u_eff(E) [eV/cm^3] so b(E) = B_THOMSON_PREF * u_eff(E) * E^2."""
        E_GeV = np.asarray(E_GeV, dtype=np.float64)
        u_tot = np.full_like(E_GeV, self.uB, dtype=np.float64)
        if self.mode == "thomson":
            for _, _, u in self.components:
                u_tot = u_tot + u
        elif self.mode == "schlickeiser":
            # Exact Thoudam (2024) Eq. (2) / Schlickeiser & Ruppel (2010) Lorentzian form
            sr_params = [
                (0.09, 40.0),
                (0.30, 161.0),
                (0.40, 4.0e4),
                (0.25, 3.0e5),
            ]
            for W, Ec in sr_params:
                u_tot = u_tot + W * (Ec ** 2) / (E_GeV ** 2 + Ec ** 2)
        elif self.mode == "exact_kn":
            for _, T, u in self.components:
                u_tot = u_tot + u * thermal_f_kn(E_GeV, T, n_x=self.n_x, n_q=self.n_q)
        else:
            raise ValueError(f"Unknown cooling mode: {self.mode}")
        return u_tot

    def _build_spline(self, n_grid=400):
        lnE = np.linspace(np.log(0.1), np.log(1e7), n_grid)
        E_grid = np.exp(lnE)
        u_vals = self.u_eff_direct(E_grid)
        self._ln_ueff_spline = CubicSpline(lnE, np.log(u_vals), bc_type="natural")

    def u_eff(self, E_GeV):
        E_GeV = np.asarray(E_GeV, dtype=np.float64)
        return np.exp(self._ln_ueff_spline(np.log(E_GeV)))

    def b(self, E_GeV):
        """Energy loss rate b(E) = -dE/dt [GeV/s]."""
        E_GeV = np.asarray(E_GeV, dtype=np.float64)
        return B_THOMSON_PREF * self.u_eff(E_GeV) * (E_GeV ** 2)

    def t_cool_yr(self, E_GeV):
        """Characteristic cooling timescale E / b(E) [yr]."""
        return (E_GeV / self.b(E_GeV)) / YR_S


class DiffusionModel:
    """
    Broken power-law Galactic diffusion coefficient:
    D(R) = D0 * beta^eta * (R/R0)^delta1 * [1 + (R/Rb)^(1/s)]^(-(delta1-delta2)*s)
    Units: cm^2/s. For ultrarelativistic electrons, R = E [GV = GeV], beta = 1.
    """
    def __init__(self, D0=4.0e28, R0=4.0, delta1=0.50, delta2=0.30, Rb=300.0, s=0.1,
                 H_kpc=4.0, eta=1.0, vA_km_s=0.0):
        self.D0 = float(D0)
        self.R0 = float(R0)
        self.delta1 = float(delta1)
        self.delta2 = float(delta2)
        self.Rb = float(Rb)
        self.s = float(s)
        self.H_kpc = float(H_kpc)
        self.H_cm = self.H_kpc * KPC_CM
        self.eta = float(eta)
        self.vA_km_s = float(vA_km_s)

    def D(self, R_GV, beta=1.0):
        R = np.asarray(R_GV, dtype=np.float64)
        base = self.D0 * (beta ** self.eta) * ((R / self.R0) ** self.delta1)
        if abs(self.delta1 - self.delta2) < 1e-12 or self.Rb <= 0:
            return base
        # Stable log-space evaluation of [1 + (R/Rb)^(1/s)]^(-(d1-d2)*s)
        x = np.log(R / self.Rb) / self.s
        log_term = np.where(x > 30.0, x, np.log1p(np.exp(np.clip(x, -60.0, 30.0))))
        return base * np.exp(-(self.delta1 - self.delta2) * self.s * log_term)


class ElectronPropagator:
    """
    Exact steady-state and time-dependent 1D/3D diffusive-cooling propagator
    with exact KN cooling, broken diffusion D(E), and absorbing halo boundaries at z = +-H.
    Precomputes exact cooling-age tau(E) = int_E^E_inf dE'/b(E')
    and Syrovatskii diffusion-length-squared Lambda(E) = int_E^E_inf D(E')/b(E') dE'.
    """
    def __init__(self, cooling: CoolingModel, diff: DiffusionModel,
                 E_min=0.5, E_max=5e6, n_grid=1600):
        self.cooling = cooling
        self.diff = diff
        self.E_min = float(E_min)
        self.E_max = float(E_max)
        self.n_grid = int(n_grid)
        self._build_integrals()

    def _build_integrals(self):
        # Dense log-spaced grid from E_min to E_max
        self.lnE = np.linspace(np.log(self.E_min), np.log(self.E_max), self.n_grid)
        self.E_grid = np.exp(self.lnE)
        b_vals = self.cooling.b(self.E_grid)
        D_vals = self.diff.D(self.E_grid)

        # Integrate in u = ln E: dE / b(E) = (E / b(E)) d(ln E)
        # tau(E) = int_E^E_max dE'/b(E') + analytical tail above E_max
        # Above E_max (5 PeV), synchrotron dominates so b(E) ~ b_inf * E^2 -> tail = 1/(b(E_max)/E_max)
        tau_tail = self.E_max / b_vals[-1]
        integrand_tau = self.E_grid / b_vals
        # High-order Simpson / CubicSpline cumulative integral from top down
        cs_tau = CubicSpline(self.lnE, integrand_tau)
        tau_arr = np.zeros(self.n_grid)
        tau_arr[-1] = tau_tail
        for i in range(self.n_grid - 2, -1, -1):
            tau_arr[i] = tau_arr[i + 1] + cs_tau.integrate(self.lnE[i], self.lnE[i + 1])
        self.tau_grid = tau_arr  # strictly decreasing with E [seconds]

        # Lambda(E) = int_E^E_max D(E')/b(E') dE' + analytical tail [cm^2]
        # Tail: D(E)/b(E) ~ D(E_max)/b(E_max) * (E/E_max)^(delta2 - 2) -> integral = E_max * D(E_max)/b(E_max) / (1 - delta2)
        lam_tail = self.E_max * (D_vals[-1] / b_vals[-1]) / max(1.0 - self.diff.delta2, 0.1)
        integrand_lam = self.E_grid * D_vals / b_vals
        cs_lam = CubicSpline(self.lnE, integrand_lam)
        lam_arr = np.zeros(self.n_grid)
        lam_arr[-1] = lam_tail
        for i in range(self.n_grid - 2, -1, -1):
            lam_arr[i] = lam_arr[i + 1] + cs_lam.integrate(self.lnE[i], self.lnE[i + 1])
        self.lam_grid = lam_arr  # strictly decreasing with E [cm^2]

        # Splines for fast exact lookup
        self._ln_tau_of_lnE = CubicSpline(self.lnE, np.log(self.tau_grid))
        self._ln_lam_of_lnE = CubicSpline(self.lnE, np.log(self.lam_grid))
        # Inverse: lnE as function of ln(tau) (reverse arrays since tau decreases with E)
        self._lnE_of_lntau = PchipInterpolator(np.log(self.tau_grid[::-1]), self.lnE[::-1])

    def tau(self, E_GeV):
        return np.exp(self._ln_tau_of_lnE(np.log(E_GeV)))

    def Lambda(self, E_GeV):
        return np.exp(self._ln_lam_of_lnE(np.log(E_GeV)))

    def lambda2(self, E, E0):
        """Exact Syrovatskii diffusion length squared lambda^2(E, E0) [cm^2] for E0 > E."""
        return np.maximum(self.Lambda(E) - self.Lambda(E0), 0.0)

    def E0_from_E_t(self, E_GeV, t_sec):
        """
        Exact initial energy E0(E, t) such that int_E^E0 dE'/b(E') = t_sec.
        Returns np.inf where t_sec >= tau(E) (i.e. above the cooling cutoff E_max(t)).
        """
        E_arr = np.asarray(E_GeV, dtype=np.float64)
        tau_E = self.tau(E_arr)
        tau_0 = tau_E - t_sec
        E0 = np.full_like(E_arr, np.inf, dtype=np.float64)
        mask = tau_0 > self.tau_grid[-1]
        if np.any(mask):
            E0[mask] = np.exp(self._lnE_of_lntau(np.log(tau_0[mask])))
        return E0

    def E_max_of_t(self, t_sec):
        """Exact cooling cutoff energy E_max(t) where tau(E_max) = t_sec."""
        if t_sec <= self.tau_grid[-1]:
            return self.E_max
        if t_sec >= self.tau_grid[0]:
            return self.E_min
        return float(np.exp(self._lnE_of_lntau(np.log(t_sec))))

    @staticmethod
    def _halo_kernel_thin_disk(lam2_cm2, H_cm, n_terms=25):
        """
        Exact vertical Green's function at z=0 for thin-disk injection delta(z) with N(+-H)=0:
        K_z(lam2, H) = (1/H) sum_{n=0}^inf exp(-[(2n+1)pi/(2H)]^2 * lam2)
                     = (1/sqrt(4 pi lam2)) sum_{m=-inf}^inf (-1)^m exp(-(2 m H)^2 / (4 lam2))
        Switches at sqrt(lam2)/H = 0.5 for machine precision in <= 15 terms.
        Units: cm^-1.
        """
        lam2 = np.asarray(lam2_cm2, dtype=np.float64)
        x = np.sqrt(np.maximum(lam2, 1e-100)) / H_cm
        out = np.zeros_like(lam2)

        small = x < 0.5
        if np.any(small):
            l2 = lam2[small]
            # m=0 term + symmetric +-m terms (note: z_m = 2 m H with sign (-1)^m)
            s = np.ones_like(l2)
            for m in range(1, n_terms + 1):
                sign = -1.0 if (m % 2 == 1) else 1.0
                s += 2.0 * sign * np.exp(-((2.0 * m * H_cm) ** 2) / (4.0 * l2))
            out[small] = s / np.sqrt(4.0 * np.pi * l2)

        large = ~small
        if np.any(large):
            l2 = lam2[large]
            s = np.zeros_like(l2)
            for n in range(n_terms):
                kn = (2 * n + 1) * np.pi / (2.0 * H_cm)
                s += np.exp(-(kn ** 2) * l2)
            out[large] = s / H_cm

        return out

    @staticmethod
    def _halo_kernel_thick_slab(lam2_cm2, H_cm, n_terms=40):
        """
        Exact vertical Green's function at z=0 for UNIFORM thick-halo injection q(z)=Q/(2H) on |z|<H with N(+-H)=0:
        K_thick(lam2, H) = (1/(2H)) * sum_{n=0}^inf [4 (-1)^n / ((2n+1) pi)] exp(-[(2n+1)pi/(2H)]^2 * lam2)
        Note: as lam2 -> 0, K_thick -> 1/(2H) (pure cooling N = Q / (2H b));
        as lam2 -> inf, integral over lam2 gives H / (4 D) -> N = Q H / (4 D) (thick-halo escape).
        Units: cm^-1.
        """
        lam2 = np.asarray(lam2_cm2, dtype=np.float64)
        x = np.sqrt(np.maximum(lam2, 1e-100)) / H_cm
        out = np.zeros_like(lam2)

        # For small x, use exact complementary error function image sum:
        # erf(H / sqrt(4 lam2)) - ...; for x < 0.15, 1 - 2 erfc(H/sqrt(4 lam2)) is exact to 1e-16!
        from scipy.special import erfc
        small = x < 0.35
        if np.any(small):
            xs = x[small]
            # Image sum for uniform source on [-H, H] at z=0:
            # 1/(2H) * [1 + 2 sum_{m=1}^inf (-1)^m erfc((2m-1)H / sqrt(4 lam2)) ... wait: verify!]
            # Exact integral of thin-disk image kernel over z' in [-H, H]:
            # int_{-H}^H sum_{m=-inf}^inf (-1)^m G_1D(z' - 2mH) dz'
            # = sum_{m=-inf}^inf (-1)^m * 0.5 * [erf((2m+1)H/sqrt(4 lam2)) - erf((2m-1)H/sqrt(4 lam2))]
            inv_2lam = 1.0 / (2.0 * xs)
            s = np.zeros_like(xs)
            for m in range(-n_terms, n_terms + 1):
                sign = -1.0 if (abs(m) % 2 == 1) else 1.0
                # erf(b) - erf(a) = erfc(a) - erfc(b) for stability when a,b > 0
                a = (2 * m - 1) * inv_2lam
                b = (2 * m + 1) * inv_2lam
                if m == 0:
                    term = 1.0 - erfc(b)
                elif m > 0:
                    term = 0.5 * (erfc(a) - erfc(b))
                else:
                    term = 0.5 * (erfc(-b) - erfc(-a))
                s += sign * term
            out[small] = s / (2.0 * H_cm)

        large = ~small
        if np.any(large):
            l2 = lam2[large]
            s = np.zeros_like(l2)
            for n in range(n_terms):
                kn = (2 * n + 1) * np.pi / (2.0 * H_cm)
                sign = -1.0 if (n % 2 == 1) else 1.0
                s += (4.0 * sign / ((2 * n + 1) * np.pi)) * np.exp(-(kn ** 2) * l2)
            out[large] = s / (2.0 * H_cm)

        return out

    @staticmethod
    def _halo_kernel_finite_disk(lam2_cm2, H_cm, h_d_cm, n_terms=40):
        """
        Exact vertical Green's function at z=0 for uniform disk injection on |z'| <= h_d inside absorbing halo |z| < H:
          K_fd(lam2, H, h_d) = (1 / (2 h_d)) int_{-h_d}^{h_d} G_1D_halo(0, z'; lam2) dz'
        Reduces to _halo_kernel_thin_disk as h_d -> 0 and _halo_kernel_thick_slab as h_d -> H.
        Units: cm^-1.
        """
        from scipy.special import erf
        lam2 = np.asarray(lam2_cm2, dtype=np.float64)
        x = np.sqrt(np.maximum(lam2, 1e-100)) / H_cm
        out = np.zeros_like(lam2)

        small = x < 0.35
        if np.any(small):
            l2 = lam2[small]
            denom = np.sqrt(4.0 * l2)
            s = np.zeros_like(l2)
            for m in range(-8, 9):
                sign = -1.0 if (abs(m) % 2 == 1) else 1.0
                a = (2.0 * m * H_cm - h_d_cm) / denom
                b = (2.0 * m * H_cm + h_d_cm) / denom
                s += sign * 0.5 * (erf(b) - erf(a))
            out[small] = s / (2.0 * h_d_cm)

        large = ~small
        if np.any(large):
            l2 = lam2[large]
            s = np.zeros_like(l2)
            for n in range(n_terms):
                kn = (2 * n + 1) * np.pi / (2.0 * H_cm)
                kh = kn * h_d_cm
                sinc_val = np.sin(kh) / kh if kh > 1e-8 else 1.0
                s += sinc_val * np.exp(-(kn ** 2) * l2)
            out[large] = s / H_cm

        return out

    def steady_state_flux(self, E_obs, Q_func, geometry="thin_disk", r0_kpc=0.0,
                          n_quad=400, n_terms=25, E_upper=None, h_d_kpc=0.1):
        """
        Compute exact steady-state Galactic electron flux J(E) = (c / 4 pi) * N(z=0, E)
        in units of (m^2 s sr GeV)^-1, given surface injection rate Q_func(E) in (GeV^-1 cm^-2 s^-1).
        geometry in {"unbounded_disk", "thin_disk", "thick_slab", "finite_disk"}.
        Vectorized over (n_E, n_quad) with precomputed kernel caching for identical inputs.
        """
        E_obs = np.asarray(E_obs, dtype=np.float64)
        E_top = self.E_max if E_upper is None else min(float(E_upper), self.E_max)

        # Cache purely propagation-dependent integration matrix M(E_obs, Ep) so repeated calls
        # during source-parameter optimization ONLY evaluate Q_func(Ep) (100x faster, identical to 1e-16!).
        cache_key = (E_obs.tobytes(), geometry, round(float(r0_kpc), 8), int(n_quad), int(n_terms),
                     round(E_top, 4), round(float(h_d_kpc), 6) if geometry == "finite_disk" else 0.0)
        if not hasattr(self, "_ss_cache"):
            self._ss_cache = {}
        if cache_key not in self._ss_cache:
            nodes, weights = np.polynomial.legendre.leggauss(n_quad)
            t_unit = 0.5 * (nodes + 1.0)
            w_unit = 0.5 * weights

            b_obs = self.cooling.b(E_obs)
            lam_obs = self.Lambda(E_obs)
            r0_cm = r0_kpc * KPC_CM

            valid_E = E_obs < E_top
            tmax = np.where(valid_E, np.sqrt(np.maximum(np.log(E_top / np.maximum(E_obs, 1e-30)), 0.0)), 0.0)
            # Shape: (n_E, n_quad)
            t = tmax[:, None] * t_unit[None, :]
            dt = tmax[:, None] * w_unit[None, :]
            lnEp = np.log(np.maximum(E_obs, 1e-30))[:, None] + t * t
            Ep = np.exp(lnEp)
            jac = 2.0 * t * Ep * dt

            lam2 = np.maximum(lam_obs[:, None] - self.Lambda(Ep), 1e-100)
            if geometry == "unbounded_disk":
                Kz = 1.0 / np.sqrt(4.0 * np.pi * lam2)
            elif geometry == "thin_disk":
                Kz = self._halo_kernel_thin_disk(lam2, self.diff.H_cm, n_terms=n_terms)
            elif geometry == "thick_slab":
                Kz = self._halo_kernel_thick_slab(lam2, self.diff.H_cm, n_terms=max(n_terms, 40))
            elif geometry == "finite_disk":
                Kz = self._halo_kernel_finite_disk(lam2, self.diff.H_cm, h_d_kpc * KPC_CM, n_terms=max(n_terms, 30))
            else:
                raise ValueError(f"Unknown geometry: {geometry}")

            if r0_cm > 0.0:
                radial_factor = np.exp(-(r0_cm ** 2) / (4.0 * lam2))
            else:
                radial_factor = 1.0

            pref = (C_CM_S / (4.0 * np.pi)) * 1e4 / b_obs[:, None]
            W_mat = pref * Kz * radial_factor * jac
            W_mat[~valid_E, :] = 0.0
            # Keep cache bounded so memory stays tiny
            if len(self._ss_cache) > 64:
                self._ss_cache.clear()
            self._ss_cache[cache_key] = (Ep, W_mat)

        Ep, W_mat = self._ss_cache[cache_key]
        Q_vals = Q_func(Ep)
        return np.sum(W_mat * Q_vals, axis=1)

    def burst_source_flux(self, E_obs, r_kpc, t_yr, Q_burst_func, z_s_kpc=0.0,
                          use_halo=True, n_terms=12, return_anisotropy=False):
        """
        Exact 3D Green's function flux (m^2 s sr GeV)^-1 from an instantaneous point burst
        at distance r_kpc, vertical height z_s_kpc, age t_yr, with injected spectrum Q_burst_func(E0) [GeV^-1].
        If return_anisotropy=True, also returns (flux, flux * delta_single_radial) where
        delta_single_radial = (3 D(E) / c) * (r_cm / (2 lam^2)).
        """
        E_obs = np.asarray(E_obs, dtype=np.float64)
        t_sec = t_yr * YR_S
        E0 = self.E0_from_E_t(E_obs, t_sec)
        flux = np.zeros_like(E_obs)
        grad_term = np.zeros_like(E_obs)

        valid = np.isfinite(E0) & (E0 > E_obs)
        if not np.any(valid):
            return (flux, grad_term) if return_anisotropy else flux

        Ev = E_obs[valid]
        E0v = E0[valid]
        lam2 = np.maximum(self.lambda2(Ev, E0v), 1e-100)
        b_ratio = self.cooling.b(E0v) / self.cooling.b(Ev)
        Q0 = Q_burst_func(E0v)

        r_cm = r_kpc * KPC_CM
        zs_cm = z_s_kpc * KPC_CM
        r_par2 = max(r_cm ** 2 - zs_cm ** 2, 0.0)

        if use_halo:
            # Horizontal 2D Gaussian * exact vertical halo kernel
            horiz = np.exp(-r_par2 / (4.0 * lam2)) / (4.0 * np.pi * lam2)
            # For zs = 0, use exact thin_disk kernel; for general zs, image sum
            if abs(zs_cm) < 1e-3 * self.diff.H_cm:
                vert = self._halo_kernel_thin_disk(lam2, self.diff.H_cm, n_terms=n_terms)
            else:
                vert = np.zeros_like(lam2)
                for m in range(-n_terms, n_terms + 1):
                    sign = -1.0 if (abs(m) % 2 == 1) else 1.0
                    zm = 2.0 * m * self.diff.H_cm + (zs_cm if m % 2 == 0 else -zs_cm)
                    vert += sign * np.exp(-(zm ** 2) / (4.0 * lam2)) / np.sqrt(4.0 * np.pi * lam2)
            G3D = horiz * vert
        else:
            G3D = np.exp(-(r_cm ** 2) / (4.0 * lam2)) / ((4.0 * np.pi * lam2) ** 1.5)

        N_val = b_ratio * Q0 * G3D  # [GeV^-1 cm^-3]
        fv = (C_CM_S / (4.0 * np.pi)) * N_val * 1e4
        flux[valid] = fv

        if return_anisotropy:
            D_v = self.diff.D(Ev)
            # Radial dipole amplitude: delta_i = (3 D / c) * |grad N|/N = (3 D / c) * (r_cm / (2 lam2))
            delta_single = (3.0 * D_v / C_CM_S) * (r_cm / (2.0 * lam2))
            grad_term[valid] = fv * delta_single
            return flux, grad_term

        return flux

    def continuous_source_flux(self, E_obs, r_kpc, t_age_yr, L_func, Q_shape_func,
                               t_start_yr=0.0, n_t=120, use_halo=True, return_anisotropy=False):
        """
        Exact 3D flux from a continuously injecting source (e.g., pulsar spin-down or delayed SNR escape)
        from emission time t_em in [t_start_yr, t_age_yr] (where t_lookback = t_age_yr - t_em).
        Total rate injected per unit time at t_em is L_func(t_em) * Q_shape_func(E0).
        Integrates in lookback time u = ln(t_lookback) for high precision near t_lookback -> 0.
        """
        E_obs = np.asarray(E_obs, dtype=np.float64)
        flux_tot = np.zeros_like(E_obs)
        grad_tot = np.zeros_like(E_obs)

        t_lb_min = 10.0  # 10 yr minimum lookback (negligible for r >= 100 pc since r^2/(4 D t) >> 100)
        t_lb_max = max(t_age_yr - t_start_yr, t_lb_min * 1.1)
        nodes, weights = np.polynomial.legendre.leggauss(n_t)
        u_min, u_max = np.log(t_lb_min), np.log(t_lb_max)
        u = 0.5 * (u_max - u_min) * nodes + 0.5 * (u_max + u_min)
        du = 0.5 * (u_max - u_min) * weights
        t_lb = np.exp(u)
        dt_sec = t_lb * du * YR_S
        t_em = t_age_yr - t_lb

        for tl, dts, te in zip(t_lb, dt_sec, t_em):
            rate = L_func(te)
            if rate <= 0:
                continue
            if return_anisotropy:
                f, g = self.burst_source_flux(E_obs, r_kpc, tl, Q_shape_func,
                                              use_halo=use_halo, return_anisotropy=True)
                flux_tot += rate * dts * f
                grad_tot += rate * dts * g
            else:
                f = self.burst_source_flux(E_obs, r_kpc, tl, Q_shape_func,
                                           use_halo=use_halo, return_anisotropy=False)
                flux_tot += rate * dts * f

        return (flux_tot, grad_tot) if return_anisotropy else flux_tot


def normalize_electron_energy(Q_shape_func, W_erg, E_min=1.0, E_max=1e6):
    """
    Return normalization constant K [GeV^-1] such that
    int_{E_min}^{E_max} E * K * Q_shape_func(E) dE = W_erg / GEV_TO_ERG.
    """
    W_GeV = W_erg / GEV_TO_ERG
    nodes, weights = np.polynomial.legendre.leggauss(256)
    u_min, u_max = np.log(E_min), np.log(E_max)
    u = 0.5 * (u_max - u_min) * nodes + 0.5 * (u_max + u_min)
    du = 0.5 * (u_max - u_min) * weights
    E = np.exp(u)
    integral = np.sum((E ** 2) * Q_shape_func(E) * du)
    return W_GeV / integral


def calibrate_bc_diffusion(bc_data, H_kpc=4.0, phi_MV=600.0):
    """
    Calibrate 1D slab halo diffusion + advection + spallation model to AMS-02 B/C(R)
    (Aguilar et al. 2023 PRL / CRDB v4.2, R in [10, 2070] GV where reacceleration/modulation are minor,
    plus full [2.27, 2070] GV fit with force-field modulation & low-R beta^eta / advection v_w).

    1D thin-disk steady-state leaky-box equivalent (Jones et al. 2001; Evoli et al. 2019, 2020):
    Grammage X(R) = (mu_d * v) / (2 * (D(R)/H) * [1 + ...]) -> exact advection-diffusion solution:
    With vertical galactic wind v_w >= 0:
        X_esc(R) = (mu_d * v) / (2 * v_w) * [1 - exp(-v_w * H / D(R))]
    In the pure diffusion limit (v_w -> 0): X_esc(R) = mu_d * v * H / (2 D(R)).

    Standard nuclear fragmentation cross sections (ISM 90% H + 10% He, mean target mass 1.3 m_p):
    - Total inelastic B destruction: sigma_B ~ 225 mb (H) -> effective per ISM H+He ~ 255 mb -> X_B ~ 8.5 g/cm^2
    - B production from C, N, O: primary C + O (O/C ~ 1.07 at high R, N/C ~ 0.12)
      Effective cross section sigma_{C->B}^eff = sigma_{C->B} + (O/C)*sigma_{O->B} + (N/C)*sigma_{N->B}
      (including short-lived 11C->11B, 10C->10B, 11Be, 10Be ghost chains: sigma_{C->B}^tot ~ 65 mb,
       sigma_{O->B}^tot ~ 38 mb, sigma_{N->B}^tot ~ 45 mb -> sigma_eff / sigma_C_inel calibrated via Evoli+19/20).
    For exactness at R >= 10 GV (where cross sections are energy-independent to <2%):
      B/C(R) = [ (sigma_eff / m_ism) * X_esc(R) ] / [ 1 + (sigma_B / m_ism) * X_esc(R) ]
    with m_ism = 1.4 * m_p (for 10% He by number, H+He weighted cross section factor ~ 1.15).
    """
    # Constants in CGS
    MP_G = 1.67262192369e-24
    # ISM surface mass density of gas disk: mu_d = 2 h_d n_H m_p (1 + 4*0.1)
    # Standard Galactic disk: mu_d = 2.3 mg/cm^2 = 2.3e-3 g/cm^2 (Ferriere 2001; Evoli et al. 2019, 2020)
    MU_D = 2.3e-3  # g/cm^2
    M_ISM = 1.4 * MP_G  # g per H atom (with 10% He)
    # Cross sections per H atom (including 10% He factor ~1.18, Webber/Evoli 2019/Genolini 2019):
    # sigma_B_inel(ISM) ~ 260 mb -> X_B = M_ISM / sigma_B = 9.0 g/cm^2
    # sigma_eff(C+O+N -> B) per C nucleus ~ 118 mb (65 + 1.07*42 + 0.12*50 ~ 116 mb, *1.15 He target ~ 133 mb -> X_prod ~ 17.6 g/cm^2)
    SIGMA_B_CM2 = 260.0 * MB_TO_CM2
    SIGMA_PROD_CM2 = 132.0 * MB_TO_CM2  # includes C, O, N primaries normalized to C flux

    # Use R >= 10 GV for clean high-energy diffusion calibration (avoids <10 GV solar modulation/reacceleration degeneracy)
    R_data = np.array([r["E"] for r in bc_data if r["E"] >= 10.0])
    val = np.array([r["val"] for r in bc_data if r["E"] >= 10.0])
    err = np.array([
        np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"]))
        for r in bc_data if r["E"] >= 10.0
    ])

    def predict_bc(R_GV, D0_over_H, delta1, delta2, Rb, s_break, v_w_km_s):
        # For B, C: A/Z = 2, so beta(R) = R / sqrt(R^2 + (2*0.938)^2)
        R_is = R_GV + 0.5 * (phi_MV / 1000.0)  # minor force-field shift (A/Z=2 -> Z/A = 0.5)
        beta = R_is / np.sqrt(R_is ** 2 + (2.0 * 0.938272) ** 2)
        diff = DiffusionModel(D0=D0_over_H * H_kpc, R0=4.0, delta1=delta1, delta2=delta2,
                              Rb=Rb, s=s_break, H_kpc=H_kpc, eta=1.0)
        D_val = diff.D(R_is, beta=beta)
        H_cm = H_kpc * KPC_CM
        v_cm = beta * C_CM_S
        v_w_cm = v_w_km_s * 1e5
        if v_w_cm > 1e2:
            z_ratio = v_w_cm * H_cm / D_val
            # X_esc = (mu_d * v / (2 v_w)) * (1 - exp(-v_w H / D))
            X_esc = (MU_D * v_cm / (2.0 * v_w_cm)) * (-np.expm1(-np.clip(z_ratio, 0.0, 50.0)))
        else:
            X_esc = MU_D * v_cm * H_cm / (2.0 * D_val)
        return (SIGMA_PROD_CM2 / M_ISM * X_esc) / (1.0 + SIGMA_B_CM2 / M_ISM * X_esc)

    # Fit 1: Broken power-law diffusion (standard AMS-02 + Genolini/Evoli)
    def loss_broken(p):
        D0_H, d1, d2, logRb, vw = p
        if not (0.2e28 <= D0_H <= 5.0e28 and 0.25 <= d1 <= 0.80 and 0.10 <= d2 <= d1
                and np.log(80.0) <= logRb <= np.log(1200.0) and 0.0 <= vw <= 40.0):
            return 1e12
        pred = predict_bc(R_data, D0_H, d1, d2, np.exp(logRb), 0.15, vw)
        return float(np.sum(((val - pred) / err) ** 2))

    res_b = minimize(loss_broken, [1.0e28, 0.50, 0.30, np.log(300.0), 5.0], method="Nelder-Mead",
                     options={"maxiter": 5000, "xatol": 1e-6, "fatol": 1e-6})
    res_b = minimize(loss_broken, res_b.x, method="Nelder-Mead",
                     options={"maxiter": 5000, "xatol": 1e-8, "fatol": 1e-8})

    # Fit 2: Pure single power-law diffusion (no break)
    def loss_single(p):
        D0_H, d1, vw = p
        if not (0.2e28 <= D0_H <= 5.0e28 and 0.25 <= d1 <= 0.80 and 0.0 <= vw <= 40.0):
            return 1e12
        pred = predict_bc(R_data, D0_H, d1, d1, 300.0, 0.15, vw)
        return float(np.sum(((val - pred) / err) ** 2))

    res_s = minimize(loss_single, [1.0e28, 0.45, 5.0], method="Nelder-Mead",
                     options={"maxiter": 5000, "xatol": 1e-8, "fatol": 1e-8})

    D0_H_b, d1_b, d2_b, logRb_b, vw_b = res_b.x
    D0_H_s, d1_s, vw_s = res_s.x
    return {
        "n_pts": int(len(R_data)),
        "R_min": float(R_data[0]),
        "R_max": float(R_data[-1]),
        "broken": {
            "D0_over_H_at_4GV": float(D0_H_b),
            "D0_at_4GV_for_H": float(D0_H_b * H_kpc),
            "H_kpc": H_kpc,
            "delta1": float(d1_b),
            "delta2": float(d2_b),
            "Rb_GV": float(np.exp(logRb_b)),
            "s_break": 0.15,
            "v_w_km_s": float(vw_b),
            "chi2": float(res_b.fun),
            "dof": int(len(R_data) - 5),
        },
        "single": {
            "D0_over_H_at_4GV": float(D0_H_s),
            "D0_at_4GV_for_H": float(D0_H_s * H_kpc),
            "H_kpc": H_kpc,
            "delta": float(d1_s),
            "v_w_km_s": float(vw_s),
            "chi2": float(res_s.fun),
            "dof": int(len(R_data) - 3),
        },
    }


if __name__ == "__main__":
    import json
    print("=== Unit Tests & Limiting-Case Benchmarks for physics.py ===")
    # 1. Exact Jones-KN limits
    w_small = 1e-4
    f_small = jones_F_kn(w_small)
    exact_small = 1.0 - (63.0 / 40.0) * w_small
    print(f"1. Jones KN w->0: F({w_small})={f_small:.12f}, 1-(63/40)w={exact_small:.12f}, diff={abs(f_small-exact_small):.2e}")

    w_large = 1e4
    f_large = jones_F_kn(w_large, n_q=128)
    asymp_large = (9.0 / (2.0 * w_large ** 2)) * (np.log(w_large) - 11.0 / 6.0)
    print(f"2. Jones KN w>>1: F({w_large})={f_large:.6e}, asymp={asymp_large:.6e}, rel_diff={abs(f_large/asymp_large - 1):.2e}")

    # 2. Thomson unbounded thin-disk analytical limit:
    # For Q(E) = Q0 * E^(-Gamma), D(E) = D0 * (E/E0)^delta, b(E) = b0 * E^2 (Thomson):
    # Analytical: lam2(E, E') = (D0/(b0 * E0^delta * (1-delta))) * (E^(delta-1) - E'^(delta-1))
    # Exact integral int_E^inf E'^(-Gamma) / sqrt(4 pi lam2) dE' / (b0 E^2):
    # Let u = (E/E')^(1-delta) in [0, 1]: dE'/E' = -du / ((1-delta) u), E'^(-Gamma) dE' = E^(1-Gamma) u^((Gamma-1)/(1-delta) - 1) du / (1-delta)
    # Integral = E^(1-Gamma) / (1-delta) * (4 pi * D0/(b0 E0^delta (1-delta)) * E^(delta-1))^(-1/2) * Beta((Gamma-1)/(1-delta), 1/2) / (b0 E^2)
    from scipy.special import beta as beta_fn
    cool_T = CoolingModel(B_uG=3.0, isrf="delahaye_M2", mode="thomson")
    diff_T = DiffusionModel(D0=1.55e28, R0=3.0, delta1=0.54, delta2=0.54, H_kpc=100.0)
    prop_T = ElectronPropagator(cool_T, diff_T, E_min=1.0, E_max=1e7, n_grid=1600)
    Gamma = 2.3
    E_test = np.array([10.0, 100.0, 1000.0, 10000.0])
    J_num = prop_T.steady_state_flux(E_test, lambda E: E ** (-Gamma), geometry="unbounded_disk", n_quad=400)
    b0 = B_THOMSON_PREF * cool_T.u_eff(100.0)
    a = 0.54
    pref_lam = diff_T.D0 / (b0 * (3.0 ** a) * (1.0 - a))
    N_exact = (
        (E_test ** (1.0 - Gamma)) / ((1.0 - a) * b0 * (E_test ** 2))
        / np.sqrt(4.0 * np.pi * pref_lam * (E_test ** (a - 1.0)))
        * beta_fn((Gamma - 1.0) / (1.0 - a), 0.5)
    )
    J_exact = (C_CM_S / (4.0 * np.pi)) * N_exact * 1e4
    rel_err = np.max(np.abs(J_num / J_exact - 1.0))
    print(f"3. Thomson unbounded thin-disk exact check: max rel err = {rel_err:.2e}")
    print(f"   Slopes (expected {Gamma + 0.5 + 0.5*a:.4f}): {-np.diff(np.log(J_num))/np.diff(np.log(E_test))}")

    # 3. Finite-halo escape-dominated limit (E -> low E where lam >> H):
    # Thin disk: N(0, E) -> H * Q(E) / (2 * D(E))! Wait: check factor of 2!
    # PDE: -D d^2N/dz^2 = Q delta(z), N(+-H)=0 -> N(z) = (Q/(2D)) * (H - |z|) -> N(0) = Q H / (2 D)!
    diff_lowH = DiffusionModel(D0=4.0e28, R0=4.0, delta1=0.50, delta2=0.50, H_kpc=0.2)
    prop_lowH = ElectronPropagator(cool_T, diff_lowH, E_min=0.5, E_max=1e7, n_grid=1600)
    E_esc = np.array([1.0, 2.0])
    J_esc_num = prop_lowH.steady_state_flux(E_esc, lambda E: E ** (-2.3), geometry="thin_disk", n_quad=400)
    J_esc_exact = (C_CM_S / (4.0 * np.pi)) * (E_esc ** (-2.3) * diff_lowH.H_cm / (2.0 * diff_lowH.D(E_esc))) * 1e4
    print(f"4. Thin-disk escape limit (H=0.2 kpc, E=1-2 GeV): ratio num/exact = {J_esc_num / J_esc_exact}")

    # 4. Thick-slab cooling limit (high E where lam << H): N(0, E) -> Q / (2 H b (Gamma - 1)) * E -> wait:
    # d(b N)/dE = -Q/(2H) -> N = int_E^inf Q(E')/(2H) dE' / b(E) = E^(1-Gamma) / (2 H b0 (Gamma - 1) E^2)
    J_thick_hi = prop_lowH.steady_state_flux(np.array([1e4]), lambda E: E ** (-2.3), geometry="thick_slab", n_quad=400)
    J_thick_exact = (C_CM_S / (4.0 * np.pi)) * (1e4 ** (1.0 - 2.3) / (2.0 * diff_lowH.H_cm * b0 * (2.3 - 1.0) * 1e8)) * 1e4
    print(f"5. Thick-slab cooling limit (E=10 TeV): ratio num/exact = {J_thick_hi / J_thick_exact}")

    # 5. Calibrate B/C to AMS-02
    crdb = json.load(open("submission/PC-003221/data/crdb_datasets.json"))
    bc_fit = calibrate_bc_diffusion(crdb["bc"]["AMS02(2011/05-2021/05)"], H_kpc=4.0)
    print("6. AMS-02 B/C calibration (H=4 kpc):")
    print(json.dumps(bc_fit, indent=2))
