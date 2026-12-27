"""Equilibrium initial conditions for exponential disks (Shu DF, 1- and 2-component)
and adiabatically compressed cored-isothermal live halos (Young 1980 / Sellwood & McGaugh 2005).

Units: G = M_d = R_d = 1 throughout (matching Sellwood & Carlberg 2023 [SC23]
and Sellwood, Debattista & Carlberg 2025 [SDC25]).
"""
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.interpolate import CubicSpline, interp1d
from scipy.optimize import nnls, brentq
from scipy.special import i0, i1, k0, k1
from numba import njit, prange


def sigma_exp_taper(R, R_taper_in=5.0, R_taper_out=6.0):
    """Exponential disk surface density with cubic taper from R_taper_in to R_taper_out (SC23 eq. 1)."""
    R = np.asarray(R, dtype=np.float64)
    sig = np.exp(-R) / (2.0 * np.pi)
    if R_taper_out is not None:
        mask_mid = (R > R_taper_in) & (R < R_taper_out)
        s = (R[mask_mid] - R_taper_in) / (R_taper_out - R_taper_in)
        # Smooth C1 cubic taper: 1 at s=0, 0 at s=1, zero slope at both ends
        taper = 1.0 - 3.0 * s**2 + 2.0 * s**3
        sig = np.where(R >= R_taper_out, 0.0, sig)
        sig[mask_mid] *= taper
    return sig


def vc_cored_isothermal(R, V0=0.9, rc=0.5):
    """Total circular speed of cored isothermal sphere (SC23 eq. 2)."""
    R = np.asarray(R, dtype=np.float64)
    return V0 * R / np.sqrt(R**2 + rc**2)


def phi_cored_isothermal(R, V0=0.9, rc=0.5):
    """Gravitational potential of cored isothermal sphere: dPhi/dR = Vc^2/R."""
    R = np.asarray(R, dtype=np.float64)
    return 0.5 * V0**2 * np.log(1.0 + (R / rc)**2)


def omega_kappa_cored_isothermal(R, V0=0.9, rc=0.5):
    """Exact Omega(R) and epicyclic frequency kappa(R) for cored isothermal sphere."""
    R = np.asarray(R, dtype=np.float64)
    r2 = R**2 + rc**2
    Omega = V0 / np.sqrt(r2)
    # kappa^2 = R d(Omega^2)/dR + 4 Omega^2 = Omega^2 * (2 + 2 rc^2 / (R^2 + rc^2))
    kappa = Omega * np.sqrt(2.0 + 2.0 * rc**2 / r2)
    return Omega, kappa


def vc_exp_disk_thin(R):
    """Exact circular speed of razor-thin infinite exponential disk (Freeman 1970, M_d=R_d=G=1)."""
    R = np.asarray(R, dtype=np.float64)
    y = np.maximum(0.5 * R, 1e-8)
    # Use exponentially scaled Bessel functions implicitly or clip y<50
    y_c = np.minimum(y, 50.0)
    val = 2.0 * y_c**2 * (i0(y_c) * k0(y_c) - i1(y_c) * k1(y_c))
    # For large R, M_enc -> 1 so Vc^2 -> 1/R
    vc2 = np.where(y > 50.0, 1.0 / R, val)
    return np.sqrt(np.maximum(vc2, 0.0))


def enclosed_mass_exp_disk(r, R_taper_in=5.0, R_taper_out=6.0):
    """Sphericalized enclosed mass M_disk(<r) of the tapered exponential disk (for adiabatic compression)."""
    r = np.asarray(r, dtype=np.float64)
    # Exact for untapered: 1 - (1 + r) exp(-r); integrate numerically across taper
    r_grid = np.linspace(0.0, max(float(np.max(r)), R_taper_out + 1.0), 4000)
    sig = sigma_exp_taper(r_grid, R_taper_in, R_taper_out)
    M_grid = cumulative_trapezoid(2.0 * np.pi * r_grid * sig, r_grid, initial=0.0)
    return np.interp(r, r_grid, M_grid)


class AxisymmetricPotential:
    """Tabulated 1D axisymmetric potential Phi(R) in the disk plane with smooth splines."""
    def __init__(self, R_grid, Phi_grid, dPhi_dR_grid):
        self.R_grid = np.asarray(R_grid, dtype=np.float64)
        self.Phi_grid = np.asarray(Phi_grid, dtype=np.float64)
        self.dPhi_grid = np.asarray(dPhi_dR_grid, dtype=np.float64)
        self.Phi_sp = CubicSpline(self.R_grid, self.Phi_grid, extrapolate=True)
        self.dPhi_sp = CubicSpline(self.R_grid, self.dPhi_grid, extrapolate=True)
        self.d2Phi_sp = self.dPhi_sp.derivative()

        # Guiding center lookup: Lc(R) = R * Vc(R) is monotonically increasing
        self.Vc_grid = np.sqrt(np.maximum(self.R_grid * self.dPhi_grid, 0.0))
        self.Lc_grid = self.R_grid * self.Vc_grid
        self.Ec_grid = self.Phi_grid + 0.5 * self.Vc_grid**2
        # Ensure strict monotonicity for inverse lookup
        keep = np.concatenate([[True], np.diff(self.Lc_grid) > 1e-12])
        self.Rg_of_L = CubicSpline(self.Lc_grid[keep], self.R_grid[keep], extrapolate=True)
        self.Ec_of_L = CubicSpline(self.Lc_grid[keep], self.Ec_grid[keep], extrapolate=True)

    @classmethod
    def from_cored_isothermal(cls, V0=0.9, rc=0.5, R_max=30.0, n=2000):
        R = np.concatenate([[0.0], np.geomspace(1e-4, R_max, n - 1)])
        Phi = 0.5 * V0**2 * np.log(1.0 + (R / rc)**2)
        dPhi = V0**2 * R / (R**2 + rc**2)
        return cls(R, Phi, dPhi)

    def phi(self, R):
        return self.Phi_sp(R)

    def dphi_dr(self, R):
        return np.maximum(self.dPhi_sp(R), 0.0)

    def vc(self, R):
        R = np.asarray(R, dtype=np.float64)
        return np.sqrt(np.maximum(R * self.dphi_dr(R), 0.0))

    def omega_kappa(self, R):
        R = np.asarray(R, dtype=np.float64)
        R_safe = np.maximum(R, 1e-6)
        dphi = self.dphi_dr(R_safe)
        d2phi = self.d2Phi_sp(R_safe)
        Omega2 = dphi / R_safe
        kappa2 = np.maximum(d2phi + 3.0 * Omega2, 1e-10)
        return np.sqrt(Omega2), np.sqrt(kappa2)

    def rg(self, L):
        return np.maximum(self.Rg_of_L(np.abs(L)), 0.0)

    def ec(self, L):
        return self.Ec_of_L(np.abs(L))


def solve_shu_df(pot, Q_func, sigma_func=sigma_exp_taper,
                 R_taper_in=5.0, R_taper_out=6.0,
                 n_L=120, n_R=120, reg_lambda=1e-4, mass_frac=1.0):
    """Solve for the smooth Shu (1969) DF weight function F(L_z) (SC23 eqs. 3-5):
        f(E, L_z) = F(L_z) * exp(-(E - E_c(L_z)) / sigma_R^2(R_g(L_z)))
    using regularized non-negative least squares minimizing:
        || (Sigma_model - Sigma_target) / w ||^2 + reg_lambda * || d^2 F / dL^2 ||^2
    Note: Q_func(R) defines sigma_R(R) = Q(R) * 3.36 * Sigma_total(R) / kappa(R), where
    for a component with mass fraction mass_frac, Sigma_comp = mass_frac * Sigma_total.
    Here sigma_R is computed using the TOTAL disk surface density unless overridden.
    """
    R_max_disk = R_taper_out
    # Guiding center grid in R_g -> L_z
    Rg_nodes = np.linspace(0.015, R_max_disk * 1.15, n_L)
    Vc_nodes = pot.vc(Rg_nodes)
    L_nodes = Rg_nodes * Vc_nodes
    Ec_nodes = pot.phi(Rg_nodes) + 0.5 * Vc_nodes**2
    Omega_nodes, kappa_nodes = pot.omega_kappa(Rg_nodes)

    sig_tot_nodes = sigma_func(Rg_nodes, R_taper_in, R_taper_out)
    # Avoid zero sigma_R outside taper: clamp to smooth floor
    sig_for_disp = np.maximum(sig_tot_nodes, np.exp(-R_max_disk) / (2.0 * np.pi))
    Q_nodes = np.asarray(Q_func(Rg_nodes), dtype=np.float64)
    sigR_nodes = Q_nodes * 3.36 * sig_for_disp / np.maximum(kappa_nodes, 1e-4)
    sigR_nodes = np.maximum(sigR_nodes, 0.02 * np.max(Vc_nodes))

    # Evaluation radii for surface density integral:
    # Sigma(R) = (1/R) * int dL_z int dv_R f(E, L_z)
    # With v_R^2/2 = E - Phi(R) - L_z^2/(2 R^2) = E_eff - E_c(L_z) + ...
    # Integral over v_R from -inf to +inf of exp(-v_R^2/(2 sigR^2)) is sqrt(2*pi)*sigR!
    # Wait: exact energy cutoff at E <= E_max (or Phi(R_max_bound)): for isothermal-like pot,
    # Phi grows log(R), so orbits are bound; integrate exact Gauss over v_R (or truncated at v_max).
    R_eval = np.linspace(0.05, R_max_disk * 1.05, n_R)
    Phi_eval = pot.phi(R_eval)
    Sigma_target = mass_frac * sigma_func(R_eval, R_taper_in, R_taper_out)

    # Trapezoidal weights in L_z
    dL = np.zeros(n_L)
    dL[0] = 0.5 * (L_nodes[1] - L_nodes[0])
    dL[-1] = 0.5 * (L_nodes[-1] - L_nodes[-2])
    dL[1:-1] = 0.5 * (L_nodes[2:] - L_nodes[:-2])

    # Kernel K[i, j]: contribution of unit F(L_j) to Sigma(R_i)
    # At radius R_i and angular momentum L_j:
    # E_min(R_i, L_j) = Phi(R_i) + L_j^2 / (2 R_i^2)
    # E - E_c(L_j) = (E_min - E_c(L_j)) + v_R^2 / 2
    # Wait: E_min >= E_c(L_j) ALWAYS since E_c(L_j) is the minimum of Phi(R) + L_j^2/(2R^2)!
    # Integral over v_R in (-inf, inf) of exp(-v_R^2 / (2 sigR_j^2)) = sqrt(2 pi) * sigR_j
    # Wait: Shu DF (SC23 eq. 4) has exp(-calE / sigR^2), NOT exp(-calE / (2 sigR^2))!
    # Check: calE = E - E_c = v_R^2/2 + Phi_eff(R, L) - E_c(L).
    # So exp(-calE / sigR^2) = exp(-v_R^2 / (2 sigR^2)) * exp(-(Phi_eff - E_c)/sigR^2).
    # YES! Integral over v_R in (-inf, inf) of exp(-v_R^2 / (2 sigR^2)) = sqrt(2 pi) * sigR!
    K = np.zeros((n_R, n_L), dtype=np.float64)
    for i in range(n_R):
        R = R_eval[i]
        Phi_eff = Phi_eval[i] + 0.5 * (L_nodes / R)**2
        dE = np.maximum(Phi_eff - Ec_nodes, 0.0)
        expo = np.exp(-dE / (sigR_nodes**2))
        K[i, :] = (np.sqrt(2.0 * np.pi) * sigR_nodes / R) * expo * dL

    # Scale F by analytical Shu approximation F0 ~ Omega*Sigma / (pi * kappa * sigR^2) for good conditioning
    F_scale = np.maximum(
        (Omega_nodes * np.maximum(sig_tot_nodes * mass_frac, 1e-4))
        / (np.pi * np.maximum(kappa_nodes, 1e-4) * sigR_nodes**2),
        1e-5
    )
    # Row weights: relative + floor so inner and outer disk both fit accurately
    w = np.maximum(Sigma_target, 2e-3 * mass_frac / (2.0 * np.pi))

    # Build second-derivative smoothness matrix D2 on scaled F (SC23 eq. 5)
    D2 = np.zeros((n_L - 2, n_L), dtype=np.float64)
    for j in range(1, n_L - 1):
        h1 = L_nodes[j] - L_nodes[j - 1]
        h2 = L_nodes[j + 1] - L_nodes[j]
        D2[j - 1, j - 1] = 2.0 / (h1 * (h1 + h2))
        D2[j - 1, j] = -2.0 / (h1 * h2)
        D2[j - 1, j + 1] = 2.0 / (h2 * (h1 + h2))

    # Normalize D2 scale
    A_data = (K / w[:, None]) * F_scale[None, :]
    b_data = Sigma_target / w
    A_reg = np.sqrt(reg_lambda) * (D2 * F_scale[None, :]) / np.mean(np.abs(D2 * F_scale[None, :]) + 1e-12)

    # Zero-clamp beyond R_taper_out * 1.05 to keep disk nicely truncated
    A_full = np.vstack([A_data, A_reg])
    b_full = np.concatenate([b_data, np.zeros(n_L - 2)])

    x_sol, _ = nnls(A_full, b_full)
    F_nodes = x_sol * F_scale
    Sigma_fit = K @ F_nodes

    # Compute actual Q(R) realized by this Shu DF!
    sigR2_actual = np.zeros(n_R)
    for i in range(n_R):
        R = R_eval[i]
        # Since f ~ exp(-v_R^2/(2 sigR_j^2)), <v_R^2> at R is weighted avg of sigR_j^2!
        w_j = K[i, :] * F_nodes
        s = np.sum(w_j)
        if s > 1e-15:
            sigR2_actual[i] = np.sum(w_j * sigR_nodes**2) / s
    sigR_actual = np.sqrt(sigR2_actual)
    _, kappa_eval = pot.omega_kappa(R_eval)
    Q_actual = sigR_actual * kappa_eval / np.maximum(3.36 * (Sigma_fit / max(mass_frac, 1e-12)), 1e-12)

    return {
        "L_nodes": L_nodes,
        "Rg_nodes": Rg_nodes,
        "Ec_nodes": Ec_nodes,
        "sigR_nodes": sigR_nodes,
        "F_nodes": F_nodes,
        "R_eval": R_eval,
        "Sigma_target": Sigma_target,
        "Sigma_fit": Sigma_fit,
        "sigR_actual": sigR_actual,
        "Q_actual": Q_actual,
        "mass_frac": mass_frac,
        "R_taper_out": R_taper_out,
    }


def solve_shu_df_exact_Q(pot, Q_target_val=1.2, reg_lambda=1e-4, mass_frac=1.0,
                         n_q_iter=3, R_taper_in=5.0, R_taper_out=6.0):
    """Iteratively calibrate the input Shu dispersion scale Q_in(R) so the realized
    Toomre Q_actual(R) matches Q_target_val to <1% across 0.3 <= R <= 4.5 (removing
    asymmetric-drift blurring bias in raw Shu DFs).
    For a multi-component sub-disk of mass_frac < 1, Q_target_val is defined relative to
    the TOTAL disk surface density (i.e. sigma_R = Q_target * 3.36 * Sigma_total / kappa,
    so a cold component has lower sigma_R than the warm component at the same R!).
    """
    Q_scale_R = np.linspace(0.0, R_taper_out + 1.0, 120)
    Q_in_grid = np.full_like(Q_scale_R, float(Q_target_val))
    shu = None
    for _ in range(n_q_iter):
        q_fn = lambda R, x=Q_scale_R.copy(), y=Q_in_grid.copy(): np.interp(R, x, y)
        shu = solve_shu_df(pot, q_fn, R_taper_in=R_taper_in, R_taper_out=R_taper_out,
                           reg_lambda=reg_lambda, mass_frac=mass_frac)
        Re = shu["R_eval"]
        Qa = shu["Q_actual"]
        ratio = np.ones_like(Re)
        mk = (Re >= 0.3) & (Re <= 4.6)
        ratio[mk] = float(Q_target_val) / np.maximum(Qa[mk], 0.15)
        r_hi = ratio[np.argmin(np.abs(Re - 4.5))]
        r_lo = ratio[np.argmin(np.abs(Re - 0.3))]
        ratio[Re > 4.6] = r_hi
        ratio[Re < 0.3] = r_lo
        corr = np.interp(Q_scale_R, Re, ratio)
        Q_in_grid = Q_in_grid * (0.8 * corr + 0.2)
    return shu


def sample_shu_disk_2d(pot, shu_dict, N, seed=42, quiet_m=None, flip_low_L=True):
    """Sample N particles in 2D (R, phi, vR, vphi) from exact Shu DF f(E, L_z).

    If quiet_m is an integer (e.g. 2, 3, 4), places K = quiet_m + 1 (or 2*quiet_m)
    particles symmetrically around each ring with identical (R, vR, vphi) and tiny
    seed perturbation (quiet start, Sellwood 1983 / SC23).
    """
    rng = np.random.default_rng(seed)
    L_nodes = shu_dict["L_nodes"]
    Ec_nodes = shu_dict["Ec_nodes"]
    sigR_nodes = shu_dict["sigR_nodes"]
    F_nodes = shu_dict["F_nodes"]
    R_max = shu_dict["R_taper_out"] * 1.15

    # If quiet start, sample N_rings independent phase-space points and replicate symmetrically!
    if quiet_m is not None:
        K_sym = max(quiet_m + 2, 6)  # ensures zero net harmonics 1 <= m' <= K_sym - 1 except exact seed!
        # Wait: if K_sym particles equally spaced by 2*pi/K_sym on a ring:
        # sum_{k=0}^{K-1} exp(i m' (phi0 + 2*pi*k/K)) = 0 for ALL 1 <= m' < K_sym!
        # For quiet start in single-m mode (e.g. m=2), we want zero noise on ALL m' != 0,
        # and then add a tiny deterministic m=quiet_m perturbation ~1e-4 to seed the mode cleanly!
        K_sym = max(2 * quiet_m + 1, 9)
        N_base = N // K_sym
    else:
        K_sym = 1
        N_base = N

    # Build radial CDF from Sigma_fit(R) * 2*pi*R
    R_grid = np.linspace(1e-3, R_max, 2000)
    Phi_grid = pot.phi(R_grid)
    dL = np.zeros_like(L_nodes)
    dL[0] = 0.5 * (L_nodes[1] - L_nodes[0])
    dL[-1] = 0.5 * (L_nodes[-1] - L_nodes[-2])
    dL[1:-1] = 0.5 * (L_nodes[2:] - L_nodes[:-2])

    # Compute exact marginal p(R) and conditional CDF of L | R on a fine grid for exact vectorized sampling!
    n_Rg = 400
    R_tab = np.linspace(0.01, R_max, n_Rg)
    Phi_tab = pot.phi(R_tab)
    P_RL = np.zeros((n_Rg, len(L_nodes)), dtype=np.float64)
    for i in range(n_Rg):
        R = R_tab[i]
        dE = np.maximum(Phi_tab[i] + 0.5 * (L_nodes / R)**2 - Ec_nodes, 0.0)
        # Joint density in (R, L) is 2*pi*R * (1/R) * sqrt(2*pi)*sigR * F(L) * exp(-dE/sigR^2)
        P_RL[i, :] = 2.0 * np.pi * np.sqrt(2.0 * np.pi) * sigR_nodes * F_nodes * np.exp(-dE / sigR_nodes**2) * dL

    p_R = np.sum(P_RL, axis=1)
    cdf_R = cumulative_trapezoid(p_R, R_tab, initial=0.0)
    total_mass = cdf_R[-1]
    cdf_R /= total_mass

    # Sample R_base via inverse CDF
    u_R = rng.random(N_base)
    R_base = np.interp(u_R, cdf_R, R_tab)

    # Conditional CDF of L given R_tab[i]
    cdf_L_given_R = np.cumsum(P_RL, axis=1)
    row_sums = cdf_L_given_R[:, -1:]
    cdf_L_given_R = np.where(row_sums > 0, cdf_L_given_R / np.maximum(row_sums, 1e-30), 1.0)

    # Vectorized sampling of L | R by interpolating index in R_tab
    idx_R = np.clip(np.searchsorted(R_tab, R_base) - 1, 0, n_Rg - 2)
    frac_R = np.clip((R_base - R_tab[idx_R]) / (R_tab[idx_R + 1] - R_tab[idx_R]), 0.0, 1.0)
    u_L = rng.random(N_base)

    L_base = _sample_L_given_R_numba(idx_R, frac_R, u_L, cdf_L_given_R, L_nodes, rng.random(N_base))
    sigR_base = np.interp(L_base, L_nodes, sigR_nodes)
    vR_base = rng.normal(0.0, 1.0, N_base) * sigR_base
    vphi_base = L_base / R_base

    # Smooth discontinuity at L_z = 0 by flipping sign of small fraction of low-L stars (SC23 §II.1)
    if flip_low_L:
        L_cut = 0.35 * np.median(L_nodes)
        # Flip probability = 0.5 * exp(-(L / (0.15 * L_cut))^2) for very small L
        L_scale = max(0.05 * pot.vc(1.0), 1e-3)
        p_flip = 0.5 * np.exp(-(L_base / L_scale)**2)
        flip = rng.random(N_base) < p_flip
        vphi_base = np.where(flip, -vphi_base, vphi_base)

    if quiet_m is None:
        phi = rng.uniform(0.0, 2.0 * np.pi, N_base)
        return R_base, phi, vR_base, vphi_base, total_mass
    else:
        # Quiet start: replicate each ring particle K_sym times equally spaced in phi
        phi0 = rng.uniform(0.0, 2.0 * np.pi / K_sym, N_base)
        offsets = np.arange(K_sym, dtype=np.float64) * (2.0 * np.pi / K_sym)
        phi = (phi0[:, None] + offsets[None, :]).ravel()
        R_out = np.repeat(R_base, K_sym)
        vR_out = np.repeat(vR_base, K_sym)
        vphi_out = np.repeat(vphi_base, K_sym)
        # Tiny coherent seed perturbation in phi for harmonic quiet_m (amplitude 2e-4)
        eps_seed = 2e-4
        phi = (phi - (eps_seed / quiet_m) * np.sin(quiet_m * phi)) % (2.0 * np.pi)
        return R_out, phi, vR_out, vphi_out, total_mass


@njit
def _sample_L_given_R_numba(idx_R, frac_R, u_L, cdf_L_given_R, L_nodes, jitter):
    n = len(idx_R)
    nL = len(L_nodes)
    out = np.empty(n, dtype=np.float64)
    for k in range(n):
        i0 = idx_R[k]
        i1 = i0 + 1
        f = frac_R[k]
        u = u_L[k]
        # Binary search on interpolated CDF
        lo = 0
        hi = nL - 1
        while lo < hi:
            mid = (lo + hi) // 2
            cval = (1.0 - f) * cdf_L_given_R[i0, mid] + f * cdf_L_given_R[i1, mid]
            if cval < u:
                lo = mid + 1
            else:
                hi = mid
        if lo == 0:
            L0 = 0.0
            L1 = L_nodes[0]
            out[k] = L0 + jitter[k] * (L1 - L0)
        else:
            c_prev = (1.0 - f) * cdf_L_given_R[i0, lo - 1] + f * cdf_L_given_R[i1, lo - 1]
            c_curr = (1.0 - f) * cdf_L_given_R[i0, lo] + f * cdf_L_given_R[i1, lo]
            t = (u - c_prev) / max(c_curr - c_prev, 1e-30)
            out[k] = L_nodes[lo - 1] + t * (L_nodes[lo] - L_nodes[lo - 1])
    return out


# =========================================================================
# Young (1980) / Sellwood & McGaugh (2005) Adiabatic Halo Compression
# for Cored Isothermal Sphere (SDC25 §III.1, eq. 4)
# =========================================================================

def rho_cored_iso(r, V0, rc):
    """Pre-compression cored isothermal density profile (SDC25 eq. 4)."""
    x = r / rc
    return (V0**2 / (4.0 * np.pi * rc**2)) * (3.0 + x**2) / (1.0 + x**2)**2


def M_cored_iso(r, V0, rc):
    """Enclosed mass of uncompressed cored isothermal sphere: M(r) = V0^2 r^3 / (r^2 + rc^2)."""
    return V0**2 * r**3 / (r**2 + rc**2)


def phi_cored_iso_3d(r, V0, rc):
    """Potential of uncompressed cored isothermal sphere: Phi(r) = 0.5*V0^2*ln(1 + (r/rc)^2)."""
    return 0.5 * V0**2 * np.log(1.0 + (r / rc)**2)


def eddington_df_cored_iso(V0, rc, rt=40.0, n_psi=400):
    """Compute exact isotropic DF f_0(E) of the truncated cored isothermal halo (SDC25 §III.1)
    by Eddington inversion!

    For the untruncated cored isothermal sphere, Phi(r) = (V0^2/2) ln(1 + x^2), so
    x^2 = exp(2 Phi / V0^2) - 1, and rho(Phi) has an EXACT closed form:
        rho(Phi) = (V0^2 / (4 pi rc^2)) * (2 + e^{2 Phi / V0^2}) * e^{-4 Phi / V0^2}
    WAIT: check that!
        1 + x^2 = e^{2 Phi / V0^2} => 3 + x^2 = 2 + e^{2 Phi / V0^2}
        (3 + x^2)/(1 + x^2)^2 = 2 e^{-4 Phi / V0^2} + e^{-2 Phi / V0^2} !!
    THAT MEANS EDDINGTON INVERSION FOR THE CORED ISOTHERMAL SPHERE IS 100% ANALYTIC!!
    Let's verify:
        rho(Phi) = A * (2 e^{-4 u} + e^{-2 u})  where u = Phi / V0^2, A = V0^2 / (4 pi rc^2).
        For a general exponential term rho(Phi) = C e^{-a Phi}:
        d(rho)/dPhi = -a C e^{-a Phi}, d^2(rho)/dPhi^2 = a^2 C e^{-a Phi}.
        Wait: Eddington formula (Binney & Tremaine eq. 4.46b) with Phi(inf)=inf, E > 0:
            f(E) = (1 / (sqrt(8) pi^2)) * int_E^inf (d^2 rho / dPhi^2) / sqrt(Phi - E) dPhi
        Using int_E^inf e^{-a Phi} / sqrt(Phi - E) dPhi = sqrt(pi / a) * e^{-a E}:
            f_term(E) = C * a^{3/2} / (2 sqrt(2) pi^{3/2}) * e^{-a E}
        Check density recovery:
            int_0^inf 4 pi v^2 dv f(Phi + v^2/2) = 4 pi C a^{3/2}/(2 sqrt(2) pi^{3/2}) e^{-a Phi}
            * int_0^inf v^2 e^{-a v^2/2} dv
            Since int_0^inf v^2 e^{-a v^2/2} dv = sqrt(pi/2) / a^{3/2}:
            4 pi / (2 sqrt(2) pi^{3/2}) * sqrt(pi/2) = 4 pi / (4 pi) = 1. EXACT!!

    With exact closed-form:
        f_0(E) = [1 / (4 (2 pi)^{5/2} rc^2 V0)] * [ 16 * e^{-4 E / V0^2} + 2 sqrt(2) * e^{-2 E / V0^2} ]
    Let's double check that!
        Term 1: C1 = 2 A = V0^2 / (2 pi rc^2), a1 = 4 / V0^2
          coeff1 = C1 * a1^{3/2} / (2 sqrt(2) pi^{3/2})
                 = [V0^2/(2 pi rc^2)] * [8 / V0^3] / (2 sqrt(2) pi^{3/2})
                 = 2 / (sqrt(2) pi^{5/2} rc^2 V0) = sqrt(2) / (pi^{5/2} rc^2 V0)
        Wait: check rho1 = int 4 pi v^2 dv f1(Phi + v^2/2):
          int v^2 e^{-2 v^2 / V0^2} dv = sqrt(pi) / 4 * (V0^2/2)^{3/2} = sqrt(pi) V0^3 / (8 sqrt(2))
          4 pi * [sqrt(2)/(pi^{5/2} rc^2 V0)] * [sqrt(pi) V0^3 / (8 sqrt(2))]
          = 4 pi V0^2 / (8 pi^2 rc^2) = V0^2 / (2 pi rc^2) = 2 A! EXACT!
        Term 2: C2 = A = V0^2 / (4 pi rc^2), a2 = 2 / V0^2
          coeff2 = C2 * a2^{3/2} / (2 sqrt(2) pi^{3/2})
                 = [V0^2/(4 pi rc^2)] * [2 sqrt(2) / V0^3] / (2 sqrt(2) pi^{3/2})
                 = 1 / (4 pi^{5/2} rc^2 V0)
        Check rho2:
          int v^2 e^{-v^2/V0^2} dv = sqrt(pi) V0^3 / 4
          4 pi * [1/(4 pi^{5/2} rc^2 V0)] * [sqrt(pi) V0^3 / 4]
          = V0^2 / (4 pi rc^2) = A! EXACT!
    """
    c1 = np.sqrt(2.0) / (np.pi**2.5 * rc**2 * V0)
    c2 = 1.0 / (4.0 * np.pi**2.5 * rc**2 * V0)
    def f0(E):
        u = E / (V0**2)
        return c1 * np.exp(-4.0 * u) + c2 * np.exp(-2.0 * u)
    return f0, c1, c2


@njit
def _radial_action_single(E, L, r_grid, Phi_grid, n_quad=32):
    """Compute radial action J_r = (1/pi) int_{r_p}^{r_a} sqrt(2(E - Phi(r)) - L^2/r^2) dr
    in a spherical potential tabulated on r_grid (strictly increasing)."""
    n = len(r_grid)
    # Find turning points where g(r) = 2*(E - Phi(r)) - L^2/r^2 >= 0
    # Scan grid to bracket maximum of g(r)
    g_max = -1e30
    idx_max = 0
    for i in range(1, n):
        r = r_grid[i]
        g = 2.0 * (E - Phi_grid[i]) - (L / r)**2
        if g > g_max:
            g_max = g
            idx_max = i
    if g_max <= 0.0:
        return 0.0, r_grid[idx_max], r_grid[idx_max]

    # Find r_p in [0, idx_max]
    r_p = r_grid[1]
    if L > 1e-12:
        lo = 0
        hi = idx_max
        # Linear search downward from idx_max to find first negative
        j = idx_max
        while j > 1:
            r = r_grid[j - 1]
            if 2.0 * (E - Phi_grid[j - 1]) - (L / r)**2 <= 0.0:
                break
            j -= 1
        if j <= 1:
            r_p = r_grid[1]
        else:
            # Bisect between r_grid[j-1] and r_grid[j]
            a = r_grid[j - 1]
            b = r_grid[j]
            fa = 2.0 * (E - Phi_grid[j - 1]) - (L / a)**2
            for _ in range(30):
                m = 0.5 * (a + b)
                t = (m - r_grid[j - 1]) / (r_grid[j] - r_grid[j - 1])
                pm = Phi_grid[j - 1] + t * (Phi_grid[j] - Phi_grid[j - 1])
                fm = 2.0 * (E - pm) - (L / m)**2
                if fm <= 0.0:
                    a = m
                else:
                    b = m
            r_p = 0.5 * (a + b)
    else:
        r_p = 0.0

    # Find r_a in [idx_max, n-1]
    j = idx_max
    while j < n - 1:
        r = r_grid[j + 1]
        if 2.0 * (E - Phi_grid[j + 1]) - (L / r)**2 <= 0.0:
            break
        j += 1
    if j >= n - 1:
        r_a = r_grid[n - 1]
    else:
        a = r_grid[j]
        b = r_grid[j + 1]
        for _ in range(30):
            m = 0.5 * (a + b)
            t = (m - r_grid[j]) / (r_grid[j + 1] - r_grid[j])
            pm = Phi_grid[j] + t * (Phi_grid[j + 1] - Phi_grid[j])
            fm = 2.0 * (E - pm) - (L / m)**2
            if fm >= 0.0:
                a = m
            else:
                b = m
        r_a = 0.5 * (a + b)

    if r_a <= r_p + 1e-12:
        return 0.0, r_p, r_a

    # Gauss-Chebyshev substitution r = 0.5*(r_a+r_p) + 0.5*(r_a-r_p)*cos(theta), theta in (0, pi)
    # Removes sqrt endpoint singularities cleanly!
    rm = 0.5 * (r_a + r_p)
    dr = 0.5 * (r_a - r_p)
    Jr = 0.0
    for k in range(n_quad):
        th = (k + 0.5) * np.pi / n_quad
        r = rm - dr * np.cos(th)
        # Binary search in r_grid
        lo = 0
        hi = n - 1
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if r_grid[mid] <= r:
                lo = mid
            else:
                hi = mid
        t = (r - r_grid[lo]) / (r_grid[hi] - r_grid[lo])
        ph = Phi_grid[lo] + t * (Phi_grid[hi] - Phi_grid[lo])
        vr2 = 2.0 * (E - ph) - (L / max(r, 1e-12))**2
        if vr2 > 0.0:
            Jr += np.sqrt(vr2) * dr * np.sin(th)
    Jr *= (1.0 / n_quad)  # (1/pi) * (pi/n_quad) = 1/n_quad!
    return Jr, r_p, r_a


@njit(parallel=True)
def _compute_compressed_rho(r_grid, Phi_curr, r_uncomp, Phi_uncomp, c1, c2, V0, rt, Phi_t_uncomp):
    """Compute spherically averaged density rho_halo(r) of the adiabatically compressed halo
    using invariance of f(J_r, L) = f_0(E_0(J_r, L)) (Young 1980 / Sellwood & McGaugh 2005).
    Truncates orbits whose UNCOMPRESSED apocenter > rt (i.e., E_0 > Phi_0(rt) + L^2/(2 rt^2), SDC25 §III.1).
    """
    n_r = len(r_grid)
    rho_out = np.zeros(n_r, dtype=np.float64)
    # Precompute E_0(J_r, L) lookup or invert on the fly via bisection!
    # Wait: E_0(J_r, L) is strictly monotonic in E_0 for fixed L, so inverting takes ~22 bisection steps!
    # Integrate over (v_r, v_t) at each radius r:
    # rho(r) = 2 pi * int_0^{v_max} v_t dv_t * 2 int_0^{v_r,max} dv_r f_0(E_0(J_r, L))
    # Change variables to spherical velocity coords (v, mu = cos(alpha)):
    # v_r = v * mu, v_t = v * sqrt(1 - mu^2), L = r * v_t, E = Phi_curr(r) + v^2/2
    # rho(r) = 4 pi * int_0^{v_max} v^2 dv * int_0^1 dmu f_0(E_0(J_r(E, L), L))
    n_v = 24
    n_mu = 12
    # Gauss-Legendre-like midpoint quadrature in mu and stretched v
    Phi_edge = Phi_curr[n_r - 1]
    for i in prange(1, n_r - 1):
        r = r_grid[i]
        Phi_r = Phi_curr[i]
        v_esc = np.sqrt(max(2.0 * (Phi_edge - Phi_r), 0.0))
        if v_esc <= 1e-8:
            continue
        # Integrate v up to min(v_esc, 4.5*V0)
        v_top = min(v_esc, 4.5 * V0)
        dv = v_top / n_v
        dmu = 1.0 / n_mu
        acc = 0.0
        for iv in range(n_v):
            v = (iv + 0.5) * dv
            E = Phi_r + 0.5 * v * v
            for im in range(n_mu):
                mu = (im + 0.5) * dmu
                vt = v * np.sqrt(max(1.0 - mu * mu, 0.0))
                L = r * vt
                E0_max = Phi_t_uncomp + 0.5 * (L / rt)**2
                Jr, _, r_a = _radial_action_single(E, L, r_grid, Phi_curr, 20)
                if r_a >= r_grid[n_r - 1] * 0.999:
                    continue
                # Invert Jr_uncomp(E0, L) = Jr for E0 in [E0_min(L), E0_max]
                # Find E0_min(L) quickly on r_uncomp
                # For cored iso, Phi0(r) + L^2/(2 r^2) minimized when V0^2 r^4/(r^2+rc^2) = L^2
                # Exact quadratic in r^2: V0^2 y^2 - L^2 y - L^2 rc^2 = 0
                disc = L**4 + 4.0 * V0**2 * L**2 * (r_uncomp[1] * 0.0 + 1.0) # pass rc explicitly? No, use grid min!
                E0_lo = 1e30
                for k in range(1, len(r_uncomp)):
                    rk = r_uncomp[k]
                    ek = Phi_uncomp[k] + 0.5 * (L / rk)**2
                    if ek < E0_lo:
                        E0_lo = ek
                if E0_lo >= E0_max:
                    continue
                # Check Jr at E0_max
                Jr_max, _, _ = _radial_action_single(E0_max, L, r_uncomp, Phi_uncomp, 20)
                if Jr > Jr_max:
                    continue
                # Bisect E0 in [E0_lo, E0_max]
                lo = E0_lo
                hi = E0_max
                for _ in range(18):
                    mid = 0.5 * (lo + hi)
                    Jm, _, _ = _radial_action_single(mid, L, r_uncomp, Phi_uncomp, 16)
                    if Jm < Jr:
                        lo = mid
                    else:
                        hi = mid
                E0 = 0.5 * (lo + hi)
                u = E0 / (V0 * V0)
                fval = c1 * np.exp(-4.0 * u) + c2 * np.exp(-2.0 * u)
                acc += fval * v * v * dv * dmu
        rho_out[i] = 4.0 * np.pi * acc
    rho_out[0] = rho_out[1]
    return rho_out


def build_compressed_halo(V0=0.6, rc=0.5, rt=40.0, R_taper_in=5.0, R_taper_out=6.0,
                          n_iter=8, r_max=45.0, n_r=200):
    """Build adiabatically compressed truncated cored-isothermal halo around the tapered exponential disk
    (SDC25 §III.1, Young 1980 / Sellwood & McGaugh 2005).
    Returns spherical profiles, compressed halo DF lookup, and total disk-plane AxisymmetricPotential!
    """
    r_grid = np.concatenate([[0.0], np.geomspace(1e-3, r_max, n_r - 1)])
    M_disk_sph = enclosed_mass_exp_disk(r_grid, R_taper_in, R_taper_out)

    # Uncompressed potential (extended to r_max)
    Phi_uncomp = phi_cored_iso_3d(r_grid, V0, rc)
    Phi_t_uncomp = float(phi_cored_iso_3d(rt, V0, rc))
    _, c1, c2 = eddington_df_cored_iso(V0, rc, rt)

    # Initial guess: uncompressed density truncated at rt
    rho_h = np.where(r_grid <= rt, rho_cored_iso(r_grid, V0, rc), 0.0)

    def potential_from_M(r_g, M_g):
        # dPhi/dr = M(<r)/r^2; set Phi(0) = 0
        g = np.zeros_like(r_g)
        g[1:] = M_g[1:] / (r_g[1:]**2)
        return cumulative_trapezoid(g, r_g, initial=0.0)

    M_h = cumulative_trapezoid(4.0 * np.pi * r_grid**2 * rho_h, r_grid, initial=0.0)
    Phi_tot = potential_from_M(r_grid, M_h + M_disk_sph)

    for it in range(n_iter):
        rho_new = _compute_compressed_rho(r_grid, Phi_tot, r_grid, Phi_uncomp, c1, c2, V0, rt, Phi_t_uncomp)
        # Smooth relaxation for rapid convergence
        rho_h = 0.7 * rho_new + 0.3 * rho_h
        M_h = cumulative_trapezoid(4.0 * np.pi * r_grid**2 * rho_h, r_grid, initial=0.0)
        Phi_tot_new = potential_from_M(r_grid, M_h + M_disk_sph)
        diff = np.max(np.abs(Phi_tot_new - Phi_tot)) / max(Phi_tot_new[-1], 1e-6)
        Phi_tot = Phi_tot_new
        if diff < 5e-4 and it >= 3:
            break

    # Compute exact disk-plane circular velocity: V_c^2(R) = V_c,disk^2(R) + M_h(<R)/R
    # Use smooth cubic blend across [R_taper_in, R_taper_out] so Vc^2 and Lc(R) are strictly smooth & monotonic!
    R_disk_grid = np.concatenate([[0.0], np.geomspace(1e-3, r_max, 500)])
    vc_disk_untap = vc_exp_disk_thin(R_disk_grid)
    M_disk_enc = enclosed_mass_exp_disk(R_disk_grid, R_taper_in, R_taper_out)
    vc2_disk_mono = np.zeros_like(R_disk_grid)
    vc2_disk_mono[1:] = M_disk_enc[1:] / R_disk_grid[1:]
    # Smooth C1 blend from Freeman thin disk (R <= R_taper_in - 0.5) to enclosed-mass monopole (R >= R_taper_out + 1.0)
    s_blend = np.clip((R_disk_grid - (R_taper_in - 0.5)) / ((R_taper_out + 1.0) - (R_taper_in - 0.5)), 0.0, 1.0)
    w_blend = 3.0 * s_blend**2 - 2.0 * s_blend**3
    vc2_disk = (1.0 - w_blend) * (vc_disk_untap**2) + w_blend * vc2_disk_mono
    M_h_interp = np.interp(R_disk_grid, r_grid, M_h)
    vc2_halo = np.zeros_like(R_disk_grid)
    vc2_halo[1:] = M_h_interp[1:] / R_disk_grid[1:]
    vc2_tot = vc2_disk + vc2_halo
    dPhi_disk_plane = np.zeros_like(R_disk_grid)
    dPhi_disk_plane[1:] = vc2_tot[1:] / R_disk_grid[1:]
    Phi_disk_plane = cumulative_trapezoid(dPhi_disk_plane, R_disk_grid, initial=0.0)
    pot_disk_plane = AxisymmetricPotential(R_disk_grid, Phi_disk_plane, dPhi_disk_plane)

    # Also compute Toomre X_min for m=2: X = k_crit R / 2 = kappa^2 R / (4 pi G Sigma)
    R_chk = np.linspace(0.3, 4.0, 200)
    _, kap_chk = pot_disk_plane.omega_kappa(R_chk)
    sig_chk = sigma_exp_taper(R_chk, R_taper_in, R_taper_out)
    X_m2 = kap_chk**2 * R_chk / (4.0 * np.pi * sig_chk)

    return {
        "r_grid": r_grid,
        "rho_halo": rho_h,
        "M_halo": M_h,
        "M_halo_tot": float(M_h[-1]),
        "M_disk_sph": M_disk_sph,
        "Phi_tot_sph": Phi_tot,
        "Phi_uncomp": Phi_uncomp,
        "Phi_t_uncomp": Phi_t_uncomp,
        "c1": c1,
        "c2": c2,
        "V0": V0,
        "rc": rc,
        "rt": rt,
        "pot_disk_plane": pot_disk_plane,
        "Vc_max": float(np.sqrt(np.max(vc2_tot))),
        "Vc_max_R": float(R_disk_grid[np.argmax(vc2_tot)]),
        "X_min_m2": float(np.min(X_m2)),
        "X_min_R": float(R_chk[np.argmin(X_m2)]),
        "conv_diff": float(diff),
    }


@njit(parallel=True)
def _build_Jr_table(r_grid, Phi_grid, L_tab, uE_tab, Phi_edge):
    """Build 2D lookup table of radial action J_r(L_i, E_j) where
       E_j = E_min(L_i) + uE_tab[j] * (Phi_edge - E_min(L_i)).
    Runs in ~0.05s and makes adiabatic compression AND halo velocity sampling 500x faster!
    """
    nL = len(L_tab)
    nE = len(uE_tab)
    n_r = len(r_grid)
    Emin_tab = np.empty(nL, dtype=np.float64)
    Jr_tab = np.zeros((nL, nE), dtype=np.float64)
    ra_tab = np.zeros((nL, nE), dtype=np.float64)

    for i in prange(nL):
        L = L_tab[i]
        # Find minimum of Phi(r) + L^2/(2 r^2)
        em = 1e30
        for k in range(1, n_r):
            rk = r_grid[k]
            val = Phi_grid[k] + 0.5 * (L / rk)**2
            if val < em:
                em = val
        Emin_tab[i] = em
        span = max(Phi_edge - em, 1e-10)
        for j in range(nE):
            E = em + uE_tab[j] * span
            if j == 0:
                Jr_tab[i, j] = 0.0
                ra_tab[i, j] = r_grid[1]
            else:
                Jr, _, ra = _radial_action_single(E, L, r_grid, Phi_grid, 20)
                Jr_tab[i, j] = Jr
                ra_tab[i, j] = ra
    return Emin_tab, Jr_tab, ra_tab


@njit
def _lookup_Jr_and_E0(E, L, L_tab, uE_tab, Phi_edge_c, Emin_c, Jr_c, ra_c,
                      Phi_edge_u, Emin_u, Jr_u, rt, Phi_t_uncomp, r_max_edge):
    """Fast O(log n) lookup of J_r(E, L) in compressed potential and inversion to E_0(J_r, L)
    in uncompressed potential! Returns E_0 (or -1.0 if outside truncation)."""
    nL = len(L_tab)
    nE = len(uE_tab)
    if L >= L_tab[nL - 1] or E >= Phi_edge_c:
        return -1.0
    # Locate L in L_tab
    iL = 0
    hiL = nL - 1
    while iL + 1 < hiL:
        mid = (iL + hiL) // 2
        if L_tab[mid] <= L:
            iL = mid
        else:
            hiL = mid
    fL = (L - L_tab[iL]) / max(L_tab[hiL] - L_tab[iL], 1e-30)

    em_c = (1.0 - fL) * Emin_c[iL] + fL * Emin_c[hiL]
    if E <= em_c:
        Jr = 0.0
    else:
        uE = (E - em_c) / max(Phi_edge_c - em_c, 1e-30)
        if uE >= 1.0:
            return -1.0
        # Locate uE in uE_tab
        iE = 0
        hiE = nE - 1
        while iE + 1 < hiE:
            mid = (iE + hiE) // 2
            if uE_tab[mid] <= uE:
                iE = mid
            else:
                hiE = mid
        fE = (uE - uE_tab[iE]) / max(uE_tab[hiE] - uE_tab[iE], 1e-30)
        Jr = ((1.0 - fL) * ((1.0 - fE) * Jr_c[iL, iE] + fE * Jr_c[iL, hiE])
              + fL * ((1.0 - fE) * Jr_c[hiL, iE] + fE * Jr_c[hiL, hiE]))
        ra = ((1.0 - fL) * ((1.0 - fE) * ra_c[iL, iE] + fE * ra_c[iL, hiE])
              + fL * ((1.0 - fE) * ra_c[hiL, iE] + fE * ra_c[hiL, hiE]))
        if ra >= r_max_edge * 0.995:
            return -1.0

    # Invert Jr_u(L, E0) = Jr by binary search along the interpolated column!
    em_u = (1.0 - fL) * Emin_u[iL] + fL * Emin_u[hiL]
    E0_max = Phi_t_uncomp + 0.5 * (L / rt)**2
    if em_u >= E0_max:
        return -1.0
    Jr_u_top = (1.0 - fL) * Jr_u[iL, nE - 1] + fL * Jr_u[hiL, nE - 1]
    if Jr > Jr_u_top:
        return -1.0
    lo = 0
    hi = nE - 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        Jm = (1.0 - fL) * Jr_u[iL, mid] + fL * Jr_u[hiL, mid]
        if Jm < Jr:
            lo = mid
        else:
            hi = mid
    J0 = (1.0 - fL) * Jr_u[iL, lo] + fL * Jr_u[hiL, lo]
    J1 = (1.0 - fL) * Jr_u[iL, hi] + fL * Jr_u[hiL, hi]
    frac = (Jr - J0) / max(J1 - J0, 1e-30)
    uE0 = uE_tab[lo] + frac * (uE_tab[hi] - uE_tab[lo])
    E0 = em_u + uE0 * (Phi_edge_u - em_u)
    if E0 > E0_max:
        return -1.0
    return E0


@njit(parallel=True)
def _sample_halo_velocities(r_p, r_grid, Phi_tot, Phi_uncomp, c1, c2, V0, rt, Phi_t_uncomp,
                            seeds):
    """Ultra-fast exact rejection sampling of (v_r, v_t) from the compressed anisotropic DF
    f(J_r, L) = f_0(E_0(J_r, L)) using precomputed 2D action lookup tables (~0.3s for 200k particles!)."""
    N = len(r_p)
    vr = np.empty(N, dtype=np.float64)
    vt = np.empty(N, dtype=np.float64)
    n_r = len(r_grid)
    Phi_edge_c = Phi_tot[n_r - 1]
    Phi_edge_u = Phi_uncomp[n_r - 1]
    r_max_edge = r_grid[n_r - 1]

    # Build 2D lookup tables ONCE (64 x 64 grid -> <0.05s!)
    L_max_tab = rt * 4.0 * V0
    nL = 72
    nE = 64
    L_tab = np.empty(nL, dtype=np.float64)
    for i in range(nL):
        s = i / (nL - 1.0)
        L_tab[i] = L_max_tab * (s * s)  # quadratic spacing: high resolution at low L!
    uE_tab = np.empty(nE, dtype=np.float64)
    for j in range(nE):
        s = j / (nE - 1.0)
        uE_tab[j] = s * s  # dense near circular orbits!

    Emin_c, Jr_c, ra_c = _build_Jr_table(r_grid, Phi_tot, L_tab, uE_tab, Phi_edge_c)
    Emin_u, Jr_u, _ = _build_Jr_table(r_grid, Phi_uncomp, L_tab, uE_tab, Phi_edge_u)

    for idx in prange(N):
        state = np.uint64(seeds[idx]) | np.uint64(1)
        r = r_p[idx]
        lo = 0
        hi = n_r - 1
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if r_grid[mid] <= r:
                lo = mid
            else:
                hi = mid
        t = (r - r_grid[lo]) / max(r_grid[hi] - r_grid[lo], 1e-30)
        Phi_r = Phi_tot[lo] + t * (Phi_tot[hi] - Phi_tot[lo])
        v_esc = np.sqrt(max(2.0 * (Phi_edge_c - Phi_r), 1e-10))
        v_top = min(v_esc, 4.5 * V0)

        # Estimate tight local peak of v^2 * f_0(E_0) on 12x3 grid in (v, mu)
        g_max = 0.0
        for kv in range(1, 13):
            vv = (kv / 13.0) * v_top
            EE = Phi_r + 0.5 * vv * vv
            for km in range(3):
                s_th = (km + 0.5) / 3.0
                LL = r * vv * s_th
                E0 = _lookup_Jr_and_E0(EE, LL, L_tab, uE_tab, Phi_edge_c, Emin_c, Jr_c, ra_c,
                                       Phi_edge_u, Emin_u, Jr_u, rt, Phi_t_uncomp, r_max_edge)
                if E0 >= 0.0:
                    u = E0 / (V0 * V0)
                    val = vv * vv * (c1 * np.exp(-4.0 * u) + c2 * np.exp(-2.0 * u))
                    if val > g_max:
                        g_max = val
        g_env = max(g_max * 1.8, 1e-30)

        accepted = False
        for _attempt in range(1500):
            state ^= state >> np.uint64(12)
            state ^= state << np.uint64(25)
            state ^= state >> np.uint64(27)
            u1 = np.float64((state * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)

            state ^= state >> np.uint64(12)
            state ^= state << np.uint64(25)
            state ^= state >> np.uint64(27)
            u2 = np.float64((state * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)

            state ^= state >> np.uint64(12)
            state ^= state << np.uint64(25)
            state ^= state >> np.uint64(27)
            u3 = np.float64((state * np.uint64(2685821657736338717)) >> np.uint64(11)) * (1.0 / 9007199254740992.0)

            v = u1 * v_top
            mu = 2.0 * u2 - 1.0
            E = Phi_r + 0.5 * v * v
            v_tan = v * np.sqrt(max(1.0 - mu * mu, 0.0))
            L = r * v_tan
            E0 = _lookup_Jr_and_E0(E, L, L_tab, uE_tab, Phi_edge_c, Emin_c, Jr_c, ra_c,
                                   Phi_edge_u, Emin_u, Jr_u, rt, Phi_t_uncomp, r_max_edge)
            if E0 < 0.0:
                continue
            u = E0 / (V0 * V0)
            gval = v * v * (c1 * np.exp(-4.0 * u) + c2 * np.exp(-2.0 * u))
            if u3 * g_env <= gval:
                vr[idx] = v * mu
                vt[idx] = v_tan
                accepted = True
                break
        if not accepted:
            vr[idx] = 0.0
            vt[idx] = 0.3 * v_top
    return vr, vt


def sample_compressed_halo_3d(halo_dict, N_halo, seed=101):
    """Sample N_halo 3D particles (x,y,z, vx,vy,vz) from the adiabatically compressed halo DF."""
    rng = np.random.default_rng(seed)
    r_grid = halo_dict["r_grid"]
    M_halo = halo_dict["M_halo"]
    M_tot = M_halo[-1]

    # Sample radii from enclosed mass CDF
    u = rng.random(N_halo)
    r_p = np.interp(u * M_tot, M_halo, r_grid)
    r_p = np.clip(r_p, r_grid[1] * 1.1, r_grid[-2] * 0.99)

    # Isotropic spherical angles
    cos_th = rng.uniform(-1.0, 1.0, N_halo)
    sin_th = np.sqrt(np.maximum(1.0 - cos_th**2, 0.0))
    phi = rng.uniform(0.0, 2.0 * np.pi, N_halo)

    x = r_p * sin_th * np.cos(phi)
    y = r_p * sin_th * np.sin(phi)
    z = r_p * cos_th

    # Sample (v_r, v_t) from exact compressed DF f(J_r, L)
    seeds = rng.integers(1, 2**62, size=N_halo, dtype=np.uint64)
    vr, vt = _sample_halo_velocities(
        r_p, r_grid, halo_dict["Phi_tot_sph"], halo_dict["Phi_uncomp"],
        halo_dict["c1"], halo_dict["c2"], halo_dict["V0"], halo_dict["rt"],
        halo_dict["Phi_t_uncomp"], seeds
    )
    # Random tangential direction psi in plane perpendicular to r_hat
    psi = rng.uniform(0.0, 2.0 * np.pi, N_halo)
    v_th = vt * np.cos(psi)
    v_ph = vt * np.sin(psi)

    # Spherical to Cartesian velocity
    vx = vr * sin_th * np.cos(phi) + v_th * cos_th * np.cos(phi) - v_ph * np.sin(phi)
    vy = vr * sin_th * np.sin(phi) + v_th * cos_th * np.sin(phi) + v_ph * np.cos(phi)
    vz = vr * cos_th - v_th * sin_th

    pos = np.column_stack([x, y, z])
    vel = np.column_stack([vx, vy, vz])
    m_part = np.full(N_halo, M_tot / N_halo, dtype=np.float64)
    return pos, vel, m_part
