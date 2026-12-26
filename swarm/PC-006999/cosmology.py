"""Flat LambdaCDM cosmology, Eisenstein-Hu (1998) P(k), and constrained-Gaussian
spectral covariances for cosmic void initial density profiles.

References (all formulas standard and verified numerically):
- Linear growth factor ODE / Heath (1977) integral in flat LambdaCDM.
- Eisenstein & Hu (1998), ApJ 496, 605 (full baryon-wiggle and zero-baryon T(k)).
- Bardeen, Bond, Kaiser, Szalay (1986, BBKS), ApJ 304, 15 (Appendix A, F(x)).
- Musso & Sheth (2012), MNRAS 423, L102; Paranjape & Sheth (2012), MNRAS 426, 2789.
- Massara & Sheth (2018), arXiv:1811.03132 (Appendix A, EST constraints & b_v(k)).
"""
from __future__ import annotations

import numpy as np
from scipy import integrate, special


# Preset flat LambdaCDM cosmologies matching published benchmarks
COSMOLOGIES = {
    # Planck 2018 baseline (TT,TE,EE+lowE+lensing, Aghanim et al. 2020)
    "planck18": dict(
        Omega_m=0.315,
        Omega_b=0.0493,
        h=0.6736,
        n_s=0.9649,
        sigma_8=0.8111,
        T_cmb=2.7255,
    ),
    # WMAP7 baseline used by Magneticum (Schuster et al. 2025, arXiv:2509.07092)
    "wmap7": dict(
        Omega_m=0.272,
        Omega_b=0.0456,
        h=0.704,
        n_s=0.963,
        sigma_8=0.809,
        T_cmb=2.7255,
    ),
    # Planck 2013 baseline used by DEMNUni (Verza et al. 2024, arXiv:2401.14451)
    "planck13": dict(
        Omega_m=0.32,
        Omega_b=0.05,
        h=0.67,
        n_s=0.96,
        sigma_8=0.83,
        T_cmb=2.7255,
    ),
    # Einstein-de Sitter limiting case
    "eds": dict(
        Omega_m=1.0,
        Omega_b=0.05,
        h=0.7,
        n_s=0.96,
        sigma_8=0.8,
        T_cmb=2.7255,
    ),
}


def top_hat_w(x: np.ndarray) -> np.ndarray:
    """Spherical top-hat Fourier window W_TH(x) = 3 (sin x - x cos x) / x^3."""
    x = np.asarray(x, dtype=np.float64)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-2
    xs = x[small]
    # Taylor expansion: 1 - x^2/10 + x^4/280 - x^6/15120
    xs2 = xs * xs
    out[small] = 1.0 - xs2 * (0.1 - xs2 * (1.0 / 280.0 - xs2 / 15120.0))
    xl = x[~small]
    out[~small] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl * xl * xl)
    return out


def top_hat_dw_dx(x: np.ndarray) -> np.ndarray:
    """Derivative dW_TH/dx = 3 [j_0(x) - W_TH(x)] / x."""
    x = np.asarray(x, dtype=np.float64)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-2
    xs = x[small]
    xs2 = xs * xs
    out[small] = xs * (-0.2 + xs2 * (1.0 / 70.0 - xs2 / 2520.0))
    xl = x[~small]
    j0 = np.sin(xl) / xl
    w = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl * xl * xl)
    out[~small] = 3.0 * (j0 - w) / xl
    return out


def j0(x: np.ndarray) -> np.ndarray:
    """Spherical Bessel function j_0(x) = sin(x)/x."""
    x = np.asarray(x, dtype=np.float64)
    return np.sinc(x / np.pi)


class FlatLCDM:
    """Flat LambdaCDM background, linear growth, and linear P(k) (k in h/Mpc)."""

    def __init__(
        self,
        Omega_m: float = 0.315,
        Omega_b: float = 0.0493,
        h: float = 0.6736,
        n_s: float = 0.9649,
        sigma_8: float = 0.8111,
        T_cmb: float = 2.7255,
        use_wiggles: bool = True,
        k_min: float = 1e-4,
        k_max: float = 50.0,
        nk: int = 4096,
    ):
        self.Omega_m = float(Omega_m)
        self.Omega_L = 1.0 - self.Omega_m
        self.Omega_b = float(Omega_b)
        self.h = float(h)
        self.n_s = float(n_s)
        self.sigma_8 = float(sigma_8)
        self.T_cmb = float(T_cmb)
        self.use_wiggles = bool(use_wiggles)

        # Precompute linear growth normalization D(a=1) = 1 via Heath integral
        self._D_norm = self._heath_raw(1.0)
        self._D2_table_ready = False

        # Normalization of P(k) in (Mpc/h)^3 so sigma(R=8 Mpc/h) = sigma_8
        self._pk_norm = 1.0
        self.k_grid = np.geomspace(k_min, k_max, nk)
        self._norm_k = np.geomspace(1e-5, 200.0, 8192)
        s8_raw = self._sigma_r_unnorm(8.0)
        self._pk_norm = (self.sigma_8 / s8_raw) ** 2
        self.pk_grid = self.P_L(self.k_grid)

    @classmethod
    def from_name(cls, name: str, **kwargs) -> "FlatLCDM":
        params = dict(COSMOLOGIES[name])
        params.update(kwargs)
        return cls(**params)

    def E2(self, a: float | np.ndarray) -> float | np.ndarray:
        return self.Omega_m / (a * a * a) + self.Omega_L

    def E(self, a: float | np.ndarray) -> float | np.ndarray:
        return np.sqrt(self.E2(a))

    def Omega_m_a(self, a: float | np.ndarray) -> float | np.ndarray:
        return (self.Omega_m / (a * a * a)) / self.E2(a)

    def dlnH_dlna(self, a: float | np.ndarray) -> float | np.ndarray:
        return -1.5 * self.Omega_m_a(a)

    def _heath_raw(self, a: float) -> float:
        if self.Omega_L == 0.0:
            return a
        val, _ = integrate.quad(
            lambda x: 1.0 / (x * self.E(x)) ** 3,
            0.0,
            a,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        return 2.5 * self.Omega_m * self.E(a) * val

    def growth_D(self, a: float) -> float:
        """Exact linear growth factor D(a), normalized to D(1) = 1."""
        if a <= 0.0:
            return 0.0
        if self.Omega_L == 0.0:
            return float(a)
        return float(self._heath_raw(a) / self._D_norm)

    def growth_f(self, a: float) -> float:
        """Exact linear growth rate f(a) = d ln D / d ln a."""
        if self.Omega_L == 0.0:
            return 1.0
        D_raw = self._heath_raw(a)
        Ea = self.E(a)
        # d/da [E(a) * I(a)] = E'(a) I(a) + E(a) / (a E(a))^3
        # => d ln D / d ln a = d ln E / d ln a + 2.5 * Omega_m / (a^2 * E(a)^2 * D_raw)
        return float(self.dlnH_dlna(a) + 2.5 * self.Omega_m / (a * a * Ea * Ea * D_raw))

    def growth_D2_and_f2(self, a: float) -> tuple[float, float]:
        """Exact 2LPT growth factor D2(a) (convention psi = D1*psi1 + D2*psi2 with
        D2 ~ -3/7 D1^2 in EdS) and f2 = d ln |D2| / d ln a.
        Solves D2'' + (2 + dlnH/dlna) D2' - 1.5 Om(a) D2 = -1.5 Om(a) D1(a)^2.
        """
        if not self._D2_table_ready:
            ln_a_grid = np.linspace(np.log(1e-4), 0.0, 2001)
            a0 = np.exp(ln_a_grid[0])
            D1_0 = self.growth_D(a0)
            y0 = np.array([-3.0 / 7.0 * D1_0**2, -6.0 / 7.0 * D1_0**2, D1_0, D1_0])

            def rhs(lna, y):
                aa = np.exp(lna)
                om = self.Omega_m_a(aa)
                fr = 2.0 - 1.5 * om
                d2, d2p, d1, d1p = y
                return np.array([
                    d2p,
                    -fr * d2p + 1.5 * om * (d2 - d1 * d1),
                    d1p,
                    -fr * d1p + 1.5 * om * d1,
                ])

            sol = integrate.solve_ivp(
                rhs, (ln_a_grid[0], ln_a_grid[-1]), y0,
                t_eval=ln_a_grid, method="DOP853", rtol=1e-10, atol=1e-12,
            )
            self._lna_tab = ln_a_grid
            self._D1_tab = sol.y[2]
            self._D2_tab = sol.y[0]
            self._D2p_tab = sol.y[1]
            self._D2_table_ready = True
        lna = np.log(a)
        d2 = float(np.interp(lna, self._lna_tab, self._D2_tab))
        d2p = float(np.interp(lna, self._lna_tab, self._D2p_tab))
        return d2, d2p / d2

    def transfer_eh98(self, k_hmpc: np.ndarray) -> np.ndarray:
        """Eisenstein & Hu (1998) ApJ 496, 605 transfer function T(k).
        k_hmpc is wavenumber in h/Mpc.
        """
        k_h = np.asarray(k_hmpc, dtype=np.float64)
        k = k_h * self.h  # Mpc^-1
        om = self.Omega_m
        ob = self.Omega_b
        h = self.h
        omh2 = om * h * h
        obh2 = ob * h * h
        theta27 = self.T_cmb / 2.7
        f_b = ob / om
        f_c = 1.0 - f_b

        if not self.use_wiggles:
            # Zero-baryon fitting formula (Eq. 29-31 of EH98)
            s = 44.5 * np.log(9.83 / omh2) / np.sqrt(1.0 + 10.0 * obh2**0.75)
            alpha_g = (
                1.0
                - 0.328 * np.log(431.0 * omh2) * f_b
                + 0.38 * np.log(22.3 * omh2) * f_b * f_b
            )
            gamma_eff = om * h * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * k * s) ** 4))
            q = k_h * theta27 * theta27 / gamma_eff
            L0 = np.log(2.0 * np.e + 1.8 * q)
            C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
            return L0 / (L0 + C0 * q * q)

        # Full baryon-wiggle fitting formula (Eq. 2-24 of EH98)
        z_eq = 2.50e4 * omh2 * theta27**-4
        k_eq = 7.46e-2 * omh2 * theta27**-2  # Mpc^-1
        b1_d = 0.313 * omh2**-0.419 * (1.0 + 0.607 * omh2**0.674)
        b2_d = 0.238 * omh2**0.223
        z_d = 1291.0 * (omh2**0.251 / (1.0 + 0.659 * omh2**0.828)) * (1.0 + b1_d * obh2**b2_d)
        R_d = 31.5 * obh2 * theta27**-4 * (1000.0 / z_d)
        R_eq = 31.5 * obh2 * theta27**-4 * (1000.0 / z_eq)
        s = (2.0 / (3.0 * k_eq)) * np.sqrt(6.0 / R_eq) * np.log(
            (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
        )
        k_silk = 1.6 * obh2**0.52 * omh2**0.73 * (1.0 + (10.4 * omh2) ** -0.95)

        q = k / (13.41 * k_eq)

        def T0_tilde(q_in, alpha_c_in, beta_c_in):
            C = 14.2 / alpha_c_in + 386.0 / (1.0 + 69.9 * q_in**1.08)
            L = np.log(np.e + 1.8 * beta_c_in * q_in)
            return L / (L + C * q_in * q_in)

        a1 = (46.9 * omh2) ** 0.670 * (1.0 + (32.1 * omh2) ** -0.532)
        a2 = (12.0 * omh2) ** 0.424 * (1.0 + (45.0 * omh2) ** -0.582)
        alpha_c = a1 ** (-f_b) * a2 ** (-(f_b**3))
        b1 = 0.944 / (1.0 + (458.0 * omh2) ** -0.708)
        b2 = (0.395 * omh2) ** -0.0266
        beta_c = 1.0 / (1.0 + b1 * (f_c**b2 - 1.0))
        f_k = 1.0 / (1.0 + (k * s / 5.4) ** 4)
        T_c = f_k * T0_tilde(q, 1.0, beta_c) + (1.0 - f_k) * T0_tilde(q, alpha_c, beta_c)

        y = (1.0 + z_eq) / (1.0 + z_d)
        G_y = y * (
            -6.0 * np.sqrt(1.0 + y)
            + (2.0 + 3.0 * y) * np.log((np.sqrt(1.0 + y) + 1.0) / (np.sqrt(1.0 + y) - 1.0))
        )
        alpha_b = 2.07 * k_eq * s * (1.0 + R_d) ** -0.75 * G_y
        beta_node = 8.41 * omh2**0.435
        ks = k * s
        s_tilde = s / (1.0 + (beta_node / np.maximum(ks, 1e-30)) ** 3) ** (1.0 / 3.0)
        beta_b = 0.5 + f_b + (3.0 - 2.0 * f_b) * np.sqrt((17.2 * omh2) ** 2 + 1.0)
        T_b = (
            T0_tilde(q, 1.0, 1.0) / (1.0 + (ks / 5.2) ** 2)
            + (alpha_b / (1.0 + (beta_b / np.maximum(ks, 1e-30)) ** 3)) * np.exp(-((k / k_silk) ** 1.4))
        ) * np.sinc(k * s_tilde / np.pi)

        return f_b * T_b + f_c * T_c

    def P_L(self, k_hmpc: np.ndarray) -> np.ndarray:
        """Linear matter power spectrum P_L(k) at z=0 in (Mpc/h)^3."""
        k = np.asarray(k_hmpc, dtype=np.float64)
        Tk = self.transfer_eh98(k)
        return self._pk_norm * (k**self.n_s) * (Tk * Tk)

    def _sigma_r_unnorm(self, R: float) -> float:
        k = self._norm_k
        Tk = self.transfer_eh98(k)
        Pk = (k**self.n_s) * (Tk * Tk)
        W = top_hat_w(k * R)
        integrand = (k * k * k) * Pk * (W * W) / (2.0 * np.pi * np.pi)
        return float(np.sqrt(np.trapezoid(integrand, np.log(k))))

    def sigma_r(self, R: float, R_g: float = 0.0, k_max: float | None = None) -> float:
        k = self.k_grid if k_max is None else self.k_grid[self.k_grid <= k_max]
        Pk = self.P_L(k)
        W = top_hat_w(k * R)
        if R_g > 0.0:
            W = W * np.exp(-0.5 * (k * R_g) ** 2)
        integrand = (k * k * k) * Pk * (W * W) / (2.0 * np.pi * np.pi)
        return float(np.sqrt(np.trapezoid(integrand, np.log(k))))

    def xi_mm(self, r: np.ndarray, R_g: float = 0.0, k_max: float | None = None) -> np.ndarray:
        """Linear matter two-point correlation function xi_mm(r) at z=0."""
        r = np.asarray(r, dtype=np.float64)
        k = self.k_grid if k_max is None else self.k_grid[self.k_grid <= k_max]
        dlnk = np.gradient(np.log(k))
        Pk = self.P_L(k)
        if R_g > 0.0:
            Pk = Pk * np.exp(-(k * R_g) ** 2)
        weight = (k * k * k) * Pk * dlnk / (2.0 * np.pi * np.pi)
        return np.array([float(np.sum(weight * j0(k * rv))) for rv in r])


def bbks_F(x: np.ndarray) -> np.ndarray:
    """Exact BBKS (1986) Appendix A, Eqs. (A14)-(A19) function F(x) for the
    curvature-weighted eigenvalue distribution of 3D Gaussian peaks/troughs.
    """
    x = np.asarray(x, dtype=np.float64)
    out = np.zeros_like(x)
    pos = x > 0.0
    xp = x[pos]
    term1 = 0.5 * (xp**3 - 3.0 * xp) * (
        special.erf(xp * np.sqrt(2.5)) + special.erf(xp * np.sqrt(0.625))
    )
    term2 = np.sqrt(2.0 / (5.0 * np.pi)) * (
        (7.75 * xp * xp + 1.6) * np.exp(-0.625 * xp * xp)
        + (0.5 * xp * xp - 1.6) * np.exp(-2.5 * xp * xp)
    )
    out[pos] = np.maximum(term1 + term2, 0.0)
    return out


def compute_profile_covariance(
    cosmo: FlatLCDM,
    q_grid: np.ndarray,
    R_L: float,
    R_g: float = 0.0,
    filter_type: str = "tophat",
    k_max: float | None = None,
    n_k: int = 8192,
    q_check: np.ndarray | None = None,
    smooth_mass_shells: bool = False,
) -> dict:
    """Compute exact joint Gaussian covariance of enclosed-mass profiles
    d_bar(q_i) (pure spherical top-hat on scale q_i, i=1..N_s) and the
    constraint vector c = (y0, y1, x_H) defined on smoothing scale R_L:
      y0 = d_p(R_L)                     [filtered density contrast]
      y1 = d/dR_L d_p(R_L)              [radial derivative, >0 for upcrossing]
      x_H = +nabla^2 d_p(R_L) / sigma_2 [normalized Laplacian, >0 for minimum]
    Note: for a pure top-hat filter, d_bar(q_i) is the exact Lagrangian enclosed
    density inside q_i (no R_g), while the void-finder constraint field uses W_p
    with optional Gaussian regularization R_g (matching a finite mesh / smoothing).
    Setting R_g > 0 keeps sigma_2 = Var[nabla^2 d_p]^{1/2} finite for CDM.
    """
    q_grid = np.asarray(q_grid, dtype=np.float64)
    k_hi = cosmo.k_grid[-1] if k_max is None else float(k_max)
    k = np.geomspace(cosmo.k_grid[0], k_hi, n_k)
    lna_k = np.log(k)
    # Trapezoidal weights in ln k
    dk = np.diff(lna_k)
    wt_trap = np.empty_like(k)
    wt_trap[0] = 0.5 * dk[0]
    wt_trap[-1] = 0.5 * dk[-1]
    wt_trap[1:-1] = 0.5 * (dk[:-1] + dk[1:])
    P_wt = (k * k * k) * cosmo.P_L(k) * wt_trap / (2.0 * np.pi * np.pi)

    # Pure top-hat window for the actual mass shells d_bar(q_i) (or regularized with R_g if requested)
    W_q = top_hat_w(k[:, None] * q_grid[None, :])  # (n_k, N_s)
    if smooth_mass_shells and R_g > 0.0:
        W_q = W_q * np.exp(-0.5 * (k[:, None] * R_g) ** 2)

    # Constraint window W_p(k, R_L) and its derivatives
    if filter_type == "tophat":
        W_th = top_hat_w(k * R_L)
        dW_th = k * top_hat_dw_dx(k * R_L)
        reg = np.exp(-0.5 * (k * R_g) ** 2) if R_g > 0.0 else np.ones_like(k)
        W_p = W_th * reg
        dW_p = dW_th * reg
    elif filter_type == "gaussian":
        R_eff = np.sqrt(R_L * R_L + R_g * R_g)
        W_p = np.exp(-0.5 * (k * R_eff) ** 2)
        dW_p = -(k * k) * R_L * W_p
    else:
        raise ValueError(f"Unknown filter_type={filter_type}")

    s0_sq = float(np.sum(P_wt * W_p * W_p))
    s1_sq = float(np.sum(P_wt * (k * k) * W_p * W_p))
    s2_sq = float(np.sum(P_wt * (k**4) * W_p * W_p))
    sigma0 = np.sqrt(s0_sq)
    sigma1 = np.sqrt(s1_sq)
    sigma2 = np.sqrt(s2_sq)
    gamma = s1_sq / (sigma0 * sigma2)
    R_star = np.sqrt(3.0) * sigma1 / sigma2

    # x_H = (+nabla^2 d_p) / sigma2 has Fourier kernel (-k^2 / sigma2) * W_p
    W_xH = -(k * k / sigma2) * W_p
    C_basis = np.column_stack([W_p, dW_p, W_xH])  # (n_k, 3)

    # Optional consistent constraint-field crossing check grid q_check (uses EXACT same W_p(k, q)!)
    if q_check is not None:
        q_check = np.asarray(q_check, dtype=np.float64)
        if filter_type == "tophat":
            W_chk = top_hat_w(k[:, None] * q_check[None, :])
            if R_g > 0.0:
                W_chk = W_chk * np.exp(-0.5 * (k[:, None] * R_g) ** 2)
        else:
            R_eff_c = np.sqrt(q_check * q_check + R_g * R_g)
            W_chk = np.exp(-0.5 * (k[:, None] * R_eff_c[None, :]) ** 2)
        W_all = np.hstack([W_q, W_chk])
    else:
        W_all = W_q

    # Covariance of constraints (3, 3)
    C_cc = (C_basis.T * P_wt[None, :]) @ C_basis
    # Profile (+ optional check grid) covariance
    WP_all = W_all * P_wt[:, None]
    C_all = W_all.T @ WP_all
    C_all = 0.5 * (C_all + C_all.T)
    n_s = q_grid.shape[0]
    C_qq = C_all[:n_s, :n_s]
    # Cross-covariance between profile (+ check grid) and constraints
    C_qc_all = WP_all.T @ C_basis
    C_qc = C_qc_all[:n_s, :]

    # Also compute exact velocity-bias kernel integral for void-motion term delta_2(r)
    # b_v(k) = 1 - k^2 * s0^pp / s1^pp (Massara & Sheth 2018 Eq. 17)
    b_vk = 1.0 - (k * k) * (s0_sq / s1_sq)
    delta2_enclosed = (P_wt * b_vk * W_p) @ W_q  # (N_s,) -> <delta_2(<q_i)> at D=1

    return dict(
        q_grid=q_grid,
        q_check=q_check,
        R_L=R_L,
        R_g=R_g,
        filter_type=filter_type,
        k=k,
        P_wt=P_wt,
        W_p=W_p,
        C_qq=C_qq,
        C_cc=C_cc,
        C_qc=C_qc,
        C_all=C_all,
        C_qc_all=C_qc_all,
        sigma0=sigma0,
        sigma1=sigma1,
        sigma2=sigma2,
        gamma=gamma,
        R_star=R_star,
        s0_sq=s0_sq,
        s1_sq=s1_sq,
        s2_sq=s2_sq,
        delta2_enclosed=delta2_enclosed,
        b_vk=b_vk,
    )
