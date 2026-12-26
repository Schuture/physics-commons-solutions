"""Semi-numerical 3D EoR lightcone simulators (Generators A, B1, B2) and LCDM cosmology.

Cosmology defaults follow Planck 2018-like flat LCDM parameters:
Omega_m=0.315, Omega_b=0.049, h=0.674, sigma_8=0.811, n_s=0.965.

Generators:
  - A (primary excursion-set lightcone): Zel'dovich-displaced density field +
    Furlanetto-Zaldarriaga-Hernquist (2004) / Mesinger-Furlanetto (2007)
    spherical-top-hat / sharp-k excursion-set ionization interpolated across
    redshift nodes along the line of sight, plus linear redshift-space
    distortions (RSD) in the saturated-heating limit (T_S >> T_CMB).
  - B1 (OOD inhomogeneous-recombination excursion-set): adds a density-dependent
    recombination barrier 1 + c_rec * (1 + delta_m)^gamma suppressing ionization
    in dense filaments, producing more porous neutral islands at fixed bubble scale.
  - B2 (OOD non-excursion-set halo-seeded overlapping spheres): places
    lognormally-biased discrete ionizing sources with power-law bubble radii
    R ~ M^{alpha/3} (no Press-Schechter barrier).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
from scipy.integrate import quad
from scipy.special import erfc

C_LIGHT_KM_S = 299792.458
G_NEWTON_MPC = 4.30091e-9  # Mpc (km/s)^2 / M_sun
RHO_CRIT_0_H2 = 2.775366e11  # M_sun / (Mpc/h)^3 -> multiply by h^2 for M_sun/Mpc^3


@dataclass(frozen=True)
class Cosmology:
    omega_m: float = 0.315
    omega_b: float = 0.049
    h: float = 0.674
    sigma_8: float = 0.811
    n_s: float = 0.965
    t_cmb_0: float = 2.7255
    delta_c: float = 1.686

    @property
    def omega_l(self) -> float:
        return 1.0 - self.omega_m

    @property
    def h0(self) -> float:
        return 100.0 * self.h

    @property
    def rho_m0(self) -> float:
        # Mean comoving matter density in M_sun / cMpc^3
        return self.omega_m * RHO_CRIT_0_H2 * (self.h ** 2)

    def E(self, z: float) -> float:
        return math.sqrt(self.omega_m * (1.0 + z) ** 3 + self.omega_l)

    def H(self, z: float) -> float:
        return self.h0 * self.E(z)

    def comoving_distance(self, z: float) -> float:
        # Comoving distance in cMpc
        val, _ = quad(lambda zp: C_LIGHT_KM_S / self.H(zp), 0.0, z, epsrel=1e-9)
        return val

    def growth_factor(self, z: float) -> float:
        # Exact flat-LCDM linear growth factor normalized to D(0) = 1
        def integrand(a: float) -> float:
            return (a * self.E(1.0 / a - 1.0)) ** (-3)

        a_z = 1.0 / (1.0 + z)
        num, _ = quad(integrand, 1e-6, a_z, epsrel=1e-8)
        den, _ = quad(integrand, 1e-6, 1.0, epsrel=1e-8)
        return (self.E(z) * num) / (self.E(0.0) * den)

    def growth_rate(self, z: float) -> float:
        # f(z) = d ln D / d ln a, accurate LCDM approximation Omega_m(z)^0.55
        om_z = self.omega_m * (1.0 + z) ** 3 / (self.E(z) ** 2)
        return om_z ** 0.55

    def t0_21cm_mK(self, z: float) -> float:
        # Standard EoR brightness temperature prefactor (mK), saturated T_S >> T_CMB
        omh2 = self.omega_m * self.h ** 2
        obh2 = self.omega_b * self.h ** 2
        return 27.0 * math.sqrt(((1.0 + z) / 10.0) * (0.15 / omh2)) * (obh2 / 0.023)

    def horizon_wedge_slope(self, z: float, sin_theta: float = 1.0) -> float:
        # m = D_c(z) * H_0 * E(z) * sin(theta) / (c * (1 + z))
        dc = self.comoving_distance(z)
        return (dc * self.H(z) * sin_theta) / (C_LIGHT_KM_S * (1.0 + z))

    def m_min_from_tvir(self, t_vir_k: float, z: float, mu: float = 0.61) -> float:
        # Barkana & Loeb (2001) Eq. (26) virial mass in M_sun
        om_z = self.omega_m * (1.0 + z) ** 3 / (self.E(z) ** 2)
        d = om_z - 1.0
        delta_c_v = 18.0 * math.pi ** 2 + 82.0 * d - 39.0 * d ** 2
        fac = (self.omega_m / om_z) * (delta_c_v / (18.0 * math.pi ** 2))
        return 1.0e8 * ((t_vir_k / 1.98e4) ** 1.5) * ((mu / 0.6) ** -1.5) * (fac ** -0.5) * ((1.0 + z) / 10.0) ** -1.5 / self.h

    def radius_from_mass(self, mass_msun: float) -> float:
        return (3.0 * mass_msun / (4.0 * math.pi * self.rho_m0)) ** (1.0 / 3.0)

    def mass_from_radius(self, r_cmpc: float) -> float:
        return (4.0 / 3.0) * math.pi * self.rho_m0 * (r_cmpc ** 3)

    def _eh98_transfer_nw(self, k_cmpc: np.ndarray) -> np.ndarray:
        # Eisenstein & Hu (1998) zero-baryon / no-wiggle fitting formula (Eq. 29-31)
        omh2 = self.omega_m * self.h ** 2
        obh2 = self.omega_b * self.h ** 2
        f_b = obh2 / omh2
        theta_27 = self.t_cmb_0 / 2.7
        alpha_gamma = 1.0 - 0.328 * math.log(431.0 * omh2) * f_b + 0.38 * math.log(22.3 * omh2) * f_b ** 2
        s_mpc = 44.5 * math.log(9.83 / omh2) / math.sqrt(1.0 + 10.0 * obh2 ** 0.75)
        k_safe = np.maximum(k_cmpc, 1e-12)
        ks = k_safe * s_mpc
        gamma_eff = self.omega_m * self.h * (alpha_gamma + (1.0 - alpha_gamma) / (1.0 + (0.43 * ks) ** 4))
        q = (k_safe / self.h) * (theta_27 ** 2) / gamma_eff
        L0 = np.log(2.0 * math.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        return L0 / (L0 + C0 * q ** 2)

    def _raw_pk(self, k_cmpc: np.ndarray) -> np.ndarray:
        t = self._eh98_transfer_nw(k_cmpc)
        return np.where(k_cmpc > 0.0, (k_cmpc ** self.n_s) * (t ** 2), 0.0)

    def _tophat_window(self, x: np.ndarray) -> np.ndarray:
        x_safe = np.where(np.abs(x) < 1e-4, 1.0, x)
        w = 3.0 * (np.sin(x_safe) - x_safe * np.cos(x_safe)) / (x_safe ** 3)
        return np.where(np.abs(x) < 1e-4, 1.0 - 0.1 * x ** 2, w)

    def get_pk_norm(self) -> float:
        r8 = 8.0 / self.h
        k = np.logspace(-5, 2.5, 4000)
        pk_raw = self._raw_pk(k)
        w = self._tophat_window(k * r8)
        sig2_raw = np.trapezoid((k ** 3) * pk_raw * (w ** 2) / (2.0 * math.pi ** 2), np.log(k))
        return (self.sigma_8 ** 2) / sig2_raw

    def pk_linear(self, k_cmpc: np.ndarray, z: float = 0.0, norm: float | None = None) -> np.ndarray:
        if norm is None:
            norm = self.get_pk_norm()
        return norm * self._raw_pk(k_cmpc) * (self.growth_factor(z) ** 2)

    def sigma_table(self, r_min: float = 1e-3, r_max: float = 120.0, n_r: int = 240, norm: float | None = None) -> Tuple[np.ndarray, np.ndarray]:
        if norm is None:
            norm = self.get_pk_norm()
        k = np.logspace(-5, 3.0, 3500)
        logk = np.log(k)
        integrand_base = (k ** 3) * norm * self._raw_pk(k) / (2.0 * math.pi ** 2)
        rs = np.logspace(math.log10(r_min), math.log10(r_max), n_r)
        w = self._tophat_window(np.outer(rs, k))
        sig2 = np.trapezoid(integrand_base[None, :] * (w ** 2), logk, axis=1)
        return rs, np.sqrt(np.maximum(sig2, 1e-20))


class EoRSimulator:
    """Fast cached semi-numerical 3D EoR lightcone simulator."""

    def __init__(self, cosmo: Cosmology | None = None, n_grid: int = 64, box_len: float = 192.0, z_center: float = 7.5):
        self.cosmo = cosmo if cosmo is not None else Cosmology()
        self.n_grid = int(n_grid)
        self.box_len = float(box_len)
        self.dx = self.box_len / self.n_grid
        self.z_center = float(z_center)
        self.pk_norm = self.cosmo.get_pk_norm()

        # Precompute sigma(R) table at z=0
        self._r_tab, self._sig_tab = self.cosmo.sigma_table(r_min=5e-3, r_max=max(120.0, self.box_len), n_r=300, norm=self.pk_norm)
        self._log_r_tab = np.log(self._r_tab)

        # Precompute redshift range across the lightcone slab along axis 2 (LOS)
        self.d_center = self.cosmo.comoving_distance(self.z_center)
        z_offsets = (np.arange(self.n_grid) + 0.5 - 0.5 * self.n_grid) * self.dx
        d_slices = self.d_center + z_offsets
        # Map comoving distance back to redshift using dense grid
        z_fine = np.linspace(max(4.0, self.z_center - 2.0), self.z_center + 2.0, 2001)
        d_fine = np.array([self.cosmo.comoving_distance(float(zf)) for zf in z_fine])
        self.z_slices = np.interp(d_slices, d_fine, z_fine)
        self.z_min = float(self.z_slices.min())
        self.z_max = float(self.z_slices.max())

        # Fourier grid (rfftn layout)
        kf = 2.0 * math.pi * np.fft.fftfreq(self.n_grid, d=self.dx)
        kr = 2.0 * math.pi * np.fft.rfftfreq(self.n_grid, d=self.dx)
        kx, ky, kz = np.meshgrid(kf, kf, kr, indexing="ij")
        self.k_sq = kx ** 2 + ky ** 2 + kz ** 2
        self.k_mag = np.sqrt(self.k_sq)
        self.kz = kz
        self.kx = kx
        self.ky = ky

        # Linear P(k, z=0) amplitude per mode (unit box volume normalization)
        pk0 = self.cosmo.pk_linear(self.k_mag, z=0.0, norm=self.pk_norm)
        # rfftn scaling: <|delta_k|^2> = P(k) * N^6 / V
        vol = self.box_len ** 3
        self.amp_k0 = np.sqrt(pk0 * (self.n_grid ** 6) / vol)
        self.amp_k0[0, 0, 0] = 0.0

        # Cache growth factors on z_slices and fixed interpolation nodes
        self.D_center = self.cosmo.growth_factor(self.z_center)
        self.f_center = self.cosmo.growth_rate(self.z_center)
        self.D_slices = np.array([self.cosmo.growth_factor(float(z)) for z in self.z_slices])
        self.T0_slices = np.array([self.cosmo.t0_21cm_mK(float(z)) for z in self.z_slices])

        # Precompute top-hat Fourier window bank on a shared log-spaced ladder for fast excursion set
        self._r_ladder = np.geomspace(max(0.25 * self.dx, 0.5), max(80.0, 0.5 * self.box_len), 36)
        self._log_r_ladder = np.log(self._r_ladder)
        self._w_ladder = [self._window_k(float(rr), mode="tophat") for rr in self._r_ladder]

    def _nearest_tophat_window(self, r_cmpc: float) -> Tuple[float, np.ndarray]:
        idx = int(np.argmin(np.abs(self._log_r_ladder - math.log(max(r_cmpc, self._r_ladder[0])))))
        return float(self._r_ladder[idx]), self._w_ladder[idx]

    def sigma_of_r(self, r_cmpc: float) -> float:
        return float(np.interp(math.log(max(r_cmpc, self._r_tab[0])), self._log_r_tab, self._sig_tab))

    def _window_k(self, r_cmpc: float, mode: str = "tophat") -> np.ndarray:
        if mode == "tophat":
            x = self.k_mag * r_cmpc
            x_safe = np.where(x < 1e-4, 1.0, x)
            w = 3.0 * (np.sin(x_safe) - x_safe * np.cos(x_safe)) / (x_safe ** 3)
            return np.where(x < 1e-4, 1.0 - 0.1 * x ** 2, w).astype(np.float32)
        elif mode == "gaussian":
            # Matches top-hat variance approximately via R_G = R_TH / 2.2 or direct R
            return np.exp(-0.5 * self.k_sq * (r_cmpc ** 2)).astype(np.float32)
        raise ValueError(mode)

    def _sample_gaussian_field_k(self, rng: np.random.Generator) -> np.ndarray:
        # Real-space white Gaussian field transformed to k-space guarantees exact Hermitian symmetry
        white = rng.standard_normal((self.n_grid, self.n_grid, self.n_grid))
        white_k = np.fft.rfftn(white)
        # np.fft.rfftn of unit-variance N^3 field has E|white_k|^2 = N^3
        return white_k * (self.amp_k0 / (self.n_grid ** 1.5))

    def _zeldovich_density_and_dvdz(self, delta_k0: np.ndarray, z: float) -> Tuple[np.ndarray, np.ndarray]:
        """Compute Eulerian nonlinear density (1+delta) and LOS velocity gradient dv_par/(H dr_par)."""
        D_z = self.cosmo.growth_factor(z)
        f_z = self.cosmo.growth_rate(z)
        inv_k2 = np.zeros_like(self.k_sq)
        mask = self.k_sq > 0
        inv_k2[mask] = 1.0 / self.k_sq[mask]
        # Displacement Psi_k = i * k / k^2 * delta_k(z)
        d_kz = delta_k0 * D_z
        psi_x = np.fft.irfftn(1j * self.kx * inv_k2 * d_kz, s=(self.n_grid,) * 3)
        psi_y = np.fft.irfftn(1j * self.ky * inv_k2 * d_kz, s=(self.n_grid,) * 3)
        psi_z = np.fft.irfftn(1j * self.kz * inv_k2 * d_kz, s=(self.n_grid,) * 3)

        # Eulerian positions via CIC deposition of equal-mass Lagrangian particles
        # (fast vectorized 3D CIC using bincount)
        n = self.n_grid
        grid_1d = np.arange(n, dtype=np.float64)
        gx, gy, gz = np.meshgrid(grid_1d, grid_1d, grid_1d, indexing="ij")
        px = (gx + psi_x / self.dx) % n
        py = (gy + psi_y / self.dx) % n
        pz = (gz + psi_z / self.dx) % n

        ix = np.floor(px).astype(np.int64) % n
        iy = np.floor(py).astype(np.int64) % n
        iz = np.floor(pz).astype(np.int64) % n
        fx = px - np.floor(px)
        fy = py - np.floor(py)
        fz = pz - np.floor(pz)

        ix1 = (ix + 1) % n
        iy1 = (iy + 1) % n
        iz1 = (iz + 1) % n

        rho = np.zeros(n ** 3, dtype=np.float64)
        n2 = n * n
        for ox, wx in ((ix, 1.0 - fx), (ix1, fx)):
            for oy, wy in ((iy, 1.0 - fy), (iy1, fy)):
                wxy = wx * wy
                base = ox * n2 + oy * n
                for oz, wz in ((iz, 1.0 - fz), (iz1, fz)):
                    idx = (base + oz).ravel()
                    w = (wxy * wz).ravel()
                    rho += np.bincount(idx, weights=w, minlength=n ** 3)
        rho = rho.reshape((n, n, n))

        # Linear LOS velocity gradient: (1/H) dv_par / dr_par = -f(z) * (k_z^2 / k^2) * delta_k(z)
        dvdz = np.fft.irfftn(-f_z * (self.kz ** 2) * inv_k2 * d_kz, s=(n, n, n))
        return rho, dvdz

    def _excursion_set_coeval(
        self,
        delta_k0: np.ndarray,
        z: float,
        zeta: float,
        t_vir_k: float,
        r_mfp: float,
        delta_e: np.ndarray | None = None,
        c_rec: float = 0.0,
        gamma_rec: float = 1.0,
        r_step: float = 1.18,
    ) -> np.ndarray:
        """Return x_HII(x) at coeval redshift z."""
        D_z = self.cosmo.growth_factor(z)
        m_min = self.cosmo.m_min_from_tvir(t_vir_k, z)
        r_min = self.cosmo.radius_from_mass(m_min)
        sig_min_z = self.sigma_of_r(r_min) * D_z
        dc = self.cosmo.delta_c

        r_cell = 0.62 * self.dx  # effective sphere radius of a cube dx^3
        # Build decreasing radii list from r_mfp down to r_cell
        radii = []
        r = float(r_mfp)
        while r > r_cell * 1.02:
            radii.append(r)
            r /= r_step
        radii.append(r_cell)

        # Optional inhomogeneous recombination barrier (Generator B1)
        if c_rec > 0.0 and delta_e is not None:
            barrier_factor = 1.0 + c_rec * np.power(np.clip(delta_e, 0.05, 8.0), gamma_rec)
        else:
            barrier_factor = None

        n = self.n_grid
        x_hii = np.zeros((n, n, n), dtype=np.float32)
        d_kz = (delta_k0 * D_z).astype(np.complex64)

        for i_r, rad in enumerate(radii):
            r_eff, w_k = self._nearest_tophat_window(rad)
            d_smooth = np.fft.irfftn(d_kz * w_k, s=(n, n, n))
            sig_r_z = self.sigma_of_r(r_eff) * D_z
            denom_sq = sig_min_z ** 2 - sig_r_z ** 2
            if denom_sq <= 1e-8:
                continue
            denom = math.sqrt(2.0 * denom_sq)
            f_coll = erfc((dc - d_smooth) / denom)
            if barrier_factor is not None:
                eff = (zeta * f_coll) / barrier_factor
            else:
                eff = zeta * f_coll
            if i_r < len(radii) - 1:
                x_hii[eff >= 1.0] = 1.0
            else:
                sub = np.clip(eff, 0.0, 1.0).astype(np.float32)
                x_hii = np.maximum(x_hii, sub)

        # Ensure cells smoothed at r_cell stay capped at [0, 1]
        return np.clip(x_hii, 0.0, 1.0)

    def _halo_spheres_coeval(
        self,
        delta_k0: np.ndarray,
        z: float,
        zeta_eff: float,
        alpha_r: float,
        r_max: float,
        rng: np.random.Generator,
        bias: float = 2.5,
    ) -> np.ndarray:
        """Generator B2: non-excursion-set biased Poisson spheres with power-law radii."""
        n = self.n_grid
        D_z = self.cosmo.growth_factor(z)
        delta_l = np.fft.irfftn(delta_k0 * D_z, s=(n, n, n))
        # Lognormal halo intensity field
        w = np.exp(bias * np.clip(delta_l, -2.0, 2.5))
        w /= w.sum()

        # Target number of bubbles scales with zeta_eff * D_z^3
        # Keep bubble radii strictly in physical range [r_min, r_max]
        r_min_b = 1.1 * self.dx
        n_bubbles = int(max(12, min(1400, round(zeta_eff * ((D_z / self.D_center) ** 3)))))
        flat_idx = rng.choice(n ** 3, size=n_bubbles, replace=True, p=w.ravel())
        iz = flat_idx % n
        iy = (flat_idx // n) % n
        ix = flat_idx // (n * n)

        # Power-law radii distribution p(R) ~ R^{-(1 + alpha_r)}
        u = rng.uniform(0.0, 1.0, size=n_bubbles)
        lo = r_min_b ** (-alpha_r)
        hi = r_max ** (-alpha_r)
        radii = (lo + u * (hi - lo)) ** (-1.0 / alpha_r)

        # Soft-edged ionization field painted in periodic coords
        x_hii = np.zeros((n, n, n), dtype=np.float32)
        for cx, cy, cz, rad in zip(ix, iy, iz, radii):
            rc = int(math.ceil((rad + 1.0 * self.dx) / self.dx))
            offs = np.arange(-rc, rc + 1)
            ox = (cx + offs) % n
            oy = (cy + offs) % n
            oz = (cz + offs) % n
            dd = offs * self.dx
            r2 = dd[:, None, None] ** 2 + dd[None, :, None] ** 2 + dd[None, None, :] ** 2
            dist = np.sqrt(r2)
            # Smooth edge over 0.5*dx for realistic partial-ionization voxel border
            profile = np.clip((rad - dist) / (0.6 * self.dx) + 0.5, 0.0, 1.0).astype(np.float32)
            sub = x_hii[np.ix_(ox, oy, oz)]
            x_hii[np.ix_(ox, oy, oz)] = np.maximum(sub, profile)
        return x_hii

    def quick_mid_fion(self, rng_state, params: Dict[str, float], generator: str = "A") -> Tuple[bool, np.ndarray]:
        """Fast pre-check of f_ion at z_center before running multi-node lightcone & Zel'dovich."""
        r = np.random.default_rng()
        r.bit_generator.state = rng_state
        dk0 = self._sample_gaussian_field_k(r)
        if generator == "A":
            xh = self._excursion_set_coeval(dk0, self.z_center, zeta=params["zeta"], t_vir_k=params["t_vir"], r_mfp=params["r_mfp"])
            f = float((xh > 0.5).mean())
            return (0.06 <= f <= 0.94), dk0
        return True, dk0

    def generate_lightcone(
        self,
        rng: np.random.Generator,
        params: Dict[str, float],
        generator: str = "A",
        n_nodes: int = 3,
        include_rsd: bool = True,
        return_extras: bool = False,
        delta_k0_precomputed: np.ndarray | None = None,
    ) -> Dict[str, np.ndarray]:
        """Generate a 3D lightcone slab (x_HII, delta_Tb in mK, density).

        Axis 2 is the line-of-sight redshift axis (z runs from z_min to z_max).
        """
        n = self.n_grid
        if delta_k0_precomputed is not None:
            delta_k0 = delta_k0_precomputed
        else:
            delta_k0 = self._sample_gaussian_field_k(rng)

        # Redshift interpolation nodes spanning [z_min, z_max]
        z_nodes = np.linspace(self.z_min, self.z_max, n_nodes)
        rho_nodes = []
        dvdz_nodes = []
        xhii_nodes = []

        for zn in z_nodes:
            rho_n, dvdz_n = self._zeldovich_density_and_dvdz(delta_k0, float(zn))
            if generator == "A":
                xh_n = self._excursion_set_coeval(
                    delta_k0,
                    float(zn),
                    zeta=params["zeta"],
                    t_vir_k=params["t_vir"],
                    r_mfp=params["r_mfp"],
                )
            elif generator == "B1":
                xh_n = self._excursion_set_coeval(
                    delta_k0,
                    float(zn),
                    zeta=params["zeta"],
                    t_vir_k=params["t_vir"],
                    r_mfp=params["r_mfp"],
                    delta_e=rho_n,
                    c_rec=params.get("c_rec", 0.9),
                    gamma_rec=params.get("gamma_rec", 1.2),
                )
            elif generator == "B2":
                # Use fixed per-lightcone rng offset for bubble positions synchronized across nodes
                rng_state = rng.bit_generator.state
                rng_b = np.random.default_rng()
                rng_b.bit_generator.state = rng_state
                xh_n = self._halo_spheres_coeval(
                    delta_k0,
                    float(zn),
                    zeta_eff=params["zeta_eff"],
                    alpha_r=params["alpha_r"],
                    r_max=params["r_max"],
                    rng=rng_b,
                    bias=params.get("bias", 2.5),
                )
            else:
                raise ValueError(f"Unknown generator: {generator}")

            rho_nodes.append(rho_n.astype(np.float32))
            dvdz_nodes.append(dvdz_n.astype(np.float32))
            xhii_nodes.append(xh_n.astype(np.float32))

        if generator == "B2":
            # Advance parent rng deterministically once
            _ = rng.uniform()

        # Interpolate linearly in z along axis 2 to build the true lightcone slab
        x_hii_lc = np.empty((n, n, n), dtype=np.float32)
        rho_lc = np.empty((n, n, n), dtype=np.float32)
        dvdz_lc = np.empty((n, n, n), dtype=np.float32)
        for k in range(n):
            zk = float(self.z_slices[k])
            hi = int(np.searchsorted(z_nodes, zk))
            hi = max(1, min(n_nodes - 1, hi))
            lo = hi - 1
            w = float((zk - z_nodes[lo]) / (z_nodes[hi] - z_nodes[lo]))
            x_hii_lc[:, :, k] = (1.0 - w) * xhii_nodes[lo][:, :, k] + w * xhii_nodes[hi][:, :, k]
            rho_lc[:, :, k] = (1.0 - w) * rho_nodes[lo][:, :, k] + w * rho_nodes[hi][:, :, k]
            dvdz_lc[:, :, k] = (1.0 - w) * dvdz_nodes[lo][:, :, k] + w * dvdz_nodes[hi][:, :, k]

        # Saturated-heating 21-cm differential brightness temperature (mK)
        x_hi_lc = 1.0 - x_hii_lc
        if include_rsd:
            # Cap |dv_par / (H dr_par)| at 0.5 as in 21cmFAST (avoids caustics)
            rsd = 1.0 / (1.0 + np.clip(dvdz_lc, -0.5, 0.5))
        else:
            rsd = 1.0
        t_b = (self.T0_slices[None, None, :] * x_hi_lc * rho_lc * rsd).astype(np.float32)

        out = {
            "x_hii": x_hii_lc,
            "t_b": t_b,
        }
        if return_extras:
            out["rho"] = rho_lc
            out["dvdz"] = dvdz_lc
            out["z_slices"] = self.z_slices.astype(np.float32)
        return out


def sample_prior_params(rng: np.random.Generator, generator: str = "A") -> Dict[str, float]:
    """Sample astrophysical parameters spanning realistic EoR morphologies."""
    if generator in ("A", "B1"):
        # Broad log-uniform prior covering x_HII ~ 0.10 - 0.90 with diverse bubble sizes & topology
        log_zeta = rng.uniform(math.log(14.0), math.log(120.0))
        log_tvir = rng.uniform(math.log(6.0e3), math.log(1.5e5))
        r_mfp = float(rng.uniform(8.0, 50.0))
        p = {
            "zeta": float(math.exp(log_zeta)),
            "t_vir": float(math.exp(log_tvir)),
            "r_mfp": r_mfp,
        }
        if generator == "B1":
            p["c_rec"] = float(rng.uniform(0.6, 1.4))
            p["gamma_rec"] = float(rng.uniform(1.0, 1.5))
        return p
    elif generator == "B2":
        return {
            "zeta_eff": float(math.exp(rng.uniform(math.log(200.0), math.log(4000.0)))),
            "alpha_r": float(rng.uniform(1.3, 2.5)),
            "r_max": float(rng.uniform(16.0, 46.0)),
            "bias": float(rng.uniform(1.6, 3.2)),
        }
    raise ValueError(generator)
