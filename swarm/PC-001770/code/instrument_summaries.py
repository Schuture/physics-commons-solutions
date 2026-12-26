"""Matched SKA1-Low-like interferometer response, thermal noise, foreground wedge mask,
and matched summary statistics (2-point baselines + non-Gaussian morphological/topological).

Every summary statistic operates strictly on the identical Fourier-masked,
beam-smoothed, noisy 3D brightness-temperature cube:
    T_obs(x) = IFFT[ W(k) * (B_psf(k) * FFT[T_b(x)] + n_k) ]
where W(k) = 1[ k_perp > k_perp_min and k_perp <= k_perp_max and |k_par| > m*k_perp + b ].
Setting arbitrary foregrounds (e.g. 1e6 mK) inside W(k) == 0 leaves EVERY summary
invariant to machine precision (verified by explicit unit test).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter

from cosmology_eor import C_LIGHT_KM_S, Cosmology
from targets_topology import exact_cubical_betti_3d

K_BOLTZMANN = 1.380649e-23  # J/K
NU_21_MHZ = 1420.40575177


@dataclass(frozen=True)
class InstrumentConfig:
    z_center: float = 7.5
    t_int_hours: float = 1000.0
    b_min_m: float = 35.0
    b_max_m: float = 2000.0
    b_psf_m: float = 1600.0  # Gaussian core beam width (~4.7 arcmin FWHM)
    dnu_chan_mhz: float = 0.185  # ~3.0 cMpc LOS channel at z=7.5
    n_core_stations: int = 224  # SKA1-Low compact core stations within r <= 1 km
    a_eff_m2: float = 600.0  # SKA1-Low station effective area at ~167 MHz
    t_rcv_k: float = 40.0
    wedge_mode: str = "moderate"  # 'none', 'moderate', 'horizon'
    wedge_m_override: float | None = None
    wedge_buffer_cmpc: float = 0.03
    noise_scale: float = 1.0  # 1.0 = exact radiometer level; 0.0 = noiseless ablation


class InterferometerModel:
    """Linear interferometer response + radiometer noise + hard EoR-window mask."""

    def __init__(self, n_grid: int, box_len: float, config: InstrumentConfig | None = None, cosmo: Cosmology | None = None):
        self.n_grid = int(n_grid)
        self.box_len = float(box_len)
        self.dx = self.box_len / self.n_grid
        self.cfg = config if config is not None else InstrumentConfig()
        self.cosmo = cosmo if cosmo is not None else Cosmology()

        z = self.cfg.z_center
        self.nu0_mhz = NU_21_MHZ / (1.0 + z)
        self.lambda0_m = C_LIGHT_KM_S * 1e3 / (self.nu0_mhz * 1e6)
        self.d_c = self.cosmo.comoving_distance(z)
        self.y_nu_mhz = C_LIGHT_KM_S * ((1.0 + z) ** 2) / (self.cosmo.H(z) * NU_21_MHZ)  # cMpc / MHz
        self.y_nu_hz = self.y_nu_mhz * 1.0e-6  # cMpc / Hz

        # Sky + receiver temperature (SKA1-Low convention)
        self.t_sky_k = 60.0 * ((self.nu0_mhz / 300.0) ** -2.55)
        self.t_sys_k = self.cfg.t_rcv_k + 0.1 * self.t_sky_k + self.t_sky_k
        self.sefd_jy = (2.0 * K_BOLTZMANN * self.t_sys_k / self.cfg.a_eff_m2) * 1e26

        # Fourier coordinates (rfftn layout, axis 2 = LOS)
        kf = 2.0 * math.pi * np.fft.fftfreq(self.n_grid, d=self.dx)
        kr = 2.0 * math.pi * np.fft.rfftfreq(self.n_grid, d=self.dx)
        kx, ky, kz = np.meshgrid(kf, kf, kr, indexing="ij")
        self.k_perp = np.sqrt(kx ** 2 + ky ** 2)
        self.k_par = np.abs(kz)
        self.k_mag = np.sqrt(self.k_perp ** 2 + self.k_par ** 2)

        # Baseline-to-k_perp mapping: k_perp = 2*pi*u / D_c = 2*pi*B / (lambda0 * D_c)
        self.k_perp_min = 2.0 * math.pi * self.cfg.b_min_m / (self.lambda0_m * self.d_c)
        self.k_perp_max = 2.0 * math.pi * self.cfg.b_max_m / (self.lambda0_m * self.d_c)
        self.u_mag = self.k_perp * self.d_c / (2.0 * math.pi)  # wavelengths

        # PSF beam filter: Gaussian angular beam corresponding to B_psf + spectral Gaussian
        theta_fwhm = 1.22 * self.lambda0_m / self.cfg.b_psf_m
        self.sigma_perp_cmpc = self.d_c * theta_fwhm / math.sqrt(8.0 * math.log(2.0))
        self.sigma_par_cmpc = 0.45 * (self.y_nu_mhz * self.cfg.dnu_chan_mhz)
        self.beam_k = np.exp(
            -0.5 * (self.k_perp * self.sigma_perp_cmpc) ** 2
            - 0.5 * (self.k_par * self.sigma_par_cmpc) ** 2
        ).astype(np.float32)

        # Foreground wedge mask W(k)
        self.m_hor = self.cosmo.horizon_wedge_slope(z, sin_theta=1.0)
        if self.cfg.wedge_m_override is not None:
            self.wedge_m = float(self.cfg.wedge_m_override)
            self.wedge_b = float(self.cfg.wedge_buffer_cmpc)
        elif self.cfg.wedge_mode == "none":
            self.wedge_m = 0.0
            self.wedge_b = 0.0
        elif self.cfg.wedge_mode == "moderate":
            # ~2x SKA1-Low primary beam FoV (Diao et al. 2024 realistic case m=0.70)
            self.wedge_m = 0.70
            self.wedge_b = 0.03
        elif self.cfg.wedge_mode == "horizon":
            self.wedge_m = self.m_hor
            self.wedge_b = 0.05
        else:
            raise ValueError(f"Unknown wedge_mode: {self.cfg.wedge_mode}")

        base_uv = (self.k_perp > max(1e-9, self.k_perp_min)) & (self.k_perp <= self.k_perp_max)
        if self.cfg.wedge_mode == "none" and self.cfg.wedge_m_override is None:
            self.window_mask = base_uv
        else:
            self.window_mask = base_uv & (self.k_par > self.wedge_m * self.k_perp + self.wedge_b)

        # Fraction of non-DC modes surviving inside the EoR window (weighted for rfftn hermitian symmetry)
        herm_w = np.full(self.k_mag.shape, 2.0, dtype=np.float64)
        herm_w[:, :, 0] = 1.0
        if self.n_grid % 2 == 0:
            herm_w[:, :, -1] = 1.0
        total_w = herm_w.sum() - 1.0
        self.surviving_frac = float(herm_w[self.window_mask].sum() / total_w)

        # Thermal noise power spectrum P_N(k_perp) from the standard SKA1-Low radiometer equation
        # (Furlanetto, Oh & Briggs 2006 Eq. 60; McQuinn et al. 2006 Eq. 28; Parsons et al. 2012 Eq. 7):
        #   P_N(u) = D_c^2 * y_nu_hz * Omega_p^2 * T_sys^2 / (2 * t_int * n_full(u))   [K^2 cMpc^3]
        # where Omega_p = lambda_0^2 / A_eff [sr], y_nu_hz is in cMpc/Hz, and n_full(u) is the
        # full-plane baseline density (baselines per u^2) normalized so integral d^2u n_full(u) = N_st*(N_st-1).
        # We model the SKA1-Low compact core (r <= 1 km) with a dense Gaussian inner core
        # (sigma_b = 400 m, 80% of pairs) plus a flatter outer core skirt (r_s = 900 m, 20% of pairs),
        # matching the radial drop-off of SKA1-Low AA* / AA4 stations.
        u_max = self.cfg.b_max_m / self.lambda0_m
        sigma_u = 400.0 / self.lambda0_m
        u_s = 900.0 / self.lambda0_m
        n_full_tot = float(self.cfg.n_core_stations * (self.cfg.n_core_stations - 1))
        # Normalized radial profiles on u in [0, u_max]
        p_gauss = np.exp(-0.5 * (self.u_mag / sigma_u) ** 2)
        norm_g = 2.0 * math.pi * sigma_u ** 2 * (1.0 - math.exp(-0.5 * (u_max / sigma_u) ** 2))
        p_skirt = 1.0 / (1.0 + (self.u_mag / u_s) ** 2)
        norm_s = math.pi * u_s ** 2 * math.log(1.0 + (u_max / u_s) ** 2)
        n_full_u = n_full_tot * (0.75 * p_gauss / norm_g + 0.25 * p_skirt / norm_s)
        n_u_safe = np.maximum(n_full_u, 1e-8)

        t_int_s = self.cfg.t_int_hours * 3600.0
        omega_p = (self.lambda0_m ** 2) / self.cfg.a_eff_m2
        pn_k = (
            (self.d_c ** 2) * self.y_nu_hz * (omega_p ** 2) * (self.t_sys_k ** 2) * 1.0e6
            / (2.0 * t_int_s * n_u_safe)
        )
        vol = self.box_len ** 3
        self.pn_k_mK2_cmpc3 = pn_k
        self.noise_amp_k = (
            self.cfg.noise_scale
            * np.sqrt(np.where(self.window_mask, pn_k, 0.0) * (self.n_grid ** 6) / vol)
        ).astype(np.float32)

        # Expected real-space noise RMS (mK) for reporting
        var_k = (self.noise_amp_k.astype(np.float64) ** 2) * herm_w / (self.n_grid ** 6)
        self.noise_rms_window_mK = math.sqrt(float(var_k.sum()))
        core_mask = (self.k_perp > max(1e-9, self.k_perp_min)) & (self.k_perp <= self.k_perp_max)
        amp_core = self.cfg.noise_scale * np.sqrt(np.where(core_mask, pn_k, 0.0) * (self.n_grid ** 6) / vol)
        self.noise_rms_core_mK = math.sqrt(float(((amp_core ** 2) * herm_w / (self.n_grid ** 6)).sum()))
        var_beam_k = var_k * (self.beam_k.astype(np.float64) ** 2)
        self.noise_rms_beam_window_mK = math.sqrt(float(var_beam_k.sum()))

        # Store mode-matched power-spectrum bins and cylindrical bandpass filters
        self._init_bins_and_wavelets()

    def _init_bins_and_wavelets(self) -> None:
        # 1) 1D spherical k bins restricted strictly to W(k) == 1
        k_vals = self.k_mag[self.window_mask]
        k_lo = max(float(k_vals.min()) * 0.999, 0.03)
        k_hi = float(k_vals.max()) * 1.001
        edges_1d = np.geomspace(k_lo, k_hi, 13)  # 12 bins
        self.ps1d_masks: List[np.ndarray] = []
        self.ps1d_kcenters: List[float] = []
        for a, b in zip(edges_1d[:-1], edges_1d[1:]):
            m = self.window_mask & (self.k_mag >= a) & (self.k_mag < b)
            if int(m.sum()) >= 4:
                self.ps1d_masks.append(m)
                self.ps1d_kcenters.append(float(np.exp(np.mean(np.log(self.k_mag[m])))))

        # 2) 2D cylindrical (k_perp, k_par) bins restricted strictly to W(k) == 1
        kp_lo = max(float(self.k_perp[self.window_mask].min()) * 0.999, 0.025)
        kp_hi = float(self.k_perp[self.window_mask].max()) * 1.001
        kz_lo = max(float(self.k_par[self.window_mask].min()) * 0.999, 0.025)
        kz_hi = float(self.k_par[self.window_mask].max()) * 1.001
        ep = np.geomspace(kp_lo, kp_hi, 7)  # 6 bins
        ez = np.geomspace(kz_lo, kz_hi, 7)  # 6 bins
        self.ps2d_masks: List[np.ndarray] = []
        self.ps2d_centers: List[Tuple[float, float]] = []
        for i in range(6):
            for j in range(6):
                m = (
                    self.window_mask
                    & (self.k_perp >= ep[i]) & (self.k_perp < ep[i + 1])
                    & (self.k_par >= ez[j]) & (self.k_par < ez[j + 1])
                )
                if int(m.sum()) >= 6:
                    self.ps2d_masks.append(m)
                    self.ps2d_centers.append((float(np.mean(self.k_perp[m])), float(np.mean(self.k_par[m]))))

        # 3) Wedge-matched anisotropic log-Gabor / Gaussian bandpass filters for 3D scattering
        # Centers placed at quantiles of the surviving EoR window W(k) -> zero energy leakage
        # and guaranteed support even under the full horizon wedge!
        self.wst_filters: List[np.ndarray] = []
        kp_win = self.k_perp[self.window_mask]
        kz_win = self.k_par[self.window_mask]
        kp_centers = [float(np.quantile(kp_win, q)) for q in (0.20, 0.55, 0.85)]
        kz_centers = [float(np.quantile(kz_win, q)) for q in (0.25, 0.75)]
        for kpc in kp_centers:
            for kzc in kz_centers:
                lp = (np.log(np.maximum(self.k_perp, 1e-6)) - math.log(max(kpc, 1e-4))) / 0.55
                lz = (np.log(np.maximum(self.k_par, 1e-6)) - math.log(max(kzc, 1e-4))) / 0.55
                flt = np.exp(-0.5 * (lp ** 2 + lz ** 2)) * self.window_mask
                if float(flt.sum()) > 10.0:
                    flt = flt / (math.sqrt(float((flt ** 2).mean())) + 1e-12)
                    self.wst_filters.append(flt.astype(np.float32))

        # Fixed signal-to-noise matched linear filter inside W(k) for real-space topology/EDT:
        # downweights extreme high-k_perp thermal noise dominated modes (e.g. k_perp > 0.35 cMpc^-1)
        # using ONLY instrument noise P_N(k_perp) and a fixed fiducial power scale P_fid(k)
        p_fid = 2.0e4 * np.power(np.maximum(self.k_mag, 0.05) / 0.1, -2.0)  # mK^2 cMpc^3
        pn_eff = np.maximum(self.pn_k_mK2_cmpc3 * (self.beam_k.astype(np.float64) ** 2), 1e-6)
        p_sig_beam = p_fid * (self.beam_k.astype(np.float64) ** 2)
        if self.cfg.noise_scale > 0.0:
            wiener = p_sig_beam / (p_sig_beam + (self.cfg.noise_scale ** 2) * pn_eff)
        else:
            wiener = np.ones_like(p_sig_beam)
        # 4) Hermitian weighting array for exact Parseval power averages
        self.herm_w = np.full(self.k_mag.shape, 2.0, dtype=np.float64)
        self.herm_w[:, :, 0] = 1.0
        if self.n_grid % 2 == 0:
            self.herm_w[:, :, -1] = 1.0

        self.wiener_k = np.where(self.window_mask, wiener, 0.0).astype(np.float32)
        var_w_noi = (
            (self.noise_amp_k.astype(np.float64) ** 2)
            * (self.beam_k.astype(np.float64) ** 2)
            * (self.wiener_k.astype(np.float64) ** 2)
            * self.herm_w
            / (self.n_grid ** 6)
        )
        # Characteristic amplitude scale of the Wiener-filtered cube (strictly data-independent!)
        var_w_sig = (
            p_fid
            * (self.beam_k.astype(np.float64) ** 2)
            * (self.wiener_k.astype(np.float64) ** 2)
            * (self.window_mask.astype(np.float64))
            * self.herm_w
            / (self.box_len ** 3)
        )
        self.wiener_amp_scale_mK = max(math.sqrt(float(var_w_noi.sum() + var_w_sig.sum())), 1e-3)

        # 5) Sub-slab PS2D masks (for PS2D-z lightcone-aware 2-point baseline, 3 LOS slabs)
        self.sub_n = self.n_grid // 3
        sub_l = self.sub_n * self.dx
        kr_sub = 2.0 * math.pi * np.fft.rfftfreq(self.sub_n, d=self.dx)
        kf_perp = 2.0 * math.pi * np.fft.fftfreq(self.n_grid, d=self.dx)
        kxs, kys, kzs = np.meshgrid(kf_perp, kf_perp, kr_sub, indexing="ij")
        kps = np.sqrt(kxs ** 2 + kys ** 2)
        kas = np.abs(kzs)
        if self.cfg.wedge_mode == "none" and self.cfg.wedge_m_override is None:
            w_sub = (kps > max(1e-9, self.k_perp_min)) & (kps <= self.k_perp_max)
        else:
            w_sub = (
                (kps > max(1e-9, self.k_perp_min))
                & (kps <= self.k_perp_max)
                & (kas > self.wedge_m * kps + self.wedge_b)
            )
        ep_s = np.geomspace(kp_lo, kp_hi, 5)
        ez_s = np.geomspace(max(2.0 * math.pi / sub_l * 0.99, kz_lo), kz_hi, 5)
        self.sub_ps2d_masks: List[np.ndarray] = []
        for i in range(4):
            for j in range(4):
                m = w_sub & (kps >= ep_s[i]) & (kps < ep_s[i + 1]) & (kas >= ez_s[j]) & (kas < ez_s[j + 1])
                if int(m.sum()) >= 6:
                    self.sub_ps2d_masks.append(m)
        self.sub_herm_w = np.full(kps.shape, 2.0, dtype=np.float64)
        self.sub_herm_w[:, :, 0] = 1.0
        if self.sub_n % 2 == 0:
            self.sub_herm_w[:, :, -1] = 1.0
        self.sub_vol = (self.box_len ** 2) * sub_l
        self.sub_n3 = (self.n_grid ** 2) * self.sub_n

    def observe(
        self,
        t_b_mK: np.ndarray,
        rng: np.random.Generator,
        extra_foreground_k: np.ndarray | None = None,
        phase_randomize: bool = False,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Apply channel mean subtraction, PSF beam, thermal noise, and EoR-window mask.

        Returns (t_obs_real, t_obs_k) where t_obs_k == 0 strictly wherever W(k) == 0.
        Note: for phase_randomize=True, Fourier phases inside W(k)==1 are uniformly
        randomized (exact Gaussian surrogate with identical 3D P(k), PSF, noise, and wedge!).
        """
        n = self.n_grid
        # Remove per-frequency-channel mean (interferometer k_perp=0 blindness)
        t_sub = np.asarray(t_b_mK, dtype=np.float32)
        t_sub = t_sub - t_sub.mean(axis=(0, 1), keepdims=True)
        tk = np.fft.rfftn(t_sub)

        # Add thermal noise drawn in k-space (Wait: Hermitian symmetry guaranteed via real white field!)
        if self.cfg.noise_scale > 0.0:
            wn = rng.standard_normal((n, n, n)).astype(np.float32)
            wn_k = np.fft.rfftn(wn) / (n ** 1.5)
            # Noise also smoothed in real-space naturally weighted visibility grid -> apply beam?
            # In natural weighting P_N(k_perp) is set by n(u) directly; signal is multiplied by beam_k
            # (or equivalently Wiener/matched PSF filter multiplies BOTH signal and noise by beam_k).
            # Here apply beam_k to signal+noise (matched imaging cube filter)!
            tot_k = (tk + wn_k * self.noise_amp_k) * self.beam_k
        else:
            tot_k = tk * self.beam_k

        if extra_foreground_k is not None:
            tot_k = tot_k + extra_foreground_k.astype(tot_k.dtype, copy=False)

        # Hard foreground-mode mask W(k) (strictly identical modes for ALL summaries)
        obs_k = np.where(self.window_mask, tot_k, np.complex64(0.0))

        if phase_randomize:
            # Generate real-space white Gaussian field, transform to k-space, rescale
            # every Fourier mode magnitude to |obs_k| -> exact Hermitian-symmetric
            # random phases with IDENTICAL 3D P(k) and IDENTICAL W(k) mask!
            sur = rng.standard_normal((n, n, n)).astype(np.float32)
            sur_k = np.fft.rfftn(sur)
            phases = sur_k / np.maximum(np.abs(sur_k), 1e-12)
            obs_k = np.abs(obs_k) * phases
            obs_k = np.where(self.window_mask, obs_k, 0.0 + 0.0j)

        obs_real = np.fft.irfftn(obs_k, s=(n, n, n)).astype(np.float32)
        return obs_real, obs_k.astype(np.complex64)

    def _compute_ps_features(self, obs_real: np.ndarray, obs_k: np.ndarray) -> Dict[str, np.ndarray]:
        n = self.n_grid
        vol = self.box_len ** 3
        pk3d = (np.abs(obs_k.astype(np.complex128)) ** 2) * vol / (n ** 6)
        hw = self.herm_w

        ps1d = np.array(
            [float((pk3d[m] * hw[m]).sum() / hw[m].sum()) for m in self.ps1d_masks],
            dtype=np.float64,
        )
        # Convert to dimensionless log(1 + Delta^2(k)) / log(P(k)) style + exact total var
        ps1d_k3 = np.array(self.ps1d_kcenters) ** 3 / (2.0 * math.pi ** 2)
        ps1d_feat = np.log1p(np.maximum(ps1d * ps1d_k3, 0.0))

        ps2d = np.array(
            [float((pk3d[m] * hw[m]).sum() / hw[m].sum()) for m in self.ps2d_masks],
            dtype=np.float64,
        )
        ps2d_k3 = np.array([kp ** 2 * kz / (2.0 * math.pi ** 2) for kp, kz in self.ps2d_centers])
        ps2d_feat = np.log1p(np.maximum(ps2d * ps2d_k3, 0.0))
        # Also include total std (mK) for amplitude stability
        var_tot = float(np.var(obs_real))
        ps1d_feat = np.concatenate([ps1d_feat, [math.log1p(var_tot)]])
        ps2d_feat = np.concatenate([ps2d_feat, [math.log1p(var_tot)]])

        # Lightcone-aware redshift-split PS2D (3 sub-slabs along LOS axis 2)
        sub_feats = []
        s = self.sub_n
        for idx in range(3):
            sl = obs_real[:, :, idx * s : (idx + 1) * s]
            sl_k = np.fft.rfftn(sl.astype(np.float64))
            pk_s = (np.abs(sl_k) ** 2) * self.sub_vol / (self.sub_n3 ** 2)
            v_s = np.array(
                [math.log1p(max(0.0, float((pk_s[m] * self.sub_herm_w[m]).sum() / self.sub_herm_w[m].sum())))
                 for m in self.sub_ps2d_masks],
                dtype=np.float64,
            )
            sub_feats.append(v_s)
        ps2dz_feat = np.concatenate(sub_feats + [ps2d_feat[-1:]])
        return {"PS1D": ps1d_feat, "PS2D": ps2d_feat, "PS2Dz": ps2dz_feat}

    def _compute_pdf_features(self, obs_real: np.ndarray) -> np.ndarray:
        # Global + 3-slab 1-point PDF moments and quantiles (captures ionized-plateau skewness!)
        feats = []
        s = self.sub_n
        for arr in (obs_real, obs_real[:, :, :s], obs_real[:, :, s:2*s], obs_real[:, :, 2*s:3*s]):
            x = arr.ravel().astype(np.float64)
            std = float(x.std())
            if std < 1e-8:
                feats.extend([0.0] * 10)
                continue
            z = x / std
            skew = float(np.mean(z ** 3))
            kurt = float(np.mean(z ** 4) - 3.0)
            qs = np.quantile(x, [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95])
            feats.extend([math.log1p(std), skew, kurt, *[float(q) for q in qs]])
        return np.array(feats, dtype=np.float64)

    def _compute_betti_mf_features(self, obs_w: np.ndarray, obs_real: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Exact 3D Betti curves (b0, b1, b2) & Minkowski functionals (V0, V1, chi) on matched filtered fields.

        Uses (i) the fixed instrument-Wiener-filtered cube obs_w (maximizes imaging SNR
        without peeking at targets or wedge modes) and (ii) a coarser Gaussian-smoothed
        version (sigma=1.2 voxels) to probe multi-scale connectivity.
        """
        vol_100 = (self.box_len ** 3) / (100.0 ** 3)
        thresholds = [-1.2, -0.6, 0.0, 0.6, 1.2]
        betti_feats: List[float] = []
        mf_feats: List[float] = []

        for sigma_vox in (0.0, 1.2):
            arr = obs_w if sigma_vox == 0.0 else gaussian_filter(obs_w, sigma=sigma_vox, mode="wrap")
            std = float(arr.std())
            z = arr / max(std, 1e-6)
            gx, gy, gz = np.gradient(z, self.dx)
            grad_mag = np.sqrt(gx ** 2 + gy ** 2 + gz ** 2)
            for v in thresholds:
                m = z < v
                v0 = float(m.mean())
                b0, b1, b2, chi = exact_cubical_betti_3d(m)
                betti_feats.extend([
                    math.log1p(b0 / vol_100),
                    math.log1p(b1 / vol_100),
                    math.log1p(b2 / vol_100),
                ])
                band = np.abs(z - v) < 0.18
                v1_band = float(grad_mag[band].sum() / (0.36 * z.size)) if band.any() else 0.0
                mf_feats.extend([v0, v1_band, chi / (vol_100 * 100.0)])
            if sigma_vox > 0.0:
                # Fixed absolute mK thresholds scaled to the data-independent instrument Wiener scale
                s_ref = self.wiener_amp_scale_mK
                for vm in (-0.8 * s_ref, 0.0, 0.8 * s_ref):
                    m = arr < vm
                    b0, b1, b2, _ = exact_cubical_betti_3d(m)
                    betti_feats.extend([
                        math.log1p(b0 / vol_100),
                        math.log1p(b1 / vol_100),
                        math.log1p(b2 / vol_100),
                    ])
                    mf_feats.append(float(m.mean()))

        # Anisotropic gradient statistics (transverse vs LOS) on Wiener-filtered field
        gx, gy, gz = np.gradient(obs_w, self.dx)
        g_perp = np.sqrt(gx ** 2 + gy ** 2)
        g_par = np.abs(gz)
        for p_arr in (g_perp, g_par):
            mf_feats.extend([
                float(np.mean(p_arr)),
                float(np.std(p_arr)),
                float(np.quantile(p_arr, 0.90)),
            ])
        return np.array(betti_feats, dtype=np.float64), np.array(mf_feats, dtype=np.float64)

    def _compute_edt_proxy_features(self, obs_w: np.ndarray) -> np.ndarray:
        """Directly target-matched EDT size distribution & Betti on cold-spot proxy masks.

        Operates strictly on the fixed Wiener-filtered EoR-window image obs_w
        (plus transverse 2D slice EDT, which is resilient to LOS wedge high-pass filtering).
        """
        arr = gaussian_filter(obs_w, sigma=1.0, mode="wrap")
        std = max(float(arr.std()), 1e-6)
        z = arr / std
        vol_100 = (self.box_len ** 3) / (100.0 ** 3)

        feats: List[float] = []
        s_ref = self.wiener_amp_scale_mK
        proxy_masks = [
            z < -0.5,
            z < 0.0,
            arr < -0.5 * s_ref,
            arr < 0.5 * s_ref,
        ]
        for m in proxy_masks:
            f = float(m.mean())
            feats.append(f)
            if f < 0.002 or f > 0.998:
                feats.extend([0.0] * 8)
                continue
            edt = distance_transform_edt(m, sampling=(self.dx, self.dx, self.dx))
            vals = edt[m]
            q25, q50, q75, q90 = np.quantile(vals, [0.25, 0.50, 0.75, 0.90])
            b0, b1, _, _ = exact_cubical_betti_3d(m)
            feats.extend([
                float(vals.mean()),
                float(vals.std()),
                float(q25),
                float(q50),
                float(q75),
                float(q90),
                math.log1p(b0 / vol_100),
                math.log1p(b1 / vol_100),
            ])
        # Transverse 2D slice EDT (resilient to k_par wedge loss)
        for m in (z < -0.4, z < 0.0):
            edt2d_vals = []
            for k in range(0, self.n_grid, 8):
                sl = m[:, :, k]
                if sl.any() and (~sl).any():
                    e2 = distance_transform_edt(sl, sampling=(self.dx, self.dx))
                    edt2d_vals.append(e2[sl])
            if edt2d_vals:
                ev = np.concatenate(edt2d_vals)
                q50, q90 = np.quantile(ev, [0.50, 0.90])
                feats.extend([float(ev.mean()), float(ev.std()), float(q50), float(q90)])
            else:
                feats.extend([0.0, 0.0, 0.0, 0.0])
        return np.array(feats, dtype=np.float64)

    def _compute_band_wst_features(self, obs_k: np.ndarray) -> np.ndarray:
        """Wedge-matched 3D anisotropic bandpass scattering transform & band skewness.

        Every bandpass filter is strictly multiplied by W(k), guaranteeing zero
        leakage from masked foreground modes.
        """
        n = self.n_grid
        feats: List[float] = []
        mods_k: List[np.ndarray] = []
        for flt in self.wst_filters:
            band_k = obs_k * flt
            band_r = np.fft.irfftn(band_k, s=(n, n, n)).astype(np.float32)
            abs_r = np.abs(band_r)
            s1 = float(abs_r.mean())
            std = float(band_r.std())
            z = band_r / max(std, 1e-6)
            skew = float(np.mean(z ** 3))
            kurt = float(np.mean(z ** 4) - 3.0)
            feats.extend([math.log1p(s1), math.log1p(std), skew, kurt])
            mods_k.append(np.fft.rfftn(abs_r))

        n_f = len(self.wst_filters)
        for i in range(n_f):
            for j in range(i, n_f):
                s2_r = np.fft.irfftn(mods_k[i] * self.wst_filters[j], s=(n, n, n))
                s2 = float(np.mean(np.abs(s2_r)))
                feats.append(math.log1p(s2))
        return np.array(feats, dtype=np.float64)

    def extract_all_summaries(self, obs_real: np.ndarray, obs_k: np.ndarray) -> Dict[str, np.ndarray]:
        ps = self._compute_ps_features(obs_real, obs_k)
        # Fixed instrument-Wiener-filtered EoR-window cube for image-domain NG summaries
        obs_wk = obs_k * self.wiener_k
        obs_w = np.fft.irfftn(obs_wk, s=(self.n_grid,) * 3, axes=(0, 1, 2)).astype(np.float32)
        pdf = self._compute_pdf_features(obs_w)
        betti, mf = self._compute_betti_mf_features(obs_w, obs_real)
        edt_p = self._compute_edt_proxy_features(obs_w)
        wst = self._compute_band_wst_features(obs_wk)
        return {
            "PS1D": ps["PS1D"],
            "PS2D": ps["PS2D"],
            "PS2Dz": ps["PS2Dz"],
            "PDF": pdf,
            "Betti": betti,
            "MF": mf,
            "EDTproxy": edt_p,
            "BandWST": wst,
        }


def build_feature_matrix(summaries: Dict[str, np.ndarray], keys: List[str]) -> np.ndarray:
    return np.concatenate([summaries[k] for k in keys], axis=1)
