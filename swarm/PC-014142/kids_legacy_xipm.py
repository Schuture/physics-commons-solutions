"""Self-contained KiDS-Legacy DR5 tomographic cosmic-shear xi_pm likelihood.

Uses the official KiDS-Legacy cosmic shear data release (Wright et al. 2025,
A&A 703, A158; Reischke et al. 2025, A&A 699, A124):
  - Data file: KiDS_Legacy_xipm.fits (xiP, xiM, COVMAT 378x378, NZ_SOURCE 6 bins)
  - Scale cuts: xi+ in [2.00, 300.00] arcmin, xi- in [4.00, 300.00] arcmin
    -> 189 + 168 = 357 data points
  - Exact pair-count angular bin averaging from data/cosmosis_xipm/*.ascii
  - Correlated photo-z shift prior covariance Nz_covariance.txt (6 bins)
  - Limber projection with exact model P_nl(k, z) + NLA intrinsic alignments
    (Bridle & King 2007, bk_corrected; optional redshift slope eta_IA)
  - Precomputed Bessel J_0 / J_4 pair-weighted transform matrices for fast eval

Notes on model-agnostic nonlinear spectrum:
  - Default uses CLASS HMCode2020 (with baryonic feedback log10T_heat_hmcode)
    or DM-only HMCode2020.
  - Also supports 'ratio_lcdm' mode where P_nl(k,z) = P_nl_ref(k,z) * P_lin(k,z)/P_lin_ref(k,z)
    and 'linear' mode to bound halo-model calibration uncertainty for non-LCDM models.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.special import j0, jv

C_KM_S = 299792.458
C1_RHO_CRIT = 0.0134  # Bridle & King (2007) / KiDS convention
ARCMIN_TO_RAD = np.pi / (180.0 * 60.0)


def _default_data_dir() -> Path:
    rel = Path(".tmp") / "data" / "kids_legacy" / "KiDS_Legacy_cosmic_shear_data_release" / "data"
    here = Path(__file__).resolve()
    for base in (here.parent, here.parents[1], here.parents[2] if len(here.parents) > 2 else here.parent, Path.cwd()):
        cand = base / rel
        if cand.is_dir():
            return cand
    return here.parents[1] / rel


class KiDSLegacyXiPM:
    """Tomographic KiDS-Legacy DR5 xi_pm likelihood (357 points after scale cuts)."""

    def __init__(
        self,
        data_dir: Optional[Path] = None,
        xip_cuts: Tuple[float, float] = (2.00, 300.00),
        xim_cuts: Tuple[float, float] = (4.00, 300.00),
        n_ell: int = 120,
        n_ell_fine: int = 6000,
        ell_min: float = 0.5,
        ell_max: float = 5.0e4,
        n_z_int: int = 110,
        use_pair_weights: bool = True,
        z_pivot_ia: float = 0.62,
    ):
        self.data_dir = Path(data_dir) if data_dir is not None else _default_data_dir()
        self.z_pivot_ia = z_pivot_ia
        self.use_pair_weights = use_pair_weights
        self.n_ell_fine = n_ell_fine

        fits_path = self.data_dir / "KiDS_Legacy_xipm.fits"
        with fits.open(fits_path) as hdul:
            cov_full = np.asarray(hdul["COVMAT"].data, dtype=float)
            xip = hdul["xiP"].data
            xim = hdul["xiM"].data
            nz_tab = hdul["NZ_SOURCE"].data

            self.bin1_p = np.asarray(xip["BIN1"], dtype=int)
            self.bin2_p = np.asarray(xip["BIN2"], dtype=int)
            self.angbin_p = np.asarray(xip["ANGBIN"], dtype=int)
            self.val_p = np.asarray(xip["VALUE"], dtype=float)
            self.ang_p = np.asarray(xip["ANG"], dtype=float)

            self.bin1_m = np.asarray(xim["BIN1"], dtype=int)
            self.bin2_m = np.asarray(xim["BIN2"], dtype=int)
            self.angbin_m = np.asarray(xim["ANGBIN"], dtype=int)
            self.val_m = np.asarray(xim["VALUE"], dtype=float)
            self.ang_m = np.asarray(xim["ANG"], dtype=float)

            self.z_low = np.asarray(nz_tab["Z_LOW"], dtype=float)
            self.z_mid = np.asarray(nz_tab["Z_MID"], dtype=float)
            self.z_high = np.asarray(nz_tab["Z_HIGH"], dtype=float)
            self.n_bins = 6
            self.nz_raw = np.vstack([np.asarray(nz_tab[f"BIN{i+1}"], dtype=float) for i in range(self.n_bins)])

        # Normalize n(z) on Z_MID grid using bin widths (Z_HIGH - Z_LOW)
        self.dz_hist = self.z_high - self.z_low
        # Also prepare fine z grid for shifted n(z - dz_i) interpolation
        self.z_int = np.linspace(0.005, min(float(self.z_high[-1]), 3.98), n_z_int)
        # Pad raw n(z) with zeros at edges for clean cubic shifting
        z_pad = np.concatenate([[self.z_low[0] - 0.5 * self.dz_hist[0]], self.z_mid, [self.z_high[-1] + 0.5 * self.dz_hist[-1]]])
        self._nz_splines = []
        for i in range(self.n_bins):
            y = self.nz_raw[i] / max(float(np.sum(self.nz_raw[i] * self.dz_hist)), 1e-30)
            y_pad = np.concatenate([[0.0], y, [0.0]])
            self._nz_splines.append(CubicSpline(z_pad, y_pad, extrapolate=False))

        # Load correlated photo-z shift covariance (6x6)
        self.nz_cov = np.loadtxt(self.data_dir / "Nz_covariance.txt")
        self.nz_chol = cho_factor(self.nz_cov, lower=True)

        # Build data vector and scale-cut mask
        mask_p = (self.ang_p >= xip_cuts[0]) & (self.ang_p <= xip_cuts[1])
        mask_m = (self.ang_m >= xim_cuts[0]) & (self.ang_m <= xim_cuts[1])
        self.mask_p = mask_p
        self.mask_m = mask_m
        self.keep_mask = np.concatenate([mask_p, mask_m])
        self.data_vec = np.concatenate([self.val_p[mask_p], self.val_m[mask_m]])
        self.n_data = int(self.data_vec.shape[0])
        self.cov = cov_full[np.ix_(self.keep_mask, self.keep_mask)]
        self.cov_chol = cho_factor(self.cov, lower=True)

        # Unique tomographic pairs (21 pairs, sorted identically to data)
        self.pairs = []
        for i in range(1, self.n_bins + 1):
            for j in range(i, self.n_bins + 1):
                self.pairs.append((i, j))
        self.pair_to_idx = {p: k for k, p in enumerate(self.pairs)}
        self.n_pairs = len(self.pairs)

        # Coarse ell grid for Limber C_ell, fine ell grid for exact Bessel J_0 / J_4 quadrature!
        self.ell = np.geomspace(ell_min, ell_max, n_ell)
        self.lnell = np.log(self.ell)
        self.ell_fine = np.geomspace(ell_min, ell_max, n_ell_fine)
        self.lnell_fine = np.log(self.ell_fine)
        # Trapezoid weights for int l dl / (2 pi) = int (l^2 / (2 pi)) d ln l on fine grid
        dlnf = np.empty_like(self.lnell_fine)
        dlnf[0] = 0.5 * (self.lnell_fine[1] - self.lnell_fine[0])
        dlnf[-1] = 0.5 * (self.lnell_fine[-1] - self.lnell_fine[-2])
        dlnf[1:-1] = 0.5 * (self.lnell_fine[2:] - self.lnell_fine[:-2])
        # High-ell Gaussian roll-off above ell = 3e4 only to eliminate ringing past k_extrap
        taper = np.exp(-0.5 * (self.ell_fine / 4.0e4) ** 4)
        w_ell = (self.ell_fine ** 2 / (2.0 * np.pi)) * dlnf * taper
        self._w_ell = w_ell

        # Angular bin edges matching KiDS-Legacy 9 log bins in [2.0, 300.0] arcmin
        ang_edges = np.geomspace(2.0, 300.0, 10)
        self._pair_idx_vec = np.empty(self.n_data, dtype=int)
        self._W_vec = np.empty((self.n_data, n_ell_fine), dtype=float)
        self._is_plus = np.empty(self.n_data, dtype=bool)
        self._ang_eff_check = np.empty(self.n_data, dtype=float)

        ascii_dir = self.data_dir / "cosmosis_xipm"
        pair_ascii = {}
        if self.use_pair_weights and ascii_dir.is_dir():
            for (i, j) in self.pairs:
                fn = ascii_dir / f"XI_KiDS_Legacy_NScomb_nBins_6_Bin{i}_Bin{j}.ascii"
                raw = np.loadtxt(fn, skiprows=1)
                pair_ascii[(i, j)] = (raw[:, 1], raw[:, 10])

        row = 0
        for kind, b1s, b2s, abs_, angs, mask in [
            ("p", self.bin1_p, self.bin2_p, self.angbin_p, self.ang_p, mask_p),
            ("m", self.bin1_m, self.bin2_m, self.angbin_m, self.ang_m, mask_m),
        ]:
            order = 0 if kind == "p" else 4
            bessel_fn = j0 if order == 0 else (lambda x: jv(4, x))
            for k in range(len(b1s)):
                if not mask[k]:
                    continue
                i, j = int(b1s[k]), int(b2s[k])
                ab = int(abs_[k])
                ang_eff = float(angs[k])
                self._pair_idx_vec[row] = self.pair_to_idx[(i, j)]
                self._is_plus[row] = (kind == "p")
                if (i, j) in pair_ascii:
                    r_fine, w_fine = pair_ascii[(i, j)]
                    lo, hi = ang_edges[ab - 1], ang_edges[ab]
                    sel = (r_fine >= lo) & (r_fine < hi)
                    if np.any(sel):
                        rf = r_fine[sel]
                        wf = w_fine[sel]
                        wf = wf / np.sum(wf)
                        self._ang_eff_check[row] = float(np.sum(wf * rf))
                        if len(rf) > 20:
                            sub_edges = np.geomspace(lo, hi, 19)
                            r_sub = []
                            w_sub = []
                            for s in range(18):
                                m_s = (rf >= sub_edges[s]) & (rf < sub_edges[s + 1])
                                if np.any(m_s):
                                    ws = float(np.sum(wf[m_s]))
                                    r_sub.append(float(np.sum(wf[m_s] * rf[m_s]) / ws))
                                    w_sub.append(ws)
                            rf = np.array(r_sub)
                            wf = np.array(w_sub) / np.sum(w_sub)
                        th_rad = rf * ARCMIN_TO_RAD
                        # Chunked accumulation avoids large temp allocations
                        J_avg = np.zeros(n_ell_fine, dtype=float)
                        for r_val, w_val in zip(th_rad, wf):
                            J_avg += w_val * bessel_fn(r_val * self.ell_fine)
                        self._W_vec[row] = w_ell * J_avg
                    else:
                        self._ang_eff_check[row] = ang_eff
                        self._W_vec[row] = w_ell * bessel_fn(ang_eff * ARCMIN_TO_RAD * self.ell_fine)
                else:
                    self._ang_eff_check[row] = ang_eff
                    self._W_vec[row] = w_ell * bessel_fn(ang_eff * ARCMIN_TO_RAD * self.ell_fine)
                row += 1

        # Verify meanr vs FITS ANG
        fits_ang = np.concatenate([self.ang_p[mask_p], self.ang_m[mask_m]])
        self.max_ang_mismatch_pct = float(100.0 * np.max(np.abs(self._ang_eff_check - fits_ang) / fits_ang))

    def _shifted_nz(self, dz: Optional[np.ndarray] = None) -> np.ndarray:
        """Return normalized n_i(z) evaluated on self.z_int with additive photo-z shifts dz_i."""
        out = np.zeros((self.n_bins, len(self.z_int)), dtype=float)
        for i in range(self.n_bins):
            shift = 0.0 if dz is None else float(dz[i])
            vals = self._nz_splines[i](self.z_int - shift)
            vals = np.where(np.isfinite(vals) & (vals > 0.0), vals, 0.0)
            norm = float(np.trapezoid(vals, self.z_int))
            if norm > 0.0:
                vals /= norm
            out[i] = vals
        return out

    def dz_prior_chi2(self, dz: np.ndarray) -> float:
        return float(dz @ cho_solve(self.nz_chol, dz))

    def compute_cl_components(
        self,
        cosmo,
        dz: Optional[np.ndarray] = None,
        eta_ia: float = 0.0,
        k_max_class: float = 20.0,
        k_extrap_max: float = 500.0,
        pk_mode: str = "nonlinear",
        pk_ref_ratio: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Compute (Cl_GG, Cl_GI, Cl_II) each of shape (n_pairs, n_ell) on self.ell.

        Here total Cl = Cl_GG + A_IA * Cl_GI + A_IA^2 * Cl_II (so profiling over A_IA
        is an exact 1-D quartic polynomial, <0.05 ms per evaluation!).
        pk_mode:
          - 'nonlinear': exact cosmo.pk(k, z) (e.g. HMCode2020 + baryonic feedback)
          - 'linear': cosmo.pk_lin(k, z)
          - 'ratio': pk_ref_nl(k, z) * (cosmo.pk_lin(k, z) / pk_ref_lin(k, z))
                     where pk_ref_ratio = (k_arr, z_arr, ratio_nl_over_lin_ref)
        """
        bg = cosmo.get_background()
        z_bg = bg["z"][::-1]
        chi_bg = bg["comov. dist."][::-1]  # Mpc
        H_bg = bg["H [1/Mpc]"][::-1]      # Mpc^-1 (aH/a = H/c)

        z = self.z_int
        chi = np.interp(z, z_bg, chi_bg)
        H_z = np.interp(z, z_bg, H_bg)  # dz/dchi = H(z) in Mpc^-1!
        dchi = np.empty_like(chi)
        dchi[0] = 0.5 * (chi[1] - chi[0])
        dchi[-1] = 0.5 * (chi[-1] - chi[-2])
        dchi[1:-1] = 0.5 * (chi[2:] - chi[:-2])

        H0_Mpc = cosmo.h() / C_KM_S * 100.0
        Om0 = cosmo.Omega_m()
        nz = self._shifted_nz(dz)

        # Lensing efficiency kernel q_G[i, iz] = 1.5 * H0^2 * Om0 * (1+z) * chi * int_z n_i(z') (chi'-chi)/chi' dz'
        q_G = np.zeros((self.n_bins, len(z)), dtype=float)
        dz_grid = np.empty_like(z)
        dz_grid[0] = 0.5 * (z[1] - z[0])
        dz_grid[-1] = 0.5 * (z[-1] - z[-2])
        dz_grid[1:-1] = 0.5 * (z[2:] - z[:-2])
        for i in range(self.n_bins):
            # Reverse cumulative integrals: I0(z) = int_z n(z') dz', I1(z) = int_z n(z')/chi(z') dz'
            w_n = nz[i] * dz_grid
            I0 = np.cumsum(w_n[::-1])[::-1]
            I1 = np.cumsum((w_n / np.maximum(chi, 1e-10))[::-1])[::-1]
            g_i = np.maximum(0.0, I0 - chi * I1)
            q_G[i] = 1.5 * (H0_Mpc ** 2) * Om0 * (1.0 + z) * chi * g_i

        # NLA IA kernel (per unit A_IA): q_IA[i, iz] = -C1_rho_crit * Om0 / D(z) * ((1+z)/(1+z0))^eta_ia * n_i(z) * H(z)
        # Use large-scale linear growth factor D(z) normalized to D(0)=1
        p0_ref = float(cosmo.pk_lin(0.01, 0.0))
        D_z = np.array([np.sqrt(max(float(cosmo.pk_lin(0.01, float(zz))), 1e-30) / p0_ref) for zz in z])
        ia_fac = -C1_RHO_CRIT * Om0 / np.maximum(D_z, 1e-6) * ((1.0 + z) / (1.0 + self.z_pivot_ia)) ** eta_ia
        q_IA = nz * (ia_fac * H_z)[None, :]

        # Evaluate P(k, z) on a fast (k, z) table then interpolate to k = (ell + 0.5) / chi
        k_cls = np.geomspace(1e-4, k_max_class, 130)
        ln_k_cls = np.log(k_cls)
        use_nl = (pk_mode == "nonlinear")
        if pk_mode == "ratio" and pk_ref_ratio is not None:
            k_ref_r, z_ref_r, nl_over_lin_ref = pk_ref_ratio
            ln_k_ref = np.log(k_ref_r)

        pk_mat = np.zeros((len(z), len(k_cls)), dtype=float)
        if hasattr(cosmo, "get_pk_all") and pk_mode != "ratio":
            pk_vals = cosmo.get_pk_all(k_cls, z, nonlinear=use_nl)
            # CLASS returns shape (len(k), len(z)) or (len(z), len(k))
            if pk_vals.shape == (len(k_cls), len(z)):
                pk_mat = pk_vals.T
            else:
                pk_mat = pk_vals
        else:
            for iz, zz in enumerate(z):
                zf = float(zz)
                for ik, kk in enumerate(k_cls):
                    if use_nl:
                        pk_mat[iz, ik] = float(cosmo.pk(float(kk), zf))
                    else:
                        pk_mat[iz, ik] = float(cosmo.pk_lin(float(kk), zf))
                if pk_mode == "ratio" and pk_ref_ratio is not None:
                    # Interpolate reference HMCode boost factor P_nl/P_lin at this z
                    iz_r = int(np.argmin(np.abs(z_ref_r - zf)))
                    boost = np.interp(ln_k_cls, ln_k_ref, nl_over_lin_ref[iz_r])
                    pk_mat[iz] *= boost

        # Compute power-law tail slope near k_max_class for clean extrapolation to k_extrap_max
        ln_p_cls = np.log(np.maximum(pk_mat, 1e-40))
        slope_hi = (ln_p_cls[:, -1] - ln_p_cls[:, -5]) / (ln_k_cls[-1] - ln_k_cls[-5])
        slope_hi = np.clip(slope_hi, -4.0, -0.5)

        # Limber integral: C_ell^{ij} = sum_iz (dchi[iz] / chi[iz]^2) * q_i * q_j * P((ell+0.5)/chi, z)
        ell_p = self.ell + 0.5
        P_iz_ell = np.zeros((len(z), len(self.ell)), dtype=float)
        lnk0 = ln_k_cls[0]
        lnk1 = ln_k_cls[-1]
        for iz in range(len(z)):
            if chi[iz] < 1.0:
                continue
            k_q = ell_p / chi[iz]
            lnk_q = np.log(k_q)
            lp = np.interp(lnk_q, ln_k_cls, ln_p_cls[iz])
            hi = lnk_q > lnk1
            if np.any(hi):
                lp[hi] = ln_p_cls[iz, -1] + slope_hi[iz] * (lnk_q[hi] - lnk1)
            out_hi = k_q > k_extrap_max
            out_lo = lnk_q < lnk0
            p_row = np.exp(lp)
            p_row[out_hi] = 0.0
            p_row[out_lo] = 0.0
            P_iz_ell[iz] = p_row * (dchi[iz] / (chi[iz] ** 2))

        Cl_GG = np.zeros((self.n_pairs, len(self.ell)), dtype=float)
        Cl_GI = np.zeros((self.n_pairs, len(self.ell)), dtype=float)
        Cl_II = np.zeros((self.n_pairs, len(self.ell)), dtype=float)
        for pid, (i1, j1) in enumerate(self.pairs):
            i, j = i1 - 1, j1 - 1
            Cl_GG[pid] = (q_G[i] * q_G[j]) @ P_iz_ell
            Cl_GI[pid] = (q_G[i] * q_IA[j] + q_IA[i] * q_G[j]) @ P_iz_ell
            Cl_II[pid] = (q_IA[i] * q_IA[j]) @ P_iz_ell
        return Cl_GG, Cl_GI, Cl_II

    def cl_to_xipm(self, Cl: np.ndarray) -> np.ndarray:
        """Transform Cl of shape (n_pairs, n_ell) to 357-pt xi_pm via fine Bessel quadrature."""
        # Interpolate smooth Cl (cubic spline in ln ell) onto self.ell_fine
        spl = CubicSpline(self.lnell, Cl, axis=1)
        Cl_fine = spl(self.lnell_fine)
        return np.einsum("ij,ij->i", self._W_vec, Cl_fine[self._pair_idx_vec])

    def chi2_from_cl(self, Cl: np.ndarray) -> float:
        pred = self.cl_to_xipm(Cl)
        diff = self.data_vec - pred
        return float(diff @ cho_solve(self.cov_chol, diff))

    def chi2(
        self,
        cosmo,
        A_IA: float = 0.0,
        dz: Optional[np.ndarray] = None,
        eta_ia: float = 0.0,
        pk_mode: str = "nonlinear",
        pk_ref_ratio: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
        include_dz_prior: bool = True,
        k_max_class: float = 20.0,
    ) -> float:
        Cl_GG, Cl_GI, Cl_II = self.compute_cl_components(
            cosmo, dz=dz, eta_ia=eta_ia, k_max_class=k_max_class,
            pk_mode=pk_mode, pk_ref_ratio=pk_ref_ratio,
        )
        c2 = self.chi2_from_cl(Cl_GG + A_IA * Cl_GI + (A_IA * A_IA) * Cl_II)
        if include_dz_prior and dz is not None:
            c2 += self.dz_prior_chi2(dz)
        return c2

    def chi2_profile_aia(
        self,
        cosmo,
        aia_bounds: Tuple[float, float] = (-2.0, 4.0),
        dz: Optional[np.ndarray] = None,
        eta_ia: float = 0.0,
        pk_mode: str = "nonlinear",
        pk_ref_ratio: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
        include_dz_prior: bool = True,
        k_max_class: float = 20.0,
    ) -> Tuple[float, float, Dict[str, np.ndarray]]:
        """Profile chi2 exactly over A_IA in aia_bounds (<0.05 ms after Cl computation)."""
        Cl_GG, Cl_GI, Cl_II = self.compute_cl_components(
            cosmo, dz=dz, eta_ia=eta_ia, k_max_class=k_max_class,
            pk_mode=pk_mode, pk_ref_ratio=pk_ref_ratio,
        )
        xi_G = self.cl_to_xipm(Cl_GG)
        xi_GI = self.cl_to_xipm(Cl_GI)
        xi_II = self.cl_to_xipm(Cl_II)
        d = self.data_vec - xi_G
        # Evaluate quartic polynomial chi2(A) = (d - A*xi_GI - A^2*xi_II)^T C^-1 (same)
        # Precompute 6 inner products -> exact evaluation in nanoseconds!
        Cd = cho_solve(self.cov_chol, d)
        C1 = cho_solve(self.cov_chol, xi_GI)
        C2 = cho_solve(self.cov_chol, xi_II)
        c0 = float(d @ Cd)
        c1 = -2.0 * float(xi_GI @ Cd)
        c2 = float(xi_GI @ C1) - 2.0 * float(xi_II @ Cd)
        c3 = 2.0 * float(xi_GI @ C2)
        c4 = float(xi_II @ C2)
        # Find exact real minimum on [lo, hi] via derivative cubic roots + endpoints
        lo, hi = aia_bounds
        roots = np.roots([4.0 * c4, 3.0 * c3, 2.0 * c2, c1])
        cands = [lo, hi]
        for r in roots:
            if abs(r.imag) < 1e-9 and lo <= r.real <= hi:
                cands.append(float(r.real))
        best_a, best_c = lo, np.inf
        for a in cands:
            val = c0 + a * (c1 + a * (c2 + a * (c3 + a * c4)))
            if val < best_c:
                best_c = val
                best_a = a
        if include_dz_prior and dz is not None:
            best_c += self.dz_prior_chi2(dz)
        return float(best_c), float(best_a), {"xi_G": xi_G, "xi_GI": xi_GI, "xi_II": xi_II}

    def chi2_profile_nuisance(
        self,
        cosmo,
        aia_bounds: Tuple[float, float] = (-2.0, 4.0),
        pk_mode: str = "nonlinear",
        pk_ref_ratio: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
        k_max_class: float = 20.0,
    ) -> Tuple[float, float, np.ndarray]:
        """Profile chi2 over A_IA AND the 6 correlated photo-z shift parameters dz_1..6."""
        # Start from dz = 0, run compact 2-pass coordinate / Powell refinement
        c0, a0, _ = self.chi2_profile_aia(cosmo, aia_bounds, dz=None, pk_mode=pk_mode, pk_ref_ratio=pk_ref_ratio, k_max_class=k_max_class)
        # Use white uncorrelated coordinates u ~ N(0, I_6), dz = L @ u
        L = self.nz_chol[0]
        def obj(u):
            if np.any(np.abs(u) > 4.0):
                return 1e12
            dz = L @ u
            c, _, _ = self.chi2_profile_aia(cosmo, aia_bounds, dz=dz, pk_mode=pk_mode, pk_ref_ratio=pk_ref_ratio,
                                             include_dz_prior=False, k_max_class=k_max_class)
            return c + float(u @ u)
        # Note: use cached P(k,z) inside a fast helper for production if needed; here 25 evals is ~1.5 s.
        res = minimize(obj, np.zeros(self.n_bins), method="Powell", options={"xtol": 0.05, "ftol": 0.05, "maxiter": 2, "maxfev": 60})
        u_best = res.x
        dz_best = L @ u_best
        c_best, a_best, _ = self.chi2_profile_aia(cosmo, aia_bounds, dz=dz_best, pk_mode=pk_mode, pk_ref_ratio=pk_ref_ratio,
                                                  include_dz_prior=True, k_max_class=k_max_class)
        if c0 < c_best:
            return c0, a0, np.zeros(self.n_bins)
        return float(c_best), float(a_best), dz_best
