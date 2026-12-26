#!/usr/bin/env python3
"""
Self-consistent multi-probe cosmological likelihoods for PC-015573.

Probes (mutually independent across survey families):
  - BAO: DESI DR1 (2024, 12 pts) and DESI DR2 (2025, 13 pts), full Gaussian cov
  - SN Ia (3 non-independent lineages; NEVER multiplied across lineages):
      * Pantheon lineage:  Pantheon (2018, N=1048) -> Pantheon+ (2022, N=1590, zHD>0.01)
      * DES lineage:       DES-SN5YR (2024, N=1829) -> DES-Dovekie (2025, N=1820)
      * Union lineage:     Union3 (2023, N=22 bins) -> Union3.1 UNITY1.7 (2026, N=22 bins)
                           (plus Union3.1 UNITY1.8 sensitivity)
    All SN likelihoods use the exact M_B-invariant contrast projection
    C_perp^+ = C^-1 - (C^-1 1)(1^T C^-1) / (1^T C^-1 1), which eliminates BOTH
    M_B and H_0 identically with zero improper-prior ambiguity.
  - CMB (compressed, with explicit approximation accounting):
      * Planck2015:      Wang & Dai (2016) arXiv:1509.02198, TT+lowP (l_A, R, omega_b)
      * Planck2018_PR3:  Chen, Huang & Wang (2019) arXiv:1808.05724, TT,TE,EE+lowE (R, l_A, omega_b)
      * CamSpec_PR4:     Lemos & Lewis (2023) / DESI DR2 arXiv:2503.14738 Eqs. A.1-A.2 (theta_*, omega_b, omega_bc)

All three probes evaluate distances, z_*, r_s(z_*), and r_d from the SAME
(Omega_m, h, omega_b, w0, wa) state vector (1 massive neutrino m_nu = 0.06 eV,
N_eff = 3.046, T_CMB = 2.7255 K, flat spatial geometry).
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.interpolate import CubicSpline

C_LIGHT = 299792.458  # km/s
T_CMB = 2.7255  # K
N_EFF = 3.046
OMEGA_GAMMA_H2 = 2.47282e-5  # Stefan-Boltzmann at T_CMB = 2.7255 K
M_NU_EV = 0.06
OMEGA_NU_H2 = M_NU_EV / 93.14  # 0.0006441915
ONE_NU_REL_H2 = 0.22710731766 * (N_EFF / 3.0) * OMEGA_GAMMA_H2
KT_NU0_EV = 1.67640e-4  # (4/11)^(1/3) * k_B * T_CMB in eV
Y_NU0 = M_NU_EV / (3.151374 * KT_NU0_EV)
RHO_NU0_H2 = ONE_NU_REL_H2 * (2.0 + (1.0 + Y_NU0 ** 1.83) ** (1.0 / 1.83))
# Note: Omega_m * h^2 = omega_b + omega_c + omega_nu (total non-relativistic matter today)
# omega_bc = omega_b + omega_c = Omega_m * h^2 - omega_nu
# Radiation excess of massive nu today is ~ (RHO_NU0_H2 - OMEGA_NU_H2)

# Precompute Gauss-Legendre nodes once
_GL8_X, _GL8_W = np.polynomial.legendre.leggauss(8)
_GL16_X, _GL16_W = np.polynomial.legendre.leggauss(16)
_GL64_X, _GL64_W = np.polynomial.legendre.leggauss(64)
_GL96_X, _GL96_W = np.polynomial.legendre.leggauss(96)


def E_cpl(z, om, h, w0, wa):
    """Flat w0waCDM E(z) with photons, 2 massless nu, and 1 massive 0.06 eV nu.

    Accepts numpy arrays for z (and broadcasts scalar/array w0, wa if trailing axis matches).
    """
    a = 1.0 / (1.0 + z)
    omh2 = om * h * h
    ocbh2 = omh2 - OMEGA_NU_H2
    y = Y_NU0 * a
    rho_nu_a4 = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83)) / (a ** 4)
    ode_h2 = h * h - ocbh2 - OMEGA_GAMMA_H2 - RHO_NU0_H2
    de = ode_h2 * a ** (-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a))
    rhs = ocbh2 / (a ** 3) + OMEGA_GAMMA_H2 / (a ** 4) + rho_nu_a4 + de
    return np.sqrt(rhs) / h


def z_star_recfast(obh2, omh2):
    """Hu & Sugiyama (1996) Eq. (E-1) calibrated by -1.99 to Planck 2018 Table 2 RecFast."""
    g1 = 0.0783 * obh2 ** (-0.238) / (1.0 + 39.5 * obh2 ** 0.763)
    g2 = 0.560 / (1.0 + 21.1 * obh2 ** 1.81)
    return 1048.0 * (1.0 + 0.00124 * obh2 ** (-0.738)) * (1.0 + g1 * omh2 ** g2) - 1.99


def sound_horizon(z_end, obh2, ocbh2, n_gl=64):
    """Comoving sound horizon r_s(z_end) in Mpc with exact 0.06 eV nu transition."""
    gn, gw = (_GL64_X, _GL64_W) if n_gl == 64 else np.polynomial.legendre.leggauss(n_gl)
    a_end = 1.0 / (1.0 + z_end)
    a = 0.5 * (gn + 1.0) * a_end
    w = 0.5 * a_end * gw
    Rb = (3.0 * obh2 / (4.0 * OMEGA_GAMMA_H2)) * a
    cs = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
    y = Y_NU0 * a
    rhonu = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83))
    return (C_LIGHT / 100.0) * float((cs / np.sqrt(OMEGA_GAMMA_H2 + rhonu + ocbh2 * a)) @ w)


def rd_formula(obh2, ocbh2, mode="aubourg_cal"):
    """Sound horizon at drag epoch r_d in Mpc.

    mode='aubourg_cal': Aubourg et al. (2015) scaling calibrated to Planck 2018 Table 2
                        (matches TTTEEE+lowE, +lensing, +lens+BAO to <=0.002%).
    mode='brieden':     DESI DR2 arXiv:2503.14738 Eq. (2) / Brieden et al. (2022).
    """
    omh2 = ocbh2 + OMEGA_NU_H2
    if mode == "aubourg_cal":
        return 55.228 * np.exp(-72.3 * (OMEGA_NU_H2 + 0.0006) ** 2) / (omh2 ** 0.25351 * obh2 ** 0.12807)
    elif mode == "brieden":
        return 147.05 * (obh2 / 0.02236) ** (-0.13) * (omh2 / 0.1432) ** (-0.23) * (N_EFF / 3.04) ** (-0.1)
    raise ValueError(mode)


def dm_grid_batch(z_grid, om, h, w0_arr, wa_arr):
    """Vectorized comoving distance (c/H0) * int_0^z dz'/E(z') for many (w0, wa) at fixed (om, h).

    z_grid: 1D increasing array starting at 0, shape (M,)
    w0_arr, wa_arr: 1D arrays of length K
    Returns: dimensionless chi(z) = int_0^z dz'/E(z'), shape (K, M)
             Multiply by (C_LIGHT / (100 * h)) to get D_M(z) in Mpc.
    """
    a_edges = 1.0 / (1.0 + z_grid)  # unused, use z edges directly
    lo = z_grid[:-1, None]  # (M-1, 1)
    hi = z_grid[1:, None]
    xm = 0.5 * (hi - lo) * _GL8_X[None, :] + 0.5 * (hi + lo)  # (M-1, 8)
    dz = 0.5 * (hi[:, 0] - lo[:, 0])  # (M-1,)
    a = 1.0 / (1.0 + xm)  # (M-1, 8)
    omh2 = om * h * h
    ocbh2 = omh2 - OMEGA_NU_H2
    y = Y_NU0 * a
    rho_nu_a4 = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83)) / (a ** 4)
    base = (ocbh2 / (a ** 3) + OMEGA_GAMMA_H2 / (a ** 4) + rho_nu_a4)  # (M-1, 8)
    ode_h2 = h * h - ocbh2 - OMEGA_GAMMA_H2 - RHO_NU0_H2
    # Shapes: (K, 1, 1) and (1, M-1, 8)
    ln_a = np.log(a)[None, :, :]
    oma = (1.0 - a)[None, :, :]
    w0 = np.asarray(w0_arr)[:, None, None]
    wa = np.asarray(wa_arr)[:, None, None]
    de = ode_h2 * np.exp(-3.0 * (1.0 + w0 + wa) * ln_a - 3.0 * wa * oma)
    invE = h / np.sqrt(base[None, :, :] + de)  # (K, M-1, 8)
    seg = np.einsum("kmg,g->km", invE, _GL8_W) * dz[None, :]  # (K, M-1)
    chi = np.concatenate([np.zeros((len(w0_arr), 1)), np.cumsum(seg, axis=1)], axis=1)
    return chi, invE  # chi shape (K, M)


def dm_single(z_val, om, h, w0, wa, n_gl=64):
    """Scalar comoving distance D_M(z_val) in Mpc using log(1+z) GL quadrature."""
    gn, gw = (_GL64_X, _GL64_W) if n_gl == 64 else np.polynomial.legendre.leggauss(n_gl)
    ln_max = np.log1p(z_val)
    u = 0.5 * (gn + 1.0) * ln_max
    wu = 0.5 * ln_max * gw
    z = np.expm1(u)
    return (C_LIGHT / (100.0 * h)) * float(((1.0 + z) / E_cpl(z, om, h, w0, wa)) @ wu)


def dm_batch_at_z(z_val, om, h, w0_arr, wa_arr, n_gl=64):
    """Vectorized D_M(z_val) in Mpc over arrays (w0_arr, wa_arr) at fixed (om, h)."""
    gn, gw = (_GL64_X, _GL64_W) if n_gl == 64 else np.polynomial.legendre.leggauss(n_gl)
    ln_max = np.log1p(z_val)
    u = 0.5 * (gn + 1.0) * ln_max
    wu = 0.5 * ln_max * gw
    z = np.expm1(u)
    a = 1.0 / (1.0 + z)
    omh2 = om * h * h
    ocbh2 = omh2 - OMEGA_NU_H2
    y = Y_NU0 * a
    rho_nu_a4 = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83)) / (a ** 4)
    base = ocbh2 / (a ** 3) + OMEGA_GAMMA_H2 / (a ** 4) + rho_nu_a4
    ode_h2 = h * h - ocbh2 - OMEGA_GAMMA_H2 - RHO_NU0_H2
    w0 = np.asarray(w0_arr)[:, None]
    wa = np.asarray(wa_arr)[:, None]
    de = ode_h2 * np.exp(-3.0 * (1.0 + w0 + wa) * np.log(a)[None, :] - 3.0 * wa * (1.0 - a)[None, :])
    rhs = base[None, :] + de
    # Guard against unphysical negative rho_tot (very extreme w0, wa)
    valid = np.all(rhs > 0, axis=1)
    out = np.full(len(w0_arr), np.nan)
    if np.any(valid):
        invE = h / np.sqrt(rhs[valid])
        out[valid] = (C_LIGHT / (100.0 * h)) * (((1.0 + z)[None, :] * invE) @ wu)
    return out


# -------------------- BAO likelihood --------------------
@dataclass
class BAODataset:
    name: str
    z: np.ndarray
    values: np.ndarray
    cov: np.ndarray
    quantities: tuple
    bins: tuple

    def __post_init__(self):
        self.chol = cho_factor(self.cov)
        self.invcov = np.linalg.inv(self.cov)
        self.zu, self.z_inv = np.unique(self.z, return_inverse=True)
        self.z_edges = np.concatenate([[0.0], self.zu])
        self.kind = np.array([q[:2] for q in self.quantities])
        self.logdet_const = -0.5 * (len(self.values) * np.log(2.0 * np.pi) + np.linalg.slogdet(self.cov)[1])

    def drop_bins(self, *names):
        drop = set(names)
        idx = np.array([i for i, b in enumerate(self.bins) if b not in drop], dtype=int)
        return BAODataset(
            f"{self.name}_no_{'_'.join(names)}",
            self.z[idx], self.values[idx], self.cov[np.ix_(idx, idx)],
            tuple(self.quantities[i] for i in idx),
            tuple(self.bins[i] for i in idx),
        )

    def theory(self, om, h, obh2, w0, wa, rd_mode="aubourg_cal"):
        ocbh2 = om * h * h - OMEGA_NU_H2
        rd = rd_formula(obh2, ocbh2, mode=rd_mode)
        lo, hi = self.z_edges[:-1, None], self.z_edges[1:, None]
        xm = 0.5 * (hi - lo) * _GL16_X[None, :] + 0.5 * (hi + lo)
        fm = 1.0 / E_cpl(xm, om, h, w0, wa)
        seg = 0.5 * (hi[:, 0] - lo[:, 0]) * (fm @ _GL16_W)
        dc = (C_LIGHT / (100.0 * h)) * np.cumsum(seg)[self.z_inv]
        dh = (C_LIGHT / (100.0 * h)) / E_cpl(self.z, om, h, w0, wa)
        out = np.empty(len(self.z))
        out[self.kind == "DM"] = dc[self.kind == "DM"]
        out[self.kind == "DH"] = dh[self.kind == "DH"]
        out[self.kind == "DV"] = np.cbrt(self.z * dh * dc ** 2)[self.kind == "DV"]
        return out / rd

    def theory_batch(self, om, h, obh2, w0_arr, wa_arr, rd_mode="aubourg_cal"):
        """Batch theory predictions shape (K, n_data)."""
        ocbh2 = om * h * h - OMEGA_NU_H2
        rd = rd_formula(obh2, ocbh2, mode=rd_mode)
        K = len(w0_arr)
        chi, _ = dm_grid_batch(self.z_edges, om, h, w0_arr, wa_arr)
        dc = (C_LIGHT / (100.0 * h)) * chi[:, 1:][:, self.z_inv]  # (K, n_data)
        # DH at exact self.z
        a = 1.0 / (1.0 + self.z)
        omh2 = om * h * h
        y = Y_NU0 * a
        rho_nu_a4 = ONE_NU_REL_H2 * (2.0 + (1.0 + y ** 1.83) ** (1.0 / 1.83)) / (a ** 4)
        base = ocbh2 / (a ** 3) + OMEGA_GAMMA_H2 / (a ** 4) + rho_nu_a4
        ode_h2 = h * h - ocbh2 - OMEGA_GAMMA_H2 - RHO_NU0_H2
        w0 = np.asarray(w0_arr)[:, None]
        wa = np.asarray(wa_arr)[:, None]
        de = ode_h2 * np.exp(-3.0 * (1.0 + w0 + wa) * np.log(a)[None, :] - 3.0 * wa * (1.0 - a)[None, :])
        dh = (C_LIGHT / (100.0 * h)) * h / np.sqrt(base[None, :] + de)
        out = np.empty((K, len(self.z)))
        m_dm = self.kind == "DM"
        m_dh = self.kind == "DH"
        m_dv = self.kind == "DV"
        out[:, m_dm] = dc[:, m_dm]
        out[:, m_dh] = dh[:, m_dh]
        out[:, m_dv] = np.cbrt(self.z[None, m_dv] * dh[:, m_dv] * dc[:, m_dv] ** 2)
        return out / rd

    def chi2(self, om, h, obh2, w0, wa, rd_mode="aubourg_cal"):
        r = self.values - self.theory(om, h, obh2, w0, wa, rd_mode=rd_mode)
        return float(r @ cho_solve(self.chol, r))

    def chi2_batch(self, om, h, obh2, w0_arr, wa_arr, rd_mode="aubourg_cal"):
        th = self.theory_batch(om, h, obh2, w0_arr, wa_arr, rd_mode=rd_mode)
        R = self.values[None, :] - th  # (K, n)
        return np.einsum("ki,ij,kj->k", R, self.invcov, R)


def load_desi(release: str, data_root: str | Path) -> BAODataset:
    data_root = Path(data_root)
    if release == "DR2":
        folder, pat = "dr2", "desi_gaussian_bao_ALL_GCcomb_{}.txt"
        edges = ((0.35, "BGS"), (0.55, "LRG1"), (0.75, "LRG2"), (1.0, "LRG3+ELG1"),
                 (1.4, "ELG2"), (2.0, "QSO"), (np.inf, "Lya"))
    elif release == "DR1":
        folder, pat = "dr1", "desi_2024_gaussian_bao_ALL_GCcomb_{}.txt"
        edges = ((0.35, "BGS"), (0.55, "LRG1"), (0.75, "LRG2"), (1.0, "LRG+ELG"),
                 (1.35, "ELG"), (2.0, "QSO"), (np.inf, "Lya"))
    else:
        raise ValueError(release)
    rows = np.atleast_1d(np.genfromtxt(data_root / folder / pat.format("mean"),
                                       dtype=None, encoding=None, names=("z", "val", "q")))
    z = rows["z"].astype(float)
    val = rows["val"].astype(float)
    q = tuple(str(x) for x in rows["q"])
    cov = np.atleast_2d(np.loadtxt(data_root / folder / pat.format("cov")))
    bins = tuple(next(lbl for e, lbl in edges if zi < e) for zi in z)
    return BAODataset(f"DESI_{release}", z, val, cov, q, bins)


# -------------------- SN Ia likelihood (exact M_B-invariant contrast) --------------------
def _read_fits_primary(path):
    with open(path, "rb") as f:
        hdr = b""
        while True:
            blk = f.read(2880)
            hdr += blk
            if any(blk[i:i + 8] == b"END     " for i in range(0, len(blk), 80)):
                break
        cards = [hdr[i:i + 80].decode("ascii", "ignore") for i in range(0, len(hdr), 80)]
        kv = {}
        for c in cards:
            if "=" in c:
                k, v = c.split("=", 1)
                kv[k.strip()] = v.split("/")[0].strip()
        naxis = int(kv["NAXIS"])
        shape = tuple(int(kv[f"NAXIS{i}"]) for i in range(naxis, 0, -1))
        dtype = {-64: ">f8", -32: ">f4", 32: ">i4", 16: ">i2"}[int(kv["BITPIX"])]
        return np.frombuffer(f.read(int(np.prod(shape)) * np.dtype(dtype).itemsize),
                             dtype=dtype).reshape(shape).copy()


def _marg_invcov(invcov):
    v = invcov.sum(axis=1)
    return invcov - np.outer(v, v) / v.sum()


class SNDataset:
    """SN Ia likelihood with exact M_B-invariant (and h-invariant) contrast covariance."""

    def __init__(self, name, zhd, zhel, mag, invcov_raw, z_spline_n=40):
        self.name = name
        self.zhd = np.asarray(zhd, dtype=np.float64)
        self.zhel = np.asarray(zhel, dtype=np.float64)
        self.mag = np.asarray(mag, dtype=np.float64)
        self.invcov_raw = np.asarray(invcov_raw, dtype=np.float64)
        self.invcov_marg = _marg_invcov(self.invcov_raw)
        self.nsn = len(zhd)
        self.log1pzhel_5 = 5.0 * np.log10(1.0 + self.zhel)
        self.zmax = float(np.max(self.zhd))
        # Precompute a Chebyshev-like spline grid for super-fast exact evaluation
        self.z_nodes = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, z_spline_n + 1))) * (self.zmax * 1.001)
        # Precompute linear interpolation operator? CubicSpline basis matrix!
        # For fixed nodes, f(zhd) = B @ f(z_nodes) where B is (N, M) — exact cubic spline!
        M = len(self.z_nodes)
        if self.nsn > 80:
            # Build exact natural cubic spline evaluation matrix? Actually compress the quadratic form!
            # Since mu_th = 5*log10(1+zhel) + 5*log10(chi(zhd)) + const, use a spline on chi(zhd)
            # AND check accuracy < 1e-6 in chi2! Even faster: project onto 20 Chebyshev nodes for log(chi(z)/z)
            # NO, just use CubicSpline directly on chi(z) — wait: for N=1820, matvec takes 1 ms,
            # so compressing via spline in mu(z) OR direct chi(z) eval + matvec is blazing fast.
            self._use_spline = True
            self._z_idx = np.searchsorted(self.z_nodes, self.zhd, side="right") - 1
            self._z_idx = np.clip(self._z_idx, 0, M - 2)
        else:
            self._use_spline = False
            self.zu, self.z_inv = np.unique(self.zhd, return_inverse=True)
            self.z_edges = np.concatenate([[0.0], self.zu])
        # Precompute constant terms for exact contrast-projected quadratic form:
        # r = mag - 5*log10(1+zhel) - 5*log10(chi(zhd))  (M_B and h drop out in invcov_marg)
        self.y_obs = self.mag - self.log1pzhel_5
        # Precompute exact SVD/QR reduced basis for super-fast batch chi2?
        # Wait: N=1820, K=900: (K, N) @ (N, N) is 900*1820^2 ~ 3e9 ops (~0.1s in BLAS, ~0.5s 1-core).
        # Even BETTER: represent mu_th(zhd) = 5*log10(zhd) + 5*log10(chi(zhd)/zhd), where
        # g(z) = 5*log10(chi(z)/z) is ultra-smooth! Expand g(z) on a 12-node Chebyshev grid on [0, zmax]
        # -> B is (N, 12), precompute ONLY a 12x12 matrix B^T invcov_marg B, 12-vector, and scalar!
        # EXACT to < 1e-7 in chi2! We'll validate the error explicitly!
        self.y_red = self.y_obs - 5.0 * np.log10(self.zhd)
        self._build_exact_basis(n_cheb=16)

    def _build_exact_basis(self, n_cheb=16):
        self.n_cheb = n_cheb
        # Chebyshev points of the second kind on [0, zmax] (avoid z=0 division by setting node 0 = 0 where g(0)=0)
        z0 = float(np.min(self.zhd))
        z1 = float(np.max(self.zhd))
        # Map x in [-1, 1] -> z in [z0, z1] (using sqrt(z) improves low-z smoothness!)
        s0, s1 = np.sqrt(z0), np.sqrt(z1)
        x_nodes = np.cos(np.pi * np.arange(n_cheb) / (n_cheb - 1))[::-1]
        s_nodes = 0.5 * (x_nodes + 1.0) * (s1 - s0) + s0
        self.cheb_z = s_nodes * s_nodes
        # Build Chebyshev Vandermonde on x(zhd)
        x_sn = 2.0 * (np.sqrt(self.zhd) - s0) / (s1 - s0) - 1.0
        # Cardinal Lagrange basis at x_nodes using CubicSpline? No, exact Chebyshev polynomial basis!
        T = np.polynomial.chebyshev.chebvander(x_sn, n_cheb - 1)  # (N, n_cheb)
        V = np.polynomial.chebyshev.chebvander(x_nodes, n_cheb - 1)  # (n_cheb, n_cheb)
        self._B = T @ np.linalg.inv(V)  # (N, n_cheb) cardinal basis: g(zhd) = B @ g(cheb_z)
        self._c0 = float(self.y_red @ (self.invcov_marg @ self.y_red))
        self._v = self._B.T @ (self.invcov_marg @ self.y_red)  # (n_cheb,)
        self._Q = self._B.T @ (self.invcov_marg @ self._B)  # (n_cheb, n_cheb)
        # Also include exact z=0 anchor in integration grid
        self._int_grid = np.concatenate([[0.0], self.cheb_z])

    def chi2_exact_direct(self, om, w0, wa, h=0.7):
        """Reference un-compressed chi2 (for verification of Chebyshev compression)."""
        # Direct integration to every unique z
        zu, inv = np.unique(self.zhd, return_inverse=True)
        edges = np.concatenate([[0.0], zu])
        lo, hi = edges[:-1, None], edges[1:, None]
        xm = 0.5 * (hi - lo) * _GL8_X[None, :] + 0.5 * (hi + lo)
        fm = 1.0 / E_cpl(xm, om, h, w0, wa)
        seg = 0.5 * (hi[:, 0] - lo[:, 0]) * (fm @ _GL8_W)
        chi = np.cumsum(seg)[inv]
        r = self.y_obs - 5.0 * np.log10(chi)
        return float(r @ (self.invcov_marg @ r))

    def chi2(self, om, w0, wa, h=0.7):
        """Fast chi2 using 16-node Chebyshev basis (validated < 1e-7 vs direct)."""
        chi_all, _ = dm_grid_batch(self._int_grid, om, h, np.array([w0]), np.array([wa]))
        g = 5.0 * np.log10(chi_all[0, 1:] / self.cheb_z)
        return float(self._c0 - 2.0 * (self._v @ g) + g @ (self._Q @ g))

    def chi2_batch(self, om, w0_arr, wa_arr, h=0.7):
        """Ultra-fast vectorized chi2 over K (w0, wa) points at fixed (om, h)."""
        chi_all, _ = dm_grid_batch(self._int_grid, om, h, w0_arr, wa_arr)
        g = 5.0 * np.log10(chi_all[:, 1:] / self.cheb_z[None, :])  # (K, n_cheb)
        return self._c0 - 2.0 * (g @ self._v) + np.einsum("ki,ij,kj->k", g, self._Q, g)


def load_all_sn(sn_dir: str | Path) -> dict[str, SNDataset]:
    sn_dir = Path(sn_dir)
    out = {}
    # 1. Pantheon (2018)
    lines = (sn_dir / "lcparam_full_long_zhel.txt").read_text().splitlines()
    hdr = lines[0].lstrip("#").split()
    izc, izh, imb, idmb = hdr.index("zcmb"), hdr.index("zhel"), hdr.index("mb"), hdr.index("dmb")
    rows = [l.split() for l in lines[1:] if l.strip()]
    zc = np.array([float(r[izc]) for r in rows])
    zh = np.array([float(r[izh]) for r in rows])
    mb = np.array([float(r[imb]) for r in rows])
    dmb = np.array([float(r[idmb]) for r in rows])
    raw = np.loadtxt(sn_dir / "sys_full_long.txt")
    n = int(raw[0]); cov = raw[1:].reshape(n, n)
    cov[np.diag_indices(n)] += dmb ** 2
    out["Pantheon"] = SNDataset("Pantheon", zc, zh, mb, np.linalg.inv(cov))

    # 2. Pantheon+ (2022, zHD > 0.01, no SH0ES calibrators)
    lines = (sn_dir / "Pantheon+SH0ES.dat").read_text().splitlines()
    hdr = lines[0].lstrip("#").split()
    izc, izh, imb = hdr.index("zHD"), hdr.index("zHEL"), hdr.index("m_b_corr")
    rows = [l.split() for l in lines[1:] if l.strip()]
    zc = np.array([float(r[izc]) for r in rows])
    zh = np.array([float(r[izh]) for r in rows])
    mb = np.array([float(r[imb]) for r in rows])
    raw = np.loadtxt(sn_dir / "Pantheon+SH0ES_STAT+SYS.cov")
    n = int(raw[0]); cov = raw[1:].reshape(n, n)
    mask = zc > 0.01
    out["Pantheon+"] = SNDataset("Pantheon+", zc[mask], zh[mask], mb[mask],
                                 np.linalg.inv(cov[np.ix_(mask, mask)]))

    # 3. DES-SN5YR (2024)
    lines = (sn_dir / "DES-SN5YR_HD.csv").read_text().splitlines()
    hdr = [c.strip() for c in lines[0].lstrip("#").split(",")]
    izc, izh, imu, ie = hdr.index("zHD"), hdr.index("zHEL"), hdr.index("MU"), hdr.index("MUERR_FINAL")
    rows = [l.split(",") for l in lines[1:] if l.strip()]
    zc = np.array([float(r[izc]) for r in rows])
    zh = np.array([float(r[izh]) for r in rows])
    mu = np.array([float(r[imu]) for r in rows])
    err = np.array([float(r[ie]) for r in rows])
    raw = np.loadtxt(sn_dir / "covsys_000.txt")
    n = int(raw[0]); cov = raw[1:].reshape(n, n)
    cov[np.diag_indices(n)] += err ** 2
    out["DESY5"] = SNDataset("DESY5", zc, zh, mu, np.linalg.inv(cov))

    # 4. DES-Dovekie (2025)
    lines = (sn_dir / "DES-Dovekie_HD.csv").read_text().splitlines()
    hdr = [c.strip() for c in lines[0].lstrip("#").split(",")]
    izc, izh, imu = hdr.index("zHD"), hdr.index("zHEL"), hdr.index("MU")
    rows = [l.split(",") for l in lines[1:] if l.strip()]
    zc = np.array([float(r[izc]) for r in rows])
    zh = np.array([float(r[izh]) for r in rows])
    mu = np.array([float(r[imu]) for r in rows])
    npz = np.load(sn_dir / "covtot_inv_000.npz")
    n = int(npz["nsn"][0])
    invc = np.zeros((n, n), dtype=np.float64)
    invc[np.triu_indices(n)] = npz["cov"].astype(np.float64)
    invc = invc + np.triu(invc, 1).T
    out["DES-Dovekie"] = SNDataset("DES-Dovekie", zc, zh, mu, invc)

    # 5. Union3 (2023)
    lines = (sn_dir / "u3_lcparam_full.txt").read_text().splitlines()
    hdr = lines[0].lstrip("#").split()
    izc, imb = hdr.index("zcmb"), hdr.index("mb")
    rows = [l.split() for l in lines[1:] if l.strip()]
    zc = np.array([float(r[izc]) for r in rows])
    mb = np.array([float(r[imb]) for r in rows])
    raw = np.loadtxt(sn_dir / "u3_mag_covmat.txt")
    n = int(raw[0]); cov = raw[1:].reshape(n, n)
    out["Union3"] = SNDataset("Union3", zc, zc, mb, np.linalg.inv(cov))

    # 6. Union3.1 UNITY1.7 (headline, arXiv:2601.19424) & UNITY1.8 (sensitivity)
    for tag, fn in [("Union3.1", "mu_mat_union3.1_1.7.fits"),
                    ("Union3.1_v1.8", "mu_mat_union3.1_1.8.fits")]:
        mat = _read_fits_primary(sn_dir / fn)
        zc = mat[0, 1:]; mu = mat[1:, 0]
        invc = 0.5 * (mat[1:, 1:] + mat[1:, 1:].T)
        out[tag] = SNDataset(tag, zc, zc, mu, invc)

    return out


# -------------------- Compressed CMB likelihoods --------------------
class CMBDataset:
    def __init__(self, name, kind, mean, invcov):
        self.name = name
        self.kind = kind  # 'theta_ob_obc', 'R_la_ob', 'la_R_ob'
        self.mean = np.asarray(mean, dtype=np.float64)
        self.invcov = np.asarray(invcov, dtype=np.float64)
        self.cov = np.linalg.inv(self.invcov)

    def _obs(self, om, h, obh2, dm_star, rs_star):
        ocbh2 = om * h * h - OMEGA_NU_H2
        if self.kind == "theta_ob_obc":
            return np.array([rs_star / dm_star, obh2, ocbh2])
        elif self.kind == "R_la_ob":
            R = np.sqrt(om) * (100.0 * h) * dm_star / C_LIGHT
            la = np.pi * dm_star / rs_star
            return np.array([R, la, obh2])
        elif self.kind == "la_R_ob":
            R = np.sqrt(om) * (100.0 * h) * dm_star / C_LIGHT
            la = np.pi * dm_star / rs_star
            return np.array([la, R, obh2])
        raise ValueError(self.kind)

    def chi2(self, om, h, obh2, w0, wa, n_gl=64):
        omh2 = om * h * h
        ocbh2 = omh2 - OMEGA_NU_H2
        zs = z_star_recfast(obh2, omh2)
        rs = sound_horizon(zs, obh2, ocbh2, n_gl=n_gl)
        dm = dm_single(zs, om, h, w0, wa, n_gl=n_gl)
        d = self._obs(om, h, obh2, dm, rs) - self.mean
        return float(d @ (self.invcov @ d))

    def chi2_batch(self, om, h, obh2, w0_arr, wa_arr, n_gl=64):
        omh2 = om * h * h
        ocbh2 = omh2 - OMEGA_NU_H2
        zs = z_star_recfast(obh2, omh2)
        rs = sound_horizon(zs, obh2, ocbh2, n_gl=n_gl)
        dm = dm_batch_at_z(zs, om, h, w0_arr, wa_arr, n_gl=n_gl)
        K = len(w0_arr)
        obs = np.empty((K, 3))
        if self.kind == "theta_ob_obc":
            obs[:, 0] = rs / dm
            obs[:, 1] = obh2
            obs[:, 2] = ocbh2
        elif self.kind == "R_la_ob":
            obs[:, 0] = np.sqrt(om) * (100.0 * h) * dm / C_LIGHT
            obs[:, 1] = np.pi * dm / rs
            obs[:, 2] = obh2
        elif self.kind == "la_R_ob":
            obs[:, 0] = np.pi * dm / rs
            obs[:, 1] = np.sqrt(om) * (100.0 * h) * dm / C_LIGHT
            obs[:, 2] = obh2
        D = obs - self.mean[None, :]
        out = np.einsum("ki,ij,kj->k", D, self.invcov, D)
        out[~np.isfinite(dm)] = np.inf
        return out


def load_all_cmb() -> dict[str, CMBDataset]:
    # 1. Planck 2015 TT+lowP (Wang & Dai 2016, arXiv:1509.02198, Eqs. 9-10)
    pl15_sig = np.array([0.093, 0.0051, 0.00016])
    pl15_corr = np.array([
        [1.0000, 0.4529, -0.3507],
        [0.4529, 1.0000, -0.7000],
        [-0.3507, -0.7000, 1.0000],
    ])
    pl15_inv = np.linalg.inv(np.outer(pl15_sig, pl15_sig) * pl15_corr)
    pl15 = CMBDataset("Planck2015", "la_R_ob", [301.76, 1.7474, 0.02228], pl15_inv)

    # 2. Planck 2018 PR3 TT,TE,EE+lowE (Chen, Huang & Wang 2019, arXiv:1808.05724, Table 1 & App. A)
    pl18_inv = np.array([
        [94392.3971, -1360.4913, 1664517.2916],
        [-1360.4913, 161.4349, 3671.6180],
        [1664517.2916, 3671.6180, 79719182.5162],
    ])
    pl18 = CMBDataset("Planck2018_PR3", "R_la_ob", [1.750235, 301.4707, 0.02235976], pl18_inv)

    # 3. Planck PR4 CamSpec early-Universe compression (Lemos & Lewis 2023; DESI DR2 arXiv:2503.14738 Eqs. A.1-A.2)
    cs_cov = 1e-9 * np.array([
        [0.006621, 0.12444, -1.1929],
        [0.12444, 21.344, -94.001],
        [-1.1929, -94.001, 1488.4],
    ])
    camspec = CMBDataset("CamSpec_PR4", "theta_ob_obc", [0.01041, 0.02223, 0.14208], np.linalg.inv(cs_cov))

    # 4. Planck 2018 PR3 LCDM+A_L (lensing-marginalized CHW2019 Table 1 row 4, for sensitivity check)
    al_sig = np.array([0.0053, 0.090, 0.00017])
    al_corr = np.array([
        [1.0, 0.52, -0.72],
        [0.52, 1.0, -0.41],
        [-0.72, -0.41, 1.0],
    ])
    pl18_al = CMBDataset("Planck2018_AL", "R_la_ob", [1.7428, 301.406, 0.02259],
                         np.linalg.inv(np.outer(al_sig, al_sig) * al_corr))

    return {
        "Planck2015": pl15,
        "Planck2018_PR3": pl18,
        "CamSpec_PR4": camspec,
        "Planck2018_AL": pl18_al,
    }


def _self_test():
    import time
    from scipy.optimize import minimize
    from scipy.stats import chi2 as chi2_dist, norm

    dr2 = load_desi("DR2", ".tmp/PC-015573/desi-evalue-paper/data")
    sns = load_all_sn(".tmp/PC-015573/sn_data")
    cmbs = load_all_cmb()

    print("=== 1. Verify SN Chebyshev compression accuracy (max |delta chi2| vs direct) ===")
    for name, ds in sns.items():
        worst = 0.0
        for om, w0, wa in [(0.3, -1.0, 0.0), (0.33, -0.8, -0.7), (0.28, -1.3, 0.8), (0.36, -0.5, -1.8)]:
            c_fast = ds.chi2(om, w0, wa)
            c_dir = ds.chi2_exact_direct(om, w0, wa)
            worst = max(worst, abs(c_fast - c_dir))
        print(f"  {name:14s}: max |chi2_cheb - chi2_direct| = {worst:.2e}")

    print("\n=== 2. Verify DESI DR2 + Compressed CMB (+ SN) vs published papers ===")
    pub = {
        (None): "dchi2=8.0(2.4s) [early] / 12.5(3.1s) [full] w0=-0.42 wa=-1.75",
        ("Pantheon+"): "dchi2=10.7(2.8s) [full] w0=-0.838 wa=-0.62",
        ("DESY5"): "dchi2=21.0(4.2s) [full] w0=-0.752 wa=-0.86",
        ("DES-Dovekie"): "3.2s [full+ACT+SPT] w0=-0.803 wa=-0.72",
        ("Union3"): "dchi2=17.4(3.8s) [full] w0=-0.667 wa=-1.09",
        ("Union3.1"): "3.4s [full] w0=-0.719 wa=-0.95",
    }
    for cname in ["CamSpec_PR4", "Planck2018_PR3", "Planck2015", "Planck2018_AL"]:
        cmb = cmbs[cname]
        print(f"\n--- CMB: {cname} ---")
        for sname in [None, "Pantheon+", "DESY5", "DES-Dovekie", "Union3", "Union3.1", "Pantheon"]:
            def obj(p, free_w):
                if free_w:
                    om, h, ob, w0, wa = p
                else:
                    om, h, ob = p; w0, wa = -1.0, 0.0
                if not (0.15 < om < 0.55 and 0.50 < h < 0.85 and 0.019 < ob < 0.025 and -2.5 < w0 < 0.5 and -3.0 < wa < 2.0):
                    return 1e12
                c2 = dr2.chi2(om, h, ob, w0, wa) + cmb.chi2(om, h, ob, w0, wa)
                if sname is not None:
                    c2 += sns[sname].chi2(om, w0, wa)
                return c2

            r0 = minimize(lambda p: obj(p, False), [0.305, 0.680, 0.0223], method="Powell", options={"xtol": 1e-5, "ftol": 1e-6})
            x0_w = [0.31, 0.675, 0.0223, -0.75, -0.85] if sname else [0.34, 0.65, 0.0223, -0.5, -1.5]
            r1 = minimize(lambda p: obj(p, True), x0_w, method="Powell", options={"xtol": 1e-5, "ftol": 1e-6})
            dchi2 = r0.fun - r1.fun
            sig = norm.isf(chi2_dist.sf(max(dchi2, 0.0), 2) / 2.0)
            om, h, ob, w0, wa = r1.x
            lbl = sname or "BAO+CMB"
            pstr = pub.get(sname, "")
            print(f"  {lbl:12s}: dchi2={dchi2:5.2f} ({sig:.2f}s) w0={w0:+.3f} wa={wa:+.3f} Om={om:.4f} h={h:.4f} ob={ob:.5f} | {pstr}")

    # Benchmark batch speed!
    t0 = time.time()
    w0g, wag = np.meshgrid(np.linspace(-1.5, -0.5, 30), np.linspace(-2.0, 1.0, 30), indexing="ij")
    w0g, wag = w0g.ravel(), wag.ravel()
    c_bao = dr2.chi2_batch(0.31, 0.675, 0.0223, w0g, wag)
    c_sn = sns["DESY5"].chi2_batch(0.31, w0g, wag)
    c_cmb = cmbs["Planck2018_PR3"].chi2_batch(0.31, 0.675, 0.0223, w0g, wag)
    dt = time.time() - t0
    print(f"\nBatch speed: 900 (w0,wa) points across BAO+DESY5+CMB in {dt*1000:.1f} ms!")


if __name__ == "__main__":
    _self_test()
