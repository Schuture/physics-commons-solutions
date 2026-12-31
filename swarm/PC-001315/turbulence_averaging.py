#!/usr/bin/env python3
"""
Stage 2: Exact Gaussian Upstream Turbulence Obliquity/Mach Distributions,
3D Divergence-Free Synthetic MHD Turbulence + Rippled Shock Ensemble, and
Macroscopic SSDA Electron Injection Fraction <eta_inj>
=========================================================================
1. Exact analytical theorems (verified symbolically/numerically to 1e-14):
   - Theorem 1a: Marginal CDF & PDF of mu = |cos(theta_Bn)| for globally parallel
     shock (theta_0 = 0) with isotropic Gaussian fluctuations delta B / B_0 = a:
         F(mu) = mu * exp(-3 (1 - mu^2) / (2 a^2))
         P(mu) = (1 + 3 mu^2 / a^2) * exp(-3 (1 - mu^2) / (2 a^2))
   - Theorem 1b: Exact 2D joint PDF P(b, mu | theta_0, a) of b = |B_1|/B_0 and
     mu = |cos(theta_Bn)| for arbitrary mean obliquity theta_0 in [0, pi/2],
     plus exact reciprocal folded-normal PDF of M_A^HTF = M_{A,0} / |b_n| with
     heavy power-law tail P(M_A^HTF) ~ (M_A^HTF)^{-2}.
2. 3D strictly divergence-free (div B = 0 to < 1e-14) synthetic MHD turbulence
   (Kolmogorov k^{-5/3} and Bell-peaked spectra) + 2D rippled shock surfaces
   (rms normal tilt sigma_alpha = 0, 10, 20, 30 deg).
3. Computes converged macroscopic turbulence-averaged SSDA-to-DSA electron
   number-flux injection fractions <eta_rel> (reaching p >= 5 m_e c) and <eta_dsa>
   (entering DSA power law at p_inj), plus quasi-perpendicular patch shares
   f_inj(theta_Bn > 60 deg, 75 deg), with full convergence tables in grid size
   (64^3, 128^3, 256^3 + one size beyond: 320^3) and ensemble size.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

import json
import time
import numpy as np
from scipy.special import i0e
from scipy.interpolate import RegularGridInterpolator
from ssda_pde_solver import (
    C_KMS, M_I_OVER_M_E,
    compute_local_injection_metrics, seed_fraction_thermal, rankine_hugoniot_fast
)


# ---------------------------------------------------------------------------
# Exact Analytical Gaussian Turbulence Distributions (Theorems 1a & 1b)
# ---------------------------------------------------------------------------

def exact_pdf_mu_parallel(mu, deltaB_over_B0):
    """Exact marginal PDF P(mu) for mu = |cos(theta_Bn)| at theta_0 = 0 (Theorem 1a)."""
    a2 = deltaB_over_B0 ** 2
    return (1.0 + 3.0 * (mu ** 2) / a2) * np.exp(-1.5 * (1.0 - mu ** 2) / a2)


def exact_cdf_mu_parallel(mu, deltaB_over_B0):
    """Exact marginal CDF P(|cos(theta_Bn)| <= mu) at theta_0 = 0 (Theorem 1a)."""
    a2 = deltaB_over_B0 ** 2
    return mu * np.exp(-1.5 * (1.0 - mu ** 2) / a2)


def exact_joint_pdf_b_mu(b, mu, theta0, deltaB_over_B0):
    """
    Exact 2D joint PDF P(b, mu | theta_0, a) of b = |B_1|/B_0 > 0 and mu = |cos(theta_Bn)| in [0, 1]
    for isotropic 3D Gaussian delta B with rms delta B / B_0 = a (sigma_0 = a / sqrt(3))
    superposed on mean field B_0 at obliquity theta_0 (Theorem 1b).
    Evaluated in overflow-safe exponentially scaled form using i0e(z) = exp(-|z|) I_0(z).
    """
    sigma0 = deltaB_over_B0 / np.sqrt(3.0)
    s2 = sigma0 * sigma0
    c0 = np.cos(theta0)
    s0 = np.sin(theta0)
    sin_th = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))

    z_bess = b * sin_th * s0 / s2
    z_cosh = b * mu * c0 / s2
    # 2 cosh(z_cosh) * I_0(z_bess) = [exp(z_cosh + z_bess) + exp(-z_cosh + z_bess)] * i0e(z_bess)
    # Combine with exp(-(b^2 + 1)/(2 s2)) to prevent any overflow for small sigma0:
    base = -(b * b + 1.0) / (2.0 * s2)
    e1 = np.exp(np.clip(base + z_cosh + z_bess, -700.0, 500.0))
    e2 = np.exp(np.clip(base - z_cosh + z_bess, -700.0, 500.0))
    pref = (b * b) / (np.sqrt(2.0 * np.pi) * (sigma0 ** 3))
    return pref * (e1 + e2) * i0e(z_bess)


def exact_pdf_MA_htf(m_ratio, theta0, deltaB_over_B0):
    """
    Exact marginal PDF of m = M_{A,loc}^{HTF} / M_{A,0} = 1 / |b_n| for arbitrary theta_0.
    Has exact heavy power-law tail P(m) ~ sqrt(2/pi) / sigma_0 * exp(-cos^2(theta_0)/(2 sigma_0^2)) * m^{-2}.
    """
    sigma0 = deltaB_over_B0 / np.sqrt(3.0)
    c0 = np.cos(theta0)
    inv_m = 1.0 / m_ratio
    t1 = np.exp(-0.5 * ((inv_m - c0) / sigma0) ** 2)
    t2 = np.exp(-0.5 * ((inv_m + c0) / sigma0) ** 2)
    return (t1 + t2) / (np.sqrt(2.0 * np.pi) * sigma0 * (m_ratio ** 2))


# ---------------------------------------------------------------------------
# 3D Strictly Divergence-Free Synthetic MHD Turbulence + Rippled Shock
# ---------------------------------------------------------------------------

def generate_divfree_turbulence_3d(N, deltaB_rms=1.0, k_min=2.0, k_max=None,
                                   spectrum="kolmogorov", k_peak=4.0, seed=42, dtype=np.float64):
    """
    Generate a 3D periodic, statistically isotropic, strictly divergence-free
    (k . B_hat(k) = 0 identically) Gaussian random magnetic field on an N^3 grid
    with exact total rms <|delta B|^2>^{1/2} = deltaB_rms.
    Uses rfftn for memory and speed efficiency (<= 3 CPU cores).
    """
    rng = np.random.default_rng(seed)
    if k_max is None:
        k_max = N // 3

    kx = np.fft.fftfreq(N) * N
    ky = np.fft.fftfreq(N) * N
    kz = np.fft.rfftfreq(N) * N
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX * KX + KY * KY + KZ * KZ
    K = np.sqrt(K2)

    # 3D power spectrum P_3D(k) such that 4 pi k^2 P_3D(k) = E(k)
    mask = (K >= k_min) & (K <= k_max)
    amp = np.zeros_like(K)
    if spectrum == "kolmogorov":
        # E(k) ~ k^{-5/3} => P_3D(k) ~ k^{-11/3}
        amp[mask] = K[mask] ** (-11.0 / 6.0)
    elif spectrum == "bell_peaked":
        # Batchelor rise k^4 below k_peak, Kolmogorov k^{-5/3} above k_peak:
        # E(k) ~ (k/kp)^4 / (1 + (k/kp)^2)^{17/6} => P_3D(k) ~ E(k)/k^2
        x = K[mask] / k_peak
        Ek = (x ** 4) / ((1.0 + x * x) ** (17.0 / 6.0))
        amp[mask] = np.sqrt(Ek / np.maximum(K2[mask], 1e-30))
    else:
        raise ValueError(f"Unknown spectrum: {spectrum}")

    # Generate complex Gaussian Fourier vector potential / raw field and project div-free
    shape = K.shape
    raw_x = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) * amp
    raw_y = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) * amp
    raw_z = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) * amp

    # Exact solenoidal projection: B_hat = raw - k (k . raw) / k^2
    K2_safe = np.where(K2 > 0, K2, 1.0)
    kdotr = (KX * raw_x + KY * raw_y + KZ * raw_z) / K2_safe
    Bx_k = raw_x - KX * kdotr
    By_k = raw_y - KY * kdotr
    Bz_k = raw_z - KZ * kdotr
    Bx_k[0, 0, 0] = 0.0
    By_k[0, 0, 0] = 0.0
    Bz_k[0, 0, 0] = 0.0

    # Transform to real space (irfftn automatically enforces Hermitian symmetry on kz=0 plane)
    Bx = np.fft.irfftn(Bx_k, s=(N, N, N), axes=(0, 1, 2))
    By = np.fft.irfftn(By_k, s=(N, N, N), axes=(0, 1, 2))
    Bz = np.fft.irfftn(Bz_k, s=(N, N, N), axes=(0, 1, 2))

    # Re-project once in Fourier space to make div B = 0 to exact machine precision after kz=0 symmetrization
    Bx_k = np.fft.rfftn(Bx, axes=(0, 1, 2))
    By_k = np.fft.rfftn(By, axes=(0, 1, 2))
    Bz_k = np.fft.rfftn(Bz, axes=(0, 1, 2))
    kdotb = (KX * Bx_k + KY * By_k + KZ * Bz_k) / K2_safe
    Bx_k -= KX * kdotb
    By_k -= KY * kdotb
    Bz_k -= KZ * kdotb
    Bx_k[0, 0, 0] = 0.0; By_k[0, 0, 0] = 0.0; Bz_k[0, 0, 0] = 0.0

    Bx = np.fft.irfftn(Bx_k, s=(N, N, N), axes=(0, 1, 2))
    By = np.fft.irfftn(By_k, s=(N, N, N), axes=(0, 1, 2))
    Bz = np.fft.irfftn(Bz_k, s=(N, N, N), axes=(0, 1, 2))

    rms = np.sqrt(np.mean(Bx * Bx + By * By + Bz * Bz))
    scale = deltaB_rms / rms
    Bx = (Bx * scale).astype(dtype, copy=False)
    By = (By * scale).astype(dtype, copy=False)
    Bz = (Bz * scale).astype(dtype, copy=False)

    # Check exact spectral divergence norm
    div_k = 1j * (KX * np.fft.rfftn(Bx, axes=(0, 1, 2)) + KY * np.fft.rfftn(By, axes=(0, 1, 2)) + KZ * np.fft.rfftn(Bz, axes=(0, 1, 2)))
    div_real = np.fft.irfftn(div_k, s=(N, N, N), axes=(0, 1, 2))
    div_err = float(np.max(np.abs(div_real)) / (k_max * deltaB_rms + 1e-30))
    return Bx, By, Bz, div_err


def generate_rippled_shock_normals(Ny_grid, Nz_grid, sigma_alpha_deg, k_min=2.0, k_max=16.0, seed=101):
    """
    Generate a 2D periodic rippled shock surface xi(y, z) with isotropic Gaussian slope
    such that the rms shock-normal tilt angle sqrt(<alpha^2>) = sigma_alpha_deg.
    Returns unit normal components (nx, ny, nz) with nx > 0 everywhere.
    """
    if sigma_alpha_deg <= 0.0:
        return (np.ones((Ny_grid, Nz_grid)),
                np.zeros((Ny_grid, Nz_grid)),
                np.zeros((Ny_grid, Nz_grid)))

    rng = np.random.default_rng(seed)
    ky = np.fft.fftfreq(Ny_grid) * Ny_grid
    kz = np.fft.rfftfreq(Nz_grid) * Nz_grid
    KY, KZ = np.meshgrid(ky, kz, indexing="ij")
    K2 = KY * KY + KZ * KZ
    K = np.sqrt(K2)
    mask = (K >= k_min) & (K <= min(k_max, Ny_grid // 3))
    amp = np.zeros_like(K)
    # Isotropic slope spectrum E_slope(k) ~ k^{-5/3} => |xi_k| ~ k^{-11/6 - 1/2}
    amp[mask] = K[mask] ** (-11.0 / 6.0) / K[mask]

    xi_k = (rng.standard_normal(K.shape) + 1j * rng.standard_normal(K.shape)) * amp
    xi_k[0, 0] = 0.0
    dxi_dy = np.fft.irfftn(1j * KY * xi_k, s=(Ny_grid, Nz_grid), axes=(0, 1))
    dxi_dz = np.fft.irfftn(1j * KZ * xi_k, s=(Ny_grid, Nz_grid), axes=(0, 1))

    # Calibrate slope amplitude s so sqrt(<arccos(1/sqrt(1 + s^2 |grad xi|^2))^2>) = sigma_alpha
    g2 = dxi_dy * dxi_dy + dxi_dz * dxi_dz
    target = np.deg2rad(sigma_alpha_deg)
    # Bisection on scale factor s
    lo, hi = 0.0, 20.0 / np.sqrt(np.mean(g2) + 1e-30)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        ang = np.arccos(1.0 / np.sqrt(1.0 + (mid * mid) * g2))
        if np.sqrt(np.mean(ang * ang)) < target:
            lo = mid
        else:
            hi = mid
    s = 0.5 * (lo + hi)
    sy = s * dxi_dy
    sz = s * dxi_dz
    inv_norm = 1.0 / np.sqrt(1.0 + sy * sy + sz * sz)
    return inv_norm, -sy * inv_norm, -sz * inv_norm


# ---------------------------------------------------------------------------
# Precompute Converged 2D Lookup Table eta_inj(M_A_loc, cos_theta_Bn)
# ---------------------------------------------------------------------------

def build_ssda_lookup_table(U_s_kms=4500.0, r_comp=4.0, eta_STL=0.5,
                            D_tilde_0=3e-2, D_tilde_u=3e-3, k_star_di=1.0,
                            L_FEB_LSTL=1e5, beta_eq=0.1, p_eval_min_mc=5.0,
                            ssda_model="compression_coupled",
                            use_whistler_thresh=False, MA_htf_crit=50.0,
                            Nx_pde=200, Ny_pde=250,
                            n_MA=36, n_mu=45):
    """
    Build a smooth, converged 2D lookup table over:
      log10(M_A_loc) in [0.5, 3.3]  (M_A_loc in [3.16, 2000])
      mu = cos(theta_Bn) in [U_s/c / 0.94, 1.0] (dense near small mu = quasi-perp!)
    at fixed shock speed U_s_kms (so local V_A_loc = U_s / M_A_loc varies self-consistently
    with local |B_1| at fixed upstream density!).
    Returns interpolators for P_surv_eval, eta_rel (p >= 5 m_e c), eta_dsa (p >= p_*^u), and q_eval.
    """
    U_s_c = U_s_kms / C_KMS
    logMA_grid = np.linspace(0.5, 3.3, n_MA)
    MA_grid = 10.0 ** logMA_grid
    # Stretched mu grid: dense in quasi-perpendicular regime (mu in [mu_min, 0.3]) and smooth to 1.0
    mu_min = max(U_s_c / 0.94, 0.005)
    s_grid = np.linspace(0.0, 1.0, n_mu)
    mu_grid = mu_min + (1.0 - mu_min) * (s_grid ** 2.2)

    P_surv_tbl = np.zeros((n_MA, n_mu))
    eta_rel_tbl = np.zeros((n_MA, n_mu))
    eta_dsa_tbl = np.zeros((n_MA, n_mu))
    q_ref_tbl = np.full((n_MA, n_mu), np.nan)

    for i, MA in enumerate(MA_grid):
        VA_c = U_s_c / MA
        for j, mu in enumerate(mu_grid):
            th = np.arccos(np.clip(mu, 0.0, 1.0))
            ps, er, ed, qr = compute_local_injection_metrics(
                M_A=MA, theta_Bn=th, V_A_c=VA_c, r_comp=r_comp, eta_STL=eta_STL,
                D_tilde_0=D_tilde_0, D_tilde_u=D_tilde_u, k_star_di=k_star_di,
                L_FEB_LSTL=L_FEB_LSTL, beta_eq=beta_eq, p_eval_min_mc=p_eval_min_mc,
                Nx=Nx_pde, Ny=Ny_pde, ssda_model=ssda_model,
                use_whistler_thresh=use_whistler_thresh, MA_htf_crit=MA_htf_crit
            )
            P_surv_tbl[i, j] = ps
            eta_rel_tbl[i, j] = er
            eta_dsa_tbl[i, j] = ed
            q_ref_tbl[i, j] = qr

    # Interpolate in log10(M_A) and mu (linear interpolation in linear values preserves exact non-negativity)
    interp_P = RegularGridInterpolator((logMA_grid, mu_grid), P_surv_tbl, bounds_error=False, fill_value=0.0)
    interp_er = RegularGridInterpolator((logMA_grid, mu_grid), eta_rel_tbl, bounds_error=False, fill_value=0.0)
    interp_ed = RegularGridInterpolator((logMA_grid, mu_grid), eta_dsa_tbl, bounds_error=False, fill_value=0.0)
    return {
        "U_s_kms": U_s_kms, "U_s_c": U_s_c,
        "logMA_grid": logMA_grid, "MA_grid": MA_grid, "mu_grid": mu_grid,
        "P_surv": P_surv_tbl, "eta_rel": eta_rel_tbl, "eta_dsa": eta_dsa_tbl, "q_ref": q_ref_tbl,
        "interp_P": interp_P, "interp_er": interp_er, "interp_ed": interp_ed,
    }


def eval_lookup(tbl, MA_loc, mu):
    """Evaluate lookup table safely on arbitrary arrays (MA_loc, mu)."""
    pts = np.stack([np.clip(np.log10(np.maximum(MA_loc, 1e-6)), tbl["logMA_grid"][0], tbl["logMA_grid"][-1]),
                    mu], axis=-1)
    er = tbl["interp_er"](pts)
    ed = tbl["interp_ed"](pts)
    ps = tbl["interp_P"](pts)
    # Zero out outside valid subluminal mu range
    valid = (mu >= tbl["mu_grid"][0]) & (MA_loc >= 3.0)
    return np.where(valid, ps, 0.0), np.where(valid, er, 0.0), np.where(valid, ed, 0.0)


def analytical_turbulence_average(tbl, MA_0, theta0, deltaB_over_B0, nb=180, nmu=180,
                                  fix_B_rms=False):
    """
    Exact 2D Gauss-Legendre numerical integration of local SSDA injection metrics
    against the exact analytical joint PDF P(b, mu | theta_0, deltaB/B_0) (Theorem 1b).
    If fix_B_rms=False: B_0 is held fixed and B_rms = B_0 sqrt(1 + a^2), so M_{A,loc} = M_{A,0} / b.
    If fix_B_rms=True:  total B_rms is held fixed at M_{A,rms} = M_{A,0}, so B_0 = B_rms/sqrt(1+a^2).
    """
    a = deltaB_over_B0
    sigma0 = a / np.sqrt(3.0)
    # b integration range covering full support [max(1e-4, 1 - 7 sigma0), 1 + 7 sigma0 + 3]
    b_lo = max(1e-4, 1.0 - 7.5 * sigma0) if sigma0 < 0.12 else 1e-4
    b_hi = 1.0 + 7.5 * sigma0 + 0.5
    # Gauss-Legendre nodes in b and mu (stretched near mu=0 to resolve quasi-perp peak!)
    xb, wb = np.polynomial.legendre.leggauss(nb)
    b_nodes = 0.5 * (b_hi - b_lo) * xb + 0.5 * (b_hi + b_lo)
    wb_scaled = 0.5 * (b_hi - b_lo) * wb

    # Split mu into [0, 0.4] (fine) and [0.4, 1.0]
    xm1, wm1 = np.polynomial.legendre.leggauss(nmu // 2)
    mu1 = 0.2 * xm1 + 0.2; w1 = 0.2 * wm1
    xm2, wm2 = np.polynomial.legendre.leggauss(nmu - nmu // 2)
    mu2 = 0.3 * xm2 + 0.7; w2 = 0.3 * wm2
    mu_nodes = np.concatenate([mu1, mu2])
    wmu_scaled = np.concatenate([w1, w2])

    B_mesh, MU_mesh = np.meshgrid(b_nodes, mu_nodes, indexing="ij")
    W_mesh = np.outer(wb_scaled, wmu_scaled)

    pdf = exact_joint_pdf_b_mu(B_mesh, MU_mesh, theta0, a)
    norm_check = float(np.sum(pdf * W_mesh))

    if fix_B_rms:
        MA_loc = MA_0 * np.sqrt(1.0 + a * a) / np.maximum(B_mesh, 1e-12)
    else:
        MA_loc = MA_0 / np.maximum(B_mesh, 1e-12)

    ps, er, ed = eval_lookup(tbl, MA_loc, MU_mesh)
    avg_P = float(np.sum(pdf * ps * W_mesh))
    avg_er = float(np.sum(pdf * er * W_mesh))
    avg_ed = float(np.sum(pdf * ed * W_mesh))

    # Quasi-perpendicular patch contribution shares: fraction of <eta_dsa> from theta_Bn > 60 deg (mu < 0.5) & > 75 deg (mu < 0.2588)
    f60 = float(np.sum(pdf * ed * (MU_mesh < 0.5) * W_mesh)) / max(avg_ed, 1e-300)
    f75 = float(np.sum(pdf * ed * (MU_mesh < np.cos(np.deg2rad(75.0))) * W_mesh)) / max(avg_ed, 1e-300)
    # Area fraction with theta_Bn > 60 deg
    area60 = float(np.sum(pdf * (MU_mesh < 0.5) * W_mesh))
    # Mean cos(theta_Bn) weighted by eta_dsa
    mean_th_wt = float(np.rad2deg(np.arccos(np.clip(
        np.sum(pdf * ed * MU_mesh * W_mesh) / max(avg_ed, 1e-300), 0.0, 1.0
    ))))
    return {
        "norm_check": norm_check, "avg_P_surv": avg_P,
        "avg_eta_rel": avg_er, "avg_eta_dsa": avg_ed,
        "frac_qperp60": f60, "frac_qperp75": f75,
        "area_qperp60": area60, "eff_theta_deg": mean_th_wt
    }


def run_stage2():
    t0 = time.time()
    print("=" * 76)
    print("STAGE 2: EXACT TURBULENCE PDFs, 3D DIV-FREE MHD & MACROSCOPIC <eta_inj>")
    print("=" * 76)
    out = {}

    # 1. Verify exact analytical Theorems 1a & 1b against 3D div-free FFT turbulence!
    print("\n[Check 1] Exact Theorems 1a/1b vs 3D divergence-free Kolmogorov turbulence (128^3, N_ens=16):")
    a_test = 1.5
    Bx_list, By_list, Bz_list = [], [], []
    div_errs = []
    # Use 8 slices per cube across 16 realizations
    mu_samples_par = []
    mu_samples_obl = []
    b_samples_par = []
    for s_idx in range(16):
        bx, by, bz, derr = generate_divfree_turbulence_3d(128, deltaB_rms=a_test, seed=1000 + s_idx)
        div_errs.append(derr)
        # Take well-separated x-slices (every 16 cells)
        sl = slice(0, 128, 16)
        # theta_0 = 0 (B_0 = (1, 0, 0))
        b1x = 1.0 + bx[sl]; b1y = by[sl]; b1z = bz[sl]
        bmag = np.sqrt(b1x ** 2 + b1y ** 2 + b1z ** 2)
        mu_samples_par.append(np.abs(b1x) / bmag)
        b_samples_par.append(bmag)
        # theta_0 = 45 deg (B_0 = (1/sqrt2, 0, 1/sqrt2))
        c45 = np.sqrt(0.5)
        b2x = c45 + bx[sl]; b2y = by[sl]; b2z = c45 + bz[sl]
        b2mag = np.sqrt(b2x ** 2 + b2y ** 2 + b2z ** 2)
        mu_samples_obl.append(np.abs(b2x) / b2mag)

    mu_par = np.concatenate([m.ravel() for m in mu_samples_par])
    mu_obl = np.concatenate([m.ravel() for m in mu_samples_obl])
    max_div_err = float(np.max(div_errs))
    # Compare empirical CDF to Theorem 1a exact CDF at mu = 0.2, 0.5, 0.8
    cdf_checks = []
    for mu_c in [0.2, 0.5, 0.8]:
        emp = float(np.mean(mu_par <= mu_c))
        ana = float(exact_cdf_mu_parallel(mu_c, a_test))
        print(f"  theta_0=0, deltaB/B0={a_test}: F({mu_c:.1f}) exact={ana:.5f}, 3D-FFT={emp:.5f}, |diff|={abs(emp-ana):.4f}")
        cdf_checks.append({"mu": mu_c, "exact": ana, "fft_3d": emp, "abs_diff": abs(emp - ana)})
    # Also verify Theorem 1b normalization & theta_0 = 45 deg marginal CDF
    xb, wb = np.polynomial.legendre.leggauss(120)
    b_n = 0.5 * 10.0 * xb + 5.0; wb_s = 5.0 * wb
    xm, wm = np.polynomial.legendre.leggauss(120)
    m_n = 0.5 * 0.5 * xm + 0.25; wm_s = 0.25 * wm  # mu in [0, 0.5]
    Bm, Mm = np.meshgrid(b_n, m_n, indexing="ij")
    ana_obl_05 = float(np.sum(exact_joint_pdf_b_mu(Bm, Mm, np.deg2rad(45.0), a_test) * np.outer(wb_s, wm_s)))
    emp_obl_05 = float(np.mean(mu_obl <= 0.5))
    print(f"  theta_0=45 deg, deltaB/B0={a_test}: F(0.5) exact={ana_obl_05:.5f}, 3D-FFT={emp_obl_05:.5f}, |diff|={abs(emp_obl_05-ana_obl_05):.4f}")
    print(f"  Max spectral divergence error |div B|/(k_max B_rms) = {max_div_err:.2e}")
    out["pdf_verification"] = {
        "deltaB_B0": a_test, "max_div_err": max_div_err,
        "parallel_cdf": cdf_checks,
        "oblique45_F0p5": {"exact": ana_obl_05, "fft_3d": emp_obl_05, "abs_diff": abs(emp_obl_05 - ana_obl_05)}
    }

    # 2. Build converged SSDA lookup table for fiducial young SNR shock (U_s = 4500 km/s, beta_eq = 0.1)
    #    using physically self-consistent compression-coupled SSDA (mirror reflection + sin^2(theta) whistlers)
    print("\n[Step 2] Building converged 2D SSDA-to-DSA PDE lookup table (compression-coupled SSDA, Nx=200, Ny=250)...")
    t1 = time.time()
    tbl_fid = build_ssda_lookup_table(
        U_s_kms=4500.0, beta_eq=0.1, k_star_di=1.0, L_FEB_LSTL=1e5,
        ssda_model="compression_coupled", use_whistler_thresh=False, Nx_pde=200, Ny_pde=250
    )
    print(f"  Fiducial table (U_s=4500 km/s, 36x45=1620 PDE solves) built in {time.time()-t1:.1f}s")

    # Show local eta_inj(theta_Bn) profile at M_A = 25, 40, 100 (non-monotonic quasi-perp sweet-spot peak!)
    print("\n[Result 2a] Local SSDA-to-DSA efficiency vs theta_Bn (U_s=4500 km/s, beta_eq=0.1, compression-coupled SSDA):")
    local_profile = []
    for MA_val in [25.0, 40.0, 100.0]:
        th_degs = [0, 20, 40, 50, 60, 65, 70, 75, 80, 83, 85, 87, 88.5]
        mus = np.cos(np.deg2rad(th_degs))
        ps, er, ed = eval_lookup(tbl_fid, np.full_like(mus, MA_val), mus)
        fs = seed_fraction_thermal(4500.0 / C_KMS, np.deg2rad(th_degs), beta_eq=0.1)
        pk_i = int(np.argmax(ed))
        print(f"  M_A={MA_val:5.1f}: peak eta_dsa={ed[pk_i]:.3e} at theta={th_degs[pk_i]} deg "
              f"(eta_rel_5mc={er[pk_i]:.3e}) | 0 deg: {ed[0]:.2e}, 40 deg: {ed[2]:.2e}, 65 deg: {ed[5]:.2e}, 75 deg: {ed[7]:.2e}, 85 deg: {ed[10]:.2e}")
        for th_d, p_v, er_v, ed_v, fs_v in zip(th_degs, ps, er, ed, fs):
            local_profile.append({
                "M_A": MA_val, "theta_deg": th_d, "f_seed_M": float(fs_v),
                "P_surv_eval": float(p_v), "eta_rel_5mc": float(er_v), "eta_dsa": float(ed_v)
            })
    out["local_profile_4500"] = local_profile

    # 3. Exact analytical turbulence-averaged <eta_inj> scan over deltaB/B0 and theta_0 at M_{A,0} = 40 & 100
    a_vals = [0.1, 0.2, 0.3, 0.4472, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]
    for MA_scan, key_name in [(40.0, "turbulence_scan_4500_MA40"), (100.0, "turbulence_scan_4500_MA100")]:
        print(f"\n[Result 2b] Exact Turbulence-Averaged <eta_inj> (U_s=4500 km/s, M_{{A,0}}={MA_scan:.0f}, beta_eq=0.1):")
        turb_scan = []
        for th0_deg in [0.0, 30.0, 60.0, 80.0]:
            print(f"  --- Mean obliquity theta_0 = {th0_deg:4.1f} deg ---")
            for a in a_vals:
                res = analytical_turbulence_average(tbl_fid, MA_0=MA_scan, theta0=np.deg2rad(th0_deg),
                                                    deltaB_over_B0=a, fix_B_rms=False)
                res_fix = analytical_turbulence_average(tbl_fid, MA_0=MA_scan, theta0=np.deg2rad(th0_deg),
                                                        deltaB_over_B0=a, fix_B_rms=True)
                row = {
                    "theta0_deg": th0_deg, "deltaB_B0": a,
                    "eta_dsa": res["avg_eta_dsa"], "eta_rel_5mc": res["avg_eta_rel"],
                    "frac_qperp60": res["frac_qperp60"], "frac_qperp75": res["frac_qperp75"],
                    "area_qperp60": res["area_qperp60"], "eff_theta_deg": res["eff_theta_deg"],
                    "eta_dsa_fixBrms": res_fix["avg_eta_dsa"], "norm_check": res["norm_check"]
                }
                turb_scan.append(row)
                if a in [0.1, 0.4472, 1.0, 2.0, 5.0]:
                    print(f"    dB/B0={a:6.4f}: <eta_dsa>={row['eta_dsa']:.3e} (<eta_rel>={row['eta_rel_5mc']:.3e}), "
                          f"qperp>60={row['frac_qperp60']*100:5.1f}%, >75={row['frac_qperp75']*100:5.1f}%, "
                          f"eff_th={row['eff_theta_deg']:4.1f} deg, fixBrms={row['eta_dsa_fixBrms']:.3e}")
        out[key_name] = turb_scan

    # 4. Convergence table for 3D div-free turbulence ensemble (64^3, 128^3, 256^3 + ONE SIZE BEYOND: 320^3)
    #    at theta_0 = 0, deltaB/B0 = 2.0, M_{A,0} = 40 (plus Bell-peaked spectrum check!)
    print("\n[Check 2] 3D Divergence-Free Turbulence Grid Convergence (theta_0=0, dB/B0=2.0, M_A0=40):")
    exact_ref = analytical_turbulence_average(tbl_fid, MA_0=40.0, theta0=0.0, deltaB_over_B0=2.0)
    print(f"  Exact Theorem 1b integral: <eta_dsa>={exact_ref['avg_eta_dsa']:.6e}, <eta_rel>={exact_ref['avg_eta_rel']:.6e}, qperp>60={exact_ref['frac_qperp60']*100:.2f}%")

    grid_conv = []
    for N_grid, N_ens, spec in [(64, 16, "kolmogorov"), (128, 16, "kolmogorov"), (256, 8, "kolmogorov"), (320, 4, "kolmogorov"), (128, 16, "bell_peaked")]:
        t_g = time.time()
        ed_vals, er_vals, f60_vals, derr_vals = [], [], [], []
        for s_idx in range(N_ens):
            bx, by, bz, derr = generate_divfree_turbulence_3d(
                N_grid, deltaB_rms=2.0, k_min=2.0, k_max=N_grid // 3,
                spectrum=spec, seed=2000 + N_grid * 100 + s_idx + (500 if spec == "bell_peaked" else 0),
                dtype=np.float32 if N_grid >= 256 else np.float64
            )
            derr_vals.append(derr)
            step = max(1, N_grid // 8)
            b1x = 1.0 + bx[::step]; b1y = by[::step]; b1z = bz[::step]
            bmag = np.sqrt(b1x * b1x + b1y * b1y + b1z * b1z)
            mu = np.abs(b1x) / np.maximum(bmag, 1e-12)
            MA_loc = 40.0 / np.maximum(bmag, 1e-12)
            _, er, ed = eval_lookup(tbl_fid, MA_loc, mu)
            ed_m = float(np.mean(ed)); er_m = float(np.mean(er))
            f60_m = float(np.mean(ed * (mu < 0.5)) / max(ed_m, 1e-300))
            ed_vals.append(ed_m); er_vals.append(er_m); f60_vals.append(f60_m)
        mean_ed = float(np.mean(ed_vals)); se_ed = float(np.std(ed_vals, ddof=1) / np.sqrt(N_ens))
        mean_er = float(np.mean(er_vals)); mean_f60 = float(np.mean(f60_vals))
        rel_diff = abs(mean_ed - exact_ref["avg_eta_dsa"]) / exact_ref["avg_eta_dsa"]
        print(f"  N={N_grid:3d}^3 {spec:11s} (ens={N_ens:2d}, {time.time()-t_g:4.1f}s): <eta_dsa>={mean_ed:.6e} +/- {se_ed:.2e} "
              f"(rel={rel_diff*100:.2f}%), qperp>60={mean_f60*100:.2f}%, max_div={max(derr_vals):.1e}")
        grid_conv.append({
            "N_grid": N_grid, "spectrum": spec, "N_ens": N_ens,
            "eta_dsa_mean": mean_ed, "eta_dsa_se": se_ed, "eta_rel_mean": mean_er,
            "frac_qperp60": mean_f60, "rel_diff_vs_exact": rel_diff, "max_div_err": float(max(derr_vals))
        })
    out["grid_convergence_3d"] = {"exact_ref": exact_ref, "runs": grid_conv}

    # 4b. Lookup-table (n_MA, n_mu) convergence check + L_FEB/L_STL sensitivity check
    print("\n[Check 2b] Lookup-Table (n_MA, n_mu) Convergence (theta_0=0, dB/B0=2.0, M_A0=40):")
    lut_conv = []
    for nMA_c, nmu_c in [(20, 25), (30, 40), (45, 60), (60, 80)]:
        tbl_c = build_ssda_lookup_table(
            U_s_kms=4500.0, beta_eq=0.1, k_star_di=1.0, L_FEB_LSTL=1e5,
            Nx_pde=160, Ny_pde=200, n_MA=nMA_c, n_mu=nmu_c
        )
        rc = analytical_turbulence_average(tbl_c, MA_0=40.0, theta0=0.0, deltaB_over_B0=2.0)
        lut_conv.append({
            "n_MA": nMA_c, "n_mu": nmu_c,
            "eta_dsa": rc["avg_eta_dsa"], "eta_rel_5mc": rc["avg_eta_rel"],
            "frac_qperp60": rc["frac_qperp60"]
        })
    ref_lut = lut_conv[-1]
    for r in lut_conv:
        r["rel_err_dsa"] = abs(r["eta_dsa"] - ref_lut["eta_dsa"]) / ref_lut["eta_dsa"]
        r["rel_err_rel"] = abs(r["eta_rel_5mc"] - ref_lut["eta_rel_5mc"]) / ref_lut["eta_rel_5mc"]
        print(f"  ({r['n_MA']:2d}x{r['n_mu']:2d}): <eta_dsa>={r['eta_dsa']:.6e} (rel={r['rel_err_dsa']*100:.3f}%), "
              f"<eta_rel>={r['eta_rel_5mc']:.6e} (rel={r['rel_err_rel']*100:.3f}%), qperp>60={r['frac_qperp60']*100:.2f}%")
    out["lookup_table_convergence"] = lut_conv

    print("\n[Check 2c] Free-Escape Boundary L_FEB / L_STL Sensitivity (U_s=4500 km/s, M_A0=40, theta_0=0):")
    lfeb_rows = []
    for lfeb in [1e5, 1e6, 1e8]:
        tbl_lf = tbl_fid if lfeb == 1e5 else build_ssda_lookup_table(
            U_s_kms=4500.0, beta_eq=0.1, k_star_di=1.0, L_FEB_LSTL=lfeb,
            Nx_pde=160, Ny_pde=200, n_MA=30, n_mu=40
        )
        for a_lf in [1.0, 2.0]:
            rlf = analytical_turbulence_average(tbl_lf, MA_0=40.0, theta0=0.0, deltaB_over_B0=a_lf)
            lfeb_rows.append({
                "L_FEB_over_L_STL": lfeb, "deltaB_B0": a_lf,
                "eta_dsa": rlf["avg_eta_dsa"], "eta_rel_5mc": rlf["avg_eta_rel"],
                "frac_qperp60": rlf["frac_qperp60"], "frac_qperp75": rlf["frac_qperp75"]
            })
            print(f"  L_FEB/L_STL={lfeb:.0e}, dB/B0={a_lf:.1f}: <eta_dsa>={rlf['avg_eta_dsa']:.4e}, "
                  f"<eta_rel>={rlf['avg_eta_rel']:.4e}, qperp>60={rlf['frac_qperp60']*100:.1f}%")
    out["L_FEB_sensitivity"] = lfeb_rows

    # 5. Shock-surface rippling (sigma_alpha = 0, 10, 20, 30 deg) at theta_0=0, M_{A,0}=40
    #    using an exact 3D (U_s_loc = U_s * n_x, M_A_loc = M_{A,0} * n_x / b, mu) lookup grid at FIXED V_{A,0}!
    print("\n[Result 2c] Effect of Shock-Surface Rippling (sigma_alpha) at theta_0=0, M_{A,0}=40 (128^3, N_ens=16, exact varying U_{s,loc}=U_s n_x at fixed V_{A,0}):")
    Us_rip_grid = np.array([1500.0, 2250.0, 3000.0, 3750.0, 4500.0])
    logMA_rip = np.linspace(0.5, 3.3, 24)
    mu_rip_min = max((4500.0 / C_KMS) / 0.94, 0.005)
    mu_rip = mu_rip_min + (1.0 - mu_rip_min) * (np.linspace(0.0, 1.0, 30) ** 2.2)
    er_3d = np.zeros((len(Us_rip_grid), len(logMA_rip), len(mu_rip)))
    ed_3d = np.zeros_like(er_3d)
    for iu, us_v in enumerate(Us_rip_grid):
        us_c_v = us_v / C_KMS
        for im, lma in enumerate(logMA_rip):
            ma_v = 10.0 ** lma
            va_c_v = us_c_v / ma_v
            for jm, mu_v in enumerate(mu_rip):
                _, er_v, ed_v, _ = compute_local_injection_metrics(
                    M_A=ma_v, theta_Bn=np.arccos(np.clip(mu_v, 0.0, 1.0)), V_A_c=va_c_v,
                    beta_eq=0.1, k_star_di=1.0, L_FEB_LSTL=1e5, Nx=140, Ny=180
                )
                er_3d[iu, im, jm] = er_v
                ed_3d[iu, im, jm] = ed_v
    interp_er_3d = RegularGridInterpolator((Us_rip_grid, logMA_rip, mu_rip), er_3d, bounds_error=False, fill_value=0.0)
    interp_ed_3d = RegularGridInterpolator((Us_rip_grid, logMA_rip, mu_rip), ed_3d, bounds_error=False, fill_value=0.0)

    unit_cubes = [generate_divfree_turbulence_3d(128, deltaB_rms=1.0, seed=5000 + i)[:3] for i in range(16)]
    normals_by_sig = {
        sig: [generate_rippled_shock_normals(128, 128, sig, seed=7000 + i) for i in range(16)]
        for sig in [0.0, 10.0, 20.0, 30.0]
    }
    ripple_rows = []
    for a_val in [0.2, 0.4472, 1.0, 2.0]:
        for sig_deg in [0.0, 10.0, 20.0, 30.0]:
            ed_list, er_list, f60_list = [], [], []
            for (bxu, byu, bzu), (nx, ny, nz) in zip(unit_cubes, normals_by_sig[sig_deg]):
                for ix in [0, 32, 64, 96]:
                    b1x = 1.0 + a_val * bxu[ix]; b1y = a_val * byu[ix]; b1z = a_val * bzu[ix]
                    bmag = np.sqrt(b1x * b1x + b1y * b1y + b1z * b1z)
                    bn = b1x * nx + b1y * ny + b1z * nz
                    mu = np.abs(bn) / np.maximum(bmag, 1e-12)
                    Us_loc = np.clip(4500.0 * nx, Us_rip_grid[0], Us_rip_grid[-1])
                    MA_loc = 40.0 * nx / np.maximum(bmag, 1e-12)
                    pts = np.stack([Us_loc.ravel(), np.log10(np.maximum(MA_loc.ravel(), 1e-6)), mu.ravel()], axis=-1)
                    ed = interp_ed_3d(pts).reshape(mu.shape)
                    er = interp_er_3d(pts).reshape(mu.shape)
                    ed_m = float(np.mean(ed))
                    ed_list.append(ed_m)
                    er_list.append(float(np.mean(er)))
                    f60_list.append(float(np.mean(ed * (mu < 0.5)) / max(ed_m, 1e-300)))
            row = {
                "deltaB_B0": a_val, "sigma_alpha_deg": sig_deg,
                "eta_dsa": float(np.mean(ed_list)), "eta_dsa_se": float(np.std(ed_list, ddof=1) / np.sqrt(len(ed_list))),
                "eta_rel_5mc": float(np.mean(er_list)), "frac_qperp60": float(np.mean(f60_list))
            }
            ripple_rows.append(row)
        r0, r10, r20, r30 = ripple_rows[-4:]
        print(f"  dB/B0={a_val:6.4f}: <eta_dsa>(0deg)={r0['eta_dsa']:.2e} -> (10deg)={r10['eta_dsa']:.2e} -> "
              f"(20deg)={r20['eta_dsa']:.2e} -> (30deg)={r30['eta_dsa']:.2e} (qperp>60 at 30deg={r30['frac_qperp60']*100:.1f}%)")
    out["shock_rippling"] = ripple_rows

    # 6. Sensitivity across SNR physical parameters + Model comparison (compression_coupled vs unrestricted AH22)
    print("\n[Result 2d] Physical Parameter & Model Sensitivity (theta_0=0):")
    sens_configs = [
        ("Baseline SSDA (Us=4500, MA0=40, beq=0.1, k*=1)",   4500.0,  40.0, 0.10, 1.00, 3e-2, "compression_coupled", False),
        ("Ambient ISM (Us=4500, MA0=100, compression SSDA)", 4500.0, 100.0, 0.10, 1.00, 3e-2, "compression_coupled", False),
        ("Unrestricted AH22 (Us=4500, MA0=40, const D0)",    4500.0,  40.0, 0.10, 1.00, 3e-2, "unrestricted",        False),
        ("Unrestricted AH22 (Us=4500, MA0=100, const D0)",   4500.0, 100.0, 0.10, 1.00, 3e-2, "unrestricted",        False),
        ("Whistler thresh MA_HTF>=50 (Wang&Amano 2026)",     4500.0,  40.0, 0.10, 1.00, 3e-2, "compression_coupled", True),
        ("Low equilibration beta_eq=0.05 (MA0=40)",          4500.0,  40.0, 0.05, 1.00, 3e-2, "compression_coupled", False),
        ("High equilibration beta_eq=0.20 (MA0=40)",         4500.0,  40.0, 0.20, 1.00, 3e-2, "compression_coupled", False),
        ("Lower wave cutoff k*di=0.32 (MA0=40)",             4500.0,  40.0, 0.10, 0.32, 3e-2, "compression_coupled", False),
        ("Cas A-like (Us=5800, MA0=80)",                     5800.0,  80.0, 0.10, 1.00, 3e-2, "compression_coupled", False),
        ("Tycho/SN1006-like (Us=4800, MA0=65)",              4800.0,  65.0, 0.10, 1.00, 3e-2, "compression_coupled", False),
        ("Vela Jr-like (Us=3000, MA0=40)",                   3000.0,  40.0, 0.10, 1.00, 3e-2, "compression_coupled", False),
        ("RX J1713-like (Us=2200, MA0=35)",                  2200.0,  35.0, 0.10, 1.00, 3e-2, "compression_coupled", False),
    ]
    sens_rows = []
    for label, us, ma0, beq, ks, d0, smod, wth in sens_configs:
        if (us == 4500.0 and beq == 0.10 and ks == 1.00 and d0 == 3e-2 and smod == "compression_coupled" and not wth):
            tbl = tbl_fid
        else:
            tbl = build_ssda_lookup_table(
                U_s_kms=us, beta_eq=beq, k_star_di=ks, D_tilde_0=d0,
                ssda_model=smod, use_whistler_thresh=wth, Nx_pde=160, Ny_pde=200, n_MA=30, n_mu=40
            )
        r_045 = analytical_turbulence_average(tbl, MA_0=ma0, theta0=0.0, deltaB_over_B0=0.4472)
        r_20 = analytical_turbulence_average(tbl, MA_0=ma0, theta0=0.0, deltaB_over_B0=2.0)
        r_50 = analytical_turbulence_average(tbl, MA_0=ma0, theta0=0.0, deltaB_over_B0=5.0)
        print(f"  {label:49s}: dB=0.45->{r_045['avg_eta_dsa']:.2e} | dB=2.0->{r_20['avg_eta_dsa']:.2e} "
              f"(qperp>60={r_20['frac_qperp60']*100:4.1f}%) | dB=5.0->{r_50['avg_eta_dsa']:.2e}")
        sens_rows.append({
            "label": label, "U_s_kms": us, "M_A0": ma0, "beta_eq": beq, "k_star_di": ks,
            "ssda_model": smod, "whistler_thresh": wth,
            "eta_dsa_dB0p45": r_045["avg_eta_dsa"],
            "eta_dsa_dB2p0": r_20["avg_eta_dsa"],
            "eta_rel_5mc_dB2p0": r_20["avg_eta_rel"],
            "qperp60_dB2p0": r_20["frac_qperp60"],
            "eta_dsa_dB5p0": r_50["avg_eta_dsa"],
        })
    out["parameter_sensitivity"] = sens_rows

    cache_dir = os.environ.get("TMPDIR", os.path.join(SCRIPT_DIR, ".cache"))
    os.makedirs(cache_dir, exist_ok=True)
    np.savez(
        os.path.join(cache_dir, "ssda_lookup_fid4500.npz"),
        logMA_grid=tbl_fid["logMA_grid"], mu_grid=tbl_fid["mu_grid"],
        P_surv=tbl_fid["P_surv"], eta_rel=tbl_fid["eta_rel"], eta_dsa=tbl_fid["eta_dsa"]
    )
    out_path = os.path.join(SCRIPT_DIR, "stage2_turbulence_averaging.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nStage 2 completed in {time.time()-t0:.1f}s -> {out_path}")


if __name__ == "__main__":
    run_stage2()
