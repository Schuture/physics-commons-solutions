#!/usr/bin/env python3
"""
PC-004197: Origin of the Belle II and BaBar Three-Pion HVP Integral Tension
Self-contained, offline-reproducible analysis pipeline covering:
  1. Official data & covariance verification + published benchmark reproduction
     (Belle II 2404.04915 + HEPData ins2775022, BaBar 2110.00520 + GitHub eakozyrev/3pi_unfold,
      SND 2026 2603.01635v3, Ignatov VP v2.9/v2.7/v2.0, HHK23 bareta3pi.dat 2307.02546).
  2. Unified common-interval & common-convention audit (8 primary intervals + 14 resonance-shoulder zones),
     combined BaBar + SND 2026 benchmark, and complete convention shift budget.
  3. Individual experiment VMD fits (exact 3pi Dalitz phase space W_{rho pi}(s), exact Gauss-Legendre
     bin averaging, exact Gauss-Hermite beam-spread convolution) quantifying bin-reweighting bias
     and the -8.7% d'Agostini bias in additive covariance fits to Belle II.
  4. Joint 3-experiment nested hypothesis hierarchy (H0, H1a, H1b, H2, H3, H3_area, H3_res, H3_plus)
     on [0.62, 1.10] GeV (360 pts) and [0.62, 1.80] GeV (416 pts) under three covariance treatments:
     (M1) d'Agostini-free log-normal nuisance profiling (logN),
     (M2) d'Agostini-free iterative t0 full covariance (iter_t0),
     (M3) standard additive covariance (additive).
  5. Quantitative systematic budget attribution & irreducibility analysis.
  6. Convergence tables (W_{3pi}, n_gl, n_gh, HVP quadrature), Toy-MC closure (N=500 vs N=2000),
     Belle II covariance sensitivity envelope (10 covariance models), and diagnostic figures.

Usage (single-command reproduction, <=2 CPU cores):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-004197/run_analysis.py
"""
import os
import json
import time
import numpy as np
from scipy import interpolate, optimize, stats, linalg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# Physical constants (PDG 2024/2026)
ALPHA_EM = 1.0 / 137.035999177
M_MU = 0.1056583755         # GeV
HBARC2_NB = 0.3893793721e6  # GeV^2 * nb
M_PIC = 0.13957039
M_PI0 = 0.1349768
M_KC = 0.493677
M_K0 = 0.497611
M_ETA = 0.547862
M_RHO0 = 0.77526
M_RHOC = 0.77511
G_RHO = 0.1491


# ===========================================================================
# 1. QED KERNEL, VACUUM POLARIZATION, FSR, AND 3PI DALITZ PHASE SPACE
# ===========================================================================
def qed_kernel_K(s):
    """Exact analytic leading-order HVP QED kernel K(s) [WP20, Brodsky & de Rafael 1968]."""
    s = np.asarray(s, dtype=np.float64)
    z = M_MU**2 / s
    beta = np.sqrt(1.0 - 4.0 * z)
    x = (1.0 - beta) / (1.0 + beta)
    t1 = x**2 * (1.0 - 0.5 * x**2)
    t2 = ((1.0 + x)**2 * (1.0 + x**2) / x**2) * (np.log1p(x) - x + 0.5 * x**2)
    t3 = ((1.0 + x) / (1.0 - x)) * x**2 * np.log(x)
    return t1 + t2 + t3


def load_vp_npz(tag):
    """Load compact Ignatov VP table (exact grid from vpol_all_bare_sum_v*.dat)."""
    arr = np.load(os.path.join(DATA_DIR, f"ignatov_vp_{tag}.npz"))["data"]
    s, re_p, im_p = arr[:, 0], arr[:, 2], arr[:, 3]
    err_re, err_im, corr = arr[:, 5], arr[:, 6], arr[:, 7]
    vp_factor = (1.0 - re_p)**2 + im_p**2
    df_dre = -2.0 * (1.0 - re_p)
    df_dim = 2.0 * im_p
    err_vp = np.sqrt((df_dre * err_re)**2 + (df_dim * err_im)**2 + 2.0 * corr * df_dre * df_dim * err_re * err_im)
    return {
        "s": s, "vp_factor": vp_factor, "err_vp": err_vp,
        "interp_vp": interpolate.interp1d(s, vp_factor, kind="linear", bounds_error=False, fill_value="extrapolate"),
        "interp_err_vp": interpolate.interp1d(s, err_vp, kind="linear", bounds_error=False, fill_value="extrapolate"),
    }


def load_hhk_fsr():
    """Load Hoferichter-Hoid-Kubis-Schuh (2307.02546) anc/bareta3pi.dat."""
    E_list, be_list = [], []
    with open(os.path.join(DATA_DIR, "bareta3pi.dat")) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("\\") or s.startswith("#"):
                continue
            p = s.split()
            if len(p) >= 2:
                E_list.append(float(p[0]))
                be_list.append(float(p[1]))
    E = np.array(E_list)
    be = np.array(be_list)
    interp_be = interpolate.interp1d(E, be, kind="cubic", bounds_error=False, fill_value=(be[0], be[-1]))

    def fsr_func(e_gev):
        e_gev = np.asarray(e_gev, dtype=np.float64)
        b_val = interp_be(np.clip(e_gev, E[0], E[-1]))
        eta = b_val / np.sqrt(np.maximum(1e-12, 1.0 - 9.0 * M_PIC**2 / (e_gev**2)))
        return 1.0 + (ALPHA_EM / np.pi) * eta

    return fsr_func


def hvp_weight_per_nb_gev(E_gev, vp_factor):
    """
    Exact HVP kernel weight W(E) such that a_mu^{3pi} = int dE * W(E) * sigma_dressed(E):
      a_mu = (alpha^2 / (3 pi^2)) int (K(s)/s) [sigma_0(s) / (4 pi alpha^2 / (3 s))] ds
           = (1 / (4 pi^3)) int 2 E K(E^2) |1 - Pi(E^2)|^2 sigma_dressed(E) dE / HBARC2_NB.
    """
    E_gev = np.asarray(E_gev, dtype=np.float64)
    return (2.0 * E_gev * qed_kernel_K(E_gev**2) * vp_factor) / (4.0 * np.pi**3 * HBARC2_NB)


def q_twobody(s, m1, m2):
    s = np.asarray(s, dtype=np.float64)
    lam = (s - (m1 + m2)**2) * (s - (m1 - m2)**2)
    return np.where(lam > 0.0, np.sqrt(np.maximum(0.0, lam)) / (2.0 * np.sqrt(np.maximum(1e-12, s))), 0.0)


def rho_propagator(m2, m_rho=M_RHO0, g_rho=G_RHO):
    m2 = np.asarray(m2, dtype=np.float64)
    m = np.sqrt(np.maximum(1e-12, m2))
    q = q_twobody(m2, M_PIC, M_PIC)
    q0 = q_twobody(m_rho**2, M_PIC, M_PIC)
    g_run = g_rho * (m_rho**2 / m2) * (q / q0)**3
    return (m_rho**2 - m2) - 1j * m * g_run


def compute_W_rhopi_point(E, nx=64, ny=32):
    """Exact 2D Gauss-Legendre 3pi Dalitz phase-space volume W_{rho pi}(s) [SND 2003 Eq. (11)]."""
    if E <= 2.0 * M_PIC + M_PI0 + 1e-9:
        return 0.0
    s = E * E
    m0_min, m0_max = 2.0 * M_PIC, E - M_PI0
    gx, wx = np.polynomial.legendre.leggauss(nx)
    gy, wy = np.polynomial.legendre.leggauss(ny)
    t = 0.5 * (gx + 1.0)
    wt = 0.5 * wx
    dm = m0_max - m0_min
    m0 = m0_min + dm * (t**2)
    jac_m0 = 2.0 * dm * t

    m0_2 = m0**2
    e_p_star = 0.5 * m0
    p_p_star = np.sqrt(np.maximum(0.0, 0.25 * m0_2 - M_PIC**2))
    e_0_star = (s - m0_2 - M_PI0**2) / (2.0 * m0)
    p_0_star = np.sqrt(np.maximum(0.0, e_0_star**2 - M_PI0**2))

    u = 0.5 * (gy + 1.0)
    wu = 0.5 * wy
    m0_2_g, ep_g, pp_g, e0_g, p0_g = m0_2[:, None], e_p_star[:, None], p_p_star[:, None], e_0_star[:, None], p_0_star[:, None]
    u_g = u[None, :]

    mp2 = M_PIC**2 + M_PI0**2 + 2.0 * ep_g * e0_g - 2.0 * pp_g * p0_g * u_g
    mm2 = M_PIC**2 + M_PI0**2 + 2.0 * ep_g * e0_g + 2.0 * pp_g * p0_g * u_g
    amp2 = np.abs(1.0 / rho_propagator(m0_2_g, M_RHO0) + 1.0 / rho_propagator(mp2, M_RHOC) + 1.0 / rho_propagator(mm2, M_RHOC))**2
    integrand = 2.0 * (m0[:, None] * jac_m0[:, None]) * (m0_2_g / s) * ((pp_g * p0_g)**3) * (1.0 - u_g**2) * amp2
    return float(np.sum(wt[:, None] * wu[None, :] * integrand) / (12.0 * np.pi**2 * E))


def build_W_spline(nx=64, ny=32):
    E_grid = np.concatenate([
        np.linspace(0.42, 0.72, 120, endpoint=False),
        np.linspace(0.72, 0.85, 160, endpoint=False),
        np.linspace(0.85, 0.99, 80, endpoint=False),
        np.linspace(0.99, 1.06, 120, endpoint=False),
        np.linspace(1.06, 2.20, 140),
    ])
    W_grid = np.array([compute_W_rhopi_point(e, nx=nx, ny=ny) for e in E_grid])
    return interpolate.CubicSpline(E_grid, W_grid, extrapolate=True)


# ===========================================================================
# 2. VMD MODEL WITH NUISANCE MODES & EXACT OBSERVATION OPERATORS
# ===========================================================================
class VMD3Pi:
    BR_OM_3PI, BR_OM_PIG, BR_OM_2PI = 0.892, 0.0835, 0.0153
    BR_PHI_KKC, BR_PHI_KK0, BR_PHI_3PI, BR_PHI_ETAG = 0.491, 0.339, 0.1532, 0.01303
    BR_RHO_EE = 4.72e-5

    def __init__(self, W_sp):
        self.W_sp = W_sp

    def W(self, E):
        return np.maximum(0.0, self.W_sp(E))

    def gamma_omega(self, E, m_om, G_om):
        s, s0 = E * E, m_om * m_om
        w_rat = self.W(E) / self.W(m_om)
        qpg = q_twobody(s, M_PI0, 0.0) / q_twobody(s0, M_PI0, 0.0)
        q2p = q_twobody(s, M_PIC, M_PIC) / q_twobody(s0, M_PIC, M_PIC)
        rem = 1.0 - (self.BR_OM_3PI + self.BR_OM_PIG + self.BR_OM_2PI)
        return G_om * ((self.BR_OM_3PI + rem) * w_rat + self.BR_OM_PIG * qpg**3 + self.BR_OM_2PI * (s0 / s) * q2p**3)

    def gamma_phi(self, E, m_phi, G_phi):
        s, s0 = E * E, m_phi * m_phi
        w_rat = self.W(E) / self.W(m_phi)
        qkc = q_twobody(s, M_KC, M_KC) / q_twobody(s0, M_KC, M_KC)
        qk0 = q_twobody(s, M_K0, M_K0) / q_twobody(s0, M_K0, M_K0)
        qeg = q_twobody(s, M_ETA, 0.0) / q_twobody(s0, M_ETA, 0.0)
        rem = 1.0 - (self.BR_PHI_KKC + self.BR_PHI_KK0 + self.BR_PHI_3PI + self.BR_PHI_ETAG)
        return G_phi * (self.BR_PHI_KKC * (s0 / s) * qkc**3 + self.BR_PHI_KK0 * (s0 / s) * qk0**3
                        + (self.BR_PHI_3PI + rem) * w_rat + self.BR_PHI_ETAG * qeg**3)

    def gamma_rho(self, E):
        s, s0 = E * E, M_RHO0**2
        q = q_twobody(s, M_PIC, M_PIC) / q_twobody(s0, M_PIC, M_PIC)
        return G_RHO * (s0 / s) * q**3

    def sigma_nb(self, E, p_base, include_ompp=False, scale=1.0,
                 dE_om=0.0, dE_phi=0.0, dG_om=0.0, dG_phi=0.0, preserve_area=False):
        E = np.asarray(E, dtype=np.float64)
        if dE_om != 0.0 or dE_phi != 0.0:
            t = np.clip((E - 0.7827) / (1.0195 - 0.7827), 0.0, 1.0)
            E_eff = E - (dE_om * (1.0 - t) + dE_phi * t)
        else:
            E_eff = E

        p = np.array(p_base, dtype=np.float64)
        G_om0, G_phi0 = p[2], p[5]
        G_om = max(0.002, G_om0 + dG_om)
        G_phi = max(0.001, G_phi0 + dG_phi)

        # If preserve_area=True (unfolding resolution distortion conserves integrated event count),
        # rescale B_V -> B_V * (G_V0 / G_V) so int sigma_V dE is invariant under dG_V!
        B_om = max(0.0, p[0]) * 1e-5 * ((G_om0 / G_om) if preserve_area else 1.0)
        B_phi = max(0.0, p[3]) * 1e-5 * ((G_phi0 / G_phi) if preserve_area else 1.0)
        m_om, m_phi = p[1], p[4]
        phi_phi = np.deg2rad(p[6])
        B_rho3 = max(0.0, p[7]) * 1e-5
        phi_rho = np.deg2rad(p[8])
        B_omp = max(0.0, p[9]) * 1e-5
        m_omp = p[11] if (include_ompp and len(p) > 11) else 1.410
        G_omp = p[12] if (include_ompp and len(p) > 12) else 0.290

        s = E_eff * E_eff
        W_E = self.W(E_eff)
        D_om = m_om**2 - s - 1j * E_eff * self.gamma_omega(E_eff, m_om, G_om)
        D_phi = m_phi**2 - s - 1j * E_eff * self.gamma_phi(E_eff, m_phi, G_phi)
        D_rho = M_RHO0**2 - s - 1j * E_eff * self.gamma_rho(E_eff)
        D_omp = m_omp**2 - s - 1j * E_eff * (G_omp * W_E / self.W(m_omp))

        F = (
            (G_om * m_om**1.5 * np.sqrt(B_om)) / (D_om * np.sqrt(self.W(m_om)))
            + (G_phi * m_phi**1.5 * np.sqrt(B_phi) * np.exp(1j * phi_phi)) / (D_phi * np.sqrt(self.W(m_phi)))
            + (G_RHO * M_RHO0**1.5 * np.sqrt(self.BR_RHO_EE * B_rho3) * np.exp(1j * phi_rho)) / (D_rho * np.sqrt(self.W(M_RHO0)))
            - (G_omp * m_omp**1.5 * np.sqrt(B_omp)) / (D_omp * np.sqrt(self.W(m_omp)))
        )
        if include_ompp and len(p) >= 11:
            B_ompp = max(0.0, p[10]) * 1e-5
            m_ompp = p[13] if len(p) > 13 else 1.670
            G_ompp = p[14] if len(p) > 14 else 0.315
            D_ompp = m_ompp**2 - s - 1j * E_eff * (G_ompp * W_E / self.W(m_ompp))
            F = F + (G_ompp * m_ompp**1.5 * np.sqrt(B_ompp)) / (D_ompp * np.sqrt(self.W(m_ompp)))

        return scale * (12.0 * np.pi / (E_eff**3)) * (np.abs(F)**2) * W_E * HBARC2_NB

    def bin_avg(self, e_lo, e_hi, p_base, n_gl=16, include_ompp=False, scale=1.0,
                dE_om=0.0, dE_phi=0.0, dG_om=0.0, dG_phi=0.0, d_sig2=0.0, preserve_area=False, weierstrass_order=1):
        gx, wx = np.polynomial.legendre.leggauss(n_gl)
        e_nodes = 0.5 * (e_hi - e_lo)[:, None] * gx[None, :] + 0.5 * (e_hi + e_lo)[:, None]
        if abs(d_sig2) < 1e-12:
            vals = self.sigma_nb(e_nodes, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
        elif d_sig2 > 0:
            hx, hw = np.polynomial.hermite.hermgauss(9)
            e_c = e_nodes[:, :, None] + np.sqrt(2.0 * d_sig2) * hx[None, None, :]
            v_c = self.sigma_nb(e_c, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
            vals = np.sum(hw[None, None, :] * v_c, axis=2) / np.sqrt(np.pi)
        else:
            h = 0.00025 if weierstrass_order == 1 else 0.00050
            v0 = self.sigma_nb(e_nodes, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
            vp = self.sigma_nb(e_nodes + h, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
            vm = self.sigma_nb(e_nodes - h, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
            d2 = (vp - 2.0 * v0 + vm) / (h * h)
            if weierstrass_order >= 2:
                vp2 = self.sigma_nb(e_nodes + 2.0 * h, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
                vm2 = self.sigma_nb(e_nodes - 2.0 * h, p_base, include_ompp, scale, dE_om, dE_phi, dG_om, dG_phi, preserve_area)
                d4 = (vp2 - 4.0 * vp + 6.0 * v0 - 4.0 * vm + vm2) / (h ** 4)
                vals = np.maximum(0.0, v0 + 0.5 * d_sig2 * d2 + 0.125 * (d_sig2 ** 2) * d4)
            else:
                vals = np.maximum(0.0, v0 + 0.5 * d_sig2 * d2)
        return 0.5 * np.sum(wx[None, :] * vals, axis=1)

    def gauss_conv(self, E, sigma_E, p_base, n_gh=11, include_ompp=False):
        x, w = np.polynomial.hermite.hermgauss(n_gh)
        e_nodes = E[:, None] + np.sqrt(2.0) * sigma_E[:, None] * x[None, :]
        vals = self.sigma_nb(e_nodes, p_base, include_ompp=include_ompp)
        return np.sum(w[None, :] * vals, axis=1) / np.sqrt(np.pi)


def integrate_vmd_hvp(vmd, params, vp, e_lo, e_hi, include_ompp=False, fsr_func=None, remove_fsr=False, n_gl=16, fine_step=0.0005):
    def pedges(a, b, step):
        return np.linspace(a, b, max(2, int(np.ceil((b - a) / step))) + 1)
    zones = [(0.42, 0.75, fine_step * 4.0), (0.75, 0.82, fine_step), (0.82, 1.00, fine_step * 4.0),
             (1.00, 1.04, fine_step * 0.5), (1.04, 2.20, fine_step * 6.0)]
    parts = []
    for za, zb, st in zones:
        lz, hz = max(e_lo, za), min(e_hi, zb)
        if hz > lz + 1e-12:
            parts.append(pedges(lz, hz, st)[:-1])
    edges = np.concatenate(parts + [np.array([e_hi])]) if parts else np.linspace(e_lo, e_hi, 17)
    gx, wx = np.polynomial.legendre.leggauss(n_gl)
    a, b = edges[:-1], edges[1:]
    e_f = (0.5 * (b - a)[:, None] * gx[None, :] + 0.5 * (b + a)[:, None]).ravel()
    w_f = (0.5 * (b - a)[:, None] * wx[None, :]).ravel()
    sig = vmd.sigma_nb(e_f, params, include_ompp=include_ompp)
    if remove_fsr and fsr_func is not None:
        sig = sig / fsr_func(e_f)
    return float(np.sum(w_f * hvp_weight_per_nb_gev(e_f, vp["interp_vp"](e_f * e_f)) * sig) * 1e10)


def safe_rel(num, den):
    out = np.zeros_like(num, dtype=np.float64)
    m = np.abs(den) > 1e-6
    out[m] = num[m] / den[m]
    return out


def chol_inv(C, ridge=1e-12):
    Cs = 0.5 * (C + C.T)
    em = np.linalg.eigvalsh(Cs)[0]
    if em <= 0:
        Cs = Cs + (abs(em) + ridge) * np.eye(len(Cs))
    L = linalg.cholesky(Cs, lower=True)
    return linalg.solve_triangular(L, np.eye(len(Cs)), lower=True)


def decompose_b2_syst(C_syst, sig, e_mid):
    rel = np.where(e_mid < 1.05, 0.0215, 0.0280)
    C_norm = np.outer(rel * sig, rel * sig)
    C_pt = 0.5 * ((C_syst - C_norm) + (C_syst - C_norm).T)
    ev, ec = np.linalg.eigh(C_pt)
    return C_norm, (ec * np.maximum(ev, 0.0)) @ ec.T, float(ev[0])


# ===========================================================================
# 3. DATA LOADER
# ===========================================================================
def load_datasets(e_max=1.10):
    with open(os.path.join(DATA_DIR, "snd2026.json")) as f: snd = json.load(f)
    with open(os.path.join(DATA_DIR, "babar_low.json")) as f: bb_l = json.load(f)
    with open(os.path.join(DATA_DIR, "babar_high.json")) as f: bb_h = json.load(f)
    with open(os.path.join(DATA_DIR, "belle2_tex.json")) as f: b2 = json.load(f)
    bb_c = np.load(os.path.join(DATA_DIR, "babar_covs.npz"))
    b2_c = np.load(os.path.join(DATA_DIR, "belle2_covs.npz"))

    # SND 2026 (102 scan points, 0.56-1.10 GeV)
    E_sn = np.array([r["e_gev"] for r in snd])
    sE_sn = np.array([r["sigma_e_mev"] / 1000.0 for r in snd])
    sig_sn = np.array([r["sigma"] for r in snd])
    stat_sn = np.array([r["stat"] for r in snd])
    syst_sn = np.array([r["syst"] for r in snd])
    unc_sn = np.array([r["uncorr_syst_rel"] * r["sigma"] for r in snd])
    esp_sn = np.array([r["espread_1pdeltaE"] for r in snd])
    corr_sn = np.sqrt(np.maximum(0.0, syst_sn**2 - unc_sn**2))
    C_sn_pt = np.diag(stat_sn**2 + unc_sn**2)
    snd_d = {
        "rows": snd, "E": E_sn, "sigma_E": sE_sn, "sigma": sig_sn, "sigma_esp": sig_sn * esp_sn, "esp": esp_sn,
        "stat": stat_sn, "syst": syst_sn, "corr_vec": corr_sn,
        "C_pt": C_sn_pt, "C_full": C_sn_pt + np.outer(corr_sn, corr_sn), "sigma_norm": 0.0090,
    }

    # BaBar 2021
    bb_hi_sub = [r for r in bb_h if r["e_hi"] <= e_max + 1e-9] if e_max > 1.105 else []
    n_l, n_h = len(bb_l), len(bb_hi_sub)
    n_bb = n_l + n_h
    e_lo_bb = np.array([r["e_lo"] for r in bb_l] + [r["e_lo"] for r in bb_hi_sub])
    e_hi_bb = np.array([r["e_hi"] for r in bb_l] + [r["e_hi"] for r in bb_hi_sub])
    sig_bb = np.array([r["sigma"] for r in bb_l] + [r["sigma"] for r in bb_hi_sub])
    C_bb_stat = np.zeros((n_bb, n_bb))
    C_bb_stat[:n_l, :n_l] = bb_c["cov_stat"]
    C_bb_pt = np.zeros((n_bb, n_bb))
    C_bb_pt[:n_l, :n_l] = bb_c["cov_stat"] + bb_c["cov_syst_uncorr"]
    corr_bb = np.zeros(n_bb)
    corr_bb[:n_l] = np.array([r["syst_corr"] for r in bb_l])
    ext_v = np.zeros(n_bb)
    if n_h > 0:
        for k, r in enumerate(bb_hi_sub):
            C_bb_stat[n_l + k, n_l + k] = r["stat"]**2
            c13 = 0.013 * r["sigma"]
            ex = np.sqrt(max(0.0, r["syst"]**2 - c13**2))
            C_bb_pt[n_l + k, n_l + k] = r["stat"]**2 + (0.5 * ex)**2
            corr_bb[n_l + k] = c13
            ext_v[n_l + k] = np.sqrt(0.75) * ex
        C_bb_full = C_bb_pt + np.outer(corr_bb, corr_bb) + np.outer(ext_v, ext_v)
    else:
        C_bb_full = C_bb_pt + np.outer(corr_bb, corr_bb)
    rel_bb_hi = safe_rel(ext_v, sig_bb)
    bb_d = {
        "rows_low": bb_l, "rows_high": bb_h, "e_lo": e_lo_bb, "e_hi": e_hi_bb, "e_mid": 0.5 * (e_lo_bb + e_hi_bb),
        "sigma": sig_bb, "C_stat": C_bb_stat, "C_pt": C_bb_pt, "C_full": C_bb_full, "corr_vec": corr_bb,
        "ext_vec": ext_v, "rel_hi": rel_bb_hi, "has_high": n_h > 0,
        "sigma_hi_ref": float(np.median(rel_bb_hi[n_l:])) if n_h > 0 else 0.0,
        "cov_stat_114": bb_c["cov_stat"], "cov_syst_full_114": bb_c["cov_syst_full"], "sigma_norm": 0.0130,
    }

    # Belle II 2024 (drop the 2 zero-stat-var / negative-sigma bins at 0.7000-0.7025 and 1.0300-1.0325 for fitting)
    cs_all, cy_all, ci_all = b2_c["cov_stat"], b2_c["cov_syst"], b2_c["cov_inv"]
    idx = [i for i, r in enumerate(b2)
           if r["e_lo"] >= 0.62 - 1e-9 and r["e_hi"] <= e_max + 1e-9 and r["sigma"] > 0 and cs_all[i, i] > 0]
    e_lo_b2 = np.array([b2[i]["e_lo"] for i in idx])
    e_hi_b2 = np.array([b2[i]["e_hi"] for i in idx])
    e_mid_b2 = 0.5 * (e_lo_b2 + e_hi_b2)
    sig_b2 = np.array([b2[i]["sigma"] for i in idx])
    C_b2_stat = cs_all[np.ix_(idx, idx)]
    C_b2_syst = cy_all[np.ix_(idx, idx)]
    _, C_b2_syst_pt, min_ev = decompose_b2_syst(C_b2_syst, sig_b2, e_mid_b2)
    rel_b2_glob = np.full_like(e_mid_b2, 0.0215)
    sigma_b2_hi = float(np.sqrt(0.0280**2 - 0.0215**2))
    rel_b2_hi = np.where(e_mid_b2 >= 1.05, sigma_b2_hi, 0.0)
    rel_b2 = np.where(e_mid_b2 < 1.05, 0.0215, 0.0280)
    b2_d = {
        "rows_all": b2, "idx": idx, "e_lo": e_lo_b2, "e_hi": e_hi_b2, "e_mid": e_mid_b2, "sigma": sig_b2,
        "C_stat": C_b2_stat, "C_syst": C_b2_syst, "C_pt": C_b2_stat + C_b2_syst_pt,
        "C_full": C_b2_stat + C_b2_syst, "C_inv_hd": ci_all[np.ix_(idx, idx)],
        "cov_stat_all": cs_all, "cov_syst_all": cy_all,
        "corr_vec": rel_b2 * sig_b2, "rel_glob": rel_b2_glob, "rel_hi": rel_b2_hi,
        "sigma_norm": 0.0215, "sigma_norm_hi": sigma_b2_hi, "has_hi_bins": bool(np.any(e_mid_b2 >= 1.05)),
        "decomp_min_eig": min_ev,
    }
    return snd_d, bb_d, b2_d


# ===========================================================================
# 4. CORE ANALYSIS MODULES
# ===========================================================================
def run_benchmarks_and_common_audit(vmd, snd_d, bb_110, b2_110, vp29, vp27, vp20, fsr_func):
    # Fit SND 2026 & BaBar 2021 VMD curves for bin-reweighting & SND integration
    p0 = np.array([6.648, 0.782703, 0.008598, 4.154, 1.019488, 0.004265, 156.8, 4.7, -95.3, 0.15])
    blo = [4.0, 0.780, 0.0065, 2.0, 1.017, 0.0025, 100.0, 0.0, -180.0, 0.0]
    bhi = [10.0, 0.785, 0.0110, 7.0, 1.022, 0.0065, 220.0, 35.0, 0.0, 5.0]

    Linv_sn = chol_inv(snd_d["C_pt"])
    fit_sn = optimize.least_squares(lambda p: Linv_sn @ (snd_d["sigma"] - vmd.sigma_nb(snd_d["E"], p)),
                                    p0, bounds=(blo, bhi), ftol=1e-12, xtol=1e-12)
    p_sn = fit_sn.x
    cov_p_sn = linalg.inv(fit_sn.jac.T @ fit_sn.jac)
    p_sn_up = optimize.least_squares(lambda p: Linv_sn @ ((snd_d["sigma"] + snd_d["syst"]) - vmd.sigma_nb(snd_d["E"], p)),
                                     p_sn, bounds=(blo, bhi), ftol=1e-10, xtol=1e-10).x
    p_sn_dn = optimize.least_squares(lambda p: Linv_sn @ ((snd_d["sigma"] - snd_d["syst"]) - vmd.sigma_nb(snd_d["E"], p)),
                                     p_sn, bounds=(blo, bhi), ftol=1e-10, xtol=1e-10).x

    Linv_bb = chol_inv(bb_110["C_pt"])
    fit_bb = optimize.least_squares(lambda p: Linv_bb @ (bb_110["sigma"] - vmd.bin_avg(bb_110["e_lo"], bb_110["e_hi"], p)),
                                    p_sn, bounds=(blo, bhi), ftol=1e-11, xtol=1e-11)
    p_bb = fit_bb.x

    # Prepare full BaBar list (low + high)
    bb_all = [{**r, "is_low": True, "low_idx": i} for i, r in enumerate(bb_110["rows_low"])] + \
             [{**r, "is_low": False, "low_idx": -1, "syst_corr": r["syst"]} for r in bb_110["rows_high"]]
    b2_all = b2_110["rows_all"]

    def eval_isr(ds, cs_full, cy_full, lo, hi, vp, vmd_p, is_babar=False, reweight=True):
        idx = [i for i, r in enumerate(ds) if r["e_lo"] >= lo - 1e-9 and r["e_hi"] <= hi + 1e-9]
        e_lo_a = np.array([ds[i]["e_lo"] for i in idx])
        e_hi_a = np.array([ds[i]["e_hi"] for i in idx])
        e_mid_a = 0.5 * (e_lo_a + e_hi_a)
        de_a = e_hi_a - e_lo_a
        sig_a = np.array([ds[i]["sigma"] for i in idx])
        w_mid = hvp_weight_per_nb_gev(e_mid_a, vp["interp_vp"](e_mid_a**2)) * de_a * 1e10
        if reweight:
            rw = np.ones(len(idx))
            for k, (a, b) in enumerate(zip(e_lo_a, e_hi_a)):
                if b <= 1.105:
                    num = integrate_vmd_hvp(vmd, vmd_p, vp, a, b)
                    den = w_mid[k] * float(vmd.bin_avg(np.array([a]), np.array([b]), vmd_p, n_gl=16)[0])
                    if abs(den) > 1e-12:
                        rw[k] = num / den
            w = w_mid * rw
        else:
            w = w_mid
        val = float(np.sum(w * sig_a))
        val_mid = float(np.sum(w_mid * sig_a))
        if not is_babar:
            st = float(np.sqrt(max(0.0, w @ cs_full[np.ix_(idx, idx)] @ w)))
            sy_hd = float(np.sqrt(max(0.0, w @ cy_full[np.ix_(idx, idx)] @ w)))
            m_lt = e_mid_a < 1.05
            sy_tbl = float(0.0215 * abs(np.sum(w[m_lt] * sig_a[m_lt])) + 0.0280 * abs(np.sum(w[~m_lt] * sig_a[~m_lt])))
            return {"val": val, "val_mid": val_mid, "stat": st, "syst_tbl": sy_tbl, "syst_hd": sy_hd,
                    "tot_tbl": float(np.hypot(st, sy_tbl)), "tot_hd": float(np.hypot(st, sy_hd))}
        else:
            lp = [k for k, i in enumerate(idx) if ds[i]["is_low"]]
            hp = [k for k, i in enumerate(idx) if not ds[i]["is_low"]]
            st_var = 0.0
            if lp:
                li = [ds[idx[k]]["low_idx"] for k in lp]
                st_var += float(w[lp] @ cs_full[np.ix_(li, li)] @ w[lp])
            if hp:
                st_var += float(np.sum((w[hp] * np.array([ds[idx[k]]["stat"] for k in hp]))**2))
            sy_lv, sy_lc = 0.0, 0.0
            if lp:
                li = [ds[idx[k]]["low_idx"] for k in lp]
                sy_lv = float(w[lp] @ cy_full[np.ix_(li, li)] @ w[lp])
                sy_lc = float(np.sum(w[lp] * np.array([ds[idx[k]]["syst_corr"] for k in lp])))
            sy_ht = float(np.sum(np.abs(w[hp] * np.array([ds[idx[k]]["syst_corr"] for k in hp])))) if hp else 0.0
            a_hi = float(np.sum(w[hp] * sig_a[hp])) if hp else 0.0
            cross = 2.0 * sy_lc * (0.013 * a_hi) if (lp and hp) else 0.0
            st, sy = float(np.sqrt(max(0.0, st_var))), float(np.sqrt(max(0.0, sy_lv + sy_ht**2 + cross)))
            return {"val": val, "val_mid": val_mid, "stat": st, "syst": sy, "tot": float(np.hypot(st, sy))}

    def eval_snd(lo, hi, vp):
        val = integrate_vmd_hvp(vmd, p_sn, vp, lo, hi)
        g = np.zeros(len(p_sn))
        for k in range(len(p_sn)):
            dp = max(1e-6, abs(p_sn[k]) * 1e-5)
            pp, pm = p_sn.copy(), p_sn.copy()
            pp[k] += dp; pm[k] -= dp
            g[k] = (integrate_vmd_hvp(vmd, pp, vp, lo, hi) - integrate_vmd_hvp(vmd, pm, vp, lo, hi)) / (2.0 * dp)
        st = float(np.sqrt(max(0.0, g @ cov_p_sn @ g)))
        sy = 0.5 * abs(integrate_vmd_hvp(vmd, p_sn_up, vp, lo, hi) - integrate_vmd_hvp(vmd, p_sn_dn, vp, lo, hi))
        return {"val": val, "stat": st, "syst": sy, "tot": float(np.hypot(st, sy))}

    # Model-independent SND 2026 ratio-corrected spline check (cross-check against VMD integration)
    def eval_snd_ratio_spline(lo, hi, vp, n_gl=16, fine_step=0.0005):
        E_s = snd_d["E"]
        s_vmd_pts = vmd.sigma_nb(E_s, p_sn)
        rat_pts = snd_d["sigma"] / np.maximum(s_vmd_pts, 1e-6)
        rat_sp = interpolate.PchipInterpolator(E_s, rat_pts, extrapolate=True)
        zones = [(0.42, 0.75, fine_step * 4.0), (0.75, 0.82, fine_step), (0.82, 1.00, fine_step * 4.0),
                 (1.00, 1.04, fine_step * 0.5), (1.04, 2.20, fine_step * 6.0)]
        parts = []
        for za, zb, st in zones:
            lz, hz = max(lo, za), min(hi, zb)
            if hz > lz + 1e-12:
                parts.append(np.linspace(lz, hz, max(2, int(np.ceil((hz - lz) / st))) + 1)[:-1])
        edges = np.concatenate(parts + [np.array([hi])])
        gx, wx = np.polynomial.legendre.leggauss(n_gl)
        a, b = edges[:-1], edges[1:]
        e_f = (0.5 * (b - a)[:, None] * gx[None, :] + 0.5 * (b + a)[:, None]).ravel()
        w_f = (0.5 * (b - a)[:, None] * wx[None, :]).ravel()
        sig_f = vmd.sigma_nb(e_f, p_sn) * rat_sp(np.clip(e_f, E_s[0], E_s[-1]))
        return float(np.sum(w_f * hvp_weight_per_nb_gev(e_f, vp["interp_vp"](e_f * e_f)) * sig_f) * 1e10)

    # Benchmarks
    bm = {
        "belle2_062_180_v27_mid": eval_isr(b2_all, b2_110["cov_stat_all"], b2_110["cov_syst_all"], 0.62, 1.80, vp27, p_sn, False, False),
        "belle2_062_180_v29_mid": eval_isr(b2_all, b2_110["cov_stat_all"], b2_110["cov_syst_all"], 0.62, 1.80, vp29, p_sn, False, False),
        "babar_062_110_v27_mid": eval_isr(bb_all, bb_110["cov_stat_114"], bb_110["cov_syst_full_114"], 0.62, 1.10, vp27, p_bb, True, False),
        "babar_062_110_v29_mid": eval_isr(bb_all, bb_110["cov_stat_114"], bb_110["cov_syst_full_114"], 0.62, 1.10, vp29, p_bb, True, False),
        "babar_110_200_v29_mid": eval_isr(bb_all, bb_110["cov_stat_114"], bb_110["cov_syst_full_114"], 1.10, 2.00, vp29, p_bb, True, False),
        "babar_180_200_v29_mid": eval_isr(bb_all, bb_110["cov_stat_114"], bb_110["cov_syst_full_114"], 1.80, 2.00, vp29, p_bb, True, False),
        "snd26_062_110_v29": eval_snd(0.62, 1.10, vp29),
        "snd26_062_110_v27": eval_snd(0.62, 1.10, vp27),
        "snd26_062_110_v29_ratio_spline": eval_snd_ratio_spline(0.62, 1.10, vp29),
        "snd26_062_110_v27_ratio_spline": eval_snd_ratio_spline(0.62, 1.10, vp27),
        "snd26_062_110_v29_vp_m03MeV": integrate_vmd_hvp(vmd, p_sn, {"interp_vp": lambda s: vp29["interp_vp"]((np.sqrt(s) - 0.0003)**2)}, 0.62, 1.10),
        "babar_062_110_v27_vp_p015MeV": float(np.sum(
            hvp_weight_per_nb_gev(bb_110["e_mid"], vp27["interp_vp"]((bb_110["e_mid"] + 0.00015)**2))
            * (bb_110["e_hi"] - bb_110["e_lo"]) * bb_110["sigma"] * 1e10
        )),
    }

    # 8 matched intervals
    intervals = [
        ("0.62-0.76", 0.62, 0.76), ("0.76-0.81 (omega)", 0.76, 0.81), ("0.81-1.00 (inter-res)", 0.81, 1.00),
        ("1.00-1.04 (phi)", 1.00, 1.04), ("1.04-1.10", 1.04, 1.10), ("0.62-1.10 (common 3-exp)", 0.62, 1.10),
        ("1.10-1.80 (high)", 1.10, 1.80), ("0.62-1.80 (full ISR)", 0.62, 1.80),
    ]
    audit = []
    for nm, lo, hi in intervals:
        r_bb = eval_isr(bb_all, bb_110["cov_stat_114"], bb_110["cov_syst_full_114"], lo, hi, vp29, p_bb, True, True)
        r_b2 = eval_isr(b2_all, b2_110["cov_stat_all"], b2_110["cov_syst_all"], lo, hi, vp29, p_sn, False, True)
        r_sn = eval_snd(lo, hi, vp29) if hi <= 1.10 + 1e-9 else None
        if r_sn is not None:
            fsr_v = r_sn["val"] - integrate_vmd_hvp(vmd, p_sn, vp29, lo, hi, fsr_func=fsr_func, remove_fsr=True)
            # Combine BaBar + SND 2026 accounting for correlated VP uncertainty (0.06% ~ 0.026e-10 on 0.62-1.10)
            vp_c = 0.0006 * r_sn["val"]
            C2 = np.array([[r_bb["tot"]**2, vp_c**2], [vp_c**2, r_sn["tot"]**2]])
            invC2 = linalg.inv(C2)
            w_comb = invC2 @ np.ones(2)
            w_comb = w_comb / np.sum(w_comb)
            v_comb = float(w_comb[0] * r_bb["val"] + w_comb[1] * r_sn["val"])
            e_comb = float(np.sqrt(w_comb @ C2 @ w_comb))
            comb = {"val": v_comb, "err": e_comb,
                    "diff_b2": r_b2["val"] - v_comb,
                    "z_b2_tbl": (r_b2["val"] - v_comb) / np.hypot(r_b2["tot_tbl"], e_comb),
                    "z_b2_hd": (r_b2["val"] - v_comb) / np.hypot(r_b2["tot_hd"], e_comb)}
        else:
            idx_s = [i for i, r in enumerate(bb_all) if r["e_lo"] >= lo - 1e-9 and r["e_hi"] <= hi + 1e-9]
            es = np.array([bb_all[i]["e_mid"] for i in idx_s])
            des = np.array([bb_all[i]["de"] for i in idx_s])
            sgs = np.array([bb_all[i]["sigma"] for i in idx_s])
            fsr_v = float(np.sum(hvp_weight_per_nb_gev(es, vp29["interp_vp"](es**2)) * des * sgs * (1.0 - 1.0 / fsr_func(es)) * 1e10))
            comb = None
        audit.append({
            "interval": nm, "lo": lo, "hi": hi, "babar": r_bb, "snd2026": r_sn, "belle2": r_b2,
            "babar_snd_comb": comb, "a_mu_fsr_hhk23": fsr_v,
            "diff_b2_bb": r_b2["val"] - r_bb["val"], "ratio_b2_bb": r_b2["val"] / r_bb["val"],
            "z_b2_bb_tbl": (r_b2["val"] - r_bb["val"]) / np.hypot(r_b2["tot_tbl"], r_bb["tot"]),
            "z_b2_bb_hd": (r_b2["val"] - r_bb["val"]) / np.hypot(r_b2["tot_hd"], r_bb["tot"]),
            "diff_b2_snd": (r_b2["val"] - r_sn["val"]) if r_sn else None,
            "ratio_b2_snd": (r_b2["val"] / r_sn["val"]) if r_sn else None,
            "z_b2_snd_tbl": ((r_b2["val"] - r_sn["val"]) / np.hypot(r_b2["tot_tbl"], r_sn["tot"])) if r_sn else None,
            "z_b2_snd_hd": ((r_b2["val"] - r_sn["val"]) / np.hypot(r_b2["tot_hd"], r_sn["tot"])) if r_sn else None,
        })

    # 14 fine resonance-shoulder zones
    zones = [
        ("0.620-0.700", 0.62, 0.70), ("0.700-0.760 (left tail)", 0.70, 0.76),
        ("0.760-0.780 (om left)", 0.76, 0.78), ("0.780-0.785 (om core)", 0.78, 0.785), ("0.785-0.810 (om right)", 0.785, 0.81),
        ("0.810-0.900", 0.81, 0.90), ("0.900-1.000", 0.90, 1.00),
        ("1.000-1.0175 (phi left)", 1.00, 1.0175), ("1.0175-1.0225 (phi core)", 1.0175, 1.0225), ("1.0225-1.040 (phi right)", 1.0225, 1.04),
        ("1.040-1.100", 1.04, 1.10), ("1.100-1.500 (om')", 1.10, 1.50), ("1.500-1.800 (om'')", 1.50, 1.80), ("1.800-2.000", 1.80, 2.00),
    ]
    shoulders = []
    for nm, lo, hi in zones:
        r_bb = eval_isr(bb_all, bb_110["cov_stat_114"], bb_110["cov_syst_full_114"], lo, hi, vp29, p_bb, True, False)
        r_b2 = eval_isr(b2_all, b2_110["cov_stat_all"], b2_110["cov_syst_all"], lo, hi, vp29, p_sn, False, False)
        r_sn = eval_snd(lo, hi, vp29) if hi <= 1.10 + 1e-9 else None
        shoulders.append({
            "zone": nm, "lo": lo, "hi": hi,
            "bb": r_bb["val"], "bb_err": r_bb["tot"],
            "b2": r_b2["val"], "b2_err": r_b2["tot_tbl"],
            "snd": r_sn["val"] if r_sn else None, "snd_err": r_sn["tot"] if r_sn else None,
            "ratio_b2_bb": r_b2["val"] / r_bb["val"],
            "ratio_b2_snd": (r_b2["val"] / r_sn["val"]) if r_sn else None,
            "ratio_bb_snd": (r_bb["val"] / r_sn["val"]) if r_sn else None,
        })

    # Quadrature & convention shifts
    qb_bb = bm["babar_062_110_v29_mid"]["val"] - audit[5]["babar"]["val"]
    qb_b2 = eval_isr(b2_all, b2_110["cov_stat_all"], b2_110["cov_syst_all"], 0.62, 1.10, vp29, p_sn, False, False)["val"] - audit[5]["belle2"]["val"]
    conv_budget = {
        "interval_180_200_babar": bm["babar_180_200_v29_mid"]["val"],
        "tail_lt_062_vmd": integrate_vmd_hvp(vmd, p_sn, vp29, 0.42, 0.62),
        "vp_v29_minus_v27_b2_062_180": bm["belle2_062_180_v29_mid"]["val"] - bm["belle2_062_180_v27_mid"]["val"],
        "vp_v29_minus_v27_bb_062_110": bm["babar_062_110_v29_mid"]["val"] - bm["babar_062_110_v27_mid"]["val"],
        "vp_v29_minus_v27_snd_062_110": bm["snd26_062_110_v29"]["val"] - bm["snd26_062_110_v27"]["val"],
        "quad_mid_minus_reweighted_bb_062_110": qb_bb,
        "quad_mid_minus_reweighted_b2_062_110": qb_b2,
        "fsr_hhk23_062_110": audit[5]["a_mu_fsr_hhk23"],
        "fsr_hhk23_062_180": audit[7]["a_mu_fsr_hhk23"],
    }
    return bm, audit, shoulders, conv_budget, p_sn, p_bb


def run_individual_fits(vmd, snd_d, bb_d, b2_d, vp29):
    p0 = np.array([6.648, 0.782703, 0.008598, 4.154, 1.019488, 0.004265, 156.8, 4.7, -95.3, 0.15])
    blo = [4.0, 0.780, 0.0065, 2.0, 1.017, 0.0025, 100.0, 0.0, -180.0, 0.0]
    bhi = [10.0, 0.785, 0.0110, 7.0, 1.022, 0.0065, 220.0, 35.0, 0.0, 5.0]
    pnames = ["B_om", "m_om", "G_om", "B_phi", "m_phi", "G_phi", "phi_phi", "B_rho3", "phi_rho", "B_omp"]
    out = {}

    def do_fit(name, pred_fn, y, C_pt, C_full, corr_vec, mode):
        if mode in ("pt", "additive"):
            Linv = chol_inv(C_pt if mode == "pt" else C_full)
            fit = optimize.least_squares(lambda p: Linv @ (y - pred_fn(p)), p0, bounds=(blo, bhi), ftol=1e-11, xtol=1e-11)
        else:
            rc = safe_rel(corr_vec, y)
            pc = p0.copy()
            for _ in range(8):
                v = rc * pred_fn(pc)
                Linv = chol_inv(C_pt + np.outer(v, v))
                fit = optimize.least_squares(lambda p: Linv @ (y - pred_fn(p)), pc, bounds=(blo, bhi), ftol=1e-11, xtol=1e-11)
                if np.max(np.abs(fit.x - pc)) < 1e-8:
                    pc = fit.x
                    break
                pc = fit.x
        chi2 = float(np.sum(fit.fun**2))
        dof = len(y) - len(fit.x)
        errs = np.sqrt(np.maximum(0.0, np.diag(linalg.pinv(fit.jac.T @ fit.jac))))
        out[name] = {
            "chi2": chi2, "dof": dof, "pval": float(stats.chi2.sf(chi2, dof)),
            "a_mu_062_110": integrate_vmd_hvp(vmd, fit.x, vp29, 0.62, 1.10),
            "params": {k: {"val": float(v), "err": float(e)} for k, v, e in zip(pnames, fit.x, errs)},
            "p_vec": fit.x.tolist(),
        }

    do_fit("SND26_Born_pt", lambda p: vmd.sigma_nb(snd_d["E"], p), snd_d["sigma"], snd_d["C_pt"], snd_d["C_full"], snd_d["corr_vec"], "pt")
    do_fit("SND26_GaussConv_t0", lambda p: vmd.gauss_conv(snd_d["E"], snd_d["sigma_E"], p, 11),
           snd_d["sigma_esp"], snd_d["C_pt"] * np.outer(snd_d["esp"], snd_d["esp"]),
           snd_d["C_full"] * np.outer(snd_d["esp"], snd_d["esp"]), snd_d["corr_vec"] * snd_d["esp"], "iter_t0")
    do_fit("BaBar_binavg_t0", lambda p: vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], p), bb_d["sigma"], bb_d["C_pt"], bb_d["C_full"], bb_d["corr_vec"], "iter_t0")
    do_fit("BaBar_binavg_add", lambda p: vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], p), bb_d["sigma"], bb_d["C_pt"], bb_d["C_full"], bb_d["corr_vec"], "additive")
    do_fit("BaBar_bincen_t0", lambda p: vmd.sigma_nb(bb_d["e_mid"], p), bb_d["sigma"], bb_d["C_pt"], bb_d["C_full"], bb_d["corr_vec"], "iter_t0")
    do_fit("BelleII_binavg_t0", lambda p: vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], p), b2_d["sigma"], b2_d["C_pt"], b2_d["C_full"], b2_d["corr_vec"], "iter_t0")
    do_fit("BelleII_binavg_add", lambda p: vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], p), b2_d["sigma"], b2_d["C_pt"], b2_d["C_full"], b2_d["corr_vec"], "additive")
    do_fit("BelleII_bincen_t0", lambda p: vmd.sigma_nb(b2_d["e_mid"], p), b2_d["sigma"], b2_d["C_pt"], b2_d["C_full"], b2_d["corr_vec"], "iter_t0")
    return out


def run_joint_hierarchy(vmd, snd_d, bb_d, b2_d, include_high=False, mode="logN",
                        b2_C_pt_ov=None, b2_C_full_ov=None, models_to_run=None):
    C_sn_pt, C_sn_full = snd_d["C_pt"], snd_d["C_full"]
    C_bb_pt, C_bb_full = bb_d["C_pt"], bb_d["C_full"]
    C_b2_pt = b2_d["C_pt"] if b2_C_pt_ov is None else b2_C_pt_ov
    C_b2_full = b2_d["C_full"] if b2_C_full_ov is None else b2_C_full_ov

    # BaBar additive high-energy correlated block (always retained when include_high=True)
    C_bb_pt_hi = C_bb_pt + np.outer(bb_d["ext_vec"], bb_d["ext_vec"]) if include_high else C_bb_pt
    L_sn_pt, L_bb_pt, L_b2_pt = chol_inv(C_sn_pt), chol_inv(C_bb_pt), chol_inv(C_b2_pt)
    L_bb_pt_hi = chol_inv(C_bb_pt_hi)
    L_sn_ad, L_bb_ad, L_b2_ad = chol_inv(C_sn_full), chol_inv(C_bb_full), chol_inv(C_b2_full)
    y_sn, y_bb, y_b2 = snd_d["sigma"], bb_d["sigma"], b2_d["sigma"]
    rel_sn = safe_rel(snd_d["corr_vec"], y_sn)
    rel_bb_glob = safe_rel(bb_d["corr_vec"], y_bb)
    rel_bb_hi = bb_d["rel_hi"]
    rel_b2_glob = b2_d["rel_glob"]
    rel_b2_hi = b2_d["rel_hi"]
    mask_b2_hi = (b2_d["e_mid"] >= 1.05).astype(np.float64)
    has_b2_hi = b2_d["has_hi_bins"]
    sig_b2_hi = b2_d["sigma_norm_hi"]

    if not include_high:
        p0_b = np.array([6.648, 0.782703, 0.008598, 4.154, 1.019488, 0.004265, 156.8, 4.7, -95.3, 0.15])
        blo_b = [4.0, 0.780, 0.0065, 2.0, 1.017, 0.0025, 100.0, 0.0, -180.0, 0.0]
        bhi_b = [10.0, 0.785, 0.0110, 7.0, 1.022, 0.0065, 220.0, 35.0, 0.0, 5.0]
    else:
        p0_b = np.array([6.648, 0.782703, 0.008598, 4.154, 1.019488, 0.004265, 156.8, 4.7, -95.3,
                         0.45, 0.55, 1.42, 0.35, 1.66, 0.25])
        blo_b = [4.0, 0.780, 0.0065, 2.0, 1.017, 0.0025, 100.0, 0.0, -180.0, 0.0, 0.0, 1.25, 0.10, 1.55, 0.08]
        bhi_b = [10.0, 0.785, 0.0110, 7.0, 1.022, 0.0065, 220.0, 35.0, 0.0, 5.0, 5.0, 1.55, 0.80, 1.80, 0.70]
    nb = len(p0_b)
    e_b2 = b2_d["e_mid"]
    # Clean 4-zone split on [0.62, 1.10] GeV (no 2-bin >=1.05 zone); 5-zone split on [0.62, 1.80] GeV
    if not include_high:
        z_masks = [e_b2 < 0.76, (e_b2 >= 0.76) & (e_b2 < 0.81),
                   (e_b2 >= 0.81) & (e_b2 < 1.00), e_b2 >= 1.00]
        z_names = ["R_B2_062_076", "R_B2_omega", "R_B2_inter", "R_B2_phi"]
        z_p0 = [1.15, 1.07, 1.04, 1.06]
        z_lo = [0.70, 0.85, 0.80, 0.85]
        z_hi = [1.60, 1.25, 1.30, 1.25]
    else:
        z_masks = [e_b2 < 0.76, (e_b2 >= 0.76) & (e_b2 < 0.81), (e_b2 >= 0.81) & (e_b2 < 1.00),
                   (e_b2 >= 1.00) & (e_b2 < 1.05), e_b2 >= 1.05]
        z_names = ["R_B2_062_076", "R_B2_omega", "R_B2_inter", "R_B2_phi", "R_B2_gt105"]
        z_p0 = [1.15, 1.07, 1.04, 1.06, 1.04]
        z_lo = [0.70, 0.85, 0.80, 0.85, 0.80]
        z_hi = [1.60, 1.25, 1.30, 1.25, 1.30]
    nz = len(z_names)
    n1, n2 = len(y_sn), len(y_bb)
    C_inv_hd = b2_d["C_inv_hd"]

    def solve(mname, nnames, np0, nlo, nhi, eval_fn):
        p0 = np.concatenate([p0_b, np0])
        blo, bhi = blo_b + nlo, bhi_b + nhi
        # Determine whether the independent Belle II >=1.05 GeV extra systematic block (1.7937%) is active
        # (absorbed into free R_B2_gt105 only for H1b/H3_plus on [0.62, 1.80])
        use_b2_hi_block = has_b2_hi and not (include_high and mname in ("H1b", "H3_plus"))

        if mode == "logN":
            # Build d'Agostini-free constrained log-normal nuisances matching exact covariance blocks:
            #   - H0: s_SND (0.90%), s_BaBar (1.30%), s_BelleII (2.15%)
            #   - include_high (all models): z_BB_hi ~ N(0,1) scaling BaBar >1.10 GeV by exp(z_BB_hi * rel_bb_hi)
            #   - use_b2_hi_block: s_B2_hi (1.7937%) scaling Belle II >=1.05 GeV
            extra_names, extra_p0, extra_lo, extra_hi = [], [], [], []
            if mname == "H0":
                extra_names += ["s_SND", "s_BaBar", "s_BelleII"]
                extra_p0 += [1.0, 1.0, 1.0]
                extra_lo += [0.8, 0.8, 0.8]
                extra_hi += [1.2, 1.2, 1.2]
            if include_high:
                extra_names.append("z_BB_hi")
                extra_p0.append(0.0)
                extra_lo.append(-6.0)
                extra_hi.append(6.0)
            if use_b2_hi_block:
                extra_names.append("s_B2_hi")
                extra_p0.append(1.0)
                extra_lo.append(0.7)
                extra_hi.append(1.3)

            n_free = len(p0)
            n_ext = len(extra_names)
            p0e = np.concatenate([p0, extra_p0]) if n_ext else p0
            bloe = blo + extra_lo
            bhie = bhi + extra_hi

            def unpack_and_pred(x):
                m1, m2, m3 = eval_fn(x[:nb], x[nb:n_free])
                priors = []
                ex_map = {nm: x[n_free + k] for k, nm in enumerate(extra_names)}
                if mname == "H0":
                    m1 = ex_map["s_SND"] * m1
                    m2 = ex_map["s_BaBar"] * m2
                    m3 = ex_map["s_BelleII"] * m3
                    priors.extend([np.log(ex_map["s_SND"]) / snd_d["sigma_norm"],
                                   np.log(ex_map["s_BaBar"]) / bb_d["sigma_norm"],
                                   np.log(ex_map["s_BelleII"]) / b2_d["sigma_norm"]])
                if include_high:
                    zb = ex_map["z_BB_hi"]
                    m2 = m2 * np.exp(zb * rel_bb_hi)
                    priors.append(zb)
                if use_b2_hi_block:
                    sb = ex_map["s_B2_hi"]
                    m3 = m3 * np.where(mask_b2_hi > 0.5, sb, 1.0)
                    priors.append(np.log(sb) / sig_b2_hi)
                return m1, m2, m3, np.array(priors, dtype=np.float64)

            def rf(x):
                m1, m2, m3, pr = unpack_and_pred(x)
                parts = [L_sn_pt @ (y_sn - m1), L_bb_pt @ (y_bb - m2), L_b2_pt @ (y_b2 - m3)]
                if len(pr) > 0:
                    parts.append(pr)
                return np.concatenate(parts)

            fit = optimize.least_squares(rf, p0e, bounds=(bloe, bhie), ftol=1e-10, xtol=1e-10)
            xo, chi2 = fit.x, float(np.sum(fit.fun**2))
            # Each constrained nuisance adds 1 parameter AND 1 prior term => net dof = N_data - n_free
            dof = (n1 + n2 + len(y_b2)) - n_free
            errs = np.sqrt(np.maximum(0.0, np.diag(linalg.pinv(fit.jac.T @ fit.jac))))
            nu = {k: {"val": float(v), "err": float(e)} for k, v, e in zip(nnames, xo[nb:n_free], errs[nb:n_free])}
            for k, nm in enumerate(extra_names):
                nu[nm] = {"val": float(xo[n_free + k]), "err": float(errs[n_free + k])}
            if include_high:
                zb_v = xo[n_free + extra_names.index("z_BB_hi")]
                zb_e = errs[n_free + extra_names.index("z_BB_hi")]
                s_ref = bb_d["sigma_hi_ref"]
                nu["s_BB_hi_med"] = {"val": float(np.exp(zb_v * s_ref)), "err": float(np.exp(zb_v * s_ref) * s_ref * zb_e)}
            n_pr = len(extra_names)
            m1f, m2f, m3f, prf = unpack_and_pred(xo)
            nu.update({
                "chi2_priors": float(np.sum(prf**2)) if n_pr > 0 else 0.0,
                "chi2_SND": float(np.sum(fit.fun[:n1]**2)),
                "chi2_BaBar": float(np.sum(fit.fun[n1:n1 + n2]**2)),
                "chi2_BelleII": float(np.sum(fit.fun[n1 + n2:n1 + n2 + len(y_b2)]**2)),
            })
            # Cross-check Belle II residual under official HEPData truncated inverse table_04.csv
            m3_bare = eval_fn(xo[:nb], xo[nb:n_free])[2]
            r_hd = y_b2 - m3_bare
            chi2_b2_hd_inv = float(r_hd @ C_inv_hd @ r_hd)

        elif mode == "additive":
            L1 = L_sn_ad
            L2 = L_bb_ad if mname == "H0" else L_bb_pt_hi
            if mname == "H0":
                L3 = L_b2_ad
            elif use_b2_hi_block:
                L3 = chol_inv(C_b2_pt + np.outer(rel_b2_hi * y_b2, rel_b2_hi * y_b2))
            else:
                L3 = L_b2_pt
            def rf(x):
                m1, m2, m3 = eval_fn(x[:nb], x[nb:])
                return np.concatenate([L1 @ (y_sn - m1), L2 @ (y_bb - m2), L3 @ (y_b2 - m3)])
            fit = optimize.least_squares(rf, p0, bounds=(blo, bhi), ftol=1e-10, xtol=1e-10)
            xo, chi2, dof = fit.x, float(np.sum(fit.fun**2)), (n1 + n2 + len(y_b2)) - len(p0)
            errs = np.sqrt(np.maximum(0.0, np.diag(linalg.pinv(fit.jac.T @ fit.jac))))
            nu = {k: {"val": float(v), "err": float(e)} for k, v, e in zip(nnames, xo[nb:], errs[nb:])}
            nu.update({"chi2_SND": float(np.sum(fit.fun[:n1]**2)),
                       "chi2_BaBar": float(np.sum(fit.fun[n1:n1 + n2]**2)),
                       "chi2_BelleII": float(np.sum(fit.fun[n1 + n2:]**2))})
            r_hd = y_b2 - eval_fn(xo[:nb], xo[nb:])[2]
            chi2_b2_hd_inv = float(r_hd @ C_inv_hd @ r_hd)

        else:  # iter_t0 with EXACT decoupled 2-block Belle II & BaBar high-E covariances matching logN
            xc = p0.copy()
            for _ in range(7):
                m10, m20, m30 = eval_fn(xc[:nb], xc[nb:])
                L1 = chol_inv(C_sn_pt + np.outer(rel_sn * m10, rel_sn * m10))
                C2_t0 = C_bb_pt.copy()
                if mname == "H0":
                    C2_t0 = C2_t0 + np.outer(rel_bb_glob * m20, rel_bb_glob * m20)
                if include_high:
                    C2_t0 = C2_t0 + np.outer(rel_bb_hi * m20, rel_bb_hi * m20)
                L2 = chol_inv(C2_t0)
                C3_t0 = C_b2_pt.copy()
                if mname == "H0":
                    C3_t0 = C3_t0 + np.outer(rel_b2_glob * m30, rel_b2_glob * m30)
                if use_b2_hi_block:
                    C3_t0 = C3_t0 + np.outer(rel_b2_hi * m30, rel_b2_hi * m30)
                L3 = chol_inv(C3_t0)
                fit = optimize.least_squares(lambda x: np.concatenate([L1 @ (y_sn - eval_fn(x[:nb], x[nb:])[0]),
                                                                       L2 @ (y_bb - eval_fn(x[:nb], x[nb:])[1]),
                                                                       L3 @ (y_b2 - eval_fn(x[:nb], x[nb:])[2])]),
                                             xc, bounds=(blo, bhi), ftol=1e-10, xtol=1e-10)
                if np.max(np.abs(fit.x - xc)) < 1e-7:
                    xc = fit.x
                    break
                xc = fit.x
            xo, chi2, dof = xc, float(np.sum(fit.fun**2)), (n1 + n2 + len(y_b2)) - len(p0)
            errs = np.sqrt(np.maximum(0.0, np.diag(linalg.pinv(fit.jac.T @ fit.jac))))
            nu = {k: {"val": float(v), "err": float(e)} for k, v, e in zip(nnames, xo[nb:], errs[nb:])}
            nu.update({"chi2_SND": float(np.sum(fit.fun[:n1]**2)),
                       "chi2_BaBar": float(np.sum(fit.fun[n1:n1 + n2]**2)),
                       "chi2_BelleII": float(np.sum(fit.fun[n1 + n2:]**2))})
            r_hd = y_b2 - eval_fn(xo[:nb], xo[nb:])[2]
            chi2_b2_hd_inv = float(r_hd @ C_inv_hd @ r_hd)

        return {"model": mname, "mode": mode, "chi2": chi2, "dof": dof, "chi2_dof": chi2 / dof,
                "pval": float(stats.chi2.sf(chi2, dof)), "chi2_b2_hd_inv": chi2_b2_hd_inv,
                "nuis": nu, "base_params": xo[:nb].tolist()}

    specs = {
        "H0": ([], [], [], [], lambda pb, pn: (
            vmd.sigma_nb(snd_d["E"], pb, include_high),
            vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high),
            vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high))),
        "H1a": (["R_BB", "R_B2"], [1.0, 1.07], [0.85, 0.85], [1.15, 1.25], lambda pb, pn: (
            vmd.sigma_nb(snd_d["E"], pb, include_high),
            vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0]),
            vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, scale=pn[1]))),
        "H1b": (["R_BB"] + z_names, [1.0] + z_p0,
                [0.85] + z_lo, [1.15] + z_hi,
                lambda pb, pn: (
                    vmd.sigma_nb(snd_d["E"], pb, include_high),
                    vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0]),
                    vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high) * sum(pn[1 + k] * m for k, m in enumerate(z_masks)))),
        "H2": (["R_BB", "R_B2", "dE_om_BB_MeV", "dE_phi_BB_MeV", "dE_om_B2_MeV", "dE_phi_B2_MeV"],
               [1.0, 1.07, 0.0, 0.0, 0.12, 0.05], [0.85, 0.85, -2.0, -2.0, -2.0, -2.0], [1.15, 1.25, 2.0, 2.0, 2.0, 2.0],
               lambda pb, pn: (
                   vmd.sigma_nb(snd_d["E"], pb, include_high),
                   vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0], dE_om=pn[2]*1e-3, dE_phi=pn[3]*1e-3),
                   vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, scale=pn[1], dE_om=pn[4]*1e-3, dE_phi=pn[5]*1e-3))),
        "H3": (["R_BB", "R_B2", "dE_om_BB_MeV", "dE_phi_BB_MeV", "dE_om_B2_MeV", "dE_phi_B2_MeV",
                "dG_om_BB_MeV", "dG_phi_BB_MeV", "dG_om_B2_MeV", "dG_phi_B2_MeV"],
               [1.0, 1.09, 0.0, 0.0, 0.13, 0.03, 0.0, 0.0, -0.25, -0.22],
               [0.85, 0.85, -2.0, -2.0, -2.0, -2.0, -1.5, -1.5, -2.0, -1.5],
               [1.15, 1.25, 2.0, 2.0, 2.0, 2.0, 1.5, 1.5, 1.5, 1.5],
               lambda pb, pn: (
                   vmd.sigma_nb(snd_d["E"], pb, include_high),
                   vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0], dE_om=pn[2]*1e-3, dE_phi=pn[3]*1e-3, dG_om=pn[6]*1e-3, dG_phi=pn[7]*1e-3),
                   vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, scale=pn[1], dE_om=pn[4]*1e-3, dE_phi=pn[5]*1e-3, dG_om=pn[8]*1e-3, dG_phi=pn[9]*1e-3))),
        "H3_area": (["R_BB", "R_B2", "dE_om_BB_MeV", "dE_phi_BB_MeV", "dE_om_B2_MeV", "dE_phi_B2_MeV",
                     "dG_om_BB_MeV", "dG_phi_BB_MeV", "dG_om_B2_MeV", "dG_phi_B2_MeV"],
                    [1.0, 1.07, 0.0, 0.0, 0.13, 0.03, 0.0, 0.0, -0.25, -0.22],
                    [0.85, 0.85, -2.0, -2.0, -2.0, -2.0, -1.5, -1.5, -2.0, -1.5],
                    [1.15, 1.25, 2.0, 2.0, 2.0, 2.0, 1.5, 1.5, 1.5, 1.5],
                    lambda pb, pn: (
                        vmd.sigma_nb(snd_d["E"], pb, include_high),
                        vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0], dE_om=pn[2]*1e-3, dE_phi=pn[3]*1e-3, dG_om=pn[6]*1e-3, dG_phi=pn[7]*1e-3, preserve_area=True),
                        vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, scale=pn[1], dE_om=pn[4]*1e-3, dE_phi=pn[5]*1e-3, dG_om=pn[8]*1e-3, dG_phi=pn[9]*1e-3, preserve_area=True))),
        "H3_res": (["R_BB", "R_B2", "dE_om_BB_MeV", "dE_phi_BB_MeV", "dE_om_B2_MeV", "dE_phi_B2_MeV", "d_sig2_B2_MeV2"],
                   [1.0, 1.07, 0.0, 0.0, 0.13, 0.08, -0.4],
                   [0.85, 0.85, -2.0, -2.0, -2.0, -2.0, -8.0], [1.15, 1.25, 2.0, 2.0, 2.0, 2.0, 8.0],
                   lambda pb, pn: (
                       vmd.sigma_nb(snd_d["E"], pb, include_high),
                       vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0], dE_om=pn[2]*1e-3, dE_phi=pn[3]*1e-3),
                       vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, scale=pn[1], dE_om=pn[4]*1e-3, dE_phi=pn[5]*1e-3, d_sig2=pn[6]*1e-6, weierstrass_order=1))),
        "H3_res_ord2": (["R_BB", "R_B2", "dE_om_BB_MeV", "dE_phi_BB_MeV", "dE_om_B2_MeV", "dE_phi_B2_MeV", "d_sig2_B2_MeV2"],
                        [1.0, 1.07, 0.0, 0.0, 0.13, 0.08, -0.4],
                        [0.85, 0.85, -2.0, -2.0, -2.0, -2.0, -8.0], [1.15, 1.25, 2.0, 2.0, 2.0, 2.0, 8.0],
                        lambda pb, pn: (
                            vmd.sigma_nb(snd_d["E"], pb, include_high),
                            vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0], dE_om=pn[2]*1e-3, dE_phi=pn[3]*1e-3),
                            vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, scale=pn[1], dE_om=pn[4]*1e-3, dE_phi=pn[5]*1e-3, d_sig2=pn[6]*1e-6, weierstrass_order=2))),
        "H3_plus": (["R_BB"] + z_names + ["dE_om_BB_MeV", "dE_phi_BB_MeV", "dE_om_B2_MeV", "dE_phi_B2_MeV",
                                          "dG_om_BB_MeV", "dG_phi_BB_MeV", "dG_om_B2_MeV", "dG_phi_B2_MeV"],
                    [1.0] + z_p0 + [0.0, 0.0, 0.13, 0.03, 0.0, 0.0, -0.25, -0.22],
                    [0.85] + z_lo + [-2.0, -2.0, -2.0, -2.0, -1.5, -1.5, -2.0, -1.5],
                    [1.15] + z_hi + [2.0, 2.0, 2.0, 2.0, 1.5, 1.5, 1.5, 1.5],
                    lambda pb, pn: (
                        vmd.sigma_nb(snd_d["E"], pb, include_high),
                        vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], pb, 16, include_high, scale=pn[0], dE_om=pn[1+nz]*1e-3, dE_phi=pn[2+nz]*1e-3, dG_om=pn[5+nz]*1e-3, dG_phi=pn[6+nz]*1e-3, preserve_area=True),
                        vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], pb, 16, include_high, dE_om=pn[3+nz]*1e-3, dE_phi=pn[4+nz]*1e-3, dG_om=pn[7+nz]*1e-3, dG_phi=pn[8+nz]*1e-3, preserve_area=True) * sum(pn[1 + k] * m for k, m in enumerate(z_masks)))),
    }
    keys = models_to_run if models_to_run is not None else list(specs.keys())
    return {k: solve(k, *specs[k]) for k in keys}


def run_cov_envelope(vmd, snd_d, bb_d, b2_d, vp29):
    n = len(b2_d["sigma"])
    sd = np.sqrt(np.diag(b2_d["C_stat"]))
    s_pt = np.diag(np.maximum(0.0, np.diag(b2_d["C_pt"] - b2_d["C_stat"])))
    C_nm = np.outer(b2_d["corr_vec"], b2_d["corr_vec"])

    def empirical_lags(C_st, e_lo, e_hi, e_mid):
        s = np.sqrt(np.diag(C_st))
        corr = C_st / np.outer(s, s)
        idx25 = np.where(np.isclose(e_hi - e_lo, 0.0025, atol=1e-5))[0]
        idx_set = set(idx25.tolist())
        return {lag: float(np.mean([corr[i, i + lag] for i in idx25 if (i + lag) in idx_set and abs(e_mid[i + lag] - e_mid[i] - lag * 0.0025) < 1e-4])) for lag in range(1, 8)}

    bb_lags = empirical_lags(bb_d["C_stat"], bb_d["e_lo"], bb_d["e_hi"], bb_d["e_mid"])
    b2_lags = empirical_lags(b2_d["C_stat"], b2_d["e_lo"], b2_d["e_hi"], b2_d["e_mid"])

    K_bb = np.eye(n)
    for i in range(n):
        for j in range(i + 1, min(n, i + 8)):
            if abs((b2_d["e_mid"][j] - b2_d["e_mid"][i]) - (j - i) * 0.0025) < 0.0005:
                K_bb[i, j] = K_bb[j, i] = bb_lags[j - i]
    ev, ec = np.linalg.eigh(K_bb)
    K_bb = (ec * np.maximum(ev, 0.05)) @ ec.T
    dn = np.sqrt(np.diag(K_bb))
    C_s_bbk = (K_bb / np.outer(dn, dn)) * np.outer(sd, sd)
    w_b2 = hvp_weight_per_nb_gev(b2_d["e_mid"], vp29["interp_vp"](b2_d["e_mid"]**2)) * (b2_d["e_hi"] - b2_d["e_lo"]) * 1e10

    cases = [
        ("Official_HEPData_full", b2_d["C_stat"], b2_d["C_pt"], b2_d["C_full"]),
        ("Diagonal_stat_TableI_syst", np.diag(sd**2), np.diag(sd**2) + s_pt, np.diag(sd**2) + s_pt + C_nm),
        ("BaBar_unfold_kernel", C_s_bbk, C_s_bbk + s_pt, C_s_bbk + s_pt + C_nm),
    ]
    ix = np.arange(n)
    for rho1 in [-0.30, -0.15, 0.0, 0.15, 0.30, 0.45, 0.60]:
        Cs = (rho1 ** np.abs(ix[:, None] - ix[None, :])) * np.outer(sd, sd)
        cases.append((f"Banded_AR1_rho={rho1:+.2f}", Cs, Cs + s_pt, Cs + s_pt + C_nm))

    rows = []
    for label, Cs, Cpt, Cfl in cases:
        jf = run_joint_hierarchy(vmd, snd_d, bb_d, b2_d, False, "logN", Cpt, Cfl, ["H1a", "H2", "H3_area"])
        rows.append({
            "case": label,
            "stat_amu_062_110": float(np.sqrt(max(0.0, w_b2 @ Cs @ w_b2))),
            "R_B2_H1a": jf["H1a"]["nuis"]["R_B2"],
            "dE_om_H2": jf["H2"]["nuis"]["dE_om_B2_MeV"],
            "dE_phi_H2": jf["H2"]["nuis"]["dE_phi_B2_MeV"],
            "R_B2_H3area": jf["H3_area"]["nuis"]["R_B2"],
            "dG_om_H3area": jf["H3_area"]["nuis"]["dG_om_B2_MeV"],
            "dG_phi_H3area": jf["H3_area"]["nuis"]["dG_phi_B2_MeV"],
            "dChi2_H1a_H3area": jf["H1a"]["chi2"] - jf["H3_area"]["chi2"],
        })
    return {"babar_lags": bb_lags, "belle2_lags": b2_lags, "cases": rows}


def run_toymc(vmd, bb_d, b2_d, vp29, p_true):
    rng = np.random.default_rng(20261226)
    mu_bb = vmd.bin_avg(bb_d["e_lo"], bb_d["e_hi"], p_true, 16)
    mu_b2 = vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], p_true, 16)
    w_bb = hvp_weight_per_nb_gev(bb_d["e_mid"], vp29["interp_vp"](bb_d["e_mid"]**2)) * (bb_d["e_hi"] - bb_d["e_lo"]) * 1e10
    w_b2 = hvp_weight_per_nb_gev(b2_d["e_mid"], vp29["interp_vp"](b2_d["e_mid"]**2)) * (b2_d["e_hi"] - b2_d["e_lo"]) * 1e10
    C_bb = 0.5 * (bb_d["C_full"] + bb_d["C_full"].T)
    C_b2 = 0.5 * (b2_d["C_full"] + b2_d["C_full"].T)
    L_bb = linalg.cholesky(C_bb + 1e-12 * np.eye(len(mu_bb)), lower=True)
    L_b2 = linalg.cholesky(C_b2 + 1e-12 * np.eye(len(mu_b2)), lower=True)

    th_true = np.array([1.07, 0.13, 0.05, -0.25, -0.23])
    def pred_th(th):
        return vmd.bin_avg(b2_d["e_lo"], b2_d["e_hi"], p_true, 16,
                           scale=th[0], dE_om=th[1]*1e-3, dE_phi=th[2]*1e-3,
                           dG_om=th[3]*1e-3, dG_phi=th[4]*1e-3, preserve_area=True)
    mu_inj = pred_th(th_true)
    J = np.zeros((len(mu_b2), len(th_true)))
    eps = np.array([1e-4, 1e-3, 1e-3, 1e-3, 1e-3])
    for k in range(len(th_true)):
        tp, tm = th_true.copy(), th_true.copy()
        tp[k] += eps[k]; tm[k] -= eps[k]
        J[:, k] = (pred_th(tp) - pred_th(tm)) / (2.0 * eps[k])
    Linv_pt = chol_inv(b2_d["C_pt"])
    L_pt = linalg.cholesky(0.5 * (b2_d["C_pt"] + b2_d["C_pt"].T), lower=True)
    Jw = Linv_pt @ J
    cov_an = linalg.inv(Jw.T @ Jw)
    P_hat = cov_an @ Jw.T

    a_bb_t, a_b2_t = float(w_bb @ mu_bb), float(w_b2 @ mu_b2)
    s_bb, s_b2 = float(np.sqrt(w_bb @ C_bb @ w_bb)), float(np.sqrt(w_b2 @ C_b2 @ w_b2))
    s_df = float(np.hypot(s_bb, s_b2))
    out = {"analytic": {"sig_bb": s_bb, "sig_b2": s_b2, "sig_diff": s_df,
                        "th_true": th_true.tolist(), "th_err": np.sqrt(np.diag(cov_an)).tolist()}}
    for N in (500, 2000):
        z1 = rng.standard_normal((len(mu_bb), N))
        z2 = rng.standard_normal((len(mu_b2), N))
        df_mc = (w_b2 @ (mu_b2[:, None] + L_b2 @ z2)) - (w_bb @ (mu_bb[:, None] + L_bb @ z1))
        zp = rng.standard_normal((len(mu_b2), N))
        th_gls = th_true[:, None] + P_hat @ zp
        chi2_mc = np.sum((zp - Jw @ (P_hat @ zp))**2, axis=0)
        dof = len(mu_b2) - len(th_true)
        nl_b, nl_s = None, None
        if N == 500:
            th_nl = np.zeros((100, len(th_true)))
            for t in range(100):
                yt = mu_inj + L_pt @ zp[:, t]
                ft = optimize.least_squares(lambda th: Linv_pt @ (yt - pred_th(th)), th_true,
                                            bounds=([0.85, -2.0, -2.0, -2.0, -2.0], [1.25, 2.0, 2.0, 2.0, 2.0]),
                                            ftol=1e-9, xtol=1e-9)
                th_nl[t] = ft.x
            nl_b = (np.mean(th_nl, axis=0) - th_true).tolist()
            nl_s = np.std(th_nl, axis=0, ddof=1).tolist()
        out[f"N={N}"] = {
            "diff_bias": float(np.mean(df_mc) - (a_b2_t - a_bb_t)),
            "diff_std": float(np.std(df_mc, ddof=1)),
            "diff_68pct_cov": float(np.mean(np.abs(df_mc - (a_b2_t - a_bb_t)) <= s_df)),
            "th_gls_bias": (np.mean(th_gls, axis=1) - th_true).tolist(),
            "th_gls_std": np.std(th_gls, axis=1, ddof=1).tolist(),
            "chi2_mean": float(np.mean(chi2_mc)), "chi2_dof": dof,
            "pval_lt_005": float(np.mean(stats.chi2.sf(chi2_mc, dof) < 0.05)),
            "nl_100_bias": nl_b, "nl_100_std": nl_s,
        }
    return out


# ===========================================================================
# 5. DIAGNOSTIC FIGURES
# ===========================================================================
def make_figures(vmd, snd_d, bb_110, b2_110, shoulders, indiv, joint_110, env):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Fine shoulder ratio profile (Belle II / BaBar, Belle II / SND 2026, BaBar / SND 2026)
    fig, ax = plt.subplots(figsize=(11, 4.8))
    x = np.arange(len(shoulders))
    labels = [s["zone"] for s in shoulders]
    r_b2_bb = [s["ratio_b2_bb"] for s in shoulders]
    e_b2_bb = [s["ratio_b2_bb"] * np.hypot(s["b2_err"] / s["b2"], s["bb_err"] / s["bb"]) for s in shoulders]
    ax.errorbar(x - 0.14, r_b2_bb, yerr=e_b2_bb, fmt="o", color="#c0392b", capsize=3, label="Belle II / BaBar")
    xs_sn = [i for i, s in enumerate(shoulders) if s["ratio_b2_snd"] is not None]
    r_b2_sn = [shoulders[i]["ratio_b2_snd"] for i in xs_sn]
    e_b2_sn = [shoulders[i]["ratio_b2_snd"] * np.hypot(shoulders[i]["b2_err"] / shoulders[i]["b2"], shoulders[i]["snd_err"] / shoulders[i]["snd"]) for i in xs_sn]
    r_bb_sn = [shoulders[i]["ratio_bb_snd"] for i in xs_sn]
    e_bb_sn = [shoulders[i]["ratio_bb_snd"] * np.hypot(shoulders[i]["bb_err"] / shoulders[i]["bb"], shoulders[i]["snd_err"] / shoulders[i]["snd"]) for i in xs_sn]
    ax.errorbar(np.array(xs_sn) + 0.0, r_b2_sn, yerr=e_b2_sn, fmt="s", color="#2980b9", capsize=3, label="Belle II / SND 2026")
    ax.errorbar(np.array(xs_sn) + 0.14, r_bb_sn, yerr=e_bb_sn, fmt="^", color="#27ae60", capsize=3, label="BaBar / SND 2026")
    ax.axhline(1.0, color="black", lw=1.0, ls="-")
    ax.axhspan(1.0 - 0.022, 1.0 + 0.022, color="gray", alpha=0.15, label="Belle II ±2.2% corr. syst.")
    ax.axhline(1.070, color="#c0392b", lw=1.0, ls="--", alpha=0.7, label="Global H1a scale (1.070)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=32, ha="right", fontsize=8.5)
    ax.set_ylabel("Sub-interval $a_\\mu^{3\\pi}$ Ratio")
    ax.set_ylim(0.85, 1.42)
    ax.set_title("Energy-Resolved Shoulder Asymmetry: Belle II vs BaBar (2021) and SND (2026)")
    ax.legend(ncol=3, fontsize=8.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_shoulder_ratios.png"), dpi=160)
    plt.close(fig)

    # Figure 2: omega and phi peak lineshapes + ratios to SND 2026 VMD
    p_sn = np.array(indiv["SND26_Born_pt"]["p_vec"])
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.0), gridspec_kw={"height_ratios": [2.2, 1.2]})
    for col, (title, lo, hi) in enumerate([("$\\omega(782)$ Region", 0.755, 0.810), ("$\\phi(1020)$ Region", 1.000, 1.038)]):
        e_grid = np.linspace(lo, hi, 400)
        s_grid = vmd.sigma_nb(e_grid, p_sn)
        ax_t, ax_b = axes[0, col], axes[1, col]
        ax_t.plot(e_grid, s_grid, "k-", lw=1.5, label="SND 2026 VMD fit")
        m_sn = (snd_d["E"] >= lo) & (snd_d["E"] <= hi)
        ax_t.errorbar(snd_d["E"][m_sn], snd_d["sigma"][m_sn], yerr=snd_d["stat"][m_sn], fmt="g.", ms=4, label="SND 2026")
        m_bb = (bb_110["e_mid"] >= lo) & (bb_110["e_mid"] <= hi)
        ax_t.errorbar(bb_110["e_mid"][m_bb], bb_110["sigma"][m_bb], yerr=np.sqrt(np.diag(bb_110["C_stat"]))[m_bb], fmt="b^", ms=4, alpha=0.8, label="BaBar 2021")
        m_b2 = (b2_110["e_mid"] >= lo) & (b2_110["e_mid"] <= hi)
        ax_t.errorbar(b2_110["e_mid"][m_b2], b2_110["sigma"][m_b2], yerr=np.sqrt(np.diag(b2_110["C_stat"]))[m_b2], fmt="ro", ms=4, alpha=0.85, label="Belle II 2024")
        ax_t.set_title(title)
        ax_t.set_ylabel("$\\sigma_{\\mathrm{dressed}}$ [nb]")
        ax_t.legend(fontsize=8.5)

        # Bottom panel: Ratio to bin-averaged SND 2026 VMD
        ref_bb = vmd.bin_avg(bb_110["e_lo"][m_bb], bb_110["e_hi"][m_bb], p_sn, 16)
        ref_b2 = vmd.bin_avg(b2_110["e_lo"][m_b2], b2_110["e_hi"][m_b2], p_sn, 16)
        ax_b.errorbar(bb_110["e_mid"][m_bb], bb_110["sigma"][m_bb] / ref_bb,
                      yerr=np.sqrt(np.diag(bb_110["C_stat"]))[m_bb] / ref_bb, fmt="b^", ms=4, alpha=0.75)
        ax_b.errorbar(b2_110["e_mid"][m_b2], b2_110["sigma"][m_b2] / ref_b2,
                      yerr=np.sqrt(np.diag(b2_110["C_stat"]))[m_b2] / ref_b2, fmt="ro", ms=4, alpha=0.85)
        # Overlay H3_area Belle II fitted lineshape ratio
        r3 = joint_110["logN"]["H3_area"]
        pb3, nu3 = np.array(r3["base_params"]), r3["nuis"]
        b2_h3 = vmd.bin_avg(b2_110["e_lo"][m_b2], b2_110["e_hi"][m_b2], pb3, 16,
                            scale=nu3["R_B2"]["val"], dE_om=nu3["dE_om_B2_MeV"]["val"]*1e-3, dE_phi=nu3["dE_phi_B2_MeV"]["val"]*1e-3,
                            dG_om=nu3["dG_om_B2_MeV"]["val"]*1e-3, dG_phi=nu3["dG_phi_B2_MeV"]["val"]*1e-3, preserve_area=True)
        ax_b.plot(b2_110["e_mid"][m_b2], b2_h3 / ref_b2, "r-", lw=1.4, label="Joint H3_area fit")
        ax_b.axhline(1.0, color="k", lw=0.9)
        ax_b.set_xlabel("$\\sqrt{s'}$ [GeV]")
        ax_b.set_ylabel("Data / SND VMD")
        ax_b.set_ylim(0.80, 1.35)
        ax_b.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_omega_phi_lineshapes.png"), dpi=160)
    plt.close(fig)

    # Figure 3: Belle II covariance sensitivity envelope (R_B2 and dG_om, dG_phi)
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), gridspec_kw={"wspace": 0.12})
    cases = env["cases"]
    y_pos = np.arange(len(cases))
    names = [c["case"].replace("_", " ") for c in cases]
    axes[0].errorbar([c["R_B2_H1a"]["val"] for c in cases], y_pos,
                     xerr=[c["R_B2_H1a"]["err"] for c in cases], fmt="o", color="#2c3e50", capsize=3)
    axes[0].axvline(cases[0]["R_B2_H1a"]["val"], color="#c0392b", ls="--", lw=1.0)
    axes[0].set_yticks(y_pos); axes[0].set_yticklabels(names, fontsize=8.5)
    axes[0].set_xlabel("$R_{\\mathrm{Belle\\,II}}$ (H1a global scale vs SND 2026)")
    axes[0].set_title("Normalization Scale Across Covariance Models", fontsize=10.5)

    axes[1].errorbar([c["dG_om_H3area"]["val"] for c in cases], y_pos - 0.14,
                     xerr=[c["dG_om_H3area"]["err"] for c in cases], fmt="s", color="#c0392b", capsize=3, label="$\\Delta\\Gamma_\\omega$ [MeV]")
    axes[1].errorbar([c["dG_phi_H3area"]["val"] for c in cases], y_pos + 0.14,
                     xerr=[c["dG_phi_H3area"]["err"] for c in cases], fmt="^", color="#2980b9", capsize=3, label="$\\Delta\\Gamma_\\phi$ [MeV]")
    axes[1].axvline(0.0, color="black", lw=1.0)
    axes[1].set_yticks(y_pos); axes[1].set_yticklabels([])
    axes[1].set_xlabel("Width Shift $\\Delta\\Gamma_V$ [MeV] (H3_area)")
    axes[1].set_title("Belle II $\\omega,\\phi$ Narrowing Across Covariance Models", fontsize=10.5)
    axes[1].legend(fontsize=8.5)
    fig.subplots_adjust(left=0.22, right=0.98, top=0.90, bottom=0.14, wspace=0.10)
    fig.savefig(os.path.join(FIG_DIR, "fig3_covariance_envelope.png"), dpi=160)
    plt.close(fig)


# ===========================================================================
# 6. MAIN DRIVER
# ===========================================================================
def main():
    t0 = time.time()
    print("===============================================================================")
    print("PC-004197: Unified 3-Experiment Audit & Nuisance Decomposition (Belle II / BaBar / SND 2026)")
    print("===============================================================================")

    # Convergence check for W_{rho pi}(s)
    conv_W = {}
    for E in [0.62, 0.78266, 0.90, 1.01946, 1.40, 1.80]:
        v32 = compute_W_rhopi_point(E, 32, 16)
        v64 = compute_W_rhopi_point(E, 64, 32)
        v128 = compute_W_rhopi_point(E, 128, 64)
        conv_W[f"{E:.5f}"] = {"(32,16)": v32, "(64,32)": v64, "(128,64)": v128,
                              "rel_32_64": abs(v32 - v64) / v128, "rel_64_128": abs(v64 - v128) / v128}
    W_sp = build_W_spline(64, 32)
    vmd = VMD3Pi(W_sp)

    vp29, vp27, vp20 = load_vp_npz("v29"), load_vp_npz("v27"), load_vp_npz("v20")
    fsr_func = load_hhk_fsr()
    snd_d, bb_110, b2_110 = load_datasets(1.10)
    _, bb_180, b2_180 = load_datasets(1.80)

    # 1 & 2. Benchmarks & Common-Interval Audit
    bm, audit, shoulders, conv_budget, p_sn, p_bb = run_benchmarks_and_common_audit(
        vmd, snd_d, bb_110, b2_110, vp29, vp27, vp20, fsr_func
    )
    print("\n[1] BENCHMARK REPRODUCTION (x 10^-10)")
    print(f"  Belle II (0.62-1.80) pub=48.91+/-0.23+/-1.07 | v2.7={bm['belle2_062_180_v27_mid']['val']:.4f}+/-{bm['belle2_062_180_v27_mid']['stat']:.4f}+/-{bm['belle2_062_180_v27_mid']['syst_tbl']:.4f} (HD syst {bm['belle2_062_180_v27_mid']['syst_hd']:.4f}) | v2.9={bm['belle2_062_180_v29_mid']['val']:.4f}")
    print(f"  BaBar    (0.62-1.10) pub=42.91+/-0.14+/-0.55 | v2.9={bm['babar_062_110_v29_mid']['val']:.4f}+/-{bm['babar_062_110_v29_mid']['stat']:.4f}+/-{bm['babar_062_110_v29_mid']['syst']:.4f} | v2.7(+0.15MeV VP)={bm['babar_062_110_v27_vp_p015MeV']:.4f}")
    print(f"  BaBar    (1.10-2.00) pub= 2.95+/-0.03+/-0.16 | v2.9={bm['babar_110_200_v29_mid']['val']:.4f}+/-{bm['babar_110_200_v29_mid']['stat']:.4f}+/-{bm['babar_110_200_v29_mid']['syst']:.4f}")
    print(f"  BaBar    (1.80-2.00) pub=0.116+/-0.005+/-0.013| v2.9={bm['babar_180_200_v29_mid']['val']:.4f}+/-{bm['babar_180_200_v29_mid']['stat']:.4f}+/-{bm['babar_180_200_v29_mid']['syst']:.4f}")
    print(f"  SND 2026 (0.62-1.10) pub=42.96+/-0.06+/-0.46 | v2.9={bm['snd26_062_110_v29']['val']:.4f}+/-{bm['snd26_062_110_v29']['stat']:.4f}+/-{bm['snd26_062_110_v29']['syst']:.4f} | ratio-spline v2.9={bm['snd26_062_110_v29_ratio_spline']:.4f} (v2.7={bm['snd26_062_110_v27_ratio_spline']:.4f}) | v2.9(-0.3MeV VP)={bm['snd26_062_110_v29_vp_m03MeV']:.4f}")

    # HVP & operator quadrature convergence
    a_c = integrate_vmd_hvp(vmd, p_sn, vp29, 0.62, 1.10, n_gl=8, fine_step=0.001)
    a_m = integrate_vmd_hvp(vmd, p_sn, vp29, 0.62, 1.10, n_gl=16, fine_step=0.0005)
    a_f = integrate_vmd_hvp(vmd, p_sn, vp29, 0.62, 1.10, n_gl=32, fine_step=0.00025)
    s_gl8, s_gl16, s_gl32 = [vmd.bin_avg(b2_110["e_lo"], b2_110["e_hi"], p_sn, n) for n in (8, 16, 32)]
    s_gh7, s_gh11, s_gh15 = [vmd.gauss_conv(snd_d["E"], snd_d["sigma_E"], p_sn, n) for n in (7, 11, 15)]
    conv_all = {
        "W_rhopi": conv_W,
        "hvp_062_110": {"coarse": a_c, "med": a_m, "fine": a_f, "diff_cm": abs(a_c - a_m), "diff_mf": abs(a_m - a_f)},
        "bin_avg_max_rel_8_16": float(np.max(np.abs(s_gl8 - s_gl16) / np.maximum(s_gl32, 1e-6))),
        "bin_avg_max_rel_16_32": float(np.max(np.abs(s_gl16 - s_gl32) / np.maximum(s_gl32, 1e-6))),
        "gauss_conv_max_rel_7_11": float(np.max(np.abs(s_gh7 - s_gh11) / np.maximum(s_gh15, 1e-6))),
        "gauss_conv_max_rel_11_15": float(np.max(np.abs(s_gh11 - s_gh15) / np.maximum(s_gh15, 1e-6))),
    }

    print("\n[2] COMMON-INTERVAL AUDIT (Ignatov v2.9, bare+FSR, bin-reweighted, x 10^-10)")
    for a in audit:
        cstr = f" | BB+SND={a['babar_snd_comb']['val']:.3f}+/-{a['babar_snd_comb']['err']:.3f} (B2 diff={a['babar_snd_comb']['diff_b2']:+.3f}, {a['babar_snd_comb']['z_b2_tbl']:+.2f}s)" if a["babar_snd_comb"] else ""
        print(f"  {a['interval']:25s}: BB={a['babar']['val']:6.3f}+/-{a['babar']['tot']:.3f} | B2={a['belle2']['val']:6.3f}+/-{a['belle2']['tot_tbl']:.3f} (HD {a['belle2']['tot_hd']:.3f}) | B2-BB={a['diff_b2_bb']:+.3f} ({a['z_b2_bb_tbl']:+.2f}s){cstr}")

    # 3. Individual fits
    indiv = run_individual_fits(vmd, snd_d, bb_110, b2_110, vp29)
    print("\n[3] INDIVIDUAL VMD FITS (0.62-1.10 GeV) — BIN-REWEIGHTING & d'AGOSTINI BIAS")
    for nm, r in indiv.items():
        pr = r["params"]
        print(f"  {nm:20s}: chi2/dof={r['chi2']:5.1f}/{r['dof']:<3d} | B_om={pr['B_om']['val']:.3f}+/-{pr['B_om']['err']:.3f} | "
              f"m_om={pr['m_om']['val']*1000:.3f} | G_om={pr['G_om']['val']*1000:.3f}+/-{pr['G_om']['err']*1000:.3f} | "
              f"G_phi={pr['G_phi']['val']*1000:.3f}+/-{pr['G_phi']['err']*1000:.3f} | a_mu={r['a_mu_062_110']:.3f}")

    # 4. Joint 3-exp hierarchy
    joint_110 = {md: run_joint_hierarchy(vmd, snd_d, bb_110, b2_110, False, md) for md in ["logN", "iter_t0", "additive"]}
    joint_180 = {md: run_joint_hierarchy(vmd, snd_d, bb_180, b2_180, True, md) for md in ["logN", "iter_t0", "additive"]}
    print("\n[4] JOINT 3-EXP NESTED HIERARCHY (logN, 0.62-1.10 GeV & 0.62-1.80 GeV)")
    for tag, jf_all in [("0.62-1.10", joint_110), ("0.62-1.80", joint_180)]:
        jf = jf_all["logN"]
        jt = jf_all["iter_t0"]
        print(f"  --- {tag} GeV (logN [iter_t0 chi2]) ---")
        for mn in ["H0", "H1a", "H1b", "H2", "H3", "H3_area", "H3_res", "H3_res_ord2", "H3_plus"]:
            r = jf[mn]
            rt = jt[mn]
            nu = r["nuis"]
            summary_keys = [k for k in ["R_BB", "R_B2", "R_B2_062_076", "R_B2_omega", "R_B2_inter", "R_B2_phi", "R_B2_gt105",
                                        "s_BB_hi_med", "s_B2_hi", "dE_om_B2_MeV", "dE_phi_B2_MeV", "dG_om_B2_MeV", "dG_phi_B2_MeV", "d_sig2_B2_MeV2"] if k in nu]
            s_nu = ", ".join(f"{k}={nu[k]['val']:+.4f}+/-{nu[k]['err']:.4f}" for k in summary_keys[:6])
            print(f"    {mn:11s}: chi2/dof={r['chi2']:6.2f}/{r['dof']:3d} [t0={rt['chi2']:6.2f}] (hd_inv={r['chi2_b2_hd_inv']:5.1f}), p={r['pval']:.2e} | {s_nu}")
            if len(summary_keys) > 6:
                print("                 " + ", ".join(f"{k}={nu[k]['val']:+.4f}+/-{nu[k]['err']:.4f}" for k in summary_keys[6:]))

    # 5. Covariance sensitivity envelope & Toy-MC closure
    env = run_cov_envelope(vmd, snd_d, bb_110, b2_110, vp29)
    toymc = run_toymc(vmd, bb_110, b2_110, vp29, p_sn)
    print("\n[5] BELLE II COVARIANCE SENSITIVITY ENVELOPE (0.62-1.10 GeV, logN H1a/H2/H3_area)")
    for c in env["cases"]:
        print(f"  {c['case']:27s}: stat_amu={c['stat_amu_062_110']:.4f} | R_B2={c['R_B2_H1a']['val']:.4f}+/-{c['R_B2_H1a']['err']:.4f} | "
              f"dG_om={c['dG_om_H3area']['val']:+.3f}+/-{c['dG_om_H3area']['err']:.3f} | dG_phi={c['dG_phi_H3area']['val']:+.3f}+/-{c['dG_phi_H3area']['err']:.3f} | dChi2={c['dChi2_H1a_H3area']:.2f}")

    print("\n[6] TOY-MC CLOSURE (N=500 vs N=2000)")
    for k in ["N=500", "N=2000"]:
        c = toymc[k]
        print(f"  {k:6s}: diff_bias={c['diff_bias']:+.5f}, diff_std={c['diff_std']:.4f} (ana {toymc['analytic']['sig_diff']:.4f}), "
              f"68%_cov={c['diff_68pct_cov']:.3f}, chi2={c['chi2_mean']:.2f}/{c['chi2_dof']}, p<0.05={c['pval_lt_005']:.3f}")

    # 7. Figures
    make_figures(vmd, snd_d, bb_110, b2_110, shoulders, indiv, joint_110, env)

    # Save complete summary JSON
    summary = {
        "convergence": conv_all,
        "benchmarks": bm,
        "common_interval_audit": audit,
        "shoulder_profile": shoulders,
        "convention_budget": conv_budget,
        "individual_fits_062_110": indiv,
        "joint_fits_062_110": joint_110,
        "joint_fits_062_180": joint_180,
        "covariance_envelope": env,
        "toymc_closure": toymc,
        "elapsed_sec": time.time() - t0,
    }
    out_json = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.2f}s. Wrote {out_json} and 3 figures in {FIG_DIR}/.")


if __name__ == "__main__":
    main()
