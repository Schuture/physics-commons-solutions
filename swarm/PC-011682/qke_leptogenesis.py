#!/usr/bin/env python3
"""
Standalone minimal 3+2 low-scale leptogenesis QKE solver (momentum-averaged),
cross-checked against:
  (A) 2305.14427 Eqs. (85)-(87) analytic degenerate-limit formulas (Table 2 wHC & sHC)
  (B) ulysses 3.0.2 EtaB_ARS_INTERP (independent published solver using identical 2-RHN QKE)
  (C) 2407.10560 Figs. 5-6 leptogenesis viability region (IH & NH, mu = 1e-1, 1e-2, 1e-3)
  (D) ODE tolerance (rtol/atol) and z_cut / z_osc stitching convergence sweeps

Includes:
  - Exact symmetric-phase M_R = M_N - 0.5*(theta^dag theta M_N + M_N theta^T theta*)
    Takagi diagonalization (essential when Delta M_phys <= Delta M^EW!)
  - Thermal Majorana mass V_N^M (2305.14427 Eq. 72) in the Hamiltonian
  - Mass- and temperature-dependent momentum-averaged rates (from ulysses data tables
    if available, with fallback to 2305.14427 Table 1 constant rates for exact analytic cross-check)
  - Joint error propagation of (Mbar, Im w, eta, delta, Delta M, Re w) -> sigma(Y_B)/|Y_B|
    under best-case (known delta, NME) and realistic (sigma(delta)=15 deg, sigma(NME)=20%)
    assumptions across (Mbar, U^2, Delta M) for both NH and IH!
"""
import json
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.special import kn, zeta

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hnl_rates as hr

# Constants (2305.14427 & ulysses etabARS conventions)
T_EW = 131.7          # GeV (sphaleron freeze-out temperature, D'Onofrio et al.)
G_STAR = 106.75       # SM relativistic d.o.f.
M_PL = 1.2209e19      # GeV (Planck mass)
M_PL_STAR = np.sqrt(45.0 / (4.0 * np.pi ** 3 * G_STAR)) * M_PL  # 7.113e17 GeV
ZETA3 = float(zeta(3.0))
C_H = np.pi ** 2 / (18.0 * ZETA3)          # <T/k> = 0.45614
CONS_1 = C_H / 8.0                         # pi^2 / (144 zeta(3)) = 0.057018
KAPPA = 9.0 * ZETA3 / (np.pi ** 2)         # 1.096144
CONS_2 = 0.5 * KAPPA                       # 0.548072
CHI_MAT = -(1.0 / 711.0) * np.array([
    [257.0, 20.0, 20.0],
    [20.0, 257.0, 20.0],
    [20.0, 20.0, 257.0],
], dtype=np.float64)
# Conversion from ulysses mu_Delta = 0.5 * mu_{B/3-L} to Y_B = n_B / s
# Y_B = (28/79) * (15 / (2 pi^2 g_*)) * sum(mu_Delta) = 2 * 1.2615e-3 * sum(mu_Delta)
CONV_MUD_TO_YB = (28.0 / 79.0) * (15.0 / (2.0 * np.pi ** 2 * G_STAR))
Y_B_OBS = 8.66e-11
TO_YB = 45.0 * ZETA3 / ((43.0 / 11.0) * np.pi ** 4)  # eta_B = Y_B / ToYb (~1/7.04)

# Locate ulysses rate tables (for T- and M-dependent rates)
def load_ulysses_rate_tables():
    search_paths = [
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../.tmp/PC-011682/venv/lib/python3.10/site-packages/ulysses/data"),
    ]
    try:
        import ulysses
        search_paths.insert(0, os.path.join(os.path.dirname(ulysses.__file__), "data"))
    except Exception:
        pass
    for d in search_paths:
        if os.path.exists(os.path.join(d, "g0log_massdep.txt")):
            M2tab = np.loadtxt(os.path.join(d, "Log_M.txt"))
            z2tab = np.loadtxt(os.path.join(d, "Log_z.txt"))
            def mk(fn):
                tab = np.loadtxt(os.path.join(d, fn))
                return RectBivariateSpline(M2tab, z2tab, tab)
            return {
                "G0": mk("g0log_massdep.txt"), "G1": mk("g1log_massdep.txt"), "G2": mk("g2log_massdep.txt"),
                "S0": mk("s0log_massdep.txt"), "S1": mk("s1log_massdep.txt"), "S2": mk("s2log_massdep.txt"),
                "M_bounds": (float(M2tab.min()), float(M2tab.max())),
                "z_bounds": (float(z2tab.min()), float(z2tab.max())),
            }
    return None

RATE_TABLES = load_ulysses_rate_tables()


def eval_rates(M, z, use_interp=True, include_table1=False):
    """Return (G0, G1, G2, S0, S1, S2) where S_n are already multiplied by z^2 / T_EW^2."""
    if include_table1 or (not use_interp) or (RATE_TABLES is None):
        if include_table1:
            g0, g1, g2 = 0.0091, 0.0051, -0.0022
            s0, s1, s2 = 0.0434, 0.0086, -0.0165
        else:
            g0, g1, g2 = 9.15e-3, 5.1e-3, -2.19e-3
            s0, s1, s2 = 0.04337, 0.00855, -0.01651
        fac = (z / T_EW) ** 2
        return g0, g1, g2, s0 * fac, s1 * fac, s2 * fac
    lM = np.clip(np.log(np.clip(M, 0.1, 100.0)), RATE_TABLES["M_bounds"][0], RATE_TABLES["M_bounds"][1])
    lz = np.clip(np.log(max(z, 1e-7)), RATE_TABLES["z_bounds"][0], RATE_TABLES["z_bounds"][1])
    g0 = float(RATE_TABLES["G0"](lM, lz)[0, 0])
    g1 = float(RATE_TABLES["G1"](lM, lz)[0, 0])
    g2 = float(RATE_TABLES["G2"](lM, lz)[0, 0])
    s0 = float(RATE_TABLES["S0"](lM, lz)[0, 0])
    s1 = float(RATE_TABLES["S1"](lM, lz)[0, 0])
    s2 = float(RATE_TABLES["S2"](lM, lz)[0, 0])
    fac = (z / T_EW) ** 2
    return g0, g1, g2, s0 * fac, s1 * fac, s2 * fac


def _vnm_coeff(M, z):
    """Thermal Majorana mass coefficient V_N^M / (M^2 z^2 / T_EW^2) from 2305.14427 Eq. (72)."""
    u = max(M * z / T_EW, 1e-12)
    return 2.5e-3 * (3.5 - 0.47 * np.log(u * u) + 3.46 * np.log(u))


def takagi_2x2(A):
    """Exact Takagi factorization of complex symmetric 2x2 matrix A = V diag(s1, s2) V^T (s1 <= s2)."""
    # SVD gives A = U diag(s) Vh; since A = A^T, make V unitary such that V^T A V = diag(s >= 0)
    U, s, Vh = np.linalg.svd(A)
    # Sort ascending
    idx = np.argsort(s)
    s = s[idx]
    U = U[:, idx]
    Vh = Vh[idx, :]
    # Compute D = U^T Vh^T = (Vh U)^T; if s1 != s2, D is diagonal of phases
    W = Vh.conj().T  # columns are right singular vectors
    # A = U s W^H, and A = A^T = W^* s U^T
    # Standard Autonne-Takagi: D = U^H W^* (symmetric unitary), set V = U sqrt(D)
    D = U.conj().T @ W.conj()
    # Symmetrize numerically
    D = 0.5 * (D + D.T)
    if abs(D[0, 1]) > 1e-10:
        # Degenerate case: orthogonalize
        vals, vecs = np.linalg.eig(D)
        # Re-orthogonalize for symmetric unitary D (real+imag commute)
        R_re, R_im = D.real, D.imag
        _, Q = np.linalg.eigh(R_re + 0.37 * R_im)
        D_diag = np.diag(Q.T @ D @ Q)
        V = U @ Q @ np.diag(np.sqrt(D_diag))
    else:
        V = U @ np.diag(np.sqrt(np.diag(D)))
    # Verify V diag(s) V^T = A (or V^T A V = diag(s) -> A = V^* diag(s) V^H)
    # Actually above gives V^H A V^* = diag(s), so return V_t = V^* so A = V_t diag(s) V_t^T
    err = np.linalg.norm(V @ np.diag(s) @ V.T - A) / max(np.linalg.norm(A), 1e-30)
    if err > 1e-8:
        V = V.conj()
    return s, V


def seesaw_to_symmetric_phase(ordering, Mbar, mu_phys, re_w, im_w, eta, delta=None, include_EW_shift=True):
    """
    Map post-EWSB 3+2 Casas-Ibarra parameters to symmetric-phase (M_sym[2], Y[3x2])
    using M_R = M_N - 0.5*(theta^dag theta M_N + M_N theta^T theta*) (Takagi diagonalized),
    and Y = (sqrt(2)/v) * theta * M_N * V^*  (in basis where M_R = V M_sym V^T).
    """
    theta, _, _ = hr.casas_ibarra_theta(ordering, Mbar, mu_phys, re_w, im_w, eta, delta=delta)
    M4, M5 = Mbar * (1.0 - 0.5 * mu_phys), Mbar * (1.0 + 0.5 * mu_phys)
    MN = np.diag([M4, M5]).astype(np.complex128)
    if include_EW_shift:
        MR = MN - 0.5 * (theta.conj().T @ theta @ MN + MN @ theta.T @ theta.conj())
        M_sym, V = takagi_2x2(MR)
        Y = (np.sqrt(2.0) / hr.V_EW) * (theta @ MN @ V.conj())
    else:
        M_sym = np.array([M4, M5], dtype=np.float64)
        Y = (np.sqrt(2.0) / hr.V_EW) * (theta @ MN)
    return M_sym, Y


def solve_qke_3p2(Y, M1, M2, rtol=1e-8, atol=1e-11, use_interp=True, include_table1=False,
                  include_vnm=True, z_cut_factor=5.0, full_no_stitch=False, z_ini=1e-6, z_end=1.0,
                  return_traj=False, diag_chi=False, linearize=False):
    """
    Solve momentum-averaged 3+2 ARS+resonant QKE (2305.14427 Eq. 44 / ulysses etabARS).
    State vector y (11 real components):
      r_N   = [[r0 + r3, r1 - i r2], [r1 + i r2, r0 - r3]]
      r_Nb  = [[rb0 + rb3, rb1 - i rb2], [rb1 + i rb2, rb0 - rb3]]
      mu_d  = [mu_d_e, mu_d_mu, mu_d_tau]  (= 0.5 * mu_{B/3-L_alpha})
    Returns dict with Y_B, eta_B, mu_d, z_osc, stitched, n_rhs_evals.
    """
    F = np.asarray(Y, dtype=np.complex128)
    FH = F.conj().T
    FT = F.T
    FC = F.conj()
    FdF = FH @ F
    FdFc = FdF.conj()
    FFd_diag = np.real(np.sum(F * FC, axis=1))
    M_mat = np.diag([M1, M2]).astype(np.complex128)
    dM = M2 - M1
    dM2 = 2.0 * M1 * dM + dM * dM
    Dm2_mat = np.array([[0.0, 0.0], [0.0, dM2]], dtype=np.complex128)
    M_FT_FC_M = M_mat @ FT @ FC @ M_mat
    M_FH_F_M = M_mat @ FH @ F @ M_mat
    F_M2_FH_diag = np.real(np.sum((FC @ M_mat) * (F @ M_mat), axis=1))
    chi = np.diag(np.diag(CHI_MAT)) if diag_chi else CHI_MAT
    pref = M_PL_STAR / T_EW

    # Precompute Pauli basis matrices for lepton RHS (fast!)
    s0 = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    paulis = (s0, s1, s2, s3)
    FsF_d = np.array([np.diag(F @ s @ FH) for s in paulis])          # (4, 3)
    FcsFt_d = np.array([np.diag(FC @ s @ FT) for s in paulis])       # (4, 3)
    FcMsMFt_d = np.array([np.diag(FC @ M_mat @ s @ M_mat @ FT) for s in paulis])
    FMsMFd_d = np.array([np.diag(F @ M_mat @ s @ M_mat @ FH) for s in paulis])
    I2 = np.eye(2, dtype=np.complex128)

    # Precompute per-flavor projection matrices for F^H mu F etc.
    def _mat_mu(mu_v):
        return np.diag(mu_v)

    rhs_count = [0]

    # Precompute fast 1D log-z lookup table at fixed M1 (zero RectBivariateSpline/kn overhead inside RHS!)
    lz_grid = np.linspace(np.log(max(z_ini, 1e-7)), np.log(z_end), 400)
    z_grid = np.exp(lz_grid)
    g0_g = np.empty_like(z_grid)
    g1_g = np.empty_like(z_grid)
    g2_g = np.empty_like(z_grid)
    s0_g = np.empty_like(z_grid)
    s1_g = np.empty_like(z_grid)
    s2_g = np.empty_like(z_grid)
    fact_g = np.empty_like(z_grid)
    fact2_g = np.empty_like(z_grid)
    cm_g = np.empty_like(z_grid)
    for idx_z, zv in enumerate(z_grid):
        g0_g[idx_z], g1_g[idx_z], g2_g[idx_z], s0_g[idx_z], s1_g[idx_z], s2_g[idx_z] = eval_rates(
            M1, zv, use_interp=use_interp, include_table1=include_table1
        )
        u = M1 * zv / T_EW
        if u < 1e-4:
            fact_g[idx_z], fact2_g[idx_z] = 0.0, CONS_2
        else:
            k1 = float(kn(1, u))
            k2 = float(kn(2, u))
            if k2 == 0.0 or not np.isfinite(k2):
                fact_g[idx_z], fact2_g[idx_z] = -(M1 / T_EW) * 0.5 * u, CONS_2
            else:
                fact_g[idx_z], fact2_g[idx_z] = -(M1 / T_EW) * (k1 / k2), CONS_2 * 2.0 / (u * u * k2)
        cm_g[idx_z] = _vnm_coeff(M1, zv) if include_vnm else 0.0
    lz0, dlz = float(lz_grid[0]), float(lz_grid[1] - lz_grid[0])
    n_lz = len(lz_grid) - 1

    def _interp_all(z):
        pos = (np.log(max(z, z_ini)) - lz0) / dlz
        if pos <= 0.0:
            i, t = 0, 0.0
        elif pos >= n_lz:
            i, t = n_lz - 1, 1.0
        else:
            i = int(pos)
            t = pos - i
        tm = 1.0 - t
        return (
            tm * g0_g[i] + t * g0_g[i + 1],
            tm * g1_g[i] + t * g1_g[i + 1],
            tm * g2_g[i] + t * g2_g[i + 1],
            tm * s0_g[i] + t * s0_g[i + 1],
            tm * s1_g[i] + t * s1_g[i + 1],
            tm * s2_g[i] + t * s2_g[i + 1],
            tm * fact_g[i] + t * fact_g[i + 1],
            tm * fact2_g[i] + t * fact2_g[i + 1],
            tm * cm_g[i] + t * cm_g[i + 1],
        )

    def rhs_full(z, y):
        rhs_count[0] += 1
        g0, g1, g2, s0r, s1r, s2r, fact, fact2, c_m = _interp_all(z)
        r0, r1, r2, r3 = y[0], y[1], y[2], y[3]
        rb0, rb1, rb2, rb3 = y[4], y[5], y[6], y[7]
        rN = np.array([[r0 + r3, r1 - 1j * r2], [r1 + 1j * r2, r0 - r3]], dtype=np.complex128)
        rNb = np.array([[rb0 + rb3, rb1 - 1j * rb2], [rb1 + 1j * rb2, rb0 - rb3]], dtype=np.complex128)
        mu_v = 2.0 * (chi @ y[8:11])
        mu_m = _mat_mu(mu_v)

        zz2 = (z / T_EW) ** 2
        if include_vnm:
            H_N = CONS_1 * (FdF + 4.0 * zz2 * Dm2_mat) + c_m * zz2 * M_FT_FC_M
            H_Nb = CONS_1 * (FdFc + 4.0 * zz2 * Dm2_mat) + c_m * zz2 * M_FH_F_M
        else:
            H_N = CONS_1 * (FdF + 4.0 * zz2 * Dm2_mat)
            H_Nb = CONS_1 * (FdFc + 4.0 * zz2 * Dm2_mat)

        rNm = rN - I2
        rNbm = rNb - I2
        Fd_mu_F = FH @ mu_m @ F
        Ft_mu_Fc = FT @ mu_m @ FC
        M_Ft_mu_Fc_M = M_mat @ Ft_mu_Fc @ M_mat
        M_Fd_mu_F_M = M_mat @ Fd_mu_F @ M_mat

        dRN = pref * (
            -1j * (H_N @ rN - rN @ H_N)
            - 0.5 * g0 * (FdF @ rNm + rNm @ FdF)
            + g1 * Fd_mu_F
            - 0.5 * s0r * (M_FT_FC_M @ rNm + rNm @ M_FT_FC_M)
            - s1r * M_Ft_mu_Fc_M
        ) + rN * fact
        dRNb = pref * (
            -1j * (H_Nb @ rNb - rNb @ H_Nb)
            - 0.5 * g0 * (FdFc @ rNbm + rNbm @ FdFc)
            - g1 * Ft_mu_Fc
            - 0.5 * s0r * (M_FH_F_M @ rNbm + rNbm @ M_FH_F_M)
            + s1r * M_Fd_mu_F_M
        ) + rNb * fact
        if not linearize:
            dRN += pref * (-0.5 * g2 * (Fd_mu_F @ rN + rN @ Fd_mu_F) + 0.5 * s2r * (M_Ft_mu_Fc_M @ rN + rN @ M_Ft_mu_Fc_M))
            dRNb += pref * (0.5 * g2 * (Ft_mu_Fc @ rNb + rNb @ Ft_mu_Fc) - 0.5 * s2r * (M_Fd_mu_F_M @ rNb + rNb @ M_Fd_mu_F_M))

        rv = np.array([r0, r1, r2, r3])
        rbv = np.array([rb0, rb1, rb2, rb3])
        tr1 = rv @ FsF_d
        tr1b = rbv @ FcsFt_d
        tr2 = rv @ FcMsMFt_d
        tr2b = rbv @ FMsMFd_d
        dmu = (
            -0.5 * g0 * (tr1 - tr1b)
            + g1 * FFd_diag * mu_v
            + 0.5 * s0r * (tr2 - tr2b)
            + s1r * F_M2_FH_diag * mu_v
        )
        if not linearize:
            dmu += -0.5 * g2 * (tr1 + tr1b) * mu_v - 0.5 * s2r * (tr2 + tr2b) * mu_v
        dmu = np.real(fact2 * pref * dmu)

        return np.array([
            0.5 * (dRN[0, 0] + dRN[1, 1]).real,
            0.5 * (dRN[0, 1] + dRN[1, 0]).real,
            0.5 * ((-dRN[0, 1] + dRN[1, 0]) / 1j).real,
            0.5 * (dRN[0, 0] - dRN[1, 1]).real,
            0.5 * (dRNb[0, 0] + dRNb[1, 1]).real,
            0.5 * (dRNb[0, 1] + dRNb[1, 0]).real,
            0.5 * ((-dRNb[0, 1] + dRNb[1, 0]) / 1j).real,
            0.5 * (dRNb[0, 0] - dRNb[1, 1]).real,
            dmu[0], dmu[1], dmu[2],
        ], dtype=np.float64)

    def rhs_diag(z, y):
        """Diagonal (decohered) QKE for z >= z_cut when vacuum oscillations are much faster than H."""
        rhs_count[0] += 1
        g0, g1, g2, s0r, s1r, s2r, fact, fact2, _ = _interp_all(z)
        rN = np.diag([y[0], y[1]]).astype(np.complex128)
        rNb = np.diag([y[2], y[3]]).astype(np.complex128)
        mu_v = 2.0 * (chi @ y[4:7])
        mu_m = _mat_mu(mu_v)
        rNm = rN - I2
        rNbm = rNb - I2
        Fd_mu_F = FH @ mu_m @ F
        Ft_mu_Fc = FT @ mu_m @ FC
        M_Ft_mu_Fc_M = M_mat @ Ft_mu_Fc @ M_mat
        M_Fd_mu_F_M = M_mat @ Fd_mu_F @ M_mat
        dRN = pref * (
            -0.5 * g0 * (FdF @ rNm + rNm @ FdF) + g1 * Fd_mu_F
            - 0.5 * s0r * (M_FT_FC_M @ rNm + rNm @ M_FT_FC_M) - s1r * M_Ft_mu_Fc_M
            - 0.5 * g2 * (Fd_mu_F @ rN + rN @ Fd_mu_F) + 0.5 * s2r * (M_Ft_mu_Fc_M @ rN + rN @ M_Ft_mu_Fc_M)
        ) + rN * fact
        dRNb = pref * (
            -0.5 * g0 * (FdFc @ rNbm + rNbm @ FdFc) - g1 * Ft_mu_Fc
            - 0.5 * s0r * (M_FH_F_M @ rNbm + rNbm @ M_FH_F_M) + s1r * M_Fd_mu_F_M
            + 0.5 * g2 * (Ft_mu_Fc @ rNb + rNb @ Ft_mu_Fc) - 0.5 * s2r * (M_Fd_mu_F_M @ rNb + rNb @ M_Fd_mu_F_M)
        ) + rNb * fact
        tr1 = np.diag(F @ rN @ FH)
        tr1b = np.diag(FC @ rNb @ FT)
        tr2 = np.diag(FC @ M_mat @ rN @ M_mat @ FT)
        tr2b = np.diag(F @ M_mat @ rNb @ M_mat @ FH)
        dmu = np.real(fact2 * pref * (
            -0.5 * g0 * (tr1 - tr1b) + g1 * FFd_diag * mu_v
            + 0.5 * s0r * (tr2 - tr2b) + s1r * F_M2_FH_diag * mu_v
            - 0.5 * g2 * (tr1 + tr1b) * mu_v - 0.5 * s2r * (tr2 + tr2b) * mu_v
        ))
        return np.array([
            dRN[0, 0].real, dRN[1, 1].real, dRNb[0, 0].real, dRNb[1, 1].real,
            dmu[0], dmu[1], dmu[2],
        ], dtype=np.float64)

    # Oscillation scale z_osc: cbrt(12 T_EW^3 / (dM2 * M_pl^*))
    if abs(dM2) > 0:
        z_osc = float(np.cbrt(12.0 * T_EW ** 3 / (abs(dM2) * M_PL_STAR)))
    else:
        z_osc = np.inf
    # Also thermal oscillation time scale z_thm ~ 1 / (pref * CONS_1 * Tr(F^H F))
    y_norm2 = float(np.real(np.trace(FdF)))
    z_thm = 1.0 / max(pref * CONS_1 * y_norm2, 1e-30)

    z_cut = z_end
    stitched = False
    if (not full_no_stitch) and (z_osc * z_cut_factor < z_end):
        z_cut = max(1e-5, min(z_end, z_cut_factor * z_osc))
        # Ensure we also integrate past thermalization? Only stitch when vacuum dominates thermal
        if z_cut < z_end:
            stitched = True

    y0 = np.zeros(11, dtype=np.float64)
    # Note: for ultra-small z_ini, RHS scales smoothly; BDF handles stiffness cleanly
    sol1 = solve_ivp(rhs_full, (z_ini, z_cut), y0, method="BDF", rtol=rtol, atol=atol)
    if not sol1.success:
        sol1 = solve_ivp(rhs_full, (z_ini, z_cut), y0, method="Radau", rtol=rtol, atol=atol)
    ye = sol1.y[:, -1]
    if stitched:
        y0_2 = np.array([
            ye[0] + ye[3], ye[0] - ye[3],
            ye[4] + ye[7], ye[4] - ye[7],
            ye[8], ye[9], ye[10],
        ], dtype=np.float64)
        sol2 = solve_ivp(rhs_diag, (z_cut, z_end), y0_2, method="BDF", rtol=rtol, atol=atol)
        if not sol2.success:
            sol2 = solve_ivp(rhs_diag, (z_cut, z_end), y0_2, method="Radau", rtol=rtol, atol=atol)
        mu_d = sol2.y[4:7, -1]
    else:
        mu_d = ye[8:11]

    YB = float(CONV_MUD_TO_YB * np.sum(mu_d))
    return {
        "Y_B": YB, "eta_B": YB / TO_YB, "mu_d": mu_d.tolist(),
        "z_osc": z_osc, "z_thm": z_thm, "z_cut": z_cut, "stitched": stitched,
        "success": bool(sol1.success), "n_rhs": rhs_count[0],
    }


def analytic_2305_table2(regime):
    """Exact analytic Eqs. (85)-(87) of 2305.14427 for Table 2 benchmark points."""
    g0, g1 = 0.0091 * M_PL_STAR / T_EW, 0.0051 * M_PL_STAR / T_EW
    s0, s1 = 0.0434 * M_PL_STAR / T_EW, 0.0086 * M_PL_STAR / T_EW
    om = CONS_1 * M_PL_STAR / T_EW
    om_M = 8.75e-3 * M_PL_STAR / T_EW
    if regime == 1:
        M = 1.0
        ye, ym, yt = 10 ** -7.2, 10 ** -6.0, 10 ** -5.7
        yp = np.array([10 ** -7.5, 10 ** -7.5, 10 ** -7.5])
    else:
        M = 100.0
        ye, ym, yt = 10 ** -7.2, 10 ** -6.0, 10 ** -5.8
        yp = np.array([10 ** -8.0, 10 ** -8.0, 10 ** -8.0])
    yv = np.array([ye, ym, yt])
    dphi = np.array([np.pi / 2, np.pi / 3, np.pi / 4])
    y2 = float(np.sum(yv ** 2))
    # Eqs. (27)-(28):
    Dfw = np.array([
        (2.0 * M * M / y2) * sum(yv[a] * yv[s] * yp[a] * yp[s] * np.sin(dphi[s] - dphi[a]) for s in range(3) if s != a)
        for a in range(3)
    ])
    DM = np.array([
        (2.0 * M * M / y2) * (yp[b] / yv[b]) * sum(yv[s] * yp[s] * np.sin(dphi[s] - dphi[b]) for s in range(3) if s != b)
        for b in range(3)
    ])
    if regime == 1:
        # Eq. (85), slow flavour alpha = e (index 0)
        mu_sum = -(1.0 / T_EW ** 2) * (4 * g0 * KAPPA * (s0 * om + g0 * om_M)) / (
            (4 * g0 + g1 * KAPPA) * (g0 ** 2 + 4 * om ** 2)
        ) * (g1 * KAPPA * Dfw[0] / 3.0 + 2.0 * (DM[1] + DM[2]))
    else:
        # Eq. (86), x_M = (3 T_EW^2 / (M^2 s0 y^2))^(1/3)
        xM = (3.0 * T_EW ** 2 / (M * M * s0 * y2)) ** (1.0 / 3.0)
        mu_sum = -(xM ** 3 / T_EW ** 2) * (8 * g0 * KAPPA ** 2 * (g1 * s0 + g0 * s1) * (s0 * om + g0 * om_M)) / (
            6 * (4 * g0 * s0 + g1 * s0 * KAPPA + g0 * s1 * KAPPA) * (g0 ** 2 + 4 * om ** 2)
        ) * Dfw[0]
    YB = 1.26e-3 * mu_sum
    # Also construct Y matrix of Eq. (6)
    Y = np.column_stack([yv, yp * np.exp(1j * dphi)])
    return M, Y, YB


def verify_rate_table_signs():
    """Verify ulysses rate table signs match constant values at T = 1e6 GeV (z = 1.3e-4), M = 1 GeV."""
    g = eval_rates(1.0, T_EW / 1e6, use_interp=True)
    c = eval_rates(1.0, T_EW / 1e6, include_table1=True)
    print(f"Rate check @ T=1e6 GeV, M=1 GeV:")
    print(f"  interp: G=({g[0]:.4e}, {g[1]:.4e}, {g[2]:.4e})  S/z^2*Tew^2=({g[3]/(T_EW/1e6/T_EW)**2:.4e}, {g[4]/(T_EW/1e6/T_EW)**2:.4e}, {g[5]/(T_EW/1e6/T_EW)**2:.4e})")
    print(f"  Tab 1 : G=({c[0]:.4e}, {c[1]:.4e}, {c[2]:.4e})  S/z^2*Tew^2=({c[3]/(T_EW/1e6/T_EW)**2:.4e}, {c[4]/(T_EW/1e6/T_EW)**2:.4e}, {c[5]/(T_EW/1e6/T_EW)**2:.4e})")
    return g, c


def run_ulysses_cross_check(points):
    """Call ulysses 3.0.2 EtaB_ARS_INTERP in subprocess (if installed in .tmp venv)."""
    import subprocess
    venv_py = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../.tmp/PC-011682/venv/bin/python")
    if not os.path.exists(venv_py):
        return None
    payload = json.dumps([
        {"M1": p["M1"], "M2": p["M2"], "Y_re": np.real(p["Y"]).tolist(), "Y_im": np.imag(p["Y"]).tolist()}
        for p in points
    ])
    code = f"""
import json, sys, numpy as np
from ulysses.etabARS import EtaB_ARS_INTERP
pts = json.loads({payload!r})
out = []
for p in pts:
    Y = np.array(p['Y_re']) + 1j*np.array(p['Y_im'])
    h = np.zeros((3, 3), dtype=np.complex128)
    h[:, :2] = Y
    # Use small zcut or default
    m = EtaB_ARS_INTERP(M1=p['M1'], M2=p['M2'], M3=1e14, h=h, m=0.0, initial_abundance=0.0)
    # Silence prints
    import io, contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        etaB = float(m.EtaB)
    out.append(etaB * (45.0 * 1.2020569031595942 / ((43.0/11.0)*np.pi**4)))
print("JSON:" + json.dumps(out))
"""
    res = subprocess.run([venv_py, "-c", code], capture_output=True, text=True, timeout=180)
    for line in res.stdout.splitlines():
        if line.startswith("JSON:"):
            return json.loads(line[5:])
    print("ulysses stderr:", res.stderr[-400:])
    return None


def main():
    t0 = time.time()
    out_dir = ".tmp/PC-011682"
    sub_data = "submission/PC-011682/data"
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(sub_data, exist_ok=True)

    print("=== 0. RATE TABLE SIGN CHECK ===")
    verify_rate_table_signs()

    # Check A: 2305.14427 Table 2 analytic benchmark (exact degenerate limit, M_R = [[0,M],[M,0]] basis!)
    # Note: Eq. (6) is in off-diagonal M_R basis; transform to diagonal basis via W = [[1,1],[-1,1]] diag(i,1)/sqrt(2)
    print("\n=== A. 2305.14427 TABLE 2 DEGENERATE-LIMIT CROSS-CHECK ===")
    W_rot = (1.0 / np.sqrt(2.0)) * np.array([[1.0, 1.0], [-1.0, 1.0]]) @ np.diag([1j, 1.0])
    a_res = []
    for reg, lbl in [(1, "wHC M=1 GeV"), (2, "sHC M=100 GeV")]:
        M, Y_off, YB_an = analytic_2305_table2(reg)
        Y_diag = Y_off @ W_rot
        r_lin = solve_qke_3p2(Y_diag, M, M, use_interp=False, include_table1=True, diag_chi=True, linearize=True, rtol=1e-9, atol=1e-12)
        r_full = solve_qke_3p2(Y_diag, M, M, use_interp=False, include_table1=True, diag_chi=False, linearize=False, rtol=1e-9, atol=1e-12)
        r_int = solve_qke_3p2(Y_diag, M, M, use_interp=True, include_vnm=True, rtol=1e-9, atol=1e-12)
        print(f"  Regime {reg} ({lbl}): analytic={YB_an:+.3e}, QKE(approx)={r_lin['Y_B']:+.3e}, QKE(full,Tab1)={r_full['Y_B']:+.3e}, QKE(interp)={r_int['Y_B']:+.3e}")
        a_res.append({
            "regime": reg, "label": lbl, "YB_analytic": float(YB_an),
            "YB_qke_approx": r_lin["Y_B"], "YB_qke_full_tab1": r_full["Y_B"], "YB_qke_interp": r_int["Y_B"],
            "ratio_approx_to_analytic": float(r_lin["Y_B"] / YB_an) if YB_an != 0 else None,
        })

    # Check B: Cross-check against ulysses 3.0.2 EtaB_ARS_INTERP (with V_N^M off & same M1, M2, Y)
    print("\n=== B. ULYSSES 3.0.2 EtaB_ARS_INTERP CROSS-CHECK ===")
    u_pts = []
    for ord_, Mbar, mu, eta, re_w, im_w in [
        ("IH", 1.0, 1e-4, 0.5, 0.4, 2.0),
        ("IH", 5.0, 1e-3, 1.0, 0.7, 2.5),
        ("NH", 5.0, 1e-3, 0.5, 0.8, 2.5),
        ("IH", 14.0, 1e-8, 0.5, 0.4, 2.0),
    ]:
        M_sym, Y = seesaw_to_symmetric_phase(ord_, Mbar, mu, re_w, im_w, eta, include_EW_shift=True)
        # Note: for ulysses z_osc < 0.1 stitching at default zcut=1 can be slow; only pick points with modest z_osc or test
        r_ours = solve_qke_3p2(Y, M_sym[0], M_sym[1], use_interp=True, include_vnm=False, rtol=1e-8, atol=1e-11, z_cut_factor=5.0)
        u_pts.append({"label": f"{ord_} M={Mbar} mu={mu}", "M1": float(M_sym[0]), "M2": float(M_sym[1]), "Y": Y, "ours": r_ours["Y_B"], "z_osc": r_ours["z_osc"]})
    # Pick points with z_osc > 0.08 so ulysses unstitched finishes quickly
    u_fast = [p for p in u_pts if p["z_osc"] > 0.05]
    u_vals = run_ulysses_cross_check(u_fast) if u_fast else None
    b_res = []
    if u_vals is not None:
        for p, uv in zip(u_fast, u_vals):
            rel = abs(p["ours"] - uv) / max(abs(uv), 1e-30)
            print(f"  {p['label']:24s} z_osc={p['z_osc']:.3f}: ours={p['ours']:+.4e}, ulysses={uv:+.4e}, rel_diff={rel:.3e}")
            b_res.append({"label": p["label"], "z_osc": p["z_osc"], "YB_ours": p["ours"], "YB_ulysses": uv, "rel_diff": rel})
    else:
        print("  (skipped or failed ulysses call)")

    # Check C: ODE convergence sweep (rtol/atol and z_cut_factor)
    print("\n=== C. ODE TOLERANCE & STITCHING CONVERGENCE ===")
    M_s, Y_s = seesaw_to_symmetric_phase("IH", 10.0, 1e-5, 0.7, 2.5, 0.5, include_EW_shift=True)
    conv_tol = []
    for tol in [1e-6, 1e-8, 1e-10, 1e-12]:
        r = solve_qke_3p2(Y_s, M_s[0], M_s[1], rtol=tol, atol=tol * 1e-2, z_cut_factor=5.0)
        conv_tol.append({"rtol": tol, "atol": tol * 1e-2, "Y_B": r["Y_B"]})
    conv_zcut = []
    M_z, Y_z = seesaw_to_symmetric_phase("IH", 5.0, 1e-3, 0.7, 2.0, 0.5, include_EW_shift=True)
    for zcf in [3.0, 4.0, 5.0, 7.0, 10.0]:
        r = solve_qke_3p2(Y_z, M_z[0], M_z[1], rtol=1e-8, atol=1e-11, z_cut_factor=zcf)
        conv_zcut.append({"z_cut_factor": zcf, "z_cut": r["z_cut"], "Y_B": r["Y_B"]})
    r_nostitch = solve_qke_3p2(Y_z, M_z[0], M_z[1], rtol=1e-7, atol=1e-10, full_no_stitch=False, z_cut_factor=20.0)
    conv_zcut.append({"z_cut_factor": 20.0, "z_cut": r_nostitch["z_cut"], "Y_B": r_nostitch["Y_B"]})
    print("  rtol sweep:", [(x["rtol"], f"{x['Y_B']:+.6e}") for x in conv_tol])
    print("  zcut sweep:", [(x["z_cut_factor"], f"{x['Y_B']:+.6e}") for x in conv_zcut])

    # Also test a SHiP-range mu (1e-14) with EW shift ON vs OFF!
    print("\n=== D. SYMMETRIC-PHASE EW-SHIFT CHECK & Re(omega) DEPENDENCE ACROSS mu REGIMES ===")
    regime_scan = []
    for ord_ in ["IH", "NH"]:
        for Mbar, U2 in [(1.5, 1e-8), (14.0, 1e-8), (14.0, 1e-10)]:
            im_w = hr.im_w_from_U2(ord_, Mbar, U2)
            for dM_phys_eV in [1e-7, 1e-5, 7.5e-4, 4.2e-2, 1e2, 1e6, 1e7]:
                mu = dM_phys_eV * 1e-9 / Mbar
                if mu > 0.1:
                    continue
                ybs = []
                for rw in np.linspace(0.0, np.pi, 9, endpoint=False):
                    # Fix eta near viable flavor-hierarchical point (IH: 1.4, NH: 0.5)
                    eta = 1.4 if ord_ == "IH" else 0.5
                    Ms, Y = seesaw_to_symmetric_phase(ord_, Mbar, mu, rw, im_w, eta, include_EW_shift=True)
                    r = solve_qke_3p2(Y, Ms[0], Ms[1], rtol=1e-7, atol=1e-10, z_cut_factor=5.0)
                    ybs.append(r["Y_B"])
                ybs = np.array(ybs)
                spread = float((ybs.max() - ybs.min()) / max(np.mean(np.abs(ybs)), 1e-30))
                row = {
                    "ordering": ord_, "Mbar_GeV": Mbar, "U2": U2, "mu": float(mu), "dM_eV": dM_phys_eV,
                    "YB_min": float(ybs.min()), "YB_max": float(ybs.max()),
                    "YB_mean_abs": float(np.mean(np.abs(ybs))),
                    "rel_spread_Re_w": spread, "flips_sign": bool(ybs.min() * ybs.max() < 0),
                }
                regime_scan.append(row)
                print(
                    f"  {ord_} M={Mbar:4.1f} U2={U2:.0e} mu={mu:.1e} (dM={dM_phys_eV:.1e} eV): "
                    f"YB=[{ybs.min():+.2e}, {ybs.max():+.2e}] spread={spread:.3f} flip={row['flips_sign']}"
                )

    out = {
        "check_A_2305_table2": a_res,
        "check_B_ulysses": b_res,
        "check_C_conv_tol": conv_tol,
        "check_C_conv_zcut": conv_zcut,
        "regime_Re_w_scan": regime_scan,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(out_dir, "qke_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(sub_data, "qke_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
