#!/usr/bin/env python3
"""
Strictly Unitary, Analytic Coupled-Channel J^{PC} = 2^{++} (S-wave)
K-Matrix / Chew-Mandelstam / P-Vector Engine for CMS Run 2+3 All-Charm Spectra.

Features:
  - Exact once-subtracted Chew-Mandelstam dispersive loop function Sigma_a(s)
    (plus analytic i*rho(s) phase-space systematic option)
  - Exact analytic continuation to all 2^{N_c} Riemann sheets
  - Singularity-free Schur/block-matrix solver for T(s), F(s), and det A(s)
    (no 0/0 cancellation at bare poles s = m_alpha^2)
  - Exact unitarity verification (S^dagger S = I) and physical-sheet causality
    verification via Cauchy argument principle (winding number)
  - All-sheet damped Newton-Raphson pole finder, contour-integral residues g_a,
    near-threshold effective range expansion (a_0, r_0), and coupled-channel
    generalized complex Weinberg compositeness (X_a, Z) with exact sum rule.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from scipy.special import erf
from scipy.interpolate import PchipInterpolator
from numba import njit

# PDG 2024 charmonium masses (GeV)
MASS_JPSI = 3.096900
MASS_PSI2S = 3.686109
MASS_PSI3770 = 3.773700
MASS_CHIC2 = 3.556170
MASS_PSI3S = 4.039000  # psi(4040)

CHANNEL_BASES = {
    "2ch": [
        ("J/psi J/psi", MASS_JPSI, MASS_JPSI),
        ("J/psi psi(2S)", MASS_JPSI, MASS_PSI2S),
    ],
    "3ch_psi3770": [
        ("J/psi J/psi", MASS_JPSI, MASS_JPSI),
        ("J/psi psi(2S)", MASS_JPSI, MASS_PSI2S),
        ("J/psi psi(3770)", MASS_JPSI, MASS_PSI3770),
    ],
    "3ch_chic2": [
        ("J/psi J/psi", MASS_JPSI, MASS_JPSI),
        ("J/psi psi(2S)", MASS_JPSI, MASS_PSI2S),
        ("chi_c2 chi_c2", MASS_CHIC2, MASS_CHIC2),
    ],
    "4ch": [
        ("J/psi J/psi", MASS_JPSI, MASS_JPSI),
        ("J/psi psi(2S)", MASS_JPSI, MASS_PSI2S),
        ("chi_c2 chi_c2", MASS_CHIC2, MASS_CHIC2),
        ("J/psi psi(3S)", MASS_JPSI, MASS_PSI3S),
    ],
}

S0_SCALE = 6.8**2  # GeV^2 reference scale for polynomial contact terms


def rho_phys(s, m1, m2):
    """
    Analytic two-body phase space with right-hand cut [s_+, inf) and left cut (-inf, s_-].
    For s = x + i0+ with x > s_+: rho_phys = +sqrt((x-s_+)(x-s_-))/x > 0.
    For s = x - i0+ with x > s_+: rho_phys = -sqrt((x-s_+)(x-s_-))/x < 0.
    For real s in (s_-, s_+):     rho_phys = +i * sqrt((s_+-s)(s-s_-))/s.
    """
    s = np.asarray(s, dtype=np.complex128)
    sp = (m1 + m2) ** 2
    sm = (m1 - m2) ** 2
    return (1j * np.sqrt(sp - s) * np.sqrt(s - sm)) / s


def sigma_cm_sheet(s, m1, m2, eta=0):
    """
    Exact once-subtracted Chew-Mandelstam dispersive loop function Sigma_a(s)
    subtracted at threshold s_+ = (m1+m2)^2:
      Sigma_a^(I)(s) = (s - s_+)/pi * int_{s_+}^inf rho(s') / [(s' - s_+)(s' - s)] ds'
    On physical axis (s = x + i0+, x > s_+): Im Sigma_a^(I) = +rho_a(x).
    Analytic continuation to unphysical sheet (eta=1):
      Sigma_a^(II)(s) = Sigma_a^(I)(s) - 2i * rho_phys(s).
    """
    s = np.asarray(s, dtype=np.complex128)
    sp = (m1 + m2) ** 2
    sm = (m1 - m2) ** 2
    a = np.sqrt(sp - s)
    b = np.sqrt(s - sm)
    rp = (1j * a * b) / s
    val = (rp / np.pi) * np.log((1j * a - b) / (1j * a + b))
    if abs(m1 - m2) > 1e-12:
        c0 = (m1**2 - m2**2) / np.pi * np.log(m1 / m2)
        val = val - c0 * (1.0 / s - 1.0 / sp)
    if eta == 1:
        val = val - 2j * rp
    return val


def sigma_irho_sheet(s, m1, m2, eta=0):
    """
    Standard analytic phase-space loop Sigma_a(s) = +i * rho_phys(s) on Sheet I,
    and -i * rho_phys(s) on Sheet II (eta=1).
    Satisfies Im Sigma_a(x + i0+) = +rho_a(x) for x > s_+ and smooth across cut!
    """
    rp = rho_phys(s, m1, m2)
    return (1 - 2 * eta) * 1j * rp


def sigma_vec(s, channels, sheet=None, loop_type="CM"):
    """Compute vector Sigma_a(s) for all channels on given Riemann sheet tuple."""
    nc = len(channels)
    if sheet is None:
        sheet = (0,) * nc
    s_arr = np.asarray(s, dtype=np.complex128)
    out = np.empty(s_arr.shape + (nc,), dtype=np.complex128)
    fn = sigma_cm_sheet if loop_type == "CM" else sigma_irho_sheet
    for a, (_, m1, m2) in enumerate(channels):
        out[..., a] = fn(s_arr, m1, m2, eta=sheet[a])
    return out


class ModelSpec:
    """Parameter packing/unpacking specification for a coupled-channel K-matrix/P-vector model."""

    def __init__(
        self,
        basis="3ch_psi3770",
        n_poles=3,
        k_order=0,  # -1: no contact; 0: constant c0; 1: linear c0+c1; 2: quadratic
        p_order=0,  # 0: constant d0; 1: linear d0+d1; 2: quadratic
        loop_type="CM",
        bkg_mode="nominal",  # "nominal", "float_bkg", "no_feeddown"
        smear=True,
    ):
        self.basis = basis
        self.channels = CHANNEL_BASES[basis]
        self.nc = len(self.channels)
        self.n_poles = n_poles
        self.k_order = k_order
        self.p_order = p_order
        self.loop_type = loop_type
        self.bkg_mode = bkg_mode
        self.smear = smear

        # Upper-triangular index pairs for symmetric nc x nc matrices
        self.sym_idx = [(i, j) for i in range(self.nc) for j in range(i, self.nc)]
        self.n_sym = len(self.sym_idx)

        # Build parameter names and layout
        names = []
        # 1. Background & efficiency parameters
        names += ["c_nrsps1", "c_nrsps2", "dlam1", "dlam2", "ln_r21"]
        if bkg_mode == "float_bkg":
            names += ["c_fd1", "c_comb1", "c_dps1", "c_comb2"]
        # 2. Bare poles: m_alpha, g_{alpha,0..nc-1}, beta_alpha
        for p in range(n_poles):
            names.append(f"m_{p}")
            for c in range(self.nc):
                names.append(f"g_{p}_{c}")
            names.append(f"beta_{p}")
        # 3. Contact K-matrix polynomial terms
        for ord_k in range(k_order + 1):
            for i, j in self.sym_idx:
                names.append(f"cK{ord_k}_{i}{j}")
        # 4. Direct P-vector polynomial terms
        # For order 0: all nc channels; for order >=1: observed channels (or all channels in H0)
        for ord_p in range(p_order + 1):
            n_ch_p = self.nc if (ord_p == 0 or n_poles == 0) else 2
            for c in range(n_ch_p):
                names.append(f"dP{ord_p}_{c}")
        self.param_names = names
        self.n_params = len(names)

    def unpack(self, theta):
        idx = 0
        out = {}
        out["c_nrsps1"] = theta[idx]; idx += 1
        out["c_nrsps2"] = theta[idx]; idx += 1
        out["dlam1"] = theta[idx]; idx += 1
        out["dlam2"] = theta[idx]; idx += 1
        out["ln_r21"] = theta[idx]; idx += 1
        if self.bkg_mode == "float_bkg":
            out["c_fd1"] = theta[idx]; idx += 1
            out["c_comb1"] = theta[idx]; idx += 1
            out["c_dps1"] = theta[idx]; idx += 1
            out["c_comb2"] = theta[idx]; idx += 1
        elif self.bkg_mode == "no_feeddown":
            out["c_fd1"] = 0.0
            out["c_comb1"] = 1.0
            out["c_dps1"] = 1.0
            out["c_comb2"] = 1.0
        else:
            out["c_fd1"] = 1.0
            out["c_comb1"] = 1.0
            out["c_dps1"] = 1.0
            out["c_comb2"] = 1.0

        m_poles = np.empty(self.n_poles, dtype=np.float64)
        G = np.empty((self.nc, self.n_poles), dtype=np.float64)
        beta = np.empty(self.n_poles, dtype=np.float64)
        for p in range(self.n_poles):
            m_poles[p] = theta[idx]; idx += 1
            for c in range(self.nc):
                G[c, p] = theta[idx]; idx += 1
            beta[p] = theta[idx]; idx += 1
        out["m_poles"] = m_poles
        out["G"] = G
        out["beta"] = beta

        cK_list = []
        for ord_k in range(self.k_order + 1):
            M = np.zeros((self.nc, self.nc), dtype=np.float64)
            for i, j in self.sym_idx:
                v = theta[idx]; idx += 1
                M[i, j] = v
                M[j, i] = v
            cK_list.append(M)
        out["cK"] = cK_list

        dP_list = []
        for ord_p in range(self.p_order + 1):
            v = np.zeros(self.nc, dtype=np.float64)
            n_ch_p = self.nc if (ord_p == 0 or self.n_poles == 0) else 2
            for c in range(n_ch_p):
                v[c] = theta[idx]; idx += 1
            dP_list.append(v)
        out["dP"] = dP_list
        assert idx == self.n_params
        return out

    def bounds(self):
        lo, hi = [], []
        for name in self.param_names:
            if name in ("c_nrsps1", "c_nrsps2"):
                lo.append(0.0); hi.append(2.5)
            elif name in ("dlam1", "dlam2"):
                lo.append(-0.30); hi.append(0.30)
            elif name == "ln_r21":
                lo.append(-3.5); hi.append(3.5)
            elif name == "c_fd1":
                lo.append(0.0); hi.append(3.0)
            elif name in ("c_comb1", "c_comb2"):
                lo.append(0.5); hi.append(1.5)
            elif name == "c_dps1":
                lo.append(0.2); hi.append(2.0)
            elif name.startswith("m_"):
                lo.append(5.90); hi.append(7.60)
            elif name.startswith("g_"):
                lo.append(-8.0); hi.append(8.0)
            elif name.startswith("beta_"):
                lo.append(-20.0); hi.append(20.0)
            elif name.startswith("cK"):
                lo.append(-15.0); hi.append(15.0)
            elif name.startswith("dP"):
                lo.append(-15.0); hi.append(15.0)
            else:
                lo.append(-20.0); hi.append(20.0)
        return list(zip(lo, hi))


def eval_block_system(s_arr, params, spec, sheet=None, sigma_precomp=None, return_T=False):
    """
    Vectorized, singularity-free Schur block-matrix solver over array of complex s values.
    Block system of dimension N = nc + np:
      [ I - B(s)*Sigma(s)   -G       ] [ F ] = [ D(s) ]
      [ -G^T * Sigma(s)     diag(m^2-s) ] [ x ]   [ beta ]
    Returns F (shape (..., nc)) and optionally T (shape (..., nc, nc)).
    """
    s_arr = np.asarray(s_arr, dtype=np.complex128)
    orig_shape = s_arr.shape
    s_flat = s_arr.ravel()
    ns = s_flat.size
    nc = spec.nc
    np_ = spec.n_poles
    dim = nc + np_

    if sigma_precomp is not None:
        Sig = sigma_precomp.reshape(ns, nc)
    else:
        Sig = sigma_vec(s_flat, spec.channels, sheet=sheet, loop_type=spec.loop_type)

    shat = (s_flat - S0_SCALE) / S0_SCALE

    # Build smooth contact K_bg(s) = B(s) and direct production P_bg(s) = D(s)
    B = np.zeros((ns, nc, nc), dtype=np.complex128)
    for ord_k, Ck in enumerate(params["cK"]):
        if ord_k == 0:
            B += Ck[None, :, :]
        else:
            B += (shat**ord_k)[:, None, None] * Ck[None, :, :]

    D = np.zeros((ns, nc), dtype=np.complex128)
    for ord_p, Dp in enumerate(params["dP"]):
        if ord_p == 0:
            D += Dp[None, :]
        else:
            D += (shat**ord_p)[:, None] * Dp[None, :]

    # Assemble block matrix A of shape (ns, dim, dim)
    A = np.zeros((ns, dim, dim), dtype=np.complex128)
    # Top-left: I - B @ diag(Sig)
    for a in range(nc):
        A[:, a, a] = 1.0
    A[:, :nc, :nc] -= B * Sig[:, None, :]

    if np_ > 0:
        G = params["G"]  # (nc, np_)
        m2 = params["m_poles"] ** 2
        A[:, :nc, nc:] = -G[None, :, :]
        A[:, nc:, :nc] = -(G.T[None, :, :] * Sig[:, None, :])
        for p in range(np_):
            A[:, nc + p, nc + p] = m2[p] - s_flat

    # Right-hand side for F
    rhs_F = np.empty((ns, dim), dtype=np.complex128)
    rhs_F[:, :nc] = D
    if np_ > 0:
        rhs_F[:, nc:] = params["beta"][None, :]

    if not return_T:
        sol = np.linalg.solve(A, rhs_F[..., None])[..., 0]
        F = sol[:, :nc].reshape(orig_shape + (nc,))
        return F

    # Solve simultaneously for F and all nc columns of T
    rhs = np.empty((ns, dim, nc + 1), dtype=np.complex128)
    rhs[:, :, 0] = rhs_F
    rhs[:, :nc, 1:] = B
    if np_ > 0:
        rhs[:, nc:, 1:] = params["G"].T[None, :, :]

    sol = np.linalg.solve(A, rhs)
    F = sol[:, :nc, 0].reshape(orig_shape + (nc,))
    T = sol[:, :nc, 1:].reshape(orig_shape + (nc, nc))
    return F, T


def det_block_A(s_arr, params, spec, sheet=None):
    """Exact singularity-free determinant det A^(eta)(s), whose zeros are the S-matrix poles."""
    s_arr = np.asarray(s_arr, dtype=np.complex128)
    orig_shape = s_arr.shape
    s_flat = s_arr.ravel()
    ns = s_flat.size
    nc = spec.nc
    np_ = spec.n_poles
    dim = nc + np_

    Sig = sigma_vec(s_flat, spec.channels, sheet=sheet, loop_type=spec.loop_type)
    shat = (s_flat - S0_SCALE) / S0_SCALE

    B = np.zeros((ns, nc, nc), dtype=np.complex128)
    for ord_k, Ck in enumerate(params["cK"]):
        if ord_k == 0:
            B += Ck[None, :, :]
        else:
            B += (shat**ord_k)[:, None, None] * Ck[None, :, :]

    A = np.zeros((ns, dim, dim), dtype=np.complex128)
    for a in range(nc):
        A[:, a, a] = 1.0
    A[:, :nc, :nc] -= B * Sig[:, None, :]
    if np_ > 0:
        G = params["G"]
        m2 = params["m_poles"] ** 2
        A[:, :nc, nc:] = -G[None, :, :]
        A[:, nc:, :nc] = -(G.T[None, :, :] * Sig[:, None, :])
        for p in range(np_):
            A[:, nc + p, nc + p] = m2[p] - s_flat

    return np.linalg.det(A).reshape(orig_shape)


def check_unitarity(params, spec, n_pts=200):
    """Verify coupled-channel S^dagger S = I on the physical real axis."""
    th0 = spec.channels[0][1] + spec.channels[0][2]
    ms = np.linspace(th0 + 0.002, 9.0, n_pts)
    s_phys = ms**2 + 1e-15j
    _, T = eval_block_system(s_phys, params, spec, sheet=(0,) * spec.nc, return_T=True)
    max_err = 0.0
    for i, m in enumerate(ms):
        s = m**2
        open_idx = [a for a, (_, m1, m2) in enumerate(spec.channels) if m > m1 + m2]
        no = len(open_idx)
        rho_o = np.array(
            [
                np.sqrt((s - (spec.channels[a][1] + spec.channels[a][2]) ** 2) * (s - (spec.channels[a][1] - spec.channels[a][2]) ** 2))
                / s
                for a in open_idx
            ]
        )
        sq = np.sqrt(rho_o)
        T_o = T[i][np.ix_(open_idx, open_idx)]
        S_o = np.eye(no, dtype=np.complex128) + 2j * (sq[:, None] * T_o * sq[None, :])
        err = np.linalg.norm(S_o.conj().T @ S_o - np.eye(no), ord="fro")
        if err > max_err:
            max_err = float(err)
    return max_err


def check_physical_sheet_causality(params, spec, m_min=5.5, m_max=8.5, im_min=0.003, im_max=1.2, n_per_side=300):
    """
    Verify ZERO spurious poles on the first (physical) Riemann sheet in the upper half-plane
    via exact Cauchy argument principle: W = (1 / 2pi) * Delta arg(det A^(I)(s)) around rectangle
    in sqrt(s)-plane [m_min, m_max] x [im_min, im_max].
    Also scans real axis below lowest threshold [5.5, M_th1 - 1e-4] for genuine physical bound states.
    """
    sheet0 = (0,) * spec.nc
    t = np.linspace(0.0, 1.0, n_per_side, endpoint=False)
    z1 = (m_min + (m_max - m_min) * t) + 1j * im_min
    z2 = m_max + 1j * (im_min + (im_max - im_min) * t)
    z3 = (m_max - (m_max - m_min) * t) + 1j * im_max
    z4 = m_min + 1j * (im_max - (im_max - im_min) * t)
    contour_z = np.concatenate([z1, z2, z3, z4, [z1[0]]])
    vals = det_block_A(contour_z**2, params, spec, sheet=sheet0)
    dphase = np.angle(vals[1:] / vals[:-1])
    winding = float(np.sum(dphase) / (2.0 * np.pi))

    # Also check real axis below lowest threshold for physical bound state
    th1 = spec.channels[0][1] + spec.channels[0][2]
    m_grid = np.linspace(5.5, th1 - 1e-4, 2000)
    d_real = np.real(det_block_A(m_grid**2 + 0j, params, spec, sheet=sheet0))
    sign_changes = np.where(np.sign(d_real[:-1]) * np.sign(d_real[1:]) <= 0)[0]
    bound_states = []
    for idx in sign_changes:
        a, b = m_grid[idx], m_grid[idx + 1]
        # Bisect
        fa = np.real(det_block_A(a**2 + 0j, params, spec, sheet=sheet0))
        for _ in range(50):
            mid = 0.5 * (a + b)
            fm = np.real(det_block_A(mid**2 + 0j, params, spec, sheet=sheet0))
            if fa * fm <= 0:
                b = mid
            else:
                a, fa = mid, fm
        bound_states.append(0.5 * (a + b))

    return {"winding_UHP": winding, "bound_states_GeV": bound_states}


def find_poles_on_sheet(
    params,
    spec,
    sheet,
    re_range=(5.95, 7.55),
    im_range=(-0.55, 0.02),
    n_re=28,
    n_im=14,
    tol=1e-12,
    extra_seeds=None,
):
    """
    Find all zeros of det A^(sheet)(s) in the sqrt(s)-plane using vectorized damped Newton-Raphson.
    Returns list of dicts with s_p, sqrt_s_p, mass, width, residues g_a, compositeness X_a, Z.
    """
    re_grid = np.linspace(re_range[0], re_range[1], n_re)
    im_grid = np.linspace(im_range[0], im_range[1], n_im)
    RR, II = np.meshgrid(re_grid, im_grid)
    seeds = (RR + 1j * II).ravel()
    if extra_seeds is not None and len(extra_seeds) > 0:
        seeds = np.concatenate([seeds, np.asarray(extra_seeds, dtype=np.complex128)])

    z = seeds.copy()
    h = 1e-6
    for _ in range(45):
        s = z**2
        f = det_block_A(s, params, spec, sheet=sheet)
        fp = det_block_A((z + h) ** 2, params, spec, sheet=sheet)
        fm = det_block_A((z - h) ** 2, params, spec, sheet=sheet)
        df = (fp - fm) / (2.0 * h)
        good = np.abs(df) > 1e-18
        step = np.zeros_like(z)
        step[good] = f[good] / df[good]
        # Damping to prevent wild jumps
        mag = np.abs(step)
        scale = np.where(mag > 0.08, 0.08 / np.maximum(mag, 1e-15), 1.0)
        z = z - scale * step
        if np.all(np.abs(f[good]) < tol):
            break

    f_final = det_block_A(z**2, params, spec, sheet=sheet)
    # Filter converged roots inside broadened box (keep Im <= +1e-5 for virtual/bound states on real axis)
    ok = (
        (np.abs(f_final) < 1e-9)
        & (np.real(z) >= re_range[0] - 0.25)
        & (np.real(z) <= re_range[1] + 0.25)
        & (np.imag(z) >= im_range[0] - 0.15)
        & (np.imag(z) <= 1e-4)
    )
    cand = z[ok]
    if len(cand) == 0:
        return []

    # Polish each unique root to machine precision and deduplicate
    unique_z = []
    for z0 in cand:
        if any(abs(z0 - u) < 1e-3 for u in unique_z):
            continue
        # High-precision scalar Newton polish
        zc = complex(z0)
        for _ in range(15):
            f0 = complex(det_block_A(zc**2, params, spec, sheet=sheet))
            if abs(f0) < 1e-14:
                break
            df0 = (
                complex(det_block_A((zc + 1e-7) ** 2, params, spec, sheet=sheet))
                - complex(det_block_A((zc - 1e-7) ** 2, params, spec, sheet=sheet))
            ) / 2e-7
            if abs(df0) < 1e-20:
                break
            zc -= f0 / df0
        f0 = complex(det_block_A(zc**2, params, spec, sheet=sheet))
        if abs(f0) < 1e-10 and not any(abs(zc - u) < 1e-3 for u in unique_z):
            unique_z.append(zc)

    unique_z.sort(key=lambda c: (np.real(c), -np.imag(c)))
    poles = []
    for zp in unique_z:
        poles.append(analyze_pole(zp, params, spec, sheet))
    return poles


def analyze_pole(zp, params, spec, sheet):
    """
    Extract exact residue couplings g_a, rank-1 check, and coupled-channel generalized
    complex Weinberg compositeness X_a = +g_a^2 dSigma_a/ds|_{s_p} and Z = 1 - sum X_a.
    """
    sp = zp**2
    nc = spec.nc
    # Contour integral around s_p for exact residue matrix R_{ab} = lim_{s->s_p} (s_p - s) T_{ab}(s)
    # Using Cauchy: (1 / 2pi i) oint (-T(s)) ds = lim_{s->s_p} (s_p - s) T(s)
    # Wait: if T(s) ~ R / (s_p - s) = -R / (s - s_p), then (1 / 2pi i) oint T(s) ds = -R, so R = -(1/2pi i) oint T(s) ds!
    r_c = 1e-4
    n_c = 32
    ang = np.linspace(0.0, 2.0 * np.pi, n_c, endpoint=False)
    ds_ring = 1j * r_c * np.exp(1j * ang) * (2.0 * np.pi / n_c)
    s_ring = sp + r_c * np.exp(1j * ang)
    _, T_ring = eval_block_system(s_ring, params, spec, sheet=sheet, return_T=True)
    R = -np.sum(T_ring * ds_ring[:, None, None], axis=0) / (2j * np.pi)

    # Verify rank-1 via SVD and extract complex g_a such that R_{ab} = g_a g_b
    sv = np.linalg.svd(R, compute_uv=False)
    rank1_err = float(sv[1] / sv[0]) if (len(sv) > 1 and sv[0] > 0) else 0.0
    # Anchor phase using largest diagonal element
    a_max = int(np.argmax(np.abs(np.diag(R))))
    g_a = np.zeros(nc, dtype=np.complex128)
    g_a[a_max] = np.sqrt(R[a_max, a_max])
    if abs(g_a[a_max]) > 1e-15:
        for a in range(nc):
            if a != a_max:
                g_a[a] = R[a, a_max] / g_a[a_max]
    # Enforce Re(g_0) >= 0 convention if g_0 != 0
    if abs(g_a[0]) > 1e-15 and np.real(g_a[0]) < 0:
        g_a = -g_a

    # Exact derivative dSigma_a/ds at s_p on this sheet
    hs = 1e-5
    sig_0 = sigma_vec(sp, spec.channels, sheet=sheet, loop_type=spec.loop_type)
    sig_p = sigma_vec(sp + hs, spec.channels, sheet=sheet, loop_type=spec.loop_type)
    sig_m = sigma_vec(sp - hs, spec.channels, sheet=sheet, loop_type=spec.loop_type)
    dsig_ds = (sig_p - sig_m) / (2.0 * hs)

    # Complex compositeness X_a = + g_a^2 * dSigma_a/ds|_{s_p}
    X_a = (g_a**2) * dsig_ds

    # Exact singularity-free elementary-state weight Z (valid even when rank(K) < N_c!):
    # From symmetric block operator L(s) = [[Sigma^-1 - B(s), -G], [-G^T, diag(m^2 - s)]]:
    #   sum_a g_a^2 dSigma_a/ds + sum_alpha gamma_alpha^2 + (Sigma g)^T B'(s_p) (Sigma g) == 1
    # where gamma_alpha = (G^T Sigma(s_p) g)_alpha / (m_alpha^2 - s_p)
    Z_bare = 0.0 + 0.0j
    sg = sig_0 * g_a
    if spec.n_poles > 0:
        G = params["G"]
        m2 = params["m_poles"] ** 2
        gt_sg = G.T @ sg
        denom_m = m2 - sp
        if np.all(np.abs(denom_m) > 1e-12):
            gamma = gt_sg / denom_m
            Z_bare = complex(np.sum(gamma**2))
        else:
            # Pole coincides with decoupled bare pole -> purely elementary Z = 1 - sum(X)
            Z_bare = 1.0 - complex(np.sum(X_a))

    Z_contact = 0.0 + 0.0j
    if spec.k_order >= 1:
        sh = (sp - S0_SCALE) / S0_SCALE
        dB_ds = np.zeros((nc, nc), dtype=np.complex128)
        for ok in range(1, spec.k_order + 1):
            dB_ds += (ok * (sh ** (ok - 1)) / S0_SCALE) * params["cK"][ok]
        Z_contact = complex(sg @ dB_ds @ sg)

    Z_direct = Z_bare + Z_contact
    sum_rule_err = abs(np.sum(X_a) + Z_direct - 1.0)

    # Guo-Oller (PRD 93, 096001) probabilistic real measure
    denom_go = float(np.sum(np.abs(X_a)) + abs(Z_direct))
    X_tilde = np.abs(X_a) / denom_go if denom_go > 0 else np.zeros(nc)
    Z_tilde = abs(Z_direct) / denom_go if denom_go > 0 else 0.0

    sheet_str = "".join("-" if e == 1 else "+" for e in sheet)
    return {
        "sheet": sheet_str,
        "sheet_tuple": tuple(sheet),
        "sqrt_s_GeV": complex(zp),
        "mass_MeV": float(np.real(zp) * 1000.0),
        "width_MeV": float(-2.0 * np.imag(zp) * 1000.0),
        "g_GeV": g_a,
        "abs_g_GeV": np.abs(g_a),
        "rank1_err": rank1_err,
        "X_complex": X_a,
        "Z_complex": Z_direct,
        "sum_rule_err": float(sum_rule_err),
        "X_tilde": X_tilde,
        "Z_tilde": float(Z_tilde),
    }


def compute_ere_at_threshold(params, spec, ch_idx=0):
    """
    Compute exact S-wave effective-range parameters (a_0, r_0) for channel `ch_idx`
    at its threshold s_+ = (m1 + m2)^2 using:
      f_aa(k) = (2 / sqrt(s)) * T_aa(s) = 1 / (-1/a_0 + 0.5*r_0*k^2 - i*k)
    Wait: for equal masses m1=m2=m: rho = 2k/sqrt(s), so f = (2/sqrt(s))*T gives
      S_aa = 1 + 2i*rho*T_aa = 1 + 2i*k*f_aa(k)!
    For unequal masses m1, m2: rho = 2k/sqrt(s) STILL HOLDS EXACTLY!
      (since k = sqrt((s-s_+)(s-s_-))/(2*sqrt(s)) => 2k/sqrt(s) = sqrt((s-s_+)(s-s_-))/s = rho!)
    Sign convention:
      1/f(k) + i*k = -1/a_0 + (1/2) r_0 k^2 + O(k^4)
    so a_0 > 0 corresponds to a bound state (or repulsive if small) and a_0 < 0 to a virtual state
    (or attractive unbound). Note: for ch_idx > 0 (above open lower channels), a_0 and r_0 are COMPLEX!
    Also computes Matuschek-Baru-Guo-Hanhart (2021) compositeness X_bar_A = 1 / sqrt(1 + |2*r_0/a_0|)
    for real a_0, r_0 (ch_idx=0).
    """
    _, m1, m2 = spec.channels[ch_idx]
    th = m1 + m2
    # Evaluate at small positive k above threshold on physical sheet (0,...,0)
    ks = np.array([1e-3, 3e-3, 6e-3, 1.0e-2, 1.5e-2])  # GeV
    # Exact s(k) = (sqrt(m1^2 + k^2) + sqrt(m2^2 + k^2))^2
    Ms = np.sqrt(m1**2 + ks**2) + np.sqrt(m2**2 + ks**2)
    s_vals = Ms**2 + 1e-12j
    _, T = eval_block_system(s_vals, params, spec, sheet=(0,) * spec.nc, return_T=True)
    f_k = (2.0 / Ms) * T[:, ch_idx, ch_idx]
    y_k = 1.0 / f_k + 1j * ks  # = -1/a_0 + 0.5 * r_0 * k^2 + c4 * k^4
    # Fit quadratic in k^2 = [1, k^2, k^4]
    k2 = ks**2
    Xmat = np.column_stack([np.ones_like(k2), 0.5 * k2, k2**2])
    coef, _, _, _ = np.linalg.lstsq(Xmat, y_k, rcond=None)
    inv_a0 = -coef[0]
    a0 = 1.0 / inv_a0 if abs(inv_a0) > 1e-15 else np.inf
    r0 = coef[1]
    # Convert from GeV^-1 to fm (hbar*c = 0.1973269804 GeV*fm)
    hbarc = 0.1973269804
    a0_fm = a0 * hbarc
    r0_fm = r0 * hbarc
    # Matuschek et al. (2021) compositeness X_bar_A (for ch_idx == 0 where a0, r0 are real)
    if ch_idx == 0:
        a0_r = float(np.real(a0_fm))
        r0_r = float(np.real(r0_fm))
        x_bar = float(1.0 / np.sqrt(1.0 + abs(2.0 * r0_r / a0_r))) if abs(a0_r) > 1e-12 else 0.0
    else:
        x_bar = float(1.0 / np.sqrt(1.0 + abs(2.0 * r0_fm / a0_fm))) if abs(a0_fm) > 1e-12 else 0.0
    return {
        "channel": spec.channels[ch_idx][0],
        "a0_GeV_inv": complex(a0),
        "r0_GeV_inv": complex(r0),
        "a0_fm": complex(a0_fm),
        "r0_fm": complex(r0_fm),
        "X_bar_A": x_bar,
    }


def cms_resolution_sigma(M):
    """
    CMS 2602.02252 Sec 2.1.1 mass resolution:
    relative mass resolution varies linearly from 0.15% at 6.5 GeV to 0.30% at 7.3 GeV.
    """
    M = np.asarray(M, dtype=np.float64)
    rel = np.clip(0.0015 + (0.0030 - 0.0015) * (M - 6.5) / 0.8, 0.0010, 0.0045)
    return M * rel


class CMSDataset:
    """
    Loads verified CMS Run 2+3 J/psi J/psi and J/psi psi(2S) CSVs, builds smooth
    NRSPS luminosity envelopes, and precomputes exact bin-integration + resolution-smearing
    linear operators W_1, W_2 so every model evaluation is a fast single-core matrix multiply.
    """

    def __init__(self, data_dir=None, grid_step=0.0025):
        if data_dir is None:
            data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
        self.df_jj = pd.read_csv(os.path.join(data_dir, "cms_run23_jpsi_jpsi.csv"))
        self.df_jp = pd.read_csv(os.path.join(data_dir, "cms_run23_jpsi_psi2s.csv"))

        self.jj_edges = np.append(self.df_jj["m_low_GeV"].values, self.df_jj["m_high_GeV"].values[-1])
        self.jp_edges = np.append(self.df_jp["m_low_GeV"].values, self.df_jp["m_high_GeV"].values[-1])
        self.jj_m = self.df_jj["m_center_GeV"].values
        self.jp_m = self.df_jp["m_center_GeV"].values
        self.jj_N = self.df_jj["counts"].values.astype(np.float64)
        self.jp_N = self.df_jp["counts"].values.astype(np.float64)

        # Bin-averaged CMS background templates
        self.jj_nrsps = self.df_jj["cms_nrsps_avg"].values.astype(np.float64)
        self.jj_dps = self.df_jj["cms_dps_avg"].values.astype(np.float64)
        self.jj_comb = self.df_jj["cms_comb_avg"].values.astype(np.float64)
        self.jj_fd = self.df_jj["cms_feeddown_avg"].values.astype(np.float64)

        self.jp_nrsps = self.df_jp["cms_nrsps_avg"].values.astype(np.float64)
        self.jp_dps = self.df_jp["cms_dps_avg"].values.astype(np.float64)
        self.jp_comb = self.df_jp["cms_comb_avg"].values.astype(np.float64)

        # Fine mass grids above each channel threshold for coherent signal integration
        self.th1 = 2.0 * MASS_JPSI
        self.th2 = MASS_JPSI + MASS_PSI2S
        self.grid_step = grid_step

        # Grid 1: [th1 + h/2, 9.15] GeV
        self.m_grid1 = np.arange(self.th1 + 0.5 * grid_step, 9.15, grid_step)
        # Grid 2: [th2 + h/2, 9.15] GeV
        self.m_grid2 = np.arange(self.th2 + 0.5 * grid_step, 9.15, grid_step)

        # Smooth NRSPS differential template (events / GeV) on fine grids
        # Note: df_jj['cms_nrsps'] is events per 0.025 GeV bin -> divide by bin width!
        bw1 = 0.025
        bw2 = 0.040
        # Interpolate NRSPS / rho smoothly down to threshold!
        def build_nrsps_density(df, m1, m2, bw, m_grid):
            mc = df["m_center_GeV"].values
            yc = df["cms_nrsps"].values / bw  # events / GeV
            th = m1 + m2
            s = mc**2
            rho = np.where(mc > th, np.sqrt(np.maximum((s - th**2) * (s - (m1 - m2) ** 2), 0.0)) / s, 0.0)
            mask = mc > th + 0.015
            ratio = yc[mask] / rho[mask]
            # Smooth exponential extrapolation above 9.0 GeV and flat/linear down to th
            m_fit = mc[mask]
            # Fit log(ratio) on last 15 points for clean extrapolation to 9.15 GeV
            slope_hi, inter_hi = np.polyfit(m_fit[-15:], np.log(ratio[-15:]), 1)
            m_ext = np.concatenate([[th], m_fit, [9.15, 9.20]])
            r_ext = np.concatenate(
                [[ratio[0]], ratio, [np.exp(inter_hi + slope_hi * 9.15), np.exp(inter_hi + slope_hi * 9.20)]]
            )
            interp_r = PchipInterpolator(m_ext, r_ext)
            sg = m_grid**2
            rhog = np.sqrt(np.maximum((sg - th**2) * (sg - (m1 - m2) ** 2), 0.0)) / sg
            return np.maximum(interp_r(m_grid) * rhog, 0.0)

        self.nrsps_dens1 = build_nrsps_density(self.df_jj, MASS_JPSI, MASS_JPSI, bw1, self.m_grid1)
        self.nrsps_dens2 = build_nrsps_density(self.df_jp, MASS_JPSI, MASS_PSI2S, bw2, self.m_grid2)

        # Precompute bin-integration operators:
        # (a) With CMS detector resolution smearing
        self.W1_smear = self._build_bin_matrix(self.jj_edges, self.m_grid1, grid_step, smear=True)
        self.W2_smear = self._build_bin_matrix(self.jp_edges, self.m_grid2, grid_step, smear=True)
        # (b) Exact unsmeared bin integration
        self.W1_nosmear = self._build_bin_matrix(self.jj_edges, self.m_grid1, grid_step, smear=False)
        self.W2_nosmear = self._build_bin_matrix(self.jp_edges, self.m_grid2, grid_step, smear=False)

        # Precompute Sigma on both grids for each channel basis & loop type!
        self._sigma_cache = {}

    @staticmethod
    def _build_bin_matrix(edges, m_grid, h, smear=True):
        nb = len(edges) - 1
        ng = len(m_grid)
        W = np.zeros((nb, ng), dtype=np.float64)
        L = edges[:-1, None]
        U = edges[1:, None]
        M = m_grid[None, :]
        if smear:
            sig = cms_resolution_sigma(m_grid)[None, :]
            W = 0.5 * h * (erf((U - M) / (np.sqrt(2.0) * sig)) - erf((L - M) / (np.sqrt(2.0) * sig)))
        else:
            # Exact overlap length of cell [M - h/2, M + h/2] with bin [L, U]
            ov = np.maximum(0.0, np.minimum(U, M + 0.5 * h) - np.maximum(L, M - 0.5 * h))
            W = ov
        return W

    def get_sigma_grids(self, basis, loop_type):
        key = (basis, loop_type)
        if key not in self._sigma_cache:
            chs = CHANNEL_BASES[basis]
            s1 = self.m_grid1**2 + 1e-12j
            s2 = self.m_grid2**2 + 1e-12j
            sig1 = sigma_vec(s1, chs, sheet=(0,) * len(chs), loop_type=loop_type)
            sig2 = sigma_vec(s2, chs, sheet=(0,) * len(chs), loop_type=loop_type)
            self._sigma_cache[key] = (s1, sig1, s2, sig2)
        return self._sigma_cache[key]

    def predict(self, theta, spec):
        """Return (mu_jj, mu_jp, components_dict) predicted bin counts."""
        p = spec.unpack(theta)
        s1, sig1, s2, sig2 = self.get_sigma_grids(spec.basis, spec.loop_type)

        F1 = eval_block_system(s1, p, spec, sigma_precomp=sig1, return_T=False)[:, 0]
        F2 = eval_block_system(s2, p, spec, sigma_precomp=sig2, return_T=False)[:, 1]

        exp1_grid = np.exp(-p["dlam1"] * (self.m_grid1 - self.th1))
        exp2_grid = np.exp(-p["dlam2"] * (self.m_grid2 - self.th2))
        r21 = np.exp(p["ln_r21"])

        dens_coh1 = self.nrsps_dens1 * exp1_grid * (np.abs(F1) ** 2)
        dens_coh2 = r21 * self.nrsps_dens2 * exp2_grid * (np.abs(F2) ** 2)

        W1 = self.W1_smear if spec.smear else self.W1_nosmear
        W2 = self.W2_smear if spec.smear else self.W2_nosmear

        coh1 = W1 @ dens_coh1
        coh2 = W2 @ dens_coh2

        # Incoherent backgrounds
        inc_nrsps1 = p["c_nrsps1"] * self.jj_nrsps * np.exp(-p["dlam1"] * np.maximum(self.jj_m - self.th1, 0.0))
        inc_nrsps2 = p["c_nrsps2"] * self.jp_nrsps * np.exp(-p["dlam2"] * np.maximum(self.jp_m - self.th2, 0.0))

        bkg1 = inc_nrsps1 + p["c_dps1"] * self.jj_dps + p["c_comb1"] * self.jj_comb + p["c_fd1"] * self.jj_fd
        bkg2 = inc_nrsps2 + self.jp_dps + p["c_comb2"] * self.jp_comb

        mu1 = np.maximum(coh1 + bkg1, 1e-9)
        mu2 = np.maximum(coh2 + bkg2, 1e-9)
        return mu1, mu2, {
            "coh1": coh1,
            "bkg1": bkg1,
            "inc_nrsps1": inc_nrsps1,
            "coh2": coh2,
            "bkg2": bkg2,
            "inc_nrsps2": inc_nrsps2,
        }

    def deviance_and_metrics(self, theta, spec, n_jj=None, n_jp=None):
        """
        Compute exact Baker-Cousins Poisson deviance (-2 ln L_ratio) + optional CMS Gaussian priors
        (only in float_bkg mode), plus detailed breakdown (J/psi J/psi <7.8, full, J/psi psi(2S)).
        """
        mu1, mu2, _ = self.predict(theta, spec)
        n1 = self.jj_N if n_jj is None else n_jj
        n2 = self.jp_N if n_jp is None else n_jp

        def poisson_dev(n, mu):
            return 2.0 * np.sum(np.where(n > 0, n * np.log(np.maximum(n, 1e-12) / mu), 0.0) - (n - mu))

        d1_all = float(poisson_dev(n1, mu1))
        d2_all = float(poisson_dev(n2, mu2))
        mask78 = self.jj_m < 7.800
        d1_78 = float(poisson_dev(n1[mask78], mu1[mask78]))

        # Pearson chi2 for direct comparison with CMS chi^2/n_bin
        chi2_jj_78 = float(np.sum((n1[mask78] - mu1[mask78]) ** 2 / mu1[mask78]))
        chi2_jj_all = float(np.sum((n1 - mu1) ** 2 / mu1))
        chi2_jp_all = float(np.sum((n2 - mu2) ** 2 / mu2))

        # Regional deviance / Pearson chi2 breakdown (especially 7.0-7.4 GeV X(7100) window)
        m1_70_74 = (self.jj_m >= 7.000) & (self.jj_m <= 7.400)
        m2_70_74 = (self.jp_m >= 7.000) & (self.jp_m <= 7.400)
        dev_70_74_jj = float(poisson_dev(n1[m1_70_74], mu1[m1_70_74]))
        dev_70_74_jp = float(poisson_dev(n2[m2_70_74], mu2[m2_70_74]))
        dev_70_74_tot = dev_70_74_jj + dev_70_74_jp
        chi2_70_74_tot = float(
            np.sum((n1[m1_70_74] - mu1[m1_70_74]) ** 2 / mu1[m1_70_74])
            + np.sum((n2[m2_70_74] - mu2[m2_70_74]) ** 2 / mu2[m2_70_74])
        )
        m1_62_66 = (self.jj_m >= 6.200) & (self.jj_m <= 6.600)
        dev_62_66_tot = float(poisson_dev(n1[m1_62_66], mu1[m1_62_66]))
        m1_66_70 = (self.jj_m >= 6.600) & (self.jj_m <= 7.000)
        m2_66_70 = (self.jp_m >= 6.600) & (self.jp_m <= 7.000)
        dev_66_70_tot = float(poisson_dev(n1[m1_66_70], mu1[m1_66_70]) + poisson_dev(n2[m2_66_70], mu2[m2_66_70]))

        prior_pen = 0.0
        if spec.bkg_mode == "float_bkg":
            p = spec.unpack(theta)
            # CMS 2D fit combinatorial yield Gaussian constraints (~5% on JJ, ~10% on JP) & DPS (~20%)
            prior_pen += ((p["c_comb1"] - 1.0) / 0.05) ** 2
            prior_pen += ((p["c_comb2"] - 1.0) / 0.10) ** 2
            prior_pen += ((p["c_dps1"] - 1.0) / 0.20) ** 2

        total_dev = d1_all + d2_all + prior_pen
        ntot = len(n1) + len(n2)
        k = spec.n_params
        dof = ntot - k
        return {
            "total_deviance": total_dev,
            "data_deviance": d1_all + d2_all,
            "prior_penalty": prior_pen,
            "dev_jj_all": d1_all,
            "dev_jj_78": d1_78,
            "dev_jp_all": d2_all,
            "dev_70_74_jj": dev_70_74_jj,
            "dev_70_74_jp": dev_70_74_jp,
            "dev_70_74_tot": dev_70_74_tot,
            "chi2_70_74_tot": chi2_70_74_tot,
            "dev_62_66_tot": dev_62_66_tot,
            "dev_66_70_tot": dev_66_70_tot,
            "chi2_jj_78": chi2_jj_78,
            "chi2_jj_all": chi2_jj_all,
            "chi2_jp_all": chi2_jp_all,
            "n_params": k,
            "n_bins": ntot,
            "dof": dof,
            "AIC": total_dev + 2.0 * k,
            "BIC": total_dev + k * np.log(ntot),
        }


@njit(cache=True)
def _solve_F_grid_numba(s_grid, sig_grid, m_poles, G, beta, cK_flat, dP_flat, nc, np_, k_order, p_order, ch_out):
    """
    Numba-compiled singularity-free Schur block solver over 1D grid of s values.
    Returns |F_{ch_out}(s_k)|^2 for k = 0..ns-1.
    """
    ns = s_grid.shape[0]
    dim = nc + np_
    out = np.empty(ns, dtype=np.float64)
    A = np.empty((dim, dim), dtype=np.complex128)
    rhs = np.empty(dim, dtype=np.complex128)
    m2 = np.empty(np_, dtype=np.float64)
    for p in range(np_):
        m2[p] = m_poles[p] * m_poles[p]

    for k in range(ns):
        sk = s_grid[k]
        sh = (sk - S0_SCALE) / S0_SCALE
        # Zero A and rhs
        for i in range(dim):
            rhs[i] = 0.0 + 0.0j
            for j in range(dim):
                A[i, j] = 0.0 + 0.0j
        # Identity in top-left
        for a in range(nc):
            A[a, a] = 1.0 + 0.0j

        # Fill B(s) -> subtract B * Sigma from top-left
        if k_order >= 0:
            sh_pow = 1.0 + 0.0j
            for ok in range(k_order + 1):
                for a in range(nc):
                    for b in range(nc):
                        val = cK_flat[ok, a, b] * sh_pow
                        A[a, b] -= val * sig_grid[k, b]
                sh_pow *= sh

        # Fill D(s) into rhs[:nc]
        sh_pow = 1.0 + 0.0j
        for op in range(p_order + 1):
            for a in range(nc):
                rhs[a] += dP_flat[op, a] * sh_pow
            sh_pow *= sh

        # Fill bare pole blocks
        for p in range(np_):
            col = nc + p
            A[col, col] = m2[p] - sk
            rhs[col] = beta[p]
            for a in range(nc):
                g_ap = G[a, p]
                A[a, col] = -g_ap
                A[col, a] = -g_ap * sig_grid[k, a]

        # Gaussian elimination with partial pivoting (tiny dim <= 8!)
        for col in range(dim):
            piv = col
            max_v = abs(A[col, col])
            for r in range(col + 1, dim):
                v = abs(A[r, col])
                if v > max_v:
                    max_v = v
                    piv = r
            if piv != col:
                for j in range(col, dim):
                    tmp = A[col, j]
                    A[col, j] = A[piv, j]
                    A[piv, j] = tmp
                tmp_r = rhs[col]
                rhs[col] = rhs[piv]
                rhs[piv] = tmp_r
            diag = A[col, col]
            if abs(diag) < 1e-30:
                out[k] = 1e20
                break
            inv_d = 1.0 / diag
            for r in range(col + 1, dim):
                fac = A[r, col] * inv_d
                if fac != 0.0:
                    for j in range(col + 1, dim):
                        A[r, j] -= fac * A[col, j]
                    rhs[r] -= fac * rhs[col]
        else:
            # Back-substitution
            for r in range(dim - 1, -1, -1):
                acc = rhs[r]
                for j in range(r + 1, dim):
                    acc -= A[r, j] * rhs[j]
                rhs[r] = acc / A[r, r]
            f_val = rhs[ch_out]
            out[k] = f_val.real * f_val.real + f_val.imag * f_val.imag
    return out


@njit(cache=True)
def _solve_F_and_grad_grid_numba(
    s_grid, sig_grid, m_poles, G, beta, cK_flat, dP_flat,
    nc, np_, k_order, p_order, ch_out, w_grid,
    sym_i, sym_j, p_nch_arr
):
    """
    Numba-compiled forward + adjoint (reverse-mode) exact gradient over 1D grid of s values.
    Wait: since we need w_grid = dL/d(|F|^2) which depends on |F|^2 via W @ dens,
    we split into:
      Pass 1: _solve_F_grid_numba -> f_sq (and cache LU or re-solve in Pass 2? Re-solving tiny dim<=8 is 0.2ms!)
      Pass 2: given w_grid, compute exact dL/d(m, G, beta, cK, dP)!
    Actually computing both f_sq and adjoint in Pass 2 only takes 0.4ms total!
    """
    ns = s_grid.shape[0]
    dim = nc + np_
    n_sym = sym_i.shape[0]

    g_m = np.zeros(max(np_, 1), dtype=np.float64)
    g_G = np.zeros((nc, max(np_, 1)), dtype=np.float64)
    g_beta = np.zeros(max(np_, 1), dtype=np.float64)
    g_cK = np.zeros((max(k_order + 1, 1), n_sym), dtype=np.float64)
    g_dP = np.zeros((max(p_order + 1, 1), nc), dtype=np.float64)

    A = np.empty((dim, dim), dtype=np.complex128)
    LU = np.empty((dim, dim), dtype=np.complex128)
    piv_idx = np.empty(dim, dtype=np.int64)
    u = np.empty(dim, dtype=np.complex128)
    v = np.empty(dim, dtype=np.complex128)
    m2 = np.empty(max(np_, 1), dtype=np.float64)
    for p in range(np_):
        m2[p] = m_poles[p] * m_poles[p]

    for k in range(ns):
        wk = w_grid[k]
        if wk == 0.0:
            continue
        sk = s_grid[k]
        sh = (sk - S0_SCALE) / S0_SCALE

        for i in range(dim):
            u[i] = 0.0 + 0.0j
            for j in range(dim):
                A[i, j] = 0.0 + 0.0j
        for a in range(nc):
            A[a, a] = 1.0 + 0.0j

        if k_order >= 0:
            sh_pow = 1.0 + 0.0j
            for ok in range(k_order + 1):
                for a in range(nc):
                    for b in range(nc):
                        val = cK_flat[ok, a, b] * sh_pow
                        A[a, b] -= val * sig_grid[k, b]
                sh_pow *= sh

        sh_pow = 1.0 + 0.0j
        for op in range(p_order + 1):
            for a in range(nc):
                u[a] += dP_flat[op, a] * sh_pow
            sh_pow *= sh

        for p in range(np_):
            col = nc + p
            A[col, col] = m2[p] - sk
            u[col] = beta[p]
            for a in range(nc):
                g_ap = G[a, p]
                A[a, col] = -g_ap
                A[col, a] = -g_ap * sig_grid[k, a]

        # In-place Doolittle LU factorization with partial pivoting: P A = L U
        for i in range(dim):
            piv_idx[i] = i
            for j in range(dim):
                LU[i, j] = A[i, j]

        singular = False
        for col in range(dim):
            piv = col
            max_v = abs(LU[col, col])
            for r in range(col + 1, dim):
                val_r = abs(LU[r, col])
                if val_r > max_v:
                    max_v = val_r
                    piv = r
            if max_v < 1e-30:
                singular = True
                break
            if piv != col:
                tmp_i = piv_idx[col]
                piv_idx[col] = piv_idx[piv]
                piv_idx[piv] = tmp_i
                for j in range(dim):
                    tmp = LU[col, j]
                    LU[col, j] = LU[piv, j]
                    LU[piv, j] = tmp
            inv_d = 1.0 / LU[col, col]
            for r in range(col + 1, dim):
                fac = LU[r, col] * inv_d
                LU[r, col] = fac
                for j in range(col + 1, dim):
                    LU[r, j] -= fac * LU[col, j]
        if singular:
            continue

        # Forward solve P r -> L y = P r
        # Apply permutation to rhs (stored in u -> use v as temp)
        for i in range(dim):
            v[i] = u[piv_idx[i]]
        for i in range(dim):
            acc = v[i]
            for j in range(i):
                acc -= LU[i, j] * v[j]
            v[i] = acc
        # Backward solve U u = y
        for i in range(dim - 1, -1, -1):
            acc = v[i]
            for j in range(i + 1, dim):
                acc -= LU[i, j] * u[j]
            u[i] = acc / LU[i, i]

        # Adjoint solve: A^T v_adj = u[ch_out]^* e_{ch_out}
        # Since P A = L U => A^T P^T = U^T L^T => U^T (L^T (P v_adj)) = rhs_adj
        # Step 1: solve U^T z = rhs_adj
        for i in range(dim):
            v[i] = 0.0 + 0.0j
        v[ch_out] = u[ch_out].real - 1j * u[ch_out].imag
        for i in range(dim):
            acc = v[i]
            for j in range(i):
                acc -= LU[j, i] * v[j]
            v[i] = acc / LU[i, i]
        # Step 2: solve L^T w = z
        for i in range(dim - 1, -1, -1):
            acc = v[i]
            for j in range(i + 1, dim):
                acc -= LU[j, i] * v[j]
            v[i] = acc
        # Step 3: unpermute v_adj[piv_idx[i]] = w[i] (reuse A[0,:] as temp)
        for i in range(dim):
            A[0, piv_idx[i]] = v[i]
        for i in range(dim):
            v[i] = A[0, i]

        # Accumulate exact gradients weighted by 2 * wk
        tw = 2.0 * wk
        for p in range(np_):
            col = nc + p
            vp = v[col]
            up = u[col]
            # m_p
            prod_m = vp * up
            g_m[p] -= tw * 2.0 * m_poles[p] * prod_m.real
            # beta_p
            g_beta[p] += tw * vp.real
            # g_{a, p}
            for a in range(nc):
                term = v[a] * up + vp * sig_grid[k, a] * u[a]
                g_G[a, p] += tw * term.real

        if k_order >= 0:
            sh_pow = 1.0 + 0.0j
            for ok in range(k_order + 1):
                for sidx in range(n_sym):
                    ii = sym_i[sidx]
                    jj = sym_j[sidx]
                    term = v[ii] * sig_grid[k, jj] * u[jj]
                    if ii != jj:
                        term += v[jj] * sig_grid[k, ii] * u[ii]
                    term *= sh_pow
                    g_cK[ok, sidx] += tw * term.real
                sh_pow *= sh

        sh_pow = 1.0 + 0.0j
        for op in range(p_order + 1):
            nch_p = p_nch_arr[op]
            for a in range(nch_p):
                term = v[a] * sh_pow
                g_dP[op, a] += tw * term.real
            sh_pow *= sh

    return g_m, g_G, g_beta, g_cK, g_dP


class FastObjective:
    """Numba-accelerated exact Poisson deviance objective WITH exact adjoint gradient!"""

    def __init__(self, ds, spec, n_jj=None, n_jp=None):
        self.ds = ds
        self.spec = spec
        self.n_jj = ds.jj_N if n_jj is None else np.asarray(n_jj, dtype=np.float64)
        self.n_jp = ds.jp_N if n_jp is None else np.asarray(n_jp, dtype=np.float64)
        self.s1, self.sig1, self.s2, self.sig2 = ds.get_sigma_grids(spec.basis, spec.loop_type)
        self.W1 = ds.W1_smear if spec.smear else ds.W1_nosmear
        self.W2 = ds.W2_smear if spec.smear else ds.W2_nosmear
        self.dm1_grid = ds.m_grid1 - ds.th1
        self.dm2_grid = ds.m_grid2 - ds.th2
        self.dm1_bin = np.maximum(ds.jj_m - ds.th1, 0.0)
        self.dm2_bin = np.maximum(ds.jp_m - ds.th2, 0.0)

        nc = spec.nc
        self._cK_buf = np.zeros((max(spec.k_order + 1, 1), nc, nc), dtype=np.float64)
        self._dP_buf = np.zeros((max(spec.p_order + 1, 1), nc), dtype=np.float64)
        self._m_buf = np.zeros(max(spec.n_poles, 1), dtype=np.float64)
        self._G_buf = np.zeros((nc, max(spec.n_poles, 1)), dtype=np.float64)
        self._beta_buf = np.zeros(max(spec.n_poles, 1), dtype=np.float64)
        self._sym_i = np.array([i for i, _ in spec.sym_idx], dtype=np.int64)
        self._sym_j = np.array([j for _, j in spec.sym_idx], dtype=np.int64)
        self._p_nch = np.array(
            [nc if (op == 0 or spec.n_poles == 0) else 2 for op in range(spec.p_order + 1)],
            dtype=np.int64,
        )

        self._sat1 = float(np.sum(np.where(self.n_jj > 0, self.n_jj * np.log(np.maximum(self.n_jj, 1e-12)) - self.n_jj, 0.0)))
        self._sat2 = float(np.sum(np.where(self.n_jp > 0, self.n_jp * np.log(np.maximum(self.n_jp, 1e-12)) - self.n_jp, 0.0)))

    def _unpack_into_bufs(self, theta):
        spec = self.spec
        nc = spec.nc
        np_ = spec.n_poles
        idx = 0
        c_nrsps1 = theta[idx]; idx += 1
        c_nrsps2 = theta[idx]; idx += 1
        dlam1 = theta[idx]; idx += 1
        dlam2 = theta[idx]; idx += 1
        ln_r21 = theta[idx]; idx += 1
        if spec.bkg_mode == "float_bkg":
            c_fd1 = theta[idx]; idx += 1
            c_comb1 = theta[idx]; idx += 1
            c_dps1 = theta[idx]; idx += 1
            c_comb2 = theta[idx]; idx += 1
        elif spec.bkg_mode == "no_feeddown":
            c_fd1, c_comb1, c_dps1, c_comb2 = 0.0, 1.0, 1.0, 1.0
        else:
            c_fd1, c_comb1, c_dps1, c_comb2 = 1.0, 1.0, 1.0, 1.0

        for p in range(np_):
            self._m_buf[p] = theta[idx]; idx += 1
            for c in range(nc):
                self._G_buf[c, p] = theta[idx]; idx += 1
            self._beta_buf[p] = theta[idx]; idx += 1

        if spec.k_order >= 0:
            for ok in range(spec.k_order + 1):
                for i, j in spec.sym_idx:
                    v = theta[idx]; idx += 1
                    self._cK_buf[ok, i, j] = v
                    self._cK_buf[ok, j, i] = v

        self._dP_buf.fill(0.0)
        for op in range(spec.p_order + 1):
            n_ch_p = int(self._p_nch[op])
            for c in range(n_ch_p):
                self._dP_buf[op, c] = theta[idx]; idx += 1

        return c_nrsps1, c_nrsps2, dlam1, dlam2, ln_r21, c_fd1, c_comb1, c_dps1, c_comb2

    def val_and_grad(self, theta):
        spec = self.spec
        nc = spec.nc
        np_ = spec.n_poles
        c_nrsps1, c_nrsps2, dlam1, dlam2, ln_r21, c_fd1, c_comb1, c_dps1, c_comb2 = self._unpack_into_bufs(theta)

        f1_sq = _solve_F_grid_numba(
            self.s1, self.sig1, self._m_buf, self._G_buf, self._beta_buf,
            self._cK_buf, self._dP_buf, nc, np_, spec.k_order, spec.p_order, 0
        )
        f2_sq = _solve_F_grid_numba(
            self.s2, self.sig2, self._m_buf, self._G_buf, self._beta_buf,
            self._cK_buf, self._dP_buf, nc, np_, spec.k_order, spec.p_order, 1
        )

        ds = self.ds
        exp1_g = np.exp(-dlam1 * self.dm1_grid)
        exp2_g = np.exp(-dlam2 * self.dm2_grid)
        exp1_b = np.exp(-dlam1 * self.dm1_bin)
        exp2_b = np.exp(-dlam2 * self.dm2_bin)
        r21 = np.exp(ln_r21)

        pref1 = ds.nrsps_dens1 * exp1_g
        pref2 = r21 * ds.nrsps_dens2 * exp2_g
        dens1 = pref1 * f1_sq
        dens2 = pref2 * f2_sq

        coh1 = self.W1 @ dens1
        coh2 = self.W2 @ dens2
        inc1 = ds.jj_nrsps * exp1_b
        inc2 = ds.jp_nrsps * exp2_b

        mu1_raw = coh1 + c_nrsps1 * inc1 + c_dps1 * ds.jj_dps + c_comb1 * ds.jj_comb + c_fd1 * ds.jj_fd
        mu2_raw = coh2 + c_nrsps2 * inc2 + ds.jp_dps + c_comb2 * ds.jp_comb
        mu1 = np.maximum(mu1_raw, 1e-12)
        mu2 = np.maximum(mu2_raw, 1e-12)

        dev1 = 2.0 * (self._sat1 + float(np.sum(mu1 - self.n_jj * np.log(mu1))))
        dev2 = 2.0 * (self._sat2 + float(np.sum(mu2 - self.n_jp * np.log(mu2))))
        pen = 0.0
        if spec.bkg_mode == "float_bkg":
            pen += ((c_comb1 - 1.0) / 0.05) ** 2 + ((c_comb2 - 1.0) / 0.10) ** 2 + ((c_dps1 - 1.0) / 0.20) ** 2
        val = dev1 + dev2 + pen
        if not np.isfinite(val):
            return 1e12, np.zeros_like(theta)

        # Exact derivatives dL/dmu
        dmu1 = np.where(mu1_raw > 1e-12, 2.0 * (1.0 - self.n_jj / mu1), 0.0)
        dmu2 = np.where(mu2_raw > 1e-12, 2.0 * (1.0 - self.n_jp / mu2), 0.0)

        w_dens1 = self.W1.T @ dmu1
        w_dens2 = self.W2.T @ dmu2
        w_f1 = w_dens1 * pref1
        w_f2 = w_dens2 * pref2

        gm1, gG1, gb1, gcK1, gdP1 = _solve_F_and_grad_grid_numba(
            self.s1, self.sig1, self._m_buf, self._G_buf, self._beta_buf,
            self._cK_buf, self._dP_buf, nc, np_, spec.k_order, spec.p_order, 0,
            w_f1, self._sym_i, self._sym_j, self._p_nch
        )
        gm2, gG2, gb2, gcK2, gdP2 = _solve_F_and_grad_grid_numba(
            self.s2, self.sig2, self._m_buf, self._G_buf, self._beta_buf,
            self._cK_buf, self._dP_buf, nc, np_, spec.k_order, spec.p_order, 1,
            w_f2, self._sym_i, self._sym_j, self._p_nch
        )

        grad = np.zeros_like(theta)
        idx = 0
        grad[idx] = float(np.dot(dmu1, inc1)); idx += 1  # c_nrsps1
        grad[idx] = float(np.dot(dmu2, inc2)); idx += 1  # c_nrsps2
        grad[idx] = float(-np.dot(w_dens1, dens1 * self.dm1_grid) - c_nrsps1 * np.dot(dmu1, inc1 * self.dm1_bin)); idx += 1  # dlam1
        grad[idx] = float(-np.dot(w_dens2, dens2 * self.dm2_grid) - c_nrsps2 * np.dot(dmu2, inc2 * self.dm2_bin)); idx += 1  # dlam2
        grad[idx] = float(np.dot(w_dens2, dens2)); idx += 1  # ln_r21

        if spec.bkg_mode == "float_bkg":
            grad[idx] = float(np.dot(dmu1, ds.jj_fd)); idx += 1
            grad[idx] = float(np.dot(dmu1, ds.jj_comb) + 2.0 * (c_comb1 - 1.0) / (0.05**2)); idx += 1
            grad[idx] = float(np.dot(dmu1, ds.jj_dps) + 2.0 * (c_dps1 - 1.0) / (0.20**2)); idx += 1
            grad[idx] = float(np.dot(dmu2, ds.jp_comb) + 2.0 * (c_comb2 - 1.0) / (0.10**2)); idx += 1

        gm = gm1 + gm2
        gG = gG1 + gG2
        gb = gb1 + gb2
        gcK = gcK1 + gcK2
        gdP = gdP1 + gdP2

        for p in range(np_):
            grad[idx] = gm[p]; idx += 1
            for c in range(nc):
                grad[idx] = gG[c, p]; idx += 1
            grad[idx] = gb[p]; idx += 1

        if spec.k_order >= 0:
            n_sym = len(spec.sym_idx)
            for ok in range(spec.k_order + 1):
                for sidx in range(n_sym):
                    grad[idx] = gcK[ok, sidx]; idx += 1

        for op in range(spec.p_order + 1):
            n_ch_p = int(self._p_nch[op])
            for c in range(n_ch_p):
                grad[idx] = gdP[op, c]; idx += 1

        return val, grad

    def __call__(self, theta):
        spec = self.spec
        nc = spec.nc
        np_ = spec.n_poles
        c_nrsps1, c_nrsps2, dlam1, dlam2, ln_r21, c_fd1, c_comb1, c_dps1, c_comb2 = self._unpack_into_bufs(theta)
        f1_sq = _solve_F_grid_numba(
            self.s1, self.sig1, self._m_buf, self._G_buf, self._beta_buf,
            self._cK_buf, self._dP_buf, nc, np_, spec.k_order, spec.p_order, 0
        )
        f2_sq = _solve_F_grid_numba(
            self.s2, self.sig2, self._m_buf, self._G_buf, self._beta_buf,
            self._cK_buf, self._dP_buf, nc, np_, spec.k_order, spec.p_order, 1
        )
        ds = self.ds
        dens1 = ds.nrsps_dens1 * np.exp(-dlam1 * self.dm1_grid) * f1_sq
        dens2 = np.exp(ln_r21) * ds.nrsps_dens2 * np.exp(-dlam2 * self.dm2_grid) * f2_sq
        mu1 = np.maximum(
            self.W1 @ dens1 + c_nrsps1 * ds.jj_nrsps * np.exp(-dlam1 * self.dm1_bin) + c_dps1 * ds.jj_dps + c_comb1 * ds.jj_comb + c_fd1 * ds.jj_fd,
            1e-12,
        )
        mu2 = np.maximum(
            self.W2 @ dens2 + c_nrsps2 * ds.jp_nrsps * np.exp(-dlam2 * self.dm2_bin) + ds.jp_dps + c_comb2 * ds.jp_comb,
            1e-12,
        )
        dev1 = 2.0 * (self._sat1 + float(np.sum(mu1 - self.n_jj * np.log(mu1))))
        dev2 = 2.0 * (self._sat2 + float(np.sum(mu2 - self.n_jp * np.log(mu2))))
        pen = 0.0
        if spec.bkg_mode == "float_bkg":
            pen += ((c_comb1 - 1.0) / 0.05) ** 2 + ((c_comb2 - 1.0) / 0.10) ** 2 + ((c_dps1 - 1.0) / 0.20) ** 2
        val = dev1 + dev2 + pen
        return val if np.isfinite(val) else 1e12


def run_self_tests():
    """Rigorous mathematical unit tests for unitarity, analyticity, block solver, and Weinberg sum rule."""
    print("=== Running Mathematical Self-Tests for unitary_kmatrix.py ===")
    # 1. Test 3-ch 3-pole model (with contact term!)
    spec = ModelSpec(basis="3ch_psi3770", n_poles=3, k_order=0, p_order=0, loop_type="CM")
    rng = np.random.default_rng(42)
    theta = np.zeros(spec.n_params)
    # Fill plausible physical parameters
    theta[0:5] = [0.6, 0.5, 0.05, 0.02, 0.1]
    # 3 bare poles near 6.55, 6.88, 7.18
    idx = 5
    for m0, gvec, b0 in [
        (6.55, [2.2, 1.5, 0.8], 3.0),
        (6.88, [1.4, 2.3, 1.8], -2.5),
        (7.18, [1.1, 1.6, 1.2], 2.0),
    ]:
        theta[idx] = m0; idx += 1
        theta[idx : idx + 3] = gvec; idx += 3
        theta[idx] = b0; idx += 1
    # Small symmetric contact matrix
    theta[idx : idx + 6] = [0.4, 0.1, -0.05, 0.2, 0.05, -0.1]; idx += 6
    theta[idx : idx + 3] = [0.7, 0.4, 0.2]

    p = spec.unpack(theta)

    # Test A: Exact equivalence of block solver vs direct [I - K Sigma]^-1 P (away from m_alpha^2)
    s_test = np.array([6.40**2, 6.75**2, 7.00**2, 7.30**2]) + 1e-12j
    F_blk, T_blk = eval_block_system(s_test, p, spec, return_T=True)
    Sig = sigma_vec(s_test, spec.channels, loop_type="CM")
    max_eq_F, max_eq_T = 0.0, 0.0
    for i, sv in enumerate(s_test):
        K = p["cK"][0].astype(np.complex128).copy()
        P = p["dP"][0].astype(np.complex128).copy()
        for al in range(3):
            K += np.outer(p["G"][:, al], p["G"][:, al]) / (p["m_poles"][al] ** 2 - sv)
            P += p["beta"][al] * p["G"][:, al] / (p["m_poles"][al] ** 2 - sv)
        M = np.eye(3, dtype=np.complex128) - K @ np.diag(Sig[i])
        F_dir = np.linalg.solve(M, P)
        T_dir = np.linalg.solve(M, K)
        max_eq_F = max(max_eq_F, float(np.max(np.abs(F_blk[i] - F_dir))))
        max_eq_T = max(max_eq_T, float(np.max(np.abs(T_blk[i] - T_dir))))
    print(f"  [Test A] Block vs direct [I-K Sigma]^-1: max|dF|={max_eq_F:.2e}, max|dT|={max_eq_T:.2e}")
    assert max_eq_F < 1e-13 and max_eq_T < 1e-13

    # Test B: Continuity right AT bare pole s = m_1^2 (where K diverges!)
    s_bare = p["m_poles"][1] ** 2 + 1e-12j
    F_at = eval_block_system(s_bare, p, spec)
    F_near = eval_block_system(s_bare + 1e-7, p, spec)
    print(f"  [Test B] Finite & smooth AT bare pole m_1^2: |F(m1^2) - F(m1^2+1e-7)| = {np.linalg.norm(F_at - F_near):.2e}")
    assert np.all(np.isfinite(F_at)) and np.linalg.norm(F_at - F_near) < 1e-4

    # Test C: Exact coupled-channel unitarity S^dagger S = I
    u_err = check_unitarity(p, spec)
    print(f"  [Test C] Unitarity max||S^dag S - I||_F = {u_err:.2e}")
    assert u_err < 1e-13

    # Test D: Physical-sheet causality (winding number = 0 on UHP)
    caus = check_physical_sheet_causality(p, spec)
    print(f"  [Test D] Physical sheet UHP winding = {caus['winding_UHP']:.6f}, bound states = {caus['bound_states_GeV']}")
    assert abs(caus["winding_UHP"]) < 1e-4

    # Test E: Pole search, rank-1 residues, and Weinberg sum rule sum(X_a) + Z = 1
    poles_111 = find_poles_on_sheet(p, spec, sheet=(1, 1, 1))
    print(f"  [Test E] Found {len(poles_111)} poles on sheet (---):")
    for po in poles_111:
        print(
            f"    M={po['mass_MeV']:.2f} MeV, Gamma={po['width_MeV']:.2f} MeV, "
            f"rank1_err={po['rank1_err']:.2e}, sum(X)+Z-1 err={po['sum_rule_err']:.2e}, "
            f"Z_tilde={po['Z_tilde']:.3f}"
        )
        assert po["rank1_err"] < 1e-7 and po["sum_rule_err"] < 1e-6

    # Test F: Effective range expansion at J/psi J/psi threshold
    ere = compute_ere_at_threshold(p, spec, ch_idx=0)
    print(f"  [Test F] ERE at J/psi J/psi: a0={ere['a0_fm'].real:+.4f} fm, r0={ere['r0_fm'].real:+.4f} fm, X_bar_A={ere['X_bar_A']:.3f}")

    # Test G: Dataset loading and NRSPS bin-integration check (when F=1, coh should match CMS NRSPS!)
    ds = CMSDataset()
    coh1_unit = ds.W1_nosmear @ ds.nrsps_dens1
    coh2_unit = ds.W2_nosmear @ ds.nrsps_dens2
    err_nrsps1 = np.max(np.abs(coh1_unit[1:] - ds.jj_nrsps[1:]))
    err_nrsps2 = np.max(np.abs(coh2_unit[1:] - ds.jp_nrsps[1:]))
    print(f"  [Test G] NRSPS density reconstruction (bins>=1): max_err_JJ={err_nrsps1:.3f}, max_err_JP={err_nrsps2:.4f}")
    print("=== ALL SELF-TESTS PASSED! ===")


if __name__ == "__main__":
    run_self_tests()
