#!/usr/bin/env python3
"""
Strictly unitary, analytic coupled-channel N/D K-matrix, CDD, and Bonn-Gatchina-hybrid
partial-wave amplitudes for BESIII radiative J/psi -> gamma pi0 pi0, gamma K_S K_S
and pi-pi scattering (PC-002363).

Exact Chew-Mandelstam dispersive loop for rhoN^J(s') = (2p)^(2J+1) / (s' + sL)^(J+1):
  I^J(s) = (s / pi) * int_{4m^2}^inf ds' [ (s' - 4m^2)^(J+1/2) / (s' + sL)^(J+1) ] / (s' * (s' - s - i0))
Derived in closed algebraic form via Cauchy's residue theorem in x = sqrt(s' - 4m^2):
  a = 2m,  c = sqrt(4m^2 + sL),  b_I(s) = sqrt(4m^2 - s) [with b_I(x+i0) = -i*2p for x > 4m^2],
  b_II(s) = -b_I(s) on the unphysical sheet (exact analytic continuation across the cut).
  J = 0:  I^0(s) = (a - b) / ((a + c)(b + c))
  J = 2:  I^2(s) = (a - b) * (h + c*h' + (c/8)*(c*h'' - h')),  h(c) = 1/((a+c)(b+c)).
"""
import numpy as np
from numba import njit
from scipy.optimize import root

# Physical hadron masses (GeV) matching BESIII / JPAC 2110.00027
M_PI0 = 0.1349768
M_KS  = 0.497611
M_ETA = 0.547862
M_RHO = 0.762       # effective 4pi/rhorho channel mass used in Rodas et al. 2110.00027 Sec. V
M_JPSI = 3.096900


@njit(cache=True)
def cm_loop_scalar(s, m, J, sL, sheet):
    """Exact closed-form Chew-Mandelstam dispersive loop I^J(s; m, sL) on sheet (+1 or -1)."""
    th = 4.0 * m * m
    a = 2.0 * m
    c = np.sqrt(th + sL)
    if s.imag == 0.0 and s.real > th:
        b = sheet * (-1j * np.sqrt(s.real - th))
    else:
        b = sheet * np.sqrt(th - s)
    A = a + c
    B = b + c
    h = 1.0 / (A * B)
    if J == 0:
        return (a - b) * h
    hp = -h * (1.0 / A + 1.0 / B)
    hpp = 2.0 * h * (1.0 / (A * A) + 1.0 / (A * B) + 1.0 / (B * B))
    return (a - b) * (h + c * hp + 0.125 * c * (c * hpp - hp))


@njit(cache=True)
def cm_loop_real_array(ss, m, J, sL):
    """Vectorized exact Chew-Mandelstam loop along physical real axis s + i0+."""
    n = len(ss)
    out = np.empty(n, dtype=np.complex128)
    for i in range(n):
        out[i] = cm_loop_scalar(complex(ss[i], 0.0), m, J, sL, 1)
    return out


def cm_loop_quadrature(s, m, J, sL, n_gl=64):
    """Numerical Gauss-Legendre quadrature of I^J(s) for independent convergence verification."""
    th = 4.0 * m * m
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    if s.imag == 0.0 and s.real > th:
        # Exact principal-value subtraction along real axis
        vs = 0.5 * (gl_x + 1.0)
        ws = 0.5 * gl_w
        sp = th / (1.0 - vs * vs)
        jac = (2.0 * vs / (1.0 - vs * vs)) * ws
        r_sp = ((np.sqrt(sp - th)) ** (2 * J + 1)) / ((sp + sL) ** (J + 1))
        r_s = ((np.sqrt(s.real - th)) ** (2 * J + 1)) / ((s.real + sL) ** (J + 1))
        re_v = (s.real / np.pi) * np.sum(jac * (r_sp - r_s) / (sp - s.real)) - (r_s / np.pi) * np.log((s.real - th) / th)
        return re_v + 1j * r_s
    sr = s.real
    if sr > th * 1.001:
        v0 = np.sqrt(1.0 - th / sr)
        vs = np.concatenate([0.5 * v0 * (gl_x + 1.0), v0 + 0.5 * (1.0 - v0) * (gl_x + 1.0)])
        ws = np.concatenate([0.5 * v0 * gl_w, 0.5 * (1.0 - v0) * gl_w])
    else:
        vs = 0.5 * (gl_x + 1.0)
        ws = 0.5 * gl_w
    sp = th / (1.0 - vs * vs)
    jac = (2.0 * vs / (1.0 - vs * vs)) * ws
    r_sp = ((np.sqrt(sp - th)) ** (2 * J + 1)) / ((sp + sL) ** (J + 1))
    return (s / np.pi) * np.sum(jac * r_sp / (sp - s))


@njit(cache=True)
def rhoN_val(s, m, J, sL):
    """Phase-space x barrier factor rhoN^J(s) = Im I^J(s + i0+) for s > 4m^2."""
    th = 4.0 * m * m
    if s <= th:
        return 0.0
    q = np.sqrt(s - th)
    return (q ** (2 * J + 1)) / ((s + sL) ** (J + 1))


@njit(cache=True)
def eval_K_matrix(s, g, m2, c0, c1, c2, n_bg):
    """Symmetric K-matrix K(s) = sum_R g_R g_R^T / (m_R^2 - s) + c0 + c1*s + c2*s^2."""
    nch = g.shape[1]
    npol = g.shape[0]
    K = np.zeros((nch, nch), dtype=np.complex128)
    for i in range(nch):
        for j in range(nch):
            v = 0.0 + 0.0j
            if n_bg >= 0:
                v += c0[i, j]
            if n_bg >= 1:
                v += c1[i, j] * s
            if n_bg >= 2:
                v += c2[i, j] * s * s
            K[i, j] = v
    for r in range(npol):
        denom = m2[r] - s
        if abs(denom) < 1e-13:
            denom = 1e-13 + 0.0j
        for i in range(nch):
            gi = g[r, i]
            for j in range(nch):
                K[i, j] += gi * g[r, j] / denom
    return K


@njit(cache=True)
def _inv_small(A):
    """Fast exact analytic inverse for 2x2 and 3x3 complex matrices, falling back to LAPACK for >=4."""
    n = A.shape[0]
    if n == 2:
        inv = np.empty((2, 2), dtype=np.complex128)
        det = A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]
        inv_det = 1.0 / det
        inv[0, 0] =  A[1, 1] * inv_det
        inv[0, 1] = -A[0, 1] * inv_det
        inv[1, 0] = -A[1, 0] * inv_det
        inv[1, 1] =  A[0, 0] * inv_det
        return inv
    if n == 3:
        inv = np.empty((3, 3), dtype=np.complex128)
        a00, a01, a02 = A[0, 0], A[0, 1], A[0, 2]
        a10, a11, a12 = A[1, 0], A[1, 1], A[1, 2]
        a20, a21, a22 = A[2, 0], A[2, 1], A[2, 2]
        c00 = a11 * a22 - a12 * a21
        c01 = a12 * a20 - a10 * a22
        c02 = a10 * a21 - a11 * a20
        det = a00 * c00 + a01 * c01 + a02 * c02
        inv_det = 1.0 / det
        inv[0, 0] = c00 * inv_det
        inv[1, 0] = c01 * inv_det
        inv[2, 0] = c02 * inv_det
        inv[0, 1] = (a02 * a21 - a01 * a22) * inv_det
        inv[1, 1] = (a00 * a22 - a02 * a20) * inv_det
        inv[2, 1] = (a01 * a20 - a00 * a21) * inv_det
        inv[0, 2] = (a01 * a12 - a02 * a11) * inv_det
        inv[1, 2] = (a02 * a10 - a00 * a12) * inv_det
        inv[2, 2] = (a00 * a11 - a01 * a10) * inv_det
        return inv
    return np.linalg.inv(A)


@njit(cache=True)
def eval_T_and_a_kmatrix(ss, I_loop, w_arr, g, m2, c0, c1, c2, n_bg, a_num, Egam, p_bar, J_power):
    """
    Evaluate scattering T(s) = K(s) [I - I_loop(s) K(s)]^{-1} and radiative amplitudes
    a_i(s) = Egam * p_i^J * sum_{k=0}^{n_num_ch-1} n_k(w) [D(s)^{-1}]_{ki} for i = 0 (pi pi), 1 (K Kbar).
    Supports n_num_ch = 2 (JPAC convention) or n_num_ch = nch (general P-vector).
    """
    npts = len(ss)
    nch = g.shape[1]
    n_num_ch = a_num.shape[0]
    n_ord = a_num.shape[1]
    a_out = np.empty((2, npts), dtype=np.complex128)
    T00_out = np.empty(npts, dtype=np.complex128)

    for idx in range(npts):
        s = complex(ss[idx], 0.0)
        K = eval_K_matrix(s, g, m2, c0, c1, c2, n_bg)
        A = np.eye(nch, dtype=np.complex128)
        for i in range(nch):
            for j in range(nch):
                A[i, j] -= K[i, j] * I_loop[j, idx]
        if nch <= 3:
            Ainv = _inv_small(A)
            T = np.zeros((nch, 2), dtype=np.complex128)
            for i in range(nch):
                for k in range(nch):
                    aik = Ainv[i, k]
                    T[i, 0] += aik * K[k, 0]
                    T[i, 1] += aik * K[k, 1]
        else:
            Tfull = np.linalg.solve(A, K)
            T = Tfull[:, :2]
        T00_out[idx] = T[0, 0]

        w = w_arr[idx]
        Tcheb = np.empty(n_ord, dtype=np.float64)
        Tcheb[0] = 1.0
        if n_ord > 1:
            Tcheb[1] = w
        for k in range(2, n_ord):
            Tcheb[k] = 2.0 * w * Tcheb[k - 1] - Tcheb[k - 2]

        v0 = 0.0 + 0.0j
        v1 = 0.0 + 0.0j
        for c in range(n_num_ch):
            nc = 0.0
            for k in range(n_ord):
                nc += a_num[c, k] * Tcheb[k]
            v0 += nc * T[c, 0]
            v1 += nc * T[c, 1]

        eg = Egam[idx]
        if J_power == 0:
            a_out[0, idx] = eg * v0
            a_out[1, idx] = eg * v1
        else:
            a_out[0, idx] = eg * (p_bar[0, idx] ** J_power) * v0
            a_out[1, idx] = eg * (p_bar[1, idx] ** J_power) * v1

    return a_out, T00_out


@njit(cache=True)
def eval_T_and_a_cdd(ss, I_loop, w_arr, g, m2, C0, L1, a_num, Egam):
    """
    Strictly causal S-wave CDD parameterization (Herglotz theorem):
      D(s) = C0 - C1 * s - sum_R g_R g_R^T / (m_R^2 - s) - I_loop(s),
    where C0 is an arbitrary real symmetric matrix and C1 = L1 @ L1^T (PSD) guarantees
    Im(v^dag D(s) v) < 0 for all Im(s) > 0, rigorously forbidding complex 1st-sheet poles
    on C \\ R (real-axis zeros for s < 4m_pi^2 are checked explicitly post-fit).
    """
    npts = len(ss)
    nch = g.shape[1]
    npol = g.shape[0]
    n_num_ch = a_num.shape[0]
    n_ord = a_num.shape[1]
    C1 = np.zeros((nch, nch), dtype=np.float64)
    for i in range(nch):
        for j in range(nch):
            acc = 0.0
            for k in range(nch):
                acc += L1[i, k] * L1[j, k]
            C1[i, j] = acc
    a_out = np.empty((2, npts), dtype=np.complex128)
    T00_out = np.empty(npts, dtype=np.complex128)

    for idx in range(npts):
        s = ss[idx]
        D = np.empty((nch, nch), dtype=np.complex128)
        for i in range(nch):
            for j in range(nch):
                D[i, j] = C0[i, j] - C1[i, j] * s
            D[i, i] -= I_loop[i, idx]
        for r in range(npol):
            denom = m2[r] - s
            if abs(denom) < 1e-13:
                denom = 1e-13
            for i in range(nch):
                gi = g[r, i]
                for j in range(nch):
                    D[i, j] -= gi * g[r, j] / denom
        T = _inv_small(D)
        T00_out[idx] = T[0, 0]

        w = w_arr[idx]
        Tcheb = np.empty(n_ord, dtype=np.float64)
        Tcheb[0] = 1.0
        if n_ord > 1:
            Tcheb[1] = w
        for k in range(2, n_ord):
            Tcheb[k] = 2.0 * w * Tcheb[k - 1] - Tcheb[k - 2]

        v0 = 0.0 + 0.0j
        v1 = 0.0 + 0.0j
        for c in range(n_num_ch):
            nc = 0.0
            for k in range(n_ord):
                nc += a_num[c, k] * Tcheb[k]
            v0 += nc * T[c, 0]
            v1 += nc * T[c, 1]
        a_out[0, idx] = Egam[idx] * v0
        a_out[1, idx] = Egam[idx] * v1

    return a_out, T00_out


def check_unitarity(ss, masses, Js, sL, g, m2, c0, c1, c2, n_bg):
    """Verify exact S-matrix unitarity S^dagger S = I across all open channels."""
    nch = len(masses)
    I_loop = np.array([cm_loop_real_array(ss, masses[k], Js[k], sL) for k in range(nch)])
    max_err = 0.0
    for idx, s in enumerate(ss):
        K = eval_K_matrix(complex(s, 0.0), g, m2, c0, c1, c2, n_bg)
        A = np.eye(nch, dtype=np.complex128) - K @ np.diag(I_loop[:, idx])
        T = np.linalg.solve(A, K)
        open_idx = [k for k in range(nch) if s > 4.0 * masses[k] ** 2]
        if not open_idx:
            continue
        r = np.array([np.sqrt(rhoN_val(s, masses[k], Js[k], sL)) for k in open_idx])
        T_op = T[np.ix_(open_idx, open_idx)]
        S_op = np.eye(len(open_idx), dtype=np.complex128) + 2j * np.outer(r, r) * T_op
        err = np.max(np.abs(S_op.conj().T @ S_op - np.eye(len(open_idx))))
        if err > max_err:
            max_err = float(err)
    return max_err


def det_A_complex_kmatrix(s, masses, Js, sL, sheets, g, m2, c0, c1, c2, n_bg):
    """Evaluate det(I - K(s) I_loop(s)) at complex s without inverting A."""
    nch = len(masses)
    K = eval_K_matrix(complex(s), g, m2, c0, c1, c2, n_bg)
    I_vec = np.array([cm_loop_scalar(complex(s), masses[k], Js[k], sL, sheets[k]) for k in range(nch)])
    A = np.eye(nch, dtype=np.complex128) - K @ np.diag(I_vec)
    return complex(np.linalg.det(A))


def eval_T_complex_kmatrix(s, masses, Js, sL, sheets, g, m2, c0, c1, c2, n_bg):
    """Evaluate T(s) = [K(s)^{-1} - I(s)]^{-1} at complex s on arbitrary Riemann sheet."""
    nch = len(masses)
    K = eval_K_matrix(complex(s), g, m2, c0, c1, c2, n_bg)
    I_vec = np.array([cm_loop_scalar(complex(s), masses[k], Js[k], sL, sheets[k]) for k in range(nch)])
    A = np.eye(nch, dtype=np.complex128) - K @ np.diag(I_vec)
    return np.linalg.solve(A, K), complex(np.linalg.det(A))


@njit(cache=True)
def eval_bonn_gatchina_hybrid(ss, I_loop, w_arr, g, m2, c0, c1, c2, n_bg, a_num, Egam,
                              bw_M, bw_G, bw_re, bw_im):
    """
    Bonn-Gatchina-style hybrid amplitude (cf. Sarantsev et al. 2103.09680 Eqs. (2), (15)):
    strictly unitary Chew-Mandelstam P-vector K-matrix for low-mass poles (<1.9 GeV)
    plus a coherent sum of non-unitary relativistic Breit-Wigners above 1.9 GeV:
      a_i(s) = a_i^{unitary}(s) + Egam(s) * sum_b (bw_re[b,i] + i*bw_im[b,i]) / (M_b^2 - s - i*M_b*G_b).
    """
    p_dummy = np.ones((2, len(ss)), dtype=np.float64)
    a_out, T00_out = eval_T_and_a_kmatrix(ss, I_loop, w_arr, g, m2, c0, c1, c2, n_bg,
                                          a_num, Egam, p_dummy, 0)
    nbw = len(bw_M)
    for idx in range(len(ss)):
        s = ss[idx]
        eg = Egam[idx]
        for b in range(nbw):
            denom = complex(bw_M[b] * bw_M[b] - s, -bw_M[b] * bw_G[b])
            a_out[0, idx] += eg * complex(bw_re[b, 0], bw_im[b, 0]) / denom
            a_out[1, idx] += eg * complex(bw_re[b, 1], bw_im[b, 1]) / denom
    return a_out, T00_out


def pipi_scattering_observables(ss, T00, m_pi=M_PI0, J=0, sL=0.0, anchor_deg=None):
    """
    Compute exact elastic pi-pi scattering phase shift delta(s) [deg] and inelasticity eta(s)
    from S_00(s) = 1 + 2i * rhoN_pipi(s) * T_00(s) = eta(s) * exp(2i * delta(s)).
    Unwraps 2*delta continuously and aligns the global k*180 deg offset at ss[0] if anchor_deg is given.
    """
    rhos = np.array([rhoN_val(float(s), m_pi, J, sL) for s in ss])
    S00 = 1.0 + 2j * rhos * T00
    eta = np.abs(S00)
    two_delta = np.unwrap(np.angle(S00))
    delta_deg = np.degrees(0.5 * two_delta)
    if anchor_deg is not None:
        shift = 180.0 * np.round((anchor_deg - delta_deg[0]) / 180.0)
        delta_deg = delta_deg + shift
    return delta_deg, eta, S00


def eval_D_complex_cdd(s, masses, Js, sL, sheets, g, m2, C0, L1):
    """Evaluate D(s) = C0 - C1*s - sum g_R g_R^T/(m_R^2 - s) - I(s) for CDD at complex s."""
    nch = len(masses)
    C1 = L1 @ L1.T
    D = C0 - C1 * complex(s)
    for r in range(g.shape[0]):
        denom = m2[r] - complex(s)
        if abs(denom) < 1e-13:
            denom = 1e-13 + 0.0j
        D = D - np.outer(g[r], g[r]) / denom
    for k in range(nch):
        D[k, k] -= cm_loop_scalar(complex(s), masses[k], Js[k], sL, sheets[k])
    return D


def count_first_sheet_poles(masses, Js, sL, g, m2, c0, c1, c2, n_bg,
                            re_range=(1.0, 2.5), im_range=(0.01, 0.50), n_edge=120,
                            is_cdd=False, L0=None, L1=None):
    """
    Verify absence of spurious 1st-sheet poles in the upper half w-plane (Re w in re_range,
    Im w in im_range) via the Cauchy argument principle (winding number of det(I - K I_I)
    or det(D_CDD) around the contour; all bare poles lie on the real axis so 0 inside).
    """
    sheets = tuple([1] * len(masses))
    r0, r1 = re_range
    i0, i1 = im_range
    t = np.linspace(0.0, 1.0, n_edge, endpoint=False)
    ws = np.concatenate([
        r0 + (r1 - r0) * t + 1j * i0,
        r1 + 1j * (i0 + (i1 - i0) * t),
        r1 - (r1 - r0) * t + 1j * i1,
        r0 + 1j * (i1 - (i1 - i0) * t),
    ])
    dets = np.empty(len(ws), dtype=np.complex128)
    for idx, w in enumerate(ws):
        if is_cdd:
            dets[idx] = complex(np.linalg.det(eval_D_complex_cdd(w * w, masses, Js, sL, sheets, g, m2, L0, L1)))
        else:
            dets[idx] = det_A_complex_kmatrix(w * w, masses, Js, sL, sheets, g, m2, c0, c1, c2, n_bg)
    dphi = np.angle(np.roll(dets, -1) / dets)
    winding = np.sum(dphi) / (2.0 * np.pi)
    return float(winding)


def find_poles_and_residues(masses, Js, sL, g, m2, c0, c1, c2, n_bg, a_num, w_mode,
                            re_grid=None, im_grid=None, sheet_mode="proximal",
                            is_cdd=False, L0=None, L1=None, J_power=0):
    """
    Find all resonant poles on proximal unphysical Riemann sheet(s) in w = M - i*Gamma/2
    and extract exact factorized hadronic couplings g_{R,i} and radiative production coupling
    g_{gamma,R} via Cauchy contour integration around s_p.
    """
    nch = len(masses)
    if re_grid is None:
        re_grid = np.linspace(1.10, 2.55, 30)
    if im_grid is None:
        im_grid = np.linspace(-0.02, -0.35, 11)

    def get_sheets(M):
        if sheet_mode == "proximal":
            return tuple([-1 if M > 2.0 * masses[k] else 1 for k in range(nch)])
        return sheet_mode

    def det_at_w(w, sheets):
        s = w * w
        if is_cdd:
            D = eval_D_complex_cdd(s, masses, Js, sL, sheets, g, m2, L0, L1)
            return complex(np.linalg.det(D))
        return det_A_complex_kmatrix(s, masses, Js, sL, sheets, g, m2, c0, c1, c2, n_bg)

    sheet_windows = []
    th_ms = sorted([2.0 * m for m in masses if 1.0 < 2.0 * m < 2.55])
    edges = [1.05] + th_ms + [2.60]
    for a, b in zip(edges[:-1], edges[1:]):
        mid = 0.5 * (a + b)
        sheet_windows.append((a, b, get_sheets(mid)))

    found = []
    for a, b, sheets in sheet_windows:
        r_pts = re_grid[(re_grid >= a - 0.05) & (re_grid <= b + 0.05)]
        for rw in r_pts:
            for iw in im_grid:
                def f(xy):
                    try:
                        v = det_at_w(complex(xy[0], xy[1]), sheets)
                        if not (np.isfinite(v.real) and np.isfinite(v.imag)):
                            return [1e10, 1e10]
                        return [v.real, v.imag]
                    except Exception:
                        return [1e10, 1e10]
                sol = root(f, [rw, iw], method="hybr", tol=1e-12)
                if not sol.success:
                    continue
                wr, wi = sol.x[0], sol.x[1]
                if not (a <= wr <= b and -0.45 <= wi <= -0.003):
                    continue
                val = abs(det_at_w(complex(wr, wi), sheets))
                if val > 1e-8:
                    continue
                w_p = complex(wr, wi)
                if any(abs(w_p - fp["w"]) < 0.005 for fp in found):
                    continue
                sp = w_p * w_p
                eps = 1e-5
                n_circ = 32
                thetas = np.linspace(0.0, 2.0 * np.pi, n_circ, endpoint=False)
                R_T = np.zeros((nch, nch), dtype=np.complex128)
                R_a = np.zeros(2, dtype=np.complex128)
                smin, smax = 1.0, 6.25
                wp0 = 1.0 / 2.0
                wp1 = 6.25 / 7.25
                ok_circ = True
                for th_c in thetas:
                    ds = eps * np.exp(1j * th_c)
                    s_c = sp + ds
                    try:
                        if is_cdd:
                            T_c = np.linalg.inv(eval_D_complex_cdd(s_c, masses, Js, sL, sheets, g, m2, L0, L1))
                        else:
                            T_c, _ = eval_T_complex_kmatrix(s_c, masses, Js, sL, sheets, g, m2, c0, c1, c2, n_bg)
                    except np.linalg.LinAlgError:
                        ok_circ = False
                        break
                    R_T += (-T_c * ds) / n_circ
                    if w_mode == "pole":
                        wc = s_c / (s_c + 1.0)
                    elif w_mode == "scaled":
                        wc = 2.0 * (s_c - smin) / (smax - smin) - 1.0
                    else:
                        wc = 2.0 * (s_c / (s_c + 1.0) - wp0) / (wp1 - wp0) - 1.0
                    n_num_ch = a_num.shape[0]
                    n_ord = a_num.shape[1]
                    Tc = [1.0 + 0j, wc]
                    for k in range(2, n_ord):
                        Tc.append(2.0 * wc * Tc[-1] - Tc[-2])
                    eg = (M_JPSI ** 2 - s_c) / (2.0 * np.sqrt(s_c))
                    p0 = 0.5 * np.sqrt(s_c - 4.0 * masses[0] ** 2)
                    p1 = 0.5 * np.sqrt(s_c - 4.0 * masses[1] ** 2)
                    pf0 = (p0 ** J_power) if J_power > 0 else 1.0
                    pf1 = (p1 ** J_power) if J_power > 0 else 1.0
                    v0_c = 0.0 + 0.0j
                    v1_c = 0.0 + 0.0j
                    for c in range(n_num_ch):
                        nc = sum(a_num[c, k] * Tc[k] for k in range(n_ord))
                        v0_c += nc * T_c[c, 0]
                        v1_c += nc * T_c[c, 1]
                    a0_c = eg * pf0 * v0_c
                    a1_c = eg * pf1 * v1_c
                    R_a[0] += (-a0_c * ds) / n_circ
                    R_a[1] += (-a1_c * ds) / n_circ
                if not ok_circ:
                    continue

                idx_max = int(np.argmax(np.abs(np.diag(R_T))))
                g_max = np.sqrt(R_T[idx_max, idx_max])
                g_vec = R_T[:, idx_max] / g_max
                rank1_err = float(np.linalg.norm(R_T - np.outer(g_vec, g_vec)) / (np.linalg.norm(R_T) + 1e-30))
                # Physical barrier-dressed couplings g_phys_i = g_vec_i * sqrt(rhoN_i(s_p) / rho_i(s_p))
                # For J=0: rhoN_i = 2p_i/(s+sL), rho_i = 2p_i/sqrt(s), so sqrt(rhoN_i/rho_i) = (s^0.25)/sqrt(s+sL)
                # Notice that this factor is IDENTICAL for all channels i in J=0!!
                # Therefore |g_{K}/g_{pi}| is 100% independent of sL!
                p0_p = 0.5 * np.sqrt(sp - 4.0 * masses[0] ** 2)
                p1_p = 0.5 * np.sqrt(sp - 4.0 * masses[1] ** 2)
                pf0_p = (p0_p ** J_power) if J_power > 0 else 1.0
                pf1_p = (p1_p ** J_power) if J_power > 0 else 1.0
                g_gam_0 = R_a[0] / (pf0_p * g_vec[0]) if abs(g_vec[0]) > 1e-10 else np.nan
                g_gam_1 = R_a[1] / (pf1_p * g_vec[1]) if abs(g_vec[1]) > 1e-10 else np.nan
                fac_err = float(abs(g_gam_0 - g_gam_1) / (abs(g_gam_0) + abs(g_gam_1) + 1e-30))
                g_gam = g_gam_0 if abs(g_vec[0]) >= abs(g_vec[1]) else g_gam_1

                found.append({
                    "w": w_p,
                    "M_MeV": float(wr * 1000.0),
                    "Gamma_MeV": float(-2.0 * wi * 1000.0),
                    "sheets": sheets,
                    "g_had": g_vec,
                    "p_rad": R_a,
                    "g_gamma": g_gam,
                    "rank1_err": rank1_err,
                    "factorization_err": fac_err,
                })
    found.sort(key=lambda x: x["M_MeV"])
    return found


def omega_array(ss, w_mode):
    smin, smax = 1.0, 6.25
    if w_mode == "pole":
        return ss / (ss + 1.0)
    elif w_mode == "scaled":
        return 2.0 * (ss - smin) / (smax - smin) - 1.0
    elif w_mode == "pole+scaled":
        wp = ss / (ss + 1.0)
        return 2.0 * (wp - 1.0 / 2.0) / (6.25 / 7.25 - 1.0 / 2.0) - 1.0
    raise ValueError(f"Unknown w_mode: {w_mode}")
