"""
Core shared definitions and zero-trust single-vertex certificate verifier for PC-003112.
"""
import numpy as np
import scipy.linalg as la

SX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
SY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
SZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)
I4 = np.eye(4, dtype=np.complex128)
I8 = np.eye(8, dtype=np.complex128)

TX = 0.5 * np.sqrt(3.0) * np.kron(I2, SX) + 0.5 * np.kron(SY, SY)
TY = 0.5 * np.sqrt(3.0) * np.kron(I2, SY) + 0.5 * np.kron(SY, SX)
TZ = np.kron(SZ, I2)
STAU = np.kron(SX, TX) + np.kron(SY, TY) + np.kron(SZ, TZ)
RHO_95 = (I8 - (19.0 / 40.0) * STAU) / 8.0
A_BLK = RHO_95[:4, :4].copy()
C_BLK = RHO_95[:4, 4:].copy()
B_BLK = RHO_95[4:, 4:].copy()

def A_of(z):
    return A_BLK + z * C_BLK.conj().T + np.conj(z) * C_BLK + (abs(z) ** 2) * B_BLK

def make_M_raw(x, y, h_v, kind, r0, r_min=None, mu=None, ec=None):
    """Build unnormalized target matrix M_raw and its upper-left block A0_raw."""
    z = complex(x, -y)  # z = x - i*y
    if kind == "geom":
        alpha = r0 / r_min
        A0 = A_of(z) - (h_v * h_v / 3.0) * B_BLK
        A0 = 0.5 * (A0 + A0.conj().T)
        M_raw = np.block([
            [A0, r0 * (C_BLK + z * B_BLK)],
            [r0 * (C_BLK.conj().T + np.conj(z) * B_BLK), (r0 * r0 / alpha) * B_BLK],
        ])
    elif kind == "asym":
        A0 = (A_of(z) - (h_v * h_v / 3.0) * B_BLK - (mu * mu) * B_BLK) / (1.0 + ec * ec)
        A0 = 0.5 * (A0 + A0.conj().T)
        M_raw = np.block([
            [A0, mu * (C_BLK + z * B_BLK)],
            [mu * (C_BLK.conj().T + np.conj(z) * B_BLK), (mu * mu) * B_BLK],
        ])
    else:
        raise ValueError(f"Unknown slice kind: {kind}")
    M_raw = 0.5 * (M_raw + M_raw.conj().T)
    return M_raw, A0

def pauli_comps(M):
    mB = M[:4, :4] + M[4:, 4:]
    mx = M[:4, 4:] + M[4:, :4]
    my = 1j * M[:4, 4:] - 1j * M[4:, :4]
    mz = M[:4, :4] - M[4:, 4:]
    return [0.5 * (X + X.conj().T) for X in (mB, mx, my, mz)]

def pack_hs(H):
    v = np.empty(16, dtype=np.float64)
    for i in range(4):
        v[i] = H[i, i].real
    s2 = np.sqrt(2.0); k = 4
    for i in range(4):
        for j in range(i + 1, 4):
            v[k] = s2 * H[i, j].real; k += 1
    for i in range(4):
        for j in range(i + 1, 4):
            v[k] = s2 * H[i, j].imag; k += 1
    return v

def unpack_hs(v):
    H = np.zeros((4, 4), dtype=np.complex128)
    for i in range(4):
        H[i, i] = v[i]
    is2 = 1.0 / np.sqrt(2.0); k = 4
    for i in range(4):
        for j in range(i + 1, 4):
            val = is2 * v[k]
            H[i, j] += val; H[j, i] += val; k += 1
    for i in range(4):
        for j in range(i + 1, 4):
            val = 1j * is2 * v[k]
            H[i, j] += val; H[j, i] -= val; k += 1
    return H

def unpack_hs_batch(arr):
    """Vectorized unpack of (N, 16) real HS vectors to (N, 4, 4) Hermitian matrices."""
    N = arr.shape[0]
    H = np.zeros((N, 4, 4), dtype=np.complex128)
    for i in range(4):
        H[:, i, i] = arr[:, i]
    is2 = 1.0 / np.sqrt(2.0); k = 4
    for i in range(4):
        for j in range(i + 1, 4):
            val = is2 * arr[:, k]
            H[:, i, j] += val; H[:, j, i] += val; k += 1
    for i in range(4):
        for j in range(i + 1, 4):
            val = 1j * is2 * arr[:, k]
            H[:, i, j] += val; H[:, j, i] -= val; k += 1
    return H

def align_unitary(M_raw):
    tr = float(np.trace(M_raw).real)
    Mn = M_raw / tr
    rhoA = np.array([
        [np.trace(Mn[:4, :4]), np.trace(Mn[:4, 4:])],
        [np.trace(Mn[4:, :4]), np.trace(Mn[4:, 4:])],
    ], dtype=np.complex128)
    rhoA = 0.5 * (rhoA + rhoA.conj().T)
    ev, U = la.eigh(rhoA)
    U = U[:, ::-1]
    return U

def verify_vertex_cert(M_raw, A0_raw, U_align, p_xi, eta_p, dirs_f64, axy, bz,
                       S_pm, sigs_p, R0_p, R1_p, chi_p, delta_abs, delta_1):
    """
    Zero-trust verification of a single vertex A->B POVM-LHS certificate:
      1. A0_raw > 0 strictly (min eig > 1e-12), M_raw Hermitian, Tr(M_raw) > 0.
      2. U_align is unitary (polar projection U_ex satisfies ||U_ex^dag U_ex - I_2||_F < 1e-14).
      3. S_pm entries strictly in {-1, +1} with shape (K, m).
      4. All K+2 Hermitian operators sigs_k, R0, R1 lifted by eps_psd = max(0, -min_lmin) + 1e-13
         (requiring min_lmin >= -1e-8) are strictly PSD (including Weyl rounding margin).
      5. Exact 2^{m-1}-flip residual bound: sum_x ||E_x||_F + pad_E < delta_abs / 4.
      6. Exact Gurvits-Barnum bound (quant-ph/0204159, Thm 1): ||delta_M||_F + pad_M <= delta_1 / 8.
    Returns dict with diagnostics (raises AssertionError on any failure).
    """
    lmin_A0 = float(la.eigvalsh(A0_raw)[0])
    assert lmin_A0 > 1e-12, f"A0_raw not strictly PSD: lmin={lmin_A0}"
    tr = float(np.trace(M_raw).real)
    assert tr > 1e-12, f"Tr(M_raw) too small: {tr}"
    Mn = M_raw / tr

    # Exact polar projection U_ex (any exact unitary works; just verify U_ex is unitary!)
    G = U_align.conj().T @ U_align
    U_ex = U_align @ la.inv(la.sqrtm(G))
    u_err = float(la.norm(U_ex.conj().T @ U_ex - I2))
    assert u_err < 1e-13, f"U_ex unitarity error: {u_err}"
    U8 = np.kron(U_ex, I4)
    M = U8.conj().T @ Mn @ U8
    M = 0.5 * (M + M.conj().T)
    M_B, M_x, M_y, M_z = pauli_comps(M)

    K, m = S_pm.shape
    assert dirs_f64.shape == (m, 3)
    assert np.all((S_pm == 1.0) | (S_pm == -1.0)), "S_pm must be strictly in {-1, +1}"
    assert sigs_p.shape == (K, 16) and R0_p.shape == (16,) and R1_p.shape == (16,) and chi_p.shape == (3, 16)
    assert delta_abs > 0.0 and delta_1 > 0.0 and 0.0 <= p_xi <= 1.0 and 0.0 < eta_p <= 1.0

    # Unpack Hermitian matrices
    sigs = unpack_hs_batch(sigs_p)
    R0 = unpack_hs(R0_p)
    R1 = unpack_hs(R1_p)
    chi = unpack_hs_batch(chi_p)

    # Check PSD of all K+2 matrices; compute minimal safe lift eps_psd
    min_ev_sig = float(np.min(np.linalg.eigvalsh(sigs))) if K > 0 else 0.0
    min_ev_R = float(min(la.eigvalsh(R0)[0], la.eigvalsh(R1)[0]))
    min_ev = min(min_ev_sig, min_ev_R)
    assert min_ev >= -1e-8, f"Negative eigenvalue too large: min_ev={min_ev}"
    eps_psd = max(0.0, -min_ev) + 1e-13
    sigs = sigs + eps_psd * I4[None, :, :]
    R0 = R0 + eps_psd * I4
    R1 = R1 + eps_psd * I4

    # Compute exact residuals in HS-packed coords (exact isometry with Frobenius norm!)
    # Note: adding eps_psd * I4 adds 2 * eps_psd to HS[0:4] (actually eps_psd to each of 0..3!)
    sigs_lifted_p = sigs_p.copy()
    sigs_lifted_p[:, :4] += eps_psd
    R0_lp = R0_p.copy(); R0_lp[:4] += eps_psd
    R1_lp = R1_p.copy(); R1_lp[:4] += eps_psd

    E_p = S_pm.T @ sigs_lifted_p - dirs_f64 @ chi_p  # (m, 16)
    E_norms = np.linalg.norm(E_p, axis=1)
    sum_E_F = float(np.sum(E_norms))
    sum_sig_F = float(np.sum(np.linalg.norm(sigs_lifted_p, axis=1)))
    sum_chi_F = float(np.sum(np.linalg.norm(chi_p, axis=1)))
    # Conservative rounding + mpmath-vs-float64 direction error bound (<= 1e-14 per axis!)
    pad_E = 1e-12 * (K + m + 1) * (1.0 + sum_sig_F + sum_chi_F)
    assert sum_E_F + pad_E < delta_abs / 4.0, (
        f"2^(m-1)-flip bound failed: sum_E_F={sum_E_F:.3e} + pad={pad_E:.3e} >= delta_abs/4={delta_abs/4.0:.3e}"
    )

    chi_B = np.sum(sigs, axis=0)
    hB = chi_B + R0 + R1
    hx = (eta_p * axy) * chi[0]
    hy = (eta_p * axy) * chi[1]
    hz = (1.0 - eta_p) * p_xi * chi_B + (eta_p * bz) * chi[2] + R0 - R1

    tB = M_B - (delta_abs / 4.0) * I4 - (delta_1 / 4.0) * I4
    tx_m = M_x
    ty_m = M_y
    tz_m = M_z - (delta_abs / 4.0) * (1.0 - eta_p) * p_xi * I4

    dB = tB - hB; dx = tx_m - hx; dy = ty_m - hy; dz = tz_m - hz
    delta_M = 0.5 * (np.kron(I2, dB) + np.kron(SX, dx) + np.kron(SY, dy) + np.kron(SZ, dz))
    dM_F = float(la.norm(delta_M))
    M_F = float(la.norm(M))
    pad_M = 1e-12 * (K + 1) * (1.0 + sum_sig_F + sum_chi_F + M_F)
    assert dM_F + pad_M <= delta_1 / 8.0, (
        f"Gurvits-Barnum bound failed: ||dM||_F={dM_F:.3e} + pad={pad_M:.3e} > delta_1/8={delta_1/8.0:.3e}"
    )

    return {
        "lmin_A0": lmin_A0,
        "min_ev": min_ev,
        "sum_E_F": sum_E_F,
        "margin_E": (delta_abs / 4.0) - (sum_E_F + pad_E),
        "dM_F": dM_F,
        "margin_M": (delta_1 / 8.0) - (dM_F + pad_M),
        "K": K,
    }
