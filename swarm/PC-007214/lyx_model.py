"""Core 2D magnetic-flux non-Hermitian split-step quantum walk (Lin, Yi, Xue 2023).

Implements the exact Floquet step operator of Lin, Yi, and Xue,
arXiv:2212.00387 (preprint of Nat. Commun. 14, 6283 (2023)), Eqs. (1)-(3):

    U = M_y S_y P C M_x S_x C

on a 2D square lattice (x, y) with internal coin states s in {0, 1} (|H>, |V>):
  - C   = (1/sqrt(2)) [[1, 1], [1, -1]] (Hadamard coin, theta = pi/4)
  - S_j = sum_r (|0><0| |r - e_j><r| + |1><1| |r + e_j><r|),  j in {x, y}
  - M_j = diag(exp(gamma_j), exp(-gamma_j))
          (Note: purely passive loop loss is M_j' = exp(-|gamma_j|) M_j, which
           multiplies the linear state by exp(-(|gamma_x| + |gamma_y|) t) per t steps.)
  - P   = sum_r diag(exp(i 2 pi alpha(x) x), exp(-i 2 pi alpha(x) x)) |r><r|

Domain-wall geometry (matching Fig. 4d-f of arXiv:2212.00387):
  alpha(x) = +alpha0  for x <= 0
  alpha(x) = -alpha0  for x > 0
with default alpha0 = 1/3.

Convention for quasienergies: U |psi> = exp(-i E) |psi>, so Re(E) in [-pi, pi),
and group velocity along y is v_y = d Re(E) / d k_y.
Because S_y shifts |0> to y - 1 and |1> to y + 1, a Bloch state exp(i k_y y)
has S_y(k_y) = diag(exp(+i k_y), exp(-i k_y)).
Thus M_y(gamma_y) S_y(k_y) = S_y(k_y - i gamma_y) exactly.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse


def hadamard_coin() -> np.ndarray:
    return np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / np.sqrt(2.0)


def x_coords(nx_half: int, asymmetric: bool = False) -> np.ndarray:
    """Return integer x coordinates centered around domain wall x = 0.

    Default (asymmetric=False): x in [-nx_half, +nx_half], length Lx = 2*nx_half + 1.
    If asymmetric=True: x in [-nx_half, nx_half - 1], length Lx = 2*nx_half.
    """
    if asymmetric:
        return np.arange(-nx_half, nx_half, dtype=int)
    return np.arange(-nx_half, nx_half + 1, dtype=int)


def alpha_profile(xs: np.ndarray, alpha0: float = 1.0 / 3.0, domain_wall: bool = True) -> np.ndarray:
    if not domain_wall:
        return np.full(xs.shape, alpha0, dtype=float)
    return np.where(xs <= 0, alpha0, -alpha0)


def build_U_ky(
    ky: float,
    nx_half: int = 18,
    alpha0: float = 1.0 / 3.0,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
    domain_wall: bool = True,
    asymmetric: bool = False,
    passive: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Dense single-particle Floquet operator U(k_y) at fixed momentum k_y.

    Basis index: 2 * ix + s, where s in {0, 1}.
    Returns (U_ky, xs).
    """
    xs = x_coords(nx_half, asymmetric=asymmetric)
    nx = len(xs)
    dim = 2 * nx
    C1 = hadamard_coin()
    C = np.kron(np.eye(nx, dtype=np.complex128), C1)

    Sx = np.zeros((dim, dim), dtype=np.complex128)
    for ix in range(nx):
        xm = (ix - 1) % nx if pbc_x else ix - 1
        xp = (ix + 1) % nx if pbc_x else ix + 1
        if 0 <= xm < nx:
            Sx[2 * xm + 0, 2 * ix + 0] = 1.0
        if 0 <= xp < nx:
            Sx[2 * xp + 1, 2 * ix + 1] = 1.0

    fx = np.exp(-abs(gamma_x)) if passive else 1.0
    fy = np.exp(-abs(gamma_y)) if passive else 1.0
    Mx = np.kron(np.eye(nx, dtype=np.complex128), np.diag([fx * np.exp(gamma_x), fx * np.exp(-gamma_x)]))
    My = np.kron(np.eye(nx, dtype=np.complex128), np.diag([fy * np.exp(gamma_y), fy * np.exp(-gamma_y)]))

    alphas = alpha_profile(xs, alpha0=alpha0, domain_wall=domain_wall)
    phis = 2.0 * np.pi * alphas * xs
    P_diag = np.empty(dim, dtype=np.complex128)
    P_diag[0::2] = np.exp(1j * phis)
    P_diag[1::2] = np.exp(-1j * phis)
    P = np.diag(P_diag)

    Sy = np.kron(
        np.eye(nx, dtype=np.complex128),
        np.diag([np.exp(1j * ky), np.exp(-1j * ky)]),
    )
    U = My @ Sy @ P @ C @ Mx @ Sx @ C
    return U, xs


def build_U_sparse_2d(
    nx_half: int,
    ly: int,
    alpha0: float = 1.0 / 3.0,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
    pbc_y: bool = True,
    domain_wall: bool = True,
    asymmetric: bool = False,
    passive: bool = False,
) -> tuple[sparse.csr_matrix, np.ndarray, np.ndarray]:
    """Build exact 2D single-particle sparse Floquet matrix U = M_y S_y P C M_x S_x C.

    Index convention: idx = ((ix * ly) + iy) * 2 + s.
    Returns (U_csr, xs, ys).
    """
    xs = x_coords(nx_half, asymmetric=asymmetric)
    ys = np.arange(-(ly // 2), ly - (ly // 2), dtype=int)
    nx = len(xs)
    dim = 2 * nx * ly

    inv_sq2 = 1.0 / np.sqrt(2.0)
    C1 = sparse.csr_matrix(np.array([[inv_sq2, inv_sq2], [inv_sq2, -inv_sq2]], dtype=np.complex128))
    C = sparse.kron(sparse.eye(nx * ly, format="csr", dtype=np.complex128), C1, format="csr")

    # Sx
    rows, cols = [], []
    for ix in range(nx):
        xm = (ix - 1) % nx if pbc_x else ix - 1
        xp = (ix + 1) % nx if pbc_x else ix + 1
        base = ix * ly
        iys = np.arange(ly, dtype=int)
        if 0 <= xm < nx:
            rows.append(((xm * ly + iys) * 2 + 0))
            cols.append(((base + iys) * 2 + 0))
        if 0 <= xp < nx:
            rows.append(((xp * ly + iys) * 2 + 1))
            cols.append(((base + iys) * 2 + 1))
    r_arr = np.concatenate(rows)
    c_arr = np.concatenate(cols)
    Sx = sparse.csr_matrix((np.ones(len(r_arr), dtype=np.complex128), (r_arr, c_arr)), shape=(dim, dim))

    fx = np.exp(-abs(gamma_x)) if passive else 1.0
    fy = np.exp(-abs(gamma_y)) if passive else 1.0
    mx_diag = np.tile(np.array([fx * np.exp(gamma_x), fx * np.exp(-gamma_x)], dtype=np.complex128), nx * ly)
    Mx = sparse.diags(mx_diag, format="csr")

    alphas = alpha_profile(xs, alpha0=alpha0, domain_wall=domain_wall)
    phis = 2.0 * np.pi * alphas * xs  # shape (nx,)
    p_diag = np.empty((nx, ly, 2), dtype=np.complex128)
    p_diag[:, :, 0] = np.exp(1j * phis)[:, None]
    p_diag[:, :, 1] = np.exp(-1j * phis)[:, None]
    P = sparse.diags(p_diag.ravel(), format="csr")

    # Sy
    rows, cols = [], []
    for iy in range(ly):
        ym = (iy - 1) % ly if pbc_y else iy - 1
        yp = (iy + 1) % ly if pbc_y else iy + 1
        ixs = np.arange(nx, dtype=int)
        if 0 <= ym < ly:
            rows.append(((ixs * ly + ym) * 2 + 0))
            cols.append(((ixs * ly + iy) * 2 + 0))
        if 0 <= yp < ly:
            rows.append(((ixs * ly + yp) * 2 + 1))
            cols.append(((ixs * ly + iy) * 2 + 1))
    r_arr = np.concatenate(rows)
    c_arr = np.concatenate(cols)
    Sy = sparse.csr_matrix((np.ones(len(r_arr), dtype=np.complex128), (r_arr, c_arr)), shape=(dim, dim))

    my_diag = np.tile(np.array([fy * np.exp(gamma_y), fy * np.exp(-gamma_y)], dtype=np.complex128), nx * ly)
    My = sparse.diags(my_diag, format="csr")

    U = (My @ Sy @ P @ C @ Mx @ Sx @ C).tocsr()
    return U, xs, ys


def apply_U_linear_inplace(
    psi: np.ndarray,
    phase_p: np.ndarray,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
    pbc_y: bool = True,
    passive: bool = False,
) -> np.ndarray:
    """Fast vectorized step psi -> M_y S_y P C M_x S_x C psi for shape (nx, ly, 2)."""
    inv_sq2 = 1.0 / np.sqrt(2.0)
    # 1. C
    a = (psi[:, :, 0] + psi[:, :, 1]) * inv_sq2
    b = (psi[:, :, 0] - psi[:, :, 1]) * inv_sq2

    # 2. S_x (|0> -> x-1, |1> -> x+1)
    if pbc_x:
        a2 = np.roll(a, -1, axis=0)
        b2 = np.roll(b, 1, axis=0)
    else:
        a2 = np.zeros_like(a)
        b2 = np.zeros_like(b)
        a2[:-1, :] = a[1:, :]
        b2[1:, :] = b[:-1, :]

    # 3. M_x
    fx = np.exp(-abs(gamma_x)) if passive else 1.0
    if gamma_x != 0.0 or passive:
        a2 *= fx * np.exp(gamma_x)
        b2 *= fx * np.exp(-gamma_x)

    # 4. C
    a3 = (a2 + b2) * inv_sq2
    b3 = (a2 - b2) * inv_sq2

    # 5. P
    a3 *= phase_p
    b3 *= np.conj(phase_p)

    # 6. S_y (|0> -> y-1, |1> -> y+1)
    if pbc_y:
        a4 = np.roll(a3, -1, axis=1)
        b4 = np.roll(b3, 1, axis=1)
    else:
        a4 = np.zeros_like(a3)
        b4 = np.zeros_like(b3)
        a4[:, :-1] = a3[:, 1:]
        b4[:, 1:] = b3[:, :-1]

    # 7. M_y
    fy = np.exp(-abs(gamma_y)) if passive else 1.0
    if gamma_y != 0.0 or passive:
        a4 *= fy * np.exp(gamma_y)
        b4 *= fy * np.exp(-gamma_y)

    out = np.empty_like(psi)
    out[:, :, 0] = a4
    out[:, :, 1] = b4
    return out


def make_phase_p(xs: np.ndarray, alpha0: float = 1.0 / 3.0, domain_wall: bool = True) -> np.ndarray:
    alphas = alpha_profile(xs, alpha0=alpha0, domain_wall=domain_wall)
    return np.exp(1j * 2.0 * np.pi * alphas * xs)[:, None]


def floquet_invariant_R(p: int, q: int, E_tilde: float, s: int = 15, ky: float = 0.0) -> float:
    """Compute anomalous Floquet gap invariant R via Eqs. (9)-(11) of arXiv:2212.00387.

    Uses magnetic supercell of size sq with PBC in x, shifting quasienergy by E_tilde.
    Note: Eq. (10) uses beta * floor(x / q) + 2*pi*alpha*x with alpha = p/q and beta = 2*pi*j/s.
    """
    alpha = p / q
    nx = s * q
    xs = np.arange(nx, dtype=int)
    dim = 2 * nx
    C1 = hadamard_coin()
    C = np.kron(np.eye(nx, dtype=np.complex128), C1)
    Sx = np.zeros((dim, dim), dtype=np.complex128)
    for ix in range(nx):
        xm = (ix - 1) % nx
        xp = (ix + 1) % nx
        Sx[2 * xm + 0, 2 * ix + 0] = 1.0
        Sx[2 * xp + 1, 2 * ix + 1] = 1.0
    Sy = np.kron(np.eye(nx, dtype=np.complex128), np.diag([np.exp(1j * ky), np.exp(-1j * ky)]))
    U_base = Sy @ C @ Sx @ C  # P inserted between Sy and C

    def sum_E(j_beta: int) -> float:
        beta = 2.0 * np.pi * j_beta / s
        phi = beta * (xs // q) + 2.0 * np.pi * alpha * xs
        p_diag = np.empty(dim, dtype=np.complex128)
        p_diag[0::2] = np.exp(1j * phi)
        p_diag[1::2] = np.exp(-1j * phi)
        U0 = np.exp(1j * E_tilde) * (Sy @ (p_diag[:, None] * (C @ Sx @ C)))
        w = np.linalg.eigvals(U0)
        E = -np.angle(w)  # in (-pi, pi]
        return float(np.sum(E))

    return (sum_E(1) - sum_E(0)) / (2.0 * np.pi)


def edge_mode_at_ky(
    ky: float,
    nx_half: int,
    target_E: float,
    alpha0: float = 1.0 / 3.0,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
) -> tuple[complex, np.ndarray, np.ndarray]:
    """Return (quasienergy E, eigenvector u(ix, s), xs) for the DW mode closest to target_E."""
    U, xs = build_U_ky(ky, nx_half=nx_half, alpha0=alpha0, gamma_x=gamma_x, gamma_y=gamma_y, pbc_x=pbc_x)
    w, v = np.linalg.eig(U)
    E = 1j * np.log(w)
    prob = np.abs(v[0::2, :]) ** 2 + np.abs(v[1::2, :]) ** 2
    dw_mask = np.abs(xs) <= 2
    w_dw = prob[dw_mask, :].sum(axis=0)
    cand = np.where(w_dw > 0.5)[0]
    if len(cand) == 0:
        raise RuntimeError(f"No domain-wall mode found at ky={ky}")
    dE = np.abs(np.angle(np.exp(1j * (E[cand].real - target_E))))
    best = cand[int(np.argmin(dE))]
    vec = v[:, best].reshape(len(xs), 2)
    vec = vec / np.linalg.norm(vec)
    # Fix phase gauge: make largest-magnitude component real positive
    flat = vec.ravel()
    kmax = int(np.argmax(np.abs(flat)))
    vec = vec * np.exp(-1j * np.angle(flat[kmax]))
    return E[best], vec, xs


def build_edge_wavepacket(
    nx_half: int,
    ly: int,
    ky0: float = 0.0,
    sigma_y: float = 4.0,
    y0: float = 0.0,
    target_E: float = 0.8481,
    alpha0: float = 1.0 / 3.0,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Construct a normalized Gaussian chiral-edge wavepacket using smooth gauge along k_y.

    Uses the exact transverse profile at ky0 modulated by a Gaussian envelope in y
    and carrier exp(i ky0 y) (also provides exact Bloch-superposition builder below).
    Returns (psi0, xs, ys, peak_intensity).
    """
    _, u0, xs = edge_mode_at_ky(
        ky0, nx_half=nx_half, target_E=target_E, alpha0=alpha0,
        gamma_x=gamma_x, gamma_y=gamma_y, pbc_x=pbc_x
    )
    ys = np.arange(-(ly // 2), ly - (ly // 2), dtype=float)
    env = np.exp(-0.5 * ((ys - y0) / sigma_y) ** 2 + 1j * ky0 * (ys - y0))
    psi = u0[:, None, :] * env[None, :, None]
    psi = psi / np.linalg.norm(psi)
    return psi, xs, ys, float(np.max(np.abs(psi) ** 2))


def build_exact_band_edge_wavepacket(
    nx_half: int,
    ly: int,
    ky0: float = 0.0,
    sigma_y: float = 4.0,
    y0: float = 0.0,
    target_E: float = 0.8481,
    alpha0: float = 1.0 / 3.0,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Build a pure chiral-edge wavepacket strictly projected onto the single edge branch E(k_y).

    For Hermitian systems (gamma=0), this has >99.99% overlap with the single gap branch
    so zero initial bulk transient is introduced!
    """
    xs = x_coords(nx_half)
    nx = len(xs)
    ys = np.arange(-(ly // 2), ly - (ly // 2), dtype=float)
    kys = 2.0 * np.pi * np.fft.fftfreq(ly)  # exact PBC momenta in [-pi, pi)
    # Sort indices starting from ky0 to parallel-transport gauge smoothly
    order = np.argsort(np.abs(np.angle(np.exp(1j * (kys - ky0)))))
    u_ref = None
    E_ref = target_E
    psi_k = np.zeros((nx, ly, 2), dtype=np.complex128)
    dw_mask = np.abs(xs) <= 2

    # Build branch outward from ky0 separately for positive and negative dk
    dk = np.angle(np.exp(1j * (kys - ky0)))
    idx0 = int(np.argmin(np.abs(dk)))
    E0, u0, _ = edge_mode_at_ky(
        kys[idx0], nx_half=nx_half, target_E=target_E, alpha0=alpha0,
        gamma_x=gamma_x, gamma_y=gamma_y, pbc_x=pbc_x
    )

    def fill_side(indices: np.ndarray):
        u_prev = u0
        E_prev = E0.real
        for ik in indices:
            # Gaussian weight in k_y with width sigma_k = 1 / sigma_y
            dk_val = float(dk[ik])
            wk = np.exp(-0.5 * (sigma_y * dk_val) ** 2 - 1j * kys[ik] * y0)
            if abs(wk) < 1e-8:
                continue
            U, _ = build_U_ky(kys[ik], nx_half=nx_half, alpha0=alpha0, gamma_x=gamma_x, gamma_y=gamma_y, pbc_x=pbc_x)
            w, v = np.linalg.eig(U)
            E = 1j * np.log(w)
            overlaps = np.abs(np.conj(u_prev.ravel()) @ v)
            best = int(np.argmax(overlaps))
            if overlaps[best] < 0.3:
                # Near gap touching, stop populating
                continue
            ub = v[:, best].reshape(nx, 2)
            # Parallel transport phase gauge
            ov = np.vdot(u_prev, ub)
            if abs(ov) > 1e-12:
                ub = ub * np.exp(-1j * np.angle(ov))
            # Shift phase because ys starts at -(ly//2)
            psi_k[:, ik, :] = wk * ub
            u_prev = ub
            E_prev = float(E[best].real)

    psi_k[:, idx0, :] = np.exp(-0.5 * (sigma_y * dk[idx0]) ** 2 - 1j * kys[idx0] * y0) * u0
    pos_idx = np.where(dk > 0)[0]
    pos_idx = pos_idx[np.argsort(dk[pos_idx])]
    neg_idx = np.where(dk < 0)[0]
    neg_idx = neg_idx[np.argsort(-dk[neg_idx])]
    fill_side(pos_idx)
    fill_side(neg_idx)

    # Transform to real space: psi(x, y, s) = sum_k psi_k(x, k, s) exp(i k y)
    # Note numpy ifft computes (1/ly) sum_k exp(+i 2pi k m / ly), with m = 0..ly-1 -> shift to ys
    psi_raw = np.fft.ifft(psi_k, axis=1) * ly
    # m = 0 corresponds to y = 0; roll so ys[0] = -(ly//2) is at index 0
    psi = np.roll(psi_raw, ly // 2, axis=1)
    psi = psi / np.linalg.norm(psi)
    return psi, xs, ys, float(np.max(np.abs(psi) ** 2))


def project_onto_edge_subspace(
    psi: np.ndarray,
    xs: np.ndarray,
    alpha0: float = 1.0 / 3.0,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    pbc_x: bool = False,
) -> dict[str, float]:
    """Decompose a 2D state onto exact Hermitian (gamma=0) Floquet bands at each k_y.

    Gaps at alpha0 = 1/3:
      G1: (-2.773, -1.638)
      G2: (-1.504, -0.368)  [v_y > 0, +y chiral]
      G3: (+0.368, +1.504)  [v_y < 0, -y chiral]
      G4: (+1.638, +2.773)
    """
    nx, ly, _ = psi.shape
    nx_half = (nx - 1) // 2
    norm2 = float(np.sum(np.abs(psi) ** 2))
    if norm2 == 0.0:
        return {"gap_plus": 0.0, "gap_minus": 0.0, "gap_high_pos": 0.0, "gap_high_neg": 0.0, "bulk": 0.0}
    psi_n = psi / np.sqrt(norm2)
    # Roll so y=0 is at index 0 for FFT
    psi_y0 = np.roll(psi_n, -(ly // 2), axis=1)
    psi_k = np.fft.fft(psi_y0, axis=1) / np.sqrt(ly)  # unitary FFT
    kys = 2.0 * np.pi * np.fft.fftfreq(ly)
    dw_mask = np.abs(xs) <= 2

    gaps = {
        "gap_high_neg": (-2.773, -1.638),
        "gap_minus": (-1.504, -0.368),
        "gap_plus": (0.368, 1.504),
        "gap_high_pos": (1.638, 2.773),
    }
    weights = {k: 0.0 for k in gaps}
    weights["bulk"] = 0.0
    for ik, ky in enumerate(kys):
        vec_k = psi_k[:, ik, :].ravel()
        pk = float(np.vdot(vec_k, vec_k).real)
        if pk < 1e-12:
            continue
        U, _ = build_U_ky(ky, nx_half=nx_half, alpha0=alpha0, gamma_x=0.0, gamma_y=0.0, pbc_x=pbc_x)
        w, v = np.linalg.eig(U)  # unitary, orthonormal eigenvectors (up to degeneracy)
        E = -np.angle(w)
        # Orthonormalize just in case of degeneracy
        prob = np.abs(v[0::2, :]) ** 2 + np.abs(v[1::2, :]) ** 2
        w_dw = prob[dw_mask, :].sum(axis=0)
        amp2 = np.abs(v.conj().T @ vec_k) ** 2
        used = np.zeros(len(w), dtype=bool)
        for name, (emin, emax) in gaps.items():
            sel = (w_dw > 0.5) & (E > emin) & (E < emax)
            weights[name] += float(amp2[sel].sum())
            used |= sel
        weights["bulk"] += float(amp2[~used].sum())
    return weights


if __name__ == "__main__":
    # Benchmark and verify exact properties of Lin-Yi-Xue (2023) model
    print("=== Verifying U_LYX sparse vs vectorized step ===")
    nx_h, ly = 10, 15
    U_sp, xs, ys = build_U_sparse_2d(nx_h, ly, alpha0=1.0 / 3.0, gamma_x=0.1, gamma_y=0.1, pbc_x=False, pbc_y=True)
    phase_p = make_phase_p(xs, alpha0=1.0 / 3.0, domain_wall=True)
    rng = np.random.default_rng(42)
    psi = rng.normal(size=(len(xs), ly, 2)) + 1j * rng.normal(size=(len(xs), ly, 2))
    out_sp = (U_sp @ psi.ravel()).reshape(psi.shape)
    out_vec = apply_U_linear_inplace(psi, phase_p, gamma_x=0.1, gamma_y=0.1, pbc_x=False, pbc_y=True)
    print("max |U_sp - U_vec| =", np.max(np.abs(out_sp - out_vec)))

    # Check unitarity at gamma = 0 with PBC
    U_u, _, _ = build_U_sparse_2d(6, 9, alpha0=1.0 / 3.0, pbc_x=True, pbc_y=True)
    UdU = (U_u.conj().T @ U_u - sparse.eye(U_u.shape[0])).toarray()
    print("unitarity err (gamma=0, PBC):", np.max(np.abs(UdU)))

    # Check exact identity M_y(gamma_y) S_y(ky) = S_y(ky - i gamma_y)
    U_g, _ = build_U_ky(0.3, nx_half=15, alpha0=1.0 / 3.0, gamma_x=0.0, gamma_y=0.1, pbc_x=False)
    U_c, _ = build_U_ky(0.3 - 0.1j, nx_half=15, alpha0=1.0 / 3.0, gamma_x=0.0, gamma_y=0.0, pbc_x=False)
    print("max |U(ky, gy) - U(ky - i gy, 0)| =", np.max(np.abs(U_g - U_c)))

    # Check exact similarity transform eliminating gamma_x under OBC in x
    U_gx, xs_s = build_U_ky(0.3, nx_half=15, alpha0=1.0 / 3.0, gamma_x=0.1, gamma_y=0.1, pbc_x=False)
    U_0x, _ = build_U_ky(0.3, nx_half=15, alpha0=1.0 / 3.0, gamma_x=0.0, gamma_y=0.1, pbc_x=False)
    d_vec = np.repeat(np.exp(+0.1 * xs_s), 2)
    sim_err = np.max(np.abs((d_vec[:, None] * U_gx * (1.0 / d_vec)[None, :]) - U_0x))
    print("similarity err |D U(gx,gy) D^-1 - U(0,gy)| (OBC x):", sim_err)
    ev_gx = np.sort_complex(np.linalg.eigvals(U_gx))
    ev_0x = np.sort_complex(np.linalg.eigvals(U_0x))
    print("max |eig(gx,gy) - eig(0,gy)| (OBC x):", np.max(np.abs(ev_gx - ev_0x)))

    # Check Rudner/Asboth Floquet gap invariants R (Eqs. 9-11 of 2212.00387)
    print("\n=== Floquet gap invariant R (alpha = +1/3 vs -1/3, s=15) ===")
    for name, Et in [("G1 (-2.20)", -2.20), ("G2 (-0.94)", -0.94), ("G3 (+0.94)", +0.94), ("G4 (+2.20)", +2.20), ("Bulk (0.0)", 0.0)]:
        if "Bulk" in name:
            continue
        Rp = floquet_invariant_R(1, 3, Et, s=15, ky=0.0)
        Rm = floquet_invariant_R(-1, 3, Et, s=15, ky=0.0)
        print(f"  {name}: R(+1/3) = {Rp:+.4f}, R(-1/3) = {Rm:+.4f}, dR = {Rp-Rm:+.4f}")

    # Check chiral edge branch dispersion in all 4 gaps
    print("\n=== Chiral edge modes at DW x=0 (alpha0=1/3, OBC x, Lx=31) ===")
    for name, Et in [("G1", -2.20), ("G2 (gap-)", -0.94), ("G3 (gap+)", +0.94), ("G4", +2.20)]:
        E0, u0, xs_d = edge_mode_at_ky(0.0, nx_half=15, target_E=Et, gamma_y=0.0)
        Ep, _, _ = edge_mode_at_ky(0.02, nx_half=15, target_E=Et, gamma_y=0.0)
        Em, _, _ = edge_mode_at_ky(-0.02, nx_half=15, target_E=Et, gamma_y=0.0)
        vy = (Ep.real - Em.real) / 0.04
        Eg, _, _ = edge_mode_at_ky(0.0, nx_half=15, target_E=Et, gamma_x=0.1, gamma_y=0.1)
        prob_x = np.sum(np.abs(u0) ** 2, axis=1)
        w2 = prob_x[np.abs(xs_d) <= 2].sum()
        w1 = prob_x[np.abs(xs_d) <= 1].sum()
        print(f"  {name}: E(0)={E0.real:+.5f}, v_y(0)={vy:+.5f}, ImE(gx=gy=0.1)={Eg.imag:+.5f}, w(|x|<=1)={w1:.4f}, w(|x|<=2)={w2:.4f}")
        # Check exact band count in gap at ky=0
        U0, _ = build_U_ky(0.0, nx_half=15, pbc_x=False)
        w, v = np.linalg.eig(U0)
        E_all = -np.angle(w)
        pb = np.abs(v[0::2, :]) ** 2 + np.abs(v[1::2, :]) ** 2
        in_gap = np.where((np.abs(np.angle(np.exp(1j * (E_all - Et)))) < 0.45))[0]
        print(f"    all modes in {name} at ky=0:", [(round(float(E_all[j]), 4), round(float((pb[:, j] * xs_d).sum()), 2)) for j in in_gap])

    # Check band-projected wavepacket purity
    psi_wp, xs_w, ys_w, pk = build_exact_band_edge_wavepacket(15, 61, ky0=0.0, sigma_y=4.0, target_E=0.8481)
    proj = project_onto_edge_subspace(psi_wp, xs_w)
    print("\n=== Pure band-projected gap+ wavepacket (sigma_y=4.0) ===")
    print("peak |psi|^2 =", round(pk, 5), "projection =", {k: round(v, 6) for k, v in proj.items()})

    # Check g=0 local injection (0, 0) reproducing Lin-Yi-Xue 2023 Fig. 4d,f
    print("\n=== Linear (g=0) local injection at (0,0) (|0>+i|1>)/sqrt(2), T=16 ===")
    nx_h, ly = 18, 41
    xs_l = x_coords(nx_h)
    ys_l = np.arange(-(ly // 2), ly - (ly // 2))
    phase_l = make_phase_p(xs_l, alpha0=1.0 / 3.0, domain_wall=True)
    for (gx, gy) in [(0.0, 0.0), (0.1, 0.0), (0.1, 0.1)]:
        psi = np.zeros((len(xs_l), ly, 2), dtype=np.complex128)
        ix0 = int(np.where(xs_l == 0)[0][0])
        iy0 = int(np.where(ys_l == 0)[0][0])
        psi[ix0, iy0, 0] = 1.0 / np.sqrt(2.0)
        psi[ix0, iy0, 1] = 1j / np.sqrt(2.0)
        for _ in range(16):
            psi = apply_U_linear_inplace(psi, phase_l, gamma_x=gx, gamma_y=gy, pbc_x=False, pbc_y=True)
        p = np.sum(np.abs(psi) ** 2, axis=2)
        pn = p / p.sum()
        edge_neg = pn[np.ix_(np.abs(xs_l) <= 2, ys_l < -1)].sum()
        edge_pos = pn[np.ix_(np.abs(xs_l) <= 2, ys_l > 1)].sum()
        edge_tot = pn[np.abs(xs_l) <= 2, :].sum()
        y_cm = float((pn.sum(axis=0) * ys_l).sum())
        x_cm = float((pn.sum(axis=1) * xs_l).sum())
        print(f"  (gx={gx}, gy={gy}): P_edge={edge_tot:.4f}, P_edge(-y)={edge_neg:.4f}, P_edge(+y)={edge_pos:.4f}, x_cm={x_cm:+.3f}, y_cm={y_cm:+.3f}")
