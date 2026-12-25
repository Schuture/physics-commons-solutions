"""Reusable gauge-covariant 2D Bloch / Harper-Hofstadter HHG solver and topology utilities.

All calculations use natural units hbar = e = 1 unless noted otherwise, with electron charge -e
so that minimal coupling to a uniform vector potential A(t) (with E(t) = -dA/dt) enters as
H(K + A(t)) and the electric current density is J(t) = -(1/A_cell) <tr(rho(K,t) d_k H(K+A(t)))>_K.
"""

from __future__ import annotations

import numpy as np


PAULI_0 = np.array([[1.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
PAULI_X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
PAULI_Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
PAULI_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def fhs_chern_number(
    H_grid: np.ndarray,
    n_occ: int,
    gluing_x: np.ndarray | None = None,
    gluing_y: np.ndarray | None = None,
) -> tuple[float, float, float]:
    """Compute the Fukui-Hatsugai-Suzuki Chern number of the lowest n_occ bands.

    Parameters
    ----------
    H_grid : ndarray, shape (Nk_x, Nk_y, d, d)
        Hermitian Bloch Hamiltonian on a uniform periodic grid covering one Brillouin zone.
    n_occ : int
        Number of occupied bands.
    gluing_x, gluing_y : ndarray, shape (d,), optional
        Diagonal phase vectors defining the flat orbital-position gluing
        H(k + b_j) = diag(g_j) H(k) diag(g_j)^dag (so |u(k+b_j)> = diag(g_j) |u(k)>).

    Returns
    -------
    chern : float
        Quantized Chern number (exact integer up to branch-cut rounding, float).
    min_gap : float
        Minimum direct gap E_{n_occ} - E_{n_occ - 1} over the grid.
    bandwidth : float
        Maximum spectral diameter max_k (E_{d-1}(k) - E_0(k)) over the grid.
    """
    nkx, nky, d, _ = H_grid.shape
    evals, evecs = np.linalg.eigh(H_grid)
    min_gap = float(np.min(evals[:, :, n_occ] - evals[:, :, n_occ - 1]))
    bandwidth = float(np.max(evals[:, :, -1] - evals[:, :, 0]))
    U = evecs[:, :, :, :n_occ]  # (nkx, nky, d, n_occ)

    U_xp = np.roll(U, -1, axis=0).copy()
    U_yp = np.roll(U, -1, axis=1).copy()
    if gluing_x is not None:
        U_xp[-1, :, :, :] = gluing_x[None, :, None] * U_xp[-1, :, :, :]
    if gluing_y is not None:
        U_yp[:, -1, :, :] = gluing_y[None, :, None] * U_yp[:, -1, :, :]

    # Link variables det(U(k)^dag U(k + dk))
    Mx = np.einsum("ijka,ijkb->ijab", U.conj(), U_xp)
    My = np.einsum("ijka,ijkb->ijab", U.conj(), U_yp)
    if n_occ == 1:
        Lx = Mx[:, :, 0, 0]
        Ly = My[:, :, 0, 0]
    else:
        Lx = np.linalg.det(Mx)
        Ly = np.linalg.det(My)

    Lx = Lx / np.abs(Lx)
    Ly = Ly / np.abs(Ly)
    Lx_yp = np.roll(Lx, -1, axis=1)
    Ly_xp = np.roll(Ly, -1, axis=0)

    plaq = Lx * Ly_xp * np.conj(Lx_yp) * np.conj(Ly)
    # Sign convention: C = (1 / 2pi) sum F_{xy}, with F_{xy} = -Im log(plaq) matching
    # A_j = i <u|d_j u>, Omega = d_x A_y - d_y A_x = i(<d_x u|d_y u> - <d_y u|d_x u>).
    # Verify: plaq ~ exp(i(A_y(k+dx)-A_y(k)-A_x(k+dy)+A_x(k)) * dk^2) with <u(k)|u(k+dk)> ~ exp(-i A dk).
    # Wait: <u(k)|u(k+dk)> ~ 1 - i A dk => plaq ~ exp(-i Omega dk^2), so -Im log(plaq) = +Omega dk^2!
    F = -np.angle(plaq)
    chern = float(np.sum(F) / (2.0 * np.pi))
    return chern, min_gap, bandwidth


def expm_2x2_hermitian_batch(H: np.ndarray, dt: float) -> np.ndarray:
    """Exact vectorized matrix exponential exp(-i * H * dt) for shape (..., 2, 2) Hermitian H."""
    tr = 0.5 * (H[..., 0, 0] + H[..., 1, 1])
    a = np.real(H[..., 0, 0] - tr)
    b = H[..., 0, 1]
    r = np.sqrt(a * a + b.real * b.real + b.imag * b.imag)
    c = np.cos(r * dt)
    s = np.where(r > 1e-14, np.sin(r * dt) / np.where(r > 1e-14, r, 1.0), dt)
    ph = np.exp(-1.0j * tr * dt)
    U = np.empty_like(H, dtype=np.complex128)
    U[..., 0, 0] = ph * (c - 1.0j * s * a)
    U[..., 1, 1] = ph * (c + 1.0j * s * a)
    U[..., 0, 1] = ph * (-1.0j * s * b)
    U[..., 1, 0] = ph * (-1.0j * s * np.conj(b))
    return U


def propagate_2band_current(
    H_func,
    V_func,
    A_func,
    ts: np.ndarray,
    Nk: int,
    bz_basis: np.ndarray | None = None,
    area_factor: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate a filled lower band of a 2-band periodic Bloch Hamiltonian via midpoint Magnus-2.

    Uses canonical momentum K (velocity gauge) with exact 2x2 unitary steps, preserving
    unitarity to machine precision and strictly invariant under scalar dispersions h0(k) I.

    Parameters
    ----------
    H_func : callable (kx, ky) -> (..., 2, 2) Hermitian matrix
    V_func : callable (kx, ky) -> (vx, vy), each (..., 2, 2) Hermitian matrix
    A_func : callable (t) -> (Ax, Ay) vector potential (with E = -dA/dt)
    ts : ndarray, shape (Nt,)
        Uniform time grid.
    Nk : int
        Number of k-points per reciprocal lattice direction.
    bz_basis : ndarray, shape (2, 2), optional
        Columns are reciprocal lattice vectors b1, b2. Defaults to 2*pi * I.
    area_factor : float
        Prefactor 1/A_cell multiplying the BZ-averaged velocity (default 1.0, electron charge -1).

    Returns
    -------
    Jx, Jy : ndarray, shape (Nt,)
        Electric current density J(t) = -area_factor * <psi(K,t)|v(K+A(t))|psi(K,t)>_K.
    """
    if bz_basis is None:
        s = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
        KX, KY = np.meshgrid(s, s, indexing="ij")
    else:
        u = np.linspace(0.0, 1.0, Nk, endpoint=False)
        U1, U2 = np.meshgrid(u, u, indexing="ij")
        KX = U1 * bz_basis[0, 0] + U2 * bz_basis[0, 1]
        KY = U1 * bz_basis[1, 0] + U2 * bz_basis[1, 1]
    KX = KX.ravel()
    KY = KY.ravel()

    Ax0, Ay0 = A_func(ts[0])
    H0 = H_func(KX + Ax0, KY + Ay0)
    _, evecs = np.linalg.eigh(H0)
    psi = evecs[:, :, 0].copy()  # (K, 2), lower band

    Nt = len(ts)
    dt = float(ts[1] - ts[0])
    Jx = np.empty(Nt, dtype=np.float64)
    Jy = np.empty(Nt, dtype=np.float64)

    for m in range(Nt):
        Ax, Ay = A_func(ts[m])
        vx, vy = V_func(KX + Ax, KY + Ay)
        Jx[m] = -area_factor * np.mean(np.real(np.einsum("ki,kij,kj->k", psi.conj(), vx, psi)))
        Jy[m] = -area_factor * np.mean(np.real(np.einsum("ki,kij,kj->k", psi.conj(), vy, psi)))
        if m + 1 < Nt:
            t_mid = 0.5 * (ts[m] + ts[m + 1])
            Axm, Aym = A_func(t_mid)
            Hm = H_func(KX + Axm, KY + Aym)
            Um = expm_2x2_hermitian_batch(Hm, dt)
            psi = np.einsum("kij,kj->ki", Um, psi)

    return Jx, Jy


def harmonic_spectrum(ts: np.ndarray, J: np.ndarray, omega: float, window: str = "hann") -> tuple[np.ndarray, np.ndarray]:
    """Compute windowed Fourier transform J_tilde(n*omega) normalized so J(t)=cos(n*w*t) gives ~0.5."""
    Nt = len(ts)
    dt = float(ts[1] - ts[0])
    if window == "hann":
        w = np.hanning(Nt)
    elif window == "blackman":
        w = np.blackman(Nt)
    elif window == "none":
        w = np.ones(Nt)
    else:
        raise ValueError(f"Unknown window: {window}")
    w_norm = np.sum(w)
    freqs = np.fft.rfftfreq(Nt, d=dt) * 2.0 * np.pi
    spec = np.fft.rfft(J * w) / w_norm
    return freqs / omega, spec


def sample_harmonics(orders: np.ndarray, spec: np.ndarray, target_ns: list[int]) -> dict[int, complex]:
    """Read harmonic amplitude at integer multiples n of omega by nearest bin."""
    out = {}
    for n in target_ns:
        idx = int(np.argmin(np.abs(orders - n)))
        out[n] = complex(spec[idx])
    return out


# ---------------------------------------------------------------------------
# Harper-Hofstadter model (units hbar = e = m* = w_c = ell_B = 1)
# ---------------------------------------------------------------------------

def hofstadter_params(q: int, sgn_B: int = 1) -> tuple[float, float, float]:
    """Return (a_q, t_q, phi_q) for flux sgn_B/q per plaquette with fixed m*=w_c=ell_B=1."""
    aq = np.sqrt(2.0 * np.pi / q)
    tq = q / (4.0 * np.pi)
    phi = sgn_B * 2.0 * np.pi / q
    return aq, tq, phi


def hofstadter_bloch(
    q: int,
    kx: np.ndarray,
    ky: np.ndarray,
    sgn_B: int = 1,
    pot_lambda: float = 0.0,
    pot_asym: float = 0.0,
):
    """Build Harper-Hofstadter Bloch Hamiltonian H(k), velocities vx, vy on magnetic unit cell q*aq x aq.

    Optional scalar potential V(x) = pot_lambda * [cos(2*pi*m/q) + pot_asym * sin(4*pi*m/q)]
    is periodic on the magnetic unit cell, preserves the gap for small |pot_lambda|, and breaks
    inversion symmetry when pot_asym != 0 (generating nonzero even harmonics n = 2, 4, ...).
    """
    aq, tq, phi = hofstadter_params(q, sgn_B)
    kx = np.asarray(kx, dtype=np.float64)
    ky = np.asarray(ky, dtype=np.float64)
    shape = kx.shape
    m = np.arange(q, dtype=np.float64)

    H = np.zeros(shape + (q, q), dtype=np.complex128)
    vx = np.zeros_like(H)
    vy = np.zeros_like(H)

    # Diagonal: -2 tq cos(ky*aq - m*phi) + 4 tq + V_m
    diag_arg = ky[..., None] * aq - m * phi
    diag_val = -2.0 * tq * np.cos(diag_arg) + 4.0 * tq
    if pot_lambda != 0.0:
        V_m = pot_lambda * (np.cos(2.0 * np.pi * m / q) + pot_asym * np.sin(4.0 * np.pi * m / q))
        diag_val = diag_val + V_m
    vy_diag = 2.0 * tq * aq * np.sin(diag_arg)

    idx = np.arange(q)
    H[..., idx, idx] = diag_val
    vy[..., idx, idx] = vy_diag

    # Off-diagonal: -tq e^{i kx aq} |m+1><m| + h.c.
    ph_p = np.exp(1.0j * kx * aq)
    ph_m = np.conj(ph_p)
    for j in range(q):
        jp = (j + 1) % q
        H[..., jp, j] += -tq * ph_p
        H[..., j, jp] += -tq * ph_m
        vx[..., jp, j] += -1.0j * tq * aq * ph_p
        vx[..., j, jp] += +1.0j * tq * aq * ph_m

    return H, vx, vy


def propagate_hofstadter_current(
    q: int,
    n_occ: int,
    A_func,
    ts: np.ndarray,
    Nk: int,
    sgn_B: int = 1,
    pot_lambda: float = 0.0,
    pot_asym: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Propagate the lowest n_occ filled Hofstadter bands under uniform A(t) (E = -dA/dt).

    Uses Crank-Nicolson / exact eigendecomposition midpoint step in canonical K-space.
    Returns (Jx, Jy, max_energy_per_e, initial_gap), normalized with electron charge -1
    and fixed carrier density n_nu = n_occ / (2*pi*ell_B^2) = n_occ / (2*pi).
    """
    aq, _, _ = hofstadter_params(q, sgn_B)
    # Magnetic BZ: [0, 2pi/(q*aq)) x [0, 2pi/aq)
    kxs = np.linspace(0.0, 2.0 * np.pi / (q * aq), Nk, endpoint=False)
    kys = np.linspace(0.0, 2.0 * np.pi / aq, Nk, endpoint=False)
    KX, KY = np.meshgrid(kxs, kys, indexing="ij")
    KX = KX.ravel()
    KY = KY.ravel()
    K = len(KX)

    # Note: for pot_lambda = 0, H is invariant under shifting ky by 2pi/(q*aq) up to cyclic site shift!
    # We integrate explicitly over the full magnetic BZ (Nk x Nk) for complete generality.
    Ax0, Ay0 = A_func(ts[0])
    H0, _, _ = hofstadter_bloch(q, KX + Ax0, KY + Ay0, sgn_B, pot_lambda, pot_asym)
    evals0, evecs0 = np.linalg.eigh(H0)
    init_gap = float(np.min(evals0[:, n_occ] - evals0[:, n_occ - 1]))
    psi = evecs0[:, :, :n_occ].copy()  # (K, q, n_occ)

    Nt = len(ts)
    dt = float(ts[1] - ts[0])
    Jx = np.zeros(Nt, dtype=np.float64)
    Jy = np.zeros(Nt, dtype=np.float64)
    max_E = 0.0
    # Magnetic cell area = q * aq^2 = 2*pi (independent of q!).
    # J(t) = -(1 / A_cell) * mean_K sum_{j=0}^{n_occ-1} <psi_j | v | psi_j>.
    area_inv = 1.0 / (2.0 * np.pi)

    for m in range(Nt):
        Ax, Ay = A_func(ts[m])
        Hm, vxm, vym = hofstadter_bloch(q, KX + Ax, KY + Ay, sgn_B, pot_lambda, pot_asym)
        Jx[m] = -area_inv * np.mean(np.real(np.einsum("kia,kij,kja->k", psi.conj(), vxm, psi)))
        Jy[m] = -area_inv * np.mean(np.real(np.einsum("kia,kij,kja->k", psi.conj(), vym, psi)))
        Em = float(np.mean(np.real(np.einsum("kia,kij,kja->k", psi.conj(), Hm, psi))) / max(n_occ, 1))
        if Em > max_E:
            max_E = Em
        if m + 1 < Nt:
            t_mid = 0.5 * (ts[m] + ts[m + 1])
            Axm, Aym = A_func(t_mid)
            Hmid, _, _ = hofstadter_bloch(q, KX + Axm, KY + Aym, sgn_B, pot_lambda, pot_asym)
            # Exact midpoint exponential via batched eigh (exact unitarity, 1e-15 accuracy)
            ev, vec = np.linalg.eigh(Hmid)
            ph = np.exp(-1.0j * ev * dt)
            proj = np.einsum("kji,kja->kia", vec.conj(), psi)
            proj *= ph[:, :, None]
            psi = np.einsum("kij,kja->kia", vec, proj)

    return Jx, Jy, max_E, init_gap


def solve_kohn_ode(E_func, ts: np.ndarray, nu: int, sgn_B: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """Exact continuum Landau-level current via RK4 integration of dJ/dt = (|nu|/2pi) E + Omega_c J.

    Units hbar = e = m* = w_c = ell_B = 1. Here nu is signed Chern number (with sgn_B = sign of B),
    so n_nu = |nu| / (2*pi) and dJ_x/dt = n_nu E_x - sgn_B J_y, dJ_y/dt = n_nu E_y + sgn_B J_x.
    """
    n_nu = abs(nu) / (2.0 * np.pi)
    wc = float(sgn_B)

    def rhs(t: float, J: np.ndarray) -> np.ndarray:
        Ex, Ey = E_func(t)
        return np.array([n_nu * Ex - wc * J[1], n_nu * Ey + wc * J[0]], dtype=np.float64)

    Nt = len(ts)
    dt = float(ts[1] - ts[0])
    J = np.zeros((Nt, 2), dtype=np.float64)
    y = np.zeros(2, dtype=np.float64)
    for m in range(Nt - 1):
        t = float(ts[m])
        k1 = rhs(t, y)
        k2 = rhs(t + 0.5 * dt, y + 0.5 * dt * k1)
        k3 = rhs(t + 0.5 * dt, y + 0.5 * dt * k2)
        k4 = rhs(t + dt, y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        J[m + 1] = y
    return J[:, 0], J[:, 1]


# ---------------------------------------------------------------------------
# 2-band periodic Bloch models from arXiv:2612.36038 (Eqs. 17-19) and QWZ
# ---------------------------------------------------------------------------

def make_H1_slice(M0: float = 2.0, kz: float = 0.0, t: float = 1.0, h0_amp: float = 0.0):
    """2D slice of H_1 from arXiv:2612.36038 Eq. (17) (QWZ-type, |C| in {0, 1})."""
    def H(kx, ky):
        dx = t * np.sin(kx)
        dy = t * np.sin(ky)
        dz = M0 - t * np.cos(kx) - t * np.cos(ky) - t * np.cos(kz)
        d0 = h0_amp * (np.cos(kx) + 0.6 * np.sin(2.0 * ky) + 0.3 * np.cos(kx + ky))
        return (
            d0[..., None, None] * PAULI_0
            + dx[..., None, None] * PAULI_X
            + dy[..., None, None] * PAULI_Y
            + dz[..., None, None] * PAULI_Z
        )

    def V(kx, ky):
        d0x = h0_amp * (-np.sin(kx) - 0.3 * np.sin(kx + ky))
        d0y = h0_amp * (1.2 * np.cos(2.0 * ky) - 0.3 * np.sin(kx + ky))
        vx = (
            d0x[..., None, None] * PAULI_0
            + (t * np.cos(kx))[..., None, None] * PAULI_X
            + (t * np.sin(kx))[..., None, None] * PAULI_Z
        )
        vy = (
            d0y[..., None, None] * PAULI_0
            + (t * np.cos(ky))[..., None, None] * PAULI_Y
            + (t * np.sin(ky))[..., None, None] * PAULI_Z
        )
        return vx, vy

    return H, V


def make_H2_slice(
    M0: float = 2.0,
    kz: float = 0.0,
    t: float = 1.0,
    txy: float = 1.0,
    h0_amp: float = 0.0,
    scale_fn=None,
    is_break: float = 0.0,
):
    """2D slice of H_2 from arXiv:2612.36038 Eq. (18) (double-Weyl slice, |C| = 2 for kz=0, M0=2).

    Optional:
      h0_amp   : adds scalar dispersion h0_amp*(cos kx + 0.5*sin 2ky + 0.3*cos(kx+ky)) * I.
      scale_fn : ('exp', alpha) multiplies traceless H by (1 + alpha*cos kx), preserving eigenstates & C.
      is_break : adds is_break * sin(kx) * sigma_z (breaks inversion symmetry so even harmonics appear).
    """
    alpha = 0.0 if scale_fn is None else float(scale_fn)

    def _f_and_df(kx):
        if alpha == 0.0:
            return np.ones_like(kx), np.zeros_like(kx)
        return 1.0 + alpha * np.cos(kx), -alpha * np.sin(kx)

    def _d_and_dd(kx, ky):
        dx = t * (np.cos(ky) - np.cos(kx))
        dy = txy * np.sin(kx) * np.sin(ky)
        dz = M0 - t * np.cos(kx) - t * np.cos(ky) - t * np.cos(kz) + is_break * np.sin(kx)
        ddx_x = t * np.sin(kx)
        ddx_y = -t * np.sin(ky)
        ddy_x = txy * np.cos(kx) * np.sin(ky)
        ddy_y = txy * np.sin(kx) * np.cos(ky)
        ddz_x = t * np.sin(kx) + is_break * np.cos(kx)
        ddz_y = t * np.sin(ky)
        return (dx, dy, dz), (ddx_x, ddy_x, ddz_x), (ddx_y, ddy_y, ddz_y)

    def H(kx, ky):
        kx = np.asarray(kx, dtype=np.float64)
        ky = np.asarray(ky, dtype=np.float64)
        f, _ = _f_and_df(kx)
        (dx, dy, dz), _, _ = _d_and_dd(kx, ky)
        d0 = h0_amp * (np.cos(kx) + 0.5 * np.sin(2.0 * ky) + 0.3 * np.cos(kx + ky))
        return (
            d0[..., None, None] * PAULI_0
            + (f * dx)[..., None, None] * PAULI_X
            + (f * dy)[..., None, None] * PAULI_Y
            + (f * dz)[..., None, None] * PAULI_Z
        )

    def V(kx, ky):
        kx = np.asarray(kx, dtype=np.float64)
        ky = np.asarray(ky, dtype=np.float64)
        f, dfx = _f_and_df(kx)
        (dx, dy, dz), (ddx_x, ddy_x, ddz_x), (ddx_y, ddy_y, ddz_y) = _d_and_dd(kx, ky)
        d0x = h0_amp * (-np.sin(kx) - 0.3 * np.sin(kx + ky))
        d0y = h0_amp * (1.0 * np.cos(2.0 * ky) - 0.3 * np.sin(kx + ky))
        vx = (
            d0x[..., None, None] * PAULI_0
            + (dfx * dx + f * ddx_x)[..., None, None] * PAULI_X
            + (dfx * dy + f * ddy_x)[..., None, None] * PAULI_Y
            + (dfx * dz + f * ddz_x)[..., None, None] * PAULI_Z
        )
        vy = (
            d0y[..., None, None] * PAULI_0
            + (f * ddx_y)[..., None, None] * PAULI_X
            + (f * ddy_y)[..., None, None] * PAULI_Y
            + (f * ddz_y)[..., None, None] * PAULI_Z
        )
        return vx, vy

    return H, V


def make_H3_slice(M: float = 0.0, kz: float = 0.0, t0: float = 1.0, t1: float = 0.25, t2: float = 0.5):
    """2D slice of H_3 from arXiv:2612.36038 Eq. (19) (triple-Weyl slice, |C| = 3).

    Expressed in primitive triangular reciprocal coordinates (u1, u2) with
    a*kx = 2*pi*(u1), a*sqrt(3)*ky = 2*pi*(2*u2 - u1), OR directly in Cartesian (kx, ky) with a = 1
    using the primitive BZ spanned by b1 = (2*pi, -2*pi/sqrt(3)), b2 = (0, 4*pi/sqrt(3)).
    """
    sq3 = np.sqrt(3.0)

    def H(kx, ky):
        kx = np.asarray(kx, dtype=np.float64)
        ky = np.asarray(ky, dtype=np.float64)
        dz = (
            2.0 * t2 * np.cos(kz)
            + t0 * (
                M
                - (2.0 / 3.0) * (np.cos(kx) + 2.0 * np.cos(0.5 * kx) * np.cos(0.5 * sq3 * ky))
                - (2.0 / 9.0) * (np.cos(sq3 * ky) + 2.0 * np.cos(1.5 * kx) * np.cos(0.5 * sq3 * ky))
            )
        )
        dx = 2.0 * t1 * (np.sin(2.0 * kx) - np.sin(kx + sq3 * ky) - np.sin(kx - sq3 * ky))
        dy = (2.0 * t1 / (3.0 * sq3)) * (
            -np.sin(2.0 * sq3 * ky) + np.sin(3.0 * kx + sq3 * ky) - np.sin(3.0 * kx - sq3 * ky)
        )
        return dx[..., None, None] * PAULI_X + dy[..., None, None] * PAULI_Y + dz[..., None, None] * PAULI_Z

    def V(kx, ky):
        kx = np.asarray(kx, dtype=np.float64)
        ky = np.asarray(ky, dtype=np.float64)
        ddz_x = t0 * (
            (2.0 / 3.0) * (np.sin(kx) + np.sin(0.5 * kx) * np.cos(0.5 * sq3 * ky))
            + (2.0 / 9.0) * (3.0 * np.sin(1.5 * kx) * np.cos(0.5 * sq3 * ky))
        )
        ddz_y = t0 * (
            (2.0 / 3.0) * (sq3 * np.cos(0.5 * kx) * np.sin(0.5 * sq3 * ky))
            + (2.0 / 9.0) * (sq3 * np.sin(sq3 * ky) + sq3 * np.cos(1.5 * kx) * np.sin(0.5 * sq3 * ky))
        )
        ddx_x = 2.0 * t1 * (2.0 * np.cos(2.0 * kx) - np.cos(kx + sq3 * ky) - np.cos(kx - sq3 * ky))
        ddx_y = 2.0 * t1 * (-sq3 * np.cos(kx + sq3 * ky) + sq3 * np.cos(kx - sq3 * ky))
        ddy_x = (2.0 * t1 / (3.0 * sq3)) * (
            3.0 * np.cos(3.0 * kx + sq3 * ky) - 3.0 * np.cos(3.0 * kx - sq3 * ky)
        )
        ddy_y = (2.0 * t1 / (3.0 * sq3)) * (
            -2.0 * sq3 * np.cos(2.0 * sq3 * ky) + sq3 * np.cos(3.0 * kx + sq3 * ky) + sq3 * np.cos(3.0 * kx - sq3 * ky)
        )
        vx = ddx_x[..., None, None] * PAULI_X + ddy_x[..., None, None] * PAULI_Y + ddz_x[..., None, None] * PAULI_Z
        vy = ddx_y[..., None, None] * PAULI_X + ddy_y[..., None, None] * PAULI_Y + ddz_y[..., None, None] * PAULI_Z
        return vx, vy

    # Primitive reciprocal lattice vectors for triangular lattice (periodicity of H_3):
    # Check: (kx, ky) -> (kx + 2pi, ky + 2pi/sqrt(3)) shifts 0.5*kx -> +pi, 0.5*sq3*ky -> +pi => cos*cos unchanged!
    b1 = np.array([2.0 * np.pi, 2.0 * np.pi / sq3])
    b2 = np.array([0.0, 4.0 * np.pi / sq3])
    bz_basis = np.column_stack([b1, b2])
    area = abs(np.linalg.det(bz_basis))
    cell_area = (2.0 * np.pi) ** 2 / area
    return H, V, bz_basis, cell_area


def make_smooth_pulse(E0: float, omega: float, eps: float, n_cyc: int, phi: float = 0.0, theta: float = 0.0):
    """Smooth sin^2-envelope monochromatic elliptical pulse E(t) = -dA/dt with exact zero A(0)=A(T)=0.

    We define A(t) = -(E0/omega) * sin^2(pi*t/T) * [cos(w*t+phi) e_x + eps*sin(w*t+phi) e_y] rotated by theta,
    so A(0) = A(T) = 0, integral E(t) dt = 0 identically, and E(t) = -dA/dt analytically!
    """
    T = 2.0 * np.pi * n_cyc / omega
    ct, st = np.cos(theta), np.sin(theta)
    A0 = E0 / omega
    norm = 1.0 / np.sqrt(1.0 + eps * eps)

    def A_func(t: float) -> tuple[float, float]:
        if t <= 0.0 or t >= T:
            return 0.0, 0.0
        s = np.sin(np.pi * t / T)
        env = s * s
        ax = -A0 * norm * env * np.cos(omega * t + phi)
        ay = -A0 * norm * env * eps * np.sin(omega * t + phi)
        return float(ct * ax - st * ay), float(st * ax + ct * ay)

    def E_func(t: float) -> tuple[float, float]:
        if t <= 0.0 or t >= T:
            return 0.0, 0.0
        u = np.pi * t / T
        env = np.sin(u) ** 2
        denv = (np.pi / T) * np.sin(2.0 * u)
        c = np.cos(omega * t + phi)
        sn = np.sin(omega * t + phi)
        ex = A0 * norm * (denv * c - env * omega * sn)
        ey = A0 * norm * eps * (denv * sn + env * omega * c)
        return float(ct * ex - st * ey), float(st * ex + ct * ey)

    return A_func, E_func, T
