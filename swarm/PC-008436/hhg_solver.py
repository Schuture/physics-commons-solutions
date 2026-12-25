"""Gauge-covariant 1D/2D two-band SBE / Bloch-vector HHG solver and topology diagnostics.

Supports:
- 1D Rice-Mele chain in physical orbital-position Bloch convention (r_A = -a/4, r_B = +a/4).
- 2D honeycomb Haldane model (with optional anisotropic NN hopping t_a and sublattice-asymmetric
  real NNN hopping gamma) in physical orbital-position Bloch convention
  (r_A = (0, -a_cc/2), r_B = (0, +a_cc/2), a_cc = a_0 / sqrt(3)).
- 2D spinful Kane-Mele model (lambda_R = 0) matching arXiv:2106.14263 Eq. (6), decomposed
  exactly into two decoupled spin sectors (t_2 = +lambda_SO, -lambda_SO, phi = pi/2).

Because H(k) = d(k) . sigma (plus possible scalar d_0(k) I which drops out of [H, rho] and
whose gradient integrates to zero over the BZ), the density matrix rho(k,t) = 0.5*(I + s . sigma)
evolves via the exact, gauge-singularity-free optical Bloch equation:
    ds/dt = 2 d(k_c) x s - (1/T1) (s_par - s_eq(k_c)) - (1/T2) s_perp,
where k_c = k + A(t), dhat = d/|d|, s_eq = -dhat, s_par = (s . dhat) dhat, s_perp = s - s_par.
For T1 = inf, T2 finite, this matches the Houston-basis SBE pure-dephasing term used in
arXiv:2106.14263. For finite T1, T2, CW driving relaxes cleanly to a unique T-periodic steady state.
"""

from dataclasses import dataclass
import math
import numpy as np
from numba import njit


# ---------------------------------------------------------------------------
# Physical / unit conversion constants (atomic units: hbar = e = m_e = 1)
# ---------------------------------------------------------------------------
AU_ENERGY_EV = 27.211386245988
AU_EFIELD_V_PER_M = 5.14220674763e11
AU_TIME_FS = 0.024188843265857
C_LIGHT_M_PER_S = 299792458.0


def wavelength_um_to_omega_au(wavelength_um: float) -> float:
    """Convert laser wavelength in micrometers to angular frequency in atomic units."""
    period_s = (wavelength_um * 1e-6) / C_LIGHT_M_PER_S
    period_au = period_s / (AU_TIME_FS * 1e-15)
    return 2.0 * np.pi / period_au


def mv_per_cm_to_au(e_mv_cm: float) -> float:
    """Convert electric field amplitude from MV/cm to atomic units."""
    return (e_mv_cm * 1e8) / AU_EFIELD_V_PER_M


# ---------------------------------------------------------------------------
# 1D Rice-Mele model (a = 1, r_A = -1/4, r_B = +1/4)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class RiceMeleParams:
    t1: float
    t2: float
    m: float
    a: float = 1.0


def rice_mele_d_and_grad(k: np.ndarray, p: RiceMeleParams):
    """Return d(k) shape (..., 3) and dd/dk shape (..., 3) for physical-basis Rice-Mele."""
    half = 0.5 * p.a * k
    ch, sh = np.cos(half), np.sin(half)
    # H_AB = t1 * e^{ik a/2} + t2 * e^{-ik a/2} = (t1+t2)cos(ka/2) + i(t1-t2)sin(ka/2) = d_x - i d_y
    dx = (p.t1 + p.t2) * ch
    dy = -(p.t1 - p.t2) * sh
    dz = np.full_like(k, p.m, dtype=float)
    d = np.stack([dx, dy, dz], axis=-1)

    ddx = -0.5 * p.a * (p.t1 + p.t2) * sh
    ddy = -0.5 * p.a * (p.t1 - p.t2) * ch
    ddz = np.zeros_like(k, dtype=float)
    dd = np.stack([ddx, ddy, ddz], axis=-1)
    return d, dd


def rice_mele_gap_stats(p: RiceMeleParams, nk: int = 2001):
    k = np.linspace(-np.pi / p.a, np.pi / p.a, nk, endpoint=False)
    d, _ = rice_mele_d_and_grad(k, p)
    eg = 2.0 * np.linalg.norm(d, axis=-1)
    return float(eg.min()), float(eg.max())


def rice_mele_shift_vector(k: np.ndarray, p: RiceMeleParams, eps: float = 1e-6):
    """Gauge-invariant shift vector R_cv(k) = A_cc - A_vv - d_k arg(d_cv) for Rice-Mele."""
    def eig_pair(kq):
        d, dd = rice_mele_d_and_grad(kq, p)
        H = np.zeros(kq.shape + (2, 2), dtype=complex)
        H[..., 0, 0] = d[..., 2]
        H[..., 1, 1] = -d[..., 2]
        H[..., 0, 1] = d[..., 0] - 1j * d[..., 1]
        H[..., 1, 0] = d[..., 0] + 1j * d[..., 1]
        evals, evecs = np.linalg.eigh(H)
        V = np.zeros_like(H)
        V[..., 0, 0] = dd[..., 2]
        V[..., 1, 1] = -dd[..., 2]
        V[..., 0, 1] = dd[..., 0] - 1j * dd[..., 1]
        V[..., 1, 0] = dd[..., 0] + 1j * dd[..., 1]
        return evals, evecs[..., 0], evecs[..., 1], V

    em, uvm, ucm, Vm = eig_pair(k - eps)
    e0, uv0, uc0, V0 = eig_pair(k)
    ep, uvp, ucp, Vp = eig_pair(k + eps)

    def align(u_ref, u):
        ov = np.sum(np.conj(u_ref) * u, axis=-1)
        return u * np.conj(ov / np.abs(ov))[..., None]

    uvm, uvp = align(uv0, uvm), align(uv0, uvp)
    ucm, ucp = align(uc0, ucm), align(uc0, ucp)

    Avv = np.real(1j * np.sum(np.conj(uv0) * (uvp - uvm) / (2.0 * eps), axis=-1))
    Acc = np.real(1j * np.sum(np.conj(uc0) * (ucp - ucm) / (2.0 * eps), axis=-1))

    def dcv_elem(ev, uv, uc, V):
        vcv = np.sum(np.conj(uc) * np.einsum('...ij,...j->...i', V, uv), axis=-1)
        return 1j * vcv / (ev[..., 0] - ev[..., 1])

    dcvm = dcv_elem(em, uvm, ucm, Vm)
    dcv0 = dcv_elem(e0, uv0, uc0, V0)
    dcvp = dcv_elem(ep, uvp, ucp, Vp)
    darg = np.angle(dcvp * np.conj(dcvm)) / (2.0 * eps)
    return Acc - Avv - darg, np.abs(dcv0)


# ---------------------------------------------------------------------------
# 2D Honeycomb Haldane (+ anisotropic t_a + sublattice-asymmetric NNN gamma)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class HaldaneParams:
    t1: float
    t_a: float
    delta: float
    gamma: float
    t2: float
    phi: float = 0.5 * np.pi
    a0: float = 1.0


def honeycomb_vectors(a0: float = 1.0):
    a1 = np.array([0.5 * a0, 0.5 * np.sqrt(3.0) * a0])
    a2 = np.array([-0.5 * a0, 0.5 * np.sqrt(3.0) * a0])
    G1 = (2.0 * np.pi / a0) * np.array([1.0, 1.0 / np.sqrt(3.0)])
    G2 = (2.0 * np.pi / a0) * np.array([-1.0, 1.0 / np.sqrt(3.0)])
    acc = a0 / np.sqrt(3.0)
    rA = np.array([0.0, -0.5 * acc])
    rB = np.array([0.0, 0.5 * acc])
    d1 = np.array([0.0, acc])
    d2 = d1 - a1
    d3 = d1 - a2
    b1 = d3 - d2
    b2 = d2 - d1
    b3 = d1 - d3
    return a1, a2, G1, G2, rA, rB, (d1, d2, d3), (b1, b2, b3)


def haldane_d_and_grad(kx: np.ndarray, ky: np.ndarray, p: HaldaneParams):
    _, _, _, _, _, _, (d1, d2, d3), (b1, b2, b3) = honeycomb_vectors(p.a0)
    ts = (p.t_a, p.t1, p.t1)
    dx = np.zeros_like(kx, dtype=float)
    dy = np.zeros_like(kx, dtype=float)
    ddx_x = np.zeros_like(kx, dtype=float)
    ddx_y = np.zeros_like(kx, dtype=float)
    ddy_x = np.zeros_like(kx, dtype=float)
    ddy_y = np.zeros_like(kx, dtype=float)
    for t_al, dv in zip(ts, (d1, d2, d3)):
        ph = kx * dv[0] + ky * dv[1]
        cp, sp = np.cos(ph), np.sin(ph)
        dx += t_al * cp
        dy -= t_al * sp
        ddx_x += -t_al * dv[0] * sp
        ddx_y += -t_al * dv[1] * sp
        ddy_x += -t_al * dv[0] * cp
        ddy_y += -t_al * dv[1] * cp

    dz = np.full_like(kx, p.delta, dtype=float)
    ddz_x = np.zeros_like(kx, dtype=float)
    ddz_y = np.zeros_like(kx, dtype=float)
    c_t2 = -2.0 * p.t2 * np.sin(p.phi)
    for bv in (b1, b2, b3):
        ph = kx * bv[0] + ky * bv[1]
        cp, sp = np.cos(ph), np.sin(ph)
        if p.gamma != 0.0:
            dz += p.gamma * cp
            ddz_x += -p.gamma * bv[0] * sp
            ddz_y += -p.gamma * bv[1] * sp
        if c_t2 != 0.0:
            dz += c_t2 * sp
            ddz_x += c_t2 * bv[0] * cp
            ddz_y += c_t2 * bv[1] * cp

    return (
        np.stack([dx, dy, dz], axis=-1),
        np.stack([ddx_x, ddy_x, ddz_x], axis=-1),
        np.stack([ddx_y, ddy_y, ddz_y], axis=-1),
    )


def haldane_bz_grid(nk: int, a0: float = 1.0):
    _, _, G1, G2, _, _, _, _ = honeycomb_vectors(a0)
    s = np.linspace(0.0, 1.0, nk, endpoint=False)
    s1, s2 = np.meshgrid(s, s, indexing='ij')
    kx = s1 * G1[0] + s2 * G2[0]
    ky = s1 * G1[1] + s2 * G2[1]
    return kx, ky, s1, s2, G1, G2


def haldane_gap_and_chern(p: HaldaneParams, nk: int = 80):
    kx, ky, _, _, G1, G2 = haldane_bz_grid(nk, p.a0)
    d, _, _ = haldane_d_and_grad(kx, ky, p)
    norm = np.linalg.norm(d, axis=-1)
    eg_direct_min = float(2.0 * norm.min())
    eg_direct_max = float(2.0 * norm.max())
    if abs(np.cos(p.phi)) > 1e-15:
        _, _, _, _, _, _, _, (b1, b2, b3) = honeycomb_vectors(p.a0)
        d0 = np.zeros_like(kx)
        for bv in (b1, b2, b3):
            d0 += 2.0 * p.t2 * np.cos(p.phi) * np.cos(kx * bv[0] + ky * bv[1])
    else:
        d0 = np.zeros_like(kx)
    e_v, e_c = d0 - norm, d0 + norm
    eg_indirect = float(e_c.min() - e_v.max())

    _, _, _, _, rA, rB, _, _ = honeycomb_vectors(p.a0)

    def occ_state(kx_arr, ky_arr):
        da, _, _ = haldane_d_and_grad(kx_arr, ky_arr, p)
        H = np.zeros(kx_arr.shape + (2, 2), dtype=complex)
        H[..., 0, 0] = da[..., 2]
        H[..., 1, 1] = -da[..., 2]
        H[..., 0, 1] = da[..., 0] - 1j * da[..., 1]
        H[..., 1, 0] = da[..., 0] + 1j * da[..., 1]
        _, vecs = np.linalg.eigh(H)
        return vecs[..., 0]

    u = occ_state(kx, ky)
    # Physical-basis boundary twist D_G = diag(exp(-i G.rA), exp(-i G.rB)),
    # since H(k+G) = D_G H(k) D_G^dagger for H_01(k) = sum t_al exp(+i k.delta_al), delta_1 = rB - rA.
    ph1 = np.array([np.exp(-1j * np.dot(G1, rA)), np.exp(-1j * np.dot(G1, rB))])
    ph2 = np.array([np.exp(-1j * np.dot(G2, rA)), np.exp(-1j * np.dot(G2, rB))])

    u_i1 = np.roll(u, -1, axis=0)
    u_i1[-1, :] = u[0, :] * ph1[None, :]
    u_j1 = np.roll(u, -1, axis=1)
    u_j1[:, -1] = u[:, 0] * ph2[None, :]

    U1 = np.sum(np.conj(u) * u_i1, axis=-1)
    U2 = np.sum(np.conj(u) * u_j1, axis=-1)
    U1 = U1 / np.abs(U1)
    U2 = U2 / np.abs(U2)

    plaq = U1 * np.roll(U2, -1, axis=0) * np.conj(np.roll(U1, -1, axis=1)) * np.conj(U2)
    chern = float(np.sum(np.angle(plaq)) / (2.0 * np.pi))
    return {
        "eg_direct_min": eg_direct_min,
        "eg_direct_max": eg_direct_max,
        "eg_indirect": eg_indirect,
        "chern_fhs": chern,
        "chern_int": int(round(chern)),
    }


def haldane_shift_vector_y(kx: np.ndarray, ky: np.ndarray, p: HaldaneParams, eps: float = 1e-5):
    def eig_pack(kxa, kya):
        da, _, gy = haldane_d_and_grad(kxa, kya, p)
        H = np.zeros(kxa.shape + (2, 2), dtype=complex)
        H[..., 0, 0] = da[..., 2]
        H[..., 1, 1] = -da[..., 2]
        H[..., 0, 1] = da[..., 0] - 1j * da[..., 1]
        H[..., 1, 0] = da[..., 0] + 1j * da[..., 1]
        ev, vecs = np.linalg.eigh(H)
        Vy = np.zeros_like(H)
        Vy[..., 0, 0] = gy[..., 2]
        Vy[..., 1, 1] = -gy[..., 2]
        Vy[..., 0, 1] = gy[..., 0] - 1j * gy[..., 1]
        Vy[..., 1, 0] = gy[..., 0] + 1j * gy[..., 1]
        return ev, vecs[..., 0], vecs[..., 1], Vy

    em, uvm, ucm, Vm = eig_pack(kx, ky - eps)
    e0, uv0, uc0, V0 = eig_pack(kx, ky)
    ep, uvp, ucp, Vp = eig_pack(kx, ky + eps)

    def align(u_ref, u):
        ov = np.sum(np.conj(u_ref) * u, axis=-1)
        return u * np.conj(ov / np.abs(ov))[..., None]

    uvm, uvp = align(uv0, uvm), align(uv0, uvp)
    ucm, ucp = align(uc0, ucm), align(uc0, ucp)

    Avv = np.real(1j * np.sum(np.conj(uv0) * (uvp - uvm) / (2.0 * eps), axis=-1))
    Acc = np.real(1j * np.sum(np.conj(uc0) * (ucp - ucm) / (2.0 * eps), axis=-1))

    def dcv(ev, uv, uc, Vy):
        vcv = np.sum(np.conj(uc) * np.einsum('...ij,...j->...i', Vy, uv), axis=-1)
        return 1j * vcv / (ev[..., 0] - ev[..., 1])

    dcvm = dcv(em, uvm, ucm, Vm)
    dcv0 = dcv(e0, uv0, uc0, V0)
    dcvp = dcv(ep, uvp, ucp, Vp)
    darg = np.angle(dcvp * np.conj(dcvm)) / (2.0 * eps)
    return Acc - Avv - darg, np.abs(dcv0)


# ---------------------------------------------------------------------------
# Drive waveforms A(t) = -int E(t) dt
# ---------------------------------------------------------------------------
def make_cw_vector_potential(E0: float, omega: float, eps: float = 0.0, pol_angle: float = 0.0):
    norm = np.sqrt(1.0 + eps * eps)
    A_par = E0 / (omega * norm)
    A_perp = E0 * eps / (omega * norm)
    cp, sp = np.cos(pol_angle), np.sin(pol_angle)

    def A_fn(t):
        ap = -A_par * np.sin(omega * t)
        aq = A_perp * np.cos(omega * t)
        return (ap * cp - aq * sp, ap * sp + aq * cp)

    return A_fn


def make_gaussian_pulse_A(
    E0: float, omega: float, fwhm: float, t_center: float = 0.0,
    eps: float = 0.0, pol_angle: float = 0.0, cep: float = 0.0,
):
    norm = np.sqrt(1.0 + eps * eps)
    A_par = E0 / (omega * norm)
    A_perp = E0 * eps / (omega * norm)
    alpha = 4.0 * np.log(2.0) / (fwhm * fwhm)
    cp, sp = np.cos(pol_angle), np.sin(pol_angle)

    def A_fn(t):
        tau = t - t_center
        env = np.exp(-alpha * tau * tau)
        ph = omega * tau + cep
        ap = -A_par * env * np.sin(ph)
        aq = A_perp * env * np.cos(ph)
        return (ap * cp - aq * sp, ap * sp + aq * cp)

    return A_fn


def eval_A_rk4_nodes(A_fn, t_grid: np.ndarray):
    """Precompute A at t_n and midpoints t_n + dt/2 for fast njit integration."""
    t_mid = 0.5 * (t_grid[:-1] + t_grid[1:])
    Ax, Ay = A_fn(t_grid)
    Amx, Amy = A_fn(t_mid)
    return (
        np.ascontiguousarray(Ax, dtype=np.float64),
        np.ascontiguousarray(Ay, dtype=np.float64),
        np.ascontiguousarray(Amx, dtype=np.float64),
        np.ascontiguousarray(Amy, dtype=np.float64),
    )


# ---------------------------------------------------------------------------
# Fast single-threaded Numba RK4 kernels (with independent T1, T2)
# ---------------------------------------------------------------------------
@njit(cache=False)
def _haldane_d_scalar(kx, ky, t1, t_a, delta, gamma, c_t2, d1x, d1y, d2x, d2y, d3x, d3y, b1x, b1y, b2x, b2y, b3x, b3y):
    p1 = kx * d1x + ky * d1y
    p2 = kx * d2x + ky * d2y
    p3 = kx * d3x + ky * d3y
    dx = t_a * math.cos(p1) + t1 * (math.cos(p2) + math.cos(p3))
    dy = -(t_a * math.sin(p1) + t1 * (math.sin(p2) + math.sin(p3)))
    q1 = kx * b1x + ky * b1y
    q2 = kx * b2x + ky * b2y
    q3 = kx * b3x + ky * b3y
    dz = delta + gamma * (math.cos(q1) + math.cos(q2) + math.cos(q3)) + c_t2 * (math.sin(q1) + math.sin(q2) + math.sin(q3))
    return dx, dy, dz


@njit(cache=False)
def _bloch_rhs_scalar(sx, sy, sz, dx, dy, dz, inv_T1, inv_T2):
    # 2 d x s
    rx = 2.0 * (dy * sz - dz * sy)
    ry = 2.0 * (dz * sx - dx * sz)
    rz = 2.0 * (dx * sy - dy * sx)
    if inv_T1 != 0.0 or inv_T2 != 0.0:
        d2 = dx * dx + dy * dy + dz * dz
        dn = math.sqrt(d2)
        ux, uy, uz = dx / dn, dy / dn, dz / dn
        sp = sx * ux + sy * uy + sz * uz
        spx, spy, spz = sp * ux, sp * uy, sp * uz
        sqx, sqy, sqz = sx - spx, sy - spy, sz - spz
        if inv_T1 != 0.0:
            # -(s_par - (-u)) / T1 = -(s_par + u) / T1
            rx -= inv_T1 * (spx + ux)
            ry -= inv_T1 * (spy + uy)
            rz -= inv_T1 * (spz + uz)
        if inv_T2 != 0.0:
            rx -= inv_T2 * sqx
            ry -= inv_T2 * sqy
            rz -= inv_T2 * sqz
    return rx, ry, rz


@njit(cache=False)
def _haldane_rk4_kernel(
    kx_flat, ky_flat, t_grid, Ax, Ay, Amx, Amy,
    t1, t_a, delta, gamma, c_t2,
    d1x, d1y, d2x, d2y, d3x, d3y,
    b1x, b1y, b2x, b2y, b3x, b3y,
    inv_T1, inv_T2,
):
    nk = kx_flat.shape[0]
    nt = t_grid.shape[0]
    jx = np.zeros(nt, dtype=np.float64)
    jy = np.zeros(nt, dtype=np.float64)
    ax0, ay0 = Ax[0], Ay[0]
    for ik in range(nk):
        k0x, k0y = kx_flat[ik], ky_flat[ik]
        dx0, dy0, dz0 = _haldane_d_scalar(k0x + ax0, k0y + ay0, t1, t_a, delta, gamma, c_t2,
                                          d1x, d1y, d2x, d2y, d3x, d3y, b1x, b1y, b2x, b2y, b3x, b3y)
        dn0 = math.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0)
        sx, sy, sz = -dx0 / dn0, -dy0 / dn0, -dz0 / dn0

        for it in range(nt):
            kcx = k0x + Ax[it]
            kcy = k0y + Ay[it]
            p1 = kcx * d1x + kcy * d1y
            p2 = kcx * d2x + kcy * d2y
            p3 = kcx * d3x + kcy * d3y
            c1, s1 = math.cos(p1), math.sin(p1)
            c2, s2 = math.cos(p2), math.sin(p2)
            c3, s3 = math.cos(p3), math.sin(p3)
            dx = t_a * c1 + t1 * (c2 + c3)
            dy = -(t_a * s1 + t1 * (s2 + s3))
            q1 = kcx * b1x + kcy * b1y
            q2 = kcx * b2x + kcy * b2y
            q3 = kcx * b3x + kcy * b3y
            cq1, sq1 = math.cos(q1), math.sin(q1)
            cq2, sq2 = math.cos(q2), math.sin(q2)
            cq3, sq3 = math.cos(q3), math.sin(q3)
            dz = delta + gamma * (cq1 + cq2 + cq3) + c_t2 * (sq1 + sq2 + sq3)

            gxx = -(t_a * d1x * s1 + t1 * d2x * s2 + t1 * d3x * s3)
            gxy = -(t_a * d1x * c1 + t1 * d2x * c2 + t1 * d3x * c3)
            gxz = -gamma * (b1x * sq1 + b2x * sq2 + b3x * sq3) + c_t2 * (b1x * cq1 + b2x * cq2 + b3x * cq3)

            gyx = -(t_a * d1y * s1 + t1 * d2y * s2 + t1 * d3y * s3)
            gyy = -(t_a * d1y * c1 + t1 * d2y * c2 + t1 * d3y * c3)
            gyz = -gamma * (b1y * sq1 + b2y * sq2 + b3y * sq3) + c_t2 * (b1y * cq1 + b2y * cq2 + b3y * cq3)

            jx[it] += sx * gxx + sy * gxy + sz * gxz
            jy[it] += sx * gyx + sy * gyy + sz * gyz

            if it == nt - 1:
                break
            dt = t_grid[it + 1] - t_grid[it]
            dmx, dmy, dmz = _haldane_d_scalar(k0x + Amx[it], k0y + Amy[it], t1, t_a, delta, gamma, c_t2,
                                              d1x, d1y, d2x, d2y, d3x, d3y, b1x, b1y, b2x, b2y, b3x, b3y)
            dnx, dny, dnz = _haldane_d_scalar(k0x + Ax[it + 1], k0y + Ay[it + 1], t1, t_a, delta, gamma, c_t2,
                                              d1x, d1y, d2x, d2y, d3x, d3y, b1x, b1y, b2x, b2y, b3x, b3y)
            k1x, k1y, k1z = _bloch_rhs_scalar(sx, sy, sz, dx, dy, dz, inv_T1, inv_T2)
            k2x, k2y, k2z = _bloch_rhs_scalar(sx + 0.5 * dt * k1x, sy + 0.5 * dt * k1y, sz + 0.5 * dt * k1z,
                                              dmx, dmy, dmz, inv_T1, inv_T2)
            k3x, k3y, k3z = _bloch_rhs_scalar(sx + 0.5 * dt * k2x, sy + 0.5 * dt * k2y, sz + 0.5 * dt * k2z,
                                              dmx, dmy, dmz, inv_T1, inv_T2)
            k4x, k4y, k4z = _bloch_rhs_scalar(sx + dt * k3x, sy + dt * k3y, sz + dt * k3z,
                                              dnx, dny, dnz, inv_T1, inv_T2)
            sx += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            sy += (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
            sz += (dt / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)

    inv_nk = 1.0 / nk
    return jx * inv_nk, jy * inv_nk


@njit(cache=False)
def _ricemele_rk4_kernel(k_arr, t_grid, Ax, Amx, t1, t2, m, a, inv_T1, inv_T2):
    nk = k_arr.shape[0]
    nt = t_grid.shape[0]
    j = np.zeros(nt, dtype=np.float64)
    hp = 0.5 * a
    tp = t1 + t2
    tm = t1 - t2
    for ik in range(nk):
        k0 = k_arr[ik]
        h0 = hp * (k0 + Ax[0])
        dx0 = tp * math.cos(h0)
        dy0 = -tm * math.sin(h0)
        dz0 = m
        dn0 = math.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0)
        sx, sy, sz = -dx0 / dn0, -dy0 / dn0, -dz0 / dn0
        for it in range(nt):
            h = hp * (k0 + Ax[it])
            ch, sh = math.cos(h), math.sin(h)
            dx, dy, dz = tp * ch, -tm * sh, m
            gx, gy = -hp * tp * sh, -hp * tm * ch
            j[it] += sx * gx + sy * gy
            if it == nt - 1:
                break
            dt = t_grid[it + 1] - t_grid[it]
            hm = hp * (k0 + Amx[it])
            dmx, dmy = tp * math.cos(hm), -tm * math.sin(hm)
            hn = hp * (k0 + Ax[it + 1])
            dnx, dny = tp * math.cos(hn), -tm * math.sin(hn)
            k1x, k1y, k1z = _bloch_rhs_scalar(sx, sy, sz, dx, dy, dz, inv_T1, inv_T2)
            k2x, k2y, k2z = _bloch_rhs_scalar(sx + 0.5 * dt * k1x, sy + 0.5 * dt * k1y, sz + 0.5 * dt * k1z,
                                              dmx, dmy, m, inv_T1, inv_T2)
            k3x, k3y, k3z = _bloch_rhs_scalar(sx + 0.5 * dt * k2x, sy + 0.5 * dt * k2y, sz + 0.5 * dt * k2z,
                                              dmx, dmy, m, inv_T1, inv_T2)
            k4x, k4y, k4z = _bloch_rhs_scalar(sx + dt * k3x, sy + dt * k3y, sz + dt * k3z,
                                              dnx, dny, m, inv_T1, inv_T2)
            sx += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            sy += (dt / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
            sz += (dt / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
    return j / nk


def _rhs_bloch_np(s, d, inv_T1, inv_T2):
    out = 2.0 * np.cross(d, s)
    if inv_T1 != 0.0 or inv_T2 != 0.0:
        dn = np.linalg.norm(d, axis=-1, keepdims=True)
        u = d / dn
        sp = np.sum(s * u, axis=-1, keepdims=True) * u
        sq = s - sp
        if inv_T1 != 0.0:
            out -= inv_T1 * (sp + u)
        if inv_T2 != 0.0:
            out -= inv_T2 * sq
    return out


def simulate_1d_ricemele(
    p: RiceMeleParams, A_fn, t_grid: np.ndarray, nk: int = 400,
    T1: float = np.inf, T2: float = np.inf, method: str = "rk4",
):
    k = np.linspace(-np.pi / p.a, np.pi / p.a, nk, endpoint=False)
    inv_T1 = 0.0 if np.isinf(T1) else 1.0 / T1
    inv_T2 = 0.0 if np.isinf(T2) else 1.0 / T2
    if method == "rk4":
        Ax, _, Amx, _ = eval_A_rk4_nodes(A_fn, t_grid)
        return _ricemele_rk4_kernel(k, np.ascontiguousarray(t_grid, dtype=np.float64), Ax, Amx,
                                    p.t1, p.t2, p.m, p.a, inv_T1, inv_T2)
    if method == "rodrigues":
        if inv_T1 != 0.0 or inv_T2 != 0.0:
            raise ValueError("rodrigues integrator is for unitary evolution (T1=T2=inf)")
        Ax, _, Amx, _ = eval_A_rk4_nodes(A_fn, t_grid)
        d0, _ = rice_mele_d_and_grad(k + Ax[0], p)
        s = -d0 / np.linalg.norm(d0, axis=-1, keepdims=True)
        j = np.empty(len(t_grid), dtype=float)
        for it in range(len(t_grid)):
            _, dd = rice_mele_d_and_grad(k + Ax[it], p)
            j[it] = float(np.mean(np.sum(s * dd, axis=-1)))
            if it == len(t_grid) - 1:
                break
            dt = float(t_grid[it + 1] - t_grid[it])
            dm, _ = rice_mele_d_and_grad(k + Amx[it], p)
            dn = np.linalg.norm(dm, axis=-1, keepdims=True)
            u = dm / dn
            ang = 2.0 * dn * dt
            ca, sa = np.cos(ang), np.sin(ang)
            s = s * ca + np.cross(u, s) * sa + u * np.sum(u * s, axis=-1, keepdims=True) * (1.0 - ca)
        return j
    raise ValueError(f"Unknown method: {method}")


def simulate_2d_haldane(
    p: HaldaneParams, A_fn, t_grid: np.ndarray, nk: int = 72,
    T1: float = np.inf, T2: float = np.inf, method: str = "rk4",
):
    kx, ky, _, _, _, _ = haldane_bz_grid(nk, p.a0)
    inv_T1 = 0.0 if np.isinf(T1) else 1.0 / T1
    inv_T2 = 0.0 if np.isinf(T2) else 1.0 / T2
    if method == "rk4":
        _, _, _, _, _, _, (d1, d2, d3), (b1, b2, b3) = honeycomb_vectors(p.a0)
        Ax, Ay, Amx, Amy = eval_A_rk4_nodes(A_fn, t_grid)
        c_t2 = -2.0 * p.t2 * math.sin(p.phi)
        return _haldane_rk4_kernel(
            np.ascontiguousarray(kx.ravel(), dtype=np.float64),
            np.ascontiguousarray(ky.ravel(), dtype=np.float64),
            np.ascontiguousarray(t_grid, dtype=np.float64),
            Ax, Ay, Amx, Amy,
            p.t1, p.t_a, p.delta, p.gamma, c_t2,
            d1[0], d1[1], d2[0], d2[1], d3[0], d3[1],
            b1[0], b1[1], b2[0], b2[1], b3[0], b3[1],
            inv_T1, inv_T2,
        )
    if method == "rodrigues":
        if inv_T1 != 0.0 or inv_T2 != 0.0:
            raise ValueError("rodrigues integrator is for unitary evolution (T1=T2=inf)")
        Ax, Ay, Amx, Amy = eval_A_rk4_nodes(A_fn, t_grid)
        d0, _, _ = haldane_d_and_grad(kx + Ax[0], ky + Ay[0], p)
        s = -d0 / np.linalg.norm(d0, axis=-1, keepdims=True)
        jx = np.empty(len(t_grid), dtype=float)
        jy = np.empty(len(t_grid), dtype=float)
        for it in range(len(t_grid)):
            _, gx, gy = haldane_d_and_grad(kx + Ax[it], ky + Ay[it], p)
            jx[it] = float(np.mean(np.sum(s * gx, axis=-1)))
            jy[it] = float(np.mean(np.sum(s * gy, axis=-1)))
            if it == len(t_grid) - 1:
                break
            dt = float(t_grid[it + 1] - t_grid[it])
            dm, _, _ = haldane_d_and_grad(kx + Amx[it], ky + Amy[it], p)
            dn = np.linalg.norm(dm, axis=-1, keepdims=True)
            u = dm / dn
            ang = 2.0 * dn * dt
            ca, sa = np.cos(ang), np.sin(ang)
            s = s * ca + np.cross(u, s) * sa + u * np.sum(u * s, axis=-1, keepdims=True) * (1.0 - ca)
        return jx, jy
    raise ValueError(f"Unknown method: {method}")


def simulate_2d_kanemele(
    t1: float, t_a: float, lam_v: float, gamma: float, lam_so: float, a0: float,
    A_fn, t_grid: np.ndarray, nk: int = 72,
    T1: float = np.inf, T2: float = np.inf, method: str = "rk4",
):
    p_up = HaldaneParams(t1=t1, t_a=t_a, delta=lam_v, gamma=gamma, t2=lam_so, phi=0.5 * np.pi, a0=a0)
    p_dn = HaldaneParams(t1=t1, t_a=t_a, delta=lam_v, gamma=gamma, t2=-lam_so, phi=0.5 * np.pi, a0=a0)
    jx_u, jy_u = simulate_2d_haldane(p_up, A_fn, t_grid, nk=nk, T1=T1, T2=T2, method=method)
    jx_d, jy_d = simulate_2d_haldane(p_dn, A_fn, t_grid, nk=nk, T1=T1, T2=T2, method=method)
    return jx_u + jx_d, jy_u + jy_d


def simulate_cw_steady_state(sim_fn, omega: float, steps_per_cycle: int = 400, n_warmup: int = 12):
    T = 2.0 * np.pi / omega
    dt = T / steps_per_cycle
    nt_total = (n_warmup + 1) * steps_per_cycle + 1
    t_grid = np.arange(nt_total) * dt
    res = sim_fn(t_grid)
    sl = slice(-steps_per_cycle - 1, -1)
    if isinstance(res, tuple):
        return t_grid[sl], tuple(arr[sl] for arr in res)
    return t_grid[sl], res[sl]


def harmonic_coeffs_cw(t_cycle: np.ndarray, j_cycle: np.ndarray, omega: float, max_n: int = 25):
    n = np.arange(1, max_n + 1)
    phase_mat = np.exp(1j * np.outer(n, omega * t_cycle))
    J_n = (phase_mat @ j_cycle) / len(t_cycle)
    E_n = -1j * n * omega * J_n
    return n, J_n, E_n


def harmonic_coeffs_pulse(t_grid: np.ndarray, j_t: np.ndarray, omega: float, t_center: float = 0.0, max_n: int = 25):
    dt = float(t_grid[1] - t_grid[0])
    win = np.hanning(len(t_grid))
    j_win = j_t * win
    n = np.arange(1, max_n + 1)
    tau = t_grid - t_center
    phase_mat = np.exp(1j * np.outer(n, omega * tau))
    J_n = (phase_mat @ j_win) * dt
    E_n = -1j * n * omega * J_n
    return n, J_n, E_n


def wrap_pi(angle):
    return (angle + np.pi) % (2.0 * np.pi) - np.pi
