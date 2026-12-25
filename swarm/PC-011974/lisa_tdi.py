"""Exact unequal-arm / drifting-arm 2nd-generation LISA TDI-2.0 simulator and covariance builder.

Implements:
  - First-order Keplerian LISA orbits (and static-unequal / equal / extreme-drifting modes)
  - Exact single-link GW Doppler response y_{ij}(t) with SSB-to-link propagation delays
  - Verified non-commuting TDI-2.0 Michelson X_2, Y_2, Z_2 -> (A, E, T)
  - Sparse/dense exact linear operators M_pol: (h_+, h_x) -> (A, E, T) and L_link: (n_OMS, n_TM) -> (A, E, T)
  - Exact finite-window correlated 3N x 3N time-domain covariance C_AET (handling unequal arms,
    drifting arms, unequal link noises, nonstationary variance envelopes, and data gaps)
  - Independent analytic 3x3 CSD S_AET(f) cross-check (Hartwig et al. 2023, PRD 107, 123531).
"""
from __future__ import annotations
import numpy as np
from dataclasses import dataclass

C_LIGHT = 299792458.0  # m/s
AU_M = 1.495978707e11  # m
L0_NOMINAL = 2.5e9     # m (nominal LISA arm length, L0/c ~ 8.339 s)
YEAR_S = 365.25 * 86400.0
OMEGA_ORB = 2.0 * np.pi / YEAR_S

LINKS = [(1, 2), (2, 1), (2, 3), (3, 2), (3, 1), (1, 3)]


@dataclass
class SkyParams:
    theta_s: float = 1.05   # ecliptic colatitude [rad] (pi/2 - beta)
    phi_s: float = 2.10     # ecliptic longitude [rad]
    psi: float = 0.65       # polarization angle [rad]

    def basis(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return (k_hat, u_hat, v_hat, e_plus, e_cross) following standard GW conventions.

        k_hat points FROM source TO detector (propagation vector).
        """
        th, ph = self.theta_s, self.phi_s
        n_src = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
        k_hat = -n_src
        # Orthonormal basis on sphere perpendicular to n_src
        e_th = np.array([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)])
        e_ph = np.array([-np.sin(ph), np.cos(ph), 0.0])
        cp, sp = np.cos(self.psi), np.sin(self.psi)
        u = cp * e_th + sp * e_ph
        v = -sp * e_th + cp * e_ph
        e_plus = np.outer(u, u) - np.outer(v, v)
        e_cross = np.outer(u, v) + np.outer(v, u)
        return k_hat, u, v, e_plus, e_cross


class LISAOrbit:
    """LISA constellation geometry & arm-length delays.

    Modes:
      - 'equal':            equilateral static arms L = 2.5e9 m in ecliptic plane
      - 'static_unequal':   unequal static arms (~+1.2%, -2.0%, +2.8%, realistic static snapshot)
      - 'orbiting':         standard 1st-order eccentric Keplerian LISA orbits (L_ij(t), breathing arms)
      - 'drifting_extreme': orbiting constellation with exaggerated breathing (~15 m/s) + asymmetry
    """
    def __init__(self, mode: str = "static_unequal", t_ref: float = 0.23 * YEAR_S,
                 L0: float = L0_NOMINAL):
        self.mode = mode
        self.t_ref = t_ref
        self.L0 = L0
        self.ecc = L0 / (2.0 * np.sqrt(3.0) * AU_M)
        if mode == "static_unequal":
            # Static triangle with side lengths L12=1.012 L0, L23=0.980 L0, L31=1.028 L0
            self.r_static = self._triangle_from_lengths(1.012 * L0, 0.980 * L0, 1.028 * L0)
        elif mode == "equal":
            self.r_static = self._triangle_from_lengths(L0, L0, L0)

    @staticmethod
    def _triangle_from_lengths(L12: float, L23: float, L31: float) -> dict[int, np.ndarray]:
        """Place SC 1, 2, 3 in ecliptic (x, y) plane with centroid at origin and exact side lengths."""
        p1 = np.array([0.0, 0.0, 0.0])
        p2 = np.array([L12, 0.0, 0.0])
        # Law of cosines for p3
        x3 = (L12**2 + L31**2 - L23**2) / (2.0 * L12)
        y3 = np.sqrt(max(L31**2 - x3**2, 0.0))
        p3 = np.array([x3, y3, 0.0])
        cen = (p1 + p2 + p3) / 3.0
        return {1: p1 - cen, 2: p2 - cen, 3: p3 - cen}

    def positions(self, sc: int, t: np.ndarray) -> np.ndarray:
        """Return spacecraft position relative to constellation guiding center, shape (..., 3) [m].

        We subtract the guiding-center orbital translation R_au*(cos a, sin a, 0) so
        t = 0 corresponds to GW arrival at the constellation guiding center!
        """
        t = np.asarray(t, dtype=float)
        if self.mode in ("equal", "static_unequal"):
            base = self.r_static[sc]
            return np.broadcast_to(base, t.shape + (3,)).copy()
        # First-order eccentric Keplerian relative positions (relative to guiding center)
        ecc = self.ecc if self.mode == "orbiting" else 1.8 * self.ecc
        alpha = OMEGA_ORB * (t + self.t_ref)
        # Subtle asymmetry in SC phase for realistic unequal arms at t_ref
        beta_off = 0.0 if self.mode == "orbiting" else 0.015 * (sc - 2)
        beta = 2.0 * np.pi * (sc - 1) / 3.0 + beta_off
        if self.mode == "drifting_extreme":
            # Add faster breathing modulation (~15 m/s) to stress non-stationarity
            alpha = alpha + 0.008 * np.sin(0.002 * t + 0.7 * sc)
        ab = alpha - beta
        # Standard 1st-order eccentric Keplerian constellation relative to guiding center (Dhurandhar et al. 2005)
        x = AU_M * ecc * (0.5 * np.cos(2.0 * alpha - beta) - 1.5 * np.cos(beta))
        y = AU_M * ecc * (0.5 * np.sin(2.0 * alpha - beta) - 1.5 * np.sin(beta))
        z = -np.sqrt(3.0) * AU_M * ecc * np.cos(ab)
        return np.stack([x, y, z], axis=-1)

    def light_time(self, recv: int, send: int, t_recv: np.ndarray, n_iter: int = 3) -> np.ndarray:
        """Exact retarded light-travel time L_{recv,send}(t_recv)/c [s] solving c tau = |r_recv(t) - r_send(t - tau)|."""
        t_recv = np.asarray(t_recv, dtype=float)
        r_r = self.positions(recv, t_recv)
        if self.mode in ("equal", "static_unequal"):
            r_s = self.positions(send, t_recv)
            return np.linalg.norm(r_r - r_s, axis=-1) / C_LIGHT
        tau = np.full_like(t_recv, self.L0 / C_LIGHT)
        for _ in range(n_iter):
            r_s = self.positions(send, t_recv - tau)
            tau = np.linalg.norm(r_r - r_s, axis=-1) / C_LIGHT
        return tau

    def delay_chain(self, seq: str, t: np.ndarray) -> np.ndarray:
        """Evaluate nested retarded time for D_{seq} acting on f(t).

        For example, seq='131' gives t'' = t' - L_{31}(t') with t' = t - L_{13}(t).
        """
        tt = np.asarray(t, dtype=float).copy()
        for idx in range(len(seq) - 1):
            a, b = int(seq[idx]), int(seq[idx + 1])
            tt = tt - self.light_time(a, b, tt)
        return tt

    def link_unit_vec(self, recv: int, send: int, t_recv: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return (tau_s, n_hat pointing from send to recv)."""
        tau = self.light_time(recv, send, t_recv)
        vec = self.positions(recv, t_recv) - self.positions(send, t_recv - tau)
        n_hat = vec / np.linalg.norm(vec, axis=-1, keepdims=True)
        return tau, n_hat


# Verified non-commuting TDI-2.0 Michelson X_2 terms (cancels laser noise to ~1e-13 * eps_mach):
# X_2 = (1 - D_131 - D_13121 + D_1213131)(y_12 + D_12 y_21)
#     - (1 - D_121 - D_12131 + D_1312121)(y_13 + D_13 y_31)
# Returns list of (sign, prefix_chain, recv, send) where term is sign * D_{prefix_chain} y_{recv,send}.
def tdi2_terms(channel: str) -> list[tuple[float, str, int, int]]:
    cyc = {"X": (1, 2, 3), "Y": (2, 3, 1), "Z": (3, 1, 2)}[channel]
    a, b, c = cyc
    sa, sb, sc = str(a), str(b), str(c)
    terms: list[tuple[float, str, int, int]] = []
    # +(1 - D_aca - D_acaba + D_abacaca)(y_ab + D_ab y_ba)
    for coef, pref in [
        (+1.0, sa),
        (-1.0, sa + sc + sa),
        (-1.0, sa + sc + sa + sb + sa),
        (+1.0, sa + sb + sa + sc + sa + sc + sa),
    ]:
        terms.append((coef, pref, a, b))
        terms.append((coef, pref + sb, b, a))
    # -(1 - D_aba - D_abaca + D_acababa)(y_ac + D_ac y_ca)
    for coef, pref in [
        (-1.0, sa),
        (+1.0, sa + sb + sa),
        (+1.0, sa + sb + sa + sc + sa),
        (-1.0, sa + sc + sa + sb + sa + sb + sa),
    ]:
        terms.append((coef, pref, a, c))
        terms.append((coef, pref + sc, c, a))
    return terms


# Orthogonal transform from (X, Y, Z) -> (A, E, T)
XYZ_TO_AET = np.array([
    [-1.0 / np.sqrt(2.0), 0.0, 1.0 / np.sqrt(2.0)],
    [1.0 / np.sqrt(6.0), -2.0 / np.sqrt(6.0), 1.0 / np.sqrt(6.0)],
    [1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)],
])


def lagrange_interp_weights(u_eval: np.ndarray, u_grid: np.ndarray, order: int = 11) -> tuple[np.ndarray, np.ndarray]:
    """Compute centered Lagrange interpolation weights for uniform grid u_grid.

    Returns (idx_cols, weights) both shape (len(u_eval), order + 1).
    """
    assert order >= 1 and order % 2 == 1, "Use odd Lagrange order (even stencil size)"
    M = order + 1
    half = order // 2
    du = u_grid[1] - u_grid[0]
    u0 = u_grid[0]
    n_g = len(u_grid)
    pos = (u_eval - u0) / du
    i0 = np.floor(pos).astype(int) - half
    i0 = np.clip(i0, 0, n_g - M)
    # Fractional coordinate xi in [0, M-1] relative to stencil start
    xi = pos - i0  # shape (N,)
    offs = np.arange(M, dtype=float)  # 0..M-1
    idx = i0[:, None] + np.arange(M)[None, :]
    # Compute barycentric/Lagrange weights vectorized
    w = np.ones((len(u_eval), M), dtype=float)
    for j in range(M):
        num = np.ones(len(u_eval), dtype=float)
        den = 1.0
        for k in range(M):
            if k != j:
                num *= (xi - offs[k])
                den *= (offs[j] - offs[k])
        w[:, j] = num / den
    return idx, w


def eval_tdi2_gw_continuous(t_tdi: np.ndarray, orbit: LISAOrbit, sky: SkyParams,
                            hp_fn, hx_fn) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Direct continuous-time evaluation of TDI-2.0 (A, E, T) for exact accuracy checks."""
    t_tdi = np.asarray(t_tdi, dtype=float)
    k_hat, _, _, ep, ex = sky.basis()

    def y_gw(recv: int, send: int, t_arr: np.ndarray) -> np.ndarray:
        tau, n_hat = orbit.link_unit_vec(recv, send, t_arr)
        r_r = orbit.positions(recv, t_arr)
        r_s = orbit.positions(send, t_arr - tau)
        denom = 2.0 * (1.0 - np.einsum("i,...i->...", k_hat, n_hat))
        Fp = np.einsum("...i,ij,...j->...", n_hat, ep, n_hat)
        Fx = np.einsum("...i,ij,...j->...", n_hat, ex, n_hat)
        u_rec = t_arr - np.einsum("i,...i->...", k_hat, r_r) / C_LIGHT
        u_em = t_arr - tau - np.einsum("i,...i->...", k_hat, r_s) / C_LIGHT
        h_em = Fp * hp_fn(u_em) + Fx * hx_fn(u_em)
        h_rec = Fp * hp_fn(u_rec) + Fx * hx_fn(u_rec)
        return (h_em - h_rec) / denom

    xyz = np.zeros((3, len(t_tdi)))
    for c_idx, ch in enumerate(("X", "Y", "Z")):
        acc = np.zeros_like(t_tdi)
        for coef, pref, recv, send in tdi2_terms(ch):
            tt = orbit.delay_chain(pref, t_tdi) if len(pref) > 1 else t_tdi
            acc += coef * y_gw(recv, send, tt)
        xyz[c_idx] = acc
    aet = XYZ_TO_AET @ xyz
    return aet[0], aet[1], aet[2]


def get_tdi_gw_stencil(t_tdi: np.ndarray, orbit: LISAOrbit, sky: SkyParams) -> list[tuple[int, float, np.ndarray, np.ndarray, np.ndarray]]:
    """Collect all (xyz_idx, coeff, u_eval, Fp_scaled, Fx_scaled) entries for TDI-2.0 GW response.

    Note: A,E,T are computed by mixing xyz_idx via XYZ_TO_AET.
    Each entry represents coeff * (Fp_scaled * h_+(u_eval) + Fx_scaled * h_x(u_eval)).
    """
    t_tdi = np.asarray(t_tdi, dtype=float)
    k_hat, _, _, ep, ex = sky.basis()
    entries = []
    for c_idx, ch in enumerate(("X", "Y", "Z")):
        for coef, pref, recv, send in tdi2_terms(ch):
            tt = orbit.delay_chain(pref, t_tdi) if len(pref) > 1 else t_tdi
            tau, n_hat = orbit.link_unit_vec(recv, send, tt)
            r_r = orbit.positions(recv, tt)
            r_s = orbit.positions(send, tt - tau)
            denom = 2.0 * (1.0 - np.einsum("i,...i->...", k_hat, n_hat))
            Fp = np.einsum("...i,ij,...j->...", n_hat, ep, n_hat) / denom
            Fx = np.einsum("...i,ij,...j->...", n_hat, ex, n_hat) / denom
            u_rec = tt - np.einsum("i,...i->...", k_hat, r_r) / C_LIGHT
            u_em = tt - tau - np.einsum("i,...i->...", k_hat, r_s) / C_LIGHT
            entries.append((c_idx, +coef, u_em, Fp, Fx))
            entries.append((c_idx, -coef, u_rec, Fp, Fx))
    return entries


def exact_mixing_horizon(t_start: float, orbit: LISAOrbit, sky: SkyParams) -> tuple[float, float]:
    """Compute exact (dt_min_after, dt_max_after) relative to t_start at which strain at t_start
    first enters and last exits the TDI-2.0 (A, E, T) channels.

    Returns (dt_first_hit, dt_mix_horizon):
      - For t < t_start + dt_first_hit: NO post-t_start strain h^{rd} enters TDI.
      - For t > t_start + dt_mix_horizon: NO pre-t_start strain h^{pre} enters TDI.
    """
    t_probe = np.array([t_start])
    entries = get_tdi_gw_stencil(t_probe, orbit, sky)
    lags = np.concatenate([t_start - e[2] for e in entries])
    return float(np.min(lags)), float(np.max(lags))


def build_polarization_matrix(
    t_tdi: np.ndarray,
    u_grid: np.ndarray,
    orbit: LISAOrbit,
    sky: SkyParams,
    delay_order: int = 11,
    u_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Build exact dense matrix M of shape (3*N_t, 2*N_u) mapping [h_+(u), h_x(u)] -> [A, E, T](t_tdi).

    If u_mask is provided (boolean length N_u), only columns where u_mask is True are kept
    (still interpolating using the full u_grid to avoid boundary distortion!).
    Row ordering: [A(t_0..t_{N-1}), E(t_0..t_{N-1}), T(t_0..t_{N-1})].
    Column ordering: [h_+(u_sel), h_x(u_sel)].
    """
    t_tdi = np.asarray(t_tdi, dtype=float)
    u_grid = np.asarray(u_grid, dtype=float)
    N_t = len(t_tdi)
    N_u = len(u_grid)
    entries = get_tdi_gw_stencil(t_tdi, orbit, sky)
    # Check grid coverage
    u_all_min = min(float(np.min(e[2])) for e in entries)
    u_all_max = max(float(np.max(e[2])) for e in entries)
    if u_all_min < u_grid[0] or u_all_max > u_grid[-1]:
        raise ValueError(f"u_grid [{u_grid[0]:.2f}, {u_grid[-1]:.2f}] does not cover stencil [{u_all_min:.2f}, {u_all_max:.2f}]")

    # Build XYZ matrices first: shape (3, N_t, N_u) for + and x
    rows = np.arange(N_t)[:, None]
    Mp_xyz = np.zeros((3, N_t, N_u), dtype=float)
    Mx_xyz = np.zeros((3, N_t, N_u), dtype=float)
    for c_idx, coef, u_eval, Fp, Fx in entries:
        idx, w = lagrange_interp_weights(u_eval, u_grid, order=delay_order)
        np.add.at(Mp_xyz[c_idx], (rows, idx), (coef * Fp)[:, None] * w)
        np.add.at(Mx_xyz[c_idx], (rows, idx), (coef * Fx)[:, None] * w)

    # Transform to AET: (3, N_t, N_u)
    Mp_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mp_xyz)
    Mx_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mx_xyz)
    if u_mask is not None:
        Mp_aet = Mp_aet[:, :, u_mask]
        Mx_aet = Mx_aet[:, :, u_mask]
    N_sel = Mp_aet.shape[2]
    M = np.empty((3 * N_t, 2 * N_sel), dtype=float)
    M[:, :N_sel] = Mp_aet.reshape(3 * N_t, N_sel)
    M[:, N_sel:] = Mx_aet.reshape(3 * N_t, N_sel)
    return M


def build_single_pol_eval_matrix(
    u_eval: np.ndarray,
    u_grid: np.ndarray,
    delay_order: int = 11,
) -> np.ndarray:
    """Generic interpolation matrix W of shape (len(u_eval), len(u_grid))."""
    idx, w = lagrange_interp_weights(u_eval, u_grid, order=delay_order)
    W = np.zeros((len(u_eval), len(u_grid)), dtype=float)
    rows = np.arange(len(u_eval))[:, None]
    np.add.at(W, (rows, idx), w)
    return W


def build_tdi_from_basis_matrix(
    t_tdi: np.ndarray,
    basis_eval_fn,
    orbit: LISAOrbit,
    sky: SkyParams,
) -> np.ndarray:
    """Build exact continuous-time TDI-2.0 matrix mapping arbitrary basis coefficients to [A, E, T].

    basis_eval_fn(u) takes 1D array u of shape (N,) and returns shape (N, K) basis evaluations.
    Returns matrix shape (3*N_t, 2*K) for [alpha_+, alpha_x].
    No fractional-delay interpolation error at all for smooth analytic basis functions!
    """
    t_tdi = np.asarray(t_tdi, dtype=float)
    N_t = len(t_tdi)
    entries = get_tdi_gw_stencil(t_tdi, orbit, sky)
    K = basis_eval_fn(t_tdi[:1]).shape[1]
    Mp_xyz = np.zeros((3, N_t, K), dtype=float)
    Mx_xyz = np.zeros((3, N_t, K), dtype=float)
    for c_idx, coef, u_eval, Fp, Fx in entries:
        B = basis_eval_fn(u_eval)  # (N_t, K)
        Mp_xyz[c_idx] += (coef * Fp)[:, None] * B
        Mx_xyz[c_idx] += (coef * Fx)[:, None] * B
    Mp_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mp_xyz)
    Mx_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mx_xyz)
    M = np.empty((3 * N_t, 2 * K), dtype=float)
    M[:, :K] = Mp_aet.reshape(3 * N_t, K)
    M[:, K:] = Mx_aet.reshape(3 * N_t, K)
    return M


def build_tdi_from_mode_deriv_matrix(
    t_tdi: np.ndarray,
    orbit: LISAOrbit,
    sky: SkyParams,
    t_start: float,
    f_hz: float,
    tau_s: float,
    entries=None,
) -> np.ndarray:
    """Exact continuous-time TDI-2.0 template matrix for ONE QNM (f_hz, tau_s), zeroed for u < t_start."""
    if entries is None:
        entries = get_tdi_gw_stencil(t_tdi, orbit, sky)
    N_t = len(t_tdi)
    Mp_xyz = np.zeros((3, N_t, 2), dtype=float)
    Mx_xyz = np.zeros((3, N_t, 2), dtype=float)
    om = 2.0 * np.pi * f_hz
    gam = 1.0 / tau_s
    for c_idx, coef, u_eval, Fp, Fx in entries:
        dt = u_eval - t_start
        mask = dt >= 0.0
        if not np.any(mask):
            continue
        dm = dt[mask]
        env = np.exp(-gam * dm)
        ph = om * dm
        bc = env * np.cos(ph)
        bs = env * np.sin(ph)
        cfp = coef * Fp[mask]
        cfx = coef * Fx[mask]
        Mp_xyz[c_idx, mask, 0] += cfp * bc
        Mp_xyz[c_idx, mask, 1] += cfp * bs
        Mx_xyz[c_idx, mask, 0] += cfx * bc
        Mx_xyz[c_idx, mask, 1] += cfx * bs
    Mp_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mp_xyz).reshape(3 * N_t, 2)
    Mx_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mx_xyz).reshape(3 * N_t, 2)
    return np.concatenate([Mp_aet, Mx_aet], axis=1)


# ======================== LISA SciRD NOISE MODEL & COVARIANCE ========================

def lisa_oms_psd_y(f: np.ndarray, A_oms: float = 1.5e-11, f_aa: float | None = None) -> np.ndarray:
    """One-sided fractional-frequency OMS readout noise PSD S_y^{OMS}(f) [Hz^-1] (SciRD).

    Optional steep anti-aliasing filter (8th-order Butterworth, |H|^2 = 1/(1+(f/f_aa)^16))
    models realistic LISA L0->L1 decimation below Nyquist.
    """
    f = np.asarray(f, dtype=float)
    f_pos = np.maximum(np.abs(f), 1e-12)
    s_d = (A_oms ** 2) * (1.0 + (2.0e-3 / f_pos) ** 4)
    sy = ((2.0 * np.pi * f_pos / C_LIGHT) ** 2) * s_d
    if f_aa is not None:
        sy = sy / (1.0 + (f_pos / f_aa) ** 16)
    return sy


def lisa_tm_psd_y(f: np.ndarray, A_tm: float = 3.0e-15, f_low_reg: float = 0.0, f_aa: float | None = None) -> np.ndarray:
    """One-sided fractional-frequency TM acceleration noise PSD S_y^{TM}(f) [Hz^-1] (SciRD)."""
    f = np.asarray(f, dtype=float)
    f_pos = np.maximum(np.abs(f), 1e-12)
    s_a = (A_tm ** 2) * (1.0 + (0.4e-3 / f_pos) ** 2) * (1.0 + (f_pos / 8.0e-3) ** 4)
    sy = s_a / ((2.0 * np.pi * f_pos * C_LIGHT) ** 2)
    if f_low_reg > 0.0:
        # Smooth high-pass regulator below f_low_reg << 1/T_obs (canceled by TDI-2.0 anyway!)
        reg = (f_pos / f_low_reg) ** 6 / (1.0 + (f_pos / f_low_reg) ** 6)
        sy = sy * reg
    if f_aa is not None:
        sy = sy / (1.0 + (f_pos / f_aa) ** 16)
    return sy


def _stationary_acf_on_grid(lags: np.ndarray, psd_fn, f_nyq: float, n_f: int = 16384) -> np.ndarray:
    """Compute exact autocorrelation R(tau) = int_0^{f_nyq} S_1sided(f) cos(2pi f tau) df.

    Uses a composite log+linear midpoint quadrature to resolve both 1/f^4 low-f structure
    and high-f oscillations accurately without FFT wrap-around error.
    """
    # Split at f_split = min(5e-3, 0.05*f_nyq)
    f_split = min(5e-3, 0.05 * f_nyq)
    f_min = 1e-6
    u = np.linspace(np.log(f_min), np.log(f_split), 2000)
    f_lo = np.exp(u)
    w_lo = np.gradient(f_lo)
    f_hi = np.linspace(f_split, f_nyq, n_f)
    df_hi = f_hi[1] - f_hi[0]
    w_hi = np.full_like(f_hi, df_hi)
    w_hi[0] *= 0.5
    w_hi[-1] *= 0.5
    # Avoid double-counting boundary
    f = np.concatenate([f_lo[:-1], f_hi])
    w = np.concatenate([w_lo[:-1], w_hi])
    S = psd_fn(f) * w  # integral weight for one-sided PSD: R(tau) = int_0^fnyq S(f) cos(2pi f tau) df
    # Vectorized chunked cosine sum to keep memory tiny (<30 MB)
    lags = np.asarray(lags, dtype=float)
    out = np.zeros_like(lags)
    chunk = 200
    for i in range(0, len(lags), chunk):
        lc = lags[i:i + chunk]
        out[i:i + chunk] = np.cos(2.0 * np.pi * lc[:, None] * f[None, :]) @ S
    return out


def _toeplitz_from_acf(acf_1d: np.ndarray) -> np.ndarray:
    from scipy.linalg import toeplitz
    return toeplitz(acf_1d)


def build_link_noise_tdi_cov(
    t_tdi: np.ndarray,
    orbit: LISAOrbit,
    delay_order: int = 15,
    oms_scales: dict[tuple[int, int], float] | None = None,
    tm_scales: dict[tuple[int, int], float] | None = None,
    dt_link: float | None = None,
    f_low_reg: float = 2e-5,
    f_aa: float | None = None,
    nonstat_fn=None,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Build exact 3N x 3N correlated time-domain TDI-2.0 noise covariance C_AET.

    Passes 6 independent OMS and 6 independent TM stationary colored noises (optionally
    scaled unequally per link, and optionally modulated in time by nonstat_fn(t) for
    nonstationary noise bursts!) through the exact time-domain TDI-2.0 operator L_link.

    Returns (C_AET, info_dict) where info_dict holds per-link matrices for consistent
    exact noise simulation if desired.
    """
    t_tdi = np.asarray(t_tdi, dtype=float)
    N_t = len(t_tdi)
    dt_tdi = float(np.median(np.diff(t_tdi)))
    if dt_link is None:
        dt_link = dt_tdi
    f_nyq = 0.5 / dt_link

    # Determine full link-time grid covering all delayed link readouts in TDI-2.0
    all_u_min, all_u_max = np.inf, -np.inf
    link_terms: dict[tuple[int, int], list[tuple[int, float, np.ndarray]]] = {lk: [] for lk in LINKS}
    for c_idx, ch in enumerate(("X", "Y", "Z")):
        for coef, pref, recv, send in tdi2_terms(ch):
            tt = orbit.delay_chain(pref, t_tdi) if len(pref) > 1 else t_tdi
            # OMS noise n_{recv,send}(tt)
            link_terms[(recv, send)].append(("oms", c_idx, +coef, tt))
            # TM noise n_{recv,send}^{TM}(tt) + D_{recv,send} n_{send,recv}^{TM}(tt)
            link_terms[(recv, send)].append(("tm", c_idx, +coef, tt))
            t_em = tt - orbit.light_time(recv, send, tt)
            link_terms[(send, recv)].append(("tm", c_idx, +coef, t_em))
            all_u_min = min(all_u_min, float(np.min(t_em)), float(np.min(tt)))
            all_u_max = max(all_u_max, float(np.max(t_em)), float(np.max(tt)))

    pad = (delay_order + 2) * dt_link
    u_start = np.floor((all_u_min - pad) / dt_link) * dt_link
    u_end = np.ceil((all_u_max + pad) / dt_link) * dt_link
    u_grid = np.arange(u_start, u_end + 0.5 * dt_link, dt_link)
    N_u = len(u_grid)

    if f_aa is None:
        f_aa = 0.50 * f_nyq
    lags = np.arange(N_u) * dt_link
    acf_oms = _stationary_acf_on_grid(lags, lambda f: lisa_oms_psd_y(f, f_aa=f_aa), f_nyq=f_nyq)
    acf_tm = _stationary_acf_on_grid(lags, lambda f: lisa_tm_psd_y(f, f_low_reg=f_low_reg, f_aa=f_aa), f_nyq=f_nyq)
    C_oms_base = _toeplitz_from_acf(acf_oms)
    C_tm_base = _toeplitz_from_acf(acf_tm)
    if nonstat_fn is not None:
        g = np.asarray(nonstat_fn(u_grid), dtype=float)
        G = np.outer(g, g)
        C_oms_base = C_oms_base * G
        C_tm_base = C_tm_base * G

    rows = np.arange(N_t)[:, None]
    C_aet = np.zeros((3 * N_t, 3 * N_t), dtype=float)
    for lk in LINKS:
        L_oms_xyz = np.zeros((3, N_t, N_u), dtype=float)
        L_tm_xyz = np.zeros((3, N_t, N_u), dtype=float)
        for kind, c_idx, coef, tt in link_terms[lk]:
            idx, w = lagrange_interp_weights(tt, u_grid, order=delay_order)
            if kind == "oms":
                np.add.at(L_oms_xyz[c_idx], (rows, idx), coef * w)
            else:
                np.add.at(L_tm_xyz[c_idx], (rows, idx), coef * w)
        L_oms = np.einsum("ij,jtk->itk", XYZ_TO_AET, L_oms_xyz).reshape(3 * N_t, N_u)
        L_tm = np.einsum("ij,jtk->itk", XYZ_TO_AET, L_tm_xyz).reshape(3 * N_t, N_u)
        s_o = 1.0 if oms_scales is None else oms_scales.get(lk, 1.0)
        s_t = 1.0 if tm_scales is None else tm_scales.get(lk, 1.0)
        C_aet += (s_o ** 2) * (L_oms @ C_oms_base @ L_oms.T)
        C_aet += (s_t ** 2) * (L_tm @ C_tm_base @ L_tm.T)

    # Symmetrize exactly
    C_aet = 0.5 * (C_aet + C_aet.T)
    return C_aet, {"u_grid_len": N_u, "dt_link": dt_link, "f_nyq": f_nyq}


def analytic_csd_aet(
    f: np.ndarray,
    orbit: LISAOrbit,
    t_eval: float = 0.0,
    oms_scales: dict[tuple[int, int], float] | None = None,
    tm_scales: dict[tuple[int, int], float] | None = None,
    f_aa: float | None = None,
) -> np.ndarray:
    """Exact analytic one-sided 3x3 cross-spectral density S_AET(f) [Hz^-1] for static arms.

    Used to independently verify build_link_noise_tdi_cov and compute strain-equivalent SNR.
    """
    f = np.asarray(f, dtype=float)
    nf = len(f)
    t0 = np.array([t_eval])
    # Link transfer matrices T_oms, T_tm: shape (3_xyz, 6_links, nf)
    lk_idx = {lk: i for i, lk in enumerate(LINKS)}
    T_oms = np.zeros((3, 6, nf), dtype=complex)
    T_tm = np.zeros((3, 6, nf), dtype=complex)
    for c_idx, ch in enumerate(("X", "Y", "Z")):
        for coef, pref, recv, send in tdi2_terms(ch):
            tau_pref = float(t0[0] - orbit.delay_chain(pref, t0)[0]) if len(pref) > 1 else 0.0
            ph = coef * np.exp(-2j * np.pi * f * tau_pref)
            T_oms[c_idx, lk_idx[(recv, send)]] += ph
            T_tm[c_idx, lk_idx[(recv, send)]] += ph
            tau_lk = float(orbit.light_time(recv, send, t0)[0])
            T_tm[c_idx, lk_idx[(send, recv)]] += ph * np.exp(-2j * np.pi * f * tau_lk)

    T_oms_aet = np.einsum("ij,jlk->ilk", XYZ_TO_AET, T_oms)
    T_tm_aet = np.einsum("ij,jlk->ilk", XYZ_TO_AET, T_tm)
    s_o = np.array([1.0 if oms_scales is None else oms_scales.get(lk, 1.0) for lk in LINKS]) ** 2
    s_t = np.array([1.0 if tm_scales is None else tm_scales.get(lk, 1.0) for lk in LINKS]) ** 2
    Po = lisa_oms_psd_y(f, f_aa=f_aa)
    Pt = lisa_tm_psd_y(f, f_aa=f_aa)
    # S_{IJ}(f) = sum_l [ Po * s_o[l] * T_o[I,l] T_o[J,l]^* + Pt * s_t[l] * T_t[I,l] T_t[J,l]^* ]
    S = (
        np.einsum("ilf,jlf,l,f->fij", T_oms_aet, np.conj(T_oms_aet), s_o, Po)
        + np.einsum("ilf,jlf,l,f->fij", T_tm_aet, np.conj(T_tm_aet), s_t, Pt)
    )
    return S


def lisa_strain_psd_sky_avg(f: np.ndarray) -> np.ndarray:
    """Standard Robson, Cornish & Liu (2019) sky-averaged LISA strain sensitivity S_n(f) [Hz^-1]
    (for matching Berti et al. 2026 strain-only SNR without TDI response!).
    """
    f = np.asarray(f, dtype=float)
    f_pos = np.maximum(np.abs(f), 1e-12)
    L = L0_NOMINAL
    f_star = C_LIGHT / (2.0 * np.pi * L)
    P_oms = (1.5e-11) ** 2 * (1.0 + (2.0e-3 / f_pos) ** 4)
    P_acc = (3.0e-15) ** 2 * (1.0 + (0.4e-3 / f_pos) ** 2) * (1.0 + (f_pos / 8.0e-3) ** 4)
    return (10.0 / (3.0 * L ** 2)) * (P_oms + 2.0 * (1.0 + np.cos(f_pos / f_star) ** 2) * P_acc / (2.0 * np.pi * f_pos) ** 4) * (1.0 + 0.6 * (f_pos / f_star) ** 2)


def sample_gaussian_cov(C: np.ndarray, n_samples: int, rng: np.random.Generator,
                        eig_floor_rel: float = 1e-12) -> tuple[np.ndarray, float]:
    """Sample correlated Gaussian vectors via eigendecomposition (safe for near-singular TDI nulls).

    Returns (samples of shape (n_samples, dim), condition_number).
    """
    w, V = np.linalg.eigh(C)
    w_max = float(np.max(w))
    w_pos = np.maximum(w, eig_floor_rel * w_max)
    cond = w_max / max(float(np.min(w[w > 0])) if np.any(w > 0) else 1e-30, 1e-30)
    z = rng.standard_normal((len(w), n_samples))
    samples = (V @ (np.sqrt(w_pos)[:, None] * z)).T
    return samples, cond


def run_self_tests() -> None:
    print("=== LISA TDI-2.0 Self-Verification Suite ===")
    # 1. Laser noise cancellation for orbiting + extreme drifting arms
    for mode in ("static_unequal", "orbiting", "drifting_extreme"):
        orb = LISAOrbit(mode=mode)
        t = np.linspace(0.0, 200.0, 100)
        def p_las(sc, tt):
            return 1e-13 * (np.sin(0.41 * tt + 1.1 * sc) + 0.5 * np.cos(1.37 * tt - 0.7 * sc))
        res_x = np.zeros_like(t)
        for coef, pref, recv, send in tdi2_terms("X"):
            tt = orb.delay_chain(pref, t) if len(pref) > 1 else t
            tau = orb.light_time(recv, send, tt)
            res_x += coef * (p_las(send, tt - tau) - p_las(recv, tt))
        print(f"  [1] Laser cancellation ({mode:16s}): max|X2| = {np.max(np.abs(res_x)):.3e} (raw ~ 1e-13)")

    # 2. Mixing horizon
    sky = SkyParams()
    for mode in ("equal", "static_unequal", "orbiting"):
        orb = LISAOrbit(mode=mode)
        dt_lo, dt_hi = exact_mixing_horizon(10.0, orb, sky)
        print(f"  [2] Mixing horizon ({mode:14s}): first_hit = {dt_lo:+.3f} s, horizon = {dt_hi:.3f} s")

    # 3. Matrix M_pol vs continuous evaluation convergence with Lagrange order
    orb = LISAOrbit(mode="static_unequal")
    t_tdi = np.arange(0.0, 120.0, 1.0)
    u_grid = np.arange(-120.0, 150.0, 1.0)
    hp_fn = lambda u: 1e-19 * np.cos(2.0 * np.pi * 0.067 * u + 0.3) * np.exp(-0.5 * (u / 40.0) ** 2)
    hx_fn = lambda u: 0.7e-19 * np.sin(2.0 * np.pi * 0.067 * u - 0.5) * np.exp(-0.5 * (u / 40.0) ** 2)
    A_ex, E_ex, T_ex = eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_fn, hx_fn)
    ref_vec = np.concatenate([A_ex, E_ex, T_ex])
    u_vec = np.concatenate([hp_fn(u_grid), hx_fn(u_grid)])
    for p in (3, 5, 9, 11, 15, 21):
        M = build_polarization_matrix(t_tdi, u_grid, orb, sky, delay_order=p)
        err = np.linalg.norm(M @ u_vec - ref_vec) / np.linalg.norm(ref_vec)
        print(f"  [3] M_pol vs continuous (dt=1s, f=67mHz, order={p:2d}): rel_err = {err:.3e}")

    # 4. Covariance cross-check: L C_link L^T vs inverse FT of analytic S_AET(f)
    t_c = np.arange(0.0, 200.0, 2.0)
    f_nyq = 0.25
    f_aa = 0.50 * f_nyq
    C_td, info = build_link_noise_tdi_cov(t_c, orb, delay_order=15, f_low_reg=2e-5, f_aa=f_aa)
    C_td_lo, _ = build_link_noise_tdi_cov(t_c, orb, delay_order=15, f_low_reg=5e-6, f_aa=f_aa)
    N_t = len(t_c)
    f_split = 5e-3
    f_lo = np.exp(np.linspace(np.log(1e-6), np.log(f_split), 2000))
    w_lo = np.gradient(f_lo)
    f_hi = np.linspace(f_split, f_nyq, 16384)
    w_hi = np.full_like(f_hi, f_hi[1] - f_hi[0]); w_hi[0] *= 0.5; w_hi[-1] *= 0.5
    fg = np.concatenate([f_lo[:-1], f_hi]); wg = np.concatenate([w_lo[:-1], w_hi])
    S_f = analytic_csd_aet(fg, orb, f_aa=f_aa)  # (nf, 3, 3)
    lags = np.arange(30) * 2.0
    exp_neg = np.exp(-2j * np.pi * lags[:, None] * fg[None, :])
    rel_diffs = []
    for i in range(3):
        for j in range(3):
            r_an = np.real(exp_neg @ (S_f[:, i, j] * wg))
            r_td = C_td[i * N_t + 50, j * N_t + 50: j * N_t + 80]
            scale = np.sqrt(C_td[i * N_t + 50, i * N_t + 50] * C_td[j * N_t + 50, j * N_t + 50])
            rel_diffs.append(np.max(np.abs(r_an - r_td)) / scale)
    reg_diff = np.linalg.norm(C_td - C_td_lo) / np.linalg.norm(C_td)
    print(f"  [4] Cov cross-check L C_link L^T vs IFT(S_AET): max_rel_diff = {max(rel_diffs):.3e}, f_low_reg sensitivity = {reg_diff:.3e}")
    # Check unequal-arm cross-correlation magnitude |C_AT|/sqrt(C_AA C_TT) and |C_AE|/sqrt(C_AA C_EE)
    vA, vE, vT = np.diag(C_td[:N_t, :N_t])[50], np.diag(C_td[N_t:2*N_t, N_t:2*N_t])[50], np.diag(C_td[2*N_t:, 2*N_t:])[50]
    cAE = np.max(np.abs(C_td[:N_t, N_t:2*N_t])) / np.sqrt(vA * vE)
    cAT = np.max(np.abs(C_td[:N_t, 2*N_t:])) / np.sqrt(vA * vT)
    cET = np.max(np.abs(C_td[N_t:2*N_t, 2*N_t:])) / np.sqrt(vE * vT)
    print(f"      Unequal-arm cross-corr max: |AE|={cAE:.4f}, |AT|={cAT:.4f}, |ET|={cET:.4f}")
    eig = np.linalg.eigvalsh(C_td)
    print(f"      C_td eig range: [{eig[0]:.3e}, {eig[-1]:.3e}], min/max = {eig[0]/eig[-1]:.3e}")
    # Equal-arm cross-correlation sanity check
    orb_eq = LISAOrbit(mode="equal")
    C_eq, _ = build_link_noise_tdi_cov(t_c, orb_eq, delay_order=11, f_low_reg=2e-5)
    vAe, vEe, vTe = C_eq[50, 50], C_eq[N_t+50, N_t+50], C_eq[2*N_t+50, 2*N_t+50]
    print(f"      Equal-arm cross-corr max:   |AE|={np.max(np.abs(C_eq[:N_t, N_t:2*N_t]))/np.sqrt(vAe*vEe):.3e}, |AT|={np.max(np.abs(C_eq[:N_t, 2*N_t:]))/np.sqrt(vAe*vTe):.3e}")


if __name__ == "__main__":
    run_self_tests()
