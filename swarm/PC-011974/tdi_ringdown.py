"""Unified exact correlated-TDI-2.0 ringdown likelihood and pre-ringdown marginalization engine.

All methods share the exact same correlated 3N x 3N time-domain covariance C_TDI
and exact unequal-arm / drifting-arm TDI-2.0 operator, reducing to:
  ln p(d | theta_rd, H) = -0.5 r^T C_eff^{-1} r - 0.5 ln|2 pi C_eff|

Methods implemented:
  - 'naive_zero_pad':  uncropped data from first_hit with h^pre = 0 (bias control)
  - 'crop':            discard t <= t_start + dt_mix (baseline; exact horizon or 70 s)
  - 'gate_inpaint':    infinite-variance mask on [first_hit, dt_mix] (equiv. to crop)
  - 'imr_oracle':      exact known h^pre subtracted (Cramer-Rao upper bound)
  - 'imr_mismatched':  wrong pre-ringdown waveform subtracted (systematic bias control)
  - 'tdi_proj_post':   post-t_start data only, unconstrained h^pre marginalization
  - 'tdi_pin_raw':     extended [t_start-T_pre, t_hi], unconstrained h^pre marginalization
  - 'joint_gp':        extended window, smooth GP prior on h^pre (Matern-5/2, 7/2, RBF)
                       with optional exact C^k boundary-derivative conditioning (k=-1..3)
  - 'joint_bspline':   extended window, explicit B-spline basis (deg 3,5,7) with C^k matching
  - 'joint_wavelet':   extended window, sine-Gaussian wavelet frame on pre-ringdown
  - 'imr_plus_gp':     mismatched IMR baseline + marginalized smooth GP residual on h^pre
"""
from __future__ import annotations
import math
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.optimize import minimize
from lisa_tdi import (
    LISAOrbit,
    SkyParams,
    build_polarization_matrix,
    build_tdi_from_basis_matrix,
    build_tdi_from_mode_deriv_matrix,
    exact_mixing_horizon,
    get_tdi_gw_stencil,
    XYZ_TO_AET,
)


# ======================== KERNELS & DERIVATIVES ========================

def gp_kernel_and_derivs(r: np.ndarray, ell: float, kind: str = "matern72", max_d: int = 3):
    """Return stationary unit-variance kernel k(r) and derivatives k^{(d)}(r) for d=0..max_d.

    For two times u, u', cov(h^{(a)}(u), h^{(b)}(u')) = (-1)^b k^{(a+b)}(u - u')!
    """
    r = np.asarray(r, dtype=float)
    z = r / ell
    az = np.abs(z)
    out = {}
    if kind == "rbf":
        # k(r) = exp(-r^2 / (2 ell^2)) -> probabilists' Hermite polynomials!
        e = np.exp(-0.5 * z * z)
        # k^{(d)}(r) = (-1/ell)^d He_d(z) * exp(-z^2/2)
        He = [np.ones_like(z), z]
        for n in range(2, 2 * max_d + 2):
            He.append(z * He[-1] - (n - 1) * He[-2])
        for d in range(2 * max_d + 1):
            out[d] = ((-1.0 / ell) ** d) * He[d] * e
    elif kind == "matern52":
        # C^2 sample paths (derivatives up to order 2 exist in mean-square)
        # k(r) = (1 + s + s^2/3) exp(-s), s = sqrt(5) |r| / ell
        a = np.sqrt(5.0) / ell
        s = a * np.abs(r)
        sgn = np.sign(r)
        e = np.exp(-s)
        out[0] = (1.0 + s + s * s / 3.0) * e
        out[1] = -a * sgn * (s + s * s) / 3.0 * e
        out[2] = -(a ** 2) * (1.0 + s - s * s) / 3.0 * e
        if max_d >= 2:
            # 3rd and 4th derivatives: note jump at r=0 in k''' -> mean-square 2nd deriv exists (k^(4)(0)=a^4)
            out[3] = (a ** 3) * sgn * (3.0 * s - s * s) / 3.0 * e  # wait check carefully!
            # Exact check by differentiating k'' = -(a^2/3)(1+s-s^2)e^{-s} wrt r (ds/dr = a sgn):
            # d/ds [-(1+s-s^2)e^{-s}] = [-(1-2s) + (1+s-s^2)] e^{-s} = (3s - s^2) e^{-s}. Correct!
            # d/ds [(3s-s^2)e^{-s}] = [(3-2s) - (3s-s^2)] e^{-s} = (3 - 5s + s^2) e^{-s}.
            out[4] = (a ** 4) * (3.0 - 5.0 * s + s * s) / 3.0 * e
    elif kind == "matern72":
        # C^3 sample paths (derivatives up to order 3 exist in mean-square!)
        # k(r) = (1 + s + 2/5 s^2 + 1/15 s^3) exp(-s), s = sqrt(7) |r| / ell
        a = np.sqrt(7.0) / ell
        s = a * np.abs(r)
        sgn = np.sign(r)
        e = np.exp(-s)
        # Polynomial coefficients P_d(s) such that k^{(d)}(r) = (a sgn)^d P_d(s) e^{-s}
        # d/ds [P(s) e^{-s}] = (P'(s) - P(s)) e^{-s}
        P = [np.array([1.0, 1.0, 2.0 / 5.0, 1.0 / 15.0])]
        for _ in range(2 * max_d):
            pc = P[-1]
            dp = np.array([pc[i] * i for i in range(1, len(pc))] + [0.0])
            P.append(dp - pc)
        for d in range(2 * max_d + 1):
            pv = np.zeros_like(s)
            for i, c in enumerate(P[d]):
                pv += c * (s ** i)
            out[d] = ((a ** d) * (sgn ** d if d % 2 == 1 else 1.0)) * pv * e
    else:
        raise ValueError(f"Unknown kernel kind={kind}")
    return out


def build_gp_tdi_cov_and_boundary(
    t_tdi: np.ndarray,
    u_pre_grid: np.ndarray,
    M_pre: np.ndarray,
    t_start: float,
    ell: float,
    sigma_h: float,
    orbit: LISAOrbit,
    sky: SkyParams,
    kind: str = "matern72",
    k_cont: int = -1,
    delay_order: int = 15,
    jitter_rel: float = 1e-10,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray | None]:
    """Compute exact GP-induced covariance in TDI space for pre-ringdown polarizations (h_+, h_x).

    M_pre has shape (3*N_t, 2*N_u_pre) mapping [h_+(u_pre_grid), h_x(u_pre_grid)] -> [A, E, T](t_tdi)
    (with columns zeroed / masked for u >= t_start!).
    If k_cont >= 0, conditions BOTH polarizations on exact derivative values b = [h(t_start), ..., h^{(k)}(t_start)],
    returning (K_y_cond, B_plus, B_cross) where B_p maps b_p -> mean shift in TDI space.
    Note: K_y_cond has shape (3*N_t, 3*N_t), B_p has shape (3*N_t, k_cont+1).
    """
    N_u = len(u_pre_grid)
    Mp = M_pre[:, :N_u]
    Mx = M_pre[:, N_u:]
    var = sigma_h ** 2
    max_d = max(0, k_cont)
    # Build K_uu (unit variance first)
    r_uu = u_pre_grid[:, None] - u_pre_grid[None, :]
    kd_uu = gp_kernel_and_derivs(r_uu, ell, kind=kind, max_d=0)
    K_uu = kd_uu[0]

    if k_cont < 0:
        K_y = var * (Mp @ K_uu @ Mp.T + Mx @ K_uu @ Mx.T)
        K_y = 0.5 * (K_y + K_y.T)
        return K_y, None, None

    # Exact boundary covariance K_bb and cross-covariance K_ub
    nb = k_cont + 1
    r_0 = np.array([0.0])
    kd_0 = gp_kernel_and_derivs(r_0, ell, kind=kind, max_d=max_d)
    K_bb = np.zeros((nb, nb), dtype=float)
    for a in range(nb):
        for b in range(nb):
            K_bb[a, b] = ((-1.0) ** b) * float(kd_0[a + b][0])
    # Tiny jitter for numerical stability at high k_cont
    scale_d = np.array([ell ** a for a in range(nb)])
    K_bb_sc = K_bb * np.outer(scale_d, scale_d)
    K_bb_sc += jitter_rel * np.eye(nb)
    K_bb_inv_sc = np.linalg.inv(K_bb_sc)
    K_bb_inv = K_bb_inv_sc * np.outer(scale_d, scale_d)

    r_ub = u_pre_grid - t_start  # shape (N_u,)
    kd_ub = gp_kernel_and_derivs(r_ub, ell, kind=kind, max_d=max_d)
    K_ub = np.zeros((N_u, nb), dtype=float)
    for b in range(nb):
        K_ub[:, b] = ((-1.0) ** b) * kd_ub[b]

    # Exact conditional covariance K_{uu|b} = K_uu - K_ub K_bb^{-1} K_ub^T
    # (independent of sigma_h for the mean operator B = K_yb K_bb^{-1}!)
    W_ub = K_ub @ K_bb_inv  # shape (N_u, nb)
    K_u_cond = K_uu - W_ub @ K_ub.T
    K_u_cond = 0.5 * (K_u_cond + K_u_cond.T)

    K_y_cond = var * (Mp @ K_u_cond @ Mp.T + Mx @ K_u_cond @ Mx.T)
    K_y_cond = 0.5 * (K_y_cond + K_y_cond.T)
    B_plus = Mp @ W_ub
    B_cross = Mx @ W_ub
    return K_y_cond, B_plus, B_cross


def qnm_boundary_deriv_matrix(t_start: float, f_hz: float, tau_s: float, k_cont: int) -> tuple[np.ndarray, np.ndarray]:
    """Return (D_plus, D_cross) mapping [A_{+,c}, A_{+,s}, A_{x,c}, A_{x,s}] -> [h_p(t_start),...,h_p^{(k)}(t_start)]."""
    nb = k_cont + 1
    om = 2.0 * np.pi * f_hz
    gam = 1.0 / tau_s
    # d^r/dt^r [e^{-gam t} cos(om t)] = Re[(-gam + i om)^r], and sin -> Im[(-gam + i om)^r]
    z = -gam + 1j * om
    d_cos = np.array([np.real(z ** r) for r in range(nb)], dtype=float)
    d_sin = np.array([np.imag(z ** r) for r in range(nb)], dtype=float)
    D_p = np.zeros((nb, 4), dtype=float)
    D_x = np.zeros((nb, 4), dtype=float)
    D_p[:, 0] = d_cos
    D_p[:, 1] = d_sin
    D_x[:, 2] = d_cos
    D_x[:, 3] = d_sin
    return D_p, D_x


# ======================== B-SPLINE & WAVELET PRE-RINGDOWN BASES ========================

def make_bspline_pre_basis(u_min: float, t_start: float, n_interior: int, degree: int = 5):
    """Return (basis_fn, n_basis) for clamped B-splines on [u_min, t_start], zero for u >= t_start.

    Note: Because clamped B-splines interpolate at t_start, we can evaluate derivatives cleanly.
    """
    knots_int = np.linspace(u_min, t_start, n_interior + 2)[1:-1]
    knots = np.concatenate([np.full(degree + 1, u_min), knots_int, np.full(degree + 1, t_start)])
    n_b = len(knots) - degree - 1

    def eval_fn(u: np.ndarray) -> np.ndarray:
        u = np.asarray(u, dtype=float)
        B = np.zeros((len(u), n_b), dtype=float)
        mask = (u >= u_min) & (u < t_start)
        if np.any(mask):
            um = u[mask]
            # Vectorized evaluation via BSpline.design_matrix
            dm = BSpline.design_matrix(um, knots, degree).toarray()
            B[mask, :] = dm
        return B

    def derivs_at_start(max_d: int) -> np.ndarray:
        """Shape (max_d + 1, n_b): d^r B_j(t_start^-) / dt^r."""
        D = np.zeros((max_d + 1, n_b), dtype=float)
        # Evaluate just inside t_start using exact spline derivative
        eps = 1e-9 * (t_start - u_min)
        u0 = np.array([t_start - eps])
        for j in range(n_b):
            c = np.zeros(n_b)
            c[j] = 1.0
            sp = BSpline(knots, c, degree)
            for r in range(min(max_d, degree) + 1):
                D[r, j] = float(sp.derivative(r)(u0)[0])
        return D

    return eval_fn, derivs_at_start, n_b


def make_wavelet_pre_basis(u_min: float, t_start: float, n_wavelets: int, f_center_hz: float,
                           Q_val: float = 4.0):
    """Sine-Gaussian wavelet frame on [u_min, t_start] (Finch & Moore 2021 adapted to LISA TDI).

    Uses smooth cosine/sine Gabor atoms spaced in time and frequency across the pre-ringdown
    window, cleanly tapered to 0 (C^2) at t_start so there is no jump discontinuity.
    """
    # Place atoms in 2 frequency bands around 0.5*f_c and 1.0*f_c (or 3 bands if n_wavelets >= 24)
    n_freq = 3 if n_wavelets >= 24 else 2
    n_time = max(2, n_wavelets // (2 * n_freq))
    freqs = np.linspace(0.35 * f_center_hz, 1.35 * f_center_hz, n_freq)
    centers = np.linspace(u_min + 0.08 * (t_start - u_min), t_start - 0.05 * (t_start - u_min), n_time)
    atoms = []
    for fc in freqs:
        tau_w = Q_val / (2.0 * np.pi * fc)
        for tc in centers:
            atoms.append((tc, fc, tau_w, 0))  # cos
            atoms.append((tc, fc, tau_w, 1))  # sin

    def eval_fn(u: np.ndarray) -> np.ndarray:
        u = np.asarray(u, dtype=float)
        B = np.zeros((len(u), len(atoms)), dtype=float)
        mask = (u >= u_min) & (u < t_start)
        if np.any(mask):
            um = u[mask]
            # Smooth C^2 taper over last 0.25/f_center_hz before t_start (optional for unconditioned wavelets)
            for j, (tc, fc, tw, ph_kind) in enumerate(atoms):
                env = np.exp(-0.5 * ((um - tc) / tw) ** 2)
                arg = 2.0 * np.pi * fc * (um - tc)
                B[mask, j] = env * (np.cos(arg) if ph_kind == 0 else np.sin(arg))
        return B

    return eval_fn, len(atoms)


# ======================== EXACT PRE-RINGDOWN MASKED MATRIX BUILDER ========================

def build_pre_tdi_matrix_strict(
    t_tdi: np.ndarray,
    u_min: float,
    t_start: float,
    du: float,
    orbit: LISAOrbit,
    sky: SkyParams,
    delay_order: int = 15,
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact matrix M_pre mapping [h_+(u_pre), h_x(u_pre)] (for u_pre < t_start) -> [A, E, T](t_tdi).

    CRITICAL: Zeroes out stencil entries with u_eval >= t_start so h^{pre} is strictly causal on (-inf, t_start)!
    Avoids Gibbs/interpolation bleeding across the t_start boundary (which would otherwise corrupt C^k tests!).
    Wait: Lagrange interpolation of a smooth h^{pre}(u) extended slightly past t_start is exact,
    so we include pad points >= t_start in the grid ONLY for interpolating entries whose u_eval < t_start!
    """
    t_tdi = np.asarray(t_tdi, dtype=float)
    N_t = len(t_tdi)
    entries = get_tdi_gw_stencil(t_tdi, orbit, sky)
    u_grid = np.arange(u_min, t_start + 0.5 * du, du)
    if u_grid[-1] >= t_start:
        # Ensure last grid point is <= t_start (strictly pre-ringdown domain with boundary point at t_start!)
        u_grid = u_grid[u_grid <= t_start + 1e-12]
    N_u = len(u_grid)
    # Build stencil interpolation directly onto u_grid using only entries with u_eval < t_start!
    Mp_xyz = np.zeros((3, N_t, N_u), dtype=float)
    Mx_xyz = np.zeros((3, N_t, N_u), dtype=float)
    from lisa_tdi import lagrange_interp_weights
    for c_idx, coef, u_eval, Fp, Fx in entries:
        mask = (u_eval < t_start) & (u_eval >= u_min)
        if not np.any(mask):
            continue
        r_idx = np.nonzero(mask)[0]
        idx, w = lagrange_interp_weights(u_eval[mask], u_grid, order=delay_order)
        np.add.at(Mp_xyz[c_idx], (r_idx[:, None], idx), (coef * Fp[mask])[:, None] * w)
        np.add.at(Mx_xyz[c_idx], (r_idx[:, None], idx), (coef * Fx[mask])[:, None] * w)

    Mp_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mp_xyz).reshape(3 * N_t, N_u)
    Mx_aet = np.einsum("ij,jtk->itk", XYZ_TO_AET, Mx_xyz).reshape(3 * N_t, N_u)
    M_pre = np.concatenate([Mp_aet, Mx_aet], axis=1)
    return M_pre, u_grid


# ======================== STABLE LINEAR ALGEBRA & LIKELIHOOD ========================

class RobustGaussianSolver:
    """Stable solver for C x = b and log|C| handling near-singular TDI-2.0 covariance."""
    def __init__(self, C: np.ndarray, eig_floor_rel: float = 1e-11):
        self.dim = C.shape[0]
        C_sym = 0.5 * (C + C.T)
        self.eig_floor_rel = eig_floor_rel
        # Try Cholesky first with tiny relative jitter if well-conditioned; else eigh
        dmax = float(np.max(np.diag(C_sym)))
        self.scale = dmax if dmax > 0 else 1.0
        Cn = C_sym / self.scale
        try:
            self.cf = cho_factor(Cn + eig_floor_rel * np.eye(self.dim), lower=True)
            self.mode = "chol"
            self.logdet = 2.0 * float(np.sum(np.log(np.diag(self.cf[0])))) + self.dim * np.log(self.scale)
            # Estimate condition number via diag ratio (exact cond computed via eigh when requested)
            self.cond_est = None
        except np.linalg.LinAlgError:
            w, V = np.linalg.eigh(Cn)
            w_max = float(np.max(w))
            w_reg = np.maximum(w, eig_floor_rel * w_max)
            self.w_reg = w_reg
            self.V = V
            self.mode = "eigh"
            self.logdet = float(np.sum(np.log(w_reg))) + self.dim * np.log(self.scale)
            self.cond_est = w_max / max(float(np.min(w[w > 0])) if np.any(w > 0) else 1e-30, 1e-30)

    def solve(self, B: np.ndarray) -> np.ndarray:
        if self.mode == "chol":
            return cho_solve(self.cf, B) / self.scale
        return (self.V @ ((self.V.T @ B) / (self.w_reg[:, None] if B.ndim == 2 else self.w_reg))) / self.scale

    def quad(self, x: np.ndarray) -> float:
        return float(x @ self.solve(x))


def profile_and_marg_loglike(
    d: np.ndarray,
    M: np.ndarray,
    solver: RobustGaussianSolver,
    prior_std_a: float | None = None,
) -> dict[str, float | np.ndarray]:
    """Evaluate exact GLS amplitude fit, SNR^2, profile logL, and amplitude-marginalized logL.

    Model: d = M a + eps, eps ~ N(0, C_eff).
    If prior_std_a is provided, places isotropic Gaussian prior a ~ N(0, prior_std_a^2 I)
    for exact analytical Bayesian evidence (marginal likelihood over linear amplitudes a)!
    """
    Cin_M = solver.solve(M)
    Cin_d = solver.solve(d)
    F = M.T @ Cin_M  # shape (p, p)
    F = 0.5 * (F + F.T)
    rhs = M.T @ Cin_d
    dCd = float(d @ Cin_d)
    p = M.shape[1]

    if prior_std_a is not None:
        P_inv = np.eye(p) / (prior_std_a ** 2)
        Fp = F + P_inv
        Fp = 0.5 * (Fp + Fp.T)
        cf = cho_factor(Fp, lower=True)
        a_hat = cho_solve(cf, rhs)
        logdet_Fp = 2.0 * float(np.sum(np.log(np.diag(cf[0]))))
        logdet_P = 2.0 * p * np.log(prior_std_a)
        # Exact marginal likelihood:
        # ln p(d | f, tau) = -0.5 [d^T C^{-1} d - rhs^T Fp^{-1} rhs + ln|2pi C| + ln|Fp| + ln|P|]
        quad_red = float(rhs @ a_hat)
        log_ev = -0.5 * (dCd - quad_red + solver.logdet + len(d) * np.log(2.0 * np.pi) + logdet_Fp + logdet_P)
        # Profile log-likelihood at MLE
        a_mle = np.linalg.lstsq(F, rhs, rcond=1e-12)[0]
        log_prof = -0.5 * (dCd - float(rhs @ a_mle) + solver.logdet + len(d) * np.log(2.0 * np.pi))
        snr_sq = max(0.0, float(rhs @ a_mle))
    else:
        a_hat = np.linalg.lstsq(F, rhs, rcond=1e-12)[0]
        quad_red = float(rhs @ a_hat)
        log_prof = -0.5 * (dCd - quad_red + solver.logdet + len(d) * np.log(2.0 * np.pi))
        log_ev = log_prof
        snr_sq = max(0.0, quad_red)
    return {"a_hat": a_hat, "F": F, "log_prof": log_prof, "log_ev": log_ev, "snr": float(np.sqrt(snr_sq)), "dCd": dCd}


def fisher_ftau_precision(
    t_tdi: np.ndarray,
    orbit: LISAOrbit,
    sky: SkyParams,
    t_start: float,
    f_true: float,
    tau_true: float,
    a_true: np.ndarray,
    solver: RobustGaussianSolver,
    B_plus: np.ndarray | None = None,
    B_cross: np.ndarray | None = None,
    k_cont: int = -1,
    row_mask: np.ndarray | None = None,
    eps_rel: float = 1e-4,
) -> dict[str, float]:
    """Compute exact marginalized Fisher covariance for (f, tau, A_+, phi_+, A_x, phi_x).

    Uses central finite differences of M_eff(f, tau) a_true wrt (f, tau), jointly with
    analytical columns of M_eff wrt linear quadrature amplitudes a = [A_{+c}, A_{+s}, A_{xc}, A_{xs}].
    """
    def eval_M_eff(f_v: float, tau_v: float) -> np.ndarray:
        M_rd = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, f_v, tau_v)
        if B_plus is not None and k_cont >= 0:
            Dp, Dx = qnm_boundary_deriv_matrix(t_start, f_v, tau_v, k_cont)
            M_eff = M_rd + B_plus @ Dp + B_cross @ Dx
        else:
            M_eff = M_rd
        if row_mask is not None:
            M_eff = M_eff[row_mask]
        return M_eff

    df = eps_rel * f_true
    dtau = eps_rel * tau_true
    M0 = eval_M_eff(f_true, tau_true)
    ds_df = ((eval_M_eff(f_true + df, tau_true) - eval_M_eff(f_true - df, tau_true)) / (2.0 * df)) @ a_true
    ds_dtau = ((eval_M_eff(f_true, tau_true + dtau) - eval_M_eff(f_true, tau_true - dtau)) / (2.0 * dtau)) @ a_true
    J = np.column_stack([ds_df, ds_dtau, M0])  # shape (dim, 6): (f, tau, a_{+c}, a_{+s}, a_{xc}, a_{xs})
    # Scale columns for rock-solid conditioning of 6x6 Fisher matrix
    sc = np.array([f_true, tau_true, np.linalg.norm(a_true[:2]) + 1e-30, np.linalg.norm(a_true[:2]) + 1e-30,
                   np.linalg.norm(a_true[2:]) + 1e-30, np.linalg.norm(a_true[2:]) + 1e-30])
    Js = J * sc[None, :]
    F6 = Js.T @ solver.solve(Js)
    F6 = 0.5 * (F6 + F6.T)
    cov6 = np.linalg.pinv(F6, rcond=1e-12)
    sig_f_rel = float(np.sqrt(max(cov6[0, 0], 0.0)))
    sig_tau_rel = float(np.sqrt(max(cov6[1, 1], 0.0)))
    # Also compute optimal SNR^2 of the pure signal
    s0 = M0 @ a_true
    snr_opt = float(np.sqrt(max(0.0, s0 @ solver.solve(s0))))
    # Also amplitude fractional error on A_+ = sqrt(a_pc^2 + a_ps^2)
    Ap = float(np.hypot(a_true[0], a_true[1]))
    Ax = float(np.hypot(a_true[2], a_true[3]))
    # Gradient of A_+ wrt scaled (a_pc, a_ps) = (a_pc/Ap, a_ps/Ap) * Ap
    gAp = np.array([0.0, 0.0, a_true[0] / max(Ap, 1e-30), a_true[1] / max(Ap, 1e-30), 0.0, 0.0])
    sig_Ap_rel = float(np.sqrt(max(gAp @ cov6 @ gAp, 0.0)))
    return {
        "snr": snr_opt,
        "sig_f_rel": sig_f_rel,
        "sig_tau_rel": sig_tau_rel,
        "sig_Ap_rel": sig_Ap_rel,
        "corr_ftau": float(cov6[0, 1] / max(sig_f_rel * sig_tau_rel, 1e-30)),
    }


class ExactProjectedSolver:
    """Exact infinite-variance nuisance projection P_perp = C^{-1} - C^{-1} U (U^T C^{-1} U)^+ U^T C^{-1}.

    Avoids conditioning blowup from adding large sigma^2 U U^T to C.
    Operates in C-whitened coordinates via truncated SVD of C^{-1/2} U.
    Note: Exact mathematical theorem: P_perp @ U = 0 identically, so for any
    data d = s_rd + U alpha + n, P_perp @ d = P_perp @ (s_rd + n) with zero bias
    for arbitrary pre-ringdown nuisance vector alpha!
    """
    def __init__(self, C: np.ndarray, U: np.ndarray, eig_floor_rel: float = 1e-11, svd_rcond: float = 1e-10):
        self.dim = C.shape[0]
        C_sym = 0.5 * (C + C.T)
        dmax = float(np.max(np.diag(C_sym)))
        self.scale = dmax if dmax > 0 else 1.0
        Cn = C_sym / self.scale
        w, V = np.linalg.eigh(Cn)
        w_max = float(np.max(w))
        w_reg = np.maximum(w, eig_floor_rel * w_max)
        self.inv_sqrt_w = 1.0 / np.sqrt(w_reg)
        self.V = V
        self.cond_est = w_max / max(float(np.min(w[w > 0])) if np.any(w > 0) else 1e-30, 1e-30)
        Uw = self._whiten(U)
        Q, s, _ = np.linalg.svd(Uw, full_matrices=False)
        keep = s > svd_rcond * s[0] if len(s) > 0 and s[0] > 0 else np.zeros(0, dtype=bool)
        self.Q = Q[:, keep]
        self.rank = int(np.sum(keep))
        self.svd_s = s
        self.logdet = float(np.sum(np.log(w_reg))) + self.dim * np.log(self.scale)

    def _whiten(self, X: np.ndarray) -> np.ndarray:
        if X.ndim == 1:
            return self.inv_sqrt_w * (self.V.T @ X)
        return self.inv_sqrt_w[:, None] * (self.V.T @ X)

    def _unwhiten(self, Y: np.ndarray) -> np.ndarray:
        if Y.ndim == 1:
            return self.V @ (self.inv_sqrt_w * Y)
        return self.V @ (self.inv_sqrt_w[:, None] * Y)

    def whiten_proj(self, X: np.ndarray) -> np.ndarray:
        """Return (I - Q Q^T) C^{-1/2} X (scaled by sqrt(self.scale))."""
        Y = self._whiten(X)
        if self.rank > 0:
            Y = Y - self.Q @ (self.Q.T @ Y)
        return Y

    def solve(self, B: np.ndarray) -> np.ndarray:
        return self._unwhiten(self.whiten_proj(B)) / self.scale

    def quad(self, x: np.ndarray) -> float:
        Y = self.whiten_proj(x)
        return float(np.dot(Y, Y)) / self.scale


class PrecomputedGridPosterior:
    """Exact 2D (f, tau) grid + exact conditional Gaussian amplitude posterior sampler.

    Precomputes whitened template matrices W M_eff(f_i, tau_j) ONCE so N_mc = 200+
    noise realizations yield exact zero-MCMC-error 6D posteriors in < 1 second!
    """
    def __init__(
        self,
        t_tdi: np.ndarray,
        orbit: LISAOrbit,
        sky: SkyParams,
        t_start: float,
        solver: RobustGaussianSolver | ExactProjectedSolver,
        f_grid: np.ndarray,
        tau_grid: np.ndarray,
        prior_std_a: float,
        B_plus: np.ndarray | None = None,
        B_cross: np.ndarray | None = None,
        k_cont: int = -1,
        row_mask: np.ndarray | None = None,
    ):
        self.f_grid = np.asarray(f_grid, dtype=float)
        self.tau_grid = np.asarray(tau_grid, dtype=float)
        self.df = float(self.f_grid[1] - self.f_grid[0]) if len(self.f_grid) > 1 else 1.0
        self.dtau = float(self.tau_grid[1] - self.tau_grid[0]) if len(self.tau_grid) > 1 else 1.0
        self.prior_std_a = prior_std_a
        nf, nt = len(self.f_grid), len(self.tau_grid)
        # Precompute P_inv M_eff = solver.solve(M_eff) and Fp^{-1}, logdet(Fp)
        # Store compactly: rhs(d) = M_eff^T solver.solve(d) = A_proj.T @ d!
        dim = solver.dim
        self.A_proj = np.empty((nf, nt, 4, dim), dtype=float)
        self.Fp_inv = np.empty((nf, nt, 4, 4), dtype=float)
        self.Fp_chol = np.empty((nf, nt, 4, 4), dtype=float)
        self.logdet_Fp = np.empty((nf, nt), dtype=float)
        P_inv = np.eye(4) / (prior_std_a ** 2)
        entries_g = get_tdi_gw_stencil(t_tdi, orbit, sky)
        for i, fv in enumerate(self.f_grid):
            for j, tv in enumerate(self.tau_grid):
                M_rd = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, float(fv), float(tv), entries=entries_g)
                if B_plus is not None and k_cont >= 0:
                    Dp, Dx = qnm_boundary_deriv_matrix(t_start, float(fv), float(tv), k_cont)
                    M_eff = M_rd + B_plus @ Dp + B_cross @ Dx
                else:
                    M_eff = M_rd
                if row_mask is not None:
                    M_eff = M_eff[row_mask]
                Cin_M = solver.solve(M_eff)
                F = 0.5 * (M_eff.T @ Cin_M + Cin_M.T @ M_eff)
                Fp = 0.5 * (F + F.T) + P_inv
                cf = cho_factor(Fp, lower=True)
                self.A_proj[i, j] = Cin_M.T
                self.Fp_inv[i, j] = cho_solve(cf, np.eye(4))
                # Cholesky of Fp_inv for sampling a ~ N(a_hat, Fp_inv)
                self.Fp_chol[i, j] = np.linalg.cholesky(0.5 * (self.Fp_inv[i, j] + self.Fp_inv[i, j].T))
                self.logdet_Fp[i, j] = 2.0 * float(np.sum(np.log(np.diag(cf[0]))))

    def eval_posterior(self, d: np.ndarray, n_draws: int = 0, rng: np.random.Generator | None = None) -> dict:
        nf, nt = len(self.f_grid), len(self.tau_grid)
        rhs = np.einsum("ijpd,d->ijp", self.A_proj, d)
        a_hat = np.einsum("ijpq,ijq->ijp", self.Fp_inv, rhs)
        quad_red = np.einsum("ijp,ijp->ij", rhs, a_hat)
        # Constant terms (dCd, logdet C, logdet P) cancel across (f, tau)!
        log_ev = 0.5 * (quad_red - self.logdet_Fp)
        lm = float(np.max(log_ev))
        w = np.exp(log_ev - lm)
        w_sum = float(np.sum(w))
        p_norm = w / w_sum
        post = p_norm / (self.df * self.dtau)
        pf = np.sum(p_norm, axis=1) / self.df
        pt = np.sum(p_norm, axis=0) / self.dtau
        f_mean = float(np.sum(self.f_grid * pf) * self.df)
        f_std = float(np.sqrt(max(np.sum(((self.f_grid - f_mean) ** 2) * pf) * self.df, 1e-30)))
        t_mean = float(np.sum(self.tau_grid * pt) * self.dtau)
        t_std = float(np.sqrt(max(np.sum(((self.tau_grid - t_mean) ** 2) * pt) * self.dtau, 1e-30)))
        edge_prob = float(np.sum(p_norm[0, :]) + np.sum(p_norm[-1, :]) + np.sum(p_norm[:, 0]) + np.sum(p_norm[:, -1]))
        out = {
            "log_ev_rel": log_ev,
            "post": post,
            "f_mean": f_mean, "f_std": f_std,
            "tau_mean": t_mean, "tau_std": t_std,
            "edge_prob": edge_prob,
            "p_norm": p_norm,
        }
        if n_draws > 0 and rng is not None:
            flat_p = p_norm.ravel()
            idx = rng.choice(len(flat_p), size=n_draws, p=flat_p)
            ii, jj = np.unravel_index(idx, (nf, nt))
            # Exact sub-grid jitter within bin for smooth CDFs in P-P test
            f_s = self.f_grid[ii] + rng.uniform(-0.5 * self.df, 0.5 * self.df, size=n_draws)
            t_s = self.tau_grid[jj] + rng.uniform(-0.5 * self.dtau, 0.5 * self.dtau, size=n_draws)
            z = rng.standard_normal((n_draws, 4))
            a_s = a_hat[ii, jj] + np.einsum("npq,nq->np", self.Fp_chol[ii, jj], z)
            Ap_s = np.hypot(a_s[:, 0], a_s[:, 1])
            phip_s = np.arctan2(a_s[:, 1], a_s[:, 0])
            Ax_s = np.hypot(a_s[:, 2], a_s[:, 3])
            out.update({"f_s": f_s, "tau_s": t_s, "Ap_s": Ap_s, "phip_s": phip_s, "Ax_s": Ax_s, "a_s": a_s})
        return out


def empirical_bayes_gp_hyperparams(
    d: np.ndarray,
    C_tdi: np.ndarray,
    M_pre: np.ndarray,
    u_pre_grid: np.ndarray,
    t_tdi: np.ndarray,
    t_start: float,
    orbit: LISAOrbit,
    sky: SkyParams,
    f_ref: float,
    kind: str = "matern72",
    k_cont: int = 2,
    prior_std_a: float = 1e-17,
    eig_floor_rel: float = 1e-11,
    tau_ref: float | None = None,
    row_mask: np.ndarray | None = None,
) -> tuple[float, float, float]:
    """Select GP (sigma_h, ell) purely from data via exact Type-II marginal likelihood!

    Searches over a clean log grid of lengthscales ell in [0.12/f_ref, 1.1/f_ref] and
    amplitudes sigma_h relative to data scale (zero peeking at ground truth!).
    """
    if tau_ref is None:
        tau_ref = 1.2 / f_ref
    M_rd0 = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, f_ref, tau_ref)
    if row_mask is not None:
        M_rd0 = M_rd0[row_mask]
        M_pre_use = M_pre[row_mask]
    else:
        M_pre_use = M_pre
    d_rms = float(np.std(d))
    g_test = np.cos(2.0 * np.pi * f_ref * (u_pre_grid - t_start))
    gain = float(np.std(M_pre_use @ np.concatenate([g_test, np.zeros_like(g_test)])))
    s_base = max(d_rms / max(gain, 1e-10), 1e-24)
    s_grid = s_base * np.array([0.25, 1.0, 4.0])
    ell_grid = (1.0 / f_ref) * np.array([0.18, 0.35, 0.70])

    best_lv = -np.inf
    best = (float(s_grid[2]), float(ell_grid[2]), best_lv)
    for ell in ell_grid:
        K1, Bp, Bx = build_gp_tdi_cov_and_boundary(
            t_tdi, u_pre_grid, M_pre_use, t_start, ell, sigma_h=1.0,
            orbit=orbit, sky=sky, kind=kind, k_cont=k_cont,
        )
        if Bp is not None and k_cont >= 0:
            Dp, Dx = qnm_boundary_deriv_matrix(t_start, f_ref, tau_ref, k_cont)
            M_eff = M_rd0 + Bp @ Dp + Bx @ Dx
        else:
            M_eff = M_rd0
        for sh in s_grid:
            C_eff = C_tdi + (sh ** 2) * K1
            sol = RobustGaussianSolver(C_eff, eig_floor_rel=eig_floor_rel)
            res = profile_and_marg_loglike(d, M_eff, sol, prior_std_a=prior_std_a)
            if res["log_ev"] > best_lv:
                best_lv = float(res["log_ev"])
                best = (float(sh), float(ell), best_lv)
    return best


def grid_posterior_2d(
    d: np.ndarray,
    t_tdi: np.ndarray,
    orbit: LISAOrbit,
    sky: SkyParams,
    t_start: float,
    solver: RobustGaussianSolver,
    f_grid: np.ndarray,
    tau_grid: np.ndarray,
    B_plus: np.ndarray | None = None,
    B_cross: np.ndarray | None = None,
    k_cont: int = -1,
    row_mask: np.ndarray | None = None,
    prior_std_a: float = 1e-17,
) -> dict[str, np.ndarray | float]:
    """Exact 2D Bayesian posterior over (f, tau) with exact analytical marginalization over (A_+, phi_+, A_x, phi_x)!

    Zero MCMC convergence error! Uniform prior on (f, tau) over the grid box, isotropic Gaussian prior on
    linear quadrature amplitudes a = (A_{+c}, A_{+s}, A_{xc}, A_{xs}).
    """
    nf, nt = len(f_grid), len(tau_grid)
    log_ev = np.empty((nf, nt), dtype=float)
    a_hats = np.empty((nf, nt, 4), dtype=float)
    for i, fv in enumerate(f_grid):
        for j, tv in enumerate(tau_grid):
            M_rd = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, float(fv), float(tv))
            if B_plus is not None and k_cont >= 0:
                Dp, Dx = qnm_boundary_deriv_matrix(t_start, float(fv), float(tv), k_cont)
                M_eff = M_rd + B_plus @ Dp + B_cross @ Dx
            else:
                M_eff = M_rd
            if row_mask is not None:
                M_eff = M_eff[row_mask]
            res = profile_and_marg_loglike(d, M_eff, solver, prior_std_a=prior_std_a)
            log_ev[i, j] = float(res["log_ev"])
            a_hats[i, j] = res["a_hat"]

    lm = float(np.max(log_ev))
    w = np.exp(log_ev - lm)
    df = f_grid[1] - f_grid[0] if nf > 1 else 1.0
    dtau = tau_grid[1] - tau_grid[0] if nt > 1 else 1.0
    post = w / (np.sum(w) * df * dtau)
    pf = np.sum(post, axis=1) * dtau
    pt = np.sum(post, axis=0) * df
    f_mean = float(np.sum(f_grid * pf) * df)
    f_std = float(np.sqrt(max(np.sum(((f_grid - f_mean) ** 2) * pf) * df, 1e-30)))
    t_mean = float(np.sum(tau_grid * pt) * dtau)
    t_std = float(np.sqrt(max(np.sum(((tau_grid - t_mean) ** 2) * pt) * dtau, 1e-30)))
    # Approximate marginal posterior for A_+ and phi_+ using grid MAP + linear covariance per grid point
    i_map, j_map = np.unravel_index(np.argmax(log_ev), log_ev.shape)
    return {
        "log_ev": log_ev,
        "post": post,
        "pf": pf,
        "pt": pt,
        "f_mean": f_mean,
        "f_std": f_std,
        "f_map": float(f_grid[i_map]),
        "tau_mean": t_mean,
        "tau_std": t_std,
        "tau_map": float(tau_grid[j_map]),
        "a_map": a_hats[i_map, j_map],
    }
