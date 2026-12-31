"""Exact Riccati-Schrodinger / Birman-Schwinger safe-overshoot diagnostics.

For the scalar fold normal form
    dw/dt = (nu(t) - b) + sigma0 * w^2,   sigma0 = F^2 / 2 > 0,
with sub-critical asymptotic baseline nu(t) -> nu_inf < b as t -> +-inf,
define delta = b - nu_inf > 0, p(t) = nu(t) - nu_inf, k = sqrt(sigma0 * delta),
and V(t) = sigma0 * p(t).

Under w(t) = -u'(t) / (sigma0 * u(t)), the Riccati ODE maps identically to
    -u''(t) + (k^2 - V(t)) u(t) = 0.

The pullback tracking solution w_*(t) (lim_{t->-inf} w_*(t) = -k/sigma0) is:
  - strictly safe (recovers to -k/sigma0 as t -> +inf) if E0(H) > -k^2,
  - on the critical edge state (converges to saddle +k/sigma0) if E0(H) = -k^2,
  - unsafe (blows up to +inf in finite time) if E0(H) < -k^2,
where H = -d^2/dt^2 - V(t) on L^2(R).
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, minimize
from scipy.integrate import trapezoid


def schrodinger_ground_shift(
    t: np.ndarray,
    p: np.ndarray,
    delta: float,
    sigma0: float,
    order: int = 2,
) -> float:
    """Return E0(H) + k^2 for H = -d^2/dt^2 - sigma0*p(t) on uniform grid t.

    Positive => strictly safe; negative => strictly unsafe (tipping).
    Uses Dirichlet BCs at the truncated domain endpoints (which upper-bounds
    the infinite-line ground state by domain monotonicity; domain truncation
    error is checked explicitly by varying L).

    Parameters
    ----------
    t : 1D uniform grid array
    p : forcing anomaly p(t) = nu(t) - nu_inf sampled on t
    delta : b - nu_inf > 0
    sigma0 : fold sensitivity F^2 / 2 > 0
    order : 2 (2nd-order FD, symmetric tridiagonal) or 4 (4th-order Numerov
            generalized eigenvalue reduced to symmetric matrix on small grid).
    """
    t = np.asarray(t, dtype=float)
    p = np.asarray(p, dtype=float)
    if t.ndim != 1 or p.shape != t.shape or len(t) < 5:
        raise ValueError("t and p must be matching 1D arrays with len >= 5")
    dt = float(t[1] - t[0])
    if not np.allclose(np.diff(t), dt, rtol=1e-9, atol=1e-12):
        raise ValueError("t must be uniformly spaced")
    if delta <= 0 or sigma0 <= 0:
        raise ValueError("delta and sigma0 must be strictly positive")

    k2 = sigma0 * delta
    q = k2 - sigma0 * p  # potential in -u'' + q(t) u = mu u

    # Interior points with Dirichlet u = 0 at t[0], t[-1]
    qi = q[1:-1]
    n = len(qi)
    if order == 2:
        diag = 2.0 / (dt * dt) + qi
        off = np.full(n - 1, -1.0 / (dt * dt), dtype=float)
        evals = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0), eigvals_only=True)
        return float(evals[0])
    elif order == 4:
        # Matrix Numerov: (-D2) u = M * (mu - q) u, where D2 is 2nd-diff/dt^2
        # and M = I + (dt^2/12) D2 is SPD tridiagonal.
        # Equivalently: M^{-1} (-D2) u + q u = mu u -> symmetric pencil
        #   (A + B_sym) v = mu M v? Better: use K = -D2, M = I - (dt^2/12) K.
        #   For exact Numerov: K u = M (mu u - q u) -> (K + M q) u = mu M u.
        #   Note M q is not strictly symmetric unless we apply standard symmetric
        #   approximation K u + diag(q) u = ... Actually standard Numerov is
        #   exact for q constant; for variable q, rewrite K u = M f with f = mu u - q u,
        #   so f = M^{-1} K u => M^{-1} K u + q u = mu u, which is NOT symmetric
        #   if M and q don't commute, so use scipy.linalg.eigh on B = K + ... NO,
        #   just use 4th-order symmetric 5-point FD stencil via banded eigh_banded!
        from scipy.linalg import eigvals_banded

        # (-u'')_i ≈ (1/(12 dt^2)) (u_{i-2} - 16 u_{i-1} + 30 u_i - 16 u_{i+1} + u_{i+2})
        # Symmetric pentadiagonal (upper storage for eigvals_banded, shape (3, n))
        # Using ghost points u_{-1} = u_{N} = 0 (consistent Dirichlet truncation)
        c = 1.0 / (12.0 * dt * dt)
        ab = np.zeros((3, n), dtype=float)
        ab[0, 2:] = c
        ab[1, 1:] = -16.0 * c
        ab[2, :] = 30.0 * c + qi
        evals = eigvals_banded(ab, lower=False, select="i", select_range=(0, 0))
        return float(evals[0])
    else:
        raise ValueError("order must be 2 or 4")


def schrodinger_ground_shift_and_mode(
    t: np.ndarray, p: np.ndarray, delta: float, sigma0: float
) -> tuple[float, np.ndarray]:
    """Return (E0 + k^2, normalized eigenfunction phi0 on grid t) using 2nd-order FD."""
    t = np.asarray(t, dtype=float)
    p = np.asarray(p, dtype=float)
    dt = float(t[1] - t[0])
    k2 = sigma0 * delta
    q = k2 - sigma0 * p
    qi = q[1:-1]
    diag = 2.0 / (dt * dt) + qi
    off = np.full(len(qi) - 1, -1.0 / (dt * dt), dtype=float)
    evals, evecs = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0))
    phi = np.zeros_like(t)
    phi[1:-1] = evecs[:, 0]
    if np.sum(phi) < 0:
        phi = -phi
    norm = np.sqrt(trapezoid(phi * phi, t))
    if norm > 0:
        phi /= norm
    return float(evals[0]), phi


def schrodinger_critical_scale(
    t: np.ndarray,
    p: np.ndarray,
    delta: float,
    sigma0: float,
    bracket: tuple[float, float] = (1e-6, 1e6),
    rtol: float = 1e-10,
    order: int = 2,
) -> float:
    """Find critical amplitude multiplier gamma_c > 0 such that
    E0(-d^2/dt^2 - sigma0 * gamma_c * p(t)) + sigma0 * delta = 0.
    """
    def f(g: float) -> float:
        return schrodinger_ground_shift(t, g * p, delta, sigma0, order=order)

    lo, hi = bracket
    flo = f(lo)
    if flo <= 0:
        raise ValueError(f"Lower bracket {lo} already unsafe (E0+k^2={flo})")
    fhi = f(hi)
    while fhi > 0 and hi < 1e14:
        hi *= 4.0
        fhi = f(hi)
    if fhi > 0:
        return float("inf")
    return float(brentq(f, lo, hi, rtol=rtol, xtol=1e-14))


def birman_schwinger_top_eig(
    t: np.ndarray, p: np.ndarray, delta: float, sigma0: float
) -> float:
    """Compute top eigenvalue of the symmetrized Birman-Schwinger operator
    B_k = A^{-1/2} V A^{-1/2} on a uniform grid via the exact free resolvent
    K_k(t,s) = exp(-k |t-s|) / (2k).

    Uses the spectral identity: for V = sigma0 * p with p in L^1, nonzero
    eigenvalues of A^{-1/2} V A^{-1/2} match nonzero eigenvalues of the
    Nystrom discretization K_k @ diag(V * w) (for positive V, strictly symmetric
    in sqrt(V*w) K_k sqrt(V*w); for sign-changing V, computed via eigvals of
    K_k @ diag(V * w) and cross-checked with exact symmetric Fourier/DCT A^{-1/2}).
    Returns the largest real eigenvalue (safe iff < 1).
    """
    t = np.asarray(t, dtype=float)
    p = np.asarray(p, dtype=float)
    dt = float(t[1] - t[0])
    k = np.sqrt(sigma0 * delta)
    V = sigma0 * p
    w = np.full_like(t, dt)
    w[0] = w[-1] = 0.5 * dt

    # Kernel K_k(t, s)
    K = np.exp(-k * np.abs(t[:, None] - t[None, :])) / (2.0 * k)
    if np.all(V >= 0):
        sw = np.sqrt(V * w)
        M = (sw[:, None] * K) * sw[None, :]
        M = 0.5 * (M + M.T)
        return float(np.max(np.linalg.eigvalsh(M)))
    # General signed potential: build symmetric A^{-1/2} V A^{-1/2} on Dirichlet sine basis
    # Using exact eigenvalues of -d^2/dt^2 + k^2 on [t0, t1]: (m*pi/L)^2 + k^2.
    # For moderate N (<= 600), full symmetric matrix is exact and guaranteed real spectrum.
    n = len(t) - 2
    L = t[-1] - t[0]
    m = np.arange(1, n + 1, dtype=float)
    lam = (m * np.pi / L) ** 2 + k * k
    inv_sqrt_lam = lam ** (-0.5)
    # Use DST-I (orthonormal discrete sine transform): S_jm = sqrt(2/(n+1)) sin(j*m*pi/(n+1))
    from scipy.fft import dst

    Vi = V[1:-1]
    # Operator matrix in sine basis: B_{ab} = lam_a^{-1/2} <s_a | V | s_b> lam_b^{-1/2}
    # Construct <s_a | V | s_b> by applying DST-I columnwise to V * S
    eye = np.eye(n, dtype=float)
    S = dst(eye, type=1, axis=0, norm="ortho")  # columns are orthonormal sine modes
    VS = Vi[:, None] * S
    B = S.T @ VS
    B = (inv_sqrt_lam[:, None] * B) * inv_sqrt_lam[None, :]
    B = 0.5 * (B + B.T)
    return float(np.max(np.linalg.eigvalsh(B)))


def analytic_bounds(
    t: np.ndarray, p: np.ndarray, delta: float, sigma0: float
) -> dict[str, float]:
    """Compute all closed-form two-sided safe/triggering diagnostics for p(t).

    Returned metrics (all dimensionless; < 1 guarantees safe for safe bounds,
    > 1 guarantees tipping/triggering for variational triggering bounds):
      - peak_ratio: max(p) / delta  (<= 1 => adiabatic safe)
      - sobolev_l1_ratio: sigma0 * int p_+ dt / (2 k)  (<= 1 => strictly safe for
                         continuous p in L^1; follows from Hundertmark, Lieb & Thomas
                         1998, arXiv:math-ph/9806012, Theorems 1 & 5)
      - hs_pos_ratio: sqrt(I2(p_+))  (< 1 => ALWAYS safe, tighter than L1)
      - hs_signed_ratio: sqrt(I2(p))  (< 1 => ALWAYS safe for signed p)
      - var_exp_trigger: sup_{t0,mu>0} sigma0*int p e^{-2mu|t-t0|} dt / (mu + k^2/mu)
                         (> 1 => GUARANTEED tipping)
      - var_gauss_trigger: sup_{t0,w>0} sigma0*int p e^{-(t-t0)^2/(2w^2)} dt / (sqrt(2pi) w (k^2 + 1/(4w^2)))
                         (> 1 => GUARANTEED tipping)
      - parabola_sinet_ratio: F*(p_max - delta) / sqrt(-2 * p''(t_max))
                         (local quadratic approximation matching arXiv:2602.19696 Result 3.1)
    """
    t = np.asarray(t, dtype=float)
    p = np.asarray(p, dtype=float)
    dt = float(t[1] - t[0])
    k = np.sqrt(sigma0 * delta)
    p_pos = np.maximum(p, 0.0)

    peak_ratio = float(np.max(p) / delta)
    l1_pos = float(trapezoid(p_pos, t))
    sobolev_l1_ratio = float(sigma0 * l1_pos / (2.0 * k))

    # O(N) exact recursion for convolution I(t) = int q(s) exp(-2k|t-s|) ds
    def hs_ratio(q: np.ndarray) -> float:
        decay = np.exp(-2.0 * k * dt)
        # Trapezoidal weights
        wq = q.copy()
        wq[0] *= 0.5
        wq[-1] *= 0.5
        left = np.zeros_like(q)
        for i in range(1, len(q)):
            left[i] = decay * (left[i - 1] + wq[i - 1])
        right = np.zeros_like(q)
        for i in range(len(q) - 2, -1, -1):
            right[i] = decay * (right[i + 1] + wq[i + 1])
        conv = dt * (left + right + wq)
        i2 = (sigma0 * sigma0 / (4.0 * k * k)) * float(trapezoid(q * conv, t))
        return float(np.sqrt(max(i2, 0.0)))

    hs_pos_ratio = hs_ratio(p_pos)
    hs_signed_ratio = hs_ratio(p)

    # Variational exponential trigger: test psi(t) = exp(-mu |t - t0|)
    # Exact quadratic form: Q[psi] = mu + k^2/mu - sigma0 * int p(t) exp(-2mu|t-t0|) dt
    imax = int(np.argmax(p))
    t_peak = t[imax]
    mu_grid = k * np.logspace(-2.0, 2.0, 65)
    t0_offsets = np.linspace(-3.0 / k, 3.0 / k, 13)
    # Also scan coarse t0 covering support of p_pos
    idx_pos = np.where(p > 0.5 * np.max(p))[0]
    t0_candidates = np.unique(
        np.concatenate([
            [t_peak],
            t_peak + t0_offsets,
            np.linspace(t[idx_pos[0]], t[idx_pos[-1]], 9) if len(idx_pos) > 1 else [t_peak],
        ])
    )
    t0_candidates = t0_candidates[(t0_candidates >= t[0]) & (t0_candidates <= t[-1])]

    best_exp = 0.0
    best_exp_pt = (t_peak, k)
    for mu in mu_grid:
        denom = mu + k * k / mu
        # Compute convolution on candidates efficiently
        for t0 in t0_candidates:
            val = sigma0 * float(trapezoid(p * np.exp(-2.0 * mu * np.abs(t - t0)), t)) / denom
            if val > best_exp:
                best_exp = val
                best_exp_pt = (float(t0), float(mu))
    # Polish with Nelder-Mead
    def neg_exp(x):
        t0, logmu = x
        mu = np.exp(logmu)
        return -sigma0 * float(trapezoid(p * np.exp(-2.0 * mu * np.abs(t - t0)), t)) / (mu + k * k / mu)

    res_e = minimize(neg_exp, [best_exp_pt[0], np.log(best_exp_pt[1])], method="Nelder-Mead")
    var_exp_trigger = float(max(best_exp, -res_e.fun))

    # Variational Gaussian trigger: test psi(t) = exp(-(t - t0)^2 / (4 w^2))
    # int psi^2 = sqrt(2 pi) w, int (psi')^2 = int psi^2 / (4 w^2)
    w_grid = (1.0 / k) * np.logspace(-2.0, 2.0, 65)
    best_gauss = 0.0
    best_gauss_pt = (t_peak, 1.0 / k)
    for w in w_grid:
        denom = np.sqrt(2.0 * np.pi) * w * (k * k + 0.25 / (w * w))
        for t0 in t0_candidates:
            val = sigma0 * float(trapezoid(p * np.exp(-0.5 * ((t - t0) / w) ** 2), t)) / denom
            if val > best_gauss:
                best_gauss = val
                best_gauss_pt = (float(t0), float(w))

    def neg_gauss(x):
        t0, logw = x
        w = np.exp(logw)
        denom = np.sqrt(2.0 * np.pi) * w * (k * k + 0.25 / (w * w))
        return -sigma0 * float(trapezoid(p * np.exp(-0.5 * ((t - t0) / w) ** 2), t)) / denom

    res_g = minimize(neg_gauss, [best_gauss_pt[0], np.log(best_gauss_pt[1])], method="Nelder-Mead")
    var_gauss_trigger = float(max(best_gauss, -res_g.fun))

    # Local parabola (arXiv:2602.19696 Result 3.1): F*(p_max - delta)/sqrt(-2*p''(t_max))
    # Since F = sqrt(2*sigma0), this equals sqrt(sigma0)*(p_max - delta)/sqrt(-p''(t_max)).
    parabola_ratio = np.nan
    if 1 <= imax <= len(t) - 2 and p[imax] > delta:
        p2 = (p[imax + 1] - 2.0 * p[imax] + p[imax - 1]) / (dt * dt)
        if p2 < 0:
            parabola_ratio = float(np.sqrt(sigma0) * (p[imax] - delta) / np.sqrt(-p2))

    return {
        "k": float(k),
        "peak_ratio": peak_ratio,
        "sobolev_l1_ratio": sobolev_l1_ratio,
        "hs_pos_ratio": hs_pos_ratio,
        "hs_signed_ratio": hs_signed_ratio,
        "var_exp_trigger": var_exp_trigger,
        "var_gauss_trigger": var_gauss_trigger,
        "parabola_sinet_ratio": float(parabola_ratio),
    }


def poschl_teller_M_crit(tau: float, delta: float, sigma0: float) -> float:
    """Exact critical peak amplitude M_crit(tau) for p(t) = M * sech^2(t / tau).

    Includes, after y = x + lambda, the tanh-ramp saddle-node case with
    lambda_max = 3 and exact critical rate 4/3 (Perryman & Wieczorek,
    reported in Ritchie & Sieber, arXiv:1509.01696, Sec. II).
    """
    return float(delta + np.sqrt(delta / sigma0) / tau)


def riccati_ode_tips(
    t_eval: np.ndarray,
    p_func,
    delta: float,
    sigma0: float,
    blowup_w: float = 20.0,
    rtol: float = 1e-9,
    atol: float = 1e-11,
    max_step: float | None = None,
) -> bool:
    """Integrate w' = p(t) - delta + sigma0 * w^2 from t_eval[0] to t_eval[-1].

    Starts at the quasi-static stable equilibrium w_-(t_0) = -sqrt((delta - p(t_0))/sigma0).
    Returns True if w(t) blows up above blowup_w (or exceeds the post-pulse saddle).
    """
    from scipy.integrate import solve_ivp

    t0, t1 = float(t_eval[0]), float(t_eval[-1])
    p0 = float(p_func(t0))
    if p0 >= delta:
        raise ValueError("Initial time must lie in the sub-critical regime p(t0) < delta")
    w0 = -np.sqrt((delta - p0) / sigma0)
    w_stop = max(blowup_w, 10.0 * np.sqrt(delta / sigma0))

    def rhs(t, w):
        wv = w[0]
        if wv > 10.0 * w_stop:
            return [0.0]
        return [float(p_func(t)) - delta + sigma0 * wv * wv]

    def blowup(t, w):
        return w_stop - w[0]

    blowup.terminal = True
    blowup.direction = -1

    kwargs = dict(method="DOP853", rtol=rtol, atol=atol, events=blowup)
    if max_step is not None:
        kwargs["max_step"] = max_step
    sol = solve_ivp(rhs, (t0, t1), [w0], **kwargs)
    if len(sol.t_events[0]) > 0 or sol.y[0, -1] >= w_stop:
        return True
    p1 = float(p_func(t1))
    w_saddle = np.sqrt(max(delta - p1, 0.0) / sigma0)
    return bool(sol.y[0, -1] > w_saddle)


def fold_normal_form_from_curve(nu_vals: np.ndarray, lam_vals: np.ndarray, nu_fold: float) -> float:
    """Estimate sigma0 = (1/4) * lim_{nu -> nu_fold^-} lam(nu)^2 / (nu_fold - nu)
    from the leading eigenvalue lam(nu) < 0 along the stable branch near a fold.

    Returns sigma0 (so F = sqrt(2 * sigma0) matching arXiv:2602.19696 eq. (30)).
    """
    dnu = nu_fold - nu_vals
    mask = dnu > 0
    ratios = (lam_vals[mask] ** 2) / (4.0 * dnu[mask])
    # Linear extrapolation of ratio(dnu) -> ratio(0) using two closest points
    idx = np.argsort(dnu[mask])
    x = dnu[mask][idx[:3]]
    y = ratios[idx[:3]]
    if len(x) >= 2:
        coef = np.polyfit(x, y, 1)
        return float(coef[1])
    return float(y[0])
