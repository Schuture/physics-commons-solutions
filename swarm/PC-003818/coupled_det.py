"""Coupled-channel d=3 functional determinant solver for O(3)-symmetric multi-field bounces.

Uses the finite-temperature matrix GY framework of Ekstedt (arXiv:2104.11804,
Appendix B.1, Sec. 5.2, Appendix D). The zero-mode routine evaluates a
differentiated column in a rotated basis. See zero_mode_check.py for a
comparison with the normalized cofactor form of Eq. (D.9).

Implements three methods on a common numerical bounce:
  1. Matrix Gel'fand-Yaglom ODE (DOP853 in float64 + optional mpmath RK4 check),
     with scaled Bessel log-derivative, sampled l=0 determinant sign changes,
     and l=1 translational zero-mode removal.
  2. Coupled-channel Birman-Schwinger / Fredholm determinant det(I + G_{l,f} Delta W) via
     composite Gauss-Legendre quadrature of the decaying free kernel.
  3. Finite-ball symmetric block-tridiagonal finite-difference LDL^T ratio
     and inertia of the discrete matrix.

Dimensional regularization in d = 3 - 2*eps (MS-bar):
  The scalar log determinant has no one-loop 1/eps subtraction in d=3.
  With nu = l + 1/2 and deg(3; l) = 2*l + 1 = 2*nu:
    ln |det' O / det O_f| = ln|R_0| + 3*ln|R_1'| - 2*I_1 - (I_2 / 4)*zeta(2, 5/2)
                            + sum_{l>=2} (2l+1) * [ ln R_l - I_1/(2*nu) + I_2/(8*nu^3) ],
  where I_1 = int_0^inf r tr(W(r) - W_f) dr, I_2 = int_0^inf r^3 tr(W(r)^2 - W_f^2) dr,
  and zeta(2, 5/2) = pi^2/2 - 4 - 4/9 = pi^2/2 - 40/9.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import mpmath as mp
from scipy.integrate import solve_bvp, solve_ivp
from scipy.linalg import eigh, lu_factor, lu_solve, det, svd, solve
from scipy.special import ive, kve, roots_legendre


ZETA2_5_2 = 0.5 * np.pi**2 - 4.0 - 4.0 / 9.0


# ---------------------------------------------------------------------------
# 1. High-precision adaptive O(3) multi-field bounce solver (solve_bvp)
# ---------------------------------------------------------------------------
def solve_bounce_bvp(pot, phi_init_func, rmax=22.0, tol=1e-10, max_nodes=25000, n_init=200):
    """Solve phi'' + (2/r) phi' = grad V(phi) by collocation on [0, rmax] with a singular origin."""
    nf = pot.nf
    W_f = pot.hess(pot.phi_f)
    evals_f, U_f = eigh(W_f)
    if np.any(evals_f <= 0):
        raise ValueError(f"False vacuum Hessian not positive definite: {evals_f}")
    m_f = np.sqrt(evals_f)

    # Exact singular term S/r * y at r=0 for y = [phi, phi']
    S = np.zeros((2 * nf, 2 * nf))
    for a in range(nf):
        S[nf + a, nf + a] = -2.0

    def fun(r, y):
        phi = y[:nf].T  # (n, nf)
        dphi = y[nf:]   # (nf, n)
        g = pot.grad(phi).T
        return np.vstack([dphi, g])

    def bc(ya, yb):
        # At r=0: phi'(0) = 0.
        # At r=rmax use the decaying Robin condition for the linearized tail.
        #   d(u_a)/dr + (m_a + 1/rmax) * (u_a - u_{f,a}) = 0
        diff = U_f.T @ (yb[:nf] - pot.phi_f)
        ddiff = U_f.T @ yb[nf:]
        robin = ddiff + (m_f + 1.0 / rmax) * diff
        return np.concatenate([ya[nf:], robin])

    r_init = np.linspace(0.0, rmax, n_init)
    y_init = np.zeros((2 * nf, n_init))
    p0 = phi_init_func(r_init)
    y_init[:nf] = p0.T
    y_init[nf:] = np.gradient(p0, r_init, axis=0).T

    sol = solve_bvp(fun, bc, r_init, y_init, S=S, tol=tol, max_nodes=max_nodes)
    if not sol.success:
        raise RuntimeError(f"solve_bvp failed: {sol.message}")

    # Compute S3, K, U and virial residual (K + 3U)/K using Gauss-Legendre on solution
    r_g, w_g = gl_panel_nodes(0.0, rmax, n_panels=16, order=24)
    yv = sol.sol(r_g)
    phi_g = yv[:nf].T
    dphi_g = yv[nf:].T
    V_g = pot.V(phi_g) - float(pot.V(pot.phi_f))
    K = 4.0 * np.pi * float(np.sum(w_g * r_g**2 * 0.5 * np.sum(dphi_g**2, axis=1)))
    U = 4.0 * np.pi * float(np.sum(w_g * r_g**2 * V_g))
    S3 = K + U
    virial = (K + 3.0 * U) / K if K > 0 else np.nan
    return {
        "sol": sol,
        "rmax": rmax,
        "nf": nf,
        "W_f": W_f,
        "m_f": m_f,
        "U_f": U_f,
        "S3": S3,
        "K": K,
        "U": U,
        "virial": virial,
        "phi0": sol.sol(0.0)[:nf].copy(),
        "grad_phi0": pot.grad(sol.sol(0.0)[:nf]).copy(),
        "phi_rmax": sol.sol(rmax)[:nf].copy(),
        "u0_norm2": 3.0 * S3 / (4.0 * np.pi),
    }


def gl_panel_nodes(a, b, n_panels=12, order=20, log_cluster=False):
    """Composite Gauss-Legendre nodes and weights on [a, b]."""
    x, wt = roots_legendre(order)
    if log_cluster and a == 0.0:
        edges = np.geomspace(1e-3, b, n_panels)
        edges = np.concatenate([[0.0], edges])
    else:
        edges = np.linspace(a, b, n_panels + 1)
    xs, ws = [], []
    for i in range(len(edges) - 1):
        l, u = edges[i], edges[i + 1]
        xs.append(0.5 * (u - l) * x + 0.5 * (u + l))
        ws.append(0.5 * (u - l) * wt)
    return np.concatenate(xs), np.concatenate(ws)


def compute_moments(bounce, pot, rmax=None, n_panels=20, order=24):
    """Compute I1 = int r tr(Delta W) dr and I2 = int r^3 tr(W^2 - W_f^2) dr,
    plus non-commutativity norm max||[W(r1), W(r2)]||_F."""
    rmax = bounce["rmax"] if rmax is None else rmax
    r_g, w_g = gl_panel_nodes(0.0, rmax, n_panels=n_panels, order=order)
    phi_g = bounce["sol"].sol(r_g)[:pot.nf].T
    W_g = pot.hess(phi_g)
    W_f = bounce["W_f"]
    dW = W_g - W_f[None, :, :]
    tr_dW = np.trace(dW, axis1=1, axis2=2)
    W2_diff = np.einsum("...ij,...ji->...", W_g, W_g) - float(np.sum(W_f * W_f))
    I1 = float(np.sum(w_g * r_g * tr_dW))
    I2 = float(np.sum(w_g * r_g**3 * W2_diff))

    # Sample commutators on [0, min(8, rmax)]
    rs_c = np.linspace(0.0, min(8.0, rmax), 40)
    Wc = pot.hess(bounce["sol"].sol(rs_c)[:pot.nf].T)
    comm_max = 0.0
    for i in range(len(rs_c)):
        for j in range(i + 1, len(rs_c)):
            cn = float(np.linalg.norm(Wc[i] @ Wc[j] - Wc[j] @ Wc[i], ord="fro"))
            if cn > comm_max:
                comm_max = cn
    # Integrate the squared norm of u0(r) = r*phi_b'(r).
    dphi_g = bounce["sol"].sol(r_g)[pot.nf:].T
    u0_norm2 = float(np.sum(w_g * r_g**2 * np.sum(dphi_g**2, axis=1)))
    return I1, I2, comm_max, u0_norm2


# ---------------------------------------------------------------------------
# 2. Exponentially scaled spherical Bessel helpers
# ---------------------------------------------------------------------------
def _bessel_i_ratio_cf(nu, x, n_terms=24):
    """Truncated continued fraction for I_{nu+1}(x) / I_nu(x) = x / (2(nu+1) + x^2 / (2(nu+2) + ...)).
    Used when evaluating the Bessel functions separately risks underflow.
    """
    denom = 2.0 * (nu + n_terms)
    for k in range(n_terms - 1, 0, -1):
        denom = 2.0 * (nu + k) + (x * x) / denom
    return x / denom


def D_bessel_vec(l, m_f, r):
    """Evaluate f_a'(r)/f_a(r) for f_a(r) = m_a*r*i_l(m_a*r) = sqrt(pi*m_a*r/2)*I_{l+1/2}(m_a*r)."""
    x = m_f * r
    nu = l + 0.5
    out = np.empty_like(m_f, dtype=float)
    small = x < 1e-4
    if np.any(small):
        ms = m_f[small]
        out[small] = (l + 1.0) / r + (ms**2 * r) / (2.0 * l + 3.0) - (ms**4 * r**3) / ((2.0 * l + 3.0)**2 * (2.0 * l + 5.0))
    if np.any(~small):
        idx = np.where(~small)[0]
        for a in idx:
            xa = float(x[a])
            if xa < 0.75 * (nu + 1.0):
                ratio = _bessel_i_ratio_cf(nu, xa, n_terms=24)
            else:
                iv0 = ive(nu, xa)
                ratio = ive(nu + 1.0, xa) / iv0 if iv0 > 1e-200 else _bessel_i_ratio_cf(nu, xa, n_terms=48)
            out[a] = m_f[a] * ((l + 1.0) / xa + ratio)
    return out


def free_green_matrix(l, m_f, r1, r2):
    """Exact free 3D radial Green's function matrix diag(g_{l,a}(r1, r2)) solving
       (-d^2/dr^2 + l(l+1)/r^2 + m_a^2) g_{l,a}(r, r') = delta(r - r').
       g_{l,a}(r, r') = sqrt(r*r') * I_{l+1/2}(m_a*r_<) * K_{l+1/2}(m_a*r_>)
                      = sqrt(r*r') * ive(nu, m_a*r_<) * kve(nu, m_a*r_>) * exp(-m_a*(r_> - r_<)).
       Used for low partial waves. Extreme orders and arguments can need higher precision.
    """
    nu = l + 0.5
    r_lo = np.minimum(r1, r2)
    r_hi = np.maximum(r1, r2)
    dr = r_hi - r_lo
    pref = np.sqrt(r_lo * r_hi)
    # Broadcast over m_f: shape (..., nf)
    out = np.empty(r_lo.shape + (len(m_f),), dtype=float)
    for a, m in enumerate(m_f):
        x_lo = m * r_lo
        x_hi = m * r_hi
        # Handle x_lo == 0 safely (pref already vanishes at r_lo=0, and I_nu*K_nu -> 1/(2*nu))
        val = np.zeros_like(r_lo, dtype=float)
        nz = (r_lo > 0) & (r_hi > 0)
        if np.any(nz):
            # When x_lo is tiny and x_hi is huge, ive(nu, x_lo) * kve(nu, x_hi) could under/overflow?
            # Actually ive(nu, x) <= 1 and kve(nu, x) decays as 1/sqrt(x) except near x=0!
            # Near x_lo -> 0: I_nu(x_lo)*K_nu(x_hi) ~ (x_lo/x_hi)^nu / (2*nu), safe for moderate nu;
            # compute in log-space when x_hi / x_lo is extreme or nu large!
            xl = x_lo[nz]
            xh = x_hi[nz]
            # ive * kve is safe unless xh tiny -> handle xh < 1e-100 separately (never occurs for GL nodes)
            iv = ive(nu, xl)
            kv = kve(nu, xh)
            prod = iv * kv * np.exp(-m * dr[nz])
            # For very large nu where iv=0 and kv=inf -> 0*inf = nan! Guard:
            bad = ~np.isfinite(prod)
            if np.any(bad):
                # Use exact log asymptotic for small xl:
                # I_nu(xl) ~ (xl/2)^nu / Gamma(nu+1), K_nu(xh) ~ 0.5*Gamma(nu)*(2/xh)^nu for xh small,
                # or in general use ratio via mpmath only if triggered.
                idx_bad = np.where(bad)[0]
                for ib in idx_bad:
                    prod[ib] = float(mp.besseli(nu, float(xl[ib])) * mp.besselk(nu, float(xh[ib])))
            val[nz] = pref[nz] * prod
        out[..., a] = val
    return out


# ---------------------------------------------------------------------------
# 3. Method 1: Coupled-channel Matrix Gel'fand-Yaglom ODE (float64)
# ---------------------------------------------------------------------------
def matrix_gy_l(l, bounce, pot, rmax=None, rtol=1e-10, atol=1e-12, eps_shift=0.0,
                track_zeros=False, n_sample=2000):
    """Integrate the column-scaled matrix GY ODE.
         T' = V,   V' = (dW + eps*I) T + [W_f_diag, T] - 2 V D(r),
         T(0) = I_N, V(0) = 0,
       in the W_f eigenbasis. Returns R_l = det T(rmax) and optional sign-change count.
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    U_f = bounce["U_f"]
    m_f = bounce["m_f"]
    lam_f = m_f**2
    sol_b = bounce["sol"]
    W_f_diag = np.diag(lam_f)
    I_N = np.eye(nf)

    def dW_rot(r):
        phi = sol_b.sol(r)[:nf]
        W = pot.hess(phi)
        Wr = U_f.T @ W @ U_f
        return Wr - W_f_diag

    def rhs(r, y):
        T = y[:nf * nf].reshape(nf, nf)
        V = y[nf * nf:].reshape(nf, nf)
        dW = dW_rot(r)
        if eps_shift != 0.0:
            dW = dW + eps_shift * I_N
        if r < 1e-10:
            dV = (dW @ T) / (2.0 * l + 3.0)
        else:
            D = D_bessel_vec(l, m_f, r)
            comm = (lam_f[:, None] - lam_f[None, :]) * T
            dV = dW @ T + comm - 2.0 * V * D[None, :]
        return np.concatenate([V.ravel(), dV.ravel()])

    y0 = np.concatenate([I_N.ravel(), np.zeros(nf * nf)])
    if track_zeros:
        t_eval = np.linspace(0.0, rmax, n_sample)
        sol = solve_ivp(rhs, (0.0, rmax), y0, method="DOP853", t_eval=t_eval, rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        dets = np.array([det(sol.y[:nf * nf, k].reshape(nf, nf)) for k in range(sol.y.shape[1])])
        # Count sign changes away from exact r=0
        signs = np.sign(dets[1:])
        nz_s = signs[signs != 0]
        n_zeros = int(np.sum(nz_s[:-1] * nz_s[1:] < 0))
        T_end = sol.y[:nf * nf, -1].reshape(nf, nf)
        V_end = sol.y[nf * nf:, -1].reshape(nf, nf)
        return float(dets[-1]), T_end, V_end, n_zeros, (sol.t, dets)
    else:
        sol = solve_ivp(rhs, (0.0, rmax), y0, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            raise RuntimeError(sol.message)
        T_end = sol.y[:nf * nf, -1].reshape(nf, nf)
        V_end = sol.y[nf * nf:, -1].reshape(nf, nf)
        return float(det(T_end)), T_end, V_end



def bessel_derivative_band(lo, hi, masses, r):
    """Log derivatives for consecutive orders via the downward Bessel recurrence.

    If p_l = I_{l+3/2}(x) / I_{l+1/2}(x), then
    p_{l-1} = x / (2*l+1 + x*p_l). Start from the largest order.
    """
    d = np.empty((hi - lo + 1, len(masses)))
    inv_r = 1.0 / r
    for a, mass in enumerate(masses):
        m = float(mass)
        x = m * r
        nu = hi + 0.5
        if x < 0.75 * (nu + 1.0):
            p = _bessel_i_ratio_cf(nu, x)
        else:
            p = ive(nu + 1, x) / ive(nu, x)
        for ell in range(hi, lo - 1, -1):
            d[ell - lo, a] = (ell + 1) * inv_r + m * p
            p = x / (2 * ell + 1 + x * p)
    return d


def matrix_gy_band(lo, hi, masses, delta_w, rmax, rtol, atol):
    """Integrate a band of uncoupled-in-ell GY systems in one DOP853 call.

    This shares profile evaluations and the adaptive time steps. Field
    mixing is retained inside each wave. Returns T_l(R) in ascending l.
    No spectral shift or zero-mode extraction is done here.
    """
    n = len(masses)
    count = hi - lo + 1
    y0 = np.zeros((2, count, n, n))
    y0[0] = np.eye(n)
    lam = masses**2
    comm = lam[:, None] - lam[None, :]
    denom = (2.0 * np.arange(lo, hi + 1) + 3.0)[:, None, None]

    def rhs(r, y):
        T, V = y.reshape(y0.shape)
        dW = delta_w(r)
        dV = dW @ T
        if r < 1e-10:
            dV /= denom
        else:
            D = bessel_derivative_band(lo, hi, masses, r)
            dV += comm * T - 2.0 * V * D[:, None, :]
        return np.concatenate((V.ravel(), dV.ravel()))

    sol = solve_ivp(rhs, (0.0, rmax), y0.ravel(), method="DOP853",
                    rtol=rtol, atol=atol, t_eval=[rmax])
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1].reshape(y0.shape)[0].copy()


def gy_partial_waves(bounce, pot, lo, hi, rmax, rtol, atol):
    """Return determinant ratios keyed by ell, sharing work in small bands."""
    nf = bounce["nf"]
    U = bounce["U_f"]
    masses = bounce["m_f"]
    W0 = np.diag(masses**2)
    profile = bounce["sol"].sol

    def delta_w(r):
        return U.T @ pot.hess(profile(r)[:nf]) @ U - W0

    ratios = {}
    while lo <= hi:
        # Limit the difference in stiffness within each adaptive solve.
        end = min(hi, max(8, 2 * lo - 1))
        T = matrix_gy_band(lo, end, masses, delta_w, rmax, rtol, atol)
        ratios.update({lo + i: float(det(mat)) for i, mat in enumerate(T)})
        lo = end + 1
    return ratios


def matrix_gy_l1_zeromode_exact(bounce, pot, rmax=None, rtol=1e-11, atol=1e-13, also_wint=True):
    """Differentiated-column evaluation of the l=1 zero-mode prescription.
    See Ekstedt (arXiv:2104.11804, Sec. 5.2 and Appendix D).

    In the W_f eigenbasis, let Y_hat(r) solve (-d^2/dr^2 + 2/r^2 + W) Y_hat = 0 with
    Y_hat(r) ~ diag(m_a^2) (r^2 / 3) as r -> 0, and F_1(r) = diag(m_a r i_1(m_a r)).
    Then u_0(r) = r * U_f^T phi_b'(r) = Y_hat(r) c with c = diag(m_a^{-2}) * U_f^T grad V(phi_b(0)).
    Set v_1 = c / ||c||, alpha = 1 / ||c||, and complete to Q = [v_1, ..., v_N] in O(N).

    Exact perturbed solution Z_1(r) for the first column satisfies:
      (-d^2/dr^2 + 2/r^2 + W) z_1 = -alpha * u_0(r),   z_1(r) = O(r^4) as r -> 0.
    Scaling s_a(r) = z_{1,a}(r) / f_a(r) and A_{ab}(r) = Y_hat_{ab}(r) / f_a(r) = T_{ab}(r) f_b(r)/f_a(r):
      R_1' = det(Q) * det([gamma, M_perp]),
    where gamma = s(inf) and M_perp = (A(inf) Q)[:, 1:]. These limits are
    approximated at rmax. The numerical tests concern moderate mass ratios.
    Strong mass splitting can spoil the separate column limits or conditioning.

    Use the Wronskian integral as a check at m_max < 1.99 m_min.
      w_a = m_a beta_a = -int_0^inf f_a(r) (Delta W(r) u_0(r))_a dr,
      det'_w = (||u_0||^2 / (||c|| * ||w||^2)) * det(Q) * det([w, M_perp]),
    and checks the Wronskian identity w . gamma == alpha * ||u_0||^2 and w^T M_perp == 0!
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    U_f = bounce["U_f"]
    m_f = bounce["m_f"]
    lam_f = m_f**2
    sol_b = bounce["sol"]
    W_f_diag = np.diag(lam_f)

    # 1. Compute c, alpha and the orthogonal basis Q.
    g0_rot = U_f.T @ bounce["grad_phi0"]
    c = g0_rot / lam_f
    c_norm = float(np.linalg.norm(c))
    alpha = 1.0 / c_norm
    v1 = c / c_norm
    if nf == 1:
        Q = np.array([[1.0 if v1[0] >= 0 else -1.0]])
    else:
        A0 = np.eye(nf)
        A0[:, 0] = v1
        Q, _ = np.linalg.qr(A0)
        if np.dot(Q[:, 0], v1) < 0:
            Q[:, 0] = -Q[:, 0]
        if det(Q) < 0:
            Q[:, -1] = -Q[:, -1]

    # 2. Integrate T_1, then the differentiated column on [0, rmax].
    R1_raw, T_end, _ = matrix_gy_l(1, bounce, pot, rmax=rmax, rtol=rtol, atol=atol)

    def rhs_z(r, y):
        s = y[:nf]
        v = y[nf:]
        phi = sol_b.sol(r)[:nf]
        dW = U_f.T @ pot.hess(phi) @ U_f - W_f_diag
        if r < 1e-10:
            u0_over_f = c  # exact r->0 limit of r*U_f^T phi' / (m^2 r^2 / 3)
            dv = (dW @ s + alpha * u0_over_f) / 5.0
        else:
            D = D_bessel_vec(1, m_f, r)
            pref = np.sqrt(m_f * r * np.pi / 2.0) * ive(1.5, m_f * r)
            log_f = np.log(pref) + m_f * r
            ratio_f = np.exp(log_f[None, :] - log_f[:, None])
            u0 = r * (U_f.T @ sol_b.sol(r)[nf:])
            rhs_src = alpha * u0 / np.exp(log_f)
            dv = (dW * ratio_f) @ s + rhs_src - 2.0 * D * v
        return np.concatenate([v, dv])

    sol_z = solve_ivp(rhs_z, (0.0, rmax), np.zeros(2 * nf), method="DOP853", rtol=rtol, atol=atol)
    if not sol_z.success:
        raise RuntimeError(sol_z.message)
    gamma = sol_z.y[:nf, -1]

    # Form row-scaled matrix A_{ab} = T_{ab} * (f_b / f_a) at rmax
    pref_end = np.sqrt(m_f * rmax * np.pi / 2.0) * ive(1.5, m_f * rmax)
    log_f_end = np.log(pref_end) + m_f * rmax
    A_mat = T_end * np.exp(log_f_end[None, :] - log_f_end[:, None])
    M_perp = (A_mat @ Q)[:, 1:]
    mat_z = np.column_stack([gamma, M_perp]) if nf > 1 else gamma.reshape(1, 1)
    det_prime = float(det(Q) * det(mat_z))

    # 3. Compute ||u_0||^2 and optionally check the Wronskian identities.
    r_g, w_g = gl_panel_nodes(0.0, rmax, n_panels=24, order=24)
    phi_g = sol_b.sol(r_g)[:nf].T
    dphi_g = sol_b.sol(r_g)[nf:].T
    u0_g = r_g[:, None] * (dphi_g @ U_f)
    u0_norm2 = float(np.sum(w_g * np.sum(u0_g**2, axis=1)))

    det_prime_wint = np.nan
    ortho_err = np.nan
    wronsk_err = np.nan
    w_vec = None
    if also_wint and float(np.max(m_f)) < 1.99 * float(np.min(m_f)):
        W_g = pot.hess(phi_g)
        dW_g = np.einsum("ai,...ab,bj->...ij", U_f, W_g, U_f) - W_f_diag[None, :, :]
        dWu0 = np.einsum("qab,qb->qa", dW_g, u0_g)
        w_vec = np.zeros(nf)
        for a in range(nf):
            log_fa = np.log(np.sqrt(np.pi * m_f[a] * r_g / 2.0) * ive(1.5, m_f[a] * r_g)) + m_f[a] * r_g
            # Guard tiny r_g=0? GL nodes strictly positive.
            w_vec[a] = -float(np.sum(w_g * np.exp(log_fa) * dWu0[:, a]))
        w_norm2 = float(np.dot(w_vec, w_vec))
        mat_w = np.column_stack([w_vec, M_perp]) if nf > 1 else w_vec.reshape(1, 1)
        det_prime_wint = (u0_norm2 / (c_norm * w_norm2)) * float(det(Q) * det(mat_w))
        wronsk_err = float(abs(np.dot(w_vec, gamma) - alpha * u0_norm2) / max(abs(alpha * u0_norm2), 1e-30))
        if nf > 1:
            ortho_err = float(np.linalg.norm(w_vec @ M_perp) / (np.linalg.norm(w_vec) * max(np.linalg.norm(M_perp), 1e-30)))
        else:
            ortho_err = 0.0

    return {
        "R1_prime": det_prime,
        "R1_prime_wint": det_prime_wint,
        "R1_raw": R1_raw,
        "ortho_err": ortho_err,
        "wronsk_err": wronsk_err,
        "u0_norm2": u0_norm2,
        "c_norm": c_norm,
        "gamma": gamma,
        "w_vec": w_vec,
    }


def matrix_gy_l_mpmath(l, bounce, pot, rmax=None, dps=60, n_steps=400, eps_shift=0.0):
    """RK4 check of the same GY system using mpmath for the evolution.
    The supplied bounce and potential evaluation still use float64.
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    U_f = bounce["U_f"]
    m_f_np = bounce["m_f"]
    sol_b = bounce["sol"]
    W_f_diag = np.diag(m_f_np**2)

    with mp.workdps(dps):
        m_f = [mp.mpf(str(float(x))) for x in m_f_np]
        lam_f = [x * x for x in m_f]
        nu = mp.mpf(l) + mp.mpf("0.5")
        eps_m = mp.mpf(str(float(eps_shift)))
        I_N = mp.eye(nf)

        def D_mp(r):
            out = []
            for a in range(nf):
                x = m_f[a] * r
                if x < mp.mpf("1e-6"):
                    out.append((l + 1) / r + lam_f[a] * r / (2 * l + 3))
                else:
                    out.append(m_f[a] * ((l + 1) / x + mp.besseli(nu + 1, x) / mp.besseli(nu, x)))
            return out

        def dW_mp(r):
            rf = float(r)
            phi = sol_b.sol(rf)[:nf]
            Wr = U_f.T @ pot.hess(phi) @ U_f - W_f_diag
            M = mp.matrix(nf, nf)
            for i in range(nf):
                for j in range(nf):
                    M[i, j] = mp.mpf(float(Wr[i, j])) + (eps_m if i == j else 0)
            return M

        def rhs(r, T, V):
            dW = dW_mp(r)
            if r < mp.mpf("1e-12"):
                dV = (dW * T) / (2 * l + 3)
            else:
                D = D_mp(r)
                dV = dW * T
                for i in range(nf):
                    for j in range(nf):
                        dV[i, j] += (lam_f[i] - lam_f[j]) * T[i, j] - 2 * V[i, j] * D[j]
            return V, dV

        h = mp.mpf(str(float(rmax))) / n_steps
        T = mp.eye(nf)
        V = mp.zeros(nf, nf)
        for k in range(n_steps):
            r = k * h
            k1T, k1V = rhs(r, T, V)
            k2T, k2V = rhs(r + h / 2, T + h / 2 * k1T, V + h / 2 * k1V)
            k3T, k3V = rhs(r + h / 2, T + h / 2 * k2T, V + h / 2 * k2V)
            k4T, k4V = rhs(r + h, T + h * k3T, V + h * k3V)
            T = T + (h / 6) * (k1T + 2 * k2T + 2 * k3T + k4T)
            V = V + (h / 6) * (k1V + 2 * k2V + 2 * k3V + k4V)
        return float(mp.det(T))


# ---------------------------------------------------------------------------
# 4. Method 2: Coupled-channel Fredholm / Birman-Schwinger determinant
# ---------------------------------------------------------------------------
def fredholm_det_l(l, bounce, pot, rmax=None, n_panels=14, order=12, remove_zero_mode=False):
    """Compute det(I + G_{l,f} Delta W) via composite Gauss-Legendre Nystrom discretization.

    The diagonal Green kernels decay in |r-r'| without unequal-mass growth.
    If remove_zero_mode=True (for l=1), uses the exact analytic perturbation formula:
      det'(I + K_1) = lim_{eps->0} (1/eps) det(I + K_1 + eps G_{1,f})
                    = (||u_0||^2 / (-<u_0, Delta W u_0>)) * prod_{j != 0} lambda_j.
    Index 0 denotes the eigenvalue closest to zero. Without zero-mode removal
    the second return value is the negative count, or -1 if counting was skipped.
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    U_f = bounce["U_f"]
    m_f = bounce["m_f"]
    W_f_diag = np.diag(m_f**2)
    r_g, w_g = gl_panel_nodes(0.0, rmax, n_panels=n_panels, order=order)
    M = len(r_g)
    phi_g = bounce["sol"].sol(r_g)[:nf].T
    W_g = pot.hess(phi_g)
    dW_g = np.einsum("ai,...ab,bj->...ij", U_f, W_g, U_f) - W_f_diag[None, :, :]

    # Free Green's function G[p, q, a] for all pairs (r_p, r_q)
    G_all = free_green_matrix(l, m_f, r_g[:, None], r_g[None, :])  # (M, M, nf)
    # Build K_{(p,a),(q,b)} = G[p,q,a] * dW[q,a,b] * w_g[q]
    # Note: reshape directly into (M*nf, M*nf)
    K = G_all[:, :, :, None] * (dW_g * w_g[:, None, None])[None, :, :, :]  # (M, M, nf, nf)
    K = K.transpose(0, 2, 1, 3).reshape(M * nf, M * nf)
    A = np.eye(M * nf) + K

    if not remove_zero_mode:
        lu, piv = lu_factor(A)
        sgn = np.prod(np.where(piv != np.arange(len(piv)), -1.0, 1.0))
        d = np.diag(lu)
        sgn *= np.prod(np.sign(d))
        logabs = float(np.sum(np.log(np.abs(d))))
        return float(sgn * np.exp(logabs)), int(np.sum(np.linalg.eigvals(A).real < 0)) if M * nf <= 600 else -1
    else:
        evals = np.linalg.eigvals(A)
        # Identify the simple zero eigenvalue closest to 0
        idx0 = int(np.argmin(np.abs(evals)))
        lam0 = evals[idx0]
        others = np.delete(evals, idx0)
        prod_others = float(np.real(np.exp(np.sum(np.log(others + 0j)))))
        # Quadrature for ||u_0||^2 and -<u_0, dW u_0>
        dphi_g = bounce["sol"].sol(r_g)[nf:].T
        u0_g = r_g[:, None] * (dphi_g @ U_f)  # (M, nf)
        u0_norm2 = float(np.sum(w_g * np.sum(u0_g**2, axis=1)))
        u_dW_u = float(np.sum(w_g * np.einsum("qi,qij,qj->q", u0_g, dW_g, u0_g)))
        lam0_prime = u0_norm2 / (-u_dW_u)
        return prod_others * lam0_prime, float(np.abs(lam0))


# ---------------------------------------------------------------------------
# 5. Method 3: Finite-ball symmetric block-tridiagonal FD LDL^T determinant
# ---------------------------------------------------------------------------
def finite_ball_fd_det_l(l, bounce, pot, nr=400, rmax=None, eps_shift=0.0):
    """Symmetric 2nd-order finite-difference determinant ratio for -d^2/dr^2 + l(l+1)/r^2 + W(r)
    with Dirichlet BC at r=0 and r=rmax: r_j = j*h, j=1..nr.
    Returns (ratio, n_neg_bounce, n_neg_false).
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    h = rmax / (nr + 1)
    r = np.arange(1, nr + 1) * h
    W_f = bounce["W_f"]
    phi = bounce["sol"].sol(r)[:nf].T
    W = pot.hess(phi)
    cent = l * (l + 1.0) / r**2

    # Block tridiagonal matrix: diagonal block D_j = (2/h^2 + cent_j) I + W_j, off-diag -1/h^2 I
    # Use block LDL^T (exact Cholesky-like recursion without forming huge dense matrix!)
    inv_h2 = 1.0 / (h * h)
    I_N = np.eye(nf)

    def block_logdet_inertia(W_arr, shift=0.0):
        # Schur complement recursion for symmetric block tridiagonal matrix:
        # S_1 = D_1,  S_j = D_j - (1/h^4) S_{j-1}^{-1}
        logabs = 0.0
        n_neg = 0
        S_prev = None
        for j in range(nr):
            Dj = (2.0 * inv_h2 + cent[j] + shift) * I_N + W_arr[j]
            if j == 0:
                Sj = Dj
            else:
                Sj = Dj - (inv_h2 * inv_h2) * solve(S_prev, I_N, assume_a="sym")
            ev = eigh(Sj, eigvals_only=True)
            n_neg += int(np.sum(ev < 0))
            logabs += float(np.sum(np.log(np.abs(ev))))
            S_prev = Sj
        return logabs, n_neg

    Wf_arr = np.broadcast_to(W_f, (nr, nf, nf))
    la_b, neg_b = block_logdet_inertia(W, shift=eps_shift)
    la_f, neg_f = block_logdet_inertia(Wf_arr, shift=0.0)
    sgn = (-1.0) ** (neg_b - neg_f)
    return float(sgn * np.exp(la_b - la_f)), neg_b, neg_f


def lowest_eigs_fd(l, bounce, pot, nr=250, rmax=None, k=4):
    """Return lowest k eigenvalues of O_l on [0, rmax] via dense symmetric FD (for lambda_- check)."""
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    h = rmax / (nr + 1)
    r = np.arange(1, nr + 1) * h
    cent = l * (l + 1.0) / r**2
    inv_h2 = 1.0 / (h * h)
    dim = nr * nf
    H = np.zeros((dim, dim))
    phi = bounce["sol"].sol(r)[:nf].T
    W = pot.hess(phi)
    for j in range(nr):
        H[j * nf:(j + 1) * nf, j * nf:(j + 1) * nf] = (2.0 * inv_h2 + cent[j]) * np.eye(nf) + W[j]
        if j < nr - 1:
            H[j * nf:(j + 1) * nf, (j + 1) * nf:(j + 2) * nf] = -inv_h2 * np.eye(nf)
            H[(j + 1) * nf:(j + 2) * nf, j * nf:(j + 1) * nf] = -inv_h2 * np.eye(nf)
    ev = eigh(H, eigvals_only=True)
    return ev[:k]


# ---------------------------------------------------------------------------
# 6. Full d=3 renormalized determinant sum
# ---------------------------------------------------------------------------
def compute_full_det_3d(bounce, pot, lmax=60, rmax=None, rtol=1e-10, atol=1e-12,
                        use_wkb2=True, use_fredholm_low_l=False, fred_panels=16, fred_order=12,
                        group_waves=True):
    """Compute the renormalized d=3 log absolute ratio and its inverse square root.
    Set group_waves=False to integrate all regular waves individually.
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    I1, I2, comm_max, u0_norm2 = compute_moments(bounce, pot, rmax=rmax)

    # l = 0 (with zero-crossing count)
    R0_gy, _, _, n_zeros_0, _ = matrix_gy_l(0, bounce, pot, rmax=rmax, rtol=rtol, atol=atol, track_zeros=True)
    if use_fredholm_low_l:
        R0_use, _ = fredholm_det_l(0, bounce, pot, rmax=rmax, n_panels=fred_panels, order=fred_order)
    else:
        R0_use = R0_gy

    # l = 1 (differentiated-column zero-mode removal)
    zm = matrix_gy_l1_zeromode_exact(bounce, pot, rmax=rmax, rtol=min(rtol, 1e-11), atol=min(atol, 1e-13))
    if use_fredholm_low_l:
        R1p_use, lam0_f = fredholm_det_l(1, bounce, pot, rmax=rmax, n_panels=fred_panels, order=fred_order,
                                         remove_zero_mode=True)
    else:
        R1p_use = zm["R1_prime"]
        lam0_f = np.nan

    # l >= 2 partial-wave sum. Grouping shares adaptive steps only.
    start = 9 if use_fredholm_low_l else 2
    grouped = gy_partial_waves(bounce, pot, start, lmax, rmax, rtol, atol) if group_waves else {}
    terms = []
    sum_sub = 0.0
    for l in range(2, lmax + 1):
        if use_fredholm_low_l and l <= 8:
            Rl, _ = fredholm_det_l(l, bounce, pot, rmax=rmax, n_panels=fred_panels, order=fred_order)
        elif group_waves:
            Rl = grouped[l]
        else:
            Rl, _, _ = matrix_gy_l(l, bounce, pot, rmax=rmax, rtol=rtol, atol=atol)
        nu = l + 0.5
        if not np.isfinite(Rl) or Rl <= 0:
            raise ArithmeticError(f"Unexpected determinant ratio for l={l}: {Rl}")
        logR = float(np.log(Rl))
        wkb1 = I1 / (2.0 * nu)
        wkb2 = -I2 / (8.0 * nu**3) if use_wkb2 else 0.0
        rem = (2 * l + 1) * (logR - wkb1 - wkb2)
        sum_sub += rem
        terms.append({"l": l, "Rl": Rl, "logR": logR, "wkb1": wkb1, "wkb2": wkb2, "rem": rem})

    # Exact total:
    # sum_{l=0}^inf (2l+1)[ln R_l - I1/(2*nu)]
    # = ln|R0| + 3*ln|R1'| - 2*I1 - (I2/4)*zeta(2, 5/2) + sum_{l>=2} (2l+1)[ln R_l - I1/(2*nu) + I2/(8*nu^3)]
    wkb2_analytic = -0.25 * I2 * ZETA2_5_2 if use_wkb2 else 0.0
    ln_det_abs = float(np.log(abs(R0_use)) + 3.0 * np.log(abs(R1p_use)) - 2.0 * I1 + wkb2_analytic + sum_sub)
    D_factor = float(np.exp(-0.5 * ln_det_abs))
    return {
        "R0": R0_use,
        "R0_gy": R0_gy,
        "n_zeros_l0": n_zeros_0,
        "R1_prime": R1p_use,
        "R1_prime_gy": zm["R1_prime"],
        "R1_prime_wint": zm["R1_prime_wint"],
        "R1_prime_ortho_err": zm["ortho_err"],
        "R1_prime_wronsk_err": zm["wronsk_err"],
        "R1_raw_gy": zm["R1_raw"],
        "lam0_fredholm": lam0_f,
        "I1": I1,
        "I2": I2,
        "comm_max": comm_max,
        "u0_norm2": u0_norm2,
        "u0_norm2_derrick": bounce["u0_norm2"],
        "sum_sub": sum_sub,
        "wkb2_analytic": wkb2_analytic,
        "ln_det_abs": ln_det_abs,
        "D_factor": D_factor,
        "tail_last": terms[-1]["rem"] if terms else 0.0,
        "terms": terms,
    }


def compute_naive_adiabatic_approx(bounce, pot, lmax=60, rmax=None, rtol=1e-10, atol=1e-12):
    """For comparison ONLY: pointwise-diagonalized W(r) -> product of N uncoupled scalar GY determinants
    using the sorted eigenvalues lambda_a(r) of W(r) (ignoring eigenvector rotation / non-commutativity!).
    The diagnostic reports the raw l=1 ratios, since the diagonal replacement
    need not retain the translational zero mode.
    """
    rmax = bounce["rmax"] if rmax is None else rmax
    nf = bounce["nf"]
    sol_b = bounce["sol"]
    W_f = bounce["W_f"]
    evals_f = np.sort(eigh(W_f, eigvals_only=True))
    m_f = np.sqrt(evals_f)

    def dW_diag(r):
        ev = np.sort(eigh(pot.hess(sol_b.sol(r)[:nf]), eigvals_only=True))
        return ev - evals_f

    def gy_scalar(l, a):
        m = m_f[a]
        def rhs(r, y):
            T, V = y
            dw = dW_diag(r)[a]
            if r < 1e-10:
                return [V, dw * T / (2.0 * l + 3.0)]
            return [V, dw * T - 2.0 * D_bessel_vec(l, np.array([m]), r)[0] * V]
        sol = solve_ivp(rhs, (0.0, rmax), [1.0, 0.0], method="DOP853", rtol=rtol, atol=atol)
        return float(sol.y[0, -1])

    # The two moments are invariant under diagonalization.
    I1, I2, _, _ = compute_moments(bounce, pot, rmax=rmax)
    R0 = float(np.prod([gy_scalar(0, a) for a in range(nf)]))
    # The legacy R1_eigs key stores channel ratios, not eigenvalues of O_1.
    R1_eigs = [gy_scalar(1, a) for a in range(nf)]
    sum_sub = 0.0
    diagonal = lambda r: np.diag(dW_diag(r))
    high = matrix_gy_band(2, lmax, m_f, diagonal, rmax, rtol, atol)
    for l in range(2, lmax + 1):
        Rl = float(np.prod(np.diag(high[l - 2])))
        nu = l + 0.5
        sum_sub += (2 * l + 1) * (np.log(Rl) - I1 / (2.0 * nu) + I2 / (8.0 * nu**3))
    ln_l_ge_2 = sum_sub - 0.25 * I2 * ZETA2_5_2
    return {"R0_adiab": R0, "R1_eigs_adiab": R1_eigs, "ln_l_ge_2_adiab": ln_l_ge_2}
