"""
Independent self-consistent GW / Nambu-Gor'kov-Eliashberg solver
for the isotropic three-mode polar SrTiO3 model (arXiv:2607.18757).

All internal quantities are in Hartree atomic units (hbar = m_e = e = 1).
"""
import os
import sys
import pickle
import numpy as np
from scipy.linalg import solve

# Ensure local sparse_ir is importable
_LOCAL_SP = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    ".local", "lib",
    f"python{sys.version_info.major}.{sys.version_info.minor}",
    "site-packages",
)
if os.path.isdir(_LOCAL_SP) and _LOCAL_SP not in sys.path:
    sys.path.insert(0, _LOCAL_SP)

try:
    import sparse_ir
except ImportError:
    sparse_ir = None

# CODATA 2018 atomic-unit conversions
EH_EV = 27.211386245988
EH_MEV = EH_EV * 1e3
EH_K = 3.1577502480407e5
A0_CM = 5.29177210903e-9
A0_NM = A0_CM * 1e7

# Problem specification parameters (PC-006871 / arXiv:2607.18757)
MSTAR = 2.1
EPS_INF = 6.16
W_TO_MEV = np.array([1.24, 22.39, 73.24])
W_LO_MEV = np.array([21.80, 55.72, 102.14])
W_TO = W_TO_MEV / EH_MEV
W_LO = W_LO_MEV / EH_MEV
EPS_0 = EPS_INF * float(np.prod((W_LO / W_TO) ** 2))


def compute_partial_fractions(w_to=W_TO, w_lo=W_LO):
    """Return C_j such that F3(nu) = 1 - sum_j C_j w_LO_j^2 / (nu^2 + w_LO_j^2)."""
    C = np.zeros(len(w_lo))
    for j in range(len(w_lo)):
        num = np.prod(w_to**2 - w_lo[j]**2)
        den = np.prod([w_lo[k]**2 - w_lo[j]**2 for k in range(len(w_lo)) if k != j])
        C[j] = -num / (den * w_lo[j]**2)
    return C


C_POLE = compute_partial_fractions()


def f3_nu(nu, w_to=W_TO, w_lo=W_LO):
    """Three-mode lattice dielectric factor F3(nu) on imaginary axis."""
    nu = np.asarray(nu, dtype=np.float64)
    out = np.ones_like(nu)
    for wt, wl in zip(w_to, w_lo):
        out = out * (nu**2 + wt**2) / (nu**2 + wl**2)
    return out


def delta_f3_nu(nu, w_to=W_TO, w_lo=W_LO):
    """F3(nu) - 1 computed stably via partial fractions."""
    nu = np.asarray(nu, dtype=np.float64)
    C = compute_partial_fractions(w_to, w_lo)
    out = np.zeros_like(nu)
    for cj, wl in zip(C, w_lo):
        out -= cj * wl**2 / (nu**2 + wl**2)
    return out


def delta_f3_tau(tau, beta, w_to=W_TO, w_lo=W_LO):
    """Fourier transform of F3(nu)-1 to imaginary time tau in [0, beta]."""
    tau = np.asarray(tau, dtype=np.float64)
    C = compute_partial_fractions(w_to, w_lo)
    out = np.zeros_like(tau)
    for cj, wl in zip(C, w_lo):
        bw = beta * wl
        # Overflow-free cosh(wl*(beta/2 - tau)) / sinh(beta*wl/2)
        # = (exp(-wl*tau) + exp(-wl*(beta-tau))) / (1 - exp(-beta*wl))
        num = np.exp(-wl * tau) + np.exp(-wl * (beta - tau))
        den = -np.expm1(-bw)
        out -= cj * (wl / 2.0) * (num / den)
    return out


def fermi_tau_ref(xi, tau, beta):
    """Overflow-free bare Green's function G0(xi, tau) for tau in (0, beta)."""
    # xi: (Nk,), tau: (Nt,) -> (Nt, Nk)
    xi = np.asarray(xi, dtype=np.float64)[None, :]
    tau = np.asarray(tau, dtype=np.float64)[:, None]
    out = np.empty((tau.shape[0], xi.shape[1]), dtype=np.float64)
    pos = xi >= 0.0
    if np.any(pos):
        xp = np.where(pos, xi, 0.0)
        gp = -np.exp(-xp * tau) / (1.0 + np.exp(-beta * xp))
        out = np.where(pos, gp, 0.0)
    if np.any(~pos):
        xn = np.where(~pos, xi, 0.0)
        gn = -np.exp(xn * (beta - tau)) / (1.0 + np.exp(beta * xn))
        out = np.where(~pos, gn, out)
    return out


def fermi_dist(xi, beta):
    """Overflow-free Fermi-Dirac distribution."""
    x = np.clip(beta * xi, -700.0, 700.0)
    return np.where(x > 0, np.exp(-x) / (1.0 + np.exp(-x)), 1.0 / (1.0 + np.exp(x)))


_SVE_CACHE = {}


def get_ir_basis(beta, lam=1e9, eps=1e-12, cache_dir=None):
    """Load or build cached SVE-based sparse-IR basis sets scaled to beta."""
    if sparse_ir is None:
        raise ImportError(
            "sparse_ir is required for sparse-IR basis routines (install via `pip install sparse-ir`). "
            "The pole-subtracted direct-Lorentzian solvers do not require sparse_ir."
        )
    key = (float(lam), float(eps))
    if key in _SVE_CACHE:
        sve = _SVE_CACHE[key]
    else:
        kernel = sparse_ir.LogisticKernel(lam)
        sve = sparse_ir.compute_sve(kernel, eps=eps)
        _SVE_CACHE[key] = sve
    wmax = lam / beta
    bF = sparse_ir.FiniteTempBasis("F", beta, wmax, eps=eps, sve_result=sve)
    bB = sparse_ir.FiniteTempBasis("B", beta, wmax, eps=eps, sve_result=sve)
    return IRGrid(beta, lam, eps, bF, bB)


def build_mats_sum_weights(wF, beta):
    """
    Build a well-conditioned (O(1) norm) linear weight vector W_mats of length
    len(wF) such that for any smooth real-even fermionic Matsubara function f(iw_m)
    decaying as O(1/w^2):
        (1/beta) sum_{all m} f(iw_m) = (2/beta) sum_{m>=0} f(iw_m) ~= W_mats @ f(wF).
    Combines exact summation over low Matsubara indices (m < M_ex), exact
    high-order integration in log(w) above w_cut = 2*M_ex*pi/beta via cubic
    spline basis functions, and the analytic 1/w^2 tail above wF[-1].
    """
    from scipy.interpolate import CubicSpline

    Nw = len(wF)
    lw = np.log(wF)
    # Choose M_ex up to 2000 (bounded by wF[-1])
    M_ex = min(2000, int(0.5 * (wF[-1] * beta / np.pi)))
    M_ex = max(M_ex, 1)
    m = np.arange(0, M_ex, dtype=np.float64)
    w_ex = (2.0 * m + 1.0) * np.pi / beta
    lw_ex = np.log(w_ex)
    w_cut = 2.0 * M_ex * np.pi / beta
    # Build dense Gauss-Legendre rule on each log(w) interval from lw_cut to lw[-1]
    xg, wg = np.polynomial.legendre.leggauss(6)
    edges = np.unique(np.concatenate([[np.log(w_cut)], lw[lw > np.log(w_cut)]]))
    u_pts_list, u_wts_list = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        mid = 0.5 * (a + b)
        hlf = 0.5 * (b - a)
        u_pts_list.append(mid + hlf * xg)
        u_wts_list.append(hlf * wg)
    u_pts = np.concatenate(u_pts_list)
    u_wts = np.concatenate(u_wts_list) * (np.exp(u_pts) / np.pi)

    # Evaluate exact weights by applying the linear functional to the identity basis
    eye = np.eye(Nw)
    cs = CubicSpline(lw, eye, axis=0, bc_type="not-a-knot")
    W = (2.0 / beta) * np.sum(cs(lw_ex), axis=0) + (u_wts @ cs(u_pts))
    # Analytic 1/w^2 tail above wF[-1]: (1/pi) int_{w_max}^inf (f[-1]*w_max^2)/w^2 dw
    W[-1] += wF[-1] / np.pi
    return W


class IRGrid:
    """Sparse-IR transforms using positive Matsubara frequencies only."""

    def __init__(self, beta, lam, eps, bF, bB):
        self.beta = float(beta)
        self.lam = float(lam)
        self.eps = float(eps)
        self.bF = bF
        self.bB = bB

        self.tauF_smpl = sparse_ir.TauSampling(bF)
        self.tauB_smpl = sparse_ir.TauSampling(bB)
        # Augment sparse-ir Matsubara points with log-spaced points up to 20*lam
        # so the linear system is always strictly overdetermined (fixes libsparseir
        # returning fewer default wn points than bF.size at large Lambda!).
        wn_f0 = sparse_ir.MatsubaraSampling(bF, positive_only=True).sampling_points
        ext_f = np.concatenate([
            np.arange(1, 60, 2, dtype=np.int64),
            2 * np.unique(np.geomspace(1, 20.0 * lam, 220).astype(np.int64)) + 1,
        ])
        self.iwF_idx = np.unique(np.concatenate([wn_f0, ext_f]))
        wn_b0 = sparse_ir.MatsubaraSampling(bB, positive_only=True).sampling_points
        ext_b = np.concatenate([
            np.arange(0, 60, 2, dtype=np.int64),
            2 * np.unique(np.geomspace(1, 20.0 * lam, 220).astype(np.int64)),
        ])
        self.iwB_idx = np.unique(np.concatenate([np.array([0], dtype=np.int64), wn_b0, ext_b]))
        self.wF = self.iwF_idx * np.pi / beta  # (NwF,)
        self.wB = self.iwB_idx * np.pi / beta  # (NwB,)

        # Precompute direct linear matrices for ultra-fast transforms
        self.tauF = self.tauF_smpl.sampling_points  # (NtF,)
        self.tauB = self.tauB_smpl.sampling_points  # (NtB,)
        # f(tauF) -> f(iwF) and f(iwF) -> f(tauF)
        self.uF_tau = bF.u(self.tauF).T  # (NtF, L)
        self.uF_tau_pinv = np.linalg.pinv(self.uF_tau, rcond=1e-13)  # (L, NtF)
        self.uhatF_w = bF.uhat(self.iwF_idx).T  # (NwF, L) complex
        A_F = np.vstack([self.uhatF_w.real, self.uhatF_w.imag])  # (2NwF, L)
        self.AF_pinv = np.linalg.pinv(A_F, rcond=1e-13)  # (L, 2NwF)
        self.M_wF_to_tauF = self.uF_tau @ self.AF_pinv  # (NtF, 2NwF)
        self.M_tauF_to_wF = self.uhatF_w @ self.uF_tau_pinv  # (NwF, NtF) complex

        # Also evaluate F function at tauB sampling points and at beta-
        self.uF_tauB = bF.u(self.tauB).T  # (NtB, L)
        self.uF_beta_minus_tauB = bF.u(beta - self.tauB).T  # (NtB, L)
        self.uF_beta = bF.u(np.array([beta])).T[0]  # (L,)
        self.M_wF_to_tauB = self.uF_tauB @ self.AF_pinv
        self.M_wF_to_bm_tauB = self.uF_beta_minus_tauB @ self.AF_pinv
        self.M_wF_to_beta = self.uF_beta @ self.AF_pinv  # (2NwF,)
        self.M_tauF_to_tauB = self.uF_tauB @ self.uF_tau_pinv
        self.M_tauF_to_bm_tauB = self.uF_beta_minus_tauB @ self.uF_tau_pinv
        self.M_tauF_to_beta = self.uF_beta @ self.uF_tau_pinv  # (NtF,)

        # Bosonic matrices: even-l uhatB is purely real, odd-l uhatB is purely imaginary!
        self.uB_tau = bB.u(self.tauB).T  # (NtB, LB)
        self.uB_tau_pinv = np.linalg.pinv(self.uB_tau, rcond=1e-13)  # (LB, NtB)
        self.uhatB_w = bB.uhat(self.iwB_idx).T  # (NwB, LB) complex
        even_l = np.arange(self.uhatB_w.shape[1]) % 2 == 0
        self.uhatB_w_even = self.uhatB_w[:, even_l].real  # (NwB, LB_even)
        self.uB_tau_even = self.uB_tau[:, even_l]
        self.uB_tauF_even = bB.u(self.tauF).T[:, even_l]
        self.AB_even_pinv = np.linalg.pinv(self.uhatB_w_even, rcond=1e-13)
        self.M_tauB_to_wB = self.uhatB_w @ self.uB_tau_pinv  # (NwB, NtB) complex
        self.M_wB_to_tauF = self.uB_tauF_even @ self.AB_even_pinv  # (NtF, NwB) real
        self.M_wB_to_tauB = self.uB_tau_even @ self.AB_even_pinv  # (NtB, NwB) real
        self.M_wB_to_0 = bB.u(np.array([0.0])).T[0, even_l] @ self.AB_even_pinv
        # Well-conditioned Matsubara sum weights for real-even O(1/w^2) functions!
        self.W_mats_F = build_mats_sum_weights(self.wF, self.beta)

        # Also evaluate fermionic function at tau = 0+ and tauF for even/odd
        # Note: for a real function in tau, f(-iw) = f(iw)*, so f(tau) is real.
        # Check parity: if f(iw) is purely real & even (like F(iw)), then f(beta-tau) = -f(tau).
        # If f(iw) is purely imag & odd, then f(beta-tau) = +f(tau).
        # Our stacked [Re; Im] handles general complex f(iw) with real f(tau) automatically!

    def mats_sum_F(self, f_w):
        """Compute (1/beta) sum_{all m} Re[f_w(iw_m)] for real-even O(1/w^2) f_w."""
        return np.tensordot(self.W_mats_F, np.asarray(f_w).real, axes=([0], [0]))

    def wF_to_tauF(self, f_w):
        # f_w: (NwF, ...) complex -> (NtF, ...) real
        shape = f_w.shape[1:]
        flat = f_w.reshape(f_w.shape[0], -1)
        ri = np.vstack([flat.real, flat.imag])
        return (self.M_wF_to_tauF @ ri).reshape((len(self.tauF),) + shape)

    def wF_to_tauB(self, f_w):
        shape = f_w.shape[1:]
        flat = f_w.reshape(f_w.shape[0], -1)
        ri = np.vstack([flat.real, flat.imag])
        return (self.M_wF_to_tauB @ ri).reshape((len(self.tauB),) + shape)

    def wF_to_bm_tauB(self, f_w):
        shape = f_w.shape[1:]
        flat = f_w.reshape(f_w.shape[0], -1)
        ri = np.vstack([flat.real, flat.imag])
        return (self.M_wF_to_bm_tauB @ ri).reshape((len(self.tauB),) + shape)

    def wF_to_beta(self, f_w):
        shape = f_w.shape[1:]
        flat = f_w.reshape(f_w.shape[0], -1)
        ri = np.vstack([flat.real, flat.imag])
        return (self.M_wF_to_beta @ ri).reshape(shape)

    def tauF_to_wF(self, f_tau):
        shape = f_tau.shape[1:]
        flat = f_tau.reshape(f_tau.shape[0], -1)
        return (self.M_tauF_to_wF @ flat).reshape((len(self.wF),) + shape)

    def tauB_to_wB(self, f_tau):
        shape = f_tau.shape[1:]
        flat = f_tau.reshape(f_tau.shape[0], -1)
        return (self.M_tauB_to_wB @ flat).reshape((len(self.wB),) + shape)

    def wB_to_tauF(self, f_w):
        shape = f_w.shape[1:]
        flat = f_w.reshape(f_w.shape[0], -1)
        return (self.M_wB_to_tauF @ flat).reshape((len(self.tauF),) + shape)

    def wB_to_tauB(self, f_w):
        shape = f_w.shape[1:]
        flat = f_w.reshape(f_w.shape[0], -1)
        return (self.M_wB_to_tauB @ flat).reshape((len(self.tauB),) + shape)


def make_radial_grid(scales, k_min=1e-6, k_max=30.0, n_pts=400, extra_pts=None):
    """
    Build a smooth strictly increasing nonuniform radial grid resolving multiple
    momentum scales (e.g. kF, k_TO, k_LO, q_TF) spanning [k_min, k_max].
    Uses adaptive density in log-space boosted around each scale.
    """
    s_min = np.log(k_min)
    s_max = np.log(k_max)
    s_dense = np.linspace(s_min, s_max, 20001)
    # Weight density: baseline uniform in log(k) + Lorentzian peaks around scales
    w = np.ones_like(s_dense) * 1.0
    for sc, amp, width in scales:
        if k_min * 0.1 < sc < k_max * 2.0:
            ls = np.log(sc)
            w += amp / (1.0 + ((s_dense - ls) / width) ** 2)
    cdf = np.cumsum(0.5 * (w[:-1] + w[1:]) * np.diff(s_dense))
    cdf = np.concatenate([[0.0], cdf])
    cdf /= cdf[-1]
    u = np.linspace(0.0, 1.0, n_pts)
    grid = np.exp(np.interp(u, cdf, s_dense))
    grid[0] = k_min
    grid[-1] = k_max
    if extra_pts is not None:
        grid = np.unique(np.concatenate([grid, np.asarray(extra_pts)]))
    # Trapezoidal weights
    wt = np.zeros_like(grid)
    wt[0] = 0.5 * (grid[1] - grid[0])
    wt[-1] = 0.5 * (grid[-1] - grid[-2])
    wt[1:-1] = 0.5 * (grid[2:] - grid[:-2])
    return grid, wt


def _int_p_ln_ratio(a, b, k, power):
    """
    Compute (1/k) * int_a^b p^power * ln((p + k) / |p - k|) dp exactly
    for power in (1, 2) with zero catastrophic cancellation in both k << p and p << k limits!
    """
    # Split into three regimes: a >= b -> 0; k < 0.08 * a (series in k/p);
    # b < 0.08 * k (series in p/k); otherwise exact antiderivative!
    out = np.zeros_like(k, dtype=np.float64)
    if b <= a:
        return out
    # Exact antiderivative of p^n ln|p + c|:
    # n=1: 0.5*(p^2 - c^2) ln|p+c| - 0.25 p^2 + 0.5 c p
    # n=2: (1/3)*(p^3 + c^3) ln|p+c| - p^3/9 + c p^2/6 - c^2 p/3
    # Verify (n=1, c=k minus c=-k):
    #   [0.5*(p^2 - k^2) ln((p+k)/|p-k|) + k*p]_a^b
    # Verify d/dp: p ln((p+k)/|p-k|) + 0.5*(p^2-k^2)*(1/(p+k) - 1/(p-k)) + k
    #            = p ln((p+k)/|p-k|) + 0.5*(-2k) + k = p ln((p+k)/|p-k|). EXACT!
    # Verify (n=2, c=k minus c=-k):
    #   [(1/3)*(p^3 + k^3) ln(p+k) - (1/3)*(p^3 - k^3) ln|p-k| + (1/3)*k*p^2]_a^b
    # Verify d/dp: p^2 ln((p+k)/|p-k|) + (1/3)*(p^2 - k p + k^2 - (p^2 + k p + k^2)) + (2/3) k p
    #            = p^2 ln((p+k)/|p-k|) - (2/3) k p + (2/3) k p = p^2 ln((p+k)/|p-k|). EXACT!
    m_small_k = k < 0.12 * a
    m_small_p = b < 0.12 * k
    m_mid = ~(m_small_k | m_small_p)

    if np.any(m_small_k):
        ks = k[m_small_k]
        # (1/k) ln((p+k)/(p-k)) = 2 * sum_{m=0}^6 k^{2m} / ((2m+1) p^{2m+1})
        val = np.zeros_like(ks)
        for m_idx in range(7):
            deg = power - 2 * m_idx - 1
            if deg == -1:
                pint = np.log(b / a)
            else:
                pint = (b ** (deg + 1) - a ** (deg + 1)) / (deg + 1)
            val += (2.0 / (2 * m_idx + 1)) * (ks ** (2 * m_idx)) * pint
        out[m_small_k] = val

    if np.any(m_small_p):
        ks = k[m_small_p]
        # (1/k) ln((k+p)/(k-p)) = (2/k^2) * sum_{m=0}^6 p^{2m+1} / ((2m+1) k^{2m})
        val = np.zeros_like(ks)
        for m_idx in range(7):
            deg = power + 2 * m_idx + 1
            pint = (b ** (deg + 1) - a ** (deg + 1)) / (deg + 1)
            val += (2.0 / (2 * m_idx + 1)) * (ks ** (-2 * m_idx - 2)) * pint
        out[m_small_p] = val

    if np.any(m_mid):
        km = k[m_mid]
        def _anti(p):
            dp = np.abs(p - km)
            sp = p + km
            ln_sp = np.log(sp)
            if power == 1:
                t = np.where(dp > 0, (p * p - km * km) * np.log(np.where(dp > 0, dp, 1.0)), 0.0)
                return 0.5 * ((p * p - km * km) * ln_sp - t) + km * p
            else:
                t = np.where(dp > 0, (p**3 - km**3) * np.log(np.where(dp > 0, dp, 1.0)), 0.0)
                return (1.0 / 3.0) * ((p**3 + km**3) * ln_sp - t + km * p * p)
        out[m_mid] = (_anti(b) - _anti(a)) / km
    return out


def build_coulomb_log_matrix(k, p, w_p, ell=0):
    """
    Precompute the radial angular kernel for W(q) = 1 / q^2 with exact
    piecewise-linear analytic integration of the logarithmic singularity!

    For ell = 0: exact integral over [0, p_0] (constant F_0) and every segment
    [p_j, p_{j+1}] (piecewise linear F), with zero cancellation as k << p or p << k.
    For ell = 1: exact cell-averaged logarithmic treatment + series at extreme ratios.
    """
    nk, np_ = len(k), len(p)
    if ell == 0:
        M = np.zeros((nk, np_), dtype=np.float64)
        inv4p2 = 1.0 / (4.0 * np.pi**2)
        # Segment [0, p_0] assuming F(p) = F_0 constant
        M[:, 0] += inv4p2 * _int_p_ln_ratio(0.0, p[0], k, 1)
        # Segments [p_j, p_{j+1}] with linear hat basis functions
        for j in range(np_ - 1):
            a, b = p[j], p[j + 1]
            inv_h = 1.0 / (b - a)
            I1 = _int_p_ln_ratio(a, b, k, 1)
            I2 = _int_p_ln_ratio(a, b, k, 2)
            # phi_j(p) = (b - p) / (b - a),  phi_{j+1}(p) = (p - a) / (b - a)
            M[:, j] += inv4p2 * (b * I1 - I2) * inv_h
            M[:, j + 1] += inv4p2 * (I2 - a * I1) * inv_h
        return M

    # ell == 1: cell edges in p around each node p_j
    pe = np.empty(np_ + 1)
    pe[1:-1] = 0.5 * (p[:-1] + p[1:])
    pe[0] = max(0.0, p[0] - 0.5 * (p[1] - p[0]))
    pe[-1] = p[-1] + 0.5 * (p[-1] - p[-2])

    kk = k[:, None]
    pp = p[None, :]
    diff = np.abs(kk - pp)
    summ = kk + pp
    ln_diff = np.empty((nk, np_))
    mask_zero = diff == 0.0
    ln_diff[~mask_zero] = np.log(diff[~mask_zero])
    ln_diff[mask_zero] = 0.0
    a = pe[None, :-1]
    b = pe[None, 1:]
    near = (kk >= a) & (kk <= b)
    if np.any(near):
        ii, jj = np.where(near)
        ki = k[ii]
        aj = pe[jj]
        bj = pe[jj + 1]
        d1 = ki - aj
        d2 = bj - ki
        val = np.zeros_like(ki)
        m1 = d1 > 0.0
        m2 = d2 > 0.0
        val[m1] += d1[m1] * (np.log(d1[m1]) - 1.0)
        val[m2] += d2[m2] * (np.log(d2[m2]) - 1.0)
        ln_diff[ii, jj] = val / (bj - aj)

    I0 = np.log(summ) - ln_diff
    if ell == 1:
        bracket = ((kk**2 + pp**2) / (2.0 * kk * pp)) * I0 - 1.0
        small_r = np.minimum(kk / pp, pp / kk) < 0.08
        if np.any(small_r):
            r = np.minimum(kk, pp)[small_r] / np.maximum(kk, pp)[small_r]
            r2 = r * r
            bracket[small_r] = r2 * (
                4.0 / 3.0 + r2 * (8.0 / 15.0 + r2 * (12.0 / 35.0 + r2 * (16.0 / 63.0 + r2 * 20.0 / 99.0)))
            )
        return (1.0 / (4.0 * np.pi**2)) * (bracket * (pp * w_p[None, :])) / kk
    raise ValueError("ell must be 0 or 1")


class RegularKernelBuilder:
    """
    Fast radial convolution C_ell[W_reg, F](k) using exact integration of
    piecewise-linear q*W_reg(q) (and q^3*W_reg(q) for ell=1) on the q-grid.
    """

    def __init__(self, k, p, w_p, q):
        self.k = k
        self.p = p
        self.w_p = w_p
        self.q = q
        self.nk = len(k)
        self.np_ = len(p)
        self.nq = len(q)
        self.dq = np.diff(q)

        # Precompute interpolation bracket indices and fractions for |k-p| and k+p
        qp = k[:, None] + p[None, :]
        qm = np.abs(k[:, None] - p[None, :])
        self.qp_flat = qp.ravel()
        self.qm_flat = qm.ravel()
        self.ip = np.clip(np.searchsorted(q, self.qp_flat, side="right") - 1, 0, self.nq - 2)
        self.im = np.clip(np.searchsorted(q, self.qm_flat, side="right") - 1, 0, self.nq - 2)
        self.fp = np.clip((self.qp_flat - q[self.ip]) / self.dq[self.ip], 0.0, 1.0)
        self.fm = np.clip((self.qm_flat - q[self.im]) / self.dq[self.im], 0.0, 1.0)
        # Store exact upper-end extrapolation flag if qp > q[-1] (assume W_reg = 0 beyond q[-1] or constant)
        self.qp_over = self.qp_flat > q[-1]
        self.kp_factor = (p[None, :] * w_p[None, :]) / (4.0 * np.pi**2 * k[:, None])

    def primitives(self, W_reg, power=1):
        """
        Compute cumulative integral I(q) = int_0^q (q')^power W_reg(q') dq'
        assuming y(q') = (q')^power W_reg(q') is piecewise linear on self.q.
        W_reg: (Nq, Nt) or (Nq,)
        Returns I: (Nq, ...), y: (Nq, ...)
        """
        q = self.q
        dq = self.dq
        if W_reg.ndim == 1:
            y = (q ** power) * W_reg
            I = np.zeros_like(y)
            I[0] = 0.5 * q[0] * y[0]
            I[1:] = I[0] + np.cumsum(0.5 * (y[:-1] + y[1:]) * dq)
            return I, y
        else:
            y = (q[:, None] ** power) * W_reg
            I = np.zeros_like(y)
            I[0] = 0.5 * q[0] * y[0]
            I[1:] = I[0] + np.cumsum(0.5 * (y[:-1] + y[1:]) * dq[:, None], axis=0)
            return I, y

    def _eval_prim(self, I, y, idx, frac, q_val):
        # Exact integral of piecewise linear y from q[idx] to q_val:
        # I(q_val) = I[idx] + d*(y[idx] + 0.5*frac*(y[idx+1]-y[idx]))
        d = q_val - self.q[idx]
        if I.ndim == 1:
            return I[idx] + d * (y[idx] + 0.5 * frac * (y[idx + 1] - y[idx]))
        else:
            return I[idx] + (d[:, None]) * (y[idx] + 0.5 * frac[:, None] * (y[idx + 1] - y[idx]))

    def eval_diff_matrix(self, W_reg_1d):
        """Build dense (Nk, Np) matrix for C_0[W_reg_1d, F] (reused e.g. in gap solver)."""
        I, y = self.primitives(W_reg_1d, power=1)
        Ip = self._eval_prim(I, y, self.ip, self.fp, self.qp_flat)
        Im = self._eval_prim(I, y, self.im, self.fm, self.qm_flat)
        if np.any(self.qp_over):
            Ip[self.qp_over] = I[-1]
        return (Ip - Im).reshape(self.nk, self.np_) * self.kp_factor

    def convolve_batch(self, W_reg, F):
        """
        Compute C_0[W_reg[:, t], F[t, :]] for all t in batch.
        W_reg: (Nq, Nt)
        F: (Nt, Np)
        Returns out: (Nt, Nk)
        """
        Nt = W_reg.shape[1]
        I, y = self.primitives(W_reg, power=1)
        out = np.empty((Nt, self.nk), dtype=np.float64)
        ip, im, fp, fm = self.ip, self.im, self.fp, self.fm
        dq_p = (self.qp_flat - self.q[ip])
        dq_m = (self.qm_flat - self.q[im])
        # Vectorize per slice t to keep memory tiny (< 10 MB)
        for t in range(Nt):
            It = I[:, t]
            yt = y[:, t]
            Ip = It[ip] + dq_p * (yt[ip] + 0.5 * fp * (yt[ip + 1] - yt[ip]))
            if np.any(self.qp_over):
                Ip[self.qp_over] = It[-1]
            Im = It[im] + dq_m * (yt[im] + 0.5 * fm * (yt[im + 1] - yt[im]))
            out[t] = ((Ip - Im).reshape(self.nk, self.np_) * self.kp_factor) @ F[t]
        return out

    def convolve_l1_batch(self, W_reg, F1):
        """
        Compute C_1[W_reg[:, t], F1[t, :]] for all t in batch (ell=1 Legendre).
        W_reg: (Nq, Nt), F1: (Nt, Np) -> (Nt, Nk)
        """
        Nt = W_reg.shape[1]
        I0, y0 = self.primitives(W_reg, power=1)
        I2, y2 = self.primitives(W_reg, power=3)
        out = np.empty((Nt, self.nk), dtype=np.float64)
        ip, im, fp, fm = self.ip, self.im, self.fp, self.fm
        dq_p = self.qp_flat - self.q[ip]
        dq_m = self.qm_flat - self.q[im]
        kk = self.k[:, None]
        pp = self.p[None, :]
        c_plus = (kk**2 + pp**2) / (2.0 * kk * pp)
        c_two = 1.0 / (2.0 * kk * pp)
        for t in range(Nt):
            It0, yt0 = I0[:, t], y0[:, t]
            It2, yt2 = I2[:, t], y2[:, t]
            Ip0 = It0[ip] + dq_p * (yt0[ip] + 0.5 * fp * (yt0[ip + 1] - yt0[ip]))
            Im0 = It0[im] + dq_m * (yt0[im] + 0.5 * fm * (yt0[im + 1] - yt0[im]))
            Ip2 = It2[ip] + dq_p * (yt2[ip] + 0.5 * fp * (yt2[ip + 1] - yt2[ip]))
            Im2 = It2[im] + dq_m * (yt2[im] + 0.5 * fm * (yt2[im + 1] - yt2[im]))
            if np.any(self.qp_over):
                Ip0[self.qp_over] = It0[-1]
                Ip2[self.qp_over] = It2[-1]
            diff0 = (Ip0 - Im0).reshape(self.nk, self.np_)
            diff2 = (Ip2 - Im2).reshape(self.nk, self.np_)
            kern = (c_plus * diff0 - c_two * diff2) * self.kp_factor
            out[t] = kern @ F1[t]
        return out


class PolarGWModel:
    """
    Normal-state GW0 / scGW / GV / G0V solver + linearized gap eigenvalue solver
    for the isotropic three-mode polar SrTiO3 model.
    """

    def __init__(
        self,
        n_cm3,
        T_K,
        nk=260,
        nq=320,
        lam=1e9,
        eps_ir=1e-12,
        mstar=MSTAR,
        eps_inf=EPS_INF,
        w_to=W_TO,
        w_lo=W_LO,
        k_max_mult=40.0,
        include_phonons=True,
    ):
        self.n_cm3 = float(n_cm3)
        self.n = self.n_cm3 * (A0_CM**3)
        self.T_K = float(T_K)
        self.T = self.T_K / EH_K
        self.beta = 1.0 / self.T
        self.mstar = float(mstar)
        self.eps_inf = float(eps_inf)
        self.w_to = np.asarray(w_to, dtype=np.float64)
        self.w_lo = np.asarray(w_lo, dtype=np.float64)
        self.include_phonons = include_phonons

        self.kF = (3.0 * np.pi**2 * self.n) ** (1.0 / 3.0) if self.n > 0 else 0.0
        self.EF = self.kF**2 / (2.0 * self.mstar)
        self.w_pl = np.sqrt(4.0 * np.pi * self.n / (self.eps_inf * self.mstar)) if self.n > 0 else 0.0
        self.q_TF = np.sqrt(4.0 * self.mstar * self.kF / (np.pi * self.eps_inf)) if self.n > 0 else 0.0

        self.ir = get_ir_basis(self.beta, lam=lam, eps=eps_ir)

        # Build adapted radial k and q grids
        k_lo = np.sqrt(2.0 * self.mstar * self.w_lo)
        k_to = np.sqrt(2.0 * self.mstar * self.w_to)
        k_T = np.sqrt(2.0 * self.mstar * self.T)
        k_ref_max = max(self.kF, k_lo[-1], k_T, 0.05)
        k_min = min(self.kF * 1e-2 if self.kF > 0 else 1e-4, k_T * 1e-2, 1e-4)
        k_max = max(k_ref_max * k_max_mult, 20.0 * k_lo[-1], 6.0 * self.kF)

        k_scales = [(sc, 3.0, 0.45) for sc in k_lo] + [(k_to[0], 2.0, 0.5), (k_T, 2.0, 0.6)]
        if self.kF > 0:
            k_scales += [(self.kF, 5.0, 0.35), (2.0 * self.kF, 2.0, 0.4)]
        self.k, self.wk = make_radial_grid(k_scales, k_min=k_min, k_max=k_max, n_pts=nk)
        self.eps_k = self.k**2 / (2.0 * self.mstar)

        q_min = k_min * 0.5
        q_max = 2.0 * k_max
        q_scales = [(sc, 3.0, 0.5) for sc in k_lo] + [(k_to[0], 2.0, 0.5), (k_T, 2.0, 0.6)]
        if self.kF > 0:
            q_scales += [(self.kF, 3.0, 0.5), (2.0 * self.kF, 5.0, 0.35), (self.q_TF, 2.5, 0.5)]
        self.q, self.wq = make_radial_grid(q_scales, k_min=q_min, k_max=q_max, n_pts=nq)

        # Precompute radial convolution helpers
        self.M_coul_0 = build_coulomb_log_matrix(self.k, self.k, self.wk, ell=0)
        self.M_coul_1 = build_coulomb_log_matrix(self.k, self.k, self.wk, ell=1)
        self.reg_k = RegularKernelBuilder(self.k, self.k, self.wk, self.q)
        # Helper for polarization Pi(q, tau) = -2 int_k G(k, tau) G(k-q, beta-tau)
        # Note: C_0[G(beta-tau), G(tau)] evaluated on q-grid from k-grid!
        self.reg_q_from_k = RegularKernelBuilder(self.q, self.k, self.wk, self.k)

        # Bare interaction factors on bosonic Matsubara frequencies
        if self.include_phonons:
            self.F3_wB = f3_nu(self.ir.wB, self.w_to, self.w_lo)  # (NwB,)
            self.dF3_wB = delta_f3_nu(self.ir.wB, self.w_to, self.w_lo)  # (NwB,)
            self.dF3_tauF = delta_f3_tau(self.ir.tauF, self.beta, self.w_to, self.w_lo)
        else:
            self.F3_wB = np.ones_like(self.ir.wB)
            self.dF3_wB = np.zeros_like(self.ir.wB)
            self.dF3_tauF = np.zeros_like(self.ir.tauF)

        self.B_wB = (4.0 * np.pi / self.eps_inf) * self.F3_wB  # coefficient of 1/q^2 in V(q, iwB)
        self.V_wB = self.B_wB[:, None] / (self.q[None, :] ** 2)  # (NwB, Nq)
        self.VC_k_mat = (4.0 * np.pi / self.eps_inf) * self.M_coul_0

    def density_from_G(self, G_w, xi_ref):
        """High-frequency-accurate density using exact reference G_ref + W_mats_F."""
        G_ref_w = 1.0 / (1j * self.ir.wF[:, None] - xi_ref[None, :])
        n_k = fermi_dist(xi_ref, self.beta) + self.ir.mats_sum_F(G_w - G_ref_w)
        return float((1.0 / np.pi**2) * np.sum(self.k**2 * self.wk * n_k)), n_k

    def fit_mu_from_sigma(self, Sigma_w, mu_guess=None, target_n=None):
        """Solve n(mu) = target_n at fixed Sigma(k, iwF) via bisection/brent.
        Always shifts by s0 = Sigma_w[0, 0].real internally for numerical stability
        and uses xi_ref = eps_k - mu + Sigma_w[0].real so the IR subtraction pole
        tracks the quasiparticle energy.
        """
        from scipy.optimize import brentq

        if target_n is None:
            target_n = self.n
        s0 = float(Sigma_w[0, 0].real)
        Sig_rel = Sigma_w - s0
        sig0_k = Sig_rel[0].real

        def eval_at_eff(mu_eff):
            xi_ref = self.eps_k - mu_eff + sig0_k
            G_w = 1.0 / (1j * self.ir.wF[:, None] - (self.eps_k[None, :] - mu_eff + Sig_rel))
            return self.density_from_G(G_w, xi_ref)

        mu_eff_g = self.EF if mu_guess is None else float(mu_guess - s0)
        # Keep initial guess reasonable if first iteration had a huge polaron jump
        if not np.isfinite(mu_eff_g) or abs(mu_eff_g) > 50.0 * max(abs(self.EF), self.T, 1e-4):
            mu_eff_g = self.EF

        step = max(abs(self.EF), self.T, 1e-6)
        a, b = mu_eff_g - 2.0 * step, mu_eff_g + 2.0 * step
        fa = eval_at_eff(a)[0] - target_n
        fb = eval_at_eff(b)[0] - target_n
        for _ in range(40):
            if fa <= 0.0 <= fb:
                break
            if fa > 0.0:
                a -= step
                fa = eval_at_eff(a)[0] - target_n
            if fb < 0.0:
                b += step
                fb = eval_at_eff(b)[0] - target_n
            step *= 1.6
            if a < -0.5 or b > 0.5:
                break
        if fa <= 0.0 <= fb:
            mu_eff_sol = brentq(lambda me: eval_at_eff(me)[0] - target_n, a, b, xtol=1e-13, rtol=1e-12, maxiter=200)
        else:
            # Fallback during non-self-consistent iteration 1 (e.g. G0W0 hole satellite):
            # keep mu_eff near bare chemical potential!
            mu_eff_sol = mu_eff_g
        xi_ref = self.eps_k - mu_eff_sol + sig0_k
        G_w = 1.0 / (1j * self.ir.wF[:, None] - (self.eps_k[None, :] - mu_eff_sol + Sig_rel))
        _, n_k = self.density_from_G(G_w, xi_ref)
        mu_sol = mu_eff_sol + s0
        return mu_sol, G_w, xi_ref, n_k

    def compute_polarization(self, G_w, xi_ref, F_w=None):
        """
        Compute RPA polarization Pi(q, iwB) = -2 int_k [G(k,tau)G(k-q,beta-tau)
        - F(k,tau)F(k-q,beta-tau)].
        Uses exact analytic bare-style split? Here G(tau) directly via IR is
        accurate because tauB avoids endpoints tau=0, beta!
        """
        # Transform G(k, iwF) to tauB and beta - tauB using G_ref split for exactness!
        G_ref_w = 1.0 / (1j * self.ir.wF[:, None] - xi_ref[None, :])
        dG_w = G_w - G_ref_w
        G_tauB = fermi_tau_ref(xi_ref, self.ir.tauB, self.beta) + self.ir.wF_to_tauB(dG_w)
        G_bmtB = fermi_tau_ref(xi_ref, self.beta - self.ir.tauB, self.beta) + self.ir.wF_to_bm_tauB(dG_w)
        # Note: int d^3k/(2pi)^3 G(k, tau) G(|k-q|, beta-tau) = C_0[G_bmtB, G_tauB](q)
        # Wait: reg_q_from_k expects W_reg on k-grid (shape Nk, NtB) and F on k-grid (shape NtB, Nk)
        Pi_tauB = -2.0 * self.reg_q_from_k.convolve_batch(G_bmtB.T, G_tauB)  # (NtB, Nq)
        if F_w is not None:
            F_tauB = self.ir.wF_to_tauB(F_w)
            F_bmtB = self.ir.wF_to_bm_tauB(F_w)
            # Sign: -2 * (G*G_bm - F*F_bm)
            Pi_tauB = Pi_tauB + 2.0 * self.reg_q_from_k.convolve_batch(F_bmtB.T, F_tauB)
        Pi_wB = self.ir.tauB_to_wB(Pi_tauB).real  # (NwB, Nq)
        # Enforce charge conservation P0(iwB != 0) = 0 and smooth q->0 continuation
        # For iwB != 0, Pi(q) = C q^2 + O(q^4) at small q; check if numerical noise affects smallest q
        Pi_wB[self.ir.iwB_idx > 0] = np.minimum(Pi_wB[self.ir.iwB_idx > 0], 0.0)
        Pi_wB[0] = np.minimum(Pi_wB[0], 0.0)
        return Pi_wB

    def build_W(self, Pi_wB):
        """
        Compute W(q, iwB) = V / (1 - V*Pi) and decompose into
        W(q, iwB) = A_W(iwB)/q^2 + W_reg(q, iwB) and deltaW = W - V_C.
        """
        if Pi_wB is None:
            A_W = self.B_wB.copy()
            dA_W = self.B_wB - (4.0 * np.pi / self.eps_inf)
            dW_reg = np.zeros_like(self.V_wB)
            W_wB = self.V_wB.copy()
            return W_wB, A_W, dA_W, dW_reg

        denom = 1.0 - self.V_wB * Pi_wB
        W_wB = self.V_wB / denom

        # Extract A_W(iwB) for singular 1/q^2 head:
        # static (iwB = 0): if Pi(q->0, 0) != 0, screened away -> A_W = 0.
        # dynamic (iwB > 0): Pi(q) ~ C q^2, so V*Pi -> B*C smoothly!
        # Use a clean q scale (around 1e-2 * max(kF, k_T)) to avoid small-q roundoff noise.
        A_W = np.zeros(len(self.ir.wB), dtype=np.float64)
        q_head_max = max(self.kF, np.sqrt(2.0 * self.mstar * self.T), 1e-4) * 0.08
        idx_h = np.where((self.q >= self.q[0]) & (self.q <= q_head_max))[0]
        if len(idx_h) < 3:
            idx_h = np.arange(min(5, len(self.q)))
        for n_idx in range(len(self.ir.wB)):
            if n_idx == 0 and abs(Pi_wB[0, 0]) > 1e-30:
                A_W[0] = 0.0
            else:
                vp0 = float(self.V_wB[n_idx, idx_h[0]] * Pi_wB[n_idx, idx_h[0]])
                if vp0 > 0.0:
                    vp0 = 0.0
                # Also enforce exact q^2 scaling of Pi below q[idx_h[0]] to prevent 1/q^2 amplification
                A_W[n_idx] = self.B_wB[n_idx] / (1.0 - vp0)

        dA_W = A_W - (4.0 * np.pi / self.eps_inf)
        dW_wB = W_wB - (4.0 * np.pi / self.eps_inf) / (self.q[None, :] ** 2)
        dW_reg = dW_wB - dA_W[:, None] / (self.q[None, :] ** 2)
        # For n_idx > 0 and q < q[idx_h[0]], set dW_reg flat to avoid roundoff/q^2 blowup
        dW_reg[1:, :idx_h[0]] = dW_reg[1:, idx_h[0]:idx_h[0] + 1]
        return W_wB, A_W, dA_W, dW_reg

    def compute_self_energy(self, G_w, xi_ref, n_k, dA_W, dW_reg, pure_lattice=False):
        """Compute Sigma(k, iwF) = Sigma_x(k) + Sigma_dyn(k, iwF)."""
        Sig_x = -(self.VC_k_mat @ n_k)  # (Nk,)

        G_ref_w = 1.0 / (1j * self.ir.wF[:, None] - xi_ref[None, :])
        G_tauF = fermi_tau_ref(xi_ref, self.ir.tauF, self.beta) + self.ir.wF_to_tauF(G_w - G_ref_w)

        if pure_lattice:
            # Analytic deltaV(q, tauF) = (4pi/eps_inf) * dF3(tauF) / q^2 -> exact!
            Sig_dyn_tauF = -((4.0 * np.pi / self.eps_inf) * self.dF3_tauF[:, None]) * (G_tauF @ self.M_coul_0.T)
        else:
            dA_tauF = self.ir.wB_to_tauF(dA_W)  # (NtF,)
            dW_reg_tauF = self.ir.wB_to_tauF(dW_reg)  # (NtF, Nq)
            head = dA_tauF[:, None] * (G_tauF @ self.M_coul_0.T)
            reg = self.reg_k.convolve_batch(dW_reg_tauF.T, G_tauF)
            Sig_dyn_tauF = -(head + reg)

        Sig_dyn_w = self.ir.tauF_to_wF(Sig_dyn_tauF)
        return Sig_x[None, :] + Sig_dyn_w, Sig_x

    def solve_normal_state(self, method="scGW", tol=1e-7, max_iter=250, damping=0.5):
        """
        Solve normal-state equations for method in {'G0W0', 'GW0', 'scGW', 'G0V', 'GV'}.
        Returns dict with Sigma_w, G_w, mu, Pi_wB, W_wB, A_W, dA_W, dW_reg, Z_kF, etc.
        """
        pure_lattice = method in ("G0V", "GV")
        one_shot = method in ("G0W0", "G0V")
        update_pi = method == "scGW"

        # Initial bare G0 at target density n
        Sigma_w = np.zeros((len(self.ir.wF), len(self.k)), dtype=np.complex128)
        mu, G_w, xi_ref, n_k = self.fit_mu_from_sigma(Sigma_w)
        mu0 = mu

        if pure_lattice:
            Pi_wB = None
        else:
            Pi_wB = self.compute_polarization(G_w, xi_ref)
        W_wB, A_W, dA_W, dW_reg = self.build_W(Pi_wB)

        Sigma_new, Sig_x = self.compute_self_energy(G_w, xi_ref, n_k, dA_W, dW_reg, pure_lattice=pure_lattice)
        if one_shot:
            Sigma_w = Sigma_new
            # Keep G0 in G0W0 / G0V as defined in 2607.18757 Table 1!
            Z_kF = float(1.0 - np.interp(self.kF, self.k, Sigma_w[0].imag) / self.ir.wF[0])
            return {
                "method": method, "Sigma_w": Sigma_w, "Sig_x": Sig_x,
                "G_w": G_w, "xi_ref": xi_ref, "n_k": n_k, "mu": mu0, "mu0": mu0,
                "Pi_wB": Pi_wB, "W_wB": W_wB, "A_W": A_W, "dA_W": dA_W, "dW_reg": dW_reg,
                "Z_kF": Z_kF, "converged": True, "iters": 1, "res": 0.0,
            }

        # Initialize by shifting Sig_new to keep band bottom fixed at 0 so the
        # iteration-1 G0W0 polaron shift doesn't create a spurious hole satellite!
        Sigma_w = damping * (Sigma_new - Sigma_new[0, 0].real)
        mu = mu0
        # Anderson mixing buffers for g = Sigma - Re Sigma(0, 0) (gauge invariant)
        hist_x, hist_f = [], []
        m_and = 6
        converged = False
        res_norm = 1.0
        for it in range(1, max_iter + 1):
            mu, G_w, xi_ref, n_k = self.fit_mu_from_sigma(Sigma_w, mu_guess=mu)
            if update_pi:
                Pi_wB = self.compute_polarization(G_w, xi_ref)
                W_wB, A_W, dA_W, dW_reg = self.build_W(Pi_wB)
            Sigma_new, Sig_x = self.compute_self_energy(G_w, xi_ref, n_k, dA_W, dW_reg, pure_lattice=pure_lattice)
            s0_old = float(Sigma_w[0, 0].real)
            s0_new = float(Sigma_new[0, 0].real)
            Sig_old_rel = Sigma_w - s0_old
            Sig_new_rel = Sigma_new - s0_new
            mu_eff_old = mu - s0_old
            mu_new, _, _, _ = self.fit_mu_from_sigma(Sig_new_rel, mu_guess=mu_eff_old)
            mu_eff_new = mu_new

            # Gauge-invariant residual: (Sigma_new - mu_new) - (Sigma_w - mu)
            x_cur = np.concatenate([(Sig_old_rel - mu_eff_old).real.ravel(), (Sig_old_rel - mu_eff_old).imag.ravel()])
            g_cur = np.concatenate([(Sig_new_rel - mu_eff_new).real.ravel(), (Sig_new_rel - mu_eff_new).imag.ravel()])
            f_cur = g_cur - x_cur
            res_norm = float(np.max(np.abs(f_cur)))
            rel_norm = float(res_norm / max(np.max(np.abs(g_cur)), 1e-12))
            if max(res_norm, rel_norm * 1e-1) < tol and it >= 3:
                Sigma_w = Sig_new_rel
                mu, G_w, xi_ref, n_k = self.fit_mu_from_sigma(Sigma_w, mu_guess=mu_eff_new)
                if update_pi:
                    Pi_wB = self.compute_polarization(G_w, xi_ref)
                    W_wB, A_W, dA_W, dW_reg = self.build_W(Pi_wB)
                # Shift Sigma_w back to absolute convention (+s0_new) so Sig_inf == Sig_x
                Sigma_w = Sigma_w + s0_new
                mu = mu + s0_new
                converged = True
                break

            # Anderson acceleration
            hist_x.append(x_cur)
            hist_f.append(f_cur)
            if len(hist_x) > m_and + 1:
                hist_x.pop(0)
                hist_f.pop(0)
            if len(hist_x) >= 2:
                dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(len(hist_f) - 1)])
                dX = np.column_stack([hist_x[j + 1] - hist_x[j] for j in range(len(hist_x) - 1)])
                try:
                    gram = dF.T @ dF + 1e-14 * np.eye(dF.shape[1]) * max(np.sum(dF**2), 1e-30)
                    gamma = solve(gram, dF.T @ hist_f[-1], assume_a="pos")
                    x_next = hist_x[-1] + damping * hist_f[-1] - (dX + damping * dF) @ gamma
                except np.linalg.LinAlgError:
                    x_next = x_cur + damping * f_cur
            else:
                x_next = x_cur + damping * f_cur

            half = Sigma_w.size
            S_shift = (x_next[:half] + 1j * x_next[half:]).reshape(Sigma_w.shape)
            Sigma_w = S_shift + mu_eff_new
            # Re-zero Re Sigma_w[0,0] for absolute stability
            s0_next = float(Sigma_w[0, 0].real)
            Sigma_w = Sigma_w - s0_next
            mu = mu_eff_new
        if not converged:
            Sigma_w = Sigma_w + s0_new
            mu = mu + s0_new

        # Important: compare mu_eff = mu - Re Sigma(0,0) with ref!
        Z_kF = float(1.0 - np.interp(self.kF, self.k, Sigma_w[0].imag) / self.ir.wF[0])
        mu_eff = float(mu - Sigma_w[0, 0].real)
        return {
            "method": method, "Sigma_w": Sigma_w, "Sig_x": Sig_x,
            "G_w": G_w, "xi_ref": xi_ref, "n_k": n_k, "mu": mu, "mu_eff": mu_eff, "mu0": mu0,
            "Pi_wB": Pi_wB, "W_wB": W_wB, "A_W": A_W, "dA_W": dA_W, "dW_reg": dW_reg,
            "Z_kF": Z_kF, "converged": converged, "iters": it, "res": res_norm,
        }

    def solve_linearized_gap(self, ns, tol=1e-7, max_iter=300, use_bare_G=False, return_vec=False):
        """
        Solve linearized gap eigenvalue problem (Eq. 12 of 2607.18757)
        by power iteration / Krylov (Arnoldi) in imaginary time:
            lam * Phi(k, iwF) = - C_0[W(tauF), |G(k, iwF)|^2 * Phi](k, iwF)
        Wait: Phi(k, iwF) is real and even in iwF!
        """
        pure_lattice = ns["method"] in ("G0V", "GV")
        if use_bare_G or ns["method"] in ("G0W0", "G0V"):
            G_use = 1.0 / (1j * self.ir.wF[:, None] - (self.eps_k[None, :] - ns["mu0"]))
        else:
            G_use = ns["G_w"]
        absG2 = (G_use * np.conj(G_use)).real  # (NwF, Nk)

        if pure_lattice:
            A_tauF = (4.0 * np.pi / self.eps_inf) * self.dF3_tauF
            def apply_K(Phi_w):
                S_w = absG2 * Phi_w
                # Static Coulomb part: - C_0[V_C, S_w]
                # Dynamic part in tauF: - C_0[dV(tauF), S_tauF]
                S_tauF = self.ir.wF_to_tauF(S_w)
                out_tau = -(A_tauF[:, None] * (S_tauF @ self.M_coul_0.T))
                out_w = self.ir.tauF_to_wF(out_tau).real
                # Static Coulomb: C_0[V_C, S_w(iw)] -> instantaneous in tau means
                # in Matsubara: -(1/beta) sum_{m'} V_C(k-k') S(k', iw_{m'}) = -V_C * S(k', tau=0+)!
                # Wait: S_w = |G|^2 * Phi is O(1/w^2), so its tau=0+ value is exact via IR!
                # Check sign! In Eq. (12): -(1/beta) sum_{m'} V_C * S(k', iw_{m'})
                # Since S(iw) is real & even, S(tau) = (1/beta) sum_m e^{-iw_m tau} S(iw) is odd across beta/2
                # Wait: at tau=0+, e^{-iw_m 0+} = 1, so S(tau=0+) = (1/beta) sum_m S(iw_m)!!
                # Let's check for S = 1/(w^2 + E^2):
                # (1/beta) sum_m 1/(w_m^2 + E^2) = tanh(beta*E/2)/(2E) > 0!
                # And S(tau=0+) = -S(beta-0+)! Wait: for even function of iw, S(tau=0+) = +tanh(beta*E/2)/(2E) > 0!
                # Verify! G0(tau=0+) = -f(-xi), G0(tau=beta-) = -f(xi), and for F(tau): F(tau=0+) = -Delta/(2E) tanh(beta E/2)!
                # So for Phi > 0, S = |G|^2 Phi > 0, and S(tau=0+) = +(1/beta) sum_m S(iw_m) > 0!
                # Wait: check sign of -V_C * S(tau=0+)! V_C > 0, S(0+) > 0 -> NEGATIVE (repulsive)! Exact!
                S_sum = self.ir.mats_sum_F(S_w)
                out_stat = -(S_sum @ self.VC_k_mat.T)
                return out_w + out_stat[None, :]
        else:
            dA_tauF = self.ir.wB_to_tauF(ns["dA_W"])
            dW_reg_tauF = self.ir.wB_to_tauF(ns["dW_reg"])

            def apply_K(Phi_w):
                S_w = absG2 * Phi_w
                S_tauF = self.ir.wF_to_tauF(S_w)
                head = dA_tauF[:, None] * (S_tauF @ self.M_coul_0.T)
                reg = self.reg_k.convolve_batch(dW_reg_tauF.T, S_tauF)
                out_w = self.ir.tauF_to_wF(-(head + reg)).real
                S_sum = self.ir.mats_sum_F(S_w)
                out_stat = -(S_sum @ self.VC_k_mat.T)
                return out_w + out_stat[None, :]

        # Important: since V_C > 0 is repulsive, the linear operator K has BOTH a large negative
        # eigenvalue (constant-sign mode) and a positive pairing eigenvalue (sign-changing mode!).
        # Power iteration finds the largest |lam|, so use shift-invert? NO, just scipy.sparse.linalg.eigs
        # with which='LR' (largest real part)! That directly finds the most positive eigenvalue!
        from scipy.sparse.linalg import LinearOperator, eigs

        NwF, Nk = absG2.shape
        dim = NwF * Nk

        def matvec(v):
            return apply_K(v.reshape(NwF, Nk)).ravel()

        op = LinearOperator((dim, dim), matvec=matvec, dtype=np.float64)
        # Initial guess with sign change across w_LO_eff
        w_sign = np.where(self.ir.wF < self.w_lo[-1], 1.0, -0.5)[:, None]
        k_env = 1.0 / (1.0 + (self.k / max(self.kF, 0.05))[None, :] ** 2)
        v0 = (w_sign * k_env).ravel()
        vals, vecs = eigs(op, k=2, which="LR", v0=v0, tol=tol, maxiter=max_iter, ncv=25)
        order = np.argsort(-vals.real)
        lam = float(vals[order[0]].real)
        if abs(vals[order[0]].imag) > 1e-4:
            print(f"WARNING: gap eigenvalue has imag part {vals[order[0]].imag}")
        if return_vec:
            phi = vecs[:, order[0]].real.reshape(NwF, Nk)
            if phi[0, 0] < 0:
                phi = -phi
            return lam, phi
        return lam


def build_mats_weights_T0(w):
    """High-order weights for (1/pi) int_0^inf f(w) dw of real-even O(1/w^2) f(w) at T=0."""
    from scipy.interpolate import CubicSpline

    Nw = len(w)
    lw = np.log(w)
    xg, wg = np.polynomial.legendre.leggauss(6)
    u_pts_list, u_wts_list = [], []
    for a, b in zip(lw[:-1], lw[1:]):
        mid, hlf = 0.5 * (a + b), 0.5 * (b - a)
        u_pts_list.append(mid + hlf * xg)
        u_wts_list.append(hlf * wg)
    u_pts = np.concatenate(u_pts_list)
    u_wts = np.concatenate(u_wts_list) * (np.exp(u_pts) / np.pi)
    cs = CubicSpline(lw, np.eye(Nw), axis=0, bc_type="not-a-knot")
    W = u_wts @ cs(u_pts)
    W[0] += w[0] / np.pi
    W[-1] += w[-1] / np.pi
    return W


def make_smooth_w_grid(beta=None, n_ex=45, w_max=50000.0, n_t0=720):
    """
    Build a smoothly matched positive Matsubara frequency grid (continuous log-step
    ratio across the exact-sum to continuum junction) and well-conditioned sum weights.
    Supports exact T = 0 when beta is None.
    """
    if beta is None:
        w = np.geomspace(1e-9, w_max, n_t0)
        W = build_mats_weights_T0(w)
        return w, W
    w_ex = (2 * np.arange(n_ex) + 1) * np.pi / beta
    r = w_ex[-1] / w_ex[-2]
    n_hi = int(np.ceil(np.log(w_max / w_ex[-1]) / np.log(r)))
    w_hi = w_ex[-1] * (r ** np.arange(1, n_hi + 1))
    w = np.concatenate([w_ex, w_hi])
    W = build_mats_sum_weights(w, beta)
    return w, W


def build_lorentz_K(w, beta=None, w_to=W_TO, w_lo=W_LO):
    """
    Build exact piecewise-linear analytic Lorentzian convolution matrices (Ke, Ko)
    for the three-mode polar kernel delta_F3(nu) = -sum_j C_j w_LO_j^2 / (nu^2 + w_LO_j^2).
    Resolves the narrow w_LO peak around w' = w at all w without sparse-IR tau transforms.
    """
    C = compute_partial_fractions(w_to, w_lo)
    Nw = len(w)
    inv2pi = 1.0 / (2.0 * np.pi)
    Kp = np.zeros((Nw, Nw), dtype=np.float64)
    Km = np.zeros((Nw, Nw), dtype=np.float64)
    if beta is None:
        idx_ex = 0
        for cj, wL in zip(C, w_lo):
            dap, dbp = -w, w[0] - w
            I0p = wL * np.arctan2(wL * w[0], wL * wL + dap * dbp)
            dam, dbm = w, w[0] + w
            I0m = wL * np.arctan2(wL * w[0], wL * wL + dam * dbm)
            Kp[:, 0] += -cj * inv2pi * I0p
            Km[:, 0] += -cj * inv2pi * I0m
    else:
        m_idx = np.round((w * beta / np.pi - 1.0) / 2.0).astype(np.int64)
        is_ex = np.abs(w - (2 * m_idx + 1) * np.pi / beta) < 1e-12 * np.maximum(w, 1e-15)
        idx_ex = 0
        while idx_ex + 1 < Nw and is_ex[idx_ex + 1] and m_idx[idx_ex + 1] == idx_ex + 1:
            idx_ex += 1
    for j in range(idx_ex, Nw - 1):
        a, b = w[j], w[j + 1]
        inv_h = 1.0 / (b - a)
        for cj, wL in zip(C, w_lo):
            dap, dbp = a - w, b - w
            I0p = wL * np.arctan2(wL * (b - a), wL * wL + dap * dbp)
            I1p = 0.5 * wL * wL * np.log((dbp * dbp + wL * wL) / (dap * dap + wL * wL)) - dap * I0p
            dam, dbm = a + w, b + w
            I0m = wL * np.arctan2(wL * (b - a), wL * wL + dam * dbm)
            I1m = 0.5 * wL * wL * np.log((dbm * dbm + wL * wL) / (dam * dam + wL * wL)) - dam * I0m
            Kp[:, j] += -cj * inv2pi * (I0p - I1p * inv_h)
            Kp[:, j + 1] += -cj * inv2pi * (I1p * inv_h)
            Km[:, j] += -cj * inv2pi * (I0m - I1m * inv_h)
            Km[:, j + 1] += -cj * inv2pi * (I1m * inv_h)
    Ke = Kp + Km
    Ko = Kp - Km
    if beta is not None:
        w_lo_pts = w[:idx_ex + 1]
        dFp = delta_f3_nu(w[:, None] - w_lo_pts[None, :], w_to, w_lo)
        dFm = delta_f3_nu(w[:, None] + w_lo_pts[None, :], w_to, w_lo)
        wts = np.full(idx_ex + 1, 1.0 / beta)
        wts[-1] *= 0.5
        Ke[:, :idx_ex + 1] += (dFp + dFm) * wts[None, :]
        Ko[:, :idx_ex + 1] += (dFp - dFm) * wts[None, :]
    return Ke, Ko


def sig_dyn_pole_exact(w, xi, beta, w_to=W_TO, w_lo=W_LO):
    """Exact analytic Matsubara convolution -(1/beta) sum_{m'} dF3(w - w_{m'}) / (iw_{m'} - xi)."""
    C = compute_partial_fractions(w_to, w_lo)
    f_xi = np.where(xi < 0, 1.0, 0.0) if beta is None else fermi_dist(xi, beta)
    out = np.zeros((len(w), len(xi)), dtype=np.complex128)
    for cj, wL in zip(C, w_lo):
        nB = 0.0 if beta is None else (0.0 if beta * wL > 700 else 1.0 / np.expm1(beta * wL))
        t1 = (1.0 + nB - f_xi)[None, :] / (1j * w[:, None] - (xi[None, :] + wL))
        t2 = (nB + f_xi)[None, :] / (1j * w[:, None] - (xi[None, :] - wL))
        out += 0.5 * cj * wL * (t1 + t2)
    return out


def test_against_ref():
    import time
    print(f"EPS_0 = {EPS_0:.2f}, C_POLE = {C_POLE}")
    print("\n--- Benchmark against arXiv:2607.18757 z_scan.csv (T = 1 K) ---")
    ref_cases = [
        (1e16, "GW0", 0.9736781678, 1.8889720736, -4.014475978e-6),
        (1e16, "scGW", 0.9531210114, 1.8859631657, -4.343130623e-6),
        (5.011872336273e16, "scGW", 1.0555961023, 1.8828582155, 6.327016483e-6),
        (2.511886431510e17, "scGW", 1.1473451704, 1.8746060234, 2.465947097e-5),
        (1.258925411794e18, "scGW", 1.2031442783, 1.8571177949, 7.423720223e-5),
        (1e16, "GV", None, None, None),
    ]
    for n_cm3, meth, lam_r, z_r, mu_r in ref_cases:
        t0 = time.time()
        m = PolarGWModel(n_cm3, T_K=1.0, nk=240, nq=320, lam=1e9, eps_ir=1e-12)
        ns = m.solve_normal_state(method=meth, tol=1e-7, damping=0.5)
        lam = m.solve_linearized_gap(ns, tol=1e-6)
        dt = time.time() - t0
        if lam_r is not None:
            print(
                f"n={n_cm3:.3e} {meth:4s} ({dt:4.1f}s it={ns['iters']:2d} conv={int(ns['converged'])}): "
                f"lam={lam:.6f} (ref {lam_r:.6f}, err={lam-lam_r:+.2e})  "
                f"Z={ns['Z_kF']:.5f} (ref {z_r:.5f})  mu_eff={ns['mu_eff']:.6e} (ref {mu_r:.6e})"
            )
        else:
            print(
                f"n={n_cm3:.3e} {meth:4s} ({dt:4.1f}s it={ns['iters']:2d} conv={int(ns['converged'])}): "
                f"lam={lam:.6f}  Z={ns['Z_kF']:.5f}  mu_eff={ns['mu_eff']:.6e}"
            )


if __name__ == "__main__":
    test_against_ref()
