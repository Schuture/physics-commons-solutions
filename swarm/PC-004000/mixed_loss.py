"""Two real, equally weighted branches after vacuum attenuation.

See bounds.md for the operator reduction, enclosures, and parity formula.
A and B are twice the two within-branch variances.  All log negativities
are in bits.  Functions taking 'loss' use the intensity loss directly.
"""
from dataclasses import dataclass, field
from math import (ceil, cos, exp, expm1, fsum, hypot, log, log1p, pi, sin,
                  sinh, sqrt, tan)

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.special import roots_legendre

LN2 = log(2.0)


@dataclass(frozen=True)
class Branch:
    """Lab amplitude b >= 0, squeezing r >= 0, intensity loss in [0,1]."""
    b: float
    r: float
    loss: float
    s: float = field(init=False)
    A: float = field(init=False)
    B: float = field(init=False)
    nu: float = field(init=False)
    a: float = field(init=False)
    v: float = field(init=False)
    h: float = field(init=False)
    d: float = field(init=False)
    q: float = field(init=False)
    w: float = field(init=False)

    def __post_init__(self):
        if not (0 <= self.loss <= 1 and self.b >= 0 and self.r >= 0):
            raise ValueError("need 0 <= loss <= 1, b >= 0 and r >= 0")
        l, eta = self.loss, 1.0 - self.loss
        s = exp(-self.r)
        A, C = eta*s*s + l, eta + l*s*s
        B = C/(s*s)
        nu = hypot(1.0, 2*sqrt(eta*l)*sinh(self.r))
        a = sqrt(2*eta)*self.b
        v = a/C
        h = 2*l*self.b**2/C
        # d and q are the parameters of the displaced-parity vector.
        # w is the relative shift *after* the unitary on the partial transpose.
        for key, val in dict(s=s, A=A, B=B, nu=nu, a=a, v=v, h=h,
                             d=a/sqrt(A), q=v*sqrt(B), w=(a+v)/sqrt(A)).items():
            object.__setattr__(self, key, val)

    @classmethod
    def fixed_delta(cls, delta, r, loss):
        return cls(delta*exp(-r), r, loss)


def gaussian_bounds(state):
    """Analytic lower/upper bounds on E_N. No quadrature or Fock cutoff.

    The small differences of exponentials use expm1. The algebraic
    simplification for z_upper-h avoids A-1/B near a pure state.
    """
    u = state
    dz = max(0.0, u.w**2 - u.h)
    delta = exp(-2*u.h) * (-expm1(-2*dz))
    lo = 0.5*log1p(delta)/LN2
    if u.loss == 0 or u.r == 0 or u.loss == 1:
        # For a pure within-branch optical state the decomposition into
        # translates has zero classical variance. Use the triangle bound.
        increment = exp(-u.h) if u.w else 0.0
    else:
        dz_u = 8*u.b**2/(u.loss*(-expm1(-2*u.r))**2)
        increment = exp(-u.h) * (-expm1(-dz_u))
    return lo, log1p(increment)/LN2


def _tail_parameters(nbar, alpha, tol, levels=None):
    """Exponential moment bound on the displaced thermal photon tail.

    Choose one test point t>1 among a few admissible ones. Each individual
    choice gives an upper bound.  The requested tol is in trace norm.
    """
    candidates = [1.05, 1.2, 1.5, 2., 3., 5., 10., 30., 100., 500., 2000.]
    if nbar > 0:
        candidates.extend(1.0+j/nbar for j in (.25, .5, .7, .8, .9, .95, .98, .99, .995))
    target = 2*log(tol/3)
    vals = []
    for t in candidates:
        c = 1.0 - nbar*(t-1)
        if c > 0 and t > 1:
            log_g = alpha**2*(t-1)/c - log(c)
            m = levels if levels is not None else max(2, ceil((log_g-target)/log(t)))
            vals.append((m, log_g-m*log(t), t))
    m, log_tail, t = min(vals)
    return m, min(0.0, log_tail), t


def thermal_en(nu, w, h, levels=None, tol=1e-11):
    """Evaluate the partial transpose in the oscillator basis of a branch.

    For normalized position X the centered optical covariance is
    diag(1,nu**2)/2. The diagonal blocks are translated by +/- w in X.
    The off-diagonal block has visibility exp(-h).  Parity gives two
    real symmetric matrices half the dimension of the full matrix.
    """
    nbar = (nu-1)/2
    t = nbar/(1+nbar)
    alpha = sqrt(0.5*nu)*w
    m, log_p, moment_t = _tail_parameters(nbar, alpha, tol, levels)
    if m > 3000:
        raise ValueError("Large thermal cutoff. Use gaussian_bounds for a highly mixed branch.")
    # Generating function for <j|D(alpha) T D(alpha)^dag|k>/sqrt(j! k!).
    # All entries in the recurrence are nonnegative for real alpha >= 0.
    u = alpha/(1+nbar)
    idx = np.arange(m)
    rt = np.sqrt(idx[1:])
    mat = np.empty((m, m))
    mat[0, 0] = exp(-alpha*u)/(1+nbar)
    mat[0, 1:] = mat[0, 0]*np.cumprod(u/rt)
    for j, den in enumerate(rt):
        mat[j+1] = (u/den)*mat[j]
        mat[j+1, 1:] += (t/den)*rt*mat[j, :-1]
    trace_keep = float(np.trace(mat))
    parity = exp(-h)*(-t)**idx/(1+nbar)
    mat[idx, idx] += parity
    ev_plus = eigvalsh(mat, check_finite=False)
    mat[idx, idx] -= 2*parity
    ev_minus = eigvalsh(mat, check_finite=False)
    # The eigenvalues of the actual blocks are half these eigenvalues.
    # 1 + twice the negative mass gives the full-state norm from below.
    extra = -fsum(float(v) for v in np.r_[ev_plus, ev_minus] if v < 0)
    err = 2*exp(log_p/2) + exp(-h)*t**m
    return dict(E_N=log1p(extra)/LN2, levels=int(m), trace=trace_keep,
                min_eig_pt=float(min(ev_plus[0], ev_minus[0])/2),
                moment_t=moment_t, tail_bound=exp(log_p),
                truncation_bound_EN=log1p(err/(1+extra))/LN2)


def complex_thermal_en(b_r, b_i, r, loss, levels=None, tol=1e-11):
    """Exact unitary thermal-basis log-negativity for symmetric complex branches
    |+b, r>, |-b, r> with b = b_r + i*b_i under intensity loss (bounds.md Sec. 1).
    """
    eta = 1.0 - loss
    s2 = exp(-2.0 * r)
    A = eta * s2 + loss
    C = eta + loss * s2
    B = C / s2
    nu = hypot(1.0, 2.0 * sqrt(eta * loss) * sinh(r))
    h_c = 2.0 * loss * (b_r * b_r / C + s2 * b_i * b_i / A)
    Lx = sqrt(2.0 * eta) * b_r * (1.0 + 1.0 / C)
    Lp = sqrt(2.0 * eta) * b_i * (1.0 + s2 / A)
    w_eff = hypot(Lx / sqrt(A), Lp / sqrt(B))
    return thermal_en(nu, w_eff, h_c, levels=levels, tol=tol)


def log_negativity(state, levels=None, tol=1e-11):
    """Return a numerical E_N with its method. No under-resolved grid.

    A midpoint is used only for a narrow analytic bracket. E_N_lower
    and E_N_upper enclose the value up to floating-point roundoff.
    """
    a, b = gaussian_bounds(state)
    if levels is None and state.nu > 45:
        # Never allocate a very large dense eigensystem by default. For
        # general parameter choices a wide bracket is inconclusive.
        if b-a > 5e-5*max(b, 1e-300):
            return dict(method="Gaussian bounds (wide interval)", E_N=None,
                        E_N_lower=a, E_N_upper=b)
        return dict(method="Gaussian bounds (midpoint)", E_N=(a+b)/2,
                    E_N_lower=a, E_N_upper=b)
    ans = thermal_en(state.nu, state.w, state.h, levels=levels, tol=tol)
    value, err = ans["E_N"], ans["truncation_bound_EN"]
    if value > b+1e-11 or value+err < a-1e-11:
        raise ArithmeticError("thermal result outside Gaussian bounds")
    return dict(method="thermal basis", E_N_lower=value, E_N_upper=value+err, **ans)


def _kernel_parameters(b1, b2, r, eta):
    """Stable square completion for arbitrary complex displacements."""
    ell, c, s2 = 1-eta, sqrt(eta), exp(-2*r)
    A = eta*s2 + ell
    C = eta + ell*s2
    B = C/s2
    x, p = (b1+b2).real/sqrt(2), (b1+b2).imag/sqrt(2)
    dx, dp = (b1-b2).real/sqrt(2), (b1-b2).imag/sqrt(2)
    damp = ell*(dx**2/C + s2*dp**2/A)
    phase = 2*dp*ell*x/A - x*dp - dx*p
    return A, B, c*x, c*dx/C, damp, phase, 2*dp*s2*c/A, 2*p*c


def loss_kernel_x(xs, b1, b2, r, eta):
    """<x | L_eta(|b1,r><b2,r|) | x'> in mean/difference coordinates."""
    A, B, y0, z0, damp, phase, py, pz = _kernel_parameters(b1, b2, r, eta)
    y = (xs[:, None]+xs[None, :])/2
    z = (xs[:, None]-xs[None, :])/2
    val = np.exp(-(y-y0)**2/A - B*(z-z0)**2 - damp)/sqrt(pi*A)
    if py == pz == phase == 0:
        return val
    return val*np.exp(1j*(phase+py*y+pz*z))


def exact_displaced_parity(b_meas, b1, b2, r, eta):
    """Integrate K(x0+z, x0-z) exp(-2 i p0 z) dz for displaced parity."""
    A, B, y0, z0, damp, phase, py, pz = _kernel_parameters(b1, b2, r, eta)
    x0, p0 = sqrt(2)*b_meas.real, sqrt(2)*b_meas.imag
    dp = pz - 2*p0
    return np.exp(-(x0-y0)**2/A - dp**2/(4*B) - damp
                  + 1j*(phase+py*x0+dp*z0))/sqrt(A*B)


def bipartite_log_neg(coeffs, betas, r, eta, N_x=None, n_sig=5.5):
    """With explicit N_x, run a position-grid diagnostic, as in the original.

    The default for the symmetric real two-branch study is the converged
    thermal/enclosure calculation. Explicit grids need refinement in BOTH
    N_x and n_sig. The old unnormalized, clipped value is recorded ONLY as
    'legacy_clipped' to demonstrate the problem with a coarse grid.
    """
    coeffs = np.array(coeffs, dtype=complex, copy=True)
    if len(coeffs) != len(betas) or not np.linalg.norm(coeffs):
        raise ValueError("need paired amplitudes and displacements, nonzero norm")
    coeffs /= np.linalg.norm(coeffs)
    sym = (len(coeffs) == 2 and coeffs[0] == coeffs[1] and
           betas[0] == -betas[1] and betas[0].imag == 0 and r >= 0)
    if N_x is None:
        if not sym:
            raise ValueError("specify and refine N_x for a general input")
        state = Branch(abs(betas[0]), r, 1.0-eta)
        ans = log_negativity(state)
        # The optical marginal is (T_a + T_-a)/2. Gaussian integration
        # gives Tr(T_a T_-a) = exp(-2 a^2/A)/nu.
        ans["gamma_L"] = (1+exp(-2*state.d**2))/(2*state.nu)
        if "trace" not in ans:
            # Analytic bounds have no finite matrix or eigenvalue estimate.
            ans.update(trace=1., min_eig_pt=None)
        return ans
    xs, w = roots_legendre(N_x)
    centers = np.array([sqrt(2*eta)*b.real for b in betas])
    sig = sqrt((eta*exp(-2*r)+(1-eta))/2)
    half = 0.5*np.ptp(centers)+n_sig*sig
    xs = half*xs+0.5*(centers.min()+centers.max())
    sw = np.sqrt(half*w)

    def block(i, j):
        k = loss_kernel_x(xs, betas[i], betas[j], r, eta)
        return sw[:, None]*k*sw[None, :]

    if sym:
        # Original unshifted kernel. The symmetry combines parity in x
        # with a branch swap and avoids a dense 2N by 2N eigensystem.
        d = 0.5*block(0, 0)
        c = 0.5*block(1, 0)[:, ::-1]
        ev = np.r_[eigvalsh(d+c), eigvalsh(d-c)]
        reduced = d+d[::-1, ::-1]
    else:
        m = len(coeffs)
        pt = np.block([[coeffs[j]*coeffs[i].conjugate()*block(j, i)
                        for j in range(m)] for i in range(m)])
        ev = eigvalsh((pt+pt.conj().T)/2)
        reduced = sum(abs(coeffs[i])**2*block(i, i) for i in range(m))
    trace = float(np.trace(reduced).real)
    extra = -2*float(ev[ev < 0].sum())
    return dict(N_x=int(N_x), n_sig=n_sig, trace=trace,
                method="position grid diagnostic, requires refinement",
                E_N=log1p(extra/trace)/LN2, min_eig_pt=float(np.min(ev)),
                gamma_L=float(np.sum(np.abs(reduced)**2)/trace**2),
                legacy_clipped=log(max(1.0, float(np.sum(np.abs(ev)))))/LN2)


def parity_vector(state, x, p):
    """Pauli-parity correlations at x0=x sqrt(A), p0=p sqrt(B)."""
    d, q = state.d, state.q
    a = exp(-x*x-p*p-state.h)/state.nu
    z = exp(-p*p)*(exp(-(x-d)**2) - exp(-(x+d)**2))/(2*state.nu)
    return np.array([a*cos(2*q*p), a*sin(2*q*p), z])


def chsh_at(state, settings):
    x0, p0, x1, p1 = settings
    a, b = parity_vector(state, x0, p0), parity_vector(state, x1, p1)
    return float(np.linalg.norm(a+b)+np.linalg.norm(a-b))


def phase_setting(q):
    """Symmetric parity settings (0, +/- p) in scaled variables.

    Solve in the phase variable u = 2*q*p in [0, pi/4], where
    u = 2*q^2 * tan(pi/4 - u) has no cancellation near u = pi/4.
    """
    if q == 0:
        return 0.0
    q2 = q * q
    u = brentq(lambda t: t - 2.0 * q2 * tan(pi / 4.0 - t), 0.0, pi / 4.0,
               xtol=1e-15)
    return u / (2.0 * q)


def phase_chsh(state):
    p = phase_setting(state.q)
    return 2*exp(-state.h-p*p)*(cos(2*state.q*p)+sin(2*state.q*p))/state.nu


def z_only(state):
    """Optimize the actual single-axis Bell value, including the optical settings."""
    d = state.d
    if d == 0:
        return 0.0
    return -minimize_scalar(lambda x: -exp(-(x-d)**2)*(-expm1(-4*x*d))/state.nu,
                            bounds=(0, d+2), method="bounded",
                            options={"xatol": 1e-12}).fun


def optimize_chsh_2branch(delta_sq, r, eta):
    """Numerical parity search with dimensionless settings, in the original API."""
    return optimize_parity(Branch.fixed_delta(delta_sq, r, 1-eta))


def optimize_parity(a):
    """Take intensity loss directly from the state, even for small loss."""
    p = phase_setting(a.q)
    settings = (0., p, 0., -p)
    best = chsh_at(a, settings)
    for start in [(p, 0., -p, 0.), (0.15, 0.22, -0.2, -0.08),
                  (0., 0., a.d, 0.2), (0.3, 0.1, 0.04, -0.4)]:
        result = minimize(lambda xx: -chsh_at(a, xx), start, method="BFGS",
                          options={"gtol": 5e-8, "maxiter": 300})
        if -result.fun > best+1e-13:
            best, settings = float(-result.fun), result.x
    scales = np.array([sqrt(a.A), sqrt(a.B)]*2)
    return dict(B_CHSH_opt=best, B_sigz_only=z_only(a),
                opt_params=(scales*settings).tolist(), scaled_settings=list(settings))


def duan_simon_2branch(delta_sq, r, eta):
    """Optimized qubit–quadrature product witness (name kept for compatibility)."""
    return quadrature_witness(Branch.fixed_delta(delta_sq, r, 1-eta))


def quadrature_witness(u):
    """Use branch covariance and the matter–momentum correlation."""
    delta_sq = exp(u.r)*u.b
    cpy = sqrt(2*(1-u.loss))*exp(u.r)*delta_sq*exp(-2*delta_sq**2)
    vx = 0.5*u.A
    vp = 0.5*u.B - cpy**2
    return dict(M_CVQ=4*vx*vp, VX_cond=vx, VP_cond=vp, CPy=cpy)
