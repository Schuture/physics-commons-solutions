"""Reusable driven-dissipative 1D Kerr resonator chain solver (M=1, d2=0 limit of coupled-LLE).

Equations (dimensionless units, kappa/2 = 1, Kerr coefficient g = 1):
    d psi_n / d tau = -(1 + i delta_n(theta)) psi_n + i |psi_n|^2 psi_n
                      + i (J_n(theta) psi_{n+1} + J_{n-1}(theta) psi_{n-1}) + F_n(theta)

Convention matches Tusnin, Tikan & Kippenberg, Phys. Rev. A 102, 023518 (2020) Eq. (2) at d2 = 0
(and Ravets et al., Phys. Rev. Lett. 134, 093801 (2025) Eq. (2) up to detuning sign and loss scaling:
here delta_n = 2(omega_n - omega_p)/kappa > sqrt(3) gives single-site bistability for F^2 > 8*sqrt(3)/9,
and J_n < 0 corresponds to H_hop = +|J_n|(|n><n+1| + h.c.), gauge-equivalent via psi_n -> (-1)^n psi_n
to standard J_n > 0 with pi-staggered pump F_n = (-1)^n F).

Contents:
    `kerr_chain.py` implements the exact fast-time-uniform (M=1, d2=0) limit of the 1D coupled-LLE
    equations, exact real-split 2N x 2N Bogoliubov-de Gennes (BdG) Jacobian (`bdg_jacobian`),
    Fukui-Hatsugai-Suzuki Chern numbers for single-domain BdG bands (`bdg_chern_numbers`),
    and the translation-quotiented hysteresis automaton (`build_branch_automaton`).
"""

from __future__ import annotations
import numpy as np
from scipy.optimize import root
from numba import njit


# ---------------------------------------------------------------------------
# Exact single-site / uniform-bulk Kerr fixed points and fold bifurcations
# ---------------------------------------------------------------------------

def single_site_folds(F: float) -> list[tuple[float, float]]:
    """Return [(delta_lo_fold, I_lo_fold), (delta_hi_fold, I_hi_fold)] for F^2 > 8*sqrt(3)/9.

    Satisfies [1 + (I - delta)^2] I = F^2 and d(F^2)/dI = 0.
    For delta < delta_lo_fold, only the HIGH branch exists (lower branch snaps UP).
    For delta > delta_hi_fold, only the LOW branch exists (upper branch snaps DOWN).
    """
    F2 = float(F) ** 2
    if F2 <= 8.0 * np.sqrt(3.0) / 9.0:
        return []
    # Let u = delta - I > 0. Fold => I = (u^2+1)/(2u) and (u^2+1)^2/(2u) = F^2.
    coeffs = np.array([1.0, 0.0, 2.0, -2.0 * F2, 1.0])
    rs = np.roots(coeffs)
    us = sorted(r.real for r in rs if abs(r.imag) < 1e-10 and r.real > 0.0)
    folds = []
    for u in us:
        I = (u * u + 1.0) / (2.0 * u)
        d = I + u
        folds.append((float(d), float(I)))
    folds.sort(key=lambda t: t[0])
    return folds


def uniform_bulk_fps(delta: float, J: float, F: float) -> list[tuple[complex, float]]:
    """Return sorted [(psi, I), ...] steady states of a uniform chain with NN coupling J.

    Satisfies -(1 + i*(delta - 2*J)) psi + i |psi|^2 psi + F = 0.
    """
    deff = float(delta) - 2.0 * float(J)
    rs = np.roots([1.0, -2.0 * deff, 1.0 + deff * deff, -float(F) ** 2])
    Is = sorted(r.real for r in rs if abs(r.imag) < 1e-10 and r.real >= 0.0)
    return [(complex(F) / (1.0 + 1j * (deff - I)), float(I)) for I in Is]


# ---------------------------------------------------------------------------
# Fast Numba RHS & RK4 integrators (OBC pinned bulk and PBC)
# ---------------------------------------------------------------------------

@njit(cache=True)
def _rhs_obc(p: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray,
             pin_l: complex, pin_r: complex, out: np.ndarray) -> None:
    N = p.shape[0]
    for n in range(N):
        pl = pin_l if n == 0 else p[n - 1]
        pr = pin_r if n == N - 1 else p[n + 1]
        Jl = J[0] if n == 0 else J[n - 1]
        Jr = J[n]
        pn = p[n]
        I = pn.real * pn.real + pn.imag * pn.imag
        out[n] = -(1.0 + 1j * d[n]) * pn + 1j * I * pn + 1j * (Jr * pr + Jl * pl) + F[n]


@njit(cache=True)
def _rhs_pbc(p: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray, out: np.ndarray) -> None:
    N = p.shape[0]
    for n in range(N):
        nm = N - 1 if n == 0 else n - 1
        np1 = 0 if n == N - 1 else n + 1
        pn = p[n]
        I = pn.real * pn.real + pn.imag * pn.imag
        out[n] = -(1.0 + 1j * d[n]) * pn + 1j * I * pn + 1j * (J[n] * p[np1] + J[nm] * p[nm]) + F[n]


@njit(cache=True)
def rk4_relax_obc(psi0: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray,
                  pin_l: complex, pin_r: complex, dt: float, steps: int,
                  tol: float = 1e-11) -> tuple[np.ndarray, float, int]:
    """Fixed-theta RK4 relaxation with pinned bulk boundaries; stops early when ||dpsi/dtau||_inf < tol."""
    N = psi0.shape[0]
    p = psi0.copy()
    k1 = np.empty(N, dtype=np.complex128)
    k2 = np.empty(N, dtype=np.complex128)
    k3 = np.empty(N, dtype=np.complex128)
    k4 = np.empty(N, dtype=np.complex128)
    tmp = np.empty(N, dtype=np.complex128)
    res = 1e9
    it = 0
    for s in range(steps):
        it = s + 1
        _rhs_obc(p, d, J, F, pin_l, pin_r, k1)
        if (s & 31) == 0:
            mx = 0.0
            for n in range(N):
                v = abs(k1[n])
                if v > mx:
                    mx = v
            res = mx
            if res < tol:
                break
        for n in range(N):
            tmp[n] = p[n] + 0.5 * dt * k1[n]
        _rhs_obc(tmp, d, J, F, pin_l, pin_r, k2)
        for n in range(N):
            tmp[n] = p[n] + 0.5 * dt * k2[n]
        _rhs_obc(tmp, d, J, F, pin_l, pin_r, k3)
        for n in range(N):
            tmp[n] = p[n] + dt * k3[n]
        _rhs_obc(tmp, d, J, F, pin_l, pin_r, k4)
        for n in range(N):
            p[n] += (dt / 6.0) * (k1[n] + 2.0 * k2[n] + 2.0 * k3[n] + k4[n])
    _rhs_obc(p, d, J, F, pin_l, pin_r, k1)
    mx = 0.0
    for n in range(N):
        v = abs(k1[n])
        if v > mx:
            mx = v
    return p, mx, it


@njit(cache=True)
def rk4_relax_pbc(psi0: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray,
                  dt: float, steps: int, tol: float = 1e-11) -> tuple[np.ndarray, float, int]:
    """Fixed-theta RK4 relaxation with periodic boundary conditions."""
    N = psi0.shape[0]
    p = psi0.copy()
    k1 = np.empty(N, dtype=np.complex128)
    k2 = np.empty(N, dtype=np.complex128)
    k3 = np.empty(N, dtype=np.complex128)
    k4 = np.empty(N, dtype=np.complex128)
    tmp = np.empty(N, dtype=np.complex128)
    it = 0
    for s in range(steps):
        it = s + 1
        _rhs_pbc(p, d, J, F, k1)
        if (s & 31) == 0:
            mx = 0.0
            for n in range(N):
                v = abs(k1[n])
                if v > mx:
                    mx = v
            if mx < tol:
                break
        for n in range(N):
            tmp[n] = p[n] + 0.5 * dt * k1[n]
        _rhs_pbc(tmp, d, J, F, k2)
        for n in range(N):
            tmp[n] = p[n] + 0.5 * dt * k2[n]
        _rhs_pbc(tmp, d, J, F, k3)
        for n in range(N):
            tmp[n] = p[n] + dt * k3[n]
        _rhs_pbc(tmp, d, J, F, k4)
        for n in range(N):
            p[n] += (dt / 6.0) * (k1[n] + 2.0 * k2[n] + 2.0 * k3[n] + k4[n])
    _rhs_pbc(p, d, J, F, k1)
    mx = 0.0
    for n in range(N):
        v = abs(k1[n])
        if v > mx:
            mx = v
    return p, mx, it


@njit(cache=True)
def _eval_chain_arrays(theta: float, N: int, d0: float, dd: float, J0: float, dJ: float,
                       F_val: float, mode: int, q: int, p_harm: int,
                       d_out: np.ndarray, J_out: np.ndarray, F_out: np.ndarray) -> None:
    """Populate delta, J, F arrays for standard models.

    mode == 0: Rice-Mele q=2:
        delta_{2j} = d0 + dd*sin(theta), delta_{2j+1} = d0 - dd*sin(theta)
        J_{2j} = J0 - dJ*cos(theta), J_{2j+1} = J0 + dJ*cos(theta), F_n = F_val
    mode == 1: AAH detuning pump (q, p_harm):
        delta_n = d0 + dd*cos(2*pi*p_harm*n/q - theta), J_n = J0, F_n = F_val
    mode == 2: Rice-Mele with shifted loop center (d_shift_J = d0_dummy? handled outside)
    mode == 3: AAH drive+detuning hybrid: delta_n = d0 + dd*cos(2*pi*p_harm*n/q - theta),
        J_n = J0 - dJ*sin(2*pi*p_harm*n/q - theta)
    """
    if mode == 0:
        st = np.sin(theta)
        ct = np.cos(theta)
        for n in range(N):
            sgn = 1.0 if (n & 1) == 0 else -1.0
            d_out[n] = d0 + dd * st * sgn
            J_out[n] = J0 - dJ * ct * sgn
            F_out[n] = F_val
    elif mode == 1:
        for n in range(N):
            d_out[n] = d0 + dd * np.cos(2.0 * np.pi * p_harm * n / q - theta)
            J_out[n] = J0
            F_out[n] = F_val
    elif mode == 3:
        for n in range(N):
            ph = 2.0 * np.pi * p_harm * n / q - theta
            d_out[n] = d0 + dd * np.cos(ph)
            J_out[n] = J0 - dJ * np.sin(ph)
            F_out[n] = F_val


@njit(cache=True)
def rk4_cycle_ode_obc(psi0: np.ndarray, N: int, d0: float, dd: float, J0: float, dJ: float,
                      F_val: float, mode: int, q: int, p_harm: int,
                      pin_l: complex, pin_r: complex,
                      omega: float, direction: float, dt: float,
                      n_cycles: int, theta0: float, I_mid: float,
                      disorder: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Continuous-time RK4 integration of dpsi/dtau = G(psi, theta(tau)) with theta(tau) = theta0 + dir*omega*tau.

    Returns (psi_end, pos_per_cycle[n_cycles+1], psi_per_cycle[n_cycles+1, N]).
    """
    T = 2.0 * np.pi / omega
    steps_per_cycle = int(np.round(T / dt))
    dt_eff = T / steps_per_cycle
    p = psi0.copy()
    d = np.empty(N, dtype=np.float64)
    J = np.empty(N, dtype=np.float64)
    F = np.empty(N, dtype=np.complex128)
    k1 = np.empty(N, dtype=np.complex128)
    k2 = np.empty(N, dtype=np.complex128)
    k3 = np.empty(N, dtype=np.complex128)
    k4 = np.empty(N, dtype=np.complex128)
    tmp = np.empty(N, dtype=np.complex128)

    pos = np.empty(n_cycles + 1, dtype=np.float64)
    snaps = np.empty((n_cycles + 1, N), dtype=np.complex128)

    def _kpos(arr):
        s = 0.0
        for n in range(N):
            In = arr[n].real * arr[n].real + arr[n].imag * arr[n].imag
            s += 0.5 * (1.0 + np.tanh((In - I_mid) / 0.3))
        return s

    pos[0] = _kpos(p)
    for n in range(N):
        snaps[0, n] = p[n]

    for c in range(n_cycles):
        for s in range(steps_per_cycle):
            th1 = theta0 + direction * omega * (c * T + s * dt_eff)
            th2 = th1 + 0.5 * direction * omega * dt_eff
            th4 = th1 + direction * omega * dt_eff

            _eval_chain_arrays(th1, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d, J, F)
            for n in range(N):
                d[n] += disorder[n]
            _rhs_obc(p, d, J, F, pin_l, pin_r, k1)

            for n in range(N):
                tmp[n] = p[n] + 0.5 * dt_eff * k1[n]
            _eval_chain_arrays(th2, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d, J, F)
            for n in range(N):
                d[n] += disorder[n]
            _rhs_obc(tmp, d, J, F, pin_l, pin_r, k2)

            for n in range(N):
                tmp[n] = p[n] + 0.5 * dt_eff * k2[n]
            _rhs_obc(tmp, d, J, F, pin_l, pin_r, k3)

            for n in range(N):
                tmp[n] = p[n] + dt_eff * k3[n]
            _eval_chain_arrays(th4, N, d0, dd, J0, dJ, F_val, mode, q, p_harm, d, J, F)
            for n in range(N):
                d[n] += disorder[n]
            _rhs_obc(tmp, d, J, F, pin_l, pin_r, k4)

            for n in range(N):
                p[n] += (dt_eff / 6.0) * (k1[n] + 2.0 * k2[n] + 2.0 * k3[n] + k4[n])
        pos[c + 1] = _kpos(p)
        for n in range(N):
            snaps[c + 1, n] = p[n]
    return p, pos, snaps


# ---------------------------------------------------------------------------
# Exact Newton-Raphson & real-split 2N x 2N non-Hermitian BdG Jacobian
# ---------------------------------------------------------------------------

def rhs_obc_np(psi: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray,
               pin_l: complex, pin_r: complex) -> np.ndarray:
    pr = np.empty_like(psi); pr[:-1] = psi[1:]; pr[-1] = pin_r
    pl = np.empty_like(psi); pl[1:] = psi[:-1]; pl[0] = pin_l
    Jl = np.empty_like(J); Jl[1:] = J[:-1]; Jl[0] = J[0]
    return -(1.0 + 1j * d) * psi + 1j * (psi.real**2 + psi.imag**2) * psi + 1j * (J * pr + Jl * pl) + F


def rhs_pbc_np(psi: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray) -> np.ndarray:
    return (-(1.0 + 1j * d) * psi + 1j * (psi.real**2 + psi.imag**2) * psi
            + 1j * (J * np.roll(psi, -1) + np.roll(J, 1) * np.roll(psi, 1)) + F)


def bdg_jacobian_real(psi: np.ndarray, d: np.ndarray, J: np.ndarray, pbc: bool = False) -> np.ndarray:
    """Exact 2N x 2N Jacobian of (Re G, Im G) w.r.t. (Re psi, Im psi)."""
    N = len(psi)
    x, y = psi.real, psi.imag
    M = np.zeros((2 * N, 2 * N), dtype=np.float64)
    idx = np.arange(N)
    # dx/dt = -x + d*y - (x^2+y^2)*y - Jr*yr - Jl*yl + Re F
    # dy/dt = -d*x - y + (x^2+y^2)*x + Jr*xr + Jl*xl + Im F
    M[idx, idx] = -1.0 - 2.0 * x * y
    M[idx, N + idx] = d - x * x - 3.0 * y * y
    M[N + idx, idx] = -d + 3.0 * x * x + y * y
    M[N + idx, N + idx] = -1.0 + 2.0 * x * y
    n_bonds = N if pbc else N - 1
    for n in range(n_bonds):
        m = (n + 1) % N
        jn = J[n]
        M[n, N + m] -= jn
        M[N + n, m] += jn
        M[m, N + n] -= jn
        M[N + m, n] += jn
    return M


def newton_steady_state(psi_guess: np.ndarray, d: np.ndarray, J: np.ndarray, F: np.ndarray,
                        pin: tuple[complex, complex] | None = None, tol: float = 1e-12) -> tuple[np.ndarray, bool, float]:
    """Solve G(psi) = 0 using exact analytic Jacobian."""
    N = len(psi_guess)
    y0 = np.concatenate([psi_guess.real, psi_guess.imag])

    def fun(y):
        p = y[:N] + 1j * y[N:]
        r = rhs_pbc_np(p, d, J, F) if pin is None else rhs_obc_np(p, d, J, F, pin[0], pin[1])
        return np.concatenate([r.real, r.imag])

    def jac(y):
        p = y[:N] + 1j * y[N:]
        return bdg_jacobian_real(p, d, J, pbc=(pin is None))

    sol = root(fun, y0, jac=jac, method='hybr', tol=tol)
    p = sol.x[:N] + 1j * sol.x[N:]
    r = rhs_pbc_np(p, d, J, F) if pin is None else rhs_obc_np(p, d, J, F, pin[0], pin[1])
    rnorm = float(np.max(np.abs(r)))
    return p, bool(rnorm < 1e-9), rnorm


def bdg_stability(psi: np.ndarray, d: np.ndarray, J: np.ndarray, pbc: bool = False) -> tuple[float, np.ndarray, np.ndarray]:
    """Return (max_Re_eig, sorted_eigs, eigenvectors) for the 2N x 2N non-Hermitian BdG Jacobian."""
    M = bdg_jacobian_real(psi, d, J, pbc=pbc)
    evals, evecs = np.linalg.eig(M)
    order = np.argsort(evals.real)[::-1]
    return float(evals[order[0]].real), evals[order], evecs[:, order]


def bdg_ipr_and_peak(evec: np.ndarray) -> tuple[float, int]:
    """Site-resolved intensity weight, IPR = sum w_n^2, and peak site index of a real-split BdG eigenvector."""
    N = len(evec) // 2
    w = np.abs(evec[:N]) ** 2 + np.abs(evec[N:]) ** 2
    s = np.sum(w)
    if s > 0:
        w = w / s
    return float(np.sum(w ** 2)), int(np.argmax(w))


def symplectic_chirality(eigs: np.ndarray, evecs: np.ndarray) -> np.ndarray:
    """Particle/hole/overdamped chirality sign(ds^2) in the sense of Villa et al. (arXiv:2406.16591).

    In complex (u, v) = (dx+i dy, dx-i dy) Bogoliubov basis, ds^2 = |u|^2 - |v|^2 = 2 Im(evec_x* evec_y).
    Wait: for oscillatory conjugate pair lambda = -1 +/- i*omega, ds^2 != 0; for real (overdamped) eigenvalues, ds^2 = 0.
    """
    N = evecs.shape[0] // 2
    out = np.zeros(len(eigs), dtype=int)
    for k in range(len(eigs)):
        if abs(eigs[k].imag) < 1e-8:
            out[k] = 0
        else:
            vx = evecs[:N, k]
            vy = evecs[N:, k]
            s = float(np.sum((np.conj(vx) * vy).imag))
            out[k] = 1 if s > 0 else (-1 if s < 0 else 0)
    return out


# ---------------------------------------------------------------------------
# Single-domain BdG Chern numbers (Fukui-Hatsugai-Suzuki, symplectic metric)
# ---------------------------------------------------------------------------

def bdg_chern_numbers(d_unit_fn, J_unit_fn, q: int, F_val: float,
                      high_branch: bool = True, Nk: int = 31, Nth: int = 31) -> tuple[np.ndarray, float]:
    """Compute Fukui-Hatsugai-Suzuki Chern numbers for the q particle (positive-symplectic-norm)
    single-domain Bogoliubov bands of a q-site periodic driven-dissipative Kerr chain.

    Solves the q-site periodic steady state psi^(s)(theta) along theta in [0, 2*pi), constructs
    the 2q x 2q Hermitian Bogoliubov-de Gennes Hamiltonian H_BdG(k, theta) in the (u_k, v_k) basis
    (with metric sigma_z = diag(I_q, -I_q)), and integrates the symplectic Berry curvature over (k, theta).
    Returns (chern_array_of_len_q, min_gap_between_particle_bands).
    """
    sig_z = np.diag(np.concatenate([np.ones(q), -np.ones(q)]))
    thetas = np.linspace(0.0, 2.0 * np.pi, Nth, endpoint=False)
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)

    # Periodic steady states psi^(s)(theta) on q-site unit cell
    psis = []
    d0 = np.asarray(d_unit_fn(0.0), dtype=np.float64)
    J0 = np.asarray(J_unit_fn(0.0), dtype=np.float64)
    fps = uniform_bulk_fps(float(np.mean(d0)), float(np.mean(J0)), F_val)
    p_init = fps[-1][0] if high_branch else fps[0][0]
    p_cur = np.full(q, p_init, dtype=np.complex128)
    for th in thetas:
        d = np.asarray(d_unit_fn(th), dtype=np.float64)
        J = np.asarray(J_unit_fn(th), dtype=np.float64)
        F = np.full(q, F_val, dtype=np.complex128)
        p_cur, ok, _ = newton_steady_state(p_cur, d, J, F, pin=None)
        if not ok:
            # fallback: relax
            p_cur, _, _ = rk4_relax_pbc(p_cur, d, J, F, 0.05, 8000, 1e-11)
        psis.append(p_cur.copy())

    # Diagonalize Hermitian part sigma_z H_BdG(k, theta) (para-unitary symplectic eigensystem,
    # matching Peano et al. 2016 / Ravets et al. 2025 Ref. [41] & [42]).
    # Note: d/dtau (dpsi, dpsi*)^T = -i sigma_z H_BdG (dpsi, dpsi*)^T - (dpsi, dpsi*)^T
    # where H_BdG = [[h_k, Delta], [Delta^*, h_{-k}^*]], h_k = diag(delta - 2|psi|^2) - J(k), Delta = diag(-psi^2).
    vecs = np.zeros((Nk, Nth, q, 2 * q), dtype=np.complex128)
    evals_p = np.zeros((Nk, Nth, q), dtype=np.float64)

    for it, th in enumerate(thetas):
        d = np.asarray(d_unit_fn(th), dtype=np.float64)
        J = np.asarray(J_unit_fn(th), dtype=np.float64)
        p = psis[it]
        I = np.abs(p) ** 2
        Delta = np.diag(-(p ** 2))
        for ik, k in enumerate(ks):
            # Build q x q Bloch coupling matrix J(k)
            Jk = np.zeros((q, q), dtype=np.complex128)
            if q == 1:
                Jk[0, 0] = 2.0 * J[0] * np.cos(k)
            else:
                for n in range(q):
                    if n < q - 1:
                        Jk[n, n + 1] += J[n]
                        Jk[n + 1, n] += J[n]
                    else:
                        Jk[q - 1, 0] += J[q - 1] * np.exp(1j * k)
                        Jk[0, q - 1] += J[q - 1] * np.exp(-1j * k)
            hk = np.diag(d - 2.0 * I) - Jk
            hmk_c = np.diag(d - 2.0 * I) - np.conj(Jk.T)  # for q, real J => J_{-k}^* = J_k
            # Wait: J_{-k} = J_k^*, so (J_{-k})^* = J_k!
            Jk_minus_conj = np.zeros((q, q), dtype=np.complex128)
            if q == 1:
                Jk_minus_conj[0, 0] = 2.0 * J[0] * np.cos(k)
            else:
                for n in range(q):
                    if n < q - 1:
                        Jk_minus_conj[n, n + 1] += J[n]
                        Jk_minus_conj[n + 1, n] += J[n]
                    else:
                        Jk_minus_conj[q - 1, 0] += J[q - 1] * np.exp(1j * k)
                        Jk_minus_conj[0, q - 1] += J[q - 1] * np.exp(-1j * k)
            hmk_c = np.diag(d - 2.0 * I) - Jk_minus_conj
            # Effective Bogoliubov generator D = sigma_z @ H_BdG
            Hbdg = np.block([[hk, Delta], [np.conj(Delta), hmk_c]])
            D = sig_z @ Hbdg
            ev, evec = np.linalg.eig(D)
            # Filter particle bands by positive symplectic norm v^H sigma_z v > 0
            norms = np.real(np.sum(np.conj(evec) * (sig_z @ evec), axis=0))
            pos_idx = np.where(norms > 0)[0]
            if len(pos_idx) != q:
                # Fallback if near instability: take top q by symplectic norm
                pos_idx = np.argsort(norms)[-q:]
            pos_idx = pos_idx[np.argsort(ev[pos_idx].real)]
            for b, j in enumerate(pos_idx):
                v = evec[:, j]
                nrm_sq = abs(norms[j])
                if nrm_sq < 1e-10:
                    return np.full(q, np.nan), 0.0
                vecs[ik, it, b, :] = v / np.sqrt(nrm_sq)
                evals_p[ik, it, b] = ev[j].real

    # Minimum direct gap between adjacent particle bands
    min_gap = float('inf')
    if q > 1:
        for b in range(q - 1):
            g = float(np.min(evals_p[:, :, b + 1] - evals_p[:, :, b]))
            if g < min_gap:
                min_gap = g
    else:
        min_gap = 0.0

    # Fukui-Hatsugai-Suzuki symplectic plaquette curvature
    def s_ip(v1, v2):
        return complex(np.vdot(v1, sig_z @ v2))

    cherns = np.zeros(q, dtype=np.float64)
    for b in range(q):
        flux = 0.0
        for ik in range(Nk):
            ik1 = (ik + 1) % Nk
            for it in range(Nth):
                it1 = (it + 1) % Nth
                u00 = vecs[ik, it, b]
                u10 = vecs[ik1, it, b]
                u11 = vecs[ik1, it1, b]
                u01 = vecs[ik, it1, b]
                U1 = s_ip(u00, u10)
                U2 = s_ip(u10, u11)
                U3 = s_ip(u11, u01)
                U4 = s_ip(u01, u00)
                p_val = U1 * U2 * U3 * U4
                flux += np.angle(p_val)
        cherns[b] = flux / (2.0 * np.pi)
    return cherns, min_gap
