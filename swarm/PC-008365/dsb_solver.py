"""
Production Dynamic Schwinger Boson (DSB) + Bethe-Salpeter (BS) + 2D BKT phase-stiffness
solver for the two-component bilayer t-V-U-J model of Ruddlesden-Popper bilayer nickelates.

Equations solved:
  - Self-consistent DSB Green's functions & self-energies:
      Wang, Yuan & Yang, arXiv:2606.04821v2 (2026), Eqs. (S8)-(S10) [finite U],
      and Wang & Yang, PRB 111, 014512 (2025) [arXiv:2408.09774v3], Eqs. (5)-(7) [U -> inf].
      (Note: fixed sign typo in Eq. (S9) Sigma_zeta: uses G_b(iw_n - iw_m) => -2V^2 G_c(tau) G_b(tau),
      verified to satisfy exact particle-hole symmetry and bosonic/fermionic causality.)
  - Bethe-Salpeter interlayer spin-singlet Cooper instability (even-frequency anisotropic s^pm):
      Eqs. (S11)-(S15) of arXiv:2606.04821v2 / Eqs. (8)-(9) of arXiv:2408.09774v3.
  - 2D bilayer superfluid stiffness rho_s(T) & BKT transition temperature T_BKT:
      Nambu-Gor'kov current-current bubble (diamagnetic + paramagnetic with Ward-identity vertex)
      and Nelson-Kosterlitz jump criterion T_BKT = (pi / 2) * rho_s(T_BKT).
"""
from __future__ import annotations
import math
from functools import cache
import numpy as np
from scipy.optimize import brentq


KB_EV_PER_K = 8.617333262e-5  # exact SI/eV Boltzmann constant
EV_TO_K = 1.0 / KB_EV_PER_K    # 11604.51812 K / eV


def make_kgrid(nk: int, t: float = 1.0, t2: float = 0.0, t3: float = 0.0) -> dict:
    """Build 2D square-lattice k-grid (quarter BZ, C4v symmetry) and derivatives."""
    k = (np.arange(nk) + 0.5) * np.pi / nk
    kx, ky = np.meshgrid(k, k, indexing='ij')
    cx, cy = np.cos(kx), np.cos(ky)
    c2x, c2y = np.cos(2.0 * kx), np.cos(2.0 * ky)
    eps0 = -2.0 * t * (cx + cy) - 4.0 * t2 * (cx * cy) - 2.0 * t3 * (c2x + c2y)
    xi = cx - cy
    xi2 = xi * xi
    xi4 = xi2 * xi2
    vx = 2.0 * t * np.sin(kx) + 4.0 * t2 * np.sin(kx) * cy + 4.0 * t3 * np.sin(2.0 * kx)
    txx = 2.0 * t * cx + 4.0 * t2 * cx * cy + 8.0 * t3 * np.cos(2.0 * kx)
    # Exact kx <-> ky folded grid for quantities depending only on (eps0, xi^2, xi^4)
    ii, jj = np.triu_indices(nk)
    mult = np.where(ii == jj, 1.0, 2.0)
    w_f = mult / float(nk * nk)
    return {
        'eps0': eps0.ravel(),
        'xi': xi.ravel(),
        'xi2': xi2.ravel(),
        'xi4': xi4.ravel(),
        'vx': vx.ravel(),
        'txx': txx.ravel(),
        'dxi_dkx': (-np.sin(kx)).ravel(),
        'd2xi_dkx2': (-cx).ravel(),
        'eps0_f': eps0[ii, jj].ravel(),
        'xi2_f': xi2[ii, jj].ravel(),
        'xi4_f': xi4[ii, jj].ravel(),
        'w_f': w_f.ravel(),
        'nk': nk,
    }


def mu_for_nc(kgrid: dict, nc_target: float, T: float = 0.01) -> float:
    """Find chemical potential mu giving bare d_{x^2-y^2} filling nc_target (both spins)."""
    eps0 = kgrid['eps0']
    lo, hi = float(eps0.min()) - 2.0, float(eps0.max()) + 2.0
    def f(mu):
        return 2.0 * float(np.mean(1.0 / (np.exp(np.clip((eps0 - mu) / T, -500.0, 500.0)) + 1.0))) - nc_target
    return float(brentq(f, lo, hi, xtol=1e-10))


def fft_f_iw_to_tau_mid(g_iw: np.ndarray, beta: float, tail1: float = 0.0, c_pole: float = 0.0) -> np.ndarray:
    """Fermionic G(iw_n) [n=0..N-1] -> G(tau_j) at midpoints (j+0.5)*beta/(2N)."""
    N = len(g_iw)
    M = 2 * N
    wn = (2.0 * np.arange(N) + 1.0) * np.pi / beta
    dg_pos = g_iw - tail1 / (1j * wn - c_pole) if tail1 != 0.0 else g_iw
    dg_full = np.empty(M, dtype=np.complex128)
    dg_full[:N] = dg_pos
    dg_full[N:] = np.conj(dg_pos[::-1])
    n_idx = np.empty(M, dtype=np.float64)
    n_idx[:N] = np.arange(N)
    n_idx[N:] = np.arange(-N, 0)
    spec = dg_full * np.exp(-1j * np.pi * n_idx / M)
    phase_j = np.exp(-1j * np.pi * (np.arange(M) + 0.5) / M)
    g_tau = np.real(phase_j * np.fft.fft(spec)) / beta
    if tail1 != 0.0:
        tau = (np.arange(M) + 0.5) * (beta / M)
        if c_pole >= 0.0:
            g_tau += -tail1 * np.exp(-c_pole * tau) / (1.0 + np.exp(-c_pole * beta))
        else:
            g_tau += -tail1 * np.exp(c_pole * (beta - tau)) / (1.0 + np.exp(c_pole * beta))
    return g_tau


def fft_f_tau_mid_to_iw(g_tau: np.ndarray, beta: float, N_out: int) -> np.ndarray:
    """Real fermionic G(tau_j) at midpoints -> G(iw_n), n=0..N_out-1."""
    M = len(g_tau)
    dt = beta / M
    arr = g_tau.astype(np.complex128) * np.exp(1j * np.pi * (np.arange(M) + 0.5) / M)
    spec = dt * M * np.fft.ifft(arr)[:N_out]
    return spec * np.exp(1j * np.pi * np.arange(N_out) / M)


def fft_b_iw_to_tau_mid(g_iw: np.ndarray, beta: float, tail1: float = 0.0, c_pole: float = 1.0) -> np.ndarray:
    """Bosonic G(iv_n) [n=0..N-1] -> G(tau_j) at midpoints (j+0.5)*beta/(2N)."""
    N = len(g_iw)
    M = 2 * N
    vn = 2.0 * np.pi * np.arange(N) / beta
    dg_pos = g_iw - tail1 / (1j * vn - c_pole) if tail1 != 0.0 else g_iw
    dg_full = np.zeros(M, dtype=np.complex128)
    dg_full[:N] = dg_pos
    dg_full[N + 1:] = np.conj(dg_pos[1:][::-1])
    n_idx = np.empty(M, dtype=np.float64)
    n_idx[:N] = np.arange(N)
    n_idx[N:] = np.arange(-N, 0)
    spec = dg_full * np.exp(-1j * np.pi * n_idx / M)
    g_tau = np.real(np.fft.fft(spec)) / beta
    if tail1 != 0.0:
        tau = (np.arange(M) + 0.5) * (beta / M)
        if c_pole > 0.0:
            g_tau += -tail1 * np.exp(-c_pole * tau) / (1.0 - np.exp(-c_pole * beta))
        else:
            g_tau += tail1 * np.exp(-c_pole * (tau - beta)) / (1.0 - np.exp(c_pole * beta))
    return g_tau


def fft_b_tau_mid_to_iw(g_tau: np.ndarray, beta: float, N_out: int) -> np.ndarray:
    """Real bosonic G(tau_j) at midpoints -> G(iv_n), n=0..N_out-1."""
    M = len(g_tau)
    dt = beta / M
    spec = dt * M * np.fft.ifft(g_tau.astype(np.complex128))[:N_out]
    return spec * np.exp(1j * np.pi * np.arange(N_out) / M)


def _bose(e: float, beta: float) -> float:
    return float(1.0 / np.expm1(np.clip(beta * e, 1e-12, 500.0)))


def _fermion_occupation(wn: np.ndarray, beta: float, sigma: np.ndarray):
    """Cache the frequency-only terms across the nested multiplier solves.

    Re[1/(iw-e-Sigma)] = x / (x^2 + y^2), x = -e - Re Sigma,
    y = w - Im Sigma. Subtract the same pole with c=e+Re Sigma[-1].
    """
    wn2 = wn * wn
    y2 = (wn - sigma.imag) ** 2
    neg_re = -sigma.real
    tail = float(sigma[-1].real)

    def occupation(e):
        x = neg_re - e
        c = e + tail
        f = 1.0 / (math.exp(min(500., max(-500., beta * c))) + 1.0)
        return f + (2.0 / beta) * float((x / (x*x + y2) + c / (wn2 + c*c)).sum())

    return occupation


def _sum_b_nb(g_iw: np.ndarray, beta: float, c_pole: float) -> float:
    vn = 2.0 * np.pi * np.arange(len(g_iw)) / beta
    diff = np.real(g_iw - 1.0 / (1j * vn - c_pole))
    return _bose(c_pole, beta) - (diff[0] + 2.0 * float(np.sum(diff[1:]))) / beta


def _sum_b_pair(denom_iw: np.ndarray, beta: float, lam_eff: float, Delta: float,
                vn2: np.ndarray) -> float:
    E2 = max(lam_eff * lam_eff - Delta * Delta, 1e-10)
    E = np.sqrt(E2)
    free_sum = (1.0 / np.tanh(min(500., max(1e-12, 0.5 * beta * E)))) / (2.0 * E)
    diff = (1.0 / denom_iw) - 1.0 / (vn2 + E2)
    return free_sum + (diff[0] + 2.0 * float(diff[1:].sum())) / beta


def choose_N_freq(T: float, energy_scale: float = 1.0, min_N: int = 256, max_N: int = 2048) -> int:
    """Ensure Matsubara cutoff Omega_max = (2*N)*pi*T >= 16*energy_scale, power of 2."""
    need = int(np.ceil(16.0 * energy_scale / (2.0 * np.pi * T)))
    N = min_N
    while N < need and N < max_N:
        N *= 2
    return N


def solve_dsb(
    T: float,
    V: float,
    J: float,
    U: float | None = 7.0,
    delta_d: float | None = None,
    mu: float = -1.44,
    kgrid: dict | None = None,
    t: float = 1.0,
    t2: float = 0.0,
    t3: float = 0.0,
    nk: int = 24,
    N_freq: int | None = None,
    max_iter: int = 220,
    tol: float = 1e-6,
    mix: float = 0.35,
    init_state: dict | None = None,
    force_normal: bool = False,
    M_win: int = 64,
    M_sum: int = 256,
) -> dict:
    """Solve DSB Eqs. (S8)-(S10) and Bethe-Salpeter kernel Eqs. (S13)-(S15)."""
    beta = 1.0 / T
    if kgrid is None:
        kgrid = make_kgrid(nk, t=t, t2=t2, t3=t3)
    finite_U = (U is not None) and (U < 1e5)
    if N_freq is None:
        esc = max(abs(t), abs(V), abs(J), (abs(U) if finite_U else 0.0) * 0.5)
        N_freq = choose_N_freq(T, esc, min_N=256, max_N=1024)
    V2 = V * V

    wn = (2.0 * np.arange(N_freq) + 1.0) * np.pi / beta
    vn = 2.0 * np.pi * np.arange(N_freq) / beta
    vn2 = vn * vn
    eps_k = kgrid['eps0_f'] - mu
    xi2_k = kgrid['xi2_f']
    xi4_k = kgrid['xi4_f']
    w_k = kgrid['w_f']
    w_xi2_k = w_k * xi2_k
    w_xi4_k = w_k * xi4_k
    t_c = float(np.sum(w_xi2_k))

    if init_state is not None and len(init_state['Sig_c']) == N_freq:
        Sig_c = init_state['Sig_c'].copy()
        Sig_chi = init_state['Sig_chi'].copy()
        Sig_zeta = init_state['Sig_zeta'].copy() if finite_U else np.zeros(N_freq, dtype=np.complex128)
        Sig_b = init_state['Sig_b'].copy()
        lam = float(init_state['lam'])
        mu_p = float(init_state['mu_p']) if (delta_d is not None) else 0.0
        Delta = 0.0 if force_normal else float(init_state['Delta'])
    else:
        Sig_c = np.zeros(N_freq, dtype=np.complex128)
        Sig_chi = np.zeros(N_freq, dtype=np.complex128)
        Sig_zeta = np.zeros(N_freq, dtype=np.complex128)
        Sig_b = np.zeros(N_freq, dtype=np.complex128)
        Delta = (0.5 * J * max(1.0 - abs(delta_d or 0.0), 0.1)) if (J > 0.03 and not force_normal) else 0.0
        lam = max(0.5 * J + 0.15, 2.0 * T, Delta + 0.05)
        mu_p = 0.0 if delta_d is None else (0.5 * U if finite_U else 0.0)

    def eval_greens(sc, sch, sz, sb, l_, mp_, D_):
        G_bar_c = np.empty(N_freq, dtype=np.complex128)
        for i0 in range(0, N_freq, 128):
            i1 = min(N_freq, i0 + 128)
            den = 1j * wn[i0:i1, None] - eps_k[None, :] - sc[i0:i1, None] * xi2_k[None, :]
            G_bar_c[i0:i1] = (1.0 / den) @ w_xi2_k
        ec = l_ + mp_
        G_chi = 1.0 / (1j * wn - ec - sch)
        if finite_U:
            ez = l_ - mp_ + U
            G_zeta = 1.0 / (1j * wn - ez - sz)
        else:
            ez = 1e9
            G_zeta = np.zeros(N_freq, dtype=np.complex128)
        gb = 1j * vn - l_ - sb
        den_b = np.real(gb * np.conj(gb)) - D_ * D_
        return G_bar_c, G_chi, G_zeta, np.conj(gb) / den_b, D_ / den_b, den_b, ec, ez

    def solve_multipliers(sch, sz, sb):
        lam_min_base = -float(np.real(sb[0]))
        occ_chi = _fermion_occupation(wn, beta, sch)
        occ_zeta = _fermion_occupation(wn, beta, sz) if finite_U else None

        def n_chi_fn(l_, mp_):
            return occ_chi(l_ + mp_)

        def n_zeta_fn(l_, mp_):
            if not finite_U:
                return 0.0
            return occ_zeta(l_ - mp_ + U)

        # Bracketing, brentq and the final evaluation can request the
        # same lambda. Cache only within one fixed self-energy iteration.
        @cache
        def solve_mup(l_):
            if delta_d is None:
                return 0.0, n_chi_fn(l_, 0.0), n_zeta_fn(l_, 0.0)
            @cache
            def fd(mp_):
                return (n_chi_fn(l_, mp_) - n_zeta_fn(l_, mp_)) - delta_d
            span = 2.0 * (U if finite_U else 4.0) + 20.0
            lo, hi = -span, span
            while fd(lo) < 0.0:
                lo -= 20.0
            while fd(hi) > 0.0:
                hi += 20.0
            mp_sol = brentq(fd, lo, hi, xtol=1e-9, maxiter=80)
            return mp_sol, n_chi_fn(l_, mp_sol), n_zeta_fn(l_, mp_sol)

        def nb_target(l_):
            _, nc_, nz_ = solve_mup(l_)
            return 1.0 - nc_ - nz_

        def find_lam_crit():
            lo = lam_min_base + 1e-6
            def fs0(l_):
                gb = 1j * vn - l_ - sb
                g2 = np.real(gb * np.conj(gb))
                le = max(l_ + float(np.real(sb[-1])), float(-np.real(gb[0])))
                return _sum_b_pair(g2, beta, le, 0.0, vn2) - 1.0 / J
            hi = max(lo + 0.5, 0.5 * J + 0.5)
            while fs0(hi) > 0.0:
                hi = hi * 2.0 + 1.0
            if fs0(lo) <= 0.0:
                return None
            return brentq(fs0, lo, hi, xtol=1e-10, maxiter=80)

        def res_norm(l_):
            gb = 1j * vn - l_ - sb
            g2 = np.real(gb * np.conj(gb))
            le = max(l_ + float(np.real(sb[-1])), float(-np.real(gb[0])))
            return 2.0 * _sum_b_nb(np.conj(gb) / g2, beta, le) - nb_target(l_)

        @cache
        def gap_and_nb(l_):
            gb = 1j * vn - l_ - sb
            g0 = float(np.real(gb[0]))
            if g0 >= -1e-9:
                return None
            le = max(l_ + float(np.real(sb[-1])), -g0)
            g2 = np.real(gb * np.conj(gb))
            D_max = np.sqrt(max(float(np.min(g2)) * (1.0 - 1e-10), 0.0))
            if _sum_b_pair(g2, beta, le, 0.0, vn2) > 1.0 / J:
                return None
            hi = D_max * (1.0 - 1e-8)
            def fD(D_):
                return _sum_b_pair(g2 - D_ * D_, beta, le, D_, vn2) - 1.0 / J
            if fD(hi) <= 0.0:
                D_sol = 0.0
            else:
                D_sol = brentq(fD, 0.0, hi, xtol=1e-10, maxiter=80)
            nb = 2.0 * _sum_b_nb(np.conj(gb) / (g2 - D_sol * D_sol), beta, le)
            return D_sol, nb

        l_crit = find_lam_crit() if (J > 0.0 and not force_normal) else None
        if l_crit is not None and res_norm(l_crit) < 0.0:
            def res_pair(l_):
                r = gap_and_nb(l_)
                if r is None:
                    return -1.0
                return r[1] - nb_target(l_)
            lo = l_crit + 1e-8
            hi = max(l_crit + 0.5 * J + 0.2, 1.0)
            while res_pair(hi) < 0.0 and hi < 100.0:
                hi = hi * 2.0 + 0.5
            if res_pair(lo) <= 0.0 and res_pair(hi) >= 0.0:
                l_sol = brentq(res_pair, lo, hi, xtol=1e-9, maxiter=80)
                D_sol, nb_sol = gap_and_nb(l_sol)
                mp_sol, nc_sol, nz_sol = solve_mup(l_sol)
                return l_sol, mp_sol, D_sol, nb_sol, nc_sol, nz_sol

        lo = l_crit if l_crit is not None else (lam_min_base + 1e-5)
        while res_norm(lo) < 0.0 and (lo - lam_min_base) > 1e-10:
            lo = lam_min_base + 0.2 * (lo - lam_min_base)
        hi = max(lo + 0.5, 1.0)
        while res_norm(hi) > 0.0 and hi < 200.0:
            hi = hi * 2.0 + 1.0
        l_sol = brentq(res_norm, lo, hi, xtol=1e-9, maxiter=80)
        mp_sol, nc_sol, nz_sol = solve_mup(l_sol)
        gb = 1j * vn - l_sol - sb
        nb_sol = 2.0 * _sum_b_nb(
            np.conj(gb) / np.real(gb * np.conj(gb)), beta,
            max(l_sol + float(np.real(sb[-1])), float(-np.real(gb[0])))
        )
        return l_sol, mp_sol, 0.0, nb_sol, nc_sol, nz_sol

    converged = False
    err = 1e9
    n_b = n_chi = n_zeta = 0.0
    m_aa = 4
    hist_x: list[np.ndarray] = []
    hist_f: list[np.ndarray] = []

    def _pack(sc, sch, sz, sb):
        if finite_U:
            return np.concatenate([sc, sch, sz, sb])
        return np.concatenate([sc, sch, sb])

    def _unpack(vec):
        n = N_freq
        if finite_U:
            return vec[:n].copy(), vec[n:2*n].copy(), vec[2*n:3*n].copy(), vec[3*n:4*n].copy()
        return vec[:n].copy(), vec[n:2*n].copy(), np.zeros(n, dtype=np.complex128), vec[2*n:3*n].copy()

    for it in range(max_iter):
        G_bar_c, G_chi, G_zeta, G_b, F_b, _, ec, ez = eval_greens(
            Sig_c, Sig_chi, Sig_zeta, Sig_b, lam, mu_p, Delta
        )
        c_c = float(np.sum(w_k * eps_k))
        c_chi = ec + float(np.real(Sig_chi[-1]))
        c_b = max(lam + float(np.real(Sig_b[-1])), 1e-6)

        Gc_tau = fft_f_iw_to_tau_mid(G_bar_c, beta, tail1=t_c, c_pole=c_c)
        Gchi_tau = fft_f_iw_to_tau_mid(G_chi, beta, tail1=1.0, c_pole=c_chi)
        Gb_tau = fft_b_iw_to_tau_mid(G_b, beta, tail1=1.0, c_pole=c_b)
        Gc_mtau, Gchi_mtau, Gb_mtau = -Gc_tau[::-1], -Gchi_tau[::-1], Gb_tau[::-1]

        if finite_U:
            c_zeta = ez + float(np.real(Sig_zeta[-1]))
            Gzeta_tau = fft_f_iw_to_tau_mid(G_zeta, beta, tail1=1.0, c_pole=c_zeta)
            Sig_c_new = fft_f_tau_mid_to_iw(V2 * (Gchi_mtau * Gb_tau - Gzeta_tau * Gb_mtau), beta, N_freq)
            Sig_zeta_new = fft_f_tau_mid_to_iw(-2.0 * V2 * (Gc_tau * Gb_tau), beta, N_freq)
            Sig_b_new = fft_b_tau_mid_to_iw(-V2 * (Gc_tau * Gchi_tau - Gc_mtau * Gzeta_tau), beta, N_freq)
        else:
            Sig_c_new = fft_f_tau_mid_to_iw(V2 * (Gchi_mtau * Gb_tau), beta, N_freq)
            Sig_zeta_new = np.zeros(N_freq, dtype=np.complex128)
            Sig_b_new = fft_b_tau_mid_to_iw(-V2 * (Gc_tau * Gchi_tau), beta, N_freq)
        Sig_chi_new = fft_f_tau_mid_to_iw(2.0 * V2 * (Gc_mtau * Gb_tau), beta, N_freq)
        Sig_b_new[0] = np.real(Sig_b_new[0])

        x_cur = _pack(Sig_c, Sig_chi, Sig_zeta, Sig_b)
        g_cur = _pack(Sig_c_new, Sig_chi_new, Sig_zeta_new, Sig_b_new)
        f_cur = g_cur - x_cur
        m = mix if it > 0 else 0.5
        sc_t = (1.0 - m) * Sig_c + m * Sig_c_new
        sch_t = (1.0 - m) * Sig_chi + m * Sig_chi_new
        sz_t = (1.0 - m) * Sig_zeta + m * Sig_zeta_new
        sb_t = (1.0 - m) * Sig_b + m * Sig_b_new

        # Anderson acceleration (depth m_aa) on self-energies with safeguarded fallback
        used_aa = False
        if it >= 2:
            hist_x.append(x_cur)
            hist_f.append(f_cur)
            if len(hist_x) > m_aa + 1:
                hist_x.pop(0)
                hist_f.pop(0)
            k_aa = len(hist_x) - 1
            if k_aa >= 1:
                dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(k_aa)])
                dX = np.column_stack([hist_x[j + 1] - hist_x[j] for j in range(k_aa)])
                # Real inner product formulation for complex self-energy vectors
                A_aa = np.real(np.conj(dF.T) @ dF)
                rhs = np.real(np.conj(dF.T) @ f_cur)
                diag_max = float(np.max(np.diag(A_aa))) if k_aa > 0 else 1.0
                A_aa[np.diag_indices(k_aa)] += 1e-10 * max(diag_max, 1e-12)
                try:
                    gam = np.linalg.solve(A_aa, rhs)
                    beta_aa = 0.65
                    x_aa = x_cur + beta_aa * f_cur - (dX + beta_aa * dF) @ gam
                    # Safeguard: reject wild extrapolations
                    if np.linalg.norm(x_aa - x_cur) < 5.0 * max(np.linalg.norm(f_cur), 1e-4):
                        sc_a, sch_a, sz_a, sb_a = _unpack(x_aa)
                        sb_a[0] = np.real(sb_a[0])
                        l_a, mp_a, D_a, nb_a, nch_a, nz_a = solve_multipliers(sch_a, sz_a, sb_a)
                        sc_t, sch_t, sz_t, sb_t = sc_a, sch_a, sz_a, sb_a
                        l_new, mp_new, D_new, n_b, n_chi, n_zeta = l_a, mp_a, D_a, nb_a, nch_a, nz_a
                        used_aa = True
                except (np.linalg.LinAlgError, ValueError):
                    hist_x.clear()
                    hist_f.clear()
        elif it == 1:
            hist_x.append(x_cur)
            hist_f.append(f_cur)

        if not used_aa:
            try:
                l_new, mp_new, D_new, n_b, n_chi, n_zeta = solve_multipliers(sch_t, sz_t, sb_t)
            except ValueError:
                m = 0.15
                sc_t = (1.0 - m) * Sig_c + m * Sig_c_new
                sch_t = (1.0 - m) * Sig_chi + m * Sig_chi_new
                sz_t = (1.0 - m) * Sig_zeta + m * Sig_zeta_new
                sb_t = (1.0 - m) * Sig_b + m * Sig_b_new
                l_new, mp_new, D_new, n_b, n_chi, n_zeta = solve_multipliers(sch_t, sz_t, sb_t)

        err = float(max(
            np.max(np.abs(Sig_c_new - Sig_c)),
            np.max(np.abs(Sig_chi_new - Sig_chi)),
            np.max(np.abs(Sig_b_new - Sig_b)),
            np.max(np.abs(Sig_zeta_new - Sig_zeta)) if finite_U else 0.0,
            abs(l_new - lam), abs(mp_new - mu_p), abs(D_new - Delta),
        ))
        Sig_c, Sig_chi, Sig_zeta, Sig_b = sc_t, sch_t, sz_t, sb_t
        lam, mu_p, Delta = l_new, mp_new, D_new

        if err < tol and it >= 4:
            converged = True
            break

    G_bar_c, G_chi, G_zeta, G_b, F_b, _, ec, ez = eval_greens(
        Sig_c, Sig_chi, Sig_zeta, Sig_b, lam, mu_p, Delta
    )
    # Physical d_{x^2-y^2} filling n_c (both spins)
    G_c_avg = np.empty(N_freq, dtype=np.complex128)
    for i0 in range(0, N_freq, 128):
        i1 = min(N_freq, i0 + 128)
        den = 1j * wn[i0:i1, None] - eps_k[None, :] - Sig_c[i0:i1, None] * xi2_k[None, :]
        G_c_avg[i0:i1] = (1.0 / den) @ w_k
    G_c_bare = (1.0 / (1j * wn[:, None] - eps_k[None, :])) @ w_k
    f_bare = 1.0 / (np.exp(np.clip(beta * eps_k, -500.0, 500.0)) + 1.0)
    n_c = 2.0 * (float(np.sum(w_k * f_bare)) + (2.0 / beta) * float(np.sum(np.real(G_c_avg - G_c_bare))))

    # Bethe-Salpeter eigenvalue (exact Eq. S13-S15, verified even-frequency s^pm eigenvector)
    bs_eig = 0.0
    Gamma_bare_00 = 0.0
    if Delta > 1e-8:
        mw = min(N_freq, M_win)
        ms = min(N_freq, M_sum)
        W_f = np.real(G_chi * np.conj(G_chi)) + (np.real(G_zeta * np.conj(G_zeta)) if finite_U else 0.0)
        m_sub = np.arange(-ms, ms)
        W_sub = np.where(m_sub >= 0, W_f[np.minimum(m_sub, N_freq - 1)], W_f[np.minimum(-m_sub - 1, N_freq - 1)])
        n_vec = np.arange(-mw, mw)
        idx_d = np.abs(m_sub[None, :] - n_vec[:, None])
        F_mat = np.where(idx_d < N_freq, F_b[np.minimum(idx_d, N_freq - 1)], 0.0)
        A = F_mat * np.sqrt(W_sub[None, :] * (V2 * V2 / beta))
        G0_mat = A @ A.T
        D_pos = np.empty(mw)
        for i0 in range(0, mw, 64):
            i1 = min(mw, i0 + 64)
            den = 1j * wn[i0:i1, None] - eps_k[None, :] - Sig_c[i0:i1, None] * xi2_k[None, :]
            D_pos[i0:i1] = (2.0 / beta) * ((1.0 / (np.real(den) ** 2 + np.imag(den) ** 2)) @ w_xi4_k)
        D_full = np.concatenate([D_pos[::-1], D_pos])
        sqD = np.sqrt(D_full)
        K = sqD[:, None] * G0_mat * sqD[None, :]
        vals, vecs = np.linalg.eigh(K)
        # Ensure we pick the largest EVEN-frequency (s^pm) eigenvalue (check parity)
        for k_idx in range(len(vals) - 1, -1, -1):
            v = vecs[:, k_idx]
            if float(np.dot(v, v[::-1])) > 0.5:
                bs_eig = float(vals[k_idx])
                break
        Gamma_bare_00 = float(G0_mat[mw, mw])

    return {
        'T': T, 'V': V, 'J': J, 'U': U, 'delta_d': delta_d, 'mu': mu,
        'lam': lam, 'mu_p': mu_p, 'Delta': Delta,
        'n_b': n_b, 'n_chi': n_chi, 'n_zeta': n_zeta, 'n_c': n_c,
        'bs_eig': bs_eig, 'Gamma_bare_00': Gamma_bare_00,
        'ImSig_c0': float(-np.imag(Sig_c[0])),
        'Sig_c': Sig_c, 'Sig_chi': Sig_chi, 'Sig_zeta': Sig_zeta, 'Sig_b': Sig_b,
        'G_chi': G_chi, 'G_zeta': G_zeta, 'G_b': G_b, 'F_b': F_b,
        'converged': converged, 'err': err, 'iters': it + 1,
    }


def find_T_instability(
    V: float,
    J: float,
    U: float | None = 7.0,
    delta_d: float | None = None,
    mu: float = -1.44,
    kgrid: dict | None = None,
    nk: int = 24,
    N_freq: int | None = None,
    bs_thresh: float = 1.0,
    T_min: float = 0.002,
    T_max: float = 0.25,
    tol_rel: float = 0.025,
    max_iter: int = 220,
    tol: float = 2e-6,
    M_win: int = 64,
    M_sum: int = 256,
    n_T_scan: int = 16,
    mix: float = 0.40,
    tol_abs: float = 2e-4,
) -> dict:
    """Find pairing onset T_pair where even-frequency BS eigenvalue = bs_thresh
    (bs_thresh=1.0 is exact Eq. S15; bs_thresh=0.625 tests sensitivity to [WY25] benchmark).
    Return the bracket midpoint and the state at the lower endpoint.
    The width must be <= max(tol_abs, tol_rel * lo). Set tol_abs=0 for
    relative refinement below the historical 0.0002 (in hopping units).
    T_Delta is a scan estimate. T_pair=0 denotes no detected crossing.
    """
    if tol_abs < 0 or tol_rel <= 0:
        raise ValueError("Require tol_abs >= 0 and tol_rel > 0")
    if kgrid is None:
        kgrid = make_kgrid(nk, t=1.0)
    Ts = np.geomspace(T_max, T_min, n_T_scan)
    state = None
    prev_T = None
    T_Delta = 0.0
    brack = None
    res_low = None
    unconverged = 0
    for T in Ts:
        r = solve_dsb(
            T=float(T), V=V, J=J, U=U, delta_d=delta_d, mu=mu,
            kgrid=kgrid, N_freq=N_freq, max_iter=max_iter, tol=tol, mix=mix,
            init_state=state, M_win=M_win, M_sum=M_sum,
        )
        unconverged += int(not r['converged'])
        if r['err'] < 1e-3:
            state = r
        if r['Delta'] > 1e-5 and T_Delta == 0.0:
            T_Delta = float(T)
        if r['bs_eig'] >= bs_thresh:
            if prev_T is None:
                return find_T_instability(
                    V=V, J=J, U=U, delta_d=delta_d, mu=mu, kgrid=kgrid,
                    N_freq=N_freq, bs_thresh=bs_thresh, T_min=T_min, T_max=T_max * 2.0,
                    tol_rel=tol_rel, max_iter=max_iter, tol=tol, M_win=M_win, M_sum=M_sum,
                    n_T_scan=n_T_scan, mix=mix, tol_abs=tol_abs,
                )
            brack = (float(T), float(prev_T))
            r_hi = res_low
            res_low = r
            break
        prev_T = float(T)
        res_low = r

    if brack is None:
        return {
            'T_pair': 0.0, 'T_Delta': T_Delta,
            'bracket': None, 'unconverged_steps': unconverged,
            'bs_eig_Tmin': float(res_low['bs_eig']),
            'Delta_at_ref': float(res_low['Delta']),
            'n_c_at_ref': float(res_low['n_c']),
            'n_b_at_ref': float(res_low['n_b']),
            'ImSig_c0': float(res_low['ImSig_c0']),
            'state': res_low,
        }

    lo, hi = brack
    r_lo = res_low
    while (hi - lo) > max(tol_abs, tol_rel * lo):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            raise ArithmeticError("Bisection stalled at machine precision")
        rm = solve_dsb(
            T=mid, V=V, J=J, U=U, delta_d=delta_d, mu=mu,
            kgrid=kgrid, N_freq=N_freq, max_iter=max_iter, tol=tol, mix=mix,
            init_state=r_lo, M_win=M_win, M_sum=M_sum,
        )
        unconverged += int(not rm['converged'])
        if rm['bs_eig'] >= bs_thresh:
            lo, r_lo = mid, rm
        else:
            hi, r_hi = mid, rm
    Tp = 0.5 * (lo + hi)
    return {
        'T_pair': Tp,
        'bracket': (lo, hi), 'bs_eig_hi': float(r_hi['bs_eig']),
        'hi_converged': bool(r_hi['converged']),
        'unconverged_steps': unconverged,
        'T_Delta': max(T_Delta, Tp),
        'Delta_at_ref': float(r_lo['Delta']),
        'n_c_at_ref': float(r_lo['n_c']),
        'n_b_at_ref': float(r_lo['n_b']),
        'n_chi_at_ref': float(r_lo['n_chi']),
        'n_zeta_at_ref': float(r_lo['n_zeta']),
        'ImSig_c0': float(r_lo['ImSig_c0']),
        'state': r_lo,
    }


def superfluid_stiffness_bilayer(
    Sig_c: np.ndarray,
    mu: float,
    kgrid: dict,
    Delta0_gap: float,
    T_eval: float,
    N_freq_use: int = 256,
    use_self_energy: bool = True,
) -> float:
    """2D bilayer superfluid stiffness rho_s(T) (per bilayer, energy units; a=hbar=e=1).
    Satisfies H_XY = (rho_s / 2) int d^2r (grad theta)^2 and T_BKT = (pi/2) * rho_s(T_BKT).
    """
    beta = 1.0 / T_eval
    eps_k = kgrid['eps0'] - mu
    xi2_k = kgrid['xi2']
    vx_k = kgrid['vx']
    txx_k = kgrid['txx']
    Del_k = Delta0_gap * xi2_k
    dxi2_dkx = 2.0 * kgrid['xi'] * kgrid['dxi_dkx']
    d2xi2 = 2.0 * (kgrid['dxi_dkx'] ** 2 + kgrid['xi'] * kgrid['d2xi_dkx2'])
    M = min(len(Sig_c), N_freq_use) if use_self_energy else N_freq_use
    wn = (2.0 * np.arange(M) + 1.0) * np.pi / beta
    Sc = Sig_c[:M] if use_self_energy else np.zeros(M, dtype=np.complex128)

    dia = 0.0
    para = 0.0
    for i0 in range(0, M, 32):
        i1 = min(M, i0 + 32)
        iw = 1j * wn[i0:i1, None]
        S = Sc[i0:i1, None]
        Sk = xi2_k[None, :] * S
        z1 = iw - eps_k[None, :] - Sk
        z2 = iw + eps_k[None, :] + np.conj(Sk)
        det = z1 * z2 - Del_k[None, :] ** 2
        G11, G22, F = z2 / det, z1 / det, Del_k[None, :] / det
        G11_0, G22_0 = 1.0 / z1, 1.0 / z2
        ve1 = vx_k[None, :] + dxi2_dkx[None, :] * S
        ve2 = vx_k[None, :] + dxi2_dkx[None, :] * np.conj(S)
        te1 = txx_k[None, :] + d2xi2[None, :] * S
        te2 = txx_k[None, :] + d2xi2[None, :] * np.conj(S)
        dia += float(np.sum(np.real(te1 * (G11 - G11_0) - te2 * (G22 - G22_0))))
        para += float(np.sum(np.real(
            ve1 * ve1 * (G11 * G11 - G11_0 * G11_0)
            + ve2 * ve2 * (G22 * G22 - G22_0 * G22_0)
            + 2.0 * ve1 * ve2 * (F * F)
        )))
    D_s_layer = (2.0 / beta) * (dia + para) / len(eps_k)
    return max(0.5 * D_s_layer, 0.0)


def compute_T_BKT(
    res_Tp: dict,
    kgrid: dict,
    T_pair: float,
    gap_ratio: float = 8.0,
    use_self_energy: bool = True,
    root_rtol: float = 1e-4,
) -> dict:
    """Solve Nelson-Kosterlitz criterion T_BKT = (pi/2) * rho_s(T_BKT) using the
    DSB-dressed anisotropic s^pm gap Delta(k,T) = Delta_0(T) * xi_k^2.
    """
    if T_pair <= 0.0:
        return {'T_BKT': 0.0, 'rho_s_low': 0.0, 'T_BKT_over_Tp': 0.0, 'method': 'no_pair'}
    eps_k = kgrid['eps0'] - res_Tp['mu']
    fs_mask = np.abs(eps_k) < 0.15 * np.max(np.abs(eps_k))
    xi2_max_fs = float(np.max(kgrid['xi2'][fs_mask])) if np.any(fs_mask) else 4.0
    # Use 2*Delta_max(0) / T_pair = gap_ratio (upper bound on gap amplitude)
    Delta0_0 = (0.5 * gap_ratio * T_pair) / max(xi2_max_fs, 0.5)

    def rho(T_val: float) -> float:
        if T_val >= T_pair:
            return 0.0
        D_T = Delta0_0 * float(np.tanh(1.74 * np.sqrt(max(T_pair / T_val - 1.0, 0.0))))
        return superfluid_stiffness_bilayer(
            res_Tp['Sig_c'], res_Tp['mu'], kgrid, D_T, T_val,
            N_freq_use=256, use_self_energy=use_self_energy
        )

    rho_low = rho(max(0.1 * T_pair, 1e-4))
    lo, hi = 0.05 * T_pair, 0.995 * T_pair
    f_lo = lo - 0.5 * np.pi * rho(lo)
    f_hi = hi - 0.5 * np.pi * rho(hi)
    if f_lo >= 0.0:
        Tbkt = float(0.5 * np.pi * rho_low)
        method = 'low_T_estimate'
    elif f_hi <= 0.0:
        Tbkt = hi
        method = 'upper_cap'
    else:
        Tbkt = float(brentq(lambda x: x - 0.5 * np.pi * rho(x), lo, hi, xtol=root_rtol * T_pair, maxiter=40))
        method = 'root'
    return {'T_BKT': Tbkt, 'rho_s_low': rho_low, 'T_BKT_over_Tp': Tbkt / T_pair,
            'method': method, 'xi2_max_fs': xi2_max_fs}
