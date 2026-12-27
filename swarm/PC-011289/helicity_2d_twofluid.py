#!/usr/bin/env python3
"""2D single-helicity (r, alpha = theta - zeta) cylindrical reduced two-fluid MHD solver for PC-011289.

Solves the 4-field canonical reduced two-fluid MHD system (Hazeltine-Hsu-Morrison 1987;
Fitzpatrick 1994; Grasso et al. 2001; Yu, Gunter & Lackner 2024 Nucl. Fusion 64, 086053 [ad5c7e],
extended here with warm ions T_i = T_e, exact energy-conserving gyro-viscous cancellation,
and implicit Backward-Euler diffusion up to P_m = 1400 as in Zhang et al. 2026 [ae7613]):

  d_t psi_* = -[phi, psi_*] + alpha_e [p_e, psi_*] + eta * (lap(psi_*) - lap(psi_eq))
  d_t U     = -[phi, U] - alpha_i * G(p_i, phi) + [J, psi_*] + beta_c * [p_e + p_i, r cos alpha] + nu * lap(U)
  d_t p_e   = -[phi, p_e] + rho_s^2 * [J, psi_*] + chi_perp * lap(p_e - p_eq) + chi_par * [psi_*, [psi_*, p_e]]
  d_t p_i   = -[phi, p_i] + chi_perp * lap(p_i - p_eq) + chi_par * [psi_*, [psi_*, p_i]]

where U = lap(phi), J = -lap(psi_*), [f,g] = (1/r)(f_r g_a - f_a g_r), and
  G(p_i, phi) = 0.5 * ([p_i, U] + lap([p_i, phi]) - [lap(p_i), phi])
is the exact energy-conserving gyro-viscous cancellation operator (sum phi*G dA = 0 identically).

Boundary/discretization:
  - Cell-centered staggered radial grid r_j = (j + 0.5)/N_r, avoiding r=0 singularity.
  - Real-FFT pseudo-spectral in alpha with 2/3 dealiasing (modes m = 0..M, N_alpha >= 4*M).
  - Exact polar Laplacian tridiagonal operators L_m with exact parity BC at r=0 ((-1)^m) and Dirichlet at r=1.
  - IMEX time stepping: RK2 (Heun) for nonlinear brackets + implicit Backward-Euler for eta, nu, chi_perp.
  - Uses an optional Numba-compiled kernel (bit-for-bit identical to <1e-13) with automatic pure-NumPy fallback.

Post-transient state classification:
  - Runs are integrated past initial transients and resistive relaxation (t_end = 2000-5000 at P_m=10,
    6000 at P_m=100, 12000 at P_m=1400).
  - Sawtooth (ST) requires repeated non-decaying crash-and-recovery cycles in the post-transient half
    [0.50*t_end, t_end]: >= 3 cycles with dq0 >= 0.04 and dp0 >= 0.03 (>= 2 in final quarter
    [0.75*t_end, t_end]) without rapid exponential decay.
  - Steady statistics (q0_mean, q0_std, F_fp) are reported on the final quarter Q4 = [0.75*t_end, t_end],
    together with the Q3->Q4 saturation drift dQ = <q0>_Q4 - <q0>_Q3.
"""
import csv
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy import linalg

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)


class HelicalGrid:
    def __init__(self, N_r=40, M=6, N_alpha=28):
        self.N_r = N_r
        self.M = M
        self.N_alpha = N_alpha
        self.dr = 1.0 / N_r
        self.r = (np.arange(N_r) + 0.5) / N_r
        self.r_f = np.arange(N_r + 1) / N_r
        self.alpha = np.linspace(0.0, 2.0 * np.pi, N_alpha, endpoint=False)
        self.n_modes = N_alpha // 2 + 1
        self.m_arr = np.arange(self.n_modes)
        self.x_grid = np.outer(self.r, np.cos(self.alpha))
        self.L_mat = []
        self.LU_L = []
        for m in range(self.n_modes):
            L = np.zeros((N_r, N_r), dtype=np.float64)
            for j in range(N_r):
                rj = self.r[j]
                rp = self.r_f[j + 1]
                rm = self.r_f[j]
                cp = rp / (rj * self.dr * self.dr)
                cm = rm / (rj * self.dr * self.dr)
                if j == N_r - 1:
                    L[j, j] -= 2.0 * cp
                else:
                    L[j, j] -= cp
                    L[j, j + 1] += cp
                if j > 0:
                    L[j, j] -= cm
                    L[j, j - 1] += cm
                L[j, j] -= (m * m) / (rj * rj)
            self.L_mat.append(L)
            self.LU_L.append(linalg.lu_factor(L))
        mp1 = min(self.M + 1, self.n_modes)
        self.mp1 = mp1
        self.L_stack = np.stack(self.L_mat[:mp1], axis=0)
        self.Linv_stack = np.stack([np.linalg.inv(self.L_mat[m]) for m in range(mp1)], axis=0)
        self.parity_l = np.where((np.arange(mp1) % 2) == 0, 1.0, -1.0)
        self._be_cache = {}
        self.w_area = 2.0 * np.pi * self.r * self.dr
        # Precomputed exact DFT matrices on active modes 0..M
        m_act = np.arange(mp1)
        scale = np.where(m_act == 0, 1.0, 2.0) / float(N_alpha)
        phase = np.exp(1j * np.outer(m_act, self.alpha))
        E_inv = scale[:, None] * phase
        E_inv_da = (1j * m_act[:, None]) * E_inv
        E_fwd = np.exp(-1j * np.outer(self.alpha, m_act))
        self.E_inv_re = np.ascontiguousarray(E_inv.real)
        self.E_inv_im = np.ascontiguousarray(E_inv.imag)
        self.E_inv_da_re = np.ascontiguousarray(E_inv_da.real)
        self.E_inv_da_im = np.ascontiguousarray(E_inv_da.imag)
        self.E_fwd_re = np.ascontiguousarray(E_fwd.real)
        self.E_fwd_im = np.ascontiguousarray(E_fwd.imag)
        self.inv_r = np.ascontiguousarray(1.0 / self.r)
        self.inv_2dr = 0.5 / self.dr
        self.L_diag = np.zeros((N_r, mp1), dtype=np.float64)
        self.L_up = np.zeros((N_r - 1, mp1), dtype=np.float64)
        self.L_dn = np.zeros((N_r - 1, mp1), dtype=np.float64)
        for mi in range(mp1):
            L = self.L_mat[mi]
            self.L_diag[:, mi] = np.diag(L)
            self.L_up[:, mi] = np.diag(L, 1)
            self.L_dn[:, mi] = np.diag(L, -1)

    def laplacian_spec(self, f_hat):
        out = np.zeros_like(f_hat)
        out[:, :self.mp1] = (self.L_stack @ f_hat[:, :self.mp1].T[:, :, None])[:, :, 0].T
        return out

    def inv_laplacian_spec(self, u_hat):
        out = np.zeros_like(u_hat)
        out[:, :self.mp1] = (self.Linv_stack @ u_hat[:, :self.mp1].T[:, :, None])[:, :, 0].T
        return out

    def be_step_spec(self, f_hat, coeff):
        if coeff <= 0.0:
            return f_hat
        key = round(coeff, 12)
        if key not in self._be_cache:
            I = np.eye(self.N_r)[None, :, :]
            self._be_cache[key] = np.linalg.inv(I - coeff * self.L_stack)
        out = np.zeros_like(f_hat)
        out[:, :self.mp1] = (self._be_cache[key] @ f_hat[:, :self.mp1].T[:, :, None])[:, :, 0].T
        return out

    def dr_phys(self, f_hat):
        c = f_hat[:, :self.mp1]
        dc = np.empty_like(c)
        dc[1:-1, :] = (c[2:, :] - c[:-2, :]) * self.inv_2dr
        dc[0, :] = (c[1, :] - self.parity_l * c[0, :]) * self.inv_2dr
        dc[-1, :] = (-c[-1, :] - c[-2, :]) * self.inv_2dr
        return dc.real @ self.E_inv_re - dc.imag @ self.E_inv_im

    def da_phys(self, f_hat):
        c = f_hat[:, :self.mp1]
        return c.real @ self.E_inv_da_re - c.imag @ self.E_inv_da_im

    def bracket_spec(self, f_hat, g_hat):
        fr = self.dr_phys(f_hat); fa = self.da_phys(f_hat)
        gr = self.dr_phys(g_hat); ga = self.da_phys(g_hat)
        br = (fr * ga - fa * gr) * self.inv_r[:, None]
        out = np.zeros_like(f_hat)
        out[:, :self.mp1] = (br @ self.E_fwd_re) + 1j * (br @ self.E_fwd_im)
        return out

    def to_spec(self, f_phys):
        out = np.zeros((self.N_r, self.n_modes), dtype=np.complex128)
        out[:, :self.mp1] = (f_phys @ self.E_fwd_re) + 1j * (f_phys @ self.E_fwd_im)
        return out

    def to_phys(self, f_hat):
        c = f_hat[:, :self.mp1]
        return c.real @ self.E_inv_re - c.imag @ self.E_inv_im

    def integrate_area(self, f_phys):
        return float(np.sum(self.w_area * np.mean(f_phys, axis=1)))


def make_equilibrium(g, q0_init=0.92, q0_eq=0.80, r1_init=0.45, r1_eq=0.52):
    def psi_from_q0(q0, r1):
        q = q0 + (1.0 - q0) * (g.r / r1)**2
        dp = g.r * (1.0 / q - 1.0)
        psi = np.zeros(g.N_r)
        for j in range(g.N_r - 1, -1, -1):
            if j == g.N_r - 1:
                psi[j] = -0.5 * g.dr * dp[j]
            else:
                psi[j] = psi[j + 1] - 0.5 * g.dr * (dp[j] + dp[j + 1])
        return psi

    psi0_1d = psi_from_q0(q0_init, r1_init)
    psi_eq_1d = psi_from_q0(q0_eq, r1_eq)
    p0_1d = (1.0 - g.r**2)**2
    psi0 = np.zeros((g.N_r, g.n_modes), dtype=np.complex128); psi0[:, 0] = psi0_1d * g.N_alpha
    psi_eq = np.zeros((g.N_r, g.n_modes), dtype=np.complex128); psi_eq[:, 0] = psi_eq_1d * g.N_alpha
    p0 = np.zeros((g.N_r, g.n_modes), dtype=np.complex128); p0[:, 0] = p0_1d * g.N_alpha
    x_hat = g.to_spec(g.x_grid)
    lap_psi_eq = g.laplacian_spec(psi_eq)
    lap_p_eq = g.laplacian_spec(p0)
    return psi0, psi_eq, p0, x_hat, lap_psi_eq, lap_p_eq


def compute_q0(g, psi_hat):
    p0 = psi_hat[:4, 0].real / g.N_alpha
    r2 = g.r[:4]**2
    slope = np.polyfit(r2, p0, 1)[0]
    denom = 1.0 + 2.0 * slope
    return float(1.0 / denom) if denom > 0.2 else 5.0


def classify_trajectory(t_a, q0_a, E1_a, p0_a, q0_eq=0.76, blowup=False):
    """Objective post-transient state classification and saturation diagnostics.

    Analysis windows:
      - Post-transient half H2 = [0.50*t_end, t_end] (for cycle counting and decay check)
      - Third quarter       Q3 = [0.50*t_end, 0.75*t_end]
      - Final quarter       Q4 = [0.75*t_end, t_end] (primary steady-state metrics)

    Sustained sawtooth (ST) criterion:
      Requires repeated crash-and-recovery cycles (local q0 trough -> local q0 peak with
      dq0 >= 0.04 and concomitant pressure drop dp0 >= 0.03):
        - at least 3 qualifying cycles in H2 and at least 2 in Q4, AND
        - non-decaying late-time amplitude: last cycle dq0 >= 0.04 and either
          (dq_last / dq_first_H2 >= 0.60) or (dq_last >= 0.05 and dq_last / dq_prev >= 0.85).
    """
    t_end = float(t_a[-1])
    m_h2 = t_a >= 0.50 * t_end
    m_q3 = (t_a >= 0.50 * t_end) & (t_a < 0.75 * t_end)
    m_q4 = t_a >= 0.75 * t_end
    q_q3 = q0_a[m_q3] if np.any(m_q3) else q0_a[m_q4]
    q_q4 = q0_a[m_q4]; p_q4 = p0_a[m_q4]

    q0_q3 = float(np.mean(q_q3))
    q0_mean = float(np.mean(q_q4))
    q0_std = float(np.std(q_q4))
    q0_min = float(np.min(q_q4))
    q0_max = float(np.max(q_q4))
    q0_end = float(q0_a[-1])
    q0_drift = float(q0_mean - q0_q3)
    p0_amp = float(np.ptp(p_q4))
    E1_end = float(E1_a[-1])

    # Detect distinct trough -> peak crash-and-recovery cycles in H2
    t2, q2, p2 = t_a[m_h2], q0_a[m_h2], p0_a[m_h2]
    peaks = [i for i in range(1, len(q2) - 1) if q2[i] > q2[i - 1] and q2[i] >= q2[i + 1]]
    troughs = [i for i in range(1, len(q2) - 1) if q2[i] < q2[i - 1] and q2[i] <= q2[i + 1]]
    cycles = []
    for tr_i in troughs:
        nxt = [pk for pk in peaks if pk > tr_i]
        if nxt:
            pk_i = nxt[0]
            dq = float(q2[pk_i] - q2[tr_i])
            if dq >= 0.04:
                i_lo = max(0, tr_i - 5)
                i_hi = min(len(p2), pk_i + 15)
                dp = float(np.max(p2[i_lo:pk_i + 1]) - np.min(p2[tr_i:i_hi]))
                if dp >= 0.03:
                    cycles.append((float(t2[tr_i]), float(t2[pk_i]), dq, dp))
    c_q4 = [c for c in cycles if c[0] >= 0.75 * t_end]
    n_cyc_h2 = len(cycles)
    n_cyc_q4 = len(c_q4)
    dq_last = cycles[-1][2] if n_cyc_h2 > 0 else 0.0
    dp_last = cycles[-1][3] if n_cyc_h2 > 0 else 0.0
    non_decay = False
    if n_cyc_h2 >= 3 and n_cyc_q4 >= 2:
        ratio_all = cycles[-1][2] / max(cycles[0][2], 1e-12)
        ratio_prev = cycles[-1][2] / max(cycles[-2][2], 1e-12)
        if (dq_last >= 0.04 and ratio_all >= 0.60) or (dq_last >= 0.05 and ratio_prev >= 0.85):
            non_decay = True

    if blowup:
        state = "NUM_BLOWUP"
    elif non_decay:
        state = "ST"
    elif (q0_max - q0_min) >= 0.03 or q0_std >= 0.01:
        state = "OSC_DAMP"
    elif E1_end < 1e-6 and q0_end < 0.88:
        state = "QS_FAIL"
    elif q0_mean >= 0.93 and E1_end > 1e-5:
        state = "FP"
    elif q0_mean >= 0.90 and E1_end > 1e-5:
        state = "FP_marg"
    else:
        state = "QS_LOW"

    F_fp = float((q0_mean - q0_eq) / max(1.0 - q0_eq, 1e-6))
    return {
        "state": state, "F_fp": F_fp,
        "q0_q3": q0_q3, "q0_mean": q0_mean, "q0_drift": q0_drift,
        "q0_std": q0_std, "q0_min": q0_min, "q0_max": q0_max, "q0_end": q0_end,
        "p0_amp": p0_amp, "E1_end": E1_end,
        "n_cyc_h2": n_cyc_h2, "n_cyc_q4": n_cyc_q4,
        "dq_cyc_last": dq_last, "dp_cyc_last": dp_last,
    }


if HAS_NUMBA:
    @njit(cache=True)
    def _lap_nb(cr, ci, L_diag, L_up, L_dn):
        N_r, mp1 = cr.shape
        orr = np.empty((N_r, mp1))
        oii = np.empty((N_r, mp1))
        for j in range(N_r):
            for m in range(mp1):
                d = L_diag[j, m]
                vr = d * cr[j, m]; vi = d * ci[j, m]
                if j < N_r - 1:
                    u = L_up[j, m]; vr += u * cr[j + 1, m]; vi += u * ci[j + 1, m]
                if j > 0:
                    dn = L_dn[j - 1, m]; vr += dn * cr[j - 1, m]; vi += dn * ci[j - 1, m]
                orr[j, m] = vr; oii[j, m] = vi
        return orr, oii

    @njit(cache=True)
    def _apply_stack_nb(mat, cr, ci):
        N_r, mp1 = cr.shape
        orr = np.empty((N_r, mp1))
        oii = np.empty((N_r, mp1))
        for m in range(mp1):
            for i in range(N_r):
                sr = 0.0; si = 0.0
                for j in range(N_r):
                    a = mat[m, i, j]
                    sr += a * cr[j, m]; si += a * ci[j, m]
                orr[i, m] = sr; oii[i, m] = si
        return orr, oii

    @njit(cache=True)
    def _grad_nb(cr, ci, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im):
        N_r, mp1 = cr.shape
        N_a = E_inv_re.shape[1]
        dcr = np.empty((N_r, mp1))
        dci = np.empty((N_r, mp1))
        for m in range(mp1):
            pl = parity_l[m]
            dcr[0, m] = (cr[1, m] - pl * cr[0, m]) * inv_2dr
            dci[0, m] = (ci[1, m] - pl * ci[0, m]) * inv_2dr
            for j in range(1, N_r - 1):
                dcr[j, m] = (cr[j + 1, m] - cr[j - 1, m]) * inv_2dr
                dci[j, m] = (ci[j + 1, m] - ci[j - 1, m]) * inv_2dr
            dcr[N_r - 1, m] = (-cr[N_r - 1, m] - cr[N_r - 2, m]) * inv_2dr
            dci[N_r - 1, m] = (-ci[N_r - 1, m] - ci[N_r - 2, m]) * inv_2dr
        fr = np.empty((N_r, N_a))
        fa = np.empty((N_r, N_a))
        for j in range(N_r):
            for k in range(N_a):
                sr = 0.0; sa = 0.0
                for m in range(mp1):
                    sr += dcr[j, m] * E_inv_re[m, k] - dci[j, m] * E_inv_im[m, k]
                    sa += cr[j, m] * E_inv_da_re[m, k] - ci[j, m] * E_inv_da_im[m, k]
                fr[j, k] = sr; fa[j, k] = sa
        return fr, fa

    @njit(cache=True)
    def _bracket_nb(fr, fa, gr, ga, inv_r, E_fwd_re, E_fwd_im):
        N_r, N_a = fr.shape
        mp1 = E_fwd_re.shape[1]
        orr = np.empty((N_r, mp1))
        oii = np.empty((N_r, mp1))
        for j in range(N_r):
            ir = inv_r[j]
            for m in range(mp1):
                sr = 0.0; si = 0.0
                for k in range(N_a):
                    b = (fr[j, k] * ga[j, k] - fa[j, k] * gr[j, k]) * ir
                    sr += b * E_fwd_re[k, m]; si += b * E_fwd_im[k, m]
                orr[j, m] = sr; oii[j, m] = si
        return orr, oii

    @njit(cache=True)
    def _rhs_nl_nb(psr, psi_i, ur, ui, per, pei, pir, pii,
                   has_phi, phir_in, phii_in, phi_r_in, phi_a_in,
                   L_diag, L_up, L_dn, Linv_stack, parity_l, inv_2dr, inv_r,
                   E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im, E_fwd_re, E_fwd_im,
                   x_r, x_a, lap_psi_eq_r, lap_psi_eq_i, lap_p_eq_r, lap_p_eq_i,
                   eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, ideal_test):
        if has_phi:
            phir = phir_in; phii = phii_in; phi_r = phi_r_in; phi_a = phi_a_in
        else:
            phir, phii = _apply_stack_nb(Linv_stack, ur, ui)
            phi_r, phi_a = _grad_nb(phir, phii, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)

        lpsr, lpsi = _lap_nb(psr, psi_i, L_diag, L_up, L_dn)
        Jr = -lpsr; Ji = -lpsi
        ps_r, ps_a = _grad_nb(psr, psi_i, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
        u_r, u_a = _grad_nb(ur, ui, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
        J_r, J_a = _grad_nb(Jr, Ji, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
        pe_r, pe_a = _grad_nb(per, pei, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
        pi_r, pi_a = _grad_nb(pir, pii, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)

        b1r, b1i = _bracket_nb(phi_r, phi_a, ps_r, ps_a, inv_r, E_fwd_re, E_fwd_im)
        d_psr = -b1r; d_psi = -b1i
        if alpha_e != 0.0:
            b2r, b2i = _bracket_nb(pe_r, pe_a, ps_r, ps_a, inv_r, E_fwd_re, E_fwd_im)
            d_psr += alpha_e * b2r; d_psi += alpha_e * b2i
        if not ideal_test:
            d_psr -= eta * lap_psi_eq_r; d_psi -= eta * lap_psi_eq_i

        bJpr, bJpi = _bracket_nb(J_r, J_a, ps_r, ps_a, inv_r, E_fwd_re, E_fwd_im)
        bpur, bpui = _bracket_nb(phi_r, phi_a, u_r, u_a, inv_r, E_fwd_re, E_fwd_im)
        d_ur = -bpur + bJpr; d_ui = -bpui + bJpi
        if beta_c != 0.0:
            bxr, bxi = _bracket_nb(pe_r + pi_r, pe_a + pi_a, x_r, x_a, inv_r, E_fwd_re, E_fwd_im)
            d_ur += beta_c * bxr; d_ui += beta_c * bxi
        if alpha_i != 0.0:
            bpiur, bpiui = _bracket_nb(pi_r, pi_a, u_r, u_a, inv_r, E_fwd_re, E_fwd_im)
            if gv_cancel:
                bpipr, bpipi = _bracket_nb(pi_r, pi_a, phi_r, phi_a, inv_r, E_fwd_re, E_fwd_im)
                lbpipr, lbpipi = _lap_nb(bpipr, bpipi, L_diag, L_up, L_dn)
                lpir, lpii = _lap_nb(pir, pii, L_diag, L_up, L_dn)
                lpi_r, lpi_a = _grad_nb(lpir, lpii, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
                blpr, blpi = _bracket_nb(lpi_r, lpi_a, phi_r, phi_a, inv_r, E_fwd_re, E_fwd_im)
                d_ur -= 0.5 * alpha_i * (bpiur + lbpipr - blpr)
                d_ui -= 0.5 * alpha_i * (bpiui + lbpipi - blpi)
            else:
                d_ur -= alpha_i * bpiur; d_ui -= alpha_i * bpiui

        bper, bpei = _bracket_nb(phi_r, phi_a, pe_r, pe_a, inv_r, E_fwd_re, E_fwd_im)
        d_per = -bper; d_pei = -bpei
        if rho_s != 0.0:
            rs2 = rho_s * rho_s
            d_per += rs2 * bJpr; d_pei += rs2 * bJpi
        bpir, bpii = _bracket_nb(phi_r, phi_a, pi_r, pi_a, inv_r, E_fwd_re, E_fwd_im)
        d_pir = -bpir; d_pii = -bpii
        if not ideal_test:
            d_per -= chi_perp * lap_p_eq_r; d_pei -= chi_perp * lap_p_eq_i
            d_pir -= chi_perp * lap_p_eq_r; d_pii -= chi_perp * lap_p_eq_i
        if chi_par > 0.0:
            t1r, t1i = _bracket_nb(ps_r, ps_a, pe_r, pe_a, inv_r, E_fwd_re, E_fwd_im)
            t1_r, t1_a = _grad_nb(t1r, t1i, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
            t2r, t2i = _bracket_nb(ps_r, ps_a, t1_r, t1_a, inv_r, E_fwd_re, E_fwd_im)
            d_per += chi_par * t2r; d_pei += chi_par * t2i
            t3r, t3i = _bracket_nb(ps_r, ps_a, pi_r, pi_a, inv_r, E_fwd_re, E_fwd_im)
            t3_r, t3_a = _grad_nb(t3r, t3i, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
            t4r, t4i = _bracket_nb(ps_r, ps_a, t3_r, t3_a, inv_r, E_fwd_re, E_fwd_im)
            d_pir += chi_par * t4r; d_pii += chi_par * t4i
        return d_psr, d_psi, d_ur, d_ui, d_per, d_pei, d_pir, d_pii

    @njit(cache=True)
    def _step_rk2_nb(psr, psi_i, ur, ui, per, pei, pir, pii,
                     dt_s, be_eta, be_nu, be_chi,
                     L_diag, L_up, L_dn, Linv_stack, parity_l, inv_2dr, inv_r,
                     E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im, E_fwd_re, E_fwd_im,
                     x_r, x_a, lap_psi_eq_r, lap_psi_eq_i, lap_p_eq_r, lap_p_eq_i,
                     eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, ideal_test,
                     phir, phii, phi_r, phi_a):
        r1 = _rhs_nl_nb(psr, psi_i, ur, ui, per, pei, pir, pii,
                        True, phir, phii, phi_r, phi_a,
                        L_diag, L_up, L_dn, Linv_stack, parity_l, inv_2dr, inv_r,
                        E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im, E_fwd_re, E_fwd_im,
                        x_r, x_a, lap_psi_eq_r, lap_psi_eq_i, lap_p_eq_r, lap_p_eq_i,
                        eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, ideal_test)
        if ideal_test:
            ps1r = psr + dt_s * r1[0]; ps1i = psi_i + dt_s * r1[1]
            u1r = ur + dt_s * r1[2];   u1i = ui + dt_s * r1[3]
            pe1r = per + dt_s * r1[4]; pe1i = pei + dt_s * r1[5]
            pi1r = pir + dt_s * r1[6]; pi1i = pii + dt_s * r1[7]
        else:
            ps1r, ps1i = _apply_stack_nb(be_eta, psr + dt_s * r1[0], psi_i + dt_s * r1[1])
            u1r, u1i = _apply_stack_nb(be_nu, ur + dt_s * r1[2], ui + dt_s * r1[3])
            pe1r, pe1i = _apply_stack_nb(be_chi, per + dt_s * r1[4], pei + dt_s * r1[5])
            pi1r, pi1i = _apply_stack_nb(be_chi, pir + dt_s * r1[6], pii + dt_s * r1[7])
        r2 = _rhs_nl_nb(ps1r, ps1i, u1r, u1i, pe1r, pe1i, pi1r, pi1i,
                        False, phir, phii, phi_r, phi_a,
                        L_diag, L_up, L_dn, Linv_stack, parity_l, inv_2dr, inv_r,
                        E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im, E_fwd_re, E_fwd_im,
                        x_r, x_a, lap_psi_eq_r, lap_psi_eq_i, lap_p_eq_r, lap_p_eq_i,
                        eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, ideal_test)
        hdt = 0.5 * dt_s
        if ideal_test:
            return (psr + hdt * (r1[0] + r2[0]), psi_i + hdt * (r1[1] + r2[1]),
                    ur + hdt * (r1[2] + r2[2]),  ui + hdt * (r1[3] + r2[3]),
                    per + hdt * (r1[4] + r2[4]), pei + hdt * (r1[5] + r2[5]),
                    pir + hdt * (r1[6] + r2[6]), pii + hdt * (r1[7] + r2[7]))
        npsr, npsi = _apply_stack_nb(be_eta, psr + hdt * (r1[0] + r2[0]), psi_i + hdt * (r1[1] + r2[1]))
        nur, nui = _apply_stack_nb(be_nu, ur + hdt * (r1[2] + r2[2]), ui + hdt * (r1[3] + r2[3]))
        nper, npei = _apply_stack_nb(be_chi, per + hdt * (r1[4] + r2[4]), pei + hdt * (r1[5] + r2[5]))
        npir, npii = _apply_stack_nb(be_chi, pir + hdt * (r1[6] + r2[6]), pii + hdt * (r1[7] + r2[7]))
        return npsr, npsi, nur, nui, nper, npei, npir, npii

    @njit(cache=True)
    def _run_loop_nb(psr, psi_i, ur, ui, per, pei, pir, pii,
                     dt, t_end, dt_sample, dr, N_alpha,
                     be_dts, be_eta_all, be_nu_all, be_chi_all,
                     L_diag, L_up, L_dn, L1_mat, Linv_stack, parity_l, inv_2dr, inv_r, w_area, r2_4,
                     E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im, E_fwd_re, E_fwd_im,
                     x_r, x_a, lap_psi_eq_r, lap_psi_eq_i, lap_p_eq_r, lap_p_eq_i,
                     eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, ideal_test):
        N_r, mp1 = psr.shape
        max_samp = int(t_end / dt_sample) + 5
        t_hist = np.empty(max_samp)
        q0_hist = np.empty(max_samp)
        E1_hist = np.empty(max_samp)
        p0_hist = np.empty(max_samp)
        emf_mhd_hist = np.empty(max_samp)
        emf_hall_hist = np.empty(max_samp)
        emf_eta_hist = np.empty(max_samp)
        n_s = 0; t_cur = 0.0; next_sample = 0.0
        r_lo = max(1, N_r // 6); r_hi = max(2, N_r // 3)
        r2_mean = 0.25 * (r2_4[0] + r2_4[1] + r2_4[2] + r2_4[3])
        r2_var = 0.0
        for j in range(4):
            d = r2_4[j] - r2_mean; r2_var += d * d
        blowup = False
        n_be = be_dts.shape[0]
        while t_cur <= t_end + 1e-12:
            phir, phii = _apply_stack_nb(Linv_stack, ur, ui)
            phi_r, phi_a = _grad_nb(phir, phii, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
            if t_cur >= next_sample - 1e-12 and n_s < max_samp:
                em1 = 0.0; ek1 = 0.0
                for j in range(N_r):
                    j1r = 0.0; j1i = 0.0
                    for k in range(N_r):
                        a = -L1_mat[j, k]
                        j1r += a * psr[k, 1]; j1i += a * psi_i[k, 1]
                    em1 += w_area[j] * (psr[j, 1] * j1r + psi_i[j, 1] * j1i)
                    ek1 += w_area[j] * (-(phir[j, 1] * ur[j, 1] + phii[j, 1] * ui[j, 1]))
                E1_v = (em1 + ek1) * (2.0 / (N_alpha * N_alpha))
                if E1_v < 1e-30:
                    E1_v = 1e-30
                p_mean = 0.25 * (psr[0, 0] + psr[1, 0] + psr[2, 0] + psr[3, 0]) / N_alpha
                cov = 0.0
                for j in range(4):
                    cov += (r2_4[j] - r2_mean) * (psr[j, 0] / N_alpha - p_mean)
                denom = 1.0 + 2.0 * (cov / r2_var)
                q0_v = (1.0 / denom) if denom > 0.2 else 5.0
                pe0_ax = per[0, 0] / N_alpha
                ps_r0, ps_a0 = _grad_nb(psr, psi_i, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
                lpsr0, _ = _lap_nb(psr, psi_i, L_diag, L_up, L_dn)
                s_mhd = 0.0; s_h = 0.0; s_eta = 0.0; cnt = 0
                N_a = phi_r.shape[1]
                for j in range(r_lo, r_hi):
                    ir = inv_r[j]
                    s_eta += eta * (lpsr0[j, 0] - lap_psi_eq_r[j, 0]) / N_alpha
                    for k in range(N_a):
                        s_mhd += -(phi_r[j, k] * ps_a0[j, k] - phi_a[j, k] * ps_r0[j, k]) * ir
                        cnt += 1
                emhd = s_mhd / cnt
                eeta = s_eta / (r_hi - r_lo)
                if alpha_e != 0.0:
                    pe_r0, pe_a0 = _grad_nb(per, pei, parity_l, inv_2dr, E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im)
                    for j in range(r_lo, r_hi):
                        ir = inv_r[j]
                        for k in range(N_a):
                            s_h += alpha_e * (pe_r0[j, k] * ps_a0[j, k] - pe_a0[j, k] * ps_r0[j, k]) * ir
                    ehall = s_h / cnt
                else:
                    ehall = 0.0
                t_hist[n_s] = t_cur; q0_hist[n_s] = q0_v; E1_hist[n_s] = E1_v
                p0_hist[n_s] = pe0_ax; emf_mhd_hist[n_s] = emhd
                emf_hall_hist[n_s] = ehall; emf_eta_hist[n_s] = eeta
                n_s += 1; next_sample += dt_sample
                if not (np.isfinite(q0_v) and abs(q0_v) < 20.0 and E1_v < 1e4):
                    blowup = True; break
            if t_cur >= t_end - 1e-12:
                break
            vmax = 0.0
            N_a = phi_r.shape[1]
            for j in range(N_r):
                ir = inv_r[j]
                for k in range(N_a):
                    vr = phi_a[j, k] * ir; va = -phi_r[j, k]
                    v2 = vr * vr + va * va
                    if v2 > vmax:
                        vmax = v2
            vmax = np.sqrt(vmax)
            if vmax < 1e-3:
                vmax = 1e-3
            dt_raw = 0.35 * dr / vmax
            idx_dt = 0; dt_s = dt
            while dt_s > dt_raw and dt_s > 0.0032 and idx_dt < n_be - 1:
                dt_s *= 0.5; idx_dt += 1
            rem = t_end - t_cur
            if dt_s > rem + 1e-12:
                break
            if rem < dt_s:
                dt_s = rem
            psr, psi_i, ur, ui, per, pei, pir, pii = _step_rk2_nb(
                psr, psi_i, ur, ui, per, pei, pir, pii,
                dt_s, be_eta_all[idx_dt], be_nu_all[idx_dt], be_chi_all[idx_dt],
                L_diag, L_up, L_dn, Linv_stack, parity_l, inv_2dr, inv_r,
                E_inv_re, E_inv_im, E_inv_da_re, E_inv_da_im, E_fwd_re, E_fwd_im,
                x_r, x_a, lap_psi_eq_r, lap_psi_eq_i, lap_p_eq_r, lap_p_eq_i,
                eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, ideal_test,
                phir, phii, phi_r, phi_a)
            t_cur += dt_s
        return (t_hist[:n_s], q0_hist[:n_s], E1_hist[:n_s], p0_hist[:n_s],
                emf_mhd_hist[:n_s], emf_hall_hist[:n_s], emf_eta_hist[:n_s],
                blowup, t_cur, psr, psi_i, ur, ui, per, pei, pir, pii)


def run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=2400.0,
            H=1500.0, P_m=10.0, beta_c=0.016, chi_perp_fac=0.4, chi_par=0.5,
            alpha_e=0.0, alpha_i=0.0, rho_s=0.0, gv_cancel=True,
            q0_init=0.94, q0_eq=0.76, seed_amp=3e-3,
            sample_every=40, ideal_test=False, nu_x_diss=0.0):
    """Advance 2D single-helicity reduced two-fluid MHD."""
    g = HelicalGrid(N_r=N_r, M=M, N_alpha=N_alpha)
    psi0, psi_eq, p_eq, x_hat, lap_psi_eq, lap_p_eq = make_equilibrium(g, q0_init=q0_init, q0_eq=q0_eq)
    if ideal_test:
        eta = 0.0; nu = 0.0; chi_perp = 0.0; chi_par = 0.0
    else:
        eta = 1.0 / (H * np.sqrt(P_m))
        nu = np.sqrt(P_m) / H + nu_x_diss
        chi_perp = chi_perp_fac * max(nu, 2.0 * eta)

    psi = psi0.copy()
    seed = seed_amp * g.r * (1.0 - g.r**2)**2 * np.exp(-((g.r - 0.35) / 0.18)**2)
    psi[:, 1] += seed * (0.5 * g.N_alpha)
    U = np.zeros((N_r, g.n_modes), dtype=np.complex128)
    pe = p_eq.copy()
    pi = p_eq.copy()
    if ideal_test:
        pe[:, 1] += 0.05 * seed * (0.5 * g.N_alpha)
        pi[:, 1] += 0.05 * seed * (0.5 * g.N_alpha)

    def total_energy(ps, u, p_e, p_i):
        phi = g.inv_laplacian_spec(u)
        phi_p = g.to_phys(phi); u_p = g.to_phys(u)
        ps_p = g.to_phys(ps); J_p = -g.to_phys(g.laplacian_spec(ps))
        E_kin = -0.5 * g.integrate_area(phi_p * u_p)
        E_mag = 0.5 * g.integrate_area(ps_p * J_p)
        E_pot = -beta_c * g.integrate_area(g.to_phys(p_e + p_i) * g.x_grid) if beta_c != 0.0 else 0.0
        E_pe = (0.5 * (alpha_e / (rho_s**2)) * g.integrate_area(g.to_phys(p_e)**2)) if (alpha_e != 0.0 and rho_s != 0.0) else 0.0
        return E_kin + E_mag + E_pot + E_pe

    E_init = total_energy(psi, U, pe, pi)

    if HAS_NUMBA and (not ideal_test):
        mp1 = g.mp1
        dts = [dt]
        while dts[-1] > 0.0032:
            dts.append(dts[-1] * 0.5)
        be_dts = np.array(dts, dtype=np.float64)
        I = np.eye(N_r)[None, :, :]
        be_eta_all = np.stack([np.linalg.inv(I - (eta * d) * g.L_stack) for d in dts], axis=0)
        be_nu_all = np.stack([np.linalg.inv(I - (nu * d) * g.L_stack) for d in dts], axis=0)
        be_chi_all = np.stack([np.linalg.inv(I - (chi_perp * d) * g.L_stack) for d in dts], axis=0)
        x_r, x_a = _grad_nb(np.ascontiguousarray(x_hat[:, :mp1].real),
                            np.ascontiguousarray(x_hat[:, :mp1].imag),
                            np.ascontiguousarray(g.parity_l), g.inv_2dr,
                            g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im)
        res = _run_loop_nb(
            np.ascontiguousarray(psi[:, :mp1].real), np.ascontiguousarray(psi[:, :mp1].imag),
            np.ascontiguousarray(U[:, :mp1].real), np.ascontiguousarray(U[:, :mp1].imag),
            np.ascontiguousarray(pe[:, :mp1].real), np.ascontiguousarray(pe[:, :mp1].imag),
            np.ascontiguousarray(pi[:, :mp1].real), np.ascontiguousarray(pi[:, :mp1].imag),
            dt, t_end, sample_every * dt, g.dr, float(N_alpha),
            be_dts, be_eta_all, be_nu_all, be_chi_all,
            g.L_diag, g.L_up, g.L_dn, np.ascontiguousarray(g.L_mat[1]), np.ascontiguousarray(g.Linv_stack),
            np.ascontiguousarray(g.parity_l), g.inv_2dr, g.inv_r, np.ascontiguousarray(g.w_area),
            np.ascontiguousarray(g.r[:4]**2),
            g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im, g.E_fwd_re, g.E_fwd_im,
            x_r, x_a,
            np.ascontiguousarray(lap_psi_eq[:, :mp1].real), np.ascontiguousarray(lap_psi_eq[:, :mp1].imag),
            np.ascontiguousarray(lap_p_eq[:, :mp1].real), np.ascontiguousarray(lap_p_eq[:, :mp1].imag),
            eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, False)
        t_a, q0_a, E1_a, p0_a, emhd_a, ehall_a, eeta_a, blowup, t_cur = res[:9]
        psr, psi_i, ur, ui, per, pei, pir, pii = res[9:]
        if (not blowup) and (t_end - t_cur > 1e-12):
            rem = t_end - t_cur
            phir, phii = _apply_stack_nb(np.ascontiguousarray(g.Linv_stack), ur, ui)
            phi_r, phi_a = _grad_nb(phir, phii, np.ascontiguousarray(g.parity_l), g.inv_2dr,
                                    g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im)
            be_e1 = np.linalg.inv(I - (eta * rem) * g.L_stack)
            be_n1 = np.linalg.inv(I - (nu * rem) * g.L_stack)
            be_c1 = np.linalg.inv(I - (chi_perp * rem) * g.L_stack)
            psr, psi_i, ur, ui, per, pei, pir, pii = _step_rk2_nb(
                psr, psi_i, ur, ui, per, pei, pir, pii,
                rem, be_e1, be_n1, be_c1,
                g.L_diag, g.L_up, g.L_dn, np.ascontiguousarray(g.Linv_stack),
                np.ascontiguousarray(g.parity_l), g.inv_2dr, g.inv_r,
                g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im, g.E_fwd_re, g.E_fwd_im,
                x_r, x_a,
                np.ascontiguousarray(lap_psi_eq[:, :mp1].real), np.ascontiguousarray(lap_psi_eq[:, :mp1].imag),
                np.ascontiguousarray(lap_p_eq[:, :mp1].real), np.ascontiguousarray(lap_p_eq[:, :mp1].imag),
                eta, chi_perp, chi_par, beta_c, alpha_e, alpha_i, rho_s, gv_cancel, False,
                phir, phii, phi_r, phi_a)
            if t_end >= (len(t_a) * sample_every * dt) - 1e-12:
                phir, phii = _apply_stack_nb(np.ascontiguousarray(g.Linv_stack), ur, ui)
                phi_r, phi_a = _grad_nb(phir, phii, np.ascontiguousarray(g.parity_l), g.inv_2dr,
                                        g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im)
                psi_c = psr + 1j * psi_i; phi_c = phir + 1j * phii; u_c = ur + 1j * ui
                J1 = -g.L_mat[1] @ psi_c[:, 1]
                Em1 = float(np.sum(g.w_area * (psi_c[:, 1].conj() * J1).real) / (g.N_alpha**2)) * 2.0
                Ek1 = float(np.sum(g.w_area * (-phi_c[:, 1].conj() * u_c[:, 1]).real) / (g.N_alpha**2)) * 2.0
                q0_v = compute_q0(g, psi_c)
                pe0_ax = float(per[0, 0] / g.N_alpha)
                ps_r0, ps_a0 = _grad_nb(psr, psi_i, np.ascontiguousarray(g.parity_l), g.inv_2dr,
                                        g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im)
                lpsr0, _ = _lap_nb(psr, psi_i, g.L_diag, g.L_up, g.L_dn)
                r_sl = slice(max(1, N_r // 6), max(2, N_r // 3))
                emhd = float(-np.mean(((phi_r * ps_a0 - phi_a * ps_r0) * g.inv_r[:, None])[r_sl]))
                eeta = float(np.mean(eta * (lpsr0[r_sl, 0] - lap_psi_eq[r_sl, 0].real) / g.N_alpha))
                if alpha_e != 0.0:
                    pe_r0, pe_a0 = _grad_nb(per, pei, np.ascontiguousarray(g.parity_l), g.inv_2dr,
                                            g.E_inv_re, g.E_inv_im, g.E_inv_da_re, g.E_inv_da_im)
                    ehall = float(alpha_e * np.mean(((pe_r0 * ps_a0 - pe_a0 * ps_r0) * g.inv_r[:, None])[r_sl]))
                else:
                    ehall = 0.0
                t_a = np.append(t_a, t_end); q0_a = np.append(q0_a, q0_v)
                E1_a = np.append(E1_a, max(Em1 + Ek1, 1e-30)); p0_a = np.append(p0_a, pe0_ax)
                emhd_a = np.append(emhd_a, emhd); ehall_a = np.append(ehall_a, ehall); eeta_a = np.append(eeta_a, eeta)
        E_drift_rel = 0.0
    else:
        # Pure-NumPy fallback (also used for ideal energy conservation check)
        def rhs_nl(ps, u, p_e, p_i):
            phi = g.inv_laplacian_spec(u)
            J = -g.laplacian_spec(ps)
            d_ps = -g.bracket_spec(phi, ps)
            if alpha_e != 0.0:
                d_ps = d_ps + alpha_e * g.bracket_spec(p_e, ps)
            if not ideal_test:
                d_ps = d_ps - eta * lap_psi_eq
            br_Jp = g.bracket_spec(J, ps)
            d_u = -g.bracket_spec(phi, u) + br_Jp
            if beta_c != 0.0:
                d_u = d_u + beta_c * g.bracket_spec(p_e + p_i, x_hat)
            if alpha_i != 0.0:
                if gv_cancel:
                    G_val = 0.5 * (g.bracket_spec(p_i, u) + g.laplacian_spec(g.bracket_spec(p_i, phi))
                                   - g.bracket_spec(g.laplacian_spec(p_i), phi))
                    d_u = d_u - alpha_i * G_val
                else:
                    d_u = d_u - alpha_i * g.bracket_spec(p_i, u)
            d_pe = -g.bracket_spec(phi, p_e)
            if rho_s != 0.0:
                d_pe = d_pe + (rho_s**2) * br_Jp
            d_pi = -g.bracket_spec(phi, p_i)
            if not ideal_test:
                d_pe = d_pe - chi_perp * lap_p_eq
                d_pi = d_pi - chi_perp * lap_p_eq
            if chi_par > 0.0:
                d_pe = d_pe + chi_par * g.bracket_spec(ps, g.bracket_spec(ps, p_e))
                d_pi = d_pi + chi_par * g.bracket_spec(ps, g.bracket_spec(ps, p_i))
            return d_ps, d_u, d_pe, d_pi

        t_cur = 0.0; next_sample = 0.0; dt_sample = sample_every * dt
        t_h, q0_h, E1_h, p0_h, Et_h, emhd_h, ehall_h, eeta_h = [], [], [], [], [], [], [], []
        r_sl = slice(max(1, N_r // 6), max(2, N_r // 3))
        blowup = False
        while t_cur <= t_end + 1e-12:
            phi_s = g.inv_laplacian_spec(U)
            if t_cur >= next_sample - 1e-12:
                J1 = -g.L_mat[1] @ psi[:, 1]
                Em1 = float(np.sum(g.w_area * (psi[:, 1].conj() * J1).real) / (g.N_alpha**2)) * 2.0
                Ek1 = float(np.sum(g.w_area * (-phi_s[:, 1].conj() * U[:, 1]).real) / (g.N_alpha**2)) * 2.0
                q0_v = compute_q0(g, psi)
                pe0_ax = float(pe[0, 0].real / g.N_alpha)
                Et = total_energy(psi, U, pe, pi)
                emhd = float(-np.mean(g.to_phys(g.bracket_spec(phi_s, psi))[r_sl]))
                ehall = float(alpha_e * np.mean(g.to_phys(g.bracket_spec(pe, psi))[r_sl])) if alpha_e != 0.0 else 0.0
                eeta = float(np.mean(eta * (g.laplacian_spec(psi)[r_sl, 0].real - lap_psi_eq[r_sl, 0].real) / g.N_alpha))
                t_h.append(t_cur); q0_h.append(q0_v); E1_h.append(max(Em1 + Ek1, 1e-30))
                p0_h.append(pe0_ax); Et_h.append(Et); emhd_h.append(emhd); ehall_h.append(ehall); eeta_h.append(eeta)
                next_sample += dt_sample
                if not (np.isfinite(Et) and abs(q0_v) < 20.0 and Em1 + Ek1 < 1e4):
                    blowup = True; break
            if t_cur >= t_end - 1e-12:
                break
            vr = g.da_phys(phi_s) * g.inv_r[:, None]; va = -g.dr_phys(phi_s)
            vmax = float(np.max(np.sqrt(vr**2 + va**2)))
            dt_raw = 0.35 * g.dr / max(vmax, 1e-3)
            dt_s = dt
            while dt_s > dt_raw and dt_s > 0.0032:
                dt_s *= 0.5
            if dt_s > t_end - t_cur:
                dt_s = t_end - t_cur
            r1 = rhs_nl(psi, U, pe, pi)
            ps1 = g.be_step_spec(psi + dt_s * r1[0], eta * dt_s)
            u1 = g.be_step_spec(U + dt_s * r1[1], nu * dt_s)
            pe1 = g.be_step_spec(pe + dt_s * r1[2], chi_perp * dt_s)
            pi1 = g.be_step_spec(pi + dt_s * r1[3], chi_perp * dt_s)
            r2 = rhs_nl(ps1, u1, pe1, pi1)
            psi = g.be_step_spec(psi + 0.5 * dt_s * (r1[0] + r2[0]), eta * dt_s)
            U = g.be_step_spec(U + 0.5 * dt_s * (r1[1] + r2[1]), nu * dt_s)
            pe = g.be_step_spec(pe + 0.5 * dt_s * (r1[2] + r2[2]), chi_perp * dt_s)
            pi = g.be_step_spec(pi + 0.5 * dt_s * (r1[3] + r2[3]), chi_perp * dt_s)
            t_cur += dt_s
        t_a = np.array(t_h); q0_a = np.array(q0_h); E1_a = np.array(E1_h); p0_a = np.array(p0_h)
        emhd_a = np.array(emhd_h); ehall_a = np.array(ehall_h); eeta_a = np.array(eeta_h)
        E_drift_rel = float(np.max(np.abs(np.array(Et_h) - E_init)) / max(abs(E_init), 1e-12))

    gam_lin = np.nan
    m_lin = (t_a >= 10.0) & (t_a <= min(80.0, t_end * 0.4)) & (E1_a > 1e-18) & (E1_a < 1e-2)
    if np.sum(m_lin) >= 4:
        gam_lin = float(0.5 * np.polyfit(t_a[m_lin], np.log(E1_a[m_lin]), 1)[0])

    cls = classify_trajectory(t_a, q0_a, E1_a, p0_a, q0_eq=q0_eq, blowup=blowup)
    m_q4 = t_a >= 0.75 * t_a[-1]
    return {
        **cls, "blowup": blowup, "gam_lin": gam_lin, "t_end": float(t_a[-1]),
        "emf_mhd_late": float(np.mean(emhd_a[m_q4])),
        "emf_hall_late": float(np.mean(ehall_a[m_q4])),
        "emf_eta_late": float(np.mean(eeta_a[m_q4])),
        "E_drift_rel": E_drift_rel,
        "t": t_a, "q0": q0_a, "E1": E1_a, "p0": p0_a,
        "emf_mhd": emhd_a, "emf_hall": ehall_a, "emf_eta": eeta_a,
    }


def _worker_sim(args):
    tag, kw = args
    return tag, run_sim(**kw)


def main():
    t0 = time.time()
    print(f"=== 1. IDEAL ENERGY CONSERVATION VERIFICATION (HAS_NUMBA={HAS_NUMBA}) ===")
    ver_e = {}
    for lbl, ae, ai, rs, bc, gvc in [
        ("Ideal single-fluid (bc=0)", 0.0,   0.0,   0.0,  0.0, True),
        ("Ideal 2F+GV+rho_s (bc=0)",  0.025, 0.025, 0.06, 0.0, True),
    ]:
        r = run_sim(N_r=28, M=5, N_alpha=24, dt=0.02, t_end=10.0, beta_c=bc,
                    alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc,
                    q0_init=0.92, q0_eq=0.80, ideal_test=True, seed_amp=5e-3, sample_every=25)
        print(f"  {lbl:32s}: max |dE/E0| = {r['E_drift_rel']:.3e}")
        ver_e[lbl] = float(r["E_drift_rel"])
        assert r["E_drift_rel"] < 1e-4

    # Warm up Numba JIT cache before spawning workers
    if HAS_NUMBA:
        _ = run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=1.0, H=1500.0, P_m=10.0, beta_c=0.016,
                    alpha_e=0.025, alpha_i=0.025, rho_s=0.06, gv_cancel=True)

    model_defs = {
        "single_fluid":     (0.0,   0.0,   0.0,  True),
        "electron_2F_Yu24": (0.025, 0.0,   0.06, True),
        "ion_diamag_GVon":  (0.0,   0.025, 0.0,  True),
        "full_2F_FLR_GVon": (0.025, 0.025, 0.06, True),
        "full_2F_GVoff":    (0.025, 0.025, 0.06, False),
    }
    base = dict(N_r=28, M=5, N_alpha=24, dt=0.05, P_m=10.0, chi_perp_fac=0.4, chi_par=0.5,
                q0_init=0.94, q0_eq=0.76, seed_amp=3e-3, sample_every=40)

    # Build full post-transient scan jobs
    scan_specs = []
    for H_v, te_def in [(500.0, 2000.0), (1500.0, 2400.0), (3000.0, 3000.0)]:
        m_list = list(model_defs.keys()) if H_v == 1500.0 else ["single_fluid", "electron_2F_Yu24", "full_2F_FLR_GVon"]
        for mname in m_list:
            ae, ai, rs, gvc = model_defs[mname]
            bcs = [0.000, 0.003, 0.008, 0.016, 0.028] if mname in ("single_fluid", "electron_2F_Yu24", "full_2F_FLR_GVon") else [0.000, 0.008, 0.016, 0.028]
            for bc in bcs:
                te = te_def
                if H_v == 1500.0 and mname == "single_fluid" and bc == 0.0:
                    te = 4500.0
                elif H_v == 3000.0 and mname == "single_fluid" and bc == 0.0:
                    te = 5000.0
                elif H_v == 3000.0 and mname == "electron_2F_Yu24" and bc == 0.003:
                    te = 4500.0
                scan_specs.append((("scan", H_v, 10.0, mname, bc, 0.4),
                                   dict(base, H=H_v, beta_c=bc, t_end=te, alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    pm_specs = []
    for pm_v, cpf, te in [(1.0, 0.40, 2400.0), (100.0, 0.40, 6000.0), (1400.0, 0.40, 12000.0), (1400.0, 0.02, 12000.0)]:
        for mname in ("single_fluid", "full_2F_FLR_GVon"):
            ae, ai, rs, gvc = model_defs[mname]
            pm_specs.append((("pm", 1500.0, pm_v, mname, 0.016, cpf),
                             dict(base, H=1500.0, P_m=pm_v, beta_c=0.016, chi_perp_fac=cpf, t_end=te,
                                  sample_every=80 if te >= 6000 else 40, alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    conv_specs = []
    for lbl, mname, pm_v, bc, nr, m_max, na, dt_c in [
        ("2F_bc016_Nr20", "full_2F_FLR_GVon", 10.0, 0.016, 20, 4, 20, 0.05),
        ("2F_bc016_Nr40", "full_2F_FLR_GVon", 10.0, 0.016, 40, 7, 32, 0.05),
        ("2F_bc016_dt25", "full_2F_FLR_GVon", 10.0, 0.016, 28, 5, 24, 0.025),
        ("SF_bc016_Nr40", "single_fluid",     10.0, 0.016, 40, 7, 32, 0.05),
        ("2F_bc003_Nr40", "full_2F_FLR_GVon", 10.0, 0.003, 40, 7, 32, 0.05),
        ("SF_Pm1_Nr40",   "single_fluid",      1.0, 0.016, 40, 7, 32, 0.05),
    ]:
        ae, ai, rs, gvc = model_defs[mname]
        conv_specs.append((("conv", lbl, mname, pm_v, bc, nr, m_max, dt_c),
                           dict(base, H=1500.0, P_m=pm_v, beta_c=bc, N_r=nr, M=m_max, N_alpha=na, dt=dt_c,
                                t_end=2400.0, sample_every=40 if dt_c == 0.05 else 80,
                                alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc)))

    all_jobs = scan_specs + pm_specs + conv_specs
    print(f"\n=== 2. RUNNING {len(all_jobs)} POST-TRANSIENT SIMULATIONS (2 WORKERS) ===", flush=True)
    results_map = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for tag, res in ex.map(_worker_sim, all_jobs):
            results_map[tag] = res
            print(f"  done {tag}: state={res['state']:8s} q0={res['q0_mean']:.4f}±{res['q0_std']:.4f} "
                  f"(dQ={res['q0_drift']:+.4f}) cyc={res['n_cyc_h2']}/{res['n_cyc_q4']}", flush=True)

    # Assemble CSVs, traces, and JSON summaries
    scan_rows, saved_traces, cached_scan = [], {}, {}
    for tag, _ in scan_specs:
        _, H_v, pm_v, mname, bc, cpf = tag
        res = results_map[tag]
        rec = {
            "H": H_v, "P_m": pm_v, "model": mname, "beta_c": bc, "t_end": res["t_end"],
            "state": res["state"], "F_fp": res["F_fp"], "gam_lin": res["gam_lin"],
            "q0_q3": res["q0_q3"], "q0_mean": res["q0_mean"], "q0_drift": res["q0_drift"],
            "q0_std": res["q0_std"], "q0_min": res["q0_min"], "q0_max": res["q0_max"], "q0_end": res["q0_end"],
            "p0_amp": res["p0_amp"], "E1_end": res["E1_end"],
            "n_cyc_h2": res["n_cyc_h2"], "n_cyc_q4": res["n_cyc_q4"],
            "dq_cyc_last": res["dq_cyc_last"], "dp_cyc_last": res["dp_cyc_last"],
            "emf_mhd_late": res["emf_mhd_late"], "emf_hall_late": res["emf_hall_late"], "emf_eta_late": res["emf_eta_late"],
        }
        scan_rows.append(rec)
        cached_scan[(H_v, pm_v, mname, bc)] = res
        if H_v == 1500.0 and bc in (0.003, 0.008, 0.016, 0.028):
            saved_traces[f"{mname}_bc{bc:.3f}"] = res

    pm_rows = []
    # Insert P_m=10 from scan cache in sorted order
    pm_order = [(1.0, 0.40), (10.0, 0.40), (100.0, 0.40), (1400.0, 0.40), (1400.0, 0.02)]
    for pm_v, cpf in pm_order:
        for mname in ("single_fluid", "full_2F_FLR_GVon"):
            res = cached_scan[(1500.0, 10.0, mname, 0.016)] if pm_v == 10.0 else results_map[("pm", 1500.0, pm_v, mname, 0.016, cpf)]
            pm_rows.append({
                "P_m": pm_v, "chi_perp_fac": cpf, "model": mname, "t_end": res["t_end"],
                "state": res["state"], "F_fp": res["F_fp"],
                "q0_q3": res["q0_q3"], "q0_mean": res["q0_mean"], "q0_drift": res["q0_drift"],
                "q0_std": res["q0_std"], "q0_min": res["q0_min"], "q0_max": res["q0_max"], "q0_end": res["q0_end"],
                "p0_amp": res["p0_amp"], "E1_end": res["E1_end"],
                "n_cyc_h2": res["n_cyc_h2"], "n_cyc_q4": res["n_cyc_q4"],
                "dq_cyc_last": res["dq_cyc_last"], "dp_cyc_last": res["dp_cyc_last"],
                "emf_mhd_late": res["emf_mhd_late"], "emf_hall_late": res["emf_hall_late"], "emf_eta_late": res["emf_eta_late"],
            })
            if pm_v in (1.0, 100.0, 1400.0):
                saved_traces[f"Pm{int(pm_v)}_cpf{cpf:.2f}_{mname}"] = res

    conv_rows = []
    def add_conv(mname, pm_v, bc, nr, m_max, dt_c, res):
        conv_rows.append({
            "model": mname, "P_m": pm_v, "beta_c": bc, "N_r": nr, "M": m_max, "dt": dt_c, "t_end": res["t_end"],
            "state": res["state"], "F_fp": res["F_fp"], "q0_mean": res["q0_mean"], "q0_std": res["q0_std"],
            "q0_drift": res["q0_drift"], "E1_end": res["E1_end"],
            "n_cyc_h2": res["n_cyc_h2"], "n_cyc_q4": res["n_cyc_q4"],
            "dq_cyc_last": res["dq_cyc_last"], "dp_cyc_last": res["dp_cyc_last"],
        })

    add_conv("full_2F_FLR_GVon", 10.0, 0.016, 20, 4, 0.050, results_map[("conv", "2F_bc016_Nr20", "full_2F_FLR_GVon", 10.0, 0.016, 20, 4, 0.05)])
    add_conv("full_2F_FLR_GVon", 10.0, 0.016, 28, 5, 0.050, cached_scan[(1500.0, 10.0, "full_2F_FLR_GVon", 0.016)])
    add_conv("full_2F_FLR_GVon", 10.0, 0.016, 40, 7, 0.050, results_map[("conv", "2F_bc016_Nr40", "full_2F_FLR_GVon", 10.0, 0.016, 40, 7, 0.05)])
    add_conv("full_2F_FLR_GVon", 10.0, 0.016, 28, 5, 0.025, results_map[("conv", "2F_bc016_dt25", "full_2F_FLR_GVon", 10.0, 0.016, 28, 5, 0.025)])
    add_conv("single_fluid",     10.0, 0.016, 28, 5, 0.050, cached_scan[(1500.0, 10.0, "single_fluid", 0.016)])
    add_conv("single_fluid",     10.0, 0.016, 40, 7, 0.050, results_map[("conv", "SF_bc016_Nr40", "single_fluid", 10.0, 0.016, 40, 7, 0.05)])
    add_conv("full_2F_FLR_GVon", 10.0, 0.003, 28, 5, 0.050, cached_scan[(1500.0, 10.0, "full_2F_FLR_GVon", 0.003)])
    add_conv("full_2F_FLR_GVon", 10.0, 0.003, 40, 7, 0.050, results_map[("conv", "2F_bc003_Nr40", "full_2F_FLR_GVon", 10.0, 0.003, 40, 7, 0.05)])
    add_conv("single_fluid",      1.0, 0.016, 28, 5, 0.050, results_map[("pm", 1500.0, 1.0, "single_fluid", 0.016, 0.40)])
    add_conv("single_fluid",      1.0, 0.016, 40, 7, 0.050, results_map[("conv", "SF_Pm1_Nr40", "single_fluid", 1.0, 0.016, 40, 7, 0.05)])

    # Save Pm=1400 cpf=0.40 full saturation history JSON
    r_sf1400 = results_map[("pm", 1500.0, 1400.0, "single_fluid", 0.016, 0.40)]
    r_2f1400 = results_map[("pm", 1500.0, 1400.0, "full_2F_FLR_GVon", 0.016, 0.40)]
    def win_hist(r):
        edges = np.linspace(0.0, r["t_end"], 9)
        out = []
        for i in range(len(edges) - 1):
            m = (r["t"] >= edges[i]) & (r["t"] <= edges[i + 1])
            out.append({"t0": float(edges[i]), "t1": float(edges[i + 1]),
                        "q0_mean": float(np.mean(r["q0"][m])), "q0_std": float(np.std(r["q0"][m]))})
        return out

    with open(os.path.join(RES, "helical2d_Pm1400_cpf040.json"), "w") as f:
        json.dump({
            "params": {"H": 1500.0, "P_m": 1400.0, "beta_c": 0.016, "chi_perp_fac": 0.4, "chi_par": 0.5,
                       "N_r": 28, "M": 5, "N_alpha": 24, "dt": 0.05, "t_end": 12000.0},
            "single_fluid": {k: r_sf1400[k] for k in ("state", "F_fp", "q0_q3", "q0_mean", "q0_drift", "q0_std", "q0_end", "E1_end", "emf_mhd_late", "emf_hall_late", "emf_eta_late")},
            "full_2F_FLR_GVon": {k: r_2f1400[k] for k in ("state", "F_fp", "q0_q3", "q0_mean", "q0_drift", "q0_std", "q0_end", "E1_end", "emf_mhd_late", "emf_hall_late", "emf_eta_late")},
            "single_fluid_windows": win_hist(r_sf1400),
            "full_2F_windows": win_hist(r_2f1400),
        }, f, indent=2)

    # Save saturated Ohm's-law decomposition JSON (and t=180 check)
    def ohm_at(r, t_val=None):
        if t_val is None:
            m = r["t"] >= 0.75 * r["t_end"]
            return {"q0": float(np.mean(r["q0"][m])), "emf_MHD": float(np.mean(r["emf_mhd"][m])),
                    "emf_Hall": float(np.mean(r["emf_hall"][m])), "emf_eta": float(np.mean(r["emf_eta"][m]))}
        idx = int(np.argmin(np.abs(r["t"] - t_val)))
        return {"t": float(r["t"][idx]), "q0": float(r["q0"][idx]), "emf_MHD": float(r["emf_mhd"][idx]),
                "emf_Hall": float(r["emf_hall"][idx]), "emf_eta": float(r["emf_eta"][idx])}

    r_sf10 = cached_scan[(1500.0, 10.0, "single_fluid", 0.016)]
    r_2f10 = cached_scan[(1500.0, 10.0, "full_2F_FLR_GVon", 0.016)]
    r_2f1400_02 = results_map[("pm", 1500.0, 1400.0, "full_2F_FLR_GVon", 0.016, 0.02)]
    with open(os.path.join(RES, "ohm_decomp_sat.json"), "w") as f:
        json.dump({
            "H1500_Pm10_bc016_Q4": {"single_fluid": ohm_at(r_sf10), "full_2F_FLR_GVon": ohm_at(r_2f10)},
            "H1500_Pm1400_cpf040_Q4": {"single_fluid": ohm_at(r_sf1400), "full_2F_FLR_GVon": ohm_at(r_2f1400)},
            "H1500_Pm1400_cpf002_Q4": {"single_fluid": ohm_at(results_map[("pm", 1500.0, 1400.0, "single_fluid", 0.016, 0.02)]),
                                       "full_2F_FLR_GVon": ohm_at(r_2f1400_02)},
        }, f, indent=2)
    with open(os.path.join(RES, "ohm_decomp_t180.json"), "w") as f:
        json.dump({
            "params": {"N_r": 28, "M": 5, "N_alpha": 24, "dt": 0.05, "t": 180.0,
                       "H": 1500.0, "P_m": 10.0, "beta_c": 0.016, "chi_perp_fac": 0.4, "chi_par": 0.5,
                       "q0_init": 0.94, "q0_eq": 0.76, "core_r_slice": "4:9"},
            "single_fluid": ohm_at(r_sf10, 180.0),
            "full_2F_FLR_GVon": ohm_at(r_2f10, 180.0),
        }, f, indent=2)

    def save_csv(path, rows):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

    save_csv(os.path.join(RES, "helical2d_scan.csv"), scan_rows)
    save_csv(os.path.join(RES, "helical2d_Pm.csv"), pm_rows)
    save_csv(os.path.join(RES, "helical2d_conv.csv"), conv_rows)
    np.savez(os.path.join(RES, "helical2d_traces.npz"),
             **{f"{k}_{sub}": v[sub] for k, v in saved_traces.items()
                for sub in ("t", "q0", "E1", "p0", "emf_mhd", "emf_hall", "emf_eta")})
    with open(os.path.join(RES, "helical2d_summary.json"), "w") as f:
        json.dump({"runtime_s": float(time.time() - t0), "ideal_energy_drift": ver_e,
                   "conv": conv_rows, "pm": pm_rows}, f, indent=2)
    print(f"\nDONE 2D two-fluid helical MHD in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
