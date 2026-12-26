#!/usr/bin/env python3
"""2D single-helicity (r, alpha = theta - zeta) cylindrical reduced two-fluid MHD solver for PC-011289.

Solves the 4-field canonical reduced two-fluid MHD system (Hazeltine-Hsu-Morrison 1987;
Fitzpatrick 1994; Grasso et al. 2001; Yu, Gunter & Lackner 2024 Nucl. Fusion 64, 086053 [ad5c7e],
extended here with WARM IONS T_i = T_e, exact energy-conserving gyro-viscous cancellation,
and high magnetic Prandtl number P_m = nu / eta up to 1400 as in Zhang et al. 2026 [ae7613]):

  d_t psi_* = -[phi, psi_*] + alpha_e [p_e, psi_*] + eta * (lap(psi_*) - lap(psi_eq))
  d_t U     = -[phi, U] - alpha_i * G(p_i, phi) + [J, psi_*] + beta_c * [p_e + p_i, r cos alpha] + nu * lap(U)
  d_t p_e   = -[phi, p_e] + rho_s^2 * [J, psi_*] + chi_perp * lap(p_e - p_eq) + chi_par * [psi_*, [psi_*, p_e]]
  d_t p_i   = -[phi, p_i] + chi_perp * lap(p_i - p_eq) + chi_par * [psi_*, [psi_*, p_i]]

where U = lap(phi), J = -lap(psi_*), [f,g] = (1/r)(f_r g_a - f_a g_r), and
  G(p_i, phi) = 0.5 * ([p_i, U] + lap([p_i, phi]) - [lap(p_i), phi])
is the EXACT energy-conserving gyro-viscous cancellation operator (sum phi*G dA = 0 identically).

Boundary/discretization:
  - Cell-centered staggered radial grid r_j = (j + 0.5)/N_r, avoiding r=0 singularity.
  - Real-FFT pseudo-spectral in alpha with 2/3 dealiasing (modes m = 0..M, N_alpha >= 4*M).
  - Exact polar Laplacian tridiagonal operators L_m with exact parity BC at r=0 ((-1)^m) and Dirichlet at r=1.
  - IMEX time stepping: RK2 (Heun) for nonlinear brackets + implicit Backward-Euler for eta, nu, chi_perp
    (unconditionally stable even at P_m = 1400!).
"""
import csv
import json
import os
import time
import numpy as np
from scipy import linalg

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)


class HelicalGrid:
    def __init__(self, N_r=40, M=6, N_alpha=28):
        self.N_r = N_r
        self.M = M
        self.N_alpha = N_alpha  # must be >= 3*M+1 for exact 2/3 dealiasing of quadratic products
        self.dr = 1.0 / N_r
        self.r = (np.arange(N_r) + 0.5) / N_r
        self.r_f = np.arange(N_r + 1) / N_r  # faces 0..1
        self.alpha = np.linspace(0.0, 2.0 * np.pi, N_alpha, endpoint=False)
        self.n_modes = N_alpha // 2 + 1
        self.m_arr = np.arange(self.n_modes)
        self.x_grid = np.outer(self.r, np.cos(self.alpha))  # r cos(alpha) curvature potential
        # Precompute polar Laplacian tridiagonal matrices L_m (exact flux conservation, exact parity at r=0!)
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
                # Right BC at r=1: Dirichlet (f_{N_r} = -f_{N_r-1} so face value = 0)
                if j == N_r - 1:
                    L[j, j] -= 2.0 * cp
                else:
                    L[j, j] -= cp
                    L[j, j + 1] += cp
                # Left BC at r=0: rm = 0 identically for j=0! (Exact zero-flux regularity!)
                if j > 0:
                    L[j, j] -= cm
                    L[j, j - 1] += cm
                # Azimuthal -m^2 / r^2 term
                L[j, j] -= (m * m) / (rj * rj)
            self.L_mat.append(L)
            self.LU_L.append(linalg.lu_factor(L))
        # Vectorized operator stacks for modes 0..M (eliminates Python loops in hot path!)
        mp1 = min(self.M + 1, self.n_modes)
        self.mp1 = mp1
        self.L_stack = np.stack(self.L_mat[:mp1], axis=0)                    # (mp1, N_r, N_r)
        self.Linv_stack = np.stack([np.linalg.inv(self.L_mat[m]) for m in range(mp1)], axis=0)
        self.parity_l = np.where((np.arange(mp1) % 2) == 0, 1.0, -1.0)       # (-1)^m ghost parity at r=0
        # Cache implicit diffusive inverses keyed by round(coeff, 12) (snapped dt gives >99% hit rate!)
        self._be_cache = {}
        # Precompute radial area weight 2*pi*r*dr
        self.w_area = 2.0 * np.pi * self.r * self.dr

    def laplacian_spec(self, f_hat):
        out = np.zeros_like(f_hat)
        # (mp1, N_r, N_r) @ (mp1, N_r, 1) -> (mp1, N_r)
        out[:, :self.mp1] = (self.L_stack @ f_hat[:, :self.mp1].T[:, :, None])[:, :, 0].T
        return out

    def inv_laplacian_spec(self, u_hat):
        out = np.zeros_like(u_hat)
        out[:, :self.mp1] = (self.Linv_stack @ u_hat[:, :self.mp1].T[:, :, None])[:, :, 0].T
        return out

    def be_step_spec(self, f_hat, coeff):
        """Solve (I - coeff * L_m) f_new = f_hat for m=0..M (cached inverse stack)."""
        if coeff <= 0.0:
            return f_hat
        key = round(coeff, 12)
        if key not in self._be_cache:
            I = np.eye(self.N_r)[None, :, :]
            self._be_cache[key] = np.linalg.inv(I - coeff * self.L_stack)
        out = np.zeros_like(f_hat)
        out[:, :self.mp1] = (self._be_cache[key] @ f_hat[:, :self.mp1].T[:, :, None])[:, :, 0].T
        return out

    def dealias(self, f_hat):
        out = f_hat.copy()
        out[:, self.M + 1:] = 0.0
        return out

    def dr_phys(self, f_hat):
        """Radial derivative in physical space (2nd-order centered, exact parity at r=0)."""
        inv_2dr = 0.5 / self.dr
        c = f_hat[:, :self.mp1]
        dc = np.empty_like(c)
        dc[1:-1, :] = (c[2:, :] - c[:-2, :]) * inv_2dr
        dc[0, :] = (c[1, :] - self.parity_l * c[0, :]) * inv_2dr
        dc[-1, :] = (-c[-1, :] - c[-2, :]) * inv_2dr
        df_hat = np.zeros_like(f_hat)
        df_hat[:, :self.mp1] = dc
        return np.fft.irfft(df_hat, n=self.N_alpha, axis=1)

    def da_phys(self, f_hat):
        df_hat = f_hat * (1j * self.m_arr[None, :])
        df_hat[:, self.M + 1:] = 0.0
        return np.fft.irfft(df_hat, n=self.N_alpha, axis=1)

    def bracket_spec(self, f_hat, g_hat):
        """Dealiased spectral Poisson bracket [f, g] = (1/r)(f_r g_a - f_a g_r)."""
        fr = self.dr_phys(f_hat)
        fa = self.da_phys(f_hat)
        gr = self.dr_phys(g_hat)
        ga = self.da_phys(g_hat)
        br = (fr * ga - fa * gr) / self.r[:, None]
        out = np.fft.rfft(br, axis=1)
        out[:, self.M + 1:] = 0.0
        return out

    def to_spec(self, f_phys):
        out = np.fft.rfft(f_phys, axis=1)
        out[:, self.M + 1:] = 0.0
        return out

    def to_phys(self, f_hat):
        return np.fft.irfft(f_hat, n=self.N_alpha, axis=1)

    def integrate_area(self, f_phys):
        return float(np.sum(self.w_area * np.mean(f_phys, axis=1)))


def make_equilibrium(g, q0_init=0.92, q0_eq=0.80, r1_init=0.45, r1_eq=0.52):
    """Build smooth helical flux psi_*0 (vanishing at r=1) and peaked pressure p_0(r) (vanishing at r=1).

    For parabolic q(r) = q0 + (1 - q0)*(r/r1)^2:
      psi_*'(r) = r * (1/q(r) - 1)   (in units of a*B0/R0).
    """
    def psi_from_q0(q0, r1):
        q = q0 + (1.0 - q0) * (g.r / r1)**2
        dp = g.r * (1.0 / q - 1.0)
        # Integrate from r=1 inward so psi(1) = 0
        # Use exact cumulative integral from outer boundary
        psi = np.zeros(g.N_r)
        # Backward trapezoid
        for j in range(g.N_r - 1, -1, -1):
            if j == g.N_r - 1:
                psi[j] = -0.5 * g.dr * dp[j]
            else:
                psi[j] = psi[j + 1] - 0.5 * g.dr * (dp[j] + dp[j + 1])
        return psi

    psi0_1d = psi_from_q0(q0_init, r1_init)
    psi_eq_1d = psi_from_q0(q0_eq, r1_eq)
    # Smooth pressure profile vanishing at r=1 with gradient peaked near r ~ r1 = 0.45
    p0_1d = (1.0 - g.r**2)**2
    # Pack into spectral arrays (note rfft normalization: m=0 has factor N_alpha)
    psi0 = np.zeros((g.N_r, g.n_modes), dtype=np.complex128); psi0[:, 0] = psi0_1d * g.N_alpha
    psi_eq = np.zeros((g.N_r, g.n_modes), dtype=np.complex128); psi_eq[:, 0] = psi_eq_1d * g.N_alpha
    p0 = np.zeros((g.N_r, g.n_modes), dtype=np.complex128); p0[:, 0] = p0_1d * g.N_alpha
    x_hat = g.to_spec(g.x_grid)
    # Note: apply exact laplacian to psi_eq for Ohm drive (only m=0 matters!)
    lap_psi_eq = g.laplacian_spec(psi_eq)
    lap_p_eq = g.laplacian_spec(p0)
    return psi0, psi_eq, p0, x_hat, lap_psi_eq, lap_p_eq


def compute_q0(g, psi_hat):
    """Extract q_0(t) from m=0 axis curvature: lim_{r->0} psi_*'(r)/r = 1/q0 - 1 => q0 = 1 / (1 + lap(psi_0)/2)."""
    # Use least-squares fit of psi_0(r) = a0 + a2*r^2 over innermost 4 cells for smoothness
    p0 = psi_hat[:4, 0].real / g.N_alpha
    r2 = g.r[:4]**2
    slope = np.polyfit(r2, p0, 1)[0]  # d(psi)/d(r^2) = 0.5 * psi''(0) = 0.5 * (1/q0 - 1)
    # Check: int r*(1/q0 - 1) dr = 0.5*(1/q0 - 1)*r^2 => slope = 0.5*(1/q0 - 1)!
    denom = 1.0 + 2.0 * slope
    return float(1.0 / denom) if denom > 0.2 else 5.0


def run_sim(N_r=36, M=6, N_alpha=28, dt=0.05, t_end=350.0,
            H=5e3, P_m=10.0, beta_c=0.05, chi_perp_fac=1.0, chi_par=0.0,
            alpha_e=0.0, alpha_i=0.0, rho_s=0.0, gv_cancel=True,
            q0_init=0.92, q0_eq=0.78, seed_amp=1e-3,
            sample_every=10, ideal_test=False, nu_x_diss=0.0):
    """Advance 2D single-helicity reduced two-fluid MHD.

    Parametrization via Hartmann H and Prandtl P_m (with L = 1.0 = a):
      H = 1 / sqrt(eta * nu),  P_m = nu / eta
      => eta = 1 / (H * sqrt(P_m)),  nu = sqrt(P_m) / H.
    """
    g = HelicalGrid(N_r=N_r, M=M, N_alpha=N_alpha)
    psi0, psi_eq, p_eq, x_hat, lap_psi_eq, lap_p_eq = make_equilibrium(g, q0_init=q0_init, q0_eq=q0_eq)
    if ideal_test:
        eta = 0.0; nu = 0.0; chi_perp = 0.0; chi_par = 0.0
    else:
        eta = 1.0 / (H * np.sqrt(P_m))
        nu = np.sqrt(P_m) / H + nu_x_diss
        chi_perp = chi_perp_fac * max(nu, 2.0 * eta)

    # Initial fields with small m=1 seed perturbation (phi_1 ~ r * (1-r^2)^2)
    psi = psi0.copy()
    seed = seed_amp * g.r * (1.0 - g.r**2)**2 * np.exp(-((g.r - 0.35) / 0.18)**2)
    psi[:, 1] += seed * (0.5 * g.N_alpha)
    U = np.zeros((N_r, g.n_modes), dtype=np.complex128)
    pe = p_eq.copy()
    pi = p_eq.copy()
    if ideal_test:
        pe[:, 1] += 0.05 * seed * (0.5 * g.N_alpha)
        pi[:, 1] += 0.05 * seed * (0.5 * g.N_alpha)

    def rhs_nl(ps, u, p_e, p_i):
        phi = g.inv_laplacian_spec(u)
        J = -g.laplacian_spec(ps)
        # Ohm's law: -[phi, psi] + alpha_e [pe, psi] - eta * lap_psi_eq (source term!)
        d_ps = -g.bracket_spec(phi, ps)
        if alpha_e != 0.0:
            d_ps = d_ps + alpha_e * g.bracket_spec(p_e, ps)
        if not ideal_test:
            d_ps = d_ps - eta * lap_psi_eq
        # Vorticity: -[phi, U] - alpha_i * G(pi, phi) + [J, psi] + beta_c [pe+pi, x]
        d_u = -g.bracket_spec(phi, u) + g.bracket_spec(J, ps)
        if beta_c != 0.0:
            d_u = d_u + beta_c * g.bracket_spec(p_e + p_i, x_hat)
        if alpha_i != 0.0:
            if gv_cancel:
                # Exact energy-conserving gyro-viscous cancellation bracket!
                G_val = 0.5 * (g.bracket_spec(p_i, u) + g.laplacian_spec(g.bracket_spec(p_i, phi))
                               - g.bracket_spec(g.laplacian_spec(p_i), phi))
                d_u = d_u - alpha_i * G_val
            else:
                d_u = d_u - alpha_i * g.bracket_spec(p_i, u)
        # Electron & ion pressure
        d_pe = -g.bracket_spec(phi, p_e)
        if rho_s != 0.0:
            d_pe = d_pe + (rho_s**2) * g.bracket_spec(J, ps)
        d_pi = -g.bracket_spec(phi, p_i)
        if not ideal_test:
            d_pe = d_pe - chi_perp * lap_p_eq
            d_pi = d_pi - chi_perp * lap_p_eq
        if chi_par > 0.0:
            # Parallel conduction chi_par * [psi, [psi, p]] (flattens p along helical field lines!)
            d_pe = d_pe + chi_par * g.bracket_spec(ps, g.bracket_spec(ps, p_e))
            d_pi = d_pi + chi_par * g.bracket_spec(ps, g.bracket_spec(ps, p_i))
        return d_ps, d_u, d_pe, d_pi, phi, J

    def total_energy(ps, u, p_e, p_i):
        phi = g.inv_laplacian_spec(u)
        phi_p = g.to_phys(phi); u_p = g.to_phys(u)
        ps_p = g.to_phys(ps); J_p = -g.to_phys(g.laplacian_spec(ps))
        E_kin = -0.5 * g.integrate_area(phi_p * u_p)
        E_mag = 0.5 * g.integrate_area(ps_p * J_p)
        E_pot = -beta_c * g.integrate_area(g.to_phys(p_e + p_i) * g.x_grid) if beta_c != 0.0 else 0.0
        E_pe = (0.5 * (alpha_e / (rho_s**2)) * g.integrate_area(g.to_phys(p_e)**2)) if (alpha_e != 0.0 and rho_s != 0.0) else 0.0
        return E_kin + E_mag + E_pot + E_pe, E_kin, E_mag

    # Adaptive CFL safety: cap each step by max(|v|*dt/dr) <= 0.35 (prevents blowup at high H/beta_c!)
    t_cur = 0.0
    step = 0
    next_sample = 0.0
    dt_sample = sample_every * dt
    t_hist, q0_hist, E1_hist, p0_hist, Etot_hist, emf_hist = [], [], [], [], [], []
    E_init, _, _ = total_energy(psi, U, pe, pi)
    blowup = False
    while t_cur <= t_end + 1e-12:
        phi_s = g.inv_laplacian_spec(U)
        if t_cur >= next_sample - 1e-12:
            J1 = -g.L_mat[1] @ psi[:, 1]
            Em1 = float(np.sum(g.w_area * (psi[:, 1].conj() * J1).real) / (g.N_alpha**2)) * 2.0
            Ek1 = float(np.sum(g.w_area * (-phi_s[:, 1].conj() * U[:, 1]).real) / (g.N_alpha**2)) * 2.0
            q0_v = compute_q0(g, psi)
            pe0_ax = float(pe[0, 0].real / g.N_alpha)
            Et, _, _ = total_energy(psi, U, pe, pi)
            br_p = g.to_phys(g.bracket_spec(phi_s, psi))
            emf_core = float(-np.mean(br_p[max(1, N_r // 6):max(2, N_r // 3)]))
            t_hist.append(t_cur); q0_hist.append(q0_v)
            E1_hist.append(max(Em1 + Ek1, 1e-30)); p0_hist.append(pe0_ax)
            Etot_hist.append(Et); emf_hist.append(emf_core)
            next_sample += dt_sample
            if not (np.isfinite(Et) and abs(q0_v) < 20.0 and Em1 + Ek1 < 1e4):
                blowup = True
                break
        if t_cur >= t_end - 1e-12:
            break
        # Compute safe power-of-2 snapped CFL dt (keeps BE inverse cache at >99% hit rate!)
        vr = g.da_phys(phi_s) / g.r[:, None]
        va = -g.dr_phys(phi_s)
        vmax = float(np.max(np.sqrt(vr**2 + va**2)))
        dt_raw = 0.35 * g.dr / max(vmax, 1e-3)
        dt_s = dt
        while dt_s > dt_raw and dt_s > 0.0032:
            dt_s *= 0.5
        if dt_s > t_end - t_cur:
            dt_s = t_end - t_cur

        # IMEX RK2 (Heun) for nonlinear brackets + implicit Backward-Euler for diffusion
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
        step += 1

    t_a = np.array(t_hist); q0_a = np.array(q0_hist); E1_a = np.array(E1_hist)
    p0_a = np.array(p0_hist); Et_a = np.array(Etot_hist); emf_a = np.array(emf_hist)
    # Estimate early linear growth rate gamma from d(0.5*ln E1)/dt over window where E1 grows above seed
    gam_lin = np.nan
    m_lin = (t_a >= 10.0) & (t_a <= min(80.0, t_end * 0.4)) & (E1_a > 1e-18) & (E1_a < 1e-2)
    if np.sum(m_lin) >= 4:
        gam_lin = float(0.5 * np.polyfit(t_a[m_lin], np.log(E1_a[m_lin]), 1)[0])

    # Classify plasma state objectively from the late-time half [0.45*t_end, t_end]:
    m_late = t_a >= 0.45 * t_a[-1]
    q_late = q0_a[m_late]; p_late = p0_a[m_late]; E_late = E1_a[m_late]
    q_min = float(np.min(q_late)); q_max = float(np.max(q_late)); q_mean = float(np.mean(q_late))
    q_std = float(np.std(q_late)); q_end = float(q0_a[-1])
    E_end = float(E1_a[-1]); E_max = float(np.max(E1_a))
    # Count distinct sawtooth-like crashes in q0 (upward jumps > 0.04) or pressure drops > 5%
    dq_peaks = int(np.sum((np.diff(q_late) > 0.015)))
    p_amp = float(np.max(p_late) - np.min(p_late))
    if blowup:
        state = "NUM_BLOWUP"
    elif E_end < 1e-6 and q_end < 0.88:
        state = "QS_FAIL"   # dynamo died, q0 collapsed toward q0_eq
    elif q_mean >= 0.93 and q_std < 0.03 and p_amp < 0.08 and E_end > 1e-5:
        state = "FP"        # persistent saturated flux pumping keeping q0 ~ 1!
    elif (q_max - q_min) >= 0.05 or p_amp >= 0.08:
        state = "ST"        # cyclic sawtooth-like crashes / oscillations!
    elif q_mean >= 0.90 and E_end > 1e-5:
        state = "FP_marg"   # marginal quasi-steady helical core
    else:
        state = "QS_LOW"

    # Also compute continuous flux-pumping efficiency F_FP = (<q0>_late - q0_eq) / (1.0 - q0_eq)
    F_fp = float((q_mean - q0_eq) / max(1.0 - q0_eq, 1e-6))
    return {
        "state": state, "blowup": blowup, "gam_lin": gam_lin,
        "F_fp": F_fp,
        "q0_mean": q_mean, "q0_std": q_std, "q0_min": q_min, "q0_max": q_max, "q0_end": q_end,
        "p0_amp": p_amp, "E1_end": E_end, "E1_max": E_max,
        "emf_late_mean": float(np.mean(emf_a[m_late])),
        "E_drift_rel": float(np.max(np.abs(Et_a - E_init)) / max(abs(E_init), 1e-12)),
        "t": t_a, "q0": q0_a, "E1": E1_a, "p0": p0_a, "emf": emf_a,
    }


def main():
    t0 = time.time()
    print("=== 1. IDEAL ENERGY CONSERVATION VERIFICATION ===")
    ver_e = {}
    for lbl, ae, ai, rs, bc, gvc in [
        ("Ideal single-fluid (bc=0)",    0.0,   0.0,   0.0,  0.0, True),
        ("Ideal 2F+GV+rho_s (bc=0)",     0.025, 0.025, 0.06, 0.0, True),
    ]:
        r = run_sim(N_r=28, M=5, N_alpha=24, dt=0.02, t_end=10.0, beta_c=bc,
                    alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc, ideal_test=True, seed_amp=5e-3, sample_every=25)
        print(f"  {lbl:32s}: max |dE/E0| = {r['E_drift_rel']:.3e}")
        ver_e[lbl] = float(r["E_drift_rel"])
        assert r["E_drift_rel"] < 1e-4

    print("\n=== 2. 2D SINGLE-HELICITY REDUCED TWO-FLUID MHD: (beta_c, H, model) SWEEP ===")
    # Parameters matched to AUG ordering |w_*i|*tau_A ~ |w_*e|*tau_A ~ 0.08 comparable to gamma_QI!
    # (At p0=(1-r^2)^2, |p0'(r1)|/r1 = 3.2 -> alpha=0.025 gives |w_*| = 0.080!)
    model_defs = [
        ("single_fluid",     0.0,   0.0,   0.0,  True),
        ("electron_2F_Yu24", 0.025, 0.0,   0.06, True),
        ("ion_diamag_GVon",  0.0,   0.025, 0.0,  True),
        ("full_2F_FLR_GVon", 0.025, 0.025, 0.06, True),
        ("full_2F_GVoff",    0.025, 0.025, 0.06, False),
    ]
    bc_1500_full = [0.000, 0.003, 0.008, 0.016, 0.028]
    bc_sub = [0.000, 0.008, 0.016, 0.028]
    H_scan = [500.0, 1500.0, 3000.0]

    scan_rows = []
    saved_traces = {}
    cached_key = {}
    for H_v in H_scan:
        m_list = model_defs if H_v == 1500.0 else [model_defs[0], model_defs[1], model_defs[3]]
        for mname, ae, ai, rs, gvc in m_list:
            bcs = bc_1500_full if (H_v == 1500.0 and mname in ("single_fluid", "electron_2F_Yu24", "full_2F_FLR_GVon")) else bc_sub
            for bc in bcs:
                res = run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=260.0,
                              H=H_v, P_m=10.0, beta_c=bc, chi_perp_fac=0.4, chi_par=0.5,
                              alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc,
                              q0_init=0.94, q0_eq=0.76, seed_amp=3e-3, sample_every=40)
                rec = {
                    "H": H_v, "P_m": 10.0, "model": mname, "beta_c": bc,
                    "state": res["state"], "F_fp": res["F_fp"], "gam_lin": res["gam_lin"],
                    "q0_mean": res["q0_mean"], "q0_std": res["q0_std"],
                    "q0_min": res["q0_min"], "q0_max": res["q0_max"], "q0_end": res["q0_end"],
                    "p0_amp": res["p0_amp"], "E1_end": res["E1_end"], "emf_late": res["emf_late_mean"],
                }
                scan_rows.append(rec)
                cached_key[(H_v, 10.0, mname, bc)] = rec
                if H_v == 1500.0 and bc in (0.008, 0.016, 0.028):
                    saved_traces[f"{mname}_bc{bc:.3f}"] = {"t": res["t"], "q0": res["q0"], "E1": res["E1"], "p0": res["p0"], "emf": res["emf"]}
            sub = [r for r in scan_rows if r["H"] == H_v and r["model"] == mname]
            print(f"  H={H_v:5.0f} {mname:17s}: " + " | ".join(
                f"b={r['beta_c']:.3f}:{r['state']}(q={r['q0_mean']:.2f}±{r['q0_std']:.2f},F={r['F_fp']:.2f})" for r in sub), flush=True)

    # P_m sensitivity at H = 1500, beta_c = 0.016 (reusing P_m=10 from scan!)
    print("\n=== 3. P_m SENSITIVITY (H=1500, beta_c=0.016, P_m=1, 10, 100, 1400) ===", flush=True)
    pm_rows = []
    for pm_v in [1.0, 10.0, 100.0, 1400.0]:
        for mname, ae, ai, rs, gvc in [model_defs[0], model_defs[3]]:
            if pm_v == 10.0 and (1500.0, 10.0, mname, 0.016) in cached_key:
                c = cached_key[(1500.0, 10.0, mname, 0.016)]
                pm_rows.append({"P_m": pm_v, "model": mname, "state": c["state"], "F_fp": c["F_fp"],
                                "gam_lin": c["gam_lin"], "q0_mean": c["q0_mean"], "q0_std": c["q0_std"], "E1_end": c["E1_end"], "emf_late": c["emf_late"]})
            else:
                res = run_sim(N_r=28, M=5, N_alpha=24, dt=0.05, t_end=260.0,
                              H=1500.0, P_m=pm_v, beta_c=0.016, chi_perp_fac=0.4 if pm_v <= 100 else 0.02, chi_par=0.5,
                              alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc,
                              q0_init=0.94, q0_eq=0.76, seed_amp=3e-3, sample_every=40)
                pm_rows.append({"P_m": pm_v, "model": mname, "state": res["state"], "F_fp": res["F_fp"],
                                "gam_lin": res["gam_lin"], "q0_mean": res["q0_mean"], "q0_std": res["q0_std"], "E1_end": res["E1_end"], "emf_late": res["emf_late_mean"]})
            r0 = pm_rows[-1]
            print(f"  P_m={pm_v:5.0f} {mname:17s}: {r0['state']:8s} q0={r0['q0_mean']:.3f}±{r0['q0_std']:.3f} F={r0['F_fp']:.2f} g={r0['gam_lin']:.4f} E1={r0['E1_end']:.2e}", flush=True)

    # Convergence table at H=1500, P_m=10, beta_c=0.016 (full_2F_FLR_GVon + SF finer grid check!)
    print("\n=== 4. CONVERGENCE TABLE (H=1500, P_m=10, beta_c=0.016) ===", flush=True)
    conv_rows = []
    for mname, ae, ai, rs, gvc, nr, m_max, na, dt_c in [
        ("full_2F_FLR_GVon", 0.025, 0.025, 0.06, True, 20, 4, 20, 0.05),
        ("full_2F_FLR_GVon", 0.025, 0.025, 0.06, True, 28, 5, 24, 0.05),
        ("full_2F_FLR_GVon", 0.025, 0.025, 0.06, True, 40, 7, 32, 0.05),
        ("full_2F_FLR_GVon", 0.025, 0.025, 0.06, True, 28, 5, 24, 0.025),
        ("single_fluid",     0.0,   0.0,   0.0,  True, 28, 5, 24, 0.05),
        ("single_fluid",     0.0,   0.0,   0.0,  True, 40, 7, 32, 0.05),
    ]:
        if nr == 28 and m_max == 5 and dt_c == 0.05 and (1500.0, 10.0, mname, 0.016) in cached_key:
            c = cached_key[(1500.0, 10.0, mname, 0.016)]
            conv_rows.append({"model": mname, "N_r": nr, "M": m_max, "dt": dt_c, "state": c["state"], "F_fp": c["F_fp"],
                              "gam_lin": c["gam_lin"], "q0_mean": c["q0_mean"], "q0_std": c["q0_std"], "E1_end": c["E1_end"]})
        else:
            res = run_sim(N_r=nr, M=m_max, N_alpha=na, dt=dt_c, t_end=260.0,
                          H=1500.0, P_m=10.0, beta_c=0.016, chi_perp_fac=0.4, chi_par=0.5,
                          alpha_e=ae, alpha_i=ai, rho_s=rs, gv_cancel=gvc,
                          q0_init=0.94, q0_eq=0.76, seed_amp=3e-3, sample_every=40 if dt_c == 0.05 else 80)
            conv_rows.append({"model": mname, "N_r": nr, "M": m_max, "dt": dt_c, "state": res["state"], "F_fp": res["F_fp"],
                              "gam_lin": res["gam_lin"], "q0_mean": res["q0_mean"], "q0_std": res["q0_std"], "E1_end": res["E1_end"]})
        r0 = conv_rows[-1]
        print(f"  {mname:17s} N_r={nr:2d} M={m_max} dt={dt_c:.3f}: {r0['state']:8s} q0={r0['q0_mean']:.4f}±{r0['q0_std']:.4f} F={r0['F_fp']:.3f} g={r0['gam_lin']:.4f} E1={r0['E1_end']:.2e}", flush=True)

    def save_csv(path, rows):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

    save_csv(os.path.join(RES, "helical2d_scan.csv"), scan_rows)
    save_csv(os.path.join(RES, "helical2d_Pm.csv"), pm_rows)
    save_csv(os.path.join(RES, "helical2d_conv.csv"), conv_rows)
    np.savez(os.path.join(RES, "helical2d_traces.npz"),
             **{f"{k}_{sub}": v[sub] for k, v in saved_traces.items() for sub in ("t", "q0", "E1", "p0", "emf")})
    with open(os.path.join(RES, "helical2d_summary.json"), "w") as f:
        json.dump({"runtime_s": float(time.time() - t0), "ideal_energy_drift": ver_e, "conv": conv_rows, "pm": pm_rows}, f, indent=2)
    print(f"\nDONE 2D two-fluid helical MHD in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
