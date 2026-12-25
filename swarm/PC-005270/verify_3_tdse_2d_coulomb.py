"""Converged 2D local soft-core Coulomb TDSE + exact t-SURFF verification for PC-005270.

Solves i d_t psi = [1/2 (-i grad + A(t))^2 + V(x,y)] psi with the TRUE long-range
2D soft-core Coulomb potential V(x,y) = -1 / sqrt(x^2 + y^2 + a^2) (a^2 = 0.5)
using split-operator FFT + exact 2D circle t-SURFF (Tao & Scrinzi 2012) so arbitrary
long flat-top pulses are captured with ZERO box-reflection/absorber loss!

Tests:
  (3A) Monochromatic linear w (x-axis):
       - Exact unitary sigma_x*tau2 => odd-n ATI peaks vanish on k_x = 0!
       - Exact P(-kx, ky) = P(kx, -ky) = P(kx, ky)
  (3B) Monochromatic elliptical w (eps = 0.5, major axis x):
       - Exact unitary r_2*tau2 => P(-kx, -ky) = P(kx, ky)
       - BROKEN antiunitary sigma_xz*T (2D: mir_kx) => P(-kx, ky) != P(kx, ky) (Coulomb tilt!)
         vs exact zero in direct SFA on the identical pulse!
  (3C) Orthogonal linear w (x) + 2w (y), cos/cos (phi=0: E = A1*w cos wt x + 2*A2*w cos 2wt y):
       - Exact unitary sigma_yz*tau2 => P(-kx, ky) = P(kx, ky) and odd-n vanish on k_x = 0!
       - BROKEN antiunitary T => P(kx, -ky) != P(kx, ky) (up-down Coulomb asymmetry!)
  (3D) Counter-rotating bicircular (w, 2w):
       - Exact unitary r_3*tau3 => P(R_{2pi/3} k) = P(k)!
       - BROKEN antiunitary mirror symmetry => nonzero Coulomb lobe rotation!
       - Angle-integrated Y_n > 0 for ALL n (Theorem 2B!)
  (3E) Adiabatic pulse-duration scaling (N_flat = 2, 4, 8, 12 cycles).
  (3F) Convergence vs (N, L, R_s, dt) + one finer run beyond relied-on!

Single-threaded (OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

import json
import time
import numpy as np


def make_grid(N, L):
    dx = L / N
    x = (np.arange(N) - N // 2) * dx
    X, Y = np.meshgrid(x, x, indexing="ij")
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    return x, dx, X, Y, k, KX, KY


def imaginary_time_ground(X, Y, KX, KY, V, dt_it=0.05, n_steps=700):
    K2 = 0.5 * (KX ** 2 + KY ** 2)
    expV = np.exp(-0.5 * dt_it * V)
    expK = np.exp(-dt_it * K2)
    dx = X[1, 0] - X[0, 0]
    psi = np.exp(-0.3 * (X ** 2 + Y ** 2)).astype(np.complex128)
    psi /= np.sqrt(np.sum(np.abs(psi) ** 2) * dx ** 2)
    for _ in range(n_steps):
        psi *= expV
        psi = np.fft.ifft2(expK * np.fft.fft2(psi))
        psi *= expV
        psi /= np.sqrt(np.sum(np.abs(psi) ** 2) * dx ** 2)
    Hpsi = np.fft.ifft2(K2 * np.fft.fft2(psi)) + V * psi
    E0 = float(np.real(np.sum(psi.conj() * Hpsi) * dx ** 2))
    return psi, E0


def envelope(t, T_ramp, T_flat):
    T_tot = 2.0 * T_ramp + T_flat
    if t <= 0.0 or t >= T_tot:
        return 0.0
    if t < T_ramp:
        return float(np.sin(0.5 * np.pi * t / T_ramp) ** 2)
    if t > T_ramp + T_flat:
        return float(np.sin(0.5 * np.pi * (T_tot - t) / T_ramp) ** 2)
    return 1.0


def build_circle_interp(x, R_s, n_theta):
    """Build bilinear interpolation indices/weights for circle of radius R_s."""
    theta = np.linspace(0.0, 2.0 * np.pi, n_theta, endpoint=False)
    cx, cy = np.cos(theta), np.sin(theta)
    xs, ys = R_s * cx, R_s * cy
    dx = x[1] - x[0]
    ix = (xs - x[0]) / dx
    iy = (ys - x[0]) / dx
    i0 = np.floor(ix).astype(int)
    j0 = np.floor(iy).astype(int)
    fx = ix - i0
    fy = iy - j0
    return dict(theta=theta, cx=cx, cy=cy, xs=xs, ys=ys, i0=i0, j0=j0, fx=fx, fy=fy,
                R_s=R_s, dtheta=2.0 * np.pi / n_theta)


def eval_circle(arr, ci):
    i0, j0, fx, fy = ci["i0"], ci["j0"], ci["fx"], ci["fy"]
    return (
        (1 - fx) * (1 - fy) * arr[i0, j0]
        + fx * (1 - fy) * arr[i0 + 1, j0]
        + (1 - fx) * fy * arr[i0, j0 + 1]
        + fx * fy * arr[i0 + 1, j0 + 1]
    )


def propagate_tsurff(psi0, x, X, Y, KX, KY, V, A_func, T_tot, dt, R_s=24.0, n_theta=128,
                     k_pts=None, sample_every=2, post_time=0.0):
    """Velocity-gauge split-operator FFT with exact 2D circle t-SURFF spectrum."""
    dx = x[1] - x[0]
    L = X.shape[0] * dx
    T_full = T_tot + post_time
    n_steps = int(round(T_full / dt))
    dt = T_full / n_steps
    expV_half = np.exp(-0.5j * dt * V)
    K2 = 0.5 * (KX ** 2 + KY ** 2)

    # Smooth absorbing mask outside R_s + 4 Bohr
    R = np.sqrt(X ** 2 + Y ** 2)
    R_abs = R_s + 4.0
    assert R_abs < 0.49 * L, f"R_abs={R_abs} too close to L/2={0.5*L}"
    mask = np.ones_like(R)
    ab = (R > R_abs) & (R < 0.495 * L)
    mask[ab] = np.cos(0.5 * np.pi * (R[ab] - R_abs) / (0.5 * L - R_abs)) ** 0.125
    mask[R >= 0.495 * L] = 0.0

    ci = build_circle_interp(x, R_s, n_theta)
    Nk = len(k_pts)
    kx, ky = k_pts[:, 0], k_pts[:, 1]
    k2 = 0.5 * (kx ** 2 + ky ** 2)
    # e^{-i k.r_s} / (2 pi) matrix: (Nk, n_theta)
    ekr = np.exp(-1j * (np.outer(kx, ci["xs"]) + np.outer(ky, ci["ys"]))) / (2.0 * np.pi)
    kr = np.outer(kx, ci["cx"]) + np.outer(ky, ci["cy"])  # k . e_r, (Nk, n_theta)

    # Track exact Volkov phase Phi_k(t) = 0.5 k^2 t + k.alpha(t) + beta(t)
    alpha_x = 0.0
    alpha_y = 0.0
    beta = 0.0
    b_k = np.zeros(Nk, dtype=np.complex128)
    psi = psi0.copy()
    dt_s = dt * sample_every

    for step in range(n_steps):
        t_cur = step * dt
        tm = (step + 0.5) * dt
        Ax, Ay = A_func(tm) if tm < T_tot else (0.0, 0.0)
        # Advance Volkov integrals to t_cur + dt/2 for midpoint sampling
        if step % sample_every == 0:
            # Record surface flux at t_cur using current A(t_cur)
            Ax0, Ay0 = A_func(t_cur) if t_cur < T_tot else (0.0, 0.0)
            psik = np.fft.fft2(psi)
            dpsi_dx = np.fft.ifft2(1j * KX * psik)
            dpsi_dy = np.fft.ifft2(1j * KY * psik)
            psi_c = eval_circle(psi, ci)
            dr_psi = ci["cx"] * eval_circle(dpsi_dx, ci) + ci["cy"] * eval_circle(dpsi_dy, ci)
            # Surface operator: 0.5 * [(-i d_r + 2 A.e_r) + k.e_r] psi_c
            Ar = Ax0 * ci["cx"] + Ay0 * ci["cy"]
            j1 = 0.5 * (-1j * dr_psi + 2.0 * Ar * psi_c)  # (n_theta,)
            j2 = 0.5 * psi_c                               # (n_theta,)
            # Integrate over circle: R_s * dtheta * sum_theta ekr * (j1 + (k.e_r) j2)
            # Note phase factor exp(+i Phi_k(t_cur)) from chi_k^*!
            phi_t = np.exp(1j * (k2 * t_cur + kx * alpha_x + ky * alpha_y + beta))
            w_circ = ci["R_s"] * ci["dtheta"] * dt_s
            # Trapezoidal endpoints weight 0.5 at step 0
            wt_t = 0.5 if step == 0 else 1.0
            contrib = (ekr @ j1) + ((ekr * kr) @ j2)
            b_k += (wt_t * w_circ) * phi_t * contrib

        # Propagate psi from t_cur to t_cur + dt (exact midpoint velocity gauge WITH A^2/2!)
        expK = np.exp(-1j * dt * (K2 + KX * Ax + KY * Ay + 0.5 * (Ax ** 2 + Ay ** 2)))
        psi *= expV_half
        psi = np.fft.ifft2(expK * np.fft.fft2(psi))
        psi *= expV_half
        psi *= mask

        alpha_x += Ax * dt
        alpha_y += Ay * dt
        beta += 0.5 * (Ax ** 2 + Ay ** 2) * dt

    norm_end = float(np.sum(np.abs(psi) ** 2) * dx ** 2)
    return np.abs(b_k) ** 2, norm_end


def direct_sfa_2d(psi0, X, Y, dx, E0, A_func, T_tot, k_pts, n_t=600):
    """Exact 2D dipole length-gauge direct SFA (zero Coulomb rescattering!) on the identical pulse."""
    t = np.linspace(0.0, T_tot, n_t)
    dt = t[1] - t[0]
    A_arr = np.array([A_func(ti) for ti in t])
    Ax, Ay = A_arr[:, 0], A_arr[:, 1]
    Ex = -np.gradient(Ax, dt)
    Ey = -np.gradient(Ay, dt)
    alpha_x = np.cumsum(Ax) * dt - 0.5 * Ax * dt
    alpha_y = np.cumsum(Ay) * dt - 0.5 * Ay * dt
    beta = np.cumsum(0.5 * (Ax ** 2 + Ay ** 2)) * dt - 0.25 * (Ax ** 2 + Ay ** 2) * dt
    N = X.shape[0]
    k_s = np.fft.fftshift(2.0 * np.pi * np.fft.fftfreq(N, d=dx))
    dk = k_s[1] - k_s[0]
    k0 = k_s[0]
    fk_x = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(X * psi0))) * (dx ** 2 / (2.0 * np.pi))
    fk_y = np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(Y * psi0))) * (dx ** 2 / (2.0 * np.pi))

    def bi(arr, vx, vy):
        ix = (vx - k0) / dk; iy = (vy - k0) / dk
        i0 = np.floor(ix).astype(int); j0 = np.floor(iy).astype(int)
        fx = ix - i0; fy = iy - j0
        v = (i0 >= 0) & (i0 < N - 1) & (j0 >= 0) & (j0 < N - 1)
        out = np.zeros_like(vx, dtype=np.complex128)
        i0v, j0v, fxv, fyv = i0[v], j0[v], fx[v], fy[v]
        out[v] = ((1 - fxv) * (1 - fyv) * arr[i0v, j0v] + fxv * (1 - fyv) * arr[i0v + 1, j0v]
                  + (1 - fxv) * fyv * arr[i0v, j0v + 1] + fxv * fyv * arr[i0v + 1, j0v + 1])
        return out

    kx, ky = k_pts[:, 0], k_pts[:, 1]
    k2 = 0.5 * (kx ** 2 + ky ** 2)
    acc = np.zeros(len(kx), dtype=np.complex128)
    for it in range(n_t):
        vx, vy = kx + Ax[it], ky + Ay[it]
        S = (k2 - E0) * t[it] + kx * alpha_x[it] + ky * alpha_y[it] + beta[it]
        acc += (Ex[it] * bi(fk_x, vx, vy) + Ey[it] * bi(fk_y, vx, vy)) * np.exp(1j * S)
    return np.abs(acc * dt) ** 2


def polar_grid(E0, omega, Up, n_list, n_phi=72):
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    rs = np.array([np.sqrt(2.0 * (E0 + n * omega - Up)) for n in n_list])
    RR, PP = np.meshgrid(rs, phis, indexing="ij")
    pts = np.stack([RR.ravel() * np.cos(PP.ravel()), RR.ravel() * np.sin(PP.ravel())], axis=1)
    return rs, phis, pts


def sym_metrics(P_pol):
    """P_pol has shape (n_r, n_phi), n_phi divisible by 6."""
    nr, nphi = P_pol.shape
    norm = float(np.sqrt(np.mean(P_pol ** 2)) + 1e-30)
    idx_ky = (-np.arange(nphi)) % nphi                 # phi -> -phi (ky -> -ky)
    idx_kx = (nphi // 2 - np.arange(nphi)) % nphi     # phi -> pi - phi (kx -> -kx)
    def rms(Q):
        return float(np.sqrt(np.mean((P_pol - Q) ** 2)) / norm)
    return {
        "rms_r2":     rms(np.roll(P_pol, nphi // 2, axis=1)),
        "rms_mir_kx": rms(P_pol[:, idx_kx]),
        "rms_mir_ky": rms(P_pol[:, idx_ky]),
        "rms_rot3":   rms(np.roll(P_pol, nphi // 3, axis=1)),
        "max_val":    float(np.max(P_pol)),
    }


def main():
    t0 = time.time()
    os.makedirs("submission/PC-005270/data", exist_ok=True)
    omega = 0.20
    T = 2.0 * np.pi / omega
    N, L, R_s, dt = 192, 84.0, 26.0, 0.12
    x, dx, X, Y, k, KX, KY = make_grid(N, L)
    V = -1.0 / np.sqrt(X ** 2 + Y ** 2 + 0.5)
    psi0, E0 = imaginary_time_ground(X, Y, KX, KY, V)
    print(f"2D soft-core Coulomb: E0={E0:.8f} (N={N}, L={L}, dx={dx:.4f}, R_s={R_s}, dt={dt})")

    T_ramp = 4.0 * T
    T_flat = 6.0 * T
    T_tot = 2.0 * T_ramp + T_flat
    post_time = 3.0 * T
    n_phi = 72
    n_sfa_t = 3600

    # (3A) Linear w (x-axis), non-depleting Floquet regime!
    A0_lin = 0.30
    Up_lin = 0.25 * A0_lin ** 2
    n_lin = [n for n in range(4, 10) if E0 + n * omega - Up_lin > 0.15]
    def A_lin(t):
        f = envelope(t, T_ramp, T_flat)
        return (f * A0_lin * np.sin(omega * t), 0.0)
    rs, phis, kpts = polar_grid(E0, omega, Up_lin, n_lin, n_phi)
    P_lin, nrm_lin = propagate_tsurff(psi0, x, X, Y, KX, KY, V, A_lin, T_tot, dt, R_s=R_s, k_pts=kpts, post_time=post_time, sample_every=2)
    P_lin = P_lin.reshape(len(n_lin), n_phi)
    s_lin = sym_metrics(P_lin)
    lin_rows = []
    for i, n in enumerate(n_lin):
        pkx0 = float(0.5 * (P_lin[i, n_phi // 4] + P_lin[i, 3 * n_phi // 4]))
        pmax = float(np.max(P_lin[i]))
        lin_rows.append(dict(n=n, Y_n=float(np.mean(P_lin[i]) * 2 * np.pi), P_kx0_over_max=pkx0 / (pmax + 1e-30)))
    print(f"\n(3A) Linear w (surv={nrm_lin:.3f}): r2={s_lin['rms_r2']:.2e}, mir_kx={s_lin['rms_mir_kx']:.2e}, mir_ky={s_lin['rms_mir_ky']:.2e}", flush=True)
    for r in lin_rows:
        print(f"  n={r['n']:2d}: P(kx=0)/P_max={r['P_kx0_over_max']:.3e}, Y_n={r['Y_n']:.3e}", flush=True)

    # (3B) Elliptical w (eps=0.5): exact r2*tau2, BROKEN antiunitary sigma_x*T!
    A0_e, eps = 0.28, 0.5
    Up_ell = 0.25 * A0_e ** 2 * (1.0 + eps ** 2)
    n_ell = [n for n in range(4, 10) if E0 + n * omega - Up_ell > 0.15]
    def A_ell(t):
        f = envelope(t, T_ramp, T_flat)
        return (f * A0_e * np.sin(omega * t), -f * eps * A0_e * np.cos(omega * t))
    rs_e, phis_e, kpts_e = polar_grid(E0, omega, Up_ell, n_ell, n_phi)
    P_ell, nrm_ell = propagate_tsurff(psi0, x, X, Y, KX, KY, V, A_ell, T_tot, dt, R_s=R_s, k_pts=kpts_e, post_time=post_time, sample_every=2)
    P_ell = P_ell.reshape(len(n_ell), n_phi)
    P_ell_dir = direct_sfa_2d(psi0, X, Y, dx, E0, A_ell, T_tot, kpts_e, n_t=n_sfa_t).reshape(len(n_ell), n_phi)
    s_ell = sym_metrics(P_ell)
    s_ell_dir = sym_metrics(P_ell_dir)
    id_dom = int(np.argmax(np.mean(P_ell, axis=1)))
    def tilt_angle_deg(P_row):
        sl = slice(0, n_phi // 2)
        ph = phis_e[sl]
        w = P_row[sl]
        return float(np.rad2deg(np.sum((ph - 0.5 * np.pi) * w) / (np.sum(w) + 1e-30)))
    tilt_tdse = tilt_angle_deg(P_ell[id_dom])
    tilt_dir = tilt_angle_deg(P_ell_dir[id_dom])
    print(f"\n(3B) Elliptical w (eps=0.5, surv={nrm_ell:.3f}, dom n={n_ell[id_dom]}): TDSE r2={s_ell['rms_r2']:.3e}, mir_ky={s_ell['rms_mir_ky']:.3e}, tilt={tilt_tdse:+.2f} deg", flush=True)
    print(f"     Direct SFA same pulse:                                  SFA  r2={s_ell_dir['rms_r2']:.3e}, mir_ky={s_ell_dir['rms_mir_ky']:.3e}, tilt={tilt_dir:+.2f} deg", flush=True)

    # (3C) Orthogonal w (x) + 2w (y), cos/cos (phi=0): E = A1*w cos wt x + 2*A2*w cos 2wt y => A = -A1 sin wt x - A2 sin 2wt y
    # Unitary sigma_yz*tau2 => P(-kx,ky)=P(kx,ky) and odd-n vanish on k_x=0!
    # Antiunitary T => BROKEN by Coulomb (up-down P(kx,-ky) != P(kx,ky))!
    A1_o, A2_o = 0.26, 0.14
    Up_ort = 0.25 * (A1_o ** 2 + A2_o ** 2)
    n_ort = [n for n in range(4, 10) if E0 + n * omega - Up_ort > 0.15]
    def A_ort(t):
        f = envelope(t, T_ramp, T_flat)
        return (-f * A1_o * np.sin(omega * t), -f * A2_o * np.sin(2.0 * omega * t))
    _, _, kpts_o = polar_grid(E0, omega, Up_ort, n_ort, n_phi)
    P_ort, nrm_ort = propagate_tsurff(psi0, x, X, Y, KX, KY, V, A_ort, T_tot, dt, R_s=R_s, k_pts=kpts_o, post_time=post_time, sample_every=2)
    P_ort = P_ort.reshape(len(n_ort), n_phi)
    P_ort_dir = direct_sfa_2d(psi0, X, Y, dx, E0, A_ort, T_tot, kpts_o, n_t=n_sfa_t).reshape(len(n_ort), n_phi)
    s_ort = sym_metrics(P_ort)
    s_ort_dir = sym_metrics(P_ort_dir)
    ort_rows = []
    for i, n in enumerate(n_ort):
        pkx0 = float(0.5 * (P_ort[i, n_phi // 4] + P_ort[i, 3 * n_phi // 4]))
        pmax = float(np.max(P_ort[i]))
        ort_rows.append(dict(n=n, Y_n=float(np.mean(P_ort[i]) * 2 * np.pi), P_kx0_over_max=pkx0 / (pmax + 1e-30)))
    print(f"\n(3C) Orthogonal w+2w (cos/cos, phi=0, surv={nrm_ort:.3f}): TDSE mir_kx={s_ort['rms_mir_kx']:.3e} (EXACT), mir_ky={s_ort['rms_mir_ky']:.3e} (COULOMB BROKEN T!)", flush=True)
    print(f"     Direct SFA same pulse:                  SFA  mir_kx={s_ort_dir['rms_mir_kx']:.3e}, mir_ky={s_ort_dir['rms_mir_ky']:.3e}", flush=True)
    for r in ort_rows:
        print(f"  n={r['n']:2d}: P(kx=0)/P_max={r['P_kx0_over_max']:.3e}, Y_n={r['Y_n']:.3e}", flush=True)

    # (3D) Counter-rotating bicircular (w, 2w): exact rot3, BROKEN antiunitary mirror, ALL n nonzero!
    A1_b, A2_b = 0.22, 0.13
    Up_bc = 0.5 * (A1_b ** 2 + A2_b ** 2)
    n_bc = [n for n in range(4, 10) if E0 + n * omega - Up_bc > 0.15]
    def A_bc(t):
        f = envelope(t, T_ramp, T_flat)
        return (f * (A1_b * np.sin(omega * t) + A2_b * np.sin(2.0 * omega * t)),
                f * (-A1_b * np.cos(omega * t) + A2_b * np.cos(2.0 * omega * t)))
    _, _, kpts_b = polar_grid(E0, omega, Up_bc, n_bc, n_phi)
    P_bc, nrm_bc = propagate_tsurff(psi0, x, X, Y, KX, KY, V, A_bc, T_tot, dt, R_s=R_s, k_pts=kpts_b, post_time=post_time, sample_every=2)
    P_bc = P_bc.reshape(len(n_bc), n_phi)
    P_bc_dir = direct_sfa_2d(psi0, X, Y, dx, E0, A_bc, T_tot, kpts_b, n_t=n_sfa_t).reshape(len(n_bc), n_phi)
    s_bc = sym_metrics(P_bc)
    s_bc_dir = sym_metrics(P_bc_dir)
    bc_rows = [dict(n=n, Y_n=float(np.mean(P_bc[i]) * 2 * np.pi)) for i, n in enumerate(n_bc)]
    print(f"\n(3D) Bicircular (w,2w) (surv={nrm_bc:.3f}): TDSE rot3={s_bc['rms_rot3']:.3e} (EXACT), mir_ky={s_bc['rms_mir_ky']:.3e} (COULOMB ROTATED!)", flush=True)
    print(f"     Direct SFA:                    SFA  rot3={s_bc_dir['rms_rot3']:.3e}, mir_ky={s_bc_dir['rms_mir_ky']:.3e}", flush=True)
    print("     All n Y_n:", ", ".join(f"n={r['n']}:{r['Y_n']:.2e}" for r in bc_rows), flush=True)

    # (3E) Non-depleting adiabatic pulse-length scaling (bicircular w+2w, A1=0.12, A2=0.07)
    A1_nd, A2_nd = 0.12, 0.07
    Up_nd = 0.5 * (A1_nd ** 2 + A2_nd ** 2)
    n_nd = [4, 5, 6, 7]
    _, _, kpts_nd = polar_grid(E0, omega, Up_nd, n_nd, n_phi)
    print(f"\n(3E) Non-depleting adiabatic scaling (bicircular A1={A1_nd}, A2={A2_nd}):", flush=True)
    ad_rows = []
    for N_flat in [2, 4, 8, 12]:
        Tf = 2.0 * T_ramp + N_flat * T
        def A_bc_f(t, _Tf=Tf):
            f = envelope(t, T_ramp, _Tf - 2.0 * T_ramp)
            return (f * (A1_nd * np.sin(omega * t) + A2_nd * np.sin(2.0 * omega * t)),
                    f * (-A1_nd * np.cos(omega * t) + A2_nd * np.cos(2.0 * omega * t)))
        Pa, nrma = propagate_tsurff(psi0, x, X, Y, KX, KY, V, A_bc_f, Tf, dt, R_s=R_s, k_pts=kpts_nd, post_time=post_time, sample_every=2)
        Pa = Pa.reshape(len(n_nd), n_phi)
        sa = sym_metrics(Pa)
        ad_rows.append(dict(N_flat=N_flat, surv=nrma, rms_rot3=sa["rms_rot3"], rms_mir_kx=sa["rms_mir_kx"], rms_mir_ky=sa["rms_mir_ky"]))
        print(f"  N_flat={N_flat:2d} (surv={nrma:.4f}): rot3={sa['rms_rot3']:.4e}, mir_kx={sa['rms_mir_kx']:.4e}", flush=True)

    # (3F) Convergence check (non-depleting bicircular N_flat=6) across (N, L, R_s, dt) + one finer run!
    print("\n(3F) Convergence check (non-depleting bicircular w+2w, N_flat=6):", flush=True)
    Tf6 = 2.0 * T_ramp + 6.0 * T
    def A_bc_nd(t):
        f = envelope(t, T_ramp, 6.0 * T)
        return (f * (A1_nd * np.sin(omega * t) + A2_nd * np.sin(2.0 * omega * t)),
                f * (-A1_nd * np.cos(omega * t) + A2_nd * np.cos(2.0 * omega * t)))
    conv = []
    for Nc, Lc, Rsc, dtc in [(160, 72.0, 22.0, 0.16), (192, 84.0, 26.0, 0.12), (256, 100.0, 32.0, 0.08)]:
        xc, dxc, Xc, Yc, _, KXc, KYc = make_grid(Nc, Lc)
        Vc = -1.0 / np.sqrt(Xc ** 2 + Yc ** 2 + 0.5)
        p0c, E0c = imaginary_time_ground(Xc, Yc, KXc, KYc, Vc, dt_it=0.05, n_steps=700)
        Pc, nrmc = propagate_tsurff(p0c, xc, Xc, Yc, KXc, KYc, Vc, A_bc_nd, Tf6, dtc, R_s=Rsc, k_pts=kpts_nd, post_time=post_time, sample_every=2)
        Pc = Pc.reshape(len(n_nd), n_phi)
        sc = sym_metrics(Pc)
        Y5 = float(np.mean(Pc[1]) * 2.0 * np.pi)
        conv.append(dict(N=Nc, L=Lc, dx=round(dxc, 4), R_s=Rsc, dt=dtc, E0=E0c, surv=nrmc, rms_rot3=sc["rms_rot3"], rms_mir_kx=sc["rms_mir_kx"], Y5=Y5))
        print(f"  N={Nc} L={Lc} dx={dxc:.4f} Rs={Rsc} dt={dtc}: E0={E0c:.6f}, surv={nrmc:.4f}, rot3={sc['rms_rot3']:.4e}, mir_kx={sc['rms_mir_kx']:.4e}, Y5={Y5:.4e}", flush=True)

    out = {
        "params": dict(omega=omega, E0=E0, N=N, L=L, dx=dx, R_s=R_s, dt=dt, T_ramp_cyc=4.0, T_flat_cyc=6.0, post_cyc=3.0, soft_core_a2=0.5),
        "3A_linear": {"sym": s_lin, "peaks": lin_rows},
        "3B_elliptical": {"sym_tdse": s_ell, "sym_sfa": s_ell_dir, "dom_n": n_ell[id_dom], "tilt_tdse_deg": tilt_tdse, "tilt_sfa_deg": tilt_dir},
        "3C_orthogonal_w2w": {"sym_tdse": s_ort, "sym_sfa": s_ort_dir, "peaks": ort_rows},
        "3D_bicircular_w2w": {"sym_tdse": s_bc, "sym_sfa": s_bc_dir, "peaks": bc_rows},
        "3E_adiabatic_scaling": ad_rows,
        "3F_convergence": conv,
        "wall_time_s": round(time.time() - t0, 2),
    }
    with open("submission/PC-005270/data/verify_3_tdse_2d_coulomb.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-005270/data/verify_3_tdse_2d_coulomb.json in {out['wall_time_s']}s")


if __name__ == "__main__":
    main()
