"""Analytical theory, dispersion curves, and exact 1D linearized Vlasov-Maxwell
m=1 slippage solver for PC-005927.
"""
import numpy as np
from scipy import optimize, special


def filamentation_disp(k, vti, ui, wpi, vte, wpe, e_screen=1.0, nu_e=0.0):
    """Purely growing transverse electromagnetic mode (k || x, flow || y).
    Unmagnetized electrons (e_screen=1, nu_e=0): exact Fried-Conte Landau screening.
    Collisional/Bohm-scattered electrons (nu_e > 0): replaces kinetic Landau response
      with Drude conductivity sigma_e = wpe^2 / (gamma + nu_e) => chi_e = wpe^2 * g / (g + nu_e).
    Magnetized electrons (e_screen -> 0): suppresses cross-field return-current screening
      when k rho_e << 1 and gamma << Omega_ce.
    """
    ti_eff = 1.0 + (ui / vti) ** 2

    def disp(g):
        yi = g / (np.sqrt(2.0) * k * vti)
        val = g * g + k * k
        val += wpi * wpi * (1.0 - ti_eff * (1.0 - np.sqrt(np.pi) * yi * special.erfcx(yi)))
        if nu_e > 0.0:
            val += e_screen * wpe * wpe * (g / (g + nu_e))
        else:
            ye = g / (np.sqrt(2.0) * k * vte)
            val += e_screen * wpe * wpe * np.sqrt(np.pi) * ye * special.erfcx(ye)
        return val

    if disp(0.0) >= 0.0:
        return 0.0
    g_hi = wpi * max(1.0, ui) * 3.0 + 0.1
    while disp(g_hi) <= 0.0:
        g_hi *= 2.0
    return optimize.brentq(disp, 0.0, g_hi, xtol=1e-13, rtol=1e-12)


def max_growth(vti, ui, wpi, vte, wpe, e_screen=1.0, nu_e=0.0):
    k_crit = wpi * abs(ui) / vti
    if k_crit <= 1e-12:
        return 0.0, 0.0
    ks = np.linspace(0.02 * k_crit, 0.99 * k_crit, 120)
    gs = np.array([filamentation_disp(k, vti, ui, wpi, vte, wpe, e_screen, nu_e) for k in ks])
    i = int(np.argmax(gs))
    return ks[i] / wpi, gs[i] / wpi  # (k_max * d_i, gamma_max / w_pi)


def rel_kernel_quad(vthe, s_arr):
    """Exact cylindrical quadrature for the 1D relativistic linear phase-mixing kernel:
      K_e^rel(s) = < ((1 - v_y^2) / gamma) * cos(s * z_x) >,
    matching pic2d_fast.cpp initialization (Gaussian v_x, v_y, v_z with sigma = vthe,
    clamped v^2 <= 0.99, u = gamma * v, du_y/dt = A_e(t)).
    Returns (K_e(s), dK_e/ds) on s_arr = k_1 * v_the * t.
    """
    s_arr = np.asarray(s_arr, float)
    if vthe <= 0.0:
        ke = np.exp(-0.5 * s_arr * s_arr)
        return ke, -s_arr * ke
    u, wu = np.polynomial.laguerre.laggauss(80)
    xg, wg = np.polynomial.legendre.leggauss(160)
    zx = 4.0 * (xg + 1.0)
    wzx = 4.0 * wg * (2.0 / np.sqrt(2.0 * np.pi)) * np.exp(-0.5 * zx * zx)
    v2 = np.minimum(0.99, (vthe ** 2) * (zx[:, None] ** 2 + 2.0 * u[None, :]))
    inv_gam = np.sqrt(1.0 - v2)
    W_zx = np.sum(wu[None, :] * (1.0 - (vthe ** 2) * u[None, :]) * inv_gam, axis=1)
    wt = wzx * W_zx
    arg = np.outer(s_arr, zx)
    Ke = np.cos(arg) @ wt
    dKe_ds = -(np.sin(arg) @ (wt * zx))
    return Ke, dKe_ds


def solve_linear_vlasov_m1(Lx, mu, vthe, a0, t_end, nt=1000, relativistic=True):
    """Solve the exact 1D linearized quasi-magnetostatic Vlasov-Maxwell 2nd-kind Volterra
    integral equation for box-scale m=1 electron slippage under body forcing a0*sin(k1*x) y_hat:
      G(0) f(t) + int_0^t G'(t-s) f(s) ds = a0 * [K_i(t) - K_e(t)],
    where f(t) = -E_1(t), B_1(t) = k_1 * int_0^t f(t') dt', and G(t) = k_1^2 + K_e(t) + K_i(t)/mu.
    Returns (t, tau, B1_peak, beta_m1_inv).
    """
    k1 = 2.0 * np.pi / Lx
    vthi = vthe / np.sqrt(mu)
    dt = t_end / nt
    ts = np.linspace(0.0, t_end, nt + 1)
    s_e = k1 * vthe * ts
    if relativistic:
        Ke, dKe_ds = rel_kernel_quad(vthe, s_e)
        Kep = (k1 * vthe) * dKe_ds
        Ki, dKi_ds = rel_kernel_quad(vthi, k1 * vthi * ts)
        Kip = (k1 * vthi) * dKi_ds
    else:
        Ke = np.exp(-0.5 * s_e * s_e)
        Kep = -(k1 * vthe) ** 2 * ts * Ke
        s_i = k1 * vthi * ts
        Ki = np.exp(-0.5 * s_i * s_i)
        Kip = -(k1 * vthi) ** 2 * ts * Ki

    G0 = k1 * k1 + Ke[0] + Ki[0] / mu
    R = Ki - Ke
    Gp = Kep + Kip / mu
    f = np.zeros(nt + 1)
    f[0] = a0 * R[0] / G0
    for n in range(1, nt + 1):
        s_int = 0.5 * Gp[n] * f[0] + (np.dot(Gp[1:n][::-1], f[1:n]) if n > 1 else 0.0)
        f[n] = (a0 * R[n] - dt * s_int) / G0
    B1 = k1 * dt * (np.cumsum(f) - 0.5 * f - 0.5 * f[0])
    beta_m1 = (0.25 * B1 * B1) / (vthe * vthe)
    tau = ts * vthi / Lx
    return ts, tau, B1, beta_m1


if __name__ == "__main__":
    print("=== Asymptotic Weak-Anisotropy Scaling Verification (Delta_i = 0.05) ===")
    vti0, vte0 = 0.05, 0.25
    for mu in [25, 100, 400, 1836]:
        wpi = 1.0 / np.sqrt(mu)
        vti = vte0 / np.sqrt(mu)  # Ti = Te
        ui = vti * np.sqrt(0.05)  # Delta_i = 0.05
        kd_un, g_un = max_growth(vti, ui, wpi, vte0, 1.0, e_screen=1.0)
        kd_mg, g_mg = max_growth(vti, ui, wpi, vte0, 1.0, e_screen=0.0)
        g_un_an = (2 / (3 * np.sqrt(3))) * np.sqrt(2 / np.pi) * (0.05 ** 1.5) * vti * (mu ** -0.5)
        g_mg_an = (2 / (3 * np.sqrt(3))) * np.sqrt(2 / np.pi) * (0.05 ** 1.5) * vti
        print(f"mu={mu:4d}: unmag k*di={kd_un:.4f} g/wpi={g_un:.3e} (an={g_un_an:.3e}) | "
              f"mag(es=0) k*di={kd_mg:.4f} g/wpi={g_mg:.3e} (an={g_mg_an:.3e}) | "
              f"ratio={g_mg/g_un:.2f} (sqrt(mu)={np.sqrt(mu):.2f})")

    print("\n=== Strong-Drift Regime (M_i = u_i/v_thi = 3.0, mu=25, vthe=0.25, Ti=Te) ===")
    for es in [1.0, 0.5, 0.2, 0.1, 0.03, 0.0]:
        kd, g = max_growth(0.05, 0.15, 0.2, 0.25, 1.0, e_screen=es)
        print(f"  e_screen={es:4.2f}: k_max*d_i={kd:.4f}, gamma_max/w_pi={g:.5f}")
    print("\n=== Bohm-like electron scattering (nu_e / w_pe) at M_i=3, mu=25 ===")
    for nu in [0.05, 0.1, 0.3, 1.0, 3.0]:
        kd, g = max_growth(0.05, 0.15, 0.2, 0.25, 1.0, e_screen=1.0, nu_e=nu)
        print(f"  nu_e/wpe={nu:4.2f}: k_max*d_i={kd:.4f}, gamma_max/w_pi={g:.5f}")
    print("\n=== Verify k_w * d_i for strong drift M_i = 3 vs e_screen at mu=100 ===")
    for es in [1.0, 0.3, 0.1, 0.0]:
        kd, g = max_growth(0.025, 0.075, 0.1, 0.25, 1.0, e_screen=es)
        print(f"  mu=100 e_screen={es:4.2f}: k_max*d_i={kd:.4f}, gamma_max/w_pi={g:.5f}")

    print("\n=== Exact 1D Linearized Vlasov-Maxwell m=1 Slippage Check (L/di=16, mu=25, vthe=0.25, S0=0.15) ===")
    a0 = 0.15 * np.pi ** 2 * 0.25 * 0.05 / 80.0
    _, tau, _, bm1_nr = solve_linear_vlasov_m1(80.0, 25.0, 0.25, a0, 1600.0, nt=800, relativistic=False)
    _, tau, _, bm1_rl = solve_linear_vlasov_m1(80.0, 25.0, 0.25, a0, 1600.0, nt=800, relativistic=True)
    for t_tgt in [0.10, 0.25, 0.50, 1.00]:
        print(f"  tau={t_tgt:.2f}: nonrel={np.interp(t_tgt, tau, bm1_nr):.3e}, rel={np.interp(t_tgt, tau, bm1_rl):.3e}")
