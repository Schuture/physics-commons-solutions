"""Analytical theory & dispersion curves for PC-005927:
How pre-magnetized electrons modify the linear ion filamentation dispersion relation
and the Zhou et al. (2022) scaling exponents.
"""
import numpy as np
from scipy import optimize, special


def filamentation_disp(k, vti, ui, wpi, vte, wpe, e_screen=1.0, nu_e=0.0):
    """Purely growing transverse electromagnetic mode (k || x, flow || y).
    Unmagnetized electrons (e_screen=1, nu_e=0): exact Fried-Conte Landau screening.
    Collisional/Bohm-scattered electrons (nu_e > 0): replaces kinetic Landau response
      with Drude conductivity sigma_e = wpe^2 / (gamma + nu_e) => chi_e = wpe^2 * g / (g + nu_e).
      Wait: when nu_e >> g (strong microscale B_e scattering at nu_eff ~ k_we * v_the),
      chi_e = wpe^2 * (g / nu_e), compared to unmagnetized chi_e = sqrt(pi/2)*wpe^2 * (g / (k v_the))!
    Magnetized electrons (e_screen -> 0): suppresses cross-field return-current screening
      when k rho_e << 1 and gamma << Omega_ce.
    """
    ti_eff = 1.0 + (ui / vti) ** 2

    def disp(g):
        yi = g / (np.sqrt(2.0) * k * vti)
        val = g * g + k * k
        val += wpi * wpi * (1.0 - ti_eff * (1.0 - np.sqrt(np.pi) * yi * special.erfcx(yi)))
        if nu_e > 0.0:
            # Interpolate: Drude-like perpendicular screening (e_screen weights kinetic vs scattered)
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


if __name__ == "__main__":
    print("=== Asymptotic Weak-Anisotropy Scaling Verification (Delta_i = 0.05) ===")
    vti0, vte0 = 0.05, 0.25
    for mu in [25, 100, 400, 1836]:
        wpi = 1.0 / np.sqrt(mu)
        vti = vte0 / np.sqrt(mu)  # Ti = Te
        ui = vti * np.sqrt(0.05)  # Delta_i = 0.05
        kd_un, g_un = max_growth(vti, ui, wpi, vte0, 1.0, e_screen=1.0)
        kd_mg, g_mg = max_growth(vti, ui, wpi, vte0, 1.0, e_screen=0.0)
        # Analytical weak-anisotropy predictions:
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
