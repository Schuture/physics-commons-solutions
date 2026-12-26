"""Exact kinetic linear dispersion solvers for Weibel and ion filamentation instabilities.

1. Unmagnetized bi-Maxwellian Weibel instability (transverse k || x, T_y > T_x).
2. Symmetric/asymmetric counter-streaming ion filamentation instability with
   (a) unmagnetized Boltzmann/kinetic electrons, vs
   (b) fluid-frozen / magnetized (immobile-perpendicular) electron limit.
Used to validate pic2d.cpp linear growth rates and to derive theoretical predictions
for pre-magnetized electron screening effects.
"""
import numpy as np
from scipy import optimize, special


def plasma_Z(zeta):
    """Fried-Conte plasma dispersion function Z(zeta) = i*sqrt(pi)*w(zeta)."""
    return 1j * np.sqrt(np.pi) * special.wofz(zeta)


def plasma_Zp(zeta):
    return -2.0 * (1.0 + zeta * plasma_Z(zeta))


def weibel_growth_bimax(k, vtx, vty, wps=1.0, c=1.0):
    """Solve exact purely growing (omega = i*gamma) Weibel dispersion for 1 species (or list).
    1 - k^2 c^2 / omega^2 - sum_s (wps_s^2 / omega^2) * [1 + (vty_s^2/vtx_s^2) * (1 + zeta_s Z(zeta_s))] = 0
    where zeta_s = omega / (sqrt(2) * k * vtx_s).
    Note: vtx = sqrt(Tx/m), vty = sqrt(Ty/m).
    For omega = i*g (g > 0), zeta = i*y with y = g / (sqrt(2)*k*vtx), and
    1 + zeta Z(zeta) = 1 - sqrt(pi)*y*exp(y^2)*erfc(y) > 0, strictly decreasing in y from 1 to 0.
    Wait: check sign! With omega = i*g:
      omega^2 = -g^2, so:
      1 + k^2 c^2/g^2 + sum (wps^2/g^2) [1 - (vty^2/vtx^2)(1 - sqrt(pi)*y*erfcx(y))] = 0
    Wait: check Fried-Conte limit y->inf: Z(iy) = i/(y) + i/(2 y^3) + ...,
      so 1 + (iy)*Z(iy) = -1/(2 y^2) < 0!
      Wait: check derivative! dZ/dz = -2(1 + z Z(z)) = 1/z^2 + ... -> -2(1 + z Z) -> 1/z^2 -> 1 + z Z -> -1/(2 z^2)!
      For z = i y: -1/(2*(iy)^2) = +1/(2 y^2) > 0!
      And 1 + (vty^2/vtx^2) * (-0.5 * Z'(iy)) = 1 - (vty^2/vtx^2) * (1 + iy Z(iy))?
      Check exact Davidson+ (1972) Eq. (5) / Hanebring (2026) Eq. (10):
        1 - k^2 c^2/omega^2 - sum wps^2/omega^2 [1 + (Ty/(2 Tx)) Z'(zeta)] = 0
      Wait: with vtx = sqrt(Tx/m), zeta = omega / (sqrt(2) k vtx),
        Z'(zeta) = -2(1 + zeta Z(zeta)), so (Ty/(2 Tx)) Z'(zeta) = -(Ty/Tx) (1 + zeta Z(zeta)).
      For static limit omega -> 0 (zeta -> 0): Z'(0) = -2, so bracket -> 1 - Ty/Tx = -Delta < 0!
      Then 1 + k^2 c^2 / g^2 + sum (wps^2/g^2)(1 - Ty/Tx) = 0 => unstable iff k^2 c^2 < sum wps^2 (Ty/Tx - 1)!
    """
    if np.ndim(wps) == 0:
        wps, vtx, vty = [wps], [vtx], [vty]

    def disp(g):
        # Multiply dispersion relation by g^2 to avoid cancellation as g -> 0+
        val = g * g + (k * c) ** 2
        for wp, vx, vy in zip(wps, vtx, vty):
            y = g / (np.sqrt(2.0) * k * vx)
            term = 1.0 - (vy / vx) ** 2 * (1.0 - np.sqrt(np.pi) * y * special.erfcx(y))
            val += wp * wp * term
        return val

    # Unstable iff disp(0) < 0
    g0 = disp(0.0)
    if g0 >= 0:
        return 0.0
    g_hi = max(wps) * max(vy / c for vy in vty) * 2.0 + 1.0
    while disp(g_hi) <= 0:
        g_hi *= 2.0
    return optimize.brentq(disp, 0.0, g_hi, xtol=1e-13, rtol=1e-12)


def filamentation_growth(k, vth_i, u_i, wpi, vth_e, wpe, e_screen_factor=1.0, c=1.0, u_e=0.0):
    """Exact purely growing electromagnetic filamentation dispersion for symmetric
    counter-streaming ion beams (+/- u_i, thermal spread vth_i) and electrons
    (+/- u_e, thermal spread vth_e) with optional electron perpendicular-response
    suppression factor e_screen_factor in [0, 1] (0 = magnetically frozen electrons).

    For two symmetric Maxwellian beams with drift +/- u_s in y, k in x, thermal (vtx, vty):
      <vy^2> = vty^2 + u^2!
    Since k || x is orthogonal to vy, the vy integral decouples completely from vx,
    so it is EXACTLY the bi-Maxwellian formula with Ty_eff / Tx = 1 + u_s^2 / vth_s^2!
    """
    ti_eff = 1.0 + (u_i / vth_i) ** 2
    te_eff = 1.0 + (u_e / vth_e) ** 2

    def disp(g):
        yi = g / (np.sqrt(2.0) * k * vth_i)
        ye = g / (np.sqrt(2.0) * k * vth_e)
        val = g * g + (k * c) ** 2
        val += wpi * wpi * (1.0 - ti_eff * (1.0 - np.sqrt(np.pi) * yi * special.erfcx(yi)))
        val += e_screen_factor * wpe * wpe * (1.0 - te_eff * (1.0 - np.sqrt(np.pi) * ye * special.erfcx(ye)))
        return val

    if disp(0.0) >= 0:
        return 0.0
    g_hi = max(wpi * (u_i / c + vth_i / c), wpe * (u_e / c + vth_e / c)) * 5.0 + 0.1
    while disp(g_hi) <= 0:
        g_hi *= 2.0
    return optimize.brentq(disp, 0.0, g_hi, xtol=1e-13, rtol=1e-12)


if __name__ == "__main__":
    # Quick sanity table: check classic bi-Maxwellian asymptotic gamma_max ~ (2/3)^(3/2) / sqrt(pi) * Delta^(3/2) * vtx/c * wpe
    print("=== Bi-Maxwellian e-Weibel (vtx=0.25, T_y/T_x=2 => Delta=1) ===")
    ks = np.linspace(0.05, 1.1, 22)
    gs = [weibel_growth_bimax(k, 0.25, 0.25 * np.sqrt(2.0), wps=1.0) for k in ks]
    imax = int(np.argmax(gs))
    print(f"k_max = {ks[imax]:.3f} d_e^-1, gamma_max = {gs[imax]:.5f} w_pe")

    print("\n=== Ion filamentation (mi/me=25, vth_e=0.25, vth_i=0.05, u_i=0.15 => M_i=3) ===")
    for f in [1.0, 0.5, 0.1, 0.0]:
        ks_i = np.linspace(0.1, 5.0, 200)
        gs_i = [filamentation_growth(k / 5.0, 0.05, 0.15, 0.2, 0.25, 1.0, e_screen_factor=f) * 5.0 for k in ks_i]
        im = int(np.argmax(gs_i))
        print(f"  e_screen={f:.1f}: k_max*d_i={ks_i[im]:.3f}, gamma_max/w_pi={gs_i[im]:.5f}")
