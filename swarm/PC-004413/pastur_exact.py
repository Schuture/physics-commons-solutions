#!/usr/bin/env python3
"""
Numerical Pastur solver with analytic integration of a piecewise interpolant:
  Lambda * w + J^2 * w^2 * I(w) = lambda + i*0^+,   I(w) = int_0^{a_M} P(a)/(a^2 (w - a)) da,
  rho_M(lambda) = Im(w) / (pi * J^2),   D(omega) = 2 * omega * rho_M(omega^2).
"""
import numpy as np


def _I_pastur(w, a, f, Ad_eff):
    sw = np.sqrt(w)
    sa0 = np.sqrt(a[0])
    I0 = (Ad_eff / sw) * np.log((sw + sa0) / (sw - sa0))
    da = np.diff(a)
    s = np.diff(f) / da
    I_seg = -s * da + (f[:-1] + s * (w - a[:-1])) * (np.log(w - a[:-1]) - np.log(w - a[1:]))
    return I0 + np.sum(I_seg)


def solve_pastur_exact(a_grid, Pa, om_grid, J, Lambda=None, eps_rel=1e-9):
    """Use the quartic edge model below a_grid[0] and linear P/a^2 above it.

    For other edge exponents, evaluate only at frequencies for which
    Re w is well above a_grid[0]. The ansatz for the missing interval
    imposes a 3/2 power there. As in the archived comparison, the returned
    density uses Im(w)/(pi J^2) as a proxy for the zero-broadening limit.
    At finite eta = Im(z), -Im(g(z))/pi would use Im(w) - eta instead.
    Both regularization and the retained eta can bias small densities.
    """
    a = np.asarray(a_grid, dtype=float)
    P = np.asarray(Pa, dtype=float)
    Ad_eff = P[0] / (a[0]**1.5)
    norm_seg = np.sum(0.5 * (P[:-1] + P[1:]) * np.diff(a))
    norm_0 = 0.4 * Ad_eff * (a[0]**2.5)
    scale = norm_0 + norm_seg
    P = P / scale
    Ad_eff = Ad_eff / scale
    f = P / (a * a)
    if Lambda is None:
        int_a2 = 2.0 * Ad_eff * np.sqrt(a[0]) + np.sum(0.5 * (f[:-1] + f[1:]) * np.diff(a))
        Lambda = 1.0 - J**2 * int_a2
    dos = np.empty_like(om_grid, dtype=float)
    rhos = np.empty_like(om_grid, dtype=float)
    ws = np.empty_like(om_grid, dtype=complex)
    for i, om in enumerate(om_grid):
        lam = om * om
        z = lam + 1j * eps_rel * lam
        r0 = lam / Lambda
        w = r0 + 1j * max((np.pi * J**2 * Ad_eff / Lambda) * (r0**1.5), 1e-18)
        for _ in range(120):
            Iw = _I_pastur(w, a, f, Ad_eff)
            dw = 1e-7 * max(abs(w), 1e-15)
            Ip = (_I_pastur(w + dw, a, f, Ad_eff) - Iw) / dw
            F = Lambda * w + J**2 * w * w * Iw - z
            Fp = Lambda + J**2 * (2.0 * w * Iw + w * w * Ip)
            step = F / Fp
            alpha = 1.0
            while alpha > 1e-4 and (w - alpha * step).imag <= 0:
                alpha *= 0.5
            w_new = w - alpha * step
            if abs(w_new - w) < 1e-13 * max(abs(w), 1e-15):
                w = w_new
                break
            w = w_new
        ws[i] = w
        rho = w.imag / (np.pi * J**2)
        rhos[i] = rho
        dos[i] = 2.0 * om * rho
    return dos, rhos, ws, Lambda, Ad_eff


def test_supplied_densities():
    """Check the solver on synthetic densities with known edge laws."""
    a = np.geomspace(1e-5, 1.0, 400)
    P = 2.5 * a**1.5
    om = np.geomspace(1e-3, 0.3, 20)
    dos, _, _, Lam, Ad = solve_pastur_exact(a, P, om, J=0.25)
    exact_A = 2.0 * 2.5 / (0.6875**2.5)
    print(f"Analytic test: Lambda={Lam:.8f} (0.6875), Ad={Ad:.8f} (2.5), A(1e-3)={dos[0]/om[0]**4:.6f} (exact {exact_A:.6f})")
    if not np.isclose(dos[0] / om[0]**4, exact_A, rtol=2e-4):
        raise ArithmeticError("Quartic coefficient test failed")
    for alpha in [0.0, 0.5, 1.0, 2.0]:
        a_g = np.geomspace(1e-7, 1.0, 600)
        P_g = (2.5 + alpha) * a_g**(1.5 + alpha)
        J_t = np.sqrt(0.5 * (0.5 + alpha) / (2.5 + alpha))
        om_g = np.geomspace(2e-3, 0.1, 25)
        # At alpha=2 the default broadening dominates this small signal.
        # Keep the original evaluation and repeat with smaller broadening.
        for eps in ([1e-9, 1e-14] if alpha == 2.0 else [1e-9]):
            dos_t, _, _, Lam_t, _ = solve_pastur_exact(a_g, P_g, om_g, J_t, eps_rel=eps)
            ex = float(np.log(dos_t[10] / dos_t[6]) / np.log(om_g[10] / om_g[6]))
            print(f"Synthetic alpha={alpha:.1f}, eps_rel={eps:.0e}: Lambda={Lam_t:.6f}, "
                  f"eff_exp={ex:.4f} (limiting {4+2*alpha:.1f})")
        if not np.isfinite(ex) or abs(ex - (4 + 2*alpha)) > 0.05:
            raise ArithmeticError(f"Synthetic power test failed for alpha={alpha}")


if __name__ == "__main__":
    test_supplied_densities()
