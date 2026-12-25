#!/usr/bin/env python3
"""
Exact analytic-piecewise Pastur equation solver for M = D + J with P(a) ~ A_d a^{3/2} near a=0:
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


if __name__ == "__main__":
    a = np.geomspace(1e-5, 1.0, 400)
    P = 2.5 * a**1.5
    om = np.geomspace(1e-3, 0.3, 20)
    dos, _, _, Lam, Ad = solve_pastur_exact(a, P, om, J=0.25)
    exact_A = 2.0 * 2.5 / (0.6875**2.5)
    print(f"Analytic test: Lambda={Lam:.8f} (0.6875), Ad={Ad:.8f} (2.5), A(1e-3)={dos[0]/om[0]**4:.6f} (exact {exact_A:.6f})")
    for alpha in [0.0, 0.5, 1.0, 2.0]:
        a_g = np.geomspace(1e-7, 1.0, 600)
        P_g = (2.5 + alpha) * a_g**(1.5 + alpha)
        J_t = np.sqrt(0.5 * (0.5 + alpha) / (2.5 + alpha))
        om_g = np.geomspace(2e-3, 0.1, 25)
        dos_t, _, _, Lam_t, _ = solve_pastur_exact(a_g, P_g, om_g, J_t)
        ex = float((np.log(dos_t[10]) - np.log(dos_t[6])) / np.log(om_g[10] / om_g[6]))
        print(f"Transition-line alpha={alpha:.1f}: Lambda={Lam_t:.6f}, eff_exp={ex:.4f} (exact {4+2*alpha:.1f})")
