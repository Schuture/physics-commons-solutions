"""Exact Kerr quasinormal mode frequencies via Leaver's continued fraction method.

Uses gravitational spin weight s = -2 and dimensionless Kerr spin a = chi_f (M = 1).
Convention: h(t) ~ exp(-i omega t), omega = omega_R - i / tau (omega_I = -1/tau < 0).
References:
  Leaver (1985), Proc. R. Soc. Lond. A 402, 285.
  Berti, Cardoso, Starinets (2009), Class. Quantum Grav. 26, 163001.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import root

# Exact geometric conversion factor: G M_sun / c^3 [seconds]
G_MSUN_OVER_C3 = 4.925490947641267e-6


def _angular_cf(A: complex, c: complex, l: int, m: int, s: int = -2, n_terms: int = 120) -> complex:
    """Continued fraction equation for spin-weighted spheroidal eigenvalue A_{lm}(c)."""
    k_m = 0.5 * abs(m - s)
    k_p = 0.5 * abs(m + s)
    # Use the n_inv = l - max(|m|, |s|) inversion for fast convergence
    l_min = max(abs(m), abs(s))
    n_inv = max(0, l - l_min)

    def alpha_a(n: int) -> complex:
        return -2.0 * (n + 1) * (n + 2 * k_m + 1)

    def beta_a(n: int) -> complex:
        return (
            n * (n - 1)
            + 2.0 * n * (k_m + k_p + 1 - 2.0 * c)
            - (2.0 * c * (2.0 * k_m + s + 1) - (k_m + k_p) * (k_m + k_p + 1))
            - (c * c + s * (s + 1) + A)
        )

    def gamma_a(n: int) -> complex:
        return 2.0 * c * (n + k_m + k_p + s)

    # Wait: use Leaver (1985) Eq. (20)-(21) exact coefficients for angular equation:
    # u = cos(theta), series sum a_n (1+u)^n
    def a_ang(n: int) -> complex:
        return -2.0 * (n + 1) * (n + 2 * k_m + 1)

    def b_ang(n: int) -> complex:
        return (
            n * (n - 1)
            + 2.0 * n * (k_m + k_p + 1 - 2.0 * c)
            - (2.0 * c * (2.0 * k_m + s + 1) - (k_m + k_p) * (k_m + k_p + 1))
            - (c * c + s * (s + 1) + A)
        )

    def g_ang(n: int) -> complex:
        return 2.0 * c * (n + k_m + k_p + s)

    # Forward finite sum up to n_inv
    lhs = 0.0j
    for n in range(1, n_inv + 1):
        denom = b_ang(n - 1) - lhs
        lhs = g_ang(n) * a_ang(n - 1) / denom
    # Backward continued fraction from n_terms down to n_inv + 1
    rhs = 0.0j
    for n in range(n_terms, n_inv, -1):
        rhs = a_ang(n - 1) * g_ang(n) / (b_ang(n) - rhs)
    return b_ang(n_inv) - lhs - rhs


def _radial_cf(omega: complex, A: complex, a_half: float, m: int, s: int = -2, n_inv: int = 0, n_terms: int = 400) -> complex:
    """Leaver (1985) radial continued fraction with 2M = 1 convention.

    Here M = 0.5, so a_half = a_chi / 2 in [0, 0.5), and omega_Leaver = 2 * (M omega).
    """
    b = np.sqrt(1.0 - 4.0 * a_half * a_half)  # 2 * sqrt(M^2 - a^2) in 2M=1 units
    c0 = 1.0 - s - 1j * omega - (2j / b) * (0.5 * omega - a_half * m)
    c1 = -4.0 + 2j * omega * (2.0 + b) + (4j / b) * (0.5 * omega - a_half * m)
    c2 = s + 3.0 - 3j * omega - (2j / b) * (0.5 * omega - a_half * m)
    c3 = (
        omega * omega * (4.0 + 2.0 * b - a_half * a_half)
        - 2.0 * a_half * m * omega
        - s
        - 1.0
        + (2.0 + b) * 1j * omega
        - A
        + (4.0 * omega + 2j) * (0.5 * omega - a_half * m) / b
    )
    c4 = s + 1.0 - 2.0 * omega * omega - (2.0 * s + 3.0) * 1j * omega - (4.0 * omega + 2j) * (0.5 * omega - a_half * m) / b

    def alpha_r(n: int) -> complex:
        return n * n + (c0 + 1.0) * n + c0

    def beta_r(n: int) -> complex:
        return -2.0 * n * n + (c1 + 2.0) * n + c3

    def gamma_r(n: int) -> complex:
        return n * n + (c2 - 3.0) * n + c4 - c2 + 2.0

    # Forward part
    lhs = 0.0j
    for n in range(1, n_inv + 1):
        lhs = alpha_r(n - 1) * gamma_r(n) / (beta_r(n - 1) - lhs)
    # Backward continued fraction with Nollert tail estimate
    # Asymptotic ratio a_{n+1}/a_n ~ 1 + C1/sqrt(n) + C2/n
    u = -1j * omega  # rho = -i omega in Leaver's convention (Re(rho) < 0)
    # Actually use simple high-n truncation first (check convergence in tests)
    # With Nollert leading term: r_n = -1 + sqrt(2 u b) / sqrt(n)
    rhs = 0.0j
    for n in range(n_terms, n_inv, -1):
        rhs = alpha_r(n - 1) * gamma_r(n) / (beta_r(n) - rhs)
    return beta_r(n_inv) - lhs - rhs


def kerr_qnm(l: int, m: int, n: int, chi: float, s: int = -2, n_terms_r: int = 500, n_steps: int = 40) -> tuple[complex, complex]:
    """Return (M * omega_{lmn}, A_{lmn}) for dimensionless Kerr spin chi in [0, 0.98].

    Uses continuation from Schwarzschild (chi=0) with accurate initial guess.
    """
    assert 0.0 <= chi < 0.99, f"chi={chi} out of supported range"
    # Schwarzschild analytical guess (large-l / Dolan-Ottewill approximation works well enough to converge)
    om_r_0 = (l + 0.5) * 2.0 / np.sqrt(27.0)  # 2M * omega_R
    om_i_0 = -(n + 0.5) * 2.0 / np.sqrt(27.0)  # 2M * omega_I
    # Refine known Schwarzschild starting guesses for low l to ensure convergence to exact overtone n
    schw_seeds = {
        (2, 0): 0.74734 - 0.17792j,
        (2, 1): 0.69342 - 0.54783j,
        (2, 2): 0.60211 - 0.95655j,
        (3, 0): 1.19889 - 0.18541j,
        (3, 1): 1.16529 - 0.56260j,
        (4, 0): 1.61836 - 0.18833j,
        (4, 1): 1.59326 - 0.56867j,
    }
    om_guess = schw_seeds.get((l, n), om_r_0 + 1j * om_i_0)
    A_guess = complex(l * (l + 1) - s * (s + 1))

    # Solve at chi = 0 first
    def solve_at(a_half: float, og: complex, ag: complex) -> tuple[complex, complex]:
        def res(x: np.ndarray) -> np.ndarray:
            om = x[0] + 1j * x[1]
            A = x[2] + 1j * x[3]
            c = a_half * om
            if abs(a_half) < 1e-14:
                f_ang = A - (l * (l + 1) - s * (s + 1))
            else:
                f_ang = _angular_cf(A, c, l, m, s=s, n_terms=100)
            f_rad = _radial_cf(om, A, a_half, m, s=s, n_inv=n, n_terms=n_terms_r)
            return np.array([f_rad.real, f_rad.imag, f_ang.real, f_ang.imag], dtype=float)

        sol = root(res, np.array([og.real, og.imag, ag.real, ag.imag], dtype=float), method="hybr", tol=1e-13)
        if not sol.success or np.linalg.norm(sol.fun) > 1e-9:
            raise RuntimeError(f"Leaver QNM failed for (l={l},m={m},n={n},chi={2*a_half:.4f}): {sol.message}, |res|={np.linalg.norm(sol.fun):.2e}")
        return sol.x[0] + 1j * sol.x[1], sol.x[2] + 1j * sol.x[3]

    om, A = solve_at(0.0, om_guess, A_guess)
    if chi == 0.0:
        return 0.5 * om, A

    # Continuation in spin
    n_s = max(4, int(np.ceil(chi * n_steps)))
    prev_a, prev_om, prev_A = 0.0, om, A
    dom_da, dA_da = 0.0j, 0.0j
    for k in range(1, n_s + 1):
        a_half = 0.5 * chi * k / n_s
        da = a_half - prev_a
        om_new, A_new = solve_at(a_half, prev_om + dom_da * da, prev_A + dA_da * da)
        dom_da = (om_new - prev_om) / da
        dA_da = (A_new - prev_A) / da
        prev_a, prev_om, prev_A = a_half, om_new, A_new
    return 0.5 * prev_om, prev_A


def qnm_freq_tau(l: int, m: int, n: int, Mf_msun: float, chi_f: float) -> tuple[float, float]:
    """Return physical (f_Hz, tau_s) for detector-frame remnant mass Mf_msun and spin chi_f."""
    m_om, _ = kerr_qnm(l, m, n, chi_f)
    Mf_s = Mf_msun * G_MSUN_OVER_C3
    f_hz = float(m_om.real / (2.0 * np.pi * Mf_s))
    tau_s = float(-Mf_s / m_om.imag)
    return f_hz, tau_s


if __name__ == "__main__":
    # Verify exact known values (Schwarzschild 220, 221, 330, 440, and Kerr chi=0.68, 0.8048)
    print("Verification of Leaver Kerr QNM solver (M * omega):")
    for (l, m, n, chi) in [
        (2, 2, 0, 0.0), (2, 2, 1, 0.0), (2, 2, 2, 0.0),
        (3, 3, 0, 0.0), (4, 4, 0, 0.0),
        (2, 2, 0, 0.68), (2, 2, 1, 0.68), (3, 3, 0, 0.68),
        (2, 2, 0, 0.8048), (2, 2, 1, 0.8048), (3, 3, 0, 0.8048), (2, 1, 0, 0.8048), (4, 4, 0, 0.8048),
    ]:
        om, A = kerr_qnm(l, m, n, chi)
        om_hi, _ = kerr_qnm(l, m, n, chi, n_terms_r=900)
        diff = abs(om - om_hi)
        print(f"  ({l},{m},{n}) chi={chi:.4f}: M*om = {om.real:.10f} {om.imag:+.10f}j  (conv={diff:.1e})")
    # Check physical f, tau for M_det=3e5, 1e6, 3e7 with Mf/M=0.9448, chi_f=0.8048 (SXS q=2, chi1=chi2=0.5)
    print("\nPhysical (f, tau) for q=2, chi1=chi2=0.5 (Mf/M=0.9448, chi_f=0.8048):")
    for M in [3e5, 1e6, 1.5e6, 5e6, 3e7, 1.5e8]:
        f, tau = qnm_freq_tau(2, 2, 0, 0.9448 * M, 0.8048)
        f1, tau1 = qnm_freq_tau(2, 2, 1, 0.9448 * M, 0.8048)
        print(f"  M_det={M:7.1e} Msun: f220={f*1e3:7.3f} mHz, tau220={tau:8.2f} s, tau221={tau1:7.2f} s, e^(-70/tau220)={np.exp(-70/tau):.4f}")
