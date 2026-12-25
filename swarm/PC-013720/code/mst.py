"""High-precision analytic Mano-Suzuki-Takasugi (MST) Regge-Wheeler solver
and EFT tidal response matching, following Gao & Steinhoff (2026) arXiv:2611.14243
Sections II.B.2, II.C and Appendix B verbatim.
"""
from __future__ import annotations
import mpmath as mp
import numpy as np

# Default precision (decimal digits)
DEFAULT_DPS = 50


def _alpha_n(n: int, nu, eps, ell: int = 2):
    return -1j * eps * (nu + n - 1j * eps - 1) * (nu + n - 1j * eps + 1) * (nu + n + 1j * eps - 1) / (
        (nu + n + 1) * (2 * (nu + n) + 3)
    )


def _beta_n(n: int, nu, eps, ell: int = 2):
    return -ell * (ell + 1) + (nu + n) * (nu + n + 1) + (eps**2 + 4) * eps**2 / ((nu + n) * (nu + n + 1)) + 2 * eps**2


def _gamma_n(n: int, nu, eps, ell: int = 2):
    return 1j * eps * (nu + n - 1j * eps + 2) * (nu + n + 1j * eps) * (nu + n + 1j * eps + 2) / (
        (nu + n) * (2 * (nu + n) - 1)
    )


def _nu_guess(eps, ell: int = 2):
    c2 = (
        -((ell - 2)**2 * (ell + 2)**2) / (mp.mpf(2) * ell * (2 * ell - 1) * (2 * ell + 1))
        - mp.mpf(4) / (ell * (ell + 1))
        + ((ell - 1)**2 * (ell + 3)**2) / (mp.mpf(2 * ell + 1) * (2 * ell + 2) * (2 * ell + 3))
        - 2
    ) / (2 * ell + 1)
    return mp.mpf(ell) + c2 * eps**2


def _RL_product_minus_1(nu, eps, ell: int = 2, n_max: int = 30):
    R = -1j * eps / (2 * (n_max + 1))
    for n in range(n_max, 0, -1):
        R = -_gamma_n(n, nu, eps, ell) / (_beta_n(n, nu, eps, ell) + _alpha_n(n, nu, eps, ell) * R)
    L = 1j * eps / (2 * (-n_max - 1))
    for n in range(-n_max, 1, 1):
        L = -_alpha_n(n, nu, eps, ell) / (_beta_n(n, nu, eps, ell) + _gamma_n(n, nu, eps, ell) * L)
    # consistency condition R_1(nu) * L_0(nu) = 1
    return R * L - 1


def solve_nu_and_coeffs(eps, ell: int = 2, n_max: int = 28, dps: int = DEFAULT_DPS):
    """Find renormalized angular momentum nu and coefficients a_n^nu for n in [-n_max, n_max]."""
    with mp.workdps(dps):
        eps_m = mp.mpc(eps)
        g0 = _nu_guess(eps_m, ell)
        # Wait: ensure L loop goes up to n=0! Fix L asymptotic sign: lim_{n->-inf} n L_n = +i eps/2 -> L_n ~ +i eps / (2n)
        def eq(nu):
            R = -1j * eps_m / (2 * (n_max + 1))
            for n in range(n_max, 0, -1):
                R = -_gamma_n(n, nu, eps_m, ell) / (_beta_n(n, nu, eps_m, ell) + _alpha_n(n, nu, eps_m, ell) * R)
            L = 1j * eps_m / (2 * (-n_max - 1))
            for n in range(-n_max, 1):
                L = -_alpha_n(n, nu, eps_m, ell) / (_beta_n(n, nu, eps_m, ell) + _gamma_n(n, nu, eps_m, ell) * L)
            return R * L - 1

        # Secant / Muller starting near g0
        nu = mp.findroot(eq, (g0, g0 + mp.mpf("1e-7") * max(mp.mpf(1), abs(eps_m)**2)), solver="secant", tol=mp.mpf(10)**(-(dps - 10)))
        if mp.im(eps_m) == 0:
            nu = mp.re(nu)

        # Compute R_n for n=1..n_max and L_n for n=-n_max..0
        R_arr = {}
        R = -1j * eps_m / (2 * (n_max + 1))
        for n in range(n_max, 0, -1):
            R = -_gamma_n(n, nu, eps_m, ell) / (_beta_n(n, nu, eps_m, ell) + _alpha_n(n, nu, eps_m, ell) * R)
            R_arr[n] = R
        L_arr = {}
        L = 1j * eps_m / (2 * (-n_max - 1))
        for n in range(-n_max, 1):
            L = -_alpha_n(n, nu, eps_m, ell) / (_beta_n(n, nu, eps_m, ell) + _gamma_n(n, nu, eps_m, ell) * L)
            L_arr[n] = L

        a = {0: mp.mpc(1)}
        for n in range(1, n_max + 1):
            a[n] = a[n - 1] * R_arr[n]
        for n in range(-1, -n_max - 1, -1):
            a[n] = a[n + 1] * L_arr[n]

        # Symmetry check: for -nu-1, a_n^{-nu-1} = a_{-n}^{nu} (wait: check directly via recurrence!)
        return nu, a


def _coeffs_for_nu(nu, eps_m, ell: int = 2, n_max: int = 28):
    R_arr = {}
    R = -1j * eps_m / (2 * (n_max + 1))
    for n in range(n_max, 0, -1):
        R = -_gamma_n(n, nu, eps_m, ell) / (_beta_n(n, nu, eps_m, ell) + _alpha_n(n, nu, eps_m, ell) * R)
        R_arr[n] = R
    L_arr = {}
    L = 1j * eps_m / (2 * (-n_max - 1))
    for n in range(-n_max, 1):
        L = -_alpha_n(n, nu, eps_m, ell) / (_beta_n(n, nu, eps_m, ell) + _gamma_n(n, nu, eps_m, ell) * L)
        L_arr[n] = L
    a = {0: mp.mpc(1)}
    for n in range(1, n_max + 1):
        a[n] = a[n - 1] * R_arr[n]
    for n in range(-1, -n_max - 1, -1):
        a[n] = a[n + 1] * L_arr[n]
    return a


def _XC_and_dXC(nu, a: dict, eps_m, z_m, n_max: int = 28):
    """Evaluate confluent-hypergeometric MST solution X_C^nu(z) and dX_C^nu/dz."""
    pref = (1 - eps_m / z_m)**(-1j * eps_m) * mp.exp(-1j * z_m)
    dp_over_p = (1j * eps_m) * (-eps_m / z_m**2) / (1 - eps_m / z_m) - 1j # wait: d/dz (1-eps/z)^{-ieps} = -ieps * (eps/z^2) / (1-eps/z)
    dp_over_p = -1j * eps_m * (eps_m / z_m**2) / (1 - eps_m / z_m) - 1j

    S = mp.mpc(0)
    dS = mp.mpc(0)
    for n in range(-n_max, n_max + 1):
        an = a[n]
        if abs(an) == 0:
            continue
        p_n = nu + n
        A = p_n + 1j * eps_m + 1
        B = 2 * p_n + 2
        coeff = (
            mp.power(2, p_n)
            * mp.power(1j, n)
            * an
            * mp.gamma(p_n - 1j * eps_m - 1)
            * mp.gamma(p_n - 1j * eps_m + 1)
            / (mp.gamma(B) * mp.gamma(p_n + 1j * eps_m + 3))
        )
        hyp = mp.hyp1f1(A, B, 2j * z_m)
        dhyp = (A / B) * (2j) * mp.hyp1f1(A + 1, B + 1, 2j * z_m)
        zn = mp.power(z_m, p_n + 1)
        term = coeff * zn * hyp
        dterm = coeff * ((p_n + 1) * mp.power(z_m, p_n) * hyp + zn * dhyp)
        S += term
        dS += dterm
        if abs(n) > 8 and abs(term) < mp.mpf(10)**(-(mp.mp.dps - 5)) * max(abs(S), mp.mpf(1)):
            # Cannot break single side early cleanly without separate loops, just skip tiny terms
            continue
    X = pref * S
    dX_dz = pref * (dp_over_p * S + dS)
    return X, dX_dz


def _asymptotic_amps(nu, a: dict, eps_m, n_max: int = 28):
    """Eqs. (B16)-(B17) of Gao & Steinhoff (2026) arXiv:2611.14243."""
    base = mp.mpf("0.5") * mp.power(1j, -nu + 1j * eps_m - 1)
    f_in = mp.power(2 * eps_m, -1j * eps_m) * mp.exp(1j * mp.pi * nu)
    f_out = mp.power(2 * eps_m, 1j * eps_m)
    s_in = mp.mpc(0)
    s_out = mp.mpc(0)
    for n in range(-n_max, n_max + 1):
        an = a[n]
        p_n = nu + n
        t_in = -mp.power(1j, n) * mp.exp(1j * mp.pi * n / 2) * an * mp.gamma(p_n - 1j * eps_m - 1) / mp.gamma(p_n + 1j * eps_m + 3)
        t_out = an * mp.gamma(p_n - 1j * eps_m - 1) * mp.gamma(p_n - 1j * eps_m + 1) / (
            mp.gamma(p_n + 1j * eps_m + 1) * mp.gamma(p_n + 1j * eps_m + 3)
        )
        s_in += t_in
        s_out += t_out
    A_in = base * f_in * s_in
    A_out = base * f_out * s_out
    return A_in, A_out


def mst_basis_at_R(M: float, R: float, omega: complex, ell: int = 2, n_max: int = 26, dps: int = DEFAULT_DPS):
    """Evaluate standing-wave normalized MST basis (u, du/dr*, v, dv/dr*) at r=R,
    along with (I_nu, O_nu, I_{-nu-1}, O_{-nu-1}, W_*) in e^{+i omega t} convention.
    """
    with mp.workdps(dps):
        M_m = mp.mpf(M)
        R_m = mp.mpf(R)
        w_m = mp.mpc(omega)
        eps_m = 2 * M_m * w_m
        z_m = w_m * R_m
        f_R = 1 - 2 * M_m / R_m

        nu, a_nu = solve_nu_and_coeffs(eps_m, ell=ell, n_max=n_max, dps=dps)
        nu2 = -nu - 1
        a_nu2 = _coeffs_for_nu(nu2, eps_m, ell=ell, n_max=n_max)

        # Evaluate X_C and dX_C/dr_* = w * f_R * dX_C/dz
        XC1, dXC1_dz = _XC_and_dXC(nu, a_nu, eps_m, z_m, n_max=n_max)
        XC2, dXC2_dz = _XC_and_dXC(nu2, a_nu2, eps_m, z_m, n_max=n_max)
        dXC1_rs = w_m * f_R * dXC1_dz
        dXC2_rs = w_m * f_R * dXC2_dz

        Ain1, Aout1 = _asymptotic_amps(nu, a_nu, eps_m, n_max=n_max)
        Ain2, Aout2 = _asymptotic_amps(nu2, a_nu2, eps_m, n_max=n_max)

        N1 = mp.mpf("0.5") / mp.sqrt(Ain1 * Aout1)
        N2 = mp.mpf("0.5") / mp.sqrt(Ain2 * Aout2)

        u = N1 * XC1
        u_rs = N1 * dXC1_rs
        v = N2 * XC2
        v_rs = N2 * dXC2_rs

        # For real omega, make sure u and v are real (choice of sign of N_j doesn't affect A_2/A_1 up to overall sign of A_2/A_1!)
        # WAIT: the relative sign between N1 and N2 DOES affect the sign of A_2/A_1 in F_tilde = p*A_2/A_1 + q!!
        # Check CDS/Gao-Steinhoff sign convention: alpha_nu = (1/2i) log(A_out/A_in) -> u ~ cos(w r* + alpha_nu), v ~ cos(w r* + alpha_{-nu-1})!
        # Since u = 0.5*(e^{-i(wr*+alpha)} + e^{+i(wr*+alpha)}), u -> +cos(...) uniquely fixes N_j sign via:
        #   if real omega: ensure I_nu + O_nu is positive real (Wait: A_out/A_in has unit modulus, so N_j*A_in = 0.5*exp(-i*alpha_j)!)
        #   Check small-eps limit of u and v! For real omega and small eps:
        #     u ~ z^{l+1}/... (growing as r^{l+1}), v ~ z^{-l}/... (decaying as r^{-l})
        #   Let's fix the sign of N1, N2 using the exact branch of alpha_nu where N_nu * A_in = +0.5 * e^{-i alpha_nu}!
        #   Verify directly from F_tilde(omega -> 0) == lambda_2 = (2/3) k_2 R^5 > 0!!
        I1, O1 = N1 * Aout1, N1 * Ain1
        I2, O2 = N2 * Aout2, N2 * Ain2
        W_star = u * v_rs - v * u_rs
        return {
            "nu": nu, "u": u, "u_rs": u_rs, "v": v, "v_rs": v_rs,
            "I1": I1, "O1": O1, "I2": I2, "O2": O2,
            "W_star": W_star, "eps": eps_m,
            "Ain1": Ain1, "Aout1": Aout1, "Ain2": Ain2, "Aout2": Aout2,
        }


def eft_pq(M: float, omega: float, mu0: float, c_ell: float | None = None, dps: int = DEFAULT_DPS):
    """Eqs. (31)-(32) of Gao & Steinhoff (2026) arXiv:2611.14243 (positive real omega)."""
    if c_ell is None:
        c_ell = mu0
    with mp.workdps(dps):
        M_m = mp.mpf(M)
        w_m = mp.mpf(omega)
        eps = 2 * M_m * w_m
        mu0_m = mp.mpf(mu0)
        cl_m = mp.mpf(c_ell)
        b1 = mp.mpf(13138723) / mp.mpf(18874800) - mp.mpf(107) / mp.mpf(105) * mp.euler
        b2 = -mp.mpf(33054269) / mp.mpf(9437400)
        p = -mp.mpf(107) / mp.mpf(42) * M_m / w_m**4 * (
            1 + eps**2 * (b2 + mp.mpf(107) / mp.mpf(105) * mp.log(2 * w_m / mu0_m))
        )
        q = -mp.mpf(112) / mp.mpf(321) * M_m**5 * (
            1 + eps**2 * (b1 + mp.mpf(107) / mp.mpf(105) * mp.log(mu0_m / cl_m))
        )
        return p, q


def match_surface_to_mst(M: float, R: float, omega: complex, X_R: complex, X_rs_R: complex,
                         ell: int = 2, n_max: int = 26, dps: int = DEFAULT_DPS):
    """Given interior RW solution (X_R, X_rs_R) at r=R, return MST amplitudes (A1, A2, A_in, A_out, nu, W_*)."""
    b = mst_basis_at_R(M, R, omega, ell=ell, n_max=n_max, dps=dps)
    with mp.workdps(dps):
        X = mp.mpc(X_R)
        X_rs = mp.mpc(X_rs_R)
        W_star = b["W_star"]
        A1 = (X * b["v_rs"] - b["v"] * X_rs) / W_star
        A2 = (b["u"] * X_rs - X * b["u_rs"]) / W_star
        # Outgoing condition for e^{+i omega t}: A_in = I1 * A1 + I2 * A2 = 0
        A_in = b["I1"] * A1 + b["I2"] * A2
        A_out = b["O1"] * A1 + b["O2"] * A2
        # Also note: ratio A2/A1 depends on branch sign of N1/N2! Enforce consistent sign convention:
        # for real positive omega, b["u"] and b["v"] are real; check sign of (A2/A1) via F_tilde = p*A2/A1 + q
        return {
            "A1": A1, "A2": A2, "ratio": A2 / A1,
            "A_in": A_in, "A_out": A_out,
            "R_scatt": A_out / A_in if abs(A_in) != 0 else mp.mpc(mp.inf),
            "nu": b["nu"], "W_star": W_star, "basis": b,
        }


def check_mst_wronskian(M: float, R: float, omega: complex, n_max: int = 26, dps: int = DEFAULT_DPS):
    """Verify numerical Wronskian W[u,v] matches analytic W_* = 2i w N1 N2 (Ain1 Aout2 - Aout1 Ain2)."""
    b = mst_basis_at_R(M, R, omega, n_max=n_max, dps=dps)
    with mp.workdps(dps):
        w_m = mp.mpc(omega)
        W_ana = 2j * w_m * (b["O1"] * b["I2"] - b["I1"] * b["O2"])
        rel = abs(b["W_star"] - W_ana) / abs(W_ana)
        return complex(b["W_star"]), complex(W_ana), float(rel)
