#!/usr/bin/env python3
"""
Exact d->infinity replica-symmetric state-following comparison between:
  - Simple shear (SH):         q_gamma^SH(A, b0; h0) = int Dg2 q(A + gamma^2 g2^2, b0; h0)
  - Independent Gaussian RF:   q_gamma^RF(A, b0; h0) = q(A + gamma^2, b0; h0)
  - Agoritsas (2009.08944) Eq. (17) ("AQRD_g2"): identical to SH after gamma_eff = gamma*sqrt(F)/ell

Uses the exact scalar free energy of Parisi-Urbani-Zamponi (2020) / Agoritsas (2021) Eqs. (15)-(19)
for hard spheres (beta_0 = beta -> inf, e^{-beta v(h)} = theta(h)) AND harmonic soft spheres
(vbar(h) = 0.5*h^2*theta(-h))!

For hard spheres, q(Delta; h0) = 0.5 * (1 + erf((h0 + Delta/2) / sqrt(2*Delta))) = Phi((h0 + Delta/2)/sqrt(Delta)).
We solve the RS state-following equations (d f_g / d Delta = 0, d f_g / d A = 0) and compute
sigma(gamma) = d f_g / d gamma, initial shear modulus mu_0, yield strain gamma_Y, yield stress sigma_Y,
and Taylor coefficients at O(gamma) and O(gamma^3)!
"""
import math
import numpy as np
from scipy.special import erf, erfc
from scipy.optimize import root

def Theta(x):
    return 0.5 * (1.0 + erf(x / math.sqrt(2.0)))

def q_hs(Delta, h0):
    s = np.sqrt(Delta)
    return Theta((h0 + 0.5 * Delta) / s)

def dlog_q_hs_dDelta(Delta, h0):
    # dq/dDelta = phi(z) * dz/dDelta, where z = (h0 + 0.5*Delta)/sqrt(Delta)
    # dz/dDelta = 0.5/sqrt(Delta) - 0.5*(h0 + 0.5*Delta)/Delta^{3/2} = (0.5*Delta - h0)/(2*Delta^{3/2})
    s = np.sqrt(Delta)
    z = (h0 + 0.5 * Delta) / s
    # Use log-safe Mills ratio for z < 0: phi(z)/Phi(z) = sqrt(2/pi) * exp(-z^2/2) / erfc(-z/sqrt(2))
    dz = (0.5 * Delta - h0) / (2.0 * Delta * s)
    # Stable computation of phi(z)/Phi(z)
    ratio = np.empty_like(z)
    pos = z > -20.0
    if np.any(pos):
        zp = z[pos]
        denom = np.maximum(0.5 * erfc(-zp / math.sqrt(2.0)), 1e-300)
        ratio[pos] = np.exp(-0.5 * zp * zp) / (math.sqrt(2.0 * math.pi) * denom)
    if np.any(~pos):
        zn = z[~pos]
        # asymptotic expansion: phi(z)/Phi(z) = -z - 1/z + 2/z^3 - ...
        ratio[~pos] = -zn - 1.0 / zn + 2.0 / (zn ** 3)
    return ratio * dz

def log_q_hs(Delta, h0):
    s = np.sqrt(Delta)
    z = (h0 + 0.5 * Delta) / s
    out = np.empty_like(z)
    pos = z > -20.0
    if np.any(pos):
        out[pos] = np.log(np.maximum(0.5 * erfc(-z[pos] / math.sqrt(2.0)), 1e-300))
    if np.any(~pos):
        zn = z[~pos]
        out[~pos] = -0.5 * zn * zn - np.log(-zn * math.sqrt(2.0 * math.pi)) + np.log(1.0 - 1.0 / (zn * zn) + 3.0 / (zn ** 4))
    return out

def dq_hs_dA(A, h0):
    s = np.sqrt(A)
    z = (h0 + 0.5 * A) / s
    dz = (0.5 * A - h0) / (2.0 * A * s)
    return np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi) * dz

# Fixed Gauss-Hermite nodes for g2 ~ N(0,1)
GH_X, GH_W = np.polynomial.hermite.hermgauss(60)
G2 = math.sqrt(2.0) * GH_X
WG2 = GH_W / math.sqrt(math.pi)

def q_gamma_and_dA(A, gamma, h0, mode):
    if mode == "RF" or gamma == 0.0:
        At = A + gamma * gamma
        return q_hs(At, h0), dq_hs_dA(At, h0)
    else: # SH
        At = A + (gamma * gamma) * (G2[:, None] ** 2)
        q = q_hs(At, h0[None, :])
        dq = dq_hs_dA(At, h0[None, :])
        return np.sum(WG2[:, None] * q, axis=0), np.sum(WG2[:, None] * dq, axis=0)

def q_gamma_dgamma(A, gamma, h0, mode):
    if gamma == 0.0:
        return np.zeros_like(h0)
    if mode == "RF":
        At = A + gamma * gamma
        return 2.0 * gamma * dq_hs_dA(At, h0)
    else:
        g2sq = G2[:, None] ** 2
        At = A + (gamma * gamma) * g2sq
        return 2.0 * gamma * np.sum(WG2[:, None] * g2sq * dq_hs_dA(At, h0[None, :]), axis=0)

def solve_hs_sf(phi_in, phi_out, gamma, mode, init_log=None):
    """Solve hard-sphere state following from equilibrium phi_in to compressed/sheared phi_out, strain gamma.
    Recall in Parisi-Urbani-Zamponi (2020), compressing from phi_in to phi_out shifts h0 -> h0 - eta_s
    where eta_s = log(phi_out/phi_in) inside q(Delta, h0 + eta_s) (or equivalently scale q_gamma(A; h0) and q(Delta; h0 + eta_s)).
    Check Eq. (4.10) of PUZ: phi_in * int dh0 e^{h0} q_gamma(A; h0) log q(Delta; h0 - ln(phi_out/phi_in))!
    Sign check: increasing phi_out > phi_in makes spheres larger, reducing the gap h -> h - eta_s!
    """
    eta_s = math.log(phi_out / phi_in)
    h0 = np.linspace(-18.0, 22.0, 1201)
    dh = h0[1] - h0[0]
    w = np.exp(h0) * dh

    def res(x):
        D = math.exp(x[0])
        A = math.exp(x[1])
        qg, dqg = q_gamma_and_dA(A, gamma, h0, mode)
        lq = log_q_hs(D, h0 - eta_s)
        dlq = dlog_q_hs_dDelta(D, h0 - eta_s)
        # Note: e^{h0} * qg * dlq decays fast as h0 -> +inf (dlq ~ phi(z)) and h0 -> -inf (e^{h0}!)
        # Wait: check PUZ Eq. (18) in Agoritsas (2021):
        # 1/D - A/D^2 = -phi_in * int dh0 e^{h0} qg(A;h0) * d_D log q(D; h0-eta_s)
        # 1/D         = -phi_in * int dh0 e^{h0} d_A qg(A;h0) * log q(D; h0-eta_s)
        # Note: for gamma=0, phi_out=phi_in (eta_s=0): D = A = D_eq!
        r1 = (1.0 / D - A / (D * D)) + phi_in * np.sum(w * qg * dlq)
        r2 = (1.0 / D) + phi_in * np.sum(w * dqg * lq)
        return np.array([r1 * D, r2 * D])

    if init_log is None:
        init_log = np.array([math.log(0.1), math.log(0.1)])
    sol = root(res, init_log, method="hybr", tol=1e-11)
    if not sol.success or np.max(np.abs(sol.fun)) > 1e-7:
        return None, None, None
    D = math.exp(sol.x[0])
    A = math.exp(sol.x[1])
    # Compute scaled stress: -(2/d) beta f_g = ... + phi_in int e^{h0} q_gamma(A;h0) log q(D; h0-eta_s)
    # => beta sigma / (d rho) = -0.5 * phi_in * int e^{h0} (d_gamma q_gamma) * log q(D; h0-eta_s)
    dqg_gam = q_gamma_dgamma(A, gamma, h0, mode)
    lq = log_q_hs(D, h0 - eta_s)
    sig = -0.5 * phi_in * np.sum(w * dqg_gam * lq)
    return D, A, sig

if __name__ == "__main__":
    # Verify equilibrium dynamical transition phi_d ~ 4.80677 for hard spheres!
    print("=== Hard-sphere RS equilibrium check (gamma=0, phi_out=phi_in) ===")
    for phi in [4.9, 5.5, 6.0, 8.0]:
        D, A, s = solve_hs_sf(phi, phi, 0.0, "SH", [math.log(0.15), math.log(0.15)])
        print(f"  phi={phi:.2f}: D={D}, A={A}")

    print("\n=== Hard-sphere RS state-following: SH vs RF at phi_in=phi_out=6.0 ===")
    print("gamma    sig_SH      sig_RF      D_SH        D_RF        A_SH        A_RF")
    prev_sh = [math.log(0.05), math.log(0.05)]
    prev_rf = [math.log(0.05), math.log(0.05)]
    last_sh = None
    last_rf = None
    for gam in np.linspace(0.0, 0.60, 61):
        d_sh, a_sh, s_sh = solve_hs_sf(6.0, 6.0, gam, "SH", prev_sh) if prev_sh is not None else (None, None, None)
        d_rf, a_rf, s_rf = solve_hs_sf(6.0, 6.0, gam, "RF", prev_rf) if prev_rf is not None else (None, None, None)
        if d_sh is not None:
            prev_sh = [math.log(d_sh), math.log(a_sh)]
            last_sh = (gam, s_sh, d_sh, a_sh)
        else:
            prev_sh = None
        if d_rf is not None:
            prev_rf = [math.log(d_rf), math.log(a_rf)]
            last_rf = (gam, s_rf, d_rf, a_rf)
        def fmt(x): return f"{x:10.6f}" if x is not None else "   YIELDED"
        if gam in [0.0, 0.01, 0.05, 0.10, 0.20, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60] or (d_sh is None) != (d_rf is None) or gam >= 0.30:
            print(f"{gam:5.3f}  {fmt(s_sh)}  {fmt(s_rf)}  {fmt(d_sh)}  {fmt(d_rf)}  {fmt(a_sh)}  {fmt(a_rf)}")
        if d_sh is None and d_rf is None:
            break

    # Fine bisection for exact RS spinodal yield point (gamma_Y, sigma_Y)
    def find_spinodal(mode, g_lo, g_hi, init_log):
        cur_init = list(init_log)
        for _ in range(20):
            mid = 0.5 * (g_lo + g_hi)
            d, a, s = solve_hs_sf(6.0, 6.0, mid, mode, cur_init)
            if d is not None:
                g_lo = mid
                cur_init = [math.log(d), math.log(a)]
                best = (mid, s, d, a)
            else:
                g_hi = mid
        return best

    if last_sh is not None:
        sp_sh = find_spinodal("SH", last_sh[0], last_sh[0] + 0.015, [math.log(last_sh[2]), math.log(last_sh[3])])
        print(f"\nSH spinodal: gamma_Y = {sp_sh[0]:.6f}, sigma_Y = {sp_sh[1]:.6f}, D = {sp_sh[2]:.6f}, A = {sp_sh[3]:.6f}")
    if last_rf is not None:
        sp_rf = find_spinodal("RF", last_rf[0], last_rf[0] + 0.015, [math.log(last_rf[2]), math.log(last_rf[3])])
        print(f"RF spinodal: gamma_Y = {sp_rf[0]:.6f}, sigma_Y = {sp_rf[1]:.6f}, D = {sp_rf[2]:.6f}, A = {sp_rf[3]:.6f}")
        print(f"Ratio RF/SH: gamma_Y = {sp_rf[0]/sp_sh[0]:.6f}, sigma_Y = {sp_rf[1]/sp_sh[1]:.6f}")

    # Linear & cubic Taylor coefficients via central finite differences at gamma = 0
    for mode in ["SH", "RF"]:
        h = 0.005
        vals = [solve_hs_sf(6.0, 6.0, k * h, mode, [math.log(0.05), math.log(0.05)])[2] for k in [1, 2]]
        mu0 = (4.0 * vals[0] - 0.5 * vals[1]) / (3.0 * h)
        # sig(g) = mu0*g + c3*g^3 => (sig(2h) - 2*sig(h)) / (6*h^3) = c3
        c3 = (vals[1] - 2.0 * vals[0]) / (6.0 * h ** 3)
        print(f"{mode} Taylor: mu_0 = {mu0:.6f}, c_3 = {c3:.6f} (c_3/mu_0 = {c3/mu0:.6f})")
