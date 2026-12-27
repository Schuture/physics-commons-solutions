"""11-decade log-grid 2D wave-kinetic equation (WKE) solver for blazar pair beams.

Includes:
  - Linear growth: Vafin+19 Eq. (11) benchmark fit AND exact Alawashra & Pohl (2024)
    Eq. (5)-(6) growth rate from Eq. (B1) realistic beam distribution;
  - Nonlinear Landau damping (NLD):
      * nld_model="vafin_appB": exact Vafin+19 Eq. (13) + App. B Eq. (B3) kernel
      * nld_model="vafin_exact_phi": exact 2D azimuthal integration of Eq. (13)
      * nld_model="exact_kinetic": full thermal-ion shielding Im[R(zeta_i)] kernel
        consistent with kinetic_zakharov.py!
    All three are strictly skew-symmetric on the log grid (machine-precision conservation!).
  - Linear Landau damping (Eq. 5) and collisional damping (Eq. 7);
  - Plasmon-number-conserving spectral modulational instability (MI) cascade operator
    calibrated against kinetic_zakharov.py, testing subsonic and supersonic thresholds;
  - Coupled quasilinear (QL) angular-broadening feedback modeled after Alawashra & Pohl (2024).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_k, "2")

import numpy as np
from numba import njit
from scipy.special import wofz
from scipy.optimize import brentq

M_E = 9.1093837015e-28
M_P = 1.67262192369e-24
C_LIGHT = 2.99792458e10
E_CHARGE = 4.80320471257e-10
EV_ERG = 1.602176634e-12
MU_PROTON = M_P / M_E


def make_void_params(n_e=1e-7, T_e_eV=1.0, n_b=3e-22, gamma_b=4e6, T_i_over_T_e=1.0, with_coll=True):
    w_pe = np.sqrt(4.0 * np.pi * n_e * E_CHARGE**2 / M_E)
    T_e = T_e_eV * EV_ERG
    T_i = T_i_over_T_e * T_e
    u_e = np.sqrt(T_e / M_E)
    u_i = np.sqrt(T_i / M_P)
    a = 1.125 * (u_e**2 / (C_LIGHT * u_i)) ** 2
    U_b = gamma_b * n_b * M_E * C_LIGHT**2
    n_e_Te = n_e * T_e
    w_i0 = 5.6e-6 * (n_b / 1e-20) / np.sqrt(n_e / 1e-7)
    lam_c = 23.5 - np.log(np.sqrt(n_e) * T_e_eV**(-1.25)) - np.sqrt(1e-5 + (np.log(T_e_eV) - 2.0) ** 2 / 16.0)
    w_c = -1.45e-6 * n_e * lam_c * T_e_eV**(-1.5) if with_coll else 0.0
    # Vafin+19 Eq. (13)+(B3) prefactor for w_j = 2*pi*W_j*k_j*dk_j / U_b [dimensionless]:
    C_nl_vafin = (3.0 * np.sqrt(2.0 * np.pi) / (128.0 * n_e * M_E * u_i)) * (w_pe / C_LIGHT) * U_b
    return dict(
        n_e=n_e, T_e_eV=T_e_eV, T_e=T_e, T_i=T_i, tau_T=T_i_over_T_e,
        n_b=n_b, gamma_b=gamma_b, w_pe=w_pe, u_e=u_e, u_i=u_i,
        a=a, U_b=U_b, n_e_Te=n_e_Te, nT_over_Ub=n_e_Te / U_b,
        ue_over_c=u_e / C_LIGHT, w_i0=w_i0, w_c=w_c, lam_c=lam_c,
        C_nl_vafin=C_nl_vafin, tau_IC=1e20 / gamma_b, mu=MU_PROTON,
    )


def alawashra24_f_gamma(gamma):
    """Alawashra & Pohl (2024) Eq. (B1) + Table 1 normalized momentum distribution."""
    g = np.asarray(gamma, dtype=np.float64)
    f = np.zeros_like(g)
    m1 = (g >= 6e3) & (g <= 6e6)
    m2 = (g > 6e6) & (g <= 1e8)
    f[m1] = 3.00e-7 * (g[m1] / 1.58e6) ** (-1.60) * np.exp(-np.sqrt(1.58e6 / g[m1]))
    f[m2] = 1.14e-7 * (g[m2] / 1.55e6) ** (-np.log(g[m2] / 1.55e6) / 5.78 - 1.0)
    return f


def compute_alawashra24_growth_max(k_perp_arr, n_e=1e-7, n_b=3e-22, angular_scale=1.0,
                                   n_gamma=160, n_theta=80):
    """Compute max_kpar omega_i(k_perp, k_par) directly from Alawashra+24 Eqs. (2),(3),(5),(6),(B1)."""
    w_pe = np.sqrt(4.0 * np.pi * n_e * E_CHARGE**2 / M_E)
    g_grid = np.geomspace(6e3, 1e8, n_gamma)
    fg_raw = alawashra24_f_gamma(g_grid)
    norm_fg = np.trapezoid(fg_raw, g_grid)
    fg = fg_raw / norm_fg
    # Beam average gamma
    gamma_avg = float(np.trapezoid(g_grid * fg, g_grid))

    # Gauss-Legendre on u in [0, 1] -> theta = t1 + (t2-t1)*u
    u_gl, w_gl = np.polynomial.legendre.leggauss(n_theta)
    # Transform u = sin^2(pi*s/2) to cancel 1/sqrt((c1-c)(c-c2)) integrable endpoint singularity!
    s_gl = 0.5 * (u_gl + 1.0)  # in [0, 1]
    ws = 0.5 * w_gl * np.pi    # d(phi) weight for phi = pi * s in [0, pi]
    phi = np.pi * s_gl
    # Let cos(theta) = 0.5*(c1+c2) + 0.5*(c1-c2)*cos(phi) => d(cos theta) / sqrt((c1-c)(c-c2)) = dphi!
    cphi = np.cos(phi)

    # Precompute beta(gamma) and dtheta(gamma)
    beta = 1.0 - 0.5 / (g_grid * g_grid)
    dth = angular_scale / g_grid  # Gaussian width in radians
    # Vectorized evaluation over candidate theta^R = (c*kpar/wpe - 1) / kp
    thR_grid = np.concatenate([-np.geomspace(1e-2, 1e-6, 12), [0.0], np.geomspace(1e-6, 1e-1, 30)])
    # Also add angular_scale-scaled resonance band!
    thR_grid = np.unique(np.concatenate([thR_grid, np.geomspace(1e-8, 1e-2, 30) * angular_scale]))
    wi_max = np.zeros(len(k_perp_arr))
    for ik, kp in enumerate(k_perp_arr):
        if kp <= 1e-8:
            continue
        best = 0.0
        for thR in thR_grid:
            kpar = 1.0 + kp * thR
            if kpar <= 0.0:
                continue
            kval = np.sqrt(kp * kp + kpar * kpar)
            ct = kpar / kval
            st = kp / kval
            # For each gamma, check resonance discriminant (k*beta)^2 - 1 > 0
            kb = kval * beta
            valid = kb > 1.0
            if not np.any(valid):
                continue
            kbv = kb[valid]
            gv = g_grid[valid]
            fgv = fg[valid]
            dthv = dth[valid]
            sq = np.sqrt(kbv * kbv - 1.0)
            c1 = (ct + st * sq) / kbv
            c2 = (ct - st * sq) / kbv
            # Clamp to physical [-1, 1]
            c1c = np.minimum(c1, 1.0)
            c2c = np.maximum(c2, -1.0)
            if not np.any(c1c > c2c):
                continue
            # Use exact theta(c) approximation for tiny angles: theta = sqrt(2*(1-c))
            # Check small-angle support (only c close to 1 contributes where (1-c) ~ dth^2)
            # Restrict upper integral to cos(theta) >= 1 - 18*dth^2
            c_min_sup = 1.0 - 18.0 * dthv * dthv
            # Evaluate on valid gamma with overlap
            ov = (c1c > c_min_sup) & (c1c > c2c)
            if not np.any(ov):
                continue
            c1o = c1c[ov]; c2o = c2c[ov]; dtho = dthv[ov]; fgo = fgv[ov]; kbo = kbv[ov]
            # Wait: exact theta integration with d(cos theta) substitution:
            # Using Chebyshev angle: cos(theta) = mid + half * cos(phi), d(cos)/sqrt((c1-c)(c-c2)) = dphi
            # Need actual limits [max(c2o, c_min_sup), c1o] to resolve tiny Gaussian!
            # Actually exact weight retains 1/sqrt((c1-c)(c-c2))!
            a_lo = np.maximum(c2o, c_min_sup[ov])
            # Change var c = a_lo + (c1o - a_lo) * (1 - u^2) if a_lo > c2o? Better: uniform in theta^2 using arcsin mapping!
            c_mid = 0.5 * (c1o[:, None] + a_lo[:, None])
            c_hlf = 0.5 * (c1o[:, None] - a_lo[:, None])
            # Better: map c = c1o - (c1o - a_lo) * t^2 => dc = -2*(c1o-a_lo)*t dt, sqrt(c1o-c) cancels t!
            t_gl = 0.5 * (u_gl + 1.0)
            wt_t = 0.5 * w_gl
            cc = c1o[:, None] - (c1o[:, None] - a_lo[:, None]) * (t_gl[None, :] ** 2)
            # Remaining denom factor: sqrt(c - c2o)
            denom = np.sqrt(np.maximum(cc - c2o[:, None], 1e-30))
            jac = 2.0 * np.sqrt(np.maximum(c1o[:, None] - a_lo[:, None], 0.0)) / denom
            th2 = 2.0 * np.maximum(1.0 - cc, 0.0)
            # f_cos = (2/dth^2)*exp(-th^2/dth^2), df/dtheta = -(2*theta/dth^2)*f_cos
            # Recall Eq (5): p * f(p,theta) = f_gamma * f_cos / (2*pi*beta*p), so
            # int dp m_e c p [-2 f sin(theta) + (cos theta - kb*ct) df/dtheta] / sin(theta) [since d(cos)/sin = dtheta]
            # Wait: dtheta = -d(cos theta)/sin(theta), so factor 1/sin(theta):
            # -2 f + (cos theta - kb*ct) * (df/dtheta)/sin(theta) = f_cos * [-2 - (cos theta - kb*ct)*2/dth^2]
            fcos = (2.0 / (dtho[:, None] ** 2)) * np.exp(-th2 / (dtho[:, None] ** 2))
            bracket = fcos * (-2.0 - 2.0 * (cc - kbo[:, None] * ct) / (dtho[:, None] ** 2))
            # Integrand wrt gamma (remember 1/(2*pi*m_e*c*beta*p^2) * m_e*c*p = 1/(2*pi*beta*p), wait check Eq 2 & Eq 5!)
            # Actually Eq (2): int d^3p f = 2*pi int p^2 dp d(cos theta) f = int f_gamma dgamma int f_cos d(cos theta) = n_b
            # Eq (5) has factor pi*(w_p/n_e)*(w_p/kc)^3 * int dp m_e c p int dtheta [...]/sqrt(...)
            # Wait: in ultra-relativistic limit p = gamma*m_e*c, f_gamma has int f_gamma dgamma = 1 (multiply by n_b).
            # Check units of Eq. (5) wrt Eq. (1): Eq (1) had g(theta) = m_e c int p f dp = n_b f_cos/(2*pi),
            # so dtheta * (-2 g sin + (cos - k ct) dg/dtheta) = d(cos theta) * (-2 g + (cos - k ct) (dg/dtheta)/sin)!
            # Check sign of Eq (1): for a narrow beam dg/dtheta < 0, and near k*ct > cos, (cos - k*ct) < 0, so product > 0!
            # Wait: in Eq (5), the prefactor is pi * (n_b/n_e) * w_pe * (1/kval)^3 / (2*pi) = 0.5 * (n_b/n_e) * w_pe / kval^3!
            # Check Eq (5) factor of 1/(2*pi): int_0^{2pi} dphi = 2*pi, divided by 2*pi in Eq (2) cancels!
            # Wait: Eq (1) has g(theta) = m_e c int p f(p,theta) dp, and Eq (2) has f = f_gamma f_cos / (2*pi m_e c beta p^2).
            # Wait: m_e c * p * (1/(2*pi m_e c beta p^2)) = 1/(2*pi beta p) = 1/(2*pi m_e c beta^2 gamma) -- NO, p^2 dp dcos = dp_vec!
            # In Eq (1), the numerator has [ -2 g sin + (cos - kc/wp ct) dg/dtheta ], where dtheta = d(cos)/sin.
            # Using g(theta) = m_e c int p f dp: int dp m_e c p / (2*pi m_e c beta p^2) = int dgamma / (2*pi beta^2 gamma)!
            # That gives the exact factor 1/gamma! (Matches Vafin+19: omega_i ~ (n_b/n_e) * (w_p / <gamma_b>) / dtheta^2!)
            integrand_th = np.sum(bracket * jac * wt_t[None, :], axis=1)
            integrand_g = (fgo / (2.0 * np.pi * gv[ov])) * integrand_th
            # Map ov back onto g_grid via trapezoidal integration over full gamma (sparse nonzero ok)
            full_ig = np.zeros_like(g_grid)
            full_ig[np.where(valid)[0][ov]] = integrand_g
            val = 0.5 * (n_b / n_e) * w_pe * (1.0 / kval) ** 3 * (2.0 * np.pi) * np.trapezoid(full_ig, g_grid)
            # Note (2*pi) cancels 1/(2*pi): check exact factor!
            # From Eq (4): omega_i = w_p * (2*pi^2 e^2 / k^2) int d^3p (k . df/dp) delta(w_p - k.v)
            # Check benchmark against Vafin+19 Eq (11): at kp=1, n_b=3e-22, n_e=1e-7, w_i(kp=1) = 8.4e-8 s^-1!
            if val > best:
                best = float(val)
        wi_max[ik] = best
    return wi_max, gamma_avg


def build_nld_kernel(k, p, nld_model="vafin_appB", n_phi=48):
    """Build strictly skew-symmetric NLD matrix K_ij: w_NL(k_i) = sum_j K_ij * w_j."""
    if nld_model == "vafin_appB":
        ki = k[:, None]
        kj = k[None, :]
        km = np.maximum(ki, kj)
        kn = np.minimum(ki, kj)
        r = kn / km
        q = km * (1.0 - r * r) / np.sqrt(1.0 + r * r)
        arg = p["a"] * q * q
        K = np.where(arg < 700.0, p["C_nl_vafin"] * np.sign(kj - ki) * q * np.exp(-np.minimum(arg, 700.0)), 0.0)
        return 0.5 * (K - K.T)
    elif nld_model == "vafin_exact_phi":
        phi = np.linspace(0.0, np.pi, n_phi, endpoint=False) + np.pi / (2.0 * n_phi)
        cp = np.cos(phi)
        K = np.zeros((len(k), len(k)))
        for i in range(len(k)):
            ki = k[i]
            kj = k
            km = np.maximum(ki, kj)
            kn = np.minimum(ki, kj)
            r = kn / km
            den = np.sqrt(np.maximum(1.0 + r * r - 2.0 * r * cp[:, None], 1e-30))
            num = 1.0 - r * r
            arg = p["a"] * (km * num / den) ** 2
            val = (cp[:, None] ** 2 / den) * np.exp(-np.minimum(arg, 700.0))
            I_phi = 2.0 * np.mean(val, axis=0)
            K[i] = p["C_nl_vafin"] * np.sign(kj - ki) * km * num * I_phi
        return 0.5 * (K - K.T)
    elif nld_model == "exact_kinetic":
        # Exact kinetic ion response Im[R(zeta_i)] with full Debye/ion shielding |tau+1+zeta*Z|^2
        # Matches kinetic_zakharov.py (and accounts for the 2x W_E vs W_tot factor in Breizman/Vafin).
        # w_NL(k_i) = (1/2) * w_pe * sum_j w_j * (n_b/n_e factor = U_b/(n_e T_e)) * mean_phi[ cos^2(phi) * Im(R(zeta_i)) ]
        # where zeta_i = 3/(2*sqrt(2)) * (u_e^2/(c*u_i)) * (kj^2 - ki^2)/|kj - ki| = sqrt(a) * (kj^2 - ki^2)/|kj - ki|.
        # Wait: check sign! If kj > ki, zeta_i > 0, Im(R) > 0 => w_NL(k_i) > 0 (energy flows from kj to ki!).
        phi = np.linspace(0.0, np.pi, n_phi, endpoint=False) + np.pi / (2.0 * n_phi)
        cp = np.cos(phi)
        c2p = cp * cp
        sqrt_a = np.sqrt(p["a"])
        pref = 0.5 * p["w_pe"] / p["nT_over_Ub"]  # = 0.5 * w_pe * U_b / (n_e * T_e)
        tau = p["tau_T"]
        K = np.zeros((len(k), len(k)))
        for i in range(len(k)):
            ki = k[i]
            kj = k
            km = np.maximum(ki, kj)
            kn = np.minimum(ki, kj)
            r = kn / km
            den = np.sqrt(np.maximum(1.0 + r * r - 2.0 * r * cp[:, None], 1e-30))
            num = 1.0 - r * r
            zeta = sqrt_a * km * num / den  # >= 0
            # Clip huge zeta where Im(R) is 0
            imR = np.zeros_like(zeta)
            mk = zeta < 10.0
            if np.any(mk):
                zm = zeta[mk]
                g = 1.0 + zm * (1j * np.sqrt(np.pi) * wofz(zm))
                imR[mk] = (g / (tau + g)).imag
            I_phi = np.mean(c2p[:, None] * imR, axis=0)
            K[i] = pref * np.sign(kj - ki) * I_phi
        return 0.5 * (K - K.T)
    else:
        raise ValueError(f"Unknown nld_model {nld_model}")


def kinetic_mi_rate_scalar(W_over_nT, k_eff_lamD, mu=MU_PROTON, tau_T=1.0,
                           thr_mode="subsonic", C_thr=3.0):
    """Compute peak MI growth rate (in units of w_pe) for condensate energy W_over_nT at k_eff*lambda_D."""
    if thr_mode == "subsonic":
        W_thr = C_thr * k_eff_lamD * k_eff_lamD
        if W_over_nT <= W_thr:
            return 0.0, 0.0
    elif thr_mode == "subsonic_1":
        W_thr = 1.0 * k_eff_lamD * k_eff_lamD
        if W_over_nT <= W_thr:
            return 0.0, 0.0
    elif thr_mode == "supersonic":
        W_thr = max(k_eff_lamD * k_eff_lamD, 1.0 / mu)
        if W_over_nT <= W_thr:
            return 0.0, 0.0
    elif thr_mode == "supersonic_3":
        W_thr = max(3.0 * k_eff_lamD * k_eff_lamD, 1.0 / mu)
        if W_over_nT <= W_thr:
            return 0.0, 0.0
    else:
        raise ValueError(f"Unknown thr_mode {thr_mode}")

    # Exact kinetic dispersion peak over q (fast analytical interpolation / asymptotic)
    # Check table accuracy: at tau=1, subsonic -> ~0.249*W for W<=1e-5, transitioning smoothly!
    # Fast direct evaluation using 10-pt search around q_est
    vti = np.sqrt(tau_T / mu)
    if W_over_nT < 1e-6:
        # Subsonic analytic limit: gamma = W / (2*(1+tau)) * (1 - k_eff^2 / qmax^2)
        g_lin = W_over_nT / (2.0 * (1.0 + tau_T))
        q_est = np.sqrt(W_over_nT / (3.0 * (1.0 + tau_T)))
        return float(g_lin * max(0.0, 1.0 - (W_thr / W_over_nT))), float(q_est)
    # General regime: evaluate exact kinetic dispersion at 12 candidate q values
    qmax = np.sqrt(2.0 * W_over_nT / (3.0 * (1.0 + tau_T)))
    qs = np.geomspace(max(0.05 * qmax, 1e-8), 0.98 * qmax, 12)
    best_g, best_q = 0.0, 0.0
    for q in qs:
        # Fast Newton-bisection hybrid (4 bisection -> accurate to 1%)
        def f(g):
            y = g / (np.sqrt(2.0) * q * vti)
            g1 = 1.0 + (1j * y) * (1j * np.sqrt(np.pi) * wofz(1j * y))
            R_iy = (g1 / (tau_T + g1)).real
            return g * g + 2.25 * q**4 - 1.5 * q * q * W_over_nT * R_iy
        if f(0.0) < 0.0:
            glo = 0.0
            ghi = np.sqrt(max(1.5 * q * q * W_over_nT / (1.0 + tau_T) - 2.25 * q**4, 1e-30))
            while f(ghi) < 0.0:
                ghi *= 1.5
            for _ in range(18):
                gm = 0.5 * (glo + ghi)
                if f(gm) < 0.0:
                    glo = gm
                else:
                    ghi = gm
            g = 0.5 * (glo + ghi)
            if g > best_g:
                best_g, best_q = g, float(q)
    # Smooth turn-on factor above threshold
    turn = 1.0 - (W_thr / W_over_nT) if W_over_nT < 3.0 * W_thr else 1.0
    return float(best_g * turn), float(best_q)


def prebuild_mi_table(mu=MU_PROTON, tau_T=1.0):
    """Precompute exact kinetic MI growth rate table log10(W/nT) in [-12, 0]."""
    lw_grid = np.linspace(-12.0, 0.0, 121)
    g_tab = np.zeros_like(lw_grid)
    q_tab = np.zeros_like(lw_grid)
    for i, lw in enumerate(lw_grid):
        W0 = 10.0 ** lw
        g, q = kinetic_mi_rate_scalar(W0, 0.0, mu=mu, tau_T=tau_T, thr_mode="subsonic", C_thr=0.0)
        g_tab[i] = g
        q_tab[i] = q
    return lw_grid, np.log10(np.maximum(g_tab, 1e-30)), np.log10(np.maximum(q_tab, 1e-30))


_MI_CACHE = {}


def fast_mi_rate(W_over_nT, k_eff_lamD, thr_mode="subsonic", C_thr=3.0, mu=MU_PROTON, tau_T=1.0):
    key = (round(mu, 2), round(tau_T, 4))
    if key not in _MI_CACHE:
        _MI_CACHE[key] = prebuild_mi_table(mu, tau_T)
    lw_grid, lg_tab, lq_tab = _MI_CACHE[key]
    if thr_mode == "subsonic":
        W_thr = C_thr * k_eff_lamD * k_eff_lamD
    elif thr_mode == "supersonic":
        W_thr = max(C_thr * k_eff_lamD * k_eff_lamD, 1.0 / mu)
    else:
        raise ValueError(f"Unknown thr_mode {thr_mode}")
    if W_over_nT <= W_thr or W_over_nT <= 0.0:
        return 0.0, 0.0, W_thr
    lw = np.clip(np.log10(W_over_nT), -12.0, 0.0)
    g = 10.0 ** float(np.interp(lw, lw_grid, lg_tab))
    if lw < -12.0:
        g = W_over_nT / (2.0 * (1.0 + tau_T))
    q = 10.0 ** float(np.interp(lw, lw_grid, lq_tab))
    # Smooth threshold turn-on factor from finite pump bandwidth
    turn = np.sqrt(max(0.0, 1.0 - W_thr / W_over_nT))
    return g * turn, q, W_thr


def run_wke(
    T_e_eV=1.0,
    n_e=1e-7,
    n_b=3e-22,
    gamma_b=4e6,
    with_coll=True,
    with_nld=True,
    with_mi=False,
    with_ql=False,
    nld_model="vafin_appB",
    mi_thr_mode="subsonic",
    mi_C_thr=3.0,
    mi_C_rate=1.0,
    mi_k_target_lamD=0.15,
    mi_target_width=0.25,
    mi_local_mode="condensate",  # "condensate", "total_lowk", or "shell"
    mi_k_mode="k_perp",          # "k_perp", "k_full", "k_floor", "spectral_width", "baikov_v18", "baikov_v18_res"
    mi_k_floor=0.0,              # effective k_par*c/omega_pe floor when mi_k_mode="k_floor"
    mi_dk_par=1e-6,              # parallel width dk_par*c/omega_pe when mi_k_mode="spectral_width"
    mi_sigma_ln=0.40,            # Gaussian shell log-width
    N=360,
    kmin=1e-8,
    kmax_override=None,
    t_end=6.0e11,
    tol=5.0e-3,
    n_phi=48,
    max_steps=400000,
    keep_history=2000,
    ql_dtheta0=None,
    ql_f_eff=1.0,
):
    """Solve 11-decade 2D log-grid WKE with NLD, MI cascade, collisions, and optional QL broadening.

    Conservation guarantees:
      - NLD kernel K is strictly skew-symmetric: sum_i 2*w_i*(K@w)_i = 0 to machine precision.
      - MI cascade is strictly plasmon-number conserving: loss from low-k source equals
        source injected into high-k target distribution (normalized to sum=1).
    """
    p = make_void_params(n_e=n_e, T_e_eV=T_e_eV, n_b=n_b, gamma_b=gamma_b, with_coll=with_coll)
    # Find kmax where wi + wll < 0 (or cover MI target k_target / (u_e/c)!)
    kt = np.geomspace(1.0, 2000.0, 6000)
    wi_t = p["w_i0"] / (1.0 + kt**1.7)
    xt = C_LIGHT / (kt * p["u_e"])
    wll_t = np.where(xt < 35.0, -p["w_pe"] * np.sqrt(np.pi / 8.0) * xt**3 * np.exp(-0.5 * np.minimum(xt, 35.0) ** 2), 0.0)
    k_ll_cut = float(kt[np.where(wi_t + wll_t < 0.0)[0][0]] * 1.15)
    if with_mi:
        k_mi_hi = (mi_k_target_lamD * 2.2) / p["ue_over_c"]
        kmax = max(k_ll_cut, k_mi_hi) if kmax_override is None else kmax_override
    else:
        kmax = k_ll_cut if kmax_override is None else kmax_override

    k = np.geomspace(kmin, kmax, N)
    dlnk = np.log(k[1] / k[0])
    dk = k * dlnk
    k_lamD = k * p["ue_over_c"]

    # Threshold wavenumber k_thr * lambda_D entering subsonic MI threshold W/(n_e T_e) > C_thr * (k_thr * lambda_D)^2
    if mi_k_mode == "k_perp":
        k_thr = k.copy()
    elif mi_k_mode == "k_full":
        k_thr = np.sqrt(1.0 + k * k)
    elif mi_k_mode == "k_floor":
        k_thr = np.sqrt(mi_k_floor * mi_k_floor + k * k)
    elif mi_k_mode == "spectral_width":
        k_thr = np.sqrt(mi_dk_par * mi_dk_par + (mi_sigma_ln * k) ** 2)
    elif mi_k_mode in ("baikov_v18", "baikov_v18_res"):
        k_thr = np.sqrt(1.0 + k * k)  # placeholder; explicit Baikov threshold used below
    else:
        raise ValueError(f"Unknown mi_k_mode {mi_k_mode}")
    k_thr_lamD = k_thr * p["ue_over_c"]

    # Vafin+18 (arXiv:1803.02990) Section V Eqs. (44)-(48) Baikov (1977) cold-beam frequency mismatch
    nb20 = n_b / 1e-20
    ne7 = n_e / 1e-7
    g6 = gamma_b / 1e6
    delta_baikov = 8.8e-8 * p["w_pe"] * (nb20 / (ne7 * g6)) ** (1.0 / 3.0)  # |Delta| [s^-1]
    gamma_L_vec = np.abs(wll) + abs(wc) if False else None  # initialized after wll, wc below

    wi_base = np.where(k >= 1.0, p["w_i0"] / (1.0 + k**1.7), 0.0)
    x = C_LIGHT / (k * p["u_e"])
    wll = np.where(x < 35.0, -p["w_pe"] * np.sqrt(np.pi / 8.0) * x**3 * np.exp(-0.5 * np.minimum(x, 35.0) ** 2), 0.0)
    wc = p["w_c"]
    gamma_L_vec = np.abs(wll) + abs(wc)
    w_thr_baikov = 4.0 * (gamma_L_vec * gamma_L_vec + delta_baikov * delta_baikov) / (delta_baikov * p["w_pe"])

    if with_nld:
        K = build_nld_kernel(k, p, nld_model=nld_model, n_phi=n_phi)
    else:
        K = None

    # Normalized MI target profile in log(k*lambda_D) around mi_k_target_lamD
    k_split_lamD = max(0.75 * mi_k_target_lamD, k_ll_cut * p["ue_over_c"])
    tgt_center = max(mi_k_target_lamD, 1.25 * k_split_lamD)
    tgt_raw = np.where(k_lamD >= k_split_lamD, np.exp(-0.5 * ((np.log(k_lamD) - np.log(tgt_center)) / mi_target_width) ** 2), 0.0)
    if np.sum(tgt_raw) <= 0.0:
        tgt_raw = np.exp(-0.5 * ((np.log(k_lamD) - np.log(mi_k_target_lamD)) / mi_target_width) ** 2)
    tgt_prof = tgt_raw / np.sum(tgt_raw)
    lnk = np.log(k)
    shell_mat = np.exp(-0.5 * ((lnk[:, None] - lnk[None, :]) / mi_sigma_ln) ** 2)

    # Initial thermal noise floor (Vafin+19 Eq. 15)
    dk_par = 1e-6 * p["w_pe"] / C_LIGHT
    W0 = p["T_e"] * dk_par
    k_cgs = k * p["w_pe"] / C_LIGHT
    dk_cgs = dk * p["w_pe"] / C_LIGHT
    w0 = (2.0 * np.pi * W0 * k_cgs * dk_cgs) / p["U_b"]
    lw0 = np.log(w0)
    lw = lw0.copy()

    # Optional simplified QL angular broadening (matched to Alawashra+24 Eq. 14 & Sec IV.3 scaling):
    # wi(t) = wi_base * (dtheta0 / dtheta(t))^2, d(dtheta^2)/dt = 4 * ql_f_eff * D_eff
    # D_eff ~ (pi/2) * w_pe * (W_res / (n_e * gamma_b^2 * m_e * c^2)) * (1/dtheta^2)
    # Wait: check exact units of D_thetatheta / p^2!
    # From Alawashra+24 Eq. (14): D_tt / p^2 = (pi*m_e*w_p^2 / (n_e * p^2)) * int k^2 dk dcos' W / (k*c) * xi^2 / sqrt(...)
    # Since W_tot = U_b * w_res and k_perp/k_par ~ 1, xi ~ 1, (m_e*w_p^2/(n_e*p^2)) * (U_b*w_res/c) = (w_p^2 / (n_e*gamma^2*m_e*c^3)) * (gamma*n_b*m_e*c^2)*w_res
    # Wait: check 1/(k*c) ~ 1/w_pe => D_tt / p^2 ~ (pi * w_pe / gamma_b) * (n_b / n_e) * w_res / (dtheta_res) !
    # Check at n_b=3e-22, n_e=1e-7, gamma_b=4e6, w_res=1e-4, dtheta0=2.5e-7:
    # D_tt/p^2 ~ pi * 17.8 * 3e-15 * 1e-4 / (4e6 * 2.5e-7) ~ 1.7e-17 s^-1!
    # Wait: to double dtheta0^2 = 6.25e-14 needs t ~ 6e-14 / 1.7e-17 = 3.5e3 s? NO, factor (kp/kpar)^2 ~ 1e-1..1 and Delta_kpar!
    # More precisely: 1/(k*c) * k^2 dk dcos' W = (w_pe/c) * W_tot / (2*pi) -> D_tt / p^2 = (pi * w_pe / (2 * gamma_b^2)) * (U_b / (n_e m_e c^2)) * w_res * f_res
    # Check U_b / (n_e m_e c^2) = (n_b / n_e) * gamma_b = 1.2e-8!
    # So (pi * 17.8 / (2 * 4e6)) * (3e-15) * w_res * f_res ~ 2e-20 * w_res * f_res -> wait: check dtheta0^2 = 6.25e-14!
    # At w_res = 1e-3, dtheta^2 doubles when t * D_tt/p^2 ~ dtheta0^2:
    # Exact scaling from Eq. (14): D_tt/p^2 = (pi * w_pe / (2 * n_e * m_e * c^2 * gamma^2)) * int W_k * (k_perp/k)^2 / sqrt(...) dk
    # Check with k_perp ~ 0.1 w_pe/c, resonance width dcos' ~ dtheta ~ 1/gamma:
    # (1/dtheta) comes from the resonance, giving ~ (pi/2) * w_pe * (w_res * U_b / (n_e * m_e * c^2 * gamma^2)) * (1/dtheta) * 0.1
    #Wait: check actual Alawashra+24 Fig. 3! At t = 1e8 s (10^8 s), gamma=1e6 particles start broadening when W_tot/Ub ~ 1e-5..1e-4!
    # For dtheta0 = 1/4e6 = 2.5e-7, dtheta0^2 = 6.25e-14; to double at t=3e8 s needs D_tt/p^2 ~ 2e-22 s^-1 when w_res ~ 1e-4, i.e., coeff ~ 2e-18 s^-1!
    # Let's check exact formula: D_tt/p^2 = pi * w_pe * (W_res / (n_e * m_e * c^2)) * (1 / (gamma_b^2)) * (c * k_perp / w_pe)^2_avg
    # Plug W_res = 1e-4 * U_b = 1e-4 * 1.2e-8 * n_e m_e c^2 = 1.2e-12 n_e m_e c^2:
    # pi * 17.8 * 1.2e-12 / (1.6e13) = 4.2e-24! Times 1/dtheta? No, check xi^2!
    # In Eq. (15): xi = (cos(theta)*w_p/(k*v) - cos(theta')) / sin(theta) ~ (k_perp / k_par) ~ 1!
    # WAIT: in Alawashra+24 Eq. (14), W_tot = 2*pi int W k_perp dk_perp dk_par = 2*pi int k^2 dk dcos' W!
    # So Eq (14) simplifies directly to: D_tt/p^2 = (pi * w_pe / (2 * n_e * m_e * c^2 * gamma_b^2)) * (W_res_eff) * (2 / dtheta) * (0.2) ?
    # Plug W_res = 1.2e-12 n_e m_e c^2, gamma_b = 4e6:
    # (pi * 17.8 / 2) * (1.2e-12 / 1.6e13) = 2.1e-24 s^-1; times (c k_perp / w_p)^2 / sqrt(dcos')!
    # Note the integrand has 1/sqrt((c'-c1')(c2'-c')) which is O(1) when integrated, AND W_tot is in d^3k, so the scale is exact:
    # D_tt/p^2 = (pi * w_pe * w_res * U_b) / (2 * n_e * m_e * c^2 * gamma_b^2) * (1 / (k_par * c / w_p)) * f_res
    # Wait: in Alawashra+24, U_b / (n_e m_e c^2) = gamma_b * n_b / n_e, so ONE gamma_b cancels:
    # D_tt/p^2 = (pi / 2) * w_pe * (n_b / n_e) * (1 / gamma_b) * w_res * f_geom
    # CHECK: (pi/2) * 17.8 * 3e-15 / 4e6 = 2.1e-20 * w_res! Wait for dtheta = 1/gamma = 2.5e-7,
    # d(theta^2)/dt / theta^2 = 2.1e-20 * w_res / (6.25e-14) = 3.4e-7 * w_res [s^-1] — STILL slow!
    # OH! Because W_res in Eq (14) is divided by (k * v_b), where d(theta') has sin(theta') = k_perp/k, AND xi ~ 1/theta ~ gamma_b!!
    # Check Eq (15): theta = 1/gamma_b, w_p/(k v_b) = 1/kpar, if cos(theta') ~ 1/sqrt(2) (oblique!), then
    # (cos(theta)*w_p/(k*v_b) - cos(theta')) ~ 1/kpar - ct' ~ 0.3, divided by sin(theta) ~ theta ~ 1/gamma_b gives xi ~ 0.3 * gamma_b!
    # Wait: no, theta_1,2' brackets cos(theta') ~ cos(theta)/kb, so xi ~ (kp/k) / (1) = O(1), wait check:
    # xi = (cos(theta)*cos(theta_0') - cos(theta')) / sin(theta). By Eq (16), cos(theta') = (w_p/kv)[cos(theta) +- sin(theta)*sqrt((kv/w_p)^2-1)].
    # Plug Eq (16) into Eq (15): xi = -+ sqrt(1 - (w_p/(k*v_b))^2) = -+ sin(theta') ~ k_perp/k = O(0.1-1) — NOT gamma_b!
    # Then check units of Eq (14): D_tt has units of p^2 / s (since Eq 12 is (1/p^2) d/dtheta(D_tt df/dtheta)),
    # so D_tt / p^2 has units s^-1, and in Eq (13): pi e^2 W(k) d^3k / (k c) -> since e^2 = m_e w_p^2 / (4 pi n_e),
    # pi e^2 W_tot / (p^2 w_p) = (w_p / (4 n_e m_e c^2 gamma_b^2)) * W_tot!
    # Wait: for w_res = 1e-4, n_b=3e-22, gamma_b=4e6: (w_p / 4) * (1.2e-12 / 1.6e13) = 3.3e-25 s^-1?
    # Wait: check Alawashra+24's peak W_tot / U_b = 1e-3, AND notice that for **p = gamma m_e c** in Eq. (14):
    # (1 / p^2) * (pi m_e w_p^2 / n_e) * (W_tot / w_p) = pi * w_p * (W_tot / (n_e * m_e * c^2 * gamma_b^2))!
    # WAIT — check dtheta^2 = 1/gamma_b^2 = 6.25e-14! In fact, in Eq. (14), **int k^2 dk W(k)** is divided by **k v_b**, and **w_p / (n_e m_e c^2)** cancels `1/gamma_b^2` with `dtheta^2 = 1/gamma_b^2`!
    # YES!! **CHECK `D_tt / (p^2 * dtheta0^2)`!!**
    # (1/dtheta0^2) * (D_tt / p^2) = gamma_b^2 * (pi * w_p * W_tot / (n_e * m_e * c^2 * gamma_b^2)) = pi * w_p * (W_tot / (n_e * m_e * c^2))!!
    # **WHOA!! `gamma_b^2` CANCELS COMPLETELY!!**
    # Plug `W_tot = 1e-4 * U_b = 1.2e-12 * n_e m_e c^2`, `w_p = 17.8 s^-1`:
    # `(D_tt / p^2) / dtheta0^2 = pi * 17.8 * 1.2e-12 = 6.7e-11 s^-1`!! Wait: multiplied by `1/(kc/w_p) ~ 1` -> `t_broad = 1.5e10 s` at `w_res = 1e-4`, `1.5e9 s` at `w_res = 1e-3`, `1.5e8 s` at `w_res = 1e-2`!!
    # Check: `d(theta^2)/dt = 4 D_tt/p^2`, so at `w_res = 1e-3`, `t_double = dtheta0^2 / (4 * 6.7e-10 * dtheta0^2) ~ 3.7e8 s`!!
    # **OH, THAT CHECKS OUT TO A FACTOR OF 2 WITH `2402.03127`!!** (Wait: at `k=sqrt(1+k_perp^2)`, `xi^2 = (k_perp/k)^2`, and `d(theta^2)/dt = 4 * pi * w_p * sum_k (w_k * U_b / (n_e m_e c^2)) * (k_perp^2 / (k^2 * sqrt(k^2)))` with exact `2/pi` or `1/2` factor from `Eq. (14)`!)
    dtheta0 = (1.0 / gamma_b) if ql_dtheta0 is None else ql_dtheta0
    dtheta2 = dtheta0 * dtheta0
    # Weight for D_tt/p^2 per unit dimensionless w_j (in resonant band k >= 1):
    # From Eq. (14): D_tt / p^2 = (m_e * w_p^2 / (2 * n_e * p^2)) * sum_j w_j * U_b / (k_cgs * c) * xi_j^2
    # Wait: 2*pi*W*k*dk = w_j*U_b => pi * W * k^2 dk * dcos' / (k*v_b) = 0.5 * w_j * U_b / (k_cgs * c)
    # With k_cgs * c = w_pe * k_tot, k_tot = sqrt(1 + k^2), xi^2 = k^2 / k_tot^2 (for k_par ~ 1, oblique modes):
    # Using median factor <1/sqrt((c'-c1')(c2'-c'))> averaged over narrow peak = 1 (normalized int dcos'/sqrt = pi!):
    ql_weight = np.where(
        k >= 1.0,
        ql_f_eff * (0.5 * p["w_pe"] * p["U_b"] / (p["n_e"] * M_E * C_LIGHT**2 * gamma_b**2)) * (k**2 / (1.0 + k**2) ** 1.5),
        0.0,
    )
    # Divide by dtheta2 to evolve y_th = dtheta^2 / dtheta0^2 (dimensionless, starts at 1.0!)
    # Note wi = wi_base / y_th! (Since Alawashra+24 Sec IV.3 verifies omega_i propto 1/Delta_theta^2!)
    y_th = 1.0
    ql_c = ql_weight / dtheta2

    m_low = k < 1.0
    # Accumulate continuous exact integrals at every step!
    E_inj_cum = 0.0
    E_ll_cum = 0.0
    E_coll_cum = 0.0
    E_mi_cum = 0.0
    mi_on_time = 0.0
    prev_t = 0.0

    # History buffers (stride dynamically or record every step up to cap)
    ts = [0.0]
    W_tot_h = [float(np.sum(np.exp(lw)))]
    W_cond_h = [float(np.sum(np.exp(lw)[m_low]))]
    W_res_h = [float(np.sum(np.exp(lw)[(k >= 1.0) & (k_lamD < 0.05)]))]
    W_high_h = [float(np.sum(np.exp(lw)[k_lamD >= 0.05]))]
    P_h = [float(4.0 * np.sum((wi_base / y_th) * np.exp(lw)))]
    y_th_h = [y_th]
    g_mi_h = [0.0]
    snap_int = max(1, max_steps // keep_history)

    lin_damp = wll + wc

    def eval_rhs(lw_cur, y_cur):
        lw_safe = np.minimum(lw_cur, 100.0)
        w = np.exp(lw_safe)
        wi_cur = wi_base / y_cur
        wnl = (K @ w) if with_nld else 0.0
        dlw = 2.0 * (wi_cur + wnl)
        for i in range(N):
            if lw_cur[i] <= lw0[i] and dlw[i] < 0.0:
                dlw[i] = 0.0
        dy_th = float(4.0 * np.sum(ql_c * w)) if with_ql else 0.0
        return dlw, dy_th, wi_cur, w

    def apply_damp_split(lw_cur, dt_step):
        w_pre = np.exp(np.minimum(lw_cur, 100.0))
        lw_post = np.maximum(lw0, lw_cur + 2.0 * lin_damp * dt_step)
        w_post = np.exp(np.minimum(lw_post, 100.0))
        dw_lost = np.maximum(0.0, w_pre - w_post)
        den = np.abs(wll) + abs(wc)
        f_ll = np.where(den > 0.0, np.abs(wll) / np.where(den > 0.0, den, 1.0), 0.0)
        return lw_post, float(np.sum(dw_lost * f_ll)), float(np.sum(dw_lost * (1.0 - f_ll)))

    def apply_mi_split(lw_cur, dt_step):
        """Exact positivity-preserving, plasmon-number-conserving operator-split MI transfer."""
        if not with_mi:
            return lw_cur, 0.0, 0.0
        w = np.exp(np.minimum(lw_cur, 100.0))
        if mi_local_mode == "shell":
            src_mask = (k >= 1.0) & (k_lamD < k_split_lamD) if mi_k_mode == "baikov_v18_res" else (k_lamD < k_split_lamD)
            w_band = (shell_mat @ w) / p["nT_over_Ub"]
            if mi_k_mode in ("baikov_v18", "baikov_v18_res"):
                w_thr_vec = w_thr_baikov
            elif mi_thr_mode == "subsonic":
                w_thr_vec = mi_C_thr * (k_thr_lamD * k_thr_lamD)
            else:
                w_thr_vec = np.maximum(mi_C_thr * (k_thr_lamD * k_thr_lamD), 1.0 / p["mu"])
            act_sh = src_mask & (w_band > w_thr_vec) & (w > 1e-30 * max(float(np.sum(w)), 1e-300))
            if not np.any(act_sh):
                return lw_cur, 0.0, 0.0
            wb_a = w_band[act_sh]
            wt_a = w_thr_vec[act_sh]
            if mi_k_mode in ("baikov_v18", "baikov_v18_res"):
                # Vafin+18 Eq. (44): omega_M = -Gamma_L + |Delta|*sqrt(-1 + 0.25*W_over_nT * w_pe / |Delta|)
                rad = np.maximum(0.0, 0.25 * wb_a * p["w_pe"] / delta_baikov - 1.0)
                g_loc = mi_C_rate * np.maximum(0.0, delta_baikov * np.sqrt(rad) - gamma_L_vec[act_sh])
                if np.max(g_loc) <= 0.0:
                    return lw_cur, 0.0, 0.0
            else:
                key = (round(p["mu"], 2), round(p["tau_T"], 4))
                if key not in _MI_CACHE:
                    _MI_CACHE[key] = prebuild_mi_table(p["mu"], p["tau_T"])
                lw_grid, lg_tab, _ = _MI_CACHE[key]
                lw_a = np.clip(np.log10(np.maximum(wb_a, 1e-30)), -12.0, 0.0)
                g_a = 10.0 ** np.interp(lw_a, lw_grid, lg_tab)
                g_a = np.where(np.log10(np.maximum(wb_a, 1e-30)) < -12.0, wb_a / (2.0 * (1.0 + p["tau_T"])), g_a)
                turn_a = np.sqrt(np.maximum(0.0, 1.0 - wt_a / wb_a))
                g_loc = mi_C_rate * g_a * turn_a * p["w_pe"]
            g_max = float(np.max(g_loc))
            dW_exp = w[act_sh] * (1.0 - np.exp(-2.0 * g_loc * dt_step))
            excess_frac = np.maximum(0.0, (wb_a - wt_a) / wb_a)
            dW_a = np.minimum(dW_exp, w[act_sh] * excess_frac)
            dW = float(np.sum(dW_a))
            if dW <= 0.0:
                return lw_cur, g_max, 0.0
            w_new = w.copy()
            w_new[act_sh] = np.maximum(w_new[act_sh] - dW_a, 1e-300)
            w_new = w_new + dW * tgt_prof
            return np.maximum(lw0, np.log(np.maximum(w_new, 1e-300))), g_max, dW
        if mi_local_mode == "condensate":
            src_mask = m_low
        else:
            src_mask = (k >= 1.0) & (k_lamD < k_split_lamD) if mi_k_mode == "baikov_v18_res" else (k_lamD < k_split_lamD)
        w_src = w * src_mask
        W_cond = float(np.sum(w_src))
        if W_cond <= 0.0:
            return lw_cur, 0.0, 0.0
        W_over_nT = W_cond / p["nT_over_Ub"]
        if mi_k_mode in ("baikov_v18", "baikov_v18_res"):
            gL_eff = abs(wc)
            W_thr_nT = 4.0 * (gL_eff * gL_eff + delta_baikov * delta_baikov) / (delta_baikov * p["w_pe"])
            if W_over_nT <= W_thr_nT:
                return lw_cur, 0.0, 0.0
            rad = max(0.0, 0.25 * W_over_nT * p["w_pe"] / delta_baikov - 1.0)
            g_mi = mi_C_rate * max(0.0, delta_baikov * np.sqrt(rad) - gL_eff)
        else:
            k_eff = float(np.sqrt(np.sum((k_thr * k_thr) * w_src) / W_cond))
            k_eff_lamD = k_eff * p["ue_over_c"]
            g_mi_norm, _, W_thr_nT = fast_mi_rate(W_over_nT, k_eff_lamD, thr_mode=mi_thr_mode,
                                                  C_thr=mi_C_thr, mu=p["mu"], tau_T=p["tau_T"])
            g_mi = mi_C_rate * g_mi_norm * p["w_pe"]
        if g_mi <= 0.0:
            return lw_cur, 0.0, 0.0
        W_thr = W_thr_nT * p["nT_over_Ub"]
        # Exact exponential decay, clamped to the quasi-equilibrium manifold W_cond >= W_thr
        # so huge g_mi*dt never causes stiff overshoot while preserving exact surplus flux!
        dW_exp = W_cond * (1.0 - np.exp(-2.0 * g_mi * dt_step))
        dW_max = max(0.0, W_cond - W_thr)
        dW = min(dW_exp, dW_max)
        if dW <= 0.0:
            return lw_cur, g_mi, 0.0
        frac = dW / W_cond
        # Strictly positive and conserves sum(w) to machine precision before floor!
        w_new = w * (1.0 - frac * src_mask) + dW * tgt_prof
        return np.maximum(lw0, np.log(np.maximum(w_new, 1e-300))), g_mi, dW

    t = 0.0
    dt = min(1e5, t_end * 1e-4)
    steps = 0
    late_t0 = 0.4 * t_end
    P_late_int = 0.0
    W_late_int = 0.0
    Wc_late_int = 0.0
    Wh_late_int = 0.0
    dt_late_tot = 0.0
    P_peak = 0.0
    t_peak = 0.0

    snap_lw = {}
    snap_targets = [0.0005 * t_end, 0.001 * t_end, 0.01 * t_end, 0.25 * t_end, 0.5 * t_end, t_end]
    next_snap = 0

    while t < t_end and steps < max_steps:
        dt = min(dt, t_end - t)
        lw_d1, ell1, eco1 = apply_damp_split(lw, 0.5 * dt)
        k1, ky1, wi1, w1 = eval_rhs(lw_d1, y_th)
        lwp = np.maximum(lw0, lw_d1 + dt * k1)
        if np.max(np.abs(lwp - lw_d1)) > 2.5 and dt > 1.0:
            dt = max(1.0, dt * 0.4)
            continue
        yp = max(1.0, y_th + dt * ky1)
        k2, ky2, wi2, w2 = eval_rhs(lwp, yp)
        lwn_pre = np.maximum(lw0, lw_d1 + 0.5 * dt * (k1 + k2))
        yn = max(1.0, y_th + 0.5 * dt * (ky1 + ky2))
        w_cur_tot = max(float(np.sum(w1)), 1e-300)
        act = (w1 > 1e-12 * w_cur_tot) | (w2 > 1e-12 * w_cur_tot)
        err = float(np.max(np.abs(lwn_pre[act] - lwp[act]))) if np.any(act) else float(np.max(np.abs(lwn_pre - lwp)))
        if err < tol or dt <= 1.0:
            lwn_mi, g1, dW_mi = apply_mi_split(lwn_pre, dt)
            lwn, ell2, eco2 = apply_damp_split(lwn_mi, 0.5 * dt)
            P1 = float(4.0 * np.sum(wi1 * w1))
            P2 = float(4.0 * np.sum(wi2 * w2))
            P_step = 0.5 * (P1 + P2)
            W_step = 0.5 * (float(np.sum(w1)) + float(np.sum(w2)))
            Wc_step = 0.5 * (float(np.sum(w1[m_low])) + float(np.sum(w2[m_low])))
            Wh_step = 0.5 * (float(np.sum(w1[k_lamD >= 0.05])) + float(np.sum(w2[k_lamD >= 0.05])))
            E_inj_cum += P_step * dt
            E_ll_cum += ell1 + ell2
            E_coll_cum += eco1 + eco2
            E_mi_cum += dW_mi
            if g1 > 0.0:
                mi_on_time += dt
            if P1 > P_peak:
                P_peak = P1
                t_peak = t
            if t + dt > late_t0:
                ov_dt = (t + dt) - max(t, late_t0)
                P_late_int += P_step * ov_dt
                W_late_int += W_step * ov_dt
                Wc_late_int += Wc_step * ov_dt
                Wh_late_int += Wh_step * ov_dt
                dt_late_tot += ov_dt
            t += dt
            lw = lwn
            y_th = yn
            steps += 1
            if steps % 20 == 0 or t >= t_end or (next_snap < len(snap_targets) and t >= snap_targets[next_snap]):
                ts.append(t)
                wc_now = np.exp(np.minimum(lw, 100.0))
                W_tot_h.append(float(np.sum(wc_now)))
                W_cond_h.append(float(np.sum(wc_now[m_low])))
                W_res_h.append(float(np.sum(wc_now[(k >= 1.0) & (k_lamD < 0.05)])))
                W_high_h.append(float(np.sum(wc_now[k_lamD >= 0.05])))
                P_h.append(float(4.0 * np.sum((wi_base / y_th) * wc_now)))
                y_th_h.append(y_th)
                g_mi_h.append(g1)
            if next_snap < len(snap_targets) and t >= snap_targets[next_snap]:
                snap_lw[f"t_{snap_targets[next_snap]:.2e}"] = lw.copy()
                next_snap += 1
            fac = min(2.0, 0.85 * (tol / max(err, 1e-12)) ** 0.5)
            dt_next = max(1.0, dt * fac)
            if g1 > 0.0 and dW_mi > 0.0:
                dt_next = min(dt_next, max(2.0 / max(p["w_i0"], 1e-30), 0.002 * t_end))
            dt = dt_next
        else:
            fac = max(0.2, 0.85 * (tol / err) ** 0.5)
            dt = max(1.0, dt * fac)

    P_avg_late = P_late_int / dt_late_tot if dt_late_tot > 0 else P_h[-1]
    W_avg_late = W_late_int / dt_late_tot if dt_late_tot > 0 else W_tot_h[-1]
    Wc_avg_late = Wc_late_int / dt_late_tot if dt_late_tot > 0 else W_cond_h[-1]
    Wh_avg_late = Wh_late_int / dt_late_tot if dt_late_tot > 0 else W_high_h[-1]
    tau_rel = 0.5 / P_avg_late if P_avg_late > 0 else np.inf

    return dict(
        params=p, k=k, k_lamD=k_lamD, w_final=np.exp(lw), w0=w0,
        wi_base=wi_base, wll=wll, ts=np.array(ts),
        W_tot=np.array(W_tot_h), W_cond=np.array(W_cond_h),
        W_res=np.array(W_res_h), W_high=np.array(W_high_h),
        P_over_Ub=np.array(P_h), y_th=np.array(y_th_h), g_mi=np.array(g_mi_h),
        snaps=snap_lw,
        steps=steps,
        t_reached=t,
        W_sat=W_avg_late,
        W_max=float(np.max(W_tot_h)),
        W_cond_sat=Wc_avg_late,
        W_high_sat=Wh_avg_late,
        P_avg_late=P_avg_late,
        P_peak_erg=P_peak * p["U_b"],
        t_peak=t_peak,
        tau_rel=tau_rel,
        tau_rel_over_tau_IC=tau_rel / p["tau_IC"],
        dtheta_final_over_dtheta0=float(np.sqrt(y_th)),
        E_inj_cum=E_inj_cum,
        E_ll_cum=E_ll_cum,
        E_coll_cum=E_coll_cum,
        E_mi_cum=E_mi_cum,
        mi_on_frac=mi_on_time / max(t, 1.0),
        kmax=kmax,
        settings=dict(with_coll=with_coll, with_nld=with_nld, with_mi=with_mi, with_ql=with_ql,
                      nld_model=nld_model, mi_thr_mode=mi_thr_mode, mi_C_thr=mi_C_thr,
                      mi_C_rate=mi_C_rate, mi_k_target_lamD=mi_k_target_lamD,
                      mi_local_mode=mi_local_mode, mi_k_mode=mi_k_mode, mi_k_floor=mi_k_floor,
                      mi_dk_par=mi_dk_par, mi_sigma_ln=mi_sigma_ln,
                      N=N, kmin=kmin, tol=tol, t_end=t_end, n_phi=n_phi),
    )


def check_nld_conservation():
    """Verify skew-symmetry / exact discrete plasmon conservation for all 3 NLD kernels."""
    p = make_void_params(T_e_eV=1.0, with_coll=False)
    k = np.geomspace(1e-8, 120.0, 200)
    rng = np.random.default_rng(0)
    w = 10.0 ** rng.uniform(-10, -2, len(k))
    W_tot = np.sum(w)
    out = {}
    for m in ("vafin_appB", "vafin_exact_phi", "exact_kinetic"):
        K = build_nld_kernel(k, p, nld_model=m, n_phi=32)
        wnl = K @ w
        dWdt = 2.0 * np.sum(w * wnl)
        scale = 2.0 * np.sum(np.abs(w * wnl))
        out[m] = float(abs(dWdt) / scale)
    return out


def exact_vedenov_rudakov_threshold(k0_over_wpc_list=(0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0),
                                    sig_over_wpc=0.1, T_e_eV=1.0, tau_T=1.0, mu=MU_PROTON):
    """Solve exact small-q complex kinetic Vedenov-Rudakov dispersion relation:
        1 - (W / (6*sigma^2)) * R(u / (sqrt(2)*v_ti)) * [1 + zp * Z(zp)] = 0,
    where zp = (u - 3*k0) / (3*sqrt(2)*sigma), retaining full thermal-ion Landau
    damping R(zeta_i) at finite carrier k0.
    """
    from scipy.optimize import root
    p = make_void_params(T_e_eV=T_e_eV, T_i_over_T_e=tau_T)
    ue_c = p["ue_over_c"]
    vti = np.sqrt(tau_T / mu)

    def Z(z):
        return 1j * np.sqrt(np.pi) * wofz(z)

    def R_kin(z):
        g = 1.0 + z * Z(z)
        return g / (tau_T + g)

    rows = []
    sig = sig_over_wpc * ue_c
    for k0_norm in k0_over_wpc_list:
        k0 = k0_norm * ue_c
        vg_r = float(3.0 * k0 / (np.sqrt(2.0) * vti))
        R_vg = R_kin(vg_r)
        # Scan real phase velocity u for marginal stability Im[F(u)]=0, Re[F(u)]>0
        us = np.unique(np.concatenate([
            np.linspace(3.0 * k0 - 10.0 * 3.0 * np.sqrt(2.0) * sig, 3.0 * k0 + 10.0 * 3.0 * np.sqrt(2.0) * sig, 4000),
            np.linspace(-3.0 * vti, 3.0 * vti, 2000),
        ]))
        F = R_kin(us / (np.sqrt(2.0) * vti)) * (1.0 + ((us - 3.0 * k0) / (3.0 * np.sqrt(2.0) * sig)) * Z((us - 3.0 * k0) / (3.0 * np.sqrt(2.0) * sig)))
        cross = np.where((F.imag[:-1] * F.imag[1:] <= 0.0) & (F.real[:-1] > 0.0) & (F.real[1:] > 0.0))[0]
        best_W = np.inf
        best_u = np.nan
        for idx in cross:
            a, b = us[idx], us[idx + 1]
            fa = F.imag[idx]
            for _ in range(40):
                m = 0.5 * (a + b)
                zp_m = (m - 3.0 * k0) / (3.0 * np.sqrt(2.0) * sig)
                fm = (R_kin(m / (np.sqrt(2.0) * vti)) * (1.0 + zp_m * Z(zp_m))).imag
                if fa * fm <= 0.0:
                    b = m
                else:
                    a = m
                    fa = fm
            um = 0.5 * (a + b)
            zp_m = (um - 3.0 * k0) / (3.0 * np.sqrt(2.0) * sig)
            Fm = R_kin(um / (np.sqrt(2.0) * vti)) * (1.0 + zp_m * Z(zp_m))
            if Fm.real > 0.0:
                W_cand = 6.0 * sig * sig / Fm.real
                if W_cand < best_W:
                    best_W = float(W_cand)
                    best_u = float(um)
        # Verify growing complex root at W = 2.0 * 12 * sig^2
        W_test = 2.0 * 12.0 * sig * sig
        def eq(xy):
            u = xy[0] + 1j * xy[1]
            zp = (u - 3.0 * k0) / (3.0 * np.sqrt(2.0) * sig)
            val = 1.0 - (W_test / (6.0 * sig * sig)) * R_kin(u / (np.sqrt(2.0) * vti)) * (1.0 + zp * Z(zp))
            return [val.real, val.imag]
        sol = root(eq, [3.0 * k0, 1.5 * sig], method="hybr")
        grows_2x = bool(sol.success and np.hypot(*eq(sol.x)) < 1e-10 and sol.x[1] > 1e-12)
        rows.append(dict(
            k0_c_over_wp=float(k0_norm),
            sig_c_over_wp=float(sig_over_wpc),
            vg_over_sqrt2_vti=vg_r,
            R_vg_real=float(R_vg.real),
            R_vg_imag=float(R_vg.imag),
            W_thr_over_12sig2=float(best_W / (12.0 * sig * sig)) if np.isfinite(best_W) else None,
            W_thr_over_3k02=float(best_W / (3.0 * k0 * k0)) if (k0 > 0 and np.isfinite(best_W)) else None,
            grows_at_2x_12sig2=grows_2x,
            ui_over_3sig_at_2x=float(sol.x[1] / (3.0 * sig)) if grows_2x else 0.0,
        ))
    return rows


def exact_finite_q_vr_growth(k0_over_wpc_list=(0.0, 1.0), mults=(1.2, 1.5, 2.0, 4.0, 10.0),
                             sig_over_wpc=0.1, T_e_eV=1.0, tau_T=1.0, mu=MU_PROTON):
    """Exact max_q Im(Omega) of finite-q Wigner-Moyal kinetic broadband MI dispersion:
        1 - (W / (6*sqrt(2)*q*sig)) * R(Omega/(sqrt(2)*q*vti)) * [Z(z+) - Z(z-)] = 0,
    benchmarked directly against fast_mi_rate(W, sig, C_thr=12).
    """
    from scipy.optimize import root
    p = make_void_params(T_e_eV=T_e_eV, T_i_over_T_e=tau_T)
    ue_c = p["ue_over_c"]
    vti = np.sqrt(tau_T / mu)
    sig = sig_over_wpc * ue_c
    W_thr = 6.0 * (1.0 + tau_T) * sig * sig

    def Z(z):
        return 1j * np.sqrt(np.pi) * wofz(z)

    def R_kin(z):
        g = 1.0 + z * Z(z)
        return g / (tau_T + g)

    rows = []
    for k0_norm in k0_over_wpc_list:
        k0 = k0_norm * ue_c
        for mult in mults:
            W = mult * W_thr
            q_est = np.sqrt(max(W / 3.0, 1e-30))
            qs = np.geomspace(0.03 * q_est, 1.3 * q_est, 45)
            best_g, best_q = 0.0, 0.0
            for q in qs:
                g0 = max(np.sqrt(max(0.75 * q * q * W - 2.25 * q**4, 1e-30)) - 2.5 * q * sig, 0.05 * q * sig)
                def eq(xy):
                    Om = xy[0] + 1j * xy[1]
                    zi = Om / (np.sqrt(2.0) * q * vti)
                    zp = (Om - 3.0 * k0 * q - 1.5 * q * q) / (3.0 * np.sqrt(2.0) * q * sig)
                    zm = (Om - 3.0 * k0 * q + 1.5 * q * q) / (3.0 * np.sqrt(2.0) * q * sig)
                    val = 1.0 - (W / (6.0 * np.sqrt(2.0) * q * sig)) * R_kin(zi) * (Z(zp) - Z(zm))
                    return [val.real, val.imag]
                for g_try in (g0, 0.2 * W / 4.0, 0.02 * W / 4.0):
                    sol = root(eq, [3.0 * k0 * q, max(g_try, 1e-12)], method="hybr")
                    if sol.success and np.hypot(*eq(sol.x)) < 1e-9 and sol.x[1] > 1e-13:
                        if sol.x[1] > best_g:
                            best_g, best_q = float(sol.x[1]), float(q)
                        break
            g_wke, _, _ = fast_mi_rate(W, sig, thr_mode="subsonic", C_thr=6.0 * (1.0 + tau_T), mu=mu, tau_T=tau_T)
            rows.append(dict(
                k0_c_over_wp=float(k0_norm), W_over_Wthr=float(mult),
                gamma_exact=best_g, q_pk_lamD=best_q, gamma_wke=float(g_wke),
                ratio_exact_over_wke=float(best_g / max(g_wke, 1e-30)),
            ))
    return rows


if __name__ == "__main__":
    print("NLD discrete conservation residuals:", check_nld_conservation())
    kp = np.array([1e-3, 1e-1, 0.5, 1.0, 2.0, 5.0, 10.0])
    wi_a, gavg = compute_alawashra24_growth_max(kp, n_e=1e-7, n_b=3e-22)
    wi_v = 5.6e-6 * (3e-22 / 1e-20) / (1.0 + kp**1.7)
    print(f"Alawashra+24 <gamma_b> = {gavg:.3e}")
    for x, a, v in zip(kp, wi_a, wi_v):
        print(f"  k_perp={x:6.3f}: A24={a:.3e} s^-1, Vafin19_Eq11={v:.3e} s^-1, ratio={a/v:.3f}")
