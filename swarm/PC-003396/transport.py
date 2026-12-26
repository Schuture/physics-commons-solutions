"""Semiclassical WKB transport equations for electroweak baryogenesis (PC-003396).

Implements the full v_w-dependent coupled 8-ODE fluid equations of Cline and
Kainulainen (arXiv:2001.00568, Eqs. 39-42, 54-61) using the spin basis
V_s = |p_z| / sqrt(p_z^2 + m^2), plus the optional small-v_w FH06 limit
(mode='fh06') for direct comparison.

Baryon-asymmetry normalization:
  Exact Arnold-McLerran / CK (arXiv:2001.00568 Eq. 60) / van de Vis-de Vries-Postma
  (arXiv:2508.09989 Eqs. 5.5-5.7, 5.11):
    dn_B/dt = -(9/2) (Gamma_sph / T) mu_{B_L} - (45/4) (Gamma_sph / T^3) n_B
  Dividing by s = (2 pi^2 / 45) g_* T^3 yields
    Y_B = (405 Gamma_sph / (4 pi^2 v_w gamma_w g_* T^4))
          * int dzeta mu_{B_L} f_sph exp(-45 Gamma_sph max(zeta, 0) / (4 v_w gamma_w T^4)).
  We evaluate with the modern lattice sphaleron rate Gamma_sph = 13.9 alpha_W^5 T^4
  (arXiv:2508.09989 Eq. 5.11) and symmetric-phase g_* = 110.75 (SM + 2nd doublet),
  and also report the CK 2020 reference value (Gamma_sph = 1.0e-6 T^4, g_* = 106.75).

Conventions:
  z < 0: broken phase (m_t > 0)
  z > 0: symmetric phase (m_t -> 0)
  wall moves in the +z direction into the symmetric phase with velocity v_w > 0
  (plasma flows in -z in the wall frame; diffusion tail lies at z > 0).
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.interpolate import CubicSpline

ETA_B_OBS = 8.7e-11

# Vectorized Gauss-Legendre quadrature grid for CK coefficient integrals
_NW = 64
_NY = 40
_uw, _ww = np.polynomial.legendre.leggauss(_NW)
_uy, _wy = np.polynomial.legendre.leggauss(_NY)
_t = 0.5 * (_uw + 1.0)
_s_map = 2.0
_dw = -_s_map * np.log(1.0 - _t)
_jac_w = _s_map / (1.0 - _t) * 0.5 * _ww
_y = _uy
_jac_y = _wy


def ck_coeffs_point(x, vw, boson=False):
    """2D Gauss-Legendre evaluation of CK (2001.00568) fluid coefficients."""
    gw = 1.0 / np.sqrt(1.0 - vw * vw)
    w = x + _dw
    pw = np.sqrt(np.maximum(w * w - x * x, 0.0))
    wc = np.minimum(w, 500.0)
    if not boson:
        ep = np.exp(0.5 * wc)
        em = np.exp(-0.5 * wc)
        f0 = 1.0 / (np.exp(wc) + 1.0)
        fp = -1.0 / ((ep + em) ** 2)
        fpp = (ep - em) / ((ep + em) ** 3)
    else:
        ew = np.exp(wc)
        ep = np.exp(0.5 * wc)
        em = np.exp(-0.5 * wc)
        f0 = np.where(w > 1e-8, 1.0 / np.maximum(ew - 1.0, 1e-30), 0.0)
        fp = np.where(w > 1e-8, -1.0 / np.maximum((ep - em) ** 2, 1e-30), 0.0)
        fpp = np.where(w > 1e-8, (ep + em) / np.maximum((ep - em) ** 3, 1e-30), 0.0)

    W = w[:, None]
    PW = pw[:, None]
    Y = _y[None, :]
    J = _jac_w[:, None] * _jac_y[None, :]
    pref = -3.0 / (np.pi ** 2 * gw)

    Pz = gw * (Y * PW - W * vw)
    E = np.maximum(gw * (W - vw * Y * PW), 1e-12)
    fp_2 = fp[:, None]
    fpp_2 = fpp[:, None]

    D0 = -6.0 / np.pi ** 2 * np.sum(w * pw * fp * _jac_w)
    D1 = -vw * D0
    D2 = pref * np.sum(PW * (Pz ** 2 / E) * fp_2 * J)
    hat_N0_over_2pi = np.sum(w * pw * f0 * _jac_w)
    K0 = (6.0 / np.pi ** 2) * hat_N0_over_2pi
    Q1 = -(3.0 / (np.pi ** 2 * gw)) * np.sum(pw * fpp * _jac_w)
    Q2 = pref * np.sum(PW * (Pz / E) * fpp_2 * J)
    if x < 1e-8 and vw < 1e-8:
        Rbar = 0.0
    else:
        ratio = np.abs((pw - vw * w) / np.maximum(np.abs(pw + vw * w), 1e-30))
        ratio = np.maximum(ratio, 1e-30)
        Rbar = (1.0 / (4.0 * gw ** 2 * max(hat_N0_over_2pi, 1e-30))) * np.sum(
            np.log(ratio) * f0 * _jac_w
        )
    if boson:
        return D0, D1, D2, Q1, Q2, Rbar, K0

    # Singularity-subtracted split-interval quadrature for Q8o1, Q8o2, Q9o1, Q9o2.
    # For each w, P_z = gw * pw * (y - y0) with y0 = w * vw / pw changes sign at y = y0.
    # For Q8o1 and Q9o1, sgn(Pz) / sqrt(Pz^2 + x^2) has a principal-value 1/(y-y0) peak at y0;
    # splitting [-1, y0] and [y0, 1] and subtracting g(y0) (integrated analytically via arsinh / ln)
    # yields machine-accurate, completely smooth coefficients all the way down to x = 0!
    u_s, w_s = _uy, _wy  # Gauss-Legendre on [-1, 1]
    t_s = 0.5 * (u_s + 1.0)  # [0, 1]
    wt_s = 0.5 * w_s

    def _pv_int_row(a, y0, x_val, g_fn, cusped_fn=None):
        """Compute int_{-1}^1 dy [ g_fn(y) * sgn(y-y0) / sqrt(a^2 (y-y0)^2 + x^2) ]
        and optionally int_{-1}^1 dy [ cusped_fn(y) * |a(y-y0)| / sqrt(a^2 (y-y0)^2 + x^2) ]."""
        if a <= 1e-14:
            return 0.0, 0.0
        if y0 >= 1.0 or y0 <= -1.0:
            # No sign change inside [-1, 1]: P_z has fixed sign
            ys = _y
            pz = a * (ys - y0)
            ez = np.sqrt(pz * pz + x_val * x_val + 1e-30)
            i_pv = float(np.sum(g_fn(ys) * np.sign(pz) / ez * _wy))
            i_c = float(np.sum(cusped_fn(ys) * np.abs(pz) / ez * _wy)) if cusped_fn is not None else 0.0
            return i_pv, i_c
        # Sign change at y0 in (-1, 1): split [-1, y0] and [y0, 1] using symmetric radial mapping!
        # Let y = y0 + s * (1 - y0) on right and y = y0 - s * (1 + y0) on left, with s = t^2 clustered at y0!
        s_map = t_s * t_s
        ds_map = 2.0 * t_s * wt_s
        dL = 1.0 + y0
        dR = 1.0 - y0
        yL = y0 - dL * s_map
        yR = y0 + dR * s_map
        g0 = g_fn(y0)
        # Analytic PV integral: int_{-1}^1 sgn(y-y0)/sqrt(a^2(y-y0)^2+x^2) dy
        if x_val < 1e-10:
            # Exact PV limit x -> 0: ln((1 - y0) / (1 + y0)) / a
            analytic = np.log(max(dR, 1e-30) / max(dL, 1e-30)) / a
        else:
            analytic = (np.arcsinh(a * dR / x_val) - np.arcsinh(a * dL / x_val)) / a
        pzL = -a * dL * s_map
        pzR = a * dR * s_map
        ezL = np.sqrt(pzL * pzL + x_val * x_val + 1e-30)
        ezR = np.sqrt(pzR * pzR + x_val * x_val + 1e-30)
        # Remainder with g0 subtracted vanishes linearly as (y - y0), completely nonsingular!
        remL = np.sum((-(g_fn(yL) - g0) / ezL) * dL * ds_map)
        remR = np.sum(((g_fn(yR) - g0) / ezR) * dR * ds_map)
        i_pv = float(g0 * analytic + remL + remR)
        i_c = 0.0
        if cusped_fn is not None:
            cL = np.sum(cusped_fn(yL) * (np.abs(pzL) / ezL) * dL * ds_map)
            cR = np.sum(cusped_fn(yR) * (np.abs(pzR) / ezR) * dR * ds_map)
            i_c = float(cL + cR)
        return i_pv, i_c

    Q8o1 = 0.0
    Q8o2 = 0.0
    Q9o1 = 0.0
    Q9o2 = 0.0
    for idx in range(_NW):
        wi = float(w[idx])
        pwi = float(pw[idx])
        if pwi <= 1e-14:
            continue
        fpi = float(fp[idx])
        fppi = float(fpp[idx])
        jwi = float(_jac_w[idx])
        a = gw * pwi
        y0 = wi * vw / pwi

        def _E_y(yv):
            return np.maximum(gw * (wi - vw * pwi * yv), 1e-12)

        i81, i82 = _pv_int_row(
            a, y0, x,
            lambda yv: fpi,
            cusped_fn=lambda yv: fpi / _E_y(yv),
        )
        i91, i92 = _pv_int_row(
            a, y0, x,
            lambda yv: (fpi - gw * _E_y(yv) * fppi) / (_E_y(yv) ** 2),
            cusped_fn=lambda yv: (fpi - gw * _E_y(yv) * fppi) / (_E_y(yv) ** 3),
        )
        Q8o1 += pwi * i81 * jwi
        Q8o2 += pwi * i82 * jwi
        Q9o1 += pwi * i91 * jwi
        Q9o2 += pwi * i92 * jwi
    Q8o1 *= 0.5 * pref
    Q8o2 *= 0.5 * pref
    Q9o1 *= 0.25 * pref
    Q9o2 *= 0.25 * pref
    return D0, D1, D2, Q1, Q2, Rbar, K0, Q8o1, Q8o2, Q9o1, Q9o2


@lru_cache(maxsize=12)
def build_ck_tables(vw, x_max=4.0, nx=50):
    xs = np.concatenate([np.array([0.0]), np.geomspace(1e-3, x_max, nx - 1)])
    f_vals = np.array([ck_coeffs_point(x, vw, boson=False) for x in xs])
    b_vals = np.array([ck_coeffs_point(x, vw, boson=True) for x in xs])
    f_spl = [CubicSpline(xs, f_vals[:, j]) for j in range(f_vals.shape[1])]
    b_spl = [CubicSpline(xs, b_vals[:, j]) for j in range(b_vals.shape[1])]

    def eval_f(x):
        xc = min(max(float(x), 0.0), x_max)
        return tuple(float(s(xc)) for s in f_spl)

    def eval_b(x):
        xc = min(max(float(x), 0.0), x_max)
        return tuple(float(s(xc)) for s in b_spl)

    return eval_f, eval_b


def solve_transport_ck(
    z_grid,
    mt_arr,
    th_arr,
    mw_arr,
    h_arr,
    T,
    vw,
    g_star=110.75,
    alpha_W=None,
    Gamma_sph_coeff=13.9,
    Gamma_ss_coeff=4.9e-4,
    Gamma_y_coeff=4.2e-3,
    Gamma_W_coeff=0.05,
    D_q=6.0,
    D_h=20.0,
    mode="ck",
    tol=1e-4,
    max_nodes=5000,
    sign_flip_positive=False,
):
    """Solve the coupled 8-ODE WKB transport BVP.

    Parameters
    ----------
    z_grid : array [GeV^-1]
        Wall-frame coordinate (z < 0 broken, z > 0 symmetric).
    mt_arr, mw_arr, h_arr : array [GeV]
        Top mass |m_t(z)|, W mass m_W(z), Higgs magnitude h(z).
    th_arr : array [rad]
        Unwrapped phase arg(m_t(z)).
    T : float [GeV]
        Plasma temperature ahead of the wall (T_+).
    vw : float
        Wall velocity relative to the plasma ahead of the wall (use v_w or v_+;
        we report both in sensitivity checks).
    mode : {'ck', 'fh06'}
        'ck' uses exact v_w-dependent CK (2001.00568) coefficient functions;
        'fh06' evaluates coefficients at v_w -> 0 while keeping advection v_w.
    """
    if alpha_W is None:
        alpha_W = (0.6529 ** 2) / (4.0 * np.pi)
    gw = 1.0 / np.sqrt(1.0 - vw * vw)
    x_max = max(4.0, 1.1 * np.max(mt_arr) / T)
    vw_coeff = 1e-4 if mode == "fh06" else vw
    eval_f, eval_b = build_ck_tables(vw_coeff, x_max=x_max)
    eval_f0, eval_b0 = build_ck_tables(1e-4, x_max=x_max)

    zeta = z_grid * T
    mt2 = (mt_arr / T) ** 2
    dmt2 = np.gradient(mt2, zeta)
    dth = np.gradient(th_arr, zeta)
    mt2_dth = mt2 * dth
    d_mt2_dth = np.gradient(mt2_dth, zeta)
    mw2 = (mw_arr / T) ** 2
    h_ov_T = h_arr / T

    s_mt = CubicSpline(zeta, mt_arr / T)
    s_mt2 = CubicSpline(zeta, mt2)
    s_dmt2 = CubicSpline(zeta, dmt2)
    s_mt2_dth = CubicSpline(zeta, mt2_dth)
    s_d_mt2_dth = CubicSpline(zeta, d_mt2_dth)
    s_mw2 = CubicSpline(zeta, mw2)
    s_h = CubicSpline(zeta, h_ov_T)

    Gamma_sph = Gamma_sph_coeff * (alpha_W ** 5)
    Gamma_ss = Gamma_ss_coeff
    Gamma_y = Gamma_y_coeff
    Gamma_W = Gamma_W_coeff

    D0_0, D1_0, D2_0, _, _, _, K0_0, _, _, _, _ = eval_f(0.0)
    D0_b, D1_b, D2_b, _, _, _, K0_b = eval_b(0.0)
    if mode == "fh06":
        D1_0 = -vw * D0_0
        D1_b = -vw * D0_b
    _, _, D2_b0, _, _, _, _ = eval_b0(0.0)
    Gtot_bL = (1.0 / 3.0) / (D_q * D0_0)
    Gtot_h = D2_b0 / (D_h * D0_b)

    # scipy evaluates the RHS many times at the same abscissae to form the
    # Jacobian. Memoize only the U-independent terms, without rounding z.
    @lru_cache(maxsize=16384)
    def local_coefficients(zz):
        x = max(float(s_mt(zz)), 0.0)
        mt2_v = max(float(s_mt2(zz)), 0.0)
        dmt2_v = float(s_dmt2(zz))
        mt2_dth_v = float(s_mt2_dth(zz))
        d_mt2_dth_v = float(s_d_mt2_dth(zz))
        mw2_v = max(float(s_mw2(zz)), 0.0)

        D0_t, D1_t, D2_t, Q1_t, Q2_t, Rbar_t, K0_t, Q81, Q82, Q91, Q92 = eval_f(x)
        if mode == "fh06":
            D1_t = -vw * D0_t
        _, _, D2_t0, _, _, _, _, _, _, _, _ = eval_f0(x)
        Gtot_t = D2_t0 / (D_q * max(D0_t, 1e-12))

        A = np.zeros((8, 8))
        A[0:2, 0:2] = [[-D1_t, 1.0], [-D2_t, -vw]]
        A[2:4, 2:4] = [[-D1_0, 1.0], [-D2_0, -vw]]
        A[4:6, 4:6] = [[-D1_t, 1.0], [-D2_t, -vw]]
        A[6:8, 6:8] = [[-D1_b, 1.0], [-D2_b, -vw]]

        S1_tL = -vw * gw * (-1.0) * (d_mt2_dth_v * Q81 - dmt2_v * mt2_dth_v * Q91)
        S2_tL = -vw * gw * (-1.0) * (d_mt2_dth_v * Q82 - dmt2_v * mt2_dth_v * Q92)
        S = np.array([S1_tL, S2_tL, 0.0, 0.0, -S1_tL, -S2_tL, 0.0, 0.0])
        return A, S, dmt2_v, Q1_t, Q2_t, Rbar_t, mt2_v, mw2_v, D0_t, K0_t, Gtot_t

    def rhs_single(zz, U):
        A, S, dmt2_v, Q1_t, Q2_t, Rbar_t, mt2_v, mw2_v, D0_t, K0_t, Gtot_t = local_coefficients(zz)
        BU = np.zeros(8)
        if mode != "fh06":
            BU[0] = dmt2_v * vw * gw * Q1_t * U[0]
            BU[1] = dmt2_v * (vw * gw * Q2_t * U[0] + Rbar_t * U[1])
            BU[4] = dmt2_v * vw * gw * Q1_t * U[4]
            BU[5] = dmt2_v * (vw * gw * Q2_t * U[4] + Rbar_t * U[5])

        mu_tL, u_tL, mu_bL, u_bL, mu_tR, u_tR, mu_h, u_h = U
        G_m = mt2_v / 63.0
        G_h = mw2_v / 50.0
        G_yt = Gamma_y
        G_yh = 0.75 * Gamma_y
        tSS = Gamma_ss * (
            (1.0 + 9.0 * D0_t) * mu_tL
            + (1.0 + 9.0 * D0_0) * mu_bL
            - (1.0 - 9.0 * D0_t) * mu_tR
        )
        dC1_bar = np.array([
            G_yt * (mu_tL - mu_tR + mu_h) + G_m * (mu_tL - mu_tR) + Gamma_W * (mu_tL - mu_bL) + tSS,
            G_yt * (mu_bL - mu_tR + mu_h) + Gamma_W * (mu_bL - mu_tL) + tSS,
            -G_yt * (mu_tL + mu_bL - 2.0 * mu_tR + 2.0 * mu_h) + G_m * (mu_tR - mu_tL) - tSS,
            G_yh * (mu_tL + mu_bL - 2.0 * mu_tR + 2.0 * mu_h) + G_h * mu_h,
        ])
        K0_vec = (K0_t, K0_0, K0_t, K0_b)
        Gtot_vec = (Gtot_t, Gtot_bL, Gtot_t, Gtot_h)
        u_vec = (u_tL, u_bL, u_tR, u_h)
        dC = np.zeros(8)
        for j in range(4):
            dC[2 * j] = K0_vec[j] * dC1_bar[j]
            dC[2 * j + 1] = -Gtot_vec[j] * u_vec[j] - vw * K0_vec[j] * dC1_bar[j]

        return np.linalg.solve(A, S + dC - BU)

    def fun(zz, U):
        out = np.zeros_like(U)
        for k in range(zz.size):
            out[:, k] = rhs_single(zz[k], U[:, k])
        return out

    def bc(ya, yb):
        return np.array([ya[0], ya[2], ya[4], ya[6], yb[0], yb[2], yb[4], yb[6]])

    sol = solve_bvp(fun, bc, zeta, np.zeros((8, zeta.size)), tol=tol, max_nodes=max_nodes)
    zz = sol.x
    U = sol.y
    D0_t_arr = np.array([eval_f(max(float(s_mt(z)), 0.0))[0] for z in zz])
    mu_BL = 0.5 * (1.0 + 4.0 * D0_t_arr) * U[0] + 0.5 * (1.0 + 4.0 * D0_0) * U[2] + 2.0 * D0_t_arr * U[4]

    h_vals = np.maximum(np.array([float(s_h(z)) for z in zz]), 0.0)
    f_sph = np.minimum(1.0, 2.4 * np.exp(-40.0 * h_vals) / max(Gamma_sph, 1e-12))
    damp = np.exp(-45.0 * Gamma_sph * np.maximum(zz, 0.0) / (4.0 * vw * gw))
    integral = simpson(mu_BL * f_sph * damp, x=zz)

    pref_exact = 405.0 * Gamma_sph / (4.0 * np.pi ** 2 * vw * gw * g_star)
    # Also compute CK 2020 reference normalization (Gamma_sph = 1.0e-6 T^4, g_* = 106.75)
    g_sph_ck20 = 1.0e-6
    f_sph_ck20 = np.minimum(1.0, 2.4 * np.exp(-40.0 * h_vals) / g_sph_ck20)
    damp_ck20 = np.exp(-45.0 * g_sph_ck20 * np.maximum(zz, 0.0) / (4.0 * vw * gw))
    pref_ck20 = 405.0 * g_sph_ck20 / (4.0 * np.pi ** 2 * vw * gw * 106.75)
    eta_ck20 = pref_ck20 * simpson(mu_BL * f_sph_ck20 * damp_ck20, x=zz)

    eta_B = pref_exact * integral
    if sign_flip_positive and eta_B < 0:
        eta_B = -eta_B
        eta_ck20 = -eta_ck20

    # Residual check on BVP solution
    max_bc = float(np.max(np.abs(bc(U[:, 0], U[:, -1]))))
    return {
        "ok": bool(sol.success),
        "msg": sol.message,
        "nodes": int(zz.size),
        "max_bc": max_bc,
        "eta_B": float(eta_B),
        "ratio_obs": float(eta_B / ETA_B_OBS),
        "eta_ck20": float(eta_ck20),
        "ratio_ck20": float(eta_ck20 / ETA_B_OBS),
        "Gamma_sph_ov_T4": float(Gamma_sph),
        "zeta": zz,
        "U": U,
        "mu_BL": mu_BL,
        "f_sph": f_sph,
    }


if __name__ == "__main__":
    # 1. Exact massless limits
    d0, d1, d2, q1, q2, rb, k0, q81, q82, q91, q92 = ck_coeffs_point(0.0, 1e-4, boson=False)
    print(f"Massless fermion vw->0: D0={d0:.5f} (1.0), D2={d2:.5f} (0.33333), K0={k0:.5f} (1.0962)")
    # 2. Cline & Kainulainen (2001.00568) Fig. 3 fiducial benchmark
    T = 100.0
    vn = 100.0
    wn = 200.0
    Lam = 1000.0
    Lw = 5.0 / T
    z = np.linspace(-30.0 / T, 50.0 / T, 400)
    h = 0.5 * vn * (1.0 - np.tanh(z / Lw))
    s = 0.5 * wn * (1.0 + np.tanh(z / Lw))
    mt = 0.70 * h * np.sqrt(1.0 + (s / Lam) ** 2)
    th = np.arctan(s / Lam)
    mw = 0.6529 * h / 2.0
    print("\nCK (2001.00568) Fig. 3 validation (Gamma_sph = 1e-6 T^4, g_* = 106.75):")
    for vw in [0.05, 0.1, 0.3, 0.5, 0.7]:
        res = solve_transport_ck(z, mt, th, mw, h, T, vw, g_star=106.75, Gamma_sph_coeff=1.0e-6, alpha_W=1.0)
        print(f"  vw={vw:.2f}: ok={res['ok']}, nodes={res['nodes']}, eta_ck20/eta_obs={res['ratio_ck20']:+.3f}")
