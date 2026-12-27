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
_s_map = 2.0


@lru_cache(maxsize=8)
def _quad_rule(nw=_NW, ny=_NY):
    uw, ww = np.polynomial.legendre.leggauss(nw)
    uy, wy = np.polynomial.legendre.leggauss(ny)
    t = 0.5 * (uw + 1.0)
    dw = -_s_map * np.log(1.0 - t)
    jac_w = _s_map / (1.0 - t) * 0.5 * ww
    return dw, jac_w, uy, wy


_dw, _jac_w, _y, _jac_y = _quad_rule(_NW, _NY)


def ck_coeffs_point(x, vw, boson=False, nw=_NW, ny=_NY):
    """2D Gauss-Legendre evaluation of CK (2001.00568) fluid coefficients."""
    dw, jac_w, y_arr, wy_arr = _quad_rule(nw, ny)
    gw = 1.0 / np.sqrt(1.0 - vw * vw)
    w = x + dw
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
    Y = y_arr[None, :]
    J = jac_w[:, None] * wy_arr[None, :]
    pref = -3.0 / (np.pi ** 2 * gw)

    Pz = gw * (Y * PW - W * vw)
    E = np.maximum(gw * (W - vw * Y * PW), 1e-12)
    fp_2 = fp[:, None]
    fpp_2 = fpp[:, None]

    D0 = -6.0 / np.pi ** 2 * np.sum(w * pw * fp * jac_w)
    D1 = -vw * D0
    D2 = pref * np.sum(PW * (Pz ** 2 / E) * fp_2 * J)
    hat_N0_over_2pi = np.sum(w * pw * f0 * jac_w)
    K0 = (6.0 / np.pi ** 2) * hat_N0_over_2pi
    Q1 = -(3.0 / (np.pi ** 2 * gw)) * np.sum(pw * fpp * jac_w)
    Q2 = pref * np.sum(PW * (Pz / E) * fpp_2 * J)
    if x < 1e-8 and vw < 1e-8:
        Rbar = 0.0
    else:
        ratio = np.abs((pw - vw * w) / np.maximum(np.abs(pw + vw * w), 1e-30))
        ratio = np.maximum(ratio, 1e-30)
        Rbar = (1.0 / (4.0 * gw ** 2 * max(hat_N0_over_2pi, 1e-30))) * np.sum(
            np.log(ratio) * f0 * jac_w
        )
    if boson:
        return D0, D1, D2, Q1, Q2, Rbar, K0

    # Singularity-subtracted split-interval quadrature for Q8o1, Q8o2, Q9o1, Q9o2.
    # For each w, P_z = gw * pw * (y - y0) with y0 = w * vw / pw changes sign at y = y0.
    # For Q8o1 and Q9o1, sgn(Pz) / sqrt(Pz^2 + x^2) has a principal-value 1/(y-y0) peak at y0;
    # splitting [-1, y0] and [y0, 1] and subtracting g(y0) (integrated analytically via arsinh / ln)
    # yields machine-accurate, completely smooth coefficients all the way down to x = 0!
    u_s, w_s = y_arr, wy_arr  # Gauss-Legendre on [-1, 1]
    t_s = 0.5 * (u_s + 1.0)  # [0, 1]
    wt_s = 0.5 * w_s

    def _pv_int_row(a, y0, x_val, g_fn, cusped_fn=None):
        """Compute int_{-1}^1 dy [ g_fn(y) * sgn(y-y0) / sqrt(a^2 (y-y0)^2 + x^2) ]
        and optionally int_{-1}^1 dy [ cusped_fn(y) * |a(y-y0)| / sqrt(a^2 (y-y0)^2 + x^2) ]."""
        if a <= 1e-14:
            return 0.0, 0.0
        if y0 >= 1.0 or y0 <= -1.0:
            # No sign change inside [-1, 1]: P_z has fixed sign
            ys = y_arr
            pz = a * (ys - y0)
            ez = np.sqrt(pz * pz + x_val * x_val + 1e-30)
            i_pv = float(np.sum(g_fn(ys) * np.sign(pz) / ez * wy_arr))
            i_c = float(np.sum(cusped_fn(ys) * np.abs(pz) / ez * wy_arr)) if cusped_fn is not None else 0.0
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
    for idx in range(nw):
        wi = float(w[idx])
        pwi = float(pw[idx])
        if pwi <= 1e-14:
            continue
        fpi = float(fp[idx])
        fppi = float(fpp[idx])
        jwi = float(jac_w[idx])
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


@lru_cache(maxsize=24)
def build_ck_splines(vw, x_max=4.0, nx=50, nw=_NW, ny=_NY):
    xs = np.concatenate([np.array([0.0]), np.geomspace(1e-3, x_max, nx - 1)])
    f_vals = np.array([ck_coeffs_point(x, vw, boson=False, nw=nw, ny=ny) for x in xs])
    b_vals = np.array([ck_coeffs_point(x, vw, boson=True, nw=nw, ny=ny) for x in xs])
    f_spl = tuple(CubicSpline(xs, f_vals[:, j]) for j in range(f_vals.shape[1]))
    b_spl = tuple(CubicSpline(xs, b_vals[:, j]) for j in range(b_vals.shape[1]))
    return f_spl, b_spl, float(x_max)


def build_ck_tables(vw, x_max=4.0, nx=50):
    f_spl, b_spl, xm = build_ck_splines(vw, x_max=x_max, nx=nx)

    def eval_f(x):
        xc = min(max(float(x), 0.0), xm)
        return tuple(float(s(xc)) for s in f_spl)

    def eval_b(x):
        xc = min(max(float(x), 0.0), xm)
        return tuple(float(s(xc)) for s in b_spl)

    return eval_f, eval_b


def _assemble_linear_system(
    x,
    mt2_v,
    dmt2_v,
    mt2_dth_v,
    d_mt2_dth_v,
    mw2_v,
    vw,
    gw,
    f_spl,
    b_spl,
    f0_spl,
    b0_spl,
    x_max,
    Gamma_ss,
    Gamma_y,
    Gamma_W,
    D_q,
    D_h,
    mode,
):
    """Assemble batched M(z) (8,8,n) and F(z) (8,n) for U'(z) = M(z) U(z) + F(z)."""
    n = x.size
    xc = np.clip(x, 0.0, x_max)

    D0_0 = float(f_spl[0](0.0))
    D1_0 = -vw * D0_0 if mode == "fh06" else float(f_spl[1](0.0))
    D2_0 = float(f_spl[2](0.0))
    K0_0 = float(f_spl[6](0.0))

    D0_b = float(b_spl[0](0.0))
    D1_b = -vw * D0_b if mode == "fh06" else float(b_spl[1](0.0))
    D2_b = float(b_spl[2](0.0))
    K0_b = float(b_spl[6](0.0))
    D2_b0 = float(b0_spl[2](0.0))

    Gtot_bL = (1.0 / 3.0) / (D_q * D0_0)
    Gtot_h = D2_b0 / (D_h * D0_b)

    D0_t = f_spl[0](xc)
    D1_t = -vw * D0_t if mode == "fh06" else f_spl[1](xc)
    D2_t = f_spl[2](xc)
    Q1_t = f_spl[3](xc)
    Q2_t = f_spl[4](xc)
    Rbar_t = f_spl[5](xc)
    K0_t = f_spl[6](xc)
    Q81 = f_spl[7](xc)
    Q82 = f_spl[8](xc)
    Q91 = f_spl[9](xc)
    Q92 = f_spl[10](xc)
    D2_t0 = f0_spl[2](xc)
    Gtot_t = D2_t0 / (D_q * np.maximum(D0_t, 1e-12))

    A = np.zeros((n, 8, 8))
    A[:, 0, 0] = -D1_t
    A[:, 0, 1] = 1.0
    A[:, 1, 0] = -D2_t
    A[:, 1, 1] = -vw
    A[:, 2, 2] = -D1_0
    A[:, 2, 3] = 1.0
    A[:, 3, 2] = -D2_0
    A[:, 3, 3] = -vw
    A[:, 4, 4] = -D1_t
    A[:, 4, 5] = 1.0
    A[:, 5, 4] = -D2_t
    A[:, 5, 5] = -vw
    A[:, 6, 6] = -D1_b
    A[:, 6, 7] = 1.0
    A[:, 7, 6] = -D2_b
    A[:, 7, 7] = -vw

    S1_tL = vw * gw * (d_mt2_dth_v * Q81 - dmt2_v * mt2_dth_v * Q91)
    S2_tL = vw * gw * (d_mt2_dth_v * Q82 - dmt2_v * mt2_dth_v * Q92)
    S = np.zeros((n, 8))
    S[:, 0] = S1_tL
    S[:, 1] = S2_tL
    S[:, 4] = -S1_tL
    S[:, 5] = -S2_tL

    G_m = mt2_v / 63.0
    G_h = mw2_v / 50.0
    G_yt = Gamma_y
    G_yh = 0.75 * Gamma_y

    C1 = np.zeros((n, 4, 8))
    t0 = Gamma_ss * (1.0 + 9.0 * D0_t)
    t2 = Gamma_ss * (1.0 + 9.0 * D0_0)
    t4 = -Gamma_ss * (1.0 - 9.0 * D0_t)
    C1[:, 0, 0] = t0 + G_yt + G_m + Gamma_W
    C1[:, 0, 2] = t2 - Gamma_W
    C1[:, 0, 4] = t4 - G_yt - G_m
    C1[:, 0, 6] = G_yt
    C1[:, 1, 0] = t0 - Gamma_W
    C1[:, 1, 2] = t2 + G_yt + Gamma_W
    C1[:, 1, 4] = t4 - G_yt
    C1[:, 1, 6] = G_yt
    C1[:, 2, 0] = -t0 - G_yt - G_m
    C1[:, 2, 2] = -t2 - G_yt
    C1[:, 2, 4] = -t4 + 2.0 * G_yt + G_m
    C1[:, 2, 6] = -2.0 * G_yt
    C1[:, 3, 0] = G_yh
    C1[:, 3, 2] = G_yh
    C1[:, 3, 4] = -2.0 * G_yh
    C1[:, 3, 6] = 2.0 * G_yh + G_h

    CB = np.zeros((n, 8, 8))
    K0_vec = (K0_t, np.full(n, K0_0), K0_t, np.full(n, K0_b))
    Gtot_vec = (Gtot_t, np.full(n, Gtot_bL), Gtot_t, np.full(n, Gtot_h))
    for j in range(4):
        CB[:, 2 * j, :] = K0_vec[j][:, None] * C1[:, j, :]
        CB[:, 2 * j + 1, :] = -vw * K0_vec[j][:, None] * C1[:, j, :]
        CB[:, 2 * j + 1, 2 * j + 1] -= Gtot_vec[j]

    if mode != "fh06":
        CB[:, 0, 0] -= dmt2_v * vw * gw * Q1_t
        CB[:, 1, 0] -= dmt2_v * vw * gw * Q2_t
        CB[:, 1, 1] -= dmt2_v * Rbar_t
        CB[:, 4, 4] -= dmt2_v * vw * gw * Q1_t
        CB[:, 5, 4] -= dmt2_v * vw * gw * Q2_t
        CB[:, 5, 5] -= dmt2_v * Rbar_t

    sol_all = np.linalg.solve(A, np.concatenate([CB, S[:, :, None]], axis=2))
    M = np.transpose(sol_all[:, :, :8], (1, 2, 0))
    F = sol_all[:, :, 8].T
    return M, F


def asymptotic_decay_lengths(
    mt_brk_ov_T,
    mw_brk_ov_T,
    vw,
    Gamma_ss_coeff=4.9e-4,
    Gamma_y_coeff=4.2e-3,
    Gamma_W_coeff=0.05,
    D_q=6.0,
    D_h=20.0,
    mode="ck",
    nx_table=50,
    quad_order=(_NW, _NY),
):
    """Eigenvalues and slowest decay lengths (in z*T units) of the constant-coefficient
    asymptotic transport ODEs in the symmetric (z -> +inf) and broken (z -> -inf) phases.
    """
    gw = 1.0 / np.sqrt(1.0 - vw * vw)
    x_max = max(4.0, 1.1 * float(mt_brk_ov_T))
    vw_coeff = 1e-4 if mode == "fh06" else vw
    nw_q, ny_q = quad_order
    f_spl, b_spl, xm = build_ck_splines(vw_coeff, x_max=x_max, nx=nx_table, nw=nw_q, ny=ny_q)
    f0_spl, b0_spl, _ = build_ck_splines(1e-4, x_max=x_max, nx=nx_table, nw=nw_q, ny=ny_q)
    xs = np.array([float(mt_brk_ov_T), 0.0])
    mws = np.array([float(mw_brk_ov_T), 0.0])
    z0 = np.zeros(2)
    M, _ = _assemble_linear_system(
        xs, xs ** 2, z0, z0, z0, mws ** 2,
        vw, gw, f_spl, b_spl, f0_spl, b0_spl, xm,
        Gamma_ss_coeff, Gamma_y_coeff, Gamma_W_coeff, D_q, D_h, mode,
    )
    ev_brk = np.sort(np.linalg.eigvals(M[:, :, 0]).real)
    ev_sym = np.sort(np.linalg.eigvals(M[:, :, 1]).real)
    sym_neg = ev_sym[ev_sym < -1e-9]
    brk_pos = ev_brk[ev_brk > 1e-9]
    brk_neg = ev_brk[ev_brk < -1e-9]
    return {
        "sym_eigvals": [float(e) for e in ev_sym],
        "brk_eigvals": [float(e) for e in ev_brk],
        "L_sym_max": float(-1.0 / sym_neg[-1]),
        "L_brk_max": float(1.0 / brk_pos[0]),
        "L_brk_roundtrip_max": float(1.0 / (brk_pos[0] - brk_neg[-1])),
    }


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
    max_nodes=20000,
    sign_flip_positive=False,
    asymptotic_bc=False,
    nx_table=50,
    quad_order=(_NW, _NY),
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
    asymptotic_bc : bool
        If False (default), impose Dirichlet BCs mu_i = 0 at both endpoints.
        If True, impose exact invariant-subspace decay BCs at both endpoints
        (assuming constant fields outside [z_grid[0], z_grid[-1]]) and add the
        exact analytic symmetric-phase tail integral on [zeta[-1], +inf).
    """
    if alpha_W is None:
        alpha_W = (0.6529 ** 2) / (4.0 * np.pi)
    gw = 1.0 / np.sqrt(1.0 - vw * vw)
    x_max = max(4.0, 1.1 * float(np.max(mt_arr)) / T)
    vw_coeff = 1e-4 if mode == "fh06" else vw
    nw_q, ny_q = quad_order
    f_spl, b_spl, xm = build_ck_splines(vw_coeff, x_max=x_max, nx=nx_table, nw=nw_q, ny=ny_q)
    f0_spl, b0_spl, _ = build_ck_splines(1e-4, x_max=x_max, nx=nx_table, nw=nw_q, ny=ny_q)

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
    D0_0 = float(f_spl[0](0.0))

    mf_cache = {}

    def get_MF(zz):
        key = zz.tobytes()
        cached = mf_cache.get(key)
        if cached is not None:
            return cached
        res = _assemble_linear_system(
            np.maximum(s_mt(zz), 0.0),
            np.maximum(s_mt2(zz), 0.0),
            s_dmt2(zz),
            s_mt2_dth(zz),
            s_d_mt2_dth(zz),
            np.maximum(s_mw2(zz), 0.0),
            vw, gw, f_spl, b_spl, f0_spl, b0_spl, xm,
            Gamma_ss_coeff, Gamma_y_coeff, Gamma_W_coeff, D_q, D_h, mode,
        )
        if len(mf_cache) < 32:
            mf_cache[key] = res
        return res

    def fun(zz, U):
        M, F = get_MF(zz)
        return np.einsum("ijk,jk->ik", M, U) + F

    def fun_jac(zz, U):
        return get_MF(zz)[0]

    if not asymptotic_bc:
        def bc(ya, yb):
            return np.array([ya[0], ya[2], ya[4], ya[6], yb[0], yb[2], yb[4], yb[6]])

        dbc_a = np.zeros((8, 8))
        dbc_b = np.zeros((8, 8))
        for idx, j in enumerate((0, 2, 4, 6)):
            dbc_a[idx, j] = 1.0
            dbc_b[idx + 4, j] = 1.0

        def bc_jac(ya, yb):
            return dbc_a, dbc_b
    else:
        M_ends, _ = get_MF(np.array([zeta[0], zeta[-1]]))
        ev_L, V_L = np.linalg.eig(M_ends[:, :, 0])
        ev_R, V_R = np.linalg.eig(M_ends[:, :, 1])
        if np.max(np.abs(ev_L.imag)) > 1e-10 or np.max(np.abs(ev_R.imag)) > 1e-10:
            raise RuntimeError("Complex asymptotic eigenvalues encountered")
        inv_L = np.linalg.inv(V_L).real
        inv_R = np.linalg.inv(V_R).real
        idx_L_bad = np.where(ev_L.real < 0.0)[0]
        idx_R_bad = np.where(ev_R.real > -1e-9)[0]
        idx_R_good = np.where(ev_R.real <= -1e-9)[0]
        if idx_L_bad.size != 4 or idx_R_bad.size != 4 or idx_R_good.size != 4:
            raise RuntimeError("Unexpected asymptotic eigenmode split")
        P_L = inv_L[idx_L_bad, :]
        P_R = inv_R[idx_R_bad, :]
        dbc_a = np.vstack([P_L, np.zeros((4, 8))])
        dbc_b = np.vstack([np.zeros((4, 8)), P_R])

        def bc(ya, yb):
            return np.concatenate([P_L @ ya, P_R @ yb])

        def bc_jac(ya, yb):
            return dbc_a, dbc_b

    sol = solve_bvp(
        fun, bc, zeta, np.zeros((8, zeta.size)),
        fun_jac=fun_jac, bc_jac=bc_jac, tol=tol, max_nodes=max_nodes,
    )
    zz = sol.x
    U = sol.y
    D0_t_arr = f_spl[0](np.clip(s_mt(zz), 0.0, xm))
    mu_BL = 0.5 * (1.0 + 4.0 * D0_t_arr) * U[0] + 0.5 * (1.0 + 4.0 * D0_0) * U[2] + 2.0 * D0_t_arr * U[4]

    h_vals = np.maximum(s_h(zz), 0.0)
    f_sph = np.minimum(1.0, 2.4 * np.exp(-40.0 * h_vals) / max(Gamma_sph, 1e-12))
    gamma_damp = 45.0 * Gamma_sph / (4.0 * vw * gw)
    damp = np.exp(-gamma_damp * np.maximum(zz, 0.0))
    integral = float(simpson(mu_BL * f_sph * damp, x=zz))

    g_sph_ck20 = 1.0e-6
    f_sph_ck20 = np.minimum(1.0, 2.4 * np.exp(-40.0 * h_vals) / g_sph_ck20)
    gamma_damp_ck20 = 45.0 * g_sph_ck20 / (4.0 * vw * gw)
    damp_ck20 = np.exp(-gamma_damp_ck20 * np.maximum(zz, 0.0))
    integral_ck20 = float(simpson(mu_BL * f_sph_ck20 * damp_ck20, x=zz))

    if asymptotic_bc:
        c_good = inv_R[idx_R_good, :] @ U[:, -1]
        w_BL = np.array([0.5 * (1.0 + 4.0 * D0_0), 0.0, 0.5 * (1.0 + 4.0 * D0_0), 0.0, 2.0 * D0_0, 0.0, 0.0, 0.0])
        v_good = V_R[:, idx_R_good].real
        lam_good = ev_R[idx_R_good].real
        weights = c_good * (w_BL @ v_good)
        integral += float(np.sum(weights * np.exp(-gamma_damp * zz[-1]) / (gamma_damp - lam_good)))
        integral_ck20 += float(np.sum(weights * np.exp(-gamma_damp_ck20 * zz[-1]) / (gamma_damp_ck20 - lam_good)))

    pref_exact = 405.0 * Gamma_sph / (4.0 * np.pi ** 2 * vw * gw * g_star)
    pref_ck20 = 405.0 * g_sph_ck20 / (4.0 * np.pi ** 2 * vw * gw * 106.75)
    eta_B = pref_exact * integral
    eta_ck20 = pref_ck20 * integral_ck20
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
