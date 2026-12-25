"""
Core tight-binding Hamiltonians, topological invariants, gauge-invariant
Bloch-vector SBE solver, exact SU(2) unitary propagator with variational
k-derivatives, and independent Houston-basis (variable-gauge) SBE solver
for 2D Chern insulators (Haldane, Haldane+t3, QWZ).

Units: atomic units (hbar = 1, e = 1, m_e = 1, electron charge q = -1).
Field convention:
    E_pm(t) = E0 * env(t) * (cos(w0 t), helicity * sin(w0 t)),  helicity = +/-1
    dA/dt = -E(t),  k(t) = k0 - q A(t) = k0 + A(t).
Positive-frequency circular projection (with J(w) = int J(t) e^{+i w t} dt):
    e_pm = (1, +/-i) / sqrt(2)
    J_pm(w) = e_pm^* . J(w) = (Jx(w) -/+ i Jy(w)) / sqrt(2)
So helicity=+1 drives e_+ at n=1, co-rotating at n=3m+1 (C3) or 4m+1 (C4),
and counter-rotating at n=3m+2 (C3) or 4m+3 (C4).

Topological convention (textbook):
    Omega_v(k) = i (<d_x u_- | d_y u_-> - <d_y u_- | d_x u_->)
               = + (1/2) h . (d_x h x d_y h),   h = d / |d|
    C = (1 / 2pi) int_BZ Omega_v(k) d^2k.
For electron charge q = -1 and J = q <v>:
    sigma_xy(0) = -(1 / 2pi) C  (check sign explicitly in verify_suite).
    J_top(t) = (C / 2pi) (zhat x E(t)) = (-C Ey / 2pi, +C Ex / 2pi).
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from numba import njit

BOHR_PER_ANG = 1.8897261246257702
SQRT3 = 1.7320508075688772


# ---------------------------------------------------------------------------
# Haldane (+ optional t3 + optional C6 gap/bandwidth/eigenstate-preserving warp)
# ---------------------------------------------------------------------------

@njit
def haldane_d_and_grad(kx, ky, a0, t1, t2, M0, phi0, t3, eta_warp, conv_I=False):
    """
    Haldane model on honeycomb lattice (NN distance a0).
    conv_I=False -> Convention II (physical atomic positions delta_j, b_j).
    conv_I=True  -> Convention I (co-located sublattices, unit vectors a1, a2, 0).
    eta_warp != 0 multiplies d(k) by smooth strictly positive C6-symmetric
    lambda(k) = 1 + eta_warp * g(k), where g(k) in [0, 1] and g(Gamma)=g(K)=g(K')=0.
    This leaves |u_-(k)>, Omega_v(k), g_ij(k), C, bulk gap, bandwidth, C6, and I exact.
    """
    d1x = 0.0; d1y = a0
    d2x = -0.5 * SQRT3 * a0; d2y = -0.5 * a0
    d3x = 0.5 * SQRT3 * a0; d3y = -0.5 * a0
    b1x = -SQRT3 * a0; b1y = 0.0
    b2x = 0.5 * SQRT3 * a0; b2y = -1.5 * a0
    b3x = 0.5 * SQRT3 * a0; b3y = 1.5 * a0

    if conv_I:
        # Subtract delta_1 from delta_j so H_AB(k) = -t1*(1 + e^{-i k.a1} + e^{-i k.a2})
        p1 = 0.0
        p2 = kx * (d2x - d1x) + ky * (d2y - d1y)
        p3 = kx * (d3x - d1x) + ky * (d3y - d1y)
        v1x, v1y = 0.0, 0.0
        v2x, v2y = d2x - d1x, d2y - d1y
        v3x, v3y = d3x - d1x, d3y - d1y
    else:
        p1 = kx * d1x + ky * d1y
        p2 = kx * d2x + ky * d2y
        p3 = kx * d3x + ky * d3y
        v1x, v1y = d1x, d1y
        v2x, v2y = d2x, d2y
        v3x, v3y = d3x, d3y

    c1, sn1 = np.cos(p1), np.sin(p1)
    c2, sn2 = np.cos(p2), np.sin(p2)
    c3, sn3 = np.cos(p3), np.sin(p3)

    dx = -t1 * (c1 + c2 + c3)
    dy = t1 * (sn1 + sn2 + sn3)
    ddx_x = t1 * (v1x * sn1 + v2x * sn2 + v3x * sn3)
    ddx_y = t1 * (v1y * sn1 + v2y * sn2 + v3y * sn3)
    ddy_x = t1 * (v1x * c1 + v2x * c2 + v3x * c3)
    ddy_y = t1 * (v1y * c1 + v2y * c2 + v3y * c3)

    if t3 != 0.0:
        # c_j = -2 delta_j (Convention II); in Convention I shift by -delta_1 -> c_j - delta_1
        if conv_I:
            q1 = -3.0 * (kx * d1x + ky * d1y)
            q2 = kx * (-2.0 * d2x - d1x) + ky * (-2.0 * d2y - d1y)
            q3 = kx * (-2.0 * d3x - d1x) + ky * (-2.0 * d3y - d1y)
            w1x, w1y = -3.0 * d1x, -3.0 * d1y
            w2x, w2y = -2.0 * d2x - d1x, -2.0 * d2y - d1y
            w3x, w3y = -2.0 * d3x - d1x, -2.0 * d3y - d1y
        else:
            q1, q2, q3 = -2.0 * p1, -2.0 * p2, -2.0 * p3
            w1x, w1y = -2.0 * d1x, -2.0 * d1y
            w2x, w2y = -2.0 * d2x, -2.0 * d2y
            w3x, w3y = -2.0 * d3x, -2.0 * d3y
        cq1, sq1 = np.cos(q1), np.sin(q1)
        cq2, sq2 = np.cos(q2), np.sin(q2)
        cq3, sq3 = np.cos(q3), np.sin(q3)
        dx -= t3 * (cq1 + cq2 + cq3)
        dy += t3 * (sq1 + sq2 + sq3)
        ddx_x += t3 * (w1x * sq1 + w2x * sq2 + w3x * sq3)
        ddx_y += t3 * (w1y * sq1 + w2y * sq2 + w3y * sq3)
        ddy_x += t3 * (w1x * cq1 + w2x * cq2 + w3x * cq3)
        ddy_y += t3 * (w1y * cq1 + w2y * cq2 + w3y * cq3)

    r1 = kx * b1x + ky * b1y
    r2 = kx * b2x + ky * b2y
    r3 = kx * b3x + ky * b3y
    cr1, sr1 = np.cos(r1), np.sin(r1)
    cr2, sr2 = np.cos(r2), np.sin(r2)
    cr3, sr3 = np.cos(r3), np.sin(r3)

    sf = 2.0 * t2 * np.sin(phi0)
    dz = M0 - sf * (sr1 + sr2 + sr3)
    ddz_x = -sf * (b1x * cr1 + b2x * cr2 + b3x * cr3)
    ddz_y = -sf * (b1y * cr1 + b2y * cr2 + b3y * cr3)

    if eta_warp != 0.0:
        # Smooth C6-symmetric polynomial in f = (1/3) sum cos(k.b_j) in [-1/2, 1]:
        # g(f) = 9 * (1-f)^3 * (f + 1/2) * (f + 1/3)^2 >= 0, vanishing at Gamma (1), K/K' (-1/2), M (-1/3).
        # Preserves exact |u_-(k)>, Omega_v(k), g_ij(k), C, C6, I, and exact direct gap 0.15 for all eta>=0;
        # also preserves exact bandwidth 0.45 for eta in [0, 0.25].
        f = (cr1 + cr2 + cr3) * (1.0 / 3.0)
        df_x = -(b1x * sr1 + b2x * sr2 + b3x * sr3) * (1.0 / 3.0)
        df_y = -(b1y * sr1 + b2y * sr2 + b3y * sr3) * (1.0 / 3.0)
        p1f = 1.0 - f
        p2f = f + 0.5
        p3f = f + (1.0 / 3.0)
        g = 9.0 * (p1f ** 3) * p2f * (p3f ** 2)
        dg_df = 9.0 * (p1f ** 2) * p3f * (
            -3.0 * p2f * p3f + p1f * p3f + 2.0 * p1f * p2f
        )
        lam = 1.0 + eta_warp * g
        dlx = eta_warp * dg_df * df_x
        dly = eta_warp * dg_df * df_y
        ddx_x = dlx * dx + lam * ddx_x
        ddx_y = dly * dx + lam * ddx_y
        ddy_x = dlx * dy + lam * ddy_x
        ddy_y = dly * dy + lam * ddy_y
        ddz_x = dlx * dz + lam * ddz_x
        ddz_y = dly * dz + lam * ddz_y
        dx *= lam
        dy *= lam
        dz *= lam

    return dx, dy, dz, ddx_x, ddy_x, ddz_x, ddx_y, ddy_y, ddz_y


@njit
def _haldane_d_from_trig(
    ck1, sk1, ck2, sk2, ck3, sk3,
    cr1, sr1, cr2, sr2, cr3, sr3,
    ca1, sa1, ca2, sa2, ca3, sa3,
    cb1, sb1, cb2, sb2, cb3, sb3,
    a0, t1, t2, M0, phi0, eta_warp, want_grad
):
    c1 = ck1 * ca1 - sk1 * sa1; sn1 = sk1 * ca1 + ck1 * sa1
    c2 = ck2 * ca2 - sk2 * sa2; sn2 = sk2 * ca2 + ck2 * sa2
    c3 = ck3 * ca3 - sk3 * sa3; sn3 = sk3 * ca3 + ck3 * sa3

    u1 = cr1 * cb1 - sr1 * sb1; v1 = sr1 * cb1 + cr1 * sb1
    u2 = cr2 * cb2 - sr2 * sb2; v2 = sr2 * cb2 + cr2 * sb2
    u3 = cr3 * cb3 - sr3 * sb3; v3 = sr3 * cb3 + cr3 * sb3

    dx = -t1 * (c1 + c2 + c3)
    dy = t1 * (sn1 + sn2 + sn3)
    sf = 2.0 * t2 * np.sin(phi0)
    dz = M0 - sf * (v1 + v2 + v3)

    if want_grad:
        de1x, de1y = 0.0, a0
        de2x, de2y = -0.5 * SQRT3 * a0, -0.5 * a0
        de3x, de3y = 0.5 * SQRT3 * a0, -0.5 * a0
        be1x, be1y = -SQRT3 * a0, 0.0
        be2x, be2y = 0.5 * SQRT3 * a0, -1.5 * a0
        be3x, be3y = 0.5 * SQRT3 * a0, 1.5 * a0
        ddx_x = t1 * (de1x * sn1 + de2x * sn2 + de3x * sn3)
        ddx_y = t1 * (de1y * sn1 + de2y * sn2 + de3y * sn3)
        ddy_x = t1 * (de1x * c1 + de2x * c2 + de3x * c3)
        ddy_y = t1 * (de1y * c1 + de2y * c2 + de3y * c3)
        ddz_x = -sf * (be1x * u1 + be2x * u2 + be3x * u3)
        ddz_y = -sf * (be1y * u1 + be2y * u2 + be3y * u3)
    else:
        ddx_x = ddx_y = ddy_x = ddy_y = ddz_x = ddz_y = 0.0

    if eta_warp != 0.0:
        f = (u1 + u2 + u3) * (1.0 / 3.0)
        p1f = 1.0 - f
        p2f = f + 0.5
        p3f = f + (1.0 / 3.0)
        g = 9.0 * (p1f ** 3) * p2f * (p3f ** 2)
        lam = 1.0 + eta_warp * g
        if want_grad:
            be1x, be1y = -SQRT3 * a0, 0.0
            be2x, be2y = 0.5 * SQRT3 * a0, -1.5 * a0
            be3x, be3y = 0.5 * SQRT3 * a0, 1.5 * a0
            df_x = -(be1x * v1 + be2x * v2 + be3x * v3) * (1.0 / 3.0)
            df_y = -(be1y * v1 + be2y * v2 + be3y * v3) * (1.0 / 3.0)
            dg_df = 9.0 * (p1f ** 2) * p3f * (
                -3.0 * p2f * p3f + p1f * p3f + 2.0 * p1f * p2f
            )
            dlx = eta_warp * dg_df * df_x
            dly = eta_warp * dg_df * df_y
            ddx_x = dlx * dx + lam * ddx_x
            ddx_y = dly * dx + lam * ddx_y
            ddy_x = dlx * dy + lam * ddy_x
            ddy_y = dly * dy + lam * ddy_y
            ddz_x = dlx * dz + lam * ddz_x
            ddz_y = dly * dz + lam * ddz_y
        dx *= lam
        dy *= lam
        dz *= lam

    return dx, dy, dz, ddx_x, ddy_x, ddz_x, ddx_y, ddy_y, ddz_y


@njit
def haldane_geometry(Nk, a0, t1, t2, M0, phi0, t3=0.0, eta_warp=0.0, conv_I=False):
    """
    Returns (C_fhs, C_geom, gap, bandwidth, I_Trg_over_2pi, I_OmTrg_over_4pi2).
    Both C_fhs and C_geom use textbook sign Omega_v = +0.5 * h . (dx h x dy h).
    """
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0
    BZ_area = (2.0 * np.pi) ** 2 / A_cell

    ux = np.empty((Nk, Nk), dtype=np.complex128)
    uy = np.empty((Nk, Nk), dtype=np.complex128)
    sum_Om = 0.0
    sum_Trg = 0.0
    sum_OmTrg = 0.0
    min_r = 1e30
    max_r = 0.0

    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            kx = u1 * G1x + u2 * G2x
            ky = u1 * G1y + u2 * G2y
            dx, dy, dz, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                kx, ky, a0, t1, t2, M0, phi0, t3, eta_warp, conv_I
            )
            r = np.sqrt(dx * dx + dy * dy + dz * dz)
            if r < min_r: min_r = r
            if r > max_r: max_r = r
            hx, hy, hz = dx / r, dy / r, dz / r
            px = hx * dxx + hy * dyx + hz * dzx
            py = hx * dxy + hy * dyy + hz * dzy
            hxx, hyx, hzx = (dxx - px * hx) / r, (dyx - px * hy) / r, (dzx - px * hz) / r
            hxy, hyy, hzy = (dxy - py * hx) / r, (dyy - py * hy) / r, (dzy - py * hz) / r
            cx = hyx * hzy - hzx * hyy
            cy = hzx * hxy - hxx * hzy
            cz = hxx * hyy - hyx * hxy
            Om = 0.5 * (hx * cx + hy * cy + hz * cz)
            Trg = 0.25 * (hxx * hxx + hyx * hyx + hzx * hzx + hxy * hxy + hyy * hyy + hzy * hzy)
            sum_Om += Om
            sum_Trg += Trg
            sum_OmTrg += Om * Trg

            if dz >= 0.0:
                ca = -(dx - 1j * dy)
                cb = dz + r
            else:
                ca = r - dz
                cb = -(dx + 1j * dy)
            nrm = np.sqrt((ca.real**2 + ca.imag**2) + (cb.real**2 + cb.imag**2))
            ux[i, j] = ca / nrm
            uy[i, j] = cb / nrm

    if conv_I:
        ph1 = 1.0 + 0j
        ph2 = 1.0 + 0j
    else:
        ph1 = np.exp(-1j * (G1y * a0))
        ph2 = np.exp(-1j * (G2y * a0))

    tot_ang = 0.0
    for i in range(Nk):
        inext = (i + 1) % Nk
        tw_i = ph1 if i == Nk - 1 else 1.0 + 0j
        for j in range(Nk):
            jnext = (j + 1) % Nk
            tw_j = ph2 if j == Nk - 1 else 1.0 + 0j
            u00x, u00y = ux[i, j], uy[i, j]
            u10x, u10y = ux[inext, j], tw_i * uy[inext, j]
            u01x, u01y = ux[i, jnext], tw_j * uy[i, jnext]
            u11x, u11y = ux[inext, jnext], tw_i * tw_j * uy[inext, jnext]
            L1 = np.conj(u00x) * u10x + np.conj(u00y) * u10y
            L2 = np.conj(u10x) * u11x + np.conj(u10y) * u11y
            L3 = np.conj(u11x) * u01x + np.conj(u11y) * u01y
            L4 = np.conj(u01x) * u00x + np.conj(u01y) * u00y
            tot_ang += np.angle(L1 * L2 * L3 * L4)

    # Minus sign so FHS matches +int (1/2pi) Omega_v d^2k
    C_fhs = -tot_ang / (2.0 * np.pi)
    w_BZ = BZ_area / (Nk * Nk)
    C_geom = sum_Om * w_BZ / (2.0 * np.pi)
    I_Trg = sum_Trg * w_BZ / (2.0 * np.pi)
    I_OmTrg = sum_OmTrg * w_BZ / ((2.0 * np.pi) ** 2)
    return C_fhs, C_geom, 2.0 * min_r, 2.0 * max_r, I_Trg, I_OmTrg


@njit
def simulate_haldane_convII_fast(
    Nk, Nt, dt, E0, omega0, Nc_fwhm, helicity,
    a0, t1, t2, M0, phi0, eta_warp, T2, T1,
    t_total, envelope_type
):
    """Fast gauge-invariant Bloch-vector RK4 solver (Convention II, t3=0)."""
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0

    de1x, de1y = 0.0, a0
    de2x, de2y = -0.5 * SQRT3 * a0, -0.5 * a0
    de3x, de3y = 0.5 * SQRT3 * a0, -0.5 * a0
    be1x, be1y = -SQRT3 * a0, 0.0
    be2x, be2y = 0.5 * SQRT3 * a0, -1.5 * a0
    be3x, be3y = 0.5 * SQRT3 * a0, 1.5 * a0

    M = 2 * Nt + 1
    ts = np.empty(M)
    Exs = np.empty(M)
    Eys = np.empty(M)
    Axs = np.empty(M)
    Ays = np.empty(M)
    T_cyc = 2.0 * np.pi / omega0
    t_start = -0.5 * t_total
    sigma = (Nc_fwhm * T_cyc) / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    for m in range(M):
        t = t_start + 0.5 * m * dt
        ts[m] = t
        if envelope_type == 0:
            env = np.exp(-0.5 * (t / sigma) ** 2)
        elif envelope_type == 1:
            u = (t + 0.5 * t_total) / t_total
            env = np.sin(np.pi * u) ** 2 if (0.0 <= u <= 1.0) else 0.0
        else:
            t_rel = t + 0.5 * t_total
            tr = 4.0 * T_cyc
            env = np.sin(0.5 * np.pi * t_rel / tr) ** 2 if t_rel < tr else 1.0
        Exs[m] = E0 * env * np.cos(omega0 * t)
        Eys[m] = E0 * env * helicity * np.sin(omega0 * t)

    Axs[0] = 0.0
    Ays[0] = 0.0
    h = 0.5 * dt
    for m in range(2 * Nt):
        Axs[m + 1] = Axs[m] - 0.5 * h * (Exs[m] + Exs[m + 1])
        Ays[m + 1] = Ays[m] - 0.5 * h * (Eys[m] + Eys[m + 1])

    ca1 = np.empty(M); sa1 = np.empty(M)
    ca2 = np.empty(M); sa2 = np.empty(M)
    ca3 = np.empty(M); sa3 = np.empty(M)
    cb1 = np.empty(M); sb1 = np.empty(M)
    cb2 = np.empty(M); sb2 = np.empty(M)
    cb3 = np.empty(M); sb3 = np.empty(M)
    for m in range(M):
        ax, ay = Axs[m], Ays[m]
        p = ax * de1x + ay * de1y; ca1[m] = np.cos(p); sa1[m] = np.sin(p)
        p = ax * de2x + ay * de2y; ca2[m] = np.cos(p); sa2[m] = np.sin(p)
        p = ax * de3x + ay * de3y; ca3[m] = np.cos(p); sa3[m] = np.sin(p)
        p = ax * be1x + ay * be1y; cb1[m] = np.cos(p); sb1[m] = np.sin(p)
        p = ax * be2x + ay * be2y; cb2[m] = np.cos(p); sb2[m] = np.sin(p)
        p = ax * be3x + ay * be3y; cb3[m] = np.cos(p); sb3[m] = np.sin(p)

    Jx = np.zeros(Nt)
    Jy = np.zeros(Nt)
    invT2 = 0.0 if T2 <= 0.0 else 1.0 / T2
    invT1 = 0.0 if T1 <= 0.0 else 1.0 / T1
    prefac = -1.0 / (A_cell * Nk * Nk)
    dt_h = 0.5 * dt
    dt_6 = dt / 6.0

    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            k0x = u1 * G1x + u2 * G2x
            k0y = u1 * G1y + u2 * G2y
            p = k0x * de1x + k0y * de1y; ck1 = np.cos(p); sk1 = np.sin(p)
            p = k0x * de2x + k0y * de2y; ck2 = np.cos(p); sk2 = np.sin(p)
            p = k0x * de3x + k0y * de3y; ck3 = np.cos(p); sk3 = np.sin(p)
            p = k0x * be1x + k0y * be1y; cr1 = np.cos(p); sr1 = np.sin(p)
            p = k0x * be2x + k0y * be2y; cr2 = np.cos(p); sr2 = np.sin(p)
            p = k0x * be3x + k0y * be3y; cr3 = np.cos(p); sr3 = np.sin(p)

            dix, diy, diz, _, _, _, _, _, _ = _haldane_d_from_trig(
                ck1, sk1, ck2, sk2, ck3, sk3, cr1, sr1, cr2, sr2, cr3, sr3,
                ca1[0], sa1[0], ca2[0], sa2[0], ca3[0], sa3[0],
                cb1[0], sb1[0], cb2[0], sb2[0], cb3[0], sb3[0],
                a0, t1, t2, M0, phi0, eta_warp, False
            )
            r = np.sqrt(dix * dix + diy * diy + diz * diz)
            sx, sy, sz = -dix / r, -diy / r, -diz / r

            for n in range(Nt):
                m0 = 2 * n
                d0x, d0y, d0z, dxx, dyx, dzx, dxy, dyy, dzy = _haldane_d_from_trig(
                    ck1, sk1, ck2, sk2, ck3, sk3, cr1, sr1, cr2, sr2, cr3, sr3,
                    ca1[m0], sa1[m0], ca2[m0], sa2[m0], ca3[m0], sa3[m0],
                    cb1[m0], sb1[m0], cb2[m0], sb2[m0], cb3[m0], sb3[m0],
                    a0, t1, t2, M0, phi0, eta_warp, True
                )
                Jx[n] += dxx * sx + dyx * sy + dzx * sz
                Jy[n] += dxy * sx + dyy * sy + dzy * sz

                ir0 = 1.0 / np.sqrt(d0x * d0x + d0y * d0y + d0z * d0z)
                hx, hy, hz = d0x * ir0, d0y * ir0, d0z * ir0
                sp = hx * sx + hy * sy + hz * sz
                k1x = 2.0 * (d0y * sz - d0z * sy) - invT2 * (sx - sp * hx) - invT1 * (sp + 1.0) * hx
                k1y = 2.0 * (d0z * sx - d0x * sz) - invT2 * (sy - sp * hy) - invT1 * (sp + 1.0) * hy
                k1z = 2.0 * (d0x * sy - d0y * sx) - invT2 * (sz - sp * hz) - invT1 * (sp + 1.0) * hz

                m1 = m0 + 1
                dmx, dmy, dmz, _, _, _, _, _, _ = _haldane_d_from_trig(
                    ck1, sk1, ck2, sk2, ck3, sk3, cr1, sr1, cr2, sr2, cr3, sr3,
                    ca1[m1], sa1[m1], ca2[m1], sa2[m1], ca3[m1], sa3[m1],
                    cb1[m1], sb1[m1], cb2[m1], sb2[m1], cb3[m1], sb3[m1],
                    a0, t1, t2, M0, phi0, eta_warp, False
                )
                irm = 1.0 / np.sqrt(dmx * dmx + dmy * dmy + dmz * dmz)
                hmx, hmy, hmz = dmx * irm, dmy * irm, dmz * irm
                tx, ty, tz = sx + dt_h * k1x, sy + dt_h * k1y, sz + dt_h * k1z
                sp = hmx * tx + hmy * ty + hmz * tz
                k2x = 2.0 * (dmy * tz - dmz * ty) - invT2 * (tx - sp * hmx) - invT1 * (sp + 1.0) * hmx
                k2y = 2.0 * (dmz * tx - dmx * tz) - invT2 * (ty - sp * hmy) - invT1 * (sp + 1.0) * hmy
                k2z = 2.0 * (dmx * ty - dmy * tx) - invT2 * (tz - sp * hmz) - invT1 * (sp + 1.0) * hmz

                tx, ty, tz = sx + dt_h * k2x, sy + dt_h * k2y, sz + dt_h * k2z
                sp = hmx * tx + hmy * ty + hmz * tz
                k3x = 2.0 * (dmy * tz - dmz * ty) - invT2 * (tx - sp * hmx) - invT1 * (sp + 1.0) * hmx
                k3y = 2.0 * (dmz * tx - dmx * tz) - invT2 * (ty - sp * hmy) - invT1 * (sp + 1.0) * hmy
                k3z = 2.0 * (dmx * ty - dmy * tx) - invT2 * (tz - sp * hmz) - invT1 * (sp + 1.0) * hmz

                m2 = m0 + 2
                dex, dey, dez, _, _, _, _, _, _ = _haldane_d_from_trig(
                    ck1, sk1, ck2, sk2, ck3, sk3, cr1, sr1, cr2, sr2, cr3, sr3,
                    ca1[m2], sa1[m2], ca2[m2], sa2[m2], ca3[m2], sa3[m2],
                    cb1[m2], sb1[m2], cb2[m2], sb2[m2], cb3[m2], sb3[m2],
                    a0, t1, t2, M0, phi0, eta_warp, False
                )
                ire = 1.0 / np.sqrt(dex * dex + dey * dey + dez * dez)
                hex_, hey, hez = dex * ire, dey * ire, dez * ire
                tx, ty, tz = sx + dt * k3x, sy + dt * k3y, sz + dt * k3z
                sp = hex_ * tx + hey * ty + hez * tz
                k4x = 2.0 * (dey * tz - dez * ty) - invT2 * (tx - sp * hex_) - invT1 * (sp + 1.0) * hex_
                k4y = 2.0 * (dez * tx - dex * tz) - invT2 * (ty - sp * hey) - invT1 * (sp + 1.0) * hey
                k4z = 2.0 * (dex * ty - dey * tx) - invT2 * (tz - sp * hez) - invT1 * (sp + 1.0) * hez

                sx += dt_6 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                sy += dt_6 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                sz += dt_6 * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)

    for n in range(Nt):
        Jx[n] *= prefac
        Jy[n] *= prefac
    t_out = np.empty(Nt)
    Ex_out = np.empty(Nt)
    Ey_out = np.empty(Nt)
    for n in range(Nt):
        t_out[n] = ts[2 * n]
        Ex_out[n] = Exs[2 * n]
        Ey_out[n] = Eys[2 * n]
    return t_out, Ex_out, Ey_out, Jx, Jy


@njit
def simulate_haldane_general(
    Nk, Nt, dt, E0, omega0, Nc_fwhm, helicity,
    a0, t1, t2, M0, phi0, t3, eta_warp, T2, T1,
    t_total, envelope_type, conv_I=False
):
    """General gauge-invariant Bloch-vector RK4 solver supporting t3 != 0 and conv_I."""
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0

    M = 2 * Nt + 1
    ts = np.empty(M)
    Exs = np.empty(M)
    Eys = np.empty(M)
    Axs = np.empty(M)
    Ays = np.empty(M)
    T_cyc = 2.0 * np.pi / omega0
    t_start = -0.5 * t_total
    sigma = (Nc_fwhm * T_cyc) / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    for m in range(M):
        t = t_start + 0.5 * m * dt
        ts[m] = t
        if envelope_type == 0:
            env = np.exp(-0.5 * (t / sigma) ** 2)
        elif envelope_type == 1:
            u = (t + 0.5 * t_total) / t_total
            env = np.sin(np.pi * u) ** 2 if (0.0 <= u <= 1.0) else 0.0
        else:
            t_rel = t + 0.5 * t_total
            tr = 4.0 * T_cyc
            env = np.sin(0.5 * np.pi * t_rel / tr) ** 2 if t_rel < tr else 1.0
        Exs[m] = E0 * env * np.cos(omega0 * t)
        Eys[m] = E0 * env * helicity * np.sin(omega0 * t)

    Axs[0] = 0.0
    Ays[0] = 0.0
    h = 0.5 * dt
    for m in range(2 * Nt):
        Axs[m + 1] = Axs[m] - 0.5 * h * (Exs[m] + Exs[m + 1])
        Ays[m + 1] = Ays[m] - 0.5 * h * (Eys[m] + Eys[m + 1])

    Jx = np.zeros(Nt)
    Jy = np.zeros(Nt)
    invT2 = 0.0 if T2 <= 0.0 else 1.0 / T2
    invT1 = 0.0 if T1 <= 0.0 else 1.0 / T1
    prefac = -1.0 / (A_cell * Nk * Nk)
    dt_h = 0.5 * dt
    dt_6 = dt / 6.0

    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            k0x = u1 * G1x + u2 * G2x
            k0y = u1 * G1y + u2 * G2y
            dix, diy, diz, _, _, _, _, _, _ = haldane_d_and_grad(
                k0x, k0y, a0, t1, t2, M0, phi0, t3, eta_warp, conv_I
            )
            r = np.sqrt(dix * dix + diy * diy + diz * diz)
            sx, sy, sz = -dix / r, -diy / r, -diz / r

            for n in range(Nt):
                m0 = 2 * n
                d0x, d0y, d0z, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                    k0x + Axs[m0], k0y + Ays[m0], a0, t1, t2, M0, phi0, t3, eta_warp, conv_I
                )
                Jx[n] += dxx * sx + dyx * sy + dzx * sz
                Jy[n] += dxy * sx + dyy * sy + dzy * sz

                ir0 = 1.0 / np.sqrt(d0x * d0x + d0y * d0y + d0z * d0z)
                hx, hy, hz = d0x * ir0, d0y * ir0, d0z * ir0
                sp = hx * sx + hy * sy + hz * sz
                k1x = 2.0 * (d0y * sz - d0z * sy) - invT2 * (sx - sp * hx) - invT1 * (sp + 1.0) * hx
                k1y = 2.0 * (d0z * sx - d0x * sz) - invT2 * (sy - sp * hy) - invT1 * (sp + 1.0) * hy
                k1z = 2.0 * (d0x * sy - d0y * sx) - invT2 * (sz - sp * hz) - invT1 * (sp + 1.0) * hz

                dmx, dmy, dmz, _, _, _, _, _, _ = haldane_d_and_grad(
                    k0x + Axs[m0 + 1], k0y + Ays[m0 + 1], a0, t1, t2, M0, phi0, t3, eta_warp, conv_I
                )
                irm = 1.0 / np.sqrt(dmx * dmx + dmy * dmy + dmz * dmz)
                hmx, hmy, hmz = dmx * irm, dmy * irm, dmz * irm
                tx, ty, tz = sx + dt_h * k1x, sy + dt_h * k1y, sz + dt_h * k1z
                sp = hmx * tx + hmy * ty + hmz * tz
                k2x = 2.0 * (dmy * tz - dmz * ty) - invT2 * (tx - sp * hmx) - invT1 * (sp + 1.0) * hmx
                k2y = 2.0 * (dmz * tx - dmx * tz) - invT2 * (ty - sp * hmy) - invT1 * (sp + 1.0) * hmy
                k2z = 2.0 * (dmx * ty - dmy * tx) - invT2 * (tz - sp * hmz) - invT1 * (sp + 1.0) * hmz

                tx, ty, tz = sx + dt_h * k2x, sy + dt_h * k2y, sz + dt_h * k2z
                sp = hmx * tx + hmy * ty + hmz * tz
                k3x = 2.0 * (dmy * tz - dmz * ty) - invT2 * (tx - sp * hmx) - invT1 * (sp + 1.0) * hmx
                k3y = 2.0 * (dmz * tx - dmx * tz) - invT2 * (ty - sp * hmy) - invT1 * (sp + 1.0) * hmy
                k3z = 2.0 * (dmx * ty - dmy * tx) - invT2 * (tz - sp * hmz) - invT1 * (sp + 1.0) * hmz

                dex, dey, dez, _, _, _, _, _, _ = haldane_d_and_grad(
                    k0x + Axs[m0 + 2], k0y + Ays[m0 + 2], a0, t1, t2, M0, phi0, t3, eta_warp, conv_I
                )
                ire = 1.0 / np.sqrt(dex * dex + dey * dey + dez * dez)
                hex_, hey, hez = dex * ire, dey * ire, dez * ire
                tx, ty, tz = sx + dt * k3x, sy + dt * k3y, sz + dt * k3z
                sp = hex_ * tx + hey * ty + hez * tz
                k4x = 2.0 * (dey * tz - dez * ty) - invT2 * (tx - sp * hex_) - invT1 * (sp + 1.0) * hex_
                k4y = 2.0 * (dez * tx - dex * tz) - invT2 * (ty - sp * hey) - invT1 * (sp + 1.0) * hey
                k4z = 2.0 * (dex * ty - dey * tx) - invT2 * (tz - sp * hez) - invT1 * (sp + 1.0) * hez

                sx += dt_6 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                sy += dt_6 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                sz += dt_6 * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)

    for n in range(Nt):
        Jx[n] *= prefac
        Jy[n] *= prefac
    t_out = np.empty(Nt)
    for n in range(Nt):
        t_out[n] = ts[2 * n]
    return t_out, Jx, Jy


# ---------------------------------------------------------------------------
# Independent solver 2: Exact SU(2) unitary propagator + variational dk s
# (verifies exact nonperturbative decomposition J = (C/2pi)(zhat x E) + J_dyn)
# ---------------------------------------------------------------------------

@njit
def simulate_haldane_unitary_decomp(Nk, Nt, dt, E0, omega0, helicity, a0, t1, t2, M0, phi0, eta_warp=0.0):
    """
    Integrates the coupled unitary Bloch + variational k-derivative ODEs:
        ds/dt     = 2 d x s
        d(s_x)/dt = 2 d_x x s + 2 d x s_x
        d(s_y)/dt = 2 d_y x s + 2 d x s_y
    with RK4 (eliminating finite-difference error in grad_k s completely!).
    Verifies exact conservation of C(t) and exact identity:
        J_exact(t) = (C / 2pi) (zhat x E(t)) + J_dyn(t)
    using a sin^2 pulse over t in [0, Nt*dt].
    """
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0
    BZ_area = (2.0 * np.pi) ** 2 / A_cell
    t_total = Nt * dt

    M = 2 * Nt + 1
    Exs = np.empty(M); Eys = np.empty(M)
    Axs = np.empty(M); Ays = np.empty(M)
    for m in range(M):
        t = 0.5 * m * dt
        env = np.sin(np.pi * t / t_total) ** 2
        Exs[m] = E0 * env * np.cos(omega0 * t)
        Eys[m] = E0 * env * helicity * np.sin(omega0 * t)
    Axs[0] = 0.0; Ays[0] = 0.0
    h = 0.5 * dt
    for m in range(2 * Nt):
        Axs[m + 1] = Axs[m] - 0.5 * h * (Exs[m] + Exs[m + 1])
        Ays[m + 1] = Ays[m] - 0.5 * h * (Eys[m] + Eys[m + 1])

    Jex_x = np.zeros(Nt); Jex_y = np.zeros(Nt)
    Jtop_x = np.zeros(Nt); Jtop_y = np.zeros(Nt)
    Jdyn_x = np.zeros(Nt); Jdyn_y = np.zeros(Nt)
    Ct = np.zeros(Nt)
    norm_err_max = 0.0

    # We want J_dyn using comoving derivative dt s_tilde = dt s - (q E . grad_k s) = 2 d x s + E . grad_k s!
    # Wait: check sign! k(t) = k0 + A(t), K = k0 + A(t) => s(k0, t) = s_tilde(k0 + A(t), t).
    # dt s = dt s_tilde + dA/dt . grad_K s_tilde = dt s_tilde - E . grad_K s_tilde!
    # So dt s_tilde = dt s + E . grad_k s!
    # And J_mu = -(q/2) int s.(dt s x d_mu s) = +(1/2) int s.(dt s x d_mu s) (for q = -1)!
    # Substitute dt s = dt s_tilde - E_nu d_nu s:
    # J_mu = +(1/2) int s.(dt s_tilde x d_mu s) - (1/2) E_nu int s.(d_nu s x d_mu s).
    # With Omega(t) = -0.5 * s.(d_x s x d_y s):
    #   mu=x, nu=y: -0.5 E_y s.(d_y s x d_x s) = +0.5 E_y s.(d_x s x d_y s) = -E_y Omega(t) -> -C/(2pi) E_y!
    #   mu=y, nu=x: -0.5 E_x s.(d_x s x d_y s) = +E_x Omega(t) -> +C/(2pi) E_x!
    # That is J_top = (C / 2pi) (zhat x E)!
    dt_h = 0.5 * dt
    dt_6 = dt / 6.0
    pref = -1.0 / (A_cell * Nk * Nk)
    pref_s = 0.5 / (A_cell * Nk * Nk)
    pref_c = -0.5 * BZ_area / (Nk * Nk * 2.0 * np.pi)

    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            k0x = u1 * G1x + u2 * G2x
            k0y = u1 * G1y + u2 * G2y
            d0x, d0y, d0z, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                k0x, k0y, a0, t1, t2, M0, phi0, 0.0, eta_warp, False
            )
            r = np.sqrt(d0x * d0x + d0y * d0y + d0z * d0z)
            sx, sy, sz = -d0x / r, -d0y / r, -d0z / r
            # ds/dk_mu = -(dd_mu - (h.dd_mu) h) / r
            hx, hy, hz = d0x / r, d0y / r, d0z / r
            px = hx * dxx + hy * dyx + hz * dzx
            py = hx * dxy + hy * dyy + hz * dzy
            sxx, syx, szx = -(dxx - px * hx) / r, -(dyx - px * hy) / r, -(dzx - px * hz) / r
            sxy, syy, szy = -(dxy - py * hx) / r, -(dyy - py * hy) / r, -(dzy - py * hz) / r

            for n in range(Nt):
                m0 = 2 * n
                d0x, d0y, d0z, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                    k0x + Axs[m0], k0y + Ays[m0], a0, t1, t2, M0, phi0, 0.0, eta_warp, False
                )
                Jex_x[n] += pref * (dxx * sx + dyx * sy + dzx * sz)
                Jex_y[n] += pref * (dxy * sx + dyy * sy + dzy * sz)

                # Instantaneous Chern density
                crx = syx * szy - szx * syy
                cry = szx * sxy - sxx * szy
                crz = sxx * syy - syx * sxy
                Ct[n] += pref_c * (sx * crx + sy * cry + sz * crz)

                # Exact comoving dt s_tilde = 2 d x s + Ex s_x + Ey s_y
                dts_x = 2.0 * (d0y * sz - d0z * sy) + Exs[m0] * sxx + Eys[m0] * sxy
                dts_y = 2.0 * (d0z * sx - d0x * sz) + Exs[m0] * syx + Eys[m0] * syy
                dts_z = 2.0 * (d0x * sy - d0y * sx) + Exs[m0] * szx + Eys[m0] * szy
                Jdyn_x[n] += pref_s * (sx * (dts_y * szx - dts_z * syx) + sy * (dts_z * sxx - dts_x * szx) + sz * (dts_x * syx - dts_y * sxx))
                Jdyn_y[n] += pref_s * (sx * (dts_y * szy - dts_z * syy) + sy * (dts_z * sxy - dts_x * szy) + sz * (dts_x * syy - dts_y * sxy))

                nerr = abs(sx * sx + sy * sy + sz * sz - 1.0)
                if nerr > norm_err_max: norm_err_max = nerr

                # RK4 for (s, s_x, s_y)
                # k1
                k1_sx = 2.0 * (d0y * sz - d0z * sy); k1_sy = 2.0 * (d0z * sx - d0x * sz); k1_sz = 2.0 * (d0x * sy - d0y * sx)
                k1_xx = 2.0 * (dyx * sz - dzx * sy + d0y * szx - d0z * syx)
                k1_yx = 2.0 * (dzx * sx - dxx * sz + d0z * sxx - d0x * szx)
                k1_zx = 2.0 * (dxx * sy - dyx * sx + d0x * syx - d0y * sxx)
                k1_xy = 2.0 * (dyy * sz - dzy * sy + d0y * szy - d0z * syy)
                k1_yy = 2.0 * (dzy * sx - dxy * sz + d0z * sxy - d0x * szy)
                k1_zy = 2.0 * (dxy * sy - dyy * sx + d0x * syy - d0y * sxy)

                dmx, dmy, dmz, dmxx, dmyx, dmzx, dmxy, dmyy, dmzy = haldane_d_and_grad(
                    k0x + Axs[m0 + 1], k0y + Ays[m0 + 1], a0, t1, t2, M0, phi0, 0.0, eta_warp, False
                )
                # k2
                ts_x = sx + dt_h * k1_sx; ts_y = sy + dt_h * k1_sy; ts_z = sz + dt_h * k1_sz
                tx_x = sxx + dt_h * k1_xx; tx_y = syx + dt_h * k1_yx; tx_z = szx + dt_h * k1_zx
                ty_x = sxy + dt_h * k1_xy; ty_y = syy + dt_h * k1_yy; ty_z = szy + dt_h * k1_zy
                k2_sx = 2.0 * (dmy * ts_z - dmz * ts_y); k2_sy = 2.0 * (dmz * ts_x - dmx * ts_z); k2_sz = 2.0 * (dmx * ts_y - dmy * ts_x)
                k2_xx = 2.0 * (dmyx * ts_z - dmzx * ts_y + dmy * tx_z - dmz * tx_y)
                k2_yx = 2.0 * (dmzx * ts_x - dmxx * ts_z + dmz * tx_x - dmx * tx_z)
                k2_zx = 2.0 * (dmxx * ts_y - dmyx * ts_x + dmx * tx_y - dmy * tx_x)
                k2_xy = 2.0 * (dmyy * ts_z - dmzy * ts_y + dmy * ty_z - dmz * ty_y)
                k2_yy = 2.0 * (dmzy * ts_x - dmxy * ts_z + dmz * ty_x - dmx * ty_z)
                k2_zy = 2.0 * (dmxy * ts_y - dmyy * ts_x + dmx * ty_y - dmy * ty_x)

                # k3
                ts_x = sx + dt_h * k2_sx; ts_y = sy + dt_h * k2_sy; ts_z = sz + dt_h * k2_sz
                tx_x = sxx + dt_h * k2_xx; tx_y = syx + dt_h * k2_yx; tx_z = szx + dt_h * k2_zx
                ty_x = sxy + dt_h * k2_xy; ty_y = syy + dt_h * k2_yy; ty_z = szy + dt_h * k2_zy
                k3_sx = 2.0 * (dmy * ts_z - dmz * ts_y); k3_sy = 2.0 * (dmz * ts_x - dmx * ts_z); k3_sz = 2.0 * (dmx * ts_y - dmy * ts_x)
                k3_xx = 2.0 * (dmyx * ts_z - dmzx * ts_y + dmy * tx_z - dmz * tx_y)
                k3_yx = 2.0 * (dmzx * ts_x - dmxx * ts_z + dmz * tx_x - dmx * tx_z)
                k3_zx = 2.0 * (dmxx * ts_y - dmyx * ts_x + dmx * tx_y - dmy * tx_x)
                k3_xy = 2.0 * (dmyy * ts_z - dmzy * ts_y + dmy * ty_z - dmz * ty_y)
                k3_yy = 2.0 * (dmzy * ts_x - dmxy * ts_z + dmz * ty_x - dmx * ty_z)
                k3_zy = 2.0 * (dmxy * ts_y - dmyy * ts_x + dmx * ty_y - dmy * ty_x)

                dex, dey, dez, dexx, deyx, dezx, dexy, deyy, dezy = haldane_d_and_grad(
                    k0x + Axs[m0 + 2], k0y + Ays[m0 + 2], a0, t1, t2, M0, phi0, 0.0, eta_warp, False
                )
                # k4
                ts_x = sx + dt * k3_sx; ts_y = sy + dt * k3_sy; ts_z = sz + dt * k3_sz
                tx_x = sxx + dt * k3_xx; tx_y = syx + dt * k3_yx; tx_z = szx + dt * k3_zx
                ty_x = sxy + dt * k3_xy; ty_y = syy + dt * k3_yy; ty_z = szy + dt * k3_zy
                k4_sx = 2.0 * (dey * ts_z - dez * ts_y); k4_sy = 2.0 * (dez * ts_x - dex * ts_z); k4_sz = 2.0 * (dex * ts_y - dey * ts_x)
                k4_xx = 2.0 * (deyx * ts_z - dezx * ts_y + dey * tx_z - dez * tx_y)
                k4_yx = 2.0 * (dezx * ts_x - dexx * ts_z + dez * tx_x - dex * tx_z)
                k4_zx = 2.0 * (dexx * ts_y - deyx * ts_x + dex * tx_y - dey * tx_x)
                k4_xy = 2.0 * (deyy * ts_z - dezy * ts_y + dey * ty_z - dez * ty_y)
                k4_yy = 2.0 * (dezy * ts_x - dexy * ts_z + dez * ty_x - dex * ty_z)
                k4_zy = 2.0 * (dexy * ts_y - deyy * ts_x + dex * ty_y - dey * ty_x)

                sx += dt_6 * (k1_sx + 2.0 * k2_sx + 2.0 * k3_sx + k4_sx)
                sy += dt_6 * (k1_sy + 2.0 * k2_sy + 2.0 * k3_sy + k4_sy)
                sz += dt_6 * (k1_sz + 2.0 * k2_sz + 2.0 * k3_sz + k4_sz)
                sxx += dt_6 * (k1_xx + 2.0 * k2_xx + 2.0 * k3_xx + k4_xx)
                syx += dt_6 * (k1_yx + 2.0 * k2_yx + 2.0 * k3_yx + k4_yx)
                szx += dt_6 * (k1_zx + 2.0 * k2_zx + 2.0 * k3_zx + k4_zx)
                sxy += dt_6 * (k1_xy + 2.0 * k2_xy + 2.0 * k3_xy + k4_xy)
                syy += dt_6 * (k1_yy + 2.0 * k2_yy + 2.0 * k3_yy + k4_yy)
                szy += dt_6 * (k1_zy + 2.0 * k2_zy + 2.0 * k3_zy + k4_zy)

    C0 = Ct[0]
    for n in range(Nt):
        Jtop_x[n] = -(C0 / (2.0 * np.pi)) * Eys[2 * n]
        Jtop_y[n] = +(C0 / (2.0 * np.pi)) * Exs[2 * n]
    t_out = np.arange(Nt) * dt
    return t_out, Ct, norm_err_max, Jex_x, Jex_y, Jtop_x, Jtop_y, Jdyn_x, Jdyn_y


# ---------------------------------------------------------------------------
# Independent solver 3: Houston-basis SBE with explicit Berry connection
# (two smooth gauge choices to test U(1) gauge invariance explicitly!)
# ---------------------------------------------------------------------------

def _eigen_and_berry_patch(kx, ky, a0, t1, t2, M0, phi0, eta_warp, patch_mode, phase_amp):
    """
    Computes eigenstates |u_->, |u_+>, eigenvalues (-r, +r), velocity matrix elements,
    and Berry connection xi_mn = i <u_m | grad u_n> via analytical differentiation of U(k).
    patch_mode = 0: north-regular gauge (smooth except dz = -r)
    patch_mode = 1: south-regular gauge (smooth except dz = +r)
    If phase_amp != 0, applies an arbitrary smooth U(1) gauge twist:
      |u_-> -> e^{i phase_amp * sin(kx*a0 + 0.7*ky*a0)} |u_->
      |u_+> -> e^{-i phase_amp * cos(0.5*kx*a0 - ky*a0)} |u_+>
    """
    dx, dy, dz, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
        kx, ky, a0, t1, t2, M0, phi0, 0.0, eta_warp, False
    )
    r = np.sqrt(dx * dx + dy * dy + dz * dz)
    # Use helper for U(k)
    def build_u(qx, qy):
        ddx, ddy, ddz, *_ = haldane_d_and_grad(qx, qy, a0, t1, t2, M0, phi0, 0.0, eta_warp, False)
        rr = np.sqrt(ddx * ddx + ddy * ddy + ddz * ddz)
        if patch_mode == 0:
            # smooth where ddz > -rr
            a_m = -(ddx - 1j * ddy); b_m = ddz + rr
            a_p = ddz + rr;          b_p = ddx + 1j * ddy
        else:
            # smooth where ddz < +rr
            a_m = rr - ddz;          b_m = -(ddx + 1j * ddy)
            a_p = ddx - 1j * ddy;    b_p = rr - ddz
        nm = np.sqrt(abs(a_m)**2 + abs(b_m)**2)
        np_ = np.sqrt(abs(a_p)**2 + abs(b_p)**2)
        um = np.array([a_m / nm, b_m / nm], dtype=np.complex128)
        up = np.array([a_p / np_, b_p / np_], dtype=np.complex128)
        if phase_amp != 0.0:
            um *= np.exp(1j * phase_amp * np.sin(qx * a0 + 0.7 * qy * a0))
            up *= np.exp(-1j * phase_amp * np.cos(0.5 * qx * a0 - qy * a0))
        return np.column_stack([um, up])

    U = build_u(kx, ky)
    dk = 1e-6
    dUx = (build_u(kx + dk, ky) - build_u(kx - dk, ky)) / (2.0 * dk)
    dUy = (build_u(kx, ky + dk) - build_u(kx, ky - dk)) / (2.0 * dk)
    xix = 1j * (U.conj().T @ dUx)
    xiy = 1j * (U.conj().T @ dUy)
    # Velocity matrices in eigenbasis
    vx_s = np.array([[dzx, dxx - 1j * dyx], [dxx + 1j * dyx, -dzx]], dtype=np.complex128)
    vy_s = np.array([[dzy, dxy - 1j * dyy], [dxy + 1j * dyy, -dzy]], dtype=np.complex128)
    vx = U.conj().T @ vx_s @ U
    vy = U.conj().T @ vy_s @ U
    return r, xix, xiy, vx, vy


def simulate_haldane_houston_sbe(Nk, Nt, dt, E0, omega0, Nc_fwhm, helicity,
                                a0, t1, t2, M0, phi0, eta_warp, T2, t_total,
                                phase_amp=0.0):
    """
    Solves the Houston-basis SBE explicitly using Berry connections xi_mn(k(t)):
      d rho / dt = -i [H_diag(k(t)) + q E(t) . xi(k(t)), rho] - (off-diag rho)/T2
    Note: k(t) = k0 + A(t), q = -1 so H_diag + q E . xi = diag(-r, r) - E . xi!
    Check sign! |psi(t)> = sum_n c_n(t) e^{i...} |u_n(k(t))>.
    i dt |psi> = H |psi> => i (dot c_m + sum_n c_n <u_m | dk/dt . grad u_n>) = E_m c_m.
    Since dk/dt = -E (for q=-1) and <u_m | grad u_n> = -i xi_mn:
    i dot c_m - i E . (-i xi_mn) c_n = E_m c_m => i dot c_m = E_m c_m + E . xi_mn c_n!
    Wait: double check sign! i * (-1) * (-i) = -1, moved to RHS is +1!
    So H_eff = diag(-r, +r) + E(t) . xi(k(t))!
    Selects north or south regular patch automatically per k(t) (two-patch variable gauge,
    identical to Chacon et al. 1807.01616, transformed smoothly whenever switching patch!).
    """
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0

    M = 2 * Nt + 1
    T_cyc = 2.0 * np.pi / omega0
    t_start = -0.5 * t_total
    sigma = (Nc_fwhm * T_cyc) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    ts = t_start + 0.5 * np.arange(M) * dt
    env = np.exp(-0.5 * (ts / sigma) ** 2)
    Exs = E0 * env * np.cos(omega0 * ts)
    Eys = E0 * env * helicity * np.sin(omega0 * ts)
    Axs = np.zeros(M); Ays = np.zeros(M)
    h = 0.5 * dt
    for m in range(2 * Nt):
        Axs[m + 1] = Axs[m] - 0.5 * h * (Exs[m] + Exs[m + 1])
        Ays[m + 1] = Ays[m] - 0.5 * h * (Eys[m] + Eys[m + 1])

    Jx = np.zeros(Nt)
    Jy = np.zeros(Nt)
    invT2 = 0.0 if T2 <= 0.0 else 1.0 / T2
    prefac = -1.0 / (A_cell * Nk * Nk)

    def get_U_local(qx, qy, pmode):
        ddx, ddy, ddz, *_ = haldane_d_and_grad(qx, qy, a0, t1, t2, M0, phi0, 0.0, eta_warp, False)
        rr = np.sqrt(ddx * ddx + ddy * ddy + ddz * ddz)
        if pmode == 0:
            a_m = -(ddx - 1j * ddy); b_m = ddz + rr
            a_p = ddz + rr;          b_p = ddx + 1j * ddy
        else:
            a_m = rr - ddz;          b_m = -(ddx + 1j * ddy)
            a_p = ddx - 1j * ddy;    b_p = rr - ddz
        nm = np.sqrt(abs(a_m)**2 + abs(b_m)**2)
        np_ = np.sqrt(abs(a_p)**2 + abs(b_p)**2)
        um = np.array([a_m / nm, b_m / nm], dtype=np.complex128)
        up = np.array([a_p / np_, b_p / np_], dtype=np.complex128)
        if phase_amp != 0.0:
            um *= np.exp(1j * phase_amp * np.sin(qx * a0 + 0.7 * qy * a0))
            up *= np.exp(-1j * phase_amp * np.cos(0.5 * qx * a0 - qy * a0))
        return np.column_stack([um, up])

    def rhs(rho, qx, qy, Ex, Ey, pmode):
        r, xix, xiy, vx, vy = _eigen_and_berry_patch(qx, qy, a0, t1, t2, M0, phi0, eta_warp, pmode, phase_amp)
        Heff = np.array([[-r, 0.0], [0.0, r]], dtype=np.complex128) + Ex * xix + Ey * xiy
        dr = -1j * (Heff @ rho - rho @ Heff)
        dr[0, 1] -= invT2 * rho[0, 1]
        dr[1, 0] -= invT2 * rho[1, 0]
        return dr, vx, vy

    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            k0x = u1 * G1x + u2 * G2x
            k0y = u1 * G1y + u2 * G2y
            rho = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
            _, _, dz0, *_ = haldane_d_and_grad(k0x, k0y, a0, t1, t2, M0, phi0, 0.0, eta_warp, False)
            pmode = 0 if dz0 >= 0.0 else 1

            for n in range(Nt):
                m0 = 2 * n
                qx0, qy0 = k0x + Axs[m0], k0y + Ays[m0]
                _, _, dzn, *_ = haldane_d_and_grad(qx0, qy0, a0, t1, t2, M0, phi0, 0.0, eta_warp, False)
                new_pmode = 0 if dzn >= 0.0 else 1
                if new_pmode != pmode:
                    U_old = get_U_local(qx0, qy0, pmode)
                    U_new = get_U_local(qx0, qy0, new_pmode)
                    T = U_new.conj().T @ U_old
                    rho = T @ rho @ T.conj().T
                    pmode = new_pmode

                k1, vx, vy = rhs(rho, qx0, qy0, Exs[m0], Eys[m0], pmode)
                Jx[n] += np.trace(vx @ rho).real
                Jy[n] += np.trace(vy @ rho).real

                qxm, qym = k0x + Axs[m0 + 1], k0y + Ays[m0 + 1]
                k2, _, _ = rhs(rho + 0.5 * dt * k1, qxm, qym, Exs[m0 + 1], Eys[m0 + 1], pmode)
                k3, _, _ = rhs(rho + 0.5 * dt * k2, qxm, qym, Exs[m0 + 1], Eys[m0 + 1], pmode)
                qx1, qy1 = k0x + Axs[m0 + 2], k0y + Ays[m0 + 2]
                k4, _, _ = rhs(rho + dt * k3, qx1, qy1, Exs[m0 + 2], Eys[m0 + 2], pmode)
                rho = rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    return ts[::2][:Nt], prefac * Jx, prefac * Jy


# ---------------------------------------------------------------------------
# QWZ Model (square lattice, C4 symmetry, C = 0, +1, -1)
# ---------------------------------------------------------------------------

@njit
def qwz_d_and_grad(kx, ky, a, t, m, eta_warp=0.0):
    cx, sx = np.cos(kx * a), np.sin(kx * a)
    cy, sy = np.cos(ky * a), np.sin(ky * a)
    dx = t * sx
    dy = t * sy
    dz = m - t * (cx + cy)
    ddx_x = t * a * cx; ddx_y = 0.0
    ddy_x = 0.0;        ddy_y = t * a * cy
    ddz_x = t * a * sx; ddz_y = t * a * sy
    if eta_warp != 0.0:
        g = 0.5 * (sx * sx + sy * sy)
        dg_x = a * sx * cx
        dg_y = a * sy * cy
        lam = 1.0 + eta_warp * g
        dlx = eta_warp * dg_x
        dly = eta_warp * dg_y
        ddx_x = dlx * dx + lam * ddx_x
        ddx_y = dly * dx + lam * ddx_y
        ddy_x = dlx * dy + lam * ddy_x
        ddy_y = dly * dy + lam * ddy_y
        ddz_x = dlx * dz + lam * ddz_x
        ddz_y = dly * dz + lam * ddz_y
        dx *= lam
        dy *= lam
        dz *= lam
    return dx, dy, dz, ddx_x, ddy_x, ddz_x, ddx_y, ddy_y, ddz_y


@njit
def qwz_geometry(Nk, a, t, m, eta_warp=0.0):
    dk = 2.0 * np.pi / (a * Nk)
    BZ_area = (2.0 * np.pi / a) ** 2
    ux = np.empty((Nk, Nk), dtype=np.complex128)
    uy = np.empty((Nk, Nk), dtype=np.complex128)
    sum_Om = 0.0
    min_r = 1e30; max_r = 0.0
    for i in range(Nk):
        kx = i * dk
        for j in range(Nk):
            ky = j * dk
            dx, dy, dz, dxx, dyx, dzx, dxy, dyy, dzy = qwz_d_and_grad(kx, ky, a, t, m, eta_warp)
            r = np.sqrt(dx * dx + dy * dy + dz * dz)
            if r < min_r: min_r = r
            if r > max_r: max_r = r
            hx, hy, hz = dx / r, dy / r, dz / r
            px = hx * dxx + hy * dyx + hz * dzx
            py = hx * dxy + hy * dyy + hz * dzy
            hxx, hyx, hzx = (dxx - px * hx) / r, (dyx - px * hy) / r, (dzx - px * hz) / r
            hxy, hyy, hzy = (dxy - py * hx) / r, (dyy - py * hy) / r, (dzy - py * hz) / r
            sum_Om += 0.5 * (hx * (hyx * hzy - hzx * hyy) + hy * (hzx * hxy - hxx * hzy) + hz * (hxx * hyy - hyx * hxy))
            if dz >= 0.0:
                ca = -(dx - 1j * dy); cb = dz + r
            else:
                ca = r - dz; cb = -(dx + 1j * dy)
            nrm = np.sqrt(abs(ca)**2 + abs(cb)**2)
            ux[i, j] = ca / nrm; uy[i, j] = cb / nrm
    tot = 0.0
    for i in range(Nk):
        inext = (i + 1) % Nk
        for j in range(Nk):
            jnext = (j + 1) % Nk
            L1 = np.conj(ux[i, j]) * ux[inext, j] + np.conj(uy[i, j]) * uy[inext, j]
            L2 = np.conj(ux[inext, j]) * ux[inext, jnext] + np.conj(uy[inext, j]) * uy[inext, jnext]
            L3 = np.conj(ux[inext, jnext]) * ux[i, jnext] + np.conj(uy[inext, jnext]) * uy[i, jnext]
            L4 = np.conj(ux[i, jnext]) * ux[i, j] + np.conj(uy[i, jnext]) * uy[i, j]
            tot += np.angle(L1 * L2 * L3 * L4)
    return -tot / (2.0 * np.pi), sum_Om * (BZ_area / (Nk * Nk)) / (2.0 * np.pi), 2.0 * min_r, 2.0 * max_r


@njit
def simulate_qwz_cw(Nk, Nc_ramp, Nc_meas, n_per_cyc, E0, omega0, helicity, a, t, m, eta_warp, T2):
    T_cyc = 2.0 * np.pi / omega0
    dt = T_cyc / n_per_cyc
    Nt_ramp = Nc_ramp * n_per_cyc
    Nt_meas = Nc_meas * n_per_cyc
    Nt = Nt_ramp + Nt_meas
    dk = 2.0 * np.pi / (a * Nk)
    A_cell = a * a
    invT2 = 0.0 if T2 <= 0.0 else 1.0 / T2

    M = 2 * Nt + 1
    Exs = np.empty(M); Eys = np.empty(M)
    Axs = np.empty(M); Ays = np.empty(M)
    t_ramp = Nc_ramp * T_cyc
    for step in range(M):
        tm = 0.5 * step * dt
        env = np.sin(0.5 * np.pi * tm / t_ramp) ** 2 if tm < t_ramp else 1.0
        Exs[step] = E0 * env * np.cos(omega0 * tm)
        Eys[step] = E0 * env * helicity * np.sin(omega0 * tm)
    Axs[0] = 0.0; Ays[0] = 0.0
    h = 0.5 * dt
    for step in range(2 * Nt):
        Axs[step + 1] = Axs[step] - 0.5 * h * (Exs[step] + Exs[step + 1])
        Ays[step + 1] = Ays[step] - 0.5 * h * (Eys[step] + Eys[step + 1])

    Jx = np.zeros(Nt_meas); Jy = np.zeros(Nt_meas)
    pref = -1.0 / (A_cell * Nk * Nk)
    dt_h = 0.5 * dt; dt_6 = dt / 6.0

    for i in range(Nk):
        k0x = i * dk
        for j in range(Nk):
            k0y = j * dk
            dix, diy, diz, _, _, _, _, _, _ = qwz_d_and_grad(k0x, k0y, a, t, m, eta_warp)
            r = np.sqrt(dix * dix + diy * diy + diz * diz)
            sx, sy, sz = -dix / r, -diy / r, -diz / r
            for n in range(Nt):
                m0 = 2 * n
                d0x, d0y, d0z, dxx, dyx, dzx, dxy, dyy, dzy = qwz_d_and_grad(
                    k0x + Axs[m0], k0y + Ays[m0], a, t, m, eta_warp
                )
                if n >= Nt_ramp:
                    idx = n - Nt_ramp
                    Jx[idx] += dxx * sx + dyx * sy + dzx * sz
                    Jy[idx] += dxy * sx + dyy * sy + dzy * sz
                ir0 = 1.0 / np.sqrt(d0x * d0x + d0y * d0y + d0z * d0z)
                hx, hy, hz = d0x * ir0, d0y * ir0, d0z * ir0
                sp = hx * sx + hy * sy + hz * sz
                k1x = 2.0 * (d0y * sz - d0z * sy) - invT2 * (sx - sp * hx)
                k1y = 2.0 * (d0z * sx - d0x * sz) - invT2 * (sy - sp * hy)
                k1z = 2.0 * (d0x * sy - d0y * sx) - invT2 * (sz - sp * hz)

                dmx, dmy, dmz, _, _, _, _, _, _ = qwz_d_and_grad(
                    k0x + Axs[m0 + 1], k0y + Ays[m0 + 1], a, t, m, eta_warp
                )
                irm = 1.0 / np.sqrt(dmx * dmx + dmy * dmy + dmz * dmz)
                hmx, hmy, hmz = dmx * irm, dmy * irm, dmz * irm
                tx, ty, tz = sx + dt_h * k1x, sy + dt_h * k1y, sz + dt_h * k1z
                sp = hmx * tx + hmy * ty + hmz * tz
                k2x = 2.0 * (dmy * tz - dmz * ty) - invT2 * (tx - sp * hmx)
                k2y = 2.0 * (dmz * tx - dmx * tz) - invT2 * (ty - sp * hmy)
                k2z = 2.0 * (dmx * ty - dmy * tx) - invT2 * (tz - sp * hmz)

                tx, ty, tz = sx + dt_h * k2x, sy + dt_h * k2y, sz + dt_h * k2z
                sp = hmx * tx + hmy * ty + hmz * tz
                k3x = 2.0 * (dmy * tz - dmz * ty) - invT2 * (tx - sp * hmx)
                k3y = 2.0 * (dmz * tx - dmx * tz) - invT2 * (ty - sp * hmy)
                k3z = 2.0 * (dmx * ty - dmy * tx) - invT2 * (tz - sp * hmz)

                dex, dey, dez, _, _, _, _, _, _ = qwz_d_and_grad(
                    k0x + Axs[m0 + 2], k0y + Ays[m0 + 2], a, t, m, eta_warp
                )
                ire = 1.0 / np.sqrt(dex * dex + dey * dey + dez * dez)
                hex_, hey, hez = dex * ire, dey * ire, dez * ire
                tx, ty, tz = sx + dt * k3x, sy + dt * k3y, sz + dt * k3z
                sp = hex_ * tx + hey * ty + hez * tz
                k4x = 2.0 * (dey * tz - dez * ty) - invT2 * (tx - sp * hex_)
                k4y = 2.0 * (dez * tx - dex * tz) - invT2 * (ty - sp * hey)
                k4z = 2.0 * (dex * ty - dey * tx) - invT2 * (tz - sp * hez)

                sx += dt_6 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                sy += dt_6 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                sz += dt_6 * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)

    for idx in range(Nt_meas):
        Jx[idx] *= pref
        Jy[idx] *= pref
    t_meas = (np.arange(Nt_meas) + Nt_ramp) * dt
    return t_meas, Jx, Jy


@njit
def simulate_qwz_cw_strang(Nk, Nc_ramp, Nc_meas, n_per_cyc, E0, omega0, helicity, a, t, m, eta_warp, T2):
    """
    Unconditionally stable 2nd-order Strang-splitting QWZ CW solver:
      half-step exponential T2 damping -> exact SU(2) Rodrigues rotation -> half-step T2 damping.
    Guaranteed |s| <= 1 for ALL E0, omega0, eta_warp, dt (zero RK4 overflow!).
    """
    T_cyc = 2.0 * np.pi / omega0
    dt = T_cyc / n_per_cyc
    Nt_ramp = Nc_ramp * n_per_cyc
    Nt_meas = Nc_meas * n_per_cyc
    Nt = Nt_ramp + Nt_meas
    dk = 2.0 * np.pi / (a * Nk)
    A_cell = a * a
    damp_half = 1.0 if T2 <= 0.0 else np.exp(-0.5 * dt / T2)

    Exs = np.empty(Nt + 1); Eys = np.empty(Nt + 1)
    Axs = np.empty(Nt + 1); Ays = np.empty(Nt + 1)
    t_ramp = Nc_ramp * T_cyc
    for step in range(Nt + 1):
        tm = step * dt
        env = np.sin(0.5 * np.pi * tm / t_ramp) ** 2 if tm < t_ramp else 1.0
        Exs[step] = E0 * env * np.cos(omega0 * tm)
        Eys[step] = E0 * env * helicity * np.sin(omega0 * tm)
    Axs[0] = 0.0; Ays[0] = 0.0
    for step in range(Nt):
        Axs[step + 1] = Axs[step] - 0.5 * dt * (Exs[step] + Exs[step + 1])
        Ays[step + 1] = Ays[step] - 0.5 * dt * (Eys[step] + Eys[step + 1])
    Axm = np.empty(Nt); Aym = np.empty(Nt)
    for step in range(Nt):
        Axm[step] = 0.5 * (Axs[step] + Axs[step + 1])
        Aym[step] = 0.5 * (Ays[step] + Ays[step + 1])

    Jx = np.zeros(Nt_meas); Jy = np.zeros(Nt_meas)
    pref = -1.0 / (A_cell * Nk * Nk)
    for i in range(Nk):
        k0x = i * dk
        for j in range(Nk):
            k0y = j * dk
            dix, diy, diz, _, _, _, _, _, _ = qwz_d_and_grad(k0x, k0y, a, t, m, eta_warp)
            r = np.sqrt(dix * dix + diy * diy + diz * diz)
            sx, sy, sz = -dix / r, -diy / r, -diz / r
            for n in range(Nt):
                d0x, d0y, d0z, dxx, dyx, dzx, dxy, dyy, dzy = qwz_d_and_grad(
                    k0x + Axs[n], k0y + Ays[n], a, t, m, eta_warp
                )
                if n >= Nt_ramp:
                    idx = n - Nt_ramp
                    Jx[idx] += dxx * sx + dyx * sy + dzx * sz
                    Jy[idx] += dxy * sx + dyy * sy + dzy * sz
                # Half damping in eigenbasis at midpoint d
                dmx, dmy, dmz, _, _, _, _, _, _ = qwz_d_and_grad(
                    k0x + Axm[n], k0y + Aym[n], a, t, m, eta_warp
                )
                rm = np.sqrt(dmx * dmx + dmy * dmy + dmz * dmz)
                nx, ny, nz = dmx / rm, dmy / rm, dmz / rm
                if damp_half < 1.0:
                    sp = nx * sx + ny * sy + nz * sz
                    sx = sp * nx + damp_half * (sx - sp * nx)
                    sy = sp * ny + damp_half * (sy - sp * ny)
                    sz = sp * nz + damp_half * (sz - sp * nz)
                # Exact Rodrigues rotation by angle th = 2 * rm * dt around n
                th = 2.0 * rm * dt
                ct, st = np.cos(th), np.sin(th)
                ndots = nx * sx + ny * sy + nz * sz
                rx = sx * ct + (ny * sz - nz * sy) * st + nx * ndots * (1.0 - ct)
                ry = sy * ct + (nz * sx - nx * sz) * st + ny * ndots * (1.0 - ct)
                rz = sz * ct + (nx * sy - ny * sx) * st + nz * ndots * (1.0 - ct)
                if damp_half < 1.0:
                    sp = nx * rx + ny * ry + nz * rz
                    sx = sp * nx + damp_half * (rx - sp * nx)
                    sy = sp * ny + damp_half * (ry - sp * ny)
                    sz = sp * nz + damp_half * (rz - sp * nz)
                else:
                    sx, sy, sz = rx, ry, rz

    for idx in range(Nt_meas):
        Jx[idx] *= pref
        Jy[idx] *= pref
    t_meas = (np.arange(Nt_meas) + Nt_ramp) * dt
    return t_meas, Jx, Jy


def harmonic_amplitudes(t, Jx, Jy, omega0, nmax=20, window="blackman"):
    """
    Returns complex circular harmonic amplitudes Jp[n], Jm[n] for n=0..nmax,
    defined by J_pm(nw) = e_pm^* . J(nw) = (Jx(nw) -/+ i Jy(nw)) / sqrt(2),
    normalized as average Fourier coefficient (independent of dt and duration).
    Physical radiated flux in vacuum is S_n^{(sigma)} = (Z0/4) |J_{sigma}[n]|^2.
    """
    if window == "blackman":
        w = np.blackman(len(t))
    elif window == "hann":
        w = np.hanning(len(t))
    else:
        w = np.ones(len(t))
    norm = 1.0 / np.sum(w)
    Jxp = Jx * w
    Jyp = Jy * w
    Jp = np.zeros(nmax + 1, dtype=np.complex128)
    Jm = np.zeros(nmax + 1, dtype=np.complex128)
    for n in range(1, nmax + 1):
        ph = np.exp(1j * n * omega0 * t)
        jxn = np.sum(Jxp * ph) * norm
        jyn = np.sum(Jyp * ph) * norm
        Jp[n] = (jxn - 1j * jyn) / np.sqrt(2.0)
        Jm[n] = (jxn + 1j * jyn) / np.sqrt(2.0)
    return Jp, Jm


def cd_val(a, b):
    return float((a - b) / (a + b)) if (a + b) > 1e-40 else 0.0
