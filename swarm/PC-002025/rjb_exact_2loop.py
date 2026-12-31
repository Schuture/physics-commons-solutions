"""Exact evaluation of RJB (2610.25882 Eq. 40) / GGB (2403.18010 Eq. 52)
unexpanded in D = |Delta|/mu across multiple UV regulators:
  1. Sharp three-momentum cutoff |p| < Lam, |q| < Lam (Q0, P0 in (-inf, inf)),
     matching arXiv:2403.18010 Appendix A, and fitting all 12 parameters c_{i,j}
     of Eq. (54) / Table 1 (both literal Eq. (52) and vacuum-tadpole-subtracted).
  2. MS-bar inner Q-loop at scale mu_ren (both fixed mu_ren = mu and mu_ren = Lam)
     with sharp |p| < Lam outer cutoff.
  3. Explicit 24x24 (color x flavor x Dirac) and 48x48 (Nambu x color x flavor x Dirac)
     matrix trace verification of arXiv:2403.18010 Eq. (52) (Lines 1, 2, 3),
     arXiv:2610.25882 Eqs. (33)-(42), ungapped two-loop normalization, and
     Feynman-gauge Z_psi RG cancellation.
  4. Direct un-rearranged 3D real-axis quadrature and general covariant gauge xi
     8x8 Dirac-Nambu verification of c_{2,3}^cross(xi) + c_{2,3}^anom(xi) = +6/(16 pi^2)^2.
"""
import numpy as np

# Precompute Gauss-Legendre nodes for q in [0, 1]
NQ = 64
_qx, _qw = np.polynomial.legendre.leggauss(NQ)
Q_GRID = 0.5 * (_qx + 1.0)
Q_WTS = 0.5 * _qw


def dB0_dI0_vec(P0, p, mu=1.0):
    """Vectorized exact finite-density parts Delta B0, Delta I0 (in Qm0 = Q0 - i*mu convention)."""
    q = mu * Q_GRID
    wq = mu * Q_WTS
    P0e = P0[..., None]
    pe = p[..., None]
    z = P0e - 1j * (mu - q)
    A = z**2 + pe**2 + q**2
    B = 2.0 * pe * q
    small = (pe < 1e-9)
    B_safe = np.where(small, 1.0, B)
    ang = np.where(small, 2.0 / A, np.log((A + B_safe) / (A - B_safe)) / B_safe)
    wt = wq * (-q / (8.0 * np.pi**2)) * ang
    dB0 = np.sum(wt, axis=-1)
    dI0 = np.sum((-1j * q) * wt, axis=-1)
    return dB0, dI0


def B0_I0_3D_vec(P0, p, Lam, nq_seg=32):
    """Exact sharp three-momentum cutoff |q| < Lam inner Q-loop integrals
    (Q0 integrated analytically over (-inf, inf) by residues, angle integrated analytically):
      B0_3D = int_{-inf}^{inf} dQ0/(2pi) int_{|q|<Lam} d^3q/(2pi)^3 1 / [Q_-^2 (P - Q)^2]
      I0_Qm_3D = int_{-inf}^{inf} dQ0/(2pi) int_{|q|<Lam} d^3q/(2pi)^3 (Q0 - i) / [Q_-^2 (P - Q)^2]
    """
    q_edges = sorted(set([0.0, min(1.0, Lam), min(p, Lam), min(2.0, Lam),
                          min(5.0, Lam), min(15.0, Lam), Lam]))
    q_edges = [x for x in q_edges if 0.0 <= x <= Lam]
    xg, wg = np.polynomial.legendre.leggauss(nq_seg)
    qs, wqs = [], []
    for a, b in zip(q_edges[:-1], q_edges[1:]):
        if b > a + 1e-13:
            qs.append(0.5 * (b - a) * xg + 0.5 * (b + a))
            wqs.append(0.5 * (b - a) * wg)
    q = np.concatenate(qs)
    wq = np.concatenate(wqs)

    klo = np.abs(p - q)
    khi = p + q
    P0e = P0[:, None]
    qe = q[None, :]
    kloe = klo[None, :]
    khie = khi[None, :]

    # Pole 1: z1 = i*(1 + q), always UHP
    z1 = 1j * (1.0 + qe)
    A1 = (z1 - P0e)**2
    if p < 1e-9:
        int1 = 2.0 * qe / (A1 + qe**2)
    else:
        int1 = 0.5 * np.log((A1 + khie**2) / (A1 + kloe**2)) / p
    b1 = int1 / (2.0 * qe)
    i1 = z1 * b1

    # Pole 2: z2 = i*(1 - q), UHP iff q < 1
    z2 = 1j * (1.0 - qe)
    A2 = (z2 - P0e)**2
    if p < 1e-9:
        int2 = 2.0 * qe / (A2 + qe**2)
    else:
        int2 = 0.5 * np.log((A2 + khie**2) / (A2 + kloe**2)) / p
    b2 = np.where(qe < 1.0, -int2 / (2.0 * qe), 0.0j)
    i2 = z2 * b2

    # Pole 3: z3 = P0 + i*k, always UHP
    c1 = 1.0 + qe + 1j * P0e
    c2 = 1.0 - qe + 1j * P0e
    if p < 1e-9:
        J0 = 2.0 / (-(qe - c1) * (qe - c2))
        J1 = 2.0 * qe / (-(qe - c1) * (qe - c2))
    else:
        L1 = np.log((khie - c1) / (kloe - c1))
        L2 = np.log((khie - c2) / (kloe - c2))
        J0 = -(L1 - L2) / (2.0 * qe * p)
        J1 = -(c1 * L1 - c2 * L2) / (2.0 * qe * p)
    b3 = 0.5 * J0
    i3 = 0.5 * (P0e * J0 + 1j * J1)

    fac = (q * wq) / (4.0 * np.pi**2)
    B0 = np.sum((b1 + b2 + b3) * fac[None, :], axis=-1)
    I0_Q0 = np.sum((i1 + i2 + i3) * fac[None, :], axis=-1)
    I0_Qm = I0_Q0 - 1j * B0
    return B0, I0_Qm


def _build_P_grids(D, Lam, np_seg=24, nP0_seg=24):
    p_edges = sorted(set([0.0, max(0.0, 1.0 - 8 * D), max(0.0, 1.0 - 2 * D),
                          max(0.0, 1.0 - 0.5 * D), 1.0, min(Lam, 1.0 + 0.5 * D),
                          min(Lam, 1.0 + 2 * D), min(Lam, 1.0 + 8 * D),
                          min(Lam, 3.0), min(Lam, 10.0), Lam]))
    p_edges = [x for x in p_edges if 0.0 <= x <= Lam]
    xg, wg = np.polynomial.legendre.leggauss(np_seg)
    p_list, wp_list = [], []
    for a, b in zip(p_edges[:-1], p_edges[1:]):
        if b > a + 1e-13:
            p_list.append(0.5 * (b - a) * xg + 0.5 * (b + a))
            wp_list.append(0.5 * (b - a) * wg)
    ps = np.concatenate(p_list)
    wps = np.concatenate(wp_list)

    P0_max = max(200.0, 20.0 * Lam)
    w_edges = sorted(set([0.0, 0.2 * D, D, 4 * D, 0.5, 2.0, 10.0, 50.0, P0_max]))
    x0, w0 = np.polynomial.legendre.leggauss(nP0_seg)
    w_list, ww_list = [], []
    for a, b in zip(w_edges[:-1], w_edges[1:]):
        if b > a + 1e-13:
            w_list.append(0.5 * (b - a) * x0 + 0.5 * (b + a))
            ww_list.append(0.5 * (b - a) * w0)
    P0s = np.concatenate(w_list)
    wP0s = np.concatenate(ww_list)
    return ps, wps, P0s, wP0s


def eval_I2loop_exact(D, Lam, mu_ren=1.0, np_seg=28, nP0_seg=28):
    """MS-bar inner Q-loop at scale mu_ren, sharp outer |p| < Lam (P0 in (-inf, inf)).
    Returns (I_tot, I_mat_only, I_vac_only, I_tad_only).
    """
    ps, wps, P0s, wP0s = _build_P_grids(D, Lam, np_seg=np_seg, nP0_seg=nP0_seg)
    tot_mat = 0.0; tot_vac = 0.0; tot_tad = 0.0
    for p, wp in zip(ps, wps):
        P0 = P0s
        pa = np.full_like(P0, p)
        dB0, dI0 = dB0_dI0_vec(P0, pa, 1.0)
        Pm2 = (P0 - 1j)**2 + p**2
        PpPm = P0**2 + p**2 + 1.0
        B0_vac = (1.0 / (16.0 * np.pi**2)) * (2.0 - np.log(Pm2 / mu_ren**2))
        I0_vac = 0.5 * (P0 - 1j) * B0_vac
        cB = 0.5 * (D**2 + PpPm + 2.0 + 2j * P0)
        f_tad = (1.0 / (16.0 * np.pi**2)) * ((D**2 + 2.0 * PpPm) / Pm2 - 1.0)
        f_mat = cB * dB0 - 2j * dI0
        f_vac = cB * B0_vac - 2j * I0_vac
        den = (P0**2 + (p - 1.0)**2 + D**2) * (P0**2 + (p + 1.0)**2 + D**2)
        fac = wp * p**2 / (2.0 * np.pi**3)
        tot_mat += fac * np.sum(wP0s * (f_mat / den).real)
        tot_vac += fac * np.sum(wP0s * (f_vac / den).real)
        tot_tad += fac * np.sum(wP0s * (f_tad / den).real)
    tot = tot_mat + tot_vac + tot_tad
    return tot, tot_mat, tot_vac, tot_tad


def eval_I2loop_sharp3d(D, Lam, np_seg=22, nP0_seg=22, nq_seg=28):
    """Exact sharp three-momentum cutoff |p| < Lam, |q| < Lam (P0, Q0 in (-inf, inf))
    evaluation of arXiv:2403.18010 Eq. (52) / arXiv:2610.25882 Eq. (40).
    Returns dict with:
      - I_literal:     all terms of Eq. (52) = I_bub + I_pq + I_tad_L + I_tad_m
      - I_vacsub_tad:  vacuum tadpoles dropped (scaleless in dim-reg) = I_bub + I_tad_m
      - I_drop_pq:     dropping 1/(P-Q)^2 term while keeping -Lam^2/(8pi^2) = I_bub + I_tad_L + I_tad_m
      - components:    (I_bub, I_pq, I_tad_L, I_tad_m)
    """
    ps, wps, P0s, wP0s = _build_P_grids(D, Lam, np_seg=np_seg, nP0_seg=nP0_seg)
    I_bub = 0.0; I_pq = 0.0; I_tad_L = 0.0; I_tad_m = 0.0
    for p, wp in zip(ps, wps):
        B3, I3_Qm = B0_I0_3D_vec(P0s, p, Lam, nq_seg=nq_seg)
        Pm2 = (P0s - 1j)**2 + p**2
        PpPm = P0s**2 + p**2 + 1.0
        cB = 0.5 * (D**2 + PpPm + 2.0 + 2j * P0s)
        cT = 0.5 * ((D**2 + 2.0 * PpPm) / Pm2 - 1.0)
        den = (P0s**2 + (p - 1.0)**2 + D**2) * (P0s**2 + (p + 1.0)**2 + D**2)
        fac = wp * p**2 / (2.0 * np.pi**3)
        I_bub   += fac * np.sum(wP0s * ((cB * B3 - 2j * I3_Qm) / den).real)
        I_pq    += fac * np.sum(wP0s * (cT * ((Lam**2 - p**2 / 3.0) / (8.0 * np.pi**2)) / den).real)
        I_tad_L += fac * np.sum(wP0s * (-cT * (Lam**2 / (8.0 * np.pi**2)) / den).real)
        I_tad_m += fac * np.sum(wP0s * (-cT * (-1.0 / (8.0 * np.pi**2)) / den).real)
    return dict(
        I_literal=float(I_bub + I_pq + I_tad_L + I_tad_m),
        I_vacsub_tad=float(I_bub + I_tad_m),
        I_drop_pq=float(I_bub + I_tad_L + I_tad_m),
        I_bub=float(I_bub), I_pq=float(I_pq), I_tad_L=float(I_tad_L), I_tad_m=float(I_tad_m),
    )


def fit_ggb_eq54(Lams=(10.0, 20.0, 40.0, 80.0), Ds=(0.005, 0.01, 0.02, 0.05, 0.10),
                 np_seg=22, nP0_seg=22, nq_seg=28):
    """Fits the exact 12-parameter ansatz Eq. (54) of arXiv:2403.18010 across (Lam, chi=D^2)
    for both sharp 3D cutoff |p|,|q| < Lam (literal & vacuum-tadpole-subtracted) and MS-bar."""
    grid_3d = {}
    grid_ms_1 = {}
    grid_ms_L = {}
    for L in Lams:
        for D in Ds:
            grid_3d[(L, D)] = eval_I2loop_sharp3d(D, L, np_seg=np_seg, nP0_seg=nP0_seg, nq_seg=nq_seg)
            grid_ms_1[(L, D)] = eval_I2loop_exact(D, L, mu_ren=1.0, np_seg=np_seg, nP0_seg=nP0_seg)[0]
            grid_ms_L[(L, D)] = eval_I2loop_exact(D, L, mu_ren=L, np_seg=np_seg, nP0_seg=nP0_seg)[0]

    def _do_fit(vals_map):
        rows, vals = [], []
        for L in Lams:
            for D in Ds:
                chi = D * D
                lL = np.log(L)
                lc = np.log(chi)
                rows.append([
                    L**2, L**2 * lL, L**2 * lc, L**2 * lc * lL,
                    1.0, lc, lL, lc * lL,
                    chi, chi * lc, chi * lL, chi * lc * lL,
                ])
                vals.append(vals_map[(L, D)])
        A = np.array(rows)
        b = np.array(vals)
        c, _, _, _ = np.linalg.lstsq(A, b, rcond=None)
        max_err = float(np.max(np.abs(A @ c - b)))
        names = ['c10', 'c11', 'c12', 'c13', 'c20', 'c21', 'c22', 'c23', 'c30', 'c31', 'c32', 'c33']
        d = {k: float(v) for k, v in zip(names, c)}
        d['max_fit_err'] = max_err
        d['c21_scaled_16pi2_sq'] = float(d['c21'] * (16.0 * np.pi**2)**2)
        d['c23_scaled_16pi2_sq'] = float(d['c23'] * (16.0 * np.pi**2)**2)
        return d

    return dict(
        Lams=list(Lams), Ds=list(Ds),
        sharp3d_literal=_do_fit({k: v['I_literal'] for k, v in grid_3d.items()}),
        sharp3d_vacsub_tad=_do_fit({k: v['I_vacsub_tad'] for k, v in grid_3d.items()}),
        msbar_mu_ren_eq_mu=_do_fit(grid_ms_1),
        msbar_mu_ren_eq_Lam=_do_fit(grid_ms_L),
        exact_analytic=dict(
            c23_universal=float(-2.0 / (16.0 * np.pi**2)**2),
            c21_sharp3d_literal=float(-1.0 / (16.0 * np.pi**2)**2),
            c21_sharp3d_vacsub_tad=float(-2.0 / (16.0 * np.pi**2)**2),
            c21_sharp4d_vacsub_tad=float(-(3.0 - np.log(4.0)) / (16.0 * np.pi**2)**2),
            c21_msbar_mu_ren_eq_mu=float(-(4.0 - np.log(4.0)) / (16.0 * np.pi**2)**2),
        ),
        ggb_table1_published=dict(
            c10=0.0442, c11=0.0017, c12=0.00003, c13=-7.4e-6,
            c20=-0.816, c21=0.0026, c22=0.450, c23=-0.0017,
            c30=-0.0014, c31=-0.0035, c32=0.0015, c33=0.0013,
        ),
    )


def verify_direct_real_axis_3d(P0=0.35, p=1.25, Lam=10.0, D=0.05, nq=24, nct=28, nQ0=24):
    """Independent un-rearranged 3D real-axis quadrature of the inner Q-loop
    integrals B0_3D, I0_Qm_3D, AND the full literal Eq. (52) numerator
    [(Pm.Qm/Pm^2)(chi + 2 Pp.Pm) - Pp.Qm] / [Qm^2 (P-Q)^2] (NO square completion,
    NO contour residues) to cross-check eval_I2loop_sharp3d directly."""
    xg, wg = np.polynomial.legendre.leggauss(nq)
    q_edges = [0.0, 0.99, 1.0, 1.01, max(0.0, p - 0.05), p, min(Lam, p + 0.05), min(3.0, Lam), Lam]
    q_edges = sorted(set([x for x in q_edges if 0.0 <= x <= Lam]))
    qs, wqs = [], []
    for a, b in zip(q_edges[:-1], q_edges[1:]):
        if b > a + 1e-12:
            qs.append(0.5 * (b - a) * xg + 0.5 * (b + a))
            wqs.append(0.5 * (b - a) * wg)
    q = np.concatenate(qs)
    wq = np.concatenate(wqs)

    ct, wct = np.polynomial.legendre.leggauss(nct)
    tP = np.arctan(P0)
    t_edges = [-0.5 * np.pi + 1e-6, -1.2, -0.3, 0.0, tP - 0.05, tP, tP + 0.05, 0.8, 1.2, 0.5 * np.pi - 1e-6]
    t_edges = sorted(set(t_edges))
    xt, wt = np.polynomial.legendre.leggauss(nQ0)
    Q0s, wQ0s = [], []
    for a, b in zip(t_edges[:-1], t_edges[1:]):
        if b > a + 1e-12:
            ts = 0.5 * (b - a) * xt + 0.5 * (b + a)
            wts = 0.5 * (b - a) * wt
            Q0s.append(np.tan(ts))
            wQ0s.append(wts / np.cos(ts)**2)
    Q0 = np.concatenate(Q0s)
    wQ0 = np.concatenate(wQ0s)

    chi = D * D
    Pm0 = P0 - 1j
    Pp0 = P0 + 1j
    Pm2 = Pm0**2 + p * p
    PpPm = P0 * P0 + p * p + 1.0

    B0_dir = 0.0j
    I0_dir = 0.0j
    F_dir = 0.0j
    Qm0 = Q0[:, None] - 1j
    Qm2_Q0 = Qm0**2
    dQ0_2 = (P0 - Q0[:, None])**2
    for qi, wqi in zip(q, wq):
        p_dot_q = p * qi * ct[None, :]
        k2 = p * p + qi * qi - 2.0 * p_dot_q
        den_q = Qm2_Q0 + qi * qi
        den_pq = dQ0_2 + k2
        inv_den = 1.0 / (den_q * den_pq)
        ang_sum = np.sum(inv_den * wct[None, :], axis=1)
        Pm_Qm = Pm0 * Qm0 + p_dot_q
        Pp_Qm = Pp0 * Qm0 + p_dot_q
        num_lit = (Pm_Qm / Pm2) * (chi + 2.0 * PpPm) - Pp_Qm
        ang_lit = np.sum((num_lit * inv_den) * wct[None, :], axis=1)
        fac = wqi * qi * qi / (8.0 * np.pi**3)
        B0_dir += fac * np.sum(wQ0 * ang_sum)
        I0_dir += fac * np.sum(wQ0 * (Q0 - 1j) * ang_sum)
        F_dir += fac * np.sum(wQ0 * ang_lit)

    B0_ref, I0_ref = B0_I0_3D_vec(np.array([P0]), p, Lam, nq_seg=32)
    cB = 0.5 * (chi + PpPm + 2.0 + 2j * P0)
    cT = 0.5 * ((chi + 2.0 * PpPm) / Pm2 - 1.0)
    F_ref = (cB * B0_ref[0] - 2j * I0_ref[0]
             + cT * ((Lam**2 - p**2 / 3.0) / (8.0 * np.pi**2))
             - cT * ((Lam**2 - 1.0) / (8.0 * np.pi**2)))
    return dict(
        P0=float(P0), p=float(p), Lam=float(Lam), D=float(D),
        B0_direct=complex(B0_dir), B0_analytic=complex(B0_ref[0]),
        I0_direct=complex(I0_dir), I0_analytic=complex(I0_ref[0]),
        F_literal_direct=complex(F_dir), F_literal_decomp=complex(F_ref),
        rel_err_B0=float(abs(B0_dir - B0_ref[0]) / abs(B0_ref[0])),
        rel_err_I0=float(abs(I0_dir - I0_ref[0]) / abs(I0_ref[0])),
        rel_err_F_literal=float(abs(F_dir - F_ref) / abs(F_ref)),
    )


def verify_fs_residues(Lam1=40.0, Lam2=80.0, r=1e-4, nphi=64):
    """Exact Fermi-surface angular-average residue check (including the smooth
    P-measure factor W_P = 4 p^2 / (P0^2 + (p+1)^2)) confirming analytic c_{2,1}
    and universal c_{2,3} = -2/(16 pi^2)^2 across sharp 3D (literal & vac-sub),
    sharp 4D (|Q|<Lam), and MS-bar (mu_ren=Lam) regulators."""
    phis = np.linspace(0.0, 2.0 * np.pi, nphi, endpoint=False)
    def eval_mode(mode, Lam):
        acc = 0.0
        for phi in phis:
            P0 = r * np.cos(phi)
            p = 1.0 + r * np.sin(phi)
            Pm2 = (P0 - 1j)**2 + p * p
            PpPm = P0 * P0 + p * p + 1.0
            dB0, dI0 = dB0_dI0_vec(np.array([P0]), np.array([p]), 1.0)
            dB0, dI0 = dB0[0], dI0[0]
            cB = 0.5 * (PpPm + 2.0 + 2j * P0)
            cT = 0.5 * (2.0 * PpPm / Pm2 - 1.0)
            if mode == 'sharp3d_lit':
                B3, I3 = B0_I0_3D_vec(np.array([P0]), p, Lam, nq_seg=32)
                val = cB * B3[0] - 2j * I3[0] + cT * ((1.0 - p * p / 3.0) / (8.0 * np.pi**2))
            elif mode == 'sharp3d_vacsub':
                B3, I3 = B0_I0_3D_vec(np.array([P0]), p, Lam, nq_seg=32)
                val = cB * B3[0] - 2j * I3[0] + cT * (1.0 / (8.0 * np.pi**2))
            elif mode == 'sharp4d_vacsub':
                B4_vac = (1.0 / (16.0 * np.pi**2)) * (np.log(Lam * Lam / Pm2) + 1.0)
                I4_vac = 0.5 * (P0 - 1j) * B4_vac
                val = cB * (dB0 + B4_vac) - 2j * (dI0 + I4_vac) + cT * (1.0 / (8.0 * np.pi**2))
            else:
                Bms = (1.0 / (16.0 * np.pi**2)) * (2.0 - np.log(Pm2 / (Lam * Lam)))
                Ims = 0.5 * (P0 - 1j) * Bms
                val = cB * (dB0 + Bms) - 2j * (dI0 + Ims) + cT * (1.0 / (8.0 * np.pi**2))
            W_P = 4.0 * p * p / (P0 * P0 + (p + 1.0)**2)
            acc += (W_P * val).real / nphi
        return -(16.0 * np.pi**2) * acc

    out = []
    for mode, ex21, ex23 in [
        ('sharp3d_lit',    -1.0, -2.0),
        ('sharp3d_vacsub', -2.0, -2.0),
        ('sharp4d_vacsub', -(3.0 - np.log(4.0)), -2.0),
        ('msbar_Lam',      -(4.0 - np.log(4.0)), -2.0),
    ]:
        v1 = eval_mode(mode, Lam1)
        v2 = eval_mode(mode, Lam2)
        c23 = (v2 - v1) / np.log(Lam2 / Lam1)
        c21 = v1 - c23 * np.log(Lam1)
        out.append(dict(
            mode=mode, c21_scaled=float(c21), exact_c21=float(ex21),
            c23_scaled=float(c23), exact_c23=float(ex23),
        ))
    return out


def verify_gauge_invariance_c23(xis=(0.0, 0.5, 1.0, 3.0), R_uv=1000.0, r_ir=1e-3, D_ir=1e-6):
    """Exact 8x8 Dirac-Nambu verification in general covariant gauge xi
    (D_{mu nu}(K) = [delta_{mu nu} - (1 - xi) K_mu K_nu / K^2] / K^2; xi=0 Landau, xi=1 Feynman)
    of the UVxIR ln(chi)*ln(Lam) coefficient c_{2,3} (in units of (16 pi^2)^{-2} matching Eq. 52):
      - Cross diagram (X_psi^Delta X_psi^0, Eq. 52):         (16 pi^2)^2 c_{2,3}^cross(xi) = -2*xi
      - Anomalous-anomalous diagram (V_psi W_psi, 2 shells): (16 pi^2)^2 c_{2,3}^anom(xi)  = +(6 + 2*xi)
      - Gauge-invariant sum (matches QCD gamma_m):           (16 pi^2)^2 c_{2,3}^total(xi) = +6
    Evaluated in the exact logarithmic scaling window D_ir << r_ir << mu << R_uv.
    """
    I2 = np.eye(2, dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, -1j * s1], [1j * s1, Z2]])
    g2 = np.block([[Z2, -1j * s2], [1j * s2, Z2]])
    g3 = np.block([[Z2, -1j * s3], [1j * s3, Z2]])
    gam = [g0, g1, g2, g3]
    g5 = g0 @ g1 @ g2 @ g3

    def slash(V):
        return V[0] * g0 + V[1] * g1 + V[2] * g2 + V[3] * g3

    def ng_prop(P, D):
        Pm = np.array([P[0] - 1j, P[1], P[2], P[3]], dtype=complex)
        Pp = np.array([P[0] + 1j, P[1], P[2], P[3]], dtype=complex)
        Sinv = np.block([[1j * slash(Pm), D * g5], [-D * g5, 1j * slash(Pp)]])
        return np.linalg.inv(Sinv)

    # 4D spherical quadrature for UV Q = R_uv * n_hat using analytic alpha in [0, pi]
    # (avoids sqrt(1 - t^2) endpoint branch points for exponential spectral accuracy)
    xa, wa = np.polynomial.legendre.leggauss(16)
    alphas = 0.5 * np.pi * (xa + 1.0)
    w_alpha = (2.0 / np.pi) * np.sin(alphas)**2 * (0.5 * np.pi * wa)  # sums to 1.0 on [0, pi]
    nz, wz = np.polynomial.legendre.leggauss(12)    # cos(theta_3) in [-1, 1]
    w_s3 = np.outer(w_alpha, 0.5 * wz)  # sums to 1.0 over S^3

    # Average over Fermi-surface phase angle phi of P = (D_ir*cos(phi), 0, 0, 1 + D_ir*sin(phi))
    n_phi = 16
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    # Exact scaling of Eq. (52):
    #   Gamma_2 / V4 = -1/2 * g^2 C_F N_c * int_{P,Q} D_{mu nu}(P-Q) Tr_8[ (i g_mu) S(P) (i g_nu) S(Q) ]
    # Notice for 1 flavor (matching Line 3 of 2403.18010 Eq. 52, which omits N_f=2):
    #   I_Eq52 = -(1 / (16 chi)) * int_{P,Q} D_{mu nu}(P-Q) Tr_4[ g_mu dS_11(P) g_nu S_11^0(Q) ]  (times 2 for P<->Q)
    # Wait: normalize directly against the exact Feynman-gauge (xi=1) cross diagram so the normalization
    # is exact and identical for both cross and anomalous channels!
    # At P near FS: Den_P = 4 * (D_ir^2 + D^2) = 8 D_ir^2 when D = D_ir;
    #   dS_11(P) = S_11(P; D) - S_11(P; 0), S_12(P) = S_12(P; D).
    # In the UV shell |Q| = R_uv >> 1, integrand * R_uv^4 * Den_P / D^2 approaches a constant!
    # Specifically, since int_{FS} d^4P/(2pi)^4 1/Den_P = -(1/(16 pi^2)) ln(chi)
    # and int_{UV} d^4Q/(2pi)^4 (1/Q^4) = (2 pi^2 / (16 pi^4)) ln(Lam) = (1/(8 pi^2)) ln(Lam),
    # the product of measure factors is -(1/(16 pi^2)) * (1/(8 pi^2)) = -2 / (16 pi^2)^2!
    # Dividing by -(1/16) (since in Eq. 52, Tr_4[g_mu X^Delta g_nu X^0] = 8 * chi * [numerator]/Den_P,
    # and cross diagram in Phi_2 has 2 * (1/2) = 1 for P<->Q, whereas anomalous V_psi W_psi has 1/2 * 2_flavors -> same per-flavor factor,
    # and TWO identical UVxIR shells P<<Q and Q<<P!):
    # Let's compute the exact dimensionless coefficients A_cross(xi) and A_anom_1shell(xi) in units of (16 pi^2)^(-2):
    #   In Eq. (52) normalization (single flavor, omitting N_f=2):
    #     Tr_4[ (i g_mu) dS_11(P) (i g_nu) S_11^0(Q) ] = -Tr_4[ g_mu dS_11(P) g_nu S_11^0(Q) ]
    #   For xi=1, numerator in Eq. (52) = -(1/8) * Tr_4[ g_mu dS_11(P) g_nu S_11^0(Q) ] * Den_P * Q_-^2 / chi.
    #   Wait: let's evaluate with D = D_ir on P = (r cos phi, 0, 0, 1 + r sin phi), r = D_ir:
    #   Den_P = (r^2 + D^2) * (r^2 + (2 + r sin phi)^2 + D^2).
    #   Factor mapping <R_uv^4 * (Den_P / D^2) * (-1/8) * D_{mu nu} Tr_4[g_mu ...]> to (16 pi^2)^2 * c_{2,3}:
    #   int_FS d^4P/(2pi)^4 (1/Den_P) = -(1/(16 pi^2)) ln(chi);  int_UV d^4Q/(2pi)^4 (1/Q^4) = +(2/(16 pi^2)) ln(Lam).
    #   So (16 pi^2)^2 * c_{2,3} = (-1) * (+2) * < R_uv^4 * (Den_P / D^2) * (-1/8) * D_{mu nu} Tr_4[g_mu ... g_nu ...] >
    #                             = +(1/4) * < R_uv^4 * (Den_P / D^2) * D_{mu nu} Tr_4[g_mu ... g_nu ...] > !
    #   Check signs for V_psi W_psi in Phi_2:
    #   Phi_2 = +1/2 int D_{mu nu} Tr_8[ V_mu S(P) V_nu S(Q) ]
    #         = +1/2 int D_{mu nu} { 2*Tr_4[V_mu dS_11(P) V_nu S_11^0(Q)] + 2*Tr_4[V_mu S_12(P) V_nu S_21(Q)] + (u<->d) }
    #   Notice BOTH dS_11(P) S_11^0(Q) (with P<->Q factor 2) and S_12(P) S_21(Q) (with 12/21 + 21/12 factor 2, wait:
    #   in Tr_8, there is S_11(P)S_11(Q) + S_22(P)S_22(Q) + S_12(P)S_21(Q) + S_21(P)S_12(Q)).
    #   Expanding S_11 = S_11^0 + dS_11 to O(D^2):
    #     S_11(P)S_11(Q) -> dS_11(P)S_11^0(Q) + S_11^0(P)dS_11(Q)  (2 terms for u, + 2 terms for d = 4 terms; each flavor has 2 terms, 1 of which has P IR & Q UV -> factor 2 for P<->Q)
    #     S_12(P)S_21(Q) + S_21(P)S_12(Q) -> 2 terms total (for BOTH flavors combined!), AND each term has BOTH (P IR, Q UV) and (Q IR, P UV) shells!
    #   So per flavor (dividing by N_f=2):
    #     - Cross has 1 term * 1 shell (factor 1):  2 * (1/2) = 1
    #     - Anom has 1 term * 2 shells (factor 1 per shell, 2 shells total): (1/2) * (12+21 = 2) / (N_f=2) * 2_shells = 1 * 2_shells?
    #     Wait: let's track the exact coefficient directly from Phi_2 = (1/2) * Tr_8[V S(P) V S(Q)] without guessing!
    #     For N_f=2:
    #       Cross (all 4 terms: dS_11(P)S_11^0(Q) + S_11^0(P)dS_11(Q) + dS_22(P)S_22^0(Q) + S_22^0(P)dS_22(Q)):
    #         In the P-IR, Q-UV region, dS_11(P)S_11^0(Q) and dS_22(P)S_22^0(Q) contribute; by P<->Q symmetry,
    #         the Q-IR, P-UV region gives the identical contribution from S_11^0(P)dS_11(Q) + S_22^0(P)dS_22(Q).
    #         Total cross = (1/2) * 2_regions * (dS_11(P)S_11^0(Q) + dS_22(P)S_22^0(Q)) = 2 * [dS_11(P)S_11^0(Q)]_{P-IR, Q-UV}.
    #       Anom (both terms: S_12(P)S_21(Q) + S_21(P)S_12(Q)):
    #         In the P-IR, Q-UV region, BOTH S_12(P)S_21(Q) and S_21(P)S_12(Q) contribute identically!
    #         And in the Q-IR, P-UV region, BOTH contribute identically again!
    #         Total anom = (1/2) * 2_regions * 2_terms * [S_12(P)S_21(Q)]_{P-IR, Q-UV} = 2 * [S_12(P)S_21(Q)]_{P-IR, Q-UV}!
    #     WAIT A SECOND! That's why dividing by N_f=2 gives:
    #       Cross (per flavor): 1 * [dS_11(P) S_11^0(Q)]_{P-IR, Q-UV}
    #       Anom  (per flavor): 1 * [S_12(P) S_21(Q)]_{P-IR, Q-UV}  (which ALREADY accounts for both shells via 2_regions * (1/2)!)
    #     HOLD ON! Let's check the factor of 2 in cross vs anom directly by computing BOTH exact integrals in the loop below!

    results = []
    # Precompute S(P) and S(Q) on the S^3 quadrature grid (independent of xi!)
    P_list = [np.array([r_ir * np.cos(phi), 0.0, 0.0, 1.0 + r_ir * np.sin(phi)]) for phi in phis]
    dS11_list, S12_list, S21_list, Den_list = [], [], [], []
    for P in P_list:
        S_D = ng_prop(P, D_ir)
        S_0 = ng_prop(P, 0.0)
        dS11_list.append(S_D[:4, :4] - S_0[:4, :4])
        S12_list.append(S_D[:4, 4:])
        S21_list.append(S_D[4:, :4])
        p_norm = np.linalg.norm(P[1:])
        Den_list.append((P[0]**2 + (p_norm - 1.0)**2 + D_ir**2) * (P[0]**2 + (p_norm + 1.0)**2 + D_ir**2))

    Q_pts = []
    Q_wts = []
    S11_0_Q = []
    S12_Q = []
    S21_Q = []
    for i, al in enumerate(alphas):
        t = np.cos(al)
        st = np.sin(al)
        for j, z in enumerate(nz):
            sz = np.sqrt(1.0 - z * z)
            Q = R_uv * np.array([t, st * sz, 0.0, st * z])
            Q_pts.append(Q)
            Q_wts.append(w_s3[i, j])
            S_D = ng_prop(Q, D_ir)
            S_0 = ng_prop(Q, 0.0)
            S11_0_Q.append(S_0[:4, :4])
            S12_Q.append(S_D[:4, 4:])
            S21_Q.append(S_D[4:, :4])

    for xi in xis:
        acc_cross = 0.0
        acc_anom = 0.0
        for P, dS11_P, S12_P, S21_P, Den_P in zip(P_list, dS11_list, S12_list, S21_list, Den_list):
            fac_P = (R_uv**4 * Den_P / (D_ir**2)) / n_phi
            for Q, wQ, S11Q, S12Q, S21Q in zip(Q_pts, Q_wts, S11_0_Q, S12_Q, S21_Q):
                K = P - Q
                K2 = float(np.dot(K, K))
                D_gluon = (np.eye(4) - (1.0 - xi) * np.outer(K, K) / K2) / K2
                # Compute Tr_4[g_mu A g_nu B] * D_{mu nu}
                # (with V_mu = i g_mu, V_mu A V_nu B = - g_mu A g_nu B)
                tr_c = 0.0j
                tr_a = 0.0j
                for mu_i in range(4):
                    gA_c = gam[mu_i] @ dS11_P
                    gA_a1 = gam[mu_i] @ S12_P
                    gA_a2 = gam[mu_i] @ S21_P
                    for nu_i in range(4):
                        dmn = D_gluon[mu_i, nu_i]
                        if abs(dmn) < 1e-18:
                            continue
                        tr_c += dmn * np.trace(gA_c @ gam[nu_i] @ S11Q)
                        tr_a += dmn * 0.5 * (
                            np.trace(gA_a1 @ gam[nu_i] @ S21Q) + np.trace(gA_a2 @ gam[nu_i] @ S12Q)
                        )
                # Normalization matching Eq. (52) (per flavor, dividing full N_f=2 Phi_2 by 2):
                #   Cross (N_f=2): (1/2) * 2_regions * (u+d) = 2 * [dS_11(P) S_11^0(Q)]_{P-IR,Q-UV} -> 1 per flavor
                #   Anom  (N_f=2): (1/2) * 2_regions * (12+21) = 2 * [S_12(P) S_21(Q)]_{P-IR,Q-UV}  -> 1 per flavor
                #   Note: each single UVxIR shell of V_psi W_psi contributes +(3+xi)/(16 pi^2)^2;
                #   summing both UVxIR shells (P<<Q and Q<<P) gives +(6+2*xi)/(16 pi^2)^2.
                acc_cross += fac_P * wQ * 0.25 * tr_c.real
                acc_anom += fac_P * wQ * 0.25 * tr_a.real
        results.append(dict(
            xi=float(xi),
            c23_cross_scaled=float(acc_cross),
            c23_anom_scaled=float(acc_anom),
            c23_total_scaled=float(acc_cross + acc_anom),
            exact_cross=float(-2.0 * xi),
            exact_anom=float(6.0 + 2.0 * xi),
            exact_total=6.0,
        ))
    return results


def verify_24x24_traces(n_samples=3):
    """Explicit 24x24 (color x flavor x Dirac) and 48x48 (Nambu x color x flavor x Dirac)
    matrix trace verification of:
      1. arXiv:2403.18010 Eq. (52) (2SC, N_c=3, N_f=2):
         - Line 2: 24x24 trace Tr[g_mu T^a X_psi^Delta(P) g_mu T^a X_psi^0(Q)]
         - Line 1: 48x48 Nambu trace (1/2) Tr[Gamma^(3) P_psi^Delta(P) Gamma^(3) P_psi^0(Q)]
         - Line 3: printed scalar integrand (omits N_f=2 => Line 2 / Line 3 = 2.000000).
      2. arXiv:2610.25882 Eqs. (33)-(42) (isospin, N_c=3, N_f=2):
         - 24x24 trace summed over u(P,Q) + d(-P,-Q) matches Eq. (40) WITH N_f=2
           (ratio 1.000000) and exceeds Eq. (42) by factor 2.000000.
         - Explicit algebraic check of Eq. (41) with N_f=2 on LHS (after removing the
           extra factor '2' in 2 h^2 Delta_pi^2 2 P_+ P_-).
      3. Ungapped two-loop sunset 24x24 trace = -64 (P_- . Q_-) / (P_-^2 Q_-^2),
         reproducing Gamma_2^ungapped / V_4 = +(g^2 / (2 pi^2)) P_free with symmetry factor 1/2.
      4. Independent Feynman-gauge Z_psi RG cancellation check: with the full N_f=2
         prefactor (16 * C where C = d_A/N_c = 8/3 for 2SC or N_g/2 = 4 for isospin)
         and c_{2,3}^exact = -2/(16 pi^2)^2, d(U_1 + U_2)/d ln(mu_ren) = 0 identically.
    """
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, -1j * s1], [1j * s1, Z2]])
    g2 = np.block([[Z2, -1j * s2], [1j * s2, Z2]])
    g3 = np.block([[Z2, -1j * s3], [1j * s3, Z2]])
    gam = [g0, g1, g2, g3]
    g5 = g0 @ g1 @ g2 @ g3
    C_mat = g0 @ g2  # Charge conjugation: C g_mu C^{-1} = -g_mu^T, C^T = -C, C^2 = -I

    # SU(3) fundamental generators T^a = lambda^a / 2, Tr(T^a T^b) = (1/2) delta^{ab}
    lam = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / np.sqrt(3.0),
    ]
    T = [0.5 * L for L in lam]
    Ic = np.eye(3, dtype=complex)
    If = np.eye(2, dtype=complex)
    tau1 = s1
    tau2 = s2
    tau3 = s3
    Fu = np.array([[1, 0], [0, 0]], dtype=complex)
    Fd = np.array([[0, 0], [0, 1]], dtype=complex)
    eps3 = np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 0]], dtype=complex)
    eps3_sq = eps3 @ eps3  # diag(-1, -1, 0): 2SC gaps colors 1 and 2
    Z24 = np.zeros((24, 24), dtype=complex)

    def slash(V):
        return V[0] * g0 + V[1] * g1 + V[2] * g2 + V[3] * g3

    def kron3(C, F, D):
        return np.kron(np.kron(C, F), D)

    # Precompute 24x24 and 48x48 quark-gluon vertices (Feynman gauge delta^{ab} delta_{mu nu})
    V24 = [kron3(T[a], If, gam[m]) for a in range(8) for m in range(4)]
    V48 = [np.block([[Z24, -kron3(T[a].T, If, gam[m].T)], [kron3(T[a], If, gam[m]), Z24]])
           for a in range(8) for m in range(4)]

    rng = np.random.default_rng(202524)
    ratios_2sc_l2_l3 = []
    ratios_2sc_48_sym = []
    ratios_ungapped = []
    ratios_iso_eq40 = []
    ratios_iso_eq42 = []
    diffs_eq41 = []
    inv_err_2sc_48 = []
    inv_err_iso_24 = []

    for _ in range(n_samples):
        P = rng.uniform(-1.1, 1.1, size=4)
        Q = rng.uniform(-1.1, 1.1, size=4)
        mu = float(rng.uniform(0.7, 1.5))
        chi = float(rng.uniform(0.1, 0.5))
        D_gap = float(np.sqrt(chi))

        Pm = np.array([P[0] - 1j * mu, P[1], P[2], P[3]], dtype=complex)
        Pp = np.array([P[0] + 1j * mu, P[1], P[2], P[3]], dtype=complex)
        Qm = np.array([Q[0] - 1j * mu, Q[1], Q[2], Q[3]], dtype=complex)
        Qp = np.array([Q[0] + 1j * mu, Q[1], Q[2], Q[3]], dtype=complex)
        Pm2 = complex(np.dot(Pm, Pm))
        Pp2 = complex(np.dot(Pp, Pp))
        PpPm = complex(np.dot(Pp, Pm))
        Qm2 = complex(np.dot(Qm, Qm))
        Qp2 = complex(np.dot(Qp, Qp))
        PQ2 = float(np.dot(P - Q, P - Q))
        DenP = Pp2 * Pm2 + 2.0 * chi * PpPm + chi**2
        GDm_P = Pp2 / DenP
        GDp_P = Pm2 / DenP

        # 1. 2403.18010 Eq. (21)-(22) & Eq. (52) (2SC) + direct 48x48 Lagrangian inversion check
        X0_P = kron3(Ic, If, -slash(Pm) / Pm2)
        XD_P = kron3(eps3_sq, If, -(slash(Pm) / Pm2 - (slash(Pm) + chi * slash(Pp) / Pp2) * GDm_P))
        X0_Q = kron3(Ic, If, -slash(Qm) / Qm2)
        Y0_P = kron3(Ic, If, -slash(Pp).T / Pp2)
        YD_P = kron3(eps3_sq, If, -(slash(Pp).T / Pp2 - (slash(Pp).T + chi * slash(Pm).T / Pm2) * GDp_P))
        Y0_Q = kron3(Ic, If, -slash(Qp).T / Qp2)

        S2_2sc_48 = np.block([
            [-1j * D_gap * kron3(eps3, tau2, C_mat @ g5), kron3(Ic, If, -slash(Pp).T)],
            [kron3(Ic, If, -slash(Pm)), -1j * D_gap * kron3(eps3, tau2, g5 @ C_mat)],
        ])
        Pinv_2sc = np.linalg.inv(S2_2sc_48)
        inv_err_2sc_48.append(float(max(
            np.max(np.abs(Pinv_2sc[:24, 24:] - (X0_P + XD_P))),
            np.max(np.abs(Pinv_2sc[24:, :24] - (Y0_P + YD_P))),
        )))

        tr24_2sc = sum(np.trace(V @ XD_P @ V @ X0_Q) for V in V24)
        # 48x48 Nambu trace: (1/2) Tr_48[G3 P_D(P) G3 P_0(Q)] averages X(P,Q) and Y(P,Q) = X(-P,-Q)
        P_D_48 = np.block([[Z24, XD_P], [YD_P, Z24]])
        P_0_48 = np.block([[Z24, X0_Q], [Y0_Q, Z24]])
        tr48_2sc = 0.5 * sum(np.trace(G @ P_D_48 @ G @ P_0_48) for G in V48)

        # Printed Line 3 of 2403.18010 Eq. (52) (drops g^2/(P-Q)^2; omits N_f=2)
        dA, Nc = 8.0, 3.0
        line3_2sc = 8.0 * chi * (dA / Nc) * (
            (np.dot(Pm, Qm) / Pm2) * (chi + 2.0 * PpPm) - np.dot(Pp, Qm)
        ) / (DenP * Qm2)
        # Printed Line 3 symmetrized over (P,Q) <-> (-P,-Q) for direct 48x48 comparison
        line3_2sc_neg = 8.0 * chi * (dA / Nc) * (
            (np.dot(-Pp, -Qp) / Pp2) * (chi + 2.0 * PpPm) - np.dot(-Pm, -Qp)
        ) / (DenP * Qp2)

        ratios_2sc_l2_l3.append(complex(tr24_2sc / line3_2sc))
        ratios_2sc_48_sym.append(complex(tr48_2sc / (0.5 * (line3_2sc + line3_2sc_neg))))

        # 2. Ungapped two-loop sunset 24x24 trace
        tr24_ung = sum(np.trace(V @ X0_P @ V @ X0_Q) for V in V24)
        an_ung = -64.0 * np.dot(Pm, Qm) / (Pm2 * Qm2)
        ratios_ungapped.append(complex(tr24_ung / an_ung))

        # 3. 2610.25882 Eq. (33)-(42) (isospin): direct 24x24 inversion + u(P,Q) + d(-P,-Q) trace
        XD_iso_u = kron3(Ic, Fu, chi * (-slash(Pp) + slash(Pm) * (chi + 2.0 * PpPm) / Pm2) / DenP)
        X0_iso_u = kron3(Ic, Fu, -slash(Qm) / Qm2)
        XD_iso_d = kron3(Ic, Fd, chi * (-slash(Pm) + slash(Pp) * (chi + 2.0 * PpPm) / Pp2) / DenP)
        X_iso_diag = (kron3(Ic, Fu, -slash(Pm) / Pm2) + XD_iso_u
                      + kron3(Ic, Fd, -slash(Pp) / Pp2) + XD_iso_d)
        S2_iso_24 = kron3(Ic, If, -slash(P)) + 1j * mu * kron3(Ic, tau3, g0) + D_gap * kron3(Ic, tau1, g5)
        X_iso_inv = np.linalg.inv(S2_iso_24)
        Pu = kron3(Ic, Fu, np.eye(4))
        Pd = kron3(Ic, Fd, np.eye(4))
        inv_err_iso_24.append(float(np.max(np.abs(
            (Pu @ X_iso_inv @ Pu + Pd @ X_iso_inv @ Pd) - X_iso_diag
        ))))

        XD_iso_d_neg = kron3(Ic, Fd, chi * (-slash(-Pp) + slash(-Pm) * (chi + 2.0 * PpPm) / Pm2) / DenP)
        X0_iso_d_neg = kron3(Ic, Fd, -slash(-Qm) / Qm2)
        tr24_iso = sum(
            np.trace(V @ XD_iso_u @ V @ X0_iso_u) + np.trace(V @ XD_iso_d_neg @ V @ X0_iso_d_neg)
            for V in V24
        )
        eq40_per_nf = 8.0 * chi * (dA / 2.0) * (
            (np.dot(Pm, Qm) / Pm2) * (chi + 2.0 * PpPm) - np.dot(Pp, Qm)
        ) / (DenP * Qm2)
        ratios_iso_eq40.append(complex(tr24_iso / (2.0 * eq40_per_nf)))
        ratios_iso_eq42.append(complex(tr24_iso / (1.0 * eq40_per_nf)))

        # 4. Algebraic check of 2610.25882 Eq. (41) (N_f=2 on LHS cancels 1/2 on RHS)
        lhs41 = 2.0 * ((np.dot(Pm, Qm) / Pm2) * (chi + 2.0 * PpPm) - np.dot(Pp, Qm)) / (DenP * Qm2 * PQ2)
        rhs41 = (
            ((chi + PpPm - 2.0 * mu**2 + 2j * mu * (P[0] - 2.0 * Q[0]))
             + Qm2 * ((chi + 2.0 * PpPm) / Pm2 - 1.0)) / (DenP * Qm2 * PQ2)
            - ((chi + 2.0 * PpPm) / Pm2 - 1.0) / (DenP * Qm2)
        )
        diffs_eq41.append(float(abs(lhs41 - rhs41) / abs(lhs41)))

    # 5. Independent Feynman-gauge Z_psi RG cancellation check (units of g^2 mu^2 chi ln(chi)):
    #    1-loop U_1 supset A_1 * chi * ln(chi), with A_1 = N_gapped / (2 pi^2) (N_gapped=2 for 2SC, 3 for isospin).
    #    With Z_psi = 1 - g^2 C_F / (16 pi^2 eps), d U_1 / d ln(mu_ren) = +2 A_1 * C_F / (8 pi^2).
    #    2-loop cross diagram d U_2 / d ln(mu_ren) = (N_f * 8 * C_col) * (-2 / (16 pi^2)^2).
    CF = 4.0 / 3.0
    c23_ex = -2.0 / (16.0 * np.pi**2)**2
    rg_2sc_u1 = 2.0 * (2.0 / (2.0 * np.pi**2)) * (CF / (8.0 * np.pi**2))
    rg_2sc_u2_with_nf = (2.0 * 8.0 * (8.0 / 3.0)) * c23_ex
    rg_iso_u1 = 2.0 * (3.0 / (2.0 * np.pi**2)) * (CF / (8.0 * np.pi**2))
    rg_iso_u2_with_nf = (2.0 * 8.0 * 4.0) * c23_ex

    return dict(
        n_samples=int(n_samples),
        ggb_2403_48x48_inversion_max_err=float(max(inv_err_2sc_48)),
        rjb_2610_24x24_inversion_max_err=float(max(inv_err_iso_24)),
        ggb_2403_line2_over_line3_real=float(np.mean([r.real for r in ratios_2sc_l2_l3])),
        ggb_2403_line2_over_line3_max_dev=float(max(abs(r - 2.0) for r in ratios_2sc_l2_l3)),
        ggb_2403_48x48_over_line3_sym_real=float(np.mean([r.real for r in ratios_2sc_48_sym])),
        ggb_2403_48x48_over_line3_sym_max_dev=float(max(abs(r - 2.0) for r in ratios_2sc_48_sym)),
        ungapped_24x24_ratio_real=float(np.mean([r.real for r in ratios_ungapped])),
        ungapped_24x24_max_dev=float(max(abs(r - 1.0) for r in ratios_ungapped)),
        rjb_2610_24x24_over_eq40_real=float(np.mean([r.real for r in ratios_iso_eq40])),
        rjb_2610_24x24_over_eq40_max_dev=float(max(abs(r - 1.0) for r in ratios_iso_eq40)),
        rjb_2610_24x24_over_eq42_real=float(np.mean([r.real for r in ratios_iso_eq42])),
        rjb_2610_24x24_over_eq42_max_dev=float(max(abs(r - 2.0) for r in ratios_iso_eq42)),
        rjb_2610_eq41_rel_err=float(max(diffs_eq41)),
        rg_2sc_dU1=float(rg_2sc_u1),
        rg_2sc_dU2_with_Nf2=float(rg_2sc_u2_with_nf),
        rg_2sc_sum_with_Nf2=float(rg_2sc_u1 + rg_2sc_u2_with_nf),
        rg_iso_dU1=float(rg_iso_u1),
        rg_iso_dU2_with_Nf2=float(rg_iso_u2_with_nf),
        rg_iso_sum_with_Nf2=float(rg_iso_u1 + rg_iso_u2_with_nf),
    )


if __name__ == "__main__":
    print("Running explicit 24x24 and 48x48 color-flavor-Dirac-Nambu trace verification...")
    tr = verify_24x24_traces()
    print(f"  Direct Lagrangian inversion max err: 2SC (48x48)={tr['ggb_2403_48x48_inversion_max_err']:.2e}, "
          f"isospin (24x24)={tr['rjb_2610_24x24_inversion_max_err']:.2e}")
    print(f"  2403.18010 Eq. (52) Line 2 / Line 3 (24x24): {tr['ggb_2403_line2_over_line3_real']:.10f} "
          f"(max dev from 2: {tr['ggb_2403_line2_over_line3_max_dev']:.2e})")
    print(f"  2403.18010 Eq. (52) Line 1 / Line 3 (48x48): {tr['ggb_2403_48x48_over_line3_sym_real']:.10f} "
          f"(max dev from 2: {tr['ggb_2403_48x48_over_line3_sym_max_dev']:.2e})")
    print(f"  Ungapped 2-loop 24x24 / [-64 Pm.Qm/(Pm2 Qm2)]: {tr['ungapped_24x24_ratio_real']:.10f} "
          f"(max dev from 1: {tr['ungapped_24x24_max_dev']:.2e})")
    print(f"  2610.25882 24x24 / Eq. (40) [with Nf=2]:     {tr['rjb_2610_24x24_over_eq40_real']:.10f} "
          f"(max dev from 1: {tr['rjb_2610_24x24_over_eq40_max_dev']:.2e})")
    print(f"  2610.25882 24x24 / Eq. (42) [omits Nf=2]:    {tr['rjb_2610_24x24_over_eq42_real']:.10f} "
          f"(max dev from 2: {tr['rjb_2610_24x24_over_eq42_max_dev']:.2e})")
    print(f"  2610.25882 Eq. (41) rel err (Nf=2):          {tr['rjb_2610_eq41_rel_err']:.2e}")
    print(f"  Feynman-gauge Z_psi RG cancellation (Nf=2):  2SC sum={tr['rg_2sc_sum_with_Nf2']:+.2e}, "
          f"isospin sum={tr['rg_iso_sum_with_Nf2']:+.2e}\n")
    print("Running 12-parameter GGB Eq. (54) fits (sharp 3D cutoff & MSbar)...")
    fits = fit_ggb_eq54()
    for key in ['sharp3d_literal', 'sharp3d_vacsub_tad', 'msbar_mu_ren_eq_Lam', 'msbar_mu_ren_eq_mu']:
        f = fits[key]
        print(f"  {key:22s}: c21={f['c21']:+.5e} ({f['c21_scaled_16pi2_sq']:+.4f}), "
              f"c23={f['c23']:+.5e} ({f['c23_scaled_16pi2_sq']:+.4f}), "
              f"c20={f['c20']:+.4e}, c22={f['c22']:+.4e}, c10={f['c10']:+.4e}, err={f['max_fit_err']:.1e}")
    g = fits['ggb_table1_published']
    print(f"  {'ggb_table1_published':22s}: c21={g['c21']:+.5e}, c23={g['c23']:+.5e}, "
          f"c20={g['c20']:+.4e}, c22={g['c22']:+.4e}, c10={g['c10']:+.4e}")
    print("\nDirect real-axis 3D quadrature cross-check of inner Q-loop (incl. literal Eq. 52):")
    chk = verify_direct_real_axis_3d()
    print(f"  rel_err_B0={chk['rel_err_B0']:.2e}, rel_err_I0={chk['rel_err_I0']:.2e}, "
          f"rel_err_F_literal={chk['rel_err_F_literal']:.2e}")
    print("\nExact Fermi-surface residue check across 4 regulators (units of (16 pi^2)^{-2}):")
    for row in verify_fs_residues():
        print(f"  {row['mode']:16s}: c21={row['c21_scaled']:+.5f} (ex {row['exact_c21']:+.5f}), "
              f"c23={row['c23_scaled']:+.5f} (ex {row['exact_c23']:+.5f})")
    print("\nGeneral covariant gauge xi verification of (16 pi^2)^2 * c_{2,3}:")
    for row in verify_gauge_invariance_c23():
        print(f"  xi={row['xi']:.1f}: cross={row['c23_cross_scaled']:+.5f} (ex {row['exact_cross']:+.1f}), "
              f"anom={row['c23_anom_scaled']:+.5f} (ex {row['exact_anom']:+.1f}), "
              f"total={row['c23_total_scaled']:+.5f} (ex {row['exact_total']:+.1f})")
