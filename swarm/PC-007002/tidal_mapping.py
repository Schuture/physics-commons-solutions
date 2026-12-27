"""Zero-free-parameter two-scale excursion-peak tidal L->E mapping (PC-007002).

Core ingredients:
  1. Exact Musso & Sheth (2012) conditional Gaussian first-crossing walks pinned at
     R_x = R_L against the Verza et al. (2024, arXiv:2401.14451v2) effective moving
     barrier B(sigma) = alpha [1 + (beta/sigma)^gamma] (Eqs. 17-18), rescaled to the
     physical void threshold delta_v via Eqs. (21)-(22).
     Cross-checked against brute-force unweighted Cholesky rejection sampling.
  2. Exact 5-component scale-dependent traceless tidal-shear Gaussian walks s_a(r)
     with Cov(s_a(r1), s_a(r2)) = C(r1, r2) / 5 so E[q^2(r)] = S(r) with exact
     chi^2_5 / 5 Doroshkevich marginal and cross-scale correlation.
  3. Exact Bond & Myers (1996) RK4 homogeneous-ellipsoid ODE with Carlson R_D
     depolarization factors: (a) (d_L, q) -> delta_E shift applied shell-by-shell
     (T2_full5, zero R_env parameter), and (b) orthogonal external shear at R_env = 2 R_L
     evaluated via Gauss-Legendre sphere-ellipsoid intersection (T3_full5_geom & T3_full5).
  4. Exact limiting cases, convergence suite (+1 step beyond), R_scan boundary checks,
     R_env sensitivity, redshift scaling, threshold scaling, and BBKS minimum-shear check.
"""
import argparse
import json
import os
import time
import numpy as np
from numba import njit
from scipy import optimize
import cosmology as cosmo
import verza_data as vd

OUT_DIR = os.path.join(os.path.dirname(__file__), "data")


# ---------- Exact BM96 lookup table for (d_L, q) -> delta_E - delta_E_sph ----------
_DDE_Z0_CACHE = {}

def build_bm96_ddE_table(a0, D0, f0, a_end=1.0, nstep=160, dL_min=-2.5, dL_max=1.5):
    if abs(a_end - 1.0) < 1e-12 and nstep == 160 and dL_min == -2.5 and dL_max == 1.5 and "z0" in _DDE_Z0_CACHE:
        return _DDE_Z0_CACHE["z0"]
    dL_g = np.linspace(dL_min, dL_max, 81)
    q_g = np.linspace(0.0, 1.8, 37)
    ddE_p0 = np.zeros((len(dL_g), len(q_g)))
    dE0_arr = np.zeros(len(dL_g))
    for i, dL in enumerate(dL_g):
        _, _, _, ve0 = cosmo.bm96_evolve(
            dL / 3.0, dL / 3.0, dL / 3.0, a0, D0, f0, cosmo.OM, cosmo.OL, nstep, 1, a_end
        )
        dE0 = 1.0 / ve0 - 1.0
        dE0_arr[i] = dE0
        for j, q in enumerate(q_g):
            if q > 0.0:
                t = q / np.sqrt(3.0)  # p = 0: (t, 0, -t) => q^2 = 3 t^2
                _, _, _, vet = cosmo.bm96_evolve(
                    dL / 3.0 + t, dL / 3.0, dL / 3.0 - t,
                    a0, D0, f0, cosmo.OM, cosmo.OL, nstep, 1, a_end
                )
                ddE_p0[i, j] = (1.0 / vet - 1.0) - dE0
    res = (dL_g, q_g, dE0_arr, ddE_p0)
    if abs(a_end - 1.0) < 1e-12 and nstep == 160 and dL_min == -2.5 and dL_max == 1.5:
        _DDE_Z0_CACHE["z0"] = res
    return res


@njit
def interp_bm96_ddE(dL, q, dL_g, q_g, ddE_tab):
    if q <= 0.0:
        return 0.0
    d_c = min(max(dL, dL_g[0]), dL_g[-1] - 1e-9)
    q_c = min(max(q, q_g[0]), q_g[-1] - 1e-9)
    dd = dL_g[1] - dL_g[0]
    dq = q_g[1] - q_g[0]
    i = int((d_c - dL_g[0]) / dd)
    j = int((q_c - q_g[0]) / dq)
    if i >= dL_g.shape[0] - 1:
        i = dL_g.shape[0] - 2
    if j >= q_g.shape[0] - 1:
        j = q_g.shape[0] - 2
    fd = (d_c - dL_g[i]) / dd
    fq = (q_c - q_g[j]) / dq
    return (
        (1.0 - fd) * (1.0 - fq) * ddE_tab[i, j]
        + fd * (1.0 - fq) * ddE_tab[i + 1, j]
        + (1.0 - fd) * fq * ddE_tab[i, j + 1]
        + fd * fq * ddE_tab[i + 1, j + 1]
    )


@njit
def solve_RE_sph(r_asc, rE_asc, d_E_th, R_scan):
    """Largest Eulerian radius R_E in R_scan where enclosed spherical-top-hat
    overdensity crosses below d_E_th (with linear interpolation).
    Returns 0.0 if never below d_E_th.
    """
    nr = r_asc.shape[0]
    nR = R_scan.shape[0]
    prev_d = 1e9
    for ir in range(nR - 1, -1, -1):
        RE = R_scan[ir]
        s3 = 0.0
        pq = 0.0
        prE = 0.0
        for k in range(nr):
            q = r_asc[k]
            rE = rE_asc[k]
            if prE <= RE and rE <= RE:
                s3 += q**3 - pq**3
            elif prE <= RE and rE > RE:
                qc = pq + (RE - prE) / (rE - prE) * (q - pq)
                s3 += qc**3 - pq**3
            elif prE > RE and rE <= RE:
                qc = pq + (prE - RE) / (prE - rE) * (q - pq)
                s3 += q**3 - qc**3
            pq = q
            prE = rE
        d = s3 / (RE**3) - 1.0
        if d < d_E_th:
            if ir < nR - 1 and prev_d > d:
                return R_scan[ir] + (d_E_th - d) / (prev_d - d) * (R_scan[ir + 1] - R_scan[ir])
            return RE
        prev_d = d
    return 0.0


@njit
def solve_RE_ell_scaled(rs_sub, rE_sub, f1, f2, f3, d_E_th, R_scan, nx2, ny2, nz2, wang, tab_f):
    cosmo.build_ellip_frac_table(f1, f2, f3, nx2, ny2, nz2, wang, tab_f)
    nR = R_scan.shape[0]
    prev_d = 1e9
    for ir in range(nR - 1, -1, -1):
        dd = cosmo.compute_mass_in_sphere_scaled(R_scan[ir], rs_sub, rE_sub, f1, f2, f3, nx2, ny2, nz2, wang, tab_f)
        if dd < d_E_th:
            if ir < nR - 1 and prev_d > dd:
                return R_scan[ir] + (d_E_th - dd) / (prev_d - dd) * (R_scan[ir + 1] - R_scan[ir])
            return R_scan[ir]
        prev_d = dd
    return 0.0


@njit
def eval_batch_models(walks, s5_walks, r_asc, Rm, dv_in, dv_z, d_E_th, C_sph, eta_sph,
                      c_r, sig_m, sig_o, t_unit, R_scan, ms_idx, rs_sub,
                      dL_g, q_g, ddE_tab, a0, D0, f0, Om, OL, a_end,
                      nx2, ny2, nz2, wang, do_T3=1, nstep_ext=80, all_models=1):
    """Evaluate all tidal mapping variants on a batch of nw walks."""
    nw = walks.shape[0]
    nr = r_asc.shape[0]
    ns = ms_idx.shape[0]
    o_T1 = np.empty(nw)
    o_T2b = np.empty(nw)
    o_T2p = np.empty(nw)
    o_T2f = np.empty(nw)
    o_T3n = np.empty(nw)
    o_T3g = np.empty(nw)
    o_T3p = np.empty(nw)
    o_T3f = np.empty(nw)

    rE_mono = np.empty(nr)
    dE_mono = np.empty(nr)
    rE_t2p = np.empty(nr)
    rE_t2f = np.empty(nr)
    rm_sub = np.empty(ns)
    rp_sub = np.empty(ns)
    rf_sub = np.empty(ns)
    tab_f = np.empty(24)
    nt = t_unit.shape[0]

    for j in range(nw):
        for k in range(nr):
            arg = 1.0 - walks[j, k] / C_sph
            if arg < 0.02:
                arg = 0.02
            rE_mono[k] = r_asc[k] * (arg**(C_sph / 3.0))
            dE_mono[k] = arg**(-C_sph) - 1.0
        o_T1[j] = solve_RE_sph(r_asc, rE_mono, d_E_th, R_scan)

        tj = t_unit[j % nt]
        q_L = sig_m * np.sqrt(1.5 * (tj[0] * tj[0] + tj[1] * tj[1] + tj[2] * tj[2]))
        dd_bulk = interp_bm96_ddE(dv_z, q_L, dL_g, q_g, ddE_tab)
        o_T2b[j] = Rm * eta_sph * ((1.0 + dd_bulk / max(1.0 + d_E_th, 0.05))**(-1.0 / 3.0))

        for k in range(nr):
            den = max(1.0 + dE_mono[k], 0.05)
            if all_models == 1:
                ddp = interp_bm96_ddE(walks[j, k], c_r[k] * q_L, dL_g, q_g, ddE_tab)
                rE_t2p[k] = rE_mono[k] * ((1.0 + ddp / den)**(-1.0 / 3.0))
            q2_f = 0.0
            for a in range(5):
                va = s5_walks[j, a, k]
                q2_f += va * va
            ddf = interp_bm96_ddE(walks[j, k], np.sqrt(q2_f), dL_g, q_g, ddE_tab)
            rE_t2f[k] = rE_mono[k] * ((1.0 + ddf / den)**(-1.0 / 3.0))
        o_T2p[j] = solve_RE_sph(r_asc, rE_t2p, d_E_th, R_scan) if all_models == 1 else 0.0
        o_T2f[j] = solve_RE_sph(r_asc, rE_t2f, d_E_th, R_scan)

        if do_T3 == 1:
            toj = t_unit[(j * 7 + 13) % nt]
            r1, r2, r3, _ = cosmo.bm96_evolve(
                dv_in / 3.0 + sig_o * toj[0],
                dv_in / 3.0 + sig_o * toj[1],
                dv_in / 3.0 + sig_o * toj[2],
                a0, D0, f0, Om, OL, nstep_ext, 1, a_end,
            )
            f1 = r1 / eta_sph
            f2 = r2 / eta_sph
            f3 = r3 / eta_sph
            fv = (f1 * f2 * f3)**(1.0 / 3.0)
            g1 = f1 / fv
            g2 = f2 / fv
            g3 = f3 / fv
            for kk in range(ns):
                ik = ms_idx[kk]
                rf_sub[kk] = rE_t2f[ik]
                if all_models == 1:
                    rm_sub[kk] = rE_mono[ik]
                    rp_sub[kk] = rE_t2p[ik]
            o_T3f[j] = solve_RE_ell_scaled(rs_sub, rf_sub, f1, f2, f3, d_E_th, R_scan, nx2, ny2, nz2, wang, tab_f)
            o_T3g[j] = solve_RE_ell_scaled(rs_sub, rf_sub, g1, g2, g3, d_E_th, R_scan, nx2, ny2, nz2, wang, tab_f)
            if all_models == 1:
                o_T3n[j] = solve_RE_ell_scaled(rs_sub, rm_sub, f1, f2, f3, d_E_th, R_scan, nx2, ny2, nz2, wang, tab_f)
                o_T3p[j] = solve_RE_ell_scaled(rs_sub, rp_sub, f1, f2, f3, d_E_th, R_scan, nx2, ny2, nz2, wang, tab_f)
            else:
                o_T3n[j] = o_T1[j]
                o_T3p[j] = o_T2p[j]
        else:
            o_T3n[j] = o_T1[j]
            o_T3g[j] = o_T2f[j]
            o_T3p[j] = o_T2p[j]
            o_T3f[j] = o_T2f[j]
    return o_T1, o_T2b, o_T2p, o_T2f, o_T3n, o_T3g, o_T3p, o_T3f


def sample_conditional_fc_walks(Rm, R_grid_desc, Cov_full, B_R, d_v, n_keep, rng, pk_scale=1.0, D_z=1.0):
    """Exact Musso & Sheth conditional Gaussian sampler for walks first-crossing B(R) at R = Rm.
    Returns:
      walks_asc: (n_keep, nR) physical Lagrangian profiles delta_L(r) on R_grid_desc[::-1],
      weights:   (n_keep,) normalized up-crossing Jacobian weights (mean = 1),
      acc_rate:  fraction of conditional draws with W(r) < B(r) for all r > Rm,
      ess:       effective sample size (sum w)^2 / sum w^2.
    """
    nR = len(R_grid_desc)
    # Build Schur-complement conditional distribution given W(Rm) = B(Rm)
    eps = 0.01 * Rm
    r_aux = np.array([Rm + eps, Rm, Rm - eps])
    C_Rm_Rm = cosmo.C_cov(Rm, Rm, pk_scale=pk_scale) * D_z**2
    c_g_Rm = cosmo.C_cov_matrix(R_grid_desc, np.array([Rm]), pk_scale=pk_scale)[:, 0] * D_z**2
    c_a_Rm = cosmo.C_cov_matrix(r_aux, np.array([Rm]), pk_scale=pk_scale)[:, 0] * D_z**2
    sig_m = np.sqrt(C_Rm_Rm)
    al = 0.517 * abs(d_v) - 0.089
    be = 0.098 * abs(d_v) + 0.103
    ga = 0.87
    Bm = al * (1.0 + (be / sig_m)**ga)
    # Auxiliary derivative B'(R_m) via central difference
    sig_p = np.sqrt(cosmo.C_cov(Rm + eps, Rm + eps, pk_scale=pk_scale) * D_z**2)
    sig_n = np.sqrt(cosmo.C_cov(Rm - eps, Rm - eps, pk_scale=pk_scale) * D_z**2)
    Bp = al * (1.0 + (be / sig_p)**ga)
    Bn = al * (1.0 + (be / sig_n)**ga)
    dBdR = (Bp - Bn) / (2.0 * eps)  # < 0

    # Joint vector [R_grid_desc, Rm+eps, Rm-eps]
    R_ext = np.concatenate([R_grid_desc, np.array([Rm + eps, Rm - eps])])
    C_ext = cosmo.C_cov_matrix(R_ext, pk_scale=pk_scale) * D_z**2
    c_ext_Rm = np.concatenate([c_g_Rm, np.array([c_a_Rm[0], c_a_Rm[2]])])
    mu_cond = (c_ext_Rm / C_Rm_Rm) * Bm
    C_cond = C_ext - np.outer(c_ext_Rm, c_ext_Rm) / C_Rm_Rm
    # Symmetrize & add tiny ridge for PSD stability
    C_cond = 0.5 * (C_cond + C_cond.T) + 1e-11 * C_Rm_Rm * np.eye(nR + 2)
    eigvals, eigvecs = np.linalg.eigh(C_cond)
    eigvals = np.maximum(eigvals, 0.0)
    L_fac = eigvecs * np.sqrt(eigvals)[None, :]  # (nR+2, nR+2), works even when C_cond is rank-deficient at Rm!

    # Indices strictly larger than Rm (descending grid!)
    gt_mask = R_grid_desc > Rm + 1e-9
    idx_gt = np.where(gt_mask)[0]
    B_gt = B_R[idx_gt]
    abs_dv = abs(d_v)

    kept_W = []
    kept_w = []
    n_got = 0
    total_drawn = 0
    batch = max(2000, n_keep * 2)
    while n_got < n_keep:
        Z = rng.standard_normal((nR + 2, batch))
        W_ext = mu_cond[:, None] + L_fac @ Z
        # Must stay below B(r) for all r > Rm AND satisfy negative slope W(Rm-eps) > W(Rm+eps) + dB
        W_gt = W_ext[idx_gt, :]
        ok = np.all(W_gt < B_gt[:, None], axis=0)
        dWdR = (W_ext[nR, :] - W_ext[nR + 1, :]) / (2.0 * eps)  # dW/dR (negative for upcrossing as R decreases!)
        slope = dBdR - dWdR
        ok &= (slope > 0.0)
        # Also verify W(Rm+eps) < Bp to avoid tiny discretization noise
        ok &= (W_ext[nR, :] < Bp)
        sel = np.where(ok)[0]
        total_drawn += batch
        if sel.size > 0:
            take = min(sel.size, n_keep - n_got)
            sel = sel[:take]
            kept_W.append(W_ext[:nR, sel].T)
            kept_w.append(slope[sel])
            n_got += take
        if total_drawn > 500000 and n_got < n_keep:
            break

    W_arr = np.vstack(kept_W)
    w_arr = np.concatenate(kept_w)
    w_arr = w_arr / np.mean(w_arr)
    ess = float((np.sum(w_arr)**2) / np.sum(w_arr**2))
    acc_rate = float(n_got / total_drawn)

    # Apply Verza+24 Eqs. (21)-(22) exactly
    walks_desc = np.empty_like(W_arr)
    walks_desc[:, gt_mask] = -W_arr[:, gt_mask] * (abs_dv / B_R[gt_mask])[None, :]
    le_mask = ~gt_mask
    walks_desc[:, le_mask] = -(W_arr[:, le_mask] - Bm + abs_dv)
    walks_asc = np.ascontiguousarray(walks_desc[:, ::-1])
    return walks_asc, w_arr, acc_rate, ess


def weighted_mean(x, w):
    return float(np.sum(w * x) / np.sum(w))


def weighted_quantile(x, w, q):
    idx = np.argsort(x)
    xs = x[idx]
    ws = w[idx]
    cdf = np.cumsum(ws) / np.sum(ws)
    return float(np.interp(q, cdf, xs))


def weighted_shrink_decomp(x, w):
    """Exact decomposition of 1 - E[x] into x=0, 0<x<0.6, 0.6<=x<1, and x>=1."""
    wn = w / np.sum(w)
    return dict(
        zero=float(np.sum(wn * (x == 0.0))),
        r0_06=float(np.sum(wn * np.where((x > 0.0) & (x < 0.6), 1.0 - x, 0.0))),
        r06_1=float(np.sum(wn * np.where((x >= 0.6) & (x < 1.0), 1.0 - x, 0.0))),
        gt1=float(np.sum(wn * np.where(x >= 1.0, 1.0 - x, 0.0))),
    )


def weighted_cdf_on_grid(x, w, grid):
    """Right-continuous weighted empirical CDF evaluated on grid."""
    idx = np.argsort(x)
    xs = x[idx]
    cw = np.cumsum(w[idx]) / np.sum(w)
    pos = np.searchsorted(xs, grid, side="right") - 1
    out = np.zeros(len(grid), dtype=np.float64)
    m = pos >= 0
    out[m] = cw[pos[m]]
    return out.tolist()


def run_model_grid(n_Rgrid=128, n_keep=2000, n_Rscan=61, n_ang=14, R_env_mult=2.0,
                   R_scan_lo=0.10, R_scan_hi=1.80, z=0.0, d_v=-0.623, d_E_th=-0.409,
                   seed=2026, do_T3=1, pk_scale=1.0, RL_min=10.5, RL_max=67.5,
                   nstep_ext=80, all_models=1, verbose=True):
    t0 = time.time()
    a_end = 1.0 / (1.0 + z)
    D_z = cosmo.growth_D(a_end)
    C_sph = cosmo.C_SPH_DEFAULT
    a0 = 1.0 / 100.0
    D0 = cosmo.growth_D(a0)
    f0 = cosmo.growth_f(a0)
    # Build exact BM96 table at a_end
    # Note: d_v is linearly extrapolated to redshift z (so delta_L(z) = d_v, and bm96_evolve scales by D(a_end)/D(1)=D_z!)
    dL_g, q_g, dE0_arr, ddE_tab = build_bm96_ddE_table(a0, D0, f0, a_end=a_end, nstep=160)
    # Wait: in bm96_evolve with a_end < 1, input lambda is z=0-extrapolated! So convert z-field d_L(z) -> d_L(z)/D_z!
    eta_sph = (1.0 - d_v / C_sph)**(C_sph / 3.0)

    # Exact Verza+24 barrier at z=0 linearly evolved (at fixed d_v(z) and D_z)
    al = 0.517 * abs(d_v) - 0.089
    be = 0.098 * abs(d_v) + 0.103
    ga = 0.87
    R_grid_desc = np.geomspace(180.0, 3.0, n_Rgrid)
    Cov = cosmo.C_cov_matrix(R_grid_desc, pk_scale=pk_scale) * D_z**2
    sig_R = np.sqrt(np.diag(Cov))
    B_R = al * (1.0 + (be / sig_R)**ga)
    L_s5 = np.linalg.cholesky(Cov + 1e-11 * np.eye(n_Rgrid)) / np.sqrt(5.0)
    r_asc = R_grid_desc[::-1].copy()

    mu_n, mu_w = np.polynomial.legendre.leggauss(n_ang)
    mu_n = 0.5 * (mu_n + 1.0)
    mu_w = 0.5 * mu_w
    ph_n, ph_w = np.polynomial.legendre.leggauss(n_ang)
    ph_n = 0.25 * np.pi * (ph_n + 1.0)
    ph_w = 0.25 * np.pi * ph_w
    ct2_g = mu_n[:, None]**2
    st2_g = 1.0 - ct2_g
    cp_g = np.cos(ph_n)[None, :]
    sp_g = np.sin(ph_n)[None, :]
    nx2 = np.ascontiguousarray((st2_g * cp_g * cp_g).ravel())
    ny2 = np.ascontiguousarray((st2_g * sp_g * sp_g).ravel())
    nz2 = np.ascontiguousarray(np.broadcast_to(ct2_g, (n_ang, n_ang)).ravel())
    wang = np.ascontiguousarray(((mu_w[:, None] * ph_w[None, :]) / (0.5 * np.pi)).ravel())

    rng = np.random.default_rng(seed)
    t_unit = cosmo.sample_doroshkevich_traceless(max(n_keep, 2000), rng)
    RL_mids = np.arange(RL_min, RL_max + 0.1, 1.0)

    # Note: for interp_bm96_ddE at redshift z > 0, ddE_tab expects z=0-extrapolated d_L, q;
    # rebuild ddE_tab directly parameterized by (d_L(z), q(z)) = D_z * (d_L0, q0)!
    if z > 0.0:
        dL_g = np.linspace(-2.5, 1.5, 81)
        q_g = np.linspace(0.0, 1.8, 37)
        ddE_tab = np.zeros((len(dL_g), len(q_g)))
        for i, dLz in enumerate(dL_g):
            dL0 = dLz / D_z
            _, _, _, ve0 = cosmo.bm96_evolve(dL0 / 3, dL0 / 3, dL0 / 3, a0, D0, f0, cosmo.OM, cosmo.OL, 160, 1, a_end)
            dE0 = 1.0 / ve0 - 1.0
            for j, qz in enumerate(q_g):
                if qz > 0.0:
                    tz = (qz / D_z) / np.sqrt(3.0)
                    _, _, _, vet = cosmo.bm96_evolve(dL0 / 3 + tz, dL0 / 3, dL0 / 3 - tz, a0, D0, f0, cosmo.OM, cosmo.OL, 160, 1, a_end)
                    ddE_tab[i, j] = (1.0 / vet - 1.0) - dE0

    models = ["T1_prof", "T2_bulk", "T2_int2LPT", "T2_full5", "T3_noT2", "T3_full5_geom", "T3_int+ext", "T3_full5+ext"]
    RE_dict = {m: [] for m in models}
    w_list = []
    diag_list = []

    for Rm in RL_mids:
        walks_asc, w_arr, acc, ess = sample_conditional_fc_walks(
            Rm, R_grid_desc, Cov, B_R, d_v, n_keep, rng, pk_scale=pk_scale, D_z=D_z
        )
        nw = walks_asc.shape[0]
        s5 = (L_s5 @ rng.standard_normal((n_Rgrid, 5 * nw))).T[:, ::-1].reshape(nw, 5, n_Rgrid)
        s5 = np.ascontiguousarray(s5)

        sig_m = np.sqrt(cosmo.sigma2(Rm, pk_scale=pk_scale)) * D_z
        c_r = cosmo.C_cov_matrix(r_asc, np.array([Rm]), pk_scale=pk_scale)[:, 0] * D_z**2 / sig_m**2
        c_env = cosmo.C_cov(Rm, R_env_mult * Rm, pk_scale=pk_scale) * D_z**2 / sig_m**2
        sig_o = np.sqrt(max(cosmo.sigma2(R_env_mult * Rm, pk_scale=pk_scale) * D_z**2 - c_env**2 * sig_m**2, 1e-10))
        R_scan = np.linspace(R_scan_lo * Rm, R_scan_hi * Rm, n_Rscan)
        ms_idx = np.where((r_asc >= 0.08 * Rm) & (r_asc <= (R_scan_hi + 0.9) * Rm))[0]
        rs_sub = r_asc[ms_idx].copy()

        # Pass z=0-equivalent lambda when z > 0 because bm96_evolve multiplies by D(a_end)/D(1) = D_z!
        dv_in = d_v / D_z
        so_in = sig_o / D_z
        outs = eval_batch_models(
            walks_asc, s5, r_asc, Rm, dv_in, d_v, d_E_th, C_sph, eta_sph,
            c_r, sig_m, so_in, t_unit, R_scan, ms_idx, rs_sub,
            dL_g, q_g, ddE_tab, a0, D0, f0, cosmo.OM, cosmo.OL, a_end,
            nx2, ny2, nz2, wang, do_T3=do_T3, nstep_ext=nstep_ext, all_models=all_models,
        )
        for m, arr in zip(models, outs):
            RE_dict[m].append(arr)
        w_list.append(w_arr)
        # Boundary pinning checks on T3_full5+ext
        o_main = outs[-1]
        pin_hi = float(np.sum(w_arr * (o_main >= 0.98 * R_scan[-1])) / np.sum(w_arr))
        pin_lo = float(np.sum(w_arr * ((o_main > 0.0) & (o_main <= 1.02 * R_scan[0]))) / np.sum(w_arr))
        diag_list.append(dict(RL=float(Rm), nw=int(nw), acc=acc, ess=ess, pin_hi=pin_hi, pin_lo=pin_lo))

    if verbose:
        print(
            f"[grid z={z:.1f} dv={d_v:+.3f} dE={d_E_th:+.3f} nR={n_Rgrid} mk={n_keep} "
            f"nRs={n_Rscan} nang={n_ang} Renv={R_env_mult:.1f} pks={pk_scale:.3f}] "
            f"{len(RL_mids)} bins in {time.time() - t0:.1f}s "
            f"(min ESS={min(d['ess'] for d in diag_list):.0f}, max pin_hi={max(d['pin_hi'] for d in diag_list):.4f}, "
            f"max pin_lo={max(d['pin_lo'] for d in diag_list):.4f})"
        )
    return RL_mids, RE_dict, w_list, eta_sph, diag_list


def eval_chi2(RL_mids, Rlists, w_list, eta_sph, v24, spl_logdnL, rmin_spl, rmax_spl, use_eq16=False, pk_scale=1.0, d_v=-0.623):
    """Integrate dn_L(R_L) * P(R_E in [r1, r2) | R_L) over continuous R_L using
    10-point sub-bin quadrature inside each 1 h^-1 Mpc bin to eliminate bin-edge aliasing.
    """
    RL_pad = np.arange(RL_mids[-1] + 1.0, 74.5, 1.0)
    RL_all = np.concatenate([RL_mids, RL_pad])
    dRL = np.gradient(RL_all)
    # 10 uniform sub-bin nodes covering [RL_i - dRL_i/2, RL_i + dRL_i/2)
    u_sub = (np.arange(10) + 0.5) / 10.0 - 0.5
    if use_eq16:
        # Evaluate smooth spline of Eq. (16) for speed
        rg_eq = np.linspace(max(6.0, RL_all[0] - 1.0), RL_all[-1] + 1.0, 80)
        dn_eq = vd.dndRL_verza_eq16(rg_eq, delta_v=d_v, pk_scale=pk_scale)
        dnL_fn = lambda r: 10.0**np.interp(r, rg_eq, np.log10(np.maximum(dn_eq, 1e-30)))
    else:
        dnL_fn = lambda r: 10.0**spl_logdnL(np.clip(r, rmin_spl, rmax_spl))
    out = {}
    tot_c2 = 0.0
    for key in ["hr", "standard"]:
        s = v24[key]
        edges = np.array(s["edges"], float)
        dn_sim = np.array(s["dn_dR"], float)
        err = 1.0 / np.sqrt(np.array(s["N"], float))
        dn_p = np.zeros(len(edges) - 1)
        for i in range(len(RL_all)):
            rm = RL_all[i]
            dr = dRL[i]
            w_sub = dr / 10.0
            if i < len(Rlists):
                w = w_list[i]
                sw = float(np.sum(w))
                rs = Rlists[i]
                for us in u_sub:
                    r_loc = rm + us * dr
                    sc = r_loc / rm
                    dn_loc = float(dnL_fn(r_loc)) * w_sub
                    r_sh = rs * sc
                    for ib in range(len(edges) - 1):
                        r1, r2 = edges[ib], edges[ib + 1]
                        dn_p[ib] += dn_loc * float(np.sum(w * ((r_sh >= r1) & (r_sh < r2)))) / sw
            else:
                for us in u_sub:
                    r_loc = rm + us * dr
                    re = r_loc * eta_sph
                    ib = int(np.searchsorted(edges, re, side="right")) - 1
                    if 0 <= ib < len(edges) - 1:
                        dn_p[ib] += float(dnL_fn(r_loc)) * w_sub
        dn_p /= (edges[1:] - edges[:-1])
        res = dn_p / dn_sim - 1.0
        c2 = float(np.sum((res / err)**2))
        tot_c2 += c2
        out[key] = {"dn": dn_p.tolist(), "res": res.tolist(), "chi2": c2, "dof": len(err)}
    out["total_chi2"] = tot_c2
    return out


def eval_m0_and_m2vol(v24, spl_logdnL, rmin_spl, rmax_spl, eta_sph, d_v=-0.623):
    """Evaluate exact M0 (spherical) and M2_vol (single-ellipsoid BM96 volume-only) against Fig. 4."""
    # M0 published
    c2_hr_pub = float(sum((v24["hr"]["res_num"][i] / (1.0 / np.sqrt(v24["hr"]["N"][i])))**2 for i in range(8)))
    c2_st_pub = float(sum((v24["standard"]["res_num"][i] / (1.0 / np.sqrt(v24["standard"]["N"][i])))**2 for i in range(10)))
    # M2_vol: R_E = R_L * ve^(1/3) with Doroshkevich shear at R_L
    a0 = 0.01; D0 = cosmo.growth_D(a0); f0 = cosmo.growth_f(a0)
    rng = np.random.default_rng(2026)
    t_unit = cosmo.sample_doroshkevich_traceless(1000, rng)
    RL_mids = np.arange(10.5, 67.6, 1.0)
    R_m2 = []
    w_m2 = []
    for Rm in RL_mids:
        sig = np.sqrt(cosmo.sigma2(Rm))
        arr = np.empty(len(t_unit))
        for j in range(len(t_unit)):
            tv = sig * t_unit[j]
            _, _, _, ve = cosmo.bm96_evolve(d_v/3 + tv[0], d_v/3 + tv[1], d_v/3 + tv[2], a0, D0, f0, cosmo.OM, cosmo.OL, 120, 1)
            arr[j] = Rm * ve**(1.0 / 3.0)
        R_m2.append(arr)
        w_m2.append(np.ones(len(t_unit)))
    ev_m2 = eval_chi2(RL_mids, R_m2, w_m2, eta_sph, v24, spl_logdnL, rmin_spl, rmax_spl)
    return {
        "M0_published": {
            "hr": {"res": v24["hr"]["res_num"], "chi2": c2_hr_pub, "dof": 8},
            "standard": {"res": v24["standard"]["res_num"], "chi2": c2_st_pub, "dof": 10},
            "total_chi2": c2_hr_pub + c2_st_pub,
        },
        "M2_vol": ev_m2,
    }


def run_limits_and_bbks():
    out = {}
    # 1. Exact Carlson R_D / depolarization factors
    al_sph = cosmo.alpha_ellip(1.0, 1.0, 1.0)
    al_ext = [cosmo.alpha_ellip(*a) for a in [(1.0, 1.0, 0.5), (1.0, 0.7, 0.2), (1.0, 0.5, 0.05)]]
    out["alpha_sph_err"] = float(max(abs(x - 2.0 / 3.0) for x in al_sph))
    out["alpha_sum_err"] = float(max(abs(sum(a) - 2.0) for a in al_ext))

    # 2. Exact Baushev, Nikiforov & Barkov (2026) arXiv:2607.08414 isolated spheroid
    res_2607 = []
    for e0 in [0.001, 0.1, 0.5, 0.866, 0.90]:
        mu_ob, ef_ob = cosmo.evolve_2607_lna(0.002, e0, False, 500.0, 0.306, 0.694, 800)
        mu_pr, ef_pr = cosmo.evolve_2607_lna(0.002, e0, True, 500.0, 0.306, 0.694, 800)
        res_2607.append(dict(e0=e0, mu_ob=float(mu_ob), ef_ob=float(ef_ob), mu_pr=float(mu_pr), ef_pr=float(ef_pr)))
    out["iso2607"] = res_2607

    # 3. Exact uniform spherical top-hat (q=0, t_orth=0) with mass-conserving exterior displacement
    eta_sph = (1.0 - (-0.623) / cosmo.C_SPH_DEFAULT)**(cosmo.C_SPH_DEFAULT / 3.0)
    r_test = np.sort(np.concatenate([np.geomspace(4.0, 160.0, 128), np.array([15.0])]))
    rE_flat = np.where(
        r_test <= 15.0,
        r_test * eta_sph,
        (r_test**3 + (eta_sph**3 - 1.0) * 15.0**3)**(1.0 / 3.0),
    )
    re_got = solve_RE_sph(r_test, rE_flat, -0.409, np.linspace(10.0, 22.0, 481))
    out["flat_tophat_RE"] = float(re_got)
    out["flat_tophat_exact"] = float(15.0 * eta_sph)
    out["flat_tophat_ratio"] = float(re_got / (15.0 * eta_sph))

    # 4. Exact EdS (Om=1) cycloid & O(eps^2) BM96 perturbation coefficients
    a0 = 0.002
    eps = 0.005
    _, _, _, ve_s = cosmo.bm96_evolve(-eps / 3, -eps / 3, -eps / 3, a0, a0, 1.0, 1.0, 0.0, 400, 1)
    t = eps / np.sqrt(3.0)
    _, _, _, ve_q = cosmo.bm96_evolve(t, 0.0, -t, a0, a0, 1.0, 1.0, 0.0, 400, 1)
    out["eds_d2"] = float(((1.0 / ve_s - 1.0) + eps) / eps**2)
    out["eds_q2"] = float((1.0 / ve_q - 1.0) / eps**2)
    out["eds_d2_exact"] = 17.0 / 21.0
    out["eds_q2_exact"] = 4.0 / 21.0
    # Exact EdS cycloid check at d_L = -0.623
    th = optimize.brentq(lambda x: 0.15 * (6.0 * (np.sinh(x) - x))**(2.0 / 3.0) - 0.623, 1e-6, 5.0)
    ve_cyc = (np.cosh(th) - 1.0)**3 / (4.5 * (np.sinh(th) - th)**2)
    _, _, _, ve_bm_eds = cosmo.bm96_evolve(-0.623/3, -0.623/3, -0.623/3, 0.002, 0.002, 1.0, 1.0, 0.0, 400, 1)
    out["eds_cycloid_dE"] = float(1.0 / ve_cyc - 1.0)
    out["eds_bm96_dE"] = float(1.0 / ve_bm_eds - 1.0)
    out["eds_cycloid_err"] = float(abs(1.0 / ve_bm_eds - 1.0 / ve_cyc))

    # 5. BM96 ODE step-size convergence & ddE_an vs prolate/oblate/p=0
    a0 = 0.01; D0 = cosmo.growth_D(a0); f0 = cosmo.growth_f(a0)
    bm_steps = []
    for ns in [40, 80, 160, 320]:
        _, _, _, ve_ = cosmo.bm96_evolve(-0.623/3 + 0.26, -0.623/3, -0.623/3 - 0.26, a0, D0, f0, cosmo.OM, cosmo.OL, ns, 1)
        bm_steps.append(dict(nstep=ns, VE_VL=float(ve_), dE=float(1.0 / ve_ - 1.0)))
    out["bm96_nstep_conv"] = bm_steps

    # 6. BBKS-like minimum-conditioned shear variance E[q^2 | min] / S(R_L)
    # Exact Gaussian correlation gamma = sigma_1^2 / (sigma_0 sigma_2) (using Gaussian filter R_g = R_L / sqrt(5) to ensure finite sigma_2!)
    k = cosmo.K_GRID
    bbks_rows = []
    rng = np.random.default_rng(77)
    for RL in [14.5, 25.5, 35.5, 45.5]:
        Rg = RL / np.sqrt(5.0)
        Wg = np.exp(-0.5 * (k * Rg)**2)
        s0 = np.sqrt(np.sum(cosmo.K3PK * Wg**2 * cosmo.DLNK))
        s1 = np.sqrt(np.sum(cosmo.K3PK * k**2 * Wg**2 * cosmo.DLNK))
        s2 = np.sqrt(np.sum(cosmo.K3PK * k**4 * Wg**2 * cosmo.DLNK))
        gam = s1**2 / (s0 * s2)
        # Traceless Hessian H_tr has same isotropic variance structure as s_tr scaled by s2/s0;
        # conditioned on nu = |dv|/s0 and H positive-definite (minima: all 3 eigs of H > 0)
        nu = 0.623 / s0
        x_mean = gam * nu
        # Sample isotropic H_ij with E[tr(H)] = x_mean * s2, Var(H_ij) = s2^2/15 (d_ij d_kl + d_ik d_jl + d_il d_jk)
        cov_d = (1.0 / 15.0) * np.array([[3., 1., 1.], [1., 3., 1.], [1., 1., 3.]])
        Ld = np.linalg.cholesky(cov_d)
        # Draw 60k Hessians conditioned on nu (x ~ N(gam*nu, 1 - gam^2))
        x_draws = gam * nu + np.sqrt(max(1.0 - gam**2, 1e-8)) * rng.standard_normal(60000)
        d_tr = rng.standard_normal((60000, 3)) @ Ld.T
        d_tr -= d_tr.sum(axis=1, keepdims=True) / 3.0
        o_tr = rng.standard_normal((60000, 3)) * np.sqrt(1.0 / 15.0)
        mats = np.zeros((60000, 3, 3))
        mats[:, 0, 0] = d_tr[:, 0] + x_draws / 3.0
        mats[:, 1, 1] = d_tr[:, 1] + x_draws / 3.0
        mats[:, 2, 2] = d_tr[:, 2] + x_draws / 3.0
        mats[:, 0, 1] = mats[:, 1, 0] = o_tr[:, 0]
        mats[:, 0, 2] = mats[:, 2, 0] = o_tr[:, 1]
        mats[:, 1, 2] = mats[:, 2, 1] = o_tr[:, 2]
        ev = np.linalg.eigvalsh(mats)
        is_min = np.all(ev > 0.0, axis=1)
        det_w = ev[is_min, 0] * ev[is_min, 1] * ev[is_min, 2]
        q2_H = 1.5 * np.sum((ev[is_min] - (x_draws[is_min] / 3.0)[:, None])**2, axis=1)
        eq2_H = float(np.sum(det_w * q2_H) / np.sum(det_w))
        eq2_ratio = float((1.0 - gam**2) + gam**2 * eq2_H)
        bbks_rows.append(dict(RL=RL, Rg=float(Rg), gamma=float(gam), nu=float(nu),
                              n_min=int(is_min.sum()), E_q2H_min=eq2_H, E_q2_shear_over_S=eq2_ratio))
    out["bbks_min_shear"] = bbks_rows
    # 7. Exact Verza+24 Table 1 check vs C_sph=1.615 and RK4 BM96
    tab1 = [(-2.786, -0.800), (-1.812, -0.702), (-1.253, -0.603), (-0.858, -0.497), (-0.623, -0.409), (-0.497, -0.352), (-0.388, -0.294)]
    t1_rows = []
    for dL, dE_v24 in tab1:
        dE_c = (1.0 - dL / cosmo.C_SPH_DEFAULT)**(-cosmo.C_SPH_DEFAULT) - 1.0
        _, _, _, ve_b = cosmo.bm96_evolve(dL/3, dL/3, dL/3, a0, D0, f0, cosmo.OM, cosmo.OL, 200, 1)
        t1_rows.append(dict(dL=dL, dE_v24=dE_v24, dE_C1615=float(dE_c), dE_bm96=float(1.0 / ve_b - 1.0)))
    out["verza_table1"] = t1_rows
    out["sigma8_EH98"] = float(cosmo.sigma8_z0())
    return out


def verify_ms_vs_bruteforce(n_Rgrid=128, seed=2026):
    """Verify exact conditional Musso-Sheth sampler reproduces brute-force Cholesky rejection sampling."""
    al = 0.517 * 0.623 - 0.089
    be = 0.098 * 0.623 + 0.103
    ga = 0.87
    R_grid_desc = np.geomspace(180.0, 3.0, n_Rgrid)
    Cov = cosmo.C_cov_matrix(R_grid_desc)
    sig_R = np.sqrt(np.diag(Cov))
    B_R = al * (1.0 + (be / sig_R)**ga)
    L_chol = np.linalg.cholesky(Cov + 1e-11 * np.eye(n_Rgrid))
    rng = np.random.default_rng(seed)
    targets = [14.5, 25.5, 35.5]
    bf = {t: [] for t in targets}
    for _ in range(10):
        W = L_chol @ rng.standard_normal((n_Rgrid, 40000))
        cr = W >= B_R[:, None]
        any_c = cr.any(axis=0)
        fi = np.argmax(cr, axis=0)
        fi[~any_c] = -1
        for k_idx in np.unique(fi):
            if k_idx <= 0:
                continue
            sel = np.where(fi == k_idx)[0]
            d_lo = W[k_idx - 1, sel] - B_R[k_idx - 1]
            d_hi = W[k_idx, sel] - B_R[k_idx]
            frac = (-d_lo) / np.maximum(d_hi - d_lo, 1e-12)
            Rx = R_grid_desc[k_idx - 1] + frac * (R_grid_desc[k_idx] - R_grid_desc[k_idx - 1])
            for m_i in range(sel.size):
                for t in targets:
                    if abs(Rx[m_i] - t) < 0.5 and len(bf[t]) < 4000:
                        col = sel[m_i]
                        Bx = B_R[k_idx - 1] + frac[m_i] * (B_R[k_idx] - B_R[k_idx - 1])
                        wp = np.empty(n_Rgrid)
                        wp[:k_idx] = -W[:k_idx, col] * (0.623 / B_R[:k_idx])
                        wp[k_idx:] = -(W[k_idx:, col] - Bx + 0.623)
                        bf[t].append(wp[::-1])
    r_asc = R_grid_desc[::-1]
    rows = []
    for t in targets:
        arr_bf = np.array(bf[t])
        arr_ms, w_ms, acc, ess = sample_conditional_fc_walks(t, R_grid_desc, Cov, B_R, -0.623, 4000, rng)
        i_half = int(np.argmin(np.abs(r_asc - 0.5 * t)))
        i_two = int(np.argmin(np.abs(r_asc - 2.0 * t)))
        m_bf_h = float(arr_bf[:, i_half].mean())
        m_ms_h = weighted_mean(arr_ms[:, i_half], w_ms)
        m_bf_2 = float(arr_bf[:, i_two].mean())
        m_ms_2 = weighted_mean(arr_ms[:, i_two], w_ms)
        rows.append(dict(
            RL=t, n_bf=len(arr_bf), n_ms=len(arr_ms), acc=acc, ess=ess,
            dL_half_bf=m_bf_h, dL_half_ms=m_ms_h,
            dL_2R_bf=m_bf_2, dL_2R_ms=m_ms_2,
        ))
        print(f"  MS vs BF RL={t:4.1f}: n_bf={len(arr_bf):4d} | dL(0.5R) BF={m_bf_h:+.4f} MS={m_ms_h:+.4f} | dL(2R) BF={m_bf_2:+.4f} MS={m_ms_2:+.4f}")
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="all", choices=["all", "main", "conv", "limits"])
    args = ap.parse_args()
    os.makedirs(OUT_DIR, exist_ok=True)
    v24 = vd.load_verza_fig4()
    eta0 = (1.0 - (-0.623) / cosmo.C_SPH_DEFAULT)**(cosmo.C_SPH_DEFAULT / 3.0)
    spl, rmin_spl, rmax_spl = vd.load_verza_lagrangian_spline(eta0)

    if args.mode in ("all", "limits"):
        print("=== LIMITING CASES, EXACT CHECKS & BBKS MINIMUM SHEAR ===")
        lim = run_limits_and_bbks()
        print(f"  alpha_ellip sph err={lim['alpha_sph_err']:.2e}, sum err={lim['alpha_sum_err']:.2e}")
        print(f"  2607.08414 e0=0.866 oblate: mu={lim['iso2607'][3]['mu_ob']:.6f}, ef={lim['iso2607'][3]['ef_ob']:.4f}")
        print(f"  Flat top-hat ratio: {lim['flat_tophat_ratio']:.6f} ({lim['flat_tophat_RE']:.5f} vs {lim['flat_tophat_exact']:.5f})")
        print(f"  EdS O(eps^2): d2={lim['eds_d2']:.5f} (exact {lim['eds_d2_exact']:.5f}), q2={lim['eds_q2']:.5f} (exact {lim['eds_q2_exact']:.5f})")
        print(f"  EdS cycloid dL=-0.623: BM96={lim['eds_bm96_dE']:.6f} vs exact={lim['eds_cycloid_dE']:.6f} (err={lim['eds_cycloid_err']:.2e})")
        print(f"  BBKS min E[q^2]/S: " + ", ".join(f"RL={r['RL']}:{r['E_q2_shear_over_S']:.3f}" for r in lim["bbks_min_shear"]))
        print("  Verifying Musso-Sheth conditional sampler vs brute-force rejection:")
        lim["ms_vs_bf"] = verify_ms_vs_bruteforce()
        with open(os.path.join(OUT_DIR, "theory_limits.json"), "w") as f:
            json.dump(lim, f, indent=2)

    if args.mode in ("all", "main"):
        print("\n=== MAIN ZERO-FREE-PARAMETER RUN (baseline nR=128, mk=2500/bin, RL=10.5..67.5) ===")
        RL_m, RE_d, w_l, eta, diag = run_model_grid(
            n_Rgrid=128, n_keep=2500, n_Rscan=61, n_ang=14, R_env_mult=2.0,
            R_scan_lo=0.10, R_scan_hi=1.80, seed=2026, do_T3=1,
        )
        m0_m2 = eval_m0_and_m2vol(v24, spl, rmin_spl, rmax_spl, eta)
        summary = {"M0_published": m0_m2["M0_published"], "M2_vol": m0_m2["M2_vol"], "diag": diag}
        print(f"  {'M0_published':15s}: HR={m0_m2['M0_published']['hr']['chi2']:6.1f}, STD={m0_m2['M0_published']['standard']['chi2']:6.1f}, TOT={m0_m2['M0_published']['total_chi2']:6.1f}")
        print(f"  {'M2_vol':15s}: HR={m0_m2['M2_vol']['hr']['chi2']:6.1f}, STD={m0_m2['M2_vol']['standard']['chi2']:6.1f}, TOT={m0_m2['M2_vol']['total_chi2']:6.1f}")
        for m in ["T1_prof", "T2_bulk", "T2_int2LPT", "T2_full5", "T3_noT2", "T3_full5_geom", "T3_int+ext", "T3_full5+ext"]:
            ev = eval_chi2(RL_m, RE_d[m], w_l, eta, v24, spl, rmin_spl, rmax_spl)
            summary[m] = ev
            print(f"  {m:15s}: HR={ev['hr']['chi2']:6.1f}, STD={ev['standard']['chi2']:6.1f}, TOT={ev['total_chi2']:6.1f}")
            print(f"    HR  res: " + " ".join(f"{v:+6.3f}" for v in ev["hr"]["res"]))
            print(f"    STD res: " + " ".join(f"{v:+6.3f}" for v in ev["standard"]["res"]))

        # Radial mapping table (mean, median, quantiles, f0, f<0.6, f>1, shrinkage decomposition)
        tbl = []
        for i, Rm in enumerate(RL_m):
            Rs = Rm * eta
            w = w_l[i]
            sw = np.sum(w)
            x2f = RE_d["T2_full5"][i] / Rs
            x3f = RE_d["T3_full5+ext"][i] / Rs
            m_pos = x3f > 0.0
            row = dict(
                RL=float(Rm),
                T1_mean=weighted_mean(RE_d["T1_prof"][i] / Rs, w),
                T2b_mean=weighted_mean(RE_d["T2_bulk"][i] / Rs, w),
                T2f_mean=weighted_mean(x2f, w),
                T2f_med=weighted_quantile(x2f, w, 0.5),
                T2f_f0=float(np.sum(w * (x2f == 0.0)) / sw),
                T2f_flt06=float(np.sum(w * (x2f < 0.6)) / sw),
                T3g_mean=weighted_mean(RE_d["T3_full5_geom"][i] / Rs, w),
                T3f_mean=weighted_mean(x3f, w),
                T3f_mean_pos=weighted_mean(x3f[m_pos], w[m_pos]) if np.any(m_pos) else 0.0,
                T3f_med=weighted_quantile(x3f, w, 0.5),
                T3f_p10=weighted_quantile(x3f, w, 0.1),
                T3f_p90=weighted_quantile(x3f, w, 0.9),
                T3f_f0=float(np.sum(w * (x3f == 0.0)) / sw),
                T3f_flt06=float(np.sum(w * (x3f < 0.6)) / sw),
                T3f_fgt1=float(np.sum(w * (x3f > 1.0)) / sw),
                T3f_shrink=weighted_shrink_decomp(x3f, w),
            )
            tbl.append(row)
        summary["rl_table"] = tbl

        # Save conditional histograms & fine CDFs for Fig. 2 and distribution comparison vs 192^3 PM
        hists = {}
        bins = np.linspace(0.0, 1.25, 26)
        for RL_t in [14.5, 25.5, 35.5]:
            ii = int(np.argmin(np.abs(RL_m - RL_t)))
            Rs = RL_m[ii] * eta
            w = w_l[ii]
            sw = float(np.sum(w))
            x3f = RE_d["T3_full5+ext"][ii] / Rs
            h, _ = np.histogram(x3f, bins=bins, weights=w, density=True)
            hists[f"{RL_t:.1f}"] = {
                "edges": bins.tolist(),
                "pdf": h.tolist(),
                "mean": weighted_mean(x3f, w),
                "med": weighted_quantile(x3f, w, 0.5),
                "p10": weighted_quantile(x3f, w, 0.1),
                "p90": weighted_quantile(x3f, w, 0.9),
                "f0": float(np.sum(w * (x3f == 0.0)) / sw),
                "f_lt06": float(np.sum(w * (x3f < 0.6)) / sw),
                "f_gt1": float(np.sum(w * (x3f > 1.0)) / sw),
                "moments_1_5": {str(p): float(np.sum(w * (x3f**p)) / sw) for p in [1, 2, 3, 4, 5]},
            }
        summary["cond_hists"] = hists

        cdf_grid = np.linspace(0.0, 1.5, 301)
        cdfs = {}
        for RL_t in [12.5, 14.5, 17.5, 20.5, 25.5, 30.5, 35.5]:
            ii = int(np.argmin(np.abs(RL_m - RL_t)))
            Rs = RL_m[ii] * eta
            x3f = RE_d["T3_full5+ext"][ii] / Rs
            cdfs[f"{RL_t:.1f}"] = weighted_cdf_on_grid(x3f, w_l[ii], cdf_grid)
        summary["cdf_grid"] = cdf_grid.tolist()
        summary["cond_cdfs"] = cdfs

        # Robustness checks: Eq. (16) Lagrangian VSF & sigma_8=0.830 (Planck 2013)
        ev_eq16 = eval_chi2(RL_m, RE_d["T3_full5+ext"], w_l, eta, v24, spl, rmin_spl, rmax_spl, use_eq16=True)
        ev_eq16_m0 = eval_chi2(RL_m, [np.full_like(RE_d["T1_prof"][i], RL_m[i] * eta) for i in range(len(RL_m))], w_l, eta, v24, spl, rmin_spl, rmax_spl, use_eq16=True)
        summary["sensitivity"] = {"Eq16_T3f": ev_eq16, "Eq16_M0": ev_eq16_m0}

        # High-RL (35..55) decomposition for understanding STD [40, 64) residuals
        print("\n  Selected R_L mapping summary:")
        for r in tbl:
            if r["RL"] in (12.5, 14.5, 17.5, 20.5, 25.5, 30.5, 35.5, 40.5, 45.5, 50.5, 55.5):
                print(
                    f"    RL={r['RL']:4.1f}: T1={r['T1_mean']:.3f} T2b={r['T2b_mean']:.3f} "
                    f"T2f={r['T2f_mean']:.3f}(f0={r['T2f_f0']:.3f},f<0.6={r['T2f_flt06']:.3f}) T3g={r['T3g_mean']:.3f} "
                    f"T3f={r['T3f_mean']:.3f}(med={r['T3f_med']:.3f},f0={r['T3f_f0']:.3f},f<0.6={r['T3f_flt06']:.3f})"
                )

        # Save main summary immediately
        with open(os.path.join(OUT_DIR, "theory_main.json"), "w") as f:
            json.dump(summary, f, indent=2)
        print("  Saved data/theory_main.json")

    if args.mode in ("all", "conv"):
        print("\n=== CONVERGENCE, R_env, R_scan, SEED SEM, sigma_8, REDSHIFT & THRESHOLD SUITES ===")
        conv = {}

        # A. Numerical convergence (+1 step beyond baseline!)
        conv_rows = []
        for label, nR, mk, nRs, nang in [
            ("coarse",   64,  600,  31,  8),
            ("medium",   96,  1200, 45, 12),
            ("baseline", 128, 2500, 61, 14),
            ("plus1",    192, 3000, 81, 18),
        ]:
            RL_c, RE_c, w_c, et_c, dg_c = run_model_grid(
                n_Rgrid=nR, n_keep=mk, n_Rscan=nRs, n_ang=nang, R_env_mult=2.0, seed=2026, do_T3=1, all_models=0
            )
            ev2 = eval_chi2(RL_c, RE_c["T2_full5"], w_c, et_c, v24, spl, rmin_spl, rmax_spl)
            ev3 = eval_chi2(RL_c, RE_c["T3_full5+ext"], w_c, et_c, v24, spl, rmin_spl, rmax_spl)
            evg = eval_chi2(RL_c, RE_c["T3_full5_geom"], w_c, et_c, v24, spl, rmin_spl, rmax_spl)
            i14 = int(np.argmin(np.abs(RL_c - 14.5)))
            i25 = int(np.argmin(np.abs(RL_c - 25.5)))
            i35 = int(np.argmin(np.abs(RL_c - 35.5)))
            i45 = int(np.argmin(np.abs(RL_c - 45.5)))
            row = dict(
                label=label, nR=nR, mk=mk, nRs=nRs, nang=nang,
                T2f_hr=ev2["hr"]["chi2"], T2f_std=ev2["standard"]["chi2"], T2f_tot=ev2["total_chi2"],
                T3g_hr=evg["hr"]["chi2"], T3g_std=evg["standard"]["chi2"], T3g_tot=evg["total_chi2"],
                T3f_hr=ev3["hr"]["chi2"], T3f_std=ev3["standard"]["chi2"], T3f_tot=ev3["total_chi2"],
                r14=weighted_mean(RE_c["T3_full5+ext"][i14] / (RL_c[i14] * et_c), w_c[i14]),
                r25=weighted_mean(RE_c["T3_full5+ext"][i25] / (RL_c[i25] * et_c), w_c[i25]),
                r35=weighted_mean(RE_c["T3_full5+ext"][i35] / (RL_c[i35] * et_c), w_c[i35]),
                r45=weighted_mean(RE_c["T3_full5+ext"][i45] / (RL_c[i45] * et_c), w_c[i45]),
                max_pin_hi=max(d["pin_hi"] for d in dg_c),
                max_pin_lo=max(d["pin_lo"] for d in dg_c),
            )
            conv_rows.append(row)
            print(f"  {label:8s}: r@(14.5,25.5,35.5,45.5)=({row['r14']:.4f},{row['r25']:.4f},{row['r35']:.4f},{row['r45']:.4f}) | T2f={row['T2f_tot']:.1f} T3g={row['T3g_tot']:.1f} T3f=({row['T3f_hr']:.1f}+{row['T3f_std']:.1f}={row['T3f_tot']:.1f})")
        conv["grid_conv"] = conv_rows

        # B. 4-seed MC variance check at mk=1200 (apples-to-apples)
        seed_rows = []
        ev_r20_cache = None
        for sd in [101, 202, 303, 2026]:
            RL_s, RE_s, w_s, et_s, _ = run_model_grid(128, 1200, 61, 14, 2.0, seed=sd, do_T3=1, all_models=0, verbose=False)
            ev3 = eval_chi2(RL_s, RE_s["T3_full5+ext"], w_s, et_s, v24, spl, rmin_spl, rmax_spl)
            if sd == 2026:
                evg_20 = eval_chi2(RL_s, RE_s["T3_full5_geom"], w_s, et_s, v24, spl, rmin_spl, rmax_spl)
                ev_r20_cache = (evg_20, ev3)
            seed_rows.append(dict(seed=sd, hr=ev3["hr"]["chi2"], std=ev3["standard"]["chi2"], tot=ev3["total_chi2"],
                                  hr_res=ev3["hr"]["res"], std_res=ev3["standard"]["res"]))
            print(f"  seed={sd:4d}: T3f HR={ev3['hr']['chi2']:.1f}, STD={ev3['standard']['chi2']:.1f}, TOT={ev3['total_chi2']:.1f}")
        conv["seed_sem"] = seed_rows

        # C. R_env sensitivity at IDENTICAL mk=1200 (reusing R_env=2.0, seed=2026)!
        renv_rows = []
        for Renv in [1.5, 2.0, 2.5, 3.0, 4.0]:
            if Renv == 2.0 and ev_r20_cache is not None:
                evg, ev3 = ev_r20_cache
            else:
                RL_e, RE_e, w_e, et_e, _ = run_model_grid(128, 1200, 61, 14, Renv, seed=2026, do_T3=1, all_models=0, verbose=False)
                ev3 = eval_chi2(RL_e, RE_e["T3_full5+ext"], w_e, et_e, v24, spl, rmin_spl, rmax_spl)
                evg = eval_chi2(RL_e, RE_e["T3_full5_geom"], w_e, et_e, v24, spl, rmin_spl, rmax_spl)
            renv_rows.append(dict(R_env=Renv, T3g_hr=evg["hr"]["chi2"], T3g_std=evg["standard"]["chi2"], T3g_tot=evg["total_chi2"],
                                  T3f_hr=ev3["hr"]["chi2"], T3f_std=ev3["standard"]["chi2"], T3f_tot=ev3["total_chi2"]))
            print(f"  R_env={Renv:.1f}: T3g={evg['total_chi2']:.1f} | T3f HR={ev3['hr']['chi2']:.1f}, STD={ev3['standard']['chi2']:.1f}, TOT={ev3['total_chi2']:.1f}")
        conv["renv_sens"] = renv_rows

        # D. R_scan boundary test ([0.05, 2.50] vs [0.10, 1.80])
        RL_b, RE_b, w_b, et_b, dg_b = run_model_grid(128, 2000, 99, 14, 2.0, R_scan_lo=0.05, R_scan_hi=2.50, seed=2026, do_T3=1, all_models=0, verbose=False)
        ev_b = eval_chi2(RL_b, RE_b["T3_full5+ext"], w_b, et_b, v24, spl, rmin_spl, rmax_spl)
        conv["rscan_wide"] = dict(hr=ev_b["hr"]["chi2"], std=ev_b["standard"]["chi2"], tot=ev_b["total_chi2"],
                                  max_pin_hi=max(d["pin_hi"] for d in dg_b), max_pin_lo=max(d["pin_lo"] for d in dg_b))
        print(f"  R_scan [0.05, 2.50]: T3f HR={ev_b['hr']['chi2']:.1f}, STD={ev_b['standard']['chi2']:.1f}, TOT={ev_b['total_chi2']:.1f}, max_pin=({conv['rscan_wide']['max_pin_lo']:.4f},{conv['rscan_wide']['max_pin_hi']:.4f})")

        # E. sigma_8 = 0.830 sensitivity check
        pks_083 = (0.830 / cosmo.sigma8_z0())**2
        RL_s8, RE_s8, w_s8, et_s8, _ = run_model_grid(128, 2000, 61, 14, 2.0, seed=2026, do_T3=1, pk_scale=pks_083, all_models=0, verbose=False)
        ev_s8 = eval_chi2(RL_s8, RE_s8["T3_full5+ext"], w_s8, et_s8, v24, spl, rmin_spl, rmax_spl)
        conv["sigma8_0830"] = dict(pk_scale=float(pks_083), hr=ev_s8["hr"]["chi2"], std=ev_s8["standard"]["chi2"], tot=ev_s8["total_chi2"])
        print(f"  sigma_8=0.830: T3f HR={ev_s8['hr']['chi2']:.1f}, STD={ev_s8['standard']['chi2']:.1f}, TOT={ev_s8['total_chi2']:.1f}")

        # F. Redshift scaling: BOTH fixed d_E = -0.409 (shows exact convergence -> 1.000!) AND fixed nu!
        z_fixed_dE = []
        for z_t in [0.0, 0.5, 1.0, 2.0]:
            Dz = cosmo.growth_D(1.0 / (1.0 + z_t))
            # At fixed dE = -0.409, linear threshold at redshift z is d_v(z) = -0.623 (always -0.623 in z-units! D_z lowers sigma(R)!)
            RL_z, RE_z, w_z, et_z, _ = run_model_grid(96, 1200, 51, 12, 2.0, z=z_t, d_v=-0.623, d_E_th=-0.409, seed=101, do_T3=1, RL_min=12.5, RL_max=45.5, all_models=0, verbose=False)
            vals = {}
            for rt in [14.5, 25.5, 35.5]:
                ii = int(np.argmin(np.abs(RL_z - rt)))
                vals[f"{rt:.1f}"] = weighted_mean(RE_z["T3_full5+ext"][ii] / (RL_z[ii] * et_z), w_z[ii])
            z_fixed_dE.append(dict(z=z_t, D_z=float(Dz), d_v=-0.623, d_E=-0.409, mean_ratio=vals))
            print(f"  fixed dE=-0.409 z={z_t:.1f} (D={Dz:.3f}): T3f/Rs@(14.5,25.5,35.5)=({vals['14.5']:.3f},{vals['25.5']:.3f},{vals['35.5']:.3f})")
        conv["z_fixed_dE"] = z_fixed_dE

        z_fixed_nu = []
        for z_t in [0.0, 1.0, 2.0]:
            Dz = cosmo.growth_D(1.0 / (1.0 + z_t))
            dv_z = -0.623 * Dz
            de_z = (1.0 - dv_z / cosmo.C_SPH_DEFAULT)**(-cosmo.C_SPH_DEFAULT) - 1.0
            RL_z, RE_z, w_z, et_z, _ = run_model_grid(96, 1200, 51, 12, 2.0, z=z_t, d_v=dv_z, d_E_th=de_z, seed=101, do_T3=1, RL_min=12.5, RL_max=45.5, all_models=0, verbose=False)
            vals = {}
            for rt in [14.5, 25.5, 35.5]:
                ii = int(np.argmin(np.abs(RL_z - rt)))
                vals[f"{rt:.1f}"] = weighted_mean(RE_z["T3_full5+ext"][ii] / (RL_z[ii] * et_z), w_z[ii])
            z_fixed_nu.append(dict(z=z_t, D_z=float(Dz), d_v=float(dv_z), d_E=float(de_z), mean_ratio=vals))
            print(f"  fixed nu       z={z_t:.1f} (dv={dv_z:+.3f}, dE={de_z:+.3f}): T3f/Rs@(14.5,25.5,35.5)=({vals['14.5']:.3f},{vals['25.5']:.3f},{vals['35.5']:.3f})")
        conv["z_fixed_nu"] = z_fixed_nu

        # G. Threshold dependence at z=0 (Table 1 of Verza+24!)
        th_rows = []
        for dl, de in [(-0.388, -0.294), (-0.623, -0.409), (-0.858, -0.497), (-1.253, -0.603), (-1.812, -0.702)]:
            RL_t, RE_t, w_t, et_t, _ = run_model_grid(96, 1200, 51, 12, 2.0, z=0.0, d_v=dl, d_E_th=de, seed=101, do_T3=1, RL_min=12.5, RL_max=45.5, all_models=0, verbose=False)
            vals = {}
            for rt in [14.5, 25.5, 35.5]:
                ii = int(np.argmin(np.abs(RL_t - rt)))
                vals[f"{rt:.1f}"] = weighted_mean(RE_t["T3_full5+ext"][ii] / (RL_t[ii] * et_t), w_t[ii])
            th_rows.append(dict(d_v=dl, d_E=de, mean_ratio=vals))
            print(f"  thresh z=0 dv={dl:+.3f} dE={de:+.3f}: T3f/Rs@(14.5,25.5,35.5)=({vals['14.5']:.3f},{vals['25.5']:.3f},{vals['35.5']:.3f})")
        conv["thresh_z0"] = th_rows

        with open(os.path.join(OUT_DIR, "theory_conv.json"), "w") as f:
            json.dump(conv, f, indent=2)
        print("  Saved data/theory_conv.json")


if __name__ == "__main__":
    main()
