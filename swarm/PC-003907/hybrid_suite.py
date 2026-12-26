#!/usr/bin/env python3
"""Complete high-precision production suite for PC-003907.
Uses SciPy FORTRAN L-BFGS-B + SuperLU (MMD_AT_PLUS_A) damped Newton polish
to hit ||f||_inf ~ 1e-14 in seconds per chain, followed by exact H-preconditioned
Barzilai-Borwein minimization for quartic, cubic, and PHM NQEs, bulk dipole
responses, hybridization subspace checks, exact dU(s) contact-breaking checks,
and ensemble-averaged radial profiles.

Runs <= 2 worker processes with OMP_NUM_THREADS=1 per process."""
import argparse, csv, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import nqe_solver as ns
import energy_curve as ec

def make_pair_cache(dim, N, L, rad, pos, skin=0.25):
    rmax = 2.0 * float(rad.max()) + skin
    pw = np.mod(pos, L)
    if L >= 3.0 * rmax:
        pairs = cKDTree(pw, boxsize=L).query_pairs(r=rmax, output_type="ndarray")
        if len(pairs) == 0:
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), pw.copy()
        return pairs[:, 0], pairs[:, 1], pw.copy()
    ii, jj = np.triu_indices(N, k=1)
    return ii, jj, pw.copy()

def eval_state_cached(dim, N, hk, L, alpha, rad, pos, cache):
    ii0, jj0, ref = cache
    if len(ii0) == 0:
        return 0.0, 0.0, np.zeros(N * dim), None
    pw = np.mod(pos, L)
    dx = pw[jj0] - pw[ii0]
    dx -= L * np.rint(dx / L)
    r2 = np.sum(dx * dx, axis=1)
    l0 = rad[ii0] + rad[jj0]
    m = r2 < l0 * l0
    if not np.any(m):
        return 0.0, 0.0, np.zeros(N * dim), None
    ii, jj, dx, r2, l0 = ii0[m], jj0[m], dx[m], r2[m], l0[m]
    r = np.sqrt(r2)
    d = l0 - r
    keep = d > 0.0
    ii, jj, dx, r, l0, d = ii[keep], jj[keep], dx[keep], r[keep], l0[keep], d[keep]
    if hk and alpha == 2.0:
        phi = 0.5 * d * d
        g1 = -d
        g2 = np.ones_like(d)
    else:
        invl = 1.0 / l0
        x = d * invl
        phi = (1.0 / alpha) * (x ** alpha)
        g1 = -invl * (x ** (alpha - 1.0))
        g2 = (alpha - 1.0) * (invl ** 2) * (x ** (alpha - 2.0))
    U = float(np.sum(phi))
    P = float(np.sum((-g1) * r)) / (dim * (L ** dim))
    ir = 1.0 / r
    psi1 = g1 * ir
    psi2 = g2 * ir * ir - g1 * ir * ir * ir
    fe = psi1[:, None] * dx
    g = np.zeros((N, dim), dtype=np.float64)
    np.add.at(g, jj, fe)
    np.add.at(g, ii, -fe)
    ct = dict(i=ii, j=jj, dx=dx, psi1=psi1, psi2=psi2, r=r, l0=l0, ov=d, g2=g2, phi=phi)
    return U, P, g.ravel(), ct

def build_H(dim, N, ct):
    i, j = ct["i"].astype(np.int64), ct["j"].astype(np.int64)
    dx, psi1, psi2 = ct["dx"], ct["psi1"], ct["psi2"]
    K = psi2[:, None, None] * (dx[:, :, None] * dx[:, None, :])
    for a in range(dim):
        K[:, a, a] += psi1
    rows, cols, vals = [], [], []
    for a in range(dim):
        ia, ja = i * dim + a, j * dim + a
        for b in range(dim):
            ib, jb = i * dim + b, j * dim + b
            kab = K[:, a, b]
            rows.extend([ia, ja, ia, ja])
            cols.extend([ib, jb, jb, ib])
            vals.extend([kab, kab, -kab, -kab])
    ndof = N * dim
    H = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(ndof, ndof)).tocsc()
    return 0.5 * (H + H.T)

def newton_polish(dim, N, hk, L, alpha, rad, pos, g_tol=1e-13, max_it=25, skin=0.25):
    pos = np.mod(pos.copy(), L)
    ndof = N * dim
    I = sp.eye(ndof, format="csc")
    cache = make_pair_cache(dim, N, L, rad, pos, skin=skin)
    U, P, g, ct = eval_state_cached(dim, N, hk, L, alpha, rad, pos, cache)
    if ct is None:
        return pos, U, P, 0.0, ct, True, 0
    gn = float(np.max(np.abs(g)))
    lam = 0.0
    k_typ = float(np.median(ct["g2"])) if len(ct["g2"]) else 1.0
    for it in range(1, max_it + 1):
        if gn <= g_tol:
            return pos, U, P, gn, ct, True, it
        H = build_H(dim, N, ct)
        cur_lam = max(lam, 1e-11 * k_typ)
        dx = None
        for _ in range(12):
            try:
                lu = spla.splu((H + cur_lam * I).tocsc(), permc_spec="MMD_AT_PLUS_A")
                cand = lu.solve(-g)
            except Exception:
                cur_lam = max(cur_lam * 10.0, 1e-6 * k_typ)
                continue
            gd = float(g @ cand)
            if np.isfinite(gd) and gd < 0.0:
                dx = cand
                break
            cur_lam = max(cur_lam * 10.0, 1e-5 * k_typ)
        if dx is None:
            break
        dmax = float(np.max(np.abs(dx)))
        st = min(1.0, 0.05 / dmax) if dmax > 0.05 else 1.0
        gd = float(g @ dx)
        accepted = False
        for _ in range(20):
            pn = np.mod(pos + (st * dx).reshape(N, dim), L)
            # Rebuild cache if moved far
            disp = pn - cache[2]
            disp -= L * np.rint(disp / L)
            if np.max(np.sum(disp * disp, axis=1)) > (0.4 * skin) ** 2:
                cache = make_pair_cache(dim, N, L, rad, pn, skin=skin)
            Un, Pn, gnv, ctn = eval_state_cached(dim, N, hk, L, alpha, rad, pn, cache)
            if Un <= U + 1e-4 * st * gd or (Un <= U and float(np.max(np.abs(gnv))) < gn):
                pos, U, P, g, ct = pn, Un, Pn, gnv, ctn
                gn = float(np.max(np.abs(g)))
                lam = 0.0 if (st >= 0.99 and cur_lam <= 1e-10 * k_typ) else (cur_lam * 0.2 if st >= 0.5 else max(cur_lam * 2.0, 1e-9 * k_typ))
                accepted = True
                break
            st *= 0.5
        if not accepted:
            if cur_lam < 1.0 * k_typ:
                lam = max(cur_lam * 10.0, 1e-5 * k_typ)
                continue
            break
        if ct is None:
            return pos, U, P, 0.0, None, True, it
    return pos, U, P, gn, ct, (gn <= g_tol), max_it

def min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=1e-13, lb_gtol=1e-6, lb_maxit=1500, use_newton=True):
    skin = 0.25
    cache = [make_pair_cache(dim, N, L, rad, pos, skin=skin)]
    def fg(x):
        xr = x.reshape(N, dim)
        disp = xr - cache[0][2]
        disp -= L * np.rint(disp / L)
        if np.max(np.sum(disp * disp, axis=1)) > (0.4 * skin) ** 2:
            cache[0] = make_pair_cache(dim, N, L, rad, xr, skin=skin)
        U, P, g, ct = eval_state_cached(dim, N, hk, L, alpha, rad, xr, cache[0])
        return U, g
    res = opt.minimize(fg, np.mod(pos, L).ravel(), jac=True, method="L-BFGS-B",
                       options=dict(gtol=lb_gtol, ftol=0.0, maxcor=20, maxiter=lb_maxit))
    x = np.mod(res.x.reshape(N, dim), L)
    c_final = make_pair_cache(dim, N, L, rad, x, skin=skin)
    U, P, g, ct = eval_state_cached(dim, N, hk, L, alpha, rad, x, c_final)
    gn = float(np.max(np.abs(g)))
    if gn <= g_tol or not use_newton:
        return x, U, P, gn, ct, (gn <= g_tol)
    x, U, P, gn, ct, ok, it = newton_polish(dim, N, hk, L, alpha, rad, x, g_tol=g_tol, max_it=20)
    if not ok:
        # One tighter L-BFGS-B + Newton pass handles tricky contact-change stalls cleanly!
        cache[0] = make_pair_cache(dim, N, L, rad, x, skin=skin)
        res = opt.minimize(fg, x.ravel(), jac=True, method="L-BFGS-B",
                           options=dict(gtol=max(1e-11, g_tol * 5.0), ftol=0.0, maxcor=25, maxiter=2500))
        x = np.mod(res.x.reshape(N, dim), L)
        x, U, P, gn, ct, ok, it = newton_polish(dim, N, hk, L, alpha, rad, x, g_tol=g_tol, max_it=25)
    return x, U, P, gn, ct, ok

def remove_rattlers(dim, N, hk, L, alpha, rad, pos):
    while True:
        c = make_pair_cache(dim, N, L, rad, pos, skin=0.05)
        _, _, _, ct = eval_state_cached(dim, N, hk, L, alpha, rad, pos, c)
        if ct is None:
            return 0, rad[:0], pos[:0]
        deg = np.bincount(ct["i"], minlength=N) + np.bincount(ct["j"], minlength=N)
        keep = deg >= (dim + 1)
        if np.all(keep):
            return N, rad, pos
        N = int(np.sum(keep))
        rad = rad[keep]; pos = pos[keep]
        if N == 0:
            return 0, rad, pos

def make_ops_mmd(dim, N, hk, L, alpha, rad, pos, build_lu=True):
    ops = ns.PackingOps(dim, N, hk, L, alpha, rad, pos, build_lu=False)
    if build_lu:
        ops.shift_lu = 1e-13 * ops.dmax
        ops.lu = spla.splu((ops.H + ops.shift_lu * sp.eye(ops.ndof, format="csc")).tocsc(),
                           permc_spec="MMD_AT_PLUS_A")
    return ops

def compute_profiles(ops, z, rbins_edge):
    ct = ops.ct
    dim, N = ops.dim, ops.N
    Z = z.reshape(N, dim)
    n2 = np.sum(Z * Z, axis=1)
    dz = Z[ct["j"]] - Z[ct["i"]]
    p = np.sum(ct["dx"] * dz, axis=1)
    b = np.sum(dz * dz, axis=1)
    be = ct["psi2"] * p * p + ct["psi1"] * b
    dE = np.zeros(N, dtype=np.float64)
    np.add.at(dE, ct["i"], 0.25 * be)
    np.add.at(dE, ct["j"], 0.25 * be)
    core_i = int(np.argmin(dE)) if np.min(dE) < 0.0 else int(np.argmax(n2))
    dr_vec = ops.pos - ops.pos[core_i]
    dr_vec -= ops.L * np.rint(dr_vec / ops.L)
    dist = np.linalg.norm(dr_vec, axis=1)
    nb = len(rbins_edge) - 1
    bw = rbins_edge[1] - rbins_edge[0]
    rmax = rbins_edge[-1]
    msk = dist < rmax
    bi = np.clip((dist[msk] / bw).astype(np.int64), 0, nb - 1)
    cnt = np.bincount(bi, minlength=nb).astype(np.float64)
    sE = np.bincount(bi, weights=dE[msk], minlength=nb)
    sN2 = np.bincount(bi, weights=n2[msk], minlength=nb)
    scaleE = abs(float(dE[core_i])) if dE[core_i] < 0.0 else max(float(np.max(np.abs(dE))), 1e-30)
    return cnt, sE, sE / scaleE, sN2

def process_seed(task):
    tag, dim, N, alpha, seed, pressures, n_low, n_dip, out_dir = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    t0 = time.time()
    hk = (alpha == 2.0)
    use_lu = (dim == 2) or (N <= 4500)

    rng_g = np.random.default_rng(seed)
    rad = np.array([0.5] * (N // 2) + [0.7] * (N - N // 2), dtype=np.float64)
    rng_g.shuffle(rad)
    vpart = float(np.sum(np.pi * rad**2 if dim == 2 else (4.0 / 3.0) * np.pi * rad**3))
    phi0 = (1.02 if dim == 2 else 0.84) if hk else (1.15 if dim == 2 else 0.92)
    L = (vpart / phi0) ** (1.0 / dim)
    pos = rng_g.uniform(0.0, L, size=(N, dim))
    pos, U, P, gn, ct, ok = min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=1e-9, lb_gtol=1e-6, lb_maxit=1500, use_newton=use_lu)

    pressures = sorted(pressures, reverse=True)
    bexp = alpha - 1.0
    B_est = 0.55 if dim == 2 else 0.45

    pack_rows, mode_rows, dip_rows = [], [], []
    profiles = {}
    rbins = np.arange(0.0, 60.5, 0.5)
    nb = len(rbins) - 1
    rng_d = np.random.default_rng(100000 * seed + 17 * N + 3 * dim)

    def acc_prof(p_s, kind, ops, z):
        cnt, sE, sEn, sN2 = compute_profiles(ops, z, rbins)
        valid = cnt > 0
        key = f"N{N}|{p_s}|{kind}"
        if key not in profiles:
            profiles[key] = dict(n_modes=0, sum_avgE=np.zeros(nb), sum_avgEn=np.zeros(nb),
                                 sum_avgN2=np.zeros(nb), sum_cnt_valid=np.zeros(nb),
                                 sum_sE=np.zeros(nb), sum_cnt=np.zeros(nb))
        pr = profiles[key]
        pr["n_modes"] += 1
        pr["sum_avgE"][valid] += sE[valid] / cnt[valid]
        pr["sum_avgEn"][valid] += sEn[valid] / cnt[valid]
        pr["sum_avgN2"][valid] += sN2[valid] / cnt[valid]
        pr["sum_cnt_valid"][valid] += 1.0
        pr["sum_sE"] += sE
        pr["sum_cnt"] += cnt

    t_gen_tot = 0.0
    for pt in pressures:
        tg0 = time.time()
        g_stop = max(1e-14, 1e-8 * pt)
        lb_g = max(1e-9, 1e-3 * pt)
        L_lo = P_lo = pos_lo = None
        L_hi = P_hi = pos_hi = None
        if P > pt: L_lo, P_lo, pos_lo = L, P, pos.copy()
        else:      L_hi, P_hi, pos_hi = L, P, pos.copy()
        for outer in range(10):
            if abs(P - pt) <= 0.04 * pt and gn <= g_stop:
                break
            if abs(P - pt) <= 0.04 * pt:
                pos, U, P, gn, ct, ok = min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=g_stop, lb_gtol=lb_g, lb_maxit=1500, use_newton=use_lu)
                if abs(P - pt) <= 0.04 * pt:
                    break
            if L_lo is not None and L_hi is not None:
                if P_hi <= 1e-20 or outer % 3 == 2:
                    Ln = 0.5 * (L_lo + L_hi)
                else:
                    w = float(np.clip((np.log(pt) - np.log(P_hi)) / (np.log(P_lo) - np.log(P_hi)), 0.15, 0.85))
                    Ln = L_hi + w * (L_lo - L_hi)
                bL, bp = (L_lo, pos_lo) if abs(Ln - L_lo) < abs(Ln - L_hi) else (L_hi, pos_hi)
                pos = bp * (Ln / bL); L = Ln
            else:
                if P <= 1e-18: dlnL = -0.005
                else:
                    dp1 = (P / B_est) ** (1.0 / bexp)
                    dp2 = (pt / B_est) ** (1.0 / bexp)
                    dlnL = (1.0 / dim) * float(np.clip((dp1 - dp2) * 0.92, -0.04, 0.04))
                Ln = L * np.exp(dlnL)
                pos = pos * (Ln / L); L = Ln
            gt_cur = g_stop if abs(P - pt) < 0.12 * pt else max(1e-9, 1e-4 * pt)
            pos, U, P, gn, ct, ok = min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=gt_cur, lb_gtol=lb_g, lb_maxit=1500, use_newton=use_lu)
            if P > pt:
                if L_lo is None or L > L_lo: L_lo, P_lo, pos_lo = L, P, pos.copy()
            else:
                if L_hi is None or L < L_hi: L_hi, P_hi, pos_hi = L, P, pos.copy()
        if gn > g_stop:
            pos, U, P, gn, ct, ok = min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=g_stop, lb_gtol=max(1e-10, g_stop*10), lb_maxit=2000, use_newton=use_lu)
        t_gen_tot += time.time() - tg0

        N_nr, rad_nr, pos_nr = remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
        if N_nr < max(50, int(0.5 * N)):
            continue
        ops = make_ops_mmd(dim, N_nr, hk, L, alpha, rad_nr, pos_nr, build_lu=use_lu)
        nct = len(ops.ct["i"])
        z_mean = 2.0 * nct / N_nr
        dz_raw = z_mean - 2.0 * dim
        dz_iso = z_mean - 2.0 * dim + (2.0 * dim - 2.0) / N_nr
        mean_k_eff = float(np.mean(ops.ct["g2"]))
        mu, mu_b, mu_na = ops.shear_modulus()
        rho = N_nr / (L ** dim)
        c_s = np.sqrt(max(mu, 0.0) / rho) if mu > 0 else 0.0
        w_ph1 = 2.0 * np.pi * c_s / L
        evals, vecs, eres = ops.low_modes(k=n_low)
        lam1 = float(evals[0])
        if lam1 <= 0.0:
            # Tiny kick off saddle along unstable mode and re-minimize
            kick = (1e-4 * np.sqrt(max(pt, 1e-6)) / max(float(np.max(np.abs(vecs[0]))), 1e-6))
            pos_try = np.mod(pos.copy(), L)
            # Note: ops uses rattler-free indices; kick only if N_nr == N, else skip safely
            if N_nr == N:
                pos_try = np.mod(pos_nr + kick * vecs[0].reshape(N, dim), L)
                pos_try, U_t, P_t, gn_t, ct_t, ok_t = min_hybrid(dim, N, hk, L, alpha, rad_nr, pos_try, g_tol=g_stop, lb_gtol=lb_g, lb_maxit=1500, use_newton=use_lu)
                if gn_t <= max(1e-9, 1e-4 * pt) and abs(P_t - pt) <= 0.1 * pt:
                    pos = pos_try; rad = rad_nr; U, P, gn, ok = U_t, P_t, gn_t, ok_t
                    N_nr, rad_nr, pos_nr = remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
                    if N_nr >= max(50, int(0.5 * N)):
                        ops = make_ops_mmd(dim, N_nr, hk, L, alpha, rad_nr, pos_nr, build_lu=use_lu)
                        nct = len(ops.ct["i"])
                        z_mean = 2.0 * nct / N_nr
                        dz_raw = z_mean - 2.0 * dim
                        dz_iso = z_mean - 2.0 * dim + (2.0 * dim - 2.0) / N_nr
                        mean_k_eff = float(np.mean(ops.ct["g2"]))
                        mu, mu_b, mu_na = ops.shear_modulus()
                        rho = N_nr / (L ** dim)
                        c_s = np.sqrt(max(mu, 0.0) / rho) if mu > 0 else 0.0
                        w_ph1 = 2.0 * np.pi * c_s / L
                        evals, vecs, eres = ops.low_modes(k=n_low)
                        lam1 = float(evals[0])
        is_pd = (lam1 > 0.0) and (gn <= max(1e-9, 1e-4 * pt))
        pbuf = f"{pt:.0e}"
        pack_rows.append(dict(
            tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
            p_target=pt, p=P, L=L, phi=vpart / (L ** dim),
            U_per_N=float(np.sum(ops.ct["phi"])) / N, n_contacts=nct, z=z_mean,
            dz_raw=dz_raw, dz_iso=dz_iso, max_f=gn, conv=int(ok),
            mean_k_eff=mean_k_eff, mu=mu, mu_born=mu_b, mu_na=mu_na, c_s=c_s, w_ph1=w_ph1,
            lam1=lam1, w_min=float(np.sqrt(max(lam1, 0.0))), eig_res0=float(eres[0]), is_pd=int(is_pd),
            min_ov=float(np.min(ops.ct["ov"])), med_ov=float(np.median(ops.ct["ov"])),
        ))
        if not is_pd:
            continue

        # Save one representative packing? Skip to save disk; we can regenerate from seed deterministically!
        # Protocol A: lowest 3 modes
        q0_vec = None
        for m in range(min(3, n_low)):
            z0 = vecs[m]
            st0 = ops.analyze_mode(z0)
            w_h = st0["omega"]
            ratio_ph = w_h / w_ph1 if w_ph1 > 0 else np.nan
            # Typical contact breaking distance (median of ov / upar over opening contacts)
            dz_b = (z0.reshape(N_nr, dim)[ops.ct["j"]] - z0.reshape(N_nr, dim)[ops.ct["i"]])
            upar_b = np.sum(ops.ct["dx"] * dz_b, axis=1) / ops.ct["r"]
            pm0 = upar_b > 0
            s_bp_med0 = float(np.median(ops.ct["ov"][pm0] / upar_b[pm0])) if np.any(pm0) else np.nan
            mode_rows.append(dict(
                tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                w_ph1=w_ph1, mode_idx=m, kind="harm", ok=1, iters=0, eq_res=float(eres[m]),
                w_init=w_h, w_over_wph1=ratio_ph,
                ov_h=1.0, ov_q=np.nan, sub_proj=1.0, dw2_rel=0.0,
                **{k: st0[k] for k in ["kappa","omega","tau","chi","D_phm","Ne","chi_Ne","spm_ratio","xi1","xi2","xi3","xi_pi","f_neg_E","f_perp2","s_break_pos","s_break_neg","s_c","s_saddle_4"]},
                s_bp_med=s_bp_med0,
                s_valid_over_sc=np.nan, s_valid_over_sbp=np.nan, n_open_at_sc=-1, n_new_at_sc=-1,
                dU_rel_err_at_sc=np.nan, dU_rel_err_at_half_sc=np.nan, dU_at_sbp_over_V3=np.nan,
            ))
            if m == 0:
                acc_prof(pbuf, "harm0", ops, z0)

            rq = ops.minimize_nqe("quartic", z0, rtol=1e-10, max_iter=300)
            zq = rq["z"] if rq["ok"] else None
            if rq["ok"]:
                sq = ops.analyze_mode(zq)
                ov_qh = abs(float(zq @ z0))
                sub_q = float(np.sum((vecs @ zq) ** 2))
                dw2_q = (sq["kappa"] - st0["kappa"]) / sq["kappa"]
                mode_rows.append(dict(
                    tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                    p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                    w_ph1=w_ph1, mode_idx=m, kind="quartic", ok=1, iters=rq["iters"], eq_res=rq["eq_res"],
                    w_init=w_h, w_over_wph1=ratio_ph,
                    ov_h=ov_qh, ov_q=1.0, sub_proj=sub_q, dw2_rel=dw2_q,
                    **{k: sq[k] for k in ["kappa","omega","tau","chi","D_phm","Ne","chi_Ne","spm_ratio","xi1","xi2","xi3","xi_pi","f_neg_E","f_perp2","s_break_pos","s_break_neg","s_c","s_saddle_4"]},
                    s_bp_med=np.nan,
                    s_valid_over_sc=np.nan, s_valid_over_sbp=np.nan, n_open_at_sc=-1, n_new_at_sc=-1,
                    dU_rel_err_at_sc=np.nan, dU_rel_err_at_half_sc=np.nan, dU_at_sbp_over_V3=np.nan,
                ))
                if m == 0:
                    q0_vec = zq
                    acc_prof(pbuf, "quar0", ops, zq)
            else:
                mode_rows.append(dict(tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                    p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                    w_ph1=w_ph1, mode_idx=m, kind="quartic", ok=0, iters=rq["iters"], eq_res=rq["eq_res"],
                    w_init=w_h, w_over_wph1=ratio_ph))

            init_c = zq if zq is not None else z0
            rc = ops.minimize_nqe("cubic", init_c, rtol=1e-10, max_iter=350)
            if not rc["ok"] and zq is not None:
                rc = ops.minimize_nqe("cubic", z0, rtol=1e-10, max_iter=350)
            if rc["ok"]:
                zc = rc["z"]
                sc = ops.analyze_mode(zc)
                ov_ch = abs(float(zc @ z0))
                ov_cq = abs(float(zc @ zq)) if zq is not None else np.nan
                sub_c = float(np.sum((vecs @ zc) ** 2))
                dw2_c = (sc["kappa"] - st0["kappa"]) / sc["kappa"]
                dz_bc = (zc.reshape(N_nr, dim)[ops.ct["j"]] - zc.reshape(N_nr, dim)[ops.ct["i"]])
                upar_bc = np.sum(ops.ct["dx"] * dz_bc, axis=1) / ops.ct["r"]
                pmc = upar_bc > 0
                s_bp_medc = float(np.median(ops.ct["ov"][pmc] / upar_bc[pmc])) if np.any(pmc) else np.nan
                cv = {}
                if m == 0:
                    cv = ec.summarize_curve_validity(ops, zc, sc)
                    acc_prof(pbuf, "cubi0", ops, zc)
                mode_rows.append(dict(
                    tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                    p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                    w_ph1=w_ph1, mode_idx=m, kind="cubic", ok=1, iters=rc["iters"], eq_res=rc["eq_res"],
                    w_init=w_h, w_over_wph1=ratio_ph,
                    ov_h=ov_ch, ov_q=ov_cq, sub_proj=sub_c, dw2_rel=dw2_c,
                    **{k: sc[k] for k in ["kappa","omega","tau","chi","D_phm","Ne","chi_Ne","spm_ratio","xi1","xi2","xi3","xi_pi","f_neg_E","f_perp2","s_break_pos","s_break_neg","s_c","s_saddle_4"]},
                    s_bp_med=s_bp_medc,
                    s_valid_over_sc=cv.get("s_valid_over_sc", np.nan),
                    s_valid_over_sbp=cv.get("s_valid_over_sbp", np.nan),
                    n_open_at_sc=cv.get("n_open_at_sc", -1),
                    n_new_at_sc=cv.get("n_new_at_sc", -1),
                    dU_rel_err_at_sc=cv.get("dU_rel_err_at_sc", np.nan),
                    dU_rel_err_at_half_sc=cv.get("dU_rel_err_at_half_sc", np.nan),
                    dU_at_sbp_over_V3=cv.get("dU_at_sbp_over_V3", np.nan),
                ))
            else:
                mode_rows.append(dict(tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                    p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                    w_ph1=w_ph1, mode_idx=m, kind="cubic", ok=0, iters=rc["iters"], eq_res=rc["eq_res"],
                    w_init=w_h, w_over_wph1=ratio_ph))

            rp = ops.minimize_nqe("phm", z0, rtol=1e-10, max_iter=300)
            if rp["ok"]:
                zp = rp["z"]
                sp_ = ops.analyze_mode(zp)
                ov_ph = abs(float(zp @ z0))
                ov_pq = abs(float(zp @ zq)) if zq is not None else np.nan
                sub_p = float(np.sum((vecs @ zp) ** 2))
                dw2_p = (sp_["kappa"] - st0["kappa"]) / sp_["kappa"]
                if m == 0:
                    acc_prof(pbuf, "phm0", ops, zp)
                mode_rows.append(dict(
                    tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                    p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                    w_ph1=w_ph1, mode_idx=m, kind="phm", ok=1, iters=rp["iters"], eq_res=rp["eq_res"],
                    w_init=w_h, w_over_wph1=ratio_ph,
                    ov_h=ov_ph, ov_q=ov_pq, sub_proj=sub_p, dw2_rel=dw2_p,
                    **{k: sp_[k] for k in ["kappa","omega","tau","chi","D_phm","Ne","chi_Ne","spm_ratio","xi1","xi2","xi3","xi_pi","f_neg_E","f_perp2","s_break_pos","s_break_neg","s_c","s_saddle_4"]},
                    s_bp_med=np.nan,
                    s_valid_over_sc=np.nan, s_valid_over_sbp=np.nan, n_open_at_sc=-1, n_new_at_sc=-1,
                    dU_rel_err_at_sc=np.nan, dU_rel_err_at_half_sc=np.nan, dU_at_sbp_over_V3=np.nan,
                ))

        # Protocol B: bulk force-dipole responses and dipole-seeded NQEs
        if n_dip > 0 and nct > 0:
            cidxs = rng_d.choice(nct, size=min(n_dip, nct), replace=False)
            seen_q, seen_c = [], []
            for di, cidx in enumerate(cidxs):
                u, _ = ops.dipole_response(int(cidx))
                su = ops.analyze_mode(u)
                if di < 2:
                    acc_prof(pbuf, "dip", ops, u)
                rq = ops.minimize_nqe("quartic", u, rtol=1e-9, max_iter=250)
                zq = rq["z"] if rq["ok"] else None
                rc = ops.minimize_nqe("cubic", zq if zq is not None else u, rtol=1e-9, max_iter=300)
                zc = rc["z"] if rc["ok"] else None
                rp = ops.minimize_nqe("phm", u, rtol=1e-9, max_iter=250)
                zp = rp["z"] if rp["ok"] else None
                sq = ops.analyze_mode(zq) if zq is not None else {}
                sc = ops.analyze_mode(zc) if zc is not None else {}
                sp_ = ops.analyze_mode(zp) if zp is not None else {}
                is_new_q = 0
                if zq is not None and all(abs(float(zq @ v)) < 0.95 for v in seen_q):
                    seen_q.append(zq); is_new_q = 1
                is_new_c = 0
                if zc is not None and all(abs(float(zc @ v)) < 0.95 for v in seen_c):
                    seen_c.append(zc); is_new_c = 1
                ov_q_q0 = abs(float(zq @ q0_vec)) if (zq is not None and q0_vec is not None) else np.nan
                dip_rows.append(dict(
                    tag=tag, dim=dim, N=N, N_nr=N_nr, alpha=alpha, seed=seed,
                    p_target=pt, p=P, dz_iso=dz_iso, mean_k_eff=mean_k_eff,
                    dip_idx=di,
                    w_dip=su["omega"], Ne_dip=su["Ne"], xi1_dip=su["xi1"], xi2_dip=su["xi2"], xi3_dip=su["xi3"],
                    ok_q=int(rq["ok"]), w_q=sq.get("omega", np.nan), Ne_q=sq.get("Ne", np.nan),
                    chiNe_q=sq.get("chi_Ne", np.nan), xi1_q=sq.get("xi1", np.nan), xi2_q=sq.get("xi2", np.nan),
                    xi3_q=sq.get("xi3", np.nan), xi_pi_q=sq.get("xi_pi", np.nan),
                    ok_c=int(rc["ok"]), w_c=sc.get("omega", np.nan), Ne_c=sc.get("Ne", np.nan),
                    spm_c=sc.get("spm_ratio", np.nan), xi1_c=sc.get("xi1", np.nan),
                    s_c_c=sc.get("s_c", np.nan), s_bp_c=sc.get("s_break_pos", np.nan),
                    ok_p=int(rp["ok"]), w_p=sp_.get("omega", np.nan), Ne_p=sp_.get("Ne", np.nan),
                    xi1_p=sp_.get("xi1", np.nan),
                    ov_qc=abs(float(zq @ zc)) if (zq is not None and zc is not None) else np.nan,
                    ov_qp=abs(float(zq @ zp)) if (zq is not None and zp is not None) else np.nan,
                    ov_qu=abs(float(zq @ u)) if (zq is not None) else np.nan,
                    ov_q_q0=ov_q_q0, is_new_q=is_new_q, is_new_c=is_new_c,
                ))

    return dict(tag=tag, dim=dim, N=N, alpha=alpha, seed=seed,
                t_gen=t_gen_tot, t_tot=time.time() - t0,
                pack_rows=pack_rows, mode_rows=mode_rows, dip_rows=dip_rows,
                profiles=profiles)

def write_csv(path, rows):
    if not rows:
        return
    keys, seen = [], set()
    for r in rows:
        for k in r.keys():
            if k not in seen: seen.add(k); keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows: w.writerow(r)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", required=True, choices=["main2d", "big2d", "main3d", "hertz2d", "smoke"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", default=os.path.join(WORKDIR, "data"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    tasks = []
    if args.suite == "smoke":
        tasks = [("smoke2d", 2, 1024, 2.0, 1, [1e-1, 1e-2, 1e-3, 1e-4, 1e-5], 6, 4, args.out)]
    elif args.suite == "main2d":
        ps = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
        for s in range(1, 15):
            tasks.append(("harm2d", 2, 1024, 2.0, s, ps, 6, 8, args.out))
        for s in range(1, 9):
            tasks.append(("harm2d", 2, 4096, 2.0, 100 + s, ps, 6, 8, args.out))
    elif args.suite == "big2d":
        ps = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
        for s in range(1, 3):
            tasks.append(("harm2d", 2, 16384, 2.0, 200 + s, ps, 6, 6, args.out))
    elif args.suite == "main3d":
        ps = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
        for s in range(1, 9):
            tasks.append(("harm3d", 3, 1000, 2.0, 300 + s, ps, 6, 6, args.out))
        for s in range(1, 4):
            tasks.append(("harm3d", 3, 4000, 2.0, 400 + s, [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4], 6, 6, args.out))
    elif args.suite == "hertz2d":
        ps = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 1e-5]
        for s in range(1, 9):
            tasks.append(("hertz2d", 2, 1024, 2.5, 500 + s, ps, 6, 6, args.out))
        for s in range(1, 5):
            tasks.append(("hertz2d", 2, 4096, 2.5, 600 + s, ps, 6, 6, args.out))

    all_pack, all_mode, all_dip = [], [], []
    all_prof = {}
    t_start = time.time()
    print(f"Running suite={args.suite} tasks={len(tasks)} workers={args.workers}", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(process_seed, t) for t in tasks]
        done = 0
        for fut in as_completed(futs):
            r = fut.result()
            done += 1
            all_pack.extend(r["pack_rows"])
            all_mode.extend(r["mode_rows"])
            all_dip.extend(r["dip_rows"])
            for k, v in r["profiles"].items():
                if k not in all_prof:
                    all_prof[k] = {kk: vv.copy() if isinstance(vv, np.ndarray) else vv for kk, vv in v.items()}
                else:
                    all_prof[k]["n_modes"] += v["n_modes"]
                    for kk in ("sum_avgE", "sum_avgEn", "sum_avgN2", "sum_cnt_valid", "sum_sE", "sum_cnt"):
                        all_prof[k][kk] += v[kk]
            # Flush partial CSVs on every completion so nothing is lost
            print(f"[{done}/{len(tasks)}] {r['tag']} d={r['dim']} N={r['N']} s={r['seed']} n_pd={sum(x['is_pd'] for x in r['pack_rows'])}/{len(r['pack_rows'])} gen={r['t_gen']:.1f}s tot={r['t_tot']:.1f}s", flush=True)
            write_csv(os.path.join(args.out, f"{args.suite}_pack.csv"), all_pack)
            write_csv(os.path.join(args.out, f"{args.suite}_modes.csv"), all_mode)
            write_csv(os.path.join(args.out, f"{args.suite}_dipoles.csv"), all_dip)

    npz_d = {}
    for k, v in all_prof.items():
        safe = k.replace("|", "_").replace("-", "m").replace("+", "p").replace(".", "d")
        npz_d[f"{safe}__n"] = np.array([v["n_modes"]])
        for kk in ("sum_avgE", "sum_avgEn", "sum_avgN2", "sum_cnt_valid", "sum_sE", "sum_cnt"):
            npz_d[f"{safe}__{kk}"] = v[kk]
    np.savez_compressed(os.path.join(args.out, f"{args.suite}_profiles.npz"), **npz_d)
    print(f"DONE suite={args.suite} in {time.time()-t_start:.1f}s", flush=True)

if __name__ == "__main__":
    main()
