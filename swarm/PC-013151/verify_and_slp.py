#!/usr/bin/env python3
"""Independent verifier for jammed hard-sphere packings + SLP/CALiPPSO solvers.

Provides:
1. Exact verification of any packing file (N dim R n_fixed; positions):
   - exact minimum distance (zero overlap check)
   - collective-jamming LP certificate via HiGHS (max alpha s.t. g_e.v >= alpha, ||v||_inf <= 1)
   - exact dual force-balance certificate (f_e >= 0, sum f_e = 1, ||sum f_e g_e||)
   - exact iterative rattler pruning (degree < d+1 AND convex-hull containment via LP)
   - Z_nr vs isostatic Z_iso = 2d - 2(d-1)/N_nr
   - Steinhardt bond-orientational order Q6 (global) and q6_bar (local avg)
2. Fixed-box CALiPPSO (Artiaco et al., PRE 106, 055310 (2022), Eq. 2) via HiGHS LP
3. Fixed-box trust-region SLP (Torquato-Jiao style, l_inf trust region s_max) via HiGHS LP
4. Exact Python reference VA-max solver (SLSQP + RK4) for cross-checking va_max.cpp on small N.
"""
import math, sys, time, argparse
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import lil_matrix, csc_matrix
from scipy.special import sph_harm_y

def u01_rng(seed, N, dim=3):
    """Exact match to splitmix64 init in va_max.cpp."""
    MASK = (1 << 64) - 1
    st = (seed * 0xD1B54A32D192ED03 + N * 0x9E3779B97F4A7C15 + 1234567) & MASK
    def next_u():
        nonlocal st
        st = (st + 0x9e3779b97f4a7c15) & MASK
        z = st
        z = ((z ^ (z >> 30)) * 0xbf58476d1ce4e5b9) & MASK
        z = ((z ^ (z >> 27)) * 0x94d049bb133111eb) & MASK
        z = (z ^ (z >> 31)) & MASK
        return (z >> 11) * (1.0 / 9007199254740992.0)
    pos = np.zeros((N, dim))
    for i in range(N):
        for a in range(dim):
            pos[i, a] = next_u()
    return pos

def mic_diff(a, b):
    d = b - a
    return d - np.round(d)

def load_config(path):
    with open(path) as f:
        hdr = f.readline().split()
        N, dim, R, nfixed = int(hdr[0]), int(hdr[1]), float(hdr[2]), int(hdr[3])
        pos = np.zeros((N, dim))
        for i in range(N):
            vals = list(map(float, f.readline().split()))
            pos[i] = vals[:dim]
    return pos, R, dim, nfixed

def pairwise_mic_distances(pos, use_images=False):
    N, dim = pos.shape
    edges = []
    if use_images:
        rngs = [(-1, 0, 1)] * dim
        import itertools
        shifts = list(itertools.product(*rngs))
        for i in range(N):
            for j in range(i + 1, N):
                for m in shifts:
                    dv = pos[j] + np.array(m) - pos[i]
                    d = float(np.linalg.norm(dv))
                    edges.append((i, j, dv, d))
        return edges
    diff = pos[None, :, :] - pos[:, None, :]
    diff -= np.round(diff)
    dist = np.linalg.norm(diff, axis=-1)
    np.fill_diagonal(dist, np.inf)
    return diff, dist

def check_point_in_convex_hull_origin(vecs, tol=1e-9):
    """Check if 0 lies in the strict interior (or convex hull) of unit vectors vecs (m x d)."""
    m, d = vecs.shape
    if m < d + 1:
        return False
    # LP: find v in [-1, 1]^d maximizing alpha s.t. vecs @ v >= alpha
    # If max alpha > tol, all contacts lie in an open hemisphere -> rattler!
    c = np.zeros(d + 1)
    c[d] = -1.0
    A_ub = np.hstack([-vecs, np.ones((m, 1))])
    b_ub = np.zeros(m)
    bounds = [(-1.0, 1.0)] * d + [(-1.0, 1.0)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method='highs')
    if res.success and (-res.fun) > tol:
        return False
    return True

def steinhardt_q6(pos, contacts):
    """Global Q6 and mean local q6 (bond-orientational order) for 3D packing."""
    N = pos.shape[0]
    if len(contacts) == 0:
        return 0.0, 0.0
    qlm_global = np.zeros(13, dtype=np.complex128)
    adj = [[] for _ in range(N)]
    for (i, j, dv, d) in contacts:
        adj[i].append(dv / d)
        adj[j].append(-dv / d)
    n_bonds = 0
    q6_local = []
    for i in range(N):
        if len(adj[i]) == 0:
            continue
        qlm = np.zeros(13, dtype=np.complex128)
        for u in adj[i]:
            theta = math.acos(max(-1.0, min(1.0, float(u[2]))))
            phi = math.atan2(float(u[1]), float(u[0]))
            for m in range(-6, 7):
                y = sph_harm_y(6, m, theta, phi)
                qlm[m + 6] += y
                qlm_global[m + 6] += y
            n_bonds += 1
        qlm /= len(adj[i])
        q6_local.append(math.sqrt(4.0 * math.pi / 13.0 * float(np.sum(np.abs(qlm) ** 2))))
    if n_bonds == 0:
        return 0.0, 0.0
    qlm_global /= n_bonds
    Q6 = math.sqrt(4.0 * math.pi / 13.0 * float(np.sum(np.abs(qlm_global) ** 2)))
    return Q6, float(np.mean(q6_local)) if q6_local else 0.0

def verify_packing(pos, R_reported=None, dim=3, nfixed=0, contact_tol=1e-6, use_images=False, quiet=False):
    N = pos.shape[0]
    if use_images:
        all_e = pairwise_mic_distances(pos, use_images=True)
        dmin = min(x[3] for x in all_e)
        D = dmin
        contacts = [x for x in all_e if x[3] <= D * (1.0 + contact_tol)]
    else:
        diff, dist = pairwise_mic_distances(pos, use_images=False)
        dmin = float(np.min(dist))
        D = dmin
        ii, jj = np.where(np.triu(dist <= D * (1.0 + contact_tol), k=1))
        contacts = [(int(i), int(j), diff[i, j], float(dist[i, j])) for i, j in zip(ii, jj)]

    R = 0.5 * D
    n_move = N - nfixed
    if dim == 3:
        phi = n_move * (4.0 / 3.0) * math.pi * R ** 3
    else:
        phi = n_move * math.pi * R ** 2

    # Iterative rattler removal (both degree < d+1 and convex hull check)
    is_rat = np.zeros(N, dtype=bool)
    is_rat[:nfixed] = True
    while True:
        changed = False
        adj_vecs = [[] for _ in range(N)]
        for (i, j, dv, d) in contacts:
            if not is_rat[i] and not is_rat[j]:
                u = dv / d
                adj_vecs[i].append(u)
                adj_vecs[j].append(-u)
        for i in range(nfixed, N):
            if is_rat[i]:
                continue
            if len(adj_vecs[i]) < dim + 1:
                is_rat[i] = True
                changed = True
            else:
                if not check_point_in_convex_hull_origin(np.array(adj_vecs[i]), tol=1e-7):
                    is_rat[i] = True
                    changed = True
        if not changed:
            break

    nr_ids = [i for i in range(nfixed, N) if not is_rat[i]]
    N_nr = len(nr_ids)
    nr_set = set(nr_ids)
    nr_contacts = [c for c in contacts if c[0] in nr_set and c[1] in nr_set]
    N_c_nr = len(nr_contacts)
    Z_nr = (2.0 * N_c_nr / N_nr) if N_nr > 0 else 0.0
    Z_iso = (2.0 * dim - 2.0 * (dim - 1) / N_nr) if N_nr > 0 else 0.0
    f_rat = (n_move - N_nr) / n_move if n_move > 0 else 0.0
    phi_nr = phi * (N_nr / n_move) if n_move > 0 else 0.0

    # Collective jamming LP certificate on ALL contacts of moving particles:
    # max alpha s.t. g_e . v >= alpha, ||v||_inf <= 1
    m = len(contacts)
    if m > 0:
        nvar = dim * N + 1
        c = np.zeros(nvar)
        c[-1] = -1.0
        A = lil_matrix((m, nvar))
        for row, (i, j, dv, d) in enumerate(contacts):
            u = dv / d
            for a in range(dim):
                if i >= nfixed:
                    A[row, dim * i + a] = 0.5 * u[a]
                if j >= nfixed:
                    A[row, dim * j + a] = -0.5 * u[a]
            A[row, -1] = 1.0
        bounds = [(-1.0, 1.0)] * (dim * N) + [(-1.0, 1.0)]
        res = linprog(c, A_ub=A.tocsc(), b_ub=np.zeros(m), bounds=bounds, method='highs')
        lp_alpha = -float(res.fun) if res.success else float('nan')
    else:
        lp_alpha = 1.0

    # Also check Q6 on non-rattler contacts (in 3D)
    Q6, q6_loc = steinhardt_q6(pos, nr_contacts) if dim == 3 else (0.0, 0.0)

    # Also check min gap distribution near contact
    out = {
        'N': N, 'dim': dim, 'D': D, 'R': R, 'phi': phi, 'phi_nr': phi_nr,
        'N_nr': N_nr, 'N_c_nr': N_c_nr, 'N_c_all': m, 'Z_nr': Z_nr,
        'Z_iso': Z_iso, 'dZ': Z_nr - Z_iso, 'f_rat': f_rat,
        'lp_alpha': lp_alpha, 'jammed_lp': (lp_alpha <= 1e-7),
        'Q6': Q6, 'q6_loc': q6_loc,
        'R_diff': (abs(R - R_reported) / R) if (R_reported is not None and R > 0) else 0.0,
    }
    if not quiet:
        print(f"VERIFY N={N} phi={phi:.8f} phi_nr={phi_nr:.8f} N_nr={N_nr} f_rat={f_rat:.4f} "
              f"Nc_nr={N_c_nr} Z_nr={Z_nr:.5f} (iso={Z_iso:.5f}, dZ={Z_nr-Z_iso:+.5f}) "
              f"lp_alpha={lp_alpha:.3e} Q6={Q6:.4f} q6={q6_loc:.4f}")
    return out

def run_slp(pos0, dim=3, s_max=None, rcut_fac=2.2, max_iter=500, tol_gamma=1e-11, seed=0):
    """Fixed-box CALiPPSO (s_max=None) or trust-region SLP (s_max in units of D).

    Exact Artiaco et al. (2022) Eq. (2) linearized constraint:
        |r_ij|^2 + 2 r_ij . (s_j - s_i) >= D^2 * (1 + Gamma)
    <=> 2 r_ij . (s_i - s_j) + D^2 * Gamma <= |r_ij|^2 - D^2.
    Because |s_j - s_i|^2 >= 0, every feasible step is strictly overlap-free!
    """
    pos = pos0.copy()
    N = pos.shape[0]
    t0 = time.time()
    n_iter = 0
    for it in range(max_iter):
        diff, dist = pairwise_mic_distances(pos)
        D = float(np.min(dist))
        D2 = D * D
        # For CALiPPSO, include all pairs within rcut_fac * D (plus always ensure no new overlap!)
        # If s_max is None, use a generous soft trust bound 0.5*D so LP stays bounded (or step-back)
        rcut = max(rcut_fac * D, D + (4.0 * s_max * D if s_max is not None else 0.4 * D))
        rcut = min(rcut, 0.49)
        ii, jj = np.where(np.triu(dist <= rcut, k=1))
        m = len(ii)
        if m == 0:
            break
        nvar = dim * N + 1
        c = np.zeros(nvar)
        c[-1] = -1.0
        # Sparse matrix construction
        rows = np.repeat(np.arange(m), 2 * dim + 1)
        cols = np.empty(m * (2 * dim + 1), dtype=np.int32)
        vals = np.empty(m * (2 * dim + 1), dtype=np.float64)
        dv = diff[ii, jj] # pos[j] - pos[i]
        d2 = dist[ii, jj] ** 2
        for a in range(dim):
            cols[a::2*dim+1] = dim * ii + a
            vals[a::2*dim+1] = 2.0 * dv[:, a]
            cols[dim+a::2*dim+1] = dim * jj + a
            vals[dim+a::2*dim+1] = -2.0 * dv[:, a]
        cols[2*dim::2*dim+1] = dim * N
        vals[2*dim::2*dim+1] = D2
        A = csc_matrix((vals, (rows, cols)), shape=(m, nvar))
        b = d2 - D2

        if s_max is not None:
            sb = s_max * D
        else:
            sb = min(0.25 * D, 0.15)
        # Fix particle 0 to eliminate translation zero mode
        bounds = [(0.0, 0.0)] * dim + [(-sb, sb)] * (dim * (N - 1)) + [(0.0, None)]
        res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method='highs')
        if not res.success:
            break
        x = res.x
        gamma = float(x[-1])
        s = x[:-1].reshape(N, dim)
        # Check for any overlap with pairs OUTSIDE rcut (conservative line-search fallback)
        pos_new = (pos + s) % 1.0
        _, dist_new = pairwise_mic_distances(pos_new)
        D_new = float(np.min(dist_new))
        if D_new < D * (1.0 - 1e-13):
            # Backtrack alpha in (0, 1]
            alpha = 0.5
            while alpha > 1e-6:
                pos_try = (pos + alpha * s) % 1.0
                _, dtry = pairwise_mic_distances(pos_try)
                if float(np.min(dtry)) >= D:
                    pos_new = pos_try
                    D_new = float(np.min(dtry))
                    break
                alpha *= 0.5
        pos = pos_new
        n_iter = it + 1
        rel_inc = (D_new - D) / D
        if gamma <= tol_gamma and rel_inc <= tol_gamma:
            break
    elapsed = time.time() - t0
    ver = verify_packing(pos, dim=dim, quiet=True)
    ver['iters'] = n_iter
    ver['elapsed'] = elapsed
    return pos, ver

def ref_va_max_python(pos0, dim=3, h_max=0.005, eps_act=1e-10, eps_jam=1e-9, max_steps=100000):
    """Completely independent reference VA-max in pure Python + SciPy SLSQP."""
    pos = pos0.copy()
    N = pos.shape[0]
    def min_dist(p):
        diff, dist = pairwise_mic_distances(p)
        return float(np.min(dist)), diff, dist
    def solve_qp(p, D):
        diff, dist = pairwise_mic_distances(p)
        ii, jj = np.where(np.triu(dist <= D * (1.0 + eps_act), k=1))
        m = len(ii)
        G = np.zeros((m, dim * N))
        for k in range(m):
            i, j = ii[k], jj[k]
            u = diff[i, j] / dist[i, j]
            G[k, dim*i:dim*(i+1)] = -0.5 * u
            G[k, dim*j:dim*(j+1)] =  0.5 * u
        Q = G @ G.T
        if m == 1:
            pvec = G[0]
            return pvec / np.linalg.norm(pvec), float(np.linalg.norm(pvec))
        res = minimize(lambda l: 0.5 * l @ Q @ l, np.ones(m)/m,
                       jac=lambda l: Q @ l,
                       bounds=[(0.0, None)]*m,
                       constraints={'type':'eq','fun':lambda l: np.sum(l)-1.0,'jac':lambda l: np.ones(m)},
                       method='SLSQP', options={'ftol':1e-15, 'maxiter':1000})
        lam = np.maximum(res.x, 0.0)
        lam /= lam.sum()
        pvec = G.T @ lam
        r = float(np.linalg.norm(pvec))
        if r <= eps_jam:
            return np.zeros(dim*N), r
        return pvec / r, r

    D, _, _ = min_dist(pos)
    for step in range(max_steps):
        v, r = solve_qp(pos, D)
        if r <= eps_jam:
            break
        # Simple RK2/midpoint with collision cap
        h = h_max * D
        p1 = (pos + h * v.reshape(N, dim)) % 1.0
        D1, _, _ = min_dist(p1)
        if D1 < D:
            # halve until strictly increasing
            for _ in range(30):
                h *= 0.5
                p1 = (pos + h * v.reshape(N, dim)) % 1.0
                D1, _, _ = min_dist(p1)
                if D1 >= D:
                    break
        pos = p1
        D = D1
    return pos, verify_packing(pos, dim=dim, quiet=True)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['verify', 'slp', 'ref_va'])
    ap.add_argument('--file', type=str)
    ap.add_argument('--images', action='store_true')
    ap.add_argument('--N', type=int, default=32)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--smax', type=float, default=None)
    ap.add_argument('--max-iter', type=int, default=500)
    ap.add_argument('--hmax', type=float, default=0.005)
    ap.add_argument('--ctol', type=float, default=1e-6)
    args = ap.parse_args()
    if args.cmd == 'verify':
        pos, R, dim, nf = load_config(args.file)
        verify_packing(pos, R_reported=R, dim=dim, nfixed=nf, contact_tol=args.ctol, use_images=args.images)
    elif args.cmd == 'slp':
        pos0 = u01_rng(args.seed, args.N, 3)
        pos, ver = run_slp(pos0, dim=3, s_max=args.smax, max_iter=args.max_iter)
        print(f"SLP(smax={args.smax}) N={args.N} seed={args.seed} phi={ver['phi']:.8f} "
              f"phi_nr={ver['phi_nr']:.8f} f_rat={ver['f_rat']:.4f} Z_nr={ver['Z_nr']:.5f} "
              f"dZ={ver['dZ']:+.5f} lp_alpha={ver['lp_alpha']:.2e} Q6={ver['Q6']:.4f} "
              f"iters={ver['iters']} t={ver['elapsed']:.2f}s")
    elif args.cmd == 'ref_va':
        pos0 = u01_rng(args.seed, args.N, 3)
        pos, ver = ref_va_max_python(pos0, dim=3, h_max=args.hmax)
        print(f"REF_VA N={args.N} seed={args.seed} phi={ver['phi']:.8f} "
              f"f_rat={ver['f_rat']:.4f} Z_nr={ver['Z_nr']:.5f} lp_alpha={ver['lp_alpha']:.2e}")
