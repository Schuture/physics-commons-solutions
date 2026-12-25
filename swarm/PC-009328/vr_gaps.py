import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.spatial.distance as ssd

def build_vr_complex(D, mu, max_k=2):
    N = D.shape[0]
    adj = (D <= mu + 1e-12)
    np.fill_diagonal(adj, False)
    nbr_sets = [set(np.flatnonzero(adj[i, i+1:]) + i + 1) for i in range(N)]
    S = {0: [(i,) for i in range(N)]}
    S[1] = [(i, int(j)) for i in range(N) for j in sorted(nbr_sets[i])]
    if max_k >= 2:
        S2 = []
        for i in range(N):
            ni = sorted(nbr_sets[i])
            for j in ni:
                common = sorted(nbr_sets[i].intersection(nbr_sets[j]))
                for k in common:
                    S2.append((i, j, k))
        S[2] = S2
    if max_k >= 3:
        S3 = []
        for (i, j, k) in S[2]:
            common = sorted(nbr_sets[i].intersection(nbr_sets[j]).intersection(nbr_sets[k]))
            for l in common:
                S3.append((i, j, k, l))
        S[3] = S3
    if max_k >= 4:
        S4 = []
        for (i, j, k, l) in S[3]:
            common = sorted(nbr_sets[i].intersection(nbr_sets[j]).intersection(nbr_sets[k]).intersection(nbr_sets[l]))
            for m in common:
                S4.append((i, j, k, l, m))
        S[4] = S4
    for kk in range(5, max_k + 1):
        Sk = []
        for tup in S[kk - 1]:
            common = nbr_sets[tup[0]]
            for v in tup[1:]:
                common = common.intersection(nbr_sets[v])
            for w in sorted(common):
                Sk.append(tup + (w,))
        S[kk] = Sk
    return S

def boundary_sparse(S_km1, S_k):
    m, n = len(S_km1), len(S_k)
    if m == 0 or n == 0:
        return sp.csc_matrix((m, n), dtype=float)
    idx = {s: i for i, s in enumerate(S_km1)}
    k1 = len(S_k[0])
    rows = np.empty(n * k1, dtype=np.int32)
    cols = np.empty(n * k1, dtype=np.int32)
    data = np.empty(n * k1, dtype=float)
    pos = 0
    for j, s in enumerate(S_k):
        for p in range(k1):
            rows[pos] = idx[s[:p] + s[p+1:]]
            cols[pos] = j
            data[pos] = 1.0 if (p % 2 == 0) else -1.0
            pos += 1
    return sp.csc_matrix((data, (rows, cols)), shape=(m, n))

def _smallest_pos_sv_from_gram(A, tol_eig=1e-11):
    """Smallest positive singular value of sparse matrix A via exact eigh on smaller Gram matrix.
       Note: roundoff of zero eigenvalues in A A^T is O(eps_mach * ||A||^2) ~ 1e-14 * scale,
       so tol_eig=1e-11 (sv ~ 3e-6) cleanly separates zeros from positive singular values.
    """
    m, n = A.shape
    if m == 0 or n == 0 or A.nnz == 0:
        return np.nan, 0
    if m <= n:
        G = (A @ A.T).toarray()
    else:
        G = (A.T @ A).toarray()
    evals = np.linalg.eigvalsh(G)
    scale = max(1.0, float(evals[-1]))
    thr = tol_eig * scale
    pos = evals[evals > thr]
    if len(pos) == 0:
        return np.nan, 0
    return float(np.sqrt(pos[0])), len(pos)

def gaps_dense(Si, Sj, k=1, tol=1e-9):
    """Direct exact dense SVD computation strictly following problem definition."""
    dki = boundary_sparse(Si[k-1], Si[k]).toarray()
    dkpj = boundary_sparse(Sj[k], Sj[k+1]).toarray()
    n_ki = dki.shape[1]
    n_kj = dkpj.shape[0]
    if n_ki == 0:
        lam_ki = np.nan
        Zi = np.zeros((0, 0))
    else:
        _, s, Vt = np.linalg.svd(dki, full_matrices=True)
        scale = max(1.0, float(s[0])) if len(s) else 1.0
        pos = s[s > tol * scale]
        lam_ki = float(pos.min()) if len(pos) else np.nan
        Zi = Vt[len(pos):].T

    idx_j = {e: idx for idx, e in enumerate(Sj[k])}
    Zj = np.zeros((n_kj, Zi.shape[1]), dtype=float)
    for r, e in enumerate(Si[k]):
        Zj[idx_j[e], :] = Zi[r, :]

    if dkpj.shape[1] == 0:
        lam_kpj = np.nan
        Bj = np.zeros((n_kj, 0))
    else:
        Ub, sb, _ = np.linalg.svd(dkpj, full_matrices=False)
        scale_b = max(1.0, float(sb[0])) if len(sb) else 1.0
        pos_b = sb[sb > tol * scale_b]
        lam_kpj = float(pos_b.min()) if len(pos_b) else np.nan
        Bj = Ub[:, :len(pos_b)]

    if Zj.shape[1] == 0 or Bj.shape[1] == 0:
        lam_pp = 1.0
        n_ones = 0
        n_betw = 0
        max_sv_lt1 = 0.0
    else:
        sm = np.linalg.svd(Zj.T @ Bj, compute_uv=False)
        betw = sm[(sm > tol) & (sm < 1.0 - tol)]
        n_ones = int(np.sum(sm > 1.0 - tol))
        n_betw = len(betw)
        max_sv_lt1 = float(betw.max()) if n_betw else 0.0
        lam_pp = float(1.0 - max_sv_lt1) if n_betw else 1.0
    betti_pers = int(Zj.shape[1] - n_ones)
    return {
        "lam_dki": lam_ki,
        "lam_dkpj": lam_kpj,
        "lam_pp": lam_pp,
        "max_sv_lt1": max_sv_lt1,
        "n_betw": n_betw,
        "betti_pers": betti_pers,
        "dim_Z": Zj.shape[1],
        "dim_B": Bj.shape[1],
    }

def gaps_hodge(Si, Sj, k=1, tol=1e-9, tol_eig=1e-11, eigh_max=2200, eigsh_k=None):
    """Exact/high-precision computation via Hodge-Laplacian theorem:
       G = H_j^T P_Z H_j (size beta_k(X_j) x beta_k(X_j)) has eigenvalues in (0,1)
       equal to sin^2(theta_r) = 1 - sigma_r^2(P_Z P_B)!
       Also computes lam_dki, lam_dkpj via smaller Gram matrix (or eigsh if > eigh_max).
    """
    dki = boundary_sparse(Si[k-1], Si[k])
    dkj = boundary_sparse(Sj[k-1], Sj[k])
    dkpj = boundary_sparse(Sj[k], Sj[k+1])
    n_ki, n_kj = dki.shape[1], dkj.shape[1]

    # 1. lam_dki
    m1, n1 = dki.shape
    if m1 == 0 or n1 == 0 or dki.nnz == 0:
        lam_ki = np.nan; rank_ki = 0
    elif min(m1, n1) <= eigh_max:
        lam_ki, rank_ki = _smallest_pos_sv_from_gram(dki, tol_eig)
    else:
        raise ValueError(f"dki Gram too large: {min(m1,n1)}")

    # 2. lam_dkpj (via Delta_{k,up}^j if |S_k^j| <= |S_{k+1}^j| else dkpj^T dkpj)
    m2, n2 = dkpj.shape
    if m2 == 0 or n2 == 0 or dkpj.nnz == 0:
        lam_kpj = np.nan; rank_kpj = 0
    elif min(m2, n2) <= eigh_max:
        lam_kpj, rank_kpj = _smallest_pos_sv_from_gram(dkpj, tol_eig)
    else:
        raise ValueError(f"dkpj Gram too large: {min(m2,n2)}")

    # 3. Harmonic basis H_j = ker(Delta_k^j) of size n_kj x beta_k(X_j)
    if n_kj == 0:
        return {"lam_dki": lam_ki, "lam_dkpj": lam_kpj, "lam_pp": 1.0,
                "max_sv_lt1": 0.0, "n_betw": 0, "betti_pers": 0, "betti_j": 0, "dim_Z": 0, "dim_B": 0}
    L_down = (dkj.T @ dkj) if dkj.shape[0] > 0 else sp.csc_matrix((n_kj, n_kj))
    L_up = (dkpj @ dkpj.T) if dkpj.shape[1] > 0 else sp.csc_matrix((n_kj, n_kj))
    Delta_k = L_down + L_up

    if n_kj <= eigh_max:
        evals, evecs = np.linalg.eigh(Delta_k.toarray())
        scale_d = max(1.0, float(evals[-1]))
        zero_mask = evals <= tol_eig * scale_d
        Hj = evecs[:, zero_mask]
    else:
        # fallback sparse shift-invert not needed unless huge
        raise ValueError(f"Delta_k too large: {n_kj}")
    betti_j = Hj.shape[1]
    dim_Z = n_ki - rank_ki

    if betti_j == 0 or dim_Z == 0:
        return {"lam_dki": lam_ki, "lam_dkpj": lam_kpj, "lam_pp": 1.0,
                "max_sv_lt1": 0.0, "n_betw": 0, "betti_pers": 0, "betti_j": betti_j, "dim_Z": dim_Z, "dim_B": rank_kpj}

    # Restrict H_j to C_k(X_i)
    idx_j = {e: idx for idx, e in enumerate(Sj[k])}
    rows_i = np.array([idx_j[e] for e in Si[k]], dtype=np.int32)
    Hi = Hj[rows_i, :]  # (n_ki, betti_j)

    # Project each column of Hi onto Z_i = ker(dki) via SVD/pinv of dki @ dki^T
    # Wait: P_{Z_i} Hi = Hi - dki^T (dki dki^T)^+ (dki Hi)
    if rank_ki == 0:
        PZi_Hi = Hi
    elif dki.shape[0] <= eigh_max:
        # Direct exact projection via eigh of dki @ dki^T (only size |S_{k-1}^i|!)
        G_down = (dki @ dki.T).toarray()
        ed, Qd = np.linalg.eigh(G_down)
        sc = max(1.0, float(ed[-1]))
        pm = ed > tol_eig * sc
        Qpos = Qd[:, pm]
        epos = ed[pm]
        rhs = dki @ Hi
        y = Qpos @ ((Qpos.T @ rhs) / epos[:, None])
        PZi_Hi = Hi - dki.T @ y
    else:
        raise ValueError("dki too large")

    G_hodge = PZi_Hi.T @ PZi_Hi  # (betti_j, betti_j) == H_j^T P_Z H_j (since P_Z is an orthogonal projector!)
    G_hodge = 0.5 * (G_hodge + G_hodge.T)
    gevals = np.linalg.eigvalsh(G_hodge)
    gevals = np.clip(gevals, 0.0, 1.0)
    betti_pers = int(np.sum(gevals > tol))
    betw = gevals[(gevals > tol) & (gevals < 1.0 - tol)]
    if len(betw):
        sin2_min = float(betw.min())
        max_sv_lt1 = float(np.sqrt(1.0 - sin2_min))
        lam_pp = float(1.0 - max_sv_lt1)
    else:
        max_sv_lt1 = 0.0
        lam_pp = 1.0
    return {
        "lam_dki": lam_ki,
        "lam_dkpj": lam_kpj,
        "lam_pp": lam_pp,
        "max_sv_lt1": max_sv_lt1,
        "n_betw": len(betw),
        "betti_pers": betti_pers,
        "betti_j": betti_j,
        "dim_Z": dim_Z,
        "dim_B": rank_kpj,
        "hodge_evals": gevals.tolist(),
    }

def sample_s1(rng, N):
    th = rng.uniform(0, 2*np.pi, N)
    return np.column_stack([np.cos(th), np.sin(th)])

def sample_s2(rng, N):
    X = rng.normal(size=(N, 3))
    return X / np.linalg.norm(X, axis=1, keepdims=True)

def sample_t2_dist(rng, N):
    X = rng.uniform(size=(N, 2))
    dx = np.abs(X[:, None, 0] - X[None, :, 0]); dx = np.minimum(dx, 1.0 - dx)
    dy = np.abs(X[:, None, 1] - X[None, :, 1]); dy = np.minimum(dy, 1.0 - dy)
    return np.hypot(dx, dy)

if __name__ == "__main__":
    # 1. Cross-check gaps_hodge vs gaps_dense on S^1 (k=1), S^2 (k=1,2), T^2 (k=1,2)
    rng = np.random.default_rng(123)
    max_err = 0.0
    tests = [
        ("S1 k=1", lambda: ssd.squareform(ssd.pdist(sample_s1(rng, 22))), 0.7, 1.3, 1),
        ("S1 k=1 tight", lambda: ssd.squareform(ssd.pdist(sample_s1(rng, 24))), 0.5, 1.6, 1),
        ("S2 k=1", lambda: ssd.squareform(ssd.pdist(sample_s2(rng, 18))), 0.9, 1.35, 1),
        ("S2 k=2", lambda: ssd.squareform(ssd.pdist(sample_s2(rng, 18))), 1.0, 1.45, 2),
        ("T2 k=1", lambda: sample_t2_dist(rng, 22), 0.22, 0.31, 1),
        ("T2 k=2", lambda: sample_t2_dist(rng, 22), 0.25, 0.34, 2),
    ]
    for name, dfn, mi, mj, k in tests:
        for sd in range(5):
            D = dfn()
            Si = build_vr_complex(D, mi, k+1)
            Sj = build_vr_complex(D, mj, k+1)
            gd = gaps_dense(Si, Sj, k)
            gh = gaps_hodge(Si, Sj, k)
            assert gd["betti_pers"] == gh["betti_pers"], (name, sd, gd["betti_pers"], gh["betti_pers"])
            assert gd["n_betw"] == gh["n_betw"], (name, sd, gd["n_betw"], gh["n_betw"])
            for key in ["lam_dki", "lam_dkpj", "lam_pp"]:
                if np.isnan(gd[key]) and np.isnan(gh[key]): continue
                err = abs(gd[key] - gh[key])
                max_err = max(max_err, err)
                assert err < 1e-10, (name, sd, key, gd[key], gh[key], err)
    print(f"Cross-check gaps_hodge vs gaps_dense (30 random complexes across S1/S2/T2, k=1,2): max_err = {max_err:.3e}")

    # 2. Debug T^2 L=7 linf (1.0, 2.0) Fourier bug (no import side effects!)
    L, rj = 7, 2.0
    pts = np.array([(i, j) for i in range(L) for j in range(L)], float)
    D = np.zeros((L*L, L*L))
    for a in range(L*L):
        for b in range(L*L):
            dx = min(abs(pts[a,0]-pts[b,0]), L-abs(pts[a,0]-pts[b,0]))
            dy = min(abs(pts[a,1]-pts[b,1]), L-abs(pts[a,1]-pts[b,1]))
            D[a,b] = max(dx, dy)
    Sj = build_vr_complex(D, rj, 2)
    offs_j = [(dx, dy) for dx in range(-2, 3) for dy in range(-2, 3) if (dx > 0) or (dx == 0 and dy > 0)]
    idx_j = {d: i for i, d in enumerate(offs_j)}
    def nv(vx, vy): return ((vx+3)%7 - 3, (vy+3)%7 - 3)
    def det(pu, pv):
        d = nv(pv[0]-pu[0], pv[1]-pu[1])
        return (idx_j[d], 1.0, pu) if d in idx_j else (idx_j[(-d[0],-d[1])], -1.0, pv)
    all_j = offs_j + [(-dx,-dy) for dx,dy in offs_j]
    seen = set(); tris = []
    for a in all_j:
        for b in all_j:
            if a == b: continue
            nx, ny = nv(b[0]-a[0], b[1]-a[1])
            if (nx or ny) and max(abs(nx), abs(ny)) <= 2:
                vs = [(0,0), (a[0]%7, a[1]%7), (b[0]%7, b[1]%7)]
                c = min(tuple(sorted([((v[0]-s[0])%7, (v[1]-s[1])%7) for v in vs])) for s in vs)
                if c not in seen:
                    seen.add(c); tris.append(c)
    # Compare eigenvalues of Delta_{1,up} directly in real space vs sum over Fourier modes!
    d2 = boundary_sparse(Sj[1], Sj[2])
    ev_dense = np.linalg.eigvalsh((d2 @ d2.T).toarray())
    ev_fourier = []
    for mx in range(7):
        for my in range(7):
            ph = lambda p: np.exp(2j*np.pi*(mx*p[0]+my*p[1])/7)
            cols = []
            for p0, p1, p2 in tris:
                v = np.zeros(len(offs_j), dtype=complex)
                for (ei, sg, bv) in (det(p0,p1), det(p1,p2), det(p2,p0)):
                    v[ei] += sg * ph(bv)
                cols.append(v)
            D2 = np.column_stack(cols)
            ev_fourier.extend(np.linalg.eigvalsh(D2 @ D2.conj().T).real.tolist())
    ev_fourier = np.sort(ev_fourier)
    print("T^2 L=7 linf FULL Delta_1,up spectrum max_err =", np.max(np.abs(ev_dense - ev_fourier)))
    if np.max(np.abs(ev_dense - ev_fourier)) > 1e-10:
        print("  dense pos[:8]:", np.sqrt(ev_dense[ev_dense>1e-10][:8]))
        print("  four  pos[:8]:", np.sqrt(ev_fourier[ev_fourier>1e-10][:8]))
