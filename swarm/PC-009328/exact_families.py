import json, time
import numpy as np
import scipy.sparse as sp
import scipy.spatial.distance as ssd
import sys; import os; _HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _HERE)
from vr_gaps import build_vr_complex, boundary_sparse, gaps_dense, gaps_hodge

def S_sum(r):
    return r * (r + 1) * (2 * r + 1) / 6.0

# === 1. REGULAR N-GON ON S^1 (k=1) ===
def ngon_d1_min(N, r):
    # Exact for 1 <= r < N/2
    ms = np.arange(1, N // 2 + 1)
    vals = np.sqrt(2 * r + 1 - np.sin(np.pi * ms * (2 * r + 1) / N) / np.sin(np.pi * ms / N))
    idx = int(np.argmin(vals))
    return float(vals[idx]), int(ms[idx])

def ngon_d2_block(N, r, m):
    omega = np.exp(2j * np.pi * m / N)
    cols = []
    for d1 in range(1, r + 1):
        for d2 in range(d1 + 1, r + 1):
            v = np.zeros(r, dtype=complex)
            v[d1 - 1] += 1.0
            v[d2 - d1 - 1] += omega ** d1
            v[d2 - 1] -= 1.0
            cols.append(v)
    seen = set()
    for a in range(1, r + 1):
        for b in range(1, r + 1):
            c = N - a - b
            if 1 <= c <= r:
                canon = min((a, b, c), (b, c, a), (c, a, b))
                if canon in seen:
                    continue
                seen.add(canon)
                a0, b0, c0 = canon
                if a0 == b0 == c0:
                    if m % 3 == 0:
                        v = np.zeros(r, dtype=complex)
                        v[a0 - 1] = np.sqrt(3.0)
                        cols.append(v)
                else:
                    v = np.zeros(r, dtype=complex)
                    v[a0 - 1] += 1.0
                    v[b0 - 1] += omega ** a0
                    v[c0 - 1] += omega ** (a0 + b0)
                    cols.append(v)
    return np.column_stack(cols) if cols else np.zeros((r, 0), dtype=complex)

def ngon_d2_min(N, r, m_list=None, tol=1e-10):
    if r < 2:
        return np.nan, -1
    if m_list is None:
        m_list = range(N // 2 + 1)
    best = np.inf; bm = -1
    for m in m_list:
        Dm = ngon_d2_block(N, r, m)
        if Dm.shape[1] == 0:
            continue
        sm = np.linalg.svd(Dm, compute_uv=False)
        scale = max(1.0, float(sm[0]))
        pos = sm[sm > tol * scale]
        if len(pos) and pos[-1] < best:
            best = float(pos[-1]); bm = m
    return (best if np.isfinite(best) else np.nan), bm

def ngon_pp_exact(N, ri, rj):
    if ri == rj or rj >= N / 3.0:
        return 1.0
    return 1.0 - np.sqrt(1.0 - S_sum(ri) / S_sum(rj))

def check_ngon_m1_minimizer():
    # Check whether m=1 always minimizes sigma_1(m) for 1 <= r < N/2!
    exceptions = []
    for N in range(5, 121):
        for r in range(1, (N - 1) // 2 + 1):
            val, m_opt = ngon_d1_min(N, r)
            if m_opt != 1:
                exceptions.append((N, r, m_opt, val))
    print(f"N-gon d1 minimizer m != 1 count (N=5..120, all 1<=r<N/2): {len(exceptions)}")
    if exceptions:
        print("  sample:", exceptions[:10])

def verify_ngon_formula_complete():
    # Also check even N, r_j == N/2 (K_N)
    max_err = 0.0
    for N in [6, 7, 8, 9, 10, 12, 15]:
        th = np.linspace(0, 2*np.pi, N, endpoint=False)
        pts = np.column_stack([np.cos(th), np.sin(th)])
        D = ssd.squareform(ssd.pdist(pts))
        for ri in range(1, N // 2 + 1):
            for rj in range(ri, N // 2 + 1):
                mui = 2 * np.sin(np.pi * ri / N)
                muj = 2 * np.sin(np.pi * rj / N)
                Si = build_vr_complex(D, mui, 2)
                Sj = build_vr_complex(D, muj, 2)
                gd = gaps_dense(Si, Sj, 1)
                fpp = ngon_pp_exact(N, ri, rj)
                bp_f = 1 if rj < N / 3.0 else 0
                assert gd["betti_pers"] == bp_f, (N, ri, rj, gd["betti_pers"], bp_f)
                max_err = max(max_err, abs(gd["lam_pp"] - fpp))
                if ri < N / 2.0:
                    l1, _ = ngon_d1_min(N, ri)
                    max_err = max(max_err, abs(gd["lam_dki"] - l1))
    print(f"N-gon complete dense check (N=6..15, ALL 1<=ri<=rj<=N//2 incl. K_N): max_err = {max_err:.3e}")

# === 2. REGULAR T^2 GRID (k=1) ===
def torus_k1_check_bug():
    # Verify exact mode-by-mode match for L=7 linf (1.0, 2.0) AND check why check_torus_grid had 6e-3!
    L, rj = 7, 2.0
    offs = [(dx, dy) for dx in range(-2, 3) for dy in range(-2, 3) if (dx > 0) or (dx == 0 and dy > 0)]
    idx_j = {d: i for i, d in enumerate(offs)}
    def nv(vx, vy): return ((vx+3)%7 - 3, (vy+3)%7 - 3)
    def det(pu, pv):
        d = nv(pv[0]-pu[0], pv[1]-pu[1])
        return (idx_j[d], 1.0, pu) if d in idx_j else (idx_j[(-d[0],-d[1])], -1.0, pv)
    all_j = offs + [(-dx,-dy) for dx,dy in offs]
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
    # Check min pos sv across ALL modes (mx, my)
    best = np.inf; bm = None
    for mx in range(7):
        for my in range(7):
            ph = lambda p: np.exp(2j*np.pi*(mx*p[0]+my*p[1])/7)
            cols = []
            for p0, p1, p2 in tris:
                v = np.zeros(len(offs), dtype=complex)
                for (ei, sg, bv) in (det(p0,p1), det(p1,p2), det(p2,p0)):
                    v[ei] += sg * ph(bv)
                cols.append(v)
            D2 = np.column_stack(cols)
            s = np.linalg.svd(D2, compute_uv=False)
            pos = s[s > 1e-10]
            if pos[-1] < best:
                best = pos[-1]; bm = (mx, my)
    print(f"T^2 L=7 linf rj=2 TRUE Fourier min_sv = {best:.10f} @ {bm} (vs dense 1.3862796348)")

def torus_grid_pp_formula(L, ri, rj, metric="l2"):
    assert rj < L / 3.0
    def Sxy(r):
        sx = sy = 0.0
        for dx in range(-int(np.floor(r)), int(np.floor(r)) + 1):
            for dy in range(-int(np.floor(r)), int(np.floor(r)) + 1):
                if dx == 0 and dy == 0: continue
                dist = np.hypot(dx, dy) if metric == "l2" else max(abs(dx), abs(dy))
                if dist <= r + 1e-12 and ((dx > 0) or (dx == 0 and dy > 0)):
                    sx += dx * dx; sy += dy * dy
        return sx, sy
    sxi, syi = Sxy(ri)
    sxj, syj = Sxy(rj)
    return 1.0 - np.sqrt(1.0 - min(sxi / sxj, syi / syj))

def torus_k2_dense_hodge():
    # Superseded by exact Z^2 mode-(0,0) analysis in check_torus_k2.py (|S2j| > 2200 for L >= 7, rj = 2).
    print("\n=== T^2 grid (linf) k=2: use check_torus_k2.py (|S2j| > 2200 for L >= 7, rj = 2) ===")

# === 3. CROSS-POLYTOPE O_d (N = 2d points on S^{d-1}, mu = sqrt(2)) ===
def cross_polytope_gaps():
    print("\n=== Cross-polytope O_d (N=2d vertices on S^{d-1}, mu_i=sqrt(2), mu_j=2.0) ===")
    for d in [2, 3, 4, 5, 6]:
        N = 2 * d
        pts = np.vstack([np.eye(d), -np.eye(d)])
        D = ssd.squareform(ssd.pdist(pts))
        # At mu = sqrt(2), X = O_d ~ S^{d-1} (beta_{d-1} = 1)
        Si = build_vr_complex(D, np.sqrt(2.0), d-1); Si[d] = []
        Sj = build_vr_complex(D, 2.0, d)
        # Check all k = 1 .. d-1 on O_d itself (i = j)!
        row = []
        for k in range(1, d):
            g = gaps_hodge(Si, Si, k=k)
            row.append(f"k={k}: d{k}={g['lam_dki']:.4f}(sqrt={g['lam_dki']**2:.1f}) d{k+1}={g['lam_dkpj']:.4f} b={g['betti_j']}")
        # And transition O_d -> K_{2d} at k=d-1
        gt = gaps_hodge(Si, Sj, k=d-1)
        print(f"  d={d} N={N:2d} | " + " | ".join(row) + f" || trans(k={d-1}): bp={gt['betti_pers']} lpp={gt['lam_pp']:.3f} d{d}^j={gt['lam_dkpj']:.4f}(sq={gt['lam_dkpj']**2:.1f})")

# === 4. T^2 GRID LARGEST EXACT TABLES (linf & l2, up to L=24!) ===
def run_ngon_large_tables():
    print("\n=== N-gon exact large-N tables (saving to exact_results.json) ===")
    out = {"ngon": {}, "torus_k1": {}}
    # (a) Fixed degree r_i=1, r_j=2 and r_i=2, r_j=3
    for ri, rj in [(1, 2), (2, 3)]:
        rows = []
        for N in [12, 18, 24, 36, 48, 60, 84, 120]:
            l1, m1 = ngon_d1_min(N, ri)
            l2, m2 = ngon_d2_min(N, rj) if N <= 60 else (np.nan, -1)
            lpp = ngon_pp_exact(N, ri, rj)
            rows.append({"N": N, "ri": ri, "rj": rj, "l1": l1, "m1": m1, "l2": l2, "m2": m2, "lpp": lpp})
        out["ngon"][f"fixed_deg_{ri}_{rj}"] = rows
        print(f"fixed_deg ({ri},{rj}): N=120 l1={rows[-1]['l1']:.6f} lpp={rows[-1]['lpp']:.6f}; N=60 l2={rows[5]['l2']:.6f}@{rows[5]['m2']}")
    # (b) Scale-separated: r_i=1,2 vs r_j=floor(0.25*N)
    for ri in [1, 2, 3]:
        rows = []
        for N in [16, 24, 36, 48, 64, 96, 128, 192, 256]:
            rj = N // 4
            l1, m1 = ngon_d1_min(N, ri)
            lpp = ngon_pp_exact(N, ri, rj)
            l2, m2 = ngon_d2_min(N, rj) if N <= 64 else (np.nan, -1)
            rows.append({"N": N, "ri": ri, "rj": rj, "l1": l1, "l2": l2, "lpp": lpp, "lpp_N3": lpp * N**3})
        out["ngon"][f"scale_sep_{ri}_0.25N"] = rows
        print(f"scale_sep ri={ri}, rj=0.25N: " + " ".join(f"N={r['N']}:{r['lpp']:.3e}(*{r['lpp_N3']:.2f})" for r in rows[-4:]))
    # (c) Fixed physical alpha_i=0.15, alpha_j=0.25 and alpha_i=0.10, alpha_j=0.30
    for ai, aj in [(0.15, 0.25), (0.10, 0.30)]:
        rows = []
        for N in [20, 40, 60, 80, 120, 200, 400]:
            ri, rj = int(np.floor(ai * N)), int(np.floor(aj * N))
            l1, m1 = ngon_d1_min(N, ri)
            lpp = ngon_pp_exact(N, ri, rj)
            l2, m2 = ngon_d2_min(N, rj) if N <= 60 else (np.nan, -1)
            rows.append({"N": N, "ri": ri, "rj": rj, "l1": l1, "l1_sqrtN": l1/np.sqrt(N), "l2": l2, "l2_sqrtN": l2/np.sqrt(N) if not np.isnan(l2) else np.nan, "lpp": lpp})
        out["ngon"][f"fixed_phys_{ai}_{aj}"] = rows
        lim = 1.0 - np.sqrt(1.0 - (ai / aj)**3)
        print(f"fixed_phys ({ai},{aj}) cont_lim={lim:.6f}: N=400 l1/sqrtN={rows[-1]['l1_sqrtN']:.5f} lpp={rows[-1]['lpp']:.6f}")
    # (d) Critical death r_j = N/3 + c (3|N, m=0 exact for N up to 240!)
    for c in [0, 1, 2]:
        rows = []
        for N in [18, 30, 48, 60, 90, 120, 180, 240]:
            rj = N // 3 + c
            D0 = ngon_d2_block(N, rj, 0)
            s0 = np.linalg.svd(D0, compute_uv=False)
            p0 = float(s0[s0 > 1e-10].min())
            rows.append({"N": N, "rj": rj, "l2_m0": p0, "l2_m0_sqrtN": p0 * np.sqrt(N)})
        out["ngon"][f"crit_death_c{c}"] = rows
        print(f"crit_death c={c}: " + " ".join(f"N={r['N']}:{r['l2_m0']:.5f}({r['l2_m0_sqrtN']:.4f})" for r in rows[-4:]))
    # (e) Torus T^2 linf exact PP formula (verified vs dense/Fourier)
    rows_t = []
    for L in [8, 12, 16, 20, 24, 32, 40, 60, 100]:
        rj = L // 4
        # exact closed form for linf: S_x(r) = r(r+1)(2r+1)^2 / 6
        def Sx_linf(r): return r * (r + 1) * (2 * r + 1)**2 / 6.0
        lpp = 1.0 - np.sqrt(1.0 - Sx_linf(1) / Sx_linf(rj))
        l1 = 2.0 * np.sin(np.pi / L)  # for ri=1, linf has (1,0),(0,1),(1,1),(1,-1) => check exact formula!
        # Wait: for ri=1 linf, offsets are (1,0),(0,1),(1,1),(1,-1)!
        # At m=(1,0): |e^{2pi i/L}-1|^2 * (1 + 0 + 1 + 1) = 3 * 4 sin^2(pi/L) = 12 sin^2(pi/L) => sqrt(12)*sin(pi/L)!
        l1_linf = np.sqrt(12.0) * np.sin(np.pi / L)
        rows_t.append({"L": L, "N": L*L, "rj": rj, "l1_linf": float(l1_linf), "lpp": float(lpp), "lpp_N2": float(lpp * (L*L)**2)})
    out["torus_k1"]["linf_ri1_0.25L"] = rows_t
    print("T^2 linf ri=1, rj=L//4: " + " ".join(f"N={r['N']}:{r['lpp']:.3e}(*{r['lpp_N2']:.3f})" for r in rows_t[-4:]))
    with open(os.path.join(_HERE, "data", "exact_results.json"), "w") as f:
        json.dump(out, f, indent=2)

if __name__ == "__main__":
    check_ngon_m1_minimizer()
    verify_ngon_formula_complete()
    torus_k1_check_bug()
    torus_k2_dense_hodge()
    cross_polytope_gaps()
    run_ngon_large_tables()
