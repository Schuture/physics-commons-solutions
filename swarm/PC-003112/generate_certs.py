"""
Parallel production certificate generator for PC-003112.

Builds the exact slice schedule covering r in [0, 1] with exact rational endpoints,
uses 8 single-threaded worker processes (OMP/OPENBLAS/MKL/RAYON=1, clarabel max_threads=1)
with per-slice active-set warm starting, embeds explicit absorption margins
(delta_abs, delta_1) into every target matrix, verifies every vertex with cert_core.verify_vertex_cert
before saving, and writes:
  - submission/PC-003112/certs/schedule.json
  - submission/PC-003112/certs/slice_XX.npz
"""
import os, sys, json, time, warnings
warnings.filterwarnings("ignore")
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

import multiprocessing as mp_proc
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import clarabel
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import cert_core as cc
import polyhedra as ph
import geometry as geo

def make_psd_emb():
    M_emb = np.zeros((36, 16)); idx8 = {}; t = 0
    for j in range(8):
        for i in range(j + 1):
            idx8[(i, j)] = t; t += 1
    for i in range(4):
        M_emb[idx8[(i, i)], i] = 1.0; M_emb[idx8[(i + 4, i + 4)], i] = 1.0
    col = 4
    for i in range(4):
        for j in range(i + 1, 4):
            M_emb[idx8[(i, j)], col] = 1.0; M_emb[idx8[(i + 4, j + 4)], col] = 1.0; col += 1
    for i in range(4):
        for j in range(i + 1, 4):
            M_emb[idx8[(i, j + 4)], col] = -1.0; M_emb[idx8[(j, i + 4)], col] = 1.0; col += 1
    r, c = np.nonzero(M_emb)
    return r, c, M_emb[r, c]

MR, MC, MV = make_psd_emb()

def fib_sphere(N):
    idx = np.arange(N) + 0.5
    phi = np.arccos(1 - 2 * idx / N)
    theta = np.pi * (1 + 5 ** 0.5) * idx
    return np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])

def build_schedule():
    """Build exact string-rational slice schedule covering [0, 1] completely."""
    slices = []
    # Slice 0: Asymmetric Protocol 2 on [0, 0.080]
    slices.append({
        "idx": 0, "kind": "asym", "r_lo": "0", "r_hi": "0.080",
        "mu": "0.20", "ec": "0.40",
        "poly": "Dp", "axy": "0.8971", "bz": "0.9993",
        "p_xi": "0", "eta_p": "1", "h_target": "0.15",
    })
    # Geometric bands: (r_start, r_end, alpha_num_den, poly, axy, bz, p_xi, eta_p, h_target)
    bands = [
        ("0.080", "0.100", "1.04", "Dp",  "0.8971", "0.9993", "0.998", "0.750", "0.12"),
        ("0.100", "0.148", "1.04", "Dp",  "0.9084", "0.9990", "0.995", "0.750", "0.12"),
        ("0.148", "0.195", "1.04", "Dp",  "0.9252", "0.9980", "0.99",  "0.750", "0.15"),
        ("0.195", "0.265", "1.05", "Dp",  "0.9339", "0.9970", "0.98",  "0.750", "0.15"),
        ("0.265", "0.355", "1.05", "Dp",  "0.9339", "0.9970", "0.96",  "0.750", "0.15"),
        ("0.355", "0.450", "1.05", "Dp",  "0.9467", "0.9950", "0.91",  "0.760", "0.15"),
        ("0.450", "0.480", "1.05", "Dp",  "0.9467", "0.9950", "0.88",  "0.775", "0.15"),
        ("0.480", "0.600", "1.05", "D46", "0.9716", "0.9716", "0.83",  "0.785", "0.15"),
        ("0.600", "0.720", "1.06", "D46", "0.9716", "0.9716", "0.73",  "0.795", "0.15"),
        ("0.720", "0.840", "1.06", "D46", "0.9716", "0.9716", "0.60",  "0.802", "0.15"),
        ("0.840", "0.930", "1.06", "D46", "0.9716", "0.9716", "0.31",  "0.811", "0.15"),
        ("0.930", "1.000", "1.08", "D46", "0.9716", "0.9716", "0",     "0.816", "0.15"),
    ]
    cur = "0.080"
    for r_s, r_e, al_s, poly, ax, bz, p_s, e_s, h_s in bands:
        assert cur == r_s
        while float(cur) < float(r_e) - 1e-12:
            nxt_f = min(float(r_e), float(cur) * float(al_s))
            # Snap exact 4-decimal string rounding DOWN so r_hi/r_lo <= al_s strictly!
            if abs(nxt_f - float(r_e)) < 1e-9:
                nxt = r_e
            else:
                nxt = f"{int(nxt_f * 10000) / 10000:.4f}"
                if float(nxt) <= float(cur):
                    nxt = r_e
            slices.append({
                "idx": len(slices), "kind": "geom", "r_lo": cur, "r_hi": nxt,
                "poly": poly, "axy": ax, "bz": bz,
                "p_xi": p_s, "eta_p": e_s, "h_target": h_s,
            })
            cur = nxt
    assert cur == "1.000"
    # Fast-convergence override:
    #   slices 39..40 use (Dp, 0.9339, 0.9970, p=0.96, eta=0.750)
    #   slices 41..44 use (D46, 0.9716, 0.9716, p=0.96, eta=0.750) (~3s/vertex!)
    # Eliminates unused (0.91, 0.760) Lemma 4 pair and finishes [0.355, 0.4725] cleanly.
    for sl in slices:
        if 39 <= sl["idx"] <= 40:
            sl["poly"] = "Dp"; sl["axy"] = "0.9339"; sl["bz"] = "0.9970"
            sl["p_xi"] = "0.96"; sl["eta_p"] = "0.750"
        elif 41 <= sl["idx"] <= 43:
            sl["poly"] = "D46"; sl["axy"] = "0.9716"; sl["bz"] = "0.9716"
            sl["p_xi"] = "0.96"; sl["eta_p"] = "0.750"
        elif sl["idx"] == 44:
            sl["poly"] = "D46"; sl["axy"] = "0.9716"; sl["bz"] = "0.9716"
            sl["p_xi"] = "0.88"; sl["eta_p"] = "0.775"
    return slices

def solve_vertex_qp(M_raw, A0_raw, p_xi, eta_p, dirs, axy, bz, warm_S=None,
                    delta_abs=4e-5, delta_1=2e-6, max_rounds=24, add_per_round=30, seed=0):
    rng = np.random.default_rng(seed)
    m = len(dirs)
    U_align = cc.align_unitary(M_raw)
    tr = float(np.trace(M_raw).real)
    U8 = np.kron(U_align, cc.I4)
    M = U8.conj().T @ (M_raw / tr) @ U8
    M = 0.5 * (M + M.conj().T)
    M_B, M_x, M_y, M_z = cc.pauli_comps(M)

    # Subtract exact absorption margins from target!
    tB = M_B - (delta_abs / 4.0) * cc.I4 - (delta_1 / 4.0) * cc.I4
    tx_m = M_x
    ty_m = M_y
    tz_m = M_z - (delta_abs / 4.0) * (1.0 - eta_p) * p_xi * cc.I4
    cM = [cc.pack_hs(X) for X in (tB, tx_m, ty_m, tz_m)]
    scales = [axy, axy, bz]

    seen = set(); S_list = []
    if warm_S is not None and len(warm_S) > 0 and len(warm_S[0]) == m:
        for s in warm_S:
            key = s.tobytes()
            if key not in seen:
                seen.add(key); S_list.append(s.astype(np.float64))
    else:
        for d in np.vstack([dirs, -dirs, fib_sphere(80)]):
            s = np.where(dirs @ d >= 0, 1.0, -1.0)
            key = s.tobytes()
            if key not in seen:
                seen.add(key); S_list.append(s)

    def oracle(Y_B, Y_x, n_top):
        found = {}
        for _ in range(55):
            phv = rng.normal(size=4) + 1j * rng.normal(size=4); phv /= la.norm(phv)
            for _ in range(8):
                sc = np.einsum("i,xij,j->x", phv.conj(), Y_x, phv).real
                s = np.where(sc >= 0, 1.0, -1.0)
                ev, ec = la.eigh(Y_B + np.tensordot(s, Y_x, 1))
                phv = ec[:, -1]
            val = float(ev[-1]); key = s.tobytes()
            if key not in found or val > found[key][0]:
                found[key] = (val, s.copy())
        return sorted(found.values(), key=lambda x: -x[0])[:n_top]

    target_sum_E = 0.70 * (delta_abs / 4.0)
    last_cert = None
    for rnd in range(max_rounds):
        S = np.array(S_list, dtype=np.float64); K = len(S)
        n_sig = 16 * K; n_R = 32; n_chi = 48; n_E = 16 * m
        off_R = n_sig; off_chi = off_R + n_R; off_E = off_chi + n_chi; nvar = off_E + n_E
        q = np.zeros(nvar)
        p_idx = np.arange(off_E, nvar)
        P = sp.csc_matrix((np.ones(n_E), (p_idx, p_idx)), shape=(nvar, nvar))
        rows, cols, vals = [], [], []
        for p in range(16):
            for k in range(K):
                rows.append(p); cols.append(16 * k + p); vals.append(1.0)
            rows.append(p); cols.append(off_R + p); vals.append(1.0)
            rows.append(p); cols.append(off_R + 16 + p); vals.append(1.0)
        for j in range(3):
            br = 16 * (j + 1)
            for p in range(16):
                if j == 2 and p_xi > 0.0:
                    for k in range(K):
                        rows.append(br + p); cols.append(16 * k + p); vals.append((1.0 - eta_p) * p_xi)
                rows.append(br + p); cols.append(off_chi + 16 * j + p); vals.append(eta_p * scales[j])
                if j == 2:
                    rows.append(br + p); cols.append(off_R + p); vals.append(1.0)
                    rows.append(br + p); cols.append(off_R + 16 + p); vals.append(-1.0)
        for x in range(m):
            br = 64 + 16 * x
            for p in range(16):
                for k in range(K):
                    rows.append(br + p); cols.append(16 * k + p); vals.append(S[k, x])
                for j in range(3):
                    if abs(dirs[x, j]) > 1e-15:
                        rows.append(br + p); cols.append(off_chi + 16 * j + p); vals.append(-dirs[x, j])
                rows.append(br + p); cols.append(off_E + 16 * x + p); vals.append(-1.0)
        neq = 64 + 16 * m; br = neq
        for k in range(K + 2):
            ok = 16 * k
            rows.extend(br + MR); cols.extend(ok + MC); vals.extend(-MV); br += 36
        A_sp = sp.csc_matrix((vals, (rows, cols)), shape=(br, nvar))
        b = np.zeros(br); b[:64] = np.concatenate(cM)
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.max_threads = 1
        sol = clarabel.DefaultSolver(
            P, q, A_sp, b,
            [clarabel.ZeroConeT(neq)] + [clarabel.PSDTriangleConeT(8)] * (K + 2),
            settings
        ).solve()
        x = np.asarray(sol.x, dtype=np.float64)
        sigs_p = x[:n_sig].reshape(K, 16)
        R0_p = x[off_R:off_R + 16]
        R1_p = x[off_R + 16:off_R + 32]
        chi_p = x[off_chi:off_chi + 48].reshape(3, 16)
        E_p = x[off_E:nvar].reshape(m, 16)
        sum_E_F = float(np.sum(np.linalg.norm(E_p, axis=1)))
        last_cert = (U_align, S, sigs_p, R0_p, R1_p, chi_p, sum_E_F)

        if sum_E_F <= target_sum_E:
            try:
                diag = cc.verify_vertex_cert(
                    M_raw, A0_raw, U_align, p_xi, eta_p, dirs, axy, bz,
                    S, sigs_p, R0_p, R1_p, chi_p, delta_abs, delta_1
                )
                return True, last_cert, diag, S_list
            except AssertionError:
                pass

        z = np.asarray(sol.z, dtype=np.float64)
        zB = cc.unpack_hs(z[:16]); zZ = cc.unpack_hs(z[48:64])
        Y_B = -(zB + (1.0 - eta_p) * p_xi * zZ)
        Y_x = np.array([-cc.unpack_hs(z[64 + 16 * xx:64 + 16 * (xx + 1)]) for xx in range(m)])
        top = oracle(Y_B, Y_x, add_per_round * 2)

        # Prune inactive strategies (keep those with trace > 1e-6 to avoid K ballooning!)
        tr_sigs = np.sum(sigs_p[:, :4], axis=1)
        kept_S = []; seen_new = set()
        for k in range(K):
            if tr_sigs[k] > 1e-6:
                kept_S.append(S[k]); seen_new.add(S[k].tobytes())
        added = 0
        for val, s in top:
            if val <= 1e-10:
                break
            key = s.tobytes()
            if key not in seen_new:
                seen_new.add(key); kept_S.append(s); added += 1
                if added >= add_per_round:
                    break
        S_list = kept_S; seen = seen_new
        if added == 0:
            break

    # Final check if within actual delta_abs/4 even if > 0.45*delta_abs/4
    U_align, S, sigs_p, R0_p, R1_p, chi_p, sum_E_F = last_cert
    try:
        diag = cc.verify_vertex_cert(
            M_raw, A0_raw, U_align, p_xi, eta_p, dirs, axy, bz,
            S, sigs_p, R0_p, R1_p, chi_p, delta_abs, delta_1
        )
        return True, last_cert, diag, S_list
    except AssertionError as e:
        return False, last_cert, {"error": str(e), "sum_E_F": sum_E_F}, S_list

# Worker initializer caches exact polyhedra float64 arrays
_WORKER_POLY = {}
def _init_worker():
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["RAYON_NUM_THREADS"] = "1"
    ap, _, _ = ph.build_dp_exact(dps=40)
    a46, _, _ = ph.build_d46_exact(dps=40)
    _WORKER_POLY["Dp"] = np.array([[float(x) for x in v] for v in ap], dtype=np.float64)
    _WORKER_POLY["D46"] = np.array([[float(x) for x in v] for v in a46], dtype=np.float64)

def _run_band(band_slices):
    """Process a contiguous band of slices sequentially, warm-starting across both vertices and slices!"""
    results = []
    # Cache last successful strategy set per (poly, V) and global fallback
    last_global = None
    last_by_key = {}
    out_dir = os.path.join(HERE, "certs")
    for sl in band_slices:
        t0 = time.time()
        out_path = os.path.join(out_dir, f"slice_{sl['idx']:02d}.npz")
        if os.path.exists(out_path):
            continue
        dirs = _WORKER_POLY[sl["poly"]]
        axy = float(sl["axy"]); bz = float(sl["bz"])
        p_xi = float(sl["p_xi"]); eta_p = float(sl["eta_p"])
        h_t = float(sl["h_target"])
        kind = sl["kind"]
        r_lo = float(sl["r_lo"]); r_hi = float(sl["r_hi"])
        mu = float(sl["mu"]) if kind == "asym" else None
        ec = float(sl["ec"]) if kind == "asym" else None
        verts_mp, tris, hv_mp, _ = geo.build_domain_mesh_mp(sl["r_lo"], h_t, dps=40)
        V = len(verts_mp)
        order = list(range(V - 1, -1, -1))
        d_abs0 = 8e-5 if r_hi < 0.12 else 2e-4
        if last_global is not None and len(last_global[0]) != len(dirs):
            last_global = None
        warm = last_global
        pack = {}
        max_E = 0.0; max_dM = 0.0; min_ev = 1.0; max_K = 0
        failed_msg = None
        for vi in order:
            xv = float(verts_mp[vi][0]); yv = float(verts_mp[vi][1]); hvv = float(hv_mp[vi])
            M_raw, A0_raw = cc.make_M_raw(xv, yv, hvv, kind, r_hi, r_min=r_lo, mu=mu, ec=ec)
            w_init = last_by_key.get((sl["poly"], V, vi), warm)
            ok = False
            for d_abs, d_1, mr, apr, use_w in [
                (d_abs0, 2e-6, 18, 30, w_init),
                (d_abs0, 2e-6, 28, 35, warm if w_init is not warm else None),
                (min(4e-4, 2.5 * d_abs0), 4e-6, 32, 40, None),
            ]:
                ok, cert, diag, new_w = solve_vertex_qp(
                    M_raw, A0_raw, p_xi, eta_p, dirs, axy, bz,
                    warm_S=use_w, delta_abs=d_abs, delta_1=d_1,
                    max_rounds=mr, add_per_round=apr, seed=sl["idx"] * 1000 + vi
                )
                if ok:
                    warm = new_w
                    last_global = new_w
                    last_by_key[(sl["poly"], V, vi)] = new_w
                    U_align, S, sigs_p, R0_p, R1_p, chi_p, _ = cert
                    S_bits = np.packbits((S > 0).astype(np.uint8), axis=1)
                    pack[f"U_{vi}"] = U_align
                    pack[f"S_{vi}"] = S_bits
                    pack[f"sig_{vi}"] = sigs_p
                    pack[f"R0_{vi}"] = R0_p
                    pack[f"R1_{vi}"] = R1_p
                    pack[f"chi_{vi}"] = chi_p
                    pack[f"d_{vi}"] = np.array([d_abs, d_1], dtype=np.float64)
                    max_E = max(max_E, diag["sum_E_F"])
                    max_dM = max(max_dM, diag["dM_F"])
                    min_ev = min(min_ev, diag["min_ev"])
                    max_K = max(max_K, diag["K"])
                    break
            if not ok:
                failed_msg = f"FAIL slice {sl['idx']} v={vi} ({xv:.4f},{yv:.4f}) h={hvv:.4f}: {diag}"
                break
        if failed_msg is not None:
            print(f"[FAIL] {failed_msg}", flush=True)
            results.append((sl["idx"], False, failed_msg, time.time() - t0, V))
        else:
            np.savez_compressed(out_path, V=np.int32(V), m=np.int32(len(dirs)), **pack)
            msg = f"slice {sl['idx']:02d} [{sl['r_lo']},{sl['r_hi']}] {sl['poly']} p={sl['p_xi']} V={V:2d}: maxE={max_E:.2e} maxdM={max_dM:.2e} minEv={min_ev:.1e} maxK={max_K:3d} dt={time.time()-t0:.1f}s"
            print(f"[OK]   {msg}", flush=True)
            results.append((sl["idx"], True, msg, time.time() - t0, V))
    return results

def main():
    n_workers = int(os.environ.get("GEN_WORKERS", "10"))
    out_dir = os.path.join(HERE, "certs")
    os.makedirs(out_dir, exist_ok=True)
    slices = build_schedule()
    with open(os.path.join(out_dir, "schedule.json"), "w") as f:
        json.dump(slices, f, indent=2)
    only = os.environ.get("GEN_ONLY")
    if only:
        want = {int(x) for x in only.split(",")}
        todo = [s for s in slices if s["idx"] in want]
    else:
        todo = [s for s in slices if not os.path.exists(os.path.join(out_dir, f"slice_{s['idx']:02d}.npz"))]
    print(f"Total slices in schedule: {len(slices)}, to generate: {len(todo)}, workers: {n_workers}", flush=True)
    # Group todo into n_workers contiguous bands (weighted by poly cost * approx V)!
    weights = [(2.0 if s["poly"] == "Dp" else 1.0) * (1.0 if float(s["r_lo"]) > 0.7 else 2.0 if float(s["r_lo"]) > 0.4 else 3.0) for s in todo]
    tot_w = sum(weights); nb = min(n_workers, max(1, len(todo)))
    bands = [[] for _ in range(nb)]
    cur_b = 0; acc = 0.0
    for s, w in zip(todo, weights):
        if cur_b < nb - 1 and acc >= (cur_b + 1) * tot_w / nb and len(bands[cur_b]) > 0:
            cur_b += 1
        bands[cur_b].append(s); acc += w
    bands = [b for b in bands if len(b) > 0]
    for bi, b in enumerate(bands):
        print(f"  band {bi}: slices {[s['idx'] for s in b]}", flush=True)
    t0 = time.time()
    failed = []
    tot_V = 0
    with mp_proc.Pool(processes=len(bands), initializer=_init_worker) as pool:
        for res_list in pool.imap_unordered(_run_band, bands):
            for idx, ok, msg, dt, V in res_list:
                tot_V += V
                if not ok:
                    failed.append((idx, msg))
    print(f"\nDONE in {time.time()-t0:.1f}s: {len(todo)-len(failed)}/{len(todo)} slices OK, {tot_V} vertices, {len(failed)} failures.", flush=True)
    if failed:
        for idx, msg in failed:
            print("  FAILED:", msg)
        sys.exit(1)

if __name__ == "__main__":
    main()
