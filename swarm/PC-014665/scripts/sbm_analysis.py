"""
Evaluate Morel-Balbi & Kirkley (2024) microcanonical directed SBM MDL (multigraph & weighted)
across all candidate partitions, plus fast scalar-delta refinement on SE & UK LTLA,
and empirical flow-count scaling (w -> lambda * w) test.
"""
import json, math, sys, time
import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_DATA = _os.path.join(_ROOT, "data")
_RES  = _os.path.join(_ROOT, "results")
sys.path.insert(0, _ROOT)
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
from scipy.special import gammaln
import delineate as D

LN2 = D.LN2

def refine_sbm_fast(N, src, dst, w, init_labels, mode="weighted", max_passes=10, top_k=15, seed=0):
    """Lightweight exact-delta SBM MDL node-swap refiner (only tests top_k connected clusters + singleton)."""
    rng = np.random.default_rng(seed)
    m = w > 0
    s, t, wt = src[m].astype(np.int32), dst[m].astype(np.int32), w[m].astype(np.float64)
    E_tot, W_tot = float(len(wt)), float(wt.sum())
    out_n, in_n, _, sw, _, _ = D.build_adj_lists(N, s, t, wt)
    out_idx = [np.fromiter(d.keys(), dtype=np.int32) for d in out_n]
    out_wt  = [np.fromiter(d.values(), dtype=np.float64) for d in out_n]
    in_idx  = [np.fromiter(d.keys(), dtype=np.int32) for d in in_n]
    in_wt   = [np.fromiter(d.values(), dtype=np.float64) for d in in_n]

    comm = D._relabel(init_labels.copy()).astype(np.int32)
    B = int(comm.max()) + 1
    nc = np.bincount(comm, minlength=B).astype(np.float64)
    Emat = np.zeros((B, B), dtype=np.float64)
    Wmat = np.zeros((B, B), dtype=np.float64)
    np.add.at(Emat, (comm[s], comm[t]), 1.0)
    np.add.at(Wmat, (comm[s], comm[t]), wt)

    def bcost_scalar(nr_ns, ev, wv):
        if ev <= 0.0:
            return 0.0
        if mode == "multigraph":
            return (gammaln(nr_ns + wv) - gammaln(wv + 1.0) - gammaln(nr_ns)) / LN2
        c = (gammaln(nr_ns + 1.0) - gammaln(ev + 1.0) - gammaln(nr_ns - ev + 1.0)) / LN2 if 0.0 < ev < nr_ns else 0.0
        if wv > ev and ev >= 1.0:
            c += (gammaln(wv) - gammaln(ev) - gammaln(wv - ev + 1.0)) / LN2
        return c

    def bcost_arr(nr_ns, ev, wv):
        out = np.zeros_like(nr_ns, dtype=np.float64)
        if mode == "multigraph":
            mm = (nr_ns > 0) & (wv > 0)
            if np.any(mm):
                out[mm] = (gammaln(nr_ns[mm] + wv[mm]) - gammaln(wv[mm] + 1.0) - gammaln(nr_ns[mm])) / LN2
        else:
            mm = (ev > 0) & (ev < nr_ns)
            if np.any(mm):
                out[mm] = (gammaln(nr_ns[mm] + 1.0) - gammaln(ev[mm] + 1.0) - gammaln(nr_ns[mm] - ev[mm] + 1.0)) / LN2
            mm2 = (wv > ev) & (ev >= 1.0)
            if np.any(mm2):
                out[mm2] += (gammaln(wv[mm2]) - gammaln(ev[mm2]) - gammaln(wv[mm2] - ev[mm2] + 1.0)) / LN2
        return out

    def B_cost(Bv):
        pb = D._log2_binom(N - 1.0, Bv - 1.0)
        if mode == "multigraph":
            return pb + D._log2_multiset(float(Bv)*float(Bv), W_tot)
        return pb + D._log2_multiset(float(Bv)*float(Bv), E_tot) + D._log2_multiset(float(Bv)*float(Bv), W_tot)

    Cmat = bcost_arr(np.outer(nc, nc), Emat, Wmat)
    row_s = Cmat.sum(axis=1)
    col_s = Cmat.sum(axis=0)

    for _p in range(max_passes):
        moved = 0
        for i in rng.permutation(N):
            ci = int(comm[i])
            nci = nc[ci]
            if nci <= 1.0:
                pass
            oi, ow = out_idx[i], out_wt[i]
            ii, iw = in_idx[i], in_wt[i]
            swi = float(sw[i]); sei = 1.0 if swi > 0 else 0.0
            eo = np.bincount(comm[oi], minlength=B).astype(np.float64) if len(oi) else np.zeros(B)
            wo = np.bincount(comm[oi], weights=ow, minlength=B) if len(oi) else np.zeros(B)
            ei = np.bincount(comm[ii], minlength=B).astype(np.float64) if len(ii) else np.zeros(B)
            wi = np.bincount(comm[ii], weights=iw, minlength=B) if len(ii) else np.zeros(B)
            score = wo + wi; score[ci] = -1.0
            nz = np.flatnonzero(score > 0)
            if len(nz) > top_k:
                nz = nz[np.argpartition(-score[nz], top_k)[:top_k]]
            cands = nz.tolist()
            nci_n = nci - 1.0
            dB_rem = -1 if nci_n == 0 else 0
            dgnc_rem = (gammaln(nci_n + 1.0) - gammaln(nci + 1.0)) / LN2
            # Precompute row/col ci without i
            if nci_n > 0:
                nr_ci = nci_n * nc
                new_r_ci = bcost_arr(nr_ci, Emat[ci] - eo, Wmat[ci] - wo)
                new_c_ci = bcost_arr(nr_ci, Emat[:, ci] - ei, Wmat[:, ci] - wi)
                sr_ci = float(new_r_ci.sum()) - float(new_r_ci[ci])
                sc_ci = float(new_c_ci.sum()) - float(new_c_ci[ci])
            else:
                new_r_ci = np.zeros(B); new_c_ci = np.zeros(B); sr_ci = 0.0; sc_ci = 0.0
            best_c = ci; best_d = 0.0
            Bc_cur = B_cost(B)
            Bc_rem = B_cost(B + dB_rem) - Bc_cur
            for cb in cands:
                ncb = nc[cb]; ncb_n = ncb + 1.0
                dgnc = dgnc_rem + (gammaln(ncb_n + 1.0) - gammaln(ncb + 1.0)) / LN2
                old_b = (row_s[ci] + col_s[ci] - Cmat[ci, ci]) + (row_s[cb] + col_s[cb] - Cmat[cb, cb]) - Cmat[ci, cb] - Cmat[cb, ci]
                nr_cb = ncb_n * nc
                new_r_cb = bcost_arr(nr_cb, Emat[cb] + eo, Wmat[cb] + wo)
                new_c_cb = bcost_arr(nr_cb, Emat[:, cb] + ei, Wmat[:, cb] + wi)
                new_b = (sr_ci - new_r_ci[cb]) + (sc_ci - new_c_ci[cb])
                new_b += float(new_r_cb.sum()) - float(new_r_cb[ci]) - float(new_r_cb[cb])
                new_b += float(new_c_cb.sum()) - float(new_c_cb[ci]) - float(new_c_cb[cb])
                new_b += bcost_scalar(nci_n*nci_n, Emat[ci,ci]-eo[ci]-ei[ci]-sei, Wmat[ci,ci]-wo[ci]-wi[ci]-swi) if nci_n > 0 else 0.0
                new_b += bcost_scalar(nci_n*ncb_n, Emat[ci,cb]-ei[cb]+eo[ci],     Wmat[ci,cb]-wi[cb]+wo[ci]) if nci_n > 0 else 0.0
                new_b += bcost_scalar(ncb_n*nci_n, Emat[cb,ci]-eo[cb]+ei[ci],     Wmat[cb,ci]-wo[cb]+wi[ci]) if nci_n > 0 else 0.0
                new_b += bcost_scalar(ncb_n*ncb_n, Emat[cb,cb]+eo[cb]+ei[cb]+sei, Wmat[cb,cb]+wo[cb]+wi[cb]+swi)
                dm = Bc_rem - dgnc + (new_b - old_b)
                if dm < best_d - 1e-9:
                    best_d = dm; best_c = cb
            if best_c != ci:
                cb = best_c
                Emat[ci] -= eo; Wmat[ci] -= wo
                Emat[:, ci] -= ei; Wmat[:, ci] -= wi
                Emat[ci, ci] -= sei; Wmat[ci, ci] -= swi
                Emat[cb] += eo; Wmat[cb] += wo
                Emat[:, cb] += ei; Wmat[:, cb] += wi
                Emat[cb, cb] += sei; Wmat[cb, cb] += swi
                nc[ci] -= 1.0; nc[cb] += 1.0
                comm[i] = cb
                if nc[ci] <= 0.0:
                    keep = np.ones(B, dtype=bool); keep[ci] = False
                    comm[comm > ci] -= 1
                    nc = nc[keep]; Emat = Emat[np.ix_(keep, keep)]; Wmat = Wmat[np.ix_(keep, keep)]
                    B -= 1
                    Cmat = bcost_arr(np.outer(nc, nc), Emat, Wmat)
                    row_s = Cmat.sum(axis=1); col_s = Cmat.sum(axis=0)
                else:
                    for g in (ci, cb):
                        nr = nc[g] * nc
                        nr_v = bcost_arr(nr, Emat[g], Wmat[g])
                        nc_v = bcost_arr(nr, Emat[:, g], Wmat[:, g])
                        # Update row_s / col_s incrementally
                        row_s += (nc_v - Cmat[:, g])
                        col_s += (nr_v - Cmat[g])
                        Cmat[g] = nr_v; Cmat[:, g] = nc_v
                        row_s[g] = float(Cmat[g].sum()); col_s[g] = float(Cmat[:, g].sum())
                moved += 1
        if moved == 0:
            break
    lab = D._relabel(comm)
    return lab, D.eval_sbm_mdl(lab, s, t, wt, N, mode=mode)

def main():
    out = {}
    for key_id, path, use_inp in [
        ("se_2019", f"{_DATA}/se_muni_2019.npz", False),
        ("se_2021", f"{_DATA}/se_muni_2021.npz", False),
        ("uk_ltla_all", f"{_DATA}/uk_ltla_2021.npz", False),
        ("uk_ltla_inp", f"{_DATA}/uk_ltla_2021.npz", True),
        ("uk_utla_all", f"{_DATA}/uk_utla_2021.npz", False),
        ("us_2020", f"{_DATA}/us_county_2020.npz", False),
    ]:
        d = np.load(path, allow_pickle=True)
        N = len(d["codes"])
        src, dst, w = (d["src_inp"], d["dst_inp"], d["w_inp"]) if use_inp else (d["src"], d["dst"], d["w"])
        w = w.astype(np.float64)
        parts = dict(np.load(f"{_RES}/{key_id}_parts.npz"))
        print(f"\n=== SBM MDL EVALUATION: {key_id} (N={N}, E={len(w):,}, M={int(w.sum()):,}) ===")
        rows = {}
        print(f"{'Partition':12s} {'B':>4s} {'MDL_MG':>13s} {'MG/M':>8s} {'MDL_W':>13s} {'W/M':>8s}")
        for pk, plab in parts.items():
            mg = D.eval_sbm_mdl(plab, src, dst, w, N, "multigraph")
            wt_m = D.eval_sbm_mdl(plab, src, dst, w, N, "weighted")
            B = int(D._relabel(plab).max()) + 1
            rows[pk] = {"B": B, "MDL_MG": float(mg), "MDL_W": float(wt_m)}
            print(f"{pk:12s} {B:4d} {mg:13.1f} {mg/w.sum():8.4f} {wt_m:13.1f} {wt_m/w.sum():8.4f}")
        # Add single-block B=1 baseline!
        b1 = np.zeros(N, dtype=np.int32)
        mg1 = D.eval_sbm_mdl(b1, src, dst, w, N, "multigraph")
        w1 = D.eval_sbm_mdl(b1, src, dst, w, N, "weighted")
        rows["One_block"] = {"B": 1, "MDL_MG": float(mg1), "MDL_W": float(w1)}
        print(f"{'One_block':12s} {1:4d} {mg1:13.1f} {mg1/w.sum():8.4f} {w1:13.1f} {w1/w.sum():8.4f}")
        best_mg = min(rows.items(), key=lambda kv: kv[1]["MDL_MG"])
        best_w  = min(rows.items(), key=lambda kv: kv[1]["MDL_W"])
        print(f"  -> Best among candidates: MG={best_mg[0]} (B={best_mg[1]['B']}), W={best_w[0]} (B={best_w[1]['B']})")
        # Run fast refinement on SE & UK LTLA/UTLA (from best 2 candidates)
        ref_res = {}
        if N <= 400:
            for mode, init_k in [("multigraph", best_mg[0]), ("weighted", best_w[0])]:
                t0 = time.time()
                inits = list({init_k, "Q_dir", "L_ret", "L_sym"})
                bm, bl = 1e30, None
                for ik in inits:
                    if ik not in parts: continue
                    lr, mr = refine_sbm_fast(N, src, dst, w, parts[ik], mode=mode, max_passes=8, top_k=15, seed=0)
                    if mr < bm: bm, bl = mr, lr
                ev = D.evaluate_partition(bl, src, dst, w, N)
                ref_res[mode] = {"MDL": float(bm), "eval": ev, "time_s": round(time.time()-t0, 2)}
                print(f"  -> Refined SBM_{mode}: B={ev['B']}, MDL={bm:.1f}, SC_g={ev['SC_glob']:.3f}, SC_off={ev['SC_off']:.3f}, SC_m={ev['SC_med']:.3f}, CS={ev['CS']:.3f} ({time.time()-t0:.1f}s)")
                np.savez_compressed(f"{_RES}/{key_id}_sbm_{mode}.npz", labels=bl)
        out[key_id] = {"candidates": rows, "refined": ref_res}
    with open(f"{_RES}/sbm_mdl_summary.json", "w") as f:
        json.dump(out, f, indent=2)

if __name__ == "__main__":
    main()
