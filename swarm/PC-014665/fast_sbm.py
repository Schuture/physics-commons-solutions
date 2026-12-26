"""
Fast vectorized exact microcanonical directed SBM MDL (Morel-Balbi & Kirkley 2024, Eqs. 11-16).
Uses dense/NumPy block matrices + exact node-move refinement (exact delta) so N<=400 runs in ~1-3s.
For N>400 (e.g. US 3144 counties), uses sparse flow/adjacency-constrained agglomeration.
"""
import math, sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.special import gammaln
import delineate as D

LN2 = D.LN2

def _v_log2_binom(n, k):
    out = np.zeros_like(n, dtype=np.float64)
    m = (k > 0) & (k < n)
    if np.any(m):
        out[m] = (gammaln(n[m] + 1.0) - gammaln(k[m] + 1.0) - gammaln(n[m] - k[m] + 1.0)) / LN2
    return out

def _v_log2_multiset(a, b):
    out = np.zeros_like(a, dtype=np.float64)
    m = (a > 0) & (b > 0)
    if np.any(m):
        out[m] = (gammaln(a[m] + b[m]) - gammaln(b[m] + 1.0) - gammaln(a[m])) / LN2
    return out

def _blk_cost_vec(nr_ns, ev, wv, mode):
    if mode == "multigraph":
        return _v_log2_multiset(nr_ns, wv)
    else:
        c = _v_log2_binom(nr_ns, ev)
        m = (wv > ev) & (ev >= 1.0)
        if np.any(m):
            c[m] += _v_log2_binom(wv[m] - 1.0, ev[m] - 1.0)
        return c

def fast_refine_sbm_dense(N, src, dst, w, init_labels, mode="weighted", max_passes=25, seed=0):
    """Exact node-move refinement using dense (B, B) block matrices E_mat, W_mat. Blazing fast for N<=600."""
    rng = np.random.default_rng(seed)
    m = w > 0
    s, t, wt = src[m].astype(np.int32), dst[m].astype(np.int32), w[m].astype(np.float64)
    E_tot = float(len(wt))
    W_tot = float(wt.sum())

    # Build node adjacency (out, in, self)
    out_n, in_n, _, sw, _, _ = D.build_adj_lists(N, s, t, wt)
    out_idx = [np.array(list(d.keys()), dtype=np.int32) for d in out_n]
    out_wt  = [np.array(list(d.values()), dtype=np.float64) for d in out_n]
    in_idx  = [np.array(list(d.keys()), dtype=np.int32) for d in in_n]
    in_wt   = [np.array(list(d.values()), dtype=np.float64) for d in in_n]

    comm = D._relabel(init_labels.copy()).astype(np.int32)
    B = int(comm.max()) + 1
    # Keep fixed capacity cap = B + 1 (last slot reserved for testing new singleton; expand if used)
    def pack(comm_):
        cl = D._relabel(comm_).astype(np.int32)
        B_ = int(cl.max()) + 1
        nc_ = np.bincount(cl, minlength=B_).astype(np.float64)
        E_ = np.zeros((B_, B_), dtype=np.float64)
        W_ = np.zeros((B_, B_), dtype=np.float64)
        np.add.at(E_, (cl[s], cl[t]), 1.0)
        np.add.at(W_, (cl[s], cl[t]), wt)
        return cl, B_, nc_, E_, W_

    comm, B, nc, Emat, Wmat = pack(comm)

    def B_cost(Bv):
        pb = D._log2_binom(N - 1.0, Bv - 1.0)
        if mode == "multigraph":
            return pb + D._log2_multiset(float(Bv)*float(Bv), W_tot)
        else:
            return pb + D._log2_multiset(float(Bv)*float(Bv), E_tot) + D._log2_multiset(float(Bv)*float(Bv), W_tot)

    # Maintain row/col costs: row_cost[r] = sum_s cost(r, s)
    def calc_cost_mat(nc_, E_, W_):
        return _blk_cost_vec(np.outer(nc_, nc_), E_, W_, mode)

    Cmat = calc_cost_mat(nc, Emat, Wmat)

    for _p in range(max_passes):
        moved = 0
        for i in rng.permutation(N):
            ci = int(comm[i])
            nci = nc[ci]
            oi, ow = out_idx[i], out_wt[i]
            ii, iw = in_idx[i], in_wt[i]
            swi = float(sw[i]); sei = 1.0 if swi > 0 else 0.0
            # aggregate node i's out/in edges by community
            eo = np.bincount(comm[oi], minlength=B).astype(np.float64) if len(oi) else np.zeros(B)
            wo = np.bincount(comm[oi], weights=ow, minlength=B) if len(oi) else np.zeros(B)
            ei = np.bincount(comm[ii], minlength=B).astype(np.float64) if len(ii) else np.zeros(B)
            wi = np.bincount(comm[ii], weights=iw, minlength=B) if len(ii) else np.zeros(B)

            # Vectorized candidate evaluation across ALL existing communities b != ci
            # Old cost of rows/cols touching ci or cb: for each cb != ci,
            # old = (row_ci + col_ci - C[ci,ci]) + (row_cb + col_cb - C[cb,cb]) - C[ci,cb] - C[cb,ci]
            row_s = Cmat.sum(axis=1)
            col_s = Cmat.sum(axis=0)
            nci_n = nci - 1.0
            # Candidate row/col updates for ci (excluding ci & cb)
            # First compute new row ci and col ci if i simply disappears (nci -> nci_n)
            er_ci = Emat[ci] - eo; wr_ci = Wmat[ci] - wo
            ec_ci = Emat[:, ci] - ei; wc_ci = Wmat[:, ci] - wi
            nr_ci_vec = nci_n * nc
            new_row_ci = _blk_cost_vec(nr_ci_vec, er_ci, wr_ci, mode) if nci_n > 0 else np.zeros(B)
            new_col_ci = _blk_cost_vec(nr_ci_vec, ec_ci, wc_ci, mode) if nci_n > 0 else np.zeros(B)
            # Similarly for every cb, new row cb and col cb if i is added to cb (ncb -> nc+1)
            # Note: evaluate cb one-by-one only on top/all cb; vectorize rows!
            best_c = ci; best_d = 0.0
            dB_rem = -1 if nci_n == 0 else 0
            dgnc_rem = (gammaln(nci_n + 1.0) - gammaln(nci + 1.0)) / LN2
            # Restrict candidates to communities connected to i (plus new singleton)
            cands = np.flatnonzero((eo + ei) > 0)
            cands = [int(c) for c in cands if c != ci]
            # Also allow a random non-neighbor or all if B <= 60
            if B <= 60:
                cands = [c for c in range(B) if c != ci]
            if nci > 1.0:
                cands.append(-1)  # new singleton!

            for cb in cands:
                if cb == -1:
                    dBc = B_cost(B + 1) - B_cost(B)
                    dgnc = dgnc_rem  # gammaln(2)=0
                    old_blk = row_s[ci] + col_s[ci] - Cmat[ci, ci]
                    # New row/col ci (with ci->ci adjusted)
                    ne_cc = Emat[ci, ci] - eo[ci] - ei[ci] - sei
                    nw_cc = Wmat[ci, ci] - wo[ci] - wi[ci] - swi
                    # ci->new gets eo[ci], new->ci gets ei[ci], new->new gets sei
                    new_blk = (new_row_ci.sum() - new_row_ci[ci]) + (new_col_ci.sum() - new_col_ci[ci])
                    new_blk += float(_blk_cost_vec(np.array([nci_n*nci_n]), np.array([ne_cc]), np.array([nw_cc]), mode)[0])
                    new_blk += float(_blk_cost_vec(np.array([nci_n]), np.array([ei[ci]]), np.array([wi[ci]]), mode)[0])
                    new_blk += float(_blk_cost_vec(np.array([nci_n]), np.array([eo[ci]]), np.array([wo[ci]]), mode)[0])
                    # new row/col to k != ci
                    mask = np.ones(B, dtype=bool); mask[ci] = False
                    new_blk += float(_blk_cost_vec(nc[mask], eo[mask], wo[mask], mode).sum())
                    new_blk += float(_blk_cost_vec(nc[mask], ei[mask], wi[mask], mode).sum())
                    # new->new (1x1) = 0 cost always!
                    dm = dBc - dgnc + (new_blk - old_blk)
                else:
                    ncb = nc[cb]; ncb_n = ncb + 1.0
                    dBc = B_cost(B + dB_rem) - B_cost(B)
                    dgnc = dgnc_rem + (gammaln(ncb_n + 1.0) - gammaln(ncb + 1.0)) / LN2
                    old_blk = (row_s[ci] + col_s[ci] - Cmat[ci, ci]) + (row_s[cb] + col_s[cb] - Cmat[cb, cb]) - Cmat[ci, cb] - Cmat[cb, ci]
                    # 4 new corner entries
                    ne_cc = Emat[ci, ci] - eo[ci] - ei[ci] - sei; nw_cc = Wmat[ci, ci] - wo[ci] - wi[ci] - swi
                    ne_cb = Emat[ci, cb] - ei[cb] + eo[ci];       nw_cb = Wmat[ci, cb] - wi[cb] + wo[ci]
                    ne_bc = Emat[cb, ci] - eo[cb] + ei[ci];       nw_bc = Wmat[cb, ci] - wo[cb] + wi[ci]
                    ne_bb = Emat[cb, cb] + eo[cb] + ei[cb] + sei; nw_bb = Wmat[cb, cb] + wo[cb] + wi[cb] + swi
                    # other entries k not in {ci, cb}
                    nr_cb_vec = ncb_n * nc
                    new_row_cb = _blk_cost_vec(nr_cb_vec, Emat[cb] + eo, Wmat[cb] + wo, mode)
                    new_col_cb = _blk_cost_vec(nr_cb_vec, Emat[:, cb] + ei, Wmat[:, cb] + wi, mode)
                    new_blk = (new_row_ci.sum() - new_row_ci[ci] - new_row_ci[cb]) + (new_col_ci.sum() - new_col_ci[ci] - new_col_ci[cb])
                    new_blk += (new_row_cb.sum() - new_row_cb[ci] - new_row_cb[cb]) + (new_col_cb.sum() - new_col_cb[ci] - new_col_cb[cb])
                    c4 = _blk_cost_vec(
                        np.array([nci_n*nci_n, nci_n*ncb_n, ncb_n*nci_n, ncb_n*ncb_n]),
                        np.array([ne_cc, ne_cb, ne_bc, ne_bb]),
                        np.array([nw_cc, nw_cb, nw_bc, nw_bb]), mode)
                    new_blk += float(c4.sum())
                    dm = dBc - dgnc + (new_blk - old_blk)
                if dm < best_d - 1e-9:
                    best_d = dm; best_c = cb
            if best_c != ci:
                if best_c == -1:
                    comm[i] = B
                    comm, B, nc, Emat, Wmat = pack(comm)
                    Cmat = calc_cost_mat(nc, Emat, Wmat)
                else:
                    cb = best_c
                    # update Emat, Wmat
                    Emat[ci] -= eo; Wmat[ci] -= wo
                    Emat[:, ci] -= ei; Wmat[:, ci] -= wi
                    Emat[ci, ci] -= sei; Wmat[ci, ci] -= swi
                    # Note: removing i from (ci, cb) already subtracted eo[cb] and ei[cb] above!
                    Emat[cb] += eo; Wmat[cb] += wo
                    Emat[:, cb] += ei; Wmat[:, cb] += wi
                    Emat[cb, cb] += sei; Wmat[cb, cb] += swi
                    # Wait: check (ci, cb) and (cb, ci):
                    # Above we did: E[ci,cb] -= eo[cb] (OK) AND E[ci,cb] += ei[cb] (Wait: i in ci receiving from cb moved to cb->cb, so we added ei[cb] to col cb which hits (ci, cb)? NO, col cb row cb gets ei[cb], wait: E[:, cb] += ei ADDS ei[ci] to E[ci, cb]!!).
                    # Let's verify: originally edge from j in cb to i in ci contributed to E[cb, ci]. Now it's in E[cb, cb].
                    # Above: E[:, ci] -= ei removed ei[cb] from E[cb, ci] (correct!). E[:, cb] += ei added ei[cb] to E[cb, cb] (correct!) AND added ei[ci] to E[ci, cb] (correct, edge from j in ci to i now in cb!).
                    # WAIT: edge (j in ci -> i in ci) was in eo[ci] AND ei[ci] -> subtracted TWICE from E[ci, ci] (correct? NO, edge j->i is ONLY in in_nbr, wait out_nbr has i->j!). Yes! out_nbr has i->j (subtracted in E[ci,ci] via eo[ci], added to E[cb,ci] via eo[ci]) and in_nbr has j->i (subtracted in E[ci,ci] via ei[ci], added to E[ci,cb] via ei[ci])! EXACT!
                    nc[ci] -= 1.0; nc[cb] += 1.0
                    comm[i] = cb
                    if nc[ci] <= 0.0:
                        comm, B, nc, Emat, Wmat = pack(comm)
                        Cmat = calc_cost_mat(nc, Emat, Wmat)
                    else:
                        # refresh rows/cols ci, cb
                        for g in (ci, cb):
                            nr = nc[g] * nc
                            Cmat[g] = _blk_cost_vec(nr, Emat[g], Wmat[g], mode)
                            Cmat[:, g] = _blk_cost_vec(nr, Emat[:, g], Wmat[:, g], mode)
                moved += 1
        if moved == 0:
            break
    lab = D._relabel(comm)
    return lab, D.eval_sbm_mdl(lab, s, t, wt, N, mode=mode)

def fast_agglom_sbm_dense(N, src, dst, w, mode="weighted", init_labels=None):
    """Exact agglomerative merge down from init_labels (or B<=N) to B=1 returning global min MDL."""
    m = w > 0
    s, t, wt = src[m].astype(np.int32), dst[m].astype(np.int32), w[m].astype(np.float64)
    E_tot = float(len(wt)); W_tot = float(wt.sum())
    cl = D._relabel(np.arange(N) if init_labels is None else init_labels.copy()).astype(np.int32)
    # Build initial groups
    B0 = int(cl.max()) + 1
    nc = np.bincount(cl, minlength=B0).astype(np.float64)
    Emat = np.zeros((B0, B0), dtype=np.float64)
    Wmat = np.zeros((B0, B0), dtype=np.float64)
    np.add.at(Emat, (cl[s], cl[t]), 1.0)
    np.add.at(Wmat, (cl[s], cl[t]), wt)
    # For speed: greedily merge best pair among active clusters by sampling or checking all connected pairs
    best_mdl = D.eval_sbm_mdl(cl, s, t, wt, N, mode=mode)
    best_lab = cl.copy()
    cur_cl = cl.copy()
    B = B0
    Cmat = _blk_cost_vec(np.outer(nc, nc), Emat, Wmat, mode)
    sgnc = float(np.sum(gammaln(nc + 1.0))) / LN2
    sblk = float(Cmat.sum())
    while B > 1:
        # Check connected pairs (or all if B <= 50)
        adj = (Emat + Emat.T) > 0
        np.fill_diagonal(adj, False)
        us, vs = np.nonzero(np.triu(adj, 1))
        if len(us) == 0:
            break
        # Vectorize? Loop over top pairs if huge, else all
        if len(us) > 800:
            # pick top 800 pairs by symmetric flow weight
            fw = Wmat[us, vs] + Wmat[vs, us]
            idx = np.argpartition(-fw, 800)[:800]
            us, vs = us[idx], vs[idx]
        row_s = Cmat.sum(axis=1); col_s = Cmat.sum(axis=0)
        best_d = 1e30; ba, bb = -1, -1
        for a, b in zip(us, vs):
            na, nb = nc[a], nc[b]; nab = na + nb
            old_b = (row_s[a] + col_s[a] - Cmat[a, a]) + (row_s[b] + col_s[b] - Cmat[b, b]) - Cmat[a, b] - Cmat[b, a]
            nr = nab * nc
            rc = _blk_cost_vec(nr, Emat[a] + Emat[b], Wmat[a] + Wmat[b], mode)
            cc = _blk_cost_vec(nr, Emat[:, a] + Emat[:, b], Wmat[:, a] + Wmat[:, b], mode)
            es = Emat[a, a] + Emat[a, b] + Emat[b, a] + Emat[b, b]
            ws = Wmat[a, a] + Wmat[a, b] + Wmat[b, a] + Wmat[b, b]
            new_b = (rc.sum() - rc[a] - rc[b]) + (cc.sum() - cc[a] - cc[b]) + float(_blk_cost_vec(np.array([nab*nab]), np.array([es]), np.array([ws]), mode)[0])
            dg = (gammaln(nab + 1.0) - gammaln(na + 1.0) - gammaln(nb + 1.0)) / LN2
            dm = (new_b - old_b) - dg
            if dm < best_d:
                best_d = dm; ba, bb = int(a), int(b)
        # Execute merge bb into ba
        nc[ba] += nc[bb]
        Emat[ba] += Emat[bb]; Emat[:, ba] += Emat[:, bb]
        Wmat[ba] += Wmat[bb]; Wmat[:, ba] += Wmat[:, bb]
        # Delete bb
        keep = np.ones(B, dtype=bool); keep[bb] = False
        nc = nc[keep]
        Emat = Emat[np.ix_(keep, keep)]; Wmat = Wmat[np.ix_(keep, keep)]
        cur_cl[cur_cl == bb] = ba
        cur_cl[cur_cl > bb] -= 1
        B -= 1
        Cmat = _blk_cost_vec(np.outer(nc, nc), Emat, Wmat, mode)
        prior = D._log2_binom(N - 1.0, B - 1.0) + (gammaln(N + 1.0) - float(np.sum(gammaln(nc + 1.0)))) / LN2
        if mode == "multigraph":
            mdl = prior + D._log2_multiset(float(B)*float(B), W_tot) + float(Cmat.sum())
        else:
            mdl = prior + D._log2_multiset(float(B)*float(B), E_tot) + D._log2_multiset(float(B)*float(B), W_tot) + float(Cmat.sum())
        if mdl < best_mdl:
            best_mdl = mdl; best_lab = cur_cl.copy()
    return D._relabel(best_lab), best_mdl
