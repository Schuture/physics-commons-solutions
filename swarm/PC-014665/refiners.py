"""Exact node-move refinement for SBM MDL and Asymptotical Surprise (prevents singleton/greedy traps)."""
import math, heapq
import numpy as np
from scipy.special import gammaln
import delineate as D

LN2 = D.LN2

def refine_surprise(N, src, dst, w, init_labels, off_diag=False, null="er", max_passes=30, seed=0):
    rng = np.random.default_rng(seed)
    if off_diag:
        m = src != dst
        s0, t0, w0 = src[m], dst[m], w[m].astype(np.float64)
        denom = float(N) * float(N - 1)
    else:
        s0, t0, w0 = src, dst, w.astype(np.float64)
        denom = float(N) * float(N)
    M = float(w0.sum())
    if M <= 0:
        return init_labels.copy()
    o0 = np.bincount(s0, weights=w0, minlength=N)
    d0 = np.bincount(t0, weights=w0, minlength=N)
    out_nbr, in_nbr, _, self_w, _, _ = D.build_adj_lists(N, s0, t0, w0)
    comm = D._relabel(init_labels.copy())
    B = int(comm.max()) + 1
    sz = np.bincount(comm, minlength=B).astype(np.float64)
    oc = np.bincount(comm, weights=o0, minlength=B)
    dc = np.bincount(comm, weights=d0, minlength=B)
    w_int = float(w0[comm[s0] == comm[t0]].sum())
    m_int = float(np.sum(sz * (sz - 1.0) if off_diag else sz * sz)) if null == "er" else float(np.sum(oc * dc))

    def _kl(wi, mi):
        q = wi / M
        qe = mi / denom if null == "er" else mi / (M * M)
        qe = min(max(qe, 1e-15), 1.0 - 1e-15)
        t1 = 0.0 if q <= 0 else q * math.log(q / qe)
        t2 = 0.0 if q >= 1 else (1.0 - q) * math.log((1.0 - q) / (1.0 - qe))
        return t1 + t2

    # Also allow moving node to a NEW singleton cluster (id = B, dynamically appended)
    next_c = B
    sz_d = {c: float(sz[c]) for c in range(B)}
    oc_d = {c: float(oc[c]) for c in range(B)}
    dc_d = {c: float(dc[c]) for c in range(B)}
    for _p in range(max_passes):
        moved = 0
        for i in rng.permutation(N):
            ci = int(comm[i])
            oi, di = o0[i], d0[i]
            cw = {}
            for j, wt in out_nbr[i].items():
                c = int(comm[j]); cw[c] = cw.get(c, 0.0) + wt
            for j, wt in in_nbr[i].items():
                c = int(comm[j]); cw[c] = cw.get(c, 0.0) + wt
            w_base = w_int - cw.get(ci, 0.0)
            if null == "er":
                m_base = m_int + ((sz_d[ci] - 1.0)**2 - sz_d[ci]**2 + (1.0 if off_diag else 0.0))
            else:
                m_base = m_int + ((oc_d[ci] - oi)*(dc_d[ci] - di) - oc_d[ci]*dc_d[ci])
            best_c = ci
            best_kl = _kl(w_int, m_int)
            # Check neighbors + new singleton (-1)
            cands = list(cw.keys())
            if sz_d[ci] > 1.0:
                cands.append(-1)
            for c in cands:
                if c == ci:
                    continue
                if c == -1:
                    wn = w_base
                    mn = m_base + (0.0 if off_diag else 1.0)
                else:
                    wn = w_base + cw[c]
                    if null == "er":
                        mn = m_base + ((sz_d[c] + 1.0)**2 - sz_d[c]**2 - (1.0 if off_diag else 0.0))
                    else:
                        mn = m_base + ((oc_d[c] + oi)*(dc_d[c] + di) - oc_d[c]*dc_d[c])
                kv = _kl(wn, mn)
                if kv > best_kl + 1e-13:
                    best_kl = kv
                    best_c = c
            if best_c != ci:
                sz_d[ci] -= 1.0; oc_d[ci] -= oi; dc_d[ci] -= di
                if sz_d[ci] <= 0.0:
                    del sz_d[ci]; del oc_d[ci]; del dc_d[ci]
                if best_c == -1:
                    best_c = next_c; next_c += 1
                    sz_d[best_c] = 1.0; oc_d[best_c] = oi; dc_d[best_c] = di
                    w_int = w_base
                    m_int = m_base + (0.0 if off_diag else 1.0)
                else:
                    w_int = w_base + cw[best_c]
                    if null == "er":
                        m_int = m_base + ((sz_d[best_c] + 1.0)**2 - sz_d[best_c]**2 - (1.0 if off_diag else 0.0))
                    else:
                        m_int = m_base + ((oc_d[best_c] + oi)*(dc_d[best_c] + di) - oc_d[best_c]*dc_d[c])
                    sz_d[best_c] += 1.0; oc_d[best_c] += oi; dc_d[best_c] += di
                comm[i] = best_c
                moved += 1
        if moved == 0:
            break
    return D._relabel(comm)

def refine_sbm_mdl(N, src, dst, w, init_labels, mode="weighted", max_passes=15, seed=0):
    """Exact single-node move refinement for Morel-Balbi & Kirkley (2024) SBM MDL (supports split/merge via empty group)."""
    rng = np.random.default_rng(seed)
    m = w > 0
    s, t, wt = src[m].astype(np.int32), dst[m].astype(np.int32), w[m].astype(np.float64)
    E_tot = float(len(wt))
    W_tot = float(wt.sum())
    out_nbr, in_nbr, _, self_w, _, _ = D.build_adj_lists(N, s, t, wt)

    comm = D._relabel(init_labels.copy())
    B = int(comm.max()) + 1
    nc = {c: 0.0 for c in range(B)}
    for c in comm:
        nc[int(c)] += 1.0
    b_out = {c: {} for c in range(B)}
    b_in = {c: {} for c in range(B)}
    for u, v, val in zip(s, t, wt):
        ru, rv = int(comm[u]), int(comm[v])
        eo, wo = b_out[ru].get(rv, (0.0, 0.0))
        b_out[ru][rv] = (eo + 1.0, wo + val)
        b_in[rv][ru] = (eo + 1.0, wo + val)

    def blk_cost(nr, ns, ev, wv):
        if ev <= 0.0:
            return 0.0
        if mode == "multigraph":
            return D._log2_multiset(nr * ns, wv)
        else:
            c = D._log2_binom(nr * ns, ev)
            if wv > ev and ev >= 1.0:
                c += D._log2_binom(wv - 1.0, ev - 1.0)
            return c

    def B_cost(B_):
        prior_B = D._log2_binom(N - 1.0, B_ - 1.0)
        if mode == "multigraph":
            return prior_B + D._log2_multiset(float(B_) * float(B_), W_tot)
        else:
            return prior_B + D._log2_multiset(float(B_) * float(B_), E_tot) + D._log2_multiset(float(B_) * float(B_), W_tot)

    sum_blk = sum(blk_cost(nc[r], nc[c], ev, wv) for r in b_out for c, (ev, wv) in b_out[r].items())
    sum_gnc = sum(gammaln(v + 1.0) for v in nc.values()) / LN2
    cur_B = len(nc)
    next_c = B

    def _move_cost(i, ci, cb, o_agg, i_agg, sw_i, se_i):
        # Compute exact delta in total MDL if moving node i from ci to cb (cb may be new empty id)
        nci = nc[ci]
        ncb = nc.get(cb, 0.0)
        # B change
        dB = (0 if nci > 1.0 else -1) + (1 if ncb == 0.0 else 0)
        dBc = B_cost(cur_B + dB) - B_cost(cur_B)
        # gnc change
        dgnc = (gammaln(nci) - gammaln(nci + 1.0) + gammaln(ncb + 2.0) - gammaln(ncb + 1.0)) / LN2
        # Block cost change: all pairs (r, s) with r or s in {ci, cb}
        # touched target groups from ci, cb
        old_c = 0.0; new_c = 0.0
        nci_n = nci - 1.0; ncb_n = ncb + 1.0
        groups_out = (set(b_out[ci].keys()) | (set(b_out[cb].keys()) if ncb > 0 else set()) | set(o_agg.keys())) - {ci, cb}
        groups_in = (set(b_in[ci].keys()) | (set(b_in[cb].keys()) if ncb > 0 else set()) | set(i_agg.keys())) - {ci, cb}
        # 4 internal entries
        for r, s_ in [(ci, ci), (ci, cb), (cb, ci), (cb, cb)]:
            ev, wv = b_out[r].get(s_, (0.0, 0.0)) if r in b_out else (0.0, 0.0)
            old_c += blk_cost(nc.get(r, 0.0), nc.get(s_, 0.0), ev, wv)
        # new internal entries
        ei_ci, wi_ci = o_agg.get(ci, (0.0, 0.0))
        ei_cb, wi_cb = o_agg.get(cb, (0.0, 0.0))
        fi_ci, vi_ci = i_agg.get(ci, (0.0, 0.0))
        fi_cb, vi_cb = i_agg.get(cb, (0.0, 0.0))
        e_cc, w_cc = b_out[ci].get(ci, (0.0, 0.0))
        e_cb, w_cb = b_out[ci].get(cb, (0.0, 0.0))
        e_bc, w_bc = (b_out[cb].get(ci, (0.0, 0.0)) if ncb > 0 else (0.0, 0.0))
        e_bb, w_bb = (b_out[cb].get(cb, (0.0, 0.0)) if ncb > 0 else (0.0, 0.0))
        ne_cc = e_cc - ei_ci - fi_ci - se_i; nw_cc = w_cc - wi_ci - vi_ci - sw_i
        ne_cb = e_cb - fi_cb + ei_ci;        nw_cb = w_cb - vi_cb + wi_ci
        ne_bc = e_bc - ei_cb + fi_ci;        nw_bc = w_bc - wi_cb + vi_ci
        ne_bb = e_bb + ei_cb + fi_cb + se_i; nw_bb = w_bb + wi_cb + vi_cb + sw_i
        if nci_n > 0:
            new_c += blk_cost(nci_n, nci_n, ne_cc, nw_cc)
            new_c += blk_cost(nci_n, ncb_n, ne_cb, nw_cb)
            new_c += blk_cost(ncb_n, nci_n, ne_bc, nw_bc)
        new_c += blk_cost(ncb_n, ncb_n, ne_bb, nw_bb)
        # Outgoing to k not in {ci, cb}
        for k in groups_out:
            nk = nc[k]
            e1, w1 = b_out[ci].get(k, (0.0, 0.0))
            e2, w2 = (b_out[cb].get(k, (0.0, 0.0)) if ncb > 0 else (0.0, 0.0))
            de, dw = o_agg.get(k, (0.0, 0.0))
            old_c += blk_cost(nci, nk, e1, w1) + blk_cost(ncb, nk, e2, w2)
            new_c += blk_cost(nci_n, nk, e1 - de, w1 - dw) + blk_cost(ncb_n, nk, e2 + de, w2 + dw)
        # Incoming from k not in {ci, cb}
        for k in groups_in:
            nk = nc[k]
            e1, w1 = b_in[ci].get(k, (0.0, 0.0))
            e2, w2 = (b_in[cb].get(k, (0.0, 0.0)) if ncb > 0 else (0.0, 0.0))
            de, dw = i_agg.get(k, (0.0, 0.0))
            old_c += blk_cost(nk, nci, e1, w1) + blk_cost(nk, ncb, e2, w2)
            new_c += blk_cost(nk, nci_n, e1 - de, w1 - dw) + blk_cost(nk, ncb_n, e2 + de, w2 + dw)
        return dBc - dgnc + (new_c - old_c)

    def _apply_move(i, ci, cb, o_agg, i_agg, sw_i, se_i):
        nonlocal cur_B
        if cb not in nc:
            nc[cb] = 0.0; b_out[cb] = {}; b_in[cb] = {}; cur_B += 1
        # Update edges incident to i
        for j, val in out_nbr[i].items():
            cj = int(comm[j])
            # remove (ci, cj)
            e, wv = b_out[ci][cj]
            if e <= 1.0:
                del b_out[ci][cj]; del b_in[cj][ci]
            else:
                b_out[ci][cj] = (e - 1.0, wv - val); b_in[cj][ci] = (e - 1.0, wv - val)
            # add (cb, cj)
            e, wv = b_out[cb].get(cj, (0.0, 0.0))
            b_out[cb][cj] = (e + 1.0, wv + val); b_in[cj][cb] = (e + 1.0, wv + val)
        for j, val in in_nbr[i].items():
            cj = int(comm[j])
            e, wv = b_out[cj][ci]
            if e <= 1.0:
                del b_out[cj][ci]; del b_in[ci][cj]
            else:
                b_out[cj][ci] = (e - 1.0, wv - val); b_in[ci][cj] = (e - 1.0, wv - val)
            e, wv = b_out[cj].get(cb, (0.0, 0.0))
            b_out[cj][cb] = (e + 1.0, wv + val); b_in[cb][cj] = (e + 1.0, wv + val)
        if se_i > 0:
            e, wv = b_out[ci][ci]
            if e <= 1.0:
                del b_out[ci][ci]; del b_in[ci][ci]
            else:
                b_out[ci][ci] = (e - 1.0, wv - sw_i); b_in[ci][ci] = (e - 1.0, wv - sw_i)
            e, wv = b_out[cb].get(cb, (0.0, 0.0))
            b_out[cb][cb] = (e + 1.0, wv + sw_i); b_in[cb][cb] = (e + 1.0, wv + sw_i)
        nc[ci] -= 1.0; nc[cb] += 1.0
        if nc[ci] <= 0.0:
            del nc[ci]; del b_out[ci]; del b_in[ci]; cur_B -= 1
        comm[i] = cb

    for _p in range(max_passes):
        moved = 0
        for i in rng.permutation(N):
            ci = int(comm[i])
            sw_i = float(self_w[i]); se_i = 1.0 if sw_i > 0 else 0.0
            o_agg = {}; i_agg = {}
            for j, val in out_nbr[i].items():
                cj = int(comm[j]); eo, wo = o_agg.get(cj, (0.0, 0.0)); o_agg[cj] = (eo + 1.0, wo + val)
            for j, val in in_nbr[i].items():
                cj = int(comm[j]); eo, wo = i_agg.get(cj, (0.0, 0.0)); i_agg[cj] = (eo + 1.0, wo + val)
            cands = (set(o_agg.keys()) | set(i_agg.keys())) - {ci}
            # Try neighboring communities (and a new empty group if ci has >1 node)
            if nc[ci] > 1.0:
                cands.add(next_c)
            best_c = ci; best_d = 0.0
            for cb in cands:
                dm = _move_cost(i, ci, cb, o_agg, i_agg, sw_i, se_i)
                if dm < best_d - 1e-9:
                    best_d = dm; best_c = cb
            if best_c != ci:
                _apply_move(i, ci, best_c, o_agg, i_agg, sw_i, se_i)
                if best_c == next_c:
                    next_c += 1
                moved += 1
        if moved == 0:
            break
    lab = D._relabel(comm)
    return lab, D.eval_sbm_mdl(lab, s, t, wt, N, mode=mode)
