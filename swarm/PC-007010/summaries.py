"""Summary-statistic extractors and unbiased/controlled-error Fisher matrix estimation.

Supports on both 1D and 3D periodic grids (using the exact same k <= k_max modes as FLI):
  1. Direct binned n-point correlators via FFT real-space contraction (Scoccimarro 1998):
     - P       : power spectrum (n=2)
     - P+B     : power spectrum + bispectrum (n=2,3)
     - P+B+T   : + binned trispectrum (n=2,3,4; connected part isolated via Wick subtraction)
     - P+B+T+5 : + binned 5-point correlator (n=2..5)
     - P+B+T+5+6: + binned 6-point correlator (n=2..6)
     - T_exch  : optional exchange-channel trispectrum split by intermediate q-bin |k1+k2|
  2. Composite-operator correlators (OCs), matching arXiv:2606.18227:
     - OC_2nd_LO   : {<dg, dg>, <dg, dg^2>}                          (~ P+B)
     - OC_2nd_full : + {<dg^2, dg^2>}                                (+ part of T)
     - OC_3rd_LO   : + {<dg, dg^3>}                                  (~ P+B+T)
     - OC_3rd_full : + {<dg^2, dg^3>, <dg^3, dg^3>}                  (+ part of 5pt, 6pt)
     - OC_4th_full : all auto/cross of {dg, dg^2, dg^3, dg^4}        (+ part of 7pt, 8pt)
     with exact Hermite/Wick-ordering of local powers using the observed cell variance sigma_g^2.
  3. Split-sample / Hartlap-corrected Fisher matrix using:
     - exact pathwise derivatives for (b1, b2, sigma_eps), and
     - exact score-function derivative Cov(S, g_fNL) for f_NL (cross-checked by FD where possible).
"""
import math
import numpy as np
from cosmology import _fft_n, _ifft_n, png_score_fft, phi_from_delta, delta_quad_png


def build_k_bins(model, n_bins=None):
    """Partition active nonzero modes into spherical k-shells/bins."""
    k_flat = model["k_mag"].ravel()
    active = model["active"]
    k_act = k_flat[active]
    k_unique = np.unique(np.round(k_act, 10))
    if n_bins is None or n_bins >= len(k_unique):
        # Exact distinct k-shells
        edges = None
        bin_masks = []
        k_centers = []
        for kv in k_unique:
            m = active & (np.abs(k_flat - kv) < 1e-9)
            bin_masks.append(m.reshape(model["shape"]))
            k_centers.append(float(kv))
    else:
        k_min = float(np.min(k_act))
        k_max = float(np.max(k_act))
        edges = np.linspace(k_min - 1e-12, k_max + 1e-12, n_bins + 1)
        bin_masks = []
        k_centers = []
        for b in range(n_bins):
            m = active & (k_flat >= edges[b]) & (k_flat < edges[b + 1])
            if np.any(m):
                bin_masks.append(m.reshape(model["shape"]))
                k_centers.append(float(np.mean(k_flat[m])))
    masks_arr = np.stack(bin_masks, axis=0)  # (nb, *shape)
    counts = np.sum(masks_arr.reshape(len(bin_masks), -1), axis=1).astype(np.float64)
    return {
        "n_bins": len(bin_masks),
        "masks": masks_arr,
        "counts": counts,
        "k_centers": np.array(k_centers),
    }


def _enumerate_closed_tuples(model, bins, order):
    """Enumerate sorted k-bin tuples (i1 <= ... <= i_order) that admit at least one closed k-polygon."""
    N = model["N"]
    # Indicator convolution: I_b(x) = IFFT[mask_b](x); exact count = N^{order/2 - 1} sum_x prod I_{b_r}(x)
    # Using unitary FFT: I_b(x) = (1/sqrt(N)) sum_{k in b} e^{i k x}, so sum_x prod I_{b_r}(x) = N^{1 - order/2} * count_closed
    nb = bins["n_bins"]
    nb_masks = bins["masks"].astype(np.float64)
    # Use unnormalized ifft * N = sum_{k in b} e^{i k x}
    if model["dim"] == 1:
        Ib = np.fft.ifft(nb_masks, axis=-1).real * N
    else:
        Ib = np.fft.ifftn(nb_masks, axes=(-3, -2, -1)).real * N
    Ib = Ib.reshape(nb, N)
    # Scale check: mean(Ib_a * Ib_b) = count_closed(a,b)/N; sum_x prod Ib_r = N * count_closed
    from itertools import combinations_with_replacement
    tuples = []
    counts = []
    for tup in combinations_with_replacement(range(nb), order):
        prod = np.ones(N, dtype=np.float64)
        for idx in tup:
            prod = prod * Ib[idx]
        c = float(np.sum(prod)) / N
        if c > 0.5:  # exact integer count >= 1
            tuples.append(tup)
            counts.append(round(c))
    return tuples, np.array(counts, dtype=np.float64)


def build_summary_spec(model, n_bins=None, max_npt=4, include_oc=True, include_t_exch=False,
                       max_npt_tuples=400):
    """Precompute index tuples, mode counts, and fast BLAS projection/contraction plans
    for P, B, T, (5pt, 6pt), T_exch, and OCs."""
    bins = build_k_bins(model, n_bins=n_bins)
    spec = {"bins": bins, "n_bins": bins["n_bins"], "tuples": {}, "counts": {}, "plans": {}}
    nb = bins["n_bins"]
    N = model["N"]
    masks = bins["masks"]
    # Precompute exact unitary DFT real/imag & real shell projection matrices for small grids (N <= 256)
    if N <= 256:
        I_N = np.eye(N, dtype=np.float64)
        Fk = _fft_n(I_N, model)  # (N, *shape)
        Fk_flat = Fk.reshape(N, N)
        spec["F_re"] = np.ascontiguousarray(Fk_flat.real)
        spec["F_im"] = np.ascontiguousarray(Fk_flat.imag)
        M_list = [_ifft_n(Fk * masks[b], model) for b in range(nb)]  # each (N, N)
        spec["M_shells"] = np.ascontiguousarray(np.stack(M_list, axis=1).reshape(N, nb * N))
    else:
        spec["F_re"] = None
        spec["F_im"] = None
        spec["M_shells"] = None

    # Always build order 3 (B) and higher orders up to max_npt
    for ord_n in range(3, max_npt + 1):
        tups, cnts = _enumerate_closed_tuples(model, bins, ord_n)
        if ord_n >= 5 and len(tups) > max_npt_tuples:
            # Skip oversized direct tuples unless n_bins is small
            continue
        spec["tuples"][ord_n] = tups
        spec["counts"][ord_n] = cnts
        if tups:
            if ord_n == 3:
                pairs = sorted({(t[0], t[1]) for t in tups})
                pmap = {p: i for i, p in enumerate(pairs)}
                spec["plans"][3] = (
                    np.array([p[0] for p in pairs], dtype=np.intp),
                    np.array([p[1] for p in pairs], dtype=np.intp),
                    np.array([pmap[(t[0], t[1])] for t in tups], dtype=np.intp),
                    np.array([t[2] for t in tups], dtype=np.intp),
                )
            elif ord_n == 4:
                pairs = sorted({(t[0], t[1]) for t in tups} | {(t[2], t[3]) for t in tups})
                pmap = {p: i for i, p in enumerate(pairs)}
                spec["plans"][4] = (
                    np.array([p[0] for p in pairs], dtype=np.intp),
                    np.array([p[1] for p in pairs], dtype=np.intp),
                    np.array([pmap[(t[0], t[1])] for t in tups], dtype=np.intp),
                    np.array([pmap[(t[2], t[3])] for t in tups], dtype=np.intp),
                )
            elif ord_n == 5:
                trips = sorted({(t[0], t[1], t[2]) for t in tups})
                pairs = sorted({(t[3], t[4]) for t in tups})
                tmap = {tr: i for i, tr in enumerate(trips)}
                pmap = {p: i for i, p in enumerate(pairs)}
                spec["plans"][5] = (
                    np.array([tr[0] for tr in trips], dtype=np.intp),
                    np.array([tr[1] for tr in trips], dtype=np.intp),
                    np.array([tr[2] for tr in trips], dtype=np.intp),
                    np.array([p[0] for p in pairs], dtype=np.intp),
                    np.array([p[1] for p in pairs], dtype=np.intp),
                    np.array([tmap[(t[0], t[1], t[2])] for t in tups], dtype=np.intp),
                    np.array([pmap[(t[3], t[4])] for t in tups], dtype=np.intp),
                )
            elif ord_n == 6:
                trips = sorted({(t[0], t[1], t[2]) for t in tups} | {(t[3], t[4], t[5]) for t in tups})
                tmap = {tr: i for i, tr in enumerate(trips)}
                spec["plans"][6] = (
                    np.array([tr[0] for tr in trips], dtype=np.intp),
                    np.array([tr[1] for tr in trips], dtype=np.intp),
                    np.array([tr[2] for tr in trips], dtype=np.intp),
                    np.array([tmap[(t[0], t[1], t[2])] for t in tups], dtype=np.intp),
                    np.array([tmap[(t[3], t[4], t[5])] for t in tups], dtype=np.intp),
                )
    spec["include_oc"] = include_oc
    # Exchange-channel trispectrum: for each pair (a<=b) and (c<=d) and intermediate q-bin e,
    # measure sum_x [F^{-1}(I_e * F(d_a d_b)) * F^{-1}(I_e * F(d_c d_d))]
    if include_t_exch:
        masks_f = masks.astype(np.float64)
        if model["dim"] == 1:
            Ib = (np.fft.ifft(masks_f, axis=-1).real * N).reshape(nb, N)
        else:
            Ib = (np.fft.ifftn(masks_f, axes=(-3, -2, -1)).real * N).reshape(nb, N)
        pairs = [(a, b) for a in range(nb) for b in range(a, nb)]
        pmap = {p: i for i, p in enumerate(pairs)}
        p_ks = [_fft_n(Ib[a] * Ib[b], model) for (a, b) in pairs]
        exch_list = []
        for i, (a, b) in enumerate(pairs):
            p_ab_k = p_ks[i]
            for j in range(i, len(pairs)):
                c, d = pairs[j]
                p_cd_k = p_ks[j]
                prod_re = (p_ab_k.conj() * p_cd_k).real
                for e in range(nb):
                    cnt = float(np.sum(masks_f[e] * prod_re))
                    if cnt > 0.5:
                        exch_list.append((a, b, c, d, e, round(cnt)))
        spec["t_exch"] = exch_list
        # Group by intermediate shell e for fast batched extraction
        by_e = {e: [] for e in range(nb)}
        for idx, (a, b, c, d, e, cnt) in enumerate(exch_list):
            by_e[e].append((idx, pmap[(a, b)], pmap[(c, d)], float(cnt)))
        spec["t_exch_plan"] = (
            np.array([p[0] for p in pairs], dtype=np.intp),
            np.array([p[1] for p in pairs], dtype=np.intp),
            {
                e: (
                    np.array([x[0] for x in rows], dtype=np.intp),
                    np.array([x[1] for x in rows], dtype=np.intp),
                    np.array([x[2] for x in rows], dtype=np.intp),
                    np.array([1.0 / x[3] for x in rows], dtype=np.float64),
                )
                for e, rows in by_e.items() if rows
            },
        )
    else:
        spec["t_exch"] = None
        spec["t_exch_plan"] = None
    return spec


def _shell_fields(y, model, bins, M_shells=None):
    """Given y of shape (R, N), return shell-filtered real fields d_b(x) of shape (R, nb, N)
    and shell power P_b of shape (R, nb)."""
    R, N = y.shape
    nb = bins["n_bins"]
    if M_shells is not None:
        d_shells = (y @ M_shells).reshape(R, nb, N)
        # Exact Parseval identity: sum_x d_b(x)^2 == sum_{k in b} |yk|^2
        P = np.sum(d_shells**2, axis=-1) / bins["counts"][None, :]
        return None, P, d_shells
    masks = bins["masks"]  # (nb, *shape)
    yk = _fft_n(y, model)  # (R, *shape)
    yk2 = (yk.real**2 + yk.imag**2).reshape(R, N)
    masks_flat = masks.reshape(nb, N)
    P = (yk2 @ masks_flat.T) / bins["counts"][None, :]
    d_shells = np.empty((R, nb, N), dtype=np.float64)
    for b in range(nb):
        d_shells[:, b, :] = _ifft_n(yk * masks[b], model)
    return yk, P, d_shells


def extract_summaries(y, model, spec, include_keys=None):
    """Extract dict of summary arrays (each shape (R, D_key)) from field batch y (R, N)."""
    R, N = y.shape
    bins = spec["bins"]
    nb = bins["n_bins"]
    want_oc = spec["include_oc"] if include_keys is None else any(k.startswith("OC_") for k in include_keys)
    M_shells = spec.get("M_shells")
    F_re = spec.get("F_re")
    F_im = spec.get("F_im")
    _, P, d_shells = _shell_fields(y, model, bins, M_shells=M_shells)
    out = {"P": P}

    chunk = 512
    ds_t = None
    for ord_n, tups in spec["tuples"].items():
        key = {3: "B", 4: "T", 5: "C5", 6: "C6"}[ord_n]
        if not tups:
            out[key] = np.empty((R, 0), dtype=np.float64)
            continue
        n_t = len(tups)
        vals = np.empty((R, n_t), dtype=np.float64)
        inv_cnts = 1.0 / spec["counts"][ord_n]
        plan = spec.get("plans", {}).get(ord_n)
        use_dense = False
        if plan is not None:
            if ord_n == 3:
                pa, pb, pidx, cidx = plan
                use_dense = (n_t >= 0.30 * len(pa) * nb)
            elif ord_n == 4:
                pa, pb, p1, p2 = plan
                use_dense = (n_t >= 0.25 * len(pa) * len(pa))
            elif ord_n == 5:
                ta, tb, tc, pa, pb, tidx, pidx = plan
                use_dense = (n_t >= 0.30 * len(ta) * len(pa))
            else:
                ta, tb, tc, t1, t2 = plan
                use_dense = (n_t >= 0.30 * len(ta) * len(ta))
        if use_dense:
            for i0 in range(0, R, chunk):
                i1 = min(R, i0 + chunk)
                ds = d_shells[i0:i1]
                if ord_n == 3:
                    P3 = ds[:, pa, :] * ds[:, pb, :]
                    M = np.matmul(P3, ds.transpose(0, 2, 1))
                    vals[i0:i1] = M[:, pidx, cidx] * inv_cnts[None, :]
                elif ord_n == 4:
                    P4 = ds[:, pa, :] * ds[:, pb, :]
                    M = np.matmul(P4, P4.transpose(0, 2, 1))
                    vals[i0:i1] = M[:, p1, p2] * inv_cnts[None, :]
                elif ord_n == 5:
                    Pt = ds[:, ta, :] * ds[:, tb, :] * ds[:, tc, :]
                    Pp = ds[:, pa, :] * ds[:, pb, :]
                    M = np.matmul(Pt, Pp.transpose(0, 2, 1))
                    vals[i0:i1] = M[:, tidx, pidx] * inv_cnts[None, :]
                elif ord_n == 6:
                    Pt = ds[:, ta, :] * ds[:, tb, :] * ds[:, tc, :]
                    M = np.matmul(Pt, Pt.transpose(0, 2, 1))
                    vals[i0:i1] = M[:, t1, t2] * inv_cnts[None, :]
        else:
            if ds_t is None:
                ds_t = np.ascontiguousarray(d_shells.transpose(1, 0, 2))  # (nb, R, N)
            if ord_n == 3:
                for idx, (a, b, c) in enumerate(tups):
                    vals[:, idx] = np.einsum("rx,rx->r", ds_t[a] * ds_t[b], ds_t[c]) * inv_cnts[idx]
            elif ord_n == 4:
                pcache = {}
                for idx, (a, b, c, d) in enumerate(tups):
                    p1 = pcache.get((a, b))
                    if p1 is None:
                        p1 = ds_t[a] * ds_t[b]
                        pcache[(a, b)] = p1
                    p2 = pcache.get((c, d))
                    if p2 is None:
                        p2 = ds_t[c] * ds_t[d]
                        pcache[(c, d)] = p2
                    vals[:, idx] = np.einsum("rx,rx->r", p1, p2) * inv_cnts[idx]
            elif ord_n == 5:
                pcache = {}
                tcache = {}
                for idx, (a, b, c, d, e) in enumerate(tups):
                    tr = tcache.get((a, b, c))
                    if tr is None:
                        tr = ds_t[a] * ds_t[b] * ds_t[c]
                        tcache[(a, b, c)] = tr
                    pr = pcache.get((d, e))
                    if pr is None:
                        pr = ds_t[d] * ds_t[e]
                        pcache[(d, e)] = pr
                    vals[:, idx] = np.einsum("rx,rx->r", tr, pr) * inv_cnts[idx]
            else:
                tcache = {}
                for idx, (a, b, c, d, e, f) in enumerate(tups):
                    t1 = tcache.get((a, b, c))
                    if t1 is None:
                        t1 = ds_t[a] * ds_t[b] * ds_t[c]
                        tcache[(a, b, c)] = t1
                    t2 = tcache.get((d, e, f))
                    if t2 is None:
                        t2 = ds_t[d] * ds_t[e] * ds_t[f]
                        tcache[(d, e, f)] = t2
                    vals[:, idx] = np.einsum("rx,rx->r", t1, t2) * inv_cnts[idx]
        out[key] = vals

    if spec["t_exch"] is not None:
        ex = spec["t_exch"]
        vals = np.empty((R, len(ex)), dtype=np.float64)
        masks_flat = bins["masks"].reshape(nb, N)
        if spec.get("t_exch_plan") is not None and F_re is not None:
            pa, pb, by_e = spec["t_exch_plan"]
            for i0 in range(0, R, chunk):
                i1 = min(R, i0 + chunk)
                ds = d_shells[i0:i1]
                Pp = ds[:, pa, :] * ds[:, pb, :]  # (ch, npairs, N)
                for e, (oidx, p1, p2, icnt) in by_e.items():
                    m = masks_flat[e]
                    Pr = np.matmul(Pp, F_re[:, m])
                    Pi = np.matmul(Pp, F_im[:, m])
                    G = np.matmul(Pr, Pr.transpose(0, 2, 1)) + np.matmul(Pi, Pi.transpose(0, 2, 1))
                    vals[i0:i1, oidx] = G[:, p1, p2] * icnt[None, :]
        else:
            pairs = [(a, b) for a in range(nb) for b in range(a, nb)]
            pair_k = {}
            for (a, b) in pairs:
                pair_k[(a, b)] = _fft_n(d_shells[:, a, :] * d_shells[:, b, :], model).reshape(R, N)
            for idx, (a, b, c, d, e, cnt) in enumerate(ex):
                m = masks_flat[e]
                pa_k = pair_k[(a, b)][:, m]
                pc_k = pair_k[(c, d)][:, m]
                vals[:, idx] = np.sum(pa_k.real * pc_k.real + pa_k.imag * pc_k.imag, axis=-1) / cnt
        out["T_exch"] = vals

    if want_oc:
        # Composite-operator correlators (OCs), matching arXiv:2606.18227:
        # Per-map mean-subtracted Hermite/Wick-ordered local powers using each map's own var(y).
        y_zm = y - np.mean(y, axis=-1, keepdims=True)
        s2 = np.mean(y_zm**2, axis=-1, keepdims=True)  # (R, 1)
        ops = (
            y_zm,
            y_zm**2 - s2,
            y_zm**3 - 3.0 * s2 * y_zm,
            y_zm**4 - 6.0 * s2 * y_zm**2 + 3.0 * s2**2,
        )
        if F_re is not None:
            ops_re = [op @ F_re for op in ops]
            ops_im = [op @ F_im for op in ops]
        else:
            ops_k = [_fft_n(op, model).reshape(R, N) for op in ops]
            ops_re = [ok.real for ok in ops_k]
            ops_im = [ok.imag for ok in ops_k]
        masks_flat = bins["masks"].reshape(nb, N).astype(np.float64)
        inv_cnts = 1.0 / bins["counts"][None, :]
        oc_pairs = {}
        for i in range(4):
            for j in range(i, 4):
                pk = ops_re[i] * ops_re[j] + ops_im[i] * ops_im[j]
                oc_pairs[(i + 1, j + 1)] = (pk @ masks_flat.T) * inv_cnts
        out["OC_11"] = oc_pairs[(1, 1)]
        out["OC_12"] = oc_pairs[(1, 2)]
        out["OC_22"] = oc_pairs[(2, 2)]
        out["OC_13"] = oc_pairs[(1, 3)]
        out["OC_23"] = oc_pairs[(2, 3)]
        out["OC_33"] = oc_pairs[(3, 3)]
        out["OC_14"] = oc_pairs[(1, 4)]
        out["OC_24"] = oc_pairs[(2, 4)]
        out["OC_34"] = oc_pairs[(3, 4)]
        out["OC_44"] = oc_pairs[(4, 4)]
    return out


def assemble_summary_vectors(d):
    """Assemble standard nested summary families from extract_summaries() dict."""
    fam = {}
    fam["P"] = d["P"]
    fam["P+B"] = np.concatenate([d["P"], d["B"]], axis=1)
    if "T" in d:
        fam["P+B+T"] = np.concatenate([d["P"], d["B"], d["T"]], axis=1)
    if "T_exch" in d:
        fam["P+B+T_exch"] = np.concatenate([d["P"], d["B"], d["T"], d["T_exch"]], axis=1)
    if "C5" in d and d["C5"].shape[1] > 0:
        fam["P+B+T+5"] = np.concatenate([d["P"], d["B"], d["T"], d["C5"]], axis=1)
    if "C6" in d and d["C6"].shape[1] > 0:
        fam["P+B+T+5+6"] = np.concatenate([d["P"], d["B"], d["T"], d["C5"], d["C6"]], axis=1)
    if "OC_11" in d:
        fam["OC_2nd_LO"] = np.concatenate([d["OC_11"], d["OC_12"]], axis=1)
        fam["OC_2nd_full"] = np.concatenate([d["OC_11"], d["OC_12"], d["OC_22"]], axis=1)
        fam["OC_3rd_LO"] = np.concatenate([d["OC_11"], d["OC_12"], d["OC_22"], d["OC_13"]], axis=1)
        fam["OC_3rd_full"] = np.concatenate(
            [d["OC_11"], d["OC_12"], d["OC_22"], d["OC_13"], d["OC_23"], d["OC_33"]], axis=1
        )
        fam["OC_4th_full"] = np.concatenate(
            [
                d["OC_11"], d["OC_12"], d["OC_22"], d["OC_13"], d["OC_23"], d["OC_33"],
                d["OC_14"], d["OC_24"], d["OC_34"], d["OC_44"],
            ],
            axis=1,
        )
    return fam


def simulate_maps(rng, n_sim, model, b1, b2, sig_e, shape="local", b_phi=0.0,
                  return_scores=True, delta_override=None, eps_override=None,
                  anti_aliased_fn=None):
    """Draw n_sim independent maps y = Proj_{k!=0}(b1*d + b2*(d^2 - var_d)) + eps
    plus exact complete-data score matrix g (n_sim, 4) for [f_NL, b1, b2, sig_e]."""
    N = model["N"]
    var_d = model["sigma_d"] ** 2
    if delta_override is None:
        z = rng.standard_normal((n_sim, model["d_dim"]))
        delta = z @ model["L_mat"].T
    else:
        delta = delta_override
    if anti_aliased_fn is None:
        d2 = delta**2 - var_d
        g = b1 * delta + b2 * d2
        g_zm = g - np.mean(g, axis=-1, keepdims=True)
        d1_zm = delta
        d2_zm = d2 - np.mean(d2, axis=-1, keepdims=True)
    else:
        d1_zm, d2_zm = anti_aliased_fn(delta)
        g_zm = b1 * d1_zm + b2 * d2_zm

    if eps_override is None:
        e_raw = rng.standard_normal((n_sim, N))
        e_zm = (e_raw - np.mean(e_raw, axis=-1, keepdims=True)) * sig_e
    else:
        e_zm = eps_override
    y = g_zm + e_zm
    if not return_scores:
        return y, delta
    inv_se = 1.0 / sig_e
    inv_se2 = inv_se**2
    inv_se3 = inv_se**3
    n_dof = model["d_dim"]  # N - 1 for k != 0
    gf = png_score_fft(delta, model, shape=shape)
    if b_phi != 0.0:
        phi = phi_from_delta(delta, model)
        gf = gf + b_phi * np.sum(e_zm * inv_se2 * phi, axis=-1)
    g1 = np.sum(e_zm * inv_se2 * d1_zm, axis=-1)
    g2 = np.sum(e_zm * inv_se2 * d2_zm, axis=-1)
    ge = np.sum(e_zm**2, axis=-1) * inv_se3 - n_dof * inv_se
    scores = np.stack([gf, g1, g2, ge], axis=1)
    return y, delta, scores


def _drop_collinear_and_solve(C, J, tol=1e-10):
    """Scale-normalized covariance inversion with rank check (handles exact redundancies cleanly)."""
    sc = np.sqrt(np.maximum(np.diag(C), 0.0))
    keep = sc > 1e-15
    if not np.all(keep):
        C = C[np.ix_(keep, keep)]
        J = J[:, keep]
        sc = sc[keep]
    Cc = C / np.outer(sc, sc)
    Jsc = J / sc[None, :]
    evals, evecs = np.linalg.eigh(Cc)
    emax = float(evals[-1])
    good = evals > tol * emax
    rank_dropped = int(np.sum(~good))
    # Pseudo-inverse on well-conditioned subspace
    ev_g = evals[good]
    Q_g = evecs[:, good]
    proj = Jsc @ Q_g  # (4, r)
    F = (proj / ev_g[None, :]) @ proj.T
    cond = float(emax / ev_g[0])
    return F, cond, rank_dropped, int(np.sum(good)), int(len(evals))


def compute_summary_fishers(
    model, spec, b1, b2, sig_e, shape="local", b_phi=0.0,
    n_cov=80000, n_deriv=80000, batch=8000, seed=12345,
    include_cov_fisher=False, anti_aliased_fn=None, fd_check=True,
):
    """Compute Hartlap-corrected, split-sample unbiased summary Fisher matrices for all families.

    Uses completely independent simulation batches for:
      - Covariance estimation (n_cov draws)
      - Derivative half A (n_deriv // 2 draws)
      - Derivative half B (n_deriv // 2 draws)
    Bilinear split Fisher F = J_A @ Cov^{-1} @ J_B^T has ZERO positive finite-sample derivative bias!
    Also returns bootstrap-free jackknife/split error estimates via J_A vs J_B difference.
    """
    rng = np.random.default_rng(seed)

    # First pass: collect covariance draws
    def gen_batches(n_tot, with_scores):
        blocks = None
        scores_all = []
        done = 0
        while done < n_tot:
            m = min(batch, n_tot - done)
            if with_scores:
                y, _, sc = simulate_maps(rng, m, model, b1, b2, sig_e, shape=shape, b_phi=b_phi,
                                         return_scores=True, anti_aliased_fn=anti_aliased_fn)
                scores_all.append(sc)
            else:
                y, _ = simulate_maps(rng, m, model, b1, b2, sig_e, shape=shape, b_phi=b_phi,
                                     return_scores=False, anti_aliased_fn=anti_aliased_fn)
            fams = assemble_summary_vectors(extract_summaries(y, model, spec))
            if blocks is None:
                blocks = {k: [] for k in fams}
            for k, v in fams.items():
                blocks[k].append(v)
            done += m
        out = {k: np.concatenate(vs, axis=0) for k, vs in blocks.items()}
        if with_scores:
            return out, np.concatenate(scores_all, axis=0)
        return out

    cov_data = gen_batches(n_cov, with_scores=False)
    n_half = n_deriv // 2
    dA, sA = gen_batches(n_half, with_scores=True)
    dB, sB = gen_batches(n_half, with_scores=True)
    # Also compute exact complete-data Fisher from sA and sB (for sanity check!)
    F_comp_mc = 0.5 * ((sA.T @ sA) / n_half + (sB.T @ sB) / n_half)

    # Optional CRN finite-difference cross-check for (b1, b2, sig_e) derivatives
    fd_rel_err = {}
    if fd_check:
        n_fd = min(10000, n_half)
        rng_fd = np.random.default_rng(seed + 999)
        z = rng_fd.standard_normal((n_fd, model["d_dim"]))
        delta = z @ model["L_mat"].T
        e0 = rng_fd.standard_normal((n_fd, model["N"]))
        e0 = e0 - np.mean(e0, axis=-1, keepdims=True)
        h = 1e-5
        J_fd = {}
        for p_idx, (db1, db2, dse) in enumerate([(h, 0, 0), (0, h, 0), (0, 0, h)]):
            yp, _ = simulate_maps(rng_fd, n_fd, model, b1 + db1, b2 + db2, sig_e + dse,
                                  return_scores=False, delta_override=delta, eps_override=(sig_e + dse) * e0,
                                  anti_aliased_fn=anti_aliased_fn)
            ym, _ = simulate_maps(rng_fd, n_fd, model, b1 - db1, b2 - db2, sig_e - dse,
                                  return_scores=False, delta_override=delta, eps_override=(sig_e - dse) * e0,
                                  anti_aliased_fn=anti_aliased_fn)
            fp = assemble_summary_vectors(extract_summaries(yp, model, spec))
            fm = assemble_summary_vectors(extract_summaries(ym, model, spec))
            for k in fp:
                J_fd.setdefault(k, np.zeros((3, fp[k].shape[1])))
                J_fd[k][p_idx] = np.mean((fp[k] - fm[k]) / (2.0 * h), axis=0)
        # Note: CRN pathwise derivatives J_fd for (b1, b2, sig_e) have TINY variance — compare vs score-function!

    results = {}
    for k in cov_data:
        X = cov_data[k]
        D = X.shape[1]
        if D == 0:
            continue
        Xc = X - np.mean(X, axis=0, keepdims=True)
        C = (Xc.T @ Xc) / (n_cov - 1)
        # Hartlap factor (for unbiased inverse covariance)
        hartlap = (n_cov - D - 2.0) / (n_cov - 1.0) if n_cov > D + 2 else 1.0

        # Score-function derivative J = Cov(g, S) on halves A and B
        def est_J(S_arr, g_arr):
            Sc = S_arr - np.mean(S_arr, axis=0, keepdims=True)
            gc = g_arr - np.mean(g_arr, axis=0, keepdims=True)
            return (gc.T @ Sc) / (len(S_arr) - 1)

        JA = est_J(dA[k], sA)
        JB = est_J(dB[k], sB)
        # For (b1, b2, sig_e) we can use low-variance CRN pathwise J_fd if available (also record score-func rel diff!)
        if fd_check:
            J_full = 0.5 * (JA + JB)
            diff_123 = np.linalg.norm(J_full[1:] - J_fd[k]) / max(np.linalg.norm(J_fd[k]), 1e-30)
            fd_rel_err[k] = float(diff_123)
            # Keep pure score-function for f_NL, CRN pathwise for (b1,b2,sig_e) on JA/JB comparison too
            JA_hyb = JA.copy(); JB_hyb = JB.copy()
            JA_hyb[1:] = J_fd[k]; JB_hyb[1:] = J_fd[k]
        else:
            JA_hyb, JB_hyb = JA, JB

        # Scale-normalized solve
        sc = np.sqrt(np.maximum(np.diag(C), 0.0))
        keep = sc > 1e-15
        C_k = C[np.ix_(keep, keep)]
        sc_k = sc[keep]
        Cc = C_k / np.outer(sc_k, sc_k)
        evals, evecs = np.linalg.eigh(Cc)
        good = evals > 1e-10 * float(evals[-1])
        ev_g = evals[good]
        Q_g = evecs[:, good]

        def bilinear(J1, J2):
            j1 = (J1[:, keep] / sc_k[None, :]) @ Q_g
            j2 = (J2[:, keep] / sc_k[None, :]) @ Q_g
            F_raw = (j1 / ev_g[None, :]) @ j2.T
            return hartlap * 0.5 * (F_raw + F_raw.T)

        F_split = bilinear(JA_hyb, JB_hyb)
        F_plug = bilinear(0.5 * (JA_hyb + JB_hyb), 0.5 * (JA_hyb + JB_hyb))
        F_score_only = bilinear(JA, JB)
        # Also plug-in error estimate from half-difference
        F_A = bilinear(JA_hyb, JA_hyb)
        F_B = bilinear(JB_hyb, JB_hyb)
        # For f_NL variance uncertainty check: compare F_split vs F_plug (bias = F_plug - F_split)!
        results[k] = {
            "D": int(D),
            "rank": int(np.sum(good)),
            "cond": float(evals[-1] / ev_g[0]),
            "hartlap": float(hartlap),
            "F": F_split,
            "F_plug": F_plug,
            "F_score_split": F_score_only,
            "F_A": F_A,
            "F_B": F_B,
            "score_vs_crn_rel": fd_rel_err.get(k, None),
        }
    return results, F_comp_mc


def _sig_f_from_F(F):
    try:
        Fs = 0.5 * (F + F.T)
        if np.linalg.eigvalsh(Fs)[0] <= 0.0:
            return float("inf")
        inv = np.linalg.inv(Fs)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0.0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


def _sig_f_fix_sige_from_F(F):
    try:
        F3 = 0.5 * (F[:3, :3] + F[:3, :3].T)
        if np.linalg.eigvalsh(F3)[0] <= 0.0:
            return float("inf")
        inv = np.linalg.inv(F3)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0.0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


def _pool_cov_chan(means, m2s, counts):
    """Exact Chan parallel covariance pooling across a list of blocks (zero cancellation)."""
    n_tot = int(sum(counts))
    mu = sum(c * m for c, m in zip(counts, means)) / float(n_tot)
    M2 = sum(m2s)
    for c, m in zip(counts, means):
        dm = m - mu
        M2 = M2 + c * np.outer(dm, dm)
    return M2 / float(n_tot - 1), n_tot


def _fisher_ustat(C, H_list, n_cov):
    """Unbiased U-statistic split-sample Fisher matrix from covariance C and list of
    independent derivative estimates H_1, ..., H_L (each shape (4, D)):
      F = hartlap * (1 / (L*(L-1))) * sum_{u != v} H_u C^{-1} H_v^T.
    """
    D = C.shape[0]
    hartlap = (n_cov - D - 2.0) / (n_cov - 1.0) if n_cov > D + 2 else 1.0
    sc = np.sqrt(np.maximum(np.diag(C), 0.0))
    keep = sc > 1e-15
    Ck = C[np.ix_(keep, keep)]
    sck = sc[keep]
    Cc = Ck / np.outer(sck, sck)
    evals, evecs = np.linalg.eigh(Cc)
    good = evals > 1e-10 * float(evals[-1])
    ev_g = evals[good]
    Q_g = evecs[:, good]
    inv_ev = 1.0 / ev_g

    L = len(H_list)
    proj = [((H[:, keep] / sck[None, :]) @ Q_g) for H in H_list]
    P_sum = sum(proj)
    F_tot = (P_sum * inv_ev[None, :]) @ P_sum.T
    F_diag = sum((p * inv_ev[None, :]) @ p.T for p in proj)
    F_u = hartlap * (F_tot - F_diag) / float(L * (L - 1))
    F_u = 0.5 * (F_u + F_u.T)
    F_plug = hartlap * F_tot / float(L * L)
    F_plug = 0.5 * (F_plug + F_plug.T)
    cond = float(evals[-1] / ev_g[0])
    return F_u, F_plug, int(np.sum(good)), cond, float(hartlap)


def compute_summary_fishers_blocks(
    model, spec, b1, b2, sig_e, shapes=("local", "equilateral"), b_phi_map=None,
    n_blocks=5, n_cov_per_block=40000, n_deriv_pairs_per_block=16000,
    batch=10000, seed=12345, anti_aliased_fn=None,
):
    """Multi-shape, K-block antithetic CRN split-sample summary Fisher estimator with
    direct leave-one-block-out jackknife AND repeated-seed MC uncertainties.

    For each of K independent blocks (independent seeds):
      1. Draws n_cov_per_block maps to estimate block mean & centered scatter M2.
      2. Draws TWO independent sub-halves of n_deriv_pairs_per_block/2 antithetic
         pairs (+d, +e) & (-d, -e) to compute exact CRN pathwise derivatives for ALL
         4 parameters [f_NL, b1, b2, sig_e] (sharing Cov and nuisance derivatives
         across shapes, with exact quadratic PNG perturbation delta_quad_png and
         optional b_phi*Phi term for f_NL).
    Pools all K blocks via exact Chan covariance + 2K-fold U-statistic Fisher (zero
    derivative plug-in bias), and reports:
      - sig_f_se_mc : leave-one-block-out jackknife MC SE of pooled sigma_S (capturing
                      BOTH Cov and J Monte Carlo uncertainty simultaneously),
      - sig_f_blocks: K independent single-block repeated-seed sigma_S estimates,
      - unstable    : True if rel MC SE > 10% or any jackknife replicate is non-PD.
    """
    b_phi_map = {} if b_phi_map is None else b_phi_map
    # Auto-scale f_NL FD step so rms(hf * d2_png) ~ 1e-4 * rms(delta) (optimal float64 balance)
    rng_sc = np.random.default_rng(seed + 17)
    d_probe = rng_sc.standard_normal((128, model["d_dim"])) @ model["L_mat"].T
    rms_d = max(float(np.std(d_probe)), 1e-6)
    hf_map = {}
    for sh in shapes:
        d2p = delta_quad_png(d_probe, model, shape=sh)
        rms_d2 = float(np.std(d2p))
        hf_map[sh] = min(1e4, max(1e-4, 1e-4 * rms_d / max(rms_d2, 1e-30)))
    hp = 1e-5

    # Accumulators across K blocks
    cov_means = {}
    cov_m2s = {}
    cov_counts = []
    # H_halves[sh][k] = list of 2K arrays of shape (4, D)
    H_halves = {sh: {} for sh in shapes}

    for b in range(n_blocks):
        rng_b = np.random.default_rng(seed + 10007 * b)
        # 1) Block covariance draws (exact Chan update over mini-batches)
        b_mu = None
        b_m2 = None
        b_n = 0
        done = 0
        while done < n_cov_per_block:
            m = min(batch, n_cov_per_block - done)
            y, _ = simulate_maps(rng_b, m, model, b1, b2, sig_e, return_scores=False,
                                 anti_aliased_fn=anti_aliased_fn)
            fams = assemble_summary_vectors(extract_summaries(y, model, spec))
            if b_mu is None:
                b_mu = {k: np.zeros(v.shape[1], dtype=np.float64) for k, v in fams.items()}
                b_m2 = {k: np.zeros((v.shape[1], v.shape[1]), dtype=np.float64) for k, v in fams.items()}
            for k, X in fams.items():
                if X.shape[1] == 0:
                    continue
                xm = np.mean(X, axis=0)
                xc = X - xm[None, :]
                xm2 = xc.T @ xc
                if b_n == 0:
                    b_mu[k] = xm
                    b_m2[k] = xm2
                else:
                    dm = xm - b_mu[k]
                    n_new = b_n + m
                    b_mu[k] = b_mu[k] + dm * (m / float(n_new))
                    b_m2[k] = b_m2[k] + xm2 + np.outer(dm, dm) * (b_n * m / float(n_new))
            b_n += m
            done += m
        cov_counts.append(b_n)
        for k in b_mu:
            cov_means.setdefault(k, []).append(b_mu[k])
            cov_m2s.setdefault(k, []).append(b_m2[k])

        # 2) Two independent antithetic CRN derivative halves within block b
        n_half_pairs = max(1, n_deriv_pairs_per_block // 2)
        for half_idx in range(2):
            acc_nuis = None  # shared (3, D) for [b1, b2, sig_e]
            acc_fnl = {sh: None for sh in shapes}  # (D,) per shape
            done = 0
            while done < n_half_pairs:
                m = min(max(1, batch // 2), n_half_pairs - done)
                zm = rng_b.standard_normal((m, model["d_dim"]))
                d0 = zm @ model["L_mat"].T
                e0 = rng_b.standard_normal((m, model["N"]))
                e0 -= np.mean(e0, axis=-1, keepdims=True)
                dm_ = np.concatenate([d0, -d0], axis=0)
                em = np.concatenate([e0, -e0], axis=0)

                # Shared nuisance perturbations: b1, b2, sig_e
                nuis_perts = [
                    (b1 + hp, b1 - hp, b2, b2, sig_e, sig_e),
                    (b1, b1, b2 + hp, b2 - hp, sig_e, sig_e),
                    (b1, b1, b2, b2, sig_e + hp, sig_e - hp),
                ]
                for pi, (b1p, b1m, b2p, b2m, sep, sem) in enumerate(nuis_perts):
                    yp, _ = simulate_maps(rng_b, 2 * m, model, b1p, b2p, sep, return_scores=False,
                                          delta_override=dm_, eps_override=sep * em,
                                          anti_aliased_fn=anti_aliased_fn)
                    ym, _ = simulate_maps(rng_b, 2 * m, model, b1m, b2m, sem, return_scores=False,
                                          delta_override=dm_, eps_override=sem * em,
                                          anti_aliased_fn=anti_aliased_fn)
                    fp = assemble_summary_vectors(extract_summaries(yp, model, spec))
                    fm = assemble_summary_vectors(extract_summaries(ym, model, spec))
                    if acc_nuis is None:
                        acc_nuis = {k: np.zeros((3, v.shape[1]), dtype=np.float64) for k, v in fp.items()}
                    for k in fp:
                        if fp[k].shape[1] > 0:
                            acc_nuis[k][pi] += np.sum((fp[k] - fm[k]) / (2.0 * hp), axis=0)

                # Per-shape f_NL perturbation (exact quadratic PNG map + optional b_phi*Phi)
                phi_both = None
                for sh in shapes:
                    hf = hf_map[sh]
                    d2_half = delta_quad_png(d0, model, shape=sh)
                    d2m = np.concatenate([d2_half, d2_half], axis=0)  # Q(-d) == Q(d)
                    bp = float(b_phi_map.get(sh, 0.0))
                    if bp != 0.0:
                        if phi_both is None:
                            p_half = phi_from_delta(d0, model)
                            phi_both = np.concatenate([p_half, -p_half], axis=0)
                        ep = sig_e * em + (hf * bp) * phi_both
                        en = sig_e * em - (hf * bp) * phi_both
                    else:
                        ep = sig_e * em
                        en = sig_e * em
                    yp, _ = simulate_maps(rng_b, 2 * m, model, b1, b2, sig_e, return_scores=False,
                                          delta_override=dm_ + hf * d2m, eps_override=ep,
                                          anti_aliased_fn=anti_aliased_fn)
                    ym, _ = simulate_maps(rng_b, 2 * m, model, b1, b2, sig_e, return_scores=False,
                                          delta_override=dm_ - hf * d2m, eps_override=en,
                                          anti_aliased_fn=anti_aliased_fn)
                    fp = assemble_summary_vectors(extract_summaries(yp, model, spec))
                    fm = assemble_summary_vectors(extract_summaries(ym, model, spec))
                    if acc_fnl[sh] is None:
                        acc_fnl[sh] = {k: np.zeros(v.shape[1], dtype=np.float64) for k, v in fp.items()}
                    for k in fp:
                        if fp[k].shape[1] > 0:
                            acc_fnl[sh][k] += np.sum((fp[k] - fm[k]) / (2.0 * hf), axis=0)
                done += m

            denom = float(2 * n_half_pairs)
            for sh in shapes:
                for k in acc_nuis:
                    if acc_nuis[k].shape[1] == 0:
                        continue
                    H_blk = np.vstack([acc_fnl[sh][k][None, :] / denom, acc_nuis[k] / denom])
                    H_halves[sh].setdefault(k, []).append(H_blk)

    # Assemble pooled U-statistic Fisher, jackknife MC SE, and per-block seed values
    out_by_shape = {sh: {} for sh in shapes}
    for k in cov_means:
        D = len(cov_means[k][0])
        if D == 0:
            continue
        C_pool, n_tot = _pool_cov_chan(cov_means[k], cov_m2s[k], cov_counts)
        # Precompute leave-one-block-out covariances and single-block covariances
        C_loo = []
        n_loo = []
        C_blk = []
        for b in range(n_blocks):
            idx_keep = [j for j in range(n_blocks) if j != b]
            cb_loo, nb_loo = _pool_cov_chan(
                [cov_means[k][j] for j in idx_keep],
                [cov_m2s[k][j] for j in idx_keep],
                [cov_counts[j] for j in idx_keep],
            )
            C_loo.append(cb_loo)
            n_loo.append(nb_loo)
            C_blk.append(cov_m2s[k][b] / float(cov_counts[b] - 1))

        for sh in shapes:
            Hs = H_halves[sh][k]
            F_pool, F_plug, rank, cond, hartlap = _fisher_ustat(C_pool, Hs, n_tot)
            sig_pool = _sig_f_from_F(F_pool)
            sig_pool_12 = _sig_f_fix_sige_from_F(F_pool)

            # Leave-one-block-out jackknife (exact pooled estimator SE)
            sig_jack = []
            sig_jack_12 = []
            for b in range(n_blocks):
                H_loo = [Hs[u] for u in range(2 * n_blocks) if u // 2 != b]
                F_b, _, _, _, _ = _fisher_ustat(C_loo[b], H_loo, n_loo[b])
                sig_jack.append(_sig_f_from_F(F_b))
                sig_jack_12.append(_sig_f_fix_sige_from_F(F_b))

            finite_jack = [v for v in sig_jack if math.isfinite(v)]
            if len(finite_jack) == n_blocks:
                jm = float(np.mean(finite_jack))
                se_mc = float(math.sqrt(((n_blocks - 1.0) / n_blocks) * sum((v - jm) ** 2 for v in finite_jack)))
            else:
                se_mc = float("nan")

            # Per-block independent repeated-seed sigma_S values
            sig_blocks = []
            for b in range(n_blocks):
                F_sb, _, _, _, _ = _fisher_ustat(C_blk[b], [Hs[2 * b], Hs[2 * b + 1]], cov_counts[b])
                sig_blocks.append(_sig_f_from_F(F_sb))
            finite_blk = [v for v in sig_blocks if math.isfinite(v)]
            blk_sd = float(np.std(finite_blk, ddof=1)) if len(finite_blk) >= 2 else float("nan")

            rel_se = (se_mc / sig_pool) if (math.isfinite(se_mc) and math.isfinite(sig_pool) and sig_pool > 0) else float("nan")
            unstable = (
                (not math.isfinite(sig_pool))
                or (len(finite_jack) < n_blocks)
                or (not math.isfinite(rel_se))
                or (rel_se > 0.10)
                or (cond > 1e6)
            )

            out_by_shape[sh][k] = {
                "D": int(D),
                "rank": int(rank),
                "cond": float(cond),
                "hartlap": float(hartlap),
                "n_blocks": int(n_blocks),
                "n_cov_total": int(n_tot),
                "n_deriv_total": int(2 * n_blocks * n_deriv_pairs_per_block),
                "F": F_pool,
                "F_plug": F_plug,
                "sig_f": float(sig_pool),
                "sig_f_fix_sige": float(sig_pool_12),
                "sig_f_se_mc": float(se_mc),
                "sig_f_rel_se_mc": float(rel_se),
                "sig_f_jack": [float(v) for v in sig_jack],
                "sig_f_blocks": [float(v) for v in sig_blocks],
                "sig_f_blocks_sd": float(blk_sd),
                "unstable": bool(unstable),
            }
    return out_by_shape
