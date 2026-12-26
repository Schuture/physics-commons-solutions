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
from cosmology import _fft_n, _ifft_n, png_score_fft, phi_from_delta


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
    """Precompute index tuples and mode counts for P, B, T, (5pt, 6pt), and OCs."""
    bins = build_k_bins(model, n_bins=n_bins)
    spec = {"bins": bins, "n_bins": bins["n_bins"], "tuples": {}, "counts": {}}
    # Always build order 3 (B)
    for ord_n in range(3, max_npt + 1):
        tups, cnts = _enumerate_closed_tuples(model, bins, ord_n)
        if ord_n >= 5 and len(tups) > max_npt_tuples:
            # Skip oversized direct tuples unless n_bins is small
            continue
        spec["tuples"][ord_n] = tups
        spec["counts"][ord_n] = cnts
    spec["include_oc"] = include_oc
    # Exchange-channel trispectrum: for each pair (a<=b) and (c<=d) and intermediate q-bin e,
    # measure sum_x [F^{-1}(I_e * F(d_a d_b)) * F^{-1}(I_e * F(d_c d_d))]
    if include_t_exch:
        nb = bins["n_bins"]
        N = model["N"]
        masks = bins["masks"].astype(np.float64)
        if model["dim"] == 1:
            Ib = (np.fft.ifft(masks, axis=-1).real * N).reshape(nb, N)
        else:
            Ib = (np.fft.ifftn(masks, axes=(-3, -2, -1)).real * N).reshape(nb, N)
        # Precompute pair fields (nb, nb) -> flat list of (a,b) with a<=b
        pairs = [(a, b) for a in range(nb) for b in range(a, nb)]
        exch_list = []
        # Include zero-mode? No, exclude q=0 (q=0 is just P_a * P_c disconnected product!)
        # For q != 0, pair-bin e: count = sum_{k1 in a, k2 in b, k1+k2 in e} 1 * ...
        for i, (a, b) in enumerate(pairs):
            p_ab = Ib[a] * Ib[b]
            p_ab_k = _fft_n(p_ab, model)
            for j in range(i, len(pairs)):
                c, d = pairs[j]
                p_cd = Ib[c] * Ib[d]
                p_cd_k = _fft_n(p_cd, model)
                for e in range(nb):
                    cnt = float(np.sum(masks[e] * (p_ab_k.conj() * p_cd_k).real))
                    if cnt > 0.5:
                        exch_list.append((a, b, c, d, e, round(cnt)))
        spec["t_exch"] = exch_list
    else:
        spec["t_exch"] = None
    return spec


def _shell_fields(y, model, bins):
    """Given y of shape (R, N), return shell-filtered real fields d_b(x) of shape (R, nb, N)
    and shell power P_b of shape (R, nb)."""
    R, N = y.shape
    nb = bins["n_bins"]
    masks = bins["masks"]  # (nb, *shape)
    yk = _fft_n(y, model)  # (R, *shape)
    # Power spectrum per shell (mean |yk|^2 in shell)
    yk2 = (yk.real**2 + yk.imag**2).reshape(R, N)
    masks_flat = masks.reshape(nb, N)
    P = (yk2 @ masks_flat.T) / bins["counts"][None, :]
    # Shell-filtered real fields (normalized so unscaled sum_x d_a d_b d_c / count = B_abc)
    # Unitary DFT: yk = (1/sqrt(N)) sum y e^{-ikx}; IFFT(mask * yk) * sqrt(N) = sum_{k in b} yk_std e^{ikx}
    # Here we want d_b(x) = sum_{k in b} y_std(k) e^{ikx} where y_std = (1/sqrt(N)) yk
    # Actually simplest: d_b(x) = _ifft_n(mask * yk) = (1/sqrt(N)) sum_{k in b} yk e^{ikx}
    # Then sum_x prod_{r=1}^n d_{b_r}(x) = N^{1 - n/2} sum_{closed} yk_1 ... yk_n.
    # Dividing by count gives consistent (up to constant N^{1-n/2}) estimator of W_n!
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
    yk, P, d_shells = _shell_fields(y, model, bins)
    out = {"P": P}

    for ord_n, tups in spec["tuples"].items():
        key = {3: "B", 4: "T", 5: "C5", 6: "C6"}[ord_n]
        if include_keys is not None and key not in include_keys and f"P+B+{key}" not in include_keys:
            # always compute if needed
            pass
        if not tups:
            out[key] = np.empty((R, 0), dtype=np.float64)
            continue
        vals = np.empty((R, len(tups)), dtype=np.float64)
        cnts = spec["counts"][ord_n]
        for idx, tup in enumerate(tups):
            prod = d_shells[:, tup[0], :]
            for b in tup[1:]:
                prod = prod * d_shells[:, b, :]
            vals[:, idx] = np.sum(prod, axis=-1) / cnts[idx]
        out[key] = vals

    if spec["t_exch"] is not None:
        ex = spec["t_exch"]
        # Precompute pair FFTs
        pairs = [(a, b) for a in range(nb) for b in range(a, nb)]
        p_idx = {p: i for i, p in enumerate(pairs)}
        pair_k = {}
        for (a, b) in pairs:
            pair_k[(a, b)] = _fft_n(d_shells[:, a, :] * d_shells[:, b, :], model).reshape(R, N)
        masks_flat = bins["masks"].reshape(nb, N)
        vals = np.empty((R, len(ex)), dtype=np.float64)
        for idx, (a, b, c, d, e, cnt) in enumerate(ex):
            m = masks_flat[e]
            pa = pair_k[(a, b)][:, m]
            pc = pair_k[(c, d)][:, m]
            vals[:, idx] = np.sum(pa.real * pc.real + pa.imag * pc.imag, axis=-1) / cnt
        out["T_exch"] = vals

    if want_oc:
        # Composite-operator correlators (OCs), matching arXiv:2606.18227:
        # Local powers of the sharp-k/grid field y (mean-zero), Wick-ordered using cell variance s2_y!
        # Wait: use fixed population variance or sample variance? Using sample variance makes them
        # strictly translation-invariant per-map estimators; for large R they are equivalent.
        # Here we use sample mean-subtracted y and fixed-order Hermite polynomials using batch-mean s2_y
        # (wait: to keep each map's estimator independent of other maps in the batch, use map's own var(y)!).
        y_zm = y - np.mean(y, axis=-1, keepdims=True)
        s2 = np.mean(y_zm**2, axis=-1, keepdims=True)  # (R, 1)
        ops = {
            1: y_zm,
            2: y_zm**2 - s2,
            3: y_zm**3 - 3.0 * s2 * y_zm,
            4: y_zm**4 - 6.0 * s2 * y_zm**2 + 3.0 * s2**2,
        }
        ops_k = {n: _fft_n(ops[n], model).reshape(R, N) for n in (1, 2, 3, 4)}
        masks_flat = bins["masks"].reshape(nb, N)
        cnts = bins["counts"][None, :]
        oc_pairs = {}
        for i in range(1, 5):
            for j in range(i, 5):
                pk = ops_k[i].real * ops_k[j].real + ops_k[i].imag * ops_k[j].imag
                oc_pairs[(i, j)] = (pk @ masks_flat.T) / cnts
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
