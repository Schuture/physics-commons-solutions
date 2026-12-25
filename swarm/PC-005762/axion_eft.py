"""High-precision F-theory axion EFT diagonalization (arXiv:2511.20458 Eqs. 3.14-3.26, B.33-B.40).

Handles extreme mass hierarchies (spanning hundreds to thousands of orders of magnitude)
using exact mpmath arithmetic with hierarchical Gram-Schmidt / block-Schur deflation
so small eigenvalues never suffer catastrophic cancellation against large ones.
"""

from __future__ import annotations

import math
from typing import Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np

# Reduced Planck mass in GeV and eV
MPL_GEV = 2.435e18
MPL_EV = 2.435e27


def _np_to_mp(arr: np.ndarray) -> mp.matrix:
    r, c = arr.shape
    M = mp.matrix(r, c)
    for i in range(r):
        for j in range(c):
            M[i, j] = mp.mpf(repr(float(arr[i, j])))
    return M


def _mp_vec_dot(u: List[mp.mpf], v: List[mp.mpf]) -> mp.mpf:
    s = mp.mpf(0)
    for a, b in zip(u, v):
        s += a * b
    return s


def compute_axion_spectrum(
    Kinv: np.ndarray,
    tau_b: np.ndarray,
    c2_b: Sequence[int],
    V: float,
    Q_all: np.ndarray,
    tau_all: np.ndarray,
    nhc_groups: Sequence[str],
    nhc_c2_all: Sequence[int],
    nhc_dim_all: Sequence[int],
    gs: float = 1.0,
    W0: float = 1.0,
    dps: int = 120,
    block_ratio_log10: float = 18.0,
    method: str = "hierarchical",
) -> Dict[str, object]:
    """Compute canonical axion masses m_a, decay constants f_a, and gauge couplings c_{beta,a}.

    All internal EFT calculations are in reduced Planck units (M_Pl = 1), matching
    2511.20458 Eq. (B.33):
        Lambda_a^4 = (g_s^4 / 128) * (8*pi*W_0 / V^2) * (tau^a / c2_a) * exp(-2*pi*tau^a / c2_a)
    and Eq. (3.24):
        f_a = sqrt(m_a^2 / lambda_{aaaa})
    and Eq. (3.26) generalized to all prime toric gauge sectors via Q_all:
        c_{beta,a} = (1 / tau^beta) * (Q_all @ L @ H)_{beta, a}.
    """
    N = len(tau_b)
    with mp.workdps(dps):
        # 1. Exact mpmath Cholesky of Kinv = L L^T
        K_mp = _np_to_mp(0.5 * (Kinv + Kinv.T))
        try:
            L_mp = mp.cholesky(K_mp)
        except ValueError:
            # Tiny numerical jitter from float64 cutting-plane tip if nearly singular
            evals = np.linalg.eigvalsh(0.5 * (Kinv + Kinv.T))
            raise RuntimeError(
                f"Kinv not positive definite! min_eig={evals.min():.3e}, max_eig={evals.max():.3e}"
            )

        # Verify Cholesky residual
        L_np = np.array([[float(L_mp[i, j]) for j in range(N)] for i in range(N)], dtype=float)
        chol_rel_err = float(
            np.linalg.norm(L_np @ L_np.T - 0.5 * (Kinv + Kinv.T)) / max(1e-30, np.linalg.norm(Kinv))
        )

        # 2. Instanton scales log10(Lambda_c^4) and Lambda_c^2 (dimensionless, M_Pl = 1)
        pref = (mp.mpf(gs) ** 4 / mp.mpf(128)) * (
            mp.mpf(8) * mp.pi * mp.mpf(W0) / (mp.mpf(repr(float(V))) ** 2)
        )
        two_pi = mp.mpf(2) * mp.pi
        log_Lam2: List[mp.mpf] = []
        Lam2: List[mp.mpf] = []
        for c in range(N):
            tc = mp.mpf(repr(float(tau_b[c])))
            c2c = mp.mpf(int(c2_b[c]))
            # Lambda_c^4 = pref * (tc / c2c) * exp(-2*pi*tc / c2c)
            lnL4 = mp.log(pref * tc / c2c) - two_pi * tc / c2c
            lnL2 = mp.mpf("0.5") * lnL4
            log_Lam2.append(lnL2)
            Lam2.append(mp.exp(lnL2))

        # Sort basis indices by descending Lambda_c^2 (ascending action) for deflation
        order = sorted(range(N), key=lambda c: float(log_Lam2[c]), reverse=True)
        inv_order = [0] * N
        for k, c in enumerate(order):
            inv_order[c] = k

        # Store L rows as list of lists (in sorted order), WITHOUT multiplying by Lam2 yet
        # so we can factor out scale per block and never underflow/overflow!
        L_rows_mp: List[List[mp.mpf]] = [[L_mp[c, j] for j in range(N)] for c in order]
        lnL2_ord = [log_Lam2[c] for c in order]
        ln10 = mp.log(10)

        if method == "direct":
            # Direct mp.eigh of rescaled M = sum_c (2*pi*Lam2_c)^2 L_c^T L_c
            # Factor out lnL2_ord[0] to keep numbers O(1)
            scale_ln = lnL2_ord[0]
            M_sc = mp.matrix(N, N)
            for k in range(N):
                w = two_pi * mp.exp(lnL2_ord[k] - scale_ln)
                w2 = w * w
                rk = L_rows_mp[k]
                for i in range(N):
                    wi = w2 * rk[i]
                    for j in range(i, N):
                        M_sc[i, j] += wi * rk[j]
            for i in range(N):
                for j in range(i):
                    M_sc[i, j] = M_sc[j, i]
            eigs_sc, Q_mp = mp.eigh(M_sc)
            log10_m2: List[float] = []
            for k in range(N):
                ek = eigs_sc[k]
                if ek <= 0:
                    log10_m2.append(-9999.0)
                else:
                    log10_m2.append(float((mp.mpf(2) * scale_ln + mp.log(ek)) / ln10))
            H_cols: List[List[mp.mpf]] = [[Q_mp[i, k] for i in range(N)] for k in range(N)]
            eord = sorted(range(N), key=lambda k: log10_m2[k], reverse=True)
            log10_m2 = [log10_m2[k] for k in eord]
            H_cols = [H_cols[k] for k in eord]
            # Exact LH in original basis (only accurate if dps > 2 * dynamic range!)
            LH_clean_mp = [[mp.mpf(0)] * N for _ in range(N)]
            for c in range(N):
                Lc = [L_mp[c, j] for j in range(N)]
                for a in range(N):
                    LH_clean_mp[c][a] = _mp_vec_dot(Lc, H_cols[a])
            # Also store LH_active = LH_clean_mp for Rayleigh / f_a check
            LH_act_mp = LH_clean_mp
        else:
            # Hierarchical block-QR / Gram-Schmidt deflation in log-scaled mpmath.
            # Crucial property: for every mode `a` resolved at step `p`, its TRUE
            # projection onto any already-deflated heavy basis instanton row c_prev
            # (with Lambda_{c_prev}^2 >> Lambda_a^2) is suppressed as O((Lambda_a/Lambda_{c_prev})^4)
            # and contributes <= O((Lambda_a/Lambda_{c_prev})^4) relative to Lambda_a^4 in m_a^2
            # and lambda_{aaaa}! Setting LH_act[c_prev, a] = 0 avoids multiplying finite dps
            # orthogonality noise (10^-dps) by the huge factor Lambda_{c_prev}^4!
            # Meanwhile, for all active/remaining rows k >= p, LH_act[c_orig, a] = u_rows[k] . h_a
            # is computed directly from the deflated vectors with ZERO cancellation!
            u_rows = [list(r) for r in L_rows_mp]
            orig_idx = list(order)  # maps current slot k -> original basis index c
            lnL2_cur = list(lnL2_ord)
            Q_resolved: List[List[mp.mpf]] = []
            log10_m2 = []
            LH_act_mp = [[mp.mpf(0)] * N for _ in range(N)]

            def project_out_vec(v: List[mp.mpf], e: List[mp.mpf]) -> List[mp.mpf]:
                d1 = _mp_vec_dot(v, e)
                w = [vi - d1 * ei for vi, ei in zip(v, e)]
                d2 = _mp_vec_dot(w, e)
                return [wi - d2 * ei for wi, ei in zip(w, e)]

            p = 0
            while p < N:
                eff_info = []
                for k in range(p, N):
                    nrm2 = _mp_vec_dot(u_rows[k], u_rows[k])
                    if nrm2 <= mp.mpf(0):
                        eff_log10 = -1e12
                    else:
                        eff_log10 = float((lnL2_cur[k] + mp.mpf("0.5") * mp.log(nrm2)) / ln10)
                    eff_info.append((eff_log10, k))
                eff_info.sort(reverse=True)
                perm_idx = [k for _, k in eff_info]
                eff_vals = [ev for ev, _ in eff_info]
                new_u = [u_rows[k] for k in perm_idx]
                new_ln = [lnL2_cur[k] for k in perm_idx]
                new_orig = [orig_idx[k] for k in perm_idx]
                for offset, (ur, lnv, oi) in enumerate(zip(new_u, new_ln, new_orig)):
                    u_rows[p + offset] = ur
                    lnL2_cur[p + offset] = lnv
                    orig_idx[p + offset] = oi

                q = p
                while q + 1 < N:
                    gap = eff_vals[q - p] - eff_vals[q + 1 - p]
                    span = eff_vals[0] - eff_vals[q + 1 - p]
                    if gap < block_ratio_log10 and span < 0.35 * dps:
                        q += 1
                    else:
                        break

                if q == p:
                    up = u_rows[p]
                    nrm = mp.sqrt(_mp_vec_dot(up, up))
                    ep = [x / nrm for x in up]
                    a_idx = len(Q_resolved)
                    # Record exact projections onto ALL remaining rows k >= p BEFORE deflating
                    # (note: LH_act_mp for k < p stays 0, eliminating 10^-dps * Lam_heavy^4 contamination)
                    for k in range(p, N):
                        LH_act_mp[orig_idx[k]][a_idx] = _mp_vec_dot(u_rows[k], ep)
                    ln_m2 = mp.mpf(2) * (mp.log(two_pi) + lnL2_cur[p] + mp.log(nrm))
                    Q_resolved.append(ep)
                    log10_m2.append(float(ln_m2 / ln10))
                    for k in range(p + 1, N):
                        u_rows[k] = project_out_vec(u_rows[k], ep)
                    p += 1
                else:
                    # Build orthonormal basis E for span(u_p .. u_q)
                    E: List[List[mp.mpf]] = []
                    for k in range(p, q + 1):
                        v = list(u_rows[k])
                        for e in E:
                            v = project_out_vec(v, e)
                        nrm = mp.sqrt(_mp_vec_dot(v, v))
                        if nrm > mp.mpf(10) ** (-(dps - 15)):
                            E.append([x / nrm for x in v])
                    mb = len(E)
                    if mb == 0:
                        raise RuntimeError(f"Degenerate block at p={p}..{q}")
                    scale_ln = lnL2_cur[p]
                    M_blk = mp.matrix(mb, mb)
                    for k in range(p, q + 1):
                        w = two_pi * mp.exp(lnL2_cur[k] - scale_ln)
                        coords = [_mp_vec_dot(e, u_rows[k]) for e in E]
                        w2 = w * w
                        for i in range(mb):
                            wi = w2 * coords[i]
                            for j in range(i, mb):
                                M_blk[i, j] += wi * coords[j]
                    for i in range(mb):
                        for j in range(i):
                            M_blk[i, j] = M_blk[j, i]
                    eigs_b, V_b = mp.eigh(M_blk)
                    b_ord = sorted(range(mb), key=lambda idx: eigs_b[idx], reverse=True)
                    top_e = eigs_b[b_ord[0]]
                    if q + 1 < N:
                        next_ln_m2 = 2.0 * eff_vals[q + 1 - p]
                        min_keep_log10 = next_ln_m2 + 12.0
                    else:
                        min_keep_log10 = -1e12
                    n_keep = 0
                    for bi in b_ord:
                        ev = eigs_b[bi]
                        if ev <= 0:
                            break
                        this_log10 = float((mp.mpf(2) * scale_ln + mp.log(ev)) / ln10)
                        if this_log10 >= min_keep_log10 or n_keep == 0:
                            if ev >= top_e * (mp.mpf(10) ** (-0.45 * dps)) or n_keep == 0:
                                vec = [mp.mpf(0)] * N
                                for i in range(mb):
                                    coeff = V_b[i, bi]
                                    ei = E[i]
                                    for j in range(N):
                                        vec[j] += coeff * ei[j]
                                nrm = mp.sqrt(_mp_vec_dot(vec, vec))
                                vec = [x / nrm for x in vec]
                                a_idx = len(Q_resolved)
                                # Record clean projection onto all remaining rows k >= p
                                for k in range(p, N):
                                    LH_act_mp[orig_idx[k]][a_idx] = _mp_vec_dot(u_rows[k], vec)
                                Q_resolved.append(vec)
                                log10_m2.append(this_log10)
                                n_keep += 1
                            else:
                                break
                        else:
                            break
                    # Deflate ALL resolved block vectors from u_rows[p + n_keep .. N-1]
                    for a_off in range(n_keep):
                        vec = Q_resolved[len(Q_resolved) - n_keep + a_off]
                        for k in range(p + n_keep, N):
                            u_rows[k] = project_out_vec(u_rows[k], vec)
                    p += n_keep

            H_cols = Q_resolved
            # Also compute raw LH_clean_mp = L @ H for gauge couplings c_{beta,a}
            # (for beta NOT dominated by heavy-mode cancellation; note for heavy basis divisor beta,
            # true LH_{beta,a} ~ (Lam_a/Lam_beta)^4, whereas raw dot has 10^-dps floor — so use
            # LH_act_mp for basis rows and Q_all @ LH_act_mp for non-basis rows!)
            # Check: for a non-basis divisor beta, D_beta = sum_c Q_{beta,c} D_c, and the
            # physical coupling c_{beta,a} gets contributions from active/lighter c >= p_a
            # (which are O(1) whenever any lighter divisor contributes to D_beta)!
            LH_clean_mp = LH_act_mp

        # 3. Verify orthonormality of H
        H_np = np.array([[float(H_cols[a][i]) for a in range(N)] for i in range(N)], dtype=float)
        ortho_err = float(np.max(np.abs(H_np.T @ H_np - np.eye(N))))

        # 4. Compute log10(f_a / M_Pl) from Eq. (3.24) using clean LH_act_mp (NO underflow/noise!)
        LH_mp = LH_clean_mp
        log10_f: List[float] = []
        dominant_div: List[int] = []
        log10_m2_check: List[float] = []
        two_pi_ln = mp.log(two_pi)
        for a in range(N):
            ln_w = []
            for c in range(N):
                lh_ca = LH_act_mp[c][a]
                if lh_ca == 0:
                    ln_w.append(mp.mpf("-inf"))
                else:
                    ln_w.append(mp.mpf(2) * (log_Lam2[c] + mp.log(abs(lh_ca))))
            max_lnw = max(ln_w)
            dom_c = int(max(range(N), key=lambda c: ln_w[c]))
            dominant_div.append(dom_c)
            if max_lnw == mp.mpf("-inf"):
                log10_m2_check.append(-9999.0)
                log10_f.append(0.0)
                continue
            num = mp.mpf(0)
            den = mp.mpf(0)
            for c in range(N):
                if ln_w[c] == mp.mpf("-inf"):
                    continue
                rel = ln_w[c] - max_lnw
                if rel < -mp.mpf(dps * 2.5):
                    continue
                wc = mp.exp(rel)
                lh2 = LH_act_mp[c][a] * LH_act_mp[c][a]
                num += wc
                den += wc * lh2
            ln_m2_rq = mp.mpf(2) * two_pi_ln + max_lnw + mp.log(num)
            log10_m2_check.append(float(ln_m2_rq / ln10))
            ln_f = -two_pi_ln + mp.mpf("0.5") * (mp.log(num) - mp.log(den))
            log10_f.append(float(ln_f / ln10))

        # 5. Compute gauge couplings c_{beta, a} = (1 / tau^beta) * (Q_all @ L @ H)_{beta, a}
        # for every prime toric divisor beta carrying a non-trivial NHC group!
        n_rays = Q_all.shape[0]
        nhc_indices = [b for b in range(n_rays) if nhc_groups[b] != "none"]
        c_matrix = np.zeros((len(nhc_indices), N), dtype=float)
        for bi, beta in enumerate(nhc_indices):
            inv_tau = mp.mpf(1) / mp.mpf(repr(float(tau_all[beta])))
            Q_row = [mp.mpf(repr(float(Q_all[beta, c]))) for c in range(N)]
            for a in range(N):
                val = mp.mpf(0)
                for c in range(N):
                    if Q_row[c] != 0:
                        val += Q_row[c] * LH_mp[c][a]
                c_matrix[bi, a] = float(inv_tau * val)

        # Also store exact log10(Lambda_c^4) in original basis and LH matrix (float64)
        log10_Lam4 = [float(mp.mpf(2) * x / ln10) for x in log_Lam2]
        LH_np = np.array([[float(LH_mp[c][a]) for a in range(N)] for c in range(N)], dtype=float)
        # Note: store log10|LH_{ca}| separately for high-precision check if needed!
        log10_abs_LH = np.array(
            [
                [float(mp.log(abs(LH_mp[c][a])) / ln10) if LH_mp[c][a] != 0 else -9999.0 for a in range(N)]
                for c in range(N)
            ],
            dtype=float,
        )

    log10_m_mpl = np.array([0.5 * x for x in log10_m2], dtype=float)
    log10_m_ev = log10_m_mpl + math.log10(MPL_EV)
    log10_m_rq_mpl = np.array([0.5 * x for x in log10_m2_check], dtype=float)
    max_rq_diff = float(np.max(np.abs(log10_m_mpl - log10_m_rq_mpl)))
    ms_mpl = gs / math.sqrt(4.0 * math.pi * V)
    m32_mpl = (gs**2 * W0) / (math.sqrt(128.0) * V)

    return {
        "N": N,
        "V": V,
        "gs": gs,
        "W0": W0,
        "dps": dps,
        "method": method,
        "log10_ms_mpl": math.log10(ms_mpl),
        "log10_m32_mpl": math.log10(m32_mpl),
        "log10_m_mpl": log10_m_mpl,
        "log10_m_ev": log10_m_ev,
        "log10_m_rq_mpl": log10_m_rq_mpl,
        "max_log10_m_rq_diff": max_rq_diff,
        "log10_f_mpl": np.array(log10_f, dtype=float),
        "log10_Lam4_mpl": np.array(log10_Lam4, dtype=float),
        "dominant_div": dominant_div,
        "chol_rel_err": chol_rel_err,
        "ortho_err": ortho_err,
        "LH": LH_np,
        "log10_abs_LH": log10_abs_LH,
        "nhc_indices": nhc_indices,
        "nhc_groups": [nhc_groups[b] for b in nhc_indices],
        "nhc_c2": [nhc_c2_all[b] for b in nhc_indices],
        "nhc_dim_R": [nhc_dim_all[b] for b in nhc_indices],
        "nhc_tau": [float(tau_all[b]) for b in nhc_indices],
        "c_matrix": c_matrix,  # (n_nhc, N), units M_Pl^{-1}
    }


if __name__ == "__main__":
    import time
    from toric_ftheory import (
        extract_basis_geometry,
        grow_skeleton_geometry,
        grow_tree_geometry,
        select_prime_toric_basis,
        solve_dual_coxeter_tip,
    )

    print("=== Validating hierarchical vs direct mp.eigh on Skeleton h11=25 ===")
    sk = grow_skeleton_geometry(target_h11=25, seed=7)
    k, m = sk.compute_intersections_and_mori()
    nhc = sk.compute_nhcs()
    tip = solve_dual_coxeter_tip(sk, k, m, [x["c2"] for x in nhc], norm="l2", tol=1e-4)
    bs = select_prime_toric_basis(sk, tip["tau"], [x["c2"] for x in nhc])
    _, tb, Kinv, V = extract_basis_geometry(sk, k, tip["t"], tip["tau"], bs["basis"])
    c2_b = [nhc[i]["c2"] for i in bs["basis"]]
    common = dict(
        Kinv=Kinv,
        tau_b=tb,
        c2_b=c2_b,
        V=V,
        Q_all=bs["Q"],
        tau_all=tip["tau"],
        nhc_groups=[x["group"] for x in nhc],
        nhc_c2_all=[x["c2"] for x in nhc],
        nhc_dim_all=[x["dim_R"] for x in nhc],
    )
    t0 = time.time()
    r_dir = compute_axion_spectrum(**common, dps=800, method="direct")
    t1 = time.time()
    r_hier = compute_axion_spectrum(**common, dps=100, method="hierarchical")
    t2 = time.time()
    diff_m = np.max(np.abs(r_dir["log10_m_mpl"] - r_hier["log10_m_mpl"]))
    diff_f = np.max(np.abs(r_dir["log10_f_mpl"] - r_hier["log10_f_mpl"]))
    diff_c = np.max(np.abs(r_dir["c_matrix"] - r_hier["c_matrix"]))
    rel_c = np.max(np.abs(r_dir["c_matrix"] - r_hier["c_matrix"]) / np.maximum(1e-30, np.abs(r_dir["c_matrix"])))
    print(f"direct (dps=800): {t1-t0:.2f}s | hier (dps=100): {t2-t1:.2f}s")
    print(f"max|d log10 m|={diff_m:.3e} max|d log10 f|={diff_f:.3e} max|dc|={diff_c:.3e} max_rel_c={rel_c:.3e}")
    print(f"hier rq_diff={r_hier['max_log10_m_rq_diff']:.3e} ortho={r_hier['ortho_err']:.3e} chol={r_hier['chol_rel_err']:.3e}")
    print(f"dir  rq_diff={r_dir['max_log10_m_rq_diff']:.3e} ortho={r_dir['ortho_err']:.3e}")
    print(f"log10(m_eV) range: [{r_hier['log10_m_ev'].min():.2f}, {r_hier['log10_m_ev'].max():.2f}]")
    print(f"log10(f/Mpl) min/med/max: {r_hier['log10_f_mpl'].min():.2f} / {np.median(r_hier['log10_f_mpl']):.2f} / {r_hier['log10_f_mpl'].max():.2f}")

    print("\n=== Scaling sanity check on Tree (Delta_1^o) h11=35, 60, 100 ===")
    for h in (35, 60, 100):
        t0 = time.time()
        tr = grow_tree_geometry(which=1, target_h11=h, seed=11)
        kt, mt = tr.compute_intersections_and_mori()
        nhct = tr.compute_nhcs()
        tipt = solve_dual_coxeter_tip(tr, kt, mt, [x["c2"] for x in nhct], norm="l2", tol=1e-4)
        bst = select_prime_toric_basis(tr, tipt["tau"], [x["c2"] for x in nhct])
        _, tbt, Kinvt, Vt = extract_basis_geometry(tr, kt, tipt["t"], tipt["tau"], bst["basis"])
        c2_bt = [nhct[i]["c2"] for i in bst["basis"]]
        t_geom = time.time() - t0
        t1 = time.time()
        rt = compute_axion_spectrum(
            Kinvt, tbt, c2_bt, Vt, bst["Q"], tipt["tau"],
            [x["group"] for x in nhct], [x["c2"] for x in nhct], [x["dim_R"] for x in nhct],
            dps=80, method="hierarchical",
        )
        t_eft = time.time() - t1
        f_fit_max = -2.13 * math.log10(h) - 0.26
        f_fit_med = -2.16 * math.log10(h) - 0.82
        f_fit_min = -2.84 * math.log10(h) - 0.33
        ms_fit = -2.08 * math.log10(h) - 0.07
        print(
            f"Tree h11={h} (geom {t_geom:.2f}s, eft {t_eft:.2f}s): n_nhc={len(rt['nhc_indices'])} "
            f"ms={rt['log10_ms_mpl']:.2f}(fit {ms_fit:.2f}) | "
            f"f max/med/min={rt['log10_f_mpl'].max():.2f}/{np.median(rt['log10_f_mpl']):.2f}/{rt['log10_f_mpl'].min():.2f} "
            f"(fit {f_fit_max:.2f}/{f_fit_med:.2f}/{f_fit_min:.2f}) | "
            f"m_eV=[{rt['log10_m_ev'].min():.1f},{rt['log10_m_ev'].max():.1f}] "
            f"rq_err={rt['max_log10_m_rq_diff']:.2e}"
        )
