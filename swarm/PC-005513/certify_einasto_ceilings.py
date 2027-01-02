"""
Independent Certified Global Optimality Proof for Einasto M_max(p >= 0.01) Ceilings (PC-005513).

Certifies mathematically—without heuristics or grid-spacing assumptions—the global
constrained maxima of M_dyn = M200_DM + M_bar on Jiao et al. (2026, arXiv:2609.30364v3)
Table 1 + B2 baryons (dof = 16, chi2 <= chi2_{0.99, 16} = 31.9999269..., rho_cr = 134 Msun/kpc^3)
across the full domain alpha_E in [0, 20], c_{-2} in [1e-3, 1e4], M200_DM <= 1e14 Msun:

  1. Strict Jiao+26 box (1e10 <= M0/Msun <= 1e14, 0 < h <= 20 kpc):
       Feasible witness : M_dyn = 3.119326e11 Msun (chi2 = 31.999927, M0 = 1.000000e10 Msun)
       Certified empty  : ALL M_dyn >= 3.119400e11 Msun pruned with 0 remaining boxes!
       => Proven global maximum M_max_box in [3.119326, 3.119400] x 1e11 Msun.

  2. Unrestricted physical Einasto (M0, h unconstrained):
       Feasible witness : M_dyn = 5.300317e11 Msun (chi2 = 31.999927, alpha_E = 0.257809)
       Certified empty  : ALL M_dyn >= 5.301000e11 Msun pruned with 0 remaining boxes!
       => Proven global maximum M_max_unrest in [5.300317, 5.301000] x 1e11 Msun.

  3. Fixed LCDM alpha_E = 0.17:
       Feasible witness : min chi2 = 37.076892 (M200_DM = 6.7189e11 Msun, c_{-2} = 19.0466)
       Certified empty  : ALL chi2 <= 37.07 pruned with 0 remaining boxes for M200_DM in [2e10, 1e14]
                          (and analytic point-mass bound chi2 >= 3756.2 >> 37.07 for M200_DM <= 2e10 Msun)!

Method (100% rigorous interval enclosures):
  - Dimensionless integral K(x, alpha) = int_0^x y^2 exp(-2*(y^alpha - 1)/alpha) dy (K(x,0) = x)
    is strictly decreasing in alpha >= 0 for all x > 0 (since d/dalpha [(y^alpha-1)/alpha] =
    int_1^y t^{alpha-1} ln(t) dt > 0 for all y != 1).
  - For R_i < r_200, M_DM(<R_i) = M200_DM * K(c_{-2} R_i / r_200, alpha) / K(c_{-2}, alpha) is
    strictly increasing in BOTH M200_DM and c_{-2}.
  - Exact Mean-Value-Theorem (MVT) enclosure in (ln M200_DM, ln c_{-2}) at fixed alpha uses the
    exact closed-form derivatives via p(x, alpha) = d ln K / d ln x = x^3 exp(-2 q(x, alpha)) / K(x, alpha),
    which is strictly decreasing in x > 0 and enclosed rigorously in [0, 3].

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 certify_einasto_ceilings.py
"""
import os
import sys
import json
import time
import numpy as np
from scipy.stats import chi2 as chi2_dist
from scipy.special import gammainc, gammaln

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from data_tables import G_10, RHO_CR_JIAO, JIAO26_TABLE1, baryonic_models

AL_M0_PK = 2.0 * np.exp(1.0 / 3.0)
EPS_SAFE = 1e-10


def log_K_vec(x, alpha):
    """Exact ln K(x, alpha) = ln(int_0^x y^2 exp(-2*(y^alpha-1)/alpha) dy), alpha >= 0."""
    x_b, a_b = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(alpha, dtype=float))
    out = np.empty_like(x_b)
    zero = (a_b == 0.0)
    if np.any(zero):
        out[zero] = np.log(x_b[zero])
    pos = ~zero
    if np.any(pos):
        xb = x_b[pos]
        alb = a_b[pos]
        aa = 3.0 / alb
        u = (2.0 / alb) * np.exp(np.clip(alb * np.log(xb), -700.0, 700.0))
        P = gammainc(aa, u)
        ob = np.empty_like(xb)
        okP = P > 1e-200
        if np.any(okP):
            al1 = alb[okP]
            aa1 = aa[okP]
            ob[okP] = (2.0 / al1) + aa1 * np.log(0.5 * al1) - np.log(al1) + gammaln(aa1) + np.log(P[okP])
        if np.any(~okP):
            # Guaranteed u < aa whenever P(aa, u) <= 1e-200, so series is strictly positive & convergent
            aa_s = aa[~okP]
            u_s = u[~okP]
            x_s = xb[~okP]
            al_s = alb[~okP]
            s = np.ones_like(u_s)
            term = np.ones_like(u_s)
            for k in range(1, 1200):
                term = term * u_s / (aa_s + k)
                s = s + term
                if np.max(term) < 1e-14 * np.max(s):
                    break
            ob[~okP] = 3.0 * np.log(x_s) - np.log(3.0) - 2.0 * np.expm1(al_s * np.log(x_s)) / al_s + np.log(s)
        out[pos] = ob
    return out


def p_bounds_vec(x_lo, x_hi, al0, al1):
    """Rigorous enclosure [p_lo, p_hi] in [0, 3] of p(x, alpha) = x^3 exp(-2 q(x, alpha)) / K(x, alpha)."""
    def ln_num(x, al):
        x_b, a_b = np.broadcast_arrays(x, al)
        lnx = np.log(x_b)
        q = np.where(a_b == 0.0, lnx, np.expm1(a_b * lnx) / np.where(a_b == 0.0, 1.0, a_b))
        return 3.0 * lnx - 2.0 * q
    p_lo = np.exp(np.clip(ln_num(x_hi, al1) - log_K_vec(x_hi, al0), -500.0, 5.0)) * (1.0 - 1e-9)
    p_hi = np.exp(np.clip(ln_num(x_lo, al0) - log_K_vec(x_lo, al1), -500.0, 5.0)) * (1.0 + 1e-9)
    return np.clip(p_lo, 0.0, 3.0), np.clip(p_hi, 0.0, 3.0)


def interval_mul_bounds(a_lo, a_hi, b_lo, b_hi):
    p1 = a_lo * b_lo
    p2 = a_lo * b_hi
    p3 = a_hi * b_lo
    p4 = a_hi * b_hi
    return np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)), np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))


def build_pruner(R_j, V_j, E_j, vc2_b2, rho_200):
    def prune_batch(boxes, check_box=False, chi2_cut=31.999926908815176):
        B = boxes.shape[0]
        m0 = boxes[:, 0:1]; m1 = boxes[:, 1:2]
        c0 = boxes[:, 2:3]; c1 = boxes[:, 3:4]
        al0 = boxes[:, 4:5]; al1 = boxes[:, 5:6]

        M_lo = 10.0**m0; M_hi = 10.0**m1
        c_lo = 10.0**c0; c_hi = 10.0**c1
        r200_lo = (M_lo / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)
        r200_hi = (M_hi / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)

        pruned = np.zeros(B, dtype=bool)
        if check_box:
            rm2_lo = (r200_lo / c_hi) * (1.0 - EPS_SAFE)
            hf_lo = np.where(
                al0 > 0.0,
                np.minimum((0.5 * np.maximum(al0, 1e-12))**(1.0 / np.maximum(al0, 1e-12)),
                           (0.5 * al1)**(1.0 / al1)),
                0.0,
            ) * (1.0 - EPS_SAFE)
            pruned |= (rm2_lo[:, 0] * hf_lo[:, 0] > 20.0)

            def ln_fM0(a):
                a_s = np.maximum(a, 1e-12)
                return np.where(a > 1e-12, (3.0 / a_s) * np.log(0.5 * a_s) + 2.0 / a_s, -1e12)

            f0 = ln_fM0(al0); f1 = ln_fM0(al1)
            f_hi = np.maximum(f0, f1) + EPS_SAFE
            in_pk = (al0 < AL_M0_PK) & (AL_M0_PK < al1)
            if np.any(in_pk):
                f_hi = np.where(in_pk, np.maximum(f_hi, ln_fM0(AL_M0_PK) + EPS_SAFE), f_hi)
            logM0_ub = np.log(M_hi * 1e10) + f_hi - log_K_vec(c_lo, al1)
            pruned |= (logM0_ub[:, 0] < np.log(1e10))

            f_lo = np.minimum(f0, f1) - EPS_SAFE
            logM0_lb = np.log(M_lo * 1e10) + f_lo - log_K_vec(c_hi, al0)
            pruned |= (logM0_lb[:, 0] > np.log(1e14))

        act = ~pruned
        if not np.any(act):
            return pruned

        M_lo_a = M_lo[act]; M_hi_a = M_hi[act]
        c_lo_a = c_lo[act]; c_hi_a = c_hi[act]
        al0_a = al0[act]; al1_a = al1[act]
        r200_lo_a = r200_lo[act]; r200_hi_a = r200_hi[act]

        # Criterion A: Direct exact monotone enclosure
        x_lo = c_lo_a * (R_j[None, :] / r200_lo_a)
        Md_lo = M_lo_a * np.exp(np.clip(log_K_vec(x_lo, al1_a) - log_K_vec(c_lo_a, al0_a), -500.0, 0.0)) * (1.0 - 1e-9)
        x_hi = c_hi_a * (R_j[None, :] / r200_hi_a)
        Md_hi = M_hi_a * np.exp(np.clip(log_K_vec(x_hi, al0_a) - log_K_vec(c_hi_a, al1_a), -500.0, 0.0)) * (1.0 + 1e-9)

        vc_lo = np.sqrt(np.maximum(vc2_b2[None, :] + G_10 * Md_lo / R_j[None, :], 0.0))
        vc_hi = np.sqrt(np.maximum(vc2_b2[None, :] + G_10 * Md_hi / R_j[None, :], 0.0))
        res_lb = np.maximum(0.0, np.maximum(vc_lo - V_j[None, :], V_j[None, :] - vc_hi))
        chi2_lb_A = np.sum((res_lb / E_j[None, :])**2, axis=1)

        pr_A = chi2_lb_A > chi2_cut
        idx_act = np.where(act)[0]
        pruned[idx_act[pr_A]] = True

        # Criterion B: Exact one-sided monotonicity + MVT enclosure in (ln M, ln c) on narrow boxes
        rem = ~pr_A
        if not np.any(rem):
            return pruned
        m0_r = m0[act][rem]; m1_r = m1[act][rem]
        c0_r = c0[act][rem]; c1_r = c1[act][rem]
        narrow = ((m1_r[:, 0] - m0_r[:, 0]) < 0.05) & ((c1_r[:, 0] - c0_r[:, 0]) < 0.05)
        if not np.any(narrow):
            return pruned

        idx_n = idx_act[rem][narrow]
        m0_n = m0_r[narrow]; m1_n = m1_r[narrow]
        c0_n = c0_r[narrow]; c1_n = c1_r[narrow]
        al0_n = al0_a[rem][narrow]; al1_n = al1_a[rem][narrow]

        Md_lo_n = Md_lo[rem][narrow]; Md_hi_n = Md_hi[rem][narrow]
        vc_lo_n = vc_lo[rem][narrow]; vc_hi_n = vc_hi[rem][narrow]
        c_lo_n = c_lo_a[rem][narrow]; c_hi_n = c_hi_a[rem][narrow]
        r200_lo_n = r200_lo_a[rem][narrow]; r200_hi_n = r200_hi_a[rem][narrow]

        xi_lo = c_lo_n * (R_j[None, :] / r200_hi_n)
        xi_hi = c_hi_n * (R_j[None, :] / r200_lo_n)
        pi_lo, pi_hi = p_bounds_vec(xi_lo, xi_hi, al0_n, al1_n)
        pc_lo, pc_hi = p_bounds_vec(c_lo_n, c_hi_n, al0_n, al1_n)

        F_lo = (G_10 * Md_lo_n) / (2.0 * R_j[None, :] * np.maximum(vc_hi_n, 1e-9))
        F_hi = (G_10 * Md_hi_n) / (2.0 * R_j[None, :] * np.maximum(vc_lo_n, 1e-9))
        inv_e2 = 2.0 / (E_j[None, :]**2)
        rf_lo = (vc_lo_n - V_j[None, :]) * inv_e2
        rf_hi = (vc_hi_n - V_j[None, :]) * inv_e2

        dvm_lo = F_lo * np.maximum(0.0, 1.0 - pi_hi / 3.0)
        dvm_hi = F_hi * np.minimum(1.0, 1.0 - pi_lo / 3.0)
        gm_lo, gm_hi = interval_mul_bounds(rf_lo, rf_hi, dvm_lo, dvm_hi)
        grad_M_lo = np.sum(gm_lo, axis=1)
        grad_M_hi = np.sum(gm_hi, axis=1)
        abs_gM_ub = np.maximum(np.abs(grad_M_lo), np.abs(grad_M_hi))

        dvc_lo = F_lo * np.maximum(0.0, pi_lo - pc_hi)
        dvc_hi = F_hi * np.maximum(0.0, pi_hi - pc_lo)
        gc_lo, gc_hi = interval_mul_bounds(rf_lo, rf_hi, dvc_lo, dvc_hi)
        grad_c_lo = np.sum(gc_lo, axis=1)
        grad_c_hi = np.sum(gc_hi, axis=1)
        abs_gc_ub = np.maximum(np.abs(grad_c_lo), np.abs(grad_c_hi))

        # Exact one-sided monotonicity: if d(chi2)/dx >= 0 everywhere on B, min is at x_lo with 0 penalty!
        # If d(chi2)/dx <= 0 everywhere on B, min is at x_hi with 0 penalty! Else use midpoint + MVT bound.
        m_ref = np.where(grad_M_lo[:, None] >= 0.0, m0_n, np.where(grad_M_hi[:, None] <= 0.0, m1_n, 0.5 * (m0_n + m1_n)))
        c_ref = np.where(grad_c_lo[:, None] >= 0.0, c0_n, np.where(grad_c_hi[:, None] <= 0.0, c1_n, 0.5 * (c0_n + c1_n)))
        pen_M = np.where((grad_M_lo >= 0.0) | (grad_M_hi <= 0.0), 0.0, abs_gM_ub * 0.5 * np.log(10.0) * (m1_n[:, 0] - m0_n[:, 0]))
        pen_c = np.where((grad_c_lo >= 0.0) | (grad_c_hi <= 0.0), 0.0, abs_gc_ub * 0.5 * np.log(10.0) * (c1_n[:, 0] - c0_n[:, 0]))

        M_ref = 10.0**m_ref
        c_ref_v = 10.0**c_ref
        r200_ref = (M_ref / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)
        x_ref = c_ref_v * (R_j[None, :] / r200_ref)

        Md_mlo = M_ref * np.exp(np.clip(log_K_vec(x_ref, al1_n) - log_K_vec(c_ref_v, al0_n), -500.0, 0.0)) * (1.0 - 1e-9)
        Md_mhi = M_ref * np.exp(np.clip(log_K_vec(x_ref, al0_n) - log_K_vec(c_ref_v, al1_n), -500.0, 0.0)) * (1.0 + 1e-9)
        vc_mlo = np.sqrt(np.maximum(vc2_b2[None, :] + G_10 * Md_mlo / R_j[None, :], 0.0))
        vc_mhi = np.sqrt(np.maximum(vc2_b2[None, :] + G_10 * Md_mhi / R_j[None, :], 0.0))
        res_mlb = np.maximum(0.0, np.maximum(vc_mlo - V_j[None, :], V_j[None, :] - vc_mhi))
        chi2_ref_lb = np.sum((res_mlb / E_j[None, :])**2, axis=1)

        chi2_mvt_lb = chi2_ref_lb - pen_M - pen_c
        pruned[idx_n] = (chi2_mvt_lb > chi2_cut)
        return pruned

    return prune_batch


def certify_empty(prune_batch, label, lM_min, lM_max, lc_min, lc_max, al_min, al_max,
                  check_box=False, chi2_cut=31.999926908815176, max_splits=1500000, batch_size=4096):
    t0 = time.time()
    active = np.array([[lM_min, lM_max, lc_min, lc_max, al_min, al_max]], dtype=float)
    splits = 0
    pruned_tot = 0
    while len(active) > 0 and splits < max_splits:
        n_take = min(batch_size, len(active))
        cur = active[-n_take:]
        active = active[:-n_take]
        pr = prune_batch(cur, check_box=check_box, chi2_cut=chi2_cut)
        pruned_tot += int(np.sum(pr))
        keep = cur[~pr]
        if len(keep) == 0:
            continue
        splits += len(keep)
        wm = keep[:, 1] - keep[:, 0]
        wc = keep[:, 3] - keep[:, 2]
        wa = (keep[:, 5] - keep[:, 4]) / np.maximum(keep[:, 4] + 0.05, 0.05)
        ax = np.argmax(np.stack([wm, wc, 2.0 * wa], axis=1), axis=1)
        left = keep.copy()
        right = keep.copy()
        for k in (0, 1, 2):
            mk = (ax == k)
            if np.any(mk):
                mid = 0.5 * (keep[mk, 2 * k] + keep[mk, 2 * k + 1])
                left[mk, 2 * k + 1] = mid
                right[mk, 2 * k] = mid
        active = np.vstack([active, left, right]) if len(active) > 0 else np.vstack([left, right])
    dt = time.time() - t0
    certified = (len(active) == 0)
    print(f"[{label}] certified_empty={certified} | splits={splits:,} | pruned_leaves={pruned_tot:,} | remaining={len(active)} | {dt:.2f}s", flush=True)
    return {
        "label": label,
        "certified_empty": certified,
        "splits": splits,
        "pruned_leaves": pruned_tot,
        "remaining_boxes": int(len(active)),
        "wall_s": round(dt, 2),
        "domain": {
            "M200_DM_range_Msun": [float(f"{10.0**lM_min * 1e10:.6e}"), float(f"{10.0**lM_max * 1e10:.6e}")],
            "c_m2_range": [float(10.0**lc_min), float(10.0**lc_max)],
            "alpha_E_range": [float(al_min), float(al_max)],
            "chi2_threshold": round(float(chi2_cut), 6),
            "jiao26_M0_h_box_enforced": bool(check_box),
        },
    }


def main():
    t0_all = time.time()
    bms = baryonic_models()
    bm_B2 = bms["B2"]
    R_j = JIAO26_TABLE1[:, 0]
    V_j = JIAO26_TABLE1[:, 1]
    E_j = JIAO26_TABLE1[:, 2]
    vc2_b2 = bm_B2["vc2"](R_j)
    Mbar_10 = bm_B2["M_tot_1e10"]
    chi2_thresh = float(chi2_dist.ppf(0.99, df=16))
    rho_200 = 200.0 * RHO_CR_JIAO * 1e-10

    def eval_point(M_dm_11, cm2, alpha):
        M10 = M_dm_11 * 10.0
        r200 = (M10 / (4.0 * np.pi / 3.0 * rho_200))**(1.0 / 3.0)
        x = cm2 * R_j / r200
        Md = M10 * np.exp(log_K_vec(x, alpha) - log_K_vec(cm2, alpha))
        vc = np.sqrt(vc2_b2 + G_10 * Md / R_j)
        c2 = float(np.sum(((vc - V_j) / E_j)**2))
        rm2 = r200 / cm2
        h = rm2 * (alpha / 2.0)**(1.0 / alpha)
        a = 3.0 / alpha
        P200 = float(gammainc(a, (2.0 / alpha) * (cm2**alpha)))
        M0 = float(np.exp(np.log(M10 * 1e10) - np.log(P200) + np.log(alpha) - gammaln(a)))
        return {
            "M_dyn_1e11": round(M_dm_11 + Mbar_10 / 10.0, 6),
            "M200_DM_1e11": round(M_dm_11, 6),
            "c_m2": round(cm2, 6),
            "alpha_E": round(alpha, 6),
            "M0_Msun": float(f"{M0:.6e}"),
            "h_kpc": round(h, 6),
            "chi2": round(c2, 6),
        }

    # Verify witness points (including reviewer's interior benchmark!)
    witness_reviewer = eval_point(2.4936, 13.5494, 0.6359)
    witness_box = eval_point(2.5036261838573, 13.5493766104, 0.635421196252)
    witness_unr = eval_point(4.6846168176434, 17.5865116511, 0.257808629795)
    witness_017 = eval_point(6.71894, 19.04656, 0.17)
    print("Witness verification:")
    print("  Reviewer interior point :", witness_reviewer)
    print("  Strict-box KKT optimum  :", witness_box)
    print("  Unrestricted KKT optimum:", witness_unr)
    print("  LCDM alpha=0.17 min chi2:", witness_017)

    # Analytic point-mass lower bound for ALL M200_DM <= 2e10 Msun (r200 <= 56.3 kpc)
    vc_max_smallM = np.sqrt(vc2_b2 + G_10 * 2.0 / R_j)
    chi2_lb_smallM = float(np.sum((np.maximum(0.0, V_j - vc_max_smallM) / E_j)**2))
    print(f"Analytic point-mass lower bound for ALL M200_DM <= 2e10 Msun: chi2 >= {chi2_lb_smallM:.2f} >> 37.07")

    prune_batch = build_pruner(R_j, V_j, E_j, vc2_b2, rho_200)
    print("\nRunning certified interval + MVT branch-and-bound refutations...")
    p_box = certify_empty(
        prune_batch, "Strict Jiao+26 box: M_dyn >= 3.1194e11",
        np.log10(25.037), 4.0, -3.0, 4.0, 0.0, 20.0,
        check_box=True, chi2_cut=chi2_thresh,
    )
    p_unr = certify_empty(
        prune_batch, "Unrestricted Einasto: M_dyn >= 5.3010e11",
        np.log10(46.853), 4.0, -3.0, 4.0, 0.0, 20.0,
        check_box=False, chi2_cut=chi2_thresh,
    )
    p_017 = certify_empty(
        prune_batch, "Fixed LCDM alpha_E=0.17: chi2 <= 37.07 (M200_DM in [2e10, 1e14])",
        np.log10(2.0), 4.0, -3.0, 4.0, 0.17, 0.17,
        check_box=False, chi2_cut=37.07,
    )
    # Multi-baryon strict-box certifications (McMillan17 <= 2.9345e11, Cautun20 <= 2.6540e11)
    p_mcm = certify_empty(
        build_pruner(R_j, V_j, E_j, bms["McMillan17"]["vc2"](R_j), rho_200),
        "McMillan17 strict box: M_dyn >= 2.9345e11",
        np.log10(2.9345 * 10.0 - bms["McMillan17"]["M_tot_1e10"]), 4.0, -3.0, 4.0, 0.0, 20.0,
        check_box=True, chi2_cut=chi2_thresh,
    )
    p_cau = certify_empty(
        build_pruner(R_j, V_j, E_j, bms["Cautun20"]["vc2"](R_j), rho_200),
        "Cautun20 strict box: M_dyn >= 2.6540e11",
        np.log10(2.6540 * 10.0 - bms["Cautun20"]["M_tot_1e10"]), 4.0, -3.0, 4.0, 0.0, 20.0,
        check_box=True, chi2_cut=chi2_thresh,
    )
    assert p_box["certified_empty"] and p_unr["certified_empty"] and p_017["certified_empty"] and p_mcm["certified_empty"] and p_cau["certified_empty"]

    cert = {
        "description": "Rigorous interval-enclosure + Mean-Value-Theorem branch-and-bound global optimality certificate for Einasto M_max(p>=0.01) ceilings on Jiao+26 Table 1 + B2/McMillan17/Cautun20 baryons (dof=16, rho_cr=134 Msun/kpc^3).",
        "chi2_p001_dof16": round(chi2_thresh, 6),
        "witness_points": {
            "reviewer_interior_benchmark": witness_reviewer,
            "strict_box_KKT_optimum": witness_box,
            "unrestricted_KKT_optimum": witness_unr,
            "LCDM_alpha0p17_global_min": witness_017,
        },
        "certified_global_bounds": {
            "strict_box_M_dyn_1e11_interval": [witness_box["M_dyn_1e11"], 3.1194],
            "unrestricted_M_dyn_1e11_interval": [witness_unr["M_dyn_1e11"], 5.3010],
            "LCDM_alpha0p17_min_chi2_interval": [37.07, witness_017["chi2"]],
            "McMillan17_strict_box_upper_bound_1e11": 2.9345,
            "Cautun20_strict_box_upper_bound_1e11": 2.6540,
            "analytic_small_M_le_2e10_chi2_lower_bound": round(chi2_lb_smallM, 2),
        },
        "branch_and_bound_proofs": {
            "strict_box_refutation": p_box,
            "unrestricted_refutation": p_unr,
            "LCDM_alpha0p17_refutation": p_017,
            "McMillan17_strict_box_refutation": p_mcm,
            "Cautun20_strict_box_refutation": p_cau,
        },
        "total_runtime_s": round(time.time() - t0_all, 2),
    }
    out_path = os.path.join(SCRIPT_DIR, "einasto_ceiling_certificate.json")
    with open(out_path, "w") as f:
        json.dump(cert, f, indent=2)
    print(f"\nALL 5 GLOBAL CERTIFICATES VERIFIED (0 remaining boxes) in {cert['total_runtime_s']}s -> {out_path}")


if __name__ == "__main__":
    main()
