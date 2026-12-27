#!/usr/bin/env python3
"""Empirical phase-matched constraints from public DESI1.5 (arXiv:2602.18761) matrices.

Uses the public 100-mock phase-matched DR1 ShapeFit x DR2 BAO covariance matrices from
https://github.com/dforero0896/DESI1.5 (stored locally in data/desi15/, total <6 KB).

We perform three checks:
  1. Matrix validation: symmetrize (R + R^T)/2, verify PSD, report empirical 2x2 and 4x2
     cross-correlations r(DR1_SF, DR2_BAO) and canonical correlations, plus mock sampling
     error sigma_r ~ (1-r^2)/sqrt(99) and comparison with arXiv:2606.23936 Table 4 (P+B).
  2. Exact 3-block PSD Bridging Theorem on (DR1_BAO, DR1_SF, DR2_BAO):
       Given R_{11}, R_{ss}, R_{22}, R_{1,s}, R_{s,2}, the joint covariance is PSD iff
         R_{1,2} = R_{1,s} R_{ss}^{-1} R_{s,2}
                 + (R_{11} - R_{1,s} R_{ss}^{-1} R_{1,s}^T)^{1/2} K
                   (R_{22} - R_{s,2}^T R_{ss}^{-1} R_{s,2})^{1/2},   ||K||_2 <= 1.
     We evaluate exact feasible ranges for r(q_iso^BAO1, q_iso^BAO2), r(q_ap^BAO1, q_ap^BAO2),
     and the canonical-correlation bounds on R_{1,2} as a function of the DR1 pre-vs-post-recon
     correlation rho_rec in [0.50, 0.95] (and mock bootstrap +/-1 sigma perturbations!), and test
     compatibility with: (i) independence R_{1,2}=0, (ii) alpha_1=1/3, (iii) DESI r=sqrt(N1/N2),
     (iv) exact nested Sigma_{12}=C_{2M}, and (v) DESI1.5-bridged QSO cross-release impact!
  3. Empirical DR1_SF -> DR2_BAO proxy conditional e-value (using DR1 SF data vectors from
     arXiv:2411.12021 App. A and the actual DESI1.5 100-mock cross-correlation) and exact
     QSO cross-covariance sensitivity of M_joint(1/3) and M_joint(C_2M).

Single-core execution (from the submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 analyze_desi15_psd.py
"""
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy import linalg, optimize
from scipy.special import logsumexp

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze_evalues as AE  # noqa: E402

HERE = Path(__file__).resolve().parent
D15 = HERE / "data" / "desi15"
OUT_JSON = HERE / "results_desi15_psd.json"

# Column order of DESI1.5 6x6 matrices: [q_iso^SF, q_ap^SF, dm, df, q_iso^BAO, q_ap^BAO]
# Verified against DR2 Table IV (q_iso, q_ap) stds & r(q_iso, q_ap).
BINS = [
    ("LRG1", "bao_dr2_LRG_w_rotated_shapefit_dr1_LRG_GCcomb_z0.4-0.6", 0.510, 0.510),
    ("LRG2", "bao_dr2_LRG_w_rotated_shapefit_dr1_LRG_GCcomb_z0.6-0.8", 0.706, 0.706),
    ("LRG3+ELG1", "bao_dr2_LRG+ELG_LOPnotqso_w_rotated_shapefit_dr1_LRG_GCcomb_z0.8-1.1", 0.930, 0.934),
    ("LRG3_only", "bao_dr2_LRG_w_rotated_shapefit_dr1_LRG_GCcomb_z0.8-1.1", 0.922, 0.922),
    ("ELG2", "bao_dr2_ELG_LOP_w_rotated_shapefit_dr1_ELG_LOP_GCcomb_z1.1-1.6", 1.317, 1.321),
    ("QSO", "bao_dr2_QSO_w_rotated_shapefit_dr1_QSO_GCcomb_z0.8-2.1", 1.491, 1.484),
]

# arXiv:2606.23936 (DR1 P+B SF x DR2 BAO) Table 4 values for comparison (q_iso, q_ap)
PB_2606 = {
    "LRG1": dict(r_iso=0.38, r_ap=0.15, r_ia=-0.02, r_ai=-0.03),
    "LRG2": dict(r_iso=0.48, r_ap=0.10, r_ia=0.01, r_ai=0.11),
    "LRG3_only": dict(r_iso=0.30, r_ap=0.08, r_ia=-0.08, r_ai=-0.23),
}

# DR1 ShapeFit-only posteriors from arXiv:2411.12021 Appendix A (DV/rd, DH/DM, f*sig_s8, m+n)
# Used ONLY for the proxy DR1_SF -> DR2_BAO conditional likelihood check.
DR1_SF_2411 = {
    "LRG1": dict(z=0.51, DV=12.514437, DH_DM=1.637266, var_DV=541.309833e-4, var_DH_DM=97.249820e-4, cov_VD=48.425593e-4),
    "LRG2": dict(z=0.71, DV=15.675560, DH_DM=1.165867, var_DV=762.457717e-4, var_DH_DM=36.344098e-4, cov_VD=39.781004e-4),
    "LRG3_only": dict(z=0.92, DV=19.676985, DH_DM=0.844996, var_DV=847.499793e-4, var_DH_DM=16.251088e-4, cov_VD=26.038900e-4),
    "ELG2": dict(z=1.32, DV=23.861806, DH_DM=0.470709, var_DV=2342.506886e-4, var_DH_DM=10.309303e-4, cov_VD=26.159601e-4),
    "QSO": dict(z=1.49, DV=25.708520, DH_DM=0.426508, var_DV=3013.788566e-4, var_DH_DM=5.845806e-4, cov_VD=-2.205101e-4),
}


def load_sym_corr(prefix, key):
    m = np.load(D15 / f"{prefix}_{key}.npy")
    d = np.sqrt(np.diag(m))
    r = m / np.outer(d, d)
    asym = float(np.max(np.abs(r - r.T)))
    rs = 0.5 * (r + r.T)
    np.fill_diagonal(rs, 1.0)
    return rs, d, asym


def dm_dh_to_q_jac(dm, dh):
    """Jacobian d(ln q_iso, ln q_ap) / d(DM/rd, DH/rd)."""
    # q_iso propto (DM^2 DH)^{1/3}, q_ap propto DH / DM
    return np.array([
        [2.0 / (3.0 * dm), 1.0 / (3.0 * dh)],
        [-1.0 / dm, 1.0 / dh],
    ])


def psd_bridge_bounds(R11, Rss, R22, R1s, Rs2):
    """Exact 3-block Schur complement bridge: returns center M0, left L, right W
    such that R12 = M0 + L K W with ||K||_2 <= 1 iff [[R11,R1s,R12],[.,Rss,Rs2],[.,.,R22]] >= 0.
    Also returns exact entrywise min/max intervals and whether specific candidate R12 are feasible."""
    Rss_inv = linalg.inv(Rss)
    M0 = R1s @ Rss_inv @ Rs2
    S1 = 0.5 * ((R11 - R1s @ Rss_inv @ R1s.T) + (R11 - R1s @ Rss_inv @ R1s.T).T)
    S2 = 0.5 * ((R22 - Rs2.T @ Rss_inv @ Rs2) + (R22 - Rs2.T @ Rss_inv @ Rs2).T)
    ev1 = float(linalg.eigvalsh(S1).min())
    ev2 = float(linalg.eigvalsh(S2).min())
    if ev1 < -1e-12 or ev2 < -1e-12:
        return dict(feasible_base=False, ev1=ev1, ev2=ev2)
    L = linalg.sqrtm(np.maximum(S1, 0.0) if S1.shape == (1, 1) else _psd_clip(S1)).real
    W = linalg.sqrtm(np.maximum(S2, 0.0) if S2.shape == (1, 1) else _psd_clip(S2)).real
    # Entrywise max |e_i^T L K W e_j| over ||K||_2 <= 1 equals ||L e_i||_2 * ||W^T e_j||_2!
    r1 = linalg.norm(L, axis=1)
    r2 = linalg.norm(W, axis=0)
    rad = np.outer(r1, r2)
    return dict(
        feasible_base=True,
        ev1=ev1,
        ev2=ev2,
        M0=M0,
        L=L,
        W=W,
        R12_min=M0 - rad,
        R12_max=M0 + rad,
        rad=rad,
    )


def _psd_clip(M):
    w, v = linalg.eigh(0.5 * (M + M.T))
    return (v * np.maximum(w, 0.0)[None, :]) @ v.T


def check_candidate_norm(R12_cand, bridge):
    """Compute ||K||_2 = ||L^{-1} (R12 - M0) W^{-1}||_2 (<= 1 means PSD-feasible!)."""
    if not bridge["feasible_base"]:
        return float("inf")
    L_pinv = linalg.pinv(bridge["L"], rtol=1e-10)
    W_pinv = linalg.pinv(bridge["W"], rtol=1e-10)
    K = L_pinv @ (R12_cand - bridge["M0"]) @ W_pinv
    return float(linalg.svdvals(K).max())


def check_whitened_radius(R11, R22, bridge):
    """Also return max ||R11^{-1/2} R12 R22^{-1/2}||_2 over K (for canonical-cap comparison)."""
    iR1 = linalg.inv(linalg.sqrtm(R11).real)
    iR2 = linalg.inv(linalg.sqrtm(R22).real)
    M0w = iR1 @ bridge["M0"] @ iR2
    Lw = iR1 @ bridge["L"]
    Ww = bridge["W"] @ iR2
    # Upper bound by triangle inequality: ||M0w||_2 + ||Lw||_2 * ||Ww||_2
    # Lower bound by choosing K = 0 or aligned with M0w:
    ub = float(linalg.svdvals(M0w).max() + linalg.svdvals(Lw).max() * linalg.svdvals(Ww).max())
    center_sv = float(linalg.svdvals(M0w).max())
    # Minimum possible ||M0w + Lw K Ww||_2 via exact small grid/optimization for 2x2
    def obj(x):
        K = x.reshape(Lw.shape[1], Ww.shape[0])
        sv = linalg.svdvals(K).max()
        if sv > 1.0:
            return 10.0 + (sv - 1.0)
        return float(linalg.svdvals(M0w + Lw @ K @ Ww).max())
    # Simple check if 0 is feasible
    zero_norm = check_candidate_norm(np.zeros_like(bridge["M0"]), bridge)
    lb = 0.0 if zero_norm <= 1.0 else None
    if lb is None:
        # Optimize K with SVD projection
        rng = np.random.default_rng(7)
        best = center_sv
        for _ in range(40):
            K = rng.standard_normal((Lw.shape[1], Ww.shape[0]))
            s = linalg.svdvals(K).max()
            if s > 1.0:
                K /= s
            val = float(linalg.svdvals(M0w + Lw @ K @ Ww).max())
            if val < best:
                best = val
        # Refine with SLSQP on K (constraint 1 - ||K||_2 >= 0)
        cons = [{"type": "ineq", "fun": lambda x: 1.0 - float(linalg.svdvals(x.reshape(Lw.shape[1], Ww.shape[0])).max())}]
        res = optimize.minimize(
            lambda x: float(linalg.svdvals(M0w + Lw @ x.reshape(Lw.shape[1], Ww.shape[0]) @ Ww).max()),
            np.zeros(Lw.shape[1] * Ww.shape[0]),
            method="SLSQP", constraints=cons, options=dict(maxiter=200),
        )
        lb = float(min(best, res.fun if res.success else best))
    return dict(center_canon_max=center_sv, canon_min_lb=lb, canon_max_ub=min(1.0, ub), zero_K_norm=zero_norm)


def main():
    t0 = time.time()
    z1, d1, q1, C1 = AE.load_bao("dr1")
    z2, d2, q2, C2 = AE.load_bao("dr2")
    ev = AE.JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, 0.6766, 0.3111, 147.05, n_grid=30)

    # 1. Validate all DESI1.5 matrices
    matrices = {}
    print("=== DESI1.5 (100 phase-matched EZmocks: DR1 SF x DR2 BAO) ===")
    for name, key, z1b, z2b in BINS:
        r_chain, std_chain, asym_c = load_sym_corr("covariance_mocks_w_chain_blockdiag", key)
        r_mock, std_mock, asym_m = load_sym_corr("covariance_mocks_scaledby_chains", key)
        ev_c = float(linalg.eigvalsh(r_chain).min())
        ev_m = float(linalg.eigvalsh(r_mock).min())
        R_s2 = r_mock[:4, 4:]  # (4, 2) cross-correlation block (same in both files!)
        R_q2 = r_mock[:2, 4:]  # (2, 2) (q_iso, q_ap)^SF x (q_iso, q_ap)^BAO
        R_ss2 = r_mock[:2, :2]
        R_22 = r_chain[4:, 4:]
        i1 = linalg.inv(linalg.sqrtm(R_ss2).real)
        i2 = linalg.inv(linalg.sqrtm(R_22).real)
        sv_22 = linalg.svdvals(i1 @ R_q2 @ i2)
        i1_4 = linalg.inv(linalg.sqrtm(r_mock[:4, :4]).real)
        sv_42 = linalg.svdvals(i1_4 @ R_s2 @ i2)

        # Compare r_mock[:4, 4:] vs r_chain[:4, 4:]
        cross_diff = float(np.max(np.abs(r_mock[:4, 4:] - r_chain[:4, 4:])))
        print(f"{name:10s} | asym={asym_m:.4f} ev_min(chain)={ev_c:.4f} ev_min(mock)={ev_m:.4f} cross_diff={cross_diff:.1e} | "
              f"r(q_iso)={R_q2[0,0]:+.3f} r(q_ap)={R_q2[1,1]:+.3f} r(ia)={R_q2[0,1]:+.3f} r(ai)={R_q2[1,0]:+.3f} | "
              f"canon2={np.round(sv_22,3)} canon4={np.round(sv_42,3)}")
        matrices[name] = dict(
            asym=asym_m,
            ev_min_chain=ev_c,
            ev_min_mock=ev_m,
            std_chain=std_chain.tolist(),
            R_s2_4x2=R_s2.tolist(),
            R_q2_2x2=R_q2.tolist(),
            R_ss_4x4=r_mock[:4, :4].tolist(),
            R_22_2x2=R_22.tolist(),
            canon_corrs_2x2=sv_22.tolist(),
            canon_corrs_4x2=sv_42.tolist(),
            pb_2606_comparison=PB_2606.get(name),
            approx_1sig_r_err=(1.0 - R_q2**2) / math.sqrt(99.0),
        )
        matrices[name]["approx_1sig_r_err"] = matrices[name]["approx_1sig_r_err"].tolist()

    # 2. Exact 3-block PSD Bridging Theorem for LRG1, LRG2, LRG3+ELG1, ELG2, QSO
    # Map DR1/DR2 (DM, DH) released covariances into (q_iso, q_ap) basis!
    dr1_q_blocks = {}
    dr2_q_blocks = {}
    for name, i1, i2 in [("LRG1", 1, 3), ("LRG2", 3, 5), ("LRG3+ELG1", 5, 7), ("ELG2", 7, 9)]:
        # DR1 (DM, DH) at i1:i1+2; DR2 (DM, DH) at i2-2:i2 -> careful! Check indices explicitly:
        idx1 = [k for k, (z, q) in enumerate(zip(z1, q1)) if abs(z - {"LRG1":0.51,"LRG2":0.706,"LRG3+ELG1":0.93,"ELG2":1.317}[name]) < 0.01]
        idx2 = [k for k, (z, q) in enumerate(zip(z2, q2)) if abs(z - {"LRG1":0.51,"LRG2":0.706,"LRG3+ELG1":0.934,"ELG2":1.321}[name]) < 0.01]
        J1 = dm_dh_to_q_jac(d1[idx1[0]], d1[idx1[1]])
        J2 = dm_dh_to_q_jac(d2[idx2[0]], d2[idx2[1]])
        C1q = J1 @ C1[np.ix_(idx1, idx1)] @ J1.T
        C2q = J2 @ C2[np.ix_(idx2, idx2)] @ J2.T
        dr1_q_blocks[name] = (C1q, idx1)
        dr2_q_blocks[name] = (C2q, idx2)

    bridge_results = {}
    print("\n=== 3-BLOCK PSD BRIDGING THEOREM: (DR1_BAO, DR1_SF, DR2_BAO) ===")
    for name in ("LRG1", "LRG2", "LRG3+ELG1", "ELG2"):
        C1q, idx1 = dr1_q_blocks[name]
        C2q, idx2 = dr2_q_blocks[name]
        s1q = np.sqrt(np.diag(C1q))
        s2q = np.sqrt(np.diag(C2q))
        R11 = C1q / np.outer(s1q, s1q)
        R22 = C2q / np.outer(s2q, s2q)
        Rss = np.array(matrices[name]["R_ss_4x4"])[:2, :2]
        Rs2 = np.array(matrices[name]["R_q2_2x2"])
        # Candidate DR1-DR2 cross-correlations in (q_iso, q_ap) basis:
        J1 = dm_dh_to_q_jac(d1[idx1[0]], d1[idx1[1]])
        J2 = dm_dh_to_q_jac(d2[idx2[0]], d2[idx2[1]])
        S12_13 = J1 @ (C1[np.ix_(idx1, idx1)] / 3.0) @ J2.T
        R12_13 = S12_13 / np.outer(s1q, s2q)
        S12_nest = J1 @ C2[np.ix_(idx2, idx2)] @ J2.T
        R12_nest = S12_nest / np.outer(s1q, s2q)
        rho_d = float(math.sqrt(AE.N_TRACERS[round(float(z2[idx2[0]]), 3)][0] / AE.N_TRACERS[round(float(z2[idx2[0]]), 3)][1]))
        R12_desi = rho_d * (linalg.sqrtm(R11).real @ linalg.sqrtm(R22).real)
        R12_desi = 0.5 * (R12_desi + R12_desi.T)

        rows = []
        # Test pre-vs-post-recon correlation rho_rec in [0.5, 0.95] assuming R1s = rho_rec * R11^{1/2} Rss^{1/2}
        # (symmetrized whitened correlation rho_rec * I_2!)
        R11_sq = linalg.sqrtm(R11).real
        Rss_sq = linalg.sqrtm(Rss).real
        for rho_rec in (0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95):
            R1s = rho_rec * (R11_sq @ Rss_sq)
            br = psd_bridge_bounds(R11, Rss, R22, R1s, Rs2)
            # Also check 4-param bridge (dm, df uncorrelated with DR1_BAO given q_iso^SF, q_ap^SF? Wait: use exact 4x4 Rss!)
            if not br["feasible_base"]:
                continue
            wr = check_whitened_radius(R11, R22, br)
            row = dict(
                rho_rec=rho_rec,
                r_iso_interval=[float(br["R12_min"][0, 0]), float(br["R12_max"][0, 0])],
                r_ap_interval=[float(br["R12_min"][1, 1]), float(br["R12_max"][1, 1])],
                zero_feasible=bool(wr["zero_K_norm"] <= 1.0),
                zero_K_norm=wr["zero_K_norm"],
                alpha_1_3_K_norm=check_candidate_norm(R12_13, br),
                nested_C2_K_norm=check_candidate_norm(R12_nest, br),
                desi_rho_K_norm=check_candidate_norm(R12_desi, br),
                canon_max_ub=wr["canon_max_ub"],
                canon_center=wr["center_canon_max"],
            )
            rows.append(row)
        # Also test full 4-parameter Rss conditioning at rho_rec = 0.80 (using R1s = [rho_rec*I, 0] in whitened coords!)
        Rss4 = np.array(matrices[name]["R_ss_4x4"])
        Rs2_4 = np.array(matrices[name]["R_s2_4x2"])
        # Note: if DR1_BAO depends on (dm, df) only through (q_iso^SF, q_ap^SF), i.e., partial corr = 0,
        # then R1s_4 = R1s_2 @ Rss[:2, :] @ Rss4^{-1} ... wait: R1s_4 = Cov(u1, s4) = R1s_2 @ Rss2^{-1} @ Rss4[:2, :]!
        R1s_2_80 = 0.80 * (R11_sq @ Rss_sq)
        R1s_4_80 = R1s_2_80 @ linalg.inv(Rss) @ Rss4[:2, :]
        br4 = psd_bridge_bounds(R11, Rss4, R22, R1s_4_80, Rs2_4)
        row4 = None
        if br4["feasible_base"]:
            wr4 = check_whitened_radius(R11, R22, br4)
            row4 = dict(
                r_iso_interval=[float(br4["R12_min"][0, 0]), float(br4["R12_max"][0, 0])],
                r_ap_interval=[float(br4["R12_min"][1, 1]), float(br4["R12_max"][1, 1])],
                zero_feasible=bool(wr4["zero_K_norm"] <= 1.0),
                zero_K_norm=wr4["zero_K_norm"],
                alpha_1_3_K_norm=check_candidate_norm(R12_13, br4),
                nested_C2_K_norm=check_candidate_norm(R12_nest, br4),
                desi_rho_K_norm=check_candidate_norm(R12_desi, br4),
                canon_max_ub=wr4["canon_max_ub"],
            )
        bridge_results[name] = dict(rho_desi=rho_d, by_rho_rec_2x2=rows, full_4x4_at_rho_rec_0p80=row4)
        r80 = [r for r in rows if r["rho_rec"] == 0.80][0]
        r90 = [r for r in rows if r["rho_rec"] == 0.90][0]
        print(f"{name:10s} | rho_rec=0.80: r_iso in [{r80['r_iso_interval'][0]:+.3f},{r80['r_iso_interval'][1]:+.3f}], "
              f"r_ap in [{r80['r_ap_interval'][0]:+.3f},{r80['r_ap_interval'][1]:+.3f}], K0={r80['zero_K_norm']:.2f}, "
              f"K(1/3)={r80['alpha_1_3_K_norm']:.2f}, K(nest)={r80['nested_C2_K_norm']:.2f}")
        print(f"           | rho_rec=0.90: r_iso in [{r90['r_iso_interval'][0]:+.3f},{r90['r_iso_interval'][1]:+.3f}], "
              f"r_ap in [{r90['r_ap_interval'][0]:+.3f},{r90['r_ap_interval'][1]:+.3f}], K0={r90['zero_K_norm']:.2f}, "
              f"K(1/3)={r90['alpha_1_3_K_norm']:.2f}, K(nest)={r90['nested_C2_K_norm']:.2f}")
        if row4:
            print(f"           | 4-param @0.8: r_iso in [{row4['r_iso_interval'][0]:+.3f},{row4['r_iso_interval'][1]:+.3f}], "
                  f"r_ap in [{row4['r_ap_interval'][0]:+.3f},{row4['r_ap_interval'][1]:+.3f}], K0={row4['zero_K_norm']:.2f}")

    # 3. Also evaluate 2x2 PSD bridge using 2606.23936 (P+B) LRG1, LRG2, LRG3 values (with mock +-1sigma!)
    pb_bridge = {}
    print("\n=== CHECK USING 2606.23936 (P+B) LRG2 CROSS-CORR r_iso = 0.48 (+-0.095) ===")
    for name, src_key in [("LRG1", "LRG1"), ("LRG2", "LRG2")]:
        C1q, idx1 = dr1_q_blocks[name]
        C2q, idx2 = dr2_q_blocks[name]
        s1q = np.sqrt(np.diag(C1q)); s2q = np.sqrt(np.diag(C2q))
        R11 = C1q / np.outer(s1q, s1q); R22 = C2q / np.outer(s2q, s2q)
        pb = PB_2606[src_key]
        r_iso_pb = pb["r_iso"]
        # Scalar 1D Cauchy-Schwarz check for r_iso given rho_rec = 0.75, 0.85, 0.90:
        pb_rows = []
        for rho_rec in (0.75, 0.80, 0.85, 0.90):
            lo = rho_rec * r_iso_pb - math.sqrt((1.0 - rho_rec**2) * (1.0 - r_iso_pb**2))
            hi = rho_rec * r_iso_pb + math.sqrt((1.0 - rho_rec**2) * (1.0 - r_iso_pb**2))
            pb_rows.append(dict(rho_rec=rho_rec, r_iso_min=lo, r_iso_max=hi, excludes_zero=bool(lo > 0)))
        pb_bridge[name] = dict(r_iso_pb=r_iso_pb, bounds=pb_rows)
        print(f"  {name} (r_iso_PB={r_iso_pb}): " + ", ".join(
            f"rho_rec={x['rho_rec']}: [{x['r_iso_min']:+.3f},{x['r_iso_max']:+.3f}]" for x in pb_rows
        ))

    # 4. QSO unmatched cross-release sensitivity!
    # DR1 QSO is index 9 (DV_over_rs, z=1.491); DR2 QSO is indices [9, 10] (DM, DH at z=1.484).
    # In DESI1.5 QSO: r(q_iso^SF, q_iso^BAO) = +0.092, r(q_iso^SF, q_ap^BAO) = +0.045.
    # Remember DV/rd propto q_iso! So Corr(DV1, (q_iso2, q_ap2)) = rho_rec * [0.092, 0.045] (approx),
    # and we can also scan r(DV1, DV2) directly across [0.0, 0.76] (DESI's sqrt(856652/1461588) = 0.766!)
    # and compare M_joint(1/3) and M_joint(C2M) WITH vs WITHOUT QSO cross-covariance!
    qso_n_ratio = math.sqrt(856652.0 / 1461588.0)  # DESI DR1/DR2 QSO tracer count ratio!
    idx_q1 = 9
    idx_q2 = [9, 10]
    J_q2 = dm_dh_to_q_jac(d2[9], d2[10])
    C2q_qso = J_q2 @ C2[np.ix_(idx_q2, idx_q2)] @ J_q2.T
    s1_qso = math.sqrt(C1[idx_q1, idx_q1]) / d1[idx_q1]  # sigma(ln DV1)
    s2_qso = np.sqrt(np.diag(C2q_qso))  # sigma(ln q_iso2, ln q_ap2)
    r_qso_d15 = np.array(matrices["QSO"]["R_q2_2x2"])[0, :]  # [r(q_iso1, q_iso2), r(q_iso1, q_ap2)]

    def eval_with_qso_cov(S12_m, cov_dv1_dm2_dh2):
        """Full 12x13 joint likelihood including DR1-QSO x DR2-QSO cross-covariance!"""
        S12_full = np.zeros((len(d1), len(d2)))
        S12_full[np.ix_(ev.m1, ev.m2)] = S12_m
        S12_full[idx_q1, idx_q2] = cov_dv1_dm2_dh2
        B = S12_full.T @ ev.C1inv  # (13, 12)
        Sc = C2 - S12_full.T @ ev.C1inv @ S12_full
        Sc = 0.5 * (Sc + Sc.T)
        ev_min = float(linalg.eigvalsh(Sc).min())
        if ev_min <= 1e-13:
            return None, ev_min
        Qc = linalg.inv(Sc)
        r = ev.e2 - B @ ev.e1
        Dc = ev.D2 - ev.D1 @ B.T
        Ac = Dc @ Qc
        L = ev.L1 + Ac @ r - 0.5 * np.einsum("gi,gi->g", Ac, Dc)
        return float(math.exp(AE.log_mix(L, ev.lw))), ev_min

    # Convert Corr(ln DV1, (ln q_iso2, ln q_ap2)) -> Cov(DV1, (DM2, DH2)):
    J_q2_inv = linalg.inv(J_q2)
    qso_sens = []
    print("\n=== QSO CROSS-COVARIANCE SENSITIVITY (DR1 DV x DR2 DM,DH) ===")
    for label, r_vec in [
        ("zero (2607.28918 assumption)", np.array([0.0, 0.0])),
        ("DESI1.5 raw (rho_rec=1.0)", r_qso_d15),
        ("DESI1.5 x 0.85", 0.85 * r_qso_d15),
        ("DESI sqrt(N1/N2) on q_iso", np.array([qso_n_ratio, 0.0])),
        ("nested min(1, s2/s1) on q_iso", np.array([min(0.99, s2_qso[0] / s1_qso), 0.0])),
        ("alpha=1/3 on DV", np.array([(1.0 / 3.0) * (s1_qso / s2_qso[0]), 0.0])),
        ("worst r_iso=-0.3", np.array([-0.3, 0.0])),
        ("high r_iso=0.5", np.array([0.5, 0.0])),
    ]:
        cov_q = (s1_qso * d1[idx_q1]) * (J_q2_inv @ (r_vec * s2_qso))
        M_13, ev_13 = eval_with_qso_cov(ev.C1M / 3.0, cov_q)
        M_nest, ev_n = eval_with_qso_cov(ev.C2M, cov_q)
        row = dict(label=label, r_dv1_q2=r_vec.tolist(), M_1f_1_3=M_13, ev_min_13=ev_13,
                   M_nested_C2M=M_nest, ev_min_nest=ev_n)
        qso_sens.append(row)
        print(f"  {label:32s} | r={np.round(r_vec,3)} | M(1/3)={M_13} (ev={ev_13:.2e}) | M(C2M)={M_nest}")

    # Also test DESI1.5 QSO impact across all 4 Planck columns!
    qso_by_bg = {}
    for bkey, desc, h, om, rd in AE.BACKGROUNDS:
        evb = AE.JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd, n_grid=30)
        def eqb(S12_m, cov_q):
            S12_full = np.zeros((len(d1), len(d2)))
            S12_full[np.ix_(evb.m1, evb.m2)] = S12_m
            S12_full[idx_q1, idx_q2] = cov_q
            B = S12_full.T @ evb.C1inv
            Sc = 0.5 * ((C2 - S12_full.T @ evb.C1inv @ S12_full) + (C2 - S12_full.T @ evb.C1inv @ S12_full).T)
            Qc = linalg.inv(Sc)
            r = evb.e2 - B @ evb.e1
            Dc = evb.D2 - evb.D1 @ B.T
            Ac = Dc @ Qc
            return float(math.exp(AE.log_mix(evb.L1 + Ac @ r - 0.5 * np.einsum("gi,gi->g", Ac, Dc), evb.lw)))
        cov_0 = np.zeros(2)
        cov_desi = (s1_qso * d1[idx_q1]) * (J_q2_inv @ (np.array([qso_n_ratio, 0.0]) * s2_qso))
        cov_d15 = (s1_qso * d1[idx_q1]) * (J_q2_inv @ (r_qso_d15 * s2_qso))
        qso_by_bg[bkey] = dict(
            M13_zero=eqb(evb.C1M / 3.0, cov_0),
            M13_desi_qso=eqb(evb.C1M / 3.0, cov_desi),
            M13_d15_qso=eqb(evb.C1M / 3.0, cov_d15),
            Mnest_zero=eqb(evb.C2M, cov_0),
            Mnest_desi_qso=eqb(evb.C2M, cov_desi),
            Mnest_d15_qso=eqb(evb.C2M, cov_d15),
        )

    # 5. Proxy empirical DR1_SF -> DR2_BAO conditional e-value (using real DESI1.5 cross-corr!)
    # Note: strictly a proxy check (DR1_SF is pre-recon P(k) BAO, NOT DR1 post-recon BAO!),
    # evaluated on the 5 galaxy/QSO bins present in DESI1.5: LRG1, LRG2, LRG3_only->LRG3+ELG1, ELG2, QSO.
    # For DR1_SF, convert (DV/rd, DH/DM) -> (ln q_iso, ln q_ap) using q_iso propto DV, q_ap propto DH/DM.
    # Check baseline background (a):
    proxy_bins = [
        ("LRG1", 0.510, [1, 2]),
        ("LRG2", 0.706, [3, 4]),
        ("LRG3+ELG1", 0.934, [5, 6]),  # DR1 LRG3 SF vs DR2 LRG3+ELG1 BAO
        ("ELG2", 1.321, [7, 8]),
        ("QSO", 1.484, [9, 10]),
    ]
    sf_keys = {"LRG1": "LRG1", "LRG2": "LRG2", "LRG3+ELG1": "LRG3_only", "ELG2": "ELG2", "QSO": "QSO"}
    # Build 10-dim DR1_SF vector and 10-dim DR2_BAO vector in (ln q_iso, ln q_ap) space (relative to LCDM at z_eff):
    mu1_sf0 = []
    d1_sf = []
    C_sf_10 = np.zeros((10, 10))
    d2_b = []
    mu2_b0 = []
    D1_sf = np.zeros((ev.G, 10))
    D2_b = np.zeros((ev.G, 10))
    C_b_10 = np.zeros((10, 10))
    C_sb_10 = np.zeros((10, 10))
    C_sb_10_zero = np.zeros((10, 10))

    for bi, (bname, z2v, idx2) in enumerate(proxy_bins):
        sf = DR1_SF_2411[sf_keys[bname]]
        z1v = sf["z"]
        # LCDM and grid predictions for (DV/rd, DH/DM) at z1v:
        mu1_dv = AE.predict_bao_matrix([z1v], ["DV_over_rs"], ev.w0, ev.wa, ev.h, ev.om, ev.rd)[:, 0]
        mu1_dm = AE.predict_bao_matrix([z1v], ["DM_over_rs"], ev.w0, ev.wa, ev.h, ev.om, ev.rd)[:, 0]
        mu1_dh = AE.predict_bao_matrix([z1v], ["DH_over_rs"], ev.w0, ev.wa, ev.h, ev.om, ev.rd)[:, 0]
        mu1_0_dv = float(AE.predict_bao_matrix([z1v], ["DV_over_rs"], np.array([-1.0]), np.array([0.0]), ev.h, ev.om, ev.rd)[0, 0])
        mu1_0_dm = float(AE.predict_bao_matrix([z1v], ["DM_over_rs"], np.array([-1.0]), np.array([0.0]), ev.h, ev.om, ev.rd)[0, 0])
        mu1_0_dh = float(AE.predict_bao_matrix([z1v], ["DH_over_rs"], np.array([-1.0]), np.array([0.0]), ev.h, ev.om, ev.rd)[0, 0])
        mu1_0_rat = mu1_0_dh / mu1_0_dm

        # Convert to (ln(DV/DV0), ln((DH/DM)/(DH/DM)_0))
        sl = slice(2 * bi, 2 * bi + 2)
        d1_sf.extend([math.log(sf["DV"] / mu1_0_dv), math.log(sf["DH_DM"] / mu1_0_rat)])
        D1_sf[:, 2 * bi] = np.log(mu1_dv / mu1_0_dv)
        D1_sf[:, 2 * bi + 1] = np.log((mu1_dh / mu1_dm) / mu1_0_rat)
        C_sf_block = np.array([
            [sf["var_DV"] / sf["DV"]**2, sf["cov_VD"] / (sf["DV"] * sf["DH_DM"])],
            [sf["cov_VD"] / (sf["DV"] * sf["DH_DM"]), sf["var_DH_DM"] / sf["DH_DM"]**2],
        ])
        C_sf_10[sl, sl] = C_sf_block

        # DR2 BAO (DM, DH) -> (ln q_iso, ln q_ap)
        mu2_0_dm = float(AE.predict_bao_matrix([z2v], ["DM_over_rs"], np.array([-1.0]), np.array([0.0]), ev.h, ev.om, ev.rd)[0, 0])
        mu2_0_dh = float(AE.predict_bao_matrix([z2v], ["DH_over_rs"], np.array([-1.0]), np.array([0.0]), ev.h, ev.om, ev.rd)[0, 0])
        mu2_dm = AE.predict_bao_matrix([z2v], ["DM_over_rs"], ev.w0, ev.wa, ev.h, ev.om, ev.rd)[:, 0]
        mu2_dh = AE.predict_bao_matrix([z2v], ["DH_over_rs"], ev.w0, ev.wa, ev.h, ev.om, ev.rd)[:, 0]
        d2_iso = math.log((d2[idx2[0]] / mu2_0_dm)**(2/3) * (d2[idx2[1]] / mu2_0_dh)**(1/3))
        d2_ap = math.log((d2[idx2[1]] / mu2_0_dh) / (d2[idx2[0]] / mu2_0_dm))
        d2_b.extend([d2_iso, d2_ap])
        D2_b[:, 2 * bi] = (2/3) * np.log(mu2_dm / mu2_0_dm) + (1/3) * np.log(mu2_dh / mu2_0_dh)
        D2_b[:, 2 * bi + 1] = np.log(mu2_dh / mu2_0_dh) - np.log(mu2_dm / mu2_0_dm)
        J2 = dm_dh_to_q_jac(d2[idx2[0]], d2[idx2[1]])
        C_b_block = J2 @ C2[np.ix_(idx2, idx2)] @ J2.T
        C_b_10[sl, sl] = C_b_block

        # Cross block using DESI1.5 empirical 2x2 correlation!
        R_q2 = np.array(matrices[bname]["R_q2_2x2"])
        s_sf = np.sqrt(np.diag(C_sf_block))
        s_b = np.sqrt(np.diag(C_b_block))
        C_sb_10[sl, sl] = np.outer(s_sf, s_b) * R_q2

    d1_sf = np.array(d1_sf)
    d2_b = np.array(d2_b)

    def eval_sf_bao_joint(Csb):
        B = Csb.T @ linalg.inv(C_sf_10)
        Sc = 0.5 * ((C_b_10 - Csb.T @ linalg.inv(C_sf_10) @ Csb) + (C_b_10 - Csb.T @ linalg.inv(C_sf_10) @ Csb).T)
        ev_m = float(linalg.eigvalsh(Sc).min())
        if ev_m <= 1e-14:
            return None, None, ev_m
        A1 = D1_sf @ linalg.inv(C_sf_10)
        L1 = A1 @ d1_sf - 0.5 * np.einsum("gi,gi->g", A1, D1_sf)
        r = d2_b - B @ d1_sf
        Dc = D2_b - D1_sf @ B.T
        Ac = Dc @ linalg.inv(Sc)
        L2c = Ac @ r - 0.5 * np.einsum("gi,gi->g", Ac, Dc)
        return float(math.exp(AE.log_mix(L1, ev.lw))), float(math.exp(AE.log_mix(L1 + L2c, ev.lw))), ev_m

    M_sf_only, M_sf_b_emp, ev_emp = eval_sf_bao_joint(C_sb_10)
    _, M_sf_b_indep, _ = eval_sf_bao_joint(C_sb_10_zero)
    # Monte Carlo over +-1sigma mock sampling error on R_q2 (sigma_r = (1-r^2)/sqrt(99), 500 draws, PSD-filtered)
    rng = np.random.default_rng(2026)
    mc_vals = []
    for _ in range(500):
        Csb_mc = np.zeros((10, 10))
        ok = True
        for bi, (bname, _, _) in enumerate(proxy_bins):
            sl = slice(2 * bi, 2 * bi + 2)
            R0 = np.array(matrices[bname]["R_q2_2x2"])
            sig_r = (1.0 - R0**2) / math.sqrt(99.0)
            Rp = R0 + rng.normal(0.0, sig_r)
            s_sf = np.sqrt(np.diag(C_sf_10[sl, sl]))
            s_b = np.sqrt(np.diag(C_b_10[sl, sl]))
            Csb_mc[sl, sl] = np.outer(s_sf, s_b) * Rp
        _, mv, evm = eval_sf_bao_joint(Csb_mc)
        if mv is not None and evm > 1e-10:
            mc_vals.append(mv)
    mc_arr = np.array(mc_vals)
    # Also DR2 BAO alone on these same 5 bins:
    A2_5 = D2_b @ linalg.inv(C_b_10)
    M_b5_only = float(math.exp(AE.log_mix(A2_5 @ d2_b - 0.5 * np.einsum("gi,gi->g", A2_5, D2_b), ev.lw)))

    proxy = dict(
        note="Proxy check using DR1 pre-recon ShapeFit (arXiv:2411.12021 App. A) + DR2 post-recon BAO on 5 matched bins (LRG1, LRG2, LRG3->LRG3+ELG1, ELG2, QSO); BGS and Lya omitted.",
        M_DR1_SF_5bins=M_sf_only,
        M_DR2_BAO_5bins=M_b5_only,
        M_joint_indep_5bins=M_sf_b_indep,
        M_joint_DESI15_empirical_5bins=M_sf_b_emp,
        sc_min_eig=ev_emp,
        mock_sampling_mc_n=int(len(mc_arr)),
        mock_sampling_quantiles=dict(
            p05=float(np.percentile(mc_arr, 5)),
            p16=float(np.percentile(mc_arr, 16)),
            p50=float(np.percentile(mc_arr, 50)),
            p84=float(np.percentile(mc_arr, 84)),
            p95=float(np.percentile(mc_arr, 95)),
        ),
    )
    print("\n=== PROXY DR1_SF -> DR2_BAO (5 bins, baseline Planck a) ===")
    print(json.dumps(proxy, indent=2))

    # 6. Exact empirical-matrix-based M_joint sensitivity across ALL 4 Planck columns (proxy 5 bins)
    proxy_by_bg = {}
    for bkey, desc, h, om, rd in AE.BACKGROUNDS:
        evb = AE.JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, h, om, rd, n_grid=30)
        d1s, d2b = [], []
        D1s, D2b = np.zeros((evb.G, 10)), np.zeros((evb.G, 10))
        for bi, (bname, z2v, idx2) in enumerate(proxy_bins):
            sf = DR1_SF_2411[sf_keys[bname]]
            z1v = sf["z"]
            mu1_dv = AE.predict_bao_matrix([z1v], ["DV_over_rs"], evb.w0, evb.wa, h, om, rd)[:, 0]
            mu1_dm = AE.predict_bao_matrix([z1v], ["DM_over_rs"], evb.w0, evb.wa, h, om, rd)[:, 0]
            mu1_dh = AE.predict_bao_matrix([z1v], ["DH_over_rs"], evb.w0, evb.wa, h, om, rd)[:, 0]
            m10v = float(AE.predict_bao_matrix([z1v], ["DV_over_rs"], np.array([-1.0]), np.array([0.0]), h, om, rd)[0, 0])
            m10m = float(AE.predict_bao_matrix([z1v], ["DM_over_rs"], np.array([-1.0]), np.array([0.0]), h, om, rd)[0, 0])
            m10h = float(AE.predict_bao_matrix([z1v], ["DH_over_rs"], np.array([-1.0]), np.array([0.0]), h, om, rd)[0, 0])
            m10r = m10h / m10m
            d1s.extend([math.log(sf["DV"] / m10v), math.log(sf["DH_DM"] / m10r)])
            D1s[:, 2*bi] = np.log(mu1_dv / m10v)
            D1s[:, 2*bi+1] = np.log((mu1_dh / mu1_dm) / m10r)
            m20m = float(AE.predict_bao_matrix([z2v], ["DM_over_rs"], np.array([-1.0]), np.array([0.0]), h, om, rd)[0, 0])
            m20h = float(AE.predict_bao_matrix([z2v], ["DH_over_rs"], np.array([-1.0]), np.array([0.0]), h, om, rd)[0, 0])
            m2m = AE.predict_bao_matrix([z2v], ["DM_over_rs"], evb.w0, evb.wa, h, om, rd)[:, 0]
            m2h = AE.predict_bao_matrix([z2v], ["DH_over_rs"], evb.w0, evb.wa, h, om, rd)[:, 0]
            d2b.extend([math.log((d2[idx2[0]]/m20m)**(2/3) * (d2[idx2[1]]/m20h)**(1/3)),
                        math.log((d2[idx2[1]]/m20h) / (d2[idx2[0]]/m20m))])
            D2b[:, 2*bi] = (2/3)*np.log(m2m/m20m) + (1/3)*np.log(m2h/m20h)
            D2b[:, 2*bi+1] = np.log(m2h/m20h) - np.log(m2m/m20m)
        d1s, d2b = np.array(d1s), np.array(d2b)
        A1s = D1s @ linalg.inv(C_sf_10)
        L1s = A1s @ d1s - 0.5 * np.einsum("gi,gi->g", A1s, D1s)
        A2b = D2b @ linalg.inv(C_b_10)
        M_b5 = float(math.exp(AE.log_mix(A2b @ d2b - 0.5 * np.einsum("gi,gi->g", A2b, D2b), evb.lw)))
        B = C_sb_10.T @ linalg.inv(C_sf_10)
        Sc = 0.5 * ((C_b_10 - C_sb_10.T @ linalg.inv(C_sf_10) @ C_sb_10) + (C_b_10 - C_sb_10.T @ linalg.inv(C_sf_10) @ C_sb_10).T)
        Ac = (D2b - D1s @ B.T) @ linalg.inv(Sc)
        M_j = float(math.exp(AE.log_mix(L1s + Ac @ (d2b - B @ d1s) - 0.5 * np.einsum("gi,gi->g", Ac, D2b - D1s @ B.T), evb.lw)))
        M_i = float(math.exp(AE.log_mix(L1s + A2b @ d2b - 0.5 * np.einsum("gi,gi->g", A2b, D2b), evb.lw)))
        proxy_by_bg[bkey] = dict(M_DR1_SF=float(math.exp(AE.log_mix(L1s, evb.lw))), M_DR2_BAO_5=M_b5,
                                 M_joint_indep=M_i, M_joint_DESI15_emp=M_j)

    out = dict(
        meta=dict(runtime_s=round(time.time() - t0, 2)),
        desi15_matrices=matrices,
        psd_bridge_2x2_and_4x2=bridge_results,
        pb_2606_scalar_bridge=pb_bridge,
        qso_cross_cov_sensitivity=qso_sens,
        qso_by_background=qso_by_bg,
        proxy_dr1_sf_to_dr2_bao=proxy,
        proxy_by_background=proxy_by_bg,
    )
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
