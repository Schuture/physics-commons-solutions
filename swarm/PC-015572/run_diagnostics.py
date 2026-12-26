#!/usr/bin/env python3
"""Additional diagnostics for PC-015572:
  1. Multi-start convergence check of canonical-correlation-capped bounds (results_cap_convergence.json).
  2. Fixed-amplitude (B0=B2=1) S3 synthetic mock check vs Fisher-sandwich (results_diagnostics.json).
  3. 2000-draw mock-sampling PSD violation probability for ELG2 in DESI1.5 bridge (results_diagnostics.json).

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 submission/PC-015572/run_diagnostics.py
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import linalg, optimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_evalues as AE  # noqa: E402
import analyze_desi15_psd as AD  # noqa: E402
import synthetic_bao_mocks as SM  # noqa: E402


def main():
    z1, d1, q1, C1 = AE.load_bao("dr1")
    z2, d2, q2, C2 = AE.load_bao("dr2")
    ev = AE.JointEvaluator(z1, d1, q1, C1, z2, d2, q2, C2, 0.6766, 0.3111, 147.05, n_grid=30)

    # 1. Canonical-cap multi-start convergence
    cap_out = {}
    for rho in (0.18, 0.22, 0.30, 0.50, 0.70):
        bd1, _ = AE.optimize_canonical_cap(ev, rho, block_diag=True, n_starts=25, seed=101)
        bd2, _ = AE.optimize_canonical_cap(ev, rho, block_diag=True, n_starts=80, seed=999)
        fl1, _ = AE.optimize_canonical_cap(ev, rho, block_diag=False, n_starts=18, seed=202)
        fl2, _ = AE.optimize_canonical_cap(ev, rho, block_diag=False, n_starts=50, seed=888)
        cap_out[f"{rho:.2f}"] = dict(bd_25=bd1, bd_80=bd2, full_18=fl1, full_50=fl2)
        print(f"rho={rho:.2f} | bd: {bd1:.5f} vs {bd2:.5f} | full: {fl1:.5f} vs {fl2:.5f}")
    (HERE / "results_cap_convergence.json").write_text(json.dumps(cap_out, indent=2))

    # 2. Fixed-amplitude B0=B2=1 S3 diagnostic (300 mocks)
    k_e = np.linspace(0.002, 2.0, 321)
    k = 0.5 * (k_e[:-1] + k_e[1:])
    dk = np.diff(k_e)
    mu = (np.arange(16) + 0.5) / 16
    dmu = 1.0 / 16
    P_lin, P_nw, f_z, b_z, _ = SM.get_linear_pk(k, z=0.706)
    s_grid = np.arange(50.0, 151.0, 4.0)
    ds = 4.0
    V2, n1, n2, f_V = 3.6e9, 3.5e-4, 5.0e-4, 0.58
    P1 = SM.p_km_model(k[:, None], mu[None, :], P_lin[:, None], P_nw[:, None], b_z, f_z, 3.5, 5.5, c_nl=0.15)
    P2 = SM.p_km_model(k[:, None], mu[None, :], P_lin[:, None], P_nw[:, None], b_z, f_z, 3.0, 5.0, c_nl=0.15)
    kai = (b_z + f_z * mu[None, :] ** 2) ** 2
    fog = 1.0 / (1.0 + 0.5 * (k[:, None] * mu[None, :] * 3.5) ** 2)
    d12 = np.exp(-0.25 * k[:, None] ** 2 * ((1.0 - mu[None, :] ** 2) * (3.5**2 + 3.0**2) + mu[None, :] ** 2 * (5.5**2 + 5.0**2)))
    P12 = kai * fog * (P_nw[:, None] * (1.0 + 0.15 * (k[:, None] / 0.2) ** 2 / (1.0 + (k[:, None] / 0.2) ** 2)) + (P_lin - P_nw)[:, None] * d12)
    Nk2 = V2 * k[:, None] ** 2 * dk[:, None] * dmu / (2.0 * np.pi**2)
    Nk1 = f_V * Nk2
    v1k = 2.0 * (P1**2 + 2.0 * P1 / n1) / Nk1
    v2k = 2.0 * (P2**2 + 2.0 * P2 / n2) / Nk2
    c12k = np.minimum(2.0 * (P12**2 + 2.0 * P12 / n2) / Nk2, 0.999999 * np.sqrt(v1k * v2k))
    Vs = (4.0 * np.pi / 3.0) * ((s_grid + 2.0) ** 3 - (s_grid - 2.0) ** 3)
    mf = np.concatenate([np.ones(26), np.full(26, 5.0)])
    Tc = SM.build_xi_transform(k, dk, mu, dmu, s_grid, ds=ds, r_smooth=0.0)
    Ts = SM.build_xi_transform(k, dk, mu, dmu, s_grid, ds=ds, r_smooth=2.0)
    C1m = Tc @ (v1k.ravel()[:, None] * Tc.T) + np.diag(2.0 * mf / (f_V * V2 * n1**2 * np.tile(Vs, 2)))
    C1m = 0.5 * (C1m + C1m.T)
    C2m = Tc @ (v2k.ravel()[:, None] * Tc.T) + np.diag(2.0 * mf / (V2 * n2**2 * np.tile(Vs, 2)))
    C2m = 0.5 * (C2m + C2m.T)
    C12m = Tc @ (c12k.ravel()[:, None] * Tc.T) + np.diag(2.0 * mf / (V2 * n2**2 * np.tile(Vs, 2)))
    mu1, mu2 = Ts @ P1.ravel(), Ts @ P2.ravel()
    tpl1 = SM.build_xi_template_fn(k, dk, mu, dmu, s_grid, P_lin, P_nw, b_z, f_z, 3.5, 5.5)
    tpl2 = SM.build_xi_template_fn(k, dk, mu, dmu, s_grid, P_lin, P_nw, b_z, f_z, 3.0, 5.0)

    def fit_fixB(y, C, smin, tpl):
        keep = np.where(s_grid >= smin)[0]
        idx = np.concatenate([keep, 26 + keep])
        ss = s_grid[keep]
        nsb = len(ss)
        ys = y[idx]
        Ci = linalg.inv(C[np.ix_(idx, idx)])
        bb = np.column_stack([np.ones(nsb), 100.0 / ss, (100.0 / ss) ** 2])
        X = np.zeros((2 * nsb, 6))
        X[:nsb, :3] = bb
        X[nsb:, 3:] = bb
        W = linalg.solve(X.T @ Ci @ X, X.T @ Ci)

        def f(p):
            if not (0.85 < p[0] < 1.15 and 0.80 < p[1] < 1.20):
                return 1e9
            x0, x2 = tpl(p[0], p[1], ss)
            t = np.concatenate([x0, x2])
            r = (ys - t) - X @ (W @ (ys - t))
            return float(r @ Ci @ r)

        return optimize.minimize(f, [1.0, 1.0], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-6)).x

    Cj = np.block([[C1m, C12m], [C12m.T, C2m]])
    ew, ev_ = linalg.eigh(0.5 * (Cj + Cj.T))
    Ls = ev_ * np.sqrt(np.maximum(ew, 0.0))[None, :]
    rng = np.random.default_rng(7)
    dr = Ls @ rng.standard_normal((104, 300))
    ff = np.array([
        np.concatenate([fit_fixB(mu1 + dr[:52, i], C1m, 50.0, tpl1), fit_fixB(mu2 + dr[52:, i], C2m, 60.0, tpl2)])
        for i in range(300)
    ])
    c4 = np.cov(ff, rowvar=False)
    d4 = np.sqrt(np.diag(c4))
    r4 = c4 / np.outer(d4, d4)
    print(f"FIXED-B0=B2=1 S3 (300 mocks): s1={np.round(d4[:2],5)} s2={np.round(d4[2:],5)} r_iso={r4[0,2]:.3f} r_ap={r4[1,3]:.3f}")

    # 2b. Exact synthetic DR2 LRG2 BAO wiggle S/N (s >= 50 h^-1 Mpc)
    P2_lin_only = SM.p_km_model(k[:, None], mu[None, :], P_lin[:, None], P_nw[:, None], b_z, f_z, 3.0, 5.0, c_nl=0.0)
    P2_nw_only = SM.p_km_model(k[:, None], mu[None, :], P_nw[:, None], P_nw[:, None], b_z, f_z, 3.0, 5.0, c_nl=0.0)
    v2k_lin = 2.0 * (P2_lin_only**2 + 2.0 * P2_lin_only / n2) / Nk2
    C2_lin = Tc @ (v2k_lin.ravel()[:, None] * Tc.T) + np.diag(2.0 * mf / (V2 * n2**2 * np.tile(Vs, 2)))
    C2_lin = 0.5 * (C2_lin + C2_lin.T)
    xi_w = Ts @ (P2_lin_only - P2_nw_only).ravel()
    C0_b, C2q_b = C2_lin[:26, :26], C2_lin[26:, 26:]
    w0_b, w2_b = xi_w[:26], xi_w[26:]
    bb_s = np.column_stack([np.ones(26), 100.0 / s_grid, (100.0 / s_grid) ** 2])
    def _bb_proj(y, C):
        Ci_bb = linalg.solve(C, bb_s)
        return y - bb_s @ linalg.solve(bb_s.T @ Ci_bb, linalg.solve(C, y).T @ bb_s)
    w2_proj = _bb_proj(w2_b, C2q_b)
    wiggle_sn = dict(
        xi0_wiggle_SN=float(math.sqrt(w0_b @ linalg.solve(C0_b, w0_b))),
        xi2_wiggle_SN=float(math.sqrt(w2_b @ linalg.solve(C2q_b, w2_b))),
        xi2_wiggle_bb_marg_SN=float(math.sqrt(w2_proj @ linalg.solve(C2q_b, w2_proj))),
        xi2_full_cond_wiggle_SN=float(math.sqrt(xi_w @ linalg.solve(C2_lin, xi_w) - w0_b @ linalg.solve(C0_b, w0_b))),
    )
    print("Wiggle S/N (DR2 s>=50):", wiggle_sn)

    # 3. ELG2 mock-sampling PSD violation probability (2000 draws)
    d15 = json.loads((HERE / "results_desi15_psd.json").read_text())
    idx1, idx2 = [7, 8], [7, 8]
    J1 = AD.dm_dh_to_q_jac(d1[7], d1[8])
    J2 = AD.dm_dh_to_q_jac(d2[7], d2[8])
    C1q = J1 @ C1[np.ix_(idx1, idx1)] @ J1.T
    C2q = J2 @ C2[np.ix_(idx2, idx2)] @ J2.T
    s1q, s2q = np.sqrt(np.diag(C1q)), np.sqrt(np.diag(C2q))
    R11 = C1q / np.outer(s1q, s1q)
    R22 = C2q / np.outer(s2q, s2q)
    R12_13 = (J1 @ (C1[np.ix_(idx1, idx1)] / 3.0) @ J2.T) / np.outer(s1q, s2q)
    R12_nest = (J1 @ C2[np.ix_(idx2, idx2)] @ J2.T) / np.outer(s1q, s2q)
    Rss = np.array(d15["desi15_matrices"]["ELG2"]["R_ss_4x4"])[:2, :2]
    Rs2 = np.array(d15["desi15_matrices"]["ELG2"]["R_q2_2x2"])
    R11s, Rsss = linalg.sqrtm(R11).real, linalg.sqrtm(Rss).real
    sig_r = (1.0 - Rs2**2) / math.sqrt(99.0)
    rng = np.random.default_rng(123)
    elg_mc = {}
    for rr in (0.70, 0.80, 0.85, 0.90):
        R1s = rr * (R11s @ Rsss)
        k13, kn = [], []
        ok = 0
        for _ in range(2000):
            Rsm = Rs2 + rng.normal(0.0, sig_r)
            br = AD.psd_bridge_bounds(R11, Rss, R22, R1s, Rsm)
            if not br["feasible_base"]:
                continue
            ok += 1
            k13.append(AD.check_candidate_norm(R12_13, br))
            kn.append(AD.check_candidate_norm(R12_nest, br))
        elg_mc[f"{rr:.2f}"] = dict(
            n_ok=ok,
            frac_K13_gt_1=float(np.mean(np.array(k13) > 1.0)),
            frac_Knest_gt_1=float(np.mean(np.array(kn) > 1.0)),
            med_K13=float(np.median(k13)),
            med_Knest=float(np.median(kn)),
        )
    print("ELG2 PSD violation MC:", elg_mc)

    (HERE / "results_diagnostics.json").write_text(json.dumps(dict(
        fixed_B_S3=dict(
            n_mocks=300, Cj_min_eig=float(ew.min()),
            std_dr1=d4[:2].tolist(), std_dr2=d4[2:].tolist(),
            r_iso=float(r4[0, 2]), r_ap=float(r4[1, 3]),
        ),
        elg2_psd_violation_mc=elg_mc,
        wiggle_sn_S3_DR2=wiggle_sn,
    ), indent=2))


if __name__ == "__main__":
    main()
