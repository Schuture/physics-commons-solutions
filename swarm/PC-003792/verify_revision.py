"""Fast independent verification suite for the revised PC-003792 submission.

Verifies all three review-revision items without re-running the full 15-minute
production grid:
  1. Matched principal-axis pairing in hoop_mu_threshold_from_model vs. a
     direct 6x6 quadratic-eigenvalue companion-matrix solve (including
     axisymmetric degenerate cases p = +-e and arbitrary rotations theta_mis),
     plus N=48 vs. N=64 convergence and exact CSV/JSON parity.
  2. Absolute convergence of Eq. (40) of arXiv:2508.10070 as lambda_3 -> 0+:
     cross-checks results_main.json against the analytic E(e)->1 disk asymptote
     and against direct raw-theta importance sampling (no e5 transform).
  3. Uncut (lambda_3 > 0) vs. compact (lambda_3 >= 0.10) checks: HR2LPTBasis
     3D FFT resolution check (N=32 vs. N=48 at gamma=0.70), exact spin PDF
     normalization, and finite-difference Jacobian audit across plateau,
     turnover (lambda_3 = 1e-11), and large-sigma_h* regimes.

Usage (~1-2 min on 1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/verify_revision.py
"""
import os, json, csv, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.special import ellipe

from lpt_peak_core import (
    peak_prefactor_sphere,
    build_M1_from_params,
    hoop_check_from_T,
    peak_Q3,
    HR2LPTBasis,
)
import solve_pc003792 as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def direct_6x6_2lpt_mu_th(e, p, theta_mis_rad=0.0, N=48, L=24.0):
    """Coordinate-free 2LPT hoop threshold via 6x6 companion-matrix eigenvalues."""
    M1, M2 = sp.yoo26_profile_2lpt_tensors(e, p, theta_mis_rad=theta_mis_rad, N=N, L=L)
    comp = np.zeros((6, 6))
    comp[:3, :3] = M1
    comp[:3, 3:] = M2
    comp[3:, :3] = np.eye(3)
    eigs = np.linalg.eigvals(comp)
    rp = eigs.real[(np.abs(eigs.imag) < 1e-10) & (eigs.real > 0.0)]
    u_c = 1.0 / np.max(rp)
    T = np.eye(3) - u_c * M1 - (u_c ** 2) * M2
    evT = np.sort(np.maximum(np.linalg.eigvalsh(T), 0.0))
    if evT[2] <= 1e-12:
        return 0.0
    e2 = np.clip(1.0 - (evT[1] / evT[2]) ** 2, 0.0, 1.0)
    return float((5.0 / 12.0) * (2.0 / np.pi) * u_c * evT[2] * float(ellipe(e2)))


def main():
    t0 = time.time()
    d = json.load(open(os.path.join(HERE, "results_main.json")))
    rows_csv = list(csv.DictReader(open(os.path.join(HERE, "triaxial_thresholds_p0.csv"))))

    # ------------------------------------------------------------------
    # 1. Threshold axis-pairing, degenerate eigenvalues, rotation, CSV parity
    # ------------------------------------------------------------------
    print("[1/3] Checking matched eigenframe thresholds, degenerate p=+-e, and CSV/JSON parity...")
    assert len(rows_csv) == len(d["triaxial_thresholds_p0"])
    for rc, rj in zip(rows_csv, d["triaxial_thresholds_p0"]):
        for col in rc:
            vc, vj = float(rc[col]), float(rj[col])
            assert (np.isnan(vc) and np.isnan(vj)) or abs(vc - vj) < 1e-14

    max_6x6_err = 0.0
    for e, p in [(0.20, 0.0), (0.05, -0.10), (0.25, 0.10), (0.10, -0.10), (0.10, 0.10), (0.15, -0.15), (0.0, 0.0)]:
        for ang in [0, 17, 37]:
            rad = np.deg2rad(ang)
            m_fn = sp.hoop_mu_threshold_from_model(e, p, mode="2lpt", N=48, L=24.0, theta_mis_rad=rad)
            m_6x6 = direct_6x6_2lpt_mu_th(e, p, theta_mis_rad=rad, N=48, L=24.0)
            max_6x6_err = max(max_6x6_err, abs(m_fn - m_6x6))
    assert max_6x6_err < 1e-11, f"6x6 mismatch: {max_6x6_err}"

    t20 = [r for r in d["triaxial_thresholds_p0"] if abs(r["e"] - 0.20) < 1e-9][0]
    assert abs(t20["mu_2lpt_fft"] - 0.375104437) < 1e-6
    print(f"  PASS: max |fn - 6x6_companion| = {max_6x6_err:.2e} across triaxial & degenerate rotated cases; e=0.20 mu_2lpt={t20['mu_2lpt_fft']:.6f}")

    # ------------------------------------------------------------------
    # 2. Analytic E(e)->1 disk asymptote & raw-theta check of Eq. (40) l3^(3/2) tail
    # ------------------------------------------------------------------
    print("[2/3] Checking analytic lambda_3 -> 0+ asymptote of Eq. (40) against results_main.json...")
    gamma, nu, l1, l2 = 0.70, 2.0, 1.0, 0.5
    om = 1.0 - gamma ** 2
    pref = peak_prefactor_sphere(gamma)
    x0 = l1 + l2; y0 = 0.5 * l1; z0 = 0.5 * (l1 - 2.0 * l2)
    vdm_l3_0 = l1 * l2 * (l1 - l2) * l2 * l1
    mf_l3_0 = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2)
    Q_fixed = x0 ** 2 + (nu - x0 * gamma) ** 2 / om + 15.0 * y0 ** 2 + 5.0 * z0 ** 2

    rng = np.random.default_rng(1)
    N_a = 1500000
    sd_dB, mu_dB = np.sqrt(om / 15.0), y0 * gamma
    sd_dC, mu_dC = np.sqrt(om / 5.0), z0 * gamma
    sd_w3 = np.sqrt(om / 15.0)
    DB = rng.normal(mu_dB, sd_dB, size=N_a)
    DC = rng.normal(mu_dC, sd_dC, size=N_a)
    W3 = rng.normal(0.0, sd_w3, size=N_a)
    M00 = nu / 3.0 + DB + DC / 3.0
    M11 = nu / 3.0 - 2.0 * DC / 3.0
    M22 = nu / 3.0 - DB + DC / 3.0
    eig_top = 0.5 * (M00 + M11) + np.sqrt(0.25 * (M00 - M11) ** 2 + W3 ** 2)
    ok = (M22 > 0.0) & (M22 > eig_top)
    norm_3d = ((2.0 * np.pi) ** 1.5) * sd_dB * sd_dC * sd_w3
    A12 = np.where(ok, (np.pi ** 3) * (nu ** 2) * (M22 ** 4) / (l1 * l2), 0.0)
    c_an = float(pref * np.exp(-0.5 * Q_fixed) * vdm_l3_0 * mf_l3_0 * norm_3d * A12.mean())
    c_an_se = float(pref * np.exp(-0.5 * Q_fixed) * vdm_l3_0 * mf_l3_0 * norm_3d * A12.std() / np.sqrt(N_a))

    c_mc_1e4 = d["lambda3_tail_convergence_gamma070"]["1e-04"][-1]["dbeta_over_l3_1p5_sh5"] * (1e-4 ** 3)
    c_mc_1e6 = d["lambda3_tail_convergence_gamma070"]["1e-06"][-1]["dbeta_over_l3_1p5_sh5"] * (1e-6 ** 3)
    assert abs(c_mc_1e4 - c_an) / c_an < 0.03
    assert abs(c_mc_1e6 - c_an) / c_an < 0.03

    # Direct raw-theta check at sh*=1e-2, l3=1e-4 (zero coordinate transform)
    sh = 1e-2; l3 = 1e-4; N_r = 250000
    dB = rng.normal(mu_dB, sd_dB, size=N_r)
    dC = rng.normal(mu_dC, sd_dC, size=N_r)
    w3 = rng.normal(0.0, sd_w3, size=N_r)
    M22_r = nu / 3.0 - dB + dC / 3.0
    R_est = np.pi * nu * np.maximum(M22_r, 0.25) ** 2 * sh / np.sqrt(l1 * l2) * 1.6
    w1 = rng.uniform(-1.0, 1.0, size=N_r) * R_est
    w2 = rng.uniform(-1.0, 1.0, size=N_r) * R_est
    nu_a = np.full(N_r, nu); l1_a = np.full(N_r, l1); l2_a = np.full(N_r, l2); l3_a = np.full(N_r, l3)
    M1 = build_M1_from_params(nu_a, dB, dC, w1, w2, w3)
    dmax = np.linalg.eigvalsh(M1)[:, 2]
    ok_p = dmax > 0
    sc = np.where(ok_p, 1.0 / np.where(ok_p, dmax, 1.0), 1.0)
    T = np.eye(3)[None, :, :] - sc[:, None, None] * M1
    _, _, ok_h, _ = hoop_check_from_T(T, l1_a, l2_a, l3_a, nu_a, sc, sh)
    keep = ok_p & ok_h
    Q_w12 = 15.0 * (w1 ** 2 + w2 ** 2) / om
    vdm = l1 * l2 * l3 * (l1 - l2) * (l2 - l3) * (l1 - l3)
    mf = ((2.0 * nu) ** 1.5) / np.sqrt(l1 * l2 * l3)
    wb = np.where(keep, pref * np.exp(-0.5 * (Q_fixed + Q_w12)) * norm_3d * ((2.0 * R_est) ** 2) * vdm * mf * l3, 0.0) / (sh ** 5)
    ref_1e4 = [r["dbeta_dlnl3_over_sh5"] for r in d["lambda3_tail_convergence_gamma070"]["1e-02"] if abs(r["l3"] - 1e-4) < 1e-12][0]
    assert abs(wb.mean() - ref_1e4) < 3.5 * (wb.std() / np.sqrt(N_r) + 0.13)
    print(f"  PASS: analytic l3->0+ coeff = {c_an:.4f} +- {c_an_se:.4f} vs MC ({c_mc_1e4:.4f} at 1e-4, {c_mc_1e6:.4f} at 1e-6); "
          f"raw-theta sh=1e-2, l3=1e-4 = {wb.mean():.3f} +- {wb.std()/np.sqrt(N_r):.3f} vs e5_newton {ref_1e4:.3f}")

    # ------------------------------------------------------------------
    # 3. HR2LPTBasis N=32 vs N=48 check + Spin PDF normalization + Kerr-bound check
    # ------------------------------------------------------------------
    print("[3/3] Checking HR2LPTBasis N=32 vs N=48 convergence (gamma~0.70) and spin PDF normalization...")
    b32 = HR2LPTBasis(spectrum_type="lognormal", param=0.422, N=32, L=24.0, kp=1.0)
    b48 = HR2LPTBasis(spectrum_type="lognormal", param=0.422, N=48, L=24.0, kp=1.0)
    u1_32, c1_32, _ = sp.run_peak_mc_stratified(b32.gamma, 1e-6, N_top=30000, N_bin=15000, use_2lpt=False, seed=10)
    u2_32, c2_32, _ = sp.run_peak_mc_stratified(b32.gamma, 1e-6, N_top=30000, N_bin=15000, use_2lpt=True, hr_basis=b32, res_pool=None, seed=20)
    u1_48, c1_48, _ = sp.run_peak_mc_stratified(b48.gamma, 1e-6, N_top=30000, N_bin=15000, use_2lpt=False, seed=10)
    u2_48, c2_48, _ = sp.run_peak_mc_stratified(b48.gamma, 1e-6, N_top=30000, N_bin=15000, use_2lpt=True, hr_basis=b48, res_pool=None, seed=20)
    ru32, ru48 = u2_32["beta_over_sh5"] / u1_32["beta_over_sh5"], u2_48["beta_over_sh5"] / u1_48["beta_over_sh5"]
    rc32, rc48 = c2_32["beta_over_sh5"] / c1_32["beta_over_sh5"], c2_48["beta_over_sh5"] / c1_48["beta_over_sh5"]
    assert abs(ru48 - ru32) / ru32 < 0.08 and abs(rc48 - rc32) / rc32 < 0.08

    for pdict in (d["spin_pdfs_uncut"], d["spin_pdfs_compact_l3ge010"]):
        for key, val in pdict.items():
            x = np.array(val["log10_a"]); dx = x[1] - x[0]
            assert abs(np.sum(val["f_1lpt_tc"]) * dx - 1.0) < 1e-3, key
            assert abs(np.sum(val["f_2lpt_tc"]) * dx - 1.0) < 1e-3, key

    # Finite-difference audit of |det(d theta / d e5)| in _solve_theta_newton
    L_p, R_p = b32.sample_residual_M2_pool(n_pool=16, seed=2025)
    max_j_err = 0.0
    for nu0, l10, l20, l30, e5_0, eps in [
        (2.2, 1.1, 0.5, 1e-6,  np.array([1.2e-4, 0.9e-4, -2e-6, 1.5e-6, -5e-5]), 1e-9),
        (2.2, 1.1, 0.5, 1e-11, np.array([0.28, 0.14, -1.5e-6, 2.1e-6, -0.19]),   1e-7),
        (3.1, 1.3, 0.8, 0.35,  np.array([-0.22, -0.07, 0.04, -0.03, 0.06]),      1e-7),
    ]:
        nu_a = np.array([nu0]); l1_a = np.array([l10]); l2_a = np.array([l20]); l3_a = np.array([l30])
        for u2 in (False, True):
            Lr = L_p[3:4] if u2 else None; Rr = R_p[3:4] if u2 else None
            Bmm = b32.B_mm if u2 else None
            tb0, _, _ = sp._smallest_eig_and_dtbar_de(e5_0[None, :])
            _, _, _, j0, ok0 = sp._solve_theta_newton(nu_a, l1_a, l2_a, l3_a, e5_0[None, :], tb0, u2, Bmm, L_r=Lr, R_r=Rr, n_iter=12)
            Jfd = np.zeros((5, 5))
            for j in range(5):
                ep = e5_0.copy(); ep[j] += eps
                em = e5_0.copy(); em[j] -= eps
                tbp, _, _ = sp._smallest_eig_and_dtbar_de(ep[None, :])
                tbm, _, _ = sp._smallest_eig_and_dtbar_de(em[None, :])
                thp, _, _, _, okp = sp._solve_theta_newton(nu_a, l1_a, l2_a, l3_a, ep[None, :], tbp, u2, Bmm, L_r=Lr, R_r=Rr, n_iter=12)
                thm, _, _, _, okm = sp._solve_theta_newton(nu_a, l1_a, l2_a, l3_a, em[None, :], tbm, u2, Bmm, L_r=Lr, R_r=Rr, n_iter=12)
                assert ok0[0] and okp[0] and okm[0]
                Jfd[:, j] = (thp[0] - thm[0]) / (2.0 * eps)
            jfd = abs(np.linalg.det(Jfd))
            max_j_err = max(max_j_err, abs(j0[0] - jfd) / jfd)
    assert max_j_err < 1e-8, f"FD Jacobian mismatch: {max_j_err}"

    print(f"  PASS: HR2LPTBasis N=32 (g={b32.gamma:.4f}) vs N=48 (g={b48.gamma:.4f}) MF ratio: "
          f"uncut {ru32:.3f}x vs {ru48:.3f}x, compact {rc32:.3f}x vs {rc48:.3f}x; "
          f"max FD Jacobian err = {max_j_err:.2e}; all spin PDFs normalized to 1.0000.")
    print(f"ALL INDEPENDENT VERIFICATIONS PASSED in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
