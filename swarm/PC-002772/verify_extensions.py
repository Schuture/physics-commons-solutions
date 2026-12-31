#!/usr/bin/env python3
"""
PC-002772: Companion verification script for revision extensions.

1. Exact analytical asymptotic lower-tail theorem for the two-mode (C_2, C_3)
   sub-model of (R_{23}, S_{1/2}^{(2,3)}), finite-p exact 1D numerical quadrature
   down to p=1e-6, critical cross-coupling threshold M_23^crit, and 2e6 MC check.
2. Exact real-space unapodized PolSpice vs padded MASTER equivalence on the
   Planck 2018 common mask (N_side=64, 20,000 coupled LCDM realizations) plus
   the exact Muir et al. (2018) / Jones et al. (2023/2026) mixed-mask convention
   (cut-sky PolSpice S_{1/2} paired with full-sky R^TT(27)).
3. Diffusive (Laplacian) inpainting sensitivity check inside the 22% common mask
   prior to 320' smoothing for N_side=32 Planck-mask QML.
4. Full lmax_qml=64 N_side=32 Planck-mask QML (matching Planck 2018 VII's full
   l_max in [3, 64] range, N_sim=10,000), verifying lmax_qml=30 vs 64 stability
   and computing cut-sky QML p_LEE[3, 64] on the Planck 2018 common mask.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  python3 verify_extensions.py
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
for _cand in (os.path.abspath("./.local/lib/python3.10/site-packages"),
              os.path.abspath("../.local/lib/python3.10/site-packages")):
    if os.path.isdir(_cand) and _cand not in sys.path:
        sys.path.insert(0, _cand)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import numpy as np
import healpy as hp
from numpy.polynomial.legendre import leggauss, legval
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta as beta_fn, betainc, gamma as gamma_fn, gammainc

import run_analysis as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "extensions_summary.json")


def build_polspice_matrix(mask, lmax_pcl=128, lmax_out=60):
    """Exact unapodized real-space PolSpice linear operator (Chon et al. 2004, apodizesigma=NO):
    K_{l, l'} = ((2l'+1)/2) * int_{-1}^{1} [P_l(x) P_{l'}(x) / xi_mask(x)] dx."""
    nside = hp.npix2nside(len(mask))
    lmax_m = min(3 * nside - 1, 191)
    wl = hp.anafast(mask.astype(np.float64), lmax=lmax_m)
    nq = max(256, lmax_m + lmax_pcl + 16)
    xg, wg = leggauss(nq)
    ls_m = np.arange(lmax_m + 1)
    xi_mask = legval(xg, ((2 * ls_m + 1) / (4.0 * np.pi)) * wl)
    P = np.empty((lmax_pcl + 1, nq), dtype=np.float64)
    for l in range(lmax_pcl + 1):
        c = np.zeros(l + 1); c[l] = 1.0
        P[l] = legval(xg, c)
    w_eff = wg / xi_mask
    K = (P[:lmax_out + 1] * w_eff[None, :]) @ P.T
    K *= 0.5 * (2 * np.arange(lmax_pcl + 1) + 1)[None, :]
    return K, float(xi_mask.min()), float(xi_mask.max())


def main():
    t0 = time.time()
    out = {}

    th = np.loadtxt(os.path.join(DATA_DIR, "planck_theory_cl.txt"))
    bundle = np.load(os.path.join(DATA_DIR, "planck_lowl_bundle.npz"))
    LMAX_TH = 128
    Cl_th_full = np.zeros(LMAX_TH + 1, dtype=np.float64)
    els_th = th[:LMAX_TH - 1, 0].astype(int)
    Cl_th_full[els_th] = th[:LMAX_TH - 1, 1] * (2.0 * np.pi) / (els_th * (els_th + 1))

    # =========================================================================
    # 1. EXACT ASYMPTOTIC LOWER-TAIL THEOREM FOR THE TWO-MODE (C_2, C_3) SUB-MODEL
    # =========================================================================
    print("=== [1] Exact Asymptotic Lower-Tail Theorem for Two-Mode (C_2, C_3) Sub-Model ===", flush=True)
    C2_th, C3_th = float(Cl_th_full[2]), float(Cl_th_full[3])
    a, b = 2.5, 3.5
    th2 = 2.0 * C2_th / 5.0
    th3 = 2.0 * C3_th / 7.0
    B_ab = float(beta_fn(a, b))
    norm_23 = (2.0**a) / (gamma_fn(a) * gamma_fn(b) * (th2**a) * (th3**b))

    M_all, _ = ra.build_M_S12(3, -1.0, 0.5)
    M_mid, _ = ra.build_M_S12(3, -0.5, 0.5)
    M_back, _ = ra.build_M_S12(3, -1.0, -0.5)
    M_diag = np.diag(np.diag(M_all))

    def tau0_from_M(M22, M23, M33):
        I_inf, _ = quad(lambda r: (r**(a - 1.0)) * ((4.0 * M22 * r**2 + 4.0 * M23 * r + M33)**(-(a + b) / 2.0)),
                        0.0, np.inf, limit=250, epsabs=1e-15, epsrel=1e-12)
        return float(B_ab * ((th2 / (2.0 * th3))**a) * (M33**(-(a + b) / 2.0)) / I_inf)

    def exact_P_R_S(r_hi, s_hi, M22, M23, M33):
        def integ(r):
            Q = 4.0 * M22 * r**2 + 4.0 * M23 * r + M33
            rate = 2.0 * r / th2 + 1.0 / th3
            return (r**(a - 1.0)) * (gamma_fn(a + b) / (rate**(a + b))) * gammainc(a + b, rate * np.sqrt(s_hi / Q))
        val, _ = quad(integ, 0.0, r_hi, limit=250, epsabs=1e-15, epsrel=1e-11)
        return float(norm_23 * val)

    def exact_P_R(r_hi):
        t = (2.0 * th3 / th2) * r_hi
        return float(betainc(a, b, t / (1.0 + t)))

    # Critical cross-coupling M23_crit (where tau_0 = 1) for M22, M33 of full S_{1/2}^{(2,3)}
    M22_a, M23_a, M33_a = float(M_all[0, 0]), float(M_all[0, 1]), float(M_all[1, 1])
    M23_crit = float(brentq(lambda m23: tau0_from_M(M22_a, m23, M33_a) - 1.0, M23_a, 0.0))
    I23_crit = float(M23_crit / (35.0 / (16.0 * np.pi**2)))

    # Cross-check against 2e6 direct MC draws
    rng23 = np.random.default_rng(20260410)
    N_23 = 2_000_000
    x2 = rng23.chisquare(5, size=N_23) * (C2_th / 5.0)
    x3 = rng23.chisquare(7, size=N_23) * (C3_th / 7.0)
    R23_mc = (6.0 * x2) / (12.0 * x3)

    two_mode_results = {
        "M22": M22_a, "M23": M23_a, "M33": M33_a,
        "M23_crit_for_tau0_eq_1": M23_crit,
        "I23_crit_for_tau0_eq_1": I23_crit,
        "I23_actual": float(-39.0 / 512.0),
        "variants": {},
    }
    for vname, Mv in [("S12_23_full_60_180", M_all),
                      ("S_mid_23_60_120", M_mid),
                      ("S_diag_23_drop_M23", M_diag),
                      ("S_back_23_120_180", M_back)]:
        m22, m23, m33 = float(Mv[0, 0]), float(Mv[0, 1]), float(Mv[1, 1])
        t0_ex = tau0_from_M(m22, m23, m33)
        t0_closed = None
        if abs(m23) < 1e-15:
            t0_closed = float(2.0 * (B_ab / beta_fn(a / 2.0, b / 2.0)) * ((th2 / th3) * np.sqrt(m22 / m33))**a)
            assert abs(t0_ex - t0_closed) < 1e-12
        finite_p = {}
        for p_q in [0.1, 0.02, 0.01, 1e-3, 1e-4, 1e-6]:
            qR = brentq(lambda r: exact_P_R(r) - p_q, 1e-12, 100.0)
            qS = brentq(lambda s: exact_P_R_S(np.inf, s, m22, m23, m33) - p_q, 1e-12, 1e8)
            finite_p[f"p_{p_q:g}"] = float(exact_P_R_S(qR, qS, m22, m23, m33) / (p_q**2))
        S_mc = m22 * x2**2 + 2.0 * m23 * x2 * x3 + m33 * x3**2
        mc_chk = {}
        for p_q in [0.1, 0.02, 0.01]:
            qRm = np.quantile(R23_mc, p_q); qSm = np.quantile(S_mc, p_q)
            mc_chk[f"p_{p_q:g}"] = float(np.mean((R23_mc <= qRm) & (S_mc <= qSm)) / (p_q**2))
        two_mode_results["variants"][vname] = {
            "tau0_exact_limit": t0_ex,
            "tau0_closed_beta": t0_closed,
            "exact_finite_p": finite_p,
            "mc_2e6_check": mc_chk,
            "pearson_R23_S_mc": float(np.corrcoef(R23_mc, S_mc)[0, 1]),
        }
        print(f"  {vname:20s}: tau_0={t0_ex:.4f}, p=0.1:{finite_p['p_0.1']:.4f} (MC {mc_chk['p_0.1']:.4f}), p=0.01:{finite_p['p_0.01']:.4f} (MC {mc_chk['p_0.01']:.4f}), p=1e-3:{finite_p['p_0.001']:.4f}, p=1e-6:{finite_p['p_1e-06']:.4f}", flush=True)
    print(f"  Critical threshold for tau_0 < 1: I_23 < {I23_crit:.5f} (actual I_23 = -39/512 = {-39/512:.5f})", flush=True)
    out["two_mode_C2_C3_theorem"] = two_mode_results
    del x2, x3, R23_mc

    # =========================================================================
    # 2. EXACT UNAPODIZED POLSPICE VS MASTER & MUIR/JONES MIXED-MASK (N_sim=20,000)
    # =========================================================================
    print("\n=== [2] Exact PolSpice vs Padded MASTER & Mixed-Mask Convention (N_sim=20,000) ===", flush=True)
    t_ps = time.time()
    m64_raw = bundle["mask64_common"].astype(np.float64)
    mk64_ud = (m64_raw >= 0.9).astype(np.float64)
    alm_m64 = hp.map2alm(m64_raw, lmax=95)
    mk64_pl = (hp.alm2map(hp.almxfl(alm_m64, hp.gauss_beam(np.radians(160.0 / 60.0), lmax=95)), 64) >= 0.9).astype(np.float64)

    K_fs, _, _ = build_polspice_matrix(np.ones_like(mk64_ud), lmax_pcl=60, lmax_out=60)
    fs_K_err = float(np.max(np.abs(K_fs - np.eye(61))))
    assert fs_K_err < 1e-5

    K_ud, xi_min_ud, xi_max_ud = build_polspice_matrix(mk64_ud, lmax_pcl=128, lmax_out=60)
    K_pl, xi_min_pl, xi_max_pl = build_polspice_matrix(mk64_pl, lmax_pcl=128, lmax_out=60)
    M_ud = ra.build_master_coupling(mk64_ud, lmax_out=80)
    Minv_ud = np.linalg.inv(M_ud[2:, 2:])

    bl160_128 = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=128)
    bl160_80 = bl160_128[2:81]
    bl160_60 = bl160_128[2:61]
    bl5 = hp.gauss_beam(np.radians(5.0 / 60.0), lmax=96)
    bl14 = hp.gauss_beam(np.radians(14.0 / 60.0), lmax=96)

    unm_ud = np.where(mk64_ud > 0.5)[0]
    vx, vy, vz = hp.pix2vec(64, unm_ud)
    Xd_ud = np.column_stack([np.ones(len(unm_ud)), vx, vy, vz])
    Xp_ud = np.linalg.pinv(Xd_ud)

    unm_pl = np.where(mk64_pl > 0.5)[0]
    vxp, vyp, vzp = hp.pix2vec(64, unm_pl)
    Xd_pl = np.column_stack([np.ones(len(unm_pl)), vxp, vyp, vzp])
    Xp_pl = np.linalg.pinv(Xd_pl)

    Cl_gen = Cl_th_full[:128] * (bl160_128[:128]**2)
    M_s12_60, _ = ra.build_M_S12(60, -1.0, 0.5)

    N_PS = 20_000
    np.random.seed(20260411)
    R_ps_sim = np.empty((N_PS, 28), dtype=np.float32)
    R_ma_sim = np.empty((N_PS, 28), dtype=np.float32)
    R_fs_sim = np.empty((N_PS, 28), dtype=np.float32)
    S_ps_sim = np.empty(N_PS, dtype=np.float64)
    S_fs_sim = np.empty(N_PS, dtype=np.float64)

    for k in range(N_PS):
        alm_k = hp.synalm(Cl_gen, lmax=127, new=True)
        cl_fk = hp.alm2cl(alm_k)[2:61] / (bl160_60**2)
        _, Rf, _ = ra.compute_R_and_D_grid(cl_fk, lmin=2, lmax_hi=30)
        R_fs_sim[k] = Rf.astype(np.float32)
        S_fs_sim[k] = float(cl_fk @ M_s12_60 @ cl_fk)
        m_s = hp.alm2map(alm_k, 64, lmax=127, pixwin=False)
        xu = m_s[unm_ud]
        mc = np.zeros_like(m_s); mc[unm_ud] = xu - Xd_ud @ (Xp_ud @ xu)
        pcl128 = hp.anafast(mc, lmax=128)
        cl_ps = (K_ud @ pcl128)[2:61] / (bl160_60**2)
        cl_ma = ((Minv_ud @ pcl128[2:81]) / (bl160_80**2))[:59]
        _, Rpk, _ = ra.compute_R_and_D_grid(cl_ps, lmin=2, lmax_hi=30)
        _, Rmk, _ = ra.compute_R_and_D_grid(cl_ma, lmin=2, lmax_hi=30)
        R_ps_sim[k] = Rpk.astype(np.float32)
        R_ma_sim[k] = Rmk.astype(np.float32)
        S_ps_sim[k] = float(cl_ps @ M_s12_60 @ cl_ps)
    print(f"  Completed {N_PS:,} coupled PolSpice/MASTER/full-sky sims in {time.time()-t_ps:.1f}s", flush=True)

    r27_ps = R_ps_sim[:, 24].astype(np.float64)
    r27_ma = R_ma_sim[:, 24].astype(np.float64)
    r27_fs = R_fs_sim[:, 24].astype(np.float64)
    rms_ps_ma = float(np.sqrt(np.mean((r27_ps - r27_ma)**2)))
    corr_ps_ma = float(np.corrcoef(r27_ps, r27_ma)[0, 1])

    # Evaluate real maps with PolSpice on ud_grade (and compare with MASTER) + Planck harm64
    bl160_96 = hp.gauss_beam(np.radians(160.0 / 60.0), lmax=96)
    eval_maps = ["pr3_smica", "pr3_smica_nosz", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr3_sevem_070", "pr4_sevem"]
    polspice_ud_maps = {}
    polspice_pl_R27 = {}
    for mn in eval_maps:
        bl_in = bl14 if "070" in mn else bl5
        m64 = hp.alm2map(hp.almxfl(bundle[f"alm96_{mn}"], bl160_96 / bl_in), 64)
        xu = m64[unm_ud]
        mc = np.zeros_like(m64); mc[unm_ud] = xu - Xd_ud @ (Xp_ud @ xu)
        pcl128 = hp.anafast(mc, lmax=128)
        cl_ps = (K_ud @ pcl128)[2:61] / (bl160_60**2)
        cl_ma = ((Minv_ud @ pcl128[2:81]) / (bl160_80**2))[:59]
        _, Rpo, _ = ra.compute_R_and_D_grid(cl_ps, lmin=2, lmax_hi=30)
        _, Rmo, _ = ra.compute_R_and_D_grid(cl_ma, lmin=2, lmax_hi=30)
        pl_p, _, plee_p = ra.lee_from_sim_grid(Rpo, R_ps_sim, lower_tail=True)
        pl_m, _, plee_m = ra.lee_from_sim_grid(Rmo, R_ma_sim, lower_tail=True)
        polspice_ud_maps[mn] = {
            "polspice_R27": float(Rpo[24]), "polspice_p27": float(pl_p[24]), "polspice_pLEE_3_30": plee_p,
            "master_R27": float(Rmo[24]), "master_p27": float(pl_m[24]), "master_pLEE_3_30": plee_m,
            "delta_R27_ps_minus_ma": float(Rpo[24] - Rmo[24]),
        }
        # Also PolSpice R27 on Planck harmonic-smoothed Nside=64 mask
        xup = m64[unm_pl]
        mcp = np.zeros_like(m64); mcp[unm_pl] = xup - Xd_pl @ (Xp_pl @ xup)
        cl_psp = (K_pl @ hp.anafast(mcp, lmax=128))[2:61] / (bl160_60**2)
        _, Rpp, _ = ra.compute_R_and_D_grid(cl_psp, lmin=2, lmax_hi=30)
        polspice_pl_R27[mn] = float(Rpp[24])

    # Exact Muir et al. (2018) / Jones et al. (2023/2026) mixed-mask convention: cut-sky PolSpice S_{1/2} vs full-sky R^TT(27)
    log_S_ps = np.log(np.maximum(S_ps_sim, 1e-12))
    mixed_tail = []
    for p_q in [0.20, 0.10, 0.05, 0.02, 0.01]:
        qR = np.quantile(r27_fs, p_q); qS = np.quantile(S_ps_sim, p_q)
        nb = int(np.sum((r27_fs <= qR) & (S_ps_sim <= qS)))
        qR03 = np.quantile(r27_fs, 0.03)
        na = int(np.sum((r27_fs <= qR03) & (S_ps_sim <= qS)))
        mixed_tail.append({
            "p": p_q, "n_both_sym": nb,
            "tau_sym": float(nb / (N_PS * p_q**2)),
            "tau_sym_se": float(np.sqrt(max(nb, 1)) / (N_PS * p_q**2)),
            "tau_pR03_pS": float(na / (N_PS * 0.03 * p_q)),
            "tau_asym_se": float(np.sqrt(max(na, 1)) / (N_PS * 0.03 * p_q)),
        })
    mixed_muir_jones = {
        "N_sim": N_PS,
        "corr_R27fs_logS12cut": float(np.corrcoef(r27_fs, log_S_ps)[0, 1]),
        "corr_R27fs_S12cut": float(np.corrcoef(r27_fs, S_ps_sim)[0, 1]),
        "corr_R27cut_logS12cut": float(np.corrcoef(r27_ps, log_S_ps)[0, 1]),
        "corr_R27fs_R27cut": float(np.corrcoef(r27_fs, r27_ps)[0, 1]),
        "rms_R27fs_minus_R27cut": float(np.sqrt(np.mean((r27_fs - r27_ps)**2))),
        "tail_profile_R27fs_S12cut": mixed_tail,
    }
    print(f"  PolSpice vs MASTER: RMS_diff={rms_ps_ma:.5f}, corr={corr_ps_ma:.6f}, std_ps={r27_ps.std():.4f}, std_ma={r27_ma.std():.4f}", flush=True)
    print(f"  Mixed-mask (cut-sky PolSpice S1/2 vs full-sky R27): Corr(R27_fs, log S_cut)={mixed_muir_jones['corr_R27fs_logS12cut']:+.4f} (Muir: +0.307)", flush=True)
    for r in mixed_tail:
        print(f"    mixed p={r['p']:.2f}: tau_sym={r['tau_sym']:.3f}+/-{r['tau_sym_se']:.3f}, tau(pR=0.03, pS)={r['tau_pR03_pS']:.3f}+/-{r['tau_asym_se']:.3f}", flush=True)

    out["polspice_vs_master_and_mixed_mask"] = {
        "N_sim": N_PS,
        "fullsky_K_identity_max_err": fs_K_err,
        "ud_mask_f_sky": float(mk64_ud.mean()), "ud_xi_mask_min": xi_min_ud,
        "pl_mask_f_sky": float(mk64_pl.mean()), "pl_xi_mask_min": xi_min_pl,
        "std_R27_polspice": float(r27_ps.std()),
        "std_R27_master": float(r27_ma.std()),
        "rms_diff_R27_polspice_vs_master": rms_ps_ma,
        "corr_R27_polspice_vs_master": corr_ps_ma,
        "ud_common_maps": polspice_ud_maps,
        "pl_harm64_polspice_R27": polspice_pl_R27,
        "mixed_mask_muir_jones": mixed_muir_jones,
    }
    del R_ps_sim, R_ma_sim, R_fs_sim, S_ps_sim, S_fs_sim

    # =========================================================================
    # 3. DIFFUSIVE (LAPLACIAN) INPAINTING SENSITIVITY CHECK AT N_side=32
    # =========================================================================
    print("\n=== [3] Diffusive Inpainting Sensitivity Check (N_side=32 Planck-Mask QML) ===", flush=True)
    t_di = time.time()
    pw64 = hp.pixwin(64, lmax=95)
    pw32 = hp.pixwin(32, lmax=95)
    bl320 = hp.gauss_beam(np.radians(320.0 / 60.0), lmax=95)
    mask32_pl320 = (hp.alm2map(hp.almxfl(alm_m64, bl320 * pw32 / pw64), 32) >= 0.9).astype(np.float64)
    op32 = ra.build_qml_operator(mask32_pl320, Cl_th_full, lmax_qml=30, lmax_cov=63, fwhm_arcmin=320.0, sigma_reg=1.0, use_pixwin=True)

    masked64 = np.where(m64_raw < 0.9)[0]
    nbrs = hp.get_all_neighbours(64, masked64)
    valid = nbrs >= 0
    deg = valid.sum(axis=0).astype(np.float64)
    nbrs_safe = np.where(valid, nbrs, 0)

    def diffusive_inpaint(m_in, n_iter=600):
        m = m_in.copy()
        m[masked64] = 0.0
        for _ in range(n_iter):
            vals = np.where(valid, m[nbrs_safe], 0.0)
            m[masked64] = vals.sum(axis=0) / deg
        return m

    diff_inp_res = {}
    for mn in ["pr3_smica", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr4_sevem"]:
        alm_tr = ra.truncate_alm(bundle[f"alm96_{mn}"], 96, 63)
        m32_raw = hp.alm2map(hp.almxfl(alm_tr, op32["wl_eff"] / bl5[:64]), 32)
        _, R_raw, _ = ra.compute_R_and_D_grid(ra.apply_qml_to_map(op32, m32_raw), lmin=2, lmax_hi=30)

        m64_full = hp.alm2map(hp.almxfl(bundle[f"alm96_{mn}"], 1.0 / bl5), 64)
        m64_inp = diffusive_inpaint(m64_full)
        alm_i = hp.map2alm(m64_inp, lmax=63)
        m32_inp = hp.alm2map(hp.almxfl(alm_i, op32["wl_eff"] / pw64[:64]), 32)
        _, R_inp, _ = ra.compute_R_and_D_grid(ra.apply_qml_to_map(op32, m32_inp), lmin=2, lmax_hi=30)

        diff_inp_res[mn] = {
            "R22_raw": float(R_raw[19]), "R24_raw": float(R_raw[21]), "R27_raw": float(R_raw[24]),
            "R22_diff_inpaint": float(R_inp[19]), "R24_diff_inpaint": float(R_inp[21]), "R27_diff_inpaint": float(R_inp[24]),
            "delta_R27": float(R_inp[24] - R_raw[24]),
        }
        print(f"  {mn:14s}: raw R27={R_raw[24]:.4f} -> diff-inpaint R27={R_inp[24]:.4f} (delta={R_inp[24]-R_raw[24]:+.4f})", flush=True)
    out["n32_diffusive_inpainting_sensitivity"] = diff_inp_res
    del op32

    # =========================================================================
    # 4. FULL lmax_qml=64 N_side=32 PLANCK-MASK QML (MATCHING PLANCK [3, 64] RANGE)
    # =========================================================================
    print("\n=== [4] Full lmax_qml=64 N_side=32 Planck-Mask QML (N_sim=10,000) ===", flush=True)
    t_64 = time.time()
    op32_64 = ra.build_qml_operator(mask32_pl320, Cl_th_full, lmax_qml=64, lmax_cov=64,
                                    fwhm_arcmin=320.0, sigma_reg=1.0, use_pixwin=True)
    n_est64 = 63
    N_SIM_64 = 10_000
    rng64 = np.random.default_rng(20260412)
    std_sig64 = np.sqrt(op32_64["var_vec"][4:])
    lmax_grid64 = np.arange(3, 65)
    R_sims_64 = np.empty((N_SIM_64, len(lmax_grid64)), dtype=np.float32)
    for b0 in range(0, N_SIM_64, 1000):
        nb = min(1000, N_SIM_64 - b0)
        a_d = rng64.standard_normal((len(std_sig64), nb)) * std_sig64[:, None]
        U = op32_64["A_sig"] @ a_d
        q = np.empty((n_est64, nb), dtype=np.float64)
        for i, si in enumerate(op32_64["slices"]):
            q[i] = 0.5 * (op32_64["wl_eff"][i + 2]**2) * np.sum(U[si]**2, axis=0)
        Cl_b = (op32_64["F_inv"] @ q).T
        _, R_b, _ = ra.compute_R_and_D_grid(Cl_b, lmin=2, lmax_hi=64)
        R_sims_64[b0:b0 + nb] = R_b.astype(np.float32)

    c30_64 = lmax_grid64 <= 30
    n32_l64_maps = {}
    for mn in eval_maps:
        bl_in = bl14 if "070" in mn else bl5
        alm_tr = ra.truncate_alm(bundle[f"alm96_{mn}"], 96, 64)
        m32_o = hp.alm2map(hp.almxfl(alm_tr, op32_64["wl_eff"] / bl_in[:65]), 32)
        cl_o = ra.apply_qml_to_map(op32_64, m32_o)
        _, R_o, _ = ra.compute_R_and_D_grid(cl_o, lmin=2, lmax_hi=64)
        p_loc30, _, p_lee30 = ra.lee_from_sim_grid(R_o[c30_64], R_sims_64[:, c30_64], lower_tail=True)
        p_loc64, _, p_lee64 = ra.lee_from_sim_grid(R_o, R_sims_64, lower_tail=True)
        n32_l64_maps[mn] = {
            "R22": float(R_o[22 - 3]), "p22": float(p_loc64[22 - 3]),
            "R24": float(R_o[24 - 3]), "p24": float(p_loc64[24 - 3]),
            "R27": float(R_o[27 - 3]), "p27": float(p_loc64[27 - 3]),
            "R64": float(R_o[64 - 3]), "p64": float(p_loc64[64 - 3]),
            "best_lmax_64": int(np.argmin(p_loc64) + 3),
            "p_loc_min_64": float(np.min(p_loc64)),
            "p_LEE_3_30": p_lee30,
            "p_LEE_3_64": p_lee64,
        }
        print(f"  [N32 l64 {mn:14s}] R27={R_o[24]:.4f}(p27={p_loc64[24]*100:.2f}%), pLEE[3,30]={p_lee30*100:.2f}%, pLEE[3,64]={p_lee64*100:.2f}%", flush=True)
    out["n32_pl320_lmax64_qml"] = {
        "N_sim": N_SIM_64, "f_sky": op32_64["f_sky"],
        "sim_std_R27": float(R_sims_64[:, 24].std()),
        "runtime_sec": float(time.time() - t_64),
        "maps": n32_l64_maps,
    }
    del op32_64, R_sims_64

    out["runtime_seconds"] = float(time.time() - t0)

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL EXTENSIONS DONE in {out['runtime_seconds']:.1f}s -> saved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
