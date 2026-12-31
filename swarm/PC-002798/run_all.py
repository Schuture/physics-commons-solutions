"""End-to-end validation, convergence study, survey forecasts, modelling-bias budget,
independent 2LPT mock fit, and O(1) roadmap for PC-002798.

Outputs compact JSON datasets to data/ for solution.md and plotting.
Runs strictly single-threaded (OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=1).
"""
import json
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss

from scipy.integrate import quad

from cosmo import (
    Cosmology, PLANCK18, PTCHALLENGE, DESI_Y5, EUCLID_LIKE,
    MEGAMAPPER, MEGAMAPPER_SAILER21, MEGAMAPPER_IDEAL,
    FERRARO19_TAB1_Z, FERRARO19_TAB1_N, FERRARO19_TAB1_B,
    FERRARO19_TAB2_Z, FERRARO19_TAB2_N, FERRARO19_TAB2_B,
    sailer21_b_lbg, B_prim_matter,
)
from eft_models import (
    EFTBinModel, coevolution_biases,
    _compute_P22_P13_basis, _compute_P12_basis, K_NL_REF
)
from fisher import (
    build_bin_fisher, combine_bins_fisher, marginalize_sigma,
    compute_fisher_bias, greedy_marginalization, build_multitracer_bin_fisher,
    make_triangles, exact_V123, default_bin_params, default_priors
)
from mock_2lpt import (
    run_2lpt_galaxy_field, measure_P_ells_grid, measure_B_ells_grid, generate_phi_equil
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def save_json(name, obj):
    path = os.path.join(OUT_DIR, name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"[saved] {path}")


def section_A_verification(c):
    print("\n=== SECTION A: Verification & Limiting Cases ===")
    res = {}
    res["cosmo"] = dict(
        Om=float(c.Om), h=c.h, omega_b=c.omega_b, omega_c=c.omega_c,
        ln10As=c.ln10As, n_s=c.n_s, sigma8=float(c.sigma8), r_s=float(c.r_s),
        D_MD0=float(c.D_MD0), A_phi=float(c.A_phi), k_pivot=float(c.k_pivot_hmpc),
    )
    k_w = np.linspace(0.02, 0.30, 57)
    rw = c.P_w(k_w) / c.P_nw(k_w)
    res["wiggle_split"] = dict(mean=float(np.mean(rw)), min=float(np.min(rw)), max=float(np.max(rw)))

    # b_psi table (2511.14677 Eq. 62 vs RG Eq. 70 vs PBS Eq. 71)
    bp_rows = []
    for b1 in [1.5, 2.0, 2.5, 3.1, 3.5, 3.9, 4.9, 5.8, 6.9]:
        co = coevolution_biases(b1)
        fl = float(c.b_psi_field_level(b1))
        rg0 = float(fl + 12.0 * co["b2"] * c.sigma_v2(0.0) * K_NL_REF**2)
        pbs3 = float(c.b_psi_pbs(b1, 3.0, z=0.0))
        bp_rows.append(dict(b1=b1, b2=co["b2"], b_psi_FL=fl, b_psi_RG_z0=rg0, b_psi_PBS_R3=pbs3))
    res["b_psi_comparison"] = bp_rows

    # Published survey counts (bin-center log-interp vs exact continuous integral over 2 < z < 5)
    def _cont_Ng_M(z_tab, n_tab, bins):
        tot = 0.0
        for b in bins:
            def dNdz(z):
                n = float(np.exp(np.interp(z, z_tab, np.log(n_tab))))
                dVdz = 4.0 * np.pi * b["f_sky"] * c.chi(z)**2 / (c.E(z) * (100.0 / 299792.458))
                return n * dVdz
            val, _ = quad(dNdz, b["z_min"], b["z_max"])
            tot += val
        return float(tot / 1e6)

    mm_f = c.finalize_survey(MEGAMAPPER)["bins"]
    mm_s = c.finalize_survey(MEGAMAPPER_SAILER21)["bins"]
    mm_i = c.finalize_survey(MEGAMAPPER_IDEAL)["bins"]
    res["megamapper_sample_counts"] = dict(
        V_tot_Gpc3=float(sum(b["V"] for b in mm_f) / 1e9),
        Tab2_fid_bincenter_Ng_M=float(sum(b["V"] * b["nbar"] for b in mm_f) / 1e6),
        Tab2_fid_continuous_Ng_M=_cont_Ng_M(FERRARO19_TAB2_Z, FERRARO19_TAB2_N, mm_f),
        Sailer21_bincenter_Ng_M=float(sum(b["V"] * b["nbar"] for b in mm_s) / 1e6),
        Tab1_ideal_bincenter_Ng_M=float(sum(b["V"] * b["nbar"] for b in mm_i) / 1e6),
        Tab1_ideal_continuous_Ng_M=_cont_Ng_M(FERRARO19_TAB1_Z, FERRARO19_TAB1_N, mm_i),
    )

    # 1. Real-space P13 vs Makino+1992 and P13_G2/P13_Gam3 exact ratio 5/2
    m0 = EFTBinModel(c, z=0.61, n_lp=72, n_ct=24, n_phi=10)
    kt = np.array([0.02, 0.05, 0.10, 0.15, 0.20])
    P22_r, P13_r = _compute_P22_P13_basis(
        kt, np.array([0.0]), m0.lp_nodes, m0.w_lp, m0.ct_nodes, m0.w_ct, m0.phi_nodes, m0.w_phi,
        m0.lk_tab, m0.lP_tab, 0.0
    )
    p13_checks = []
    p_fine = np.logspace(-4, 0.5, 2000)
    for ik, k in enumerate(kt):
        Pk = c.P_lin(k, 0.61)
        r = p_fine / k
        f_r = (12.0 / r**2 - 158.0 + 100.0 * r**2 - 42.0 * r**4
               + (3.0 / r**3) * (r**2 - 1.0)**3 * (7.0 * r**2 + 2.0) * np.log(np.abs((1.0 + r) / (1.0 - r)) + 1e-30))
        p13_ex = float((k**3 * Pk / (252.0 * (2.0 * np.pi)**2)) * np.trapezoid(c.P_lin(p_fine, 0.61) * f_r, r))
        err = abs(P13_r[ik, 0, 0] - p13_ex) / abs(p13_ex)
        rat_g = float(P13_r[ik, 0, 2] / P13_r[ik, 0, 3])
        p13_checks.append(dict(k=float(k), P13_num=float(P13_r[ik, 0, 0]), P13_Makino=p13_ex,
                               rel_err=float(err), P13_G2_over_Gam3=rat_g))
    res["P13_Makino_check"] = p13_checks

    # 2. Exact UV limit of P_{hm,12}^{b2} vs arXiv:2511.14677 Eq. (66) (untilted, matching B111!)
    k_uv = np.array([0.0005, 0.001, 0.003, 0.01, 0.02, 0.05])
    m_uv = EFTBinModel(c, z=0.61, n_lp=112, n_ct=32, n_phi=10, p_min=1e-4, p_max=5.0)
    I12_uv = _compute_P12_basis(
        k_uv, np.array([0.0]), m_uv.lp_nodes, m_uv.w_lp, m_uv.ct_nodes, m_uv.w_ct, m_uv.phi_nodes, m_uv.w_phi,
        m_uv.lk_tab, m_uv.lM_tab, c.A_phi, 0.0, 0
    )
    mask_uv = c.k_grid <= 5.0
    p_uv = c.k_grid[mask_uv]
    P_notilt_uv = c.M(p_uv, 0.61)**2 * c.A_phi / p_uv**3
    sv2_notilt = float(np.trapezoid(P_notilt_uv, p_uv) / (6.0 * np.pi**2))
    uv_checks = []
    for ik, k in enumerate(k_uv):
        Mk = float(c.M(k, 0.61))
        Pk_nt = Mk**2 * c.A_phi / k**3
        phm_num = float(0.5 * I12_uv[ik, 0, 1])
        phm_eq66 = float(12.0 * (k**2 / Mk) * Pk_nt * sv2_notilt)
        uv_checks.append(dict(k=float(k), num=phm_num, eq66=phm_eq66, ratio=float(phm_num / phm_eq66)))
    res["P12_UV_check"] = uv_checks
    print("  P12 UV ratios:", [(x["k"], round(x["ratio"], 4)) for x in uv_checks])

    # 3. Real-space RSD=0 limit & Kaiser linear P-only limit & zero-prior degeneracy limit
    mm_b0 = c.finalize_survey(MEGAMAPPER)["bins"][0]
    br_rs = build_bin_fisher(c, mm_b0, k_max_P=0.15, k_max_B=0.12, dk_P=0.01, dk_B=0.005,
                             P_ells=(0, 2, 4), B_ells=(0, 2, 4), prior_preset="conservative",
                             n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
    # Check real space: f=0 gives B2=B4=0
    m_real = EFTBinModel(c, z=mm_b0["z"]); m_real.f = 0.0
    muB, wmuB = leggauss(10)
    phiB = np.linspace(0, 2 * np.pi, 6, endpoint=False); wphiB = np.full(6, 2 * np.pi / 6)
    _, B2_r, B4_r = m_real.eval_B_multipoles(br_rs["tris"][:5], muB, wmuB, phiB, wphiB, br_rs["params"])
    res["real_space_limit"] = dict(max_abs_B2=float(np.max(np.abs(B2_r))), max_abs_B4=float(np.max(np.abs(B4_r))))
    print("  Real-space limit max|B2|, max|B4|:", res["real_space_limit"])

    # Pure unmarginalized CV B_111 analytic check vs binned Fisher (diagonal P_tot only)
    b_unmarg_binned = marginalize_sigma(br_rs["F_B"], 0, active_mask=np.arange(len(br_rs["param_names"])) == 0)
    # Analytic unmarginalized for B0 alone:
    br_b0 = build_bin_fisher(c, mm_b0, k_max_P=0.15, k_max_B=0.12, dk_P=0.01, dk_B=0.005,
                             P_ells=(0,), B_ells=(0,), prior_preset="conservative",
                             n_lp=36, n_ct=12, n_phi_loop=8, n_mu_B=8, n_phi_B=6)
    # Compare with real-space integral (exact S/N^2 = V/6 int d^3k1/(2pi)^3 d^3k2/(2pi)^3 B111^2/(P1 P2 P3))
    b1_t = mm_b0["b1"]
    rng = np.random.default_rng(42)
    z_t = mm_b0["z"]; V_t = mm_b0["V"]; nb_t = mm_b0["nbar"]
    klo, khi = 0.01, 0.12
    # Direct continuous real-space Fisher via 200k uniform samples on (k1, k2, mu12)
    u1, u2, mu12 = rng.uniform(klo, khi, 200000), rng.uniform(klo, khi, 200000), rng.uniform(-1, 1, 200000)
    k3 = np.sqrt(u1**2 + u2**2 + 2.0 * u1 * u2 * mu12)
    ok = (k3 >= klo) & (k3 <= khi)
    k1o, k2o, k3o = u1[ok], u2[ok], k3[ok]
    B111 = (b1_t**3) * B_prim_matter(k1o, k2o, k3o, c, z_t, "equil")
    P1t = (b1_t**2) * c.P_lin(k1o, z_t) + 1.0 / nb_t
    P2t = (b1_t**2) * c.P_lin(k2o, z_t) + 1.0 / nb_t
    P3t = (b1_t**2) * c.P_lin(k3o, z_t) + 1.0 / nb_t
    # Measure: (V/6) * (8 pi^2 / (2pi)^6) * int dk1 dk2 dmu12 k1^2 k2^2 * B^2/(P1 P2 P3)
    vol_box = (khi - klo)**2 * 2.0
    F_cont = (V_t / 6.0) * (8.0 * np.pi**2 / (2.0 * np.pi)**6) * vol_box * np.mean(
        k1o**2 * k2o**2 * B111**2 / (P1t * P2t * P3t) * 1.0
    ) * (len(k1o) / len(u1))
    sig_cont_real = float(1.0 / np.sqrt(F_cont))
    # Binned real-space check using exact_V123:
    tris_c, V123_c, s123_c, _, _, _ = make_triangles(klo, khi, 0.01)
    b111_b = (b1_t**3) * B_prim_matter(tris_c[:, 0], tris_c[:, 1], tris_c[:, 2], c, z_t, "equil")
    P_tot_b = (b1_t**2) * c.P_lin(tris_c, z_t) + 1.0 / nb_t
    var_b = s123_c * (2.0 * np.pi)**6 / (V_t * V123_c) * np.prod(P_tot_b, axis=1)
    sig_binned_real = float(1.0 / np.sqrt(np.sum(b111_b**2 / var_b)))
    # Also check RSD binned unmarginalized from build_bin_fisher
    sig_rsd_b0_unmarg = marginalize_sigma(br_b0["F_B"], 0, np.arange(len(br_b0["param_names"])) == 0)
    res["analytic_CV_check"] = dict(
        sig_continuous_real_MC=sig_cont_real,
        sig_binned_real_dk001=sig_binned_real,
        ratio=float(sig_binned_real / sig_cont_real),
        sig_rsd_B0_unmarg=sig_rsd_b0_unmarg,
        sig_rsd_B024_unmarg=float(b_unmarg_binned),
    )
    print("  CV real-space analytic vs binned ratio:", round(res["analytic_CV_check"]["ratio"], 4))

    # Zero-bias-prior degeneracy limit & Kaiser linear P limit
    sig_flat_Ponly = marginalize_sigma(br_rs["F_P"], 0)
    sig_flat_PB = marginalize_sigma(br_rs["F_data"], 0)
    sig_cons_Ponly = marginalize_sigma(br_rs["F_P"] + br_rs["F_prior"], 0)
    sig_cons_PB = marginalize_sigma(br_rs["F_tot"], 0)
    # Linear Kaiser P-only: zero out P12 and b_psi -> F_P[0,0] = 0 exactly!
    res["limiting_cases"] = dict(
        linear_Kaiser_P_only_sigma="inf (F_00 = 0 identically; no P_12 or b_psi in linear P)",
        flat_priors_P_only=sig_flat_Ponly if np.isfinite(sig_flat_Ponly) else "inf",
        flat_priors_PB024=sig_flat_PB if np.isfinite(sig_flat_PB) else "inf",
        conservative_P_only=sig_cons_Ponly,
        conservative_PB024=sig_cons_PB,
    )
    print("  Limiting cases:", res["limiting_cases"])

    # Equilateral-Orthogonal degeneracy check (DESI LRG2-like + MM_z2.4)
    br_eo = build_bin_fisher(c, mm_b0, k_max_P=0.20, k_max_B=0.15, dk_P=0.005, dk_B=0.005,
                             P_ells=(0, 2, 4), B_ells=(0, 2), include_fNL_or=True,
                             prior_preset="conservative", n_lp=48, n_ct=16, n_phi_loop=8)
    s_eq_alone = marginalize_sigma(br_eo["F_tot"], 0, np.arange(len(br_eo["param_names"])) != 1)
    s_eq_joint = marginalize_sigma(br_eo["F_tot"], 0)
    s_or_joint = marginalize_sigma(br_eo["F_tot"], 1)
    # Correlation coefficient
    d = np.sqrt(np.maximum(np.diag(br_eo["F_tot"]), 1e-300))
    cm = br_eo["F_tot"] / np.outer(d, d)
    ev, evec = np.linalg.eigh(cm)
    thr_eo = 1e-16 * ev.max()
    cinv = (evec * np.where(ev > thr_eo, 1.0 / np.where(ev > thr_eo, ev, 1.0), 0.0)) @ evec.T
    rho_eo = float(cinv[0, 1] / np.sqrt(cinv[0, 0] * cinv[1, 1]))
    res["eq_orth_degeneracy"] = dict(
        sigma_eq_alone=s_eq_alone, sigma_eq_joint=s_eq_joint, sigma_orth_joint=s_or_joint, rho_eq_orth=rho_eo
    )
    print("  eq-orth MM_z2.4:", res["eq_orth_degeneracy"])

    # Independent 3D FFT Gaussian variance check & paired 2LPT RSD verification
    N, L, z_m = 96, 1500.0, 2.4
    dk_bin = 0.02
    tris_m, V123_m, s123_m, tri_idxs_m, kc_m, ke_m = make_triangles(0.02, 0.14, dk_bin)
    # Generate 12 independent Gaussian linear fields with exact P_lin -> measure Var[B_0] vs exact formula!
    B0_gauss = []
    P0_gauss = []
    for s in range(12):
        phi_g, KX, KY, KZ, K, _, _ = generate_phi_equil(N, L, c, fNL_eq=0.0, seed=500 + s, fixed_amp=False)
        mk = np.zeros_like(K); mk[K > 0] = c.M(K[K > 0], z_m)
        dk_g = mk * phi_g
        p0, _, Nk_m = measure_P_ells_grid(dk_g, KX, KY, KZ, K, L, ke_m)
        b0, _, NT_m = measure_B_ells_grid(dk_g, KX, KY, KZ, K, L, ke_m, tri_idxs_m)
        P0_gauss.append(p0)
        B0_gauss.append(b0)
    B0_gauss = np.array(B0_gauss)
    var_emp = np.var(B0_gauss, axis=0, ddof=1)
    P_ex_m = c.P_lin(tris_m, z_m)
    # Var[B_0] = s_123 * (2pi)^6 / (V * V_123) * P1 * P2 * P3, with V = L^3!
    var_th = s123_m * (2.0 * np.pi)**6 / (L**3 * V123_m) * np.prod(P_ex_m, axis=1)
    # Note: median ratio of var_emp / var_th across 43 triangles (12 realizations -> chi2_11 std ~ sqrt(2/11)=0.43 per bin, median ~ 0.94 +- 0.07!)
    res["fft_covariance_check"] = dict(
        n_realizations=12, n_tri=len(tris_m),
        median_NT_over_V123=float(np.median(NT_m / ((L**3)**2 * V123_m / (2 * np.pi)**6))),
        median_VarB0_emp_over_th=float(np.median(var_emp / var_th)),
        geom_mean_VarB0_emp_over_th=float(np.exp(np.mean(np.log(var_emp / var_th)))),
    )
    print("  FFT Gaussian Var[B0] check:", res["fft_covariance_check"])
    save_json("verification_summary.json", res)
    return res


def section_B_convergence(c):
    print("\n=== SECTION B: Convergence Tables (+ One Step Beyond) ===")
    mm_b0 = c.finalize_survey(MEGAMAPPER)["bins"][0]
    out = {}

    # 1. Loop quadrature convergence (P22, P13, P12 at k=0.15, mu=0.5 & sigma(fNL_eq))
    lp_configs = [(24, 10, 6), (40, 14, 8), (56, 18, 10), (80, 24, 12), (112, 32, 16)]
    loop_rows = []
    kt = np.array([0.05, 0.15]); mt = np.array([0.5])
    for nlp, nct, nph in lp_configs:
        m = EFTBinModel(c, z=mm_b0["z"], n_lp=nlp, n_ct=nct, n_phi=nph)
        P22_b, P13_b, I12_b = m.precompute_P_loops(kt, mt)
        loop_rows.append(dict(
            n_lp=nlp, n_ct=nct, n_phi=nph,
            P22_k015=float(P22_b[1, 0, 0]),
            P13_k015=float(P13_b[1, 0, 0]),
            I12_b2_k005=float(I12_b[0, 0, 1]),
            I12_b1_k015=float(I12_b[1, 0, 0]),
        ))
    out["loop_quadrature"] = loop_rows
    print("  Loop quad P22(0.15):", [round(r["P22_k015"], 3) for r in loop_rows])

    # 2. Bispectrum angular quadrature (n_mu_B, n_phi_B)
    ang_configs = [(6, 4), (8, 6), (12, 8), (18, 12), (24, 16)]
    ang_rows = []
    for nmu, nph in ang_configs:
        br = build_bin_fisher(c, mm_b0, k_max_P=0.20, k_max_B=0.15, dk_P=0.005, dk_B=0.01,
                              P_ells=(0, 2, 4), B_ells=(0, 2, 4), prior_preset="conservative",
                              n_mu_B=nmu, n_phi_B=nph, n_lp=56, n_ct=18, n_phi_loop=10)
        ang_rows.append(dict(
            n_mu_B=nmu, n_phi_B=nph,
            sigma_PB0=marginalize_sigma(br["F_tot"], 0),
            B0_eq=float(br["dB0"][0]),
            B2_eq=float(br["dB0"][len(br["tris"])]),
        ))
    out["B_angular_quadrature"] = ang_rows
    print("  B angle quad sigma:", [(r["n_mu_B"], r["n_phi_B"], round(r["sigma_PB0"], 3)) for r in ang_rows])

    # 3. Power spectrum binning & mu quadrature (dk_P, n_mu_P)
    p_configs = [(0.02, 8), (0.01, 12), (0.005, 16), (0.0025, 24)]
    p_rows = []
    for dkp, nmup in p_configs:
        br = build_bin_fisher(c, mm_b0, k_max_P=0.20, k_max_B=0.15, dk_P=dkp, dk_B=0.01,
                              P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                              n_mu_P=nmup, n_mu_B=10, n_phi_B=6, n_lp=40, n_ct=14, n_phi_loop=8)
        p_rows.append(dict(dk_P=dkp, n_mu_P=nmup, nkP=len(br["kP"]), sigma=marginalize_sigma(br["F_tot"], 0)))
    out["P_binning"] = p_rows
    print("  P binning sigma:", [(r["dk_P"], r["n_mu_P"], round(r["sigma"], 3)) for r in p_rows])

    # 4. Bispectrum triangle binning dk_B (+ one step beyond 0.010 -> 0.0075, 0.005!)
    dkB_vals = [0.025, 0.020, 0.015, 0.010, 0.0075, 0.005]
    dkB_rows = []
    for dkb in dkB_vals:
        br = build_bin_fisher(c, mm_b0, k_max_P=0.20, k_max_B=0.12, dk_P=0.005, dk_B=dkb,
                              P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                              n_mu_B=12, n_phi_B=8, n_lp=48, n_ct=16, n_phi_loop=8)
        dkB_rows.append(dict(dk_B=dkb, n_tri=len(br["tris"]), k_top=float(np.max(br["tris"])),
                             sigma_PB02=marginalize_sigma(br["F_tot"], 0)))
    out["B_triangle_binning"] = dkB_rows
    print("  B dk_B sigma:", [(r["dk_B"], r["n_tri"], round(r["sigma_PB02"], 3)) for r in dkB_rows])

    # 5. Exact 1-loop bispectrum partition-of-unity quadrature convergence (+1 step beyond prod. (48,14,10)!)
    from eft_models import _compute_B1loop_real_single
    b1l_cfgs = [(1.5, 28, 8, 8), (2.5, 36, 10, 8), (2.5, 48, 14, 10), (2.5, 64, 18, 12), (3.5, 80, 22, 14)]
    b1l_conv = []
    for lbl, zb, b1b, kb_t in [("PTC_z061", 0.61, 2.0, 0.15), ("MM_z2.4", mm_b0["z"], mm_b0["b1"], 0.15)]:
        mb = EFTBinModel(c, z=zb); cob = coevolution_biases(b1b)
        for pmax, lpn, ctn, phn in b1l_cfgs:
            u, wu = leggauss(lpn)
            lp = 0.5 * (np.log(pmax) - np.log(5e-4)) * u + 0.5 * (np.log(pmax) + np.log(5e-4))
            wlp = 0.5 * (np.log(pmax) - np.log(5e-4)) * wu
            ct, wct = leggauss(ctn)
            ph = np.linspace(0.0, 2.0 * np.pi, phn, endpoint=False)
            wph = np.full(phn, 2.0 * np.pi / phn)
            b222, b321i, b321ii, _ = _compute_B1loop_real_single(
                kb_t, kb_t, kb_t, lp, wlp, ct, wct, ph, wph, mb.lk_tab, mb.lP_tab,
                b1b, cob["b2"], cob["bG2"], cob["bGam3"], 0.0
            )
            b1l_conv.append(dict(bin=lbl, k=kb_t, p_max=pmax, lp_n=lpn, ct_n=ctn, ph_n=phn,
                                 B222=float(b222), B321_I=float(b321i), B321_II=float(b321ii),
                                 B1L_tot=float(b222 + b321i + b321ii)))
    out["B_1loop_quadrature"] = b1l_conv
    print("  B_1loop conv PTC(0.15):", [round(r["B1L_tot"]/1e7, 4) for r in b1l_conv if r["bin"]=="PTC_z061"])

    # 6. Comprehensive ALL-REDSHIFT-BIN triangle-binning convergence at production scale cuts
    #    Tests every individual redshift bin + combined survey for MegaMapper, DESI-Y5, Euclid, PTChallenge,
    #    plus multi-tracer and O(1) roadmap, comparing center-closed (M0) vs all-bin volume-weighted k_eff (M1)!
    print("  Running ALL-REDSHIFT-BIN triangle-binning convergence at production scale cuts...", flush=True)
    from scipy.integrate import dblquad
    def _exact_phase_vol(klo, khi):
        def integ(k2, k1):
            a = max(klo, k1 - k2)
            return 4.0 * np.pi**2 * k1 * k2 * (k2**2 - a**2) if k2 > a else 0.0
        v, _ = dblquad(integ, klo, khi, lambda k1: klo, lambda k1: k1, epsrel=1e-9)
        return float(v)

    def _slice_B0_from_br(br):
        n_par = len(br["param_names"]); nT = len(br["tris"]); nBl = len(br["B_ells"])
        Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)[:, :, [0]]
        invc = np.linalg.inv(br["cov_B_blocks"][:, [0], :][:, :, [0]])
        fb = np.einsum("bpi,bij,bqj->pq", Jr, invc, Jr)
        fb = 0.5 * (fb + fb.T)
        return dict(br, F_data=br["F_P"] + fb, F_tot=br["F_P"] + fb + br["F_prior"])

    all_bin_conv = {}
    survey_specs_conv = [
        ("MegaMapper_kB020", MEGAMAPPER, 0.25, 0.20, [0.020, 0.015, 0.010, 0.0075, 0.005, 0.0025]),
        ("DESI_Y5_kB015",    DESI_Y5,    0.18, 0.15, [0.020, 0.015, 0.010, 0.0075, 0.005]),
        ("Euclid_kB015",     EUCLID_LIKE, 0.20, 0.15, [0.020, 0.015, 0.010, 0.0075, 0.005]),
        ("Euclid_kB040",     EUCLID_LIKE, 0.20, 0.40, [0.020, 0.015, 0.010, 0.0075, 0.005]),
        ("MegaMapper_kB040", MEGAMAPPER, 0.25, 0.40, [0.020, 0.015, 0.010, 0.0075, 0.005]),
        ("PTChallenge_kB008", PTCHALLENGE, 0.14, 0.08, [0.020, 0.015, 0.010, 0.0075, 0.005]),
        ("PTChallenge_kB015", PTCHALLENGE, 0.14, 0.15, [0.020, 0.015, 0.010, 0.0075, 0.005]),
    ]
    for tag, sdict, kP, kB, dk_list in survey_specs_conv:
        sbins = c.finalize_survey(sdict)["bins"]
        V_ex = _exact_phase_vol(0.01, kB)
        pre_s = [
            build_bin_fisher(c, b, k_max_P=kP, k_max_B=0.0, dk_P=0.01, B_ells=(),
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)["precomputed"]
            for b in sbins
        ]
        rows_tag = []
        for mode_lbl, inc_open, use_keff in [("center_closed", False, False), ("all_bins_keff", True, True)]:
            # Skip 0.005 on kB=0.40 for M1 only? No, run all! Takes ~10s per survey.
            for dkb in dk_list:
                brs02 = [
                    build_bin_fisher(c, b, k_max_P=kP, k_max_B=kB, dk_P=0.01, dk_B=dkb,
                                     P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                     n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                                     precomputed=pr, include_open=inc_open, use_keff=use_keff)
                    for b, pr in zip(sbins, pre_s)
                ]
                brs0 = [_slice_B0_from_br(br) for br in brs02]
                V_frac = float(np.sum(brs02[0]["V123"] / brs02[0]["s123"]) / V_ex)
                per_bin_B0 = {b["label"]: marginalize_sigma(br["F_tot"], 0) for b, br in zip(sbins, brs0)}
                per_bin_B02 = {b["label"]: marginalize_sigma(br["F_tot"], 0) for b, br in zip(sbins, brs02)}
                comb_B0 = marginalize_sigma(combine_bins_fisher(brs0)["F_tot"], 0)
                comb_B02 = marginalize_sigma(combine_bins_fisher(brs02)["F_tot"], 0)
                rows_tag.append(dict(
                    mode=mode_lbl, dk_B=dkb, n_tri=len(brs02[0]["tris"]),
                    V_phase_frac=V_frac,
                    combined_B0=comb_B0, combined_B02=comb_B02,
                    per_bin_B0=per_bin_B0, per_bin_B02=per_bin_B02,
                ))
        all_bin_conv[tag] = rows_tag
        m0_r = [r for r in rows_tag if r["mode"] == "center_closed"]
        print(f"    {tag} (M0 B02): {[(r['dk_B'], round(r['combined_B02'], 2)) for r in m0_r]}", flush=True)

    # Multi-tracer & O(1) roadmap binning convergence checks
    mm_bins = c.finalize_survey(MEGAMAPPER)["bins"]
    b_mt0 = mm_bins[0]
    tr_sp = [
        dict(name="faint",  b1=b_mt0["b1"] - 0.6, nbar=0.7 * b_mt0["nbar"], b_psi_mode="zero"),
        dict(name="bright", b1=b_mt0["b1"] + 1.4, nbar=0.3 * b_mt0["nbar"], b_psi_mode="zero"),
    ]
    pre_mt = build_multitracer_bin_fisher(c, b_mt0, tr_sp, k_max_P=0.25, k_max_B=0.0, dk_P=0.01, B_ells=(),
                                          n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)["precomputed"]
    mt_conv_rows = []
    for kb, dks in [(0.20, [0.015, 0.010, 0.0075, 0.005]), (0.30, [0.015, 0.010, 0.0075])]:
        for dkb in dks:
            br_m = build_multitracer_bin_fisher(c, b_mt0, tr_sp, k_max_P=0.25, k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                                P_ells=(0, 2), B_ells=(0,), prior_preset="conservative",
                                                n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                                                precomputed=pre_mt)
            mt_conv_rows.append(dict(bin="MM_z2.4", k_max_B=kb, dk_B=dkb, n_tri=br_m["n_tri"],
                                     sigma_MT_PB0=marginalize_sigma(br_m["F_tot"], 0)))
    all_bin_conv["MT_MM_z2.4"] = mt_conv_rows

    rm_cfg = dict(label="StageV_V1000_z4.0", z_min=3.5, z_max=4.5, z=4.0, f_sky=None,
                  V=1000.0e9, nbar=2.0e-3, b1=4.8, sigma_v_kms=100.0, k_min=0.003)
    pre_rm = build_bin_fisher(c, rm_cfg, k_max_P=0.40, k_max_B=0.0, dk_P=0.01, B_ells=(),
                              n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)["precomputed"]
    rm_conv_rows = []
    for kb in [0.45, 0.60]:
        for dkb in [0.025, 0.015, 0.010, 0.0075]:
            br_r = build_bin_fisher(c, rm_cfg, k_max_P=0.40, k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                    P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                    n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=10, n_phi_B=6,
                                    precomputed=pre_rm)
            rm_conv_rows.append(dict(config="StageV_V1000_z4.0", k_max_B=kb, dk_B=dkb, n_tri=len(br_r["tris"]),
                                     sigma_PB02=marginalize_sigma(br_r["F_tot"], 0)))
    all_bin_conv["Roadmap_V1000_z4"] = rm_conv_rows
    out["B_triangle_binning_all_bins"] = all_bin_conv

    save_json("convergence_tables.json", out)
    return out


def section_C_and_D_forecasts(c):
    print("\n=== SECTION C & D: Literature Anchors & Main Survey Forecasts ===")
    out = {}
    ptc = c.finalize_survey(PTCHALLENGE)["bins"][0]
    desi = c.finalize_survey(DESI_Y5)["bins"]
    euclid = c.finalize_survey(EUCLID_LIKE)["bins"]
    mm = c.finalize_survey(MEGAMAPPER)["bins"]
    mm_s21 = c.finalize_survey(MEGAMAPPER_SAILER21)["bins"]
    mm_id = c.finalize_survey(MEGAMAPPER_IDEAL)["bins"]

    # C1: PTChallenge anchor (arXiv:2507.22110 Table 2: kmax=0.06->100, 0.08->68, 0.13->78, 0.15->59)
    ptc_pre = build_bin_fisher(c, ptc, k_max_P=0.14, k_max_B=0.0, dk_P=0.01, B_ells=(),
                               n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)["precomputed"]
    ptc_rows = []
    for kb in [0.06, 0.08, 0.13, 0.15, 0.17, 0.20]:
        br = build_bin_fisher(c, ptc, k_max_P=0.14, k_max_B=kb, dk_P=0.01, dk_B=0.005,
                              P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                              n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                              precomputed=ptc_pre)
        s_cons = marginalize_sigma(br["F_tot"], 0)
        pmap_w = default_priors(ptc["b1"], ptc["z"], "conservative_bpsi_wide", c)
        Fpw = np.zeros_like(br["F_prior"])
        for ip, pn in enumerate(br["param_names"]):
            if pn in pmap_w and np.isfinite(pmap_w[pn]):
                Fpw[ip, ip] = 1.0 / pmap_w[pn]**2
        ptc_rows.append(dict(
            k_max_B=kb, n_tri=len(br["tris"]),
            sigma_treeB_cons=s_cons,
            sigma_treeB_wide_bpsi=marginalize_sigma(br["F_data"] + Fpw, 0),
        ))
    out["ptchallenge_anchor"] = ptc_rows
    print("  PTChallenge tree-B sigma vs kmax (dk_B=0.005):", [(r["k_max_B"], round(r["sigma_treeB_cons"], 1)) for r in ptc_rows], flush=True)

    # C2: Survey comparison — MegaMapper A/B/C (2211.14899: 23, 22, 17 at k_max^B ~ 0.20) at converged dk_B=0.005
    print("  Running MegaMapper A/B/C benchmark (2211.14899 & 2307.04992 comparison, dk_B=0.005)...", flush=True)
    brs_mm_A = [
        build_bin_fisher(c, b, k_max_P=0.25, k_max_B=0.20, dk_P=0.01, dk_B=0.005,
                         P_ells=(0, 2, 4), B_ells=(0,), vary_cosmo=True,
                         prior_preset="conservative", n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
        for b in mm
    ]
    s_mm_A = marginalize_sigma(combine_bins_fisher(brs_mm_A, share_bias=False)["F_tot"], 0)
    cmb_pr = dict(h=0.0054, omega_c=0.0012, omega_b=0.00015, ln10As=0.014, n_s=0.0042)
    s_mm_A_cmb = marginalize_sigma(combine_bins_fisher(brs_mm_A, share_bias=False, ext_cosmo_prior=cmb_pr)["F_tot"], 0)
    # Reuse brs_mm_A precomputed loops for fixed-cosmo B0+B2+B4 variants!
    brs_mm_B024 = [
        build_bin_fisher(c, b, k_max_P=0.25, k_max_B=0.20, dk_P=0.01, dk_B=0.005,
                         P_ells=(0, 2, 4), B_ells=(0, 2, 4), vary_cosmo=False,
                         prior_preset="conservative", n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                         precomputed=ba["precomputed"])
        for b, ba in zip(mm, brs_mm_A)
    ]
    def _eval_mm_variant(keep_ells, pr_name, share_bias=False):
        brs_tmp = []
        for b, br in zip(mm, brs_mm_B024):
            n_par = len(br["param_names"]); nT = len(br["tris"]); nBl = len(br["B_ells"])
            idx = [br["B_ells"].index(e) for e in keep_ells]
            Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)[:, :, idx]
            cov_s = br["cov_B_blocks"][:, idx, :][:, :, idx]
            invc_s = np.linalg.inv(cov_s)
            fb = np.einsum("bpi,bij,bqj->pq", Jr, invc_s, Jr)
            fb = 0.5 * (fb + fb.T)
            pmap = default_priors(b["b1"], b["z"], pr_name, c)
            Fp = np.zeros_like(br["F_prior"])
            for ip, pn in enumerate(br["param_names"]):
                if pn in pmap and np.isfinite(pmap[pn]):
                    Fp[ip, ip] = 1.0 / pmap[pn]**2
            brs_tmp.append(dict(br, F_data=br["F_P"] + fb, F_prior=Fp, F_tot=br["F_P"] + fb + Fp))
        return marginalize_sigma(combine_bins_fisher(brs_tmp, share_bias=share_bias)["F_tot"], 0)
    s_mm_B = _eval_mm_variant((0,), "conservative")
    s_mm_C = _eval_mm_variant((0,), "tight_quad")
    s_mm_B_02 = _eval_mm_variant((0, 2), "conservative")
    s_mm_B_024 = _eval_mm_variant((0, 2, 4), "conservative")
    s_mm_B_shared = _eval_mm_variant((0,), "conservative", share_bias=True)
    s_mm_B_sbp = _eval_mm_variant((0, 2), "sbp")
    s_mm_B_widebp = _eval_mm_variant((0, 2), "conservative_bpsi_wide")
    s_mm_B_flat = _eval_mm_variant((0, 2), "flat")
    # Also evaluate exact 2211.14899 FoG-matched comparison (kP=0.45, kB=0.25) at converged dk_B=0.005!
    brs_mm_fog = [
        build_bin_fisher(c, b, k_max_P=0.45, k_max_B=0.25, dk_P=0.01, dk_B=0.005,
                         P_ells=(0, 2, 4), B_ells=(0,), vary_cosmo=False,
                         prior_preset="conservative", n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
        for b in mm
    ]
    comb_fog = combine_bins_fisher(brs_mm_fog)
    s_mm_fog_full = marginalize_sigma(comb_fog["F_tot"], 0)
    mask_22 = np.array([all(d not in pn for d in ("b_grad", "A_shot", "a1_st", "a6_st")) for pn in comb_fog["param_names"]])
    mask_q = np.array([all(d not in pn for d in ("b2", "bG2")) for pn in comb_fog["param_names"]])
    s_mm_fog_22B = marginalize_sigma(comb_fog["F_tot"], 0, mask_22)
    s_mm_fog_22C = marginalize_sigma(comb_fog["F_tot"], 0, mask_22 & mask_q)
    s_mm_fog_CV = marginalize_sigma(comb_fog["F_data"], 0, np.arange(len(comb_fog["param_names"])) == 0)

    # C3: Direct quantitative comparison / ablation against Bragança et al. (arXiv:2307.04992)
    #     MMo (Table 3 & 7, ~131.4M gals, 2 eff bins, k_max^Tree=(0.14,0.28), k_max^P=(0.36,0.76->0.50))
    #     MMp (Table 8, fiducial Ferraro Tab 2, 2 eff bins, k_max^Tree=(0.12,0.21), k_max^P=(0.31,0.57->0.50))
    #     DESI ELG (Table 2 & 6, ~17.0M gals, 2 eff bins, k_max^Tree=(0.08,0.09), k_max^P=(0.18,0.23))
    print("  Running arXiv:2307.04992 assumption-ablation comparison (dk_B=0.005)...", flush=True)
    pr_2307_base = dict(
        b2=2.0, bG2=2.0, bGam3=2.0, b_psi=5.0,
        b_grad=4.0, e1=4.0, c1=4.0, c2=4.0, c4=4.0, c_tilde=4.0,
        P_shot=1e-12, B_shot=2.0, A_shot=1e-12, a0=2.0, a2=2.0, a1_st=2.0, a6_st=2.0,
    )
    def _run_2307_case(bins_spec, kPs, kBs):
        brs_c = [
            build_bin_fisher(c, b, k_max_P=kp, k_max_B=kb, dk_P=0.01, dk_B=0.005,
                             P_ells=(0, 2, 4), B_ells=(0, 2, 4), prior_preset="conservative",
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
            for b, kp, kb in zip(bins_spec, kPs, kBs)
        ]
        comb_c = combine_bins_fisher(brs_c)
        s_cons = marginalize_sigma(comb_c["F_tot"], 0)
        mask_st = np.array([all(x not in pn for x in ("P_shot", "A_shot")) for pn in comb_c["param_names"]])
        s_fixst = marginalize_sigma(comb_c["F_tot"], 0, mask_st)
        brs_p = []
        for b, br in zip(bins_spec, brs_c):
            pm = dict(pr_2307_base, b1=0.8 * b["b1"])
            Fp = np.zeros_like(br["F_prior"])
            for ip, pn in enumerate(br["param_names"]):
                if pn in pm and np.isfinite(pm[pn]):
                    Fp[ip, ip] = 1.0 / pm[pn]**2
            brs_p.append(dict(br, F_prior=Fp, F_tot=br["F_data"] + Fp))
        s_2307p = marginalize_sigma(combine_bins_fisher(brs_p)["F_tot"], 0)
        return dict(sigma_cons=s_cons, sigma_fixed_lead_stoch=s_fixst, sigma_2307_like_priors=s_2307p)

    mmo_2bin = [
        dict(label="MMo_Bin1", z_min=1.75, z_max=3.25, z=2.4, f_sky=None, V=81.8e9, nbar=1.8e-3, b1=3.1, sigma_v_kms=100.0, k_min=0.003),
        dict(label="MMo_Bin2", z_min=3.25, z_max=5.25, z=4.3, f_sky=None, V=97.7e9, nbar=1.1e-4, b1=6.3, sigma_v_kms=100.0, k_min=0.003),
    ]
    mmp_2bin = [
        dict(label="MMp_Bin1", z_min=1.75, z_max=3.25, z=2.1, f_sky=None, V=81.8e9, nbar=8.8e-4, b1=2.7, sigma_v_kms=100.0, k_min=0.003),
        dict(label="MMp_Bin2", z_min=3.25, z_max=5.25, z=4.3, f_sky=None, V=97.7e9, nbar=8.4e-5, b1=4.0, sigma_v_kms=100.0, k_min=0.003),
    ]
    desi_2307 = [
        dict(label="DESI_ELG_B1", z_min=0.6, z_max=1.1, z=0.84, f_sky=None, V=18.05e9, nbar=8.0e-4, b1=1.3, sigma_v_kms=250.0, k_min=0.005),
        dict(label="DESI_ELG_B2", z_min=1.1, z_max=1.7, z=1.23, f_sky=None, V=33.48e9, nbar=3.2e-4, b1=1.5, sigma_v_kms=250.0, k_min=0.005),
    ]
    lit_2307 = dict(
        MMo_2bin_treeB_our_code=_run_2307_case(mmo_2bin, [0.36, 0.50], [0.14, 0.28]),
        MMp_2bin_treeB_our_code=_run_2307_case(mmp_2bin, [0.31, 0.50], [0.12, 0.21]),
        DESI_ELG_2bin_treeB_our_code=_run_2307_case(desi_2307, [0.18, 0.23], [0.08, 0.09]),
        ref_2307_04992=dict(
            MMo_treeB=23.4, MMo_1LB=17.7, MMo_1LB_pp=16.0, MMo_1LB_pp_gp=12.6, MMo_fixed_bias=3.6, MMo_zero_shot=5.4,
            MMp_treeB=40.8, MMp_1LB=32.9, MMp_1LB_pp=29.5, MMp_1LB_pp_gp=23.0,
            DESI_ELG_treeB=142.0, DESI_ELG_1LB=114.0, DESI_ELG_1LB_pp=91.5, DESI_ELG_1LB_pp_gp=77.0,
        ),
    )
    out["literature_2307_04992_comparison"] = lit_2307
    print("  2307.04992 ablation:", {k: {kk: round(vv, 2) for kk, vv in v.items()} for k, v in lit_2307.items() if "our_code" in k}, flush=True)
    out["assumption_waterfall"] = compute_literature_waterfall(c, lit_2307=lit_2307, s_fid_B0=s_mm_B, s_fid_B024=s_mm_B_024)

    out["megamapper_benchmark"] = dict(
        sample="Ferraro+19 Table 2 (fiducial, ~29.0M galaxies)",
        k_max_P=0.25, k_max_B=0.20, dk_B=0.005,
        MM_A_free_cosmo=s_mm_A,
        MM_A_plus_Planck=s_mm_A_cmb,
        MM_B_fixed_cosmo=s_mm_B,
        MM_C_tight_quad=s_mm_C,
        MM_B_B02=s_mm_B_02,
        MM_B_B024=s_mm_B_024,
        MM_B_shared_bias=s_mm_B_shared,
        MM_B_B02_sbp=s_mm_B_sbp,
        MM_B_B02_wide_bpsi=s_mm_B_widebp,
        MM_B_B02_flat=s_mm_B_flat,
        MM_FoG_kP045_kB025_full18=s_mm_fog_full,
        MM_FoG_kP045_kB025_2211nuis_B=s_mm_fog_22B,
        MM_FoG_kP045_kB025_2211nuis_C=s_mm_fog_22C,
        MM_FoG_kP045_kB025_CV_floor=s_mm_fog_CV,
        ref_2211_14899=dict(A=23, B=22, C=17, Planck18=47, SO=27, CMB_S4=21),
    )
    print("  MegaMapper bench (Ferraro+19 Tab. 2):", {k: round(v, 2) if isinstance(v, float) else v for k, v in out["megamapper_benchmark"].items()})

    # C2b: Side-by-side comparison of all published MegaMapper sample specifications at kP=0.25, kB=0.20, dkB=0.005
    print("  Running published MegaMapper sample bracket (Tab. 2, Sailer+21, Tab. 1 40M, Tab. 1 ideal, bin-avg)...", flush=True)
    def _bin_avg_nbar(z_tab, n_tab, b):
        def dNdz(z):
            n = float(np.exp(np.interp(z, z_tab, np.log(n_tab))))
            dVdz = 4.0 * np.pi * b["f_sky"] * c.chi(z)**2 / (c.E(z) * (100.0 / 299792.458))
            return n * dVdz
        val, _ = quad(dNdz, b["z_min"], b["z_max"])
        return float(val / b["V"])

    ng_tab1_m = sum(b["V"] * b["nbar"] for b in mm_id) / 1e6
    mm_pub_specs = [
        ("Ferraro19_Tab2_fid", mm),
        ("Ferraro19_Tab2_binavg", [dict(b, nbar=_bin_avg_nbar(FERRARO19_TAB2_Z, FERRARO19_TAB2_N, b)) for b in mm]),
        ("Sailer21_Tab2_Eq3", mm_s21),
        ("Sailer21_binavg_Eq3", [dict(b, nbar=_bin_avg_nbar(FERRARO19_TAB2_Z, FERRARO19_TAB2_N, b)) for b in mm_s21]),
        ("Ferraro19_Tab1_rescaled_40M", [dict(b, nbar=b["nbar"] * (40.0 / ng_tab1_m)) for b in mm_id]),
        ("Ferraro19_Tab1_ideal", mm_id),
        ("Ferraro19_Tab1_binavg", [dict(b, nbar=_bin_avg_nbar(FERRARO19_TAB1_Z, FERRARO19_TAB1_N, b)) for b in mm_id]),
    ]
    pub_rows = []
    for slbl, sb in mm_pub_specs:
        brs_p02 = [
            build_bin_fisher(c, b, k_max_P=0.25, k_max_B=0.20, dk_P=0.01, dk_B=0.005,
                             P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
            for b in sb
        ]
        def _sp_sig(keep, pr):
            tmp = []
            for b, br in zip(sb, brs_p02):
                n_par = len(br["param_names"]); nT = len(br["tris"]); nBl = len(br["B_ells"])
                idx = [br["B_ells"].index(e) for e in keep]
                Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)[:, :, idx]
                invc = np.linalg.inv(br["cov_B_blocks"][:, idx, :][:, :, idx])
                fb = np.einsum("bpi,bij,bqj->pq", Jr, invc, Jr); fb = 0.5 * (fb + fb.T)
                pmap = default_priors(b["b1"], b["z"], pr, c)
                Fp = np.zeros_like(br["F_prior"])
                for ip, pn in enumerate(br["param_names"]):
                    if pn in pmap and np.isfinite(pmap[pn]):
                        Fp[ip, ip] = 1.0 / pmap[pn]**2
                tmp.append(dict(br, F_data=br["F_P"] + fb, F_prior=Fp, F_tot=br["F_P"] + fb + Fp))
            return marginalize_sigma(combine_bins_fisher(tmp)["F_tot"], 0)
        pub_rows.append(dict(
            sample=slbl,
            Ng_M=float(sum(b["V"] * b["nbar"] for b in sb) / 1e6),
            nbar_1e4=[float(b["nbar"] * 1e4) for b in sb],
            b1=[float(b["b1"]) for b in sb],
            B0_cons=_sp_sig((0,), "conservative"),
            B02_cons=_sp_sig((0, 2), "conservative"),
            B0_sbp=_sp_sig((0,), "sbp"),
            B02_sbp=_sp_sig((0, 2), "sbp"),
            B0_tq=_sp_sig((0,), "tight_quad"),
            B02_tq=_sp_sig((0, 2), "tight_quad"),
            B02_ta=_sp_sig((0, 2), "tight_all_bias"),
            B02_cv=_sp_sig((0, 2), "fixed_bias"),
        ))
    out["megamapper_published_samples"] = pub_rows
    print("  Published MM samples (B0 / B02 cons):", [(r["sample"], round(r["Ng_M"], 1), round(r["B0_cons"], 2), round(r["B02_cons"], 2)) for r in pub_rows], flush=True)

    # D1: Full sweep sigma(fNL_eq) vs k_max_B, observable, and prior preset across DESI-Y5, Euclid, and all 3 published MegaMapper samples
    kmax_list = [0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.25, 0.30, 0.40]
    priors_list = ["conservative", "conservative_bpsi_wide", "sbp", "tight_quad", "tight_all_bias", "fixed_bias"]
    surveys = [
        ("DESI_Y5", desi, 0.18),
        ("Euclid", euclid, 0.20),
        ("MegaMapper", mm, 0.25),
        ("MegaMapper_Sailer21", mm_s21, 0.25),
        ("MegaMapper_Ideal", mm_id, 0.25),
    ]
    sweep = {}
    for sname, sbins, kP in surveys:
        print(f"  Sweeping {sname}...", flush=True)
        s_out = []
        # Precompute P loops once per bin
        pre_bins = []
        for b in sbins:
            br0 = build_bin_fisher(c, b, k_max_P=kP, k_max_B=0.0, dk_P=0.01, B_ells=(),
                                   prior_preset="conservative", n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)
            pre_bins.append(br0)
        # P-only row
        p_only = {}
        for pr in priors_list:
            brs_p = []
            for b, br0 in zip(sbins, pre_bins):
                pmap = default_priors(b["b1"], b["z"], pr, c)
                Fp = np.zeros_like(br0["F_prior"])
                for ip, pn in enumerate(br0["param_names"]):
                    if pn in pmap and np.isfinite(pmap[pn]):
                        Fp[ip, ip] = 1.0 / pmap[pn]**2
                brs_p.append(dict(br0, F_data=br0["F_P"], F_prior=Fp, F_tot=br0["F_P"] + Fp))
            comb = combine_bins_fisher(brs_p)
            p_only[pr] = marginalize_sigma(comb["F_tot"], 0)
        sweep[sname + "_P_only"] = p_only

        # Build k_max_B=0.40 ONCE per bin at uniform converged dk_B=0.005 and slice exact subsets
        # (all kmax_list values are exact integer multiples of 0.005 above k_min=0.01, so tris[:,0] < kb is bit-for-bit identical!).
        dkb_k = 0.005
        brs_40 = [
            build_bin_fisher(c, b, k_max_P=kP, k_max_B=0.40, dk_P=0.01, dk_B=dkb_k,
                             P_ells=(0, 2, 4), B_ells=(0, 2, 4), prior_preset="conservative",
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                             precomputed=br0["precomputed"])
            for b, br0 in zip(sbins, pre_bins)
        ]

        def slice_B_kmax(br, kb_cut, keep_ells):
            n_par = len(br["param_names"]); nT_all = len(br["tris"]); nBl = len(br["B_ells"])
            m = br["tris"][:, 0] < kb_cut - 1e-9
            nT = int(np.sum(m))
            if nT == 0:
                return np.zeros((n_par, n_par)), 0
            idx = [br["B_ells"].index(e) for e in keep_ells]
            Jr = br["J_B"].reshape(n_par, nBl, nT_all)[:, :, m].transpose(2, 0, 1)[:, :, idx]
            cov_s = br["cov_B_blocks"][m][:, idx, :][:, :, idx]
            invc_s = np.linalg.inv(cov_s)
            F = np.einsum("bpi,bij,bqj->pq", Jr, invc_s, Jr)
            return 0.5 * (F + F.T), nT

        for kb in kmax_list:
            row = dict(k_max_B=kb, n_tri_per_bin=0, B0={}, B02={}, B024={})
            for obs_lbl, keep in [("B0", (0,)), ("B02", (0, 2)), ("B024", (0, 2, 4))]:
                sliced = [slice_B_kmax(br, kb, keep) for br in brs_40]
                FBs = [x[0] for x in sliced]
                row["n_tri_per_bin"] = sliced[0][1]
                for pr in priors_list:
                    brs_p = []
                    for b, br, fb in zip(sbins, brs_40, FBs):
                        pmap = default_priors(b["b1"], b["z"], pr, c)
                        Fp = np.zeros_like(br["F_prior"])
                        for ip, pn in enumerate(br["param_names"]):
                            if pn in pmap and np.isfinite(pmap[pn]):
                                Fp[ip, ip] = 1.0 / pmap[pn]**2
                        brs_p.append(dict(br, F_data=br["F_P"] + fb, F_prior=Fp, F_tot=br["F_P"] + fb + Fp))
                    comb = combine_bins_fisher(brs_p)
                    row[obs_lbl][pr] = marginalize_sigma(comb["F_tot"], 0)
            s_out.append(row)
        sweep[sname] = s_out
    out["kmax_prior_sweep"] = sweep

    # D2: Explicit b_psi prior sweep (0 -> inf) at BOTH fNL=0 and fNL=50 (so d/db_psi != 0!) at converged dk_B=0.005
    print("  Running b_psi prior sweep (arXiv:2511.14677 vs arXiv:2512.04266, dk_B=0.005)...", flush=True)
    bp_sigmas = [0.001, 5.0, 20.0, 50.0, 200.0, 500.0, 1000.0, 5000.0, np.inf]
    bp_sweep = {}
    for sname, sbins, kP, kB in [("DESI_Y5", desi, 0.18, 0.15), ("MegaMapper", mm, 0.25, 0.20)]:
        pre_bp = [
            build_bin_fisher(c, b, k_max_P=kP, k_max_B=0.0, dk_P=0.01, B_ells=(),
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)["precomputed"]
            for b in sbins
        ]
        for fid_mode, fNL_fid, tag in [
            ("zero", 0.0, "zero_fNL0"),
            ("field_level", 0.0, "field_level_fNL0"),
            ("field_level", 50.0, "field_level_fNL50"),
        ]:
            rows = []
            brs_base = [
                build_bin_fisher(c, b, k_max_P=kP, k_max_B=kB, dk_P=0.01, dk_B=0.005,
                                 P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                 b_psi_mode=fid_mode, override_params={"fNL_eq": fNL_fid},
                                 n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                                 precomputed=pr_c)
                for b, pr_c in zip(sbins, pre_bp)
            ]
            for sbp in bp_sigmas:
                brs_p = []
                for b, br in zip(sbins, brs_base):
                    pmap = default_priors(b["b1"], b["z"], "conservative", c)
                    pmap["b_psi"] = sbp
                    Fp = np.zeros_like(br["F_prior"])
                    for ip, pn in enumerate(br["param_names"]):
                        if pn in pmap and np.isfinite(pmap[pn]):
                            Fp[ip, ip] = 1.0 / pmap[pn]**2
                    brs_p.append(dict(br, F_prior=Fp, F_tot=br["F_data"] + Fp))
                comb = combine_bins_fisher(brs_p)
                rows.append(dict(sigma_bpsi="inf" if not np.isfinite(sbp) else float(sbp),
                                 sigma_fNL_eq=marginalize_sigma(comb["F_tot"], 0)))
            bp_sweep[f"{sname}_{tag}"] = rows
    out["b_psi_sweep"] = bp_sweep

    # D3: Greedy marginalization (arXiv:2603.22415 analogue!) for MegaMapper z=2.4 & DESI LRG2 at dk_B=0.005
    print("  Running greedy marginalization (dk_B=0.005)...")
    greedy = {}
    for lbl, bcfg, kP, kB in [("DESI_LRG2", desi[2], 0.18, 0.15), ("MM_z2.4", mm[0], 0.25, 0.20)]:
        br_g = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
        ord_pb, sig_pb = greedy_marginalization(br_g["F_tot"], br_g["param_names"], 0)
        # Also with wide flat priors to see true raw degeneracy order!
        ord_flat, sig_flat = greedy_marginalization(br_g["F_data"], br_g["param_names"], 0)
        greedy[lbl] = dict(
            conservative_order=ord_pb, conservative_sigmas=sig_pb,
            flat_order=ord_flat, flat_sigmas=sig_flat,
        )
    out["greedy_marginalization"] = greedy

    # D4: Multi-tracer (2-tracer split conserving total nbar in MM_z2.4 & MM_z3.2) at converged binning!
    print("  Running exact 2-tracer P+B forecasts (dk_B=0.005 at <=0.20, 0.010 at 0.30)...", flush=True)
    mt_rows = []
    mt_matched_rows = []
    drop_st = {"B_shot", "A_shot", "a1_st", "a6_st", "a0", "a2", "c_tilde"}
    for idx_b in [0, 1]:
        b = mm[idx_b]
        n_tot = b["nbar"]
        tr_split = [
            dict(name="faint",  b1=b["b1"] - 0.6, nbar=0.7 * n_tot, b_psi_mode="zero"),
            dict(name="bright", b1=b["b1"] + 1.4, nbar=0.3 * n_tot, b_psi_mode="zero"),
        ]
        tr_same = [
            dict(name="faint",  b1=b["b1"], nbar=0.7 * n_tot, b_psi_mode="zero"),
            dict(name="bright", b1=b["b1"], nbar=0.3 * n_tot, b_psi_mode="zero"),
        ]
        pre_st = build_bin_fisher(c, b, k_max_P=0.25, k_max_B=0.0, dk_P=0.01, B_ells=(),
                                  n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=12)["precomputed"]
        pre_mt = build_multitracer_bin_fisher(c, b, tr_split, k_max_P=0.25, k_max_B=0.0, dk_P=0.01, B_ells=(),
                                              n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=16)["precomputed"]
        for kb in [0.15, 0.20, 0.30]:
            dkb = 0.005 if kb <= 0.20 else 0.010
            br_st = build_bin_fisher(c, b, k_max_P=0.25, k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                     P_ells=(0, 2), B_ells=(0,), prior_preset="conservative",
                                     n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=12, n_mu_B=10, n_phi_B=6,
                                     precomputed=pre_st)
            br_mt = build_multitracer_bin_fisher(c, b, tr_split, k_max_P=0.25, k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                                 P_ells=(0, 2), B_ells=(0,), prior_preset="conservative",
                                                 n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=16, n_mu_B=10, n_phi_B=6,
                                                 precomputed=pre_mt)
            br_same = build_multitracer_bin_fisher(c, b, tr_same, k_max_P=0.25, k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                                   P_ells=(0, 2), B_ells=(0,), prior_preset="conservative",
                                                   n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=16, n_mu_B=10, n_phi_B=6,
                                                   precomputed=pre_mt)
            # Re-evaluate SBP prior on exact same F_data (no redundant Jacobian!)
            pmap_st_sbp = default_priors(b["b1"], b["z"], "sbp", c)
            Fp_st_sbp = np.zeros_like(br_st["F_prior"])
            for ip, pn in enumerate(br_st["param_names"]):
                if pn in pmap_st_sbp and np.isfinite(pmap_st_sbp[pn]):
                    Fp_st_sbp[ip, ip] = 1.0 / pmap_st_sbp[pn]**2
            pmap_mt_sbp = default_priors(tr_split[0]["b1"], b["z"], "sbp", c)
            Fp_mt_sbp = np.zeros_like(br_mt["F_prior"])
            for ip, nm in enumerate(br_mt["param_names"]):
                pnm = nm.split(":")[1] if ":" in nm else nm
                if pnm in pmap_mt_sbp and np.isfinite(pmap_mt_sbp[pnm]):
                    Fp_mt_sbp[ip, ip] = 1.0 / pmap_mt_sbp[pnm]**2
            s_st_cons = marginalize_sigma(br_st["F_tot"], 0)
            s_mt_cons = marginalize_sigma(br_mt["F_tot"], 0)
            s_st_sbp = marginalize_sigma(br_st["F_data"] + Fp_st_sbp, 0)
            s_mt_sbp = marginalize_sigma(br_mt["F_data"] + Fp_mt_sbp, 0)
            m_st = np.array([pn not in drop_st for pn in br_st["param_names"]])
            st_matched = float(marginalize_sigma(br_st["F_tot"], 0, m_st))
            mt_same = float(marginalize_sigma(br_same["F_tot"], 0))
            mt_rows.append(dict(
                bin=b["label"], z=b["z"], k_max_B=kb, dk_B=dkb, n_tri=br_mt["n_tri"],
                ST_P_cons=marginalize_sigma(br_st["F_P"] + br_st["F_prior"], 0),
                MT_P_cons=marginalize_sigma(br_mt["F_P"] + br_mt["F_prior"], 0),
                ST_PB0_cons=s_st_cons,
                MT_PB0_cons=s_mt_cons,
                ST_PB0_sbp=s_st_sbp,
                MT_PB0_sbp=s_mt_sbp,
                gain_cons=s_st_cons / s_mt_cons,
                gain_sbp=s_st_sbp / s_mt_sbp,
            ))
            mt_matched_rows.append(dict(
                bin=b["label"], k_max_B=kb, dk_B=dkb,
                ST_full_cons=s_st_cons,
                ST_matched_Poisson=st_matched,
                MT_same_b1_Poisson=mt_same,
                MT_PB0_cons=s_mt_cons,
                gain_vs_ST_matched=st_matched / s_mt_cons,
                gain_vs_MT_same=mt_same / s_mt_cons,
                raw_MT_gain_vs_full=s_st_cons / s_mt_cons,
            ))
    out["multitracer"] = mt_rows
    print("  Multi-tracer gains (cons):", [(r["bin"], r["k_max_B"], round(r["gain_cons"], 2)) for r in mt_rows])
    save_json("multitracer_matched.json", mt_matched_rows)
    print("  MT matched (vs ST_m / vs MT_same):", [(x["bin"], x["k_max_B"], round(x["gain_vs_ST_matched"], 2), round(x["gain_vs_MT_same"], 2)) for x in mt_matched_rows])

    out["extra_robustness"] = compute_extra_robustness(c)

    save_json("forecasts_summary.json", out)
    return out


def section_E_modelling_bias(c):
    print("\n=== SECTION E: Modelling-Bias Budget (1L, 2L, IR/Bulk Flow, FoG, b_psi, NG cov, 2LPT Mock) ===")
    out = {}
    ptc = c.finalize_survey(PTCHALLENGE)["bins"][0]
    desi = c.finalize_survey(DESI_Y5)["bins"]
    mm = c.finalize_survey(MEGAMAPPER)["bins"]

    # E1: Exact 1-loop bispectrum omission bias (tree-level B fit to tree + exact 1L real-space B_222 + B_321^I + B_321^II)
    # Test at z=0.61 (PTChallenge), z=0.71 (DESI LRG2), z=2.4 (MM_z2.4), z=3.2 (MM_z3.2)
    b1L_rows = []
    for lbl, bcfg, kP, kmax_B_max in [
        ("PTC_z061", ptc, 0.14, 0.17),
        ("DESI_LRG2", desi[2], 0.18, 0.18),
        ("MM_z2.4", mm[0], 0.25, 0.25),
        ("MM_z3.2", mm[1], 0.25, 0.25),
    ]:
        print(f"  Computing exact 1-loop bispectrum truth for {lbl} up to kmax={kmax_B_max} (dk_B=0.010)...", flush=True)
        dkb = 0.010  # converged triangle binning for exact 3D 1-loop bispectrum evaluation
        br_full = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kmax_B_max, dk_P=0.01, dk_B=dkb,
                                   P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                   n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
        p_tr = dict(br_full["params"], b3=0.0)
        rsd_boost = (1.0 + br_full["model"].f / (3.0 * bcfg["b1"])) ** 3
        b1L_cache = {}
        def get_1L_arr(tris_arr):
            miss = []
            keys = []
            for t in tris_arr:
                ky = (round(float(t[0]), 6), round(float(t[1]), 6), round(float(t[2]), 6))
                keys.append(ky)
                if ky not in b1L_cache:
                    miss.append((ky, t))
            if miss:
                uniq_m = {}
                for ky, t in miss:
                    if ky not in uniq_m:
                        uniq_m[ky] = t
                m_keys = list(uniq_m.keys())
                m_arr = np.array([uniq_m[ky] for ky in m_keys], dtype=float)
                comp = br_full["model"].eval_B1loop_real(m_arr, p_tr, include_B411=False, lp_n=48, ct_n=14, ph_n=10, p_max=2.5)
                for ky, row_c in zip(m_keys, comp):
                    b1L_cache[ky] = float(np.sum(row_c[:3]))
            return np.array([b1L_cache[ky] for ky in keys], dtype=float)

        for kb in [0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.25]:
            if kb > kmax_B_max + 1e-6:
                continue
            br_k = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                    P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                                    n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                                    precomputed=br_full["precomputed"])
            if len(br_k["tris"]) < 3:
                continue
            dB_sub = get_1L_arr(br_k["tris"])
            dB_sub_rsd = dB_sub * rsd_boost
            for pr in ["conservative", "sbp", "tight_quad"]:
                pmap = default_priors(bcfg["b1"], bcfg["z"], pr, c)
                Fp = np.zeros_like(br_k["F_prior"])
                for ip, pn in enumerate(br_k["param_names"]):
                    if pn in pmap and np.isfinite(pmap[pn]):
                        Fp[ip, ip] = 1.0 / pmap[pn]**2
                br_p = dict(br_k, F_prior=Fp, F_tot=br_k["F_data"] + Fp)
                dt_r, sig_r = compute_fisher_bias(br_p, delta_B=dB_sub)
                dt_rsd, sig_rsd = compute_fisher_bias(br_p, delta_B=dB_sub_rsd)
                b1L_rows.append(dict(
                    bin=lbl, z=bcfg["z"], k_max_B=kb, prior=pr,
                    sigma=float(sig_r[0]),
                    delta_fNL_real=float(dt_r[0]),
                    ratio_real=float(dt_r[0] / sig_r[0]),
                    delta_fNL_rsd_est=float(dt_rsd[0]),
                    ratio_rsd_est=float(dt_rsd[0] / sig_rsd[0]),
                    median_B1L_over_Btree=float(np.median(np.abs(dB_sub) / np.maximum(np.abs(br_k["dB0"]), 1e-30))),
                ))
    out["omitted_1loop_B_bias"] = b1L_rows
    print("  1L bias samples (cons):", [(r["bin"], r["k_max_B"], round(r["delta_fNL_real"], 1), round(r["ratio_real"], 2))
                                        for r in b1L_rows if r["prior"] == "conservative" and r["k_max_B"] in (0.08, 0.12, 0.15, 0.20, 0.25)])

    # E2: Calibrated 2-loop bispectrum bias envelope (anchored to PTChallenge arXiv:2507.22110 Table 2!)
    # EFT power-counting ansatz (Baldauf+16): B_2L(k1,k2,k3) = c_2L * B_tree * (k_rms / k_NL_eff(z))^n_2L
    # where k_rms = sqrt((k1^2+k2^2+k3^2)/3), and k_NL_eff(z) = k_NL(Delta^2=1, z) scaled so
    # at z=0.61 (k_NL=0.457 h/Mpc) and n_2L = 3.3 (LCDM slope n_eff ~ -1.7: 2*(3+n_eff) ~ 2.6-3.3 -> test n=3.3 and n=4.0!).
    # Calibrate c_2L on PTChallenge z=0.61 at k_max=0.17 where 2507.22110 measures delta fNL^eq = +427 +- 48!
    n_2L = 3.3
    br_ptc17 = build_bin_fisher(c, ptc, k_max_P=0.14, k_max_B=0.17, dk_P=0.005, dk_B=0.005,
                                P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                                n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
    krms_17 = np.sqrt(np.mean(br_ptc17["tris"]**2, axis=1))
    kNL_ptc = c.k_NL(0.61)
    unit_2L_17 = br_ptc17["dB0"] * (krms_17 / kNL_ptc) ** n_2L
    dt_unit, sig_ptc17 = compute_fisher_bias(br_ptc17, delta_B=unit_2L_17)
    # Match |delta fNL| = 427 (from 2507.22110 Table 2 at kmax=0.17!)
    c_2L_cal = 427.0 / dt_unit[0] if abs(dt_unit[0]) > 1e-12 else 0.0
    # Also compute equilateral-aligned worst-case template c_2L_eq (same RMS amplitude at k_rms=0.17!)
    rms_amp_17 = float(np.median(np.abs(c_2L_cal * unit_2L_17 / np.maximum(np.abs(br_ptc17["dB0"]), 1e-30))))
    print(f"  Calibrated 2L ansatz (n=3.3, dk_B=0.005): c_2L={c_2L_cal:.2f}, median |B_2L/B_tree| at kmax=0.17 = {rms_amp_17:.3f}")

    # Cross-check calibrated 2L prediction at kmax=0.13, 0.15, 0.17, 0.20 on PTChallenge!
    ptc_2L_check = []
    for kb, pub_val in [(0.13, 134), (0.15, 113), (0.17, 427), (0.20, 231)]:
        br_k = build_bin_fisher(c, ptc, k_max_P=0.14, k_max_B=kb, dk_P=0.005, dk_B=0.005,
                                P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                                n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6,
                                precomputed=br_ptc17["precomputed"])
        krms = np.sqrt(np.mean(br_k["tris"]**2, axis=1))
        dB_2L = c_2L_cal * br_k["dB0"] * (krms / kNL_ptc) ** n_2L
        dt, sig = compute_fisher_bias(br_k, delta_B=dB_2L)
        ptc_2L_check.append(dict(k_max_B=kb, pred_delta_fNL=float(dt[0]), pub_2507_22110=pub_val, sigma_tree=float(sig[0])))
    ell_corr_th = 0.015  # Baldauf+16 bin-width-invariant theory-error correlation scale [h/Mpc]
    out["calibrated_2loop_model"] = dict(
        n_2L=n_2L, kNL_z061=float(kNL_ptc), c_2L_cal=float(c_2L_cal),
        median_rel_2L_at_017=rms_amp_17,
        ell_corr_th_hMpc=ell_corr_th,
        ptc_crosscheck=ptc_2L_check,
    )
    print("  2L PTC cross-check:", [(r["k_max_B"], round(r["pred_delta_fNL"], 1), r["pub_2507_22110"]) for r in ptc_2L_check])

    # Check BOTH scaling laws for k_NL(z): disp (conservative D^-1) and delta2 (Delta^2_lin = 1).
    # Uniform converged dk_B=0.005 matching Section D1; build k_max_B=0.40 ONCE and slice exact subsets!
    # Theory-error covariance uses bin-width-invariant Baldauf+16 cell scaling (ell_corr/dk_B)^3 * dB^2
    # PLUS parameter-free rank-1 coherent per-bin marginalization (sigma_th_coh).
    dkb_2l = 0.005
    th_cell_scale = (ell_corr_th / dkb_2l) ** 3
    b2L_survey_rows = []
    for sname, sbins, kP in [
        ("DESI_Y5", desi, 0.18),
        ("MegaMapper", mm, 0.25),
        ("MegaMapper_Sailer21", c.finalize_survey(MEGAMAPPER_SAILER21)["bins"], 0.25),
        ("MegaMapper_Ideal", c.finalize_survey(MEGAMAPPER_IDEAL)["bins"], 0.25),
    ]:
        pre_s = [
            build_bin_fisher(c, b, k_max_P=kP, k_max_B=0.0, dk_P=0.01, B_ells=(),
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8)["precomputed"]
            for b in sbins
        ]
        brs_40 = [
            build_bin_fisher(c, b, k_max_P=kP, k_max_B=0.40, dk_P=0.01, dk_B=dkb_2l,
                             P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6,
                             precomputed=pr_c)
            for b, pr_c in zip(sbins, pre_s)
        ]
        for kb in [0.10, 0.12, 0.15, 0.18, 0.20, 0.25, 0.30, 0.40]:
            brs_base = []
            for br in brs_40:
                m = br["tris"][:, 0] < kb - 1e-9
                n_par = len(br["param_names"]); nT_all = len(br["tris"]); nT = int(np.sum(m))
                Jr = br["J_B"].reshape(n_par, 1, nT_all)[:, :, m].transpose(2, 0, 1)
                cov_m = br["cov_B_blocks"][m]
                invc_m = br["invcov_B_blocks"][m]
                FB_m = np.einsum("bpi,bij,bqj->pq", Jr, invc_m, Jr)
                FB_m = 0.5 * (FB_m + FB_m.T)
                brs_base.append(dict(
                    br, tris=br["tris"][m], dB0=br["dB0"][m],
                    J_B=br["J_B"].reshape(n_par, 1, nT_all)[:, :, m].reshape(n_par, nT),
                    cov_B_blocks=cov_m, invcov_B_blocks=invc_m,
                    F_B=FB_m, F_data=br["F_P"] + FB_m, F_tot=br["F_P"] + FB_m + br["F_prior"],
                ))
            for kNL_law in ["disp", "delta2"]:
                dBs_list = []
                for b, br in zip(sbins, brs_base):
                    kNL_z = c.k_NL(b["z"]) if kNL_law == "delta2" else kNL_ptc * (c.D(0.61) / c.D(b["z"]))
                    krms = np.sqrt(np.mean(br["tris"]**2, axis=1))
                    dBs_list.append(c_2L_cal * br["dB0"] * (krms / kNL_z) ** n_2L)
                F_B_th_list = []
                F_B_coh_list = []
                for br, db in zip(brs_base, dBs_list):
                    n_par = len(br["param_names"]); nT = len(br["tris"])
                    Jr = br["J_B"].reshape(n_par, 1, nT).transpose(2, 0, 1)
                    # Bin-width-invariant Baldauf+16 correlated-cell diagonal theory error
                    cov_th = br["cov_B_blocks"] + (th_cell_scale * db**2)[:, None, None]
                    invc_th = np.linalg.inv(cov_th)
                    ft = np.einsum("bpi,bij,bqj->pq", Jr, invc_th, Jr)
                    F_B_th_list.append(0.5 * (ft + ft.T))
                    # Exact parameter-free rank-1 coherent per-bin amplitude marginalization (Woodbury)
                    r_loc = np.einsum("bpi,bij,bj->p", Jr, br["invcov_B_blocks"], db.reshape(nT, 1))
                    snr2 = float(np.einsum("bi,bij,bj->", db.reshape(nT, 1), br["invcov_B_blocks"], db.reshape(nT, 1)))
                    fc = br["F_B"] - np.outer(r_loc, r_loc) / (1.0 + snr2)
                    F_B_coh_list.append(0.5 * (fc + fc.T))
                for pr in ["conservative", "sbp", "tight_quad"]:
                    brs_p, brs_th, brs_coh = [], [], []
                    for b, br, fbt, fbc in zip(sbins, brs_base, F_B_th_list, F_B_coh_list):
                        pmap = default_priors(b["b1"], b["z"], pr, c)
                        Fp = np.zeros_like(br["F_prior"])
                        for ip, pn in enumerate(br["param_names"]):
                            if pn in pmap and np.isfinite(pmap[pn]):
                                Fp[ip, ip] = 1.0 / pmap[pn]**2
                        brs_p.append(dict(br, F_prior=Fp, F_tot=br["F_data"] + Fp))
                        brs_th.append(dict(br, F_data=br["F_P"] + fbt, F_prior=Fp, F_tot=br["F_P"] + fbt + Fp))
                        brs_coh.append(dict(br, F_data=br["F_P"] + fbc, F_prior=Fp, F_tot=br["F_P"] + fbc + Fp))
                    comb = combine_bins_fisher(brs_p, share_bias=False)
                    N = len(comb["param_names"])
                    rhs = np.zeros(N)
                    for br, mp, db in zip(brs_p, comb["bin_maps"], dBs_list):
                        n_par = len(br["param_names"]); nT = len(br["tris"])
                        Jr = br["J_B"].reshape(n_par, 1, nT).transpose(2, 0, 1)
                        dr = db.reshape(nT, 1)
                        r_loc = np.einsum("bpi,bij,bj->p", Jr, br["invcov_B_blocks"], dr)
                        for ip, rl in enumerate(r_loc):
                            rhs[mp[ip]] += rl
                    F = comb["F_tot"]
                    d = np.sqrt(np.maximum(np.diag(F), 1e-300))
                    cm = F / np.outer(d, d)
                    ev, evec = np.linalg.eigh(cm)
                    thr_2l = 1e-16 * ev.max()
                    cinv = (evec * np.where(ev > thr_2l, 1.0 / np.where(ev > thr_2l, ev, 1.0), 0.0)) @ evec.T
                    dth = (cinv @ (rhs / d)) / d
                    sig_tot = float(np.sqrt(cinv[0, 0]) / d[0])
                    sig_th_marg = marginalize_sigma(combine_bins_fisher(brs_th, share_bias=False)["F_tot"], 0)
                    sig_th_coh = marginalize_sigma(combine_bins_fisher(brs_coh, share_bias=False)["F_tot"], 0)
                    b2L_survey_rows.append(dict(
                        survey=sname, k_max_B=kb, prior=pr, kNL_law=kNL_law,
                        sigma=sig_tot, delta_fNL=float(dth[0]), ratio=float(dth[0] / sig_tot),
                        sigma_th_marg=sig_th_marg, sigma_th_coh=sig_th_coh,
                    ))
    out["calibrated_2loop_survey_bias"] = b2L_survey_rows
    print("  2L survey samples (MM, cons, disp):",
          [(r["k_max_B"], round(r["sigma"], 1), round(r["ratio"], 2), round(r["sigma_th_marg"], 1), round(r["sigma_th_coh"], 1))
           for r in b2L_survey_rows if r["survey"] == "MegaMapper" and r["prior"] == "conservative" and r["kNL_law"] == "disp"])

    # E3: IR-resummation / Bulk-flow modelling bias (dk_B=0.005)
    print("  Computing IR-resummation / bulk-flow bias (dk_B=0.005)...", flush=True)
    ir_rows = []
    for lbl, bcfg, kP, kB in [("PTC_z061", ptc, 0.14, 0.15), ("DESI_LRG2", desi[2], 0.18, 0.15), ("MM_z2.4", mm[0], 0.25, 0.20)]:
        br_0 = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                ir_mode=0, n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
        for imode, mname in [
            (1, "diag_factorized_B_only"),
            (2, "angle_avg_Sigma"),
            (3, "no_IR_resum"),
            (4, "no_loop_comp_P"),
        ]:
            br_m = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                    P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                    ir_mode=imode, n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6,
                                    precomputed=br_0["precomputed"])
            dP = br_0["dP0"] - br_m["dP0"]
            dB = br_0["dB0"] - br_m["dB0"]
            dt, sig = compute_fisher_bias(br_m, delta_P=dP, delta_B=dB)
            ir_rows.append(dict(bin=lbl, z=bcfg["z"], k_max_B=kB, fit_ir_mode=mname,
                                sigma=float(sig[0]), delta_fNL=float(dt[0]), ratio=float(dt[0] / sig[0])))
    out["ir_resummation_bias"] = ir_rows
    print("  IR bias:", [(r["bin"], r["fit_ir_mode"], round(r["delta_fNL"], 2), round(r["ratio"], 3)) for r in ir_rows])

    # E4: Non-perturbative FoG damping error (truth = Gaussian or Lorentzian FoG with survey sigma_v!)
    print("  Computing non-perturbative FoG bias (dk_B=0.005)...", flush=True)
    fog_rows = []
    muB, wmuB = leggauss(10); phiB = np.linspace(0, 2 * np.pi, 6, endpoint=False); wphiB = np.full(6, 2 * np.pi / 6)
    for lbl, bcfg, kP, kB, sv_kms in [
        ("DESI_LRG2_350", desi[2], 0.18, 0.15, 350.0),
        ("MM_z2.4_100", mm[0], 0.25, 0.20, 100.0),
        ("MM_z2.4_250", mm[0], 0.25, 0.20, 250.0),
    ]:
        sv_h = float(sv_kms * (1.0 + bcfg["z"]) / (100.0 * c.E(bcfg["z"])))
        br_0 = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
        muP01 = 0.5 * (leggauss(12)[0] + 1.0); wmuP01 = 0.5 * leggauss(12)[1]
        for ftype, fname in [(1, "Gaussian_FoG"), (2, "Lorentzian_FoG")]:
            # Truth P_ell
            Pg_t = br_0["model"].eval_P_grid(br_0["kP"], muP01, *br_0["precomputed"], br_0["params"], fog_sv=sv_h, fog_type=ftype)
            dP_t = np.concatenate([(2 * el + 1) * (Pg_t @ (wmuP01 * (np.ones_like(muP01) if el == 0 else (0.5*(3*muP01**2-1) if el == 2 else 0.125*(35*muP01**4-30*muP01**2+3))))) for el in (0, 2, 4)])
            B0t, B2t, _ = br_0["model"].eval_B_multipoles(br_0["tris"], muB, wmuB, phiB, wphiB, br_0["params"], fog_sv=sv_h, fog_type=ftype)
            dB_t = np.concatenate([B0t, B2t])
            dt, sig = compute_fisher_bias(br_0, delta_P=dP_t - br_0["dP0"], delta_B=dB_t - br_0["dB0"])
            fog_rows.append(dict(case=lbl, sv_hmpc=sv_h, fog_type=fname, sigma=float(sig[0]),
                                 delta_fNL=float(dt[0]), ratio=float(dt[0] / sig[0])))
    out["fog_bias"] = fog_rows
    print("  FoG bias:", [(r["case"], r["fog_type"], round(r["delta_fNL"], 1), round(r["ratio"], 2)) for r in fog_rows])

    # E5: Mis-specified b_psi bias (truth has 2511.14677 Eq. 62 b_psi(b1) & f_NL=100, fit assumes b_psi=0!)
    print("  Computing mis-specified b_psi bias (dk_B=0.005)...", flush=True)
    bpsi_bias_rows = []
    for lbl, bcfg, kP, kB, fNL_true in [
        ("DESI_LRG2", desi[2], 0.18, 0.15, 200.0),
        ("MM_z2.4", mm[0], 0.25, 0.20, 50.0),
        ("MM_z4.0", mm[2], 0.25, 0.20, 50.0),
        ("MM_z4.7", mm[3], 0.25, 0.20, 50.0),
    ]:
        bp_true = float(c.b_psi_field_level(bcfg["b1"]))
        br_fit = build_bin_fisher(c, bcfg, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                  P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                  b_psi_mode="zero", n_lp=48, n_ct=16, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
        p_t = dict(br_fit["params"], b_psi=bp_true, fNL_eq=fNL_true)
        p_0 = dict(br_fit["params"], b_psi=0.0, fNL_eq=fNL_true)
        muP01 = 0.5 * (leggauss(12)[0] + 1.0); wmuP01 = 0.5 * leggauss(12)[1]
        def evalP(par):
            Pg = br_fit["model"].eval_P_grid(br_fit["kP"], muP01, *br_fit["precomputed"], par)
            return np.concatenate([(2 * el + 1) * (Pg @ (wmuP01 * (np.ones_like(muP01) if el == 0 else (0.5*(3*muP01**2-1) if el == 2 else 0.125*(35*muP01**4-30*muP01**2+3))))) for el in (0, 2, 4)])
        def evalB(par):
            b0, b2, _ = br_fit["model"].eval_B_multipoles(br_fit["tris"], muB, wmuB, phiB, wphiB, par)
            return np.concatenate([b0, b2])
        dt, sig = compute_fisher_bias(br_fit, delta_P=evalP(p_t) - evalP(p_0), delta_B=evalB(p_t) - evalB(p_0))
        bpsi_bias_rows.append(dict(
            bin=lbl, b1=bcfg["b1"], b_psi_FL=bp_true, fNL_true=fNL_true,
            sigma=float(sig[0]), delta_fNL=float(dt[0]), ratio=float(dt[0] / sig[0]),
        ))
    out["b_psi_misspec_bias"] = bpsi_bias_rows
    print("  b_psi misspec bias:", [(r["bin"], round(r["b_psi_FL"], 0), round(r["delta_fNL"], 2), round(r["ratio"], 3)) for r in bpsi_bias_rows])

    # E6: Non-Gaussian covariance inflation sensitivity check (dk_B=0.005)
    ng_rows = []
    for sname, sbins, kP, kB in [("DESI_Y5", desi, 0.18, 0.15), ("MegaMapper", mm, 0.25, 0.25)]:
        br_g = [build_bin_fisher(c, b, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                 P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                 include_B_cov_NG=False, n_lp=40, n_ct=12, n_phi_loop=8, n_mu_B=10, n_phi_B=6) for b in sbins]
        br_ng = [build_bin_fisher(c, b, k_max_P=kP, k_max_B=kB, dk_P=0.005, dk_B=0.005,
                                  P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                  include_B_cov_NG=True, n_lp=40, n_ct=12, n_phi_loop=8, n_mu_B=10, n_phi_B=6,
                                  precomputed=g["precomputed"]) for b, g in zip(sbins, br_g)]
        sg = marginalize_sigma(combine_bins_fisher(br_g)["F_tot"], 0)
        sng = marginalize_sigma(combine_bins_fisher(br_ng)["F_tot"], 0)
        ng_rows.append(dict(survey=sname, k_max_B=kB, sigma_G=sg, sigma_NG=sng, inflation_pct=float(100 * (sng / sg - 1))))
    out["ng_cov_check"] = ng_rows
    print("  NG cov inflation:", ng_rows)

    # E7: Independent non-perturbative paired-phase 2LPT RSD mock fit!
    # Run 4 paired fixed-amp N=128, L=1500 Mpc/h 2LPT RSD sims at z=2.4 (k_Nyq=0.268 h/Mpc -> k<=0.16 is <=0.60 k_Nyq!).
    print("  Running independent N=128 2LPT RSD mock bias validation (z=2.4, fNL_true=0, use_P=False)...", flush=True)
    N, L, z_m = 128, 1500.0, 2.4
    k_nyq = float(np.pi * N / L)
    b1_m, b2_m, bG2_m = 2.5, 0.9, -0.43  # near MM_z2.4
    dk_bin = 0.02
    tris_m, V123_m, s123_m, tri_idxs_m, kc_m, ke_m = make_triangles(0.02, 0.16, dk_bin)
    n_pair = 4
    B0_acc = np.zeros(len(tris_m)); B2_acc = np.zeros(len(tris_m))
    P0_acc = np.zeros(len(kc_m)); P2_acc = np.zeros(len(kc_m))
    for s in range(n_pair):
        for sgn in (+1.0, -1.0):
            dk_s, KX, KY, KZ, K, _ = run_2lpt_galaxy_field(
                N, L, c, z_m, b1_m, b2_m, bG2_m, fNL_eq=0.0, seed=700 + s, phase_sign=sgn, rsd=True
            )
            p0m, p2m, _ = measure_P_ells_grid(dk_s, KX, KY, KZ, K, L, ke_m)
            b0m, b2m, _ = measure_B_ells_grid(dk_s, KX, KY, KZ, K, L, ke_m, tri_idxs_m)
            P0_acc += p0m / (2 * n_pair); P2_acc += p2m / (2 * n_pair)
            B0_acc += b0m / (2 * n_pair); B2_acc += b2m / (2 * n_pair)

    # Compare against analytic tree-level EFT with ir_mode=0 (pair-damped) vs ir_mode=3 (no IR) vs mock residuals!
    mock_cfg = dict(label="2LPT_mock", z_min=2.0, z_max=2.8, z=z_m, f_sky=None,
                    V=L**3 * 2 * n_pair, nbar=1e-3, b1=b1_m, sigma_v_kms=100.0, k_min=0.02)
    mock_rows = []
    for kb in [0.10, 0.12, 0.14, 0.16]:
        mt_m = tris_m[:, 0] <= kb + 1e-9
        # Match k_max_B carefully
        br_m0 = build_bin_fisher(c, mock_cfg, k_max_P=0.16, k_max_B=kb, dk_P=dk_bin, dk_B=dk_bin,
                                 P_ells=(0, 2), B_ells=(0, 2), prior_preset="conservative",
                                 override_params=dict(b1=b1_m, b2=b2_m, bG2=bG2_m, P_shot=0.0, B_shot=0.0, A_shot=0.0, nbar=1e30),
                                 ir_mode=0, n_lp=40, n_ct=12, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
        # Note: mock has NO shot noise, so overwrite nbar in cov to very large (keep pure CV + 1e-3 floor in MM comparison)!
        # Actually use nbar=1e-3 for realistic MM statistical sigma when computing delta/sigma_MM!
        br_m_cov = build_bin_fisher(c, mock_cfg, k_max_P=0.16, k_max_B=kb, dk_P=dk_bin, dk_B=dk_bin,
                                    P_ells=(0, 2), B_ells=(0, 2), prior_preset="conservative",
                                    override_params=dict(b1=b1_m, b2=b2_m, bG2=bG2_m, nbar=1e-3),
                                    ir_mode=0, n_lp=40, n_ct=12, n_phi_loop=8, n_mu_B=10, n_phi_B=6,
                                    precomputed=br_m0["precomputed"])
        # Extract matching mock B0, B2 (skip any shot noise subtracted -> mock is noise-free!)
        nt_k = len(br_m0["tris"])
        assert np.allclose(br_m0["tris"], tris_m[mt_m])
        dB_mock = np.concatenate([B0_acc[mt_m], B2_acc[mt_m]])
        dB_res_IR = dB_mock - br_m0["dB0"]
        dt_0, sig_0 = compute_fisher_bias(br_m_cov, delta_B=dB_res_IR, use_P=False, use_B=True)
        # Compare with fitting ir_mode=3 (no IR resummation) to the SAME 2LPT mock!
        br_m3 = build_bin_fisher(c, mock_cfg, k_max_P=0.16, k_max_B=kb, dk_P=dk_bin, dk_B=dk_bin,
                                 P_ells=(0, 2), B_ells=(0, 2), prior_preset="conservative",
                                 override_params=dict(b1=b1_m, b2=b2_m, bG2=bG2_m, P_shot=0.0, B_shot=0.0, A_shot=0.0, nbar=1e30),
                                 ir_mode=3, n_lp=40, n_ct=12, n_phi_loop=8, n_mu_B=10, n_phi_B=6,
                                 precomputed=br_m0["precomputed"])
        dt_3, sig_3 = compute_fisher_bias(br_m_cov, delta_B=dB_mock - br_m3["dB0"], use_P=False, use_B=True)
        eq_idx = (br_m0["tris"][:, 0] == br_m0["tris"][:, 1]) & (br_m0["tris"][:, 1] == br_m0["tris"][:, 2])
        mock_rows.append(dict(
            k_max_B=kb, n_tri=nt_k, N_grid=N, k_Nyq=k_nyq, use_P=False,
            median_B0_mock_over_tree=float(np.median(B0_acc[mt_m] / np.maximum(np.abs(br_m0["dB0"][:nt_k]), 1e-30))),
            eq_B0_mock_over_tree=[float(x) for x in (B0_acc[mt_m][eq_idx] / br_m0["dB0"][:nt_k][eq_idx])],
            delta_fNL_IR0=float(dt_0[0]), sigma_Bonly=float(sig_0[0]), ratio_IR0=float(dt_0[0] / sig_0[0]),
            delta_fNL_IR3_noIR=float(dt_3[0]), ratio_IR3=float(dt_3[0] / sig_3[0]),
        ))
    out["mock_2lpt_validation"] = mock_rows
    print("  2LPT mock bias:", [(r["k_max_B"], round(r["median_B0_mock_over_tree"], 3), round(r["delta_fNL_IR0"], 1), round(r["ratio_IR0"], 2)) for r in mock_rows])

    # E8: Nonlinear GLS optimization check vs linearized Fisher bias (exact Gauss-Newton!)
    # Verify on MM_z2.4 (kmax=0.15, dk_B=0.010) with exact 1-loop residual added to B0: does nonlinear chi^2 min match Knox formula?
    from scipy.optimize import minimize
    br_nl = build_bin_fisher(c, mm[0], k_max_P=0.20, k_max_B=0.15, dk_P=0.01, dk_B=0.010,
                             P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_B=10, n_phi_B=6)
    p_nl = dict(br_nl["params"], b3=0.0)
    b1L_nl = br_nl["model"].eval_B1loop_real(br_nl["tris"], p_nl, include_B411=False, lp_n=48, ct_n=14, ph_n=10, p_max=2.5)
    dB_nl = np.sum(b1L_nl[:, :3], axis=1)
    dB_target = br_nl["dB0"] + dB_nl
    dP_target = br_nl["dP0"]
    dt_lin, sig_lin = compute_fisher_bias(br_nl, delta_B=dB_nl)
    # Optimize over dominant parameters [fNL_eq, b1, b2, bG2, b_psi, b_grad, e1, c1, B_shot, A_shot]
    fit_keys = ["fNL_eq", "b1", "b2", "bG2", "b_psi", "b_grad", "e1", "c1", "B_shot", "A_shot"]
    muP01 = 0.5 * (leggauss(12)[0] + 1.0); wmuP01 = 0.5 * leggauss(12)[1]
    pr_nl = default_priors(mm[0]["b1"], mm[0]["z"], "conservative", c)
    def chi2_fn(x):
        par = dict(br_nl["params"])
        for k, v in zip(fit_keys, x):
            par[k] = float(v)
        Pg = br_nl["model"].eval_P_grid(br_nl["kP"], muP01, *br_nl["precomputed"], par)
        dPm = np.concatenate([(2 * el + 1) * (Pg @ (wmuP01 * (np.ones_like(muP01) if el == 0 else (0.5*(3*muP01**2-1) if el == 2 else 0.125*(35*muP01**4-30*muP01**2+3))))) for el in (0, 2, 4)])
        b0m, _, _ = br_nl["model"].eval_B_multipoles(br_nl["tris"], muB, wmuB, phiB, wphiB, par)
        rP = (dPm - dP_target).reshape(3, len(br_nl["kP"])).T
        rB = (b0m - dB_target).reshape(len(br_nl["tris"]), 1)
        chi2 = np.einsum("ki,kij,kj->", rP, br_nl["invcov_P_blocks"], rP) + np.einsum("ti,tij,tj->", rB, br_nl["invcov_B_blocks"], rB)
        for k in fit_keys:
            if np.isfinite(pr_nl.get(k, np.inf)):
                chi2 += ((par[k] - br_nl["params"][k]) / pr_nl[k]) ** 2
        return float(chi2)
    x0 = np.array([br_nl["params"][k] for k in fit_keys])
    # Restricted Fisher bias on exact same 10-param subspace for apples-to-apples check
    sub_mask = np.isin(br_nl["param_names"], fit_keys)
    dt_lin_sub, sig_lin_sub = compute_fisher_bias(br_nl, delta_B=dB_nl, active_mask=sub_mask)
    sol = minimize(chi2_fn, x0, method="BFGS", options=dict(gtol=1e-3, maxiter=80))
    out["nonlinear_gls_check"] = dict(
        fit_keys=fit_keys,
        linear_fisher_delta_fNL=float(dt_lin_sub[0]),
        nonlinear_chi2_delta_fNL=float(sol.x[0]),
        linear_sigma_sub=float(sig_lin_sub[0]),
        full_linear_delta_fNL=float(dt_lin[0]),
        diff_pct=float(100.0 * abs(sol.x[0] - dt_lin_sub[0]) / max(abs(sol.x[0]), 1.0)),
        chi2_init=float(chi2_fn(x0)), chi2_min=float(sol.fun),
        success=bool(sol.success),
    )
    print("  Nonlinear GLS vs Fisher bias:", out["nonlinear_gls_check"])

    save_json("modelling_bias.json", out)
    return out


def section_F_O1_roadmap(c):
    print("\n=== SECTION F: Phase Diagram & Roadmap to O(1) ===")
    # Evaluate idealized high-z spectroscopic / cosmic-variance-limited survey reaching O(1)
    # Show exact scaling with (k_max_B, V, z, nbar, bias prior)!
    rows = []
    mm_z32 = c.finalize_survey(MEGAMAPPER)["bins"][1]
    configs = [
        ("MegaMapper_baseline", 154.0e9, mm_z32["z"], mm_z32["nbar"], mm_z32["b1"]),
        ("MM_10x_nbar",         154.0e9, mm_z32["z"], 10.0 * mm_z32["nbar"], mm_z32["b1"]),
        ("StageV_V500_z3.2",    500.0e9, 3.2, 2.0e-3, 3.9),
        ("StageV_V1000_z4.0",  1000.0e9, 4.0, 2.0e-3, 4.8),
        ("CV_limit_V1000_z4",  1000.0e9, 4.0, 1.0e+0, 4.8),
    ]
    for cname, V, z, nb, b1 in configs:
        bcfg = dict(label=cname, z_min=z-0.5, z_max=z+0.5, z=z, f_sky=None,
                    V=V, nbar=nb, b1=b1, sigma_v_kms=100.0, k_min=0.003)
        pre_p40 = build_bin_fisher(c, bcfg, k_max_P=0.40, k_max_B=0.0, dk_P=0.01, B_ells=(),
                                   n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=12)["precomputed"]
        for kb in [0.15, 0.20, 0.30, 0.45, 0.60]:
            dkb = 0.005 if kb <= 0.30 else 0.010
            pre_use = pre_p40 if kb >= 0.40 else None
            br = build_bin_fisher(c, bcfg, k_max_P=min(0.40, kb), k_max_B=kb, dk_P=0.01, dk_B=dkb,
                                  P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                                  n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=12, n_mu_B=10, n_phi_B=6,
                                  precomputed=pre_use)
            for pr in ["conservative", "sbp", "tight_quad", "tight_all_bias", "fixed_bias"]:
                pmap = default_priors(b1, z, pr, c)
                Fp = np.zeros_like(br["F_prior"])
                for ip, pn in enumerate(br["param_names"]):
                    if pn in pmap and np.isfinite(pmap[pn]):
                        Fp[ip, ip] = 1.0 / pmap[pn]**2
                sig = marginalize_sigma(br["F_data"] + Fp, 0)
                rows.append(dict(config=cname, V_Gpc3=V/1e9, z=z, nbar=nb, k_max_B=kb, dk_B=dkb, prior=pr, sigma_fNL_eq=sig))
    save_json("roadmap_O1.json", rows)
    print("  O(1) samples (fixed_bias vs sbp vs cons at V=1000, z=4):")
    for r in rows:
        if r["config"] == "CV_limit_V1000_z4" and r["k_max_B"] in (0.20, 0.45, 0.60):
            print(f"    kmax={r['k_max_B']} prior={r['prior']:14s} sigma={r['sigma_fNL_eq']:.2f}")
    return rows


def compute_literature_waterfall(c, lit_2307=None, s_fid_B0=None, s_fid_B024=None):
    """Step-by-step quantitative assumption waterfall (dk_B=0.005) from our published Ferraro+19
    Table 2 fiducial MegaMapper baseline (~29.0M) to arXiv:2307.04992 (MMp: 40.8 tree / 32.9 1L;
    MMo: 23.4 tree / 17.7 1L) and arXiv:2211.14899 (23 A / 22 B / 17 C), explicitly separating
    the arXiv:2211.14899 text inconsistency (~40M galaxies stated vs. Ferraro+19 Table 1 cited,
    which yields ~88.3M over 2<z<5 at bin centers / 93.6M continuous, NOT 131.4M)."""
    mm_tab2 = c.finalize_survey(MEGAMAPPER)["bins"]
    mm_s21 = c.finalize_survey(MEGAMAPPER_SAILER21)["bins"]
    mm_tab1 = c.finalize_survey(MEGAMAPPER_IDEAL)["bins"]
    ng_tab1 = float(sum(b["V"] * b["nbar"] for b in mm_tab1) / 1e6)
    ng_tab2 = float(sum(b["V"] * b["nbar"] for b in mm_tab2) / 1e6)
    mm_tab1_40m = [dict(b, nbar=b["nbar"] * (40.0 / ng_tab1)) for b in mm_tab1]

    def _run(bins, kPs, kBs, B_ells=(0, 2, 4), include_orth=False, vary_cosmo=False):
        return [
            build_bin_fisher(c, b, k_max_P=kp, k_max_B=kb, dk_P=0.01, dk_B=0.005,
                             P_ells=(0, 2, 4), B_ells=B_ells, prior_preset="conservative",
                             include_fNL_or=include_orth, vary_cosmo=vary_cosmo,
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
            for b, kp, kb in zip(bins, kPs, kBs)
        ]

    def _b0_from_brs(brs):
        out_b0 = []
        for br in brs:
            n_par = len(br["param_names"]); nT = len(br["tris"]); nBl = len(br["B_ells"])
            Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)[:, :, [0]]
            invc = np.linalg.inv(br["cov_B_blocks"][:, [0], :][:, :, [0]])
            fb = np.einsum("bpi,bij,bqj->pq", Jr, invc, Jr); fb = 0.5 * (fb + fb.T)
            out_b0.append(dict(br, F_data=br["F_P"] + fb, F_tot=br["F_P"] + fb + br["F_prior"]))
        return marginalize_sigma(combine_bins_fisher(out_b0)["F_tot"], 0)

    # 1. Steps to arXiv:2307.04992 (both MMp [Tab. 2] and MMo [Tab. 1, 1.75<z<5.25, 131.4M])
    brs_t1 = _run(mm_tab1, [0.25]*4, [0.20]*4, (0, 2, 4))
    s_t1_B024 = marginalize_sigma(combine_bins_fisher(brs_t1)["F_tot"], 0)
    s_t1_B0 = _b0_from_brs(brs_t1)

    mmo_2bin = [
        dict(label="MMo_Bin1", z_min=1.75, z_max=3.25, z=2.4, f_sky=None, V=81.8e9, nbar=1.8e-3, b1=3.1, sigma_v_kms=100.0, k_min=0.003),
        dict(label="MMo_Bin2", z_min=3.25, z_max=5.25, z=4.3, f_sky=None, V=97.7e9, nbar=1.1e-4, b1=6.3, sigma_v_kms=100.0, k_min=0.003),
    ]
    mmp_2bin = [
        dict(label="MMp_Bin1", z_min=1.75, z_max=3.25, z=2.1, f_sky=None, V=81.8e9, nbar=8.8e-4, b1=2.7, sigma_v_kms=100.0, k_min=0.003),
        dict(label="MMp_Bin2", z_min=3.25, z_max=5.25, z=4.3, f_sky=None, V=97.7e9, nbar=8.4e-5, b1=4.0, sigma_v_kms=100.0, k_min=0.003),
    ]
    s_mmo_unif = marginalize_sigma(combine_bins_fisher(_run(mmo_2bin, [0.25, 0.25], [0.20, 0.20], (0, 2, 4)))["F_tot"], 0)
    s_mmp_unif = marginalize_sigma(combine_bins_fisher(_run(mmp_2bin, [0.25, 0.25], [0.20, 0.20], (0, 2, 4)))["F_tot"], 0)

    # 2. Branches to arXiv:2211.14899 (23 A / 22 B / 17 C; varies both fNL_eq & fNL_orth in Eq. 2!)
    def _eval_2211_branch(bins, kPs, kBs, with_free_cosmo=False):
        # Single build with include_fNL_or=True yields BOTH single-shape (masking fNL_orth) and joint eq+orth!
        brs_b = _run(bins, kPs, kBs, (0,), include_orth=True, vary_cosmo=False)
        comb_b = combine_bins_fisher(brs_b)
        pnames = comb_b["param_names"]
        m_no_or = np.array([pn != "fNL_or" for pn in pnames])
        m14 = np.array([all(d not in pn for d in ("b_grad", "A_shot", "a1_st", "a6_st")) for pn in pnames])
        mq = np.array([all(d not in pn for d in ("b2", "bG2")) for pn in pnames])
        res_b = dict(
            single_18p_B=float(marginalize_sigma(comb_b["F_tot"], 0, m_no_or)),
            single_14p_B=float(marginalize_sigma(comb_b["F_tot"], 0, m_no_or & m14)),
            single_14p_C=float(marginalize_sigma(comb_b["F_tot"], 0, m_no_or & m14 & mq)),
            joint_18p_B=float(marginalize_sigma(comb_b["F_tot"], 0)),
            joint_14p_B=float(marginalize_sigma(comb_b["F_tot"], 0, m14)),
            joint_14p_C=float(marginalize_sigma(comb_b["F_tot"], 0, m14 & mq)),
        )
        if with_free_cosmo:
            brs_a = _run(bins, kPs, kBs, (0,), include_orth=True, vary_cosmo=True)
            comb_a = combine_bins_fisher(brs_a)
            pna = comb_a["param_names"]
            ma_no_or = np.array([pn != "fNL_or" for pn in pna])
            ma14 = np.array([all(d not in pn for d in ("b_grad", "A_shot", "a1_st", "a6_st")) for pn in pna])
            res_b["single_14p_A"] = float(marginalize_sigma(comb_a["F_tot"], 0, ma_no_or & ma14))
            res_b["joint_14p_A"] = float(marginalize_sigma(comb_a["F_tot"], 0, ma14))
        return res_b

    zgr_kP = [0.35, 0.45, 0.50, 0.50]
    zgr_kB = [0.18, 0.22, 0.28, 0.34]
    fog_kP = [0.45, 0.45, 0.45, 0.45]
    fog_kB = [0.25, 0.25, 0.25, 0.25]

    b22_tab1_88m = dict(
        Ng_M=ng_tab1,
        unif_025_020=_eval_2211_branch(mm_tab1, [0.25]*4, [0.20]*4, with_free_cosmo=False),
        fog_045_025=_eval_2211_branch(mm_tab1, fog_kP, fog_kB, with_free_cosmo=False),
        zgrow_FoG=_eval_2211_branch(mm_tab1, zgr_kP, zgr_kB, with_free_cosmo=True),
    )
    b22_tab1_40m = dict(
        Ng_M=40.0,
        unif_025_020=_eval_2211_branch(mm_tab1_40m, [0.25]*4, [0.20]*4, with_free_cosmo=False),
        fog_045_025=_eval_2211_branch(mm_tab1_40m, fog_kP, fog_kB, with_free_cosmo=False),
        zgrow_FoG=_eval_2211_branch(mm_tab1_40m, zgr_kP, zgr_kB, with_free_cosmo=True),
    )
    b22_sailer21 = dict(
        Ng_M=ng_tab2,
        unif_025_020=_eval_2211_branch(mm_s21, [0.25]*4, [0.20]*4, with_free_cosmo=False),
        fog_045_025=_eval_2211_branch(mm_s21, fog_kP, fog_kB, with_free_cosmo=False),
        zgrow_FoG=_eval_2211_branch(mm_s21, zgr_kP, zgr_kB, with_free_cosmo=False),
    )
    b22_tab2_29m = dict(
        Ng_M=ng_tab2,
        unif_025_020=_eval_2211_branch(mm_tab2, [0.25]*4, [0.20]*4, with_free_cosmo=False),
        fog_045_025=_eval_2211_branch(mm_tab2, fog_kP, fog_kB, with_free_cosmo=False),
        zgrow_FoG=_eval_2211_branch(mm_tab2, zgr_kP, zgr_kB, with_free_cosmo=False),
    )

    res = dict(
        dk_B=0.005,
        ferraro_tab2_4bin_Ng_M=ng_tab2,
        ferraro_tab1_4bin_Ng_M=ng_tab1,
        to_2307_04992=dict(
            step0_fiducial_Tab2_4bin_B024=float(s_fid_B024) if s_fid_B024 is not None else 54.56,
            step1_Tab1_4bin_B024=float(s_t1_B024),
            step2_mmo_2bin_unif_kmax_B024=float(s_mmo_unif),
            step3_mmo_2bin_tree_kmax_cons=float(lit_2307["MMo_2bin_treeB_our_code"]["sigma_cons"]) if lit_2307 else 28.42,
            step4_mmo_2bin_fixed_stoch=float(lit_2307["MMo_2bin_treeB_our_code"]["sigma_fixed_lead_stoch"]) if lit_2307 else 26.36,
            step4b_mmo_2bin_2307_priors=float(lit_2307["MMo_2bin_treeB_our_code"]["sigma_2307_like_priors"]) if lit_2307 else 26.19,
            pub_2307_MMo_treeB=23.4,
            pub_2307_MMo_1LB=17.7,
            mmp_2bin_unif_kmax_B024=float(s_mmp_unif),
            mmp_2bin_tree_kmax_cons=float(lit_2307["MMp_2bin_treeB_our_code"]["sigma_cons"]) if lit_2307 else 58.44,
            mmp_2bin_2307_priors=float(lit_2307["MMp_2bin_treeB_our_code"]["sigma_2307_like_priors"]) if lit_2307 else 56.01,
            pub_2307_MMp_treeB=40.8,
            pub_2307_MMp_1LB=32.9,
        ),
        to_2211_14899=dict(
            step0_fiducial_Tab2_4bin_B0=float(s_fid_B0) if s_fid_B0 is not None else 58.47,
            step1_Tab1_4bin_B0=float(s_t1_B0),
            branch_Tab1_88M=b22_tab1_88m,
            branch_Tab1_rescaled_40M=b22_tab1_40m,
            branch_Sailer21_29M=b22_sailer21,
            branch_Tab2_29M=b22_tab2_29m,
            pub_2211_A=23.0,
            pub_2211_B=22.0,
            pub_2211_C=17.0,
        ),
    )
    print("  Assumption waterfall:", res, flush=True)
    return res


def compute_extra_robustness(c):
    """Reproducible robustness checks for:
    (1) Redshift-binning & zero-interpolation sensitivity on published MegaMapper tables;
    (2) arXiv:2211.14899 Fig. 3 uniform k_max^P = 2 k_max^B check (0.40/0.20, 0.50/0.25)
        with arXiv:2201.07238-like EFT priors (sigma_{b2,bG2,bGam3}=1, sigma_{c1}=5) on
        both Ferraro+19 Table 1 (88.3M) and Table 1 rescaled to 40M.
    """
    print("\n=== EXTRA ROBUSTNESS: Redshift-Binning & 2211.14899 Fig. 3 Uniform 2*kB Check ===", flush=True)

    def _mk_bins(edges, z_n, n_tab, z_b=None, b_tab=None, b_func=None, z_evals=None):
        bins = []
        for i in range(len(edges) - 1):
            zlo, zhi = float(edges[i]), float(edges[i + 1])
            zc = float(z_evals[i]) if z_evals is not None else 0.5 * (zlo + zhi)
            nb = float(np.exp(np.interp(zc, z_n, np.log(n_tab))))
            b1 = float(b_func(zc)) if b_func is not None else float(np.interp(zc, z_b, b_tab))
            bins.append(dict(
                label=f"z{zc:.2f}", z_min=zlo, z_max=zhi, z=zc, f_sky=0.34, V=None,
                nbar=nb, b1=b1, sigma_v_kms=100.0, k_min=0.003,
            ))
        return c.finalize_survey({"name": "tmp", "bins": bins})["bins"]

    zbin_specs = [
        ("Tab2_our4", [2.0, 2.8, 3.6, 4.4, 5.0], FERRARO19_TAB2_Z, FERRARO19_TAB2_N, FERRARO19_TAB2_Z, FERRARO19_TAB2_B, None, None),
        ("Tab2_eqdz4", [2.0, 2.75, 3.5, 4.25, 5.0], FERRARO19_TAB2_Z, FERRARO19_TAB2_N, FERRARO19_TAB2_Z, FERRARO19_TAB2_B, None, None),
        ("Tab2_native_rows", [2.0, 2.5, 3.5, 4.5, 5.0], FERRARO19_TAB2_Z, FERRARO19_TAB2_N, FERRARO19_TAB2_Z, FERRARO19_TAB2_B, None, [2.0, 3.0, 4.0, 5.0]),
        ("Sailer21_eqdz4", [2.0, 2.75, 3.5, 4.25, 5.0], FERRARO19_TAB2_Z, FERRARO19_TAB2_N, None, None, sailer21_b_lbg, None),
        ("Tab1_eqdz4", [2.0, 2.75, 3.5, 4.25, 5.0], FERRARO19_TAB1_Z, FERRARO19_TAB1_N, FERRARO19_TAB1_Z, FERRARO19_TAB1_B, None, None),
        ("Tab1_6bin", [2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0], FERRARO19_TAB1_Z, FERRARO19_TAB1_N, FERRARO19_TAB1_Z, FERRARO19_TAB1_B, None, None),
    ]
    zbin_rows = []
    for lbl, edges, zn, nt, zb, bt, bf, ze in zbin_specs:
        sb = _mk_bins(edges, zn, nt, zb, bt, bf, ze)
        brs = [
            build_bin_fisher(c, b, k_max_P=0.25, k_max_B=0.20, dk_P=0.01, dk_B=0.005,
                             P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                             n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
            for b in sb
        ]
        brs_b0 = []
        for br in brs:
            n_par = len(br["param_names"]); nT = len(br["tris"]); nBl = len(br["B_ells"])
            Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)[:, :, [0]]
            invc = np.linalg.inv(br["cov_B_blocks"][:, [0], :][:, :, [0]])
            fb = np.einsum("bpi,bij,bqj->pq", Jr, invc, Jr); fb = 0.5 * (fb + fb.T)
            brs_b0.append(dict(br, F_data=br["F_P"] + fb, F_tot=br["F_P"] + fb + br["F_prior"]))
        row = dict(
            scheme=lbl,
            edges=[float(x) for x in edges],
            z_centers=[float(b["z"]) for b in sb],
            Ng_M=float(sum(b["V"] * b["nbar"] for b in sb) / 1e6),
            B0_cons=float(marginalize_sigma(combine_bins_fisher(brs_b0)["F_tot"], 0)),
            B02_cons=float(marginalize_sigma(combine_bins_fisher(brs)["F_tot"], 0)),
        )
        zbin_rows.append(row)
        print(f"  zbin {lbl:18s}: Ng={row['Ng_M']:.2f}M, B0={row['B0_cons']:.2f}, B02={row['B02_cons']:.2f}", flush=True)

    # Part 2: arXiv:2211.14899 Fig. 3 uniform k_max^P = 2 k_max^B + 2201.07238-like priors
    mm_t1 = c.finalize_survey(MEGAMAPPER_IDEAL)["bins"]
    ng_t1 = sum(b["V"] * b["nbar"] for b in mm_t1) / 1e6
    mm_t1_40 = [dict(b, nbar=b["nbar"] * (40.0 / ng_t1)) for b in mm_t1]

    fig3_rows = []
    for slbl, sbins in [("Tab1_88M", mm_t1), ("Tab1_40M", mm_t1_40)]:
        for kP, kB in [(0.40, 0.20), (0.50, 0.25)]:
            brs = [
                build_bin_fisher(c, b, k_max_P=kP, k_max_B=kB, dk_P=0.01, dk_B=0.005,
                                 P_ells=(0, 2, 4), B_ells=(0,), prior_preset="conservative",
                                 include_fNL_or=True, n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
                for b in sbins
            ]
            # arXiv:2201.07238-like tighter Gaussian priors on b2, bG2, bGam3 (sigma=1) and c1 (sigma=5)
            brs_2201 = []
            for b, br in zip(sbins, brs):
                pmap = dict(default_priors(b["b1"], b["z"], "conservative", c))
                pmap["b2"] = 1.0
                pmap["bG2"] = 1.0
                pmap["bGam3"] = 1.0
                pmap["c1"] = 5.0
                Fp = np.zeros_like(br["F_prior"])
                for ip, pn in enumerate(br["param_names"]):
                    if pn in pmap and np.isfinite(pmap[pn]):
                        Fp[ip, ip] = 1.0 / pmap[pn]**2
                brs_2201.append(dict(br, F_prior=Fp, F_tot=br["F_data"] + Fp))
            comb = combine_bins_fisher(brs)
            comb22 = combine_bins_fisher(brs_2201)
            pnames = comb["param_names"]
            m_no_or = np.array([pn != "fNL_or" for pn in pnames])
            m14 = np.array([all(d not in pn for d in ("b_grad", "A_shot", "a1_st", "a6_st")) for pn in pnames])
            mq = np.array([all(d not in pn for d in ("b2", "bG2")) for pn in pnames])
            F_eq_tot = float(sum(br["F_data"][0, 0] for br in brs))
            F_eq_P = float(sum(br["F_P"][0, 0] for br in brs))
            F_eq_B = float(sum(br["F_B"][0, 0] for br in brs))
            row = dict(
                sample=slbl,
                Ng_M=float(sum(b["V"] * b["nbar"] for b in sbins) / 1e6),
                k_max_P=float(kP),
                k_max_B=float(kB),
                dk_B=0.005,
                single_18p_B=float(marginalize_sigma(comb["F_tot"], 0, m_no_or)),
                joint_18p_B=float(marginalize_sigma(comb["F_tot"], 0)),
                single_14p_B=float(marginalize_sigma(comb["F_tot"], 0, m_no_or & m14)),
                joint_14p_B=float(marginalize_sigma(comb["F_tot"], 0, m14)),
                single_14p_2201priors=float(marginalize_sigma(comb22["F_tot"], 0, m_no_or & m14)),
                joint_14p_2201priors=float(marginalize_sigma(comb22["F_tot"], 0, m14)),
                single_14p_C=float(marginalize_sigma(comb["F_tot"], 0, m_no_or & m14 & mq)),
                joint_14p_C=float(marginalize_sigma(comb["F_tot"], 0, m14 & mq)),
                CV_tot=float(1.0 / np.sqrt(F_eq_tot)),
                CV_P_only=float(1.0 / np.sqrt(F_eq_P)),
                CV_B_only=float(1.0 / np.sqrt(F_eq_B)),
            )
            fig3_rows.append(row)
            print(
                f"  Fig3 {slbl:8s} ({kP:.2f}/{kB:.2f}): 14p_B={row['single_14p_B']:.2f}/{row['joint_14p_B']:.2f}, "
                f"2201pr={row['single_14p_2201priors']:.2f}/{row['joint_14p_2201priors']:.2f}, "
                f"14p_C={row['single_14p_C']:.2f}/{row['joint_14p_C']:.2f}, CV={row['CV_tot']:.2f}",
                flush=True,
            )

    # Part 3: Cross-check reviewer diagnostic (Table 2 nbar with earlier ad-hoc b1=[3.0, 3.8, 4.8, 5.7])
    mm_t2 = c.finalize_survey(MEGAMAPPER)["bins"]
    mm_diag = [dict(b, b1=b1_d) for b, b1_d in zip(mm_t2, [3.0, 3.8, 4.8, 5.7])]
    brs_d = [
        build_bin_fisher(c, b, k_max_P=0.25, k_max_B=0.20, dk_P=0.01, dk_B=0.005,
                         P_ells=(0, 2, 4), B_ells=(0, 2), prior_preset="conservative",
                         n_lp=40, n_ct=12, n_phi_loop=8, n_mu_P=8, n_mu_B=8, n_phi_B=6)
        for b in mm_diag
    ]
    brs_d_b0 = []
    for br in brs_d:
        n_par = len(br["param_names"]); nT = len(br["tris"]); nBl = len(br["B_ells"])
        Jr = br["J_B"].reshape(n_par, nBl, nT).transpose(2, 0, 1)[:, :, [0]]
        invc = np.linalg.inv(br["cov_B_blocks"][:, [0], :][:, :, [0]])
        fb = np.einsum("bpi,bij,bqj->pq", Jr, invc, Jr); fb = 0.5 * (fb + fb.T)
        brs_d_b0.append(dict(br, F_data=br["F_P"] + fb, F_tot=br["F_P"] + fb + br["F_prior"]))
    rev_diag = dict(
        nbar_1e4=[float(b["nbar"] * 1e4) for b in mm_diag],
        b1=[3.0, 3.8, 4.8, 5.7],
        Ng_M=float(sum(b["V"] * b["nbar"] for b in mm_diag) / 1e6),
        B0_cons=float(marginalize_sigma(combine_bins_fisher(brs_d_b0)["F_tot"], 0)),
        B02_cons=float(marginalize_sigma(combine_bins_fisher(brs_d)["F_tot"], 0)),
    )
    print(f"  Reviewer diag (Tab2 nbar + old b1): B0={rev_diag['B0_cons']:.2f}, B02={rev_diag['B02_cons']:.2f}", flush=True)

    return dict(
        megamapper_zbin_robustness=zbin_rows,
        fig3_uniform_2kB_2211=fig3_rows,
        reviewer_diag_tab2n_oldb1=rev_diag,
    )


if __name__ == "__main__":
    import sys
    t_start = time.time()
    secs = set(sys.argv[1].upper().split(",")) if len(sys.argv) > 1 else {"A", "B", "CD", "E", "F"}
    c = Cosmology(**PLANCK18)
    if "A" in secs:
        section_A_verification(c)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    if "B" in secs:
        section_B_convergence(c)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    if "CD" in secs or "C" in secs or "D" in secs:
        section_C_and_D_forecasts(c)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    if "W" in secs:
        fc_path = os.path.join(OUT_DIR, "forecasts_summary.json")
        with open(fc_path) as f:
            fc_data = json.load(f)
        fc_data["assumption_waterfall"] = compute_literature_waterfall(
            c,
            lit_2307=fc_data.get("literature_2307_04992_comparison"),
            s_fid_B0=fc_data["megamapper_benchmark"]["MM_B_fixed_cosmo"],
            s_fid_B024=fc_data["megamapper_benchmark"]["MM_B_B024"],
        )
        save_json("forecasts_summary.json", fc_data)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    if "Z" in secs:
        fc_path = os.path.join(OUT_DIR, "forecasts_summary.json")
        with open(fc_path) as f:
            fc_data = json.load(f)
        fc_data["extra_robustness"] = compute_extra_robustness(c)
        save_json("forecasts_summary.json", fc_data)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    if "E" in secs:
        section_E_modelling_bias(c)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    if "F" in secs:
        section_F_O1_roadmap(c)
        print(f"  [elapsed {time.time()-t_start:.1f}s]", flush=True)
    print(f"\nALL REQUESTED SECTIONS ({sorted(secs)}) DONE in {time.time() - t_start:.1f}s", flush=True)
