#!/usr/bin/env python3
"""Reproduce model and sensitivity checks for the disconnected pion TFF.

The fitted diagonal shapes, off-diagonal extensions, and r-slice sums are
illustrations using digitized data with diagonal errors. The chiral comparison
uses the mass convention of arXiv:2608.31024, Table 1, for every C7 prediction.
"""
import json
import os
import numpy as np
import sympy as sp
from scipy.optimize import curve_fit

import hlbl_pi0_kernel as h

DATA = h.DATA


def section1_omega_phi_sympy():
    """Check just the mass-mixing illustration in Section 5.1.

    mn2 and ms2 are vector masses squared. The model's mixing parameter is
    fixed from a physical mass splitting by assumption. It is not a QCD
    calculation of a disconnected Wick contraction.
    """
    print("=== 1. VECTOR MASS-MIXING ILLUSTRATION ===")
    mn2, ms2, q, delta = sp.symbols("M_n2 M_s2 Q2 delta", positive=True)
    mass_matrix = sp.Matrix([[mn2 + 2 * delta, sp.sqrt(2) * delta],
                             [sp.sqrt(2) * delta, ms2 + delta]])
    current = sp.Matrix([1 / (3 * sp.sqrt(2)), -sp.Rational(1, 3)])
    pion_vertex = sp.Matrix([1, 0])
    amplitude = (current.T * (mass_matrix + q * sp.eye(2)).inv() * pion_vertex)[0]
    leading = amplitude.subs(delta, 0)
    linear_ratio = sp.factor(delta * amplitude.diff(delta).subs(delta, 0) / leading)
    expected = -2 * delta * (1 / (q + mn2) - 1 / (q + ms2))
    assert sp.simplify(linear_ratio - expected) == 0
    assert sp.simplify(linear_ratio.subs(ms2, mn2)) == 0
    print(f"  Isoscalar-leg D/C to first order: {linear_ratio}")

    # Fixed illustrative masses (GeV). Same symmetrized shape as the fitted
    # mass-mixing ansatz in hlbl_pi0_kernel, now normalized by the splitting.
    rho, omega, phi = 0.77526, 0.78266, 1.01946
    delta_num = (omega**2 - rho**2) / 2
    ratio_zero = -2 * delta_num * (omega**-2 - phi**-2)
    disc_zero = ratio_zero / (4 * np.pi**2 * h.F_PI)

    def disc_model(x, y):
        return h.omega_phi_massmix_2d(x, y, disc_zero, rho, omega, phi)

    assert np.isclose(disc_model(0., 0.) / h.F_VMD(0., 0.), ratio_zero)
    dA = h.integrate_hlbl(h.F_VMD, disc_model, nQ=64, ntau=36, Qmax=50.0)
    print(f"  delta={delta_num:.7f} GeV^2, ratio at origin={ratio_zero*100:+.3f}%, "
          f"illustrative shift={dA:+.3f} x 10^-11")
    return {"rho_omega_phi_GeV": [rho, omega, phi], "delta_GeV2": delta_num,
            "ratio_zero_pct": ratio_zero * 100, "dA_massmix_1e11": dA,
            "interpretation": "Model illustration only. VMD reference for the connected TFF."}


def section2_lowQ2_and_bmw_check():
    print("\n=== 2. LOW-Q^2 F_disc(0,0) & BMW 2025 vs LIN 2025 vs MAINZ E250 ===")
    def cm_mm_2d(Q1s, Q2s, c0, c1, M, p=2.0):
        return (c0 + c1 * (Q1s + Q2s)) / ((1.0 + Q1s / M**2)**p * (1.0 + Q2s / M**2)**p)

    # BMW 2025 p0 points
    b_rows = [r for r in h.load_csv(os.path.join(DATA, "bmw2025_tff_disc.csv")) if r["frame"] == "p0"]
    Qb = np.array([float(r["Q2_GeV2"]) for r in b_rows])
    Q2Fb = np.array([float(r["Q2_Fdisc_GeV"]) for r in b_rows])
    eQ2Fb = np.array([float(r["err_GeV"]) for r in b_rows])

    disc_64i = h.PUBLISHED["Lin25"]["tff_in_1e-3_GeV^-1"]["64I_SO3"][0] / 1000
    out_bmw = {}
    for label, c0_fix, p_exp in [
        ("p2_free", None, 2.0),
        ("p2_c0=0", 0.0, 2.0),
        ("p2_c0=-3.4e-3", -disc_64i, 2.0),
        ("p2.5_free", None, 2.5),
        ("p2.5_c0=0", 0.0, 2.5),
    ]:
        if c0_fix is None:
            popt, pcov = curve_fit(lambda q, c0, c1, M: q * cm_mm_2d(q, q, c0, c1, M, p_exp),
                                   Qb, Q2Fb, p0=[-0.001, -0.015, 0.77], sigma=eQ2Fb, absolute_sigma=True,
                                   bounds=([-0.02, -0.2, 0.3], [0.02, 0.05, 2.5]))
            c0, c1, M = popt
            ec0 = np.sqrt(pcov[0, 0])
            dof = len(Qb) - 3
        else:
            popt, pcov = curve_fit(lambda q, c1, M: q * cm_mm_2d(q, q, c0_fix, c1, M, p_exp),
                                   Qb, Q2Fb, p0=[-0.015, 0.77], sigma=eQ2Fb, absolute_sigma=True,
                                   bounds=([-0.2, 0.3], [0.05, 2.5]))
            c0, c1, M = c0_fix, popt[0], popt[1]
            ec0 = 0.0
            dof = len(Qb) - 2
        chi2 = float(np.sum(((Q2Fb - Qb * cm_mm_2d(Qb, Qb, c0, c1, M, p_exp)) / eQ2Fb)**2))
        dA = h.integrate_hlbl(h.F_BMW2025_zexp, lambda q1, q2, a=c0, b=c1, m=M, pe=p_exp: cm_mm_2d(q1, q2, a, b, m, pe),
                              nQ=64, ntau=36, Qmax=50.0)
        print(f"  BMW25 {label:14s}: c0={c0*1e3:+.3f}({ec0*1e3:.3f})e-3, M={M:.3f}, chi2/dof={chi2:.1f}/{dof}, dA={dA:+.3f} x10^-11")
        out_bmw[label] = {"c0": float(c0), "ec0": float(ec0), "c1": float(c1), "M": float(M), "chi2": chi2, "dof": dof, "dA": dA}

    # Check Mainz 2023 E250 p=2.0 vs p=2.5 (c0 free and c0=0)
    m_rows = h.load_csv(os.path.join(DATA, "mainz2023_e250_ratio_dv.csv"))
    qm = np.array([float(r["Q2_GeV2"]) for r in m_rows])
    rm = np.array([float(r["Fdisc_over_Fconn"]) for r in m_rows])
    erm = np.array([float(r["err"]) for r in m_rows])
    Fcm = h.F_BMW2025_zexp(qm, qm)
    fm, efm = rm * Fcm, erm * Fcm
    out_mz = {}
    for label, c0_fix, p_exp in [("p2_free", None, 2.0), ("p2_c0=0", 0.0, 2.0), ("p2.5_free", None, 2.5), ("p2.5_c0=0", 0.0, 2.5)]:
        if c0_fix is None:
            popt, pcov = curve_fit(lambda q, c0, c1, M: cm_mm_2d(q, q, c0, c1, M, p_exp),
                                   qm, fm, p0=[-0.004, -0.005, 0.9], sigma=efm, absolute_sigma=True,
                                   bounds=([-0.02, -0.2, 0.3], [0.02, 0.05, 2.5]))
            c0, c1, M = popt
            ec0 = np.sqrt(pcov[0, 0])
            dof = len(qm) - 3
        else:
            popt, pcov = curve_fit(lambda q, c1, M: cm_mm_2d(q, q, c0_fix, c1, M, p_exp),
                                   qm, fm, p0=[-0.015, 0.8], sigma=efm, absolute_sigma=True,
                                   bounds=([-0.2, 0.3], [0.05, 2.5]))
            c0, c1, M = c0_fix, popt[0], popt[1]
            ec0 = 0.0
            dof = len(qm) - 2
        chi2 = float(np.sum(((fm - cm_mm_2d(qm, qm, c0, c1, M, p_exp)) / efm)**2))
        dA = h.integrate_hlbl(h.F_BMW2025_zexp, lambda q1, q2, a=c0, b=c1, m=M, pe=p_exp: cm_mm_2d(q1, q2, a, b, m, pe),
                              nQ=64, ntau=36, Qmax=50.0)
        print(f"  MZ23  {label:14s}: c0={c0*1e3:+.3f}({ec0*1e3:.3f})e-3, M={M:.3f}, chi2/dof={chi2:.1f}/{dof}, dA={dA:+.3f} x10^-11")
        out_mz[label] = {"c0": float(c0), "ec0": float(ec0), "c1": float(c1), "M": float(M), "chi2": chi2, "dof": dof, "dA": dA}

    # Change in the diagonal objective at a fixed intercept.
    dchi2_bmw_c0 = out_bmw["p2_c0=-3.4e-3"]["chi2"] - out_bmw["p2_free"]["chi2"]
    print(f"  BMW25 Delta chi^2 (forcing c0 = -3.4e-3 GeV^-1 vs free -0.57e-3): {dchi2_bmw_c0:.2f} (diagonal objective only)")
    print(f"  BMW25 Delta chi^2 (forcing c0 = 0 vs free -0.57e-3): {out_bmw['p2_c0=0']['chi2'] - out_bmw['p2_free']['chi2']:.2f}")
    print(f"  MZ23  Delta chi^2 (forcing c0 = 0 vs free -4.19e-3): {out_mz['p2_c0=0']['chi2'] - out_mz['p2_free']['chi2']:.2f}")
    return {"bmw": out_bmw, "mainz_e250": out_mz}


def relabel_first_kernel(C, D, n=64, nt=36, cutoff=50.0):
    """Use the first product in the order of Lin 2025 Eq. (1).

    Translating from BMW Eq. (16) requires w1(Q2,Q1,tau) in that term.
    Also try an intentionally inconsistent replacement as a control. This
    uses our kernel and test functions throughout, not any group's software.
    """
    q, wq, t, wt = h.make_quadrature_grid(n, nt, cutoff)
    q1, q2, tau = np.meshgrid(q, q, t, indexing="ij", copy=False)
    s1, s2 = q1**2, q2**2
    s3 = s1 + s2 + 2 * q1 * q2 * tau
    w1, w2 = h.weight_functions(q1, q2, tau)
    w1_swapped, _ = h.weight_functions(q2, q1, tau)
    # Translate the first term by interchanging both dummy variables.
    first = C(s1, 0) * D(s2, s3) + D(s1, 0) * C(s2, s3)
    second = C(s3, 0) * D(s1, s2) + D(s3, 0) * C(s1, s2)
    norm = 1e11 * (h.ALPHA_EM / np.pi)**3

    def weighted(w, terms):
        return float(norm * np.einsum("i,j,k,ijk,ijk->", wq, wq, wt, w, terms))

    first_swapped = weighted(w1_swapped, first)
    first_control = weighted(w1, first)
    second_value = weighted(w2, second)
    correct = first_swapped + second_value
    control = first_control + second_value
    assert abs(control - correct) > 1e-3
    print(f"  Relabeled first term: {first_swapped:+.7f}, second term: {second_value:+.7f}, "
          f"sum: {correct:+.7f}, intentionally mismatched control: {control:+.7f}")
    return {"nQ": n, "ntau": nt, "Qmax_GeV": cutoff, "w1_term_relabeled": first_swapped,
            "w2_term": second_value, "sum_relabeled": correct,
            "sum_mismatched_control": control,
            "scope": "Artificial control swaps the first TFF product alone. No attribution to either group."}


def derivative_diagnostic(fit):
    """Compare placements and check the expansion for a non-proportional D.

    These are fixed test functions. The calculation does not use or estimate
    the unreported quadratic term in the Mainz 2019 analysis.
    """
    C = h.F_BMW2025_zexp

    def D(s, t):
        return (fit["c0"] + fit["c1"] * (s + t)) / ((1 + s/fit["M"]**2) * (1 + t/fit["M"]**2))**2

    print("\n  Non-proportional test: BMW p=2 diagonal fit and BMW z reference")
    rows = []
    # Vary the order and the momentum cutoff in separate steps.
    for n, nt, qmax in [(32, 20, 50.), (64, 36, 50.), (96, 48, 50.), (96, 48, 80.)]:
        dv, sv = h.integrate_hlbl(C, D, n, nt, qmax, separate=True)
        rows.append({"nQ": n, "ntau": nt, "Qmax_GeV": qmax, "B_DC": dv, "B_CD": sv, "sum": dv+sv})
        print(f"    ({n},{nt},{qmax:g}) B[D,C]={dv:+.7f}, B[C,D]={sv:+.7f}, total={dv+sv:+.7f}")
        if (n, nt, qmax) == (64, 36, 50.):
            ac = h.integrate_hlbl(C, nQ=n, ntau=nt, Qmax=qmax)
            ad = h.integrate_hlbl(D, nQ=n, ntau=nt, Qmax=qmax)
            plus = h.integrate_hlbl(lambda s, t: C(s, t) + D(s, t), nQ=n, ntau=nt, Qmax=qmax)
            minus = h.integrate_hlbl(lambda s, t: C(s, t) - D(s, t), nQ=n, ntau=nt, Qmax=qmax)
            # The central difference at step one is exact for a quadratic.
            symmetric = (plus - minus) / 2
            assert abs(fit["dA"] - dv - sv) < 1e-10
            assert abs(symmetric - dv - sv) < 1e-10
            assert abs(plus - ac - dv - sv - ad) < 1e-10
            expanded = {"A_C": ac, "A_D": ad, "A_C_plus_D": plus, "A_C_minus_D": minus,
                        "symmetric_difference": symmetric, "finite_difference": plus - ac}
            print(f"    Half difference with +/-D: {symmetric:+.7f}, A[D]={ad:+.7f}, "
                  f"A[C+D]-A[C]={plus-ac:+.7f}")
    relabeled = relabel_first_kernel(C, D)
    assert abs(relabeled["sum_relabeled"] - expanded["symmetric_difference"]) < 1e-10
    return {"reference": "BMW z shape as C, BMW p=2 free-intercept model as D. Grid test only.",
            "units": "1e-11", "grids": rows, "expansion_64_36_50": expanded,
            "momentum_labels_64_36_50": relabeled}


def section3_lin_rslice_and_2608():
    print("\n=== 3. LIN 2025 r_cut=1.8 fm AUDIT (amu_rslice.pdf) & 2608.31024 CHECK ===")
    rcut = h.PUBLISHED["Lin25"]["r_cut_fm"]
    rows = h.load_csv(os.path.join(DATA, "lin2025_amu_rslice.csv"))
    out = {}
    for ser, scale in [("conn_64I", 1.0), ("10xdisc_64I", 0.1), ("10xdisc_24D", 0.1)]:
        sub = sorted([(float(r["r_fm"]), float(r["integrand_1e11_per_fm"]), float(r["err"])) for r in rows if r["series"] == ser])
        r = np.array([x[0] for x in sub])
        y = np.array([x[1] for x in sub]) * scale
        e = np.array([x[2] for x in sub]) * scale
        assert len(r) == 19 and np.all(np.diff(r) > 0) and 0.22 < r[0] < 0.23
        dr = float(np.median(np.diff(r)))
        # Approximate uniform spacing by the median difference in sampled radii.
        m1 = r <= rcut
        m2 = (r > rcut) & (r <= 3.0)
        m3 = r > rcut
        s_cut = float(np.sum(y[m1]) * dr)
        e_cut = float(np.sqrt(np.sum(e[m1]**2)) * dr)
        s_dip = float(np.sum(y[m2]) * dr)
        e_dip = float(np.sqrt(np.sum(e[m2]**2)) * dr)
        s_tail = float(np.sum(y[m3]) * dr)
        e_tail = float(np.sqrt(np.sum(e[m3]**2)) * dr)
        s_tot = float(np.sum(y) * dr)
        e_tot = float(np.sqrt(np.sum(e**2)) * dr)
        print(f"  {ser:12s} (dr={dr:.3f} fm): I[<=1.8]={s_cut:+.3f}({e_cut:.3f}), "
              f"I[1.8..3.0]={s_dip:+.3f}({e_dip:.3f}), I[>1.8]={s_tail:+.3f}({e_tail:.3f}), "
              f"I[all]={s_tot:+.3f}({e_tot:.3f}) x10^-11")
        assert np.isclose(s_tot, s_cut + s_tail)
        out[ser] = {"n": len(r), "min_r_fm": float(r[0]), "max_r_fm": float(r[-1]), "dr_fm": dr, "I_le_1p8": [s_cut, e_cut], "I_1p8_3p0": [s_dip, e_dip], "I_gt_1p8": [s_tail, e_tail], "I_all": [s_tot, e_tot]}
    print("  NOTE: Errors on the sums assume uncorrelated bins. They are not bounds.")
    s64, e64 = out["10xdisc_64I"]["I_1p8_3p0"]
    s24, e24 = out["10xdisc_24D"]["I_1p8_3p0"]
    print(f"  Riemann sums over 1.8 < r <= 3 fm: {s64:+.3f}({e64:.3f}) on 64I, {s24:+.3f}({e24:.3f}) on 24D.")

    out.update(c7_comparison())
    return out


def c7_comparison():
    """Linear mass term of Eq. (S45) of arXiv:2411.06349v2 vs all three
    columns (continuum, 32Dfine, 24D) of the isospin-symmetric (IS) terms in
    Table 1 of arXiv:2608.31024v1.

    Table 1 already rescales the quark-mass insertion to 135 MeV (text before
    Eq. (17)). Use this mass for every C7 term and its propagated uncertainty,
    without rescaling Table 1 a second time. The continuum column is taken as
    the main comparison because Lin 2025's C7 coefficients come from finer
    Iwasaki ensembles (48I/32IcH, 64I) rather than the coarser DSDR ensembles
    (24D, 32Dfine), and Mainz 2019 Eq. (57) comes from a continuum-chiral fit.
    """
    lin26, lin25 = h.PUBLISHED["Lin26"], h.PUBLISHED["Lin25"]
    m_iso_GeV = lin26["iso_mpi_GeV"]
    m_24d_GeV = lin26["24D_simulated_mpi_MeV"][0] / 1000
    m_32df_GeV = lin26["32Dfine_simulated_mpi_MeV"][0] / 1000
    relative_scale_24d = (m_iso_GeV / m_24d_GeV) ** 2
    relative_scale_32df = (m_iso_GeV / m_32df_GeV) ** 2
    k0 = 1.0 / (4.0 * np.pi**2)
    # Coefficients are given in 10^-3 GeV^-2. Outputs are percentage points.
    scale = 100.0 * (64.0 / 3.0) * m_iso_GeV**2 * 1e-3 / k0

    table1 = lin26["table1_IS_pct"]
    by_column = {}
    ref_totals = {}
    print(f"\n  C7 comparison at m_iso={1000*m_iso_GeV:g} MeV across Table 1 of arXiv:2608.31024 (diagonal quoted errors)")
    print(f"    Scale relative to simulated masses: (m_iso/m_24D)^2 = {relative_scale_24d:.8f}, "
          f"(m_iso/m_32Dfine)^2 = {relative_scale_32df:.8f}")
    print(f"    factor = {scale:.9f} percentage points per unit of -C7 [10^-3 GeV^-2]")

    for col in ("continuum", "32Dfine", "24D"):
        ref_conn = table1[col]["connected"]
        ref_disc = table1[col]["disconnected"]
        sum_val = round(ref_conn[0] + ref_disc[0], 2)
        sum_error = float(np.hypot(ref_conn[1], ref_disc[1]))
        ref_total = (sum_val, round(sum_error, 2))
        ref_totals[col] = {
            "sum_pct": sum_val,
            "rounded_error_pct": ref_total[1],
            "unrounded_error_pct": sum_error,
        }
        rows = [
            ("conn_lin25", *lin25["C7_connected"], ref_conn),
            ("disc_lin25_64I", *lin25["C7_disconnected_64I"], ref_disc),
            ("tot_lin25", *lin25["C7_total"], ref_total),
            ("tot_mainz19", *h.PUBLISHED["Mainz19"]["C7_total_Eq57"], ref_total),
        ]
        checks = {}
        print(f"\n    [{col}] reconstructed IS total = {sum_val:+.2f}({ref_total[1]:.2f})% "
              f"[unrounded err {sum_error:.6f} pp]")
        for name, c7, ec7, (obs, eobs) in rows:
            pred, epred = -scale * c7, scale * ec7
            sigma = float((pred - obs) / np.hypot(epred, eobs))
            row = {"C7_in_1e-3_GeV^-2": [c7, ec7],
                   "pred_pct": [pred, epred], "meas_2608_pct": [obs, eobs],
                   "sigma": sigma}
            if name.startswith("tot_"):
                row["sigma_unrounded_reference_error"] = float((pred - obs) / np.hypot(epred, sum_error))
            checks[name] = row
            print(f"      {name:16s} {pred:+.2f}({epred:.2f})% vs {obs:+.2f}({eobs:.2f})% -> {sigma:+.2f} sigma")
        assert np.isclose(checks["tot_lin25"]["pred_pct"][0],
                          checks["conn_lin25"]["pred_pct"][0] + checks["disc_lin25_64I"]["pred_pct"][0])
        by_column[col] = checks

    # Verify two-point linear-in-a^2 extrapolation of 24D and 32Dfine to continuum.
    a2_24d = 1.0 / (lin26["24D_a_inverse_GeV"][0] ** 2)
    a2_32df = 1.0 / (lin26["32Dfine_a_inverse_GeV"][0] ** 2)
    w_24d = -a2_32df / (a2_24d - a2_32df)
    w_32df = a2_24d / (a2_24d - a2_32df)
    extrap_check = {"w_24D": w_24d, "w_32Dfine": w_32df}
    for part in ("connected", "disconnected"):
        v1, e1 = table1["24D"][part]
        v2, e2 = table1["32Dfine"][part]
        extrap_check[part] = [w_24d * v1 + w_32df * v2, float(np.hypot(w_24d * e1, w_32df * e2))]
    t1, et1 = ref_totals["24D"]["sum_pct"], ref_totals["24D"]["unrounded_error_pct"]
    t2, et2 = ref_totals["32Dfine"]["sum_pct"], ref_totals["32Dfine"]["unrounded_error_pct"]
    tc, etc = w_24d * t1 + w_32df * t2, float(np.hypot(w_24d * et1, w_32df * et2))
    pred_tot, epred_tot = by_column["continuum"]["tot_lin25"]["pred_pct"]
    extrap_check["total_from_ensemble_sums"] = [tc, etc]
    extrap_check["sigma_lin25_tot_vs_extrap_sums"] = float((pred_tot - tc) / np.hypot(epred_tot, etc))
    print(f"\n    Linear a^2 check (w_24D={w_24d:.4f}, w_32Df={w_32df:.4f}): "
          f"conn={extrap_check['connected'][0]:+.3f}({extrap_check['connected'][1]:.3f})%, "
          f"disc={extrap_check['disconnected'][0]:+.3f}({extrap_check['disconnected'][1]:.3f})%, "
          f"sum={tc:+.3f}({etc:.3f})% -> Lin25 tot {extrap_check['sigma_lin25_tot_vs_extrap_sums']:+.2f} sigma")

    # Cross-check zero-covariance quadrature sums against SM Eq. (S1) IS widths.
    widths = lin26["SM_EqS1_IS_width_eV"]
    g0, eg0 = widths["ABJ"]
    eqs1_check = {}
    for col in ("continuum", "32Dfine", "24D"):
        g, eg = widths[col]
        dk_pct = 100.0 * (g - g0) / (2.0 * g0)
        edk_pct = 100.0 * float(np.sqrt(max(eg**2 - eg0**2, 0.0))) / (2.0 * g0)
        eqs1_check[col] = {
            "width_eV": [g, eg],
            "implied_dK_IS_pct": [dk_pct, edk_pct],
            "sigma_lin25_tot": float((pred_tot - dk_pct) / np.hypot(epred_tot, edk_pct)),
        }
    print("    SM Eq. (S1) width cross-check (implied Delta K^IS / K0): "
          + ", ".join(f"{c}={eqs1_check[c]['implied_dK_IS_pct'][0]:+.2f}({eqs1_check[c]['implied_dK_IS_pct'][1]:.2f})%"
                      for c in ("continuum", "32Dfine", "24D")))

    return {"c7w_mass_GeV": m_iso_GeV, "K0": k0,
            "relative_mass_squared_factor_24D": relative_scale_24d,
            "relative_mass_squared_factor_32Dfine": relative_scale_32df,
            "c7w_factor_pct_per_1e-3_GeV^-2": scale,
            "headline_column": "continuum",
            "reference": "arXiv:2608.31024v1 Table 1 (continuum, 32Dfine, and 24D IS terms already rescaled to 135 MeV). "
                         "Totals reconstructed at zero covariance with errors rounded to 2 decimal places (unrounded errors also recorded).",
            "reference_totals_by_column": ref_totals,
            "reference_total_unrounded_error_pct": ref_totals["continuum"]["unrounded_error_pct"],
            "linear_a2_extrapolation_check": extrap_check,
            "SM_EqS1_width_crosscheck": eqs1_check,
            "interpretation": "Main comparison uses the continuum column of Table 1 (+1.83 sigma for Lin 2025 total, "
                              "-0.83 sigma for Mainz 2019). The larger 32Dfine (+4.30 sigma) and 24D (+5.79 sigma) differences "
                              "rely on assuming discretization effects between coarse DSDR ensembles and finer Iwasaki ensembles "
                              "(plus unquantified chiral/FV/excited-state systematics in C7) are small. Separate pieces require extra assumptions.",
            "c7w_2608_checks_by_column": by_column,
            "c7w_2608_checks": by_column["continuum"]}


def section4_amu_impact():
    """Arithmetic only, relative to the connected central value in WP25 v3."""
    print("\n=== 4. CONDITIONAL SHIFTS FROM THE WP25 CONNECTED BASELINE ===")
    # WP25 v3 (arXiv:2505.21476v3, Sec. 6.3.3 footnote) discusses an updated
    # 59.4(0.9)_stat(1.1)_syst(1.5)_disc [2.1]_tot x 10^-11.
    # Some inputs overlap with that analysis, so show central values only.
    a_conn = h.PUBLISHED["WP25"]["pole_connected_central"]
    scenarios = {"bmw25_linear_a2": h.BMW25_DISC[0],
                 "lin25_64I_finite_a": h.LIN25_64I_DISC[0]}
    impacts = {}
    for label, shift in scenarios.items():
        impacts[label] = round(a_conn + shift, 2)
        print(f"  {label:<25} {a_conn:.1f} + ({shift:+.2f}) = {impacts[label]:.2f} x 10^-11")
    return {"baseline": a_conn, "conditional_central_values": impacts,
            "units": "1e-11", "interpretation": "Illustration only, no averaging or new error estimate."}


if __name__ == "__main__":
    s1 = section1_omega_phi_sympy()
    s2 = section2_lowQ2_and_bmw_check()
    diagnostic = derivative_diagnostic(s2["bmw"]["p2_free"])
    s3 = section3_lin_rslice_and_2608()
    s4 = section4_amu_impact()
    out_all = {"omega_phi": s1, "lowQ2_fits": s2, "nonproportional_derivative": diagnostic,
               "lin_rslice_and_2608": s3, "wp25_illustration": s4}
    with open(os.path.join(DATA, "pheno_and_systematics.json"), "w") as f:
        json.dump(out_all, f, indent=2, allow_nan=False)
        f.write("\n")
    print("\nSaved data/pheno_and_systematics.json")
