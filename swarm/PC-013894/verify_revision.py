#!/usr/bin/env python3
"""Read-only checks for the PC-013894 analysis and review revisions.

No imports from the production analysis. Reconstruct the high-T inputs from
the original log table and other study data. Use the saved matching table,
recheck its central integrals, rebuild the covariance by its off-diagonal
entries and solve the normal equations. Run from any directory.
"""

import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import InterpolatedUnivariateSpline
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent
GRID = np.array([300, 350, 365, 420, 430, 500, 570, 600, 720, 860, 1000])


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def close(a, b, *, atol=2e-11, rtol=2e-10):
    np.testing.assert_allclose(a, b, atol=atol, rtol=rtol)


def check_matching(table):
    """Use independent integration rules at the stored running masses.

    Integrate the thermal Fermi function numerically after integration by
    parts. Use piecewise Gauss-Legendre quadrature split at every determinant
    spline knot. The production calculation uses midpoint quadrature.
    """
    dots = read("data/dhlm2005_fig1.json")["points"]
    x = np.array([p["m_rho"] for p in dots])
    g = np.array([p["Gamma_S_tilde_ren"] for p in dots])
    g[0] = float(-5 / 72 - mp.log(2) / 6 - 2 * (mp.mpf(1) / 12 - mp.log(mp.glaisher)))
    spline = InterpolatedUnivariateSpline(x, g)
    nodes, weights = roots_legendre(16)
    errors = []
    for row in table:
        t = row["T_MeV"]
        w = row["mc_mu_MeV"] / t

        def fermi_kernel(u):
            f = math.exp(-math.hypot(u, w))
            return u*u * f / (1+f)**2

        f = 6 * quad(fermi_kernel, 0, np.inf, epsabs=1e-13, epsrel=1e-12)[0] / math.pi**2
        close(f, row["f_F"], atol=1e-8)
        # Include knots, the switch at x=3, and unit subintervals in lambda.
        boundaries = np.unique(np.clip(np.r_[x * np.pi / w, np.arange(9)], 0, 8))
        widths = np.diff(boundaries)[:, None] / 2
        lam = boundaries[:-1, None] + widths * (1 + nodes)
        v = lam * w / np.pi
        gamma = spline(v)
        u = v[v > 3]
        gamma[v > 3] = (-np.log(u)/6 - 1/(75*u**2) - 17/(735*u**4)
                        + 232/(2835*u**6) - 7916/(148225*u**8))
        b = -0.247153244 * np.log(np.polynomial.polynomial.polyval(
            lam**2, [1., 1.356391323, 0.675021523, 0.145446632, 0.008359667]))
        base = weights * widths * lam**7 * np.exp(-3*lam**2 - b)
        ratio = np.cbrt(v) * np.exp(2*gamma + f*(b/6 - lam**2/3))
        rc = (base * ratio).sum() / base.sum()
        errors.append(abs(rc - row["Rc"]))
        # The fixed-mass comparison is outside the specified envelope.
        variations = [row[k] for k in ("Rc", "Rc_det0", "Rc_det1", "Rc_mu_half", "Rc_mu_two",
                                       "Rc_mc_low", "Rc_mc_high", "Rc_MSbar_shift")]
        low, high = min(variations), max(variations)
        close(row["Rc_MSbar_shift"], row["Rc"] * math.exp(-1/33))
        close([row["Rc_lo"], row["Rc_hi"], row["Rc_err"]], [low, high, (high-low)/2])
        close([row["Rc14"], row["Rc14_err"]], [row["Rc"]**0.25, (high**0.25-low**0.25)/2])
    assert max(errors) < 1e-5
    print(f"Matching quadrature: max absolute difference {max(errors):.3g} at {len(table)} temperatures.")


def check_scheme(summary, public, tb, yk, tau, ct):
    """Audit the lower grid, both flavor columns and the before/after comparison."""
    d = summary["module_DE_reconcile"]
    scheme = summary["module_A_scheme"]
    h = scheme["H_phys_inv"]
    z = scheme["z_ud"]
    f2 = 4*z/(1+z)**2
    f3 = (2 + 1/h)/(2/f2 + 1/h)
    close([public["scheme"]["f_IB_chi_two_flavor"], public["scheme"]["f_IB_chi_three_flavor"]], [f2, f3])
    rc = summary["module_B_charm_and_diga"]["Rc_table"]
    rc_logt = np.log([r["T_MeV"] for r in rc])
    rr = InterpolatedUnivariateSpline(rc_logt, [r["Rc"] for r in rc])
    rr_lo = InterpolatedUnivariateSpline(rc_logt, [r["Rc_lo"] for r in rc])
    rr_hi = InterpolatedUnivariateSpline(rc_logt, [r["Rc_hi"] for r in rc])
    bmw = read("data/bmwc2016_table_s9.json")
    raw = np.array([r["log10_chi_fm4"] for r in bmw["rows"]])
    raw_fn = InterpolatedUnivariateSpline(np.log(tb), raw)
    bm_fn = InterpolatedUnivariateSpline(np.log(tb), np.log(yk))
    err_fn = InterpolatedUnivariateSpline(np.log(tb), tau)
    diagnostics = summary["module_C_audits"]
    ding = diagnostics["ding2026_T210p8"]
    jl = diagnostics["jlqcd_T250_fits"]["bmwc_iso_2p1_at_250"]
    for t, (value, err) in [(210.8, (ding["bmwc_iso"], ding["bmwc_iso_err"])),
                            (250, (jl["chi14_MeV"], jl["chi14_err_MeV"]))]:
        ratio = np.interp(t, [200, 250], [1, rc[0]["Rc"]])
        close(value, math.exp(bm_fn(math.log(t))) / ratio**0.25)
        close(err / value, err_fn(math.log(t)))
    pet = read("data/petreczky2016_data.json")
    tables = {name: {t: (v, e) for t, v, e in rows} for name, rows in pet["datasets"].items()}
    pulls = {r["T_MeV"]: r for r in d["tension_pet_vs_bmwc_before_after"]}
    assert sorted(pulls) == [200, 300, 350, 420, 500]
    sp_raw = {r["T_MeV"]: r for r in read("data/athenodorou2022_table2.json")["rows"]}
    sp_saved = {r["T_MeV"]: r for r in d["spectral_projector_vs_bmwc"]}
    ib_fac = bmw["m_u_over_m_d_factor_applied_by_authors"]**0.25
    for r in d["reconciled_curve"]:
        t = r["T_MeV"]
        logt = np.log(t)
        ratio = np.interp(t, [200, 250], [1, rc[0]["Rc"]]) if t < 250 else rr(logt)
        close(r["Rc_used"], ratio)
        items = {v["name"]: (v["chi14_MeV"], v["err_MeV"]) for v in r["inputs"]}
        y, err = np.array(list(items.values())).T
        u = 1 / np.linalg.norm(1 / err)
        avg = np.average(y, weights=1/err**2)
        scatter = max(1., np.linalg.norm((y-avg)/err) / math.sqrt(max(1, len(y)-1)))
        slope = np.interp(t, [155, 170, 211, 230, 290, 300], [1, 1.5, 1.5, 1.9, 1.9, 2])
        close([r["chi14_iso_MeV"], r["stat_birge_MeV"], r["syst_scale_MeV"]],
              [avg, u*scatter, avg*slope*0.015])
        if t <= 250:
            close(r["syst_charm_MeV"], 0)
        close(r["tot_iso_MeV"], math.hypot(u*scatter, avg*slope*0.015, r["syst_charm_MeV"]))
        light = avg if t <= 250 else avg / ratio**0.25
        close([r["chi14_pure_2p1_MeV"], r["chi14_pure_2p1p1_MeV"], r["chi14_phys_IB_MeV"]],
              [light, light*ratio**0.25, avg*(f3 if t <= 210 else f2)**0.25])
        bm = math.exp(bm_fn(logt)) / (ratio**0.25 if t <= 250 else 1)
        close(items["BMWc16"], [bm, bm*err_fn(logt)])
        if t == 230:
            bv_noib = 197.3269804 * 10**(raw_fn(logt)/4) / ib_fac
            be_noib = bv_noib * err_fn(logt)
            s = sp_raw[t]
            exponent = np.interp(t, sorted(ct), [ct[x] for x in sorted(ct)])
            sp_al = np.array([s["chi14_sp_MeV"], s["chi14_sp_err_MeV"]]) * (28.15/h)**(exponent/4)
            z_al = (sp_al[0] - bm) / math.hypot(sp_al[1], bm*err_fn(logt))
            z_noib = (s["chi14_sp_MeV"] - bv_noib) / math.hypot(s["chi14_sp_err_MeV"], be_noib)
            pg, eg = tables["cont_gauge.dat"][t]
            pf, ef = tables["cont_fermion.dat"][t]
            pg_mpi, eg_mpi = pg*(135/160), eg*(135/160)
            z_pet_mpi = (s["chi14_sp_MeV"] - pg_mpi) / math.hypot(s["chi14_sp_err_MeV"], eg_mpi)
            pet_geom = math.sqrt(pg*pf)
            pet_geom_e = pet_geom * max(eg/pg, ef/pf)
            pet_mfac = (pet["m_s_over_m_l"]/h)**(exponent/4)
            pv_al, pe_al = pet_geom * pet_mfac, pet_geom_e * pet_mfac
            close(items["Pet16_geom"], [pv_al, pe_al])
            z_pet_al = (sp_al[0] - pv_al) / math.hypot(sp_al[1], pe_al)
            close([sp_saved[t]["sigma"], sp_saved[t]["sigma_ib_removed_only"],
                   sp_saved[t]["sigma_vs_Petreczky_aligned"], sp_saved[t]["sigma_vs_Petreczky_mpi_rescaled"]],
                  [z_al, z_noib, z_pet_al, z_pet_mpi])
            close([public["SP_minus_BMWc_pulls_by_MeV"]["230"],
                   public["SP_minus_BMWc_ib_only_pulls_by_MeV"]["230"],
                   public["SP_minus_Petreczky_aligned_pulls_by_MeV"]["230"]],
                  [z_al, z_noib, z_pet_al])
            assert sp_saved[t]["sigma_with_charm_and_indep_scale"] is None
            assert sp_saved[t]["sigma_Rc_envelope_range"] is None
        if t not in pulls:
            continue
        if t == 200:
            gauge, eg = tables["cont_gauge.dat"][t]
            fermion, ef = tables["cont_fermion.dat"][t]
            pv = math.sqrt(gauge*fermion)
            pe = pv*max(eg/gauge, ef/fermion)
        else:
            pv, pe = tables["cont_all"][t]
        gauge, eg = tables["cont_gauge.dat"][t]
        bv = 197.3269804 * 10**(raw_fn(logt)/4)
        bv_noib = bv / ib_fac
        exponent = np.interp(t, sorted(ct), [ct[x] for x in sorted(ct)]) if t < 300 else 2
        mass_factor = (pet["m_s_over_m_l"]/h)**(exponent/4)
        factor = mass_factor * ratio**0.25
        before = (pv-bv) / math.hypot(pe, bv*err_fn(logt))
        no_rc = (pv*mass_factor-bm) / math.hypot(pe*mass_factor, bm*err_fn(logt))
        after = (pv*factor-bm) / math.hypot(pe*factor, bm*err_fn(logt))
        ath_style = (gauge*(135/160)-bv_noib) / math.hypot(eg*(135/160), bv_noib*err_fn(logt))
        close([pulls[t]["sigma_before"], pulls[t]["sigma_after_ib_and_mass_no_Rc"],
               pulls[t]["sigma_after"], pulls[t]["sigma_athenodorou_style"]],
              [before, no_rc, after, ath_style])
        if t > 250:
            env = [(pv*mass_factor*rb**0.25 - bm) / math.hypot(pe*mass_factor*rb**0.25, bm*err_fn(logt))
                   for rb in (rr_lo(logt), rr_hi(logt))]
            close(pulls[t]["sigma_Rc_envelope_range"], env)
        else:
            assert pulls[t]["sigma_Rc_envelope_range"] is None
        pub_pet = public["Petreczky_minus_BMWc_pulls_by_MeV"][str(int(t))]
        close([pub_pet["before"], pub_pet["ib_and_mass_no_Rc"], pub_pet["after"], pub_pet["athenodorou_style"]],
              [before, no_rc, after, ath_style])
    print("Pointwise errors, flavor and isospin columns and Petreczky pulls passed.")


def inputs(summary, public):
    """Recompute pointwise Y and pulls without using saved weights or means."""
    d = summary["module_DE_reconcile"]
    rc = summary["module_B_charm_and_diga"]["Rc_table"]
    check_matching(rc)
    tr = np.log([r["T_MeV"] for r in rc])
    vals = InterpolatedUnivariateSpline(tr, [r["Rc"] for r in rc])
    vals_lo = InterpolatedUnivariateSpline(tr, [r["Rc_lo"] for r in rc])
    vals_hi = InterpolatedUnivariateSpline(tr, [r["Rc_hi"] for r in rc])
    widths = InterpolatedUnivariateSpline(tr, [(r["Rc_hi"] - r["Rc_lo"])/2 for r in rc])
    bmw = read("data/bmwc2016_table_s9.json")
    pet = read("data/petreczky2016_data.json")
    sp = read("data/athenodorou2022_table2.json")
    ptbc = read("data/bonanno2024_ptbc.json")
    ding = read("data/ding2026_hisq_chiral_response.json")
    h = ding["H_phys_inv"]
    tb = np.array([r["T_MeV"] for r in bmw["rows"]])
    # Reconstruct the analyst's rounded response nodes from the raw scan.
    ct = {r["T_MeV"]: round(r["Ctop"], 3) for r in ding["ctop_scan_extracted"]
          if abs(r["T_MeV"] - 210.5) > 1}
    anchor = ding["continuum_T210p8_MeV"]
    ct[anchor["T_MeV"]] = anchor["Ctop"]
    ct[1000] = 2
    tx = sorted(ct)
    response = np.interp(tb, tx, [ct[t] for t in tx])
    response[tb >= 300] = 2.0
    yk_noib = np.array([r["log10_chi_fm4"] for r in bmw["rows"]])
    yk_noib = 197.3269804 * (10**yk_noib / bmw["m_u_over_m_d_factor_applied_by_authors"])**0.25
    yk = yk_noib * (27.63/h)**(response/4)
    tau = np.array([r["err_log10_chi"] for r in bmw["rows"]]) * np.log(10)/4
    check_scheme(summary, public, tb, yk, tau, ct)

    def interpolate(y):
        return InterpolatedUnivariateSpline(np.log(tb), y)(np.log(GRID))

    log_bmw, sig = interpolate(np.log(yk)), interpolate(tau)
    bm = np.exp(log_bmw)
    bm_noib = np.exp(interpolate(np.log(yk_noib)))
    # Perturb each log input by its tabulated sigma. The spline on log data
    # is linear, so a unit nuisance shift gives its derivative exactly.
    delta = np.stack([interpolate(np.log(yk) + row) - log_bmw for row in np.diag(tau)], axis=1)
    hisq = {r[0]: r[1:] for r in pet["datasets"]["cont_all"]}
    hisq_g = {r[0]: r[1:] for r in pet["datasets"]["cont_gauge.dat"]}
    spectral = {r["T_MeV"]: r for r in sp["rows"]}
    checks = {r["T_MeV"]: r for r in d["spectral_projector_vs_bmwc"]}
    loo = {r["T_MeV"]: r["minus_BMWc"] for r in d["sensitivity_leave_one_out"]}
    curves = {r["T_MeV"]: r for r in d["reconciled_curve"]}
    quantities = []
    for t, b, b0, rb in zip(GRID, bm, bm_noib, sig):
        r = curves[t]
        r14 = vals(np.log(t))**0.25
        c = widths(np.log(t)) / (4 * vals(np.log(t)))
        close([r["Rc_used"], r["syst_charm_MeV"]/r["chi14_iso_MeV"]], [r14**4, c])
        data = {"BMWc16": [b, b*rb]}
        if t <= 500:
            data["Pet16_all"] = np.array(hisq[t]) * math.sqrt(pet["m_s_over_m_l"]/h) * r14
        if t in spectral:
            s = spectral[t]
            val, err = np.array([s["chi14_sp_MeV"], s["chi14_sp_err_MeV"]]) * math.sqrt(sp["m_s_over_m_l"]/h) * r14
            pull = (val-b) / math.hypot(err, b*rb)
            pull_noib = (s["chi14_sp_MeV"] - b0) / math.hypot(s["chi14_sp_err_MeV"], b0*rb)
            pull_cs = (val - b) / math.hypot(err, b*rb, val*c, 0.03*val, 0.03*b)
            mfac = math.sqrt(sp["m_s_over_m_l"]/h)
            pull_env = [(s["chi14_sp_MeV"]*mfac*rb_v**0.25 - b) / math.hypot(s["chi14_sp_err_MeV"]*mfac*rb_v**0.25, b*rb)
                        for rb_v in (vals_lo(np.log(t)), vals_hi(np.log(t)))]
            close([checks[t]["SP_MeV"], checks[t]["SP_err_MeV"], checks[t]["sigma"],
                   checks[t]["BMWc_ib_removed_only_MeV"], checks[t]["sigma_ib_removed_only"],
                   checks[t]["sigma_with_charm_and_indep_scale"]],
                  [val, err, pull, b0, pull_noib, pull_cs])
            close(checks[t]["sigma_Rc_envelope_range"], pull_env)
            close([public["SP_minus_BMWc_pulls_by_MeV"][str(t)],
                   public["SP_minus_BMWc_ib_only_pulls_by_MeV"][str(t)]],
                  [pull, pull_noib])
            if t <= 500:
                pv_al, pe_al = data["Pet16_all"]
                pull_pet_al = (val - pv_al) / math.hypot(err, pe_al)
                pg_mpi, pge_mpi = np.array(hisq_g[t]) * (135/160)
                pull_pet_mpi = (s["chi14_sp_MeV"] - pg_mpi) / math.hypot(s["chi14_sp_err_MeV"], pge_mpi)
                close([checks[t]["sigma_vs_Petreczky_aligned"], checks[t]["sigma_vs_Petreczky_mpi_rescaled"],
                       public["SP_minus_Petreczky_aligned_pulls_by_MeV"][str(t)]],
                      [pull_pet_al, pull_pet_mpi, pull_pet_al])
            else:
                assert checks[t]["sigma_vs_Petreczky_aligned"] is None
                assert checks[t]["sigma_vs_Petreczky_mpi_rescaled"] is None
            assert checks[t]["SP_in_mean"] == (t != 570)
            if t != 570:
                data["Ath22_SP"] = [val, err]
        if t == 570:
            q = ptbc["T570_continuum"]
            data["Bonanno24_PTBC"] = np.array([q["chi14_MeV"], q["chi14_err_MeV"]]) * math.sqrt(ptbc["m_s_over_m_l"]/h) * r14
        assert sorted(data) == sorted(v["name"] for v in r["inputs"])
        assert r["bmwc_interpolated"] == (t not in tb)
        y, e = np.array(list(data.values())).T
        weights = e**-2 / np.sum(e**-2)
        close([data[i["name"]] for i in r["inputs"]], [[i["chi14_MeV"], i["err_MeV"]] for i in r["inputs"]])
        close([i["weight"] for i in r["inputs"]], weights)
        close([r["bmwc_weight"], public["BMWc_pointwise_weights_by_MeV"][str(t)]], weights[0])
        mean = weights @ y
        variance = np.sum((weights*e)**2)
        s2 = max(1., np.sum(((y-mean)/e)**2) / max(1, len(e)-1))
        close([r["chi14_iso_MeV"], r["birge_S"], r["stat_single_MeV"]], [mean, math.sqrt(s2), math.sqrt(variance)])
        if len(e) == 1:
            assert t >= 600 and loo[t] is None and weights[0] == 1
        else:
            other = np.average(y[1:], weights=e[1:]**-2)
            scatter = np.sum(((other - y[1:])/e[1:])**2)
            var = max(1., scatter / max(1, len(e)-2)) / np.sum(e[1:]**-2)
            close([loo[t]["mean"], loo[t]["err_inflated"]], [other, math.sqrt(var)])
        p = weights[1]*e[1]/mean if t <= 500 else 0.
        quantities.append([mean, s2*variance/mean**2, weights[0]*b/mean, p, c])
    mean, scatter_var, share, p, c = np.array(quantities).T
    j = share[:, None] * delta
    bmw_var = (share * sig)**2
    mask = (tb >= 290) & (tb <= 600)
    print("Mean, error, weight and omission checks passed, including the four BMWc-only nodes.")
    print("SP pulls:", ", ".join(f"{t} MeV {checks[t]['sigma']:+.4f}" for t in (300, 365)))
    return mean, scatter_var, share, p, c, j, bmw_var, (tb[mask], yk[mask], tau[mask])


def check_fit(t, y, v, saved, record=None):
    """Solve normal equations, independently of the production QR method."""
    close(saved["T_MeV"], t)
    n = len(t)
    z = np.log(y)
    x = np.c_[np.ones(n), np.log(400 / t)]
    precision = np.linalg.inv(v)
    g = x.T @ precision
    u = np.linalg.inv(g @ x)
    h = u @ g
    loga, b = h @ z
    a = math.exp(loga)
    res = z - x @ [loga, b]
    chi = res @ precision @ res
    cov = np.diag([a, 1.]) @ u @ np.diag([a, 1.])
    # Fixing b is also a conditional Gaussian calculation in log A and b.
    af = math.exp(loga + u[0, 1] / u[1, 1] * (2 - b))
    ef = af * math.sqrt(u[0, 0] - u[0, 1]**2 / u[1, 1])
    chif = chi + (b-2)**2/u[1, 1]
    check = {
        "A400_free": a, "A400_free_err": math.sqrt(cov[0, 0]),
        "b_free": b, "b_free_err": math.sqrt(cov[1, 1]),
        "chi2_free": chi, "dof_free": n-2,
        "A400_b2": af, "A400_b2_err": ef, "chi2_b2": chif, "dof_b2": n-1,
    }
    for result in (saved,) if record is None else (saved, record):
        close([result[k] for k in check], list(check.values()))
        if "cov_A400_b" in result:
            close(result["cov_A400_b"], cov)
            close(result["corr_A400_b"], u[0, 1] / math.sqrt(u[0, 0]*u[1, 1]))
    if "error_components" in saved:
        close(saved["influence_logA_b"], h)
        close(saved["cov_logA_b"], u)
        terms = saved["error_components"]
        for component in terms.values():
            close(np.diag(component["cov_A400_b"]), [component["A400_err_MeV"]**2, component["b_err"]**2])
        close(sum(np.array(v["cov_A400_b"]) for v in terms.values()), cov)
        close(terms["scale"]["A400_err_MeV"], 0.03*a)
        close(terms["scale"]["b_err"], 0.0)
    return check


def check_covariance(summary, public):
    y, st2, share, p, c, j, b2, bmwc = inputs(summary, public)
    d = summary["module_DE_reconcile"]
    saved = d["fit_covariance"]
    records = public["power_law"]
    # Rebuild from the diagonal variances and from pairwise covariances
    # between distinct nodes. No use of the exported spline matrix.
    v = np.diag(st2)
    for i in range(len(y)):
        for k in range(i):
            v[i, k] = v[k, i] = j[i] @ j[k] + p[i]*p[k]
    common = 0.03**2 + np.outer(c, c)
    v += common
    eig = np.linalg.eigvalsh(v)
    assert min(eig) > 0
    close(saved["T_MeV"], GRID)
    close(saved["chi14_iso_MeV"], y)
    close(saved["log_covariance"], v)
    close(saved["correlation"], v / np.sqrt(np.outer(np.diag(v), np.diag(v))))
    close(saved["charm_log_shift"], c)
    close(saved["scale_log_shift"], 0.03)
    close(saved["BMWc_fraction_of_mean"], share)
    close(saved["converted_fraction_of_mean"], 1-share)
    close(saved["BMWc_weighted_log_errors"], np.sqrt(b2))
    close(share[:, None] * np.asarray(saved["BMWc_log_spline_L"]) *
          np.asarray(saved["BMWc_knot_log_errors"]), j)
    close(saved["Petreczky_weighted_log_errors"], p)
    close(sum(np.array(x) for x in saved["log_covariance_diagonal_by_component"].values()), np.diag(v))
    close([r["tot_iso_MeV"] for r in d["reconciled_curve"] if r["T_MeV"] >= 300],
          y * np.sqrt(np.diag(v)))
    # Independently propagate equicorrelated knot errors at fixed marginals.
    rho_step = np.outer(j.sum(axis=1), j.sum(axis=1)) - j @ j.T
    np.fill_diagonal(rho_step, 0)
    remainder = b2 - np.sum(j**2, axis=1)
    assert np.min(remainder) >= -1e-13
    csmall = c*(1-share)
    variants = {
        "scale_charm_shared_only": np.diag(st2) + common,
        "bmwc_knot_rho_0.5": v + 0.5*rho_step,
        "bmwc_knot_rho_0.9": v + 0.9*rho_step,
        "no_interpolation_remainder": v - np.diag(remainder),
        "petreczky_diagonal": v - np.outer(p, p) + np.diag(p**2),
        "charm_on_converted_inputs_only": v - np.outer(c, c) + np.outer(csmall, csmall),
    }
    for fit, upper in zip(d["power_law_fits"][-2:], [600, 1000]):
        mask = GRID <= upper
        sub = np.ix_(mask, mask)
        close(fit["log_covariance_min_eigenvalue"], np.linalg.eigvalsh(v[sub])[0])
        close(fit["log_covariance_condition_number"], np.linalg.cond(v[sub]))
        nominal = check_fit(GRID[mask], y[mask], v[sub], fit, records[f"fit_300_{upper}"])
        print(f"300-{upper} MeV: A={nominal['A400_free']:.6f} +/- {nominal['A400_free_err']:.6f} MeV, "
              f"b={nominal['b_free']:.6f} +/- {nominal['b_free_err']:.6f}, "
              f"chi2={nominal['chi2_free']:.6f}/{nominal['dof_free']}.")
        sensitivity = saved["sensitivity"][f"300-{upper}"]
        for key, alt in variants.items():
            record = records["sensitivity_300_600"].get(key) if upper == 600 else None
            check_fit(GRID[mask], y[mask], alt[sub], sensitivity[key], record)
        mask = mask & ~np.isin(GRID, [300, 365, 430, 570])
        nk = "tabulated_BMWc_temperatures"
        check_fit(GRID[mask], y[mask], v[np.ix_(mask, mask)], sensitivity[nk],
                  records["sensitivity_300_600"][nk] if upper == 600 else None)
    tb, yb, tau = bmwc
    close(tb, [290, 350, 420, 500, 600])
    ref = check_fit(tb, yb, np.diag(tau*tau), d["power_law_fits"][0],
                    records["BMWc_only_290_600_diagonal_input_errors"])
    print(f"BMWc-only input-error comparison: A={ref['A400_free']:.5f} +/- {ref['A400_free_err']:.5f} MeV, "
          f"b={ref['b_free']:.5f} +/- {ref['b_free_err']:.5f}.")
    print("Both fit windows, fixed b=2, parameter covariances and sensitivity fits passed.")


def check_conventions(summary):
    """Use zeta'(-1) = 1/12 - ln(Glaisher) instead of differentiating zeta."""
    module = summary["module_B_charm_and_diga"]
    stored = module["diga_prefactor_conventions"]
    with mp.workdps(40):
        one = mp.mpf(1)
        c1 = 4 * (one/12 - mp.log(mp.glaisher)) + 11*one/36 - 11*mp.log(2)/3
        c = mp.exp(5*one/6 + 3*c1) / mp.pi**2
        d_print = mp.exp(5*one/6 - mp.mpf("4.534122")) / mp.pi**2
        d = mp.exp(5*one/6 + 3*c1 + 6*mp.log(2)) / mp.pi**2
        for alpha in [mp.mpf("0.118"), mp.mpf("0.3465")]:
            quotient = (d*(2*mp.pi/alpha)**6) / (c*(4*mp.pi/alpha)**6)
            assert abs(quotient - 1) < mp.mpf("1e-35")
        close(stored["C_Nf0_4pi"], float(c), atol=1e-17)
        close(stored["d_Nf0_2pi_printed"], float(d_print))
        close(stored["d_printed_over_64C"], float(d_print/(64*c)))
        close(stored["d_analytic_over_C"], 64.)
    assert stored["max_relative_product_error_same_flavor_factor"] < 1e-13
    matching = {r["T_MeV"]: r["Rc"] for r in module["Rc_table"]}
    bmw = read("data/bmwc2016_table_s9.json")["rows"]
    tau = InterpolatedUnivariateSpline(np.log([r["T_MeV"] for r in bmw]),
                                      [r["err_log10_chi"] * np.log(10)/4 for r in bmw])
    k = summary["module_DE_reconcile"]["diga_k_factors"]
    assert len(k) == len(module["diga_table"]) == 4
    for result, theory in zip(k, module["diga_table"]):
        t = result["T_MeV"]
        close(t, theory["T_MeV"])
        y = result["BMWc_iso_chi14"]
        k4 = (y / theory["nf4_chi14_MeV"])**4
        close(result["K_nf4"], k4)
        close(result["K_nf4_lat_err"], 4*k4*tau(np.log(t)))
        close(result["K_nf4_lam_range"], sorted((y/q)**4 for q in theory["nf4_chi14_lam_range"]))
        close(result["K_nf3_via_Rc"], (y / theory["nf3_chi14_MeV"])**4 / matching[t])
    print(f"DIGA prefactors: analytic d/C = 64, printed d/(64 C) = {stored['d_printed_over_64C']:.10f}.")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so verification assertions are active.")
    summary, public = read("results_summary.json"), read("result.json")
    assert public["verdict"] == "partial"
    assert public["problem_id"] == summary["problem_id"] == "PC-013894"
    check_covariance(summary, public)
    check_conventions(summary)
    print("Numerical revision checks passed.")


if __name__ == "__main__":
    main()
