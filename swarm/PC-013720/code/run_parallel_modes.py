"""Parallel (max_workers=4, 1 thread/worker) runner for the remaining independent models
in Job 1 v2, reusing completed results from production_modes_v2.json.
"""
import os, sys, json, time
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
sys.path.insert(0, os.path.dirname(__file__))
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import mpmath as mp

from eos import PereiraHybridEOS, TabulatedPTEOS, EnergyPolytropeCSS, MSUN_KM, KM_TO_S, MEV_FM3_TO_KM2
from tov_pert import solve_tov, integrate_interior, compute_overlap_integrals
from mst import check_mst_wronskian
from eob_inspiral import analytic_estimates
from run_production_modes import (
    SLY4_PATH, C500_PATH, OUT_PATH,
    fast_find_star, miao_freq_guess_hz, extract_pole_cauchy,
    lam_at_mu0, fit_mu0, eval_F_and_rat,
)


def _worker_pereira(args):
    M_msun, nq, do_fit, do_z = args
    t0 = time.time()
    eos = PereiraHybridEOS(SLY4_PATH, nq_over_nh=nq, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st, M_max = fast_find_star(eos, M_msun)
    if st is None:
        return None
    fg_i = miao_freq_guess_hz(st)
    fg_f = (1650.0 + 460.0 * (nq - 1.1) / 0.8 if M_msun == 1.4 else
            (1780.0 + 680.0 * (nq - 1.1) / 0.8 if M_msun == 1.8 else 1810.0 + 800.0 * (nq - 1.1) / 0.8))
    im = extract_pole_cauchy(st, fg_i, mode_type="i", do_zerilli=do_z)
    fm = extract_pole_cauchy(st, fg_f, mode_type="f", do_zerilli=(M_msun == 1.4 and nq == 1.50))
    mf = fit_mu0(st, im, fm) if do_fit else None
    mu_use = mf["mu0_R"] if mf else 0.3
    Li = lam_at_mu0(st, im, mu_use)
    Lf = lam_at_mu0(st, fm, mu_use)
    ae_p = analytic_estimates(M_msun, 1.4, im["f_hz"], Li, st.R)
    ae_eq = analytic_estimates(M_msun, M_msun, im["f_hz"], Li, st.R)
    f_isco_p = 1.0 / (6.0**1.5 * np.pi * (M_msun + 1.4) * 4.925490947641267e-6)
    f_isco_eq = 1.0 / (6.0**1.5 * np.pi * (2.0 * M_msun) * 4.925490947641267e-6)
    q_p = 1.4 / M_msun
    Qp_i = im["overlaps"]["Q_Pereira"]
    dphi_P_eq1 = -4.0 * np.pi * 4.8e-3 * (im["f_hz"] / 1000.0)**(-2) * (Qp_i / 1e-2)**2 * (M_msun / 1.4)**(-4) * (st.R / 10.0)**2 * (2.0 * q_p / (1.0 + q_p))
    rec = {
        "M_msun": M_msun, "nq_over_nh": nq, "delta_eps_over_eps_h": float(eos.delta_eps / eos.eps_minus),
        "M_max_msun": M_max, "R_km": float(st.R), "R_pt_km": float(st.R_pt), "Rq_over_R": float(st.R_pt / st.R),
        "k2_static": float(st.k2_static), "Lambda_static": float(st.Lambda_static),
        "f_isco_M14_hz": float(f_isco_p), "f_isco_eq_hz": float(f_isco_eq),
        "i_mode": im, "f_mode": fm, "mu0_fit": mf,
        "Lambda_i_use": Li, "Lambda_f_use": Lf, "sum_Lam_over_stat": float((Li + Lf) / st.Lambda_static),
        "dphi_15pn_M14": float(ae_p["dphi_15pn"]), "dphi_newt_M14": float(ae_p["dphi_newt"]),
        "E_15pn_M14_erg": float(ae_p["E_15pn_erg"]),
        "dphi_15pn_eq_1star": float(ae_eq["dphi_15pn"]),
        "dphi_P_eq1_on_QP": float(dphi_P_eq1),
        "crossed_M14_schw": bool(im["f_hz"] < f_isco_p),
        "elapsed_s": float(time.time() - t0),
    }
    return rec


def _worker_counsell(M_msun):
    eos_c = TabulatedPTEOS(C500_PATH)
    s_ct = solve_tov(eos_c, eos_c.p_t)
    st, M_max = fast_find_star(eos_c, M_msun)
    if st is None or st.R_pt is None:
        return None
    fg_i = miao_freq_guess_hz(st)
    im = extract_pole_cauchy(st, fg_i, mode_type="i", bracket_fracs=(0.08, 0.18, 0.30))
    fm = extract_pole_cauchy(st, 1800.0 + 300.0 * (M_msun - 1.4), mode_type="f", bracket_fracs=(0.10, 0.20, 0.30))
    mf = fit_mu0(st, im, fm) if M_msun in [1.4, 1.8] else None
    mu_use = mf["mu0_R"] if mf else 0.3
    Li = lam_at_mu0(st, im, mu_use); Lf = lam_at_mu0(st, fm, mu_use)
    ae = analytic_estimates(M_msun, M_msun, im["f_hz"], Li, st.R)
    return {
        "M_msun": M_msun, "M_max_msun": M_max, "M_t_msun": float(s_ct.M / MSUN_KM),
        "p_t_MeV": float(eos_c.p_t / MEV_FM3_TO_KM2),
        "eps_minus_MeV": float(eos_c.eps_minus / MEV_FM3_TO_KM2),
        "eps_plus_MeV": float(eos_c.eps_plus / MEV_FM3_TO_KM2),
        "R_km": float(st.R), "Rq_over_R": float(st.R_pt / st.R),
        "Lambda_static": float(st.Lambda_static), "Lambda_i_use": Li, "Lambda_f_use": Lf,
        "i_mode": im, "f_mode": fm, "mu0_fit": mf, "dphi_15pn_eq_1star": float(ae["dphi_15pn"]),
    }


def _worker_mzl(args):
    label, gam, K_km, et, de = args
    eos = EnergyPolytropeCSS(gamma=gam, K_km=K_km, eps_t_MeV=et, delta_eps_MeV=de, cs2_q=1.0)
    st, M_max = fast_find_star(eos, 1.4)
    if st is None or st.R_pt is None:
        return None
    fg_i = miao_freq_guess_hz(st)
    im = extract_pole_cauchy(st, fg_i, mode_type="i", bracket_fracs=(0.10, 0.25, 0.40))
    fm = extract_pole_cauchy(st, 1750.0, mode_type="f", bracket_fracs=(0.15, 0.30))
    ae = analytic_estimates(1.4, 1.4, im["f_hz"], im["Lambda"], st.R)
    Q_mzl = im["overlaps"]["Q_MZL"]
    dphi_mzl = -0.12 * (Q_mzl / 0.01)**2 * (600.0 / im["f_hz"])**2 * (st.R / 12.0)**2
    return {
        "label": label, "eps_t_MeV": et, "delta_eps_MeV": de,
        "pt_over_et": float(eos.p_t / eos.eps_minus), "de_over_et": de / et,
        "R_km": float(st.R), "Rq_over_R": float(st.R_pt / st.R), "M_max_msun": M_max,
        "Lambda_static": float(st.Lambda_static), "i_mode": im, "f_mode": fm,
        "dphi_15pn_eq_1star": float(ae["dphi_15pn"]), "dphi_MZL_eq3_on_QMZL": float(dphi_mzl),
    }


def _worker_conv_group(group: str):
    eos15 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.50, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st15, _ = fast_find_star(eos15, 1.4, rtol=1e-12, atol=1e-14)
    f15_g = 1285.04
    out = []
    if group == "ode_tol":
        for tol in [1e-7, 1e-8, 1e-9, 1e-10, 1e-11]:
            r = extract_pole_cauchy(st15, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=tol, n_max=16, dps=45, do_qnm=False, do_nz=False, do_ov=False)
            out.append({"rtol": tol, "f_hz": r["f_hz"], "Lambda_i": r["Lambda"], "Ihat": r["Ihat"], "fit_rel_err": r["fit_rel_err"]})
    elif group == "r0_psf":
        o_r0 = []
        for r0_v in [1e-3, 1e-4, 1e-5, 1e-6]:
            st_r = solve_tov(eos15, st15.p_c, r0=r0_v, rtol=1e-11, atol=1e-13)
            r = extract_pole_cauchy(st_r, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=1e-9, n_max=16, dps=45, do_qnm=False, do_nz=False, do_ov=False)
            o_r0.append({"r0_km": r0_v, "R_km": float(st_r.R), "f_hz": r["f_hz"], "Lambda_i": r["Lambda"]})
        o_psf = []
        for psf in [1e-10, 1e-12, 1e-14, 1e-15]:
            st_p = solve_tov(eos15, st15.p_c, rtol=1e-11, atol=1e-13, p_surf_frac=psf)
            r = extract_pole_cauchy(st_p, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=1e-9, n_max=16, dps=45, do_qnm=False, do_nz=False, do_ov=False)
            o_psf.append({"p_surf_frac": psf, "R_km": float(st_p.R), "f_hz": r["f_hz"], "Lambda_i": r["Lambda"]})
        return {"r0": o_r0, "p_surf_frac": o_psf}
    elif group == "mst":
        w15 = 2.0 * np.pi * f15_g * KM_TO_S
        for nm, dp in [(12, 35), (16, 45), (20, 55), (24, 70)]:
            _, _, wr = check_mst_wronskian(st15.M, st15.R, w15, n_max=nm, dps=dp)
            r = extract_pole_cauchy(st15, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=1e-10, n_max=nm, dps=dp, do_qnm=False, do_nz=False, do_ov=False)
            out.append({"n_max": nm, "dps": dp, "W_rel": float(wr), "f_hz": r["f_hz"], "Lambda_i": r["Lambda"]})
    elif group == "eos_matching":
        for imode_s, pt_ov in [("loglog_pchip", 6.71e34), ("loglog_pchip", None), ("loglog_spline", None), ("linear", None)]:
            e_v = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.50, cs2_q=1.0, sly4_interp=imode_s, pt_override_cgs=pt_ov)
            s_v, _ = fast_find_star(e_v, 1.4)
            r_v = extract_pole_cauchy(s_v, 1285.0, mode_type="i", bracket_fracs=(0.05,), do_qnm=True, do_nz=False, do_ov=True)
            out.append({
                "interp": imode_s, "pt_ov_cgs": pt_ov, "p_t_cgs": float(e_v.pt_cgs),
                "R_km": float(s_v.R), "Rq_over_R": float(s_v.R_pt / s_v.R),
                "f_hz": r_v["f_hz"], "Lambda_i": r_v["Lambda"], "Ihat": r_v["Ihat"],
                "T_qnm_s": r_v["qnm"]["T_qnm_s"], "Q_P": r_v["overlaps"]["Q_Pereira"],
            })
    return {group: out}


def main():
    t_all = time.time()
    data = json.load(open(OUT_PATH))
    done_p = {(round(r["M_msun"], 2), round(r["nq_over_nh"], 3)) for r in data["pereira"]}

    # Full Pereira grid (skip already completed)
    grid_spec = [
        (1.4, [1.075, 1.10, 1.15, 1.20, 1.30, 1.40, 1.50, 1.60, 1.70, 1.80, 1.90]),
        (1.8, [1.10, 1.30, 1.50, 1.70, 1.90]),
        (2.0, [1.10, 1.30, 1.50, 1.70, 1.90]),
    ]
    fit_targets = {(1.4, 1.10), (1.4, 1.50), (1.4, 1.90), (1.8, 1.50), (2.0, 1.50)}
    jobs_p = []
    for M_msun, nqs in grid_spec:
        for nq in nqs:
            if (round(M_msun, 2), round(nq, 3)) not in done_p:
                jobs_p.append((M_msun, nq, (M_msun, nq) in fit_targets, M_msun == 1.4 and nq in [1.50, 1.90]))

    def save():
        with open(OUT_PATH, "w") as f:
            json.dump(data, f, indent=2)

    n_workers = int(os.environ.get("PC_WORKERS", "4"))
    print(f"=== Running {len(jobs_p)} Pereira jobs with {n_workers} workers ===", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_worker_pereira, j): j for j in jobs_p}
        for fu in as_completed(futs):
            j = futs[fu]
            try:
                rec = fu.result()
                if rec is not None:
                    data["pereira"].append(rec)
                    save()
                    im, fm = rec["i_mode"], rec["f_mode"]
                    print(
                        f"  [P] M={rec['M_msun']:.1f} nq={rec['nq_over_nh']:.3f} ({rec['elapsed_s']:.0f}s) | R={rec['R_km']:.3f} Rq/R={rec['Rq_over_R']:.3f} "
                        f"| f_i={im['f_hz']:7.2f} ({'IN' if rec['crossed_M14_schw'] else 'OUT':3s}) Lam_i={rec['Lambda_i_use']:.4g} fitE={im['fit_rel_err']:.1e} "
                        f"| Tq={im['qnm']['T_qnm_s']:.2e}s Q_P={im['overlaps']['Q_Pereira']:+.2e} sum/st={rec['sum_Lam_over_stat']:.4f} | dphi15={rec['dphi_15pn_M14']:+.2e}",
                        flush=True,
                    )
                    if rec["mu0_fit"]:
                        mf = rec["mu0_fit"]
                        print(f"      mu0*R={mf['mu0_R']:.3f}, max_rel_err={mf['max_rel_err']:.3e}, sum/st={mf['sum_Lam_over_static']:.4f}", flush=True)
            except Exception as e:
                print(f"  [P FAIL] {j}: {e}", flush=True)

    # Sort Pereira cleanly
    data["pereira"].sort(key=lambda r: (r["M_msun"], r["nq_over_nh"]))
    save()

    # Detuning curve & nq11 Cauchy dw check (fast, serial)
    print("\n=== Forensic Detuning & nq11 Cauchy dw check ===", flush=True)
    eos11 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.10, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st11, _ = fast_find_star(eos11, 1.4)
    f11 = [r["i_mode"]["f_hz"] for r in data["pereira"] if r["M_msun"] == 1.4 and abs(r["nq_over_nh"] - 1.1) < 1e-6][0]
    w11 = 2.0 * np.pi * f11 * KM_TO_S
    data["pereira_detuning_1p1"] = []
    for df in [-0.50, -0.20, -0.14, -0.10, -0.05, -0.02, -0.005, 0.0, 0.005, 0.02, 0.05, 0.15]:
        ft = f11 + df
        _, _, _, pf = integrate_interior(st11, 2.0 * np.pi * ft * KM_TO_S, rtol=1e-9, atol=1e-11, return_profiles=True)
        ov = compute_overlap_integrals(st11, pf)
        dp = -4.0 * np.pi * 4.8e-3 * (ft / 1000.0)**(-2) * (ov["Q_Pereira"] / 1e-2)**2 * (st11.R / 10.0)**2
        data["pereira_detuning_1p1"].append({"df_hz": df, "f_hz": ft, "Q_P": float(ov["Q_Pereira"]), "Q_MZL": float(ov["Q_MZL"]), "dphi_P_eq1": float(dp)})
        print(f"  df={df:+.3f} Hz: Q_P={ov['Q_Pereira']:+.5f}, Q_MZL={ov['Q_MZL']:+.5f}, dphi_P={dp:+.4f} rad", flush=True)
    nq11_dw = []
    for df_c in [0.001, 0.003, 0.01, 0.03]:
        dw_c = 2.0 * np.pi * df_c * KM_TO_S
        Fm, _, _, _, _ = eval_F_and_rat(st11, w11 - dw_c, 0.3 / st11.R, rtol=1e-10, n_max=18, dps=50)
        Fp, _, _, _, _ = eval_F_and_rat(st11, w11 + dw_c, 0.3 / st11.R, rtol=1e-10, n_max=18, dps=50)
        Lam_est = 0.5 * (Fm - Fp) * (2.0 * dw_c / w11) / st11.M**5
        nq11_dw.append({"df_hz": df_c, "Lambda_i_est": float(Lam_est)})
        print(f"  nq11 Cauchy df={df_c:.3f} Hz: Lam_i={Lam_est:.6f}", flush=True)
    save()

    # Counsell 500.dat
    print("\n=== Counsell 500.dat ===", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_worker_counsell, m): m for m in [1.4, 1.6, 1.8, 2.0]}
        for fu in as_completed(futs):
            m = futs[fu]
            try:
                rec = fu.result()
                if rec:
                    data["counsell_500"].append(rec)
                    im = rec["i_mode"]
                    print(f"  [C500] M={m:.1f}: R={rec['R_km']:.3f} Rq/R={rec['Rq_over_R']:.3f} f_i={im['f_hz']:.2f} Lam_i={rec['Lambda_i_use']:.4g} Q_P={im['overlaps']['Q_Pereira']:+.2e} dphi15={rec['dphi_15pn_eq_1star']:+.2e}", flush=True)
                else:
                    print(f"  [C500] M={m:.1f}: hadronic or above M_max", flush=True)
            except Exception as e:
                print(f"  [C500 FAIL] M={m}: {e}", flush=True)
    data["counsell_500"].sort(key=lambda r: r["M_msun"])
    save()

    # MZL surrogates
    print("\n=== MZL CSS c_s^2=1 Surrogates ===", flush=True)
    mzl_specs = [
        ("soft_poly_g2_R12", 2.0, 125.0, 300.0, 40.0),
        ("soft_poly_g2_R12", 2.0, 125.0, 300.0, 100.0),
        ("soft_poly_g2_R12", 2.0, 125.0, 350.0, 150.0),
        ("soft_poly_g2_R12", 2.0, 125.0, 400.0, 80.0),
        ("soft_poly_g2_R12", 2.0, 125.0, 400.0, 160.0),
        ("stiff_poly_g2_R14", 2.0, 190.8685337972, 300.0, 40.0),
        ("stiff_poly_g2_R14", 2.0, 190.8685337972, 300.0, 100.0),
        ("stiff_poly_g2_R14", 2.0, 190.8685337972, 400.0, 160.0),
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_worker_mzl, s): s for s in mzl_specs}
        for fu in as_completed(futs):
            s = futs[fu]
            try:
                rec = fu.result()
                if rec:
                    data["mzl_surrogates"].append(rec)
                    im = rec["i_mode"]
                    print(f"  [MZL] {rec['label']} ({rec['eps_t_MeV']:.0f},{rec['delta_eps_MeV']:.0f}) f_i={im['f_hz']:.1f} Lam_i={im['Lambda']:.4g} Ihat={im['Ihat']:.3e} Q_MZL={im['overlaps']['Q_MZL']:+.2e} dphi15={rec['dphi_15pn_eq_1star']:+.2e}", flush=True)
            except Exception as e:
                print(f"  [MZL FAIL] {s}: {e}", flush=True)
    save()

    # Convergence groups
    print("\n=== Convergence Tables ===", flush=True)
    conv = {"nq11_cauchy_dw": nq11_dw}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_worker_conv_group, g): g for g in ["ode_tol", "r0_psf", "mst", "eos_matching"]}
        for fu in as_completed(futs):
            g = futs[fu]
            try:
                conv.update(fu.result())
                print(f"  [CONV] {g} done", flush=True)
            except Exception as e:
                print(f"  [CONV FAIL] {g}: {e}", flush=True)
    data["convergence"] = conv
    save()
    print(f"\nALL PARALLEL JOB 1 v2 DONE in {(time.time()-t_all)/60:.1f} min!", flush=True)


if __name__ == "__main__":
    main()
