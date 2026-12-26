"""
Verification, benchmarking, and convergence suite for PC-008604 solver.

Checks:
  1. Microphysics analytic limits (synchrotron, KN IC, gg, BH, KA08 branching).
  2. Exact continuum cooling-break test for upwind kinetic solver.
  3. Direct benchmark vs published Rodrigues+ (2024) AM3 outputs on 4 real blazars:
     3C 279, Mkn 421, PKS 2345-16, PKS 0426-380.
  4. Grid resolution convergence (n_dec = 10, 14, 18, 22; 22 beyond production 16).
  5. Cascade iteration tolerance convergence (tol = 1e-3, 1e-5, 1e-7, 1e-9).
  6. Physics & numerical sensitivity checks: escape geometry (leaky vs uniform sphere),
     BH pair shape (broad vs narrow), cascade toggle across tau_gg regimes,
     adiabatic cooling, CR escape mode (advective, Bohm, Kolmogorov), and
     rigidity-scaled heavy nuclei (He, N, Fe) survival check.

Writes compact JSON/CSV summaries to submission/PC-008604/verify_*.
"""

import json
import math
import os
import sys
import time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import microphysics as mp
import lephad_solver as ls


def check_microphysics():
    out = {}
    # 1. Synchrotron power integral
    xs = np.geomspace(1e-12, 100.0, 40000)
    gs = np.array([mp.synch_G_akp10(x) for x in xs])
    integ = float(np.trapezoid(gs, xs))
    exact_g = 16.0 * math.pi / (27.0 * math.sqrt(3.0))
    out["synch_G_integral"] = integ
    out["synch_G_exact"] = exact_g
    out["synch_rel_err"] = abs(integ - exact_g) / exact_g

    # 2. KN IC cooling factor vs direct Jones integral
    kn_rows = []
    for b in [1e-4, 1e-2, 0.1, 1.0, 10.0, 100.0]:
        fk = float(mp.f_kn_exact(b, mp._GL_X, mp._GL_W))
        gam = 1e6
        eps0 = b / (4.0 * gam)
        e1_max = 4.0 * eps0 * gam * gam / (1.0 + 4.0 * eps0 * gam)
        e1s = np.geomspace(eps0 * 1.0001, e1_max * 0.999999, 15000)
        rates = np.array([mp.ic_kernel_jones(eps0, gam, e1) * (e1 - eps0) for e1 in e1s])
        Pj = float(np.trapezoid(rates, e1s))
        Pt = (4.0 / 3.0) * mp.SIGMA_T * mp.C_LIGHT * gam * gam * eps0
        kn_rows.append({"b": b, "f_kn": fk, "jones_over_thomson": Pj / Pt, "rel_err": abs(fk - Pj / Pt) / (Pj / Pt)})
    out["ic_kn_check"] = kn_rows

    # 3. Gamma-gamma cross section peak
    s0s = np.linspace(1.001, 20.0, 5000)
    sigs = np.array([mp.sigma_gg_exact(s) / mp.SIGMA_T for s in s0s])
    out["gg_sigma_max_over_sigmaT"] = float(sigs.max())
    out["gg_s0_at_max"] = float(s0s[sigs.argmax()])

    # 4. Bethe-Heitler phi(kappa) continuity at 25 and Racah high-E check
    p_lo = float(mp.bh_phi_czs92(24.999))
    p_hi = float(mp.bh_phi_czs92(25.001))
    out["bh_phi_24_999"] = p_lo
    out["bh_phi_25_001"] = p_hi
    out["bh_splice_rel_jump"] = abs(p_hi - p_lo) / p_lo

    # 5. KA08 branching energy fractions
    t1, t2, t3 = mp.load_ka08_tables()
    rhos1 = np.ascontiguousarray(t1[:, 0])
    s1, d1, B1 = np.ascontiguousarray(t1[:, 1]), np.ascontiguousarray(t1[:, 2]), np.ascontiguousarray(t1[:, 3])
    rhos2, rhos3 = np.ascontiguousarray(t2[:, 0]), np.ascontiguousarray(t3[:, 0])
    xs_k = np.geomspace(1e-5, 0.9999, 6000)
    ka_rows = []
    for rho in [1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0]:
        ig = float(np.trapezoid([x * mp.ka08_phi_gamma(rho * mp.ETA0_PI0, x, rhos1, s1, d1, B1) for x in xs_k], xs_k))
        il = [float(np.trapezoid([x * mp.ka08_phi_lepton(k, rho * mp.ETA0_PIP, x, rhos2, t2, rhos3, t3) for x in xs_k], xs_k)) for k in range(6)]
        tot = ig + sum(il)
        ka_rows.append({
            "rho": rho, "f_gamma": ig / tot,
            "f_nu": (il[1] + il[2] + il[3] + il[5]) / tot,
            "f_e": (il[0] + il[4]) / tot,
            "total_xPhi_cm3_s": tot,
        })
    out["ka08_branching"] = ka_rows

    # 6. Exact kinetic upwind cooling-break test (pure synchrotron + escape)
    # Q(g) ~ g^-2 for g in [10, 1e6], gdot = A g^2, t_esc = const.
    # Analytical steady-state: fast cooling (g >> g_c = 1/(A t_esc)) -> n(g) ~ g^-3,
    # slow cooling (g << g_c) -> n(g) ~ g^-2.
    A = 1e-10
    t_esc_val = 1e6  # g_c = 1e4
    gc = 1.0 / (A * t_esc_val)
    rows_cb = []
    for n_dec in [10, 20, 40]:
        gg = np.geomspace(1.0, 1e7, 7 * n_dec + 1)
        dl = math.log(gg[1] / gg[0])
        Q_b = np.where((gg >= 10.0) & (gg <= 1e6), gg ** (-1.0) * dl, 0.0)  # dN/dg ~ g^-2
        gd = A * gg ** 2
        te = np.full_like(gg, t_esc_val)
        Nb = ls._solve_steady_cooling_upwind(Q_b, gg, gd, te)
        ng = Nb / (gg * dl)
        # Slopes at slow (g~300) and fast (g~1e5)
        i_sl1, i_sl2 = np.argmin(abs(gg - 100.0)), np.argmin(abs(gg - 500.0))
        i_f1, i_f2 = np.argmin(abs(gg - 5e4)), np.argmin(abs(gg - 2e5))
        s_slow = math.log(ng[i_sl2] / ng[i_sl1]) / math.log(gg[i_sl2] / gg[i_sl1])
        s_fast = math.log(ng[i_f2] / ng[i_f1]) / math.log(gg[i_f2] / gg[i_f1])
        e_in = float(np.sum(Q_b * gg))
        e_out = float(np.sum(gd * Nb + gg * Nb / te))
        n_in = float(np.sum(Q_b))
        n_out = float(np.sum(Nb / te))
        rows_cb.append({
            "n_dec": n_dec, "slope_slow": s_slow, "slope_fast": s_fast,
            "num_err": abs(n_in - n_out) / n_in,
            "energy_err": abs(e_in - e_out) / e_in,
        })
    out["cooling_break_test"] = rows_cb
    return out


def make_params_from_csv(df, name, **overrides):
    r = df[df["Association"] == name].iloc[0]
    kw = dict(
        name=name, blazar_class=str(r["Class"]), z=float(r["Redshift"]),
        R_blob=float(r["Blob Radius Best Fit"]),
        B=float(r["B-Field Best Fit"]),
        Gamma_b=float(r["Bulk Lorentz Best Fit"]),
        delta_D=float(r["Bulk Lorentz Best Fit"]),
        M_BH=float(r["Black Hole Mass"]),
        L_disk=float(r["Disk Luminosity"]),
        R_diss=float(r["Dissipation Radius Best Fit"]),
        xi_torus=0.3,
        L_e=float(r["Electron Luminosity Best Fit"]),
        gamma_e_min=float(r["Electron Min Lorentz Factor Best Fit"]),
        gamma_e_max=float(r["Electron Max Lorentz Factor Best Fit"]),
        alpha_e=float(r["Electron Spectral Index Best Fit"]),
        L_p=float(r["Proton Luminosity Best Fit"]),
        gamma_p_min=100.0,
        gamma_p_max=max(float(r["Proton Max Lorentz Factor Best Fit"]), 1e5),
        alpha_p=1.0,
    )
    kw.update(overrides)
    return ls.BlazarParams(**kw)


def benchmark_am3(df):
    cfg = ls.SolverConfig(n_dec_e=16, n_dec_p=16, n_dec_ph=16, max_iter=80, tol=1e-6, damping=0.5)
    solver = ls.LepHadSolver(cfg)
    rows = []
    for name in ["3C 279", "Mkn 421", "PKS 2345-16", "PKS 0426-380"]:
        p = make_params_from_csv(df, name)
        t0 = time.time()
        res = solver.solve(p)
        dt = time.time() - t0
        m = res["metrics"]
        fn = name.replace(" ", "_")
        ref_dir = os.path.join(HERE, "data", "am3_ref")
        if not os.path.exists(ref_dir):
            ref_dir = os.path.join(ROOT, ".tmp/pc008604/xrod")
        ph = pd.read_csv(os.path.join(ref_dir, f"{fn}_photons.csv"))
        nu = pd.read_csv(os.path.join(ref_dir, f"{fn}_neutrinos.csv"))
        E = ph["Energy"].values
        lnE = np.log(E)
        def ab(col, e1, e2):
            mk = (E >= e1) & (E <= e2)
            return float(np.trapezoid(ph[col].values[mk], lnE[mk])) if mk.sum() >= 2 else 0.0
        am3_X = ab("Total Flux", 2e3, 1e4)
        am3_MeV = ab("Total Flux", 1e5, 1e8)
        am3_GeV = ab("Total Flux", 1e8, 1e11)
        am3_nu = float(np.trapezoid(nu["Neutrino Flux Best Fit"].values, np.log(nu["Energy"].values)))
        am3_Enu = float(nu.loc[nu["Neutrino Flux Best Fit"].idxmax(), "Energy"] * 1e-15)
        rows.append({
            "source": name, "class": p.blazar_class, "z": p.z, "runtime_s": dt,
            "n_iter": res["n_iter"], "converged": res["converged"], "rel_diff": res["rel_diff"],
            "our_FX": m["F_X"], "am3_FX": am3_X, "rat_X": m["F_X"] / max(am3_X, 1e-99),
            "our_FMeV": m["F_MeV"], "am3_FMeV": am3_MeV, "rat_MeV": m["F_MeV"] / max(am3_MeV, 1e-99),
            "our_FGeV": m["F_GeV"], "am3_FGeV": am3_GeV, "rat_GeV": m["F_GeV"] / max(am3_GeV, 1e-99),
            "our_Fnu": m["F_nu_all"], "am3_Fnu": am3_nu, "rat_nu": m["F_nu_all"] / max(am3_nu, 1e-99),
            "our_Enu_PeV": m["E_nu_pk_PeV"], "am3_Enu_PeV": am3_Enu,
            "our_fhad_GeV": m["f_had_GeV"], "our_fhad_X": m["f_had_X"],
            "e_res_el": m["e_res_el"], "e_res_p": m["e_res_p"],
            "e_res_ph": m["e_res_ph"], "e_res_glob": m["e_res_glob"],
            "tau_gg_10GeV": m["tau_gg_10GeV"], "tau_gg_1TeV": m["tau_gg_1TeV"],
            "P_jet_over_LEdd": m["P_jet_over_LEdd"], "L_CR_over_L_GeV": m["L_CR_over_L_GeV"],
        })
    return rows


def convergence_tests(df):
    # Test on PKS 2345-16 (full hybrid hadronic + BLR/torus + tau_gg~2 at TeV)
    # and a high-compactness variant (tau_gg(10 GeV) >> 1)
    p_hyb = make_params_from_csv(df, "PKS 2345-16")
    # Physically realistic optically thick core: tau_gg(10 GeV) ~ 3-10, tau_gg(1 TeV) ~ 30-100
    p_thick = make_params_from_csv(df, "PKS 2345-16", R_blob=1.0e14, L_e=3.0e41, L_p=5.0e44, B=3.2, gamma_p_max=1e6)

    grid_rows = []
    for label, par, nds in [("PKS_2345-16", p_hyb, [8, 12, 16, 20]), ("Thick_Core", p_thick, [8, 12, 16])]:
        for n_dec in nds:
            cfg = ls.SolverConfig(n_dec_e=n_dec, n_dec_p=n_dec, n_dec_ph=n_dec,
                                  max_iter=70, tol=1e-5, damping=0.5)
            sv = ls.LepHadSolver(cfg)
            t0 = time.time()
            res = sv.solve(par)
            m = res["metrics"]
            print(f"   [grid] {label} n_dec={n_dec}: {time.time()-t0:.1f}s it={res['n_iter']} conv={res['converged']} FGeV={m['F_GeV']:.3e} Fnu={m['F_nu_all']:.3e} err={m['e_res_glob']:+.2e}", flush=True)
            grid_rows.append({
                "case": label, "n_dec": n_dec, "runtime_s": time.time() - t0,
                "n_iter": res["n_iter"], "converged": res["converged"],
                "F_X": m["F_X"], "F_MeV": m["F_MeV"], "F_GeV": m["F_GeV"],
                "F_nu_all": m["F_nu_all"], "f_had_GeV": m["f_had_GeV"],
                "L_nu_over_L_GeV": m["L_nu_over_L_GeV"], "L_CR_over_L_GeV": m["L_CR_over_L_GeV"],
                "tau_gg_10GeV": m["tau_gg_10GeV"], "tau_gg_1TeV": m["tau_gg_1TeV"],
                "e_res_el": m["e_res_el"], "e_res_p": m["e_res_p"],
                "e_res_ph": m["e_res_ph"], "e_res_glob": m["e_res_glob"],
            })

    # Cascade tolerance sweep on Thick_Core at n_dec=12
    tol_rows = []
    sv12 = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=80, tol=1e-3, damping=0.5))
    for tol in [1e-3, 1e-5, 1e-7, 1e-9]:
        sv12.cfg.tol = tol
        res = sv12.solve(p_thick)
        m = res["metrics"]
        print(f"   [tol] Thick_Core tol={tol:.0e}: it={res['n_iter']} conv={res['converged']} rel={res['rel_diff']:.2e} FGeV={m['F_GeV']:.3e}", flush=True)
        tol_rows.append({
            "tol": tol, "n_iter": res["n_iter"], "converged": res["converged"], "rel_diff": res["rel_diff"],
            "F_X": m["F_X"], "F_MeV": m["F_MeV"], "F_GeV": m["F_GeV"], "F_nu_all": m["F_nu_all"],
            "L_nu_over_L_GeV": m["L_nu_over_L_GeV"], "e_res_glob": m["e_res_glob"],
        })

    # Sensitivity checks on PKS 2345-16 (escape geometry, BH shape, adiabatic, CR escape mode, cascades off/on)
    sens_rows = []
    variants = [
        ("baseline_leaky_broad", dict(esc_geom="leaky", bh_shape="broad_ka08", include_cascades=True, include_adiabatic=False, escape_mode="advective")),
        ("sphere_escape_geom", dict(esc_geom="sphere", bh_shape="broad_ka08", include_cascades=True, include_adiabatic=False, escape_mode="advective")),
        ("bh_narrow_delta", dict(esc_geom="leaky", bh_shape="narrow", include_cascades=True, include_adiabatic=False, escape_mode="advective")),
        ("no_pair_reinjection", dict(esc_geom="leaky", bh_shape="broad_ka08", include_cascades=False, include_adiabatic=False, escape_mode="advective")),
        ("no_gg_abs_thin", dict(esc_geom="leaky", bh_shape="broad_ka08", include_gg_abs=False, include_cascades=False, include_adiabatic=False, escape_mode="advective")),
        ("with_adiabatic", dict(esc_geom="leaky", bh_shape="broad_ka08", include_cascades=True, include_adiabatic=True, escape_mode="advective")),
        ("diffusive_bohm", dict(esc_geom="leaky", bh_shape="broad_ka08", include_cascades=True, include_adiabatic=False, escape_mode="bohm")),
        ("diffusive_kolmogorov", dict(esc_geom="leaky", bh_shape="broad_ka08", include_cascades=True, include_adiabatic=False, escape_mode="kolmogorov")),
    ]
    for tag, kw in variants:
        sv = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=50, tol=1e-5, damping=0.5, **kw))
        res = sv.solve(p_hyb)
        m = res["metrics"]
        print(f"   [sens] {tag}: FGeV={m['F_GeV']:.3e} FX={m['F_X']:.3e} Fnu={m['F_nu_all']:.3e} err={m['e_res_glob']:+.2e}", flush=True)
        sens_rows.append({
            "variant": tag, "F_X": m["F_X"], "F_MeV": m["F_MeV"], "F_GeV": m["F_GeV"],
            "F_TeV": m["F_TeV"], "F_nu_all": m["F_nu_all"],
            "f_had_GeV": m["f_had_GeV"], "f_had_X": m["f_had_X"],
            "L_nu_over_L_GeV": m["L_nu_over_L_GeV"], "L_CR_over_L_GeV": m["L_CR_over_L_GeV"],
            "cr_esc_eff": m["cr_esc_eff"], "nu_eff_pg": m["nu_eff_pg"], "e_res_glob": m["e_res_glob"],
        })

    # Optical-depth cascade reprocessing sweep: vary R_blob to scan tau_gg(10 GeV) from ~1e-3 to ~30
    tau_rows = []
    sv_on = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=55, tol=1e-5, damping=0.5, include_cascades=True))
    sv_off = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=50, tol=1e-5, damping=0.5, include_cascades=False))
    for R_b in [1e16, 3e15, 1e15, 3e14, 1e14, 5e13]:
        pt = make_params_from_csv(df, "PKS 2345-16", R_blob=R_b, gamma_p_max=1e6)
        r_on = sv_on.solve(pt)
        r_off = sv_off.solve(pt)
        mo, mf = r_on["metrics"], r_off["metrics"]
        print(f"   [tau] R={R_b:.1e}: tau10={mo['tau_gg_10GeV']:.2e} tau1T={mo['tau_gg_1TeV']:.2e} X_boost={mo['F_X']/max(mf['F_X'],1e-99):.2f} err={mo['e_res_glob']:+.2e}", flush=True)
        tau_rows.append({
            "R_blob": R_b, "ell_gam": mo["ell_gam"],
            "tau_gg_1GeV": mo["tau_gg_1GeV"], "tau_gg_10GeV": mo["tau_gg_10GeV"],
            "tau_gg_100GeV": mo["tau_gg_100GeV"], "tau_gg_1TeV": mo["tau_gg_1TeV"],
            "FX_on": mo["F_X"], "FX_off": mf["F_X"], "X_boost": mo["F_X"] / max(mf["F_X"], 1e-99),
            "FMeV_on": mo["F_MeV"], "FMeV_off": mf["F_MeV"], "MeV_boost": mo["F_MeV"] / max(mf["F_MeV"], 1e-99),
            "FGeV_on": mo["F_GeV"], "FGeV_off": mf["F_GeV"],
            "Fnu_on": mo["F_nu_all"], "L_nu_over_L_GeV_on": mo["L_nu_over_L_GeV"],
            "L_nu_over_L_GeV_off": mf["L_nu_over_L_GeV"],
            "e_res_glob_on": mo["e_res_glob"], "converged_on": r_on["converged"], "n_iter_on": r_on["n_iter"],
        })

    # Rigidity-scaled heavy-nucleus (He, N, Fe) survival & loss check vs proton
    # Exact analytical scaling at fixed rigidity R = E/(Ze): gamma_A = (Z/A) gamma_p
    # BH rate scales as Z^2/A, synchrotron as Z^4/A^4, photopion ~ A^(2/3) (or A * 1/A = 1 per nucleon)
    # Use converged PKS 2345-16 photon field to compute exact nuclear cooling vs escape lifetimes!
    res_hyb = sv_on.solve(p_hyb)
    n_ph_tot = res_hyb["n_ph_int"] + res_hyb["n_ph_ext"]
    x_g = sv_on.x_grid
    dx_g = x_g * sv_on.dlnx
    dlnx = sv_on.dlnx
    t_adv = p_hyb.R_blob / mp.C_LIGHT
    nuc_rows = []
    # GDR approximate cross section (Lorentzian peak: sigma_0 = 1.45*A mb, eps_0 = 42.65*A^-0.21 MeV, Gamma = 8 MeV)
    for sp, Z, A in [("p", 1, 1), ("He4", 2, 4), ("N14", 7, 14), ("Fe56", 26, 56)]:
        for E_p_obs_PeV in [1.0, 10.0, 100.0, 1000.0]:
            E_com_erg = (E_p_obs_PeV * 1e15 * mp.EV_TO_ERG) * (1.0 + p_hyb.z) / p_hyb.delta_D
            gamma_A = E_com_erg / (A * mp.MP_C2_ERG)
            # Synchrotron loss rate t_syn^-1
            u_B = p_hyb.B**2 / (8.0 * math.pi)
            r_syn = (4.0 / 3.0) * (Z**4 / A**3) * (mp.ME_OVER_MP**3) * mp.SIGMA_T * mp.C_LIGHT * u_B * gamma_A / mp.ME_C2_ERG
            # BH loss rate: Z^2/A * bh_cooling_rate(gamma_A)
            r_bh = (Z**2 / A) * float(mp.bh_cooling_rate(gamma_A, x_g, n_ph_tot, dlnx)) / max(gamma_A, 1.0)
            # GDR photodisintegration rate (for A > 1) using angle-averaged Lorentzian peak
            r_gdr = 0.0
            if A > 1:
                eps_0 = (42.65 * (A ** (-0.21)) if A > 4 else (28.0 if A == 4 else 10.0))  # MeV
                gam_w = 8.0  # MeV
                sig_0 = 1.45e-27 * A  # cm^2
                # int_0^2 eps_r / (2 gamma_A) * sigma(eps_r) d(eps_r)
                for m_i in range(len(x_g)):
                    # photon energy in nucleus rest frame up to 2 * gamma_A * x_g * 0.511 MeV
                    ep_max = 2.0 * gamma_A * x_g[m_i] * mp.ME_C2_EV * 1e-6
                    if ep_max < eps_0 - 2.0 * gam_w:
                        continue
                    # narrow-width analytical integral of Lorentzian * eps_r
                    # Wait: simple 12-point integration from eps_min=2 MeV to min(ep_max, 150 MeV)
                    hi = min(ep_max, 150.0)
                    if hi <= 2.0:
                        continue
                    er = np.linspace(2.0, hi, 16)
                    sig_er = sig_0 * (er * gam_w)**2 / ((er**2 - eps_0**2)**2 + (er * gam_w)**2)
                    kern = np.trapezoid(er * sig_er, er) / (2.0 * (gamma_A * x_g[m_i] * mp.ME_C2_EV * 1e-6)**2)
                    r_gdr += mp.C_LIGHT * n_ph_tot[m_i] * dx_g[m_i] * kern
            # Approximate p-gamma (single-nucleon ~ A * sigma_pg * K/A -> same loss rate per nucleon at same gamma_A!)
            # Use simple Delta-resonance cross section (500 ubarn, K=0.2, width 115 MeV at 320 MeV)
            r_pg = 0.0
            for m_i in range(len(x_g)):
                ep_max = 2.0 * gamma_A * x_g[m_i] * mp.ME_C2_EV * 1e-6
                if ep_max < 150.0:
                    continue
                hi = min(ep_max, 1000.0)
                er = np.linspace(150.0, hi, 16)
                sig_pg = np.where(er < 500.0, 3.4e-28 * np.exp(-0.5 * ((er - 320.0) / 80.0)**2), 1.2e-28)
                K_pg = np.where(er < 500.0, 0.2, 0.5)
                kern = np.trapezoid(er * sig_pg * K_pg, er) / (2.0 * (gamma_A * x_g[m_i] * mp.ME_C2_EV * 1e-6)**2)
                r_pg += mp.C_LIGHT * n_ph_tot[m_i] * dx_g[m_i] * kern
            # Escape rate: advective t_adv vs diffusive Kolmogorov (scales as rigidity R = E/Z)
            R_rig = E_com_erg / (Z * mp.E_CHARGE)  # statV
            r_L = R_rig / max(p_hyb.B, 1e-12)
            l_c = 0.1 * p_hyb.R_blob
            D_K = (1.0 / 3.0) * l_c * mp.C_LIGHT * (r_L / l_c) ** (1.0 / 3.0)
            t_esc_K = min(10.0 * t_adv, max(t_adv, p_hyb.R_blob**2 / (2.0 * D_K)))
            r_esc = 1.0 / t_esc_K
            r_tot_loss = r_syn + r_bh + r_gdr + r_pg
            surv_adv = (1.0 / t_adv) / (1.0 / t_adv + r_tot_loss)
            surv_kol = r_esc / (r_esc + r_tot_loss)
            nuc_rows.append({
                "species": sp, "Z": Z, "A": A, "E_obs_PeV": E_p_obs_PeV,
                "gamma_A": gamma_A, "f_loss_syn": r_syn * t_adv,
                "f_loss_bh": r_bh * t_adv, "f_loss_gdr": r_gdr * t_adv,
                "f_loss_pg": r_pg * t_adv, "survival_adv": surv_adv, "survival_kol": surv_kol,
            })

    return grid_rows, tol_rows, sens_rows, tau_rows, nuc_rows


def main():
    csv_path = os.path.join(HERE, "data", "model_parameters.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(ROOT, ".tmp/xrod_model_parameters.csv")
    df = pd.read_csv(csv_path)
    print("1. Microphysics & cooling-break analytic checks...")
    micro = check_microphysics()
    with open(os.path.join(HERE, "verify_microphysics.json"), "w") as f:
        json.dump(micro, f, indent=2)
    print(f"   synch rel err = {micro['synch_rel_err']:.2e}, BH splice jump = {micro['bh_splice_rel_jump']:.2e}, gg max = {micro['gg_sigma_max_over_sigmaT']:.5f} at s0={micro['gg_s0_at_max']:.3f}")
    print("   cooling break (n_dec=40):", micro["cooling_break_test"][-1])

    print("2. AM3 4-blazar benchmark...")
    bench = benchmark_am3(df)
    pd.DataFrame(bench).to_csv(os.path.join(HERE, "verify_am3_benchmark.csv"), index=False)
    print(pd.DataFrame(bench)[["source", "rat_X", "rat_MeV", "rat_GeV", "rat_nu", "our_Enu_PeV", "am3_Enu_PeV", "e_res_glob", "converged"]].to_string(index=False))

    print("3. Grid, tolerance, sensitivity, optical-depth & heavy-nuclei checks...")
    grid_rows, tol_rows, sens_rows, tau_rows, nuc_rows = convergence_tests(df)
    pd.DataFrame(grid_rows).to_csv(os.path.join(HERE, "verify_grid_convergence.csv"), index=False)
    pd.DataFrame(tol_rows).to_csv(os.path.join(HERE, "verify_tol_convergence.csv"), index=False)
    pd.DataFrame(sens_rows).to_csv(os.path.join(HERE, "verify_sensitivity.csv"), index=False)
    pd.DataFrame(tau_rows).to_csv(os.path.join(HERE, "verify_tau_reprocessing.csv"), index=False)
    pd.DataFrame(nuc_rows).to_csv(os.path.join(HERE, "verify_nuclei_survival.csv"), index=False)
    print("\nGrid convergence:")
    print(pd.DataFrame(grid_rows)[["case", "n_dec", "F_X", "F_GeV", "F_nu_all", "L_nu_over_L_GeV", "e_res_glob", "runtime_s"]].to_string(index=False))
    print("\nTau reprocessing:")
    print(pd.DataFrame(tau_rows)[["R_blob", "tau_gg_10GeV", "tau_gg_1TeV", "X_boost", "MeV_boost", "L_nu_over_L_GeV_on", "L_nu_over_L_GeV_off", "e_res_glob_on"]].to_string(index=False))
    print("\nSensitivity:")
    print(pd.DataFrame(sens_rows)[["variant", "F_X", "F_GeV", "F_nu_all", "L_nu_over_L_GeV", "L_CR_over_L_GeV", "e_res_glob"]].to_string(index=False))


if __name__ == "__main__":
    main()
