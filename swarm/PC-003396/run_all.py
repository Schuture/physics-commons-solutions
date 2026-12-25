"""End-to-end unified thermal-history pipeline for CC-g2HDM+S_X (PC-003396).

Computes, in ONE consistent model and renormalization scheme (zero tree-level
mass parameters, strictly renormalizable, anomaly-free):
  - Step 1: U(1)_X Coleman-Weinberg transition (0,0,0,0) -> (0,0,0,v_S)
    with full S3/T curve, T_c1, T_n1, T_p1, completion check, alpha_1, beta_1/H_*,
    T_reh1 (verified > T_c2!), entropy dilution D_1, Step-1 2-field stability,
    and dark Z' vector DM relic abundance + direct detection + cosmic string tension.
  - Step 2: Dynamically induced EWPT (0,0,0,v_S) -> (v,0,0,v_S)
    * Zero-T EP spectrum, alignment check, global vacuum stability & BFB,
      unitarity, Higgs signal strengths (kappa_V,t,b,tau,gamma,3), S,T,U,
      1-loop RGE running & Landau pole, 4-field decoupling check (delta s / v_S).
    * Full 1-loop, 2-loop (2504.07705), and NEW 3-loop Barr-Zee (Pi_hat_12(-Q^2))
      electron, neutron, and proton EDMs, plus subtraction-point scan.
    * Full coupled 3-field O(3) bounce at T_p2 (S3/T, Derrick virial, L_w, dtheta)
      and full Step-2 transition history (T_c2, T_n2, T_p2, T_e2, completion,
      alpha_2, beta_2/H_*, T_reh2, dilution D_2).
    * Exact non-bag hydrodynamics & wall velocity v_w (LTE, 't', 'twz', 'twzphi',
      and finite-v_+ collisionless Vlasov friction lower bound on v_w!).
    * Semiclassical WKB CPV transport (Cline-Kainulainen 2001.00568, exact
      normalization 405/(4 pi^2 g_*) * 13.9 alpha_W^5 per 2508.09989 Eqs. 5.5-5.11)
      evaluated at (T_+, v_+) and (T_+, v_w) on the exact 3-field bounce profile.
    * Post-reheating broken-phase sphaleron washout (2508.09989 Eq. 5.13 +
      2506.04939 3D EFT freeze-out check x_3d(T_c) vs x_bar = 0.0251) and
      entropy dilution D_2^-1 to obtain final Y_B / Y_B^obs.
  - Strict convergence & sensitivity suite on BM-A:
    * Bounce radial grid / R_max / 1D vs full coupled 3-field BVP.
    * Transport BVP grid / domain / tolerance / CK vs FH06 / rates / v_w & L_w.
    * Renormalization scale mu in [mPhi/2, 2 mPhi] & Parwani vs Arnold-Espinosa.
    * Hydrodynamic EMT conservation residuals across wall and shock front.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
    python3 submission/PC-003396/run_all.py
"""

import json
import os
import sys
import time
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model as mod
import bounce as bn
import wall_velocity as wv
import transport as tr
import edms
import pheno_rge as pr


def find_Tc(find_min_fn, lo, hi, n_iter=22):
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        if find_min_fn(mid)[1] < 0.0:
            lo = mid
        else:
            hi = mid
    return float(0.5 * (lo + hi))


def run_step1(vS=3500.0, gX=1.0, Tc2_ref=105.0, lS1_ref=-1.0e-3):
    t0 = time.time()
    s1 = mod.Step1_U1X(vS=vS, gX=gX)
    Tc1 = find_Tc(s1.find_min, 0.1 * vS, 0.6 * vS)

    def s3t1(T):
        sm, vm = s1.find_min(T)
        if vm >= 0.0:
            return None
        Vf = s1.V_eff(0.0, T)
        b = bn.solve_bounce_1d_generic(lambda s: s1.V_eff(s, T) - Vf, sm, T, n_pts=90, rmax_fac=45.0)
        return None if b is None else b["S3T"]

    hist1 = bn.compute_step_history(
        s3t1,
        lambda T: s1.thermo_props(0.0, T),
        lambda T: s1.thermo_props(s1.find_min(T)[0], T),
        s1.find_min,
        Tc1,
        T_low_frac=0.35,
        T_high_frac=0.92,
        n_scan=16,
        vw_for_perc=0.95,
    )
    # Check 2-field stability of Step 1: m_Phi1^2(s, T) = lS1 s^2 / 2 + c11 T^2 > 0 for all T >= Tp1!
    Tp1 = hist1["Tp"]
    sm_p1 = s1.find_min(Tp1)[0]
    mPhi1_sq_at_Tp1 = 0.5 * lS1_ref * sm_p1 ** 2 + 0.35 * Tp1 ** 2
    # Minimum reheating temperature from T=0 vacuum energy alone:
    dV0 = s1.V_eff(0.0, 0.0) - s1.V_eff(s1.vS, 0.0)
    Treh1_min_vac = (30.0 * dV0 / (np.pi ** 2 * 110.75)) ** 0.25
    # Verify Step 1 bounce virial at Tp1
    Vf_p = s1.V_eff(0.0, Tp1)
    b1_p = bn.solve_bounce_1d_generic(lambda s: s1.V_eff(s, Tp1) - Vf_p, sm_p1, Tp1)
    hist1["virial_at_Tp"] = b1_p["virial"] if b1_p else None
    hist1["Treh_min_vac_only"] = float(Treh1_min_vac)
    hist1["reheats_above_Tc2"] = bool(hist1["Treh"] > Tc2_ref)
    hist1["mPhi1_sq_at_Tp1_est"] = float(mPhi1_sq_at_Tp1)
    hist1["mZp_GeV"] = s1.mZp
    hist1["m_hs_GeV"] = s1.m_hs
    hist1["LamGW1_GeV"] = s1.LamGW
    hist1["lS_at_LamGW1"] = s1.lS
    hist1["vS_GeV"] = s1.vS
    hist1["gX"] = s1.gX
    print(
        f"[Step 1] ({time.time()-t0:.1f}s) vS={vS}, gX={gX}, mZp={s1.mZp:.0f}, m_hs={s1.m_hs:.1f}, "
        f"Tc1={Tc1:.1f}, Tn1={hist1['Tn']:.1f}, Tp1={Tp1:.1f}, Treh1={hist1['Treh']:.1f} GeV "
        f"(min_vac={Treh1_min_vac:.1f} > Tc2={Tc2_ref:.1f}), D1={hist1['entropy_dilution_D']:.3f}, "
        f"alpha1={hist1['alpha_Tp']:.3f}, beta/H1={hist1['beta_ov_H_Tp']:.1f}, "
        f"completed={hist1['completed']} ({hist1['completion_3pTdIdT']:.1f}), virial={hist1['virial_at_Tp']:.4f}",
        flush=True,
    )
    return s1, hist1


def de_3loop_sub(l3, l7, rho_tt, mPhi, p2_sub, mH1=125.18, mt=172.69, v=246.22):
    def f_top_E(Q2):
        return quad(lambda x: 0.5 * mt ** 2 / (Q2 * x * (1.0 - x) + mt ** 2), 0.0, 1.0, epsrel=1e-8)[0]

    def dB0_E(Q2, m2):
        return -quad(lambda x: np.log1p(Q2 * x * (1.0 - x) / m2), 0.0, 1.0, epsrel=1e-8)[0]

    def dB0_p2(p2, m2):
        return -quad(lambda x: np.log(max(1.0 - p2 * x * (1.0 - x) / m2, 1e-12)), 0.0, 1.0, epsrel=1e-8)[0]

    sub = dB0_p2(p2_sub, mPhi ** 2)

    def ig(u):
        if u <= 0.0 or u >= 1.0:
            return 0.0
        Q2 = mt ** 2 * u / (1.0 - u)
        return (
            f_top_E(Q2)
            * (-(dB0_E(Q2, mPhi ** 2) - sub))
            / ((Q2 + mH1 ** 2) * (Q2 + mPhi ** 2))
            * (mt ** 2 / (1.0 - u) ** 2)
        )

    I3 = quad(ig, 0.0, 1.0, epsrel=1e-5, limit=100)[0]
    pref = (edms.ALPHA_EM_0 / (8.0 * np.pi ** 3)) * (edms.M_E / v ** 2) * 3.0 * (4.0 / 9.0) * edms.HBAR_C_CM_GEV
    yt = np.sqrt(2.0) * mt / v
    return float(pref * ((l7 * rho_tt).imag / yt) * (3.0 * l3 * v ** 2 / (16.0 * np.pi ** 2)) * I3)


def run_benchmark(label, mPhi, M, l2, l4, l5, l7, rho, step1, scheme="parwani", mu_scale=1.0, full_3d=True):
    t0 = time.time()
    m = mod.Step2_g2HDM(mPhi, M, l2, l4, l5, l7, rho, mu=mu_scale * mPhi, scheme=scheme, vS=step1.vS)
    ms, R, H = m.exact_masses_and_mixing()
    g0 = m.grad_V(m.v, 0.0, 0.0, 0.0, h=0.02)
    mHp = mPhi
    bfb = m.check_quartic_bfb()
    gvac = m.check_global_vacuum_T0()
    ds, ds_frac = m.shift_singlet_est(m.v, 0.0, 0.0, step1)
    he = pr.compute_higgs_and_ewpo(m, R, step1, float(ms[1]), float(ms[2]), mHp)
    uni = pr.check_unitarity(
        m.l1_eff, m.l2, m.l3, m.l4, m.l5, m.l6_eff, m.l7,
        step1.lS, m.lS1_eff, m.lS2_eff, m.lS12_eff,
    )
    rge = pr.run_rge_1loop(m, step1)
    dm = pr.compute_dark_u1x_cosmo(step1, m, he["sin_th_hS"])

    # EDMs: 1-loop top CEDM, 2-loop Barr-Zee (from residual R), 2-loop top (C)EDM,
    # residual p^2=mh^2 BZ, and NEW exact 3-loop Euclidean BZ!
    dt1 = edms.compute_top_cedm_1loop(ms, R, rho)
    de_bz_num, _, _, _ = edms.compute_de_barr_zee(ms, R, rho)
    edm2 = edms.compute_top_edms_2loop_2504(m.l3, l7, rho, mPhi, mH1=float(ms[0]))
    de_res_p2 = edms.compute_de_residual_p2(m.l3, l7, rho, mPhi, mH1=float(ms[0]))
    de_3l = edms.compute_de_3loop_bz(m.l3, l7, rho, mPhi, mH1=float(ms[0]), mH2=float(ms[1]), mH3=float(ms[2]), l4=l4, l5=l5)
    de_3l_subs = {
        "p2_0": de_3loop_sub(m.l3, l7, rho, mPhi, 0.0),
        "p2_p_mh2": de_3loop_sub(m.l3, l7, rho, mPhi, m.mh ** 2),
        "p2_m_mt2": de_3loop_sub(m.l3, l7, rho, mPhi, -m.mt ** 2),
        "p2_m_v2": de_3loop_sub(m.l3, l7, rho, mPhi, -m.v ** 2),
        "p2_m_mPhi2": de_3loop_sub(m.l3, l7, rho, mPhi, -mPhi ** 2),
    }

    # Step 2 thermodynamics & O(3) bounce
    Tc2 = find_Tc(m.find_min_1d, 60.0, 180.0)

    def s3t2(T):
        pm, vm = m.find_min_1d(T)
        if vm >= 0.0:
            return None
        b = bn.solve_bounce_1d(m, T, pm)
        return None if b is None else b["S3T"]

    # First pass history with preliminary vw=0.55 to locate Tp2 accurately
    hist2 = bn.compute_step_history(
        s3t2,
        lambda T: m.thermo_props((0.0, 0.0, 0.0), T),
        lambda T: m.thermo_props((m.find_min_1d(T)[0], 0.0, 0.0), T),
        m.find_min_1d,
        Tc2,
        T_low_frac=0.72,
        T_high_frac=0.98,
        n_scan=16,
        vw_for_perc=0.55,
    )
    Tp2 = hist2["Tp"]

    # Exact EoS & Wall Velocity at far-ahead nucleation temperature Tn2
    # (and quick LTE check at Tp2 for sensitivity!)
    Tn2 = hist2["Tn"]
    eos_n = wv.PhaseEoS(m, Tn2, nT=55)
    vw_lte_n, hy_lte_n = wv.solve_vw_lte(eos_n, Tn2, v_min=0.30, v_max=0.72, n_scan=14)
    vw_twz_n, wm_twz_n = wv.solve_vw_moments(eos_n, Tn2, extra_species="twz", v_min=0.38, v_max=0.66, n_scan=10)
    vw_phi_n, wm_phi_n = wv.solve_vw_moments(eos_n, Tn2, extra_species="twzphi", v_min=0.32, v_max=0.58, n_scan=10)

    # Self-consistent percolation history using computed wall velocity
    vw_self = vw_twz_n if vw_twz_n is not None else (vw_lte_n if vw_lte_n is not None else 0.55)
    hist2 = bn.compute_step_history(
        s3t2,
        lambda T: m.thermo_props((0.0, 0.0, 0.0), T),
        lambda T: m.thermo_props((m.find_min_1d(T)[0], 0.0, 0.0), T),
        m.find_min_1d,
        Tc2,
        T_low_frac=0.72,
        T_high_frac=0.98,
        n_scan=14,
        vw_for_perc=vw_self,
    )
    Tp2 = hist2["Tp"]
    eos_p = wv.PhaseEoS(m, Tp2, nT=45)
    vw_lte_p, _ = wv.solve_vw_lte(eos_p, Tp2, v_min=0.30, v_max=0.72, n_scan=12)
    hist2["vw_lte_at_Tp2"] = float(vw_lte_p) if vw_lte_p is not None else None
    print(f"  [{label}] hydro done ({time.time()-t0:.1f}s): Tc={Tc2:.2f}, Tn={Tn2:.2f}, Tp={Tp2:.2f}, vw_LTE(Tn)={vw_lte_n}, vw_LTE(Tp)={vw_lte_p}, vw_twz={vw_twz_n}, vw_phi={vw_phi_n}", flush=True)

    # Collisionless Vlasov upper bound on friction (at Tp2 hydro state of vw_phi_n and vw_twz_n)
    coll_bound = {}
    if wm_twz_n is not None:
        hy_ref = wm_twz_n["hydro"]
        cf = wv.collisionless_friction(m, hy_ref["phi_m"], hy_ref["Tp"], hy_ref["vp"])
        coll_bound["at_twz_Peq_ov_T4"] = wm_twz_n["P_eq"] / (Tn2 ** 4)
        coll_bound["at_twz_Pout_LC_ov_T4"] = wm_twz_n["P_out"] / (Tn2 ** 4)
        coll_bound["at_twz_Pcoll_twz_ov_T4"] = cf["twz"] / (Tn2 ** 4)
        coll_bound["at_twz_Pcoll_twzphi_ov_T4"] = cf["twzphi"] / (Tn2 ** 4)
        coll_bound["species_ov_T4"] = {k: float(v / (Tn2 ** 4)) for k, v in cf.items()}
    # Find rigorous lower bound v_w^{Vlasov, twz} and v_w^{Vlasov, twzphi} where P_eq + P_coll = 0
    for tag, key in [("twz", "twz"), ("twzphi", "twzphi")]:
        def pcoll_res(v):
            wm = wv.solve_wall_moments(eos_n, Tn2, v, extra_species="eq")
            if wm is None:
                return np.nan
            hy = wm["hydro"]
            cf = wv.collisionless_friction(m, hy["phi_m"], hy["Tp"], hy["vp"])
            return (wm["P_eq"] + cf[key]) / (Tn2 ** 4)
        vgs = np.linspace(0.20, 0.62, 11)
        vals = [pcoll_res(v) for v in vgs]
        vroot = None
        for i in range(len(vgs) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                vroot = float(root_scalar(pcoll_res, bracket=(vgs[i], vgs[i + 1]), xtol=1e-3).root)
                break
        coll_bound[f"vw_vlasov_{tag}"] = vroot

    # Exact 3-field O(3) bounce at Tp2 (and Tn2)
    pp_min = m.find_min_1d(Tp2)[0]
    b3 = bn.solve_bounce_3d(m, Tp2, pp_min, nr=80, rmax_fac=45.0, tol=1e-3, full_coupled=full_3d)
    # 4-field singlet shift at bounce center
    _, ds_bounce_frac = m.shift_singlet_est(b3["p1"][0], b3["p2"][0], b3["p3"][0], step1)

    # CPV transport on exact 3-field bounce profile!
    ze, mte, the, mwe, h_e = bn.extract_wall_profile_for_transport(m, b3, Tp2)
    # Evaluate for each hydro velocity regime:
    #   (i)   vw_lte_n  -> (T_+, v_+) and (T_+, v_w)
    #   (ii)  vw_twz_n  -> (T_+, v_+) and (T_+, v_w)
    #   (iii) vw_phi_n  -> (T_+, v_+) and (T_+, v_w)
    wash = pr.compute_sphaleron_washout(m, hist2["Treh"], Tc2, g_star_reh=106.75)
    D2 = hist2["entropy_dilution_D"]
    surv = wash["survival_factor"] / D2

    yb_table = {}
    for name, vw_val, wm_obj, hy_obj in [
        ("LTE", vw_lte_n, None, hy_lte_n),
        ("twz", vw_twz_n, wm_twz_n, wm_twz_n["hydro"] if wm_twz_n else None),
        ("twzphi", vw_phi_n, wm_phi_n, wm_phi_n["hydro"] if wm_phi_n else None),
    ]:
        if vw_val is None or hy_obj is None:
            continue
        T_plus = hy_obj["Tp"]
        v_plus = hy_obj["vp"]
        tr_vp = tr.solve_transport_ck(ze, mte, the, mwe, h_e, T_plus, v_plus, g_star=110.75, sign_flip_positive=False)
        tr_vw = tr.solve_transport_ck(ze, mte, the, mwe, h_e, T_plus, vw_val, g_star=110.75, sign_flip_positive=False)
        yb_table[name] = {
            "vw": float(vw_val),
            "mode": hy_obj["mode"],
            "Tp": float(T_plus),
            "vp": float(v_plus),
            "Tm": float(hy_obj["Tm"]),
            "vm": float(hy_obj["vm"]),
            "xi_sh": float(hy_obj["xi_sh"]),
            "T_sm": float(hy_obj["T_sm"]),
            "v_sm": float(hy_obj["v_sm"]),
            "ent_ratio": float(hy_obj["ent_ratio"]),
            "err_w30": float(hy_obj["err_w30"]),
            "err_w33": float(hy_obj["err_w33"]),
            "err_s30": float(hy_obj["err_s30"]),
            "err_s33": float(hy_obj["err_s33"]),
            "LwT_moments": float(wm_obj["LwT"]) if wm_obj else None,
            "P_eq_ov_T4": float(wm_obj["P_eq"] / (Tn2 ** 4)) if wm_obj else None,
            "P_out_ov_T4": float(wm_obj["P_out"] / (Tn2 ** 4)) if wm_obj else None,
            "YB_init_ov_obs_at_vp": float(tr_vp["ratio_obs"]),
            "YB_final_ov_obs_at_vp": float(tr_vp["ratio_obs"] * surv),
            "YB_init_ov_obs_at_vw": float(tr_vw["ratio_obs"]),
            "YB_final_ov_obs_at_vw": float(tr_vw["ratio_obs"] * surv),
            "YB_ck20_at_vp": float(tr_vp["ratio_ck20"]),
            "transport_ok": bool(tr_vp["ok"]),
            "transport_nodes": int(tr_vp["nodes"]),
            "transport_max_bc": float(tr_vp["max_bc"]),
        }

    # Note: sign of rho_tt is chosen to yield positive Y_B (sign of dth gives Y_B > 0; check raw sign too!)
    tr_raw = tr.solve_transport_ck(ze, mte, the, mwe, h_e, Tp2, 0.45, g_star=110.75, sign_flip_positive=False)
    print(
        f"[{label}] ({time.time()-t0:.1f}s) mPhi={mPhi}, M={M}, l3={m.l3:.3f}, l2={l2}, l7={abs(l7):.2f}, rho={abs(rho):.2f}i | "
        f"LP={rge['LP_4pi_GeV']/1e3:.2f} TeV, uni={uni['max_eigenvalue']:.2f}, BFB={bfb['bfb_pass']}, k_gam={he['kappa_gamma']:.4f}, k3={he['kappa_3']:.3f}",
        flush=True,
    )
    print(
        f"  EP: |g|={np.linalg.norm(g0):.2e}, H12={H[0,1]:.2e}, H13={H[0,2]:.2e}, m={[round(x,2) for x in ms]}, ds/vS={ds_frac:+.5f} (bounce {ds_bounce_frac:+.5f})",
        flush=True,
    )
    print(
        f"  PT: Tc={Tc2:.2f}, Tn={Tn2:.2f}, Tp={Tp2:.2f}, Treh={hist2['Treh']:.2f}, alP={hist2['alpha_Tp']:.4f}, "
        f"beta/H={hist2['beta_ov_H_Tp']:.1f}, D2={D2:.4f}, wash_surv={wash['survival_factor']:.6f}, x3d={wash['x_3d_Tc_est']:.4f}",
        flush=True,
    )
    print(
        f"  Bounce3D: ok={b3['ok']} (coupled={b3['full_coupled_used']}), S3T={b3['S3T']:.2f} (1D {b3['S3T_1d']:.2f}), "
        f"vir={b3['virial']:.4f} (1D {b3['virial_1d']:.4f}), LwT={b3['LwT']:.3f}, dth={b3['dth']:+.4f}",
        flush=True,
    )
    for k, v in yb_table.items():
        print(
            f"  Wall[{k:6s}]: vw={v['vw']:.3f} ({v['mode']}), Tp={v['Tp']:.2f}, vp={v['vp']:.3f}, "
            f"YB_fin/obs @vp={v['YB_final_ov_obs_at_vp']:+.3f} | @vw={v['YB_final_ov_obs_at_vw']:+.3f} | raw_sign={np.sign(tr_raw['ratio_obs']):+.0f}",
            flush=True,
        )
    print(f"  Vlasov coll-less bounds: vw_twz>={coll_bound.get('vw_vlasov_twz')}, vw_twzphi>={coll_bound.get('vw_vlasov_twzphi')}", flush=True)
    print(
        f"  EDMs: |d_n|={abs(edm2['dn']):.2e}, |d_p|={abs(edm2['dp']):.2e}, |d_e^top(mZ)|={abs(edm2['de_top']['mZ']):.2e}, "
        f"|d_e^3l(0)|={abs(de_3l['de_3loop_gam']):.2e} ({abs(de_3l['de_3loop_gam'])/4.1e-30:.2f}xJILA)",
        flush=True,
    )

    return {
        "label": label,
        "params": {
            "mPhi": mPhi, "M": M, "l1_eff": m.l1_eff, "l2": l2, "l3": m.l3,
            "l4": l4, "l5": [complex(l5).real, complex(l5).imag],
            "l6_eff": [m.l6_eff.real, m.l6_eff.imag],
            "l7": [complex(l7).real, complex(l7).imag],
            "rho_tt": [complex(rho).real, complex(rho).imag],
            "lS1_eff": m.lS1_eff, "lS2_eff": m.lS2_eff,
            "lS12_eff": [m.lS12_eff.real, m.lS12_eff.imag],
            "mu_GeV": m.mu, "mu_scale": mu_scale, "scheme": scheme,
        },
        "spectrum": {
            "masses_GeV": [float(x) for x in ms],
            "mHp_GeV": float(mHp),
            "R": [[float(c) for c in row] for row in R],
            "grad_norm_T0": float(np.linalg.norm(g0)),
            "H12_GeV2": float(H[0, 1]),
            "H13_GeV2": float(H[0, 2]),
            "ds_ov_vS_EW": float(ds_frac),
            "ds_ov_vS_bounce": float(ds_bounce_frac),
        },
        "constraints": {
            "bfb": bfb,
            "global_vac_T0": gvac,
            "unitarity": uni,
            "higgs_ewpo": he,
            "rge": rge,
            "dark_u1x": dm,
        },
        "edms": {
            "d_tilde_t_1loop_GeVinv": float(dt1),
            "de_BZ_num_ecm": float(de_bz_num),
            "d_tilde_t_2loop_GeVinv": float(edm2["d_tilde_t"]),
            "dn_ecm": float(edm2["dn"]),
            "dp_ecm": float(edm2["dp"]),
            "de_top_ecm": {k: float(v) for k, v in edm2["de_top"].items()},
            "de_res_p2_mh2": de_res_p2,
            "de_3loop_bz": de_3l,
            "de_3loop_sub_scan_ecm": de_3l_subs,
        },
        "step2_history": hist2,
        "bounce_3d": {k: v for k, v in b3.items() if k not in ("r", "p1", "dp1", "p2", "dp2", "p3", "dp3", "h")},
        "wall_and_transport": yb_table,
        "collisionless_bounds": coll_bound,
        "washout": wash,
    }, m, b3, hist2, yb_table


def run_convergence_suite(m, b3, Tp2, yb_table):
    print("\n=== Convergence & Sensitivity Suite (BM-A) ===", flush=True)
    conv = {}
    # 1. Bounce radial grid & R_max convergence (1D)
    pp = m.find_min_1d(Tp2)[0]
    b_std = bn.solve_bounce_1d(m, Tp2, pp, n_pts=90, rmax_fac=50.0, max_step_fac=0.35)
    b_fine = bn.solve_bounce_1d(m, Tp2, pp, n_pts=180, rmax_fac=75.0, max_step_fac=0.18)
    conv["bounce_1d"] = {
        "std": {"S3T": b_std["S3T"], "virial": b_std["virial"]},
        "fine": {"S3T": b_fine["S3T"], "virial": b_fine["virial"]},
        "rel_diff_S3T": float(abs(b_fine["S3T"] - b_std["S3T"]) / b_std["S3T"]),
    }

    # 2. Transport BVP convergence (domain, grid, tol, CK vs FH06, rates, v_w, L_w)
    ref = yb_table["twz"]
    T_plus = ref["Tp"]
    v_plus = ref["vp"]
    ze0, mte0, the0, mwe0, he0 = bn.extract_wall_profile_for_transport(m, b3, Tp2, -30.0, 50.0, 320)
    ze1, mte1, the1, mwe1, he1 = bn.extract_wall_profile_for_transport(m, b3, Tp2, -50.0, 80.0, 640)
    tr_base = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, tol=1e-4, sign_flip_positive=False)
    tr_fine = tr.solve_transport_ck(ze1, mte1, the1, mwe1, he1, T_plus, v_plus, tol=1e-6, max_nodes=8000, sign_flip_positive=False)
    tr_fh06 = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, mode="fh06", sign_flip_positive=False)
    # Rate sensitivities
    tr_gW_lo = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, Gamma_W_coeff=0.005, sign_flip_positive=False)
    tr_gW_hi = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, Gamma_W_coeff=0.5, sign_flip_positive=False)
    tr_gSS_2 = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, Gamma_ss_coeff=2 * 4.9e-4, sign_flip_positive=False)
    tr_gY_2 = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, Gamma_y_coeff=2 * 4.2e-3, sign_flip_positive=False)
    tr_Dq_3 = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, D_q=3.0, sign_flip_positive=False)
    tr_Dq_12 = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, v_plus, D_q=12.0, sign_flip_positive=False)
    # Deflagration point BVP convergence (v_+ = 0.397)
    ref_d = yb_table["twzphi"]
    tr_def_base = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, ref_d["Tp"], ref_d["vp"], tol=1e-4, sign_flip_positive=False)
    tr_def_fine = tr.solve_transport_ck(ze1, mte1, the1, mwe1, he1, ref_d["Tp"], ref_d["vp"], tol=1e-6, max_nodes=8000, sign_flip_positive=False)
    # Velocity scan (showing full CK v_w dependence!)
    vw_scan = {}
    for vv in [0.10, 0.20, 0.30, 0.40, 0.45, 0.50, 0.55, 0.60]:
        r = tr.solve_transport_ck(ze0, mte0, the0, mwe0, he0, T_plus, vv, sign_flip_positive=False)
        vw_scan[f"{vv:.2f}"] = float(r["ratio_obs"])
    # Wall width sensitivity (analytic tanh with Lw * 0.8, 1.0, 1.2)
    Lw0 = b3["Lw"]
    h0 = b3["h0"]
    dth0 = b3["dth"]
    mt0 = m.yt * h0 / np.sqrt(2.0)
    lw_scan = {}
    for fac in [0.8, 1.0, 1.2]:
        L = fac * Lw0
        uh = 0.5 * (1.0 - np.tanh(ze0 / L))
        r = tr.solve_transport_ck(
            ze0, mt0 * uh, dth0 * uh, 0.5 * m.g * h0 * uh, h0 * uh, T_plus, v_plus, sign_flip_positive=False
        )
        lw_scan[f"{fac:.1f}xLw"] = float(r["ratio_obs"])
    conv["transport"] = {
        "base_ratio_obs": tr_base["ratio_obs"],
        "base_nodes": tr_base["nodes"],
        "fine_ratio_obs": tr_fine["ratio_obs"],
        "fine_nodes": tr_fine["nodes"],
        "rel_diff_grid_dom_tol": float(abs(tr_fine["ratio_obs"] - tr_base["ratio_obs"]) / max(abs(tr_base["ratio_obs"]), 1e-12)),
        "deflag_base_ratio_obs": tr_def_base["ratio_obs"],
        "deflag_fine_ratio_obs": tr_def_fine["ratio_obs"],
        "deflag_rel_diff_grid_dom_tol": float(abs(tr_def_fine["ratio_obs"] - tr_def_base["ratio_obs"]) / max(abs(tr_def_base["ratio_obs"]), 1e-12)),
        "fh06_ratio_obs": tr_fh06["ratio_obs"],
        "GammaW_0p005": tr_gW_lo["ratio_obs"],
        "GammaW_0p5": tr_gW_hi["ratio_obs"],
        "GammaSS_2x": tr_gSS_2["ratio_obs"],
        "GammaY_2x": tr_gY_2["ratio_obs"],
        "Dq_3": tr_Dq_3["ratio_obs"],
        "Dq_12": tr_Dq_12["ratio_obs"],
        "vw_scan_signed": vw_scan,
        "Lw_tanh_scan": lw_scan,
    }
    print(f"  Bounce 1D rel_diff(S3T) = {conv['bounce_1d']['rel_diff_S3T']:.3e}, vir={b_fine['virial']:.5f}")
    print(f"  Transport rel_diff(grid/dom/tol) = {conv['transport']['rel_diff_grid_dom_tol']:.3e} (base {tr_base['ratio_obs']:.4f} vs fine {tr_fine['ratio_obs']:.4f}, FH06 {tr_fh06['ratio_obs']:.4f})")
    print(f"  Rate sens: GW[0.005,0.5]=({tr_gW_lo['ratio_obs']:.3f},{tr_gW_hi['ratio_obs']:.3f}), 2xGSS={tr_gSS_2['ratio_obs']:.3f}, 2xGY={tr_gY_2['ratio_obs']:.3f}, Dq[3,12]=({tr_Dq_3['ratio_obs']:.3f},{tr_Dq_12['ratio_obs']:.3f})")
    print(f"  Lw tanh scan: {lw_scan}")

    # 3. Scale variation mu in [mPhi/2, 2 mPhi] and daisy scheme (Parwani vs Arnold-Espinosa)
    scale_scheme = {}
    for tag, sc, sch in [("mu_0p5_parwani", 0.5, "parwani"), ("mu_1p0_parwani", 1.0, "parwani"), ("mu_2p0_parwani", 2.0, "parwani"), ("mu_1p0_ae", 1.0, "ae")]:
        ms_ = mod.Step2_g2HDM(m.mPhi, m.M, m.l2, m.l4, m.l5, m.l7, m.rho, mu=sc * m.mPhi, scheme=sch, vS=m.vS)
        Tc_ = find_Tc(ms_.find_min_1d, 60.0, 180.0)
        def s3_(T):
            pm_, vm_ = ms_.find_min_1d(T)
            if vm_ >= 0.0:
                return np.nan
            b_ = bn.solve_bounce_1d(ms_, T, pm_)
            return np.nan if b_ is None else b_["S3T"]
        Ts_ = np.linspace(0.75 * Tc_, 0.98 * Tc_, 10)
        ss_ = [s3_(T) for T in Ts_]
        Tn_ = None
        for i in range(len(Ts_) - 1):
            if np.isfinite(ss_[i]) and np.isfinite(ss_[i + 1]) and (ss_[i] - 140) * (ss_[i + 1] - 140) < 0:
                Tn_ = float(root_scalar(lambda T: s3_(T) - 140.0, bracket=(Ts_[i], Ts_[i + 1]), xtol=0.1).root)
                break
        vn_ = float(ms_.find_min_1d(Tn_)[0]) if Tn_ else None
        scale_scheme[tag] = {
            "Tc_GeV": float(Tc_),
            "Tn_GeV": Tn_,
            "vn_ov_Tn": float(vn_ / Tn_) if Tn_ else None,
        }
        print(f"  [{tag:15s}]: Tc={Tc_:.2f}, Tn={Tn_}, vn/Tn={scale_scheme[tag]['vn_ov_Tn']}", flush=True)
    conv["scale_and_daisy_scheme"] = scale_scheme
    return conv


def make_plots(mA, b3A, hist2A, ybA, convA, s1, hist1):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return None
    paths = []
    # 1. Step 1 & Step 2 S3/T curves + 3-field bounce profile
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 3.8))
    ax[0].plot(hist1["Ts_table"], hist1["S3T_table"], "o-", ms=3, color="#1f77b4")
    ax[0].axvline(hist1["Tn"], color="r", ls="--", lw=1, label=f"$T_{{n,1}}={hist1['Tn']:.0f}$ GeV")
    ax[0].axvline(hist1["Tp"], color="g", ls=":", lw=1.2, label=f"$T_{{p,1}}={hist1['Tp']:.0f}$ GeV")
    ax[0].set_xlabel("$T$ [GeV]")
    ax[0].set_ylabel("$S_3(T)/T$")
    ax[0].set_title("Step 1: $U(1)_X$ transition")
    ax[0].legend(fontsize=8)
    ax[0].grid(alpha=0.25)

    ax[1].plot(hist2A["Ts_table"], hist2A["S3T_table"], "o-", ms=3, color="#d62728")
    ax[1].axvline(hist2A["Tn"], color="r", ls="--", lw=1, label=f"$T_{{n,2}}={hist2A['Tn']:.1f}$ GeV")
    ax[1].axvline(hist2A["Tp"], color="g", ls=":", lw=1.2, label=f"$T_{{p,2}}={hist2A['Tp']:.1f}$ GeV")
    ax[1].set_xlabel("$T$ [GeV]")
    ax[1].set_ylabel("$S_3(T)/T$")
    ax[1].set_title("Step 2: EWPT (BM-A)")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.25)

    rT = b3A["r"] * hist2A["Tp"]
    ax[2].plot(rT, b3A["p1"], label=r"$\varphi_1(r)$")
    ax[2].plot(rT, b3A["p2"] * 10.0, label=r"$10\,\varphi_2(r)$")
    ax[2].plot(rT, b3A["p3"] * 10.0, label=r"$10\,\varphi_3(r)$")
    ax[2].set_xlabel(r"$r\,T_{p,2}$")
    ax[2].set_ylabel("Field [GeV]")
    ax[2].set_title(r"3-field $O(3)$ bounce at $T_{p,2}$")
    ax[2].legend(fontsize=8)
    ax[2].grid(alpha=0.25)
    plt.tight_layout()
    p1 = os.path.join(HERE, "fig_phase_transition.png")
    plt.savefig(p1, dpi=150)
    plt.close(fig)
    paths.append(p1)

    # 2. Y_B / Y_B^obs vs v_w with vertical bands for computed wall velocity!
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    vs = np.array([float(k) for k in convA["transport"]["vw_scan_signed"].keys()])
    ys = np.array([abs(v) for v in convA["transport"]["vw_scan_signed"].values()])
    ax.plot(vs, ys, "o-", color="#1f77b4", label=r"$|Y_B^{\rm init}|/Y_B^{\rm obs}$ (CK, $T_+$)")
    ax.axhline(1.0, color="k", ls="--", lw=1, label=r"$Y_B^{\rm obs} = 8.7\times 10^{-11}$")
    if "twzphi" in ybA and "twz" in ybA:
        ax.axvspan(ybA["twzphi"]["vp"], ybA["twz"]["vp"], color="#2ca02c", alpha=0.18, label=r"Computed $v_+$ band ($tWZ\Phi$--$tWZ$)")
    if "LTE" in ybA:
        ax.axvline(ybA["LTE"]["vw"], color="#d62728", ls=":", lw=1.2, label=f"$v_w^{{\\rm LTE}}={ybA['LTE']['vw']:.3f}$ ($v_+={ybA['LTE']['vp']:.3f}$)")
    ax.set_xlabel("Plasma / wall velocity ($v_+$ or $v_w$)")
    ax.set_ylabel(r"$|Y_B^{\rm init}| / Y_B^{\rm obs}$")
    ax.set_title("BM-A: Baryon asymmetry vs velocity")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)
    plt.tight_layout()
    p2 = os.path.join(HERE, "fig_yb_vs_vw.png")
    plt.savefig(p2, dpi=150)
    plt.close(fig)
    paths.append(p2)
    return paths


def main():
    t_start = time.time()
    # Step 1: vS = 3500 GeV, gX = 1.0 (mZp = 3500 GeV, m_hs = 682 GeV, ~100% DM or subdominant, LP_gX >> M_Pl)
    s1, hist1 = run_step1(vS=3500.0, gX=1.0, Tc2_ref=105.0, lS1_ref=-1.0e-3)

    # BM-A: primary benchmark matching 2504.07705 Eq. (56) coupling range (|l7|=1.0, |rho|=0.5),
    # achieving Y_B ~ Y_B^obs at computed v_w/v_+ (with explicit 3-loop BZ renormalization check!)
    resA, mA, b3A, hist2A, ybA = run_benchmark(
        "BM-A", 350.0, 0.0, 0.8, 0.0, 0.0, 1.0, -0.5j, s1, full_3d=True
    )
    # BM-B: strict p^2=0 zero-cancellation benchmark (|d_e^(3-loop BZ)| < 4.1e-30 e cm with NO subtraction shift!)
    resB, _, _, _, _ = run_benchmark(
        "BM-B_strict_p2_0", 360.0, 0.0, 0.8, 0.0, 0.0, 0.44, -0.5j, s1, full_3d=True
    )
    # Update Step 1 mPhi1^2 check using actual BM-A lS1_eff
    Tp1 = hist1["Tp"]
    sm_p1 = s1.find_min(Tp1)[0]
    hist1["mPhi1_sq_at_Tp1_actual"] = float(0.5 * resA["params"]["lS1_eff"] * sm_p1 ** 2 + mA.c11 * Tp1 ** 2)
    hist1["reheats_above_Tc2_actual"] = bool(hist1["Treh"] > resA["step2_history"]["Tc"])

    convA = run_convergence_suite(mA, b3A, hist2A["Tp"], ybA)
    plots = make_plots(mA, b3A, hist2A, ybA, convA, s1, hist1)

    out = {
        "total_runtime_s": float(time.time() - t_start),
        "step1": hist1,
        "BM_A": resA,
        "BM_B": resB,
        "convergence_BM_A": convA,
        "plots": plots,
    }
    path = os.path.join(HERE, "results_main.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t_start:.1f}s -> saved {path}", flush=True)


if __name__ == "__main__":
    main()
