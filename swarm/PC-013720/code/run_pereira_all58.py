"""Complete 58-model Pereira et al. (2025, arXiv:2504.16911 Fig. 3) MST + EOB runner
and cutoff-vs-relativity decomposition script for PC-013720.

1. Computes all remaining 37 Pereira et al. Fig. 3 hybrid-star models (completing
   all 58/58 models: 24 at 1.4 Msun, 17 at 1.8 Msun, 17 at 2.0 Msun) at full
   production accuracy (Lindblom-Detweiler rtol=1e-9, MST n_max=16, dps=45,
   4-point Cauchy-Pade pole/residue extraction, QNM damping time, overlaps, and
   full relativistic nonspinning EOB with dynamical f-modes, fd=1, f_start=200 Hz,
   rtol=1e-10, atol=1e-12), updating:
     - data/production_modes_v2.json
     - data/production_eob.json
     - data/revision_checks.json (all 58/58 pereira_published_comparison entries)
2. Computes the like-for-like cutoff-vs-relativity decomposition for 1.4+1.4 Msun
   (n_q/n_h = 1.30..1.90), separating:
     - Relativistic MST tidal coupling (0PN & 1.5PN full-resonance vs Fig. 3),
     - Finite-band cutoff at f_ISCO = 1570 Hz in a pure Newtonian dynamical-tide ODE,
     - Relativistic EOB orbital dynamics without f-mode (pp + i) vs with adiabatic
       and dynamical f-modes (f_ad + i, fd=1 + i), evaluated at f_ISCO = 1570 Hz,
       physical star-star contact (r = R_1 + R_2 and r = 2 R_1), and post-resonance,
     - Dynamical i-mode resonance vs adiabatic static Lambda_i contribution (i_dyn - i_ad).
"""
import os, sys, json, time
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
sys.path.insert(0, os.path.dirname(__file__))

from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import mpmath as mp
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares

from eos import PereiraHybridEOS, MSUN_KM, MSUN_S, KM_TO_S
from tov_pert import solve_tov, integrate_interior, compute_overlap_integrals
from run_production_modes import (
    SLY4_PATH, eval_mst, eval_F_and_rat, lam_at_mu0, fast_find_star,
)
from eob_inspiral import EOBDynamicalTideSystem, ModeSpec, phase_shift_between, analytic_estimates
from run_production_eob import run_imode_pair, final_mode_energy_erg

BASE = os.path.join(os.path.dirname(__file__), "..")
MODES_PATH = os.path.join(BASE, "data", "production_modes_v2.json")
EOB_PATH = os.path.join(BASE, "data", "production_eob.json")
REV_PATH = os.path.join(BASE, "data", "revision_checks.json")
PUB58_PATH = os.path.join(BASE, "data", "pereira_all58_pub.json")


def fast_find_star_warm(eos, target_Msun: float, pc_guess: float | None = None,
                        rtol=1e-11, atol=1e-13, p_surf_frac=1e-14):
    """Find hybrid-branch star of mass target_Msun; uses warm bracket around pc_guess if given."""
    if pc_guess is not None and pc_guess > eos.p_t * 1.001:
        for fac in (1.06, 1.18, 1.40):
            p_lo = max(eos.p_t * 1.001, pc_guess / fac)
            p_hi = pc_guess * fac
            try:
                m_lo = solve_tov(eos, p_lo, rtol=1e-9, atol=1e-11, p_surf_frac=p_surf_frac).M / MSUN_KM
                m_hi = solve_tov(eos, p_hi, rtol=1e-9, atol=1e-11, p_surf_frac=p_surf_frac).M / MSUN_KM
            except Exception:
                continue
            if (m_lo - target_Msun) * (m_hi - target_Msun) <= 0.0:
                lnpc = brentq(
                    lambda x: solve_tov(eos, float(np.exp(x)), rtol=rtol, atol=atol, p_surf_frac=p_surf_frac).M / MSUN_KM - target_Msun,
                    np.log(p_lo), np.log(p_hi), xtol=1e-10, rtol=1e-10,
                )
                st = solve_tov(eos, float(np.exp(lnpc)), rtol=rtol, atol=atol, p_surf_frac=p_surf_frac)
                return st, None
    return fast_find_star(eos, target_Msun, rtol=rtol, atol=atol, p_surf_frac=p_surf_frac)


def extract_pole_cauchy_warm(star, f_guess_hz: float, mode_type: str = "i",
                             mu0_R: float = 0.3, dw_init_frac: float | None = None,
                             bracket_fracs=(0.004, 0.012, 0.04, 0.12),
                             rtol=1e-9, n_max=16, dps=45,
                             do_qnm=True, do_ov=True) -> dict:
    """Identical physics and production tolerances (rtol=1e-9, n_max=16, dps=45) to
    extract_pole_cauchy, accelerated by tight warm-started bracket & dw_init."""
    mu0 = mu0_R / star.R
    lam_st = star.Lambda_static * star.M**5
    w0 = 2.0 * np.pi * f_guess_hz * KM_TO_S

    # Fast coarse locator for A1(w)=0; full-accuracy Cauchy-Pade refines w_a & residue below.
    def g(w):
        res = eval_mst(star, w, rtol=1e-8, n_max=12, dps=35)
        a1, a2 = float(mp.re(res["A1"])), float(mp.re(res["A2"]))
        return a1 / np.hypot(a1, a2)

    bracket = None
    for fr in bracket_fracs:
        wa, wb = w0 * (1.0 - fr), w0 * (1.0 + fr)
        if g(wa) * g(wb) < 0.0:
            bracket = (wa, wb)
            break
    if bracket is None:
        fs = np.linspace(max(200.0, f_guess_hz * 0.7), min(f_guess_hz * 1.3, 2900.0), 17)
        ws = 2.0 * np.pi * fs * KM_TO_S
        gs = [g(float(w)) for w in ws]
        cands = []
        for i in range(len(ws) - 1):
            if gs[i] * gs[i + 1] < 0.0:
                cands.append((abs(0.5 * (fs[i] + fs[i + 1]) - f_guess_hz), float(ws[i]), float(ws[i + 1])))
        if not cands:
            raise RuntimeError(f"No pole bracket near {f_guess_hz:.1f} Hz")
        cands.sort()
        bracket = (cands[0][1], cands[0][2])

    if mode_type == "i":
        dw_g = dw_init_frac if dw_init_frac is not None else 3e-5
        xtol_root = max(1e-8, min(1e-5, 0.25 * dw_g)) * w0
    else:
        xtol_root = 1e-6 * w0
    w_a = brentq(g, bracket[0], bracket[1], xtol=xtol_root, rtol=1e-7)

    if mode_type == "i":
        dw_try = (dw_init_frac if dw_init_frac is not None else 3e-5) * w_a
        Fm_cached = Fp_cached = None
        for _ in range(10):
            Fm, _, _, _, _ = eval_F_and_rat(star, w_a - dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
            Fp, _, _, _, _ = eval_F_and_rat(star, w_a + dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
            diff = Fm - Fp
            if diff <= 0:
                dw_try *= 0.25
                continue
            if diff > 15.0 * lam_st:
                dw_try *= 4.0
            elif diff < 0.06 * lam_st:
                dw_try *= 0.25
            else:
                Fm_cached, Fp_cached = Fm, Fp
                break
        # Reuse Fm_cached and Fp_cached at +-1*dw_try, only evaluate +-2*dw_try!
        Fm2, _, _, _, _ = eval_F_and_rat(star, w_a - 2.0 * dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        Fp2, _, _, _, _ = eval_F_and_rat(star, w_a + 2.0 * dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        if Fm_cached is None:
            Fm_cached, _, _, _, _ = eval_F_and_rat(star, w_a - dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
            Fp_cached, _, _, _, _ = eval_F_and_rat(star, w_a + dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        xs = np.array([-2.0, -1.0, 1.0, 2.0]) * dw_try
        Fs = np.array([Fm2, Fm_cached, Fp_cached, Fp2])
        R_init = 0.5 * (Fs[1] - Fs[2]) * dw_try
        F0_init = 0.5 * (Fs[1] + Fs[2])

        def resid(theta):
            lam_g, x0, F0, F1 = theta
            wp = w_a + x0
            ww = w_a + xs
            pred = lam_g * wp**2 / (wp**2 - ww**2) + F0 + F1 * xs
            return (pred - Fs) / max(np.max(np.abs(Fs)), lam_st)

        sol_fit = least_squares(resid, [2.0 * R_init / w_a, 0.0, F0_init, 0.0], xtol=1e-13, ftol=1e-13)
        lam_km5, x0_fit, F0_fit, F1_fit = sol_fit.x
        w_a = float(w_a + x0_fit)
        fit_rel_err = float(np.max(np.abs(sol_fit.fun)))
        F_chk, _, _, _, _ = eval_F_and_rat(star, w_a + 3.0 * dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        F_pred_chk = lam_km5 * w_a**2 / (w_a**2 - (w_a + 3.0 * dw_try)**2) + F0_fit + F1_fit * (3.0 * dw_try + x0_fit)
        chk_rel_err = float(abs(F_chk - F_pred_chk) / max(abs(F_chk), lam_st))
        _, _, pv_a, _, res0 = eval_F_and_rat(star, w_a, mu0, rtol=rtol, n_max=n_max, dps=dps)
        A2_over_dA1 = float(-lam_km5 * w_a / (2.0 * pv_a))
        dw_used_frac = float(dw_try / w_a)
    else:
        dw_try = 2e-4 * w_a
        _, _, pv_a, _, res0 = eval_F_and_rat(star, w_a, mu0, rtol=rtol, n_max=n_max, dps=dps)
        _, _, _, _, resp = eval_F_and_rat(star, w_a + dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        _, _, _, _, resm = eval_F_and_rat(star, w_a - dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)

        def align(rx):
            s1 = 1.0 if float(mp.re(rx["basis"]["u"] * res0["basis"]["u"] + rx["basis"]["u_rs"] * res0["basis"]["u_rs"])) >= 0 else -1.0
            return float(mp.re(rx["A1"])) * s1

        dA1 = (align(resp) - align(resm)) / (2.0 * dw_try)
        a1_0 = float(mp.re(res0["A1"]))
        if abs(a1_0 / dA1) < 1e-3 * w_a:
            w_a = float(w_a - a1_0 / dA1)
            _, _, pv_a, _, res0 = eval_F_and_rat(star, w_a, mu0, rtol=rtol, n_max=n_max, dps=dps)
        A2_over_dA1 = float(mp.re(res0["A2"])) / dA1
        lam_km5 = float(-2.0 * pv_a * A2_over_dA1 / w_a)
        fit_rel_err = 0.0
        chk_rel_err = 0.0
        dw_used_frac = float(dw_try / w_a)

    f_a = w_a / (2.0 * np.pi * KM_TO_S)
    Lam = lam_km5 / star.M**5
    Ihat = w_a * np.sqrt(15.0 * max(lam_km5, 0.0) / (4.0 * np.pi * star.M * star.R**2))
    T_quad_s = (5.0 / (lam_km5 * w_a**6)) * KM_TO_S if lam_km5 > 0 else float("inf")

    rec = {
        "f_hz": float(f_a), "omega": float(w_a), "mu0_R": float(mu0_R),
        "A2_over_dA1": float(A2_over_dA1), "lambda_km5": float(lam_km5),
        "Lambda": float(Lam), "Ihat": float(Ihat), "T_quad_s": float(T_quad_s),
        "dw_used_frac": dw_used_frac, "fit_rel_err": fit_rel_err, "chk_rel_err": chk_rel_err,
    }

    if do_qnm:
        I1_0 = complex(res0["basis"]["I1"]); I2_0 = complex(res0["basis"]["I2"])
        O1_0 = complex(res0["basis"]["O1"]); O2_0 = complex(res0["basis"]["O2"])
        z_bw = w_a - (I2_0 / I1_0) * A2_over_dA1
        if z_bw.imag < 0:
            z_bw = complex(z_bw.real, abs(z_bw.imag))
        W_bw = (O2_0 * I1_0 - O1_0 * I2_0) / (I1_0 * I1_0) * A2_over_dA1
        zc = z_bw; W_a = W_bw; q_method = "analytic_BW_MST"
        pref = (15.0**2 / (4.0 * np.pi)) * (2.0 / 12.0)
        Q_sc = float(np.sqrt(pref * abs(W_a) / (star.M * star.R**2 * zc.real**4)))
        rec["qnm"] = {
            "method": q_method,
            "f_R_hz": float(zc.real / (2.0 * np.pi * KM_TO_S)),
            "gamma_hz": float(zc.imag / (2.0 * np.pi * KM_TO_S)),
            "T_qnm_s": float(KM_TO_S / zc.imag) if zc.imag > 0 else None,
            "W_over_2g": float(abs(W_a) / max(2.0 * abs(zc.imag), 1e-300)),
            "Q_scatt": Q_sc,
            "f_R_BW_hz": float(z_bw.real / (2.0 * np.pi * KM_TO_S)),
            "T_BW_s": float(KM_TO_S / z_bw.imag) if z_bw.imag > 0 else None,
        }

    if do_ov:
        _, _, _, prof = integrate_interior(star, w_a, rtol=rtol, atol=rtol * 1e-2, return_profiles=True)
        rec["overlaps"] = {k: float(v) for k, v in compute_overlap_integrals(star, prof).items()}

    return rec


def _worker_pereira_full(args):
    M_msun, nq, fg_i, fg_f, dw_fr, pc_g, f14_comp, L14_comp, do_2star = args
    t0 = time.time()
    eos = PereiraHybridEOS(SLY4_PATH, nq_over_nh=nq, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st, M_max = fast_find_star_warm(eos, M_msun, pc_guess=pc_g)
    if st is None:
        return None
    t1 = time.time()
    im = extract_pole_cauchy_warm(st, fg_i, mode_type="i", mu0_R=0.3, dw_init_frac=dw_fr, do_qnm=True, do_ov=True)
    t2 = time.time()
    fm = extract_pole_cauchy_warm(st, fg_f, mode_type="f", mu0_R=0.3, do_qnm=False, do_ov=True)
    t3 = time.time()
    mu_use = 0.3
    Li = lam_at_mu0(st, im, mu_use)
    Lf = lam_at_mu0(st, fm, mu_use)
    ae_p = analytic_estimates(M_msun, 1.4, im["f_hz"], Li, st.R)
    ae_eq = analytic_estimates(M_msun, M_msun, im["f_hz"], Li, st.R)
    f_isco_p = 1.0 / (6.0**1.5 * np.pi * (M_msun + 1.4) * MSUN_S)
    f_isco_eq = 1.0 / (6.0**1.5 * np.pi * (2.0 * M_msun) * MSUN_S)
    q_p = 1.4 / M_msun
    Qp_i = im["overlaps"]["Q_Pereira"]
    dphi_P_eq1 = -4.0 * np.pi * 4.8e-3 * (im["f_hz"] / 1000.0)**(-2) * (Qp_i / 1e-2)**2 * (M_msun / 1.4)**(-4) * (st.R / 10.0)**2 * (2.0 * q_p / (1.0 + q_p))

    ev1 = run_imode_pair(M_msun, 1.4, fm["f_hz"], Lf, f14_comp, L14_comp,
                         im["f_hz"], Li, 200.0, f_isco_p, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=False)
    ev2 = None
    if do_2star and abs(M_msun - 1.4) < 1e-6:
        ev2 = run_imode_pair(1.4, 1.4, fm["f_hz"], Lf, fm["f_hz"], Lf,
                             im["f_hz"], Li, 200.0, f_isco_p, rtol=1e-10, atol=1e-12, use_fdyn=True, both_stars_i=True)
    t4 = time.time()

    mode_rec = {
        "M_msun": M_msun, "nq_over_nh": nq, "delta_eps_over_eps_h": float(eos.delta_eps / eos.eps_minus),
        "M_max_msun": M_max, "R_km": float(st.R), "R_pt_km": float(st.R_pt), "Rq_over_R": float(st.R_pt / st.R),
        "k2_static": float(st.k2_static), "Lambda_static": float(st.Lambda_static),
        "f_isco_M14_hz": float(f_isco_p), "f_isco_eq_hz": float(f_isco_eq),
        "i_mode": im, "f_mode": fm, "mu0_fit": None,
        "Lambda_i_use": Li, "Lambda_f_use": Lf, "sum_Lam_over_stat": float((Li + Lf) / st.Lambda_static),
        "dphi_15pn_M14": float(ae_p["dphi_15pn"]), "dphi_newt_M14": float(ae_p["dphi_newt"]),
        "E_15pn_M14_erg": float(ae_p["E_15pn_erg"]),
        "dphi_15pn_eq_1star": float(ae_eq["dphi_15pn"]),
        "dphi_P_eq1_on_QP": float(dphi_P_eq1),
        "crossed_M14_schw": bool(im["f_hz"] < f_isco_p),
        "elapsed_s": float(t4 - t0),
        "timings_s": {"tov": t1 - t0, "i_mode": t2 - t1, "f_mode": t3 - t2, "eob": t4 - t3},
    }
    return {
        "mode_rec": mode_rec,
        "eob_1star": ev1,
        "eob_2star": ev2,
    }


def _build_splines(md):
    """Build smooth cubic splines of f_i, f_f, log(dw_fr), log(p_c) from existing Pereira models."""
    spl = {}
    for M in [1.4, 1.8, 2.0]:
        rows = sorted([r for r in md["pereira"] if abs(r["M_msun"] - M) < 1e-6], key=lambda r: r["nq_over_nh"])
        nqs = np.array([r["nq_over_nh"] for r in rows])
        fis = np.array([r["i_mode"]["f_hz"] for r in rows])
        ffs = np.array([r["f_mode"]["f_hz"] for r in rows])
        dws = np.array([r["i_mode"]["dw_used_frac"] for r in rows])
        # Solve p_c only at 4 anchor points per mass (~4s total) for fast TOV warm-starts
        idx_anc = sorted(set(np.linspace(0, len(nqs) - 1, min(4, len(nqs)), dtype=int).tolist()))
        nqs_anc = nqs[idx_anc]
        pcs_anc = []
        for nq in nqs_anc:
            eos = PereiraHybridEOS(SLY4_PATH, nq_over_nh=float(nq), cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
            st, _ = fast_find_star(eos, M, rtol=1e-8, atol=1e-10)
            pcs_anc.append(st.p_c)
        spl[M] = {
            "fi": CubicSpline(nqs, fis),
            "ff": CubicSpline(nqs, ffs),
            "lndw": CubicSpline(nqs, np.log(dws)),
            "lnpc": CubicSpline(nqs_anc, np.log(pcs_anc)),
        }
    return spl


def sync_all58_comparison(md, ed, rv, pub58):
    """Rebuild rv['pereira_published_comparison'] for all 58/58 models."""
    eob_14 = {round(x["nq"], 3): x for x in ed["pereira_eob_fd1_f200"]}
    eob_asym = {(round(x["m1"], 1), round(x["nq"], 3)): x for x in ed["asymmetric_fd1_check"]}
    cmp_rows = []
    for r in sorted(md["pereira"], key=lambda x: (x["M_msun"], x["nq_over_nh"])):
        M = round(r["M_msun"], 1); nq = round(r["nq_over_nh"], 3)
        key = f"{M:.1f}_{nq:.3f}"
        if key not in pub58:
            continue
        pub = pub58[key]
        e1 = None; e2 = None
        if M == 1.4 and nq in eob_14:
            e1 = eob_14[nq]["fd1_1star"]["dphi_eob_end"]
            if eob_14[nq].get("fd1_2star"):
                e2 = eob_14[nq]["fd1_2star"]["dphi_eob_end"]
        elif (M, nq) in eob_asym:
            e1 = eob_asym[(M, nq)]["ev"]["dphi_eob_end"]
        pub_dg = pub["dphi_g"]
        red_1star = float(pub_dg / abs(e1)) if (pub_dg is not None and e1 is not None) else None
        red_15pn = float(pub_dg / abs(r["dphi_15pn_M14"])) if pub_dg is not None else None
        red_0pn = float(pub_dg / abs(r["dphi_newt_M14"])) if pub_dg is not None else None
        cmp_rows.append({
            "M_msun": M, "nq_over_nh": nq, "R_km": r["R_km"], "Rq_over_R": r["Rq_over_R"],
            "f_i_hz": r["i_mode"]["f_hz"], "f_i_pub_hz": pub["f_g"],
            "T_qnm_s": r["i_mode"]["qnm"]["T_qnm_s"], "tau_g_pub_s": pub["tau_g"],
            "Lambda_i": r["Lambda_i_use"], "Ihat_i": r["i_mode"]["Ihat"],
            "Q_f_ours": r["f_mode"]["overlaps"]["Q_Pereira"], "Q_f_pub": pub["Q_f"],
            "Q_g_ours_onpole": r["i_mode"]["overlaps"]["Q_Pereira"], "Q_g_pub": pub["Q_g"],
            "dphi_g_pub_fig3": pub_dg,
            "dphi_newt_1star": r["dphi_newt_M14"],
            "dphi_15pn_1star": r["dphi_15pn_M14"],
            "dphi_eob_fd1_1star": e1, "dphi_eob_fd1_2star": e2,
            "pub_over_eob_1star": red_1star, "pub_over_15pn": red_15pn, "pub_over_0pn": red_0pn,
            "crossed_schw_isco": r["crossed_M14_schw"],
        })
    rv["pereira_published_comparison"] = cmp_rows
    return cmp_rows


def run_all58(n_workers: int = 2, test_only: bool = False):
    t_all = time.time()
    md = json.load(open(MODES_PATH))
    ed = json.load(open(EOB_PATH))
    rv = json.load(open(REV_PATH))
    pub58 = json.load(open(PUB58_PATH))

    spl = _build_splines(md)
    done_p = {(round(r["M_msun"], 1), round(r["nq_over_nh"], 3)) for r in md["pereira"]}
    r14_ref = [r for r in md["pereira"] if abs(r["M_msun"] - 1.4) < 1e-6 and abs(r["nq_over_nh"] - 1.1) < 1e-6][0]
    f14_comp = r14_ref["f_mode"]["f_hz"]
    L14_comp = r14_ref["Lambda_f_use"]

    if test_only:
        M, nq = 1.4, 1.175
        job = (M, nq, float(spl[M]["fi"](nq)), float(spl[M]["ff"](nq)),
               float(np.exp(spl[M]["lndw"](nq))), float(np.exp(spl[M]["lnpc"](nq))),
               f14_comp, L14_comp, False)
        res = _worker_pereira_full(job)
        mr = res["mode_rec"]
        print("TEST (1.4, 1.175):", mr["timings_s"], "TOTAL=", mr["elapsed_s"])
        print(f"  f_i={mr['i_mode']['f_hz']:.4f}, Lam_i={mr['Lambda_i_use']:.6e}, Tq={mr['i_mode']['qnm']['T_qnm_s']:.4e}, "
              f"Q_P={mr['i_mode']['overlaps']['Q_Pereira']:+.6e}, f_f={mr['f_mode']['f_hz']:.2f}, "
              f"sum/st={mr['sum_Lam_over_stat']:.4f}, EOB1={res['eob_1star']['dphi_eob_end']:+.6e}")
        return

    jobs = []
    for k, v in sorted(pub58.items()):
        M = round(v["M_msun"], 1); nq = round(v["nq_over_nh"], 3)
        if (M, nq) in done_p:
            continue
        do_2star = (M == 1.4 and nq in (1.55, 1.65, 1.75, 1.85))
        jobs.append((
            M, nq,
            float(spl[M]["fi"](nq)), float(spl[M]["ff"](nq)),
            float(np.exp(spl[M]["lndw"](nq))), float(np.exp(spl[M]["lnpc"](nq))),
            f14_comp, L14_comp, do_2star,
        ))

    print(f"=== Running {len(jobs)} remaining Pereira Fig. 3 models ({len(done_p)} done -> 58 total) on {n_workers} workers ===", flush=True)
    done_cnt = 0
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(_worker_pereira_full, j): j for j in jobs}
        for fu in as_completed(futs):
            j = futs[fu]
            res = fu.result()
            mr = res["mode_rec"]
            M = round(mr["M_msun"], 1); nq = round(mr["nq_over_nh"], 3)
            md["pereira"].append(mr)
            md["pereira"].sort(key=lambda x: (x["M_msun"], x["nq_over_nh"]))
            if M == 1.4:
                ed["pereira_eob_fd1_f200"].append({
                    "nq": nq, "f_i": mr["i_mode"]["f_hz"], "Lam_i": mr["Lambda_i_use"],
                    "fd1_1star": res["eob_1star"], "fd1_2star": res["eob_2star"],
                })
                ed["pereira_eob_fd1_f200"].sort(key=lambda x: x["nq"])
            else:
                ed["asymmetric_fd1_check"].append({
                    "m1": M, "nq": nq, "ev": res["eob_1star"], "dphi_15pn": mr["dphi_15pn_M14"],
                })
                ed["asymmetric_fd1_check"].sort(key=lambda x: (x["m1"], x["nq"]))

            # Checkpoint after every completed model
            with open(MODES_PATH, "w") as f:
                json.dump(md, f, indent=2)
            with open(EOB_PATH, "w") as f:
                json.dump(ed, f, indent=2)
            sync_all58_comparison(md, ed, rv, pub58)
            with open(REV_PATH, "w") as f:
                json.dump(rv, f, indent=2)

            done_cnt += 1
            pub_dg = pub58[f"{M:.1f}_{nq:.3f}"]["dphi_g"]
            e1 = res["eob_1star"]["dphi_eob_end"]
            e2s = f", EOB2={res['eob_2star']['dphi_eob_end']:+.3e}" if res["eob_2star"] else ""
            print(
                f"  [{done_cnt:2d}/{len(jobs)}] ({M:.1f},{nq:.3f}) {mr['elapsed_s']:5.1f}s | f_i={mr['i_mode']['f_hz']:7.2f} "
                f"Lam_i={mr['Lambda_i_use']:.3e} fitE={mr['i_mode']['fit_rel_err']:.1e} "
                f"| Fig3={pub_dg:.3e} vs EOB1={e1:+.3e} ({pub_dg/abs(e1):.2f}x){e2s}",
                flush=True,
            )

    print(f"\nALL 58/58 PEREIRA MODELS DONE in {(time.time()-t_all)/60:.2f} min!", flush=True)


def run_newt_ode(m1, m2, f_i, Lam_i, f_start, f_end):
    """Exact 0PN (Newtonian) dynamical-tide ODE matching Eq. (76) of 2611.14243 in the full-resonance limit."""
    M_s = (m1 + m2) * MSUN_S
    X1 = m1 / (m1 + m2); X2 = m2 / (m1 + m2); eta = X1 * X2
    lam = X1**5 * Lam_i
    w = 2.0 * np.pi * f_i * M_s

    def coeffs(r, Pphi, pr, ym, with_mode):
        u = 1.0 / r; u2 = u * u; u3 = u2 * u
        if with_mode:
            al, be, ga, pa, pb, pg = ym
            dHi_dr = 4.5 * X2 * u3 * u * (al + be)
            SQ = 2.0 * (be * pg - ga * pb)
        else:
            dHi_dr = 0.0; SQ = 0.0
        L = Pphi - SQ
        dH_dr = -L * L * u3 + u2 + dHi_dr
        Omega = L * u2
        Fa = -1.5 * X2 * u3
        return Omega, L, dH_dr, pr, Fa, Fa

    def solve_one(with_mode):
        Om0 = np.pi * f_start * M_s
        r0 = Om0**(-2.0 / 3.0)
        Pphi0 = np.sqrt(r0)
        if with_mode:
            u0 = 1.0 / r0; Fa0 = -1.5 * X2 * u0**3
            dp = w - 2 * Om0; dm = w + 2 * Om0
            al0 = -(lam / eta) * Fa0 / 3.0
            be0 = -(lam / eta) * w * w * Fa0 / (dp * dm)
            pg0 = -2 * Om0 * Fa0 / (dp * dm)
            ym0 = np.array([al0, be0, 0.0, 0.0, 0.0, pg0])
            Pphi0 = np.sqrt(r0 * (1.0 + 4.5 * X2 * u0**2 * (al0 + be0))) + 2 * be0 * pg0
            Fphi0 = -(32.0 / 5.0) * eta * Om0**(7.0 / 3.0)
            pr0 = 2.0 * np.sqrt(r0) * Fphi0
            y0 = np.concatenate([[r0, 0.0, pr0, Pphi0], ym0])
        else:
            Fphi0 = -(32.0 / 5.0) * eta * Om0**(7.0 / 3.0)
            pr0 = 2.0 * np.sqrt(r0) * Fphi0
            y0 = np.array([r0, 0.0, pr0, Pphi0])

        def rhs(t, y):
            r, phi, pr, Pphi = y[:4]
            ym = y[4:] if with_mode else None
            Om, L, dHdr, dHdpr, Fa, Fb = coeffs(r, Pphi, pr, ym, with_mode)
            Fphi = -(32.0 / 5.0) * eta * (Om**(7.0 / 3.0))
            out = np.zeros_like(y)
            out[0] = dHdpr; out[1] = Om; out[2] = -dHdr + Fphi * (pr / Pphi); out[3] = Fphi
            if with_mode:
                al, be, ga, pa, pb, pg = ym
                out[4] = (lam * w * w / (3 * eta)) * pa
                out[5] = (lam * w * w / eta) * pb + 2 * Om * ga
                out[6] = (lam * w * w / eta) * pg - 2 * Om * be
                out[7] = -(Fa + (3 * eta / lam) * al)
                out[8] = -(Fb + (eta / lam) * be - 2 * Om * pg)
                out[9] = -((eta / lam) * ga + 2 * Om * pb)
            return out

        Om_end = np.pi * f_end * M_s
        def ev(t, y):
            return coeffs(y[0], y[3], y[2], y[4:] if with_mode else None, with_mode)[0] - Om_end
        ev.terminal = True; ev.direction = 1
        t_max = (5.0 / 256.0) / eta * Om0**(-8.0 / 3.0) * 1.5
        sol = solve_ivp(rhs, (0.0, t_max), y0, method="DOP853", events=ev, rtol=1e-10, atol=1e-12)
        fg = np.array([coeffs(sol.y[0, i], sol.y[3, i], sol.y[2, i], sol.y[4:, i] if with_mode else None, with_mode)[0] / (np.pi * M_s) for i in range(len(sol.t))])
        return sol, fg

    sb, fb = solve_one(False)
    sw, fw = solve_one(True)
    return sb, fb, sw, fw, max(fb[0], fw[0]) * 1.005, min(fb[-1], fw[-1]) * 0.9995


def _evolve_eob_to_rmin(m1, m2, modes, f_start, f_end_max, r_min, rtol=1e-10, atol=1e-12):
    sys_obj = EOBDynamicalTideSystem(m1, m2, modes)
    Om0 = np.pi * f_start * sys_obj.M_s
    Om_end = np.pi * f_end_max * sys_obj.M_s
    r0 = Om0**(-2.0 / 3.0)
    y0 = sys_obj.initial_data(r0)
    inf0 = sys_obj._mode_coeffs(r0, y0[3], y0[2], y0[4:])
    if inf0["Omega"] > Om0:
        r0 *= (inf0["Omega"] / Om0)**(2.0 / 3.0) * 1.02
        y0 = sys_obj.initial_data(r0)

    def stop_f(t, y):
        if y[0] < r_min:
            return 1.0
        return sys_obj._mode_coeffs(y[0], y[3], y[2], y[4:])["Omega"] - Om_end
    stop_f.terminal = True; stop_f.direction = 1

    def stop_r(t, y):
        return y[0] - r_min
    stop_r.terminal = True; stop_r.direction = -1

    t_newt = (5.0 / 256.0) / sys_obj.eta * (Om0**(-8.0 / 3.0)) * 1.5
    sol = solve_ivp(sys_obj.rhs, (0.0, t_newt), y0, method="DOP853",
                    events=[stop_f, stop_r], rtol=rtol, atol=atol)
    f_gw, delp_list = [], []
    for i in range(len(sol.t)):
        inf = sys_obj._mode_coeffs(sol.y[0, i], sol.y[3, i], sol.y[2, i], sol.y[4:, i])
        f_gw.append(inf["Omega"] / (np.pi * sys_obj.M_s))
        if len(sys_obj.dyn_modes) > 0:
            k = len(sys_obj.dyn_modes) - 1
            gH, gS = inf["dyn_info"][k][0], inf["dyn_info"][k][1]
            delp_list.append(gH * sys_obj.dyn_modes[k]._w_hat + 2.0 * gS)
    return sys_obj, sol, np.array(f_gw), np.array(delp_list)


def _worker_cutoff_sep(args):
    nq, r, pub_dg, f14_comp, L14_comp, R_had = args
    f_isco = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    M_km = 2.8 * MSUN_KM
    fi = r["i_mode"]["f_hz"]; Li = r["Lambda_i_use"]
    ff = r["f_mode"]["f_hz"]; Lf = r["Lambda_f_use"]
    ae = analytic_estimates(1.4, 1.4, fi, Li, r["R_km"])
    r_c1 = (r["R_km"] + R_had) / M_km
    r_c2 = (2.0 * r["R_km"]) / M_km

    def f_at_r(sol, fg, r_targ):
        rs = sol.y[0]
        if rs[-1] > r_targ: return None
        idx = np.where(rs <= r_targ)[0][0]
        if idx == 0: return float(fg[0])
        frac = (r_targ - rs[idx - 1]) / (rs[idx] - rs[idx - 1])
        return float(fg[idx - 1] + frac * (fg[idx] - fg[idx - 1]))

    def find_res(fg, dp):
        idx = np.where(dp[:-1] * dp[1:] <= 0)[0]
        if len(idx) == 0: return None
        i = idx[0]
        return float(fg[i] + (-dp[i] / (dp[i + 1] - dp[i])) * (fg[i + 1] - fg[i]))

    # 1. Pure Newtonian ODE (no GR, no f-mode)
    sb_n, fb_n, sw_n, fw_n, fal_n, fhi_n = run_newt_ode(1.4, 1.4, fi, Li, 200.0, 3500.0)
    dp_n, _ = phase_shift_between(sw_n, fw_n, sb_n, fb_n, fal_n, np.array([f_isco, fhi_n]), M_s=2.8 * MSUN_S)

    # 2. EOB pp + i (relativistic orbit, no f-mode)
    sb_pp, sol_b_pp, fg_b_pp, _ = _evolve_eob_to_rmin(1.4, 1.4, [], 200.0, 2400.0, r_min=3.8, rtol=1e-10, atol=1e-12)
    sw_pp, sol_w_pp, fg_w_pp, delp_pp = _evolve_eob_to_rmin(1.4, 1.4, [ModeSpec(1, "i", fi, Li, True)], 200.0, 2400.0, r_min=3.8, rtol=1e-10, atol=1e-12)
    fal_pp = max(fg_b_pp[0], fg_w_pp[0]) * 1.005; fhi_pp = min(fg_b_pp[-1], fg_w_pp[-1]) * 0.999
    dp_pp, _ = phase_shift_between(sol_w_pp, fg_w_pp, sol_b_pp, fg_b_pp, fal_pp, np.array([f_isco, fhi_pp]), M_s=sb_pp.M_s)

    # 3. EOB fd=1 + i (full relativistic + dynamical f-mode) up to r_min=4.5M (well past contact & resonance)
    fmfd = [ModeSpec(1, "f", ff, Lf, True), ModeSpec(2, "f", f14_comp, L14_comp, True)]
    sb_fd, sol_b_fd, fg_b_fd, _ = _evolve_eob_to_rmin(1.4, 1.4, fmfd, 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    sw_fd, sol_w_fd, fg_w_fd, delp_fd = _evolve_eob_to_rmin(1.4, 1.4, fmfd + [ModeSpec(1, "i", fi, Li, True)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    _, sol_iad, fg_iad, _ = _evolve_eob_to_rmin(1.4, 1.4, fmfd + [ModeSpec(1, "i", fi, Li, False)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)

    fal_fd = max(fg_b_fd[0], fg_w_fd[0], fg_iad[0]) * 1.005
    fhi_fd = min(fg_b_fd[-1], fg_w_fd[-1], fg_iad[-1]) * 0.999
    fc1_fd = f_at_r(sol_b_fd, fg_b_fd, r_c1)
    fc2_fd = f_at_r(sol_b_fd, fg_b_fd, r_c2)
    eval_f = np.array([f_isco, fc1_fd, fc2_fd, fhi_fd])
    dp_fd, _ = phase_shift_between(sol_w_fd, fg_w_fd, sol_b_fd, fg_b_fd, fal_fd, eval_f, M_s=sb_fd.M_s)
    dp_iad, _ = phase_shift_between(sol_iad, fg_iad, sol_b_fd, fg_b_fd, fal_fd, np.array([f_isco, fc1_fd, fhi_fd]), M_s=sb_fd.M_s)
    dp_pure_dyn, _ = phase_shift_between(sol_w_fd, fg_w_fd, sol_iad, fg_iad, fal_fd, np.array([f_isco, fc1_fd, fhi_fd]), M_s=sb_fd.M_s)

    # Also 2-star contact (two identical hybrid stars, both with dynamical f-mode & i-mode) for nq >= 1.50
    ev2_info = None
    if nq >= 1.499:
        fm2 = [ModeSpec(1, "f", ff, Lf, True), ModeSpec(2, "f", ff, Lf, True)]
        sb2, sol_b2, fg_b2, _ = _evolve_eob_to_rmin(1.4, 1.4, fm2, 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
        sw2, sol_w2, fg_w2, _ = _evolve_eob_to_rmin(1.4, 1.4, fm2 + [ModeSpec(1, "i", fi, Li, True), ModeSpec(2, "i", fi, Li, True)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
        fal2 = max(fg_b2[0], fg_w2[0]) * 1.005; fhi2 = min(fg_b2[-1], fg_w2[-1]) * 0.999
        fc2_sym = f_at_r(sol_b2, fg_b2, r_c2)
        dp2, _ = phase_shift_between(sol_w2, fg_w2, sol_b2, fg_b2, fal2, np.array([f_isco, fc2_sym, fhi2]), M_s=sb2.M_s)
        ev2_info = {
            "fc_2hybrid_hz": float(fc2_sym), "fhi_hz": float(fhi2),
            "dphi_2star_1570": float(dp2[0]), "dphi_2star_fc": float(dp2[1]), "dphi_2star_hi": float(dp2[2]),
        }

    return {
        "nq_over_nh": nq, "R_km": float(r["R_km"]), "f_i_hz": float(fi),
        "f_res_pp_hz": find_res(fg_w_pp, delp_pp), "f_res_fd_hz": find_res(fg_w_fd, delp_fd),
        "Lambda_i": float(Li), "Lambda_f": float(Lf), "dphi_g_pub_fig3": float(pub_dg),
        "dphi_0pn_full": float(ae["dphi_newt"]), "dphi_15pn_full": float(ae["dphi_15pn"]),
        "newt_ode_1570": float(dp_n[0]), "newt_ode_full": float(dp_n[1]),
        "newt_cutoff_frac": float(dp_n[0] / dp_n[1]),
        "eob_pp_1570": float(dp_pp[0]), "eob_pp_full": float(dp_pp[1]), "fhi_pp_hz": float(fhi_pp),
        "eob_pp_cutoff_frac": float(dp_pp[0] / dp_pp[1]),
        "r_contact_1h_M": float(r_c1), "fc_1h_hz": float(fc1_fd),
        "r_contact_2h_M": float(r_c2), "fc_2h_hz": float(fc2_fd),
        "eob_fd_1570": float(dp_fd[0]), "eob_fd_fc1": float(dp_fd[1]),
        "eob_fd_fc2": float(dp_fd[2]), "eob_fd_hi": float(dp_fd[3]), "fhi_fd_hz": float(fhi_fd),
        "eob_iad_1570": float(dp_iad[0]), "eob_iad_fc1": float(dp_iad[1]), "eob_iad_hi": float(dp_iad[2]),
        "eob_pure_dyn_1570": float(dp_pure_dyn[0]), "eob_pure_dyn_fc1": float(dp_pure_dyn[1]), "eob_pure_dyn_hi": float(dp_pure_dyn[2]),
        "two_star": ev2_info,
    }


def run_cutoff_separation(n_workers: int = 2):
    t0 = time.time()
    md = json.load(open(MODES_PATH))
    rv = json.load(open(REV_PATH))
    pub58 = json.load(open(PUB58_PATH))
    p_map = {(round(r["M_msun"], 1), round(r["nq_over_nh"], 3)): r for r in md["pereira"]}
    r14_ref = p_map[(1.4, 1.1)]
    f14_comp = r14_ref["f_mode"]["f_hz"]
    L14_comp = r14_ref["Lambda_f_use"]
    R_had = p_map[(1.4, 1.075)]["R_km"]

    nqs = [1.30, 1.40, 1.50, 1.55, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.90]
    jobs = [(nq, p_map[(1.4, nq)], pub58[f"1.4_{nq:.3f}"]["dphi_g"], f14_comp, L14_comp, R_had)
            for nq in nqs if (1.4, nq) in p_map]
    print(f"=== Running Cutoff-vs-Relativity Decomposition for {len(jobs)} models ({n_workers} workers) ===", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_worker_cutoff_sep, jobs):
            rows.append(res)
            print(
                f"  nq={res['nq_over_nh']:.2f} f_i={res['f_i_hz']:6.1f} (f_res={res['f_res_fd_hz']:6.1f}) "
                f"| Fig3={res['dphi_g_pub_fig3']:.4f} | 0PN={abs(res['dphi_0pn_full']):.4f} | 1.5PN={abs(res['dphi_15pn_full']):.4f} "
                f"| Newt1570={abs(res['newt_ode_1570']):.4f} (cut={res['newt_cutoff_frac']:.2f}) "
                f"| pp1570={abs(res['eob_pp_1570']):.4f} ppHi={abs(res['eob_pp_full']):.4f} "
                f"| fd1570={abs(res['eob_fd_1570']):.4f} fdFc1({res['fc_1h_hz']:.0f})={abs(res['eob_fd_fc1']):.4f} fdHi({res['fhi_fd_hz']:.0f})={abs(res['eob_fd_hi']):.4f} "
                f"| i_ad={abs(res['eob_iad_1570']):.4f} dyn={abs(res['eob_pure_dyn_1570']):.4f}",
                flush=True,
            )
    rows.sort(key=lambda x: x["nq_over_nh"])
    rv["pereira_cutoff_separation"] = rows
    with open(REV_PATH, "w") as f:
        json.dump(rv, f, indent=2)
    print(f"Cutoff separation done in {time.time()-t0:.1f}s -> saved to {REV_PATH}", flush=True)


def _worker_2star_spa(args):
    """Compute 2-star static (i_ad) vs pure dynamical (i_dyn - i_ad), (t_c, phi_c)-aligned
    SPA phase residuals (1-star & 2-star), and static-subtracted NewtODE resonance check."""
    nq, r, f14_comp, L14_comp, R_had = args
    f_isco = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    M_km = 2.8 * MSUN_KM
    fi = r["i_mode"]["f_hz"]; Li = r["Lambda_i_use"]
    ff = r["f_mode"]["f_hz"]; Lf = r["Lambda_f_use"]
    r_c1 = (r["R_km"] + R_had) / M_km
    r_c2 = (2.0 * r["R_km"]) / M_km

    def f_at_r(sol, fg, r_targ):
        rs = sol.y[0]
        if rs[-1] > r_targ: return None
        idx = np.where(rs <= r_targ)[0][0]
        if idx == 0: return float(fg[0])
        frac = (r_targ - rs[idx - 1]) / (rs[idx] - rs[idx - 1])
        return float(fg[idx - 1] + frac * (fg[idx] - fg[idx - 1]))

    # 1-star SPA residual of pure dynamical (i_dyn - i_ad) on fd=1 background
    fm1 = [ModeSpec(1, "f", ff, Lf, True), ModeSpec(2, "f", f14_comp, L14_comp, True)]
    s1_id, sol1_id, fg1_id, _ = _evolve_eob_to_rmin(1.4, 1.4, fm1 + [ModeSpec(1, "i", fi, Li, True)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    _, sol1_ia, fg1_ia, _ = _evolve_eob_to_rmin(1.4, 1.4, fm1 + [ModeSpec(1, "i", fi, Li, False)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    fal1 = max(fg1_id[0], fg1_ia[0]) * 1.005; fhi1 = min(fg1_id[-1], fg1_ia[-1]) * 0.999
    fc1 = f_at_r(sol1_ia, fg1_ia, r_c1)
    dp1_dyn, dpsi1_dyn = phase_shift_between(sol1_id, fg1_id, sol1_ia, fg1_ia, fal1, np.array([f_isco, fc1, fhi1]), M_s=s1_id.M_s)
    # Also compute max |Delta Psi_SPA(f)| after optimal linear (t_c, phi_c) removal over [200, 1570] Hz!
    fgrid1 = np.linspace(fal1 * 1.01, f_isco, 200)
    _, dpsi1_grid = phase_shift_between(sol1_id, fg1_id, sol1_ia, fg1_ia, fal1, fgrid1, M_s=s1_id.M_s)
    c1_lin = np.polyfit(fgrid1, dpsi1_grid, 1)
    dpsi1_lin_res_max = float(np.max(np.abs(dpsi1_grid - np.polyval(c1_lin, fgrid1))))

    # 2-star (two identical hybrids): base, i_ad (both), i_dyn (both)
    fm2 = [ModeSpec(1, "f", ff, Lf, True), ModeSpec(2, "f", ff, Lf, True)]
    s2_b, sol2_b, fg2_b, _ = _evolve_eob_to_rmin(1.4, 1.4, fm2, 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    _, sol2_ia, fg2_ia, _ = _evolve_eob_to_rmin(1.4, 1.4, fm2 + [ModeSpec(1, "i", fi, Li, False), ModeSpec(2, "i", fi, Li, False)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    _, sol2_id, fg2_id, _ = _evolve_eob_to_rmin(1.4, 1.4, fm2 + [ModeSpec(1, "i", fi, Li, True), ModeSpec(2, "i", fi, Li, True)], 200.0, 2400.0, r_min=4.5, rtol=1e-10, atol=1e-12)
    fal2 = max(fg2_b[0], fg2_ia[0], fg2_id[0]) * 1.005; fhi2 = min(fg2_b[-1], fg2_ia[-1], fg2_id[-1]) * 0.999
    fc2 = f_at_r(sol2_b, fg2_b, r_c2)
    dp2_tot, dpsi2_tot = phase_shift_between(sol2_id, fg2_id, sol2_b, fg2_b, fal2, np.array([f_isco, fc2, fhi2]), M_s=s2_b.M_s)
    dp2_ia, _ = phase_shift_between(sol2_ia, fg2_ia, sol2_b, fg2_b, fal2, np.array([f_isco, fc2, fhi2]), M_s=s2_b.M_s)
    dp2_dyn, dpsi2_dyn = phase_shift_between(sol2_id, fg2_id, sol2_ia, fg2_ia, fal2, np.array([f_isco, fc2, fhi2]), M_s=s2_b.M_s)
    fgrid2 = np.linspace(fal2 * 1.01, f_isco, 200)
    _, dpsi2_grid = phase_shift_between(sol2_id, fg2_id, sol2_ia, fg2_ia, fal2, fgrid2, M_s=s2_b.M_s)
    c2_lin = np.polyfit(fgrid2, dpsi2_grid, 1)
    dpsi2_lin_res_max = float(np.max(np.abs(dpsi2_grid - np.polyval(c2_lin, fgrid2))))

    # Also analytic Newtonian static tide (Flanagan & Hinderer 2008 Eq. 6):
    # Delta phi_GW^static_0PN(f) = -(39/16) * (X1^4 * (1 + 11*X2) / eta) * Lambda_i * x^{5/2}  [wait: exact 5PN GW phase
    # dphi_GW/df -> Delta phi_GW(f) = -(117/8? check exact!) - instead integrate NewtODE with adiabatic i_ad directly!]
    # Direct exact NewtODE with adiabatic i_ad (static equilibrium tide in 0PN Hamiltonian):
    M_s = 2.8 * MSUN_S; X1 = 0.5; X2 = 0.5; eta = 0.25; lam = X1**5 * Li
    def solve_newt_ad(f_start, f_end):
        Om0 = np.pi * f_start * M_s; r0 = Om0**(-2.0 / 3.0)
        def dH_dr_ad(r, L):
            u = 1.0 / r
            # H_ad = -1/r + L^2/(2r^2) - (3/2)*X2^2*(lam/eta)*u^6 (exact equilibrium: al = 0.5*lam/eta*X2*u^3, be = 1.5*lam/eta*X2*u^3 -> H_m + H_i = -(3/2)*X2^2*(lam/eta)*u^6!)
            # Check: Fa=Fb=-1.5*X2*u^3 => al = -(lam/eta)*Fa/3 = +0.5*X2*(lam/eta)*u^3, be = -(lam/eta)*Fb = +1.5*X2*(lam/eta)*u^3
            # H_i = -1.5*X2*u^3*(al+be) = -3*X2^2*(lam/eta)*u^6, H_m = eta/(4*lam)*(6*al^2+2*be^2) = 1.5*X2^2*(lam/eta)*u^6 => H_tot_t = -1.5*X2^2*(lam/eta)*u^6!
            # dH_tot_t/dr = +9*X2^2*(lam/eta)*u^7
            return -L * L * u**3 + u**2 + 9.0 * X2**2 * (lam / eta) * u**7
        L0 = brentq(lambda L: dH_dr_ad(r0, L), 0.7 * np.sqrt(r0), 1.3 * np.sqrt(r0))
        Fphi0 = -(32.0 / 5.0) * eta * Om0**(7.0 / 3.0)
        y0 = np.array([r0, 0.0, 2.0 * np.sqrt(r0) * Fphi0, L0])
        def rhs(t, y):
            r, phi, pr, L = y
            Om = L / (r * r); Fphi = -(32.0 / 5.0) * eta * (Om**(7.0 / 3.0))
            return [pr, Om, -dH_dr_ad(r, L) + Fphi * (pr / L), Fphi]
        Om_end = np.pi * f_end * M_s
        def ev(t, y): return y[3] / (y[0] * y[0]) - Om_end
        ev.terminal = True; ev.direction = 1
        t_max = (5.0 / 256.0) / eta * Om0**(-8.0 / 3.0) * 1.5
        sol = solve_ivp(rhs, (0.0, t_max), y0, method="DOP853", events=ev, rtol=1e-10, atol=1e-12)
        fg = sol.y[3] / (sol.y[0]**2 * np.pi * M_s)
        return sol, fg

    sb_n, fb_n, sw_n, fw_n, fal_n, fhi_n = run_newt_ode(1.4, 1.4, fi, Li, 200.0, 3500.0)
    sa_n, fa_n = solve_newt_ad(200.0, 3500.0)
    fal_na = max(fb_n[0], fw_n[0], fa_n[0]) * 1.005; fhi_na = min(fb_n[-1], fw_n[-1], fa_n[-1]) * 0.9995
    dp_n_dyn, _ = phase_shift_between(sw_n, fw_n, sa_n, fa_n, fal_na, np.array([f_isco, fhi_na]), M_s=M_s)
    dp_n_ad, _ = phase_shift_between(sa_n, fa_n, sb_n, fb_n, fal_na, np.array([f_isco, fhi_na]), M_s=M_s)

    return {
        "nq_over_nh": nq, "f_i_hz": float(fi),
        "1star_pure_dyn_1570": float(dp1_dyn[0]), "1star_pure_dyn_fc1": float(dp1_dyn[1]),
        "1star_dpsi_pure_dyn_1570": float(dpsi1_dyn[0]),
        "1star_dpsi_pure_dyn_lin_detrend_max": dpsi1_lin_res_max,
        "2star_tot_1570": float(dp2_tot[0]), "2star_tot_fc2": float(dp2_tot[1]), "2star_tot_hi": float(dp2_tot[2]),
        "2star_iad_1570": float(dp2_ia[0]), "2star_iad_fc2": float(dp2_ia[1]), "2star_iad_hi": float(dp2_ia[2]),
        "2star_pure_dyn_1570": float(dp2_dyn[0]), "2star_pure_dyn_fc2": float(dp2_dyn[1]), "2star_pure_dyn_hi": float(dp2_dyn[2]),
        "2star_dpsi_pure_dyn_1570": float(dpsi2_dyn[0]),
        "2star_dpsi_pure_dyn_lin_detrend_max": dpsi2_lin_res_max,
        "fc2_hz": float(fc2),
        "newt_iad_1570": float(dp_n_ad[0]), "newt_iad_full": float(dp_n_ad[1]),
        "newt_pure_dyn_1570": float(dp_n_dyn[0]), "newt_pure_dyn_full": float(dp_n_dyn[1]),
        "newt_pure_dyn_cut_frac": float(dp_n_dyn[0] / dp_n_dyn[1]),
    }


def run_two_star_and_spa_decomposition(n_workers: int = 2):
    t0 = time.time()
    md = json.load(open(MODES_PATH))
    rv = json.load(open(REV_PATH))
    p_map = {(round(r["M_msun"], 1), round(r["nq_over_nh"], 3)): r for r in md["pereira"]}
    r14_ref = p_map[(1.4, 1.1)]
    f14_comp = r14_ref["f_mode"]["f_hz"]; L14_comp = r14_ref["Lambda_f_use"]
    R_had = p_map[(1.4, 1.075)]["R_km"]
    nqs = [1.50, 1.55, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.90]
    jobs = [(nq, p_map[(1.4, nq)], f14_comp, L14_comp, R_had) for nq in nqs]
    print(f"=== Running 2-star Static/Dyn & SPA Residual Decomposition ({len(jobs)} models, {n_workers} workers) ===", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_worker_2star_spa, jobs):
            rows.append(res)
            print(
                f"  nq={res['nq_over_nh']:.2f} | 2st@1570: tot={abs(res['2star_tot_1570']):.4f}, i_ad={abs(res['2star_iad_1570']):.4f}, "
                f"dyn={abs(res['2star_pure_dyn_1570']):.4f} (fc2={abs(res['2star_pure_dyn_fc2']):.4f}, hi={abs(res['2star_pure_dyn_hi']):.4f}) "
                f"| SPA_detrend_max(1st,2st)=({res['1star_dpsi_pure_dyn_lin_detrend_max']:.4f},{res['2star_dpsi_pure_dyn_lin_detrend_max']:.4f}) "
                f"| NewtPureDyn: @1570={abs(res['newt_pure_dyn_1570']):.4f}/full={abs(res['newt_pure_dyn_full']):.4f} ({res['newt_pure_dyn_cut_frac']*100:.0f}%)",
                flush=True,
            )
    rows.sort(key=lambda x: x["nq_over_nh"])
    rv["pereira_2star_spa_decomposition"] = rows
    with open(REV_PATH, "w") as f:
        json.dump(rv, f, indent=2)
    print(f"2-star & SPA decomposition done in {time.time()-t0:.1f}s -> saved to {REV_PATH}", flush=True)


if __name__ == "__main__":
    nw = int(os.environ.get("PC_WORKERS", "2"))
    if "--test" in sys.argv:
        run_all58(n_workers=1, test_only=True)
    elif "--only-cutoff" in sys.argv:
        run_cutoff_separation(n_workers=nw)
    elif "--only-all58" in sys.argv:
        run_all58(n_workers=nw, test_only=False)
    elif "--only-2star-spa" in sys.argv:
        run_two_star_and_spa_decomposition(n_workers=nw)
    else:
        run_all58(n_workers=nw, test_only=False)
        run_cutoff_separation(n_workers=nw)
        run_two_star_and_spa_decomposition(n_workers=nw)
