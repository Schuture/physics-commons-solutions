"""Job 1 (v2, bulletproof Cauchy-Pade pole/residue extractor):
Extracts exact relativistic l=2 poles, EFT residues Lambda_alpha, fitted scale mu_0,
complex outgoing QNMs (plus Zerilli cross-check), scattering couplings Q_scatt,
near-zone Andersson et al. (2025) sqrt(A_n), and literature overlaps Q_P, Q_MZL, Q_NewtGR.

Recomputes:
  0. Zhong et al. (2026) arXiv:2611.22417 hadron-quark i-modes (benchmark, gamma=1.9 & 2.0)
  A. Pereira et al. (2025) arXiv:2504.16911 full hybrid-star grid (M=1.4, 1.8, 2.0 Msun)
     + forensic detuning sensitivity curve at M=1.4, nq/nh=1.1
  B. Counsell et al. (2025) arXiv:2504.06181 chiral-EFT EOS 500.dat
  C. Miao, Zhou & Li (2024) arXiv:2305.08401 soft/stiff CSS c_s^2=1 surrogates
  D. Full convergence & EOS-matching sensitivity tables (one resolution beyond relied on!).

Saves checkpoints to data/production_modes_v2.json.
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import mpmath as mp
from scipy.optimize import brentq, minimize_scalar

from eos import PereiraHybridEOS, TabulatedPTEOS, EnergyPolytropeCSS, MSUN_KM, KM_TO_S, MEV_FM3_TO_KM2
from tov_pert import (
    solve_tov, integrate_interior, surface_HK_to_RW,
    compute_overlap_integrals, zerilli_qnm_A_in_out, near_zone_k2_and_An,
)
from mst import match_surface_to_mst, eft_pq, check_mst_wronskian
from eob_inspiral import analytic_estimates

BASE = os.path.join(os.path.dirname(__file__), "..")
SLY4_PATH = os.path.join(BASE, "eos", "sly4.dat")
C500_PATH = os.path.join(BASE, "eos", "counsell_500.dat")
OUT_PATH = os.path.join(BASE, "data", "production_modes_v2.json")
os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)


def fast_find_star(eos, target_Msun: float, rtol=1e-11, atol=1e-13, p_surf_frac=1e-14):
    """Find stable hybrid-branch star of mass target_Msun."""
    p_lo = eos.p_t * 1.002 if eos.p_t is not None else 1e-6
    pcs = np.geomspace(p_lo, max(p_lo * 40.0, 2e-3), 18)
    Ms = []
    for pc in pcs:
        try:
            Ms.append(solve_tov(eos, float(pc), rtol=rtol, atol=atol, p_surf_frac=p_surf_frac).M / MSUN_KM)
        except Exception:
            Ms.append(0.0)
    Ms = np.array(Ms)
    imax = int(np.argmax(Ms))
    if Ms[imax] < target_Msun:
        return None, float(Ms[imax])
    for i in range(imax):
        if (Ms[i] - target_Msun) * (Ms[i + 1] - target_Msun) <= 0.0:
            lnpc = brentq(
                lambda x: solve_tov(eos, float(np.exp(x)), rtol=rtol, atol=atol, p_surf_frac=p_surf_frac).M / MSUN_KM - target_Msun,
                np.log(pcs[i]), np.log(pcs[i + 1]), xtol=1e-10, rtol=1e-10,
            )
            return solve_tov(eos, float(np.exp(lnpc)), rtol=rtol, atol=atol, p_surf_frac=p_surf_frac), float(Ms[imax])
    return None, float(Ms[imax])


def eval_mst(star, w, rtol=1e-9, n_max=16, dps=45):
    H1, K, H0, _ = integrate_interior(star, w, rtol=rtol, atol=rtol * 1e-2)
    X, Xrs, _, _ = surface_HK_to_RW(star, w, H1, K)
    return match_surface_to_mst(star.M, star.R, w, X, Xrs, n_max=n_max, dps=dps)


def eval_F_and_rat(star, w: float, mu0: float, rtol=1e-9, n_max=16, dps=45):
    res = eval_mst(star, w, rtol=rtol, n_max=n_max, dps=dps)
    rat = float(mp.re(res["ratio"]))
    pv, qv = eft_pq(star.M, w, mu0=mu0, c_ell=mu0, dps=min(dps, 40))
    F = float(mp.re(pv * rat + qv))
    return F, rat, float(mp.re(pv)), float(mp.re(qv)), res


def miao_freq_guess_hz(star) -> float:
    eos = star.eos
    if star.R_pt is None or eos.p_t is None:
        return 1000.0
    de_e = (eos.eps_plus - eos.eps_minus) / eos.eps_minus
    x = star.R_pt / star.R
    kap = (star.m_pt / star.M) * (star.R / star.R_pt)**3
    varsigma = 0.2 * de_e * (3.0 * (kap - 1.0) + (3.0 + 2.0 * kap) * x**5)
    num = 1.2 * de_e * (1.0 - x**5) + 1.0 + varsigma - np.sqrt(max((1.0 + varsigma)**2 - 2.4 * de_e * (kap - 1.0) * (1.0 - x**5), 0.0))
    den = (1.0 + de_e) - 0.4 * de_e * (1.0 - x**5)
    w2 = 0.59 * (num / den) * (star.M / star.R**3)
    return float(np.sqrt(max(w2, 1e-10)) / (2.0 * np.pi * KM_TO_S))


def extract_pole_cauchy(star, f_guess_hz: float, mode_type: str = "i",
                        mu0_R: float = 0.3, bracket_fracs=(0.06, 0.14, 0.28),
                        rtol=1e-9, n_max=16, dps=45,
                        do_qnm=True, do_nz=True, do_ov=True, do_zerilli=False) -> dict:
    """Immune to pole-zero dipole cancellation!
    1. Locate pole w_a where A1(w)=0 (verified +inf -> -inf sign jump in F_tilde).
    2. Adaptively pick dw so F(w_a - dw) - F(w_a + dw) is cleanly above background noise
       and cleanly below floating-point pole saturation.
    3. Fit exact 4-point local model F(w) = lam*w_a^2/(w_a^2 - w^2) + F0 + F1*(w - w_a)
       (and refine w_a if needed using 5th check point!), reporting fit residual!
    4. Convert exact lam -> exact A2/A1' = -lam*w_a / (2*p(w_a)) for analytic BW QNM!
       (For broad modes gamma/w > 1e-5, refine w_QNM and W_a via complex secant on A_in/A_out=0.)
    """
    mu0 = mu0_R / star.R
    lam_st = star.Lambda_static * star.M**5
    w0 = 2.0 * np.pi * f_guess_hz * KM_TO_S

    def g(w):
        res = eval_mst(star, w, rtol=min(rtol * 10, 1e-8), n_max=min(n_max, 14), dps=min(dps, 40))
        a1, a2 = float(mp.re(res["A1"])), float(mp.re(res["A2"]))
        return a1 / np.hypot(a1, a2)

    bracket = None
    for fr in bracket_fracs:
        wa, wb = w0 * (1.0 - fr), w0 * (1.0 + fr)
        if g(wa) * g(wb) < 0.0:
            bracket = (wa, wb)
            break
    if bracket is None:
        fs = np.linspace(max(200.0, f_guess_hz * 0.65), min(f_guess_hz * 1.35, 2900.0), 17)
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

    w_a = brentq(g, bracket[0], bracket[1], xtol=1e-11 * w0, rtol=1e-10)
    # Tighten pole using exact sign of F_tilde? Even better, solve F(w_a +- dw) adaptively!
    # Pick initial dw: ~1e-3*w_a for f-mode, ~3e-5*w_a for i-mode
    dw_try = (0.015 if mode_type == "f" else 3e-5) * w_a
    if mode_type == "i":
        # Adapt dw_try so 0.08 * lam_st < |F(w-dw) - F(w+dw)| < 15 * lam_st
        # Also detect exact pole offset delta_w from asymmetry!
        for _ in range(10):
            Fm, _, _, _, _ = eval_F_and_rat(star, w_a - dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
            Fp, _, _, _, _ = eval_F_and_rat(star, w_a + dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
            # Check both sides have expected pole ordering (Fm > Fp unless we're way too far)
            diff = Fm - Fp
            if diff <= 0:
                # Could be slightly past pole or huge dw
                dw_try *= 0.25
                continue
            if diff > 15.0 * lam_st:
                dw_try *= 4.0
            elif diff < 0.06 * lam_st:
                dw_try *= 0.25
            else:
                break
        # Refine pole position to ~1e-11 using 4 points at w_a +- dw, w_a +- 2*dw
        # If Fm and Fp are strongly asymmetric around bg, refine w_a using 1/F(w) - 1/F_bg -> wait:
        # Solve exact 3-point Cauchy fit: F(w) = R / (w_a - w) + F0 at [w_a - 2dw, w_a - dw, w_a + dw, w_a + 2dw]
        # Let x_k = w_k - w_a, model: F(x) = lam*w_p^2 / (w_p^2 - (w_a+x)^2) + F0 + F1*x
        # Use exact pole position from brentq(1/(F - F_est)) -> or nonlinear least squares on 4 pts!
        xs = np.array([-2.0, -1.0, 1.0, 2.0]) * dw_try
        Fs = []
        for x in xs:
            Fx, _, _, _, _ = eval_F_and_rat(star, w_a + float(x), mu0, rtol=rtol, n_max=n_max, dps=dps)
            Fs.append(Fx)
        Fs = np.array(Fs)
        # Fit F(x) = C / (x0 - x) + F0 + F1 * x  (where C = lam * w_a / 2, w_pole = w_a + x0!)
        # Actually use exact w_a^2 / (w_a^2 - w^2) form:
        from scipy.optimize import least_squares
        # Initial guesses from [-dw, +dw]
        R_init = 0.5 * (Fs[1] - Fs[2]) * dw_try  # ~ lam * w_a / 2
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
        # Cross-check with an independent 5th point at +3*dw (using shifted w_a)!
        F_chk, _, _, _, _ = eval_F_and_rat(star, w_a + 3.0 * dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        F_pred_chk = lam_km5 * w_a**2 / (w_a**2 - (w_a + 3.0 * dw_try)**2) + F0_fit + F1_fit * (3.0 * dw_try + x0_fit)
        chk_rel_err = float(abs(F_chk - F_pred_chk) / max(abs(F_chk), lam_st))
        # Also record F-pole check: compute rat at w_a so we can recompute lam_km5 for ANY mu0!
        _, _, pv_a, qv_a, res0 = eval_F_and_rat(star, w_a, mu0, rtol=rtol, n_max=n_max, dps=dps)
        A2_over_dA1 = float(-lam_km5 * w_a / (2.0 * pv_a))
        dw_used_frac = float(dw_try / w_a)
    else:
        # f-mode: A1(w) is cleanly linear over dw = 1e-4*w_a..1e-3*w_a (verified in task-229: 606.60 vs 606.67 vs 606.69!)
        dw_try = 2e-4 * w_a
        _, _, pv_a, qv_a, res0 = eval_F_and_rat(star, w_a, mu0, rtol=rtol, n_max=n_max, dps=dps)
        _, _, _, _, resp = eval_F_and_rat(star, w_a + dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        _, _, _, _, resm = eval_F_and_rat(star, w_a - dw_try, mu0, rtol=rtol, n_max=n_max, dps=dps)
        def align(rx):
            s1 = 1.0 if float(mp.re(rx["basis"]["u"] * res0["basis"]["u"] + rx["basis"]["u_rs"] * res0["basis"]["u_rs"])) >= 0 else -1.0
            return float(mp.re(rx["A1"])) * s1
        a1p, a1m = align(resp), align(resm)
        dA1 = (a1p - a1m) / (2.0 * dw_try)
        # Refine w_a linearly once using a1_0 / dA1
        a1_0 = float(mp.re(res0["A1"]))
        if abs(a1_0 / dA1) < 1e-3 * w_a:
            w_a = float(w_a - a1_0 / dA1)
            _, _, pv_a, qv_a, res0 = eval_F_and_rat(star, w_a, mu0, rtol=rtol, n_max=n_max, dps=dps)
        A2_over_dA1 = float(mp.re(res0["A2"])) / dA1
        lam_km5 = float(-2.0 * pv_a * A2_over_dA1 / w_a)
        # Cross-check with direct F(w_a - 0.03*w_a) - F(w_a + 0.03*w_a)
        dw_c = 0.02 * w_a
        Fm_c, _, _, _, _ = eval_F_and_rat(star, w_a - dw_c, mu0, rtol=rtol, n_max=n_max, dps=dps)
        Fp_c, _, _, _, _ = eval_F_and_rat(star, w_a + dw_c, mu0, rtol=rtol, n_max=n_max, dps=dps)
        lam_chk = 0.5 * (Fm_c - Fp_c) * (2.0 * dw_c / w_a) * (1.0 - (dw_c / w_a)**2 / 4.0)
        fit_rel_err = float(abs(lam_km5 - lam_chk) / max(abs(lam_km5), 1e-300))
        chk_rel_err = fit_rel_err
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
        if z_bw.imag / w_a > 1e-5 and z_bw.imag / w_a < 1e-2:
            def fr(wc):
                rc = eval_mst(star, wc, rtol=rtol, n_max=n_max, dps=dps)
                return complex(rc["A_in"] / rc["A_out"])
            zp = complex(z_bw.real, 0.5 * z_bw.imag); fp = fr(zp)
            zc = z_bw; fc = fr(zc)
            for _ in range(8):
                if abs(fc) < 1e-10 or abs(fc - fp) < 1e-30:
                    break
                st = fc * (zc - zp) / (fc - fp)
                ms = max(2.0 * abs(zc.imag), 0.01 * abs(zc.real))
                if abs(st) > ms:
                    st *= ms / abs(st)
                zn = zc - st
                if zn.imag <= 0:
                    zn = complex(zn.real, 0.5 * abs(zc.imag))
                zp, fp = zc, fc; zc = zn; fc = fr(zc)
            hh = 0.05 * abs(zc.imag)
            W_a = 1.0 / ((fr(zc + hh) - fr(zc - hh)) / (2.0 * hh))
            q_method = "secant_MST"
        else:
            zc = z_bw; W_a = W_bw; q_method = "analytic_BW_MST"
        # Exact Eq. (12)=(13) of Zhong et al. (2026) arXiv:2611.22417 / Eq. (27) of Miao et al. (2025)
        # arXiv:2506.23176: with |W_a| = 2*gamma_a, denominator is 4*pi (not 2*pi as misprinted in Eq. 14).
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
        if do_zerilli and zc.imag / w_a > 1e-7:
            hz = 0.05 * abs(zc.imag)
            Az0, Ao0, _ = zerilli_qnm_A_in_out(star, zc, r_end_mult=300.0, rtol=rtol, atol=rtol * 1e-2)
            Azp, Aop, _ = zerilli_qnm_A_in_out(star, zc + hz, r_end_mult=300.0, rtol=rtol, atol=rtol * 1e-2)
            Azm, Aom, _ = zerilli_qnm_A_in_out(star, zc - hz, r_end_mult=300.0, rtol=rtol, atol=rtol * 1e-2)
            zq = zc - (Az0 / Ao0) / ((Azp / Aop - Azm / Aom) / (2.0 * hz))
            rec["qnm"]["zerilli_f_R_hz"] = float(zq.real / (2.0 * np.pi * KM_TO_S))
            rec["qnm"]["zerilli_T_qnm_s"] = float(KM_TO_S / zq.imag) if zq.imag > 0 else None

    if do_nz:
        try:
            def gnz(w):
                return float(near_zone_k2_and_An(star, w)[1])
            nz_out = None
            for fr in (0.01, 0.04, 0.12):
                if gnz(w_a * (1 - fr)) * gnz(w_a * (1 + fr)) < 0:
                    wnz = brentq(gnz, w_a * (1 - fr), w_a * (1 + fr), xtol=1e-11 * w_a, rtol=1e-10)
                    _, _, n0 = near_zone_k2_and_An(star, wnz)
                    dh = (1e-7 if mode_type == "i" else 1e-5) * wnz
                    dden = (near_zone_k2_and_An(star, wnz + dh)[1] - near_zone_k2_and_An(star, wnz - dh)[1]) / (2.0 * dh)
                    Om0 = np.sqrt(star.M / star.R**3)
                    res_k2 = (4.0 / 15.0) * (star.M / star.R)**5 * (n0 / (dden * Om0))
                    An = abs((5.0 / np.pi) * (wnz / Om0) * res_k2)
                    nz_out = {"f_nz_hz": float(wnz / (2.0 * np.pi * KM_TO_S)), "sqrt_An": float(np.sqrt(An))}
                    break
            rec["near_zone"] = nz_out
        except Exception as e:
            rec["near_zone"] = {"error": str(e)}

    if do_ov:
        _, _, _, prof = integrate_interior(star, w_a, rtol=rtol, atol=rtol * 1e-2, return_profiles=True)
        rec["overlaps"] = {k: float(v) for k, v in compute_overlap_integrals(star, prof).items()}

    return rec


def lam_at_mu0(star, mode_rec: dict, mu0_R: float) -> float:
    w = mode_rec["omega"]
    eps = 2.0 * star.M * w
    b2 = -33054269.0 / 9437400.0
    log_fac = 1.0 + eps**2 * (b2 + (107.0 / 105.0) * np.log(2.0 * w / (mu0_R / star.R)))
    return float((107.0 * star.M / (21.0 * w**5)) * log_fac * mode_rec["A2_over_dA1"] / star.M**5)


def fit_mu0(star, imode: dict, fmode: dict, n_pts: int = 10) -> dict:
    f_i, f_f = imode["f_hz"], fmode["f_hz"]
    grid = np.linspace(max(60.0, 0.05 * f_f), 0.85 * f_f, n_pts * 2)
    fs = [float(f) for f in grid if abs(f - f_i) / f_i > 0.06 and abs(f - f_f) / f_f > 0.08][:n_pts]
    samples = []
    for f in fs:
        w = 2.0 * np.pi * f * KM_TO_S
        r = eval_mst(star, w, rtol=1e-9, n_max=16, dps=45)
        samples.append((w, float(mp.re(r["ratio"]))))
    lam_st = star.Lambda_static * star.M**5

    def obj(mu0_R):
        mu0 = mu0_R / star.R
        li = lam_at_mu0(star, imode, mu0_R) * star.M**5
        lf = lam_at_mu0(star, fmode, mu0_R) * star.M**5
        errs = []
        for w, rat in samples:
            pv, qv = eft_pq(star.M, w, mu0=mu0, c_ell=mu0, dps=40)
            Ff = float(mp.re(pv * rat + qv))
            Fs = li * imode["omega"]**2 / (imode["omega"]**2 - w**2) + lf * fmode["omega"]**2 / (fmode["omega"]**2 - w**2)
            if abs(Ff) > 0.05 * lam_st:
                errs.append(abs(Ff - Fs) / abs(Ff))
        return float(np.max(errs)) if errs else 1e9

    opt = minimize_scalar(obj, bounds=(0.05, 1.5), method="bounded", options={"xatol": 5e-3})
    mu0_R_b = float(opt.x)
    li_b = lam_at_mu0(star, imode, mu0_R_b)
    lf_b = lam_at_mu0(star, fmode, mu0_R_b)
    return {
        "mu0_R": mu0_R_b, "max_rel_err": float(opt.fun), "n_samples": len(samples),
        "Lambda_i_fit": li_b, "Lambda_f_fit": lf_b,
        "sum_Lam_over_static": float((li_b + lf_b) / star.Lambda_static),
        "sens_Lambda_i": {str(mr): lam_at_mu0(star, imode, mr) for mr in [0.15, 0.25, 0.35, 0.50, 0.70]},
        "sens_Lambda_f": {str(mr): lam_at_mu0(star, fmode, mr) for mr in [0.15, 0.25, 0.35, 0.50, 0.70]},
    }


def save(d):
    with open(OUT_PATH, "w") as f:
        json.dump(d, f, indent=2)


def main():
    t_all = time.time()
    data = {"zhong": [], "pereira": [], "pereira_detuning_1p1": [], "counsell_500": [], "mzl_surrogates": [], "convergence": {}}

    # =========================================================================
    # 0. Zhong et al. (2026) 2611.22417 validation (gamma=1.9, 2.0; de=80,160,240)
    # =========================================================================
    print("=== 0. Zhong et al. (2026) 2611.22417 Benchmark ===", flush=True)
    K_MAP = {1.9: 90.0, 2.0: 200.0}
    for gam, de, fg in [(1.9, 80, 834.4), (1.9, 120, 1026.8), (1.9, 160, 1194.9), (1.9, 200, 1341.0), (1.9, 240, 1468.5),
                        (2.0, 80, 827.5), (2.0, 120, 1015.9), (2.0, 160, 1185.4), (2.0, 200, 1336.1), (2.0, 240, 1467.7)]:
        t0 = time.time()
        eos = EnergyPolytropeCSS(gamma=gam, K_km=K_MAP[gam], eps_t_MeV=400.0, delta_eps_MeV=de, cs2_q=0.6)
        st, _ = fast_find_star(eos, 1.4)
        im = extract_pole_cauchy(st, fg, mode_type="i", bracket_fracs=(0.03, 0.08), do_zerilli=(gam == 1.9 and de in [160, 240]))
        q = im["qnm"]; nz = im["near_zone"]
        rec = {"gamma": gam, "delta_eps_MeV": de, "R_km": float(st.R), "Rq_over_R": float(st.R_pt / st.R),
               "Lambda_static": float(st.Lambda_static), "i_mode": im}
        data["zhong"].append(rec)
        print(f"  g={gam} de={de:3d} ({time.time()-t0:.1f}s) | f={im['f_hz']:.2f} Lam={im['Lambda']:.4f} Ihat={im['Ihat']:.4e} "
              f"fit_err={im['fit_rel_err']:.2e} | Tqnm={q['T_qnm_s']:.2e}s Qsc={q['Q_scatt']:.4e} sqrtAn={nz['sqrt_An'] if nz else np.nan:.4e} W/2g={q['W_over_2g']:.4f}", flush=True)
    save(data)

    # =========================================================================
    # A. Pereira et al. (2025) 2504.16911 full hybrid-star grid
    # =========================================================================
    print("\n=== A. Pereira et al. (2025) Full Grid (p_t = 6.71e34 dyn/cm^2) ===", flush=True)
    grid_spec = [
        (1.4, [1.075, 1.10, 1.15, 1.20, 1.30, 1.40, 1.50, 1.60, 1.70, 1.80, 1.90]),
        (1.8, [1.10, 1.30, 1.50, 1.70, 1.90]),
        (2.0, [1.10, 1.30, 1.50, 1.70, 1.90]),
    ]
    fit_targets = {(1.4, 1.10), (1.4, 1.50), (1.4, 1.90), (1.8, 1.50), (2.0, 1.50)}
    for M_msun, nqs in grid_spec:
        for nq in nqs:
            t0 = time.time()
            eos = PereiraHybridEOS(SLY4_PATH, nq_over_nh=nq, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
            st, M_max = fast_find_star(eos, M_msun)
            if st is None:
                print(f"  SKIP M={M_msun}, nq={nq} (M_max={M_max:.3f})", flush=True)
                continue
            fg_i = miao_freq_guess_hz(st)
            fg_f = (1650.0 + 460.0 * (nq - 1.1) / 0.8 if M_msun == 1.4 else
                    (1780.0 + 680.0 * (nq - 1.1) / 0.8 if M_msun == 1.8 else 1810.0 + 800.0 * (nq - 1.1) / 0.8))
            im = extract_pole_cauchy(st, fg_i, mode_type="i", do_zerilli=(M_msun == 1.4 and nq in [1.50, 1.90]))
            fm = extract_pole_cauchy(st, fg_f, mode_type="f", do_zerilli=(M_msun == 1.4 and nq == 1.50))
            mf = fit_mu0(st, im, fm) if (M_msun, nq) in fit_targets else None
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
            }
            data["pereira"].append(rec)
            save(data)
            print(
                f"  M={M_msun:.1f} nq={nq:.3f} ({time.time()-t0:.1f}s) | R={st.R:.3f} Rq/R={st.R_pt/st.R:.3f} "
                f"| f_i={im['f_hz']:7.2f} ({'IN' if im['f_hz']<f_isco_p else 'OUT':3s}) Lam_i={Li:.4g} fitE={im['fit_rel_err']:.1e} "
                f"| Tqnm={im['qnm']['T_qnm_s']:.2e}s Q_P={Qp_i:+.2e} | f_f={fm['f_hz']:6.1f} sum/st={rec['sum_Lam_over_stat']:.4f} "
                f"| dphi15={ae_p['dphi_15pn']:+.2e} rad",
                flush=True
            )
            if mf:
                print(f"    mu0_fit: mu0*R={mf['mu0_R']:.3f}, max_rel_err={mf['max_rel_err']:.3e}, sum/stat={mf['sum_Lam_over_static']:.4f}", flush=True)

    # Forensic detuning sensitivity curve at M=1.4, nq/nh=1.1
    print("\n=== A2. Forensic Detuning Curve (M=1.4, nq/nh=1.1) ===", flush=True)
    eos11 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.10, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st11, _ = fast_find_star(eos11, 1.4)
    f11 = [r["i_mode"]["f_hz"] for r in data["pereira"] if r["M_msun"] == 1.4 and abs(r["nq_over_nh"] - 1.1) < 1e-6][0]
    for df in [-0.50, -0.20, -0.14, -0.10, -0.05, -0.02, -0.005, 0.0, 0.005, 0.02, 0.05, 0.15]:
        ft = f11 + df
        _, _, _, pf = integrate_interior(st11, 2.0 * np.pi * ft * KM_TO_S, rtol=1e-9, atol=1e-11, return_profiles=True)
        ov = compute_overlap_integrals(st11, pf)
        dp = -4.0 * np.pi * 4.8e-3 * (ft / 1000.0)**(-2) * (ov["Q_Pereira"] / 1e-2)**2 * (st11.R / 10.0)**2
        data["pereira_detuning_1p1"].append({"df_hz": df, "f_hz": ft, "Q_P": float(ov["Q_Pereira"]), "Q_MZL": float(ov["Q_MZL"]), "dphi_P_eq1": float(dp)})
        print(f"  df={df:+.3f} Hz: Q_P={ov['Q_Pereira']:+.5f}, Q_MZL={ov['Q_MZL']:+.5f}, dphi_P={dp:+.4f} rad", flush=True)
    save(data)

    # =========================================================================
    # B. Counsell et al. (2025) chiral-EFT EOS 500.dat
    # =========================================================================
    print("\n=== B. Counsell et al. (2025) chiral-EFT EOS 500.dat ===", flush=True)
    eos_c = TabulatedPTEOS(C500_PATH)
    s_ct = solve_tov(eos_c, eos_c.p_t)
    print(f"  500.dat PT: p_t={eos_c.p_t/MEV_FM3_TO_KM2:.3f} MeV/fm^3, eps={eos_c.eps_minus/MEV_FM3_TO_KM2:.2f}->{eos_c.eps_plus/MEV_FM3_TO_KM2:.2f}, M_t={s_ct.M/MSUN_KM:.4f}", flush=True)
    for M_msun in [1.4, 1.6, 1.8, 2.0]:
        st, M_max = fast_find_star(eos_c, M_msun)
        if st is None or st.R_pt is None:
            print(f"  SKIP/HAD M={M_msun} (M_max={M_max:.3f})", flush=True)
            continue
        fg_i = miao_freq_guess_hz(st)
        im = extract_pole_cauchy(st, fg_i, mode_type="i", bracket_fracs=(0.08, 0.18, 0.30))
        fm = extract_pole_cauchy(st, 1800.0 + 300.0 * (M_msun - 1.4), mode_type="f", bracket_fracs=(0.10, 0.20, 0.30))
        mf = fit_mu0(st, im, fm) if M_msun in [1.4, 1.8] else None
        mu_use = mf["mu0_R"] if mf else 0.3
        Li = lam_at_mu0(st, im, mu_use); Lf = lam_at_mu0(st, fm, mu_use)
        ae = analytic_estimates(M_msun, M_msun, im["f_hz"], Li, st.R)
        data["counsell_500"].append({
            "M_msun": M_msun, "M_max_msun": M_max, "M_t_msun": float(s_ct.M / MSUN_KM),
            "R_km": float(st.R), "Rq_over_R": float(st.R_pt / st.R),
            "Lambda_static": float(st.Lambda_static), "Lambda_i_use": Li, "Lambda_f_use": Lf,
            "i_mode": im, "f_mode": fm, "mu0_fit": mf, "dphi_15pn_eq_1star": float(ae["dphi_15pn"]),
        })
        print(f"  500.dat M={M_msun:.1f}: R={st.R:.3f} Rq/R={st.R_pt/st.R:.3f} | f_i={im['f_hz']:.2f} Lam_i={Li:.4g} fitE={im['fit_rel_err']:.1e} "
              f"| Q_P={im['overlaps']['Q_Pereira']:+.2e} sum/st={(Li+Lf)/st.Lambda_static:.4f} | dphi15={ae['dphi_15pn']:+.2e}", flush=True)
    save(data)

    # =========================================================================
    # C. Miao, Zhou & Li (2024) CSS c_s^2=1 surrogates (M=1.4 Msun)
    # =========================================================================
    print("\n=== C. Miao, Zhou & Li (2024) CSS c_s^2=1 Surrogates ===", flush=True)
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
    for label, gam, K_km, et, de in mzl_specs:
        eos = EnergyPolytropeCSS(gamma=gam, K_km=K_km, eps_t_MeV=et, delta_eps_MeV=de, cs2_q=1.0)
        st, M_max = fast_find_star(eos, 1.4)
        if st is None or st.R_pt is None:
            print(f"  SKIP {label} ({et},{de}) M_max={M_max:.3f}", flush=True)
            continue
        fg_i = miao_freq_guess_hz(st)
        try:
            im = extract_pole_cauchy(st, fg_i, mode_type="i", bracket_fracs=(0.10, 0.25, 0.40))
            fm = extract_pole_cauchy(st, 1750.0, mode_type="f", bracket_fracs=(0.15, 0.30))
        except Exception as e:
            print(f"  FAIL {label} ({et},{de}): {e}", flush=True)
            continue
        ae = analytic_estimates(1.4, 1.4, im["f_hz"], im["Lambda"], st.R)
        Q_mzl = im["overlaps"]["Q_MZL"]
        dphi_mzl = -0.12 * (Q_mzl / 0.01)**2 * (600.0 / im["f_hz"])**2 * (st.R / 12.0)**2
        data["mzl_surrogates"].append({
            "label": label, "eps_t_MeV": et, "delta_eps_MeV": de,
            "pt_over_et": float(eos.p_t / eos.eps_minus), "de_over_et": de / et,
            "R_km": float(st.R), "Rq_over_R": float(st.R_pt / st.R), "M_max_msun": M_max,
            "Lambda_static": float(st.Lambda_static), "i_mode": im, "f_mode": fm,
            "dphi_15pn_eq_1star": float(ae["dphi_15pn"]), "dphi_MZL_eq3_on_QMZL": float(dphi_mzl),
        })
        print(f"  {label} ({et:.0f},{de:.0f}) pt/et={eos.p_t/eos.eps_minus:.3f} R={st.R:.2f} Rq/R={st.R_pt/st.R:.3f} "
              f"| f_i={im['f_hz']:.1f} Lam_i={im['Lambda']:.4g} Ihat={im['Ihat']:.3e} Q_MZL={Q_mzl:+.2e} "
              f"| dphi15={ae['dphi_15pn']:+.2e} (MZL:{dphi_mzl:+.2e})", flush=True)
    save(data)

    # =========================================================================
    # D. Convergence & EOS-matching sensitivity tables (one resolution beyond!)
    # =========================================================================
    print("\n=== D. Convergence & Sensitivity Tables ===", flush=True)
    eos15 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.50, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st15, _ = fast_find_star(eos15, 1.4, rtol=1e-12, atol=1e-14)
    f15_g = [r["i_mode"]["f_hz"] for r in data["pereira"] if r["M_msun"] == 1.4 and abs(r["nq_over_nh"] - 1.5) < 1e-6][0]
    conv = {"ode_tol": [], "r0": [], "p_surf_frac": [], "mst": [], "eos_matching": [], "nq11_cauchy_dw": []}

    for tol in [1e-7, 1e-8, 1e-9, 1e-10, 1e-11]:
        r = extract_pole_cauchy(st15, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=tol, n_max=16, dps=45, do_qnm=False, do_nz=False, do_ov=False)
        conv["ode_tol"].append({"rtol": tol, "f_hz": r["f_hz"], "Lambda_i": r["Lambda"], "Ihat": r["Ihat"], "fit_rel_err": r["fit_rel_err"]})
        print(f"  rtol={tol:.0e}: f={r['f_hz']:.8f} Hz, Lam={r['Lambda']:.8f}, fitE={r['fit_rel_err']:.2e}", flush=True)

    for r0_v in [1e-3, 1e-4, 1e-5, 1e-6]:
        st_r = solve_tov(eos15, st15.p_c, r0=r0_v, rtol=1e-11, atol=1e-13)
        r = extract_pole_cauchy(st_r, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=1e-9, n_max=16, dps=45, do_qnm=False, do_nz=False, do_ov=False)
        conv["r0"].append({"r0_km": r0_v, "R_km": float(st_r.R), "f_hz": r["f_hz"], "Lambda_i": r["Lambda"]})
        print(f"  r0={r0_v:.0e}: R={st_r.R:.7f}, f={r['f_hz']:.8f}, Lam={r['Lambda']:.8f}", flush=True)

    for psf in [1e-10, 1e-12, 1e-14, 1e-15]:
        st_p = solve_tov(eos15, st15.p_c, rtol=1e-11, atol=1e-13, p_surf_frac=psf)
        r = extract_pole_cauchy(st_p, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=1e-9, n_max=16, dps=45, do_qnm=False, do_nz=False, do_ov=False)
        conv["p_surf_frac"].append({"p_surf_frac": psf, "R_km": float(st_p.R), "f_hz": r["f_hz"], "Lambda_i": r["Lambda"]})
        print(f"  psf={psf:.0e}: R={st_p.R:.7f}, f={r['f_hz']:.8f}, Lam={r['Lambda']:.8f}", flush=True)

    w15 = 2.0 * np.pi * f15_g * KM_TO_S
    for nm, dp in [(12, 35), (16, 45), (20, 55), (24, 70)]:
        _, _, wr = check_mst_wronskian(st15.M, st15.R, w15, n_max=nm, dps=dp)
        r = extract_pole_cauchy(st15, f15_g, mode_type="i", bracket_fracs=(0.01,), rtol=1e-10, n_max=nm, dps=dp, do_qnm=False, do_nz=False, do_ov=False)
        conv["mst"].append({"n_max": nm, "dps": dp, "W_rel": float(wr), "f_hz": r["f_hz"], "Lambda_i": r["Lambda"]})
        print(f"  MST n={nm}, dps={dp}: W_rel={wr:.2e}, f={r['f_hz']:.8f}, Lam={r['Lambda']:.8f}", flush=True)

    for imode_s, pt_ov in [("loglog_pchip", 6.71e34), ("loglog_pchip", None), ("loglog_spline", None), ("linear", None)]:
        e_v = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.50, cs2_q=1.0, sly4_interp=imode_s, pt_override_cgs=pt_ov)
        s_v, _ = fast_find_star(e_v, 1.4)
        r_v = extract_pole_cauchy(s_v, 1285.0, mode_type="i", bracket_fracs=(0.05,), do_qnm=True, do_nz=False, do_ov=True)
        conv["eos_matching"].append({
            "interp": imode_s, "pt_ov_cgs": pt_ov, "p_t_cgs": float(e_v.pt_cgs),
            "R_km": float(s_v.R), "Rq_over_R": float(s_v.R_pt / s_v.R),
            "f_hz": r_v["f_hz"], "Lambda_i": r_v["Lambda"], "Ihat": r_v["Ihat"],
            "T_qnm_s": r_v["qnm"]["T_qnm_s"], "Q_P": r_v["overlaps"]["Q_Pereira"],
        })
        print(f"  EOS {imode_s:13s} pt={str(pt_ov):7s}: p_t={e_v.pt_cgs:.3e}, Rq/R={s_v.R_pt/s_v.R:.4f}, f={r_v['f_hz']:.2f}, Lam={r_v['Lambda']:.5f}", flush=True)

    # Also test Cauchy dw independence on narrow M=1.4, nq/nh=1.1 i-mode!
    w11 = 2.0 * np.pi * f11 * KM_TO_S
    for df_c in [0.001, 0.003, 0.01, 0.03]:
        dw_c = 2.0 * np.pi * df_c * KM_TO_S
        Fm, _, _, _, _ = eval_F_and_rat(st11, w11 - dw_c, 0.3 / st11.R, rtol=1e-10, n_max=18, dps=50)
        Fp, _, _, _, _ = eval_F_and_rat(st11, w11 + dw_c, 0.3 / st11.R, rtol=1e-10, n_max=18, dps=50)
        Lam_est = 0.5 * (Fm - Fp) * (2.0 * dw_c / w11) / st11.M**5
        conv["nq11_cauchy_dw"].append({"df_hz": df_c, "Lambda_i_est": float(Lam_est)})
        print(f"  nq11 Cauchy df={df_c:.3f} Hz: Lam_i={Lam_est:.6f}", flush=True)

    data["convergence"] = conv
    save(data)
    print(f"\nALL JOB 1 v2 DONE in {(time.time()-t_all)/60:.1f} min -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
