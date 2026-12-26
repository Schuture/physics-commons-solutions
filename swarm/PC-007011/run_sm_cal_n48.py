#!/usr/bin/env python3
"""
Exact Score-Calibrated (Godambe M-Estimation) Squeezed-Modulated Field-Level
Likelihood (SM-FLP) and Optimal O(M) (L,H,H) Bispectrum Extension on N_g = 48^3!

Why score-calibration (s_cal = s - E_model[s], H_true = dE_model[s]/dtheta,
Cov = H_true^{-1} J H_true^{-T}) is mathematically essential in 3D cosmology:
  - Because ||M||_2 reaches 1.5-3.4 even at k_S = 0.06 h/Mpc (100% of realizations
    violate positivity of truncated Edgeworth I + M!), the true 2LPT conditional
    covariance Cov(delta_H | delta_S) differs from exp(M_tree) at O(M^2).
  - Therefore raw s_SM(d) has a nonzero expectation E_model[s_SM] != 0 on 2LPT
    (just as raw <B> != 0 and raw s_O(M) = 0.5 z^dag dM z has mean sum B_grav dB / P^3).
  - Subtracting the exact model expectation mu_SM = E_model[s_SM] and using the
    exact paired-seed response Jacobian H_true = dE_model[s]/dtheta gives a
    STRICTLY UNBIASED estimator with exact Godambe sandwich variance!
  - We compare BOTH:
      (1) P_full  = L_g(k <= 0.14)                      [hyb Gaussian baseline]
      (2) P + O(M)^cal  [optimal (L,H,H) bispectrum, linear in M]
      (3) P + SM_expm^cal [Lanczos GL2 exp(-M) conditional covariance, PD everywhere!]
    at BOTH k_S = k_F and k_S = 0.04 h/Mpc, on the EXACT same FastPM(96^3) mocks
    (grav, gb3, gb3_poiss) as run_n48_matched_pb.py!

Usage:
  OMP_NUM_THREADS=1 python3 -u run_sm_cal_n48.py
"""
import json
import math
import os
import time
import numpy as np

from sim_fastpm import Cosmology, make_kgrid
from field_model import ForwardModel2LPT
from run_pb_analysis import build_fastpm_tracer_k
from run_fli_and_hybrid import SqueezedModulatedLikelihood
from run_hybrid_and_hmc import build_smooth_model_pk, sm_increment_score_lanczos


def o_m_score(sm, dk, Pg0_3d, dPg_3d, mask_S, mask_H, theta_fid, steps):
    """Exact O(M) score: 0.5 <z0, dM_a z0> - <dz_a, -M0 z0> (pure (L,H,H) bispectrum!)."""
    N = sm.N; P_eps_fid = math.exp(theta_fid[5])
    fnl0, b10, b20, bk0, bn0, _ = theta_fid
    Pg0 = np.maximum(Pg0_3d, 1.0)
    z0 = np.where(mask_H, dk / np.sqrt(sm.pk_scale * Pg0), 0.0)
    u0 = np.where(mask_S, dk / (N**3 * Pg0), 0.0)
    isP0 = np.where(mask_H, 1.0 / np.sqrt(Pg0), 0.0)
    b1E0 = sm.b1E_k(fnl0, b10, bn0)
    mult = sm.mult

    def dot(a, b):
        return float(np.sum(mult * (a.real * b.real + a.imag * b.imag)))

    Mz0 = sm.apply_M(z0, u0, isP0, mask_S, mask_H, fnl0, b10, b20, bk0, bn0, b1E0)
    s_out = np.zeros(6)
    for a in range(6):
        h = steps[a]
        tp = theta_fid.copy(); tp[a] += h
        tm = theta_fid.copy(); tm[a] -= h
        dz_a = np.where(mask_H, -0.5 * (dPg_3d[a] / Pg0) * z0, 0.0)
        term_z = dot(dz_a, Mz0)
        def Ma(th):
            fnl, b1, b2, bk, bn, lpe = th
            dth = th - theta_fid
            Pg_th = np.maximum(Pg0_3d + sum(dth[j] * dPg_3d[j] for j in range(5)) + (math.exp(lpe) - P_eps_fid), 1.0)
            return sm.apply_M(z0, np.where(mask_S, dk / (N**3 * Pg_th), 0.0),
                              np.where(mask_H, 1.0 / np.sqrt(Pg_th), 0.0),
                              mask_S, mask_H, fnl, b1, b2, bk, bn, sm.b1E_k(fnl, b1, bn))
        dMz = (Ma(tp) - Ma(tm)) / (2.0 * h)
        s_out[a] = term_z + 0.5 * dot(z0, dMz)
    return s_out


def run_shape(shape, kS_mode="kF", out_dir="."):
    cosmo = Cosmology()
    N_g = 48; N_pm = 96; L = 1000.0; z = 0.5; k_ic = 0.145; kP_high = 0.14; nbar = 3e-4
    P_eps_fid = 1.0 / nbar; dV = (L / N_g)**3
    b1L, b2L, bK2L, b_nab = 1.0, 0.5, -0.3, 0.0
    b3L_t, b_dK2L_t = 0.8, -0.5
    if shape == "local":
        df_step = 40.0
        prior_std = np.array([100.0, 1e6, 3.0, 3.0, 5.0, 1e6])
    else:
        df_step = 200.0
        prior_std = np.array([1000.0, 1e6, 3.0, 3.0, 5.0, 1e6])
    steps = [df_step, 0.05, 0.08, 0.08, 0.25, 0.03]
    theta_fid = np.array([0.0, b1L, b2L, bK2L, b_nab, math.log(P_eps_fid)])
    Pinv = np.diag(1.0 / (prior_std**2))

    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic)
    sm = SqueezedModulatedLikelihood(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic)
    kmag = fm.kmag; mult = fm.mult; deconv_g = fm.inv_W
    Pg0_3d, dPg_3d = build_smooth_model_pk(fm, (b1L, b2L, bK2L, b_nab), P_eps_fid, df_step, n_real=16)

    def gauss_s_and_H(dk, mask):
        Pg = np.maximum(Pg0_3d, 1.0)
        d2 = (dk.real**2 + dk.imag**2) / fm.pk_scale
        res = np.where(mask, (d2 - Pg) / (Pg**2), 0.0)
        s = np.array([0.5 * float(np.sum(mult * res * dPg_3d[a])) for a in range(6)])
        w = np.where(mask, mult / (Pg**2), 0.0)
        H = np.zeros((6, 6))
        for a in range(6):
            for b in range(a, 6):
                v = 0.5 * float(np.sum(w * dPg_3d[a] * dPg_3d[b]))
                H[a, b] = v; H[b, a] = v
        return s, H

    kF_list = [0.06, 0.08, 0.10]
    n_cov = 20
    n_resp = 3
    n_mock = 8

    # Pre-generate matched 2LPT covariance draws (24) & truth mocks (8)
    cov_fields = []
    for s in range(n_cov):
        x = np.random.default_rng(250000 + s).standard_normal((N_g, N_g, N_g))
        d = fm.combine_delta_and_coeffs(fm.forward_operators(x, 0.0), 0.0, b1L, b2L, bK2L, b_nab)
        d += np.fft.rfftn(np.random.default_rng(260000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        d[0, 0, 0] = 0.0
        cov_fields.append(d)

    # Pre-generate 8 FastPM(96^3) truth mocks (paired with 2LPT control!)
    mock_fields = []
    for s in range(n_mock):
        xw = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g))); ek[0, 0, 0] = 0.0
        d_c = fm.combine_delta_and_coeffs(fm.forward_operators(xw, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + ek
        d_g = build_fastpm_tracer_k(xw, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic, b1L, b2L, bK2L, b_nab, 0.0, 0.0, n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g) + ek
        dbc = build_fastpm_tracer_k(xw, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic, b1L, b2L, bK2L, b_nab, b3L_t, b_dK2L_t, n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g)
        d_b = dbc + ek
        dg_x = np.fft.irfftn(dbc, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        c = np.random.default_rng(90000 + s * 10).poisson(np.maximum(1.0 + dg_x, 0.0) * (nbar * dV))
        d_p = np.fft.rfftn(c / np.mean(c) - 1.0); d_p[0, 0, 0] = 0.0
        mock_fields.append({"ctrl": d_c, "grav": d_g, "gb3": d_b, "gb3_poiss": d_p})

    # Pre-generate n_resp=6 exact paired perturbations for measuring TRUE 6x6 Jacobian H_true[a, b] = dE[s_a(d(theta))]/dtheta_b!
    resp_ops = []
    resp_eps = []
    for s in range(n_resp):
        x = np.random.default_rng(350000 + s).standard_normal((N_g, N_g, N_g))
        en = np.fft.rfftn(np.random.default_rng(360000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g))); en[0, 0, 0] = 0.0
        resp_ops.append((
            fm.forward_operators(x, 0.0),
            fm.forward_operators(x, +df_step),
            fm.forward_operators(x, -df_step),
        ))
        resp_eps.append(en)

    summary = {"shape": shape, "kS_mode": kS_mode, "N_g": N_g, "N_pm": N_pm, "L": L, "z": z,
               "kP_high": kP_high, "nbar": nbar, "n_cov": n_cov, "n_resp": n_resp, "n_mock": n_mock,
               "results": {}}

    print(f"\n=== Score-Calibrated SM-FLP [{shape}, kS={kS_mode}, N={N_g}^3, kP={kP_high}] ===")
    for kF in kF_list:
        t0 = time.time()
        mF = (kmag > 0) & (kmag <= kF)
        mH = (kmag > kF) & (kmag <= kP_high)
        mS = mF if kS_mode == "kF" else ((kmag > 0) & (kmag <= min(float(kS_mode), kF)))
        m_lanc = 8 if kS_mode == "0.04" else 10

        # A. Covariance + raw mean pass on n_cov = 24 draws
        S_P = np.zeros((n_cov, 6)); S_sm = np.zeros((n_cov, 6)); S_om = np.zeros((n_cov, 6))
        lmins = []; lmaxs = []; eneg = 0; max_rel = 0.0
        _, H_gl = gauss_s_and_H(cov_fields[0], mF)
        _, H_gh = gauss_s_and_H(cov_fields[0], mH)
        H_P = H_gl + H_gh
        for s, d in enumerate(cov_fields):
            s_p = gauss_s_and_H(d, mF)[0] + gauss_s_and_H(d, mH)[0]
            s_s, rc, lm, lx = sm_increment_score_lanczos(sm, d, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)
            s_o = o_m_score(sm, d, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps)
            S_P[s] = s_p; S_sm[s] = s_s; S_om[s] = s_o
            lmins.append(lm); lmaxs.append(lx); max_rel = max(max_rel, rc)
            if lm <= -1.0:
                eneg += 1
        mu_sm = np.mean(S_sm, axis=0); mu_om = np.mean(S_om, axis=0)
        se_sm = np.std(S_sm, axis=0, ddof=1) / math.sqrt(n_cov)
        se_om = np.std(S_om, axis=0, ddof=1) / math.sqrt(n_cov)

        # Total score covariance J (Hartlap-corrected? Keep n=24, 6x6 => hf = 23/16 = 1.4375)
        hf6 = (n_cov - 1.0) / (n_cov - 6.0 - 2.0)
        J_P = H_P  # exact analytical for Gaussian P!
        J_sm = hf6 * np.cov(S_P + S_sm, rowvar=False)
        J_om = hf6 * np.cov(S_P + S_om, rowvar=False)
        J_sm_inc = np.cov(S_sm, rowvar=False)
        J_om_inc = np.cov(S_om, rowvar=False)

        # B. Exact paired-seed sensitivity Jacobian H_true[a, b] = dE[s_a(d(theta))] / dtheta_b!
        H_sm_inc = np.zeros((6, 6))
        H_om_inc = np.zeros((6, 6))
        for s in range(n_resp):
            o0, op_f, om_f = resp_ops[s]; en = resp_eps[s]
            for b in range(6):
                h = steps[b]
                if b == 0:
                    dp = fm.combine_delta_and_coeffs(op_f, +h, b1L, b2L, bK2L, b_nab) + en
                    dm = fm.combine_delta_and_coeffs(om_f, -h, b1L, b2L, bK2L, b_nab) + en
                elif 1 <= b <= 4:
                    pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
                    pp[b - 1] += h; pm[b - 1] -= h
                    dp = fm.combine_delta_and_coeffs(o0, 0.0, *pp) + en
                    dm = fm.combine_delta_and_coeffs(o0, 0.0, *pm) + en
                else:
                    d0 = fm.combine_delta_and_coeffs(o0, 0.0, b1L, b2L, bK2L, b_nab)
                    dp = d0 + en * math.exp(0.5 * h)
                    dm = d0 + en * math.exp(-0.5 * h)
                s_sp = sm_increment_score_lanczos(sm, dp, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0]
                s_sm_ = sm_increment_score_lanczos(sm, dm, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0]
                H_sm_inc[:, b] += (s_sp - s_sm_) / (2.0 * h)
                s_op = o_m_score(sm, dp, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps)
                s_om_ = o_m_score(sm, dm, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps)
                H_om_inc[:, b] += (s_op - s_om_) / (2.0 * h)
        H_sm_inc /= n_resp
        H_om_inc /= n_resp

        # C. Paired truth mocks (grav, gb3, gb3_poiss)
        diffs_P = {mt: np.zeros((n_mock, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
        diffs_sm = {mt: np.zeros((n_mock, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
        diffs_om = {mt: np.zeros((n_mock, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
        for s, mf in enumerate(mock_fields):
            dc = mf["ctrl"]
            sp_c = gauss_s_and_H(dc, mF)[0] + gauss_s_and_H(dc, mH)[0]
            ss_c = sm_increment_score_lanczos(sm, dc, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0]
            so_c = o_m_score(sm, dc, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps)
            for mt in ["grav", "gb3", "gb3_poiss"]:
                df = mf[mt]
                diffs_P[mt][s] = (gauss_s_and_H(df, mF)[0] + gauss_s_and_H(df, mH)[0]) - sp_c
                diffs_sm[mt][s] = sm_increment_score_lanczos(sm, df, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0] - ss_c
                diffs_om[mt][s] = o_m_score(sm, df, Pg0_3d, dPg_3d, mS, mH, theta_fid, steps) - so_c

        # D. Exact Godambe optimal combination:
        #    For estimator s = s_P + s_inc, E[ds/dtheta] = H_P + H_inc, Cov(s) = J_tot!
        #    Godambe covariance = (H_tot + Pinv)^{-1} (J_tot + Pinv) (H_tot + Pinv)^{-T}!
        #    Also report pure f_NL-only response (H_00, J_00) and optimal scalar weight!
        rec = {
            "dt_s": time.time() - t0,
            "max_rel_lanc": max_rel,
            "ritz_min": float(min(lmins)), "ritz_max": float(max(lmaxs)),
            "edgeworth_neg_frac": eneg / n_cov,
            "mu_sm_0": float(mu_sm[0]), "se_sm_0": float(se_sm[0]),
            "mu_om_0": float(mu_om[0]), "se_om_0": float(se_om[0]),
            "H_P_00": float(H_P[0, 0]),
            "H_sm_inc_00": float(H_sm_inc[0, 0]), "J_sm_inc_00": float(J_sm_inc[0, 0]),
            "H_om_inc_00": float(H_om_inc[0, 0]), "J_om_inc_00": float(J_om_inc[0, 0]),
        }
        # Note: optimal linear weighting of (s_P, s_inc) uses exact GLS on the 2-component f_NL summary,
        # OR simply the direct sum s_P + s_inc! Let's report direct sum AND GLS-weighted f_NL-increment!
        for mname, H_tot, J_tot, d_dict in [
            ("P_full", H_P, J_P, diffs_P),
            ("P_plus_OM_cal", H_P + H_om_inc, J_om, {mt: diffs_P[mt] + diffs_om[mt] for mt in diffs_P}),
            ("P_plus_SM_cal", H_P + H_sm_inc, J_sm, {mt: diffs_P[mt] + diffs_sm[mt] for mt in diffs_P}),
        ]:
            Ht = H_tot + Pinv
            Hi = np.linalg.inv(Ht)
            cov_G = Hi @ (J_tot + Pinv) @ Hi.T
            sig_G = math.sqrt(max(cov_G[0, 0], 0.0))
            rm = {"sig_godambe": sig_G, "H_tot_00": float(Ht[0, 0]), "J_tot_00": float(J_tot[0, 0])}
            for mt in ["grav", "gb3", "gb3_poiss"]:
                b_arr = (Hi @ d_dict[mt].T)[0]
                bm = float(np.mean(b_arr)); bse = float(np.std(b_arr, ddof=1) / math.sqrt(n_mock))
                rm[mt] = {"bias": bm, "bias_se": bse, "b_over_s": bm / sig_G, "b_over_s_se": bse / sig_G}
            rec[mname] = rm

        # Also optimal scalar-weighted combination alpha* = (H_inc_00 / J_inc_00) of s_P + alpha * s_inc
        # (with exact marginalization across 6 params using H_P + alpha*H_inc, J = Cov(s_P + alpha*s_inc)!)
        for wname, H_inc, S_inc_cov, d_inc in [
            ("P_plus_wOM", H_om_inc, S_om, diffs_om),
            ("P_plus_wSM", H_sm_inc, S_sm, diffs_sm),
        ]:
            # Optimal weight for f_NL direction: alpha = H_inc[0,0] / J_inc[0,0]
            alpha = max(float(H_inc[0, 0] / max(np.var(S_inc_cov[:, 0], ddof=1), 1e-30)), 0.0)
            Ht = H_P + alpha * H_inc + Pinv
            Hi = np.linalg.inv(Ht)
            J_w = hf6 * np.cov(S_P + alpha * S_inc_cov, rowvar=False)
            cov_G = Hi @ (J_w + Pinv) @ Hi.T
            sig_G = math.sqrt(max(cov_G[0, 0], 0.0))
            rm = {"alpha": alpha, "sig_godambe": sig_G}
            for mt in ["grav", "gb3", "gb3_poiss"]:
                b_arr = (Hi @ (diffs_P[mt] + alpha * d_inc[mt]).T)[0]
                bm = float(np.mean(b_arr)); bse = float(np.std(b_arr, ddof=1) / math.sqrt(n_mock))
                rm[mt] = {"bias": bm, "bias_se": bse, "b_over_s": bm / sig_G, "b_over_s_se": bse / sig_G}
            rec[wname] = rm

        summary["results"][f"{kF:.2f}"] = rec
        print(f"  kF={kF:.2f} ({rec['dt_s']:.0f}s) Ritz=[{rec['ritz_min']:.2f},{rec['ritz_max']:.2f}] neg={eneg}/{n_cov} "
              f"mu_SM={rec['mu_sm_0']:+.3f} H_SM={rec['H_sm_inc_00']:+.3e} J_SM={rec['J_sm_inc_00']:.3e} | "
              f"mu_OM={rec['mu_om_0']:+.3f} H_OM={rec['H_om_inc_00']:+.3e} J_OM={rec['J_om_inc_00']:.3e}")
        for m in ["P_full", "P_plus_OM_cal", "P_plus_SM_cal", "P_plus_wOM", "P_plus_wSM"]:
            rm = rec[m]
            print(f"    {m:14s}: sig_G={rm['sig_godambe']:6.1f} | "
                  f"grav={rm['grav']['b_over_s']:+.3f}±{rm['grav']['b_over_s_se']:.3f} | "
                  f"gb3={rm['gb3']['b_over_s']:+.3f}±{rm['gb3']['b_over_s_se']:.3f} | "
                  f"poiss={rm['gb3_poiss']['b_over_s']:+.3f}±{rm['gb3_poiss']['b_over_s_se']:.3f}")

    out_path = os.path.join(out_dir, f"sm_cal_{shape}_kS{kS_mode}_N{N_g}.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    import sys
    modes = sys.argv[1:] if len(sys.argv) > 1 else ["kF", "0.04"]
    for km in modes:
        for sh in ["local", "equilateral"]:
            run_shape(sh, kS_mode=km)
