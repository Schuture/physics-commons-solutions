#!/usr/bin/env python3
"""
Fast, sign-verified, score-calibrated (L,H,H) Correlator-Organized Likelihood
benchmark on N_g = 48^3 (L = 1000 Mpc/h, z = 0.5, kP_high = 0.14, k_ic = 0.145).

Fixes the double-counted dP_g(k_L)/df_NL term from run_sm_cal_n48.py by holding
P_g fixed at theta_fid inside the conditional modulation increment (so dM/df_NL
cleanly isolates the (L,H,H) bispectrum & conditional-variance response while
L_g = L_g(k <= 0.14) carries the full P_g(theta) Fisher information!).

Compares:
  1. P_full:        L_g(k <= 0.14)  [hyb-FLP Gaussian baseline]
  2. P + O(M)^cal:  exact O(M) optimal (L,H,H) bispectrum score (0.5 z^dag dM z - mu)
  3. P + SM_expm:   exact Lanczos GL2 exp(-M) conditional covariance (globally PD!)
                    evaluated at kS = 0.04 and kS = kF = 0.06, 0.08, 0.10.
All using exact paired-seed response Jacobian H = +dE[s(d(theta))]/dtheta and
exact Godambe sandwich covariance H^{-1} J H^{-1} (with Hartlap factor on J)!
"""
import json
import math
import os
import time
import numpy as np

from sim_fastpm import Cosmology
from field_model import ForwardModel2LPT
from run_pb_analysis import build_fastpm_tracer_k
from run_fli_and_hybrid import SqueezedModulatedLikelihood
from run_hybrid_and_hmc import build_smooth_model_pk, sm_increment_score_lanczos


def o_m_pure_score(sm, dk, Pg0_3d, mask_S, mask_H, theta_fid, steps):
    """Pure O(M) score 0.5 <z0, (dM_a) z0> with fixed P_g = Pg0_3d (no dP_g cancellation!)."""
    N = sm.N; fnl0, b10, b20, bk0, bn0, _ = theta_fid
    Pg0 = np.maximum(Pg0_3d, 1.0)
    z0 = np.where(mask_H, dk / np.sqrt(sm.pk_scale * Pg0), 0.0)
    u0 = np.where(mask_S, dk / (N**3 * Pg0), 0.0)
    isP0 = np.where(mask_H, 1.0 / np.sqrt(Pg0), 0.0)
    mult = sm.mult

    def dot(a, b):
        return float(np.sum(mult * (a.real * b.real + a.imag * b.imag)))

    s_out = np.zeros(6)
    # Index 5 (ln_Peps) does not enter M at fixed Pg0
    for a in range(5):
        h = steps[a]
        tp = theta_fid.copy(); tp[a] += h
        tm = theta_fid.copy(); tm[a] -= h
        mp = sm.apply_M(z0, u0, isP0, mask_S, mask_H, tp[0], tp[1], tp[2], tp[3], tp[4], sm.b1E_k(tp[0], tp[1], tp[4]))
        mm = sm.apply_M(z0, u0, isP0, mask_S, mask_H, tm[0], tm[1], tm[2], tm[3], tm[4], sm.b1E_k(tm[0], tm[1], tm[4]))
        s_out[a] = 0.5 * dot(z0, (mp - mm) / (2.0 * h))
    return s_out


def run_shape(shape, out_dir="."):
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
    dPg_zero = np.zeros_like(dPg_3d)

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

    # Generate reusable pools ONCE (fast!)
    n_cov = 32; n_resp = 8; n_mock = 12
    cov_fields = []
    for s in range(n_cov):
        x = np.random.default_rng(250000 + s).standard_normal((N_g, N_g, N_g))
        d = fm.combine_delta_and_coeffs(fm.forward_operators(x, 0.0), 0.0, b1L, b2L, bK2L, b_nab)
        d += np.fft.rfftn(np.random.default_rng(260000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        d[0, 0, 0] = 0.0; cov_fields.append(d)

    mock_fields = []
    for s in range(n_mock):
        xw = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g))); ek[0, 0, 0] = 0.0
        dc = fm.combine_delta_and_coeffs(fm.forward_operators(xw, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + ek
        dg = build_fastpm_tracer_k(xw, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic, b1L, b2L, bK2L, b_nab, 0.0, 0.0, n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g) + ek
        dbc = build_fastpm_tracer_k(xw, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic, b1L, b2L, bK2L, b_nab, b3L_t, b_dK2L_t, n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g)
        db = dbc + ek
        dg_x = np.fft.irfftn(dbc, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        c = np.random.default_rng(90000 + s * 10).poisson(np.maximum(1.0 + dg_x, 0.0) * (nbar * dV))
        dp = np.fft.rfftn(c / np.mean(c) - 1.0); dp[0, 0, 0] = 0.0
        mock_fields.append({"ctrl": dc, "grav": dg, "gb3": db, "gb3_poiss": dp})

    resp_data = []
    for s in range(n_resp):
        x = np.random.default_rng(350000 + s).standard_normal((N_g, N_g, N_g))
        en = np.fft.rfftn(np.random.default_rng(360000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g))); en[0, 0, 0] = 0.0
        resp_data.append((fm.forward_operators(x, 0.0), fm.forward_operators(x, +df_step), fm.forward_operators(x, -df_step), en))

    out = {"shape": shape, "N_g": N_g, "N_pm": N_pm, "L": L, "z": z, "kP_high": kP_high,
           "nbar": nbar, "n_cov": n_cov, "n_resp": n_resp, "n_mock": n_mock, "configs": {}}

    print(f"\n=== Clean Pure-(L,H,H) O(M) & Lanczos SM-FLP [{shape}, N=48^3, kP=0.14] ===")
    # Run O(M) on 4 configs: (kF=0.06,kS=0.04), (0.06,0.06), (0.08,0.08), (0.10,0.10)
    # Plus Lanczos SM_expm (dPg_zero) on (kF=0.06, kS=0.04) and (0.06, 0.06) [n_cov=20, n_resp=4, n_mock=8]!
    for kF, kS, do_expm in [(0.06, 0.04, True), (0.06, 0.06, True), (0.08, 0.08, False), (0.10, 0.10, False)]:
        t0 = time.time()
        mF = (kmag > 0) & (kmag <= kF)
        mH = (kmag > kF) & (kmag <= kP_high)
        mS = (kmag > 0) & (kmag <= kS)
        _, H_P = gauss_s_and_H(cov_fields[0], mF | mH)
        S_P = np.array([gauss_s_and_H(d, mF | mH)[0] for d in cov_fields])
        S_om = np.array([o_m_pure_score(sm, d, Pg0_3d, mS, mH, theta_fid, steps) for d in cov_fields])
        hf6 = (n_cov - 1.0) / (n_cov - 6.0 - 2.0)

        # Full 6x6 Jacobian H_om = +dE[s_om(d(theta))]/dtheta
        H_om = np.zeros((6, 6))
        for (o0, opf, omf, en) in resp_data:
            for b in range(6):
                h = steps[b]
                if b == 0:
                    dp = fm.combine_delta_and_coeffs(opf, +h, b1L, b2L, bK2L, b_nab) + en
                    dm = fm.combine_delta_and_coeffs(omf, -h, b1L, b2L, bK2L, b_nab) + en
                elif 1 <= b <= 4:
                    pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
                    pp[b - 1] += h; pm[b - 1] -= h
                    dp = fm.combine_delta_and_coeffs(o0, 0.0, *pp) + en
                    dm = fm.combine_delta_and_coeffs(o0, 0.0, *pm) + en
                else:
                    d0 = fm.combine_delta_and_coeffs(o0, 0.0, b1L, b2L, bK2L, b_nab)
                    dp = d0 + en * math.exp(0.5 * h); dm = d0 + en * math.exp(-0.5 * h)
                H_om[:, b] += (o_m_pure_score(sm, dp, Pg0_3d, mS, mH, theta_fid, steps)
                               - o_m_pure_score(sm, dm, Pg0_3d, mS, mH, theta_fid, steps)) / (2.0 * h)
        H_om /= n_resp

        # Paired truth diffs for P_full and O(M)
        dP = {mt: np.zeros((n_mock, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
        dOM = {mt: np.zeros((n_mock, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
        for s, mf in enumerate(mock_fields):
            spc = gauss_s_and_H(mf["ctrl"], mF | mH)[0]
            soc = o_m_pure_score(sm, mf["ctrl"], Pg0_3d, mS, mH, theta_fid, steps)
            for mt in dP:
                dP[mt][s] = gauss_s_and_H(mf[mt], mF | mH)[0] - spc
                dOM[mt][s] = o_m_pure_score(sm, mf[mt], Pg0_3d, mS, mH, theta_fid, steps) - soc

        def pack_est(H_tot, J_tot, dd_dict):
            Ht = H_tot + Pinv
            Hi = np.linalg.inv(Ht)
            covG = Hi @ (J_tot + Pinv) @ Hi.T
            sigG = math.sqrt(max(covG[0, 0], 0.0))
            rm = {"sig_G": sigG, "H_00": float(Ht[0, 0]), "J_00": float(J_tot[0, 0])}
            for mt in dd_dict:
                ba = (Hi @ dd_dict[mt].T)[0]
                bm = float(np.mean(ba)); bse = float(np.std(ba, ddof=1) / math.sqrt(len(ba)))
                rm[mt] = {"bias": bm, "bias_se": bse, "b_over_s": bm / sigG, "b_over_s_se": bse / sigG}
            return rm

        # Optimal scalar weight alpha* for f_NL direction: alpha = max(H_om[0,0]/Var(S_om[:,0]), 0)
        J_om_00 = float(np.var(S_om[:, 0], ddof=1))
        alpha_om = max(float(H_om[0, 0] / max(J_om_00, 1e-30)), 0.0)
        rec = {
            "kF": kF, "kS": kS,
            "H_P_00": float(H_P[0, 0]), "H_om_00": float(H_om[0, 0]), "J_om_00": J_om_00,
            "mu_om_0": float(np.mean(S_om[:, 0])), "alpha_om": alpha_om,
            "P_full": pack_est(H_P, H_P, dP),
            "P_plus_wOM": pack_est(H_P + alpha_om * H_om, hf6 * np.cov(S_P + alpha_om * S_om, rowvar=False),
                                   {mt: dP[mt] + alpha_om * dOM[mt] for mt in dP}),
            "P_plus_OM": pack_est(H_P + H_om, hf6 * np.cov(S_P + S_om, rowvar=False),
                                  {mt: dP[mt] + dOM[mt] for mt in dP}),
        }

        if do_expm:
            # Also evaluate pure Lanczos GL2 exp(-M) with dPg_zero (n_cov_e=16, n_resp_e=3, n_mock_e=8)
            nc_e, nr_e, nm_e = 16, 3, 8
            m_lanc = 8 if kS <= 0.04 else 10
            S_sm = np.zeros((nc_e, 6)); lmins = []; eneg = 0
            for s in range(nc_e):
                ss, _, lm, _ = sm_increment_score_lanczos(sm, cov_fields[s], Pg0_3d, dPg_zero, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)
                S_sm[s] = ss; lmins.append(lm)
                if lm <= -1.0: eneg += 1
            H_sm = np.zeros((6, 6))
            for s in range(nr_e):
                o0, opf, omf, en = resp_data[s]
                for b in range(5):
                    h = steps[b]
                    if b == 0:
                        dp = fm.combine_delta_and_coeffs(opf, +h, b1L, b2L, bK2L, b_nab) + en
                        dm = fm.combine_delta_and_coeffs(omf, -h, b1L, b2L, bK2L, b_nab) + en
                    else:
                        pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
                        pp[b - 1] += h; pm[b - 1] -= h
                        dp = fm.combine_delta_and_coeffs(o0, 0.0, *pp) + en
                        dm = fm.combine_delta_and_coeffs(o0, 0.0, *pm) + en
                    H_sm[:, b] += (
                        sm_increment_score_lanczos(sm, dp, Pg0_3d, dPg_zero, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0]
                        - sm_increment_score_lanczos(sm, dm, Pg0_3d, dPg_zero, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0]
                    ) / (2.0 * h)
            H_sm /= nr_e
            dSM = {mt: np.zeros((nm_e, 6)) for mt in ["grav", "gb3", "gb3_poiss"]}
            for s in range(nm_e):
                mf = mock_fields[s]
                ssc = sm_increment_score_lanczos(sm, mf["ctrl"], Pg0_3d, dPg_zero, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0]
                for mt in dSM:
                    dSM[mt][s] = sm_increment_score_lanczos(sm, mf[mt], Pg0_3d, dPg_zero, mS, mH, theta_fid, steps, m_lanczos=m_lanc, n_gl=2)[0] - ssc
            hf_e = (nc_e - 1.0) / (nc_e - 6.0 - 2.0)
            J_sm_00 = float(np.var(S_sm[:, 0], ddof=1))
            alpha_sm = max(float(H_sm[0, 0] / max(J_sm_00, 1e-30)), 0.0)
            rec["ritz_min"] = float(min(lmins))
            rec["edgeworth_neg_frac"] = eneg / nc_e
            rec["H_sm_00"] = float(H_sm[0, 0]); rec["J_sm_00"] = J_sm_00
            rec["mu_sm_0"] = float(np.mean(S_sm[:, 0])); rec["alpha_sm"] = alpha_sm
            rec["P_plus_wSM"] = pack_est(
                H_P + alpha_sm * H_sm, hf_e * np.cov(S_P[:nc_e] + alpha_sm * S_sm, rowvar=False),
                {mt: dP[mt][:nm_e] + alpha_sm * dSM[mt] for mt in dSM},
            )
            rec["P_plus_SM"] = pack_est(
                H_P + H_sm, hf_e * np.cov(S_P[:nc_e] + S_sm, rowvar=False),
                {mt: dP[mt][:nm_e] + dSM[mt] for mt in dSM},
            )

        rec["dt_s"] = time.time() - t0
        key = f"kF{kF:.2f}_kS{kS:.2f}"
        out["configs"][key] = rec
        print(f"  {key} ({rec['dt_s']:.0f}s): H_P={H_P[0,0]:.3e} | H_om={H_om[0,0]:+.3e} J_om={J_om_00:.3e} a={alpha_om:.3f}"
              + (f" | H_sm={rec['H_sm_00']:+.3e} J_sm={rec['J_sm_00']:.3e} a={rec['alpha_sm']:.3f} neg={eneg}/{nc_e}" if do_expm else ""))
        for mn in ["P_full", "P_plus_wOM"] + (["P_plus_wSM"] if do_expm else []):
            rm = rec[mn]
            print(f"    {mn:11s}: sig_G={rm['sig_G']:6.1f} | grav={rm['grav']['b_over_s']:+.3f} | gb3={rm['gb3']['b_over_s']:+.3f} | poiss={rm['gb3_poiss']['b_over_s']:+.3f}")

    out_path = os.path.join(out_dir, f"sm_pure_n48_{shape}.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    for sh in ["local", "equilateral"]:
        run_shape(sh)
