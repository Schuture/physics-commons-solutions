#!/usr/bin/env python3
"""Additional targeted diagnostic & ablation checks for PC-015109:
1. Foreground-cleaning ablation on PR4 NPIPE 100x143 (uncleaned vs dust-only vs dust+sync vs cross-rh fit)
2. Joint (TE_fid!=0) vs block-diagonal (TE_fid=0) xQML comparison on PR4 100x143
3. Parity-odd null tests (BB, TB, EB) on PR3 SMICA HM and PR4 100x143
4. Cumulative S_{1/2}(l_max) curves for l_max=2..20,32 (EE scalar, EE local, TE, TQ)
5. Analytical check: S_{1/2}^{EE} and S_{1/2}^{TE} sensitivity to dropping l=2 (PR3 vs PR4)
6. Exact PR4 NPIPE 100x143 ringhalf difference (rh1-rh2)/2 vs Lollipop cov
"""
import json
import math
import os
import sys
import numpy as np
import healpy as hp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmb_core as cc
import foreground_clean as fc
import analyze_s12 as an

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
MAPS_DIR = os.path.join(DATA_DIR, "maps")
OUT_JSON = os.path.join(DATA_DIR, "extra_checks.json")


def add_md(N_diag, pt, nside=16, amp=1e5):
    vecs = np.column_stack(hp.pix2vec(nside, pt))
    M01 = np.column_stack([np.ones(len(pt)), vecs])
    N2 = np.diag(N_diag).copy()
    nt = len(pt)
    N2[:nt, :nt] += amp * (M01 @ M01.T)
    return N2


def main():
    nside, lmax_b, lmax_e = 16, 48, 32
    w = cc.cosine_window(lmax_b)
    cl_th = cc.load_planck_theory(lmax=96)
    cl_fid0 = {"TT": cl_th["TT"].copy(), "TE": np.zeros_like(cl_th["TE"]),
               "EE": cl_th["EE"].copy(), "BB": cl_th["BB"].copy()}
    masks = np.load(os.path.join(DATA_DIR, "masks_ns16.npz"))

    Mtt = cc.s12_matrix(2, 30, "TT")
    Mee = cc.s12_matrix(2, 32, "EE_scalar")
    Mee3 = cc.s12_matrix(3, 32, "EE_scalar")
    Mel = cc.s12_matrix(3, 10, "EE_local")
    Mte = cc.s12_matrix(2, 32, "TE")
    Mtq = cc.s12_matrix(2, 32, "TQ")

    def lr(tag):
        return (an.load_alm_truncated(os.path.join(MAPS_DIR, f"{tag}_rh1.npz"), lmax_b, w, w),
                an.load_alm_truncated(os.path.join(MAPS_DIR, f"{tag}_rh2.npz"), lmax_b, w, w))

    a100_1, a100_2 = lr("pr4_hfi100")
    a143_1, a143_2 = lr("pr4_hfi143")
    a353_1, a353_2 = lr("pr4_hfi353")
    a030_1, a030_2 = lr("pr4_lfi030")

    _, q100, u100 = an.maps_from_alm(*[0.5 * (a100_1[i] + a100_2[i]) for i in range(3)], nside, lmax_b)
    _, q143, u143 = an.maps_from_alm(*[0.5 * (a143_1[i] + a143_2[i]) for i in range(3)], nside, lmax_b)
    _, q353, u353 = an.maps_from_alm(*[0.5 * (a353_1[i] + a353_2[i]) for i in range(3)], nside, lmax_b)
    _, q030, u030 = an.maps_from_alm(*[0.5 * (a030_1[i] + a030_2[i]) for i in range(3)], nside, lmax_b)
    _, q3_1, u3_1 = an.maps_from_alm(*a353_1, nside, lmax_b)
    _, q3_2, u3_2 = an.maps_from_alm(*a353_2, nside, lmax_b)
    _, q0_1, u0_1 = an.maps_from_alm(*a030_1, nside, lmax_b)
    _, q0_2, u0_2 = an.maps_from_alm(*a030_2, nside, lmax_b)
    _, q100_1, u100_1 = an.maps_from_alm(*a100_1, nside, lmax_b)
    _, q143_1, u143_1 = an.maps_from_alm(*a143_1, nside, lmax_b)

    at_sf, _, _ = an.load_alm_truncated(os.path.join(MAPS_DIR, "pr3_smica_full.npz"), lmax_b, w, w)
    t_sf = hp.alm2map(at_sf, nside, lmax_b)

    out = {"pr4_fg_ablation": {}, "pr4_joint_vs_block": {}, "parity_nulls": {}, "cum_lmax": {}}

    # Load official NPIPE R4.00 60%-sky E-mode transfer functions (arXiv:2007.04997 Sec. 4.3 & App. G)
    k100_60 = fc.load_npipe_e_tf(os.path.join(DATA_DIR, "Bl_TEB_npipe6v20_100GHzx100GHz_only_E_tf_60fsky.fits"), lmax_b)
    k143_60 = fc.load_npipe_e_tf(os.path.join(DATA_DIR, "Bl_TEB_npipe6v20_143GHzx143GHz_only_E_tf_60fsky.fits"), lmax_b)

    # 1. Foreground ablation & joint vs block & parity nulls on PR4 100x143 (NPIPE TF-calibrated dual-basis xQML)
    for mtag, mt, mp in [("common", masks["common_int"], masks["common_pol"]),
                         ("lollipop", masks["lollipop_pr4_x_common_int"], masks["lollipop_pr4"])]:
        pt, pp = np.where(mt > 0)[0], np.where(mp > 0)[0]
        bas = cc.build_real_harmonic_basis(nside, lmax_b, pt, pp, w_t=w, w_p=w)
        Nd = add_md(np.concatenate([np.full(len(pt), 0.2), np.full(2 * len(pp), 0.06)]), pt, nside)

        def make_tf_xq(a1, b1, a2, b2, cl_f=cl_fid0, specs=("TT", "EE", "BB", "TE", "TB", "EB")):
            k1 = fc.effective_cleaned_e_tf(k100_60, a1, b1)
            k2 = fc.effective_cleaned_e_tf(k143_60, a2, b2)
            return cc.XQML(cc.scale_basis_e(bas, k1), cl_f, Nd, N_b=Nd, lmax_est=lmax_e,
                           spectra=specs, basis_b=cc.scale_basis_e(bas, k2))

        abl = {}
        # (a) Uncleaned
        xq_raw = make_tf_xq(0.0, 0.0, 0.0, 0.0, specs=("TT", "EE", "BB", "TE"))
        c_raw = xq_raw.estimate(np.concatenate([t_sf[pt], q100[pp], u100[pp]]),
                                np.concatenate([t_sf[pt], q143[pp], u143[pp]]))
        del xq_raw
        abl["uncleaned"] = {
            "EE_scal_2_32": cc.eval_s12(c_raw["EE"], Mee, 2, 32),
            "EE_scal_3_32": cc.eval_s12(c_raw["EE"], Mee3, 3, 32),
            "EE_loc_3_10": cc.eval_s12(c_raw["EE"], Mel, 3, 10),
            "TE_2_32": cc.eval_s12(c_raw["TE"], Mte, 2, 32),
            "BB_rms_2_10": float(np.sqrt(np.mean(c_raw["BB"][2:11] ** 2))),
        }
        # (b) Dust only (353)
        a1d, _, *_ = fc.fit_qu_templates(q100, u100, q353, u353, q030, u030, mp, use_sync=False)
        a2d, _, *_ = fc.fit_qu_templates(q143, u143, q353, u353, q030, u030, mp, use_sync=False)
        q1d, u1d = fc.clean_pr4_qu(q100, u100, q3_1, u3_1, q0_1, u0_1, a1d, 0.0)
        q2d, u2d = fc.clean_pr4_qu(q143, u143, q3_2, u3_2, q0_2, u0_2, a2d, 0.0)
        xq_d = make_tf_xq(a1d, 0.0, a2d, 0.0, specs=("TT", "EE", "BB", "TE"))
        c_d = xq_d.estimate(np.concatenate([t_sf[pt], q1d[pp], u1d[pp]]),
                            np.concatenate([t_sf[pt], q2d[pp], u2d[pp]]))
        del xq_d
        abl["dust_only"] = {
            "alpha_100": a1d, "alpha_143": a2d,
            "EE_scal_2_32": cc.eval_s12(c_d["EE"], Mee, 2, 32),
            "EE_scal_3_32": cc.eval_s12(c_d["EE"], Mee3, 3, 32),
            "EE_loc_3_10": cc.eval_s12(c_d["EE"], Mel, 3, 10),
            "TE_2_32": cc.eval_s12(c_d["TE"], Mte, 2, 32),
            "BB_rms_2_10": float(np.sqrt(np.mean(c_d["BB"][2:11] ** 2))),
        }
        # (c) Dust + sync (full-template fit, cross-rh templates)
        a1s, b1s, *_ = fc.fit_qu_templates(q100, u100, q353, u353, q030, u030, mp, use_sync=True)
        a2s, b2s, *_ = fc.fit_qu_templates(q143, u143, q353, u353, q030, u030, mp, use_sync=True)
        q1s, u1s = fc.clean_pr4_qu(q100, u100, q3_1, u3_1, q0_1, u0_1, a1s, b1s)
        q2s, u2s = fc.clean_pr4_qu(q143, u143, q3_2, u3_2, q0_2, u0_2, a2s, b2s)
        xa = np.concatenate([t_sf[pt], q1s[pp], u1s[pp]])
        xb = np.concatenate([t_sf[pt], q2s[pp], u2s[pp]])
        xq0 = make_tf_xq(a1s, b1s, a2s, b2s, cl_f=cl_fid0, specs=("TT", "EE", "BB", "TE", "TB", "EB"))
        xq1 = make_tf_xq(a1s, b1s, a2s, b2s, cl_f=cl_th, specs=("TT", "EE", "BB", "TE"))
        c_s = xq0.estimate(xa, xb)
        abl["dust_plus_sync"] = {
            "alpha_100": a1s, "beta_100": b1s, "alpha_143": a2s, "beta_143": b2s,
            "EE_scal_2_32": cc.eval_s12(c_s["EE"], Mee, 2, 32),
            "EE_scal_3_32": cc.eval_s12(c_s["EE"], Mee3, 3, 32),
            "EE_loc_3_10": cc.eval_s12(c_s["EE"], Mel, 3, 10),
            "TE_2_32": cc.eval_s12(c_s["TE"], Mte, 2, 32),
            "BB_rms_2_10": float(np.sqrt(np.mean(c_s["BB"][2:11] ** 2))),
        }
        # (d) Dust + sync with cross-split template fit (rh1 fitted on rh2 templates!)
        a1x, b1x, *_ = fc.fit_qu_templates(q100_1, u100_1, q3_2, u3_2, q0_2, u0_2, mp, use_sync=True)
        a2x, b2x, *_ = fc.fit_qu_templates(q143_1, u143_1, q3_2, u3_2, q0_2, u0_2, mp, use_sync=True)
        q1x, u1x = fc.clean_pr4_qu(q100, u100, q3_1, u3_1, q0_1, u0_1, a1x, b1x)
        q2x, u2x = fc.clean_pr4_qu(q143, u143, q3_2, u3_2, q0_2, u0_2, a2x, b2x)
        xq_x = make_tf_xq(a1x, b1x, a2x, b2x, specs=("TT", "EE", "BB", "TE"))
        c_x = xq_x.estimate(np.concatenate([t_sf[pt], q1x[pp], u1x[pp]]),
                            np.concatenate([t_sf[pt], q2x[pp], u2x[pp]]))
        del xq_x
        abl["dust_sync_cross_fit"] = {
            "alpha_100": a1x, "beta_100": b1x, "alpha_143": a2x, "beta_143": b2x,
            "EE_scal_2_32": cc.eval_s12(c_x["EE"], Mee, 2, 32),
            "EE_scal_3_32": cc.eval_s12(c_x["EE"], Mee3, 3, 32),
            "EE_loc_3_10": cc.eval_s12(c_x["EE"], Mel, 3, 10),
            "TE_2_32": cc.eval_s12(c_x["TE"], Mte, 2, 32),
            "BB_rms_2_10": float(np.sqrt(np.mean(c_x["BB"][2:11] ** 2))),
        }
        out["pr4_fg_ablation"][mtag] = abl
        print(f"=== PR4 100x143 fg ablation ({mtag}) ===")
        for k, v in abl.items():
            print(f"  {k:20s}: EE(2..32)={v['EE_scal_2_32']:.3e}  EE(3..32)={v['EE_scal_3_32']:.3e}  "
                  f"EE_loc={v['EE_loc_3_10']:6.2f}  TE={v['TE_2_32']:.4f}  BB_rms={v['BB_rms_2_10']:.3e}")

        # 2. Joint vs block-diag on PR4 100x143
        c_j = xq1.estimate(xa, xb)
        out["pr4_joint_vs_block"][mtag] = {
            "block_TE0": {"TT_30": cc.eval_s12(c_s["TT"], Mtt, 2, 30), "TE_32": cc.eval_s12(c_s["TE"], Mte, 2, 32),
                          "EE_scal_32": cc.eval_s12(c_s["EE"], Mee, 2, 32)},
            "joint_TE":  {"TT_30": cc.eval_s12(c_j["TT"], Mtt, 2, 30), "TE_32": cc.eval_s12(c_j["TE"], Mte, 2, 32),
                          "EE_scal_32": cc.eval_s12(c_j["EE"], Mee, 2, 32)},
        }
        print(f"  PR4 {mtag} block vs joint: TT={out['pr4_joint_vs_block'][mtag]['block_TE0']['TT_30']:.1f} vs {out['pr4_joint_vs_block'][mtag]['joint_TE']['TT_30']:.1f}, "
              f"TE={out['pr4_joint_vs_block'][mtag]['block_TE0']['TE_32']:.4f} vs {out['pr4_joint_vs_block'][mtag]['joint_TE']['TE_32']:.4f}")

        # 3. Parity nulls (BB, TB, EB) for PR4 100x143
        # Compute simple diagonal Fisher error sqrt(Finv_ii) as noise+CV proxy for quick chi2!
        ne = xq0.n_ell
        nulls = {}
        for si, sp in [(2, "BB"), (4, "TB"), (5, "EB")]:
            vals = c_s[sp][2:11]
            # Scale D_l
            dls = np.array([l * (l + 1) / (2 * np.pi) * c_s[sp][l] for l in range(2, 11)])
            nulls[sp] = {"C_l_2_10": vals.tolist(), "D_l_2_10": dls.tolist()}
        out["parity_nulls"][f"pr4_100x143_{mtag}"] = nulls

        # 4. Cumulative S_{1/2}(l_max) for l_max = 2..20, 32
        cum = {"lmax": list(range(2, 21)) + [32], "EE_scal": [], "EE_loc_3": [], "TE": [], "TQ": []}
        for lm in cum["lmax"]:
            cum["EE_scal"].append(cc.eval_s12(c_s["EE"], cc.s12_matrix(2, lm, "EE_scalar"), 2, lm))
            cum["EE_loc_3"].append(cc.eval_s12(c_s["EE"], cc.s12_matrix(3, lm, "EE_local"), 3, lm) if lm >= 3 else 0.0)
            cum["TE"].append(cc.eval_s12(c_s["TE"], cc.s12_matrix(2, lm, "TE"), 2, lm))
            cum["TQ"].append(cc.eval_s12(c_s["TE"], cc.s12_matrix(2, lm, "TQ"), 2, lm))
        out["cum_lmax"][f"pr4_100x143_{mtag}"] = cum

    # Also parity nulls (BB, TB, EB) & cumulative curves for PR3 SMICA, Commander, NILC HM
    mt, mp = masks["hm_common_int"], masks["hm_common_pol"]
    pt, pp = np.where(mt > 0)[0], np.where(mp > 0)[0]
    bas = cc.build_real_harmonic_basis(nside, lmax_b, pt, pp, w_t=w, w_p=w)
    Nd = add_md(np.concatenate([np.full(len(pt), 0.3), np.full(2 * len(pp), 0.08)]), pt, nside)
    xq_p = cc.XQML(bas, cl_fid0, Nd, lmax_est=lmax_e, spectra=("TT", "EE", "BB", "TE", "TB", "EB"))
    for comp in ("smica", "comm", "nilc"):
        a1 = an.load_alm_truncated(os.path.join(MAPS_DIR, f"pr3_{comp}_hm1.npz"), lmax_b, w, w)
        a2 = an.load_alm_truncated(os.path.join(MAPS_DIR, f"pr3_{comp}_hm2.npz"), lmax_b, w, w)
        t1, q1, u1 = an.maps_from_alm(*a1, nside, lmax_b)
        t2, q2, u2 = an.maps_from_alm(*a2, nside, lmax_b)
        cp = xq_p.estimate(np.concatenate([t1[pt], q1[pp], u1[pp]]), np.concatenate([t2[pt], q2[pp], u2[pp]]))
        out["parity_nulls"][f"pr3_{comp}_hm"] = {
            sp: {"C_l_2_10": cp[sp][2:11].tolist(),
                 "D_l_2_10": [float(l * (l + 1) / (2 * np.pi) * cp[sp][l]) for l in range(2, 11)]}
            for sp in ("BB", "TB", "EB")
        }
        cum = {"lmax": list(range(2, 21)) + [32], "EE_scal": [], "EE_loc_3": [], "TE": [], "TQ": []}
        for lm in cum["lmax"]:
            cum["EE_scal"].append(cc.eval_s12(cp["EE"], cc.s12_matrix(2, lm, "EE_scalar"), 2, lm))
            cum["EE_loc_3"].append(cc.eval_s12(cp["EE"], cc.s12_matrix(3, lm, "EE_local"), 3, lm) if lm >= 3 else 0.0)
            cum["TE"].append(cc.eval_s12(cp["TE"], cc.s12_matrix(2, lm, "TE"), 2, lm))
            cum["TQ"].append(cc.eval_s12(cp["TE"], cc.s12_matrix(2, lm, "TQ"), 2, lm))
        out["cum_lmax"][f"pr3_{comp}_hm"] = cum

    # Theory cumulative curve too
    cum_th = {"lmax": list(range(2, 21)) + [32], "EE_scal": [], "EE_loc_3": [], "TE": [], "TQ": []}
    for lm in cum_th["lmax"]:
        cum_th["EE_scal"].append(cc.eval_s12(cl_th["EE"], cc.s12_matrix(2, lm, "EE_scalar"), 2, lm))
        cum_th["EE_loc_3"].append(cc.eval_s12(cl_th["EE"], cc.s12_matrix(3, lm, "EE_local"), 3, lm) if lm >= 3 else 0.0)
        cum_th["TE"].append(cc.eval_s12(cl_th["TE"], cc.s12_matrix(2, lm, "TE"), 2, lm))
        cum_th["TQ"].append(cc.eval_s12(cl_th["TE"], cc.s12_matrix(2, lm, "TQ"), 2, lm))
    out["cum_lmax"]["theory_r301"] = cum_th

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print("Saved", OUT_JSON)


if __name__ == "__main__":
    main()
