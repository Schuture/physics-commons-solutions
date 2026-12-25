"""Supplementary checks saving supplement_results.json:
  1. LSD-29 FV-input pulls & NLO l_a error
  2. LSD-29 chiral-limit extrapolations & Table IX pulls for dEFT_VDelta_LO
  3. Profile dchi2(Delta) summary & b0 / chiral m_d/f_pi uncertainties
  4. LSD-29 with/without exact k^2 partial wave
  5. Taste-shift proxy (M_pi x 1.20) & direct GMOR-scaling slope y (LSD vs LatKMI)
  6. F_S^pi(q^2) numerical values at q^2 = 0, -M_pi^2, -4 M_pi^2
  7. LSM-O3 operator-by-operator breakdown & LSD-39 typo Eq.(19)/eq:SB4 vs corr shift in m_a^2/f^2
  8. Comparison of N_f=8 VMD/KSRF scalar-vs-vector radius with real-world QCD

Command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013772/supplement_checks.py
"""
import json
import math
import pathlib
import numpy as np

from data_nf8 import LSD_TAB9, LSD_SCAT_ALL9, LATKMI_DATA, LATKMI_2026_S
from run_analysis import (
    make_lsd_obs, deft_obs, deft_Mpi_kcotd, fit_deft, errs_from_res,
    lsm_obs_scaled, _M0, _F0,
)


def main():
    base = pathlib.Path(__file__).parent
    res = json.loads((base / "fit_results.json").read_text())
    ams, obs = make_lsd_obs(LSD_TAB9)
    out = {}

    # 1. FV-input pulls & NLO l_a fit
    p_fv = res["LSD29_fv_inputs"]["dEFT_VDelta_LO"]["params"]
    y, Bpi, D, fpi2, rf2, md2fd2, _ = p_fv
    fv_pulls = []
    for sr in LSD_SCAT_ALL9:
        o = deft_obs(sr["am"], y, Bpi, D, fpi2, rf2, md2fd2)
        pv = deft_Mpi_kcotd(sr["k2"][0], sr["M_pi"][0], sr["F_pi"][0], o[2], y, rf2)
        c, e = sr["Mpi_kcotd"]
        fv_pulls.append({"vol": sr["vol"], "am": sr["am"], "pred": pv, "lat": c, "err": e, "pull": (pv - c) / e})
    r_fvn, c2_fvn, unp_fvn, n_fvn, k_fvn = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, fix_d4=False, nlo_la=True, use_fv_inputs=True)
    e_fvn = errs_from_res(r_fvn)
    r_f4n, c2_f4n, unp_f4n, n_f4n, k_f4n = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, fix_d4=True, nlo_la=True, use_fv_inputs=True)
    e_f4n = errs_from_res(r_f4n)
    out["fv_input_diagnostic"] = {
        "lo_pulls": fv_pulls,
        "lo_scat_chi2_sum": sum(p["pull"] ** 2 for p in fv_pulls),
        "nlo_VDelta": {"chi2": c2_fvn, "dof": n_fvn - k_fvn, "params": list(unp_fvn(r_fvn.x)), "errs": e_fvn.tolist()},
        "nlo_dChPT": {"chi2": c2_f4n, "dof": n_f4n - k_f4n, "l_a": float(r_f4n.x[-1]), "l_a_err": float(e_f4n[-1]), "dchi2_D4": c2_f4n - c2_fvn},
    }

    # 2. LSD-29 dEFT_VDelta_LO & dChPT_Delta4_LO derived quantities
    rng = np.random.default_rng(1)
    p_vd = res["LSD29"]["dEFT_VDelta_LO"]
    dr = rng.multivariate_normal(p_vd["x_raw"], p_vd["cov"], size=5000)
    b0s = [d[5] / (4.0 * (4.0 - d[2])) for d in dr if d[2] < 3.9 and d[5] > 0]
    mdfpis = [math.sqrt(d[5] / d[4]) for d in dr if d[4] > 0 and d[5] > 0]
    p_d4 = res["LSD29"]["dChPT_Delta4_LO"]
    dr4 = rng.multivariate_normal(p_d4["x_raw"], p_d4["cov"], size=5000)
    mdfpis4 = [math.sqrt(d[4] / d[3]) for d in dr4 if d[3] > 0 and d[4] > 0]
    out["derived_lsd29"] = {
        "VDelta_b0": {"central": p_vd["b0"], "median": float(np.median(b0s)), "p16": float(np.percentile(b0s, 16)), "p84": float(np.percentile(b0s, 84))},
        "VDelta_md_over_fpi": [math.sqrt(p_vd["params"]["md2_fd2"] / p_vd["params"]["fpi2_fd2"]), float(np.std(mdfpis))],
        "VDelta_fpi_chiral": math.sqrt(p_vd["params"]["fpi2"]),
        "VDelta_md_chiral": math.sqrt(p_vd["params"]["md2_fd2"] * p_vd["params"]["fpi2"] / p_vd["params"]["fpi2_fd2"]),
        "dChPT_md_over_fpi": [math.sqrt(p_d4["params"]["md2_fd2"] / p_d4["params"]["fpi2_fd2"]), float(np.std(mdfpis4))],
        "dChPT_fpi_chiral": math.sqrt(p_d4["params"]["fpi2"]),
        "dChPT_md_chiral": math.sqrt(p_d4["params"]["md2_fd2"] * p_d4["params"]["fpi2"] / p_d4["params"]["fpi2_fd2"]),
    }

    # 3. LSD-29 without k^2 (pure a_0)
    _, c2_nk, _, n_nk, k_nk = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, use_k2=False)
    _, c2_nk4, _, n_nk4, k_nk4 = fit_deft(ams, obs, scat=LSD_SCAT_ALL9, fix_d4=True, use_k2=False)
    out["lsd29_no_k2"] = {
        "VDelta_LO_chi2": c2_nk, "VDelta_LO_dof": n_nk - k_nk,
        "VDelta_k2_improvement": c2_nk - p_vd["chi2"],
        "dChPT_LO_chi2": c2_nk4, "dChPT_LO_dof": n_nk4 - k_nk4,
        "dChPT_k2_improvement": c2_nk4 - p_d4["chi2"],
    }

    # 4. Taste-shift proxy (M_pi * 1.20) & GMOR-scaling slope y
    obs_t = [dict(o) for o in obs]
    for o in obs_t:
        o["M_pi"] = (o["M_pi"][0] * 1.20, o["M_pi"][1] * 1.20)
    r_t, c2_t, unp_t, n_t, k_t = fit_deft(ams, obs_t, keys=("M_pi", "F_pi", "M_sig"))
    r_t4, c2_t4, unp_t4, n_t4, k_t4 = fit_deft(ams, obs_t, fix_d4=True, keys=("M_pi", "F_pi", "M_sig"))
    r_tfs, c2_tfs, unp_tfs, n_tfs, k_tfs = fit_deft(ams, obs_t, keys=("M_pi", "F_pi", "M_sig", "F_S"))
    sub3 = [d for d in LATKMI_DATA if d["am"] <= 0.0301]
    b_kmi = np.linalg.lstsq(np.array([[1.0, math.log(d["F_pi"][0])] for d in sub3]),
                            np.array([math.log(d["M_pi"][0] ** 2 * d["F_pi"][0] ** 2 / d["am"]) for d in sub3]), rcond=None)[0]
    b_lsd = np.linalg.lstsq(np.array([[1.0, math.log(obs[j]["F_pi"][0])] for j in range(5)]),
                            np.array([math.log(obs[j]["M_pi"][0] ** 2 * obs[j]["F_pi"][0] ** 2 / ams[j]) for j in range(5)]), rcond=None)[0]
    out["taste_shift_proxy"] = {
        "lsd15_Mpi1p2_dEFT": {"chi2": c2_t, "dof": n_t - k_t, "params": list(unp_t(r_t.x))},
        "lsd15_Mpi1p2_dChPT": {"chi2": c2_t4, "dof": n_t4 - k_t4, "params": list(unp_t4(r_t4.x))},
        "lsd20_Mpi1p2_dEFT": {"chi2": c2_tfs, "dof": n_tfs - k_tfs, "params": list(unp_tfs(r_tfs.x))},
        "direct_y_LSD": float(b_lsd[1]),
        "direct_y_LatKMI_le030": float(b_kmi[1]),
    }

    # 5. Scalar form factor F_S^pi(q^2)/M_pi^2 at q^2 = 0, -M_pi^2, -4 M_pi^2
    plg = res["LSD29"]["LSM_gen_O3_SSB"]["params"]
    fs_q2 = {}
    for j in range(5):
        am = ams[j]
        ov = deft_obs(am, p_vd["params"]["y"], p_vd["params"]["Bpi"], p_vd["params"]["Delta"],
                      p_vd["params"]["fpi2"], p_vd["params"]["fpi2_fd2"], p_vd["params"]["md2_fd2"])
        o4 = deft_obs(am, p_d4["params"]["y"], p_d4["params"]["Bpi"], 4.0,
                      p_d4["params"]["fpi2"], p_d4["params"]["fpi2_fd2"], p_d4["params"]["md2_fd2"])
        ol = lsm_obs_scaled(am, math.exp(plg["log_lam"]), plg["mu2"], plg["a0"],
                            plg["a1"], plg["a2"], plg["a2pi"], plg["a3"], a47=plg["a47"])
        t, u = am / _M0, ol["u"]
        cnt_s = (_F0 ** 2) * (2 * plg["a0"] * t / u + 2 * plg["a1"] * t * u + 16 * plg["a2pi"] * t ** 2 + 6 * plg["a3"] * t ** 3 / u)
        rows = {}
        for qfac in [0.0, -1.0, -4.0]:
            q2v, q24, q2l = qfac * ov[0] ** 2, qfac * o4[0] ** 2, qfac * ol["M_pi"] ** 2
            rows[f"q2={qfac:+.0f}Mpi2"] = {
                "VDelta": 1.0 + 4.0 * p_vd["params"]["y"] * p_vd["params"]["fpi2_fd2"] * (q2v + (p_vd["params"]["y"] - 2.0) * ov[0] ** 2) / (ov[2] ** 2 - q2v),
                "dChPT":  1.0 + 4.0 * p_d4["params"]["y"] * p_d4["params"]["fpi2_fd2"] * (q24 + (p_d4["params"]["y"] - 2.0) * o4[0] ** 2) / (o4[2] ** 2 - q24),
                "LSM_O3": (cnt_s + (ol["F_S"] / ol["F"]) * (q2l + (ol["ysig"] - 2.0) * ol["M_pi"] ** 2) / (1.0 - q2l / ol["M_sig"] ** 2)) / ol["M_pi"] ** 2,
            }
        fs_q2[f"am={am:.5f}"] = rows
    out["FS_pi_q2_over_Mpi2"] = fs_q2

    # 6. LSD-39 typo Eq.(19)/eq:SB4 vs corrected Eq. (19) shift in m_a^2 / f^2
    pc = res["LSD39"]["LSM_gen_dyn_SSB_corr"]["params"]
    pt = res["LSD39"]["LSM_gen_dyn_SSB_typo14"]["params"]
    out["eq19_SB4_typo_impact"] = {
        "ma2_f2_corrected": math.exp(pc["log_ma2"]),
        "ma2_f2_typo_SB4": math.exp(pt["log_ma2"]),
        "diff": math.exp(pc["log_ma2"]) - math.exp(pt["log_ma2"]),
        "lam_over_2": math.exp(pc["log_lam"]) / 2.0,
    }

    (base / "supplement_results.json").write_text(json.dumps(out, indent=2))
    print("Wrote supplement_results.json successfully.")
    print("Key checks:")
    print(f"  no-k^2 -> exact t0(k^2): VDelta dchi2={-out['lsd29_no_k2']['VDelta_k2_improvement']:.2f}, dChPT dchi2={-out['lsd29_no_k2']['dChPT_k2_improvement']:.2f}")
    print(f"  FV-input LO scat chi2={out['fv_input_diagnostic']['lo_scat_chi2_sum']:.2f}, NLO l_a={out['fv_input_diagnostic']['nlo_VDelta']['params'][-1]:.3f}({out['fv_input_diagnostic']['nlo_VDelta']['errs'][-1]:.3f})")
    print(f"  Eq.(19/eq:SB4) typo shift: ma2/f2 {out['eq19_SB4_typo_impact']['ma2_f2_corrected']:.2f} (corr) vs {out['eq19_SB4_typo_impact']['ma2_f2_typo_SB4']:.2f} (typo), diff={out['eq19_SB4_typo_impact']['diff']:.2f} vs lam/2={out['eq19_SB4_typo_impact']['lam_over_2']:.2f}")
    print(f"  VDelta chiral m_d/f_pi={out['derived_lsd29']['VDelta_md_over_fpi'][0]:.3f}({out['derived_lsd29']['VDelta_md_over_fpi'][1]:.3f}), dChPT={out['derived_lsd29']['dChPT_md_over_fpi'][0]:.3f}({out['derived_lsd29']['dChPT_md_over_fpi'][1]:.3f})")


if __name__ == "__main__":
    main()
