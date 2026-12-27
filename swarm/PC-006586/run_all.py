"""Master reproduction script for PC-006586.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 run_all.py

Produces structured JSON + CSV files in data/ and prints all
verification checks, convergence tables, and main physics results.
"""

import csv
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import numpy as np
import constants as C
import uchpt
import hqet_formfactors as hqet
import dipion_omnes as om
import d_eta_beyond_swave as deta
import d_pipi_4body as dpipi


def _to_json(obj):
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, complex):
        return {"re": obj.real, "im": obj.imag}
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(type(obj))


def main():
    t0 = time.time()
    data_dir = os.path.join(HERE, "data")
    os.makedirs(data_dir, exist_ok=True)

    # 1. UChPT verification (Liu2012, Albaladejo2016, Du2017)
    uchpt_out = {
        "scattering_lengths_fm": {},
        "poles_0p_MeV": {},
        "poles_1p_fixed_MeV": {},
        "poles_1p_hqss_MeV": {},
        "unitarity_residuals": {},
        "adler_zero_0p": uchpt.check_adler_zero("0+"),
    }
    for sec in ["-1_1", "-1_0", "2_1/2", "0_3/2", "1_1", "0_1/2", "1_0"]:
        a = uchpt.scattering_length_fm(sec, "0+")
        uchpt_out["scattering_lengths_fm"][sec] = {"re": float(a.real), "im": float(a.imag)}
    for label, sec, sh, g in [
        ("D_s0*(2317)", "1_0", (0, 0), 2.315 + 0j),
        ("D_0*(2100)", "0_1/2", (1, 0, 0), 2.105 - 0.102j),
        ("D_0*(2450)", "0_1/2", (1, 1, 0), 2.451 - 0.134j),
    ]:
        E, coup, ok = uchpt.find_pole(g, sec, "0+", sh)
        uchpt_out["poles_0p_MeV"][label] = {"M": float(E.real * 1000), "half_Gamma": float(-E.imag * 1000), "g_GeV": coup.tolist(), "ok": bool(ok)}
    for mode, key in [("fixed", "poles_1p_fixed_MeV"), ("hqss", "poles_1p_hqss_MeV")]:
        for label, sec, sh, g in [
            ("D_s1(2460)", "1_0", (0, 0), 2.456 + 0j),
            ("D_1(2250)", "0_1/2", (1, 0, 0), 2.247 - 0.107j),
            ("D_1(2550)", "0_1/2", (1, 1, 0), 2.555 - 0.203j),
        ]:
            E, coup, ok = uchpt.find_pole(g, sec, "1+", sh, scale_mode=mode)
            uchpt_out[key][label] = {"M": float(E.real * 1000), "half_Gamma": float(-E.imag * 1000), "g_GeV": coup.tolist(), "ok": bool(ok)}
    for e in [2.10, 2.43, 2.60, 3.00]:
        uchpt_out["unitarity_residuals"][f"{e:.2f}"] = {
            "0+": float(uchpt.check_unitarity(e * e, "0_1/2", "0+")),
            "1+": float(uchpt.check_unitarity(e * e, "0_1/2", "1+")),
        }

    # 2. HQET form-factor verification (BLR 2017, BLPR 2017)
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    tau_b0 = C.TAU_B0 / C.HBAR_GEV_S
    from scipy.integrate import quad
    g_D, _ = quad(lambda w: hqet.dGamma_dw_D_SM(w, C.M_B0, C.M_DP), 1.0, (C.M_B0 ** 2 + C.M_DP ** 2) / (2 * C.M_B0 * C.M_DP))
    g_Ds, _ = quad(lambda w: hqet.dGamma_dw_Dstar_SM(w, C.M_B0, C.M_DSTP), 1.0, (C.M_B0 ** 2 + C.M_DSTP ** 2) / (2 * C.M_B0 * C.M_DSTP))
    hqet_out = {
        "R_32_HQ": float(hqet.gamma_Dss("D2*", include_1m=False, include_as=False) / hqet.gamma_Dss("D1", include_1m=False, include_as=False)),
        "R_12_HQ": float(hqet.gamma_Dss("D0*", include_1m=False, include_as=False) / hqet.gamma_Dss("D1'", include_1m=False, include_as=False)),
        "ApproxC_BP": {
            st: {
                "BF_pct": float(hqet.gamma_Dss(st, mB=C.M_BP) * tau_bp * 100.0),
                "R_Dss": float(hqet.gamma_Dss(st, mB=C.M_BP, m_l=1.77686) / hqet.gamma_Dss(st, mB=C.M_BP)),
            }
            for st in ["D0*", "D1'", "D1", "D2*"]
        },
        "BF_B0_D_pct": float(g_D * tau_b0 * 100.0),
        "BF_B0_Dst_pct": float(g_Ds * tau_b0 * 100.0),
        "QCD_EOM_w1p2": hqet.check_qcd_eom(1.2),
    }

    # 3. Dipion GKPY Omnes verification + cutoff convergence table
    om_s0 = om.OmnesFunction(om.delta_S0_gkpy, Lambda=10.0, delta_inf=2.0 * np.pi, n_grid=120)
    om_p1 = om.OmnesFunction(om.delta_P_gkpy, Lambda=10.0, delta_inf=np.pi, n_grid=120)
    om_conv = []
    for Lam in [4.0, 6.0, 10.0, 16.0]:
        o0 = om.OmnesFunction(om.delta_S0_gkpy, Lambda=Lam, delta_inf=2.0 * np.pi, n_grid=60)
        o1 = om.OmnesFunction(om.delta_P_gkpy, Lambda=Lam, delta_inf=np.pi, n_grid=60)
        om_conv.append({
            "Lambda_GeV": Lam,
            "abs_Om0_0p5": float(abs(o0.eval_exact(0.50 ** 2))),
            "abs_Om1_Mrho": float(abs(o1.eval_exact(C.M_RHO ** 2))),
        })
    dipion_out = {
        "delta_00_MK_deg": float(np.degrees(om.delta_S0_gkpy(om.MK ** 2))),
        "delta_02_MK_deg": float(np.degrees(om.delta_S2_gkpy(om.MK ** 2))),
        "delta_00_0p8GeV_deg": float(np.degrees(om.delta_S0_gkpy(0.8 ** 2))),
        "delta_11_Mrho_deg": float(np.degrees(om.delta_P_gkpy(om.MRHO ** 2))),
        "watson_max_err_rad": float(max(
            abs(np.angle(om_s0.eval_exact(s) * np.exp(-1j * om.delta_S0_gkpy(s))))
            for s in [0.35 ** 2, 0.50 ** 2, 0.77 ** 2, 0.90 ** 2]
        )),
        "watson_P_max_err_rad": float(max(
            abs(np.angle(om_p1.eval_exact(s) * np.exp(-1j * om.delta_P_gkpy(s))))
            for s in [0.35 ** 2, 0.50 ** 2, 0.77 ** 2, 0.90 ** 2]
        )),
        "cutoff_convergence": om_conv,
    }

    # 4. Part B: Complete B -> D(*) eta l nu (+ Ds(*) K benchmark)
    print("[1/2] Running Part B: B -> D(*) eta l nu ...", flush=True)
    eta_res = deta.compute_all_d_eta(nM=64, nq=20, n_mc=60)
    eta_conv = deta.convergence_table()
    eta_res["convergence"] = eta_conv

    # 5. Part A: Complete B -> D(*) pi pi l nu (+ KT rescattering + gap update)
    print("[2/2] Running Part A: B -> D(*) pi pi l nu ...", flush=True)
    pipi_res = dpipi.compute_all_d_pipi(n_s=36, n_t=32, n_mc=60)

    # Save JSON summary (without bulky grids) and CSV differential spectra
    summary = {
        "runtime_s": round(time.time() - t0, 2),
        "uchpt_checks": uchpt_out,
        "hqet_checks": hqet_out,
        "dipion_checks": dipion_out,
        "part_B_D_eta": {k: v for k, v in eta_res.items() if k != "spectra"},
        "part_A_D_pipi": {k: v for k, v in pipi_res.items() if k != "spectra"},
    }
    with open(os.path.join(data_dir, "summary_results.json"), "w") as f:
        json.dump(summary, f, indent=2, default=_to_json)

    # Save spectra CSVs
    sp_e = eta_res["spectra"]
    with open(os.path.join(data_dir, "spectrum_Deta.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["M_Deta_GeV", "dB_dM_S", "dB_dM_P_DstarTail_q035", "dB_dM_P_DstarTail_q050",
                    "dB_dM_P_1m_coh_q035", "dB_dM_D_D2Tail_q035"])
        for row in zip(sp_e["M_Deta_GeV"], sp_e["dB_dM_Deta_S"], sp_e["dB_dM_Deta_P_DstarTail_q035"],
                       sp_e["dB_dM_Deta_P_DstarTail_q050"], sp_e["dB_dM_Deta_P_1m_coh_q035"],
                       sp_e["dB_dM_Deta_D_D2Tail_q035"]):
            w.writerow([f"{x:.6e}" for x in row])

    with open(os.path.join(data_dir, "spectrum_Dsteta.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["M_Dsteta_GeV", "dB_dM_S_HQSS", "dB_dM_S_1mQ", "dB_dM_P_0m_D0Tail_q035",
                    "dB_dM_P_1m_DstarTail_q035", "dB_dM_P_1m_coh_q035",
                    "dB_dM_P_DDstTail_q050", "dB_dM_D_D2Tail_q035"])
        for row in zip(sp_e["M_Dsteta_GeV"], sp_e["dB_dM_Dsteta_S"], sp_e["dB_dM_Dsteta_S_1m"],
                       sp_e["dB_dM_Dsteta_P_0m_D0Tail_q035"], sp_e["dB_dM_Dsteta_P_1m_DstarTail_q035"],
                       sp_e["dB_dM_Dsteta_P_1m_coh_q035"], sp_e["dB_dM_Dsteta_P_DDstTail_q050"],
                       sp_e["dB_dM_Dsteta_D_D2Tail_q035"]):
            w.writerow([f"{x:.6e}" for x in row])

    sp_p = pipi_res["spectra"]
    with open(os.path.join(data_dir, "spectrum_D1_to_Dpipi.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["m_pipi_GeV", "noKT_pm", "noKT_00", "noKT_m0", "KT_pm", "KT_00", "KT_m0"])
        a, b = sp_p["D1_to_D_noKT"], sp_p["D1_to_D_KT"]
        for row in zip(a["m_pipi"], a["pm"], a["00"], a["m0"], b["pm"], b["00"], b["m0"]):
            w.writerow([f"{x:.6e}" for x in row])

    with open(os.path.join(data_dir, "spectrum_nonD1_dipion.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mpipi_GeV", "D_sigma_dPdm", "D_rho_dPdm", "Ds_sigma_dPdm", "Ds_rho_dPdm"])
        for row in zip(sp_p["dipion_D_sigma"]["mpipi_centers"],
                       sp_p["dipion_D_sigma"]["dP_dmpipi"], sp_p["dipion_D_rho"]["dP_dmpipi"],
                       sp_p["dipion_Ds_sigma"]["dP_dmpipi"], sp_p["dipion_Ds_rho"]["dP_dmpipi"]):
            w.writerow([f"{x:.6e}" for x in row])

    print(f"\nDONE in {summary['runtime_s']} s! Saved data to {data_dir}/")
    print(f"  5-body massless PS check rel_err = {pipi_res['phase_space_check']['rel_err']:.2e}")
    print(f"  Narrow-width limit checks = {pipi_res['narrow_width_limit_check']}")
    print(f"  HQ limit 3:1:2 check = {pipi_res['HQ_limit_312_check']}")
    print(f"  Part B B+->D0eta total   = ({eta_res['Totals']['BF_BP_Deta_total']*1e4:.2f} +- {eta_res['Totals']['err_BP_Deta_total']*1e4:.2f})e-4  [by q0: "
          + ", ".join(f"{k}={v['BF_BP_Deta']*1e4:.2f}+-{v['err_BP_Deta']*1e4:.2f}" for k, v in eta_res['Totals']['by_q0'].items()) + "]")
    print(f"  Part B B+->D*0eta total  = ({eta_res['Totals']['BF_BP_Dsteta_total']*1e4:.2f} +- {eta_res['Totals']['err_BP_Dsteta_total']*1e4:.2f})e-4  [by q0: "
          + ", ".join(f"{k}={v['BF_BP_Dsteta']*1e4:.2f}+-{v['err_BP_Dsteta']*1e4:.2f}" for k, v in eta_res['Totals']['by_q0'].items()) + "]")
    print(f"  Part A narrow D*0pi+pi-  = ({pipi_res['narrow_BR_predictions']['BF_BP_narrow_Dstpipi_pm_pred']*100:.4f} +- {pipi_res['narrow_BR_predictions']['err_narrow_Dstpipi_pm_pred']*100:.4f})% vs Belle22 (0.070 +- 0.017)%  [Belle04 direct SL bound < {pipi_res['belle2004_upper_limit_comparison']['direct_semileptonic_upper_bounds']['sum_narrow_Belle03_Dstpi_Dpi_central']*100:.4f}%..{pipi_res['belle2004_upper_limit_comparison']['direct_semileptonic_upper_bounds']['sum_narrow_Belle04_03_D0pipi_Dpi_central']*100:.4f}%]")
    b04v = pipi_res['belle2004_upper_limit_comparison']['variants']['revised_uchpt_fixed_KTp2_PDG']['hadronic_vs_Belle04_1e4']
    print(f"  Part A vs Belle04 ULs    = D1: {b04v['Bm_D1_via_Belle04_D0pipi']:.3f}/{b04v['Bm_D1_via_Belle03_Dstpi']:.3f} (<0.06), D2*: {b04v['Bm_D2_via_Belle03_Dpi']:.3f} (<0.22) [10^-4]")
    up = pipi_res['updated_isospin_and_gap']
    t1s = up['tightening_1sigma_vs_2605']
    print(f"  Part A updated f_pipi    = {up['f_pipi_updated']:.3f} +- {up['err_f_pipi_updated']:.3f} (B+: {t1s['BP_D']:.2f}x vs 1-sigma 0.433), B0 = {up['f_pipi_B0_updated']:.3f} +- {up['err_f_pipi_B0_updated']:.3f} ({t1s['B0_D']:.2f}x), f_pipi* = {up['f_pipis_updated']:.3f} +- {up['err_f_pipis_updated']:.3f} ({t1s['BP_Dst']:.2f}x)")


if __name__ == "__main__":
    main()
