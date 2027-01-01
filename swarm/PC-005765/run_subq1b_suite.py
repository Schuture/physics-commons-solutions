"""Sub-question 1B: Exact linear Hall-AD-Ohmic MRI dispersion relation across
Sub-question 1A's lowest-Lambda Pop III disk regimes (outer flared and midplane)
+ 2D axisymmetric (x,z) stratified shearing-box MHD vs NIMHD verification and
channel-breakout timing suite (illustrative order-unity non-ideal test bracket
Lambda_O=10, |Lambda_H|=1.0, Lambda_AD=1.5 at beta_0=100; extended to t=40 Omega_K^-1
at 64x192 to audit saturation vs. axisymmetric channel blowout).
"""
from __future__ import annotations
import csv
import json
import os
import re
import subprocess
import time
import numpy as np
import subq1b_linear_mri as lm

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(BASE_DIR, "subq1b_shearingbox")


def ensure_binary():
    if not os.path.exists(BIN):
        src = os.path.join(BASE_DIR, "subq1b_shearingbox.cpp")
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-fopenmp", "-o", BIN, src, "-lm"],
            check=True,
        )


def run_cmd(args: list[str], env_threads: int = 2) -> str:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(env_threads)
    p = subprocess.run(args, capture_output=True, text=True, env=env, check=True)
    return p.stdout.strip()


def load_csv(path: str) -> dict[str, np.ndarray]:
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys()}


def _first_cross(t: np.ndarray, y: np.ndarray, thresh: float, ge: bool = True) -> float | None:
    mask = (y >= thresh) if ge else (y <= thresh)
    if not np.any(mask):
        return None
    return float(t[int(np.argmax(mask))])


def _lin_growth_rate(t: np.ndarray, aM: np.ndarray) -> float | None:
    """Measure linear-phase field growth rate sigma = 0.5 * d(ln alpha_M)/dt
    over alpha_M in [1e-4, 1e-2] (well before nonlinear breakout).
    """
    m = (aM >= 1e-4) & (aM <= 1e-2)
    if np.sum(m) < 4:
        return None
    # Use the first contiguous segment in [1e-4, 1e-2]
    idx = np.where(m)[0]
    splits = np.where(np.diff(idx) > 1)[0] + 1
    seg = np.split(idx, splits)[0]
    if len(seg) < 3:
        return None
    slope, _ = np.polyfit(t[seg], np.log(aM[seg]), 1)
    return float(0.5 * slope)


def analyze_box(csv_path: str) -> dict:
    d = load_csv(csv_path)
    t = d["t"]
    aM = d["alpha_M"]
    em = d["emag"]
    rm = d["rho_mid"]
    m28_36 = (t >= 28.0) & (t <= 36.0)
    m_13_22 = (t >= 13.2) & (t <= 22.0)
    out = {
        "t_end": float(t[-1]),
        "sigma_lin": _lin_growth_rate(t, aM),
        "t_aM_0p1": _first_cross(t, aM, 0.1, ge=True),
        "t_aM_1p0": _first_cross(t, aM, 1.0, ge=True),
        "t_rho_0p5": _first_cross(t, rm, 0.5, ge=False),
        "t_rho_0p05": _first_cross(t, rm, 0.05, ge=False),
        "t_rho_floor": _first_cross(t, rm, 0.002, ge=False),
        "peak_alpha_M": float(np.max(aM)),
        "t_peak_alpha_M": float(t[int(np.argmax(aM))]),
        "peak_emag": float(np.max(em)),
        "t_peak_emag": float(t[int(np.argmax(em))]),
        "min_rho_mid": float(np.min(rm)),
        "t_min_rho_mid": float(t[int(np.argmin(rm))]),
        "final_alpha_M": float(aM[-1]),
        "final_emag": float(em[-1]),
        "final_rho_mid": float(rm[-1]),
        "mean_alpha_M_13_22": float(np.mean(aM[m_13_22])) if np.any(m_13_22) else None,
        "mean_alpha_M_28_36": float(np.mean(aM[m28_36])) if np.any(m28_36) else None,
        "max_divB": float(np.max(d["max_divB"])),
    }
    if os.path.exists(csv_path + ".zprof"):
        z = load_csv(csv_path + ".zprof")
        out["z_b2_peak"] = float(np.max(z["bmag2"]))
        out["z_by_rms"] = float(np.sqrt(np.mean(z["by"]**2)))
    return out


def _mg(lO, lH, lA):
    r = lm.max_mri_growth(lO, lH, lA)
    return r["sigma_max"], r["K_max"]


def main():
    t0 = time.time()
    ensure_binary()
    d1a = json.load(open(os.path.join(BASE_DIR, "subq1a_results.json")))

    # 1. Exact linear Hall-AD-Ohmic MRI analysis over 1A's lowest-Lambda regimes & toggles
    lin_cases = []
    ab_map = {(r["config"], r["toggle"]): r for r in d1a["ablation"]}
    for cname in ("alpha_ZAMS_b100", "alpha_bloated_b100", "coldQ1_ZAMS_b100", "coldQ1_bloated_b100", "coldQ1_ZAMS_b1e4", "coldQ1_ZAMS_b10"):
        for tg in ("T1_noLi_noRad", "T2_Li_noRad", "T4_Li_EUV_LW", "T5_Full"):
            r = ab_map[(cname, tg)]
            lO, lH_abs, lA = r["worst_LO"], abs(r["worst_LH"]), r["worst_LAD"]
            sgn_H = 1.0 if r["worst_LH"] >= 0 else -1.0
            sp, Kp = _mg(lO, +sgn_H * lH_abs, lA)
            sn, Kn = _mg(lO, -sgn_H * lH_abs, lA)
            sa, Ka = _mg(np.inf, np.inf, lA)
            so, Ko = _mg(lO, np.inf, np.inf)
            lin_cases.append({
                "label": f"{cname}__{tg}", "config": cname, "toggle": tg,
                "r_au": r["worst_r_au"], "zH": r["worst_zH"],
                "nH": r["worst_nH"], "T": r["worst_T"],
                "Lambda_O": lO, "Lambda_H": r["worst_LH"], "Lambda_AD": lA,
                "sigma_ideal": 0.75, "K_ideal": float(np.sqrt(15.0) / 4.0),
                "sigma_full_pos": sp, "K_full_pos": Kp,
                "sigma_full_neg": sn, "K_full_neg": Kn,
                "sigma_AD_only": sa, "K_AD_only": Ka,
                "sigma_O_only": so, "K_O_only": Ko,
                "pct_diff_pos": float(100.0 * (sp - 0.75) / 0.75),
                "pct_diff_neg": float(100.0 * (sn - 0.75) / 0.75),
                "pct_diff_AD": float(100.0 * (sa - 0.75) / 0.75),
            })

    # Also evaluate exact linear MRI at the worst MIDPLANE cells of the 40x17 fiducials
    lin_midplane = []
    gt = d1a["convergence"]["grid_table"]
    for dmode in ("alpha_visc", "cold_Q1"):
        r = gt[dmode]["40x17"]
        lO, lH_abs, lA = r["mid_worst_LO"], abs(r["mid_worst_LH"]), r["mid_worst_LAD"]
        sgn_H = 1.0 if r["mid_worst_LH"] >= 0 else -1.0
        sp, Kp = _mg(lO, +sgn_H * lH_abs, lA)
        sn, Kn = _mg(lO, -sgn_H * lH_abs, lA)
        lin_midplane.append({
            "label": f"{dmode}_ZAMS_b100_40x17_midplane",
            "r_au": r["mid_worst_r_au"],
            "Lambda_O": lO, "Lambda_H": r["mid_worst_LH"], "Lambda_AD": lA,
            "sigma_full_pos": sp, "K_full_pos": Kp,
            "sigma_full_neg": sn, "K_full_neg": Kn,
            "pct_diff_pos": float(100.0 * (sp - 0.75) / 0.75),
            "pct_diff_neg": float(100.0 * (sn - 0.75) / 0.75),
        })

    # Global worst sweep point
    w = min(d1a["sweep"], key=lambda x: x["min_Lambda_any"])
    lO_w, lH_w, lA_w = w["worst_LO"], abs(w["worst_LH"]), w["worst_LAD"]
    sp_w, Kp_w = _mg(lO_w, +lH_w, lA_w)
    sn_w, Kn_w = _mg(lO_w, -lH_w, lA_w)
    lin_worst = {
        "M_star": w["M_star"], "Mdot": w["Mdot"], "beta": w["beta"], "disk_mode": w["disk_mode"],
        "r_au": w["worst_r_au"], "zH": w["worst_zH"], "nH": w["worst_nH"], "T": w["worst_T"],
        "Lambda_O": lO_w, "Lambda_H": lH_w, "Lambda_AD": lA_w,
        "sigma_full_pos": sp_w, "K_full_pos": Kp_w,
        "sigma_full_neg": sn_w, "K_full_neg": Kn_w,
        "pct_diff_pos": float(100.0 * (sp_w - 0.75) / 0.75),
        "pct_diff_neg": float(100.0 * (sn_w - 0.75) / 0.75),
    }
    print("=== Linear Hall-AD-Ohmic MRI Growth Rates (selected 1A worst cells) ===")
    print(f"  {'label':38s} {'LO':>8s} {'|LH|':>8s} {'LAD':>8s} {'sig+':>6s} {'K+':>6s} {'sig-':>6s} {'K-':>6s} {'d%+':>7s} {'d%-':>7s}")
    for c in lin_cases:
        if c["toggle"] in ("T1_noLi_noRad", "T4_Li_EUV_LW", "T5_Full"):
            print(f"  {c['label']:38s} {c['Lambda_O']:8.2e} {abs(c['Lambda_H']):8.2e} {c['Lambda_AD']:8.2e} "
                  f"{c['sigma_full_pos']:6.3f} {c['K_full_pos']:6.3f} {c['sigma_full_neg']:6.3f} {c['K_full_neg']:6.3f} "
                  f"{c['pct_diff_pos']:+6.1f}% {c['pct_diff_neg']:+6.1f}%")
    for c in lin_midplane:
        print(f"  {c['label']:38s} {c['Lambda_O']:8.2e} {abs(c['Lambda_H']):8.2e} {c['Lambda_AD']:8.2e} "
              f"{c['sigma_full_pos']:6.3f} {c['K_full_pos']:6.3f} {c['sigma_full_neg']:6.3f} {c['K_full_neg']:6.3f} "
              f"{c['pct_diff_pos']:+6.1f}% {c['pct_diff_neg']:+6.1f}%")
    print(f"  GLOBAL WORST ({lin_worst['disk_mode']} M={lin_worst['M_star']} Mdot={lin_worst['Mdot']:.0e} beta={lin_worst['beta']:.0f} r={lin_worst['r_au']:.1f}au z/H={lin_worst['zH']:.1f}): "
          f"LO={lO_w:.2e} |LH|={lH_w:.2e} LAD={lA_w:.2e} sig+={sp_w:.3f} ({lin_worst['pct_diff_pos']:+.1f}%) sig-={sn_w:.3f} ({lin_worst['pct_diff_neg']:+.1f}%)")

    # 2D map in (log10 |Lambda_H|, log10 Lambda_AD) for Figure 3
    lh_g = np.geomspace(0.05, 1e3, 41)
    la_g = np.geomspace(0.05, 1e3, 41)
    sig_pos_2d = np.zeros((len(la_g), len(lh_g)))
    sig_neg_2d = np.zeros((len(la_g), len(lh_g)))
    for ia, la in enumerate(la_g):
        for ih, lh in enumerate(lh_g):
            sig_pos_2d[ia, ih] = lm.max_mri_growth(np.inf, +lh, la, n_k=140)["sigma_max"]
            sig_neg_2d[ia, ih] = lm.max_mri_growth(np.inf, -lh, la, n_k=140)["sigma_max"]

    # 2. C++ solver verification benchmark log
    print("\n=== C++ Shearing-Box Unit Verification ===")
    unit_tests = {"diff": [], "whistler": [], "num_eta": [], "mri_lin": []}
    for nx in (32, 64, 128):
        unit_tests["diff"].append(run_cmd([BIN, "diff_test", str(nx), "ohmic"], 1))
        unit_tests["diff"].append(run_cmd([BIN, "diff_test", str(nx), "ad_perp"], 1))
        unit_tests["num_eta"].append(run_cmd([BIN, "num_eta_test", str(nx)], 1))
    unit_tests["diff"].append(run_cmd([BIN, "diff_test", "64", "ad_par"], 1))
    for nz in (64, 128):
        unit_tests["whistler"].append(run_cmd([BIN, "whistler_test", str(nz)], 1))
    for name, b0, eO, eH, eAD in [
        ("Ideal",  0.1, 0.0,   0.0,   0.0),
        ("Ohmic",  0.1, 0.01,  0.0,   0.0),
        ("AD",     0.1, 0.0,   0.0,   0.01),
        ("Hall+",  0.1, 0.0,   0.01,  0.0),
        ("Hall-", -0.1, 0.0,   0.01,  0.0),
        ("All+",   0.1, 0.003, 0.005, 0.004),
        ("All-",  -0.1, 0.003, 0.005, 0.004),
    ]:
        out = run_cmd([BIN, "mri_lin_test", "128", str(b0), str(eO), str(eH), str(eAD), "16.0"], 2)
        m = re.search(r"sigma_meas=([-\d.]+)", out)
        meas = float(m.group(1))
        lO = b0**2 / eO if eO > 0 else np.inf
        lA = b0**2 / eAD if eAD > 0 else np.inf
        lH = ((1.0 if b0 > 0 else -1.0) * b0**2 / eH) if eH > 0 else np.inf
        an = lm.mri_growth_rate(0.65, lO, lH, lA)
        rel = abs(meas - an) / an
        unit_tests["mri_lin"].append({"case": name, "analytic": an, "cpp": meas, "rel_err": rel})
        print(f"  MRI_LIN(128) {name:6s}: an={an:.5f} cpp={meas:.5f} rel_err={rel:.3e}")

    eta_num = {}
    for line in unit_tests["num_eta"]:
        m = re.search(r"nx=(\d+).*eta_num=([\deE.+-]+)", line)
        eta_num[int(m.group(1))] = float(m.group(2))

    # 3. Stratified 2D axisymmetric shearing-box suite (illustrative order-unity test bracket:
    #    beta_0=100, Lambda_O=10, |Lambda_H|=1.0, Lambda_AD=1.5 — chosen to resolve all three terms
    #    well above eta_num without prohibitive explicit subcycling; NOT matched to the AD-dominated
    #    outer-disk worst cells of 1A). All 64x192 runs integrated to t_end=40 Omega_K^-1.
    b0_mag = float(np.sqrt(2.0 / 100.0))  # 0.141421 (beta_mid = 100)
    box_specs = [
        ("ideal_64",         64,  192, +b0_mag, 0.0,            0.0,           0.0,            40.0),
        ("highlam_ctrl_64",  64,  192, +b0_mag, b0_mag**2/1e3,  b0_mag**2/1e3, b0_mag**2/1e3,  22.0),
        ("bracket_pos_64",   64,  192, +b0_mag, b0_mag**2/10.0, b0_mag**2/1.0, b0_mag**2/1.5,  40.0),
        ("bracket_neg_64",   64,  192, -b0_mag, b0_mag**2/10.0, b0_mag**2/1.0, b0_mag**2/1.5,  40.0),
        ("bracket_ad_64",    64,  192, +b0_mag, 0.0,            0.0,           b0_mag**2/1.5,  40.0),
        ("bracket_hallp_64", 64,  192, +b0_mag, 0.0,            b0_mag**2/1.0, 0.0,            40.0),
        ("bracket_halln_64", 64,  192, -b0_mag, 0.0,            b0_mag**2/1.0, 0.0,            22.0),
        ("ideal_128",       128,  384, +b0_mag, 0.0,            0.0,           0.0,            22.0),
        ("bracket_pos_128", 128,  384, +b0_mag, b0_mag**2/10.0, b0_mag**2/1.0, b0_mag**2/1.5,  22.0),
    ]
    print("\n=== 2D Stratified Shearing-Box Suite (illustrative order-unity bracket: beta_0=100, LO=10, |LH|=1.0, LAD=1.5) ===")
    box_results = {}
    for name, nx, nz, b0, eO, eH, eAD, t_end_target in box_specs:
        csv_p = os.path.join(BASE_DIR, f"sb_{name}.csv")
        rt = 0.0
        if not os.path.exists(csv_p):
            ts = time.time()
            run_cmd([BIN, "box", str(nx), str(nz), f"{b0:.6f}", f"{eO:.6e}", f"{eH:.6e}", f"{eAD:.6e}", f"{t_end_target:.1f}", csv_p], 2)
            rt = time.time() - ts
        diag = analyze_box(csv_p)
        diag["nx"] = nx; diag["nz"] = nz; diag["b0"] = b0
        diag["eta_O"] = eO; diag["eta_H"] = eH; diag["eta_AD"] = eAD
        diag["eta_over_eta_num"] = max(eO, eH, eAD) / eta_num[nx]
        diag["runtime_s"] = rt
        box_results[name] = diag
        sig_s = f"{diag['sigma_lin']:.4f}" if diag["sigma_lin"] is not None else "  n/a "
        t01_s = f"{diag['t_aM_0p1']:5.2f}" if diag["t_aM_0p1"] is not None else "  n/a"
        t10_s = f"{diag['t_aM_1p0']:5.2f}" if diag["t_aM_1p0"] is not None else "  n/a"
        tr5_s = f"{diag['t_rho_0p5']:5.2f}" if diag["t_rho_0p5"] is not None else "  n/a"
        trf_s = f"{diag['t_rho_floor']:5.2f}" if diag["t_rho_floor"] is not None else "  n/a"
        print(f"  {name:16s} t_end={diag['t_end']:4.1f} sig={sig_s} t(aM>=0.1)={t01_s} t(>=1)={t10_s} t(rho<=0.5)={tr5_s} t(floor)={trf_s} pk_aM={diag['peak_alpha_M']:6.2f}@{diag['t_peak_alpha_M']:5.2f} pk_em={diag['peak_emag']:.3f}@{diag['t_peak_emag']:5.2f} min_rho={diag['min_rho_mid']:.4f} divB={diag['max_divB']:.2e}")

    out = {
        "linear_cases": lin_cases,
        "linear_midplane": lin_midplane,
        "linear_global_worst": lin_worst,
        "grid_2d": {
            "log10_Lambda_H": np.log10(lh_g).tolist(),
            "log10_Lambda_AD": np.log10(la_g).tolist(),
            "sigma_pos": sig_pos_2d.tolist(),
            "sigma_neg": sig_neg_2d.tolist(),
        },
        "unit_tests": unit_tests,
        "eta_num": {str(k): v for k, v in eta_num.items()},
        "box_regime": {
            "name": "illustrative_order_unity_bracket",
            "note": "Illustrative order-unity test bracket chosen to resolve Ohmic, Hall, and AD simultaneously above eta_num; does NOT match the strongly AD-dominated outer-disk worst zones of Sub-question 1A.",
            "b0": b0_mag, "beta": 100.0, "LO": 10.0, "LH": 1.0, "LAD": 1.5,
        },
        "box_results": box_results,
        "elapsed_s": time.time() - t0,
    }
    with open(os.path.join(BASE_DIR, "subq1b_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved subq1b_results.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
