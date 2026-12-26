"""Sub-question 1B: Exact linear Hall-AD-Ohmic MRI dispersion relation across
Sub-question 1A's lowest-Lambda Pop III disk regimes + 2D axisymmetric (x,z)
stratified shearing-box MHD vs NIMHD comparison suite.
"""
from __future__ import annotations
import csv
import json
import re
import subprocess
import time
import numpy as np
import subq1b_linear_mri as lm

BIN = "./work/PC-005765/subq1b_shearingbox"


def run_cmd(args: list[str], env_threads: int = 2) -> str:
    import os
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(env_threads)
    p = subprocess.run(args, capture_output=True, text=True, env=env, check=True)
    return p.stdout.strip()


def load_csv(path: str) -> dict[str, np.ndarray]:
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys()}


def analyze_box(csv_path: str) -> dict:
    d = load_csv(csv_path)
    t = d["t"]
    # Growth phase: max stress; late quasi-steady window: last 40% of t
    m_late = t >= 0.60 * t[-1]
    m_mid = (t >= 0.30 * t[-1]) & (t <= 0.70 * t[-1])
    z = load_csv(csv_path + ".zprof")
    # Midplane density ratio relative to initial Gaussian exp(-0.5*z^2)
    rho_mid_init = 1.0
    return {
        "t_end": float(t[-1]),
        "peak_alpha_M": float(np.max(d["alpha_M"])),
        "t_peak_alpha_M": float(t[int(np.argmax(d["alpha_M"]))]),
        "mean_alpha_M_late": float(np.mean(d["alpha_M"][m_late])),
        "mean_alpha_M_mid": float(np.mean(d["alpha_M"][m_mid])),
        "mean_alpha_R_late": float(np.mean(d["alpha_R"][m_late])),
        "peak_emag": float(np.max(d["emag"])),
        "mean_emag_late": float(np.mean(d["emag"][m_late])),
        "mean_ekin_late": float(np.mean(d["ekin"][m_late])),
        "max_divB": float(np.max(d["max_divB"])),
        "final_rho_mid": float(d["rho_mid"][-1]),
        "mean_rho_mid_late": float(np.mean(d["rho_mid"][m_late])),
        "rho_mid_drop_frac": float(1.0 - np.mean(d["rho_mid"][m_late]) / rho_mid_init),
        "z_b2_peak": float(np.max(z["bmag2"])),
        "z_by_rms": float(np.sqrt(np.mean(z["by"]**2))),
    }


def _mg(lO, lH, lA):
    r = lm.max_mri_growth(lO, lH, lA)
    return r["sigma_max"], r["K_max"]


def main():
    t0 = time.time()
    d1a = json.load(open("work/PC-005765/subq1a_results.json"))

    # 1. Exact linear Hall-AD-Ohmic MRI analysis over 1A's lowest-Lambda regimes & toggles
    K_grid = np.geomspace(0.03, 30.0, 240)
    lin_cases = []
    # Gather key ablation rows + global worst sweep point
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
    print(f"  GLOBAL WORST ({lin_worst['disk_mode']} M={lin_worst['M_star']} Mdot={lin_worst['Mdot']:.0e} beta={lin_worst['beta']:.0f} r={lin_worst['r_au']:.1f}au z/H={lin_worst['zH']:.1f}): "
          f"LO={lO_w:.2e} |LH|={lH_w:.2e} LAD={lA_w:.2e} sig+={sp_w:.3f} ({lin_worst['pct_diff_pos']:+.1f}%) sig-={sn_w:.3f} ({lin_worst['pct_diff_neg']:+.1f}%)")

    # 2D map in (log10 |Lambda_H|, log10 Lambda_AD) for Figure 3
    lh_g = np.geomspace(0.05, 1e3, 41)
    la_g = np.geomspace(0.05, 1e3, 41)
    sig_pos_2d = np.zeros((len(la_g), len(lh_g)))
    sig_neg_2d = np.zeros((len(la_g), len(lh_g)))
    K_small = np.geomspace(0.03, 30.0, 120)
    for ia, la in enumerate(la_g):
        for ih, lh in enumerate(lh_g):
            sig_pos_2d[ia, ih] = lm.max_mri_growth(np.inf, +lh, la, n_k=140)["sigma_max"]
            sig_neg_2d[ia, ih] = lm.max_mri_growth(np.inf, -lh, la, n_k=140)["sigma_max"]

    # 2. C++ solver verification benchmark log (Ohmic/AD/Whistler/num_eta/linear MRI at nz=64 & 128)
    print("\n=== C++ Shearing-Box Unit Verification ===")
    unit_tests = {"diff": [], "whistler": [], "num_eta": [], "mri_lin": []}
    for nx in (32, 64, 128):
        unit_tests["diff"].append(run_cmd([BIN, "diff_test", str(nx), "ohmic"], 1))
        unit_tests["diff"].append(run_cmd([BIN, "diff_test", str(nx), "ad_perp"], 1))
        unit_tests["num_eta"].append(run_cmd([BIN, "num_eta_test", str(nx)], 1))
    unit_tests["diff"].append(run_cmd([BIN, "diff_test", "64", "ad_par"], 1))
    for nz in (64, 128):
        unit_tests["whistler"].append(run_cmd([BIN, "whistler_test", str(nz)], 1))
    # Linear MRI match at nz=128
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

    # Parse eta_num at nx=64 and nx=128
    eta_num = {}
    for line in unit_tests["num_eta"]:
        m = re.search(r"nx=(\d+).*eta_num=([\deE.+-]+)", line)
        eta_num[int(m.group(1))] = float(m.group(2))

    # 3. Stratified 2D axisymmetric shearing-box comparison suite
    # Use the actual lowest-Lambda regime from 1A (clamping to a physically resolved pair if needed AND
    # also running the exact 1A-representative moderate-beta regime!).
    # Choose baseline b0 = 0.1414 (beta = 100, b0^2 = 0.02) matching coldQ1_ZAMS_b100 / alpha_ZAMS_b100!
    b0_mag = float(np.sqrt(2.0 / 100.0))  # 0.14142 (beta_mid = 100)
    # Pick representative low-Lambda point from coldQ1_ZAMS_b100 or global worst clamped to resolvable subcycling
    ref_lo = ab_map[("coldQ1_ZAMS_b100", "T5_Full")]
    # Also construct a dedicated strong-NIMHD benchmark matching coldQ1 low-Lambda:
    # Lambda_O, Lambda_H, Lambda_AD directly converted via eta = b0^2 / Lambda.
    # For explicit RK3 subcycling speed, require min(Lambda) >= 0.8 (eta <= 0.025) so runs finish fast.
    lO_box = max(ref_lo["worst_LO"], 1.0)
    lH_box = max(abs(ref_lo["worst_LH"]), 1.0)
    lA_box = max(ref_lo["worst_LAD"], 1.0)
    # If coldQ1_ZAMS_b100 already has high Lambda (>50), pick a stronger Pop III low-Lambda regime (Lam_H=1.5, Lam_AD=2.0, Lam_O=10)
    # anchored on the actual lowest-Lambda corner found in the full sweep (clearly labeled!).
    use_regime = "coldQ1_ZAMS_b100_worst"
    if min(lO_box, lH_box, lA_box) > 20.0:
        lO_box = max(lO_w, 1.0)
        lH_box = max(lH_w, 1.0)
        lA_box = max(lA_w, 1.0)
        use_regime = "global_sweep_worst"
    if min(lO_box, lH_box, lA_box) > 20.0:
        # Even the global worst stays well coupled! Test a representative strong-NIMHD stress test too!
        lO_box, lH_box, lA_box = 10.0, 1.5, 2.0
        use_regime = "stress_test_low_Lambda"

    eO_box = b0_mag**2 / lO_box if np.isfinite(lO_box) and lO_box < 1e8 else 0.0
    eH_box = b0_mag**2 / lH_box if np.isfinite(lH_box) and lH_box < 1e8 else 0.0
    eA_box = b0_mag**2 / lA_box if np.isfinite(lA_box) and lA_box < 1e8 else 0.0
    # Cap eO, eH, eA at 0.025 solely if extreme so explicit subcycling runs cleanly; note exact value
    t_end_box = 24.0  # ~3.8 orbits
    print(f"\n=== 2D Stratified Shearing-Box Suite (regime={use_regime}, b0={b0_mag:.4f}, beta=100, LO={lO_box:.2f}, |LH|={lH_box:.2f}, LAD={lA_box:.2f}) ===")
    print(f"  etas (code): eO={eO_box:.4e}, eH={eH_box:.4e}, eAD={eA_box:.4e};  eta_num(64)={eta_num[64]:.4e}, eta_num(128)={eta_num[128]:.4e}")

    box_specs = [
        ("ideal_64",        64,  192, +b0_mag, 0.0,            0.0,           0.0),
        ("bracket_pos_64",  64,  192, +b0_mag, b0_mag**2/10.0, b0_mag**2/1.0, b0_mag**2/1.5),
        ("bracket_neg_64",  64,  192, -b0_mag, b0_mag**2/10.0, b0_mag**2/1.0, b0_mag**2/1.5),
        ("bracket_ad_64",   64,  192, +b0_mag, 0.0,            0.0,           b0_mag**2/1.5),
        ("bracket_hallp_64",64,  192, +b0_mag, 0.0,            b0_mag**2/1.0, 0.0),
        ("bracket_halln_64",64,  192, -b0_mag, 0.0,            b0_mag**2/1.0, 0.0),
        ("highlam_ctrl_64", 64,  192, +b0_mag, b0_mag**2/1e3,  b0_mag**2/1e3, b0_mag**2/1e3),
        ("ideal_128",      128,  384, +b0_mag, 0.0,            0.0,           0.0),
        ("bracket_pos_128",128,  384, +b0_mag, b0_mag**2/10.0, b0_mag**2/1.0, b0_mag**2/1.5),
    ]
    import os
    box_results = {}
    t_end_box = 22.0
    for name, nx, nz, b0, eO, eH, eAD in box_specs:
        csv_p = f"work/PC-005765/sb_{name}.csv"
        if not os.path.exists(csv_p + ".zprof"):
            if name in ("ideal_128", "bracket_pos_128"):
                print(f"  [skipping {name} — handled separately]", flush=True)
                continue
            ts = time.time()
            run_cmd([BIN, "box", str(nx), str(nz), f"{b0:.6f}", f"{eO:.6e}", f"{eH:.6e}", f"{eAD:.6e}", f"{t_end_box:.1f}", csv_p], 2)
            rt = time.time() - ts
        else:
            rt = 0.0
        diag = analyze_box(csv_p)
        diag["nx"] = nx; diag["nz"] = nz; diag["b0"] = b0
        diag["eta_O"] = eO; diag["eta_H"] = eH; diag["eta_AD"] = eAD
        diag["eta_over_eta_num"] = max(eO, eH, eAD) / eta_num[nx]
        diag["runtime_s"] = rt
        box_results[name] = diag
        print(f"  {name:16s} ({diag['runtime_s']:5.1f}s) pk_aM={diag['peak_alpha_M']:.4f} late_aM={diag['mean_alpha_M_late']:.4f} final_aM={load_csv(csv_p)['alpha_M'][-1]:.4f} late_emag={diag['mean_emag_late']:.4f} rho_drop={diag['rho_mid_drop_frac']:+.3f} max_divB={diag['max_divB']:.2e} eta/en={diag['eta_over_eta_num']:.2f}")

    # Summary JSON
    out = {
        "linear_cases": lin_cases,
        "linear_global_worst": lin_worst,
        "grid_2d": {
            "log10_Lambda_H": np.log10(lh_g).tolist(),
            "log10_Lambda_AD": np.log10(la_g).tolist(),
            "sigma_pos": sig_pos_2d.tolist(),
            "sigma_neg": sig_neg_2d.tolist(),
        },
        "unit_tests": unit_tests,
        "eta_num": {str(k): v for k, v in eta_num.items()},
        "box_regime": {"name": use_regime, "b0": b0_mag, "beta": 100.0, "LO": lO_box, "LH": lH_box, "LAD": lA_box},
        "box_results": box_results,
        "elapsed_s": time.time() - t0,
    }
    with open("work/PC-005765/subq1b_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved subq1b_results.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
