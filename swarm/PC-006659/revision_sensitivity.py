#!/usr/bin/env python3
"""
Revision sensitivity & energy-budget verification suite for PC-006659.

Addresses the two review requests using the exact unmodified C++17 solver
(`sim_reconnection.cpp`, compiled with -O3 -std=c++17 -fopenmp):
  1. Energy-budget accounting & sub-1 m_i v_A^2 weak-drive test-particle check:
     - Computes exact available upstream magnetic energy (0.5 m_i v_A^2),
       upstream reconnection electromagnetic enthalpy (1.0 m_i v_A^2 per pair),
       and imposed turbulent magnetic fluctuation energy per particle (0.168 m_i v_A^2
       at z=0 for baseline Band I+II) for every configuration.
     - Runs a weak-drive regime (E_rec=0.05, turb_scale=0.0, 0.15, 0.25, with and
       without Band I, plus Band I/II/III proton ablations and m_i/m_e=1836.15 electrons)
       where total proton + electron gain stays within or near <= 1.0 m_i v_A^2.
  2. Band I current-sheet / flapping amplitude sensitivity sweep:
     - Scan A (dB_I-only): varies Band I dB/B0 in {0.553, 0.35, 0.15, 0.0553, 0.0}
       while holding dE'_perp,I = 0.428 and Bands II-IV fixed (directly reproducing and
       extending the reviewer's 10x reduction check, showing the inductive-to-electrostatic
       shift in sim_reconnection.cpp).
     - Scan B (coupled Band I): scales BOTH (dB_I, dE'_perp,I) by f_B1 in {1.0, 0.65, 0.35, 0.10, 0.0}
       with band_mask=15 so Band II-IV modes/phases remain strictly identical (f_B1=0 removes
       Band I cleanly without changing the Band II-IV realization).
     - Multi-seed (8-seed proton, 4-seed electron) paired Boris + Littlejohn GC ensembles
       across key Band I levels for both protons and physical-mass-ratio (m_i/m_e = 1836.15) electrons.

Outputs (written beside this script):
  - revision_sensitivity.json
  - band1_sensitivity.csv
  - budget_regime.csv
"""
import csv
import json
import os
import subprocess
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR) if os.path.basename(SCRIPT_DIR) == "submission" else SCRIPT_DIR
TMP_DIR = os.path.join(ROOT_DIR, ".tmp", "PC-006659")
BIN = os.path.join(TMP_DIR, "sim_reconnection")
CACHE_DIR = os.path.join(TMP_DIR, "rev_runs")
SRC = os.path.join(SCRIPT_DIR, "sim_reconnection.cpp")

OUT_JSON = os.path.join(SCRIPT_DIR, "revision_sensitivity.json")
OUT_B1_CSV = os.path.join(SCRIPT_DIR, "band1_sensitivity.csv")
OUT_WK_CSV = os.path.join(SCRIPT_DIR, "budget_regime.csv")

MMS_DB = [0.553, 0.176, 0.00608, 0.00047]
MMS_DE = [0.428, 0.540, 0.332, 0.0175]
N_THREADS = str(min(os.cpu_count() or 2, 2))


def compile_solver():
    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(CACHE_DIR, exist_ok=True)
    if os.path.isfile(BIN) and os.path.getmtime(BIN) >= os.path.getmtime(SRC):
        return
    cmd = [
        "g++", "-O3", "-march=native", "-fno-math-errno", "-fno-trapping-math",
        "-std=c++17", "-fopenmp", SRC, "-o", BIN
    ]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def mag_fluc_energy(dB_list, turb_scale=1.0, band_mask=15):
    """Imposed turbulent magnetic energy per particle at z=0: 0.5 * sum_b (dB_b * scale)^2 [m_i v_A^2]."""
    return float(0.5 * sum((db * turb_scale) ** 2 for idx, db in enumerate(dB_list) if (band_mask & (1 << idx))))


def run_case(name, extra_args, dB_list, dE_list, turb_scale=1.0, band_mask=15):
    cache_file = os.path.join(CACHE_DIR, f"{name}.json")
    if os.path.isfile(cache_file) and os.path.getsize(cache_file) > 50:
        with open(cache_file) as f:
            data = json.load(f)
    else:
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = N_THREADS
        env["OPENBLAS_NUM_THREADS"] = "1"
        env["MKL_NUM_THREADS"] = "1"
        env["NUMEXPR_NUM_THREADS"] = "1"
        cmd = [BIN] + extra_args
        t0 = time.time()
        out = subprocess.check_output(cmd, env=env, text=True)
        dt = time.time() - t0
        data = json.loads(out)
        data["_wall_sec"] = round(dt, 2)
        with open(cache_file, "w") as f:
            json.dump(data, f, indent=2)
    data["imposed_dB_band"] = list(dB_list)
    data["imposed_dE_perp_band"] = list(dE_list)
    data["budget"] = {
        "upstream_mag_energy_per_pair": 0.5,
        "reconnection_enthalpy_per_pair": 1.0,
        "imposed_turb_mag_energy_z0": round(mag_fluc_energy(dB_list, turb_scale, band_mask), 6),
        "imposed_band1_mag_energy_z0": round(0.5 * (dB_list[0] * turb_scale) ** 2 if (band_mask & 1) else 0.0, 6),
        "imposed_band2_mag_energy_z0": round(0.5 * (dB_list[1] * turb_scale) ** 2 if (band_mask & 2) else 0.0, 6),
    }
    b = data["boris"]
    g = data.get("gc")
    gdE = g["mean_dE"] if g else float("nan")
    ratio = b["mean_dE"] / gdE if (g and abs(gdE) > 1e-12) else float("nan")
    s_far = b["slabs"][-1]
    print(f"  [OK {data.get('_wall_sec', 0):5.1f}s] {name:28s} | u_dB={data['budget']['imposed_turb_mag_energy_z0']:.4f} "
          f"| B_dE={b['mean_dE']:.4f} GC_dE={gdE:.4f} B/GC={ratio:.3f} "
          f"| Wmu={b['work']['W_mu']:.4f} Wnad={b['work']['W_nonad']:.4f} "
          f"| far_bulk={s_far['frac_bulk']*100:4.1f}% | err={b['max_E_id_err']:.1e}", flush=True)
    return data


def p_args(dB, dE, N_p=8000, N_k=64, dt_omega=0.02, T_max=50.0, E_rec=0.10,
           turb_scale=1.0, band_mask=15, seed=42, run_gc=1, omega_cap=0.0):
    args = [
        "--mode", "run", "--species", "proton",
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", "0.10", "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", str(E_rec),
        "--L_x", "40", "--turb_scale", str(turb_scale), "--band_mask", str(band_mask),
        "--field_mode", "0", "--N_k", str(N_k), "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", str(T_max), "--seed", str(seed),
        "--run_gc", str(run_gc), "--diag_stride", "1",
        "--dB"] + [str(x) for x in dB] + ["--dE_perp"] + [str(x) for x in dE]
    if omega_cap > 0.0:
        args += ["--omega_cap", str(omega_cap)]
    return args


def e_args(dB, dE, mass_ratio=1836.15, N_p=600, N_k=64, dt_omega=0.08, T_max=1.8,
           E_rec=0.10, turb_scale=1.0, band_mask=15, seed=42, run_gc=1, diag_stride=6):
    return [
        "--mode", "run", "--species", "electron", "--mass_ratio", str(mass_ratio),
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", "0.10", "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", str(E_rec),
        "--L_x", "40", "--turb_scale", str(turb_scale), "--band_mask", str(band_mask),
        "--field_mode", "0", "--N_k", str(N_k), "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", str(T_max), "--seed", str(seed),
        "--run_gc", str(run_gc), "--diag_stride", str(diag_stride),
        "--dB"] + [str(x) for x in dB] + ["--dE_perp"] + [str(x) for x in dE]


def summarize_ensemble(runs, seeds, dB_list, dE_list):
    def ms(vals):
        a = np.asarray(vals, dtype=float)
        return [round(float(np.mean(a)), 5), round(float(np.std(a, ddof=1) / np.sqrt(len(a))), 5)]
    b_dE = [r["boris"]["mean_dE"] for r in runs]
    g_dE = [r["gc"]["mean_dE"] for r in runs]
    ratios = [r["boris"]["mean_dE"] / max(r["gc"]["mean_dE"], 1e-12) for r in runs]
    Wmus = [r["boris"]["work"]["W_mu"] for r in runs]
    Wnads = [r["boris"]["work"]["W_nonad"] for r in runs]
    lnmus = [r["boris"]["mu_breaking"]["rms_lnmu"] for r in runs]
    far_bulk = [r["boris"]["slabs"][-1]["frac_bulk"] for r in runs]
    inner_ratio = [r["boris"]["slabs"][0]["W_tot"] / max(r["gc"]["slabs"][0]["W_tot"], 1e-12) for r in runs]
    return {
        "n_seeds": len(seeds),
        "seeds": seeds,
        "imposed_dB_band": list(dB_list),
        "imposed_dE_perp_band": list(dE_list),
        "imposed_turb_mag_energy_z0": round(mag_fluc_energy(dB_list), 6),
        "boris_dE_mean_sem": ms(b_dE),
        "boris_dE_seeds": [round(x, 5) for x in b_dE],
        "gc_dE_mean_sem": ms(g_dE),
        "gc_dE_seeds": [round(x, 5) for x in g_dE],
        "boris_over_gc_mean_sem": ms(ratios),
        "boris_over_gc_seeds": [round(x, 4) for x in ratios],
        "ratio_of_means": round(float(np.mean(b_dE) / np.mean(g_dE)), 4),
        "W_mu_mean_sem": ms(Wmus),
        "W_nonad_mean_sem": ms(Wnads),
        "rms_lnmu_mean_sem": ms(lnmus),
        "far_slab_frac_bulk_mean_sem": ms(far_bulk),
        "inner_slab_boris_over_gc_mean_sem": ms(inner_ratio),
        "inner_slab_boris_over_gc_seeds": [round(x, 4) for x in inner_ratio],
    }


def extract_row(label, scan_type, data):
    p = data["params"]
    b = data["boris"]
    g = data.get("gc")
    gdE = g["mean_dE"] if g else float("nan")
    ratio = b["mean_dE"] / gdE if (g and abs(gdE) > 1e-12) else float("nan")
    s0 = b["slabs"][0]
    sf = b["slabs"][-1]
    gs0 = g["slabs"][0] if g else None
    in_ratio = s0["W_tot"] / gs0["W_tot"] if (gs0 and abs(gs0["W_tot"]) > 1e-12) else float("nan")
    return [
        label, scan_type, p["species"], p["mass_ratio"], p["N_p"], p["E_rec"], p["turb_scale"],
        data["imposed_dB_band"][0], data["imposed_dE_perp_band"][0],
        f"{data['budget']['imposed_turb_mag_energy_z0']:.6f}",
        f"{b['mean_dE']:.5f}", f"{gdE:.5f}" if g else "", f"{ratio:.4f}" if g else "",
        f"{b['work']['W_mu']:.5f}", f"{b['work']['W_nonad']:.5f}", f"{b['work']['W_demag']:.5f}",
        f"{b['mu_breaking']['rms_lnmu']:.4f}", f"{b['final_dist']['E_p99_over_T0']:.2f}",
        f"{sf['frac_bulk']:.4f}", f"{sf['frac_th_core']:.4f}", f"{sf['frac_nt_core']:.4f}",
        f"{in_ratio:.4f}" if g else "", f"{b['max_E_id_err']:.2e}",
    ]


def main():
    t_start = time.time()
    compile_solver()

    # Load baseline reference runs from sim_results.json so baseline matches bit-for-bit
    sim_path = os.path.join(SCRIPT_DIR, "sim_results.json")
    with open(sim_path) as f:
        orig_sim = json.load(f)

    results = {
        "energy_budget_reference": {
            "normalization": "Upstream ion units: B0=1, n0=1, m_i=1, v_A=B0/sqrt(mu0 n0 m_i)=1, energy unit m_i v_A^2 = B0^2/(mu0 n0)",
            "upstream_magnetic_energy_per_pair": 0.5,
            "available_reconnection_em_enthalpy_per_pair": 1.0,
            "initial_thermal_energy_proton_beta0p20": 0.15,
            "initial_thermal_energy_electron_beta0p05": 0.0375,
            "baseline_imposed_mag_energy_z0_band1": round(0.5 * MMS_DB[0] ** 2, 6),
            "baseline_imposed_mag_energy_z0_band2": round(0.5 * MMS_DB[1] ** 2, 6),
            "baseline_imposed_mag_energy_z0_band3": round(0.5 * MMS_DB[2] ** 2, 8),
            "baseline_imposed_mag_energy_z0_band4": round(0.5 * MMS_DB[3] ** 2, 9),
            "baseline_imposed_mag_energy_z0_band1_plus_2": round(0.5 * (MMS_DB[0] ** 2 + MMS_DB[1] ** 2), 6),
            "baseline_imposed_mag_energy_z0_total": round(mag_fluc_energy(MMS_DB), 6),
        },
        "proton_band1_dB_only": {},
        "proton_band1_coupled": {},
        "proton_band1_8seed_ensembles": {},
        "weak_drive_budget_regime": {},
        "electron_mr1836_band1_and_budget": {},
    }

    # Include baseline reference in results with budget attached
    p_base = json.loads(json.dumps(orig_sim["proton"]["base_full"]))
    p_base["imposed_dB_band"] = list(MMS_DB)
    p_base["imposed_dE_perp_band"] = list(MMS_DE)
    p_base["budget"] = {
        "upstream_mag_energy_per_pair": 0.5,
        "reconnection_enthalpy_per_pair": 1.0,
        "imposed_turb_mag_energy_z0": round(mag_fluc_energy(MMS_DB), 6),
        "imposed_band1_mag_energy_z0": round(0.5 * MMS_DB[0] ** 2, 6),
        "imposed_band2_mag_energy_z0": round(0.5 * MMS_DB[1] ** 2, 6),
    }
    results["proton_band1_dB_only"]["dB1_0p553_baseline"] = p_base
    results["proton_band1_coupled"]["fB1_1p00_baseline"] = p_base

    print("\n=== 1. PROTON BAND I dB-ONLY SWEEP (dE'_perp,I = 0.428 FIXED, seed=42) ===", flush=True)
    for tag, db1, n_p in [
        ("dB1_0p35_only", 0.35, 8000),
        ("dB1_0p15_only", 0.15, 8000),
        ("dB1_0p0553_only", 0.0553, 16000),
        ("dB1_0p0_only", 0.0, 8000),
    ]:
        dB = [db1, MMS_DB[1], MMS_DB[2], MMS_DB[3]]
        results["proton_band1_dB_only"][tag] = run_case(
            f"p_{tag}", p_args(dB, MMS_DE, N_p=n_p, seed=42, run_gc=1), dB, MMS_DE
        )

    print("\n=== 2. PROTON BAND I COUPLED (dB_I, dE'_perp,I) SWEEP (band_mask=15, seed=42) ===", flush=True)
    for tag, frac, n_p in [
        ("fB1_0p65", 0.65, 8000),
        ("fB1_0p35", 0.35, 8000),
        ("fB1_0p10", 0.10, 8000),
        ("fB1_0p00_zeroB1", 0.0, 16000),
    ]:
        dB = [round(MMS_DB[0] * frac, 6), MMS_DB[1], MMS_DB[2], MMS_DB[3]]
        dE = [round(MMS_DE[0] * frac, 6), MMS_DE[1], MMS_DE[2], MMS_DE[3]]
        results["proton_band1_coupled"][tag] = run_case(
            f"p_{tag}", p_args(dB, dE, N_p=n_p, seed=42, run_gc=1), dB, dE
        )

    print("\n=== 3. PROTON 8-SEED PAIRED BORIS+GC ENSEMBLES ACROSS BAND I LEVELS (N_p=2000) ===", flush=True)
    seeds_8 = [11, 22, 33, 42, 77, 137, 256, 2026]
    seeds_4 = [11, 42, 137, 2026]
    for etag, dB, dE in [
        ("baseline_f1p0", MMS_DB, MMS_DE),
        ("dB1_0p0553_only", [0.0553, MMS_DB[1], MMS_DB[2], MMS_DB[3]], MMS_DE),
        ("coupled_f0p65", [round(MMS_DB[0]*0.65, 6), MMS_DB[1], MMS_DB[2], MMS_DB[3]], [round(MMS_DE[0]*0.65, 6), MMS_DE[1], MMS_DE[2], MMS_DE[3]]),
        ("coupled_f0p0_zeroB1", [0.0, MMS_DB[1], MMS_DB[2], MMS_DB[3]], [0.0, MMS_DE[1], MMS_DE[2], MMS_DE[3]]),
    ]:
        runs = [
            run_case(f"ens_p_{etag}_s{sd}", p_args(dB, dE, N_p=2000, seed=sd, run_gc=1), dB, dE)
            for sd in seeds_8
        ]
        summary = summarize_ensemble(runs, seeds_8, dB, dE)
        results["proton_band1_8seed_ensembles"][etag] = summary
        print(f"  => {etag:22s} (8s): B={summary['boris_dE_mean_sem']} GC={summary['gc_dE_mean_sem']} "
              f"B/GC={summary['boris_over_gc_mean_sem']} Wmu={summary['W_mu_mean_sem']} "
              f"far_bulk={summary['far_slab_frac_bulk_mean_sem']}", flush=True)

    print("\n=== 4. SUB-1 m_i v_A^2 WEAK-DRIVE TEST-PARTICLE DIAGNOSTIC SUITE (E_rec=0.05, seed=42) ===", flush=True)
    dB_zeroB1 = [0.0, MMS_DB[1], MMS_DB[2], MMS_DB[3]]
    dE_zeroB1 = [0.0, MMS_DE[1], MMS_DE[2], MMS_DE[3]]
    results["weak_drive_budget_regime"]["p_laminar_E0p05"] = run_case(
        "wk_p_lam_E0p05", p_args(MMS_DB, MMS_DE, N_p=4000, E_rec=0.05, turb_scale=0.0, run_gc=1), MMS_DB, MMS_DE, turb_scale=0.0
    )
    results["weak_drive_budget_regime"]["p_sc0p15_all_E0p05"] = run_case(
        "wk_p_sc0p15_all", p_args(MMS_DB, MMS_DE, N_p=4000, E_rec=0.05, turb_scale=0.15, run_gc=1), MMS_DB, MMS_DE, turb_scale=0.15
    )
    results["weak_drive_budget_regime"]["p_sc0p25_all_E0p05"] = run_case(
        "wk_p_sc0p25_all", p_args(MMS_DB, MMS_DE, N_p=4000, E_rec=0.05, turb_scale=0.25, run_gc=1), MMS_DB, MMS_DE, turb_scale=0.25
    )
    results["weak_drive_budget_regime"]["p_sc0p25_zeroB1_E0p05"] = run_case(
        "wk_p_sc0p25_zeroB1", p_args(dB_zeroB1, dE_zeroB1, N_p=4000, E_rec=0.05, turb_scale=0.25, run_gc=1), dB_zeroB1, dE_zeroB1, turb_scale=0.25
    )
    results["weak_drive_budget_regime"]["p_sc0p25_band1_E0p05"] = run_case(
        "wk_p_sc0p25_b1", p_args(MMS_DB, MMS_DE, N_p=4000, E_rec=0.05, turb_scale=0.25, band_mask=1, run_gc=0), MMS_DB, MMS_DE, turb_scale=0.25, band_mask=1
    )
    results["weak_drive_budget_regime"]["p_sc0p25_band2_E0p05"] = run_case(
        "wk_p_sc0p25_b2", p_args(MMS_DB, MMS_DE, N_p=4000, E_rec=0.05, turb_scale=0.25, band_mask=2, run_gc=0), MMS_DB, MMS_DE, turb_scale=0.25, band_mask=2
    )
    results["weak_drive_budget_regime"]["p_sc0p25_band3_E0p05"] = run_case(
        "wk_p_sc0p25_b3", p_args(MMS_DB, MMS_DE, N_p=4000, dt_omega=0.005, omega_cap=80.0, E_rec=0.05, turb_scale=0.25, band_mask=4, run_gc=0),
        MMS_DB, MMS_DE, turb_scale=0.25, band_mask=4
    )
    # 4-seed weak-drive proton paired Boris+GC ensembles (confirming sub-1 m_i v_A^2 robustness across seeds)
    wk_ens = {}
    for wtag, dB_w, dE_w in [
        ("wk_p_sc0p25_all_4seed", MMS_DB, MMS_DE),
        ("wk_p_sc0p25_zeroB1_4seed", dB_zeroB1, dE_zeroB1),
    ]:
        wruns = [
            run_case(f"{wtag}_s{sd}", p_args(dB_w, dE_w, N_p=2000, E_rec=0.05, turb_scale=0.25, seed=sd, run_gc=1),
                     dB_w, dE_w, turb_scale=0.25)
            for sd in seeds_4
        ]
        ws = summarize_ensemble(wruns, seeds_4, [x * 0.25 for x in dB_w], [x * 0.25 for x in dE_w])
        wk_ens[wtag] = ws
        print(f"  => {wtag:26s}: B={ws['boris_dE_mean_sem']} GC={ws['gc_dE_mean_sem']} "
              f"B/GC={ws['boris_over_gc_mean_sem']} Wmu={ws['W_mu_mean_sem']} far_bulk={ws['far_slab_frac_bulk_mean_sem']}", flush=True)
    results["weak_drive_budget_regime"]["proton_4seed_ensembles"] = wk_ens

    print("\n=== 5. ELECTRON (m_i/m_e = 1836.15) BAND I SENSITIVITY & WEAK-DRIVE CHECK ===", flush=True)
    dB_01 = [0.0553, MMS_DB[1], MMS_DB[2], MMS_DB[3]]
    dE_01 = [0.0428, MMS_DE[1], MMS_DE[2], MMS_DE[3]]
    results["electron_mr1836_band1_and_budget"]["e1836_dB1_0p0553_only_s42"] = run_case(
        "e1836_dB1_0p0553_s42", e_args(dB_01, MMS_DE, N_p=600, seed=42, run_gc=1), dB_01, MMS_DE
    )
    results["electron_mr1836_band1_and_budget"]["e1836_coupled_f0p10_s42"] = run_case(
        "e1836_B1c_0p10_s42", e_args(dB_01, dE_01, N_p=600, seed=42, run_gc=1), dB_01, dE_01
    )
    e1836_b1zero_runs = [
        run_case(f"e1836_zeroB1_s{sd}", e_args(dB_zeroB1, dE_zeroB1, N_p=600, seed=sd, run_gc=1), dB_zeroB1, dE_zeroB1)
        for sd in seeds_4
    ]
    results["electron_mr1836_band1_and_budget"]["e1836_zeroB1_4seed_ensemble"] = summarize_ensemble(
        e1836_b1zero_runs, seeds_4, dB_zeroB1, dE_zeroB1
    )
    results["electron_mr1836_band1_and_budget"]["e1836_zeroB1_s42"] = e1836_b1zero_runs[1]
    ens_e = results["electron_mr1836_band1_and_budget"]["e1836_zeroB1_4seed_ensemble"]
    print(f"  => e1836 zeroB1 4-seed: B={ens_e['boris_dE_mean_sem']} GC={ens_e['gc_dE_mean_sem']} "
          f"Wmu={ens_e['W_mu_mean_sem']} inner_B/GC={ens_e['inner_slab_boris_over_gc_mean_sem']}", flush=True)

    results["weak_drive_budget_regime"]["e1836_laminar_E0p05"] = run_case(
        "wk_e1836_lam_E0p05", e_args(MMS_DB, MMS_DE, N_p=600, E_rec=0.05, turb_scale=0.0, seed=42, run_gc=1), MMS_DB, MMS_DE, turb_scale=0.0
    )
    results["weak_drive_budget_regime"]["e1836_sc0p25_all_E0p05"] = run_case(
        "wk_e1836_sc0p25_all", e_args(MMS_DB, MMS_DE, N_p=600, E_rec=0.05, turb_scale=0.25, seed=42, run_gc=1), MMS_DB, MMS_DE, turb_scale=0.25
    )
    results["weak_drive_budget_regime"]["e1836_sc0p25_zeroB1_E0p05"] = run_case(
        "wk_e1836_sc0p25_zeroB1", e_args(dB_zeroB1, dE_zeroB1, N_p=600, E_rec=0.05, turb_scale=0.25, seed=42, run_gc=1), dB_zeroB1, dE_zeroB1, turb_scale=0.25
    )

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)

    header = [
        "case", "scan_type", "species", "mass_ratio", "N_p", "E_rec", "turb_scale",
        "dB_band1", "dE_perp_band1", "u_dB_z0",
        "boris_dE", "gc_dE", "boris_over_gc", "W_mu", "W_nonad", "W_demag",
        "rms_lnmu", "E_p99_over_T0", "far_frac_bulk", "far_frac_th_core", "far_frac_nt_core",
        "inner_boris_over_gc", "max_E_id_err",
    ]
    with open(OUT_B1_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for tag, d in results["proton_band1_dB_only"].items():
            w.writerow(extract_row(tag, "dB1_only", d))
        for tag, d in results["proton_band1_coupled"].items():
            if tag == "fB1_1p00_baseline":
                continue
            w.writerow(extract_row(tag, "coupled_B1", d))
        for tag in ["e1836_dB1_0p0553_only_s42", "e1836_coupled_f0p10_s42", "e1836_zeroB1_s42"]:
            w.writerow(extract_row(tag, "e1836_B1", results["electron_mr1836_band1_and_budget"][tag]))

    with open(OUT_WK_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for tag, d in results["weak_drive_budget_regime"].items():
            if isinstance(d, dict) and "boris" in d:
                w.writerow(extract_row(tag, "weak_drive_E0p05", d))

    print(f"\nALL REVISION RUNS DONE in {(time.time() - t_start)/60:.1f} min -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
