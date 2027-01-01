#!/usr/bin/env python3
"""
Ensemble-averaged spectral-mode (N_k) convergence, fixed-spectrum time-step (dt)
convergence, and multi-seed physical-mass-ratio (m_i/m_e = 1836.15 & 400) uncertainty
verification for PC-006659.
"""
import json
import os
import subprocess
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = "./.tmp/PC-006659/sim_reconnection"
MMS_DB = ["0.553", "0.176", "0.00608", "0.00047"]
MMS_DE = ["0.428", "0.540", "0.332", "0.0175"]


def run_cmd(extra_args):
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", str(min(os.cpu_count() or 2, 3)))
    env.update({"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    return json.loads(subprocess.check_output([BIN] + extra_args, env=env, text=True))


def run_p(N_k, dt_omega, seed, N_p=4000, omega_cap=0.0):
    args = [
        "--mode", "run", "--species", "proton",
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", "0.10", "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", "0.10", "--L_x", "40",
        "--turb_scale", "1.0", "--band_mask", "15",
        "--N_k", str(N_k), "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", "50",
        "--seed", str(seed), "--run_gc", "0",
        "--dB"] + MMS_DB + ["--dE_perp"] + MMS_DE
    if omega_cap > 0.0:
        args += ["--omega_cap", str(omega_cap)]
    return run_cmd(args)["boris"]


def run_e(mass_ratio, seed, N_p, dt_omega, T_max, diag_stride=4, band_mask=15, run_gc=1):
    args = [
        "--mode", "run", "--species", "electron", "--mass_ratio", str(mass_ratio),
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", "0.10", "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", "0.10", "--L_x", "40",
        "--turb_scale", "1.0", "--band_mask", str(band_mask),
        "--N_k", "64", "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", str(T_max),
        "--seed", str(seed), "--run_gc", str(run_gc), "--diag_stride", str(diag_stride),
        "--dB"] + MMS_DB + ["--dE_perp"] + MMS_DE
    return run_cmd(args)


def summarize_seeds(runs, seeds):
    def ms(vals):
        a = np.asarray(vals, dtype=float)
        return [round(float(np.mean(a)), 5), round(float(np.std(a, ddof=1) / np.sqrt(len(a))), 5)]
    dEs = [r["boris"]["mean_dE"] for r in runs]
    Wmus = [r["boris"]["work"]["W_mu"] for r in runs]
    Wnads = [r["boris"]["work"]["W_nonad"] for r in runs]
    lnmus = [r["boris"]["mu_breaking"]["rms_lnmu"] for r in runs]
    p99s = [r["boris"]["final_dist"]["E_p99_over_T0"] for r in runs]
    wnad_frac = [r["boris"]["work"]["W_nonad"] / max(r["boris"]["mean_dE"], 1e-12) for r in runs]
    out = {
        "n_seeds": len(seeds), "seeds": seeds,
        "dE_mean_sem": ms(dEs), "dE_seeds": [round(x, 5) for x in dEs],
        "Wmu_mean_sem": ms(Wmus), "Wmu_seeds": [round(x, 5) for x in Wmus],
        "Wnonad_mean_sem": ms(Wnads), "Wnonad_seeds": [round(x, 5) for x in Wnads],
        "Wnonad_over_dE_mean_sem": ms(wnad_frac),
        "rms_lnmu_mean_sem": ms(lnmus),
        "E_p99_over_T0_mean_sem": ms(p99s),
    }
    if "gc" in runs[0]:
        gc_dE = [r["gc"]["mean_dE"] for r in runs]
        bg_inner = [r["boris"]["slabs"][0]["W_tot"] / max(r["gc"]["slabs"][0]["W_tot"], 1e-12) for r in runs]
        out["gc_dE_mean_sem"] = ms(gc_dE)
        out["inner_slab_boris_over_gc_mean_sem"] = ms(bg_inner)
        out["inner_slab_boris_over_gc_seeds"] = [round(x, 4) for x in bg_inner]
    return out


def main():
    nk_path = os.path.join(SCRIPT_DIR, "nk_ensemble_convergence.json")
    seeds_8 = [11, 22, 33, 42, 77, 137, 256, 2026]
    nk_data = {}
    for Nk in [32, 64, 128, 256]:
        dEs, Wmus, Wnonads, lnmus = [], [], [], []
        for sd in seeds_8:
            r = run_p(Nk, 0.02, sd, N_p=3000)
            dEs.append(r["mean_dE"]); Wmus.append(r["work"]["W_mu"])
            Wnonads.append(r["work"]["W_nonad"]); lnmus.append(r["mu_breaking"]["rms_lnmu"])
        nk_data[str(Nk)] = {
            "N_k": Nk, "n_seeds": len(seeds_8),
            "dE_mean": round(float(np.mean(dEs)), 4), "dE_sem": round(float(np.std(dEs, ddof=1)/np.sqrt(len(seeds_8))), 4),
            "dE_seeds": [round(x, 4) for x in dEs],
            "Wmu_mean": round(float(np.mean(Wmus)), 4), "Wmu_sem": round(float(np.std(Wmus, ddof=1)/np.sqrt(len(seeds_8))), 4),
            "Wnonad_mean": round(float(np.mean(Wnonads)), 4), "Wnonad_sem": round(float(np.std(Wnonads, ddof=1)/np.sqrt(len(seeds_8))), 4),
            "rms_lnmu_mean": round(float(np.mean(lnmus)), 4), "rms_lnmu_sem": round(float(np.std(lnmus, ddof=1)/np.sqrt(len(seeds_8))), 4),
        }
        print(f"p N_k={Nk:3d}: dE={nk_data[str(Nk)]['dE_mean']:.4f}+/-{nk_data[str(Nk)]['dE_sem']:.4f} Wmu={nk_data[str(Nk)]['Wmu_mean']:.4f}", flush=True)

    # Fixed-spectrum proton dt convergence (omega_cap = 17.5 fixed)
    dt_fixed = []
    for dt_w in [0.04, 0.02, 0.01, 0.005]:
        r = run_p(64, dt_w, 42, N_p=16000, omega_cap=17.5)
        dt_fixed.append({
            "dt_omega": dt_w,
            "mean_dE": round(r["mean_dE"], 6),
            "W_mu": round(r["work"]["W_mu"], 6),
            "W_nonad": round(r["work"]["W_nonad"], 6),
            "rms_lnmu": round(r["mu_breaking"]["rms_lnmu"], 5),
            "max_E_id_err": r["max_E_id_err"],
        })
        print(f"p fixed-mode dt={dt_w}: dE={r['mean_dE']:.6f}, Wmu={r['work']['W_mu']:.6f}", flush=True)

    # Multi-seed electron ensembles at m_i/m_e = 400 and physical 1836.15 (4 independent seeds)
    e_seeds = [11, 42, 137, 2026]
    runs_e400 = [run_e(400.0, sd, N_p=800, dt_omega=0.05, T_max=3.5, diag_stride=4, run_gc=1) for sd in e_seeds]
    ens_e400 = summarize_seeds(runs_e400, e_seeds)
    print(f"e400 4-seed: dE={ens_e400['dE_mean_sem']} Wmu={ens_e400['Wmu_mean_sem']} Wnad={ens_e400['Wnonad_mean_sem']}", flush=True)

    runs_e1836_full = [run_e(1836.15, sd, N_p=600, dt_omega=0.08, T_max=1.8, diag_stride=6, band_mask=15, run_gc=1) for sd in e_seeds]
    ens_e1836_full = summarize_seeds(runs_e1836_full, e_seeds)
    print(f"e1836 full 4-seed: dE={ens_e1836_full['dE_mean_sem']} Wmu={ens_e1836_full['Wmu_mean_sem']} inner_B/GC={ens_e1836_full['inner_slab_boris_over_gc_mean_sem']}", flush=True)

    runs_e1836_b3 = [run_e(1836.15, sd, N_p=600, dt_omega=0.08, T_max=1.8, diag_stride=6, band_mask=4, run_gc=0) for sd in e_seeds]
    ens_e1836_b3 = summarize_seeds(runs_e1836_b3, e_seeds)
    print(f"e1836 band3 4-seed: dE={ens_e1836_b3['dE_mean_sem']} Wmu={ens_e1836_b3['Wmu_mean_sem']}", flush=True)

    # Physical m_i/m_e = 1836.15 convergence (+ ONE SIZE BEYOND in dt_omega and N_p)
    conv_e1836 = []
    for label, np_c, dtw_c in [
        ("mr1836_dt0p08_Np1500", 1500, 0.08),
        ("mr1836_dt0p04_Np1500_beyond", 1500, 0.04),
        ("mr1836_dt0p08_Np3000_beyond", 3000, 0.08),
    ]:
        r = run_e(1836.15, 42, N_p=np_c, dt_omega=dtw_c, T_max=1.8, diag_stride=6, band_mask=15, run_gc=0)["boris"]
        conv_e1836.append({
            "case": label, "N_p": np_c, "dt_omega": dtw_c,
            "mean_dE": round(r["mean_dE"], 5),
            "W_mu": round(r["work"]["W_mu"], 5),
            "W_nonad": round(r["work"]["W_nonad"], 5),
            "rms_lnmu": round(r["mu_breaking"]["rms_lnmu"], 4),
            "inner_W_tot": round(r["slabs"][0]["W_tot"], 5),
            "inner_W_mu": round(r["slabs"][0]["W_mu"], 5),
            "inner_W_nonad": round(r["slabs"][0]["W_nonad"], 5),
            "max_E_id_err": r["max_E_id_err"],
        })
        print(f"e1836 conv {label}: dE={r['mean_dE']:.5f} Wmu={r['work']['W_mu']:.5f} Wnad={r['work']['W_nonad']:.5f}", flush=True)

    out = {
        "nk_8seed_ensemble": nk_data,
        "dt_fixed_spectrum_p": dt_fixed,
        "e400_4seed_ensemble": ens_e400,
        "e1836_full_4seed_ensemble": ens_e1836_full,
        "e1836_band3_4seed_ensemble": ens_e1836_b3,
        "e1836_convergence": conv_e1836,
    }
    with open(nk_path, "w") as f:
        json.dump(out, f, indent=2)
    print("Saved ->", nk_path, flush=True)


if __name__ == "__main__":
    main()
