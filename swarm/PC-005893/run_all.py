#!/usr/bin/env python3
"""
Master offline reproduction pipeline for PC-005893:
"Mechanisms of Central-Pacific El Nino and its dynamical relation to Eastern-Pacific events"

Runs strictly offline from ./data/ (GODAS 1980-2025, SODA v2.2.4 1958-2008,
4-dataset observational SST indices), executes Pillars A & B + built-in validation assertions,
and writes ./results_summary.json.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 run_all.py
"""
import json
import os
import sys
import time

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
SCRIPTS_SUB = os.path.join(BASE_DIR, "scripts")
if SCRIPTS_SUB not in sys.path:
    sys.path.insert(0, SCRIPTS_SUB)

from importlib import import_module

mod_a = import_module("02_heat_budget_and_bj")
mod_b = import_module("03_coupled_lim_and_modes")


def main():
    t0 = time.time()
    print("=== PC-005893 OFFLINE ANALYSIS PIPELINE ===")
    required_files = (
        "godas_eq_budget.npz",
        "soda_eq_budget.npz",
        "coupled_trop_pac_lim.npz",
        "obs_monthly_indices.csv",
        "extract_manifest.json",
    )
    missing = [fn for fn in required_files if not os.path.isfile(os.path.join(DATA_DIR, fn))]
    if missing:
        raise FileNotFoundError(
            f"Missing required input file(s) in {DATA_DIR}: {missing}. "
            "Run `sh data-files/fetch_data.sh` from the submission root to download the "
            "checksum-verified .npz archives (or rebuild them from public IRI/NOAA PSL "
            "archives via `python3 scripts/01_fetch_and_extract.py`)."
        )
    with open(os.path.join(DATA_DIR, "extract_manifest.json")) as f:
        manifest = json.load(f)

    pillar_a = mod_a.run_pillar_a(verbose=True)
    print()
    pillar_b = mod_b.run_pillar_b(verbose=True)

    # Built-in physical & numerical verification assertions
    g_cp_v = pillar_a["godas_1980_2025"]["first_year_onset_fix50_nino4"]["CP"]["terms"]["Vert_lin"]["mean"]
    g_ep_v = pillar_a["godas_1980_2025"]["first_year_onset_fix50_nino3"]["EP"]["terms"]["Vert_lin"]["mean"]
    s_cp_v = pillar_a["soda_1958_2008"]["first_year_onset_fix50_nino4"]["CP"]["terms"]["Vert_lin"]["mean"]
    s_ep_v = pillar_a["soda_1958_2008"]["first_year_onset_fix50_nino3"]["EP"]["terms"]["Vert_lin"]["mean"]

    assertions = {
        "godas_nino3_clim_upwelling_positive": pillar_a["godas_1980_2025"]["sign_checks"]["nino3_clim_w50_mday"] > 0.15,
        "soda_nino3_clim_upwelling_positive": pillar_a["soda_1958_2008"]["sign_checks"]["nino3_clim_w50_mday"] > 0.15,
        "godas_budget_closure_r121_gt_060": (
            pillar_a["godas_1980_2025"]["primary_fix50_nino4"]["closure"]["r_121"] > 0.60
            and pillar_a["godas_1980_2025"]["primary_fix50_nino3"]["closure"]["r_121"] > 0.68
        ),
        "ep_vert_feedback_gt_10x_cp_in_both_reanalyses": (
            (g_ep_v / max(abs(g_cp_v), 1e-4) > 10.0) and (s_ep_v / max(abs(s_cp_v), 1e-4) > 10.0)
        ),
        "overlap_sst_corr_gt_095": (
            pillar_a["overlap_1980_2008_corr"]["nino4"]["T_anom"] > 0.95
            and pillar_a["overlap_1980_2008_corr"]["nino3"]["T_anom"] > 0.95
        ),
        "offline_coarse_recomp_corr_gt_099": (
            pillar_a["godas_1980_2025"]["offline_coarse_recomp_check"]["nino4_ZA_corr_coarse_vs_native"] > 0.99
            and pillar_a["soda_1958_2008"]["offline_coarse_recomp_check"]["nino4_ZA_corr_coarse_vs_native"] > 0.99
        ),
        "synthetic_1mode_vs_2mode_separated": pillar_b["synthetic_ground_truth"]["cleanly_separated"],
        "godas_cv_6mo_beats_persistence": (
            pillar_b["godas_1980_2025"]["split_half_cv_skill"]["lead_6mo"]["Nino34"]["LIM_r"]
            > pillar_b["godas_1980_2025"]["split_half_cv_skill"]["lead_6mo"]["Nino34"]["persist_r"]
        ),
        "soda_cv_6mo_beats_persistence": (
            pillar_b["soda_1958_2008"]["split_half_cv_skill"]["lead_6mo"]["Nino34"]["LIM_r"]
            > pillar_b["soda_1958_2008"]["split_half_cv_skill"]["lead_6mo"]["Nino34"]["persist_r"]
        ),
        "modal_projector_partition_exact": (
            pillar_b["godas_1980_2025"]["modal_nonorthogonality"]["projector_sum_err"] < 1e-12
            and pillar_b["soda_1958_2008"]["modal_nonorthogonality"]["projector_sum_err"] < 1e-12
        ),
        "lim_strict_cv_6mo_beats_persistence_all_indices": (
            all(
                pillar_b[ds]["split_half_cv_skill"]["lead_6mo"][idx]["LIM_r"]
                > pillar_b[ds]["split_half_cv_skill"]["lead_6mo"][idx]["persist_r"]
                for ds in ("godas_1980_2025", "soda_1958_2008")
                for idx in ("Nino34", "E_idx", "C_idx", "Nino3", "Nino4")
            )
        ),
        "godas_cslim_strict_cv_6mo_beats_persistence_all_indices": (
            all(
                pillar_b["godas_1980_2025"]["cslim_split_half_cv_6mo"][idx]
                > pillar_b["godas_1980_2025"]["split_half_cv_skill"]["lead_6mo"][idx]["persist_r"]
                for idx in ("Nino34", "E_idx", "C_idx", "Nino3", "Nino4")
            )
        ),
        "cslim_strict_cv_6mo_beats_persistence_rmse_all_indices": (
            all(
                pillar_b[ds]["cslim_split_half_cv_6mo_rmse"][idx]
                < pillar_b[ds]["split_half_cv_skill"]["lead_6mo"][idx]["persist_rmse"]
                for ds in ("godas_1980_2025", "soda_1958_2008")
                for idx in ("Nino34", "E_idx", "C_idx", "Nino3", "Nino4")
            )
        ),
        "strict_cv_zero_leakage_verified": (
            pillar_b["godas_1980_2025"]["zero_leakage_canary_check"]["passed"]
            and pillar_b["soda_1958_2008"]["zero_leakage_canary_check"]["passed"]
        ),
    }

    print("\n=== VERIFICATION ASSERTIONS ===")
    for k, v in assertions.items():
        print(f"  {k}: {v}")

    summary = dict(
        manifest=manifest,
        pillar_a_heat_budget_bj=pillar_a,
        pillar_b_coupled_lim=pillar_b,
        assertions=assertions,
        runtime_seconds=round(time.time() - t0, 2),
    )

    out_path = os.path.join(BASE_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_path} in {summary['runtime_seconds']} s.")


if __name__ == "__main__":
    main()
