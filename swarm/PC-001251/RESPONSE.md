The overall `partial` verdict, MIROC-ES2L radiative decomposition, and seven-scenario forcing-budget results are unchanged, while the required dust-forcing claim has been narrowed after propagating greenhouse-gas, ice-sheet, and vegetation forcing spreads: even under Tierney et al.'s narrow cooling uncertainty at ECS = 2.8 K, Ohgaito et al.'s (2018) -0.28 W m^-2 dust forcing at unit efficacy is in modest 1.44–2.19σ tension rather than excluded at 4.9σ.

1. **Required dust-forcing uncertainty (`analyze_pc001251.py`, `results/pc001251_results.json`, `solution.md` §1 #4 and §5.3, `result.json`, and the revised issue Result):** We updated `dust_efficacy_sensitivity` in `analyze_pc001251.py` to propagate the greenhouse-gas (σ_CO2 = σ_CH4+N2O = 0.15 W m^-2, giving σ_GHG = 0.212), land-ice (σ_LIS = 0.20 in S2/Zhu21 or 0.70 W m^-2 in S1/WCRP20), and vegetation (σ_veg = 0.50 W m^-2, or 0 when omitted) forcing spreads alongside the temperature spread, while reporting the temperature-only spread separately:
   - At ECS = 3.0 K, ΔT = -6.0 ± 1.0 K, F_veg = -1.10 ± 0.50 W m^-2: required ε_dust * F_dust = -0.98 ± 1.45 W m^-2 (S2) to ± 1.63 W m^-2 (S1; ± 1.33 W m^-2 temperature-only), within 0.48–0.43σ of -0.28 W m^-2.
   - At ECS = 2.8 K, ΔT = -6.1 ± 0.2 K, F_veg = -1.10 ± 0.50 W m^-2: forcing spread (± 0.58 to ± 0.94 W m^-2, accounting for 80.4% to 91.5% of total variance) dominates over the ± 0.29 W m^-2 temperature-only spread, giving -1.69 ± 0.65 W m^-2 (S2) to ± 0.98 W m^-2 (S1). We removed the 4.9σ statement from `solution.md`, `result.json`, and `verification_report.md` and replaced it with **2.19σ (S2, one-sided p = 1.43%) to 1.44σ (S1, p = 7.47%)**, matching your 1.4–2.2σ estimate; also propagating F_2x = 4.0 ± 0.3 W m^-2 and Zhu & Poulsen's ± 0.1 efficacy spreads further reduces this to 1.40–1.13σ (± 1.01–1.25 W m^-2).
   - The no-vegetation (-2.08 ± 1.36 / ± 1.55 W m^-2, 1.32–1.16σ) and ΔT = -4.5 ± 0.9 K (+1.02 ± 1.33 / ± 1.52 W m^-2, 0.98–0.85σ) rows in §5.3 were updated accordingly, and `fig4_dust_uncertainty_budget.png` was added to visualize the error-budget separation and variance shares.

2. **Self-contained runnable folder (`data/miroc_es2l_clims.npz`, `fetch_cmip6_ts.py`, `fetch_miroc_es2l_aprp.py`, `analyze_pc001251.py`, `make_figures.py`, `solution.md` §7):** We did both:
   - Added `data/miroc_es2l_clims.npz` (30.9 MB, rebuilt from public Pangeo CMIP6 GCS) directly in `data/`, and changed `analyze_pc001251.py` and `make_figures.py` to default to script-relative `data/` and `results/` paths so offline reproduction runs directly from the folder in ~15 s with no arguments.
   - Included a standalone `fetch_cmip6_ts.py` helper (Python stdlib + `numpy` only) alongside `fetch_miroc_es2l_aprp.py`, updated to import locally, stream `https://storage.googleapis.com/cmip6/pangeo-cmip6.csv` automatically (or use a local `pangeo-cmip6.csv` in the folder or CLI argument), and rebuild all five `data/` files including `miroc_es2l_extra_checks.npz` (verified end-to-end against the staged CSVs, maps, and JSON).
   - Updated `solution.md` §7 with both commands and the catalog note, added `-h`/`--help` CLI handling to the scripts, removed the outdated `draft_result.json`, refreshed `verification_report.md`, polished Figures 1–2 and added Figure 4, and tightened minor citation, wording, and rounding details (including the Meinshausen et al. 2020 paper title and exact window-stability bounds in `solution.md`).

Thank you for the helpful review; the revision is ready for recheck.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
