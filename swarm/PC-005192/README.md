# PC-005192: Basin-Wide Amazon Forest Stability Under Weakened Atlantic Overturning

Model-based investigation of whether southern Amazon dry-season wetting and the recycled moisture it supplies northward offset northern Amazon drying under AMOC weakening or collapse (fixed CO₂, background warming, and land use). See [`solution.md`](solution.md) for full derivations, tables, convergence checks, and limitations.

## Headline Summary

1. **Southern-sourced recycled moisture (`S → N` across 5°S) does NOT fully offset northern drying** in any tested scenario, season, dividing latitude, wind-advection perturbation, or ET elasticity:
   - Across Wunderling et al. (2026) SSP2-4.5 2020s (416 cells, `≤ 5.18°N`) and mass-reconciled UTrack ERA5 2008–2016, `S → N` carries **2.96%** of southern ET annually (**4.92%–5.68%** May–Sep, **0.26%–0.94%** Dec–Feb) versus `N → S` carrying **21.18%–24.35%** annually (**42.65%–45.10%** Dec–Feb).
   - **Coupled CESM1.0.5 (`ΔΨ = −16.22 Sv`, no ET double counting):** Diagnosing the recycling already embedded in CESM1.0.5 via `R · ΔE_CESM` (`ΔE_N = −25.83`, `ΔE_S = +36.03 mm yr⁻¹`) yields **`+1.30 mm yr⁻¹` (`1.19%` of implied northern external drying)** in W26 and **`+1.29 mm yr⁻¹` (`1.22%`)** in UTrack ERA5 (`0.04%` in CESM1.0.5's shifted DJF northern dry season; strictly bounded at `≤ 1.86%` W26 / `≤ 2.00%` UTrack annually and `≤ 0.15%` / `≤ 0.03%` in DJF across worst-case seasonal partitions of annual `ΔE_CESM`).
   - **Högner-anchored 8 Sv dry-season dipole (`Hogner_8Sv_vs_CESM_N`):** At `β_E = 0.5`, `S → N` offsets **8.73% May–Sep (4.46% annual)** direct total-`ΔP` or **10.91% (5.57%)** exogenous Neumann in W26 (**10.27% / 14.18%** May–Sep in UTrack); at the upper bound `β_E = 1.0`, **17.45% (8.91%)** direct or **28.24% (14.42%)** exogenous in W26 (**20.54% / 42.11%** May–Sep in UTrack); with observed CRU TS v4.08 Penman-Monteith PET (`1157.7 mm yr⁻¹`), Fu–Budyko gives **5.40% / 5.75%** W26 and **6.69% / 7.49%** UTrack. Soil-moisture carry-over (`τ = 1, 3 mo`) and CESM1.0.5's southward 850 hPa wind shift (`−4.31°`) lower these offsets further (`6.11% / 7.62%` W26 under 1× wind rotation).

2. **Basin-wide forest stability depends on ecological resilience structure, domain northern boundary, and bias-correction choice** (coupling moisture recycling strictly to unrepresented simulated forest-loss / transpiration changes, with zero hydrological ET double counting on coupled CESM1.0.5):
   - **Extended Wunderling (2026) 416-cell local-adaptation cusp network (`≤ 5.18°N`, `Local_only → VegLoss_Rec`):** Spatially resolved monthly CESM1.0.5 collapse drives strong northern tipping amplified by forest-loss cascades: **`13.92% → 17.46%`** (`CESM_full_monthly_add`, `N = 42.77%`, `S = 0.01%`, `casc = 3.55%`; UTrack `19.62%`; 350 mm `MCWD_crit` floor `4.50% → 14.13%`) and **`15.22% → 25.82%`** (`CESM_full_monthly_hyb`, `N = 62.54%`, `S = 0.51%`, `casc = 10.60%`; UTrack `30.88%`; 350 mm floor `5.91% → 21.30%`). Restricting the seasonal shift to the 90-cell Region 2 box gives `8.35% → 12.30%` (UTrack `18.82%`); proportional CESM gives `0.44% → 1.04%`; Högner `≤ 8 Sv` gives `0.00%`.
   - **MODIS-calibrated 2D tree-cover + wildfire + vegetation-recycling model (`≤ 5.18°N`, `R_OFF → VegRec`):** Validated against Wunderling 2015 forest cover (`82.1%` mean, `16.2% < 60%`; model baseline `4.78%` `MAP` / `10.23%` `MCWD` degraded, `r = 0.40–0.47`). Southern dry-season relief yields modest net stabilization: **`−3.13% → −3.26 ± 0.11%`** (`add`, `N = +0.05%`, `S = −5.60%`; UTrack `−3.33%`), **`−2.35% → −2.46 ± 0.11%`** (`hyb`, `N = +1.99%`, `S = −5.59%`; UTrack `−2.50%`), **`−1.77 ± 0.11%`** (`prop`), and **`−1.80 ± 0.08%`** (`Hogner_8Sv`).
   - **CRU TS v4.08 bias-corrected & MODIS-VCF-validated Greater Amazon + Guiana Shield (`+5°N → +9°N`):** Replacing raw CESM1.0.5's dry-biased baseline (`796 mm yr⁻¹` on Guiana Shield vs `2134 mm yr⁻¹` CRU TS v4.08) improves spatial correlation against observed MODIS-TERRA C6.1 MOD44B 0.5° forest cover from `r = 0.175` to `r = 0.601` (det) / `0.691` (stoch, `n = 756` land cells). Extending `+5°N → +9°N` flips coupled annual `ΔP` negative (`+31.8 → −34.6` `add`, `+19.1 → −88.8 mm yr⁻¹` `hyb` on all land; `−40.0 → −69.7` `add`, `−73.6 → −138.1 mm yr⁻¹` `hyb` on 479 observed forested cells `MODIS ≥ 0.45`) and shifts stochastic MODIS-KDE `VegRec` degradation from `−1.70% → +1.78 ± 0.11%` (`add`) and `−1.06% → +4.91 ± 0.11%` (`hyb`) on all land, and from `−0.63% → −0.09 ± 0.07%` (`add`, near-neutral) and `+0.20% → +2.41 ± 0.10%` (`hyb`) on observed forested cells (consistent across `MODIS ≥ 0.40–0.60`, on the 416-cell CRU overlap `r = 0.669`, and with `+0.071 pp` southward cascade into `≤ +5°N`).

## Folder Structure

- `solution.md`: Complete scientific write-up, tables, convergence checks, and limitations.
- `result.json`: Structured summary of verdict, claim, verification, and `weakest_step`.
- `data/`: Self-contained compact data bundles (`amazon_amoc_bundle.npz` 25.5 MB, `utrack_matched_416.npz` 26.0 MB).
- `code/`:
  - `00_build_data_bundle.py`: Builds `data/amazon_amoc_bundle.npz` from public open repositories (supports `AUTO_DOWNLOAD=1`).
  - `00b_build_utrack_data.py`: Downloads/decodes all 12 monthly 1.0° UTrack ERA5 NetCDFs from PANGAEA (`10.1594/PANGAEA.912710`), builds `utrack_sa_1deg.npz`, and creates `data/utrack_matched_416.npz`.
  - `01_moisture_recycling_analysis.py`: Part 1 directional budgets, non-double-counted CESM1.0.5 embedded recycling decomposition, Högner dry-season offsets, and CRU-bias-corrected `+5°N..+9°N` sweep.
  - `02_cusp_network_model.py`: Part 2 Tarski-exact Wunderling 416-cell cusp network (`Local_only` vs `VegLoss_Rec` / `mb0.25` on W26 and UTrack).
  - `03_fire_treecover_model.py`: Part 3 MODIS-calibrated 2D tree-cover, Lévy wildfire, and vegetation-transpiration recycling model (`416` cells and CRU-BC `+5°N..+9°N` extension).
  - `04_make_figures.py`: Generates `figures/fig1`–`fig4`.
  - `05_wind_and_structural_sensitivity.py`: Part 5 CESM1.0.5 850 hPa wind-advection perturbation of `R_m` and Part 3 `w_MCWD` / `T_THRESH` structural checks.
- `results/`: Machine-readable JSON outputs and cell maps from `code/01`, `02`, `03`, and `05`.
- `figures/`: Summary figures `fig1`–`fig4`.

## Reproduction

From inside this folder (requires Python 3.10+, `numpy`, `scipy`, `matplotlib`, `h5py`):

```bash
# Optional: rebuild data/ from scratch from public repositories
AUTO_DOWNLOAD=1 python3 code/00_build_data_bundle.py && python3 code/00b_build_utrack_data.py

# Reproduce all analysis results and figures directly from data/
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/01_moisture_recycling_analysis.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/02_cusp_network_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/03_fire_treecover_model.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 code/05_wind_and_structural_sensitivity.py && \
OMP_NUM_THREADS=1 python3 code/04_make_figures.py
```
