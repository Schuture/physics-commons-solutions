# PC-3883: Interactive land ice: small centennial Greenland TOA feedback in CESM2, with conditional millennial equilibrium estimates

In the sole clean coupled-minus-fixed-ice CMIP6/ISMIP6 pair on open ESGF (`CESM2` `1pctCO2to4x-withism` vs strictly fixed-ice `1pctCO2`, Greenland only), the global TOA radiative feedback over years 51–150 is −0.027 [−0.069, +0.016] W m⁻² K⁻¹ (positive = amplifying; 95% AR(1) control-run internal-variability CI; single-control referencing gives −0.015 / −0.014 W m⁻² K⁻¹), and `ssp585-withism` minus a 3-member fixed-ice `ssp585` mean over 2075–2099 gives ΔT = +0.001 ± 0.050 K, ΔN = +0.041 ± 0.102 W m⁻² (implied +0.008 [−0.033, +0.049] W m⁻² K⁻¹). A previously included `UKESM1-ice-LL` minus `HadGEM3-GC31-LL` value (+0.031 W m⁻² K⁻¹) is **excluded** from claimed land-ice feedbacks because the control runs differ by −1.40 W m⁻² in absorbed shortwave and +1.31 W m⁻² in net downward longwave (i.e. −1.31 W m⁻² in outgoing longwave, matching constant-1970 vs 1850 forcing), land snow/albedo physics differ (Smith et al. 2021), and single-control referencing flips the value to −0.006 W m⁻² K⁻¹.

Within-model monthly APRP gives cloud-masking ratios of 0.50–0.58 (Greenland) and 0.40–0.49 (Antarctica) and shows at +14.1 K in `CESM2 ssp585-withism` that persistent Greenland ice cells (n = 264) darken in JJA by 0.344 (0.775 → 0.431) compared with 0.413 (0.618 → 0.205) on strongly deglaciated cells (n = 255) — an 83.1% per-cell mean ratio (60.4% annually when insolation-weighted) — while persistent cells account for 43.0% of the total initial-ice-fraction- and area-weighted Greenland JJA albedo drop (35.1% of annual glacier-cell TOA ΔSW_alb, with the 2-predictor WLS incremental retreat term contributing 13.7% and dropping from +0.049 ± 0.020 at +5.5 K to +0.021 ± 0.003 W m⁻² Mkm⁻² at +14.1 K).

A parameterized, non-coupled radiative scaling anchored to these cloud-masking and insolation diagnostics gives conditional equilibrium medians of +0.017 to +0.040 W m⁻² K⁻¹ at 2.5–11 K with East Antarctica stable (+0.051 W m⁻² K⁻¹ at 11 K with 15–45 m sea-level-equivalent East Antarctic retreat). Under a literature-amplified scaling allowing fast local sea-ice/snow amplification, the corresponding **sensitivity medians** are +0.020 to +0.045 W m⁻² K⁻¹ with East Antarctica stable (95% CI upper bounds of +0.035 to +0.090 W m⁻² K⁻¹) and +0.064 W m⁻² K⁻¹ with East Antarctic retreat (66% CI [+0.043, +0.094], 95% CI [+0.030, +0.130] W m⁻² K⁻¹). Freshwater-to-albedo crossover times are removed from claimed empirical constraints and presented only as an analytical slow-retreat scaling law and illustrative sensitivity calculations of assumed effective-cooling inputs.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3883

## Limits

Direct two-way coupled TOA diagnostics rest on a single Greenland-only model pair (`CESM2-CISM2`, n = 1 coupled realization over 150 years). Part II is a conditional, non-interactive radiative scaling relying on assumed sea-level-equivalent loss scenarios, literature orography/cloud/efficacy multipliers [0.45, 1.15], and (for East Antarctic stability at ≥10 K) the abstract of Yun & Timmermann (2026); freshwater-to-albedo crossover times are illustrative only and exclude nonlinear AMOC tipping, meltwater-induced basal melt, and overshoot forcing histories.

## Data & Reproduction

The folder bundles `data/ts/*.npz` (16 MB), `data/literature_benchmarks.json`, and the precomputed JSON/figure outputs (`results_coupled.json`, `results_millennial.json`, `fig1`–`fig4`), so `aprp_diagnostics.py`, `millennial_synthesis.py`, and `make_figures.py` run offline. To keep the repository lightweight, the 108 20-year monthly 2D APRP climatologies (`data/aprp_clim2d.npz`, 192.6 MB) are not bundled and are regenerated directly from open UCAR/CEDA/ORNL ESGF endpoints (~2 min, no authentication required) before running `analyze_coupled_esms.py`:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u build_aprp_clim2d.py
python3 -u aprp_diagnostics.py
python3 -u analyze_coupled_esms.py
python3 -u millennial_synthesis.py
python3 -u make_figures.py
```
