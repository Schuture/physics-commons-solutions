# PC-9916: Zero-emissions commitment difference between 4 °C and 2 °C cessation in TIPMIP Phase 1 Earth system models

This folder contains the reproducible analysis, datasets, tests, and full write-up for **PC-009916** (https://openrsi.foundation/openrsi-physics/#commons/p/PC-9916).

## Summary of Scope and Results

Results are separated into three verifiable tiers because direct requests from our network to Bossert (2025, `doi:10.5281/zenodo.17055322`, hosting `GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv`) return an IP-level `HTTP 403 Forbidden` anti-bot verification gate (which is not bypassed) and no other public archive hosts annual `CNRM-ESM2-2` TIPMIP outputs:

1. **Exact raw-annual `31c` analysis (9 ESMs with raw annual NetCDF time series from `eikekoehn/TIPMIP_carbon_cycle` commit `18b82693`; single member each, 31-yr centered cessation baseline and evaluation windows from yr 20):**
   - $\Delta\mathrm{ZEC}(t) = \mathrm{ZEC}(t \mid 4\,^\circ\mathrm{C}) - \mathrm{ZEC}(t \mid 2\,^\circ\mathrm{C}) > 0$ in **9/9 models for every integer year 23–254** ($p = 0.0039$), in **8/8 models for every integer year 255–284** ($p = 0.0078$; `GFDL-ESM2M` 2 °C ends at yr 270), and in **3/3 long runs for every integer year 285–484** (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`).
   - Multi-model mean ± SD [range]: **$+0.222 \pm 0.073$ K** ($[+0.11, +0.35]$ K) at yr 50, **$+0.307 \pm 0.115$ K** at yr 100, **$+0.360 \pm 0.124$ K** at yr 150, **$+0.455 \pm 0.173$ K** at yr 200, **$+0.514 \pm 0.252$ K** ($[+0.27, +1.00]$ K; de-biased forced SD $0.198$ K, $61.8\%$ of variance) at yr 250, **$+0.560 \pm 0.306$ K** ($n=8$; forced SD $0.273$ K, $79.8\%$) at yr 280, and **$+0.785 \pm 0.367$ K** ($n=3$) at yr 480.
   - An exact matrix-exponential two-layer EBM decomposition (Meinshausen 2020 CO₂ forcing; 9 raw-annual ESMs only) identifies lagged ocean thermal commitment as the largest ensemble-mean positive term at yr 250 across all 8 tested variants ($+0.23$ to $+0.44$ K; Variant A $+0.389 \pm 0.270$ K, uniform 150-yr `A-150` $+0.300 \pm 0.173$ K), alongside weaker fractional CO₂ drawdown ($19.7\% \to 15.0\%$) partially offset by non-logarithmic CO₂ forcing ($-0.071 \pm 0.014$ K).

2. **Exact common-filter 10-model comparison including `CNRM-ESM2-2` (Jones et al. 2026 Fig. 4c `LOWESS(frac=0.20, it=3)`, uniform $\le 300$-yr branches; zero deconvolution or baseline-stitching approximation, pixel RMS $0.0125$ K across 8 overlapping ESMs):**
   - Multi-model mean ± SD [range]: $+0.193 \pm 0.109$ K ($9/10 > 0$) at yr 50, $+0.296 \pm 0.116$ K ($10/10$) at yr 100, $+0.325 \pm 0.191$ K ($9/10$) at yr 150, $+0.422 \pm 0.209$ K ($10/10$) at yr 200, **$+0.471 \pm 0.289$ K** ($[+0.05, +0.99]$ K, $10/10 > 0$) at yr 250, and $+0.511 \pm 0.342$ K ($9/9 > 0$) at yr 280. On this branch-start LOWESS baseline, `CNRM-ESM2-2` is $\le 0$ in yr 20–55 and 120–158 (`10/10 > 0` in yr 56–119 and 159–269; `9/9 > 0` in yr 270–284).

3. **Figure-reconstructed 10-model `31c` sensitivity (narrowed pending raw Zenodo CSV) & `--cnrm-csv` raw-annual support:**
   - Yields 10-model means ± SD of $+0.206 \pm 0.087$ K (yr 50), $+0.299 \pm 0.111$ K (yr 100), $+0.326 \pm 0.159$ K (yr 150), $+0.426 \pm 0.188$ K (yr 200), $+0.475 \pm 0.268$ K ($[+0.12, +1.00]$ K; propagated figure-reconstruction uncertainty $\le 0.005$ K on the 10-model mean; forced SD $0.211$ K / $62.2\%$) at yr 250, and $+0.508 \pm 0.326$ K ($n=9$) at yr 280, with a baseline-dependent mid-century dip to $\le 0$ in `CNRM-ESM2-2` (absent under `31b`, present under `31c`, wider under `20f`/Fig. 4c LOWESS).
   - Because operator and blind 8-model tests prove `LOWESS(frac=0.20, it=3)` cannot resolve exact single-model `31c` zero-crossing years or trough depth (Table 6d of `solution.md`), exact raw-annual integer-year `31c` sign boundaries for `CNRM-ESM2-2` are not claimed from digitized figures. Instead, `analyze_tipmip_zec.py` natively ingests `GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv` via `--cnrm-csv` (or auto-loads it from `data/`) on any network where Zenodo is accessible.

## Files

- [`solution.md`](solution.md): Complete write-up, tables, convergence tests, and `LOWESS -> 31c` resolution proof.
- [`result.json`](result.json): Structured summary of the narrowed claim, verification, and limitations.
- [`analyze_tipmip_zec.py`](analyze_tipmip_zec.py): Reproducible analysis script (supports both default fallback mode and `--cnrm-csv` raw-annual ingestion).
- [`test_cnrm_csv_ingestion.py`](test_cnrm_csv_ingestion.py): 948 round-trip, auto-detection, and end-to-end CLI unit tests for raw-annual CSV ingestion across wide, offset, paired-time/ISO-date/preamble/units-subheader, transposed, tidy, unequal-length/no-`piControl`, and negative-dip formats.
- [`verify_lowess_certificate.py`](verify_lowess_certificate.py): Independent constructive sub-pixel and Bayes-MMSE/Wiener certificate proving `LOWESS(frac=0.20, it=3)` cannot uniquely identify single-model `31c` zero-crossing intervals or trough depth (`max < 0.0016 K < 1 px` witness pair giving `0.084 K` yr-138 swing and yr-150 sign flip; Bayes-MMSE floor `0.010–0.015 K` at ideal raster quantization and `0.016–0.027 K` at empirical PNG noise for `CNRM-ESM2-2`-level variability under zero baseline error).
- [`digitize_jones2026_cnrm.py`](digitize_jones2026_cnrm.py): Deterministic digitization and 8-model/6-model validation script for Jones et al. (2026) Figs. 3–4.
- [`analysis_outputs.json`](analysis_outputs.json): Full machine-readable outputs generated by `analyze_tipmip_zec.py`.
- [`verification_report.md`](verification_report.md): Independent verification log.
- `data/`: Compact JSON inputs (`tipmip_annual_data.json`, `cnrm_esm2_2_jones2026_digitized.json`, `ukesm12_multigwl.json`, `cmip6_abrupt4xco2.json`).

## Reproduction

```bash
# Default reproduction (uses bundled data/*.json):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default analyze_tipmip_zec.py

# Exact raw-annual 10-model run once the Zenodo CSV is downloaded locally:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default analyze_tipmip_zec.py \
    --cnrm-csv /path/to/GMSAT_tipesm_sampledata_CNRM-ESM2-2_20250117.csv \
    --cnrm-b2 99 --cnrm-b4 194 --print-summary-md

# Verify independent LOWESS -> 31c non-identifiability certificate:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default verify_lowess_certificate.py

# Verify raw-annual CSV ingestion pipeline:
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -W default test_cnrm_csv_ingestion.py
```

## Limits

Each model contributes a single realization (apart from the 3-member `UKESM1-2` multi-GWL cross-check), only three models extend beyond year 285 to 480–500 yr, raw annual `CNRM-ESM2-2` Zenodo CSV ingestion requires a network not blocked by Zenodo's HTTP 403 anti-bot gate, and the 9-model two-layer EBM attribution lacks direct TIPMIP TOA radiative-flux diagnostics, relies partly on sibling or surrogate CMIP6 calibrations, and has cross-model correlations sensitive to `NorESM2-LM` and the fitting window.
