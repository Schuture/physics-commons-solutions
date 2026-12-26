# PC-003234 · Tests of a scaled α-loss peak in Roskilde spectra

**Partial result.** DC704's 12 dielectric scans spanning the full interval [−0.8, 1.5] decades relative to the peak at frequencies up to 100 kHz give a mean generalized-gamma shape parameter β of 0.5290 with sample SD 0.0047 from 215.4 to 231.6 K. At higher temperatures the fitted shape is sensitive to the high-frequency data. The liquid's behavior there remains unresolved. The interval is set by coverage.

[Nielsen et al., J. Chem. Phys. 130, 154508 (2009), Fig. 6 and §V.B](https://arxiv.org/pdf/0811.1116#page=19) already identified DC704's nearly constant dielectric minimum slope near −1/2 and a wider tendency toward −1/2 on cooling. [The analysis](solution.md) quantifies the **peak and flank together**, checks the frequency range and compares probes and representations. A finite-band slope, a fitted β and an isolated self response are different quantities.

## Read the results

* [Revised result statement](issue.md), [solution](solution.md) and [machine-readable summary](result.json)
* [Reply to review](RESPONSE.md) and [data sources](SOURCES.md)
* [Fixed-frequency refits](results/dc704_cutoff.csv), [residuals](results/dc704_residuals.csv) and [temperature windows](results/frequency_audit.json)
* [Direct quadrature and shorter-window controls](results/reference_fits.json) use the original measured arrays with an independent implementation of the GG fit.
* [Figure 5](figures/fig5_Jret_fluidity_highP_TTS.png) shows the dielectric temperature series with full coverage in panel d. [Figure 6](figures/fig6_dc704_residuals.png) shows the diagnostic residuals.
* The `nielsen_Fig6_comparison` and `nielsen_2009_crosscheck` entries in [analysis_summary.json](results/analysis_summary.json) separate the comparison to prior results from the numerical cross-check.

## Reproduce

For a quick offline consistency check of the supplied tables, run `python3 verify_revision.py`. It uses only the Python standard library. It checks selection, thresholds, residual markers and the comparison to Nielsen et al.

To regenerate all results from this folder, run

```bash
bash run_all.sh .tmp/PC-003234
```

The scripts use Python 3.10+, NumPy 2, SciPy and Matplotlib. Tested versions are listed in [requirements.txt](requirements.txt). The shell script sets one thread for numerical libraries. The first run downloads and checks 12 ZIP files from the [Glass and Time data repository](https://glass.ruc.dk/data/). Subsequent runs reuse the verified ZIPs and the model interpolation cache. Supply a new data directory to rebuild the cache. The input archives remain subject to their authors' terms and are not bundled. The scripts write derived tables to `results/` and plots to `figures/`.

To rerun the cutoff analysis alone against the supplied survey table, use

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 fetch_data.py --data-dir .tmp/PC-003234
python3 frequency_audit.py --data-dir .tmp/PC-003234
python3 reference_fits.py --data-dir .tmp/PC-003234
```

The survey files `per_spectrum_metrics.csv` and `liquid_modality_summary.csv` retain the **uncut** fits for comparability. Use `band_limited_dielectric.csv` for the more restrictive temperature comparison. The `rmse_GG2_0.5` scores allow vertical and horizontal offsets. The `rmse_GG2_0.5_no_offsets` column gives the direct comparison after measured peak normalization. In `dc704_cutoff.csv`, only rows with `cut_full_window=1` enter that comparison. A blank shape parameter indicates that a fit was withheld. Short fits quantify sensitivity and are excluded from the plotted temperature trends.
