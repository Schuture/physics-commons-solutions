# PC-016012 — Offline Estimate: Sign of Antarctic Grounded-Ice Mass-Loss Change Under Four-Latitude SSP2-4.5 SAI Depends on the Basal-Melt Law

**Headline result (proposed verdict: `partial result`):** In our offline 2-ESM (`CESM2-WACCM6`, `UKESM1-0-LL`), 3-scenario, 16-LARMIP-2 assessment of four-latitude stratospheric aerosol injection (SAI) on `SSP2-4.5` (2035–2069 with 2060–2069 anomalies sustained post-2069; obs-normalized reference SMB $= 2200\;\mathrm{Gt\,yr^{-1}}$), **the sign of the cumulative extra Antarctic grounded-ice sea-level contribution from SAI ($\Delta\mathrm{SLE}_{\mathrm{net}} > 0$ means SAI increases grounded-ice loss) depends on the basal-melt parameterization**:

- **Primary two-stage ISMIP6 quadratic basal melt evaluated on each ESM's warmed `SSP2-4.5` ocean state (`2015–2024` baseline, $\Delta m = m(\mathrm{SSP2\text{-}4.5\;state} + \Delta\mathrm{TF}_{\mathrm{SAI}-\mathrm{SSP}}) - m(\mathrm{SSP2\text{-}4.5\;state})$):**
  - `MeanAnt_med` is **strongly positive in `UKESM1`** (`+10.17` / `+43.56 mm` at 2069 / 2135, `16/16 > 0`; joint median `+43.52 mm`, `P>0 = 0.975`), but **only weakly positive in `CESM2`** (`+3.16` / `+5.59 mm` for `ARISE-SAI-1.5` and `+5.27` / `+7.12 mm` for `LOWER-0.5`, `10/16 > 0` at 2135; joint medians `+4.31` and `+4.80 mm`, `P>0 = 0.594` and `0.575`).
  - `MeanAnt_p95` is **slightly negative at 2135 in both `CESM2` scenarios** (`−0.29 mm` and `−2.23 mm`, `8/16 > 0`; joint `−2.11` and `−5.69 mm`) while staying strongly positive in `UKESM1` (`+40.36 mm`, `16/16`).
  - `hybrid` (`PIGL` Amundsen, `MeanAnt` elsewhere) gives `+4.99`, `+3.34`, and `+17.49 mm` at 2135 (`10/16, 9/16, 11/16 > 0`).
  - **`PIGL_med` is negative in both Earth system models** at 2135: `−95.85 mm` (`0/16`) in `CESM2 ARISE-1.5`, `−157.21 mm` (`0/16`) in `CESM2 LOWER-0.5`, and `−9.74 mm` (`7/16`) in `UKESM1 arise-sai-1p5` (joint medians `−96.84`, `−169.99`, and `−15.97 mm`).
- **LARMIP-2 uniform linear sensitivities ($\beta = 7.0,\;11.5,\;16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$):** the two ESMs **disagree in sign at 2135**, with `CESM2` flipping strongly negative (`−6.75 / −26.78 / −46.82 mm` for `ARISE-1.5`, `5/16, 1/16, 0/16 > 0`; `−17.04 / −52.91 / −88.78 mm` for `LOWER-0.5`, `5/16, 0/16, 0/16 > 0`) and `UKESM1` remaining positive (`+40.83 / +31.63 / +22.43 mm`, `16/16, 14/16, 10/16 > 0`).

## Summary at 2135 (`mm SLE`; `> 0` = SAI increases grounded-ice loss)

| Basal-Melt Law (`obsNorm` SMB $= 2200\;\mathrm{Gt\,yr^{-1}}$, sustained) | `CESM2 ARISE-1.5` (`n>0`) | `CESM2 LOWER-0.5` (`n>0`) | `UKESM1 arise-sai-1p5` (`n>0`) |
|---|---:|---:|---:|
| 2-st `MeanAnt_med` (`SSP2-4.5` state, primary) | **+5.59** (10/16) | **+7.12** (10/16) | **+43.56** (16/16) |
| 2-st `MeanAnt_p95` (`SSP2-4.5` state) | **−0.29** (8/16) | **−2.23** (8/16) | **+40.36** (16/16) |
| 2-st `hybrid` (`SSP2-4.5` state) | +4.99 (10/16) | +3.34 (9/16) | +17.49 (11/16) |
| 2-st `PIGL_med` (`SSP2-4.5` state) | **−95.85** (0/16) | **−157.21** (0/16) | **−9.74** (7/16) |
| Uniform linear $\beta = 7.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | **−6.75** (5/16) | **−17.04** (5/16) | **+40.83** (16/16) |
| Uniform linear $\beta = 11.5\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | **−26.78** (1/16) | **−52.91** (0/16) | **+31.63** (14/16) |
| Uniform linear $\beta = 16.0\;\mathrm{m\,yr^{-1}\,K^{-1}}$ | **−46.82** (0/16) | **−88.78** (0/16) | **+22.43** (10/16) |

*(Omitting `SSP2-4.5` ocean warming in the quadratic law — the frozen present-day reference `2stage_presday_*` giving `+16.10`, `+26.89`, and `+47.70 mm` for `MeanAnt_med` — is not the SAI-minus-SSP2-4.5 difference and is retained only as a diagnostic reference.)*

## Offline Reproduction

All numbers and figures can be reproduced offline from the committed summaries in `data/` (~6 min, 1 CPU, <1 GB RAM):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 ice_flowline.py
python3 analyze_sai_antarctica.py
python3 extra_diagnostics.py
```

## Key Files

- [solution.md](solution.md): full write-up, methodology, tables, analytical theory, convergence checks, and limitations.
- [result.json](result.json): structured claim, verification summary, and open-problem positioning.
- [analyze_sai_antarctica.py](analyze_sai_antarctica.py), [extra_diagnostics.py](extra_diagnostics.py), [ice_flowline.py](ice_flowline.py): offline analysis, diagnostics, 1D flowline ODE/PDE, and plotting scripts.
- [results_summary.json](results_summary.json), [extra_diagnostics.json](extra_diagnostics.json): complete reproducible numerical outputs.
- `fig1_esm_forcing_decomp.png` – `fig5_melt_law_sensitivity_matrix.png`: summary figures.
- `extract_*.py` and `data/`: open AWS S3 extraction scripts and compact reduced ESM / LARMIP-2 data tables.
