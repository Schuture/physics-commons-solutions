# PC-011971: SNR-dependent ringdown start times and overtone-reference sensitivity for the (2,2) harmonic

This folder contains the revised solution, bundled SXS v3.0 waveform excerpts (33 nonprecessing simulations, 73 numerical resolutions), Kerr quasinormal-mode solver, analysis and verification scripts, archived numerical outputs, and figures for **PC-011971** (*Regime of validity of black-hole ringdown models as a function of binary parameters and signal-to-noise ratio*). See [solution.md](solution.md) for the complete methods, tables, sensitivity tests, and caveats.

## Headline result

For the spherical $(2,2)$ strain in flat complex white noise, using constant-amplitude Kerr modes $n=0,1,2$ (`N2`), peak-to-end SNR $\rho_{\rm peak}=100$, and start times measured in catalog remnant mass units $M_f$ after the $|h_{22}|$ peak:

- **Nonspinning quasicircular mass-ratio endpoints ($q=1$ SXS:BBH:1155 and $q=15$ SXS:BBH:2477):**
  - Remnant mass and spin bias $\le 1\sigma$ (local Fisher scale, $K$): **1.6** and **3.5 $M_f$**.
  - Residual SNR $\le 1$ ($G$): **4.4** and **3.0 $M_f$**.
  - Second-overtone ($n=2$) magnitude consistency ($X_2$, $\le 1\sigma$): varying the truncated $n\le 2$ plus $(3,2,0)$ reference start over $s=8\text{–}18\,M_f$ (including the former minimum-spread window estimate) and pooling the top two numerical resolutions (`R2`) gives conditional ranges of **6.2–10.2 $M_f$** (`6.16–10.19`) at $q=1$ and **5.8–9.1 $M_f$** (`5.82–9.06`) at $q=15$ (`5.96–9.69` and `5.67–8.55 M_f` when the target also includes $(3,2,0)$, `N2_mix`). Using higher-order `R45` references ($n\le 4$ and $n\le 5$ plus $(3,2,0)$ over $s=8\text{–}16\,M_f$) gives wider, unstable ranges of **7.2–12.2 $M_f$** (`7.16–12.18`) at $q=1$ and **6.1–15.7 $M_f$** (`6.13–15.66`) at $q=15$.
  - **Withdrawn claim and uncertainty separation:** The earlier single $n=2$ start times (10.2 and 6.9 $M_f$) and the inferred $3.3\,M_f$ decrease with mass ratio are withdrawn. On SXS:BBH:1155, the truncated $|C_{222}|$ reference rises monotonically from 5.67 to 12.22 on Lev3 (5.70 to 12.68 on Lev2) over $s=8\text{–}18\,M_f$. The former 24.1% inter-resolution difference conflated resolution with a shift in the selected fit window (17–20 vs 12.5–15.5 $M_f$); at matched starts in $8\text{–}18\,M_f$, the largest level difference is 3.71% (shifting $X_2$ by at most 0.15 $M_f$ when changing both reference and target fits between levels, or 0.16 $M_f$ when changing only the reference), whereas varying the point reference start over $8\text{–}18\,M_f$ moves $X_2$ by 3.88 $M_f$ on Lev3. On SXS:BBH:2477, the former 3.0% difference similarly understated the 27.95% maximum matched-start level difference (shifting $X_2$ by up to 1.23 $M_f$ when changing both fits between levels, or 1.26 $M_f$ when changing only the reference, versus a 3.21 $M_f$ point-start span on Lev3).
- **Equal-mass aligned-spin sequence:**
  - The `N2` remnant-parameter start $K$ rises from **0.0 $M_f$** at $\chi_{\rm eff}=-0.969$ (SXS:BBH:1137) to **16.6 $M_f$** at $\chi_{\rm eff}=+0.994$ (SXS:BBH:0178; **21.8 $M_f$** at $\rho_{\rm peak}=500$).
  - For near-extremal SXS:BBH:0178, the former truncated reference (62.99, with 0.16% level agreement) shared strong truncation drift from 25.83 to 67.99 on Lev5 over $s=8\text{–}20\,M_f$. Higher-order `R45` references ($n\le 4$ and $n\le 5$ plus $(3,2,0)$ over $s=8\text{–}16\,M_f$ across Lev5 and Lev4) give $|C_{222}|=102.39\text{–}110.60$ ($D=3.85\%$) and shift the SNR-100 $n=2$ magnitude start from 17.03 to **22.12–22.81 $M_f$** for `N2`, and from 16.04 to **21.06–21.73 $M_f$** for `N2_mix` (`19.1–19.7 M_f` at SNR 50 and `25.6–26.6 M_f` at SNR 500).
  - Companion high-spin runs SXS:BBH:0172, 0176, 1497, and 2102 similarly give `R45` magnitudes and SNR-100 `N2` (`N2_mix`) magnitude starts of 95.75–104.91 and **21.43–22.22** (**20.40–21.17**) $M_f$, 91.15–99.70 and **20.76–21.49** (**19.77–20.49**) $M_f$, 41.53–48.72 and **14.74–15.71** (**14.07–14.99**) $M_f$, and 34.67–40.69 and **13.86–14.78** (**13.22–14.09**) $M_f$, respectively (with stronger reference-window sensitivity on 1497 and 2102).
- **Interpretation:** Reported ranges are extrema over discrete reference fits, not probability intervals or bounds on physical mode excitation. Residual phase drift persists even on SXS:BBH:0178 (0.53 and 0.37 rad on Lev5 for $N=4,5$). Passing these tests does not establish unbiased physical QNM recovery.

## Quick verification

With the bundled outputs in `results/` (including `results/sxs_validity_map.json`), the independent numerical audit and table consistency check run directly offline:

```bash
python3 verify_revision.py
python3 make_tables.py --check
```

`verify_revision.py` checks 3,724 QR-projected linear fits against SVD, recomputes 136,656 scalar magnitude crossings and 17,082 complex-distance crossings, and verifies 4,128 nonlinear map entries in `results/sxs_validity_map.json`. `make_tables.py --check` confirms that all 15 numerical tables in `solution.md` match the archived outputs.

## Full offline reproduction

With Python 3.10 and the packages listed in `requirements.txt` (`numpy`, `scipy`, `matplotlib`, `mpmath`), all results, tables, and figures reproduce offline from the bundled `data/*.npz` waveforms:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 reference_scan.py
python3 verify_revision.py --reference-only
python3 verify_spectrum.py
python3 analyze_ringdown_validity.py
python3 compare_dw_and_convergence.py
python3 validate_mcmc_and_lsa.py
python3 verify_revision.py
python3 make_tables.py --check
python3 make_figures.py
```

## Contents

- `solution.md`: full analysis, methodology, 15 numerical tables, and reproduction guide.
- `result.json`: structured summary of the partial claim, verification, open questions, and weakest step.
- `kerr_qnm.py`, `verify_spectrum.py`: Leaver continued-fraction Kerr QNM solver and continuation checks.
- `reference_scan.py`, `analyze_ringdown_validity.py`: second-overtone reference scan (`R2`/`R45`) and nonlinear remnant/frequency validity map.
- `compare_dw_and_convergence.py`, `validate_mcmc_and_lsa.py`: sampling/end-time/resolution convergence, Direct Wave comparison, Bayesian MCMC, and colored aLIGO noise spot checks.
- `verify_revision.py`, `make_tables.py`, `make_figures.py`: independent verification, table generator/checker, and figure generator.
- `fetch_sxs_data.py`, `rpdmb_reader.py`: optional SXS v3.0 CaltechDATA extraction scripts.
- `data/`: `catalog_summary.json` and 73 peak-aligned SXS strain `.npz` files.
- `results/`: archived numerical outputs (`sxs_validity_map.json`, `reference_ranges.json`, `reference_curves.csv`, `target_curves.csv`, `reference_projection.csv`, `reference_convergence.csv`, `convergence_and_dw.json`, `validation_mcmc_lsa_colored.json`, `spectrum_check.json`, `audit.json`, and `results/README.md`).
- `figures/`: six publication figures referenced in `solution.md`.
