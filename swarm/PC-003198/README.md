# PC-003198: The Radial Acceleration Relation and Its Intrinsic Scatter in ΛCDM Disk Galaxy Simulations

Self-contained code, data, and analysis comparing the Radial Acceleration Relation (RAR), its intrinsic scatter $\sigma_{\rm int}$, residual structural correlations, and inner non-monotonic hooks between SPARC ($N = 149$ disks), 34 cosmological hydrodynamical $\Lambda$CDM disks (16 EAGLE RecalL0025N0752 + 18 FIRE-2 DR2 across Core, MHD+, and Cosmic Ray feedback, including 5 exact matched-IC 3-way triplets), and a matched-$N = 149$ semi-empirical $\Lambda$CDM halo-response ladder.

## Summary of Main Results

- **Gravitational RAR scatter reduction:** Under identical SPARC-matched mock observation and hierarchical Bayesian marginalization over $(D, i, L_{3.6}, \Upsilon_{\rm disk}, \Upsilon_{\rm gas}, \Upsilon_{\rm bul})$, SPARC gives $\sigma_{\rm int} = 0.0344 \pm 0.0010$ dex ($a_0 = 1.0321 \pm 0.0308 \times 10^{-10}\,\mathrm{m\,s^{-2}}$; GP correlated noise $0.0005 \pm 0.0005$ dex). Nuisance marginalization absorbs $71.8\text{–}98.8\%$ of SPARC-grid noiseless gravitational RAR variance ($71.8\text{–}98.4\%$ for EAGLE + FIRE-2 midplane; $86.9\text{–}96.4\%$ in the $N=149$ ladder), lowering post-marginalization scatter from raw noiseless RMS ($0.0829\text{–}0.1128$ dex hydrodynamical; $0.1206\text{–}0.1502$ dex ladder) to $0.0333$ dex for EAGLE (16 fixed halos), $0.0113\text{–}0.0222$ dex for FIRE-2 midplane gravity (Core $0.0113$ across 8 fixed halos, MHD+ $0.0182$ across 5, CR $0.0222$ across 5; $0.0109\text{–}0.0128$ dex spherical), and $0.0228\text{–}0.0459$ dex for the $N=149$ $\Lambda$CDM ladder (GP $\le 0.0131$ dex). Because the hydrodynamical intervals reflect mock observations of small fixed halo sets and FIRE-2 Core's midplane median ($0.0113$ dex) sits well below SPARC ($0.0344 \pm 0.0010$ dex), we limit this conclusion to the measured variance reduction and leave population-level gravitational scatter agreement with SPARC (accounting for galaxy selection and halo sampling) open.
- **Observable, asymmetric-drift-corrected FIRE-2 cold-HI kinematics:** Restricting FIRE-2 HI curves to observable surface densities ($\Sigma_{\rm HI} = \Sigma_{\rm HIHe}/1.33 \ge 1\,M_\odot\,\mathrm{pc}^{-2}$, matching SPARC's $R_{\rm HI}$ where median $R_{\max}/R_{\rm HI} = 0.99$) and applying pressure-support (asymmetric-drift) corrections cuts mock joint HI scatter roughly in half in Core/MHD+ (from $0.1680 / 0.2379 / 0.1142$ dex uncut and uncorrected) to:
  - **FIRE-2 Core ($N=8$):** $\sigma_{\rm int} = 0.0678\text{–}0.0866$ dex, $a_0 = 0.86\text{–}1.13$ ($0.0694\text{–}0.0824$ dex, $a_0 = 0.67\text{–}0.78$ excluding dispersion-dominated `m11e_core`; $0.0713$ dex, $a_0 = 0.80$ for $\Sigma_{\rm HIHe} \ge 1$ + $V_\phi^2 + \sigma_R^2$), GP $0.014\text{–}0.035$ dex.
  - **FIRE-2 MHD+ ($N=5$):** $\sigma_{\rm int} = 0.1167\text{–}0.1351$ dex, $a_0 = 0.19\text{–}0.22$ ($0.1260$ dex, $a_0 = 0.22$ for $\Sigma_{\rm HIHe} \ge 1$ + $V_\phi^2 + \sigma_R^2$), GP $0.029\text{–}0.087$ dex.
  - **FIRE-2 CR ($N=5$):** $\sigma_{\rm int} = 0.0687\text{–}0.1090$ dex, $a_0 = 0.80\text{–}1.04$ ($0.1115$ dex, $a_0 = 0.68$ for $\Sigma_{\rm HIHe} \ge 1$ + $V_\phi^2 + \sigma_R^2$), GP $0.021\text{–}0.045$ dex.
  Under independent errors this remains $2.0\text{–}3.9\times$ SPARC due to residual non-equilibrium radial inflows and central HI cavities in bursty dwarfs. Restricting to kinematically calm FIRE-2 Core disks ($\kappa_{\rm gas} \ge 0.75$, $N=5$) yields $0.0478$ dex ($0.0477\text{–}0.0481$ dex; $0.0572\text{–}0.0597$ dex across all $N=11$ calm runs), which is a **mixed-mass fit** dominated by massive spirals (3 of 5 calm Core galaxies exceed $M_{\rm bar} = 10^{10}\,M_\odot$ and supply $85.4\%$ of fitted HI points), leaving calm-dwarf agreement with SPARC dwarfs ($0.0461 \pm 0.0023$ dex) open.
- **Matched-IC feedback triplets (1 $L^\star$ spiral + 4 matched sub-$L^\star$ dwarfs):** Switching from Core to cosmic rays shifts the $L^\star$ spiral `m12i` nearly parallel to the RAR ($+0.018$ dex). Across the **four matched sub-$L^\star$ dwarfs (`m11b, m11d, m11h, m11i`)**, three cored dwarfs rise (`m11h` $+0.034$, `m11d` $+0.169$, `m11i` $+0.279$ dex), **while the fourth matched sub-$L^\star$ dwarf, cuspy gas-rich `m11b`, moves the opposite way—mean RAR residual lower by $0.137$ dex** (from $+0.155$ to $+0.018$ dex) as its stellar and HI masses nearly double at fixed $V_{\rm flat}$. In the counterfactual baryon-vs-DM swap decomposition (`analyze_hi_mechanisms.py`, using all gas consistently in total acceleration $g_{\rm tot} = g_{\rm bar,all} + g_{\rm DM}$), `m11b` gives $(\Delta_{\rm bar}, \Delta_{\rm DM}, \Delta_{\rm cross}) = (-0.111, -0.027, +0.001)$ dex, `m11h` gives $(+0.03164, +0.00635, -0.00430)$ dex, `m11d` gives $(+0.075, +0.098, -0.004)$ dex, `m11i` gives $(+0.239, +0.029, +0.011)$ dex, and `m12i` gives $(+0.070, -0.031, -0.021)$ dex.

## Files

- `solution.md`: Complete scientific write-up, tables, convergence/sensitivity analysis, and references.
- `result.json`: Machine-readable claim and verification metadata.
- `rar_inference.py`: Hierarchical Bayesian nuisance-marginalization and GP velocity-noise inference engine.
- `run_rar_analysis.py`: End-to-end deterministic analysis driver (SPARC, synthetic calibration, EAGLE, FIRE-2 gravitational + observable/AD HI modes, matched-IC triplets, $N=149$ ladder, and convergence/sensitivity suites).
- `analyze_hi_mechanisms.py`: Targeted diagnostic driver reproducing the all-gas counterfactual Core $\to$ CR baryon-vs-DM triplet decomposition, non-equilibrium HI kinematic correlations, mixed-mass calm ($\kappa_{\rm gas} \ge 0.75$) vs. disturbed ($\kappa_{\rm gas} < 0.70$) regularity split with spiral/dwarf point fractions, and `kin_HI_AD` Laplace-vs-IS verification (`results/hi_mechanisms.json`).
- `summarize_rar.py`: Prints formatted Markdown summary tables from `results/rar_results.json`.
- `validate_mcmc.py`: Independent 38D `emcee` MCMC cross-check of the analytic-gradient Laplace engine.
- `extract_fire2.py`: Raw FIRE-2 DR2 snapshot profile extractor (pre-extracted tables are in `data/`).
- `data/`: Official SPARC MRT tables and pre-extracted EAGLE and FIRE-2 CSV metadata/profiles.
- `results/`: Deterministic outputs (`rar_results.json`, `matched_ic_triplets.csv`, `hi_mechanisms.json`).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_rar_analysis.py --data-dir data --out-dir results --n-mc 20 --workers 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_hi_mechanisms.py --data-dir data --out-dir results --n-mc 20 --workers 2
python3 summarize_rar.py results/rar_results.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 validate_mcmc.py
```
