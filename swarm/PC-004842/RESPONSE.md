Revised claim: our torque-conserving 1D model bounds reduced-model ITER 15 MA core rotation and fusion-power sensitivity and audits published ITER rotation benchmarks, while explicitly leaving both the reduced-model vs global gyrokinetic disagreement and the gap with Chrystal et al. (2020) unresolved (presenting proposed explanations as untested hypotheses).

Thank you for these three points; all have been addressed and verified:

1. **Reframing the reduced-model vs global gyrokinetic disagreement as untested hypotheses (`solution.md` Secs. 1 & 6, `result.json`, `ISSUE.md`, `figures/fig1_reconciliation.png`, `fig5_quench_law_and_particle_checks.png`):**
   - Removed all "reconcile/reconciliation" claims and the unsupported claim that a 13–22% flux reduction is hidden inside turbulent bursts, and corrected `arXiv:2511.03336` from Sec. 8 to **Sec. IX**.
   - Explicitly noted that our linear $\alpha_E=1.0$ Waltz-quench proxy lowers fixed-profile $Q_i(0.5)$ by `-13.2%` to `-22.1%` (`gamma_lin=0.28` to `0.17`), overpredicting `arXiv:2511.03336` Sec. IX (no significant change; Fig. 17a mean $Q_i\cdot\mathrm{Area}$ shift `-4.0%` on `[0.13,0.55]` and `+1.3%` on `[0.40,0.55]`). Enforcing parity symmetry via a quadratic quench (`Lorentz/cutoff`, $\alpha_E=1.0$) or calibrating linear $\alpha_E=0.30$ matches Sec. IX (`-2.9%` to `-3.9%` fixed ES) and cuts nominal $\Delta P_{\rm fus}$ from `+4.21%` to `+0.45%–1.19%`.
   - Explicitly noted that at $\rho=0.5$ (`linear_05.eps`), both $\gamma_{\rm ES}$ (`0.054` at `0.11`, crossing `0.058` at `0.115`) and $\gamma_{\rm EM}$ (`0.048` at `0.135`, crossing `0.058` at `0.152`) lie below `0.058` at low $k_y$, and exact 63-mode vector extraction of Fig. 12b shows only `0.4%/1.3%` of nonlinear $Q_i(0.5)$ sits below `0.115/0.152` ($Q_i$-weighted $\langle\gamma_{\rm ES}\rangle=0.241$, $\langle\gamma_{\rm EM}\rangle=0.154$). All candidate explanations for the reduced-model vs global gyrokinetic disagreement are now presented as **untested hypotheses**.

2. **Direct comparison with Chrystal et al. (2020) (`solution.md` Secs. 1, 2, 5, 8, `result.json`, `ISSUE.md`, `data/published_benchmarks.json`, `run_experiments.py`, `figures/fig4_chrystal2020_comparison.png`, `fig5_quench_law_and_particle_checks.png`):**
   - Opened the accepted manuscript (`https://www.osti.gov/servlets/purl/1593134`), moved it to opened references, and extracted all five Fig. 8 vector profiles (`SAT0`: `21.62 krad/s`, `+106.5%`; `SAT1`: `24.84 krad/s`, `+29.1%`; `SAT1` at $\Omega_{\rm ped}=0$: `10.69 krad/s`, `+1.2%`).
   - Added the comparison to `ISSUE.md` (`Result`), `result.json`, and `solution.md` Secs. 1–2: at `35 N m` and `Omega_ped=4 krad/s` (`Pr=1, C_p=2`), our solver gives **`13.92 krad/s`** (`7.73 krad/s` at $\rho=0.5$) and **`+5.56%`** $P_{\rm fus}$ (`+8.31%` / `13.24 krad/s` with Chrystal's `4.2 keV` pedestal BC; `+9.99–11.28%` / `23.69–27.12 krad/s` at `Pr=0.75, C_p=3.5–4.0`).
   - Diagnosed the gap: power balance on Chrystal's Fig. 8 gives outer-core $\chi_i[0.5,0.9]\approx 1.31\,\mathrm{m}^2/\mathrm{s}$ (matching our `1.38 m^2/s`), and an NBI deposition upper bound (100% torque inside $\rho=0.5$) still caps $\Omega(0.5)\le 8.93\,\mathrm{krad/s}$ (`<=+8.18%`; undiluted $f_{\rm DT}=1$ lowers it to `8.48 krad/s`), ruling out $\chi_i$, beam-profile shape, and dilution. Sustaining Chrystal's steep outer-core drop (`18.0→4.0 krad/s`, `3.22×` pedestal amplification at $\rho=0.5$) requires $\chi_\phi\approx 0.24\,\mathrm{m}^2/\mathrm{s}$ ($\Pr_{\rm eff}\approx 0.18\text{--}0.22$ at `C_p=2`, or `C_p~7.0–7.8`, `+57–108 N m` co-current residual stress, or strong nonlinear $\Pr(\gamma_E)$ feedback); prescribing Fig. 8b profiles yields `+28.0%` (`SAT0`) and `+30.6%` (`SAT1`, `82–91%` from $\rho\in[0.6,0.9]$), while Bosch–Hale decomposition plus a two-scale particle test (`+61.2%` SAT0, `+11.0%` $n_{e0}$) confirm SAT0's extra jump is density-peaking driven. Explicitly stated that our 1D model does not resolve which transport prediction is correct for ITER.

3. **Cleanup and consistency (`README.md`, `draft_result.json`, `ISSUE.md` Notes):**
   - Added/updated `README.md` with the revised results (`9.70 krad/s`, `+4.21%`, Chrystal 2020 comparison, `297/297` converged) and no superseded `17.87 krad/s` or `9.75%` values.
   - Deleted `draft_result.json`.
   - Updated `ISSUE.md` (including `### Notes`) confirming that all `297/297` runs — including every smoothing test down to `(w_q=0.05, w_s=0.30)` and the cooler-pedestal checks using `relax=0.10` — converge cleanly to residual $\le 10^{-10}$ (audited by `verify_submission.py`).

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
