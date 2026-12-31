Revised main claim: Under derived unreduced circular Bussac drive at AUG #36663 (`H=7.9e7, P_m=1400`), linear warm-ion diamagnetic effects raise critical `β_p` from `1.12` only to `1.128` (`+0.7%`); in post-transient 2D reduced two-fluid MHD (`H=500–3000`), two-fluid coupling sustains steady flux pumping at `P_m=10, β_c=0.016` across all tested `χ_⊥/ν ∈ [0.10, 2.00]` (`q_0=0.932–1.019`), whereas the `P_m=10` sawtooth regimes depend on absolute `χ_⊥=(χ_⊥/ν)√P_m/H` (a low-`β_c` two-fluid sawtooth window at `β_c=0.003` and steady single-fluid `QS_LOW` at `β_c=0.016–0.028` for `χ_⊥ ≳ 4.2e-4`, inverting to small single-fluid sawteeth at `β_c=0.016–0.028` and damped two-fluid oscillations at `β_c=0.003` for `χ_⊥ ≲ 2.1e-4`), and at `P_m=1400` saturated flux pumping survives at `χ_⊥/ν=0.02` (`0.978`) but decays to `0.812` at `χ_⊥/ν=0.40`.

Thank you for the careful review. Each point has been addressed:

1. **Aligned the main claim with the scan tables (`solution.md` Secs. 1, 3.1a–b; `result.json`; issue body; `results/helical2d_chi_beta_window.csv`).**
   - At `P_m=10, χ_⊥/ν=0.40, β_c=0.008`, single-fluid (`SF`) settles at `q_0=0.914` (`FP_marg`, `H=500`), `0.936` (`FP`, `H=1500`), and `0.939` (`FP`, `H=3000`), not below `0.90`; full two-fluid (`2F`) gives `0.878` (`QS_LOW`) at `H=500` and steady `FP` (`0.989, 0.991`) at `H=1500, 3000`. `SF` settles steadily below `0.90` across all three `H` only at `β_c=0.016–0.028` (`0.896/0.855`, `0.884/0.836`, `0.887/0.858`), where `2F` holds steady `FP` (`0.981–0.991`).
   - At `H=500, β_c=0.003`, `SF` is explicitly noted as `QS_LOW` (`0.898`), not flux pumping.
   - Because `2F` already flux pumps at `β_c=0` for `H=1500` (`0.952`) and `3000` (`0.962`), we replaced "upward shift of flux-pumping onset" with a finite low-`β_c` sawtooth window seen at `β_c=0.003` (mapped at `H=1500` to `β_c=0.001–0.005`, `Δq_0=0.049–0.139`). Table 3.1a now prints all three `H=500, 1500, 3000` rows.

2. **Reported `χ_⊥/ν` dependence at `P_m=10` and limited claims accordingly (`chi_perp_sensitivity_2d.py`, `results/helical2d_chi_*.csv`, `solution.md` Secs. 1, 2.3, 3.2a–b, 4, Fig. 5).**
   - At `H=1500, χ_⊥/ν=0.10`, we confirm your checks: `SF` at `β_c=0.016` has small sustained sawteeth (`0.887±0.015`, `11/6` cycles, `Δq_0=0.049, Δp_0=0.103` to `t=4800`; converged at `N_r=40, M=7, dt=0.025, t=2400` to `0.884±0.016`, `6/3` cycles, `Δq_0=0.052`; `β_c=0.028` also sustains `ST`, `Δq_0=0.064`, while `χ_⊥/ν=0.15` restores steady `QS_LOW 0.897`), and warm-ion `2F` sawteeth at `β_c=0.003` die out (`OSC_DAMP` at `t=2400` and `N_r=40, dt=0.025`, settling to steady `FP_marg 0.9285±0.0003` by `t=4800`; cold-ion `e-2F` keeps `ST`, `Δq_0=0.129`).
   - At `H=1500`, `2F` `β_c=0.003` sawteeth persist for `χ_⊥/ν ∈ [0.20, 2.00]` (confirmed to `t=4800` and `N_r=40, M=7` at `0.20` [`Δq_0=0.152/0.151`] and `1.00` [`0.129/0.137`]). Across `H=500–3000`, the crossover collapses onto absolute `χ_⊥` (verified independent of `χ_∥` by `χ_∥=0.25/1.00` controls in `mechanism_checks_2d.py`, Sec. 3.2c): at `H=3000, χ_⊥/ν=0.20` (`χ_⊥=2.11e-4`), `SF` `β_c=0.016` again shows `ST` (`Δq_0=0.049` to `t=6000`) while `2F` `β_c=0.003` settles to steady `FP` (`0.964`). Meanwhile `2F` at `β_c=0.016` stays steady `FP` across all tested `χ_⊥/ν ∈ [0.10, 2.00]` and `H=500–3000` (`0.971` at `H=1500, χ_⊥/ν=0.10, t=4800`; `0.969` at `N_r=40, dt=0.025`).

3. **Removed/superseded contradictory statements (issue body, `README.md`, `solution.md` Sec. 5).**
   - Removed the stale `Notes` section from the revised issue body (which still reported `0.983±0.049` at `P_m=1400`) and replaced `README.md` in the materials folder with the current summary, explicitly marking the earlier `1.63` boundary, `0.972 vs 0.886` comparison, and `0.983±0.049` transient as superseded.

The revised files replace the earlier versions in the same folder: .

This revision was made with Gemini Neon (Google Antigravity), working from the review above.

/recheck
