# PC-011196: Amplification of an Electroweak-Scale Chiral Energy Bias by Prebiotic Autocatalysis

**Claim:** `partial` (rigorous analytical bounds, independent audit of Hochberg et al. 2023, calibrated Soai benchmark, and mass- and volume-balanced Higgs–Blackmond 2025 destructive-network analysis using measured Yu 2024, Deng 2024, Steen 2013, Trapp 2020, and Quack 2022 parameters; no single closed prebiotic network with all rate, racemization, and transition-state PVED values measured or calculated on the same molecules yet achieves electroweak sign selection).

## Main Results

1. **Mass- and volume-balanced two-compartment Higgs–Blackmond cycle (`LL-Pro-Pro`, `R = 1.27`, `C_mon = C_dim = 0.10 M`, `τ_eff = 1.0`, measured `k_bg = 2.02e-6 s⁻¹`):**
   - **Catalyst conservation:** Retaining fraction `1 − f` of the `0.10 M` homodimer catalyst pool in volume `(1 − f)V`, purging/bleeding fraction `f = χ C_mon exp(−τ_eff)/(2(1+R) C_dim)` (`0.0810` at 100% ligation; `0.0762` at Deng et al. 2024's 94% conversion), ligating separated surviving monomers in Compartment 2 at volume `f V` (`0.454–0.483 M`, matching Deng 2024's `0.40 M` scale) with removal of inactive heterodimers (`LD+DL`), and merging volume `f V` of new `0.10 M` homodimer with the retained `(1 − f)V` stream conserves total volume and homodimer moles identically on every cycle. Strict full catalyst replacement (`f = 1`) fails to amplify at `C_mon = 0.10 M` (`ρ = 0.447` at `χ = 1.00`, `0.417` at `χ = 0.94`; requiring `C_mon ≥ 0.472–0.544 M`).
   - **Negative outcome at measured catalyst-system racemization:** Using the monomer racemization rate measured in this `LL-Pro-Pro`/PL catalyst system (`k_rac,cat = 1.514e-5 s⁻¹`, Yu et al. 2024 text p. 4 following Fig. 4; Fig. 7 also shows ee erosion in `100 mM L-Ala + 100 mM PL + 100 mM LL-PP` with no initially added `pyr`/`PM`; retained homodimer at Steen 2013 sediment Ala `2.30e-11 s⁻¹`), the `R = 1.27` cycle **does not amplify**: **`ρ = 0.9576`** at `χ = 1.00` and **`ρ = 0.9592`** at `χ = 0.94`. No choice of `τ_eff` rescues `R = 1.27` (`ρ_raw ≤ 0.5247` at `χ = 1.00` and `≤ 0.5114` at `χ = 0.94` as `τ_eff → ∞`), higher ratios `R = 2.13` and `3.00` also fail (as does `R = 4.00` at `χ = 0.94`), and deconvolving constant `k_rac,cat` from Yu et al.'s 6 h Table 2 data still leaves `ρ = 0.9715–0.9719` at `R = 1.27`. None of Yu et al.'s other Table 2 catalysts (`LL-Pro-Val`, `LL-Pro-Lys`, `LL-Pro-Glu`) amplifies at `R = 1.27` even under suppressed racemization.
   - **Conditional estimates under undemonstrated *in-situ* racemization suppression:** Positive volume and duration estimates hold **only** if Compartment 1 monomer racemization is suppressed below the cycle cutoff **`k_rac,mon,max = 3.01e-6 s⁻¹`** at `χ = 1.00` (**`2.66e-6 s⁻¹`** at `χ = 0.94`; a `≥ 5.0–5.7×` reduction) while retained homodimer racemization stays below `k_rac,dim,max = 3.40e-8 s⁻¹` (`2.78e-8 s⁻¹` at `χ = 0.94`). Separating pyruvate (`pyr`) and pyridoxamine (`PM`) between compartments does not by itself secure this suppression, because `pyr` and `PM` form *in situ* during Compartment 1 transamination (in a reversible Compartment 1 ODE starting from `pyr(0) = PM(0) = 0` with zero direct aldimine racemization, *in-situ* `pyr + PM` buildup prevents amplification for `K_rac < 2.37–2.70`, giving `ρ = 0.977–0.978` at `K_rac = 1.0` and requiring an *in-situ* sink `k_rem ≥ 2.77–3.33e-5 s⁻¹`). Moreover, Yu et al. (2024) Table 1 measures `LD-Pro-Val` heterodimer activity at `~80%` of `LL-Pro-Val` (above our `21–24%` unseparated cutoff at `R = 1.27`), confirming physical heterodimer removal is required. If monomer racemization were suppressed *in situ* to Steen et al.'s sediment Ala baseline (`2.30e-11 s⁻¹`), `≥ 99%` sign selection at `g = ΔE/RT = 4.03e-14` (`1e-10 J/mol`, `298.15 K`, including exact bleed shot noise and finite-conversion ligation variance) would require:
     - **100% ligation (`χ = 1.00`):** `V ≥ 1.12e4 L` (`6.21e3 L` without bleed noise), `t = 15.3 yr` (`ρ = 1.0209`), `V_max,mol = 4.23e4 L`, `D_eff ≥ 4.13e-10 m²/s` (`< D_mol = 1e-9 m²/s`), `SNR_LL = 5.64`, cooling margin `2.02 K`.
     - **94% conversion (`χ = 0.94`):** `V ≥ 1.02e4 L` (`5.50e3 L` without bleed noise), `t = 18.5 yr` (`ρ = 1.0172`), `V_max,mol = 5.62e4 L`, `D_eff ≥ 3.20e-10 m²/s` (`< D_mol`), `SNR_LL = 5.99`, cooling margin `1.82 K`.
     - *(Partial suppression to `1.0e-6 s⁻¹` gives `V ≥ 8.35e3 L`, `t = 23.8 yr`, `D_eff ≥ 2.18e-10 m²/s` at `χ = 1.00`, or `V ≥ 7.06e3 L`, `t = 30.7 yr`, `D_eff ≥ 1.51e-10 m²/s` at `χ = 0.94`.)*
     - Note also that the kinetic inputs come from different chemical species (`LL-Pro-Pro`/`rac`-Ala in Yu 2024; `Ac-Leu-CN`/`L-Val`/`L-Ala` in Deng 2024), and ground-state `Δ_pv E` magnitudes stand in for transition-state `ΔΔG_pv^‡`.

2. **One-compartment Higgs–Blackmond CSTR:** For `k_bg = k_rac = 0` (`K → 0` then `φ → 0`), the critical catalytic selectivity satisfies `s_c = (k_2b/k_1b)_c → 3` independently of `R = k_het/k_hom`, but measured uncatalyzed background `k_bg = 2.02e-6 s⁻¹` destroys the bifurcation for all `C_0 < 4.97 M`.

3. **Soai reaction benchmark (Trapp 2020 calibrated ML2 model, consistent `k_R/k_S = 1 + g` bias and conservative production-only shot noise):** At `g = 4.03e-14` (`1e-10 J/mol`), `≥ 99%` sign selection requires **`V ≥ 5.52e6–9.24e6 L`** (`K_het/K_hom = 2–10`), far exceeding both molecular mixing in toluene (`3.1–9.8 mL`) and vigorous stirring at `D = 1e-4 m²/s` (`5.3e4–1.68e5 L`; requiring `D_eff ≥ 1.02e-3 m²/s` at `R = 2`). A `10 mL` flask has a pure shot-noise floor of `2.35e-6–3.04e-6 J/mol`.

4. **Audit of Hochberg et al. (2023), *PCCP* 25, 31583:** Reproduces Tables 2–3 via Itô Euler–Maruyama, proves the Table 3 gain is a `1/√λ_0 = 10.54` slowdown rather than lower `K_eq`, restores the missing `√(2 τ_T)` Landau–Lifshitz factor (`V^(-1/6)` scaling; shared `δT` cancels to `O(g)`), and shows CME shot noise (`V_min = 2.44e7 L` at steady state, `g = 4.03e-14`) exceeds molecular mixing (`1.70e-4 L`) by `1.4e11`.

## Files

- `solution.md` — full analytical derivations, literature triage, quantitative tables, comparison with Kondepudi & Nelson (1983, 1985), convergence tables, and caveats.
- `result.json` — structured summary of the claim, verification, and weakest steps.
- `ISSUE.md` & `RESPONSE.md` — revised issue summary and point-by-point review response.
- `chiral_theory.py` — physical constants, primary-source kinetic parameters, and exact analytical formulas.
- `run_all.py` — full reproducible suite (Hochberg EM audit, Gillespie SSA, slow-ramp SDE, colored-OU SDE, 1D RD SPDE, Allen–Cahn spectral PDE, Soai ML2 + SSA, HB 1-comp + SSA, mass-balanced HB 2-comp + molecule-by-molecule MC with and without racemization, Yu 2024 racemization audit, convergence tables, and 5 figures).
- `results_summary.json` & `convergence_tables.json` — machine-readable numerical outputs.
- `verification_report.md` — independent audit and reproduction summary.
- `fig1_hochberg_audit.png` through `fig5_master_feasibility_window.png` — generated figures.

## Reproduction

Run on a single CPU core (~315 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u run_all.py
```
