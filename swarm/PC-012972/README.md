# PC-012972: Buoyancy Decay Times of Mantle-Plume Swells

Code, data, figures, and analysis addressing **PC-012972** (which physical processes set the buoyancy decay timescale $\tau = (\rho_a - \rho_i) V / Q_B$ of mantle-plume swells, and whether a single value near 45 Myr applies across all swell classes).

## Summary of Current Findings

- **Single Rayleigh-number definition & explicit SSC mappings:** All 2D Stokes, 3D lubrication, and 1D synthesis models use a single ambient-viscosity Rayleigh number $Ra_d(\eta_a) = \rho_a g \alpha \Delta T d^3 / (\kappa \eta_a)$ (2D insulating-base SSC fit: $Ra_c = 1688.1$, $a = 1.290$, $R^2 = 0.993$). Because direct 16-run 2D Stokes basal-BC tests show that multiplying the basal Biot number $Bi_{\mathrm{bg}}$ by $E_{\mathrm{ssc}}$ cannot be justified as a Stokes calibration, SSC enhancement is bracketed across five explicit structural mappings (`mult_Bi`, `div_tau`, `parallel_top`, `add_Bi`, `no_ssc`).
- **Consistent quasi-steady class predictions ($t_{\mathrm{age}} = \infty$, $\eta_a \in [10^{19}, 10^{20}]$ Pa$\cdot$s, $Bi_{\mathrm{bg}} \in [1, 5]$):** Across all 12 swell classes, predicted medians span a ~4–5× range in every mapping (`mult_Bi`: **51.0–206.8 Myr**; `div_tau`: **34.6–177.3 Myr**; `parallel_top`: **44.0–209.3 Myr**; `add_Bi`: **54.4–215.3 Myr**; `no_ssc`: **59.9–228.2 Myr**).
  - **Holds across all five mappings:** `on_ridge_thermal` (51.0 `mult_Bi` / 34.6 `div_tau` Myr) and `near_ridge_thermal` (57.0 / 46.1 Myr).
  - **Mapping-sensitive:** `on_ridge_comp` (74.3 `mult_Bi` fails; 64.9 `div_tau` / 70.3 `parallel_top` marginal) and `young_ocean_lt20Myr` (67.2 `mult_Bi` marginal; 56.9 `div_tau` holds).
  - **Fails above 45 Myr across all five mappings:** all eight old-oceanic and continental/cratonic classes, including **weak/fast Louisville-like swells** (**72.4 / 72.1 Myr**, 95% CI **48.0–110.3 Myr**; steady catalog value 84.6–88.8 Myr), fast (**104.2 / 96.2**) and slow (**143.9 / 115.3**) old ocean, old-ocean thermal (**103.6 / 95.0**) and compositional (**128.0–148.3**), continental mobile (**136.8 / 117.5**), and cratonic/amagmatic domes (**206.8 / 177.3 Myr**).
- **Strong plume-age dependence (constant flux $\gamma = 0$; confirmed by exact 1D Robin PDE, 16 direct 3D lubrication curves, and 2D Stokes Robin-sponge runs):**
  - $t_{\mathrm{age}} = 150$ Myr: all eight thick-lid classes remain fails-high (`F+`) in all five mappings.
  - $t_{\mathrm{age}} = 100$ Myr: six of eight remain `F+` in all mappings; weak/fast shifts to marginal (56.1–56.3 Myr).
  - $t_{\mathrm{age}} = 70$ Myr: weak/fast holds (46.1–46.2 Myr), cratonic/compositional stay `F+` (57.8–69.1 Myr), on-ridge thermal drops to 30.0–41.3 Myr (`div_tau` fails below 45 Myr), and **constant-flux Hawaii drops to 48.9–51.8 Myr** (`mult_Bi` 50.7, `div_tau` 48.9; 3D lubrication: 56.9/56.4 → 47.2/46.9 Myr) without any flux growth.
  - $t_{\mathrm{age}} = 50$ Myr: verdicts **invert**—old-ocean, continental, and cratonic medians drop to **40.3–44.9 Myr** (exact 1D PDE cratons: 39.8–41.2; direct 3D intraplate runs: 33.8–39.0 Myr), while all ridge, near-ridge, young-ocean, and weak/fast classes fail **below** 45 Myr (**26.5–38.3 Myr**).
  - $t_{\mathrm{age}} = 30$ Myr: all 12 classes fail below 45 Myr (**20.1–29.8 Myr**). Continuous age scans confirm `on_ridge_thermal` (95% CI $t_{\mathrm{age}} \ge 58.0\text{–}73.5$ Myr) and `cont_craton_amagmatic` ($t_{\mathrm{age}} \le 54.5\text{–}65.0$ Myr) are strictly disjoint by **3.5–11.0 Myr** in all five mappings.
- **Per-swell audit & withdrawal of revised global flux:** Across 13 benchmark hotspots, steady-state catalog fluxes exhibit a plate-speed-dependent deficit (**Spearman $\rho = -0.582, p = 0.037$** for `mult_Bi`; fast oceanic plates $U \ge 40$ mm/yr median ratio **0.26–0.31** vs slow/ridge **0.62–0.74**): Hawaii yields **0.88–1.18 Mg/s** across the five mappings vs **2.9 [2.2–3.5] Mg/s** in Ribe & Christensen (1999), **~4.0 Mg/s** in Ballmer et al. (2011), and **>4.2 [5.1–5.6] Mg/s** in Ma et al. (2026), with similar deficits on Samoa, Tahiti, Louisville, and Bermuda. In a Hawaii mechanism feasibility matrix, constant-flux 70 Myr alone matches Ribe & Christensen (**2.47–2.56 Mg/s**, $P=0.96\text{–}0.98$) without flux growth, whereas reaching Ma et al. requires combining mechanisms (e.g., low-$\eta$ `div_tau` + $f_{\mathrm{vis}} = 0.60 \to$ **5.50 Mg/s**). Diagnostic catalog runs across unconstrained age ($t_{\mathrm{age}} = 50$–150 Myr: **29.1–58.2 Mg/s**), low viscosity (`div_tau`: **46.8 Mg/s**), and observable volume fraction ($f_{\mathrm{vis}} = 0.60$: **41.5–48.5 Mg/s**) bracket Hoggard et al. (2020)'s 46.18 Mg/s (5 African domes: **1.50–6.56** vs 6.16 Mg/s) on both sides. The previously reported downward revision of the global plume flux is therefore withdrawn.

## Repository Contents

- `solution.md`: Complete technical report.
- `result.json`: Structured summary of claims, verification, and limitations.
- `reproduce.sh`: End-to-end offline reproduction script (~45 s using archived 2D/3D simulation CSVs; `--full` re-runs the 2D Stokes and 3D lubrication suites).
- `code/`:
  - `analytical_theory.py`: SymPy derivations, Dirichlet Fourier checks, and Crank-Nicolson 1D Robin finite-age PDE verification.
  - `stokes2d.py`, `stokes_patch2d.py`, `stokes_sponge_test.py`, `stokes_2p5d_richter.py`: 2D variable-viscosity thermochemical Stokes solver, 38-run suite, 16-run basal-BC test suite, convergence, deep-mantle sponge tests, and 2.5D cross-track Richter-roll composite-rheology shear-thinning tests (`data/stokes_2p5d_richter.csv`).
  - `lubrication3d.py`: 3D two-layer viscous gravity-current solver, Huppert (1982) & Robin benchmarks, 24 zero-exit runs (12 `mult_Bi`, 12 `div_tau`, incl. `hawaii_3d_const_t70`), 16 direct 3D finite-age evolution curves (`--age-curves`), and 4-level convergence.
  - `build_catalog.py`: Global 53-swell catalog from Hoggard et al. (2020) Table 2 and King & Adam (2014) Tables 3–4.
  - `synthesis_model.py`: Unified Monte Carlo synthesis across 12 classes, 5 SSC mappings, 6 uniform plume ages, paired benchmarks, 13-hotspot independent-flux comparison, fast-plate deficit correlation, geological-age diagnostic, Hawaii mechanism feasibility matrix, and diagnostic global-sum sensitivity.
  - `make_figures.py`: Generates `figures/fig1`–`fig5`.
- `data/`: Archived 2D/3D solver outputs (incl. `lubrication3d_age_curves.csv` and `stokes_patch2d_sponge_test.csv`), `swells_catalog.csv`, `swells_revised.csv`, `per_swell_independent_comparison.csv`, and `synthesis_summary.json`.
- `figures/`: Five summary figures (`fig1_stokes_physics.png` through `fig5_age_and_flux_audit.png`).

## Reproduction

```bash
bash reproduce.sh          # ~45 s, 1 core, offline (uses archived 2D/3D CSVs)
bash reproduce.sh --full   # full rerun including 2D Stokes & 3D lubrication suites
```
