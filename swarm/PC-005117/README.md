# PC-005117: Oxide Exsolution at the Top of Earth's Core and the Early Geodynamo

Conditional 1D compressible core thermal-entropy model coupled to a Gibbs–Duhem-consistent Fe–Mg–Si–O solubility framework (harmonizing Hirose et al. 2017, Badro et al. 2016, Wilson et al. 2022, and Wilson et al. 2023) evaluating the oxide exsolution rate and the resulting increase $\Delta k_{\max}$ in the largest core thermal conductivity compatible with an uninterrupted $\ge 3.4\ \mathrm{Gyr}$ geodynamo.

## Summary of Main Results

All values below are for the reference 1D well-mixed Grüneisen-adiabat core ($\gamma_G = 1.5$, $c_c = 750\ \mathrm{J\,kg^{-1}\,K^{-1}}$, $Q_{\mathrm{CMB}}(t) = 11 + 2|t|\ \mathrm{TW}$ for $t \in [-4.5, 0]\ \mathrm{Gyr}$, ohmic dissipation $E_J \ge 0$, present inner-core radius $r_{\mathrm{ic}}(0) = 1221\ \mathrm{km}$, exact bidirectional Fe+O mass conservation; matched post-dump non-exsolving baselines).

### 1. Coupled Stoichiometric Thermodynamic Runs (Onset Governed by Saturation)

In the coupled model, $\Delta k_{\max}$ depends sharply on whether saturation begins before $-3.4\ \mathrm{Ga}$:

| Case (initial wt% Mg / Si / O) | First Phase | $T_{\mathrm{sat}}$ (K) | Saturation Onset (Ga) | $k_{\max}^0 \to k_{\max}^{\mathrm{ex}}$ ($\mathrm{W\,m^{-1}\,K^{-1}}$) | $\Delta k_{\max}$ ($\mathrm{W\,m^{-1}\,K^{-1}}$) |
|---|---|---|---|---|---|
| `H17_S` (0 / 2 / 5) | $\mathrm{SiO_2}$ | 4551 | 3.00 (undersaturated at 4.5 Ga) | 96.0 $\to$ 111.6 | **+15.6** |
| `H17_F` (0 / 5 / 3) | $\mathrm{SiO_2}$ | 4723 | 2.48 (undersaturated at 4.5 Ga) | 89.2 $\to$ 101.0 | **+11.7** |
| `H17_R` (0 / 8.5 / 3) | $\mathrm{SiO_2}$ | 5044 | 3.53 (before 3.4 Ga) | 88.9 $\to$ 175.4 | **+86.6** |
| `W23_liqpyr` (1 / 0 / 5) | liquid-pyrolite MgO | 5653 | 4.50 | 94.8 $\to$ 97.6 | **+2.8** |
| `W23_B1` (1 / 0 / 5) | solid B1 MgO | $\ge 6000$ | 4.50 | 94.6 $\to$ 95.4 | **+0.8** |
| `FP_1Mg_5O` (1 / 0 / 5) | $(\mathrm{Mg,Fe})\mathrm{O}$ fp | $\ge 6000$ | 4.50 | 94.4 $\to$ 95.1 | **+0.7** |
| `FP_1Mg_2Si_5O` (1 / 2 / 5) | fp $\to$ $\mathrm{SiO_2}$ | $\ge 6000$ | 4.50 | 94.1 $\to$ 109.0 | **+15.0** (+15.7 at $f_{\mathrm{FeO}}=5$) |
| `Badro16` (1.5 / 0 / 5) | MgO (ideal, Eq. 7) | 5760 | 4.50 | 94.5 $\to$ 113.1 | **+18.6** |

### 2. Direct Coupled-ODE Monte Carlo Uncertainty Propagation ($N = 1000$)

Every draw is evaluated directly through the full coupled core thermal-entropy ODE solver and a matched post-dump non-exsolving control (`mc_coupled_draws.csv`; validated against $\Delta t = 5\ \mathrm{Myr}$ on $N_{\mathrm{val}} = 40$ draws with MAD $\le 0.12\ \mathrm{W\,m^{-1}\,K^{-1}}$):

- **`H17_F` $\mathrm{SiO_2}$ (5 wt% Si, 3 wt% O):** median **11.5 [p16–p84: 0.0, 73.9] $\mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[-2.5, 88.1]$, $P(\ge 20) = 30.9\%$, $P(\ge 50) = 29.8\%$, matching the $30.9\%$ of draws that reach saturation before $3.4\ \mathrm{Ga}$).
- **`W23_liqpyr` liquid-pyrolite MgO (1 wt% Mg, 5 wt% O):** median **2.9 [1.9, 4.3] $\mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[1.5, 5.4]$, $P(\ge 20) = 0.0\%$).
- **`FP_1Mg_5O` $(\mathrm{Mg,Fe})\mathrm{O}$ ferropericlase (1 wt% Mg, 5 wt% O):** median **0.8 [0.5, 1.4] $\mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[-2.8, 11.5]$, $P(\ge 20) = 2.0\%$).
- **`W23_B1` pure solid B1 MgO (1 wt% Mg, 5 wt% O):** median **0.9 [0.7, 1.2] $\mathrm{W\,m^{-1}\,K^{-1}}$** (p05–p95 $[0.6, 1.4]$, $P(\ge 20) = 0.0\%$).

### 3. What-If Imposed-Rate Tests vs. Hypothetical Non-Depleting Rate Sensitivities

- **What-if mass-consistent stoichiometric imposed-rate tests (forced active from $4.5\ \mathrm{Ga}$, bypassing saturation onset, with exact elemental depletion and residual-liquid buoyancy):**
  - $10^{-6}\ \mathrm{K}^{-1}$ ferropericlase removed from (1 wt% Mg, 5 wt% O; 0.12 wt% oxide): **+4.4 $\mathrm{W\,m^{-1}\,K^{-1}}$**.
  - $4\times 10^{-5}\ \mathrm{K}^{-1}$ $\mathrm{SiO_2}$ removed from (2 wt% Si, 5 wt% O; 3.48 wt% oxide): **+123.3 $\mathrm{W\,m^{-1}\,K^{-1}}$**; from (5 wt% Si, 3 wt% O; 3.53 wt% oxide): **+91.4 $\mathrm{W\,m^{-1}\,K^{-1}}$** (+81.5 with $L_{\mathrm{ox}} = 4.3\ \mathrm{MJ\,kg^{-1}}$).
  - *Important caveat:* In the coupled thermodynamic model, initial (2, 5) and (5, 3) wt% are **undersaturated at $4.5\ \mathrm{Ga}$** ($T_{\mathrm{CMB}}(-4.5\ \mathrm{Ga}) = 5078$ and $5409\ \mathrm{K}$ vs. $T_{\mathrm{sat}} = 4551$ and $4723\ \mathrm{K}$), reach $\mathrm{SiO_2}$ saturation only at **~3.00 and ~2.48 Ga**, and give only **+15.6 and +11.7 $\mathrm{W\,m^{-1}\,K^{-1}}$** (capping the same $4\times 10^{-5}\ \mathrm{K}^{-1}$ imposed rate at those saturation temperatures reproduces $+15.4$ and $+12.3\ \mathrm{W\,m^{-1}\,K^{-1}}$).
- **Hypothetical constant-composition (non-depleting) rate-sensitivity comparison (*not mass-consistent*):** Holding 5 wt% O fixed with 0 Si and 0 Mg and removing no elements yields hypothetical rate-sensitivity values of **+4.8** ($10^{-6}\ \mathrm{K}^{-1}$) and **+154.7 $\mathrm{W\,m^{-1}\,K^{-1}}$** ($4\times 10^{-5}\ \mathrm{K}^{-1}$; +126.6 at fixed 3 wt% O). These values do **not** apply to the stated core composition because omitting O depletion artificially preserves present-day compositional entropy $E_g(0)$ and inflates inner-core age.
- **Diffusive/barodiffusive CMB trapping:** If light elements remain trapped in a stagnant non-convecting CMB layer, the 3.4 Gyr cooling-driven yield is suppressed to $0.0021\text{--}0.0211$ of bulk equilibrium ($D = 10^{-10}\text{--}10^{-8}\ \mathrm{m^2\,s^{-1}}$), reducing $\Delta k_{\max}$ to $\le 2.6\ \mathrm{W\,m^{-1}\,K^{-1}}$.

### Scope Caveat

These results are conditional 1D estimates (no dynamic basal magma ocean energy/mass-exchange model, no 3D double-diffusive MHD dynamo simulations, and uncertain initial core composition, $Q_{\mathrm{CMB}}(t)$, and high-$P,T$ solubility laws); the underlying question for Earth remains open.

## Files

- `solution.md` — Full derivation, benchmarks, reconciliation tables, sensitivities, convergence checks, and discussion.
- `result.json` — Machine-readable summary of the scope-bounded claim, verification, and limitations.
- `thermo_model.py` — Gibbs–Duhem UIFF activity model, $K_{\mathrm{sp}}(P,T)$ fits, ferropericlase solid solution, and multi-phase stoichiometric equilibrium solver.
- `core_evolution.py` — 1D compressible PREM core structure, exact Fe+O mass-conserving thermal-entropy ODE solver, $k_{\max}$ solver, and spherical diffusion–barodiffusion PDE solver.
- `run_all.py` — Unified calculation and plotting suite generating `results_summary.json`, `phase_grid.csv`, `mc_coupled_draws.csv`, `convergence_checks.csv`, and `fig1`–`fig4`.
- `verify_suite.py` — Independent verification audit (CSV/JSON parity, shift decomposition, onset-gap & `(5 Si, 3 O)` onset-cliff checks, formalism/Margules/MC-tail diagnostics, extended coupled MC, independent-seed MC replication) generating `verification_audit.json`.
- `reproduce.sh` — Runs the complete suite (`run_all.py` and `verify_suite.py`) within $\le 2$ CPU cores and $<4\ \mathrm{GB}$ RAM.
- `results_summary.json`, `verification_audit.json`, `phase_grid.csv`, `mc_coupled_draws.csv`, `convergence_checks.csv` — Reproducible data outputs.
- `fig1_phase_saturation.png`, `fig2_exsolution_rates_transport.png`, `fig3_thermal_evolution_entropy.png`, `fig4_delta_kmax_sensitivity.png` — Figures referenced in `solution.md`.

## Reproduction

```bash
bash reproduce.sh
```

Set `PC5117_WORKERS=1` for single-core execution (defaults to 2 workers). Full end-to-end reproduction (`run_all.py` + `verify_suite.py`) takes ~50 minutes on 2 CPU cores.
