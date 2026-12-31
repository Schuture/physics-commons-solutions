# PC-005910: Modeled Switchback Effects on Solar-Wind Electron Heat Flux

Two-stage first-principles calculation addressing **PC-005910** (*Do magnetic switchbacks change the radial evolution of solar-wind electron heat flux?*), combining:

1. **Stage 1 (`boris_dip_scattering.py`):** Relativistic, Maxwell–Faraday-exact Boris test-particle simulation of electron pitch-angle scattering by broadband parallel whistler packets inside divergence-free 1D magnetic dips ($\omega_{pe}/\Omega_{ce}=87$).
2. **Stage 2 (`strahl_fp_transport.py`):** Exact conservative steady-state total-energy focused-transport Fokker–Planck PDE from $10\,R_\odot$ to $1\text{ au}$ (plus an exact particle-number-conserving 3D $(s,W,\mu)$ continuous Coulomb slowing-down benchmark), anchored to opened Parker Solar Probe (PSP) and Solar Orbiter observations (Li et al. 2026, Badman et al. 2021/2026, Colomban et al. 2024, Halekas et al. 2020/2021, Pecora et al. 2022, Cattell et al. 2021/2022, Agapitov et al. 2020, Huang et al. 2023).

## Summary of Results (Verdict: `partial`)

Under PSP-constrained switchback statistics ($10\text{–}55\,R_\odot$), using the global path-averaged encounter rate $P_{\rm SB}\,\nu_{\rm SB}$ normalized per folded arc length ($P_{\rm SB}\,\nu_{\rm SB}/\lambda_{\rm SB}$, eliminating encounter double-counting) and magnetostatically derived field-line folding $\lambda_{\rm SB} = (1 - \kappa_{\rm fold} P_{\rm SB}\,\nu_{\rm SB}\,\tilde{D}_{\rm SB})^{-1}$ across the full parameter range $\kappa_{\rm fold} = 2 z_{\rm in} c_{\rm mean} \in [1.5, 3.8]$ (plus $\kappa_{\rm fold}=1.0$ median $90^\circ$ reference):

- **Amplitude-dependent near-Sun strahl broadening:** At $0.3\text{ au}$, strong $300\text{ eV}$ strahl broadening (`PAW HWHM` rising from $17.5^\circ$ baseline / $18.1^\circ$ path-only to $46.5^\circ\text{–}47.9^\circ$; mean cosine $\langle\mu\rangle$ falling $-16.0\%$ to $-18.2\%$) requires intense-packet whistler amplitudes ($\delta B_w/B_0 = 0.03\text{–}0.10$) applied across encounters. At mean-to-moderate observed amplitudes ($\delta B_w/B_0 = 0.005\text{–}0.01$), $300\text{ eV}$ broadening is minimal ($18.2^\circ\text{–}18.6^\circ$; $\Delta\langle\mu\rangle = -3.3\%$ to $-7.9\%$, with lower-energy $120\text{–}150\text{ eV}$ electrons broadening strongly at $0.01$). Intermittent mixtures ($5\text{–}20\%$ intense $0.03$ packets, $80\text{–}95\%$ mean $0.005$) produce moderate $300\text{ eV}$ widths ($25.6^\circ\text{–}33.6^\circ$), and continuous heavy-tailed log-normal amplitude distributions anchored to the observed mean $\langle\delta B_w/B_0\rangle=0.005$ ($\sigma_{\log_{10}}=0.3\text{–}0.6\text{ dex}$) are capped by nonlinear phase-trapping saturation to $19.8^\circ\text{–}25.5^\circ$ and $\le 0.20\%$ dips-only drag drop.
- **Negligible conservative heat-flux drop:** Under strict particle-flux conservation (`coulomb_loss_fac = 0`), steep $r^{-2}$ magnetic mirroring limits physical $q_e(1\text{ au})$ loss in the PSP dip window ($28\text{–}65\,R_\odot$) to $\lesssim 0.01\%$ (headline $-0.043\%$ at $\kappa_{\rm fold}=2.0$ and $-0.096\%$ at $\kappa_{\rm fold}=3.8$ shrink $O(1/N_r)$ to $-0.020\%$ and $-0.044\%$ at `320×128×16`; Richardson continuum limit $-0.0001\%$).
- **Modest ($<10\%$) core-thermalizing heat-flux drop in nominal solar wind:** With Chandrasekhar Coulomb slowing-down ($T_{\rm loss}=95\text{ eV}$), $q_e(1\text{ au})$ drops by **$-1.12\%$ to $-5.28\%$** from path lengthening alone and **$-1.22\%$ to $-6.83\%$** combined across $\kappa_{\rm fold}\in[1.0, 3.8]$ and $\delta B_w/B_0\in[0.005, 0.10]$:
  - $\kappa_{\rm fold}=1.0$ ($\lambda_{\rm SB}\le 1.083$): $-1.12\%$ path-only, $-1.22\%$ to $-2.44\%$ combined.
  - $\kappa_{\rm fold}=2.0$ (mid-range nominal, $\lambda_{\rm SB}\le 1.181$): $-2.41\%$ path-only, $-2.51\%$ (`0.005`) to $-3.80\%$ (`0.10`) combined (`-3.56%` at `0.03`).
  - $\kappa_{\rm fold}=3.8$ (formal product upper bound, $\lambda_{\rm SB}\le 1.410$): $-5.28\%$ path-only, $-5.39\%$ (`0.005`) to $-6.83\%$ (`0.10`) combined (`-6.56%` at `0.03`).
  - Exact particle-conserving 3D $(s,W,\mu)$ continuous slowing-down ($N_W=96$, global particle balance error $\le 3.5\times 10^{-16}$) confirms these drops to $0.07\text{–}0.40\text{ pp}$ (`-2.53%` path / `-2.68%` to `-3.92%` combined at $\kappa_{\rm fold}=2.0$; `-5.49%` path [continuum `-5.63%`] / `-5.65%` to `-7.01%` [continuum `-7.18%`] combined at $\kappa_{\rm fold}=3.8$). Stacking $\kappa_{\rm fold}=3.8$ simultaneously with radial $\omega_{pe}/\Omega_{ce}(r)$ scaling and trapped-inclusive `dmu_rms_all^2` still yields only `-7.49%` ($<10\%$).
- **Path lengthening vs. dip scattering:** Dips alone reduce $q_e(1\text{ au})$ by only $-0.09\%$ (`0.005`), $-0.38\%$ (`0.01`), $-1.04\%$ (`0.03`), and $-1.25\%$ (`0.10`). Path lengthening therefore dominates at mean-to-moderate wave amplitudes (dips add only $0.10\text{–}0.42\text{ pp}$ incremental at $\kappa_{\rm fold}=2.0$), under intermittent intense-packet duty cycles ($p_{\rm int}\le 20\%$, dips alone $\le 0.43\%$, incremental $\le 0.48\text{ pp}$), and at the upper folding bound $\kappa_{\rm fold}=3.8$; dip scattering contributes comparably only if intense-packet amplitudes ($0.03\text{–}0.10$) occur at essentially every whistler encounter alongside moderate folding ($\kappa_{\rm fold}\approx 1\text{–}2$).
- **Thresholds for a $10\%$ drop:** Under nominal wind density, reaching a $10\%$ drag drop requires an unconstrained constant $\lambda_{\rm SB}\ge 1.330$ path-only ($1.291$ with `0.03` dips; $1.346/1.300$ continuous slowing-down), or extending counter-streaming dip whistlers to $1\text{ au}$ at $>23\times$ the nominal occurrence factor ($f_{\rm eff}=1.79\text{–}3.80$ vs. nominal $0.075$).

## Files

- `solution.md` — Full quantitative write-up, equations, benchmarks, tables, convergence, and open questions.
- `result.json` — Structured claim, verification metrics, and open questions.
- `boris_dip_scattering.py` — Stage-1 relativistic Boris test-particle solver (`data/boris_dip_results.json`).
- `strahl_fp_transport.py` — Stage-2 focused-transport FP & 3D continuous slowing-down solver (`data/fp_transport_results.json`).
- `make_figures.py` — Generates `fig1`–`fig4` from `data/*.json`.
- `fig1_boris_validation_and_eta.png`, `fig2_radial_heatflux_and_ablations.png`, `fig3_critical_threshold_contours.png`, `fig4_convergence_and_sensitivity.png` — Figures referenced in `solution.md`.

## Reproduction

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 -u boris_dip_scattering.py && \
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
  python3 -u strahl_fp_transport.py && \
python3 make_figures.py
```

Total runtime: ~18.9 min on 2 CPU cores (`boris_dip_scattering.py`: ~483 s; `strahl_fp_transport.py`: ~647 s; `make_figures.py`: ~2 s).
