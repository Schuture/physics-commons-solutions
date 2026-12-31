# PC-006737: Linking Eulerian Intermittency to Tracer Acceleration Across Scales

**Verdict:** `partial` (moment-level Eulerian-only bivariate multifractal bridge combining Buaria 2026, `arXiv:2601.12528`, with the transverse Lagrangian relation Eq. (4) of Buaria & Sreenivasan 2023, `arXiv:2307.04846`, and adding a bivariate extension to higher-order acceleration moments and local–convective cancellation plus exact nonparametric Afriat-theorem LP bounds from unmodified published Eulerian inputs).

## Summary of Main Results (Unmodified Published `arXiv:2601.12528` Inputs)

- **Concavity feasibility audit:** On the unmodified published `arXiv:2601.12528` Figs. 2–3 Eulerian exponents (retaining an explicit $\pm 0.005$ slack at the exact signed $4/5$ and $4/3$ laws $(3,0)=1$ and $(1,2)=1$), global concavity has an empty feasible set at error factor $2.0$ and exact minimum feasible error multiplier `err_mult = 3.000` (because $\zeta_{3,0}-\zeta_{2,0}=0.270 < \zeta_{4,0}-\zeta_{3,0}=0.330$; exact $e=0$ gives `6.000`, while dropping $(3,0)$ gives `2.074` for `SF+grad` and `1.833` for `SF-only`). Primary nonparametric bounds are therefore computed at `err_mult = 3.05` (with robustness checked at `3.50`, `4.00`, `SF-only`, $D$ free / $h_{\max}=2$, $\xi_{0,8}=2.85$, Fig. 1 legend gradient slopes, dropping $(3,0)$ at `2.50`, exact $4/5$ & $4/3$ at `6.05`, and the earlier adjusted/widened sensitivity input set at `2.0`).
- **Acceleration moments (`Candidate A`, $\eta/L\sim Re^{-1/(1+h_1)}$, $a\sim(\delta v_\eta)^2/\eta$):** At `pub em=3.05`, exact Afriat LP bounds give $\zeta_2^{a,(A)}\in[0.050, 0.162]$ (strictly below DNS $0.25$, remaining infeasible for all `err_mult < 8.500`), $\zeta_4^{a,(A)}\in[1.190, 1.696]$ (DNS $1.60$), $\zeta_6^{a,(A)}\in[2.958, 4.290]$ (DNS $3.95$), and $\zeta_8^{a,(A)}\in[4.626, 6.902]$ (out-of-sample prediction), with single-spectrum joint flatness $F_4^a\in[0.866,1.597]$ (DNS $1.10$; strictly above univariate models $\le 0.850$) and hyperflatness $F_6^a\in[2.471,4.141]$ (DNS $3.20$). On `SF+grad` (OLS $R_\lambda\ge 240$), both bivariate dissipation ($\zeta_4^\epsilon\in[1.113,1.327]$, $\zeta_6^\epsilon\in[2.690,3.690]$) and enstrophy ($\zeta_4^\Omega\in[1.225,1.408]$, $\zeta_6^\Omega\in[2.942,3.876]$) proxies fall strictly below DNS at $p=4, 6$ (with noted $p=6$ exceptions under `SF-only`, Fig. 1 legend slopes, and $\xi_{0,8}=2.85$; $p=4$ stays below $1.60$ in all scenarios). Enforcing exact isotropic incompressibility $\zeta_{0,2}=\zeta_{2,0}$ keeps `min_err_mult = 3.000` and tightens $\zeta_2^{L,(vv)}$ to $[0.998,1.022]$ and the joint `lag_vv_ratio` upper limits to $[1.498,1.733]$, $[1.777,2.157]$, $[1.833,2.449]$, and $[1.836,2.574]$ at $p=4,6,8,10$.
- **Like-for-like Lagrangian ESS ratios $\zeta_p^L/\zeta_2^L$ (jointly bounded over a single feasible spectrum):**
  - Adopted transverse relation Eq. (4) of `arXiv:2307.04846` (`lag_vv_ratio`, with absolute $\zeta_2^{L,(vv)}\in[0.990, 1.022]$) at `pub em=3.05`:
    - $p=4$: $[1.498, 1.747]$ — contains Buaria & Sreenivasan 2023 ($1.530\pm0.002$), Sawford & Yeung 2015 ($1.60\pm0.02$), Mordant et al. 2004 ($1.56\pm0.03$), and overlaps Xu et al. 2006 ($1.43\pm0.15$).
    - $p=6$: $[1.777, 2.175]$ — marginally above Buaria & Sreenivasan 2023 ($1.74\pm0.02$, $+0.017$ above upper $+1\sigma$ edge; contained by `em=3.24` / `3.46`, and $[1.736, 2.196]$ at `em=3.50`), contains Sawford & Yeung 2015 ($1.88\pm0.05$) and Mordant et al. 2004 ($1.82\pm0.08$), overlaps Xu et al. 2006 ($1.60\pm0.34$).
    - $p=8$: $[1.833, 2.470]$ — overlaps Buaria & Sreenivasan 2023 ($1.83\pm0.03$), contains Sawford & Yeung 2015 ($2.00\pm0.08$) and Mordant et al. 2004 ($1.92\pm0.14$), overlaps Xu et al. 2006 ($1.66\pm0.43$).
    - $p=10$: $[1.836, 2.596]$ — overlaps Buaria & Sreenivasan 2023 ($1.83\pm0.10$), contains Sawford & Yeung 2015 ($2.00\pm0.16$) and Mordant et al. 2004 ($1.93\pm0.30$), overlaps Xu et al. 2006 ($1.67\pm0.52$).
  - Alternative longitudinal-sweeping time $\tau\sim r/\delta u_r$ (`lag_vu_ratio`) at `pub em=3.05`: lower limits $1.647, 2.035, 2.152, 2.152$ at $p=4, 6, 8, 10$ — strictly above the $+1\sigma$ upper edges of all four benchmarks at $p=4, 6, 8$, while at $p=10$ overlapping the $+1\sigma$ upper edges of Sawford & Yeung 2015 ($2.16$), Xu et al. 2006 ($2.19$), and Mordant et al. 2004 ($2.23$) (remaining above BS23 $1.93$ and all four central values).
- **Parametric fits, local–convective cancellation, and Hill variance audit:** Eight Eulerian-only models (`M0`–`M5`) reproduce higher-order acceleration exponents (`M0`: $1.60, 4.20, 6.80$; `M1`: $1.443, 4.077, 6.911$; `M4`: $1.567, 4.250, 6.981$ at $p=4,6,8$), predict sweeping-cancellation breakdown ($\Delta_p^{\mathrm{cancel}}\to 0$) for $p\ge 6\text{–}8$, and trace the remaining $p=2$ gap to the unexplained $C_4(R_\lambda)$ drift in Hill's exact integral.

## Repository Contents

- `solution.md` — full technical writeup, derivations, tables, and caveats.
- `result.json` — structured claim, verification summary, and open problems.
- `data/dns_benchmarks.json` — published Eulerian calibration data (`arXiv:2601.12528` Figs. 1–3) and out-of-sample Lagrangian (`arXiv:2307.04846` Fig. 5), acceleration (`arXiv:2202.09682`), and local–convective (`arXiv:2210.15877`) benchmarks.
- `symbolic_checks.py` — 37/37 SymPy analytical identities and exact rational Farkas concavity/monotonicity certificates.
- `fit_and_predict.py` — 8 Eulerian-only parametric bivariate multifractal models, $B=200$ bootstrap CIs, grid convergence, ablations, finite-$R_\lambda$ integrals, local–convective analysis, and 3D Gaussian FFT Hill–Wilczak check.
- `afriat_bounds.py` — exact Afriat-theorem LP bounds, certified 1D branch-and-bound joint Lagrangian ratio intervals, feasibility audits, and independently verified witness spectra.
- `make_figures.py` — generates `outputs/fig1_oos_predictions.png` and `outputs/fig2_spectrum_and_cancellation.png`.
- `outputs/` — reproducible JSON, CSV, and PNG artifacts produced by the scripts above.

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 symbolic_checks.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 fit_and_predict.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 afriat_bounds.py && \
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 make_figures.py
```
