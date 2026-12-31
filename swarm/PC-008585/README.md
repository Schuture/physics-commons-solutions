# PC-008585: Unified Pre-Threshold Intrinsic EMRI Formation Rates by Channel, Black-Hole Mass, and Redshift

Semi-analytic and Monte Carlo estimates of pre-threshold intrinsic extreme mass-ratio inspiral (EMRI) formation rates $\mathcal{R}_c(M_\bullet, z)$ across $M_\bullet \in [10^4, 10^7]\,M_\odot$ and $z \in [0, 4]$ for classical two-body relaxation, Hills binary tidal separation, and recoil-regulated AGN-disk migration.

See [`solution.md`](solution.md) for full derivations, tables, verification checks, and caveats, and [`result.json`](result.json) for the structured summary.

## Reproduce

```bash
bash run_all.sh
```

Runs end-to-end on 2 CPU cores (`OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2`) in ~16 minutes total (Stage 1 ~6.3 min, Stage 2 ~2.6 min, Stage 3 ~30 s, supplementary checks ~4.9 min, figures ~2 s), writing all numeric outputs to `data/` and figures to `figs/`.

## Revised Primary Results ($M_\bullet \in [10^4, 10^7]\,M_\odot$, $z \le 4$, no detector threshold)

Primary model choices: published Alush, Stone & Hughes (2026) / Gair & Glampedakis (2006) geodesic GW fluxes (2D Schwarzschild geodesic $(p, e)$ + Peters 1964; 3D Kerr geodesic $(p, e, \iota)$ + GG06 Eqs. 20, 59, 60; Alush+26 Eq. 28 $M_\star(<r_{\rm inf}) = 2 M_\bullet$, Eq. 11 $\ln\Lambda(m_{\rm CO})$, Eq. 31 flux, Sec. IV diffusive boundaries — zero tuned flux parameters, independently matching all 8 benchmarks of Alush+26 Table 1 within `0.87–1.07×`), linear-in-rate interpolation of Xue et al. (2026) Table 2, Stage 1 $\gamma=1.5$ MC scaling for Hills anchored to Sersante et al. (2026)'s `0.116` at $4\times 10^6\,M_\odot$ (empirical rescaling factor **`0.0057`**; `0.0109` for Dehnen MC $\le 4r_{\rm inf}$; `0.0806` for the biased analytic Dehnen denominator), strict host conservation ($f_{\rm AGN} + f_{\rm quies} = 1$), and CO-mass conservation ($(1 - \mu_b)$ on classical rates).

| Scenario | $z=0$ total [$\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$] (cls / Hil / wet) | $z \le 4$ total [$\mathrm{yr}^{-1}$] (cls / Hil / wet) | Wet $< 10^5\,M_\odot$ extrap. share |
|---|---|---|---:|
| **Fiducial** (`Barausse12`, Kerr $\chi=0.9$, $\eta_\bullet=0.01$, $\mu_b=0.2$, $\Phi_2/\xi_1$, recoil ON, `100 Myr`) | **`0.442`** (`0.411` / `0.007` / `0.024`) | **`241.4`** (`224.9` / `4.0` / `12.5`) | `4.2%` |
| **Conservative** (`Gair10`, $f_{\rm NSC,low}$, Schw., $\mu_b=0.05$, $\Phi_1/\xi_1$, recoil ON, `100 Myr`) | **`0.030`** (`0.023` / `0.0002` / `0.0070`) | **`16.7`** (`12.5` / `0.10` / `4.1`) | `0.1%` |
| **Optimistic, `100 Myr` baseline** (`Barausse12`, $f_{\rm NSC}=1$, segreg., log-flat $\mu_b=0.5$, $\Phi_3/\xi_2$, recoil ON) | **`1.102`** (`0.647` / `0.048` / `0.408`) | **`677.6`** (`351.1` / `26.0` / `300.4`) | `33.9%` |
| **Optimistic, `20 Myr` (added `5×` burst factor)** | **`2.732`** (`0.647` / `0.048` / `2.037`) | **`1879.3`** (`351.1` / `26.0` / `1502.2`) | `33.9%` |
| **Wet no-interaction reference** (fiducial dry + $\Phi_2/\xi_2$, no recoil, `100 Myr`) | **`1.387`** (`0.411` / `0.007` / `0.969`) | **`2016.2`** (`222.7` / `4.0` / `1789.6`) | `0.4%` |

## Key Sensitivities & Caveats

- **Relaxation GW flux prescription (fiducial $z \le 4$):** Primary published 3D Kerr $\chi=0.9$ GG06 gives `224.9` relaxation / `241.4 yr^-1` total; applying Alush+26 Eqs. (22)–(25) $F_{E,L_z,Q}$ raises this to `249.8` / `266.3 yr^-1`; published 2D Schwarzschild geodesic Peters gives `186.8` / `203.3`; Kerr IBSO + Keplerian Peters (ablation) gives `142.2` / `158.7`; 2D Keplerian Peters gives `114.5` / `131.0`.
- **Hills extrapolation away from $4\times 10^6\,M_\odot$:** Unvalidated static-profile extrapolation. Anchored to `0.116` at $4\times 10^6\,M_\odot$ (rescaling factor `0.0057` for Stage 1 $\gamma=1.5$ MC, `0.0806` analytic), fiducial cosmic Hills spans `1.53–10.85 yr^-1` across MC-based models (`1.53–1.64` with closed-cluster 10 Gyr BBH depletion cap, `4.00` primary Stage 1 MC15, `4.16–5.29` Dehnen MC, `5.42` constant `0.116`, `4.22–10.85` mass-segregated $\gamma_{\rm BH}=2.0 + t_{\rm comb}=100\,\mathrm{Myr}$), and reaches `28.35 yr^-1` under the biased analytic denominator.
- **Wet AGN Table 2 interpolation & low-mass extrapolation:** Log-rate rather than linear-in-rate interpolation roughly halves disk totals (`12.5 -> 6.3` fiducial, `4.1 -> 1.75` conservative, `300.4 -> 150.8` optimistic `100 Myr`, `1502.2 -> 754.0` optimistic `20 Myr`). Direct integration of Table 2 for $\xi_2$ gives `0.0147–0.1980 Gpc^-3 yr^-1` linear (`0.0090–0.0931` log-rate), below Xue+26's stated `0.025–0.39` (`93–94%` of Table 2's strict cell-maximum ceiling `0.0268–0.4166`). Low-mass ($M_\bullet < 10^5\,M_\odot$) extrapolated wet shares range from `0.1%` (conservative) and `4.2%` (fiducial) to `33.9%` (optimistic).

## Files

- `src/constants.py`: CGS constants, $\Lambda$CDM cosmology, Gültekin+09 $M$–$\sigma$, exact Kerr IBSO.
- `src/stage1_rel_losscone.py`: Feng & Tang Table 1 ablation, Schwarzschild quadrupole zoom-whirl check, exact Kerr turning points + Gair & Glampedakis (2006) Table I unit test, Alush+26 Table 1 benchmark, flux ablations, and classical mass grid.
- `src/stage2_hills_scaling.py`: Restricted 3-body Hill RK4 integration, Sersante+26 anchor decomposition and $t_{\rm comb}=100\,\mathrm{Myr}$ cutoff check, published-flux captured-BH MC, and Dehnen MC comparisons.
- `src/stage3_intrinsic_rates.py`: Xue+26 Table 2 local-rate audit, unified pre-threshold $\mathcal{R}_c(M_\bullet, z)$, flux/Hills/wet sensitivity sweeps, and Saltelli Sobol variance decomposition.
- `src/extra_checks.py`: Cosmology/ERDF/quadrature checks, mass-segregated Dehnen reconciliation, Robson+19 LISA SNR sensitivity, 10-factor Sobol, legacy flux-exponent cosmic ablation, and out-of-sample Alush+26 Table 1 ($1.4/50\,M_\odot$) / 5-seed MC uncertainty checks.
- `src/make_figures.py`: Generates `figs/fig1_gr_ablation.png` through `figs/fig4_variance_budget.png`.
- `data/`: Reproducible JSON, CSV (`intrinsic_rates_grid.csv`), and NPZ (`stage3_grids.npz`) outputs.
