# PC-002798: Breaking Nonlinear Gravitational Degeneracies in 3D Large-Scale Structure Searches for Equilateral Non-Gaussianity

Self-contained redshift-space EFTofLSS Fisher forecasting, multi-tracer $P+B$, modelling-bias validation, and 3D 2LPT mock pipeline for equilateral primordial non-Gaussianity ($f_{\rm NL}^{\rm eq}$).

## Summary of Main Results (Converged Binning $\Delta k_B = 0.005\,h\,\mathrm{Mpc}^{-1}$)

All MegaMapper specifications are interpolated directly from published tables over $2 < z < 5$ ($f_{\rm sky} = 0.34$, $V = 154.06\,h^{-3}\mathrm{Gpc}^3$, $\sigma_v = 100\,\mathrm{km\,s}^{-1}$), with **Ferraro et al. (`arXiv:1903.09208`) Table 2 ("fiducial", $\sim 29.0\mathrm{M}$ galaxies)** as the primary baseline alongside **Sailer et al. (`arXiv:2106.09713` Sec. 2.2: Table 2 $\bar n$ + Eq. 3 $b_1$, $\sim 29.0\mathrm{M}$)** and **Ferraro et al. (`arXiv:1903.09208`) Table 1 ("idealised", $\sim 88.3\mathrm{M}$ at bin centers / $93.6\mathrm{M}$ continuous)**.

| Survey (1-loop $P_{0,2,4}$ + tree $B$, 18 nuisance params/bin) | $k_{\max}^B\,[h\,\mathrm{Mpc}^{-1}]$ | $\sigma(f_{\rm NL}^{\rm eq})$ ($P+B_0$, cons.) | $\sigma(f_{\rm NL}^{\rm eq})$ ($P+B_{0,2}$, cons.) | $P+B_{0,2}$ SBP / tight quad / tight all | 2-loop bias ($P+B_0$, `disp`) & theory-error floor |
|---|---:|---:|---:|---|---|
| **DESI-Y5-like** ($71.0\,h^{-3}\mathrm{Gpc}^3$) | 0.15 | 105.1 | 97.6 | 87.9 / 80.5 / 64.8 | $+0.66\sigma$ (`120.6 / 106.2`) |
| **Euclid-like** ($43.6\,h^{-3}\mathrm{Gpc}^3$) | 0.15 / 0.40 | 144.2 / 63.8 | 132.4 / 53.8 | 117.5 / 100.5 / 81.1 (`0.15`); 53.2 / 51.0 / 46.7 (`0.40`) | — |
| **MegaMapper-Fiducial** (`1903.09208` Tab. 2, 29.0M) | 0.20 | **58.5** | **54.6** | 50.2 / 47.9 / 41.7 | $+0.87\sigma$ (`67.0 / 61.5`) |
| **MegaMapper-Sailer+21** (`2106.09713`, 29.0M) | 0.20 | **47.2** | **44.2** | 40.7 / 40.3 / 35.4 | $+0.96\sigma$ (`53.6 / 49.5`) |
| **MegaMapper-Idealised** (`1903.09208` Tab. 1, 88.3M) | 0.20 | **36.7** | **34.2** | 31.5 / 31.6 / 26.9 | $+0.56\sigma$ (`42.0 / 37.3`) |

Key takeaways (see `solution.md` for full tables, literature comparisons against `arXiv:2307.04992` and `arXiv:2211.14899`, IR-resummation / bulk-flow separation, non-zero-$f_{\rm NL}$ $b_\psi$ prior analysis, multi-tracer $P+B$, greedy degeneracy ranking, and $\mathcal{O}(1)$ roadmap):

- **Planck 2018 benchmark ($\sigma \approx 46$):** Neither DESI-Y5 (`97.6` at $0.15$) nor Euclid (`53.8` at $0.40$) beats $46$ under controlled modelling bias. For MegaMapper at $k_{\max}^B=0.20$ under conservative priors and $k_{\rm NL}(z)\propto D^{-1}$, the published fiducial Ferraro+19 Table 2 sample does **not** beat $46$ (`58.5` $B_0$, `54.6` $B_{0,2}$; robust to bin-averaged $\bar n$ [`57.2`/`53.3`], equal-$\Delta z$ bins [`58.3`/`54.5`], and zero-interpolation verbatim Table 2 rows [`57.8`/`53.3`]; beating $46$ requires tight all-bias priors `41.7`, two-tracer splitting reaching `30.3` on `MM_z2.4`, or optimistic $\Delta_{\rm lin}^2=1$ scaling reaching `26.2` at $0.40$); Sailer+21 sits on the threshold (`47.2` $B_0$, `44.2` $B_{0,2}$); and Ferraro+19 Table 1 idealised (`88.3M`) clearly beats $46$ (`36.7` $B_0$, `34.2` $B_{0,2}$).
- **Literature comparisons (`arXiv:2307.04992` & `arXiv:2211.14899`):** Stepping our code to `2307.04992`'s 2-bin `MMo` setup gives `26.2` (within $12\%$ of `23.4` tree-$B$). For `2211.14899` (`23` A / `22` B / `17` C), its text states $\approx 40\mathrm{M}$ galaxies over $2<z<5$ while citing Ferraro+19 Table 1 ($88.3\mathrm{M}$ at bin centers / $93.6\mathrm{M}$ continuous) and placing its `22` star on the $N_g=10^8$ curve in Fig. 4; decomposing the gap under both interpretations gives `26.3` single / `32.7` joint on Table 1 (`88.3M`) vs. `34.4` single / `42.6` joint on rescaled `40M` (and `22.1`/`26.9` vs. `28.2`/`34.0` at uniform `0.50/0.25` with tighter `2201.07238`-like priors).
- **Degeneracies & $\mathcal{O}(1)$ prospects:** $b_{\mathcal{G}_2}$ is the leading degeneracy ($2.73\times$ in `DESI_LRG2`, $3.73\times$ in Table 2 `MM_z2.4`). Reaching $\sigma(f_{\rm NL}^{\rm eq}) \sim \mathcal{O}(1)$ requires $V \sim 1000\,h^{-3}\mathrm{Gpc}^3$ at $z \approx 4$, $\bar n \gtrsim 2\times 10^{-3}\,h^3\mathrm{Mpc}^{-3}$, $k_{\max}^B \gtrsim 0.45\text{–}0.60\,h\,\mathrm{Mpc}^{-1}$ (single-tracer $P+B_{0,2} = 2.19\text{--}2.35$ vs. $0.43$ fixed-bias CV), plus multi-tracer, shared $z$-evolution, or tight simulation-based/field-level/trispectrum priors.

## Reproduction

Install dependencies from `requirements.txt` (`numpy>=1.24`, `scipy>=1.10`, `numba>=0.57`, `matplotlib>=3.7`) and run:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u run_all.py
python3 make_plots.py
```

Sections can also be split across two single-threaded processes (`python3 -u run_all.py A,CD,F` and `python3 -u run_all.py E,B`, ~36 min wall time).

## Contents

- `solution.md` — full technical report, derivations, convergence tables, literature ablations, and modelling-bias budget
- `result.json` — structured claim, verification summary, caveats, and open problems
- `cosmo.py`, `eft_models.py`, `fisher.py`, `mock_2lpt.py`, `run_all.py`, `make_plots.py`, `requirements.txt` — complete self-contained codebase
- `data/*.json` — all reproducible numerical outputs (`verification_summary.json`, `convergence_tables.json`, `forecasts_summary.json`, `multitracer_matched.json`, `modelling_bias.json`, `roadmap_O1.json`)
- `figs/*.png` — all five summary figures (`fig1`–`fig5`)
