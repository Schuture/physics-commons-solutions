# PC-009009: Redshift-Dependent Merger Rate $R(z)$ of Clustered Primordial Black Holes

**Status / Claim:** Partial result (`verdict: "partial"` in `result.json`).  
See [`solution.md`](solution.md) for the complete derivation, verification tables, literature audits, and caveats.

## Quick Reproduction

Fully self-contained on $\le 2$ CPU cores with zero external data dependencies (requires `g++` with C++17 and Python 3 with `numpy`, `scipy`, `mpmath`, `matplotlib`):

```bash
bash run_all.sh
```

This builds and runs the local Newtonian three-body integrator (`src/threebody_kernels.cpp`), compiles and self-tests the continuous-time cluster/halo Monte Carlo (`src/halo_mc.cpp`), computes all early two-body, early three-body, late-capture, and halo-processing grids, performs the fine-grid GWTC-3 and SGWB analysis, and writes all CSV/JSON tables in `data/` and all 9 figures in `figures/`.

## Scope & Domain of Validity

- **Controlled unified regime (`e3_controlled = 1`, where $f_{\rm crowd} = 0$ and $\xi(y_{\rm dec}) \le 1$):** Unclustered Poisson PBHs ($\xi_c = 0$) and weak power-law clustering ($\xi_c = 10^{-6}, 10^{-5}$, $\alpha = 1.5$, $\xi(y_{\rm dec}) = 0.025\text{--}0.27$) for $f_{\rm PBH} \le 0.1$ (up to $\Gamma(y_{\rm dec}) = 1$ at $f_{\rm PBH} = 0.1765, 0.1641, 0.1027$ respectively). Unified total rates $R_{\rm total}(z) = R_{\rm E2} + R_{\rm E3} + R_{\rm L2} + R_{\rm L3}$, GWTC-3 crossings, and SGWB comparisons are reported strictly inside this regime (including the Kirkwood three-point upper envelope at $\xi_c = 10^{-6}, 10^{-5}$).
- **Crowded / strongly clustered regime (`e3_controlled = 0`, where $\Gamma(y_{\rm dec}) > 1$ or $\xi(y_{\rm dec}) \gg 1$):** Includes $\xi_c = 0, 10^{-6}, 10^{-5}$ at $f_{\rm PBH} = 1$ and all $\xi_c \ge 0.01$ at $f_{\rm PBH} \ge 10^{-3}$ (where Kirkwood/factorized three-point sensitivity spans $3.1\times 10^3\text{--}1.2\times 10^8\times$). Total rates and LVK comparisons are **not** claimed here (`R_total_* = NaN` in `data/unified_merger_rates.csv`); only $R_{\rm E2}(z)$ and $R_{\rm L2}(z) + R_{\rm L3}(z)$ are reported alongside breakdown diagnostics.

## Summary of Verified Results

### 1. Controlled Unified $R(z)$ ($m = 30\,M_\odot, \sigma = 0, \alpha = 1.5$; `data/unified_merger_rates.csv`)

| $\xi_c$ | $f_{\rm PBH}$ | $R_{\rm total,unif}(z=0)$ [$\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$] | $R_{\rm total,unif}(z=2)$ | $R_{\rm total,unif}(z=10)$ | Static-$S_L$ $R_{\rm tot}(0)$ | $R_{\rm E3}(0)$ (`Kirkwood`) | Dominant |
|---:|---:|---:|---:|---:|---:|---:|---|
| `0` | `1e-3` | `3.88` | `21.9` | `80.4` | `3.41` | `2.84e-4` | E2 |
| `0` | `1e-2` | `23.6` | `1.14e3` | `4.50e3` | `14.5` | `0.272` | E2 |
| `0` | `0.1` | `196` | `667` | `4.38e3` | `187` | `179` | E3 |
| `1e-6` | `1e-3` | `4.13` | `23.3` | `86.1` | `3.63` | `3.41e-4` (`3.64e-4`) | E2 |
| `1e-6` | `1e-2` | `25.8` | `1.23e3` | `4.88e3` | `15.9` | `0.326` (`0.349`) | E2 |
| `1e-6` | `0.1` | `243` (`260` Kw) | `830` (`886` Kw) | `5.50e3` (`5.78e3` Kw) | `228` (`246` Kw) | `216` (`233`) | E3 |
| `1e-5` | `1e-3` | `6.32` | `36.3` | `137` | `5.55` | `1.10e-3` (`2.35e-3`) | E2 |
| `1e-5` | `1e-2` | `44.7` (`46.0` Kw) | `2.01e3` | `8.18e3` | `27.6` (`28.9` Kw) | `1.05` (`2.27`) | E2 |
| `1e-5` | `0.1` | `785` (`1.78e3` Kw) | `2.70e3` (`6.14e3` Kw) | `1.71e4` (`3.55e4` Kw) | `732` (`1.72e3` Kw) | `686` (`1.68e3`) | E3 |

At $\xi_c = 0.01, f_{\rm PBH} = 10^{-3}$ (crowded: $\Gamma(y_{\rm dec}) = 3.70$, $\xi(y_{\rm dec}) = 252$, Kirkwood/factorized `3,144×`), only the early two-body rate $R_{\rm E2}(z=0, 2, 10) = 46.0, 183, 1.18\times 10^3\,\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$ and late captures $R_{\rm L2}+R_{\rm L3}(0) = 1.85\times 10^{-7}$ are reported; total rates are not claimed.

### 2. Fine-Grid GWTC-3 Band Crossings (`17.9–44 Gpc^-3 yr^-1`; `data/lvk_z0_fine_grid.csv`, `data/sgwb_and_lvk_summary.json`)

- **Unclustered ($\xi_c = 0$), static $S_{L,2604}$:** Crosses `17.9` at $f_{\rm PBH} = 2.43\times 10^{-3}$ (up), $9.52\times 10^{-3}$ (down), and $3.94\times 10^{-2}$ (up), and crosses `44.0` at $4.02\times 10^{-3}$ (up), $8.11\times 10^{-3}$ (down), and $5.67\times 10^{-2}$ (up), yielding three disjoint in-band intervals: $[2.43\times 10^{-3}, 4.02\times 10^{-3}]$, $[8.11\times 10^{-3}, 9.52\times 10^{-3}]$, and $[3.94\times 10^{-2}, 5.67\times 10^{-2}]$ (peaking at `120.1` near $f = 7.31\times 10^{-3}$ and dipping to a trough minimum of `5.23` at $f = 1.75\times 10^{-2}$).
- **Unclustered ($\xi_c = 0$), Hütsi+21 $S_L$:** Monotonic single crossing $[2.43\times 10^{-3}, 4.64\times 10^{-3}]$.
- **Weak clustering ($\xi_c = 10^{-6}$), static $S_{L,2604}$:** $[2.34\times 10^{-3}, 3.87\times 10^{-3}]$, $[8.17\times 10^{-3}, 9.70\times 10^{-3}]$, $[3.61\times 10^{-2}, 5.24\times 10^{-2}]$ (trough minimum `6.19` at $f = 1.71\times 10^{-2}$).
- **Weak clustering ($\xi_c = 10^{-5}$), static $S_{L,2604}$:** Three disjoint intervals $[1.85\times 10^{-3}, 3.03\times 10^{-3}]$, $[8.76\times 10^{-3}, 1.24\times 10^{-2}]$, and $[1.90\times 10^{-2}, 3.20\times 10^{-2}]$ for factorized $R_{\rm E3}$ (trough minimum `16.0` at $f = 1.52\times 10^{-2}$), merging to $[1.85\times 10^{-3}, 3.02\times 10^{-3}]$ and $[8.80\times 10^{-3}, 2.48\times 10^{-2}]$ under Kirkwood $R_{\rm E3}$ (trough minimum `19.6`).

### 3. Converged Cluster Monte Carlo & Mixed PBH+CDM Halo Processing (`data/stasenko_summary.json`, `data/convergence_halo_mc.csv`, `data/cosmo_halo_summary.json`)

- **Top-hat cluster benchmark ($m = 10\,M_\odot, \delta_{\rm PBH} = 1, \sigma = 10\,\mathrm{km\,s}^{-1}, f_{\rm PBH} = 0.01$, $N = 800{,}000$ binaries):** Replacing Stasenko's sharp $j_{\rm cut} = 0.5$ with the time-step-converged continuous-time adaptive MC (Suite-2 LogH+BS kernels: $\gamma_{\rm close} = 1.634$, $\overline{\Delta E/E} = 0.458$, $C_{\rm tide} = 3.005$) raises $R(t_0)$ from `4.71e-3` to **`46.8 ± 5.5 Gpc^-3 yr^-1`** (`44.6 ± 4.5` at $\epsilon_j = 0.075$), flattens the 5–200 Myr slope from `-3.02` to **`-0.89`** (`-0.87` refined), yields post-ejection merger fraction **`0.0096`** (`0.0094` refined), lifts $\Omega_{\rm gw}(25\,\mathrm{Hz})$ from `2.74e-12` to **`2.77e-9`**, and flips the 5–50 Hz SGWB slope from `-2.22` to **`+0.46`**.
- **Mixed PBH+CDM halos ($m = 30\,M_\odot$):** $\langle R_{\rm proc}/R_{\rm iso}\rangle_{z\le 2}$ drops from `1.331` ($f=1$) to `1.049` ($f=10^{-3}$) in the mixed ODE, and ranges from `1.176` (`1.170` refined, `0.46%` convergence) at $f=1$ to `1.393` at $f=10^{-3}$ in continuous-time MC (`1.319–1.392` with $\xi_c = 10^{-5}$ isocurvature minihalos).

## Repository Layout

- `run_all.sh` — End-to-end reproduction script.
- `solution.md` — Full technical report, tables, verification checks, and caveats.
- `result.json` — Structured claim, verification summary, and open gaps.
- `src/` — Self-contained C++17 (`threebody_kernels.cpp`, `halo_mc.cpp`) and Python modules (`cosmology_hmf.py`, `e2_clustered.py`, `e3_clustered.py`, `late_captures.py`, `build_halo_grid.py`, `run_halo_experiments.py`, `sgwb_and_unify.py`, `make_plots.py`).
- `data/` — All regenerated CSV and JSON tables, including `unified_merger_rates.csv`, `lvk_z0_fine_grid.csv`, `sgwb_and_lvk_summary.json`, `kernels_suite{1,2}.json`, `convergence_halo_mc.csv`, and `e3_kirkwood_check.csv`.
- `figures/` — All 9 publication figures (`fig1_e2_benchmark_fig5.png` through `fig9_lvk_fine_crossings.png`).
