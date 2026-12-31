# PC-008604: Neutrino and Escaping Cosmic-Ray Output of Blazar Jets and Its Relation to Gamma Rays

**Status:** Partial solution (`result.json`: `"verdict": "partial"`), scoped to steady-state homogeneous one-zone lepto-hadronic blazar jets ($\alpha_p = 1.0$, $\gamma_p^{\min} = 100$, $t'_{\rm esc} = R'/c$) in the sub-runaway regime. Multi-zone and time-dependent jets, supercritical compact cores ($\ell_\gamma \ge 1$), self-consistent kinetic $\mu^\pm/\pi^\pm$ synchrotron cooling, and source-by-source population fits remain open.

Full analysis and derivations are in [`solution.md`](solution.md); machine-readable summary is in [`result.json`](result.json).

---

## Summary of Revised Results

Holding the observed 0.1–100 GeV gamma-ray flux fixed across 7 archetype blazar states and 3 emission mechanisms (hybrid $p\gamma$+BH, proton-synchrotron at $B = 30\text{--}100\text{ G}$, and $\gamma$-opaque compact cores), all headline comparisons below use **converged** solutions (`tol = 5e-5`) passing a **uniform symmetric two-sided spectral test** (`0.75 <= rat_GeV <= 1.25`, `1/3 <= rat_opt, rat_X <= 3`, `rat_TeV <= 10`):

### 1. Flaring Mkn 421-like State (`HBL_F_Mkn421`, all converged)

- **Hybrid $p\gamma$+BH** ($f_{{\rm had},\gamma} = 0.325$): $L_\nu/L_{\rm GeV} = 0.427$, escaping $L_{\rm CR}/L_{\rm GeV} = 1.35\times 10^4$, $P_{\rm jet}/L_{\rm Edd} = 13.7$ (`rat_opt = 0.82`, `rat_X = 0.85`, `rat_GeV = 1.13`, `rat_TeV = 0.72`).
- **Refitted proton-synchrotron ($B = 30, 50, 100\text{ G}$; $f_{{\rm had},\gamma} > 0.999$)** with field-rescaled primary electrons ($\gamma_e \propto \sqrt{B_0/B}$):
  - *Fixed $\alpha_e = 1.65$, baseline $\gamma_{p,\max} = 1.5\times 10^9\sqrt{50/B}$* (`rat_opt = 2.16–2.17`, `rat_X = 0.46`, `rat_GeV = 1.00–1.02`): **$L_\nu/L_{\rm GeV} = 1.54\times 10^{-2},\ 5.85\times 10^{-3},\ 1.61\times 10^{-3}$** before muon cooling (**$6.39\times 10^{-3},\ 2.50\times 10^{-3},\ 6.51\times 10^{-4}$** after analytic $\mu^\pm$ cooling), $L_{\rm CR}/L_{\rm GeV} = 8.21,\ 4.37,\ 2.03$, and $\mathcal{R}_{{\rm EM}/\nu} = 74.8,\ 193,\ 694$. At baseline $\gamma_{p,\max}$, TeV stays 10–22× below the anchor (`rat_TeV = 0.045–0.100`).
  - *Hardened $\alpha_e = 1.20$, baseline $\gamma_{p,\max}$* (`rat_opt = 1.15–1.19`, `rat_X = 0.81–0.82`): **$L_\nu/L_{\rm GeV} = 7.93\times 10^{-3},\ 3.16\times 10^{-3},\ 9.45\times 10^{-4}$** uncooled ($3.59\times 10^{-3},\ 1.35\times 10^{-3},\ 3.83\times 10^{-4}$ $\mu$-cooled).
  - *TeV-reproducing $\gamma_{p,\max} = (7.5, 6.0, 4.5)\times 10^9$* (`0.19–0.21` of proton synchrotron burnoff; `verify_psyn_refit.csv`): reproduces TeV (`rat_TeV = 0.51–0.90`) alongside optical, X-ray, and GeV, giving **$L_\nu/L_{\rm GeV} = 1.95\times 10^{-2},\ 6.85\times 10^{-3},\ 1.81\times 10^{-3}$** ($\alpha_e = 1.65$) or **$9.03\times 10^{-3},\ 3.47\times 10^{-3},\ 9.51\times 10^{-4}$** ($\alpha_e = 1.20$, all five bands within `0.51–1.19×` anchor) uncooled (`5.61e-3, 1.85e-3, 5.07e-4` / `2.80e-3, 1.02e-3, 2.89e-4` after analytic $\mu^\pm$ and $\pi^\pm$ cooling, $f_{\rm surv,tot} = 0.27\text{--}0.31$) and $L_{\rm CR}/L_{\rm GeV} = 1.09\text{--}4.98$.

### 2. Quiescent 3C 279-like State (`FSRQ_Q_3C279`, like-for-like converged comparison)

All 6/6 hybrid and 3/3 proton-synchrotron rows converge (`tol = 5e-5`):

- **Hybrid $p\gamma$+BH:** Converged two-sided SED-allowed maximum on the sweep grid ($f_{{\rm had},\gamma} = 0.193$) gives **$L_\nu/L_{\rm GeV} = 0.205$**, $L_{\rm CR}/L_{\rm GeV} = 3.82\times 10^3$, $P_{\rm jet}/L_{\rm Edd} = 41.2$ (`rat_opt = 0.87`, `rat_X = 0.73`, `rat_MeV = 0.82`, `rat_GeV = 0.99`, `rat_TeV = 8.97`; rising to **$0.225$** at $f_{{\rm had},\gamma} = 0.213$ where `rat_TeV = 9.68 <= 10`). The pure-hadronic hybrid point ($1.035$) fails the spectral test (`rat_opt = 0.09`, `rat_X = 0.12`, `rat_TeV = 13.7`) and is excluded.
- **Refitted proton-synchrotron ($B = 60, 80, 100\text{ G}$):** At fixed low-$B$ $\alpha_e = 2.75$, no $B = 30\text{--}120\text{ G}$ solution simultaneously satisfies `rat_X >= 1/3` and `rat_TeV <= 10` (`verify_psyn_refit.csv`). Refitting the primary-electron slope to $\alpha_e = 1.5$ ($\gamma_{e,\max}$ scaled by $2\sqrt{B_0/B}$) to restore X-rays under suppressed external Compton gives converged two-sided SED-allowed solutions (`rat_opt = 1.09–1.16`, `rat_X = 0.85–0.95`, `rat_GeV = 1.00–1.02`, `rat_TeV = 4.24–9.55`; `rat_MeV = 0.20–0.24` remains below the leptonic EC anchor) with **$L_\nu/L_{\rm GeV} = 0.154,\ 0.096,\ 0.066$** uncooled (**$0.099,\ 0.059,\ 0.035$** after analytic $\mu^\pm$ cooling), $L_{\rm CR}/L_{\rm GeV} = 109,\ 72.5,\ 52.8$, and $P_{\rm jet}/L_{\rm Edd} = 1.74\text{--}2.10$.
- **Like-for-like contrast:** **`1.3–3.1×` uncooled** (**`2.1–5.8×` muon-cooled**) in $L_\nu/L_{\rm GeV}$ (rather than `10–25×`), while escaping cosmic-ray output still contrasts by **`35–72×`** (`3.82e3` vs `52.8–109`) and jet power by **`20–24×`** (`41.2` vs `1.74–2.10`).

### Headline Comparison Table (Converged, Two-Sided SED-Allowed)

| Archetype State | Regime | $B$ [G] | $f_{{\rm had},\gamma}$ | $L_\nu/L_{\rm GeV}$ (uncooled) | $L_\nu/L_{\rm GeV}$ ($\mu$/$\pi$-cooled est.) | $L_{\rm CR}/L_{\rm GeV}$ | `rat_opt` / `rat_X` / `rat_TeV` |
|---|---|---:|---:|---:|---:|---:|---:|
| `HBL_F_Mkn421` | Hybrid $p\gamma$+BH | `0.13` | `0.325` | `0.427` | `0.427` | `1.35e4` | `0.82 / 0.85 / 0.72` |
| `HBL_F_Mkn421` | $p$-Synch ($\alpha_e=1.65$, base $\gamma_{p,\max}$) | `30 / 50 / 100` | `>0.999` | `1.54e-2 / 5.85e-3 / 1.61e-3` | `6.39e-3 / 2.50e-3 / 6.51e-4` | `8.21 / 4.37 / 2.03` | `2.16–2.17 / 0.46 / 0.045–0.100` |
| `HBL_F_Mkn421` | $p$-Synch ($\alpha_e=1.20$, base $\gamma_{p,\max}$) | `30 / 50 / 100` | `>0.998` | `7.93e-3 / 3.16e-3 / 9.45e-4` | `3.59e-3 / 1.35e-3 / 3.83e-4` | `8.26 / 4.40 / 2.04` | `1.15–1.19 / 0.81–0.82 / 0.045–0.099` |
| `HBL_F_Mkn421` | $p$-Synch ($\alpha_e=1.65$, TeV-match) | `30 / 50 / 100` | `>0.999` | `1.95e-2 / 6.85e-3 / 1.81e-3` | `5.61e-3 / 1.85e-3 / 5.07e-4` | `4.93 / 2.50 / 1.09` | `1.96–2.05 / 0.46–0.48 / 0.51–0.90` |
| `HBL_F_Mkn421` | $p$-Synch ($\alpha_e=1.20$, TeV-match) | `30 / 50 / 100` | `>0.998` | `9.03e-3 / 3.47e-3 / 9.51e-4` | `2.80e-3 / 1.02e-3 / 2.89e-4` | `4.98 / 2.52 / 1.09` | `1.16–1.19 / 0.77–0.83 / 0.51–0.90` |
| `FSRQ_Q_3C279` | Hybrid $p\gamma$+BH | `0.70` | `0.193` (`0.213`) | `0.205` (`0.225`) | `0.205` (`0.225`) | `3.82e3` (`4.22e3`) | `0.87 / 0.73 / 8.97` (`9.68`) |
| `FSRQ_Q_3C279` | $p$-Synch ($\alpha_e=1.50$, refitted) | `60 / 80 / 100` | `>0.999` | `0.154 / 0.096 / 0.066` | `0.099 / 0.059 / 0.035` | `109 / 72.5 / 52.8` | `1.09–1.16 / 0.85–0.95 / 4.24–9.55` |

### 3. Calorimetric Bound, Additional States, Population Bounds & Heavy Nuclei

- **Exact calorimetric bound:** $L_\nu/L_{\rm GeV} = f_{{\rm had,GeV}}/(\zeta_{\rm cas}^{\rm (GeV)} \mathcal{R}_{{\rm EM}/\nu}) \le [(L_X + L_{\rm MeV})/L_{\rm GeV}]/(\zeta_{\rm cas}^{(X+\rm MeV)} \mathcal{R}_{{\rm EM}/\nu})$ holds on all 70/70 hadronic clean rows in `sweep_results.csv` with 0 violations.
- **Other refitted quiescent states:** `HBL_Q_Mkn421` proton-synchrotron ($B = 30, 50\text{ G}$, converged) gives $L_\nu/L_{\rm GeV} = 3.24\times 10^{-3},\ 1.23\times 10^{-3}$ uncooled (`2.00e-3, 7.06e-4` $\mu$-cooled; `B = 100 G` gives `3.40e-4` in `sweep_results_raw.csv`). `LBL_Q_PKS0426` proton-synchrotron ($B = 30, 40, 100\text{ G}$, converged) gives $2.19\times 10^{-2},\ 1.16\times 10^{-2},\ 1.72\times 10^{-3}$ uncooled (`1.35e-2, 6.81e-3, 9.28e-4` $\mu$-cooled; only `B = 30 G` passes `rat_X >= 1/3` at fixed $\alpha_e = 1.46$). Under the two-sided test, 0/21 `C_opaque_core` one-zone rows reproduce the anchor optical flux.
- **324-blazar population bounds (`pop_bounds_per_class.csv`, `pop_scenarios.csv`, `4×` Fermi-LAT extrapolation):**
  - *Hybrid $p\gamma$+BH:* FSRQs bounded to $\langle f_{{\rm had},\gamma}\rangle \le 0.0055\text{--}0.0065$ (ACT 5%), $\le 0.0055\text{--}0.022$ (FSRQ 2LAC 5–17%), $\le 0.0345\text{--}0.0375$ (all-2LAC 27%); LBL/IBL $\le 0.057$ (5%), $\le 0.218$ (27%); HBL $\le 0.028$ (5%), $\le 0.168$ (27%).
  - *Proton-synchrotron (quiescent, refitted):* FSRQs (`3C 279` ref, `B = 80 G` median) give `66.4%` of IceCube diffuse flux uncooled ($\le 0.075$ ACT 5%, $\le 0.075\text{--}0.256$ FSRQ 2LAC 5–17%, $\le 0.407$ all-2LAC 27%) and `40.5%` after analytic $\mu^\pm$ cooling ($\le 0.123$ ACT 5%, $\le 0.666$ all-2LAC 27%). LBL/IBL (`2.04%`) and HBL (`0.34%`) remain compatible with $f_{{\rm had},\gamma} = 1$.
  - *Eddington-capped stress test of Moretti & Caccianiga (2025, >60% FSRQs):* No sub-runaway one-zone FSRQ regime reaches 60% (`6.6%` hybrid, `5.9%` $\gamma$-opaque core, `40.4%` uncooled / `24.6%` $\mu$-cooled proton-synchrotron).
- **Heavy-nucleus survival (`verify_nuclei_survival.csv`, `PKS 2345-16` at $E_{\rm obs} = 1\text{ EeV}$):** Advective escape preserves `99.3%` ($p$), `80.5%` ($^4$He), `78.6%` ($^{14}$N), and `71.1%` ($^{56}$Fe); Kolmogorov trapping (`10×` ceiling) reduces intact-species survival to `93.2%`, `29.2%`, `26.9%`, and `19.7%`.

---

## Summary Figures

![Neutrino and escaping CR scaling across blazar classes and mechanisms](fig1_mechanism_scaling.png)

![Representative SEDs and internal pair-cascade reprocessing](fig2_seds_and_cascades.png)

![324-blazar population bounds versus published IceCube limits](fig3_population_bounds.png)

---

## Reproduction

All numerical results, tables, and figures reproduce deterministically offline on a single CPU core (`OMP/OPENBLAS/MKL/NUMBA_NUM_THREADS=1`):

```bash
bash run_all.sh
```

Dependencies: Python 3 with `numpy`, `scipy`, `pandas`, `matplotlib`, and `numba`.

---

## Files in This Folder

- **Reports & metadata:** `README.md`, `solution.md`, `result.json`
- **Solver & analysis scripts:** `microphysics.py`, `lephad_solver.py`, `verify_solver.py`, `run_mechanism_sweep.py`, `run_lbl_hbl_sweep.py`, `population_analysis.py`, `make_plots.py`, `verify_addendum.py`, `run_all.sh`
- **Bundled inputs:** `ka08_tables.json`, `data/model_parameters.csv`, `data/am3_ref/*.csv`, `data/DATA_SOURCES.md`
- **Verification tables:** `verify_microphysics.json`, `verify_am3_benchmark.csv`, `verify_grid_convergence.csv`, `verify_tol_convergence.csv`, `verify_sensitivity.csv`, `verify_tau_reprocessing.csv`, `verify_nuclei_survival.csv`, `verify_r1_highiter.csv`, `verify_muon_cooling.csv`, `verify_psyn_refit.csv`, `verify_blr_profile_sensitivity.csv`
- **Sweep & population outputs:** `sweep_results.csv`, `sweep_results_raw.csv`, `sweep_summary.json`, `sweep_representative_seds.npz` (and part intermediates `sweep_part0.csv`, `sweep_part1.csv`, `sweep_seds_part0.npz`, `sweep_seds_part1.npz`), `pop_catalog_audit.json`, `pop_scenarios.csv`, `pop_bounds_per_class.csv`, `pop_overlap_comparison.csv`
- **Figures:** `fig1_mechanism_scaling.png`, `fig2_seds_and_cascades.png`, `fig3_population_bounds.png`
