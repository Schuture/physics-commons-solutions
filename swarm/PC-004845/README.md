# PC-004845: Identifying Electron Diffusion Regions in Low-Shear Reconnection

Reproducible 22-run 2D3V relativistic EM-PIC virtual-spacecraft ROC benchmark, 6 analytical scaling checks, and 4-event MMS1–4 L2 burst cross-check comparing electron nongyrotropy ($\sqrt{Q}$, $D_{ng}$, $A\emptyset_e$), electron-frame energy conversion ($D_e$), reversing electron jets ($u_{eL}$), and Magnetic Flux Transport (MFT) across guide fields $B_g/B_0 \in \{0.5, 1, 2, 4\}$.

## Summary of Current Results

All PIC simulations use symmetric 2D3V geometry at $m_i/m_e = 25$, $\omega_{pe}/\omega_{ce} = 1.5$, `ppc = 64`, $\Delta x = 0.5\,d_e$, evaluated with a **fixed, unperturbed, non-$E'$ magnetic-flux-saddle EDR mask** ($8\times 3\,d_e$, area $24.0\,d_e^2$) and **100% same-$B_g$ non-reconnecting control sheets** (`eq`, `wave`, `shear`, `thin` $\delta=2\,d_e$ simulated at every $B_g/B_0 \in \{0.5, 1, 2, 4\}$; 16 controls + 4 force-free reconnection + 2 Harris reconnection runs = 22 runs total). No $m_i/m_e = 100$ or $\omega_{pe}/\omega_{ce} = 2.5$ convergence runs are included.

- **Guide-field & snapshot-time dependence (force-free, same-$B_g$ controls, $\sigma=0.5\,d_e$):**
  - Time-pooled active reconnection ($t\Omega_{ci} \ge 8$): $\sqrt{Q}$ AUROC declines monotonically **0.972 $\to$ 0.835 $\to$ 0.753 $\to$ 0.562** ($A\emptyset_e$: **0.876 $\to$ 0.774 $\to$ 0.568 $\to$ 0.362**); peak-$E_R$ snapshots give **1.000 $\to$ 0.809 $\to$ 0.655 $\to$ 0.592**. The end-to-end drop from $B_g/B_0 = 0.5$ (`0.883–1.000`) to $B_g/B_0 = 4$ (`0.412–0.725`) holds at every active snapshot.
  - Individual snapshots vary with finite-box flux depletion (`ff_bg1`: `0.509–0.971`; `ff_bg2`: `0.473–0.953`), so single-snapshot ordering between $B_g/B_0 = 1$ and $2$ is not strictly monotonic across all snapshot choices (e.g., `ff_bg2` gives `0.953, 0.927` at $t=10, 12$ vs. `0.809` at `ff_bg1` peak $t=14$). Against exhaust alone, $\sqrt{Q}$ shows no steady fall (time-pooled `0.965, 0.837, 0.858, 0.808`), and in higher-$E_R$ Harris sheets (`ha_bg2`, `ha_bg4`), $\sqrt{Q}$ remains `0.994` and `0.965`.
  - Fixed-mask smoothing ($\sigma = 0 \to 1.0\,d_e$) collapses $\sqrt{Q}$ on `ff_bg4` (`0.878 -> 0.322`) while $D_e$ (`0.996`) and MFT (`0.83–0.93`) hold or rise.
- **MFT & $D_e$ vs. $\sqrt{Q}$ (clean low-noise force-free crossings):**
  - $D_e$ (`0.920–1.000`) and regularized 4-sc MFT divergence ($\epsilon_B = 0.05\,B_0$: `ff_bg2` `0.921–0.999`, `ff_bg4` `0.906–0.991`) beat $\sqrt{Q}$ at **every** active snapshot ($t\ge 8$) for both $B_g/B_0 = 2$ (`8/8`) and $4$ (`9/9`).
  - Unregularized MFT ($\epsilon_B = 0$) beats $\sqrt{Q}$ at all `9/9` active snapshots of `ff_bg4` (peak `0.870–0.908`, time-pooled `0.807–0.853`), but at `ff_bg2` it loses to $\sqrt{Q}$ at early snapshots $t=10, 12$ (`0.844–0.901` vs. `0.953, 0.927`) before winning at $t=16\text{–}22$ (`0.874–0.936` vs. `0.473–0.785`) and time-pooled (`0.871–0.890` vs. `0.753`).
- **Noise filtering (`ff_bg4`, fixed mask):**
  - Independent per-cell noise added *after* smoothing (`noise_order="after"`, unfiltered) collapses all electric-field diagnostics at `noise >= 0.5` (`De=0.625`, raw MFT `0.410–0.495` at $\sigma=0.5\,d_e$; `De=0.647`, raw MFT `0.442–0.551` at $\sigma=1.0\,d_e$).
  - Adding the same `noise=0.5` *before* 2D Gaussian smoothing (`noise_order="before"`) leaves substantial matched-pool loss at $\sigma=0.5\,d_e$ (`0.289x` RMS: `De=0.804`, raw MFT `0.558–0.606`, reg05 `0.694–0.719`), but strongly restores AUROC at $\sigma=1.0\,d_e$ (`0.150x` RMS: matched raw `De=0.953`, `bi=0.836`, `divI=0.783`, `quad=0.812`, `Joint=0.956`; reg05 `0.943–0.978`; exhaust-only raw `De=0.964`, `bi=0.979`, `divI=0.991`, while $\sqrt{Q}=0.294$ is collapsed by smoothing), until post-filter RMS approaches $E_R$ at `noise=2.0`. At operational 5% FPR against matched controls under $\sigma=1.0\,d_e$ pre-filtering (`noise=0.5`), raw MFT still yields `TPR@5%FPR = 0.107–0.167`, whereas combining pre-filtering with $\epsilon_B=0.05\,B_0$ lifts `TPR@5%FPR` to `0.767–0.807` (`De = 0.687`).
- **Operational limits & MMS cross-check:** Unregularized MFT divergence yields high FPR at published Qi et al. (2022) thresholds (`0.31–0.47` 4-sc, `0.74–0.77` exact; `98%` of 55 non-selected 2 s windows on MMS `2016-12-09`), regularized $B_g/B_0=4$ medians drop below fixed Qi+22 cutoffs (`pubTPR = 0.01, 0.15`), and wide separation attenuates 4-sc divergence (`pubTPR = 0.03` at $d_{\rm sc}=16\,d_e$; `0.0028 f_ce` on MMS `2015-09-08` at $120.8\,d_e$).

## Contents

- `solution.md` — full writeup, tables, physics discussion, and scope limits.
- `result.json` — structured summary of claim, verification, and open aspects.
- `pic2d.cpp`, `run_all_pic.sh` — 2D3V relativistic EM-PIC code and exact 22-run driver.
- `analyze_pic.py`, `run_benchmark.py`, `benchmark_results.json` — fixed-mask ROC benchmark (main sweep, snapshot-time sweeps, pre-/post-smoothing noise sweeps, sensitivities).
- `analytic_bounds.py`, `analytic_checks.json` — 6 exact closed-form MFT & noise-filtering scaling verifications.
- `analyze_mms.py`, `mms_validation.json` — 4-event MMS1–4 burst-mode cross-check.
- `make_figures.py`, `fig1_auroc_vs_bg.png`–`fig6_noise_filtering.png` — figure generator and all 6 figures.

## Exact Reproduction

```bash
bash run_all_pic.sh runs 2
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analyze_pic.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analytic_bounds.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 run_benchmark.py --base runs --out benchmark_results.json
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 make_figures.py
```
