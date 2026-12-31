# PC-001369: Microscopic and Anharmonic Relationship Between Soft Quasi-Localized Modes and Tunneling Two-Level Systems in Glasses

Self-contained code, data, analysis, and figures for **PC-001369** in the 3D non-additive polydisperse soft-sphere (PSS) glass across three system sizes ($N \in \{500, 1000, 1500\}$) and three preparation temperatures ($T_f \in \{0.092, 0.070, 0.062\}$).

## Bundled Dataset Summary

All results are computed directly from the bundled **69-glass dataset** under `data/` (24 gzip-compressed CSV tables, 2.78 MB total):

- **Ensemble:** 69 glasses, **53,000 atoms** (`N=500`: 36 glasses, 12/12/12 across $T_f$; `N=1000`: 29 glasses, 6/7/16 across $T_f=0.092/0.070/0.062$; `N=1500`: 4 glasses, 2/1/1).
- **Independently identified double wells (MD + FIRE + CI-NEB + 1D Schrödinger):** **300 strictly unique single-barrier double wells** (133 at $N=500$, 153 at $N=1000$, 14 at $N=1500$), including **17 near-threshold $S_1$ TLS** ($E_{\rm qs}^{\rm Ar} < 3 E_{\rm thr}^{\rm Ar}$ under chord continuation; 20 under harmonic continuation) and **3 strict Ar TLS** ($E_{\rm qs}^{\rm Ar} < E_{\rm thr}^{\rm Ar}$; 2 strict NiP TLS).
- **CI-NEB convergence:** `N1000_Tf*_neb_conv.csv.gz` ($N_b \in \{12, 24, 40\}$ across 22 all-3 converged DWs: $V_b$ exact to `0.0000`, $L_{\rm path}$ within `1.4%`, $E_{\rm qs}^{\rm Ar}$ within `1.8%`).
- **First-minimum selection audit:** `N1000_Tf*_first_min_sel.csv.gz` (all 29 $N=1000$ glasses / 153 unique DWs, evaluating 9 unconditioned single-vector first-minimum selection rules, zero-parameter site-conditioned anchor selection at $a_1$, and coarse-vs-fine $a_1$ agreement).

## Headline Numbers ($N=1000$, 29 Glasses, 153 Unique DWs, Unless Noted)

1. **Whole-glass DW & TLS region localization from $\mathbf{r}_0$ (Task 1A):**
   - Relaxed Schur-complement cage stiffness $s_{\min}(i)$: DW ROC-AUC **`0.9344 [0.9225, 0.9474]`** (`R@5% = 55.6%`; $S_1$ TLS AUC **`0.9004 [0.7924, 0.9739]`**), vs linear QLM weight `hm_soft_w` (`0.7697`).
   - 5-fold leave-glass-out (LGO) CV logistic regression `struct+harm_Schur`: DW AUC **`0.9510 [0.9394, 0.9618]`** (`R@5% = 64.2%`; $S_1$ TLS AUC `0.9072`); adding blind NQM features gives `0.9455` (no in-distribution DW gain).
   - OOD transfer ($T_f \in \{0.092, 0.070\} \to 0.062$): `struct_only` AUC `0.9635` (`R@5% = 73.8%`), `struct+harm_Schur` AUC **`0.9679`** (`R@5% = 78.7%`), `struct+harm+anharm_NQM` AUC `0.9678 [0.9583, 0.9778]` (`R@5% = 78.7%`).

2. **$3N$ displacement direction overlap $c = |\mathbf{r}_{AB}\cdot\hat{\mathbf{u}}|/|\mathbf{r}_{AB}|$ (Task 2A — separating prediction from coverage):**
   - Here **$a_1 = \arg\max_i |\mathbf{r}_{B,i} - \mathbf{r}_{A,i}|$** is the largest-moving atom between the two minima $\mathbf{r}_A$ and $\mathbf{r}_B$ (coarse-vs-fine exact match `149/153 = 97.4%` at $N=1000$).
   - **Unconditioned whole-glass single-vector prediction** (strictly from $\mathbf{r}_A$, zero knowledge of $a_1$ or $\mathbf{r}_B$): all 9 tested rules stay at low median overlap (`0.096` softest linear mode, `0.089` softest linear QLM, `0.056` Khomenko 1-seed cubic, `0.051` rank-0 softest Schur cage, `0.046` rank-0 cubic NQM, `0.037–0.059` blind-library min-$V_3$/min-$S_{\rm WKB}^{(3)}$/min-$\kappa$ modes). Fully blind single-vector hop prediction remains open.
   - **Blind-seeded $K=45$ candidate-library *coverage*** (post-hoc maximum overlap with $\mathbf{r}_{AB}$ — **coverage, not prediction**): `0.510 [0.408, 0.640]` (cubic), `0.551 [0.414, 0.694]` (quartic), `0.720 [0.563, 0.794]` (Schur), and **`0.762 [0.565, 0.817]`** (hybrid; `0.706 [0.459, 0.813]` on pooled all-$N$ $S_1$ TLS), compared against linear-mode coverage of `0.216` (QLMs) and `0.281` (all $3N$ eigenmodes).
   - **Site-conditioned single-vector prediction at largest mover $a_1$** (zero $\mathbf{r}_{AB}$ vector selection): Schur dipole $\mathbf{u}_{a_1}^{\rm loc}$ reaches **`0.809 [0.776, 0.835]`** (`0.765 / 0.809 / 0.831` for $N=500/1000/1500$; `0.817` on exact $a_1^{\rm fine}$; **`0.739 [0.662, 0.755]`** on pooled $S_1$ TLS, `n=17`), cubic NQM $\hat{\boldsymbol{\pi}}_{a_1}^{(3)}$ reaches `0.768 [0.661, 0.846]` (`0.671 / 0.768 / 0.881`), zero-parameter first-minimum anchor selection (`main_atom(pi3_a1) == a1`) reaches **`0.838 [0.776, 0.870]`** ($p = 2.5\times 10^{-5}$ vs Schur), and 5-fold LGO CV stiffness-ratio selection ($\kappa(\hat{\boldsymbol{\pi}}_{a_1}^{(3)})/s_{\min}^{\rm rel}(a_1)$) reaches **`0.834 [0.777, 0.871]`** ($p = 2.8\times 10^{-7}$; `0.799` at $N=500$; `0.750` on $S_1$ TLS; `0.853` OOD at $T_f=0.062$).
   - **Site-conditioned best-of-three *coverage* at $a_1$** (post-hoc max over $\{\mathbf{u}_{a_1}^{\rm loc}, \hat{\boldsymbol{\pi}}_{a_1}^{(3)}, \hat{\boldsymbol{\pi}}_{a_1}^{(4)}\}$ — **coverage, not prediction**): `0.853 [0.812, 0.884]` (`0.761` on all-$N$ $S_1$ TLS).

3. **Valley-floor quartic softening & Level-2 FIRE push-off:**
   - Exact Theorem 1 flips $q_{\rm bare} > 0$ to $q_{\rm eff} < 0$ on `100.0%` of DWs (`+13.0 -> -51.3`; straight 1D slice DW rate `7.8%`).
   - Level-2 FIRE push-off along $\pm s\,\mathbf{u}_{a_1}^{\rm loc}$ (zero MD) recovers exact second minimum $B$ on `71.2%` of $N=1000$ DWs (`78.6%` at $N=1500$, `64.7%` at $N=500$, `58.8%` on all-$N$ $S_1$ TLS) when conditioned on $a_1$, and `>= 48.4%` (top-5%) / `>= 45.8%` ($K=45$) under a strictly unconditioned multi-site search at $N=1000$.

4. **Site-conditioned magnitude, barrier, and splitting prediction at $a_1$ (Tasks 2B & 1B):**
   - 5-fold LGO CV Ridge regression: $|\mathbf{r}_{AB}|$ MRE **`29.9%`** ($\log$-$R^2 = \mathbf{0.358}$, $\rho = 0.564$; HistGB MRE **`28.1%`**, $\log$-$R^2 = \mathbf{0.378}$), $L_{\rm path}$ `0.392`, $V_{bA}$ `0.533`, $S_{\rm WKB}$ `0.479`, and Ar splitting $E_{\rm qs}$ **`0.025`** ($\rho = 0.291$).
   - Asymmetry/ZPE ceiling: `103/153` (`67.3%`) of $N=1000$ unique DWs have classical $|E_B - E_A| > 3 E_{\rm thr}^{\rm Ar}$ (only `2/103 = 1.94%` enter $S_1$ via ZPE cancellation).

## Files in This Folder

- `solution.md`: Complete write-up, derivations (Theorems 1–2), convergence tables, and limitations.
- `result.json`: Structured summary of claims, verification, and limitations.
- `results_summary.json`: Complete machine-readable numerical tables produced by `analyze_pc001369.py`.
- `glass_tls_engine.cpp`: Self-contained C++17 simulation, CI-NEB, 1D Schrödinger, Hessian/Schur, NQM, and `blind_select` engine.
- `analyze_pc001369.py`: Full statistical analysis, LGO CV, bootstrap CIs, and first-minimum selection benchmarks.
- `make_figures.py`: Generates `fig1_localization_and_direction.png` and `fig2_curvature_and_asymmetry.png`.
- `reproduce_pc001369.py`: Single-core end-to-end compilation, unit-test, grid-convergence, smoke-simulation, and analysis verification driver.
- `data/`: 24 gzip-compressed CSV tables (`atoms`, `dws`, `neb_conv`, and $N=1000$ `first_min_sel`).

## Quick Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 reproduce_pc001369.py
```

Pass `--regen-figures` to regenerate both PNG figures or `--print-full-regen` to print the exact C++ commands that regenerate the bundled 69-glass dataset and `first_min_sel` tables from scratch.
