# PC-006548: Critical Scaling of the Resonance-Proliferation Frequency in the Statistical Jacobi Flow

- **Verdict:** `partial`
- **Primary source:** C. Vanoni, D. M. Long, and A. Chandran, *Jacobi flow and statistical localization*, [arXiv:2605.05445v2](https://arxiv.org/abs/2605.05445v2), with companion code `CarloVanoni/JacobiFlow`.
- **Full write-up:** [solution.md](solution.md) · **Structured summary:** [result.json](result.json) · **Reproducible tables:** [final_tables.json](final_tables.json)

## Main Results

1. **Heuristic ODE (`Eq. (eq:Heuristic)`) — confirmed analytically and numerically:** For `dθ/dΓ = −f(θ) e^(−θΓ)` (`Γ = −ln w`, `w₀ = 1`) with smooth `f` and `f(0) > 0`, asymptotic analysis verified numerically (`stage1_exact.py`, forward `Δ = 10⁻¹..10⁻¹²` and backward separatrix `s = ln Γ = 200 → 5`) gives
   $$\ln(-\ln w_c) = \sqrt{-\ln \Delta} + \frac{1}{2}\ln\sqrt{-\ln \Delta} + \frac{1}{2}\ln\!\left(\frac{2}{f(0)}\right) + O\!\left(\frac{(\ln\ln(1/\Delta))^2}{\sqrt{-\ln \Delta}}\right), \qquad \Delta = \theta_c - \theta_0 \to 0^+,$$
   independent of `f'(0)`, sharply distinguishing it from power-law `w_c` and standard BKT (`ln(−ln w_c) ~ C/√Δ`).
2. **Sparse flow (`Eq. (eqn:qlFlow)`, Appendix A) and exact perturbed functional flow (`Eq. (eqn:qlFlowPerturbed)`):** We identify the shifted-saddle and non-commuting-limit errors in Appendix A (`stage1b_exact_perturbed_pde.py`) and solve `Eq. (eqn:qlFlowPerturbed)` via a roundoff-free split-FFT rescaled PDE (`stage1c_clean_scaling.py`, `stage1d_true_transition.py`, `stage1e_dl02.py`, `Δℓ = 0.08, 0.04, 0.02`, `Γ ≤ 300`). Both the earlier approximate power-law solution `Eq. (eqn:FunctionalCriticalwc)` and standard BKT are decisively excluded (`ΔAIC = +40..+86` and `+14..+75` relative to `heuristic_sqrtlog` / `power_Gamma`).
3. **Full nonlinear SJA (`Eq. (eqn:FullFlow)`):** Solved by two independent C++ codes (`full_sja_pde.cpp` with exact mass and `x²` conservation and beat-free `--rec_on_grid 1` recording; `full_sja_dsmc.cpp` with zero-binning population dynamics). Across `LRP W = 10` (`N = 10⁸`), `SPARSE c = 0.05, W = 1` (`N = 10⁹`), and `LRP W = 1` (`N = 10⁸`) evolved to `n_dec/N ≈ 100–195` (`Γ ≤ 10.8`, clean zero crossings up to `Γ ≤ 10.1`), clean zero crossings occur for `LRP W = 10` (`θ₀ ≤ 0.52`), `SPARSE` (`θ₀ ≤ 0.35`, crossing at `4.19 × 10⁻⁵`), and `LRP W = 1` (`θ₀ ≤ 0.80`, crossing at `4.52 × 10⁻⁵`), while the intermediate ranges above them remain positive yet drift monotonically downward in `ln(1/w)`.
4. **Independent-draw SJA vs actual Jacobi rotations on 3-regular RRGs (common-cutoff interpolation):** Evaluating all cumulative counts at exact common cutoffs via bin-edge log-linear interpolation (`analyze_flows.py::interp_cum`, matching log-log interpolation within `< 0.05%`):
   - **At `N = 1024, W = 10, w = 0.025`:** independent-draw SJA (DSMC) gives **69.54** decimations per state against **20.37** from actual Jacobi rotations (`3.41×`), and **0.926** against **0.529** resonances per state (`1.75×`). Across `W = 10, 14, 18, 22` at `N = 1024, w = 0.025`: `69.54 vs 20.37` (`3.41×`), `32.91 vs 15.08` (`2.18×`), `23.81 vs 12.07` (`1.97×`), and `18.93 vs 10.20` (`1.86×`).
   - **Size dependence at `W = 10, w = 0.025`:** SJA `n_dec/N` drops substantially with `N` — `66.25` (`N = 512`), `69.54` (`1024`), `50.06` (`2048`), `37.71` (`4096`), `32.69` (`16384`, beat-free PDE), and **`31.45`** at **`N = 10⁶`** (`0.662` resonances/state) — while actual Jacobi rotations remain near **`20.4`** (`20.37–20.49` decimations/state and `0.529–0.536` resonances/state across `N = 512..4096`). Much of the `N = 1024, W = 10` excess is therefore a finite-size effect from SJA's earlier dense crossover, leaving a thermodynamic SJA excess of **`1.54×`** in `n_dec/N` (`31.45` vs `20.39` at `N = 4096`) and **`1.24×`** in `n_res1/N` (`0.662` vs `0.536`).
   - **Behavior at `W = 22, w = 0.025`:** The SJA excess persists with `N` (`18.78–19.34` vs `10.15–10.27`, ratio `1.83–1.91×` across `N = 512..10⁶`; `18.93` vs `10.20` [`1.86×`] at `N = 1024` and `18.78` at `N = 10⁶` vs `10.27` at `N = 4096` [`1.83×`]). However, the interval-averaged logarithmic resonance density `ρ_res1(ln w)/N` in SJA stays nearly flat over `w ∈ [0.011, 0.30]` (`0.038–0.045` in beat-free PDE `N = 10⁶`, confirmed at `K = 600, α = 0.03` down to `w = 0.015`; `0.035–0.053` in DSMC across `N = 1024..4096`) rather than decaying like exact RRG (`0.0253 → 0.0078`). Thus the `W = 22` SJA data do **not** show runaway proliferation over `w ≥ 0.011` (clear decay in SJA-PDE `N = 10⁶` appears at `W = 30` [`0.0213 → 0.0218 → 0.0181`] and `W = 45` [`0.0097 → 0.0056`]).

## Scope, Limits, and What Remains Open

These limits match `solution.md` (Secs. 3.2, 4.1–4.2, and 5) and `result.json`:

- **Full nonlinear SJA (`Eq. (eqn:FullFlow)`):** Because `ρ_dec(w) ~ w⁻²` near `θ → 0` forces `n_dec/N ~ 1/w`, direct PDE/DSMC evolution is restricted to `Γ ≤ 10.8` (`n_dec/N ≈ 100–195`, with clean zero crossings up to `Γ ≤ 10.1`). Extending runs pushed previously positive trajectories (`LRP W = 10: 0.52`, `SPARSE: 0.35`, `LRP W = 1: 0.80`) across zero, while intermediate windows (`LRP W = 10: 0.54–0.60`, `SPARSE: 0.40`, `LRP W = 1: 0.81–0.85`) remain positive without plateauing and drift monotonically downward in `ln(1/w)` (and even higher `θ₀` retain a small grid-converged downward drift `d_3x ~ −0.006..−0.014` per factor of 3 in `w`). Candidate scaling fits to clean zero crossings over `Γ ≤ 10.1` yield mutually incompatible `θ_c` estimates (and hit box bounds for `SPARSE`). Consequently, **neither a sharp transition at finite `θ_c`, nor `w_c` in the intermediate drifting range, nor the asymptotic critical law `w_c(θ_c − θ₀)` is established for `Eq. (eqn:FullFlow)`.**
- **Perturbed sparse functional flow (`Eq. (eqn:qlFlowPerturbed)`):** While `power_wc` (`Eq. (eqn:FunctionalCriticalwc)`) and standard BKT are ruled out, the fitted prefactor `a = 1.77–2.41` exceeds `1.0` and `free_beta` fluctuates (`0.21–0.85`) across thresholds and `Δℓ = 0.04/0.02`, leaving the exact asymptotic exponent open.
- **RRG SJA excess:** A large fraction of the `W = 10, N = 1024` excess is finite-size (`69.54 → 31.45` from `N = 1024` to `10⁶` vs `~20.4` for actual rotations), and the persistent `W = 22` excess over `w ≥ 0.011` reflects a nearly flat `ρ_res1(ln w)/N` rather than runaway growth.
- **Exact 3-regular RRG Jacobi (`N = 128..4096`):** For `W = 14..17`, the minimum of `θ(w)` remains governed by the bare sparsity crossover `w_ramp ~ 0.20–0.24` rather than a separated dense bounce, so `n_res1(0.002)/N` fits over `N ≤ 2048` are pre-asymptotic and do not constitute a thermodynamic universality test (requiring `N ≥ 16384`).

## Repository Contents

- `solution.md` — full technical write-up, tables, error analyses, and reproduction commands.
- `result.json` — machine-readable summary of claims, verification, weakest steps, and open questions.
- `final_tables.json` & `figures/summary_PC006548.png` — complete numerical tables and 2×2 summary figure generated by `make_final_tables.py`.
- `stage1_exact.py`, `stage1_approx_flows.py`, `stage1b_exact_perturbed_pde.py`, `stage1c_clean_scaling.py`, `stage1d_true_transition.py`, `stage1e_dl02.py`, and `stage1*_results.json` — Stage 1 heuristic-ODE, Appendix A, and perturbed functional-flow solvers and archived outputs.
- `full_sja_pde.cpp`, `full_sja_dsmc.cpp`, `rrg_jacobi.cpp` — C++17/OpenMP solvers for full nonlinear SJA (deterministic PDE and zero-binning DSMC) and exact 3-regular RRG Jacobi diagonalization.
- `analyze_flows.py`, `make_final_tables.py` — bin-edge common-cutoff interpolation (`interp_cum`), local exponent extraction, critical-model fitting, and table/figure generation.
- `data/{pde,pde2,dsmc,rrg}/` — archived histograms, traces, and metadata for all PDE (including beat-free `--rec_on_grid 1` sweeps and RRG `N = 16384, 10⁶`), DSMC (`N = 512..4096`), and exact RRG (`N = 128..4096`, `W = 6..22`, plus random-sign checks) runs.

## Reproduction

```bash
g++ -O3 -fopenmp -march=native -std=c++17 -o full_sja_pde full_sja_pde.cpp
g++ -O3 -fopenmp -march=native -std=c++17 -o full_sja_dsmc full_sja_dsmc.cpp
g++ -O3 -fopenmp -march=native -std=c++17 -o rrg_jacobi rrg_jacobi.cpp
./rrg_jacobi --self_test
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1_exact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1b_exact_perturbed_pde.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1d_true_transition.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1e_dl02.py
# Representative C++ production runs (all archived in data/{pde2,dsmc,rrg}/):
./full_sja_pde --mode rrg --N 1000000 --W 10 --w0 1 --K 360 --n_eta 18 --alpha 0.06 --hmin_grid 1e-10 --hmax_grid 10 --max_batches 3000 --rec_on_grid 1 --out data/pde2/pde_rrg_N1e6_W10
./full_sja_pde --mode lrp --N 100000000 --theta0 0.50 --W 10 --w0 1 --K 400 --n_eta 18 --alpha 0.06 --hmin_grid 1e-8 --hmax_grid 3 --max_batches 7000 --rec_on_grid 1 --out data/pde2/grid_lrpW10_N1e8_th0.50
./full_sja_dsmc --mode rrg --N 1024 --W 10 --w0 1 --n_real 2 --max_steps_per_N 160 --rec_ratio 1.1 --out data/dsmc/rrg_N1024_W10
./rrg_jacobi --N 1024 --W 10 --n_real 80 --w_stop 0.001 --out data/rrg/rrg_N1024_W10
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 make_final_tables.py
```
