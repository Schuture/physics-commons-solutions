# PC-006548: Critical Scaling of the Resonance-Proliferation Frequency in the Statistical Jacobi Flow

**Recommended verdict:** `partial`  
**Primary source opened:** C. Vanoni, D. M. Long, and A. Chandran, *Jacobi flow and statistical localization* (`arXiv:2605.05445v2`, 2026-10-20; local TeX `.tmp/triage/papers/2605.05445/x/PRB_v2.tex`), plus the authors' GitHub code `CarloVanoni/JacobiFlow` (`jacobi_RRG.py`, `plot_BoE_flow.py`, `decres_RRG_bin.py`, `plot_theta_RRG_bin.py`).  
**Note on source conventions:** `2605.05445v2` Sec. IV.A.2 writes site energies in `[-1/2, 1/2]` omitting `W`, whereas `CarloVanoni/JacobiFlow/main/jacobi_RRG.py` (`H_RRG(N, W)`) uses `Unif[-W/2, W/2]` with unit adjacency hopping, matching PC-006548. The source also has a factor-of-2 mismatch between `|eta_n| >= pi/4` (`|omega| <= 2 w_n`, Eq. `eq:res_definition`) and `|omega| < w_n` (Eq. `eqn:ResonanceProbability`, PC-006548). All codes below record both `res1` (`|omega| < w`, primary) and `res2` (`|omega| <= 2w`, cross-check); in exact RRG Jacobi, `res2 / res1 = 1.94–1.98` across all `N` and `W`. Note also the normalization convention in the CSV histograms: `rho_dec_logw_over_N = 2 * dn_over_N / lrec` counts both symmetric `±h` off-diagonal entries, whereas `rho_res1_logw_over_N = dn_res1_over_N / lrec` counts upper-triangular resonant rotations (identical log-slopes `theta`; raw cumulative `dn_over_N` and `dn_res1_over_N` are unmodified).

---

## Executive Summary

We analyze **all four levels** of the statistical Jacobi approximation (SJA) hierarchy in `2605.05445v2` and test them against exact Jacobi diagonalization on uniformly sampled simple 3-regular random regular graphs (RRGs):

1. **Heuristic ODE (`Eq. eq:Heuristic`) — proved & verified to `s = log Gamma = 200`:** For smooth `f` with `f(0) > 0`, the proliferation scale `w_c` satisfies
   $$\ln(-\ln w_c) = \sqrt{-\ln\Delta} + \frac{1}{2}\ln\sqrt{-\ln\Delta} + \frac{1}{2}\ln\!\left(\frac{2}{f(0)}\right) + O\!\left(\frac{(\ln\ln(1/\Delta))^2}{\sqrt{-\ln\Delta}}\right), \qquad \Delta = \theta_c - \theta_0 \to 0^+,$$
   independent of `f'(0)`. This **confirms** `2605.05445v2`'s leading `sqrt(-ln Delta)` scaling and distinguishes it sharply from standard BKT (`ln(-ln w_c) ~ C/sqrt(Delta)`, forward RMSE `3.1` vs `3.1e-4–1.1e-3`).
2. **Sparse flow `Eq. (eqn:qlFlow)` (`epsilon = 0`) and Appendix A — analytic error identified & numerically confirmed:** The derivation of `Eq. (eqn:gsol)` / `Eq. (eq:theta_funct1)` drops shifted saddles `gamma = G - ell_c, G - ell_s` in `Eq. (eqn:QTsubsLaplaceEps)` and relies on a non-commuting limit (`epsilon -> 0` at fixed `Gamma` gives `f(0) = -2`, whereas `Gamma -> inf` at fixed `epsilon > 0` gives `f(epsilon|Gamma) ~ -2 sqrt(2 pi / epsilon)(w/W) + O(epsilon (w/W) 2^{-1/(2 epsilon)})`). On exact `Eq. (eqn:qlFlow)` with `P_c = delta`, `theta_0 = -0.2, 0.0` blow up at finite `Gamma` (`9.70, 14.23`) rather than flowing to `theta = 1`.
3. **Perturbed functional flow `Eq. (eqn:qlFlowPerturbed)` — solved numerically without the bounded-`theta` / small-`A_epsilon` approximation:** Using an overflow-free, roundoff-free split-FFT rescaled PDE (`r = exp(-a(ell+G)) q / c`, `dl = 0.08, 0.04, 0.02`, `Gamma <= 300`), we show that `Eq. (eq:solution_functional)` and `Eq. (eqn:FunctionalCriticalwc)` **fail** both qualitatively and quantitatively: `theta_c(epsilon)` stays `O(0.23–0.59)` while `c A_epsilon` collapses `1166x`; initially positive `theta(w_0)` flows to negative values; `theta(w)` decreases for `theta_0 > theta_c`; and both `power_wc` (`Eq. eqn:FunctionalCriticalwc`) and `std_BKT` are decisively ruled out across `Gamma_c in [22, 222]` (`Delta AIC = +40..+85` for `power_wc`, `+15..+75` for `std_BKT` relative to `heuristic_sqrtlog` / `power_Gamma`).
4. **Full nonlinear `Eq. (eqn:FullFlow)` — solved by two independent codes (`full_sja_pde` + `full_sja_dsmc`):** Across three distinct families (`LRP W=10` up to `N = 10^8`, `SPARSE c=0.05 W=1` at `N = 10^9` with `m_0 << N`, and `LRP W=1` up to `N = 10^8`), the flow exhibits a **sharp, `N`-independent transition** at finite `theta_c(W, c) > 0` (`LRP W=10: ~0.51–0.54`, `SPARSE c=0.05: ~0.28–0.32`, `LRP W=1: ~0.78–0.81`) separating a localized line of fixed points (`theta*(theta_0) > 0`, saturating `n_res1/N`) from proliferation (`theta` crossing `0` downward at a **finite, `N`-independent `w_c(theta_0) > 0`**). Only the finite-size dense bounce `w_bounce ~ c/sqrt(N)` drifts to zero with `N`. **Open core limit:** Because `rho_dec(w) ~ w^{-2}` near `theta -> 0` forces `n_dec/N ~ 1/w`, direct simulation reaches `Gamma_0 = -ln w_0 ~ 1..7.7`, over which all four `w_c(Delta)` laws tie statistically (`AIC` spread `< 2.3`, `RMSE = 0.05–0.12`). Thus we **resolve** that `w_c(theta_0)` stays finite in the `N -> inf` limit for `theta_0 < theta_c` and vanishes sharply as `theta_0 -> theta_c^-`, while the asymptotic functional form of `w_c(Delta)` for `Eq. (eqn:FullFlow)` remains **open**.
5. **Exact 3-regular RRG Jacobi (`N = 128..4096`, `W = 6..22`, `hit_max = 0`, `random_sign` check):** Independent-draw SJA (`Eq. eqn:FullFlow`, both DSMC and PDE) agrees with exact RRG early (`w >= 0.25`, `~5–13%`) but **severely overestimates proliferation** at `w <= 0.10` (`W=10, w=0.025, N=1024`: `n_dec/N = 82.75` vs `20.60` [`4.02x`], `n_res1/N = 0.994` vs `0.530` [`1.88x`]; `W=22`: `2.03x` in `n_dec`, `1.28x` in `n_res1`), because redrawing `h_2 = 1` destroys tree-like graph correlations. In exact RRG Jacobi, `n_res1(w)/N` at fixed `w > w_bounce(N)` converges to an `N`-independent curve; for `W = 6, 8, 10`, `w_bounce` drifts downward (`N^{-0.58}, N^{-0.56}, N^{-0.40}` including boundary-clipped `N=4096` at `W=10`; `N=512..2048` gives `0.0169 -> 0.0105 -> 0.0065`), driving `n_res1(0.002)/N` growth with `ln N`, whereas `W = 18, 22` saturate (`0.284`, `0.216`). Over `N <= 2048`, `sqrt(-ln((18.1-W)/18.1))` gives slightly lower log-RMSE (`0.150–0.170`) than power-law (`0.216–0.237`) or BKT (`0.280–0.312`), but remains pre-asymptotic.

![Summary of Stages 1–3](figures/summary_PC006548.png)

---

## 1. Exact Asymptotics of Heuristic Flow `Eq. (eq:Heuristic)`

The heuristic ODE is `d theta / d Gamma = -f(theta) exp(-theta Gamma)` with `Gamma = -ln w` (`w_0 = 1`). Changing variables to `s = ln Gamma` and `u = theta * Gamma` gives:
$$\frac{du}{ds} = u - f(u e^{-s}) e^{2s - u}.$$
Setting `u = 2s + ln f(0) - ln(2s) + v(s)` balances the dominant terms since `du_s/ds = 2 - 1/s` and `f(0) e^{2s - u_s} = 2s`. Linearizing around the separatrix `u_s(s)` gives the variational equation `d(delta u)/ds = (u_s - 1 + O(1/s)) delta u`, so `ln(1/Delta) = int_{s_0}^{s} (u_s(t) - 1) dt = s^2 - s ln(2s) + s ln f(0) + O(ln^2 s)`, independent of `f'(0)`. Inverting for `s(L)` with `L = -ln Delta` yields `s = sqrt(L) + (1/2) ln sqrt(L) + (1/2) ln(2/f(0)) + O((ln L)^2 / sqrt(L))`.

Numerically (`stage1_exact.py`, `DOP853`/`RK45` forward `Delta = 10^{-1}..10^{-12}` and backward separatrix `s = 200 -> 5`):

| Case | `theta_c` | `s - p_2(s)` at `s=200` | Fwd RMSE (asymp) | Fwd RMSE (`power_wc`) | Fwd RMSE (std BKT, `ln s`) |
|---|---:|---:|---:|---:|---:|
| `const_0.1` (`f=0.1`) | `0.528493731779` | `+0.00576` | `5.19e-04` | `1.26e-01` | `3.11e+00` |
| `linear_0.1_plotBoE` (`0.1(1-theta)`) | `0.434915391687` | `+0.00584` | `3.14e-04` | `1.30e-01` | `3.11e+00` |
| `const_1.0` (`f=1.0`) | `1.671243921545` | `+0.02462` | `1.07e-03` | `1.10e-01` | `3.08e+00` |
| `linear_0.5_slope1` (`0.5(1-theta)`) | `0.755986259890` | `+0.01849` | `4.97e-04` | `1.25e-01` | `3.08e+00` |

Note that `const_0.1` and `linear_0.1_plotBoE` match at `s = 200` to `0.00008`, confirming independence of `f'(0)`. This is **not** standard BKT (`ln Gamma_c ~ C/sqrt(Delta)`).

---

## 2. Analysis of `Eq. (eqn:qlFlow)`, Appendix A, and Exact `Eq. (eqn:qlFlowPerturbed)`

### 2.1 Shifted-saddle error and non-commuting limit in Appendix A (`stage1b_exact_perturbed_pde.py`)

In `Eq. (eqn:QTsubsLaplaceEps)`, replacing `Q(epsilon | Gamma)` by `e^{F(epsilon|Gamma)} q_tilde(Gamma | 0)` ignores the `e^{-ell/T}` factors inside `f(T | Gamma) = int e^{-ell/T} P(ell) d ell`, which shift the Laplace saddle from `gamma = G` to `gamma = G - ell`.
- **Toy shift PDE** `d_G q - d_ell q + delta(ell) q(0) = 2 q(0)[q(ell-alpha) - q(ell)]` (`q(ell, 0) = 0.5`, `G = 2`):

| `alpha` | `q(0)` PDE | Exact steady `c exp(-2 q_ss alpha)` | `c / (1 + 2 c alpha)` | `Eq. (eqn:gsol)` (`alpha = inf`) |
|---:|---:|---:|---:|---:|
| `0.50` | `0.333625` | `0.351734` | `0.333333` | `0.166667` |
| `0.20` | `0.416667` | `0.422290` | `0.416667` | `0.166667` |
| `0.05` | `0.476190` | `0.476723` | `0.476190` | `0.166667` |
| `0.01` | `0.495050` | `0.495074` | `0.495050` | `0.166667` |

- **Non-commuting limit of `f(epsilon | Gamma) = 2(E[c^{1/epsilon}] + E[|s|^{1/epsilon}] - 1)`:** Taking `epsilon -> 0` at fixed `w > 0` yields `-2` (Appendix A). Taking `w -> 0` at fixed `epsilon > 0` yields `1 - E[c^{1/epsilon}] = sqrt(2 pi / epsilon)(w/W) + O((w/W)^2 ln(W/w)/epsilon)`, which dominates the positive resonance term `E[|s|^{1/epsilon}] ~ 8 eps (w/W) 2^{-1/(2 eps)}` (verified numerically down to `w = 1e-4` at `eps = 0.1, 0.2` in `stage1b_results.json`).
- **Exact `eps = 0` `Eq. (eqn:qlFlow)` (`c = 0.05, w_0 = 0.2, W = 1, G <= 35, dl = 0.025`):** Keeping `P_c = delta` blows up for `theta_0 = -0.20` (`G_div = 9.695`) and `0.00` (`G_div = 14.227`), and grows `1893x` for `+0.20`. Only deleting `P_c` completely (`f(0) = -2`) reproduces `Eq. (eqn:gsol)` (`r_0(35) = 6.9e-18, 6.3e-15, 5.5e-12`).

### 2.2 Exact numerical solution of `Eq. (eqn:qlFlowPerturbed)` (`stage1c_clean_scaling.py`, `stage1d_true_transition.py`, `stage1e_dl02_results.json`)

Using the rescaling `r(ell, G) = exp(-a(ell + G)) q_tilde(ell, G) / c` (`a = 1 - theta_0`) and splitting `P_s` at `ell_split = 16` eliminates both exponential overflow and float64 FFT masking of the `ell_s ~ 0.347` resonance peak by the `ell_s ~ G` small-angle peak. (Bug caught & fixed during runs: `denom_s` clamp raised from `1e-30` to `1e-300`, removing an artificial `G = 135.3` kink; `stage1c_results.json` retains the pre-fix verification, superseded by `stage1d`/`stage1e`.)

- **`epsilon -> 0` test (`c = 0.05, w_0 = 0.2, W = 1`):** As `epsilon` decreases `0.40 -> 0.25 -> 0.15 -> 0.10 -> 0.06`, Appendix A's `c A_epsilon` collapses `1166x` (`1.62e-2 -> 1.39e-5`), yet the numerical threshold `theta_c(Gamma <= 100)` stays `O(1)` (`[0.5885, 0.5891] -> [0.4807, 0.4813] -> [0.3828, 0.3834] -> [0.3119, 0.3125] -> [0.2287, 0.2293]`), and `theta_0 = +0.15` still diverges (`G_div = 17.10 -> 22.29 -> 26.77 -> 30.99 -> 39.15`).
- **Qualitative deviations from `Eq. (eq:solution_functional)` (`c = 0.013, eps = 0.25, w_0 = 0.2, W = 1`):** Positive `theta_0` flows to negative `theta` and diverges (bracketed `theta_c in [0.12133, 0.12145]` at `dl = 0.06`, `[0.12183, 0.12194]` at `dl = 0.03`), and `theta(w)` decreases for `theta_0 > theta_c` (`0.135 -> +0.039`, `0.145 -> +0.058`, `0.160 -> +0.082`, `0.200 -> +0.139` at `G = 496`).
- **Critical-scaling fits (`c = 0.013, eps = 0.25, w_0 = 0.2, W = 1`; `G_th_m05, G_th_m1, G_th_m2` where `theta(G)` crosses `-0.5, -1, -2`):**

| Grid & threshold | `n` | `heuristic_sqrtlog` AIC / RMSE | `power_Gamma` AIC / RMSE | `std_BKT` AIC / RMSE | `power_wc` AIC / RMSE | `free_beta` AIC / `beta` |
|---|---:|---:|---:|---:|---:|---:|
| `dl=0.04, G_m05` | `17` | `-85.73` / `0.0163` | `-63.56` / `0.0313` | `-36.40` / `0.0695` | `-8.13` / `0.1597` | — |
| `dl=0.04, G_m1` | `14` | `-76.11` / `0.0129` | `-68.92` / `0.0167` | `-34.00` / `0.0580` | `-7.79` / `0.1479` | — |
| `dl=0.04, G_m2` | `11` | `-104.48` / `0.0016` | `-51.75` / `0.0175` | `-29.80` / `0.0475` | `-18.92` / `0.0780` | — |
| `dl=0.02, G_m05` | `10` | `-50.32` / `0.0145` | `-39.15` / `0.0253` | `-28.42` / `0.0433` | `-5.62` / `0.1354` | `-52.02` / `0.276` |
| `dl=0.02, G_m1` | `9` | `-41.01` / `0.0178` | `-45.40` / `0.0139` | `-31.20` / `0.0306` | `-5.28` / `0.1293` | `-44.29` / `0.852` |
| `dl=0.02, G_m2` | `6` | `-43.01` / `0.0041` | `-33.22` / `0.0092` | `-24.74` / `0.0187` | `-1.23` / `0.1325` | `-51.38` / `0.214` |

**Conclusion for `Eq. (eqn:qlFlowPerturbed)`:** Both `power_wc` (`Eq. eqn:FunctionalCriticalwc`) and `std_BKT` are decisively excluded. `heuristic_sqrtlog` fits best overall (except `dl=0.02, G_m1` where `power_Gamma` with `p = 0.66` wins by `Delta AIC = 4.4`), though the fitted prefactor `a = 1.77–2.41` exceeds `1.0` and `free_beta` fluctuates (`0.21–0.85`), so the exact asymptotic exponent (vs subleading corrections at `Gamma > 250`) is left open. Note: finite-`dl` shifts `theta_c` slightly (`0.1214` at `dl=0.04` to `~0.125` at `dl=0.02`), and `G_0(th_0=0.118)` shifts `141.6 -> 62.5 -> 54.4` across `dl = 0.08, 0.04, 0.02`.

---

## 3. Full Nonlinear SJA `Eq. (eqn:FullFlow)`

Two completely independent C++ implementations solve `Eq. (eqn:FullFlow)` retaining the full `rho_H * rho_H` convolution, exact `int rho_H = N`, and non-monotonic upper-quantile decimation (allowing `w_n` increases):
- `full_sja_pde.cpp`: deterministic log-grid master equation with mass- and `x^2`-conserving two-bin deposition (`max_mass_err <= 4.2e-15`, `max_frob_err <= 6.2e-14` across all production runs).
- `full_sja_dsmc.cpp`: zero-binning stochastic population dynamics (`M = N(N+1)/2` elements, bucketed max-heap with lazy validation; exact `E_i` evolution when `--evolve_E 1`; worst Frobenius error `1.09e-14` verified with `--check_frob 1`).

### 3.1 Verification, grid convergence, `N`-independence, and `evolve_E`

At `LRP W = 10, theta_0 = 0.45`:
- **PDE grid/step convergence (`K=360, n_eta=18, alpha=0.06` vs `K=720, n_eta=36, alpha=0.03`, `N=262144`):**
  - `w = 0.50: nd = 0.223/0.225 (+1.04%), nr1 = 0.03008/0.03027 (+0.64%)`
  - `w = 0.10: nd = 1.408/1.403 (-0.37%), nr1 = 0.07860/0.07850 (-0.12%)`
  - `w = 0.05: nd = 2.953/3.015 (+2.07%), nr1 = 0.09895/0.09957 (+0.62%)`
  - `w = 0.01: nd = 13.738/13.530 (-1.53%), nr1 = 0.13856/0.13837 (-0.14%)`
  - `w = 0.005: nd = 26.548/26.723 (+0.65%), nr1 = 0.15493/0.15538 (+0.29%)`
- **PDE vs independent DSMC (`PDE N=262144` vs `DSMC N=2048`):** `nd` agrees to `0.6%–7.5%` (`w=0.005: 26.55 vs 25.89, -2.54%`); `nr1` agrees to `4.4%–10.1%` (`w=0.005: 0.1549 vs 0.1621, +4.43%`, finite-sample/2-real SE).
- **Thermodynamic `N`-independence (PDE `N = 16384` vs `262144` vs `1048576`):** `nd` agrees to `0.01%–0.07%` (`16k vs 262k`) and `0.0006%` (`262k vs 1M`) at `w = 0.10, 0.02, 0.005`.
- **Stationary `p_omega` vs evolving `p_E` (`LRP W=10, theta_0 = 0.40`):** In exact particle-level `DSMC (N=1024)`, `evolve_E=1` shifts `nd` by `-0.4%..-2.9%` and `nr1` by `-2.8%..-5.9%` (`w = 0.02..0.005`). (In `PDE`, after fixing an initial bug that only deposited `m+r` instead of `0.5*(m+r) + 0.5*(m-r)`, `nd` matches to `0.00%..-0.82%`, while coarse `dE = 0.0275` diffusion shifts `nr1` down by `22%–30%` for `w <= 0.02`; we rely on exact DSMC for the `evolve_E` bound.)

### 3.2 Phase boundary, localized fixed-point line `theta*(theta_0)`, and `w_c(theta_0)` fits

Each family exhibits a sharp, `N`-independent transition at finite `theta_c > 0` (data in `final_tables.json`; last 2 bins trimmed before OLS slope extraction; `±0.05–0.11` OLS slope SE reflects deterministic `K=400` log-bin peeling beat, corroborated by `|theta_dec - theta_res1| <= 0.01`):

- **`LRP W = 10` (`N = 2.6e5 .. 1e8`, `19` values `theta_0 in [0.15, 0.75]`, `w` down to `6e-5`):**
  - `theta_c ≈ 0.51–0.55`. Localized tail exponents: `0.75 -> +0.500`, `0.72 -> +0.479`, `0.70 -> +0.396`, `0.68 -> +0.330`, `0.65 -> +0.231`, `0.62 -> +0.232`, `0.60 -> +0.137`, `0.57 -> +0.075` (`n_res1` saturates at `0.0375, 0.0453, 0.0509, 0.0577, 0.0684, 0.0807, 0.0894, 0.1046`). Linear fit `theta* = 2.138 (theta_0 - 0.5184)` (`rmse = 0.0363`) outperforms `sqrt` (`rmse = 0.0764`).
  - Proliferating `w_cross_0`: `0.4096 (0.15)`, `0.1639 (0.25)`, `0.1366 (0.30)`, `0.1302 (0.35)`, `0.0457 (0.40)`, `0.0152 (0.45)`, `0.00386 (0.48)`, `0.00354 (0.50)`, `0.00117 (0.54)`, `0.00111 (0.55)`, `0.00070 (0.57)`. Over this `Gamma_0 in [0.89, 7.26]` range, **all four scaling laws tie**: `heuristic_sqrtlog` AIC `-14.15` (`RMSE 0.0968`), `power_Gamma` `-13.99` (`0.0975`), `std_BKT` `-13.11` (`0.1015`), `power_wc` `-11.87` (`0.1074`).
- **`SPARSE c = 0.05, W = 1` (`N = 1e9, h_min = 1e-6, m_0 << N`, `10` values `theta_0 in [0.10, 0.50]`):**
  - `theta_c ≈ 0.28–0.32`. Localized `theta_dec_tail`: `0.50 -> +0.311`, `0.45 -> +0.208`, `0.40 -> +0.146`, `0.35 -> +0.102`, `0.32 -> +0.057`, `0.30 -> +0.030`; proliferating `0.28 -> -0.067`, `0.25 -> -0.044`, `0.20 -> -0.166`, `0.10 -> -0.185`. Linear `theta* = 1.383 (theta_0 - 0.2862)` (`rmse = 0.0148`) vs `sqrt` (`0.0263`). (`w_cross_0` at `0.35` has a noisy peeling-beat dip, making `w_cross_0` fits uninformative: AIC `+13.58..+13.90`.)
- **`LRP W = 1` (`N = 1e8`, `9` values `theta_0 in [0.75, 0.90]`, `w` down to `7e-5`):**
  - `theta_c ≈ 0.78–0.81`. Localized `theta_dec_tail`: `0.90 -> +0.737`, `0.87 -> +0.655`, `0.85 -> +0.449`, `0.83 -> +0.404`, `0.81 -> +0.228`, `0.80 -> +0.074`; proliferating `0.79 -> -0.026`, `0.75 -> -0.138`. Here `sqrt` (`tc=0.7991, rmse=0.0340`) beats linear (`rmse=0.0522`). All four `w_cross_0` fits (`0.0156 .. 0.00044`, `n=5`) tie tightly: `std_BKT -9.61`, `power_Gamma -9.54`, `heuristic_sqrtlog -9.50`, `power_wc -9.43` (`RMSE = 0.0508–0.0517`).

**Why `Eq. (eqn:FullFlow)` remains unresolved for the asymptotic law of `w_c(Delta)`:** Near `theta -> 0`, `rho_dec(w) ~ w^{-2}` makes `n_dec/N ~ 1/w`, so probing `Gamma_c ~ 30–100` (needed to separate `heuristic_sqrtlog`, `power_Gamma`, `std_BKT`, and `power_wc` decisively, as in Sec. 2.2) requires `n/N ~ 10^{13}–10^{43}` in direct flow evolution.

---

## 4. Exact 3-Regular RRG Jacobi (`N = 128..4096`) and Comparison to SJA

`rrg_jacobi.cpp` samples exact simple 3-regular graphs uniformly (configuration model with rejection), eliminates unused `Umat`/`Gmat` updates, uses Golub–Van Loan stable Givens rotations, and passes `--self_test` (`N=32`: Frobenius error `2.96e-16`, eigenvalue diff vs NumPy `1.15e-14`, degree `[3]`). All production runs finished with `hit_max = 0`. A `--random_sign` gauge sanity check at `N=512` (200 realizations) matched `+1` hopping in `n_res1/N` to `+0.68%..+0.77%` (`W=14`) and `-0.37%..+0.31%` (`W=18`), confirming negligible short-loop sign effects.

### 4.1 Direct breakdown of independent-draw SJA on RRGs (`N = 1024`)

Comparing `full_sja_dsmc --mode rrg` against exact `rrg_jacobi` at the same `N = 1024`:

| `W` | `w = 0.25`: `n_dec` (DSMC / Exact) | `w = 0.10`: `n_dec` / `n_res1` | `w = 0.05`: `n_dec` / `n_res1` | `w = 0.025`: `n_dec` / `n_res1` |
|---:|---:|---:|---:|---:|
| `10` | `2.76 / 2.91` (`+5.1%`) | `7.35 / 6.56` \| `0.452 / 0.422` | `17.37 / 11.58` \| `0.586 / 0.476` | **`82.75 / 20.60` (`4.02x`)** \| **`0.994 / 0.530`** |
| `14` | `2.71 / 2.65` (`-2.3%`) | `6.48 / 5.54` \| `0.331 / 0.293` | `13.38 / 9.34` \| `0.404 / 0.323` | **`38.11 / 15.22` (`2.50x`)** \| **`0.516 / 0.348`** |
| `18` | `2.60 / 2.46` (`-5.8%`) | `5.85 / 4.81` \| `0.235 / 0.219` | `11.38 / 7.89` \| `0.291 / 0.239` | **`26.67 / 12.17` (`2.19x`)** \| **`0.348 / 0.252`** |
| `22` | `2.50 / 2.32` (`-7.6%`) | `5.27 / 4.28` \| `0.179 / 0.174` | `9.78 / 6.88` \| `0.213 / 0.188` | **`20.80 / 10.27` (`2.03x`)** \| **`0.251 / 0.196`** |

Independent redrawing of bare `h_2 = 1` elements destroys the locally tree-like 3-regular connectivity and converts the matrix into a dense random graph immediately, causing proliferation even at `W = 22 > W_c = 18.1`.

### 4.2 Exact RRG Jacobi finite-size scaling (`N = 128..4096`, `w_stop = 1e-3` for `N<=1024`, `2e-3` for `2048`, `5e-3` for `4096`)

Selected rows from `final_tables.json` (all 12 `W in {6,8,10,12,14,15,16,17,18,19,20,22}` archived in `data/rrg/`):

| `W` | `N` | `w_bounce` | `theta_min` | `n_res1(0.05)/N` | `n_res1(0.005)/N` | `n_res1(0.002)/N` | `n_res1_end/N ± SE` | `res2/res1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `128` | `0.0937` | `-0.121` | `0.849` | `1.036` | `1.042` | `1.043 ± 0.002` | `1.94` |
| `6` | `512` | `0.0361` | `-0.558` | `0.833` | `1.344` | `1.396` | `1.406 ± 0.003` | `1.95` |
| `6` | `1024` | `0.0271` | `-0.809` | `0.812` | `1.485` | `1.598` | `1.628 ± 0.007` | `1.96` |
| `6` | `2048` | `0.0185` | `-1.107` | `0.817` | `1.625` | `1.830` | `1.830 ± 0.017` | `1.95` |
| `8` | `256` | `0.0397` | `-0.101` | `0.622` | `0.845` | `0.863` | `0.866 ± 0.002` | `1.95` |
| `8` | `1024` | `0.0169` | `-0.445` | `0.613` | `0.977` | `1.064` | `1.089 ± 0.007` | `1.96` |
| `8` | `2048` | `0.0105` | `-0.652` | `0.611` | `1.013` | `1.161` | `1.161 ± 0.008` | `1.97` |
| `8` | `4096` | `0.0086` | `-0.789` | `0.612` | `0.999` | — | `0.999 ± 0.005` | `1.96` |
| `10` | `512` | `0.0169` | `-0.042` | `0.481` | `0.658` | `0.692` | `0.701 ± 0.002` | `1.96` |
| `10` | `1024` | `0.0105` | `-0.164` | `0.476` | `0.670` | `0.734` | `0.753 ± 0.004` | `1.96` |
| `10` | `2048` | `0.0065` | `-0.305` | `0.481` | `0.680` | `0.769` | `0.769 ± 0.006` | `1.97` |
| `10` | `4096` | `0.0079`* | `-0.216` | `0.485` | `0.676` | — | `0.676 ± 0.005` | `1.95` |
| `14` | `128` | `0.2009` | `-0.011` | `0.321` | `0.372` | `0.377` | `0.378 ± 0.001` | `1.96` |
| `14` | `1024` | `0.2009` | `-0.038` | `0.323` | `0.394` | `0.415` | `0.425 ± 0.002` | `1.96` |
| `14` | `2048` | `0.2430` | `-0.049` | `0.327` | `0.402` | `0.423` | `0.423 ± 0.003` | `1.96` |
| `14` | `4096` | `0.2430` | `-0.043` | `0.327` | `0.398` | — | `0.398 ± 0.003` | `1.96` |
| `18` | `128` | `0.2209` | `+0.001` | `0.238` | `0.266` | `0.270` | `0.271 ± 0.001` | `1.97` |
| `18` | `2048` | `0.2209` | `-0.034` | `0.239` | `0.276` | `0.284` | `0.284 ± 0.002` | `1.96` |
| `18` | `4096` | `0.1826` | `-0.021` | `0.242` | `0.277` | — | `0.277 ± 0.003` | `1.95` |
| `22` | `128` | `0.2009` | `-0.010` | `0.186` | `0.205` | `0.207` | `0.208 ± 0.001` | `1.97` |
| `22` | `2048` | `0.2009` | `-0.064` | `0.192` | `0.212` | `0.216` | `0.216 ± 0.002` | `1.96` |
| `22` | `4096` | `0.1826` | `-0.013` | `0.192` | `0.212` | — | `0.212 ± 0.002` | `1.95` |

*`*` `N=4096, W=10` stopped at `w_stop = 5e-3`, clipping the minimum near `w_bounce`.*

- **Dense bounce scaling:** `W=6: w_bounce = 1.458 N^{-0.578}` (`N=128..2048`); `W=8: 0.855 N^{-0.564}` (`N=256..4096`); `W=10: 0.177 N^{-0.399}` (`N=512..4096`, or `~N^{-0.69}` excluding clipped `N=4096`). For `W >= 14`, the global minimum of `theta(w)` in `[0.001, 0.70]` remains stuck at the bare sparsity crossover `w_ramp ~ 0.20–0.24` (`theta_min ~ -0.02..-0.06`), showing no separated proliferation bounce up to `N = 4096`.
- **Scaling of `n_res1(0.002)/N` for `W < W_c = 18.1` (`ln n_res1` linear regression RMSE):**
  - `N = 1024`: `sqrt(-ln((18.1-W)/18.1))` gives `RMSE = 0.170` (`slope = -1.55`), vs power-law `0.237` (`slope = 0.635`), vs BKT `0.312` (`slope = -2.11`).
  - `N = 2048`: `sqrt(-ln((18.1-W)/18.1))` gives `RMSE = 0.150` (`slope = -2.00`), vs power-law `0.216` (`slope = 0.910`), vs BKT `0.280` (`slope = -3.72`).
  (Because `W = 14..17` are still dominated by `w_ramp` and `w_bounce` has only separated from `w_ramp` for `W <= 10`, we explicitly do **not** treat this as a thermodynamic universality proof on RRGs.)

---

## 5. Weakest Step, Scope, and Open Questions

- **Weakest step / unresolved core question:** For the **full nonlinear `Eq. (eqn:FullFlow)`**, `n_dec/N ~ 1/w` as `theta -> 0` restricts direct PDE/DSMC integration to `Gamma_0 ~ 1..7.7`, which is too short to distinguish `heuristic_sqrtlog`, `power_Gamma`, `std_BKT`, and `power_wc` (`AIC` spread `< 2.3`). Directly illustrating this limited lever arm, several nonlinear least-squares fits hit optimizer box bounds (`p = 10` in `power_Gamma` and `a = 20` in `std_BKT` for `LRP W=10`, and `a = 20` in `std_BKT` for `SPARSE c=0.05`). Determining the exact asymptotic law of `w_c(theta_c - theta_0)` in `Eq. (eqn:FullFlow)` requires an asymptotic/renormalization analysis or a self-similar rescaling solver covering `Gamma ~ 20..200`.
- **Secondary open points:** (a) Analytic derivation of the exact `a` / `beta` exponent in `Eq. (eqn:qlFlowPerturbed)` (without the small-`A_epsilon` truncation); (b) exact continuous `ell_c ~ w^2/W^2 -> 0` analysis of `Eq. (eqn:qlFlow)` with `P_c` retained; (c) exact RRG Jacobi at `N >= 16384` (where `w_bounce` separates from `w_ramp` for `W = 14..17`), or a distance-resolved SJA `rho_H(h, r | w)` as suggested in `2605.05445v2`.

---

## 6. Reproduce Commands

```bash
cd submission/PC-006548
g++ -O3 -fopenmp -march=native -std=c++17 -o full_sja_pde full_sja_pde.cpp
g++ -O3 -fopenmp -march=native -std=c++17 -o full_sja_dsmc full_sja_dsmc.cpp
g++ -O3 -fopenmp -march=native -std=c++17 -o rrg_jacobi rrg_jacobi.cpp
./rrg_jacobi --self_test
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1_exact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1b_exact_perturbed_pde.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 stage1d_true_transition.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 make_final_tables.py
```

Archived outputs: `stage1_results.json` (stale `perturbed_pde` key removed), `stage1b_results.json`, `stage1c_results.json` (pre-`1e-300`-fix verification only), `stage1d_results.json`, `stage1e_dl02_results.json`, `final_tables.json`, `figures/summary_PC006548.png`, `data/{pde,pde2,dsmc,rrg}/`.
