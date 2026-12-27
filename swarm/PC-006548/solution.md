# PC-006548: Critical Scaling of the Resonance-Proliferation Frequency in the Statistical Jacobi Flow

**Recommended verdict:** `partial`  
**Primary source:** C. Vanoni, D. M. Long, and A. Chandran, *Jacobi flow and statistical localization* (`arXiv:2605.05445v2`, 2026-10-20), plus the authors' companion repository `CarloVanoni/JacobiFlow` (`jacobi_RRG.py`, `plot_BoE_flow.py`, `decres_RRG_bin.py`, `plot_theta_RRG_bin.py`).  
**Note on source conventions:** `2605.05445v2` Sec. IV.A.2 writes site energies in `[-1/2, 1/2]` omitting `W`, whereas `CarloVanoni/JacobiFlow/main/jacobi_RRG.py` (`H_RRG(N, W)`) uses `Unif[-W/2, W/2]` with unit adjacency hopping, matching PC-006548. The source also has a factor-of-2 mismatch between `|eta_n| >= pi/4` (`|omega| <= 2 w_n`, Eq. `eq:res_definition`) and `|omega| < w_n` (Eq. `eqn:ResonanceProbability`, PC-006548). All codes below record both `res1` (`|omega| < w`, primary) and `res2` (`|omega| <= 2w`, cross-check); in exact RRG Jacobi, `res2 / res1 = 1.94–1.98` across all `N` and `W`. Note also the normalization convention in the CSV histograms: `rho_dec_logw_over_N = 2 * dn_over_N / lrec` counts both symmetric `±h` off-diagonal entries, whereas `rho_res1_logw_over_N = dn_res1_over_N / lrec` counts upper-triangular resonant rotations (identical log-slopes `theta`; raw cumulative `dn_over_N` and `dn_res1_over_N` are unmodified). All cumulative comparisons at a fixed cutoff `w` below use exact log-linear interpolation between histogram bin edges `[w_lo, w_hi]` (`analyze_flows.py::interp_cum`), eliminating bin-edge offsets across different histogram grids.

---

## Executive Summary

We analyze **all four levels** of the statistical Jacobi approximation (SJA) hierarchy in `2605.05445v2` and test them against exact Jacobi diagonalization on uniformly sampled simple 3-regular random regular graphs (RRGs):

1. **Heuristic ODE (`Eq. eq:Heuristic`) — proved & verified to `s = log Gamma = 200`:** For smooth `f` with `f(0) > 0`, the proliferation scale `w_c` satisfies
   $$\ln(-\ln w_c) = \sqrt{-\ln\Delta} + \frac{1}{2}\ln\sqrt{-\ln\Delta} + \frac{1}{2}\ln\!\left(\frac{2}{f(0)}\right) + O\!\left(\frac{(\ln\ln(1/\Delta))^2}{\sqrt{-\ln\Delta}}\right), \qquad \Delta = \theta_c - \theta_0 \to 0^+,$$
   independent of `f'(0)`. This **confirms** `2605.05445v2`'s leading `sqrt(-ln Delta)` scaling and distinguishes it sharply from standard BKT (`ln(-ln w_c) ~ C/sqrt(Delta)`, forward RMSE `3.1` vs `3.1e-4–1.1e-3`).
2. **Sparse flow `Eq. (eqn:qlFlow)` (`epsilon = 0`) and Appendix A — analytic error identified & numerically confirmed:** The derivation of `Eq. (eqn:gsol)` / `Eq. (eq:theta_funct1)` drops shifted saddles `gamma = G - ell_c, G - ell_s` in `Eq. (eqn:QTsubsLaplaceEps)` and relies on a non-commuting limit (`epsilon -> 0` at fixed `Gamma` gives `f(0) = -2`, whereas `Gamma -> inf` at fixed `epsilon > 0` gives `f(epsilon|Gamma) ~ -2 sqrt(2 pi / epsilon)(w/W) + O(epsilon (w/W) 2^{-1/(2 epsilon)})`). On exact `Eq. (eqn:qlFlow)` with `P_c = delta`, `theta_0 = -0.2, 0.0` blow up at finite `Gamma` (`9.70, 14.23`) rather than flowing to `theta = 1`.
3. **Perturbed functional flow `Eq. (eqn:qlFlowPerturbed)` — solved numerically without the bounded-`theta` / small-`A_epsilon` approximation:** Using an overflow-free, roundoff-free split-FFT rescaled PDE (`r = exp(-a(ell+G)) q / c`, `dl = 0.08, 0.04, 0.02`, `Gamma <= 300`), we show that `Eq. (eq:solution_functional)` and `Eq. (eqn:FunctionalCriticalwc)` **fail** both qualitatively and quantitatively: `theta_c(epsilon)` stays `O(0.23–0.59)` while `c A_epsilon` collapses `1166x`; initially positive `theta(w_0)` flows to negative values; `theta(w)` decreases for `theta_0 > theta_c`; and both `power_wc` (`Eq. eqn:FunctionalCriticalwc`) and `std_BKT` are decisively ruled out across `Gamma_c in [22, 222]` (`Delta AIC = +40..+86` for `power_wc`, `+14..+75` for `std_BKT` relative to `heuristic_sqrtlog` / `power_Gamma`).
4. **Full nonlinear `Eq. (eqn:FullFlow)` — solved by two independent codes (`full_sja_pde` + `full_sja_dsmc`), transition and `w_c(Delta)` unresolved:** Across three families (`LRP W=10` at `N = 10^8`, `SPARSE c=0.05 W=1` at `N = 10^9` with `m_0 << N`, and `LRP W=1` at `N = 10^8`), recording directly on the PDE grid (`--rec_on_grid 1`) eliminates histogram bin-beating (reducing OLS slope SE from `±0.10` to `±0.0002–0.0028`). Extending runs to `n_dec/N ≈ 100–195` (`w` down to `2e-5–3e-4`) pushes the zero-crossing boundary upward (`LRP W=10`: `theta_0 <= 0.52`; `SPARSE`: `theta_0 <= 0.35`, with `0.35` crossing at `4.19e-5`; `LRP W=1`: `theta_0 <= 0.80`, with `0.80` crossing at `4.52e-5`). Above those values (`LRP W=10`: `0.54–0.60`; `SPARSE`: `0.40`; `LRP W=1`: `0.81–0.85`), `theta(w)` stays strictly positive without crossing zero down to `w ~ 2e-5–3e-4`, yet continues to drift monotonically downward in `ln(1/w)` (and even higher-`theta_0` runs retain a small downward drift `d_3x ~ -0.006..-0.014` per factor of 3 in `w`, confirmed unchanged under grid refinement at `theta_0 = 0.70`). Because `n_dec/N ~ 1/w` near `theta -> 0` restricts direct integration to `Gamma <= 10.8` (with clean zero crossings up to `Gamma <= 10.1`), **neither a sharp transition at finite `theta_c`, nor `w_c` in the intermediate drifting range, nor the asymptotic functional form of `w_c(theta_c - theta_0)` is established.**
5. **Exact 3-regular RRG Jacobi (`N = 128..4096`, `W = 6..22`, `hit_max = 0`, `random_sign` check) vs independent-draw SJA:** Evaluated at common cutoffs via bin-edge interpolation, independent-draw SJA agrees with exact RRG early (`w >= 0.25`, `3%–8%`) and exceeds exact RRG at `w = 0.025` (`N = 1024, W = 10`: `n_dec/N = 69.54` vs `20.37` [`3.41x`], `n_res1/N = 0.926` vs `0.529` [`1.75x`]; `W = 22`: `18.93` vs `10.20` [`1.86x`], `0.246` vs `0.196` [`1.26x`]). Size scaling (`N = 512..4096` in DSMC, `N = 16384, 10^6` in beat-free PDE) shows that **a large fraction of the `W = 10, N = 1024` excess is a finite-size effect**: SJA `n_dec(0.025)/N` drops `69.54 -> 50.06 -> 37.71 -> 32.69 -> 31.45` from `N = 1024` to `10^6` while exact RRG stays near `20.37–20.49`, leaving a thermodynamic SJA excess of `1.54x` in `n_dec/N` (`1.24x` in `n_res1/N`). At `W = 22`, the SJA excess persists with `N` (`18.78–19.34` vs `10.15–10.27`, ratio `1.83–1.91x`; `1.86x` at `N = 1024` and `1.83–1.84x` at `N = 10^6` vs `N = 1024–4096`), while `rho_res1(ln w)/N` stays nearly flat (`~0.038–0.045` down to `w = 0.011`) rather than decaying like exact RRG (`0.0253 -> 0.0078`) — so the `W = 22` SJA data do **not** show runaway proliferation over the simulated range. In exact RRG Jacobi, `n_res1(w)/N` at fixed `w > w_bounce(N)` converges to an `N`-independent curve; for `W = 6, 8, 10`, `w_bounce` drifts downward (`N^{-0.58}, N^{-0.56}, N^{-0.40}` including boundary-clipped `N=4096` at `W=10`; `N=512..2048` gives `0.0169 -> 0.0105 -> 0.0065`), driving `n_res1(0.002)/N` growth with `ln N`, whereas `W = 18, 22` saturate (`0.284`, `0.216`). Over `N <= 2048`, `sqrt(-ln((18.1-W)/18.1))` gives slightly lower log-RMSE (`0.151–0.171`) than power-law (`0.216–0.238`) or BKT (`0.280–0.312`), but remains pre-asymptotic.

![Summary of Stages 1–3](figures/summary_PC006548.png)

---

## 1. Exact Asymptotics of Heuristic Flow `Eq. (eq:Heuristic)`

The heuristic ODE is `d theta / d Gamma = -f(theta) exp(-theta Gamma)` with `Gamma = -ln w` (`w_0 = 1`). Changing variables to `s = ln Gamma` and `u = theta * Gamma` gives:
$$\frac{du}{ds} = u - f(u e^{-s}) e^{2s - u}.$$
Setting `u = 2s + ln f(0) - ln(2s) + v(s)` balances the dominant terms since `du_s/ds = 2 - 1/s` and `f(0) e^{2s - u_s} = 2s`. Linearizing around the separatrix `u_s(s)` gives the variational equation `d(delta u)/ds = (u_s - 1 + O(1/s)) delta u`, so `ln(1/Delta) = int_{s_0}^{s} (u_s(t) - 1) dt = s^2 - s ln(2s) + s ln f(0) + O(ln^2 s)`, independent of `f'(0)`. Inverting for `s(L)` with `L = -ln Delta` yields `s = p_2(L) + O((ln L)^2 / sqrt(L))`, where `p_2(L) = sqrt(L) + (1/2) ln sqrt(L) + (1/2) ln(2/f(0))` (evaluated at `L(s)` along the backward separatrix below).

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

Using the rescaling `r(ell, G) = exp(-a(ell + G)) q_tilde(ell, G) / c` (`a = 1 - theta_0`) and splitting `P_s` at `ell_split = 16` eliminates both exponential overflow and float64 FFT masking of the `ell_s ~ 0.347` resonance peak by the `ell_s ~ G` small-angle peak. (`stage1c_results.json` retains a pre-`1e-300`-clamp verification, superseded by `stage1d`/`stage1e`.)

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
- `full_sja_pde.cpp`: deterministic log-grid master equation with mass- and `x^2`-conserving two-bin deposition (`max_mass_err <= 4.2e-15`, `max_frob_err <= 2.3e-13` across all production runs). To eliminate the periodic histogram bin-beating artifact that arises when an external recording ratio (`rec_ratio = 1.12`) is incommensurate with the PDE grid spacing (`exp(dl) ≈ 1.05`), the solver supports `--rec_on_grid 1`, recording each peeled chunk directly onto its exact PDE grid cell `[edges[k-1], edges[k]]`.
- `full_sja_dsmc.cpp`: zero-binning stochastic population dynamics (`M = N(N+1)/2` elements, bucketed max-heap with lazy validation; exact `E_i` evolution when `--evolve_E 1`; worst Frobenius error `1.09e-14` verified with `--check_frob 1`).

### 3.1 Verification, grid convergence, `N`-independence, and `evolve_E` (common cutoffs)

All comparisons below are evaluated at **exact common cutoffs `w`** via log-linear cumulative interpolation between bin edges (`analyze_flows.py::interp_cum`):

- **PDE grid/step convergence (`LRP W = 10, theta_0 = 0.45`, `K=360, n_eta=18, alpha=0.06` vs `K=720, n_eta=36, alpha=0.03`, `N=262144`):**
  - `w = 0.50: nd = 0.2115 / 0.2157 (+1.95%), nr1 = 0.02894 / 0.02934 (+1.36%)`
  - `w = 0.10: nd = 1.4000 / 1.3962 (-0.27%), nr1 = 0.07843 / 0.07837 (-0.08%)`
  - `w = 0.05: nd = 2.7433 / 2.7080 (-1.31%), nr1 = 0.09697 / 0.09665 (-0.33%)`
  - `w = 0.01: nd = 12.5896 / 12.5788 (-0.09%), nr1 = 0.13634 / 0.13651 (+0.13%)`
  - `w = 0.005: nd = 24.6362 / 25.0914 (+1.81%), nr1 = 0.15303 / 0.15377 (+0.48%)`
- **High-`theta_0` beat-free PDE convergence (`LRP W = 10, theta_0 = 0.70`, `K=400, n_eta=18, alpha=0.06` vs `K=600, n_eta=32, alpha=0.03`, `N=10^8`, `--rec_on_grid 1`):** `nd` agrees within `+0.26%..+1.84%` and `nr1` within `+0.12%..+0.36%` down to `w = 1e-4`; the local exponent agrees within `0.003` across `Gamma in [3.5, 9.5]` (`+0.3901 ± 0.0003` vs `+0.3869 ± 0.0002` on `[w_min, 3 w_min]`), confirming that the slow downward drift of `theta(w)` at high `theta_0` is physical rather than a grid artifact.
- **PDE vs independent DSMC (`LRP W = 10, theta_0 = 0.45`, `PDE N=262144` vs `DSMC N=2048` at exact cutoffs):** `nd` agrees to `-3.71%..+4.04%` (`w=0.50: 0.2115 vs 0.2039 [-3.71%]`, `w=0.05: 2.743 vs 2.733 [-0.37%]`, `w=0.01: 12.59 vs 12.85 [+2.06%]`, `w=0.005: 24.64 vs 25.67 [+4.04%]`); `nr1` agrees to `+5.35%..+10.25%` (`w=0.005: 0.1530 vs 0.1618 [+5.43%]`, 2 DSMC realizations).
- **Thermodynamic `N`-independence in LRP:** At `theta_0 = 0.45`, PDE `N = 16384` vs `262144` agrees within `0.011%–0.072%` (`nd`) and `0.012%–0.033%` (`nr1`), and `262144` vs `1048576` within `0.0006%–0.0012%` (`w = 0.50..0.005`). At `theta_0 = 0.50` (`--rec_on_grid 1`), `N = 10^6` vs `10^8` agrees to `<0.003%` in `nd` and `nr1` down to `w = 10^{-3}`, with `w_cross_0 = 0.001864` vs `0.001863` (`0.05%`).
- **Stationary `p_omega` vs evolving `p_E` (`LRP W=10, theta_0 = 0.40`):** In exact particle-level `DSMC (N=1024)` at common cutoffs, `evolve_E=1` shifts `nd` by `-0.42%..-2.92%` (`w = 0.50..0.005`) and `nr1` by `-2.17%..-5.93%` (`w = 0.02..0.005`). (In `PDE`, `nd` matches within `0.00%..-0.77%`, while coarse `dE = 0.0275` diffusion shifts `nr1` down by `21%–29%` for `w <= 0.02`; we rely on exact DSMC for the `evolve_E` bound.)

### 3.2 Beat-free `theta(w)` trajectories and why the full-flow transition remains unresolved

Recording directly on the PDE grid (`--rec_on_grid 1`) removes the period-3 bin-beating sawtooth that previously inflated OLS slope SEs to `±0.05–0.11` and created spurious zero crossings on positive-slope curves (`LRP W=10: 0.54, 0.55, 0.57`; `SPARSE: 0.35` at `w = 0.041`; `LRP W=1: 0.80, 0.81` at `w = 2.4e-3, 4.4e-4`). All three families below were evolved up to `n_dec/N ≈ 100–195` (`w_min = 2e-5..1.6e-2`), with OLS tail slopes extracted on `[w_min, 3 w_min]` and drift `d_3x` measured as the change in `theta` from `[3 w_min, 9 w_min]` to `[w_min, 3 w_min]` (`|theta_dec - theta_res1| <= 0.0014` across all rows and `<= 0.0007` across the displayed rows, matching the exact `O(w/W)` triangular-distribution correction; full rows in `final_tables.json`):

| Family | `theta_0` | `w_min` | `n_dec/N` | `n_res1/N` | `w_cross_0` | `theta_tail ± SE` | `d_3x` | `theta_last` | Status over simulated `w` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `LRP W=10` | `0.40` | `4.2e-3` | `42.8` | `0.1974` | `4.50e-2` | `-0.1166 ± 0.0020` | `-0.0713` | `-0.1473` | crossed zero (negative) |
| `LRP W=10` | `0.45` | `1.3e-3` | `102.4` | `0.1891` | `1.36e-2` | `-0.0948 ± 0.0016` | `-0.0572` | `-0.1217` | crossed zero (negative) |
| `LRP W=10` | `0.48` | `9.8e-4` | `103.7` | `0.1667` | `4.86e-3` | `-0.0480 ± 0.0016` | `-0.0501` | `-0.0707` | crossed zero (negative) |
| `LRP W=10` | `0.50` | `8.1e-4` | `102.1` | `0.1520` | `1.86e-3` | `-0.0132 ± 0.0013` | `-0.0452` | `-0.0344` | crossed zero (negative) |
| `LRP W=10` | `0.52` | `3.4e-4` | `191.3` | `0.1463` | `5.62e-4` | `+0.0003 ± 0.0013` | `-0.0405` | `-0.0179` | crossed zero (negative) |
| `LRP W=10` | `0.54` | `3.0e-4` | `161.0` | `0.1299` | `—` | `+0.0462 ± 0.0011` | `-0.0352` | `+0.0304` | unresolved (drifting down) |
| `LRP W=10` | `0.55` | `4.3e-4` | `103.1` | `0.1194` | `—` | `+0.0815 ± 0.0009` | `-0.0321` | `+0.0690` | unresolved (drifting down) |
| `LRP W=10` | `0.57` | `3.2e-4` | `102.9` | `0.1077` | `—` | `+0.1205 ± 0.0009` | `-0.0280` | `+0.1087` | unresolved (drifting down) |
| `LRP W=10` | `0.60` | `2.0e-4` | `101.5` | `0.0916` | `—` | `+0.1812 ± 0.0006` | `-0.0222` | `+0.1626` | unresolved (drifting down) |
| `LRP W=10` | `0.65` | `6.7e-5` | `104.0` | `0.0692` | `—` | `+0.2822 ± 0.0004` | `-0.0136` | `+0.2773` | positive, slow drift |
| `LRP W=10` | `0.70` | `5.2e-5` | `51.9` | `0.0512` | `—` | `+0.3901 ± 0.0003` | `-0.0097` | `+0.3848` | positive, slow drift |
| `LRP W=10` | `0.75` | `5.2e-5` | `21.8` | `0.0376` | `—` | `+0.4948 ± 0.0002` | `-0.0074` | `+0.4927` | positive, slow drift |
| `SPARSE c=0.05` | `0.25` | `3.0e-4` | `44.7` | `0.2175` | `4.50e-3` | `-0.1037 ± 0.0015` | `-0.0538` | `-0.1270` | crossed zero (negative) |
| `SPARSE c=0.05` | `0.28` | `1.1e-4` | `102.8` | `0.2156` | `1.72e-3` | `-0.0921 ± 0.0014` | `-0.0450` | `-0.1139` | crossed zero (negative) |
| `SPARSE c=0.05` | `0.30` | `9.0e-5` | `102.6` | `0.2003` | `7.88e-4` | `-0.0600 ± 0.0013` | `-0.0407` | `-0.0779` | crossed zero (negative) |
| `SPARSE c=0.05` | `0.32` | `7.4e-5` | `101.1` | `0.1859` | `2.87e-4` | `-0.0259 ± 0.0010` | `-0.0364` | `-0.0406` | crossed zero (negative) |
| `SPARSE c=0.05` | `0.35` | `3.2e-5` | `161.7` | `0.1714` | `4.19e-5` | `+0.0131 ± 0.0010` | `-0.0307` | `-0.0009` | crossed zero at end of run |
| `SPARSE c=0.05` | `0.40` | `2.6e-5` | `103.5` | `0.1393` | `—` | `+0.1147 ± 0.0007` | `-0.0203` | `+0.1038` | unresolved (drifting down) |
| `SPARSE c=0.05` | `0.45` | `2.1e-5` | `68.2` | `0.1164` | `—` | `+0.2080 ± 0.0003` | `-0.0132` | `+0.2010` | positive, slow drift |
| `SPARSE c=0.05` | `0.50` | `2.1e-5` | `37.4` | `0.0992` | `—` | `+0.2950 ± 0.0002` | `-0.0088` | `+0.2908` | positive, slow drift |
| `LRP W=1` | `0.75` | `7.4e-4` | `41.9` | `0.5039` | `7.62e-3` | `-0.1672 ± 0.0028` | `-0.1017` | `-0.2066` | crossed zero (negative) |
| `LRP W=1` | `0.77` | `2.1e-4` | `101.5` | `0.4565` | `2.65e-3` | `-0.1520 ± 0.0021` | `-0.0821` | `-0.1735` | crossed zero (negative) |
| `LRP W=1` | `0.79` | `1.0e-4` | `102.8` | `0.3633` | `3.54e-4` | `-0.0350 ± 0.0019` | `-0.0593` | `-0.0607` | crossed zero (negative) |
| `LRP W=1` | `0.80` | `4.1e-5` | `163.1` | `0.3281` | `4.52e-5` | `+0.0161 ± 0.0013` | `-0.0460` | `-0.0046` | crossed zero at end of run |
| `LRP W=1` | `0.81` | `4.1e-5` | `99.4` | `0.2848` | `—` | `+0.1111 ± 0.0010` | `-0.0360` | `+0.0950` | unresolved (drifting down) |
| `LRP W=1` | `0.83` | `2.2e-5` | `59.4` | `0.2224` | `—` | `+0.2688 ± 0.0006` | `-0.0219` | `+0.2623` | unresolved (drifting down) |
| `LRP W=1` | `0.85` | `2.2e-5` | `23.1` | `0.1758` | `—` | `+0.4154 ± 0.0004` | `-0.0153` | `+0.4109` | unresolved (drifting down) |
| `LRP W=1` | `0.87` | `2.1e-5` | `10.0` | `0.1393` | `—` | `+0.5397 ± 0.0004` | `-0.0109` | `+0.5373` | positive, slow drift |
| `LRP W=1` | `0.90` | `2.2e-5` | `3.1` | `0.0963` | `—` | `+0.6930 ± 0.0004` | `-0.0062` | `+0.6896` | positive, slow drift |

**Key conclusions for `Eq. (eqn:FullFlow)` (aligned with the limits in the issue):**
1. **Cutoff-dependent crossing boundary and clean lower-`theta_0` crossings:** For `LRP W=10` (`theta_0 <= 0.52`), `SPARSE c=0.05` (`theta_0 <= 0.35`), and `LRP W=1` (`theta_0 <= 0.80`), `theta(w)` crosses zero cleanly at finite, `N`-independent `w_cross_0` (verified to `0.05%` between `N = 10^6` and `10^8` at `LRP W=10, theta_0 = 0.50`). Notably, extending runs from `n_dec/N ≈ 70–105` to `160–195` pushed `LRP W=10` `0.52` (`w_0 = 5.62e-4`, `theta_last = -0.0179`), `SPARSE` `0.35` (`w_0 = 4.19e-5`, `theta_last = -0.0009`), and `LRP W=1` `0.80` (`w_0 = 4.52e-5`, `theta_last = -0.0046`) across zero—all three of which had previously appeared localized at shallower cutoffs (with OLS `[w_min, 3 w_min]` averages still near zero because the crossing occurs near `w_min`).
2. **Unresolved transition and `w_c` in the intermediate range:** Above these values (`LRP W=10`: `theta_0 = 0.54–0.60`, where extending `0.54` to `n_dec/N = 161` lowers `theta_last` further from `+0.047` to `+0.030` with undiminished drift `d_3x = -0.0352`; `SPARSE`: `0.40`; `LRP W=1`: `0.81–0.85`), `theta(w)` does **not** cross zero within the simulated `w` range, **nor** does it reach a flat fixed-point plateau (`d_3x = -0.015..-0.036` per factor of `3` in `w`), and even the highest-`theta_0` runs retain a small downward drift (`d_3x = -0.006..-0.014`, confirmed grid-converged at `theta_0 = 0.70`). Because `rho_dec(w) ~ w^{-2}` near `theta -> 0` forces `n_dec/N ~ 1/w`, direct evolution is limited to `Gamma <= 10.8` (`n/N ~ 100–195`, with clean zero crossings up to `Gamma <= 10.1`), which cannot distinguish an eventual zero crossing at much smaller `w` from slow convergence to a positive `theta* > 0`.
3. **Unresolved critical law `w_c(Delta)`:** Fitting the clean `w_cross_0` points over `Gamma in [1.0, 10.1]` yields mutually incompatible `theta_c` estimates across the four candidate laws (`LRP W=10, n=9`: `power_wc` fits `theta_c = 0.532` [`RMSE 0.066`], `heuristic_sqrtlog` `0.613` [`0.021`], `power_Gamma` `0.720` [`0.012`], `std_BKT` `0.885` [`0.010`]; `SPARSE, n=7`: `power_wc` `0.417` [`RMSE 0.099`], while the other three push `theta_c > 1.0` and hit box bounds; `LRP W=1` has only `n=4` crossings). Thus **neither a sharp transition at finite `theta_c` nor the asymptotic critical law of `w_c(theta_c - theta_0)` is established for `Eq. (eqn:FullFlow)`.**

---

## 4. Exact 3-Regular RRG Jacobi (`N = 128..4096`) and Comparison to SJA

`rrg_jacobi.cpp` samples exact simple 3-regular graphs uniformly (configuration model with rejection), eliminates unused `Umat`/`Gmat` updates, uses Golub–Van Loan stable Givens rotations, and passes `--self_test` (`N=32`: Frobenius error `2.96e-16`, eigenvalue diff vs NumPy `1.15e-14`, degree `[3]`). All production runs finished with `hit_max = 0`. A `--random_sign` gauge sanity check at `N=512` (200 realizations, evaluated at exact common cutoffs `w = 0.50..0.002`) matched `+1` hopping in `n_res1/N` to `-0.23%..+0.95%` (`W=14`) and `-0.39%..+0.26%` (`W=18`), confirming negligible short-loop sign effects.

### 4.1 SJA vs Exact RRG Jacobi at common cutoffs, size dependence, and `W = 22` behavior

**Table 4.1 — Independent-draw SJA (`full_sja_dsmc --mode rrg`) vs exact `rrg_jacobi` at `N = 1024`, interpolated to exact common cutoffs `w`:**

| `W` | `w = 0.25`: `n_dec` (DSMC / Exact) | `w = 0.10`: `n_dec` / `n_res1` | `w = 0.05`: `n_dec` / `n_res1` | `w = 0.025`: `n_dec` / `n_res1` |
|---:|---:|---:|---:|---:|
| `10` | `2.73 / 2.85` (`0.96x`) | `6.95 / 6.21` \| `0.447 / 0.416` | `16.80 / 11.22` \| `0.581 / 0.473` | **`69.54 / 20.37` (`3.41x`)** \| **`0.926 / 0.529` (`1.75x`)** |
| `14` | `2.68 / 2.60` (`1.03x`) | `6.17 / 5.26` \| `0.325 / 0.290` | `13.03 / 9.08` \| `0.402 / 0.322` | **`32.91 / 15.08` (`2.18x`)** \| **`0.498 / 0.348` (`1.43x`)** |
| `18` | `2.58 / 2.42` (`1.07x`) | `5.57 / 4.58` \| `0.232 / 0.217` | `11.12 / 7.68` \| `0.288 / 0.238` | **`23.81 / 12.07` (`1.97x`)** \| **`0.341 / 0.252` (`1.35x`)** |
| `22` | `2.48 / 2.29` (`1.08x`) | `5.04 / 4.09` \| `0.176 / 0.172` | `9.56 / 6.70` \| `0.212 / 0.187` | **`18.93 / 10.20` (`1.86x`)** \| **`0.246 / 0.196` (`1.26x`)** |

**Table 4.2 — Finite-size dependence of the SJA excess at exact cutoff `w = 0.025` (`W = 10` and `W = 22`):**

| Method & `N` | `W = 10`: `n_dec(0.025)/N` | `W = 10`: `n_res1(0.025)/N` | `W = 22`: `n_dec(0.025)/N` | `W = 22`: `n_res1(0.025)/N` |
|---|---:|---:|---:|---:|
| SJA-DSMC `N = 512` (`6` real.) | `66.25` | `0.941` | `19.34` | `0.252` |
| SJA-DSMC `N = 1024` (`2` real.) | `69.54` | `0.926` | `18.93` | `0.246` |
| SJA-DSMC `N = 2048` (`6` real.) | `50.06` | `0.783` | `19.22` | `0.247` |
| SJA-DSMC `N = 4096` (`3` real.) | `37.71` | `0.707` | `18.99` | `0.248` |
| SJA-PDE `N = 16384` (beat-free) | `32.69` | `0.671` | `18.80` | `0.246` |
| SJA-PDE `N = 10^6` (beat-free) | `31.45` | `0.662` | `18.78` | `0.246` |
| Exact RRG `N = 512..4096` | `20.37–20.49` | `0.529–0.536` | `10.15–10.27` | `0.196–0.200` |

**Interpretation and limits of the SJA excess:**
- **Finite-size effect at `W = 10`:** A large part of the `N = 1024, W = 10` excess (`69.54` vs `20.37`, `3.41x`) is a finite-size effect: SJA enters its dense crossover (`w_bounce(N)`) at larger `w` than exact RRG, so at `w = 0.025` the SJA count drops steadily with `N` (`69.54 -> 50.06 -> 37.71 -> 32.69 -> 31.45` from `N = 1024` to `10^6`) while exact RRG remains flat near `20.4`. In the large-`N` (`N = 10^6`) limit at `w = 0.025`, independent-draw SJA still exceeds exact RRG (compared against exact RRG `N = 4096`), but by a much smaller factor: **`1.54x` in `n_dec/N` (`31.45` vs `20.39`) and `1.24x` in `n_res1/N` (`0.662` vs `0.536`)** (similarly, SJA-PDE `N = 10^6` vs exact RRG `N = 4096` gives `27.61` vs `15.18` [`1.82x`] at `W = 14` and `22.78` vs `12.15` [`1.88x`] at `W = 18`).
- **Persistent excess without runaway growth at `W = 22`:** At `W = 22`, the SJA excess is `N`-independent (`18.78–19.34` vs `10.15–10.27`, ratio `1.83–1.91x` in `n_dec/N` [`1.86x` at `N = 1024`, `1.83–1.84x` at `N = 10^6` vs `N = 1024–4096`] and matched-`N`/large-`N` ratios `1.23–1.28x` in `n_res1/N`). However, evaluating the interval-averaged logarithmic resonance density `rho_res1(ln w)/N = [n_res1(w_lo) - n_res1(w_hi)] / [N ln(w_hi/w_lo)]` across `[0.15,0.30], [0.07,0.15], [0.035,0.07], [0.02,0.035], [0.015,0.02], [0.011,0.015]` shows:
  - Exact RRG (`N = 1024`): decays by more than `3x`, `0.0253 -> 0.0227 -> 0.0164 -> 0.0113 -> 0.0101 -> 0.0078`.
  - SJA-DSMC (`N = 1024..4096`): stays roughly flat around `0.035–0.053` across the six intervals (`N = 2048`: `0.0386 -> 0.0416 -> 0.0446 -> 0.0417 -> 0.0416 -> 0.0530`; `N = 4096`, stopping at `[0.015, 0.02]`: `0.0396 -> 0.0392 -> 0.0429 -> 0.0436 -> 0.0439`).
  - Beat-free SJA-PDE (`N = 10^6`, `K = 360` / `K = 600`): `0.0378 -> 0.0400 -> 0.0416 -> 0.0420 -> 0.0436 -> 0.0453` (`K = 600`, stopping at `[0.015, 0.02]`: `0.0381 -> 0.0404 -> 0.0422 -> 0.0428 -> 0.0445`).
  Thus, destroying locally tree-like graph correlations keeps SJA `rho_res1(ln w)/N` roughly flat at `W = 22` instead of decaying like exact RRG, producing the persistent cumulative excess (`1.83–1.91x` across `N = 512..10^6`, `1.83–1.86x` for `N >= 1024`), **but the data over `w >= 0.011` do not show runaway proliferation at `W = 22`** (clear decay in SJA-PDE `N = 10^6` over `[0.15, 0.30]` to `[0.011, 0.015]` appears at `W = 30` [`0.0213 -> 0.0218 -> 0.0181`] and `W = 45` [`0.0097 -> 0.0056`]).

### 4.2 Exact RRG Jacobi finite-size scaling (`N = 128..4096`, `w_stop = 1e-3` for `N<=1024`, `2e-3` for `2048`, `5e-3` for `4096`)

Selected rows from `final_tables.json` (fixed-`w` cumulative columns interpolated to exact `w = 0.05, 0.005, 0.002`; all 12 `W in {6,8,10,12,14,15,16,17,18,19,20,22}` archived in `data/rrg/`):

| `W` | `N` | `w_bounce` | `theta_min` | `n_res1(0.05)/N` | `n_res1(0.005)/N` | `n_res1(0.002)/N` | `n_res1_end/N ± SE` | `res2/res1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `128` | `0.0937` | `-0.121` | `0.841` | `1.036` | `1.042` | `1.043 ± 0.002` | `1.94` |
| `6` | `512` | `0.0361` | `-0.558` | `0.824` | `1.341` | `1.394` | `1.406 ± 0.003` | `1.95` |
| `6` | `1024` | `0.0271` | `-0.809` | `0.804` | `1.480` | `1.594` | `1.628 ± 0.007` | `1.96` |
| `6` | `2048` | `0.0185` | `-1.107` | `0.809` | `1.617` | `1.827` | `1.830 ± 0.017` | `1.95` |
| `8` | `256` | `0.0397` | `-0.101` | `0.617` | `0.845` | `0.862` | `0.866 ± 0.002` | `1.95` |
| `8` | `1024` | `0.0169` | `-0.445` | `0.608` | `0.974` | `1.061` | `1.089 ± 0.007` | `1.96` |
| `8` | `2048` | `0.0105` | `-0.652` | `0.606` | `1.008` | `1.159` | `1.161 ± 0.008` | `1.97` |
| `8` | `4096` | `0.0086` | `-0.789` | `0.608` | `0.995` | `—` | `0.999 ± 0.005` | `1.96` |
| `10` | `512` | `0.0169` | `-0.042` | `0.477` | `0.657` | `0.691` | `0.701 ± 0.002` | `1.96` |
| `10` | `1024` | `0.0105` | `-0.164` | `0.473` | `0.668` | `0.732` | `0.753 ± 0.004` | `1.96` |
| `10` | `2048` | `0.0065` | `-0.305` | `0.478` | `0.678` | `0.767` | `0.769 ± 0.006` | `1.97` |
| `10` | `4096` | `0.0079`* | `-0.216` | `0.482` | `0.674` | `—` | `0.676 ± 0.005` | `1.95` |
| `14` | `128` | `0.2009` | `-0.011` | `0.319` | `0.372` | `0.377` | `0.378 ± 0.001` | `1.96` |
| `14` | `1024` | `0.2009` | `-0.038` | `0.322` | `0.394` | `0.414` | `0.425 ± 0.002` | `1.96` |
| `14` | `2048` | `0.2430` | `-0.049` | `0.325` | `0.401` | `0.423` | `0.423 ± 0.003` | `1.96` |
| `14` | `4096` | `0.2430` | `-0.043` | `0.325` | `0.398` | `—` | `0.398 ± 0.003` | `1.96` |
| `18` | `128` | `0.2209` | `+0.001` | `0.237` | `0.266` | `0.270` | `0.271 ± 0.001` | `1.97` |
| `18` | `2048` | `0.2209` | `-0.034` | `0.239` | `0.276` | `0.284` | `0.284 ± 0.002` | `1.96` |
| `18` | `4096` | `0.1826` | `-0.021` | `0.241` | `0.277` | `—` | `0.277 ± 0.003` | `1.95` |
| `22` | `128` | `0.2009` | `-0.010` | `0.185` | `0.205` | `0.207` | `0.208 ± 0.001` | `1.97` |
| `22` | `2048` | `0.2009` | `-0.064` | `0.191` | `0.212` | `0.216` | `0.216 ± 0.002` | `1.96` |
| `22` | `4096` | `0.1826` | `-0.013` | `0.191` | `0.212` | `—` | `0.212 ± 0.002` | `1.95` |

*`*` `N=4096, W=10` stopped at `w_stop = 5e-3`, clipping the minimum near `w_bounce`.*

- **Dense bounce scaling:** `W=6: w_bounce = 1.458 N^{-0.578}` (`N=128..2048`); `W=8: 0.855 N^{-0.564}` (`N=256..4096`); `W=10: 0.177 N^{-0.399}` (`N=512..4096`, or `~N^{-0.69}` excluding clipped `N=4096`). For `W >= 14`, the global minimum of `theta(w)` in `[0.001, 0.70]` remains stuck at the bare sparsity crossover `w_ramp ~ 0.20–0.24` (`theta_min ~ -0.02..-0.06`), showing no separated proliferation bounce up to `N = 4096`.
- **Scaling of `n_res1(0.002)/N` for `W < W_c = 18.1` (`ln n_res1` linear regression RMSE):**
  - `N = 1024`: `sqrt(-ln((18.1-W)/18.1))` gives `RMSE = 0.171` (`slope = -1.55`), vs power-law `0.238` (`slope = 0.634`), vs BKT `0.312` (`slope = -2.11`).
  - `N = 2048`: `sqrt(-ln((18.1-W)/18.1))` gives `RMSE = 0.151` (`slope = -2.00`), vs power-law `0.216` (`slope = 0.909`), vs BKT `0.280` (`slope = -3.71`).
  (Because `W = 14..17` are still dominated by `w_ramp` and `w_bounce` has only separated from `w_ramp` for `W <= 10`, we explicitly do **not** treat this as a thermodynamic universality test on RRGs.)

---

## 5. Weakest Step, Scope, and Open Questions

- **Weakest step / unresolved core question:** For the **full nonlinear `Eq. (eqn:FullFlow)`**, `n_dec/N ~ 1/w` as `theta -> 0` restricts direct PDE/DSMC integration to `Gamma <= 10.8` (`n_dec/N ~ 100–195`, with clean zero crossings up to `Gamma <= 10.1`). Even after eliminating histogram bin-beating (`--rec_on_grid 1`), extending runs from `n_dec/N ~ 70–105` to `160–195` moves the zero-crossing boundary upward (`LRP W=10: 0.52`, `SPARSE: 0.35`, `LRP W=1: 0.80`), while higher values (`LRP W=10: 0.54–0.60`, `SPARSE: 0.40`, `LRP W=1: 0.81–0.85`) continue to drift monotonically downward without crossing zero or plateauing, and the highest-`theta_0` runs still retain a small grid-converged downward drift (`-0.006..-0.014` per factor of 3 in `w`). Thus neither a sharp transition at finite `theta_c`, nor `w_c` in the intermediate range, nor the asymptotic critical law `w_c(theta_c - theta_0)` is established over the accessible `w` range (the four candidate fits over `Gamma <= 10.1` yield mutually incompatible `theta_c` estimates and hit box bounds for `SPARSE`). Resolving `Eq. (eqn:FullFlow)` asymptotically requires an analytic renormalization analysis or a self-similar rescaling solver reaching `Gamma ~ 20..200`.
- **Secondary open points:** (a) Analytic derivation of the exact `a` / `beta` exponent in `Eq. (eqn:qlFlowPerturbed)` (without the small-`A_epsilon` truncation); (b) exact continuous `ell_c ~ w^2/W^2 -> 0` analysis of `Eq. (eqn:qlFlow)` with `P_c` retained; (c) exact RRG Jacobi at `N >= 16384` (where `w_bounce` separates from `w_ramp` for `W = 14..17`), or a distance-resolved SJA `rho_H(h, r | w)` as suggested in `2605.05445v2`.

---

## 6. Reproduce Commands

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

Archived outputs: `stage1_results.json`, `stage1b_results.json`, `stage1c_results.json` (pre-`1e-300`-fix verification only), `stage1d_results.json`, `stage1e_dl02_results.json`, `final_tables.json`, `figures/summary_PC006548.png`, `data/{pde,pde2,dsmc,rrg}/` (including beat-free `--rec_on_grid 1` PDE sweeps `grid_*`, `pde_rrg_N16384_*`, `pde_rrg_N1e6_*`, and RRG DSMC `N = 512..4096`).
