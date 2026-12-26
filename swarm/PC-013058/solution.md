# PC-013058: Host-Population and Dust Bias When Transferring the Type Ia Supernova Calibration

## Executive Summary

We reanalyze the public **Pantheon+SH0ES** release (`N = 77` calibrator light-curve rows across `42` unique physical SNe Ia in `37` Cepheid hosts, plus `N = 277` SH0ES Hubble-flow rows across `238` unique SNe Ia at `0.0234 <= z_HD <= 0.1490`), the full `1701×1701` `STAT+SYS` and systematic-grouping covariance matrices, the full non-calibrator Pantheon+ sample (`N = 1309` deduplicated SNe Ia at `z_HD > 0.023`), and the exact **Riess et al. (2022, R22) Table 6** Cepheid-only host distances and errors (`mu_host`, `sigma_host`, matching `CEPH_DIST` to `<= 0.0017 mag` across all `37` hosts).

Key quantitative findings (all scoped strictly to the Pantheon+SH0ES dataset, SALT2 parameterization, and global stellar mass / bimodal stretch proxies):

1. **Large host-mass disparity, smaller GLS-weighted disparity:** Calibrators sit in much more massive hosts than SH0ES HF SNe (`<log M*> = 10.240` vs. `9.629`, `Δ = +0.612 dex`, `KS = 0.303`, `p = 2.20e-3`; `f_HM = 0.667` vs. `0.475` deduplicated, `Δf_HM = +0.192`). Under the full `STAT+SYS` GLS weights used to infer `H0`, the effective high-mass fraction contrast is cut in half (`f_HM,cal,gls = 0.6723` vs. `f_HM,hf,gls = 0.5873`, `Δf_HM,gls = +0.0850`) and the GLS-weighted color means match identically (`<c>_cal,gls = <c>_hf,gls = -0.0428`), cutting the dust-extinction contrast `Δ<E>` by `13×` (`+0.00878` unweighted → `+0.00067` GLS-weighted).
2. **Host-mass step in Pantheon+ is predominantly dust-law variation, not intrinsic luminosity:** Fitting an exact errors-in-variables hierarchical intrinsic+dust model (`M1a`, `N = 1309`, `N_q = 64` Gauss-Hermite, analytic `erfcx` ExGaussian convolution, `4×24k` Hessian-preconditioned MCMC) overwhelmingly rejects a single population (`ΔAIC = +228.60`, `Δ2lnL = 246.60`, `p = 5.21e-48`). Within the host-mass split:
   - **`M1a` (full, `k = 20`)**: `R_B,LM = 3.33 ± 0.25`, `R_B,HM = 2.77 ± 0.14` (`ΔR_B = +0.55 ± 0.24`, `P(ΔR_B > 0) = 0.9862`), `ΔM_B (HM − LM) = -0.0174 ± 0.0145 mag` (`P(ΔM_B < 0) = 0.8912`), `tau_LM = 0.0591 ± 0.0056`, `tau_HM = 0.0761 ± 0.0059`, `beta_int = 3.34 ± 0.42`, `alpha = 0.153 ± 0.005`. Of the observed raw Pantheon+ Tripp host-mass step (`-0.0537 mag`), `M1a` predicts `-0.0538 mag = -0.0188` intrinsic luminosity (`35%`) + `+0.0036` stretch + `+0.0003` intrinsic color + **`-0.0389` dust (`72%`: `-0.0381` from `ΔR_B`, `-0.0008` from `ΔE`)**.
   - **`M1b` (dust-only, `ΔM_B ≡ 0, Δc_int ≡ 0`, `k = 18`)**: **best model by AIC/BIC** (`ΔAIC = -2.45`, `ΔBIC = -12.80` vs. `M1a`; `Δ2lnL = 1.55`, `p = 0.461`), with `ΔR_B = +0.810` MLE (`+0.821 ± 0.141` in `4×12k` MCMC, `results_followup.json`).
   - **`M1c` (intrinsic-only, `ΔR_B ≡ 0, Δσ_R ≡ 0`, `k = 18`)**: **strongly disfavored** relative to `M1a` (`ΔAIC = +9.03`, `Δ2lnL = 13.03`, `p = 0.00148`), with `ΔM_B = -0.0484 mag` MLE (`-0.0466 ± 0.0090 mag` in `4×12k` MCMC, `results_followup.json`).
   - **`M1d` (`σ_R ≡ 0`, `k = 18`)**: disfavored by `ΔAIC = +25.18` (`Δ2lnL = 29.19`, `p = 4.60e-7`), collapsing `beta_int` from `3.34` to `1.95`.
   - Note the explicit empirical tension with volume-limited ZTF DR2 BayeSN (`arXiv:2605.06799`, Ginolin et al. 2026), which reports a much larger intrinsic step (`ΔM_0^HM − ΔM_0^LM = -0.103 ± 0.018 mag`, `5.6σ`) and small `ΔE(R_V) = +0.146 ± 0.139` (`1.0σ`).
3. **Explicit decomposition of the calibrator-minus-HF standardized magnitude offset (`ΔM_std^(cal−HF)`) and propagation to `H0`:**
   Relative to Pantheon+'s raw Tripp standardization (`alpha_T = 0.14753, beta_T = 3.09222`, `S0_fixedT: H0 = 73.869 km/s/Mpc`), the host-mass dust+intrinsic offset is small in both unweighted and full-covariance GLS transfer:
   - **Unweighted (`M1a`, `4×24k` total variance):** `ΔM_unwt = -0.0098 ± 0.0018 mag = -0.0028 ± 0.0026` intrinsic (`-0.0033` mass-lum, `+0.0007` stretch, `-0.0003` int-color at MLE) **`- 0.0070 ± 0.0023` dust** (`-0.0068` `ΔR_B`, `-0.0003` `ΔE` at MLE), corresponding to `+0.33 km/s/Mpc`.
   - **Full `STAT+SYS` GLS-weighted (`M1a`, exact sign identity verified to `<1e-10`):** **`ΔM_gls = -0.0015 ± 0.0013 mag`** = `-0.0005 ± 0.0015` intrinsic (`-0.0016` mass-lum, `+0.0012` stretch, `-0.0002` int-color at MLE) **`- 0.0010 ± 0.0004` dust** (`-0.0010` `ΔR_B`, `-0.00003` `ΔE`), yielding **`H0 = 73.920 ± 1.054 (data) ± 0.043 (dust-model) = 73.920 ± 1.055 km/s/Mpc`** (`5.58σ` above `67.4 ± 0.5`).
   - Across `M1a` (`73.920`), `M1b` (`73.886`), `M1c` (`73.962`), `M1d` (`73.881`), mass thresholds `M0 ∈ [9.5, 10.5]` (`73.923–74.079`), `Om ∈ [0.30, 0.36]` (`73.912–73.929`), `|c|<0.15` truncation (`73.922`), low-`z` training (`73.947`), SH0ES-HF-only training (`74.008`), IVW dedup (`73.924`), diagonal `C_obs` (`73.921`), and allowing free calibrator `(R_B, tau_E)` (`73.864`), the total model spread is **`0.21 km/s/Mpc`** (`~0.2σ`).
   - **Selection/biasCor term (`S0_fixedT → S2`):** Pantheon+'s embedded `biasCor_m_b` shifts `m_b_corr` by exactly `-Δ(biasCor)_gls = -0.00986 mag` (`73.869 → 73.534 ± 1.048 km/s/Mpc`, `-0.335 km/s/Mpc`, verified to `1.3e-5 mag`).
   - **Photometric calibration / survey-composition term:** Restricting to the `9` common surveys (`n_cal = 66, n_hf = 209`) shifts `S2` by **`-0.574 km/s/Mpc`** to `H0 = 72.960 ± 1.091` (`4.63σ` vs. `67.4 ± 0.5`). Using `sys_CALIB.cov` vs. `STATONLY` shifts `H0` by `+0.329 km/s/Mpc` (`73.376 → 73.705`).
   - **Residual unattributed calibrator-minus-HF offset (`M3`, exact R22 Table 6 host errors):** **`ΔM_resid = +0.0166 ± 0.0210 mag` (`+0.79σ`, `Δ2lnL = 0.63`)** on all `42` unique SNe (`+0.0146 ± 0.0214 mag`, `+0.68σ`, `Δ2lnL = 0.46` with `|c|<0.15` truncation; `+0.0180 ± 0.0217 mag`, `+0.83σ` also dropping `2021pit`) — **fully compatible with zero**!
   - **Independent `M_B`-marginalized joint hierarchical cross-check (`37` R22 hosts, `4` multi-SN hosts integrated via `GH16`, zero plug-in GLS):** `H0 = 73.832 ± 0.783` (all `42` SNe) and `73.739 ± 0.791` (`|c|<0.15`, `41` SNe).
4. **Reconciliation of Wojtak & Hjorth (2022, 2025) lower `H0` (`70.59–71.45 km/s/Mpc`) and steep `R_B^cal ≈ 4.3–4.9`:**
   - **Two-population stretch mixture (`M2`, exact R22 Table 6 host errors):** Fixing `f_o,cal ≡ 0` (all calibrators assumed young/high-stretch, as in `arXiv:2506.22150`) reproduces low `H0` (**`71.913 ± 1.025`** GLS on full Pantheon+, `71.77` hierarchical profile; `72.840 ± 1.038` on SH0ES HF). However, **relaxing `f_o,cal` rejects `f_o,cal ≡ 0` at `Δ2lnL = +14.51` (`3.8σ`, two-sided `χ²_1` `p = 1.39e-4`; one-sided boundary `p` is smaller)** jointly (`f_o,cal = 0.760` MLE; profile peak `f_o,cal = 0.8–0.9`, `Δ2lnL = +15.32` even with a separate free `X_1,cal`, and `+93.8` if HF stretch priors are enforced!), pushing `H0` back up to **`74.147 ± 1.057 km/s/Mpc`** (`+2.23 km/s/Mpc` shift, `χ²` drops `283.2 → 266.2` on `C_tot`).
   - **Steep `R_B^cal ≈ 4.2–4.9`:** With exact R22 host errors, `σ_M = σ_R = 0`, `beta_int = 2.8`, and free `alpha`, we reproduce `R_B^cal = 4.17 ± 0.28` (`|c|<0.15`, `n=41`) and `4.29 ± 0.28` (`x1 > -0.8`, `n=36`, `alpha = 0.191`). Adding HF-like scatter `(σ_M = 0.06, σ_R = 0.7)` improves the calibrator likelihood by **`Δ2lnL = +5.62 to +5.88`** and drops `R_B^cal` by `~0.9` to `3.29–3.41 ± 0.34` (and `2.85–3.02 ± 0.30` at `M1a`'s `alpha = 0.153, beta_int = 3.33`). Crucially, splitting calibrators at `x1 = 0` shows the steep slope resides in the **low-stretch (`x1 < 0`, `n=21`) calibrators** (`R_B = 4.96 ± 0.46` at `beta=2.8`, `3.95 ± 0.44` at `beta=3.33`), **not** the high-stretch (`x1 >= 0`, `n=20`) calibrators (`R_B = 2.74 ± 0.38` / `2.46 ± 0.43`).

---

## 1. Data Integrity Audit and Exact Baseline Reproduction

Data sources (public `PantheonPlusSH0ES/DataRelease` and `arXiv:2112.04510` Table 6):
- `submission/PC-013058/data/Pantheon+SH0ES.dat` (579 KB): `1701` light-curve rows (`77` calibrator rows, `277` `USED_IN_SH0ES_HF==1` rows, `0` overlap; `1371` non-calibrator rows with `z_HD > 0.023`, `1309` unique CIDs).
- `submission/PC-013058/data/shoes_cov_subset.npz` (4.71 MB): exact `354×354` submatrices of `STAT+SYS`, `STATONLY`, `BS21`, `C11`, `G10`, `MASSSTEP`, `CALIB`, `SCATTERMOD`.
- `submission/PC-013058/data/r22_table6_hosts.json`: exact `42`-SN / `37`-host Cepheid-only distances (`mu_host`, `sigma_host`, derived without any SN in any host) parsed from `arXiv:2112.04510` (`shoes6.tex`, Table 6). Verified `42/42` matched, `max |CEPH_DIST - mu_host_R22| = 0.0017 mag`.

**Data quirks audited explicitly:**
1. **`2005df` / `2005df_ANU` duplicate physical SN:** Identical coordinates (`0.00 arcsec`), listed under two CID strings with conflicting `HOST_LOGMASS` straddling the `10.0` threshold (`10.375` vs. `9.552`). Deduplication merges `2005df_ANU → 2005df`, leaving `42` unique physical calibrators in `37` hosts (matching R22).
2. **`2021pit` missing host mass:** Has `HOST_LOGMASS = -9.0`, yet shares `CEPH_DIST = 31.2859` with sibling `2001el` in NGC 1448 (`HOST_LOGMASS = 11.28`). Because Pantheon+ treated `-9.0 < 10.0` as low-mass, `2021pit` received `biasCor_m_b = +0.0574` (low-mass sign; GLS weight `0.01095`). We assign `HOST_LOGMASS_FIXED = 11.28` and test sensitivity dropping `2021pit` completely.
3. **Non-PSD `3×3` SALT2 covariances:** `0/77` calibrators, `3/277` SH0ES HF rows, and `12/1309` deduplicated Pantheon+ `z_HD > 0.023` rows have slightly negative minimum eigenvalues (`~ -1e-4` to `-1.7e-2`) when transforming `COV_{x1,x0}, COV_{c,x0}` via `dm_B/dx_0 = -2.5/(x_0 ln 10)`. We project affected `3×3` matrices to nearest PSD (`λ_min >= 1e-8`) and verify insensitivity vs. diagonal-only `C_obs` (`ΔH0 = -0.002 km/s/Mpc`).
4. **Exact `m_b_corr` identity:** OLS across all `1701` rows gives `m_b_corr - mB = -0.05240 + 0.14753 x_1 - 3.09222 c - 0.99999 biasCor_m_b` (`RMS = 4.18e-5 mag`, zero explicit mass-step term outside `biasCor_m_b`).
5. **Color outliers:** Only `2` calibrator rows (`2013aa`, `c = -0.1577`; `2009Y`, `c = +0.1609`, net GLS weight `0.0076`) and `2` HF rows (`2004L`, `0.1524`; `AT2017yk`, `0.1515`) have `|c| > 0.15`.
6. **Pantheon+ vs. R22 Table 6 `m_B^0`:** `mean(m_b_corr - mB0_R22) = +0.0046 mag`, `std = 0.0386 mag`, `corr(diff, c) = -0.384`.

### Table 1: Baseline Pantheon+SH0ES GLS Reproduction (`q_0 = -0.55, j_0 = 1.0`, `354` rows, `dof = 352`)

| Covariance / Variant | `H0` [km/s/Mpc] | `σ(H0)` | `M_B` [mag] | `σ(M_B)` | `χ²` | Note |
|---|---:|---:|---:|---:|---:|---|
| **`STAT+SYS` (`z_HD`)** | **73.534** | **1.048** | **-19.2469** | **0.0299** | **300.3** | `5.28σ` vs. `67.4±0.5` |
| `STAT+SYS` (`z_HEL` factor) | 73.529 | 1.048 | -19.2469 | 0.0299 | 299.9 | `-0.005` km/s/Mpc |
| `STAT+SYS` (flat `ΛCDM`, `Ω_m=0.334`) | 73.541 | 1.048 | -19.2469 | 0.0299 | — | `+0.007` km/s/Mpc |
| `STATONLY` | 73.376 | 1.024 | -19.2479 | 0.0292 | 307.6 | sys quad. `0.227` |
| `BS21` | 73.572 | 0.970 | -19.2417 | 0.0276 | 333.6 | `+0.197` vs. `STATONLY` |
| `C11` | 73.538 | 0.966 | -19.2435 | 0.0275 | 333.4 | `+0.162` |
| `G10` | 73.567 | 0.965 | -19.2432 | 0.0274 | 332.4 | `+0.191` |
| `MASSSTEP` | 73.578 | 0.965 | -19.2424 | 0.0274 | 333.8 | `+0.202` |
| `CALIB` | 73.705 | 0.986 | -19.2415 | 0.0279 | 324.8 | `+0.329` |
| `SCATTERMOD` | 73.591 | 0.971 | -19.2421 | 0.0277 | 332.0 | `+0.215` |
| `S0_fixedT` (raw Tripp, `α_T, β_T`, no `biasCor`) | 73.869 | — | — | — | — | Exact shift `-0.00986 mag` (`-0.335`) to `S2` |
| `S0` (raw Tripp, free `α=0.127, β=2.44`) | 74.009 | 1.057 | — | — | — | No `biasCor`, no mass step |
| `S1` (raw Tripp + `γ_M=-0.0362±0.0168`) | 74.078 | 1.059 | — | — | — | Dropping `2021pit`: `74.141±1.062` |
| `S2` (`m_b_corr`, drop `2009Y` / `2021pit` / both) | 73.580 / 73.629 / 73.677 | 1.051–1.055 | — | — | — | `|c|<0.15`: `73.508±1.050`; drop `2013aa`: `73.502` |
| `S2` (`m_b_corr`, `COVADD²` removed from diag) | 73.536 | 1.047 | — | — | — | `+0.002` km/s/Mpc |
| `S2` unweighted all-row mean | 72.707 | — | `-19.2715` (cal) | — | — | `corr(M_corr, σ) = -0.375` (cal) vs `-0.093` (HF) |

*(Note: Individual systematic grouping `.cov` files produce smaller `σ(H0) ≈ 0.965–0.986` than `STATONLY` `1.024` due to a different baseline covariance construction in the grouping export — indeed `CALIB - STATONLY` is not PSD, with minimum eigenvalue `-0.0423`; we report their direct `H0` shifts relative to `STATONLY` and use the full `STAT+SYS` vs. `STATONLY` quadrature difference `0.227 km/s/Mpc` for total systematic variance. The exact GLS `biasCor` shift is `-(w_cal·biasCor_cal - w_hf·biasCor_hf) = -(0.00821 - (-0.00165)) = -0.00986 mag`, matching `5 log10(73.534 / 73.869) = -0.00987 mag` to `1.3e-5 mag`.)*

---

## 2. Calibrator vs. Hubble-Flow Population Disparities and Non-Parametric Matching

### Table 2: Deduplicated Physical SNe (`42` Calibrators vs. `238` SH0ES HF)

| Quantity | Cal mean (med, std) | HF mean (med, std) | `Δ` (Cal − HF) | KS `D` (`p`) | Wasserstein-1 |
|---|---:|---:|---:|---:|---:|
| `HOST_LOGMASS_FIXED` | 10.2404 (10.4215, 0.9129) | 9.6287 (9.9392, 1.0465) | **+0.6117** | **0.3025 (2.20e-3)** | 0.6140 |
| `c` | -0.0154 (-0.0283, 0.0839) | -0.0181 (-0.0246, 0.0694) | +0.0028 | 0.1527 (0.342) | 0.0173 |
| `x1` | -0.0216 (+0.0197, 0.6920) | +0.1359 (+0.2155, 0.8563) | -0.1575 | 0.1891 (0.137) | 0.2198 |
| `MWEBV` | +0.0443 (+0.0260, 0.0412) | +0.0449 (+0.0323, 0.0365) | -0.0005 | 0.1429 (0.422) | 0.0068 |
| `biasCor_m_b` | +0.0025 (+0.0195, 0.0545) | -0.0059 (+0.0100, 0.0505) | +0.0084 | 0.2059 (0.084) | 0.0110 |

*(Note: `std` values are population `ddof=0` as logged in `results.json`; e.g., `HOST_LOGMASS_FIXED` sample `ddof=1` is `0.9240`.)*

*High-mass fractions (`log M* >= 10`):* `f_HM` = `0.6667` (cal uniq) vs. `0.4748` (HF uniq); `0.6623` (`51/77`) vs. `0.4874` (all rows); `0.5363` (full Pantheon+ `N=1309`); **`0.6723` vs. `0.5873` (`Δ = +0.0850`) under exact `STAT+SYS` GLS weights!**

**Non-parametric propensity-score matching** (`L2`-regularized logistic weights on HF clipped at 95th percentile, `1000` bootstrap draws, unique physical SNe):
- Matching on `HOST_LOGMASS_FIXED` (`N_eff = 182.8/238`): `M_raw` shifts `+0.0178 mag` (`-0.0084 → +0.0094 ± 0.0237`), whereas `M_corr` (BS21 already inside `biasCor_m_b`) shifts only `+0.0024 mag` (`-0.0168 → -0.0144 ± 0.0234`).
- Matching on `(x1, c)` (`N_eff = 229.7`): `M_raw` shifts `+0.0045` (`→ -0.0039 ± 0.0232`), `M_corr` shifts `+0.0021` (`→ -0.0147 ± 0.0237`).
- Matching on `(HOST_LOGMASS_FIXED, x1, c)` (`N_eff = 182.1`): `M_raw` shifts `+0.0167` (`→ +0.0083 ± 0.0233`), `M_corr` shifts `+0.0027` (`→ -0.0142 ± 0.0250`).

**`2×2` Host-Mass × Stretch cells (unique SNe, `M_corr`):** Calibrators show a stronger split inside `HM` (`low-x1`, `n=15`: `-19.207 ± 0.044` vs. `high-x1`, `n=13`: `-19.306 ± 0.037`) than HF (`HM low-x1`, `n=64`: `-19.245 ± 0.015` vs. `HM high-x1`, `n=49`: `-19.223 ± 0.020`), reproducing the stretch-split asymmetry of Martins et al. (2025/2026, `arXiv:2511.14332v2`).

**Common-survey restriction** (`IDSURVEY ∈ {5, 50, 51, 56, 57, 63, 64, 65, 150}`, `n_cal = 66, n_hf = 209`): full-cov GLS gives **`H0 = 72.960 ± 1.091 km/s/Mpc`** (`-0.574 km/s/Mpc` vs. `S2`).

---

## 3. Exact Hierarchical Intrinsic + Dust Model

### 3.1 Formulation and Exact Closed-Form Convolution

For each SN `i` in population `g(i)` (host-mass bins `LM: log M* < M0`, `HM: log M* >= M0`, or bimodal stretch mixture `{o, y}`):
$$m_{B,i} = M_{B,g} + \mu_i - \alpha X_{1,i} + \beta_{\rm int} c_{{\rm int},i} + R_{B,i} E_i + \epsilon_{M,i}, \quad x_{1,i} = X_{1,i}, \quad c_i = c_{{\rm int},i} + E_i,$$
with Gaussian priors `X_{1,i} ~ N(X1_hat_g, σ_{X1,g}^2)`, `c_{int,i} ~ N(c_int_hat_g, σ_{c,g}^2)`, `ε_{M,i} ~ N(0, σ_{M,g}^2)`, `R_{B,i} ~ N(R_B_hat_g, σ_{R,g}^2)`, and exponential dust reddening `E_i ~ Exp(τ_{E,g})`. Peculiar-velocity uncertainty `σ_μ(z) = (5/ln 10)(250 km/s / c z)` adds to `Σ_{00}`.

Integrating out `(X_1, c_int, ε_M)` analytically yields `ξ | E, R ~ N(m_0 + v_R E, Σ_i)`, where `v_R = (R, 0, 1)^T` and `Σ_i = C_{obs,i} + J diag(σ_{X1}^2, σ_c^2, σ_M^2) J^T + σ_{μ,i}^2 e_1 e_1^T` is independent of `(E, R)`. Letting `r = ξ_obs - m_0`, `S = Σ_i^{-1}`, `a = v_R^T S v_R > 0`, `b = v_R^T S r - 1/τ`, and `z = -b/sqrt(2a)`, the reddening integral is exact in closed form:
$$\int_0^\infty \frac{1}{\tau} e^{-\frac{1}{2}a E^2 + b E}\,dE = \frac{1}{\tau}\sqrt{\frac{\pi}{2a}}\,\exp(z^2)\operatorname{erfc}(z),$$
evaluated without overflow/underflow via `erfcx(z)` (`z > 0`) and `z² + log erfc(z)` (`z <= 0`), and a 6-term continued/asymptotic expansion in Numba for `z >= 26` (verified max error `5.8e-14` vs. SciPy, `1.89e-15` vs. `scipy.integrate.quad`, and `3.13e-13` Numba vs. NumPy over all `1309` SNe). Integration over `R_B` uses `N_q`-point Gauss-Hermite quadrature. Exact color-selection truncation `|c_obs| < c_max` normalizes each SN by `F_ExG(c_max) - F_ExG(-c_max)` with `σ_{c,tot}^2 = σ_{c,g}^2 + σ_{c,obs,i}^2`.

### 3.2 Exact Algebraic Decomposition Identity

Relative to any common linear Tripp correction `(α_T, β_T)`:
$$M_{{\rm Tripp},i} \equiv m_{B,i} - \mu_i + \alpha_T x_{1,i} - \beta_T c_i = M_{B,g} + (\alpha_T - \alpha) x_{1,i} + (\beta_{\rm int} - \beta_T)(c_i - E_i) + (R_{B,i} - \beta_T) E_i + \epsilon_{M,i}.$$
Taking the Bayes minimum-MSE posterior mean `E[E_i | c_obs,i, g]` (exact ExGaussian posterior mean including `σ_{c,obs,i}^2`, correcting attenuation bias) splits `ΔM_std^(cal−HF) = <M_Tripp^cal> - <M_Tripp^HF>` **exactly** into:
$$\Delta M_{\rm Tripp}^{\rm cal-HF} = \underbrace{\Delta\langle M_{B,g}\rangle}_{\text{int. lum.}} + \underbrace{(\alpha_T - \alpha)\Delta\langle x_1\rangle}_{\text{stretch}} + \underbrace{(\beta_{\rm int}-\beta_T)\Delta\langle c_{\rm int}^{\rm eff}\rangle}_{\text{int. color}} + \underbrace{\Delta\langle(R_{B,g}-\bar{R}_B)E\rangle}_{\text{dust-law }\Delta R_B} + \underbrace{(\bar{R}_B-\beta_T)\Delta\langle E\rangle}_{\text{dust-amount }\Delta E}.$$
For full-covariance GLS transfer (`theta = [M_B, log10 H0]`, `A = [1, 0/-5]`), `w_cal = +5 W[1, :n_cal]` and `w_hf = -5 W[1, n_cal:]` each sum to `1` (`<1e-10`), satisfying `5 log10(H0_mod / H0_raw_fixedT) = -dM_gls_total` identically (asserted `<1e-10` in code).

### 3.3 Host-Mass Model Comparison (`N = 1309`, `z_HD > 0.023`, `Ω_m = 0.334`, `N_q = 64`)

| Model | `k` | `ln L_max` | `ΔAIC` vs. M1a | `ΔBIC` vs. M1a | LRT `p` vs. M1a | `ΔM_B` (HM−LM) | `R_B,LM` / `R_B,HM` | `σ_R,LM` / `σ_R,HM` | `τ_LM` / `τ_HM` | `α` | `β_int` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `M0` (`single`) | 11 | 344.328 | +228.60 | +182.01 | `5.21e-48` | 0 | 2.956 / 2.956 | 0.934 / 0.934 | 0.0686 / 0.0686 | 0.145 | 3.375 |
| **`M1a` (`full`)** | **20** | **467.628** | **0.00** | **0.00** | — | **-0.0188** | **3.328 / 2.765** | **1.086 / 0.717** | **0.0588 / 0.0763** | **0.153** | **3.335** |
| **`M1b` (`dust_only`)** | **18** | **466.853** | **-2.45** | **-12.80** | **0.461** | **0 (fixed)** | **3.526 / 2.716** | **0.948 / 0.732** | **0.0596 / 0.0761** | **0.152** | **3.222** |
| `M1c` (`int_only`) | 18 | 461.111 | +9.03 | -1.32 | **`1.48e-3`** | -0.0484 | 3.126 / 3.126 | 0.804 / 0.804 | 0.0648 / 0.0694 | 0.154 | 2.869 |
| `M1d` (`σ_R ≡ 0`) | 18 | 453.035 | +25.18 | +14.83 | `4.60e-7` | -0.0130 | 3.920 / 3.258 | 0 / 0 | 0.0593 / 0.0703 | 0.153 | 1.950 |
| `shared_cint` | 19 | 467.627 | -2.00 | -7.18 | 0.964 | -0.0187 | 3.333 / 2.766 | 1.079 / 0.718 | 0.0590 / 0.0762 | 0.153 | 3.326 |
| `const_sigM` | 19 | 467.628 | -2.00 | -7.18 | 1.000 | -0.0188 | 3.327 / 2.765 | 1.090 / 0.716 | 0.0588 / 0.0763 | 0.153 | 3.335 |

**Raw Pantheon+ mass-step decomposition (`obs_step = M_raw(HM) - M_raw(LM) = -0.0537 mag`):**
- `M1a (full)`: `pred = -0.0538 = ΔM_B (-0.0188, 35%) + stretch (+0.0036) + c_int (+0.0003) + dust (-0.0389, 72% [ΔR_B = -0.0381, ΔE = -0.0008])`.
- `M1b (dust_only)`: `pred = -0.0514 = 0 + (+0.0030) + (+0.0003) + dust (-0.0546 [ΔR_B = -0.0551, ΔE = +0.0005])`.
- `M1c (int_only)`: `pred = -0.0472 = ΔM_B (-0.0484) + (+0.0039) + (-0.0029) + dust (+0.0002)`.
- `M1d (σ_R ≡ 0)`: `pred = -0.0567 = ΔM_B (-0.0130) + (+0.0032) + (-0.0090) + dust (-0.0379 [ΔR_B = -0.0430, ΔE = +0.0051])`.

**Converged `4×24k` Hessian-preconditioned RWM MCMC (`M1a`, `N_q = 64`):** `ΔM_B = -0.0174 ± 0.0145 mag` (`P(<0) = 0.8912`), `ΔR_B = +0.553 ± 0.241` (`P(>0) = 0.9862`), `R_B,LM = 3.327 ± 0.247`, `R_B,HM = 2.774 ± 0.142`, `σ_R,LM = 1.078 ± 0.281`, `σ_R,HM = 0.707 ± 0.127`, `τ_LM = 0.0591 ± 0.0056`, `τ_HM = 0.0761 ± 0.0059`, `Δτ = +0.0170 ± 0.0082`, `Δc_int = +0.0001 ± 0.0078`, `σ_M,LM = 0.0615 ± 0.0195`, `σ_M,HM = 0.0647 ± 0.0115`, `α = 0.1534 ± 0.0047`, `β_int = 3.339 ± 0.418`. Key posterior correlations: `corr(ΔM_B, ΔR_B) = +0.756`, `corr(R_B,LM, β_int) = -0.586`, `corr(R_B,HM, β_int) = -0.523`, `corr(ΔM_B, β_int) = -0.130`.

**Sensitivity fits (`M1a` MLE):** `Ω_m = 0.30` (`ΔM_B = -0.0172, R_B = 3.365/2.788, H0 = 73.912`); `Ω_m = 0.36` (`-0.0194, 3.323/2.755, 73.929`); `IVW dedup` (`-0.0181, 3.353/2.768, 73.924`); `|c| < 0.15` truncated (`n=1195`, `-0.0176, 3.029/2.600, 73.922`); diagonal `C_obs` (`-0.0044, 3.667/2.911, 73.921`); low-`z` `0.023<z<0.15` (`n=434`, `-0.0083, 3.653/2.969, 73.947`); SH0ES-HF-only (`n=238`, `-0.0165, 3.177/1.862, 74.008`). Mass-threshold scan `M_0 ∈ {9.5, 9.8, 10.0, 10.2, 10.5}` peaks sharply at **`M_0 = 10.0`** (`ln L = 438.61, 460.39, 467.63, 462.62, 446.95`; `H0 = 74.028, 73.990, 73.923, 74.072, 74.079`).

---

## 4. Explicit `ΔM_std^(cal−HF)` Decomposition and Full-Covariance `H0` Propagation

### Table 3: Decomposition Relative to `S0_fixedT` (`73.869 km/s/Mpc`) & Law-of-Total-Variance `H0`

| Model | `H0` ± data ± dust-mod (= total) | `ΔM_unwt` (int / dust) [mag] | `ΔM_gls` (int / dust) [mag] | `ΔM_gls` sub-terms (`lum / str / c_int / ΔR_B / ΔE`) | `<E>_cal,gls / <E>_hf,gls` |
|---|---|---|---|---|---|
| `M0` (`single`, MLE) | `73.892 ± 1.053` | `-0.0014` (`-0.0003` / `-0.0011`) | `-0.0007` (`-0.0006` / `-0.0001`) | `0 / -0.0005 / -0.0001 / 0 / -0.0001` | `0.0560 / 0.0556` |
| **`M1a` (`full`, `4×24k`)** | **`73.920 ± 1.054 ± 0.043 (= 1.055)`** | **`-0.0098±0.0018` (`-0.0028` / `-0.0070`)** | **`-0.0015±0.0013` (`-0.0005` / `-0.0010`)** | `-0.0016 / +0.0012 / -0.0002 / -0.0010 / -0.00003` (MLE) | **`0.0561 / 0.0555`** |
| **`M1b` (`dust_only`, `4×12k`)** | **`73.886 ± 1.053 ± 0.035 (= 1.054)`** | `-0.0090±0.0018` (`+0.0005` / `-0.0095`) | `-0.0005±0.0010` (`+0.0009` / `-0.0014`) | `0 / +0.0010 / -0.0001 / -0.0014 / +0.00003` (MLE) | `0.0563 / 0.0555` |
| `M1c` (`int_only`, `4×12k`) | `73.962 ± 1.054 ± 0.036 (= 1.055)` | `-0.0082±0.0018` (`-0.0079` / `-0.0003`) | `-0.0027±0.0010` (`-0.0027` / `-0.0000`) | `-0.0041 / +0.0013 / +0.0001 / 0 / +0.00001` (MLE) | `0.0541 / 0.0538` |
| `M1d` (`σ_R ≡ 0`, MLE) | `73.881 ± 1.053` | `-0.0063` (`-0.0024` / `-0.0039`) | `-0.0004` (`+0.0005` / `-0.0009`) | `-0.0011 / +0.0011 / +0.0006 / -0.0011 / +0.0003` | `0.0531 / 0.0526` |
| `M1a` + free CAL `(3.00, 0.127)` | `73.864 ± 1.053` | `-0.0076` | — | — | — |
| `M1a` drop `2021pit` / `2009Y` / both | `73.979 / 73.972 / 74.030` | — | — | `|c|<0.15`: `73.881±1.055`; no `COVADD`: `73.925` | — |

**Sign check:** `ΔM_gls < 0` means calibrators are slightly brighter than HF under common Tripp (`α_T, β_T`); correcting raises `H0` by `H0_mod = H0_raw_fixedT × 10^{-ΔM_gls/5}` (`73.869 × 10^{+0.00158/5} = 73.923 km/s/Mpc`).

**Independent `M_B`-marginalized joint hierarchical `CAL+HF` cross-check (`37` exact R22 hosts, `GH16` integration over the `4` multi-SN hosts `N1448: 2, N3147: 3, N5468: 2, N5643: 2`, zero plug-in GLS):**
- `M1a` (all `42` cal SNe): `H0 = 73.832 ± 0.783 km/s/Mpc`
- `M1a` (`|c|<0.15`, `41` cal SNe): `H0 = 73.739 ± 0.791 km/s/Mpc` (smaller error because R22 Table 6 diagonal host errors + fixed `M1a` omit `sys_CALIB` off-diagonal anchor covariance)
- `M1a` + CAL `(R_B = 3.00, τ = 0.127)`: `H0 = 73.484 ± 0.800 km/s/Mpc`
- `M1a` + forced W&H25-like CAL `(R_B = 4.3, τ = 0.10)`: **`H0 = 71.154 ± 0.764 km/s/Mpc`** (`-2.59 km/s/Mpc`, pinning down the exact mechanism behind W&H25 Model B).

---

## 5. Calibrator-vs.-HF Residual Test (`M3`) and Reconciliation with Wojtak & Hjorth (2022, 2025)

### Table 4: Calibrator-Only Tests Relative to Mass-Matched `M1a` (Exact R22 Table 6 Host Errors)

| Test | `n` | `c_max` | `Δ2lnL` | `ΔM_resid` [mag] | `R_B^cal` | `τ^cal` | Note |
|---|---:|---:|---:|---:|---:|---:|---|
| `all_dM_only` | 42 | none | 0.63 | **`+0.0166 ± 0.0210`** (`+0.79σ`) | M1a | M1a | Compatible with 0 |
| `ccut_dM_only` | 41 | 0.15 | 0.46 | **`+0.0146 ± 0.0214`** (`+0.68σ`) | M1a | M1a | Compatible with 0 |
| `nopit_ccut_dM_only` | 40 | 0.15 | 0.68 | **`+0.0180 ± 0.0217`** (`+0.83σ`) | M1a | M1a | Compatible with 0 |
| `all_free_dM_RB_tau` | 42 | none | 2.29 | `+0.0206 ± 0.0210` | `2.83 ± 0.31` | `0.0785` | Consistent with HF |
| `ccut_free_dM_RB_tau` | 41 | 0.15 | 5.85 | `+0.0162 ± 0.0217` | `2.85 ± 0.30` | `0.1277` | `|c|<0.15` pulls `τ` up |
| `ccut_free_RB_tau_dM0` | 41 | 0.15 | 5.65 | 0 (fixed) | `3.02 ± 0.30` | `0.1279` | Consistent with `R_B` |
| `ccut_free_dM_RB_tau_sig` | 41 | 0.15 | 9.84 | `+0.0222` | `2.76 ± 0.25` | `0.1311` | `σ_R → 0.01, σ_M = 0.096` |
| `no09Y_free_dM_RB_tau` | 41 | none | 2.85 | `+0.0119` | `3.05 ± 0.32` | `0.0749` | Dropping `2009Y` |
| `all_75rows_ccut_free` | 75 | 0.15 | 6.79 | `-0.0104` | `3.13 ± 0.22` | `0.1113` | All light curves |
| `wh25_x1ge0` (`β=2.8, σ_c=0.05`) | 20 | 0.15 | 7.23 | `-0.0032` | **`2.46 ± 0.43`** | `0.1353` | High-`x1` (`α=0.218`) |
| `wh25_x1lt0` (`β=2.8, σ_c=0.05`) | 21 | 0.15 | 7.36 | `-0.1514` | **`3.95 ± 0.44`** | `0.0984` | Low-`x1` (`α=0.265`) |

*(Note: `M3` calibrator-only fits and the `M2` joint fit use per-SN diagonal `sigma_host_r22` without integrating the `4` multi-SN hosts jointly; independent verifier check with exact `GH24` integration over those `4` multi-SN hosts shifts `ΔM_resid` slightly closer to zero: `all42: +0.0166 → +0.0135` [`Δ2lnL: 0.63 → 0.39`], `ccut41: +0.0146 → +0.0107` [`0.46 → 0.24`].)*

**Reconciling `R_B^cal ≈ 4.3–4.9` (Wojtak & Hjorth 2022, 2025) with `R_B^cal ≈ 2.8–3.0` (`M1a`):**
- `σ_M = σ_R = 0, β_int = 2.8, σ_c = 0.05`, free `α`: **`R_B^cal = 4.172 ± 0.280`** (`n=41, |c|<0.15, α=0.216, ln L = 21.97`), **`4.285 ± 0.278`** (`n=36, x1>-0.8, α=0.191, ln L = 22.74`), **`4.098 ± 0.295`** (`x1>-0.8, σ_R=0.4, σ_M=0, τ=0.101, ln L = 23.39`), **`4.303 ± 0.318`** (all `42`).
- Restoring HF-like scatter **`σ_M = 0.06, σ_R = 0.7`** improves likelihood by **`Δln L = +2.94` (`Δ2lnL = +5.88`, `n=41`) / `+2.81` (`Δ2lnL = +5.62`, `n=36`)** and drops `R_B^cal` by `~0.9` to **`3.288 ± 0.341`** (`n=41`) and **`3.411 ± 0.336`** (`n=36`).
- Fixing `M1a`'s `(α = 0.153, β_int = 3.335)` with `σ_M = σ_R = 0` drops `R_B^cal` to `1.662 ± 0.313` (`ln L = 16.74`), showing the steep `β_int ↔ R_B` degeneracy.
- Splitting at `x1 = 0` with `σ_M = σ_R = 0, β_int = 2.8`: **`x1 >= 0` (`n=20`) gives `R_B^cal = 2.741 ± 0.384`**, whereas **`x1 < 0` (`n=21`) gives `R_B^cal = 4.962 ± 0.458`**. Thus the steep calibrator color slope resides in low-stretch (`x1 < 0`), not high-stretch (`x1 >= 0`), calibrators.

**Two-population stretch mixture (`M2`, `arXiv:2506.22150` comparison, exact R22 host errors):**
- Forcing `f_o,cal ≡ 0` yields `H0 = 71.913 ± 1.025` (`χ² = 283.21`, full P+ `N=1309`) and `72.840 ± 1.038` (`χ² = 298.76`, SH0ES HF `N=238`), closely reproducing W&H25's `71.45 ± 1.03` (Model A) and `70.59 ± 1.15` (Model B).
- **Freeing `f_o,cal`** yields **`f_o,cal = 0.760` (`Δ2lnL = +14.514`, two-sided `χ²_1` `p = 1.39e-4`; one-sided boundary `p` is smaller)** jointly with exact R22 errors, raising `H0` by **`+2.23 km/s/Mpc`** to **`74.147 ± 1.057`** (`χ² = 266.20`, full P+; `74.094 ± 1.056` on SH0ES HF).
- Profile scan of `f_o,cal ∈ [0.0, 1.0]` (`shared X_1,cal` / `HF X_1,o, X_1,y`): `f_o,cal = 0.0` gives `ln L = 15.85 / -28.03` (`H0_hier = 71.77 / 71.87`, `H0_gls = 71.73`); `0.5` gives `21.89 / 16.01` (`73.55 / 73.49 / 73.84`); `0.8` gives `23.37 / 18.86` (peak, `74.44 / 74.29 / 74.57`); `0.9` gives `23.51` (peak, `74.75 / 74.64 / 74.89`). Even without using HF stretch priors, `f_o,cal ≡ 0` is disfavored by `Δ2lnL = 15.32` (`p = 9.09e-5`); enforcing HF stretch priors disfavors `f_o,cal ≡ 0` by `Δ2lnL = 93.77`.

---

## 6. Verification, Convergence, and Scope

### Table 5: Numerical & Statistical Convergence Summary

| Check | Coarse → Relied → Beyond | Result |
|---|---|---|
| Analytic `erfcx` vs. `scipy.quad` | 5 SNe (with & without `\|c\|<0.15`) | max `\|Δ ln L\| = 1.887e-15` |
| Numba vs. NumPy (`N=1309, N_q=64`) | full likelihood evaluation | `\|Δ ln L\| = 3.126e-13` |
| GH quadrature at fixed `M1a` MLE | `N_q = 8, 16, 32 → 64 → 128` | `467.4796, 467.5889, 467.6396 → 467.62762 → 467.62742` (`Δ = 2.0e-4`) |
| GH re-optimized `M1a` MLE | `N_q = 8, 16, 32 → 64 → 128` | `ΔM_B`: `-0.01702, -0.02184, -0.01885 → -0.01878 → -0.01878`; `R_B,LM`: `3.3278 → 3.3280`; `R_B,HM`: `2.7650 → 2.7648` |
| `M1a` 4-chain RWM MCMC (`N_q=64`) | `4×12k` → **`4×24k`** | `max R̂: 1.0709 → 1.0502` (19/20 params `<= 1.038`; `log σ_R,LM = 1.0502`), `min ESS: 75.8 → 205.3`, `ΔM_B: -0.0178 → -0.0174`, `ΔR_B: +0.548 → +0.553`, `H0: 73.920 ± 0.043` mod-err |
| `M1b / M1c` 4-chain MCMC (`N_q=64`) | `4×12k` | `M1b: max R̂ = 1.0520, min ESS = 119.9`; `M1c: max R̂ = 1.0956, min ESS = 126.7` |
| Host-clustered bootstrap (`M1a`) | `B = 200 → 1000 → 5000` | `H0 = 73.878±0.795 → 73.964±0.942 → 73.961±0.913` (`baseline`: `1.077 → 1.027 → 1.031`) |
| Synthetic end-to-end recovery (`H0_true = 70.0`) | `N_cal = 2000, N_hf = 6000` (`f_HM = 0.67` vs `0.48`, `\|c\|<0.15` cal) | Naive P+ Tripp `69.717` (`-0.283`); naive fit Tripp `69.679` (`-0.321`); **Bayes `M1a`: `69.980` (`-0.020`, `15×` bias reduction)** |

**Scope & weakest step:**
- We analyze **Pantheon+SH0ES** only (global stellar mass and bimodal stretch; not local sSFR, `[O II]` EW, progenitor age, or ZTF DR2 BayeSN). Our `M1a` decomposition of Pantheon+'s global mass step (mostly `ΔR_B`, `72%`) contrasts with Ginolin et al. (2026, `arXiv:2605.06799`, ZTF DR2 BayeSN: `ΔM_B = -0.103 ± 0.018`, `ΔE(R_V) = +0.146 ± 0.139`).
- **Weakest step:** Pantheon+ raw `mB` fits omit custom SNANA survey-specific Malmquist/selection-function simulations (only the calibrator `|c|<0.15` cut is integrated directly, while `S2` uses Pantheon+'s precomputed `biasCor_m_b` whose GLS differential is `-0.00986 mag`). Additionally, `M1a` `log σ_R,LM` still sits at `split-R̂ = 1.0502` (`M1c`: `1.0956`), and `R_B` vs. `β_int` exhibits substantial degeneracy (`r = -0.59 / -0.52`), as well as `ΔM_B` vs. `ΔR_B` (`r = +0.76`).
- **Reconciling `H0` tension:** Notice the **largest single shift** found in our entire audit is **not** host-mass dust (`~0.05` km/s/Mpc GLS) nor `ΔM_resid` (`+0.79σ` consistent with zero), but rather (i) the `f_o,cal ≡ 0` population-assignment assumption in `M2` (`-2.23` km/s/Mpc, disfavored at `3.8σ`), (ii) the `9`-survey photometric subset (`-0.57` km/s/Mpc), and (iii) the `biasCor_m_b` selection-bias term (`-0.34` km/s/Mpc).

---

## 7. Figures

- `figures/fig1_sample_disparities.png`: `HOST_LOGMASS`, `c`, and `x1` histograms (deduplicated calibrators vs. SH0ES HF).
- `figures/fig2_host_mass_dust_vs_intrinsic.png`: Model-selection `ΔAIC` bars and `(ΔR_B, ΔM_B)` comparison vs. ZTF DR2 BayeSN (`arXiv:2605.06799`).
- `figures/fig3_stretch_mixture_fo_cal.png`: `M2` profile `Δ(2 ln L_cal)` and inferred `H0` as functions of `f_o,cal ∈ [0, 1]`.
- `figures/fig4_h0_decomposition_and_convergence.png`: `H0` forest plot across all variants and numerical convergence summary.

---

## 8. Sources Consulted and Opened

- Wojtak & Hjorth (2022), *MNRAS* 515, 2790, `doi:10.1093/mnras/stac1878`, `arXiv:2206.08160` (abstract & Crossref metadata opened).
- Wojtak & Hjorth (2025), *A&A* 702, A176, `arXiv:2506.22150`, INSPIRE `7fd82e0a49dc04924950caf1a3c15b2a` (arXiv HTML opened; Model A/B, Tables 1–2 read).
- Martins, González-Gaitán, Duarte & Mourão (2025/2026), `arXiv:2511.14332v2` (arXiv HTML opened; Table 3, Conclusions, Planck `67.4±0.5` read).
- Dixon et al. (2025), *MNRAS* 538, 782, `doi:10.1093/mnras/staf266` (Crossref metadata & abstract opened).
- Ginolin et al. (2026), `arXiv:2605.06799v3` (arXiv HTML opened; Tables 3–4, Section 5.2–5.3, Conclusions read).
- Chen & Wang (2026), `arXiv:2606.26831` (abstract opened).
- Dhawan et al. (2026), `arXiv:2612.05932` (arXiv HTML opened; abstract & Table 1 read).
- Perivolaropoulos (2024), `arXiv:2408.11031` (abstract opened).
- Popovic et al. (2023), `arXiv:2112.04456` (abstract opened).
- Karchev et al. (2026), `arXiv:2610.36051` (abstract opened).
- Riess et al. (2022), `arXiv:2112.04510` (e-print `shoes6.tex` Table 1 and Table 6 parsed verbatim).
- Public data: `https://github.com/PantheonPlusSH0ES/DataRelease` (`Pantheon+SH0ES.dat`, `STAT+SYS`/`STATONLY`/`BS21`/`C11`/`G10`/`MASSSTEP`/`CALIB`/`SCATTERMOD` covariances, `host_data_wJWST.dat`).

---

## 9. Exact Reproduce Command

All data files used are packaged inside `submission/PC-013058/data/` (`5.3 MB`, offline reproducible, 1 CPU core, `<1 GB RAM`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-013058 \
  bash -c 'python3 -u submission/PC-013058/analyze_dust_host_h0.py && \
           python3 -u submission/PC-013058/followup_and_verify.py && \
           python3 submission/PC-013058/make_figures.py'
```
*(Total runtime ~43 min on 1 CPU core: ~22 min `analyze_dust_host_h0.py`, ~21 min `followup_and_verify.py`, ~2 s `make_figures.py`. Both scripts are deterministic with fixed seeds `20261226` / `20261227`. Note: `analyze_dust_host_h0.py` has the `decomp_gls` sign fixed to match `followup_and_verify.py`; the older unconverged Goodman-Weare `M1` MCMC entries in `results.json` [`partC.m1a_mcmc_diag`, `max R̂ = 1.97`] and fixed-`M_B` Part-E block are superseded by the converged `results_followup.json` `4×24k`/`4×12k` preconditioned MCMC and `M_B`-marginalized `37`-host cross-check quoted in Sections 3–6.)*
