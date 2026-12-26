# PC-014743: Primordial Contribution to Stellar-Mass BBH Detections

**Verdict:** `partial` (summary-level GWOSC JSON likelihoods — full Zenodo PE/injection HDF5 files returned HTTP 403 and were respected without bypassing; analytic accretion-spin and `f_PBH=1` halo-enhancement surrogates used).

## Executive Summary

We perform a joint hierarchical Bayesian inhomogeneous-Poisson mixture inference on `(m_1, q, chi_eff, z)` using deduplicated live **GWOSC** catalogs (`GWTC-2.1-confident`, `3-confident`, `4.0`, `5.0`, `6.0`; zero `commonName` overlaps, `480` unique entries — `GWTC-2.1` already incorporates the `10` O1/O2 BBHs). On the primary **`GWTC5` sample (`n = 257` BBHs, `9` missing `chi_eff` kept and spin-marginalized)** with un-tuned single-IFO BNS-range selection calibration (`NET_SNR_BOOST = 1.00`, 2-IFO coincident `T_obs = 2.30 yr`), zero-PBH foreground fits reproduce the **`GWTC-5.0` local merger rate `27.5–49.4 Gpc^-3 yr^-1` at `z = 0.2`** (`2605.27226`): **`R(0.2) = 35.9` (`PL+2P`, `R_hat = 1.022`) and `35.4 Gpc^-3 yr^-1` (`pop1+2g`, `R_hat = 1.022`)**.

1. **Detected catalog fraction `f_det` (primary observable) and null vs spun-up split (`sigma_PBH = 0.6`):**
   - **All 4 zero-spin PBH models are consistent with zero primordial contribution (`ln B = -0.50` to `+0.29`, `|ln B| <= 0.50`):** `f_det < 0.161–0.213` (90% CL) and **`f_det < 0.183–0.239` (95% CL)**. Replacing `PL+2P` with remnant-linked `pop1+2g` tightens `f_det,95` from `0.239 → 0.191` (`early_2body`) and lowers `ln B` from `+0.29 → -0.29`, while `pop1+2g` fits the catalog substantially better (`max ln L = -279.72` vs `-294.50`, `Δmax ln L = +14.78`).
   - **All 4 accretion-spun-up PBH models (`z_cut = 15`, analytic surrogate for `2003.02778`/`2512.03152`) yield positive Bayes factors (`ln B = +1.24` to `+3.70`, peaking at `m_c = 7.7 M_sun`) with `f_det,95 = 0.190–0.199`:** the foreground shift (`PL+2P → pop1+2g`) raises `ln B` by **`+2.43`** (`+1.27 → +3.70`).
   - **Root-cause diagnosis of `PBH-acc` (`+3.70`) and `sigma = 0.3` (`+6.99`) — astrophysical spin/peak misfit, NOT isolated PBHs:**
     - At `m = 7.7 M_sun`, `chi_pbh_accretion(7.7, 15) = 0.054` (`0.098` at `10 M_sun`, `0.222` at `15 M_sun`), whereas `GWTC5` `m_1 < 15 M_sun` BBHs (`n = 51`) have **`chi_eff` mean `+0.076`, median `+0.070`, std `0.068` (`p10/p90 = -0.020, +0.160`)**. Thus `PBH-acc` gains `Δln B = +7.11` at `m_c = 7.7` (`-0.774 → +6.337`) largely by relieving spin-width tension relative to `PBH-zero`'s narrow `sig_chi = 0.04` (and `pop1+2g`'s tight `sig_chi1 = 0.055`), plus placing `chi ~ 0.5–0.75` in the `sigma = 0.6` upper mass tail (`30–60 M_sun`).
     - Similarly, `sigma = 0.3` (`ln B = +6.99, f_det,95 = 0.279`) is strongly **bimodal right on the two astrophysical mass peaks** (`lnB_by_mc`: **`+9.22` at `7.7`, `+6.88` at `9.7`, `+7.58` at `31.3`, `+8.06` at `39.6 M_sun`**, vs `-2.51` to `-3.93` in between), absorbing residual misfit against rigid `pop1+2g`.
   - **Width `sigma` and accretion cutoff `z_cut` dominate model dependence:** `sigma ∈ {0.3, 0.6, 1.0}` swings `ln B` by **`9.83`** (`+6.99 → -0.29 → -2.84`, `f_det,95: 0.279 → 0.191 → 0.064`); `z_cut ∈ {10, 15, 20, 30}` swings `ln B` by **`9.80`** (`+8.26 → +3.70 → -1.54 → -0.02`).
   - **Halo-enhanced PBH redshift evolution (`2512.12227` `+50%` at `z <= 2` surrogate):** leaves `f_det,95` nearly unchanged (`≤0.008`) and `|Δln B| ≤ 0.21`, but tightens **implied `f_PBH,95`** by `~22–26%` (`1.50^{-37/53} ≈ 0.75`).
2. **Implied `f_PBH` (95% CL, `pop1+2g`, zero-spin, `sigma = 0.6`):** `early_2body` yields **`f_PBH < 1.17e-3` (`3.0 M_sun`), `2.55e-3` (`6.1`), `2.60e-3` (`7.7`), `1.01e-3` (`12.3`), `7.2e-4` (`19.6`), `9.4e-4` (`31.3`), `6.3e-4` (`50.1`), `4.1e-4` (`80.0 M_sun`)**; `halo_enhanced` tightens these to `9.0e-4`–`3.3e-4` (peaking `1.93e-3` at `7.7 M_sun`), matching the `~10^-3` scale of `2605.15749`.
   - *Symmetry-factor convention:* integrating `q ∈ [0.05, 1.0]` (`m_1 >= m_2`) directly with the `1.6e6` prefactor yields `1.75 Gpc^-3 yr^-1` at `f_PBH = 1e-3, m = 30 M_sun, S_1 = 0.417` (a factor `2` lower in `R_0` than full-plane `3.49`, i.e., up to `~1.5–1.6×` conservative on `f_PBH,95` if `1.6e6` denotes the full-plane prefactor; exact `C(f)` from `2012.02786` Eq. 24 shifts `f_PBH,95` by `<= 1.6%`).
3. **Catalog, likelihood-shape, convergence, and outlier sensitivities:**
   - **Summary-likelihood shape** (`pop1+2g`, PBH-zero, `early_2body`): all 4 shapes give `ln B < 0` (`-0.10` to `-2.58`), while `f_det,95` spans **`0.103` (`mc_corr`, `R_hat = 1.043`) to `0.202` (`student_t5`, `1.031`)** (`split_normal: 0.191, 1.022`; `gaussian: 0.148, 1.067`) — a **`1.96×`** spread justifying `verdict: "partial"`.
   - **`GWTC6_ext` (`n = 324`, `R_hat = 1.033`):** `ln B = +0.63`, `f_det < 0.190 (90%) / < 0.212 (95%)`.
   - **Selection-threshold sweep (`boost ∈ {0.85, 1.00, 1.15}`):** `R(0.2) = 49.8 / 35.4 / 18.0 Gpc^-3 yr^-1`, `R_hat = 1.04 / 1.02 / 1.03`, `ln B = -0.95 / -0.29 / +2.01`, `f_det,95 = 0.161 / 0.191 / 0.258`.
   - **Excluding `GW231123_135430` (`n = 256`, `R_hat = 1.046`):** `ln B = -1.30`, `f_det,95 = 0.198` (`m_max,1` shifts `80.1 → 77.8 M_sun`, still above `2607.01121`'s `54.2^{+7.7}_{-7.2}` because our rigid `0.95*(m1+m2)` `pop2` lacks a flexible `3g`/IMBH tail).
   - **`O1_O4a` spinless `PL+2P` vs `2605.15749` Table 2:** reproduces the sign and sharp collapse (`+13.99`, `R_hat = 1.104`, with `GW200210_092254` + `m2 >= 2` + free `m_min, delta_m`, `n = 156`, dropping to **`-0.98`**, `R_hat = 1.149`, excluding `GW200210_092254` with `m_min = 5 M_sun`, `n = 153`; ref: `+30.5 ± 0.3 → +1.66 ± 0.3`).
4. **50-mock injection–recovery calibration (`n = 257`, `m_c = 20 M_sun`, `sigma = 0.6`, correlated `(ln M_c, q, chi_eff, z)` projected to GWOSC-style medians + 90% CIs):**
   - `split_normal`: **`cov_90 = 0.98–1.00`, `cov_95 = 1.00`** across `f_true ∈ {0.00, 0.05, 0.15}` with conservative median bias `+0.038` to `+0.052`, `med_f95 = 0.101 / 0.167 / 0.268`, and **`0%` false-positive rate (`ln B > 3`) at `f_true = 0.00`** (`44%` at `0.05`, `100%` at `0.15`).
   - `mc_corr`: `cov_90 = cov_95 = 1.00`, bias `+0.047–0.053`, stronger `med_lnB` (`+8.96` vs `+1.91` at `0.05`), but **`32%` false-positive rate at `f_true = 0.00`** (its fixed `0.65` correlation heuristic over-sharpens `q`), confirming `split_normal` as the safer conservative baseline. *(Caveat: `mock_validation.py` marginalizes over 12 fixed Gaussian perturbations around `true_vec` rather than refitting ABH per mock catalog, so `med_lnB`/FP may be slightly optimistic if ABH absorbs part of an injected PBH signal.)*

---

## 1. Data & Methodology

- **Catalogs (`work/PC-014743/build_catalog.py` → `catalog_dedup.json`):** Downloaded live from GWOSC and loaded in order **`GWTC-2.1-confident.json` [54, includes the `10` O1/O2 BBHs], `GWTC-3-confident.json` [35], `GWTC-4.0.json` [129], `GWTC-5.0.json` [161], `GWTC-6.0.json` [101]** (`GWTC-1-confident.json` was cached in `.tmp/pc014743/` for reference only and is not separately loaded). Deduplicated by `commonName` (`0` overlaps across `2.1–6.0`). Subsets: `O1_O4a` (`153`), `O1_O4a_m2_w200210` (`156`, incl. `GW190917_114630` `m2=2.1`, `GW190814` `m2=2.6`, `GW200210_092254` `m2=2.83`), `GWTC5` (`257`, `9` lacking `chi_eff` kept and spin-marginalized; cf. `259` in `2607.01121` and `267` total CBCs in `2605.27226`), and `GWTC6_ext` (`324`, `13` lacking `chi_eff`).
- **Selection function (`selection_and_models.py`):** Planck18 cosmology (`t_0 = 13.791 Gyr`), analytic aLIGO PSD (`Ajith 2011`), exact GR QNM-calibrated PhenomA frequencies (`f_1=0.0380, f_2=0.0879, sigma=0.0137, f_3=0.1180 c^3/(G M_tot)`), and exact Monte Carlo Finn–Chernoff antenna CDF (`horizon/range = 2.2658`). Observing times are 2-IFO coincident estimates (`O1: 0.13, O2: 0.32, O3a: 0.41, O3b: 0.36, O4a: 0.46, O4b: 0.62, O4c: 0.65 yr`; `f_det` is invariant to overall `T_obs`).
- **Population models:**
  - *Astrophysical:* `PL+2P` (`m_min=5, delta_m=3.5, m_max=200 M_sun`, matching `2605.27226`'s `GW231123` bound, `beta_q=1.1`, truncated-Gaussian `chi_eff`, `(1+z)^kappa`) vs remnant-linked `pop1+2g` (smooth-capped `pop1` at `m_max1 ∈ [40, 88]` + `0.95*(m1+m2)` convolved `pop2` via fixed-grid Gaussian-smoothed binning with `mu_chi2=0.14, sig_chi2=0.28, beta_q2=1.8`; `f_merger ≡ 2 r_2 / (1 - r_2)` follows `2607.01121`).
  - *Primordial:* `2605.15749` Eq. (11) early 2-body pairing kernel (`M^{-32/37} eta^{-34/37} psi(m1) psi(m2) / (m1 m2)`, `psi(m) = rho_PBH^{-1} d rho_PBH / d ln m`, integrated over `m1 >= m2` in `[1, 200] M_sun`), log-normal `m_c ∈ [3, 80] M_sun` (15 log-spaced points, log-uniform prior). `PBH-zero` uses a `sigma_chi = 0.04` thermal floor; `PBH-acc` uses an analytic sigmoid surrogate for `chi(m | z_cut)` with exact isotropic trapezoid `p(chi_eff | chi_1, chi_2, q)`. `early_2body` uses `(t/t_0)^{-34/37}`; `halo_enhanced` multiplies by `1 + 0.50 exp(-(z/2)^2)` (`2512.12227`, explicitly an `f_PBH = 1` upper-bound shape surrogate). Rate-to-`f_PBH` inversion uses `2605.15749` Eq. (11) with mass-dependent `N_bar = (M/⟨m⟩) f_PBH / (f_PBH + sigma_M)` and `S_2(z=0)` (`2012.02786` Eqs. 2, 7; `C(f)` term shifts `f_PBH,95` by `<= 1.6%`).
- **Inference (`hierarchical_inference.py`):** Exact importance-sampling marginalization over `(f_det, log m_c, Lambda_ABH)` using `L-BFGS-B` MAP polish + adaptive Haario warm-up + 4 independent production RWM chains with pooled-covariance refinement (`target R_hat <= 1.05`, `N_s = 256`, `N_sel = 30,000`). **Every core `GWTC5`, `boost`, `no231123`, `split_normal`, `mc_corr`, `student_t5`, and `GWTC6_ext` run achieved `R_hat = 1.022–1.046`**; `gaussian` (`1.067`) and `O1_O4a` (`1.104/1.149`) remain slightly above `1.05` and are flagged explicitly. Total runtime: `1049.2 s` inference + `236.1 s` mocks on 2 CPU cores.

---

## 2. Core Results

### Table 1: ABH-Only Zero-PBH Benchmarks (`GWTC5`, `n = 257`, `boost = 1.00`)
| Model | `R_hat` | `R(z=0.2)` `[Gpc^-3 yr^-1]` | Key medians | `max ln L` |
|---|---|---|---|---|
| `PL+2P` | **`1.022`** | **`35.9`** (ref: `27.5–49.4`) | `alpha=3.89, lam=0.058, mu_low=10.94, mu_high=33.41, kappa=4.79, mu_chi=0.033, sig_chi=0.097` | `-294.50` |
| `pop1+2g` | **`1.022`** | **`35.4`** (ref: `27.5–49.4`) | `alpha=3.46, r_2=0.030 (f_merger=0.061), m_max1=80.1 [72.0,87.0], kappa=4.38, mu_chi1=0.017, sig_chi1=0.055` | **`-279.72`** |
| `pop1+2g` excl. `GW231123` (`n=256`) | **`1.046`** | — | `r_2=0.027 (f_merger=0.056), m_max1=77.8 [69.4,86.6], kappa=4.58` (`ln B=-1.30, f_95=0.198`) | — |

### Table 2: Core 8-Model Matrix (`GWTC5`, `n = 257`, `sigma_PBH = 0.6`, `z_cut = 15` for `acc`)
| Foreground | PBH Spin | PBH `z`-evol. | `ln B_{PBH+ABH vs ABH}` | `f_det` 90% CL | `f_det` 95% CL | Best `m_c` `[M_sun]` |
|---|---|---|---|---|---|---|
| `PL+2P` | `zero` | `early_2body` | `+0.29` | `0.213` | `0.239` | `31.3` |
| `pop1+2g` | `zero` | `early_2body` | **`-0.29`** | `0.168` | **`0.191`** | `39.6` |
| `PL+2P` | `zero` | `halo_enhanced` | `+0.12` | `0.206` | `0.231` | `31.3` |
| `pop1+2g` | `zero` | `halo_enhanced` | **`-0.50`** | `0.161` | `0.183` | `39.6` |
| `PL+2P` | `acc` | `early_2body` | `+1.27` | `0.175` | `0.190` | `7.7` |
| `pop1+2g` | `acc` | `early_2body` | **`+3.70`** | `0.185` | `0.199` | `7.7` |
| `PL+2P` | `acc` | `halo_enhanced` | `+1.24` | `0.175` | `0.190` | `7.7` |
| `pop1+2g` | `acc` | `halo_enhanced` | `+3.67` | `0.185` | `0.199` | `7.7` |

### Table 3: Sweeps, Systematics, and Benchmarks
- **Width sweep (`pop1+2g, zero, early_2body`):** `sigma=0.3: ln B=+6.99, f_95=0.279` (bimodal peaks: `+9.22@7.7, +6.88@9.7, +7.58@31.3, +8.06@39.6`); `0.6: -0.29, 0.191`; `1.0: -2.84, 0.064`.
- **Accretion cutoff (`pop1+2g, acc, early_2body`):** `z_cut=10: +8.26, 0.169`; `15: +3.70, 0.199` (peaks `+6.34@7.7` vs `-0.77` zero-spin); `20: -1.54, 0.122`; `30: -0.02, 0.217`.
- **Shape sensitivity (`pop1+2g, zero, early_2body`):** `split_normal (R_hat=1.022): -0.29, 0.191`; `mc_corr (1.043): -2.58, 0.103`; `gaussian (1.067*): -0.10, 0.148`; `student_t5 (1.031): -1.14, 0.202`.
- **Selection boost (`pop1+2g, zero, early_2body`):** `0.85: R(0.2)=49.8, kappa=7.41, R_hat=1.04, -0.95, 0.161`; `1.00: 35.4, 4.38, 1.02, -0.29, 0.191`; `1.15: 18.0, 1.28, 1.03, +2.01, 0.258`.
- **`GWTC6_ext` (`n=324, R_hat=1.033`):** `ln B = +0.63`, `f_det < 0.190 (90%) / < 0.212 (95%)`.
- **`O1_O4a` spinless `PL+2P` vs `2605.15749` Table 2:** `w/ GW200210 + m2>=2 + free m_min, delta_m (n=156, R_hat=1.104*): ln B = +13.99, f_95=0.273` (ref: `+30.5 ± 0.3`); `excl. GW200210, m_min=5 (n=153, R_hat=1.149*): ln B = -0.98, f_95=0.191` (ref: `+1.66 ± 0.3`). *(`*` = slightly above `1.05` target.)*

### Table 4: Isolated Quadrature Convergence (Fixed `pop1+2g` Median, `PBH-zero, early_2body`)
| `N_s` | `N_sel` | All `GWTC5` `ln B` | All `f_det,95` | Excl. `GW231123` `ln B` | Excl. `GW231123` `f_det,95` |
|---:|---:|---:|---:|---:|---:|
| `128` | `20,000` | `-3.38` | `0.0583` | `-3.68` | `0.0530` |
| `256` | `30,000` | `-2.17` | `0.1119` | `-2.81` | `0.0976` |
| `512` | `45,000` | `-2.66` | `0.0882` | `-2.85` | `0.0915` |
| `1024` | `60,000` | `-2.37` | `0.1022` | `-2.84` | `0.0934` |

*Note: `all GWTC5` fluctuates across `N_s = 128 → 1024` (`0.0583 → 0.1119 → 0.0882 → 0.1022`, `Δln B = 1.21`) due to tail sampling of `GW231123_135430`, whereas `excl. GW231123` stabilizes tightly at `N_s >= 256` (`f_95 = 0.0915–0.0976`, `Δln B <= 0.04`).*

### Table 5: Implied `f_PBH` (95% CL, `pop1+2g`, zero-spin, `sigma = 0.6`, selected `m_c`)
| `m_c` `[M_sun]` | `f_det,95` (`2body`) | `R_0,95` `[Gpc^-3 yr^-1]` | `f_PBH,95` (`early_2body`) | `f_PBH,95` (`halo_enhanced`) |
|---:|---:|---:|---:|---:|
| `3.0` | `0.010` | `17.25` | `1.17e-3` | `9.0e-4` |
| `6.1` | `0.098` | `28.81` | `2.55e-3` | `1.89e-3` |
| `7.7` | `0.149` | `24.16` | `2.60e-3` | `1.93e-3` |
| `12.3` | `0.089` | `4.13` | `1.01e-3` | `7.9e-4` |
| `19.6` | `0.102` | `1.60` | `7.2e-4` | `5.6e-4` |
| `31.3` | `0.225` | `1.62` | `9.4e-4` | `7.3e-4` |
| `50.1` | `0.126` | `0.55` | `6.3e-4` | `4.9e-4` |
| `80.0` | `0.048` | `0.16` | `4.1e-4` | `3.3e-4` |

### Table 6: 50-Mock Injection–Recovery Calibration (`n = 257`, `m_c = 20 M_sun`, `sigma = 0.6`, `ESS_ABH = 212`, `ESS_PBH = 363`, 12 fixed perturbations around `true_vec`)
| `f_true` | Likelihood | `cov_90` | `cov_95` | `bias_med` | `med f_det,95` | `med ln B` | `P(ln B > 3)` |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0.00` | `split_normal` | `1.00` | `1.00` | `+0.0383` | `0.1008` | `-2.25` | **`0.00`** |
| `0.00` | `mc_corr` | `1.00` | `1.00` | `+0.0469` | `0.1037` | `-0.97` | `0.32` |
| `0.05` | `split_normal` | `0.98` | `1.00` | `+0.0523` | `0.1666` | `+1.91` | `0.44` |
| `0.05` | `mc_corr` | `1.00` | `1.00` | `+0.0532` | `0.1661` | `+8.96` | `0.78` |
| `0.15` | `split_normal` | `1.00` | `1.00` | `+0.0462` | `0.2675` | `+16.78` | `1.00` |
| `0.15` | `mc_corr` | `1.00` | `1.00` | `+0.0475` | `0.2673` | `+30.35` | `1.00` |

*(Mock baseline reflects the pre-refinement `pop1+2g` median `m_max1=80.3, r_2=0.029, alpha=3.471, kappa=4.42`, within `0.001–0.2` of the final `R_hat=1.022` fit.)*

---

## 3. Limitations & What Remains Open

1. **Summary-level GWOSC JSON likelihoods (no full Zenodo PE/injection HDF5s):** Zenodo returned HTTP 403 and was not bypassed. Omitting true `(m_1, m_2, chi_eff, z)` event covariances produces a `1.96×` spread in `f_det,95` across assumed likelihood shapes (`0.103–0.202`) and a `+0.038–0.053` conservative median bias in mock projection tests.
2. **Rigid parametric `pop1+2g` and analytic PBH surrogates:** `pop1+2g` fixes `mu_high=33.5, sig_high=4.2, mu_chi2=0.14, sig_chi2=0.28` and omits `3g` mergers, pulling `m_max1` to `80.1 M_sun` (`77.8` excl. `GW231123`) vs `54.2^{+7.7}_{-7.2}` in `2607.01121` and `r_2 = 0.030` (`f_merger = 6.1%`) vs `23^{+17}_{-11}%`. As diagnosed above, this rigidity plus `PBH-zero`'s `0.04` spin width causes `PBH-acc` (`+3.70`) and `sigma=0.3` (`+6.99`) to absorb astrophysical spin/peak misfits. `PBH-acc` uses an analytic sigmoid surrogate rather than exact numerical `chi(m | z_cut)` tables (`2003.02778`/`2512.03152`), and `halo_enhanced` rescales by `2512.12227`'s `f_PBH = 1` `+50%` factor rather than `f_PBH << 1` self-consistent halo N-body evolution. `PBH` omits early 3-body pairing (`2605.15749` Eq. 12), precessing spin `chi_p`, and eccentricity.
3. **Semi-analytic selection function, `1.6e6` convention, & remaining `R_hat`:** Finn–Chernoff single-IFO `BNS`-range weighting lacks LVK's `FAR`-calibrated `end_o4_imr_inj.h5` injections; the `1.6e6` half-plane convention (`m_1 >= m_2`) may be up to `1.5–1.6×` conservative on `f_PBH,95`; and `gaussian` (`1.067`) and `O1_O4a` (`1.104/1.149`) sit slightly above `1.05` (all core `GWTC5` / `GWTC6_ext` runs are `1.022–1.046`).
4. **Conclusive resolution** requires re-running this joint `(m_1, q, chi_eff, chi_p, e, z)` mixture with full `GWTC-5/6` PE posterior samples, official `FAR`-calibrated injection sets, flexible nonparametric `pop1+2g+3g` foregrounds, free low-mass tapers `(m_min, delta_m)`, and exact numerical accretion/halo PBH templates.

## 4. Literature Opened & Verified

- `2605.15749v2` (Andrés-Carcasona et al. 2026, HTML/txt): Eq. (11) pairing rate & `psi(m)`, Table 1 priors, Table 2 Bayes factors (`+30.5 ± 0.3` vs `+1.66 ± 0.3`), `f_PBH ~ 10^-3` (`sigma=0.6`), `⟨m⟩=8.06 M_sun` `f_PBH=7.3e-4`.
- `2607.01121` (HTML/txt): `259` GWTC-5 BBHs, `f_merger ≡ r_2 / ((1-r_2)/2) = 23^{+17}_{-11}%`, `m_max,1 = 54.2^{+7.7}_{-7.2} M_sun`, Bhattacharyya `~0.95`.
- `2605.27226` (LVK GWTC-5.0 Pop, HTML/txt): BBH rate `27.5–49.4 Gpc^-3 yr^-1` at `z = 0.2`, `267` CBCs, `GW231123_135430` `< 200 M_sun`.
- `2512.12227` (Aljaf & Cholis, HTML/txt): unperturbed binaries `~20%` at `z ~ 1` / `~10%` at `z = 0`; total halo-enhanced rate `~50%` higher at `z <= 2` (`f_PBH = 1`).
- `2512.03152` (Berti et al. 2025, HTML/txt): GWTC-4.0 mass-spin formation channels and accretion-spin PBH modeling.
- `2003.02778` (De Luca et al. 2020, txt): PBH accretion spin evolution.
- `2105.03349` and `2502.00144` (arXiv abstract pages opened).
- `2012.02786v2` (Hütsi et al. 2021): cited in `2605.15749` App. A for `S_1, S_2` (independently verified against `arxiv.org/html/2012.02786v2` in `work/verify/PC-014743/report.md`).

## 5. Figures & Files

- `work/PC-014743/figs/fig1_catalog_and_models.png`: `GWTC5` `(m_1, chi_eff)` scatter, `p(z)` vs `boost ∈ {0.85, 1.00, 1.15}`, and `m_1` models (`PL+2P`, `pop1+2g`, `PBH`).
- `work/PC-014743/figs/fig2_fdet_bounds_and_fpbh.png`: Core 8-model `f_det` 90/95% CL bounds, `sigma`/`z_cut` sweeps, and implied `f_PBH,95(m_c)`.
- `work/PC-014743/figs/fig3_sensitivity_and_mocks.png`: Shape/`boost`/`GW231123`/`GWTC6_ext` sensitivities, `O1_O4a` Table 2 benchmark, and 50-mock empirical coverage.
- Scripts & outputs: `build_catalog.py`, `catalog_dedup.json`, `selection_and_models.py`, `hierarchical_inference.py`, `inference_results.json`, `mock_validation.py`, `mock_validation.json`, `make_figures.py`.
