# PC-014743: Primordial Contribution to Stellar-Mass BBH Detections

**Verdict:** `partial` (summary-level GWOSC JSON posteriors reweighted by the standard LVK PE prior — full Zenodo PE/injection HDF5 files returned HTTP 403 and were respected without bypassing; analytic accretion-spin and `f_PBH=1` halo-enhancement surrogates used).

## Executive Summary

We perform a joint hierarchical Bayesian inhomogeneous-Poisson mixture inference on `(m_1, q, chi_eff, z)` using deduplicated **GWOSC** catalogs (`GWTC-2.1-confident`, `3-confident`, `4.0`, `5.0`, `6.0`; zero `commonName` overlaps, `480` unique entries — `GWTC-2.1` already incorporates the `10` O1/O2 BBHs). On every event posterior sample, the population density is divided by the standard LVK parameter-estimation prior in source-frame coordinates,

$$\pi_{\rm PE}(m_1, q, \chi_{\rm eff}, z) \propto m_1 (1+z)^2 \cdot \frac{1}{1+z}\frac{dV_c}{dz} \cdot \pi_{\rm iso}(\chi_{\rm eff} \mid q, a_{\max}=0.99),$$

reflecting uniform detector-frame component masses, a uniform-in-comoving-volume and source-frame-time redshift prior (`GWTC-2.1/3` `mixed_cosmo` and `GWTC-4/5/6` `UniformSourceFrame`, cf. `2605.27226` Sec. II.3), and isotropic component spins with uniform magnitudes $a_{1,2}\sim U(0, 0.99)$ (exact Callister `2104.09508` Eq. 10 / App. B.2; omitted for spin-marginalized events and spinless runs). Selection efficiencies $\xi(\Lambda)$ are evaluated with a 50/50 mixture importance-sampling pool (`N_sel = 45,000`, `ESS > 1,200`, satisfying Farr 2019 `> 4 N_obs`). Every MCMC run across the entire study (all 15 runs, including `gaussian` and `O1_O4a`) converges with split-chain $\hat{R} \le 1.049$ (`1.012–1.049`).

On the primary **`GWTC5` sample (`n = 257` BBHs, `9` missing `chi_eff` kept and spin-marginalized)** with un-tuned single-IFO BNS-range selection calibration (`NET_SNR_BOOST = 1.00`, 2-IFO coincident `T_obs = 2.30 yr`), zero-PBH foreground fits reproduce both the **`GWTC-5.0` local merger rate `27.5–49.4 Gpc^-3 yr^-1` at `z = 0.2`** (`2605.27226`) and the LVK redshift evolution slope: **`PL+2P` gives `R(0.2) = 34.3 Gpc^-3 yr^-1`, `kappa = 3.34 [2.25, 4.33]`, `mu_chi = 0.055`, `sig_chi = 0.122` (`R_hat = 1.026`); remnant-linked `pop1+2g` gives `R(0.2) = 27.5 Gpc^-3 yr^-1`, `kappa = 2.80 [1.73, 3.89]`, `r_2 = 0.066 [0.034, 0.104]` (`f_merger = 0.141`, inside `2607.01121`'s `23^{+17}_{-11}%`), `mu_chi1 = 0.064`, `sig_chi1 = 0.080` (`R_hat = 1.021`)**, outperforming `PL+2P` by `Δmax ln L = +18.07`.

1. **Detected catalog fraction `f_det` (primary observable) across all 8 core models (`sigma_PBH = 0.6`, `z_cut = 15` for `acc`):**
   - **All 8 core models — both zero-spin and accretion-spun-up (`z_cut = 15`) — now yield negative Bayes factors (`-2.91 <= ln B <= -0.69`), compatible with zero primordial detections:**
     - **4 zero-spin PBH models:** `ln B = -2.91` to `-2.81`, `f_det < 0.083–0.089` (90% CL) and **`f_det < 0.101–0.115` (95% CL)** (`PL+2P`: `0.102 / 0.101`; `pop1+2g`: `0.115 / 0.112` for `early_2body / halo_enhanced`).
     - **4 accretion-spun-up PBH models (`z_cut = 15`, analytic surrogate for `2003.02778`/`2512.03152`):** `ln B = -1.58` to `-0.69`, `f_det < 0.095–0.122` (90% CL) and **`f_det < 0.113–0.141` (95% CL)** (`PL+2P`: `-0.69 / -0.78`, `f_det,95 = 0.141 / 0.140`; `pop1+2g`: `-1.53 / -1.58`, `f_det,95 = 0.114 / 0.113`), all peaking weakly at `m_c = 39.6 M_sun` rather than `7.7 M_sun`.
   - **Revised diagnosis of positive Bayes factors (`PBH-acc` vanishing at `z_cut = 15`; residual `sigma = 0.3` and `z_cut = 10`):**
     - Dividing by the zero-peaked isotropic spin prior $\pi_{\rm iso}(\chi_{\rm eff} \mid q)$ removes the artificial zero-spin compression of both astrophysical foregrounds (`pop1+2g` widens from `mu_chi1 = 0.017, sig_chi1 = 0.055` to `0.064, 0.080` and `r_2` rises from `0.030` to `0.066`; `PL+2P` widens to `0.055, 0.122`). Because `pop1` (`0.064 +/- 0.080`) now directly matches `GWTC5`'s `m_1 < 15 M_sun` spins (`n = 51`, mean `+0.076`, std `0.068`), the low-mass spin-width tension that previously produced positive `PBH-acc (z_cut = 15)` Bayes factors disappears (`ln B` becomes `-1.53` on `pop1+2g` and `-0.69` on `PL+2P`).
     - Positive Bayes factors survive only in two extreme hyperparameter regimes in the sweeps, and both diagnose astrophysical foreground misfit:
       - **Narrow width `sigma = 0.3` (zero-spin, `early_2body`):** `ln B = +1.76`, `f_det,95 = 0.294` (`pop1+2g`) and `ln B = +1.50`, `f_det,95 = 0.179` (`PL+2P`). In both foregrounds, `lnB_by_mc` is **bimodal right on the two astrophysical mass peaks** (`pop1+2g`: `+0.70 @ 7.7`, `+1.20 @ 9.7`, `+4.36 @ 31.3`, `+1.09 @ 39.6 M_sun` vs `-2.38` to `-2.92` in between; `PL+2P`: `+3.26 @ 7.7`, `+3.52 @ 9.7`, `+1.77 @ 31.3 M_sun` vs `-1.79` to `-2.58` in between), absorbing residual peak-shape misfit.
       - **Strong accretion `z_cut = 10` (`sigma = 0.6`, `early_2body`):** yields `ln B = +6.93` (`f_det,95 = 0.146`, broad ridge `6.1–39.6 M_sun`) on single-spin-component `PL+2P`, but collapses by `Δln B = -5.83` down to weak **`ln B = +1.10`** (`f_det,95 = 0.148`, `best_mc = 7.7 M_sun`) once hierarchical `pop1+2g` models the high-spin 2g subpopulation.
   - **Width `sigma` and accretion cutoff `z_cut` still govern model dependence:** `sigma ∈ {0.3, 0.6, 1.0}` swings `pop1+2g` `ln B` by `5.48` (`+1.76 → -2.81 → -3.72`, `f_det,95: 0.294 → 0.115 → 0.039`); `z_cut ∈ {10, 15, 20, 30}` swings `pop1+2g` `ln B` by `3.68` (`+1.10 → -1.53 → -0.86 → -2.58`, `f_det,95: 0.148 → 0.114 → 0.187 → 0.136`) and `PL+2P` by `9.67` (`+6.93 → -0.69 → -0.91 → -2.75`).
   - **Halo-enhanced PBH redshift evolution (`2512.12227` `+50%` at `z <= 2` surrogate):** shifts `f_det,95` by `<= 0.003` and `|Δln B| <= 0.10`, while tightening **implied `f_PBH,95`** by `~18–24%` (`1.50^{-37/53} ≈ 0.75`).
2. **Implied `f_PBH` (95% CL, `pop1+2g`, zero-spin, `sigma = 0.6`):** `early_2body` yields **`f_PBH < 1.10e-3` (`3.0 M_sun`), `1.47e-3` (`6.1`), `1.62e-3` (`7.7`), `9.7e-4` (`12.3`), `7.7e-4` (`19.6`), `7.0e-4` (`31.3`), `4.0e-4` (`50.1`), `3.0e-4` (`80.0 M_sun`)**; `halo_enhanced` tightens these to `8.5e-4`–`2.4e-4` (peaking `1.23e-3` at `7.7 M_sun`), matching the `~10^-3` scale of `2605.15749`.
   - *Symmetry-factor convention:* integrating `q ∈ [0.05, 1.0]` (`m_1 >= m_2`) directly with the `1.6e6` prefactor yields `1.86 Gpc^-3 yr^-1` at `f_PBH = 1e-3, m_c = 30 M_sun, sigma = 0.6` (a factor `2` lower in `R_0` than full-plane `3.72`, i.e., up to `~1.5–1.6×` conservative on `f_PBH,95` if `1.6e6` denotes the full-plane prefactor; exact `C(f)` from `2012.02786` Eq. 24 shifts `f_PBH,95` by `<= 2.4%`).
3. **PE-prior, likelihood-shape, catalog, selection-threshold, and outlier sensitivities (`pop1+2g`, PBH-zero, `early_2body`):**
   - **PE-prior sensitivity:** `cosmo` (`ln B = -2.81, f_det,95 = 0.115, kappa = 2.80`) and `dL2` (`-2.82, 0.114`) give virtually identical PBH bounds, while `dL2` drives `kappa = -0.69` (empirically confirming GWOSC summary posteriors are `cosmo`/`UniformSourceFrame`-reweighted rather than raw `d_L^2`); `src_mass_cosmo` gives `-2.81, 0.092` (`kappa = 4.24`); omitting the isotropic spin prior (`cosmo_flatchi`) relaxes the bound to `ln B = +0.02, f_det,95 = 0.191`, showing $\pi_{\rm iso}(\chi_{\rm eff} \mid q)$ is the primary driver of the PE-prior tightening; completely omitting $\pi_{\rm PE}$ (`none`, with the upgraded high-ESS selection pool) gives `ln B = -1.20, f_det,95 = 0.139` (`kappa = 5.47`).
   - **Summary-likelihood shape:** all 4 shapes (`R_hat = 1.012–1.044`) give negative Bayes factors (`-2.96` to `-2.70`) and narrow the `f_det,95` spread to `1.36×` (`0.084` `mc_corr`, `0.091` `gaussian`, `0.100` `student_t5`, `0.115` `split_normal`).
   - **Selection-threshold sweep (`boost ∈ {0.85, 1.00, 1.15}`, `R_hat = 1.021–1.044`):** `R(0.2) = 52.0 / 27.5 / 19.2 Gpc^-3 yr^-1`, `kappa = 7.35 / 2.80 / -0.39`, with stable `ln B = -2.41 / -2.81 / -2.91` and `f_det,95 = 0.100 / 0.115 / 0.108`.
   - **`GWTC6_ext` (`n = 324`, `R_hat = 1.027`):** `ln B = -2.43`, `f_det < 0.095 (90%) / < 0.114 (95%)`.
   - **Excluding `GW231123_135430` (`n = 256`, `R_hat = 1.029`):** `ln B = -2.90`, `f_det,95 = 0.101` (`m_max,1` shifts `77.1 → 71.2 M_sun`).
   - **`O1_O4a` spinless `PL+2P` vs `2605.15749` Table 2:** reproduces the sharp collapse cleanly with converged chains (`ln B = +10.73`, `R_hat = 1.047`, `f_det,95 = 0.262`, with `GW200210_092254` + `m_2 >= 2` + free `m_min, delta_m`, `n = 156`, dropping to **`-0.02`**, `R_hat = 1.049`, `f_det,95 = 0.228`, excluding `GW200210_092254` with `m_min = 5 M_sun`, `n = 153`; ref: `+30.5 ± 0.3 → +1.66 ± 0.3`).
4. **50-mock PE-prior injection–recovery calibration (`n = 257`, `m_c = 20 M_sun`, `sigma = 0.6`, mock posteriors generated under $\pi_{\rm PE}^{\rm cosmo}$ via exact Bayes' theorem importance resampling, median mock PE `ESS = 1,782`):**
   - **Direct test of the PE-prior correction (unprojected mock PE samples):**
     - `full_pe_corrected` (dividing by $\pi_{\rm PE}$): **unbiased** (`bias_med = +0.0175 / +0.0029 / -0.0010` at `f_true = 0.00 / 0.05 / 0.15`), well-calibrated coverage (`cov_90 = 0.94–1.00`, `cov_95 = 0.94–1.00`), `med_f95 = 0.077 / 0.126 / 0.230`, and **`0%` false-positive rate (`ln B > 3`) at `f_true = 0.00`** (`med_lnB = -3.13`).
     - `full_pe_uncorrected` (omitting $\pi_{\rm PE}$ division): strongly biased positive (`bias_med = +0.074 to +0.088`), doubles `med_f95` at `f_true = 0.00` (`0.155` vs `0.077`), inflates `med_lnB` by `+2.25 to +8.84`, and yields `10%` false positives at `f_true = 0.00`.
   - **Residual summary-projection error under PE-prior posteriors (projected to GWOSC medians + 90% CIs, then divided by $\pi_{\rm PE}$):**
     - Both `split_normal` and `mc_corr` preserve **100% conservative coverage (`cov_90 = cov_95 = 1.00`)** across all `f_true`, so summary-based upper limits do not under-cover.
     - However, dropping `(m_1, m_2)` and `(q, chi_eff)` correlations before dividing by $\pi_{\rm PE}$ introduces substantial positive bias (`+0.094 to +0.106` for `split_normal`, `+0.109 to +0.118` for `mc_corr`), inflating null `med_f95` (`0.178 / 0.188`) and producing elevated mock false-positive rates (`42% / 66%` at `f_true = 0.00` when ABH hyperparameters are held near `true_vec` rather than refit per catalog). Thus summary-based positive Bayes factors cannot be treated as detections, reinforcing `verdict: "partial"` and the need for full released PE samples.

---

## 1. Data & Methodology

- **Catalogs (`build_catalog.py` → `catalog_dedup.json`):** Deduplicated GWOSC summaries loaded in order **`GWTC-2.1-confident` [54, includes the `10` O1/O2 BBHs], `GWTC-3-confident` [35], `GWTC-4.0` [129], `GWTC-5.0` [161], `GWTC-6.0` [101]** (`0` `commonName` overlaps across `2.1–6.0`). Subsets: `O1_O4a` (`153`), `O1_O4a_m2_w200210` (`156`, incl. `GW190917_114630`, `GW190814`, `GW200210_092254`), `GWTC5` (`257`, `9` lacking `chi_eff` kept and spin-marginalized; cf. `259` in `2607.01121` and `267` total CBCs in `2605.27226`), and `GWTC6_ext` (`324`, `13` lacking `chi_eff`). `catalog_dedup.json` is included in this folder so all inference, mock calibration, and figure scripts reproduce directly without network access.
- **Parameter-estimation prior reweighting (`selection_and_models.py`, `hierarchical_inference.py`):**
  For each event $i$, the hierarchical likelihood integral $\int \mathcal{L}(d_i \mid \theta) p_{\rm pop}(\theta \mid \Lambda)\, d\theta$ is approximated via importance sampling over $N_s$ posterior draws $\{\theta_{ij}\}_{j=1}^{N_s} \sim p(\theta \mid d_i) \propto \mathcal{L}(d_i \mid \theta)\pi_{\rm PE}(\theta)$ as
  $$I_i(\Lambda) \propto \frac{1}{N_s} \sum_{j=1}^{N_s} \frac{p_{\rm pop}(\theta_{ij} \mid \Lambda)}{\pi_{\rm PE}(\theta_{ij})}.$$
  Because Zenodo PE HDF5 URLs returned HTTP 403 and were respected without bypassing, we reconstruct single-event posterior draws from GWOSC summary medians and 90% CIs (filtered to $|\chi_{\rm eff}| < a_{\max} - 10^{-3}$) and divide by the standard LVK PE prior in source-frame $(m_1, q, \chi_{\rm eff}, z)$ coordinates (`mode = "cosmo"`, default):
  $$\pi_{\rm PE}^{\rm cosmo}(m_1, q, \chi_{\rm eff}, z) \propto \underbrace{m_1 (1+z)^2}_{\left|\frac{\partial(m_{1,\det},m_{2,\det})}{\partial(m_1,q)}\right|} \cdot \underbrace{\frac{1}{1+z}\frac{dV_c}{dz}}_{\text{UniformSourceFrame}} \cdot \pi_{\rm iso}(\chi_{\rm eff} \mid q, a_{\max}),$$
  where $\pi_{\rm iso}(\chi_{\rm eff} \mid q, a_{\max})$ is the exact analytic conditional prior for isotropic spin orientations and uniform magnitudes $a_{1,2} \sim U(0, a_{\max})$ (`2104.09508` Eq. 10 / App. B.2, evaluated via exact scale invariance $\frac{1}{a_{\max}}\pi_{\rm iso}(|\chi_{\rm eff}|/a_{\max} \mid q, 1)$ and verified against 1D numerical quadrature to `2.2e-14`; `a_max = 0.99`, matching LVK Bilby BBH defaults; `a_max = 1.0` shifts `f_det,95` by `<= 0.002` and `ln B` by `~0.05`). For events missing `chi_eff` (`9` in `GWTC5`, `13` in `GWTC6_ext`) and spinless `O1_O4a` runs, both $p_{\rm pop}(\chi_{\rm eff})$ and $\pi_{\rm iso}(\chi_{\rm eff} \mid q)$ are omitted (marginalized over $\chi_{\rm eff}$). Four alternative prior modes (`dL2` using $d_L^2\, dd_L/dz$, `src_mass_cosmo` without $(1+z)^2$, `cosmo_flatchi` with flat $\chi_{\rm eff}$, and uncorrected `none`) are run in full MCMC as sensitivity checks.
- **Selection function (`selection_and_models.py`):** Planck18 cosmology (`t_0 = 13.791 Gyr`), analytic aLIGO PSD (`Ajith 2011`), exact GR QNM-calibrated PhenomA frequencies (`f_1=0.0380, f_2=0.0879, sigma=0.0137, f_3=0.1180 c^3/(G M_tot)`), and exact Monte Carlo Finn–Chernoff antenna CDF (`horizon/range = 2.2658`). Observing times are 2-IFO coincident estimates (`O1: 0.13, O2: 0.32, O3a: 0.41, O3b: 0.36, O4a: 0.46, O4b: 0.62, O4c: 0.65 yr`; `f_det` is invariant to overall `T_obs`). `build_selection_pool` uses a 50/50 mixture importance proposal in `chi_eff` (`U(-1,1) + TruncNorm(0, 0.12)`) and `z` (`U(0.002,1.8) + U(0.002,0.65)`), raising `ESS_sel` at `N_sel = 45,000` above `1,200` for both `pop1+2g` and narrow-spin `PBH-zero`/`PBH-acc` (verified against a `300,000`-sample uniform reference to `< 0.4%`).
- **Population models:**
  - *Astrophysical:* `PL+2P` (`m_min=5, delta_m=3.5, m_max=200 M_sun`, `beta_q=1.1`, truncated-Gaussian `chi_eff`, `(1+z)^kappa`) vs remnant-linked `pop1+2g` (smooth-capped `pop1` at `m_max1 ∈ [40, 88]` + `0.95*(m1+m2)` convolved `pop2` with `mu_chi2=0.14, sig_chi2=0.28, beta_q2=1.8`; `f_merger ≡ 2 r_2 / (1 - r_2)` follows `2607.01121`).
  - *Primordial:* `2605.15749` Eq. (11) early 2-body pairing kernel (`M^{-32/37} eta^{-34/37} psi(m1) psi(m2) / (m1 m2)`, integrated over `m1 >= m2` in `[1, 200] M_sun`), log-normal `m_c ∈ [3, 80] M_sun` (15 log-spaced points, log-uniform prior). `PBH-zero` uses a `sigma_chi = 0.04` thermal floor; `PBH-acc` uses an analytic sigmoid surrogate for `chi(m | z_cut)` with exact isotropic trapezoid `p(chi_eff | chi_1, chi_2, q)`. `early_2body` uses `(t/t_0)^{-34/37}`; `halo_enhanced` multiplies by `1 + 0.50 exp(-(z/2)^2)` (`2512.12227`, `f_PBH = 1` upper-bound shape surrogate). Rate-to-`f_PBH` inversion uses `2605.15749` Eq. (11) with mass-dependent `S_1` and `S_2(z=0)` (`2012.02786` Eqs. 2, 7; `C(f)` shifts `f_PBH,95` by `<= 2.4%`).
- **Inference (`hierarchical_inference.py`):** Exact importance-sampling marginalization over `(f_det, log m_c, Lambda_ABH)` using `L-BFGS-B` MAP polish + adaptive Haario warm-up + 4 independent production RWM chains with up to 4 pooled-covariance refinement rounds (`N_s = 384`, `N_sel = 45,000`). **All 15 MCMC runs achieved split-chain `R_hat = 1.012–1.049 <= 1.05`.** Runtime on 2 CPU cores: `1761.4 s` inference + `472.4 s` mocks.

---

## 2. Core Results

### Table 1: ABH-Only Zero-PBH Benchmarks (`GWTC5`, `n = 257`, `boost = 1.00`, LVK `cosmo` PE prior)
| Model | `R_hat` | `R(z=0.2)` `[Gpc^-3 yr^-1]` | Key medians (90% CI) | `max ln L` |
|---|---:|---:|---|---:|
| `PL+2P` | **`1.026`** | **`34.3`** (ref: `27.5–49.4`) | `alpha=3.51, lam=0.089, mu_low=10.99, mu_high=35.26, sig_high=4.81, kappa=3.34 [2.25,4.33], mu_chi=0.055, sig_chi=0.122` | `-2516.48` |
| `pop1+2g` | **`1.021`** | **`27.5`** (ref: `27.5–49.4`) | `alpha=3.29, r_2=0.066 [0.034,0.104] (f_merger=0.141), m_max1=77.1 [67.5,86.9], kappa=2.80 [1.73,3.89], mu_chi1=0.064, sig_chi1=0.080` | **`-2498.41`** |
| `pop1+2g` excl. `GW231123` (`n=256`) | **`1.029`** | — | `r_2=0.069 (f_merger=0.149), m_max1=71.2 [59.5,84.4], kappa=2.89` (`ln B=-2.90, f_det,95=0.101`) | — |

### Table 2: Core 8-Model Matrix (`GWTC5`, `n = 257`, `sigma_PBH = 0.6`, `z_cut = 15` for `acc`, LVK `cosmo` PE prior)
| Foreground | PBH Spin | PBH `z`-evol. | `ln B_{PBH+ABH vs ABH}` | `f_det` 90% CL | `f_det` 95% CL | Best `m_c` `[M_sun]` |
|---|---|---|---:|---:|---:|---:|
| `PL+2P` | `zero` | `early_2body` | **`-2.90`** | `0.083` | **`0.102`** | `9.7` |
| `pop1+2g` | `zero` | `early_2body` | **`-2.81`** | `0.089` | **`0.115`** | `31.3` |
| `PL+2P` | `zero` | `halo_enhanced` | **`-2.91`** | `0.083` | **`0.101`** | `9.7` |
| `pop1+2g` | `zero` | `halo_enhanced` | **`-2.83`** | `0.087` | **`0.112`** | `31.3` |
| `PL+2P` | `acc` | `early_2body` | **`-0.69`** | `0.122` | **`0.141`** | `39.6` |
| `pop1+2g` | `acc` | `early_2body` | **`-1.53`** | `0.097` | **`0.114`** | `39.6` |
| `PL+2P` | `acc` | `halo_enhanced` | **`-0.78`** | `0.121` | **`0.140`** | `39.6` |
| `pop1+2g` | `acc` | `halo_enhanced` | **`-1.58`** | `0.095` | **`0.113`** | `39.6` |

### Table 3: Sweeps, PE-Prior Sensitivity, Systematics, and Benchmarks
- **Width sweep (`zero, early_2body`):**
  - `pop1+2g`: `sigma=0.3: ln B=+1.76, f_95=0.294` (bimodal on astro peaks: `+0.70@7.7, +1.20@9.7, +4.36@31.3, +1.09@39.6`); `0.6: -2.81, 0.115`; `1.0: -3.72, 0.039`.
  - `PL+2P`: `sigma=0.3: ln B=+1.50, f_95=0.179` (`+3.26@7.7, +3.52@9.7, +1.77@31.3`); `0.6: -2.90, 0.102`; `1.0: -3.95, 0.033`.
- **Accretion cutoff (`acc, sigma=0.6, early_2body`):**
  - `pop1+2g`: `z_cut=10: +1.10, f_95=0.148 (mc=7.7)`; `15: -1.53, 0.114 (39.6)`; `20: -0.86, 0.187 (31.3)`; `30: -2.58, 0.136 (31.3)`.
  - `PL+2P`: `z_cut=10: +6.93, f_95=0.146 (mc=9.7)`; `15: -0.69, 0.141 (39.6)`; `20: -0.91, 0.164 (39.6)`; `30: -2.75, 0.106 (9.7)`.
- **PE-prior sensitivity (`GWTC5, pop1+2g, PBH-zero, early_2body`):**
  - `cosmo` (default, `R_hat=1.021`): `R(0.2)=27.5, kappa=+2.80, r_2=0.066, ln B=-2.81, f_95=0.115`.
  - `dL2` (`nocosmo`, `1.035`): `R(0.2)=26.8, kappa=-0.69, r_2=0.116, ln B=-2.82, f_95=0.114`.
  - `src_mass_cosmo` (`1.025`): `R(0.2)=30.0, kappa=+4.24, r_2=0.050, ln B=-2.81, f_95=0.092`.
  - `cosmo_flatchi` (`1.032`): `R(0.2)=29.7, kappa=+3.02, r_2=0.027, ln B=+0.02, f_95=0.191`.
  - `none` (uncorrected, high-ESS pool, `1.035`): `R(0.2)=27.6, kappa=+5.47, r_2=0.023, ln B=-1.20, f_95=0.139`.
- **Shape sensitivity (`pop1+2g, zero, early_2body`):** `split_normal (R_hat=1.021): -2.81, 0.115`; `mc_corr (1.044): -2.96, 0.084`; `gaussian (1.044): -2.70, 0.091`; `student_t5 (1.012): -2.92, 0.100`.
- **Selection boost (`pop1+2g, zero, early_2body`):** `0.85 (R_hat=1.044): R(0.2)=52.0, kappa=7.35, -2.41, 0.100`; `1.00 (1.021): 27.5, 2.80, -2.81, 0.115`; `1.15 (1.035): 19.2, -0.39, -2.91, 0.108`.
- **`GWTC6_ext` (`n=324, R_hat=1.027`):** `ln B = -2.43`, `f_det < 0.095 (90%) / < 0.114 (95%)`.
- **`O1_O4a` spinless `PL+2P` vs `2605.15749` Table 2:** `w/ GW200210 + m_2>=2 + free m_min, delta_m (n=156, R_hat=1.047): ln B = +10.73, f_95=0.262` (ref: `+30.5 ± 0.3`); `excl. GW200210, m_min=5 (n=153, R_hat=1.049): ln B = -0.02, f_95=0.228` (ref: `+1.66 ± 0.3`).

### Table 4: Isolated Quadrature Convergence (Fixed `pop1+2g` Median, `PBH-zero, early_2body`, PE-Prior Corrected)
| `N_s` | `N_sel` | All `GWTC5` `ln B` | All `f_det,95` | Excl. `GW231123` `ln B` | Excl. `GW231123` `f_det,95` |
|---:|---:|---:|---:|---:|---:|
| `128` | `20,000` | `-3.28` | `0.0646` | `-3.34` | `0.0645` |
| `256` | `30,000` | `-3.08` | `0.0781` | `-3.15` | `0.0768` |
| `512` | `45,000` | `-3.35` | `0.0640` | `-3.41` | `0.0639` |
| `1024` | `60,000` | `-3.21` | `0.0687` | `-3.29` | `0.0685` |

*With the mixture importance-sampling selection pool (`ESS > 1,200`) and PE-prior reweighting, both `all GWTC5` and `excl. GW231123` stabilize tightly across `N_s = 128 → 1024` (`Δln B <= 0.27`, `f_det,95 = 0.064–0.078`).*

### Table 5: Implied `f_PBH` (95% CL, `pop1+2g`, zero-spin, `sigma = 0.6`, selected `m_c`)
| `m_c` `[M_sun]` | `f_det,95` (`2body`) | `R_0,95` `[Gpc^-3 yr^-1]` | `f_PBH,95` (`early_2body`) | `f_PBH,95` (`halo_enhanced`) |
|---:|---:|---:|---:|---:|
| `3.0` | `0.010` | `15.75` | `1.10e-3` | `8.5e-4` |
| `6.1` | `0.050` | `13.38` | `1.47e-3` | `1.12e-3` |
| `7.7` | `0.083` | `12.56` | `1.62e-3` | `1.23e-3` |
| `12.3` | `0.082` | `3.82` | `9.7e-4` | `7.5e-4` |
| `19.6` | `0.113` | `1.77` | `7.7e-4` | `6.0e-4` |
| `31.3` | `0.148` | `1.02` | `7.0e-4` | `5.5e-4` |
| `50.1` | `0.063` | `0.25` | `4.0e-4` | `3.2e-4` |
| `80.0` | `0.029` | `0.09` | `3.0e-4` | `2.4e-4` |

### Table 6: 50-Mock PE-Prior Injection–Recovery Calibration (`n = 257`, `m_c = 20 M_sun`, `sigma = 0.6`, `ESS_ABH = 1904`, `ESS_PBH = 2243`, Mock PE `ESS_med = 1782`)
| `f_true` | Recovery Pipeline | `cov_90` | `cov_95` | `bias_med` | `med f_det,95` | `med ln B` | `P(ln B > 3)` |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0.00` | `full_pe_corrected` (div $\pi_{\rm PE}$) | `1.00` | `1.00` | **`+0.0175`** | `0.0769` | `-3.13` | **`0.00`** |
| `0.00` | `full_pe_uncorrected` (no div) | `1.00` | `1.00` | `+0.0741` | `0.1553` | `-0.88` | `0.10` |
| `0.00` | `split_normal` (summary + div) | `1.00` | `1.00` | `+0.1056` | `0.1780` | `+1.50` | `0.42` |
| `0.00` | `mc_corr` (summary + div) | `1.00` | `1.00` | `+0.1172` | `0.1878` | `+4.87` | `0.66` |
| `0.05` | `full_pe_corrected` (div $\pi_{\rm PE}$) | `0.94` | `0.94` | **`+0.0029`** | `0.1258` | `-1.82` | `0.06` |
| `0.05` | `full_pe_uncorrected` (no div) | `0.98` | `1.00` | `+0.0817` | `0.2150` | `+2.74` | `0.46` |
| `0.05` | `split_normal` (summary + div) | `1.00` | `1.00` | `+0.1043` | `0.2321` | `+6.03` | `0.80` |
| `0.05` | `mc_corr` (summary + div) | `1.00` | `1.00` | `+0.1183` | `0.2425` | `+14.12` | `0.94` |
| `0.15` | `full_pe_corrected` (div $\pi_{\rm PE}$) | `0.94` | `0.96` | **`-0.0010`** | `0.2297` | `+4.79` | `0.66` |
| `0.15` | `full_pe_uncorrected` (no div) | `1.00` | `1.00` | `+0.0876` | `0.3252` | `+13.63` | `1.00` |
| `0.15` | `split_normal` (summary + div) | `1.00` | `1.00` | `+0.0942` | `0.3270` | `+18.57` | `1.00` |
| `0.15` | `mc_corr` (summary + div) | `1.00` | `1.00` | `+0.1090` | `0.3374` | `+34.36` | `1.00` |

*(Mock baseline uses the updated `pop1+2g` posterior median `[3.285, 0.066, 77.1, 10.8, 2.80, 0.064, 0.080, 0.206]` and marginalizes over 12 fixed perturbations around `true_vec` rather than refitting ABH per mock catalog; holding ABH fixed amplifies `med_lnB` and `P(ln B > 3)` for summary-projected mocks relative to full ABH refitting on real data.)*

---

## 3. Limitations & What Remains Open

1. **Summary-level GWOSC JSON posteriors (no full Zenodo PE/injection HDF5s):** Zenodo returned HTTP 403 and was not bypassed. While Table 6 proves that our PE-prior division is unbiased on full mock PE posteriors (`bias = -0.001` to `+0.018`, `cov_95 = 0.94–1.00`, `0%` FP), reconstructing uncorrelated marginal samples from GWOSC summary intervals before dividing by $\pi_{\rm PE}$ leaves a `1.36×` shape spread (`0.084–0.115`), a `±0.01–0.02` finite-sample seed/`a_max` uncertainty (an independent-seed `a_max = 1.0` full-MCMC cross-check on `pop1+2g` gives `zero: ln B = -2.05, f_det,95 = 0.125`; `acc: ln B = +0.43, f_det,95 = 0.134`; flooring $\pi_{\rm iso} \ge 10^{-2}$ shifts MAP `f_det,95` by `<= 0.007`; and a prior-consistent $\chi_{\rm eff}$ reconstruction matching GWOSC percentiles via $\mathcal{L}_{\rm approx}\cdot \pi_{\rm iso}$ raises minimum per-event $N_{\rm eff}$ from `1.0` to `10.7` while confirming negative MAP Bayes factors `zero: -3.10..-2.83`, `acc: -2.19..-2.02` across 3 seeds), and a conservative `+0.094–0.106` positive bias (`cov_95 = 1.00`, `42%` mock FP when ABH is held fixed) in summary-only mocks. A direct joint 10D MCMC over $(\Lambda_{\rm ABH}, f_{\rm det}, \ln m_c)$ on `pop1+2g` also agrees closely with our importance-sampled `zero` ($\sigma = 0.6$) posterior (`f_50 = 0.028, f_90 = 0.084, f_95 = 0.105` vs `0.026, 0.089, 0.115`). Consequently, summary-based positive Bayes factors cannot establish a PBH detection, and full event posterior samples remain essential for sharp, unbiased bounds.
2. **Rigid parametric `pop1+2g` and analytic PBH surrogates:** `pop1+2g` fixes `mu_high=33.5, sig_high=4.2, mu_chi2=0.14, sig_chi2=0.28` and omits `3g` mergers, pulling `m_max1` to `77.1 M_sun` (`71.2` excl. `GW231123`) vs `54.2^{+7.7}_{-7.2}` in `2607.01121` (though `f_merger = 14.1%` now falls inside `2607.01121`'s `23^{+17}_{-11}%`). This rigidity drives the residual positive Bayes factors at narrow `sigma = 0.3` (`+1.76`) and extreme accretion `z_cut = 10` (`+1.10` on `pop1+2g`, `+6.93` on `PL+2P`). `PBH-acc` uses an analytic sigmoid surrogate rather than exact numerical `chi(m | z_cut)` tables (`2003.02778`/`2512.03152`), and `halo_enhanced` rescales by `2512.12227`'s `f_PBH = 1` `+50%` factor rather than self-consistent `f_PBH << 1` halo N-body evolution. `PBH` omits early 3-body pairing (`2605.15749` Eq. 12), precessing spin `chi_p`, and eccentricity.
3. **Semi-analytic selection function & `1.6e6` convention:** Finn–Chernoff single-IFO `BNS`-range weighting lacks LVK's `FAR`-calibrated injection sets; and the `1.6e6` half-plane convention (`m_1 >= m_2`) may be up to `1.5–1.6×` conservative on `f_PBH,95`.
4. **Conclusive resolution** requires re-running this joint `(m_1, q, chi_eff, chi_p, e, z)` mixture with full `GWTC-5/6` PE posterior samples, official `FAR`-calibrated injection sets, flexible nonparametric `pop1+2g+3g` foregrounds, free low-mass tapers `(m_min, delta_m)`, and exact numerical accretion/halo PBH templates.

## 4. Literature Consulted

- `2104.09508` (Callister 2021): *A Thesaurus for Common Priors in Gravitational-Wave Astronomy* — Eq. (3) source/detector-frame Jacobians, Eq. (10) & App. B.2 analytic isotropic `p(chi_eff | q)`.
- `2605.15749v2` (Andrés-Carcasona et al. 2026): Eq. (11) pairing rate & `psi(m)`, App. B hierarchical likelihood with PE-prior division Eq. (13), Table 1 priors, Table 2 Bayes factors (`+30.5 ± 0.3` vs `+1.66 ± 0.3`), `f_PBH ~ 10^-3` (`sigma = 0.6`).
- `2607.01121`: `259` GWTC-5 BBHs, `f_merger ≡ r_2 / ((1-r_2)/2) = 23^{+17}_{-11}%`, `m_max,1 = 54.2^{+7.7}_{-7.2} M_sun`, remnant mass factor `~0.95`.
- `2605.27226` (LVK GWTC-5.0 Pop): Sec. II.3 uniform-in-comoving-volume and source-frame-time PE prior reweighting, BBH rate `27.5–49.4 Gpc^-3 yr^-1` at `z = 0.2`, `267` CBCs, `GW231123_135430` `< 200 M_sun`.
- `2508.18083` (LVK GWTC-4.0 Pop): hierarchical likelihood conventions and BBH redshift/spin benchmarks.
- `2512.12227` (Aljaf & Cholis): unperturbed binaries `~20%` at `z ~ 1` / `~10%` at `z = 0`; total halo-enhanced rate `~50%` higher at `z <= 2` (`f_PBH = 1`).
- `2512.03152` (Berti et al. 2025/2026): GWTC-4.0 mass-spin formation channels and accretion-spin PBH modeling.
- `2003.02778` (De Luca et al. 2020): PBH accretion spin evolution.
- `2012.02786v2` (Hütsi et al. 2021): suppression factors `S_1, S_2` (Eqs. 2, 7, 24).
- `2105.03349` and `2502.00144`: earlier GWTC PBH fraction and abundance studies.

## 5. Figures & Files

- `figs/fig1_catalog_and_models.png`: `GWTC5` `(m_1, chi_eff)` scatter, `p(z)` vs `boost ∈ {0.85, 1.00, 1.15}` (`kappa = 3.34`), and PE-prior-fitted `m_1` models (`PL+2P`, `pop1+2g`, `PBH`).
- `figs/fig2_fdet_bounds_and_fpbh.png`: Core 8-model `f_det` 90/95% CL bounds (PE-prior corrected), `sigma`/`z_cut` sweeps, and implied `f_PBH,95(m_c)`.
- `figs/fig3_sensitivity_and_mocks.png`: Shape / PE-prior / `boost` / `GW231123` / `GWTC6_ext` sensitivities, `O1_O4a` Table 2 benchmark, and 50-mock PE-prior calibration comparing `full_pe_corrected`, `full_pe_uncorrected`, `split_normal`, and `mc_corr`.
- Scripts & outputs: `build_catalog.py`, `catalog_dedup.json`, `selection_and_models.py`, `hierarchical_inference.py`, `inference_results.json`, `mock_validation.py`, `mock_validation.json`, `make_figures.py`.
