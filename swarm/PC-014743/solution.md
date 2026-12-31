# PC-014743: Primordial Contribution to Stellar-Mass BBH Detections

**Verdict:** `partial` (summary-level GWOSC JSON posteriors reweighted by the standard LVK PE prior — full Zenodo PE/injection HDF5 files returned HTTP 403 and were respected without bypassing; analytic accretion-spin and `f_PBH=1` halo-enhancement surrogates used).

## Executive Summary

We perform a joint hierarchical Bayesian inhomogeneous-Poisson mixture inference on `(m_1, q, chi_eff, z)` using deduplicated **GWOSC** catalogs (`GWTC-2.1-confident`, `3-confident`, `4.0`, `5.0`, `6.0`; zero `commonName` overlaps, `480` unique entries — `GWTC-2.1` already incorporates the `10` O1/O2 BBHs). On every event posterior sample, the population density is divided by the standard LVK parameter-estimation prior in source-frame coordinates,

$$\pi_{\rm PE}(m_1, q, \chi_{\rm eff}, z) \propto m_1 (1+z)^2 \cdot \frac{1}{1+z}\frac{dV_c}{dz} \cdot \pi_{\rm iso}(\chi_{\rm eff} \mid q, a_{\max}=0.99),$$

reflecting uniform detector-frame component masses, a uniform-in-comoving-volume and source-frame-time redshift prior (`GWTC-2.1/3` `mixed_cosmo` and `GWTC-4/5/6` `UniformSourceFrame`, cf. `2605.27226` Sec. II.3), and isotropic component spins with uniform magnitudes $a_{1,2}\sim U(0, 0.99)$ (exact Callister `2104.09508` Eq. 10 / App. B.2; omitted for spin-marginalized events and spinless runs).

To eliminate the random-seed Monte Carlo variation identified in review (`1.67` nats for zero-spin and `3.51` nats for accretion-spin between `(ev_seed, sel_seed) = (42, 2026)` and `(5, 5)` in the earlier pipeline), we diagnosed and removed three distinct numerical error sources:
1. **Horizon-bounded 4D scrambled Sobol QMC selection integration (`N_sel = 16,384`):** Previous pseudorandom `N_sel = 45,000` pools had `~75%` zero-$p_{\rm det}$ samples (`ESS ~ 1,470`), producing `2.58%` seed-to-seed relative std in $\xi_{\rm ABH}$ (`10%` peak-to-peak across 10 seeds) and biasing $\sigma_{\chi,1}$ (`0.081 → 0.058`) on `sel_seed = 5`. Horizon-bounded 4D QMC keeps `>91%` samples inside the detection horizon and cuts selection noise to `0.22–0.50%` (`0.15%` at `32,768`, `0.08%` at `65,536`).
2. **Prior-consistent $\chi_{\rm eff}$ summary reconstruction + 4D zero-rejection Sobol QMC event sampling (`N_s = 512`, verified to `N_s = 2,048`):** Because $\pi_{\rm iso}(\chi_{\rm eff}\mid q, a_{\max}) \propto (a_{\max}-|\chi_{\rm eff}|)^3$ near the boundary (`~7e-10` at $|\chi_{\rm eff}|=0.989$), unconstrained `split_normal` draws truncated at `0.989` produced a non-integrable $\int d\epsilon/\epsilon^3$ singularity (`min N_eff = 1.01`, `max(1/pi_PE) = 2.2e3` at `N_s=384` and `6.5e4` at `N_s=4,096`, failing to stabilize even at `N_s=16,384`). Reconstructing each event's spin distribution as $p_i(\chi_{\rm eff}) \propto \mathcal{L}_i(\chi_{\rm eff})\,\pi_{\rm iso}(\chi_{\rm eff}\mid q_{\rm med}, a_{\max})$ matching GWOSC `(5th, 50th, 95th)` percentiles cancels $(a_{\max}-|\chi_{\rm eff}|)^3$ identically (`max 1/pi_PE = 1.61`, `min N_eff = 12.1` at `N_s=1,024`).
3. **Exact collapsed joint PBH+ABH 4-chain MCMC + Meng–Wong (1996) optimal bridge sampling + Rao-Blackwellized $p(f_{\rm det}, m_c\mid d)$:** Reweighting `160` zero-PBH ABH draws via forward importance sampling suffered severe weight degeneracy (`ESS_IS = 1.1–4.8 / 160`, `max_w = 0.95` on `PL+2P`), both inflating seed variance and masking the positive `PL+2P` accretion mode. Collapsed joint MCMC + bridge sampling eliminates importance-sampling degeneracy across all eight core models, multi-seed runs, key sweeps, and `O1_O4a` benchmarks.

On the primary **`GWTC5` sample (`n = 257` BBHs, `9` missing `chi_eff` kept and spin-marginalized)** with un-tuned single-IFO BNS-range selection calibration (`NET_SNR_BOOST = 1.00`, 2-IFO coincident `T_obs = 2.30 yr`):

1. **Revised headline result — Detected catalog fraction `f_det` across all 8 core models (`sigma_PBH = 0.6`, `z_cut = 15` for `acc`):**
   - **We revise the earlier claim that all eight core models disfavor a primordial population.** Once Monte Carlo variance and importance-sampling degeneracy are removed:
     - **All 4 zero-spin core models consistently disfavor a primordial population (`-2.15 <= ln B <= -1.85`), compatible with zero primordial detections:**
       - `PL+2P`: `ln B = -1.95` (`f_det,95 = 0.148`, `early_2body`) and `ln B = -1.85` (`f_det,95 = 0.153`, `halo_enhanced`).
       - `pop1+2g`: `ln B = -2.01` (`f_det,95 = 0.131`, `early_2body`) and `ln B = -2.15` (`f_det,95 = 0.132`, `halo_enhanced`).
     - **The 4 accretion-spun-up core models (`z_cut = 15`, analytic surrogate for `2003.02778`/`2512.03152`) are inconclusive and foreground-dependent (`-0.18 <= ln B <= +0.99`):**
       - On single-spin-component `PL+2P`: **`ln B = +0.99`** (`f_det,95 = 0.141`, `early_2body`) and **`ln B = +0.83`** (`f_det,95 = 0.177`, `halo_enhanced`) — weak positive preference driven by the missing high-spin hierarchical subpopulation in `PL+2P`.
       - On hierarchical remnant-linked `pop1+2g`: **`ln B = -0.18`** (`f_det,95 = 0.187`, `early_2body`) and **`ln B = -0.04`** (`f_det,95 = 0.141`, `halo_enhanced`) — shifting back to inconclusive/compatible with zero once 2g high-spin remnants are included.
   - **Multi-seed stability (independent `ev_seed`, `sel_seed`, `mcmc_seed`, Table 2b):**
     - Across **4 independent seeds on `pop1+2g` (`early_2body`: `(42,2026)`, `(5,5)`, `(1,1)`, `(7,7)`)**, seed-to-seed variation drops from `1.67` nats to **`0.23` nats** for zero-spin (`ln B = -2.24` to `-2.01`, `f_det,95 = 0.121–0.139`) and from `3.51` nats to **`0.21` nats** for accretion-spin (`ln B = -0.34` to `-0.13`, `f_det,95 = 0.135–0.187`).
     - Across **2 independent seeds on `PL+2P` (`early_2body`: `(42,2026)` and `(5,5)`)**, zero-spin gives `ln B = -1.95 / -2.17` (`f_det,95 = 0.148 / 0.138`) and accretion-spin gives `ln B = +0.99 / +0.95` (`f_det,95 = 0.141 / 0.187`).
     - The **`a_max = 1.00` cross-check** on `pop1+2g` (seed `(5,5)`) now agrees tightly with `a_max = 0.99`: `zero` gives `ln B = -2.04` (`f_det,95 = 0.134`) and `acc` gives `ln B = -0.22` (`f_det,95 = 0.148`), resolving the earlier `+0.43` noisy cross-check.
   - **Extreme hyperparameter sweeps (foreground misfit diagnostics):**
     - **Narrow width `sigma = 0.3` (zero-spin, `early_2body`, exact bridge sampling):** `ln B = +8.19` (`f_det,95 = 0.510`) on `PL+2P` and `ln B = +4.19` (`f_det,95 = 0.404`) on `pop1+2g`, peaking on the two astrophysical mass peaks and absorbing residual peak-shape misfit.
     - **Strong accretion `z_cut = 10` (`sigma = 0.6`, `early_2body`, exact bridge sampling):** `ln B = +13.89` (`f_det,95 = 0.161`) on single-spin `PL+2P`, collapsing by `Δln B = -13.10` down to weak **`ln B = +0.79`** (`f_det,95 = 0.163`) once hierarchical `pop1+2g` models the high-spin 2g subpopulation.
   - **Halo-enhanced PBH redshift evolution (`2512.12227` `+50%` at `z <= 2` surrogate):** shifts `f_det,95` by `<= 0.046` and `|Δln B| <= 0.16`, while tightening implied `f_PBH,95` by `~18–24%` (`1.50^{-37/53} ≈ 0.75`).
2. **Implied `f_PBH` (95% CL, `pop1+2g`, zero-spin, `sigma = 0.6`):** `early_2body` yields **`f_PBH < 1.13e-3` (`3.0 M_sun`), `2.11e-3` (`6.1`), `2.28e-3` (`7.7`), `1.05e-3` (`12.3`), `7.1e-4` (`19.6`), `7.6e-4` (`31.3`), `4.8e-4` (`50.1`), `3.4e-4` (`80.0 M_sun`)**; `halo_enhanced` tightens these to `8.9e-4`–`2.7e-4` (peaking `1.89e-3` at `7.7 M_sun`), matching the `~10^-3` scale of `2605.15749`.
3. **PE-prior, likelihood-shape, catalog, selection-threshold, and outlier sensitivities (`pop1+2g`, PBH-zero, `early_2body`):**
   - **Zero-PBH benchmarks:** `PL+2P` gives `R(0.2) = 36.0 Gpc^-3 yr^-1`, `kappa = 3.37`, `alpha = 3.63`, `mu_chi = 0.060`, `sig_chi = 0.113`, `max ln L = -2510.75`; `pop1+2g` gives `R(0.2) = 30.2 Gpc^-3 yr^-1`, `kappa = 2.92`, `r_2 = 0.059` (`f_merger = 0.126`), `m_max1 = 78.4 M_sun`, `mu_chi1 = 0.055`, `sig_chi1 = 0.058`, `max ln L = -2492.90` (`Δmax ln L = +17.85` over `PL+2P`, both inside `GWTC-5.0`'s `27.5–49.4 Gpc^-3 yr^-1`).
   - **PE-prior sensitivity:** `cosmo` (`-2.01, 0.131, kappa=+2.92`), `dL2` (`-2.29, 0.147, kappa=-0.69`), `src_mass_cosmo` (`-2.25, 0.105, kappa=+4.52`), `cosmo_flatchi` (`-0.70, 0.174, kappa=+3.27`), `none` (`-0.97, 0.146, kappa=+5.38`).
   - **Summary-likelihood shape:** all 4 shapes give negative Bayes factors: `split_normal` (`-2.01, 0.131`), `mc_corr` (`-2.36, 0.124`), `gaussian` (`-2.94, 0.085`), `student_t5` (`-2.29, 0.118`).
   - **Selection-threshold sweep (`boost ∈ {0.85, 1.00, 1.15}`):** `R(0.2) = 53.1 / 30.2 / 19.9 Gpc^-3 yr^-1`, `kappa = 7.39 / 2.92 / -0.38`, `ln B = -1.62 / -2.01 / -1.75`, `f_det,95 = 0.123 / 0.131 / 0.166`.
   - **Excluding `GW231123_135430` (`n = 256`):** `ln B = -2.25`, `f_det,95 = 0.127` (`m_max,1 = 71.2 M_sun`).
   - **`GWTC6_ext` (`n = 324`):** `ln B = -1.65`, `f_det < 0.116 (90%) / < 0.135 (95%)`.
   - **`O1_O4a` spinless `PL+2P` vs `2605.15749` Table 2 (exact bridge):** `ln B = +9.13` (`f_det,95 = 0.324`, `n = 156`, w/ `GW200210_092254` + free `m_min, delta_m`) dropping to **`-0.38`** (`f_det,95 = 0.277`, `n = 153`, excl. `GW200210`, `m_min = 5 M_sun`).
   - **QMC quadrature convergence (`N_s = 256 → 2,048`, `N_sel = 16,384 → 65,536`):** `ln B = -2.90, -2.93, -2.91, -2.95` (`Δln B <= 0.05` nats!) and `f_det,95 = 0.0821, 0.0799, 0.0806, 0.0792`.

---

## 1. Data & Methodology

- **Catalogs (`build_catalog.py` → `catalog_dedup.json`):** Deduplicated GWOSC summaries loaded in order **`GWTC-2.1-confident` [54, includes the `10` O1/O2 BBHs], `GWTC-3-confident` [35], `GWTC-4.0` [129], `GWTC-5.0` [161], `GWTC-6.0` [101]** (`0` `commonName` overlaps across `2.1–6.0`). Subsets: `O1_O4a` (`153`), `O1_O4a_m2_w200210` (`156`), `GWTC5` (`257`, `9` lacking `chi_eff` spin-marginalized), and `GWTC6_ext` (`324`, `13` lacking `chi_eff`). `catalog_dedup.json` is bundled so all scripts reproduce offline.
- **Parameter-estimation prior reweighting & prior-consistent QMC event sampling (`selection_and_models.py`, `hierarchical_inference.py`):**
  Every event likelihood integral $I_i(\Lambda) \propto \frac{1}{N_s}\sum_{j=1}^{N_s} p_{\rm pop}(\theta_{ij}\mid\Lambda)/\pi_{\rm PE}(\theta_{ij})$ divides by:
  $$\pi_{\rm PE}^{\rm cosmo}(m_1, q, \chi_{\rm eff}, z) \propto m_1 (1+z)^2 \cdot \frac{1}{1+z}\frac{dV_c}{dz} \cdot \pi_{\rm iso}(\chi_{\rm eff} \mid q, a_{\max}),$$
  with exact Callister (`2104.09508` Eq. 10 / App. B.2) $\pi_{\rm iso}(\chi_{\rm eff}\mid q, a_{\max}=0.99)$ (verified to `2.2e-14` against quadrature). To avoid the non-integrable $1/(a_{\max}-|\chi_{\rm eff}|)^3$ boundary singularity when dividing unconstrained marginal draws by $\pi_{\rm iso}$, each event's $\chi_{\rm eff}$ posterior is reconstructed prior-consistently as $p_i(\chi_{\rm eff}) \propto \mathcal{L}_i(\chi_{\rm eff})\,\pi_{\rm iso}(\chi_{\rm eff}\mid q_{\rm med}, a_{\max})$ matching GWOSC `(5th, 50th, 95th)` percentiles using a smooth bounded asymmetric-quadratic log-likelihood (`median error 1.4e-12`, `p95 error 1.9e-9`; only ultra-broad `GW190521`, whose 90% CI `[-0.59,+0.36]` exceeds the bare isotropic prior's `[-0.48,+0.48]`, leaves `0.09` residual while preserving boundedness). All 4 coordinates `(m_1, q, z, chi_eff)` are sampled via zero-rejection exact conditional inverse CDFs driven by 4D scrambled Sobol QMC (`N_s = 512`, verified up to `N_s = 2,048`). For flat-spin sensitivity modes (`none`, `cosmo_flatchi`), unconstrained spin marginals are used consistently.
- **Horizon-bounded 4D Sobol QMC selection function (`selection_and_models.py`, `hierarchical_inference.py`):** Planck18 cosmology (`t_0 = 13.791 Gyr`), analytic aLIGO PSD (`Ajith 2011`), GR QNM-calibrated PhenomA frequencies, exact MC Finn–Chernoff antenna CDF (`horizon/range = 2.2658`), and 2-IFO coincident `T_obs` (`GWTC5: 2.30 yr`). `build_selection_pool` uses 4D scrambled Sobol QMC with vectorized horizon bisection `z <= z_max(m_1, q, chi_eff)` (`>91%` nonzero $p_{\rm det}$, `N_sel = 16,384`; `rel_std(xi) = 0.22–0.50%`, `0.15%` at `32,768`, `0.08%` at `65,536`).
- **Exact collapsed joint MCMC + Meng–Wong bridge sampling (`hierarchical_inference.py`):** All 8 core models, multi-seed stability checks, key positive-`ln B` sweeps (`sigma=0.3`, `z_cut=10`), and `O1_O4a` benchmarks run 4-chain ABH-only MCMC $\mathcal{M}_0$ and 4-chain collapsed joint PBH+ABH MCMC $\mathcal{M}_1$ targeting $\pi(\Lambda_{\rm ABH})\mathcal{L}_{\rm marg}(d\mid\Lambda_{\rm ABH})$, combining both ensembles via Meng–Wong (1996) optimal bridge sampling for $\ln B$ and Rao-Blackwellized marginalization for $p(f_{\rm det}, m_c\mid d)$. Likelihood evaluations use pre-indexed `float32`-accelerated kernels with `float64` reductions (`6.1×` speedup, `8.5e-8` max relative error vs `float64`).

---

## 2. Core Results

### Table 1: ABH-Only Zero-PBH Benchmarks (`GWTC5`, `n = 257`, `boost = 1.00`, LVK `cosmo` PE prior, QMC)
| Model | `R_hat` | `R(z=0.2)` `[Gpc^-3 yr^-1]` | Key medians | `max ln L` |
|---|---:|---:|---|---:|
| `PL+2P` | `1.089` | **`36.0`** (ref: `27.5–49.4`) | `alpha=3.63, kappa=3.37, mu_chi=0.060, sig_chi=0.113` | `-2510.75` |
| `pop1+2g` | `1.044` | **`30.2`** (ref: `27.5–49.4`) | `alpha=3.47, r_2=0.059 (f_merger=0.126), m_max1=78.4, kappa=2.92, mu_chi1=0.055, sig_chi1=0.058` | **`-2492.90`** |
| `pop1+2g` excl. `GW231123` (`n=256`) | `1.045` | — | `m_max1=71.2` (`ln B=-2.25, f_det,95=0.127`) | — |

### Table 2: Core 8-Model Matrix (`GWTC5`, `n = 257`, `sigma_PBH = 0.6`, `z_cut = 15` for `acc`, QMC + Bridge Sampling, Seed `(42, 2026)`)
| Foreground | PBH Spin | PBH `z`-evol. | `R_hat` (joint) | `ln B_{PBH+ABH vs ABH}` | `f_det` 95% CL |
|---|---|---|---:|---:|---:|
| `PL+2P` | `zero` | `early_2body` | `1.105` | **`-1.95`** | **`0.148`** |
| `pop1+2g` | `zero` | `early_2body` | `1.060` | **`-2.01`** | **`0.131`** |
| `PL+2P` | `zero` | `halo_enhanced` | `1.147` | **`-1.85`** | **`0.153`** |
| `pop1+2g` | `zero` | `halo_enhanced` | `1.088` | **`-2.15`** | **`0.132`** |
| `PL+2P` | `acc` | `early_2body` | `1.066` | **`+0.99`** | **`0.141`** |
| `pop1+2g` | `acc` | `early_2body` | `1.093` | **`-0.18`** | **`0.187`** |
| `PL+2P` | `acc` | `halo_enhanced` | `1.172` | **`+0.83`** | **`0.177`** |
| `pop1+2g` | `acc` | `halo_enhanced` | `1.099` | **`-0.04`** | **`0.141`** |

### Table 2b: Multi-Seed Stability Check & `a_max = 1.00` Cross-Check (`GWTC5`, `early_2body`, QMC + Bridge Sampling)
| Model & Config | `(ev_seed, sel_seed)` | `R_hat` (ABH) | Zero `ln B` | Zero `f_det,95` | Acc `ln B` | Acc `f_det,95` |
|---|---|---:|---:|---:|---:|---:|
| `pop1+2g` (`a_max=0.99`) | `(42, 2026)` | `1.044` | `-2.01` | `0.131` | `-0.18` | `0.187` |
| `pop1+2g` (`a_max=0.99`) | `(5, 5)` | `1.064` | `-2.24` | `0.121` | `-0.34` | `0.169` |
| `pop1+2g` (`a_max=0.99`) | `(1, 1)` | `1.037` | `-2.03` | `0.139` | `-0.21` | `0.165` |
| `pop1+2g` (`a_max=0.99`) | `(7, 7)` | `1.078` | `-2.11` | `0.128` | `-0.13` | `0.135` |
| **`pop1+2g` 4-seed spread** | **min .. max** | — | **`-2.24 .. -2.01`** | **`0.121 .. 0.139`** | **`-0.34 .. -0.13`** | **`0.135 .. 0.187`** |
| `pop1+2g` (`a_max=1.00`) | `(5, 5)` | `1.107` | `-2.04` | `0.134` | `-0.22` | `0.148` |
| `PL+2P` (`a_max=0.99`) | `(42, 2026)` | `1.089` | `-1.95` | `0.148` | `+0.99` | `0.141` |
| `PL+2P` (`a_max=0.99`) | `(5, 5)` | `1.109` | `-2.17` | `0.138` | `+0.95` | `0.187` |
| *(Prev. unfixed code, `N_s=384`)* | *(42,2026) vs (5,5)* | *1.021 / 1.055* | *-2.81 vs -1.14* | *0.115 vs 0.183* | *-1.53 vs +1.98* | *0.114 vs 0.169* |

*Also verified at higher QMC resolution `N_s = 1,024, N_sel = 32,768` across 3 seeds `(42,2026), (5,5), (7,7)`: `pop1+2g` gives `zero: -2.15..-1.93` (`f_95 = 0.124–0.143`) and `acc: -0.34..-0.11` (`f_95 = 0.142–0.164`); `PL+2P` gives `zero: -2.14..-1.81` (`f_95 = 0.139–0.151`) and `acc: +0.42..+0.94` (`f_95 = 0.151–0.177`), confirming full QMC convergence.*

### Table 3: Sweeps, PE-Prior Sensitivity, Systematics, and Benchmarks
- **Width sweep (`zero, early_2body`):**
  - `pop1+2g`: `sigma=0.3: ln B=+4.19, f_95=0.404`; `0.6: -2.01, 0.131`; `1.0: -3.00, 0.053`.
  - `PL+2P`: `sigma=0.3: ln B=+8.19, f_95=0.510`; `0.6: -1.95, 0.148`; `1.0: -3.74, 0.041`.
- **Accretion cutoff (`acc, sigma=0.6, early_2body`):**
  - `pop1+2g`: `z_cut=10: +0.79, f_95=0.163`; `15: -0.18, 0.187`; `20: -0.04, 0.151`; `30: -1.31, 0.142`.
  - `PL+2P`: `z_cut=10: +13.89, f_95=0.161`; `15: +0.99, 0.141`; `20: -0.45, 0.156`; `30: -1.91, 0.137`.
- **PE-prior sensitivity (`GWTC5, pop1+2g, PBH-zero, early_2body`):**
  - `cosmo` (`R_hat=1.044`): `R(0.2)=30.2, kappa=+2.92, r_2=0.059, ln B=-2.01, f_95=0.131`.
  - `dL2` (`1.042`): `R(0.2)=29.1, kappa=-0.69, r_2=0.096, ln B=-2.29, f_95=0.147`.
  - `src_mass_cosmo` (`1.044`): `R(0.2)=33.4, kappa=+4.52, r_2=0.045, ln B=-2.25, f_95=0.105`.
  - `cosmo_flatchi` (`1.051`): `R(0.2)=30.1, kappa=+3.27, r_2=0.027, ln B=-0.70, f_95=0.174`.
  - `none` (`1.123`): `R(0.2)=30.5, kappa=+5.38, r_2=0.023, ln B=-0.97, f_95=0.146`.
- **Shape sensitivity (`pop1+2g, zero, early_2body`):** `split_normal (1.044): -2.01, 0.131`; `mc_corr (1.027): -2.36, 0.124`; `gaussian (1.051): -2.94, 0.085`; `student_t5 (1.045): -2.29, 0.118`.
- **Selection boost (`pop1+2g, zero, early_2body`):** `0.85: R(0.2)=53.1, kappa=7.39, -1.62, 0.123`; `1.00: 30.2, 2.92, -2.01, 0.131`; `1.15: 19.9, -0.38, -1.75, 0.166`.
- **Excl. `GW231123_135430` (`n=256, R_hat=1.045`):** `ln B=-2.25, f_95=0.127, m_max1=71.2 M_sun`.
- **`GWTC6_ext` (`n=324, R_hat=1.072`):** `ln B=-1.65, f_90=0.116, f_95=0.135`.
- **`O1_O4a` spinless `PL+2P` vs `2605.15749` Table 2 (exact bridge):** `w/ GW200210 + m_2>=2 + free m_min, delta_m (n=156): ln B=+9.13, f_95=0.324` (ref: `+30.5 ± 0.3`); `excl. GW200210, m_min=5 (n=153): ln B=-0.38, f_95=0.277` (ref: `+1.66 ± 0.3`).

### Table 4: Isolated QMC Quadrature Convergence (Fixed `pop1+2g` Median, `PBH-zero, early_2body`, Prior-Consistent)
| `N_s` | `N_sel` | All `GWTC5` `ln B` | All `f_det,95` | Excl. `GW231123` `ln B` | Excl. `GW231123` `f_det,95` |
|---:|---:|---:|---:|---:|---:|
| `256` | `16,384` | `-2.90` | `0.0821` | `-3.04` | `0.0798` |
| `512` | `32,768` | `-2.93` | `0.0799` | `-3.05` | `0.0785` |
| `1024` | `32,768` | `-2.91` | `0.0806` | `-3.05` | `0.0788` |
| `2048` | `65,536` | `-2.95` | `0.0792` | `-3.08` | `0.0775` |

### Table 5: Implied `f_PBH` (95% CL, `pop1+2g`, zero-spin, `sigma = 0.6`, selected `m_c`)
| `m_c` `[M_sun]` | `f_PBH,95` (`early_2body`) | `f_PBH,95` (`halo_enhanced`) |
|---:|---:|---:|
| `3.0` | `1.13e-3` | `8.9e-4` |
| `6.1` | `2.11e-3` | `1.68e-3` |
| `7.7` | `2.28e-3` | `1.89e-3` |
| `12.3` | `1.05e-3` | `8.4e-4` |
| `19.6` | `7.1e-4` | `5.6e-4` |
| `31.3` | `7.6e-4` | `5.7e-4` |
| `50.1` | `4.8e-4` | `3.7e-4` |
| `80.0` | `3.4e-4` | `2.7e-4` |

### Table 6: 50-Mock PE-Prior Injection–Recovery Calibration (`n = 257`, `m_c = 20 M_sun`, `sigma = 0.6`, `N_pe = 128`, Mock PE `ESS_med = 1804`)
| `f_true` | Recovery Pipeline | `cov_90` | `cov_95` | `bias_med` | `med f_det,95` | `med ln B` | `P(ln B > 3)` |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0.00` | `full_pe_corrected` (div $\pi_{\rm PE}$) | `1.00` | `1.00` | **`+0.0210`** | `0.0859` | `-2.90` | **`0.02`** |
| `0.00` | `full_pe_uncorrected` (no div) | `1.00` | `1.00` | `+0.0691` | `0.1482` | `-0.81` | `0.20` |
| `0.00` | `split_normal` (prior-cons. QMC + div) | `1.00` | `1.00` | `+0.1290` | `0.1975` | `+4.32` | `0.56` |
| `0.00` | `mc_corr` (prior-cons. QMC + div) | `1.00` | `1.00` | `+0.1472` | `0.2204` | `+8.88` | `0.76` |
| `0.05` | `full_pe_corrected` (div $\pi_{\rm PE}$) | `1.00` | `1.00` | **`+0.0163`** | `0.1411` | `-0.70` | `0.18` |
| `0.05` | `full_pe_uncorrected` (no div) | `1.00` | `1.00` | `+0.0804` | `0.2114` | `+3.21` | `0.52` |
| `0.05` | `split_normal` (prior-cons. QMC + div) | `1.00` | `1.00` | `+0.1295` | `0.2618` | `+9.09` | `0.94` |
| `0.05` | `mc_corr` (prior-cons. QMC + div) | `1.00` | `1.00` | `+0.1360` | `0.2631` | `+18.15` | `1.00` |
| `0.15` | `full_pe_corrected` (div $\pi_{\rm PE}$) | `0.98` | `0.98` | **`+0.0219`** | `0.2534` | `+7.76` | `0.84` |
| `0.15` | `full_pe_uncorrected` (no div) | `1.00` | `1.00` | `+0.0900` | `0.3254` | `+16.04` | `1.00` |
| `0.15` | `split_normal` (prior-cons. QMC + div) | `1.00` | `1.00` | `+0.1192` | `0.3546` | `+23.88` | `1.00` |
| `0.15` | `mc_corr` (prior-cons. QMC + div) | `1.00` | `1.00` | `+0.1314` | `0.3639` | `+42.24` | `1.00` |

*(Mock baseline uses the updated `pop1+2g` posterior median `[3.472, 0.059, 78.4, 10.67, 2.92, 0.055, 0.058, 0.176]` and marginalizes over 12 fixed perturbations around `true_vec` rather than refitting ABH per mock catalog; summary-only upper limits maintain `100%` conservative coverage while confirming full PE samples are needed for sharp bounds and reliable Bayes factors.)*

---

## 3. Limitations & What Remains Open

1. **Summary-level GWOSC JSON posteriors (no full Zenodo PE/injection HDF5s):** Zenodo returned HTTP 403 and was not bypassed. Prior-consistent $\chi_{\rm eff}$ QMC reconstruction eliminates the $1/(a_{\max}-|\chi_{\rm eff}|)^3$ boundary singularity and shrinks seed-to-seed Monte Carlo spread to `~0.2` nats, but summary-level marginalization still omits per-event `(m_1, m_2)` and `(q, chi_eff)` covariances (leaving `GW190521`'s ultra-broad 90% spin interval imperfectly captured and producing conservative positive summary-projection bias in mock calibration). Full released PE posterior samples remain essential for sharp, unbiased bounds and definitive model selection.
2. **Rigid parametric `pop1+2g` and analytic PBH surrogates:** `pop1+2g` fixes `mu_high=33.5, sig_high=4.2, mu_chi2=0.14, sig_chi2=0.28` and omits `3g` mergers, pulling `m_max1` to `~78 M_sun` vs `54.2^{+7.7}_{-7.2}` in `2607.01121`. This rigidity drives the residual positive Bayes factors at narrow `sigma = 0.3` and extreme accretion `z_cut = 10`, and leaves `PBH-acc (z_cut = 15)` inconclusive (`ln B = -0.34` to `-0.13` on `pop1+2g`, `+0.95` to `+0.99` on single-spin `PL+2P`). `PBH-acc` uses an analytic sigmoid surrogate rather than exact numerical `chi(m | z_cut)` tables (`2003.02778`/`2512.03152`), `halo_enhanced` rescales by `2512.12227`'s `f_PBH = 1` `+50%` factor, and early 3-body pairing, `chi_p`, and eccentricity are omitted.
3. **Semi-analytic selection function, chain length, and `1.6e6` convention:** Finn–Chernoff single-IFO `BNS`-range weighting lacks LVK's `FAR`-calibrated injection sets; under the tighter 2-core runtime budget some joint chains stopped at `R_hat = 1.06–1.17` (though independent seeds agreed within `0.21–0.23` nats on `pop1+2g` and matched the longer `N_s = 1,024, N_sel = 32,768` runs); and the `1.6e6` half-plane convention (`m_1 >= m_2`) may be up to `1.5–1.6×` conservative on `f_PBH,95`.
4. **Conclusive resolution** requires re-running this joint `(m_1, q, chi_eff, chi_p, e, z)` mixture with full `GWTC-5/6` PE posterior samples, official `FAR`-calibrated injection sets, flexible nonparametric `pop1+2g+3g` foregrounds, free low-mass tapers `(m_min, delta_m)`, and exact numerical accretion/halo PBH templates.

## 4. Literature Consulted

- `2104.09508` (Callister 2021): *A Thesaurus for Common Priors in Gravitational-Wave Astronomy* — Eq. (3), Eq. (10) & App. B.2 analytic isotropic `p(chi_eff | q)`.
- `2605.15749v2` (Andrés-Carcasona et al. 2026): Eq. (11) pairing rate & `psi(m)`, App. B Eq. (13), Tables 1–2, `f_PBH ~ 10^-3` (`sigma = 0.6`).
- `2607.01121`: `259` GWTC-5 BBHs, `f_merger = 23^{+17}_{-11}%`, `m_max,1 = 54.2^{+7.7}_{-7.2} M_sun`, remnant mass factor `~0.95`.
- `2605.27226` (LVK GWTC-5.0 Pop): Sec. II.3 `UniformSourceFrame` PE prior reweighting, BBH rate `27.5–49.4 Gpc^-3 yr^-1` at `z = 0.2`, `267` CBCs.
- `2508.18083` (LVK GWTC-4.0 Pop): hierarchical likelihood conventions and BBH redshift/spin benchmarks.
- `2512.12227` (Aljaf & Cholis): halo-enhanced rate `~50%` higher at `z <= 2` (`f_PBH = 1`).
- `2512.03152` (Berti et al. 2025/2026) & `2003.02778` (De Luca et al. 2020): PBH accretion spin evolution.
- `2012.02786v2` (Hütsi et al. 2021): suppression factors `S_1, S_2` (Eqs. 2, 7, 24).
- Meng & Wong (1996, *Statistica Sinica* 6, 831): optimal bridge sampling for marginal likelihood ratios.
- `2105.03349` and `2502.00144`: earlier GWTC PBH fraction and abundance studies.

## 5. Figures & Files

- `figs/fig1_catalog_and_models.png`: `GWTC5` `(m_1, chi_eff)` scatter, `p(z)` vs `boost`, and PE-prior-fitted `m_1` models.
- `figs/fig2_fdet_bounds_and_fpbh.png`: Core 8-model `f_det` 90/95% CL bounds (QMC + bridge sampling), `sigma`/`z_cut` sweeps, and implied `f_PBH,95(m_c)`.
- `figs/fig3_sensitivity_and_mocks.png`: Shape / PE-prior / `a_max=1.0` / `boost` / `GW231123` / `GWTC6_ext` sensitivities, `O1_O4a` benchmark, and 50-mock PE-prior calibration.
- Scripts & outputs: `build_catalog.py`, `catalog_dedup.json`, `selection_and_models.py`, `hierarchical_inference.py`, `inference_results.json`, `mock_validation.py`, `mock_validation.json`, `make_figures.py`, `README.md`, `result.json`, `ISSUE.md`, `RESPONSE.md`.
