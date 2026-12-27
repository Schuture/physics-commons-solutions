# Matched Non-Gaussian Summary Statistics for 21-cm Brightness Fluctuations During Reionization (`PC-001770`)

**Verdict proposed:** `partial` (scoped explicitly to semi-numerical excursion-set 3D lightcones at $z_c = 7.5$ in the saturated-heating limit with idealized SKA1-Low-like PSF, Gaussian radiometer thermal noise, and hard cylindrical foreground-wedge masks; full radiative-transfer lightcones, residual foregrounds, antenna calibration errors, and improving $\ln(1+b_0)$ or 4D joint NLL over `PS1D` under a foreground wedge remain open).

---

## Executive Summary

We construct and validate a **wedge-matched, nonlinear simulation-based inference (SBI) pipeline** that jointly recovers the exact ionized-region distance-to-neutral-boundary size distribution (3D Euclidean distance transform, EDT) and exact 3D cubical-homology connectivity ($\beta_0, \beta_1$) on the binary mask $M(\mathbf{r}) = \mathbf{1}[x_{\rm HII}(\mathbf{r}) > 1/2]$ from SKA1-Low-like redshifted 21-cm lightcone observations at $z_c = 7.5$.

Every summary statistic—both the 2-point baselines (`PS1D`, `PS2D`, lightcone-split `PS2Dz`, and their union **`PS_all = PS1D+PS2D+PS2Dz`**) and every non-Gaussian descriptor (`PDF`, `Betti`, `MF`, `EDTproxy`, `BandWST`, and combined `PS1D+MF`, `PS2D+MF`, `PS_all+MF`, `PS1D+MNG`, `PS2D+MNG`, **`PS_all+MNG`**)—operates strictly on the **identical** channel-mean-subtracted, PSF-smoothed, noisy, hard-masked Fourier cube $T_{\rm obs}(\mathbf{k}) = W(\mathbf{k})\,[B_{\rm psf}(\mathbf{k})\,T_b(\mathbf{k}) + n(\mathbf{k})]$. Injecting $10^6\,\mathrm{mK}$ bright foregrounds inside the masked region $W(\mathbf{k}) = 0$ leaves **all 8 summary families invariant to exact `0.0e+00`** across all 4 observing regimes.

**Matched nonlinear inference (revised after review):** Because the 21-cm power spectrum $P_{21}(k)$ is non-monotonic in the global ionized fraction $f_{\rm ion}$ (rising during early reionization, peaking near mid-EoR, and falling at late EoR), linear compression (`RidgeCV`) severely handicaps power-spectrum baselines relative to sign-sensitive real-space summaries such as Minkowski functionals. We therefore apply the **exact same nonlinear inference procedure to every summary family**: strictly train-only ($N_{\rm train}=560$) **exact analytic Leave-One-Out (LOO) Matérn-3/2 Kernel Ridge Regression** (`oof_krr_compress`, 2 shared scalar hyperparameters $(\ell, \alpha)$ selected by train LOO MSE on standardized targets, preserving cross-target geometry) mapping every summary into target dimension $d_z = d_y$, paired with a **residual-anchored compact full-covariance Mixture Density Network ensemble** (`ResidualFullCovMDN`, $K=4$ Cholesky components, early-stopped on $N_{\rm val}=120$). All key findings are cross-checked against **standalone Matérn-3/2 Gaussian Process regression** (on both `train=560` and `train+val=680`), **log-warped positive-size 4D posteriors** (exact physical Jacobian), **3D strictly continuous targets**, closed-form Gaussian residuals, and **`ConditionalRealNVP`** normalizing flows.

**Main findings on strictly held-out independent lightcones ($N_{\rm test} = 200$, disjoint IC seeds and parameters):**

1. **Consistent error reductions over matched nonlinear power-spectrum baselines (`PS_all = PS1D+PS2D+PS2Dz`) across all four regimes (8D targets):**
   - `none_1000h` (43.5% surviving modes, no wedge, 1000 h): mean 8D nRMSE drops `0.209` (`PS_all`) $\to$ **`0.125`** (`PS2D+MNG`) / **`0.129`** (`PS_all+MNG`, $R^2: 0.953 \to 0.982$, mid-EoR `0.348 -> 0.198`). Standalone GP (`train=560`): `0.203 -> 0.127`.
   - `moderate_1000h` (primary; $m=0.70, b=0.03\,\mathrm{cMpc}^{-1}$, 27.1% surviving modes, 1000 h): mean 8D nRMSE drops `0.330` (`PS_all`, `PS2D` `0.363`, `PS1D` `0.362`, `PS2Dz` `0.338`) $\to$ **`0.269`** (`PS_all+MNG`, **$-18.5\%$**, $R^2: 0.885 \to 0.924$, mid-EoR `0.429 -> 0.390`; compact `PS1D+MF` `0.283`, `PS2D+MF` `0.280`). Standalone GP: `train=560` `0.334 -> 0.267`, `train+val=680` `0.320 -> 0.259`.
   - `horizon_1000h` ($m=3.3083, b=0.05\,\mathrm{cMpc}^{-1}$, 2.0% surviving modes, 1000 h): mean 8D nRMSE drops `0.526` (`PS_all`) $\to$ **`0.456`** (`PS_all+MNG`, **$-13.3\%$**, $R^2: 0.716 \to 0.788$, mid-EoR `0.842 -> 0.788`). Standalone GP (`train=560`): `0.531 -> 0.457`.
   - `moderate_100h` (shallower 100 h noise): thermal noise Gaussianizes the field, narrowing the margin to `0.542` (`PS_all`) $\to$ **`0.507`** (`PS_all+MF`, **$-6.5\%$**; `PS_all+MNG` `0.519`). Standalone GP (`train=560`): `0.564 -> 0.515`.
2. **Primary-regime (`moderate_1000h`) per-target breakdown on 4D core targets $(\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1))$ — strong EDT size gains, modest $\ln(1+b_1)$ gain, parity on $\ln(1+b_0)$:**
   - **EDT sizes:** `edt_mean` drops `0.349` (`PS_all`) $\to$ **`0.263`** (`PS_all+MNG`, $\Delta\mathrm{nRMSE} = -0.086\;[-0.128, -0.042]$, $p<0 = 1.000$); `edt_q90` drops `0.358` $\to$ **`0.294`** ($\Delta = -0.064\;[-0.106, -0.021]$, $p<0 = 1.000$).
   - **Tunnel connectivity $\ln(1+b_1)$:** drops modestly and significantly from `0.447` (`PS_all`; `PS2D` `0.468`, `PS1D` `0.472`) $\to$ **`0.389`** (`PS_all+MNG`, $\Delta = -0.058\;[-0.096, -0.018]$, $-13\%$, $p<0 = 1.000$; GP `train560`: `0.454 -> 0.383`, `trainval680`: `0.430 -> 0.370`).
   - **Component density $\ln(1+b_0)$:** shows **no statistically significant gain** over matched nonlinear power spectra (`PS1D` `0.199`, `PS2D` `0.212`, `PS_all` `0.212` vs `PS_all+MNG` `0.197`, $\Delta = -0.015\;[-0.032, +0.002]$ vs `PS_all`; GP `train560`: `PS2D` `0.208`, `PS_all` `0.210`, `PS_all+MNG` `0.199`), because $b_0$ is tightly governed by global ionized fraction and small-scale bubble number density already constrained by nonlinear $P(k)$.
3. **Joint negative log-likelihood (`NLL`) compared against both `PS_all` and the best-NLL power-spectrum summary (`PS1D`), with paired bootstrap 95% CIs:**
   - In `none_1000h`, 4D joint NLL improves sharply against **both** `PS_all` (`-1.548 [-1.798, -1.288]` for `PS1D+MF`; `-1.188 [-1.418, -0.957]` for `PS_all+MNG`) **and** best-NLL `PS1D` (`-0.932 [-1.202, -0.668]` for `PS1D+MF`; `-0.571 [-0.873, -0.267]` for `PS_all+MNG`).
   - In `moderate_1000h` (4D core), `PS_all+MNG` significantly beats `PS_all` in joint NLL (`0.70 -> 0.50`, $\Delta\mathrm{NLL} = -0.203\;[-0.390, -0.019]$; log-warped positive sizes: `0.59 -> 0.09`, $\Delta = -0.501\;[-0.659, -0.337]$) and cuts 4D `nCRPS` (`0.156 -> 0.133`, $\Delta = -0.0232\;[-0.0343, -0.0118]$; TARP $\mathcal{C} = 0.0032$), **but does not significantly beat `PS1D`** (`0.49` vs `0.50`, $\Delta = +0.011\;[-0.189, +0.222]$; log-warped `0.15` vs `0.09`, $\Delta = -0.057\;[-0.262, +0.139]$).
   - **Root cause diagnosed:** In the 4D target vector, `edt_q90` is strongly collinear with `edt_mean` ($\rho = 0.992$, min correlation eigenvalue `0.0054`) **and** discrete-quantized onto the $\Delta x = 3.0\,\mathrm{cMpc}$ lattice (**53.5%** of test values sit on just 5 exact grid-distance atoms `3.00, 4.24, 5.20, 6.00, 6.71 cMpc`, including 22.0% at `4.2426 cMpc`), rewarding sharp low-dimensional `PS1D` density in early, nearly Gaussian EoR ($f_{\rm ion} < 0.35$). On **strictly continuous 3D targets** $(\mu_d, \ln(1+b_0), \ln(1+b_1))$ in `moderate_1000h`, `PS_all+MNG` lowers joint NLL significantly against **both** `PS_all` (`-0.14 -> -0.53`, $\Delta = -0.389\;[-0.559, -0.215]$) **and** `PS1D` (`-0.32 -> -0.53`, $\Delta = -0.216\;[-0.385, -0.044]$).
   - In `horizon_1000h`, `PS_all+MNG` lowers 4D NLL vs `PS_all` (`2.05 -> 1.85`, $\Delta = -0.197\;[-0.354, -0.031]$) and `nCRPS` (`0.246 -> 0.218`, $\Delta = -0.0278\;[-0.0462, -0.0106]$), while `PS1D` remains comparable in 4D NLL (`1.77`, $\Delta = +0.085\;[-0.079, +0.243]$; log-warped `PS1D+MF` beats `PS1D` at `1.45` vs `1.60`, $\Delta = -0.150\;[-0.289, -0.005]$). In `moderate_100h`, `PS_all+MF` improves 4D NLL over `PS_all` (`2.67 -> 2.39`, $\Delta = -0.287\;[-0.409, -0.166]$; log-warped `2.02 -> 1.88`, $\Delta = -0.139\;[-0.269, -0.011]$).
4. **Phase-randomized Gaussian surrogate null control confirms the remaining gain is genuinely non-Gaussian:**
   - Re-training from scratch on phase-randomized surrogates with identical 3D $|T_{\rm obs}(\mathbf{k})|$, PSF, noise, and $W(\mathbf{k})$ completely eliminates the 4D gain (`SUR4 PS_all`: `nRMSE = 0.369, NLL = +0.99, nCRPS = 0.169` vs `SUR4 PS_all+MNG`: `nRMSE = 0.364, NLL = +1.20, nCRPS = 0.169`, $\Delta\mathrm{nRMSE} = -0.005\;[-0.030, +0.019]$, $\Delta\mathrm{NLL} = +0.210\;[+0.039, +0.376]$; `SUR4 PS1D`: `0.369, +0.48` vs `SUR4 PS1D+MF`: `0.377, +1.02`).

---

## 1. Literature Triage & Closest Prior Result

All 17 cited papers in [search_log.json](file://data/search_log.json) were opened directly on `arxiv.org` (abstracts and HTML body sections where noted). The problem is **not** `already_solved`:

| Paper | Target inferred | Summary statistics | Foreground wedge? | Calibration | Gap vs `PC-001770` |
|---|---|---|---|---|---|
| Pritchard & Loeb (2012), [`1109.6012`](https://arxiv.org/abs/1109.6012) (abs) | Review | $P(k)$, imaging | Discussion | — | Poses non-Gaussian EoR morphology characterization |
| Shimabukuro, Mao & Tan (2022), [`2002.08238`](https://arxiv.org/abs/2002.08238) (abs) | $\mathrm{H\,II}$ bubble size dist. | 21-cm $P(k)$ only (ANN) | No | None | No non-Gaussian summary, no $\beta_0, \beta_1$, no wedge/calibration |
| Majumdar et al. (2020), [`2007.06584`](https://arxiv.org/abs/2007.06584) (abs) | Signal study | 3D bispectrum + RSD | No | — | Forward characterization only |
| Giri & Mellema (2021), [`2012.12908`](https://arxiv.org/abs/2012.12908) (abs) | Model discrimination | 3D Betti numbers | No | — | No calibrated EDT+Betti inference vs $P(k)$ |
| Kapahtia et al. (2021), [`2101.03962`](https://arxiv.org/abs/2101.03962) (abs) | $(\zeta, T_{\rm vir}, R_{\rm mfp})$, $\bar{x}_{\rm HI}$ | 2D CMT + Betti ($z=7.4$) | No | Bayesian | Single 2D slice; no wedge or EDT/Betti targets |
| Greig, Ting & Kaurov (2022), [`2204.02544`](https://arxiv.org/abs/2204.02544) (abs + HTML Eq. 22) | Astro params | 2D WST vs 3D PS | Yes ($k_\parallel = m k_\perp + 0.1\,h\,\mathrm{Mpc}^{-1}$) | Fisher only | No calibrated SBI; no $x_{\rm HII}>1/2$ mask targets |
| Elbers & van de Weygaert (2023), [`2209.03948`](https://arxiv.org/abs/2209.03948) (abs + HTML TOC) | Model classification | Persistent homology | Foreground removal | — | No EDT/Betti posterior recovery vs matched $P(k)$ |
| Ma & Peng (2023), [`2305.06514`](https://arxiv.org/abs/2305.06514) (abs) | Signal/SNR | Skew spectrum | No | — | No inference of mask targets |
| Zhao et al. (2024), [`2310.17602`](https://arxiv.org/abs/2310.17602) (abs + HTML Sec. I–III.1) | Astro params | 3D solid-harmonic WST + DELFI | SVD removal (not wedge) | Credible regions | Targets astro params; no hard wedge mask or EDT/Betti |
| Diao et al. (2024), [`2406.20058`](https://arxiv.org/abs/2406.20058) (abs + HTML Sec. II.2.3 Eq. 5, III.3) | Astro params (`21CMMC`) | 3D Minkowski functionals | Yes ($m=0.35, 0.70$) | MCMC | Targets astro params; no EDT/Betti mask targets or SBI/TARP |
| Combining PS + PDF (2024), [`2411.14419`](https://arxiv.org/abs/2411.14419) (abs) | Astro params (Loreli II) | PS + PDF moments | No | SBC | No wedge mask; no EDT/Betti targets |
| Pietschke et al. (2025), [`2506.19925`](https://arxiv.org/abs/2506.19925) (abs) | Global $x_{\rm HI}(z)$ | `EoRFlow` 2D PS | — | SBI | 2D PS only; global $x_{\rm HI}$ only |
| **Cerardi et al. (2025/2026v2), [`2511.11568`](https://arxiv.org/abs/2511.11568)** (abs + HTML Sec. 2.1.1, 2.3 Eq. 2, 2.4.2, 4.1 Table 2, 5) | **Global $\bar{x}_{\rm HI}(z)$** ($z=8.0, 7.2, 6.5$) | PS1D, PS2D, Betti ($\delta T_b/\sigma$), reduced bispectrum | **No** (deferred in Sec. 5) | **TARP** | **Closest prior result** — lacks foreground wedge and does not infer EDT size dist. or $(\beta_0, \beta_1)$ of $x_{\rm HII}>1/2$ |
| Thélie et al. (2026), [`2602.12277`](https://arxiv.org/abs/2602.12277) (abs) | Bubble size dist. | 21-cm $\times$ LIM cross-corr | — | — | Uses external LIM survey |
| Largest Cluster Stats III (2026), [`2602.16651`](https://arxiv.org/abs/2602.16651) (abs) | Percolation/LCS | Largest Cluster Stats | — | — | LCS on lightcone, not calibrated EDT+Betti vs $P(k)$ |
| SIDM Reionization Topology (2026), [`2604.10726`](https://arxiv.org/abs/2604.10726) (abs) | DM discrimination | Euler characteristic | No | — | DM test, not calibrated inference |
| Tsizh, Rudakovskyi & Tymchyshyn (Nov 2026), [`2611.18407`](https://arxiv.org/abs/2611.18407) (abs + HTML Sec. 4.2, 5) | Cosmo params ($z\simeq 10$) | 2D persistent homology + Wasserstein | Yes (AA4, opt/mod wedge) | PERMANOVA | Single-slice Cosmic Dawn hypothesis test, not EoR EDT+Betti posterior inference vs $P(k)$ |

*(Search query log: 22 web queries recorded verbatim in [search_log.json](file://data/search_log.json).)*

---

## 2. Mathematical Definitions & Forward Model

### 2.1 Exact targets on the $x_{\rm HII} > 1/2$ mask ([targets_topology.py](file://code/targets_topology.py))

For a 3D lightcone slab of comoving side $L = 192\,\mathrm{cMpc}$ on an $N^3 = 64^3$ grid ($\Delta x = 3.0\,\mathrm{cMpc}$, volume $V = 7.078 \times 10^6\,\mathrm{cMpc}^3$), define the binary ionized mask $M(\mathbf{r}) = \mathbf{1}[x_{\rm HII}(\mathbf{r}) > 1/2]$.

- **Euclidean distance-to-neutral-boundary distribution (EDT):** For every cell with $M(\mathbf{r}) = 1$, $d(\mathbf{r}) = \min_{\mathbf{r}': M(\mathbf{r}')=0} \|\mathbf{r} - \mathbf{r}'\|_2$ (cMpc, interior to the observed volume, computed via `scipy.ndimage.distance_transform_edt`). We represent the size distribution with 6 functionals: mean $\mu_d$, std $\sigma_d$, interior survival fraction $P(d > 4.5\,\mathrm{cMpc} \mid M=1)$, and upper quantiles $q_{75}, q_{90}, q_{95}$. Note that on a discrete lattice ($\Delta x = 3.0\,\mathrm{cMpc}$), sample quantiles such as $q_{90}$ take discrete Euclidean lattice values $\Delta x \sqrt{a^2+b^2+c^2}$ at small bubble sizes (in our $N_{\rm test}=200$ split, **53.5%** of $q_{90}$ values fall on the 5 exact atoms `3.00, 4.24, 5.20, 6.00, 6.71 cMpc`, including `22.0%` at `4.2426 cMpc`), which affects continuous joint log-density scoring as analyzed in Sec. 4.2.
- **Exact 3D cubical homology ($\beta_0, \beta_1$):** Viewing $M$ as a **closed cubical complex** $K(M) \subset \mathbb{R}^3$ (non-periodic survey volume): $\beta_0(M)$ is the 26-connected component count, $\beta_2(M)$ is the cavity count via Alexander duality (6-connected complement padded by 1 exterior layer, minus 1), $\chi(M) = N_0 - N_1 + N_2 - N_3$, and $\beta_1(M) = \beta_0(M) + \beta_2(M) - \chi(M)$. Intensive Betti densities per $(100\,\mathrm{cMpc})^3$: $b_k = \beta_k / [V / (100\,\mathrm{cMpc})^3]$, transformed via $\ln(1 + b_k)$.

**Exact verification vs `gudhi.CubicalComplex` (`gudhi==3.13.0`):** `exact_cubical_betti_3d` matches `gudhi` to **0 integer error** on all 9 test cases in [verification_checks.json](file://data/verification_checks.json), including a $64^3$ EoR lightcone `(359, 3400, 107, chi=-2934)`.

- **8D primary target vector:** $(\mu_d, \sigma_d, P(d>4.5\,\mathrm{cMpc}), q_{75}, q_{90}, q_{95}, \ln(1+b_0), \ln(1+b_1))$.
- **4D core target vector:** $(\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1))$ ($\rho(\mu_d, q_{90}) = 0.9921$, min correlation eigenvalue `0.0054`).
- **3D strictly continuous target vector:** $(\mu_d, \ln(1+b_0), \ln(1+b_1))$ (free of discrete $q_{90}$ lattice atoms).

### 2.2 Semi-numerical 3D EoR lightcone generators ([cosmology_eor.py](file://code/cosmology_eor.py))

Flat $\Lambda$CDM cosmology ($\Omega_m = 0.315, \Omega_b = 0.049, h = 0.674, \sigma_8 = 0.811, n_s = 0.965$) with Eisenstein & Hu (1998) no-wiggle transfer function and exact linear growth integral. At $z_c = 7.5$: $D_c = 8976.99\,\mathrm{cMpc}$, $H = 939.10\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $D(7.5) = 0.14924$, $f(7.5) = 0.99806$, $T_0 = 24.67\,\mathrm{mK}$, $\nu_0 = 167.11\,\mathrm{MHz}$, $\lambda_0 = 1.794\,\mathrm{m}$, horizon wedge slope $m_{\rm hor} = 3.3083$, lightcone slab $z \in [7.212, 7.804]$.

- **Generator A (primary; train $N=560$, val $N=120$, test $N=200$, disjoint seeds):** Zel'dovich CIC-displaced density + linear LOS velocity-gradient RSD + Press–Schechter excursion-set ionization interpolated across $n_{\rm nodes} = 3$ redshift nodes in the saturated-heating limit ($T_S \gg T_{\rm CMB}$). Broad prior: $\zeta \in [14, 120]$ (log-uniform), $T_{\rm vir} \in [6\times 10^3, 1.5\times 10^5]\,\mathrm{K}$ (log-uniform), $R_{\rm mfp} \in [8, 50]\,\mathrm{cMpc}$ (uniform), restricted to patchy EoR $0.10 \le f_{\rm ion} \le 0.90$.
- **Generator B1 (OOD, $N=150$, never seen in training):** Inhomogeneous density-dependent recombination barrier $1 + c_{\rm rec}(1+\delta_m)^{\gamma_{\rm rec}}$ ($c_{\rm rec} \in [0.6, 1.4], \gamma_{\rm rec} \in [1.0, 1.5]$).
- **Generator B2 (OOD, $N=150$, never seen in training):** Non-excursion-set lognormally biased Poisson overlapping spheres ($\ln(1+b_1) \in [0.88, 4.22]$, disjoint from Gen A $[4.39, 6.57]$).

### 2.3 Matched interferometer response, thermal noise & foreground mask ([instrument_summaries.py](file://code/instrument_summaries.py))

All summaries operate on the identical cube $T_{\rm obs}(\mathbf{k}) = W(\mathbf{k})\,[B_{\rm psf}(\mathbf{k})\,(T_b(\mathbf{k}) + n(\mathbf{k}))]$ after per-channel mean subtraction ($k_\perp = 0$ removed), with SKA1-Low-like core array ($B_{\min} = 35\,\mathrm{m}$, $B_{\max} = 2000\,\mathrm{m}$, $N_{\rm core} = 224$, $A_{\rm eff} = 600\,\mathrm{m}^2$, $\sigma_\perp = 5.215\,\mathrm{cMpc}$, $\sigma_\parallel = 1.352\,\mathrm{cMpc}$, 75%/25% core+skirt baseline density) and hard EoR-window mask $W(\mathbf{k}) = \mathbf{1}[k_{\perp,\min} < k_\perp \le k_{\perp,\max} \;\land\; |k_\parallel| > m k_\perp + b]$.

| Regime | $m$ | $b$ [cMpc$^{-1}$] | Surviving modes | Core noise [mK] | Beam-win noise [mK] | Sample Wiener SNR | Max wedge-leak diff |
|---|---:|---:|---:|---:|---:|---:|---:|
| `none_1000h` | 0.00 | 0.00 | 43.46% | 55.60 | 2.64 | 4.51 | **`0.0e+00`** |
| `moderate_1000h` (primary) | 0.70 | 0.03 | 27.12% | 55.60 | 2.18 | 3.11 | **`0.0e+00`** |
| `horizon_1000h` | 3.3083 | 0.05 | 2.05% | 55.60 | 0.99 | 1.86 | **`0.0e+00`** |
| `moderate_100h` | 0.70 | 0.03 | 27.12% | 175.83 | 6.89 | 1.43 | **`0.0e+00`** |

**Summary families tested (exact dims in `moderate_1000h`):**
- **2-point baselines:** `PS1D` (13), `PS2D` (30; 37 `none`, 25 `horizon`), `PS2Dz` (43; 49 `none`, 31 `horizon`), and combined **`PS_all = PS1D+PS2D+PS2Dz`** (86; 99 `none`, 69 `horizon`).
- **Non-Gaussian summaries (on fixed data-independent instrument-Wiener-filtered EoR-window cube):** `PDF` (40), `Betti` (39), `MF` (39), `EDTproxy` (44), `BandWST` (45).
- **Combined PS + NG:** `PS1D+MF` (52), `PS2D+MF` (69), `PS_all+MF` (125), `PS1D+MNG` (220), `MNG_only` (207), `PS2D+MNG` (237), **`PS_all+MNG`** (293; 306 `none`, 276 `horizon`).

![Lightcone slice, exact 3D EDT, observed Wiener maps, and cylindrical foreground wedge](figures/fig1_lightcone_and_wedge.png)
![Target diversity across Generators A, B1, and B2](figures/fig2_targets_vs_fion.png)

---

## 3. Matched Nonlinear Inference Pipeline & Calibration Methodology

The original submission used a **linear** `RidgeCV` Stage A compressor, which created an asymmetric bottleneck against power-spectrum baselines because $P_{21}(k)$ turns over non-monotonically with $f_{\rm ion}$ while real-space Minkowski functionals change sign between early and late reionization. Our revised pipeline ([train_sbi_clean.py](file://code/train_sbi_clean.py), [run_core4_and_summary.py](file://code/run_core4_and_summary.py)) applies the **exact same nonlinear two-stage inference** to every summary family:

1. **Stage A (Strictly train-only exact analytic LOO Matérn-3/2 Kernel Ridge compressor):** Inside `train` ($N=560$), we fit multi-output Matérn-3/2 Kernel Ridge Regression with **2 shared scalar hyperparameters** $(\ell, \alpha)$ across targets, chosen by minimizing exact analytic Leave-One-Out MSE via eigendecomposition (Rasmussen & Williams Eq. 5.12: $\mathbf{r}_{\rm LOO} = (K^{-1}Y)/\mathrm{diag}(K^{-1})$). Using a shared kernel preserves cross-target geometry without adding per-target tuning degrees of freedom, and exact LOO ($N-1=559$ vs $N=560$) avoids fold-size residual shift. Validation ($N=120$), test ($N=200$), surrogate, and OOD splits are transformed strictly with the full-train-only preprocessor and kernel weights.
2. **Stage B (`ResidualFullCovMDN` ensemble):** Compact residual-anchored Cholesky mixture density network ($K=4$, $E=3$ for 8D / $E=5$ for 4D core, early-stopped on `val` NLL) modeling $p(\mathbf{y}_{\rm std} - \mathbf{z} \mid \mathbf{z})$.
3. **Independent cross-checks (all strictly matched across summaries):**
   - Standalone **Matérn-3/2 Gaussian Process regression** (`GaussianProcessRegressor`) on both `train=560` and `train+val=680`.
   - **Log-warped positive-size 4D posteriors** (`ln(edt_mean), ln(edt_q90), ln(1+b0), ln(1+b1)`) transformed back to physical units via the exact Jacobian $\ln\mu_d + \ln q_{90}$ (curing early-to-late EoR heteroscedasticity).
   - **3D strictly continuous targets** $(\mu_d, \ln(1+b_0), \ln(1+b_1))$ free of discrete $q_{90}$ lattice atoms.
   - Closed-form multivariate Gaussian residual likelihood and `ConditionalRealNVP` normalizing flows ($E=3$).
4. **Evaluation (untouched test split, $N=200$):** Mean and per-target nRMSE, $R^2$, joint physical NLL, normalized CRPS (`nCRPS`), generalized $\log_{10}\mathrm{FoM}$, marginal coverage (68.3%, 90%), SBC PIT KS $p$-values, TARP multivariate expected coverage MSE $\mathcal{C}$, and paired bootstrap 95% CIs (2,000 resamples) against **both** `PS_all` and the best-NLL power spectrum (`PS1D`).

---

## 4. Main Results

### 4.1 8D full target vector across all 4 regimes ([sbi_results.json](file://data/sbi_results.json), [ablation_table.csv](file://data/ablation_table.csv))

| Regime | Summary | `d_in` $\to 8$ | Mean nRMSE | Mean $R^2$ | nCRPS | 8D NLL (Gauss) | `TARP` $\mathcal{C}$ | Mid-EoR nRMSE | $\ln(1+b_0)$ | $\ln(1+b_1)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `none_1000h` | `PS1D` | 13 | 0.256 | 0.931 | 0.109 | -3.15 (+0.62) | 0.004 | 0.353 | 0.180 | 0.375 |
| `none_1000h` | `PS2D` | 37 | 0.259 | 0.930 | 0.119 | -1.71 (+1.05) | 0.003 | 0.407 | 0.193 | 0.359 |
| `none_1000h` | `PS2Dz` | 49 | 0.243 | 0.935 | 0.120 | -0.85 (+1.53) | 0.004 | 0.386 | 0.215 | 0.449 |
| `none_1000h` | **`PS_all`** | 99 | **0.209** | **0.953** | **0.101** | -1.67 (+0.67) | 0.012 | **0.348** | **0.172** | **0.357** |
| `none_1000h` | `MF` | 39 | 0.142 | 0.978 | 0.067 | -4.10 (-1.95) | 0.021 | 0.207 | 0.142 | 0.229 |
| `none_1000h` | `PS1D+MF` | 52 | 0.146 | 0.977 | 0.067 | **-4.36** (-2.12) | 0.014 | 0.213 | **0.127** | **0.188** |
| `none_1000h` | **`PS2D+MNG`** | 244 | **0.125** | **0.983** | **0.061** | -3.89 (-2.01) | 0.029 | 0.205 | 0.137 | 0.198 |
| `none_1000h` | `PS_all+MNG` | 306 | 0.129 | 0.982 | 0.064 | -3.45 (-1.91) | 0.021 | **0.198** | 0.133 | 0.206 |
| `moderate_1000h` | `PS1D` | 13 | 0.362 | 0.861 | 0.154 | -2.21 (+1.88) | 0.024 | 0.435 | **0.199** | 0.467 |
| `moderate_1000h` | `PS2D` | 30 | 0.363 | 0.861 | 0.163 | -1.32 (+2.07) | 0.016 | 0.499 | 0.209 | 0.467 |
| `moderate_1000h` | `PS2Dz` | 43 | 0.338 | 0.880 | 0.153 | -0.73 (+2.35) | 0.004 | 0.437 | 0.241 | 0.462 |
| `moderate_1000h` | **`PS_all`** | 86 | **0.330** | **0.885** | **0.149** | -1.14 (+1.99) | 0.011 | **0.429** | 0.209 | **0.443** |
| `moderate_1000h` | `MF` | 39 | 0.299 | 0.904 | 0.144 | -0.55 (+2.05) | 0.016 | 0.485 | 0.287 | 0.502 |
| `moderate_1000h` | `EDTproxy` | 44 | 0.382 | 0.840 | 0.179 | -0.47 (+3.13) | 0.015 | 0.653 | 0.363 | 0.680 |
| `moderate_1000h` | `BandWST` | 45 | 0.443 | 0.798 | 0.212 | +0.20 (+3.44) | 0.023 | 0.762 | 0.304 | 0.552 |
| `moderate_1000h` | `PS1D+MF` | 52 | 0.283 | 0.915 | 0.129 | -1.22 (+1.41) | 0.022 | 0.429 | **0.196** | 0.397 |
| `moderate_1000h` | `PS2D+MF` | 69 | 0.280 | 0.917 | 0.132 | -0.82 (+1.47) | 0.027 | 0.458 | 0.199 | 0.397 |
| `moderate_1000h` | `PS_all+MF` | 125 | 0.285 | 0.914 | 0.132 | -0.80 (+1.65) | 0.010 | 0.411 | 0.200 | 0.403 |
| `moderate_1000h` | `PS2D+MNG` | 237 | 0.274 | 0.921 | 0.124 | -1.40 (+1.30) | 0.006 | 0.421 | **0.196** | 0.393 |
| `moderate_1000h` | **`PS_all+MNG`** | 293 | **0.269** | **0.924** | **0.123** | -1.16 (+1.27) | **0.003** | **0.390** | 0.198 | **0.380** |
| `horizon_1000h` | `PS1D` | 13 | 0.609 | 0.611 | 0.285 | +0.25 (+3.82) | 0.012 | 0.960 | **0.296** | 0.647 |
| `horizon_1000h` | `PS2D` | 25 | 0.596 | 0.630 | 0.280 | +0.46 (+3.99) | 0.010 | 0.946 | 0.315 | 0.637 |
| `horizon_1000h` | `PS2Dz` | 31 | 0.541 | 0.699 | 0.259 | +0.73 (+4.00) | 0.018 | 0.861 | 0.329 | 0.606 |
| `horizon_1000h` | **`PS_all`** | 69 | **0.526** | **0.716** | **0.253** | +0.94 (+4.02) | 0.029 | **0.842** | 0.332 | **0.615** |
| `horizon_1000h` | `PS1D+MF` | 52 | 0.490 | 0.754 | 0.241 | +1.09 (+3.87) | 0.006 | 0.813 | 0.322 | 0.603 |
| `horizon_1000h` | `PS_all+MF` | 108 | 0.472 | 0.773 | 0.233 | +1.30 (+4.11) | 0.018 | 0.800 | 0.354 | 0.605 |
| `horizon_1000h` | **`PS_all+MNG`** | 276 | **0.456** | **0.788** | **0.225** | +0.86 (+3.85) | 0.024 | **0.788** | 0.331 | **0.580** |
| `moderate_100h` | `PS1D` | 13 | 0.569 | 0.661 | 0.276 | +1.29 (+4.50) | 0.011 | 0.879 | 0.586 | 0.883 |
| `moderate_100h` | `PS2D` | 30 | 0.618 | 0.606 | 0.312 | +2.11 (+4.74) | 0.020 | 0.893 | 0.603 | 0.904 |
| `moderate_100h` | `PS2Dz` | 43 | 0.590 | 0.640 | 0.291 | +2.01 (+4.78) | 0.008 | 0.834 | 0.613 | 0.862 |
| `moderate_100h` | **`PS_all`** | 86 | **0.542** | **0.694** | **0.268** | +1.79 (+4.60) | 0.009 | **0.773** | **0.570** | **0.824** |
| `moderate_100h` | `PS1D+MF` | 52 | 0.527 | 0.708 | 0.254 | **+1.18** (+4.29) | 0.027 | 0.863 | 0.495 | 0.840 |
| `moderate_100h` | **`PS_all+MF`** | 125 | **0.507** | **0.730** | **0.247** | +1.49 (+4.36) | 0.020 | **0.763** | 0.511 | **0.806** |
| `moderate_100h` | `PS_all+MNG` | 293 | 0.519 | 0.716 | 0.254 | +1.65 (+4.36) | 0.006 | 0.854 | **0.493** | 0.827 |

**Standalone Gaussian Process regression cross-check (Matérn-3/2 + WhiteKernel, 8D mean nRMSE):**

| Split | Regime | `PS2D` (`b0`, `b1`) | `PS_all` (`b0`, `b1`) | `PS_all+MF` | `PS_all+MNG` (`b0`, `b1`) |
|---|---|---:|---:|---:|---:|
| `train=560` | `none_1000h` | 0.253 (0.191, 0.363) | 0.203 (0.171, 0.357) | 0.150 | **0.127** (0.128, 0.203) |
| `train=560` | `moderate_1000h` | 0.358 (0.208, 0.468) | 0.334 (0.210, 0.454) | 0.293 | **0.267** (0.199, 0.383) |
| `train=560` | `horizon_1000h` | 0.588 (0.315, 0.640) | 0.531 (0.313, 0.611) | 0.487 | **0.457** (0.318, 0.582) |
| `train=560` | `moderate_100h` | 0.633 (0.612, 0.942) | 0.564 (0.569, 0.838) | **0.515** | 0.528 (0.487, 0.839) |
| `train+val=680` | `none_1000h` | 0.254 (0.192, 0.350) | 0.207 (0.175, 0.350) | 0.150 | **0.128** (0.124, 0.195) |
| `train+val=680` | `moderate_1000h` | 0.343 (0.202, 0.454) | 0.320 (0.206, 0.430) | 0.288 | **0.259** (0.196, 0.370) |
| `train+val=680` | `horizon_1000h` | 0.586 (0.312, 0.639) | 0.517 (0.307, 0.600) | 0.466 | **0.451** (0.312, 0.566) |
| `train+val=680` | `moderate_100h` | 0.629 (0.614, 0.933) | 0.560 (0.567, 0.837) | **0.520** | 0.527 (0.490, 0.843) |

Both `train=560` and `train+val=680` standalone GP runs closely match our nonlinear LOO-KRR + MDN pipeline across all four regimes, confirming that the power-spectrum baselines are not underfit and that the remaining non-Gaussian gains (strong on EDT sizes, modest on $\ln(1+b_1)$ in `moderate_1000h`, null on $\ln(1+b_0)$ under the wedge) are architecture-invariant.

### 4.2 4D core $(\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1))$ & 3D continuous $(\mu_d, \ln(1+b_0), \ln(1+b_1))$ joint NLL and calibration ([sbi_core4.json](file://data/sbi_core4.json))

| Regime | Summary | 4D nRMSE | 4D NLL (LW NLL) | 4D nCRPS | FoM | `TARP` $\mathcal{C}$ | Paired $\Delta\mathrm{NLL}$ vs `PS_all` [95% CI] | Paired $\Delta\mathrm{NLL}$ vs best-NLL PS [95% CI] |
|---|---|---:|---:|---:|---:|---:|---|---|
| `none_1000h` | `PS1D` | 0.271 | -0.24 (-0.66) | 0.119 | 3.69 | 0.003 | — | ref (`PS1D`) |
| `none_1000h` | `PS2D` | 0.268 | +0.46 (+0.25) | 0.124 | 3.91 | 0.004 | — | — |
| `none_1000h` | `PS_all` | 0.225 | +0.38 (-0.04) | 0.112 | 3.66 | 0.010 | ref | — |
| `none_1000h` | **`PS1D+MF`** | 0.150 | **-1.17** (**-1.49**) | **0.072** | 3.95 | 0.024 | **`-1.548 [-1.798, -1.288]`** | **`-0.932 [-1.202, -0.668]`** |
| `none_1000h` | **`PS_all+MNG`** | **0.143** | -0.81 (-1.41) | 0.073 | **4.01** | 0.029 | **`-1.188 [-1.418, -0.957]`** | **`-0.571 [-0.873, -0.267]`** |
| `moderate_1000h` | `PS1D` | 0.369 | **+0.49** (+0.15) | 0.162 | 3.27 | 0.012 | — | ref (`PS1D`) |
| `moderate_1000h` | `PS2D` | 0.365 | +0.72 (+0.75) | 0.163 | 3.54 | 0.002 | — | — |
| `moderate_1000h` | `PS2Dz` | 0.352 | +0.97 (+0.57) | 0.162 | 3.34 | 0.001 | — | — |
| `moderate_1000h` | `PS_all` | 0.342 | +0.70 (+0.59) | 0.156 | 3.60 | 0.003 | ref | — |
| `moderate_1000h` | `PS1D+MF` | 0.294 | +0.50 (+0.29) | 0.136 | **3.70** | 0.001 | `-0.205 [-0.433, +0.009]` | `+0.009 [-0.189, +0.206]` |
| `moderate_1000h` | `PS2D+MF` | 0.293 | +0.66 (+0.29) | 0.139 | 3.59 | 0.001 | `-0.038 [-0.260, +0.168]` | `+0.176 [-0.021, +0.378]` |
| `moderate_1000h` | `PS_all+MF` | 0.303 | +0.62 (+0.27) | 0.140 | 3.57 | 0.005 | `-0.080 [-0.209, +0.051]` | `+0.134 [-0.070, +0.348]` |
| `moderate_1000h` | **`PS_all+MNG`** | **0.286** | +0.50 (**+0.09**) | **0.133** | 3.63 | 0.003 | **`-0.203 [-0.390, -0.019]`** (LW: **`-0.501 [-0.659, -0.337]`**) | `+0.011 [-0.189, +0.222]` (LW: `-0.057 [-0.262, +0.139]`) |
| `horizon_1000h` | `PS1D` | 0.586 | **+1.77** (+1.60) | 0.276 | 2.56 | 0.003 | — | ref (`PS1D`) |
| `horizon_1000h` | `PS2D` | 0.564 | +1.99 (+1.73) | 0.269 | 2.67 | 0.003 | — | — |
| `horizon_1000h` | `PS_all` | 0.502 | +2.05 (+1.61) | 0.246 | 2.71 | 0.003 | ref | — |
| `horizon_1000h` | `PS1D+MF` | 0.470 | +1.81 (**+1.45**) | 0.228 | 2.67 | 0.002 | **`-0.236 [-0.441, -0.042]`** | `+0.046 [-0.125, +0.208]` (LW: **`-0.150 [-0.289, -0.005]`**) |
| `horizon_1000h` | **`PS_all+MNG`** | **0.442** | +1.85 (+1.59) | **0.218** | 2.68 | 0.008 | **`-0.197 [-0.354, -0.031]`** | `+0.085 [-0.079, +0.243]` |
| `moderate_100h` | `PS1D` | 0.623 | +2.74 (+2.11) | 0.315 | 2.09 | 0.005 | — | — |
| `moderate_100h` | `PS_all` | 0.585 | +2.67 (+2.02) | 0.293 | 2.20 | 0.003 | ref | ref (`PS_all`) |
| `moderate_100h` | **`PS_all+MF`** | **0.554** | **+2.39** (**+1.88**) | **0.276** | 2.39 | 0.006 | **`-0.287 [-0.409, -0.166]`** (LW: **`-0.139 [-0.269, -0.011]`**) | **`-0.287 [-0.409, -0.166]`** |
| `moderate_100h` | `PS_all+MNG` | 0.560 | +2.55 (+2.03) | 0.278 | **2.43** | 0.001 | `-0.123 [-0.290, +0.041]` | `-0.123 [-0.290, +0.041]` |

**Primary-regime (`moderate_1000h`) per-target 4D core nRMSE with paired bootstrap 95% CIs (`PS_all+MNG` vs `PS_all`):**
- $\mu_d$: `0.349` (`PS_all`) $\to$ **`0.263`** (`PS_all+MNG`), $\Delta = -0.086\;[-0.128, -0.042]$ ($p<0 = 1.000$)
- $q_{90}$: `0.358` (`PS_all`) $\to$ **`0.294`** (`PS_all+MNG`), $\Delta = -0.064\;[-0.106, -0.021]$ ($p<0 = 1.000$)
- $\ln(1+b_0)$: `0.212` (`PS_all`; `PS1D` `0.199`) $\to$ `0.197` (`PS_all+MNG`), $\Delta = -0.015\;[-0.032, +0.002]$ ($p<0 = 0.960$; **no significant gain over `PS1D` or `PS_all`**)
- $\ln(1+b_1)$: `0.447` (`PS_all`; `PS2D` `0.468`) $\to$ **`0.389`** (`PS_all+MNG`), $\Delta = -0.058\;[-0.096, -0.018]$ ($p<0 = 1.000$; **modest significant gain**)
- 4D mean `nCRPS`: `0.156` (`PS_all`; `PS1D` `0.162`) $\to$ **`0.133`** (`PS_all+MNG`), $\Delta = -0.0232\;[-0.0343, -0.0118]$.

**Why `PS1D` rivals `PS_all+MNG` in 4D NLL at `moderate_1000h` & strictly continuous 3D check:**
In 4D, `edt_q90` is both tightly collinear with `edt_mean` ($\rho = 0.992$) and quantized onto 5 discrete grid-distance atoms for 53.5% of test cubes (`4.2426 cMpc` alone accounts for 22.0%). At early EoR ($f_{\rm ion} < 0.35$), where the 21-cm field is nearly Gaussian, low-dimensional `PS1D` ($d=13$) achieves very sharp density on those discrete atoms, offsetting `PS_all+MNG`'s advantage in mid/late EoR. On the **strictly continuous 3D target vector** $(\mu_d, \ln(1+b_0), \ln(1+b_1))$ in `moderate_1000h`, `PS_all+MNG` significantly lowers joint NLL against **both** `PS_all` (`-0.14 -> -0.53`, $\Delta = -0.389\;[-0.559, -0.215]$) **and** `PS1D` (`-0.32 -> -0.53`, $\Delta = -0.216\;[-0.385, -0.044]$), while cutting 3D `nRMSE` `0.331 -> 0.272` (`-17.8% [-24.1%, -11.0%]`) and `nCRPS` `0.157 -> 0.133` (`-0.0244 [-0.0363, -0.0131]`).

![Ablation across summary families and regimes](figures/fig3_ablation_comparison.png)
![Held-out parity plots for PS_all vs PS_all+MNG under moderate wedge 1000h](figures/fig4_pred_vs_true.png)
![TARP, marginal coverage, and SBC PIT KS calibration](figures/fig5_calibration_tarp_sbc.png)

---

## 5. Control Tests, Robustness & Convergence

### 5.1 Phase-randomized Gaussian surrogate null test (`moderate_1000h`)

Randomizing Fourier phases inside $W(\mathbf{k}) = 1$ preserves the exact 3D $|T_{\rm obs}(\mathbf{k})|$, PSF, noise spectrum, and wedge mask while destroying higher-order phase correlations:
- **Re-trained from scratch on surrogates (4D core):** `SUR4 PS1D`: `nRMSE = 0.369, NLL = +0.48, nCRPS = 0.162`; `SUR4 PS2D`: `0.367, +0.92, 0.166`; `SUR4 PS_all`: `0.369, +0.99, 0.169` vs `SUR4 MF`: `0.480, +1.78, 0.230`; `SUR4 PS1D+MF`: `0.377, +1.02, 0.172` ($\Delta\mathrm{nRMSE} = +0.008\;[-0.014, +0.030]$, $\Delta\mathrm{NLL} = +0.537\;[+0.366, +0.695]$); `SUR4 PS_all+MNG`: `0.364, +1.20, 0.169` ($\Delta\mathrm{nRMSE} = -0.005\;[-0.030, +0.019]$ vs `SUR4 PS_all`, $\Delta\mathrm{NLL} = +0.210\;[+0.039, +0.376]$). The non-Gaussian gain vanishes completely when Fourier phases are randomized.
- **Re-trained from scratch on surrogates (8D targets):** `SUR PS1D`: `0.360`, `SUR PS2D`: `0.361`, `SUR PS2Dz`: `0.386`, `SUR PS_all`: `0.362` vs `SUR MF`: `0.447`, `SUR PS1D+MF`: `0.364`, `SUR PS_all+MF`: `0.348`, `SUR PS_all+MNG`: `0.353` (confirming the non-Gaussian gain vanishes relative to real `0.330 -> 0.269`).
- **1D global $f_{\rm ion}$ bridge to Cerardi et al. (2026):** `moderate_1000h`: `PS1D` RMSE `0.0376` (`NLL=-1.930`), `PS2D` `0.0378`, `PS_all` `0.0357` (`NLL=-1.939`) $\to$ `PS_all+MNG` **`0.0334`** (`sig68=0.0352, cov68=0.705, NLL=-1.993`); `horizon_1000h`: `PS_all` `0.0835` (`NLL=-1.143`) $\to$ `PS_all+MNG` **`0.0762`** (`cov68=0.675, NLL=-1.237`).
- **Resolution-converged smoothed mask ($R_s = 3.0\,\mathrm{cMpc}$, 8D):** `moderate_1000h`: `PS2D = 0.348`, `PS_all = 0.317` $\to$ `PS1D+MF = 0.277`, `PS_all+MNG = 0.279` (`R²=0.917, TARP=0.002`); `horizon_1000h`: `PS2D = 0.567`, `PS_all = 0.511` $\to$ `PS_all+MNG = 0.448` (`R²=0.796, TARP=0.022`).
- **Architecture cross-check (`ConditionalRealNVP` flow, 8D, $E=3$):** `moderate_1000h`: `PS2D = 0.358`, `PS_all = 0.328` (`b0=0.207, b1=0.443`) $\to$ `PS_all+MF = 0.277` $\to$ **`PS_all+MNG = 0.259`** (`R²=0.929, NLL=-2.25, TARP=0.004, b0=0.194, b1=0.372`); `horizon_1000h`: `PS2D = 0.604`, `PS_all = 0.514` $\to$ **`PS_all+MNG = 0.441`** (`R²=0.801, TARP=0.009`).
- **Training-set size & ensemble convergence (`moderate_1000h`, 8D):** $N_{\rm train} = 140 \to 280 \to 420 \to 560$: `PS2D` `0.474 -> 0.384 -> 0.380 -> 0.361`, `PS_all` `0.415 -> 0.345 -> 0.343 -> 0.332`, `PS_all+MNG` `0.326 -> 0.280 -> 0.279 -> 0.270` (`PS_all+MNG` consistently leads `PS_all` by `0.06–0.09` nRMSE at every sample size). Ensemble size $E = 1 \to 3 \to 5 \to 7$ (`PS_all+MNG`): nRMSE `0.272 -> 0.270 -> 0.271 -> 0.270`, NLL `-0.44 -> -1.06 -> -1.11 -> -1.08`, TARP $\mathcal{C}$ `0.035 -> 0.020 -> 0.013 -> 0.009`.
- **OOD Gen B1/B2:** Full nonlinear OOD metrics are saved in [sbi_results.json](file://data/sbi_results.json) and [sbi_core4.json](file://data/sbi_core4.json) (plotted in Fig. 6).

### 5.2 Grid, box-size & lightcone-node convergence ([verification_checks.json](file://data/verification_checks.json))

**Grid resolution** ($L = 192\,\mathrm{cMpc}$, shared $128^3$ Fourier modes, $z=7.5$ coeval slice):

| $N$ | $\Delta x$ [cMpc] | Raw $f_{\rm ion}$ | Raw $\mu_d$ | Raw $b_0$ | Raw $b_1$ | $R_s=3\,\mathrm{cMpc}$ $\mu_d$ | $R_s=3$ $b_0$ | $R_s=3$ $b_1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 6.00 | 0.410 | 6.58 | 3.8 | 107.9 | 6.99 | 3.1 | 57.9 |
| 48 | 4.00 | 0.372 | 4.64 | 14.4 | 293.5 | 5.50 | 9.3 | 45.1 |
| **64 (primary)** | **3.00** | 0.361 | 3.77 | 44.5 | 516.7 | 4.81 | 14.6 | 34.5 |
| 96 | 2.00 | 0.339 | 2.95 | 231.4 | 1062.6 | 4.13 | 17.9 | 18.4 |
| 128 (+1 step) | 1.50 | 0.331 | 2.59 | 695.4 | 1494.8 | 3.83 | 18.9 | 15.5 |

*Finding:* Raw excursion-set Betti densities diverge as $\Delta x \to 0$, whereas smoothing at fixed physical scale $R_s = 3.0\,\mathrm{cMpc}$ converges between $N=96$ and $N=128$.

**Box size** (fixed $\Delta x = 3.0\,\mathrm{cMpc}$, 4 seeds averaged): $L = 144$ (`N=48`): $\mu_d = 3.85 \pm 0.05, q_{90} = 6.35, b_0 = 53.5, b_1 = 501.9$; **$L = 192$ (`N=64`, primary)**: `4.14 ± 0.13, 7.13, 46.7, 475.0`; $L = 240$ (`N=80`): `4.21 ± 0.10, 7.15, 53.0, 482.0`; **$L = 288$ (`N=96`)**: `4.36 ± 0.03, 7.19, 48.7, 473.0`.

**Lightcone nodes** ($64^3$): `n_nodes = 3`: $f_{\rm ion} = 0.3773, \mu_d = 4.094, q_{90} = 6.708, \beta_0 = 359, \beta_1 = 3383$; `4`: `0.3737, 4.094, 6.708, 359, 3400`; `5`: `0.3717, 4.073, 6.708, 359, 3436`; `7`: `0.3700, 4.059, 6.708, 360, 3469`.

![Training-size convergence, null & OOD controls, and per-target gains](figures/fig6_convergence_and_controls.png)

---

## 6. Weakest Step, Scope & What Remains Open

- **Weakest step:** Training and test lightcones come from a **semi-numerical excursion-set forward model** (Zel'dovich density + linear RSD + Press–Schechter barrier, saturated heating $T_S \gg T_{\rm CMB}$) at a single central redshift $z_c = 7.5$ with idealized linear PSF, Gaussian radiometer noise, and hard foreground-wedge mask.
- **Scoped limitations under matched nonlinear inference:**
  1. In the primary regime (`moderate_1000h`), $\ln(1+b_0)$ shows **no statistically significant improvement** over matched nonlinear power spectra (`PS1D` `0.199`, `PS_all` `0.212` vs `PS_all+MNG` `0.197`, $\Delta = -0.015\;[-0.032, +0.002]$), and 4D joint NLL does not significantly beat `PS1D` (`+0.011 [-0.189, +0.222]` linear; `-0.057 [-0.262, +0.139]` log-warped), owing to early-EoR Gaussianity and discrete lattice quantization of $q_{90}$ (whereas 3D strictly continuous NLL and 4D `nCRPS` improve significantly over every power-spectrum baseline).
  2. Under the full horizon wedge (`horizon_1000h`, 2.0% surviving modes) and shallower 100 h integration (`moderate_100h`), Betti-number gains are small or insignificant, and overall error reductions narrow to `~13%` and `~6.5%` respectively.
  3. Real-world interferometric systematics (residual foreground emission, chromatic primary-beam sidelobes, correlated gain calibration errors) and full coupled hydrodynamic radiative-transfer simulations across multiple redshifts with $T_S \sim T_{\rm CMB}$ remain open.
  4. Out-of-distribution morphological shifts degrade posterior coverage (`Gen B1`) or break down (`Gen B2`), and information-optimal wedge-equivariant learned summaries (3D CNN/GNN) remain to be tested.

---

## 7. Exact Reproduction Commands

All data files (`4.4 MB` compact summary cache + JSON/CSV outputs + 6 figures) are self-contained inside `submission/` (single core, `< 1 GB` RAM):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# 1. Verification checks (gudhi Betti exactness, 0.0 wedge invariance, grid/box/node convergence; ~1 min)
PYTHONPATH=submission/code python3 -u submission/code/run_experiments.py --stage verify

# 2. Reproduce revised nonlinear SBI training, GP cross-checks, 4D/3D core checks, and figures from cached summaries
PYTHONPATH=submission/code python3 -u submission/code/train_sbi_clean.py
PYTHONPATH=submission/code python3 -u submission/code/run_core4_and_summary.py
PYTHONPATH=submission/code python3 -u submission/code/run_experiments.py --stage plots
```
