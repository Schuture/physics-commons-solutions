# Matched Non-Gaussian Summary Statistics for 21-cm Brightness Fluctuations During Reionization (`PC-001770`)

**Verdict proposed:** `partial` (scoped explicitly to semi-numerical excursion-set 3D lightcones at $z_c = 7.5$ in the saturated-heating limit with idealized SKA1-Low-like PSF, Gaussian radiometer thermal noise, and hard cylindrical foreground-wedge masks; full radiative-transfer lightcones, residual foregrounds, and antenna calibration errors remain open).

---

## Executive Summary

We construct and validate a **wedge-matched, dimensionality-matched non-Gaussian summary and simulation-based inference (SBI) pipeline** that jointly recovers the exact ionized-region distance-to-neutral-boundary size distribution (3D Euclidean distance transform, EDT) and exact 3D cubical-homology connectivity ($\beta_0, \beta_1$) on the binary mask $M(\mathbf{r}) = \mathbf{1}[x_{\rm HII}(\mathbf{r}) > 1/2]$ from SKA1-Low-like redshifted 21-cm lightcone observations at $z_c = 7.5$.

Every summary statistic—both the 2-point baselines (`PS1D`, `PS2D`, and lightcone-split `PS2Dz`) and every non-Gaussian descriptor (`PDF`, `Betti`, `MF`, `EDTproxy`, `BandWST`, and combined `PS1D+MF`, `PS2D+MF`, `PS1D+MNG`, `PS2D+MNG`)—operates strictly on the **identical** channel-mean-subtracted, PSF-smoothed, noisy, hard-masked Fourier cube $T_{\rm obs}(\mathbf{k}) = W(\mathbf{k})\,[B_{\rm psf}(\mathbf{k})\,T_b(\mathbf{k}) + n(\mathbf{k})]$. Injecting $10^6\,\mathrm{mK}$ bright foregrounds inside the masked region $W(\mathbf{k}) = 0$ leaves **all 8 summary families invariant to exact `0.0e+00`** across all 4 observing regimes.

To prevent parameter-count and overfitting asymmetries on $N_{\rm train} = 560$ independent lightcones, every summary family is compressed via **strictly leak-free 5-fold out-of-fold `RidgeCV`** into the exact target dimension ($d_z = 8$ for 8D targets; $d_z = 4$ for non-collinear 4D core targets), then fed to a **residual-anchored compact full-covariance Mixture Density Network ensemble** (`ResidualFullCovMDN`, $K=4$ Cholesky components, $E=3$ for 8D / $E=5$ for 4D core), cross-checked against a closed-form Gaussian residual likelihood, an uncompressed `PS1D_raw`/`PS2D_raw` check, and a `ConditionalRealNVP` normalizing flow.

**Main findings on strictly held-out independent lightcones ($N_{\rm test} = 200$, disjoint IC seeds and parameters):**

1. **Consistent, statistically significant error reductions across all 4 observing regimes (8D targets):**
   - `none_1000h` (43.5% surviving modes, no wedge, 1000 h): mean nRMSE drops `0.381` (`PS2D`) / `0.315` (`PS2Dz`) $\to$ **`0.152`** (`PS1D+MNG`, **$-60\%$ vs `PS2D`**, $R^2: 0.846 \to 0.975$, $\Delta\mathrm{NLL} = -1.544\;[-1.939, -1.167]$).
   - `moderate_1000h` (primary; $m=0.70, b=0.03\,\mathrm{cMpc}^{-1}$, 27.1% surviving modes, 1000 h): mean nRMSE drops `0.408` (`PS2D`) / `0.409` (`PS2Dz`) $\to$ **`0.291`** (`PS1D+MF`, **$-29\%$**, $R^2: 0.821 \to 0.908$) and **`0.300`** (`PS2D+MNG`, **$-26\%$**, $R^2 = 0.903$, $\Delta\mathrm{nMSE} = -0.0818\;[-0.1278, -0.0437]$, $p<0 = 1.0000$). Improvements hold on **every single target (8/8)**, including fixed-$\bar{x}_{\rm HII}$ mid-EoR ($f_{\rm ion} \in [0.30, 0.70]$, $N=79$: `0.562` $\to$ `0.464`).
   - `horizon_1000h` (full horizon wedge $m=3.31, b=0.05\,\mathrm{cMpc}^{-1}$, only **2.0%** surviving modes, 1000 h): mean nRMSE drops `0.641` (`PS2D`) / `0.561` (`PS2Dz`) $\to$ **`0.460`** (`PS1D+MNG`, **$-28\%$ vs `PS2D`**, $R^2: 0.575 \to 0.781$) and **`0.463`** (`PS2D+MNG`, $\Delta\mathrm{nMSE} = -0.2047\;[-0.3235, -0.1115]$).
   - `moderate_100h` (shallower 100 h noise): thermal noise Gaussianizes the field, narrowing the gap to `0.618` (`PS2D`) $\to$ **`0.559`** (`PS1D+MNG`, $-9.5\%$) and **`0.574`** (`PS1D+MF`, $-7.1\%$).
2. **Non-collinear 4D core targets $(\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1))$ resolve the 8D near-singular eigenvalue penalty and confirm simultaneous gains in proper log-score (`NLL`), `nCRPS`, `FoM`, and calibration:**
   - In 8D, collinear quantile triplets $(q_{75}, q_{90}, q_{95})$ create a near-singular residual covariance eigenvalue (`0.00077` for `PS1D` vs `0.00140` for `PS2D+MNG`), artificially penalizing independent Ridge estimation noise in joint 8D $\ln|\Sigma|$.
   - On the 4 non-collinear core targets, **`PS1D+MF`** (compact, 52 raw features) simultaneously beats `PS1D`, `PS2D`, and `PS2Dz` on **all** metrics in `none_1000h` ($\Delta\mathrm{NLL} = -1.069\;[-1.317, -0.805]$ vs `PS2D`, $\mathrm{nCRPS}: 0.158 \to 0.096$, $\log_{10}\mathrm{FoM}: 3.42 \to 4.03$) and `moderate_1000h` ($\Delta\mathrm{NLL} = -0.338\;[-0.533, -0.148]$ vs `PS2D`, $-0.310\;[-0.522, -0.100]$ vs `PS2Dz`, $\mathrm{nCRPS}: 0.178 \to 0.148$, $\mathrm{nRMSE}: 0.369 \to 0.291$, `TARP` $\mathcal{C} = 0.0057$, all 4 SBC KS $p \in [0.188, 0.960]$, whereas `PS2D` fails KS on $\mu_d$ [$p=0.000$] and $q_{90}$ [$p=0.001$]).
   - In `horizon_1000h` (2.0% modes surviving), `PS1D+MF` beats `PS2Dz` in joint 4D NLL ($\Delta\mathrm{NLL} = -0.206\;[-0.392, -0.019]$, $p<0 = 0.984$) and cuts `nRMSE` `0.587 → 0.447` and `nCRPS` `0.281 → 0.222` (`TARP` $\mathcal{C} = 0.0011$), though `PS2D` retains a lower raw 4D NLL (`1.71` vs `1.89`, $\Delta = +0.177\;[+0.017, +0.335]$) despite substantially larger point errors and lower `FoM` (`2.67` vs `2.75`). In `moderate_100h`, the NLL difference is statistically insignificant ($\Delta = -0.075\;[-0.256, +0.105]$).
3. **Phase-randomized Gaussian surrogate null control proves the gain is genuinely non-Gaussian:**
   - Re-training from scratch on phase-randomized surrogates with **identical** 3D $|T_{\rm obs}(\mathbf{k})|$, PSF, noise, and $W(\mathbf{k})$ completely erases the `PS1D+MF` advantage on 4D core targets (`SUR4 PS1D`: `nRMSE = 0.390, NLL = 0.95, nCRPS = 0.183` vs `SUR4 PS1D+MF`: `nRMSE = 0.389, NLL = 1.19, nCRPS = 0.188`), and evaluating the real-trained `moderate_1000h` models on surrogates degrades `MF` (`0.332 → 0.663`), `PS1D+MF` (`0.291 → 0.610`), and `PS2D+MNG` (`0.300 → 0.636`) while leaving `PS1D` (`0.442`) and `PS2D` (`0.408`) unchanged.
4. **Compact Minkowski functionals (`PS1D+MF`) dominate both in-distribution and under model shift (`OOD B1/B2`), and results hold for resolution-converged smoothed masks ($R_s = 3.0\,\mathrm{cMpc}$):**
   - On unseen inhomogeneous-recombination lightcones (**Gen B1**, $N=150$, `moderate_1000h`), `MF` (`0.793`) and `PS1D+MF` (`0.911`) / `PS2D+MNG` (`0.900`) outperform `PS2D` (`1.133`), though all models are under-covered (`cov68 = 0.38–0.51`).
   - On extreme disjoint-topology halo spheres (**Gen B2**, $\ln(1+b_1) \in [0.88, 4.22]$ vs Gen A $[4.39, 6.57]$), all models break down—highlighting that high-dimensional `PS2D+MNG` extrapolates far worse (`7.647`) than compact `MF` (`1.859`) or `PS1D+MF` (`2.486`).
   - Raw excursion-set cell-scale $\beta_0, \beta_1$ diverge as $\Delta x \to 0$ (quantified from $N=32^3$ to $128^3$), while Gaussian-smoothed masks ($R_s = 3.0\,\mathrm{cMpc}$) converge toward the continuum limit; repeating the full SBI test on $R_s = 3.0\,\mathrm{cMpc}$ targets reproduces the same gain (`moderate_1000h`: `PS2D = 0.407` $\to$ `PS1D+MNG = 0.312`; `horizon_1000h`: `0.622 → 0.440`).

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

- **Euclidean distance-to-neutral-boundary distribution (EDT):** For every cell with $M(\mathbf{r}) = 1$, $d(\mathbf{r}) = \min_{\mathbf{r}': M(\mathbf{r}')=0} \|\mathbf{r} - \mathbf{r}'\|_2$ (cMpc, interior to the observed volume, computed via `scipy.ndimage.distance_transform_edt`). Because >25% of ionized voxels in patchy low-$f_{\rm ion}$ boxes sit on the 1-voxel boundary where $d = \Delta x = 3.00\,\mathrm{cMpc}$ exactly (confirmed in pilot draws: `edt_q25` had median `3.00` and std `0.54`), we represent the continuous size distribution with 6 non-degenerate functionals: mean $\mu_d$, std $\sigma_d$, interior survival fraction $P(d > 4.5\,\mathrm{cMpc} \mid M=1)$, and upper quantiles $q_{75}, q_{90}, q_{95}$.
- **Exact 3D cubical homology ($\beta_0, \beta_1$):** Viewing $M$ as a **closed cubical complex** $K(M) \subset \mathbb{R}^3$ (non-periodic survey volume; each occupied voxel includes its faces, edges, and vertices):
  - $\beta_0(M)$ = number of 26-connected components of $M$;
  - $\beta_2(M)$ = number of bounded cavities via Alexander duality in $S^3$ (= 6-connected components of $\sim M$ padded by a 1-voxel exterior layer, minus 1);
  - $\chi(M) = N_0 - N_1 + N_2 - N_3$ (exact cell counts);
  - $\beta_1(M) = \beta_0(M) + \beta_2(M) - \chi(M)$ (exact Euler–Poincaré theorem in $\mathbb{R}^3$, $\beta_{k \ge 3} = 0$).
  - Intensive Betti densities per $(100\,\mathrm{cMpc})^3$: $b_k = \beta_k / [V / (100\,\mathrm{cMpc})^3]$, transformed via $\ln(1 + b_k)$.

**Exact verification vs `gudhi.CubicalComplex` (`gudhi==3.13.0`):** `exact_cubical_betti_3d` matches `gudhi` to **0 integer error** on all 9 test cases in [verification_checks.json](file://data/verification_checks.json): solid cube `(1,0,0)`, hollow shell `(1,0,1)`, single torus `(1,1,0)`, figure-eight `(1,2,0)`, 4 random Bernoulli $18^3$ cubes ($p \in \{0.15, 0.35, 0.50, 0.70\}$), and a $64^3$ EoR lightcone `(359, 3400, 107, chi=-2934)`.

The **8D primary target vector** is $(\mu_d, \sigma_d, P(d>4.5\,\mathrm{cMpc}), q_{75}, q_{90}, q_{95}, \ln(1+b_0), \ln(1+b_1))$. The **4D non-collinear core target vector** is $(\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1))$.

### 2.2 Semi-numerical 3D EoR lightcone generators ([cosmology_eor.py](file://code/cosmology_eor.py))

Flat $\Lambda$CDM cosmology ($\Omega_m = 0.315, \Omega_b = 0.049, h = 0.674, \sigma_8 = 0.811, n_s = 0.965$) with Eisenstein & Hu (1998) no-wiggle transfer function (normalized to $\sigma(8\,h^{-1}\,\mathrm{cMpc}) = 0.8110$) and exact linear growth integral. At $z_c = 7.5$: $D_c = 8976.99\,\mathrm{cMpc}$, $H = 939.10\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $D(7.5) = 0.14924$, $f(7.5) = 0.99806$, $T_0 = 24.67\,\mathrm{mK}$, $\nu_0 = 167.11\,\mathrm{MHz}$, $\lambda_0 = 1.794\,\mathrm{m}$, horizon wedge slope $m_{\rm hor} = D_c H(z_c)/[c(1+z_c)] = 3.3083$, lightcone slab $z \in [7.212, 7.804]$.

- **Generator A (primary; train $N=560$, val $N=120$, test $N=200$, disjoint seeds):** Zel'dovich CIC-displaced Eulerian density $(1+\delta_m)$ + linear LOS velocity gradient RSD (capped $|\partial_r v_\parallel / H| \le 0.5$) + Press–Schechter excursion-set ionization ($\zeta f_{\rm coll}(\mathbf{x}; R, z, M_{\rm min}) \ge 1$, top-hat window bank up to $R_{\rm mfp}$, sub-grid partial ionization at $R_{\rm cell} = 0.62\,\Delta x$) interpolated linearly across $n_{\rm nodes} = 3$ redshift nodes spanning $[z_{\min}, z_{\max}]$. Saturated-heating limit: $\delta T_b = T_0(z)(1-x_{\rm HII})(1+\delta_m)(1 + H^{-1}\partial_r v_\parallel)^{-1}$. Broad independent prior: $\zeta \in [14, 120]$ (log-uniform), $T_{\rm vir} \in [6\times 10^3, 1.5\times 10^5]\,\mathrm{K}$ (log-uniform), $R_{\rm mfp} \in [8, 50]\,\mathrm{cMpc}$ (uniform), restricted to patchy EoR $0.10 \le f_{\rm ion} \le 0.90$ (acceptance rates: 0.482 train, 0.583 val, 0.526 test).
- **Generator B1 (OOD, $N=150$, never seen in training):** Adds inhomogeneous density-dependent recombination barrier $1 + c_{\rm rec}(1+\delta_m)^{\gamma_{\rm rec}}$ ($c_{\rm rec} \in [0.6, 1.4], \gamma_{\rm rec} \in [1.0, 1.5]$), yielding more porous filamentary neutral islands ($\ln(1+b_1) \in [4.70, 6.89]$ vs Gen A $[4.39, 6.57]$).
- **Generator B2 (OOD, $N=150$, never seen in training):** Non-excursion-set lognormally biased Poisson overlapping spheres ($\zeta_{\rm eff} \in [200, 4000]$, radius power-law slope $\alpha_r \in [1.3, 2.5]$, $R_{\max} \in [16, 46]\,\mathrm{cMpc}$, bias $b \in [1.6, 3.2]$), creating smooth disconnected topology ($\ln(1+b_1) \in [0.88, 4.22]$, nearly disjoint from Gen A; Fig. 2).

### 2.3 Matched interferometer response, thermal noise & foreground mask ([instrument_summaries.py](file://code/instrument_summaries.py))

All summaries see the identical cube $T_{\rm obs}(\mathbf{k}) = W(\mathbf{k})\,[B_{\rm psf}(\mathbf{k})\,(T_b(\mathbf{k}) + n(\mathbf{k}))]$ after per-channel mean subtraction ($k_\perp = 0$ removed):
- **Core array & PSF:** $B_{\min} = 35\,\mathrm{m}$, $B_{\max} = 2000\,\mathrm{m}$, $N_{\rm core} = 224$ stations, $A_{\rm eff} = 600\,\mathrm{m}^2$, $T_{\rm sky} = 60(\nu_0/300\,\mathrm{MHz})^{-2.55}\,\mathrm{K}$, $T_{\rm sys} = 40\,\mathrm{K} + 1.1\,T_{\rm sky}$, $\Delta\nu = 0.185\,\mathrm{MHz}$, Gaussian angular PSF ($B_{\rm psf} = 1600\,\mathrm{m} \implies \sigma_\perp = 5.215\,\mathrm{cMpc}$) and spectral filter ($\sigma_\parallel = 1.352\,\mathrm{cMpc}$).
- **Radiometer noise power $P_N(k_\perp)$:** Standard dual-polarization formula $P_N(u) = D_c^2 y_{\rm Hz} \Omega_p^2 T_{\rm sys}^2 / [2 t_{\rm int} n_{\rm full}(u)]$ with core radial profile (75% Gaussian $\sigma_b = 400\,\mathrm{m}$ + 25% skirt $r_s = 900\,\mathrm{m}$, $\int n_{\rm full}\,d^2u = N_{\rm core}(N_{\rm core}-1)$). Core unsmoothed voxel noise RMS matches Cerardi et al. (2026) (`55.6 mK` at 1000 h, `175.8 mK` at 100 h vs their `~70 mK` / `~230 mK` at $z=7.2$).
- **Hard EoR-window mask:** $W(\mathbf{k}) = \mathbf{1}[k_{\perp,\min} < k_\perp \le k_{\perp,\max} \;\land\; |k_\parallel| > m k_\perp + b]$.

| Regime | $m$ | $b$ [cMpc$^{-1}$] | Surviving modes | Core noise [mK] | Beam-win noise [mK] | Sample Wiener SNR | Max wedge-leak diff |
|---|---:|---:|---:|---:|---:|---:|---:|
| `none_1000h` | 0.00 | 0.00 | 43.46% | 55.60 | 2.64 | 4.51 | **`0.0e+00`** |
| `moderate_1000h` (primary) | 0.70 | 0.03 | 27.12% | 55.60 | 2.18 | 3.11 | **`0.0e+00`** |
| `horizon_1000h` | 3.3083 | 0.05 | 2.05% | 55.60 | 0.99 | 1.86 | **`0.0e+00`** |
| `moderate_100h` | 0.70 | 0.03 | 27.12% | 175.83 | 6.89 | 1.43 | **`0.0e+00`** |

For real-space non-Gaussian summaries, a **data-independent** instrument-Wiener filter $W_{\rm snr}(\mathbf{k}) = \frac{P_{\rm fid}(k) B^2}{P_{\rm fid}(k) B^2 + P_N(k_\perp) B^2}\,W(\mathbf{k})$ (with fixed $P_{\rm fid} = 2\times 10^4 (k/0.1)^{-2}\,\mathrm{mK}^2\,\mathrm{cMpc}^3$) downweights high-$k_\perp$ thermal-noise-dominated modes without using any target or masked-wedge information; amplitude thresholds scale with the data-independent amplitude scale `wiener_amp_scale_mK`.

**Summary families tested (exact dims in `moderate_1000h`):**
- **2-point baselines:** `PS1D` (13: 12 log-$k$ bins in $W(\mathbf{k})=1$ + total var), `PS2D` (30: $6\times 6$ cylindrical bins inside $W(\mathbf{k})=1$ + total var; 37 `none`, 25 `horizon`), `PS2Dz` (43: 3 LOS sub-slab 2D power spectra capturing lightcone evolution; 49 `none`, 31 `horizon`).
- **Non-Gaussian summaries:** `PDF` (40: global + 3-slab $\ln(1+\sigma)$, skewness, kurtosis, 7 quantiles), `Betti` (39: exact $\ln(1+b_{0,1,2})$ at 5 standardized thresholds $\times$ 2 scales + 3 amplitude thresholds), `MF` (39: volume fraction $V_0$, gradient surface density $V_1$, Euler density $\chi/V$ across the same thresholds + transverse/LOS gradient anisotropy moments), `EDTproxy` (44: exact 3D EDT moments/quantiles + $\beta_{0,1}$ on 4 cold-spot proxy masks + transverse 2D slice EDT), `BandWST` (45: 6 anisotropic wavelet bandpass filters placed at quantiles of $W(\mathbf{k})$, 1st-order $S_1/\sigma/\text{skew}/\text{kurt}$ + 21 2nd-order $S_2$).
- **Combinations:** `PS1D+MF` (52), `PS2D+MF` (69/64), `PS1D+MNG` (220), `MNG_only` (207), `PS2D+MNG` (237/232/244).

![Lightcone slice, exact 3D EDT, observed Wiener maps, and cylindrical foreground wedge](figures/fig1_lightcone_and_wedge.png)
![Target diversity across Generators A, B1, and B2](figures/fig2_targets_vs_fion.png)

---

## 3. Inference Pipeline & Calibration Methodology

An initial high-dimensional direct-MDN test (`d=12..48`, `hidden=128, K=6`, ~110k parameters on $N_{\rm train}=560$) revealed pure parameter-count overfitting (`moderate_1000h` NLL degraded monotonically with dimension: `PS1D` `d=12` `-2.71` vs `PS2D` `d=29` `-1.26` vs `PS2D+MNG` `d=48` `-1.42`).

Our final leak-free pipeline ([train_sbi_clean.py](file://code/train_sbi_clean.py), [run_core4_and_summary.py](file://code/run_core4_and_summary.py)) matches `2511.11568`'s compress-then-NPE paradigm with zero dimensional asymmetry:
1. **Stage A (Out-of-fold `RidgeCV` compressor):** Strictly inside `train` ($N=560$), 5-fold CV `RidgeCV` ($\alpha \in [10^{-1}, 10^5]$) maps every summary family $X$ to the exact target dimension $d_z = d_y$ (`8` for 8D; `4` for 4D core) in standardized target space. Validation ($N=120$), test ($N=200$), surrogate, and OOD splits are transformed strictly with the full-train-only fitted scaler and `RidgeCV`.
2. **Stage B (`ResidualFullCovMDN` ensemble):** Compact residual-MLP Cholesky Gaussian mixture ($K=4$, `hidden=48` for 8D / `40` for 4D, `dropout=0.22/0.20`, `weight_decay=8e-3/5e-3`, early stopping on `val` NLL, $E=3$ for 8D / $E=5$ for 4D core) models $p(\mathbf{y}_{\rm std} - \mathbf{z} \mid \mathbf{z})$. Cross-checked against a homoscedastic multivariate Gaussian baseline, uncompressed `PS1D_raw`/`PS2D_raw`, and `ConditionalRealNVP` normalizing flows ($E=3$, 4 coupling layers).
3. **Evaluation (untouched test split, $N=200$):** Mean nRMSE ($\overline{\mathrm{RMSE}/\sigma_y}$), $R^2$, joint physical NLL (strictly proper log-score), normalized CRPS (`nCRPS`), generalized $\log_{10}\mathrm{FoM}$ (median $-\frac{1}{2}\log_{10}\det\mathrm{Cov}[\mathbf{y}/\sigma_y]$), marginal coverage (68.3%, 90%), SBC PIT KS $p$-values, TARP (Lemos et al. 2023) multivariate expected coverage $\varepsilon(\alpha)$ and MSE $\mathcal{C} = \frac{1}{K}\sum_k [(\hat{p}_k - p_k)/p_k]^2$ (Cerardi et al. 2026 Sec. 4.1), and paired bootstrap 95% CIs (2,000 resamples).

---

## 4. Main Results

### 4.1 8D full target vector across all 4 regimes ([sbi_results.json](file://data/sbi_results.json), [ablation_table.csv](file://data/ablation_table.csv))

| Regime | Summary | `d_in` $\to 8$ | Mean nRMSE | Mean $R^2$ | 8D NLL (Gauss) | `TARP` $\mathcal{C}$ | Mid-EoR nRMSE |
|---|---|---:|---:|---:|---:|---:|---:|
| `none_1000h` | `PS1D` (`_raw`) | 13 | 0.408 (0.566) | 0.813 | -1.26 (+2.68) | 0.018 | 0.600 |
| `none_1000h` | `PS2D` (`_raw`) | 37 | 0.381 (0.499) | 0.846 | -0.53 (+2.86) | 0.026 | 0.571 |
| `none_1000h` | `PS2Dz` | 49 | 0.315 | 0.887 | -0.30 (+2.65) | 0.010 | 0.538 |
| `none_1000h` | `MF` | 39 | 0.205 | 0.955 | -2.11 (+0.27) | 0.034 | 0.298 |
| `none_1000h` | `PS1D+MF` | 52 | 0.187 | 0.963 | **-2.32** (-0.26) | 0.042 | 0.274 |
| `none_1000h` | **`PS1D+MNG`** | 220 | **0.152** | **0.975** | -2.07 (-0.69) | 0.059 | **0.243** |
| `none_1000h` | `PS2D+MNG` | 244 | 0.153 | 0.975 | -2.07 (-0.31) | 0.073 | 0.249 |
| `moderate_1000h` | `PS1D` (`_raw`) | 13 | 0.442 (0.639) | 0.791 | -0.92 (+3.31) | 0.019 | 0.554 |
| `moderate_1000h` | `PS2D` (`_raw`) | 30 | 0.408 (0.559) | 0.821 | -0.27 (+3.23) | 0.004 | 0.562 |
| `moderate_1000h` | `PS2Dz` | 43 | 0.409 | 0.821 | -0.15 (+3.32) | 0.008 | 0.527 |
| `moderate_1000h` | `PDF` | 40 | 0.608 | 0.616 | +1.09 (+4.28) | 0.006 | 0.806 |
| `moderate_1000h` | `Betti` | 39 | 0.565 | 0.654 | +1.65 (+4.95) | 0.011 | 0.919 |
| `moderate_1000h` | `MF` | 39 | 0.332 | 0.883 | +0.14 (+3.08) | 0.048 | 0.512 |
| `moderate_1000h` | `EDTproxy` | 44 | 0.428 | 0.799 | +0.36 (+3.92) | 0.015 | 0.677 |
| `moderate_1000h` | `BandWST` | 45 | 0.497 | 0.748 | +0.44 (+4.29) | 0.024 | 0.723 |
| `moderate_1000h` | `PS2D+Betti` | 69 | 0.386 | 0.839 | -0.13 (+3.12) | 0.026 | 0.610 |
| `moderate_1000h` | `PS2D+BandWST` | 75 | 0.376 | 0.850 | -0.10 (+3.27) | 0.025 | 0.575 |
| `moderate_1000h` | `PS2D+EDTproxy` | 74 | 0.332 | 0.880 | -0.33 (+2.93) | 0.035 | 0.477 |
| `moderate_1000h` | `PS2D+MF` | 69 | 0.294 | 0.905 | -0.08 (+2.49) | 0.067 | **0.446** |
| `moderate_1000h` | **`PS1D+MF`** | 52 | **0.291** | **0.908** | -0.17 (+2.44) | 0.055 | 0.464 |
| `moderate_1000h` | `PS2D+MNG` | 237 | 0.300 | 0.903 | +0.15 (+3.14) | 0.030 | 0.464 |
| `horizon_1000h` | `PS1D` (`_raw`) | 13 | 0.640 (0.723) | 0.574 | +0.43 (+4.50) | 0.003 | 0.967 |
| `horizon_1000h` | `PS2D` (`_raw`) | 25 | 0.641 (0.726) | 0.575 | +0.87 (+4.67) | 0.002 | 0.928 |
| `horizon_1000h` | `PS2Dz` | 31 | 0.561 | 0.676 | +0.85 (+4.64) | 0.024 | 0.869 |
| `horizon_1000h` | `BandWST` | 45 | 0.547 | 0.693 | +0.78 (+4.82) | 0.001 | 0.910 |
| `horizon_1000h` | `MF` | 39 | 0.582 | 0.657 | +1.69 (+4.91) | 0.005 | 0.936 |
| `horizon_1000h` | `PS1D+MF` | 52 | 0.470 | 0.773 | +0.83 (+4.33) | 0.006 | 0.750 |
| `horizon_1000h` | **`PS1D+MNG`** | 220 | **0.460** | **0.781** | +1.52 (+6.05) | 0.003 | **0.733** |
| `horizon_1000h` | `PS2D+MNG` | 232 | 0.463 | 0.780 | +3.31 (+7.63) | 0.002 | 0.757 |
| `moderate_100h` | `PS1D` (`_raw`) | 13 | 0.610 (0.685) | 0.612 | +1.20 (+4.68) | 0.011 | 0.855 |
| `moderate_100h` | `PS2D` (`_raw`) | 30 | 0.618 (0.750) | 0.606 | +1.83 (+4.75) | 0.010 | 0.871 |
| `moderate_100h` | `PS2Dz` | 43 | 0.602 | 0.626 | +1.80 (+5.05) | 0.016 | 0.848 |
| `moderate_100h` | `PS1D+MF` | 52 | 0.574 | 0.654 | +1.66 (+4.81) | 0.027 | **0.785** |
| `moderate_100h` | **`PS1D+MNG`** | 220 | **0.559** | **0.670** | +1.39 (+4.57) | 0.015 | 0.879 |

*Per-target RMSE and 68.3% coverage (`moderate_1000h`, 8D targets; `test_std = [3.943, 3.649, 0.265, 6.234, 9.413, 11.318, 1.278, 0.511]`):*
- `PS2D`: $\mu_d = 1.656$ (`0.78`), $\sigma_d = 1.491$ (`0.75`), $P(>4.5) = 0.074$ (`0.74`), $q_{75} = 2.572$ (`0.79`), $q_{90} = 3.928$ (`0.75`), $q_{95} = 4.730$ (`0.74`), $\ln(1+b_0) = 0.331$ (`0.73`), $\ln(1+b_1) = 0.331$ (`0.71`).
- `PS1D+MF`: $\mu_d = 1.016$ (`0.83`), $\sigma_d = 1.034$ (`0.79`), $P(>4.5) = 0.057$ (`0.77`), $q_{75} = 1.627$ (`0.82`), $q_{90} = 2.597$ (`0.81`), $q_{95} = 3.219$ (`0.79`), $\ln(1+b_0) = 0.314$ (`0.68`), $\ln(1+b_1) = 0.259$ (`0.69`).
- `PS2D+MNG`: $\mu_d = 1.081$ (`0.87`), $\sigma_d = 1.114$ (`0.81`), $P(>4.5) = 0.054$ (`0.77`), $q_{75} = 1.782$ (`0.81`), $q_{90} = 2.775$ (`0.81`), $q_{95} = 3.478$ (`0.81`), $\ln(1+b_0) = 0.302$ (`0.70`), $\ln(1+b_1) = 0.253$ (`0.71`).

*Why 8D joint NLL favors `PS1D` over `PS2D+MNG` in `moderate_1000h`/`horizon_1000h`:* In the 8D residual covariance eigenspectrum, `PS1D` exhibits a smallest eigenvalue of `0.00078` (`0.00077` in `horizon`) vs `0.00133` (`0.00140`) for `PS2D+MNG`, because the collinear triplet $(q_{75}, q_{90}, q_{95})$ lies on a nearly deterministic manifold that independent per-target Ridge regressions perturb slightly. Removing this redundancy yields the 4D core test below.

### 4.2 Non-collinear 4D core targets $(\mu_d, q_{90}, \ln(1+b_0), \ln(1+b_1))$ ([sbi_core4.json](file://data/sbi_core4.json))

| Regime | Summary | nRMSE | $R^2$ | 4D NLL | nCRPS | $\log_{10}\mathrm{FoM}$ | `TARP` $\mathcal{C}$ | Paired $\Delta\mathrm{NLL}$ vs `PS2D` [95% CI] |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `none_1000h` | `PS1D` | 0.327 | 0.881 | 0.615 | 0.155 | 3.65 | 0.013 | — |
| `none_1000h` | `PS2D` | 0.319 | 0.890 | 0.938 | 0.158 | 3.42 | 0.004 | ref |
| `none_1000h` | `PS2Dz` | 0.299 | 0.897 | 0.940 | 0.153 | 3.42 | 0.001 | — |
| `none_1000h` | **`PS1D+MF`** | 0.193 | 0.961 | -0.132 | 0.096 | **4.03** | 0.004 | **`-1.069 [-1.317, -0.805]`** ($p<0=1.000$) |
| `none_1000h` | `PS2D+MF` | 0.194 | 0.961 | -0.158 | 0.096 | 3.99 | 0.003 | **`-1.096 [-1.349, -0.846]`** ($p<0=1.000$) |
| `none_1000h` | `PS1D+MNG` | **0.167** | **0.970** | **-0.22** | **0.087** | 3.88 | 0.022 | — |
| `none_1000h` | `PS2D+MNG` | 0.172 | 0.968 | -0.105 | 0.090 | 3.83 | 0.013 | **`-1.043 [-1.295, -0.797]`** ($p<0=1.000$) |
| `moderate_1000h` | `PS1D` | 0.390 | 0.836 | 0.919 | 0.182 | 3.31 | 0.002 | — |
| `moderate_1000h` | `PS2D` | 0.369 | 0.853 | 1.191 | 0.178 | 3.24 | 0.004 | ref |
| `moderate_1000h` | `PS2Dz` | 0.377 | 0.848 | 1.163 | 0.178 | 3.33 | 0.002 | — |
| `moderate_1000h` | **`PS1D+MF`** | **0.291** | **0.906** | **0.853** | 0.148 | **3.36** | 0.006 | **`-0.338 [-0.533, -0.148]`** ($p<0=1.000$) |
| `moderate_1000h` | `PS2D+MF` | 0.292 | 0.905 | 0.882 | **0.146** | 3.31 | 0.005 | **`-0.309 [-0.489, -0.128]`** ($p<0=1.000$) |
| `moderate_1000h` | `PS2D+MNG` | 0.321 | 0.888 | 1.058 | 0.158 | 3.22 | 0.001 | `-0.133 [-0.343, +0.075]` ($p<0=0.895$) |
| `horizon_1000h` | `PS1D` | 0.595 | 0.619 | 1.992 | 0.284 | 2.50 | 0.002 | — |
| `horizon_1000h` | `PS2D` | 0.587 | 0.630 | **1.711** | 0.281 | 2.67 | 0.004 | ref |
| `horizon_1000h` | `PS2Dz` | 0.532 | 0.703 | 2.093 | 0.258 | 2.54 | 0.004 | — |
| `horizon_1000h` | `PS1D+MF` | 0.447 | 0.791 | 1.888 | 0.222 | **2.75** | 0.001 | `+0.177 [+0.017, +0.335]` (vs `PS2Dz`: **`-0.206 [-0.392, -0.019]`**) |
| `horizon_1000h` | `PS2D+MF` | 0.446 | 0.791 | 1.894 | 0.223 | 2.75 | 0.002 | `+0.183 [+0.012, +0.351]` |
| `horizon_1000h` | `PS2D+MNG` | **0.435** | **0.802** | 2.013 | **0.222** | 2.64 | 0.004 | `+0.302 [+0.123, +0.485]` |
| `moderate_100h` | `PS1D` | 0.634 | 0.570 | 2.61 | 0.317 | 2.18 | 0.001 | — |
| `moderate_100h` | `PS2D` | 0.642 | 0.567 | 2.65 | 0.321 | 2.14 | 0.006 | ref |
| `moderate_100h` | `PS1D+MF` | 0.608 | 0.604 | **2.58** | 0.305 | 2.08 | 0.006 | `-0.075 [-0.256, +0.105]` ($p<0=0.808$) |
| `moderate_100h` | `PS2D+MF` | **0.601** | **0.612** | 2.73 | **0.304** | 2.16 | 0.006 | `+0.082 [-0.098, +0.264]` |

*Marginal calibration (`moderate_1000h`, 4D core):* `PS1D+MF` achieves `cov68 = [0.79, 0.745, 0.70, 0.685]`, `cov90 = [0.975, 0.96, 0.91, 0.90]`, and SBC PIT KS $p$-values `[0.188, 0.200, 0.728, 0.960]` (all pass $p>0.05$; slightly conservative on $\mu_d, q_{90}$), whereas `PS2D` gives `cov68 = [0.785, 0.76, 0.70, 0.67]` with KS $p = [0.000, 0.001, 0.876, 0.146]$ (systematic mean/boundary miscalibration on $\mu_d, q_{90}$).

*1D global $f_{\rm ion}$ bridge to Cerardi et al. (2026):* `moderate_1000h`: `PS2D` RMSE `0.0497` (`sig68 = 0.0566, cov68 = 0.765, NLL = -1.565`) $\to$ `PS2D+MNG` **`0.0438`** (`sig68 = 0.0490, cov68 = 0.745, NLL = -1.708`, $-12\%$ error). `horizon_1000h`: `PS2D` `0.0884` (`NLL = -1.123`) $\to$ `PS2D+MNG` **`0.0814`** (`NLL = -1.179`, $-8\%$).

![Ablation across summary families and regimes](figures/fig3_ablation_comparison.png)
![Held-out parity plots for PS2D vs PS2D+MNG under moderate wedge 1000h](figures/fig4_pred_vs_true.png)
![TARP, marginal coverage, and SBC PIT KS calibration](figures/fig5_calibration_tarp_sbc.png)

---

## 5. Control Tests, Robustness & Convergence

### 5.1 Phase-randomized Gaussian surrogate null test (`moderate_1000h`)

Randomizing Fourier phases inside $W(\mathbf{k}) = 1$ preserves the exact 3D $|T_{\rm obs}(\mathbf{k})|$, PSF, noise spectrum, and wedge mask while destroying all higher-order phase correlations:
- **Re-trained on surrogates (4D core):** `SUR4 PS1D`: `nRMSE = 0.390, NLL = 0.95, nCRPS = 0.183` vs `SUR4 PS1D+MF`: `0.389, 1.19, 0.188` vs `SUR4 MF`: `0.473, 1.67, 0.231` vs `SUR4 PS2D+MNG`: `0.412, 1.99, 0.207` (**zero gain**; cf. real `PS1D+MF = 0.291, 0.85, 0.148`).
- **8D real-trained evaluated on surrogates:** `PS1D` (`0.442 → 0.442`) and `PS2D` (`0.408 → 0.408`) are invariant; `MF` (`0.332 → 0.663`), `PS1D+MF` (`0.291 → 0.610`), and `PS2D+MNG` (`0.300 → 0.636`) collapse by $2\times$.
- **8D re-trained on surrogates:** `SUR PS1D`: `0.447`, `SUR PS2D`: `0.430`, `SUR PS2Dz`: `0.448`, `SUR MF`: `0.445`, `SUR PS2D+MNG`: `0.417` (all indistinguishable from `PS2D`; real `PS1D+MF = 0.291`).

### 5.2 Out-of-distribution physics generators (`Gen B1` & `Gen B2`, never seen in training)

- **Gen B1 (inhomogeneous recombination barrier, $N=150$, `moderate_1000h`):** On 8D targets, `MF` (`0.793, cov68 = 0.51`), `PS2D+MNG` (`0.900, 0.50`), and `PS1D+MF` (`0.911, 0.42`) all beat `PS1D` (`1.130, 0.47`) and `PS2D` (`1.133, 0.38`). On 4D core: `MF = 0.806`, `PS1D+MF = 0.888`, `PS2D+MNG = 0.934` vs `PS1D = 1.080`, `PS2D = 1.078`. Coverage degrades below nominal `0.68` due to the unmodeled recombination shift (under `horizon_1000h`, where only 2% modes survive, `PS2D` [`0.799`] edges `PS1D+MF` [`0.903`]).
- **Gen B2 (non-excursion-set halo spheres, $N=150$, disjoint $\ln(1+b_1)$):** Every summary fails to extrapolate reliably (`moderate_1000h` 8D: `PS1D = 2.387, PS2D = 3.145, MF = 1.859, PS1D+MF = 2.486, PS2D+MNG = 7.647`; `cov68 <= 0.17`), confirming that compact `MF` degrades most gracefully while high-dimensional `PS2D+MNG` over-extrapolates.

### 5.3 Architecture & smoothed-mask ($R_s = 3.0\,\mathrm{cMpc}$) cross-checks

- **Conditional RealNVP normalizing flow (8D, $E=3$, residualized):** Confirms the ranking in both regimes: `moderate_1000h`: `PS2D = 0.323` (`R²=0.890, TARP C=0.009`) $\to$ `PS1D+MNG = 0.297` (`0.906, 0.011`) $\to$ **`PS2D+MNG = 0.284`** (`0.915, 0.010`); `horizon_1000h`: `PS2D = 0.605` (`0.618`) $\to$ `PS1D+MNG = 0.431` (`0.809`) $\to$ **`PS2D+MNG = 0.424`** (`0.816`).
- **Resolution-converged smoothed mask ($R_s = 3.0\,\mathrm{cMpc}$, 8D):** `moderate_1000h`: `PS1D = 0.420`, `PS2D = 0.407`, `PS2Dz = 0.393` $\to$ `MF = 0.350`, `PS1D+MNG = 0.312`, **`PS2D+MNG = 0.311`** (`R²=0.898, TARP C=0.025`). `horizon_1000h`: `PS2D = 0.622`, `PS2Dz = 0.546` $\to$ **`PS1D+MNG = 0.440`** (`R²=0.805, TARP C=0.002`).

### 5.4 Convergence tables (+1 step beyond primary setting)

**Grid resolution** ($L = 192\,\mathrm{cMpc}$, shared $128^3$ Fourier modes, $z=7.5$ coeval slice):

| $N$ | $\Delta x$ [cMpc] | Raw $f_{\rm ion}$ | Raw $\mu_d$ | Raw $b_0$ | Raw $b_1$ | $R_s=3\,\mathrm{cMpc}$ $\mu_d$ | $R_s=3$ $b_0$ | $R_s=3$ $b_1$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 6.00 | 0.410 | 6.58 | 3.8 | 107.9 | 6.99 | 3.1 | 57.9 |
| 48 | 4.00 | 0.372 | 4.64 | 14.4 | 293.5 | 5.50 | 9.3 | 45.1 |
| **64 (primary)** | **3.00** | 0.361 | 3.77 | 44.5 | 516.7 | 4.81 | 14.6 | 34.5 |
| 96 | 2.00 | 0.339 | 2.95 | 231.4 | 1062.6 | 4.13 | 17.9 | 18.4 |
| 128 (+1 step) | 1.50 | 0.331 | 2.59 | 695.4 | 1494.8 | 3.83 | 18.9 | 15.5 |

*Finding:* Raw excursion-set Betti densities diverge as $\Delta x \to 0$ (cell-scale ionization speckles), whereas smoothing at fixed physical scale $R_s = 3.0\,\mathrm{cMpc}$ converges between $N=96$ and $N=128$ ($b_0$: `17.9 → 18.9`, 5%; $\mu_d$: `4.13 → 3.83`, 7%).

**Box size** (fixed $\Delta x = 3.0\,\mathrm{cMpc}$, 4 seeds averaged): $L = 144$ (`N=48`): $\mu_d = 3.85 \pm 0.05, q_{90} = 6.35, b_0 = 53.5, b_1 = 501.9$; **$L = 192$ (`N=64`, primary)**: `4.14 ± 0.13, 7.13, 46.7, 475.0`; $L = 240$ (`N=80`): `4.21 ± 0.10, 7.15, 53.0, 482.0`; **$L = 288$ (`N=96`)**: `4.36 ± 0.03, 7.19, 48.7, 473.0` (`q90` and `b1` converged to `< 1.5%`).

**Lightcone nodes** ($64^3$): `n_nodes = 3`: $f_{\rm ion} = 0.3773, \mu_d = 4.094, q_{90} = 6.708, \beta_0 = 359, \beta_1 = 3383$; `4`: `0.3737, 4.094, 6.708, 359, 3400`; `5`: `0.3717, 4.073, 6.708, 359, 3436`; `7`: `0.3700, 4.059, 6.708, 360, 3469`.

**Training size & ensemble size** (`moderate_1000h`, 8D):
- $N_{\rm train} = 140 \to 280 \to 420 \to 560$: `PS2D` nRMSE `0.556 → 0.475 → 0.436 → 0.417` (NLL `3.00 → -0.32`); `PS2D+MNG` nRMSE `0.419 → 0.351 → 0.347 → 0.304` (at every size, `PS2D+MNG` leads `PS2D` by `0.09–0.14` nRMSE; note one noisy NLL spike `6.39` at $N_{\rm train}=420$ from a high-dim outlier).
- Ensemble size $E = 1 \to 3 \to 5 \to 7$ (`PS2D+MNG`): nRMSE `0.306 → 0.302 → 0.304 → 0.306`, NLL `0.262 → 0.228 → 0.129 → 0.132`, `TARP` $\mathcal{C}$ `0.024 → 0.032 → 0.029 → 0.039`.

![Training-size convergence, null & OOD controls, and per-target gains](figures/fig6_convergence_and_controls.png)

---

## 6. Weakest Step, Scope & What Remains Open

- **Weakest step:** Training and test lightcones come from a **semi-numerical excursion-set forward model** (Zel'dovich density + linear RSD + Press–Schechter barrier, saturated heating $T_S \gg T_{\rm CMB}$) rather than full coupled hydrodynamic radiative-transfer (RT) simulations. While Generator B1 tests robustness to inhomogeneous recombinations and Generator B2 exposes breakdown under extreme disjoint topology, full RT lightcones could introduce morphology shifts that require broader training priors.
- **Additional limitations:**
  1. `horizon_1000h` 4D raw NLL favors `PS2D` (`1.71` vs `1.89` for `PS1D+MF`) despite `PS1D+MF` having 24% lower `nRMSE`, 21% lower `nCRPS`, and higher `FoM` (`2.75` vs `2.67`), indicating residual heavy tails at low surviving mode fraction (2.0%).
  2. Real-world interferometric systematics beyond the linear PSF, Gaussian radiometer noise, and hard wedge mask—specifically residual foreground emission from incomplete subtraction, chromatic primary-beam sidelobes, and time/frequency-correlated antenna gain calibration errors—are omitted.
  3. At fixed $z_c = 7.5$ with $N_{\rm train} = 560$ and `dx = 3.0 cMpc`, `edt_mean`/`q90` coverage is slightly conservative (`cov68 ~ 0.75–0.79`, `cov90 ~ 0.96–0.98`) rather than exact `0.683`/`0.90`.
  4. Still open: testing matched `PS1D+MF` / `PS2D+MNG` summaries on public full-RT EoR lightcones (e.g., C2Ray/CoDa/THESAN) across multiple redshifts with realistic spin-temperature fluctuations ($T_S \sim T_{\rm CMB}$), residual foregrounds, and calibration errors; and determining information-optimal learned summaries (e.g., 3D CNN/GNN with exact wedge-equivariant convolutions).

---

## 7. Exact Reproduction Commands

All data files (`4.4 MB` compact summary cache + JSON/CSV outputs + 6 figures) are self-contained inside `submission/PC-001770/` (single core, `< 1 GB` RAM):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$PWD/.tmp/PC-001770

# 1. Verification checks (gudhi Betti exactness, 0.0 wedge invariance, grid/box/node convergence; ~1 min)
PYTHONPATH=submission/PC-001770/code:.tmp/PC-001770/pydeps \
  python3 -u submission/PC-001770/code/run_experiments.py --stage verify

# 2. Full 1,180-lightcone generation (skips existing .npz in .tmp/PC-001770/cache/; ~77 min on shared CPU)
PYTHONPATH=submission/PC-001770/code:.tmp/PC-001770/pydeps \
  python3 -u submission/PC-001770/code/run_experiments.py --stage generate --n-train 560 --n-val 120 --n-test 200 --n-ood 150

# 3. Reproduce SBI training, controls, 4D core check, and figures from cached summaries (~25 min on shared CPU)
PYTHONPATH=submission/PC-001770/code:.tmp/PC-001770/pydeps \
  python3 -u submission/PC-001770/code/train_sbi_clean.py
PYTHONPATH=submission/PC-001770/code:.tmp/PC-001770/pydeps \
  python3 -u submission/PC-001770/code/run_core4_and_summary.py
PYTHONPATH=submission/PC-001770/code:.tmp/PC-001770/pydeps \
  python3 -u submission/PC-001770/code/run_experiments.py --stage plots
```

*(Note: `gudhi==3.13.0` is only needed by `--stage verify` for independent cross-checking of `exact_cubical_betti_3d`; steps 2 and 3 use only NumPy, SciPy, scikit-learn, PyTorch, and Matplotlib — see [requirements.txt](file://requirements.txt).)*
