# `PC-003797`: Observational Evidence and Peak Fraction of Early Dark Energy Near Recombination

**Verdict target:** `result` (scoped to canonical oscillating axion-like EDE with exact `AxiCLASS` v3.3, fixed minimal neutrino mass $\sum m_\nu = 0.06\,\mathrm{eV}$, public foreground-marginalized CMB-SPA + ACT/Planck lensing + DESI DR2 + uncalibrated Pantheon+ likelihoods, and external compressed $S_8$ / $H_0$ priors).

---

## 1. Exact Open Question & Answer

> Do CMB temperature, polarization and lensing, baryon acoustic oscillations, and matter-clustering data require a nonzero $f_{\rm EDE}$ near equality? Determine the allowed $f_{\rm EDE}$–$z_c$ region for the chosen model and test whether a nonzero preference or upper limit is stable across data combinations and treatments of the EDE perturbations and subsequent dilution.

**Answer:** **No — current data do not require a nonzero $f_{\rm EDE}$ near equality at any statistically compelling level.**

Using exact Klein–Gordon `AxiCLASS` v3.3 (`n = 3`, `l_max_scalars = 6505`, `P_k_max = 2.0 h/Mpc`, `hmcode`, $\sum m_\nu = 0.06\,\mathrm{eV}$, independent calibration priors) on **CMB-SPA** (Planck 2018 Commander low-$\ell$ TT + SRoll2 low-$\ell$ EE + cut `plik_lite` TT$\le 1000$, TE/EE$\le 600$ + ACT DR6 lite + SPT-3G D1 lite + ACT DR6 & Planck PR4 lensing) **+ DESI DR2 BAO + uncalibrated Pantheon+**:

1. **Global improvement is statistically weak:** $\chi^2_{\rm EDE} = 2352.35$ vs $\chi^2_{\Lambda\rm CDM} = 2360.07$ ($\Delta\chi^2 = -7.71$, **$\Delta\mathrm{AIC} = -1.71$** for $k_{\rm extra}=3$, far below the strong-preference threshold $\Delta\mathrm{AIC}<-10$). Ignoring both the $f_{\rm EDE}\ge 0$ boundary and the Davies (1987) look-elsewhere effect from scanning $(z_c,\theta_i)$, the local significance upper bound is $Z_0 \le \sqrt{7.71} = 2.78\sigma$; the global significance is strictly lower.
2. **Frequentist $f_{\rm EDE}$ interval (conditional profile at $\log_{10}a_c=-3.5221$, $z_c=3326$, $\theta_i=2.8386$):** Best fit $f_{\rm EDE}=0.0915$ ($H_0=70.92\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $S_8=0.8292$, $r_s=142.602\,\mathrm{Mpc}$). Naive Wilks intervals give $f_{\rm EDE}\in[0.048,0.110]$ (68% CL, $\Delta\chi^2\le 1$) and $[0.022,0.132]$ (95% CL, $\Delta\chi^2\le 3.84$), with one-sided 95% upper bound $f_{\rm EDE}<0.126$ ($\Delta\chi^2\le 2.71$). *Caveat:* the intermediate points ($f_{\rm EDE}=0.03,0.06,0.12,0.15$) fix $(z_c,\theta_i)$ to the best fit and hit `maxfun=16–18`; full 8D profiling would flatten the curve slightly (widening the interval further).
3. **The nonzero hint is NOT stable across datasets:** It is driven by **ACT DR6** ($\Delta\chi^2=-4.48$) and **DESI DR2** ($\Delta\chi^2=-3.56$), while **SPT-3G D1** ($+2.39$) and **Pantheon+** ($+1.11$) oppose it. Adding compressed **DES Y6** ($S_8=0.789\pm 0.012$) slashes $f_{\rm EDE}$ by 44% ($0.0915\to 0.0515$) and $H_0$ by $1.30\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($70.92\to 69.62$), flipping $\Delta\mathrm{AIC}$ positive (favoring $\Lambda$CDM), whereas **eRASS1 clusters** ($S_8=0.85\pm 0.01$) preserve $f_{\rm EDE}=0.0912$ and deepen the preference ($\Delta\chi^2\approx -14.3$).
4. **Fits depend dramatically on perturbation and post-peak dilution treatments:** At the fixed best-fit background, dropping EDE perturbations (`NOPERT`) worsens $\chi^2$ by **$+4216.5$**, switching to `AxiCLASS`'s effective fluid approximation (`EFA`) worsens $\chi^2$ by **$+313.5$** (due to a $+43\%$ wider $\Omega_{\rm scf}(z=2000)$ shoulder, $0.0469$ vs $0.0328$), moving to $\theta_i=1.3$ worsens $\chi^2$ by **$+139.9$**, and varying the potential power $n$ ($w_n=(n-1)/(n+1)$) produces a sharp minimum at $n=3$ ($\Delta\chi^2 = +39.0$ at $n=2.5$, $+9.5$ at $n=2.75$, $+7.3$ at $n=3.25$, $+31.7$ at $n=3.5$, $+101.7$ at $n=4.0$).

---

## 2. Model, Likelihoods, and Validation Against 2025–2026 Literature

### 2.1 Model & Solver
Canonical oscillating axion-like scalar field implemented in `AxiCLASS` v3.3 (`https://github.com/PoulinV/AxiCLASS`, commit `ae9609e`, compiled pure C with `gcc -O3` and `HyRec2020`, no `gfortran`/`GSL`):
$$V(\phi) = m^2 f^2 [1 - \cos(\phi/f)]^n, \qquad \dot\phi_i = 0, \qquad \theta_i = \phi_i/f \in (0,\pi),$$
with canonical baseline $n=3$ ($w_n = 1/2$), minimal neutrino mass ($N_{\rm ur}=2.0328, N_{\rm ncdm}=1, m_{\rm ncdm}=0.06\,\mathrm{eV}$), `hmcode` nonlinear lensing, `l_max_scalars = 6505` (required because ACT DR6 bandpower windows reach $\ell = 6502$; truncating at $\ell=4100$ introduces a spurious $+51$ $\chi^2$ penalty in ACT DR6!), and `P_k_max_h/Mpc = 2.0`.

### 2.2 Public Likelihood Stack (`likelihoods.py`)
No Zenodo access was used (Zenodo API returned HTTP 403 from this host). All likelihoods are loaded directly from official GitHub/LAMBDA sources:
- **Planck 2018 low-$\ell$ TT (`Commander` native)** (`CobayaSampler/planck_native_data`, $2\le\ell\le 29$)
- **Planck SRoll2 low-$\ell$ EE (native)** (`CobayaSampler/planck_native_data`, $2\le\ell\le 29$)
- **Planck 2018 `plik_lite` cut** (`TT<=1000, TE/EE<=600`, $N=252$ bins; $A_{\rm planck}\sim\mathcal{N}(1,0.0025^2)$)
- **ACT DR6 foreground-marginalized CMB-only** (`ACTCollaboration/DR6-ACT-lite`, `act_dr6_cmb_sacc.fits`, $N=122$ bins, $600\le\ell\le 6500$, window max $\ell=6502$; $A_{\rm act}\sim\mathcal{N}(1,0.003^2)$, $P_{\rm act}\in[0.9,1.1]$)
- **SPT-3G D1 TnE lite via `candl`** (`SouthPoleTelescope/spt_candl_data` v3.0.1, $N=196$ bins, $\ell\le 4095$; $T_{\rm cal}\sim\mathcal{N}(1,0.00360^2)$, $E_{\rm cal}\in[0.9,1.1]$; internal `candl` $\tau$ prior explicitly **excluded** to avoid double-counting SRoll2)
- **ACT DR6 + Planck PR4 CMB lensing** (`act_dr6_lenslike` v1.2, `actplanck_baseline`, `lens_only=False`, `like_corrections=True`, $N=19$ bins)
- **DESI DR2 BAO** (`CobayaSampler/bao_data/desi_bao_dr2`, $N=13$ data points + full covariance)
- **Pantheon+ uncalibrated SNe Ia** (`PantheonPlusSH0ES/DataRelease`, `zHD > 0.01`, $N=1590$ light curves, full `STAT+SYS` covariance, exact analytic profiling/marginalization over $M_B$). *Audit note:* `zHD > 0.01` matches Cobaya `sn.pantheonplus` and retains 10 `IS_CALIBRATOR==1` rows (`zHD=0.01028–0.01682`, without Cepheid distances); excluding them (`N=1580`) shifts `PP` $\chi^2$ by $+16.347$ ($\Lambda$CDM) vs $+16.312$ (EDE), i.e., a $\Delta\chi^2$ shift of only `−0.035`.
- **External compressed priors (explicitly NOT full tomographic/cluster likelihoods):**
  - DES Y6 3x2pt: $S_8 = 0.789 \pm 0.012$ (cited in [arXiv:2607.13283](https://arxiv.org/html/2607.13283) Sec. V.6)
  - KiDS-Legacy: $S_8 = 0.815^{+0.016}_{-0.021}$ (split-normal, cited in [arXiv:2607.13283](https://arxiv.org/html/2607.13283) fn. 11)
  - eRASS1 clusters: $S_8 = 0.85 \pm 0.01$ ([arXiv:2609.07834](https://arxiv.org/html/2609.07834) Table 2)
  - SH0ES: $H_0 = 73.04 \pm 1.04$ (and $73.17 \pm 0.86$ per [arXiv:2507.23355](https://arxiv.org/html/2507.23355))

All calibration nuisance parameters ($A_{\rm planck}, A_{\rm act}, P_{\rm act}, T_{\rm cal}, E_{\rm cal}$) are profiled internally via Nelder–Mead at every cosmological evaluation (matching [arXiv:2611.38373](https://arxiv.org/html/2611.38373) Sec. II.3). *Audit note:* `A_planck` is profiled on `plik_cut` only (omitting `low_tt+low_ee`); including both shifts $\chi^2$ by `−0.0010` ($\Lambda$CDM) and `−0.0027` (EDE), a `Δχ²` shift of `−0.0017`. Fast precomputed binning matched the unoptimized reference call to $\Delta\chi^2 = 0.011$ (`2360.054` vs `2360.065`).

### 2.3 Validation vs Published Best Fits
At `lcdm_CMB_SPA_DESI_PP` (`flag=0`), every likelihood gives $\chi^2/N\approx 0.82\text{--}1.04$: `low_tt` `22.77`, `low_ee` (SRoll2) `391.49`, `plik_cut` `218.56`, `act_dr6` `125.75`, `spt_d1` `160.88`, `lensing` `19.77` (vs `19.6–19.8` in [arXiv:2611.38373](https://arxiv.org/html/2611.38373) Sec. III.3), `desi_dr2` `14.86`, `pantheon_plus` `1405.16`.

| Dataset | Model | $H_0$ [km/s/Mpc] | $\Omega_m$ | $S_8$ | $f_{\rm EDE}$ | $\Delta\chi^2$ | $\Delta\mathrm{AIC}$ | Published benchmark |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `P_ACT_L_DESI_PP` | $\Lambda$CDM | `68.01` | `0.3049` | `0.8201` | `0` | `0` | `0` | — |
| `P_ACT_L_DESI_PP` | AxionEDE (`n=3`) | `70.84` | `0.3001` | `0.8298` | `0.0917` | **`−8.74`** | **`−2.74`** | `2505.08051`: $70.98, 0.0902, -7.0$; `2611.38373` (HMcode): $70.92, -6.83$ |
| `CMB_SPA_DESI` | $\Lambda$CDM | `68.07` | `0.3038` | `0.8156` | `0` | `0` | `0` | — |
| `CMB_SPA_DESI` | AxionEDE (`n=3`) | `70.48` | `0.3003` | `0.8285` | `0.0803` | **`−6.95`** | **`−0.95`** | `2507.23355` (`clipy`+$\tau$ prior): $-8.5, \Delta\mathrm{AIC}=-2.5$ |
| `CMB_SPA_DESI_PP` | $\Lambda$CDM | `68.01` | `0.3047` | `0.8174` | `0` | `0` | `0` | `2607.13283` (free $m_\nu$, Bayesian): $68.39\pm0.28, \Omega_m=0.3009$ |
| `CMB_SPA_DESI_PP` | AxionEDE (`n=3`) | `70.92` | `0.2989` | `0.8292` | `0.0915` | **`−7.71`** | **`−1.71`** | `2607.13283` (free $m_\nu$, Bayesian): $f_{\rm EDE}<0.090$ (95% CL) |
| `CMB_SPA` (no DESI/SN) | $\Lambda$CDM | `67.51` | `0.3122` | `0.8282` | `0` | `0` | `0` | `2507.23355`: $f_{\rm EDE}<0.070, \Delta\chi^2=-5.1, \Delta\mathrm{AIC}=+0.91$ |

*Probe-by-probe $\Delta\chi^2$ (`EDE − ΛCDM`)*:
- **`CMB_SPA_DESI_PP`:** `low_tt` `−0.88`, `low_ee` `−0.81`, `plik_cut` `−1.49`, **`act_dr6` `−4.48`**, **`spt_d1` `+2.39`**, `lensing` `+0.07`, **`desi_dr2` `−3.56`**, **`pantheon_plus` `+1.11`**, priors `−0.06`.
- **`CMB_SPA_DESI`:** `low_tt` `−1.14`, `low_ee` `−0.51`, `plik_cut` `−1.42`, **`act_dr6` `−4.70`**, **`spt_d1` `+2.69`**, `lensing` `−0.03`, **`desi_dr2` `−1.79`**, priors `−0.05`.
- **`P_ACT_L_DESI_PP`:** `low_tt` `−1.25`, `low_ee` `−2.31`, `plik_cut` `−1.41`, **`act_dr6` `−2.17`**, `lensing` `+0.50`, **`desi_dr2` `−2.83`**, **`pantheon_plus` `+0.88`**, prior `−0.16`.

*(Note: All Stage 1 & Stage 2 global optimizations converged with `Py-BOBYQA` `flag=0, Success: rho has reached rhoend`, zero solver failures.)*

---

## 3. Profile Likelihood $\Delta\chi^2(f_{\rm EDE})$ & Conflicting LSS Probes

![Profile likelihood, external tensions, and dilution sensitivity](profile_and_ablation.png)

### 3.1 1D Profile on `CMB_SPA_DESI_PP` (`KG, n=3, hmcode`)
| $f_{\rm EDE}$ | $\chi^2$ | $\Delta\chi^2$ | $H_0$ | $\Omega_m$ | $S_8$ | $r_s$ [Mpc] | $T_{\rm SH0ES}$ | $T_{\rm DES\,Y6}$ | $T_{\rm KiDS}$ | $T_{\rm eRASS1}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.0000` (`flag=0`) | `2360.07` | **`+7.71`** | `68.01` | `0.3047` | `0.8174` | `147.660` | `−4.84σ` | `+2.37σ` | `+0.15σ` | `−3.26σ` |
| `0.0300` (`maxfun=18`) | `2355.14` | **`+2.79`** | `68.92` | `0.3026` | `0.8211` | `146.093` | `−3.96σ` | `+2.67σ` | `+0.38σ` | `−2.89σ` |
| `0.0600` (`maxfun=18`) | `2352.70` | **`+0.35`** | `69.75` | `0.3024` | `0.8275` | `144.350` | `−3.17σ` | `+3.20σ` | `+0.78σ` | `−2.25σ` |
| `0.0915` (`flag=0`) | **`2352.35`** | **`0.00`** | `70.92` | `0.2989` | `0.8292` | `142.602` | `−2.04σ` | `+3.35σ` | `+0.89σ` | `−2.08σ` |
| `0.1200` (`maxfun=16`) | `2354.30` | **`+1.95`** | `71.86` | `0.2982` | `0.8355` | `140.862` | `−1.14σ` | `+3.88σ` | `+1.28σ` | `−1.45σ` |
| `0.1500` (`maxfun=18`) | `2360.84` | **`+8.49`** | `73.09` | `0.2944` | `0.8358` | `139.184` | `+0.05σ` | `+3.90σ` | `+1.30σ` | `−1.42σ` |

- **PCHIP-interpolated frequentist intervals:** naive Wilks 68% CL `[0.048, 0.110]`, naive Wilks 95% CL `[0.022, 0.132]`, one-sided 95% upper bound `< 0.126`.
- **Boundary & look-elsewhere caveat:** At $f_{\rm EDE}=0$, $\chi^2(0)-\chi^2_{\min}=7.71$ gives a local half-$\chi^2_1$ significance upper bound $Z_0 \le 2.78\sigma$. Because $(\log_{10} a_c, \theta_i)$ are unidentified under $H_0: f_{\rm EDE}=0$ (Davies 1987 problem), the true global significance accounting for the look-elsewhere trials factor is strictly smaller than $2.78\sigma$, and exact coverage requires Feldman–Cousins Monte Carlo calibration (not performed here). Moreover, fixing $(z_c,\theta_i)$ at $f=0.03,0.06,0.12,0.15$ yields valid **upper bounds** on the true 8D profile $\chi^2_{\rm prof}(f_{\rm EDE})$.

### 3.2 Re-optimized LSS $S_8$ Probe Stability (`CMB_SPA_DESI_PP + S_8 prior`)
| Run | $f_{\rm EDE}$ | $H_0$ | $S_8$ | $\chi^2_{\rm tot}$ | $S_8$ term | Note vs $\Lambda$CDM (`2360.07 + S_8` upper bound) |
|---|---:|---:|---:|---:|---:|---|
| `ede_free_DES_Y6` (`flag=1, MAXFUN=22`) | **`0.0515`** | `69.62` | `0.8229` | `2362.06` | `7.99` | Un-refitted $\Lambda$CDM+DES Y6 = `2365.66` $\Rightarrow \Delta\chi^2 \gtrsim -3.60$ ($\Delta\mathrm{AIC} \gtrsim +2.40$, favors $\Lambda$CDM) |
| `ede_free_eRASS1` (`flag=1, MAXFUN=22`) | **`0.0912`** | `70.92` | `0.8304` | `2356.40` | `3.85` | Un-refitted $\Lambda$CDM+eRASS1 = `2370.70` $\Rightarrow \Delta\chi^2 \lesssim -14.30$ ($\Delta\mathrm{AIC} \lesssim -8.30$, favors EDE) |

*(Caveat: `ede_free_DES_Y6` and `ede_free_eRASS1` reached `maxfun=22` (`flag=1`), and the `ΛCDM + S_8` comparison uses the un-refitted Stage 1 `ΛCDM` point as a conservative upper bound; refitting `ΛCDM` lowers `ΛCDM + S_8` further, only reinforcing the DES Y6 penalty against EDE.)*

---

## 4. Numerical Convergence, Perturbation Treatments & Dilution Ablation

All cases below are evaluated at the exact Stage 2 `CMB_SPA_DESI_PP` best-fit parameters (`f_ede=0.0915, log10_ac=-3.5221, theta_i=2.8386, H0=70.92`) — and matched Stage 1 `ΛCDM` where noted:

### 4.1 Precision, Resolution, Nonlinear & Calibration Checks
| Case | $\Lambda$CDM $\chi^2$ | EDE $\chi^2$ | $\Delta\chi^2$ | Shift vs Ref |
|---|---:|---:|---:|---:|
| **`hmcode`, `lmax=6505` (ref)** | `2360.07` | `2352.35` | **`−7.71`** | `0.00` |
| `high_prec=True` (`Nloga=10^5, tol=1e-6, limber=30`) | `2360.01` | `2352.28` | **`−7.73`** | **`−0.02`** |
| `lmax=7000` (one size beyond `6505`) | `2360.03` | `2352.31` | **`−7.72`** | **`−0.01`** |
| `halofit` | `2360.53` | `2353.07` | **`−7.46`** | `+0.26` |
| `linear` (`non linear=none`) | `2365.13` | `2356.62` | **`−8.50`** | **`−0.79`** |
| Tied calibration ($A_{\rm planck}=A_{\rm act}$) | `2359.73` | `2352.70` | **`−7.03`** | **`+0.68`** |

The precision convergence is $\le 0.02$ in $\Delta\chi^2$; the largest modeling systematic is linear-vs-HMcode lensing (`−0.79`, confirming [arXiv:2611.38373](https://arxiv.org/html/2611.38373) Sec. III.3) and calibration-prior convention (`+0.68`, matching [arXiv:2611.38373](https://arxiv.org/html/2611.38373) Sec. II.4).

### 4.2 Perturbation Treatments & Sound Speed
| Treatment | $\chi^2$ | $\Delta\chi^2$ vs KG | $r_s$ [Mpc] | $S_8$ | $\Omega_{\rm EDE}(z=2000)$ |
|---|---:|---:|---:|---:|---:|
| **`KG` ($n=3$, exact Klein–Gordon)** | **`2352.35`** | **`0.00`** | `142.602` | `0.8292` | `0.0328` |
| `KG` ($n=3$, $\theta_i=1.3$ fixed-bg check) | `2492.27` | `+139.92` | `142.401` | `0.8288` | `0.0460` |
| `EFA` (`scf_evolve_like_axionCAMB=yes`) | `2665.88` | **`+313.53`** | `142.406` | `0.8297` | **`0.0469` (+43%)** |
| `NOPERT` (`scf_has_perturbations=no`) | `6568.82` | **`+4216.46`** | `142.602` | `0.8906` | `0.0328` |
| `pheno_axion` (`n=3, nu_fld=1`*) | `6333.62` | `+3981.27` | `140.808` | `0.8002` | `0.0955` |
| `pheno_ADE` (`cs2_fld=1.00`*) | `6333.62` | (`+20.11` vs `0.50`) | `140.808` | `0.8002` | `0.0955` |
| `pheno_ADE` (`cs2_fld=0.50`*) | `6313.51` | (`0.00` ref) | `140.808` | `0.8005` | `0.0955` |
| `pheno_ADE` (`cs2_fld=0.33`*) | `6317.83` | (`+4.32` vs `0.50`) | `140.808` | `0.8008` | `0.0955` |
| `pheno_ADE` (`cs2_fld=0.00`*) | `6973.89` | (`+660.38` vs `0.50`) | `140.808` | **`0.8697`** | `0.0955` |

*\*Note:* The five `pheno_*` rows share an identical phenomenological-fluid background **among themselves** ($f_{\max}=0.1048$, $z_c=2576$, $r_s=140.808\,\mathrm{Mpc}$, $\Omega_{\rm EDE}(z=2000)=0.0955$, `prior_pa=75.6–92.4`), NOT matched to the `KG` background ($f_{\max}=0.0915, z_c=3327, r_s=142.602\,\mathrm{Mpc}$). Thus only relative differences among `pheno_*` isolate $c_s^2$. Also note that the $\theta_i\approx 1.3$ secondary minimum reported at $\sim +5$ in [arXiv:2611.38373](https://arxiv.org/html/2611.38373) Sec. III.3 is *refitted*, whereas `+139.92` above is evaluated at fixed background.

*Key finding:* At identical $(f_{\rm EDE}, z_c)$, `AxiCLASS`'s effective fluid approximation (`EFA`) changes $\Omega_{\rm scf}(z=2000)$ by $+43\%$ relative to exact oscillating `KG`, shifting $r_s$ by $-0.196\,\mathrm{Mpc}$ and $D_\ell^{TT}(200)$ by $+101\,\mu\mathrm{K}^2$. Note that *refitting* cosmological parameters under `EFA` would absorb part of this $\chi^2$ penalty; what is proven here is fixed-parameter non-equivalence of `EFA` vs `KG`. At fixed `pheno_ADE` background, intermediate $c_s^2=0.50$ outperforms $c_s^2=1.00$ and $0.33$, while clustering EDE ($c_s^2=0$) fails catastrophically ($\Delta\chi^2=+660$, $S_8=0.870$).

### 4.3 Post-Peak Dilution Exponent $n$ (Fixed Best-Fit Background)
| $n$ | $w_n=(n-1)/(n+1)$ | Nonlinear | $\chi^2$ | $\Delta\chi^2$ vs matched $n=3$* | $r_s$ [Mpc] | $S_8$ |
|---:|---:|---|---:|---:|---:|---:|
| `2.00` ($\theta_i=2.0$) | `0.333` | `halofit` | `2453.23` | `+100.16`* | `142.276` | `0.8176` |
| `2.10` | `0.355` | `halofit` | `2575.96` | `+222.89`* | `142.202` | `0.8162` |
| `2.50` | `0.429` | `hmcode` | `2391.37` | `+39.02` | `142.451` | `0.8242` |
| `2.75` | `0.467` | `hmcode` | `2361.86` | `+9.51` | `142.533` | `0.8271` |
| **`3.00`** | **`0.500`** | **`hmcode`** | **`2352.35`** | **`0.00`** | **`142.602`** | **`0.8292`** |
| `3.25` | `0.529` | `hmcode` | `2359.68` | `+7.32` | `142.675` | `0.8307` |
| `3.50` | `0.556` | `hmcode` | `2384.07` | `+31.71` | `142.751` | `0.8319` |
| `4.00` | `0.600` | `hmcode` | `2454.09` | `+101.73` | `142.864` | `0.8334` |

*\*`n=2.00` and `n=2.10` subtract `KG_n3_halofit` (`2353.07`) rather than `hmcode` (`2352.35`), because `HMcode` raises `pk_2h < 0` for $n=2.0\text{--}2.1$.* Note $S_8$ rises monotonically with $n$ ($0.816\to 0.833$). *(Caveat: an earlier unarchived exploratory run at `2505.08051` parameters showed a sharp spike at $n=2.0, \theta_i=2.708$, but independent recheck at our best-fit parameters `l_max=250, linear` did not reproduce a spike [$D_\ell^{TT}(200)=5314\text{--}5765\,\mu\mathrm{K}^2$]; that exploratory observation is therefore excluded from our claims.)*

---

## 5. Weakest Step & What Remains Open
- **Weakest step:** The 1D profile at $f_{\rm EDE}=0.03,0.06,0.12,0.15$ fixes $(z_c,\theta_i)$ to the best fit (and `DES_Y6`/`eRASS1` refits stopped at `maxfun=22`, `flag=1`), perturbation/dilution tests (`EFA`, `n`, `pheno_ADE`) were evaluated at fixed background rather than fully re-optimized in 9D, and external LSS constraints use Gaussian/split-normal $S_8$ compressions rather than full tomographic cosmic shear (`KiDS-Legacy`, `DES Y6`), cluster forward models (`eRASS1`), or galaxy full-shape EFTofLSS likelihoods. Additionally, `CMB_SPA` alone (without DESI/SN) could not be completed within the wall-clock deadline (benchmark: [arXiv:2507.23355](https://arxiv.org/html/2507.23355) $f_{\rm EDE}<0.070$, $\Delta\chi^2=-5.1$).
- **What remains open:** Full 2D $(f_{\rm EDE}, z_c)$ 8D-profiled frequentist contours with Feldman–Cousins Monte Carlo calibration (accounting for the Davies look-elsewhere effect), full 9D refitting of `EFA` and $n\in[2,4]$ (plus asymmetric damping-tail potentials as in [arXiv:2611.27069](https://arxiv.org/html/2611.27069)), Bayesian evidence $\ln\mathrm{BF}$ without a SH0ES prior, and reconciling the internal conflict between `eRASS1` clusters and `DES Y6` weak lensing using full survey likelihoods.

## 6. Sources Opened
- [arXiv:2404.16805](https://arxiv.org/abs/2404.16805) (Qu et al. 2024, `/abs/`)
- [arXiv:2505.08051](https://arxiv.org/html/2505.08051) (Poulin et al. 2025, HTML Sec. II, VII, App. A Table 1)
- [arXiv:2507.23355](https://arxiv.org/html/2507.23355) (Khalife et al., SPT-3G D1 v2 2026-05-18, PRD accepted, HTML Tables 1–4)
- [arXiv:2606.19090](https://arxiv.org/html/2606.19090) (Du et al., ApJL accepted 2026, HTML Table 3, Sec. IV)
- [arXiv:2607.13283](https://arxiv.org/html/2607.13283) (Schöneberg et al., *H0 World Cup II*, 2026-07-14, HTML Tables 2–6, 10–12)
- [arXiv:2609.07834](https://arxiv.org/html/2609.07834) (Strunk et al., eRASS1, A&A accepted 2026, HTML Table 2, App. D.2 Table 4)
- [arXiv:2611.27069](https://arxiv.org/html/2611.27069) (Wang, Ye, Piao 2026-11-20, HTML Tables 1–2)
- [arXiv:2611.32552](https://arxiv.org/html/2611.32552) (Du et al. 2026-11-24, HTML Sec. IV)
- [arXiv:2611.38373](https://arxiv.org/html/2611.38373) (Cooray & Melchiorri 2026-11-27, HTML Sec. II.1, II.3, III.3, Table 11)

## 7. Reproduction Command
With `AxiCLASS` v3.3 installed into `./.local` and public likelihood data in `./.tmp/src/` (see `likelihoods.py` docstring):
```bash
python3 submission/PC-003797/analyze.py   # regenerates summary_results.json from submission/PC-003797/data/
# Full compute pipeline (note: ~2 hr on 3 CPU cores under host load ~25):
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003797/run_profiles.py --plan .tmp/pc003797_plans/plan_stage1_lcdm.json --out submission/PC-003797/data/res_stage1_lcdm.jsonl --workers 2
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003797/run_profiles.py --plan .tmp/pc003797_plans/plan_stage2_ede_free.json --out submission/PC-003797/data/res_stage2_ede_free.jsonl --workers 3
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u submission/PC-003797/run_fixed_ablation.py --stage1 submission/PC-003797/data/res_stage1_lcdm.jsonl --stage2 submission/PC-003797/data/res_stage2_ede_free.jsonl --out submission/PC-003797/data/res_ablation.json --workers 2
```
