# PC-014142: Testing an Early Dark Energy + Dark Matter–Dark Radiation Extension Against $H_0$, CMB, BAO, SNe Ia, and Tomographic KiDS-Legacy DR5 Cosmic Shear

**Verdict: `partial`** (Validated 357-point tomographic KiDS-Legacy DR5 cosmic-shear likelihood, controlled fixed-background scattering diagnostics with an explicit $N_{\rm idr}$-only control, and converged joint profile optima for $\Lambda$CDM and pure Axion EDE on the same data; full 11-parameter `EDE+IDM-DR` optimization did not reach `rhoend` convergence, so model-selection claims comparing `EDE+IDM-DR` against pure EDE are withdrawn and left open alongside Bayesian MCMC/evidence, a DM–DR-calibrated nonlinear halo model, and full DES Y6 3×2pt / joint SPT-3G D1 fits.)

## 1. Executive Summary

We constructed and validated a standalone 357-point tomographic **KiDS-Legacy DR5 $\xi_\pm(\theta)$** cosmic-shear likelihood (`kids_legacy_xipm.py`) reproducing the official KiDS-Legacy Nautilus chain with mean $\Delta\chi^2 = -1.21 \pm 0.98$ across six sampled rows (matching [arXiv:2611.11835](https://arxiv.org/abs/2611.11835) App. B's $-1.3 \pm 1.9$), and coupled it to `AxiCLASS` + `P-ACT-L` (at uniform `l_max_scalars = 6505`) + `DESI DR2` + `Pantheon+SH0ES` (`PPS`) + `SPT-3G D1` post-check (`likelihoods.py`, adapted from PC-003797) to test **Axion EDE ($n=3$) combined with velocity-independent dark matter–dark radiation scattering (`EDE + IDM-DR`, NADM $n=0$, $f_{\rm idm}=1$)** alongside pure `EDE`, `EDE + DR` ($\Gamma_0=0$ control), `EDE + Σm_ν`, and `EDE + dcdm`.

**Main verified findings (all at uniform `l_max_scalars = 6505`):**
1. **Fixed-background separation of dark radiation ($N_{\rm idr}$) vs DM–DR scattering ($\Gamma_0$):** At a fixed, unoptimized Axion EDE baseline (`f_EDE=0.11, H_0=71.8, ω_dm=0.131, Ω_m=0.2993`), adding non-interacting dark radiation alone (`EDE+DR`, $N_{\rm idr}=0.05$, $\Gamma_0=0$) shifts $r_s: 141.018 \to 140.782\,\mathrm{Mpc}$ and lowers `P-ACT-L` from `888.00` to `778.96` ($\Delta\chi^2 = -109.04$, `ACT: 214.83 → 123.63`, `SPT: 175.81 → 163.60`), while leaving $S_8$ (`0.8444 → 0.8413`) and `KiDS_dmo` (`446.79 → 444.42`) nearly unchanged. Thus the `P-ACT-L` drop relative to `EDE_base` is driven by adding $N_{\rm idr}=0.05$ to a poorly fitting reference point, **not** by DM–DR scattering. Turning on scattering ($\Gamma_0 = 6\times 10^{-8}\,\mathrm{Mpc}^{-1}$ at fixed $N_{\rm idr}=0.05$) produces a scale-dependent, nearly redshift-independent (`z=0.0..2.0` within $\le 0.0004$) linear suppression $P_{\rm lin}/P_{\rm EDE}(k=0.1,0.5,1,2,5\,\mathrm{Mpc}^{-1}) = (0.929, 0.878, 0.859, 0.842, 0.820)$ (vs $(0.994, 0.990, 0.990, 0.989, 0.989)$ at $\Gamma_0=0$), lowers $S_8: 0.8413 \to 0.8111$ (`0.8444 → 0.8111` vs `EDE_base`) and dark-matter-only `KiDS_dmo: 444.42 → 429.00` (`446.79 → 429.00` vs `EDE_base`), and moves preferred `HMCode2020` feedback off the upper grid edge (`log10(T_AGN/K): 8.3 → 7.8`). However, **with baryon feedback profiled freely, KiDS $\chi^2$ increases slightly from `420.60` (`420.71` for `EDE_base`) to `421.74`**, and `P-ACT-L` increases relative to the $\Gamma_0=0$ control from `778.96` to `781.68` (`+2.72`; only $\Gamma_0=10^{-8}$ is marginally lower at `777.88`, while `ACT` and `SPT` rise monotonically with $\Gamma_0$).
2. **Qualitative suppression contrast vs `EDE+dcdm` and `EDE+Σm_ν` (not a CMB ranking):** At fixed $H_0=71.8$, `EDE+NADM` preserves $\Omega_m = 0.2993$ and suppresses $P_{\rm lin}(k,z)$ nearly uniformly across $z=0\text{--}2$, whereas `EDE+dcdm` ($\Gamma=10$) mainly lowers $S_8$ by draining $\Omega_m$ (`0.2993 → 0.2673`), driving high-redshift KiDS bins 4–6 too low (`bin6_p = +1.502` vs `+0.651` at $\Gamma_0=6\times 10^{-8}$ and `+0.791` at $\Gamma_0=10^{-7}$). Fixed-background CMB $\chi^2$ differences against `EDE+Σm_ν` (`P-ACT-L = 1855.14` at $0.25\,\mathrm{eV}$) or `EDE+dcdm` (`808.16` at $\Gamma=5$) reflect broken $\theta_s$ alignment when $\Omega_m$ changes at fixed $H_0$ and therefore **do not rank** these mechanisms.
3. **Joint `P-ACT-L + DESI DR2 + Pantheon+SH0ES + KiDS-Legacy` (`BASE_PPS_KIDS`) optimizations and corrected DES Y6 totals:** Using `run_joint_opt.py` on the exact same `BASE_PPS_KIDS` objective (profiled baryon feedback), `PyBOBYQA` reached convergence (`flag = 0`, `rhoend` satisfied) for both **`ΛCDM`** (`LCDM_PPS_KIDS`, `25` evals, best at `24`, `H_0 = 67.96`, `S_8 = 0.8160`, `TOT_KiDS_bf = 2531.10`, `TOT_KiDS_bf+DESY6 = 2536.15`) and **pure Axion EDE** (`EDE_PPS_KIDS`, `22` evals, best at `19`, `H_0 = 71.60`, `S_8 = 0.8269`, `TOT_KiDS_bf = 2490.18`, `TOT_KiDS_bf+DESY6 = 2500.18`, beating converged `ΛCDM` by $\Delta\chi^2 = -40.92$, $\Delta\mathrm{AIC} = -34.92$, absorbing its `KiDS_dmo` excess `436.03` vs `429.30` into `log10(T_AGN/K)=8.0`, `KiDS_bf = 420.47` vs `421.29`). Two 11-parameter `EDE+IDM-DR` runs on `BASE_PPS_KIDS` stopped before `rhoend` due to wall time: a nested start from `EDE_PPS_KIDS` (`EDE_IDM_PPS_KIDS_nested`, `17` evals, `N_idr=0.0079, log10_G0=-8.0`) reached `TOT_KiDS_bf = 2490.99` (`TOT_KiDS_bf+DESY6 = 2499.94`, `S_8 = 0.8249`), and a start from `N_idr~0.05` (`EDE_IDM_PPS_KIDS`, `25` evals, `N_idr=0.0576, log10_G0=-7.36`) reached `TOT_KiDS_bf = 2494.05` (`TOT_KiDS_bf+DESY6 = 2500.73`, `S_8 = 0.8200`). Because pure EDE is a nested limit ($(N_{\rm idr},\Gamma_0)\to(0,0)$) of `EDE+IDM-DR`, both 11D checkpoints remain unconverged above `2490.18`, so we **withdraw** any claim that `EDE+IDM-DR` either has "no gain over pure EDE" or "strictly improves over pure EDE". For the earlier unconverged DES Y6-only checkpoint (`EDE_IDM_PPS_DESY6`, `n_eval=6`, no KiDS in its objective), evaluating KiDS-Legacy gives `KiDS_dmo = 427.77`, `KiDS_bf = 423.82` (`log10 T_AGN = 7.8`), `SPT = 166.31`, and true joint total `TOT_KiDS_bf+DESY6 = 2507.69` (`TOT_noKiDS+DESY6 = 2083.87`).
4. **Two critical technical bugs discovered and resolved:**
   - **`AxiCLASS/external/HMcode/hmcode.c:753`:** `fc = pba->Omega0_cdm/pba->Omega0_m` omits `Omega0_idm` (and `Omega0_dcdm`), setting `fc = 0` when `omega_cdm = 0, omega_idm > 0` under `hmcode_version='2020_baryonic_feedback'`, which wiped out dark-matter halos and blew KiDS $\chi^2$ up to `703.41`. Bypassed cleanly by applying an exact `omega_cdm > 0` baryonic boost $P_{\rm bf}/P_{\rm dmo}$ onto `hmcode_version='2020'` (verified native `425.620` vs boosted `425.621`, diff `0.0015`).
   - **`ACTDR6Lite` multipole truncation:** `ACTDR6Lite` uses $\ell$ up to `6502` (`tt: 2..6502`, `te/ee: 2..4202`); using `l_max_scalars=4100` zero-padded the tail and artificially added `+46.3` to `act_dr6`. All main results here use uniform **`l_max_scalars = 6505`**.

---

## 2. Literature Context (Opened Sources Only)

| Paper | Authors / Date | Model & Data | Key Result | What It Misses |
| :--- | :--- | :--- | :--- | :--- |
| [2305.08895](https://arxiv.org/abs/2305.08895) | Cruz, Niedermann, Sloth (JCAP11(2023)033) | Cold NEDE (subdominant fuzzy-DM trigger) | $f_{\rm NEDE}=0.134^{+0.032}_{-0.025}$, $H_0=71.71\pm0.88$, $S_8=0.793\pm0.018$ | Pre-ACT DR6, SPT-3G D1, DESI DR2, KiDS-Legacy, DES Y6 |
| [2505.23382](https://arxiv.org/abs/2505.23382) | Mai Yashiki (May 2025, v2) | Mixed EDE + interacting DE–DM (`class_iDMDE`) | $H_0=70.000\pm0.888$, $S_8=0.815$, $\Delta{\rm AIC}=+0.084$ vs EDE $+4.310$ | Pre-ACT DR6, SPT-3G D1, DESI DR2; no tomographic shear |
| [2607.13283](https://arxiv.org/abs/2607.13283) | Schöneberg et al. (*H₀ World Cup II*, Jul 2026) | Cold NEDE (`TriggerCLASS`), DRMD (no EDE) | Cold NEDE w/o $M_B$: $H_0=69.95^{+0.96}_{-0.99}$, $\sigma_8=0.8285\pm0.0084$; +DES Y6 prior pushes tension to $3.1\sigma$ ($M_B$)/$2.5\sigma$ ($H_0$) | No tomographic shear; does **not** test EDE+DM–DR |
| [2611.11835](https://arxiv.org/abs/2611.11835) | Gao, Xue, Zhang (Nov 2026) | 1-param EDE ($z_c\simeq 3700$) + late-time vacuum–CDM exchange ($\Gamma=\bar m H^\alpha$, $\alpha=-2,-10$) | Post-processed KiDS-Legacy 357-pt $\xi_\pm$: EDE $\Delta\chi^2=+12.2$ (CBS) / $+22.7$ (CBSH); $\bar m$EDE retains $+17.1\text{--}+19.7$ (CBSH) because suppression is confined to $z\lesssim 0.3$ | No joint shear optimization, no ACT DR6/SPT-3G D1, no baryonic feedback / photo-$z$, no all-$z$ DM–DR damping |

KiDS-Legacy DR5 data release references: Wright et al. 2025 (A&A 686, A170; A&A 703, A158; A&A 703, A144), Stölzner et al. 2025 (A&A 702, A169), and Reischke et al. 2025 (A&A 699, A124).

---

## 3. Likelihood Construction, Bugs Found & Validation

### 3.1 Tomographic KiDS-Legacy DR5 $\xi_\pm$ Likelihood (`kids_legacy_xipm.py`)
- **Data:** `KiDS_Legacy_xipm.fits` (6 tomographic bins, 21 bin pairs, 378 raw points $\to$ **357 points** after official cuts $\xi_+: \theta \ge 2.0'$, $\xi_-: \theta \ge 4.0'$), `COVMAT` $(378,378)$, `NZ_SOURCE`, `Nz_covariance.txt`, and `cosmosis_xipm/*.ascii` pair-count weights.
- **Key precision details:** FITS `ANG` gives geometric bin centers $\sqrt{\theta_{\rm lo}\theta_{\rm hi}}$ (`2.642'`), whereas pair-weighted `meanr` is `2.804'` ($+6.1\%$; max angular mismatch across all 357 bins is `6.41%`). Coarse $n_\ell=360$ Bessel quadrature aliased $J_4(\ell\theta)$ at $\theta=24.5',74.6'$, causing a $+20.07 \pm 1.83$ $\chi^2$ offset. Replacing it with a cubic spline of $C_\ell$ from $n_\ell=110\text{--}120$ onto $n_{\ell,\rm fine}=6000$ (with $\exp[-0.5(\ell/4\times10^4)^4]$ taper) and exact pair-count sub-bin averaging plus exact quartic NLA $A_{\rm IA}\in[-2,4]$ profiling (with $D(z)$ evaluated from `pk_lin` at $k=0.01\,\mathrm{Mpc}^{-1}$) brought agreement with the official KiDS-Legacy Nautilus chain to **$-1.21 \pm 0.98$**:

| Official chain row | Official $\chi^2$ | Ours (w/ `dz` + `logT`) | $\Delta\chi^2$ | $A_{\rm IA}$ | $\log_{10}T_{\rm AGN}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 111716 (best-post) | 412.81 | 412.57 | $-0.25$ | $+0.13$ | 8.15 |
| 100779 | 413.69 | 412.39 | $-1.30$ | $+0.37$ | 7.90 |
| 61734 | 417.10 | 416.10 | $-1.00$ | $+0.04$ | 8.25 |
| 110662 | 413.03 | 412.36 | $-0.67$ | $+0.22$ | 8.09 |
| 91814 | 415.63 | 414.85 | $-0.78$ | $+0.07$ | 7.59 |
| 19059 | 422.33 | 419.05 | $-3.28$ | $+0.45$ | 7.79 |

- **Convergence:** Row 111716 gives `412.578` ($n_{\ell,\rm fine}=12000$) vs `412.566` ($6000$, diff `0.012`), and all final Stage B optima agree between `n_ell_fine=6000` and `12000` to $\le 0.009$ (`LCDM_PPS_KIDS`: `421.292` vs `421.301`; `EDE_PPS_KIDS`: `420.465` vs `420.469`; `EDE_IDM_PPS_KIDS_nested`: `420.408` vs `420.411`; `EDE_IDM_PPS_KIDS`: `420.676` vs `420.679`). Residual `-1.21 ± 0.98` (cf. `2611.11835` App. B `-1.3 ± 1.9`) reflects NLA $A_{\rm IA}$ replacing KiDS-Legacy's mass-dependent IA model.
- **Baryonic boost fix for `hmcode.c:753`:** `AxiCLASS/external/HMcode/hmcode.c:753` computes `fc = pba->Omega0_cdm/pba->Omega0_m`, ignoring `Omega0_idm` and `Omega0_dcdm`. Multiplying valid `hmcode_version='2020'` $P_{\rm dmo}(k,z)$ by a precomputed `omega_cdm>0` boost grid $P_{\rm bf}(k,z)/P_{\rm dmo}(k,z)$ for $\log_{10}(T_{\rm AGN}/{\rm K})\in\{7.3,7.6,7.8,8.0,8.3\}$ matches native `2020_baryonic_feedback` to `0.0015` (`425.6199` vs `425.6214`, `stageA_scan.json`).

### 3.2 External Likelihoods (`likelihoods.py`)
`P-ACT-L` = Planck Commander low-$\ell$ TT + SRoll2 low-$\ell$ EE + cut `plik_lite` + `ACTDR6Lite` (`l_max_scalars=6505`) + ACT/PR4 lensing; `DESI DR2` BAO (13 pts); `Pantheon+` (`PP`) / `Pantheon+SH0ES` (`PPS`); `SPT-3G D1` post-check; Gaussian priors `DES Y6` ($S_8=0.789\pm0.012$) and `KiDS-Legacy` ($S_8=0.815^{+0.016}_{-0.021}$).

---

## 4. Results at Uniform `l_max_scalars = 6505`

### 4.1 Fixed-Background Mechanism Ladder with `N_idr`-Only Control (`ladder_lmax6505.json`)
All EDE extensions below share identical EDE background parameters (`f_EDE=0.11, H_0=71.8, ω_b=0.02265, ω_dm=0.131, n_s=0.988, ln10A_s=3.076, τ=0.06, log10_ac=-3.56, θ_i=2.75`), with an explicit **`EDE+DR_N0.05_G0`** ($N_{\rm idr}=0.05$, $\Gamma_0=0$) control separating the dark-radiation background shift from DM–DR scattering:

| Model | $S_8$ | $\Omega_m$ | `P-ACT-L` (`ACT`) | `SPT` | `DESI` | `PPS` | `KiDS_dmo` | `KiDS_bf` (`logT`) | `KiDS_rat` | `DESg` | `bin1_p / bin6_p` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `LCDM_opt` (`H_0=67.88`) | 0.8173 | 0.3058 | 780.19 (127.3) | 160.81 | 15.68 | 1316.38 | 429.53 | 421.15 (8.0) | 425.78 | 5.58 | $+0.27 / +0.53$ |
| `EDE_base` | 0.8444 | 0.2993 | 888.00 (214.8) | 175.81 | 10.56 | 1284.19 | 446.79 | 420.71 (8.3) | 446.79 | 21.33 | $+0.32 / +0.36$ |
| **`EDE+DR_N0.05_G0` (control)** | **0.8413** | **0.2993** | **778.96 (123.6)** | **163.60** | **11.50** | **1284.19** | **444.42** | **420.60 (8.3)** | **444.44** | **19.02** | **$+0.32 / +0.39$** |
| `EDE+NADM G=1e-8` | 0.8360 | 0.2993 | 777.88 (124.1) | 163.82 | 11.50 | 1284.19 | 440.44 | 420.70 (8.3) | 439.29 | 15.32 | $+0.31 / +0.44$ |
| `EDE+NADM G=3e-8` | 0.8257 | 0.2993 | 778.10 (125.4) | 164.28 | 11.50 | 1284.19 | 434.28 | 420.46 (8.0) | 431.51 | 9.33 | $+0.30 / +0.53$ |
| **`EDE+NADM G=6e-8`** | **0.8111** | **0.2993** | **781.68 (127.8)** | **164.83** | **11.50** | **1284.19** | **429.00** | **421.74 (7.8)** | **425.27** | **3.40** | **$+0.28 / +0.65$** |
| **`EDE+NADM G=1e-7`** | **0.7932** | **0.2993** | **789.45 (131.4)** | **165.82** | **11.50** | **1284.19** | **427.79** | **425.52 (7.6)** | **425.10** | **0.12** | **$+0.24 / +0.79$** |
| `EDE+NADM G=2e-7` | 0.7541 | 0.2993 | 814.41 (141.7) | 168.37 | 11.50 | 1284.19 | 444.53 | 445.60 (7.3) | 451.60 | 8.47 | $+0.15 / +1.07$ |
| `EDE+mnu 0.15 eV` | 0.8281 | 0.3012 | 1236.23 (501.4) | 218.39 | 10.49 | 1283.80 | 437.85 | 421.01 (8.0) | 439.20 | 10.61 | $+0.31 / +0.52$ |
| `EDE+mnu 0.25 eV` | 0.8112 | 0.3033 | 1855.14 (1006.3) | 296.43 | 10.91 | 1283.39 | 432.13 | 422.20 (8.0) | 433.36 | 3.42 | $+0.29 / +0.68$ |
| `EDE+dcdm G=2.0` | 0.8318 | 0.2926 | 848.15 (182.2) | 171.59 | 10.95 | 1284.49 | 438.42 | 420.98 (8.0) | 438.07 | 12.74 | $+0.33 / +0.62$ |
| `EDE+dcdm G=5.0` | 0.8134 | 0.2828 | 808.16 (148.7) | 168.13 | 11.81 | 1284.96 | 433.33 | 423.57 (8.0) | 432.46 | 4.13 | $+0.34 / +0.97$ |
| `EDE+dcdm G=10.0` | 0.7837 | 0.2673 | 794.68 (134.6) | 170.13 | 14.00 | 1285.79 | 440.15 | 437.42 (7.8) | 438.51 | 0.19 | $+0.34 / +1.50$ |

**Interpretation and required caveats (`ladder_lmax6505.json`):**
- **Separating $N_{\rm idr}$ from $\Gamma_0$:** Adding $N_{\rm idr}=0.05$ with **zero scattering** (`EDE+DR_N0.05_G0`) accounts for the entire `P-ACT-L` drop (`888.00 → 778.96`, $\Delta\chi^2 = -109.04$; `ACT: 214.83 → 123.63`, `SPT: 175.81 → 163.60`) because extra dark radiation reduces $r_s$ (`141.018 → 140.782 Mpc`) and realigns $\theta_s$ at this unoptimized reference point. Turning on scattering at fixed $N_{\rm idr}=0.05$ yields `P-ACT-L = 777.88` at $\Gamma_0=10^{-8}$ (`-1.08`), then increases monotonically to `781.68` at $\Gamma_0=6\times 10^{-8}$ (`+2.72`) and `789.45` at $\Gamma_0=10^{-7}$ (`+10.49`), while `ACT` and `SPT` rise monotonically across all nonzero $\Gamma_0$.
- **Dark-matter-only vs baryon-feedback-profiled KiDS-Legacy:** Relative to `EDE+DR_N0.05_G0` (`KiDS_dmo = 444.42`, `KiDS_bf = 420.60`) and `EDE_base` (`446.79`, `420.71`), scattering at $\Gamma_0 = 6\times 10^{-8}$ substantially improves dark-matter-only shear (`KiDS_dmo = 429.00`, `-15.42` vs `Γ0=0`, `-17.79` vs `EDE_base`) and `KiDS_rat` (`425.27`, `-19.17` vs `Γ0=0`), and moves preferred feedback off the upper grid boundary (`log10(T_AGN/K) = 8.3 → 7.8`). However, **with baryon feedback profiled freely, `KiDS_bf` increases slightly from `420.60` (`420.71` for `EDE_base`) to `421.74` (`+1.14` / `+1.03`)**, because strong baryonic feedback already absorbs the pure-EDE small-scale excess.
- **Scale/redshift shape of $P_{\rm lin}(k,z)/P_{\rm EDE}(k,z)$ (with $k$ in $\mathrm{Mpc}^{-1}$):** At $\Gamma_0 = 6\times 10^{-8}$, $P_{\rm lin}/P_{\rm EDE}(k=0.1,0.5,1,2,5\,\mathrm{Mpc}^{-1}) = (0.9286, 0.8777, 0.8590, 0.8415, 0.8195)$ at $z=0.0$ and $(0.9291, 0.8782, 0.8594, 0.8419, 0.8199)$ at $z=2.0$ (variation $\le 0.0005$, vs $(0.9936, 0.9903, 0.9896, 0.9891, 0.9886)$ at $\Gamma_0=0$), smoothly suppressing all six KiDS bins at fixed $\Omega_m = 0.2993$. By contrast, `EDE+dcdm` ($\Gamma=10$) suppresses $P_{\rm lin}/P_{\rm EDE}(1\,\mathrm{Mpc}^{-1})$ to only `0.9645 (z=0)` and `0.9933 (z=2)`, instead draining $\Omega_m: 0.2993 \to 0.2673$ and pulling bins 4–6 too low (`bin6_p = +1.502`).
- **Why the fixed-$H_0$ `EDE+Σm_ν` and `EDE+dcdm` CMB $\chi^2$ values do not rank mechanisms:** Varying `Σm_ν` (`0.06 → 0.25 eV`) or `Γ_dcdm` (`0 → 10`) at fixed `(H_0, ω_dm)` alters $\Omega_m$ (`0.2993 → 0.3033` for `Σm_ν`; `0.2993 → 0.2673` for `dcdm`) and shifts the CMB acoustic angle $\theta_s$. Consequently, the large fixed-background `P-ACT-L` penalties (`1855.14` for `EDE+mnu 0.25 eV`, `808.16` for `EDE+dcdm G=5`) are background-mismatch artifacts and do not rank these mechanisms without joint re-optimization.

### 4.2 Stage B Joint Optimizations on `BASE_PPS_KIDS` and Corrected DES Y6 Totals (`stageB_summary.json`)

All rows below are evaluated uniformly at `l_max_scalars = 6505` using `run_joint_opt.py` (`stageB/*.json`). We report **both** the true joint total including KiDS-Legacy and DES Y6 (`TOT_KiDS_bf+DESY6 = P-ACT-L + DESI + PPS + KiDS_bf + DESg`) and the no-KiDS sum (`TOT_noKiDS+DESY6 = P-ACT-L + DESI + PPS + DESg`) so the two are never conflated. *(Note: in the initial submission, `2082.43`, `2080.63`, `2117.83`, and `2083.87` were `TOT_noKiDS+DESY6`, omitting KiDS-Legacy; adding the saved `KiDS_bf` values to those earlier checkpoints gave `2502.89`, `2501.41`, `2538.95`, and — after evaluating KiDS below — `2507.69`.)*

| Run (`k` params) | Opt. Status (`evals`, `best@`, `npt`) | $H_0$ | $S_8$ | $r_s$ | `P-ACT-L` (`pr`) | `SPT` | `DESI` | `PPS` | `KiDS_dmo` | `KiDS_bf` (`T`, `dz`) | `TOT_KiDS_bf` | `DESg` | `TOT_KiDS_bf+DESY6` | `TOT_noKiDS+DESY6` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `LCDM_BASE` (`6`) | Opt on `BASE` (no SH0ES/KiDS; `42`) | 67.88 | 0.8173 | 147.74 | 780.19 (0.23) | 160.81 | 15.68 | 1316.38 | 429.58 | 421.12 (8.0, 419.00) | 2533.37 | 5.58 | 2538.95 | 2117.83 |
| **`LCDM_PPS_KIDS` (`6`)** | **Converged `flag=0`** (`25`, `@24`, `8`) | **67.96** | **0.8160** | **147.69** | **779.09 (0.42)** | **161.31** | **15.19** | **1315.53** | **429.30** | **421.29 (8.0, 419.50)** | **2531.10** | **5.05** | **2536.15** | **2114.85** |
| **`EDE_PPS_KIDS` (`9`)** | **Converged `flag=0`** (`22`, `@19`, `11`) | **71.60** | **0.8269** | **141.87** | **773.22 (0.71)** | **165.35** | **10.49** | **1286.00** | **436.03** | **420.47 (8.0, 418.17)** | **2490.18** | **10.00** | **2500.18** | **2079.71** |
| `EDE_IDM_PPS_KIDS_nested` (`11`) | Unconverged (`17`, `@17`, `12`) | 71.59 | 0.8249 | 141.71 | 774.16 (0.32) | 165.30 | 10.61 | 1285.81 | 434.67 | 420.41 (8.0, 418.17) | 2490.99 | 8.96 | 2499.94 | 2079.53 |
| `EDE_IDM_PPS_KIDS` (`11`) | Unconverged (`25`, `@25`, `12`) | 71.80 | 0.8200 | 140.69 | 777.44 (1.01) | 164.69 | 11.82 | 1284.11 | 431.97 | 420.68 (8.0, 418.55) | 2494.05 | 6.69 | 2500.73 | 2080.05 |
| `EDE_IDM_PPS_DESY6` (`11`) | Orig. unconverged (`6`, `npt=14`, no KiDS in obj) | 71.80 | 0.7989 | 140.77 | 787.42 (1.16) | 166.31 | 11.57 | 1284.19 | 427.77 | 423.82 (7.8, —) | 2507.01 | 0.68 | 2507.69 | 2083.87 |

*Converged and checkpoint parameters (`stageB/*.json`):*
- `LCDM_PPS_KIDS`: `ω_b=0.022332, ω_c=0.117940, h=0.67960, ln10As=3.05414, n_s=0.96954, τ=0.06096` (`KiDS_rat=429.32`, `12k=421.30`).
- `EDE_PPS_KIDS`: `ω_b=0.022647, ω_c=0.128122, h=0.71604, ln10As=3.07298, n_s=0.98605, τ=0.06196, f_EDE=0.10463, log10_ac=-3.5592, θ_i=2.7532` (`KiDS_rat=450.24`, `12k=420.47`).
- `EDE_IDM_PPS_KIDS_nested` (unconverged): `ω_b=0.022647, ω_idm=0.128622, h=0.71589, ln10As=3.07298, n_s=0.98605, τ=0.06196, f_EDE=0.10463, log10_ac=-3.5592, θ_i=2.7532, N_idr=0.00786, log10_G0=-8.0` (`KiDS_rat=446.80`, `12k=420.41`).
- `EDE_IDM_PPS_KIDS` (unconverged): `ω_b=0.022644, ω_idm=0.131181, h=0.71804, ln10As=3.07597, n_s=0.98996, τ=0.06016, f_EDE=0.11024, log10_ac=-3.5604, θ_i=2.8337, N_idr=0.05757, log10_G0=-7.3636` (`KiDS_rat=440.86`, `12k=420.68`).

**What is supported vs what is withdrawn:**
1. **Supported (converged on identical data):** On `P-ACT-L + DESI DR2 + Pantheon+SH0ES + KiDS-Legacy_bf`, converged pure Axion EDE (`2490.18`, `flag=0`) improves over converged $\Lambda$CDM (`2531.10`, `flag=0`) by $\Delta\chi^2 = -40.92$ ($\Delta\mathrm{AIC} = -34.92$, driven by `PPS` `−29.53`, `P-ACT-L` `−5.87`, `DESI` `−4.70`, and `KiDS_bf` `−0.82`; note `SPT-3G D1` post-check worsens by `+4.04` and `DES Y6` $S_8$ prior worsens by `+4.95`). With free baryon feedback, pure EDE absorbs its `+6.73` DMO KiDS excess (`436.03` vs `429.30`) into $\log_{10}(T_{\rm AGN}/{\rm K})=8.0$ (`420.47` vs `421.29`, and `418.17` vs `419.50` with photo-$z$ profiling).
2. **Withdrawn (unconverged 11D extension & no separate converged DES Y6 optimizations):** Because pure EDE is a nested boundary limit of `EDE+IDM-DR` as $(N_{\rm idr},\Gamma_0)\to(0,0)$, the true global minimum of `EDE+IDM-DR` on `BASE_PPS_KIDS` must satisfy $\chi^2_{\min}(\text{EDE+IDM-DR}) \le 2490.18$. Both of our 11-parameter `EDE+IDM-DR` runs stopped before `rhoend` (`2490.99` from the nested start, `2494.05` from the $N_{\rm idr}\approx 0.05$ start), so they are not converged global optima. Likewise, `EDE_IDM_PPS_DESY6` (`n_eval=6`, now evaluated with KiDS: `KiDS_bf=423.82`, `TOT_KiDS_bf+DESY6=2507.69`) is an unconverged initial-step point optimized without KiDS, and separate converged re-optimizations of `ΛCDM`, `EDE`, and `EDE+IDM-DR` jointly with the DES Y6 prior were not completed. Accordingly, we **withdraw** all model-comparison claims comparing `EDE+IDM-DR` against pure EDE (both with and without the DES Y6 prior).

---

## 5. Honest Limitations & Reproduction

1. **Optimization convergence & inference type:** Only `LCDM_PPS_KIDS` and `EDE_PPS_KIDS` reached `PyBOBYQA` `flag=0` (`rhoend`) on `BASE_PPS_KIDS`; both 11D `EDE+IDM-DR` runs stopped before `rhoend` and no converged MCMC posteriors or Bayesian evidences ($\ln\mathrm{BF}$) were computed. Separate converged joint optimizations including the DES Y6 $S_8$ prior remain open.
2. **Nonlinear power spectrum modeling:** Standard `HMCode2020` is not calibrated for DM–DR acoustic suppression. We report `KiDS_dmo`, `KiDS_bf`, and `KiDS_rat` side-by-side (`stageB_summary.json`, `ladder_lmax6505.json`).
3. **Shear systematics & external data:** Uses NLA $A_{\rm IA}$ (not KiDS-Legacy's mass-dependent IA), omits multiplicative shear calibration $\Delta m$, evaluates `SPT-3G D1` as a post-check, and treats DES Y6 via the compressed Gaussian prior $S_8=0.789\pm0.012$ rather than full 3×2pt.
4. **Files & reproduction:**
   - `kids_legacy_xipm.py` — validated KiDS-Legacy DR5 357-pt $\xi_\pm$ likelihood
   - `likelihoods.py` — CMB/lensing/BAO/SNe likelihood suite (adapted from PC-003797)
   - `ede_stageA_scan.py` & `stageA_scan.json` — Stage A scan + baryonic boost verification
   - `run_lmax6505_ladder.py` & `ladder_lmax6505.json` — 13-row `l_max_scalars=6505` mechanism ladder including `EDE+DR_N0.05_G0` control
   - `run_joint_opt.py`, `stageB/*.json`, `stageB_summary.json` — uniform `l_max_scalars=6505` joint optimizations and full post-verifications
   - Repro:
     - Ladder: `OMP_NUM_THREADS=1 python3 run_lmax6505_ladder.py`
     - Converged joint optima: `OMP_NUM_THREADS=1 python3 run_joint_opt.py --tag LCDM_PPS_KIDS --model LCDM --dataset BASE_PPS_KIDS --maxfun 45 --npt 8 --rhobeg 0.25 --rhoend 0.015 --seed-json stageB/LCDM_BASE.json` (and analogously for `EDE_PPS_KIDS`, `EDE_IDM_PPS_KIDS`, `EDE_IDM_PPS_KIDS_nested`)
