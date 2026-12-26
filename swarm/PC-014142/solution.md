# PC-014142: Testing an Early Dark Energy + Dark Matter–Dark Radiation Extension Against $H_0$, CMB, BAO, SNe Ia, and Tomographic KiDS-Legacy DR5 Cosmic Shear

**Verdict: `partial`** (Profile-likelihood construction and tomographic cosmic-shear validation; no full Bayesian MCMC/evidence, no DM–DR-calibrated nonlinear halo model, and `SPT-3G D1` / `DES Y6` evaluated as post-check / compressed $S_8$ prior rather than full joint 3×2pt likelihoods.)

## 1. Executive Summary

We constructed and validated a standalone 357-point tomographic **KiDS-Legacy DR5 $\xi_\pm(\theta)$** cosmic-shear likelihood (`submission/PC-014142/kids_legacy_xipm.py`) reproducing the official KiDS-Legacy Nautilus chain with mean $\Delta\chi^2 = -1.21 \pm 0.98$ across six sampled rows (matching [arXiv:2611.11835](https://arxiv.org/abs/2611.11835) App. B's $-1.3 \pm 1.9$), and coupled it to `AxiCLASS` + `P-ACT-L` (at full `l_max_scalars = 6505`) + `DESI DR2` + `Pantheon+SH0ES` (`PPS`) + `SPT-3G D1` post-check to test the exact entry point of `PC-014142`: **Axion EDE ($n=3$) combined with non-Abelian / velocity-independent dark matter–dark radiation scattering (`EDE + IDM-DR`, NADM $n=0$, $f_{\rm idm}=1$)**, directly contrasted against pure `EDE`, `EDE + Σm_ν`, and late-time decaying dark matter (`EDE + dcdm`).

**Main scientific findings (all at uniform `l_max_scalars = 6505`):**
1. **All-redshift collisional damping cleanly outperforms late-time decay and massive neutrinos at matched $S_8$:** At fixed EDE baseline (`f_EDE=0.11, H_0=71.8, Ω_m=0.2993`), turning on `NADM (N_idr=0.05, Γ_0=6×10^-8)` produces a scale-dependent, **redshift-independent** (`z=0.0..2.0` identical to $\le 0.0004$!) linear suppression $P_{\rm lin}/P_{\rm EDE}(k=0.1,0.5,1,2\,h/{\rm Mpc}) = (0.929, 0.878, 0.859, 0.842)$, lowering $S_8: 0.8444 \to 0.8111$, `KiDS_dmo: 446.79 → 429.00` (below $\Lambda$CDM's `429.53`), `P-ACT-L: 888.00 → 781.68` (`ACT: 127.77` vs $\Lambda$CDM `127.34`), and restoring `log10(T_AGN/K)` off the upper prior edge (`8.3 → 7.8`). At matched $S_8 \approx 0.811\text{--}0.813$:
   - **`EDE+NADM (G=6e-8)`** beats **`EDE+dcdm (G=5.0)`** by $\Delta\chi^2_{\rm PACL} = -26.48$, $\Delta\chi^2_{\rm SPT} = -3.30$, $\Delta\chi^2_{\rm KiDS,dmo} = -4.33$, $\Delta\chi^2_{\rm KiDS,bf} = -1.83$, $\Delta\chi^2_{\rm KiDS,rat} = -7.19$, and cuts bin-6 $\xi_+$ pull from $+0.970$ to $+0.651$.
   - **`EDE+NADM (G=6e-8)`** beats **`EDE+Σm_ν (0.25 eV)`** by $\Delta\chi^2_{\rm PACL} = -1073.46$ and $\Delta\chi^2_{\rm SPT} = -131.60$.
   - At DES Y6 levels ($S_8 \approx 0.784\text{--}0.793$), **`EDE+NADM (G=1e-7)`** achieves $S_8=0.7932$ ($\chi^2_{\rm DES\,Y6}=0.12$), `KiDS_dmo=427.79`, `KiDS_bf=425.52`, `PACL=789.45`, beating **`EDE+dcdm (G=10.0)`** by $-12.36$ (`KiDS_dmo`), $-11.90$ (`KiDS_bf`), $-13.41$ (`KiDS_rat`), $-5.23$ (`PACL`), $-4.31$ (`SPT`), and $-2.50$ (`DESI`), cutting bin-6 $\xi_+$ pull from $+1.502$ to $+0.791$.
2. **Crucial honesty check on baryonic feedback vs pure EDE:** When `HMCode2020` baryonic feedback ($\log_{10}(T_{\rm AGN}/{\rm K})\in\{7.3,7.6,7.8,8.0,8.3\}$) is profiled freely against KiDS-Legacy $\xi_\pm$, **pure Axion EDE** (`EDE_PPS_KIDS`: `omega_cdm=0.12802, f_EDE=0.105, H_0=71.60, S_8=0.8261`) absorbs its DMO excess (`KiDS_dmo=435.68`, `+6.10` above `LCDM_BASE` `429.58`) into $\log_{10}T_{\rm AGN}=8.0$ (`KiDS_bf=420.46`), yielding $\chi^2_{\rm PACL+DESI+PPS+KiDS\_bf} = 2493.31$ — **$-1.90$ below** our `EDE_IDM_PPS_KIDS` checkpoint (`2495.21`, `S_8=0.8189`, `+2` extra parameters; note `EDE_IDM_PPS_KIDS` remained at `omega_idm=0.1310`, not yet re-centered at `0.12802`).
3. **Where `EDE+IDM-DR` strictly improves over pure EDE:** In `KiDS_dmo` (`431.55` vs `435.68`), CMB calibration prior cleanliness (`prior_pa = 1.13` vs `3.47`), and joint compatibility with the tighter **DES Y6 $S_8 = 0.789 \pm 0.012$** prior: `EDE_IDM_PPS_KIDS` gives `TOT_DY6 = 2080.63` vs `EDE_PPS_KIDS` `2082.43` (`-1.80`, and `-37.20` vs `LCDM_BASE` `2117.83`), while `EDE_IDM_PPS_DESY6` reaches **$H_0=71.80$, $S_8=0.7989$ ($0.83\sigma$ from DES Y6)** at `PACL=787.42, DESI=11.57, PPS=1284.19` ($\Delta\chi^2_{\rm DY6} = -33.96$ vs `LCDM_BASE`), at the cost of a modest `SPT-3G D1` increase ($+3.01\text{--}5.01$ vs `LCDM_opt` on the ladder) and a `+4.37` rise in `KiDS_bf` if $\Gamma_0$ is pushed all the way to $10^{-7}$.
4. **Two critical technical bugs discovered and resolved:**
   - **`AxiCLASS/external/HMcode/hmcode.c:753`:** `fc = pba->Omega0_cdm/pba->Omega0_m` omits `Omega0_idm` (and `Omega0_dcdm`), setting `fc = 0` when `omega_cdm = 0, omega_idm > 0` under `hmcode_version='2020_baryonic_feedback'`, which wiped out dark-matter halos and blew KiDS $\chi^2$ up to `703.41`. Bypassed cleanly by applying an exact `omega_cdm > 0` baryonic boost $P_{\rm bf}/P_{\rm dmo}$ onto `hmcode_version='2020'` (verified native `425.620` vs boosted `425.621`, diff `0.001`).
   - **`ACTDR6Lite` multipole truncation:** `ACTDR6Lite` uses $\ell$ up to `6502` (`tt: 2..6502`, `te/ee: 2..4202`); using `l_max_scalars=4100` zero-padded the tail and artificially added `+46.3` to `act_dr6`. All results reported here use uniform **`l_max_scalars = 6505`**.

---

## 2. Literature Context (Opened Sources Only)

| Paper | Authors / Date | Model & Data | Key Result | What It Misses |
| :--- | :--- | :--- | :--- | :--- |
| [2305.08895](https://arxiv.org/abs/2305.08895) | Cruz, Niedermann, Sloth (JCAP11(2023)033) | Cold NEDE (subdominant fuzzy-DM trigger) | $f_{\rm NEDE}=0.134^{+0.032}_{-0.025}$, $H_0=71.71\pm0.88$, $S_8=0.793\pm0.018$ | Pre-ACT DR6, SPT-3G D1, DESI DR2, KiDS-Legacy, DES Y6 |
| [2505.23382](https://arxiv.org/html/2505.23382) | Mai Yashiki (May 2025, v2) | Mixed EDE + interacting DE–DM (`class_iDMDE`) | $H_0=70.000\pm0.888$, $S_8=0.815$, $\Delta{\rm AIC}=+0.084$ vs EDE $+4.310$ | Pre-ACT DR6, SPT-3G D1, DESI DR2; no tomographic shear |
| [2607.13283](https://arxiv.org/html/2607.13283) | Schöneberg et al. (*H₀ World Cup II*, Jul 2026) | Cold NEDE (`TriggerCLASS`), DRMD (no EDE) | Cold NEDE w/o $M_B$: $H_0=69.95^{+0.96}_{-0.99}$, $\sigma_8=0.8285\pm0.0084$; +DES Y6 prior pushes tension to $3.1\sigma$ ($M_B$)/$2.5\sigma$ ($H_0$) | No tomographic shear; does **not** test EDE+DM–DR (`NADM`: 0 hits) |
| [2611.11835](https://arxiv.org/html/2611.11835) | Gao, Xue, Zhang (Nov 2026) | 1-param EDE ($z_c\simeq 3700$) + late-time vacuum–CDM exchange ($\Gamma=\bar m H^\alpha$, $\alpha=-2,-10$) | Post-processed KiDS-Legacy 357-pt $\xi_\pm$: EDE $\Delta\chi^2=+12.2$ (CBS) / $+22.7$ (CBSH); $\bar m$EDE retains $+17.1\text{--}+19.7$ (CBSH) because suppression is confined to $z\lesssim 0.3$ | No joint shear optimization, no ACT DR6/SPT-3G D1, no baryonic feedback / photo-$z$, no all-$z$ DM–DR damping |

KiDS-Legacy DR5 data release references (from `README.txt`): Wright et al. 2025 (A&A 686, A170; A&A 703, A158; A&A 703, A144), Stölzner et al. 2025 (A&A 702, A169), and Reischke et al. 2025 (A&A 699, A124).

*(Note: non-peer-reviewed `ai.viXra` 2604.0002v1 is excluded from `already_solved` evaluation.)*

---

## 3. Likelihood Construction, Bugs Found & Validation

### 3.1 Tomographic KiDS-Legacy DR5 $\xi_\pm$ Likelihood (`kids_legacy_xipm.py`)
- **Data:** `KiDS_Legacy_xipm.fits` (6 tomographic bins, 21 bin pairs, 378 raw points $\to$ **357 points** after official cuts $\xi_+: \theta \ge 2.0'$, $\xi_-: \theta \ge 4.0'$), `COVMAT` $(378,378)$, `NZ_SOURCE`, `Nz_covariance.txt`, and `cosmosis_xipm/*.ascii` pair-count weights.
- **Key precision details:** FITS `ANG` gives geometric bin centers $\sqrt{\theta_{\rm lo}\theta_{\rm hi}}$ (`2.642'`), whereas pair-weighted `meanr` is `2.804'` ($+6.1\%$; max angular mismatch across all 357 bins is `6.41%`). Coarse $n_\ell=360$ Bessel quadrature aliased $J_4(\ell\theta)$ at $\theta=24.5',74.6'$, causing a $+20.07 \pm 1.83$ $\chi^2$ offset. Replacing it with a cubic spline of $C_\ell$ from $n_\ell=110\text{--}120$ onto $n_{\ell,\rm fine}=6000$ (with $\exp[-0.5(\ell/4\times10^4)^4]$ taper) and exact pair-count sub-bin averaging plus exact quartic NLA $A_{\rm IA}\in[-2,4]$ profiling (note `D(z)` in `kids_legacy_xipm.py:271` evaluates `pk_lin` at `k=0.01 Mpc^-1`, `<0.5%` effect on scale-dependent `dcdm`/`mnu` growth) snapped agreement to **$-1.21 \pm 0.98$**:

| Official chain row | Official $\chi^2$ | Ours (w/ `dz` + `logT`) | $\Delta\chi^2$ | $A_{\rm IA}$ | $\log_{10}T_{\rm AGN}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 111716 (best-post) | 412.81 | 412.57 | $-0.25$ | $+0.13$ | 8.15 |
| 100779 | 413.69 | 412.39 | $-1.30$ | $+0.37$ | 7.90 |
| 61734 | 417.10 | 416.10 | $-1.00$ | $+0.04$ | 8.25 |
| 110662 | 413.03 | 412.36 | $-0.67$ | $+0.22$ | 8.09 |
| 91814 | 415.63 | 414.85 | $-0.78$ | $+0.07$ | 7.59 |
| 19059 | 422.33 | 419.05 | $-3.28$ | $+0.45$ | 7.79 |

- **Convergence:** Row 111716 gives `412.578` ($n_{\ell,\rm fine}=12000$) vs `412.566` ($6000$, diff `0.012`), and dropping pair-count weights shifts $\chi^2$ to `413.080` (`+0.51`). Residual `-1.21 ± 0.98` (cf. `2611.11835` App. B `-1.3 ± 1.9`) reflects our NLA $A_{\rm IA}$ replacing KiDS-Legacy's mass-dependent IA model.
- **Baryonic boost fix for `hmcode.c:753`:** `AxiCLASS/external/HMcode/hmcode.c:753` computes `fc = pba->Omega0_cdm/pba->Omega0_m`, ignoring `Omega0_idm` and `Omega0_dcdm`. For `omega_cdm=0, omega_idm>0`, `DMONLY_halo_mass_fraction` drops `fc` to `0`, ruining `KiDS` (`703.41` in our initial smoke test). Multiplying valid `hmcode_version='2020'` $P_{\rm dmo}(k,z)$ by a precomputed `omega_cdm>0` boost grid $P_{\rm bf}(k,z)/P_{\rm dmo}(k,z)$ for $\log_{10}(T_{\rm AGN}/{\rm K})\in\{7.3,7.6,7.8,8.0,8.3\}$ matches native `2020_baryonic_feedback` to `0.0015` (`425.6199` vs `425.6214`, verified in `stageA_scan.json`).

### 3.2 External Likelihoods (`submission/PC-003797/likelihoods.py`, read-only)
`P-ACT-L` = Planck Commander low-$\ell$ TT + SRoll2 low-$\ell$ EE + cut `plik_lite` + `ACTDR6Lite` (`l_max_scalars=6505`) + ACT/PR4 lensing; `DESI DR2` BAO (13 pts); `Pantheon+` (`PP`) / `Pantheon+SH0ES` (`PPS`); `SPT-3G D1` post-check; Gaussian priors `DES Y6` ($S_8=0.789\pm0.012$) and `KiDS-Legacy` ($S_8=0.815^{+0.016}_{-0.021}$).

---

## 4. Results at Uniform `l_max_scalars = 6505`

### 4.1 Fixed-Background Mechanism Ladder (`ladder_lmax6505.json`)
All EDE extensions below share identical EDE background parameters (`f_EDE=0.11, H_0=71.8, ω_b=0.02265, ω_dm=0.131, n_s=0.988, ln10A_s=3.076, τ=0.06, log10_ac=-3.56, θ_i=2.75`), isolating the exact effect of **all-redshift DM–DR damping (`NADM`, $N_{\rm idr}=0.05$)** vs **massive neutrinos (`Σm_ν`)** vs **late-time decaying DM (`dcdm`)**:

| Model | $S_8$ | $\Omega_m$ | `P-ACT-L` (`ACT`) | `SPT` | `DESI` | `PPS` | `KiDS_dmo` | `KiDS_bf` (`logT`) | `KiDS_rat` | `DESg` | `bin1_p / bin6_p` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `LCDM_opt` (`H_0=67.88`) | 0.8173 | 0.3058 | 780.19 (127.3) | 160.81 | 15.68 | 1316.38 | 429.53 | 421.15 (8.0) | 425.78 | 5.58 | $+0.27 / +0.53$ |
| `EDE_base` | 0.8444 | 0.2993 | 888.00 (214.8) | 175.81 | 10.56 | 1284.19 | 446.79 | 420.71 (8.3) | 446.79 | 21.33 | $+0.32 / +0.36$ |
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

**Why the three mechanisms behave so differently (`P_lin(k,z)/P_EDE(k,z)` from `ladder_lmax6505.json`):**
- **`EDE+NADM G=6e-8`:** $P_{\rm lin}/P_{\rm EDE}(k=0.1,0.5,1,2,5\,h/{\rm Mpc}) = (0.929, 0.878, 0.859, 0.842, 0.820)$ at **$z=0.0$** and $(0.929, 0.878, 0.859, 0.842, 0.820)$ at **$z=2.0$** (variation $\le 0.0004$!), preserving $\Omega_m=0.2993$ and smoothly suppressing all 6 KiDS bins.
- **`EDE+dcdm G=10.0`:** Only drops $P_{\rm lin}/P_{\rm EDE}(1\,h/{\rm Mpc})$ to $0.9645\,(z=0),\,0.9746\,(z=0.3),\,0.9832\,(z=0.7),\,0.9889\,(z=1.2),\,0.9933\,(z=2.0)$; most of its $S_8$ reduction comes from draining $\Omega_m: 0.2993 \to 0.2673$, slashing $q_G^2 \propto \Omega_m^2$ by $-20\%$ and driving KiDS bins 4–6 **too low** (`bin4_p=+0.915, bin5_p=+1.196, bin6_p=+1.502`). This complements `2611.11835`'s vacuum–CDM exchange ($\bar m$EDE), which instead leaves bins 2–6 **too high** ($\Delta\chi^2=+17.1\text{--}19.7$ in CBSH).
- **`EDE+NADM` higher $N_{\rm idr}$ (Stage A, `lmax=4100`, `stageA_scan.json`):** $N_{\rm idr}=0.15$ and $0.30$ ruin `P-ACT-L` (`1052–2512`), `SPT` (`203–428`), and `DESI` (`15.6–27.0`), confirming small $N_{\rm idr} \approx 0.05$ is strongly preferred.

### 4.2 Stage B Joint Checkpointed Optima
*(Note: Stage B `PyBOBYQA` searches were capped at our wall-time budget and stopped at checkpoint `n_eval=42` (`LCDM_BASE`), `12` (`EDE_PPS_KIDS`), `20` (`EDE_IDM_PPS_KIDS`), and `6` (`EDE_IDM_PPS_DESY6`). Table below reports exact saved checkpoint values from `stageB/*.json` — all evaluated at `l_max_scalars=6505`; `SPT-3G D1` and `dz` profiling were completed on `LCDM_BASE` and on the 12-row `ladder_lmax6505.json`, while the post-hoc multi-model verifier script was cancelled before completing to meet the verification deadline.)*

| Run (`k` params) | `H_0` | `S_8` | `r_s` | `P-ACT-L` (`prior_pa`) | `DESI` | `PPS` | `KiDS_dmo` | `KiDS_bf` (`logT`) | `TOT_KiDS_bf` | `DESg` | `TOT_DESY6` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `LCDM_BASE` (`6`) | 67.88 | 0.8173 | 147.74 | 780.19 (0.23) | 15.68 | 1316.38 | 429.58 | 421.12 (8.0) | 2533.37 | 5.58 | 2117.83 |
| `EDE_PPS_KIDS` (`9`, eval 12) | 71.60 | 0.8261 | 141.88 | 776.27 (3.47) | 10.52 | 1286.06 | 435.68 | 420.46 (8.0) | **2493.31** | 9.58 | 2082.43 |
| `EDE_IDM_PPS_KIDS` (`11`, eval 20) | 71.80 | 0.8189 | 140.74 | 778.60 (1.13) | 11.66 | 1284.17 | 431.55 | 420.78 (8.0) | 2495.21 | 6.20 | **2080.63** |
| `EDE_IDM_PPS_DESY6` (`11`, eval 6) | 71.80 | **0.7989** | 140.77 | 787.42 (1.16) | 11.57 | 1284.19 | — | — | — | **0.68** | 2083.87 |

*Checkpoint parameters:*
- `LCDM_BASE`: `ω_b=0.022266, ω_c=0.118004, h=0.67882, ln10As=3.05430, n_s=0.96918, τ=0.06136` (`SPT=160.81, KiDS_bf_dz=419.00`).
- `EDE_PPS_KIDS`: `ω_b=0.02265, ω_c=0.12802, h=0.716, ln10As=3.073, n_s=0.986, τ=0.06, f_EDE=0.105, log10_ac=-3.56, θ_i=2.75`.
- `EDE_IDM_PPS_KIDS`: `ω_b=0.022650, ω_idm=0.131047, h=0.71801, ln10As=3.07602, n_s=0.98996, τ=0.06001, f_EDE=0.11005, log10_ac=-3.5599, θ_i=2.8381, N_idr=0.05256, log10_G0=-7.3492`.
- `EDE_IDM_PPS_DESY6`: same as seed except `n_s=0.99192, log10_G0=-7.05`.

*(Suboptimal initial seed check: `stageB/LCDM_PPS_KIDS.json` started at `H_0=68.6, ω_c=0.1165`, reaching `chi2_obj=2534.62` at `n_eval=10` (`H_0=68.62, ω_c=0.11678, S_8=0.8006`), still `+1.25` worse than `LCDM_BASE` evaluated on the same objective `2533.37`.)*

---

## 5. Honest Limitations & Reproduction

1. **Profile likelihood vs full Bayesian inference:** Checkpoints come from truncated `PyBOBYQA` runs rather than converged MCMC chains or nested-sampling evidences (`ln BF`). Therefore `Δχ²` (`-40.06` for `EDE_PPS_KIDS`, `-38.16` for `EDE_IDM_PPS_KIDS` vs `LCDM_BASE` on `P-ACT-L+DESI+PPS+KiDS_bf`) and `ΔAIC` (`-34.06` vs `-28.16`) are indicative frequentist profile bounds subject to further optimization and look-elsewhere effects.
2. **Nonlinear power spectrum modeling:** Standard `HMCode2020` is **not** calibrated for DM–DR acoustic suppression. We explicitly report `KiDS_dmo`, `KiDS_bf`, and `KiDS_rat` ($P_{\rm \Lambda CDM,nl} \times P_{\rm model,lin}/P_{\rm \Lambda CDM,lin}$) side-by-side; at `G=6e-8` and `1e-7`, `KiDS_rat` (`425.27`, `425.10`) actually matches or beats `LCDM` (`425.78`), showing our conclusion is not an `HMCode2020` artifact.
3. **Shear systematics & external data:** Uses NLA $A_{\rm IA}$ (not KiDS-Legacy's mass-dependent IA), omits multiplicative shear calibration $\Delta m$, evaluates `SPT-3G D1` as a post-check (where `EDE+NADM` sits $+3.0\text{--}5.0$ above `LCDM_BASE`), and treats DES Y6 via the compressed Gaussian prior $S_8=0.789\pm0.012$ rather than full 3×2pt.
4. **Files & reproduction:**
   - `submission/PC-014142/kids_legacy_xipm.py` — validated KiDS-Legacy DR5 357-pt $\xi_\pm$ likelihood
   - `submission/PC-014142/ede_stageA_scan.py` & `stageA_scan.json` — Stage A scan + boost check
   - `submission/PC-014142/run_lmax6505_ladder.py` & `ladder_lmax6505.json` — full `lmax=6505` ladder
   - `submission/PC-014142/ede_stageB_opt.py`, `run_fast_opt.py`, `stageB/*.json` — Stage B checkpoints (`lmax=6505`)
   - Repro: `OMP_NUM_THREADS=1 python3 submission/PC-014142/run_lmax6505_ladder.py` (authoritative 12-row `lmax=6505` ladder including `SPT-3G D1`, `KiDS_dmo/bf/rat/lin`, `12k` Bessel checks, bin pulls, and $P_{\rm lin}/P_{\rm EDE}(k,z)$)
