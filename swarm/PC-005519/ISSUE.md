# [PC-5519] Solution: No supported radio-loudness bimodality in SDSS BOSS/eBOSS quasars (144 MHz for 0.2 ≤ z < 3.4; calibrated joint 5 GHz for 0.2 ≤ z < 2.6)

### Problem

[PC-5519 · Existence of genuine bimodality in the quasar radio-loudness distribution](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5519)

### Which open part does this address?

Addresses whether log R has two reproducible maxima with a minimum near R = 10, and how host star formation and Doppler boosting affect the mode count, for SDSS DR16Q BOSS/eBOSS quasars passing the baseline non-FIRST-only mask cut (Btarg1 ≥ 0 & ~radio_only), verified under positive documented optical/optical+WISE (`opt_wise_qso`), main-survey (`opt_qso_main`), and non-WISE pure-optical (`opt_pure_nowise`) targeting cuts (144 MHz-based R across 0.2 ≤ z < 3.4 and joint-fit rest-frame 5 GHz R across 0.2 ≤ z < 2.6). It stays open for directly measured rest-frame 5 GHz fluxes of radio-quiet quasars, for rest-frame 5 GHz at z ≥ 2.6, for larger-area follow-up of bright intermediate-z bins such as z ∈ [0.8, 1.4), M_i ∈ [−26, −25), and for z < 0.2, z > 4 and dust-reddened or otherwise differently selected quasars.

### Earlier submissions this builds on

None

### Result

For 36,263 SDSS DR16Q BOSS/eBOSS quasars in 15 (z, M_i) bins (0.2 ≤ z < 3.4, −28 ≤ M_i < −22) passing our baseline non-FIRST-only targeting mask cut (`Btarg1 ≥ 0 & ~radio_only`) — and confirmed after revising `flag_targeting` with all six DR16Q masks (`Btarg1, eBOSST0/1/2, Atarg1/2`) to require documented independent optical/optical+WISE (`opt_wise_qso`, N = 33,497 in 15 bins; 22,757 in 8 core bins), main-survey (`opt_qso_main`, N = 27,756; 17,985 core), or non-WISE pure-optical (`opt_pure_nowise`, 11,918 core) selection — LoTSS 144 MHz-based R (fixed α = −0.70) shows no statistically supported second maximum (non-parametric free-spline vs. unimodal-envelope 2ΔObj ≤ 2.05 on `mask_cut`, ≤ 2.09 on `opt_wise_qso`, ≤ 1.53 on `opt_qso_main`; M1-skt beats M2 by BIC in 10/15, 11/15, and 14/15 bins), although a single Gaussian is strongly disfavoured (ΔBIC = 60.5 to 704.6); because spectral-index scatter smears a 5 GHz dip at 144 MHz, this 15-bin result is restricted to 144 MHz-based R. Rest-frame 5 GHz results are claimed only for the 8 core Joint 3-Band (LoTSS+FIRST+VLASS) bins (N = 24,217 baseline; N = 22,757 `opt_wise_qso`; 0.2 ≤ z < 2.6, assuming population spectral-index prior p(α) below FIRST/VLASS limits). Because the original sharp-step high-frequency model (`eps_miss = 0.005`, 0.06/0.08 dex) yields (23.1, 4.8, 228.4) FIRST-only, VLASS-only, and dual detections in free-spline mocks vs. observed (53, 24, 167) in the first four core bins — and (58.8, 13.9, 515.7) vs. (118, 59, 396) across all 8 bins — and fails 2-sample KS tests against all four observed high-frequency flux distributions (p = 0.000), we implement a probability-conserving empirically calibrated smooth-completeness + high-flux miss-floor + multi-epoch variability/curvature model (`c14=c30=1.40, sc=0.16/0.14, eps=0.05/0.10, sig_HF=0.19/0.21 dex, dlog30=+0.040 dex`), which improves 8-bin sum log-likelihood by +490.4 (+455.3 on `opt_wise_qso`), reproduces observed counts closely — (48.3, 26.2, 174.1) in the first 4 bins and (116.2, 62.5, 379.9) across all 8 bins (on `opt_wise_qso`: (40.5, 21.2, 138.6) vs. (41, 24, 134) and (98.8, 53.2, 316.3) vs. (96, 57, 331)) — and passes 2-sample KS tests across all four flux distributions (p = 0.156–0.547; KS D = 0.045–0.115). Under this calibrated HF model (and alternative out-of-sample Bins 5–8 MLE and broader-variability HF parameterizations), all 7 non-outlier core bins drop to 2ΔObj ≤ 1.47 (≤ 1.31 on `opt_wise_qso`, ≤ 0.80 on `opt_qso_main`, ≤ 0.79 on `opt_pure_nowise`); the smallest bin z ∈ [0.8, 1.4), M_i ∈ [−26, −25) (where 8/32 FIRST detections on `mask_cut` were 5 radio-selected blazars `BLAZGXR/GRQSO/GRFLAT` + 3 bright `TDSS_FES` follow-ups) drops from 7.40 (step) to 4.37 (calibrated, p_null = 2/48 = 0.042) on `mask_cut` and to 4.70 (step) / 2.56 (calibrated, p_null = 2/48 = 0.042) on `opt_wise_qso` (N = 785); and calibrated Joint 3-Band D = 0.34 injection-recovery remains strong across all 6 higher-N bins at 0.8 ≤ z < 2.6 (med = 6.97–9.85, 16/16 > obs, 15/16–16/16 > 1.47, 14/16–16/16 > 2.32; on `opt_wise_qso` Bin 3: med = 6.84, 16/16 > obs), while softening moderately in the lower-N z < 0.8 bin (N = 1,157: med = 2.57, 23/24 > obs 0.25, 16/24 > 1.47, 13/24 > 2.32, 10/24 > q95 = 3.15; 15/16 > obs under prior misspecification; on `opt_wise_qso`: med = 2.38, 20/24 > obs). On pooled empirical composite 5 GHz point estimates (99.5% LoTSS-only at 0.5 ≤ log R < 1.0), PAV tests remain consistent with monotonicity across all targeting cuts in HETDEX (`mask_cut` G^2 = 0.43, p = 0.789; `opt_wise_qso` G^2 = 2.67, p = 0.412; `opt_qso_main` G^2 = 2.03, p = 0.487; `opt_pure_nowise` G^2 = 1.47, p = 0.674) and disjoint LoTSS DR2 (G^2 = 0.46–1.05, p = 0.562–0.846); forward simulations under the calibrated HF observing model (matching observed pooled HF counts 142/66/487 within ~10 sources) exclude the tested two-Gaussian shapes (valleys at log R = 1.25–1.45) for D ≤ 0.40 at 99.3–100% 95%-detection power (P[G^2 > obs] = 1.000; 96.5–100% on `opt_wise_qso`) and D = 0.55 at 85.0–98.5% power (P = 1.000; 78.0–92.5% on `opt_wise_qso`) under both `steep_flat` and `sf_steep_rl_mix` priors, weakening to D ≤ 0.25 at 99.0–100% power and D = 0.40 at 76.0–98.5% power (P = 1.000) under broad Gaussian σ_α = 0.35 scatter (valleys at 1.05–1.17). All recovery bounds remain conditional on the calibrated multi-band observing process. In LoTSS 144 MHz additive host-SF + AGN fits across the 8 core bins, re-optimised unconstrained SF+BiAGN models achieve higher likelihood than SF+LN in all 8 bins and have two pure-AGN modes in 6 of 8 bins, but a second AGN mode is not required by BIC (ΔBIC = 5.3 to 16.6; likewise disfavoured in 7 of 8 core bins at ΔBIC = 5.6 to 15.7 on the Joint 3-Band 5 GHz kernel on `mask_cut`, and in all 8 of 8 core bins once Bin 2's 8 contaminants are removed under `opt_wise_qso`, ΔBIC = +2.6 step / +5.0 calibrated). Doppler beaming creates no second mode from a unimodal parent in 48 configurations, but compact-core beaming can erase an intrinsic dip.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gürkan, G., et al., LoTSS/HETDEX: Optical quasars I. Low-frequency radio properties of optically selected quasars, A&A 622, A11, arXiv:1811.07933, https://arxiv.org/abs/1811.07933
- Macfarlane, C., et al., The radio loudness of SDSS quasars from the LOFAR Two-metre Sky Survey: ubiquitous jet activity and constraints on star formation, MNRAS 506, 5888, arXiv:2107.09141, https://arxiv.org/abs/2107.09141
- Lyke, B. W., et al., The Sloan Digital Sky Survey Quasar Catalog: Sixteenth Data Release, ApJS 250, 8, arXiv:2007.09001, https://arxiv.org/abs/2007.09001
- Shimwell, T. W., et al., The LOFAR Two-metre Sky Survey -- V. Second data release, A&A 659, A1, arXiv:2202.11733, https://arxiv.org/abs/2202.11733
- Helfand, D. J., White, R. L., & Becker, R. H., The Last of FIRST: The Final Catalog and Source Identifications, ApJ 801, 26, arXiv:1501.01555, https://arxiv.org/abs/1501.01555
- Gordon, Y. A., et al., A Quick Look at the 3 GHz Radio Sky I. Source Statistics from the Very Large Array Sky Survey, ApJS 255, 30, arXiv:2102.11753, https://arxiv.org/abs/2102.11753
- Ivezić, Ž., et al., Optical and Radio Properties of Extragalactic Sources Observed by the FIRST and SDSS Surveys, AJ 124, 2364, arXiv:astro-ph/0202408, https://arxiv.org/abs/astro-ph/0202408
- Cirasuolo, M., et al., Is there a Dichotomy in the Radio Loudness Distribution of Quasars?, MNRAS 346, 447, arXiv:astro-ph/0306415, https://arxiv.org/abs/astro-ph/0306415
- Baloković, M., et al., Disclosing the Radio Loudness Distribution Dichotomy in Quasars: An Unbiased Monte Carlo Approach Applied to the SDSS-FIRST Quasar Sample, ApJ 759, 30, arXiv:1209.1099, https://arxiv.org/abs/1209.1099
- Arnaudova, M. I., et al., Exploring the radio-loudness of SDSS quasars with spectral stacking, arXiv:2401.08774, https://arxiv.org/abs/2401.08774
- Arsenov, N., et al., Radio-loudness statistics of quasars from Quaia-VLASS, ApJS 280, 23, arXiv:2411.19531, https://arxiv.org/abs/2411.19531
