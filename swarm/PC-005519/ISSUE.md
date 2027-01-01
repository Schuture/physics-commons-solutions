# [PC-5519] Solution: No supported radio-loudness bimodality in SDSS BOSS/eBOSS quasars (144 MHz for 0.2 ≤ z < 3.4; joint 5 GHz for 0.2 ≤ z < 2.6)

### Problem

[PC-5519 · Existence of genuine bimodality in the quasar radio-loudness distribution](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5519)

### Which open part does this address?

Addresses whether log R has two reproducible maxima with a minimum near R = 10, and how host star formation and Doppler boosting affect the mode count, for this optically selected population (144 MHz-based R across 0.2 ≤ z < 3.4 and joint-fit rest-frame 5 GHz R across 0.2 ≤ z < 2.6). It stays open for directly measured rest-frame 5 GHz fluxes of radio-quiet quasars, for rest-frame 5 GHz at z ≥ 2.6, for the single small-N outlier bin z ∈ [0.8, 1.4), M_i ∈ [−26, −25), and for z < 0.2, z > 4 and dust-reddened or otherwise differently selected quasars.

### Earlier submissions this builds on

None

### Result

For 36,263 optically selected SDSS DR16Q BOSS/eBOSS quasars in 15 (z, M_i) bins (0.2 ≤ z < 3.4, −28 ≤ M_i < −22), LoTSS 144 MHz-based R (fixed α = −0.70) shows no statistically supported second maximum (non-parametric free-spline vs. unimodal-envelope 2ΔObj ≤ 2.05 in every bin), although a single Gaussian is strongly disfavoured (ΔBIC = 60.5 to 704.6); because spectral-index scatter smears a 5 GHz dip at 144 MHz (reducing D = 0.34 recovery above 2.05 from 30/32 to 8/32 in z 0.2–0.8, M_i −24 to −23), this 15-bin result is restricted to 144 MHz-based R. Rest-frame 5 GHz results are claimed only for the 8 core Joint 3-Band (LoTSS+FIRST+VLASS) bins (N = 24,217, 0.2 ≤ z < 2.6, assuming a population spectral-index prior below FIRST/VLASS limits): 7 of 8 bins (96.7% of quasars) give 2ΔObj ≤ 2.32, backed by spectral-index-scattered Joint 3-Band injection-recovery across all 7 non-outlier bins (recovering a D = 0.34 dip at log R = 1.00–1.25 above each bin's observed value in 93.8–100% and above 2.32 in 81.2–100%, remaining 95.8–100% above observed under prior misspecification), while the smallest bin (z 0.8–1.4, M_i −26 to −25, N = 807) remains an unresolved spline outlier (2ΔObj = 7.40, 0/64 unimodal null trials; dropping to 4.56 at ε_miss = 0; PAV p = 0.111 in HETDEX and p = 0.750 in the smaller N = 218 LoTSS DR2 patch). On pooled empirical composite 5 GHz point estimates (99.5% LoTSS-only at 0.5 ≤ log R < 1.0; PAV G^2 = 0.43, p = 0.778), forward simulations with full measurement noise and spectral-index scatter exclude the tested two-Gaussian shapes (valleys at log R = 1.27–1.50) for D ≤ 0.55 under both fiducial steep+flat and physically separated steep-SF/RL-mix priors (93.7–98.4% 95%-detection power; P[G^2 > obs] = 0.990–1.000 at D = 0.70 with 57–75% power) and D ≤ 0.40 under broader Gaussian σ_α = 0.35 scatter (valleys at log R = 1.10–1.22). In LoTSS 144 MHz additive host-SF + AGN fits across the 8 core bins, re-optimised unconstrained SF+BiAGN models achieve higher likelihood than SF+LN in all 8 bins and have two pure-AGN modes in 6 of 8 bins, but a second AGN mode is not required by BIC (ΔBIC = 5.3 to 16.6; likewise disfavoured in 7 of 8 core bins at ΔBIC = 5.6 to 15.7 on the Joint 3-Band 5 GHz kernel). Doppler beaming creates no second mode from a unimodal parent in 48 configurations, but compact-core beaming can erase an intrinsic dip.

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
