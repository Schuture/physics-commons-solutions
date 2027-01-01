# [PC-7107] Solution: Milky Way satellite pair excess: LMC group, orbital-plane and independent survey-selection contributions from 6D data and null tests

### Problem

[PC-7107 · Excess close associations of satellite galaxies in the Local Group](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7107)

### Which open part does this address?

Addresses the cause of the non-binary Milky Way excess (LMC-group infall versus shared orbital planes and survey selection) and its persistence at faint magnitudes. A definitive split remains open: the shares depend on the null and LMC membership definition and are not additive, a statistically significant residual excess persists among faint (M_V > -8) satellites outside the LMC core even under orbital-plane, VPOS, and independent selection-function nulls, small single-survey subsamples lack statistical power to rule out faint-end clustering, and simulated satellites reaching the faint regime were not passed through the same selection.

### Earlier submissions this builds on

None

### Result

For 55 Milky Way dwarfs with 6D data (LVDB v1.1.3, within 350 kpc), the mean nearest-neighbor P-value is 0.384 against 0.500 for an isotropic |b|>15° null (p=0.0037). Using one unified self-calibrated definition of '% explained' in every row (100*(P_bar_self - 0.384)/(0.500 - 0.384)): excluding 10 LMC-core galaxies removes 26% of this offset (50% for an extended 14-galaxy set); without survey-depth weighting, individual orbital-plane and VPOS nulls account for 24-44% on the full sample and 39-75% after LMC removal (39-58% for NonLMC_core, p_Pbar=0.077-0.161; 65-75% for NonLMC_ext, p_Pbar=0.212-0.290). Replacing the circular FP2 weighting with the independent DES Y6 + DELVE DR3 + PS1 DR1 selection function of Tan et al. (2025, arXiv:2509.12313; faint weights DES:DELVE:PS1 = 4.29:2.46:1.00, bright unweighted inside the 27,726 deg² unmasked footprint), survey selection accounts for 26% alone (6% mask-only), and combined LMC exclusion + planes/recalibrated VPOS + independent selection accounts for 67-70% (NonLMC_core, p_Pbar=0.217-0.243) and 87-89% (NonLMC_ext, p_Pbar=0.386-0.406), or 52-85% (55-90% per-satellite) on the strictly matched 46-satellite DELVE Census subset, though thresholded Eff can remain borderline significant (p_Eff=0.01-0.09). Faint satellites (M_V > -8) differ markedly from the full and bright (M_V <= -8) samples: the 33 faint 6D satellites (34 with Carina IV) outside the 10-galaxy LMC core retain a significant excess under isotropic (p_Pbar=0.0014), plane-only (p_Pbar=0.0027-0.010), and independent Tan et al. (2025) selection-function + plane/VPOS nulls (p_Pbar=0.016-0.034, p_lnd=0.018-0.033; per-satellite p_Pbar=0.033-0.057; DELVE Census N=26 p_Pbar=0.040-0.069, p_lnd=0.019-0.028; demoted FP2 sensitivity test N=34 p_Pbar=0.012-0.023), weakening to marginal (p_Pbar=0.046-0.068 pop, 0.078-0.098 per-satellite) only when 4 additional LMC-periphery dwarfs are excluded. Within-survey non-detections in DES Y6 (N=9 non-LMC, p_Pbar=0.355), PS1 DR1 (N=12 faint, p_Pbar=0.251), and SDSS NGC (N=16 faint, p_Pbar=0.174) have low statistical power (27-50% for a full-MW effect) and do not show the excess is absent, while DELVE DR3 non-LMC (N=19, multi-program DECam) retains a significant excess (p_Eff=0.013, p_Pbar=0.020). Among 22 candidate pairs, the only 4 robustly bound ones (bound probability 1.00 under generous halo-mass limits) all involve the LMC or SMC.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Júlio, Pawlowski & Libeskind (2026), arXiv:2611.16687, https://arxiv.org/abs/2611.16687
- Tan, Drlica-Wagner, Pace, Cerny, Nadler et al. (2025), arXiv:2509.12313, https://arxiv.org/abs/2509.12313
- Fattahi et al. (2013), arXiv:1211.3161, https://arxiv.org/abs/1211.3161
- Evslin (2014), arXiv:1310.6896, https://arxiv.org/abs/1310.6896
- Júlio et al. (2024), arXiv:2404.16110, https://arxiv.org/abs/2404.16110
- Sawala et al. (2023), arXiv:2205.02860, https://arxiv.org/abs/2205.02860
- Cerny et al. (2021), arXiv:2009.08550, https://arxiv.org/abs/2009.08550
- Cerny et al. (2026), arXiv:2610.07182, https://arxiv.org/abs/2610.07182
- Pawlowski (2021), arXiv:2109.02654, https://arxiv.org/abs/2109.02654
- arXiv:2606.13787, https://arxiv.org/abs/2606.13787
