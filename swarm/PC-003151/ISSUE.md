# [PC-3151] Solution: Separatrix-density degradation of H-mode confinement: matched DB5.2.3 pairs and an illustrative 1D pedestal-core model

### Problem

[PC-3151 · Physical origin of reduced machine-size scaling and separatrix-density degradation in global H-mode confinement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3151)

### Which open part does this address?

Addresses the separatrix-density trend in ITPA DB5.2.3 AUG, AUG-W, and JET-ILW H-mode data via exogenous covariate-matched within-device pairs and an illustrative 1D coupled pedestal-core model, alongside a statistical and scale-invariance analysis of the weaker `ITPA20-IL` size dependence on full `STD5`/`STD5-IL`. Still open are direct separatrix-density data across more than two machine sizes (needed to test whether omitting `n_e,sep` accounts for part of the weak multi-machine size exponent), low-`f_sep,GW` metal-wall data to test for a threshold on AUG-W and JET-ILW, first-principles 2D MHD stability, neutral-transport and gyrokinetic pedestal/core calculations (to distinguish MHD-stability degradation from pedestal gyrokinetic transport changes), and the JET-ILW wall offset.

### Earlier submissions this builds on

None

### Result

In different-shot, within-device ITPA DB5.2.3 pairs matched within 12% across seven exogenous engineering variables (`Delta ln f_sep,GW >= 0.25`), the overall slope `Delta ln H20 / Delta ln f_sep,GW` is negative on all three devices (two-way dyadic shot-bootstrap 95% CIs, `B = 2,000`): AUG `-0.098 [-0.144, -0.038]` (`N = 5,259`), AUG-W `-0.119 [-0.174, -0.076]` (`N = 3,393`), and JET-ILW `-0.093 [-0.155, -0.028]` (`N = 199`), with nearly identical slopes against `n_sepN = n_e,sep / n_bar` (`-0.097`, `-0.125`, `-0.104`). Splitting at `f_sep,GW = 0.10`, a high-minus-low slope difference is resolved only for AUG (`-0.271 [-0.399, -0.138]`: low `+0.061 [-0.021, +0.136]`, `N = 2,036`; high `-0.210 [-0.310, -0.121]`, `N = 1,017`; pure all-C AUG `-0.413 [-0.569, -0.264]`), whereas 95% CIs include zero for AUG-W (`-0.104 [-0.247, +0.204]`; low `-0.043 [-0.343, +0.070]`, `N = 37`; high `-0.147 [-0.229, -0.072]`, `N = 2,650`) and JET-ILW (`-0.065 [-0.233, +0.087]`; low `-0.032 [-0.142, +0.114]`, `N = 15`; high `-0.096 [-0.185, +0.016]`, `N = 88`); a continuous all-pairs curvature test (including straddling pairs) and strictly `TYPE-I` ELM pairs confirm concave steepening only for AUG (`b1 = -0.249 [-0.334, -0.162]`; Type-I `AUG-W` `b1 = +0.005`, `JET-ILW` `b1 = -0.008`). On the 1,645 rows with `NESEP > 0`, neither the major-radius exponent `alpha_R` nor its shift upon adding `ln(NESEP)` is robustly determined because `R` varies by `<1%` within each device and spans only two machine sizes (`alpha_R = 1.22 +/- 1.11` without `ln(NESEP)` and `2.87 +/- 1.10` with it when AUG-W and JET-ILW indicators are added; `7.38 +/- 0.90` and `7.52 +/- 0.85` with only a JET-ILW indicator); what remains robust under device indicators is `gamma_NESEP = -0.115 +/- 0.015`, the density-exponent flip (`alpha_n: -0.094 -> +0.138`), and reduced `alpha_I` (`1.517 -> 1.330`). An illustrative 1D EPED-like pedestal plus stiff-core model with phenomenological (not independently fixed) degradation parameters qualitatively reproduces negative matched-pair slopes and IMEP-like constant-`q` scaling (`W_th ~ R^2.691` at fixed `eta_sep = 0.25`), while scaling its outward-shift strength by `0.5x-1.5x` shifts the high-regime JET-ILW slope from `-0.062` to `-0.230` (vs `-0.096` observed). Comparison with Kotschenreuther et al. (`arXiv:2406.15693`) confirms strong `(alpha, n_sepN0)` explanatory power in all-C AUG (`R^2 = 0.755`) and extends it to DB5.2.3 JET-ILW (`R^2 = 0.661`, `r = -0.528`), while exogenous fixed-power matching complements their `alpha`-windowed analysis.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- M. G. Dunne et al., The role of the density profile in the ASDEX-Upgrade pedestal structure, Plasma Phys. Control. Fusion 59, 014017 (2017), https://doi.org/10.1088/0741-3335/59/1/014017
- G. Verdoolaege et al., The updated ITPA global H-mode confinement database: description and analysis, Nuclear Fusion 61, 076006 (2021), https://doi.org/10.1088/1741-4326/abdb91
- L. Frassinetti et al., Role of the separatrix density in the pedestal performance in deuterium low triangularity JET-ILW plasmas and comparison with JET-C, Nuclear Fusion 61, 126054 (2021), https://doi.org/10.1088/1741-4326/ac3363
- P. Manz, T. Eich, O. Grover, The power dependence of the maximum achievable H-mode and (disruptive) L-mode separatrix density in ASDEX Upgrade, Nuclear Fusion 63, 076026 (2023), https://doi.org/10.1088/1741-4326/acd9db
- M. Kotschenreuther, X. Liu, D. R. Hatch, S. M. Mahajan, The effect of separatrix density and PFC material on H-mode confinement in the ITPA global H-mode database, arXiv:2406.15693 (2024), https://arxiv.org/abs/2406.15693
- M. Yoshida, R. M. McDermott, C. Angioni, G. Verdoolaege et al., Transport and confinement physics: Chapter 2 of the special issue: on the path to tokamak burning plasma operation, Nuclear Fusion 65, 033001 (2025), https://doi.org/10.1088/1741-4326/ad8ced
- M. E. Fenstermacher et al., Progress in pedestal and edge physics: Chapter 3 of the special issue: on the path to tokamak burning plasma operation, Nuclear Fusion 65, 053001 (2025), https://doi.org/10.1088/1741-4326/adb1f3
- T. Luda, C. Angioni, F. Stefanelli, C. Bourdelle, D. Fajardo, M. Dunne, E. Fable, G. Tardini, Effect of the plasma size on pedestal and global confinement and prediction for ITER with IMEP, Nuclear Fusion 65, 072001 (2025), https://doi.org/10.1088/1741-4326/ade54f
- D. Silvagni et al., A predictive formula for the H-mode electron separatrix density: Bridging regression and physics-based models across C-Mod, AUG and JET tokamaks, arXiv:2601.23140 (2026), https://arxiv.org/abs/2601.23140
