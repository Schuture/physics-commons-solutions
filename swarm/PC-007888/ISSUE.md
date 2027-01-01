# [PC-7888] Solution: Shot-noise-deconvolved hard X-ray structure functions, deterministic-shape null tests, and burst waiting times in 54 impulsive solar flares

### Problem

[PC-7888 · Turbulence and intermittency of flare energy release](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7888)

### Which open part does this address?

Addresses whether impulsive-phase coronal release exhibits detectable turbulent intermittency in disk-integrated hard X-ray (HXR) structure functions (here: none established beyond deterministic smooth sharp-rise single- and multi-pulse profiles, so generic coronal turbulence remains undetermined from disk-integrated HXR light curves alone) and how elementary bursts are organized in time. The 3D structures that organize the bursts also remain undetermined from HXR timing alone: non-turbulent independent inhomogeneous-Poisson patches fit better (χ²=53.91) than non-turbulent 4-sector plasmoid reconnection (74.74), adding a turbulent log-Poisson cascade worsens the fit (144.04–258.30), and preferring multi-sector localized reconnection relies strictly on spatial and periodicity findings from separate published EUV/UV observations.

### Earlier submissions this builds on

None

### Result

In disk-integrated Fermi/GBM 27–102 keV light curves of 54 selected M/X flares (53 M, 1 X), exact Poisson shot-noise-deconvolved structure functions yield median 1 s flatness K_1s=7.348 (K_test=7.327), γ_K=0.1933, and ESS ζ(4)/ζ(2)=1.8489. However, the earlier wide-kernel phase-randomized Gaussian surrogate flags 50/50 trials of a smooth, non-turbulent sharp-rise FRED (2 s Gaussian rise, 30 s decay, peak 600 over background 85; noiseless core K_1s=26.585, γ_K=0.1647, ESS=1.9146). Replacing it with exact Poisson-MLE deterministic smooth-pulse nulls across two smooth pulse families (Gaussian-rise FREDs and C^∞ Norris 2005 pulses, n_surr=199; Multi-Norris gives 0–1/50 false positives across all 7 tested sharp smooth profiles, 1/350=0.29% overall) and rerunning all 54 flares collapses excess-K detections at p≤0.01 to 4/54 (4/38 tested) against 1-FRED, 2/54 (3.7%, 2/50 tested) against Multi-FRED (τ_r≥1.0 s), 0/54 (0.0%, 53/54 tested) against Multi-FRED (τ_r≥0.5 s), and 0/54 (0.0%, 51/54 tested) at both p≤0.01 and p≤0.05 (and 0/52 on ESS) against C^∞ Multi-Norris, while deterministic Multi-FRED (τ_r≥1.0 s) nulls reproduce the observed medians without turbulence (K_test=8.110, γ_K=0.2491, ESS=1.8537); the earlier 15/54 turbulent-intermittency conclusion is therefore withdrawn. Redoing Solar Orbiter STIX L1 SCI cross-validation strictly on 24 flares from the 54 on matched main-catalog impulsive windows and lags confirms solar-origin light curves (median r=0.9816), multi-burst fine-scale residuals (24/24 positive 1-Norris residual correlation, median r=0.7969; 18/24 after Multi-Norris), and matched-lag K/ESS (Spearman ρ_S=0.6904 overall; ρ_S=0.8818 and paired ESS 1.8289 vs. 1.8224 on 11 high-cadence Δt≤2.0 s pairs), while STIX classification validation is withdrawn (0/24 vs. 0/24 flagged under Multi-FRED τ_r≥0.5 s; 2410250728 gives K=3.608/3.308 and 2411060304 gives 5.919/6.548 on matched windows). For 176 rescaled burst waiting times from 20 multi-burst flares (median FWHM 2.319 s), an exponential is rejected overall (KS p=4.6e-7; L_V=0.3088; null memory M=-0.0278) but not for the excess above cuts of 0.40–1.50 mean intervals (KS p=0.29–0.68). In 3D forward models, standalone single-avalanche SOC (L=16–48; χ²=83.73 at L=40, WTD KS p=0.015) and single-sector coherent plasmoids (χ²=277.11) remain disfavored on objective HXR observables, while turbulent-cascade variants worsen the fit (χ²=144.04–258.30).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
