# [PC-12976] Solution: Parcel-model estimate of how non-orographic gravity-wave updrafts shift INP–homogeneous freezing competition, ice number and cirrus occurrence

### Problem

[PC-12976 · Non-orographic gravity-wave updrafts and the simulated heterogeneous–homogeneous freezing competition in cirrus](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12976)

### Which open part does this address?

It addresses, at parcel level, how non-orographic gravity-wave updrafts change the heterogeneous–homogeneous freezing partition, cirrus ice crystal number concentration, and wave-driven cirrus occurrence. The global INP–cirrus radiative forcing and interactive 3D global-model feedbacks (water-vapour redistribution, advected pre-existing ice, convective detrainment, cloud overlap, and radiative adjustments) remain open.

### Earlier submissions this builds on

None

### Result

In an offline Lagrangian parcel ensemble (11 spherical-area-weighted regimes, Beer et al. 2022/2024 INP modes, and Stratéole-2-constrained stochastic gravity-wave forcing), the **number-weighted global homogeneous freezing fraction** (the global share of ice crystals formed homogeneously) is already **0.956 (~0.96)** in the EMAC-like baseline—because the three orographic regimes (9.8% of global area) generate 98.9% of baseline global ice crystals—and increases modestly to **0.986–0.997 (~0.99)** with non-orographic waves at central amplitudes (0.965–0.997 across low–high amplitude bounds). The larger shift from **0.094 ± 0.001 to 0.373–0.780** (`KP19_mid` 0.373 ± 0.050, `OU30_mid` 0.521 ± 0.026, `Nfilt_mid` 0.562 ± 0.058, `FL21_mid` 0.657 ± 0.031, `Burst_mid` 0.692 ± 0.053, `KP19_2ta` 0.780 ± 0.088; 0.159–0.926 across low–high bounds) is an **area average of per-regime homogeneous fractions** whose baseline value comes entirely from the three orographic regimes (0.0938 over 9.8% of global area; 0.000 across all eight non-orographic regimes), reflecting the geographic expansion of homogeneous freezing across non-orographic regimes.

Across central wave models, global area-mean cirrus ice crystal number $N_i$ increases **7.7–26.3×**, from **43.4 L⁻¹** (pure-HOM twin 74.7 L⁻¹) to **334.0–1139.5 L⁻¹** (92.2–2323.6 L⁻¹ across low–high bounds), while the orographic share of global $N_i$ drops from **98.9% to 7.0–26.8%** and global INP crystal-number quenching relative to pure-HOM twins weakens from **−41.9% to −4.5% to −29.6%**. At matched $\sigma_w=20$ cm s⁻¹ and integral correlation time $\tau_{\rm int}\approx 150$ s (215 K), replacing Gaussian `OU30` with exponential-tailed Laplacians raises $f_{\rm hom}$ **2.4×** (0.404 to 0.951–0.966) and $N_i$ **13–17×** (15.3 to 200.8–260.2 L⁻¹), while wave-packet intermittency (`MarkovBurst`) reaches $f_{\rm hom}=0.890$ already at $\sigma_w=8$ cm s⁻¹. In the TTL (192 K, 100 hPa, $\sigma_w=12$ cm s⁻¹), Stratéole-2 waves flip `TTL_bg` from $f_{\rm hom}=0.000$ to 0.057–0.999 (`KP19` 0.958, `OU30` 0.992, `Burst` 0.999), yet tropical INPs (5.1 L⁻¹) still quench mean TTL $N_i$ by **7.1–93.8%** across wave models, and a 1000-member INP sweep transitions $f_{\rm hom}$ from 0.987 (5.1 L⁻¹) to 0.331 ± 0.218 (25.5 L⁻¹) and 0.000 (51.0 L⁻¹). In 4 h weak-lift runs ($w_{\rm bg}=0.2$ cm s⁻¹, $S_i(0)=1.10$), global area-weighted cirrus occurrence ($\text{IWC}_{\rm peak}>0.5$ mg kg⁻¹) roughly doubles (**2.22×** with INPs, **0.234 to 0.519**; **2.01×** pure HOM, **0.064 to 0.129**). Incorporating Beer et al. (2022) lognormal + phase-intermittent INP spatial heterogeneity in `SH_storm` (`KP19_mid`) shifts number-weighted $f_{\rm hom}$ from 0.000 to 0.930 ($N_i$: 0.1 to 39.9 L⁻¹) while event-mean $f_{\rm hom}$ remains 0.018; removing crystalline AmSu or using Beer et al.'s onset $f_{\rm act}$ raises global area-mean $f_{\rm hom}$ from 0.373 to 0.578–0.581 ($N_i$ to 419.2–431.0 L⁻¹).

All offline global INP–cirrus radiative-forcing estimates and forcing-sign statements have been withdrawn because neither Beer et al. (2024) `f_hom` lookup mappings nor the offline two-stream radiative transfer kernel reproduces Beer et al.'s constant-updraft Fig. 7 ERF benchmark; quantifying the global INP–cirrus radiative forcing remains open for interactive 3D global climate models.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
