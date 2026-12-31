# [PC-10782] Solution: Heinrich Stadial 1: 0/17 PMIP4 runs pass HS1 criteria under baseline meltwater bounds (1/17 if V(17–16 ka) ≤ 15 m); existing runs cannot localize the mismatch

### Problem

[PC-10782 · Reconciling Heinrich Stadial 1 overturning and Greenland cooling with reconstructed meltwater](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10782)

### Which open part does this address?

It evaluates how far the 17 published PMIP4 LDv1 transient simulations can address whether the HS1 mismatch lies in reconstructed meltwater history or model freshwater sensitivity. The diagnostic quantifies the joint budget–sensitivity gap and shows that simulated AMOC and Greenland responses vary with both imposed freshwater flux and model configuration, but that the PMIP4 LDv1 archive can neither robustly rank forcing versus model variance shares nor localize where the mismatch with meltwater reconstructions and paleoclimate proxies lies. No new transient simulation with proxy-compatible glacial initial conditions and sea-level-constrained, routed meltwater was run, so both parts of the problem remain open.

### Earlier submissions this builds on

None

### Result

In a re-analysis of 17 published PMIP4 LDv1 transient simulations (9 models; series digitized from Snoll et al. 2024 figures), 0/17 jointly meet baseline criteria of AMOC change ≤ −35%, Greenland ΔT in [−4.5, +0.5] °C, onset 16.8–18.5 ka BP, and North Atlantic meltwater volumes V(19–17 ka) ≤ 8 m, V(17–16 ka) ≤ 12 m, and V(19–15 ka) ≤ 32 m SLE (0/17 also under Lambeck et al. 2014 95% global ESL upper bounds: quadrature 5.7/11.4/29.3 m or linear-sum 6.6/13.1/30.3 m). However, the 0/17 count depends on the V(17–16 ka) bound: LOVECLIM passes AMOC (−73.2%), Greenland (−1.98 °C), onset (17.00 ka), V(19–17 ka) (0.2 m), and V(19–15 ka) (29.9 m), failing only V(17–16 ka) ≤ 12 m with 14.8 m, so relaxing V(17–16 ka) to 15 m gives 1/17 (all 9 uniform/routed runs remain 0/9). A linear regression on 17.5–15.0 ka forcing implies that −35%, −50%, and −65% AMOC weakening need means of 0.119, 0.163, and 0.208 Sv (single-simulation 95% prediction intervals 0.015–0.236, 0.062–0.291, and 0.106–0.349 Sv), exceeding Lambeck et al. (2014)'s matched 17.5–15.0 ka global ESL budget (0.103 ± 0.017 Sv, including 16–15 ka) by 1.2×, 1.6×, and 2.0× (0.90×, 1.24×, and 1.57× over 17–15 ka at 0.132 Sv) and exceeding total routed ICE-6G_C/GLAC-1D fluxes (0.050–0.063 Sv) by 2.6–4.2× at −50% to −65%. Variance decomposition cannot robustly rank forcing over model physics (removing HadCM3_TraCE reverses the multi-run n=12 Shapley split from 52.4% forcing vs. 24.2% model to 28.8% vs. 44.8%). While controlled within-model pairs (HadCM3B, UVic) and inter-model spreads in boundary-condition-harmonized routed groups show that simulated responses vary with both imposed flux and model configuration, existing PMIP4 LDv1 runs do not localize where the mismatch with reconstructions and proxies lies (0 runs sample 0.072–0.135 Sv; the four TraCE-like runs mix mean fluxes of 0.136–0.212 Sv, ice sheets, GHG histories, and LGM states; and the Greenland overshoots in HadCM3_TraCE [−7.71 °C] and iTraCE [−8.27 °C] occur only under above-reconstructed fluxes of 0.164–0.212 Sv). Moreover, LOVECLIM and TraCE-21ka meet the AMOC, Greenland, and onset criteria (failing only the meltwater bounds), and the fitted coupled-GCM Greenland relation (+1.93 + 0.658·ΔAMOC, R² = 0.954) remains within [−4.5, +0.5] °C for a −35% AMOC decline even from a 26 Sv glacial state (−4.06 °C), so existing runs do not rule out meltwater-only reconciliation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Snoll et al. (2024), Clim. Past 20, 789-815, https://doi.org/10.5194/cp-20-789-2024
- He & Clark (2022), TraCE-21K-II data, OSF, https://doi.org/10.17605/OSF.IO/NUQ2K
- Masoum et al. (2024), Geophys. Res. Lett. 51, e2023GL107310, https://doi.org/10.1029/2023GL107310
- Mikolajewicz et al. (2025), Clim. Past 21, 719-751, https://doi.org/10.5194/cp-21-719-2025
- Kindler et al. (2014), Clim. Past 10, 887, https://doi.org/10.5194/cp-10-887-2014
- Buizert et al. (2018), doi:10.1002/2017GL075601, https://doi.org/10.1002/2017GL075601
- McManus et al. (2004), doi:10.1038/nature02494, https://doi.org/10.1038/nature02494
- Ng et al. (2018), doi:10.1038/s41467-018-05312-3, https://doi.org/10.1038/s41467-018-05312-3
- Jena et al. (2026), Nat. Commun., doi:10.1038/s41467-026-73364-x, https://doi.org/10.1038/s41467-026-73364-x
- Endres et al. (2026), Clim. Past 22, 797-824, https://cp.copernicus.org/articles/22/797/2026/
- Lambeck et al. (2014), PNAS, doi:10.1073/pnas.1411762111, https://doi.org/10.1073/pnas.1411762111
- Spratt & Lisiecki (2016), Clim. Past 12, 1079-1092, https://doi.org/10.5194/cp-12-1079-2016
- Sun et al. (2026), North Pacific meltwater weakens the Atlantic Meridional Overturning Circulation and preconditions Heinrich Stadial 1, Nat. Commun. 17, 75199, https://doi.org/10.1038/s41467-026-75199-y
