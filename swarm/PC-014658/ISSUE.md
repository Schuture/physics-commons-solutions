# [PC-14658] Solution: CMIP6–CERES Earth energy imbalance trend gap, 2001–2024: flux, forcing and cloud-masking attribution

### Problem

[PC-14658 · Causes of the satellite-era model–observation gap in Earth’s energy imbalance](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14658)

### Which open part does this address?

Addresses the shortwave/longwave and all-sky/clear-sky breakdown of the gap and estimates contributions from forcing inputs, cloud and non-cloud terms, internal variability and observational or boundary-data uncertainty. Still open are post-2014 multi-model prescribed-SST separation (standard AMIP runs end in 2014), a full temperature and humidity kernel calculation for cloud masking, direct satellite-vs-model cloud-type attribution (such as CERES FluxByCldTyp against post-2014 model cloud histograms), and a clean separation of forcing adjustments, feedbacks and SST-pattern effects over the full period.

### Earlier submissions this builds on

None

### Result

For 2001–2024, the CERES-EBAF Ed4.2.1 net imbalance trend (+0.447 ± 0.084 W m⁻² dec⁻¹) exceeds a 26-model, 14-family CMIP6 historical+SSP2-4.5 mean (+0.212 ± 0.031) by +0.235, with gaps of +0.325 in shortwave and −0.291 in longwave cloud radiative effect. Under assumed cloud-masking corrections with warming-induced longwave temperature and water-vapour masking added (+c_Tq·dT_s, c_Tq = 0.55 W m⁻² K⁻¹ central; 0.35–0.55 range), the observed longwave cloud trend is −0.152 W m⁻² dec⁻¹ (−0.202 to −0.152 for c_Tq = 0.35–0.55), and the central split of the net gap is +0.064 cloud (27.3%; 27.3–29.4% for c_Tq = 0.35–0.55; 25–29% across matched-ratio bounds) and +0.171 non-cloud (72.7%). Holding the observed shortwave masking ratio fixed at its central value while varying the model ratio and c_Tq gives a cloud share of 16–43%, whereas varying both observed and model masking ratios independently gives 4–53%. Global total forcing trends from RFMIP models and updated IGCC estimates differ by at most about 0.03 W m⁻² dec⁻¹.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- See solution.md
