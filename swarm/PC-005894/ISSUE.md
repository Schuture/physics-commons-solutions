# [PC-5894] Solution: CMIP6 DAMIP estimate of the forced share of the historical shift toward Central-Pacific El Niño

### Problem

[PC-5894 · Attribution of the historical shift toward Central-Pacific El Niño events](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5894)

### Which open part does this address?

It addresses how much of the observed CP-versus-EP shift is human-forced versus internal, providing ocean-masked CMIP6 DAMIP estimates with explicit paired ALL−NAT uncertainty intervals and testing sensitivity to the equatorial zonal SST gradient bias. Direct CMIP6 point estimates favor internal variability (with wide 10-model uncertainty), while under linear extrapolation of CMIP6's own zonal-gradient coupling, an unmodeled forced strengthening of the observed equatorial zonal SST gradient (+0.219 °C, versus −0.027 °C for CMIP6 ALL−NAT) could explain most or all of the observed shift. Thus whether the observed gradient strengthening is forced or internal remains open, and no single forced fraction is established.

### Earlier submissions this builds on

None

### Result

In 10 matched, ocean-masked CMIP6 DAMIP models (native `fx/sftlf < 5%` across all 13 models; 1985–2019 minus 1950–1984, DJF, equal-model weighting), the paired forced (ALL−NAT) change in Central-Pacific event fraction averaged over five CP/EP definitions is +0.017 (95% model-bootstrap CI [−0.066, +0.104]; Student-t9 [−0.089, +0.122]) with tropical-mean-removed Relative SST (observed four-dataset mean +0.180, implying a ~9% point estimate with 95% bootstrap uncertainty −36% to +58%, and up to +83% on standardized Niño4/Niño3) and +0.052 to +0.061 (95% model-bootstrap CIs [+0.009, +0.098] to [+0.011, +0.115]) with box-wise detrending or 30-yr running climatology (observed +0.205 to +0.245, ~25–28% point estimate, 95% CI ~4–50%). Applying CMIP6's within-ensemble zonal-gradient coupling (β_WE = +0.506 to +0.697 K⁻¹; 5-definition mean +0.607 K⁻¹) in the conditional linear adjustment ALL−NAT + β_WE × (ΔG_obs − ΔG_ALL−NAT) shifts the implied forced change to +0.166 [+0.065, +0.245] (92% [36–136%] of the +0.180 observed 5-definition mean; +0.222 [+0.127, +0.307] or 100% of observed on Yeh/Kug std) if 100% of the observed +0.219 °C gradient strengthening were externally forced. A synthetic audit on 126 ocean-masked CMIP6 realizations shows that Gan et al. (2023)'s GMSST-regression estimator assigns 64.0% ± 4.6% (LOO 65.8% ± 4.4%) of internal zonal-gradient trends to external forcing in CMIP6 runs, demonstrating vulnerability to internal-trend leakage, though only 1 of the 126 runs reaches even half (+0.082 °C) of the observed +0.164 °C 1981–2017 gradient change and this does not prove Gan et al.'s observational estimate is confounded.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gan, R., Liu, Q., Huang, G., Hu, K., & Li, X., Greenhouse warming and internal variability increase extreme and central Pacific El Niño frequency since 1980, Nature Communications 14, 394 (2023), https://doi.org/10.1038/s41467-023-36053-7
- Eyring, V., Gillett, N. P., Achuta Rao, K. M., et al., Human Influence on the Climate System, IPCC AR6 WGI Chapter 3, Section 3.7.3 (2021), https://www.ipcc.ch/report/ar6/wg1/downloads/report/IPCC_AR6_WGI_Chapter03.pdf
- Jia, L., & Guo, Y., Increased Frequency of Central Pacific El Niño Events Since 2000 Caused by Frequent Anomalous Warm Zonal Advection, Atmosphere 16(6), 654 (2025), https://doi.org/10.3390/atmos16060654
- Freund, M. B., Brown, J. R., Marshall, A. G., et al., Interannual ENSO diversity, transitions, and projected changes in observations and climate models, Environmental Research Letters 19, 114005 (2024), https://doi.org/10.1088/1748-9326/ad78db
- Knebel, O., Felis, T., Kölling, M., Kench, P. S., & Eisenhauer, A., Western Pacific corals reveal Common Era changes in ENSO-diversity, thermal stress, and volcanic cooling, Communications Earth & Environment (2026), https://doi.org/10.1038/s43247-026-03981-3
