# [PC-1250] Solution: IGCC-2025 emulator estimate of aerosol forcing and post-net-zero warming: 1.5 °C crossing depends on metric, pathway, and GMST error covariance; full cessation rarely crosses 2 °C

### Problem

[PC-1250 · Aerosol forcing and the near-term temperature response at net-zero CO₂ emissions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1250)

### Which open part does this address?

Updates the aerosol ERF and post-net-zero / cessation warming estimates of Sherwood et al. (2022) and Dvorak et al. (2022) to IGCC 2025 observations and forcings in a FaIR v2.2.5-verified two-layer emulator using a documented observational + internal-variability GMST error covariance across historical warming windows, extends beyond abrupt full cessation to 13 explicit phase-out, SLCP-sequencing, and CMIP7 pathways, quantifies the ERF_aer–ECS/TCR variance-removal ceiling, and decomposes 1.5/2.0 °C crossings by metric (single-year peak vs. 20-year mean), already-above vs. newly crossing share, GMST error covariance, and 20- vs. 50-year horizon. Still open: an independent process-level constraint on aerosol–cloud forcing, and tests including non-constant SST pattern-effect feedback shifts, spatial aerosol efficacy, time-varying feedbacks, deeper ocean modes, and multi-model Earth system ensembles (which can widen the further-warming spread and 2 °C tail beyond this two-layer emulator).

### Earlier submissions this builds on

None

### Result

In a FaIR-equivalent emulator with a global-mean two-layer energy balance model, importance-sampled (N=200,000) against IGCC 2025 GMST, Earth energy uptake, CO2, and aerosol ERF priors (C2, ESS=1358) using a documented 3×3 GMST error covariance across the three 1850–1900-referenced windows (HadCRUT5.1.0.0 200-member observational ensemble + coverage + 40-model CMIP6 Cummins/FaIR 3-layer stochastic EBM internal variability; SDs [0.084, 0.090, 0.101] K, correlations [0.52, 0.45, 0.57]), 1750–2025 aerosol ERF is −0.952 W m⁻² (5–95%: −1.240 to −0.638; −0.960 [−1.328, −0.564] without aerosol priors; median −0.952 to −0.938 W m⁻² across all 8 documented GMST error covariances). In the modelled 2025 state (primary median 1.448 [1.294, 1.602] °C, boosted by +0.262 W m⁻² single-year solar+volcanic forcing vs. −0.098 W m⁻² in 1850–1900), 29.0% of the weighted ensemble is already above 1.5 °C (0.0% above 2 °C), spanning 26.2%–31.2% across documented decadal-IV covariances (HadCRUT5.1 or IGCC Table 5 multi-dataset observational covariance + CMIP6 EBM3 or Ribes MAR(2) MLE IV), 14.4%–20.0% under AR(1)-only IV omitting slow decadal persistence, and 12.7%–4.9% in fixed-marginal equicorrelation (ρ = 0.5–0.8) diagnostics (which compress inter-period difference SDs below CMIP6/MAR(2) IV). Ceasing all anthropogenic emissions in 2025 (P0) gives median peak further warming of +0.094 K (+0.009 to +0.217, width 0.208 K) under the post-2025 transition to cycle-mean natural forcing (−0.252 W m⁻² step drop), or +0.174 K (+0.058 to +0.318, width 0.260 K) holding 2025 solar+volcanic constant (+0.154 K [+0.048, +0.288] in an anthropogenic-only counterfactual with T_2025=1.287 °C, 0.63% already >1.5 °C). For those two natural-forcing baselines, primary forced P0 exceedance of 1.5 °C is 65.4% (36.4% newly crossing) and 82.4% (53.4% newly crossing) as a single-year peak, falling to 27.6% (9.5% newly crossing, 18.1% staying above, 10.9% cooling below) and 54.0% (27.8% newly crossing, 26.2% staying above, 2.8% cooling below) in the 2026–2045 (20-year) mean. Across documented GMST covariances, 2026–2045 mean P(>1.5 °C) spans 25.2%–27.7% (drop) and 52.3%–54.3% (hold-nat) with decadal IV, and 16.8%–19.2% / 43.9%–46.5% with AR(1)-only IV (18.0%–7.6% / 46.4%–36.0% for fixed-marginal ρ = 0.5–0.8, whose d_32 = 0.068–0.043 K falls below 30–39 of 40 CMIP6 models; 16–84% across the 40 individual CMIP6 IV models is 16.3%–34.0% / 44.3%–58.9%, exact 200-realization HadCRUT5.1 mixture agrees to ≤0.1 pp, and 5–6 contiguous post-1925/1950 windows shift ERF_aer to −0.87 W m⁻² and 20-yr mean to 15% / 38%), while the share newly crossing in the 2026–2045 mean remains tightly bounded across all 8 documented covariances at 8.7%–9.6% (drop) and 26.8%–31.0% (hold-nat) (anthropogenic-only: 31.5% peak, 9.3% 20-year mean [3.3%–9.4% across documented covariances]). Forced P0 exceedance of 2 °C is 0.05% and 0.54% (20-year mean 0.01% and 0.11%; ≤0.05% / ≤0.56% across all 8 documented covariances). If only CO2 and aerosols stop while CH4/N2O/other GHGs continue at 2024 levels (P3), forced exceedance of 2 °C is 13.5% and 32.0% within 20 years (2026–2045 mean: 5.6% and 17.6%), rising to 26.1% and 48.5% at the 50-year maximum (year 2075) of a still-rising curve (+0.024/+0.026 K/decade over yr 20–50). Compared with Sherwood et al. (2022; 15% >1.5 °C, 1–2% >2 °C for a 2020 stop; ~+0.1 °C peak, 90% range ~0 to ~0.5 °C) and Dvorak et al. (2022; 42% in 2021 rising to 50% by 2024 and 66% by 2029, 2% >2 °C, +0.22 °C peak), our higher 1.5 °C single-year probabilities reflect 4–5 extra years of warming plus elevated 2025 natural forcing (our own 2020 stop gives 21.0% >1.5 °C), while our narrower further-warming spread and lower 2 °C full-cessation tail reflect our tighter IGCC+GMST+OHC constraints (broadening two-layer pattern-effect efficacy ε/γ inside IGCC-2025 raises ECS to 3.15–3.16 K and weakens ERF_aer while keeping ΔT_peak width 0.20–0.30 K and P>2 °C ≤0.59%, whereas relaxing historical forcing/GMST/OHC constraints widens ΔT_peak to 0.42–0.67 K) and omitted non-constant feedback shifts.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Forster, P. M., Walsh, T., Smith, C., et al., Indicators of Global Climate Change 2025: annual update of key indicators of the state of the climate system and human influence, Earth Syst. Sci. Data 18, 3889 (2026), https://doi.org/10.5194/essd-18-3889-2026
- Morice, C. P., Kennedy, J. J., Rayner, N. A., et al., An updated assessment of near-surface temperature change from 1850: The HadCRUT5 data set, J. Geophys. Res. Atmos. 126, e2019JD032361 (2021), https://doi.org/10.1029/2019JD032361
- Cummins, D. P., Stephenson, D. B., and Stott, P. A., Optimal estimation of stochastic energy balance model parameters, J. Climate 33, 7909–7926 (2020), https://doi.org/10.1175/JCLI-D-19-0589.1
- Smith, C., Cummins, D. P., Fredriksen, H.-B., et al., fair-calibrate v1.4.1: calibration, constraining, and validation of the FaIR simple climate model for reliable future climate projections, Geosci. Model Dev. 17, 8569–8592 (2024), https://doi.org/10.5194/gmd-17-8569-2024
- Ribes, A., Qasmi, S., and Gillett, N. P., Making climate projections conditional on historical observations, Science Advances 7, eabc0671 (2021), https://doi.org/10.1126/sciadv.abc0671
- Sherwood, S. C., Sen Gupta, A., and Schwartz, S. E., Probability of committed warming exceeding 1.5 °C and 2.0 °C Paris targets, Environ. Res. Lett. 17, 064022 (2022), https://doi.org/10.1088/1748-9326/ac6ff6
- Dvorak, M. T., Armour, K. C., Frierson, D. M. W., Proistosescu, C., Baker, M. B., and Smith, C. J., Estimating the timing of geophysical commitment to 1.5 and 2.0 °C of global warming, Nature Climate Change 12, 547–552 (2022), https://doi.org/10.1038/s41558-022-01372-y
- Sherwood, S. C. and Forest, C. E., Opinion: Can uncertainty in climate sensitivity be narrowed further?, Atmos. Chem. Phys. 24, 2679–2686 (2024), https://doi.org/10.5194/acp-24-2679-2024
