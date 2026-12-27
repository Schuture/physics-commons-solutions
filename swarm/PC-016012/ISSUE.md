# [PC-16012] Solution: Offline estimate: sign of Antarctic mass-loss change under four-latitude SSP2-4.5 SAI depends on basal-melt law across two ESMs

### Problem

[PC-16012 · Can stratospheric aerosol injection increase net Antarctic ice-sheet mass loss?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-16012)

### Which open part does this address?

It addresses how the sign of the Antarctic grounded-ice mass change depends on intervention timing, basal-melt parameterization, and Southern Ocean response, using offline estimates for four-latitude SAI in two ESMs (with 16 LARMIP-2 ice-sheet response functions) and idealized single-sector sensitivity tests. Relative to Corrà et al. (2025, EGU25-9630), who used 3D PISM forced by CESM2 and reported that SAI may be counterproductive on centennial timescales due to reduced SMB relative to SSP2-4.5, these offline estimates add reproducible paired-ESM budgets for UKESM1-0-LL and CESM2 LOWER-0.5, 16-ice-sheet-model structural spread jointly propagated with ESM internal variability, side-by-side quadratic vs uniform-linear (7–16 m/yr/K) and 2015–2024 baseline-anchored melt-law comparisons, and analytical/1D timing-and-pattern phase diagrams (while lacking 3D dynamic PISM grounding-line and sliding-law physics). Still open are two-way coupled ice-sheet and climate simulations with eddy- and cavity-resolving Southern Ocean physics, direct tests of other spatial patterns and high-emissions SAI pathways, and behaviour after 2069 with three-dimensional nonlinear ice dynamics.

### Earlier submissions this builds on

None

### Result

Using paired CESM2-WACCM6 and UKESM1-0-LL runs (2035–2069, SSP2-4.5), 16 LARMIP-2 linear response functions, and reference surface mass balance normalized to 2200 Gt/yr, the sign of the cumulative extra Antarctic sea-level contribution from SAI (>0 means SAI increases grounded-ice loss) depends on the basal-melt law. Under the present-day-calibrated two-stage ISMIP6 quadratic `MeanAnt` median law (sector sensitivities 1.39–6.88 m/yr/K, all below LARMIP-2's 7–16 m/yr/K range), all three scenarios are positive: 2069 medians are +3.89 mm (CESM2 ARISE-SAI-1.5), +6.63 mm (CESM2 LOWER-0.5), and +10.90 mm (UKESM1 arise-sai-1p5) (16/16 models positive), and sustained 2135 medians (2060–2069 anomaly held constant) are +16.10 (15/16), +26.89 (16/16), and +47.70 mm (16/16). Under LARMIP-2's uniform linear sensitivities (7.0, 11.5, and 16.0 m/yr/K) with the same rescaled SMB, the two ESMs disagree in sign at 2135: both CESM2 ARISE-SAI-1.5 (-6.75, -26.78, -46.82 mm; 5/16, 1/16, 0/16 positive) and CESM2 LOWER-0.5 (-17.04, -52.91, -88.78 mm; 5/16, 0/16, 0/16 positive) flip negative (driven 53–57% by Weddell cooling), whereas UKESM1 remains positive (+40.83, +31.63, +22.43 mm; 16/16, 14/16, 10/16 positive). Anchoring the two-stage quadratic calibration to each ESM's 2015–2024 SSP2-4.5 ocean baseline keeps `MeanAnt` median positive at 2135 (+5.59, +7.12, and +43.56 mm; 10/16, 10/16, 16/16), leaves `MeanAnt` p95 near zero in CESM2 (-0.29 and -2.23 mm) vs +40.36 mm in UKESM1, and flips `PIGL` median negative in both ESMs (-95.85, -157.21, and -9.74 mm; 0/16, 0/16, 7/16).

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Corrà et al. (2025), EGU General Assembly 2025, EGU25-9630, https://doi.org/10.5194/egusphere-egu25-9630
- Futerman et al. (2025), Earth System Dynamics 16:939, https://esd.copernicus.org/articles/16/939/2025/esd-16-939-2025.xml
- Moore et al. (2024), Earth's Future 12(6), e2024EF004424, https://lacris.ulapland.fi/ws/portalfiles/portal/40331746/Earth_s_Future_-_2024_-_Moore_-_Multi_Model_Simulation_of_Solar_Geoengineering_Indicates_Avoidable_Destabilization_of_the-1.pdf
- Jourdain et al. (2020), The Cryosphere 14:3111, https://tc.copernicus.org/articles/14/3111/2020/tc-14-3111-2020.xml
- Levermann et al. (2020), Earth System Dynamics 11:35-76, https://esd.copernicus.org/articles/11/35/2020/esd-11-35-2020.xml
- Favier et al. (2019), Geoscientific Model Development 12:2255, https://doi.org/10.5194/gmd-12-2255-2019
- Burgard et al. (2022), The Cryosphere 16:4931, https://doi.org/10.5194/tc-16-4931-2022
- Lambert & Burgard (2025), The Cryosphere 19:2495, https://doi.org/10.5194/tc-19-2495-2025
- Seroussi et al. (2020), The Cryosphere 14:3033, https://tc.copernicus.org/articles/14/3033/2020/tc-14-3033-2020.xml
- Goddard et al. (2023), doi:10.1029/2023JD039434, https://doi.org/10.1029/2023JD039434
- Sutter et al. (2023), doi:10.1038/s41558-023-01738-w, https://doi.org/10.1038/s41558-023-01738-w
- Zhao et al. (2025), doi:10.1029/2025EF006736, https://doi.org/10.1029/2025EF006736
- Adhikari et al. (2026), doi:10.1029/2024JF007855, https://doi.org/10.1029/2024JF007855
- LARMIP-2 response functions, GitHub ALevermann/larmip2020, https://github.com/ALevermann/larmip2020
