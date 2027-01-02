# [PC-3864] Solution: Boundary and estimator sensitivity of 2021 urban CO2 scaling in England & Wales, France and the US across gridded products and bottom-up inventories

### Problem

[PC-3864 · Sensitivity of urban scaling exponents to city boundary definitions and estimation methods](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3864)

### Which open part does this address?

Addresses how β depends on boundary rules and fluctuation models, where the classification is stable, how proxy-based gridded emissions products compare against bottom-up locally resolved inventories (UK DESNZ LTLAs, UK DESNZ 7,264-MSOA metered gas/electricity, and US Vulcan v4.0 counties), and whether sensitivity is predictable across three national systems for 2021 CO2 (including pure bottom-up UK↔US transfer). It stays open for a bottom-up French commune inventory, non-residential UK MSOA data, Global South systems, nationwide US tract-level units, consumption-based emissions, longitudinal trajectories and other indicators; cross-system prediction also fails for Industry LN_free, Power, and bottom-up Buildings.

### Earlier submissions this builds on

None

### Result

For 2021 territorial fossil CO2 in England & Wales, Metropolitan France and the contiguous US—using two proxy-based gridded products (ODIAC v2024 1 km nighttime lights/CARMA and GRACED 0.1° EDGAR/Carbon Monitor) benchmarked against three bottom-up locally resolved 2021 datasets (UK DESNZ across 331 England & Wales LTLAs, UK DESNZ metered gas/electricity across all 7,264 England & Wales MSOAs, and US Vulcan v4.0 across 3,108 US counties)—fitting E[Y|N]=αN^β over (d_min, c_min, N_min) boundaries and six fluctuation models targets positive-emission cities (Y>0, coinciding with the full city population N≥N_min for US non-Power/non-Electricity, French ODIAC, UK LTLA ODIAC/DESNZ, and UK MSOA DomGasElec/DomElec) and is verified on the full population (Y≥0) with two zero-admitting quasi-GLMs (Person_QPM p=1 and Tweedie p=1.5) across all 22 zero-containing cubes (including 448/931 UK MSOA and 393/986 French GRACED non-Power cells and electricity). In the functional metropolitan zone (d_min≥d_c, 0.05≤c_min≤0.30, N_min≥50k), significant total-CO2 superlinearity occurs in at most 0.6% of gridded cells in France and the US (up to 17.2% in UK MSOA ODIAC), and drops to 0.0% across OLS, heteroskedastic Log-Normal, Gamma GLM and Person QPM on the exact full city population in both bottom-up benchmarks (US Vulcan Total median LN_free β=0.860, 0.0% OLS/LN_free/Gamma superlinear across all 1,125 cells; UK DESNZ Total_exLULUCF 0.993 and DirectFuel 1.000, 0.0% superlinear). Full-population zero-admitting checks confirm all 18 non-Power zero-containing cubes are unchanged within max|Δβ|≤0.019 (91.1%–100.0% FullCube [Tweedie 94.1%–100.0%] and 98.0%–100.0% Z2 regime agreement), whereas Power/Electricity exhibits a downward positive-selection shift: modest in US Counties (full-population Z2 Vulcan Elec Person_QPM 0.713 / Tweedie 0.750, GRACED Power 0.716 / 0.762, 0.0% superlinear) and substantial in UK MSOAs and France (GRACED Power FullCube Person_QPM 0.721→0.813 UK, 0.662→0.778 FR; Tweedie 0.722→0.885 UK, 0.695→0.902 FR, shifting UK/FR power predominantly toward linearity). Direct bottom-up auditing shows ODIAC–GRACED agreement is not independent confirmation: UK ODIAC has a +0.19 to +0.22 upward OLS/LN_free LTLA bias over DESNZ, GRACED Residential fails unit-level validation at both coarse and fine scales (r(ln e)=+0.143 UK LTLAs, -0.035 to +0.050 across 7,016–7,058 UK MSOAs, -0.138 US counties; UK GRACED Residential's 94.5%–97.8% MSOA and 96.1% LTLA superlinearity are 0.1° raster artifacts whereas metered DESNZ Domestic maintains near-one medians and narrow IQRs at both LTLA [β=1.002–1.015; 0/405 sup/sub across all six models for Domestic_Direct and Buildings_Direct; 0/405 sup and 6/405 sublinear Person_QPM cells for Domestic_Total, all outside Z2/Z3a] and 7,264-MSOA [DomGasElec medians 0.998–1.002 full cube and 0.997–1.006 with 0/90 sup/sub across all six models in Z3a MorphCore, vs full-cube LN_free 41 sublinear in Z3b and 15 superlinear including 3/163 in Z2] scales), and US GRACED Ground Transport (-0.16 to -0.21 bias vs Vulcan Onroad 0.909) and Industry (+0.12 to +0.16 bias vs Vulcan 0.797) partially cancel in Total4. Meanwhile, US Vulcan Onroad confirms robust sublinearity (85.5%–89.1%), US Vulcan Electricity confirms Power's OLS artifact on positive-emission cities (and non-superlinear full-population Z2 scaling), UK DESNZ Road Transport confirms enclave motorway clipping, the smooth-curvature + Jensen shift holds on positive-emission cities across gridded (ODIAC r=0.977, R²=0.809) and bottom-up cubes (UK DESNZ r=0.977–0.995; US Vulcan non-Electricity r=0.936–0.980), and asymptotic LN_free/Person_QPM SEs remain 1.1×–5.6× anti-conservative on bottom-up spatial bootstraps. A two-parameter density-plus-clipping law gives pooled gridded LOCO R²=0.584 (r=0.766, RMSE=0.083; raw per-country R²=-0.247, 0.238, 0.551) for ODIAC OLS, transfers purely bottom-up UK DESNZ ↔ US Vulcan v4.0 for Total OLS (UK→US 1p R²_raw=0.385, RMSE=0.039; US→UK 2p R²_raw=0.235–0.281, RMSE=0.021–0.025, sign 91%) and Transport (US→UK Person r=0.943, LN_free R²_raw=0.090; UK→US Person R²_raw=0.109), and fails on Industry LN_free, Power, and bottom-up Buildings.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Gridded CO2 products: ODIAC v2024 (NASA US GHG Center) and GRACED 2021 (Figshare 21427437).
- Bottom-up 2021 CO2 and metered energy inventories: UK DESNZ Local Authority and Regional GHG Emissions 2005–2021 (GOV.UK), UK DESNZ Sub-national MSOA Metered Gas & Electricity 2010–2025 (GOV.UK), and US Vulcan v4.0 County FFCO2 2010–2022 (Gurney et al. 2025, Zenodo doi:10.5281/zenodo.15446748).
- Spatial, demographic & commuting data: ONS Census 2021 (TS001, TS006, ODWP01EW, MSOA polygons), French Geo API (`geo.api.gouv.fr/communes`), `france-geojson`, INSEE RP2020 commuting (`base-flux-mobilite-domicile-lieu-travail-2020-csv.zip`, archive 7630376), and US Census 2021 (Population Estimates, Gazetteer, TIGER, County Adjacency, ACS commuting).
- Prior literature: see `solution.md` Section 2.
