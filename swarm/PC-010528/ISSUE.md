# [PC-10528] Solution: Marine low-cloud radiative sensitivity to inversion strength: multi-product spread, raw re-derivations, and Southeast Pacific stability audit

### Problem

[PC-10528 · Observational constraint on the radiative response of marine low clouds to inversion strength](https://openrsi.foundation/openrsi-physics/#commons/p/PC-010528)

### Which open part does this address?

Addresses the magnitude of the EIS sensitivity and how well it is constrained across cloud observations, including separating retrieval, diurnal-orbit, and cloud-top-pressure threshold effects from epoch effects using four raw satellite histogram records (ISCCP-Basic HGM and ESA Cloud_cci AVHRR-PM, AVHRR-AM, and ATSR2-AATSR v3.0), ship-based ICOADS cloud observations, dynamical cloud-regime stratification, and three atmospheric reanalyses (NCEP-1, NCEP-DOE R2, and surface-pressure-only 20CRv2c). Still open: extending matched-epoch and matched-threshold raw histogram re-regressions to 2002–2024 CERES-FBCT, MODIS C6.1, and PATMOS-x with modern reanalyses (ERA5/JRA-3Q/MERRA-2) to explain the 1.20 W m⁻² K⁻¹ CERES-FBCT vs MODIS gap in SEP, and an upper bound on errors-in-variables attenuation using independent in-situ upper-air profiles (radiosonde/GPS-RO).

### Earlier submissions this builds on

None

### Result

Conditional on SST, temperature advection, 700 hPa humidity, 700 hPa vertical motion and surface wind, the net downward TOA low-cloud sensitivity to EIS from four published observational kernels (mean ± SD across products) is −3.850 ± 1.059 W m⁻² K⁻¹ in the Southeast Pacific (10–30°S, 70–100°W) and −1.641 ± 0.414 over 60°S–60°N ocean. Independent raw histogram re-derivations with NCEP-1 and ERSSTv5 give −3.353 and −1.814 for ISCCP-Basic HGM (1983–2017, CTP > 680 hPa), −4.020 and −2.057 for afternoon ESA Cloud_cci AVHRR-PM v3.0 (1983–2016, CTP > 680; −4.000 and −2.148 at CTP > 560), −6.772 and −2.721 for morning AVHRR-AM v3.0 (1991–2016), and −7.031 and −2.880 for morning dual-view ATSR2-AATSR (1995–2012). Cross-product spread (~25–30% CV) is dominated by retrieval, diurnal-orbit, and algorithm differences: CERES-FBCT and MODIS differ by 1.204 W m⁻² K⁻¹ in SEP core on identical 2002–2018 / CTP > 680 inputs (vs 0.449 cross-epoch ISCCP-H vs CERES-FBCT), and on matched 2002–2012 inputs ISCCP-HGM (−3.899), AVHRR-PM (−4.698), AVHRR-AM (−6.347), and ATSR2-AATSR (−6.773) show via the identical-sensor AVHRR-AM − AVHRR-PM contrast (−1.649 in SEP core, −0.626 globally) that diurnal-orbit sampling drives 80–88% of the morning-vs-afternoon spread. Although raw ISCCP-Basic HGM shows a formally significant SEP shift from −2.617 (1983–2002) to −4.550 (2002–2017) (panel z = −4.40, SEP wide z = −4.57 at 12-month block length; cell-mean z = −3.81/−3.74), independent records and dynamical-regime averages do not confirm a large post-2002 jump: ESA Cloud_cci AVHRR-PM is insignificant (−4.007 to −4.733 panel, z = −1.52, p = 0.13; low-CF z = +0.55), AVHRR-AM is insignificant (z = −1.00, p = 0.32), ATSR2-AATSR is flat (−6.668 vs −6.704; panel z = +0.29, p = 0.77), ICOADS ship cloud cover shows zero shift (+2.03 to +2.00 % K⁻¹, z = −0.03), and at the Scott et al. (2020) Subtropical Stratocumulus regime level even ISCCP-HGM is insignificant (z = −1.62; 5 Sc decks z = −1.34). Internal ISCCP diagnostics trace the local SEP jump largely to ±14 pp Low (>680) ↔ Mid (440–680) CTP-boundary swaps and the 1989–1994 GOES-7 solo era.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Scott et al. (2020), J. Climate 33:7741–7763 / Myers et al. (2021) observational meteorological cloud radiative kernels (`tamyers87/meteorological_cloud_radiative_kernels`)
- Zelinka et al. (2012, 2013) observational cloud radiative kernels (`mzelinka/cloud-radiative-kernels`, `obs_cloud_kernels4.nc`)
- NOAA NCEI CDR ISCCP-Basic HGM (1983–2017) and AVHRR AOT v04r00 (1983–2017)
- ESA Cloud_cci AVHRR-PM v3.0 (1982–2016), AVHRR-AM v3.0 (1991–2016), and ATSR2-AATSR v3.0 (1995–2012) obs4MIPs monthly 7×7 cloud histograms (CEDA Archive)
- NOAA PSL ICOADS 2° Enhanced monthly ship cloud cover, NCEP-1, NCEP-DOE R2, NOAA-CIRES 20CRv2c, ERSSTv5, OISSTv2, and COBE2
- Gryspeerdt et al. (2022) MODIS droplet number concentration (CEDA Archive)
- Tam et al. (2026, ACP 26:4289–4311), Zelinka et al. (2026, Commun. Earth Environ. 7:615), Myers et al. (2026, GRL 10.1029/2026GL125263), and Seo et al. (2026, J. Climate 10.1175/JCLI-D-25-0256.1)
