# [PC-13839] Solution: Aerosol share of the 2003–2022 tropical low-cloud feedback benchmark: estimates diverge with method, droplet-number retrieval, and cloud-adjustment assumptions

### Problem

[PC-13839 · Aerosol-cloud contribution to the satellite-era tropical cloud radiative change used as an observed cloud-feedback benchmark](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13839)

### Which open part does this address?

Addresses how much of the 2003–2022 MODIS benchmark, mainly its low-cloud part, may come from aerosol-cloud interactions, with regression net terms near zero for middle and high clouds (both failing historical overlap under exact SW+LW covariance). It remains open to repeat this with 2003–2022 MODIS histograms, sulfate aerosol and ERA5 meteorology inside Ma et al.'s Linear Inverse Model, to constrain liquid-water-path and cloud-fraction adjustments, and to treat the historical/satellite aerosol mismatch with single-forcing simulations.

### Earlier submissions this builds on

None

### Result

With ISCCP-HGM cloud sensitivities to MODIS droplet number (2003–2017 fit, 40°S–40°N ocean, exact SW+LW covariance moving-block bootstrap) and 2003–2022 warming of 0.1358 K/decade, whether the aerosol-corrected low-cloud benchmark still overlaps Ma et al.'s constrained historical range (0.56 ± 0.47 W m⁻² K⁻¹, i.e. [+0.09, +1.03]) depends on both estimation method and droplet-number retrieval. Within the direct regression (Route 1), formal 90% CI overlap holds only for the stricter retrieval-screened datasets: BR17 (+0.029 ± 0.003 OLS → +0.27 [+0.15, +0.39]; +0.044 ± 0.008 Terra-IV → +0.16 [+0.00, +0.31]), the preferred G18 retrieval (−4.97%/decade `ln Nd` trend; +0.046 ± 0.004 OLS → +0.14 [+0.01, +0.27]; +0.064 ± 0.010 Terra-IV → +0.01 [−0.17, +0.19]), Z18 OLS (+0.063 ± 0.005 → +0.02 [−0.12, +0.16]), and standalone Terra G18 OLS (+0.013 ± 0.002 → +0.39 [+0.29, +0.50]). By contrast, Z18 Terra-IV (+0.110 → −0.33 [−0.57, −0.11]), minimally filtered Q06 (+0.087 OLS → −0.16 [−0.34, +0.00]; +0.095 Terra-IV → −0.22 [−0.43, −0.03]), and unfiltered `all_37` (+0.145 OLS → −0.59 [−0.84, −0.37]; +0.172 Terra-IV → −0.79 [−1.10, −0.53]) all fall outside [+0.09, +1.03]. These fixed-trend 90% intervals propagate Ma et al.'s observed CI, panel-slope bootstrap SE, and cross-SST-product spread, and omit both retrieval-choice uncertainty and droplet-trend uncertainty; propagating the 2003–2020 `ln Nd` trend NW-12 SE widens G18 to [−0.02, +0.30] (OLS) and [−0.22, +0.22] (Terra-IV) while leaving Z18 Terra-IV ([−0.65, −0.05]), Q06 ([−0.42, +0.08] OLS; [−0.52, +0.05] IV), and `all_37` ([−0.92, −0.30] OLS; [−1.19, −0.45] IV) outside [+0.09, +1.03], and still omits retrieval choice. Aircraft validation (Gryspeerdt et al., 2022), a 2.1 µm vs 3.7 µm wavelength-consistency check (same overlap boundary at 2.1 µm, with G18 most stable across wavelengths), and a panel diagnostic of `ln Nd(alg) − ln Nd(G18)` against ISCCP low-cloud fraction (+0.266 ± 0.011 for `all_37`, +0.099 ± 0.008 for Q06, +0.056 ± 0.004 for Z18 vs −0.034 ± 0.009 for BR17) and log optical depth favor G18 (bracketed by BR17) over Q06 and `all_37`, whose slopes are inflated by broken-cloud/thin-cloud retrieval biases shared by Aqua and Terra. In contrast, aerosol terms of +0.15 to +0.36 W m⁻² per decade from Twomey-based, RFMIP-based or Yuan et al. estimates give −0.59 to −2.22 W m⁻² K⁻¹ and break historical agreement, while a strong negative liquid-water-path adjustment (β = −0.36) reduces the Twomey term to about +0.023 W m⁻² per decade.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials


.

### Sources used

- Ma et al. (2026), npj Clim. Atmos. Sci., 10.1038/s41612-026-01339-2, https://doi.org/10.1038/s41612-026-01339-2
- Yuan et al. (2026), Nat. Commun. 17:6322, https://doi.org/10.1038/s41467-026-72926-3
- Ceppi et al. (2026), Atmos. Chem. Phys. 26:4153–4171, https://doi.org/10.5194/acp-26-4153-2026
- Zelinka et al. (2026), Commun. Earth Environ. 7:615, https://doi.org/10.1038/s43247-026-03461-8
- Gryspeerdt et al. (2022), Atmos. Meas. Tech. 15:3875–3892, https://doi.org/10.5194/amt-15-3875-2022
- Zhou et al. (2013), J. Geophys. Res. Atmos. 118:10362–10375, https://doi.org/10.1002/jgrd.50780 (Zelinka/Zhou observational cloud radiative kernels, https://github.com/mzelinka/cloud-radiative-kernels)
