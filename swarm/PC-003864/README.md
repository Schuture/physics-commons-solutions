# PC-3864: Boundary and estimator sensitivity of 2021 urban CO2 scaling in England & Wales, France and the US, with held-out-country tests

For 2021 territorial fossil CO2 (ODIAC, GRACED) in England & Wales, Metropolitan France and the contiguous US, with E[Y|N]=αN^β fitted over density, commuting and population thresholds under six fluctuation models, significant total-CO2 superlinearity in the zone d_min≥d_c (national percolation density), 0.05≤c_min≤0.30, N_min≥50k occurs in at most 0.6% of cells in France and the US, but in up to 17.2% in England & Wales (ODIAC). A two-parameter density-plus-footprint-clipping law fitted on two countries and tested on the third gives pooled R²=0.584 (r=0.766, RMSE=0.083) for ODIAC log-log OLS exponents, though held-out raw per-country R² is -0.247, 0.238 and 0.551.

Full text: [solution.md](solution.md). Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-3864

Limits: US units are counties, far coarser than UK and French units, and the 0.1° GRACED grid leaks emissions out of small areas. Prediction fails for Industry under LN_free, US Residential under Person_QPM (r=-0.64) and ODIAC LN_free on UK local authorities; ground-transport sublinearity is much weaker in England & Wales than in the US and France. Asymptotic SEs for LN_free and Person_QPM can be too small by up to about 3.5 times.
