# Data Provenance

- File: `radiation_N2_CO2_Sun.h5` (1,736,064 bytes)
- Source repository: `BlueMarbleSpace/hextor` (`model/radiation/radiation_N2_CO2_Sun.h5`)
- Git commit: `aec7252ed90f4f96ae86b43fba41aaa1b989aad8`
- License: MIT License (copied in `HEXtor_MIT_LICENSE.txt`, copyright 2020 Blue Marble Space)
- SHA-256: `ec85833df1bc1cdecab52e78c73900bb9eacafe039458efdbf7171a81425e623`
- Description: Precomputed 1D radiative-convective lookup table (legacy v1 1-bar-N2 + variable pCO2 table, CLIMA/Kopparapu-Haqq-Misra lineage) for a solar spectrum, saturated troposphere (RH = 1.0, moist adiabat), spanning:
  - `p_dry = 1.0 + pCO2` in `[1.0, 11.0]` bar (`pCO2` in `[9.995e-5, 10.0]` bar, 91 unique levels; includes pressure broadening, CO2-CO2 and H2O continuum/CIA, Rayleigh scattering, and CO2 near-IR absorption).
  - Surface temperature `T_s` in `[190, 370]` K (19 levels, 10 K spacing).
  - Solar zenith angle `z` in `{0, 30, 60, 90}` deg.
  - Broadband surface albedo `a_s` in `{0.2, 0.4, 0.6, 0.8, 1.0}`.
  - Missing sentinel `-1` occurs only in the CO2-condensing corner (`pCO2 >= 0.70` bar, `T_s <= 230` K); filled in `snowball_model.py` by power-law extrapolation in `T_s` matching `model/radiation/radiation.f90`.
  - OLR is stored in `-mW m^-2` and converted to positive `W m^-2` via `-val / 1000.0`.
