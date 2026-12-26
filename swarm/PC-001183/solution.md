# Effect of Evolving Ice-Nucleating Particles on Shallow Marine Cloud Feedback in Cold-Air Outbreaks (PC-001183)

*(Proposed verdict: `partial` — quantifies interactive-minus-prescribed INP shortwave feedback `Λ_INP` in a converged, observationally constrained Lagrangian 1D turbulent mixed-phase CAO column coupled to Delta-Eddington SW RT and PC-000833 INP spectra; does not run an interactive 3D LES or GCM.)*

## Summary Claim

We define:

$$\Lambda_{\mathrm{INP}} = \frac{\left(F_{\mathrm{warm}} - F_{\mathrm{present}}\right)_{\mathrm{interactive}} - \left(F_{\mathrm{warm}} - F_{\mathrm{present}}\right)_{\mathrm{prescribed}}}{\Delta T}\quad [\mathrm{W\,m^{-2}\,K^{-1}}]$$

where `F` is the top-of-atmosphere shortwave cloud radiative effect (`SW_net,all − SW_net,clear ≤ 0`) averaged over steps passing a fixed marine cold-air outbreak (CAO) selection rule `M = θ_SST − θ_850hPa > M_crit` (base `M_crit = 4.0 K`, swept `0–8 K`), and `ΔT` is the global-mean surface temperature increase (regional Arctic amplification `AA = 2.0`, swept `1.0–3.0`).

Using a mass-conserving (`rel_err ≤ 1.45×10⁻¹⁴`; base `2.85×10⁻¹⁶`), 16-bin ice-microphysics Lagrangian column (`nz = 160`, `Δz = 31.25 m`, `dt = 15 s`, `n_Tact = 30`) forced by **COMBLE-MIP V2.4 (12–13 March 2020) Norwegian/Barents Sea CAO** and constrained by PC-000833 species-resolved INP spectra (`Arctic_Coastal_MAM` steep K-feldspar-dominated, `Arctic_Ocean_PS106_MJJ` shallow `SoilOrg`-bearing, and `Antarctic_NM_ALL`), MAC-LWP (`47.2 g m⁻²` median), ATMS/Gong IWP (`166–262 g m⁻²`), MODIS (`CTT −25.6 to −21.0 °C`), and COMBLE-MIP (`FixN: N_i = 25 L⁻¹`, baseline `f_sip = 80` yielding `LWP₀ = 58.4 g m⁻²`, `IWP₀ = 116.0 g m⁻²`, `CTT = −25.9 °C`, `N_i,max = 31.5 L⁻¹`):

1. **Headline conditional during-CAO feedback (sunlit spring/autumn mean `μ₀ = 0.25`, `SW_down = 340 W m⁻²`, overcast `CC = 1`, `CENT` warming INP scaling):**
   - **Cold Arctic COMBLE CAO (`Arctic_Coastal_MAM`, `CTT₀ = −25.9 °C`):**
     - `ΔT = +1 K`: **`Λ_INP = +5.422 W m⁻² K⁻¹`** (`LOW +2.308`, `HIGH +9.931`), vs. prescribed cloud-phase feedback `−24.04 W m⁻² K⁻¹`.
     - `ΔT = +2 K` *(primary benchmark)*: **`Λ_INP = +3.038 W m⁻² K⁻¹`** (`LOW +1.256`, `HIGH +5.595`), offsetting **14.3%** of the prescribed cloud-phase feedback (`−21.30 W m⁻² K⁻¹`; interactive `−18.27 W m⁻² K⁻¹`).
     - `ΔT = +4 K`: **`Λ_INP = +0.467 W m⁻² K⁻¹`** (`LOW +0.157`, `HIGH +1.146`), vs. prescribed `−13.41 W m⁻² K⁻¹`.
   - **Strong nonlinearity in `ΔT`:** Positive `Λ_INP` peaks at small-to-moderate warming (`+1 to +2 K`, while `CTT` sits inside the steep `−26 to −20 °C` nucleation window) and collapses ~6.5× at `+4 K` (`+8 K` Arctic) as both prescribed and interactive clouds pass into the optically saturated liquid regime (`LWP = 349.9` vs. `336.4 g m⁻²`).
   - **INP-slope effect (testing Murray et al. 2021, ACP 21:665):** Switching from steep K-feldspar-dominated `Arctic_Coastal_MAM` to shallow `SoilOrg`-bearing `Arctic_Ocean_PS106_MJJ` (constrained down to −28 °C) weakens `Λ_INP` by **28% at `+1 K`** (`+3.885` vs. `+5.422`) and **24% at `+2 K`** (`+2.301` vs. `+3.038`), and stays close at `+4 K` (`+0.443` vs. `+0.467`, `dLWP/K = −4.23` vs. `−3.39`).
   - **Warm / low-INP CAO regimes (`ΔT = +2 K`, `CENT`):** `Mod_Mixed` (`+6 K`, `CTT₀ = −20.0 °C`): **`+0.073`** (`[+0.026, +0.154]`); `Warm_Oct` (`+12 K`, `CTT₀ = −14.0 °C`): **`+0.006`** (`[+0.002, +0.013]`); `SouthOcean` (`Neumayer III` ultra-low INPs, `CTT₀ = −26.1 °C`): **`+0.012`** (`[+0.004, +0.024]`).
2. **Exact pathway decomposition (primary-ice optical vs. LWP):**
   Step-by-step time-averaged Delta-Eddington evaluations satisfy `exact_ts_LWP + exact_ts_ice_optical + exact_ts_cross == Λ_INP` identically to `0.0000 W m⁻² K⁻¹` (note: because `f_cao` shifts by 1 step between present `0.8595` and warmed `0.8512`, `F_pi` is evaluated on `mask_wi`). For `COMBLE_MAM_dT2K [CENT]`:
   - **Total `Λ_INP`:** **`+3.038 W m⁻² K⁻¹`** (`dLWP = −14.49 g m⁻² K⁻¹`, `dIWP = +4.12 g m⁻² K⁻¹`, `Δf_liq = −0.0263 K⁻¹`, `ΔImm = +4.71% K⁻¹`).
   - **LWP-depletion pathway (WBF glaciation + riming + snow fallout):** **`+3.167 W m⁻² K⁻¹`** (dominant positive offset).
   - **Direct ice-optical pathway (fixed LWP, higher IWP):** **`−0.524 W m⁻² K⁻¹`** (opposite sign — brightening — overwhelmed **6×** by LWP loss).
   - **Nonlinear optical cross-term:** **`+0.394 W m⁻² K⁻¹`**.
   *(Offline mean-`(τ_l, τ_i)` evaluation gives only `+1.877` due to Jensen's inequality along the evolving trajectory.)*
3. **Mechanism isolation (`COMBLE_MAM_dT2K`):** High-latitude dust exposure (`HLD_only_CENT`: **`+2.944 W m⁻² K⁻¹`, 97%**) overwhelmingly dominates over sea spray (`SSA_only_CENT`: **`+0.084`**, 2.8%; `HIGH`: `+0.159`) and bioaerosol (`BIO_only_CENT`: **`+0.029`**, 1.0%). Wet scavenging acts as a small negative buffer: rain-only base `+3.038` vs. `No_scav = +3.088`, `Rain_scav_5x = +2.834`, **`Snow_scav_1x = +2.999`**, and **`Snow_scav_5x = +2.850 W m⁻² K⁻¹`**; closing the column (`tau_inp_renew_h = None`) retains **`+2.298 W m⁻² K⁻¹`**.
4. **Cross-problem PC-000833 species-attribution sensitivity (`2ΔNLL = +39.51` cold-tail tension):** Because `HLD_only` drives 97% of `+3.038`, `+3.038` is **strictly conditioned on attributing Arctic cold-tail INPs to steep K-feldspar** (anchored `S_SSA = 9.22 µm² cm⁻³`). Propagating PC-000833's `S_SSA` profile-likelihood points directly (`data/pc0833_collinearity_profile.json`, `COMBLE_MAM_dT2K CENT`):
   - `AC_SSA_9.22_ZSM` (`2ΔNLL = +39.51`, `boost=1.4`): `LWP₀ = 35.1`, `IWP₀ = 136.9`, `pres_fb = −25.98`, **`Λ_INP = +3.283 W m⁻² K⁻¹`**
   - `AC_SSA_17.45_CAO` (`2ΔNLL = +33.00`, `boost=1.0`): `LWP₀ = 46.1`, `IWP₀ = 126.1`, `pres_fb = −23.85`, **`Λ_INP = +3.260`**
   - `AC_SSA_30.0_high` (`2ΔNLL = +23.80`, `boost=1.0`): `LWP₀ = 65.8`, `IWP₀ = 110.5`, `pres_fb = −21.20`, **`Λ_INP = +2.682`**
   - `AC_free_MLE_86.8` (`2ΔNLL = 0.00`, `S_dm = 0`, `boost=1.0`): `LWP₀ = 119.1`, `IWP₀ = 82.3`, `pres_fb = −17.49`, **`Λ_INP = +0.787 W m⁻² K⁻¹`** (**3.9×–4.2× smaller!**)
5. **Insolation and area-weighting translation:** Conditional sunlit during-CAO `Λ_INP = +3.038 W m⁻² K⁻¹` (`μ₀ = 0.25`, `CC = 1`). Along March 13 `traj_SZA`, `Λ_INP = +0.360` (`pres_fb = −8.74`). Illustrative scaling to regional ocean annual mean (`f_CAO ≈ 0.10 × f_sunlit ≈ 0.40`) gives **`~+0.12 W m⁻² K⁻¹`** (global-mean contribution for `A_ocean_CAO ≈ 0.10`: **`~+0.012 W m⁻² K⁻¹`**).
6. **Secondary-ice (`f_sip`) dependence:** Pure primary freezing alone (`f_sip = 1`) fails to match COMBLE-MIP (`LWP₀ = 390.0`, `IWP₀ = 7.6 g m⁻²`), collapsing `Λ_INP` to **`+0.066 W m⁻² K⁻¹`**. Linear `f_sip = 15/30/60/80/100` shifts `Λ_INP` **`+0.922 → +1.776 → +2.614 → +3.038 → +3.317`**. If secondary ice **saturates/decouples** from primary INP above a cap, `Λ_INP` drops sharply (`sip_cap = 25 L⁻¹`: **`+1.769`**, `sip_cap = 10 L⁻¹`: **`+1.269 W m⁻² K⁻¹`**).

---

## Scope, Prior Work, and Honest Limitations

- **Why `verdict = partial`:** Converged 1D Lagrangian turbulent column for one canonical CAO case (`COMBLE-MIP V2.4`) and shifted thermal/INP regimes — not a 3D LES (no convective roll-to-open-cell 3D dynamics or prognostic cloud fraction) or interactive global GCM.
- **Closest prior work (opened full-text):** Huang et al. (2025, *ACP* 25:11363; fixed-INP cold vs. warm Labrador Sea CAOs, no paired `ΔT` interactive-minus-prescribed feedback); Herbert et al. (2025, *ACP* 25:291; UKESM1 2010 prescribed climatology); Murray, Carslaw & Field (2021, *ACP* 21:665); Costa-Surós et al. (2026, *ACP* 26:2667; present-day EC-Earth3-AerChem primary+RF SIP).
- **Observational comparison caveats:**
  - **`CERES SW_out` vs. `traj_SZA` binning artifact:** Our `traj_SZA` solar zenith angle (`75.8°` at 12–16 h) matches the exact trajectory SZA at `lon_ref = 12.38 °E` (`< 0.1°`). The apparent phase mismatch in the binned `SW_out` table (`124.8` vs. `0.0` at 8–12 h; `245.9` vs. `112.4` at 12–16 h; `83.1` vs. `185.0` at 16–20.5 h) arises because `comble_obs_summary.csv` bins `ceres_2020-03-13_satdat.csv` by trajectory `time.rel + 20` ignoring `tdiff` (the `±3 h` satellite overpass offset; `min sza = 71.86°` sits at `time.rel = 0, tdiff = +3`), together with overcast `CC = 1.0` vs. MODIS `cc_med = 0.54` (`246 × 0.54 ≈ 133 W m⁻²`). Headline results use fixed `μ₀ = 0.25`.
  - **Optical depth gap vs. MODIS:** Model mean `τ_l + τ_i = 7.30 + 0.84 = 8.15` is **4–5× below** `MODIS cod_pos_med = 32.6–42.6` (due to prescribed COMBLE-MIP `N_d = 20 cm⁻³` vs. MODIS `76.5–142.6 cm⁻³`, `IWP = 116` vs. `203–262 g m⁻²`, and conditional thick-pixel MODIS sampling).
  - **Mean inversion `z_i` vs. MODIS `CTH`:** `z_i` grows `714 → 2,055 m` (near `REAL_WRF_LES_COMBLE-I.nc` `z_i = 845 → 2,143 m` over 0–12 h before jumping to `3,148–4,244 m`), below MODIS `CTH = 2.8–3.1 km` (overshooting turret tops).
  - **`f_sip = 80` and warming brackets:** `f_sip = 80` is a multiplicative calibration matching COMBLE-MIP `LWP₀` and `FixN` (tested linear vs. capped). `LOW / CENT / HIGH` `ΔT = +4 K` scalings (`HLD 1.5/2.5/5.0×`, `SSA 1.15/1.40/1.80×`, `BIO 1.2/1.8/3.0×`) are scenario brackets anchored to Amino et al. (2020, cited in Murray 2021), Herbert et al. (2025) Table 2, and Williams et al. (2024), scaled geometrically as `factor^(ΔT/4)`.
  - **`cao_mask` 1-step shift:** `COMBLE_MAM_dT2K` has `f_cao = 0.8595` (present) vs. `0.8512` (warmed, both `wp` and `wi`); in `exact_ts`, `F_pi` is evaluated on `mask_wi` so `exact_ts_total == Λ_INP` identically.
  - **`HM_SIP_ON`:** Identical `+3.038` because `COMBLE_MAM` cloud tops (`−25.9 → −22.0 °C`) remain far colder than the −8 to −3 °C Hallett–Mossop zone.

---

## Model Equations (`dz`-Independent Formulation) & Analytical Checks

All spatial discretization artifacts identified in review were eliminated:
- Fixed surface-layer reference height `z₁ = 20.0 m` (so `C_H` is strictly `dz`-independent).
- Fixed `+150 m` physical offset above `z_i` for Tennekes (1973) inversion jump `Δθ_v` (`i_hi = searchsorted(z, z_i + 150 m)`).
- Surface-driven `K_sfc` + Lock (2000) top-down radiative-cooling mixing `K_lw = 0.25 w_{*,LW} z_i (z/z_i)² (1.1 − z/z_i)` inside `[0, z_i]`, plus fixed `80 m` Tennekes entrainment width `K_ent`.
- Exact finite-cell Beer-Lambert LW absorbance weight `rad_wt = exp(−LWP_top/0.015) − exp(−LWP_bot/0.015)` (`60 W m⁻²`, swept `30–90`).
- Mass-weighted implicit tridiagonal diffusion with fixed anelastic `ρ_ref(z)`; Murphy & Koop (2005) thermodynamics; `dt`-invariant encroachment relaxation (`τ_enc = 3,000 s`); 16-bin ice WBF/riming/CFL-substepped sedimentation; KK2000 drizzle autoconversion + steady-state accretion; rain washout (base) + optional snow washout (`scavenge_snow=True`); exact Meador & Weaver (1980) Delta-Eddington two-stream SW RT with Slingo (1989) liquid & Fu (1996) ice optics.

**Analytical checks (`data/cao_feedback_results.json`):** `rt_conservative_energy_err = 0.0`, `rt_omega_continuity_err = 6.45×10⁻⁵`, `rt_thin_limit_rel_err = 1.00×10⁻⁴`, `rt_clear_sky_CRE = 0.0`, `rt_thick_cloud_albedo = 0.9289`, WBF `e_sl − e_si` peak `26.93 Pa` at `−12.0 °C`, `sat_adj` `q_t`/`θ_il` errors `0.0`/`0.0`, zero-INP `IWP = 0.000e+00 g m⁻²` (`LWP = 421.5 g m⁻²`), base `water_rel_err = 2.85×10⁻¹⁶` (validation run: `0.0` at float print).

---

## Present-Day COMBLE-MIP Validation (`nz = 160`, `dt = 15 s`, `f_sip = 80`)

| Window (h) | `LWP` mod / MAC-LWP (g m⁻²) | `IWP` mod / ATMS (g m⁻²) | `z_i` mod / MODIS CTH (m) | `CTT` mod / MODIS (°C) |
|---|---:|---:|---:|---:|
| 0–4 | 0.7 / — | 5.4 / 115.9 | 714 / 2,215 | −28.1 / −30.4 |
| 4–8 | 32.9 / 42.5 | 57.6 / 170.2 | 918 / 2,843 | −26.9 / −25.6 |
| 8–12 | 85.6 / 55.9 | 53.0 / 261.8 | 1,210 / 3,115 | −24.5 / −25.1 |
| 12–16 | 88.3 / 49.7 | 120.6 / 202.6 | 1,594 / 2,818 | −25.0 / −21.0 |
| 16–20.5 | 43.7 / 37.2 | 255.3 / 209.8 | 2,055 / 2,967 | −26.9 / −21.8 |

CAO-mean (`M > 4 K`, `f_cao = 0.86`): `LWP = 58.4 g m⁻²`, `IWP = 116.0 g m⁻²`, `τ_l = 7.30`, `τ_i = 0.84`, `N_i,max = 31.48 L⁻¹`, `f_liq = 0.37`, `snow = 2.41 mm`, `rain = 0.042 mm`.

---

## Sensitivity Summary (`COMBLE_MAM`, `ΔT = +2 K`, `CENT`, `nz = 160, dt = 15 s`)

| Perturbation | `Λ_INP` (W m⁻² K⁻¹) | `pres_fb` | `LWP₀` (g m⁻²) | `IWP₀` | `dLWP/K` |
|---|---:|---:|---:|---:|---:|
| **`fsip = 80`, `tau_renew = 3 h` (base)** | **+3.038** | **−21.30** | **58.4** | **116.0** | **−14.49** |
| `fsip = 1` / `15` / `30` / `60` / `100` | +0.066 / +0.922 / +1.776 / +2.614 / +3.317 | −0.21 / −6.65 / −11.06 / −17.73 / −24.34 | 390.0 / 208.1 / 141.5 / 80.3 / 43.3 | 7.6 / 50.1 / 71.2 / 100.8 / 128.7 | −0.89 / −8.10 / −11.15 / −13.72 / −14.91 |
| `sip_cap = 25 L⁻¹` / `10 L⁻¹` | +1.769 / +1.269 | −18.40 / −12.89 | 69.4 / 110.1 | 107.9 / 80.5 | −13.31 / −12.06 |
| `tau_renew = 1` / `6` / `12` / `None` h | +3.554 / +2.765 / +2.565 / +2.298 | −29.89 / −17.03 / −14.01 / −9.70 | 23.1 / 84.4 / 108.8 / 157.1 | 148.6 / 98.8 / 85.2 / 62.4 | −15.07 / −13.71 / −12.74 / −10.76 |
| `Snow_scav_1x` / `5x` / `No_scav` | +2.999 / +2.850 / +3.088 | — | — | — | −14.28 / −13.41 / −15.09 |
| `AA = 1.0` / `3.0` | +6.000 / +1.425 | −12.96 / −25.30 | 58.4 / 58.4 | 116.0 | −19.19 / −7.17 |
| `N_d = 50` / `80 cm⁻³` | +3.381 / +3.408 | −22.38 / −21.88 | 59.3 / 59.5 | 116.7 / 116.8 | −24.67 / −27.93 |
| `E_c = 0.0` / `1.0` | +2.725 / +3.410 | −15.77 / −22.88 | 105.0 / 40.5 | 108.8 / 117.6 | −10.68 / −14.95 |
| `M_crit = 0` / `8 K` (`f_cao = 0.87 / 0.83`) | +2.980 / +3.098 | −20.12 / −22.55 | 57.8 / 59.0 | 114.9 / 117.1 | −14.22 / −14.78 |
| `D_div = 5×10⁻⁶` / `10⁻⁵ s⁻¹` | +2.982 / +2.946 | −20.30 / −20.17 | 65.2 / 65.9 | 106.6 / 105.8 | −14.29 / −14.23 |
| `LW_cool = 30` / `90 W m⁻²` | +3.089 / +3.168 | −21.23 / −21.89 | 59.7 / 53.2 | 112.7 / 119.9 | −13.77 / −16.12 |
| `μ₀ = 0.15` / `0.40` / `traj_SZA` | +1.440 / +5.943 / +0.360 | −10.55 / −41.20 / −8.74 | 58.4 | 116.0 | −14.49 |
| `Breakup_CC` (`0.5 + 0.5 f_liq`) | +4.768 | −40.27 | 58.4 | 116.0 | −14.49 |

---

## Full 4-Axis Numerical Convergence Table (`COMBLE_MAM`, `ΔT = +2 K`, `CENT`, `f_sip = 80`)

Every variable (`LWP₀`, `IWP₀`, `N_i`, `z_i`, `CTT`, `F₀`, `pres_fb`, `Λ_INP`) converges cleanly across all 4 axes, with **one finer resolution tested beyond base (`nz=160, dt=15 s, n_bins=16, n_Tact=30`)**:

| Axis | Resolution | `LWP₀` | `IWP₀` | `N_i` (L⁻¹) | `z_i` (m) | `CTT` (°C) | `F₀` | `pres_fb` | `Λ_INP` | `w_err` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dt` | 30 s | 59.28 | 115.27 | 30.89 | 1,403 | −25.93 | −163.24 | −21.24 | +2.9921 | `2.28e-15` |
| `dt` | **15 s (base)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−162.88** | **−21.30** | **+3.0376** | **`2.85e-16`** |
| `dt` | 10 s (finer) | 57.88 | 116.23 | 31.71 | 1,403 | −25.92 | −162.65 | −21.34 | +3.0514 | `6.27e-15` |
| `nz` | 40 (`125 m, 30s`) | 24.80 | 179.43 | 52.96 | 1,632 | −27.28 | −145.55 | −22.89 | +4.5917 | `2.79e-16` |
| `nz` | 80 (`62.5 m, 30s`) | 50.11 | 125.48 | 33.63 | 1,436 | −26.01 | −159.84 | −22.46 | +3.2651 | `2.54e-15` |
| `nz` | **160 (`31.25 m, 15s`)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−162.88** | **−21.30** | **+3.0376** | **`2.85e-16`** |
| `nz` | 240 (`20.83 m, 10s`) | 59.07 | 113.87 | 31.41 | 1,394 | −25.95 | −163.03 | −21.21 | +2.9876 | `1.45e-14` |
| `n_bins` | 8 | 63.89 | 107.58 | 32.86 | 1,402 | −25.94 | −165.53 | −20.59 | +2.9747 | `3.28e-15` |
| `n_bins` | **16 (base)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−162.88** | **−21.30** | **+3.0376** | **`2.85e-16`** |
| `n_bins` | 32 (finer) | 55.99 | 121.04 | 30.44 | 1,403 | −25.92 | −161.68 | −21.52 | +3.0703 | `2.99e-15` |
| `n_Tact` | 15 | 65.19 | 112.41 | 30.23 | 1,402 | −25.94 | −164.73 | −19.94 | +3.2366 | `2.42e-15` |
| `n_Tact` | **30 (base)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−162.88** | **−21.30** | **+3.0376** | **`2.85e-16`** |
| `n_Tact` | 60 (finer) | 56.08 | 116.81 | 31.58 | 1,403 | −25.93 | −162.16 | −21.70 | +3.0453 | `2.14e-15` |

Relative changes from base to finest: `dt 15→10 s`: `Λ_INP +0.45%`, `LWP₀ −0.9%`, `IWP₀ +0.2%`, `N_i +0.7%`; **`nz 160→240`: `Λ_INP −1.6%`, `LWP₀ +1.2%`, `IWP₀ −1.8%`, `N_i −0.2%`, `z_i −0.6%`, `CTT 0.02 °C`, `F₀ +0.09%`**; `n_bins 16→32`: `Λ_INP +1.1%`, `IWP₀ +4.4%`, `LWP₀ −4.1%`; `n_Tact 30→60`: `Λ_INP +0.25%`, `IWP₀ +0.7%`, `LWP₀ −3.9%`.

---

## References

**Opened full-text:** Murray, Carslaw & Field (2021, *ACP* 21:665); Herbert et al. (2025, *ACP* 25:291); Huang et al. (2025, *ACP* 25:11363); Costa-Surós et al. (2026, *ACP* 26:2667); Chatziparaschos et al. (2025, *ACP* 25:9085); Williams et al. (2024, *ACP* 24:11791, XML abstract + COMBLE-MIP docs); **Open data:** `ARM-Development/comble-mip` (`COMBLE_INTERCOMPARISON_FORCING_V2.4.nc`, `REAL_WRF_LES_COMBLE-I.nc`, `maclwp`, `gongiwp`, `modis`, `ceres` CSVs) + standalone copies of PC-000833 `data/fitted_inp_params.json` and `data/pc0833_collinearity_profile.json`.

**Standard textbook/parameterization references:** Murphy & Koop (2005); Meador & Weaver (1980) / Joseph et al. (1976); Slingo (1989); Fu (1996); Khairoutdinov & Kogan (2000); Tennekes (1973); Lock et al. (2000); Pruppacher & Klett (2010); Jaeglé et al. (2011).

---

## Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
bash submission/PC-001183/reproduce.sh
```

Standalone offline run (~43 min on 1 CPU core, < 200 MB RAM) using bundled `submission/PC-001183/data/{comble_forcing.npz,comble_obs_summary.csv,fitted_inp_params.json,pc0833_collinearity_profile.json}`.
