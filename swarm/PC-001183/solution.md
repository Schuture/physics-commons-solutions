# Sensitivity of Shallow Marine Cold-Air Outbreak Shortwave Cloud Feedback to Assumed Warming-Driven INP Increases (PC-001183)

*(Proposed verdict: `partial` — quantifies the sensitivity of the shortwave cloud warming response `ΔΛ_INP` to assumed warming-driven increases in immersion-mode INPs in a converged, observationally constrained 1D Lagrangian mixed-phase cold-air outbreak column coupled to Delta-Eddington shortwave radiative transfer and PC-000833 INP spectra, using sunlight consistent with the 12–13 March 2020 COMBLE trajectory including night-time event hours; also isolates the small column-resolved local sea-spray and wet-scavenging source–sink response. Does not compute upwind terrestrial/high-latitude dust or bioaerosol warming responses from prognostic source–sink processes, and does not run a 3D LES or interactive global ESM/GCM.)*

## Summary Claim

We quantify the sensitivity of the shortwave cloud warming response to assumed warming-driven increases in immersion-mode ice-nucleating particles (INPs):

$$\Delta\Lambda_{\mathrm{INP}} = \frac{\left(F_{\mathrm{warm}} - F_{\mathrm{present}}\right)_{\mathrm{INP\text{-}increased}} - \left(F_{\mathrm{warm}} - F_{\mathrm{present}}\right)_{\mathrm{fixed\text{-}INP}}}{\Delta T}\quad [\mathrm{W\,m^{-2}\,K^{-1}}]$$

where `F` is the top-of-atmosphere shortwave cloud radiative effect (`SW_net,all − SW_net,clear ≤ 0`) averaged over event steps passing a common marine cold-air outbreak (CAO) selection rule `M = θ_SST − θ_850hPa > M_crit` (base `M_crit = 4.0 K`, swept `0–8 K`), and `ΔT` is the global-mean surface temperature increase (regional Arctic amplification `AA = 2.0`, swept `1.0–3.0`). In the `INP-increased` runs, the warming response of the four INP species is represented by **assumed scenario multiplication factors** (`LOW / CENT / HIGH`, scaled geometrically as `factor^(ΔT/4)` from `+4 K` brackets for mineral dust, soil-organic dust, sea spray, and bioaerosols), compared against a `fixed-INP` control with present-day ambient INP concentrations held fixed. Because a 1D oceanic column cannot prognostically compute upwind land/cryosphere dust emissions or 3D aerosol transport, this work provides a **conditional single-case sensitivity of the shortwave warming response to assumed INP increases**, rather than a fully interactive prognostic INP-feedback simulation; the smaller source–sink processes resolvable inside the 1D marine column (SST-dependent ocean sea-spray flux and warming-responsive wet scavenging) are isolated separately below.

Using a mass-conserving (`water_rel_err ≤ 1.67×10⁻¹⁴`; base `1.48×10⁻¹⁴`), `dz`-independent 16-bin ice-microphysics Lagrangian column (`nz = 160`, `Δz = 31.25 m`, `dt = 15 s`, `n_Tact = 30`) forced by **COMBLE-MIP V2.4 (12–13 March 2020, 22:00 UTC launch, 20 h Norwegian/Barents Sea CAO)** and constrained by PC-000833 species-resolved INP spectra (`Arctic_Coastal_MAM` steep K-feldspar-dominated, `Arctic_Ocean_PS106_MJJ` shallow `SoilOrg`-bearing, and `Antarctic_NM_ALL`), MAC-LWP (`47.2 g m⁻²` median), ATMS/Gong IWP (`166–262 g m⁻²`), MODIS (`CTT −25.6 to −21.0 °C`), and COMBLE-MIP (`FixN: N_i = 25 L⁻¹`, baseline `f_sip = 80` yielding `LWP₀ = 58.4 g m⁻²`, `IWP₀ = 116.0 g m⁻²`, `CTT = −25.9 °C`, `N_i,max = 31.5 L⁻¹`):

1. **Headline conditional during-CAO sensitivity under 12–13 March trajectory sunlight (`traj_SZA`, including night-time event hours; noon max `μ₀ = 0.260`, 20-h mean `μ₀ = 0.089`, CAO-hour mean `μ₀ = 0.103`, sunlit CAO fraction `0.606`, overcast `CC = 1`, `CENT` assumed INP scaling):**
   - **Cold Arctic COMBLE CAO (`Arctic_Coastal_MAM`, `CTT₀ = −25.9 °C`):**
     - `ΔT = +1 K`: **`ΔΛ_INP = +1.221 W m⁻² K⁻¹`** (`LOW +0.518`, `HIGH +2.247`), offsetting **10.9%** of the fixed-INP cloud-phase feedback (`−11.19 W m⁻² K⁻¹`; INP-increased `−9.97 W m⁻² K⁻¹`).
     - `ΔT = +2 K` *(primary benchmark)*: **`ΔΛ_INP = +0.360 W m⁻² K⁻¹`** (`LOW +0.145`, `HIGH +0.704`), offsetting **4.1%** of the fixed-INP cloud-phase feedback (`−8.74 W m⁻² K⁻¹`; INP-increased `−8.38 W m⁻² K⁻¹`). Using exact time-varying `lon_ref(t)` and NOAA/Spencer ephemeris (`traj_SZA_exact_lon`) gives **`+0.343 W m⁻² K⁻¹`** (`fixed_fb = −8.48 W m⁻² K⁻¹`, `4.0%` offset).
     - `ΔT = +4 K`: **`ΔΛ_INP = +0.035 W m⁻² K⁻¹`** (`LOW +0.011`, `HIGH +0.085`), offsetting **0.8%** of the fixed-INP feedback (`−4.47 W m⁻² K⁻¹`; INP-increased `−4.44 W m⁻² K⁻¹`).
   - **13 March 24-hour diurnal average & launch-time phase sweep of the same cloud fields (removing 22:00 UTC launch-time phase-locking, `CENT`):**
     - Along the trajectory latitudes (`79°→69°N`, `diurnal_24h_trajlat`): **`+1.206`** (`+1 K`, vs. `fixed_fb = −6.38`), **`+0.568`** (`+2 K`, `LOW +0.235`, `HIGH +1.060`, offsetting **10.1%** of `fixed_fb = −5.63`), and **`+0.079 W m⁻² K⁻¹`** (`+4 K`, vs. `−3.30`).
     - At fixed latitudes (`ΔT = +2 K`, `CENT`): **`+0.605`** (`75°N`, `fixed_fb = −4.37`), **`+0.803`** (`72.5°N`, `−5.73`), and **`+1.015 W m⁻² K⁻¹`** (`70°N`, `−7.16`; ~14% offset across `70°–75°N`).
     - **Full 24-hour launch-time phase sweep (`00–23 UTC` on 12–13 March, `dec = −2.8°`, `CENT`):** Shifting the launch hour of the exact same 20 h cloud evolution across all 24 UTC start times yields at `+2 K` a mean of **`+0.563`** (median `+0.469`) and a `13×` diurnal-phasing envelope from **`+0.093`** (`12 UTC` launch, when open-water cloud hours pass mostly in darkness) to **`+1.216 W m⁻² K⁻¹`** (`05 UTC` launch, when thin early-CAO hours `4–8 h` align with solar noon); the actual `22 UTC` launch (`+0.360`) sits below the 24-launch mean and median (at `+1 K`: mean `+1.196`, range `[+0.169, +1.744]`; at `+4 K`: mean `+0.079`, range `[+0.005, +0.227]`).
     - **Why `traj_SZA` (`+0.360`) is smaller than the 24-h diurnal average (`+0.568` to `+1.015`) and much smaller than constant noon-like `μ₀ = 0.25` (`+3.038`):** Along the actual 22:00 UTC 12 March launch, the optically thin early-CAO hours (`4–8 h`, 02:00–06:00 UTC, where warmed `LWP` drops from `45–172` to `23–130 g m⁻²`) occur in darkness (`μ₀ = 0`, zero shortwave effect), whereas solar noon (`12–16 h`, `μ₀ ≈ 0.24–0.26`) coincides with optically saturated warmed clouds (`LWP = 377–383` vs. `358–361 g m⁻²`), where `ΔF/ΔT` is only `+0.73 to +0.75 W m⁻² K⁻¹` (see trajectory timing table below).
   - **Strong nonlinearity in `ΔT`:** Under `traj_SZA`, `ΔΛ_INP` falls `3.4×` from `+1 K` (`+1.221`) to `+2 K` (`+0.360`) and `35×` by `+4 K` (`+0.035`) as sunlit warmed clouds pass into the optically saturated liquid regime (`LWP = 349.9` vs. `336.4 g m⁻²` at `+4 K`).
   - **INP-slope effect (Murray et al. 2021, ACP 21:665):** Switching from steep K-feldspar-dominated `Arctic_Coastal_MAM` to shallow `SoilOrg`-bearing `Arctic_Ocean_PS106_MJJ` weakens `ΔΛ_INP` by **27% at `+1 K`** (`+0.894` vs. `+1.221` under `traj_SZA`; `24h`: `+0.859` vs. `+1.206`, `−29%`), gives nearly identical `traj_SZA` sensitivity at **`+2 K`** (`+0.358` vs. `+0.360`; `24h`: `+0.458` vs. `+0.568`, `−19%`), and is **2.2× larger at `+4 K`** (`+0.077` vs. `+0.035` under `traj_SZA`; `24h`: `+0.087` vs. `+0.079`) because the shallower `SoilOrg` spectrum retains ice-nucleating activity at the warmer `+4 K` (`CTT ≈ −18 °C`) cloud tops where steep K-feldspar has largely deactivated.
   - **Warm / low-INP CAO regimes (`ΔT = +2 K`, `CENT`, `traj_SZA`):** `Mod_Mixed` (`+6 K`, `CTT₀ = −20.0 °C`): **`+0.014`** (`[+0.004, +0.030]`); `Warm_Oct` (`+12 K`, `CTT₀ = −14.0 °C`): **`+0.001`** (`[+0.0003, +0.003]`); `SouthOcean` (`Neumayer III` ultra-low INPs, `CTT₀ = −26.1 °C`): **`+0.002 W m⁻² K⁻¹`** (`[+0.0006, +0.003]`).
2. **Exact step-by-step pathway decomposition (LWP loss vs. direct ice-optical brightening):**
   Because `F_present` is identical in the INP-increased and fixed-INP pairs and the warmed CAO event mask `M > 4 K` is identical (`masks_wi_wf_equal = True`, `f_cao = 0.8512` vs. present `0.8595`), evaluating the step-by-step Delta-Eddington operator with exact time-varying `(μ₀(t), α_sfc(t))` around the warmed fixed-INP cloud state satisfies `warm_LWP + warm_ice_optical + warm_cross == ΔΛ_INP` to machine precision (`closure_err = 0.0`):
   - **`COMBLE_MAM_dT2K [CENT]`, `traj_SZA`:**
     - **Total `ΔΛ_INP`:** **`+0.360 W m⁻² K⁻¹`** (`dLWP = −14.49 g m⁻² K⁻¹`, `dIWP = +4.12 g m⁻² K⁻¹`, `Δf_liq = −0.0263 K⁻¹`, `ΔImm = +4.71% K⁻¹`).
     - **LWP-depletion pathway (WBF glaciation + riming + snow fallout):** **`+0.369 W m⁻² K⁻¹`** (overwhelmingly dominant positive offset).
     - **Direct ice-optical pathway (fixed warmed `τ_l`, higher `τ_i`):** **`−0.008 W m⁻² K⁻¹`** (opposite sign — weak brightening on top of the optically thick warmed liquid cloud, outweighed **44×** by LWP loss).
     - **Nonlinear optical cross-term:** **`−0.001 W m⁻² K⁻¹`**.
     *(Present-referenced decomposition, which evaluates warm-ice changes atop the thinner present-day liquid cloud, gives `+0.349` LWP, `−0.045` ice, `+0.055` cross; for `diurnal_24h_trajlat`, the direct warm-state split is `+0.568 = +0.619` LWP `− 0.034` ice `− 0.016` cross; for `+1 K` `traj_SZA`, `+1.221 = +1.275` LWP `− 0.048` ice `− 0.006` cross.)*
3. **Assumed-scenario species isolation vs. column-resolved local source–sink diagnostic (`COMBLE_MAM_dT2K`, `traj_SZA`):**
   - **Assumed-multiplier species isolation:** High-latitude dust (`HLD_only_CENT`: **`+0.332 W m⁻² K⁻¹`, 92.3%** under `traj_SZA`; `+0.547`, **96.3%** under `24h`) overwhelmingly dominates over sea spray (`SSA_only_CENT`: **`+0.017`**, 4.7%; `HIGH`: `+0.032`) and bioaerosols (`BIO_only_CENT`: **`+0.014`**, 3.9%). Across matched-control sink variations, `No_scav = +0.357`, base rain-scav `+0.360`, `Rain_scav_5x = +0.349`, `Snow_scav_1x = +0.352`, `Snow_scav_5x = +0.313`, and closing the column (`tau_inp_renew_h = None`) yields **`+0.153 W m⁻² K⁻¹`** (`24h: +0.391`).
   - **Column-resolved local source–sink diagnostic (NO assumed upwind dust/soil-organic/bio multipliers, matched present-day baselines):**
     - Warming-responsive rain scavenging alone (rain rises `25×` from `0.042` to `1.044 mm`, vs. frozen present-day rain scavenging): **`−0.0132 W m⁻² K⁻¹`** (`24h: −0.0152`, `dLWP/K = +0.61 g m⁻² K⁻¹` — weak negative feedback).
     - Warming-responsive rain + snow scavenging (rain `+1.00 mm`, snow drops `2.41 → 1.20 mm`, vs. frozen present-day rain+snow scavenging): **`+0.0048 W m⁻² K⁻¹`** (`24h: +0.0027`, near-cancellation between reduced snow washout and increased rain washout).
     - Jaeglé et al. (2011) SST-dependent open-ocean SSA emission (`mean f(SST+2K)/f(SST) = 1.237`): **`+0.0003 W m⁻² K⁻¹`** for local surface flux alone (`24h: +0.0008`), or **`+0.0227 W m⁻² K⁻¹`** (`24h: +0.0229`) as an upper bound if the full ambient SSA pool equilibrates to `1.237×`.
     - **Combined column-resolved local sources and sinks** (Jaeglé SST-SSA + warming-responsive rain+snow scavenging): **`+0.0051 W m⁻² K⁻¹`** (`24h: +0.0034`), **`+0.0068 W m⁻² K⁻¹`** (`24h: +0.0079`) in a closed column (`tau_inp_renew_h = None`) where local ocean SSA flux accumulates unimpeded by 3 h ambient relaxation, and **`+0.0277 W m⁻² K⁻¹`** (`24h: +0.0262`) with the equilibrium SSA-pool upper bound — an order of magnitude smaller than the `+0.360 W m⁻² K⁻¹` assumed-increase sensitivity.
     - **Sign-reversal sensitivity when upwind wet deposition outpaces snow-covered March dust sources:** If mid-March high-latitude dust sources remain largely snow-covered at `+2 K` while enhanced Arctic wet scavenging lowers ambient upwind dust by `10%` or `20%` (`0.90×` or `0.80×` dust, with `1.237×` Jaeglé SSA and `1.0×` bio), `ΔΛ_INP` reverses sign to **`−0.039`** (`24h: −0.084`, `dLWP/K = +2.17 g m⁻² K⁻¹`) and **`−0.102 W m⁻² K⁻¹`** (`24h: −0.197`, `dLWP/K = +5.34 g m⁻² K⁻¹`). Thus even the sign of the net INP response depends on the upwind source–sink balance, reinforcing why a 1D oceanic column must treat upwind INP changes as assumed scenario sensitivities.
4. **Cross-problem PC-000833 species-attribution sensitivity (`2ΔNLL = +39.51` cold-tail tension):** Because `HLD_only` drives 92–96% of `ΔΛ_INP`, the result is **strictly conditioned on attributing Arctic cold-tail INPs to steep K-feldspar**. Propagating PC-000833's `S_SSA` profile-likelihood points (`data/pc0833_collinearity_profile.json`, `COMBLE_MAM_dT2K CENT`):
   - `AC_SSA_9.22_ZSM` (`2ΔNLL = +39.51`, `boost = 1.4`): `LWP₀ = 35.1`, `IWP₀ = 136.9`, `fixed_fb = −10.95`, **`ΔΛ_INP = +0.440 W m⁻² K⁻¹`** (`24h: +0.627`)
   - `AC_SSA_17.45_CAO` (`2ΔNLL = +33.00`, `boost = 1.0`): `LWP₀ = 46.1`, `IWP₀ = 126.1`, `fixed_fb = −9.70`, **`ΔΛ_INP = +0.395`** (`24h: +0.612`)
   - `AC_SSA_30.0_high` (`2ΔNLL = +23.80`, `boost = 1.0`): `LWP₀ = 65.8`, `IWP₀ = 110.5`, `fixed_fb = −7.85`, **`ΔΛ_INP = +0.324`** (`24h: +0.504`)
   - `AC_free_MLE_86.8` (`2ΔNLL = 0.00`, `S_dm = 0`, `boost = 1.0`): `LWP₀ = 119.1`, `IWP₀ = 82.3`, `fixed_fb = −4.04`, **`ΔΛ_INP = +0.138 W m⁻² K⁻¹`** (`24h: +0.159`, **3.2× smaller** under `traj_SZA` and **3.9× smaller** under `24h_trajlat`).
5. **Secondary-ice (`f_sip`) dependence (`COMBLE_MAM_dT2K CENT`, `traj_SZA`):** Pure primary freezing alone (`f_sip = 1`) fails to match COMBLE-MIP (`LWP₀ = 390.0`, `IWP₀ = 7.6 g m⁻²`), collapsing `ΔΛ_INP` to **`+0.008 W m⁻² K⁻¹`**. Linear `f_sip = 15/30/60/80/100` shifts `ΔΛ_INP` **`+0.097 → +0.168 → +0.297 → +0.360 → +0.409`**. Capping secondary ice (`sip_cap = 25 / 10 L⁻¹`) raises present-day `LWP₀` (`69.4 / 110.1 g m⁻²`) and weakens `fixed_fb` (`−8.62 / −6.80`), while barely changing `traj_SZA` `ΔΛ_INP` (`+0.355 / +0.343`) because warmed sunlit-hour `N_i` rarely hits the cap (in contrast to the constant-`μ₀ = 0.25` diagnostic, where early-CAO hours dominated).

---

## Scope, Prior Work, and Honest Limitations

- **Why `verdict = partial`:** Converged 1D Lagrangian turbulent column for one canonical Arctic CAO case (`COMBLE-MIP V2.4`) testing **sensitivity to assumed warming-driven INP increases** — not a prognostic 3D aerosol-climate/ESM calculation of evolving INP sources and sinks, and not a 3D LES (no convective roll-to-open-cell 3D dynamics or prognostic cloud fraction).
- **Closest prior work (opened full-text):** Huang et al. (2025, *ACP* 25:11363; fixed-INP cold vs. warm Labrador Sea CAOs, no paired `ΔT` INP-perturbation feedback); Herbert et al. (2025, *ACP* 25:291; UKESM1 2010 prescribed climatology); Murray, Carslaw & Field (2021, *ACP* 21:665); Costa-Surós et al. (2026, *ACP* 26:2667; present-day EC-Earth3-AerChem primary+RF SIP).
- **Assumed INP warming brackets & source–sink limitation:** The `LOW / CENT / HIGH` `+4 K` factors (`HLD 1.5/2.5/5.0×`, `SSA 1.15/1.40/1.80×`, `BIO 1.2/1.8/3.0×`, scaled as `factor^(ΔT/4)`) are external scenario brackets anchored to Amino et al. (2020, cited in Murray 2021), Herbert et al. (2025), and Williams et al. (2024), NOT computed from land-surface/glacier/3D-transport equations. The column-resolved diagnostic confirms that local marine processes alone (Jaeglé SST-SSA + rain/snow wet scavenging) yield only `+0.005` to `+0.028 W m⁻² K⁻¹`.
- **Observational comparison caveats:**
  - **`CERES SW_out` vs. `traj_SZA` binning artifact:** `traj_SZA` (`75.8°` at 12–16 h) matches the trajectory SZA at `lon_ref = 12.38 °E` (`< 0.1°`), and exact time-varying `lon_ref(t)` ephemeris changes `+2 K` `ΔΛ_INP` by only `−4.5%` (`+0.360 → +0.343`). The apparent phase mismatch in binned `SW_out` (`124.8` vs. `0.0` at 8–12 h; `245.9` vs. `112.4` at 12–16 h; `83.1` vs. `185.0` at 16–20.5 h) arises because `comble_obs_summary.csv` bins `ceres_2020-03-13_satdat.csv` by trajectory `time.rel + 20` ignoring `tdiff` (the `±3 h` satellite overpass offset; `min sza = 71.86°` sits at `time.rel = 0, tdiff = +3`), together with overcast `CC = 1.0` vs. MODIS `cc_med = 0.54` (`246 × 0.54 ≈ 133 W m⁻²`).
  - **Optical depth gap vs. MODIS:** Model mean `τ_l + τ_i = 7.30 + 0.84 = 8.15` is **4–5× below** `MODIS cod_pos_med = 32.6–42.6` (due to prescribed COMBLE-MIP `N_d = 20 cm⁻³` vs. MODIS `76.5–142.6 cm⁻³`, `IWP = 116` vs. `203–262 g m⁻²`, and conditional thick-pixel MODIS sampling).
  - **Mean inversion `z_i` vs. MODIS `CTH`:** `z_i` grows `714 → 2,055 m` (near `REAL_WRF_LES_COMBLE-I.nc` `z_i = 845 → 2,143 m` over 0–12 h before jumping to `3,148–4,244 m`), below MODIS `CTH = 2.8–3.1 km` (overshooting turret tops).
  - **`f_sip = 80` and `HM_SIP_ON`:** `f_sip = 80` is a multiplicative calibration matching COMBLE-MIP `LWP₀` and `FixN` (tested linear vs. capped). `HM_SIP_ON` gives identical `+0.360` because `COMBLE_MAM` cloud tops (`−25.9 → −22.0 °C`) remain far colder than the −8 to −3 °C Hallett–Mossop zone.
  - **Insolation and area-weighting context:** Headline `ΔΛ_INP = +0.360 W m⁻² K⁻¹` (`24h_trajlat = +0.568`, `70°–75°N 24h = +0.605–1.015`) is conditional on overcast during-CAO hours of one March Arctic outbreak; multiplying by illustrative regional CAO frequency (`f_CAO ≈ 0.10`) gives `~+0.04 to +0.06 W m⁻² K⁻¹` regionally (`~+0.004 to +0.006 W m⁻² K⁻¹` global-mean contribution for `A_ocean_CAO ≈ 0.10`).

---

## Model Equations (`dz`-Independent Formulation) & Analytical Checks

All spatial and temporal discretization artifacts are eliminated:
- Fixed surface-layer reference height `z₁ = 20.0 m` (`C_H` strictly `dz`-independent).
- Fixed `+150 m` physical offset above `z_i` for Tennekes (1973) inversion jump `Δθ_v` (`i_hi = searchsorted(z, z_i + 150 m)`).
- Surface-driven `K_sfc` + Lock (2000) top-down radiative-cooling mixing `K_lw = 0.25 w_{*,LW} z_i (z/z_i)² (1.1 − z/z_i)` inside `[0, z_i]`, plus fixed `80 m` Tennekes entrainment width `K_ent`.
- Exact finite-cell Beer-Lambert LW absorbance weight `rad_wt = exp(−LWP_top/0.015) − exp(−LWP_bot/0.015)` (`60 W m⁻²`, swept `30–90`).
- Mass-weighted implicit tridiagonal diffusion with fixed anelastic `ρ_ref(z)`; Murphy & Koop (2005) thermodynamics; `dt`-invariant encroachment relaxation (`τ_enc = 3,000 s`); 16-bin ice WBF/riming/CFL-substepped sedimentation; KK2000 drizzle autoconversion + steady-state accretion; rain washout (base) + optional snow washout (`scavenge_snow=True`); optional Jaeglé et al. (2011) SST-dependent open-ocean SSA flux (`interactive_ssa_sst=True`); exact Meador & Weaver (1980) Delta-Eddington two-stream SW RT with Slingo (1989) liquid & Fu (1996) ice optics, evaluated along the 12–13 March trajectory SZA (default), exact `lon_ref(t)` ephemeris, and 48-bin 24-h diurnal quadrature.

**Analytical checks (`data/cao_feedback_results.json`):** `rt_conservative_energy_err = 0.0`, `rt_omega_continuity_err = 6.45×10⁻⁵`, `rt_thin_limit_rel_err = 1.00×10⁻⁴`, `rt_clear_sky_CRE = 0.0`, `rt_thick_cloud_albedo = 0.9289`, `diurnal_48_vs_192_err = 0.061 W m⁻²` (`~0.1%`), WBF `e_sl − e_si` peak `26.93 Pa` at `−12.0 °C`, `sat_adj` `q_t`/`θ_il` errors `0.0`/`0.0`, zero-INP `IWP = 0.000e+00 g m⁻²` (`LWP = 421.5 g m⁻²`), base `water_rel_err = 1.48×10⁻¹⁴`, direct vs. series-evaluated `traj_SZA` parity error `3.4×10⁻⁵ W m⁻² K⁻¹` (rounding of 4-dp JSON output; `0.0` unrounded).

---

## Present-Day COMBLE-MIP Validation & Trajectory Solar Timing (`nz = 160`, `dt = 15 s`, `f_sip = 80`)

| Window (h) | `LWP` mod / MAC-LWP (g m⁻²) | `IWP` mod / ATMS (g m⁻²) | `z_i` mod / MODIS CTH (m) | `CTT` mod / MODIS (°C) |
|---|---:|---:|---:|---:|
| 0–4 | 0.7 / — | 5.4 / 115.9 | 714 / 2,215 | −28.1 / −30.4 |
| 4–8 | 32.9 / 42.5 | 57.6 / 170.2 | 918 / 2,843 | −26.9 / −25.6 |
| 8–12 | 85.6 / 55.9 | 53.0 / 261.8 | 1,210 / 3,115 | −24.5 / −25.1 |
| 12–16 | 88.3 / 49.7 | 120.6 / 202.6 | 1,594 / 2,818 | −25.0 / −21.0 |
| 16–20.5 | 43.7 / 37.2 | 255.3 / 209.8 | 2,055 / 2,967 | −26.9 / −21.8 |

CAO-mean (`M > 4 K`, `f_cao = 0.8595`): `LWP = 58.4 g m⁻²`, `IWP = 116.0 g m⁻²`, `τ_l = 7.30`, `τ_i = 0.84`, `N_i,max = 31.48 L⁻¹`, `f_liq = 0.37`, `F_SW(traj_SZA) = −74.28 W m⁻²`, `snow = 2.41 mm`, `rain = 0.042 mm`.

**Why `traj_SZA` (`+0.360`) is 8.4× smaller than constant `μ₀ = 0.25` (`+3.038`) at `ΔT = +2 K` (`COMBLE_MAM`, `CENT`):**

| Window (h) | `f_CAO` (warm) | Mean `μ₀` | `LWP₀` (g m⁻²) | `LWP_fix` | `LWP_inc` | `ΔLWP` | `ΔF/ΔT` (`traj_SZA`) | `ΔF/ΔT` (`μ₀=0.25`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0–2 | 0.00 | 0.000 | 0.0 | 0.0 | 0.0 | 0.0 | 0.000 | 0.000 |
| 2–4 | 0.50 | 0.000 | 1.4 | 2.4 | 0.9 | −1.5 | 0.000 | +1.720 |
| 4–6 | 1.00 | 0.000 | 16.1 | 44.9 | 22.7 | −22.2 | 0.000 | +10.686 |
| 6–8 | 1.00 | 0.000 | 49.8 | 171.9 | 129.7 | −42.2 | 0.000 | +5.495 |
| 8–10 | 1.00 | 0.058 | 69.7 | 282.8 | 246.1 | −36.8 | +0.290 | +2.289 |
| 10–12 | 1.00 | 0.179 | 101.4 | 336.5 | 312.2 | −24.2 | +0.686 | +1.125 |
| 12–14 | 1.00 | 0.250 | 107.8 | 377.4 | 358.0 | −19.4 | +0.729 | +0.734 |
| 14–16 | 1.00 | 0.242 | 68.7 | 383.3 | 361.1 | −22.2 | +0.747 | +0.789 |
| 16–18 | 1.00 | 0.149 | 50.8 | 372.2 | 339.5 | −32.8 | +0.573 | +1.191 |
| 18–20 | 1.00 | 0.017 | 37.2 | 329.8 | 286.0 | −43.9 | +0.059 | +1.887 |

Hours 4–8 (the optically thin warm-cloud window that generated `+5.5 to +10.7 W m⁻² K⁻¹` under constant `μ₀ = 0.25`) occur at night; sunlit hours 10–18 occur after the warmed cloud has reached `LWP > 310 g m⁻²`.

---

## Main Regime Table (`traj_SZA` Headline & 13 March 24-h Diurnal Average, `CENT`, `f_sip = 80`)

| Case (`ΔT`, INP spectrum) | `fixed_fb` (`traj`) | `ΔΛ_INP` (`traj`, `LOW–HIGH`) | Warm split (`LWP / Ice / Cross`) | `fixed_fb` (`24h_traj`) | `ΔΛ_INP` (`24h_traj`, `LOW–HIGH`) | `dLWP/K` (g m⁻² K⁻¹) |
|---|---:|---:|---:|---:|---:|---:|
| `COMBLE_MAM` (`+1 K`) | −11.19 | **+1.221** (+0.518 to +2.247) | +1.275 / −0.048 / −0.006 | −6.38 | **+1.206** (+0.513 to +2.217) | −18.43 |
| **`COMBLE_MAM` (`+2 K`)** | **−8.74** | **+0.360** (+0.145 to +0.704) | **+0.369 / −0.008 / −0.001** | **−5.63** | **+0.568** (+0.235 to +1.060) | **−14.49** |
| `COMBLE_MAM` (`+4 K`) | −4.47 | **+0.035** (+0.011 to +0.085) | +0.036 / −0.001 / −0.000 | −3.30 | **+0.079** (+0.027 to +0.195) | −3.39 |
| `COMBLE_PS106` (`+1 K`) | −6.92 | **+0.894** (+0.377 to +1.650) | +0.924 / −0.027 / −0.003 | −4.68 | **+0.859** (+0.363 to +1.576) | −18.74 |
| `COMBLE_PS106` (`+2 K`) | −5.49 | **+0.358** (+0.140 to +0.712) | +0.367 / −0.009 / −0.001 | −4.01 | **+0.458** (+0.186 to +0.890) | −14.37 |
| `COMBLE_PS106` (`+4 K`) | −2.80 | **+0.077** (+0.025 to +0.194) | +0.079 / −0.002 / −0.000 | −2.27 | **+0.087** (+0.029 to +0.220) | −4.23 |
| `Mod_Mixed` (`+2 K, +6 K`) | −0.03 | **+0.014** (+0.004 to +0.030) | +0.014 / −0.000 / −0.000 | −0.33 | **+0.015** (+0.005 to +0.031) | −0.76 |
| `Warm_Oct` (`+2 K, +12 K`) | −0.81 | **+0.001** (+0.000 to +0.003) | +0.001 / −0.000 / −0.000 | −0.20 | **+0.001** (+0.000 to +0.003) | −0.06 |
| `SouthOcean` (`+2 K`, NM) | +0.07 | **+0.002** (+0.001 to +0.003) | +0.002 / −0.000 / −0.000 | +0.05 | **+0.002** (+0.001 to +0.005) | −0.16 |

---

## Sensitivity Summary (`COMBLE_MAM`, `ΔT = +2 K`, `CENT`, `nz = 160, dt = 15 s`, `traj_SZA` unless noted)

| Perturbation | `ΔΛ_INP` (W m⁻² K⁻¹) | `fixed_fb` | `LWP₀` (g m⁻²) | `IWP₀` | `dLWP/K` |
|---|---:|---:|---:|---:|---:|
| **`fsip = 80`, `tau_renew = 3 h`, `traj_SZA` (base)** | **+0.360** | **−8.74** | **58.4** | **116.0** | **−14.49** |
| `traj_SZA_exact_lon` (NOAA/Spencer `lon_ref(t)`) | +0.343 | −8.48 | 58.4 | 116.0 | −14.49 |
| `diurnal_24h` (`traj_lat` / `75°N` / `72.5°N` / `70°N`) | +0.568 / +0.605 / +0.803 / +1.015 | −5.63 / −4.37 / −5.73 / −7.16 | 58.4 | 116.0 | −14.49 |
| Constant `μ₀ = 0.15` / `0.25` (noon-max) / `0.40` | +1.440 / +3.038 / +5.943 | −10.55 / −21.30 / −41.20 | 58.4 | 116.0 | −14.49 |
| `Breakup_CC` (`traj_SZA` / `24h_traj` / `μ₀=0.25`) | +0.725 / +1.063 / +4.768 | −18.08 / −11.24 / −40.27 | 58.4 | 116.0 | −14.49 |
| `fsip = 1` / `15` / `30` / `60` / `100` | +0.008 / +0.097 / +0.168 / +0.297 / +0.409 | −0.20 / −3.07 / −4.85 / −7.37 / −9.99 | 390.0 / 208.1 / 141.5 / 80.3 / 43.3 | 7.6 / 50.0 / 71.2 / 100.8 / 128.7 | −0.89 / −8.10 / −11.15 / −13.72 / −14.91 |
| `sip_cap = 25 L⁻¹` / `10 L⁻¹` | +0.355 / +0.343 | −8.62 / −6.80 | 69.4 / 110.1 | 107.9 / 80.5 | −13.31 / −12.06 |
| `tau_renew = 1` / `6` / `12` / `None` h | +0.525 / +0.288 / +0.232 / +0.153 | −12.24 / −7.08 / −5.85 / −3.98 | 23.1 / 84.4 / 108.8 / 157.1 | 148.6 / 98.8 / 85.2 / 62.4 | −15.07 / −13.71 / −12.74 / −10.76 |
| `No_scav` / `Rain_scav_5x` / `Snow_scav_1x` / `5x` | +0.357 / +0.349 / +0.352 / +0.313 | — | — | — | −14.41 / −14.40 / −14.28 / −13.41 |
| `AA = 1.0` / `3.0` | +1.334 / +0.093 | −5.79 / −9.09 | 58.4 / 58.4 | 116.0 | −19.19 / −7.17 |
| `N_d = 50` / `80 cm⁻³` | +0.463 / +0.451 | −9.18 / −8.82 | 59.3 / 59.5 | 116.7 / 116.8 | −24.67 / −27.93 |
| `E_c = 0.0` / `1.0` | +0.149 / +0.645 | −5.40 / −10.22 | 105.0 / 40.5 | 108.8 / 117.6 | −10.68 / −14.95 |
| `M_crit = 0` / `8 K` (`f_cao = 0.87 / 0.83`) | +0.353 / +0.367 | −8.22 / −9.29 | 57.8 / 59.0 | 114.9 / 117.1 | −14.22 / −14.78 |
| `D_div = 5×10⁻⁶` / `10⁻⁵ s⁻¹` | +0.345 / +0.337 | −8.08 / −8.04 | 65.2 / 65.9 | 106.6 / 105.8 | −14.29 / −14.23 |
| `LW_cool = 30` / `90 W m⁻²` | +0.326 / +0.473 | −8.43 / −9.46 | 59.7 / 53.2 | 112.7 / 119.9 | −13.77 / −16.12 |

---

## Full 4-Axis Numerical Convergence Table (`COMBLE_MAM`, `ΔT = +2 K`, `CENT`, `f_sip = 80`, `traj_SZA`)

Every variable (`LWP₀`, `IWP₀`, `N_i`, `z_i`, `CTT`, `F₀`, `fixed_fb`, `ΔΛ_INP`) converges cleanly across all 4 axes, with **up to two finer resolutions tested beyond base (`nz=160, dt=15 s, n_bins=16, n_Tact=30`)**:

| Axis | Resolution | `LWP₀` | `IWP₀` | `N_i` (L⁻¹) | `z_i` (m) | `CTT` (°C) | `F₀` (`traj`) | `fixed_fb` | `ΔΛ_INP` (`traj`) | `ΔΛ_INP` (`24h`) | `w_err` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `dt` | 30 s | 59.28 | 115.27 | 30.89 | 1,403 | −25.93 | −74.48 | −8.66 | +0.3361 | +0.5547 | `1.11e-14` |
| `dt` | **15 s (base)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−74.28** | **−8.74** | **+0.3597** | **+0.5680** | **`1.48e-14`** |
| `dt` | 10 s (finer) | 57.88 | 116.23 | 31.71 | 1,403 | −25.92 | −74.18 | −8.78 | +0.3670 | +0.5721 | `1.03e-14` |
| `nz` | 40 (`125 m, 30s`) | 24.80 | 179.43 | 52.96 | 1,632 | −27.28 | −65.98 | −9.84 | +1.1044 | +0.9856 | `9.75e-15` |
| `nz` | 80 (`62.5 m, 30s`) | 50.11 | 125.48 | 33.63 | 1,436 | −26.01 | −72.27 | −9.63 | +0.4381 | +0.6224 | `4.09e-15` |
| `nz` | **160 (`31.25 m, 15s`)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−74.28** | **−8.74** | **+0.3597** | **+0.5680** | **`1.48e-14`** |
| `nz` | 240 (`20.83 m, 10s`) | 59.07 | 113.87 | 31.41 | 1,394 | −25.95 | −74.44 | −8.65 | +0.3452 | +0.5549 | `5.88e-15` |
| `nz` | 320 (`15.62 m, 7.5s`) | 59.16 | 112.61 | 31.31 | 1,388 | −25.94 | −74.43 | −8.65 | +0.3380 | +0.5500 | `7.19e-15` |
| `n_bins` | 8 | 63.89 | 107.58 | 32.86 | 1,402 | −25.94 | −75.34 | −8.38 | +0.3156 | +0.5437 | `1.13e-14` |
| `n_bins` | **16 (base)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−74.28** | **−8.74** | **+0.3597** | **+0.5680** | **`1.48e-14`** |
| `n_bins` | 32 (finer) | 55.99 | 121.04 | 30.44 | 1,403 | −25.92 | −73.81 | −8.87 | +0.3753 | +0.5791 | `1.67e-14` |
| `n_Tact` | 15 | 65.19 | 112.41 | 30.23 | 1,402 | −25.94 | −76.14 | −7.40 | +0.5357 | +0.6133 | `1.54e-14` |
| `n_Tact` | **30 (base)** | **58.38** | **115.97** | **31.48** | **1,403** | **−25.93** | **−74.28** | **−8.74** | **+0.3597** | **+0.5680** | **`1.48e-14`** |
| `n_Tact` | 60 (finer) | 56.08 | 116.81 | 31.58 | 1,403 | −25.93 | −73.69 | −9.01 | +0.3798 | +0.5700 | `1.50e-14` |
| `n_Tact` | 120 (ultra-fine) | 56.74 | 116.56 | 31.36 | 1,403 | −25.93 | −73.87 | −8.94 | +0.3685 | +0.5664 | `1.33e-14` |

Relative changes: `dt 15→10 s`: `ΔΛ_traj +2.0%` (`ΔΛ_24h +0.7%`), `LWP₀ −0.9%`, `IWP₀ +0.2%`; **`nz 160→240→320`: `ΔΛ_traj −4.0%` then `−2.1%` (`ΔΛ_24h −2.3%` then `−0.9%`), `fixed_fb −1.0%` then `−0.02%`, `LWP₀ +1.2%` then `+0.15%`, `IWP₀ −1.8%` then `−1.1%`**; `n_bins 16→32`: `ΔΛ_traj +4.3%` (`ΔΛ_24h +2.0%`); **`n_Tact 30→120`: `ΔΛ_traj +2.4%` (`ΔΛ_24h −0.3%`)** (smoothing the `+5.6%` discrete bin-edge shift at `n_Tact = 60`).

---

## References

**Opened full-text:** Murray, Carslaw & Field (2021, *ACP* 21:665); Herbert et al. (2025, *ACP* 25:291); Huang et al. (2025, *ACP* 25:11363); Costa-Surós et al. (2026, *ACP* 26:2667); Chatziparaschos et al. (2025, *ACP* 25:9085); Williams et al. (2024, *ACP* 24:11791); **Open data:** `ARM-Development/comble-mip` (`COMBLE_INTERCOMPARISON_FORCING_V2.4.nc`, `REAL_WRF_LES_COMBLE-I.nc`, `maclwp`, `gongiwp`, `modis`, `ceres` CSVs) + standalone copies of PC-000833 `data/fitted_inp_params.json` and `data/pc0833_collinearity_profile.json`.

**Standard textbook/parameterization references:** Murphy & Koop (2005); Meador & Weaver (1980) / Joseph et al. (1976); Slingo (1989); Fu (1996); Khairoutdinov & Kogan (2000); Tennekes (1973); Lock et al. (2000); Pruppacher & Klett (2010); Jaeglé et al. (2011, *ACP* 11:3137).

---

## Reproduction

```bash
bash reproduce.sh
```

Standalone offline run (~25 min on 2 CPU cores with `OMP_NUM_THREADS=1`, < 200 MB RAM; set `CAO_N_WORKERS=1` for single-core execution) using bundled `data/{comble_forcing.npz,comble_obs_summary.csv,fitted_inp_params.json,pc0833_collinearity_profile.json}`.
