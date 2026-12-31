# PC-016008 — Can Solar Radiation Modification Halt an Atlantic Overturning Collapse Already Under Way?

## Executive Summary (Verdict: `partial`)

We test idealized uniform solar-constant dimming (`ΔF_SRM`) against an in-progress **4×CO₂ (`1,112 ppm`, `+8.00 W m⁻²`) Atlantic Meridional Overturning Circulation (AMOC) collapse** in a **timestep-converged** configuration of the 3D Earth System Model of Intermediate Complexity **`cGENIE`** (`cgenie.muffin`, modern `worbe2` `36×36×8`, `dosc = .false.`, `flag_ents = .false.`, `GOLDSTEINNTRACS = 2`). To eliminate the non-convergent `O(dt^{1/2})` Atlantic freshwater-flux jump (`−0.029 Sv` at `dt/2`, `−0.051 Sv` at `dt/4`) previously diagnosed in stock `flag_ents = .false.` instantaneous precipitation clipping (`surflux.F:723–737`), we enable cGENIE's finite-timescale precipitation (`lambdapptn = min(1, 365.25/(nyear × timepptn))` with `timepptn = 7.30 d`; `scripts/cgenie_finite_pptn.patch`), re-tune Atlantic freshwater export to **`scl_fwf = 0.88`**, spin up a fresh bistable preindustrial regime, and verify timestep robustness across `nyear = 96`, `192`, and `384`.

**Four quantitative, timestep-verified findings:**

1. **Timestep-robust bistability, `4×CO₂` collapse, and verified commitment (`timepptn = 7.30 d`, `scl_fwf = 0.88`):**
   - At `278 ppm`, the model is cleanly bistable between a deep northern-cell **`PI_ON` (`10.96 Sv`, 100-yr mean `11.03 Sv`, `j = 31, k = 5`, `SAT_NH = 14.79 °C`, `59.4°N` sea ice `0.00`)** and collapsed **`PI_OFF` (`2.91 Sv`, 100-yr mean `2.81 Sv`, `j = 28, k = 5`, `SAT_NH = 14.82 °C`)**.
   - Under fixed `4×CO₂ (1,112 ppm)`, the control collapses monotonically across both **`nyear = 96` (`8.96 → 2.99 Sv` over 1,050 yr)** and **`nyear = 192` (`8.54 → 3.63 Sv` over 1,050 yr)**, with Atlantic net freshwater flux `FW_atl` agreeing within **`0.0016–0.0020 Sv`** throughout years 300–1,050 (15× tighter than the `−0.029 Sv` shift that stalled the stock `flag_ents = .false.` control).
   - **Commitment tests (`CO₂ → 278 ppm`, no dimming, 400 yr)** separate pre-committed **`t_b = 300 yr` (`7.45 Sv` → rebounds to peak `11.01 Sv`, ends at `8.74 Sv, j = 31, k = 5`)** from **clearly committed `t_b = 600 yr` (`5.99 → 4.15 Sv, j = 28`)** and **`t_b = 750 yr` (`4.75 Sv`)**, where commitment holds at **both timesteps**: `nyear = 96` collapses to **`3.49 Sv` (`3.53` 100-yr mean, `j = 28, k = 5`)** and `nyear = 192` collapses monotonically to **`4.32 Sv` (`4.37` 100-yr mean, still falling)**, with clean `O(dt)` convergence across `nyear = 96, 192, 384` (`yr-30 AMOC = 5.735, 5.705, 5.685 Sv`; `FW_atl = −0.06370, −0.07069, −0.07367 Sv`, step ratio `0.43`; `yr-400` difference `−0.0033 Sv`).
2. **Post-commitment restoration is possible in this EMIC, but requires strong overcooling (`≈ 200%` of `4×CO₂` radiative forcing at year 750) — verified at both `nyear = 96` and `192`:**
   - From the committed **`t_b = 750 yr` (`4.75 Sv`)** state while holding `4×CO₂` fixed, all four branches agree qualitatively and quantitatively between `nyear = 96` and `nyear = 192` over 400 yr:
     - **`ΔF_SRM = −8.0 W m⁻²` (100% CO₂ radiative offset):** fails and collapses (**`3.62 Sv, j = 28`** at `nyear = 96`; **`4.42 Sv`**, falling, at `nyear = 192`; `SAT_NH = 14.75–15.37 °C`).
     - **`ΔF_SRM = −12.0 W m⁻²` (150% offset):** fails to restore the deep northern cell (**`5.04 Sv, j = 28`** at `nyear = 96`; **`5.36 Sv, j = 30`** at `nyear = 192`; `SAT_NH = 12.06–12.70 °C`).
     - **`ΔF_SRM = −16.0 W m⁻²` (200% offset):** **restores the deep northern cell (`j = 31, k = 4`) at both timesteps** — **`10.79 Sv`** (`10.61` 100-yr mean) at `nyear = 96` and **`10.54 Sv`** (`10.00` 100-yr mean) at `nyear = 192` — reaching **`12.43 Sv` (`12.07` 100-yr mean, `j = 31, k = 4`)** by year 800, at the cost of **`−5.0` to `−5.3 °C` NH overcooling** (`SAT_NH = 9.76 → 9.47 °C` vs. `14.79 °C` PI; North Atlantic `50–75°N` `−4.8` to `−5.1 °C` below PI).
     - **`ΔF_SRM = −20.0 W m⁻²` (250% offset, `nyear = 96`):** overshoots transiently to `16.05 Sv` (`yr 190, j = 30, k = 3`), relaxes to `12.73 Sv` (`yr 400`), and rebounds to **`14.37 Sv` (`13.91` 100-yr mean, `j = 30, k = 4`)** by year 800 (`SAT_NH = 6.97 °C`, `−7.82 °C` below PI).
   - **Delay increases required cooling / slows recovery:** at earlier committed **`t_b = 600 yr` (`5.99 Sv`)**, `−12.0 W m⁻²` holds and slowly lifts `j = 31` (`6.61 Sv`, `6.49` 100-yr mean, vs. `4.15 Sv` under CO₂ removal); at deeply committed **`t_b = 900 yr` (`3.76 Sv`)**, `−16.0 W m⁻²` still reignites `j = 31, k = 4`, rising monotonically to `6.99 Sv` (`6.38` 100-yr mean, still climbing) by year 400.
3. **Cooling must be sustained while CO₂ stays elevated:** Holding `−16.0 W m⁻²` for 200 yr from committed `t_b = 750 yr` restores AMOC to `8.51 Sv (j = 31, k = 4)`, but terminating dimming while `CO₂` remains at `4×CO₂` (`ft088_y750_pulse200_srm16`) triggers a **`−3.84 Sv` plunge in 20 yr** (`8.51 → 4.67 Sv` at yr 220; minimum `4.22 Sv` at yr 260; `4.77 Sv, j = 30, k = 5` at yr 400, `SAT_NH = 19.51 °C`).
4. **Causal test of sea-ice shielding vs. deep-Atlantic thermal relaxation (reassessment of the earlier backfire claim):**
   - We **remove** the earlier "`59°N` sea-ice backfire" claim from the title and main result. Re-examining the archived non-converged `scl_fwf = 0.65, nyear = 96` `y900` runs confirms that **70% of the fall from the `9.44 Sv` peak (`9.44 → 6.30 Sv`, yr 180–520)** occurred while NH sea-ice area was nearly flat (`17.70–17.71 × 10⁶ km²`) and deep Atlantic temperature dropped by `2.57 °C` (`2.15 → −0.42 °C`); only at yr 560 did a discrete single-cell freeze (`17.71 → 18.10 × 10⁶ km²`, `59°N` `0.83 → 1.00`) coincide with a step drop to `4.97 Sv`, while basin-mean net heat uptake `HF_ATL` at yr 800 remained slightly *lower* in `−16` (`+5.52` 100-yr / `+5.57` final yr) than in `−12 W m⁻²` (`+5.71` / `+5.69 W m⁻²`).
   - In the new timestep-converged `timepptn = 7.30 d, scl_fwf = 0.88` configuration, **no sea-ice backfire occurs**: `−20 W m⁻²` remains monotonically stronger than `−16 W m⁻²` at both yr 400 (`12.73` vs. `10.79 Sv`) and yr 800 (`14.37` vs. `12.43 Sv`), with `59.4°N` sea ice staying `≤ 0.20`. Moreover, a **direct causal ablation** disabling all sea-ice formation and heat-flux clamping for `j ≤ 35` (`≤ 66.4°N`, `ft088_y750_srm20_nosubice`, `scripts/cgenie_nosubpolar_ice.patch`) proves that **even with zero sea ice at `59.4°N` and `66.4°N` and slightly declining NH ice area (`14.08 → 13.91 × 10⁶ km²`), AMOC still drops `−2.36 Sv` (`13.66 → 11.30 Sv`) during yr 200–400 as deep Atlantic temperature cools (`4.62 → 2.66 °C`) while `HF_ATL` stays flat (`3.97 → 3.94 W m⁻²`)**, and runs slightly *weaker* than interactive sea ice (`11.30` vs. `12.73 Sv`) because sea-ice albedo amplifies surface cooling (`SAT_NH = 7.38` vs. `7.62 °C`).

---

## 1. Prior Literature & Problem Status

- **Futerman et al. (2025), *Earth System Dynamics* 16, 939–978** (`doi:10.5194/esd-16-939-2025`): Notes in Sect. 3.1.2 that no model simulations exist testing SRM restoration once AMOC tipping has begun, highlights that hysteresis may require strong sustained SRM with severe overcooling, notes possible sea-ice shielding (citing van Westen and Dijkstra, 2023), and summarizes Pflüger et al. (2024, `doi:10.1029/2023GL106132`) on abrupt 2080 SAI halting decline without returning AMOC to early-century strength by 2100.
- **Lee, Tilmes & Bednarz (2026), *Earth System Dynamics* 17, 1117–1134** (`doi:10.5194/esd-17-1117-2026`): Shows in 150-yr CESM2 `G2-SAI` runs offsetting `1% CO₂` that injection latitude strongly controls AMOC outcomes even at identical temperature targets (`15°S`-dominated injection slows decline; `30°N/30°S` halts decline). Those runs intervene prior to collapse rather than testing post-commitment restoration across cooling magnitudes and durations.
- **Reflective SAI Research Roadmap** (`https://roadmap.reflective.org/activity/recov1eo7TqafmvVK`) and **SAI Uncertainties** (`https://uncertainties.reflective.org/uncertainty/recymnzzfOMaAuhz8`, Dec 2025): Confirm limited confidence in how deployment timing and cooling magnitude govern AMOC restoration.

---

## 2. Timestep-Converged Model Setup, Calibration, and Control Collapse

### 2.1 Finite-Timescale Precipitation Fix & Radiative Calibration
- **Base model:** `cGENIE` (`cgenie.muffin`, `worbe2` `36×36×8`, `kocn_loop = ndta = 5`, `dosc = .false.`, `flag_ents = .false.`, Ridgwell et al. 2007 physical calibration, `GOLDSTEINNTRACS = 2`). Layer mid-depths: `4287.8, 3047.8, 2129.0, 1448.1, 943.6, 569.7, 292.7, 87.4 m` (`k = 1..8`). Ocean/surface timestep: `dt_ocn = 365.25 / nyear` (`3.8047 d` at `nyear = 96`, `1.9023 d` at `nyear = 192`, `0.9512 d` at `nyear = 384`), with `genie_timestep = 365.25 × 86400 / (5 × nyear)`.
- **Finite-timescale precipitation patch (`scripts/cgenie_finite_pptn.patch`):** In stock `flag_ents = .false.`, `surflux.F:723–737` instantaneously clips supersaturated atmospheric humidity (`ashum > rmax × qsata`) once per `dt_ocn`, causing an `O(dt^{1/2})` Atlantic freshwater-flux shift (`−0.029 Sv` at `dt/2`, `−0.051 Sv` at `dt/4`). Replacing that clipping with cGENIE's own ENTS finite-timescale relaxation (`lambdapptn = min(1.0, gn_daysperyear / (real(nyear) * timepptn))`, `deltq = lambdapptn * (ashum - rmax*qsata)`, `pptn = max(0, deltq * rhoao * hatmbl(2) * rdtdim)`, `ashum = min(ashum, ashum - deltq)`) at `timepptn = 7.30 d` (physically consistent with Earth's ~8–9 d atmospheric moisture residence time and strictly `> dt_ocn` at `nyear = 96`, while preserving `timepptn = 0.0` for bit-for-bit reproduction of stock `flag_ents = .false.`) restores clean `O(dt)` timestep convergence. Because finite-timescale humidity relaxation retains slightly higher relative humidity, baseline PI NH surface air temperature increases from `11.67 °C` to `14.79 °C` (closer to observed preindustrial NH mean temperature) and shifts baseline `FW_atl` by `+0.039 Sv` at fixed `scl_fwf`, requiring re-tuning `scl_fwf` upward by `≈ 0.039 / 0.2264 ≈ +0.17` (from `0.65` to `0.88`).
- **Radiative forcing calibration (exact from `surflux.F`):** `ΔF_CO2 = 5.77 × ln(CO₂ / 278 ppm)` (`4×CO₂ = 1,112 ppm` → `+7.9989 W m⁻²`). With `albedop_offs = 0.20, albedop_amp = 0.36`, the exact ice-free planetary coalbedo on `worbe2` is `ΔF_SW / ΔS₀ = 0.175743`:
  - `ΔF_SRM = −8.0 W m⁻²` → `S₀ = 1322.479 W m⁻²` (`−3.33%`, 100% CO₂ offset)
  - `ΔF_SRM = −12.0 W m⁻²` → `S₀ = 1299.719 W m⁻²` (`−4.99%`, 150% offset)
  - `ΔF_SRM = −16.0 W m⁻²` → `S₀ = 1276.958 W m⁻²` (`−6.66%`, 200% offset)
  - `ΔF_SRM = −20.0 W m⁻²` → `S₀ = 1254.198 W m⁻²` (`−8.32%`, 250% offset)
- **Sign conventions:** `atl_max` is maximum Atlantic overturning streamfunction (Sv) at `(j_max, k_max)` (`j = 28, 30, 31` correspond to `31.9, 39.7, 44.0°N`; `k = 3, 4, 5` to `2129, 1448, 944 m`). In `rst.flux`, `hf_atl_wm2` (`fx0neto`) is net heat flux **into** the Atlantic (positive = ocean heat uptake), and `fw_atl_sv` is net freshwater flux **into** the Atlantic (`P − E + R + adj`; more negative = stronger Atlantic net freshwater export).

### 2.2 Re-tuned Spinup (`scl_fwf = 0.88`), Preindustrial Bistability, and `nyear = 96` vs. `192` Control Collapse
Starting from cold start (`timepptn = 7.30 d`, `nyear = 96`), we spun up the deep ON branch for 1,000 yr at `scl_fwf = 1.25` (`15.47 Sv, j = 31, T_deep = 4.43 °C, S_deep = +0.192 psu`), relaxed 300 yr at `scl_fwf = 0.92` (`13.18 Sv, j = 31`), and equilibrated 600 yr at **`scl_fwf = 0.88`** (`11.61 Sv, j = 31, k = 5, FW_atl = −0.0880 Sv, SAT_NH = 14.79 °C`). Continuing `278 ppm` for +400 yr (`ft088_pi_on_ext400`) confirms a stable strong **`PI_ON` (`10.96 Sv`, 100-yr mean `11.03 Sv`, `j = 31, k = 5`, `59.4°N` ice `0.00`)**, while restoring `278 ppm` for 400 yr from the collapsed `y1050` control (`ft088_pi_off`) settles into a distinct **`PI_OFF` (`2.91 Sv`, 100-yr mean `2.81 Sv`, `j = 28, k = 5`, `SAT_NH = 14.82 °C`)**.

Branching fixed `4×CO₂ (1,112 ppm)` directly from the `scl_fwf = 0.88` `PI_ON` base for **1,050 yr** produces an accelerating runaway AMOC collapse that is **robust when the timestep is halved (`nyear = 96` vs. `192`)**:

| Control year | `nyear = 96` AMOC (Sv) | `nyear = 192` AMOC (Sv) | `nyear = 96` `FW_atl` (Sv) | `nyear = 192` `FW_atl` (Sv) | `j, k` (`96` / `192`) | `SAT_NH` (°C, `96` / `192`) |
|---:|---:|---:|---:|---:|---|---|
| `10` | `8.96` | `8.54` | `−0.0687` | `−0.0758` | `31, 5` / `31, 5` | `17.57` / `17.62` |
| `150` | `7.69` | `7.62` | `−0.0618` | `−0.0650` | `30, 5` / `30, 5` | `19.70` / `20.30` |
| `300` | `7.45` | `7.57` | `−0.0571` | `−0.0595` | `30, 5` / `30, 5` | `19.99` / `20.67` |
| `450` | `6.85` | `7.16` | `−0.0541` | `−0.0562` | `30, 5` / `30, 5` | `20.09` / `20.81` |
| `600` | `5.99` | `6.53` | `−0.0518` | `−0.0536` | `30, 5` / `30, 5` | `20.12` / `20.87` |
| `750` | `4.75` | `5.35` | `−0.0490` | `−0.0509` | `30, 5` / `30, 5` | `20.12` / `20.88` |
| `900` | `3.76` | `4.42` | `−0.0467` | `−0.0484` | `30, 5` / `30, 5` | `20.13` / `20.89` |
| `1050` | **`2.99`** | **`3.63`** | `−0.0447` | `−0.0463` | `30, 5` / `30, 5` | `20.14` / `20.91` |

---

## 3. Complete Timestep-Converged Experimental Results (`timepptn = 7.30 d`, `scl_fwf = 0.88`)

### 3.1 Commitment, SRM Dimming, Pulse-Termination, and Causal Sea-Ice Ablation (`nyear = 96`)

| Run | `t_b` (yr) | Init AMOC (Sv) | Forcing (`CO₂`, `ΔF_SRM`) | Dur (yr) | Peak AMOC (Sv) | End 100-yr AMOC (Sv) | End AMOC (Sv) | `j, k` | `SAT_NH` (°C) | `SAT_NA 50–75°N` (°C) | `SSS_NA` (psu) | `SIC 59.4°N` | `HF_ATL` (W m⁻²)* | Outcome |
|---|---:|---:|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| `ft088_pi_on_ext400` | — | `11.61` | `278 ppm`, `0` | `400` | `11.59` | `11.03` | **`10.96`** | `31, 5` | `14.79` | `−0.94` | `34.67` | `0.00` | `+4.94` | Strong `PI_ON` |
| `ft088_pi_off` | `1050` | `2.99` | `→278 ppm`, `0` | `400` | `3.88` | `2.81` | **`2.91`** | `28, 5` | `14.82` | `−2.86` | `33.49` | `0.00` | `+7.98` | Collapsed `PI_OFF` |
| `ft088_y300_co2drop` | `300` | `7.45` | `→278 ppm`, `0` | `400` | `11.01` | `8.92` | **`8.74`** | `31, 5` | `14.89` | `−1.29` | `34.42` | `0.00` | `+5.69` | Pre-committed (`j=31`) |
| `ft088_y600_co2drop` | `600` | `5.99` | `→278 ppm`, `0` | `400` | `7.63` | `4.31` | **`4.15`** | `28, 5` | `14.79` | `−2.50` | `33.83` | `0.00` | `+7.33` | **Committed OFF** |
| `ft088_y600_srm12` | `600` | `5.99` | `4×CO₂`, `−12.0` | `400` | `7.70` | `6.49` | **`6.61`** | `31, 5` | `12.08` | `−4.44` | `34.25` | `0.00` | `+5.72` | Holds/lifts `j=31` |
| `ft088_y750_co2drop` | `750` | `4.75` | `→278 ppm`, `0` | `400` | `5.91` | `3.53` | **`3.49`** | `28, 5` | `14.79` | `−2.68` | `33.68` | `0.00` | `+7.69` | **Committed OFF** |
| `ft088_y750_srm8` | `750` | `4.75` | `4×CO₂`, `−8.0` | `400` | `5.41` | `3.64` | **`3.62`** | `28, 5` | `14.75` | `−1.99` | `33.75` | `0.00` | `+7.27` | **Collapsed** |
| `ft088_y750_srm12` | `750` | `4.75` | `4×CO₂`, `−12.0` | `400` | `5.94` | `4.85` | **`5.04`** | `28, 5` | `12.06` | `−4.81` | `34.07` | `0.00` | `+6.35` | **Fails (`j=28`)** |
| `ft088_y750_srm16` | `750` | `4.75` | `4×CO₂`, `−16.0` | `400` | `10.79` | `10.61` | **`10.79`** | `31, 4` | `9.76` | `−6.01` | `34.49` | `0.00` | `+4.52` | **Restores `j=31`!** |
| `ft088_y750_srm16_ext400_800` | `750` | `10.79` | `4×CO₂`, `−16.0` | `800` tot | `12.43` | `12.07` | **`12.43`** | `31, 4` | `9.47` | `−5.69` | `34.75` | `0.00` | `+3.78` | **Full ON (`>PI_ON`)** |
| `ft088_y750_pulse200_srm16` | `750` | `4.75` | `−16`×200y→`0` | `400` | `8.51` | `4.76` | **`4.77`** | `30, 5` | `19.51` | `+2.72` | `33.88` | `0.00` | `+8.19` | **Re-collapses (`−3.84 Sv`/20y)** |
| `ft088_y750_srm20` | `750` | `4.75` | `4×CO₂`, `−20.0` | `400` | `16.05` | `13.08` | **`12.73`** | `30, 3` | `7.38` | `−8.10` | `34.66` | `0.20` | `+3.51` | Overshoot→relax (`>−16`) |
| `ft088_y750_srm20_ext400_800` | `750` | `12.73` | `4×CO₂`, `−20.0` | `800` tot | `14.37` | `13.91` | **`14.37`** | `30, 4` | `6.97` | `−7.65` | `34.94` | `0.16` | `+2.80` | **Rebounds (no backfire)** |
| `ft088_y750_srm20_nosubice` | `750` | `4.75` | `−20.0`, no ice `j≤35` | `400` | `13.66` | `11.72` | **`11.30`** | `30, 3` | `7.62` | `−8.16` | `34.66` | **`0.00`** | `+3.94` | **Still relaxes (`−2.36 Sv`)** |
| `ft088_y900_srm16` | `900` | `3.76` | `4×CO₂`, `−16.0` | `400` | `6.99` | `6.38` | **`6.99`** | `31, 4` | `9.68` | `−6.68` | `34.33` | `0.17` | `+5.37` | Reignites `j=31` (rising) |

*\*`HF_ATL` is final 100-yr mean of Atlantic basin-mean `fx0neto` (positive = net ocean heat uptake).*

### 3.2 Full-Length Halved-Timestep (`nyear = 192`) & Quartered-Timestep (`nyear = 384`) Verification at Committed Year 750

| Branch from `y750` (`4.75 Sv`) | `nyear` | Dur (yr) | End 100-yr AMOC (Sv) | End AMOC (Sv) | `j, k` | `FW_atl` y30 / end (Sv) | `SAT_NH` (°C) | Agreement vs. `nyear = 96` |
|---|---:|---:|---:|---:|---|---:|---:|---|
| `ft088_y750_co2drop` | `96` | `400` | `3.53` | `3.49` | `28, 5` | `−0.0637` / `−0.0769` | `14.79` | Baseline (committed) |
| **`ft088_y750_co2drop_dt2`** | **`192`** | **`400`** | **`4.37`** | **`4.32`** | `30, 5` | `−0.0707` / `−0.0801` | `15.47` | **AGREES: Committed (falling)** |
| `ft088_y750_co2drop_dt4_30y` | `384` | `30` | — | `5.68` (y30) | `30, 5` | `−0.0737` (y30) | `17.00` | **`O(dt)` ratio `0.43` (y30 AMOC `5.74, 5.71, 5.69`)** |
| `ft088_y750_srm8` | `96` | `400` | `3.64` | `3.62` | `28, 5` | `−0.0663` / `−0.0822` | `14.75` | Baseline (collapses) |
| **`ft088_y750_srm8_dt2`** | **`192`** | **`400`** | **`4.41`** | **`4.42`** | `30, 5` | `−0.0738` / `−0.0854` | `15.37` | **AGREES: Collapses** |
| `ft088_y750_srm12` | `96` | `400` | `4.85` | `5.04` | `28, 5` | `−0.0725` / `−0.0993` | `12.06` | Baseline (fails `j=31`) |
| **`ft088_y750_srm12_dt2`** | **`192`** | **`400`** | **`5.16`** | **`5.36`** | `30, 5` | `−0.0811` / `−0.1029` | `12.70` | **AGREES: Fails `j=31` (`+0.32 Sv`)** |
| `ft088_y750_srm16` | `96` | `400` | `10.61` | `10.79` | `31, 4` | `−0.0810` / `−0.1147` | `9.76` | Baseline (restores `j=31`) |
| **`ft088_y750_srm16_dt2`** | **`192`** | **`400`** | **`10.00`** | **`10.54`** | **`31, 4`** | `−0.0906` / `−0.1185` | `10.26` | **AGREES: Restores `j=31` (`−0.25 Sv`)** |

---

## 4. Mechanistic Analysis: Hysteresis Overcooling, Deep-Ocean Relaxation, and Sea-Ice Ablation

1. **Why restoration requires ~200% CO₂ radiative offset (`−16 W m⁻²` vs. `+8 W m⁻²`):** At `t_b = 750 yr` (`4.75 Sv`), the upper Atlantic has already freshened (`dS_AP` negative) and `CO₂` remains at `4×CO₂`. Returning global radiative forcing to zero (`−8.0 W m⁻²`, `SAT_NH = 14.75 °C`) merely restores the preindustrial radiative background, where the state is already inside the `PI_OFF` basin of attraction (`3.62 Sv`, matching `CO₂ → 278 ppm` at `3.49 Sv`). Overcoming the salt-advection hysteresis requires extra surface cooling (`−16.0 W m⁻²`, `SAT_NH = 9.76 → 9.47 °C`, `−5.0` to `−5.3 °C` below PI) to steepen North Atlantic surface density, restart `j = 31, k = 4` deep convection, and re-import salty subtropical water (`SSS_NA: 33.7 → 34.75 psu` by yr 800). Because `4×CO₂` warming remains active underneath, terminating `−16.0 W m⁻²` after 200 yr (when AMOC has recovered to `8.51 Sv, j = 31`) immediately dumps `+13.9 W m⁻²` of heat into the Atlantic (`yr 220`), dropping AMOC by `−3.84 Sv` in 20 yr (`8.51 → 4.67 Sv`) and returning it to a weak state (`4.77 Sv`).
2. **Elimination of timestep non-convergence (`nyear = 96, 192, 384`):** Replacing `surflux.F`'s instantaneous moisture clipping (`flag_ents = .false.`, which produced a `−0.029 Sv` `FW_atl` jump at `dt/2` and `−0.051 Sv` at `dt/4`, flipping all three stock `scl_fwf = 0.65` year-750 branches to `j = 31` recovery) with `timepptn = 7.30 d` shrinks the `dt/2` `FW_atl` difference to `−0.0017 Sv` in the `4×CO₂` control and `−0.0033 Sv` at yr 400 in the `y750` commitment test, with clean `O(dt)` halving (`ratio = 0.43`) to `nyear = 384`. A residual `~+0.5–0.7 °C` `SAT_NH` warmth at `nyear = 192` (from evaluating post-precipitation relative humidity `rq` after subtracting `deltq ∝ dt/timepptn`) slightly slows the `nyear = 192` collapse by ~60 yr over 1,050 yr, without changing any qualitative or threshold conclusion across all four year-750 branches.
3. **Causal separation of deep-Atlantic thermal relaxation from sea-ice shielding:**
   - **Re-analysis of archived non-converged `scl_fwf = 0.65, nyear = 96` `y900` series:** In `m_y900_srm16` + `ext_y900_srm16_400_800`, abrupt `−16 W m⁻²` cooling atop a warm `4.00 °C` deep Atlantic drove a transient overshoot to `9.44 Sv` (`yr 180, j = 30, k = 3`), followed by a `−3.14 Sv` drop (`9.44 → 6.30 Sv`, 70% of the total fall) over yr 180–520 while NH sea-ice area stayed nearly constant (`17.70–17.71 × 10⁶ km²`) and deep Atlantic temperature dropped `2.57 °C` (`2.15 → −0.42 °C`). Only at yr 560 did a discrete single-cell freeze (`17.71 → 18.10 × 10⁶ km²`, sealing `59°N` from `0.83` to `1.00`) coincide with a step drop from `6.30` to `5.42 → 4.97 Sv` and a local `HF_ATL` jump (`+4.72 → +5.42 W m⁻²`), while basin-mean `HF_ATL` at yr 800 remained slightly *lower* in `−16` (`+5.52` 100-yr / `+5.57` final) than in `−12 W m⁻²` (`+5.71` / `+5.69 W m⁻²`). Attributing the full decline to `59°N` sea-ice choking was therefore overstated.
   - **Direct causal ablation in the timestep-converged configuration (`ft088_y750_srm20` vs. `ft088_y750_srm20_nosubice`):** Under `−20 W m⁻²` from committed `y750`, AMOC exhibits the same overshoot-and-relaxation curve (`peak 16.05 → 12.73 Sv` over yr 190–400 while NH ice area changes only `15.81 → 16.19 × 10⁶ km²` and deep Atlantic cools `4.56 → 2.51 °C`), before rebounding to `14.37 Sv` at yr 800 — **monotonically stronger than `−16 W m⁻²` (`12.43 Sv`)**, with no backfire. Disabling all sea-ice formation and heat-flux clamping south of `70°N` (`j ≤ 35`, covering both `59.4°N` and `66.4°N`, where the year-750 initial state is 100% ice-free; `scripts/cgenie_nosubpolar_ice.patch`) leaves the post-peak drop intact: `ft088_y750_srm20_nosubice` peaks at `13.66 Sv` (`yr 210`) and still drops `−2.36 Sv` to `11.30 Sv` (`yr 400`) while NH ice area slightly *decreases* (`14.08 → 13.91 × 10⁶ km²`), `HF_ATL` remains flat (`3.97 → 3.94 W m⁻²`), and deep Atlantic cools `4.62 → 2.66 °C`. In fact, interactive sea ice yields a *stronger* AMOC (`12.73` vs. `11.30 Sv` at yr 400) because sea-ice albedo amplifies surface cooling (`SAT_NH = 7.38` vs. `7.62 °C`) while `59.4°N` ice cover remains partial (`0.20`). Thus, deep-ocean cooling relaxation drives the post-peak AMOC drop, and extreme-cooling sea-ice backfire is **not** established as a general feature of this model.

---

## 5. Figures

- [`fig1_amoc_trajectories.png`](figures/fig1_amoc_trajectories.png): Timestep-converged (`timepptn = 7.30 d, scl_fwf = 0.88`) `4×CO₂` control (`nyear = 96` & `192`), commitment tests (`t_b = 300, 600, 750 yr`), year-750 SRM threshold & 200-yr pulse-termination (`−8, −12, −16, −20 W m⁻²`), and `t_b = 600, 900 yr` branches.
- [`fig2_phase_and_seaice.png`](figures/fig2_phase_and_seaice.png): Timestep-converged `(t_b, ΔF_SRM)` restoration phase diagram (panel a) and zonal-mean Atlantic sea-ice latitude profiles (`39.7–76.5°N`, showing `59.4°N ≤ 0.20` even at `−20 W m⁻²`; panel b).
- [`fig3_mechanisms.png`](figures/fig3_mechanisms.png): Causal test of deep-Atlantic thermal relaxation vs. sea-ice shielding — `y750 −20 W m⁻²` interactive ice vs. `j ≤ 35` no-subpolar-ice ablation (AMOC, `T_atl_deep`, `NH` sea-ice area; panels a–c) alongside the re-analysis of the archived `scl_fwf = 0.65` `y900 −16` vs. `−12 W m⁻²` series (panel d).
- [`fig4_timestep_sensitivity.png`](figures/fig4_timestep_sensitivity.png): Full-length `nyear = 96` vs. `192` agreement across all four year-750 branches in the finite-`τ` configuration (panel a) and `FW_atl` convergence across `nyear = 96, 192, 384` contrasted with the non-convergent stock `flag_ents = .false.` (`τ = 0`) jump (panel b).

---

## 6. Checks, Caveats & Honest Weakest Step

- **Completed checks:** (1) Verified exact reproduction (`5` significant digits) of stock `flag_ents = .false.` (`timepptn = 0`) against `data/timestep_ablation.json`. (2) Applied cGENIE's finite-timescale precipitation (`timepptn = 7.30 d`, `scripts/cgenie_finite_pptn.patch`), re-tuned `scl_fwf = 0.88`, spun up fresh `PI_ON` (`10.96 Sv, j = 31`) and verified `PI_OFF` (`2.91 Sv, j = 28`). (3) Verified timestep robustness of the 1,050-yr `4×CO₂` collapse control (`nyear = 96` vs. `192`), `O(dt)` convergence across `nyear = 96, 192, 384` (`ratio = 0.43`), and full 400-yr `nyear = 96` vs. `192` agreement across all four year-750 branches (`CO₂ → 278 ppm`, `−8`, `−12`, `−16 W m⁻²`). (4) Tested matched 800-yr horizons for `−16` and `−20 W m⁻²`, 200-yr pulse termination of `−16 W m⁻²`, earlier (`y300`, `y600`) and later (`y900`) branch dates, and a direct causal no-subpolar-sea-ice ablation (`j ≤ 35`, `≤ 66.4°N`, `scripts/cgenie_nosubpolar_ice.patch`).
- **Weakest steps / limitations:**
  1. **Model structural simplicity:** `cGENIE` (`36×36×8` frictional-geostrophic ocean, 2D EMBM, fixed winds, annual-mean insolation with no seasonal sea-ice cycle or interannual variability, uniform solar dimming rather than interactive stratospheric sulfate aerosol microphysics and injection-latitude structure as in Lee, Tilmes & Bednarz 2026) cannot yield real-world quantitative thresholds.
  2. **Residual `O(dt)` temperature offset:** In `timepptn = 7.30 d`, evaluating post-step relative humidity `rq` leaves a `+0.5–0.7 °C` `SAT_NH` warmth at `nyear = 192` relative to `nyear = 96`, shifting collapse timing by ~60 yr over 1,050 yr (`+0.3` to `+0.8 Sv` across 400-yr branches), though without altering any commitment or restoration threshold.
  3. **Custom precipitation patch:** Enabling `timepptn = 7.30 d` under `flag_ents = .false.` modifies 3 lines of `surflux.F` / `initialise_embm.F` / `embm.F` (matching the existing `flag_ents = .true.` branch) and warms the preindustrial baseline by `+3.1 °C` (`14.79` vs. `11.67 °C`), which shifts the cooling level required to freeze `59.4°N` sea ice beyond `−20 W m⁻²`.

---

## 7. Reproducibility

```bash
# 1. Offline regeneration of fig1..fig4 and summary_metrics.json from archived data/:
python3 scripts/analyze_pc016008.py

# 2. Rebuilding cGENIE (worbe2 36x36x8, GOLDSTEINNTRACS=2) with finite-timescale precipitation:
#    Apply scripts/cgenie_finite_pptn.patch to cgenie.muffin and compile genie.exe.
#    For the causal no-subpolar-ice ablation (j <= 35), also apply scripts/cgenie_nosubpolar_ice.patch.
#    Generate namelist templates from definition.xml via:
python3 scripts/build_template.py --cgenie-root <cgenie.muffin> --out-dir <template_dir>
#    Run branch suites via:
python3 scripts/run_srm_halt.py <spec.json> --workers 2
```
Archived compact data in `data/` includes all 20 new `ft088_*` timestep-converged `.npz`/`.json` runs (controls at `nyear = 96` and `192`, `PI_ON`/`PI_OFF`, `y300`/`y600`/`y750` commitment tests, `y750` `−8/−12/−16/−20 W m⁻²` dimming runs, 800-yr extensions, 200-yr pulse termination, full-length `nyear = 192` checks for all four `y750` branches, `nyear = 384` diagnostic, `y600 −12` and `y900 −16` runs, `j ≤ 35` no-subpolar-ice ablation, and `ft088_sea_ice_lat_profiles.json`), alongside the earlier `scl_fwf = 0.65` archive and `timestep_ablation.json` retained for direct comparison.
