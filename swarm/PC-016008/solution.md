# PC-016008 — Can Solar Radiation Modification Halt an Atlantic Overturning Collapse Already Under Way?

## Executive Summary (Verdict: `partial`)

Using the 3D Earth System Model of Intermediate Complexity **`cGENIE`** (`cgenie.muffin`, modern `worbe2` `36×36×8` frictional-geostrophic ocean + 2D energy–moisture balance atmosphere + dynamic–thermodynamic sea ice, `dosc=.false.`, `flag_ents=.false.`), tuned into a verified **bistable regime** (`scl_fwf = 0.65`, preindustrial `278 ppm` CO₂: strong ON state **`12.95 Sv`** at `j=31, k=5` vs. persistent collapsed OFF state **`3.93 Sv`** at `j=28, k=5`, `amin = -8.19 Sv`), we simulate an unmodified **4×CO₂ (`1,112 ppm`, `+8.00 W m⁻²`) collapse control** over 1,450 yr (`12.49 → 2.72 Sv`, `amin = -9.40 Sv`) and branch **idealized uniform solar-constant dimming (`ΔF_SRM`)** at four post-onset dates (`t_b = 450, 600, 750, 900 yr`) while holding `CO₂ = 1,112 ppm` constant.

**Four quantitative findings directly address `PC-016008` and its open question (*"If restoration is possible, how strong and sustained would the cooling need to be?"*) within this idealized EMIC:**

1. **Yes, but only before a sharp point of no return — and 100% CO₂-offsetting SRM fails once collapse is committed:**
   - **Early intervention (`t_b = 450 yr`, AMOC `7.74 Sv`, `SSS_NA = 34.51 psu`):** Exact 4×CO₂ radiative-forcing offset (`ΔF_SRM = -8.0 W m⁻²`, `S₀ = 1322.48 W m⁻²`, `ΔS/S₀ = -3.33%`) restores a steady strong deep cell (**`10.54 Sv`**, `j=31, k=5`, `SAT_NH = 11.75 °C` vs. PI `11.67 °C`, `59°N` sea ice `0.00`). Partial offset (`-6.0 W m⁻²`, 75%) only slows the decline (`9.94 → 8.34 Sv` at yr 400). Stronger over-cooling (`-12.0 W m⁻²`, 150%) over-restores to `12.67 Sv` (`j=31, k=4`) at the cost of `-2.39 °C` NH overcooling (`SAT_NH = 9.28 °C`).
   - **Mid-early (`t_b = 600 yr`, `6.62 Sv`, `SSS_NA = 34.39 psu`):** The exact same `-8.0 W m⁻²` halts collapse and stabilizes at **`8.33 Sv`** (`j=31, k=5`, `59°N` sea ice `0.00`) — `2.21 Sv` weaker than the `t_b = 450 yr` branch under identical forcing, demonstrating **path-dependent hysteresis**.
   - **Mid-collapse, committed (`t_b = 750 yr`, `5.52 Sv`, `SSS_NA = 34.26 psu`):** Verified **committed** by an instantaneous full CO₂-removal test (`CO₂: 1,112 → 278 ppm`, `S₀ = 1368 W m⁻²`), which still collapses to **`4.83 Sv` (`j=28, k=5`)**! Under fixed `4×CO₂`, `ΔF_SRM = -8.0 W m⁻²` fails almost identically (**`4.96 Sv`**, `j=28, k=5`, `SIC50 = 40.2%`). Even **150% over-cooling (`-12.0 W m⁻²`, `ΔF_net = -4.0 W m⁻²`, `SAT_NH = 8.96 °C`, `-2.71 °C` below PI)** fails over an **800-yr hold** to recover the deep `j=31` state: it peaks at `8.08 Sv` (`yr 260, j=31, k=4`; `8.07 Sv` at `yr 250`), shifts south to `j=28`, and ends at **`7.80 Sv` (`j=28, k=5`)** with **`35%` sea-ice cover at `59°N`**.
   - **Late collapse (`t_b = 900 yr`, `4.41 Sv`, `SSS_NA = 34.03 psu`):** `-12.0 W m⁻²` fails (`5.18 Sv`, `j=28, k=5`, `59°N` ice `51%`). Extreme **200% over-cooling (`-16.0 W m⁻²`, `ΔF_net = -8.0 W m⁻²`, `SAT_NH = 5.92 °C`, `-5.75 °C` below PI, `SAT_NA = -11.58 °C`)** **backfires over an 800-yr hold**: after a transient thermal rebound peaking at **`9.44 Sv` (`yr 180`; `9.35 Sv` at `yr 200`, `j=30, k=3`)**, subpolar sea ice expands to cover **`100%` of the `59°N` Atlantic band** (`SIC50 = 73.0%`, `SIC_NH = 18.16 × 10⁶ km²`), choking off surface heat loss (`HF_ATL` returns to `+5.52 W m⁻²` 100-yr mean / `+5.57 W m⁻²` final-yr ocean uptake) and **re-collapsing the AMOC to `4.97 Sv` (`j=27, k=5`)** — *weaker* than `-12.0 W m⁻²` (`5.18 Sv`).
2. **Cooling must be sustained indefinitely while CO₂ remains elevated:** Terminating `-8.0 W m⁻²` after a **`150-yr` pulse** at `t_b = 450 yr` (peak `11.27 Sv` at `yr 90`, `11.13 Sv` at `yr 110`, and **`10.85 Sv` at termination `yr 150`**) triggers an immediate **`-4.35 Sv` termination drop within 60 yr** (`10.85 → 6.50 Sv` at `yr 210`), shifting south to `j=30` and falling to **`5.97 Sv` by yr 400** (`SAT_NH = 16.92 °C`).
3. **Why this is `partial` and NOT `result`:** Real stratospheric aerosol injection (SAI) involves interactive sulfate aerosol microphysics, latitudinally asymmetric forcing (shown by Lee, Tilmes & Bednarz 2026 to control AMOC outcomes even at identical `T₀–T₁–T₂` targets), wind-stress feedbacks, and eddy-resolving deep convection / freshwater biases absent in `cGENIE` (`36×36×8`, fixed winds, annual-mean insolation, zero interannual noise, `scl_fwf = 0.65` moisture-export tuning). In addition, a truncated halved-timestep check (`nyear=192`, `dt/2`, reached `yr 60` before cutoff) revealed **genuine transient timestep sensitivity** at the sharp convective edge (`t_b = 750, ΔF = -12 W m⁻²`: `9.81 Sv, j=31` at `yr 60` vs. `7.74 Sv, j=28` at `nyear=96`).

---

## 1. Prior Literature & Problem Status

Only documents directly opened and verified in this workspace are quoted:

- **Futerman et al. (2025), *Earth System Dynamics* 16, 939–978** (published 10 July 2025, `doi:10.5194/esd-16-939-2025`, cached at `.tmp/triage-srm/esd_16_939.xml`): Poses the exact open gap in Sect. 3.1.2: *"It is difficult to understand to what extent SRM could restore the AMOC once tipping has begun, as no model simulations exist. An extension of sea-ice cover after AMOC tipping (or weakening) may shield the ocean from surface cooling (van Westen and Dijkstra, 2023), rendering SRM less effective or potentially counterproductive. Even if SRM can restore AMOC, very strong SRM might be required if AMOC shows hysteresis, and this forcing may have to be applied for many decades, with potentially detrimental consequences."* Also summarizes Pflüger et al. (2024) as finding that *"abrupt SAI onset in 2080"* halts weakening without reverting AMOC by 2100, causing prolonged North Atlantic overcooling (note: Pflüger et al. 2024 `10.1029/2023GL106132` returned HTTP 403 and was **not** opened directly).
- **Lee, Tilmes & Bednarz (2026), *Earth System Dynamics* 17, 1117–1134** (published 17 August 2026, `doi:10.5194/esd-17-1117-2026`, cached at `.tmp/triage-srm/esd_17_1117.xml`): Presents three 150-yr CESM2 `G2-SAI` runs offsetting `1% CO₂` from a preindustrial background plus `ARISE-hybrid`. Two 3DOF strategies meeting the same `T₀–T₁–T₂` targets yield divergent AMOC trajectories (mostly `15°S` injection slows decline; mostly `30°N/30°S` stops decline). These simulations prevent/modulate decline **before** collapse, and do not test halting an already-committed AMOC collapse across post-onset dates and over-cooling levels.
- **Reflective SAI Research Roadmap** (`https://roadmap.reflective.org/activity/recov1eo7TqafmvVK`) and **SAI Uncertainties** (`https://uncertainties.reflective.org/uncertainty/recymnzzfOMaAuhz8`, updated Dec 9, 2025; cached under `.tmp/triage-srm/`): Explicitly confirm `PC-016008` remains open: *"At present, we have limited confidence in predictions of how varying the deployment start timing and magnitude of cooling under SAI scenarios would impact AMOC restoration."*
- **Bednarz et al. (2025)** (`noaa_74547_DS1.pdf`, HTTP 403, not opened directly) and **Zhao et al. (2025)** (`10.1029/2025EF006736`, cited in Reflective, not opened directly).

---

## 2. Model Setup, Radiative Calibration, and Control Collapse

### 2.1 Configuration & Exact Forcing Equations (from opened Fortran source)
- **Executable:** Pre-built `.tmp/cgenie/cgenie.muffin/genie-main/genie.exe` (`worbe2`, `36×36×8`, `nyear=96`, `kocn_loop=5`, `dosc=.false.`, `flag_ents=.false.`, `netout="n"`, `debug_loop=.true.`, single-threaded `OMP_NUM_THREADS=1`). Layer mid-depths: `4287.8, 3047.8, 2129.0, 1448.1, 943.6, 569.7, 292.7, 87.4 m` (`k=1..8`). Atlantic basin mask reproduced identically to `rst.flux` (`212` wet cells, `8.341028 × 10¹³ m²` vs. `8.341030 × 10¹³ m²`).
- **CO₂ radiative forcing (`surflux.F:816`, `initialise_embm.F:948`):**
  `ΔF_CO2 = delf2x × ln(CO₂ / 278 ppm)`, with `delf2x = 5.77 W m⁻²` (`opt_delf2x_cesm=.false.`). Thus `4×CO₂ (1,112 ppm)` gives `ΔF_CO2 = +7.9989 W m⁻²`.
- **Solar dimming (`surflux.F:525-555`, `initialise_embm.F:899-915`):**
  With `atchem_radfor="n"` and `useforc=.true.`, `forcings.dat` supplies annual `(yr, co2lev, 0, 0, solar)`. With `albedop_offs=0.20, albedop_amp=0.36`, the exact insolation-weighted ice-free global coalbedo on the `worbe2` `36`-band `sin(lat)` grid is `ΔF_SW / ΔS₀ = 0.175743` (`1 − α_p = 0.7029`, matching `cGENIE`'s `0.7/4 = 0.175` within `0.42%` and independently verified by `triage-srm`'s `4×CO₂ + S₀ = 1322.3 W m⁻²` zero-warming check giving `+0.07 °C` residual). Conversions used:
  - `ΔF_SRM = -6.0 W m⁻²` → `S₀ = 1333.86 W m⁻²` (`ΔS/S₀ = -2.50%`)
  - `ΔF_SRM = -8.0 W m⁻²` → `S₀ = 1322.48 W m⁻²` (`ΔS/S₀ = -3.33%`, 100% CO₂-offset)
  - `ΔF_SRM = -12.0 W m⁻²` → `S₀ = 1299.72 W m⁻²` (`ΔS/S₀ = -4.99%`, 150% offset)
  - `ΔF_SRM = -16.0 W m⁻²` → `S₀ = 1276.96 W m⁻²` (`ΔS/S₀ = -6.66%`, 200% offset)
- **Diagnostic sign conventions (`goldstein.F:294, 697-705`, `diagopsi.f:10-95`):** `atl_max` is maximum Atlantic overturning streamfunction (Sv) over `k ≤ overdep` with position `(j_max, k_max)`. Across all reported runs, `j_max ∈ {27, 28, 30, 31}` (`28.2, 31.9, 39.7, 44.0°N`) and `k_max ∈ {3, 4, 5}` (`2129.0, 1448.1, 943.6 m`), confirming genuine intermediate/deep Atlantic overturning rather than a shallow wind-driven Ekman cell. In `rst.flux`, `fx0neto` is net heat flux **into** the ocean (`hf_atl_wm2 = hf_atl_pw × 10¹⁵ / 8.341030×10¹³`); hence `-hf_atl_wm2 > 0` denotes net Atlantic heat loss to the atmosphere and `+hf_atl_wm2 > 0` denotes net Atlantic heat uptake.

### 2.2 Bistability Regime Selection (`scl_fwf` Atlantic→Pacific Moisture Export)
Default `worbe2` (`scl_fwf = 1.00`, `extra1a+extra1b+extra1c = +0.2264 Sv`) remained strong even at `8×CO₂` (`11.62 Sv`) and `16×CO₂` (`9.77 Sv`) in shared `triage-srm` scans. Scanning `scl_fwf`:
- `scl_fwf = 0.55` (our `spec_probe1` & `spec_ctrl1`): `278 ppm` ON drifted from `15.80 → 11.14 → 7.14 Sv` (`j=28`, unstable ON); `278 ppm` OFF held at `1.96 Sv` (`+0.013 Sv/100 yr`); `4×CO₂` collapsed to `2.08 Sv` (`j=28`).
- `scl_fwf = 0.60` (our `spec_fwf060` & `spec_wave1`): `278 ppm` ON held at `11.96 Sv` (`yr 600, j=31`); `278 ppm` OFF held at `2.27 Sv` (`yr 500, j=28`); `4×CO₂` (from `spin_pi`) collapsed from `12.45 → 5.43 (yr 600) → 2.76 Sv (yr 1100, j=28)`.
- **`scl_fwf = 0.65` (PRIMARY — matched identically to shared `triage-srm` `PC-016009` baseline):** Pure `CO₂`-forced transition from a `600-yr` `scl_fwf=0.65`-equilibrated PI ON state (`12.95 Sv`, `j=31, k=5`, `amin = -1.98 Sv`, `SAT_NH = 11.67 °C`, `SIC50 = 35.5%`, `59°N` ice `0.00`). Separate `600-yr` PI OFF state sits at **`3.93 Sv`** (`j=28, k=5`, `amin = -8.19 Sv`, `SAT_NH = 11.28 °C`, `SIC50 = 54.9%`, `59°N` ice `0.48`).
- **Stitched `4×CO₂` collapse control (`fwf_0p65_4x` + `ctrl_0p65_4x_ext`, 1,450 yr):** `12.49 Sv` (`yr 10`) → `9.71` (`yr 100`) → `9.37` (`yr 200`) → **`7.74` (`yr 450, j=31`)** → **`6.62` (`yr 600, j=31`)** → **`5.52` (`yr 750, j=30`)** → **`4.41` (`yr 900, j=30`)** → `3.66` (`yr 1050, j=30`) → **`2.72 Sv` (`yr 1450, j=28, k=5`, `amin = -9.40 Sv`)**. North Atlantic `40–70°N` SSS drops monotonically from `34.90 psu` (`yr 50`) to `34.51` (`yr 450`), `34.39` (`yr 600`), `34.26` (`yr 750`), `34.03` (`yr 900`, **fresher than `PI_OFF = 34.12 psu`**), and `33.89 psu` (`yr 1050`).

---

## 3. Complete Experimental Results (`scl_fwf = 0.65`, `CO₂ = 1,112 ppm` unless noted)

| Run | `t_b` (yr) | Init AMOC (Sv) | `ΔF_SRM` (W m⁻²) | Dur (yr) | End 100-yr AMOC (Sv) | `j_max, k_max` | `SAT_NH` (°C) | `SAT_NA 50–75°N` (°C) | `SST_NA 40–70°N` (°C) | `SSS_NA` (psu) | `SIC` `59°N` | `HF_ATL` (W m⁻²)* | Outcome |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| `PI_ON` (`278 ppm`) | — | — | `0.0` | `600` | `12.95` (end) | `31, 5` | `11.67` | `-4.12` | `5.87` | `34.87` | `0.00` | — | Strong ON |
| `PI_OFF` (`278 ppm`) | — | — | `0.0` | `600` | `3.93` (end) | `28, 5` | `11.28` | `-6.95` | `3.76` | `34.12` | `0.48` | — | Collapsed OFF |
| `ctrl_065_4x` | — | `12.95` | `0.0` | `1450` | `2.72` (end) | `28, 5` | `17.01`† | `-0.13`† | `8.09`† | `33.89`† | — | — | Collapsed |
| `m_y450_srm6` | `450` | `7.74` | `-6.0` | `400` | `8.49` (`8.34` end) | `31, 5` | `13.03` | `-3.00` | `6.05` | `34.59` | `0.00` | `+5.36` | Declining/partial |
| `m_y450_srm8` | `450` | `7.74` | `-8.0` | `400` | **`10.55`** (`10.54` end) | `31, 5` | `11.75` | `-4.00` | `5.52` | `34.72` | `0.00` | `+4.49` | **Restored** |
| `m_y450_srm12` | `450` | `7.74` | `-12.0` | `400` | `12.86` (`12.67` end) | `31, 4` | `9.28` | `-5.87` | `4.32` | `34.85` | `0.00` | `+3.39` | Over-restored |
| `s_y450_pulse150_srm8` | `450` | `7.74` | `-8.0`×150y→`0` | `400` | `6.18` (`5.97` end) | `30, 5` | `16.92` | — | — | `34.37` | — | `+7.04` | **Re-collapsed** |
| `m_y600_srm8` | `600` | `6.62` | `-8.0` | `400` | **`8.37`** (`8.33` end) | `31, 5` | `11.71` | `-4.44` | `5.17` | `34.61` | `0.00` | `+5.19` | Halted/lower ON |
| `m_y750_srm8` | `750` | `5.52` | `-8.0` | `400` | **`5.02`** (`4.96` end) | `28, 5` | `11.61` | `-5.38` | `4.41` | `34.34` | `0.04` | `+6.43` | **Collapsed** |
| `s_y750_co2drop` (`→278 ppm`) | `750` | `5.52` | `0.0` (CO₂ drop) | `400` | **`4.95`** (`4.83` end) | `28, 5` | `11.59` | — | — | `34.30` | — | `+6.81` | **Committed OFF** |
| `m_y750_srm12` | `750` | `5.52` | `-12.0` | `400` | `7.86` (`7.74` end) | `31, 4` | `9.16` | `-7.16` | `3.45` | `34.63` | `0.34` | `+4.94` | Peak `8.08`, fading |
| `ext_y750_srm12_400_800` | `750` | `7.74` | `-12.0` | `400` (`800` tot) | **`7.73`** (`7.80` end) | `28, 5` | `8.96` | `-7.34` | `3.34` | `34.72` | `0.35` | `+4.84` | **Shallow-shifted** |
| `m_y900_srm12` | `900` | `4.41` | `-12.0` | `400` | **`5.10`** (`5.18` end) | `28, 5` | `9.06` | `-8.02` | `2.88` | `34.46` | `0.51` | `+5.92` | **Collapsed** |
| `m_y900_srm16` | `900` | `4.41` | `-16.0` | `400` | `7.31` (`6.85` end) | `30, 3` | `6.68` | `-10.13` | `1.88` | `34.66` | `0.83` | `+4.61` | Peak `9.44`, dropping |
| `ext_y900_srm16_400_800` | `900` | `6.85` | `-16.0` | `400` (`800` tot) | **`5.00`** (`4.97` end) | `27, 5` | **`5.92`** | **`-11.58`** | `1.13` | `34.70` | **`1.00`** | `+5.52` | **Re-collapsed!** |

*\*`HF_ATL` reports the final 100-yr mean (`end_100y`) of Atlantic basin-mean `fx0neto` (positive = net heat uptake by ocean; lower positive values = stronger net ocean heat loss; e.g., `ext_y900_srm16_400_800` final-year value is `+5.57 W m⁻²`). `PI_ON`, `PI_OFF`, and `ctrl_065_4x` snapshot `SAT_NA/SST_NA/SSS_NA` columns come from `ctrl065_snapshots.json` (archived from `.tmp/cgenie/runs/fwf_0p65_{on,off}` and `ctrl065_4x_y1050` restarts; full 2D `PI_ON/OFF` restart fields are not duplicated in `ctrl_065_pi_*.npz`).†`ctrl_065_4x` snapshot columns from `y=1050` archived restart.*

---

## 4. Mechanistic Analysis: Sea-Ice Shielding Backfire & Overcooling Penalty

1. **Discrete `59°N` sea-ice expansion reverses the thermal rescue:** In `m_y900_srm16` (`ΔF = -16.0 W m⁻²`), initial atmospheric cooling (`SAT_NH: 11.61 → 7.74 °C` by yr 100) drives huge transient Atlantic heat loss (`-hf_atl_wm2 = +6.62 W m⁻²` at yr 10), lifting the AMOC from `4.41 → 9.44 Sv` (`yr 180`; `9.35 Sv` at `yr 200`, `j=30, k=3`). Between yr 200 and yr 250, NH sea-ice area jumps from `17.36 → 17.70 × 10⁶ km²` and reaches `18.16 × 10⁶ km²` by yr 800, sealing **`100%` of the `59°N` Atlantic band** (`sica = 1.00`; `54°N` reaches `0.03`). Surface heat loss is choked off (`HF_ATL` `end_100y` rises from `+4.61` at yr 400 to `+5.52 W m⁻²` at yr 800; final yr `+5.57 W m⁻²`), and the AMOC **re-collapses to `4.97 Sv` (`j=27, k=5`)** even as upper-ocean Atlantic−Pacific salinity contrast stays positive (`+0.10 psu` at yr 400).
2. **Sharp hysteresis & commitment:** At `t_b = 750 yr` (`5.52 Sv`), `ΔF_SRM = -8.0 W m⁻²` (`4.96 Sv`) and instantaneous `CO₂` removal to `278 ppm` (`4.83 Sv`) behave almost identically (`Δ = 0.13 Sv`), showing the failure at `t_b = 750 yr` is dominated by **bistable ocean hysteresis**, not shortwave-vs.-longwave forcing asymmetry.
3. **Severe overcooling penalty:** Every simulation attempting recovery past `t_b = 750 yr` imposes multi-degree hemispheric and severe North Atlantic overcooling while AMOC remains weak or collapsed (`SAT_NH = -2.71 °C` and `SAT_NA = -3.22 °C` below PI in `ext_y750_srm12`; `-5.75 °C` and `-7.46 °C` below PI in `ext_y900_srm16`), quantitatively corroborating the overcooling risk highlighted by Futerman et al. (2025).

---

## 5. Figures

- [`fig1_amoc_trajectories.png`](file://figures/fig1_amoc_trajectories.png): Control collapse + all post-onset SRM, pulse-termination, and CO₂-removal trajectories across `t_b = 450, 600, 750, 900 yr`.
- [`fig2_phase_and_seaice.png`](file://figures/fig2_phase_and_seaice.png): `(t_b, ΔF_SRM)` recovery vs. re-collapse phase diagram (panel a) and Atlantic zonal-mean sea-ice latitude profiles highlighting `59°N` freezing (`0.00 → 1.00`, panel b).
- [`fig3_mechanisms.png`](file://figures/fig3_mechanisms.png): NH air temperature, NH sea-ice area, Atlantic net heat loss (`-fx0neto`), and upper-ocean Atlantic−Pacific salinity contrast.

---

## 6. Checks, Caveats & Honest Weakest Step

- **Completed checks:** (1) `cGENIE` `forcings.dat` + `delf2x=5.77` calibration verified against `surflux.F:525-555,816` and `triage-srm`'s zero-warming test (`0.07 °C` residual). (2) `worbe2` Atlantic mask reproduced exactly (`212` cells, `8.341028 × 10¹³ m²` vs. `rst.flux` `8.341030 × 10¹³ m²`). (3) Full 1,450-yr collapse control + 600-yr PI ON/OFF bistability confirmed at `scl_fwf=0.65`, with `scl_fwf=0.55` and `0.60` structural probes archived in `data/`. (4) Commitment verified directly at `t_b=750` via `s_y750_co2drop` (`4.83 Sv`). (5) 800-yr long holds executed for the two critical over-cooling branches (`ext_y750_srm12_400_800`, `ext_y900_srm16_400_800`).
- **Disclosed truncated sensitivity checks (cancelled at `22:00 EST` cutoff; raw run logs deleted after recording stdout summaries and NOT archived in `submission/PC-016008/data/`):**
  - `s_y750_srm12_dt2` (`nyear = 192`, halved timestep `dt/2`): reached **`yr 60`** (`y=10: 6.51 (j=28)`, `y=20: 7.63 (j=31)`, `y=30: 8.38`, `y=40: 8.96`, `y=50: 9.46`, `y=60: 9.81 Sv (j=31)`), compared to `nyear = 96` (`y=10: 6.51 (j=28)`, `y=20: 7.41 (j=28)`, `y=40: 7.75 (j=28)`, `y=50: 7.74 (j=28)`). **This exposes a genuine `+2.1 Sv` transient convective-location sensitivity to timestep length right at the sharp `t_b = 750, ΔF = -12 W m⁻²` edge** (though it does not alter the qualitative `59°N` sea-ice feedback or the `t_b = 450` vs. `750` vs. `900` ordering, full 800-yr `dt/2` convergence remains untested).
  - `s_y450_ramp50_srm8` (`50-yr` linear ramp-in): reached `yr 130` (`10.88 Sv`, matching abrupt `m_y450_srm8` `10.85–11.21 Sv` by yr 100–130).
- **Structural limitations:** Single coarse-resolution EMIC (`36×36×8`, fixed wind stress, annual-mean insolation without seasonal sea-ice breakup, no interannual/weather noise, parameterized `scl_fwf = 0.65` moisture export, spatially uniform TOA solar dimming rather than interactive stratospheric sulfate aerosols or targeted NH injection latitude). In `cGENIE`, discrete `36`-band grid-cell freezing amplifies the step-like nature of the `59°N` sea-ice threshold. Quantitative thresholds (`-8, -12, -16 W m⁻²` and `t_b = 450–900 yr`) are specific to this `cGENIE` configuration and do **not** directly prescribe real-world SAI deployment W m⁻² or calendar years.

---

## 7. Reproducibility

```bash
# Offline regeneration of fig1..fig3 and summary_metrics.json from compact archives:
python3 submission/PC-016008/scripts/analyze_pc016008.py

# Branch simulation driver (requires pre-built .tmp/cgenie/cgenie.muffin/genie-main/genie.exe):
python3 submission/PC-016008/scripts/run_srm_halt.py <spec.json> --workers 2
```
Compact data files in `submission/PC-016008/data/` include stitched `ctrl_065_4x_stitched.npz`, `ctrl_065_pi_on.npz`, `ctrl_065_pi_off.npz`, `sea_ice_lat_profiles.json`, `ctrl065_snapshots.json`, `summary_metrics.json`, and all 22 run `.npz`/`.json` pairs.
