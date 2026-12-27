# PC-016016: Effect of Stratospheric Aerosol Cooling on Abrupt Permafrost Thaw and Microbial Self-Heating

**Proposed verdict:** `result` (scoped strictly to the 10-member CESM2-WACCM paired `ARISE-SAI-1.5` vs. `SSP2-4.5` archive, the calibrated OSCAR v3.0 / Turetsky-2020 5-landscape abrupt-thaw emulator driven by validated published scenarios + GeoMIP6-synthesized residual warming, the 0D Luke–Cox / Wieczorek ODE, and the 1D enthalpy-form Stefan ice-rich soil PDE conditioned on the prescribed 80-yr permafrost warming amplitude $\Delta T_{80}$; 3D coupled ESM simulations with prognostic thermokarst lakes, hydrology, snow, oxygen diffusion, and interactive microbial heat remain open).

---

## 1. Question, Prior Literature, and Answer Summary

### 1.1 Problem statement and `still_open`
- **Statement:** In a greenhouse-warmed climate with reflective stratospheric aerosols (SAI) added to limit warming, how do the onset and spatial extent of abrupt permafrost thaw (thermokarst collapse/lakes) change relative to the same emissions scenario without aerosols?
- **`still_open`:** *"If a proposed feedback from heat generated during microbial decomposition can cause rapid thaw across large areas of ice-rich permafrost, can cooling the surface reduce the chance of entering that regime?"*

### 1.2 Literature review (explicitly distinguishing opened/read vs. search-only)

**Opened and read directly (full XML/PDF/code):**
1. **Futerman et al. (2025)**, *Earth Syst. Dynam.* 16, 939–978 (`esd-16-939-2025.xml`, Sec. 2.6–2.6.3): Explicitly states *"While there has been no modelling study assessing the potential for SRM to avert the widespread and rapid decline envisioned under the permafrost 'collapse' scenario of Amstrong McKay et al. (2022), the fundamental driver of this tipping behaviour is surface temperature, and as such, we expect that reducing local temperatures using SRM would reduce the likelihood of this scenario."* Marks SRM effectiveness on abrupt thaw as *"Likely ineffective for abrupt thaw"* / *"unknown (???)"* in Table 1.
2. **Liu, Moore, & Chen (2023)**, *Earth Syst. Dynam.* 14, 39–53 (`esd-14-39-2023.xml`, PInc-PanTher, 6 CMIP6 ESMs, gradual thaw only): Between 2020 and 2100, circum-Arctic permafrost soil temperatures increase by **`7.2 ± 0.2` (SSP5-8.5), `3.3 ± 0.2` (SSP2-4.5), `3.5 ± 0.2` (G6solar), and `3.6 ± 0.3 °C` (G6sulfur)** (mean ± SE). Over 2020–2100 permafrost area declines by `9.2 ± 0.4`, `5.6 ± 0.4`, `5.8 ± 0.3`, and `6.1 ± 0.4 million km²`, mitigating area loss by ~39%, 37%, and 34% (and soil C loss from `81 ± 8 Pg` to `47 ± 6`, `37 ± 11`, and `43 ± 9 Pg`, i.e., 42%, 54%, and 47%). Annual mean soil T cools by `3.5 ± 0.2 °C` (G6solar) and `3.3 ± 0.4 °C` (G6sulfur) vs. SSP5-8.5. Explicitly omits abrupt thaw and thermokarst.
3. **Chen et al. (2023)**, *Earth Syst. Dynam.* 14, 55–79 (`esd-14-55-2023.xml`, 5 CMIP6 ESMs + anomaly-forcing CLM5): Mean annual near-surface air warming over the baseline `PF50%` region is about twice global-mean warming by 2080–2099 (rising above `0 °C` to `+0.5 ± 0.8 °C` under SSP5-8.5). Over the baseline `PF50%` region (2080–2099), G6sulfur exhibits **`+0.6 ± 0.6 °C` annual residual warming** vs. SSP2-4.5, with strong seasonality (**`+2.1 ± 0.8 °C` DJF**, **`+0.2 ± 0.5 °C` JJA**). Over northern Eurasia, 2 m soil temperature shows **`+0.8 ± 0.8 °C` (DJF)** and **`+0.6 ± 0.7 °C` (JJA)** residual warming in G6sulfur vs. SSP2-4.5 (CLM5: `+0.7 ± 0.7 °C` DJF, `+0.6 ± 0.5 °C` JJA). Remnant CLM5 permafrost (ALT ≤ 3 m) is `58%` (G6solar), `56%` (G6sulfur), `59%` (SSP2-4.5), and `26%` (SSP5-8.5).
4. **Businger et al. (2026)**, *Earth Syst. Dynam.* 17, 1779–1798 (`esd-17-1779-2026.xml`, 6 GeoMIP6 ESMs): Under equatorial G6sulfur vs. SSP2-4.5 (2080–2099), permafrost area is **`-1.08 × 10^6 km²`** (`5/6` models, CI `[-1.83, -0.43] × 10^6 km²`) vs. `+4.61 × 10^6 km²` relative to SSP5-8.5. Robust east–west summer thaw-depth dipole of **`+0.769 m`** (`6/6` models, `p = 0.002`, CI `[0.144, 1.033] m`): Eastern Hemisphere **`+0.491 m`** (`5/6` models) vs. Western Hemisphere **`-0.278 m`** (`3/6` models), driven by winter NAO+ (`+6.30 ± 3.35 hPa`, `+1.02 ± 1.10` index) and summer NAO− (`-0.61 ± 0.60`).
5. **Clarke, Huntingford, Ritchie, & Cox (2021)**, *Eur. Phys. J. Spec. Top.* 230, 3335–3341 (full 7-pp PDF from NORA + GitHub `josephjclarke/ContinuumCompostBomb`): 1D soil diffusion + exothermic respiration PDE **without** water–ice phase change and **without** carbon depletion; finds critical seasonal half-amplitude `~32.5 °C` at `κ = 0.16 W m⁻¹ K⁻¹`, `H = 0.4 m`, `λ = 10 W m⁻² K⁻¹`, `Π = 0.5 kgC m⁻² yr⁻¹`, `Q10 = 2.5`. **Erratum found:** Table 1 of the published PDF prints `A = 3.9 × 10^9 J (kg C)⁻¹`, whereas both thermochemistry and the authors' official GitHub code (`figure1.py`, `figure2.py`) use **`A = 3.9 × 10^7 J (kg C)⁻¹`** (a 100× typographical error in Table 1).
6. **Schädel et al. (2026)** repo `whrc/OSCAR_abrupt_postfire` (`core_fct/fct_process.py`, `input_data/parameters/Pars_{JSBACH,JULES_DR,JULES_SR,ORCHIDEE}_500_b.nc`, `results/Figure1_*.csv`, `FigureS6_*.csv`).

**Search-only / abstract-only (not opened in full; not quoted verbatim beyond verified summaries):**
- IPCC AR6 WGI Table 4.5 (Lee et al. 2021): 2081–2100 global mean surface air temperature vs. 1850–1900 best estimate [very likely range] of `4.4 °C [3.3–5.7 °C]` (`SSP5-8.5`) and `2.7 °C [2.1–3.5 °C]` (`SSP2-4.5`).
- Jones et al. (2013), Parker & Irvine (2018), Trisos et al. (2018): SAI termination shock timescales (1–2 yr stratospheric sulfate clearance, fast multi-year surface rebound ~3–10 yr).
- Morrison, Barnes, & Hurrell (2024), *Earth's Future* `10.1029/2023EF004151` (prevents local talik formation in ~1 million km²; search summary gives 1.1 M km² prevented + 0.3 M km² delayed).
- Zhao et al. (2025), *Earth's Future* `10.1029/2025EF006736` (SAI latitude strategies for tipping elements).
- Lee et al. (2019), *Earth's Future* `10.1029/2018EF001146` (permafrost under GLENS SAI and termination; no compost-bomb/self-heating); Lee et al. (2023) / Smith et al. (2022) (polar-targeted SAI).
- Luke & Cox (2011), *Eur. J. Soil Sci.* 62, 5–12; Wieczorek, Ashwin, Luke, & Cox (2011), *Proc. R. Soc. A* 467, 1243–1269 (key parameters verified across Clarke 2021 + Royal Society search snippets).
- Khvorostyanov et al. (2008a,b), *Tellus B* 60, 250–264 & 265–275 (1D Yedoma microbial heat model; no SAI).
- No paper up to Dec 2026 was found modeling **SAI + delayed cooling + termination shock on microbial self-heating / compost-bomb R-tipping**.

### 1.3 Executive answer (sharp, conditional, no overclaiming)

1. **Direct paired ESM evidence (`CESM2-WACCM` `ARISE-SAI-1.5` vs. `SSP2-4.5`, 10 members, 2050–2069):**
   - Multi-latitude SAI completely halts mean NH permafrost warming (`dT/dt = +0.0510 ± 0.0096` → **`-0.0006 ± 0.0144 °C yr⁻¹`** over 2035–2069), cools annual 2 m air temperature by **`-1.790 ± 0.259 °C`** (`TSOI_10cm`: **`-1.848 ± 0.276 °C`**; `10/10` members), lowers heterotrophic respiration `HR` by **`-14%`** (`-0.027 ± 0.005 kgC m⁻² yr⁻¹`), and prevents **`1.491 ± 0.228 million km²`** of deep-thaw/talik risk (`ALTMAX > 3.5 m`, `p = 1.3e-7`, `10/10` members).
   - **Two structural surprises:** (a) Unlike equatorial `G6sulfur` (`+0.769 m` east–west dipole, Businger et al. 2026), **`99.85%` of permafrost area** (`99.71%` of cells) has shallower `ALTMAX` under `ARISE-SAI-1.5`; the area-weighted raw mean `ALTMAX` dipole (`+1.346 ± 0.596 m`) is inflated by talik outliers, whereas **area-weighted median `ΔALTMAX` dipole is only `+0.026 m`** (unweighted `+0.039 m`; capped `[-5, 5] m`: area-weighted `+0.317 m`, unweighted `+0.152 m`; talik-fraction difference `2.3 pp`). (b) Because `ARISE-SAI-1.5` cools winter (`-2.70 °C`) more than summer (`-1.27 °C`), **seasonal half-amplitude *increases* by `+0.63 °C` (`+0.87 °C` in Yedoma `TSOI_10cm`)** — the opposite sign to `G6sulfur` — yet Yedoma `TSOI_10cm` **JJA mean drops `-1.18 °C` and July peak drops `-1.21 °C`**, reducing self-heating by `38%` in direct 1D PDE forcing.

2. **Abrupt thermokarst thaw extent & onset (`OSCAR v3.0 / Turetsky-2020`, 4 LSMs × 500 MC = 2,000 sets; validated `CO2 RMSE = 0.0000 GtCO2 yr⁻¹` vs. Schädel et al. 2026):**
   - Relative to `SSP5-8.5` (`+0.340 M km²` active-area growth 2025→2100; `0.601 [0.374, 0.822] M km²` in 2100; `0.35 M km²` crossed in **2042**; Yedoma `0.03 M km²` in **2053**), `SSP2-4.5` avoids **47.2%** (onset **2053**, Yedoma **2078**).
   - **Equatorial `G6sulfur` (scenario-synthesized from Chen et al. 2023)** avoids only **37.1% [27.8–47.2%]** (`0.475 [0.294, 0.651] M km²`, onset **2047** — losing **10.1 pp** and **6 yr** vs. `SSP2-4.5`). Under the **east–west dipole** (Businger et al. 2026), global active area improves slightly (`0.455 M km²`, 43.0% avoided), **but Siberian-dominated Yedoma (`85%` East) crosses `0.03 M km²` in 2066 — erasing 12 yr (48%) of `SSP2-4.5`'s 25-yr delay.**
   - **Polar-targeted SAI (`1.5 °C`)** avoids **90.7%** (`0.293 [0.184, 0.403] M km²`; never crosses `0.35 M km²` or Yedoma `0.03 M km²` by 2130).
   - **Delay penalty & irreversibility:** Delaying `1.5 °C` SAI to 2060 (`Delayed_SAI_2060_to_1p5C`) cuts avoided growth from `90.7%` to **`45.4%`** (`0.447 M km²` irreversible vs. `0.274 M km²` raw reversible polynomial — **`+0.174 M km²` (+63%) locked-in thermokarst**). Abrupt **2070 termination (`τ = 5 yr`)** cuts avoidance to **`0.1%`**.

3. **Direct answer to `still_open` (Can surface cooling reduce entry into microbial self-heating / compost-bomb runaway?):**
   **YES — conditionally, and with baseline risk strongly dependent on the `SSP5-8.5` permafrost warming amplitude $\Delta T_{80}$:**
   - **Thermochemical gate:** Standard NIST enthalpies give **`A_aer = 38.89 MJ (kg C)⁻¹`** (aerobic glucose oxidation) vs. **`A_meth = 1.83 MJ (kg C)⁻¹`** (gas-phase anaerobic methanogenesis; `3.26 MJ (kg C)⁻¹` aqueous) — a **21.3×** drop. Purely anaerobic methanogenic permafrost **cannot** undergo compost-bomb R-tipping (`0D r_c = 8.13 °C yr⁻¹`, `92×` higher than aerobic `0.088 °C yr⁻¹`; `1D Δz_self = 0.00 m`, `ΔT_self ≤ 0.18 °C` across all scenarios).
   - **Phase-change gate (re-evaluating Clarke et al. 2021):** Adding ground-ice latent heat (`184 MJ m⁻³` at `θ_ice = 0.55` vs. sensible heat ~20 MJ m⁻³) **invalidates** Clarke et al.'s *"second-order"* assumption: critical seasonal half-amplitude jumps from **`32.2 °C`** (no ice, reproducing Clarke Fig. 1) to **`49.7 °C`** (`Ta0 = 0 °C`) and **`58.2–60.7 °C`** (`Ta0 = -4 °C`, `θ_ice = 0.55–0.70`) — pushing realistic Arctic/Siberian seasonal cycles (`18–30 °C`) out of the pure seasonal-cycle compost-bomb regime.
   - **Sustained pre-onset surface cooling eliminates 1D self-heating in our idealized ensemble, while baseline `SSP5-8.5` risk depends strongly on the 80-yr permafrost warming amplitude $\Delta T_{80}$:**
     - In the **0D Wieczorek model**, sustained SAI (`0.005–0.02 °C yr⁻¹`) stays well below `r_c = 0.063–0.192 °C yr⁻¹`, preventing tipping even in the `sensitive` (`β = 0.82`) archetype that tips under both `SSP5-8.5` and `SSP2-4.5`.
     - In the **1D `L = 40 m` enthalpy-Stefan PDE** (`n = 24` literature-bounded drained/partially-drained Yedoma LHS draws, 2020–2105), **all sustained cooling pathways** (`SSP2-4.5`, `G6sulfur_Eurasia`, two warmer-summer `G6sulfur` checks, `Polar_SAI`, `Delayed_SAI_2050`) give **`0/24` (`0%`)** with `ΔT_self > 5 °C` (or `> 2 °C` or `Δz_self > 0.5 m`), whereas the unmitigated `SSP5-8.5` fraction rises strongly with $\Delta T_{80}$ (2020–2100 permafrost warming):
       - **`ΔT_80 = 5.0 °C`** (lower AR6 range): **`1/24` (`4.2%`)** over 2020–2105 (`0/24` by 2100).
       - **`ΔT_80 = 6.0 °C`** (near OSCAR `SSP5-8.5 × w_clim_pf`, `6.08–6.23 °C`): **`2/24` (`8.3%`, `#1, #23`)** over 2020–2105 (`1/24` by 2100); draws `#6` and `#22` drop from `5.84` and `31.46 °C` (at `8 °C`) to **`0.48 °C`** and **`1.22 °C` by 2100 (`1.50 °C` by 2105)**. Exact OSCAR-amplified forcing gives **`2/24`** (Eurasia `×1.86`) and **`2/24` raw / `4/24` incl. stiff runaway** (NH mean `×1.905`).
       - **`ΔT_80 = 7.2 °C`** (Liu et al. 2023 6-ESM circum-Arctic soil mean `7.2 ± 0.2 °C`): **`4/24` (`16.7%`, `#1, #2, #22, #23`)** — all four igniting by 2100.
       - **`ΔT_80 = 8.0 °C`** (upper-end CMIP6/AR6 baseline): **`4/24` (`16.7%`) raw `> 5 °C` (`5/24` [`20.8%`] including stiff runaway draw `#2`)**, `7/24` (`29.2%`) with `Δz_self > 0.5 m`, and `8/24` (`33.3%`) with `Q_bio > 1 W m⁻²`.
       - **`ΔT_80 = 9.0 °C`** (upper edge of AR6 very likely range): **`6/24` (`25.0%`) raw / `7/24` (`29.2%`) incl. runaway**.
       - An independent larger-sample check (`n = 64`, `seed = 123`) confirms the same steep amplitude dependence: `0/64` under `SSP2-4.5` and `G6sulfur_Eurasia`, vs. `0/64 (0.0%)` at `5.0 °C`, **`1/64 (1.6%)`** at `6.0 °C`, **`7/64 (10.9%)`** at `7.2 °C`, **`12/64 (18.8%)`** at `8.0 °C`, and **`23/64 (35.9%)`** at `9.0 °C` (`Termination_2070`: `1/64`, `8/64`, `12/64` at `6.0`, `7.2`, `8.0 °C`).
     - For the deterministic **`boreal_peatland_margin`** column (`T0 = -2 °C`, `h_org = z_ox = 1.0 m`, `C = 65 kgC m⁻³`), `Polar_SAI` / `G6sulfur_Eurasia` limit thaw to **`0.48–0.66 m`** (`Δz_self ≤ 0.01 m`, `C_lost = 20.8–25.7 kgC m⁻²`), whereas `SSP5-8.5` triggers a deep biogenic talik across the full warming range: **`5.25 m` (`Δz = +2.38 m`, `ΔT = 4.79 °C`)** at `ΔT_80 = 6.0 °C`, **`7.13 m` (`+2.95 m`, `7.64 °C`)** at `7.2 °C`, and **`8.22 m` (`+3.25 m`, `8.27 °C`, `C_lost = 197.3 kgC m⁻²`)** at `8.0 °C`.
   - **Critical caveat 1 — Termination-shock R-tipping paradox:** Abrupt 2070 SAI termination (`τ = 5 yr`) **completely removes the protection at every warming amplitude** — in the `n = 24` 1D LHS, `Termination_2070` triggers the exact same runaway-inclusive draws as unmitigated `SSP5-8.5` across all amplitudes (`1/24` at `5 °C`, `2/24` at `6 °C`, `4/24` at `6.23–7.2 °C`, `5/24` at `8 °C` [raw `5/24` vs. `4/24`], `7/24` at `9 °C`). Moreover, termination can **amplify peak self-heating above unmitigated `SSP5-8.5`** because prior cooling preserves labile soil carbon until the fast post-termination warming spike (`0.3–0.8 °C yr⁻¹`): this amplification is demonstrated robustly in **0D**, where `moderate (β=0.60, r_c=0.154 °C yr⁻¹)` and `fastC (τ_C=50 yr, r_c=0.192 °C yr⁻¹)` **never tip on `SSP5-8.5` yet DO tip within `3.3–8.9 yr` of 2070 termination**, and in clean (non-truncated) **1D regimes** `fast_aerobic_yedoma` (`2.32` vs. `2.23 °C` at `6 °C`; `4.90` vs. `4.36 °C` at `7.2 °C`; `5.11` vs. `4.53 °C` at `8 °C`), `drained_aerobic_yedoma` (`2.78` vs. `2.65 °C` at `7.2 °C`; `2.92` vs. `2.74 °C` at `8 °C`), and `boreal_peatland_margin` (`7.74` vs. `7.64 °C` at `7.2 °C`; `8.43` vs. `8.27 °C` at `8 °C`).
   - **Critical caveat 2 — Narrow post-onset arrest window:** In 0D (`r = 0.15 °C yr⁻¹`, `β = 0.746`, `τ_cool = 1 yr`), once the trajectory passes **`1.07 yr` before `ΔT = 15 °C`** (`ΔT_excess = 12.88 °C`), even `40 °C` rapid cooling fails to arrest runaway.

---

## 2. Direct Paired ESM Analysis: CESM2-WACCM `ARISE-SAI-1.5` vs. `SSP2-4.5`

**Data source (open AWS S3, HTTP 200, no auth):** `s3://ncar-cesm2-arise/` — all 10 matched members (`001–010`), monthly CLM5 `ALTMAX`, `TSA`, `TSOI_10CM`, `FSNO`, `HR`, restricted to `lat ≥ 45°N`, area-weighted by `area × landfrac`. Note: members `006–010` in `SSP2-4.5` end at `2069-12` and `008–010` in `ARISE-SAI-1.5` end at `2070-12`, so all 10 pairs are sliced to `2015–2069` (`SSP2-4.5`) and `2035–2069` (`ARISE-SAI-1.5`). Baseline permafrost mask (`2015–2034` ensemble-mean `ALTMAX < 3.5 m`, valid soil): **`NH_PF = 10.712 M km²`** (`2,386` cells; sensitivity: `<3 m`: `10.304`, `<5 m`: `11.644`, `MAAT < -4.38 °C`: `11.195 M km²`), split into `Eurasia_PF (0–180°E) = 6.000`, `Yedoma_Siberia_PF (90–180°E, 60–75°N) = 3.907`, and `NAmerica_PF (180–360°E) = 4.711 M km²`.

### Table 1: Paired `ARISE-SAI-1.5 − SSP2-4.5` anomalies (2050–2069, 10 members, 95% t-CI)

| Region | ΔTSA ann (°C) | ΔTSA DJF (°C) | ΔTSA JJA (°C) | ΔTSA amp (°C) | ΔTSOI_10cm ann / amp (°C) | ΔALTMAX>3.5 m (M km²) | ΔHR (kgC m⁻² yr⁻¹) |
|---|---|---|---|---|---|---|---|
| **NH_PF** (10.71 M km²) | −1.790 ± 0.259 | −2.702 ± 0.446 | −1.273 ± 0.181 | +0.634 ± 0.218 | −1.848 ± 0.276 / +0.631 ± 0.148 | −1.491 ± 0.228 | −0.027 ± 0.005 |
| **Eurasia_PF** (6.00) | −1.618 ± 0.295 | −2.380 ± 0.534 | −1.183 ± 0.229 | +0.566 ± 0.302 | −1.690 ± 0.286 / +0.696 ± 0.179 | −0.775 ± 0.149 | −0.031 ± 0.007 |
| **Yedoma_Sib.** (3.91) | −1.741 ± 0.324 | −2.610 ± 0.601 | −1.227 ± 0.324 | +0.636 ± 0.292 | −1.844 ± 0.317 / +0.867 ± 0.141 | −0.496 ± 0.097 | −0.040 ± 0.009 |
| **NAmerica_PF** (4.71) | −2.009 ± 0.328 | −3.112 ± 0.616 | −1.388 ± 0.204 | +0.722 ± 0.270 | −2.050 ± 0.346 / +0.549 ± 0.210 | −0.716 ± 0.111 | −0.022 ± 0.003 |

All entries above have `10/10` sign agreement and `p ≤ 0.0022` (except `tsoi_amp` N. America `9/10`, `p = 2.3e-4`). `NH_PF` warming rates (2035–2069 OLS slope): `SSP2-4.5` **`+0.0510 ± 0.0096 °C yr⁻¹`** (`TSOI`: `+0.0565`), `ARISE-SAI-1.5` **`-0.0006 ± 0.0144 °C yr⁻¹`** (`TSOI`: `-0.0005`). Over 2020–2069, ensemble-mean `SSP2-4.5` permafrost `TSA` warms by `+2.53 °C` (`NH_PF`; OLS 50-yr warming `+2.75 °C` NH, `+2.52 °C` Eurasia, `+2.64 °C` Yedoma). `FSNO_DJF` changes minimally (`+0.001` frac).

**East–west asymmetry & talik-outlier audit (2050–2069, `Eurasia − N. America`):**
- Area-weighted raw mean `ΔALTMAX`: `E = -1.563 m`, `W = -2.909 m` → dipole `+1.346 ± 0.596 m` (`p = 6.4e-4`), **heavily skewed** by deep CLM5 talik cells (`ALTMAX ≈ 40 m` under `SSP2-4.5`).
- Robust **area-weighted** diagnostics: **median `ΔALTMAX`** is `-0.281 m` (`E`) vs. `-0.307 m` (`W`) → **`+0.026 m`**; **capped `mean(clip(ΔALTMAX, -5, 5))`** is `-1.084` vs. `-1.401 m` → **`+0.317 m`**; **permafrost area with `ΔALTMAX < 0`** is **`99.85%`** NH (`99.89%` Eurasia, `100.00%` Yedoma, `99.79%` N. America). (For reference, **unweighted cell** statistics are: median `-0.239` vs. `-0.278 m` → `+0.039 m`; capped `[-5, 5]` `-0.893` vs. `-1.045 m` → `+0.152 m`; `99.71%` NH cells shallower, `99.92%` Eurasia, `100.00%` Yedoma, `99.47%` N. America.)
- **Talik fraction (`>3.5 m`)** drops `22.2% → 9.2%` (`-12.9 pp`, `E`) vs. `24.0% → 8.8%` (`-15.2 pp`, `W`). Meanwhile `ΔTSA_ann` dipole is `+0.391 ± 0.341 °C` (`p = 0.029`) and `ΔTSOI_ann` is `+0.360 ± 0.303 °C` (`p = 0.025`).

![CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 permafrost diagnostics](fig1_arise_and_dipole.png)

---

## 3. Abrupt Thermokarst Thaw Extent & Onset (`OSCAR v3.0 / Turetsky-2020`)

### 3.1 Model & exact validation
Exact numpy/h5py port of `whrc/OSCAR_abrupt_postfire` `core_fct/fct_process.py` §1.4A (gradual thaw, 2 regions, 3 carbon pools, `v_froz = 0`, 4 LSMs: `JSBACH`, `JULES_DR`, `JULES_SR`, `ORCHIDEE`) and §1.4B (Turetsky-2020 abrupt thaw cubic polynomial across 5 landscapes × 4 stages × 500 MC). Global `D_Tg(t)` baselines for `SSP1-2.6`, `SSP2-4.5`, `SSP4-6.0`, and `SSP5-8.5` were inverted from `FigureS6_2a` (abrupt CO₂) and independently cross-checked against `FigureS6_3a` (abrupt CH₄):
- `SSP1-2.6`: `T(2025/2050/2070/2100) = 1.49 / 1.83 / 1.91 / 1.83 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `1.005`.
- `SSP2-4.5`: `T(2020/2025/2050/2070/2100) = 1.34 / 1.48 / 2.05 / 2.43 / 2.81 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `0.999`.
- `SSP4-6.0`: `T(2025/2050/2070/2100) = 1.47 / 2.13 / 2.62 / 3.17 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `0.999`.
- `SSP5-8.5`: `T(2020/2025/2050/2070/2100) = 1.36 / 1.53 / 2.44 / 3.32 / 4.63 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `0.998`.

**Provenance tags:** `SSP5-8.5` & `SSP2-4.5` are inverted directly from Schädel et al. (2026) OSCAR output; `ARISE_direct` uses our 10-member CESM2-WACCM `TSA` trajectories; all `G6sulfur` / `Polar_SAI` / `Delayed` / `Termination` pathways are **scenario-synthesized** by adding published GeoMIP6 residual PF50% warming (`+0.6 ± 0.6 °C`, Eurasia 2 m `+0.7 °C`, Chen et al. 2023) divided by `w_clim_pf` (`1.86` Eurasia, `1.95` N. America, `1.905` mean), with the E–W dipole (`f_east = [0.55, 0.85, 0.55, 0.50, 0.55]` across `[Upland, Yedoma, Non-Yedoma, Org. boreal, Org. tundra]`, Western residual `-0.40 °C` scaled by Businger's `-0.278/+0.491` ratio). **Irreversible commitment** replaces `T(t)` by `max_{s≤t} T(s)` per landscape/MC. Emissions use AR6 `GWP100 = 27.9` (Table 7.SM.6/7 aggregate CH₄ value; note Table 7.15 non-fossil CH₄ is `27.0`, fossil `29.8` — explicitly avoiding ambiguity in the source CSV's plot-level CO₂e multiplier).

### Table 2: Abrupt-thaw extent, onset, avoided growth, and emissions (`JSBACH` 500 MC; 4-LSM pooled agrees to `<0.003 M km²`)

| Scenario (provenance) | T_eff 2100 (°C) | Active 2100 (M km²) [5–95%] | Yedoma act. 2100 | Onset `0.35` / `Yed 0.03` | Avoided 2025→2100* | Cum. CO₂e₁₀₀ 2025–2100 (Gt) |
|---|---|---|---|---|---|---|
| `SSP5-8.5` (OSCAR ref) | 4.63 | 0.601 [0.374, 0.822] | 0.0571 | 2042 / 2053 | 0.0% | 110.6 |
| `SSP2-4.5` (OSCAR ref) | 2.81 | 0.441 [0.273, 0.604] | 0.0340 | 2053 / 2078 | 47.2% | 84.8 |
| `G6sulfur_mean` (Chen23 +0.6°C) | 3.12 | 0.475 [0.294, 0.651] | 0.0385 | 2047 / 2066 | 37.1% | 92.0 |
| `G6sulfur_hi_p1SD` (+1.2°C) | 3.44 | 0.507 [0.314, 0.693] | 0.043 | 2044 / — | 27.8% | 98.8 |
| `G6sulfur_Eurasia_only` (+0.7°C) | 3.18 | 0.482 [0.298, 0.659] | 0.039 | 2047 / — | 35.2% | 93.4 |
| `G6sulfur_dipole_EW` (Businger26) | 3.12 (E/W) | 0.455 [0.282, 0.624] | 0.0381 | 2050 / 2066 | 43.0% | 88.1 |
| `Polar_SAI_1p5C` (synth. 1.5°C) | 1.50 | 0.293 [0.184, 0.403] | 0.0163 | None / None | 90.7% | 60.4 |
| `Delayed_SAI_2045` (→G6) | 3.13 | 0.476 [0.295, 0.651] | 0.039 | 2042 / — | 36.9% | 95.0 |
| `Delayed_SAI_2060` (→G6) | 3.15 | 0.478 [0.296, 0.655] | 0.039 | 2042 / — | 36.2% | 98.6 |
| `Delayed_SAI_2060_to_1p5C` (irr) | 1.56 | 0.447 [0.277, 0.612] | 0.0348 | 2042 / 2053 | 45.4% | 96.2 |
| *— raw reversible polynomial* | 1.56 | *0.274* | — | — | *(+0.174 lock-in)* | — |
| `Termination_2070_tau5` | 4.62 | 0.601 [0.374, 0.821] | 0.0570 | 2047 / 2066 | 0.1% | 103.0 |

\*Common 2025 `SSP2-4.5` reference active area = `0.261 M km²`, `SSP5-8.5` growth = `0.340 M km²`.
**Direct CESM2-WACCM ARISE-SAI-1.5 vs. SSP2-4.5 forced OSCAR (2035–2069, 10 paired members):** Active abrupt-thaw area in 2069 is reduced by **`-0.0898 ± 0.0135 M km²`** (`0.4560 → 0.3662 M km²`, `-7.92 GtCO2e₁₀₀`), with **`-0.0798 ± 0.0300 M km²`** in Eurasia vs. **`-0.0976 ± 0.0320 M km²`** in N. America.
**Cross-LSM insight:** All 4 LSMs share virtually identical Turetsky-2020 abrupt-thaw polynomials (`SSP5-8.5` 2100 pooled 2,000-MC mean `0.5984 [0.376, 0.818] M km²` vs. `JSBACH 0.6014`), whereas gradual thaw spreads widely (`JSBACH 454.7`, `JULES_DR 524.1`, `JULES_SR 411.3`, `ORCHIDEE 364.6 PgC` under `SSP5-8.5`).

![OSCAR v3.0 / Turetsky-2020 abrupt thaw ensemble](fig2_oscar_abrupt_thaw.png)

---

## 4. Microbial Self-Heating / Compost-Bomb R-Tipping (`still_open`)

### 4.1 Thermochemical enthalpies (NIST 298.15 K formation enthalpies)
- Aerobic oxidation ($\mathrm{C_6H_{12}O_6 + 6O_2 \to 6CO_2 + 6H_2O(l)}$): $\Delta H^\circ = -2802.7\text{ kJ mol}^{-1} \implies \mathbf{A_{\mathrm{aer}} = 38.89\text{ MJ (kg C)}^{-1}}$ (matching Wieczorek et al. 2011 / Clarke et al. 2021 GitHub code `3.9e7`).
- Anaerobic methanogenesis ($\mathrm{C_6H_{12}O_6 \to 3CH_4 + 3CO_2}$): $\Delta H^\circ = -131.8\text{ kJ mol}^{-1} \implies \mathbf{A_{\mathrm{meth,gas}} = 1.83\text{ MJ (kg C)}^{-1}}$ (`A_meth,aq = 3.26 MJ (kg C)⁻¹`, **12–21× lower**).
- Energy-budget bound: `50 kgC m⁻²` yields **`1,945 MJ m⁻²`** aerobically (`~10.6 m` of 55%-ice Yedoma melt at `183.7 MJ m⁻³`) vs. **`91.5 MJ m⁻²`** anaerobically (`~0.50 m` melt).

### 4.2 Part A — 0D Luke & Cox (2011) / Wieczorek et al. (2011) ODE
$$\mu_A \frac{dT_s}{dt} = -\lambda(T_s - T_a(t)) + A C_s r_0 e^{\alpha(T_s - T_{\mathrm{ref}})}, \qquad \frac{dC_s}{dt} = \Pi - C_s r_0 e^{\alpha(T_s - T_{\mathrm{ref}})}, \qquad \alpha = \frac{\ln Q_{10}}{10}.$$
Default Wieczorek-like parameters: `μ_A = 2.5e6 J m⁻² K⁻¹`, `λ = 5.049e6 J yr⁻¹ m⁻² K⁻¹` (`0.160 W m⁻² K⁻¹`), `A = 3.9e7 J kgC⁻¹`, `Π = 1.055 kgC m⁻² yr⁻¹` (`Π_c = λ/(αA) = 1.413`, `β = 0.7467`), `r0 = 0.01 yr⁻¹` (`τ_C = 100 yr`), `Q10 = 2.5`, giving `ε = τ_T/τ_C = 0.00495`, `dT_fold(step) = 0.42 °C`, and critical ramp rate **`r_c = 0.088108 °C yr⁻¹`** (exact to 6 digits for `rtol = 1e-5` to `1e-10`; canard sharpness: `r_c = 0.08811 / 0.08848 / 0.08848 °C yr⁻¹` for jump thresholds `15 / 20 / 40 °C`).
- **Slow-fast scaling collapse:** As `ε → 0`, `α r_c / r_0 → 0.7427` (`0.7427` at `ε=2.0e-4`, `0.7526` at `9.9e-4`, `0.8074` at `4.95e-3`, `0.9962` at `1.98e-2`, confirming `r_c ∝ r_0/α`).
- **Anaerobic limit (`A = 1.829e6`):** `β = 0.0350`, `dT_fold = 26.0 °C`, **`r_c = 8.131 °C yr⁻¹`** (92× higher — immune under climate forcing).
- **2D `(τ_C, β)` phase grid (`r_c` in °C yr⁻¹):** At `τ_C = 100 yr`, `r_c` drops from `0.478` (`β=0.30`) → `0.154` (`0.60`) → `0.087` (`0.75`) → `0.040` (`0.90`). At `β = 0.75`, `r_c` runs `0.569` (`τ_C=20 yr`) → `0.244` (`40`) → `0.087` (`100`) → `0.042` (`200 yr`).
- **Termination-shock paradox (2070 termination, hold `2.0 °C`, `ΔT_sup = 4–6 °C, τ_clim = 5–10 yr`):**
  - `moderate (β=0.60, τ_C=100, r_c=0.154)`: **Does NOT tip** on `SSP5-8.5` (`0.088–0.11 °C yr⁻¹`, peak `9.1–9.9 °C`), **DOES tip** on all 4 termination shocks (`t_tip = 54.1–58.9 yr`, i.e., `4.1–8.9 yr` post-termination)! Critical `ΔT_sup` = **`1.90 / 2.23 / 2.56 / 2.90 / 3.58 / 4.24 °C`** for `τ_clim = 2 / 4 / 6 / 8 / 12 / 16 yr`.
  - `fastC (β=0.746, τ_C=50, r_c=0.192)`: **Does NOT tip** on `SSP5-8.5` (`9.8–10.3 °C`), **DOES tip** on all 4 termination shocks (`t_tip = 53.3–56.8 yr`)!
  - `sensitive (β=0.82, τ_C=100, r_c=0.063)`: Tips on `SSP5-8.5` AND `SSP2-4.5`, **prevented** by both sustained `G6sulfur` (`12.3 °C`) and `Polar_SAI` (`10.4 °C`), **re-triggered** on all 4 termination shocks.
- **Post-onset arrest curve (`r = 0.15 °C yr⁻¹`, `β = 0.746`, `τ_cool = 1 yr`, `t_15 = 10.45 yr`):** Cooling needed to stay `<20 °C` is `0.00 °C` through `t = 6.87 yr` (`-3.59 yr`), `0.03 °C` at `7.71 yr`, `0.26 °C` at `8.54 yr` (`-1.91 yr`, `exc = 11.85 °C`), and **`∞` (`>40 °C` insufficient) from `t = 9.38 yr` (`-1.07 yr`, `exc = 12.88 °C`) onward** — a sharp point of no return just ~1 yr before crossing `15 °C`.

![0D Wieczorek R-tipping and termination shock boundary](fig3_0d_wieczorek_rtip.png)

### 4.3 Part B — 1D enthalpy-form Stefan ice-rich soil PDE
Solved via conservative cell-centered finite volumes on a stretched deep grid (`L = 40 m`, `dz[0] ≈ 2 cm`, preventing artificial 100-yr bottom-boundary reflection), piecewise-linear enthalpy `H(T)` with mushy width `dTf = 0.2 K` (and verified at exact sharp Stefan `dTf = 0.0 K`), Farouki geometric-mean frozen/thawed thermal conductivities with organic-peat top layer, harmonic face conductance, exact exponential-Euler local carbon depletion (`c ≥ 0` guaranteed), Backward-Euler damped-Newton with tridiagonal solves (`E_err ~ 1e-15 to 1e-7`, `C_err ~ 1e-16 to 1e-14`), depth-stratified `A(z) = A_aer` (`z ≤ z_ox`) vs. `A_meth` (`z > z_ox`), and rate-capped `T_cap = 70 °C` (temperature itself is not capped, so values `>100 °C` indicate runaway combustion/smoldering breach past the biochemical cap).

#### 4.3.1 1D Scenario Temperature Forcings: Exact Formulas, Derivations, and Provenance

Every synthesized 1D scenario in `make_1d_scen_func` (`microbial_self_heating_sai.py`) drives the surface Robin boundary condition ($\lambda_{\text{atm}} = 10\,\text{W m}^{-2}\,\text{K}^{-1}$) with
$$T_a(t) = T_0 + \Delta T_m(t) + \big(A_{\text{seas}} + \Delta A_{\text{seas}}(t)\big)\sin(2\pi t),$$
where $t = \text{Year} - 2020 \in [0, 100]\,\text{yr}$ (deterministic regimes, 2020–2120) or $t \in [0, 85]\,\text{yr}$ (LHS ensemble, 2020–2105; also evaluated over $t \in [0, 80]\,\text{yr}$ for 2020–2100). Baseline mean temperature and seasonal half-amplitude are $(T_0, A_{\text{seas}}) = (-6.0, 20.0)\,^\circ\text{C}$ for standard Yedoma columns, $(-8.0, 28.0)\,^\circ\text{C}$ for `continental_yedoma_amp28`, $(-2.0, 16.0)\,^\circ\text{C}$ for `boreal_peatland_margin`, and $T_0 \in [-8, -2]\,^\circ\text{C}$ with $A_{\text{seas}} = 20.0\,^\circ\text{C}$ in the `n = 24` LHS ensemble. Define the linear GeoMIP6 ramp $r_g(t) = \min(t/60, 1)$ (ramping 2020–2080 and plateauing over the 2080–2099 evaluation window of Chen et al. 2023).

| Scenario | Annual-mean warming $\Delta T_m(t)$ ($^\circ\text{C}$) | Seasonal half-amp $\Delta A_{\text{seas}}(t)$ ($^\circ\text{C}$) | $\Delta T_m$ at $t = 30 / 50 / 80 / 85\,\text{yr}$ | Source / derivation |
|---|---|---|---|---|
| `Control_Zero` | $0$ | $0$ | $0 / 0 / 0 / 0$ | 10–15 yr spin-up & zero-warming control |
| `SSP5-8.5`($\Delta T_{80}$) | $\begin{cases} \Delta T_{80}(t/80)^{1.15}, & t \le 80 \\ \Delta T_{80} + s_{\text{post}}(t-80), & t > 80 \end{cases}$ | $0$ | Baseline ($\Delta T_{80}=8.0$): $2.59 / 4.66 / 8.00 / 8.20$ (`6.0`: $1.94 / 3.49 / 6.00 / 6.15$; `7.2`: $2.33 / 4.19 / 7.20 / 7.38$) | Shape $(t/80)^{1.15}$ fits OSCAR `SSP5-8.5` $\times 1.905$ with $p = 1.148$, RMSE $= 0.036\,^\circ\text{C}$. Proportional $s_{\text{post}} = 0.04(\Delta T_{80}/8.0)\,^\circ\text{C yr}^{-1}$ ($0.04$ at $8.0\,^\circ\text{C}$; gentler than $d\Delta T_m/dt|_{80^-}=0.115$). Amplitudes span OSCAR $\times w_{\text{clim,pf}}$ (`6.08–6.23`), Liu23 6-ESM soil (`7.2 ± 0.2`), and upper-end CMIP6/AR6 (`8.0–9.0`; see below). |
| `SSP2-4.5` | $\Delta T_{m,\mathrm{245}}(t) = 3.8\big(1 - e^{-t/45}\big)$ | $0$ | $1.85 / 2.55 / 3.16 / 3.23$ | Saturating mid-century stabilization; matches CESM2-WACCM `SSP2-4.5` 2020–2069 (`+2.53 °C` NH, `+2.52 °C` Eurasia OLS) and Liu23 6-ESM 2020–2100 soil warming (`3.3 ± 0.2 °C`); slightly warmer than OSCAR `SSP2-4.5` $\times 1.905$ (`2.80 °C`, conservative). |
| `G6sulfur_Eurasia` | $\Delta T_{m,\mathrm{G6}}(t) = \Delta T_{m,\mathrm{245}}(t) + 0.7\,r_g(t)$ | $-0.95\,r_g(t)$ | $2.20 / 3.13 / 3.86 / 3.93$ | Built from `SSP2-4.5` + Chen et al. (2023) northern Eurasia 2 m residual (`+0.7 °C` annual) and PF50% air seasonality $(0.2 - 2.1)/2 = -0.95\,^\circ\text{C}$. Peak summer vs. `SSP2-4.5` is $-0.25\,^\circ\text{C}$, winter $+1.65\,^\circ\text{C}$; two warmer-summer variants tested below. |
| `G6sulfur_Eurasia_soilJJA` *(check)* | $\Delta T_{m,\mathrm{245}}(t) + 0.7\,r_g(t)$ | $-0.10\,r_g(t)$ | $2.20 / 3.13 / 3.86 / 3.93$ | Exact Chen et al. (2023) northern Eurasia 2 m soil seasonality (`+0.8 °C` DJF, `+0.6 °C` JJA). |
| `G6sulfur_PF50_air` *(check)* | $\Delta T_{m,\mathrm{245}}(t) + 1.15\,r_g(t)$ | $-0.95\,r_g(t)$ | $2.42 / 3.51 / 4.31 / 4.38$ | Exact Chen et al. (2023) PF50% air seasonality (`+2.1 °C` DJF, `+0.2 °C` JJA; also near `+1 SD` annual residual). |
| `Polar_SAI` | $1.5\big(1 - e^{-t/30}\big)$ | $-0.5\min(t/50, 1)$ | $0.95 / 1.22 / 1.40 / 1.41$ | Idealized Arctic-targeted SAI capping permafrost warming near $+1.5\,^\circ\text{C}$ above 2020 (eliminating equatorial G6sulfur under-cooling; Lee et al. 2023) with stylized $-0.5\,^\circ\text{C}$ seasonal damping. |
| `Delayed_SAI_2050` | $\Delta T_{m,\mathrm{585}}$ ($t \le 30$); $(1-w_d)\Delta T_{m,\mathrm{585}} + w_d(\Delta T_{m,\mathrm{245}} + 0.3\,r_g)$ ($t > 30$), $w_d = 1 - e^{-(t-30)/10}$ | $0$ | $2.59 / 3.05 / 3.49 / 3.54$ (at $\Delta T_{80}=8$) | Follows `SSP5-8.5` until 2050 ($t=30$), then relaxes ($\tau = 10\,\text{yr}$) to a partially cooled target $+0.3\,^\circ\text{C}$ above `SSP2-4.5` (half Chen et al. 2023 annual G6sulfur residual). |
| `Termination_2070` | $\Delta T_{m,\mathrm{G6}}$ ($t \le 50$); $(1-w_\tau)\Delta T_{m,\mathrm{G6}} + w_\tau \Delta T_{m,\mathrm{585}}$ ($t > 50$), $w_\tau = 1 - e^{-(t-50)/5}$ | $-0.95\,r_g$ ($t \le 50$); $(1-w_\tau)(-0.95\,r_g)$ ($t > 50$) | $2.20 / 3.13 / 7.99 / 8.20$ (at $\Delta T_{80}=8$) | Follows `G6sulfur_Eurasia` through 2070 ($t=50$), then abruptly terminates SAI with fast rebound timescale $\tau = 5\,\text{yr}$ (Jones et al. 2013; Parker & Irvine 2018; Trisos et al. 2018). Post-2070 warming jump at $t=50$ is $+1.53\,^\circ\text{C}$ at $\Delta T_{80}=8.0$ vs. $+0.36\,^\circ\text{C}$ at $\Delta T_{80}=6.0$. |
| `OSCAR_x1.86` / `OSCAR_x1.905` | Piecewise-linear OSCAR `SSP5-8.5` $\Delta T_g(t) \times w_{\text{clim,pf}}$ ($t \le 80$); $+ 0.045\,w_{\text{clim,pf}}(t-80)$ ($t > 80$) | $0$ | `x1.905`: $2.05 / 3.73 / 6.23 / 6.66$ | Direct bridge from Section 3 OSCAR `SSP5-8.5` ($\Delta T_g(2020\to 2100) = 3.269\,^\circ\text{C}$, 5-yr knots max error `0.010 °C`) using JSBACH $w_{\text{clim,pf}} = 1.86$ (Eurasia) and $1.905$ (NH mean). |

**Derivation of the `SSP5-8.5` permafrost warming amplitude range ($\Delta T_{80} = 5.0\text{–}9.0\,^\circ\text{C}$):**
1. **OSCAR central permafrost estimate:** Inverting Schädel et al. (2026) `FigureS6_2a` from 2020 ($T_g = 1.359\,^\circ\text{C}$) to 2100 ($4.628\,^\circ\text{C}$) gives $\Delta T_g(2020\to 2100) = 3.269\,^\circ\text{C}$. Multiplying by JSBACH $w_{\text{clim,pf}}$ yields **`6.08 °C`** (Eurasia, `1.86`), **`6.23 °C`** (NH mean, `1.905`), and **`6.37 °C`** (N. America, `1.95`).
2. **IPCC AR6 WGI Table 4.5 × Arctic/permafrost amplification:** Global GSAT warming 1850–1900 → 2081–2100 under `SSP5-8.5` is `4.4 °C` [very likely `3.3–5.7 °C`], i.e., `~3.2 °C` [`2.1–4.5 °C`] above ~2020 (`~1.2 °C`). With $\approx 2\times$ permafrost-region amplification (Chen et al. 2023), 2020–2100 permafrost warming spans **`~6.4 °C` [very likely `4.2–9.0 °C`]**.
3. **Six-ESM CMIP6 circum-Arctic soil warming (Liu, Moore, & Chen 2023):** **`7.2 ± 0.2 °C`** (mean ± SE) between 2020 and 2100 under `SSP5-8.5`.
4. **Original 1D baseline (`ΔT_80 = 8.0 °C`):** Sits at the **upper end** of CMIP6/AR6 SSP5-8.5 permafrost warming (`+0.8 °C` above the Liu et al. 2023 6-ESM soil mean and `~1.3×` the OSCAR central permafrost pathway, within the AR6 very likely range). *(For cross-reference with Section 4.2, the 0D `SSP5-8.5` linear ramps of `0.088–0.11 °C yr⁻¹` correspond to `7.0–8.8 °C` over 80 yr, and the 0D `SSP2-4.5` forcing `3.6(1-e^{-t/45})` matches 1D `3.8(1-e^{-t/45})` within `0.17 °C` at 2100.)* Because self-heating ignition is threshold-sensitive to crossing $0\,^\circ\text{C}$ mean annual ground temperature, Section 4.3.3 explicitly evaluates the full sweep $\Delta T_{80} \in \{5.0, 6.0, 6.23, 7.0, 7.2, 8.0, 9.0\}\,^\circ\text{C}$, the exact OSCAR-amplified pathways, ramp-shape exponent sensitivity $p \in \{1.00, 1.15, 1.35\}$, and the saturating-cooling warming ceiling.

#### 4.3.2 Re-evaluating Clarke et al. (2021) Seasonal-Cycle Compost Bomb (`A = 3.9e7`)
- Original (no ice, no depletion, `Ta0 = 0 °C`): **`32.23 °C`** (matches Clarke Fig. 1: `32.5 °C`).
- Add C depletion only (`Ta0 = 0 °C`): **`32.96 °C`**.
- Add ice `θ_ice = 0.30` (no depl., `Ta0 = 0 °C`): **`43.91 °C`**.
- Add ice `θ_ice = 0.55` (no depl. / with depl., `Ta0 = 0 °C`): **`48.77 / 49.74 °C`**.
- Add ice `θ_ice = 0.55` / `0.70` (with depl., `Ta0 = -4 °C`): **`58.22 / 60.66 °C`** — well above realistic Siberian seasonal half-amplitudes (`18–30 °C`).

#### 4.3.3 Deterministic Regimes, Baseline LHS, and Warming-Amplitude Sensitivity

### Table 3: 1D `L = 40 m` permafrost regimes (2020→2120, baseline $\Delta T_{80} = 8.0\,^\circ\text{C}$; every run verified `ok=True, blew_up=False, E_err ≤ 8.2e-8`)

| Regime | Scenario | z_f,bio (m) | z_f,pas (m) | Δz_self (m) | max ΔT_self (°C) | Q_bio,late (W m⁻²) | C_lost (kgC m⁻²) |
|---|---|---|---|---|---|---|---|
| `anaerobic_yedoma` (`z_ox=0.3`, `C=40`) | `SSP5-8.5` / `Term70` | 1.10 / 1.10 | 1.10 / 1.10 | 0.00 / 0.00 | 0.18 / 0.18 | 0.09 / 0.08 | 9.1 / 8.6 |
| `anaerobic_yedoma` | `G6sulfur` / `Polar` | 0.60 / 0.46 | 0.60 / 0.46 | 0.00 / 0.00 | 0.02 / 0.02 | 0.08 / 0.07 | 4.6 / 2.7 |
| `drained_aerobic_yedoma` (`z_ox=4`, `C=45`, `r0=0.04`) | `SSP5-8.5` / `Term70` | 1.11 / 1.11 | 1.10 / 1.10 | +0.01 / +0.01 | **2.74 / 2.92** | 0.82 / 0.88 | 16.4 / 15.7 |
| `drained_aerobic_yedoma` | `SSP2-4.5` / `G6` / `Polar` | 0.59 / 0.61 / 0.46 | 0.59 / 0.60 / 0.46 | 0.00 / 0.00 / 0.00 | 0.13 / 0.16 / 0.05 | 0.28 / 0.32 / 0.12 | 7.0 / 7.6 / 4.1 |
| `continental_yedoma_amp28` (`T0=-8`, `amp=28`) | `SSP5-8.5` / `Term70` | 0.91 / 0.91 | 0.91 / 0.91 | +0.01 / +0.01 | 1.76 / 1.89 | 0.92 / 0.99 | 17.0 / 16.4 |
| `continental_yedoma_amp28` | `G6` / `Polar` | 0.60 / 0.46 | 0.59 / 0.46 | +0.01 / 0.00 | 0.22 / 0.12 | 0.37 / 0.15 | 9.0 / 5.4 |
| `fast_aerobic_yedoma` (`z_ox=6`, `C=50`, `r0=0.10`) | `SSP5-8.5` / `Term70` | 1.21 / 1.21 | 1.10 / 1.10 | +0.11 / +0.11 | **4.53 / 5.11** | 1.36 / 1.58 | 27.2 / 27.0 |
| `fast_aerobic_yedoma` | `SSP2-4.5` / `G6` / `Polar` | 0.59 / 0.61 / 0.46 | 0.59 / 0.60 / 0.46 | 0.00 / 0.00 / 0.00 | 0.20 / 0.26 / 0.12 | 0.50 / 0.55 / 0.19 | 10.8 / 11.9 / 5.9 |
| `boreal_peatland_margin` (`T0=-2`, `h_org=z_ox=1`, `C=65`) | `SSP5-8.5` / `Term70` | **8.22 / 7.85** | 4.97 / 4.70 | **+3.25 / +3.15** | **8.27 / 8.43** | **1.69 / 1.79** | **197.3 / 179.9** |
| `boreal_peatland_margin` | `SSP2-4.5` / `G6` / `Del50` / `Polar` | 0.59 / 0.66 / 0.60 / 0.48 | 0.59 / 0.66 / 0.59 / 0.47 | 0.01 / 0.00 / 0.01 / 0.01 | 4.33* / 4.72* / 4.95* / 0.66 | 0.60 / 0.60 / 0.62 / 0.51 | 24.6 / 25.7 / 25.8 / 20.8 |

\*In `boreal_peatland_margin`, the `4.3–5.0 °C` transient peak under `SSP2-4.5`/`G6`/`Delayed_2050` occurs in `yr 0–50` from a **physical autumn freeze-back delay** (biogenic heat slows re-freezing of the active layer around `z ≈ 0.49 m` relative to the passive twin; verified insensitive to mushy width `dTf`), NOT a numerical artifact; by `yr 50–100`, `ΔT_self` drops to `0.39–0.43 °C` under `G6` and `Delayed_2050` (`3.27 °C` `SSP2-4.5`), with `Δz_self ≤ 0.01 m`.

### Table 3b: Deterministic 1D regimes across `SSP5-8.5` warming amplitudes $\Delta T_{80} = 6.0, 7.2, 8.0\,^\circ\text{C}$ (2020→2120; `SSP5-8.5` / `Termination_2070`)

| Regime | $\Delta T_{80} = 6.0\,^\circ\text{C}$: $z_f$ ($\Delta z$) / $\Delta T_{\text{self}}$ / $C_{\text{lost}}$ | $\Delta T_{80} = 7.2\,^\circ\text{C}$: $z_f$ ($\Delta z$) / $\Delta T_{\text{self}}$ / $C_{\text{lost}}$ | $\Delta T_{80} = 8.0\,^\circ\text{C}$: $z_f$ ($\Delta z$) / $\Delta T_{\text{self}}$ / $C_{\text{lost}}$ |
|---|---|---|---|
| `anaerobic_yedoma` | 0.82 (+0.00) m / 0.07 / 0.07 °C / 6.5 kgC m⁻² | 1.00 (+0.00) m / 0.17 / 0.17 °C / 8.0 kgC m⁻² | 1.10 (+0.00) m / 0.18 / 0.18 °C / 9.1 kgC m⁻² |
| `drained_aerobic_yedoma` | 0.83 (+0.01) m / 1.51 / 1.54 °C / 11.4 | 1.01 (+0.01) m / 2.65 / 2.78 °C / 14.2 | 1.11 (+0.01) m / 2.74 / 2.92 °C / 16.4 |
| `continental_yedoma_amp28` | 0.76 (+0.02) m / 0.59 / 0.60 °C / 12.5 | 0.84 (+0.02) m / 1.06 / 1.17 °C / 15.1 | 0.91 (+0.01) m / 1.76 / 1.89 °C / 17.0 |
| `fast_aerobic_yedoma` | 0.83 (+0.01) m / 2.23 / 2.32 °C / 18.9 | 1.01 (+0.01) m / 4.36 / 4.90 °C / 23.6 | 1.21 (+0.11) m / 4.53 / 5.11 °C / 27.2 |
| `boreal_peatland_margin` | **5.25 (+2.38) m** / **4.79 / 4.74 °C** / 94.0 | **7.13 (+2.95) m** / **7.64 / 7.74 °C** / 155.4 | **8.22 (+3.25) m** / **8.27 / 8.43 °C** / 197.3 |

*Notes:* Even at $\Delta T_{80} = 6.0\,^\circ\text{C}$, the warm `boreal_peatland_margin` still forms a deep `+2.38 m` self-heating talik (`94.0` vs. `20.8–25.7 kgC m⁻²` under sustained SAI). The `Term70 > SSP5-8.5` peak-temperature amplification holds across all three amplitudes in `drained_aerobic_yedoma`, `continental_yedoma_amp28`, and `fast_aerobic_yedoma` (and at `7.2–8.0 °C` in `boreal_peatland_margin`; at `6.0 °C` the post-2070 jump from `G6sulfur` is only `+0.36 °C`).

### Table 4: 1D `LHS` baseline ensemble (`n = 24`, `seed = 42`, `L = 40 m`, `Nz = 60`, `2020→2105`, upper-end baseline $\Delta T_{80} = 8.0\,^\circ\text{C}$)
Bounds: `C_vol ∈ [20, 70] kgC m⁻³`, `r0 ∈ [0.01, 0.12] yr⁻¹` (log-uniform), `Q10 ∈ [2.0, 3.5]`, `z_ox ∈ [0.5, 5.0] m`, `θ_ice ∈ [0.40, 0.70]`, `h_org ∈ [0.10, 0.60] m`, `T0 ∈ [-8, -2] °C`.

| Scenario | P(ΔT>2°C) | P(ΔT>5°C) raw | P(ΔT>5°C or `bu`) | P(Δz>0.5 m) | P(Q_bio>1 W m⁻²) | `n_blew_up` | ΔT med / p90 (°C) | Q_bio p90 (W m⁻²) |
|---|---|---|---|---|---|---|---|---|
| `SSP5-8.5` ($\Delta T_{80}=8\,^\circ\text{C}$) | 25.0% (6/24) | 16.7% (4/24) | 20.8% (5/24) | 29.2% (7/24) | 33.3% (8/24) | 3 (`#1,2,22`) | 0.58 / 6.42 | 6.96 |
| `Termination_2070` ($\Delta T_{80}=8\,^\circ\text{C}$) | 25.0% (6/24) | 20.8% (5/24) | 20.8% (5/24) | 25.0% (6/24) | 37.5% (9/24) | 3 (`#1,2,22`) | 0.51 / 6.16 | 10.78 |
| `Delayed_SAI_2050` | 0.0% | 0.0% | 0.0% | 0.0% | 4.2% (1/24) | 0 | 0.16 / 0.54 | 0.67 |
| `G6sulfur_Eurasia` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.12 / 0.44 | 0.60 |
| `G6sulfur_Eurasia_soilJJA` *(warm-JJA check)* | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.15 / 0.58 | 0.58 |
| `G6sulfur_PF50_air` *(warm-DJF/JJA check)* | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.15 / 0.37 | 0.54 |
| `SSP2-4.5` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.13 / 0.48 | 0.55 |
| `Polar_SAI` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.06 / 0.29 | 0.29 |

*Notes:* For the 3 stiff runaway draws (`#1, #2, #22`, terminating at `t = 66.0–68.0 yr` under `SSP5-8.5` and `Termination_2070` at $\Delta T_{80} = 8\,^\circ\text{C}$), reported `ΔT`, `Δz` (`+1.02` to `+1.98 m`), and `Q_bio` are **strict lower bounds** recorded at the last `0.5-yr` saved snapshot before Newton sub-stepping terminates. Re-integrating `#1, #2, #22` at 10× finer time step (`max_step = 0.005 yr`, `t ∈ [0, 72] yr`) confirms all three complete cleanly (`blew_up = False`) with extreme runaway ignition (`max T = 267.5, 859.2, 666.7 °C`, `Q_bio = 116.4, 2831.6, 9358.5 W m⁻²`). Under `SSP5-8.5` at `max_step = 0.05 yr`, draw `#2` stops at `t = 67.0 yr` with last saved snapshot `3.34 °C` (vs. `24.84 °C` at `t = 67.5 yr` under `Termination_2070`), explaining why raw `ΔT > 5 °C` is `4/24` vs. `5/24` while the runaway-inclusive count (`ΔT > 5 °C` or `blew_up = True`) is identically **`5/24`** (`#1, #2, #6, #22, #23`) in both. Draw `#23` (`C=63.9, r0=0.095, z_ox=3.77, T0=-2.20`) completes full 85 yr with runaway ignition (`ΔT = 725.8 / 733.8 °C`, `Δz = +29.0 / +26.5 m`, `C_lost = 1,690 / 1,582 kgC m⁻²`) yet stays at `ΔT = 0.42 °C` under `SSP2-4.5`. All sustained cooling scenarios — including both warm-summer `G6sulfur` sensitivity checks (`max ΔT_self = 0.67 °C` and `0.80 °C`) — have **`0/24`** across all thresholds and `n_blew_up = 0`.

### Table 4b: Dependence of the 1D `LHS` ensemble (`n = 24`, `seed = 42`) on the 80-yr `SSP5-8.5` warming amplitude $\Delta T_{80}$

| `SSP5-8.5` forcing ($\Delta T_{80}$) | Benchmark | **2020–2105**: raw `ΔT > 5 °C` (`SSP5` / `Term70`) | **2020–2105**: `ΔT > 5 °C` or `bu` (`SSP5` / `Term70`) | **2020–2105**: `Δz > 0.5 m` (`SSP5` / `Term70`) | **2020–2105**: `Q_bio > 1 W m⁻²` (`SSP5` / `Term70`) | **2020–2100**: raw / incl. `bu` (`SSP5`) | Active draws (`ΔT > 5 °C` or `bu`, 2105) |
|---|---|---|---|---|---|---|---|
| `5.0 °C` | Lower AR6 range | 1/24 (4.2%) / 1/24 | **1/24 / 1/24** | 1/24 / 1/24 | 3/24 / 3/24 | 0/24 / 0/24 | `#23` |
| `6.0 °C` (`s_post=0.03` or `0.04`) | OSCAR Eurasia (`6.08 °C`) / spot check | 2/24 (8.3%) / 2/24 | **2/24 / 2/24** | 3/24 / 3/24 | 4/24 / 4/24 | 1/24 / 1/24 | `#1, #23` |
| `OSCAR × 1.86` (`6.08 °C`) | Exact OSCAR Eurasia | 2/24 (8.3%) / — | **2/24** / — | 4/24 / — | 5/24 / — | 1/24 / 1/24 | `#1, #23` |
| `OSCAR × 1.905` (`6.23 °C`) | Exact OSCAR NH mean | 2/24 / 3/24 | **4/24 / 4/24** | 4/24 / 4/24 | 5/24 / 5/24 | 1/24 / 1/24 | `#1, #2, #22, #23` |
| `6.23 °C` (parametric) | Power-law fit to OSCAR × 1.905 | 4/24 / 2/24 | **4/24 / 4/24** | 4/24 / 4/24 | 5/24 / 5/24 | 1/24 / 1/24 | `#1, #2, #22, #23` |
| `7.0 °C` | Mid-high CMIP6 | 4/24 / 3/24 | **4/24 / 4/24** | 4/24 / 4/24 | 5/24 / 5/24 | 4/24 / 4/24 | `#1, #2, #22, #23` |
| `7.2 °C` | **Liu et al. (2023) 6-ESM soil** | 4/24 / 2/24 | **4/24 / 4/24** | 4/24 / 4/24 | 5/24 / 5/24 | 4/24 / 4/24 | `#1, #2, #22, #23` |
| `8.0 °C` | **Original baseline** (upper CMIP6/AR6) | 4/24 / 5/24 | **5/24 / 5/24** | 7/24 / 6/24 | 8/24 / 9/24 | 3/24 / 4/24 | `#1, #2, #6, #22, #23` |
| `9.0 °C` | Upper AR6 very likely range | 6/24 / 6/24 | **7/24 / 7/24** | 10/24 / 11/24 | 12/24 / 12/24 | 5/24 / 6/24 | `#1, #2, #6, #15, #17, #22, #23` |

### Table 4c: Per-draw peak self-heating $\Delta T_{\text{self}}$ ($^\circ\text{C}$, `SSP5-8.5`, 2020–2105 [and 2020–2100 in brackets]; `*` = stiff blow-up lower bound)

| Draw (key parameters) | `5.0 °C` | `6.0 °C` | `OSCAR × 1.86` | `OSCAR × 1.905` | `6.23 °C` | `7.2 °C` | `8.0 °C` | `9.0 °C` |
|---|---|---|---|---|---|---|---|---|
| `#1` (`T0=-2.71, r0=0.107, C=30.9`) | 0.60 [0.60] | 18.86* [1.41] | 15.24* [1.43] | 13.88* [4.57] | 13.52* [1.34] | 27.48* [27.48] | 6.66* [6.66] | 8.39* [8.39] |
| `#2` (`T0=-3.94, r0=0.078, z_ox=4.99`) | 0.91 [0.91] | 2.41 [1.68] | 2.62 [1.92] | 3.14* [2.36] | 6.93* [2.38] | 7.81* [7.81] | 3.34* [3.34] | 8.59* [8.59] |
| **`#6`** (`T0=-3.67, r0=0.056, C=41.5`) | 0.50 [0.25] | **0.48 [0.48]** | 0.48 [0.48] | 0.48 [0.48] | 0.49 [0.49] | 0.85 [0.68] | **5.84 [1.16]** | 14.04 [12.75] |
| **`#22`** (`T0=-2.28, r0=0.082, z_ox=4.31`) | 0.78 [0.78] | **1.50 [1.22]** | 3.77 [1.43] | 4.86* [1.52] | 11.10* [1.52] | 10.28* [10.28] | **31.46* [31.46]** | 6.00* [6.00] |
| `#23` (`T0=-2.20, r0=0.095, C=63.9`) | 705.2 [4.12] | 700.0 [700.0] | 723.1 [723.1] | 424.5 [424.5] | 624.6 [624.6] | 733.0 [733.0] | 725.8 [725.8] | 649.3 [649.3] |

**Physical interpretation & sample-size stability (Tables 4b–4c, Fig. 5):**
Runaway self-heating in the 1D column requires mean annual surface temperature $T_0 + \Delta T_m(t)$ to approach or exceed $0\,^\circ\text{C}$ long enough to prevent winter freeze-back and expose deep high-carbon layers ($z < z_{\text{ox}}$) to multi-year thawed respiration. Lowering $\Delta T_{80}$ from `8.0 °C` to `6.0 °C` reduces draw `#6` (`T0 = -3.67 °C`) from `5.84 °C` to **`0.48 °C`**, and reduces draw `#22` (`T0 = -2.28 °C`) from `31.46 °C` (stiff runaway at `t = 67.5 yr`) to **`1.22 °C` by 2100** (**`1.50 °C` by 2105** with proportional $s_{\text{post}} = 0.03\,^\circ\text{C yr}^{-1}$, `1.54 °C` with fixed $0.04$, `1.44 °C` if held flat after 2100 — no runaway), while draw `#2` (`T0 = -3.94 °C`) also leaves runaway (`2.41 °C` by 2105, `1.68 °C` by 2100). Thus the 2020–2105 risk drops to **`2/24`** (`1/24` by 2100) at `6.0 °C`. Just above `6.0 °C` (`6.23 °C` / `OSCAR × 1.905`), `#2` and `#22` cross the ignition threshold in `2101–2104`, and at `7.0–7.2 °C` (matching Liu et al. 2023 6-ESM soil warming) all **`4/24`** (`#1, #2, #22, #23`) ignite before 2100. Draw `#6` only crosses `5 °C` between `7.2` and `8.0 °C`, while colder draws (`#15, #17`) ignite only at `9.0 °C`. At **every** warming amplitude from `5.0` to `9.0 °C`, `Termination_2070` restores the exact same runaway-inclusive set of draws as unmitigated `SSP5-8.5`, whereas all sustained cooling cases stay `0/24`. An independent **`n = 64` (`seed = 123`)** LHS replicate over the identical 7D parameter bounds confirms that this steep amplitude dependence is not a small-sample artifact of `n = 24`: `SSP2-4.5` and `G6sulfur_Eurasia` both give **`0/64 (0.0%)`**, while `SSP5-8.5` (`ΔT > 5 °C` or runaway, 2020–2105 [2020–2100]) rises from **`0/64 (0.0%)`** [`0/64`] at `5.0 °C` and **`1/64 (1.6%)`** [`1/64`] at `6.0 °C`, to **`7/64 (10.9%)`** [`4/64`] at `7.2 °C`, **`12/64 (18.8%)`** [`8/64`] at `8.0 °C`, and **`23/64 (35.9%)`** [`13/64`] at `9.0 °C`, with `Termination_2070` again removing protection (`1/64`, `8/64 [12.5%]`, `12/64 [18.8%]` at `6.0, 7.2, 8.0 °C`).

**Ramp-shape invariance, saturating-cooling ceiling, and exact binomial uncertainty:**
- *Ramp-shape sensitivity ($p \in \{1.00, 1.15, 1.35\}$):* Varying the `SSP5-8.5` power-law exponent across linear ($p=1.00$), OSCAR-fit ($p=1.15$), and steeper late-accelerating ($p=1.35$) ramps at fixed $\Delta T_{80}$ leaves the `n = 24` runaway-inclusive counts (`ΔT > 5 °C` or `blew_up`) **completely unchanged**: identically `2/24` (`#1, #23`; `1/24` by 2100) at `6.0 °C`, `4/24` (`#1, #2, #22, #23`; all `4/24` by 2100) at `7.2 °C`, and `5/24` (`#1, #2, #6, #22, #23`; `4/24` by 2100) at `8.0 °C`. Thus the 1D ensemble risk is governed by the 80-year warming amplitude rather than ramp curvature.
- *Saturating-cooling ceiling (`SSP2-4.5` / `G6sulfur` stability margin):* Scaling the saturating $1 - e^{-t/45}$ curve to $\Delta T(2100) \in \{3.16, 3.86, 4.50, 5.00, 5.50, 6.00\}\,^\circ\text{C}$ remains at **`0/24`** through **`4.50 °C`** (`max ΔT_self = 0.90 °C`, giving a `+0.64` to `+1.34 °C` safety margin above `G6sulfur_Eurasia` and `SSP2-4.5` that covers upper-range AR6 `SSP2-4.5` warming), crosses to `1/24` (`#23`) at `5.00–5.50 °C`, and reaches `2/24` (`#1, #23`; `1/24` by 2100) at `6.00 °C` — matching the convex power-law `SSP5-8.5` ramp at `6.0 °C`.
- *Exact Clopper–Pearson 95% binomial CIs (2020–2105, runaway-inclusive):* For `n = 24`, sustained cooling `0/24` is `0.0% [0.0%, 14.2%]`, vs. `4.2% [0.1%, 21.1%]` (`5 °C`), `8.3% [1.0%, 27.0%]` (`6 °C`), `16.7% [4.7%, 37.4%]` (`7.2 °C`), `20.8% [7.1%, 42.2%]` (`8 °C`; raw `4/24`: `16.7% [4.7%, 37.4%]`), and `29.2% [12.6%, 51.1%]` (`9 °C`). In the `n = 64` replicate, sustained cooling `0/64` is `0.0% [0.0%, 5.6%]`, cleanly separated from `12/64 = 18.8% [10.1%, 30.5%]` (`8 °C`) and `23/64 = 35.9% [24.3%, 48.9%]` (`9 °C`), whereas at `6 °C` (`1/64 = 1.6% [0.0%, 8.4%]`) the baseline risk is small enough that its 95% CI overlaps `0%`.

![1D enthalpy-Stefan PDE results](fig4_1d_stefan_selfheat.png)

![1D temperature forcing derivations and warming-amplitude sensitivity](fig5_1d_forcing_and_amplitude_sensitivity.png)

#### 4.3.4 Direct CESM2-WACCM Yedoma `TSOI_10cm` 1D Check (2050–2069 climatology, 30 yr, `raw_Yedoma_TSOI10cm`)
- `SSP2-4.5` (`mean -2.20 °C`, `amp 11.19 °C`): `zf = 0.456 m` (`pas 0.448`), `max ΔT_self = 1.87 °C`, `Q_bio = 1.13 W m⁻²`, `C_lost = 7.31 kgC m⁻²`.
- `ARISE-SAI-1.5` (`mean -4.04 °C`, `amp 12.05 °C`): `zf = 0.327 m` (`pas 0.321`), **`max ΔT_self = 1.15 °C (-38%)`**, `Q_bio = 0.90 W m⁻² (-21%)`, **`C_lost = 5.12 kgC m⁻² (-30%)`** — proving that the `+0.86 °C` seasonal-amplitude *increase* under `ARISE-SAI-1.5` is overwhelmed by the summer cooling (JJA mean **`-1.18 °C`**, July peak **`-1.21 °C`**, `9.13` vs. `10.33 °C`). *(Note: the JSON also stores an abandoned `warm_margin_plus5C` diagnostic where shifting the entire uniform-carbon 40 m column to `+2.8/+1.0 °C` caused an unphysical whole-column combustion artifact; it is excluded from all claims.)*

---

## 5. Limiting Cases & Convergence Tables (including +1 refinement beyond)

- **0D limiting cases:** Zero warming (`dTa = 0`): max drift `0.000e+00 °C`. Zero exothermic heat (`A = 0`): `max(Ts − Ta) = 0.000e+00 °C`. `rtol` convergence (`1e-5`→`1e-10`): `r_c = 0.088108 °C yr⁻¹` across all 4 levels.
- **1D limiting cases:**
  - **Two-phase Neumann Stefan** (`Ts = +5 °C`, `Ti = -3 °C`, `θ_w = 0.55`, `t = 10 yr`, `L = 120 m`, `Nz = 250`, `dTf = 0.05 K`): exact `3.7583 m` (`λ = 0.1833`) vs. num `3.8337 m` (`rel_err = 2.01%`, **`E_err = 3.92e-15`**).
  - **Clarke et al. (2021) Eq. (14)** (`κ = 0.16`, `A = 3.9e7`, `D = 25`, `Π̃ = 0.00567`): analytical **`13.395 °C`** vs. num **`13.627 °C`** (`+0.23 °C`); **LC10 limit** (`κ = 100`): analytical **`45.607 °C`** vs. num **`45.393 °C`** (`-0.21 °C`).
  - **Zero warming (`-4 °C`, 50 yr):** max drift `0.000e+00 °C`, `C_err = 0.00e+00`.
  - **Optional Numba vs. pure-SciPy tridiagonal kernel equivalence:** verified to `max |ΔT| ≤ 1.2 × 10⁻¹⁴ °C` across Neumann (`1.0e-14`), Clarke `dTf = 0` (`1.8e-15`), and stiff runaway Draw `#22` (`1.2e-14`).
- **OSCAR convergence:** Abrupt MC `N = 50 / 100 / 250 / 500 / 2000 (4 LSMs)`: `SSP5-8.5` active 2100 = `0.5849 ± 0.0218` / `0.6141 ± 0.0151` / `0.5972 ± 0.0096` / `0.6014 ± 0.0067` / `0.5984 M km²`. Gradual `dt = 1.0 / 0.5 / 0.25 / 0.10 / 0.05 yr`: `cumCO2` = `395.75 / 394.25 / 393.41 / 392.86 / 392.66 Gt` (`0.05%` final refinement).
- **1D PDE convergence (`drained aerobic Yedoma`, 60 yr, quarterly `t_eval`):**

| Refinement | Nz | L (m) | dTf (K) | Δt (yr) | z_f,max (yr 55–60, m) | C_lost (kgC m⁻²) | E_err | C_err |
|---|---|---|---|---|---|---|---|---|
| Grid | 50 | 40 | 0.200 | 0.0250 | 0.6618 | 13.544 | 7.6e-8 | 2.2e-15 |
| Grid | 100 | 40 | 0.200 | 0.0250 | 0.6704 | 13.398 | 4.0e-8 | 2.4e-15 |
| Grid | 200 | 40 | 0.200 | 0.0250 | 0.6969 | 13.335 | 9.3e-9 | 4.7e-15 |
| **Grid (+1)** | **400** | 40 | 0.200 | 0.0250 | 0.7329 | 13.593 | 1.9e-8 | 1.0e-14 |
| Domain (+1) | 100 | **80** | 0.200 | 0.0250 | 0.6984 | 13.689 | 1.5e-6 | 1.6e-14 |
| Mushy width | 100 | 40 | 0.500 | 0.0250 | 0.7442 | 13.633 | 1.1e-8 | 1.1e-14 |
| Mushy width | 100 | 40 | 0.050 | 0.0250 | 0.6562 | 13.407 | 3.7e-8 | 2.9e-15 |
| **Exact Stefan (+1)** | 100 | 40 | **0.000** | 0.0250 | 0.6564 | 13.458 | 1.6e-7 | 4.5e-15 |
| Time step | 100 | 40 | 0.200 | 0.0500 | 0.6661 | 13.414 | 1.1e-7 | 4.4e-15 |
| Time step | 100 | 40 | 0.200 | 0.0125 | 0.6714 | 13.554 | 4.8e-8 | 9.3e-15 |
| **Time step (+1)** | 100 | 40 | 0.200 | **0.0063** | 0.6719 | 13.645 | 1.4e-7 | 1.4e-14 |

*Convergence note:* Time step (`0.07%` change `0.0125 → 0.0063 yr`) and mushy width (`0.03%` change `0.05 → 0.00 K`) are tightly converged; `C_lost` varies `<1.9%` across `Nz = 50–400`. The modest `0.67 → 0.73 m` drift in `zf_max` from `Nz=100 → 400` arises from cell-face alignment with the discontinuous `h_org = 0.25 m` peat boundary and quarterly `t_eval` sampling.

---

## 6. Scope, Assumptions, and `weakest_step`

**What is NOT modeled / remains open:**
- Only one ESM (`CESM2-WACCM`) provides direct paired `ARISE-SAI-1.5` permafrost grids here; `G6sulfur` and polar-SAI OSCAR/1D trajectories are scenario-synthesized from published GeoMIP6 means (`esd-14-55-2023`, `esd-17-1779-2026`, `esd-14-39-2023`) rather than raw 6-ESM grid-level `G6sulfur` NetCDF output.
- The 1D PDE omits dynamic snowpack thickness, vertical hydrology / water-table movement, dynamic `O2` diffusion (prescribing static `z_ox`), thermokarst subsidence/ponding, lateral heat flow, microbial thermal acclimation/mortality, and smoldering oxygen limitation (hence `T_cap = 70 °C` caps reaction rate only, not combustion).
- The `LHS` ensemble uses `n = 24` draws (exact Clopper–Pearson 95% CIs up to `±15–20 pp`; tightened to `0.0% [0.0%, 5.6%]` vs. `18.8% [10.1%, 30.5%]` at `8 °C` in the independent `n = 64` check), and as Table 4b demonstrates, the unprotected `SSP5-8.5` risk fraction depends strongly on the assumed 80-yr permafrost warming amplitude $\Delta T_{80}$ (`1/24` at `5.0 °C`, `2/24` [`1/64`] at `6.0 °C`, `4/24` [`7/64`] at `7.2 °C`, `4/24` raw / `5/24` incl. runaway [`12/64`] at `8.0 °C`, `6–7/24` [`23/64`] at `9.0 °C`). Exact percentages should therefore be read as conditioned regime separation within this idealized drained-Yedoma parameter box, not pan-Arctic area fractions (which additionally require weighting by the unknown real-world fraction of drained aerobic Yedoma).

**`weakest_step`:** Translating the **1D prescribed-`z_ox` aerobic column** (`n = 24` LHS over drained/partially drained Yedoma parameter bounds, whose baseline `SSP5-8.5` risk varies steeply across $\Delta T_{80} = 6.0\text{–}8.0\,^\circ\text{C}$) into pan-Arctic self-heating likelihood — because real-world `O2` penetration depth `z_ox(t)`, soil-moisture limitation, and microbial thermal deactivation/heat loss during active thermokarst drainage are unconstrained at pan-Arctic scale, and `G6sulfur` forcings in OSCAR/1D are scenario-synthesized from published multi-model means rather than direct 6-ESM NetCDF grids.

---

## 7. Reproduction Commands

All code and compact datasets live in this submission folder:
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# 1. Re-extract CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 (needs internet, ~5 min; pre-saved in data/arise_permafrost_summary.npz)
python3 -u extract_arise_permafrost.py
# 2. OSCAR v3.0 / Turetsky-2020 ensemble (~5 s; reads whrc/OSCAR_abrupt_postfire; pre-saved output in data/oscar_abrupt_thaw_results.json)
python3 -u oscar_abrupt_thaw_sai.py
# 3. 0D Wieczorek + 1D enthalpy-Stefan PDE suite including warming-amplitude sweep, shape/ceiling & n=64 checks (~10 min with numba; pure-SciPy fallback if numba unavailable)
python3 -u microbial_self_heating_sai.py
# 4. Regenerate fig1-fig5 (~2 s)
python3 make_figures.py
```
