# PC-016016: Effect of Stratospheric Aerosol Cooling on Abrupt Permafrost Thaw and Microbial Self-Heating

**Proposed verdict:** `result` (scoped strictly to the 10-member CESM2-WACCM paired `ARISE-SAI-1.5` vs. `SSP2-4.5` archive, the calibrated OSCAR v3.0 / Turetsky-2020 5-landscape abrupt-thaw emulator driven by validated published scenarios + GeoMIP6-synthesized residual warming, the 0D Luke–Cox / Wieczorek ODE, and the 1D enthalpy-form Stefan ice-rich soil PDE; 3D coupled ESM simulations with prognostic thermokarst lakes, hydrology, oxygen diffusion, and interactive microbial heat remain open).

---

## 1. Question, Prior Literature, and Answer Summary

### 1.1 Problem statement and `still_open`
- **Statement:** In a greenhouse-warmed climate with reflective stratospheric aerosols (SAI) added to limit warming, how do the onset and spatial extent of abrupt permafrost thaw (thermokarst collapse/lakes) change relative to the same emissions scenario without aerosols?
- **`still_open`:** *"If a proposed feedback from heat generated during microbial decomposition can cause rapid thaw across large areas of ice-rich permafrost, can cooling the surface reduce the chance of entering that regime?"*

### 1.2 Literature review (explicitly distinguishing opened/read vs. search-only)

**Opened and read directly (full XML/PDF/code):**
1. **Futerman et al. (2025)**, *Earth Syst. Dynam.* 16, 939–978 (`esd-16-939-2025.xml`, Sec. 2.6–2.6.3): Explicitly states *"While there has been no modelling study assessing the potential for SRM to avert the widespread and rapid decline envisioned under the permafrost 'collapse' scenario of Amstrong McKay et al. (2022), the fundamental driver of this tipping behaviour is surface temperature, and as such, we expect that reducing local temperatures using SRM would reduce the likelihood of this scenario."* Marks SRM effectiveness on abrupt thaw as *"Likely ineffective for abrupt thaw"* / *"unknown (???)"* in Table 1.
2. **Liu, Moore, & Chen (2023)**, *Earth Syst. Dynam.* 14, 39–53 (`esd-14-39-2023.xml`, PInc-PanTher, 6 ESMs, gradual thaw only): Under SSP5-8.5, SSP2-4.5, G6solar, and G6sulfur, 2020–2100 permafrost area declines by `9.2 ± 0.4`, `5.6 ± 0.4`, `5.8 ± 0.3`, and `6.1 ± 0.4 million km²`, mitigating area loss by ~39%, 37%, and 34% (and soil C loss from `81 ± 8 Pg` to `47 ± 6`, `37 ± 11`, and `43 ± 9 Pg`, i.e., 42%, 54%, and 47%). Annual mean soil T cools by `3.5 ± 0.2 °C` (G6solar) and `3.3 ± 0.4 °C` (G6sulfur) vs. SSP5-8.5. Explicitly omits abrupt thaw and thermokarst.
3. **Chen et al. (2023)**, *Earth Syst. Dynam.* 14, 55–79 (`esd-14-55-2023.xml`, 5 ESMs + anomaly-forcing CLM5): Over the baseline PF50% region (2080–2099), G6sulfur exhibits **`+0.6 ± 0.6 °C` annual residual warming** vs. SSP2-4.5, with strong seasonality (**`+2.1 ± 0.8 °C` DJF**, **`+0.2 ± 0.5 °C` JJA**). Over northern Eurasia, 2 m soil temperature shows **`+0.8 ± 0.8 °C` (DJF)** and **`+0.6 ± 0.7 °C` (JJA)** residual warming in G6sulfur vs. SSP2-4.5 (CLM5: `+0.7 ± 0.7 °C` DJF, `+0.6 ± 0.5 °C` JJA). Remnant CLM5 permafrost (ALT ≤ 3 m) is `58%` (G6solar), `56%` (G6sulfur), `59%` (SSP2-4.5), and `26%` (SSP5-8.5).
4. **Businger et al. (2026)**, *Earth Syst. Dynam.* 17, 1779–1798 (`esd-17-1779-2026.xml`, 6 GeoMIP6 ESMs): Under equatorial G6sulfur vs. SSP2-4.5 (2080–2099), permafrost area is **`-1.08 × 10^6 km²`** (`5/6` models, CI `[-1.83, -0.43] × 10^6 km²`) vs. `+4.61 × 10^6 km²` relative to SSP5-8.5. Robust east–west summer thaw-depth dipole of **`+0.769 m`** (`6/6` models, `p = 0.002`, CI `[0.144, 1.033] m`): Eastern Hemisphere **`+0.491 m`** (`5/6` models) vs. Western Hemisphere **`-0.278 m`** (`3/6` models), driven by winter NAO+ (`+6.30 ± 3.35 hPa`, `+1.02 ± 1.10` index) and summer NAO− (`-0.61 ± 0.60`).
5. **Clarke, Huntingford, Ritchie, & Cox (2021)**, *Eur. Phys. J. Spec. Top.* 230, 3335–3341 (full 7-pp PDF from NORA + GitHub `josephjclarke/ContinuumCompostBomb`): 1D soil diffusion + exothermic respiration PDE **without** water–ice phase change and **without** carbon depletion; finds critical seasonal half-amplitude `~32.5 °C` at `κ = 0.16 W m⁻¹ K⁻¹`, `H = 0.4 m`, `λ = 10 W m⁻² K⁻¹`, `Π = 0.5 kgC m⁻² yr⁻¹`, `Q10 = 2.5`. **Erratum found:** Table 1 of the published PDF prints `A = 3.9 × 10^9 J (kg C)⁻¹`, whereas both thermochemistry and the authors' official GitHub code (`figure1.py`, `figure2.py`) use **`A = 3.9 × 10^7 J (kg C)⁻¹`** (a 100× typographical error in Table 1).
6. **Schädel et al. (2026)** repo `whrc/OSCAR_abrupt_postfire` (`core_fct/fct_process.py`, `input_data/parameters/Pars_{JSBACH,JULES_DR,JULES_SR,ORCHIDEE}_500_b.nc`, `results/Figure1_*.csv`, `FigureS6_*.csv`).

**Search-only / abstract-only (not opened in full; not quoted verbatim beyond verified summaries):**
- Morrison, Barnes, & Hurrell (2024), *Earth's Future* `10.1029/2023EF004151` (noted in `files/problems.json` settled item #3: prevents local talik formation in ~1 million km²; search summary gives 1.1 M km² prevented + 0.3 M km² delayed).
- Zhao et al. (2025), *Earth's Future* `10.1029/2025EF006736` (SAI latitude strategies for tipping elements).
- Lee et al. (2019), *Earth's Future* `10.1029/2018EF001146` (permafrost under GLENS SAI and termination; no compost-bomb/self-heating).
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
   **YES — strongly, conditionally, and asymmetrically:**
   - **Thermochemical gate:** Standard NIST enthalpies give **`A_aer = 38.89 MJ (kg C)⁻¹`** (aerobic glucose oxidation) vs. **`A_meth = 1.83 MJ (kg C)⁻¹`** (gas-phase anaerobic methanogenesis; `3.26 MJ (kg C)⁻¹` aqueous) — a **21.3×** drop. Purely anaerobic methanogenic permafrost **cannot** undergo compost-bomb R-tipping (`0D r_c = 8.13 °C yr⁻¹`, `92×` higher than aerobic `0.088 °C yr⁻¹`; `1D Δz_self = 0.00 m`, `ΔT_self ≤ 0.18 °C` across all scenarios).
   - **Phase-change gate (re-evaluating Clarke et al. 2021):** Adding ground-ice latent heat (`184 MJ m⁻³` at `θ_ice = 0.55` vs. sensible heat ~20 MJ m⁻³) **invalidates** Clarke et al.'s *"second-order"* assumption: critical seasonal half-amplitude jumps from **`32.2 °C`** (no ice, reproducing Clarke Fig. 1) to **`49.7 °C`** (`Ta0 = 0 °C`) and **`58.2–60.7 °C`** (`Ta0 = -4 °C`, `θ_ice = 0.55–0.70`) — pushing realistic Arctic/Siberian seasonal cycles (`18–30 °C`) out of the pure seasonal-cycle compost-bomb regime.
   - **Sustained pre-onset surface cooling strongly prevents self-heating:**
     - In the **0D Wieczorek model**, sustained SAI (`0.005–0.02 °C yr⁻¹`) stays well below `r_c = 0.063–0.192 °C yr⁻¹`, preventing tipping even in the `sensitive` (`β = 0.82`) archetype that tips under both `SSP5-8.5` and `SSP2-4.5`.
     - In the **1D `L = 40 m` enthalpy-Stefan PDE** (`n_lhs = 24` literature-bounded drained/partially-drained Yedoma draws, 2020→2105), sustained cooling drops `P(ΔT_self > 5 °C)` from **`16.7% (4/24)`** (`SSP5-8.5`) to **`0% (0/24)`** (`SSP2-4.5`, `G6sulfur_Eurasia`, `Polar_SAI`, `Delayed_SAI_2050`), drops `P(Δz_self > 0.5 m)` from **`29.2% (7/24)`** to **`0% (0/24)`**, and drops `P(Q_bio > 1 W m⁻²)` from **`33.3% (8/24)`** to **`0%`** (`4.2%` delayed 2050). For the **`boreal_peatland_margin`** column (`T0 = -2 °C`, `h_org = z_ox = 1.0 m`, `C = 65 kgC m⁻³`), `Polar_SAI` / `G6sulfur_Eurasia` limit thaw to **`0.48–0.66 m`** (`Δz_self ≤ 0.01 m`, `C_lost = 20.8–25.7 kgC m⁻²`), whereas `SSP5-8.5` triggers a deep self-heating talik of **`8.22 m` (`Δz_self = +3.25 m`, `ΔT_self = 8.27 °C`, `C_lost = 197.3 kgC m⁻²`)**.
   - **Critical caveat 1 — Termination-shock R-tipping paradox:** Abrupt 2070 SAI termination **reverses the protection and can amplify peak self-heating above unmitigated `SSP5-8.5`**, because surface cooling prevents soil carbon from gradually depleting before the rapid post-termination warming spike (`0.3–0.8 °C yr⁻¹`). This amplification is demonstrated robustly in **0D**, where `moderate (β=0.60, r_c=0.154 °C yr⁻¹)` and `fastC (τ_C=50 yr, r_c=0.192 °C yr⁻¹)` **never tip on `SSP5-8.5` (`0.088–0.11 °C yr⁻¹`) yet DO tip within `3.3–8.9 yr` of 2070 termination** (`ΔT_sup = 4–6 °C, τ = 5–10 yr`), and in the clean (non-truncated) **1D regimes** `fast_aerobic_yedoma` (`5.11` vs. `4.53 °C`, `Q_bio_late = 1.58` vs. `1.36 W m⁻²`), `drained_aerobic_yedoma` (`2.92` vs. `2.74 °C`), and `boreal_peatland_margin` (`8.43` vs. `8.27 °C`, `Q_bio_late = 1.79` vs. `1.69 W m⁻²`, `zf = 7.85 m`, `Δz = +3.15 m`). In the `n = 24` 1D `LHS` ensemble, `Termination_2070` fully restores `SSP5-8.5`-level risk (`P(ΔT_self > 5 °C) = 20.8% [5/24]` vs. `16.7% [4/24]`, `P(Q_bio > 1 W m⁻²) = 37.5% [9/24]` vs. `33.3% [8/24]`, `qbio_p90 = 10.78` vs. `6.96 W m⁻²`), though the small `Term70 − SSP5-8.5` excess lies within `±1`-draw / stiff-truncation noise (`#1, #2, #22`).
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

All entries above have `10/10` sign agreement and `p ≤ 0.0022` (except `tsoi_amp` N. America `9/10`, `p = 2.3e-4`). `NH_PF` warming rates (2035–2069 OLS slope): `SSP2-4.5` **`+0.0510 ± 0.0096 °C yr⁻¹`** (`TSOI`: `+0.0565`), `ARISE-SAI-1.5` **`-0.0006 ± 0.0144 °C yr⁻¹`** (`TSOI`: `-0.0005`). `FSNO_DJF` changes minimally (`+0.001` frac).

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
- `SSP2-4.5`: `1.48 / 2.05 / 2.43 / 2.81 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `0.999`.
- `SSP4-6.0`: `1.47 / 2.13 / 2.62 / 3.17 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `0.999`.
- `SSP5-8.5`: `1.53 / 2.44 / 3.32 / 4.63 °C`, CO₂ RMSE `0.0000`, CH₄(2100) ratio `0.998`.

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
Solved via conservative cell-centered finite volumes on a stretched deep grid (`L = 40 m`, `dz[0] ≈ 2 cm`, preventing artificial 100-yr bottom-boundary reflection!), piecewise-linear enthalpy `H(T)` with mushy width `dTf = 0.2 K` (and verified at exact sharp Stefan `dTf = 0.0 K`), Farouki geometric-mean frozen/thawed thermal conductivities with organic-peat top layer, harmonic face conductance, exact exponential-Euler local carbon depletion (`c ≥ 0` guaranteed), Backward-Euler Newton with `scipy.linalg.solve_banded` (`E_err ~ 1e-15 to 1e-7`, `C_err ~ 1e-16 to 1e-14`), depth-stratified `A(z) = A_aer` (`z ≤ z_ox`) vs. `A_meth` (`z > z_ox`), and rate-capped `T_cap = 70 °C` (note: temperature itself is not capped, so values `>100 °C` indicate runaway combustion/smoldering breach past the biochemical cap).

**Re-evaluating Clarke et al. (2021) seasonal-cycle compost bomb (`A = 3.9e7`):**
- Original (no ice, no depletion, `Ta0 = 0 °C`): **`32.23 °C`** (matches Clarke Fig. 1: `32.5 °C`).
- Add C depletion only (`Ta0 = 0 °C`): **`32.96 °C`**.
- Add ice `θ_ice = 0.30` (no depl., `Ta0 = 0 °C`): **`43.91 °C`**.
- Add ice `θ_ice = 0.55` (no depl. / with depl., `Ta0 = 0 °C`): **`48.77 / 49.74 °C`**.
- Add ice `θ_ice = 0.55` / `0.70` (with depl., `Ta0 = -4 °C`): **`58.22 / 60.66 °C`** — well above realistic Siberian seasonal half-amplitudes (`18–30 °C`).

### Table 3: 1D `L = 40 m` permafrost regimes (2020→2120; Yedoma initialized with `10 kgC m⁻³` modern active layer & pristine `C_vol_0` below `z_ALT0`; every run verified `ok=True, blew_up=False, E_err ≤ 8.2e-8`)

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

### Table 4: 1D `LHS` ensemble (`n = 24`, `L = 40 m`, `Nz = 60`, `2020→2105`, trimmed cleanly on runaway)
Bounds: `C_vol ∈ [20, 70] kgC m⁻³`, `r0 ∈ [0.01, 0.12] yr⁻¹` (log-uniform), `Q10 ∈ [2.0, 3.5]`, `z_ox ∈ [0.5, 5.0] m`, `θ_ice ∈ [0.40, 0.70]`, `h_org ∈ [0.10, 0.60] m`, `T0 ∈ [-8, -2] °C`.

| Scenario | P(ΔT>2°C) | P(ΔT>5°C) | P(ΔT>15°C) | P(Δz>0.5 m) | P(Δz>1 m) | P(Q_bio>1 W m⁻²) | `n_blew_up` | ΔT med / p90 (°C) | Q_bio p90 (W m⁻²) |
|---|---|---|---|---|---|---|---|---|---|
| `SSP5-8.5` | 25.0% | 16.7% | 8.3% | 29.2% | 20.8% | 33.3% | 3 (#1,2,22) | 0.58 / 6.42 | 6.96 |
| `Termination_2070` | 25.0% | **20.8%** | 8.3% | 25.0% | 20.8% | **37.5%** | 3 (#1,2,22) | 0.51 / 6.16 | **10.78** |
| `Delayed_SAI_2050` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 4.2% | 0 | 0.16 / 0.54 | 0.67 |
| `G6sulfur_Eurasia` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.12 / 0.44 | 0.60 |
| `SSP2-4.5` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.13 / 0.48 | 0.55 |
| `Polar_SAI` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0 | 0.06 / 0.29 | 0.29 |

*Notes:* For the 3 stiff runaway draws (`#1, #2, #22`, terminating at `t = 66.0–68.0 yr` under `SSP5-8.5` and `Termination_2070`), reported `ΔT`, `Δz` (`+1.02` to `+1.98 m`), and `Q_bio` are **strict lower bounds**. In this `n = 24` LHS sample, the `Termination_2070` vs. `SSP5-8.5` difference (`5/24` vs. `4/24` for `ΔT > 5 °C`; `9/24` vs. `8/24` for `Q_bio > 1 W m⁻²`; `qbio_p90 = 10.78` vs. `6.96 W m⁻²`) rests on a single-draw margin and sits within the 3 Newton-truncated stiff runs (`#1, #2, #22`), so it establishes **full loss of protection** under abrupt termination while the robust `Term70 > SSP5-8.5` *amplification* rests on the 0D archetypes (`moderate`, `fastC`) and clean non-truncated 1D regimes (`Table 3`). Draw `#23` (`C=63.9, r0=0.095, z_ox=3.77, T0=-2.20`) completes full 85 yr with runaway ignition (`ΔT = 725.8 / 733.8 °C`, `Δz = +29.0 / +26.5 m`, `C_lost = 1,690 / 1,582 kgC m⁻²`) yet stays at `ΔT = 0.42 °C` under `SSP2-4.5`. All 4 non-shock scenarios have **`n_blew_up = 0`**.

**Direct CESM2-WACCM Yedoma `TSOI_10cm` 1D check (2050–2069 climatology, 30 yr, `raw_Yedoma_TSOI10cm`):**
- `SSP2-4.5` (`mean -2.20 °C`, `amp 11.19 °C`): `zf = 0.456 m` (`pas 0.448`), `max ΔT_self = 1.87 °C`, `Q_bio = 1.13 W m⁻²`, `C_lost = 7.31 kgC m⁻²`.
- `ARISE-SAI-1.5` (`mean -4.04 °C`, `amp 12.05 °C`): `zf = 0.327 m` (`pas 0.321`), **`max ΔT_self = 1.15 °C (-38%)`**, `Q_bio = 0.90 W m⁻² (-21%)`, **`C_lost = 5.12 kgC m⁻² (-30%)`** — proving that the `+0.86 °C` seasonal-amplitude *increase* under `ARISE-SAI-1.5` is overwhelmed by the summer cooling (JJA mean **`-1.18 °C`**, July peak **`-1.21 °C`**, `9.13` vs. `10.33 °C`)! *(Note: the JSON also stores an abandoned `warm_margin_plus5C` diagnostic where shifting the entire uniform-carbon 40 m column to `+2.8/+1.0 °C` caused an unphysical whole-column combustion artifact; it is excluded from all claims.)*

![1D enthalpy-Stefan PDE results](fig4_1d_stefan_selfheat.png)

---

## 5. Limiting Cases & Convergence Tables (including +1 refinement beyond)

- **0D limiting cases:** Zero warming (`dTa = 0`): max drift `0.000e+00 °C`. Zero exothermic heat (`A = 0`): `max(Ts − Ta) = 0.000e+00 °C`. `rtol` convergence (`1e-5`→`1e-10`): `r_c = 0.088108 °C yr⁻¹` across all 4 levels.
- **1D limiting cases:**
  - **Two-phase Neumann Stefan** (`Ts = +5 °C`, `Ti = -3 °C`, `θ_w = 0.55`, `t = 10 yr`, `L = 120 m`, `Nz = 250`, `dTf = 0.05 K`): exact `3.7583 m` (`λ = 0.1833`) vs. num `3.8337 m` (`rel_err = 2.01%`, **`E_err = 3.92e-15`**; with `lam_atm=1e4, max_step=0.02`, `0.65%` at `Nz=250, dTf=0.05` on earlier grid stretch).
  - **Clarke et al. (2021) Eq. (14)** (`κ = 0.16`, `A = 3.9e7`, `D = 25`, `Π̃ = 0.00567`): analytical **`13.395 °C`** vs. num **`13.627 °C`** (`+0.23 °C`); **LC10 limit** (`κ = 100`): analytical **`45.607 °C`** vs. num **`45.393 °C`** (`-0.21 °C`).
  - **Zero warming (`-4 °C`, 50 yr):** max drift `0.000e+00 °C`, `C_err = 0.00e+00`.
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
- Only one ESM (`CESM2-WACCM`) provides direct paired `ARISE-SAI-1.5` permafrost grids here; `G6sulfur` and polar-SAI OSCAR/1D trajectories are scenario-synthesized from published GeoMIP6 means (`esd-14-55-2023`, `esd-17-1779-2026`) rather than raw 6-ESM grid-level `G6sulfur` NetCDF output.
- The 1D PDE omits dynamic snowpack thickness, vertical hydrology / water-table movement, dynamic `O2` diffusion (prescribing static `z_ox`), thermokarst subsidence/ponding, lateral heat flow, microbial thermal acclimation/mortality, and smoldering oxygen limitation (hence `T_cap = 70 °C` caps reaction rate only, not combustion).
- The `LHS` ensemble uses `n = 24` draws (`SE ≈ ±8–10%` on binomial probabilities near 20%), so exact percentages should be read as order-of-magnitude regime separation (`~0%` sustained SAI vs. `~17–38%` `SSP5-8.5` / `Termination_2070`), not pan-Arctic area fractions (which additionally require weighting by the unknown real-world fraction of drained aerobic Yedoma).

**`weakest_step`:** Translating the **1D prescribed-`z_ox` aerobic column** (`n = 24` LHS over drained/partially drained Yedoma bounds) into pan-Arctic self-heating likelihood — because real-world `O2` penetration depth `z_ox(t)`, soil-moisture limitation, and microbial thermal deactivation/heat loss during active thermokarst drainage are unconstrained at pan-Arctic scale, and `G6sulfur` forcings in OSCAR/1D are scenario-synthesized from published multi-model means rather than direct 6-ESM NetCDF grids.

---

## 7. Reproduction Commands

All code and compact datasets live in `submission/PC-016016/`:
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# 1. Re-extract CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 (needs internet, ~5 min; pre-saved in data/arise_permafrost_summary.npz)
python3 -u submission/PC-016016/extract_arise_permafrost.py
# 2. OSCAR v3.0 / Turetsky-2020 ensemble (~5 s; reads cloned .tmp/sai-perm/OSCAR_abrupt_postfire; pre-saved output committed in data/)
python3 -u submission/PC-016016/oscar_abrupt_thaw_sai.py
# 3. 0D Wieczorek + 1D enthalpy-Stefan PDE suite (~25 min, 1 CPU, <400 MB RAM)
python3 -u submission/PC-016016/microbial_self_heating_sai.py
# 4. Regenerate fig1-fig4 (~2 s)
python3 submission/PC-016016/make_figures.py
```
