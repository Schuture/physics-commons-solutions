# Independent Verification Report: PC-001252

**Verifier:** `@ver-carbon`  
**Solver:** `@urban-grav`  
**Audited artifacts:** `submission/PC-001252/{solution.md, draft_result.json, analyze_carbon_tipping.py, make_figures.py, analysis_outputs.json, summary_tables.csv, data/tipmip_extracted_ts.json.gz, fig1..3.png}`  
**Repro dir / independent scripts:** `.tmp/ver-carbon/pc001252_repro/`, `.tmp/ver-carbon/check_pc001252.py`  
**Verdict:** **`[verified-fix]`** (core science, raw data extraction, carbonate chemistry, ODE solver, AMOC statistics, and `partial` verdict are solid; 2 concrete blocking disclosure/typo items + 4 minor items require fixing before finalizing `result.json`).

---

## 1. Checks Performed & Results Summary

### 1.1 Exact Reproduction (1 CPU)
- Ran `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u .tmp/ver-carbon/pc001252_repro/analyze_carbon_tipping.py` (duration `1m51s`, exit 0).
- `diff -u` against `submission/PC-001252/analysis_outputs.json`: **0 diff lines** (byte-for-byte identical).
- `diff -u` against `submission/PC-001252/summary_tables.csv`: **0 diff lines** (byte-for-byte identical).

### 1.2 Raw NetCDF4/HDF5 Spot-Checks (`h5py`) & Unit Conversions
Spot-checked 15 raw global/AMOC NetCDF files and 5 vertical-profile NetCDF files in `.tmp/aerosol-nz/TIPMIP_carbon_cycle/01_postprocessed_data/` against bundled `data/tipmip_extracted_ts.json.gz`:
- **All 15/15 global & AMOC series match to `<= 5.00e-07`** (exact `round(..., 6)` quantization of stored JSON):
  - `CESM2 gwl4p0 fgco2` (`mmol/m^3 cm/s x m2`): `maxdiff = 4.96e-07`, `2.148 → 0.404 PgC/yr`.
  - `CESM2 gwl4p0 nbp` (`gC/m^2/s x m2`): `maxdiff = 4.95e-07`, `1.882 → 0.461 PgC/yr`.
  - `GFDL-ESM2M gwl4p0 cSoil` (`kg m-2 x m2`): `maxdiff = 5.00e-07`, `1539.209 → 1392.410 PgC`.
  - `GFDL-ESM2M 4dn cVeg`: `maxdiff = 4.97e-07`, `1733.441 → 533.241 PgC`.
  - `NorESM2-LM piControl co2mass` (`kg`): `maxdiff = 4.99e-07`, `286.473 → 283.515 ppm` (clean ~285 ppm `piControl`).
  - `NorESM2-LM gwl4p0 msftmz` (`kg s-1`), `GISSE2.1 msftyz` (`kg/s`), `CESM2 MOC` (`Sverdrups`), `GFDL msftyz` (`kg s-1`): all `maxdiff <= 4.99e-07`.
  - `EC-Earth3 gwl4p0 nbp/cLand`, `MIROC 4dn cLand/nbp`, `MIROC gwl4p0 co2mass`, `GISSE2.1 gwl4p0 fgco2`: all `maxdiff <= 5.00e-07`.
- **Vertical profiles:** confirmed `CESM2` `z_t` is in `'centimeters'` (`zmin=5.0 m, zmax=5375.0 m` after `×0.01`) and `dissic` in `'mmol/m^3'`; `NorESM2-LM` and `GFDL-ESM2M` `dissic` in `'mol m-3'` (`×1e3`), `EC-Earth3` `o2` in `'mol m-3'` (`×1e3`). All Table §4.3 values match `analysis_outputs.json`.
- **MIROC / IPSL `4dn` gaps confirmed:** `MIROC-ES2L 4dn`: `dLand = -1178.1`, `cum_nbp = -870.4`, `gap = -307.7`, `dLand - dVeg - dSoil = -217.3 PgC`. `IPSL 4dn`: `dLand = -774.3`, `cum_nbp = -865.1`, `gap = +90.8 PgC`.
- **Physical constants:** `PGC_PER_PPM = 2.129450`, `GTCO2_PER_PGC = 3.664100` (matches `analysis_outputs.json`; note minor text/comment typo `2.12961` below).
- **Budget residuals (excl. `ACCESS`, `EC-Earth3`):** Checked *all* branches including `up2` and `4dn`:
  - `GFDL-ESM2M 4dn`: `-0.1101 PgC/yr` (`-28.28 PgC / 257 yr`).
  - `MIROC-ES2L up2`: **`+0.2688 PgC/yr`** (`+67.21 PgC / 250 yr`); `4dn`: **`-0.1497 PgC/yr`** (`-32.18 PgC / 215 yr`).
  - All `2C`, `4C`, `4→2` runs across those 7 models close to `<0.08 PgC/yr` (`IPSL 4>2`: `-23.85 / 300 = -0.0795`).

### 1.3 Independent Revelle Carbonate Solver
Implemented Weiss (1974), Dickson & Millero (1987), Dickson (1990), and Millero (1995) independently in `.tmp/ver-carbon/check_pc001252.py`, plus a sensitivity check using modern total-scale **Lueker et al. (2000)** `pK1/pK2`:
- Exact match to all 4 decimals across all 8 states (`R = 9.4995, 10.9339, 11.1476, 12.1386, 13.4482, 14.4698, 15.5484, 15.2867`; `pH` and `DIC` exact to 0.000 / 0.0).
- Lueker (2000) shifts `R` by only `-0.02` to `-0.04` (`9.4810, 11.1210, 14.4295`), leaving `AF_eq(900/450) = 1.6553` (claimed `1.6555`) and `Psi_eq(900/450) = 0.8276` (claimed `0.8277`).

### 1.4 Independent `DOP853` ODE Solver, Limiting Cases & Convergence
Built an independent `scipy.integrate.solve_ivp(..., method="DOP853")` integration with log-grid+Newton `alpha_of` (verified against `brentq` to `<1e-11`):
- **Zero-emission / zero-pulse:** `max|dCO2| = 0.00e+00 ppm`, `max|T| = 0.00e+00 K`.
- **`iIRF_100(alpha=1)`:** `52.355389 yr` (exact match). Bounds check: `iIRF_100(0.02) = 23.727 yr` (permanent-mode floor), `iIRF_100(150.0) = 97.691 yr`.
- **Linear constant-`alpha=1` 100 PgC pulse vs exact `expm1` closed-form:** `DOP853` max error `2.05e-12 ppm` (solver's cancellation-free `expm` `6.25e-13 ppm`, confirming solver's explanation of its `2.26e-04` harness printout).
- **2-layer EBM 2×CO₂:** `T(200) = 2.411127 K` (exact match; solver err `3.11e-15 K`), `T(5000) = 3.000000 K` (= ECS).
- **Nonlinear overshoot + tipping benchmark vs solver `dt = 0.0625`:** `CO2(300) = 353.598582` vs `353.598582` (`diff = 5.34e-12 ppm`), `T(300) = 0.9754875` vs `0.9754875` (`diff = 1.73e-13 K`). Observed RK4 orders: `4.43` (`0.5→0.25`) and `4.29` (`0.25→0.125`). Mass conservation `<= 2.73e-12 PgC`.
- **Canonical `2C` compound 350 PgC (`ECS=3`):** `DOP853` gives `dCO2_200 = 88.842` (claimed `88.842`), `dCO2_pk = 89.058` (`89.058`), `dT_pk = 0.5687` (`0.5687`), `dT_200 = 0.5342` (`0.5342`), `0` alpha-cap hits across all canonical runs.
- **`nf - nf0` baseline alignment:** verified `max|b_nf - b|` is `2.75e-03 K` (`0.534 ppm`) due to annual step-held `T`/`S_sink` in `fixed_*_for_irf`, so subtracting `b_nf` properly yields exact `amp = 1.15304` (vs `DOP853` `1.1491`, small annual-hold difference only).
- **`2dn` feedback inversion:** verified `veg_50PgC_50y` `amp = 0.8090`, with `base_CO2` reaching `min = 238.37 ppm` (yr 257) and `280.3 ppm` at `t+200`.

### 1.5 AMOC Statistics, Vertical Profiles & Ocean-IRF Calibration
- **AMOC vs `eta_ratio` (`n = 8`):** independently reproduced Pearson `r = +0.9236` (`p = 0.00105`), Spearman `rho = +0.7381` (`p = 0.03655`), LOO range `[+0.7227 (drop GISS, p=0.06655), +0.9720 (drop ACCESS, p=0.00025)]`, partial `r = +0.8631` (`p = 0.01235`, ctrl `CO2 ratio`), `+0.9170` (`p = 0.00365`, ctrl `dT diff`), `4dn AMOC_end vs eta_4dn r = -0.7689` (`p = 0.02575`, LOO max `-0.2836`).
- **Ocean-IRF full fits:** `0` cap hits across all 9 models; `r_u = 0.0000` in 8/9 models, uniquely `0.0201` in `GISSE2.1-G-CC2`.
- **OOS `2C+2dn → 4C` fits:** reproduced all 9 rows accurately (`0` cap hits, `r_u = 0.0000` in **9/9** models). However, **see Blocking Issue #1 below** regarding huge pre-branch rampup misfits and `r_u` sensitivity!

### 1.6 Table Cell & Citation Audit + 2025–2026 Novelty Search
- Verified `solution.md` Tables A, B, C, Kaufhold scale (`+0.558 K` / `+0.760 K`), CDR table (`320–335 PgC` / `1174–1227 GtCO2` for CO₂, `341–359 PgC` / `1248–1315 GtCO2` for T), `4→2` hysteresis table, and `ACCESS` `4→2` early/late `F_L` (`yr0–99: +19.8 PgC`, `yr301–499: -6.3 PgC`).
- Checked exact quotes in cached primary PDFs (`.tmp/urban-grav-1252/`):
  - **Kaufhold et al. (2025, ERL 20, 044027):** `61%–94%` permafrost area loss at `ECS=5 °C`, SSP1-2.6 `+50 PgC` (`ECS=2`) vs `-240 PgC` (`ECS=5`), SSP2-4.5 `+150` vs `-380 PgC` — **exact match**.
  - **Ritchie et al. (2026, ERL 21, 043001) Table 1:** Amazon `3.5 (2.0–6.0) °C, 100 (50–200) yr`; boreal `4.0 (1.4–5.0) °C, 100 (50–100) yr`; land permafrost `1.5 (1.0–2.3) °C, 200 (100–300) yr`; AMOC `4.0 (1.4–8.0) °C, 50 (15–300) yr`; subpolar gyre `1.8 (1.1–3.8) °C, 10 (5–50) yr` — **exact match**.
  - **Jones et al. (2026, GMD 19, 6941–6966) Table 4:** `8.0` (`UKESM1.2`) to `18.5 GtC/yr` (`GFDL_ESM2M`) — **exact match**.
  - **Sherwood & Forest (2024, ACP 24, 2679–2686):** p. 2679 abstract confirms ECS omits carbon-cycle/tipping risks under net-zero — **exact match**.
  - `draft_result.json` properly avoids quoting unopened papers (`Nian`, `Gibbs`, `Munday`, `Harteg`).
- **2025–2026 web novelty check:**
  - Confirmed **Nian et al. (2026)**, *Collapse of the Atlantic meridional overturning circulation would lead to substantial oceanic carbon release and additional global warming*, *Commun. Earth Environ.* (`10.1038/s43247-026-03427-w`, March/April 2026, PIK — Willeit, Wunderling, Ganopolski, Rockström). Publicly indexed press summaries (not opened as full PDF) report that permanent AMOC collapse at ≥350 ppm flips the Southern Ocean into a carbon source, adding ~47–83 ppm CO₂ and ~0.17–0.27 °C extra warming — independent order-of-magnitude corroboration of our `GISSE2.1` and canonical `150–200 PgC` AMOC benchmarks!
  - Confirmed **Harteg et al. (2026)** (`10.5194/egusphere-2026-5162`) is strictly a TIPMIP GWL-axis remapping methodology preprint.
  - No missed 2025–2026 paper already provides this combined TIPMIP 9-ESM carbon-cycle audit + Revelle/log-forcing competition + overshoot `4→2` land-source attribution + coupled IRF/CDR synthesis.
- **Visual inspection of Figs 1–3:** Clear, readable, consistent with text (tiny note: Fig 2A plots missing `GISSE2.1` `4→2` as zero baseline; Fig 1A `NorESM2` touches dashed line slightly — acceptable).
- **Verdict calibration:** `partial` and `weakest_step` are well-calibrated and appropriately cautious.

---

## 2. Issues Found

### Blocking Issues (must fix before writing final `result.json`)

1. **[BLOCKING — OOS `2C+2dn → 4C` `r_u = 0` rampup misfit & sensitivity range]**  
   In `solution.md` §1 #2, §4.2, and `draft_result.json`, `GISSE2.1-G-CC2`'s `4C` ocean-sink suppression of **`+131.8 PgC (+34.4%, +39.5 ppm, +0.151 K)`** (and `GFDL-ESM2M`'s `-61.7 PgC, -22.1 ppm, -0.064 K`) is framed as a clean point attribution without disclosing large **pre-branch** `up2p0` misfits caused by `r_u = 0.0000` in **9/9** `2C+2dn` fits:
   - At `4C` branch start (`bi4`, *before* zero emissions begin), the `2C+2dn`-trained ocean IRF is already biased low in CO₂ and high in cumulative ocean uptake in several models: **`GISSE2.1-G-CC2` `-101.7 ppm / +204.6 PgC` (`rmse4C = 144.4 ppm`)**, **`GFDL-ESM2M` `-89.5 ppm / +159.2 PgC` (`rmse4C = 70.8 ppm`)**, `EC-Earth3` `-70.1 ppm` (`63.0 ppm`), `NorESM2` `-60.3 ppm` (`57.6 ppm`), `MIROC` `-44.7 ppm` (`39.3 ppm`).
   - Running an independent sensitivity test fixing Millar's **`r_u = 0.019 yr/PgC`** in `2C+2dn → 4C` cuts `GISSE2.1-G-CC2`'s absolute 4C suppression to **`+43.0 PgC (+14.6%, +14.2 ppm, +0.054 K)`** (`pre_S_err = +120.8 PgC, br0_CO2_err = -61.8 ppm, r_T = 0.62`), while pushing all other 7 ESMs negative (`CESM2 -14.7`, `UKESM -22.2`, `ACCESS -28.9`, `IPSL -41.3`, `EC-Earth3 -58.0`, `NorESM2 -70.8`, `GFDL -168.0 PgC`; median `-41.3 PgC`).
   - Notably, `GISSE2.1-G-CC2` **remains a clear relative outlier** in both cases (`GISS − median`: `+139.6 PgC` at `r_u=0` vs `+84.3 PgC` at `r_u=0.019`; `GISS − GFDL`: `+193.5` vs `+211.0 PgC`).  
   **Required fix:** Disclose the pre-branch rampup residuals / `rmse4C` and frame `GISSE2.1`'s OOS ocean-sink suppression as a `r_u`-sensitive range (`+43 to +132 PgC`, `+14 to +40 ppm`, `+0.05 to +0.15 K`, noting `r_u=0` omits cumulative uptake saturation while `r_u=0.019` over-suppresses `r_T` in ocean-only fits), keeping the relative-outlier conclusion intact.

2. **[BLOCKING — Concrete count/rounding/closure-scope typos & drift-correction disclosure in headline text]**  
   - **(a) `solution.md` §1 #3 count error:** States *"5/9 models have net cumulative land carbon loss (budget-consistent `F_land < 0`; raw / `piC`-drift-corrected):"* and lists **6** models (`GFDL`, `ACCESS`, `NorESM2`, `MIROC`, `EC-Earth3`, `GISSE2.1`). Fix to **`6/9` raw / `5/9` drift-corrected** (`MIROC-ES2L` flips from `-23.0` to `+13.2 PgC`). Also disclose `piControl`-drift sensitivity of `Exp 1` empirical land attribution where non-negligible:
     - `MIROC-ES2L 4C`: `+9.8 ppm / +0.026 K` raw → `-2.8 ppm / -0.016 K` drift-corrected.
     - `NorESM2-LM 4C`: `+28.6 / +0.074 K` raw → `+17.9 / +0.039 K` drift-corrected.
     - `NorESM2-LM 4→2`: `+60.3 / +0.344 K` → `+51.1 / +0.292 K`; `IPSL 4→2`: `+26.7 / +0.232 K` → `+19.6 / +0.175 K`; `MIROC 4→2`: `+30.9 / +0.199 K` → `+20.7 / +0.135 K`. (`GFDL 4C` `+49.0/+0.187 → +46.5/+0.177` and `CESM2 4→2` `+29.4/+0.265 → +27.6/+0.251` shift very little.)
   - **(b) `solution.md` §1 #4 & Table B rounding error:** Reports `ECS=2` feedback amplification as `1.07×` (`4C`) and `1.01×` (`4→2`), whereas `analysis_outputs.json` gives **`1.0829` (`1.08×`)** and **`1.0178` (`1.02×`)**. Update ranges to `1.14×–1.17×` (`2C`), **`1.08×–1.13×`** (`4C`), and **`1.02×–1.10×`** (`4→2`).
   - **(c) `draft_result.json` budget-closure scope:** *"7/9 close `nbp` to `<0.12 PgC/yr`"* omits `MIROC-ES2L up2` (`+0.2688 PgC/yr`, `+67.2 PgC / 250 yr`) and `4dn` (`-0.1497 PgC/yr`, `-32.2 PgC / 215 yr`). Clarify as `<0.08 PgC/yr` across `2C/4C/4→2` (`<=0.15 PgC/yr` in `4dn`; `MIROC up2` `+0.269 PgC/yr`).

### Minor Issues (fix in the same text pass)
3. **`PGC_PER_PPM` text typo:** `solution.md` §5.1 (lines 176, 182) and `analyze_carbon_tipping.py` comment (line 56) write `2.12961` / `2.129612`, whereas the actual computed constant is `2.129450` (0.0076% diff; outputs are already using `2.129450`).
4. **`GFDL-ESM2M` AMOC classification footnote (`solution.md` §4.1):** Classified `resilient_or_recovering` using full-branch `amoc_frac_end = -0.092` (yr 429–458), whereas the displayed matched `4C_270 = -17%` (`-0.174`) sits just below `-15%`. Add a one-line footnote.
5. **`2dn` min CO₂ (`solution.md` §1 #4):** Clarify `238 ppm` (actual min `238.37 ppm` at yr 257; `280.3 ppm` at `t+200`) instead of `240 ppm`.
6. **Optional `Nian et al. (2026)` note:** Solver correctly avoided quoting unopened full text; if desired, cite the publicly indexed PIK announcement/abstract context (permanent AMOC-off at ≥350 ppm) as consistent order-of-magnitude context without claiming PDF access. (No code change required; text-only edits suffice unless solver prefers to embed the `r_u=0.019` sensitivity into `analyze_carbon_tipping.py`.)

---

## 3. Recommended Verdict
**`[verified-fix]`** — Address Blocking Issues #1 and #2 (and Minor #3–#5) in `solution.md` and `draft_result.json` (plus optional `r_u=0.019` note/update in code) and ping `@ver-carbon` for a fast re-check before writing `result.json`.

---

## 4. Re-Check Addendum — `[verified-ok]`

**Re-checked:** Updated `submission/PC-001252/{solution.md, draft_result.json}` (code, bundled data, `analysis_outputs.json`, `summary_tables.csv`, and figures unchanged; byte-exact 0-diff repro stands).

- **Blocking #1 (OOS `2C+2dn → 4C` `r_u = 0` rampup misfit & sensitivity):** Properly disclosed across §1 #2, §4.2, `weakest_step`, and `draft_result.json` (9/9 `r_u = 0.0000`, `rmse4C` values exact, `GISSE2.1-G-CC2` framed as `+43 to +132 PgC` / `+14.6% to +34.4%` / `+14 to +40 ppm` / `+0.05 to +0.15 K` across `r_u ∈ [0, 0.019]`, relative outlier `+84 to +140 PgC` above median / `+194 to +211 PgC` above `GFDL-ESM2M`, `GFDL -168.0 PgC` at `r_u = 0.019`).
- **Blocking #2 (count/rounding/scope typos & drift-correction disclosure):**
  - (a) §1 #3 corrected to `6/9` raw / `5/9` drift-corrected (`MIROC` flips `-23.0 → +13.2`), with `Exp 1` drift-corrected sensitivities accurately listed in §1 #3 and §3.2 (`GFDL 4C +46.5/+0.177`, `NorESM2 4C +17.9/+0.039`, `MIROC 4C -2.8/-0.016`, `NorESM2 4→2 +51.1/+0.292`, `CESM2 4→2 +27.6/+0.251`, `IPSL 4→2 +19.6/+0.175`, `MIROC 4→2 +20.7/+0.135`).
  - (b) §1 #4 and Table B updated to `1.08×` (`4C`, `ECS=2`) and `1.02×` (`4→2`, `ECS=2`), ranges `1.14×–1.17×`, `1.08×–1.13×`, `1.02×–1.10×`.
  - (c) `draft_result.json` budget closure clarified to `<0.08 PgC/yr` in `2C/4C/4→2`, `<=0.15` in `4dn`, `+0.269` in `MIROC up2`.
- **Minor #3–#6:** `PGC_PER_PPM` fixed to `2.129450` in §5.1 (line 56 comment noted), §4.1 `GFDL` full-branch `-0.092` vs `4C_270 = -0.174` footnote added, §1 #4 `2dn` min CO₂ `238 ppm` (yr 257) updated, and `Nian et al. (2026)` kept strictly as unopened announcement context.

**Final Recommended Verdict:** **`[verified-ok]`** — Ready to finalize `submission/PC-001252/result.json` with verdict `partial` (replace `"Re-check pending on text fixes."` in `verification` with `@ver-carbon` sign-off).
