# PC-005196 — Forcing thresholds, collapse floor, and hysteresis of the Antarctic Bottom Water overturning cell in UKESM1.2 TerraFIRMA

**Recommended verdict:** `partial` (rigorous quantitative resolution in **one** CMIP-class coupled ESM with two-way interactive Antarctic ice-sheet meltwater — **UKESM1.2 TerraFIRMA**, `538` NetCDF4 files / `33.18 GB` streamed & hashed, reduced to `29 MB` offline-reproducible data — plus **two** SOFIA multi-model cross-checks, **EC-Earth3** and **CanESM5-1**; multi-model density-space overshoot intercomparison and eddy-resolving shelf-slope dynamics remain open).

---

## 1. Executive Summary & Core Findings

Using the public **UKESM1.2 TerraFIRMA** overshoot ensemble (14 branches, `r1i1p1f1`, including an 800-yr pre-industrial control `esm-piControl`, constant `+8 GtC yr⁻¹` ramp-up `esm-up2p0`, five 312–503 yr zero-emission stabilization branches `gwl2p0`–`gwl6p0`, and six negative-emission ramp-down/re-stabilization branches down to `ΔGMST ≈ −0.9 °C`; `https://gws-access.jasmin.ac.uk/public/ukesm/TerraFIRMA/`), we diagnose the basin-scale **Antarctic Bottom Water (AABW)** lower overturning cell (`Omon/msftyz`, resolved + parameterized GM bolus advection), global surface air temperature (`Amon/tas`), Antarctic river/ice-sheet meltwater (`Omon/friver`), sea-ice thermodynamic brine rejection (`Omon/fsitherm`), seafloor temperature/salinity (`Omon/tob`, `Omon/sob`), and parameterized bolus overturning (`Omon/msftyzmpa`).

1. **Narrow `−2.5` to `−3.0 Sv` collapse floor already committed at `+2.0 °C` simulated warming (`≤ +3.55 °C` fresh-bias-adjusted effective GMST) — before Ross or Filchner–Ronne cavity tipping.**
   - Relative to the 800-yr `esm-piControl` baseline (`T₀ = 13.845 ± 0.147 °C`, `30°S, z ≥ 2 km` AABW = `−10.86 ± 1.63 Sv`, drift `−0.08 Sv/century`; `80–60°S, z ≥ 1.5 km` = `−3.62 ± 1.23 Sv`, drift `+0.04 Sv/century`), **all four well-constrained zero-emission stabilization branches (`gwl2p0`, `gwl3p0`, `gwl4p0`, `gwl6p0`, 420–503 yr each)** relax exponentially with `τ ≈ 65–77 yr` to a **narrow collapsed residual floor at `30°S`**: `A_∞ = −2.54` to `−2.94 Sv` (`−72.9%` to `−76.6%` loss; `gwl5p0` `last100 = −2.61 [−2.67, −2.54] Sv`; note `gwl2p0 last100 = −2.96 [−3.11, −2.83] Sv` lies slightly stronger than `gwl3p0 [−2.69, −2.48]` and `gwl4p0 [−2.80, −2.68]`).
   - Crucially, **`esm-up2p0-gwl2p0` (held flat at `ΔGMST = +1.93 → +2.02 °C` simulated for 501 yr)** collapses to `−2.94 ± 0.06 Sv` (`−72.9%`, `last100 = −2.96 [−3.11, −2.83] Sv`), with `80–60°S` at `−1.05 Sv` (`−71%`), Atlantic AABW (`30°S, z ≥ 2.5 km`) across `gwl2–6` `last10` at `−74.6%` to `−86.8%` (`−0.67 Sv` / `−75.7%` at `gwl2p0` vs `−2.76 Sv`), and Indo-Pacific AABW across `gwl2–6` `last10` at `−68.7%` to `−72.3%` (`−2.69 Sv` / `−69.1%` at `gwl2p0` vs `−8.70 Sv`). Meanwhile **AMOC (`26.5°N`) recovers to `12.78 Sv` (93% of `piControl` `13.67 Sv`)** and the **Deacon cell (`65–40°S`) stays unchanged (`31.40` vs `31.95 Sv`)**.
   - High-latitude sinking (`80–60°S`) collapses **centuries before** either ice-shelf cavity tips: in `esm-up2p0`, `80–60°S` crosses `−2.5 Sv` in **year `1891`** (`ΔGMST = +0.87 °C`, `friver < 60°S = 18.5 mSv`, only **`+7.9 mSv = +0.008 Sv` above `piControl`**), whereas the Ross cavity crosses `−1.9 °C` in **year `1984`** (`+2.88 °C`) and Filchner–Ronne in **year `2092`** (`+5.19 °C`). In `gwl2p0`, Ross does not tip until **year `2292`**, long after `30°S` AABW already reached `−2.77 Sv`.

2. **The residual `−2.5` to `−3.0 Sv` floor at `30°S` is strongly shaped by the parameterized GM bolus cell (with co-location caveat).**
   - Separating `msftyzmpa` (`gnz`) at `30°S, z ≥ 2 km`: `piControl` (`2100–2349`, `250 yr`) bolus = `−0.85 ± 0.13 Sv` (8% of total `−10.86 Sv`), strengthening in magnitude to `end20 = −2.49 / −2.25 / −2.31 Sv` (`last100 = −2.24 / −2.17 / −2.21 Sv`) in `gwl2p0` / `gwl4p0` / `gwl6p0`. If the total and bolus minima were co-located, this would imply a near-total (`~94%+`) shutdown of the resolved Eulerian deep cell (`≈ −10.0 Sv → −0.2` to `−0.6 Sv`). **Caveat:** `extract_stage2_v2.py` stores only `min_{z≥2km}(msftyzmpa)` rather than its full depth profile, and the depth of the total `msftyz` minimum shifts from `3,995 m` (`piControl`) to `4,588–4,788 m` (`gwl2/4/6p0`); if the two minima are not co-located, the residual Eulerian magnitude could be larger (reduction `<94%`). At `50–30°S`, bolus weakens under extreme warming (`−14.59 → −10.49 [gwl4p0] → −8.29 Sv [gwl6p0]`).

3. **Severe hysteresis / path-dependence in `ΔGMST` space (`1.39 °C` onset-to-restart spread; `~2.5 °C` below the `gwl2p0` commitment).**
   - At matched simulated `ΔGMST` (`±0.25 °C` windows, circular moving-block bootstrap `L = 10 yr`, `B = 4000`), `esm-up2p0-gwl4p0-50y-dn2p0` (`−8 GtC yr⁻¹` cooling from `+4.23 °C` peak to `−0.91 °C`) remains collapsed far below the ramp-up curve `esm-up2p0`:
     - `ΔGMST = 0.0 °C`: `−2.76 [−2.86, −2.66]` vs `−9.61 [−9.79, −9.44] Sv` (gap **`+6.85 [+6.64, +7.05] Sv`**).
     - `ΔGMST = +1.0 °C`: `−2.95 [−3.16, −2.77]` vs `−11.59 [−12.11, −11.08] Sv` (gap **`+8.64 [+8.10, +9.19] Sv`**; block-length check `L=5/10/20`: `[+8.10,+9.18]`, `[+8.09,+9.17]`, `[+8.16,+9.13]`).
     - `ΔGMST = −0.5 °C`: `gwl2p0-50y-dn2p0` is `−5.54 [−6.03, −5.09] Sv` (`80–60°S` surging to `−7.61 Sv` end10) vs `gwl4p0-50y-dn2p0` `−2.65 [−2.85, −2.44] Sv`.
   - Under `gwl4p0-50y-dn1p0` (`−4 GtC yr⁻¹` to `+1.57 °C`) and `gwl4p0-50y-dn2p0-gwl2p0` (162-yr hold at `+1.86 → +1.50 °C` after cooling from `+4 °C`), AABW shows **zero recovery** (`30°S` `−2.72` and `−2.99 Sv`; abyssal SO still warming to `1.50` / `1.49 °C` and salinifying to `34.721` / `34.720`).
   - **Important nuance (no overclaiming "permanent irreversibility"):** In `gwl4p0-50y-dn2p0`, **AMOC overshoots to `19.02 Sv` (`+39%`) while `30°S` AABW stays at `−3.28 Sv`**, **yet high-latitude sinking (`80–60°S`) re-initiates right at the end of the run (`2330`: `ΔGMST = −0.52 °C`, crossing `−2.5 Sv`, `2335–2342: −2.88 Sv`)**. Because the `80–60°S → 30°S` propagation lag is **`31–52 yr`** (`r = 0.852` at `31 yr` in `gwl2p0-50y-dn2p0`; `r = 0.805` at `52 yr` in `esm-up2p0`), the run terminates in `2342` before resumed sinking can reach `30°S`.

4. **The apparent `ΔGMST` hysteresis collapses onto a single shelf–abyss density threshold (`Δσ₀ ≈ 0` / `Δσ₂ ≈ +0.09 to +0.11 kg m⁻³`), with circularity & bin-sensitivity checks.**
   - Pooling **all `n = 3,153` simulated years across all 10 forced branches** (separating non-cooling vs `−8 GtC yr⁻¹` cooling trajectories) and referencing Ross shelf bottom density (`lat < −71°S, 160–210°E`) to Southern Ocean abyssal seafloor density (`60–30°S, piControl tob < 1.5 °C`, exact UNESCO EOS-80 verified to `<1e-5` against Fofonoff & Millard 1983):
     - **`ΔGMST`:** matched non-cool/cool `RMS gap = 0.84 Sv`, bin-free sigmoid `R² = 0.381`.
     - **`Δσ₀(Ross shelf − SO abyss)`:** **`RMS gap = 0.24 Sv`**, **`R² = 0.707`**.
     - **`Δσ₂(Ross shelf − SO abyss, 2,000 dbar)`:** **`RMS gap = 0.13 Sv`** (custom bins; 6.5× reduction vs `ΔGMST`), **`R² = 0.712`**.
     - **Circularity & bin-sensitivity nuance (independent check):** `Δσ₀` is *not* merely a proxy for `ΔGMST` or year (`partial r(a80, ds0_rs | ΔGMST, yr) = −0.384`; cool-only `−0.655`, non-cool `−0.464`). Shelf `σ₀` alone carries nearly all `ds0_rs` skill (`s0_rs`: `partial r = −0.383`, sigmoid `R² = 0.696`, 12-quantile `RMS = 0.28 Sv` vs `ds0_rs` `0.26 Sv`). For `ds2_rs`, subtracting abyssal `σ₂` lowers `q12 RMS` (`0.19` vs `0.30 Sv` for `s2_rs`), though `partial r(a80, ds2_rs | ΔGMST, yr)` drops to `−0.125`. Because `RMS_gap` is bin-sensitive (12-quantile: `ds2=0.19` vs `dT=0.37`; 10-quantile: `0.25` vs `0.16`), the **bin-free sigmoid `R²` (`0.707/0.712` vs `0.381`)** is the primary invariant evidence.
     - Note `friver` and `brine` also show small custom-bin `RMS_gap` (`0.14`, `0.25 Sv`) only where both regimes overlap near the collapsed floor, yet poor overall `sigmoid R²` (`0.235`, `0.127`) because in `gwl4p0-50y-dn2p0` both `friver` (`11.3 mSv`) and `brine` (`−562.9 mSv`) return to `piControl` by `2290–2304` — **~30 yr before** `80–60°S` restarts at `2330` — while the cavities remain **`0.359` (Ross cavity) and `0.412 psu` (FRIS cavity)** fresher than `piControl` (broader shelves: **Ross shelf `−0.205 psu`**, **FRIS shelf `−0.267 psu`**; Ross shelf all-time min `−0.334 psu`).
   - At `80–60°S` `−3.0 Sv` crossings across a **`1.57 °C` `ΔGMST` spread** (`+0.95 °C` in `up2p0` yr `1889`, `−0.02 °C` in `2dn2` yr `2087`, `−0.62 °C` in `4dn2` yr `2331`), **`Δσ₂` agrees to `0.007 kg m⁻³`**: **`+0.111`**, **`+0.105`**, and **`+0.104 kg m⁻³`**. At `−2.5 Sv` crossings (`+0.87`, `+0.34`, `−0.52 °C`; **`1.39 °C` onset-to-restart spread**), `Δσ₀ = +0.008, −0.007, −0.018 kg m⁻³` and `Δσ₂ = +0.088, +0.091, +0.097 kg m⁻³`.
   - **Exact EOS-80 decomposition** (relative to `piControl`: `α_rs = 0.0393`, `β_rs = 0.8106 kg m⁻³ psu⁻¹`, `β/α = 20.6`): shelf freshening + warming dominate (`Δσ₀(shelf) = −0.260` to `−0.455 kg m⁻³` across `gwl2–6`), while abyssal warming (`+0.49` to `+1.26 °C`) **outweighs** abyssal salinification (`+0.024` to `+0.054 psu`), slightly *lowering* abyssal `σ₀` by `−0.012` to `−0.044 kg m⁻³` (so abyssal warming mildly *assists* restart, whereas cumulative shelf freshening + warming delays it; thermal-expansion nonlinearity `α(T)` at `ΔT_rs = +3` to `+5 °C` together with cabbeling accounts for the residual between exact and linearized sums).

5. **Multi-model SOFIA cross-check (`EC-Earth3` & `CanESM5-1`, prescribed meltwater):**
   - **EC-Earth3 `antwater` `r2i1p1f1`** (`0.10 Sv` uniform surface meltwater, fixed `piControl` CO₂, 100 yr): `30°S` drops `−6.05 → −3.30 Sv` (`−45.4%`), `50–30°S` drops `−7.84 → −4.63 Sv`, AMOC `19.09 → 16.87 Sv`.
   - **CanESM5-1** (4 SOFIA runs, CO₂ + prescribed meltwater): `hist-antwater-70-05` (`1970–2020`, `−17.0%`), `hist-antwater-92-11` (`1992–2020`, `−10.7%`), `ssp126-ismip6-water` (`0.015 Sv` fixed + SSP1-2.6, `2015–2100`, `−32.4%`), `ssp585-ismip6-water` (`≤0.196 Sv` + SSP5-8.5, `2015–2100`, `−53.9%`).
   - Compared with **EC-Earth3** (`0.10 Sv` pure surface meltwater at fixed CO₂ → `−45%` in 100 yr), **UKESM1.2 `gwl2p0`** achieves **`−73%`** with only **`+0.011 Sv` (`+11 mSv`) Antarctic `friver` anomaly**, alongside a **`61 mSv` drop in sea-ice brine-rejection magnitude (`−545 → −484 mSv`, signed freshwater-equivalent anomaly `+61 mSv`)** — demonstrating that in UKESM1.2, **surface warming + sea-ice brine-rejection loss + interactive shelf freshening act synergistically** far beyond the direct `friver` volume alone.

---

## 2. Relation to Prior Literature

- **Lago & England (2019, *J. Clim.* 32, 6319–6335)** & **Li et al. (2023, *Nature* 615, 841–847)**: demonstrated rapid AABW slowdown/near-collapse under projected meltwater in single ocean–sea-ice models (and Global Tipping Points Report 2023 quoted `1.75–3 °C` uncertain range).
- **Loriani et al. (2025, *ESD* 16, 1611)** (opened XML): restates Antarctic overturning collapse thresholds and reversibility as open.
- **Smith et al. (2026, *ESD* 17, 475–493)** (opened XML `esd-17-475-2026.xml`): describes the UKESM1.2 TerraFIRMA protocol (`Up8`, `ZE-x`, `Dn4-x`) and AIS mass loss/sea level; **`0` hits for `AABW`, `Antarctic Bottom Water`, or `abyssal`**.
- **Naughten et al. (11 Dec 2026, *Nature Climate Change*, `10.1038/s41558-026-02809-4`)** (opened PDF from NORA eprint `540380`): analyzes Ross (`4.1 ± 1.3 °C` eff., bottom `S = 34.31 ± 0.02 psu`) and Filchner–Ronne (`5.5 ± 1.3 °C` eff., `33.87 ± 0.03 psu`) **ice-shelf cavity** tipping and recovery in this same UKESM1.2 ensemble, with a `+1.55 °C` (`0.58–2.41 °C`) fresh-bias offset; does **not** analyze the basin-scale AABW overturning cell (`msftyz`). Our extracted `tob`/`sob` reproduce Naughten's cavity tipping thresholds (`S_cav = 34.22` Ross, `33.62–33.72` FRIS).
- **Swart et al. (2023, *GMD* 16, 7289–7309)** (opened XML `gmd-16-7289-2023.xml`): defines the SOFIA protocol (`antwater = 0.1 Sv`, `ssp126-ismip6-water = 0.015 Sv`, `ssp585-ismip6-water ≤ 0.196 Sv`).
- **Blocked/unread (not quoted beyond metadata/problems.json):** `s41586-025-09349-5` (HTTP 503), `s41586-023-05762-w` (HTTP 503), `10.1029/2025GL121359` (Wiley 403), `10.1029/2026JC024622` (Wiley 403), `10.1029/2026GL122075` (Wiley 403).

**What is new here:** First quantitative diagnosis of the **basin-scale AABW overturning cell (`msftyz` + `msftyzmpa` bolus separation)** across the full UKESM1.2 TerraFIRMA stabilization and overshoot suite — establishing (i) the narrow `−2.5` to `−3.0 Sv` (`−73%` to `−77%`, bolus-shaped with co-location caveat) collapse floor committed already at `+2.0 °C` simulated warming (`≤ +3.55 °C` eff.) before cavity tipping, (ii) the `31–52 yr` `80–60°S → 30°S` propagation lag, (iii) the `+6.85` to `+8.64 Sv` matched-`ΔGMST` hysteresis gap and AMOC–AABW decoupling (`AMOC = 19.0 Sv` vs `AABW = −3.3 Sv`), and (iv) the collapse of all 10 forced branches onto a single shelf–abyss density threshold (`Δσ₂ ≈ +0.09 to +0.11 kg m⁻³`, bin-free `sigmoid R² = 0.712`, custom-bin `RMS gap 0.13 Sv`), cross-checked against SOFIA `EC-Earth3` and `CanESM5-1`.

---

## 3. Data Provenance, Methodology & Quality Controls

- **UKESM1.2 TerraFIRMA (`https://gws-access.jasmin.ac.uk/public/ukesm/TerraFIRMA/`):** `330` Stage 1 files (`10.84 GB`: `msftyz`, `tas`, `soga`, `thetaoga`, `tosga`) and `208` Stage 2 files (`22.34 GB`: `friver`, `fsitherm`, `sob`, `tob`, `msftyzmpa`) were streamed sequentially, SHA-256 hashed (`data/stage1/manifest.json`, `data/stage2/manifest.json`), reduced to annual-mean regional/profile `.npz` files (`29 MB` total in `submission/PC-005196/data/`), and deleted immediately.
- **Overturning conversion:** CMOR `original_name` specifies `SEAWATER_DENSITY = 1026.0 kg m⁻³`; all `msftyz`/`msftyzmpa` values (`kg s⁻¹`) are divided by `1.026 × 10⁹` to obtain `Sv`. `msftyz` includes resolved + parameterized mesoscale advection.
- **Wet-masking & cell area:** `sob` and `tob` encode land/grounded-ice cells as `0.0` (not `1e20`). Stage 2 v2 applies the strict `piControl` wet mask (`sob > 1.0`, `67,639` wet cells, spherical quad area `3.6457 × 10¹⁴ m²` from `vertices_latitude/longitude`); `abyss_so` (`−60°` to `−30°S`, `piControl tob < 1.5 °C`, `12,909` cells) and `abyss_aabw` (`−70°` to `0°`, `< 0.5 °C`, `15,196` cells) isolate the abyssal seafloor.
- **Upstream quality checks:**
  - `tob_Omon_UKESM1-2-LL_esm-up2p0-gwl4p0-50y-dn2p0_r1i1p1f1_gn_221601-224912.nc` had **2 corrupt zlib chunks** (`224910`, `224911`); our month-level fallback salvaged `2,974 / 2,976` clean months (explicitly logged).
  - Naughten et al. (2026) documented an intermittent geometry-revert filesystem bug (0.2% of output); our `friver < 60°S` spike filter (`> 5-yr median + max(10 mSv, 6·MAD)`) flagged 10 spikes across forced runs, changing `r(friver, a80)` from `0.2895` to `0.2902` (`Δr = +0.0006`, negligible).
  - `esm-piControl` `soga` drifts `−0.00131 psu/century` and `thetaoga` drifts `+0.0115 °C/century`; overturning drifts are tiny (`−0.08 Sv/century` at `30°S`, `+0.04 Sv/century` at `80–60°S`, `−0.02 Sv/century` AMOC).
- **EOS-80 validation:** `verify_eos80()` asserts exact agreement to `<1e-5` with Fofonoff & Millard (1983, UNESCO Tech. Paper 44) at `(5,35,0)=27.67547`, `(0,35,0)=28.10633`, `(25,35,0)=23.34306`, `(5,35,10000)=69.48914`, `(25,35,10000)=62.53817`.
- **Note on effective vs simulated GMST:** UKESM1.2 overshoot runs start with a `0.152 psu` mean Ross+FRIS shelf fresh bias (`+1.55 °C` offset, 10–90% range `0.58–2.41 °C`, Naughten et al. 2026). All raw plots/tables use **simulated `ΔGMST`** relative to `esm-piControl` (`T₀ = 13.845 °C`); adding `+1.55 °C` converts to Naughten's effective scale (e.g., `gwl2p0` `+2.0 °C` simulated → `≈ +3.55 °C` eff.; `4dn2` restart `−0.52 °C` simulated → `≈ +1.03 °C` eff.). Note however that this `+1.55 °C` offset was derived by Naughten et al. for combined Ross+FRIS *cavity* tipping, so its exact value for basin-scale AABW collapse is uncertain.
- **Note on `fsitherm` & `SOFIA`:** `fsitherm_aa60_neg` sums *monthly* negative water flux (`< 0`, brine rejection) south of `60°S` before annual averaging, avoiding seasonal cancellation with summer melt (`fsitherm_aa60` net = `+82.8 mSv` due to northward sea-ice export). Environment Canada rate-limited SOFIA after 100 rapid requests (`HTTP 429`), so only `EC-Earth3 antwater r2i1p1f1` (100 yr) and 4 `CanESM5-1` runs were extracted (no separate `CanESM5-1` CMIP6 baseline subtracted — raw SSP/hist trends are reported as multi-model context only).

---

## 4. Key Quantitative Tables

### 4.1 `esm-piControl` Baseline (`2100–2899`, 800 yr; Stage 2: 250–401 yr)
| Diagnostic | Mean | SD | Linear trend (/century) | 100-yr block range |
|---|---:|---:|---:|---|
| `GMST` (`T₀`, °C) | 13.845 | 0.147 | +0.018 | — |
| `AABW 80–60°S, z ≥ 1.5 km` (Sv) | −3.62 | 1.23 | +0.04 | [−3.99, −3.14] |
| `AABW 50–30°S, z ≥ 2.0 km` (Sv) | −12.30 | 1.90 | −0.06 | [−12.89, −11.21] |
| `AABW 30°S, z ≥ 2.0 km` (Sv) | −10.86 | 1.63 | −0.08 | [−11.25, −9.70] |
| `AABW 30°S JJA, z ≥ 2.0 km` (Sv) | −4.15 | 2.08 | −0.10 | [−4.60, −3.11] |
| `Atlantic AABW 30°S, z ≥ 2.5 km` (Sv) | −2.76 | 0.63 | −0.03 | [−2.99, −2.53] |
| `Indo-Pacific AABW 30°S, z ≥ 2.5 km` (Sv) | −8.70 | 1.29 | −0.05 | [−9.05, −7.81] |
| `GM bolus 30°S, z ≥ 2.0 km` (Sv) | −0.85 | 0.13 | — | — |
| `AMOC 26.5°N, z ≥ 0.5 km` (Sv) | 13.67 | 0.93 | −0.02 | [13.28, 13.98] |
| `Deacon cell 65–40°S` (Sv) | 31.95 | 1.96 | +0.03 | [31.73, 32.26] |
| `friver <60°S` (mSv) | 10.66 | 3.67 | — | — |
| `Brine fsitherm⁻ <60°S` (mSv) | −545.06 | 21.36 | — | — |
| `SO abyss` (`60–30°S, tob<1.5°C`) | 0.566 °C / 34.676 | 0.025 / 0.002 | — | — |
| `Ross shelf` / `Ross cavity` / `FRIS cavity` | −0.981 / −2.001 / −2.106 °C | 34.616 / 34.597 / 34.654 | — | — |

### 4.2 Zero-Emission Stabilization Relaxation Fits (`A(t) = A_∞ + ΔA e^{-t/τ}`, `30°S AABW`)
| Branch | Years | `ΔGMST` (°C) | `A_∞ ± SE` (Sv) | Loss vs PI | `τ ± SE` (yr) | `R²` | Last-100-yr [95% CI] |
|---|---|---:|---:|---:|---:|---:|---|
| `gwl2p0` | 1944–2444 (501 yr) | +1.93 → +2.02 | −2.94 ± 0.06 | −72.9% | 68.9 ± 5.5 | 0.590 | −2.96 [−3.11, −2.83] |
| `gwl3p0` | 1992–2411 (420 yr) | +2.98 → +3.71 | −2.54 ± 0.06 | −76.6% | 64.9 ± 8.4 | 0.408 | −2.59 [−2.69, −2.48] |
| `gwl4p0` | 2044–2544 (501 yr) | +3.95 → +5.02 | −2.64 ± 0.05 | −75.7% | 76.6 ± 20.1 | 0.123 | −2.74 [−2.80, −2.68] |
| `gwl5p0` | 2082–2394 (313 yr) | +5.05 → +5.63 | unconstrained* | — | unconstrained* | 0.058 | −2.61 [−2.67, −2.54] |
| `gwl6p0` | 2137–2639 (503 yr) | +6.00 → +7.00 | −2.71 ± 0.04 | −75.0% | 65.3 ± 43.1 | 0.020 | −2.72 [−2.77, −2.66] |

*\*Starts already near collapsed floor (`−2.92 Sv`), so exponential `τ` is poorly identified (`466 ± 1244 yr`).*

### 4.3 Density-Coordinate Collapse Test (`80–60°S` sinking, `n = 3,153` yr, 10 forced branches)
| Predictor | `RMS_gap(non-cool − cool)` (Sv) | Matched weight `w` | Pearson `r` | Spearman `ρ` | Sigmoid `R²` |
|---|---:|---:|---:|---:|---:|
| `ΔGMST` | **0.84** | 348 | +0.360 | +0.226 | **0.381** |
| **`Δσ₀(Ross shelf − SO abyss)`** | **0.24** | 423 | −0.535 | −0.358 | **0.707** |
| **`Δσ₂(Ross shelf − SO abyss, 2000 dbar)`** | **0.13** | 421 | −0.423 | −0.279 | **0.712** |
| `Δσ₀(Ross cavity − SO abyss)` | 0.25 | 406 | −0.561 | −0.389 | 0.708 |
| `Δσ₀(FRIS shelf − SO abyss)` | 0.74 | 456 | −0.358 | −0.149 | 0.578 |
| `S(Ross shelf)` | 0.40 | 463 | −0.315 | −0.127 | 0.678 |
| `friver <60°S` | 0.14 | 395 | +0.290 | +0.224 | 0.235 |
| `fsitherm⁻ <60°S` (brine) | 0.25 | 350 | +0.275 | +0.227 | 0.127 |

### 4.4 Figures
- `figures/fig1_aabw_timelines.png` — `ΔGMST`, `80–60°S`, `30°S`, and `AMOC` timelines across 9 branches vs `piControl ± 1σ`.
- `figures/fig2_hysteresis_gmst_vs_density.png` — Apparent hysteresis vs `ΔGMST` vs universal collapse onto `Δσ₀ ≈ 0`.
- `figures/fig3_streamfunction_profiles.png` — Vertical (`30°S`) and latitude (`z = 3,047 m`) overturning profiles ruling out Deacon-cell/depth-shift artifacts.
- `figures/fig4_mechanisms_and_sofia.png` — `friver`, sea-ice brine rejection, SO abyssal bottom `T`, and SOFIA `EC-Earth3` + `CanESM5-1` comparison.

---

## 5. Limitations & What Remains Open

1. **Single overshoot ESM (`UKESM1.2`, `1°` eORCA ocean, parameterized eddies, `r1i1p1f1` only):** `msftyz` is unavailable for `r2–r4` on JASMIN. Eddy-resolving overflow plumes, shelf–slope troughs, and inter-model structural spread (as in `Song et al. 2025` for cavities) are not captured.
2. **Depth-space (`z*`) rather than density-space (`σ₂`/`σ₄`) overturning:** Although we checked `30°S`, `50–30°S`, `80–60°S`, `Atlantic`/`Indo-Pacific`, `JJA`, `z = 3,047 m` profiles, Deacon cell, and `msftyzmpa` GM bolus, true neutral-density overturning (`σ₂`/`σ₄`) requires 3D `vmo`/`thetao`/`so` (too large for this run).
3. **Incomplete reversal horizon in `gwl4p0-50y-dn2p0`:** The run ends at year `2342` (`ΔGMST = −0.91 °C`), just `12 yr` after `80–60°S` crosses `−2.5 Sv` (`2330`); multi-century extensions at fixed cold forcing are needed to verify whether `30°S` AABW recovers fully or locks into an alternate state, and whether `ΔGMST` thresholds below `+2.0 °C` simulated (`+1.0` to `+1.5 °C`, e.g., `gwl1p5`, absent in public `msftyz`) avoid collapse.
4. **No fresh-meltwater-only branch in UKESM1.2 & no unforced control subtraction in `CanESM5-1`:** Disentangling exact fractional attribution of `ΔT` vs `friver` vs release location (surface vs iceberg vs cavity) across a multi-model ensemble awaits TIPMIP-OCEAN Phase 2 / full SOFIA `antwater` + `antwater-depth` intercomparison.
5. **Single-model fresh bias:** Applying Naughten et al.'s `+1.55 °C` (`0.58–2.41 °C`) Ross+FRIS offset gives an effective collapse commitment `≤ +3.55 °C` and `4dn2` restart `≈ +1.03 °C`, but that offset is approximate for basin-scale AABW.

---

## 6. Reproduction Command

Offline reproduction (1 core, `~18 s`, zero network calls, reads only `submission/PC-005196/data/`; the `Mean of empty slice` RuntimeWarning at `analyze_aabw.py:715–716` comes from the all-NaN bottom level `lev = 5,800 m` and is harmless):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 submission/PC-005196/analyze_aabw.py
```
Streaming extraction provenance scripts (requires JASMIN HTTPS access): `submission/PC-005196/scripts/{extract_stage1.py, extract_stage2_v2.py}` + SHA-256 manifests in `submission/PC-005196/data/stage{1,2}/manifest.json`.
