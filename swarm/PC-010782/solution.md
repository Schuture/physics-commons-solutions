# PC-010782 — Reconciling Heinrich Stadial 1 Overturning and Greenland Cooling with Reconstructed Meltwater

**Recommended Verdict:** `partial` (rigorous quantitative diagnostic resolving the `still_open` attribution question across existing published transient simulations and open multi-proxy archives; a *new* transient coupled climate simulation remains infeasible in this environment because `gfortran` is not installed and coupled GCMs exceed the core/wall-time budget).

---

## 1. Executive Summary & Answer to `still_open`

**Open question tested (`files/problems.json`):**
> *Can a transient simulation that starts from a proxy-compatible glacial ocean, and receives only meltwater consistent with independent reconstructions of ice loss and sea-level rise, reproduce both the timing and size of the overturning decline and the Greenland temperature change within the uncertainties of the proxies? If none can, does the mismatch lie in the reconstructed meltwater history or in the models' sensitivity to freshwater?*

**Key quantitative findings:**
1. **0 / 17 PMIP4 LDv1 simulations (9 models)** simultaneously satisfy all four HS1 constraints — even under generous tolerances (`ΔAMOC ≤ −35%`, Greenland `ΔT ∈ [−4.5, +0.5] °C`, AMOC onset `16.8–18.5 ka BP`, and regional North Atlantic cumulative meltwater compatible with `Lambeck et al. 2014` global eustatic sea-level rise: `V_19-17 ≤ 8 m`, `V_17-16 ≤ 12 m`, `V_19-15 ≤ 32 m SLE`). Including `TraCE-21K-II` (`He & Clark 2022`) adds **no** independent HS1 test because its deep AMOC matches `TraCE-21K-I` identically (`max |ΔAMOC| = 0.000000 Sv` over `22.0–15.0 ka BP`; first divergence `>0.01 Sv` at `14.90 ka BP`). Published `CLIMBER-X` runs (`Masoum et al. 2024`, `GLAC1D_full` and `PaleoMist_full`) also fail to weaken AMOC during HS1 (remaining near `~15 Sv` until `>0.24 Sv` total NA FW is exceeded after HS1) while warming NGRIP monotonically across HS1.
2. **Direct answer to `still_open` — *both* fail independently, and in distinct quantifiable ways:**
   - **Meltwater amplitude/budget deficit (dominant driver for the `17.5–15.0 ka` window in balanced multi-run ANOVA; note `19–15 ka` sensitivity below):** In the **balanced 4-model multi-run subset** (`HadCM3B`, `MPI-ESM-CR`, `iLOVECLIM`, `UVic`; `n = 12`, avoiding singleton-model overfitting), mean regional North Atlantic meltwater `F_HS1` (`17.5–15.0 ka`) accounts for **`Shapley R² = 52.4%`** of `ΔAMOC/Ψ_LGM` (`F(1,7) = 13.91, p = 0.0074`) vs. **`24.2%`** for model identity (`F(3,7) = 1.82, p = 0.232`). Replacing `F_HS1` with the broader `19–15 ka` mean `F_19_15` narrows the balanced `n=12` gap (`Shapley F = 41.7%` vs. `M = 29.9%`, `F_fw = 10.18, p = 0.0153`) and flips the unbalanced `n=17` split to **`Shapley F = 30.2%` vs. `M = 61.0%`** (`F_M = 4.30, p = 0.0350`). Across all 17 unbalanced runs using `F_HS1`, forcing and model physics contribute comparably (**`Shapley R² = 42.2%` vs. `50.5%`** for `ΔAMOC%`; `41.8%` vs. `50.3%` for `ΔAMOC` in Sv; `38.3%` vs. `43.5%` for `ΔT_Grn`). Under current ensemble-mean sensitivities, reproducing `−50%` to `−65%` AMOC weakening requires **`F_req = 0.163–0.208 Sv`** (bootstrap 95% CI envelope on the *ensemble-mean regression line*: `[0.128, 0.304] Sv`, specifically `[0.128, 0.233]` at `−50%` and `[0.162, 0.304]` at `−65%` per `summary_metrics.json`; wider single-simulation **Fieller prediction intervals**: **`[0.062, 0.291] Sv`** at `−50%` and **`[0.106, 0.349] Sv`** at `−65%`). The mean-line requirement is **3–5× above** routed `ICE-6G_C` / `GLAC-1D` fluxes (`0.04–0.06 Sv`) and incompatible with `Lambeck et al. (2014)` (`−0.011 Sv` during `18–17 ka`, `+0.080 Sv` during `17–16 ka`). Even at a conservative `−35%` floor, **`F_req = 0.119 Sv`** (mean-line CI `[0.094, 0.170]`; single-sim Fieller PI `[0.015, 0.236]`).
   - **Model freshwater sensitivity, nonlinear threshold, and the Greenland thermal-overturning paradox (proves meltwater *alone* cannot fix the mismatch):**
     - At realistic `0.04–0.07 Sv` meltwater, reaching `−50%` to `−65%` weakening demands **`S_req = 714–1,625 %/Sv`** (even `500–875 %/Sv` for `−35%`), which is **1.3–5.6× steeper** than any strongly forced PMIP4 LDv1 simulation (`230–536 %/Sv`, median `329 %/Sv`).
     - Within a *single* model (`HadCM3B`), increasing `F_HS1` from `0.000 → 0.059 Sv` weakens AMOC by `−37.8 Sv/Sv`, whereas `0.059 → 0.164 Sv` triggers **`−123.5 Sv/Sv`** (3.3× steeper). Across the 13 non-TraCE runs, `R²(F_HS1 → ΔAMOC%)` drops from `0.699` to `0.401` (slope drops `−340 → −135 %/Sv`), demonstrating strong **nonlinear threshold amplification** above `~0.10 Sv`.
     - Across models under *matched* TraCE-like forcing (`0.14–0.21 Sv`), `ΔAMOC` varies **`2.1×`** (`−8.9` to `−18.8 Sv`, SD `4.08 Sv`) and `ΔT_Grn` varies **`4.2×`** (`−2.0` to `−8.3 °C`, SD `3.21 °C`); at nearly identical `~0.17–0.18 Sv`, `UVic_longhosing` weakens AMOC by only `−30.5%` vs. `LOVECLIM`'s `−73.2%` (`2.4×` divergence).
     - **Greenland thermal-overturning paradox:** Across the ensemble, achieving `−65%` AMOC weakening predicts **`ΔT_Grn = −4.83 °C` (95% CI `[−8.40, −2.10] °C`)**, and in the two modern coupled GCMs with strong LGM baselines (`HadCM3_TraCE`: `24.4 Sv`; `iTraCE`: `24.0 Sv`), it yields **`−7.71 °C` and `−8.27 °C`** (min `−9.77 / −9.45 °C`) — **3–6× colder** than both `Kindler et al. (2014)` NGRIP (`−1.30 °C` mean, `−1.00 [−1.36, −0.31] °C` age-MC; systematic `±3 °C` calibration band extends to `−4.3 °C`) and `Buizert et al. (2018)` (`−0.53 °C` NGRIP, `−1.26 °C` 4-core mean, `−1.45 °C` Snoll Fig. 2 curve). Only the weak-LGM-AMOC `TraCE-21ka` (`12.7 Sv`) and low-sensitivity `LOVECLIM` (`+0.12 °C/Sv`) stay near the Greenland temperature band — while violating the `Lambeck 2014` meltwater budget!
   - **Centennial structure & pacing mismatch:** Steady `TraCE-like` hosing locks AMOC nearly flat (`+0.00` to `+0.43 Sv` rebound across `16.5–15.8` and `15.6–15.1 ka`), failing to capture the two centennial re-intensifications documented in `Jena et al. (2026, PMC13381650)` (`GeoB16206-1` B–P ventilation age rising from `0.383 kyr` at LGM to `0.830 kyr` at `17.8–16.5 ka`, then dropping back to `0.602 kyr` [`16.5–15.8 ka`] and as low as `0.240 kyr` [`~15.4 ka`]).

---

## 2. Data Provenance, Downloadability Audit & Brutal Honesty Log

### 2.1 Successfully retrieved open datasets (verified HTTP 200)

| Dataset | Source / DOI | Access path & size | Role in analysis |
|---|---|---|---|
| **Snoll et al. (2024) PMIP4 LDv1** | `10.5194/cp-20-789-2024` | XML (257 KB), PDF (12 MB), Supp PDF (5.5 MB), lossless Figs. 1–2 PNG (`2067×2309`, `2067×1302`), GitHub `ee19b2s/pmip4_ldv1_analysis_snoll-` | 17 transient simulations / 9 models (note: Leeds README counts 16 because `LOVECLIM` is archived separately at UNSW) |
| **He & Clark (2022) TraCE-21K-I & II** | `10.17605/OSF.IO/NUQ2K` | OSF direct downloads (25–37 KB NetCDFs × 7) + `ccrlab21.aos.wisc.edu/~fenghe/pub/timeseries/ts.pl` CSVs | Ground-truth digitization QA, `TraCE-I` vs `II` branch check, `MOC.atlmocmax` vs deep AMOC metric audit |
| **Kindler et al. (2014) NGRIP δ¹⁵N T** | `noaa-icecore-24371` (`cp-10-887-2014`) | `ncei.noaa.gov/.../ngrip2014temp.txt` (197 KB) | Primary Greenland temperature constraint (`±3 °C` calibration uncertainty) |
| **Buizert et al. (2018) Greenland seasonal T** | `study/23430` (`10.1002/2017GL075601`) | `ncei.noaa.gov/.../buizert2018cores.txt` (NEEM/NGRIP/GISP2/Dye-3/EGRIP) | Independent Greenland reconstruction cross-check (exact proxy plotted in Snoll Fig. 2) |
| **McManus et al. (2004) GGC5 ²³¹Pa/²³⁰Th** | `study/6406` (`10.1038/nature02494`) | `ncei.noaa.gov/.../o326-gc5-tab.txt` (11 KB) | Bermuda Rise (4,550 m) overturning constraint |
| **Ng et al. (2018) Atlantic ²³¹Pa/²³⁰Th comp.** | `10.1594/PANGAEA.890941` (`s41467-018-05312-3`) | PANGAEA textfile (5.4 KB; 463-pt composite) | Western Atlantic AMOC proxy + exact digitization QA (`r = 1.0000`) |
| **Jena et al. (2026) GeoB16206-1 B–P age** | `10.1594/PANGAEA.993832` (`PMC13381650`, `s41467-026-73364-x`) | PANGAEA textfile (11 KB; 43 levels in summary table, outliers marked `#`) | Mid-depth (1,367 m) ventilation age & centennial re-intensification test |
| **Endres et al. (2026) Glas speleothem** | `cp-22-797-2026` + `10.3929/ethz-b-000726747` | Copernicus XML (385 KB, Table 1 verbatim w/ BChron 95% CIs) + ETH `SISAL_workbook_v15_Glass_LaVallina.xlsx` (749 KB) | High-precision Iberian/NA freshening & cooling chronology |
| **Lambeck et al. (2014) global ESL curve** | `10.1073/pnas.1411762111` | GitLab `uva_ibed_piac/tabs` `data-raw/Lambeck.csv` (36 rows; cols `year_before_after_present, sea_level_m, source, publication_id`; 1,000-yr bins 0–35 ka; verified exact match to `proxy_lambeck2014_esl.csv`) | Independent far-field GIA eustatic sea-level meltwater budget bound |
| **Masoum et al. (2024) CLIMBER-X** | `10.1029/2023GL107310` | AWI eprint PDF (2.6 MB, pp. 3–8 read directly) | `GLAC1D_full` vs `PaleoMist_full` cross-check |
| **Mikolajewicz et al. (2025) coupled ice-climate** | `10.5194/cp-21-719-2025` | Copernicus XML (299 KB, Sec. 4.1.1 read directly) | Interactive HE-like surge magnitudes (`~8 m SLE / 450 yr`) |
| **Ivanovic et al. (2018) HadCM3 routed** | `10.1029/2017PA003308` | SHURA PDF (6.2 MB, text extracted) | `HadCM3_routed` baseline context (`~16.5 Sv`, `Fov ~0.4 Sv` monostable) |

### 2.2 What did NOT work / could NOT be accessed (documented honestly)

- **Leeds PMIP4 LDv1 archive (`10.5518/1398`, `archive.researchdata.leeds.ac.uk/1245/`):** `README.txt` (4,136 B) returned HTTP 200 in 3.3 s, and `FAMOUS.zip` returned headers (`Content-Length: 3,241,977,263 B`, `Accept-Ranges: bytes`). However, HTTP `HEAD` probes timed out across zips, `Range` requests (`0-2097151` and `-65536`) returned 0 bytes after 20–35 s, and sustained `GET` returned 0 bytes in 12 s. Bulk raw NetCDF downloads (~50–80 GB across 31 zips) were therefore infeasible. Instead, we digitized the exact lossless matplotlib PNGs (`cp-20-789-2024-f01.png`, `f02.png`, 300–350 ppi) published by Snoll et al. (2024) and audited them against raw open ground-truth datasets (Section 3).
- **`zenodo.org`:** Returns HTTP 403 anti-bot page from this IP (`10877424`, `19716979`); alternative mirrors (GitHub `ee19b2s/pmip4_ldv1_analysis_snoll-`, PANGAEA `993832`) were used instead.
- **`s41467-026-75199-y` (Sun et al. 2026, Nature Comms):** HTTP 503 on `nature.com`. Referenced *only* via `files/problems.json`'s settled finding (`0.1 Sv × 400 yr` Northeast Pacific forcing weakens AMOC by `1.8 Sv`) and metadata from web search; body was **not** opened or quoted.
- **`pmip4.lsce.ipsl.fr`:** Connection failed (curl exit 7 / HTTP 000). Global ice-volume loss curves for `ICE-6G_C` and `GLAC-1D` were therefore extracted from Snoll et al. (2024) Fig. 1a.
- **WDCC DKRZ (`PMMXMCRTD*`):** Requires user registration/login.
- **Böhm et al. (2015, ODP 1063 Pa/Th, `study/17929`):** NOAA API timed out/returned empty file list; `nature.com` body not accessed.
- **UNSW `iLOVECLIM` (`10.26190/unsworks/25467`):** Landing page HTTP 200, no direct file bitstream scraped.
- **PaleoMIST 1.0 (`hs.pangaea.de/.../Gowan_ice_reconstruction.zip`):** 3.71 GB archive; not downloaded.
- **New `CLIMBER-X` / coupled GCM run:** Host has no `gfortran` preinstalled; running a new multi-millennial coupled simulation exceeds scope.

---

## 3. Digitization Calibration & Ground-Truth Audit

All 17 PMIP4 LDv1 simulations were extracted from Snoll et al. (2024) lossless RGB PNGs (`snoll_f01.png`, 4.72 yr/px; `snoll_f02.png`, 7.48 yr/px) with linear spine/tick calibration (max tick fit error: `≤0.0025 ka`, `≤0.013 °C`, `≤0.023 Sv`, `≤0.0002 Sv FW`), strict RGB/HSV gating, legend-box masking, and visual QA overlay inspection:

| Ground-truth check | RMS error | Bias | Pearson `r` | `n` |
|---|---|---|---|---|
| `Ng 2018` raw PANGAEA `890941` (9-pt avg) vs. Fig. 2 panels `e–h` | `0.0001 Pa/Th` (max `0.0006`) | — | **`1.0000`** | 117 |
| `TraCE-21K-I` raw OSF `Fig2.AMOC` (100-yr avg) vs. Fig. 2g | **`0.057 Sv`** | `−0.015 Sv` | **`0.9999`** | 117 |
| `TraCE-21K-I` raw OSF `Fig2.Grn` stack vs. Fig. 2c (box vs. core stack) | `0.254 °C` | — | **`0.9963`** | 117 |
| `Buizert 2018` cross-panel consistency (panel `a` vs `b, c, d`) | `0.124–0.143 °C` | — | `0.9943–0.9956` | 117 |
| Hampel single-pixel filter check (`HadCM3_routed`: 2 SAT, 3 AMOC pts) | `Δ(R²) = 0.000` (`0.699` vs `0.699`) | slope `−339.6` vs `−339.5 %/Sv` | — | 17 |

**AMOC metric-definition caveat (`TraCE-21K-II`, `fig4_trace_metrics_and_qa.png`):** Comparing OSF `Fig2.AMOC` (deep AMOC cell) against `ccrlab21` `MOC.atlmocmax` (maximum across *all* latitudes, including the shallow subtropical wind-driven cell) yields nearly identical absolute decline (`−8.97 Sv` vs `−8.18 Sv`) but shifts LGM baseline (`12.72 Sv` vs `18.10 Sv`) and fractional drop (`−70.5%` vs `−45.2%`). This reinforces testing *both* `ΔAMOC` (Sv) and `ΔAMOC/Ψ_LGM` (%) and using a conservative `−35%` floor alongside linear/residence-time `²³¹Pa/²³⁰Th` inversions.

---

## 4. Multi-Proxy Constraints & Uncertainties

| Constraint | Proxy / Dataset | LGM baseline | HS1 value / change | Timing / key notes |
|---|---|---|---|---|
| **AMOC decline (deep)** | `Ng et al. (2018)` Pa/Th (`890941`) | `0.0701 ± 0.0060` (`21–19.5 ka`, Hol `0.0522`) | `0.0838` (`18–14.7 ka`); `0.0887` (`16.5–15 ka`) | Linear `(0.093−r)`: **`−70.2%`** (`17.5–15`), **`−81.3%`** (`16.5–15`); res-time model `0.093/(1+αΨ)`: **`−75.7%`** (`7.3→1.8 Sv`); age-MC (`±250 yr`, 2,000 draws): **`−67.5% [56.5%, 72.5%]`** |
| **AMOC decline (deep)** | `McManus et al. (2004)` GGC5 (`o326-gc5`) | `0.0670 ± 0.0035` (`21–18.5 ka`, Hol `0.0554`) | `0.0837` (`17.5–15 ka`); `0.0863` (`16.5–15 ka`) | Linear: **`−64.4%`** (`17.5–15`), **`−74.0%`** (`16.5–15`); res-time: **`−71.5%`** (`10.0→2.8 Sv`). Abyssal (4,550 m) caveat: shoaling could yield smaller `500–3500 m` max drop → we also test `−35%` and `−50%`. |
| **Mid-depth ventilation & centennial pulses** | `Jena et al. (2026)` GeoB16206-1 B–P (`993832`, 1,367 m) | `0.383 kyr` (`22.5–18.5 ka`, Hol `0.382 kyr`) | `0.830 kyr` (`17.8–16.5 ka`) → `0.602 kyr` (`16.5–15.8 ka`, min `0.450`) → min `0.240 kyr` (`~15.4 ka`) | Returns to `0.430 kyr` in BA (`14.8–13.5 ka`). Shows well-ventilated mid-depth LGM + two centennial HS1 re-intensifications. |
| **Greenland T** | `Kindler et al. (2014)` NGRIP δ¹⁵N | `−44.14 °C` (`20–19.5 ka`); `−44.72 °C` (`21–19.5 ka`) | `−45.44 °C` (`17.5–15 ka`, **`ΔT = −1.30 °C`**); `16.5–14.8`: **`−2.12 °C`**; min **`−3.76 °C`** | Uses `ageGICC05` (b2k) directly (`−1.296 °C`); `−50 yr` shift to BP gives **`−1.25 °C`**; `age-ss09sea06bm` gives **`−0.22 °C`**. Age-MC (`±150 yr`): **`−1.00 [−1.36, −0.31] °C`**. Systematic calibration uncertainty **`±3 °C`**. BA jump `+8.05 °C`. |
| **Greenland T** | `Buizert et al. (2018)` | NGRIP `−49.70 °C`; 4-core `−45.25 °C` | NGRIP **`−0.53 °C`** (min `−2.06 °C`); 4-core **`−1.26 °C`** | Snoll Fig. 2 black curve (`17.5–15` vs `20 ka`): **`−1.45 °C`**. BA jump `+11.7 °C` (NGRIP). |
| **Iberian/NA timing** | `Endres et al. (2026)` Glas Table 1 (BChron 95% CI) | `23.4k S`: `23.44 (23.33–24.05)` | Freshening: **`17.84 (17.82–18.03)`**, `16.44 (16.14–16.55)`, `16.07 (15.90–16.38)`, `15.27 (15.14–15.36)` ka; Cooling: **`17.03 (17.00–17.39)`** ka | End of HS1: re-salinization `14.68 (14.54–14.81)`, warming `14.62 (14.53–14.76)` ka. |
| **Global meltwater budget** | `Lambeck et al. (2014)` ESL (1,000-yr bins) | `21 ka = −134 m`, `19 ka = −126 m`, `18 ka = −122 m` | `17 ka = −123 m`, `16 ka = −116 m`, `15 ka = −100 m` | **`19→17 ka`: `+3 m` (`0.017 Sv`); `18→17 ka`: `−1 m` (`−0.011 Sv`); `17→16 ka`: `+7 m` (`0.080 Sv`); `16→15 ka`: `+16 m` (`0.184 Sv`); `19→15 ka`: `+26 m` (`0.075 Sv`)**. |
| **Ice-sheet volume loss** | Snoll Fig. 1a (`ICE-6G_C`, `GLAC-1D`; `ρ_i/ρ_w=0.917`) | `21 ka`: `45.11` / `41.63 ×10⁶ km³` | `15 ka`: `38.07` / `31.63 ×10⁶ km³` | `ICE-6G_C`: `19→17` `5.3 m` (`0.031 Sv`), `17→15` `9.2 m` (`0.053 Sv`); `GLAC-1D`: `19→17` `6.0 m` (`0.035 Sv`), `17→15` `12.7 m` (`0.073 Sv`). |

*(Note: `Lambeck 2014` resolves 1,000-yr steps, so a sub-millennial surge could exceed the millennial mean temporarily, e.g., a 450-yr 5-m pulse averages `0.057 Sv` over 1 kyr — still far below `TraCE-21ka`'s `14.4 m` over `19–17 ka` and `43.2 m` over `19–15 ka`.)*

---

## 5. Simultaneous Scorecard (All 17 PMIP4 LDv1 Simulations)

Baseline: `20.0–19.5 ka BP`; HS1 window: `17.5–15.0 ka BP`. `F_HS1` = effective regional NA freshwater flux (`0` for globally diluted uniform runs). Pass criteria (loose): `ΔAMOC% ≤ −35%`, `ΔT_Grn ∈ [−4.5, +0.5] °C`, `t_onset ∈ [16.8, 18.5] ka`, `V_19-17 ≤ 8 m` & `V_17-16 ≤ 12 m` & `V_19-15 ≤ 32 m SLE`.

| Simulation | Class | `Ψ_LGM` (Sv) | `ΔAMOC` (Sv, %) | `ΔT_Grn` (min, °C) | `F_HS1` (pk, Sv) | `V_19-17` / `V_19-15` (m SLE) | `t_on` (ka) | `S` (%/Sv) | Pass (A/T/t/M) |
|---|---|---|---|---|---|---|---|---|---|
| `HadCM3_uniform` | uniform | 23.84 | +0.38 (+1.6%) | +0.46 (−1.74) | 0.00 (0.00) | 0.0 / 0.0 | — | — | F / T / F / T |
| `MPI_global_ice6gc` | uniform | 21.32 | −0.12 (−0.6%) | +1.30 (−0.02) | 0.00 (0.00) | 0.0 / 0.0 | — | — | F / F / F / T |
| `iLOVE_uniform_ice6gc` | uniform | 21.54 | −1.05 (−4.9%) | +2.03 (−0.59) | 0.00 (0.00) | 0.0 / 0.0 | — | — | F / F / F / T |
| `iLOVE_uniform_glac` | uniform | 21.31 | −1.71 (−8.0%) | +1.70 (−0.64) | 0.00 (0.00) | 0.0 / 0.0 | 15.25 | — | F / F / F / T |
| `HadCM3_routed` | routed | 23.41 | −1.86 (−8.0%) | +0.72 (−1.10) | 0.06 (0.09) | 7.4 / 18.5 | 18.20 | 254† | F / F / T / T |
| `MPI_routed_ice6gc` | routed | 21.99 | −0.58 (−2.6%) | +0.83 (−0.42) | 0.06 (0.10) | 6.3 / 18.3 | 15.45 | 66 | F / F / F / T |
| `MPI_routed_glac` | routed | 17.22 | +2.23 (+12.9%) | +4.92 (−2.55) | 0.06 (0.17) | 6.1 / 19.2 | 18.20 | — | F / F / T / T |
| `iLOVE_routed_ice6gc` | routed | 20.84 | −1.36 (−6.5%) | +2.34 (+0.03) | 0.05 (0.09) | 5.9 / 15.7 | 15.95 | — | F / F / F / T |
| `iLOVE_routed_glac` | routed | 19.92 | −3.23 (−16.2%) | +1.54 (−0.64) | 0.06 (0.12) | 4.4 / 16.6 | 18.25 | — | F / F / T / T |
| `HadCM3_TraCE` | TraCE | 24.43 | −14.82 (−60.6%) | **−7.71** (−9.77) | 0.16 (0.21) | **14.4 / 43.2** | 18.10 | 369 | T / F / T / F |
| `TraCE-21ka` | TraCE | **12.69** | −8.94 (−70.5%) | −3.00 (−4.30) | 0.16 (0.21) | **14.4 / 43.2** | 18.00 | 429 | T / T / T / F |
| `iTraCE` | TraCE | 24.02 | −14.76 (−61.5%) | **−8.27** (−9.45) | 0.21 (0.22) | **18.8 / 57.1** | 18.45 | 289 | T / F / T / F |
| `LOVECLIM` | TraCE | 25.75 | −18.84 (−73.2%) | −1.98 (−3.98) | 0.14 (0.17) | 0.2 / **29.9*** | 17.00 | 536 | T / T / T / F |
| `FAMOUS` | bespoke | 18.01 | −0.33 (−1.8%) | +2.31 (−1.56) | 0.05 (0.10) | **9.8** / 19.0 | 17.85 | — | F / F / T / F |
| `MIROC` | bespoke | **6.42** | −0.69 (−10.7%) | +1.79 (−0.15) | 0.04 (0.05) | 5.6 / 13.3 | — | — | F / F / F / T |
| `UVic_shorthosing` | bespoke | 23.48 | −2.19 (−9.4%) | −0.59 (−1.54) | 0.07 (0.18) | **30.8 / 38.6** | 18.90 | 356† | F / T / F / F |
| `UVic_longhosing` | bespoke | 23.47 | −7.17 (−30.5%) | −1.59 (−1.73) | 0.18 (0.18) | **31.0 / 61.8** | 18.90 | 230 | F / T / F / F |

*(`*` `LOVECLIM` releases `29.9 m SLE` abruptly starting `17.0 ka`, violating `V_17-16 ≤ 12 m` vs `Lambeck` `+7 m`, and misses `Endres 2026`'s `17.84 ka` freshening & `Ng 2018`'s 18–17 ka decline. `†` Computed from `s_amoc_win / Ψ_LGM` where `ΔF_HS1 ≥ 0.02 Sv`; note **`UVic_shorthosing` window smearing:** hosing ends at `16.0 ka`, so over its active hosing interval `18.9–17.0 ka` AMOC drops `−6.63 Sv (−28.2%)` at `0.177 Sv` before rebounding to `22.83 Sv` over `16.0–15.0 ka`, causing `17.5–15.0 ka` to average hosing and recovery [`F_HS1 = 0.071 Sv`, `ΔAMOC = −9.4%`]. See full table in [pmip4_hs1_scorecard.csv](file://data/pmip4_hs1_scorecard.csv).)*

**Total joint pass:** **`0 / 17` (loose)**, **`0 / 17` (strict)**.

---

## 6. Factorial Isolation & Variance Decomposition

### 6.1 Matched-model (meltwater) vs. matched-forcing (model physics)

- **Within-model pairs (`factorial_within_model.csv`):**
  - `HadCM3B`: `routed − uniform` (`ΔF = +0.059 Sv`) → `−2.24 Sv` (`−9.5%`, `−37.8 Sv/Sv`), `ΔΔSAT = +0.26 °C`. `TraCE − routed` (`ΔF = +0.105 Sv`) → **`−12.95 Sv` (`−52.7%`, `−123.5 Sv/Sv`)**, `ΔΔSAT = −8.43 °C`.
  - `MPI-ESM-CR`: `routed_ice6gc − global` (`+0.063 Sv`) → `−0.46 Sv` (`−2.1%`, `−7.4 Sv/Sv`). `routed_glac − routed_ice6gc` (`−0.004 Sv`) → `+2.81 Sv` (`+15.6%`), `ΔΔSAT = +4.09 °C` (illustrates sensitivity to *timing/routing* and internal/CO₂ interplay!).
  - `iLOVECLIM`: `routed_ice6gc − uniform` (`+0.050 Sv`) → `−0.31 Sv` (`−1.7%`, `−6.3 Sv/Sv`); `routed_glac − uniform` (`+0.057 Sv`) → `−1.51 Sv` (`−8.2%`, `−26.6 Sv/Sv`).
  - `UVic`: `longhosing − shorthosing` (`+0.106 Sv`) → `−4.98 Sv` (`−21.2%`, `−47.0 Sv/Sv`), `ΔΔSAT = −1.00 °C`.
- **Within-forcing spreads (holding forcing class fixed):**
  - `TraCE-like` (`n = 4`): `Ψ_LGM = [12.7, 25.8] Sv`, `ΔAMOC = [−18.8, −8.9] Sv` (SD `4.08 Sv`, `2.1×`), `ΔAMOC% = [−73%, −61%]`, `ΔT_Grn = [−8.3, −2.0] °C` (SD `3.21 °C`, `4.2×`).
  - `Routed GLAC-1D` (`n = 2`): `ΔAMOC = [−3.2, +2.2] Sv` (SD `3.86 Sv`), `ΔT_Grn = [+1.5, +4.9] °C`.
  - `Routed ICE-6G_C` (`n = 3`): `ΔAMOC = [−1.9, −0.6] Sv` (SD `0.65 Sv`), `ΔT_Grn = [+0.7, +2.3] °C`.
  - `Uniform ICE-6G_C` (`n = 3`): `ΔAMOC = [−1.0, +0.4] Sv` (SD `0.73 Sv`), `ΔT_Grn = [+0.5, +2.0] °C`.

### 6.2 Variance decomposition (`Shapley–Owen R²`, unbalanced vs. balanced)

| Subset & Metric | `R²(F_HS1)` | `R²(model)` | `R²(F+M)` (adj) | `Shapley F` | `Shapley M` | `F_fw` (`p`) | `F_model` (`p`) |
|---|---|---|---|---|---|---|---|
| All `n=17`, `ΔAMOC` (Sv) | `0.667` | `0.752` | `0.922` (`0.821`) | `41.8%` | `50.3%` | — | `2.83` (`0.094`) |
| All `n=17`, `ΔAMOC` (%) | `0.699` | `0.782` | `0.927` (`0.833`) | `42.2%` | `50.5%` | — | `2.73` (`0.102`) |
| All `n=17`, `ΔT_Grn` (°C) | `0.655` | `0.707` | `0.818` (`0.585`) | `38.3%` | `43.5%` | — | `0.79` (`0.629`) |
| **Multi-run `n=12`, `ΔAMOC` (Sv)** | `0.613` | `0.293` | `0.776` (`0.648`) | **`54.8%`** | `22.8%` | **`15.10` (`0.0060`)** | `1.70` (`0.253`) |
| **Multi-run `n=12`, `ΔAMOC` (%)** | `0.585` | `0.303` | `0.767` (`0.634`) | **`52.4%`** | `24.2%` | **`13.91` (`0.0074`)** | `1.82` (`0.232`) |
| **Multi-run `n=12`, `ΔT_Grn` (°C)** | `0.457` | `0.440` | `0.654` (`0.456`) | `33.5%` | `31.8%` | `4.32` (`0.076`) | `1.32` (`0.341`) |
| `F_19_15` sens., All `n=17`, `ΔAMOC` (%) | `0.474` | `0.782` | `0.911` (`0.797`) | `30.2%` | **`61.0%`** | `10.18` (`0.0153`) | **`4.30` (`0.0350`)** |
| `F_19_15` sens., Multi `n=12`, `ΔAMOC` (%) | `0.421` | `0.303` | `0.716` (`0.554`) | **`41.7%`** | `29.9%` | `10.18` (`0.0153`) | `2.43` (`0.151`) |

*(Note: `F_fw` is identical between `n=17` and `n=12` for the same forcing predictor because the 5 singleton models consume 0 residual df. `Ψ_LGM` alone has tiny linear `R² = 0.019` for `ΔAMOC%` and `0.117` for `ΔAMOC` Sv — refining Snoll et al. 2024's qualitative emphasis: LGM baseline AMOC governs **thermal coupling** and **regime/bistability**, not a linear main effect across the full ensemble! Leave-one-model-out `R²(F_HS1 → ΔAMOC%)` ranges `[0.649, 0.763]`. Also note that substituting `19–15 ka` forcing `F_19_15` reverses the `n=17` ranking to model-dominated [`61.0%` vs `30.2%`] because `LOVECLIM` and `UVic_shorthosing` differ sharply in pre-17 ka timing; hence "forcing dominates" applies strictly to the `17.5–15.0 ka` multi-run subset.)*

### 6.3 Counterfactual test & robustness matrix

| Target `ΔAMOC%` | `F_req` (Sv) | Mean-line CI (boot / Fieller) | Single-sim Fieller PI | Implied `ΔT_Grn` (°C) [95% CI] | `S_req` (`0.04` / `0.07 Sv`) |
|---|---|---|---|---|---|
| `−35%` (floor) | `0.119` | `[0.094, 0.170]` / `[0.095, 0.157]` | `[0.015, 0.236]` | `−1.69 [−3.46, −0.27]` | `875` / `500 %/Sv` |
| `−50%` | `0.163` | `[0.128, 0.233]` / `[0.132, 0.221]` | `[0.062, 0.291]` | `−3.26 [−5.97, −1.16]` | `1,250` / `714 %/Sv` |
| `−65%` (Pa/Th) | `0.208` | `[0.162, 0.304]` / `[0.167, 0.287]` | `[0.106, 0.349]` | `−4.83 [−8.40, −2.10]` | `1,625` / `929 %/Sv` |
| `−75%` (Ng comp.) | `0.237` | `[0.181, 0.336]` / `[0.190, 0.333]` | `[0.133, 0.389]` | `−5.88 [−10.01, −2.66]` | `1,875` / `1,071 %/Sv` |

**Robustness (`sensitivity_matrix.csv`):** Across wide LGM (`21–19.5`), peak HS1 (`16.5–15`), full HS1 (`18–15`), lags `0 / 200 / 400 / 500 yr`, rolling smooths `150 / 250 / 550 yr`, and peak-to-min metrics, `R²(F_HS1 → ΔAMOC%)` stays **`0.599–0.699`**, `Shapley_F = 0.379–0.427`, `Shapley_M = 0.505–0.562`, and **`pass = 0/17` in every single case**.

---

## 7. Context from Post-2024 Studies & Remaining Open Questions

1. **Interactive ice-sheet surges (`Mikolajewicz et al. 2025`, `cp-21-719-2025`):** In coupled `D2.1`, Fennoscandian surges at `~18.0` and `~15.14 ka` plus synchronous western/eastern Laurentide surges at `~17.22 ka` (`~8 m SLE` over `450 yr`, i.e., `~0.20 Sv` transient pulse!) drive AMOC down to `3.9 Sv` (`−77%` from `16.8 Sv` LGM median) — showing that **episodic concentrated surges** can weaken AMOC without `43–57 m SLE` cumulative forcing, though timing remains stochastic and Greenland temperature was not quantitatively tested against `Kindler 2014` in `cp-21-719-2025`.
2. **North Pacific preconditioning (`Sun et al. 2026`, `s41467-026-75199-y`, per `problems.json` settled item; full text HTTP 503):** `0.1 Sv × 400 yr` Northeast Pacific meltwater weakens AMOC by `1.8 Sv`, preconditioning HS1 onset. This reduces—but does not eliminate—the `0.06–0.15 Sv` forcing/sensitivity gap.
3. **Unresolved limitations:** (i) No new coupled transient run with explicit Pacific+Arctic+Nordic routing, interactive ice sheets, and sea-level-constrained meltwater (`≤26 m SLE` over `19–15 ka`) was executed here; (ii) `²³¹Pa/²³⁰Th` forward mapping remains uncertain under deep-cell shoaling and glacial opal/scavenging shifts (mitigated via 3 operators + `−35%` floor); (iii) **Greenland box-vs-site representation:** Snoll Fig. 2 averages SAT over `65–82°N, 30–55°W` (including coastal/sea-ice-adjacent grid cells with larger AMOC sensitivity than central-summit ice-sheet interiors), whereas `Kindler (2014)` is point `NGRIP` and `Buizert (2018)` evaluates ice-core sites (4-core mean and NGRIP); (iv) PMIP4 LDv1 lacks `CO₂`- and `ice-sheet`-harmonized factorial design across all 9 models (`FAMOUS`/`TraCE-21ka`/`LOVECLIM` use `ICE-5G` and older GHG chronologies); (v) digitized time series replace bulk Leeds NetCDFs (though ground-truth `r ≥ 0.9999` for AMOC/`Pa/Th`).

---

## 8. Figures & Reproduction

- [fig1_timeseries_vs_proxies.png](file://figures/fig1_timeseries_vs_proxies.png) — 17 PMIP4 LDv1 simulations vs. `Lambeck (2014)`, `Endres (2026)`, `Ng (2018)`, `McManus (2004)`, `Jena (2026)`, `Kindler (2014)`, `Buizert (2018)`.
- [fig2_sensitivity_and_greenland_paradox.png](file://figures/fig2_sensitivity_and_greenland_paradox.png) — `ΔAMOC%` vs. `F_HS1` and the Greenland thermal-overturning paradox.
- [fig3_variance_and_budget.png](file://figures/fig3_variance_and_budget.png) — Shapley–Owen `R²` decomposition and cumulative meltwater volume vs. `Lambeck (2014)`.
- [fig4_trace_metrics_and_qa.png](file://figures/fig4_trace_metrics_and_qa.png) — `TraCE-21K-I` vs. `II`, `MOC.atlmocmax` vs. deep cell, and digitization QA.

**Self-contained reproduction command** (runs in `<1 s`, 1 core, zero network/temp dependencies):
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010782/reproduce_analysis.py
```
