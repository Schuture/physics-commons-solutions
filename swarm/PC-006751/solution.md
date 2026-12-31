# PC-006751: Equatorial Pacific (ENSO) Variability After AMOC Weakening/Shutdown in Three NAHosMIP CMIP6 Coupled Models

**Verdict:** `partial` (multi-model computational analysis across the 3 NAHosMIP CMIP6 coupled models with open monthly SST on CEDA — among which 1, `HadGEM3-GC31-MM`, sustains an unforced 100-yr weak AMOC state in `u03-r50` — while the remaining 5 NAHosMIP models lack open monthly SST on CEDA, including `CESM2`, `CanESM5`, and `IPSL-CM6A-LR` which also remain weak in some recovery runs per Jackson et al., 2023, and multi-model sign consensus remains unresolved).

---

## 1. Executive Summary & Exact Claim

We analyze monthly sea-surface temperature (`Omon/tos`, or ocean-masked `Amon/ts` cross-checked to `r ≥ 0.99996`), overturning (`Omon/msftyz`), sea-level pressure (`Amon/psl`), 10 m wind speed (`Amon/sfcWind`), zonal wind stress (`Oyr/tauuo` / `Omon/tauuo`), dynamic sea level (`Omon/zos`), precipitation (`Amon/pr`), and equatorial Pacific subsurface temperature (`Oyr/thetao`) from **26.7 GiB (28.7 GB)** of open-access **NAHosMIP** (Jackson et al., 2023, *GMD*) and matching CMIP6 **`piControl`** NetCDF4 archives hosted on CEDA (`data.ceda.ac.uk`, HTTP 200/206 unauthenticated, HDF5 read via `h5py`).

Across the three CMIP6 coupled ocean–atmosphere–sea-ice models with open monthly SST on CEDA — **HadGEM3-GC31-MM** (0.25° ocean, `piControl` 500 yr; **unforced persistent weak AMOC in `u03-r50`, 100 yr**), **HadGEM3-GC31-LL** (1° ocean, `piControl` 500 yr; recovers in `u03-r50`), and **EC-Earth3** (1° ocean, `piControl` 300 yr; recovers in `u03-r50`) — we find a **sharp dichotomy between robust mean-state / seasonal-cycle responses and model-dependent interannual ENSO amplitude**:

1. **Interannual ENSO SST amplitude (about each state's own 12-month climatology, linearly detrended) shows opposite-sign point estimates across the three models under active 0.3 Sv hosing, with statistical significance against each model's own `piControl` internal-variability null qualified by multiple-testing correction (moving-block bootstrap, `L = 36` mo, `B = 4000`, verified insensitive to `L = 24, 48` mo and `raw`/`lin`/`quad`/`1.5–8 yr bandpass` detrending):** Across the 6 active-hosing (`u03-y31_100`) tests (18 primary; 42 total non-`piCtrl` tests), only the **`HadGEM3-GC31-MM`** Niño-3 amplification (`p_null = 9/4000 = 0.00225`) survives Bonferroni (as well as Holm–Bonferroni and Benjamini–Hochberg FDR) correction at `α = 0.05` for the `×6` active-hosing (`0.0135`) and `×18` primary (`0.0405`) families (across all `×42` non-`piCtrl` tests, `0.0945`). The opposite-sign **`EC-Earth3`** weakening is marginal on Niño-3 (`p_null = 0.05275 ≈ 0.053`, 95% MBB CI `[0.76, 0.97]`) and reaches only unadjusted significance on Niño-3.4 (`p_null = 0.0225`, CI `[0.71, 0.95]`), neither surviving multiple-testing adjustment; **`HadGEM3-GC31-MM`** unforced `u03-r50` (`p_null = 0.09225 ≈ 0.092`) and **`HadGEM3-GC31-LL`** (`p_null = 0.248`) are not statistically significant against their `piControl` nulls. Thus, while the three models show no agreement in sign, the inter-model sign divergence should not be treated as unqualifiedly statistically significant:
   - **HadGEM3-GC31-MM (deepest collapse):** **STRENGTHENS.** Under active 0.3 Sv hosing (`u03-hos` y31–100, AMOC `4.97 Sv`, −70% vs `piCtrl` `16.33 Sv`), Niño-3 `σ` increases by **`+22.5%`** (`ratio = 1.225`, 95% MBB CI `[1.07, 1.40]`, `p_null = 0.00225`; Niño-3.4 `1.139 [1.01, 1.29], p_null = 0.073`). Under the **unforced 100-yr sustained weak AMOC state** (`u03-r50` 2100–2199, AMOC `5.87 Sv`, −64% — the only persistently weak-AMOC recovery run among the three analyzed models), Niño-3 `σ` stays elevated by **`+9.8%`** (`ratio = 1.098 [0.98, 1.21], p_null = 0.092`; late 50 yr `r50-y51_100`: `1.129 [0.97, 1.29], p_null = 0.123`; above all 5 non-overlapping 100-yr `piCtrl` blocks `[0.958, 1.060]`), while Niño-3.4 is near control (`1.017 [0.90, 1.12], p_null = 0.783`) and Niño-4 decreases slightly (`0.927`), indicating **eastern-Pacific–weighted amplification** (not statistically significant vs `piControl` null).
   - **HadGEM3-GC31-LL (moderate weakening, recovers):** **Weak/null change.** Active hosing (`u03-hos` y31–100, AMOC `8.61 Sv`, −44% vs `15.40 Sv`) yields Niño-3 `1.078 [0.98, 1.20], p_null = 0.248` (y51–100: `1.114 [1.00, 1.24], p_null = 0.164`) and Niño-3.4 `0.984 [0.89, 1.10], p_null = 0.831`, statistically indistinguishable from 500-yr `piControl` modulation.
   - **EC-Earth3 (recovers in `u03-r50`):** **WEAKENS (point estimate; marginal/unadjusted significance).** Active hosing (`u03-hos` y31–100, SPNA `−4.12°C`) reduces Niño-3 `σ` by **`−13.7%`** (`ratio = 0.863 [0.76, 0.97], p_null = 0.053` [exact `0.05275`], borderline at `α = 0.05`) and Niño-3.4 `σ` by **`−17.8%`** (`ratio = 0.822 [0.71, 0.95], unadjusted p_null = 0.0225`, not surviving Bonferroni/Holm/FDR), both below the entire 300-yr `piControl` 70-yr non-overlapping range (`[0.931, 1.064]` N3; `[0.921, 1.068]` N3.4), before rebounding toward control upon recovery (`r50-y51_100`: `0.966` N3, `0.976` N3.4). Note: during initial spin-down (`u03-y1_30`), EC-Earth3 exhibits a transient high-variance burst (`1.193` N3, `1.276` N3.4), underscoring single-member sampling variability.

2. **Strong eastern-Pacific warm events (sequential gap-bridging `distinct_events`, `min_sep = 9` mo; invariant for `min_sep = 6, 9, 12` mo across all 24 active/recovery/`piCtrl` windows including `MM`/`LL`/`ECE` `piCtrl`, while greedy peak separation yields `19/17/17` in `LL piCtrl` at `min_sep = 6/9/12` mo):**
   - In **HadGEM3-GC31-MM**, distinct `Niño-3 > +2.0°C` events rise from **`2.2 / 100 yr`** (`11/500 yr`; max `3` in any non-overlapping 100-yr `piCtrl` block) to **`7.1 / 100 yr`** (`5/70 yr`, `RR = 3.25`, unadjusted exact binomial `p = 0.038`) in `u03-hos` y31–100 and **`6.0 / 100 yr`** (`6/100 yr`, `RR = 2.73`, unadjusted exact binomial `p = 0.050`) in unforced sustained-weak `u03-r50` (with `DJF > +1.5°C` rising `4.6 → 7.1 / 100 yr`). Crucially, in `MM r50-full`, events exceeding `+2.0 σ_own` stay unchanged (`RR = 1.03, p = 1.000`; skewness `+0.018` vs `−0.018` in `piCtrl`; note `u03-y31_100` skewness is `+0.081`), and `La Niña < −2.0°C` also increases (`4.0 → 5.0 / 100 yr` in `r50-full`, `7.1 / 100 yr` in `u03-y31_100`) — indicating the surge in `> +2.0°C` warm events is driven primarily by **symmetric variance broadening rather than increased positive skewness**. Moreover, `DJF > +2.0°C` in `MM u03-r50` is only `1.0 / 100 yr` (`1/99 yr`) vs `1.2 / 100 yr` (`6/499 yr`) in `piCtrl` (with 3 near-misses at `1.930, 1.967, 1.977°C`) because several peak events shifted out of Dec–Feb into late winter/early spring.
   - In **HadGEM3-GC31-LL**, `Niño-3 > +2.0°C` is unchanged (`2.9–4.5` vs `3.4 / 100 yr`, `p ≥ 0.50`), though moderate `> +1.5°C` rises in `u03-y51_100` (`22.0` vs `11.0 / 100 yr`, unadjusted `p = 0.049`).
   - In **EC-Earth3**, `Niño-3 > +2.0°C` drops from `2.0 / 100 yr` (`6/300 yr`) to `1.4` (`u03-y31_100`; note one near-threshold event peaks at `1.997°C`, flipping `1 → 2/70` [`2.003°C`] if detrending precedes climatology removal) and `0.0 / 100 yr` (`u03-y51_100`), with low baseline counts leaving binomial tests underpowered (`p = 1.000`), and Niño-3 skewness falls from `+0.266` (`piCtrl`) to `−0.009` (`u03-y31_100`).

3. **Robust cross-model signal — boreal-spring cooling collapses the equatorial Pacific seasonal cycle and shifts ENSO phase locking:**
   - Across `u03-y51_100` (and sustained `MM u03-r50`), all three models exhibit subpolar North Atlantic cooling (`−3.5°C` to `−9.5°C`), negative tropical Atlantic dipole `TNA − TSA` (`−0.9°C` to `−3.0°C`), southward Pacific ITCZ shift (`−0.2°` to `−0.6°`), and mean equatorial Pacific cooling (`−0.23°C` to `−0.69°C`).
   - **Niño-3.4 seasonal-cycle peak-to-trough amplitude collapses** in every model — driven by peak monthly cooling in **boreal spring (Mar–Apr)** (`MM`: `−1.28°C` Mar / `−1.26°C` Apr; `LL`: `−0.61°C` Mar / `−0.75°C` Apr; `ECE`: `−0.40°C` Mar / `−0.62°C` Apr) with little change in Aug–Oct (`−0.22°C` to `+0.24°C`):
     - `HadGEM3-GC31-MM`: `1.357°C` (`piCtrl`, 100-yr range `[1.31, 1.40]`) → **`0.548°C`** (`u03-y51_100`, **`−59.6%`**) → **`0.610°C`** (`u03-r50` 100 yr sustained weak, **`−55.1%`**).
     - `HadGEM3-GC31-LL`: `1.596°C` → **`0.953°C`** (`u03-y51_100`, **`−40.3%`**) → `1.333°C` (recovering `r50`).
     - `EC-Earth3`: `1.223°C` → **`0.813°C`** (`u03-y51_100`, **`−33.5%`**) → `1.19°C` (recovered `r50-y51_100`).
   - Accompanying this spring flattening, boreal-spring lag-1 persistence `r(MAM)` on Niño-3 (mean of `M→A, A→M, M→J` calendar-month correlations in `u03-y51_100` vs `piCtrl`) increases in all three models (`MM`: `0.842 → 0.891`; `LL`: `0.777 → 0.830`; `ECE`: `0.785 → 0.816`), and peak monthly Niño-3 variance shifts out of Nov–Dec into **Feb (`MM`), Mar (`ECE`), and May (`LL`)**.

4. **AR(1) growth-rate vs noise-forcing decomposition & feedback mechanisms:**
   - Using the exact identity `σ / σ_ctrl = (σ_ε / σ_ε,ctrl) × √((1 − r₁,ctrl²) / (1 − r₁²))`:
     - In `MM u03-y31_100`, **both** persistence (`r₁: 0.920 → 0.938`, `τ: 11.9 → 15.5 mo`, factor `1.131×`) and innovation noise (`σ_ε: 0.318 → 0.344°C`, factor `1.083×`) amplify Niño-3. In unforced sustained-weak `MM r50-full`, persistence returns near control (`τ = 11.1 mo`, `0.966×`) while **innovation noise stays elevated (`σ_ε = 0.361°C`, `1.137×`)** alongside stronger convective rainfall sensitivity `d(pr_N3)/d(N3)` (`+0.913 → +1.097 mm d⁻¹ °C⁻¹`, `+20%`) despite slightly weaker central-Pacific wind-speed coupling `d(sfcWind_c)/d(N3)` (`−0.409 → −0.324 m s⁻¹ °C⁻¹`).
     - In `LL u03-y51_100`, opposing feedbacks nearly cancel: thermocline sensitivity `d(N3)/d(zos_e)` rises `+12%` (`19.39 → 21.72 °C m⁻¹`), while wind-thermocline coupling `d(zos_e)/d(N3)` drops `−14%` (`0.0365 → 0.0315 m °C⁻¹`) and `d(tauuo_c)/d(N3)` drops `−9%` (`0.0090 → 0.0082 Pa °C⁻¹`).
     - In `ECE u03-y31_100`, **both** persistence (`r₁: 0.893 → 0.878`, `τ: 8.8 → 7.7 mo`, `0.943×`; Niño-3.4 `τ: 17.7 → 13.7 mo`, `0.885×`) and innovation noise (`σ_ε: 0.337 → 0.308°C`, `0.914×`) decline simultaneously, accompanied by a **stronger equatorial Pacific zonal SST gradient** (`Δ(W−E) = +0.12°C` vs `+0.01°C` in `MM` in `u03-y31_100`; in `u03-y51_100`: `3.77 → 3.91°C`, `+0.14°C` vs `+0.03°C` in `MM`), slightly steeper `zos` tilt (`+0.005 m` in `u03-y31_100`, `+0.006 m` in `u03-y51_100`), and weaker `d(zos_e)/d(N3)` (`0.0444 → 0.0416 m °C⁻¹` in `u03-y31_100`, `0.0413` in `u03-y51_100`).

---

## 2. Data Provenance, Inventory & Quality Checks

### 2.1 CEDA Archive Inventory
All 8 NAHosMIP models were inventoried at `https://data.ceda.ac.uk/badc/nahosmip/data/post-cmip6/NAHosMIP/` (linked from catalogue record `07bc349e42f94117b83e6f8289834eb7`, published 2025-01-22, updated 2025-06-04; full per-file URL list saved in `source_urls.json`). Five models (`CanESM5`, `CESM2`, `IPSL-CM6A-LR`, `MPI-ESM1-2-HR`, `MPI-ESM1-2-LR`) host only `Oyr/fwtransport` on CEDA. Note that in Jackson et al. (2023, Table 4), four of the eight NAHosMIP models exhibit a persistently weak AMOC state (`S_W`) after hosing stops — `HadGEM3-GC31-MM` (`u03-r50`), `CESM2` (`u03-r50`), `CanESM5` (`u03-r70`), and `IPSL-CM6A-LR` (`u03-r100`) — so `HadGEM3-GC31-MM u03-r50` is the only persistently weak-AMOC recovery run *among the three models analyzed here* (those with open monthly SST on CEDA). The three models with full `Amon`, `Omon`, `Oyr`, and `SImon` diagnostics for `u03-hos`, `u03-r50`, and `g01-hos`, paired with CMIP6 `piControl` baselines at `https://data.ceda.ac.uk/badc/cmip6/data/CMIP6/CMIP/`, are:

| Model | Ocean res. | `piControl` years | `u03-hos` | `u03-r50` | `g01-hos` | SST variable used | Post-hosing AMOC (Jackson 2023 Table 4 & `msftyz`) |
|---|---|---|---|---|---|---|---|
| `HadGEM3-GC31-MM` | 0.25°, 75 lev | 500 yr (`1850–2349`) | 100 yr (`2050–2149`) | 100 yr (`2100–2199`) | 100 yr (`2050–2149`) | `Amon/ts` (`sftlf ≤ 1%`) | **Persistent weak (`S_W`)**: `5.87 Sv` vs `16.33 Sv` |
| `HadGEM3-GC31-LL` | 1°, 75 lev | 500 yr (`1850–2349`) | 100 yr (`2050–2149`) | 66 yr (`2100–2165`) | 99 yr (`2050–2148`) | `Omon/tos` | Recovers (`S_R`): `9.53 → 12.50 Sv` (and `u03-r100`: `7.75 → 12.52 Sv`) |
| `EC-Earth3` | 1°, 75 lev | 300 yr (`2259–2558`) | 100 yr (`1850–1949`) | 100 yr (`1900–1999`) | 50 yr (`1850–1899`) | `Omon/tos` | Recovers (`S_R`); `msftyz` absent on CEDA (verified via `SPNA` SST) |

*Auxiliary variables extracted (where available):* `Omon/msftyz` (`MM` 300 yr `piCtrl`, `LL` 500 yr `piCtrl`, all hosing/recovery runs; converted kg s⁻¹ → Sv with `ρ₀ = 1025 kg m⁻³`), `Omon/zos` (`LL` 500 yr `piCtrl`, `ECE` 150 yr `piCtrl`, `u03-hos`/`r50`), `Amon/psl` (`LL` 500 yr, `MM` 300 yr, `ECE` `u03-hos`/`r50`), `Amon/sfcWind` (`LL` 500 yr, `MM` 200 yr, `u03-hos`/`r50`), `Oyr`/`Omon` `tauuo` (`LL` `piCtrl` 200 yr monthly averaged to annual + `u03-hos`/`r50` annual; `MM` `u03-hos`/`r50` annual), `Oyr/thetao` (`LL` `u03-hos`/`r50` annual equatorial Pacific `D20`), and `Amon/pr` (`LL` 300 yr, `MM` 200 yr, `ECE` `u03-hos`/`r50`).

Note: Total raw CEDA data streamed and immediately reduced to compact `.npz` files = **26.7 GiB (28.7 GB)** (all **59 keys** in `source_urls.json` present in `data/`: 58 time-series `.npz` files plus the static `MM__fx__sftlf.npz` land-sea mask, total **16.12 MB**, largest single file `1.28 MB`). All 17 `box_*` index series, `5°` equatorial SST profiles (`eq`), AMOC time series (`msftyz`), subsurface temperature/`D20` (`thetao`), precipitation/ITCZ (`pr`), `psl`, `sfcWind`, `tauuo`, `zos`, and `sftlf` are retained at full `float32` precision (`ZIP_LZMA`/`DEFLATE`; diagnostic 2D overturning snapshots `psi_*` in newly extracted `msftyz` files use `float16`). The 3D `2.5°×2.5°` `15°S–15°N` tropical Pacific SST grids (`tp`, used solely for EOF1–3 and Takahashi `E`/`C` projection) are stored via rank-40 `sqrt(cos(lat))`-weighted SVD (retaining `91.4–94.0%` of gridded variance, exact 12-month climatology, per-cell linear trend, and exact `tp_total_ss` for EOF variance fractions), reproducing all 12,577 non-EOF/EC scalars in `results_summary.json` to `0.000e+00`, control EOF1–3 `var_exp` to `≤ 7.3×10⁻⁶`, Takahashi `E/C` ratios to `≤ 3.5×10⁻⁴`, and byte-identical `summary_tables.txt` and `fig1`–`fig3`.

### 2.2 Validation Checks: `Amon/ts` vs `Omon/tos` & `piControl` Drift
Because `HadGEM3-GC31-MM` `Omon/tos` is `~10×` larger (`3.2 GB/100 yr`), we used ocean-masked `Amon/ts` (`sftlf ≤ 1.0%` pure ocean; `62.8%` of global grid) and cross-validated it directly against native `Omon/tos` over 2050–2069 (`MM`, 240 mo) and 2050–2149 (`LL`, 1200 mo; note `cross_checks` in `results_summary.json` stores raw `r`, and deseasonalized anomaly `r_anom` was independently verified `≥ 0.99996` for Niño-3/3.4/4):
- **`MM` (`240 mo`):** Niño-1+2 `r = 0.99997`, bias `−0.066°C`, RMSE `0.070°C`, `σ_ts/σ_tos = 1.0020`, Niño-3 `r = 0.99999`, RMSE `0.025°C`, `σ_ts/σ_tos = 1.0080`, `seas_amp` `2.673` vs `2.660°C`; Niño-3.4 `r = 0.99998`, RMSE `0.028°C`, `σ_ts/σ_tos = 1.0093`, `seas_amp` `1.161` vs `1.151°C`; Niño-4 `r = 0.99996`, `σ_ts/σ_tos = 1.0149`.
- **`LL` (`1200 mo`):** Niño-3 `r = 0.99997`, RMSE `0.048°C`, `σ_ts/σ_tos = 0.9905`; Niño-3.4 `r = 0.99996`, RMSE `0.053°C`, `σ_ts/σ_tos = 0.9902`.
- **`piControl` drift:** `MM` `+0.108°C/cent` global (`+0.070°C/cent` Niño-3; AMOC `−0.110 Sv/cent`); `LL` `+0.023°C/cent` global (`+0.044°C/cent` Niño-3; AMOC `−0.026 Sv/cent`); `ECE` `−0.007°C/cent` global (`+0.000°C/cent` Niño-3). Linear detrending removes this drift, and `raw` vs `lin` vs `quad` agree to `<0.01` on all amplitude ratios.

---

## 3. Detailed Results Tables

### 3.1 AMOC Trajectories (`msftyz`, `26.5°N`, `500–2500 m` max, `ρ₀ = 1025 kg m⁻³`)
- **`HadGEM3-GC31-MM`:** `piCtrl` (300 yr) `16.33 ± 0.95 Sv` | `g01-hos` (100 yr) `15.77 → 9.27 Sv` | `u03-hos` (100 yr) `15.00 → 2.93 Sv` (decadal: `15.00, 11.17, 8.97, 7.37, 6.19, 5.33, 4.79, 4.18, 3.98, 2.93`) | **`u03-r50` (100 yr unforced)** `5.87 Sv` mean (decadal: `6.01, 5.74, 6.17, 5.58, 5.69, 5.56, 5.65, 5.76, 5.92, 6.66`).
- **`HadGEM3-GC31-LL`:** `piCtrl` (500 yr) `15.40 ± 0.96 Sv` | `g01-hos` (99 yr) `15.36 → 12.26 Sv` | `u03-hos` (100 yr) `14.83 → 7.64 Sv` | `u03-r50` (66 yr) `9.53 → 12.50 Sv` | `u03-r100` (80 yr) `7.75 → 12.52 Sv`.
- **`EC-Earth3` (`SPNA` 45–65°N SST proxy; `msftyz` absent on CEDA):** `piCtrl` (300 yr) `8.46°C` | `g01-hos` (50 yr) `7.85°C` | `u03-hos` (y51–100) `4.06°C` (`−4.39°C`; `y81–100: 3.48°C`) | `u03-r50` (y1–50 → y51–100) `6.38°C → 5.88°C` (note `y81–100: 6.30°C`).

### 3.2 ENSO Amplitude, Seasonal Cycle, Extremes, & Pattern
(Full table reproduced by `make_fig3_and_tables.py` into `summary_tables.txt`; primary windows below. `p_null` = two-sided probability of matching `|ln(σ_state/σ_ctrl)|` by drawing random `L = 36` mo block-bootstrapped series of equal length `ns` from `piCtrl`.)

| Model | Window (`ny`) | AMOC (Sv) | Niño-3 `σ/σ_c` [95% MBB] | `p_null` | Niño-3.4 `σ/σ_c` [95% MBB] | `p_null` | N3.4 seas. amp (°C) | `El > +2°C` (/100 yr) | Peak lon | `E/C` |
|---|---|---|---|---|---|---|---|---|---|---|
| `MM` | `piCtrl` (500) | 16.33 | 1.000 (`0.809°C`) | — | 1.000 (`0.798°C`) | — | 1.36 | 2.2 (`11/500`) | 242°E | 1.00 |
| `MM` | `g01-y31_100` (70) | 10.89 | 0.965 `[0.83, 1.07]` | 0.569 | 0.919 `[0.78, 1.03]` | 0.233 | 1.06 | 2.9 (`2/70`) | 242°E | 1.15 |
| `MM` | `u03-y31_100` (70) | 4.97 | **1.225 `[1.07, 1.40]`** | **0.002** | 1.139 `[1.01, 1.29]` | 0.073 | **0.56** | **7.1 (`5/70`, p=0.038)** | 242°E | 1.15 |
| `MM` | `u03-y51_100` (50) | 4.24 | **1.223 `[1.06, 1.40]`** | **0.012** | 1.157 `[1.01, 1.32]` | 0.095 | **0.55** | 6.0 (`3/50`, p=0.128) | 242°E | 1.06 |
| `MM` | **`r50-full` (100)** | **5.87** | **1.098 `[0.98, 1.21]`** | **0.092** | 1.017 `[0.90, 1.12]` | 0.783 | **0.61** | **6.0 (`6/100`, p=0.050)** | 242°E | 1.15 |
| `MM` | `r50-y51_100` (50) | 5.91 | 1.129 `[0.97, 1.29]` | 0.123 | 1.067 `[0.91, 1.21]` | 0.456 | 0.61 | 6.0 (`3/50`, p=0.128) | 242°E | 1.06 |
| `LL` | `piCtrl` (500) | 15.40 | 1.000 (`0.862°C`) | — | 1.000 (`0.891°C`) | — | 1.60 | 3.4 (`17/500`) | 238°E | 1.00 |
| `LL` | `g01-y31_99` (69) | 12.81 | 1.047 `[0.88, 1.25]` | 0.502 | 1.028 `[0.86, 1.23]` | 0.707 | 1.45 | 4.3 (`3/69`) | 242°E | 1.11 |
| `LL` | `u03-y31_100` (70) | 8.61 | 1.078 `[0.98, 1.20]` | 0.248 | 0.984 `[0.89, 1.10]` | 0.831 | **1.01** | 2.9 (`2/70`) | 242°E | 1.33 |
| `LL` | `u03-y51_100` (50) | 8.23 | 1.114 `[1.00, 1.24]` | 0.164 | 1.025 `[0.91, 1.15]` | 0.767 | **0.95** | 4.0 (`2/50`) | 242°E | 1.32 |
| `LL` | `r50-full` (66) | 11.22 | 1.066 `[0.94, 1.21]` | 0.357 | 1.057 `[0.91, 1.25]` | 0.460 | 1.33 | 4.5 (`3/66`) | 242°E | 1.05 |
| `ECE` | `piCtrl` (300) | n/a | 1.000 (`0.748°C`) | — | 1.000 (`0.713°C`) | — | 1.22 | 2.0 (`6/300`) | 252°E | 1.00 |
| `ECE` | `g01-y1_50` (50) | n/a | 0.949 `[0.82, 1.11]` | 0.561 | 0.965 `[0.79, 1.17]` | 0.747 | 1.18 | 0.0 (`0/50`) | 248°E | 0.94 |
| `ECE` | `u03-y1_30` (30) | n/a | 1.193 `[0.92, 1.53]` | 0.126 | 1.276 `[0.99, 1.64]` | 0.063 | 1.08 | 3.3 (`1/30`) | 252°E | 0.91 |
| `ECE` | `u03-y31_100` (70) | n/a | **0.863 `[0.76, 0.97]`** | **0.053** | **0.822 `[0.71, 0.95]`** | **0.022** | **0.79** | 1.4 (`1/70`) | 248°E | 1.16 |
| `ECE` | `u03-y51_100` (50) | n/a | 0.852 `[0.73, 0.99]` | 0.075 | **0.815 `[0.68, 0.97]`** | **0.049** | **0.81** | 0.0 (`0/50`) | 248°E | 1.16 |
| `ECE` | `r50-full` (100) | n/a | 0.944 `[0.82, 1.11]` | 0.387 | 0.936 `[0.77, 1.14]` | 0.373 | 1.07 | 1.0 (`1/100`) | 252°E | 1.01 |
| `ECE` | `r50-y51_100` (50) | n/a | 0.966 `[0.80, 1.15]` | 0.705 | 0.976 `[0.74, 1.25]` | 0.817 | 1.19 | 2.0 (`1/50`) | 248°E | 1.02 |

*(Note: exact `piCtrl` non-overlapping Niño-3 `σ/σ_c` ranges: `MM 100y [0.958, 1.060]`, `70y [0.897, 1.057]`, `50y [0.898, 1.090]`; `LL 100y [0.907, 1.061]`, `70y [0.856, 1.074]`, `50y [0.845, 1.094]`; `ECE 100y [0.965, 1.052]`, `70y [0.931, 1.064]`, `50y [0.892, 1.125]`. **Multiple-testing caveat:** across 42 non-`piCtrl` `(model, window, index)` tests [18 primary, 6 in `u03-y31_100`], only `MM u03-y31_100` Niño-3 [`p_null = 9/4000 = 0.00225`] survives Bonferroni, Holm–Bonferroni, or Benjamini–Hochberg FDR at `α = 0.05` for `×6` [`0.0135`] and `×18` [`0.0405`] [`×42: 0.0945`]; `ECE u03-y31_100` Niño-3.4 [`0.0225`], Niño-3 [`0.05275`], and `MM r50-full` Niño-3 [`0.09225`] do not survive multiple-testing adjustment, although all lie outside their non-overlapping `piCtrl` block ranges. Reported `El > +2°C` binomial `p`-values are likewise unadjusted.)*

### 3.3 Sensitivity & Robustness Checks
- **Detrending mode (Niño-3 `σ/σ_ctrl`):** `MM u03-y31_100`: `raw=1.220, lin=1.225, quad=1.224, bp(1.5–8 yr)=1.319`; `MM r50-full`: `raw=1.090, lin=1.098, quad=1.097, bp=1.131`; `LL u03-y31_100`: `raw=1.079, lin=1.078, quad=1.078, bp=1.124`; `ECE u03-y31_100`: `raw=0.863, lin=0.863, quad=0.864, bp=0.863`. Bandpass filtering sharpens the `MM` amplification (`+32%` in `u03-y31_100`, `+13%` in `r50-full`).
- **Bootstrap block length (`Niño-3` 95% CI):** `MM u03-y31_100`: `L24=[1.08, 1.38]`, `L36=[1.07, 1.40]`, `L48=[1.08, 1.40]`; `MM r50-full`: `L24=[0.99, 1.20]`, `L36=[0.98, 1.21]`, `L48=[0.97, 1.21]`; `ECE u03-y31_100`: `L24=[0.76, 0.97]`, `L36=[0.76, 0.97]`, `L48=[0.77, 0.97]`.
- **Peak longitude & Takahashi `E`/`C`:** `MM` EOF1 explains `54.1%` (EOF2 `9.0%`), `LL` `54.2%` (`8.0%`), `ECE` `47.7%` (`8.1%`). `E/C` ratio rises slightly (`1.06–1.33`) in all three `u03-y31_100`/`y51_100` windows — note `LL` and `ECE` do *not* shift westward toward CP, and `MM` maintains its eastern-Pacific peak at `242°E` (plus coastal `278°E` peak, Fig. 2).
- **20-yr decadal threshold in `MM u03-hos`:** `y1–20` (`AMOC=13.08 Sv`, `N3 σ=0.801`, `N3.4 seas=1.16`), `y21–40` (`8.17 Sv`, `0.762`, `0.99`), `y41–60` (`5.76 Sv`, **`0.994`**, **`0.56`**), `y61–80` (`4.48 Sv`, **`0.975`**, **`0.63`**), `y81–100` (`3.45 Sv`, **`1.054`**, **`0.54`**). In `MM`, the variance jump and seasonal-cycle collapse activate sharply once AMOC drops below `~6–8 Sv` (`g01-hos` ends at `9.27 Sv` with `N3 r=0.965`).

### 3.4 AR(1) & Physical Mechanism Summary
| Model / Window | `r₁` (`τ` mo) | `σ_ε` (°C) | `pers_fac` | `noise_fac` | `ΔEqPac` | `Δ(W−E)` | `ΔITCZ_Pac` | `Δzos_tilt` | `d(zos_e)/d(N3)` | `d(N3)/d(zos_e)` | `d(pr_N3)/d(N3)` |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `MM piCtrl` | 0.920 (11.9) | 0.318 | 1.000 | 1.000 | 0 | 0 | 0 | n/a | n/a | n/a | +0.913 |
| `MM u03-y31_100` | 0.938 (15.5) | 0.344 | **1.131** | **1.083** | −0.64 | +0.01 | −0.30° | n/a | n/a | n/a | +1.034 |
| `MM r50-full` | 0.914 (11.1) | 0.361 | 0.966 | **1.137** | −0.50 | −0.01 | −0.46° | n/a | n/a | n/a | **+1.097** |
| `LL piCtrl` | 0.894 (8.9) | 0.386 | 1.000 | 1.000 | 0 | 0 | 0 | 0 | +0.0365 | +19.39 | +0.644 |
| `LL u03-y51_100` | 0.905 (10.1) | 0.408 | 1.054 | 1.057 | −0.23 | +0.11 | −0.36° | +0.008 m | +0.0315 | **+21.72** | +0.589 |
| `ECE piCtrl` | 0.893 (8.8) | 0.337 | 1.000 | 1.000 | 0 | 0 | n/a | 0 | +0.0444 | +15.61 | n/a |
| `ECE u03-y31_100` | 0.878 (7.7) | 0.308 | **0.943** | **0.914** | −0.24 | **+0.12** | −0.16°* | +0.005 m | +0.0416 | +15.21 | +0.637 |

*\*`EC-Earth3` `piCtrl` `pr` (CMIP6 `gr` grid) was not downloaded; `ΔITCZ_Pac` reported relative to recovered `r50-y51_100` (`+1.07°N` vs `+0.91°N` in `u03-y31_100`, `+0.86°N` in `u03-y51_100`).*  
*Additional `LL` equatorial `D20` (`Oyr/thetao`):* `D20_e = 62.7 m` (`u03-y51_100`, `strat = 13.12°C`, `d(D20_e)/d(N3) = +8.46 m °C⁻¹`) vs `61.1 m` (`r50-full`, `strat = 13.18°C`, `+8.53 m °C⁻¹`).

---

## 4. Comparison With Prior Literature & What Remains Open

- **Jackson et al. (2023), *GMD* 16, 1975–1995** (opened XML): defines NAHosMIP and Table 4 `S_W`/`S_R` classification, but does not analyze ENSO amplitude, seasonal cycle, or extreme warm events.
- **Orihuela-Pinto, Santoso, England, & Taschetto (2022), *J. Clim.* 35(16), 5307–5320** (`10.1175/jcli-d-21-0293.1`, OpenAlex abstract only; AMS HTTP 403): reports ~30% ENSO weakening, ~95% fewer extreme El Niños, CP shift, and reduced asymmetry under collapsed AMOC. Here `EC-Earth3` agrees qualitatively in sign (`−14%` to `−18%`, skewness `+0.27 → −0.01`), while `HadGEM3-GC31-MM` exhibits the **opposite sign** (`+22.5%` active hosing, `+9.8%` sustained weak `u03-r50`, `2.7–3.3×` more `> +2.0°C` events).
- **Molina, Hu, & Meehl (2022 [online 2021]), *J. Clim.* 35(1), pp. 49–72** (`10.1175/jcli-d-21-0172.1`, OpenAlex abstract only): finds decreased annual-cycle SST amplitude and increased ENSO amplitude under AMOC shutdown in CESM regardless of PMOC state. All 3 models here confirm the **annual-cycle decrease** (`−33.5%` to `−59.6%` in Niño-3.4), and `HadGEM3-GC31-MM` agrees in sign on Niño-3 amplification.
- **Yseki et al. (2026), *Commun. Earth Environ.*** (`10.1038/s43247-026-03247-y`, OpenAlex abstract only; Nature HTTP 503): Peruvian margin sediments indicate strengthened ENSO and more extreme EP El Niños during HS1 (~17.3–16.7 ka BP, simultaneous deglacial forcing). Our `HadGEM3-GC31-MM` results show an eddy-permitting coupled ESM can produce stronger EP ENSO variance and more `> +2.0°C` warm events under sustained AMOC weakening without requiring deglacial CO₂ forcing — though `MM` achieves this via symmetric variance broadening rather than stronger skewness.
- **Wunderling et al. (2024), *ESD* 15, 41** (opened XML): flags AMOC–ENSO linkage as disputed/model-dependent due to competing feedbacks.

### What remains open
1. Only **3 of 8** NAHosMIP CMIP6 models expose monthly SST on CEDA (`CESM2`, `CanESM5`, `IPSL-CM6A-LR`, and `MPI-ESM1-2-LR/HR` host only `Oyr/fwtransport` on CEDA). Among these three analyzed models, only **1 (`HadGEM3-GC31-MM`)** stays in an unforced persistent weak AMOC state (`u03-r50`, `5.87 Sv`, 100 yr — still not a complete `0 Sv` shutdown); per Jackson et al. (2023, Table 4), three of the models without open monthly SST on CEDA also remain in a weak AMOC state in recovery experiments (`CESM2` after 50 yr, `CanESM5` after 70 yr, and `IPSL-CM6A-LR` after 100 yr of 0.3 Sv hosing), and analyzing their monthly tropical Pacific SST once publicly archived is needed to test multi-model consensus in unforced weak-AMOC states.
2. Single ensemble member (`r1i1p1f1`) per experiment: multi-member ensembles and millennial-length post-hosing integrations are needed to separate centennial AMOC-state adjustment from internal modulation (note `ECE u03-y1_30` burst, `MM u03-r50` y1–20 dip, and `MM u03-r50` `AMOC` ticking up `5.56 → 6.66 Sv` in its final decade).
3. `HadGEM3-GC31-MM` `Omon/zos` and `Oyr/thetao` (14.5 GB/run), `HadGEM3-GC31-MM` `Omon/tauuo` `piControl` (17.1 GB), and `EC-Earth3` CMIP6 `piControl` `psl`/`pr` (`gr` grid) were not downloaded; `EC-Earth3` lacks `msftyz`, `tauuo`, and `sfcWind` in NAHosMIP on CEDA.
4. No freshwater-hosed vs radiative-forcing (`CO₂` + meltwater) comparison was conducted; real-world 21st-century AMOC weakening occurs concurrently with greenhouse warming.

---

## 5. Reproduction Files & Commands

- `data/` — all **59** compact NetCDF-derived `.npz` files corresponding 1-to-1 to `source_urls.json` (`16.12 MB` total, max file `1.28 MB`: full `float32` box/equatorial/AMOC/D20/ITCZ series + rank-40 weighted-SVD `2.5°×2.5°` `15°S–15°N` SST grids with exact `tp_total_ss`, plus `MM__fx__sftlf.npz`).
- `source_urls.json` — exact CEDA URLs, filenames, and byte sizes for all raw `.nc` inputs (59 keys, 668 URLs).
- `download_and_extract.py` — streaming CEDA downloader & HDF5 extractor used to build `data/` (requires internet, ~26.7 GiB [28.7 GB] streamed, ~20 min; defaults to `--manifest source_urls.json --out-dir data`).
- `analyze_enso_amoc.py` — core analysis & plotting script (`fig1`, `fig2`, `results_summary.json`).
- `make_fig3_and_tables.py` — generates `fig3_mechanisms_and_phase_locking.png` and `summary_tables.txt`.
- `README.md` — concise overview and limitations aligned with this report and `result.json`.
- `verify_auxiliary_checks.py` — reproduces and asserts all auxiliary statistics in this report (59-file completeness, `box_*` NaN check, and `tp` SVD variance retention `91.4–94.0%`, deseasonalized `ts` vs `tos`, `piControl` drifts, Bonferroni/Holm/BH-FDR table, DJF extremes & near-misses, `EC-Earth3` `1.997°C` order sensitivity, `r(MAM)`, 20-yr decadal breakdown, and Section 3.4 mean-state/mechanism/`D20` diagnostics).
- Figures: `fig1_amoc_enso_ratios.png`, `fig2_seasonal_and_zonal_std.png`, `fig3_mechanisms_and_phase_locking.png`.

**Exact offline reproduction commands (run from inside a fresh copy of this folder; ~75 s, 1 CPU core, zero network needed):**
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 analyze_enso_amoc.py --data-dir data --out-dir .
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 make_fig3_and_tables.py --data-dir data --out-dir .
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_auxiliary_checks.py --data-dir data --out-dir .
```

## 6. Searches Performed
Key literature and archive queries conducted: `"NAHosMIP" data download CEDA Zenodo ESGF Jackson 2023`, `NAHosMIP ENSO "equatorial Pacific" OR "Nino" AMOC shutdown 2024 2025 2026`, `"ENSO" "AMOC" "NAHosMIP" OR "North Atlantic Hosing" 2023 2024 2025 2026`, `"ENSO variability" "AMOC collapse" OR "AMOC shutdown" "multi-model" 2023 2024 2025 2026`, `"HadGEM3-GC31-LL" "u03-r50" OR "u03-r100" "ENSO" OR "El Niño" OR "Pacific"`, `"EC-Earth3" "u03-hos" OR "u03-r50" "ENSO" OR "El Niño" OR "Pacific"`, `"NAHosMIP" "Nino" OR "Niño" OR "El Nino" OR "ENSO"`, `"Williamson" "AMOC collapse" "ENSO" "HadGEM3" OR "Climate Dynamics" 2018 2022`, and `"Jackson" 2023 "NAHosMIP" "Table 4" "CESM2" "CanESM5" "IPSL-CM6A-LR"` (verified directly against the open-access Copernicus GMD XML of Jackson et al., 2023). Note: `zenodo.org` returned HTTP 403 anti-bot page and was NOT bypassed.
