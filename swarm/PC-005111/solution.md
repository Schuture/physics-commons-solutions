# PC-005111: Future Southern Ocean Surface Cooling and the Emergence of Eastern Tropical Pacific Warming

**Proposed verdict:** `partial` (uncertainty-quantified hybrid multi-model synthesis combining direct open CMIP6, CESM2-LENS, SOFIA `antwater`/`antwater-lh`, and paired `CanESM5-1` `ismip6-water` GCM outputs; explicitly scoped below a multi-model ensemble of fully coupled two-way interactive dynamic ice-sheet–climate ESMs, which remains open).

---

## 1. Executive Summary & Exact Scoped Claim

Using five open, reproducible climate-model data pillars (bundled compactly under `submission/PC-005111/data/`, 9.04 MB total, offline reproduction ~2.7 min on 1 CPU) — **36 CMIP6 models** (`Omon tos`: `historical` + `ssp126/245/370/585`, 34 with `1850–2100` across all 4 SSPs spanning 21 institutional families, 34 with 400-yr `piControl`, plus 4 extended `2015–2300` `ssp585` runs), the **100-member CESM2-LENS** (`historical` 1950–2014 + `ssp370` 2015–2100), **8 standardized SOFIA Tier-1 `antwater` (0.1 Sv) vs `piControl` GCMs** (ocean-masked `tas`), **3 direct true-SST (`tos`/`sst`) SOFIA `antwater` coupled GCMs** (`ACCESS-CM2` 3m, `CanESM5` 3m, `CanESM5-1` 1m) including **`ACCESS-CM2` 3-member `antwater-lh`** (latent heat of fusion), and **direct paired `CanESM5-1` `sofia-ssp{126,585}-ismip6-water` vs CMIP6 `ssp{126,585}`** (`r1i1p1f1`, exact `areacello`) — we establish:

1. **No-meltwater forced baseline — (a) Persistently positive Southern Ocean (SO ≤ 40°S) SST trend (20-yr rolling OLS, end-year convention, `piControl` internal trend noise `σ_b20 = 0.0618 K/decade`):**
   - **Single-model medians (right-censored at 2100):** `SSP1-2.6` (`n=35`): `k=0` (`>0`) **`2098`** (54% emerged), `k=1` **`>2100`** (20%), `k=2` **`>2100`** (0%). `SSP2-4.5` (`n=35`): `k=0` **`2045`** (91%), `k=1` **`2089`** (60%, IQR `[2057.5, >2100]`), `k=2` **`>2100`** (34%). `SSP3-7.0` (`n=34`): `k=0` **`≤2015`** (100%), `k=1` **`2036.5`** (100%, IQR `[2015, 2054]`), `k=2` **`2069.5`** (94%). `SSP5-8.5` (`n=36`): `k=0` **`≤2015`** (100%), `k=1` **`2032`** (97%, IQR `[2015, 2042]`), `k=2` **`2042.5`** (97%).
   - **Multi-model mean (MMM, complete `1850–2100` models):** `k=1` from 1980 already emerged in **`2001`** for `SSP2-4.5/3-7.0/5-8.5` (never persists through 2100 under `SSP1-2.6`); `k=2` (SNR > 2) emerges in **`2018`** (`SSP3-7.0`) and **`2017`** (`SSP5-8.5`), and remains `>2100` under `SSP1-2.6/2-4.5`. Poleward shifts delay emergence monotonically (`SSP5-8.5` `k=1`: `2032` at ≤40°S → `2039.5` at ≤45°S → `2048.5` at ≤50°S).

2. **No-meltwater forced baseline — (b) SO warming rate catches up to global-mean ocean warming rate (`b_SO / b_glob ≥ 1.0`, 30-yr OLS):**
   - **Almost no CMIP6 model achieves catch-up before 2100:** `6/35` (`SSP1-2.6`), `10/35` (`SSP2-4.5`), `3/34` (`SSP3-7.0`), `3/36` (`SSP5-8.5`). MMM 20-yr warming-rate ratios at 2100 stay at **`0.897`** (`SSP2-4.5`), **`0.813`** (`SSP3-7.0`), and **`0.817`** (`SSP5-8.5`), crossing `0.8` around `2085–2097` (`2052` in ice-included `CESM2-LENS` `40–60°S` `TS`, reaching `0.880` by 2100).
   - **Direct post-2100 catch-up in 4 extended `2015–2300` `SSP5-8.5` CMIP6 GCMs (30-yr OLS, `r ≥ 1.0`):** `CanESM5` **`2129`** (`≤45°S: 2133`), `ACCESS-CM2` **`2143`** (`2145`), `ACCESS-ESM1-5` **`2255`** (`2256`), `MRI-ESM2-0` **`2295`** (`2295`). Independent 2-layer ocean EBM cross-check yields `2104` (`SSP2-4.5`; `+27 yr` to `2131` with 0.05 Sv meltwater), `2128` (`SSP3-7.0`; `+11 yr` to `2139`), and `2166` (`SSP5-8.5`; `+5 yr` to `2171` with Swart logistic meltwater).

3. **No-meltwater forced baseline — (c) Equatorial Pacific E–W SST gradient weakening (El Niño-like emergence, vs 1850–1900):**
   - **`CMIP6` MMM `2081–2100` anomaly:** basin-wide `EastEq (160°W–90°W) − WestEq (110°E–180°E)` = `+0.300 / +0.433 / +0.568 / +0.676 K` (`SSP1-2.6..5-8.5`); `Niño3 − Niño4` = `+0.125 / +0.183 / +0.269 / +0.339 K`; SE Pacific (`30°S–10°S, 110°W–70°W`) = `+1.237 / +1.831 / +2.476 / +2.989 K` (already `>2σ` by 2015).
   - **Crucial internal-variability discrepancy:** `CESM2-LENS` (100m, `SSP3-7.0`) has 30–49% larger ENSO gradient variance (`σ_ann = 0.446 K` `Niño3−Niño4`, `0.764 K` `eq_ew`, `0.851 K` `e150−w120`; unchanged in `2050–2100`: `0.442 / 0.764 / 0.827 K`) than the 34-model CMIP6 `piControl` median (`0.345 / 0.514 / 0.543 K`). Under `CMIP6 piControl 1σ`, raw MMM `eq_ew` emerges at **`2096`** (`SSP3-7.0`; 31-yr smoothed **`2082`**) and **`2093`** (`SSP5-8.5`; smoothed **`2067`**), while `Niño3−Niño4` emerges at **`2100`** (`SSP3-7.0`) and **`2099`** (`SSP5-8.5`; smoothed **`2092`**). Under `CESM2-LENS` 100-member forced mean (`1950–1980` baseline, `SSP3-7.0`), `eq_ew` emerges at **`2065`** (`M=100`) vs single-member median **`2099`** (`[2094, >2100]`, 86.5% emerged) — a **34-year ensemble-size convergence shift**!

4. **Three key empirical findings from direct SOFIA `antwater` (0.1 Sv), `antwater-lh`, and `CanESM5-1` `ismip6-water` simulations:**
   - **Finding I — Sea-ice clamping drives SO `tas` cooling 2.3–8.5× larger than true `SST` cooling:** Exact same-model comparison in `CanESM5` (`n=3` `tos` vs `n=1` ocean-masked `tas`, yr 71–100, 0.1 Sv) gives `SST/tas = 0.426` (`SO≤40°S`: `−0.651` vs `−1.529 K`), `0.388` (`≤45°S`), `0.320` (`≤50°S`), `0.450` (`40–70°S`), `0.118` (`≤60°S`: `−0.326` vs `−2.757 K`), and `0.589` (`glob`). Conversely, over the **ice-free tropical Pacific**, `SST/tas = 1.07–1.38`. Across the 3 direct true-SST models (`ACCESS-CM2` 3m, `CanESM5` 3m, `CanESM5-1` 1m), `SO≤40°S = −0.664 ± 0.097 K / 0.1 Sv` (`τ_med = 21.8 yr`) vs `−1.207 ± 0.378 K / 0.1 Sv` in the 8-model `tas` ensemble.
   - **Finding II — Sign of meltwater-induced equatorial Pacific zonal-gradient shift depends sharply on the western anchor longitude:** In **8/8 SOFIA GCMs**, Antarctic meltwater cools `Niño3` (`−0.330 ± 0.141 K/0.1 Sv`) and central-Pacific `Niño4` (`−0.316 ± 0.200 K/0.1 Sv`, 7/8 negative) nearly identically, yielding a **near-zero, sign-ambiguous `Niño3 − Niño4` response (`−0.014 ± 0.083 K/0.1 Sv`, 4/8 negative)**; shifting the western box to the far-western warm pool (`110°E–180°E` or `120°E–170°E`, which cools only `−0.238 ± 0.116 K`) yields a **unanimous 8/8 La Niña-like strengthening** (`eq_ew = −0.092 ± 0.062 K/0.1 Sv`, `e150−w120 = −0.098 ± 0.068 K/0.1 Sv`; reproduced identically in the 3 true-SST models: `eq_ew = −0.087 ± 0.035 K/0.1 Sv`, 3/3 negative!).
   - **Finding III — Latent heat & warm-background nonlinearity:** In paired 3-member `ACCESS-CM2` true-SST runs, adding latent heat of fusion (`antwater-lh / antwater`) amplifies cooling by **`1.106×`** (`SO≤40°S`), **`1.119×`** (`glob`), **`1.165×`** (`SEPac`), **`1.223×`** (`SO≤60°S`), and **`1.479×` / `1.529×`** (`eq_ew` / `e150−w120`; `0.995×` on `wpac_eq` vs `1.144×` on `epac_eq`). Conversely, out-of-sample Duhamel validation against `CanESM5-1` direct `sofia-ssp585-ismip6-water − cmip6-ssp585` (`r1i1p1f1`) matches at moderate `2041–2070` forcing (`SO≤40°S`: `−0.191` obs vs `−0.141 K` pred) but shows **warm-background damping** under `+4.3 K` `2081–2100` (`SO≤40°S`: `−0.305` vs `−0.486 K`, ratio `0.629`; `glob`: `0.428`; `SEPac`: `0.306`).

5. **Meltwater-induced emergence shift `ΔToE` (hybrid CMIP6 MMM + empirical SOFIA Duhamel convolution, `piControl 1σ`, zero meltwater → `ΔToE ≡ 0.0` exact):**
   - **SO ≤ 40°S 20-yr trend (3 true-SST SOFIA models):** Gradual moderate meltwater (`≤0.0325–0.05 Sv` by 2100, incl. `Vaňková 2026` −35% basal-melt damping) produces **`ΔT_SO(2100) = −0.13 to −0.21 K`** and **`ΔToE = 0 yr`** under `SSP3-7.0/5-8.5` (`k=1, 2`), but under weaker `SSP2-4.5` (`0.05 Sv`), `3/3` kernels dip below `1σ` for `3–7 yr` (censoring `k=1` past 2100). A **rapid `2070–2085` logistic surge** (`Swart 2023`, `0 → 0.166 Sv`, `ΔT_SO = −0.69 K`) triggers a **transient surge-reversal dip** below `2σ` (`ΔToE = +82 yr` uncensored / `2/3` censored past 2100 in `SSP5-8.5`, `3/3` censored in `SSP3-7.0`), vanishing under warm-background damping `η_bg = 0.64` for `k=1` (`0 dip yr`).
   - **Basin-wide equatorial Pacific E–W gradient (`eq_ew`, 8 SOFIA `tas` models, `piControl 1σ`):** Because `eq_ew` has a long multi-decadal adjustment lag (`τ_med = 54.6 yr` `tas`, `21.6 yr` `SST`), **21st-century transient delays are smaller than equilibrium-scaled delays `|ΔT_eq|/(dT/dt)`**:
     - `F2a` (`0.0325 Sv`, damped ISMIP6): `SSP3-7.0` transient **`+1.0 yr [−2, +14]`** (eq-scaled **`+3.6 yr [+1.5, +10.1]`**); `SSP5-8.5` transient **`+1.0 yr [0, +10]`** (eq-scaled **`+3.1 yr [+1.3, +8.7]`**).
     - `F2b` (`0.05 Sv`): `SSP3-7.0` transient **`+2.0 yr [−2, +16]`** (eq-scaled **`+5.6 yr [+2.2, +15.5]`**).
     - `F3a` (`0.166 Sv`, Swart SSP5-8.5 anomaly): `SSP3-7.0` transient **`+9.0 yr [−7, +16]`** (`1/8` censored; eq-scaled **`+18.4 yr [+7.4, +51.4]`**); `SSP5-8.5` transient **`0.0 yr [0, +19]`** (`1/8` censored; eq-scaled **`+15.8 yr [+6.4, +44.1]`**, `η_bg = 0.64` → **`+10.1 yr [+4.1, +28.2]`**).
     - `F3a + LH` (`1.479×` latent heat): `SSP3-7.0` transient **`+10.0 yr [−8, +18]`** (eq-scaled **`+27.3 yr [+10.9, +76.0]`**); `SSP5-8.5` transient **`+5.0 yr [0, +21]`** (`2/8` censored; eq-scaled **`+23.4 yr [+9.4, +65.3]`**).
     - `F3a × 1.5–2.0 ITCZ` (Dong et al. 2026 double-ITCZ bias correction): `SSP5-8.5` transient **`+5.0` to `+10.0 yr`** (`2–3/8` censored; eq-scaled **`+23.7 [+9.5, +66.2]`** to **`+31.7 yr [+12.7, +88.3]`**).
     - `F4` (`0.25 Sv`, high-end dynamic/MICI): `SSP5-8.5` transient **`+7.0 yr [−2, +13]`** (eq-scaled **`+23.9 yr [+9.6, +66.6]`**; `+LH`: **`+10.0 yr`**, eq-scaled **`+35.3 yr [+14.2, +98.5]`**).
     - **`Niño3 − Niño4`:** median `ΔToE = 0 yr` across all realistic trajectories (`≤ 0.25 Sv`), reflecting the near-zero `−0.014 K / 0.1 Sv` response.
   - **Variance decomposition (ANOVA of `ΔT(2100)` across 5 flux trajectories × SOFIA models):** For `SO≤40°S` (3 SST models), **91.0%** of variance is meltwater-flux scenario, **5.0%** SOFIA kernel, **4.0%** interaction (`total SD = 0.378 K`). For `eq_ew` (8 `tas` models), **47.4%** is SOFIA kernel (inter-model teleconnection spread!), **44.1%** interaction, and only **8.5%** flux scenario (`total SD = 0.120 K`) — pinpointing tropical teleconnection diversity as the dominant uncertainty for `ΔToE_EW`.

---

## 2. Literature Audited & Open-Data Provenance

### Opened and Read (HTTP 200)
- **Kang, S. M. et al. (2023)**, *PNAS*, *"Global impacts of recent Southern Ocean cooling"* — full XML via EuropePMC `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10372617/fullTextXML`. Defines SE Pacific focus (`40°S` to equator, Fig. 1I) and leaves quantitative ToE of future El Niño-like pattern open to the SO heat-uptake vs Antarctic meltwater balance.
- **Swart, N. C. et al. (2023)**, *Geosci. Model Dev.* 16, 7289–7309 (`10.5194/gmd-16-7289-2023`) — full XML via `https://gmd.copernicus.org/articles/16/7289/2023/gmd-16-7289-2023.xml`. Defines SOFIA Tier 1 (`antwater`, fixed 0.1 Sv), Tier 2 (`ssp126-ismip6-water`, fixed 0.015 Sv; `ssp585-ismip6-water`, Eq. A1 & Table A2 logistic curve peaking at 0.196 Sv), Tier 3 (`antwater-lh`), and links to the open ECCC common archive (`https://sofiamip.github.io/data-access.html`, `https://sofiamip.github.io/data-deficiencies.html`).
- **Sadai, S. et al. (2025)**, *Nature Communications* (`10.1038/s41467-025-64438-3`) — full XML via EuropePMC `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12572293/fullTextXML`. Coupled CESM1.2–PSU3D (with MICI): Table 1 reports `GMST` differences `−0.29°C / −0.37°C / −0.31°C` (RCP4.5, 2100/2150/2200) and `−0.28°C / −0.6°C / −1.05°C` (RCP8.5; text states `−0.33°C` at 2100), net feedback strengthened `−1.02 → −1.13 W m⁻² K⁻¹`, AIS GMSLR `0.13 m` (RCP4.5) / `0.34 m` (RCP8.5) by 2100. Explicitly states latent heat of *liquid* melt is omitted in CESM.
- **Dong, Y. et al. (2026)**, *Science Advances* 12, eaed1936 (`10.1126/sciadv.aed1936`) — full XML via EuropePMC `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13240171/fullTextXML`. Shows double-ITCZ mean-state biases across 8 SOFIA models (`tas`, yr 71–100) underestimate tropical Pacific cooling via WES feedback; motivates our `γ_ITCZ ∈ {1.0, 1.5, 2.0}` bias-correction sweep.

### EuropePMC Abstracts Checked (not full XML)
- `PMC13626047` (`10.1126/sciadv.aec5746`, 2026): background trade winds + EffCS explain ~74% of inter-model variance in eastern equatorial Pacific warming.
- `PMC11502854` (`10.1038/s41467-024-53509-6`, 2024): early emergence of Walker circulation weakening in middle-upper troposphere.
- `PMC11900882` (`10.1126/sciadv.adt8035`, 2025) and `PMC13475608` (`10.1126/sciadv.aed1506`, 2026): model-observation trend comparison and emergence bias review.

### Search-Only / Gated / Unavailable (not bypassed)
- **Zhang et al. (2026)**, *GRL* (`10.1029/2025GL120291`, search summary; not in EuropePMC) — 11 idealized meltwater models, robust equatorial cooling & diverse zonal gradient.
- **Kim et al. (2025)**, *Nature Geoscience* (`10.1038/s41561-025-01669-5`, Nature 503).
- **Vaňková et al. (2026)**, *GRL* (`10.1029/2025GL119952`, search summary) — interactive basal melt yields ~35% reduction in 21st-century ice-shelf meltwater input (motivates `F2a_ismip6_damped_0p0325`).
- **Bronselaer et al. (2018)** and **Golledge et al. (2019)** (search summaries).
- Zenodo API (`14162776`, Coulon et al.) returned HTTP 403 anti-bot page; NORCE (`ns9999k.webs.sigma2.no/10.11582_2025.00060/`) returned HTTP 503; `UKESM1-ice-LL` `ssp585-withism` on `esgf-node.ornl.gov` timed out / HTTP 502. None were bypassed.

### Direct Open-Data Archives Used (HTTP 200, no auth)
1. **CMIP6 AWS S3 Zarr (`cmip6-pds.s3.amazonaws.com/pangeo-cmip6.csv`)**: 206 stores extracted (+ `TaiESM1 historical` after adding `minutes` time-unit decoding; `CanESM5 ssp126 r1i1p1f1` fetched from CCCma ESGF `https://crd-esgf-drc.ec.gc.ca/...` because the Pangeo Zarr `.zmetadata` had a `3432` vs `1032` time-chunk mismatch) + 4 extended `2015–2300` `ssp585` runs (`ACCESS-CM2`, `ACCESS-ESM1-5`, `CanESM5`, `MRI-ESM2-0`).
2. **NCAR CESM2-LENS AWS S3 Zarr (`ncar-cesm2-lens.s3.us-west-2.amazonaws.com/atm/monthly/`)**: 50 `cmip6` + 50 `smbb` members, `TS` (ocean-masked via CESM2 `fx sftlf < 5%`, `ocean_frac = 0.626`, 1950–2100).
3. **ECCC SOFIA Open Data (`https://eccc-opendata-01.collab.science.gc.ca/CCCMA/SOFIA/`)**:
   - `processed/latest/monthly/`: 8 standardized 1×1° models (`tas`, `antwater` + `piControl`), ocean-masked using `GFDL-ESM4` `gr1 sftlf < 50%` aligned via circular longitude distance (`global = 0.708`, `SO40 = 0.836`, `SO60 = 0.598`). (Note `thetao` files are 10.3–30.8 GB each uncompressed, so we used `tas` plus raw 2D `tos`/`sst` below.)
   - `ACCESS-CM2/{piControl,antwater,antwater-lh}/ocn/`: 3 paired members each, true `sst` with `ACCESS-CM2 areacello`.
   - `CanESM5/antwater/r{1,2,3}i1p2f1/Omon/tos/` paired with CMIP6 AWS S3 `CanESM5 piControl r1i1p2f1` (150 yr), exact `CanESM5 areacello`.
   - `CanESM5-1/{sofia-antwater,sofia-ssp126-ismip6-water,sofia-ssp585-ismip6-water}/r1i1p1f1/Omon/tos/` paired with CCCma ESGF `CanESM5-1/{piControl,ssp126,ssp585}/r1i1p1f1/Omon/tos/`, exact `CanESM5` ORCA1 `areacello`.

---

## 3. Data Inventory, QC & Methods

- **36 CMIP6 models extracted:** `ACCESS-CM2`, `ACCESS-ESM1-5`, `BCC-CSM2-MR`, `CAMS-CSM1-0`, `CAS-ESM2-0`, `CESM2`, `CESM2-WACCM`, `CMCC-CM2-SR5`, `CMCC-ESM2`, `CNRM-CM6-1`, `CNRM-ESM2-1`, `CanESM5`, `CanESM5-CanOE`, `EC-Earth3`, `EC-Earth3-Veg`, `EC-Earth3-Veg-LR`, `FGOALS-f3-L`, `FGOALS-g3`, `GFDL-ESM4`, `GISS-E2-1-G`, `HadGEM3-GC31-LL`, `IITM-ESM`, `INM-CM4-8`, `INM-CM5-0`, `IPSL-CM6A-LR`, `KACE-1-0-G`, `MCM-UA-1-0`, `MIROC-ES2L`, `MIROC6`, `MPI-ESM1-2-HR`, `MPI-ESM1-2-LR`, `MRI-ESM2-0`, `NorESM2-LM`, `NorESM2-MM`, `TaiESM1`, `UKESM1-0-LL`. (`34` span all 4 SSPs across `21` institutional families; `HadGEM3-GC31-LL` lacks `ssp370`, `ACCESS-ESM1-5` has `hist+ssp585+piC`; `34` have 400-yr `piControl`, missing `KACE-1-0-G` and `TaiESM1`.)
- **Skipped (resolution/unstructured):** `CNRM-CM6-1-HR` (`1050×1442`), `GFDL-CM4` (`1080×1440`), `AWI-CM-1-1-MR` (unstructured `830305` cells).
- **Area-weighting QC:** 28/36 models use exact matching-`grid_label` `areacello`; 5 regular lat-lon models use exact `cos(lat)` (`CNRM-CM6-1`, `CNRM-ESM2-1`, `GISS-E2-1-G`, `MIROC-ES2L`, `MRI-ESM2-0`, all `1850–1900` `glob ∈ [17.63, 18.41]°C`). Three non-uniform `gn`/`gr` models lacking matching `areacello` in Pangeo AWS S3 are flagged (`CAMS-CSM1-0`: `19.92°C`, `IITM-ESM`: `19.60°C`, `KACE-1-0-G`: `20.53°C`). Dropping them shifts `SSP5-8.5` MMM `dT(2081–2100)` by `≤ 0.035 K` (`SO40`: `2.509 → 2.474 K`, `eq_ew`: `0.676 → 0.705 K`).
- **2099-end exclusion from MMM:** `CAMS-CSM1-0` and `IITM-ESM` end in `2099` (plus `CNRM-CM6-1` in `ssp370`). They are kept in single-model censored distributions (up to 2099) and excluded from MMM curves (`n = 33/33/31/34` for `ssp126/245/370/585`) to prevent a spurious `2099 → 2100` step discontinuity. (In `ebm_and_checks.py`, the common 4-SSP `ms4` set excludes all three, `n=31` across 19 families.)
- **ToE definitions:** Persistent emergence `ToE = min{t ≥ t_start : M(τ) > θ ∀ τ ∈ [t, t_end]}`, right-censored (`None` = `>2100`). For trends, `b_L(t)` is the rolling `L`-yr OLS slope (`K yr⁻¹`) indexed by window end year. Step-response kernels `S_j(t)` use an edge-artifact-free **15-yr centered moving average** linearly anchored to the `yr 71–100` asymptotic mean over the last 10 years (eliminating Savitzky-Golay endpoint ringing). Meltwater anomalies are computed by Duhamel convolution: `ΔT_mw(t) = Σ_{s≤t} S_j(t−s) ΔF(s)` (`F_0 = 0` → `ΔT ≡ 0`, `ΔToE ≡ 0` exact; `0.1 Sv` step → `0.1 S_j(t)` to `0.0 K` machine precision).
- **Swart et al. (2023) Eq. (A1) & Table A2:** `y(t) = (1/0.55)[A + (K−A)/(1 + Q e^{−Bt})^{1/ν}]` (`A=518, K=3410 Gt/yr, B=0.21 yr⁻¹, ν=3.85e−5, Q=14.8`, `1 Sv = 31536 Gt/yr`). Note `y(0) = 941.8 Gt/yr = 0.0299 Sv` (flat `2015–2065`) surging to `6164 Gt/yr = 0.1955 Sv` by 2100; we test both raw (`F3b`, confirmed matched by `CanESM5-1` `2041–2070`!) and baseline-subtracted anomaly (`F3a`, `0 → 0.1656 Sv`).

---

## 4. Quantitative Results

### Table 1: Internal Variability — CMIP6 `piControl` Median (`n=34`, linearly detrended) vs `CESM2-LENS` (100 members, `SSP3-7.0`)

| Region / Index | `piC σ_ann` (IQR) [K] | `piC σ_b20` [K/dec] | `piC |drift|` [K/century] | `LENS σ_ann` 1950–2014 [K] | `LENS σ_ann` 2050–2100 [K] | `LENS σ_b20` [K/dec] |
|---|---:|---:|---:|---:|---:|---:|
| `so_40` (≤40°S) | 0.0914 (0.078–0.114) | 0.0618 | 0.0225 | 0.1185* | 0.0909* | 0.0780* |
| `so_40_60` (40–60°S) | — | — | — | 0.0883 | 0.0801 | 0.0581 |
| `so_45` (≤45°S) | 0.1112 (0.092–0.144) | 0.0703 | 0.0242 | 0.1455* | 0.1095* | 0.0903* |
| `so_50` (≤50°S) | 0.1304 (0.106–0.170) | 0.0777 | 0.0264 | 0.1763* | 0.1356* | 0.1052* |
| `glob` (all ocean) | 0.0888 (0.071–0.101) | 0.0435 | 0.0183 | 0.1091 | 0.0964 | 0.0619 |
| `n3_m_n4` (Niño3−4) | 0.3450 (0.298–0.475) | 0.1408 | 0.0095 | 0.4462 | 0.4422 | 0.1991 |
| `eq_ew` (160W–90W − 110E–180E) | 0.5139 (0.452–0.604) | 0.1520 | 0.0090 | 0.7638 | 0.7638 | 0.2502 |
| `e150_w120` (150W–80W − 120E–170E) | 0.5427 (0.496–0.648) | 0.1690 | 0.0090 | 0.8514 | 0.8266 | 0.2791 |
| `sepac_kang` (30–10°S, 110–70°W) | 0.3030 (0.265–0.339) | 0.1421 | 0.0146 | 0.4979 | 0.4518 | 0.2575 |

*\*`CESM2-LENS` `TS` includes sea-ice skin T (cross-check vs `CESM2 CMIP6 Omon tos` `r4i1p1f1`: `ΔT` diff `+0.900 K` on `so_40`, `+1.145 K` on `so_45`, `+0.504 K` on `glob`, but **`−0.048 K`** on ice-free `sepac_kang`). Notice tropical gradient variance is essentially stationary between 1950–2014 and 2050–2100.*

### Table 2: CMIP6 No-Meltwater Baseline — Targets (a) Persistently Positive SO Trend & (b) Catch-up to Global Ocean

| Scenario (`n`, MMM `n`) | MMM `ΔT_SO40` / `ΔT_glob` (2081–2100) [K] | `SO40 L=20` single-model `k=0` / `k=1` / `k=2` med (% emerged) | `SO45` `k=1` | `SO50` `k=1` | MMM `SO40 k=1 / k=2` (from 1980) | `SO40/glob` `L=20` ratio (2050/2090/2100) | `L=30` `r≥1.0` (`r≥0.8`) by 2100 |
|---|---|---|---|---|---|---|---|
| `SSP1-2.6` (35, 33) | +1.064 / +1.444 | 2098 (54%) / >2100 (20%) / >2100 (0%) | >2100 (23%) | >2100 (26%) | >2100 / >2100 | 0.556 / NA* / NA* | 6/35 (9/35) |
| `SSP2-4.5` (35, 33) | +1.546 / +2.104 | 2045 (91%) / 2089 (60%) / >2100 (34%) | >2100 (51%) | >2100 (46%) | 2001 / >2100 | 0.639 / 0.891 / 0.897 | 10/35 (20/35) |
| `SSP3-7.0` (34, 31) | +2.050 / +2.800 | ≤2015 (100%) / 2036.5 (100%) / 2069.5 (94%) | 2054.0 (97%) | 2084.5 (88%) | 2001 / 2018 | 0.659 / 0.761 / 0.813 | 3/34 (15/34) |
| `SSP5-8.5` (36, 34) | +2.509 / +3.454 | ≤2015 (100%) / 2032.0 (97%) / 2042.5 (97%) | 2039.5 (97%) | 2048.5 (94%) | 2001 / 2017 | 0.653 / 0.784 / 0.817 | 3/36 (18/36) |

*\*`SSP1-2.6` post-2080 global ocean trend nears zero (`|b_glob| ≤ 0.002 K/yr`), so ratio is masked. Family-weighted vs equal-model vs clean-`areacello` `SSP5-8.5` `ΔT_SO40`: `2.462 / 2.509 / 2.474 K` (within `0.05 K`). Anomaly emergence of `SO40` vs `1981–2014` (`k=1`) is `2015` (100% emerged) in all 4 SSPs. Window convergence (`SSP5-8.5 SO40 k=1`): `L=10` `2076.5` (92%) → `L=15` `2041.5` (94%) → `L=20` `2032.0` (97%) → `L=30` `2015.0` (97%) → `L=40` `2015.0` (100%).*

**Post-2100 SO catch-up (Target b):**
- **4 Extended `2015–2300` CMIP6 `SSP5-8.5` GCMs (`L=30` OLS, `r ≥ 1.0`):** `CanESM5` **`2129`** (`so_45: 2133`; ratio `2100/2150/2200 = 0.829/1.064/1.337`), `ACCESS-CM2` **`2143`** (`2145`; `0.750/1.164/1.318`), `ACCESS-ESM1-5` **`2255`** (`2256`; `0.893/1.000/1.153`), `MRI-ESM2-0` **`2295`** (`2295`; `0.981/0.922/1.149`).
- **2-layer ocean EBM cross-check** (calibrated to 3-model true-SST `dT_SO/dF = −6.639 K/Sv`, `τ = 21.8 yr`; RK4 `dt` max error `9.9e−6 → 5.4e−7 → 3.2e−8 → 1.8e−9 K` for `substeps = 1..8`): `SSP2-4.5` catch-up `2104` (no MW) vs `2131` (0.05 Sv MW, `+27 yr`); `SSP3-7.0` `2128` vs `2139` (`+11 yr`); `SSP5-8.5` `2166` vs `2171` (`+5 yr`; note stylized EBM `ΔT_glob(2100) = 4.545 K` exceeds ocean SST MMM `3.45 K`).

### Table 3: Target (c) Equatorial Pacific E–W Gradient Emergence & `CESM2-LENS` Convergence (`M = 1..100`)

- **CMIP6 MMM `2081–2100` / `ToE (1σ piC)`** (`raw` / `31-yr smooth`; `SSP1-2.6/2-4.5` stay `>2100` for all 3 gradient boxes):
  - `SSP3-7.0`: `eq_ew` `+0.568 K`, ToE **`2096` / `2082`** (late rate `+0.0739 K/dec`; `1σ LENS`: `2100`); `e150−w120` `+0.608 K`, **`2096`**; `n3−n4` `+0.269 K`, **`2100` / `>2100`**.
  - `SSP5-8.5`: `eq_ew` `+0.676 K`, ToE **`2093` / `2067`** (`+0.0861 K/dec`; `1σ LENS`: `>2100`); `e150−w120` `+0.738 K`, **`2083`**; `n3−n4` `+0.339 K`, **`2099` / `2092`**.
  - Leave-one-family-out (`n=31`, 19 families, `SSP5-8.5`): `SO40 k=1` `[2015, 2015]`, `eq_ew raw k=1` `[2083, 2097]`, `n3−n4 raw k=1` `[2097, 2099]`.
- **`CESM2-LENS` `SSP3-7.0` convergence vs ensemble size `M` (200 bootstrap draws, `1950–1980` baseline, `1σ` persistent anomaly emergence):**
  - `eq_ew` (`dT = +1.210 K`): `M=1` **`2099`** `[2094, >2100]` (86.5%) → `M=3` `2095` → `M=5` `2087` → `M=10` `2079` → `M=20` `2076` → `M=30` `2071` → `M=50` `2071` → **`M=100` `2065`**.
  - `n3−n4` (`dT = +0.757 K`): `M=1` **`2098`** `[2090, >2100]` (90.0%) → `M=5` `2087` → `M=10` `2077` → `M=30` `2069` → `M=50` `2068` → **`M=100` `2064`**.
  - `so_40_60` (`trend20 k=1`): `M=1` `2015 [2015, 2029]` → `M≥3` `2015` (100%).

### Table 4: Empirical SOFIA `antwater` (0.1 Sv), `antwater-lh`, & `CanESM5` `SST/tas` Calibration (yr 71–100 minus `piControl`, K per 0.1 Sv)

| Region | 8-model `tas` mean ± SD (`n<0`/8, `τ_med`) | 3-model true-SST mean ± SD (`ACC-CM2 / Can5 / Can5-1`, `τ_med`) | `CanESM5` `SST/tas` | `ACCESS-CM2` `LH/FW` (3m SST) |
|---|---:|---:|---:|---:|
| `so_40` | −1.207 ± 0.378 (8/8, 15.8 yr) | **−0.664 ± 0.097** (−0.767 / −0.651 / −0.574, 21.8 yr) | **0.426** | **1.106** |
| `so_45` | −1.362 ± 0.432 (8/8, 14.7 yr) | −0.701 ± 0.085 (−0.789 / −0.694 / −0.620, 20.2 yr) | 0.388 | 1.110 |
| `so_50` | −1.547 ± 0.506 (8/8, 13.4 yr) | −0.691 ± 0.078 (−0.776 / −0.675 / −0.622, 17.8 yr) | 0.320 | 1.124 |
| `so_40_70` | −1.170 ± 0.368 (8/8, 16.1 yr) | −0.689 ± 0.099 (−0.794 / −0.677 / −0.597, 21.8 yr) | 0.450 | 1.102 |
| `so_60` | −2.038 ± 0.675 (8/8, 11.1 yr) | −0.382 ± 0.104 (−0.502 / −0.326 / −0.318, 10.3 yr) | **0.118** | **1.223** |
| `glob` | −0.460 ± 0.137 (8/8, 31.0 yr) | −0.357 ± 0.028 (−0.390 / −0.338 / −0.343, 23.3 yr) | 0.589 | 1.119 |
| `nino3` | −0.330 ± 0.141 (8/8, 58.8 yr) | −0.396 ± 0.043 (−0.417 / −0.346 / −0.424, 33.3 yr) | 1.172 | 1.152 |
| `nino4` | −0.316 ± 0.200 (7/8, 58.8 yr) | −0.386 ± 0.079 (−0.337 / −0.344 / −0.477, 27.7 yr) | 1.155 | 1.068 |
| `wpac_eq` | −0.238 ± 0.116 (8/8, 50.4 yr) | −0.310 ± 0.051 (−0.284 / −0.278 / −0.368, 31.2 yr) | 1.123 | 0.995 |
| `epac_eq` | −0.331 ± 0.149 (8/8, 58.8 yr) | −0.397 ± 0.046 (−0.411 / −0.346 / −0.434, 32.0 yr) | 1.166 | 1.144 |
| `sepac_kang` | −0.437 ± 0.133 (8/8, 40.8 yr) | −0.428 ± 0.017 (−0.436 / −0.408 / −0.440, 26.7 yr) | 1.070 | 1.165 |
| **`n3_m_n4`** | **−0.014 ± 0.083 (4/8)** | **−0.009 ± 0.067** (−0.080 / −0.002 / +0.053) | −0.914† | 1.508 |
| **`eq_ew`** | **−0.092 ± 0.062 (8/8, 54.6 yr)** | **−0.087 ± 0.035** (−0.127 / −0.068 / −0.066, 21.6 yr) | **1.377** | **1.479** |
| **`e150_w120`** | **−0.098 ± 0.068 (8/8, 62.2 yr)** | **−0.082 ± 0.044** (−0.130 / −0.070 / −0.044, 19.0 yr) | **1.299** | **1.529** |

*†Denominator `CanESM5 tas = +0.002 K` is near zero. Note also `CanESM5-1` direct paired validation (`sofia-ssp{126,585}-ismip6-water − cmip6-ssp{126,585}`, `r1i1p1f1`, single member): `SSP5-8.5` `2041–2070` `SO≤40°S = −0.191 K` obs vs `−0.141 K` pred_raw (`pred_anom = 0.000 K`, confirming raw Eq. A1 forcing starts at 0.030 Sv in 2015); `2081–2100` `SO≤40°S = −0.305` obs vs `−0.486 K` pred_raw (ratio `0.629`), `glob = −0.140` vs `−0.328 K` (`0.428`), `SEPac = −0.138` vs `−0.451 K` (`0.306`). `SSP1-2.6` (`0.015 Sv`): `2081–2100` `SO≤40°S = −0.132` vs `−0.083 K`, `glob = −0.048` vs `−0.053 K`.*

### Table 5: Meltwater-Induced Emergence Shift `ΔToE` (Complete `1850–2100` CMIP6 MMM, `piControl 1σ`)

| Scenario / Flux `F(t)` / Modifiers | med `ΔT_SO40(2100)` (3 SST) [K] | `ΔToE SO40 k=2` [yr] (`c`/3) | `SO40` dip `<1σ` [yr] | med `ΔT_eq_ew(2100)` (8 `tas`) [K] | Transient `ΔToE eq_ew` [yr] (min, max; `c`/8) | Equil.-scaled `ΔToE eq_ew` [yr] (min, max) |
|---|---:|---:|---|---:|---:|---:|
| `SSP3-7.0` / `F0` (0 Sv, exact null) | 0.00 | 0.0 (0) | `[0,0,0]` | 0.000 | 0.0 (0, 0; 0) | 0.0 (0, 0) |
| `SSP3-7.0` / `F2a` (`0.0325 Sv`, damped) | −0.13 | 0.0 (0) | `[0,0,0]` | −0.010 | +1.0 (−2, +14; 0) | +3.6 (+1.5, +10.1) |
| `SSP3-7.0` / `F2b` (`0.05 Sv`, mod.) | −0.21 | 0.0 (0) | `[0,0,0]` | −0.010 | +2.0 (−2, +16; 0) | +5.6 (+2.2, +15.5) |
| `SSP3-7.0` / `F3a` (`0.166 Sv`, logistic) | −0.69 | >2100 (3) | `[19,9,15]` | −0.030 | +9.0 (−7, +16; 1) | +18.4 (+7.4, +51.4) |
| `SSP3-7.0` / `F3a + LH` (`1.479×` eq) | −0.77 | >2100 (3) | `[19,10,16]` | −0.040 | +10.0 (−8, +18; 1) | +27.3 (+10.9, +76.0) |
| `SSP5-8.5` / `F0` (0 Sv, exact null) | 0.00 | 0.0 (0) | `[0,0,0]` | 0.000 | 0.0 (0, 0; 0) | 0.0 (0, 0) |
| `SSP5-8.5` / `F2a` (`0.0325 Sv`, damped) | −0.13 | 0.0 (0) | `[0,0,0]` | −0.010 | +1.0 (0, +10; 0) | +3.1 (+1.3, +8.7) |
| `SSP5-8.5` / `F3a` (`0.166 Sv`, logistic) | −0.69 | +82.0 (2) | `[12,0,0]` | −0.030 | 0.0 (0, +19; 1) | +15.8 (+6.4, +44.1) |
| `SSP5-8.5` / `F3a` (`η_bg = 0.64`) | −0.44 | 0.0 (0) | `[0,0,0]` | −0.020 | 0.0 (0, +14; 1) | +10.1 (+4.1, +28.2) |
| `SSP5-8.5` / `F3a + LH` | −0.77 | >2100 (3) | `[14,0,0]` | −0.040 | +5.0 (0, +21; 2) | +23.4 (+9.4, +65.3) |
| `SSP5-8.5` / `F3b` (`0.196 Sv`, raw A1) | −0.89 | +82.0 (2) | `[12,0,0]` | −0.050 | +9.0 (0, +20; 1) | +18.7 (+7.5, +52.1) |
| `SSP5-8.5` / `F4` (`0.25 Sv`, high MICI) | −0.97 | 0.0 (2) | `[4,0,0]` | −0.050 | +7.0 (−2, +13; 1) | +23.9 (+9.6, +66.6) |
| `SSP5-8.5` / `F4 + LH` | −1.07 | 0.0 (2) | `[11,0,0]` | −0.070 | +10.0 (−3, +19; 1) | +35.3 (+14.2, +98.5) |
| `SSP5-8.5` / `F3a × 1.5 ITCZ` | −0.69 | +82.0 (2) | `[12,0,0]` | −0.040 | +5.0 (0, +21; 2) | +23.7 (+9.5, +66.2) |
| `SSP5-8.5` / `F3a × 2.0 ITCZ` | −0.69 | +82.0 (2) | `[12,0,0]` | −0.050 | +10.0 (0, +23; 3) | +31.7 (+12.7, +88.3) |
| `SSP5-8.5` / `F5` (`0.50 Sv`, stress) | −2.07 | >2100 (3) | `[47,25,36]` | −0.110 | +7.5 (−5, +22; 2) | +47.8 (+19.2, +133.2) |

*Note: `ΔT` columns report cross-model **medians**; exact `dip <1σ` counts are ordered `[ACCESS-CM2_3m, CanESM5-1_1m, CanESM5_3m]`. Because `CESM2` produces a strong `−0.230 K / 0.1 Sv` `eq_ew` response, cross-model **`eq_ew` means are nearly `2×` more negative than medians** (e.g., `SSP3-7.0` `F3a`: `−0.030` med vs `−0.060 K` mean; `F3a + LH`: `−0.040` vs `−0.100 K`; `SSP5-8.5` `F3b`: `−0.050` vs `−0.090 K`; `F4`: `−0.050` vs `−0.100 K`; `F5`: `−0.110` vs `−0.230 K`). `SO40` is nearly symmetric (e.g., `F3a`: `−0.69` med vs `−0.72 K` mean; `F5`: `−2.07` vs `−2.15 K`). Exact `SSP1-2.6`/`SSP2-4.5` rows also live in `results_summary.json`.*

---

## 5. Figures

- `fig1_cmip6_baseline.png`: CMIP6 MMM SO≤40°S vs global ocean SST, 20-yr warming-rate ratio lag, `Niño3−Niño4`, and basin-wide `EastEq−WestEq` with CMIP6 `piControl` and `CESM2-LENS` `1σ` thresholds.
- `fig2_sofia_validation.png`: SOFIA `0.1 Sv` 8-model `tas` vs 3-model true-SST vs `ACCESS-CM2 antwater-lh`, `Niño3−Niño4` (4/8 < 0) vs `EastEq−WestEq` (8/8 < 0) box dependence, `CanESM5` `SST/tas` sea-ice clamping ratio, and `ACCESS-CM2` `antwater-lh / antwater` ratio.
- `fig3_delta_toe_and_lens.png`: `CESM2-LENS` 100-member ToE convergence vs `M=1..100`, and `EastEq−WestEq` transient vs equilibrium-scaled `ΔToE` across scenarios/modifiers.
- `fig4_delta_toe_phase_boundary.png`: Continuous `ΔToE(F_2100)` phase curves (`0 → 0.50 Sv`) for `SO≤40°S` (`k=2`) and `EastEq−WestEq` (`SSP2-4.5/3-7.0/5-8.5`). In panel (b) (and Table 5's negative minimums of `−7/−8 yr`), the `SSP2-4.5` `0.0 → −12.0 yr` drop (`cens = 0 → 6/8` past 2100) and the `SSP5-8.5` high-flux turnover (`+7.0 → +3.5 yr` from `0.35 → 0.50 Sv`, `cens = 1 → 2/8`) arise from **unforced positive early/mid-century internal ENSO noise inside the empirical step kernels `kernel_emp`** (`foci` `mid_20–50 = +0.132`, `gfdl-cm4` `early_0–20 = +0.080`, `access-esm1-5` `early_0–20 = +0.062`, `giss-e2-1-g` fit `RMSE = 0.918 K/0.1 Sv` on a `−0.051 K` late mean, and `canesm5` `mid_20–50 = +0.008 K/0.1 Sv`), which briefly warms `eq_ew` under rapid forcing when crossing `1σ` near 2099 (and leaves an uncensored subset skewed toward negative-wiggle kernels once delayed models exceed 2100).

---

## 6. Assumptions, Limitations & `weakest_step`

- **Hybrid linear-superposition assumption:** Our `ΔToE` estimates combine a multi-model no-meltwater CMIP6 baseline with cold-`piControl` SOFIA `antwater` step-response kernels via Duhamel convolution. As directly demonstrated by `CanESM5-1` `sofia-ssp585-ismip6-water` (`obs/pred_raw = 0.629` SO40, `0.428` glob, `0.306` SEPac in `2081–2100`), warm-background sea-ice reduction damps the per-Sv meltwater cooling in late century under high emissions — though a single realization also carries internal SO/ENSO noise (`±0.08 K` on 20–30 yr means, illustrated by `SSP1-2.6` ratio `1.59`).
- **Internal ENSO noise inside empirical tropical step kernels:** Single-member SOFIA `antwater − piControl` tropical `eq_ew` anomalies contain substantial unforced ENSO variability relative to the weak `−0.03 to −0.23 K/0.1 Sv` forced response (e.g., `giss-e2-1-g` `RMSE = 0.918 K/0.1 Sv` vs `−0.051 K` signal; positive early/mid-century segments in `foci`, `gfdl-cm4`, `access-esm1-5`, and `canesm5`). When convolved with rapid late-century forcing near a `1σ` threshold crossing, those positive segments produce non-physical transient advances (`ΔToE < 0`: down to `−7/−8 yr` in Table 5, `0.0 → −12.0 yr` in `fig4(b)` `SSP2-4.5` with `6/8` censored, and the `+7.0 → +3.5 yr` turnover in `SSP5-8.5` at `0.35 → 0.50 Sv`). Equilibrium-scaled `ΔToE` avoids this transient noise artifact.
- **True-SST vs `tas`:** Only 3 independent SOFIA models (`ACCESS-CM2`, `CanESM5`, `CanESM5-1`; 7 members total) had directly downloadable 2D true `SST` (`tos`/`sst`), vs 8 for ocean-masked `tas`. We strictly avoid applying `tas` directly to SO SST, and avoid assuming `CanESM5`'s `0.426` ratio is universal across models with different sea-ice responses.
- **Single-model latent-heat factor:** `antwater-lh / antwater` (`1.106×` SO40, `1.479×` `eq_ew`) comes from 1 model (`ACCESS-CM2`, 3 paired members).
- **`CESM2-LENS` `TS`:** `TS` includes sea-ice skin T (exact for ice-free tropical Pacific, biased high on `so_40`/`so_45` warming by `+0.90/+1.15 K`).
- **Right-censoring at 2100:** Under `SSP1-2.6` and `SSP2-4.5`, most models have `eq_ew` and `SO40 (k=2)` emergence `>2100`; equilibrium-scaled `ΔToE` provides an asymptotic linear bound (`|ΔT_eq|/(dT/dt)`) rather than a post-2100 coupled simulation.
- **`weakest_step`:** Linear convolution of cold-`piControl` `antwater` step responses (only 3 direct true-SST models for SO, 8 `tas` models with `5–60 yr` noisy equilibration fits for the tropical Pacific, and 1 model for `antwater-lh`) onto warming SSP baselines — compounded by the lack of a multi-model ensemble of fully coupled two-way interactive dynamic ice-sheet–climate ESMs (with realistic basal-melt/calving depth distribution, latent heat, and unbiased ITCZ mean state).

---

## 7. Offline Reproduction Command

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 submission/PC-005111/analyze_all.py \
  --cmip6-dir submission/PC-005111/data/cmip6_series \
  --sofia-dir submission/PC-005111/data/sofia_series \
  --lens-dir submission/PC-005111/data/cesm2lens \
  --outdir submission/PC-005111 && \
python3 submission/PC-005111/ebm_and_checks.py \
  --cmip6-dir submission/PC-005111/data/cmip6_series \
  --sofia-dir submission/PC-005111/data/sofia_series \
  --summary submission/PC-005111/results_summary.json \
  --outdir submission/PC-005111
```

Upstream extraction scripts included in `submission/PC-005111/`: `cmip6_extract.py`, `sofia_extract.py`, `cesm2lens_extract.py`, and `export_bundle.py`.
