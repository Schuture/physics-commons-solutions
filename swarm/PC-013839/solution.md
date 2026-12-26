# Aerosol–Cloud Contribution to the Satellite-Era Extended-Tropics Cloud-Feedback Benchmark (PC-013839)

## Executive Summary

We quantify how much of the 2003–2022 extended-tropics (40°S–40°N) cloud-feedback benchmark of Ma et al. (2026, *npj Clim. Atmos. Sci.*, `10.1038/s41612-026-01339-2`, ResearchSquare preprint `rs-7523727` Fig. S15 / published Fig. 8: observed total **`0.55 ± 0.11`**, low **`0.49 ± 0.10`**, mid **`−0.05 ± 0.01`**, high **`0.11 ± 0.02`** $\text{W m}^{-2}\,\text{K}^{-1}$ at 90% CI; constrained CMIP historical 1986–2005 ranges **`0.69 ± 0.53`**, **`0.56 ± 0.47`**, **`0.23 ± 0.17`**, **`−0.10 ± 0.24`**) arises from aerosol–cloud interactions (ACI), separately for SW and LW and by cloud height, and test whether benchmark agreement survives aerosol removal.

We synthesize **four independent quantitative routes** using real satellite/reanalysis data (NOAA CDR ISCCP-Basic HGM 1983–2017, Zelinka `obs_cloud_kernels4.nc`, Gryspeerdt et al. 2022 MODIS $N_d$ 2003–2020 across 5 algorithms + Aqua/Terra, NOAA CDR AVHRR AOT v04r00 1982–2022, NCEP-1/2, and ERSSTv5/OISSTv2/COBE2), normalized by the observed 3-SST-product 40°S–40°N ocean warming trend over 2003–2022 (**`+0.1358 ± 0.0108 K/decade`**, depressed by the 2020–2022 triple-dip La Niña).

### Headline Result: A Sharp Bifurcation Between Regression/CCF and Bottom-Up Twomey/RFMIP Estimates

| Estimate Class / Route | 40°S–40°N Aerosol Trend ($\text{W m}^{-2}/\text{dec}$) | Implied Bias ($\text{W m}^{-2}\,\text{K}^{-1}$) | Corrected Low-Cloud Feedback (90% CI) | Overlaps Ma Hist. `0.56 ± 0.47`? | $z$-score |
|---|---|---|---|---|---|
| **Park & Soden (2025)** regr. (via Yuan T1) | −0.005 ± 0.015 (CI90) | −0.04 | **+0.53** [+0.38, +0.68] | **Yes** | −0.11 |
| **Ceppi et al. (2026)** aer (0.03±0.03, glob) | +0.030 ± 0.049 (CI90) | +0.22 | **+0.27** [−0.12, +0.65] | **Yes** | −0.80 |
| **Ceppi et al. (2026)** → 40°S–40°N ocn | +0.051 ± 0.083 (CI90) | +0.37 | **+0.11** [−0.54, +0.74] | **Yes** | −0.93 |
| **Route 1: ISCCP × MODIS $N_d$** (panel OLS, Net) | **+0.046 ± 0.005** (SE*) | +0.34 | **+0.14** [+0.01, +0.28] | **Yes** | −1.40 |
| **Route 1: ISCCP × MODIS $N_d$** (panel Terra-IV, Net) | **+0.064 ± 0.011** (SE*) | +0.47 | **+0.01** [−0.19, +0.20] | **Yes (barely)** | −1.77 |
| **Route 2: AVHRR NH−SH** ($N_d$-med EIV) | +0.023 ± 0.050 (CI90) | +0.17 | **+0.32** [−0.07, +0.70] | **Yes** | −0.65 |
| **Route 3: Twomey only** ($T_{\text{atm}}=0.65$, G18) | **+0.231** | +1.70 | **−1.23** [−1.67, −0.87] | **No** | −4.74 |
| **Route 3: Twomey + LWP adj. (−0.15)** | **+0.144** | +1.06 | **−0.59** [−0.92, −0.29] | **No** | −3.32 |
| **Route 3: Twomey + emp. ISCCP LWP/CF** (EIV) | **+0.428** | +3.15 | **−2.70** [−3.52, −2.02] | **No** | −6.05 |
| **Hodnebrog RFMIP** (0.15, glob, via Yuan T1) | +0.150 ± 0.080 (CI90) | +1.10 | **−0.63** [−1.29, −0.01] | **No** | −2.46 |
| **Yuan et al. (2026)** → 40°S–40°N all | **+0.275** | +2.02 | **−1.56** [−2.31, −0.90] | **No** | −4.10 |
| **Yuan et al. (2026)** → 40°S–40°N ocn | **+0.363** | +2.68 | **−2.22** [−3.20, −1.34] | **No** | −4.35 |
| *Non-aerosol confounder:* **Ceppi GHG adj.** | +0.050 ± 0.049 (CI90) | +0.37 | **+0.12** [−0.28, +0.50] | Yes | −1.20 |
| *Combined:* **Ceppi AER + GHG** | +0.080 ± 0.070 (CI90) | +0.59 | **−0.11** [−0.66, +0.43] | Yes | −1.52 |

*\*Panel SEs are whole-region moving-block bootstrap SEs (`bl=12 mo, B=2000`, preserving spatial + temporal correlation) at fixed 2003–2020 `ln(Nd)` trend (`−4.97%/dec`); they do not include cross-algorithm structural spread (`+0.039` to `+0.151 W m⁻²/dec`), `Nd` trend uncertainty (~16% NW-12 SE in 40°S–40°N), or internal-variability uncertainty in `dT` (the Monte Carlo CI propagates `obs` CI + `aer` SE + cross-SST-product spread `max(sd, 0.015)` K/dec). **Verifier refinements (`ver-atmo`):** (i) Exact SW+LW covariance block-boot Net SEs are tighter than the quadrature values above (`low_unobsc` 0.0044/0.0098 vs 0.0050/0.0112, `mid` 0.0030/0.0070 vs 0.0048/0.0111, `high` 0.0031/0.0052 vs 0.0137/0.0213 — 4.1–4.4× tighter, `tot` 0.0070/0.0124 vs 0.0160/0.0251 — 2× tighter), strengthening `mid`/`high` divergence from Ma hist; (ii) scaling to land+ocean (`×0.756`) and Yuan daily $N_d$ (`×2.95/3.87`) preserves the bifurcation (`Route 1 OLS all=+0.035 → +0.23`, `IV all=+0.048 → +0.13`, `OLS all×dailyNd=+0.027 → +0.29`, vs `Route 3 Twomey all×dailyNd=+0.133 → +0.98/K → −0.49`); (iii) Terra-IV has a strong first stage (partial $r=0.3902, N=138{,}344$) and removes random/synoptic retrieval noise, not systematic biases shared across MODIS Aqua/Terra `G18`.*

### Four Core Scientific Conclusions

1. **Benchmark overlap survives only in the weak-aerosol/regression class — and largely because Ma et al.'s constrained historical uncertainty (`±0.47`) is very wide.** Empirical regression/CCF estimates remove **`+0.17` to `+0.47 W m⁻² K⁻¹` (35%–96%!)** of Ma et al.'s `+0.49` low-cloud point estimate, pulling the central estimate down to **`+0.01` to `+0.32 W m⁻² K⁻¹`**. Formal 90% CI overlap with `[+0.09, +1.03]` barely survives (`Route 1 Terra-IV`: upper 95th percentile `+0.20` vs `+0.09`). By contrast, bottom-up Twomey, RFMIP, and Yuan et al. (2026) estimates (`+1.10` to `+2.68 W m⁻² K⁻¹`) **falsify benchmark agreement at $2.5$–$4.7\sigma$**, flipping the implied warming-driven low-cloud feedback strongly negative (`−0.59` to `−2.22 W m⁻² K⁻¹`).
2. **Physical reconciliation of Yuan (2026) vs Ceppi (2026):** Pure Twomey (`1/3` factor in Eq. 8, $T_{\text{atm}}=0.65$) applied to MODIS `G18` $N_d$ gives **`+0.231 W m⁻²/dec`** (40°S–40°N ocn; `+0.198` 60°S–60°N ocn; `+0.129` global 0-land ≈ Hodnebrog RFMIP `0.15`). Adding a strong negative LWP adjustment ($\beta_{\text{LWP}} = -0.36$, literature benchmark value noted below; analytical factor $\frac{1}{3} + \frac{5}{6}(-0.36) = +0.033$) cancels **90%** of the Twomey term, yielding **`+0.023 W m⁻²/dec`** (40°S–40°N ocn; `+0.013` global) — matching Ceppi et al. (`0.03 ± 0.03`) and our Route 1 (`0.046–0.064`). Conversely, passive monthly ISCCP regressions yield *positive* apparent $\partial\ln\text{WP}/\partial\ln N_d = +0.060$ and $\partial\ln\text{CF}/\partial\ln N_d = +0.041$ (meteorological/retrieval confounding), driving Route 3 up to `+0.308` (OLS) / `+0.428` (EIV) $\text{W m}^{-2}/\text{dec}$, matching Yuan et al. (2026)!
3. **By cloud height (SW + LW), ACI does *not* resolve Ma et al.'s `mid` or `high` mismatches.** `Mid`-cloud aerosol Net is near zero (`+0.005 ± 0.005` OLS; `−0.002 ± 0.011` Terra-IV), leaving `mid` OLS corrected at **`−0.09 [−0.15, −0.03]`**, still failing Ma et al.'s historical `+0.23 ± 0.17` (`ov=False, z=−2.92`). `High` clouds show huge opposite-sign SW and LW regression slopes (`SW +2.77/+4.92`, `LW −2.43/−4.14` per $\ln N_d$, reflecting convective/ice-masking residual) that cancel strongly in Net (`−0.017 ± 0.014` OLS; `−0.039 ± 0.021` Terra-IV), shifting corrected high-cloud feedback *away* from Ma's historical `−0.10 ± 0.24` (`+0.24` / `+0.40`, `z=+1.88 / +2.28`).
4. **Confounding & period mismatch invalidate treating 1986–2005 and 2003–2022 as comparable aerosol regimes.** Spatial trend confounding across 40°S–40°N (`2003–2020`, $N=821$) is strong (**`r(dSST, dlnNd) = −0.489`**), and drift-canceled AVHRR `NH40−SH40` AOT reveals a flat 1986–2005 trend (`−1.24 ± 3.24%/dec`, Pinatubo masked) vs rapid NH cleaning in 2003–2017 (`−21.29 ± 2.98%/dec`) and 2003–2022 (`−17.57 ± 3.44%/dec`). Additionally, Ceppi et al. (2026)'s **GHG rapid adjustment** (`+0.05 ± 0.03 W m⁻²/dec`) is even larger than their aerosol term.

**Verdict justification (`partial`, not `result`):** We bound the aerosol–cloud contribution across 4 independent routes, reconcile Yuan vs Ceppi vs RFMIP analytically, quantify SW+LW by cloud height with whole-region block-bootstrap SEs and same-day Terra-IV, diagnose AVHRR sensor drift and `r(dSST, dlnNd) = −0.489` confounding, and test Ma et al.'s benchmark sensitivity to the 2020–2022 La Niña. We mark `partial` because raw `MCD06COSP_M3_MODIS` (2003–2022) monthly histograms and `CAMS-EAC4` sulfate AOD were unavailable login-free, ISCCP-HGM ends June 2017, Gryspeerdt $N_d$ ends December 2020, and Ma et al. (2026) extract the 2003–2022 cloud change via a Linear Inverse Model (LIM) rather than simple linear OLS trends.

---

## 1. Observed SST Warming, Area Fractions, and MODIS $N_d$ Trends

### 40°S–40°N Ocean SST Warming Trend (K/decade)
| Window | ERSSTv5 | OISSTv2 | COBE2 | 3-Product Mean ± SD | Note |
|---|---|---|---|---|---|
| 1986–2005 | +0.1090 | +0.1220 | +0.1606 | **+0.1306 ± 0.0269** | Ma et al. historical period |
| 2003–2017 | +0.2011 | +0.1728 | +0.1944 | **+0.1894 ± 0.0148** | ISCCP × $N_d$ overlap |
| 2003–2020 | +0.1874 | +0.1543 | +0.1776 | **+0.1731 ± 0.0170** | Full Gryspeerdt $N_d$ era |
| **2003–2022** | +0.1458 | +0.1243 | +0.1373 | **+0.1358 ± 0.0108** | Ma et al. satellite window (La Niña dip; $\Delta T = +0.2716$ K) |
| 2003–2024 | +0.1944 | +0.1242 | +0.1811 | **+0.1666 ± 0.0373** | Post-La-Niña rebound |

*Domain area fractions:* 40°S–40°N total = `0.643`, ocean = `0.486` (ocean share within 40°S–40°N = `0.756`), 60°S–60°N ocean = `0.652`.

### Gryspeerdt et al. (2022) MODIS $N_d$ Trends (Latitude Orientation Verified)
*Important data-QC catch:* Raw CEDA files store arrays as `(time, lon, lat)` with the latitude axis inverted relative to `f["lat"]`. After flipping `axis=1` (documented in `scripts/provenance/build_modis_nd.py`), `r(Nd_G18, ocean_frac) = −0.778` at `shift=0` (clean land–ocean contrast and exact Jan/Jul solar-zenith mask).

- **Relative trends (`%/decade`, NW-12 SE, 2003–2020):**
  - `lnNd_G18_37_A` (Aqua): 40°S–40°N **`−4.97 ± 0.81`**, NH 0–40°N **`−7.17 ± 0.83`**, SH 40°S–0° **`−3.12 ± 0.92`** (`NH − SH = −4.05%/dec`).
  - Algorithm spread (40°S–40°N, 2003–2020): `BR17 −5.62 ± 0.79`, `Z18 −5.05 ± 0.73`, `Q06 −4.62 ± 0.79`, unfiltered `all_37 −5.10 ± 0.56`; Terra `G18 −3.51 ± 0.93`.
  - Split-half 2-day Aqua convergence (40°S–40°N): days `[4,19]` **`−5.47 ± 0.96`** vs days `[11,26]` **`−5.46 ± 0.76`** %/dec.
  - 2003–2017 (`G18` Aqua): 40°S–40°N `−3.67 ± 0.72`, NH `−5.94 ± 1.00`, SH `−1.76 ± 0.67` (weaker than 2003–2020 because 2018–2020 saw sharp Asian/shipping declines).
- **Absolute `Nd_G18_37_A` (`cm⁻³/dec`, 2003–2020) vs Yuan et al. (2026, 2003–2023):**
  - 60°S–60°N oceans: **−3.87 ± 0.43** (Yuan: −2.95 ± 0.23); North Pacific (10–50°N): **−6.36 ± 0.81** (Yuan: −4.83 ± 0.53); North Atlantic (10–50°N): **−10.76 ± 0.99** (Yuan: −8.15 ± 0.81). Ratio of 40°S–40°N to 60°S–60°N `ln(Nd)` trend = **`1.1013`**.

*(Note: 4-day-per-month sampling `[4, 11, 19, 26]` is higher-magnitude than Yuan's full daily 2003–2023 record; see [fig2_nd_and_avhrr_timeseries.png](figures/fig2_nd_and_avhrr_timeseries.png).)*

---

## 2. Route 1: Direct ISCCP-HGM × MODIS $N_d$ CCF Regression (SW & LW, By Cloud Height)

### Whole-Region Panel Moving-Block Bootstrap (`bl=12 mo`, `B=2,000`, 40°S–40°N ocean, 2003–2017 fit × 2003–2020 `lnNd` trend `−4.97%/dec`)
Controlling for 6 NCEP-1 + ERSSTv5 meteorological CCFs (deseasonalized, linearly detrended), with **same-day Terra-vs-Aqua IV** (days `[4, 19]`):

| Cloud Band & Flux | Panel OLS $\beta_{\ln N_d}$ ± SE | Aerosol ($\text{W m}^{-2}/\text{dec}$) | Terra-IV $\beta_{\ln N_d}$ ± SE | Terra-IV Aerosol ($\text{W m}^{-2}/\text{dec}$) |
|---|---|---|---|---|
| `low_unobsc` SW | −1.04 ± 0.10 | **+0.052 ± 0.005** | −1.43 ± 0.22 | **+0.071 ± 0.011** |
| `low_unobsc` LW | +0.11 ± 0.01 | **−0.005 ± 0.001** | +0.15 ± 0.03 | **−0.007 ± 0.001** |
| `low_raw` SW | −1.72 ± 0.11 | +0.086 ± 0.005 | −2.62 ± 0.27 | +0.130 ± 0.014 |
| `low_raw` LW | +0.20 ± 0.01 | −0.010 ± 0.001 | +0.30 ± 0.03 | −0.015 ± 0.002 |
| `mid` SW | −0.04 ± 0.09 | +0.002 ± 0.005 | +0.24 ± 0.21 | −0.012 ± 0.011 |
| `mid` LW | −0.07 ± 0.03 | +0.003 ± 0.002 | −0.20 ± 0.07 | +0.010 ± 0.004 |
| `high` SW | +2.77 ± 0.21 | **−0.138 ± 0.011** | +4.92 ± 0.32 | **−0.245 ± 0.016** |
| `high` LW | −2.43 ± 0.17 | **+0.121 ± 0.009** | −4.14 ± 0.29 | **+0.206 ± 0.014** |
| `tot` (= `low_raw+mid+high`) SW | +1.00 ± 0.27 | −0.050 ± 0.013 | +2.54 ± 0.40 | −0.126 ± 0.020 |
| `tot` LW | −2.29 ± 0.18 | +0.114 ± 0.009 | −4.05 ± 0.30 | +0.201 ± 0.015 |

*Exact accounting:* `low_raw` Net (`+0.076`) + `mid` Net (`+0.005`) + `high` Net (`−0.017`) = **`+0.064`** (`tot` OLS Net); `low_unobsc` Net (`+0.046` OLS, `+0.064` Terra-IV) differs from `low_raw` because Scott Eq. (4) removes apparent high-cloud overlap changes.
*Block-length convergence (`low_unobsc` SW):* `bl=1, 3, 6, 12, 24 mo` give OLS SE = `0.104, 0.107, 0.110, 0.101, 0.084` and Terra-IV SE = `0.232, 0.245, 0.245, 0.218, 0.210` — flat and converged.
*Why same-day Terra-IV beats Aqua split-half IV:* Monthly correlation of **same-day** `r(Aqua_4/19, Terra_4/19) = 0.555` vs **different-day** `r(Aqua_4/19, Aqua_11/26) = 0.122` (synoptic weather noise!), explaining why different-day split-half IV produces noisy weak-instrument CIs (`+0.027 ± 0.334` CI90) whereas same-day Terra-IV is sharply identified.

### Implied Ma et al. (2026) Benchmark Test by Cloud Height (Panel Block-Bootstrap, Net SW+LW, $\Delta T = 0.1358$ K/dec)
| Level | Est. | Aer. Net ($\text{W m}^{-2}/\text{dec}$) | Bias (`/K`) | Corrected (90% CI) | Ma Hist. Constr. | Overlap? | $z$ |
|---|---|---|---|---|---|---|---|
| `low` (`low_unobsc`) | OLS | +0.046 ± 0.005 | +0.34 | **+0.14** [+0.01, +0.28] | +0.56 ± 0.47 | Yes | −1.40 |
| `low` (`low_unobsc`) | Terra-IV | +0.064 ± 0.011 | +0.47 | **+0.01** [−0.19, +0.20] | +0.56 ± 0.47 | Yes | −1.77 |
| `mid` | OLS | +0.005 ± 0.005 | +0.04 | **−0.09** [−0.15, −0.03] | +0.23 ± 0.17 | **No** | −2.92 |
| `mid` | Terra-IV | −0.002 ± 0.011 | −0.01 | **−0.04** [−0.17, +0.10] | +0.23 ± 0.17 | Yes | −2.00 |
| `high` | OLS | −0.017 ± 0.014 | −0.13 | **+0.24** [+0.07, +0.41] | −0.10 ± 0.24 | Yes | +1.88 |
| `high` | Terra-IV | −0.039 ± 0.021 | −0.28 | **+0.40** [+0.14, +0.67] | −0.10 ± 0.24 | Yes (touch) | +2.28 |
| `tot` | OLS | +0.064 ± 0.016 | +0.47 | **+0.07** [−0.18, +0.31] | +0.69 ± 0.53 | Yes | −1.74 |
| `tot` | Terra-IV | +0.075 ± 0.025 | +0.55 | **−0.01** [−0.36, +0.33] | +0.69 ± 0.53 | Yes | −1.81 |

### Structural Algorithm & Specification Checks (Grid-Cell Mean, `low_unobsc` SW, 40°S–40°N)
Across single-algorithm 3.7 µm Aqua retrievals, `G18` yields `+0.051` ($\beta=-0.961$, Terra-IV `+0.093`), `BR17` `+0.039` (`−0.658`), `Z18` `+0.072` (`−1.346`), `Q06` `+0.100` (`−2.008`), unfiltered `all_37` `+0.151` (`−2.825`), and Terra `G18` `+0.024` (`−0.362`). Specification checks (`G18`): omitting meteorology inflates **+85%** (`+0.095`), non-detrended `+0.047`, NCEP-2 meteo `+0.044`, and projecting with the 2003–2017 `Nd` trend gives `+0.035`. Notice that structural algorithm spread (`+0.039` to `+0.151`) is **10× larger** than the sampling SE (`±0.005`–`0.011`), highlighting retrieval selection as the dominant regression uncertainty!

*Full 7-CCF ISCCP 2003–2017 reconstruction (40°S–40°N `low_unobsc` SW):* SST `+0.185`, EIS `+0.017`, $T_{\text{adv}}$ `−0.008`, $\text{RH}_{700}$ `−0.129`, $\omega_{700}$ `−0.020`, WS `+0.018`, `ln(Nd)` **`+0.035`** (total recon `+0.098` vs observed ISCCP `+0.003 ± 0.268`).

---

## 3. Route 2 (AVHRR AOT Drift Audit) & Route 3 (Bottom-Up Twomey + Adjustments)

### AVHRR-AOT v04r00 Sensor-Drift Artifact & `NH40 − SH40` Differential
Inspection of annual ocean-mean AVHRR-AOT v04r00 reveals an unphysical **~85% jump between 1994 and 1995** (NOAA-11 → NOAA-14 switch), spurious **SH `+52.4 ± 3.1%/dec`** upward drift during 2003–2017 (vs NH `+31.1 ± 3.3%/dec`), and a sharp drop over 2020–2022 (`2013–22`: NH `−46.0%`, SH `−41.0%/dec`). Taking the **drift-canceled hemispheric differential `NH40 − SH40`** removes common orbital/calibration drift:
- **1986–2005 (Pinatubo 1991–93 masked):** **`−1.24 ± 3.24%/dec`** (statistically flat!).
- **2003–2017:** **`−21.29 ± 2.98%/dec`** (strong NH cleaning!).
- **2003–2022:** **`−17.57 ± 3.44%/dec`**.
- **2013–2022:** `−5.02 ± 9.97%/dec` (noisy post-2020 transition).

Multiplying `d(NH−SH)/dt` (scaled to 40°S–40°N `d_aot_drift_canceled = −0.0878/dec`) by empirical `dlnNd/dlnAOT = +0.107` and Route 1 Terra-IV sensitivity yields **`+0.023 W m⁻²/dec`** (`+0.17/K`, Route 2 mediated EIV; unmediated direct `AOT` sensitivity gives `+0.079 W m⁻²/dec`). Over 1986–2005 (no Pinatubo), `beta_AOT` is noisy (`−0.44 ± 0.87`), reflecting pre-MODIS uncertainty.

### Route 3: Yuan et al. (2026) Eq. (8) Twomey + LWP/CF Adjustments (`G18`, 2003–2020 `Nd` Trend)
| Scenario ($T_{\text{atm}}=0.65$ unless noted) | $\beta_{\text{LWP}}$ | $\beta_{\text{CF}}$ | 40°S–40°N ocn | 60°S–60°N ocn | Global (0-land) |
|---|---|---|---|---|---|
| Pure Twomey ($T_{\text{atm}}=0.55 / 0.65 / 0.75$) | 0.00 | 0.00 | +0.196 / **+0.231** / +0.267 | +0.168 / **+0.198** / +0.229 | +0.109 / **+0.129** / +0.149 |
| Twomey + moderate neg. LWP adj. | −0.15 | 0.00 | **+0.144** | +0.124 | +0.081 |
| **Twomey + strong neg. LWP adj.** | **−0.36** | 0.00 | **+0.023** | **+0.020** | **+0.013** |
| Twomey + emp. ISCCP LWP/CF (OLS) | +0.060 | +0.041 | +0.308 | +0.266 | +0.173 |
| Twomey + emp. ISCCP LWP/CF (EIV) | +0.156 | +0.105 | **+0.428** | +0.372 | +0.243 |
| Twomey + positive CF adj. (0.15, 0 LWP) | 0.00 | +0.15 | +0.384 | +0.337 | +0.220 |

*Algorithm spread for pure Twomey (40°S–40°N ocn):* `Q06 +0.221`, `G18 +0.231`, `Z18 +0.237`, `all_37 +0.240`, `BR17 +0.275`, Terra `G18 +0.186` $\text{W m}^{-2}/\text{dec}$. Note that pure Twomey global (0-land) `+0.129` closely matches Hodnebrog et al.'s RFMIP 4-model mean (`+0.15`), while $\beta_{\text{LWP}} = -0.36$ reduces it to `+0.013`–`+0.023`, matching Ceppi et al. (2026)'s `0.03 ± 0.03`! *(Analytical check: $\frac{1}{3} + \frac{5}{6}(-0.36) = +0.033$, exactly 10% of the pure Twomey coefficient $\frac{1}{3}$.)*

---

## 4. Trend Confounding, La Niña Window Sensitivity, and Period Mismatch (1986–2005 vs 2003–2022)

- **Spatial trend confounding (40°S–40°N, 2003–2020, $N=821$):** **`r(dSST, dlnNd) = −0.489`**, `r(dSST, dEIS) = −0.261`, `r(dEIS, dlnNd) = +0.224`, `r(dlnNd, dlnAOT_raw) = +0.283`. Regions that warmed fastest (North Pacific, North Atlantic) also experienced the steepest $N_d$ declines (see [fig1_trends_and_sensitivity.png](figures/fig1_trends_and_sensitivity.png)), creating acute attribution collinearity in any trend-based method.
- **2020–2022 triple-dip La Niña denominator sensitivity ($\text{W m}^{-2}\,\text{K}^{-1}$):**
  | Estimate | `2003–22` (0.136) | `2003–24` (0.167) | `2003–20` (0.173) | `2003–17` (0.189) |
  |---|---|---|---|---|
  | Ceppi (0.03) | +0.22 | +0.18 | +0.17 | +0.16 |
  | Route 1 OLS (SW) | +0.38 | +0.31 | +0.30 | +0.27 |
  | Route 3 Twomey | +1.70 | +1.39 | +1.34 | +1.22 |
  | Yuan scaled 40°S–40°N ocn | +2.68 | +2.18 | +2.10 | +1.92 |
  Even removing the La Niña dip (`2003–17`, `0.189 K/dec`), Yuan-scaled and pure-Twomey aerosol biases (`+1.22` to `+1.92 W m⁻² K⁻¹`) remain 2.5–3.9× larger than Ma et al.'s entire `+0.49` low-cloud signal!
- **ISCCP secular-trend caveat (`1986–2005` vs `2003–2017`):** Unadjusted ISCCP-HGM `1986–2005` trends yield unphysically large `low_unobsc` Net (`+0.760 ± 0.234 W m⁻²/dec`, `+5.82 W m⁻² K⁻¹` without Pinatubo; `+0.800` / `+6.13` with Pinatubo) due to well-known ISCCP viewing-angle/calibration drifts, and Pinatubo (1991–1993) shifts `low_raw` Net from `+0.213` to `+0.354` and `tot` Net from `+0.201` to `+0.492 W m⁻²/dec`. We therefore use ISCCP strictly for deseasonalized/detrended monthly CCF regressions, not for unadjusted decadal cloud-trend validation.
- **Ma et al. (2026) wording vs exact overlap:** In the ResearchSquare preprint (`rs-7523727`, line 340), Ma et al. state the constrained historical feedback *"closely overlaps with that for the weak middle (0.23±0.17) and high (-0.1±0.24 W m-2 K-1) cloud feedback."* Numerically, however, `mid` historical (`[+0.06, +0.40]`) and observed (`[−0.06, −0.04]`) do **not** overlap (0.10 gap), and `high` barely touches (`[−0.34, +0.14]` vs `[+0.09, +0.13]`) with opposite-sign means.

See [fig3_ma2026_benchmark_test.png](figures/fig3_ma2026_benchmark_test.png) for the complete comparison across all 14 routes/scenarios.

---

## 5. Limitations, Remaining Open Aspects (`still_open`), and Data Provenance

- **Remaining open aspects:** (1) Repeating Route 1 directly on 2003–2024 `MCD06COSP_M3_MODIS` histograms + `CAMS-EAC4` sulfate AOD + ERA5 meteorology (matching Ma et al.'s exact sensor and period, and extending past 2020 with updated MODIS $N_d$). (2) Applying the aerosol removal **inside** Ma et al.'s Linear Inverse Model (LIM) rather than dividing linear decadal aerosol trends by linear SST trends. (3) Resolving the physical sign and magnitude of liquid-water-path ($\beta_{\text{LWP}}$) and cloud-fraction ($\beta_{\text{CF}}$) adjustments in marine warm clouds — this single parameter (`−0.36` vs `≥ 0`) accounts for nearly the entire 10× divergence between Ceppi et al. (2026) and Yuan et al. (2026) and determines whether Ma et al.'s validation benchmark passes or fails. (4) Controlling for Ma et al.'s historical vs satellite aerosol-emission trend mismatch (flat `1986–2005` vs sharply negative `2003–2022` `NH40−SH40` AOT) in CMIP historical ensembles using single-forcing (`hist-aer`, `hist-GHG`) experiments.
- **Offline Reproduction:** Run `bash submission/PC-013839/reproduce.sh` (1 CPU core, offline from `submission/PC-013839/data/`, ~4.5 min) to regenerate all JSON tables in `outputs/` and all 3 PNG figures in `figures/`.
- **Citations opened (access level stated):**
  - Full text: Ma et al. (2026), *npj Clim. Atmos. Sci.*, `10.1038/s41612-026-01339-2` (ResearchSquare preprint `10.21203/rs.3.rs-7523727/v1` PDF — Fig. S15 corresponds to published Fig. 8); Yuan et al. (2026), *Nat. Commun.* 17:6322 (`10.1038/s41467-026-72926-3`, NOAA IR `noaa/75820`); Ceppi et al. (2026), *ACP* 26:4153–4171 (`acp-26-4153-2026.html`); Zelinka et al. (2026), *Commun. Earth Environ.* 7:615 (`10.1038/s43247-026-03461-8`, NOAA IR `noaa/75724`).
  - Secondary benchmark values quoted via Yuan et al. (2026) Table 1: Park & Soden (regression −0.004 to −0.006, 5 RFMIP models 0.14), Hodnebrog et al. (4 models 0.15), Raghuraman et al. (RFMIP 0.06).
  - Sensitivity benchmark note: $\beta_{\text{LWP}}=-0.36$ is included as a strong-negative-LWP sensitivity benchmark (Gryspeerdt et al. 2019 value; that paper was not separately opened, though `acp-26-4153-2026` cites Gryspeerdt and the CEDA Gryspeerdt et al. 2022 MODIS $N_d$ dataset was directly analyzed).
- **Web searches recorded:** Queries for `s41612-026-01339-2` Ma 2026, `s41467-026-72926-3` Yuan 2026, `acp-26-4153-2026` Ceppi 2026, `s43247-026-03461-8` Zelinka 2026, `CEDA Gryspeerdt 2022 MODIS Nd`, `NOAA CDR ISCCP-Basic HGM`, `NOAA CDR AVHRR AOT v04r00`, and `NOAA PSL ERSST OISST COBE2 NCEP`. Zenodo (403 anti-bot challenge) and Nature publisher HTML (503) were skipped per rules.
