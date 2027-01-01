# Aerosol–Cloud Contribution to the Satellite-Era Extended-Tropics Cloud-Feedback Benchmark (PC-013839)

## Executive Summary

We quantify how much of the 2003–2022 extended-tropics (40°S–40°N) cloud-feedback benchmark of Ma et al. (2026, *npj Clim. Atmos. Sci.*, `10.1038/s41612-026-01339-2`, ResearchSquare preprint `rs-7523727` Fig. S15 / published Fig. 8: observed total **`0.55 ± 0.11`**, low **`0.49 ± 0.10`**, mid **`−0.05 ± 0.01`**, high **`0.11 ± 0.02`** $\text{W m}^{-2}\,\text{K}^{-1}$ at 90% CI; constrained CMIP historical 1986–2005 ranges **`0.69 ± 0.53`**, **`0.56 ± 0.47`**, **`0.23 ± 0.17`**, **`−0.10 ± 0.24`**) arises from aerosol–cloud interactions (ACI), separately for SW and LW and by cloud height, and test whether benchmark agreement survives aerosol removal.

We synthesize **four independent quantitative routes** using real satellite/reanalysis data (NOAA CDR ISCCP-Basic HGM 1983–2017, Zelinka/Zhou `obs_cloud_kernels4.nc`, Gryspeerdt et al. 2022 MODIS $N_d$ 2003–2020 across 5 sampling algorithms + Aqua/Terra, NOAA CDR AVHRR AOT v04r00 1982–2022, NCEP-1/2, and ERSSTv5/OISSTv2/COBE2), normalized by the observed 3-SST-product 40°S–40°N ocean warming trend over 2003–2022 (**`+0.1358 ± 0.0108 K/decade`**, depressed by the 2020–2022 triple-dip La Niña).

### Headline Result: Benchmark Survival Depends on Both Estimation Method and Droplet-Number Retrieval

Across methods, estimates split sharply between empirical regression/CCF approaches and bottom-up Twomey/RFMIP/Yuan approaches. Within the direct ISCCP × MODIS $N_d$ regression (Route 1), **formal 90% CI overlap with Ma et al.'s historical low-cloud range (`0.56 ± 0.47`, `[+0.09, +1.03]`) holds only for the stricter retrieval-screened datasets (`BR17` OLS/IV, `G18` OLS/IV, `Z18` OLS, and standalone Terra `G18` OLS)**, whereas `Z18` Terra-IV, minimally screened `Q06` (OLS/IV), and unfiltered `all_37` (OLS/IV) yield negative corrected low-cloud feedbacks (`−0.16` to `−0.79 W m⁻² K⁻¹`) outside `[+0.09, +1.03]`, even after adding `ln(Nd)` trend uncertainty. Physical validation against aircraft data (Gryspeerdt et al., 2022) and our empirical cloud-fraction/optical-depth bias diagnostic (Section 2) justify preferring `G18` (bracketed by `BR17`) over `Q06` and unfiltered `all_37`, because unscreened retrievals suffer broken-cloud/thin-cloud retrieval biases that artificially steepen passive regression slopes; however, screening introduces its own sampling trade-offs, so retrieval choice remains a dominant structural uncertainty omitted from single-retrieval 90% intervals.

| Estimate Class / Route (40°S–40°N unless noted) | Aerosol Trend ($\text{W m}^{-2}/\text{dec}$) | Implied Bias ($\text{W m}^{-2}\,\text{K}^{-1}$) | Corrected Low-Cloud Feedback: Fixed-$N_d$-Trend 90% CI* | +$N_d$-Trend SE 90% CI | Overlaps `0.56 ± 0.47`? | $z$-score (fixed / +tr) |
|---|---|---|---|---|---|---|
| **Park & Soden (2025)** regr. (via Yuan T1) | −0.005 ± 0.015 (CI90) | −0.04 | **+0.53** [+0.38, +0.68] | — | **Yes** | −0.11 |
| **Ceppi et al. (2026)** aer (0.03±0.03, glob) | +0.030 ± 0.049 (CI90) | +0.22 | **+0.27** [−0.12, +0.65] | — | **Yes** | −0.80 |
| **Ceppi et al. (2026)** → 40°S–40°N ocn | +0.051 ± 0.083 (CI90) | +0.37 | **+0.11** [−0.54, +0.74] | — | **Yes** | −0.93 |
| **Route 1: BR17** (`G18`+$r_e$-stack, OLS Net) | **+0.029 ± 0.003** | +0.22 | **+0.27** [+0.15, +0.39] | [+0.14, +0.40] | **Yes / Yes** | −0.98 / −0.97 |
| **Route 1: BR17** (`G18`+$r_e$-stack, Terra-IV Net) | **+0.044 ± 0.008** | +0.32 | **+0.16** [+0.00, +0.31] | [−0.02, +0.33] | **Yes / Yes** | −1.32 / −1.31 |
| **Route 1: G18** (preferred screened, OLS Net) | **+0.046 ± 0.004** | +0.34 | **+0.14** [+0.01, +0.27] | [−0.02, +0.30] | **Yes / Yes** | −1.40 / −1.38 |
| **Route 1: G18** (preferred screened, Terra-IV Net) | **+0.064 ± 0.010** | +0.47 | **+0.01** [−0.17, +0.19] | [−0.22, +0.22] | **Yes (barely) / Yes** | −1.78 / −1.73 |
| **Route 1: Z18** (`G18`+cores, OLS Net) | **+0.063 ± 0.005** | +0.46 | **+0.02** [−0.12, +0.16] | [−0.17, +0.20] | **Yes (barely) / Yes** | −1.79 / −1.75 |
| **Route 1: Z18** (`G18`+cores, Terra-IV Net) | **+0.110 ± 0.011** | +0.81 | **−0.33** [−0.57, −0.11] | [−0.65, −0.05] | **No / No** | −2.79 / −2.62 |
| **Route 1: Q06** (minimal filter, OLS Net) | **+0.087 ± 0.005** | +0.64 | **−0.16** [−0.34, +0.00] | [−0.42, +0.08] | **No / No** | −2.37 / −2.23 |
| **Route 1: Q06** (minimal filter, Terra-IV Net) | **+0.095 ± 0.009** | +0.70 | **−0.22** [−0.43, −0.03] | [−0.52, +0.05] | **No / No** | −2.50 / −2.33 |
| **Route 1: all_37** (unfiltered, OLS Net) | **+0.145 ± 0.006** | +1.07 | **−0.59** [−0.84, −0.37] | [−0.92, −0.30] | **No / No** | −3.59 / −3.36 |
| **Route 1: all_37** (unfiltered, Terra-IV Net) | **+0.172 ± 0.010** | +1.27 | **−0.79** [−1.10, −0.53] | [−1.19, −0.45] | **No / No** | −4.04 / −3.72 |
| **Route 2: AVHRR NH−SH** ($N_d$-med EIV) | +0.023 ± 0.050 (CI90) | +0.17 | **+0.32** [−0.07, +0.70] | — | **Yes** | −0.65 |
| **Route 3: Twomey only** ($T_{\text{atm}}=0.65$, G18) | **+0.231** | +1.70 | **−1.23** [−1.67, −0.87] | — | **No** | −4.74 |
| **Route 3: Twomey + LWP adj. (−0.15)** | **+0.144** | +1.06 | **−0.59** [−0.92, −0.29] | — | **No** | −3.32 |
| **Route 3: Twomey + emp. ISCCP LWP/CF** (EIV) | **+0.428** | +3.15 | **−2.70** [−3.52, −2.02] | — | **No** | −6.05 |
| **Hodnebrog RFMIP** (0.15, glob, via Yuan T1) | +0.150 ± 0.080 (CI90) | +1.10 | **−0.63** [−1.29, −0.01] | — | **No** | −2.46 |
| **Yuan et al. (2026)** → 40°S–40°N all | **+0.275** | +2.02 | **−1.56** [−2.31, −0.90] | — | **No** | −4.10 |
| **Yuan et al. (2026)** → 40°S–40°N ocn | **+0.363** | +2.68 | **−2.22** [−3.20, −1.34] | — | **No** | −4.35 |
| *Non-aerosol confounder:* **Ceppi GHG adj.** | +0.050 ± 0.049 (CI90) | +0.37 | **+0.12** [−0.28, +0.50] | — | Yes | −1.20 |
| *Combined:* **Ceppi AER + GHG** | +0.080 ± 0.070 (CI90) | +0.59 | **−0.11** [−0.66, +0.43] | — | Yes | −1.52 |

*\*Uncertainty accounting for Route 1: Panel SEs are whole-region moving-block bootstrap SEs (`bl=12 mo, B=2000`, preserving spatial + temporal correlation and exact SW+LW covariance). The "Fixed-$N_d$-Trend 90% CI" propagates Ma et al.'s observed low-cloud CI (`±0.10`), the panel-slope bootstrap SE at fixed 2003–2020 `ln(Nd)` trend, and cross-SST-product spread `max(sd, 0.015)` K/dec; **it omits both droplet-number retrieval-choice uncertainty and droplet-trend uncertainty**. The "+$N_d$-Trend SE 90% CI" additionally propagates the Newey-West 12-lag SE of the 2003–2020 `ln(Nd)` trend (~11–17% relative SE across Aqua retrievals), but still reflects a single retrieval rather than cross-retrieval structural spread (`+0.029` to `+0.172 W m⁻²/dec` across panel OLS/IV). Scaling to 40°S–40°N land+ocean (`×0.756`, assuming zero land ACI) and to Yuan et al.'s daily-$N_d$ trend amplitude (`×2.95/3.87 = ×0.762`) preserves the Route 1 (`G18`) vs Route 3 bifurcation (`G18` OLS all = `+0.035 → +0.23`, IV all = `+0.048 → +0.13`, OLS all×daily$N_d$ = `+0.027 → +0.29`, vs Route 3 Twomey all×daily$N_d$ = `+0.133 → +0.98/K → −0.49`), while unfiltered `all_37` remains outside `[+0.09, +1.03]` even under zero-land scaling (`−0.33 [−0.58, −0.10]` OLS, `−0.48 [−0.79, −0.22]` IV).*

### Four Core Scientific Conclusions

1. **Benchmark overlap survives only for a subset of regression/CCF estimates — specifically the more strictly screened $N_d$ retrievals — and largely because Ma et al.'s constrained historical uncertainty (`±0.47`) is very wide.** With the preferred `G18` retrieval (or `BR17`), Route 1 removes `+0.22` to `+0.47 W m⁻² K⁻¹` (44%–96%) of Ma et al.'s `+0.49` low-cloud point estimate, lowering the central estimate to `+0.01` to `+0.27 W m⁻² K⁻¹`; formal 90% CI overlap with `[+0.09, +1.03]` survives (`G18` Terra-IV upper 95th percentile `+0.19` fixed-trend / `+0.22` with `ln(Nd)`-trend SE vs `+0.09`). However, `Z18` Terra-IV (`−0.33`), minimally filtered `Q06` (`−0.16` OLS / `−0.22` Terra-IV), and unfiltered `all_37` (`−0.59` OLS / `−0.79` Terra-IV) fall outside `[+0.09, +1.03]` even when `ln(Nd)`-trend SE is propagated. Likewise, bottom-up Twomey, RFMIP, and Yuan et al. (2026) estimates (`+1.10` to `+2.68 W m⁻² K⁻¹`) **falsify benchmark agreement at $2.5$–$4.7\sigma$**, flipping the implied warming-driven low-cloud feedback strongly negative (`−0.59` to `−2.22 W m⁻² K⁻¹`).
2. **Physical justification for preferring `G18`/`BR17` over `Q06`/`all_37` — and reconciliation of Yuan (2026) vs Ceppi (2026):**
   - *Retrieval screening in Route 1:* Although all five Aqua retrievals yield nearly identical 2003–2020 `ln(Nd)` trends (`−4.62%` to `−5.62%/dec`), their passive regression slopes $\beta_{\ln N_d}$ vary 5.5× (`−0.52` `BR17` to `−2.84` `all_37` Net) because `all_37` and `Q06` retain broken-cloud edges ($5\text{ km CF} < 0.9$), inhomogeneous pixels ($\text{SPI} > 30\%$), and high zenith angles where 3D/heterogeneity retrieval bias overestimates $r_e$ and underestimates $N_d$ (Zhang & Platnick, 2011; Gryspeerdt et al., 2022). Our panel diagnostic confirms that $\Delta_{\text{alg}} = \ln N_{d,\text{alg}} - \ln N_{d,\text{G18}}$ drops strongly as low-cloud fraction or optical depth decreases for `all_37` (`+0.266 ± 0.011` per CF, `+0.125 ± 0.007` per $\ln\tau$) and `Q06` (`+0.099 ± 0.008`, `+0.025 ± 0.003`), creating cloud-state reverse causation shared by Aqua and Terra that artificially steepens $|\beta_{\ln N_d}|$. Conversely, `BR17 − G18` has a slight opposite-sign CF dependence (`−0.034 ± 0.009`), matching Gryspeerdt et al. (2022)'s finding that `BR17` biases high in broken clouds while `G18` best matches aircraft climatologies.
   - *Yuan vs Ceppi in Route 3:* Pure Twomey (`1/3` factor in Eq. 8, $T_{\text{atm}}=0.65$) applied to MODIS `G18` $N_d$ gives **`+0.231 W m⁻²/dec`** (40°S–40°N ocn; `+0.198` 60°S–60°N ocn; `+0.129` global 0-land ≈ Hodnebrog RFMIP `0.15`). Adding a strong negative LWP adjustment ($\beta_{\text{LWP}} = -0.36$; analytical factor $\frac{1}{3} + \frac{5}{6}(-0.36) = +0.033$) cancels **90%** of the Twomey term, yielding **`+0.023 W m⁻²/dec`** (40°S–40°N ocn; `+0.013` global) — matching Ceppi et al. (`0.03 ± 0.03`) and our `BR17`/`G18` Route 1 (`0.029–0.064`). Conversely, passive monthly ISCCP regressions yield *positive* apparent $\partial\ln\text{WP}/\partial\ln N_d = +0.060$ and $\partial\ln\text{CF}/\partial\ln N_d = +0.041$ (meteorological/retrieval confounding), driving Route 3 up to `+0.308` (OLS) / `+0.428` (EIV) $\text{W m}^{-2}/\text{dec}$, matching Yuan et al. (2026).
3. **By cloud height (SW + LW, exact SW+LW covariance), ACI does *not* resolve Ma et al.'s `mid` or `high` mismatches — both fail overlap.** For `G18`, `mid`-cloud aerosol Net is near zero (`+0.005 ± 0.003` OLS; `−0.002 ± 0.007` Terra-IV), leaving corrected `mid` feedback at **`−0.09 [−0.13, −0.05]`** (OLS, `z=−3.02`) and **`−0.04 [−0.12, +0.05]`** (Terra-IV, `z=−2.30`), both failing overlap with Ma et al.'s historical `+0.23 ± 0.17` (`[+0.06, +0.40]`). `High` clouds show huge opposite-sign SW and LW regression slopes (`SW +2.77/+4.92`, `LW −2.43/−4.14` per $\ln N_d$, reflecting convective/ice-masking residual) that cancel tightly in Net (`−0.017 ± 0.003` OLS; `−0.039 ± 0.005` Terra-IV, 4.1–4.4× tighter than quadrature), shifting corrected high-cloud feedback *away* from Ma's historical `−0.10 ± 0.24` (`[−0.34, +0.14]`) to **`+0.24 [+0.19, +0.29]`** (OLS, `z=+2.26`) and **`+0.40 [+0.32, +0.49]`** (Terra-IV, `z=+3.22`), both failing overlap even with `ln(Nd)`-trend SE propagated.
4. **Confounding & period mismatch invalidate treating 1986–2005 and 2003–2022 as comparable aerosol regimes.** Spatial trend confounding across 40°S–40°N (`2003–2020`, $N=821$) is strong (**`r(dSST, dlnNd) = −0.489`**), and drift-canceled AVHRR `NH40−SH40` AOT reveals a flat 1986–2005 trend (`−1.24 ± 3.24%/dec`, Pinatubo masked) vs rapid NH cleaning in 2003–2017 (`−21.29 ± 2.98%/dec`) and 2003–2022 (`−17.57 ± 3.44%/dec`). Additionally, Ceppi et al. (2026)'s **GHG rapid adjustment** (`+0.05 ± 0.03 W m⁻²/dec`) is even larger than their aerosol term.

**Verdict justification (`partial`, not `result`):** We bound the aerosol–cloud contribution across 4 independent routes and 6 droplet-number retrievals, reconcile Yuan vs Ceppi vs RFMIP analytically, quantify SW+LW by cloud height with exact-covariance whole-region block-bootstrap SEs and same-day Terra-IV, diagnose retrieval-screening bias, AVHRR sensor drift, and `r(dSST, dlnNd) = −0.489` confounding, and test Ma et al.'s benchmark sensitivity to the 2020–2022 La Niña. We mark `partial` because raw `MCD06COSP_M3_MODIS` (2003–2022) monthly histograms and `CAMS-EAC4` sulfate AOD were unavailable login-free, ISCCP-HGM ends June 2017, Gryspeerdt $N_d$ ends December 2020, and Ma et al. (2026) extract the 2003–2022 cloud change via a Linear Inverse Model (LIM) rather than simple linear OLS trends.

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
  - `lnNd_G18_37_A` (Aqua): 40°S–40°N **`−4.97 ± 0.81`** (moving-block bootstrap `bl=12 mo` SE: `±0.55`), NH 0–40°N **`−7.17 ± 0.83`**, SH 40°S–0° **`−3.12 ± 0.92`** (`NH − SH = −4.05%/dec`).
  - Algorithm spread (40°S–40°N, 2003–2020, NW-12 SE): `BR17 −5.62 ± 0.79`, `Z18 −5.05 ± 0.73`, `Q06 −4.62 ± 0.79`, unfiltered `all_37 −5.10 ± 0.56`; Terra `G18 −3.51 ± 0.93`. All five Aqua retrievals agree to within ±10% on the decadal relative trend.
  - Split-half 2-day Aqua convergence (40°S–40°N): days `[4,19]` **`−5.47 ± 0.96`** vs days `[11,26]` **`−5.46 ± 0.76`** %/dec.
  - 2003–2017 (`G18` Aqua): 40°S–40°N `−3.67 ± 0.72`, NH `−5.94 ± 1.00`, SH `−1.76 ± 0.67` (weaker than 2003–2020 because 2018–2020 saw sharp Asian/shipping declines).
- **Absolute `Nd_G18_37_A` (`cm⁻³/dec`, 2003–2020) vs Yuan et al. (2026, 2003–2023):**
  - 60°S–60°N oceans: **−3.87 ± 0.43** (Yuan: −2.95 ± 0.23); North Pacific (10–50°N): **−6.36 ± 0.81** (Yuan: −4.83 ± 0.53); North Atlantic (10–50°N): **−10.76 ± 0.99** (Yuan: −8.15 ± 0.81). Ratio of 40°S–40°N to 60°S–60°N `ln(Nd)` trend = **`1.1013`**.

*(Note: 4-day-per-month sampling `[4, 11, 19, 26]` is higher-magnitude than Yuan's full daily 2003–2023 record; see [fig2_nd_and_avhrr_timeseries.png](figures/fig2_nd_and_avhrr_timeseries.png).)*

---

## 2. Route 1: Direct ISCCP-HGM × MODIS $N_d$ CCF Regression (SW & LW, By Cloud Height & Across Retrievals)

### Whole-Region Panel Moving-Block Bootstrap for Preferred `G18` (`bl=12 mo`, `B=2,000`, 40°S–40°N ocean, 2003–2017 fit × 2003–2020 `lnNd` trend `−4.97%/dec`)
Controlling for 6 NCEP-1 + ERSSTv5 meteorological CCFs (deseasonalized, linearly detrended), with **same-day Terra-vs-Aqua IV** (days `[4, 19]`; area-weighted first-stage partial $r = 0.414$, $N = 138{,}344$) and **exact SW+LW covariance** for Net:

| Cloud Band & Flux | Panel OLS $\beta_{\ln N_d}$ ± SE | Aerosol ($\text{W m}^{-2}/\text{dec}$, fixed tr) | Terra-IV $\beta_{\ln N_d}$ ± SE | Terra-IV Aerosol ($\text{W m}^{-2}/\text{dec}$, fixed tr) |
|---|---|---|---|---|
| `low_unobsc` SW | −1.04 ± 0.10 | **+0.052 ± 0.005** | −1.43 ± 0.22 | **+0.071 ± 0.011** |
| `low_unobsc` LW | +0.11 ± 0.01 | **−0.005 ± 0.001** | +0.15 ± 0.03 | **−0.007 ± 0.001** |
| `low_unobsc` **Net (exact cov)** | −0.93 ± 0.09 | **+0.046 ± 0.004** | −1.28 ± 0.20 | **+0.064 ± 0.010** |
| `low_raw` SW | −1.72 ± 0.11 | +0.086 ± 0.005 | −2.62 ± 0.27 | +0.130 ± 0.014 |
| `low_raw` LW | +0.20 ± 0.01 | −0.010 ± 0.001 | +0.30 ± 0.03 | −0.015 ± 0.002 |
| `low_raw` **Net (exact cov)** | −1.52 ± 0.09 | +0.076 ± 0.005 | −2.32 ± 0.24 | +0.115 ± 0.012 |
| `mid` SW | −0.04 ± 0.09 | +0.002 ± 0.005 | +0.24 ± 0.21 | −0.012 ± 0.011 |
| `mid` LW | −0.07 ± 0.03 | +0.003 ± 0.002 | −0.20 ± 0.07 | +0.010 ± 0.004 |
| `mid` **Net (exact cov)** | −0.11 ± 0.06 | +0.005 ± 0.003 | +0.04 ± 0.14 | −0.002 ± 0.007 |
| `high` SW | +2.77 ± 0.21 | **−0.138 ± 0.011** | +4.92 ± 0.32 | **−0.245 ± 0.016** |
| `high` LW | −2.43 ± 0.17 | **+0.121 ± 0.009** | −4.14 ± 0.29 | **+0.206 ± 0.014** |
| `high` **Net (exact cov)** | +0.34 ± 0.06 | **−0.017 ± 0.003** | +0.78 ± 0.10 | **−0.039 ± 0.005** |
| `tot` (= `low_raw+mid+high`) SW | +1.00 ± 0.27 | −0.050 ± 0.013 | +2.54 ± 0.40 | −0.126 ± 0.020 |
| `tot` LW | −2.29 ± 0.18 | +0.114 ± 0.009 | −4.05 ± 0.30 | +0.201 ± 0.015 |
| `tot` **Net (exact cov)** | −1.29 ± 0.14 | +0.064 ± 0.007 | −1.51 ± 0.25 | +0.075 ± 0.012 |

*Exact accounting & covariance:* `low_raw` Net (`+0.076`) + `mid` Net (`+0.005`) + `high` Net (`−0.017`) = **`+0.064`** (`tot` OLS Net); `low_unobsc` Net (`+0.046` OLS, `+0.064` Terra-IV) differs from `low_raw` because Scott Eq. (4) removes apparent high-cloud overlap changes. Bootstrapping `SW + LW` jointly accounts for strong negative SW–LW correlation, tightening Net SEs relative to quadrature by 12–13% for `low_unobsc` (`0.0044`/`0.0098` vs `0.0050`/`0.0112`), 37–38% for `mid` (`0.0030`/`0.0070` vs `0.0048`/`0.0111`), 4.1–4.4× for `high` (`0.0031`/`0.0052` vs `0.0137`/`0.0213`), and ~2× for `tot` (`0.0070`/`0.0124` vs `0.0160`/`0.0251`).
*Block-length convergence (`low_unobsc` SW):* `bl=1, 3, 6, 12, 24 mo` give OLS SE = `0.104, 0.107, 0.110, 0.101, 0.084` and Terra-IV SE = `0.232, 0.245, 0.245, 0.218, 0.210` — flat and converged.
*Why same-day Terra-IV beats Aqua split-half IV:* Monthly correlation of **same-day** `r(Aqua_4/19, Terra_4/19) = 0.555` vs **different-day** `r(Aqua_4/19, Aqua_11/26) = 0.122` (synoptic weather noise), explaining why different-day split-half IV produces weak-instrument CIs (`+0.027 ± 0.334` CI90) whereas same-day Terra-IV has a strong first stage. Note that Terra-IV removes random/synoptic retrieval noise, not systematic retrieval biases shared across MODIS Aqua and Terra.

### Implied Ma et al. (2026) Benchmark Test by Cloud Height (`G18`, Exact-Covariance Net SEs, $\Delta T = 0.1358$ K/dec)
| Level | Est. | Aer. Net ($\text{W m}^{-2}/\text{dec}$, fixed / +tr SE) | Bias (`/K`) | Fixed-Trend 90% CI | +$N_d$-Trend 90% CI | Ma Hist. Constr. | Overlap (fixed / +tr)? | $z$ (fixed / +tr) |
|---|---|---|---|---|---|---|---|---|
| `low` (`low_unobsc`) | OLS | +0.046 ± 0.004 (0.009) | +0.34 | **+0.14** [+0.01, +0.27] | [−0.02, +0.30] | +0.56 ± 0.47 | Yes / Yes | −1.40 / −1.38 |
| `low` (`low_unobsc`) | Terra-IV | +0.064 ± 0.010 (0.014) | +0.47 | **+0.01** [−0.17, +0.19] | [−0.22, +0.22] | +0.56 ± 0.47 | Yes / Yes | −1.78 / −1.73 |
| `mid` | OLS | +0.005 ± 0.003 (0.003) | +0.04 | **−0.09** [−0.13, −0.05] | [−0.13, −0.05] | +0.23 ± 0.17 | **No / No** | −3.02 / −3.01 |
| `mid` | Terra-IV | −0.002 ± 0.007 (0.007) | −0.01 | **−0.04** [−0.12, +0.05] | [−0.12, +0.05] | +0.23 ± 0.17 | **No / No** | −2.30 / −2.29 |
| `high` | OLS | −0.017 ± 0.003 (0.004) | −0.13 | **+0.24** [+0.19, +0.29] | [+0.18, +0.30] | −0.10 ± 0.24 | **No / No** | +2.26 / +2.24 |
| `high` | Terra-IV | −0.039 ± 0.005 (0.008) | −0.28 | **+0.40** [+0.32, +0.49] | [+0.29, +0.52] | −0.10 ± 0.24 | **No / No** | +3.22 / +3.07 |
| `tot` | OLS | +0.064 ± 0.007 (0.013) | +0.47 | **+0.07** [−0.10, +0.23] | [−0.15, +0.27] | +0.69 ± 0.53 | Yes / Yes | −1.83 / −1.78 |
| `tot` | Terra-IV | +0.075 ± 0.012 (0.017) | +0.55 | **−0.01** [−0.23, +0.20] | [−0.29, +0.24] | +0.69 ± 0.53 | Yes / Yes | −2.01 / −1.94 |

### Sensitivity Across All Six Droplet-Number Retrievals & Empirical Retrieval-Bias Audit (`low_unobsc`, 40°S–40°N Ocean)
The table below gives the complete whole-region panel block-bootstrap (`bl=12 mo, B=2000`, exact SW+LW covariance) results across all five Gryspeerdt et al. (2022) Aqua 3.7 µm sampling strategies plus standalone Terra `G18`, ordered from strictest to least screened:

| Retrieval (Screening) | `lnNd` Trend 2003–20 (%/dec, NW-12) | Est. ($r_1$) | $\beta_{\text{net}}$ ± SE | Aer. Net ($\text{W m}^{-2}/\text{dec}$, fixed / +tr SE) | Bias (`/K`) | Fixed-Trend 90% CI | +$N_d$-Trend 90% CI | Overlaps `[+0.09,+1.03]`? (fixed / +tr / 0-land) |
|---|---|---|---|---|---|---|---|---|
| **`BR17`** (`G18` + $r_e$-stacking) | −5.62 ± 0.79 | OLS | −0.52 ± 0.06 | +0.029 ± 0.003 (0.005) | +0.22 | **+0.27** [+0.15, +0.39] | [+0.14, +0.40] | **Yes / Yes / Yes** |
| **`BR17`** | −5.62 ± 0.79 | IV (0.382) | −0.78 ± 0.15 | +0.044 ± 0.008 (0.010) | +0.32 | **+0.16** [+0.00, +0.31] | [−0.02, +0.33] | **Yes / Yes / Yes** |
| **`G18`** (`Q06`+SZA/VZA/SPI/CF≥0.9) | −4.97 ± 0.81 | OLS | −0.93 ± 0.09 | +0.046 ± 0.004 (0.009) | +0.34 | **+0.14** [+0.01, +0.27] | [−0.02, +0.30] | **Yes / Yes / Yes** |
| **`G18`** *(preferred)* | −4.97 ± 0.81 | IV (0.414) | −1.28 ± 0.20 | +0.064 ± 0.010 (0.014) | +0.47 | **+0.01** [−0.17, +0.19] | [−0.22, +0.22] | **Yes / Yes / Yes** |
| **`Z18`** (`G18` + top-10% $\tau_c$ cores) | −5.05 ± 0.73 | OLS | −1.24 ± 0.09 | +0.063 ± 0.005 (0.010) | +0.46 | **+0.02** [−0.12, +0.16] | [−0.17, +0.20] | **Yes / Yes / Yes** |
| **`Z18`** | −5.05 ± 0.73 | IV (0.399) | −2.17 ± 0.22 | +0.110 ± 0.011 (0.019) | +0.81 | **−0.33** [−0.57, −0.11] | [−0.65, −0.05] | **No / No / Yes** |
| **`Q06`** ($\tau_c, r_e \ge 4$ only) | −4.62 ± 0.79 | OLS | −1.89 ± 0.11 | +0.087 ± 0.005 (0.016) | +0.64 | **−0.16** [−0.34, +0.00] | [−0.42, +0.08] | **No / No / Yes** |
| **`Q06`** | −4.62 ± 0.79 | IV (0.573) | −2.05 ± 0.19 | +0.095 ± 0.009 (0.019) | +0.70 | **−0.22** [−0.43, −0.03] | [−0.52, +0.05] | **No / No / Yes** |
| **`all_37`** (unfiltered liquid) | −5.10 ± 0.56 | OLS | −2.84 ± 0.11 | +0.145 ± 0.006 (0.017) | +1.07 | **−0.59** [−0.84, −0.37] | [−0.92, −0.30] | **No / No / No** |
| **`all_37`** | −5.10 ± 0.56 | IV (0.512) | −3.37 ± 0.19 | +0.172 ± 0.010 (0.021) | +1.27 | **−0.79** [−1.10, −0.53] | [−1.19, −0.45] | **No / No / No** |
| **`G18_T`** (Terra standalone, 2 d/mo) | −3.51 ± 0.93 | OLS | −0.38 ± 0.06 | +0.013 ± 0.002 (0.004) | +0.10 | **+0.39** [+0.29, +0.50] | [+0.28, +0.50] | **Yes / Yes / Yes** |

*Spatially resolved grid-cell block-bootstrap check (`bl=12 mo, B=1,000`, $N_c=812$, exact Net OLS preserving local $\beta_i \times d\ln N_{d,i}/dt$ spatial covariance):* `BR17 +0.035 ± 0.004` (`corr +0.23 [+0.11, +0.35]`, ov=Yes), `G18 +0.045 ± 0.005` (`+0.16 [+0.02, +0.29]`, ov=Yes), `Z18 +0.063 ± 0.006` (`+0.02 [−0.14, +0.16]`, ov=Yes), `Q06 +0.089 ± 0.006` (`−0.17 [−0.35, −0.01]`, ov=No, `z=−2.40`), `all_37 +0.134 ± 0.005` (`−0.51 [−0.74, −0.30]`, ov=No, `z=−3.37`), and Terra `G18 +0.021 ± 0.003` (`+0.33 [+0.23, +0.44]`, ov=Yes). Thus preserving spatial heterogeneity yields nearly identical aerosol trends, sampling SEs, and overlap boundaries as the pooled panel. Grid-cell SW specification checks (`G18`): omitting meteorology inflates **+85%** (`+0.095`), non-detrended `+0.047`, NCEP-2 meteo `+0.044`, and projecting with the 2003–2017 `Nd` trend gives `+0.035`.

#### Why `G18` (and `BR17`) Are Preferred Over `Q06` and Unfiltered `all_37` — and Remaining Structural Uncertainty
1. **Aircraft validation and retrieval physics (Gryspeerdt et al., 2022, *AMT* 15:3875–3892):** Unfiltered `all_37` retains optically thin ($\tau_c < 4$), small-$r_e$ ($<4\,\mu\text{m}$), high-zenith-angle, sub-pixel-inhomogeneous ($\text{SPI}>30\%$), and broken-cloud ($5\text{ km CF}<0.9$) pixels where 3D radiative effects and plane-parallel heterogeneity overestimate $r_e$ (Zhang & Platnick, 2011) and severely underestimate $N_d \propto \tau_c^{1/2} r_e^{-5/2}$. `Q06` removes only $\tau_c, r_e < 4$ and still retains broken-cloud edges and inhomogeneous scenes. `G18` adds the Grosvenor et al. (2018) zenith-angle, $\text{SPI} \le 30\%$, and $5\text{ km CF} \ge 0.9$ filters (excluding pixels within ~2 km of cloud edges), retaining ~75% of liquid pixels and yielding the closest match to aircraft $N_d$ climatologies across campaigns; `BR17` achieves the highest pixel-level aircraft $r^2$ via $r_e$-stacking but discards ~63% of pixels and can bias high in broken clouds, while `Z18` (top-10% $\tau_c$ cores) exhibits lower overall pixel-level $r^2$ (0.34) and a `−15.3 cm⁻³` bias from sub-adiabatic convective cores in low-CF regimes.
2. **Direct empirical test of broken-cloud/thin-cloud retrieval bias (`pc013839_boot.py`):** Regressing the same-swath retrieval discrepancy $\Delta_{\text{alg}} = \ln N_{d,\text{alg}} - \ln N_{d,\text{G18}}$ on deseasonalized, detrended ISCCP unobscured low-cloud fraction ($\text{CF}_{\text{low}}$) and $\ln\tau_{\text{low}}$ (controlling for the 6 meteorological CCFs, $N \approx 141{,}100$, `bl=12 mo, B=2000`):
   | Discrepancy $\Delta_{\text{alg}}$ | $\partial\Delta/\partial\text{CF}_{\text{low}}$ (per +1.0 CF) | $\partial\Delta/\partial\ln\tau_{\text{low}}$ | Joint partial $\partial R_{\text{low,SW}}/\partial\Delta$ ($\text{W m}^{-2}$) | Physical interpretation |
   |---|---|---|---|---|
   | `BR17 − G18` | **−0.034 ± 0.009** | +0.008 ± 0.004 | **+0.79 ± 0.09** | Slight positive $N_d$ bias in broken clouds (Gryspeerdt et al. 2022) |
   | `Z18 − G18` | **+0.056 ± 0.004** | **+0.014 ± 0.002** | **−3.65 ± 0.15** | Negative bias in low-CF / convective scenes |
   | `Q06 − G18` | **+0.099 ± 0.008** | **+0.025 ± 0.003** | **−3.99 ± 0.18** | Broken-cloud / SPI heterogeneity $N_d$ underestimate at low CF |
   | `all_37 − G18` | **+0.266 ± 0.011** | **+0.125 ± 0.007** | **−4.75 ± 0.14** | Severe low-CF and low-$\tau_c$ ($<4$) retrieval underestimate |

   When low-cloud cover or optical depth decreases (increasing $R_{\text{low,SW}}$), unscreened `all_37` and minimally screened `Q06` drop sharply relative to `G18` ($12\sigma$–$24\sigma$), generating **cloud-state reverse causation** that inflates $|\beta_{\ln N_d}|$ by 2–3×. Because Aqua and Terra MODIS observe the same cloud-fraction state on the same day, this systematic retrieval bias is *shared* across satellites (raising first-stage $r_1$ from `0.414` in `G18` to `0.573` in `Q06` and `0.512` in `all_37`) and is not removed by Terra-IV. Splitting 40°S–40°N ocean by climatological median low-cloud fraction (`CF_low = 0.36`) confirms that the retrieval spread is concentrated in broken trade-cumulus regimes: in high-CF stratocumulus (`CF_low ≥ 0.36`), `G18` (`−1.42`) and `Z18` (`−1.58`) agree within 11% (`1.11×`), with `Q06 = 1.76×` (`−2.50`) and `all_37 = 2.56×` (`−3.64`); in low-CF broken cumulus (`CF_low < 0.36`), `Z18` widens to `1.77×` `G18` (`−0.82` vs `−0.46`), `Q06` to `2.60×` (`−1.20`), and `all_37` to **`3.91×`** (`−1.81`), while `BR17` drops to `0.47×` (`−0.22`), with virtually identical contrasts when split by median EIS (`0.96 K`: `all_37 = 4.36×` `G18` in low-EIS).
3. **Wavelength-consistency test (MODIS 2.1 µm vs 3.7 µm) and cross-specification robustness (`pc013839_boot.py`, [fig4_retrieval_diagnostics.png](figures/fig4_retrieval_diagnostics.png)):** Because MODIS 2.1 µm $r_e$ retrievals are more sensitive to sub-pixel heterogeneity and 3D broken-cloud effects than 3.7 µm (Zhang & Platnick, 2011; Gryspeerdt et al., 2022), comparing both bands across all five sampling strategies provides an independent test of retrieval stability:
   | Algorithm | 2.1 µm `lnNd` Trend (%/dec) | 2.1 µm $\beta_{\text{net}}$ OLS / IV | 2.1 µm Aer. Net OLS / IV ($\text{W m}^{-2}/\text{dec}$) | 2.1 µm Corr. Low (+$N_d$-tr 90% CI) OLS / IV | Spectral $\partial(\ln N_{d,2.1}-\ln N_{d,3.7})/\partial\text{CF}_{\text{low}}$ |
   |---|---|---|---|---|---|
   | **`BR17`** | −2.55 ± 0.95 | −0.29 / −0.53 | +0.007 / +0.014 | **+0.43** [+0.33,+0.54] / **+0.39** [+0.25,+0.52] (Yes / Yes) | **−0.135 ± 0.015** |
   | **`G18`** *(preferred)* | −5.62 ± 0.84 | −1.10 / −1.44 | +0.062 / +0.081 | **+0.03** [−0.16,+0.20] / **−0.11** [−0.38,+0.12] (Yes / Yes*) | **+0.053 ± 0.006** |
   | **`Z18`** | −5.79 ± 0.86 | −1.17 / −1.90 | +0.068 / +0.110 | **−0.01** [−0.22,+0.17] / **−0.33** [−0.65,−0.05] (Yes / **No**) | +0.058 ± 0.008 |
   | **`Q06`** | −5.70 ± 0.79 | −2.36 / −2.47 | +0.134 / +0.141 | **−0.51** [−0.85,−0.21] / **−0.56** [−0.94,−0.23] (**No / No**) | **+0.118 ± 0.009** |
   | **`all`** | −7.93 ± 0.72 | −2.79 / −3.25 | +0.221 / +0.257 | **−1.16** [−1.62,−0.77] / **−1.43** [−1.97,−0.97] (**No / No**) | +0.058 ± 0.009 |

   *\*For `G18` 2.1 µm Terra-IV, the fixed-trend 90% CI `[−0.32, +0.07]` falls just below `+0.09`, whereas propagating `ln(Nd)`-trend SE yields `[−0.38, +0.12]` (overlap).* Notice three key results: (i) **`G18` is the most wavelength-consistent retrieval** across 3.7 µm and 2.1 µm (`lnNd` trend `−4.97%` vs `−5.62%/dec`, $\beta_{\text{OLS}}$ `−0.93` vs `−1.10`, $\beta_{\text{IV}}$ `−1.28` vs `−1.44`, smallest positive spectral CF bias `+0.053 ± 0.006`), whereas `Q06` more than doubles the spectral CF bias (`+0.118 ± 0.009`, pushing `Q06` to `−0.51`/`−0.56`), `all` shifts to an extreme `−7.93%/dec` trend (`−1.16`/`−1.43`), and `BR17`'s $r_e$-stacking flips the spectral CF bias strongly negative (`−0.135 ± 0.015`, halving its 2.1 µm trend to `−2.55%/dec`); (ii) **the exact same retrieval overlap boundary holds at 2.1 µm as at 3.7 µm** (`BR17`, `G18`, `Z18` OLS overlap; `Z18` IV, `Q06`, `all` fail).
   - *Total-cloud (`tot`), NCEP-2, and SST NW-12 SE robustness (3.7 µm OLS, +$N_d$-trend SE):* For Ma et al.'s total cloud benchmark (`0.55 ± 0.11` vs `0.69 ± 0.53`, `[+0.16, +1.22]`), `BR17` (`+0.23 [+0.06, +0.39]`) and `G18` (`+0.07 [−0.15, +0.27]`) overlap, whereas `Z18` (`−0.15 [−0.42, +0.09]`), `Q06` (`−0.38 [−0.74, −0.05]`), and `all_37` (`−1.23 [−1.74, −0.78]`) all fail. Replacing NCEP-1 with NCEP-2 preserves the exact ordering (`BR17 +0.32`, `G18 +0.20`, `Z18 +0.07`, `Q06 −0.09 [−0.34, +0.13]`, `all_37 −0.55 [−0.87, −0.27]`). Additionally propagating internal-variability SST trend SE (`±0.0305 K/dec` mean NW-12 SE across SST datasets, wider than Ma et al.'s cross-product SST spread) allows `Q06` OLS to graze `+0.09` (`[−0.61, +0.11]`), while unfiltered `all_37` still fails cleanly (`[−1.26, −0.22]`).
4. **Remaining caveat:** Even though `G18` sits near the neutral point between `BR17` and `Z18`/`Q06`/`all_37` and shows the strongest 2.1 µm / 3.7 µm consistency, `G18` excludes broken clouds (sampling ~30–50% of days skewed toward homogeneous scenes, where cloud adjustments could differ from trade cumulus), and `Z18` (built on `G18`) fails overlap under Terra-IV (`−0.33 [−0.65, −0.05]`). Retrieval selection therefore remains a first-order structural uncertainty that is 10× larger than panel sampling SE and is omitted from single-retrieval 90% CIs.

*Full 7-CCF ISCCP 2003–2017 reconstruction (40°S–40°N `low_unobsc` SW, `G18`):* SST `+0.185`, EIS `+0.017`, $T_{\text{adv}}$ `−0.008`, $\text{RH}_{700}$ `−0.129`, $\omega_{700}$ `−0.020`, WS `+0.018`, `ln(Nd)` **`+0.035`** (total recon `+0.098` vs observed ISCCP `+0.003 ± 0.268`).

### Basin-by-Basin Low-Cloud SW Comparison Against Zelinka et al. (2026) (`pc013839_boot.py`)
Evaluating Route 1 (`low_unobsc` SW, 2003–2017 panel fit × 2003–2020 `ln(Nd)` trend) and Route 3 (Twomey, `G18`) across key ocean basins provides a direct regional cross-check against Zelinka et al. (2026)'s MODIS + sulfate CCF decomposition over 2003–2024 (~`+0.3` North Pacific, ~`+0.4 W m⁻²/dec` North Atlantic):

| Basin | Route 1 `BR17` OLS / IV | Route 1 `G18` OLS / IV | Route 1 `Q06` OLS / IV | Route 1 `all_37` OLS / IV | Route 3 Twomey (LWP −0.15) | Published Benchmark |
|---|---|---|---|---|---|---|
| **North Pacific (10–50°N)** | +0.143 / +0.234 | **+0.162 / +0.237** | +0.245 / +0.264 | +0.302 / +0.357 | +0.422 (**+0.264**) | Zelinka (2026): **~+0.3** |
| **North Atlantic (10–50°N)** | +0.134 / +0.153 | **+0.177 / +0.191** | +0.287 / +0.311 | +0.382 / +0.460 | **+0.460** (+0.288) | Zelinka (2026): **~+0.4** |
| **NH Tropics (0–40°N)** | +0.061 / +0.094 | **+0.086 / +0.117** | +0.154 / +0.176 | +0.233 / +0.307 | +0.311 (+0.194) | Polluted NH outflow |
| **SH Tropics (40°S–0°)** | +0.017 / +0.025 | **+0.030 / +0.043** | +0.058 / +0.062 | +0.114 / +0.124 | +0.164 (+0.102) | Cleaner SH baseline |
| **SE Pacific Sc (10–30°S)** | +0.075 / +0.130 | **+0.089 / +0.160** | +0.192 / +0.160 | +0.306 / +0.251 | +0.179 (+0.112) | Closed-cell Sc deck |

Three regional diagnostics stand out: (i) In the **North Pacific**, `G18` Terra-IV (`+0.237 ± 0.027`) and `Twomey + LWP(−0.15)` (`+0.264`) sit right below Zelinka et al.'s `~+0.3 W m⁻²/dec`, whereas in the **North Atlantic** `G18` OLS/IV (`+0.177`/`+0.191`) is roughly half of Zelinka's `~+0.4` (consistent with Zelinka's 2003–2024 window capturing post-2020 IMO shipping sulfur reductions absent from our 2003–2020 $N_d$ record); (ii) in closed-cell **SE Pacific stratocumulus**, `G18` Terra-IV and `Q06` Terra-IV converge identically (`+0.160` vs `+0.160 W m⁻²/dec`, matching pure Twomey `+0.179`), confirming that retrieval divergence is suppressed in homogeneous stratocumulus decks; and (iii) `G18` concentrates the extended-tropics signal in the polluted Northern Hemisphere (`NH = 2.7–2.9× SH`), whereas unfiltered `all_37` produces an inflated `+0.114`/`+0.124 W m⁻²/dec` even in the cleaner Southern Hemisphere.

---

## 3. Route 2 (AVHRR AOT Drift Audit) & Route 3 (Bottom-Up Twomey + Adjustments)

### AVHRR-AOT v04r00 Sensor-Drift Artifact & `NH40 − SH40` Differential
Inspection of annual ocean-mean AVHRR-AOT v04r00 reveals an unphysical **~85% jump between 1994 and 1995** (NOAA-11 → NOAA-14 switch), spurious **SH `+52.4 ± 3.1%/dec`** upward drift during 2003–2017 (vs NH `+31.1 ± 3.3%/dec`), and a sharp drop over 2020–2022 (`2013–22`: NH `−46.0%`, SH `−41.0%/dec`). Taking the **drift-canceled hemispheric differential `NH40 − SH40`** removes common orbital/calibration drift:
- **1986–2005 (Pinatubo 1991–93 masked):** **`−1.24 ± 3.24%/dec`** (statistically flat).
- **2003–2017:** **`−21.29 ± 2.98%/dec`** (strong NH cleaning).
- **2003–2022:** **`−17.57 ± 3.44%/dec`**.
- **2013–2022:** `−5.02 ± 9.97%/dec` (noisy post-2020 transition).

Multiplying `d(NH−SH)/dt` (scaled to 40°S–40°N `d_aot_drift_canceled = −0.0878/dec`) by empirical `dlnNd/dlnAOT = +0.107` and Route 1 EIV sensitivity yields **`+0.023 W m⁻²/dec`** (`+0.17/K`, Route 2 mediated EIV; unmediated direct `AOT` sensitivity gives `+0.079 W m⁻²/dec`). Over 1986–2005 (no Pinatubo), `beta_AOT` is noisy (`−0.44 ± 0.87`), reflecting pre-MODIS uncertainty.

### Route 3: Yuan et al. (2026) Eq. (8) Twomey + LWP/CF Adjustments (`G18`, 2003–2020 `Nd` Trend)
| Scenario ($T_{\text{atm}}=0.65$ unless noted) | $\beta_{\text{LWP}}$ | $\beta_{\text{CF}}$ | 40°S–40°N ocn | 60°S–60°N ocn | Global (0-land) |
|---|---|---|---|---|---|
| Pure Twomey ($T_{\text{atm}}=0.55 / 0.65 / 0.75$) | 0.00 | 0.00 | +0.196 / **+0.231** / +0.267 | +0.168 / **+0.198** / +0.229 | +0.109 / **+0.129** / +0.149 |
| Twomey + moderate neg. LWP adj. | −0.15 | 0.00 | **+0.144** | +0.124 | +0.081 |
| **Twomey + strong neg. LWP adj.** | **−0.36** | 0.00 | **+0.023** | **+0.020** | **+0.013** |
| Twomey + emp. ISCCP LWP/CF (OLS) | +0.060 | +0.041 | +0.308 | +0.266 | +0.173 |
| Twomey + emp. ISCCP LWP/CF (EIV) | +0.156 | +0.105 | **+0.428** | +0.372 | +0.243 |
| Twomey + positive CF adj. (0.15, 0 LWP) | 0.00 | +0.15 | +0.384 | +0.337 | +0.220 |

*Algorithm spread for pure Twomey (40°S–40°N ocn):* `Q06 +0.221`, `G18 +0.231`, `Z18 +0.237`, `all_37 +0.240`, `BR17 +0.275`, Terra `G18 +0.186` $\text{W m}^{-2}/\text{dec}$ — narrow (±10%) because pure Twomey depends only on the `ln(Nd)` trend, not on passive regression slopes. Pure Twomey global (0-land) `+0.129` closely matches Hodnebrog et al.'s RFMIP 4-model mean (`+0.15`), while $\beta_{\text{LWP}} = -0.36$ reduces it to `+0.013`–`+0.023`, matching Ceppi et al. (2026)'s `0.03 ± 0.03`. *(Analytical check: $\frac{1}{3} + \frac{5}{6}(-0.36) = +0.033$, exactly 10% of the pure Twomey coefficient $\frac{1}{3}$.)*

---

## 4. Trend Confounding, La Niña Window Sensitivity, and Period Mismatch (1986–2005 vs 2003–2022)

- **Spatial trend confounding (40°S–40°N, 2003–2020, $N=821$):** **`r(dSST, dlnNd) = −0.489`**, `r(dSST, dEIS) = −0.261`, `r(dEIS, dlnNd) = +0.224`, `r(dlnNd, dlnAOT_raw) = +0.283`. Regions that warmed fastest (North Pacific, North Atlantic) also experienced the steepest $N_d$ declines (see [fig1_trends_and_sensitivity.png](figures/fig1_trends_and_sensitivity.png)), creating acute attribution collinearity in any trend-based method.
- **2020–2022 triple-dip La Niña denominator sensitivity ($\text{W m}^{-2}\,\text{K}^{-1}$):**
  | Estimate | `2003–22` (0.136) | `2003–24` (0.167) | `2003–20` (0.173) | `2003–17` (0.189) |
  |---|---|---|---|---|
  | Ceppi (0.03) | +0.22 | +0.18 | +0.17 | +0.16 |
  | Route 1 `G18` OLS (SW) | +0.38 | +0.31 | +0.30 | +0.27 |
  | Route 1 `Q06` OLS (Net) | +0.64 (corr −0.16) | +0.52 | +0.50 | +0.46 (corr +0.03) |
  | Route 1 `all_37` OLS (Net) | +1.07 (corr −0.59) | +0.87 | +0.84 | +0.76 (corr −0.27) |
  | Route 3 Twomey | +1.70 | +1.39 | +1.34 | +1.22 |
  | Yuan scaled 40°S–40°N ocn | +2.68 | +2.18 | +2.10 | +1.92 |
  Even removing the La Niña dip (`2003–17`, `0.189 K/dec`), Yuan-scaled and pure-Twomey aerosol biases (`+1.22` to `+1.92 W m⁻² K⁻¹`) remain 2.5–3.9× larger than Ma et al.'s entire `+0.49` low-cloud signal, and unfiltered `all_37` still yields a negative corrected low-cloud feedback (`−0.27` OLS / `−0.42` Terra-IV).
- **ISCCP secular-trend caveat (`1986–2005` vs `2003–2017`):** Unadjusted ISCCP-HGM `1986–2005` trends yield unphysically large `low_unobsc` Net (`+0.760 ± 0.234 W m⁻²/dec`, `+5.82 W m⁻² K⁻¹` without Pinatubo; `+0.800` / `+6.13` with Pinatubo) due to well-known ISCCP viewing-angle/calibration drifts, and Pinatubo (1991–1993) shifts `low_raw` Net from `+0.213` to `+0.354` and `tot` Net from `+0.201` to `+0.492 W m⁻²/dec`. We therefore use ISCCP strictly for deseasonalized/detrended monthly CCF regressions, not for unadjusted decadal cloud-trend validation.
- **Ma et al. (2026) wording vs exact overlap:** In the ResearchSquare preprint (`rs-7523727`, line 340), Ma et al. state the constrained historical feedback *"closely overlaps with that for the weak middle (0.23±0.17) and high (-0.1±0.24 W m-2 K-1) cloud feedback."* Numerically, however, `mid` historical (`[+0.06, +0.40]`) and observed (`[−0.06, −0.04]`) do **not** overlap (0.10 gap), and `high` barely touches (`[−0.34, +0.14]` vs `[+0.09, +0.13]`) with opposite-sign means.

See [fig3_ma2026_benchmark_test.png](figures/fig3_ma2026_benchmark_test.png) for the complete comparison across all methods and all five Aqua droplet-number retrievals.

---

## 5. Limitations, Remaining Open Aspects (`still_open`), Reproducibility, and Data Provenance

- **Remaining open aspects:** (1) Repeating Route 1 directly on 2003–2024 `MCD06COSP_M3_MODIS` histograms + `CAMS-EAC4` sulfate AOD + ERA5 meteorology (matching Ma et al.'s exact sensor and period, and extending past 2020 with updated MODIS $N_d$). (2) Applying the aerosol removal **inside** Ma et al.'s Linear Inverse Model (LIM) rather than dividing linear decadal aerosol trends by linear SST trends. (3) Resolving the physical sign and magnitude of liquid-water-path ($\beta_{\text{LWP}}$) and cloud-fraction ($\beta_{\text{CF}}$) adjustments in marine warm clouds — this single parameter (`−0.36` vs `≥ 0`) accounts for nearly the entire 10× divergence between Ceppi et al. (2026) and Yuan et al. (2026) and determines whether Ma et al.'s validation benchmark passes or fails. (4) Controlling for Ma et al.'s historical vs satellite aerosol-emission trend mismatch (flat `1986–2005` vs sharply negative `2003–2022` `NH40−SH40` AOT) in CMIP historical ensembles using single-forcing (`hist-aer`, `hist-GHG`) experiments.
- **Offline Reproduction (out-of-the-box):** All five required data files (`obs_cloud_kernels4.nc`, `reanalysis_sst_5deg.npz`, `isccp_hgm_5deg.npz`, `modis_nd_5deg.npz`, `avhrr_aot_5deg.npz`) plus cryptographic checksums (`data/SHA256SUMS.txt`) are included in `data/`. Run:
  ```bash
  bash reproduce.sh
  ```
  (1 CPU core, offline from `data/`, ~8 min) to regenerate all JSON tables in `outputs/` (`pc013839_results.json`, `pc013839_boot.json`, `pc013839_maps.npz`) and all 4 PNG figures in `figures/` (`fig1`–`fig4`).
- **Rebuilding `data/` from Public Sources (login-free):** To regenerate any or all files in `data/` from scratch, run `bash scripts/provenance/build_all_data.sh` (or `bash reproduce.sh --fetch-data`). Each provenance script writes directly into `data/`:
  1. `obs_cloud_kernels4.nc` (`scripts/provenance/fetch_obs_cloud_kernels.py`): downloaded from `https://raw.githubusercontent.com/mzelinka/cloud-radiative-kernels/master/data/obs_cloud_kernels4.nc` (Zhou et al., 2013; Zelinka cloud radiative kernels) and verified against SHA-256 `391c91a435d86532d52b12733217a82966c8b75081ed57833f2d2b7c3c38b8b7`.
  2. `reanalysis_sst_5deg.npz` (`scripts/provenance/build_sst_reanalysis.py`): NOAA PSL ERSSTv5, OISSTv2 + land–sea mask, COBE2, NCEP-1, and NCEP-DOE R2 (`ftp://ftp2.psl.noaa.gov/Datasets/` with automatic fallback to `https://downloads.psl.noaa.gov/Datasets/`).
  3. `isccp_hgm_5deg.npz` (`scripts/provenance/build_isccp.py`): NOAA CDR ISCCP-Basic HGM monthly NetCDF archive on public AWS S3 (`https://noaa-cdr-cloud-properties-isccp-pds.s3.amazonaws.com/`, prefix `data/isccp-basic/hgm/`, 1983-07 to 2017-06).
  4. `modis_nd_5deg.npz` (`scripts/provenance/build_modis_nd.py`): Gryspeerdt et al. (2022) MODIS daily gridded $N_d$ on CEDA (`https://dap.ceda.ac.uk/badc/deposited2022/modis_cdnc_sampling_gridded/data/`, 2003–2020, Aqua days `[4, 11, 19, 26]` and Terra days `[4, 19]` across all 5 algorithms at both 3.7 µm and 2.1 µm).
  5. `avhrr_aot_5deg.npz` (`scripts/provenance/build_avhrr_aot.py`): NOAA CDR AVHRR AOT v04r00 monthly files on public AWS S3 (`https://noaa-cdr-aerosol-optical-thickness-pds.s3.amazonaws.com/`, 1982–2022).
- **Citations opened (access level stated):**
  - Full text: Ma et al. (2026), *npj Clim. Atmos. Sci.*, `10.1038/s41612-026-01339-2` (ResearchSquare preprint `10.21203/rs.3.rs-7523727/v1` PDF — Fig. S15 corresponds to published Fig. 8); Yuan et al. (2026), *Nat. Commun.* 17:6322 (`10.1038/s41467-026-72926-3`, NOAA IR `noaa/75820`); Ceppi et al. (2026), *ACP* 26:4153–4171 (`10.5194/acp-26-4153-2026`); Zelinka et al. (2026), *Commun. Earth Environ.* 7:615 (`10.1038/s43247-026-03461-8`, NOAA IR `noaa/75724`); Gryspeerdt et al. (2022), *Atmos. Meas. Tech.* 15:3875–3892 (`10.5194/amt-15-3875-2022`, full HTML opened for `All`/`Q06`/`G18`/`BR17`/`Z18` sampling definitions and aircraft validation).
  - Observational kernels: Zhou et al. (2013), *J. Geophys. Res. Atmos.* 118:10,362–10,375 (`10.1002/jgrd.50780`), distributed via `github.com/mzelinka/cloud-radiative-kernels`.
  - Secondary benchmark values quoted via Yuan et al. (2026) Table 1: Park & Soden (regression −0.004 to −0.006, 5 RFMIP models 0.14), Hodnebrog et al. (4 models 0.15), Raghuraman et al. (RFMIP 0.06).
  - Sensitivity benchmark note: $\beta_{\text{LWP}}=-0.36$ is included as a strong-negative-LWP sensitivity benchmark (Gryspeerdt et al. 2019 value; that paper was not separately opened, though `acp-26-4153-2026` cites Gryspeerdt and the CEDA Gryspeerdt et al. 2022 MODIS $N_d$ dataset and AMT paper were directly analyzed).
