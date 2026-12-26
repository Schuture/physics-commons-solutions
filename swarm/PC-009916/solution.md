# PC-009916: Dependence of Zero-Emissions Temperature Commitment on Prior Warming Across Nine TIPMIP Phase 1 Earth System Models

## 1. Executive Summary & Exact Claim

We quantify the multi-model evolution and spread of the zero-emissions commitment difference
$$\Delta\mathrm{ZEC}_m(t) \equiv \mathrm{ZEC}_m(t \mid 4\,^\circ\mathrm{C}) - \mathrm{ZEC}_m(t \mid 2\,^\circ\mathrm{C})$$
and its warming-level-normalized slope $S_m(t) \equiv \Delta\mathrm{ZEC}_m(t) / (T_{0,m,4} - T_{0,m,2})$ across **9 coupled Earth System Models (ESMs)** executing the TIPMIP Phase 1 protocol (`esm-piControl`, `esm-up2p0`, `esm-up2p0-gwl2p0`, `esm-up2p0-gwl4p0`): `ACCESS-ESM1-5`, `CESM2`, `EC-Earth3-ESM-1`, `GFDL-ESM2M`, `GISSE2.1-G-CC2`, `IPSL-CM6-ESMCO2`, `MIROC-ES2L`, `NorESM2-LM`, and `UKESM1-2`.

**Main quantitative findings** (primary definition: 31-yr centered cessation baseline across stitched ramp-up + zero-emission run, 31-yr centered evaluation window for $t \ge 20$ yr and 11-yr centered at $t = 10$ yr):

1. **Positive sign in all 9/9 ESMs from year 30 onward (and every integer year 23–250):** $\Delta\mathrm{ZEC}_m(t) > 0$ in **9/9 models** at every integer year from 23 through 250 (exact two-sided binomial $p = 0.0039$ at each sampled horizon yr 30–250; note `GISSE2.1-G-CC2` is negative at yr 20–22), in **8/8 models** at yr 251–285 (yr 280 $p = 0.0078$; `GFDL-ESM2M` 2 °C ends at year 270), and in **3/3 long runs** through year 480 (`ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, `UKESM1-2`; positive through yr 485).
2. **Magnitude and multi-model spread:**
   - **Year 50 ($n=9$):** $\mathrm{ZEC}_2 = +0.006 \pm 0.116$ K, $\mathrm{ZEC}_4 = +0.228 \pm 0.152$ K, **$\Delta\mathrm{ZEC}_{50} = +0.222 \pm 0.073$ K** (median $+0.210$ K, range $[+0.11, +0.35]$ K, leave-one-out mean $[+0.206, +0.236]$ K, pooled `piControl` internal-variability SD of the mean $0.042$ K; $S_{50} = +0.110 \pm 0.036\ \mathrm{K\,K^{-1}}$).
   - **Year 100 ($n=9$):** **$\Delta\mathrm{ZEC}_{100} = +0.307 \pm 0.115$ K** (range $[+0.14, +0.49]$ K; $S_{100} = +0.151 \pm 0.056\ \mathrm{K\,K^{-1}}$).
   - **Year 150 ($n=9$):** **$\Delta\mathrm{ZEC}_{150} = +0.360 \pm 0.124$ K** (range $[+0.20, +0.59]$ K, LOO $[+0.332, +0.379]$ K; $S_{150} = +0.177 \pm 0.061\ \mathrm{K\,K^{-1}}$).
   - **Year 200 ($n=9$):** **$\Delta\mathrm{ZEC}_{200} = +0.455 \pm 0.173$ K** (range $[+0.23, +0.71]$ K; $S_{200} = +0.224 \pm 0.086\ \mathrm{K\,K^{-1}}$).
   - **Year 250 ($n=9$):** $\mathrm{ZEC}_2 = +0.031 \pm 0.300$ K, $\mathrm{ZEC}_4 = +0.545 \pm 0.424$ K, **$\Delta\mathrm{ZEC}_{250} = +0.514 \pm 0.252$ K** (median $+0.394$ K, range $[+0.27, +1.00]$ K, LOO $[+0.453, +0.545]$ K, pooled IV SD of mean $0.052$ K; $S_{250} = +0.253 \pm 0.123\ \mathrm{K\,K^{-1}}$).
   - **Year 280 ($n=8$):** **$\Delta\mathrm{ZEC}_{280} = +0.560 \pm 0.306$ K** (range $[+0.22, +1.12]$ K).
   - **Years 300–480 ($n=3$):** $\Delta\mathrm{ZEC}$ continues rising from $+0.611 \pm 0.294$ K (yr 300) to $+0.785 \pm 0.367$ K (yr 480; range $[+0.36, +1.00]$ K).
   - Crucially, **differencing cancels a large model-specific baseline offset**: at year 50, the inter-model SD of $\Delta\mathrm{ZEC}$ ($\pm 0.073$ K) is *smaller* than the SD of either $\mathrm{ZEC}_2$ ($\pm 0.116$ K) or $\mathrm{ZEC}_4$ ($\pm 0.152$ K). Even models with negative ZEC at both warming levels (`IPSL-CM6-ESMCO2`, `MIROC-ES2L`) exhibit $\Delta\mathrm{ZEC}_{250} = +0.39$ K and $+0.32$ K.
3. **Physical mechanism (exact two-layer EBM decomposition, Meinshausen 2020 CO₂ forcing):**
   - **Ensemble-mean attribution is robust across all 8 EBM/forcing variants:** at year 250, Variant A (CMIP6 full-length `abrupt-4xCO2` fits) yields $\overline{\Delta\mathrm{ZEC}}_{\rm EBM} = +0.580 \pm 0.374$ K (vs ESM $+0.514 \pm 0.252$ K), and uniform 150-yr CMIP6 fits (`A-150`) yield $+0.468 \pm 0.243$ K. Across every variant, lagged **ocean thermal commitment** is the largest single positive term ($+0.389 \pm 0.270$ K in Variant A; $+0.300 \pm 0.173$ K in `A-150`; $+0.226$ to $+0.443$ K across all variants), reflecting deep-ocean heat uptake $N(t)$ roughly doubling between 2 °C and 4 °C (independently supported by approximate `thetao` ocean heat uptake ratios $N_4/N_2 = 2.13\text{–}2.63$ during years 200–250 across the 4 depth-coordinate ESMs; uniform-area upper bound $1.97\text{–}2.46$).
   - **Important caveat on cross-model correlations ($n=9$):** While full-length Variant A correlates strongly with ESM $\Delta\mathrm{ZEC}_{250}$ ($r_{\rm ebm}=+0.767, p=0.0158$; $r_{\rm thm}=+0.816, p=0.0073$), **this correlation is sensitive to `NorESM2-LM`'s bound-hitting 500-yr fit and mixed fit lengths** (150 vs 500–999 yr): under uniform 150-yr CMIP6 fits (`A-150`), correlations drop to $r_{\rm ebm}=+0.415$ ($p=0.267$) and $r_{\rm thm}=+0.437$ ($p=0.240$); dropping `NorESM2-LM` from Variant A ($n=8$) likewise yields $r_{\rm ebm}=+0.449$ ($p=0.264$) and $r_{\rm thm}=+0.586$ ($p=0.127$). Under Variant B (transient TIPMIP $\lambda_0$), $r_{\rm thm}=+0.872$ ($p=0.0021$; $n=8$ excl. `NorESM2-LM`: $+0.772, p=0.025$) while $r_{\rm ebm}=+0.798$ ($n=8$: $+0.582, p=0.130$). Under common-parameter Variant C, $r_{\rm thm}=-0.048$ ($p=0.903$), showing that forcing-trajectory differences alone do not explain the inter-model spread in $\Delta T_{\rm therm}$.
   - **Secondary driver (net carbon-forcing difference):** $\Delta T_{\rm carb} = +0.191 \pm 0.159$ K in Variant A ($+0.168 \pm 0.131$ K in `A-150`), composed of **weakening fractional total CO₂ drawdown** (mean $1 - C_{250}/C_0$ falls from **$19.7\%$ [$19.66\%$]** at 2 °C to **$15.0\%$ [$14.96\%$]** at 4 °C; distinct from the excess-above-PI CO₂ drawdown fractions in §5; split into **land sink saturation/reversal** $+0.156 \pm 0.154$ K and **ocean sink saturation** $+0.107 \pm 0.147$ K, notably `+0.40 K` in `GISSE2.1-G-CC2` whose AMOC collapses by $-18.0$ Sv at 4 °C), **partially offset by non-logarithmic (state-dependent) CO₂ radiative forcing** ($-0.071 \pm 0.014$ K, consistently negative across all 9 models).
   - **Residual** (state-dependent feedback, pattern effect, AMOC, internal variability): mean $-0.066 \pm 0.242$ K in Variant A ($+0.046 \pm 0.268$ K in `A-150`, $-0.091 \pm 0.298$ K in Variant C), shifting to $+0.142 \pm 0.152$ K in Variant B (when $\lambda_0$ is fitted directly to transient TIPMIP `tas`, giving stronger damping than `abrupt-4xCO2`).

---

## 2. Data Provenance, Quality Control, and Scope

All numerical inputs are compact annual-mean JSON extracts in `submission/PC-009916/data/` derived directly from three open GitHub repositories (with exact commit SHAs):

| File | Upstream Source | Commit SHA | Contents |
|---|---|---|---|
| `data/tipmip_annual_data.json` | `github.com/eikekoehn/TIPMIP_carbon_cycle` (`01_postprocessed_data/`) | `18b82693cc622227256945ec11c6e76a0fa35cc8` | 9 ESMs (`esm-piControl`, `esm-up2p0`, `esm-up2p0-gwl2p0`, `esm-up2p0-gwl4p0`): `tas`, `co2mass`, `fgco2`, `nbp`, `fco2antt`, `cLand`, `cVeg`, `cSoil`, AMOC at 26.5°N (8 models), approx. `thetao` OHC (4 depth-coord models) |
| `data/ukesm12_multigwl.json` | `github.com/laura-gibbs/UKESM_TIPMIP_analysis` (`data_global_stats/`) | `5290491afc0fbf9a24125a2cd29e09ec7a04b773` | UKESM1.2 3-member ensembles at 1.5, 2.0, 3.0, 4.0, 5.0 K (15 zero-emission runs + 3 ramps) |
| `data/cmip6_abrupt4xco2.json` | `github.com/chrisroadmap/fair-calibrate` (`data/cmip6-hbf/cmip_data/`) | `44313bdc5b3916a274797402fe8d2b16190929f4` | Annual `abrupt-4xCO2` `tas` and $N = \text{rsdt}-\text{rsut}-\text{rlut}$ anomalies for 9 CMIP6 family members |

**Ensemble note vs. Jones et al. (2026) Figs. 3–4:** Our 9-ESM dataset matches 8 of the 9 ESMs plotted in Jones et al. (2026, *GMD* 19, 6941–6966, Figs. 3–4) and includes `IPSL-CM6-ESMCO2` in place of `CNRM-ESM2-2` (absent from the Köhn repository).

**Data QC & caveat verification:**
- **Cross-repo check (`UKESM1-2`):** Köhn `UKESM1-2` matches Gibbs `cy838` (2 °C) to $\max|\Delta T| = 0.0044$ K, ramp `cx209` to $0.0047$ K, and `cz376` (4 °C) to mean difference $0.0032$ K (single-year max $0.035$ K at year 471).
- **`co2mass` → ppm conversion:** Uses IUPAC/IPCC $1\ \mathrm{ppm} = 2.124\ \mathrm{PgC} = 7.78255 \times 10^{12}\ \mathrm{kg\ CO_2}$ ($M_{\rm CO_2}/M_{\rm C} = 44.0095/12.011$). Cross-checked against direct `co2` (`IPSL-CM6-ESMCO2`, max diff $0.60$ ppm across the 4 analyzed runs) and `co2s` (`MIROC-ES2L`, exact constant factor **`1.03205`** from the file's atmospheric-mass/molar-mass conversion, so concentration ratio $C(t)/C_0$ agrees to $<0.01\%$).
- **Unit check & carbon-budget closure (yr 0–250):** Every unit string (`mmol/m^3 cm/s x m2` for `CESM2` `fgco2`, `gC/m^2/s x m2` for `CESM2` `nbp`, `kgC/m2/s x m2` for `GISSE2.1-G-CC2` `fgco2`/`nbp`, `kg m-2 s-1 x m2` for others) was converted explicitly using each model's calendar days/yr (`360`, `365`, or `365.25`). Note: an initial substring bug (`'gC'` matching `'kgC'`) was caught by our carbon-budget check and fixed! Final budget residuals $\Delta C_{\rm atm} + \Delta C_{\rm ocn} + \Delta C_{\rm land}$ at year 250 are $<10$ GtC (out of 136–434 GtC) in 8/9 models (Table 5). For `EC-Earth3-ESM-1` and `IPSL-CM6-ESMCO2`, `cLand` stock change replaces `cum_nbp` (resolving the coastal `sftlf` mismatch noted in Köhn's README, reducing EC-Earth3 residuals from $+52/+75$ GtC to $+0.8/+2.4$ GtC). For `ACCESS-ESM1-5`, `nbp`/`cLand` are absent on branches, so `cVeg + cSoil` is used (residuals $+10.4/+20.9$ GtC).
- **CMIP6 model-family mapping:** Exact matches exist for 5 models (`ACCESS-ESM1-5`, `CESM2`, `MIROC-ES2L`, `NorESM2-LM`, `UKESM1-0-LL` as closest UKESM1-2 sibling). Closest family members are used for `EC-Earth3-ESM-1` (`EC-Earth3-Veg`), `GISSE2.1-G-CC2` (`GISS-E2-1-G`), and `IPSL-CM6-ESMCO2` (`IPSL-CM6A-LR`). `GFDL-ESM4` (CMIP6) is explicitly a surrogate for `GFDL-ESM2M` (CMIP5).

---

## 3. Multi-Model Evolution of ZEC(2 °C), ZEC(4 °C), and $\Delta\mathrm{ZEC}(t)$

Branches are aligned to `esm-up2p0` by `co2mass` continuity (branch offsets $b_2, b_4$ match `set_params.py` within 1–2 yr). Preindustrial mean $T_{\rm pi}$ is taken over each full `esm-piControl` (drifts $-0.039$ to $+0.026\ \mathrm{K\,century^{-1}}$). Realized cessation GWLs (31-yr centered) span $1.68\text{–}2.09$ K (2 °C branch) and $3.79\text{–}4.10$ K (4 °C branch), so $T_{0,4} - T_{0,2} \approx 1.95\text{–}2.11$ K.

### Table 1. Multi-model ensemble evolution (primary: 31-yr centered baseline & window)

| Year | $n$ | $\mathrm{ZEC}_2$ [K] | $\mathrm{ZEC}_4$ [K] | $\Delta\mathrm{ZEC}$ mean ± SD [K] | Median [min, max] [K] | Pooled IV SD [K] | Sign $>0$ ($p_{\rm binom}$) | $S = \Delta\mathrm{ZEC}/\Delta T_0$ [K K⁻¹] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10* | 9 | $+0.077 \pm 0.017$ | $+0.132 \pm 0.046$ | $+0.055 \pm 0.056$ | $+0.066$ $[-0.05, +0.12]$ | 0.018 | 7/9 (0.180) | $+0.027 \pm 0.028$ |
| 20 | 9 | $+0.062 \pm 0.027$ | $+0.174 \pm 0.067$ | $+0.111 \pm 0.061$ | $+0.105$ $[-0.02, +0.19]$ | 0.026 | 8/9 (0.039) | $+0.055 \pm 0.030$ |
| 30 | 9 | $+0.038 \pm 0.056$ | $+0.191 \pm 0.090$ | $+0.152 \pm 0.053$ | $+0.163$ $[+0.04, +0.23]$ | 0.034 | **9/9 (0.0039)** | $+0.075 \pm 0.026$ |
| **50** | 9 | $+0.006 \pm 0.116$ | $+0.228 \pm 0.152$ | **$+0.222 \pm 0.073$** | $+0.210$ $[+0.11, +0.35]$ | 0.042 | **9/9 (0.0039)** | **$+0.110 \pm 0.036$** |
| **100** | 9 | $+0.012 \pm 0.150$ | $+0.319 \pm 0.231$ | **$+0.307 \pm 0.115$** | $+0.294$ $[+0.14, +0.49]$ | 0.046 | **9/9 (0.0039)** | **$+0.151 \pm 0.056$** |
| **150** | 9 | $+0.046 \pm 0.182$ | $+0.405 \pm 0.277$ | **$+0.360 \pm 0.124$** | $+0.348$ $[+0.20, +0.59]$ | 0.047 | **9/9 (0.0039)** | **$+0.177 \pm 0.061$** |
| 200 | 9 | $+0.010 \pm 0.236$ | $+0.466 \pm 0.341$ | $+0.455 \pm 0.173$ | $+0.387$ $[+0.23, +0.71]$ | 0.051 | **9/9 (0.0039)** | $+0.224 \pm 0.086$ |
| **250** | 9 | $+0.031 \pm 0.300$ | $+0.545 \pm 0.424$ | **$+0.514 \pm 0.252$** | $+0.394$ $[+0.27, +1.00]$ | 0.052† | **9/9 (0.0039)** | **$+0.253 \pm 0.123$** |
| 280 | 8 | $+0.003 \pm 0.296$ | $+0.570 \pm 0.461$ | $+0.560 \pm 0.306$ | $+0.505$ $[+0.22, +1.12]$ | 0.049 | **8/8 (0.0078)** | $+0.276 \pm 0.149$ |
| 300 | 3 | $+0.086 \pm 0.281$ | $+0.688 \pm 0.465$ | $+0.611 \pm 0.294$ | $+0.778$ $[+0.27, +0.78]$ | 0.083 | 3/3 (0.250) | $+0.305 \pm 0.147$ |
| 350 | 3 | $+0.146 \pm 0.295$ | $+0.712 \pm 0.586$ | $+0.602 \pm 0.419$ | $+0.808$ $[+0.12, +0.88]$ | 0.062 | 3/3 (0.250) | $+0.300 \pm 0.209$ |
| 400 | 3 | $+0.103 \pm 0.321$ | $+0.751 \pm 0.550$ | $+0.693 \pm 0.362$ | $+0.855$ $[+0.28, +0.95]$ | 0.054 | 3/3 (0.250) | $+0.345 \pm 0.180$ |
| 450 | 3 | $+0.078 \pm 0.332$ | $+0.890 \pm 0.715$ | $+0.812 \pm 0.390$ | $+0.995$ $[+0.36, +1.08]$ | 0.053 | 3/3 (0.250) | $+0.405 \pm 0.195$ |
| 480 | 3 | $+0.089 \pm 0.312$ | $+0.874 \pm 0.674$ | $+0.785 \pm 0.367$ | $+0.993$ $[+0.36, +1.00]$ | 0.053 | 3/3 (0.250) | $+0.391 \pm 0.183$ |

\*Year 10 uses an 11-yr centered window `[5, 15]` to stay strictly inside the zero-emission branch. †For `NorESM2-LM` (`esm-piControl` length 250 yr), `lag188` is used for year 250 (32 sliding windows, $\sigma_{\rm IV} = 0.035$ K). Long runs ($n=3$) are `ACCESS-ESM1-5`, `EC-Earth3-ESM-1`, and `UKESM1-2`.

**Leave-one-out stability of $\overline{\Delta\mathrm{ZEC}}$:** yr 50: $[+0.206, +0.236]$ K; yr 150: $[+0.332, +0.379]$ K; yr 250: $[+0.453, +0.545]$ K. No single model drives the positive signal or magnitude.

**Protocol & definition sensitivity (mean ± SD of $\Delta\mathrm{ZEC}$, $n=9$):**

| Definition | Year 50 [K] | Year 150 [K] | Year 250 [K] |
|---|---:|---:|---:|
| `31c_eval31_nodrift` (PRIMARY) | $+0.222 \pm 0.073$ | $+0.360 \pm 0.124$ | $+0.514 \pm 0.252$ |
| `31c_eval31_piDrift` (linear piControl drift removed) | $+0.222 \pm 0.073$ | $+0.360 \pm 0.124$ | $+0.514 \pm 0.252$ |
| `31c_eval21_nodrift` | $+0.212 \pm 0.061$ | $+0.365 \pm 0.132$ | $+0.530 \pm 0.267$ |
| `31c_eval11_nodrift` | $+0.216 \pm 0.086$ | $+0.372 \pm 0.135$ | $+0.521 \pm 0.268$ |
| `31b_eval31_nodrift` (backward 31-yr baseline) | $+0.252 \pm 0.117$ | $+0.389 \pm 0.144$ | $+0.544 \pm 0.263$ |
| `20f_eval21_nodrift` (forward 20-yr baseline, Gibbs-like) | $+0.158 \pm 0.063$ | $+0.311 \pm 0.139$ | $+0.477 \pm 0.250$ |
| `11f_eval21_nodrift` | $+0.209 \pm 0.083$ | $+0.362 \pm 0.130$ | $+0.528 \pm 0.244$ |
| `yr0_eval31_nodrift` (single-year baseline) | $+0.247 \pm 0.208$ | $+0.384 \pm 0.189$ | $+0.539 \pm 0.217$ |

Using a 20-yr forward baseline (`20f`) lowers $\Delta\mathrm{ZEC}$ by $\approx 0.04\text{–}0.06$ K because the first 20 yr of the 4 °C branch already warm faster than 2 °C ($+0.11$ K by yr 20); `piControl` linear drift subtraction changes nothing to 3 decimal places.

**UKESM1.2 3-member multi-GWL internal-variability validation** (`UKESM_TIPMIP_analysis`, 20-yr forward baseline, 20-yr centered eval window):
- 1.5 K: $Z_{50} = +0.043 \pm 0.169$, $Z_{150} = +0.046 \pm 0.176$, $Z_{250} = +0.124 \pm 0.106$ K
- 2.0 K: $Z_{50} = +0.109 \pm 0.127$, $Z_{150} = +0.075 \pm 0.150$, $Z_{250} = +0.129 \pm 0.117$ K
- 3.0 K: $Z_{50} = +0.095 \pm 0.035$, $Z_{150} = +0.380 \pm 0.074$, $Z_{250} = +0.539 \pm 0.173$ K
- 4.0 K: $Z_{50} = +0.215 \pm 0.037$, $Z_{150} = +0.474 \pm 0.059$, $Z_{250} = +0.633 \pm 0.062$ K
- 5.0 K: $Z_{50} = +0.105 \pm 0.113$, $Z_{150} = +0.384 \pm 0.179$, $Z_{250} = +0.565 \pm 0.142$ K
The 3-member mean $\Delta\mathrm{ZEC}_{250}(4\mathrm{K}-2\mathrm{K}) = +0.504$ K (vs. $+0.70$ K in single member `cy838`/`cz376` under 31c; single-pair IV SD $= 0.133$ K vs. conservative `piControl` estimate $0.239$ K, non-overlapping $0.252$ K). Note also that `Z_250` in `UKESM1-2` is slightly non-monotonic above 4 K ($4.0$ K: $+0.633 \pm 0.062$ K vs $5.0$ K: $+0.565 \pm 0.142$ K).

---

## 4. Two-Layer Energy-Balance Model Decomposition

We integrate the standard two-layer EBM (Held et al. / Geoffroy et al. / Armour 2024):
$$C_{\rm ml}\frac{dT}{dt} = F(t) + \lambda_0 T - \varepsilon\gamma(T - T_d), \qquad C_d\frac{dT_d}{dt} = \gamma(T - T_d), \qquad N = F + \lambda_0 T - (\varepsilon - 1)\gamma(T - T_d),$$
using an **exact augmented $4\times 4$ matrix exponential** for piecewise-linear forcing (`scipy.linalg.expm`). Pure-$\mathrm{CO}_2$ forcing uses the exact **Meinshausen et al. (2020)** Table 3 expression (verified line-by-line against `fair==2.2.5` `fair/forcing/ghg.py`: $a_1=-2.4785\times 10^{-7}$, $b_1=7.5906\times 10^{-4}$, $c_1=-2.1492\times 10^{-3}\sqrt{N_{\rm pi}}$, $d_1=5.2488$, $N_{\rm pi}=270$ ppb), tested against **Etminan et al. (2016)** and pure logarithmic forcing.

Because the EBM is strictly linear in $F(t)$, we decompose $\mathrm{ZEC}_{\rm EBM}(t \mid b) = \mathrm{ZEC}_{\rm therm}(t \mid b) + \mathrm{ZEC}_{\rm carb}(t \mid b)$ exactly (holding $F$ constant at $F_0 = F(t_{0,b})$ after cessation for the thermal term, and imposing $F_{\rm draw} = F - F_{\rm const}$ for the carbon term; max linearity error across all 9 models $= 7.99\times 10^{-15}$ K). Further, writing $C_4^{\rm sf}(t) = C_{4,0} \cdot [C_2(t)/C_{2,0}]$ splits $\Delta\mathrm{ZEC}_{\rm carb}$ identically into:
- $\Delta\mathrm{ZEC}_{\rm nonlog}$: state-dependent (non-logarithmic) CO₂ forcing difference evaluated at *identical* fractional drawdown, and
- $\Delta\mathrm{ZEC}_{\rm sinksat}$: difference caused purely by weaker fractional drawdown $C_4/C_{4,0} \ne C_2/C_{2,0}$ (evaluated at $C_{4,0}$), further partitioned via the carbon budget into $\Delta\mathrm{ZEC}_{\rm land}$ and $\Delta\mathrm{ZEC}_{\rm ocn}$.

### Table 2. Multi-model mean decomposition of $\Delta\mathrm{ZEC}$ across EBM & forcing variants ($n=9$, K)

| Variant | Year | ESM | EBM | $\Delta T_{\rm therm}$ | $\Delta T_{\rm carb}$ | [non-log, land, ocn] | Residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| **A: CMIP6 fits, Meinshausen 2020** | 50 | $+0.222 \pm 0.073$ | $+0.219 \pm 0.077$ | $+0.091 \pm 0.059$ | $+0.128 \pm 0.047$ | $[-0.025, +0.108, +0.045]$ | $+0.003 \pm 0.110$ |
| **A: CMIP6 fits, Meinshausen 2020** | 150 | $+0.360 \pm 0.124$ | $+0.446 \pm 0.222$ | $+0.262 \pm 0.169$ | $+0.184 \pm 0.103$ | $[-0.052, +0.152, +0.084]$ | $-0.086 \pm 0.217$ |
| **A: CMIP6 fits, Meinshausen 2020** | **250** | **$+0.514 \pm 0.252$** | **$+0.580 \pm 0.374$** | **$+0.389 \pm 0.270$** | **$+0.191 \pm 0.159$** | **$[-0.071, +0.156, +0.107]$** | **$-0.066 \pm 0.242$** |
| A-etm: Etminan 2016 RF | 250 | $+0.514 \pm 0.252$ | $+0.588 \pm 0.377$ | $+0.390 \pm 0.272$ | $+0.198 \pm 0.161$ | $[-0.067, +0.157, +0.107]$ | $-0.074 \pm 0.245$ |
| A-log: Pure log model $F_{2\times}$ | 250 | $+0.514 \pm 0.252$ | $+0.495 \pm 0.267$ | $+0.285 \pm 0.199$ | $+0.210 \pm 0.125$ | $[0.000, +0.125, +0.086]$ | $+0.019 \pm 0.190$ |
| **A-150: Uniform 150-yr CMIP6 fits** | 250 | $+0.514 \pm 0.252$ | $+0.468 \pm 0.243$ | $+0.300 \pm 0.173$ | $+0.168 \pm 0.131$ | $[-0.066, +0.137, +0.098]$ | $+0.046 \pm 0.268$ |
| A-nrfix: NorESM fixed $C_{\rm ml}=8,\varepsilon=1.2$* | 250 | $+0.514 \pm 0.252$ | $+0.615 \pm 0.461$ | $+0.407 \pm 0.313$ | $+0.208 \pm 0.193$ | $[-0.075, +0.170, +0.113]$ | $-0.100 \pm 0.306$ |
| B: TIPMIP-calibrated $\lambda_0$ | 250 | $+0.514 \pm 0.252$ | $+0.373 \pm 0.204$ | $+0.226 \pm 0.133$ | $+0.147 \pm 0.122$ | $[-0.057, +0.116, +0.088]$ | $+0.142 \pm 0.152$ |
| C: Common mean CMIP6 EBM | 250 | $+0.514 \pm 0.252$ | $+0.605 \pm 0.237$ | $+0.396 \pm 0.089$ | $+0.209 \pm 0.170$ | $[-0.071, +0.145, +0.135]$ | $-0.091 \pm 0.298$ |
| D: Common UKESM1.0-LL (log $F_{2\times}=3.7$) | 250 | $+0.514 \pm 0.252$ | $+0.773 \pm 0.271$ | $+0.443 \pm 0.083$ | $+0.330 \pm 0.217$ | $[0.000, +0.174, +0.155]$ | $-0.258 \pm 0.322$ |

*\*Disclosed bound hit:* in `A-nrfix`, `NorESM2-LM` hits the lower forcing bound $F_{4\times}=4.5\ \mathrm{W\,m^{-2}}$ ($F_{2\times}=2.25$, ECS $=4.88$ K), which is unphysically low; `A-150` uses the uniform 150-yr Geoffroy (2013) window across all 9 models (where `NorESM2-LM` gives $\lambda=-1.430$, $F_{2\times}=4.66$, ECS $=3.26$ K — still sensitive to its strong curvature).

*Structural interpretation:* Note the sign shift of the residual between Variant A ($-0.066$ K) and Variant B ($+0.142$ K). Variant B fits $\lambda_0$ directly to the transient TIPMIP ramp+branches, yielding systematically stronger damping ($\lambda_{\rm TIPMIP}$ is $0.14\text{–}0.55\ \mathrm{W\,m^{-2}\,K^{-1}}$ more negative than CMIP6 `abrupt-4xCO2` $\lambda_0$, reflecting the stronger transient pattern effect and/or forcing-definition difference). Regardless of parameterization, **$\Delta T_{\rm therm}$ is the largest single positive term at year 250 across all variants ($+0.23$ to $+0.44$ K)**, while **$\Delta T_{\rm nonlog}$ is consistently negative ($-0.057$ to $-0.075$ K)** because Meinshausen/Etminan radiative sensitivity $dF/d\ln C$ rises by $\sim 8\text{–}10\%$ from $C_{2,0}$ to $C_{4,0}$, making drawdown slightly more cooling at 4 °C.

### Table 3. Per-model year-250 decomposition (Variant A) and CMIP6 EBM parameters

| Model | $\lambda_0$ | $\gamma$ | $C_{\rm ml}$ | $C_d$ | $\varepsilon$ | $F_{2\times}$ | $\mathrm{ZEC}_2$ | $\mathrm{ZEC}_4$ | $\Delta\mathrm{ZEC}$ | EBM | $\Delta T_{\rm thm}$ | $\Delta T_{\rm crb}$ | [nl, land, ocn] | Resid | IV SD |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ACCESS-ESM1-5` | $-0.771$ | 0.698 | 7.79 | 84.5 | 1.349 | 3.27 | $+0.33$ | $+1.07$ | $+0.73$ | $+0.89$ | $+0.60$ | $+0.29$ | $[-0.07,+0.22,+0.14]$ | $-0.16$ | 0.07 |
| `CESM2` | $-0.603$ | 0.640 | 8.77 | 99.8 | 1.084 | 3.46 | $+0.42$ | $+0.81$ | $+0.38$ | $+0.78$ | $+0.52$ | $+0.26$ | $[-0.07,+0.20,+0.13]$ | $-0.40$ | 0.12 |
| `EC-Earth3-ESM-1` | $-0.850$ | 0.715 | 5.58 | 34.3 | 0.942 | 3.53 | $-0.16$ | $+0.11$ | $+0.27$ | $+0.23$ | $+0.05$ | $+0.18$ | $[-0.08,+0.33,-0.06]$ | $+0.04$ | 0.30 |
| `GFDL-ESM2M`* | $-1.242$ | 0.684 | 6.23 | 113.3 | 0.875 | 3.28 | $+0.35$ | $+0.63$ | $+0.28$ | $+0.52$ | $+0.27$ | $+0.25$ | $[-0.08,+0.23,+0.10]$ | $-0.24$ | 0.15 |
| `GISSE2.1-G-CC2` | $-1.366$ | 0.835 | 5.22 | 158.1 | 0.821 | 3.57 | $-0.07$ | $+0.47$ | $+0.55$ | $+0.43$ | $+0.19$ | $+0.24$ | $[-0.06,-0.10,+0.40]$ | $+0.11$ | 0.04 |
| `IPSL-CM6-ESMCO2` | $-0.660$ | 0.415 | 8.62 | 81.2 | 1.085 | 3.25 | $-0.36$ | $+0.03$ | $+0.39$ | $+0.27$ | $+0.38$ | $-0.11$ | $[-0.07,+0.02,-0.06]$ | $+0.13$ | 0.15 |
| `MIROC-ES2L` | $-1.382$ | 0.735 | 8.50 | 168.8 | 0.738 | 3.52 | $-0.37$ | $-0.04$ | $+0.32$ | $+0.34$ | $+0.18$ | $+0.16$ | $[-0.06,+0.04,+0.19]$ | $-0.01$ | 0.05 |
| `NorESM2-LM`† | $-0.425$ | 0.712 | 4.00 | 172.6 | 2.200 | 2.95 | $-0.01$ | $+0.99$ | $+1.00$ | $+1.38$ | $+0.94$ | $+0.44$ | $[-0.09,+0.37,+0.16]$ | $-0.38$ | 0.04‡ |
| `UKESM1-2` | $-0.672$ | 0.653 | 6.80 | 63.4 | 0.834 | 3.39 | $+0.14$ | $+0.84$ | $+0.70$ | $+0.39$ | $+0.38$ | $+0.02$ | $[-0.05,+0.10,-0.04]$ | $+0.31$ | 0.24 |

\*`GFDL-ESM4` CMIP6 surrogate. †Hits optimization bounds $C_{\rm ml}=4.0, \varepsilon=2.2$ due to strong fast/slow pattern effect in 500-yr `abrupt-4xCO2`; see Variant `A-nrfix` sensitivity above. ‡`lag188` estimate from 250-yr `esm-piControl`.

---

## 5. Independent Ocean Heat Uptake, Carbon Budget, AMOC, and Williams (2025) Diagnostics

### Table 4. Approximate `thetao` ocean heat uptake $N(t)$ vs. EBM Variant A (4 depth-coordinate ESMs, W m⁻², `piControl`-drift-corrected)

Because 3D `areacello(z)` is not archived in the postprocessed repo, global OHC is computed with an approximate ocean-basin hypsometry factor (uniform-area upper bound in brackets).

| Model | 2 °C $N_{0\text{–}30}$ | 2 °C $N_{200\text{–}250}$ | 4 °C $N_{0\text{–}30}$ | 4 °C $N_{200\text{–}250}$ | $N_4 / N_2$ (yr 200–250) | EBM $N_4 / N_2$ |
|---|---:|---:|---:|---:|---:|---:|
| `CESM2`* | 0.94 [0.98] | 0.39 [0.43] (EBM 0.38) | 1.70 [1.80] | 0.99 [1.06] (EBM 0.75) | **2.50** [2.46] | 1.97 |
| `EC-Earth3-ESM-1` | 0.67 [0.77] | 0.20 [0.28] (EBM $-0.08$) | 1.16 [1.34] | 0.52 [0.67] (EBM $-0.08$) | **2.63** [2.37] | 1.10† |
| `GFDL-ESM2M` | 1.17 [1.39] | 0.43 [0.52] (EBM 0.26) | 1.71 [2.01] | 0.92 [1.14] (EBM 0.58) | **2.13** [2.22] | 2.20 |
| `IPSL-CM6-ESMCO2` | 0.64 [0.82] | 0.25 [0.39] (EBM 0.22) | 1.08 [1.32] | 0.55 [0.76] (EBM 0.41) | **2.21** [1.97] | 1.85 |

*`CESM2` `piControl` `thetao` drift is $+0.09\ \mathrm{W\,m^{-2}}$ (largest of the 4 models; already subtracted). †`EC-Earth3-Veg` 150-yr `abrupt-4xCO2` fit yielded an overly shallow $C_d = 34.3\ \mathrm{W\,yr\,m^{-2}\,K^{-1}}$; the real `EC-Earth3-ESM-1` deep ocean keeps absorbing heat with $N_4/N_2 = 2.63$ (hypsometric) / $2.37$ (uniform) at years 200–250.

### Table 5. Carbon budget (yr 0–250, GtC), fractional drawdown, and AMOC at 26.5°N (Sv)

| Model | $f_{\rm draw}$ (2 °C, 4 °C) | 2 °C ($\Delta A, \Delta O, \Delta L$, res) | 4 °C ($\Delta A, \Delta O, \Delta L$, res) | Land src | AMOC $\Delta$ (2 °C, 4 °C, diff) |
|---|---:|---:|---:|---|---:|
| `ACCESS-ESM1-5` | 17.5%, 11.1% | $(-216.6,+217.0,+10.1,+10.4)$ | $(-216.2,+302.7,-65.6,+20.9)$ | `cVeg+cSoil` | $(-1.0,-2.3,-1.4)$ |
| `CESM2` | 18.3%, 13.9% | $(-208.4,+148.2,+54.8,-5.3)$ | $(-235.5,+188.0,+38.0,-9.6)$ | `cum_nbp` | $(-2.8,-9.0,-6.2)$ |
| `EC-Earth3-ESM-1` | 21.8%, 18.5% | $(-247.2,+175.9,+72.1,+0.8)$ | $(-312.6,+277.4,+37.5,+2.4)$ | `cLand_stock` | $(-2.9,-5.5,-2.6)$ |
| `GFDL-ESM2M` | 23.4%, 16.6% | $(-335.2,+325.1,+5.9,-4.3)$ | $(-434.3,+552.0,-121.2,-3.5)$ | `cum_nbp` | $(-0.1,-3.8,-3.7)$ |
| `GISSE2.1-G-CC2` | 17.1%, 9.9% | $(-214.6,+254.0,-36.7,+2.7)$ | $(-240.0,+241.5,-1.1,+0.4)$ | `cum_nbp` | $(-1.8,-18.0,-16.2)$ |
| `IPSL-CM6-ESMCO2` | 18.6%, 19.4% | $(-192.1,+162.8,+22.6,-6.6)$ | $(-299.4,+258.0,+33.6,-7.8)$ | `cLand_stock` | $(-0.9,-0.4,+0.5)$ |
| `MIROC-ES2L` | 20.6%, 15.7% | $(-290.5,+296.0,+1.3,+6.8)$ | $(-392.5,+409.2,-9.5,+7.2)$ | `cum_nbp` | n/a |
| `NorESM2-LM` | 25.4%, 16.0% | $(-373.0,+287.0,+81.0,-5.0)$ | $(-397.5,+416.2,-27.7,-9.0)$ | `cum_nbp` | $(-3.1,-8.8,-5.8)$ |
| `UKESM1-2` | 14.1%, 13.5% | $(-135.6,+117.2,+19.3,+1.0)$ | $(-185.9,+173.9,+12.3,+0.4)$ | `cum_nbp` | $(-2.2,-4.9,-2.7)$ |

**Key highlights:** Three models undergo large land-carbon sink reversals between 2 °C and 4 °C (`GFDL-ESM2M`: $+5.9 \to -121.2$ GtC; `NorESM2-LM`: $+81.0 \to -27.7$ GtC; `ACCESS-ESM1-5`: $+10.1 \to -65.6$ GtC; note in `ACCESS-ESM1-5`, the residual difference $+20.9 - 10.4 = +10.5$ GtC adds $\approx +0.046$ K into `d_ocn_sat = +0.14 K`, versus $\le 0.028$ K in all other 8 models). `GISSE2.1-G-CC2` is the *only* model whose absolute ocean CO₂ uptake falls at 4 °C ($+254.0 \to +241.5$ GtC), coinciding with an $-18.0$ Sv AMOC collapse ($23.4 \to 5.4$ Sv). Across the 8 models with AMOC output, however, `ddAMOC_250` shows no linear correlation with global $\Delta\mathrm{ZEC}_{250}$ ($r = -0.105, p = 0.805$) or Variant-A residual ($r = +0.030, p = 0.943$).

**Cross-model correlation sensitivity at year 250** (explicitly qualifying `NorESM2-LM` and fit-window leverage):
- Variant A full-length ($n=9$): $r_{\rm ebm}=+0.767$ ($p=0.0158$), $r_{\rm thm}=+0.816$ ($p=0.0073$), CMIP6 ECS $r=+0.607$ ($p=0.083$), $\Delta T_{\rm carb}$ $r=+0.417$ ($p=0.264$).
- Variant A full-length, **excluding `NorESM2-LM` ($n=8$)**: $r_{\rm ebm}=+0.449$ ($p=0.264$), $r_{\rm thm}=+0.586$ ($p=0.127$).
- **Uniform 150-yr CMIP6 fits (`A-150`, $n=9$)**: $r_{\rm ebm}=+0.415$ ($p=0.267$), $r_{\rm thm}=+0.437$ ($p=0.240$).
- Variant B (transient TIPMIP $\lambda_0$): $r_{\rm ebm}=+0.798$ ($p=0.0099$; $n=8$ excl. `NorESM2-LM`: $+0.582, p=0.130$), $r_{\rm thm}=+0.872$ ($p=0.0021$; $n=8$: $+0.772, p=0.025$).
- Variant C (common mean EBM, $n=9$): $r_{\rm ebm}=+0.257$ ($p=0.505$), $r_{\rm thm}=-0.048$ ($p=0.903$).

Thus, while **ensemble-mean dominance of $\Delta T_{\rm therm}$ is robust across all variants**, attributing 67% of the *inter-model variance* to Variant-A $\Delta T_{\rm therm}$ is fragile and depends heavily on `NorESM2-LM`'s 500-yr fit.

**Comparison with Williams et al. (2025) normalized framework** (`bg-22-7167-2025`, ZECMIP 1000 PgC yr-50: `ZEC_50 = -0.11 ± 0.19 K`, range $[-0.30, +0.28]$ K, geometric ZEC $0.93 \pm 0.11$; note that below we combine EBM Variant A `N` with ESM `T` in `R/F` and `1/λ_eff`, so `1/λ_eff` is an effective diagnostic ratio rather than direct ESM TOA feedback):
- TIPMIP yr 50 (2 °C): geomZEC $= 1.006 \pm 0.061$ = thm ($1.139 \pm 0.060$) $\times$ rad ($1.037 \pm 0.012$) $\times$ carb ($0.852 \pm 0.043$).
- TIPMIP yr 50 (4 °C): geomZEC $= 1.059 \pm 0.040$ = thm ($1.102 \pm 0.040$) $\times$ rad ($1.021 \pm 0.008$) $\times$ carb ($0.941 \pm 0.025$).
- TIPMIP yr 250 (2 °C): geomZEC $= 1.023 \pm 0.158$ (excess CO₂ fraction falls to $0.646 \pm 0.043$, i.e., **$-35.4\%$** removed).
- TIPMIP yr 250 (4 °C): geomZEC $= 1.139 \pm 0.109$ (excess CO₂ fraction falls to $0.804 \pm 0.055$, i.e., only **$-19.6\%$** removed).

---

## 6. Convergence Tests

### Table 6a. Two-layer EBM time-step convergence (reference: exact matrix exponential at $\Delta t = 0.05$ yr)

| Scheme | $\Delta t$ [yr] | $\max|T - T_{\rm ref}|$ [K] | $\max|\Delta\mathrm{ZEC}_{250} - \mathrm{ref}|$ [K] |
|---|---:|---:|---:|
| Forward Euler | 1.0000 | $1.123 \times 10^{-2}$ | $1.518 \times 10^{-3}$ |
| Forward Euler | 0.5000 | $5.013 \times 10^{-3}$ | $7.494 \times 10^{-4}$ |
| Forward Euler | 0.2500 | $2.408 \times 10^{-3}$ | $3.725 \times 10^{-4}$ |
| Forward Euler | 0.1250 | $1.181 \times 10^{-3}$ | $1.857 \times 10^{-4}$ |
| Forward Euler | 0.0625 | $5.852 \times 10^{-4}$ | $9.273 \times 10^{-5}$ |
| RK4 | 1.0000 | $2.596 \times 10^{-5}$ | $8.537 \times 10^{-7}$ |
| RK4 | 0.5000 | $1.314 \times 10^{-6}$ | $4.320 \times 10^{-8}$ |
| RK4 | 0.2500 | $7.397 \times 10^{-8}$ | $2.431 \times 10^{-9}$ |
| RK4 | 0.1250 | $4.388 \times 10^{-9}$ | $1.440 \times 10^{-10}$ |
| RK4 | 0.0625 | $2.672 \times 10^{-10}$ | $8.576 \times 10^{-12}$ |
| **Exact matrix exp (used)** | **1.0000** | **$5.373 \times 10^{-13}$** | **$2.194 \times 10^{-13}$** |
| Exact matrix exp | 0.1250 | $4.894 \times 10^{-13}$ | $1.994 \times 10^{-13}$ |

### Table 6b. CMIP6 `abrupt-4xCO2` fit-window convergence (long runs)

| Model | $n = 150$ yr | $n = 300$ yr | $n = 500$ yr | Full ($900/999$ yr) |
|---|---|---|---|---|
| `CESM2` | $\lambda=-0.686$, $C_d=72.9$, ECS $=6.00$ K | $\lambda=-0.680$, $C_d=80.4$, ECS $=5.77$ K | $\lambda=-0.662$, $C_d=87.5$, ECS $=5.58$ K | $\lambda=-0.603$, $C_d=99.8$, ECS $=5.74$ K |
| `IPSL-CM6A-LR` | $\lambda=-0.755$, $C_d=52.4$, ECS $=4.43$ K | $\lambda=-0.700$, $C_d=69.2$, ECS $=4.72$ K | $\lambda=-0.675$, $C_d=76.4$, ECS $=4.88$ K | $\lambda=-0.660$, $C_d=81.2$, ECS $=4.92$ K |
| `NorESM2-LM` | $\lambda=-1.430$, $C_d=140.6$, ECS $=3.26$ K | $\lambda=-0.628$, $C_d=164.3$, ECS $=5.35$ K | $\lambda=-0.425$, $C_d=172.6$, ECS $=6.96$ K | — |

---

## 7. Reproduction Command

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-009916/analyze_tipmip_zec.py
```

Outputs `submission/PC-009916/analysis_outputs.json` (~675 KB) in ~15 seconds on 1 CPU core using only `numpy`, `scipy`, and the compact JSON files in `submission/PC-009916/data/`.
