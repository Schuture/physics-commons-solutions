# Contribution of the Changing Forcing Mix to Time Variation of Historical Climate Feedback (PC-014661)

**Verdict: `partial`** — In a 10-model CMIP6 DAMIP ensemble (9 matched to peer-reviewed RFMIP `ERF_fsst` from Smith et al. 2020; 6 also checked directly against Zarr `piClim-histall`), the forcing-composition contribution $\lambda_{\rm mix}(w)$ is quantitatively **small** on historical rolling windows (`W = 20–60 yr`): its RMS is `0.029–0.040 W m^-2 K^-1`, representing **`5.7%–18.5%`** (mean; `4.7%–16.5%` median) of total historical feedback RMS (`11.0%` mean / `8.3%` median at `W = 30 yr`, i.e., `0.02%–10.26%` of variance if orthogonal), **`12.1%` mean / `8.9%` median** relative to direct Zarr `piClim-histall` across 6 models, and **below the 1σ `piControl` internal-variability floor in 9/9 Smith-matched models** (`SNR = 0.06–0.70`). In the **real climate system (1850–2024)**, typical magnitudes are also small (`|Δλ_mix|` median `0.042–0.115 W m^-2 K^-1`), *but* the sign and upper tail remain **poorly constrained** (OLS `1980–2024` vs `1950–1979`: median **`-0.004 [-0.274, +0.302]`**; cumulative `1995–2024` vs `1975–1994`: median **`-0.019 [-0.910, +0.541] W m^-2 K^-1`**; 5–95% Monte Carlo) because models disagree on the sign of $\delta\lambda_{\rm aer-GHG} \equiv \bar{\lambda}_{\rm aer} - \bar{\lambda}_{\rm GHG}$ (`-0.484` to `+0.443`; 5 negative, 4 positive under RFMIP `ERF_fsst`, vs `10/10` positive `+0.006` to `+0.305` under symmetric GFMIP `both` Green's functions), aerosol ERF carries wide uncertainty (`[-1.926, -0.254] W m^-2`), and mid-century (`1950–1979`) aerosol–GHG cancellation creates near-zero denominators and volcanic-timing sensitivity.

---

## 1. Executive Summary & Core Findings

1. **Exact closed-form decomposition (machine-precision closure).** Defining anomalies relative to `1850–1879` with full-length `piControl` linear drift removed, radiation downward ($\Delta N = F + \lambda\Delta T$, so $\lambda < 0$ is stabilizing; Myhre et al. 2024 uses $\alpha = -\lambda$), rolling-window OLS and cumulative-difference historical feedbacks decompose identically into four terms: forcing-mix ($\lambda_{\rm mix}$), diagonal intra-agent feedback change ($\Delta\lambda_{\rm intra}$), cross-agent orthogonality residual ($\Delta\lambda_{\rm cross}$, identically zero for cumulative differences), and omitted-forcing/nonlinearity/residual-IV ($\Delta\lambda_{\rm nl+om}$). Across all 10 models, windows, and epochs, maximum weight-sum error $|\sum_k s_k - 1|$ is **`4.44e-15`** and maximum algebraic closure error is **`1.78e-14 W m^-2 K^-1`**.
2. **Model-specific RFMIP ERF scaling is essential (unscaled AR6 ERF biases $\delta\lambda$ strongly negative).** Unscaled `AR6_ERF` aerosol yields $\delta\lambda = -0.242 \pm 0.330\text{ W m}^{-2}\text{ K}^{-1}$ across all 10 models (e.g., `IPSL-CM6A-LR`: `-0.959`, `GFDL-ESM4`: `-0.435`, `CanESM5`: `-0.211`), because model aerosol ERFs vary by >2× (`-0.63` to `-1.37 W m^-2` in Smith et al. 2020 Table 2). Scaling AR6 shapes to each model's peer-reviewed RFMIP `ERF_fsst` (Method A1) shifts the 9 Smith-matched models' mean to **`-0.080 ± 0.306`** (median `-0.043`, range `[-0.484, +0.443]`, **90% bootstrap CI** `[-0.236, +0.081]`, `[5, 50, 95]` percentiles), and `A1-trop` (`ts_adj`-only subtraction from Smith et al. 2020 Tables 4–5) gives **`-0.063 ± 0.322`** (median `+0.088`). Downloaded Zarr `piClim-4xCO2`, `piClim-aer`, and `piClim-ghg` agree with Smith et al. (2020) Table 2 to **`0.00–0.04 W m^-2`** on all physics-matched pairs.
3. **Cross-check with Myhre et al. (2024), Salvi et al. (2022), and Mutton et al. (2024).** Under Method A1 (`hist-GHG` reference, `ERF_fsst`), 9-model geometric-mean transient aerosol efficacy $E_{\rm aer} = \lambda_{\rm GHG}/\lambda_{\rm aer}$ is **`0.880 ± 0.110`** (5-yr `2010–2014`), **`0.878 ± 0.143`** (10-yr `2005–2014`), **`0.894 ± 0.177`** (20-yr `1995–2014`), and **`0.966 ± 0.207`** (OLS `1850–2014`), all falling inside the `0.98 ± 0.42` (5-yr; `1.09 ± 0.46` 10-yr) band reported by Myhre et al. (2024, opened full text; smaller SD here reflects 3–5-member averaging and `hist-GHG` vs noisy `1pctCO2` yr-70 denominator). Referenced to `abrupt-4xCO2` $\lambda_{4\times}$, $E_{\rm aer}$ drops to **`0.659 ± 0.207`** because `hist-GHG` itself is more stabilizing than `abrupt-4xCO2`. `HadGEM3-GC31-LL` (`M=4`) gives $\delta\lambda_{\rm A1} = +0.112$ and forcing-free 6-GFMIP mean $+0.111$ (`E_c10 = 1.04`), matching Mutton et al. (2024, abstract only). Forcing-free 6-GFMIP `both` gives positive $\delta\lambda_{\rm GF}$ in **10/10 models** (`+0.122 ± 0.107`, `[+0.006, +0.305]`), consistent in sign with Salvi et al. (2022, abstract only), yet correlates strongly with Method A1 (`r = +0.671`, `p_perm = 0.054`, `n=9`) while offset by `~0.20 W m^-2 K^-1` (largest gaps in `MRI-ESM2-0` `-0.526` and `GISS-E2-1-G` `-0.426`, which also carry the largest negative aerosol cloud rapid adjustments in Smith et al. 2020 Table 5: `-0.68` and `-0.93 W m^-2`).
4. **CMIP6 DAMIP time-variation attribution is small in rolling windows and below the internal-variability floor.** On well-conditioned rolling windows (`Var(T_sum) >= 0.015 K^2`, `end_year >= 1900`), $\mathrm{RMS}(\lambda_{\rm mix})$ stays nearly constant at `0.029–0.040 W m^-2 K^-1` across `W = 20–60 yr`, while total $\mathrm{RMS}(\lambda_{\rm hist})$ declines from `0.519` (`W=20`) to `0.265` (`W=60`), raising the amplitude ratio $\mathrm{RMS}_{\rm mix}/\mathrm{RMS}_{\rm hist}$ from `5.7%` to `18.5%` (`11.0%` mean / `8.3%` median at `W=30 yr`; `0.02%–10.26%` variance fraction `ratio^2`). Against direct Zarr `piClim-histall` (6 models, `W=30 yr`), $\mathrm{RMS}_{\rm mix}/\mathrm{RMS}_{\rm A2}$ averages **`12.1%`** (median **`8.9%`**). In all 9/9 Smith-matched models, 30-yr $\mathrm{RMS}(\lambda_{\rm mix})$ lies below the 1σ `piControl` internal-variability floor (`SNR = 0.06–0.70`, even for `3–5`-member ensemble means). By contrast, in the amplified mid-century cumulative comparison (`1995–2014` minus `1955–1974`, where `dT_sum` shrinks to `-0.18` to `+0.51 K`), `|Δλ_mix|` averages `0.734` (median `0.622`) vs `|Δλ_intra|` `0.772` (median `0.388 W m^-2 K^-1`) — demonstrating that near-cancellation amplifies forcing-composition shifts just as strongly as denominator noise.
5. **Real climate system (1850–2024): small typical shift, sign-indeterminate tails, smaller than recent observed SST-pattern shift.** Combining `ERF_best_1750-2024.csv` (initialized at `1750`, anomalies rel `1850–1879`), `cmip6_twolayer.csv` (exact matrix-exponential solver), AR6 SSP2-4.5 aerosol ERF 5–95% bounds (`[-1.926, -0.254] W m^-2` at 2014 rel 1850), and inter-model $\delta\lambda$ spread yields:
   - **OLS `1980–2024` vs `1950–1979` (`A1`, `N=40,000`):** median **`-0.004 [-0.274, +0.302] W m^-2 K^-1`** (`|Δλ_mix|` median `0.076`, 95th `0.382`; `P(>0) = 0.461`, `97.3%` valid), vs **observed SST-pattern GF shift** (3 datasets × 6 GFMIP GFs, `n=18`) **`-0.429 ± 0.267`** (`[-1.117, -0.047]`, all 18/18 negative!). Note that `1950–1979` forced OLS weights are volcanic-timing-sensitive (`ERF_best`: `s_aer = -0.375` vs `AR6_ERF`: `+0.711`, while anthropogenic-only `s_aer` is stable at `-2.415` vs `-1.918`).
   - **Cumulative `1995–2024` vs `1975–1994` (`A1`, `N=40,000`):** median **`-0.019 [-0.910, +0.541]`** (`|Δλ_mix|` median `0.115`, 95th `1.128`; `81.5%` well-conditioned `dT_sum >= 0.15 K`), vs **GF-based MC (`N=10,000`)** **`+0.058 [-0.034, +0.580]`** (`P(>0) = 0.872`) and **observed GF shift** **`-0.178 ± 0.224`** (`[-0.609, +0.285]`).
   - **Singularity-free differential flux (`1995–2024` minus `1955–1974`, `100%` valid):** $\Delta R_{\rm mix} = +0.012 [-0.140, +0.195]\text{ W m}^{-2}$, normalized $\Delta\lambda_{\rm diff} = +0.010 [-0.119, +0.177]\text{ W m}^{-2}\text{ K}^{-1}$ (`|p50| = 0.042`).
   - For context, the single-agent 2-layer EBM ocean-heat-uptake efficacy shift is only `-0.012` (cum `95–24 vs 75–94`) and `+0.023` (OLS `80–24 vs 50–79`).

---

## 2. Literature Triage & Positioning

Prior to modeling, we checked the posed problem and recent literature (2022–2026) via full-text XML downloads and OpenAlex/web searches:

- **Ceppi et al. (2026), *Geosci. Model Dev.* 19, 8693** (`10.5194/gmd-19-8693-2026`, **opened XML** Sec. 2.2): Explicitly restates PC-014661 as open: *"The results are however highly model dependent, and it remains therefore uncertain to what extent changes in the relative strength of diverse forcing agents may contribute to time variation in historical climate feedback."*
- **Myhre, Byrom, Andrews, Forster & Smith (2024), *Front. Clim.* 6, 1397358** (`10.3389/fclim.2024.1397358`, **opened full text**): Computes transient efficacy $E_i = \alpha_{\rm CO2}/\alpha_i$ across 17 CMIP6 models using `1pctCO2` at year 70 as reference, `ERF_trop` from RFMIP, and last 5 yr (sensitivity: 10 yr) minus `piControl`. Reports `hist-aer` geometric mean **`0.98` (SD `0.42`)** for 5 yr and **`1.09` (SD `0.46`)** for 10 yr, tropical aerosol ERF ratio correlated **`-0.58`** with efficacy, and land-fraction correlation `-0.25`. Does **not** decompose rolling-window historical $\lambda(t)$ into forcing-composition vs intra-agent vs internal variability.
- **Smith et al. (2020), *Atmos. Chem. Phys.* 20, 9591–9618** (`10.5194/acp-20-9591-2020`, **opened full XML** Tables 1, 2, 4, 5): Source of peer-reviewed year-2014 fixed-SST RFMIP ERFs (`4xCO2`, `WMGHGs`, `Aerosols`, `LandUse`, `Anthropogenic`) and `ts`/`cl` rapid adjustments for 9 of our 10 models (`GISS-E2-1-G` `p1` and `p3` separated).
- **Salvi, Ceppi & Gregory (2022), *Geophys. Res. Lett.* 49, e2022GL097766** (`10.1029/2022gl097766`, **abstract only — Wiley PDF not opened**): Across 7 CMIP6 models, reports net radiative feedback more amplifying for aerosol than GHG forcing (attributed to northern extratropical forcing distribution and boundary-layer stability/low clouds). Does not quantify the resulting time variation against internal variability.
- **Mutton et al. (2024), *J. Geophys. Res. Atmos.* 129** (`10.1029/2024jd041137`, **abstract only — full PDF not opened**): 47-member HadGEM3-GC3.1-LL ensembles (`historical, hist-ghg, hist-aer, hist-nat`); finds forcing-efficacy differences small in this model while initial-condition SST-pattern variability produces EffCS spanning ~3–6 K.
- **Zhou et al. (2023), *Geophys. Res. Lett.* 50, e2022GL101700** (`10.1029/2022gl101700`, **abstract only**): Single-model (CESM1) Green's function + state-dependence reconstruction of efficacy across 10 abrupt forcing agents.
- **Lin, Cesana, Proistosescu, Zelinka & Armour (2024), *J. Clim.*** (`10.1175/JCLI-D-24-0014.1`, **abstract only**): Companion framing decomposing low-cloud feedback time variation into *forced vs unforced* SST patterns in large ensembles (aerosols delay forced dominance by 10–20 yr), rather than decomposing multi-agent efficacy across DAMIP models.
- **Tam et al. (2026), *Atmos. Chem. Phys.* 26, 4289–4311** (**web-search summary only — full text not opened**): Attributes low-cloud radiative pattern effect primarily to Southern Hemisphere marine EIS and cloud-sensitivity differences across models.

No opened 2024–2026 study was found that performs a multi-model exact forcing-composition vs intra-agent vs internal-variability rolling decomposition of CMIP6 DAMIP feedbacks combined with forcing-free Green's functions and a real-world 1850–2024 uncertainty propagation.

---

## 3. Data Audit & Methodology

### 3.1 CMIP6 DAMIP, DECK & RFMIP Ensemble Audit

We extracted 10 CMIP6 models (all complete Pangeo GCS DAMIP models with `historical, hist-GHG, hist-aer` and `ts, tas, rsut, rlut, rsdt` on monthly `Amon`, capped at up to 5 global-mean members and 3 2D ocean-masked `ts` members averaged into `ts_2d_em`, physics-matched to `p1`), regridded to `2.5° × 2.5°` (packed at `0.005 K` `int16` resolution in `data/damip_bundle.npz`, 53 MB). All `piControl` and `abrupt-4xCO2` series come from CMIP6 DECK archives (linear drift rates $b_N, b_T$ fitted over the full 250–300 yr `piControl` length).

| Model | $M_{\rm hist}$ (GM/2D) | $M_{\rm GHG}$ | $M_{\rm aer}$ | $M_{\rm nat}$ | `piC` (yr) | $b_N$ (W m$^{-2}$/c) | $\lambda_{4\times}$ | ECS (K) | Smith `WMGHGs` | Smith `Aer` | $s_{\rm aer}$ | Zarr vs Smith `4xCO2` / `aer` | Variant notes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| `BCC-CSM2-MR`* | 3/3 | 3 | 3 | 3 | 250 | -0.017 | -1.028 | 3.03 | N/A | N/A | 1.00 | N/A | Absent from Smith 2020 & Pangeo RFMIP (AR6 fallback) |
| `CESM2` | 5/3 | 3 | 1 | 3 | 300 | -0.007 | -0.636 | 5.20 | +3.03 | -1.37 | 1.23 | +8.90/+8.91 | All `r1i1p1f1` |
| `CNRM-CM6-1` | 5/3 | 5 | 5 | 4 | 300 | +0.017 | -0.732 | 4.92 | +2.74 | -1.15 | 1.03 | +7.98/+8.00 | All `r1i1p1f2` |
| `CanESM5` | 5/3 | 5 | 5 | 4 | 300 | +0.009 | -0.659 | 5.61 | +2.87 | -0.85 | 0.76 | +7.60/+7.61 | Coupled `p1f1`; `piClim-*` paired `p2f1` (wind-stress remapping/Antarctic mask) |
| `GFDL-ESM4` | 1/1 | 1 | 1 | 3 | 300 | +0.020 | -1.352 | 2.66 | +3.23 | -0.70 | 0.63 | +7.74/+7.74; -0.70/-0.70 | All `r1i1p1f1`; `piClim-ghg` +3.21 vs +3.23 |
| `GISS-E2-1-G` | 5/3 | 5 | 5 | **0** | 300 | -0.004 | -1.445 | 2.72 | +2.89 | -1.32 | 1.18 | +7.12/+7.35 | No `hist-nat`; `piClim-4xCO2` `f2` vs `piClim-control` `f1` (0.23 offset) |
| `HadGEM3-GC31-LL` | 4/3 | 4 | 4 | 4 | 250 | -0.006 | -0.622 | 5.56 | +3.11 | -1.10 | 0.99 | +8.08/+8.09 | `piControl` `f1`; `4xCO2`/`piClim-*` `f3` |
| `IPSL-CM6A-LR` | 5/3 | 5 | 5 | 4 | 300 | -0.012 | -0.769 | 4.52 | +2.82 | -0.63 | 0.56 | +8.01/+8.00; -0.59/-0.63 | All `r1i1p1f1` |
| `MIROC6` | 5/3 | 3 | 3 | **0** | 300 | +0.004 | -1.462 | 2.57 | +2.69 | -1.04 | 0.93 | +7.33/+7.32; -1.06/-1.04 | No `hist-nat`; all `r1i1p1f1` |
| `MRI-ESM2-0` | 5/3 | 3 | 3 | 3 | 300 | -0.010 | -1.069 | 3.15 | +3.03 | -1.21 | 1.09 | +7.66/+7.65; -1.21/-1.21 | All `r1i1p1f1` |

*Notes:* `Smith 2020` `WMGHGs` and `Aerosols` are year-2014 fixed-SST ERFs rel 1850 (`W m^-2`). `s_aer` = `Smith_Aerosols / AR6_aerosol(2014 rel 1850)` where `AR6_aerosol(2014 rel 1850) = -1.115 W m^-2` and `AR6_wmghg(2014 rel 1850) = +2.901 W m^-2`. Missing `hist-nat` in `GISS-E2-1-G` and `MIROC6` leaves natural/volcanic variance inside $\Delta\lambda_{\rm nl+om}$ for those two models. Single-member `GFDL-ESM4` (`M=1`) and `hist-aer` `CESM2` (`M=1`) carry larger internal variability.

### 3.2 Exact Algebraic Decomposition

For each experiment $e \in \{\text{hist}, \text{GHG}, \text{aer}, \text{nat}\}$, define $R_e(t) \equiv \Delta N_e(t) - F_e(t)$, $T_{\rm sum} = \sum_k \Delta T_k$, and $R_{\rm sum} = \sum_k R_k$ over $k \in \{\text{GHG}, \text{aer}, \text{nat}\}$. For any window $w$ with $\mathrm{Var}_w(T_{\rm sum}) > 0$, define the OLS warming-trend weights:
$$s_k(w) \equiv \frac{\mathrm{Cov}_w(\Delta T_k, T_{\rm sum})}{\mathrm{Var}_w(T_{\rm sum})}, \qquad \sum_k s_k(w) \equiv 1.$$
With constant baseline agent feedbacks $\bar{\lambda}_k$ (primary: full `1850–2014` OLS, setting $\bar{\lambda}_{\rm nat} = \bar{\lambda}_{\rm GHG}$ to avoid noisy `hist-nat` amplification; baseline and `lam_nat = own` sensitivities tested in §5.2/§7):
$$\lambda_{\rm hist}(w) = \underbrace{\sum_k s_k(w)\,\bar{\lambda}_k}_{\lambda_{\rm mix}(w)} + \underbrace{\sum_k s_k(w)\big(\lambda_k(w) - \bar{\lambda}_k\big)}_{\Delta\lambda_{\rm intra}(w)} + \underbrace{\Delta\lambda_{\rm cross}(w)}_{\text{orthogonality}} + \underbrace{\big(\lambda_{\rm hist}(w) - \lambda_{\rm sum}(w)\big)}_{\Delta\lambda_{\rm nl+om}(w)},$$
where $\Delta\lambda_{\rm cross}(w) \equiv \sum_k \mathrm{Cov}_w(R_k - \bar{\lambda}_k\Delta T_k, T_{\rm sum})/\mathrm{Var}_w(T_{\rm sum}) - \Delta\lambda_{\rm intra}(w)$ accounts strictly for cross-agent covariances. For cumulative-difference anomalies ($\omega_k = \Delta\bar{T}_k/\Delta\bar{T}_{\rm sum}$), $\Delta\lambda_{\rm cross} \equiv 0$ identically. Achieved maximum errors: $|\sum s_k - 1| \le 4.44\times 10^{-15}$, closure error $\le 1.78\times 10^{-14}\text{ W m}^{-2}\text{ K}^{-1}$.

### 3.3 Four Independent Feedback Estimation Methods

- **Method A1 (Primary — Smith 2020 RFMIP scaling + AR6 shapes):** Scales `AR6_ERF` `wmghg` and `aerosol` shapes (rel 1850) to each model's Smith et al. (2020) Table 2 year-2014 ERF (`other_anthro` and `nat` unscaled; first 30 yr mean subtracted to match anomaly baseline). Sensitivity `A1-trop` subtracts Smith et al. (2020) Tables 4–5 surface-temperature adjustment `ts_adj` only (whereas Myhre et al. 2024's full `ERF_trop` also removes associated tropospheric temperature and water-vapor adjustments).
- **Method A2 (Direct Zarr `piClim-histall`):** Uses `piClim-histall - piClim-control` directly for 6 models (5-yr boxcar smoothing over non-volcanic years only, keeping `1883–85, 1902–04, 1963–65, 1982–84, 1991–93` intact; raw also stored).
- **Method B (Model-internal regression):** OLS $\Delta N_k = c_k F_k^{\rm AR6} + \bar{\lambda}_k \Delta T_k$ (zero external amplitude assumption; diagnoses collinearity via `corr(F_k, dT_k)`).
- **Method C (Forcing-free Green's functions):** Exact conservative area-weighted regridding of 6 GFMIP matrices (`cam4_warming`, `cam5_both`, `canesm5_both`, `echam6_both`, `gfdlam4_both`, `hadcm3_both`) plus `zhou2020` (`NET, SWCLD, LWCLD, ALB, NONCLD = PL+LR+WV+RH` in `W m^-2 K^-1`; excludes `zhou2020_TS`, which has units `K/K`), producing $\Delta R_e^{\rm GF}(t) = \sum_i G_i w_i \Delta\mathrm{SST}_{e,i}(t)$ normalized by global-mean `tas` anomaly $\Delta T_e$ (and checked against masked-ocean $\Delta\mathrm{SST}$).

---

## 4. CMIP6 Multi-Model Agent Feedbacks & Efficacies

![CMIP6 DAMIP Aerosol vs GHG Feedbacks and Efficacies](fig1_agent_feedbacks_and_efficacies.png)

| Model | $\bar{\lambda}_{\rm GHG}$ (A1) | $\bar{\lambda}_{\rm aer}$ (A1) | $\delta\lambda_{\rm A1}$ (OLS) | $\delta\lambda_{\rm A1}$ (cum20) | $\delta\lambda_{\rm trop}$ | $\delta\lambda_{\rm AR6}$ | $\delta\lambda_{\rm B}$ | `B` $c_{\rm aer}$ / $r_{FT}$ | $\delta\lambda_{\rm GF}$ (6-GF) | $E_{\rm ols}$ | $E_{\rm c20}$ | $E_{\rm c10}$ | $E_{\rm c5}$ | $E_{\rm vs4x}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BCC-CSM2-MR`* | -1.586 | -1.822 | -0.237 | -0.405 | -0.237 | -0.237 | +0.516 | 0.28 / +0.89 | +0.124 | 0.87 | 0.80 | 0.94 | 1.23 | 0.50 |
| `CESM2` | -1.582 | -1.625 | -0.043 | -0.514 | +0.096 | +0.242 | -0.082 | 0.84 / +0.88 | +0.305 | 0.97 | 0.75 | 0.76 | 0.89 | 0.31 |
| `CNRM-CM6-1` | -1.178 | -1.311 | -0.133 | -0.006 | -0.147 | +0.033 | +0.382 | 0.71 / +0.96 | +0.031 | 0.90 | 0.99 | 0.98 | 0.94 | 0.63 |
| `CanESM5` | -0.745 | -0.674 | +0.070 | +0.029 | +0.114 | -0.211 | -0.059 | 0.76 / +0.97 | +0.108 | 1.10 | 1.04 | 1.04 | 0.98 | 0.92 |
| `GFDL-ESM4` | -1.694 | -1.250 | +0.443 | +0.247 | +0.463 | -0.435 | +0.615 | 0.57 / +0.83 | +0.207 | 1.35 | 1.18 | 1.01 | 0.85 | 0.97 |
| `GISS-E2-1-G` | -1.282 | -1.695 | -0.414 | -0.436 | -0.414 | -0.088 | +0.706 | 0.80 / +0.95 | +0.013 | 0.76 | 0.75 | 0.74 | 0.79 | 0.84 |
| `HadGEM3-GC31-LL` | -0.970 | -0.857 | +0.112 | +0.074 | +0.136 | -0.010 | -0.126 | 1.19 / +0.98 | +0.111 | 1.13 | 1.08 | 1.04 | 1.03 | 0.69 |
| `IPSL-CM6A-LR` | -1.241 | -1.120 | +0.121 | -0.086 | +0.088 | -0.959 | +0.140 | 0.28 / +0.89 | +0.268 | 1.11 | 0.93 | 0.93 | 0.87 | 0.60 |
| `MIROC6` | -1.602 | -1.990 | -0.388 | -0.399 | -0.414 | -0.380 | +0.320 | 0.62 / +0.90 | +0.006 | 0.80 | 0.80 | 0.86 | 0.95 | 0.74 |
| `MRI-ESM2-0` | -1.316 | -1.800 | -0.484 | -0.686 | -0.484 | -0.380 | +0.170 | 0.52 / +0.95 | +0.042 | 0.73 | 0.67 | 0.65 | 0.66 | 0.52 |
| **Smith mean (`n=9`)** | **-1.290±0.309** | **-1.369±0.443** | **-0.080±0.306** | **-0.197±0.318** | **-0.063±0.322** | **-0.242±0.330** (`n=10`) | **+0.258±0.298** (`n=10`) | — | **+0.122±0.107** (`n=10`) | **0.966** (gm) | **0.894** (gm) | **0.878** (gm) | **0.880** (gm) | **0.659** (gm) |

**Key diagnostics explaining inter-method differences:**
- **Why Method B (`+0.258 ± 0.298`) diverges upward:** Collinearity is severe (`corr(F_k, dT_k) = +0.96 to +1.00` for `hist-GHG` and `+0.83 to +0.98` for `hist-aer`, with `R^2` down to `0.14–0.29` in `BCC-CSM2-MR, CESM2, GFDL-ESM4, IPSL-CM6A-LR`). This drives attenuation bias in $c_{\rm aer}$ (biased below `s_aer` in 9/10 models) and pushes $\bar{\lambda}_{\rm aer}$ artificially less negative.
- **Why Method A1 (`-0.080`) sits ~`0.20` below forcing-free GFMIP `both` (`+0.122`) despite correlating strongly (`r = +0.671`, `p_perm = 0.054`):** Two effects contribute: (1) models with the strongest negative `Smith 2020` aerosol cloud rapid adjustments (`GISS-E2-1-G` `cl_adj = -0.93`, `MRI-ESM2-0` `-0.68 W m^-2`) show the largest `A1 - GF` gaps (`-0.426`, `-0.526`; overall `r(A1, cl_adj) = +0.469`, `r(GF, cl_adj) = +0.485`), suggesting non-SST/adjustment or time-evolving ERF-shape differences; (2) GFMIP `warming` vs `cooling` branch asymmetry! Notice that each single-sign GFMIP matrix carries a large equal-and-opposite baseline offset (`sum(G*w)` for `cam5`: `both=-1.918`, `warming=-5.016`, `cooling=+1.180`; `canesm5`: `-0.927`, `-5.226`, `+3.371`; `echam6`: `-2.499`, `-5.213`, `+0.214`; `gfdlam4`: `-1.472`, `-2.937`, `-0.006`; `hadcm3`: `-1.226`, `-2.536`, `+0.085`), so `warming` and `cooling` must **not** be cross-applied to different agents; applied *consistently* to both agents, `warming` shifts $\delta\lambda_{\rm GF}$ to `+0.126`..`+0.471` whereas `cooling` shifts it to **`-0.232`..`+0.037`** (right in line with `A1` `-0.080`!).
- **Forcing-error leakage check on `dlam_A1_vs_smith_ERF_aer`:** `A1` correlates with `Smith_Aerosols` at **`r = +0.674` (`p_perm = 0.046`, `n=9`)** (stronger negative aerosol ERF → more negative $\delta\lambda$). Because `F_aer` enters `R_aer = dN_aer - F_aer`, we checked forcing-free **`GF_mean_vs_smith_ERF_aer`**, obtaining **`r = +0.338` (`p_perm = 0.379`, `n=9`)** — same sign but weaker, indicating both genuine physics/cloud-adjustment covariation and possible partial forcing-amplitude leakage.

![Forcing-Free Green's Function Decomposition](fig4_gf_mechanism_and_pattern.png)

Across all 6 GFMIP matrices, multi-model mean $\delta\lambda_{\rm GF}$ (`10` CMIP6 models) is uniformly positive: `CAM4(w)` **`+0.207 ± 0.210`**, `ECHAM6` **`+0.200 ± 0.187`**, `CAM5` **`+0.120 ± 0.150`**, `CanESM5` **`+0.074 ± 0.079`**, `GFDL-AM4` **`+0.070 ± 0.098`**, `HadCM3` **`+0.058 ± 0.095`**. In `zhou2020`, `NET` is **`+0.152 ± 0.140`**, decomposing into `NONCLD` (`PL+LR+WV+RH`) **`+0.102 ± 0.112`** (`[-0.060, +0.311]`), `LWCLD` **`+0.049 ± 0.041`**, `ALB` **`+0.009 ± 0.032`**, and `SWCLD` **`-0.045 ± 0.078`** (near-canceling `CLD = +0.005 ± 0.073`; note `NET - (PL+LR+WV+RH+CLD+ALB)` has a true fixed-RH/kernel-decomposition residual, checked by verifier as mean `-0.5812 W m^-2 K^-1`, whereas constant-RH `PL_RH+LR_RH = +0.129 ± 0.107` closes closer to `NET` with `PL_RH+LR_RH+CLD+ALB = +0.143 ± 0.128`). Tropical-minus-global SST ratio differences correlate weakly with `A1` (`r = +0.060`) and moderately with `GF_mean` (`r = +0.448`, `p = 0.197`); NH-extratropical-minus-global SST ratio correlates at `r = +0.453` (`p = 0.212`) with `A1`.

---

## 5. Time-Variation Attribution in CMIP6 DAMIP Models

![Exact 30-yr Rolling OLS Feedback Decomposition](fig2_exact_decomposition_timeseries.png)

![Forcing-Mix vs Intra-Agent Pattern Effect vs Nonlinearity](fig3_model_epoch_attribution.png)

### 5.1 Rolling-Window Variability (`W = 20–60 yr`, Well-Conditioned $\mathrm{Var}_w(T_{\rm sum}) \ge 0.015\text{ K}^2$)

| Window $W$ (yr) | RMS $\lambda_{\rm hist}$ | RMS $\lambda_{\rm mix}$ | RMS $\Delta\lambda_{\rm intra+cross}$ | RMS $\Delta\lambda_{\rm nl+om}$ | **$\mathrm{RMS}_{\rm mix}/\mathrm{RMS}_{\rm hist}$** (mean / med) | **$\mathrm{RMS}_{\rm mix}/\mathrm{RMS}_{\rm sum}$** |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 0.519 | **0.029** | 0.356 | 0.548 | **5.7% / 4.7%** | 10.6% |
| **30** | **0.385** | **0.040** | **0.303** | **0.424** | **11.0% / 8.3%** | **13.9%** |
| 40 | 0.314 | **0.037** | 0.232 | 0.314 | **12.7% / 13.1%** | 17.5% |
| 50 | 0.300 | **0.040** | 0.177 | 0.284 | **14.5% / 15.0%** | 27.8% |
| 60 | 0.265 | **0.039** | 0.169 | 0.242 | **18.5% / 16.5%** | 38.6% |

Because $\lambda_{\rm mix}(w)$ is a smooth low-frequency forced signal, its RMS stays flat at **`0.029–0.040 W m^-2 K^-1`** as $W$ triples from `20` to `60 yr`, while internal variability and decadal pattern swings average down, driving `mix/hist` up monotonically (`5.7% → 18.5%`; at `W=30 yr`, implied orthogonal variance fractions `ratio^2` span `0.02%` in `CESM2` to `10.26%` in `MRI-ESM2-0`!).

**Per-model `W = 30 yr` signal-to-noise vs `piControl` internal-variability floor (`IV30`, scaled by $1/\sqrt{M}$) & direct Zarr `piClim-histall` (Method A2):**

| Model | $n_{\rm wc}$ | $\mathrm{RMS}_{\rm mix}$ | `IV30` (1σ) | `SNR` (`mix/IV30`) | $\mathrm{RMS}_{\rm A1}$ | $\mathrm{RMS}_{\rm A2}$ (`piClim-histall`) | `mix / A1` (`var%`) | `mix / A2` | `corr(mix, hist)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `BCC-CSM2-MR`* | 34 | 0.036 | 0.302 | 0.12 | 0.195 | N/A | 18.3% (3.36%) | N/A | -0.03 |
| `CESM2` | 109 | 0.008 | 0.132 | 0.06 | 0.591 | N/A | 1.4% (0.02%) | N/A | -0.30 |
| `CNRM-CM6-1` | 27 | 0.013 | 0.226 | 0.06 | 0.325 | 0.081 | 3.9% (0.15%) | **15.6%** | +0.70 |
| `CanESM5` | 52 | 0.015 | 0.042 | 0.37 | 0.187 | 0.328 | 8.3% (0.68%) | **4.7%** | -0.47 |
| `GFDL-ESM4` | 115 | 0.052 | 0.301 | 0.17 | 0.414 | N/A | 12.5% (1.56%) | N/A | -0.06 |
| `GISS-E2-1-G` | 28 | 0.105 | 0.150 | 0.70 | 0.448 | 0.331 | 23.4% (5.48%) | **31.7%** | -0.59 |
| `HadGEM3-GC31-LL` | 41 | 0.044 | 0.080 | 0.56 | 0.463 | 0.394 | 9.6% (0.92%) | **11.3%** | +0.39 |
| `IPSL-CM6A-LR` | 41 | 0.007 | 0.087 | 0.08 | 0.375 | 0.253 | 2.0% (0.04%) | **2.9%** | +0.66 |
| `MIROC6` | 25 | 0.021 | 0.130 | 0.16 | 0.357 | 0.320 | 5.8% (0.34%) | **6.5%** | +0.04 |
| `MRI-ESM2-0` | 44 | 0.097 | 0.138 | 0.70 | 0.303 | N/A | 32.0% (10.26%) | N/A | +0.36 |

*Key takeaway:* Across all 6 models with direct Zarr `piClim-histall`, `mix / A2` averages **`12.1%`** (median **`8.9%`**). In **10/10 models** (`9/9` Smith-matched), $\mathrm{RMS}(\lambda_{\rm mix})$ is below the 1σ `piControl` internal-variability floor (`SNR = 0.06–0.70`), and correlations `corr(mix, hist)` scatter from `-0.59` to `+0.70` (sign fluctuates with model $\delta\lambda$ and noise!).

### 5.2 Epoch Shifts: Cumulative Cancellation vs Non-Canceling OLS

- **Cumulative `(1995–2014) - (1955–1974)` (Smith `n=9`):** $\Delta\lambda_{\rm hist} = -0.520 \pm 2.069$ (median `-0.660`), $\Delta\lambda_{\rm sum} = -1.266 \pm 1.423$, $\Delta\lambda_{\rm mix} = -0.623 \pm 0.796$ (median `-0.622`, `|abs|` mean `0.734`), $\Delta\lambda_{\rm intra} = -0.643 \pm 0.905$ (median `-0.388`, `|abs|` mean `0.772`), $\Delta\lambda_{\rm nl+om} = +0.747 \pm 1.913$. Note why `BCC-CSM2-MR` is excluded from Fig. 3A: its `dT_sum(1955–1974) = -0.006 K` hits a zero-crossing singularity ($\Delta\lambda_{\rm mix} = +17.22$, $\Delta\lambda_{\rm intra} = -30.71$, $\Delta\lambda_{\rm nl} = +12.26$). Even in `HadGEM3-GC31-LL` (`-0.182 K`) and `CESM2` (`+0.037 K`), near-cancellation enlarges every term. *(Sensitivity to `lam_nat = own` instead of `lam_GHG`, verified independently by `@ver-feedback`: shifts `d_lam_mix` by `<= 0.13` in 6/7 Smith models with `hist-nat`, except `CNRM-CM6-1`, where `-0.622 -> -0.039`, diff `+0.583`, because `lam_nat = -1.889` vs `lam_GHG = -1.178`.)*
- **OLS `(1980–2014) - (1950–1979)` (Smith `n=9`):** $\Delta\lambda_{\rm hist} = -0.144 \pm 0.700$ (med `-0.063`), $\Delta\lambda_{\rm mix} = +0.021 \pm 0.137$ (med `-0.028`, range `[-0.110, +0.309]`), $\Delta\lambda_{\rm intra+cross} = -0.031 \pm 0.561$, $\Delta\lambda_{\rm nl+om} = -0.134 \pm 0.801$. Note `Var(T_sum)` in `1950–1979` is only `0.0096–0.0356 K^2` vs `0.0341–0.1262 K^2` in `1980–2014`.
- **Noise-free 2-layer EBM benchmark (per model, Smith `n=9`):** Eliminating all internal variability confirms `d_s_aer_ols(80–14 vs 50–79) = -1.182 ± 0.894` (med `-0.998`) and `d_lam_mix_ols = +0.272 ± 0.470` (med **`+0.051`**, range `[-0.123, +1.091]`), vs single-agent ocean-heat-uptake efficacy shift `d_lam_2l_heat_efficacy_ols = +0.017 ± 0.021` (med `+0.010`). (Cumulative `d_w_aer_cum` in the noise-free EBM blows up to `[-9.7, +621.7]` when `T_sum(1955–74) ≈ 0`, confirming the mathematical origin of mid-century singularities!)

---

## 6. Real Climate System Estimate (1850–2024) & Observed SST-Pattern Comparison

![Real Climate System Forcing-Mix MC vs Observed GF Shifts](fig5_real_world_mc_and_convergence.png)

Initializing the exact matrix-exponential Geoffroy 2-layer EBM at **1750** with `ERF_best_1750-2024.csv` (anomalies rel `1850–1879`, median CMIP6 `cmip6_twolayer.csv` parameters) gives noise-free global warming weights:
- **Aerosol vs net warming (cumulative rel `1850–1879`):** `1955–1974` (`T_sum = +0.243 K`, `T_aer = -0.552 K`, raw $\omega_{\rm aer} = -2.274$ — near-cancellation singularity hit in **`37.2%`** of MC draws with `T_sum < 0.15 K`!), `1975–1994` (`+0.495 K`, `-0.796 K`, $\omega_{\rm aer} = -1.609$), `1995–2014` (`+1.088 K`, `-0.831 K`, $\omega_{\rm aer} = -0.764$), `1995–2024` (`+1.272 K`, `-0.804 K`, $\omega_{\rm aer} = -0.632$). Well-conditioned shift `1995–2024` vs `1975–1994`: $\Delta\omega_{\rm aer} = +0.977$ (and `1995–2014` vs `1975–1994`: `+0.845` in `ERF_best` vs `+1.710` in `AR6_ERF` due to volcanic timing in `1975–1994`).
- **OLS `1980–2024` vs `1950–1979`:** `ERF_best` gives $s_{\rm aer} = -0.375 \to +0.046$ ($\Delta s_{\rm aer} = +0.421$; `1980–2014`: `-0.023`, $\Delta = +0.353$). **Critical volcanic-timing diagnostic:** during `1950–1979`, `Var(T_sum)` is only `0.0081 K^2` (`ERF_best`) / `0.0079 K^2` (`AR6_ERF`), so differing Agung/Fuego volcanic timing flips total-forcing $s_{\rm aer}(1950–1979)$ from **`-0.375` (`ERF_best`) to `+0.711` (`AR6_ERF`)**, flipping $\Delta s_{\rm aer}(80–14 \text{ vs } 50–79)$ from `+0.353` to `-0.708`! Excluding volcanic forcing (`anthropogenic-only` denominator, `Var = 0.0008–0.0014 K^2`), **both** products agree in sign: `s_aer(1950–79) = -2.415` (`ERF_best`) vs `-1.918` (`AR6_ERF`), and `s_aer(1980–14) = -0.037` vs `-0.003`.

**Monte Carlo propagation (`N = 40,000` for A1, `N = 10,000` for GF):** draws $\delta\lambda \sim \mathcal{N}(\mu, \sigma^2)$ from Smith `n=9` (`-0.080, 0.306`) or GF `n=10` (`+0.122, 0.107`), `f_aer` from an asymmetric split-normal matching AR6 SSP2-4.5 2014 marginal-sum aerosol ERF quantiles (`ari05+aci05 = -0.507 + -1.419 = -1.926`, `ari95+aci95 = +0.009 + -0.263 = -0.254` rel 1850 around `-1.115` best, clipped to `f_aer in [0.1, 2.5]` around `ERF_best` `-1.125`; `2.83%` clipped `< 0.1` [`1.68%` raw `< 0`], `0.03%` clipped `> 2.5`; summing marginal quantiles assumes perfect correlation and is slightly wider on the weak side than AR6's assessed range), and uniform rows from `cmip6_twolayer.csv`. *(Note: observed GF cumulative epochs use baseline `1900–1929`, whereas `MC A1` uses `1850–1879`; independent verifier check shows `COBE2 cam5_both` shifts `-0.609 -> -0.804` using `1850–1879`, and `ERSSTv5` `-0.196 -> -0.784` using `1870–1899`.)*

| Metric / Epoch Pair | Valid frac | `p50` (W m$^{-2}$ K$^{-1}$) | 5–95% CI | Median $\|\Delta\lambda\|$ (95th) | $P(>0)$ | Matched Observed GF (mean±SD, min–max) |
|---|---:|---:|---:|---:|---:|---|
| `MC A1` cum `95–24` vs `75–94` | 0.815 | **-0.019** | **[-0.910, +0.541]** | 0.115 (1.128) | 0.396 | **-0.178 ± 0.224** (`[-0.609, +0.285]`, 3 SST × 6 GF) |
| `MC A1` fixed `ERF_aer` (cum) | 1.000 | -0.081 | [-0.561, +0.417] | — | — | *(isolates $\delta\lambda$ vs `ERF_aer` uncertainty)* |
| `MC GF` cum `95–24` vs `75–94` | 0.812 | **+0.058** | **[-0.034, +0.580]** | 0.068 (0.583) | 0.872 | *(opposite sign to obs mean `-0.178`!)* |
| `MC A1` cum `95–14` vs `75–94` | 0.815 | -0.016 | [-0.820, +0.483] | 0.098 (1.022) | 0.398 | — |
| `MC A1` OLS `80–24` vs `50–79` | 0.973 | **-0.004** | **[-0.274, +0.302]** | 0.076 (0.382) | 0.461 | **-0.429 ± 0.267** (`[-1.117, -0.047]`, 18/18 < 0) |
| `MC GF` OLS `80–24` vs `50–79` | 0.969 | +0.014 | [-0.190, +0.124] | 0.045 (0.200) | 0.640 | *(opposite sign to obs mean `-0.429`!)* |
| `MC A1` diff flux `95–24 − 55–74` | 1.000 | **+0.010** | **[-0.119, +0.177]** | 0.042 (0.201) | 0.597 | `ΔR_mix = +0.012 [-0.140, +0.195] W m^-2` |
| `2L-EBM` heat-uptake eff (cum / OLS) | 1.000 | -0.012 / +0.023 | — | — | — | *(single-agent reference)* |

**Observed SST-dataset & `zhou2020` breakdown:**
- Across 5 SST datasets × 6 GFMIP GFs (`n=30`), `OLS 1980–2014 vs 1950–1979` gives **`-0.415 ± 0.362`** (`ERSSTv5 -0.438`, `COBE1 -0.246`, `COBE2 -0.927`, `HadISST -0.321`, `Kaplan -0.146`), while `cum 1995–2014 vs 1955–1974` gives `+0.284 ± 0.273` (`ERSSTv5 +0.501`, `COBE1 +0.363`, `COBE2 +0.291`, `Kaplan +0.255`, `HadISST +0.010`). For `1995–2024 vs 1975–1994` (`3` datasets to 2024): `COBE2 -0.360`, `HadISST -0.188`, `ERSSTv5 +0.015`.
- In `zhou2020` (`OLS 1980–2024 vs 1950–1979`), the stabilizing observed shift (`ERSSTv5 -0.429`, `COBE2 -0.767`, `HadISST -0.305`) is dominated by `NONCLD` (`PL+LR+WV+RH`: `-0.711, -0.991, -0.530`) and `SWCLD` (`-0.488, -0.282, -0.493`), partially offset by `LWCLD` (`+0.142, -0.002, +0.147`; `ALB` `-0.036` to `+0.009`) and the `NET` decomposition residual (`+0.651, +0.499, +0.607`; independent check with constant-RH `PL_RH+LR_RH` gives `+0.101, -0.352, +0.217`).
- Note the **small typical fraction vs wide tails**: on `OLS 1980–2024 vs 1950–1979`, the MC median `|Δλ_mix| = 0.076` is **`17.7%`** of the observed `-0.429` shift, while the 5–95% interval (`[-0.274, +0.302]`) spans from reinforcing ~64% of the observed stabilizing shift to opposing ~70% of it!

---

## 7. Convergence, Resolution & Sensitivity Checks

1. **Exact 2-layer EBM matrix-exponential time-step convergence (`1750–2024` vs `dt = 0.0625 yr`):** `dt = 1.0 yr` max `|diff| = 6.35e-14 K`; `dt = 0.25 yr` = `5.33e-14 K`; `dt = 0.0625 yr` = `0.0 K` (exact piecewise-constant propagation).
2. **Monte Carlo convergence (`A1` `N = 2,000 / 10,000 / 40,000`):**
   - `cum 95–24 vs 75–94`: `p50 = -0.020 / -0.019 / -0.019`; `p05 = -0.924 / -0.892 / -0.910`; `p95 = +0.527 / +0.525 / +0.541`.
   - `OLS 80–24 vs 50–79`: `p50 = -0.007 / -0.004 / -0.004`; `p05 = -0.276 / -0.269 / -0.274`; `p95 = +0.300 / +0.307 / +0.302`.
   - `diff flux`: `p50 = +0.010 / +0.010 / +0.010`; `p05 = -0.127 / -0.116 / -0.119`; `p95 = +0.181 / +0.178 / +0.177`.
3. **Observed GF spatial-grid resolution (`5.0° / 2.5° / 1.25°`) & latitude cutoff (`60° / 75° / 90°`) on the mean-difference ratio $\Delta R/\Delta T_{\rm hc}$ (`1980–2014 minus 1950–1979`, *not* the OLS-slope difference `-0.767` in §6):**
   - `COBE2` `cam5_both`: `5.0°=-1.226`, `2.5°=-1.275`, `1.25°=-1.221`; `lat60=-1.285`, `lat75=-1.275`, `lat90=-1.275`.
   - `COBE2` `gfdlam4_both`: `5.0°=-0.814`, `2.5°=-0.798`, `1.25°=-0.789`; `lat60=-0.789`, `lat75=-0.795`, `lat90=-0.798`.
   - `COBE2` `zhou2020_NET`: `5.0°=-1.122`, `2.5°=-1.159`, `1.25°=-1.115`; `lat60=-1.153`, `lat75=-1.159`, `lat90=-1.159`.
   - `HadISST` `zhou2020_NET`: `5.0°=-1.195`, `2.5°=-1.229`, `1.25°=-1.178`; `lat60=-1.221`, `lat75=-1.229`, `lat90=-1.229` (coastal `min_valid_frac=0.5` shifts ~`0.04` between grids; `|lat|` cutoff `<=0.017`).
4. **Block-bootstrap convergence (`COBE2`, `zhou2020_NET` rolling 30-yr SD):**
   - Varying block length (`n_boot = 2,000`): `bl=3`: `[0.3345, 0.3949, 0.4459]`; `bl=5`: `[0.3138, 0.3923, 0.4523]`; `bl=10`: `[0.2694, 0.3838, 0.4606]`; `bl=15`: `[0.2567, 0.3783, 0.4552]`.
   - Varying replicates (`bl = 10`): `n=500`: `[0.2737, 0.3816, 0.4609]`; `n=2,000`: `[0.2694, 0.3838, 0.4606]`; `n=8,000`: `[0.2736, 0.3841, 0.4621]`.
5. **DAMIP baseline, drift, and member-count sensitivity:**
   - `1850–1900` baseline vs `1850–1879` (`Smith n=9`): identical to 3 decimals (`-0.080 ± 0.306`).
   - Omitting `piControl` linear drift removal: shifts `A1` mean from `-0.080` to **`-0.177 ± 0.299`** (median `-0.290`!), demonstrating linear drift removal is essential (e.g., `CESM2 -0.043 → -0.290`, `CNRM -0.133 → -0.301`).
   - Baseline $\bar{\lambda}_k$ choice on cumulative `95–14 minus 55–74` (`Smith n=9`): `ols_1850_2014` (`|Δλ_mix|` mean `0.734`, `|Δλ_intra|` `0.772`), `cum_1995_2014` (`1.236` vs `1.440`), `ols_1975_2014` (`2.533` vs `3.435` — inflated by noisy late-period `hist-aer` slope).
   - Member subsampling SD on `historical` (`1980–2014`, `M=1 → 2 → 3`): shrinks monotonically in 5/5 large-ensemble models (`CanESM5`: `0.066→0.045→0.027`; `IPSL`: `0.143→0.087→0.062`; `CNRM`: `0.207→0.131→0.095`; `GISS`: `0.169→0.159→0.148`; `HadGEM3`: `0.190→0.122→0.064`), whereas `hist-aer` `1980–2014` exhibits heavy-tailed non-monotonic ratio SD (`0.046→0.189→0.125` in `CanESM5`) due to flat post-1980 aerosol forcing.
   - Window-length convergence (`W = 20, 30, 40, 50, 60 yr`): Table in §5.1. `Var(T_sum)` threshold sweep (`0.005–0.040 K^2` at `W = 30 yr`, verified independently by `@ver-feedback`): `mix/hist` mean stays `9.5%–12.8%` (median `8.3%–13.0%`).

---

## 8. Caveats & Exact Scope Limits

1. **Ensemble size & missing `hist-nat`:** Only up to 5 GM / 3 2D members per model were downloaded (`M=1` in `GFDL-ESM4` and `CESM2 hist-aer`), and `GISS-E2-1-G` and `MIROC6` lack `hist-nat`, leaving volcanic/natural residuals inside $\Delta\lambda_{\rm nl+om}$ (especially visible in Fig. 2 for `GISS-E2-1-G`).
2. **Variant & shape approximations:** `CanESM5` `piClim-*` (`p2f1`) differs structurally from coupled `p1f1` (wind-stress remapping/Antarctic mask, though `piClim` pairs `p2f1` minus `p2f1`); `GISS-E2-1-G` `piClim-4xCO2` is `f2` vs control `f1` (`+7.12` vs Smith `+7.35`); `HadGEM3-GC31-LL` `piControl` is `f1` vs `4xCO2`/`piClim` `f3`; `BCC-CSM2-MR` lacks Smith 2020 ERFs (AR6 fallback). Method A1 assumes each model's historical aerosol and GHG ERF **time shapes** follow `AR6_ERF` scaled to its year-2014 RFMIP amplitude (mitigated by direct Zarr `piClim-histall` Method A2 and forcing-free GFMIP Method C!).
3. **GFMIP scope & non-SST feedbacks:** GFMIP matrices represent ocean-SST-driven responses only (excluding direct land-temperature/snow-albedo, aerosol-cloud rapid adjustments, and state-dependent nonlinearity), and `warming`/`cooling` branches contain equal-and-opposite baseline offsets that cancel in `both`.
4. **No universal claim for the real world:** Because CMIP6 models disagree on the sign of $\delta\lambda_{\rm aer-GHG}$ under `ERF_fsst` (5 negative / 4 positive) vs GFMIP `both` (10/10 positive), and Earth's true aerosol ERF shape and amplitude (including post-2014 shipping/China trends) remain uncertain, our real-world Monte Carlo uses normal inter-model $\delta\lambda$ draws (sample SD `0.306`; `sqrt(1+1/9)` inflates SD by `+5.4%`, and a small-sample Student-$t_8$ 5–95% predictive interval widens by **`+19.2%`**) and cannot rule out large opposing/reinforcing tails in near-cancellation mid-century epochs.
5. **Reproducibility:** Fully offline, single-CPU, zero network calls. Exact reproduction command:
   ```bash
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014661/analyze_damip_feedback.py
   ```
   Runtime: ~`38 s` on 1 CPU; writes `results_summary.json` (657 KB) and `fig1`–`fig5` directly from `submission/PC-014661/data/` (`damip_bundle.npz` 53 MB, `obs_sst_compact.npz` 6.4 MB, `gf_native.npz` 861 KB, `AR6_ERF_1750-2019.csv`, `ERF_best_1750-2024.csv`, `ERF_ssp245_pc{05,95}.csv`, `cmip6_twolayer.csv`, `smith2020_rfmip.csv`). Note `submission/PC-014661/data/` was packed from Pangeo GCS CMIP6 Zarr archives, `.tmp/pattern-eff/data/` (read-only), and opened `Smith et al. (2020)` XML via `.tmp/chiral-14661/{fetch_damip,prepare_submission_data}.py`.
