# Attribution of the Historical Shift Toward Central-Pacific El Niño Events (PC-005894)

## Executive Summary

We perform a direct multi-model detection-and-attribution analysis of the historical shift in the relative occurrence of Central-Pacific (CP) versus Eastern-Pacific (EP) El Niño events, combining **four independent instrumental SST products** (NOAA ERSSTv5, UK Met Office HadISST1, JMA COBE-SST2, and Kaplan Extended SST v2; 1850/1870–2023/2026) with **560 coupled climate realizations across 13 CMIP6 models** (~98,400 simulated model-years; 10 strictly matched DAMIP models spanning 1850–2020 across `historical+ssp245`, `hist-nat`, `hist-GHG`, `hist-aer`, a 12-model 1850–2013 DAMIP check including CESM2 and GISS-E2-1-G, 3 large-ensemble SMILEs including MPI-ESM1-2-LR, and 6,500 years of `piControl`) evaluated consistently across **five standard CP/EP definitions** and **five detrending/baseline treatments**.

Our main quantitative results answer `still_open` directly and reconcile the apparent tension between IPCC AR6 Chapter 3 (low confidence) and Gan et al. (2023, *Nature Communications*, estimating ~35% forced / ~65% internal):

1. **Observational shift and strong methodological sensitivity:** Over the matched 35-year epoch split (`1985–2019` minus `1950–1984`, boreal winter DJF), the 4-dataset mean shift in CP fraction $\Delta f_{\text{CP}} = f_{\text{CP}}(\text{late}) - f_{\text{CP}}(\text{early})$ is **positive under 4 of 5 definitions**, averaging **$+0.180$** under instantaneous tropical-mean-removed Relative SST (`rel_sst`: Yeh/Kug $0.5^\circ\text{C}$ $+0.293$, Yeh/Kug std $+0.222$, Ren & Jin $+0.233$, Ashok EMI $+0.132$, Takahashi $E/C$ $+0.021$), **$+0.205$** under linear detrending, **$+0.209$** under quadratic detrending, and **$+0.245$** under 30-year running climatology. However, individual single-dataset Fisher exact tests rarely reach $p < 0.05$ due to small sample sizes (~10–15 events per 35-year epoch), Takahashi $E/C$ exhibits near-zero shift ($+0.021$ `rel_sst`) because extreme EP skewness classifies moderate 1950s–60s events as $C > E$, extending through 2024/25 (`1980–2024` vs `1950–1979`, incorporating the 2015/16 and 2023/24 EP events alongside 1982/83 and 1997/98) reduces the 5-definition mean shift sharply to **$+0.056$** (`rel_sst`) / **$+0.088$** (`lin_detrend`), and fixed-baseline non-detrended indices (`raw_1951_1980`) introduce opposing artifacts ($+0.348$ inflation in standardized Niño4 vs. $-0.220$ inversion in self-detrending EMI).
2. **Direct CMIP6 DAMIP attribution (`ALL` vs `hist-nat` vs `hist-GHG` vs `hist-aer` + `piControl`):** Across the 10 strictly matched CMIP6 DAMIP models (`1985–2019` minus `1950–1984`, equal-model weighted), unforced multidecadal internal variability is large ($\sigma_{\text{int}} = 0.191\text{–}0.227$ across $N=91$ non-overlapping 70-yr `piControl` segments; zero-shift null verified within $<0.7\text{ SE}$ on all 5 definitions; 5th–95th internal envelope $[-0.37, +0.39]$).
   - Under **Relative SST (`rel_sst`)**, the direct CMIP6 forced shift $\Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}}$ is **near zero** across the 5 definitions (`D1`: $+0.014$, `D2`: $+0.070$, `D3`: $-0.039$, `D4`: $+0.016$, `D5`: $-0.021$; 5-definition mean **$+0.008$**, all $|\text{SNR}| \le 0.33$, hierarchical 95% CIs spanning zero; confirmed by 12-model 1950–2013 check mean $+0.029$, 1900–2019 long-epoch mean $+0.020$, and 168-member 13-model 1950–2024 `ALL` mean $-0.005$).
   - Under **box-wise detrending** (`lin_detrend`, `quad_detrend`, `run30_clim`), removing the models' weak El Niño-like eastern Pacific mean warming exposes a **modest positive forced shift** on 4/5 definitions (`ALL - NAT` 5-definition mean $+0.048$ to $+0.057$, with `D2_YehKug_std` reaching $+0.100$ to $+0.118$ and `D4_RenJin` $+0.067$ to $+0.079$, i.e., **~23%–28% of the 5-definition observed shift**, `SNR` $0.28\text{–}0.67$, Gaussian Probability Ratio `PR` $1.3\text{–}3.7$, `FAR` $0.23\text{–}0.73$, and slightly stronger in the 4 high-ENSO-skill DAMIP models).
   - Thus, **direct CMIP6 DAMIP simulations attribute 0%–31% (mean ~4%) under Relative SST and ~20%–30% (up to ~50% on standardized Niño4/Niño3) under box-wise detrending to anthropogenic forcing, leaving ~70%–96% (Relative SST) or ~50%–80% (box-detrended) to internal multidecadal variability.**
3. **Equatorial Pacific zonal SST gradient paradox, GHG–aerosol cancellation, and within-ensemble coupling ($p < 10^{-7}$):** Over 1950–2019, CMIP6 DAMIP `hist-GHG` weakens the equatorial west-minus-east SST gradient ($\Delta \text{Grad}_{W-E} = -0.057^\circ\text{C}$, 95% CI $[-0.103, 0.000]$) while `hist-aer` strengthens it ($+0.042^\circ\text{C}$, $[-0.024, +0.112]$), producing **~74% aerosol cancellation** and a near-zero net `ALL` change ($-0.022^\circ\text{C}$, $[-0.094, +0.061]$) that sits near the lower tail of the observed strengthening ($+0.219^\circ\text{C}$ 4-dataset mean; $p_{\text{obs}} = 0.063$ for $\text{Grad}_{W-E}$, $p_{\text{obs}} = 0.033$ for $\text{Grad}_{\text{Gan}}$). Crucially, within-ensemble regression across $N = 445$ realizations (exact fixed-effects $\text{df} = N - G - 1 = 401$ over $G=43$ model$\times$experiment groups) proves a **highly robust positive dynamical coupling** $\beta_{W-E} = \partial \Delta f_{\text{CP}} / \partial \Delta \text{Grad}_{W-E} = +0.505\text{ to }+0.700\text{ K}^{-1}$ across all 5 definitions ($r = +0.25\text{ to }+0.39$, FE $p = 2.3\times 10^{-7}\text{ to }7.5\times 10^{-16}$; model-clustered CR1 SEs over $M=13$ models also strongly significant, $p_{\text{cl}} = 2.3\times 10^{-6}\text{ to }2.6\times 10^{-3}$), whereas internal AMV shows no significant direct link ($|\beta_{\text{AMV}}| \le 0.10$, all FE $p \ge 0.31$). Propagating the full observed $+0.219^\circ\text{C}$ gradient strengthening through $\beta_{W-E}$ establishes a **coupled-model thermostat upper bound** of $\Delta f_{\text{CP}} \le +0.111\text{ to }+0.154$ (**~38%–60%** of the observed D1/D2/D4 shift, and ~100% of D5), demonstrating that even if 100% of the observed Pacific gradient strengthening were an unmodeled forced ocean dynamical thermostat, internal variability would still be required to explain a substantial share of the strongest observed CP shifts.
4. **Ground-truth synthetic audit of Gan et al. (2023):** Applying Gan et al.'s exact local-SST-on-forced-GMSST regression estimator (1871–2017) to **$N = 126$ CMIP6 `historical+ssp245` realizations across 6 large-ensemble models** where the ground-truth forced gradient $\Delta G_{\text{EX}}^{\text{true}}$ is known from each model's ensemble mean reveals a **severe identifiability failure**: **$63.5\% \pm 4.5\%$ ($r = 0.784, p = 1.9\times 10^{-27}$; leave-one-out ensemble mean $65.3\% \pm 4.3\%$)** of purely internal multidecadal gradient variability leaks into $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}}$ ($59.9\%$ on $\text{Grad}_{W-E}$). In the top-15% strengthening realizations ($N=19$, mean total $+0.039^\circ\text{C}$, mean true forcing $-0.010^\circ\text{C}$, mean internal $+0.049^\circ\text{C}$), Gan et al.'s estimator yields $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} = +0.018^\circ\text{C}$ (bias $+0.028^\circ\text{C}$), predicting $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$ in **15/19 (78.9%)** of cases—of which **8/19 (42.1%)** are strict sign-flip false positives (7/8 cases from the 2 slightly positive-truth models `CNRM-CM6-1` and `IPSL-CM6A-LR`, vs. **8/11 = 72.7%** strict false-positive sign flips among the 4 negative-truth models; restricted to the top-15% of the 4 negative-truth models alone, **11/16 = 68.8%** are strict false-positive sign flips). Combined with the pseudoreplication of 5 historical epochs across 4 overlapping SST products in Gan et al.'s $N=20$ linear regression, this proves their ~35% forced estimate is confounded by internal-to-forced trend leakage.

---

## 1. Data, Exact Methods, and Validation

### 1.1 Observational SST Products and Validation Against NOAA CPC
Four independent global monthly SST reconstructions were downloaded directly and processed identically (`scripts/01_fetch_obs_and_extract.py` -> `data/obs_monthly_indices.csv`, `data/obs_trop_pac_sst.npz`):
- **NOAA ERSSTv5** (`1854–2026`, $2^\circ\times 2^\circ$, 2,075 months)
- **UK Met Office HadISST1** (`1870–2026`, $1^\circ\times 1^\circ$, 1,882 months)
- **JMA COBE-SST2** (`1850–2026`, $1^\circ\times 1^\circ$, 2,123 months)
- **Kaplan Extended SST v2** (`1856–2023`, $5^\circ\times 5^\circ$, 2,005 months; stored as anomalies relative to 1951–1980, ending before 2023/24 DJF)

Cross-validation of our extracted ERSSTv5 indices against the official NOAA CPC monthly Niño ASCII archive (`ersst5.nino.mth.91-20.ascii`, 1950–2026) confirms exact area-weighted extraction:
- Niño3 (`5°S–5°N, 150°W–90°W`): $r = 0.999967$, $\text{RMSE} = 0.0155^\circ\text{C}$, mean bias $+0.0101^\circ\text{C}$
- Niño4 (`5°S–5°N, 160°E–150°W`): $r = 0.999927$, $\text{RMSE} = 0.0120^\circ\text{C}$, mean bias $-0.0059^\circ\text{C}$
- Niño3.4 (`5°S–5°N, 170°W–120°W`): $r = 0.999961$, $\text{RMSE} = 0.0090^\circ\text{C}$, mean bias $+0.0019^\circ\text{C}$

### 1.2 CMIP6 DAMIP + SMILE + `piControl` Archive & Ocean-Mask Validation (`Amon/ts` vs `Omon/tos`)
Using the ESGF ORNL Solr API (`scripts/02_fetch_cmip6_damip.py`), we retrieved **560 realizations across 13 independent CMIP6 models** (`data/cmip6_monthly_indices.csv.gz`, 1,180,854 monthly rows; exact variant IDs and HTTPS URLs recorded in `data/cmip6_manifest.json`). Matching `historical` (1850–2014) runs were spliced with their exact corresponding `ssp245` realizations (2015–2025) to match DAMIP single-forcing (`hist-nat`, `hist-GHG`, `hist-aer`, ending 2020) and extended observations through 2024/25. Each model's native `fx/sftlf` land-fraction mask (`sftlf < 5%`) was applied to `Amon/ts` for 9 of 13 models (4 models—`CNRM-CM6-1`, `BCC-CSM2-MR`, `FGOALS-g3`, `MPI-ESM1-2-LR`—lacked `fx/sftlf` on fast mirrors; explicit 7-masked-DAMIP sensitivity is reported in §5).

| CMIP6 Model | `ALL` (1850–2019+) | `hist-nat` | `hist-GHG` | `hist-aer` | `piControl` (yr) | `sftlf` | EOF1 $r_{\text{obs}}$ | EOF2 $r_{\text{obs}}$ | $\sigma_{\text{N34}}$ ($^\circ$C) | Skew(N3) | High Skill |
|---|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|
| **ACCESS-ESM1-5** | 30 | 3 | 3 | 3 | 500 | Yes | 0.856 | 0.602 | 0.73 | $-0.35$ | No |
| **BCC-CSM2-MR** | 1 | 3 | 3 | 3 | 500 | No | 0.870 | 0.689 | 0.87 | $-0.42$ | No |
| **CanESM5** (`p2f1`) | 25 | 25 | 25 | 15 | 500 | Yes | 0.863 | 0.708 | 0.61 | $-0.03$ | No |
| **CNRM-CM6-1** (`p1f2`) | 10 | 10 | 10 | 10 | 500 | No | 0.903 | 0.855 | 0.94 | $+0.12$ | No |
| **FGOALS-g3** | 4 | 3 | 3 | 3 | 500 | No | 0.919 | 0.679 | 0.96 | $-0.28$ | No |
| **HadGEM3-GC31-LL** (`p1f3`) | 5 | 10 | 5 | 20 | 500 | Yes | 0.946 | 0.920 | 0.88 | $+0.02$ | No |
| **IPSL-CM6A-LR** | 11 | 10 | 10 | 10 | 500 | Yes | 0.871 | 0.788 | 0.86 | $+0.32$ | **Yes** |
| **MIROC6** | 40 | 35 | 17 | 10 | 500 | Yes | 0.908 | 0.776 | 1.01 | $+1.42$ | **Yes** |
| **MRI-ESM2-0** | 5 | 5 | 5 | 5 | 500 | Yes | 0.948 | 0.790 | 1.02 | $+0.24$ | **Yes** |
| **NorESM2-LM** | 3 | 3 | 3 | 3 | 500 | Yes | 0.918 | 0.644 | 1.23 | $+0.44$ | **Yes** |
| *CESM2* (DAMIP ends 2014) | 3 (10 hist) | 3 | 3 | 2 | 500 | Yes | 0.926 | 0.812 | 1.35 | $+0.29$ | **Yes** |
| *GISS-E2-1-G* (`p1f2`, ends 2014) | 17 (10 to 2025, 7 to 2019; +8 hist) | 5 | 20 | 20 | 500 | Yes | 0.934 | 0.834 | 0.89 | $+0.11$ | No |
| *MPI-ESM1-2-LR* (SMILE) | 25 | 0 | 0 | 0 | 500 | No | 0.905 | 0.854 | 0.75 | $+0.35$ | **Yes** |
| **Strictly Matched 10-Model DAMIP** | **134** | **107** | **84** | **82** | **5,000** | — | — | — | — | — | 4/10 |

*Direct `Amon/ts` vs native ocean `Omon/tos` validation (`scripts/03_validate_ts_vs_tos.py` -> `data/ts_vs_tos_validation.json`):*
- **CanESM5** (`hist-nat r10i1p2f1`, $N=2052$ mo): $r(\text{N3}) = 0.99903$, $r(\text{N4}) = 0.99954$, $\text{RMSE} = 0.043/0.030^\circ\text{C}$, **DJF CP/EP agreement = 100.0%**.
- **MIROC6** (`hist-nat r11i1p1f1`, $N=1200$ mo): $r(\text{N3}) = 0.99960$, $r(\text{N4}) = 0.99954$, $\text{RMSE} = 0.033/0.035^\circ\text{C}$, **DJF CP/EP agreement = 100.0%**.
- **GISS-E2-1-G** (`hist-nat r1i1p1f2`, $N=612$ mo): $r(\text{N3}) = 0.99999$, $r(\text{N4}) = 0.99993$, $\text{RMSE} = 0.015/0.013^\circ\text{C}$, **DJF CP/EP agreement = 100.0%**.

### 1.3 Five Consistent CP/EP Definitions and Five Anomaly Treatments
Boreal winter anomalies are computed for complete 3-month DJF averages (Dec $y$, Jan $y+1$, Feb $y+1$, indexed by year $y$; NDJ also verified). All 5 definitions are applied identically to observations and CMIP6 models:
- **D1 (`YehKug_05C`):** El Niño if $\max(N_3, N_4) \ge 0.5^\circ\text{C}$; CP if $N_4 > N_3$, else EP.
- **D2 (`YehKug_std`):** Variance-normalized $N_3^* = N_3/\sigma_3$, $N_4^* = N_4/\sigma_4$; El Niño if $\max(N_3^*, N_4^*) \ge 0.75$; CP if $N_4^* > N_3^*$, else EP.
- **D3 (`Takahashi_EC`):** Rotated EOF1/EOF2 on the equatorial Pacific (`10°S–10°N, 120°E–80°W`, area-weighted $\sqrt{\cos\phi}$, sign-fixed so $\text{EOF1} > 0$ in Niño3.4 and $\text{EOF2}(\text{CP}) > \text{EOF2}(\text{EP})$, giving $E = (\text{PC}_1 - \text{PC}_2)/\sqrt{2}$, $C = (\text{PC}_1 + \text{PC}_2)/\sqrt{2}$; ERSSTv5 variance explained: $67.6\%, 12.3\%$); El Niño if $\max(E^*, C^*) \ge 0.75$; CP if $C^* > E^*$. For CMIP6 Relative SST, uniform tropical-mean SST is subtracted via the exact linear-algebra projection $\text{PC}_k(\mathbf{1}) = \sum w_i^2 p_{k,i} / \sum w_i^2 p_{k,i}^2$ from `cmip6_eofs.npz`.
- **D4 (`RenJin_NWP_NCT`):** Nonlinear cold-tongue/warm-pool transform $N_{\text{CT}} = N_3 - \alpha N_4$, $N_{\text{WP}} = N_4 - \alpha N_3$ with $\alpha = 0.4\,\mathbf{1}[N_3 N_4 > 0]$; standardized El Niño if $\max(N_{\text{CT}}^*, N_{\text{WP}}^*) \ge 0.75$; CP if $N_{\text{WP}}^* > N_{\text{CT}}^*$.
- **D5 (`Ashok_EMI`):** $\text{EMI} = T_A - 0.5 T_B - 0.5 T_C$ ($A$: $10^\circ\text{S–}10^\circ\text{N}, 165^\circ\text{E–}140^\circ\text{W}$; $B$: $15^\circ\text{S–}5^\circ\text{N}, 110^\circ\text{W–}70^\circ\text{W}$; $C$: $10^\circ\text{S–}20^\circ\text{N}, 125^\circ\text{E–}145^\circ\text{E}$); standardized El Niño if $\max(\text{EMI}^*, N_3^*) \ge 0.75$; CP if $\text{EMI}^* > N_3^*$.

Five anomaly treatments separate forced spatial-pattern changes from uniform mean-warming drift:
1. **`rel_sst` (Relative SST):** Subtract instantaneous $20^\circ\text{S–}20^\circ\text{N}$ tropical-mean SST monthly, then remove window mean (zero parametric trend assumption).
2. **`lin_detrend`:** Remove linear least-squares trend over the analysis window separately for each index.
3. **`quad_detrend`:** Remove quadratic polynomial trend separately for each index.
4. **`run30_clim`:** Remove centered 30-year moving climatology (NOAA CPC operational style).
5. **`raw_1951_1980`:** Fixed 1951–1980 baseline with no detrending (isolates uniform warming baseline drift).

### 1.4 Canonical Event Validation & `piControl` Zero-Shift Null
- **Canonical observed events (ERSSTv5, `rel_sst`, DJF):** All 5 definitions unanimously classify `1982/83`, `1997/98`, `2015/16`, `2023/24` as **EP** (5/5) and `1994/95`, `2002/03`, `2004/05`, `2009/10` as **CP** (5/5); `2018/19` is CP in D1/D2/D4 and borderline Neutral in D3/D5.
- **`piControl` zero-shift null ($N=91$ non-overlapping 70-yr segments = 35 yr vs 35 yr across 13 models):** All 5 definitions pass with means within $<0.7\text{ SE}$ of zero:
  - `D1`: $-0.0000 \pm 0.0206$ ($\sigma_{\text{int}} = 0.197$, $[p_5, p_{95}] = [-0.271, +0.314]$)
  - `D2`: $+0.0155 \pm 0.0238$ ($\sigma_{\text{int}} = 0.227$, $[p_5, p_{95}] = [-0.371, +0.386]$)
  - `D3`: $+0.0072 \pm 0.0201$ ($\sigma_{\text{int}} = 0.192$, $[p_5, p_{95}] = [-0.293, +0.332]$)
  - `D4`: $+0.0061 \pm 0.0200$ ($\sigma_{\text{int}} = 0.191$, $[p_5, p_{95}] = [-0.336, +0.309]$)
  - `D5`: $+0.0133 \pm 0.0219$ ($\sigma_{\text{int}} = 0.209$, $[p_5, p_{95}] = [-0.318, +0.354]$)

---

## 2. Observational Historical Shift: Dataset, Definition, Detrending, and Epoch Sensitivity

![Observational CP-vs-EP shift sensitivity across detrending methods, definitions, and SST products](figures/fig1_obs_shift_sensitivity.png)

### Table 1: Observed 4-Dataset Mean $\Delta f_{\text{CP}}$ Across Detrending Modes, Definitions, and Epochs
| Epoch Split | Mode | D1 Yeh/Kug ($0.5^\circ$C) | D2 Yeh/Kug (std) | D3 Takahashi (E/C) | D4 Ren & Jin | D5 Ashok (EMI) | **5-Def Mean** |
|---|---|---:|---:|---:|---:|---:|---:|
| **1985–2019 vs 1950–1984** *(DAMIP 35v35)* | **`rel_sst`** | **$+0.293$** | **$+0.222$** | **$+0.021$** | **$+0.233$** | **$+0.132$** | **$+0.180$** |
| | `lin_detrend` | $+0.258$ | $+0.230$ | $+0.101$ | $+0.249$ | $+0.185$ | $+0.205$ |
| | `quad_detrend` | $+0.186$ | $+0.266$ | $+0.120$ | $+0.278$ | $+0.196$ | $+0.209$ |
| | `run30_clim` | $+0.275$ | $+0.291$ | $+0.114$ | $+0.311$ | $+0.232$ | $+0.245$ |
| | `raw_1951_1980` | $+0.291$ | $+0.348$ | $-0.007$ | $+0.312$ | $-0.220$ | $+0.145$ |
| **1980–2024 vs 1950–1979** *(Ext 30v45)* | **`rel_sst`** | $+0.188$ | $+0.095$ | $-0.137$ | $+0.129$ | $+0.002$ | **$+0.056$** |
| | `lin_detrend` | $+0.177$ | $+0.125$ | $-0.030$ | $+0.130$ | $+0.037$ | $+0.088$ |
| **2000–2024 vs 1960–1999** *(Jia & Guo split)* | **`rel_sst`** | $+0.171$ | $+0.252$ | $+0.013$ | $+0.248$ | $+0.252$ | **$+0.187$** |
| | `lin_detrend` | $+0.137$ | $+0.350$ | $+0.194$ | $+0.339$ | $+0.342$ | $+0.272$ |
| **1980–2019 vs 1900–1979** *(Long 120-yr)* | **`rel_sst`** | $+0.290$ | $+0.177$ | $-0.013$ | $+0.237$ | $+0.160$ | **$+0.170$** |
| | `lin_detrend` | $+0.193$ | $+0.198$ | $+0.082$ | $+0.218$ | $+0.166$ | $+0.171$ |

**Key observational findings:**
1. **Substantial inter-dataset uncertainty (`damip_35v35`, `rel_sst`):** Across the 4 SST products, $\Delta f_{\text{CP}}$ spans $[+0.155, +0.525]$ in D1 (HadISST1 $+0.179$, KaplanV2 $+0.155$, ERSSTv5 $+0.314$, COBE2 $+0.525$), $[+0.136, +0.292]$ in D2, $[-0.058, +0.069]$ in D3, $[+0.067, +0.358]$ in D4, and $[+0.083, +0.182]$ in D5. Only COBE2 on D1 reaches one-sided Fisher $p < 0.05$ ($p=0.02$); ERSSTv5, HadISST1, and KaplanV2 yield $p = 0.11\text{–}0.78$ across all 5 definitions under `rel_sst`.
2. **Takahashi $E/C$ structural difference:** Because extreme super-El Niños (1982/83 $E^*=+4.04$, 1997/98 $E^*=+4.62$) create strong positive skewness in $E$, moderate EP events in the early epoch (e.g., 1957/58, 1965/66) satisfy $C^* > E^*$, placing early-epoch $f_{\text{CP}} \approx 0.70\text{–}0.77$ (`9/12` in ERSSTv5) and leaving little margin for increase ($\Delta f_{\text{CP}} = +0.021$ under `rel_sst`).
3. **Opposing non-detrended (`raw_1951_1980`) biases:** Uniform warming disproportionately pushes smaller-variance Niño4 past thresholds relative to Niño3, inflating D2 from $+0.222 \to +0.348$ and D4 from $+0.233 \to +0.312$. Conversely, because $\text{EMI} = T_A - 0.5 T_B - 0.5 T_C$ cancels uniform warming while raw Niño3 warms, raw D5 flips sign from $+0.132 \to -0.220$.
4. **Epoch-boundary & seasonality sensitivity:** Moving the split from `1985` to `1980` and extending through `2024/25` (`ext_30v45`) places all four major EP events (`1982/83`, `1997/98`, `2015/16`, `2023/24`) in the late epoch, shrinking the 5-definition `rel_sst` mean shift from $+0.180$ to $+0.056$. Using NDJ instead of DJF on ERSSTv5 (`rel_sst`, `1985–2019` vs `1950–1984`) gives slightly larger shifts (`D1`: $+0.262$, `D2`: $+0.486$, `D3`: $+0.179$, `D4`: $+0.279$, `D5`: $+0.084$).

---

## 3. Direct Multi-Model CMIP6 DAMIP Attribution

![Direct CMIP6 DAMIP attribution across ALL, hist-nat, hist-GHG, and hist-aer](figures/fig2_damip_attribution.png)

### Table 2: Strictly Matched 10-Model CMIP6 DAMIP Attribution (`1985–2019` vs `1950–1984`, Equal-Model Weighted)
*(Ensemble sizes: `ALL` $N=134$, `hist-nat` $N=107$, `hist-GHG` $N=84$, `hist-aer` $N=82$ across the exact same 10 models. Hierarchical 95% CIs resample both models and members; `HS` = 4 high-ENSO-skill DAMIP models: IPSL-CM6A-LR, MIROC6, MRI-ESM2-0, NorESM2-LM.)*

| Mode & Defn | Obs (4-ds) | `ALL` [95% CI] | `hist-nat` [95% CI] | `hist-GHG` | `hist-aer` | **`ALL-NAT`** | `HS` (`ALL-NAT`) | SNR | $p_{\text{NAT}}^{\text{emp}}$ | $\text{PR}_{\text{gauss}}$ | $\text{FAR}_{\text{gauss}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`rel_sst` — D1** | $+0.293$ | $+0.007$ $[-0.071,+0.095]$ | $-0.007$ $[-0.073,+0.066]$ | $+0.037$ | $+0.023$ | **$+0.014$** | $+0.038$ | $+0.08$ | $0.036$ | $1.66$ | $+0.40$ |
| **`rel_sst` — D2** | $+0.222$ | $+0.031$ $[-0.060,+0.130]$ | $-0.039$ $[-0.146,+0.065]$ | $+0.051$ | $+0.022$ | **$+0.070$** | $+0.087$ | $+0.33$ | $0.119$ | $1.61$ | $+0.38$ |
| **`rel_sst` — D3** | $+0.021$ | $-0.040$ $[-0.122,+0.049]$ | $-0.001$ $[-0.093,+0.088]$ | $-0.018$ | $+0.062$ | **$-0.039$** | $+0.028$ | $-0.25$ | $0.490$ | $0.74$ | $-0.36$ |
| **`rel_sst` — D4** | $+0.233$ | $+0.011$ $[-0.077,+0.122]$ | $-0.005$ $[-0.097,+0.091]$ | $+0.053$ | $+0.029$ | **$+0.016$** | $+0.059$ | $+0.09$ | $0.095$ | $1.10$ | $+0.09$ |
| **`rel_sst` — D5** | $+0.132$ | $-0.019$ $[-0.111,+0.106]$ | $+0.002$ $[-0.095,+0.101]$ | $+0.033$ | $+0.067$ | **$-0.021$** | $+0.027$ | $-0.11$ | $0.348$ | $0.81$ | $-0.23$ |
| **`rel_sst` 5-Def Mean** | **$+0.180$** | **$-0.002$** | **$-0.010$** | **$+0.031$** | **$+0.041$** | **$+0.008$** | **$+0.048$** | **$+0.03$** | — | — | — |
| `lin_detrend` — D1 | $+0.258$ | $+0.038$ $[-0.023,+0.109]$ | $-0.003$ $[-0.060,+0.056]$ | $+0.063$ | $+0.044$ | $+0.042$ | $+0.033$ | $+0.28$ | $0.057$ | $2.07$ | $+0.52$ |
| `lin_detrend` — D2 | $+0.230$ | $+0.087$ $[+0.018,+0.157]$ | $-0.031$ $[-0.102,+0.041]$ | $+0.081$ | $+0.034$ | $+0.118$ | $+0.166$ | $+0.67$ | $0.087$ | $2.52$ | $+0.60$ |
| `lin_detrend` — D3 | $+0.101$ | $+0.040$ $[-0.016,+0.096]$ | $-0.009$ $[-0.072,+0.058]$ | $+0.050$ | $+0.047$ | $+0.049$ | $+0.055$ | $+0.34$ | $0.190$ | $1.47$ | $+0.32$ |
| `lin_detrend` — D4 | $+0.249$ | $+0.063$ $[+0.011,+0.121]$ | $-0.005$ $[-0.076,+0.075]$ | $+0.080$ | $+0.039$ | $+0.067$ | $+0.065$ | $+0.36$ | $0.085$ | $1.29$ | $+0.23$ |
| `lin_detrend` — D5 | $+0.185$ | $+0.001$ $[-0.062,+0.075]$ | $+0.036$ $[-0.042,+0.116]$ | $+0.070$ | $+0.034$ | $-0.035$ | $-0.071$ | $-0.20$ | $0.252$ | $0.63$ | $-0.58$ |
| `lin_detrend` 5-Def Mean | $+0.205$ | $+0.046$ | $-0.002$ | $+0.069$ | $+0.040$ | $+0.048$ | $+0.050$ | $+0.29$ | — | — | — |
| `quad_detrend` 5-Def Mean | $+0.209$ | $+0.041$ | $-0.011$ | $+0.073$ | $+0.044$ | $+0.053$ | $+0.073$ | $+0.30$ | — | — | — |
| `run30_clim` 5-Def Mean | $+0.245$ | $+0.047$ | $-0.010$ | $+0.070$ | $+0.034$ | $+0.057$ | $+0.107$ | $+0.36$ | — | — | — |
| `raw_1951_1980` — D2 | $+0.348$ | $+0.132$ $[+0.027,+0.240]$ | $-0.030$ $[-0.124,+0.066]$ | $+0.142$ | $-0.002$ | $+0.162$ | $+0.173$ | $+0.83$ | $0.050$ | $3.05$ | $+0.67$ |
| `raw_1951_1980` — D5 | $-0.220$ | $-0.206$ $[-0.302,-0.094]$ | $+0.028$ $[-0.067,+0.122]$ | $-0.274$ | $+0.174$ | $-0.234$ | $-0.163$ | $-1.18$ | $0.832$ | $0.63$ | $-0.59$ |

**Key DAMIP attribution findings and physical mechanism of the `rel_sst` vs box-detrended gap:**
1. **Why box-wise detrending yields a larger forced signal ($+0.048\text{ to }+0.057$) than Relative SST ($+0.008$):** In CMIP6 `ALL` and `hist-GHG`, the equatorial eastern Pacific warms slightly faster than the western/central Pacific ($\Delta \text{Grad}_{W-E} = -0.022^\circ\text{C}$ in `ALL`, $-0.057^\circ\text{C}$ in `hist-GHG`). Under `rel_sst` (which removes only the spatially uniform $20^\circ\text{S–}20^\circ\text{N}$ mean), that differential eastern warming remains inside `rel-N3`, offsetting the modest dynamical CP shift and leaving net `ALL` $\Delta f_{\text{CP}} \approx 0$ (`-0.002` across 10 DAMIP models; `-0.005` across $N=168$ realizations from all 13 models over `1980–2024 vs 1950–1979`). Separately detrending Niño3 and Niño4 (`lin_detrend`, `quad_detrend`, `run30_clim`) removes the differential eastern warming trend and exposes a modest forced CP shift of $+0.04\text{–}+0.08$ (`ALL`) / $+0.05\text{–}+0.12$ (`ALL - NAT`) on D1/D2/D4—still only ~23%–28% of the 5-definition observed shift (and $\text{SNR} \le 0.67$).
2. **Robustness across 12 DAMIP models (1950–2013), 120-year window (1900–2019), 13-model SMILEs (1950–2024), and weighting:**
   - **12-model 1950–1981 vs 1982–2013 check** (adding `CESM2` and `GISS-E2-1-G`): `rel_sst` `ALL - NAT` = $+0.040, +0.084, -0.041, +0.053, +0.008$ (5-def mean $+0.029$); `lin_detrend` = $+0.080, +0.140, +0.122, +0.092, +0.002$.
   - **Long epoch (`1980–2019` vs `1900–1979`):** `rel_sst` `ALL - NAT` = $+0.020, +0.040, -0.002, +0.022, +0.021$ (5-def mean $+0.020$ vs Obs $+0.170$); `quad_detrend` `ALL - NAT` = $+0.029, +0.093, +0.054, +0.066, +0.036$ (5-def mean $+0.056$ vs Obs $+0.184$).
   - **Member-weighted vs equal-model-weighted (`damip_35v35`, `rel_sst`):** Member-weighted `ALL` means are even slightly lower ($-0.011, -0.011, -0.055, -0.028, -0.043$), confirming the near-zero `rel_sst` forced shift is not driven by small-ensemble models.
   - **High-ENSO-skill subset (`HS`):** Slightly more positive (`+0.048` `rel_sst` 5-def mean, `+0.050` `lin_detrend`), still leaving ~73%–76% to internal variability.
3. **Sub-additivity of `hist-GHG` and `hist-aer`:** Under `rel_sst`, `hist-GHG` ($+0.031$) and `hist-aer` ($+0.041$) both show weak positive shifts in $f_{\text{CP}}$ (with `hist-aer` strongest on D3 $+0.062$ and D5 $+0.067$ consistent with aerosol-driven zonal-gradient strengthening), yet `ALL` ($-0.002$) is smaller than their linear sum (`additivity residual` $-0.061$ to $-0.117$), reflecting nonlinear interactions between GHG stratification warming and aerosol cooling on equatorial Pacific mean state and convective thresholds.

---

## 4. Resolving the Equatorial Zonal-Gradient Paradox & Ground-Truth Audit of Gan et al. (2023)

![Zonal SST gradient paradox, within-ensemble coupling, and Gan et al. (2023) ground-truth audit](figures/fig3_gradient_paradox_and_gan_audit.png)

### 4.1 Equatorial Zonal SST Gradient Discrepancy and GHG–Aerosol Cancellation
For the standard west-minus-east equatorial Pacific zonal SST gradient ($\text{Grad}_{W-E}$: $5^\circ\text{S–}5^\circ\text{N}$, $120^\circ\text{E–}170^\circ\text{E}$ minus $170^\circ\text{W–}80^\circ\text{W}$, DJF `1985–2019` minus `1950–1984`):
- **Observations (4-dataset mean):** **$+0.219^\circ\text{C}$** (ERSSTv5 $+0.187^\circ\text{C}$, COBE2 $+0.197^\circ\text{C}$, KaplanV2 $+0.230^\circ\text{C}$, HadISST1 $+0.264^\circ\text{C}$); Gan et al. gradient (`135–165°E` minus `175–145°W`): **$+0.263^\circ\text{C}$**.
- **CMIP6 DAMIP (10 matched models, equal-model weighted):**
  - `hist-GHG`: **$-0.057^\circ\text{C}$** (95% CI $[-0.103, 0.000]$) — El Niño-like weakening
  - `hist-aer`: **$+0.042^\circ\text{C}$** (95% CI $[-0.024, +0.112]$) — La Niña-like strengthening (**canceling ~74% of GHG weakening!**)
  - `hist-nat`: **$+0.005^\circ\text{C}$** (95% CI $[-0.046, +0.057]$)
  - `ALL` (`historical+ssp245`): **$-0.022^\circ\text{C}$** (95% CI $[-0.094, +0.061]$; exceedance of obs $p_{\text{obs}} = 0.063$ for $\text{Grad}_{W-E}$, $p_{\text{obs}} = 0.033$ for $\text{Grad}_{\text{Gan}}$).

### 4.2 Within-Ensemble Coupled Dynamical Sensitivity ($\beta_{W-E}$) and Thermostat Upper Bound
Demeaning $\Delta f_{\text{CP}}$ and $\Delta \text{Grad}_{W-E}$ within each `(model, experiment)` group across all $N = 445$ realizations ($G = 43$ groups, exact FE $\text{df} = N - G - 1 = 401$, plus model-clustered CR1 SEs over $M = 13$ models) isolates the pure coupled internal sensitivity $\beta_{W-E} = \partial \Delta f_{\text{CP}} / \partial \Delta \text{Grad}_{W-E}$ (Table 3):

| Definition (`rel_sst`) | $\beta_{W-E} \pm \text{SE}_{\text{FE}}$ ($\text{K}^{-1}$) | $p_{\text{FE}}$ | $\text{SE}_{\text{cl}}$ ($p_{\text{cl}}$) | $\beta_{\text{AMV}}$ ($p_{\text{FE}}$) | Top-15% vs Bot-15% $\Delta \text{Grad}$ | Thermostat Upper Bound ($\beta_{W-E}\Delta G_{\text{obs}}$) |
|---|---:|---:|---:|---:|---:|---:|
| **D1 Yeh/Kug ($0.5^\circ$C)** | $+0.505 \pm 0.093$ | $9.8\times 10^{-8}$ | $0.119$ ($1.1\times 10^{-3}$) | $-0.042$ ($0.66$) | $+0.050$ vs $-0.139$ | **$+0.111$** (38% of obs $+0.293$) |
| **D2 Yeh/Kug (std)** | $+0.551 \pm 0.105$ | $2.3\times 10^{-7}$ | $0.066$ ($2.3\times 10^{-6}$) | $-0.087$ ($0.41$) | $+0.057$ vs $-0.148$ | **$+0.121$** (55% of obs $+0.222$) |
| **D3 Takahashi (E/C)** | $+0.700 \pm 0.083$ | $7.5\times 10^{-16}$ | $0.185$ ($2.6\times 10^{-3}$) | $-0.002$ ($0.98$) | $+0.078$ vs $-0.194$ | **$+0.154$** |
| **D4 Ren & Jin** | $+0.636 \pm 0.095$ | $7.2\times 10^{-11}$ | $0.111$ ($9.3\times 10^{-5}$) | $-0.098$ ($0.32$) | $+0.073$ vs $-0.161$ | **$+0.140$** (60% of obs $+0.233$) |
| **D5 Ashok (EMI)** | $+0.604 \pm 0.094$ | $3.9\times 10^{-10}$ | $0.084$ ($1.1\times 10^{-5}$) | $+0.027$ ($0.78$) | $+0.077$ vs $-0.149$ | **$+0.133$** ($\sim 100\%$ of obs $+0.132$) |

Thus, CMIP6 models **robustly capture the physical link** between a stronger zonal SST gradient and higher CP El Niño fraction across all 5 definitions (FE $p < 3\times 10^{-7}$, model-clustered $p_{\text{cl}} \le 2.6\times 10^{-3}$), while showing **no significant within-ensemble direct AMV coupling** ($p \ge 0.32$). Consequently, the attribution cleanly bifurcates by the unresolved cause of the $+0.219^\circ\text{C}$ observed gradient strengthening:
- **Regime I (CMIP6-faithful forcing, observed gradient strengthening is predominantly internal IPO/PDV):** External forcing accounts for **$0\%\text{–}31\%$** (`rel_sst`, mean ~4%) or **~$20\%\text{–}30\%$** (box-detrended), with internal variability contributing **~$70\%\text{–}96\%$** (`rel_sst`) or **~$50\%\text{–}80\%$** (box-detrended).
- **Regime II (Upper-bound ocean dynamical thermostat: 100% of observed $+0.219^\circ\text{C}$ gradient strengthening is externally forced):** Propagating $\Delta G_{\text{obs}}$ via $\beta_{W-E}$ bounds the forced shift at **$+0.111\text{ to }+0.154$**, i.e., **at most ~38%–60%** of the observed D1/D2/D4 shifts (up to ~100% of the modest D5 shift), still requiring substantial internal variability to reach the observed magnitude in D1/D2/D4.

### 4.3 Synthetic Ground-Truth Audit of Gan et al. (2023, *Nature Communications*)
We implemented Gan et al. (2023)'s exact attribution estimator (their Methods: *Estimates of the forced and internal components*) over `1871–2017` (relative to `1901–2010`): regress annual GMSST onto DAMIP MMM $[1, T_{\text{GHG}}, T_{\text{NAT}}, T_{\text{AER}}] \to \hat{F}(t)$, then regress the annual equatorial zonal SST gradient onto $[1, \hat{F}(t)] \to \widehat{G}_{\text{EX}}^{\text{Gan}}(t)$.
1. **Reproduction on real observations (1871–2017):** Our implementation reproduces Gan et al.'s strongly positive estimated forced gradient over 1981–2017: 4-dataset mean $\Delta G_{\text{tot}} = +0.164^\circ\text{C}$ vs. $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} = +0.185^\circ\text{C}$ (112.9% of total; ERSSTv5 $+0.119/+0.099^\circ\text{C}$, HadISST1 $+0.198/+0.217^\circ\text{C}$, COBE2 $+0.219/+0.188^\circ\text{C}$, KaplanV2 $+0.206/+0.153^\circ\text{C}$).
2. **Ground-truth test on $N = 126$ CMIP6 `historical+ssp245` realizations (6 models with $M \ge 10$ complete 1871–2017 members: `ACCESS-ESM1-5`, `CNRM-CM6-1`, `CanESM5`, `GISS-E2-1-G`, `IPSL-CM6A-LR`, `MIROC6`):** Defining each model's ensemble mean as its known ground-truth forced gradient $\Delta G_{\text{EX}}^{\text{true}}$ and $\Delta G_{\text{IV}}^{\text{true}} = \Delta G_{\text{tot}} - \Delta G_{\text{EX}}^{\text{true}}$:
   - **Internal-to-forced leakage slope:** Regressing estimator error $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} - \Delta G_{\text{EX}}^{\text{true}}$ against pure internal anomaly $\Delta G_{\text{IV}}^{\text{true}}$ yields a leakage slope of **$63.5\% \pm 4.5\%$ ($r = 0.784, p = 1.86\times 10^{-27}$)** on $\text{Grad}_{\text{Gan}}$ (**$65.3\% \pm 4.3\%$** using leave-one-out ensemble mean to exclude $1/M$ self-inclusion) and **$59.9\%$ ($r = 0.726$)** on $\text{Grad}_{W-E}$. Because $\hat{F}(t)$ is monotonically rising over 1871–2017, regressing a single realization's local gradient onto $\hat{F}(t)$ mechanically absorbs ~60–65% of any purely internal centennial/multidecadal trend into $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}}$.
   - **Selection-conditioned sign-flip failure:** Among the top-15% strengthening realizations ($N=19$, mean $\Delta G_{\text{tot}} = +0.039^\circ\text{C}$, mean $\Delta G_{\text{EX}}^{\text{true}} = -0.010^\circ\text{C}$, mean $\Delta G_{\text{IV}}^{\text{true}} = +0.049^\circ\text{C}$), Gan et al.'s estimator reports $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} = +0.018^\circ\text{C}$ (bias $+0.028^\circ\text{C}$) and yields $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$ in **15/19 (78.9%)** of cases. Separating models by ground-truth sign: 2 of the 6 audited models have slightly positive ensemble-mean forcing (`CNRM-CM6-1` $+0.0144^\circ\text{C}$, `IPSL-CM6A-LR` $+0.0025^\circ\text{C}$; contributing 8 of the 19 cases, 7 with $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$), while the 4 negative-truth models (`ACCESS-ESM1-5`, `CanESM5`, `GISS-E2-1-G`, `MIROC6`) contribute 11 of the 19 cases with **8/11 (72.7%)** strict false-positive sign flips (i.e., **8/19 = 42.1%** of all top-15% cases). Restricted to the top-15% strengthening realizations of the 4 negative-truth models alone ($N=16$), **11/16 (68.8%)** are strict false-positive sign flips ($\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$ despite $\Delta G_{\text{EX}}^{\text{true}} \le 0$; overall sign-error rate across all 126 runs: 24.6%).
   - Furthermore, Gan et al.'s linear gradient-to-event-count regression pools 4 highly correlated observational products (HadISST1, ERSSTv5, Kaplan, and their own average) across the same 5 historical epochs as "$N=20$", inflating effective degrees of freedom by $4\times$ ($N_{\text{eff}} \le 5$).

---

## 5. Convergence, Jackknife Stability, Threshold Sensitivity, and Scope/Caveats

![Ensemble-size convergence and leave-one-model-out jackknife stability](figures/fig4_convergence_and_jackknife.png)

### Table 4: Convergence & Robustness Diagnostics (`rel_sst`, `D2_YehKug_std`, `damip_35v35`)
- **Ensemble-size convergence (500 bootstrap draws at $N/4 \to N/2 \to 3N/4 \to N$):**
  - `MultiModel_DAMIP` (10 models): $+0.0726 \pm 0.0680 \to +0.0679 \pm 0.0474 \to +0.0720 \pm 0.0399 \to +0.0685 \pm 0.0324$ (exact $N^{-1/2}$ Monte Carlo SD decay: $0.0680/2 = 0.0340 \approx 0.0324$).
  - `CanESM5`: $+0.0030 \pm 0.1366 \to +0.0095 \pm 0.0950 \to +0.0060 \pm 0.0760 \to +0.0058 \pm 0.0661$.
  - `MIROC6`: $-0.0577 \pm 0.1057 \to -0.0565 \pm 0.0684 \to -0.0549 \pm 0.0587 \to -0.0576 \pm 0.0511$.
- **Leave-one-model-out jackknife (all 10 matched DAMIP models):** Dropping each model in turn keeps `ALL - NAT` tightly bounded in **$[+0.0412, +0.0938]$** (jackknife $\text{SE} = 0.0525$; dropping `NorESM2-LM` gives $+0.0412$, dropping `CNRM-CM6-1` gives $+0.0938$, dropping unmasked `BCC-CSM2-MR` or `FGOALS-g3` gives $+0.0568$ and $+0.0932$).
- **Joint `sftlf`-masking sensitivity (7 fully masked DAMIP models):** Simultaneously dropping all 3 unmasked DAMIP models (`BCC-CSM2-MR`, `CNRM-CM6-1`, `FGOALS-g3`) shifts `rel_sst` `ALL - NAT` from `D1:+0.014, D2:+0.070, D3:-0.039, D4:+0.016, D5:-0.021` to **`D1:+0.065, D2:+0.114, D3:+0.004, D4:+0.064, D5:+0.049`** (5-def mean $+0.059$ vs $+0.008$; still majority internal, while notably flipping coastal-sensitive `D5` EMI positive).
- **Event threshold sensitivity (`rel_sst`, `damip_35v35`):**
  - `D1` ($0.4 / 0.5 / 0.6^\circ\text{C}$): Obs $+0.266 / +0.293 / +0.250$ vs DAMIP `ALL - NAT` $+0.022 / +0.014 / +0.019$.
  - `D2` ($0.5 / 0.75 / 1.0\sigma$): Obs $+0.327 / +0.222 / +0.175$ vs DAMIP `ALL - NAT` $+0.025 / +0.070 / +0.145$ (note the $1.0\sigma$ tail has fewer events per 35-yr window, inflating sampling variance).
  - `D3` ($0.5 / 0.75 / 1.0\sigma$): Obs $+0.002 / +0.021 / -0.015$ vs DAMIP `ALL - NAT` $-0.037 / -0.039 / +0.010$.

### Scope and Explicit Caveats
1. **CMIP6 mean-state zonal SST gradient bias (primary physical caveat):** Because CMIP6 models systematically fail to reproduce the full magnitude of the observed 1950–2019 equatorial Pacific zonal SST gradient strengthening ($p_{\text{obs}} = 0.03\text{–}0.06$), unconditioned DAMIP attribution reflects the CMIP6 forced response only. Our Regime II thermostat bound ($\beta_{W-E} \Delta G_{\text{obs}}$) explicitly brackets the alternative hypothesis that the gradient strengthening is externally forced, assuming the coupled sensitivity $\beta_{W-E}$ holds across forced and internal mean-state shifts.
2. **Surface temperature proxy (`Amon/ts`) and missing `sftlf` in 4 models:** Direct comparison against native `Omon/tos` confirms $r \ge 0.9990$ and 100.0% DJF CP/EP agreement across 3 models; 4 models lacked `fx/sftlf` on accessible fast mirrors. As quantified above, jointly dropping the 3 unmasked DAMIP models increases `rel_sst` `ALL - NAT` to $+0.004\text{ to }+0.114$ (mean $+0.059$, flipping coastal-sensitive `D5` EMI from $-0.021$ to $+0.049$), leaving internal variability dominant across all definitions while highlighting coastal masking sensitivity in `EMI`.
3. **Finite historical sample & model set:** Only 10 CMIP6 models provided full matched 1850–2020 coverage across all four DAMIP experiments (`ALL`, `NAT`, `GHG`, `AER`), though adding `CESM2` and `GISS-E2-1-G` (12 models through 2013) and `MPI-ESM1-2-LR` (13 models for `ALL` through 2024) confirms unchanged conclusions.

---

## 6. Exact Offline Reproduction Command

All raw global NetCDF files were cropped on the fly and deleted; the complete extracted monthly observational and CMIP6 indices reside in `submission/PC-005894/data/`. Any verifier can reproduce all JSON summaries, statistical tables, bootstraps, synthetic Gan et al. audit, and Figures 1–4 offline in **~2 minutes on 1 CPU core**:

```bash
cd submission/PC-005894
OMP_NUM_THREADS=1 python3 scripts/04_run_attribution_analysis.py
```

Full data-fetch scripts (`scripts/01_fetch_obs_and_extract.py`, `scripts/02_fetch_cmip6_damip.py`, `scripts/03_validate_ts_vs_tos.py`) and exact URL/variant provenance (`data/obs_manifest.json`, `data/cmip6_manifest.json`, `data/ts_vs_tos_validation.json`) are included alongside `data/results_summary.json`.

---

## 7. References

### Directly Opened Papers (Full Text or Verified OpenAlex Abstract)
1. **Gan, R., Liu, Q., Huang, G., Hu, K., & Li, X. (2023).** Greenhouse warming and internal variability increase extreme and central Pacific El Niño frequency since 1980. *Nature Communications*, 14, 394. `https://doi.org/10.1038/s41467-023-36053-7` *(Full text XML opened via Europe PMC `PMC9873625`)*
2. **Eyring, V., Gillett, N. P., Achuta Rao, K. M., et al. (2021).** Human Influence on the Climate System (Chapter 3, Section 3.7.3: El Niño–Southern Oscillation, pp. 495–499). In *Climate Change 2021: The Physical Science Basis (IPCC AR6 WGI)*. `https://www.ipcc.ch/report/ar6/wg1/downloads/report/IPCC_AR6_WGI_Chapter03.pdf` *(Full PDF opened, pp. 495–499 read)*
3. **Jia, L., & Guo, Y. (2025).** Increased Frequency of Central Pacific El Niño Events Since 2000 Caused by Frequent Anomalous Warm Zonal Advection. *Atmosphere*, 16(6), 654. `https://doi.org/10.3390/atmos16060654` *(Full 17-page OA PDF opened & read)*
4. **Freund, M. B., Brown, J. R., Marshall, A. G., et al. (2024).** Interannual ENSO diversity, transitions, and projected changes in observations and climate models. *Environmental Research Letters*, 19, 114005. `https://doi.org/10.1088/1748-9326/ad78db` *(Full OA HTML opened & read)*
5. **Knebel, O., Felis, T., Kölling, M., Kench, P. S., & Eisenhauer, A. (2026).** Western Pacific corals reveal Common Era changes in ENSO-diversity, thermal stress, and volcanic cooling. *Communications Earth & Environment*. `https://doi.org/10.1038/s43247-026-03981-3` *(Abstract read via OpenAlex)*

### Directly Accessed Public Data Archives
- **NOAA ERSSTv5:** `https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc`
- **UK Met Office HadISST1:** `https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz`
- **JMA COBE-SST2:** `https://downloads.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc`
- **Kaplan Extended SST v2:** `https://downloads.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc`
- **NOAA CPC Niño Indices (validation):** `https://www.cpc.ncep.noaa.gov/data/indices/ersst5.nino.mth.91-20.ascii`
- **CMIP6 DAMIP / ScenarioMIP / DECK Archive:** ESGF ORNL Solr API (`https://esgf-node.ornl.gov/esgf-1-5-bridge`) and public HTTPS mirrors (`g-52ba3.fd635.8443.data.globus.org`, `crd-esgf-drc.ec.gc.ca`, `dpesgf03.nccs.nasa.gov`, `esgf3.dkrz.de`, `esgf-data.ucar.edu`; full per-file provenance in `data/cmip6_manifest.json`).
