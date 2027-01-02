# Attribution of the Historical Shift Toward Central-Pacific El Niño Events (PC-005894)

## Executive Summary

We perform a direct multi-model detection-and-attribution analysis of the historical shift in the relative occurrence of Central-Pacific (CP) versus Eastern-Pacific (EP) El Niño events, combining **four independent instrumental SST products** (NOAA ERSSTv5, UK Met Office HadISST1, JMA COBE-SST2, and Kaplan Extended SST v2; 1850/1870–2023/2026) with **560 coupled climate realizations across 13 CMIP6 models** (~98,400 simulated model-years, all 13 models ocean-masked with their native `fx/sftlf` land-fraction masks; 10 strictly matched DAMIP models spanning 1850–2020 across `historical+ssp245`, `hist-nat`, `hist-GHG`, `hist-aer`, a 12-model 1850–2013 DAMIP check including CESM2 and GISS-E2-1-G, 3 large-ensemble SMILEs including MPI-ESM1-2-LR, and 6,500 years of `piControl`) evaluated consistently across **five standard CP/EP definitions** and **five detrending/baseline treatments**.

Our main quantitative results address `still_open` directly while explicitly separating what CMIP6 DAMIP simulations support from what remains unresolved due to model uncertainty and the equatorial Pacific zonal SST gradient discrepancy:

1. **Observational shift and strong methodological sensitivity:** Over the matched 35-year epoch split (`1985–2019` minus `1950–1984`, boreal winter DJF), the 4-dataset mean shift in CP fraction $\Delta f_{\text{CP}} = f_{\text{CP}}(\text{late}) - f_{\text{CP}}(\text{early})$ is **positive under 4 of 5 definitions**, averaging **$+0.180$** under instantaneous tropical-mean-removed Relative SST (`rel_sst`: Yeh/Kug $0.5^\circ\text{C}$ $+0.293$, Yeh/Kug std $+0.222$, Ren & Jin $+0.233$, Ashok EMI $+0.132$, Takahashi $E/C$ $+0.021$), **$+0.205$** under linear detrending, **$+0.209$** under quadratic detrending, and **$+0.245$** under 30-year running climatology. However, individual single-dataset Fisher exact tests rarely reach $p < 0.05$ due to small sample sizes (~10–15 events per 35-year epoch), Takahashi $E/C$ exhibits near-zero shift ($+0.021$ `rel_sst`) because extreme EP skewness classifies moderate 1950s–60s events as $C > E$, extending through 2024/25 (`1980–2024` vs `1950–1979`, incorporating the 2015/16 and 2023/24 EP events alongside 1982/83 and 1997/98) reduces the 5-definition mean shift sharply to **$+0.056$** (`rel_sst`) / **$+0.088$** (`lin_detrend`), and fixed-baseline non-detrended indices (`raw_1951_1980`) introduce opposing artifacts ($+0.348$ inflation in standardized Niño4 vs. $-0.220$ inversion in self-detrending EMI).
2. **Direct CMIP6 DAMIP attribution (`ALL - NAT`) with explicit contrast uncertainty:** Across the 10 strictly matched, ocean-masked CMIP6 DAMIP models (`1985–2019` minus `1950–1984`, equal-model weighted), unforced multidecadal internal variability is large ($\sigma_{\text{int}} = 0.192\text{–}0.226$ across $N=91$ non-overlapping 70-yr `piControl` segments; zero-shift null verified within $<0.85\text{ SE}$ on all 5 definitions; 5th–95th internal envelope $[-0.38, +0.39]$). Uncertainty in the paired forced contrast $\Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}}$ is quantified directly via model-cluster bootstrap across the 10 per-model contrasts (with Student-$t_9$ and fixed-model member bootstrap CIs reported alongside):
   - Under **Relative SST (`rel_sst`)**, the direct CMIP6 forced shift $\Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}}$ has a near-zero 5-definition mean of **$+0.017$** (**95% model-bootstrap CI $[-0.066, +0.104]$**; Student-$t_9$ $[-0.089, +0.122]$; fixed-model member bootstrap $[-0.035, +0.070]$), with every individual definition's 95% CI spanning zero (`D1`: $+0.021\ [-0.049, +0.098]$, `D2`: $+0.086\ [-0.011, +0.183]$, `D3`: $-0.037\ [-0.138, +0.069]$, `D4`: $+0.012\ [-0.088, +0.116]$, `D5`: $+0.001\ [-0.092, +0.093]$; all $|\text{SNR}| \le 0.40$). Against the $+0.180$ observed 5-definition mean, this corresponds to a point estimate of **~9%** forced but a wide 95% uncertainty interval spanning **$-36\%$ to $+58\%$** (and $-49\%$ to $+68\%$ under $t_9$; up to $+83\%$ on `D2_YehKug_std`). Consistent near-zero point estimates are confirmed by the 12-model 1950–2013 check ($+0.034\ [-0.028, +0.096]$), 1900–2019 long-epoch check ($+0.028\ [-0.031, +0.089]$), and 168-member 13-model 1950–2024 `ALL` mean ($+0.001$).
   - Under **box-wise detrending** (`lin_detrend`, `quad_detrend`, `run30_clim`), removing the models' weak El Niño-like eastern Pacific mean warming exposes a **modest positive forced shift** on 4/5 definitions (`ALL - NAT` 5-definition mean **$+0.052\ [+0.009, +0.098]$** for `lin_detrend`, **$+0.058\ [+0.013, +0.104]$** for `quad_detrend`, and **$+0.061\ [+0.011, +0.115]$** for `run30_clim`; Student-$t_9$ CIs $[-0.002, +0.107]$ to $[-0.003, +0.125]$), reaching $+0.100\text{ to }+0.118$ on `D2_YehKug_std` (`[+0.038, +0.190]` in `lin_detrend`) and $+0.068\text{ to }+0.079$ on `D4_RenJin` (`[+0.035, +0.103]`). Against $+0.205\text{ to }+0.245$ observed, the 5-definition mean point estimate is **~25%–28%** forced with 95% model-bootstrap uncertainty spanning **~4%–50%** (and up to **~83%** on `D2_YehKug_std`).
   - Thus, **conditioned on CMIP6 historical forcing**, direct DAMIP point estimates attribute **~9%** (`rel_sst`) to **~25%–28%** (box-detrended) of the 5-definition observed shift to external forcing, favoring internal variability as the larger contributor—but 10-model sampling and structural uncertainty remain substantial, allowing forced contributions up to **~50%–58%** on the 5-definition mean (and up to **~83%** on standardized Niño4/Niño3).
3. **Equatorial Pacific zonal SST gradient paradox, GHG–aerosol cancellation, and conditional linear gradient sensitivity:** Over 1950–2019, CMIP6 DAMIP `hist-GHG` weakens the equatorial west-minus-east SST gradient ($\Delta \text{Grad}_{W-E} = -0.059^\circ\text{C}$, 95% CI $[-0.106, -0.003]$) while `hist-aer` strengthens it ($+0.042^\circ\text{C}$, $[-0.020, +0.109]$), producing **~71% aerosol cancellation** and a weak negative net `ALL` change ($-0.023^\circ\text{C}$, $[-0.093, +0.058]$; `ALL - NAT` $= -0.027^\circ\text{C}$, 95% model-bootstrap CI $[-0.094, +0.039]$) that sits near the lower tail of the observed strengthening ($+0.219^\circ\text{C}$ 4-dataset mean; $p_{\text{obs}} = 0.063$ for $\text{Grad}_{W-E}$, $p_{\text{obs}} = 0.033$ for $\text{Grad}_{\text{Gan}}$). Across $N = 445$ realizations (exact fixed-effects $\text{df} = N - G - 1 = 401$ over $G=43$ model$\times$experiment groups), CMIP6 exhibits a **robust positive within-ensemble coupled sensitivity** $\beta_{W-E} = \partial \Delta f_{\text{CP}} / \partial \Delta \text{Grad}_{W-E} = +0.506\text{ to }+0.697\text{ K}^{-1}$ across all 5 definitions (5-definition mean $+0.607 \pm 0.080\text{ K}^{-1}$; FE $p = 1.7\times 10^{-7}\text{ to }3.3\times 10^{-16}$; model-clustered CR1 SEs over $M=13$ models also strongly significant, $p_{\text{cl}} = 1.4\times 10^{-6}\text{ to }2.9\times 10^{-3}$), whereas direct internal AMV coupling is insignificant ($|\beta_{\text{AMV}}| \le 0.12$, all FE $p \ge 0.25$). Under the conditional linear-adjustment assumption $\Delta f_{\text{CP}}^{\text{adj}} = \Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}} + \beta_{W-E}(\Delta G_{\text{obs}} - \Delta G^{\text{ALL}-\text{NAT}})$ (assuming 100% of the observed $+0.219^\circ\text{C}$ gradient strengthening were externally forced and that internal $\beta_{W-E}$ transfers linearly to a forced response), the implied forced shift rises to **$+0.166$** (95% joint bootstrap CI $[+0.065, +0.245]$, **92% $[36\%\text{–}136\%]$** of the $+0.180$ observed 5-definition mean) and reaches **$+0.222\ [+0.127, +0.307]$** (**100% $[57\%\text{–}138\%]$** of observed) on `D2_YehKug_std` (`D1`: $+0.146\ [+0.047, +0.214]$, 50%; `D4`: $+0.173\ [+0.055, +0.261]$, 74%; `D5`: $+0.156\ [+0.062, +0.239]$, 118%). Consequently, **we cannot bound the forced share below ~50–100% if the observed gradient strengthening is externally forced**: resolving the physical cause of the observed zonal SST gradient trend is decisive for attribution.
4. **CMIP6 synthetic audit of the GMSST-regression estimator (Gan et al., 2023):** Applying Gan et al.'s exact local-SST-on-forced-GMSST regression estimator (1871–2017) to **$N = 126$ CMIP6 `historical+ssp245` realizations across 6 large-ensemble models** (taking each model's ensemble mean as its forced signal $\Delta G_{\text{EX}}^{\text{true}}$) shows that the estimator can assign **$64.0\% \pm 4.6\%$ ($r = 0.783, p = 2.7\times 10^{-27}$; leave-one-out ensemble mean $65.8\% \pm 4.4\%$; $60.3\%$ on $\text{Grad}_{W-E}$)** of purely internal multidecadal gradient trends to external forcing in CMIP6 runs. In the top-15% strengthening CMIP6 realizations ($N=19$, mean total $+0.037^\circ\text{C}$, mean true forcing $-0.016^\circ\text{C}$), the estimator yields $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$ in **14/19 (73.7%)** cases, with strict sign-flip false positives in **8/19 (42.1%)** overall and **8/13 (61.5%)** among negative-truth models (**11/16 = 68.8%** in the top-15% of the 4 negative-truth models alone). Crucially, however, **only 1 of the 126 CMIP6 runs** (`CNRM-CM6-1 r1i1p1f2`, $+0.133^\circ\text{C}$) reaches even half ($+0.082^\circ\text{C}$) of the observed 4-dataset mean 1981–2017 gradient change ($+0.164^\circ\text{C}$), and **0 of 126** reach the full observed change. Thus, while the synthetic audit demonstrates that the GMSST regression is vulnerable to internal-trend leakage in CMIP6 runs (and Gan et al.'s $N=20$ gradient–event-count regression pools 4 correlated SST products over the same 5 epochs), it **does not prove** that Gan et al.'s observational estimate is confounded.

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
Using the ESGF ORNL Solr API (`scripts/02_fetch_cmip6_damip.py`), we retrieved **560 realizations across 13 independent CMIP6 models** (`data/cmip6_monthly_indices.csv.gz`, 1,180,854 monthly rows; exact variant IDs, `fx/sftlf` URLs, and HTTPS file URLs recorded in `data/cmip6_manifest.json`). Matching `historical` (1850–2014) runs were spliced with their exact corresponding `ssp245` realizations (2015–2025) to match DAMIP single-forcing (`hist-nat`, `hist-GHG`, `hist-aer`, ending 2020) and extended observations through 2024/25. Every model's native `fx/sftlf` land-fraction mask (`sftlf < 5%`) was verified to match its `Amon/ts` grid (`lat`/`lon` agreement $<10^{-4}\ ^\circ$) and applied to **all 13 of 13 models** (including `BCC-CSM2-MR`, `CNRM-CM6-1`, `FGOALS-g3`, and `MPI-ESM1-2-LR`, whose native `fx/sftlf` files were retrieved from ESGF across experiments; exact ocean-masking vs. model-removal decomposition is quantified in §5).

| CMIP6 Model | `ALL` (1850–2019+) | `hist-nat` | `hist-GHG` | `hist-aer` | `piControl` (yr) | `sftlf` | EOF1 $r_{\text{obs}}$ | EOF2 $r_{\text{obs}}$ | $\sigma_{\text{N34}}$ ($^\circ$C) | Skew(N3) | High Skill |
|---|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|
| **ACCESS-ESM1-5** | 30 | 3 | 3 | 3 | 500 | Yes | 0.856 | 0.602 | 0.73 | $-0.35$ | No |
| **BCC-CSM2-MR** | 1 | 3 | 3 | 3 | 500 | Yes | 0.876 | 0.708 | 0.88 | $-0.41$ | No |
| **CanESM5** (`p2f1`) | 25 | 25 | 25 | 15 | 500 | Yes | 0.863 | 0.708 | 0.61 | $-0.03$ | No |
| **CNRM-CM6-1** (`p1f2`) | 10 | 10 | 10 | 10 | 500 | Yes | 0.910 | 0.886 | 0.92 | $+0.15$ | **Yes** |
| **FGOALS-g3** | 4 | 3 | 3 | 3 | 500 | Yes | 0.929 | 0.705 | 0.99 | $-0.26$ | No |
| **HadGEM3-GC31-LL** (`p1f3`) | 5 | 10 | 5 | 20 | 500 | Yes | 0.946 | 0.920 | 0.88 | $+0.02$ | No |
| **IPSL-CM6A-LR** | 11 | 10 | 10 | 10 | 500 | Yes | 0.871 | 0.788 | 0.86 | $+0.32$ | **Yes** |
| **MIROC6** | 40 | 35 | 17 | 10 | 500 | Yes | 0.908 | 0.776 | 1.01 | $+1.42$ | **Yes** |
| **MRI-ESM2-0** | 5 | 5 | 5 | 5 | 500 | Yes | 0.948 | 0.790 | 1.02 | $+0.24$ | **Yes** |
| **NorESM2-LM** | 3 | 3 | 3 | 3 | 500 | Yes | 0.918 | 0.644 | 1.23 | $+0.44$ | **Yes** |
| *CESM2* (DAMIP ends 2014) | 3 (10 hist) | 3 | 3 | 2 | 500 | Yes | 0.926 | 0.812 | 1.35 | $+0.29$ | **Yes** |
| *GISS-E2-1-G* (`p1f2`, ends 2014) | 17 (10 to 2025, 7 to 2019; +8 hist) | 5 | 20 | 20 | 500 | Yes | 0.934 | 0.834 | 0.89 | $+0.11$ | No |
| *MPI-ESM1-2-LR* (SMILE) | 25 | 0 | 0 | 0 | 500 | Yes | 0.918 | 0.878 | 0.77 | $+0.40$ | **Yes** |
| **Strictly Matched 10-Model DAMIP** | **134** | **107** | **84** | **82** | **5,000** | **10/10** | — | — | — | — | 5/10 |

*Direct `Amon/ts` vs native ocean `Omon/tos` validation across 6 models—the 3 original models plus all 3 newly ocean-masked DAMIP models (`scripts/03_validate_ts_vs_tos.py` -> `data/ts_vs_tos_validation.json`):*
- **CanESM5** (`hist-nat r10i1p2f1`, $N=2052$ mo): $r(\text{N3}) = 0.99903$, $r(\text{N4}) = 0.99954$, $r(\text{trop}) = 0.99067$, $\text{RMSE} = 0.043/0.030/0.035^\circ\text{C}$, **DJF CP/EP agreement = 100.0%** ($N=38$).
- **MIROC6** (`hist-nat r11i1p1f1`, $N=1200$ mo): $r(\text{N3}) = 0.99960$, $r(\text{N4}) = 0.99954$, $r(\text{trop}) = 0.99731$, $\text{RMSE} = 0.033/0.035/0.027^\circ\text{C}$, **DJF CP/EP agreement = 100.0%** ($N=26$).
- **GISS-E2-1-G** (`hist-nat r1i1p1f2`, $N=612$ mo): $r(\text{N3}) = 0.99999$, $r(\text{N4}) = 0.99993$, $r(\text{trop}) = 0.99928$, $\text{RMSE} = 0.015/0.013/0.011^\circ\text{C}$, **DJF CP/EP agreement = 100.0%** ($N=18$).
- **BCC-CSM2-MR** (`hist-nat r1i1p1f1`, $N=2052$ mo): $r(\text{N3}) = 0.99967$, $r(\text{N4}) = 0.99970$, $r(\text{trop}) = 0.99711$, $\text{RMSE} = 0.054/0.037/0.025^\circ\text{C}$, **DJF CP/EP agreement = 100.0%** ($N=69$).
- **CNRM-CM6-1** (`hist-nat r10i1p1f2`, $N=2052$ mo): $r(\text{N3}) = 0.99953$, $r(\text{N4}) = 0.99950$, $r(\text{trop}) = 0.99123$, $\text{RMSE} = 0.063/0.053/0.051^\circ\text{C}$, **DJF CP/EP agreement = 100.0%** ($N=67$).
- **FGOALS-g3** (`hist-nat r1i1p1f1`, $N=600$ mo): $r(\text{N3}) = 0.99928$, $r(\text{N4}) = 0.99942$, $r(\text{trop}) = 0.99755$, $\text{RMSE} = 0.063/0.039/0.019^\circ\text{C}$, **DJF CP/EP agreement = 100.0%** ($N=18$).

### 1.3 Five Consistent CP/EP Definitions and Five Anomaly Treatments
Boreal winter anomalies are computed for complete 3-month DJF averages (Dec $y$, Jan $y+1$, Feb $y+1$, indexed by year $y$; NDJ also verified). All 5 definitions are applied identically to observations and CMIP6 models:
- **D1 (`YehKug_05C`):** El Niño if $\max(N_3, N_4) \ge 0.5^\circ\text{C}$; CP if $N_4 > N_3$, else EP.
- **D2 (`YehKug_std`):** Variance-normalized $N_3^* = N_3/\sigma_3$, $N_4^* = N_4/\sigma_4$; El Niño if $\max(N_3^*, N_4^*) \ge 0.75$; CP if $N_4^* > N_3^*$, else EP.
- **D3 (`Takahashi_EC`):** Rotated EOF1/EOF2 on the equatorial Pacific (`10°S–10°N, 120°E–80°W`, area-weighted $\sqrt{\cos\phi}$, sign-fixed so $\text{EOF1} > 0$ in Niño3.4 and $\text{EOF2}(\text{CP}) > \text{EOF2}(\text{EP})$, giving $E = (\text{PC}_1 - \text{PC}_2)/\sqrt{2}$, $C = (\text{PC}_1 + \text{PC}_2)/\sqrt{2}$; ERSSTv5 variance explained: $67.6\%, 12.3\%$); El Niño if $\max(E^*, C^*) \ge 0.75$; CP if $C^* > E^*$. For CMIP6 Relative SST, uniform tropical-mean SST is subtracted via the exact linear-algebra projection $\text{PC}_k(\mathbf{1}) = \sum w_i^2 p_{k,i} / \sum w_i^2 p_{k,i}^2$ from `cmip6_eofs.npz`.
- **D4 (`RenJin_NWP_NCT`):** Nonlinear cold-tongue/warm-pool transform $N_{\text{CT}} = N_3 - \alpha N_4$, $N_{\text{WP}} = N_4 - \alpha N_3$ with $\alpha = 0.4\,\mathbf{1}[N_3 N_4 > 0]$; standardized El Niño if $\max(N_{\text{CT}}^*, N_{\text{WP}}^*) \ge 0.75$; CP if $N_{\text{WP}}^* > N_{\text{CT}}^*$.
- **D5 (`Ashok_EMI`):** $\text{EMI} = T_A - 0.5 T_B - 0.5 T_C$ ($A$: $10^\circ\text{S–}10^\circ\text{N}, 165^\circ\text{E–}140^\circ\text{W}$; $B$: $15^\circ\text{S–}5^\circ\text{N}, 110^\circ\text{W–}70^\circ\text{W}$; $C$: $10^\circ\text{S–}20^\circ\text{N}, 125^\circ\text{E–}145^\circ\text{E}$); standardized El Niño if $\max(\text{EMI}^*, N_3^*) \ge 0.75$; CP if $\text{EMI}^* > N_3^*$.

Five anomaly treatments separate forced spatial-pattern changes from uniform mean-warming drift:
1. **`rel_sst` (Relative SST):** Subtract instantaneous $20^\circ\text{S–}20^\circ\text{N}$ ocean-only tropical-mean SST monthly, then remove window mean (zero parametric trend assumption).
2. **`lin_detrend`:** Remove linear least-squares trend over the analysis window separately for each index.
3. **`quad_detrend`:** Remove quadratic polynomial trend separately for each index.
4. **`run30_clim`:** Remove centered 30-year moving climatology (NOAA CPC operational style).
5. **`raw_1951_1980`:** Fixed 1951–1980 baseline with no detrending (isolates uniform warming baseline drift).

### 1.4 Canonical Event Validation & `piControl` Zero-Shift Null
- **Canonical observed events (ERSSTv5, `rel_sst`, DJF):** All 5 definitions unanimously classify `1982/83`, `1997/98`, `2015/16`, `2023/24` as **EP** (5/5) and `1994/95`, `2002/03`, `2004/05`, `2009/10` as **CP** (5/5); `2018/19` is CP in D1/D2/D4 and borderline Neutral in D3/D5.
- **`piControl` zero-shift null ($N=91$ non-overlapping 70-yr segments = 35 yr vs 35 yr across 13 ocean-masked models):** All 5 definitions pass with means within $<0.85\text{ SE}$ of zero:
  - `D1`: $+0.0051 \pm 0.0202$ ($\sigma_{\text{int}} = 0.192$, $[p_5, p_{95}] = [-0.260, +0.314]$)
  - `D2`: $+0.0192 \pm 0.0237$ ($\sigma_{\text{int}} = 0.226$, $[p_5, p_{95}] = [-0.382, +0.386]$)
  - `D3`: $+0.0068 \pm 0.0204$ ($\sigma_{\text{int}} = 0.194$, $[p_5, p_{95}] = [-0.318, +0.332]$)
  - `D4`: $+0.0060 \pm 0.0209$ ($\sigma_{\text{int}} = 0.199$, $[p_5, p_{95}] = [-0.336, +0.317]$)
  - `D5`: $+0.0131 \pm 0.0215$ ($\sigma_{\text{int}} = 0.205$, $[p_5, p_{95}] = [-0.314, +0.354]$)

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

![Direct CMIP6 DAMIP attribution across ALL, hist-nat, ALL-NAT, hist-GHG, and hist-aer](figures/fig2_damip_attribution.png)

### Table 2: Strictly Matched 10-Model Ocean-Masked CMIP6 DAMIP Attribution (`1985–2019` vs `1950–1984`, Equal-Model Weighted)
*(Ensemble sizes: `ALL` $N=134$, `hist-nat` $N=107$, `hist-GHG` $N=84$, `hist-aer` $N=82$ across the exact same 10 ocean-masked models. Paired `ALL - NAT` 95% CIs are model-cluster bootstrap intervals resampling the 10 per-model contrasts $d_m = \bar{y}_{m,\text{ALL}} - \bar{y}_{m,\text{NAT}}$ with $B = 10{,}000$ draws, which capture total between-model + finite-ensemble variance without double-counting within-model variance; Student-$t_9$ and fixed-model within-model member bootstrap CIs are reported below and in `data/results_summary.json`. `HS` = 5 high-ENSO-skill DAMIP models: CNRM-CM6-1, IPSL-CM6A-LR, MIROC6, MRI-ESM2-0, NorESM2-LM.)*

| Mode & Defn | Obs (4-ds) | `ALL` | `hist-nat` | `hist-GHG` | `hist-aer` | **`ALL - NAT` [95% model-boot CI]** | Forced Share of Obs [95% CI] | `HS` (`ALL-NAT`) | SNR | $p_{\text{NAT}}^{\text{emp}}$ | $\text{PR}_{\text{gauss}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`rel_sst` — D1** | $+0.293$ | $+0.014$ | $-0.007$ | $+0.041$ | $+0.023$ | **$+0.021\ [-0.049, +0.098]$** | $+7\%\ [-17\%, +33\%]$ | $-0.001$ | $+0.12$ | $0.026$ | $1.60$ |
| **`rel_sst` — D2** | $+0.222$ | $+0.035$ | $-0.051$ | $+0.050$ | $+0.025$ | **$+0.086\ [-0.011, +0.183]$** | $+39\%\ [-5\%, +83\%]$ | $+0.041$ | $+0.40$ | $0.116$ | $1.62$ |
| **`rel_sst` — D3** | $+0.021$ | $-0.033$ | $+0.003$ | $-0.004$ | $+0.059$ | **$-0.037\ [-0.138, +0.069]$** | — *(obs $\approx 0$)* | $-0.025$ | $-0.24$ | $0.490$ | $0.76$ |
| **`rel_sst` — D4** | $+0.233$ | $+0.007$ | $-0.004$ | $+0.052$ | $+0.022$ | **$+0.012\ [-0.088, +0.116]$** | $+5\%\ [-38\%, +50\%]$ | $+0.010$ | $+0.06$ | $0.105$ | $1.04$ |
| **`rel_sst` — D5** | $+0.132$ | $-0.002$ | $-0.003$ | $+0.029$ | $+0.081$ | **$+0.001\ [-0.092, +0.093]$** | $+1\%\ [-69\%, +70\%]$ | $-0.018$ | $+0.00$ | $0.338$ | $0.84$ |
| **`rel_sst` 5-Def Mean** | **$+0.180$** | **$+0.004$** | **$-0.012$** | **$+0.034$** | **$+0.042$** | **$+0.017\ [-0.066, +0.104]$** | **$+9\%\ [-36\%, +58\%]$** | **$+0.002$** | — | — | — |
| `lin_detrend` — D1 | $+0.258$ | $+0.038$ | $-0.003$ | $+0.064$ | $+0.044$ | $+0.042\ [-0.007, +0.086]$ | $+16\%\ [-3\%, +34\%]$ | $+0.018$ | $+0.28$ | $0.057$ | $2.07$ |
| `lin_detrend` — D2 | $+0.230$ | $+0.087$ | $-0.031$ | $+0.081$ | $+0.034$ | $+0.118\ [+0.038, +0.190]$ | $+52\%\ [+16\%, +83\%]$ | $+0.129$ | $+0.67$ | $0.087$ | $2.52$ |
| `lin_detrend` — D3 | $+0.101$ | $+0.037$ | $-0.011$ | $+0.049$ | $+0.047$ | $+0.048\ [-0.012, +0.109]$ | $+48\%\ [-12\%, +107\%]$ | $+0.019$ | $+0.34$ | $0.190$ | $1.47$ |
| `lin_detrend` — D4 | $+0.249$ | $+0.063$ | $-0.005$ | $+0.080$ | $+0.039$ | $+0.068\ [+0.035, +0.103]$ | $+27\%\ [+14\%, +42\%]$ | $+0.054$ | $+0.37$ | $0.085$ | $1.31$ |
| `lin_detrend` — D5 | $+0.185$ | $+0.012$ | $+0.026$ | $+0.063$ | $+0.044$ | $-0.014\ [-0.093, +0.062]$ | $-8\%\ [-50\%, +34\%]$ | $-0.073$ | $-0.08$ | $0.232$ | $0.69$ |
| `lin_detrend` 5-Def Mean | $+0.205$ | $+0.047$ | $-0.005$ | $+0.067$ | $+0.041$ | $+0.052\ [+0.009, +0.098]$ | $+26\%\ [+4\%, +48\%]$ | $+0.030$ | — | — | — |
| `quad_detrend` 5-Def Mean | $+0.209$ | $+0.043$ | $-0.014$ | $+0.072$ | $+0.047$ | $+0.058\ [+0.013, +0.104]$ | $+28\%\ [+6\%, +50\%]$ | $+0.046$ | — | — | — |
| `run30_clim` 5-Def Mean | $+0.245$ | $+0.048$ | $-0.014$ | $+0.069$ | $+0.035$ | $+0.061\ [+0.011, +0.115]$ | $+25\%\ [+4\%, +47\%]$ | $+0.068$ | — | — | — |
| `raw_1951_1980` — D2 | $+0.348$ | $+0.132$ | $-0.030$ | $+0.142$ | $-0.002$ | $+0.162\ [+0.066, +0.267]$ | $+47\%\ [+19\%, +77\%]$ | $+0.128$ | $+0.83$ | $0.050$ | $3.05$ |
| `raw_1951_1980` — D5 | $-0.220$ | $-0.188$ | $+0.023$ | $-0.268$ | $+0.178$ | $-0.211\ [-0.318, -0.101]$ | *(baseline artifact)* | $-0.199$ | $-1.11$ | $0.832$ | $0.66$ |

*Alternative uncertainty intervals and exact paired permutation checks for the 5-definition mean `ALL - NAT` (10 matched DAMIP models):*
- **`rel_sst` (`+0.017`):** model-cluster bootstrap $[-0.066, +0.104]$ ($-36\%$ to $+58\%$ of obs); exact Student-$t_9$ $[-0.089, +0.122]$ ($-49\%$ to $+68\%$); fixed-model member bootstrap $[-0.035, +0.070]$; two-stage hierarchical bootstrap $[-0.091, +0.133]$; exact $2^{10} = 1{,}024$ paired sign-flip permutation two-sided $p = 0.725$.
- **`lin_detrend` (`+0.052`):** model-cluster bootstrap $[+0.009, +0.098]$ ($+4\%$ to $+48\%$ of obs); Student-$t_9$ $[-0.002, +0.107]$ ($-1\%$ to $+52\%$); fixed-model member bootstrap $[+0.015, +0.090]$; two-stage hierarchical $[-0.016, +0.120]$; exact paired permutation two-sided $p = 0.061$.
- **`quad_detrend` (`+0.058`):** model-cluster bootstrap $[+0.013, +0.104]$ ($+6\%$ to $+50\%$); Student-$t_9$ $[+0.002, +0.113]$ ($+1\%$ to $+54\%$); fixed-model $[+0.017, +0.099]$; exact paired permutation two-sided $p = 0.041$.
- **`run30_clim` (`+0.061`):** model-cluster bootstrap $[+0.011, +0.115]$ ($+4\%$ to $+47\%$); Student-$t_9$ $[-0.003, +0.125]$ ($-1\%$ to $+51\%$); fixed-model $[+0.023, +0.099]$; exact paired permutation two-sided $p = 0.055$.

**Key DAMIP attribution findings and physical mechanism of the `rel_sst` vs box-detrended gap:**
1. **Why box-wise detrending yields a larger forced signal ($+0.052\text{ to }+0.061$) than Relative SST ($+0.017$):** In CMIP6 `ALL` and `hist-GHG`, the equatorial eastern Pacific warms slightly faster than the western/central Pacific ($\Delta \text{Grad}_{W-E} = -0.023^\circ\text{C}$ in `ALL`, $-0.059^\circ\text{C}$ in `hist-GHG`). Under `rel_sst` (which removes only the spatially uniform $20^\circ\text{S–}20^\circ\text{N}$ ocean mean), that differential eastern warming remains inside `rel-N3`, offsetting the modest dynamical CP shift and leaving net `ALL` $\Delta f_{\text{CP}} \approx 0$ (`+0.004` across 10 DAMIP models; `+0.001` across $N=168$ realizations from all 13 models over `1980–2024 vs 1950–1979`). Separately detrending Niño3 and Niño4 (`lin_detrend`, `quad_detrend`, `run30_clim`) removes the differential eastern warming trend and exposes a modest forced CP shift of $+0.04\text{–}+0.09$ (`ALL`) / $+0.04\text{–}+0.12$ (`ALL - NAT`) on D1/D2/D4 (~25%–28% of the 5-definition observed shift, with 95% model-bootstrap uncertainty spanning ~4%–50%, and $\text{SNR} \le 0.67$).
2. **Robustness across 12 DAMIP models (1950–2013), 120-year window (1900–2019), 13-model SMILEs (1950–2024), and weighting:**
   - **12-model 1950–1981 vs 1982–2013 check** (adding `CESM2` and `GISS-E2-1-G`): `rel_sst` `ALL - NAT` = $+0.045, +0.089, -0.029, +0.050, +0.016$ (5-def mean $+0.034$, 95% model-boot CI $[-0.028, +0.096]$); `lin_detrend` 5-def mean = $+0.082\ [+0.025, +0.135]$.
   - **Long epoch (`1980–2019` vs `1900–1979`):** `rel_sst` `ALL - NAT` 5-def mean = $+0.028\ [-0.031, +0.089]$ (vs Obs $+0.170$); `lin_detrend` = $+0.057\ [+0.010, +0.108]$ (vs Obs $+0.171$); `quad_detrend` = $+0.057\ [+0.014, +0.097]$ (vs Obs $+0.184$).
   - **Member-weighted vs equal-model-weighted (`damip_35v35`, `rel_sst`):** Member-weighted `ALL` means are slightly negative ($-0.009, -0.010, -0.051, -0.030, -0.037$), confirming the near-zero `rel_sst` forced shift is not driven by small-ensemble models.
   - **High-ENSO-skill subset (`HS`, 5 DAMIP models including newly ocean-masked `CNRM-CM6-1`):** `rel_sst` 5-def mean `ALL - NAT` $= +0.002$; `lin_detrend` $= +0.030$.
3. **Sub-additivity of `hist-GHG` and `hist-aer`:** Under `rel_sst`, `hist-GHG` ($+0.034$) and `hist-aer` ($+0.042$) both show weak positive shifts in $f_{\text{CP}}$ (with `hist-aer` strongest on D3 $+0.059$ and D5 $+0.081$ consistent with aerosol-driven zonal-gradient strengthening), yet `ALL` ($+0.004$) is smaller than their linear sum (`additivity residual` $-0.056$ to $-0.116$), reflecting nonlinear interactions between GHG stratification warming and aerosol cooling on equatorial Pacific mean state and convective thresholds.

---

## 4. Resolving the Equatorial Zonal-Gradient Paradox & Synthetic Audit of Gan et al. (2023)

![Zonal SST gradient paradox, within-ensemble coupling, and Gan et al. (2023) CMIP6 synthetic audit](figures/fig3_gradient_paradox_and_gan_audit.png)

### 4.1 Equatorial Zonal SST Gradient Discrepancy and GHG–Aerosol Cancellation
For the standard west-minus-east equatorial Pacific zonal SST gradient ($\text{Grad}_{W-E}$: $5^\circ\text{S–}5^\circ\text{N}$, $120^\circ\text{E–}170^\circ\text{E}$ minus $170^\circ\text{W–}80^\circ\text{W}$, DJF `1985–2019` minus `1950–1984`):
- **Observations (4-dataset mean):** **$+0.219^\circ\text{C}$** (ERSSTv5 $+0.187^\circ\text{C}$, COBE2 $+0.197^\circ\text{C}$, KaplanV2 $+0.230^\circ\text{C}$, HadISST1 $+0.264^\circ\text{C}$); Gan et al. gradient (`135–165°E` minus `175–145°W`): **$+0.263^\circ\text{C}$**.
- **CMIP6 DAMIP (10 matched ocean-masked models, equal-model weighted):**
  - `hist-GHG`: **$-0.059^\circ\text{C}$** (95% CI $[-0.106, -0.003]$) — El Niño-like weakening
  - `hist-aer`: **$+0.042^\circ\text{C}$** (95% CI $[-0.020, +0.109]$) — La Niña-like strengthening (**canceling ~71% of GHG weakening**)
  - `hist-nat`: **$+0.004^\circ\text{C}$** (95% CI $[-0.046, +0.063]$)
  - `ALL` (`historical+ssp245`): **$-0.023^\circ\text{C}$** (95% CI $[-0.093, +0.058]$; exceedance of obs $p_{\text{obs}} = 0.063$ for $\text{Grad}_{W-E}$, $p_{\text{obs}} = 0.033$ for $\text{Grad}_{\text{Gan}}$)
  - **Paired `ALL - NAT` forced gradient change:** **$-0.027^\circ\text{C}$** (95% model-bootstrap CI $[-0.094, +0.039]$), giving an observed-minus-model forced gradient discrepancy of $\Delta G_{\text{obs}} - \Delta G^{\text{ALL}-\text{NAT}} = +0.219 - (-0.027) = \mathbf{+0.247^\circ\text{C}}$.

### 4.2 Within-Ensemble Coupled Dynamical Sensitivity ($\beta_{W-E}$) and Conditional Linear Gradient Adjustment
Demeaning $\Delta f_{\text{CP}}$ and $\Delta \text{Grad}_{W-E}$ within each `(model, experiment)` group across all $N = 445$ realizations ($G = 43$ groups, exact FE $\text{df} = N - G - 1 = 401$, plus model-clustered CR1 SEs over $M = 13$ models) isolates the coupled within-ensemble sensitivity $\beta_{W-E} = \partial \Delta f_{\text{CP}} / \partial \Delta \text{Grad}_{W-E}$.

To quantify the impact of the model–observation gradient discrepancy if 100% of the observed $+0.219^\circ\text{C}$ gradient strengthening were externally forced (an unmodeled ocean dynamical thermostat), we apply the complete linear adjustment model:
$$\Delta f_{\text{CP}}^{\text{adj}} = \Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}} + \beta_{W-E}\left(\Delta G_{\text{obs}} - \Delta G^{\text{ALL}-\text{NAT}}\right),$$
propagating joint uncertainty across the 10-model paired $(\Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}}, \Delta G^{\text{ALL}-\text{NAT}})$ contrasts and the 13-model cluster bootstrap of $\beta_{W-E}$ ($B = 10{,}000$; incorporating observational spread across the 4 SST products widens the 95% CIs by $\le 0.004$). Note that the naive product $\beta_{W-E}\Delta G_{\text{obs}}$ ($+0.111\text{ to }+0.153$) is **not** an upper bound because it omits $\Delta f_{\text{CP}}^{\text{ALL}-\text{NAT}}$, the models' own negative $\Delta G^{\text{ALL}-\text{NAT}} = -0.027^\circ\text{C}$, and parameter/ensemble uncertainty.

### Table 3: Within-Ensemble Coupling ($\beta_{W-E}$) and Conditional Linear Gradient Adjustment (`rel_sst`, $N=445$)
| Definition (`rel_sst`) | $\beta_{W-E} \pm \text{SE}_{\text{FE}}$ ($\text{K}^{-1}$) | $\text{SE}_{\text{cl}}$ ($p_{\text{cl}}$) | $\beta_{\text{AMV}}$ ($p_{\text{FE}}$) | `ALL-NAT` | $\beta_{W-E}(\Delta G_{\text{obs}}-\Delta G^{\text{ALL}-\text{NAT}})$ | **Linear-Adjusted $\Delta f_{\text{CP}}^{\text{adj}}$ [95% CI]** | Share of Obs [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| **D1 Yeh/Kug ($0.5^\circ$C)** | $+0.506 \pm 0.092$ | $0.115$ ($8.4\times 10^{-4}$) | $-0.069$ ($0.45$) | $+0.021$ | $+0.125$ | **$+0.146\ [+0.047, +0.214]$** | **50%** $[16\%, 73\%]$ |
| **D2 Yeh/Kug (std)** | $+0.551 \pm 0.104$ | $0.063$ ($1.4\times 10^{-6}$) | $-0.119$ ($0.25$) | $+0.086$ | $+0.136$ | **$+0.222\ [+0.127, +0.307]$** | **100%** $[57\%, 138\%]$ |
| **D3 Takahashi (E/C)** | $+0.697 \pm 0.082$ | $0.187$ ($2.9\times 10^{-3}$) | $-0.004$ ($0.96$) | $-0.037$ | $+0.172$ | **$+0.135\ [-0.019, +0.242]$** | *(obs $+0.021$)* |
| **D4 Ren & Jin** | $+0.653 \pm 0.095$ | $0.101$ ($3.0\times 10^{-5}$) | $-0.087$ ($0.37$) | $+0.012$ | $+0.161$ | **$+0.173\ [+0.055, +0.261]$** | **74%** $[24\%, 112\%]$ |
| **D5 Ashok (EMI)** | $+0.628 \pm 0.094$ | $0.086$ ($9.2\times 10^{-6}$) | $-0.016$ ($0.86$) | $+0.001$ | $+0.155$ | **$+0.156\ [+0.062, +0.239]$** | **118%** $[47\%, 181\%]$ |
| **5-Def Mean** | **$+0.607 \pm 0.080$** | **$0.101$ ($6.2\times 10^{-5}$)** | **$-0.059$ ($0.47$)** | **$+0.017$** | **$+0.150$** | **$+0.166\ [+0.065, +0.245]$** | **92%** $[36\%, 136\%]$ |

*(Top-15% vs bottom-15% $\Delta \text{Grad}_{W-E}$ realizations show large positive CP-fraction contrasts across all 5 definitions: D1 $+0.065$ vs $-0.127$, D2 $+0.066$ vs $-0.141$, D3 $+0.088$ vs $-0.189$, D4 $+0.079$ vs $-0.159$, D5 $+0.080$ vs $-0.147$. Including 4-dataset spread in $\Delta G_{\text{obs}}$ gives a 5-definition mean adjusted CI of $[+0.064, +0.246]$. Cross-regime transferability checks in `data/results_summary.json` confirm consistent positive 5-definition $\beta_{W-E}$ within every experiment separately—`hist-nat` $+0.722\pm 0.142$, `ALL` $+0.502\pm 0.130$, `hist-GHG` $+0.588\pm 0.183$, `hist-aer` $+0.713\pm 0.220$—and comparable or steeper cross-model forced slopes across the 10 DAMIP models: `ALL - NAT` $+0.739\pm 0.380$ [$r=+0.57, p=0.088$, predicting $+0.199$ at $\Delta G_{\text{obs}}=+0.219^\circ\text{C}$] and `AER - GHG` $+1.061\pm 0.349$ [$r=+0.73, p=0.016$].)*

Thus, CMIP6 models **robustly capture the physical link** between a stronger zonal SST gradient and higher CP El Niño fraction across all 5 definitions (FE $p < 2\times 10^{-7}$, model-clustered $p_{\text{cl}} \le 2.9\times 10^{-3}$), while showing **no significant within-ensemble direct AMV coupling** ($p \ge 0.25$). Consequently, attribution bifurcates sharply by the unresolved physical origin of the observed $+0.219^\circ\text{C}$ gradient strengthening:
- **Regime I (CMIP6-faithful forcing; observed gradient strengthening is predominantly internal IPO/PDV):** Direct DAMIP point estimates attribute **~9%** (`rel_sst`, 95% model-bootstrap CI $-36\%$ to $+58\%$) or **~25%–28%** (box-detrended, 95% model-bootstrap CI $+4\%$ to $+50\%$) of the 5-definition observed shift to external forcing, leaving internal variability as the primary driver in the point estimate while allowing forced shares up to ~50%–58% (and up to ~83% on D2) within 10-model uncertainty.
- **Regime II (Unmodeled forced ocean dynamical thermostat; 100% of observed $+0.219^\circ\text{C}$ gradient strengthening is externally forced):** Under the conditional linear sensitivity model (assuming internal $\beta_{W-E}$ applies to a forced thermostat), the adjusted forced shift reaches **$+0.166\ [+0.065, +0.245]$** (**92% $[36\%\text{–}136\%]$** of the 5-definition observed shift; **100% $[57\%\text{–}138\%]$** on D2 and **50%–118%** across D1/D2/D4/D5). This is a conditional linear sensitivity estimate rather than a bound, and demonstrates that a forced thermostat could account for **most or all** of the observed CP shift.

### 4.3 CMIP6 Synthetic Audit of the GMSST-Regression Estimator (Gan et al., 2023)
We implemented Gan et al. (2023)'s exact attribution estimator (their Methods: *Estimates of the forced and internal components*) over `1871–2017` (relative to `1901–2010`): regress annual GMSST onto DAMIP MMM $[1, T_{\text{GHG}}, T_{\text{NAT}}, T_{\text{AER}}] \to \hat{F}(t)$, then regress the annual equatorial zonal SST gradient onto $[1, \hat{F}(t)] \to \widehat{G}_{\text{EX}}^{\text{Gan}}(t)$.
1. **Reproduction on real observations (1871–2017):** Our implementation reproduces Gan et al.'s strongly positive estimated forced gradient over 1981–2017: 4-dataset mean $\Delta G_{\text{tot}} = +0.164^\circ\text{C}$ vs. $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} = +0.184^\circ\text{C}$ (111.9% of total; ERSSTv5 total $+0.099^\circ\text{C}$ / $\widehat{\text{EX}} = +0.118^\circ\text{C}$, HadISST1 $+0.217 / +0.197^\circ\text{C}$, COBE2 $+0.188 / +0.216^\circ\text{C}$, KaplanV2 $+0.153 / +0.204^\circ\text{C}$).
2. **Synthetic test on $N = 126$ CMIP6 `historical+ssp245` realizations (6 ocean-masked models with $M \ge 10$ complete 1871–2017 members: `ACCESS-ESM1-5`, `CNRM-CM6-1`, `CanESM5`, `GISS-E2-1-G`, `IPSL-CM6A-LR`, `MIROC6`):** Taking each model's ensemble mean as its known forced gradient $\Delta G_{\text{EX}}^{\text{true}}$ and $\Delta G_{\text{IV}}^{\text{true}} = \Delta G_{\text{tot}} - \Delta G_{\text{EX}}^{\text{true}}$:
   - **Internal-to-forced leakage slope in CMIP6 runs:** Regressing estimator error $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} - \Delta G_{\text{EX}}^{\text{true}}$ against pure internal anomaly $\Delta G_{\text{IV}}^{\text{true}}$ yields a leakage slope of **$64.0\% \pm 4.6\%$ ($r = 0.783, p = 2.7\times 10^{-27}$)** on $\text{Grad}_{\text{Gan}}$ (**$65.8\% \pm 4.4\%$** using leave-one-out ensemble mean to exclude $1/M$ self-inclusion) and **$60.3\%$ ($r = 0.726$)** on $\text{Grad}_{W-E}$. Strong leakage appears in every individual model (`ACCESS-ESM1-5`: $70.4\%$, `CNRM-CM6-1`: $67.4\%$, `CanESM5`: $74.2\%$, `GISS-E2-1-G`: $48.7\%$, `IPSL-CM6A-LR`: $104.0\%$, `MIROC6`: $61.4\%$). Because $\hat{F}(t)$ rises monotonically over 1871–2017, regressing a single realization's local gradient onto $\hat{F}(t)$ absorbs ~60–66% of any purely internal centennial/multidecadal trend into $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}}$.
   - **Behavior in CMIP6 strengthening tails and amplitude mismatch with observations:** Crucially, **only 1 of the 126 CMIP6 realizations** (`CNRM-CM6-1 r1i1p1f2`, total $+0.133^\circ\text{C}$, $\Delta G_{\text{EX}}^{\text{true}} = +0.007^\circ\text{C}$, $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} = +0.100^\circ\text{C}$) reaches even half ($+0.082^\circ\text{C}$) of the observed 4-dataset mean gradient change ($+0.164^\circ\text{C}$), and **0 of 126** reach the full observed value. Among the top-15% strengthening CMIP6 runs ($N=19$, threshold $+0.015^\circ\text{C}$, mean total only $+0.037^\circ\text{C}$, mean $\Delta G_{\text{EX}}^{\text{true}} = -0.016^\circ\text{C}$, mean $\Delta G_{\text{IV}}^{\text{true}} = +0.054^\circ\text{C}$), the estimator reports $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} = +0.014^\circ\text{C}$ (bias $+0.030^\circ\text{C}$) and yields $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$ in **14/19 (73.7%)** cases: 6 of the 19 cases come from the 2 slightly positive-truth models (`CNRM-CM6-1` $+0.007^\circ\text{C}$, `IPSL-CM6A-LR` $+0.003^\circ\text{C}$, all 6 with $\widehat{\Delta G}_{\text{EX}}^{\text{Gan}} > 0$), while the 4 negative-truth models (`ACCESS-ESM1-5`, `CanESM5`, `GISS-E2-1-G`, `MIROC6`) contribute 13 cases with **8/13 (61.5%)** strict sign-flip false positives (**8/19 = 42.1%** overall; restricted to the top-15% of the 4 negative-truth models alone, **11/16 = 68.8%** are strict false-positive sign flips; overall sign-error rate across all 126 runs is 26.2%).
   - **Interpretation and limit of the audit:** Together with the pooling of 4 correlated SST products across the same 5 epochs ($N=20$, effective $N_{\text{eff}} \le 5$) in Gan et al.'s gradient-to-event-count regression, this audit demonstrates that the GMSST regression **can assign a large share of internal multidecadal trends to external forcing in CMIP6 runs** and therefore cannot cleanly separate collinear forced and internal trends in a single historical realization. By OLS linearity, an actual $\hat{F}(t)$-collinear forced thermostat would be recovered alongside the ~64% internal-trend leakage; because CMIP6 models rarely approach the observed gradient strengthening (only 1/126 reaches half of observed) and could miss a real forced thermostat, this test **does not prove** that Gan et al.'s observational estimate is confounded—it establishes non-identifiability and leakage risk rather than proof of confounding in nature.

---

## 5. Convergence, Jackknife Stability, Ocean-Masking Decomposition, and Caveats

![Ensemble-size convergence and leave-one-model-out jackknife stability](figures/fig4_convergence_and_jackknife.png)

### Table 4: Ocean-Masking vs. Model-Removal Decomposition (`1985–2019` vs `1950–1984`, `ALL - NAT`)
To separate the effect of ocean-masking `BCC-CSM2-MR`, `CNRM-CM6-1`, and `FGOALS-g3` (`fx/sftlf < 5%`) from the effect of dropping those three models entirely, we compare: (A) the 10-model DAMIP ensemble with those 3 models unmasked (reproduced offline from `data/cmip6_unmasked_3damip.csv.gz`), (B) our primary 10-model ensemble with all 10 models ocean-masked, and (C) the 7-model subset excluding those 3 models.

| Mode & Metric | (A) 10-Model (3 unmasked) | (B) 10-Model (all 10 masked) | (C) 7-Model Subset | **Pure Masking Effect `(B - A)`** | **Model-Removal Effect `(C - B)`** |
|---|---:|---:|---:|---:|---:|
| **`rel_sst` — D1** | $+0.014$ | $+0.021$ | $+0.065$ | $+0.007$ | $+0.044$ |
| **`rel_sst` — D2** | $+0.073$ | $+0.086$ | $+0.119$ | $+0.013$ | $+0.033$ |
| **`rel_sst` — D3** | $-0.038$ | $-0.037$ | $+0.005$ | $+0.001$ | $+0.042$ |
| **`rel_sst` — D4** | $+0.016$ | $+0.012$ | $+0.064$ | $-0.004$ | $+0.052$ |
| **`rel_sst` — D5** | $-0.021$ | $+0.001$ | $+0.049$ | $+0.022$ | $+0.048$ |
| **`rel_sst` 5-Def Mean** | **$+0.009$** | **$+0.017$** | **$+0.060$** | **$+0.008$ (15%)** | **$+0.044$ (85%)** |
| `lin_detrend` 5-Def Mean | $+0.048$ | $+0.052$ | $+0.079$ | $+0.004$ (13%) | $+0.027$ (87%) |

*Per-model check on the 3 newly ocean-masked DAMIP models:* Removing tropical land reduces `ALL` tropical-mean (`20°S–20°N`) warming (`1985–2019` minus `1950–1984`) by $-0.027^\circ\text{C}$ in `BCC-CSM2-MR` ($+0.320 \to +0.293^\circ\text{C}$), $-0.036^\circ\text{C}$ in `CNRM-CM6-1` ($+0.362 \to +0.326^\circ\text{C}$), and $-0.053^\circ\text{C}$ in `FGOALS-g3` ($+0.476 \to +0.423^\circ\text{C}$), shifting their individual 5-definition `rel_sst` `ALL - NAT` means slightly upward (`BCC-CSM2-MR`: $+0.020 \to +0.062$; `CNRM-CM6-1`: $-0.210 \to -0.184$; `FGOALS-g3`: $-0.145 \to -0.135$). Crucially, **85% of the jump from $+0.009$ to $+0.060$ (`+0.044` vs `+0.008`) arises from removing `CNRM-CM6-1` and `FGOALS-g3`—not from ocean-masking**; even for coastal-sensitive `D5_Ashok_EMI`, ocean-masking contributes $+0.022$ while model removal contributes $+0.048$.

### Convergence, Jackknife, and Threshold Sensitivity (`rel_sst`, `damip_35v35`)
- **Ensemble-size convergence (`D2_YehKug_std`, 500 bootstrap draws at $N/4 \to N/2 \to 3N/4 \to N$):**
  - `MultiModel_DAMIP` (10 masked models): $+0.0847 \pm 0.0714 \to +0.0820 \pm 0.0498 \to +0.0838 \pm 0.0421 \to +0.0834 \pm 0.0357$ (exact $N^{-1/2}$ Monte Carlo SD decay: $0.0714/2 = 0.0357$).
  - `CanESM5`: $+0.0079 \pm 0.1385 \to +0.0042 \pm 0.0947 \to +0.0077 \pm 0.0807 \to +0.0085 \pm 0.0700$.
  - `MIROC6`: $-0.0576 \pm 0.0955 \to -0.0554 \pm 0.0751 \to -0.0580 \pm 0.0586 \to -0.0506 \pm 0.0485$.
- **Leave-one-model-out jackknife (`D2_YehKug_std`, all 10 ocean-masked DAMIP models):** Dropping each model in turn keeps `ALL - NAT` in **$[+0.0591, +0.1112]$** (jackknife $\text{SE} = 0.0522$; dropping `NorESM2-LM` gives $+0.0591$, dropping `CNRM-CM6-1` gives $+0.1112$, dropping `BCC-CSM2-MR` gives $+0.0684$, dropping `FGOALS-g3` gives $+0.1033$).
- **Event threshold sensitivity (`rel_sst`, `damip_35v35`):**
  - `D1` ($0.4 / 0.5 / 0.6^\circ\text{C}$): Obs $+0.266 / +0.293 / +0.250$ vs DAMIP `ALL - NAT` $+0.030 / +0.021 / +0.016$.
  - `D2` ($0.5 / 0.75 / 1.0\sigma$): Obs $+0.327 / +0.222 / +0.175$ vs DAMIP `ALL - NAT` $+0.022 / +0.086 / +0.155$ (the $1.0\sigma$ tail has fewer events per 35-yr window, increasing sampling variance).
  - `D3` ($0.5 / 0.75 / 1.0\sigma$): Obs $+0.002 / +0.021 / -0.015$ vs DAMIP `ALL - NAT` $-0.032 / -0.037 / +0.021$.

### Scope and Explicit Caveats
1. **CMIP6 mean-state zonal SST gradient bias (primary physical caveat):** Because CMIP6 models systematically fail to reproduce the sign and magnitude of the observed 1950–2019 equatorial Pacific zonal SST gradient strengthening (`ALL - NAT` $= -0.027^\circ\text{C}$ vs observed $+0.219^\circ\text{C}$, $p_{\text{obs}} = 0.03\text{–}0.06$), unconditioned DAMIP attribution applies only to CMIP6's forced mean-state response. Our conditional linear adjustment (§4.2) shows that if the observed gradient strengthening were externally forced and coupled linearly via $\beta_{W-E}$, external forcing could explain most or all of the observed CP shift (5-definition mean $+0.166\ [+0.065, +0.245]$, 92% of observed; D2 $+0.222\ [+0.127, +0.307]$, 100%); whether internal $\beta_{W-E}$ transfers accurately to a forced mean-state shift also remains an untested model assumption.
2. **Surface temperature proxy (`Amon/ts`) with complete native ocean masking:** All 13 CMIP6 models are now ocean-masked with their exact native `fx/sftlf < 5%` land-fraction masks, and direct comparison against native ocean `Omon/tos` confirms $r(\text{N3, N4}) \ge 0.9990$, $r(\text{trop\_sst}) \ge 0.9907$, and 100.0% DJF CP/EP agreement across all 6 tested models (including all 3 newly ocean-masked DAMIP models `BCC-CSM2-MR`, `CNRM-CM6-1`, and `FGOALS-g3`).
3. **Finite historical sample & 10-model DAMIP ensemble uncertainty:** Only 10 CMIP6 models provided full matched 1850–2020 coverage across all four DAMIP experiments (`ALL`, `NAT`, `GHG`, `AER`), yielding wide model-cluster uncertainty on `ALL - NAT` (e.g., $[-0.066, +0.104]$ on the `rel_sst` 5-definition mean). Adding `CESM2` and `GISS-E2-1-G` (12 models through 2013) and `MPI-ESM1-2-LR` (13 models for `ALL` through 2024) yields consistent point estimates and similarly wide uncertainty intervals.

---

## 6. Exact Offline Reproduction Command

All raw global NetCDF files were cropped on the fly and deleted; the complete extracted monthly observational and CMIP6 indices reside in `data/` (`obs_monthly_indices.csv`, `obs_trop_pac_sst.npz`, `cmip6_monthly_indices.csv.gz`, `cmip6_eofs.npz`, `cmip6_manifest.json`, `cmip6_unmasked_3damip.csv.gz`, `cmip6_unmasked_3damip_eofs.npz`, and `ts_vs_tos_validation.json`). Any verifier can reproduce all JSON summaries, paired bootstrap CIs, Table 4 masking-vs-removal diagnostics, linear gradient adjustments, synthetic Gan et al. audit, and Figures 1–4 completely offline in **~90 seconds on 1 CPU core** from the submission root directory:

```bash
OMP_NUM_THREADS=1 python3 scripts/04_run_attribution_analysis.py
```

Three extracted data archives exceed 5 MB:
- `data/cmip6_monthly_indices.csv.gz` (99.2 MB, SHA-256 `8ef5a03772406a98af2af79a1dcbd5dadb85ad5419aea42ab4d3c891f90051d0`)
- `data/obs_trop_pac_sst.npz` (43.8 MB, SHA-256 `7f8dd1907b269609a6585423a2b52c647262d376932e2e9fc3ae71e0fddeb26e`)
- `data/cmip6_unmasked_3damip.csv.gz` (13.1 MB, SHA-256 `620052dd7a9a99018efa20b229effc4ddd6b4f4f51c1895a2a79c68384c8a4f4`)

If checking out from a repository mirror where files larger than 5 MB are hosted in the companion data release rather than stored directly in `data/`, run `sh data-files/fetch_data.sh` from the submission root first (checksums and release links are listed in `data-files/README.md`) to download and SHA-256-verify all three files into `data/`, then run the offline command above. With all three files in `data/`, `scripts/04_run_attribution_analysis.py` reproduces `data/results_summary.json` (SHA-256 `d6222746515a5792ffc7bce82413d1366ed49a1c78d86bba2a4b3b76c0a1fee7`) and Figures 1–4 bitwise.

Full data-fetch scripts (`scripts/01_fetch_obs_and_extract.py`, `scripts/02_fetch_cmip6_damip.py`, `scripts/03_validate_ts_vs_tos.py`) and exact URL/variant provenance (`data/obs_manifest.json`, `data/cmip6_manifest.json`, `data/ts_vs_tos_validation.json`) are included alongside `data/results_summary.json`.

---

## 7. References

### Directly Opened Papers (Full Text or Verified OpenAlex Abstract)
1. **Gan, R., Liu, Q., Huang, G., Hu, K., & Li, X. (2023).** Greenhouse warming and internal variability increase extreme and central Pacific El Niño frequency since 1980. *Nature Communications*, 14, 394. `https://doi.org/10.1038/s41467-023-36053-7`
2. **Eyring, V., Gillett, N. P., Achuta Rao, K. M., et al. (2021).** Human Influence on the Climate System (Chapter 3, Section 3.7.3: El Niño–Southern Oscillation, pp. 495–499). In *Climate Change 2021: The Physical Science Basis (IPCC AR6 WGI)*. `https://www.ipcc.ch/report/ar6/wg1/downloads/report/IPCC_AR6_WGI_Chapter03.pdf`
3. **Jia, L., & Guo, Y. (2025).** Increased Frequency of Central Pacific El Niño Events Since 2000 Caused by Frequent Anomalous Warm Zonal Advection. *Atmosphere*, 16(6), 654. `https://doi.org/10.3390/atmos16060654`
4. **Freund, M. B., Brown, J. R., Marshall, A. G., et al. (2024).** Interannual ENSO diversity, transitions, and projected changes in observations and climate models. *Environmental Research Letters*, 19, 114005. `https://doi.org/10.1088/1748-9326/ad78db`
5. **Knebel, O., Felis, T., Kölling, M., Kench, P. S., & Eisenhauer, A. (2026).** Western Pacific corals reveal Common Era changes in ENSO-diversity, thermal stress, and volcanic cooling. *Communications Earth & Environment*. `https://doi.org/10.1038/s43247-026-03981-3`

### Directly Accessed Public Data Archives
- **NOAA ERSSTv5:** `https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc`
- **UK Met Office HadISST1:** `https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz`
- **JMA COBE-SST2:** `https://downloads.psl.noaa.gov/Datasets/COBE2/sst.mon.mean.nc`
- **Kaplan Extended SST v2:** `https://downloads.psl.noaa.gov/Datasets/kaplan_sst/sst.mon.anom.nc`
- **NOAA CPC Niño Indices (validation):** `https://www.cpc.ncep.noaa.gov/data/indices/ersst5.nino.mth.91-20.ascii`
- **CMIP6 DAMIP / ScenarioMIP / DECK Archive:** ESGF ORNL Solr API (`https://esgf-node.ornl.gov/esgf-1-5-bridge`) and public HTTPS mirrors (`g-52ba3.fd635.8443.data.globus.org`, `dpesgf03.nccs.nasa.gov`, `esgf-data.ucar.edu`, `esg.iap.ac.cn`; full per-file and `fx/sftlf` provenance in `data/cmip6_manifest.json`).
