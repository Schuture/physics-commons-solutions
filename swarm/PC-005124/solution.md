# PC-005124: Difference in Equilibrium Warming Between the First and Second CO₂ Doublings

## 1. Executive Summary and Key Findings

Across the **10 CMIP6 AOGCMs** with publicly archived paired `abrupt-2xCO2` and `abrupt-4xCO2` simulations (plus `piControl` baselines, 7 `abrupt-0p5xCO2` runs, 8 RFMIP `piClim-4xCO2` / `piClim-control` pairs, and 3 additional `GISS-E2-1-G` physics/ensemble variants; Pangeo GCS Zarr archive, 1.74 MB compact annual global-mean CSVs), we quantify the equilibrated warming difference between the second and first CO₂ doublings:
$$\mathcal{D} \equiv \Delta T_{2\to 4} - \Delta T_{1\to 2} = \Delta T_{1\to 4} - 2\,\Delta T_{1\to 2}, \qquad R \equiv \frac{\Delta T_{1\to 4}}{2\,\Delta T_{1\to 2}},$$
decompose $\mathcal{D}$ exactly into **forcing non-logarithmicity** ($\mathcal{D}_F$) versus **feedback state/temperature dependence** ($\mathcal{D}_\alpha$), and benchmark 150-yr equilibration estimators out-of-sample against the two millennial-scale `abrupt-4xCO2` runs (**CESM2**, 999 yr; **IPSL-CM6A-LR**, 900 yr) and **MIROC6** (250 yr).

Main quantitative findings (verdict: **`partial`** — see §8 for scope and what remains open):

1. **Positive second-doubling excess across nearly all models.** Across the 10 flagship CMIP6 models:
   - **150-yr Gregory (`Greg-150`)**: mean $\mathcal{D} = +1.154 \pm 1.101\text{ K}$ (SD), median $+1.234\text{ K}$ (IQR $[+0.40, +1.37]\text{ K}$, range $[-0.28, +3.62]\text{ K}$), $9/10$ positive (two-sided Wilcoxon $p = 0.0059$, sign test $p = 0.0215$), median $R = 1.147$ (range $[0.945, 1.540]$).
   - **Two-layer EBM, $\varepsilon = 1$ (`2L-e1`, exact closed form)**: mean $\mathcal{D} = +1.338 \pm 1.417\text{ K}$, median $+1.154\text{ K}$ (IQR $[+0.34, +2.01]\text{ K}$, range $[-0.27, +4.57]\text{ K}$), $9/10$ positive ($p_W = 0.0059$), median $R = 1.131$. Excluding `MRI-ESM2-0` (whose `2x` fit hits the hard upper bound $C_d = 5000.0\text{ W yr m}^{-2}\text{ K}^{-1}$ with unphysical $\tau_s = 10{,}905\text{ yr}$), $n = 9$ gives mean $+1.327 \pm 1.502\text{ K}$, median $+0.871\text{ K}$ ($8/9 > 0$, $p_W = 0.0117$). Excluding both `CESM2` and `MRI-ESM2-0` ($n = 8$) still gives positive $\mathcal{D}$: mean $+0.837 \pm 0.756\text{ K}$ (`Greg-150`, $7/8 > 0$, $p_W = 0.0234$) and $+0.922 \pm 0.944\text{ K}$ (`2L-e1`, $7/8 > 0$, $p_W = 0.0234$).
   - **Two-layer EBM, $\varepsilon$ free (`2L-ef`)**: mean $\mathcal{D} = +1.166 \pm 1.666\text{ K}$, median $+0.964\text{ K}$ (range $[-1.10, +3.95]\text{ K}$), $7/10$ positive ($p_W = 0.1055$). Notably, `MRI-ESM2-0` `2x` hits both hard bounds $\varepsilon = 0.500$ and $C_d = 5000.0\text{ W yr m}^{-2}\text{ K}^{-1}$ ($\tau_s = 8598\text{ yr}$), producing a wide residual-bootstrap CI $[-63.24, +3.88]\text{ K}$; excluding `MRI-ESM2-0` gives mean $+0.946 \pm 1.606\text{ K}$, median $+0.393\text{ K}$ ($6/9 > 0$, $p_W = 0.2031$).
   - **Full-length Gregory (`Greg-full`, using 999-yr CESM2, 900-yr IPSL, 250-yr MIROC6)**: mean $\mathcal{D} = +1.515 \pm 1.831\text{ K}$ (median $+1.245\text{ K}$, $9/10 > 0$, $p_W = 0.0059$), driven by `CESM2` climbing from $+3.62\text{ K}$ (`Greg-150`) to $+6.15\text{ K}$ (`Greg-full`, mixing 150-yr `2x` with 999-yr `4x`, so this is an upper-skewed mixed-horizon sensitivity rather than an apples-to-apples estimate).
2. **Naive Gregory forcing reverses the sign of $\mathcal{D}_F$; physical forcing splits $\mathcal{D}$ roughly 29–63% forcing vs 37–71% feedback.** Under model-diagnosed `Greg-150` intercepts, $\mathcal{D}_F$ is *spuriously negative* (mean $-0.222\text{ K}$, $-19.3\%$ of $\mathcal{D}$; `2L-e1`: $-0.359\text{ K}$, $-26.8\%$; `Greg-full`: $-1.647\text{ K}$, $-108.8\%$), because curvature/pattern-effect bias underestimates $F_{4\times}$ much more than $F_{2\times}$ (e.g., `CESM2`: `Greg-150` $F_{4\times} = 6.57$ vs RFMIP `piClim-4xCO2` $8.90 \pm 0.06\text{ W m}^{-2}$ diff-of-means SE [$0.04$ single-run], a $-2.33\text{ W m}^{-2}$ / $-26\%$ underestimate). Applying the exact symmetric Shapley decomposition with physically derived forcing ratios $r_F = F_{2\to 4}/F_{1\to 2}$ yields:
   - **Meinshausen et al. (2020, Table 3, $r_F = 1.100$)**: on `2L-e1`, $\mathcal{D}_F = +0.389\text{ K}$ (**29.1%**), $\mathcal{D}_\alpha = +0.949\text{ K}$ (**70.9%**); on `Greg-150`, $\mathcal{D}_F = +0.376\text{ K}$ (**32.6%**), $\mathcal{D}_\alpha = +0.777\text{ K}$ (**67.4%**).
   - **Byrne & Goldblatt (2014) polynomial ($r_F = 1.097$, unopened primary source / secondary web formula cross-check)**: on `2L-e1`, $\mathcal{D}_F = +0.378\text{ K}$ (**28.2%**), $\mathcal{D}_\alpha = +0.960\text{ K}$ (**71.8%**); on `Greg-150`, $\mathcal{D}_F = +0.365\text{ K}$ (**31.6%**), $\mathcal{D}_\alpha = +0.789\text{ K}$ (**68.4%**).
   - **He et al. (2023, `arXiv:2210.12244` / *Science* `abq6872`, IRF +24% for 1st base-state doubling in transient `1pctCO2` $\implies$ ERF $r_F = 1.16$ $[1.12, 1.20]$; note $0.24 \times 2/3 = 16.0\%$ assumes 100% $\Delta\mathrm{IRF}\to\mathrm{ERF}$ propagation, whereas scaling by the `amip-4x`/`piClim-4x` ratio $0.29/0.38 = 76.3\%$ gives $12.2\%$, $r_F = 1.122$, $\mathcal{D}_F = +0.471\text{ K}$ [35.2%] / $\mathcal{D}_\alpha = +0.867\text{ K}$ [64.8%] on `2L-e1`)**: on `2L-e1`, $\mathcal{D}_F = +0.606\text{ K}$ (**45.3%**, range $[34.6\%, 55.6\%]$), $\mathcal{D}_\alpha = +0.732\text{ K}$ (**54.7%**, range $[44.4\%, 65.4\%]$); on `Greg-150`, $\mathcal{D}_F = +0.586\text{ K}$ (**50.8%**, range $[38.8\%, 62.3\%]$), $\mathcal{D}_\alpha = +0.568\text{ K}$ (**49.2%**, range $[37.7\%, 61.2\%]$).
3. **Clear evidence of a third (multi-centennial/millennial) mode in `abrupt-4xCO2`.** On the two long runs, **CESM2** at years 950–999 reaches $\Delta T = +11.11\text{ K}$ with residual TOA imbalance $\Delta N = +0.79\text{ W m}^{-2}$ still unclosed (tail-adjusted $T_{\text{eq}} \approx 13.31\text{ K}$; `2L-ef` 999-yr predicts $N(999)=0.145\text{ W m}^{-2}$ vs actual $+0.791\text{ W m}^{-2}$); a joint 3-exponential fit constrained to RFMIP `piClim-4xCO2` (`K3_pc`, interior parameters) finds $\tau = [3.8, 133.9, 951.9]\text{ yr}$, $T_{\text{eq}} = 12.91\text{ K}$, $\text{RMSE}_N = 0.269\text{ W m}^{-2}$ (vs $0.523$ for `K=2`; $\chi^2/\text{dof}$ drops $4.11 \to 1.24$), lowering profiled iid-residual Gaussian BIC from $2861$ (`K=2`) to **$489$** ($\Delta\text{BIC} = -2372$, inflated by serial autocorrelation since `K=2` AR(1) $N_{\text{eff}} \approx 360$ vs $2N = 1998$). **IPSL-CM6A-LR** at years 851–900 reaches $+9.60\text{ K}$ ($\Delta N = +0.37\text{ W m}^{-2}$, tail-adjusted $10.39\text{ K}$), with `K3_pc` giving $T_{\text{eq}} = 9.93\text{ K}$, $\tau = [1.0, 15.7, 365.4]\text{ yr}$ (interior; $\chi^2/\text{dof}$ $1.51 \to 1.11$, $\text{RMSE}_N$ $0.325 \to 0.305$), $\Delta\text{BIC} = -533$ relative to `K=2` ($777 \to 244$; also autocorrelation-inflated). Trained on years 1–150 alone, however, `K=3` overfits slow modes when $\tau_3 \gg 150\text{ yr}$ (`CESM2`: $15.25\text{ K}$ vs $12.91\text{ K}$; `MRI-ESM2-0`: $23.40\text{ K}$), and `K3`/`K3_pc` hits the hard lower bound $\tau_2 = 15.0\text{ yr}$ in 5/10 models (`CanESM5`, `GISS-E2-1-G`, `GISS-E2-1-H`, `GISS-E2-2-G`, `MIROC6`). Fixing $F = \mathrm{ERF}_{\text{piClim-4x}}$ on yrs 51–150 systematically *underestimates* true long-run warming (`CESM2`: $9.12\text{ K}$ vs $11.11\text{–}13.31\text{ K}$; `IPSL`: $8.70\text{ K}$ vs $9.60\text{–}10.39\text{ K}$) because years 51–150 retain a more negative transient feedback.
4. **7-model `0.5x -> 1x -> 2x -> 4x` progression confirms convexity:** $\mathcal{D}(1\times\to 2\times\to 4\times) > \mathcal{D}(0.5\times\to 1\times\to 2\times)$ in **$7/7$** models (mean $+1.365\text{ K}$ vs $+0.386\text{ K}$, `Greg-150`).
5. **Clear-sky vs cloud radiative effect (CRE, $n = 6$):** net CRE feedback becomes more positive under `4xCO2` than `2xCO2` in $5/6$ models (`+0.06` to `+0.16 W m^-2 K^-1`), driven by shortwave CRE (`+0.15` to `+0.28 W m^-2 K^-1` in $4/6$ models) partially offset by longwave CRE (`-0.04` to `-0.17 W m^-2 K^-1`).

---

## 2. Data, Provenance, and Validation

All CMIP6 monthly `Amon` variables (`tas`, `rlut`, `rsdt`, `rsut`, plus `rlutcs` and `rsutcs` where archived) were streamed from the public Pangeo Google Cloud Storage Zarr catalog (`https://cmip6.storage.googleapis.com/pangeo-cmip6.csv`) using `fetch_cmip6_ts.py` and `fetch_piclim_ctrl.py`, converted to calendar-weighted annual global means, and saved as compact CSVs in `submission/PC-005124/data/` (63 data/metadata files, 1.74 MB total). No 3D fields are stored.

- **Area weighting:** `fx/areacella` for 8 models; exact `sin(lat_bnds)` cell area for `CESM2` (verified against `CESM2` `areacella` to max relative weight error $4.8 \times 10^{-8}$, mean absolute difference $3.4 \times 10^{-13}$) and `GISS-E2-2-G` (no `areacella` in catalog).
- **Variant, calendar & baseline matching:** Each `abrupt-2xCO2` / `abrupt-4xCO2` pair uses the identical physics/member label (`CanESM5` uses `r1i1p2f1` for both, not `r1i1p1f1`; `HadGEM3-GC31-LL` uses `r1i1p1f3`; `CNRM-CM6-1` uses `r1i1p1f2`; all others `r1i1p1f1`). Coupled `piControl` baselines use full-length linear drift subtraction evaluated at `branch_time_in_parent` (with `matched_linear` and `full_mean` checked in §6). `CanESM5` `piControl` (`r1i1p2f1`, capped at 600 yr, starting at model year 5550) triggers the `b0=0` fallback, which aligns with `abrupt-4xCO2` `branch_time_in_parent = 1350500 d` ($\approx 3700\text{ yr}$ since 1850); `CanESM5` `4x` reports `365_day` vs `noleap`, and `MRI-ESM2-0` `piControl` metadata reports `360_day` vs `proleptic_gregorian` in abrupt runs (drift span is only $0.073\text{ K}$). `GISS-E2-1-G` `r1i1p3f1` lacks a dedicated `piControl` in the Pangeo catalog and falls back to `r1i1p1f1`; `GISS-E2-1-G` `piClim-4xCO2` uses `r1i1p1f2` paired with `piClim-control` `r1i1p1f2` (different `f2` physics/aerosol/ozone variant from `r1i1p1f1` `abrupt-4xCO2`).
- **RFMIP fixed-SST forcing:** `piClim-4xCO2` is differenced strictly against its matched `piClim-control` (not coupled `piControl`). On `CESM2`, `piClim-4xCO2 - piClim-control` gives $\mathrm{ERF}_{4\times} = 8.90 \pm 0.04\text{ W m}^{-2}$ (single-run SE $0.0418$; paired difference-of-means SE is $0.0594\text{ W m}^{-2}$, i.e. $\pm 0.06$; $\Delta T_{\text{land}} = +0.59\text{ K}$; note `piClim-4xCO2` metadata uses `lat_bnds_dsin` vs `areacella` in `piClim-control`, verified to $4.8 \times 10^{-8}$ max rel. weight diff), whereas wrongly subtracting coupled `piControl` would yield $9.53\text{ W m}^{-2}$ (+0.63 W m⁻² bias).
- **Validation vs Zelinka et al. (2020) v2.2** (`mzelinka/cmip56_forcing_feedback_ecs`, `abrupt-4xCO2` yrs 1–150):

| Model | Member | Our ECS (K) | Zelinka ECS (K) | Diff (K) | Our ERF₂ₓ (W m⁻²) | Zelinka ERF₂ₓ | Our α (W m⁻² K⁻¹) | Zelinka α |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CESM2 | r1i1p1f1 | 5.164 | 5.148 | +0.016 | 3.287 | 3.266 | -0.6365 | -0.6344 |
| CNRM-CM6-1 | r1i1p1f2 | 4.918 | 4.904 | +0.014 | 3.645 | 3.639 | -0.7412 | -0.7420 |
| CanESM5 | r1i1p2f1 | 5.669 | 5.616 | +0.054 | 3.592 | 3.640 | -0.6336 | -0.6481 |
| GISS-E2-1-G | r1i1p1f1 | 2.715 | 2.710 | +0.005 | 3.947 | 3.945 | -1.4536 | -1.4556 |
| GISS-E2-1-H | r1i1p1f1 | 3.084 | 3.117 | -0.033 | 3.610 | 3.528 | -1.1704 | -1.1317 |
| GISS-E2-2-G | r1i1p1f1 | 2.410 | 2.426 | -0.016 | 3.730 | 3.654 | -1.5477 | -1.5058 |
| HadGEM3-GC31-LL | r1i1p1f3 | 5.556 | 5.546 | +0.010 | 3.477 | 3.486 | -0.6259 | -0.6287 |
| IPSL-CM6A-LR | r1i1p1f1 | 4.526 | 4.699 | -0.174 | 3.458 | 3.579 | -0.7641 | -0.7616 |
| MIROC6 | r1i1p1f1 | 2.571 | 2.602 | -0.031 | 3.743 | 3.651 | -1.4559 | -1.4033 |
| MRI-ESM2-0 | r1i1p1f1 | 3.147 | 3.130 | +0.017 | 3.371 | 3.435 | -1.0711 | -1.0974 |
| GISS-E2-1-G | r1i1p3f1* | 2.786 | 2.597 | +0.189 | 4.192 | 3.813 | -1.5045 | -1.4683 |
| GISS-E2-1-G | r1i1p5f1 | 2.614 | 2.611 | +0.003 | 4.128 | 4.143 | -1.5795 | -1.5866 |
| GISS-E2-1-G | r102i1p1f1 | 2.645 | 2.635 | +0.010 | 4.163 | 4.198 | -1.5739 | -1.5930 |

\*`r1i1p3f1` falls back to `r1i1p1f1` `piControl` (explaining the $+0.379\text{ W m}^{-2}$ intercept offset). For `IPSL-CM6A-LR`, the slope matches Zelinka (`-0.7641` vs `-0.7616`), and varying `piControl` segment (`full 1200`, `yr 21–170`, `yr 1–500`) shifts `ECS` by $\le 0.018\text{ K}$ (`4.525–4.543 K`); the $-0.174\text{ K}$ intercept offset likely reflects calendar/variable/version differences relative to Zelinka's archive.

**Transient yr 131–150 shortfall (unscaled by forcing):** $1 - 2\bar{T}_{2\times,131\text{–}150}/\bar{T}_{4\times,131\text{–}150}$ is largest in `MRI-ESM2-0` (**+33.05%**, $\Delta T_2 = 1.656$, $\Delta T_4 = 4.946$, $\Delta N_2 = +1.11$, $\Delta N_4 = +1.66\text{ W m}^{-2}$) and `CESM2` (**+30.66%**, $\Delta T_2 = 2.564$, $\Delta T_4 = 7.396$, $\Delta N_2 = +1.03$, $\Delta N_4 = +2.11\text{ W m}^{-2}$), versus $-13.94\%$ (`GISS-E2-2-G`) to $+12.65\%$ (`CanESM5`) in the remaining 8 models. This qualitatively matches the finding noted in `Ceppi et al. (2026)` (and the problem description referencing `Poletti et al., 2024`, paywalled/not directly opened) that `CESM2` and `MRI-ESM2-0` stand out among the 10 CMIP6 models.

---

## 3. Mathematical Framework and Sign Conventions

- **Sign convention:** $\Delta N(t) = \Delta(\mathrm{rsdt} - \mathrm{rsut} - \mathrm{rlut})$ is net downward TOA radiative imbalance anomaly ($\text{W m}^{-2}$); $\Delta T(t)$ is global-mean `tas` anomaly ($\text{K}$); $\alpha < 0$ ($\text{W m}^{-2}\text{ K}^{-1}$) denotes stabilizing net feedback: $\Delta N = \Delta F + \alpha\,\Delta T$, so $T_{\text{eq}} = -\Delta F / \alpha$.
- **Exact closed-form two-layer EBM** (Held 2010 / Geoffroy 2013 formulation):
  $$C\frac{dT}{dt} = F + \alpha T - \varepsilon\gamma(T - T_d), \qquad C_d\frac{dT_d}{dt} = \gamma(T - T_d), \qquad N = F + \alpha T - (\varepsilon - 1)\gamma(T - T_d),$$
  solved analytically via the exact eigenvalues $r_{1,2} = \frac{1}{2}(b \pm \sqrt{b^2 - 4(-\alpha)\gamma/(C C_d)})$ where $b = (-\alpha + \varepsilon\gamma)/C + \gamma/C_d$, with $T(t) = (-F/\alpha)(1 - c_f e^{-r_1 t} - c_s e^{-r_2 t})$, $c_f = ((-\alpha)/C - r_2)/(r_1 - r_2)$, $c_s = 1 - c_f$, and $H = (F + \alpha T - C dT/dt)/\varepsilon$. Fitted jointly to annual $(\Delta T(t), \Delta N(t))$ normalized by first-difference noise estimates $(\sigma_T, \sigma_N)$ across 6 starting points.
- **Joint $K$-exponential model ($K = 1, 2, 3$):** $T(t) = T_{\text{eq}} - \sum_{k=1}^K a_k e^{-t/\tau_k}$ (with $\sum_k a_k = T_{\text{eq}}$ so $T(0)=0$), $N(t) = \sum_{k=1}^K b_k e^{-t/\tau_k}$, sharing strictly ordered timescales $\tau_1 < \dots < \tau_K$ (with optional constraint $\sum_k b_k = \mathrm{ERF}_{\text{piClim-4x}}$ in `K3_pc`).
- **Exact symmetric (Shapley) decomposition** of $\mathcal{D} = \Delta T_{2\to 4} - \Delta T_{1\to 2}$, setting $F_{2\to 4} = F_{1\to 4} - F_{1\to 2}$ and $\alpha_{2\to 4} = -F_{2\to 4}/\Delta T_{2\to 4}$:
  $$\mathcal{D} = \underbrace{-\frac{1}{2}\!\left(\frac{1}{\alpha_{1\to 2}} + \frac{1}{\alpha_{2\to 4}}\right)(F_{2\to 4} - F_{1\to 2})}_{\mathcal{D}_F\text{ (forcing non-log.)}} + \underbrace{\frac{F_{1\to 2} + F_{2\to 4}}{2}\!\left(-\frac{1}{\alpha_{2\to 4}} + \frac{1}{\alpha_{1\to 2}}\right)}_{\mathcal{D}_\alpha\text{ (feedback state dep.)}}.$$
  Algebraic closure error $|\mathcal{D}_F + \mathcal{D}_\alpha - \mathcal{D}| \le 8.9 \times 10^{-16}\text{ K}$ across all models.
- **Forcing specifications ($r_F = F_{2\to 4}/F_{1\to 2}$, evaluated at CMIP6 $C_0 = 284.317\text{ ppm}$, $N_0 = 273.87\text{ ppb}$):**
  - *Meinshausen et al. (2020, GMD 13, 3571, Table 3, p. 3584, opened PDF)*: $\mathrm{SARF}_{\mathrm{CO}_2} = (\alpha' + c_1\sqrt{N})\ln(C/C_{\text{ref}})$ with $C_{\text{ref}} = 277.15\text{ ppm}$, $a_1 = -2.4785\times 10^{-7}$, $b_1 = 7.5906\times 10^{-4}$, $c_1 = -2.1492\times 10^{-3}$, $d_1 = 5.2488$, yielding $F_{1\to 2} = 3.757$, $F_{2\to 4} = 4.133\text{ W m}^{-2}$, **$r_F = 1.0999$** (at $C_0 = 277.15$: $1.0993$); $r_{1\to 2 / 0.5\to 1} = 1.0397$. Note that this Oslo LBL SARF formula **already includes fixed-dynamical-heating stratospheric temperature adjustment**; a constant $+5\%$ tropospheric rapid-adjustment multiplier cancels out of $r_F$.
  - *Byrne & Goldblatt (2014) polynomial cross-check*: $5.32\ln(C/C_0) + 0.39[\ln(C/C_0)]^2$ (unopened primary source / secondary web formula; note that opened `Mitevski et al. 2022` and `Eisenman & Armour 2024` interpolate Byrne & Goldblatt's SI `text03.txt` directly rather than printing this polynomial), yielding $F_{1\to 2} = 3.875$, $F_{2\to 4} = 4.250$, **$r_F = 1.0967$**; $r_{1\to 2 / 0.5\to 1} = 1.1071$.
  - *He et al. (2023, `arXiv:2210.12244` / *Science* `abq6872`, opened PDF p. 5)*: states $\mathrm{IRF}_{2\times}$ increases by **24%** for the first doubling of base-state $\mathrm{CO}_2$ (29% for the second) in transient `1pctCO2` base states (combined tropospheric warming + upper-stratospheric cooling), IRF accounts for roughly two-thirds of total RF, and in `amip-4xCO2` vs `piClim-4xCO2` 0.29 of 0.38 W m⁻² ($\approx 76.3\%$) of the IRF increase propagates into total ERF (implying $+15\text{–}20\%$ per doubling on $\Delta T_{2\times}$ from IRF alone). Thus $0.24 \times (2/3) = 16.0\%$ ($r_F = 1.16$) assumes 100% $\Delta\mathrm{IRF}\to\mathrm{ERF}$ propagation, whereas scaling by $0.29/0.38 = 76.3\%$ gives $12.2\%$ ($r_F = 1.122$, near the $1.12$ lower end of our bracket $[1.12, 1.20]$). In an instantaneous `abrupt-4xCO2` run from $C_0$, tropospheric/surface profiles start at $C_0$ while the upper stratosphere equilibrates within ~1 yr (p. 4 of `arXiv:2210.12244`).
- **Residual moving-block bootstrap:** For Gregory OLS, contiguous blocks (default $B = 10\text{ yr}$, $N = 4000$) of residuals $r_t = \Delta N_t - (\hat{F} + \hat{\alpha}\Delta T_t)$ are resampled onto fixed $\Delta T_t$. (Resampling raw `(dT, dN)` pairs is invalid for abrupt-forcing runs because dropping the early steep segment introduces a severe upward drift with $B$; verified in §6.) For `2L-ef`, residual block bootstrap uses $B = 10\text{ yr}$, $N = 200$.

---

## 4. Main Results Across the 10 CMIP6 Models

### 4.1 Equilibrated Warming and $\mathcal{D}$ (Flagship Pairs)

| Model | $n_2, n_4$ | Greg-150 $\Delta T_{1\to 2}$ | $\Delta T_{1\to 4}$ | $\mathcal{D}_{\text{Greg150}}$ [95% res. boot.] | $R_{\text{Greg150}}$ | 2L-e1 $\Delta T_{1\to 2}$ | $\Delta T_{1\to 4}$ | $\mathcal{D}_{\text{2Le1}}$ | 2L-ef $\mathcal{D}_{\text{2Lef}}$ [95% boot.] | Greg-full $\mathcal{D}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CESM2 | 150, 999 | 3.35 | 10.33 | **+3.62** [+3.02, +4.23] | 1.540 | 3.36 | 11.29 | **+4.57** | +3.95 [+2.98, +4.56] | +6.15 |
| CNRM-CM6-1 | 150, 150 | 4.30 | 9.84 | **+1.24** [+0.66, +1.73] | 1.145 | 4.46 | 9.80 | **+0.87** | -0.49 [-1.50, +0.47] | +1.24 |
| CanESM5 | 150, 151 | 4.69 | 11.34 | **+1.96** [+1.66, +2.27] | 1.209 | 4.62 | 11.40 | **+2.16** | +2.10 [+1.55, +2.69] | +1.94 |
| GISS-E2-1-G | 151, 151 | 2.65 | 5.43 | **+0.12** [-0.11, +0.33] | 1.023 | 2.75 | 5.62 | **+0.12** | -0.24 [-0.82, +0.18] | +0.13 |
| GISS-E2-1-H | 151, 151 | 2.93 | 6.17 | **+0.31** [+0.06, +0.52] | 1.052 | 2.96 | 6.24 | **+0.31** | +0.21 [-0.17, +0.55] | +0.30 |
| GISS-E2-2-G | 151, 151 | 2.55 | 4.82 | **-0.28** [-0.52, -0.06] | 0.945 | 2.66 | 5.05 | **-0.27** | -1.10 [-1.87, -0.63] | -0.29 |
| HadGEM3-GC31-LL | 150, 150 | 4.92 | 11.11 | **+1.28** [+0.91, +1.64] | 1.130 | 4.77 | 11.10 | **+1.57** | +1.54 [+0.79, +2.24] | +1.28 |
| IPSL-CM6A-LR | 150, 900 | 3.83 | 9.05 | **+1.40** [+1.08, +1.68] | 1.182 | 3.81 | 9.81 | **+2.19** | +2.16 [+1.51, +2.55] | +2.47 |
| MIROC6 | 250, 250 | 2.24 | 5.14 | **+0.67** [+0.39, +0.89] | 1.150 | 2.49 | 5.40 | **+0.43** | +0.39 [-0.03, +0.69] | +0.66 |
| MRI-ESM2-0\* | 151, 151 | 2.54 | 6.29 | **+1.22** [+0.70, +1.61] | 1.241 | 2.59 | 6.62 | **+1.44** | +3.14 [-63.24, +3.88] | +1.24 |

\*`MRI-ESM2-0` `2x` is poorly equilibrated at yr 151 ($\Delta T = +1.65\text{ K}$, $\Delta N = +1.08\text{ W m}^{-2}$), hitting hard bounds $C_d = 5000.0\text{ W yr m}^{-2}\text{ K}^{-1}$ in **both** `2L-e1` ($\tau_s = 10{,}905\text{ yr}$) and `2L-ef` ($\varepsilon = 0.500$, $\tau_s = 8598\text{ yr}$).

### 4.2 Ensemble Summary and Exact Shapley Decomposition

| Estimator / Forcing Spec | Mean $\mathcal{D}$ ± SD (K) | Median (IQR) [min, max] (K) | $n>0$ ($p_W$) | Median $R$ | Mean $\mathcal{D}_F$ (%) | Mean $\mathcal{D}_\alpha$ (%) |
|---|---:|---:|---:|---:|---:|---:|
| `Greg-150` (fitted $F$) | +1.154 ± 1.101 | +1.234 ([+0.40,+1.37]) [-0.28,+3.62] | 9/10 (0.0059) | 1.147 | -0.222 (-19.3%) | +1.376 (119.3%) |
| `Greg-21-150` (fitted $F$) | +1.190 ± 1.664 | +0.920 ([+0.25,+1.40]) [-0.63,+5.47] | 9/10 (0.0137) | 1.132 | -0.403 (-33.9%) | +1.593 (133.9%) |
| `Greg-full` (fitted $F$) | +1.515 ± 1.831 | +1.245 ([+0.39,+1.78]) [-0.29,+6.15] | 9/10 (0.0059) | 1.144 | -1.647 (-108.8%) | +3.162 (208.8%) |
| `2L-e1` (fitted $F$) | +1.338 ± 1.417 | +1.154 ([+0.34,+2.01]) [-0.27,+4.57] | 9/10 (0.0059) | 1.131 | -0.359 (-26.8%) | +1.697 (126.8%) |
| `2L-ef` (fitted $F$) | +1.166 ± 1.666 | +0.964 ([-0.13,+2.14]) [-1.10,+3.95] | 7/10 (0.1055) | 1.120 | -0.571 (-49.0%) | +1.737 (149.0%) |
| `Greg-150` + Meinshausen 2020 ($r_F=1.100$) | +1.154 ± 1.101 | +1.234 | 9/10 (0.0059) | 1.147 | **+0.376 (32.6%)** | **+0.777 (67.4%)** |
| `Greg-150` + He 2023 central ($r_F=1.160$) | +1.154 ± 1.101 | +1.234 | 9/10 (0.0059) | 1.147 | **+0.586 (50.8%)** | **+0.568 (49.2%)** |
| `2L-e1` + Meinshausen 2020 ($r_F=1.100$) | +1.338 ± 1.417 | +1.154 | 9/10 (0.0059) | 1.131 | **+0.389 (29.1%)** | **+0.949 (70.9%)** |
| `2L-e1` + Byrne-Goldblatt 2014 ($r_F=1.097$) | +1.338 ± 1.417 | +1.154 | 9/10 (0.0059) | 1.131 | **+0.378 (28.2%)** | **+0.960 (71.8%)** |
| `2L-e1` + He 2023 low ($r_F=1.120$) | +1.338 ± 1.417 | +1.154 | 9/10 (0.0059) | 1.131 | **+0.463 (34.6%)** | **+0.875 (65.4%)** |
| `2L-e1` + He 2023 central ($r_F=1.160$) | +1.338 ± 1.417 | +1.154 | 9/10 (0.0059) | 1.131 | **+0.606 (45.3%)** | **+0.732 (54.7%)** |
| `2L-e1` + He 2023 high ($r_F=1.200$) | +1.338 ± 1.417 | +1.154 | 9/10 (0.0059) | 1.131 | **+0.744 (55.6%)** | **+0.595 (44.4%)** |
| `2L-ef` + Meinshausen 2020 ($r_F=1.100$) | +1.166 ± 1.666 | +0.964 | 7/10 (0.1055) | 1.120 | **+0.384 (32.9%)** | **+0.782 (67.1%)** |
| `2L-ef` + He 2023 central ($r_F=1.160$) | +1.166 ± 1.666 | +0.964 | 7/10 (0.1055) | 1.120 | **+0.598 (51.3%)** | **+0.568 (48.7%)** |

Per-model `2L-e1` + Meinshausen (2020) / He (2023 central) implied incremental feedback slope $d\alpha/dT_{\text{inc}} = (\alpha_{2\to 4} - \alpha_{1\to 2})/(\Delta T_{1\to 4}/2)$ uses coupled $F_{2,\mathrm{e1}}$ and spans $-0.104$ (`GISS-E2-2-G`) to $+0.116\text{ W m}^{-2}\text{ K}^{-2}$ (`MRI-ESM2-0`, `CESM2`: $+0.115$) under Meinshausen (2020), and $-0.136$ to $+0.109\text{ W m}^{-2}\text{ K}^{-2}$ under He (2023, $r_F = 1.16$); replacing $F_{2,\mathrm{e1}}$ with $1.05 \times \mathrm{SARF}_{\mathrm{M20}} = 3.945\text{ W m}^{-2}$ shifts `MRI-ESM2-0` to $+0.135$ and `GISS-E2-2-G` to $-0.131\text{ W m}^{-2}\text{ K}^{-2}$ (`CESM2`: $+0.111$), whereas $\mathcal{D}_F$ and $\mathcal{D}_\alpha$ are strictly invariant to $F_{1\to 2}$ (sequential ordering sensitivity is modest: `2L-e1` + M20 $F$-first $+0.344$ to $\alpha$-first $+0.435\text{ K}$, Shapley $+0.389$; `2L-e1` + He23 `1.16` $F$-first $+0.552$ to $\alpha$-first $+0.660\text{ K}$, Shapley $+0.606$; `2L-e1` + He23×0.763 `1.122` Shapley $+0.471/+0.867\text{ K}$ [35.2%/64.8%]). Notice that **only** `CESM2` ($+4.04\text{ K}$ feedback / $+0.53\text{ K}$ forcing), `IPSL-CM6A-LR` ($+1.73/+0.46$), `CanESM5` ($+1.62/+0.54$), `MRI-ESM2-0` ($+1.13/+0.31$), and `HadGEM3-GC31-LL` ($+1.04/+0.53$) have $\mathcal{D}_\alpha > 1\text{ K}$; for `GISS-E2-1-G` ($-0.15/+0.27$), `GISS-E2-1-H` ($+0.01/+0.30$), and `GISS-E2-2-G` ($-0.51/+0.24$), feedback change is zero or slightly *stabilizing*!

**Independent cross-check of $r_F$ from RFMIP `piClim-4xCO2` ($n = 8$) and clear-sky fluxes ($n = 6$):**
- Comparing `piClim-4xCO2 - piClim-control` $\mathrm{ERF}_{4\times}$ to coupled `2x` $F_{2\times}$ (caveat: NOT apples-to-apples, since `F2_g150`/`F2_e1` are coupled-regression intercepts that likely underestimate fixed-SST $\mathrm{ERF}_{2\times}$!) yields $r_F = \mathrm{ERF}_{4\times}/F_{2\times} - 1$ with mean **$1.169 \pm 0.152$** (median $1.166$, range $[0.886, 1.368]$) vs `F2_g150`, and $1.267 \pm 0.152$ vs `F2_e1` — confirming that coupled `Greg-150` $F_{4\times}$ underestimates true fixed-SST `4x` forcing in **6/8** models (the two exceptions are `GISS-E2-1-G`, `F4_g150 = 7.894 > ERF4 = 7.273`, $+0.621\text{ W m}^{-2}$, where `piClim-4xCO2` uses variant `r1i1p1f2`, and `MIROC6`, `7.485 > 7.333`, $+0.152\text{ W m}^{-2}$).
- For the 6 models with clear-sky fluxes, clear-sky `cs_rF` $= (F_{4\times}^{\text{cs}} - F_{2\times}^{\text{cs}})/F_{2\times}^{\text{cs}}$ has mean **$1.122 \pm 0.120$** (median $1.123$), right between Meinshausen (2020, $1.100$) and He et al. (2023, $1.16$).

---

## 5. Out-of-Sample Equilibration Benchmark, 3-Exponential Modes, and `0.5x -> 4x`

### 5.1 Out-of-Sample Test (Train yrs 1–150, Predict Long-Run `abrupt-4xCO2`)

| Long Run ($n_4$) | Truth $\bar{T}_{\text{last50}}$ ($\bar{N}_{\text{last50}}$) | Tail-adj $T_{\text{eq}}$ | `K3_pc` full | `G150` | `G21-150` | `2L-e1` ($T_{\text{tail}}$) | `2L-ef` ($T_{\text{tail}}$) | `K3` | `K3_pc` ($T_{\text{tail}}$) | `piClim` 51–150 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CESM2 (999 yr) | 11.11 (+0.79) | 13.31 | 12.91 | 10.33 | 12.49 | 10.31 (10.27) | 11.76 (11.57) | 15.35 | 15.25 (13.84) | 9.12 |
| IPSL-CM6A-LR (900 yr) | 9.60 (+0.37) | 10.39 | 9.93 | 9.05 | 9.58 | 8.87 (8.85) | 8.55 (8.54) | 9.78 | 9.87 (9.56) | 8.70 |
| MIROC6 (250 yr) | 4.22 (+1.55) | 5.00 | 5.86 | 5.14 | 5.05 | 5.30 (4.35) | 5.25 (4.34) | 5.95 | 5.96 (4.19) | 5.20 |

Key lessons:
- `Greg-150` underestimates true long-run equilibrium by **$-2.6$ to $-3.0\text{ K}$** on `CESM2` and **$-0.9$ to $-1.3\text{ K}$** on `IPSL-CM6A-LR`.
- Fixing $F = \mathrm{ERF}_{\text{piClim-4x}}$ on yrs 51–150 (`piClim 51–150`) *underestimates* even further (**$9.12\text{ K}$** on `CESM2`, **$8.70\text{ K}$** on `IPSL-CM6A-LR`) because yrs 51–150 still have a more negative transient pattern effect than equilibrium.
- Across all 8 models with `piClim-4xCO2`, `K3_pc` lowers profiled iid-residual Gaussian BIC relative to `K=2` on `CESM2` (`489` vs `2861`, $\tau=[3.8, 133.9, 951.9]\text{ yr}$, $T_{\text{eq}}=12.91\text{ K}$, $\chi^2/\text{dof}$ $4.11\to 1.24$, $\text{RMSE}_N$ $0.523\to 0.269$), `IPSL-CM6A-LR` (`244` vs `777`, $\tau=[1.0, 15.7, 365.4]\text{ yr}$, $T_{\text{eq}}=9.93\text{ K}$, $\chi^2/\text{dof}$ $1.51\to 1.11$, $\text{RMSE}_N$ $0.325\to 0.305$), `CNRM-CM6-1` (`-26` vs `286`, $T_{\text{eq}}=9.51\text{ K}$), `CanESM5` (`15` vs `254`, $T_{\text{eq}}=11.86\text{ K}$), `HadGEM3-GC31-LL` (`-10` vs `288`, $T_{\text{eq}}=11.84\text{ K}$), and `MIROC6` (`56` vs `108`, $T_{\text{eq}}=5.86\text{ K}$). Caveats: (i) $|\Delta\text{BIC}|$ is inflated by serial autocorrelation (e.g., `CESM2` `K=2` residual AR(1) $\rho_1(T,N)=(0.837,0.573)$, $N_{\text{eff}}\approx 360$ vs $2N=1998$; `K3_pc` cuts $\rho_1$ to $(0.505,-0.111)$); (ii) `K3`/`K3_pc` hits the hard lower bound $\tau_2 = 15.0\text{ yr}$ in 5/10 models (`CanESM5`, `GISS-E2-1-G`, `GISS-E2-1-H`, `GISS-E2-2-G`, `MIROC6`; `CESM2` and `IPSL-CM6A-LR` are interior, while unconstrained `IPSL` `K3` spikes to $F = 9.73\text{ W m}^{-2}$, motivating `K3_pc`); and (iii) **150-yr records cannot reliably identify $\tau_3 \sim 10^3\text{ yr}$** (`CESM2` 1–150 yr overshoots to $15.25\text{ K}$; `MRI-ESM2-0` hits $23.40\text{ K}$). Also note `2L-ef` full 999-yr `CESM2` leaves $N(999)=0.145$ vs actual $+0.791\text{ W m}^{-2}$.

### 5.2 Clear-Sky vs CRE Decomposition ($n = 6$, `Greg-150`, `4x - 2x`)

| Model | $\Delta\alpha_{\text{net}}$ | $\Delta\alpha_{\text{cs}}$ | $\Delta\alpha_{\text{CRE,net}}$ | $\Delta\alpha_{\text{CRE,LW}}$ | $\Delta\alpha_{\text{CRE,SW}}$ | `cs_rF` |
|---|---:|---:|---:|---:|---:|---:|
| CNRM-CM6-1 | +0.069 | -0.093 | **+0.162** | -0.039 | +0.201 | 1.277 |
| CanESM5 | +0.114 | +0.050 | **+0.064** | +0.068 | -0.004 | 1.095 |
| GISS-E2-1-G | -0.001 | -0.151 | **+0.151** | -0.132 | +0.283 | 1.227 |
| GISS-E2-1-H | +0.089 | +0.114 | -0.024 | -0.031 | +0.007 | 0.961 |
| IPSL-CM6A-LR | +0.158 | +0.077 | **+0.080** | -0.170 | +0.251 | 1.022 |
| MIROC6 | +0.147 | +0.062 | **+0.085** | -0.066 | +0.151 | 1.151 |

(Note: CRE feedbacks include cloud masking of clear-sky feedbacks; radiative kernels were not applied.)

### 5.3 Seven-Model `0.5x -> 1x -> 2x -> 4x` Stepwise Warming (`Greg-150`) and `GISS-E2-1-G` Variant Spread

| Model | $\Delta T_{0.5\to 1}$ (K) | $\Delta T_{1\to 2}$ (K) | $\Delta T_{2\to 4}$ (K) | $\mathcal{D}_{0.5\to 1\to 2}$ | $\mathcal{D}_{1\to 2\to 4}$ | $\alpha(0.5\times, 2\times, 4\times)$ |
|---|---:|---:|---:|---:|---:|---:|
| CESM2 | 2.98 | 3.35 | 6.98 | +0.38 | +3.62 | (-0.73, -1.23, -0.64) |
| CNRM-CM6-1 | 3.26 | 4.30 | 5.54 | +1.04 | +1.24 | (-1.01, -0.81, -0.74) |
| GISS-E2-1-G | 2.54 | 2.65 | 2.78 | +0.11 | +0.12 | (-1.46, -1.45, -1.45) |
| HadGEM3-GC31-LL | 4.02 | 4.92 | 6.20 | +0.89 | +1.28 | (-0.85, -0.69, -0.63) |
| IPSL-CM6A-LR | 4.12 | 3.83 | 5.22 | -0.29 | +1.40 | (-0.67, -0.92, -0.76) |
| MIROC6 | 1.68 | 2.24 | 2.91 | +0.56 | +0.67 | (-1.63, -1.60, -1.46) |
| MRI-ESM2-0 | 2.52 | 2.54 | 3.76 | +0.01 | +1.22 | (-1.41, -1.40, -1.07) |

Mean $\mathcal{D}(0.5\to 1\to 2) = +0.386\text{ K}$ ($6/7 > 0$) vs $\mathcal{D}(1\times\to 2\times\to 4\times) = +1.365\text{ K}$ ($7/7 > 0$), with $\mathcal{D}_{1\to 2\to 4} > \mathcal{D}_{0.5\to 1\to 2}$ in **$7/7$ models**. Across the 4 `GISS-E2-1-G` variants, $\mathcal{D}_{\text{Greg150}}$ spans $+0.12$ (`r1i1p1f1`), $0.00$ (`r102i1p1f1`), $-0.30$ (`r1i1p5f1`), and $-0.64\text{ K}$ (`r1i1p3f1`, `p1` control fallback), quantifying single-model physics/internal-variability spread of $\sim 0.3\text{–}0.6\text{ K}$.

---

## 6. Convergence and Sensitivity Checks

1. **Integration-window convergence (`abrupt-4xCO2`, `Greg` vs `2L-ef`):**
   - `CESM2` (999 yr): `1–100`: $9.34$ / $10.63\text{ K}$; `1–150`: $10.33$ / $11.76$; `1–200`: $11.01$ / $11.47$; `1–250`: $11.51$ / $11.24$; `1–400`: $12.13$ / $10.70$; `1–600`: $12.52$ / $10.78$; `1–999`: $12.86$ / $11.30\text{ K}$ ($\varepsilon = 1.08$, $\tau_s = 307\text{ yr}$). Note that `CESM2` is **still rising** at year 999!
   - `IPSL-CM6A-LR` (900 yr): `1–100`: $8.86$ / $8.59$; `1–150`: $9.05$ / $8.55$; `1–200`: $9.22$ / $8.80$; `1–250`: $9.41$ / $9.18$; `1–400`: $9.69$ / $9.49$; `1–600`: $9.96$ / $9.80$; `1–900`: $10.13$ / $9.82\text{ K}$.
   - `MIROC6` (250 yr): `1–100`: $5.10$ / $5.17$; `1–150`: $5.14$ / $5.25$; `1–200`: $5.20$ / $5.34$; `1–250`: $5.25$ / $5.44\text{ K}$.
2. **Residual moving-block bootstrap convergence (`Greg-150`, $B \in \{5, 10, 20, 30\}\text{ yr}$, $N \in \{500, 2000, 4000, 8000\}$):**
   - `CESM2` (point $+3.62\text{ K}$): $B=5, N=8000$: $+3.591\ [+3.075, +4.134]$; $B=10, N=4000$: $+3.580\ [+3.017, +4.230]$; $B=10, N=8000$: $+3.576\ [+3.014, +4.200]$; $B=20, N=8000$: $+3.562\ [+2.932, +4.267]$; $B=30, N=8000$: $+3.554\ [+2.866, +4.420]\text{ K}$.
   - `CanESM5` (point $+1.96\text{ K}$): $B=10, N=4000$: $+1.965\ [+1.657, +2.267]$; $B=10, N=8000$: $+1.964\ [+1.658, +2.262]$; $B=30, N=8000$: $+1.961\ [+1.654, +2.267]\text{ K}$.
   - `MRI-ESM2-0` (point $+1.22\text{ K}$): $B=10, N=4000$: $+1.202\ [+0.704, +1.610]$; $B=10, N=8000$: $+1.206\ [+0.694, +1.609]$; $B=30, N=8000$: $+1.209\ [+0.742, +1.650]\text{ K}$.
3. **Drift-removal sensitivity** (`full_linear` vs `matched_linear` vs `full_mean`): max span in $\mathcal{D}_{\text{Greg150}}$ is $0.005\text{–}0.073\text{ K}$ for $8/10$ models, and $0.179\text{–}0.192\text{ K}$ for `IPSL-CM6A-LR` and `CNRM-CM6-1`.
4. **Figures:** [fig1_gregory_longruns.png](file://fig1_gregory_longruns.png), [fig2_doubling_diff_decomp.png](file://fig2_doubling_diff_decomp.png), [fig3_05x_to_4x_and_conv.png](file://fig3_05x_to_4x_and_conv.png).

---

## 7. Relation to Opened Literature

- **He, Kramer, Soden & Jeevanjee (2023)**, *Science* (`10.1126/science.abq6872`, opened `arXiv:2210.12244`): showed $\mathrm{IRF}_{2\times}$ rises ~25% per base-state doubling (24% first, 29% second) due to upper-stratospheric cooling, propagating ~76% into total ERF (`0.29` of `0.38 W m^-2` in `amip` vs `piClim-4x`). We integrate their forcing bracket ($r_F = 1.16\ [1.12, 1.20]$) directly into the 10-model CMIP6 Shapley decomposition.
- **Mitevski, Polvani & Orbe (2022)**, *GRL* (`10.1029/2021GL097133`, opened NASA NTRS accepted MS): analyzed 150-yr `1/8x` to `8xCO2` in CESM-LE and GISS-E2.1-G, concluding non-logarithmic forcing dominates cooling–warming asymmetry over the full range while feedbacks matter above `2xCO2`. Our 10-model CMIP6 analysis confirms feedbacks account for ~49–71% of $\mathcal{D}$ between `1x->2x` and `2x->4x` (and non-logarithmic forcing ~29–51%), resolving the tension quantitatively.
- **Meinshausen et al. (2020)**, *GMD* 13, 3571 (`10.5194/gmd-13-3571-2020`, opened PDF Table 3): provides the exact Oslo LBL SARF formula giving $r_F = 1.100$.
- **Ceppi et al. (2026)**, *GMD* 19, 8693 (`10.5194/gmd-19-8693-2026`, opened HTML): highlights `CESM2` near-doubling of sensitivity between `abrupt-2xCO2` and `abrupt-4xCO2` and cites `Bloch-Johnson et al. (2021)` and `Poletti et al. (2024)` (neither PDF directly accessible/opened here).
- **Eisenman & Armour (2024)**, *Nat. Commun.* 15, 6582 (`PMC11297920`, opened HTML): shows non-monotonic U-shaped feedback stability optimum in `CESM2` continuum runs, consistent with our `CESM2` `0.5x/2x/4x` feedback ranking (`-0.73, -1.23, -0.64 W m^-2 K^-1`).
- **Zelinka et al. (2020)** v2.2 GitHub dataset (`mzelinka/cmip56_forcing_feedback_ecs`): used strictly for independent validation of 150-yr `abrupt-4xCO2` Gregory metrics.
- **Unopened paywalled/recent references (not quoted):** `Bloch-Johnson et al. (2021, 2020GL089074)`, `Poletti et al. (2024, 2023GL107320)` (public summary reports the same 10 CMIP6 models with `CESM2`/`MRI-ESM2-0` fractional feedback differences ~92%/31%, consistent with our `(a2 - a4)/a4 = 93.4%/30.3%`, without opening the PDF), `Byrne & Goldblatt (2014)` (`5.32 ln(C/C0) + 0.39 [ln(C/C0)]^2` used as an unopened secondary cross-check only), `Smith et al. (2020, ACP 20, 9591)`, `Raghuraman & Medeiros (2026, ERL 21, 10.1088/1748-9326/ae5fab)`, `Campbell & Poulsen (2026, s00382-026-08190-4)`, `Shrestha et al. (2026, 2026GL122888)`, and `He, Soden & Kramer (2026, 2026JD046855)`. LongRunMIP raw output at `data.iac.ethz.ch/longrunmip/` requires password credentials.

---

## 8. Limitations, Weakest Step, and Reproduction

- **Why `partial`:** (i) Only 10 CMIP6 models archive paired `abrupt-2xCO2` and `abrupt-4xCO2`, and **none** of the `abrupt-2xCO2` simulations exceed 150–250 yr; (ii) `CESM2` `4xCO2` is still unbalanced by $+0.79\text{ W m}^{-2}$ at year 999, and 150-yr data cannot reliably constrain a ~950-yr third mode (`K3_pc` overshoots `CESM2` to $15.25\text{ K}$ and `MRI-ESM2-0` to $23.40\text{ K}$); (iii) CMIP6 does not archive `piClim-2xCO2`, so the forcing ratio $r_F$ relies on parameterized/published forcing formulas rather than each model's own online double-call / fixed-SST `ERF_2x` and `ERF_4x`; (iv) no radiative kernels or ocean circulation (`AMOC`) fields were analyzed; and (v) real-world $\mathcal{D}$ remains unconstrained beyond the CMIP6 ensemble spread ($[-0.28, +4.57]\text{ K}$).
- **Weakest step:** Millennial equilibration extrapolation of the **150-yr `abrupt-2xCO2` simulations** (especially `MRI-ESM2-0`, where $\Delta N = +1.08\text{ W m}^{-2}$ remains at year 151 and both `2L-ef` and `2L-e1` diverge to $\tau_s = 8598\text{–}10{,}905\text{ yr}$, and `CESM2`, where the 999-yr `4x` run demonstrates a third ~952-yr mode absent from 150-yr `2x` diagnostics) combined with the absence of fixed-SST `piClim-2xCO2` to measure model-specific $r_F$ directly.

### Exact Reproduction Command (offline from compact CSVs, ~50 s, 1 CPU)
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-005124/analyze_pc005124.py submission/PC-005124/data submission/PC-005124/results && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005124/make_figures.py
```
Data provenance fetchers (optional online re-extraction from Pangeo GCS): `submission/PC-005124/fetch_cmip6_ts.py` and `submission/PC-005124/fetch_piclim_ctrl.py`.
