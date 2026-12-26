# Strength and Response Times of the Global Radiative Feedback from Changing Land Ice (PC-003883)

**Proposed verdict:** `partial` (centennial global TOA radiative feedback per kelvin directly diagnosed from the two open two-way coupled CMIP6/ISMIP6 AOGCM+ISM pairs plus 285-year extended Greenland retreat diagnostics; multi-century-to-millennial equilibrium magnitudes and freshwater-to-albedo crossover times bounded conditionally via first-principles radiative scaling + exact two-timescale convolution, *not* from a 10,000-year fully coupled multi-ESM ensemble).

---

## 1. Executive Summary & Main Quantitative Claims

Using the sign convention of IPCC AR6 Ch. 7 and Booth et al. (2024) — net downward top-of-atmosphere (TOA) radiative flux $N = \mathrm{rsdt} - \mathrm{rsut} - \mathrm{rlut}$ (positive = warming/energy gain), feedback parameter $\lambda$ in $\mathrm{W\,m^{-2}\,K^{-1}}$ (negative = stabilizing, positive = amplifying):

1. **Direct centennial two-way coupled ESM diagnostics (no proxy, no toy model; Part I):**
   - **CESM2-CISM2 (interactive Greenland only; `1pctCO2to4x-withism` vs strictly fixed-ice `1pctCO2`, yrs 1–150, each referenced to its own 300-yr `piControl`):**
     - Years 51–150: $\Delta T = -0.076 \pm 0.034\,\mathrm{K}$, $\Delta N = -0.029 \pm 0.067\,\mathrm{W\,m^{-2}}$, $\Delta N_{\mathrm{ice}} = -0.089 \pm 0.072\,\mathrm{W\,m^{-2}}$, giving **$\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}} = -0.027\;[-0.069, +0.016]\,\mathrm{W\,m^{-2}\,K^{-1}}$** (95% AR(1) `piControl` internal-variability CI). Over yrs 21–140: $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}} = -0.040\;[-0.092, +0.013]\,\mathrm{W\,m^{-2}\,K^{-1}}$ (cooling concentrated at $30\text{–}90^\circ\mathrm{N}$: $-0.116$ to $-0.125\,\mathrm{K}$). Gregory slope difference (yrs 1–150, Myhre forcing): $+0.029 \pm 0.033\,\mathrm{W\,m^{-2}\,K^{-1}}$ (SE omits lag autocorrelation; indistinguishable from zero).
     - `CESM2 ssp585-withism` vs fixed-ice `ssp585 r4i1p1f1` (2075–2099, $\Delta T_f = 5.25\,\mathrm{K}$): $\Delta T = +0.000 \pm 0.060\,\mathrm{K}$, $\Delta N = +0.002 \pm 0.121\,\mathrm{W\,m^{-2}}$.
   - **UKESM1-ice-LL (interactive Greenland + Antarctica BISICLES + ice-shelf cavities; `1pctCO2to4x-withism` vs exact physical-core twin `HadGEM3-GC31-LL` `1pctCO2`, yrs 1–130, each referenced to its own `piControl`):**
     - Years 51–130: $\Delta T = +0.128 \pm 0.040\,\mathrm{K}$, $\Delta N = +0.027 \pm 0.051\,\mathrm{W\,m^{-2}}$, $\Delta N_{\mathrm{ice}} = +0.116 \pm 0.058\,\mathrm{W\,m^{-2}}$, giving **$\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}} = +0.031\;[+0.0003, +0.061]\,\mathrm{W\,m^{-2}\,K^{-1}}$** (marginal 2$\sigma$, with warming in $30\text{–}90^\circ\mathrm{N}$ of $+0.197$ to $+0.255\,\mathrm{K}$ while $90\text{–}60^\circ\mathrm{S}$ cools by $-0.162\,\mathrm{K}$ — note minor land-model/init differences disclosed in §3.2). Gregory slope difference: $+0.017 \pm 0.017\,\mathrm{W\,m^{-2}\,K^{-1}}$.
   - **Combined centennial bound ($t \le 150\,\mathrm{yr}$):** Across both two-way coupled CMIP6/ISMIP6 AOGCM+ISM pairs, the global radiative feedback contribution lies within **$|\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}| \lesssim 0.07\text{–}0.09\,\mathrm{W\,m^{-2}\,K^{-1}}$** (centered near zero: $-0.027$ to $+0.031\,\mathrm{W\,m^{-2}\,K^{-1}}$) — roughly an order of magnitude smaller than Booth et al. (2024)'s LGM equilibrium value ($0.55\,\mathrm{W\,m^{-2}\,K^{-1}}$).

2. **Two critical dataset/diagnostic findings from the coupled archive (Part I):**
   - **Evolving `sftgif` in `CESM2 1pctCO2-4xext` and spinup offset:** `CMIP/CESM2/1pctCO2` (`v20190425`) has strictly fixed Greenland `sftgif` ($1.9614\,\mathrm{Mkm^2}$, $\sigma = 4.5\times 10^{-16}\,\mathrm{Mkm^2}$), whereas `ISMIP6/CESM2/1pctCO2-4xext` (`v20191120`, labeled `source_type = AOGCM BGC`) has monotonically *shrinking* Greenland `sftgif` ($2.1862 \to 1.7792\,\mathrm{Mkm^2}$, $-0.407\,\mathrm{Mkm^2}$ over yrs 141–350). Similarly, `UKESM1-ice-LL` has `atmosChem = none, ocnBgchem = none`, matching `HadGEM3-GC31-LL` rather than `UKESM1-0-LL` (pairing against `UKESM1-0-LL` on SSP5-8.5 over 2075–2099 introduces a spurious $-1.065\,\mathrm{W\,m^{-2}}$ SW / $-0.422\,\mathrm{K}$ bias, with $\Delta\mathrm{LW} = +0.817\,\mathrm{W\,m^{-2}}$). Furthermore, `CESM2 piControl-withism` differs from `CMIP/piControl` by $\Delta T = +0.106\,\mathrm{K}$, $\Delta\mathrm{rtmt} = -0.045\,\mathrm{W\,m^{-2}}$, $\Delta T_{\mathrm{Arc}} = +0.373\,\mathrm{K}$ (consistent with the larger spun-up CISM2 mask, $2.248$ vs $1.961\,\mathrm{Mkm^2}$), demonstrating that each run must be referenced to its own `piControl`.
   - **Fast snow darkening saturates most of the incremental Greenland retreat albedo feedback at extreme warmth:** Over 2015–2299 in `CESM2 ssp585-withism` ($\Delta T = +14.06\,\mathrm{K}$ vs `piControl`, GrIS loses $0.955\,\mathrm{Mkm^2}$ yr-to-yr / $0.908\,\mathrm{Mkm^2}$ = 40.5% in 20-yr means), exact grid-cell monthly APRP (closure residual $\le 0.014\,\mathrm{W\,m^{-2}}$ out of $+16.63\,\mathrm{W\,m^{-2}}$) shows that persistent glacier cells ($n = 264$) *already* darken in JJA (area-weighted) from $\alpha = 0.775 \to 0.431$ ($\Delta\alpha = -0.344$), accounting for **83%** of the darkening on strongly deglaciated cells ($n = 255$: $0.618 \to 0.205$, $\Delta\alpha = -0.413$). Consequently, the **raw** global TOA SW sensitivity per $\mathrm{Mkm^2}$ of deglaciated area ($+0.126 \to +0.091\,\mathrm{W\,m^{-2}\,Mkm^{-2}}$) declines only mildly, whereas the **incremental** retreat sensitivity beyond fast snow darkening on persistent ice drops sharply with background warming: model-free excess over persistent ice falls from **$+0.090$** at $+5.5\,\mathrm{K}$ to **$+0.030\,\mathrm{W\,m^{-2}\,Mkm^{-2}}$** at $+14.1\,\mathrm{K}$; well-conditioned 2-predictor WLS (`cond = 5.8–26.6`, $5^\circ\times 10^\circ$ clustered SE) falls from **$+0.049 \pm 0.020$** to **$+0.021 \pm 0.003\,\mathrm{W\,m^{-2}\,Mkm^{-2}}$** (matching 5-predictor WLS centered at the actual deglaciating-cell mean `rsdt`: $+0.052 \pm 0.011 \to +0.019 \pm 0.005\,\mathrm{W\,m^{-2}\,Mkm^{-2}}$). Cross-ESM cloud-masking ratios $r_{\mathrm{mask}} = \Delta\mathrm{SW}_{\mathrm{alb,all}} / \Delta\mathrm{SW}_{\mathrm{alb,clr}}$ are tightly constrained: **$0.50\text{–}0.58$ over Greenland** and **$0.40\text{–}0.49$ over Antarctica ($\le 63^\circ\mathrm{S}$)**.

3. **Conditional multi-century-to-millennial bounds & freshwater-to-albedo crossover (Part II — parameterized synthesis, *not* a coupled AOGCM):**
   - **Equilibrium $\Delta\lambda_{\mathrm{ice}}^\infty$ for modern GrIS+AIS is far below the LGM-to-Holocene value ($0.55\,[0.45\text{–}0.63]\,\mathrm{W\,m^{-2}\,K^{-1}}$):** Because modern GrIS+WAIS are much smaller and sit at higher latitudes with lower insolation and stronger cloud masking than the Laurentide/Fennoscandian ice sheets, a first-principles formula validated against LGM ($2.09\text{–}4.35\,\mathrm{W\,m^{-2}}$ vs Booth $3.7\pm 0.4$, Zhu & Poulsen $3.2$), full AIS (`0.77–1.47` direct vs Goldner 2013 `1.70–1.84` $\alpha$-only / `0.88–1.69` $\alpha$+oro), and Part I's GrIS APRP yields (median, 66% CI, 95% CI, including oro/cloud/efficacy multiplier $\in [0.45, 1.15]$):
     - **2.5 K (partial GrIS+WAIS, EAIS stable):** **$+0.044\;[+0.030, +0.063]\,\mathrm{W\,m^{-2}\,K^{-1}}$** (95%: $[+0.020, +0.086]$; direct albedo only: $+0.057\;[+0.042, +0.074]$).
     - **6 K (near-complete GrIS+WAIS, EAIS stable):** **$+0.032\;[+0.022, +0.044]\,\mathrm{W\,m^{-2}\,K^{-1}}$** (95%: $[+0.016, +0.057]$; direct albedo only: $+0.041\;[+0.033, +0.050]$).
     - **11 K (EAIS stable per Yun & Timmermann 2026 abstract):** **$+0.020\;[+0.014, +0.027]\,\mathrm{W\,m^{-2}\,K^{-1}}$** (95%: $[+0.010, +0.034]$).
     - **11 K (partial-to-major EAIS retreat, 15–45 m SLE):** **$+0.068\;[+0.046, +0.097]\,\mathrm{W\,m^{-2}\,K^{-1}}$** (95%: $[+0.032, +0.133]$; direct albedo only: $+0.087\;[+0.066, +0.114]$).
   - **Freshwater-to-albedo crossover time $t_*$ (exact mass-conserving two-timescale model):** In the slow-retreat limit ($\tau_o \ll \tau_i$, linear area-volume scaling $\beta = 1$), $t_* = \tau_i \ln(1 + \Pi) \to \gamma_{\mathrm{fw}} c_{\mathrm{Sv}} V_\infty / \Delta F_{\alpha,\mathrm{tot},\infty}$, **independent of $\tau_i$** (since freshwater forcing scales with $\dot{V}$ while albedo forcing scales with $V$). Across scenarios (median, 66% CI, 95% CI, $\beta = 1$):
     - **2.5 K / 6 K / 11 K (EAIS stable):** $t_* \approx \mathbf{1.2\;\mathrm{ka}\;[0.8, 1.7\,\mathrm{ka}]}$ (95%: $0.4\text{–}2.2\,\mathrm{ka}$); probability of remaining net negative is **$96\text{–}97\%$ at 500 yr**, **$67\text{–}70\%$ at 1000 yr**, and **$5\text{–}6\%$ at 2000 yr**.
     - **11 K (with 15–45 m EAIS retreat):** $t_* \approx \mathbf{1.7\;\mathrm{ka}\;[1.1, 2.5\,\mathrm{ka}]}$ (95%: $0.7\text{–}3.4\,\mathrm{ka}$); $P(\Delta\lambda_{\mathrm{ice}} < 0) = 88\%$ at 1 ka, $35\%$ at 2 ka, $6\%$ at 3 ka.
     - Area-volume geometry shifts $t_*$ by $-13\%$ to $-25\%$ for $\beta = 2/3$ (3D ice cap) and $+10\%$ to $+19\%$ for $\beta = 4/3$ (late interior-plateau acceleration).

---

## 2. Prior Literature & Exact Sources Opened

| Source | Access | Key Values Used |
|---|---|---|
| IPCC AR6 WGI Ch. 7 §7.4.2.6 & Table 7.10 ([PDF](https://www.ipcc.ch/report/ar6/wg1/downloads/report/IPCC_AR6_WGI_Chapter07.pdf)) | Full PDF opened | Millennial ice-sheet feedback `>0.0 W m^-2 °C^-1` (high conf.); multi-centennial likely negative (`~-0.2 °C` at 1000 yr citing Goelzer 2011); magnitude & timescale unquantified. Net ECS feedback `-1.16 [-1.54, -0.78]`, Planck `-3.22`, fast surface albedo `0.35 W m^-2 °C^-1`. |
| Booth, Goodwin & Cael (2024), *GRL* 51, e2024GL109953 ([PDF](https://nora.nerc.ac.uk/id/eprint/537900/1/Geophysical%20Research%20Letters%20-%202024%20-%20Booth%20-%20Ice%20Sheet%E2%80%90Albedo%20Feedback%20Estimated%20From%20Most%20Recent%20Deglaciation.pdf)) | Full PDF opened | LGM–Holocene proxy $\lambda_{\mathrm{alb}} = 0.55\,[0.45\text{–}0.63]$ (95%: $0.33\text{–}0.77$), $\tau = 3.6\,[1.9\text{–}5.5]\,\mathrm{ka}$ (95%: $0.5\text{–}9.3\,\mathrm{ka}$); with Cooper (2024) pattern effect $0.86\,[0.53\text{–}1.28]$; uses $\Delta F_{\mathrm{alb}} = 0.0308\,\Delta\mathrm{SL}$ ($\approx 3.7\pm 0.4\,\mathrm{W\,m^{-2}}$). Explicitly notes Laurentide $\gg$ GrIS and minimal LGM AIS change; omits freshwater. |
| Li et al. (2024), *Nat. Commun.* 15, 5179 ([PMC XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=11189430&retmode=xml)) | Full PMC XML opened | UVic-ESCM v2.8 + PSUICE3D: GrIS FWF depresses GMSAT by $\sim -0.1\,^\circ\mathrm{C}$ in warmest SSP5-8.5; AIS net feedback flips positive $\to$ negative around $\sim 0.2\,\mathrm{Sv}$. Zenodo 10988828/10988830 returned HTTP 403 (not bypassed). |
| Haubner, Goelzer & Born (2026), *ESD* 17, 57–80 ([HTML](https://esd.copernicus.org/articles/17/57/2026/)) | Full HTML opened | NorESM2-CISM2 SSP5-8.5 (1850–2300): 1.4 m GrIS SLR, ~10 °C global warming (2000–2300), AMOC 23 $\to$ 9 Sv, elevation = 20% SMB change (2200) / 49% (2300), limited global effect vs fixed-GrIS control; no global TOA $\mathrm{W\,m^{-2}\,K^{-1}}$ diagnosed. NIRD data login-gated. |
| Goldner, Herold & Huber (2013), *Clim. Past* 9, 173–189 ([PDF](https://cp.copernicus.org/articles/9/173/2013/cp-9-173-2013.pdf)) | Full PDF opened | Modern AIS glaciated minus unglaciated (Table 1): $\alpha$-only $\Delta\mathrm{FSNT} = -1.70$ (560 ppm) / $-1.84\,\mathrm{W\,m^{-2}}$ (1120 ppm), $\Delta T = -0.86 / -1.14\,\mathrm{K}$; $\alpha$+oro $\Delta\mathrm{FSNT} = -0.88 / -1.01 / -1.69\,\mathrm{W\,m^{-2}}$, $\Delta T = -0.18 / -0.68 / -1.22\,\mathrm{K}$ (ratio $0.52\text{–}0.92$). |
| Stap, Köhler & Lohmann (2019), *ESD* 10, 333–345 ([PDF](https://esd.copernicus.org/articles/10/333/2019/esd-10-333-2019.pdf)) | Full PDF opened | Multi-model LGM land-ice efficacy $\varepsilon_{\mathrm{LI}} = 0.45^{+0.34}_{-0.20}$ ($[0.25, 0.79]$). |
| Zhu & Poulsen (2021), *Clim. Past* 17, 253–267 ([PDF](https://cp.copernicus.org/articles/17/253/2021/cp-17-253-2021.pdf)) | Full PDF opened | CESM1.2 LGM land-ice ERF $= -3.2\,\mathrm{W\,m^{-2}}$, efficacy $= 1.1$. |
| Chandan & Peltier (2018), *Clim. Past* 14, 825–856 ([PDF](https://cp.copernicus.org/articles/14/825/2018/cp-14-825-2018.pdf)) | Full PDF opened | Mid-Pliocene CS $= 3.25\,\mathrm{K}/2\times\mathrm{CO}_2$, ESS $\approx 7.0\,\mathrm{K}/2\times\mathrm{CO}_2$; ice sheets $\approx 13\%$ of total warming. |
| Yun & Timmermann (2026), *Nat. Clim. Change* 16, 1425–1432 (`10.1038/s41558-026-02791-x`) | Abstract/metadata only (OpenAlex; Nature PDF bot-gated) | 100 kyr CESM+PSUICE3D: WAIS destabilizes $>2\,^\circ\mathrm{C}$, GrIS threshold $6\,^\circ\mathrm{C}$, EAIS stable $\ge 10\,^\circ\mathrm{C}$. No interior numbers quoted. |
| Muntjewerf et al. (2020a, *JAMES*; 2020b, *GRL*) | Abstract only (OpenAlex) | CESM2.1-CISM2.1 `1pctCO2to4x` 350 yr: $+5.2\,\mathrm{K}$ (yr 131–150), $+8.5\,\mathrm{K}$ (yr 331–350), GrIS SLR $107\,\mathrm{mm}$ (yr 150) / $1140\,\mathrm{mm}$ (yr 350). SSP5-8.5: $109\,\mathrm{mm}$ by 2100. |
| Bronselaer et al. (2018), *Nature* 564, 53–58 (`10.1038/s41586-018-0687-9`) | Search summary only (PDF not opened) | Cited solely as context ($\sim -0.3\,^\circ\mathrm{C}$ RCP8.5 global cooling by 2100 from Antarctic meltwater) when bracketing $\gamma_{\mathrm{fw,AIS}}$. |

All CMIP6/ISMIP6 NetCDF data were downloaded directly from open THREDDS endpoints on `esgf-node.ornl.gov` and `esgf-data.ucar.edu` (HTTP 200, no auth; full provenance in `fetch_reduce_esgf.py` and `meta` JSON inside each `data/ts/*.npz`).

---

## 3. Part I: Direct Two-Way Coupled CMIP6/ISMIP6 Diagnostics

### 3.1 Exact Feedback Separation Identity & Data Audit

For a fixed-ice run satisfying $N_f(t) = F(t) + \lambda_f T_f(t) + \varepsilon_f(t)$ and an interactive-ice run satisfying $N_c(t) = F(t) + \lambda_f T_c(t) + \Delta N_{\mathrm{ice}}(t) + \varepsilon_c(t)$ (both as anomalies relative to their own `piControl`), subtracting removes the identical forcing $F(t)$:
$$\Delta N_{\mathrm{ice}}(t) = (N_c - N_f) - \lambda_f (T_c - T_f), \qquad \Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}(t) = \frac{\Delta N_{\mathrm{ice}}(t)}{T_c(t)} = \frac{N_c - N_f}{T_c} - \lambda_f \frac{T_c - T_f}{T_c}.$$
This avoids the two classic errors of (a) dividing $\Delta N/\Delta T$ (which recovers $\lambda_f$, not $\Delta\lambda_{\mathrm{ice}}$) and (b) counting passive ocean-heat-uptake cooling ($N_c - N_f = \lambda_f(T_c - T_f)$, where $\Delta N_{\mathrm{ice}} = 0$) as a TOA radiative feedback. Numerical verification against $(N_c - F)/T_c - (N_f - F)/T_f$ yields max error $3.46 \times 10^{-16}$ (Pair A) and $1.94 \times 10^{-16}$ (Pair C).

**`sftgif` and `N_TOA - rtmt` audit (`analyze_coupled_esms.py`):**

| Dataset | `source_type` | Parent / branch (days) | Years | GrIS `sftgif` start → end ($\mathrm{Mkm^2}$) | `std` ($\mathrm{Mkm^2}$) | `N_TOA - rtmt` ($\mathrm{W\,m^{-2}}$) |
|---|---|---|---|---|---|---|
| `CESM2 1pctCO2` (CMIP) | `AOGCM BGC AER` | `piControl` / 182500 | 1–150 | 1.9614 → 1.9614 | $4.5\times 10^{-16}$ | $+0.607 \pm 0.001$ |
| `CESM2 1pctCO2to4x-withism` | `AOGCM ISM BGC` | `piControl-withism` / 73000 | 1–160 | 2.2479 → 2.1330 ($-0.1149$) | 0.0293 | $+0.607 \pm 0.001$ |
| `CESM2 1pctCO2-4xext` | `AOGCM BGC` *(misleading!)* | `1pctCO2` / 54385 | 141–350 | 2.1862 → 1.7792 ($-0.4069$) | 0.1205 | $+0.607 \pm 0.001$ |
| `CESM2 ssp585-withism` | `AOGCM ISM BGC` | `historical-withism` / 735110 | 2015–2299 | 2.2420 → 1.2866 ($-0.9554$) | 0.3069 | $+0.607 \pm 0.001$ |

AIS `sftgif` in all CESM2 runs is strictly fixed ($14.6009\,\mathrm{Mkm^2}$, `std <= 3.6e-15`). In `UKESM1-ice-LL` and `HadGEM3-GC31-LL`, `N_TOA - rtmt = +0.0000 ± 0.0000` (exact to float32 precision). In `CESM2`, `rtmt` omits the top-of-model offset (`+0.6069 ± 0.0008 W m^-2` in `piControl-withism`, `+0.6072 ± 0.0008` in `piControl_fix`), which cancels to `<0.001 W m^-2` in anomalies.

### 3.2 `piControl` Baseline Equilibrium & Internal Variability

| Control run | $N_{\mathrm{yr}}$ | $\bar{T}$ (K) | Drift (K/cent) | $r_1(T)$ | $\sigma_{20}(T)$ AR(1)/emp | $\overline{\mathrm{rtmt}}$ ($\mathrm{W\,m^{-2}}$) | Drift (/cent) | $r_1(N)$ | $\sigma_{20}(N)$ AR(1)/emp |
|---|---|---|---|---|---|---|---|---|---|
| `CESM2 piControl-withism` | 300 | 287.2424 | $+0.0141$ | $+0.539$ | 0.0454 / 0.0503 | $+0.0001$ | $+0.0189$ | $-0.098$ | 0.0944 / 0.0407 |
| `CESM2 piControl` (CMIP) | 300 | 287.1364 | $+0.0249$ | $+0.517$ | 0.0444 / 0.0497 | $+0.0450$ | $-0.0116$ | $-0.126$ | 0.0901 / 0.0528 |
| `UKESM1-ice-LL piControl-withism` | 130 | 286.7861 | $+0.0070$ | $+0.610$ | 0.0489 / 0.0649 | $+0.1120$ | $+0.0010$ | $+0.032$ | 0.0624 / 0.0809 |
| `HadGEM3-GC31-LL piControl` | 200 | 286.8611 | $+0.0409$ | $+0.547$ | 0.0392 / 0.0473 | $+0.1984$ | $-0.0226$ | $-0.040$ | 0.0549 / 0.0305 |

Using the exact finite-sample AR(1) variance $\mathrm{Var}(\bar{X}_L) = (\sigma^2/L)[1 + (2/L)\sum_{k=1}^{L-1}(L-k)r_1^k]$ (computed with `r1_detrended`: $T$: $0.534, 0.501, 0.609, 0.524$; `rtmt`: $-0.099, -0.127, +0.032, -0.042$ — table lists `r1_raw` for reference) and including baseline-mean variance $\mathrm{Var}(\bar{X}_{N_{\mathrm{pic}}})$ is conservative for `rtmt` (where slight negative lag autocorrelation makes empirical block SDs smaller than AR(1) at $L \ge 20$). Both `CESM2` and `UKESM1-ice`/`HadGEM3` exhibit real pre-industrial equilibrium offsets between control runs (`CESM2`: $+0.106\,\mathrm{K}$, $-0.045\,\mathrm{W\,m^{-2}}$; `UKESM1-ice` vs `HadGEM3`: $-0.075\,\mathrm{K}$, $-0.086\,\mathrm{W\,m^{-2}}$), so control-referencing is mandatory.

**Model-twin audit for `UKESM1-ice-LL`:** Metadata confirm `UKESM1-ice-LL` has `atmosChem: none`, `ocnBgchem: none`, `aerosol: UKCA-GLOMAP-mode`, `land: JULES-ISMIP6-1.0`, `landIce: BISICLES-UKESM-ISMIP6-1.0` (`source_type: AOGCM ISM AER`). Its matched physical core is **`HadGEM3-GC31-LL`** (`atmosChem: none`, `ocnBgchem: none`, `land: JULES-HadGEM3-GL7.1`, `source_type: AOGCM AER`), *not* `UKESM1-0-LL` (`atmosChem: UKCA-StratTrop`, `ocnBgchem: MEDUSA`). Comparing `UKESM1-ice-LL` against `UKESM1-0-LL` on SSP5-8.5 (2075–2099, yr 1–20 baseline) yields a large chemistry/BGC artifact: $\Delta T = -0.422\,\mathrm{K}$, $\Delta\mathrm{SW} = -1.065\,\mathrm{W\,m^{-2}}$, $\Delta\mathrm{LW} = +0.817\,\mathrm{W\,m^{-2}}$.

### 3.3 Centennial Coupled-Minus-Fixed TOA Results & Sensitivity

**Pair A — CESM2 GrIS-only (`1pctCO2to4x-withism` − `1pctCO2`, Myhre $F = 5.35\ln(C/C_0)$, $\lambda_f = -0.8004$, $\lambda_c = -0.7713$):**

| Window (yr) | $\Delta T$ (K) | $\Delta N$ ($\mathrm{W\,m^{-2}}$) | $\Delta N_{\mathrm{ice}}$ ($\mathrm{W\,m^{-2}}$) | $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ ($\mathrm{W\,m^{-2}\,K^{-1}}$) | 95% AR(1) CI |
|---|---|---|---|---|---|
| 121–140 | $-0.055 \pm 0.066$ | $+0.164 \pm 0.135$ | $+0.119 \pm 0.145$ | $+0.0254$ | $[-0.0348, +0.0856]$ |
| 141–150 | $-0.030 \pm 0.088$ | $-0.117 \pm 0.189$ | $-0.141 \pm 0.201$ | $-0.0250$ | $[-0.0952, +0.0451]$ |
| 21–140 | $-0.075 \pm 0.032$ | $-0.040 \pm 0.063$ | $-0.100 \pm 0.068$ | **$-0.0397$** | $[-0.0921, +0.0127]$ |
| 51–150 | $-0.076 \pm 0.034$ | $-0.029 \pm 0.067$ | $-0.089 \pm 0.072$ | **$-0.0267$** | $[-0.0691, +0.0158]$ |

*Sensitivity (yrs 51–150):* Etminan forcing ($\lambda_f = -0.9061$): $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}} = -0.0291$ (Gregory $\Delta\lambda = +0.0272$); $F_{4\times} = 8.4\,\mathrm{W\,m^{-2}}$ ($\lambda_f = -0.9728$): $-0.0306$ ($+0.0272$); drift-corrected: $-0.0333$ ($+0.0236$); noisy `yr 1–20` baseline: $-0.0067$ ($+0.0290$). Note why Gregory $\Delta\lambda$ ($+0.029 \pm 0.033$) is slightly positive while mean $\Delta N_{\mathrm{ice}}/T_c$ ($-0.027$) is negative: a negative level offset at yrs 21–100 rises slightly toward yrs 121–140, tilting the slope within noise. Zonal bands (yrs 21–140): cooling sits across $30\text{–}90^\circ\mathrm{N}$ ($-0.116$ to $-0.125\,\mathrm{K}$) and $90\text{–}60^\circ\mathrm{S}$ ($-0.113\,\mathrm{K}$); global $\Delta\mathrm{SW} = -0.203$, $\Delta\mathrm{LW} = +0.164\,\mathrm{W\,m^{-2}}$.

**Pair B — CESM2 GrIS-only (`ssp585-withism` − `ssp585 r4i1p1f1`, 2015–2099):** yrs 2015–2034: $\Delta T = -0.056 \pm 0.066$, $\Delta N = +0.217 \pm 0.135$; 2035–2054: $-0.102, -0.035$; 2055–2074: $-0.057, +0.159$; **2075–2099 ($\Delta T_f = 5.25\,\mathrm{K}$): $\Delta T = +0.000 \pm 0.060\,\mathrm{K}$, $\Delta N = +0.002 \pm 0.121\,\mathrm{W\,m^{-2}}$**.

**Pair C — UKESM1-ice-LL GrIS+AIS (`1pctCO2to4x-withism` − `HadGEM3-GC31-LL 1pctCO2`, Myhre $F$, $\lambda_f = -0.6954$, $\lambda_c = -0.6781$):**

| Window (yr) | $\Delta T$ (K) | $\Delta N$ ($\mathrm{W\,m^{-2}}$) | $\Delta N_{\mathrm{ice}}$ ($\mathrm{W\,m^{-2}}$) | $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ ($\mathrm{W\,m^{-2}\,K^{-1}}$) | 95% AR(1) CI |
|---|---|---|---|---|---|
| 61–80 | $+0.160 \pm 0.067$ | $+0.028 \pm 0.088$ | $+0.139 \pm 0.100$ | $+0.0513$ | $[-0.0211, +0.1237]$ |
| 81–100 | $+0.203 \pm 0.067$ | $+0.025 \pm 0.088$ | $+0.166 \pm 0.100$ | $+0.0452$ | $[-0.0080, +0.0985]$ |
| 121–130 | $+0.026 \pm 0.088$ | $+0.079 \pm 0.121$ | $+0.097 \pm 0.136$ | $+0.0168$ | $[-0.0293, +0.0630]$ |
| 21–130 | $+0.097 \pm 0.037$ | $+0.038 \pm 0.046$ | $+0.105 \pm 0.053$ | **$+0.0346$** | $[+0.0004, +0.0689]$ |
| 51–130 | $+0.128 \pm 0.040$ | $+0.027 \pm 0.051$ | $+0.116 \pm 0.058$ | **$+0.0307$** | $[+0.0003, +0.0610]$ |

*Sensitivity (yrs 51–130):* $F_{4\times} = 7.0\,\mathrm{W\,m^{-2}}$ ($\lambda_f = -0.6332$): $+0.0286$ (Gregory $+0.0164$); drift-corrected: $+0.0308$ ($+0.0174$); `yr 1–20` base: $+0.0421$ ($+0.0173$). Zonal bands (yrs 21–130): Antarctic cap $90\text{–}60^\circ\mathrm{S}$ **cools** by $-0.162\,\mathrm{K}$ ($\Delta N = +0.005\,\mathrm{W\,m^{-2}}$), whereas $30\text{–}60^\circ\mathrm{N}$ ($+0.197\,\mathrm{K}$) and $60\text{–}90^\circ\mathrm{N}$ ($+0.255\,\mathrm{K}$, $\Delta N = +0.021\,\mathrm{W\,m^{-2}}$) warm — cautioning that this marginal 2$\sigma$ positive signal may partly reflect North Atlantic/Arctic internal variability or `JULES-ISMIP6` vs `JULES-HadGEM3-GL7.1` differences (cross-check: 4-member `UKESM1-0-LL 1pctCO2` spread is $\sigma_{\mathrm{gl}} = 0.098\,\mathrm{K}$, $\sigma_{\mathrm{Arc}} = 0.184\,\mathrm{K}$ over yrs 101–130).

### 3.4 Exact Grid-Cell Monthly APRP, Closure/Convergence, & Extended Greenland Retreat (2015–2299)

Two-sided one-layer two-stream APRP (Taylor et al. 2007; self-test residual $< 10^{-10}$, conservation $\hat{R}_s + (1-\alpha_s)\hat{Q}_s = \mu_s$ exact):

| Case | $c_{\min}=0.01$ `alb` / `resid` | $c_{\min}=0.03$ `alb` / `resid` | $c_{\min}=0.05$ `alb` / `resid` | $c_{\min}=0.10$ `alb` / `resid` | Annual-2D `alb` (bias!) | $r_{\mathrm{mask}}$: GrIS / AIS / Global |
|---|---|---|---|---|---|---|
| CESM2 `1pct` w/ISM (121–140) | $+1.337$ / $+0.0031$ | $+1.337$ / $+0.0027$ | $+1.337$ / $+0.0024$ | $+1.337$ / $+0.0006$ | $+1.366$ ($+2.2\%$) | 0.504 / 0.405 / 0.457 |
| CESM2 `1pct` fixed (121–140) | $+1.314$ / $+0.0026$ | $+1.314$ / $+0.0024$ | $+1.314$ / $+0.0021$ | $+1.314$ / $+0.0016$ | $+1.341$ ($+2.1\%$) | 0.492 / 0.400 / 0.449 |
| UKESM1-ice `1pct` (2080–2099) | $+1.599$ / $+0.0047$ | $+1.599$ / $+0.0037$ | $+1.599$ / $+0.0024$ | $+1.599$ / $-0.0078$ | $+1.718$ ($+7.4\%$) | 0.559 / 0.486 / 0.493 |
| CESM2 `ssp585` w/ISM (2280–99) | $+1.965$ / $+0.0144$ | $+1.965$ / $+0.0139$ | $+1.965$ / $+0.0122$ | $+1.965$ / $+0.0013$ | $+1.997$ ($+1.6\%$) | 0.581 / 0.451 / 0.483 |

*(Values in $\mathrm{W\,m^{-2}}$ global mean; total $\Delta\mathrm{SW}_{\mathrm{actual}}$ is $+5.335, +5.439, +9.469, +16.633\,\mathrm{W\,m^{-2}}$ respectively, so closure error is $0.04\text{–}0.08\%$.)*

**Extended `CESM2 ssp585-withism` Greenland retreat (2015–2299, relative to 2015–2034, `A_0 = 2.2415 Mkm^2`, $n = 689$ glacier-land cells, $34$ spatial clusters of $5^\circ\times 10^\circ$):**

| Epoch | $\Delta T$ vs `piC` (K) | $\Delta A_{\mathrm{GrIS}}$ ($\mathrm{Mkm^2}$, %) | `r_mask` (GrIS) | Raw deglac. ($\Delta s < -0.05$) | Excess over persist. ice | 2-pred. WLS ($\pm$ clust. SE; `cond`) | 5-pred. WLS at deglac. `rsdt` ($\pm$ clust. SE; `cond`) |
|---|---|---|---|---|---|---|---|
| 2080–2099 | 5.46 | $-0.0429$ (1.9%) | 0.489 | $+0.1262$ | $+0.0898$ | $+0.0486 \pm 0.0204$ (26.6) | $+0.0521 \pm 0.0105$ (1186.8; `210.7`) |
| 2130–2149 | 9.06 | $-0.1699$ (7.6%) | 0.545 | $+0.1230$ | $+0.0672$ | $+0.0300 \pm 0.0087$ (8.8) | $+0.0320 \pm 0.0057$ (765.1; `204.2`) |
| 2180–2199 | 11.71 | $-0.3865$ (17.2%) | 0.571 | $+0.1116$ | $+0.0462$ | $+0.0249 \pm 0.0058$ (5.8) | $+0.0273 \pm 0.0055$ (588.1; `197.2`) |
| 2230–2249 | 13.32 | $-0.6538$ (29.2%) | 0.577 | $+0.0960$ | $+0.0327$ | $+0.0204 \pm 0.0034$ (5.8) | $+0.0212 \pm 0.0038$ (537.6; `193.8`) |
| 2280–2299 | 14.06 | $-0.9082$ (40.5%) | 0.581 | $+0.0909$ | $+0.0304$ | $+0.0214 \pm 0.0028$ (5.9) | $+0.0194 \pm 0.0046$ (452.6; `193.0`) |

*(All sensitivities in $\mathrm{W\,m^{-2}}$ global mean per $\mathrm{Mkm^2}$ lost. IID SEs are $2.2\text{–}3.9\times$ narrower: e.g., 2-pred. IID `0.0052` vs clustered `0.0204` at 2080–2099, and `0.0013` vs `0.0028` at 2280–2299. Centering the 5-pred. insolation interaction at the actual deglaciating-cell mean `rsdt` — `210.7 → 193.0 W m^-2` — removes early-epoch out-of-support extrapolation caused by coastal-south-only retreat; despite high collinearity `cond = 453–1187`, centered 5-pred. WLS matches well-conditioned 2-pred. WLS within `0.001–0.004 W m^-2 Mkm^-2` at every epoch. Area-weighted JJA clear-sky albedo `a_clr` over the 264 cells still ice-covered in 2290 drops from `0.7745` to `0.4308` [unweighted: `0.7752 → 0.4295`], while the 255 cells losing $>50\%$ ice drop from `0.6185` to `0.2050` [unweighted: `0.6399 → 0.2090`].)* This demonstrates quantitatively that **fast snow/bare-ice darkening (already present in fixed-ice GCMs) absorbs ~83% (area-weighted; 80% unweighted) of the potential albedo drop at $+14\,\mathrm{K}$**, leaving an incremental retreat signal of only $+0.019\text{–}0.030\,\mathrm{W\,m^{-2}\,Mkm^{-2}}$ at $+14\,\mathrm{K}$ vs $+0.049\text{–}0.090\,\mathrm{W\,m^{-2}\,Mkm^{-2}}$ at $+5.5\,\mathrm{K}$ (or $+0.09\text{–}0.13$ raw vs 2015–2034).

---

## 4. Part II: Conditional Multi-Millennial Feedback & Freshwater-to-Albedo Crossover

> **Scope boundary:** Part II is *not* a multi-millennial coupled AOGCM simulation. It is a transparent, mass-conserving radiative-budget synthesis parameterized directly by Part I's ESM cloud-masking ratios and opened literature bounds.

### 4.1 First-Principles Radiative Validation

$$\Delta F_{\alpha,i} = \frac{\Delta A_i}{A_E}\,\bar{S}_{i,\mathrm{eff}}\,\Delta\alpha_i\,T_{\mathrm{atm},i}\,r_{\mathrm{mask},i}, \qquad A_E = 510.0645\,\mathrm{Mkm^2}.$$

| Benchmark | Direct Formula ($\mathrm{W\,m^{-2}}$) | Reference ($\mathrm{W\,m^{-2}}$) | Physical Interpretation |
|---|---|---|---|
| LGM NH ice sheets (24–28 $\mathrm{Mkm^2}$, 45–65°N) | $2.09\text{–}4.35$ (mid $3.01$) | Booth 2024: $3.7\pm 0.4$; Zhu & Poulsen 2021: $3.2$ | Explains why Booth's $0.55\,\mathrm{W\,m^{-2}\,K^{-1}}$ is $\sim 8\text{–}15\times$ larger than future GrIS+WAIS. |
| Full modern AIS (13.8 $\mathrm{Mkm^2}$, 67–90°S) | $0.77\text{–}1.47$ (mid $1.09$) | Goldner 2013 $\alpha$-only: $1.70\text{–}1.84$; $\alpha$+oro: $0.88\text{–}1.69$ | Direct formula (`[0.77, 1.47]`, mid `1.09`) is $45\text{–}80\%$ of Goldner $\alpha$-only (matched ends; cross-range $42\text{–}87\%$, mid $1.09/1.77 = 62\%$; remainder: fast sea-ice/local amplification); orography+low clouds damp it by factor $0.52\text{–}0.92$. |
| Modern GrIS (per $\mathrm{Mkm^2}$; full $1.71\,\mathrm{Mkm^2}$) | $0.044\text{–}0.099\,\mathrm{Mkm^{-2}}$ ($0.074\text{–}0.170$ full) | $0.0308\times 7.4 = 0.228$; CESM2 $+14\,\mathrm{K}$ incr.: $0.019\text{–}0.030\,\mathrm{Mkm^{-2}}$ | Using Part I `rsdt = 193.3 W m^-2`, `r_mask = 0.504–0.581`. At $+14\,\mathrm{K}$, persistent-ice darkening explains the lower incremental value. |

Using area-to-SLE ratios ($A/V$): GrIS $1.71/7.4 = 0.231\,\mathrm{Mkm^2\,m^{-1}}$ $\to$ $[0.012, 0.031]\,\mathrm{W\,m^{-2}\,m^{-1}}$; WAIS (marine-based, $2.00/3.3 = 0.606\,\mathrm{Mkm^2\,m^{-1}}$, ocean/seasonal sea-ice $\Delta\alpha \in [0.25, 0.65]$, $r_{\mathrm{mask}} \in [0.40, 0.49]$) $\to$ $[0.017, 0.055]\,\mathrm{W\,m^{-2}\,m^{-1}}$; EAIS ($11.8/54.7 = 0.216\,\mathrm{Mkm^2\,m^{-1}}$) $\to$ $[0.015, 0.032]\,\mathrm{W\,m^{-2}\,m^{-1}}$. Note: **total** multiplier $\in [0.45, 1.15]$ spans Goldner (2013) orography/cloud damping ($0.52\text{–}0.92$), Stap et al. (2019) efficacy ($0.25\text{–}0.79$), and Zhu & Poulsen (2021) efficacy ($1.1$).

### 4.2 Exact Two-Timescale Freshwater-to-Albedo Crossover Theorem

For exponential volume loss $V(t) = V_\infty(1 - e^{-t/\tau_i})$, mass-conserving freshwater flux is $q(t) = c_{\mathrm{Sv}}\dot{V}(t)$ with $c_{\mathrm{Sv}} = A_{\mathrm{ocn}}/(10^6\,\mathrm{s\,yr^{-1}}) = 11.4648\,\mathrm{Sv\,yr\,(m\,SLE)^{-1}}$. Under first-order ocean cooling relaxation $\tau_o \dot{F}_{\mathrm{fw}} + F_{\mathrm{fw}} = -\gamma_{\mathrm{fw}} q(t)$ ($F_{\mathrm{fw}}(0)=0$):
$$F_{\mathrm{fw}}(t) = -\gamma_{\mathrm{fw}} c_{\mathrm{Sv}} V_\infty \begin{cases} \dfrac{e^{-t/\tau_i} - e^{-t/\tau_o}}{\tau_i - \tau_o}, & \tau_i \neq \tau_o,\\ \dfrac{t}{\tau_i^2}e^{-t/\tau_i}, & \tau_i = \tau_o, \end{cases} \qquad F_{\alpha}(t) = F_{\alpha,\mathrm{tot},\infty}\,(1 - e^{-t/\tau_i})^\beta.$$
(Exact impulse conservation: $\int_0^\infty F_{\mathrm{fw}}(t)\,dt = -\gamma_{\mathrm{fw}} c_{\mathrm{Sv}} V_\infty$, verified numerically to relative error $2.1\times 10^{-7}$.) Here $\gamma_{\mathrm{fw}}$ represents global-mean *equivalent* cooling per Sv (combining ocean-heat-uptake suppression and freshwater-induced sea-ice/cloud radiative response: $\gamma_{\mathrm{fw,NH}} \in [0.5, 4.5]$ and $\gamma_{\mathrm{fw,SH}} \in [1.5, 7.5]\,\mathrm{W\,m^{-2}\,Sv^{-1}}$, $\tau_o \in [100, 500]\,\mathrm{yr}$, $\tau_{\mathrm{GrIS}} \in [1, 5]\,\mathrm{ka}$, $\tau_{\mathrm{WAIS}} \in [0.3, 1.5]\,\mathrm{ka}$, $\tau_{\mathrm{EAIS}} \in [2, 8]\,\mathrm{ka}$).

**Slow-retreat analytic limit ($\tau_o \ll \tau_i$, $\beta = 1$):**
$$t_* = \tau_i \ln\!\left(1 + \frac{\gamma_{\mathrm{fw}} c_{\mathrm{Sv}} V_\infty}{F_{\alpha,\mathrm{tot},\infty}\tau_i}\right) \xrightarrow{\tau_i \to \infty} \frac{\gamma_{\mathrm{fw}} c_{\mathrm{Sv}} V_\infty}{F_{\alpha,\mathrm{tot},\infty}} \quad (\text{independent of }\tau_i!).$$

**Numerical convergence & limiting-case verification (`millennial_synthesis.py`):**
- Limits: $\gamma_{\mathrm{fw}} = 0 \Rightarrow t_* = 0.0$; $F_{\alpha,\mathrm{tot},\infty} = 0 \Rightarrow$ never crosses; $\tau_i = \tau_o$ matches $\tau_o = \tau_i + 10^{-3}$ to relative error $< 10^{-4}$; slow-limit asymptote ($1272.6\,\mathrm{yr}$) approached as $\tau_i = 2, 5, 10, 50\,\mathrm{ka} \Rightarrow t_* = 1004.7, 1144.0, 1203.6, 1257.9\,\mathrm{yr}$ (rel. err. $0.211 \to 0.101 \to 0.054 \to 0.012$).
- RK4 ODE convergence vs exact formula ($t = 600\,\mathrm{yr}$, including 1 refinement beyond $\Delta t = 2.5$): $\Delta t = 40, 20, 10, 5, 2.5, 1.25\,\mathrm{yr} \Rightarrow$ $|\mathrm{err}| = 3.13\times 10^{-7},\; 1.80\times 10^{-8},\; 1.08\times 10^{-9},\; 6.59\times 10^{-11},\; 4.07\times 10^{-12},\; 2.53\times 10^{-13}\,\mathrm{W\,m^{-2}}$ (exact 4th-order scaling, ratio $\approx 16\times$ per halving).
- Monte Carlo convergence (`SSP585_6K`, primary, including 1 refinement beyond $N = 40\mathrm{k}$): $N = 5\mathrm{k}, 10\mathrm{k}, 20\mathrm{k}, 40\mathrm{k}, 80\mathrm{k} \Rightarrow t_* = 1198.1, 1205.9, 1206.8, 1203.9, 1202.8\,\mathrm{yr}$, $\Delta\lambda_\infty = +0.0320, +0.0318, +0.0320, +0.0319, +0.0319\,\mathrm{W\,m^{-2}\,K^{-1}}$.

### 4.3 Scenario Table (Median, [66% CI], (95% CI))

| Scenario | $\Delta\lambda_{\mathrm{ice}}^\infty$ (incl. oro/eff.) | $\Delta\lambda_{\mathrm{ice}}^\infty$ ($\alpha$-only) | $t_*$ ($\beta=1$, yr) | $t_*$ ($\beta=2/3$, yr)* | $t_*$ ($\beta=4/3$, yr) | $\Delta\lambda(300\,\mathrm{yr})$ | $\Delta\lambda(1\,\mathrm{ka})$ | $P(<0\text{ at }1\,\mathrm{ka})$ |
|---|---|---|---|---|---|---|---|---|
| 2.5 K (GrIS 1.5–4.0, WAIS 1.5–3.3 m) | $+0.044\;[+0.030, +0.063]$ ($+0.020, +0.086$) | $+0.057\;[+0.042, +0.074]$ | $1180\;[800, 1630]$ ($432, 2185$) | $1030\;[611, 1484]$ | $1293\;[921, 1745]$ | $-0.025$ | $-0.006$ | 0.669 |
| 6 K (GrIS 5.5–7.4, WAIS 2.8–3.3 m) | $+0.032\;[+0.022, +0.044]$ ($+0.016, +0.057$) | $+0.041\;[+0.033, +0.050]$ | $1205\;[830, 1658]$ ($458, 2226$) | $1024\;[605, 1475]$ | $1344\;[970, 1801]$ | $-0.016$ | $-0.004$ | 0.693 |
| 11 K, EAIS stable | $+0.020\;[+0.014, +0.027]$ ($+0.010, +0.034$) | $+0.025\;[+0.020, +0.030]$ | $1209\;[831, 1665]$ ($461, 2231$) | $1021\;[604, 1475]$ | $1351\;[975, 1809]$ | $-0.010$ | $-0.003$ | 0.696 |
| 11 K, EAIS retreats (15–45 m) | $+0.068\;[+0.046, +0.097]$ ($+0.032, +0.133$) | $+0.087\;[+0.066, +0.114]$ | $1718\;[1110, 2470]$ ($656, 3393$) | $1286\;[664, 2029]$ | $2048\;[1416, 2827]$ | $-0.024$ | $-0.016$ | 0.878 |

*\*For $\beta = 2/3$, the 2.5th percentile of $t_*$ reaches $0\,\mathrm{yr}$ (clipped on the log axis in Fig. 4b) because $t^{2/3}$ grows steeply near $t=0$. Note also `frac_never_cross = 0.0000` across all scenarios (crossover always occurs within 30 ka).*

---

## 5. Figures

- `fig1_coupled_timeseries.png`: Paired two-way coupled minus fixed-ice $\Delta T$, $\Delta N_{\mathrm{ice}}$, zonal-band $\Delta T$, and windowed $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ with 95% AR(1) `piControl` CIs for CESM2 (GrIS-only) and UKESM1-ice-LL vs HadGEM3-GC31-LL (GrIS+AIS).
- `fig2_cesm2_ssp585_gris_aprp.png`: CESM2 SSP5-8.5-withism 2015–2299 Greenland retreat ($-0.955\,\mathrm{Mkm^2}$ yr-to-yr), raw vs excess vs WLS-regression $\Delta\mathrm{SW}_{\mathrm{alb}}$ per $\mathrm{Mkm^2}$ showing fast-snow-darkening saturation, and cross-ESM cloud-masking ratio $r_{\mathrm{mask}}$.
- `fig3_radiative_validation_millennial.png`: First-principles radiative formula validation (LGM, AIS, GrIS) and equilibrium $\Delta\lambda_{\mathrm{ice}}^\infty$ compared to Booth et al. (2024)'s LGM estimate ($0.55\,[0.45\text{–}0.63]\,\mathrm{W\,m^{-2}\,K^{-1}}$).
- `fig4_crossover_timescales.png`: Multi-century-to-millennial $\Delta\lambda_{\mathrm{ice}}(t)$ overlaid with direct centennial ESM points from Part I and Booth (2024)'s LGM curve, plus crossover time $t_*$ distributions across $\beta \in \{2/3, 1, 4/3\}$.

---

## 6. Explicit Scope, Limitations & Weakest Step

- **Direct two-way coupled data cover only $n=1$ realization of 2 ESMs over $85\text{–}285\,\mathrm{yr}$:** Internal variability limits centennial precision to $\sim \pm 0.03\text{–}0.05\,\mathrm{W\,m^{-2}\,K^{-1}}$ (95% CI half-width); `CESM2 1pctCO2to4x-withism` ends at yr 160 on ESGF (only 5% GrIS area loss), `CESM2 ssp585` fixed-ice ends at 2100, and `UKESM1-ice-LL` vs `HadGEM3-GC31-LL` retains minor land-scheme (`JULES-ISMIP6-1.0` vs `JULES-HadGEM3-GL7.1`) and initialization differences (`sftgif` unavailable on ORNL ESGF for `UKESM1-ice-LL`).
- **Part II is conditional and non-interactive:** It does *not* resolve nonlinear AMOC tipping/hysteresis, subsurface-ocean-warming positive feedback onto ice-shelf basal melt (Li et al. 2024), dynamic ice-sheet retreat shapes beyond the $\beta$ sweep, or atmospheric-circulation/cloud pattern shifts at $>10\,\mathrm{K}$ (EAIS stability at $\ge 10\,\mathrm{K}$ relies on the abstract of Yun & Timmermann 2026). Note also that $\gamma_{\mathrm{fw}}$ lumps true radiative freshwater feedbacks (sea-ice/cloud) together with passive ocean-heat-uptake suppression, matching IPCC AR6 §7.4.2.6 temperature-based framing rather than Part I's strict $\Delta\lambda_{\mathrm{ice}}^{\mathrm{rad}}$ separation.
- **No claim is made for other forcing histories (e.g., rapid peak-and-decline overshoot), sea-level-driven land-area exposure, or carbon-cycle feedbacks.**
- **`weakest_step`:** The **parameterized two-timescale freshwater-to-albedo crossover model in Part II** — specifically the wide, literature-bracketed $\gamma_{\mathrm{fw}}$ ($\mathrm{W\,m^{-2}\,Sv^{-1}}$), linear relaxation $\tau_o \in [100, 500]\,\mathrm{yr}$, and uncoupled exponential ice-loss timescale $\tau_i$ (which omits potential abrupt AMOC collapse, dynamic meltwater-to-basal-melt feedback, and unverified deep-warming cloud-pattern shifts in `mult`), making $t_*$ and $\Delta\lambda_{\mathrm{ice}}^\infty$ conditional estimates rather than direct outputs of multi-millennial coupled AOGCM+ISM runs.

---

## 7. Reproduction Command

All primary analysis runs completely **offline** in ~1.5 min on 1 CPU core ($<1\,\mathrm{GB}$ RAM) from the bundled `data/ts/*.npz` (15 MB) and `data/aprp_clim2d.npz` (281 MB, lossless float32 ESGF monthly 2D climatologies):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -u submission/PC-003883/aprp_diagnostics.py
python3 -u submission/PC-003883/analyze_coupled_esms.py
python3 -u submission/PC-003883/millennial_synthesis.py
python3 -u submission/PC-003883/make_figures.py
```

*(Upstream ESGF download/reduction provenance: `submission/PC-003883/fetch_reduce_esgf.py`.)*
